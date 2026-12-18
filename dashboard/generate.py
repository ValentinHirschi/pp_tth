#!/usr/bin/env python3
"""Audit the pinned scientific record and publish the current dashboard projection."""

import argparse
from collections import Counter
from copy import deepcopy
from datetime import datetime, timezone
import gzip
import hashlib
import json
import math
import os
from pathlib import Path, PurePosixPath
import re
import subprocess
import tempfile
from urllib.parse import quote, urlsplit
from xml.etree import ElementTree


HERE = Path(__file__).resolve().parent
REPOSITORY = "https://github.com/ValentinHirschi/pp_tth"
CHANNELS = ("gg", "qqbar")
FLAVOURS = ("n_l^2", "n_l^1", "n_l^0")
OBSERVABLES = ("two_loop_born", "one_loop_square", "double_virtual")


def git(*args):
    return subprocess.check_output(["git", "-C", str(HERE.parent), *args])


def utc_time(value):
    time = datetime.fromisoformat(value.replace("Z", "+00:00"))
    if time.tzinfo is None:
        raise ValueError("timestamp requires a UTC offset")
    return time.astimezone(timezone.utc).isoformat(timespec="seconds").replace("+00:00", "Z")


def json_bytes(value):
    return (json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False) + "\n").encode()


def write_atomic(path, content):
    path = Path(path)
    if path.exists() and path.read_bytes() == content:
        return
    with tempfile.NamedTemporaryFile(dir=path.parent, prefix=f".{path.name}.", delete=False) as stream:
        temporary = Path(stream.name)
        try:
            stream.write(content)
            stream.flush()
            os.fchmod(stream.fileno(), path.stat().st_mode & 0o777 if path.exists() else 0o600)
            os.replace(temporary, path)
        finally:
            temporary.unlink(missing_ok=True)


def field(data, path):
    """Select dictionary keys, array indexes, or one row matching named fields."""
    for step in path:
        if isinstance(step, dict) and step and isinstance(data, list):
            matches = [row for row in data if isinstance(row, dict)
                       and all(row.get(key) == value for key, value in step.items())]
            if len(matches) != 1:
                raise ValueError(f"selector {step!r} matched {len(matches)} rows")
            data = matches[0]
        elif isinstance(step, str) and isinstance(data, dict):
            data = data[step]
        elif type(step) is int and step >= 0 and isinstance(data, list):
            data = data[step]
        else:
            raise ValueError(f"invalid evidence selector {step!r}")
    return data


def numeric(value):
    return type(value) in (int, float) and math.isfinite(value)


def require_text(record, *keys):
    for key in keys:
        if not isinstance(record.get(key), str) or not record[key].strip():
            raise ValueError(f"missing {key!r} in {record.get('id', 'measurement')}")


class Evidence:
    def __init__(self, catalogue):
        self.revision = catalogue["revision"]
        if not re.fullmatch("[0-9a-f]{40}", self.revision):
            raise ValueError("revision must be a full Git commit ID")
        self.timestamp = utc_time(git("show", "-s", "--format=%cI", self.revision).decode().strip())
        # v76: the snapshot may be a later commit than the newest science change; name that change when it differs.
        self.latest_science = catalogue.get("latest_science")
        if self.latest_science is not None:
            if not re.fullmatch("[0-9a-f]{40}", self.latest_science):
                raise ValueError("latest_science must be a full Git commit ID")
            git("merge-base", "--is-ancestor", self.latest_science, self.revision)
        self.sources = {}
        self.blobs = {}
        self.documents = {}
        known_revisions = {self.revision}
        for definition in catalogue["sources"]:
            require_text(definition, "id", "title")
            key = definition["id"]
            if key in self.sources:
                raise ValueError(f"duplicate source {key}")
            source = {"id": key, "title": definition["title"]}
            if ("path" in definition) == ("url" in definition):
                raise ValueError(f"{key} requires one repository path or external URL")
            if "path" in definition:
                revision = definition.get("revision", self.revision)
                if revision not in known_revisions:
                    if not re.fullmatch("[0-9a-f]{40}", revision):
                        raise ValueError(f"invalid source revision for {key}")
                    git("merge-base", "--is-ancestor", revision, self.revision)
                    known_revisions.add(revision)
                path = PurePosixPath(definition["path"])
                if path.is_absolute() or ".." in path.parts or str(path) != definition["path"]:
                    raise ValueError(f"invalid source path for {key}")
                spec = f"{revision}:{path}"
                if git("cat-file", "-t", spec).strip() != b"blob":
                    raise ValueError(f"expected a tracked file for {key}")
                self.blobs[key] = spec
                stamp = git("log", "-1", "--format=%cI", revision, "--", f":(top,literal){path}").decode().strip()
                source.update(url=f"{REPOSITORY}/blob/{revision}/{quote(str(path))}",
                              revision=revision, date=utc_time(stamp)[:10])
            else:
                url = urlsplit(definition["url"])
                if url.scheme != "https" or not url.hostname or url.username or url.password:
                    raise ValueError(f"expected public HTTPS URL for {key}")
                source["url"] = definition["url"]
            self.sources[key] = source

    def measure(self, definition, source_ids):
        item = dict(definition)
        require_text(item, "label", "unit", "kind")
        if item["kind"] not in ("wall", "cpu", "accuracy", "count", "other"):
            raise ValueError(f"unknown measurement kind {item['kind']}")
        if ("ref" in item) == ("value" in item):
            raise ValueError(f"{item['label']} requires one value or reference")
        if "ref" in item:
            key, *path = item.pop("ref")
            if key not in source_ids or key not in self.blobs:
                raise ValueError(f"uncited numeric source {key}")
            if key not in self.documents:
                spec = self.blobs[key]
                data = git("cat-file", "blob", spec)
                if spec.endswith(".gz"):
                    data = gzip.decompress(data)
                self.documents[key] = json.loads(data)
            value = field(self.documents[key], path)
            if isinstance(value, str) and re.fullmatch(r"-?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?", value):
                value = float(value)
            item["value"] = value
        value = item["value"]
        if value is not None and not numeric(value):
            raise ValueError(f"expected a finite number at {item['label']}")
        if "scale" in item:
            scale = item.pop("scale")
            if value is None or not numeric(scale):
                raise ValueError(f"invalid unit conversion for {item['label']}")
            item["value"] *= scale
        if value is None and not item.get("detail"):
            raise ValueError(f"unknown measurement {item['label']} needs an explanation")
        return item

    def rows(self, catalogue, group):
        rows = deepcopy(catalogue[group])
        if len({row["id"] for row in rows}) != len(rows):
            raise ValueError(f"duplicate ID in {group}")
        fields = {"milestones": ("scope",), "stages": ("stage", "workload"),
                  "checks": ("kind", "label"), "campaigns": ("stage", "label", "observed_at")}
        for row in rows:
            require_text(row, "id", "summary", *fields[group])
            sources = row["source_ids"]
            if not isinstance(sources, list) or not sources or not set(sources) <= self.sources.keys():
                raise ValueError(f"missing or unknown sources in {row['id']}")
            if "measurements" in row:
                row["measurements"] = [self.measure(item, sources) for item in row["measurements"]]
            if group == "milestones" and row["status"] not in ("complete", "partial", "open"):
                raise ValueError(f"unknown milestone status in {row['id']}")
            if group == "checks" and row["kind"] not in ("external", "independent", "internal"):
                raise ValueError(f"unknown validation category in {row['id']}")
            if group == "campaigns":
                row["observed_at"] = utc_time(row["observed_at"])
                if row["checkpoint_at"] is not None:
                    row["checkpoint_at"] = utc_time(row["checkpoint_at"])
        return rows


# Remaining-work inventory (owner request, board #250). The committed copies live in dashboard/remaining/;
# see DATA.md. Counts are of graphs or the stated unit, never of contributions: no amplitude total is formed.

REMAINING = HERE / "remaining"
STATES = ("complete", "partial", "in_progress", "not_started")
STATE_MEANINGS = {
    "complete": "Its finite bare Born-interference contribution is public on origin/main at the archived "
                "500 GeV event and has an independent check on record.",
    "partial": "Some but not all of what it needs is public, for example selected projections, poles only, "
               "one helicity or one colour structure.",
    "in_progress": "Being computed or reviewed now. Private or not yet independently reviewed results count "
                   "here and are not shown as results.",
    "not_started": "There is neither a public result nor a running task for it yet.",
}
INGREDIENT_KINDS = ("reduction", "boundary", "transport", "numerator", "renormalisation", "assembly")
INGREDIENT_UNITS = ("words", "rows", "masters", "columns", "sectors", "graphs")
COST_UNITS = ("s", "CPU s", "GiB")
SVG_NS = "http://www.w3.org/2000/svg"
SVG_TAGS = {"svg", "g", "defs", "symbol", "use", "path", "line", "polyline", "polygon", "circle", "ellipse",
            "rect", "text", "tspan", "title", "desc", "marker", "linearGradient", "radialGradient", "stop",
            "clipPath", "mask", "pattern", "style", "metadata"}
SVG_LIMIT = 256 * 1024


def kebab(value):
    return isinstance(value, str) and re.fullmatch(r"[a-z0-9]+(?:-[a-z0-9]+)*", value) is not None


def count_value(value, where, minimum=0):
    if type(value) is not int or value < minimum:
        raise ValueError(f"{where}: expected an integer count of at least {minimum}")
    return value


def text_value(record, key, where, optional=False):
    value = record.get(key)
    if optional and value is None:
        return None
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"{where}: missing text {key!r}")
    return value.strip()


def text_list(value, where):
    if not isinstance(value, list) or not all(isinstance(item, str) and item.strip() for item in value):
        raise ValueError(f"{where}: expected a list of non-empty strings")
    return [item.strip() for item in value]


def object_list(value, where):
    if not isinstance(value, list) or not all(isinstance(item, dict) for item in value):
        raise ValueError(f"{where}: expected a list of objects")
    return value


def progress_value(value, count, where):
    if not isinstance(value, dict) or set(value) != set(STATES):
        raise ValueError(f"{where}: progress needs exactly the keys {', '.join(STATES)}")
    progress = {state: count_value(value[state], f"{where} progress.{state}") for state in STATES}
    if sum(progress.values()) != count:
        raise ValueError(f"{where}: progress sums to {sum(progress.values())}, not the count {count}")
    return progress


def git_succeeds(*args):
    return subprocess.run(["git", "-C", str(HERE.parent), *args], stdout=subprocess.DEVNULL,
                          stderr=subprocess.DEVNULL).returncode == 0


class Pins:
    """Verify that every cited commit and path exists and predates the inventory's origin/main."""

    def __init__(self):
        self.known = {}
        self.ancestry = {}
        self.hashes = {}

    def commit(self, value, where):
        if not isinstance(value, str) or not re.fullmatch("[0-9a-f]{40}", value):
            raise ValueError(f"{where}: expected a full 40-hex commit ID, got {value!r}")
        if value not in self.known:
            self.known[value] = git_succeeds("cat-file", "-e", f"{value}^{{commit}}")
        if not self.known[value]:
            raise ValueError(f"{where}: commit {value} is not in the repository")
        return value

    def within(self, value, head, where):
        self.commit(value, where)
        if (value, head) not in self.ancestry:
            self.ancestry[value, head] = git_succeeds("merge-base", "--is-ancestor", value, head)
        if not self.ancestry[value, head]:
            raise ValueError(f"{where}: commit {value[:12]} is not an ancestor of the inventory's origin/main")
        return value

    def path(self, commit, path, where, allow_tree=False, sha256=None):
        if not isinstance(path, str):
            raise ValueError(f"{where}: expected a repository-relative path")
        pure = PurePosixPath(path)
        if not path or pure.is_absolute() or ".." in pure.parts or str(pure) != path:
            raise ValueError(f"{where}: invalid repository path {path!r}")
        found = subprocess.run(["git", "-C", str(HERE.parent), "cat-file", "-t", f"{commit}:{path}"],
                               capture_output=True, text=True)
        kind = found.stdout.strip()
        if found.returncode:
            raise ValueError(f"{where}: {path} is not tracked at {commit[:12]}")
        if kind != "blob" and not (allow_tree and kind == "tree"):
            raise ValueError(f"{where}: {path} at {commit[:12]} is a {kind}, not a file")
        if sha256 is not None:
            if not isinstance(sha256, str) or not re.fullmatch("[0-9a-f]{64}", sha256):
                raise ValueError(f"{where}: sha256 must be null or 64 lowercase hex digits")
            key = f"{commit}:{path}"
            if key not in self.hashes:
                self.hashes[key] = hashlib.sha256(git("cat-file", "blob", key)).hexdigest()
            if self.hashes[key] != sha256:
                raise ValueError(f"{where}: sha256 does not match {path} at {commit[:12]}")
        return f"{REPOSITORY}/{'tree' if kind == 'tree' else 'blob'}/{commit}/{quote(path)}"


def split_paths(value, where):
    """Expand the inventories' shorthand: "a; b" lists files, "x/{p,q}/f" expands braces, "dir/" is a directory."""
    if not isinstance(value, str):
        raise ValueError(f"{where}: expected a repository-relative path")
    paths = []
    for part in (piece.strip() for piece in value.split(";")):
        if not re.fullmatch(r"(?:[^{}]|\{[^{}]*\})+", part):
            raise ValueError(f"{where}: unbalanced braces or empty path in {value!r}")
        expanded = [""]
        for literal, group in re.findall(r"([^{}]*)(?:\{([^{}]*)\})?", part):
            expanded = [prefix + literal + choice for prefix in expanded
                        for choice in (group.split(",") if group else [""])]
        paths.extend(path[:-1] if path.endswith("/") else path for path in expanded)
    return paths


def pinned_source(record, head, pins, where, counted=True):
    if not isinstance(record, dict):
        raise ValueError(f"{where}: expected a source object")
    commit = pins.within(record.get("commit"), head, where)
    paths = split_paths(record.get("path"), where)
    if len(paths) != 1:
        raise ValueError(f"{where}: a total cites exactly one file")
    source = {"path": paths[0], "commit": commit,
              "url": pins.path(commit, paths[0], where, sha256=record.get("sha256"))}
    if counted:
        source["how_counted"] = text_value(record, "how_counted", where)
    if record.get("sha256") is not None:
        source["sha256"] = record["sha256"]
    return source


def source_list(value, head, pins, where):
    """Pinned repository sources, plus a count of private evidence files that have no commit (not displayed)."""
    sources, private = [], 0
    for index, item in enumerate(object_list(value, f"{where} sources")):
        label = f"{where} source {index}"
        if item.get("commit") is None:
            text_value(item, "path", label, optional=True)
            text_value(item, "how_counted", label)
            private += 1
            continue
        commit = pins.within(item["commit"], head, label)
        how = text_value(item, "how_counted", label)
        for path in split_paths(item.get("path"), label):
            sources.append({"path": path, "commit": commit, "url": pins.path(commit, path, label, allow_tree=True),
                            "how_counted": how})
    if not sources:
        raise ValueError(f"{where}: every count needs at least one pinned source")
    return sources, private


def public_list(value, head, pins, where):
    rows = []
    for index, item in enumerate(object_list(value, f"{where} public")):
        label = f"{where} public {index}"
        commit = pins.within(item.get("commit"), head, label)
        row = {"what": text_value(item, "what", label), "commit": commit, "url": f"{REPOSITORY}/commit/{commit}",
               "paths": []}
        if item.get("path") is not None:
            for path in split_paths(item["path"], label):
                row["paths"].append({"path": path, "url": pins.path(commit, path, label, allow_tree=True)})
            row["url"] = row["paths"][0]["url"]
        post = item.get("board_post")
        if isinstance(post, str) and re.fullmatch(r"#?[1-9]\d*", post.strip()):
            post = int(post.strip().lstrip("#"))
        if post is not None and not (type(post) is int and post > 0):
            raise ValueError(f"{label}: board_post must be null or a positive post number")
        row["board_post"] = post
        scope = text_value(item, "scope", label, optional=True)
        if scope:
            row["scope"] = scope
        rows.append(row)
    return rows


FLIGHT_TAGS = {"in_review": r"not yet reviewed|review (?:is |are )?(?:pending|assigned|reassigned)|"
                            r"reviewed privately|first review attempt",
               "in_production": r"production running|\brunning\b"}


def flight_list(value, where):
    """Work in progress, each tagged in review and/or in production from the inventory's own wording."""
    rows = []
    for index, item in enumerate(object_list(value, f"{where} in_flight")):
        what = text_value(item, "what", f"{where} in_flight {index}")
        rows.append({"what": what, "tags": [tag for tag, pattern in FLIGHT_TAGS.items()
                                            if re.search(pattern, what, re.IGNORECASE)]})
    return rows


def as_of_value(document, pins, where):
    value = document.get("as_of")
    if not isinstance(value, dict):
        raise ValueError(f"{where}: missing as_of")
    return {"origin_main": pins.commit(value.get("origin_main"), f"{where} as_of"),
            "utc": utc_time(text_value(value, "utc", f"{where} as_of"))}


def css_safe(value, where):
    lowered = re.sub(r"\s+", "", value.lower())
    if ("@import" in lowered or "javascript:" in lowered or "expression(" in lowered or "://" in lowered
            or re.search(r"url\((?!['\"]?#)", lowered)):
        raise ValueError(f"{where}: SVG refers to an external or active resource")


def clean_svg(text, where):
    if len(text.encode()) > SVG_LIMIT:
        raise ValueError(f"{where}: SVG exceeds {SVG_LIMIT // 1024} KiB")
    if re.search(r"<!(?:DOCTYPE|ENTITY)", text, re.IGNORECASE):
        raise ValueError(f"{where}: SVG must not declare a DOCTYPE or entities")
    try:
        root = ElementTree.fromstring(text)
    except ElementTree.ParseError as error:
        raise ValueError(f"{where}: SVG is not well-formed XML ({error})") from None
    if root.tag != f"{{{SVG_NS}}}svg" or not root.get("viewBox"):
        raise ValueError(f"{where}: expected an <svg> root in the SVG namespace with a viewBox")
    for node in root.iter():
        namespace, _, name = node.tag[1:].partition("}") if node.tag.startswith("{") else ("", "", node.tag)
        if namespace != SVG_NS or name not in SVG_TAGS:
            raise ValueError(f"{where}: SVG element <{name}> is not allowed")
        for attribute, value in node.attrib.items():
            local = attribute.rsplit("}", 1)[-1]
            if local.lower().startswith("on") or (local == "href" and not value.startswith("#")):
                raise ValueError(f"{where}: SVG attribute {local!r} is not allowed")
            css_safe(value, where)
        if name == "style":
            css_safe(node.text or "", where)
    return re.sub(r"^\s*<\?xml[^>]*\?>\s*", "", text).strip()


def first_key(record, keys, where):
    present = [key for key in keys if record.get(key) is not None]
    if len(present) != 1:
        raise ValueError(f"{where}: expected exactly one of {', '.join(keys)}")
    return record[present[0]]


def load_missing(directory):
    """Graph ids that deliberately have no drawing, with the public reason (renders/missing.json)."""
    path = directory / "renders" / "missing.json"
    if not path.is_file():
        return None, set()
    document = json.loads(path.read_bytes())
    if not isinstance(document, dict):
        raise ValueError("missing.json: expected an object")
    graphs = text_list(document.get("graphs"), "missing.json graphs")
    if len(set(graphs)) != len(graphs):
        raise ValueError("missing.json: duplicate graph id")
    return text_value(document, "reason", "missing.json"), set(graphs)


def load_renders(directory):
    """Return {(cell or None, graph id): svg text} from renders/render-manifest.json."""
    folder = directory / "renders"
    manifest_path = folder / "render-manifest.json"
    if not manifest_path.is_file():
        return {}
    manifest = json.loads(manifest_path.read_bytes())
    entries = manifest
    if isinstance(manifest, dict):
        lists = [key for key in ("renders", "graphs", "drawings", "items") if isinstance(manifest.get(key), list)]
        if len(lists) != 1:
            raise ValueError("render-manifest.json: expected one list of renders")
        entries = manifest[lists[0]]
    renders = {}
    for index, entry in enumerate(object_list(entries, "render-manifest.json")):
        where = f"render-manifest.json entry {index}"
        graph = first_key(entry, ("graph_id", "id", "graph"), where)
        name = first_key(entry, ("file", "svg", "path"), where)
        if not isinstance(graph, str) or not graph.strip() or not isinstance(name, str):
            raise ValueError(f"{where}: invalid graph id or file name")
        pure = PurePosixPath(name)
        if pure.parts and pure.parts[0] == "renders":
            pure = PurePosixPath(*pure.parts[1:])
        if pure.is_absolute() or ".." in pure.parts or pure.suffix != ".svg":
            raise ValueError(f"{where}: render file must be an .svg inside renders/")
        data = (folder / pure).read_bytes()
        if entry.get("sha256") is not None and hashlib.sha256(data).hexdigest() != entry["sha256"]:
            raise ValueError(f"{where}: sha256 does not match {pure}")
        key = (entry.get("cell"), graph.strip())
        if key in renders:
            raise ValueError(f"{where}: duplicate render for {graph}")
        renders[key] = clean_svg(data.decode("utf-8"), f"render {pure}")
    return renders


def find_render(renders, cell, graph, where, missing=frozenset()):
    """The drawing of a graph, or None when missing.json lists it as deliberately not drawn."""
    if (cell, graph) in renders:
        found = renders[cell, graph]
    else:
        matches = [svg for (owner, name), svg in renders.items() if owner is None and name == graph]
        if len(matches) > 1 or not matches and graph not in missing:
            raise ValueError(f"{where}: no unique HEPKit render for graph {graph}")
        found = matches[0] if matches else None
    if found is not None and graph in missing:
        raise ValueError(f"{where}: graph {graph} has a render but is listed in missing.json")
    return found


VALIDATION_STATUSES = ("new_verified", "reused_validated", "reused_revalidated")


def render_validation(directory, renders, cells, families, drawings):
    """Check the optional renders/validation.json: every family slot (cell family or maximal integral family) lists
    exactly its representative graphs, each drawn; every added drawing is in the manifest with the same file, SHA-256 and
    cell and passed every HEPKit check (re-import, loop count, names, model fingerprint, self-contained SVG). Returns the
    public slot summary, or None without the file."""
    path = directory / "renders" / "validation.json"
    if not path.is_file():
        return None
    where = "renders/validation.json"
    document = json.loads(path.read_bytes())
    if not isinstance(document, dict) or document.get("schema") != "pp-tth-render-validation-v1":
        raise ValueError(f"{where}: expected schema pp-tth-render-validation-v1")
    statement = text_value(document, "statement", where)
    manifest = json.loads((directory / "renders" / "render-manifest.json").read_bytes())["renders"]
    by_graph = {entry["graph_id"]: entry for entry in manifest}
    added = object_list(document.get("added"), f"{where} added")
    for entry in added:
        label = f"{where} added {entry.get('graph_id')}"
        listed = by_graph.get(entry.get("graph_id"))
        if listed is None or any(listed.get(key) != entry.get(key) for key in ("file", "sha256", "cell")):
            raise ValueError(f"{label}: not in render-manifest.json with the same file, sha256 and cell")
        checks = entry.get("checks")
        if entry.get("result") != "passed" or not isinstance(checks, dict) or not checks or \
                not all(value is True for value in checks.values()) or entry.get("loop_count") != 2:
            raise ValueError(f"{label}: every HEPKit check must pass (two loops)")
        if (entry["cell"], entry["graph_id"]) not in renders:
            raise ValueError(f"{label}: no render")
    expected, cells_of = {}, {}
    for cell in cells:
        for family in cell["families"]:
            expected[f"cell:{cell['cell']}:{family['id']}"] = [graph["id"] for graph in family["representative_graphs"]]
            cells_of[f"cell:{cell['cell']}:{family['id']}"] = cell["cell"]
    for family in (families or {}).get("maximal_families", []):
        graph = family.get("representative_graph")
        if not graph:
            raise ValueError(f"{where}: maximal family {family['id']} has no representative graph")
        expected[f"maximal:{family['id']}"] = [graph["id"]]
        cells_of[f"maximal:{family['id']}"] = graph["cell"]
    slots = object_list(document.get("slots"), f"{where} slots")
    seen = {}
    for slot in slots:
        label = f"{where} slot {slot.get('slot')}"
        key = f"cell:{slot.get('cell')}:{slot.get('family')}" if slot.get("kind") == "cell" else f"maximal:{slot.get('family')}"
        targets = object_list(slot.get("targets"), label)
        if slot.get("slot") != key or key in seen or cells_of.get(key) != slot.get("cell") or expected.get(key) != [target.get("graph_id") for target in targets]:
            raise ValueError(f"{label}: does not list the representative graphs of that family")
        for target in targets:
            if target.get("status") not in VALIDATION_STATUSES or target["graph_id"] not in drawings:
                raise ValueError(f"{label}: target {target.get('graph_id')} is not drawn or has an unknown status")
        seen[key] = targets
    if set(seen) != set(expected):
        raise ValueError(f"{where}: slots must cover every family exactly once ({len(seen)} of {len(expected)})")
    new = {entry["graph_id"] for entry in added}
    flagged = {target["graph_id"] for targets in seen.values() for target in targets if target["status"] == "new_verified"}
    if new != flagged:
        raise ValueError(f"{where}: the added drawings and the new_verified targets differ")
    summary = {"slots": len(seen), "cell_slots": sum(key.startswith("cell:") for key in seen),
               "maximal_slots": sum(key.startswith("maximal:") for key in seen),
               "representative_positions": sum(len(targets) for targets in seen.values()),
               "distinct_graphs": len({target["graph_id"] for targets in seen.values() for target in targets}),
               "added": len(new)}
    if document.get("summary") != summary:
        raise ValueError(f"{where}: summary {document.get('summary')} disagrees with the slots {summary}")
    return {**summary, "statement": statement}


def coverage_key(family):
    count, progress = family["count"], family["progress"]
    reached = 0
    key = []
    for state in STATES[:-1]:
        reached += progress[state]
        key.append(reached / count)
    return (*key, -count, family["id"])


ITEM_NOTES = {"computed privately; independent review pending", "production running"}
# What a graph waits on is plain prose: no task keys, job or account numbers, commit hashes, file names or ledger words.
WAIT_FORBIDDEN = re.compile(r"\b[A-Za-z]+[-_]\d+\b|\b\d{4,}\b|\b[0-9a-f]{7,40}\b|@|\.(?:jsonl?|md|py)\b|"
                            r"\b(?:ledger|handoff|account|job|slurm|task|batch|native|parent|exterior)\b", re.I)


def read_items(path, families, total, where):
    """Recount the per-graph table (one JSON object per graph with its family and status); return its rows
    grouped by family as {family id: [{id, name, status, note}]}."""
    seen = {}
    tallies = {family["id"]: dict.fromkeys(STATES, 0) for family in families}
    rows = {family["id"]: [] for family in families}
    for number, line in enumerate(path.read_text().splitlines(), 1):
        if not line.strip():
            continue
        row = json.loads(line)
        label = f"{where} items line {number}"
        graph = first_key(row, ("graph_id", "id", "graph"), label)
        if graph in seen:
            raise ValueError(f"{label}: graph {graph} is listed twice (families {seen[graph]} and {row.get('family')})")
        if row.get("family") not in tallies or row.get("status") not in STATES:
            raise ValueError(f"{label}: unknown family or status")
        note = row.get("note")
        if note is not None and note not in ITEM_NOTES or (note is not None) != (row["status"] == "in_progress"):
            raise ValueError(f"{label}: an in-progress graph carries exactly one of the public notes "
                             f"{sorted(ITEM_NOTES)}, other graphs none")
        keys = {"graph_id", "id", "graph", "name", "family", "status", "note", "group", "integral_family", "waits_on", "since"}
        if set(row) - keys:
            raise ValueError(f"{label}: unexpected keys {sorted(set(row) - keys)}")
        waits, since = row.get("waits_on"), row.get("since")
        if (waits is None) != (since is None) or since is not None and not re.fullmatch(r"\d{4}-\d{2}-\d{2}", str(since)):
            raise ValueError(f"{label}: waits_on and since (YYYY-MM-DD) come together")
        if note is not None and waits is None or waits is not None and row["status"] not in ("in_progress", "partial"):
            raise ValueError(f"{label}: an in-progress graph says what it waits on; complete and not-started graphs do not")
        if waits is not None and WAIT_FORBIDDEN.search(text_value(row, "waits_on", label)):
            raise ValueError(f"{label}: waits_on must be plain prose without task keys, numbers, hashes or file names")
        family_id = row.get("integral_family")
        if family_id is not None and not re.fullmatch(r"M[0-9a-f]{10}", str(family_id)):
            raise ValueError(f"{label}: integral_family must be null or a maximal family id")
        seen[graph] = row["family"]
        tallies[row["family"]][row["status"]] += 1
        entry = {"id": graph, "name": text_value(row, "name", label, optional=True), "status": row["status"], "note": note}
        if "group" in row:
            entry.update(group=text_value(row, "group", label), integral_family=family_id)
        if waits is not None:
            entry.update(waits_on=waits.strip(), since=since)
        rows[row["family"]].append(entry)
    if len(seen) != total:
        raise ValueError(f"{where}: items table lists {len(seen)} graphs, not the total {total}")
    for family in families:
        if tallies[family["id"]] != family["progress"]:
            raise ValueError(f"{where}: items table disagrees with the progress of family {family['id']}")
    order = {state: index for index, state in enumerate(STATES)}
    for graphs in rows.values():
        graphs.sort(key=lambda graph: (order[graph["status"]], graph["name"] or "", graph["id"]))
    return rows


def graph_view(document, cell, milestone, renders, pins, items, missing=frozenset(), drawings_out=None):
    where = f"{cell}.json"
    if document.get("schema") != "pp-tth-remaining-inventory-v1":
        raise ValueError(f"{where}: unsupported schema {document.get('schema')!r}")
    if document.get("cell") != cell:
        raise ValueError(f"{where}: names cell {document.get('cell')!r}")
    unit = document.get("unit")
    qualified = re.fullmatch(r"graphs\s*\((.+)\)", unit.strip(), re.DOTALL) if isinstance(unit, str) else None
    if unit != "graphs" and not qualified:
        raise ValueError(f"{where}: the graph view counts graphs (optionally 'graphs (qualifier)')")
    unit_note = qualified.group(1).strip() if qualified else None
    as_of = as_of_value(document, pins, where)
    head = as_of["origin_main"]
    total_record = document.get("total")
    if not isinstance(total_record, dict):
        raise ValueError(f"{where}: missing total")
    total = {"count": count_value(total_record.get("count"), f"{where} total", 1),
             "how_counted": text_value(total_record, "how_counted", f"{where} total"),
             "source": pinned_source(total_record.get("source"), head, pins, f"{where} total", counted=False)}
    families, graphs = [], {}
    for index, record in enumerate(object_list(document.get("families"), f"{where} families")):
        label = f"{where} family {record.get('id', index)}"
        if not kebab(record.get("id")):
            raise ValueError(f"{label}: family id must be kebab-case")
        count = count_value(record.get("count"), label, 1)
        status = record.get("status")
        if status not in STATES:
            raise ValueError(f"{label}: unknown status {status!r}")
        progress = progress_value(record.get("progress"), count, label)
        if (status == "complete") != (progress["complete"] == count) or \
                (status == "not_started") != (progress["not_started"] == count):
            raise ValueError(f"{label}: status {status} contradicts its progress")
        drawings = object_list(record.get("representative_graphs"), f"{label} representative_graphs")
        if not 1 <= len(drawings) <= 3:
            raise ValueError(f"{label}: give 1 to 3 representative graphs")
        representative = []
        for graph in drawings:
            graph_id = text_value(graph, "id", f"{label} representative graph")
            if graph_id in graphs:
                raise ValueError(f"{label}: graph {graph_id} also represents family {graphs[graph_id]}; "
                                 "families overlap")
            graphs[graph_id] = record["id"]
            name = text_value(graph, "name", f"{label} graph {graph_id}", optional=True)
            svg = find_render(renders, cell, graph_id, f"{label} graph {graph_id}", missing)
            entry = {"id": graph_id, "name": name,
                     "generation_set": text_value(graph, "generation_set", f"{label} graph {graph_id}"),
                     "why": text_value(graph, "why", f"{label} graph {graph_id}")}
            if drawings_out is None:
                entry["svg"] = svg
            else:
                entry["drawn"] = svg is not None
                if svg is not None:
                    drawings_out[graph_id] = svg
            representative.append(entry)
        drawn = [graph for graph in representative if graph.get("drawn", graph.get("svg") is not None)]
        if not drawn and not all(graph["id"] in missing for graph in representative):
            raise ValueError(f"{label}: no representative graph is drawn")
        flights = flight_list(record.get("in_flight"), label)
        families.append({
            "id": record["id"], "title": text_value(record, "title", label),
            "description": text_value(record, "description", label), "count": count, "status": status,
            "progress": progress, "public": public_list(record.get("public"), head, pins, label),
            "in_flight": flights, "tags": [tag for tag in FLIGHT_TAGS if any(tag in row["tags"] for row in flights)],
            "remains": text_value(record, "remains", label), "needs": text_list(record.get("needs"), f"{label} needs"),
            "representative_graphs": representative,
            **dict(zip(("sources", "private_sources"), source_list(record.get("sources"), head, pins, label)))})
    if not families:
        raise ValueError(f"{where}: no families")
    ids = [family["id"] for family in families]
    if len(set(ids)) != len(ids):
        raise ValueError(f"{where}: duplicate family id; families overlap")
    family_sum = sum(family["count"] for family in families)
    if family_sum != total["count"]:
        raise ValueError(f"{where}: family counts sum to {family_sum}, not the total {total['count']}")
    consistency = document.get("consistency")
    unclassified = next((family["count"] for family in families if family["id"] == "unclassified"), 0)
    if not isinstance(consistency, dict) or consistency.get("family_counts_sum") != family_sum or \
            consistency.get("equals_total") is not True or consistency.get("unclassified") != unclassified or \
            consistency.get("overlaps") != []:
        raise ValueError(f"{where}: consistency block must record the family sum, equals_total true, "
                         "the unclassified count and no overlaps")
    if items is not None:
        listed = read_items(items, families, total["count"], where)
        for family in families:
            family["graphs"] = listed[family["id"]]
    families.sort(key=coverage_key)
    tally = {state: sum(family["progress"][state] for family in families) for state in STATES}
    recorded = consistency.get("status_totals")
    if recorded is not None and {state: recorded.get(state, 0) for state in STATES} != tally or \
            recorded is not None and not set(recorded) <= set(STATES):
        raise ValueError(f"{where}: consistency.status_totals {recorded} disagrees with the families {tally}")
    return {"cell": cell, "channel": milestone["channel"], "flavour": milestone["flavour"],
            "milestone_status": milestone["status"], "as_of": as_of, "unit": "graphs", "unit_note": unit_note,
            "total": total,
            "tally": tally, "families": families, "caveats": text_list(document.get("caveats", []), f"{where} caveats")}


def ingredient_view(document, milestones, pins):
    where = "ingredients.json"
    if document.get("schema") != "pp-tth-remaining-ingredients-v1":
        raise ValueError(f"{where}: unsupported schema {document.get('schema')!r}")
    as_of = as_of_value(document, pins, where)
    head = as_of["origin_main"]
    rows = []
    for index, record in enumerate(object_list(document.get("ingredients"), f"{where} ingredients")):
        label = f"{where} ingredient {record.get('id', index)}"
        if not kebab(record.get("id")):
            raise ValueError(f"{label}: ingredient id must be kebab-case")
        if record.get("kind") not in INGREDIENT_KINDS or record.get("unit") not in INGREDIENT_UNITS:
            raise ValueError(f"{label}: unknown kind or unit")
        count = count_value(record.get("count"), label, 1)
        blocks = text_list(record.get("blocks_cells"), f"{label} blocks_cells")
        if not set(blocks) <= milestones.keys():
            raise ValueError(f"{label}: blocks unknown cells {sorted(set(blocks) - milestones.keys())}")
        costs = []
        for number, cost in enumerate(object_list(record.get("measured_cost"), f"{label} measured_cost")):
            entry = f"{label} cost {number}"
            if not numeric(cost.get("value")) or cost.get("unit") not in COST_UNITS:
                raise ValueError(f"{entry}: expected a finite value in {', '.join(COST_UNITS)}")
            if "estimate" in cost and type(cost["estimate"]) is not bool:
                raise ValueError(f"{entry}: estimate must be true or false")
            what, source = text_value(cost, "what", entry), text_value(cost, "source", entry)
            estimate = cost.get("estimate", False) or bool(re.search(r"\b(estimat|extrapolat)", what + " " + source,
                                                                     re.IGNORECASE))
            costs.append({"what": what, "value": cost["value"], "unit": cost["unit"], "source": source,
                          "estimate": estimate})
        rows.append({
            "id": record["id"], "kind": record["kind"], "title": text_value(record, "title", label),
            "description": text_value(record, "description", label), "unit": record["unit"], "count": count,
            "progress": progress_value(record.get("progress"), count, label),
            "public": public_list(record.get("public"), head, pins, label),
            "in_flight": flight_list(record.get("in_flight"), label),
            "remains": text_value(record, "remains", label), "blocks_cells": blocks, "measured_cost": costs,
            **dict(zip(("sources", "private_sources"), source_list(record.get("sources"), head, pins, label)))})
    ids = [row["id"] for row in rows]
    if not rows or len(set(ids)) != len(ids):
        raise ValueError(f"{where}: expected ingredients with unique ids")
    return {"as_of": as_of, "rows": rows, "caveats": text_list(document.get("caveats", []), f"{where} caveats")}


def labelled_counts(value, where, labels):
    """A block of non-negative integer counts plus a text 'label' that must be one of the declared labels."""
    if not isinstance(value, dict):
        raise ValueError(f"{where}: expected an object of counts")
    out = {}
    for key, item in value.items():
        if key in ("label", "published_label", "unit"):
            out[key] = text_value(value, key, where)
        else:
            out[key] = count_value(item, f"{where}.{key}")
    if "label" not in out or not any(out["label"].startswith(text) for text in labels.values()):
        raise ValueError(f"{where}: every count block carries one of the declared labels")
    return out


AUDIT_COUNTS = ("new_genuine_upper", "factorised_upper", "in_published_families", "not_in_published_upper",
                "first_families_for_half", "first_families_masters_upper", "elliptic_flag_classes")


def master_audit(value, masters, labels, where):
    """An independent audit of the producer's master counts: the audited upper counts, the verdict, a plain statement and
    what the audit did not check. With it the total carries the 'audited_upper' label; the producer's number stays in the
    data and an audited upper count may not exceed it."""
    if value is None:
        return None
    label = f"{where} totals.masters.audit"
    if not isinstance(value, dict) or masters.get("label") != labels.get("audited_upper"):
        raise ValueError(f"{label}: an audited master count carries the 'audited_upper' label and an audit object")
    out = {key: text_value(value, key, label) for key in ("record", "verdict", "statement", "estimate")}
    if not re.fullmatch(r"[0-9a-f]{64}", str(value.get("sha256"))):
        raise ValueError(f"{label}: sha256 of the audit record required")
    out["sha256"] = value["sha256"]
    out.update({key: count_value(value.get(key), f"{label}.{key}") for key in AUDIT_COUNTS})
    if out["new_genuine_upper"] > count_value(masters.get("new_genuine_up_to_crossings"), f"{label} producer count"):
        raise ValueError(f"{label}: the audited upper count exceeds the producer's count")
    if out["in_published_families"] + out["not_in_published_upper"] > masters["new_genuine_up_to_crossings"]:
        raise ValueError(f"{label}: published and unpublished parts exceed the producer's count")
    out["not_checked"] = text_list(value.get("not_checked"), f"{label}.not_checked")
    if not out["not_checked"]:
        raise ValueError(f"{label}: say what the audit did not check")
    return out


def cell_progress(value, where, cells):
    """{cell: {graphs, progress}} restricted to the graph-view cells; returns it validated."""
    if not isinstance(value, dict) or not set(value) <= cells:
        raise ValueError(f"{where}: by_cell must name graph-view cells only")
    return {cell: {"graphs": count_value(entry.get("graphs"), f"{where} {cell}", 1),
                   "progress": progress_value(entry.get("progress"), entry.get("graphs"), f"{where} {cell}")}
            for cell, entry in value.items()}


WORK_STATES = ("not started", "plan", "pilot", "production", "done", "public")
MASTER_COUNT_KEYS = ("masters_one_per_function_class", "new_genuine_masters", "sector_classes_nonzero",
                     "shared_with_published_T1_T2_ZT2")


def integral_family_details(record, label, labels, head, pins, by_id):
    """Readable name, reduction and masters state, work in flight, order of attack and the inventory families of one
    maximal family. Master counts stay labelled unaudited unless an audit by another worker is on record."""
    work = {}
    for key in ("reduction", "masters"):
        entry = record.get(key)
        if not isinstance(entry, dict) or entry.get("state") not in WORK_STATES:
            raise ValueError(f"{label}: {key}.state must be one of {', '.join(WORK_STATES)}")
        work[key] = {"state": entry["state"], "detail": text_value(entry, "detail", f"{label} {key}")}
    masters = record["masters"]
    counts = masters.get("counts")
    if not isinstance(counts, dict) or set(counts) != set(MASTER_COUNT_KEYS):
        raise ValueError(f"{label}: masters.counts must give {', '.join(MASTER_COUNT_KEYS)}")
    work["masters"]["counts"] = {key: count_value(counts[key], f"{label} masters", 0) for key in MASTER_COUNT_KEYS}
    work["masters"]["label"] = text_value(masters, "label", f"{label} masters")
    if work["masters"]["label"] != labels["unaudited"] and "audited by" not in work["masters"]["label"]:
        raise ValueError(f"{label}: master counts carry the unaudited label until an audit by another worker is on record")
    if masters.get("published") is not None:
        published = masters["published"]
        if not isinstance(published, dict) or published.get("label") != labels.get("published"):
            raise ValueError(f"{label}: published master counts carry the 'published' label")
        work["masters"]["published"] = {key: (count_value(value, f"{label} published", 0) if key != "label" else value)
                                        for key, value in published.items()}
    flights = []
    for index, item in enumerate(object_list(record.get("in_flight", []), f"{label} in_flight")):
        what = text_value(item, "what", f"{label} in_flight {index}")
        since = item.get("since")
        if WAIT_FORBIDDEN.search(what) or "ledger_key" in item or not re.fullmatch(r"\d{4}-\d{2}-\d{2}", str(since)):
            raise ValueError(f"{label} in_flight {index}: plain prose with a since date (YYYY-MM-DD), no task keys or numbers")
        flights.append({"what": what, "since": since})
    unlocks = record.get("unlocks")
    if not isinstance(unlocks, dict) or unlocks.get("label") != labels["unaudited"]:
        raise ValueError(f"{label}: the order of attack is an unaudited producer count")
    representative = record.get("representative_graph")
    if not isinstance(representative, dict) or representative.get("cell") not in by_id:
        raise ValueError(f"{label}: representative_graph needs a cell of the graph views")
    names = {graph["id"]: graph.get("name") for family in by_id[representative["cell"]]["families"]
             for graph in family.get("graphs") or []}
    if names and names.get(representative.get("id")) != representative.get("name"):
        raise ValueError(f"{label}: representative graph {representative.get('name')} is not that graph of {representative['cell']}")
    inventory = record.get("inventory_families")
    if not isinstance(inventory, dict) or set(inventory) - set(by_id):
        raise ValueError(f"{label}: inventory_families must be keyed by cell")
    for cell, families in inventory.items():
        known = {family["id"] for family in by_id[cell]["families"]}
        if not isinstance(families, dict) or set(families) - known:
            raise ValueError(f"{label}: inventory_families of {cell} names an unknown family")
    return {"title": text_value(record, "title", label), **work, "in_flight": flights,
            "completed": public_list(record.get("completed", []), head, pins, label),
            "unlocks": {"order_step": count_value(unlocks.get("order_step"), f"{label} unlocks", 1),
                        "graphs_newly_unlocked": count_value(unlocks.get("graphs_newly_unlocked"), f"{label} unlocks", 0),
                        "label": unlocks["label"]},
            "representative_graph": {"id": text_value(representative, "id", label), "name": text_value(representative, "name", label),
                                     "cell": representative["cell"]},
            "inventory_families": {cell: {family: count_value(n, label, 1) for family, n in families.items()}
                                   for cell, families in inventory.items()}}


def work_key(family):
    """Families with work beyond planning first, then the most graphs."""
    busy = family.get("reduction", {}).get("state", "not started") != "not started" or \
        family.get("masters", {}).get("state") in ("pilot", "production", "done")
    return (not busy, -family["count"], family["id"])


# Family pipeline (coordinator brief, 10 Dec 2026): one row per maximal family in the order of attack, one state per
# stage. A state comes only from a public commit on origin/main; without a record a stage is "not started". Work in
# flight is listed with the family and never sets a state.
# Stage ids and the state vocabulary are unchanged since 10 Dec 2026; titles and meanings follow the combined reduction
# strategy of 11 Dec 2026 (reduction coupled to the exact numerators, per crossing chart).
PIPELINE_STAGES = (
    ("numerators", "Numerators", "exact Born-projected numerators (and exact demand word lists) of the family, per crossing chart"),
    ("reduction", "Combined reduction", "numerator-coupled IBP reduction (demand-driven word tables or direct Born-projected master-coefficient "
     "reduction, select-once/restore-only) to master integrals"),
    ("differential_equations", "Differential equations", "differential equations of the master integrals and transport across crossing charts"),
    ("boundary", "Boundary values", "master-integral boundary values at a starting point, carried to the physical points"),
)
PIPELINE_STATES = ("not started", "partial", "public")
PIPELINE_FILE = "family-pipeline.json"
# The optional strategy block says how the reductions are organised. An item is either public (pinned like any public
# entry) or not yet public (work in flight: it sets no stage state and counts no graph). Plain prose without account
# labels, scheduler words or e-mail-like strings.
STRATEGY_BASES = ("public", "not yet public")
STRATEGY_FORBIDDEN = re.compile("@|" + WAIT_FORBIDDEN.pattern[WAIT_FORBIDDEN.pattern.index(r"\b(?:"):], re.I)
STRATEGY_LABELS = re.compile(r"\b([ACDEFGHIJLMNOPQ])\1\b")  # two-letter account labels (doubled capitals)
STRATEGY_TRACK_LIMIT, STRATEGY_HEADLINE_LIMIT = 24, 200


def plain_strategy_text(text):
    return not STRATEGY_FORBIDDEN.search(text) and not STRATEGY_LABELS.search(text)


def strategy_view(spec, head, pins, where):
    """Validate the optional strategy block of the family pipeline."""
    if not isinstance(spec, dict):
        raise ValueError(f"{where}: expected an object with a title, a summary and items")
    title, summary = text_value(spec, "title", where), text_value(spec, "summary", where)
    items, seen = [], set()
    for index, item in enumerate(object_list(spec.get("items"), f"{where} items")):
        here = f"{where} item {index}"
        ident = item.get("id")
        if not isinstance(ident, str) or not re.fullmatch(r"[a-z0-9]+(?:-[a-z0-9]+)*", ident) or ident in seen:
            raise ValueError(f"{here}: needs a unique kebab-case id")
        seen.add(ident)
        basis = item.get("basis")
        if basis not in STRATEGY_BASES:
            raise ValueError(f"{here}: basis must be one of {', '.join(STRATEGY_BASES)}")
        row = {"id": ident, "title": text_value(item, "title", here), "text": text_value(item, "text", here), "basis": basis}
        # Optional one-line summary for the summary card at the top of the page: a short track tag and a headline.
        for key, limit in (("track", STRATEGY_TRACK_LIMIT), ("headline", STRATEGY_HEADLINE_LIMIT)):
            if item.get(key) is not None:
                value = text_value(item, key, here)
                if len(value) > limit:
                    raise ValueError(f"{here}: {key} must be at most {limit} characters")
                row[key] = value
        if basis == "public":
            row["public"] = public_list(item.get("public"), head, pins, here)
            if not row["public"]:
                raise ValueError(f"{here}: a public item cites at least one public commit and path")
        elif item.get("public"):
            raise ValueError(f"{here}: an item that is not yet public cites no public record")
        if not all(plain_strategy_text(text) for text in (row["title"], row["text"], row.get("track", ""), row.get("headline", ""))):
            raise ValueError(f"{here}: plain prose, no account labels, scheduler words or e-mail-like strings")
        items.append(row)
    if not items:
        raise ValueError(f"{where}: at least one item")
    if not all(plain_strategy_text(text) for text in (title, summary)):
        raise ValueError(f"{where}: plain prose, no account labels, scheduler words or e-mail-like strings")
    return {"title": title, "summary": summary, "items": items}
GAUGE_DEPENDENT = re.compile(r"gauge[- ]dependent|gauge- and reference-dependent|not gauge invariant", re.I)


def pipeline_view(spec, maximal, head, pins):
    where = "families.json pipeline"
    if not isinstance(spec, dict):
        raise ValueError(f"{where}: expected an object with a label and records")
    label = text_value(spec, "label", where)
    if "public commit" not in label or "not started" not in label:
        raise ValueError(f"{where}: the label must say that states come only from public commits")
    families = {family["id"]: family for family in maximal}
    stage_ids = [stage for stage, _, _ in PIPELINE_STAGES]
    records = {}
    for index, record in enumerate(object_list(spec.get("records", []), f"{where} records")):
        here = f"{where} record {index}"
        if record.get("family") not in families or record.get("stage") not in stage_ids:
            raise ValueError(f"{here}: unknown family or stage")
        if record.get("state") not in PIPELINE_STATES[1:]:
            raise ValueError(f"{here}: a public record sets the state partial or public")
        if WAIT_FORBIDDEN.search(record.get("what", "")):
            raise ValueError(f"{here}: plain prose, no task keys")
        item = {key: record[key] for key in ("what", "commit", "path", "board_post", "scope") if key in record}
        if not item.get("commit") or not item.get("path"):
            raise ValueError(f"{here}: every state needs a public commit and path")
        row = public_list([item], head, pins, here)[0]
        records.setdefault((record["family"], record["stage"]), []).append((record["state"], row))
    ordered = sorted(maximal, key=lambda family: (family["unlocks"]["order_step"], family["id"]))
    if [family["unlocks"]["order_step"] for family in ordered] != list(range(1, len(ordered) + 1)):
        raise ValueError(f"{where}: the order of attack must number the families 1 to {len(ordered)} once each")
    rows = []
    for family in ordered:
        stages = {}
        for stage in stage_ids:
            found = records.get((family["id"], stage), [])
            states = {state for state, _ in found}
            stages[stage] = {"state": "public" if "public" in states else "partial" if found else "not started",
                             "records": [row for _, row in found]}
        progress = family["progress"]
        values = "public" if progress["complete"] == family["count"] else \
            "partial" if progress["complete"] or progress["partial"] else "not started"
        rows.append({"family": family["id"], "order_step": family["unlocks"]["order_step"], "title": family["title"],
                     "lines": family["lines"], "top_lines": family["top_lines"], "planar": family["planar"],
                     "graphs": family["count"], "stages": stages,
                     "graph_values": {"state": values, "complete": progress["complete"], "partial": progress["partial"]}})
        family["pipeline"] = {"stages": stages, "graph_values": rows[-1]["graph_values"]}
    view = {"schema": "pp-tth-family-pipeline-v1", "label": label,
            "stages": [{"id": stage, "title": title, "meaning": meaning} for stage, title, meaning in PIPELINE_STAGES],
            "states": list(PIPELINE_STATES), "order": "order of attack (greedy order of the family study; " +
            ordered[0]["unlocks"]["label"] + ")"}
    if spec.get("strategy") is not None:
        view["strategy"] = strategy_view(spec["strategy"], head, pins, f"{where} strategy")
    view["rows"] = rows
    return view


def family_view(document, cells, pins):
    """Validate families.json (graphs grouped by treatment and by maximal two-loop integral family) against
    the graph views: every graph once per partition, every per-cell sum equal to the cell's own tally."""
    where = "families.json"
    if document.get("schema") != "pp-tth-remaining-inventory-v1" or document.get("view") != "families":
        raise ValueError(f"{where}: expected the families view of pp-tth-remaining-inventory-v1")
    as_of = as_of_value(document, pins, where)
    labels = document.get("labels")
    if not isinstance(labels, dict) or not {"counted", "assigned", "unaudited"} <= set(labels):
        raise ValueError(f"{where}: labels must define counted, assigned and unaudited")
    labels = {key: text_value(labels, key, f"{where} labels") for key in labels}
    if "unaudited producer count" not in labels["unaudited"] or "assign" not in labels["assigned"]:
        raise ValueError(f"{where}: the unaudited and assigned labels must say so")
    by_id = {cell["cell"]: cell for cell in cells}
    recorded = cell_progress(document.get("cells"), f"{where} cells", set(by_id))
    if set(recorded) != set(by_id):
        raise ValueError(f"{where}: must cover exactly the graph-view cells")
    for cell, entry in recorded.items():
        if entry["graphs"] != by_id[cell]["total"]["count"] or entry["progress"] != by_id[cell]["tally"]:
            raise ValueError(f"{where}: cell {cell} disagrees with its graph view")
    all_graphs = sum(cell["total"]["count"] for cell in cells)
    totals_in = document.get("totals")
    if not isinstance(totals_in, dict):
        raise ValueError(f"{where}: missing totals")
    masters_in = dict(totals_in.get("masters") or {})
    audit = master_audit(masters_in.pop("audit", None), masters_in, labels, where)
    totals = {key: labelled_counts(masters_in if key == "masters" else totals_in.get(key), f"{where} totals.{key}", labels)
              for key in ("graphs", "families", "graphs_by_family_coverage", "sectors", "masters")}
    if totals["graphs"].get("all") != all_graphs:
        raise ValueError(f"{where}: totals.graphs.all is not the sum of the cells ({all_graphs})")
    if audit is None and totals["masters"]["label"] != labels["unaudited"]:
        raise ValueError(f"{where}: master counts must carry the unaudited producer-count label until an audit is on record")
    if audit is not None:
        totals["masters"]["audit"] = audit

    def partition(rows, where_rows, total, count_key):
        summed = {cell: dict.fromkeys(STATES, 0) for cell in by_id}
        graphs = 0
        for row in rows:
            graphs += row[count_key]
            for cell, entry in row["by_cell"].items():
                for state in STATES:
                    summed[cell][state] += entry["progress"][state]
            if {state: sum(entry["progress"][state] for entry in row["by_cell"].values()) for state in STATES} \
                    != row["progress"]:
                raise ValueError(f"{where_rows} {row['id']}: by_cell does not add up to its progress")
        if graphs != total:
            raise ValueError(f"{where_rows}: counts sum to {graphs}, not {total}")
        return summed

    groups = []
    for index, record in enumerate(object_list(document.get("groups"), f"{where} groups")):
        label = f"{where} group {record.get('id', index)}"
        if not kebab(record.get("id")) or record.get("unit") != "graphs":
            raise ValueError(f"{label}: expected a kebab-case id counting graphs")
        count = count_value(record.get("count"), label, 1)
        group = {"id": record["id"], "title": text_value(record, "title", label),
                 "description": text_value(record, "description", label), "count": count,
                 "count_label": text_value(record, "count_label", label),
                 "progress": progress_value(record.get("progress"), count, label),
                 "by_cell": cell_progress(record.get("by_cell"), f"{label} by_cell", set(by_id)),
                 "exact_zero": record.get("exact_zero") is True}
        if group["count_label"] != labels["counted"]:
            raise ValueError(f"{label}: group counts are audited counts")
        group["public"] = public_list(record.get("public", []), as_of["origin_main"], pins, label)
        if group["exact_zero"] and group["progress"]["not_started"] != count and \
                not (group["public"] and group["progress"]["complete"] == count):
            raise ValueError(f"{label}: exact zeros without a public record stay not started")
        groups.append(group)
    summed = partition(groups, f"{where} groups", all_graphs, "count")
    if any(summed[cell] != by_id[cell]["tally"] for cell in by_id):
        raise ValueError(f"{where}: the groups do not reproduce the per-cell tallies")
    family_group = [group for group in groups if group["id"] == "two-loop-families"]
    if len(family_group) != 1:
        raise ValueError(f"{where}: expected one two-loop-families group")
    maximal = []
    for index, record in enumerate(object_list(document.get("maximal_families"), f"{where} maximal_families")):
        label = f"{where} maximal family {record.get('id', index)}"
        if not isinstance(record.get("id"), str) or not re.fullmatch(r"M[0-9a-f]{10}", record["id"]):
            raise ValueError(f"{label}: unexpected id")
        count = count_value(record.get("graphs_assigned"), label, 1)
        if record.get("graphs_assigned_label") != labels["assigned"]:
            raise ValueError(f"{label}: per-family graph counts carry the 'assigned' label")
        maximal.append({"id": record["id"], "kind": text_value(record, "kind", label),
                        "lines": count_value(record.get("n_lines"), label, 1),
                        "top_lines": count_value(record.get("n_top_lines"), label),
                        "planar": record.get("planar") is True, "count": count,
                        "progress": progress_value(record.get("progress"), count, label),
                        "by_cell": cell_progress(record.get("by_cell"), f"{label} by_cell", set(by_id))})
        if "title" in record:
            maximal[-1].update(integral_family_details(record, label, labels, as_of["origin_main"], pins, by_id))
            for cell, families in maximal[-1]["inventory_families"].items():
                if sum(families.values()) != maximal[-1]["by_cell"].get(cell, {"graphs": 0})["graphs"]:
                    raise ValueError(f"{label}: inventory families of {cell} do not add up to its graphs there")
    detailed = sum("title" in family for family in maximal)
    if detailed not in (0, len(maximal)):
        raise ValueError(f"{where}: every maximal family or none carries its title, states and order of attack")
    if len(maximal) != totals["families"].get("maximal_up_to_crossings"):
        raise ValueError(f"{where}: {len(maximal)} maximal families listed, totals say "
                         f"{totals['families'].get('maximal_up_to_crossings')}")
    summed = partition(maximal, f"{where} maximal families", family_group[0]["count"], "count")
    if any(summed[cell] != family_group[0]["by_cell"].get(cell, {"progress": dict.fromkeys(STATES, 0)})["progress"]
           for cell in by_id):
        raise ValueError(f"{where}: maximal families do not reproduce the two-loop-families group per cell")
    pipeline = None
    if detailed and document.get("pipeline") is not None:
        pipeline = pipeline_view(document["pipeline"], maximal, as_of["origin_main"], pins)
        pipeline["as_of"] = as_of
        maximal.sort(key=lambda family: (family["unlocks"]["order_step"], family["id"]))
    else:
        maximal.sort(key=work_key if detailed else coverage_key)
    sources = [pinned_source(record, as_of["origin_main"], pins, f"{where} source {index}")
               for index, record in enumerate(object_list(document.get("sources"), f"{where} sources"))
               if record.get("commit") is not None]
    view = {"as_of": as_of, "labels": labels, "totals": totals, "groups": groups, "maximal_families": maximal,
            "caveats": text_list(document.get("caveats", []), f"{where} caveats"), "sources": sources}
    if pipeline is not None:
        view["pipeline"] = {key: value for key, value in pipeline.items() if key != "rows"}
        view["pipeline_file"] = pipeline
    return view


GRAPH_NAME = re.compile(r"\bD\d{3,4}\b")
NAME_LIST = r"D\d{3,4}(?:(?:\+|/|, | and | or |-|–)D\d{3,4})*"
CELL_QUALIFIER = re.compile(r"\b(gg|q q̄) (?:nₗ|n_l\^)([⁰¹²012]) graphs? (" + NAME_LIST + r")")
FILE_NAME = re.compile(r"[\w./{},+-]*\.(?:jsonl|json|md|py|rs|gz|txt|tsv|patch|sh|log|svg)\b")
NAME_SKIP = {"id", "graph_id", "path", "url", "commit", "generation_set", "name", "sha256", "board_post", "dot_path",
             "graph_references"}


def qualified_cell(channel, power):
    return f"{'gg' if channel == 'gg' else 'qqbar'}-two_loop_born-{'⁰¹²'.index(power) if power in '⁰¹²' else int(power)}"


def name_mentions(text):
    """(name, qualifying cell or None) for every graph name in a displayed text; names inside file names are not
    graph references."""
    text = FILE_NAME.sub(" ", text)
    mentions, spans = [], []
    for match in CELL_QUALIFIER.finditer(text):
        cell = qualified_cell(match.group(1), match.group(2))
        mentions.extend((name, cell) for name in GRAPH_NAME.findall(match.group(3)))
        spans.append(match.span(3))
    for match in GRAPH_NAME.finditer(text):
        if not any(start <= match.start() < end for start, end in spans):
            mentions.append((match.group(0), None))
    return mentions


def displayed_texts(value, key=None):
    if isinstance(value, dict):
        for name, item in value.items():
            if name not in NAME_SKIP and not name.startswith("name_"):
                yield from displayed_texts(item, name)
    elif isinstance(value, list):
        for item in value:
            yield from displayed_texts(item, key)
    elif isinstance(value, str):
        yield value


def check_graph_assignments(cells, families):
    """The per-graph group and integral family must reproduce the families view, cell by cell and state by state."""
    graphs = [(cell["cell"], graph) for cell in cells for family in cell["families"] for graph in family.get("graphs", [])]
    if not graphs or not all("group" in graph for _, graph in graphs):
        if any("group" in graph for _, graph in graphs):
            raise ValueError("items: every graph or none carries its treatment group")
        return
    tally = {}
    for cell, graph in graphs:
        if (graph["integral_family"] is not None) != (graph["group"] == "two-loop-families"):
            raise ValueError(f"items {cell} {graph['id']}: an integral family is given exactly for two-loop-family graphs")
        for key in (("group", graph["group"]), ("maximal", graph["integral_family"])):
            if key[1] is not None:
                tally.setdefault((key, cell), dict.fromkeys(STATES, 0))[graph["status"]] += 1
    expected = {}
    for kind, rows in (("group", families["groups"]), ("maximal", families["maximal_families"])):
        for row in rows:
            for cell, entry in row["by_cell"].items():
                if entry["graphs"]:
                    expected[((kind, row["id"]), cell)] = entry["progress"]
    if tally != expected:
        bad = sorted(str(key) for key in set(tally) | set(expected) if tally.get(key) != expected.get(key))[:5]
        raise ValueError(f"items: per-graph groups or integral families disagree with families.json at {bad}")
    members = {}
    for cell in cells:
        for family in cell["families"]:
            for graph in family.get("graphs", []):
                if graph["integral_family"]:
                    key = (graph["integral_family"], cell["cell"], family["id"])
                    members[key] = members.get(key, 0) + 1
    listed = {(row["id"], cell, family): n for row in families["maximal_families"]
              for cell, entry in row.get("inventory_families", {}).items() for family, n in entry.items()}
    if listed and listed != members:
        bad = sorted(str(key) for key in set(listed) | set(members) if listed.get(key) != members.get(key))[:5]
        raise ValueError(f"items: inventory families of the integral families disagree with the per-graph table at {bad}")


def check_graph_names(documents, cells, families_document=None):
    """Graph names are per cell (the same name is a different graph in another cell or generation). A name in a
    cell's displayed text must be a graph of that cell's list; one that sits in another family of the cell, or a
    name qualified with another cell ("gg nₗ¹ graph D0937"), must be declared in the cell's graph_references with
    the stable id it means, and the declared id must carry that name in the named cell's list."""
    names = {cell["cell"]: {graph["name"]: (graph["id"], family["id"]) for family in cell["families"]
                            for graph in family.get("graphs", []) if graph["name"]} for cell in cells}
    for cell_id, document in documents.items():
        where = f"{cell_id}.json"
        declared = {}
        for index, record in enumerate(object_list(document.get("graph_references", []), f"{where} graph_references")):
            label = f"{where} graph_references {index}"
            key = (text_value(record, "cell", label), text_value(record, "name", label))
            if key[0] not in names or names[key[0]].get(key[1], (None,))[0] != text_value(record, "graph_id", label):
                raise ValueError(f"{label}: {key[1]} is not graph {record.get('graph_id')} in the list of {key[0]}")
            declared[key] = record["graph_id"]
        used = set()

        def check(text, family, label):
            for name, cell in name_mentions(text):
                target = cell or cell_id
                if name not in names.get(target, {}):
                    raise ValueError(f"{label}: graph name {name} is not in the list of {target}; use that cell's "
                                     f"name or qualify it with its cell")
                if cell or (family is not None and names[target][name][1] != family):
                    if (target, name) not in declared:
                        raise ValueError(f"{label}: {name} is {'a graph of ' + target if cell else 'a graph of family ' + names[target][name][1]}"
                                         f"; declare the graph it means in graph_references")
                    used.add((target, name))

        for key in ("caveats",):
            for text in displayed_texts(document.get(key, [])):
                check(text, None, f"{where} {key}")
        for text in displayed_texts(document.get("total", {})):
            check(text, None, f"{where} total")
        for family in document.get("families", []):
            for text in displayed_texts(family):
                check(text, family.get("id"), f"{where} family {family.get('id')}")
        if set(declared) - used:
            raise ValueError(f"{where}: graph_references declares unused names {sorted(n for _, n in set(declared) - used)}")
    if families_document is not None:
        for text in displayed_texts({key: families_document.get(key) for key in ("groups", "maximal_families", "caveats")}):
            for name, cell in name_mentions(text):
                if cell is None or name not in names.get(cell, {}):
                    raise ValueError(f"families.json: graph name {name} must be qualified with the cell whose list has it")


# Lines written before the append rule (10 Dec 2026): the second dashboard update repeated the first one's counts.
LEGACY_REPEATS = {"f1dab3cd049c4e3c048762ed94e2c58af34e6698"}


def read_history(path, cells, pins):
    """The dated progress log, appended and never rewritten. A line is appended for a cell only when its counts or
    its inventory change, so a line equal to the previous line of its cell is an error (except the legacy repeats).
    The newest line of each cell must equal what the page shows now."""
    if not path.is_file():
        raise ValueError("remaining/: missing history.jsonl")
    by_id = {cell["cell"]: cell for cell in cells}
    rows, latest = [], {}
    for number, line in enumerate(path.read_text().splitlines(), 1):
        where = f"history.jsonl line {number}"
        record = json.loads(line)
        if set(record) != {"date", "origin_main", "inventory_as_of", "cell", *STATES}:
            raise ValueError(f"{where}: expected date, origin_main, inventory_as_of, cell and the four counts")
        if record["cell"] not in by_id or not re.fullmatch(r"\d{4}-\d{2}-\d{2}", str(record["date"])):
            raise ValueError(f"{where}: unknown cell or bad date")
        if rows and record["date"] < rows[-1]["date"]:
            raise ValueError(f"{where}: lines must be in date order")
        pins.commit(record["origin_main"], where)
        pins.within(record["inventory_as_of"], record["origin_main"], where)
        row = {"date": record["date"], "origin_main": record["origin_main"],
               "inventory_as_of": record["inventory_as_of"], "cell": record["cell"],
               **{state: count_value(record[state], f"{where} {state}") for state in STATES}}
        previous = latest.get(row["cell"])
        if previous is not None and row["origin_main"] not in LEGACY_REPEATS and \
                all(previous[key] == row[key] for key in ("inventory_as_of", *STATES)):
            raise ValueError(f"{where}: repeats the previous line of {row['cell']}; append only when its counts or "
                             "its inventory change")
        rows.append(row)
        latest[row["cell"]] = row
    for cell, view in by_id.items():
        row = latest.get(cell)
        if row is None or {state: row[state] for state in STATES} != view["tally"] or \
                row["inventory_as_of"] != view["as_of"]["origin_main"]:
            raise ValueError(f"history.jsonl: the newest line for {cell} must equal the counts shown now")
    return rows


def history_changes(rows):
    """Collapse consecutive identical lines of each cell and state what changed since its previous distinct line."""
    entries, last = [], {}
    for row in rows:
        entry = last.get(row["cell"])
        if entry is not None and all(entry[key] == row[key] for key in ("inventory_as_of", *STATES)):
            entry["last_date"], entry["last_origin_main"], entry["lines"] = row["date"], row["origin_main"], entry["lines"] + 1
            continue
        change = None if entry is None else {state: row[state] - entry[state] for state in STATES}
        entry = {"cell": row["cell"], "first_date": row["date"], "last_date": row["date"],
                 "first_origin_main": row["origin_main"], "last_origin_main": row["origin_main"], "lines": 1,
                 "inventory_as_of": row["inventory_as_of"], **{state: row[state] for state in STATES},
                 "change": change, "inventory_changed": entry is not None and entry["inventory_as_of"] != row["inventory_as_of"]}
        entries.append(entry)
        last[row["cell"]] = entry
    return entries


def build_remaining(directory, milestone_rows):
    """Validate the committed inventory copies and return the public "remaining" block."""
    pins = Pins()
    milestones = {row["id"]: row for row in milestone_rows}
    expected = [row for row in milestone_rows if row["observable"] == "two_loop_born" and row["status"] != "complete"]
    present = {path.stem for path in directory.glob("*.json")}
    unexpected = present - {row["id"] for row in expected} - {"ingredients", "families"}
    if unexpected:
        raise ValueError(f"remaining/: unexpected inventory files {sorted(unexpected)}; only partial or open "
                         "Born x two-loop cells take a graph view")
    renders = load_renders(directory)
    missing_reason, missing = load_missing(directory)
    drawings = {}
    cells, documents = [], {}
    for row in expected:
        path = directory / f"{row['id']}.json"
        if not path.is_file():
            raise ValueError(f"remaining/: missing graph view {path.name} for the {row['status']} cell")
        items = directory / f"{row['id']}-items.jsonl"
        documents[row["id"]] = json.loads(path.read_bytes())
        cells.append(graph_view(documents[row["id"]], row["id"], row, renders, pins,
                                items if items.is_file() else None, missing, drawings))
    ingredients, waits = None, []
    if (directory / "ingredients.json").is_file():
        ingredients = ingredient_view(json.loads((directory / "ingredients.json").read_bytes()), milestones, pins)
        for row in milestone_rows:
            if row["observable"] != "double_virtual" or row["status"] == "complete":
                continue
            power = row["flavour"][-1]
            born, square = (f"{row['channel']}-{kind}-{power}" for kind in ("two_loop_born", "one_loop_square"))
            blocking = [item["id"] for item in ingredients["rows"] if row["id"] in item["blocks_cells"] or
                        (born in item["blocks_cells"] and item["kind"] in ("assembly", "renormalisation"))]
            waits.append({"cell": row["id"], "channel": row["channel"], "flavour": row["flavour"],
                          "milestone_status": row["status"],
                          "born": {"cell": born, "status": milestones[born]["status"],
                                   "breakdown": any(cell["cell"] == born for cell in cells)},
                          "one_loop_square": {"cell": square, "status": milestones[square]["status"]},
                          "ingredients": blocking})
    views = {cell["cell"]: cell for cell in cells}
    overview = []

    def gauge_dependent(view):
        """Families with complete graphs whose public text calls their results a gauge-dependent subset (or gauge-
        and reference-dependent, or not gauge invariant). The graph table has no per-graph flag, so the count is an
        upper bound: every complete graph of such a family."""
        if view is None:
            return None
        flagged = []
        for family in view["families"]:
            texts = [family.get("description") or "", family.get("remains") or ""] + \
                [(item.get("what") or "") + " " + (item.get("scope") or "") for item in family.get("public", [])]
            if family["progress"]["complete"] and any(GAUGE_DEPENDENT.search(text) for text in texts):
                flagged.append({"id": family["id"], "title": family["title"], "complete": family["progress"]["complete"]})
        return {"families": flagged, "complete_upper": sum(row["complete"] for row in flagged)} if flagged else None

    for row in milestone_rows:
        if row["observable"] != "two_loop_born":
            continue
        view = views.get(row["id"])
        overview.append({"cell": row["id"], "channel": row["channel"], "flavour": row["flavour"],
                         "milestone_status": row["status"],
                         "total": view["total"]["count"] if view else None,
                         "tally": view["tally"] if view else None,
                         "as_of": view["as_of"] if view else None,
                         "gauge_dependent": gauge_dependent(view)})
    squares = [{"cell": row["id"], "channel": row["channel"], "flavour": row["flavour"], "status": row["status"]}
               for row in milestone_rows if row["observable"] == "one_loop_square"]
    families, families_document = None, None
    if (directory / "families.json").is_file():
        families_document = json.loads((directory / "families.json").read_bytes())
        families = family_view(families_document, cells, pins)
        # v75: each maximal integral family shows the drawing of its representative graph (owner request, 17 Dec 2026).
        # Coverage of every family slot is enforced by renders/validation.json when present.
        for family in families["maximal_families"]:
            graph = family.get("representative_graph")
            if not graph:
                continue
            svg = renders.get((graph["cell"], graph["id"]))
            if svg is None:
                matches = [text for (owner, name), text in renders.items() if owner is None and name == graph["id"]]
                if len(matches) > 1:
                    raise ValueError(f"families.json {family['id']}: no unique HEPKit render for graph {graph['id']}")
                svg = matches[0] if matches else None
            if svg is not None and graph["id"] in missing:
                raise ValueError(f"families.json {family['id']}: graph {graph['id']} has a render but is listed in missing.json")
            graph["drawn"] = svg is not None
            if svg is not None:
                drawings[graph["id"]] = svg
    unused = {graph for _, graph in renders} - set(drawings)
    if unused:
        raise ValueError(f"remaining/: {len(unused)} renders belong to no representative graph")
    drawing_slots = render_validation(directory, renders, cells, families, drawings)
    if all(family.get("graphs") is not None for cell in cells for family in cell["families"]):
        check_graph_names(documents, cells, families_document)
        if families is not None:
            check_graph_assignments(cells, families)
    history = read_history(directory / "history.jsonl", cells, pins)
    snapshots = {(cell["as_of"]["origin_main"], cell["as_of"]["utc"]) for cell in cells}
    if ingredients:
        snapshots.add((ingredients["as_of"]["origin_main"], ingredients["as_of"]["utc"]))
    if families:
        snapshots.add((families["as_of"]["origin_main"], families["as_of"]["utc"]))
    commits = {commit for commit, _ in snapshots}
    shared = {"origin_main": commits.pop(), "utc": max(utc for _, utc in snapshots)} if len(commits) == 1 else None
    return {"schema": "pp-tth-dashboard-remaining-v2", "as_of": shared,
            "states": [{"id": state, "meaning": STATE_MEANINGS[state]} for state in STATES],
            "overview": overview, "one_loop_square": squares, "cells": cells,
            "drawings": {graph: compact_svg(svg) for graph, svg in sorted(drawings.items())},
            "missing_drawings": {"reason": missing_reason, "graphs": sorted(missing)} if missing else None,
            "drawing_slots": drawing_slots,
            "families": families, "history": history,
            "history_changes": history_changes(history), "double_virtual": waits, "ingredients": ingredients}


# The drawings live in drawings.json only; data.json lists the drawn graphs (drawing_ids).
SPLIT_DRAWINGS = True
SVG_NUMBER = re.compile(r"-?\d+\.\d+")


def compact_svg(svg):
    """Smaller drawings: no comments, no whitespace between tags, coordinates rounded to 0.1 of a viewBox unit
    (a tenth of a pixel or less at the sizes shown)."""
    svg = re.sub(r"<!--.*?-->", "", svg, flags=re.S)
    svg = re.sub(r">\s+<", "><", svg)
    svg = re.sub(r"\s{2,}", " ", svg)
    return SVG_NUMBER.sub(rounded, svg)


def rounded(match):
    text = f"{float(match.group()):.1f}".rstrip("0").rstrip(".")
    return "0" if text in ("-0", "") else text


def split_drawings(data):
    """Move the drawings out of data.json into drawings.json; data.json keeps the list of drawn graphs."""
    remaining = data.get("remaining")
    if not remaining or not remaining.get("drawings"):
        return data, None
    drawings = remaining.pop("drawings")
    remaining["drawing_ids"] = sorted(drawings)
    return data, {"schema_version": 1, "revision": data["snapshot"]["revision"], "drawings": drawings}


LIVERED_FILE = HERE / "livered.json"
LIVERED_BAD_CAMEL = "live" + "Red"
LIVERED_BAD_127 = re.compile(r"127[- ]bit", re.I)
LIVERED_TRACK_STATUSES = ("baseline", "done", "in_flight", "planned")
LIVERED_ASSET_STATUSES = ("verified", "in_flight", "planned")
LIVERED_BAR_KINDS = ("measured", "component", "expected")
PROGRAMME_STATUSES = ("public", "certified", "review", "active")
CRITICAL_STATES = ("complete", "final", "open", "bottleneck", "ready")
CRITICAL_TONES = ("now", "moderate", "hard", "hardest")
OPEN_STATES = ("partial", "in_progress", "not_started")


def _open_count(progress):
    return sum(progress[state] for state in OPEN_STATES)


def critical_path_view(spec, directory, milestone_rows):
    """The "critical path to the first full double-virtual ME" panel (livered.json critical_path).

    Every graph, family and master count is computed here from remaining/families.json, the per-cell graph views and
    their *-items.jsonl tables, and the catalogue milestones, so a recount keeps the panel in sync. The spec carries
    only titles, the estimated wall time and cost ranges and their calibration notes."""
    where = "livered.json critical_path"
    if not isinstance(spec, dict):
        raise ValueError(f"{where}: expected an object")
    for key in ("title", "subtitle", "formula", "point", "eta_headline", "eta_headline_label", "tiers_title",
                "tiers_subtitle"):
        text_value(spec, key, where)
    directory = Path(directory)
    families = json.loads((directory / "families.json").read_bytes())
    milestones = {row["id"]: row for row in milestone_rows}
    cells = {name: families["cells"][name] for name in families["cells"]}
    items = {}
    for name in cells:
        path = directory / f"{name}-items.jsonl"
        items[name] = [json.loads(line) for line in path.read_text().splitlines() if line.strip()] if path.is_file() else []
        tally = Counter(row["status"] for row in items[name])
        if items[name] and dict(tally) != {k: v for k, v in cells[name]["progress"].items() if v}:
            raise ValueError(f"{where}: {path.name} disagrees with families.json cell progress")

    def cell_summary(name):
        progress = cells[name]["progress"]
        return {"cell": name, "graphs": cells[name]["graphs"], "complete": progress["complete"],
                "partial": progress["partial"], "open": _open_count(progress),
                "partial_names": sorted(row["name"] for row in items[name] if row["status"] == "partial")}

    components = []
    seen = set()
    for idx, comp in enumerate(object_list(spec.get("components"), f"{where}.components")):
        lbl = f"{where}.components[{idx}]"
        cid = text_value(comp, "id", lbl)
        if not kebab(cid) or cid in seen:
            raise ValueError(f"{lbl}: id must be unique kebab-case")
        seen.add(cid)
        for key in ("title", "scope", "eta", "cost", "note"):
            text_value(comp, key, lbl)
        state = comp.get("state")
        if state not in CRITICAL_STATES:
            raise ValueError(f"{lbl}: state must be one of {', '.join(CRITICAL_STATES)}")
        out = deepcopy(comp)
        ids = comp.get("milestones") or []
        unknown = [m for m in ids if m not in milestones]
        if unknown:
            raise ValueError(f"{lbl}: unknown milestones {unknown}")
        out["milestones"] = [{"id": m, "status": milestones[m]["status"]} for m in ids]
        names = comp.get("cells") or []
        # A component is complete when every listed milestone is complete or, for a component without milestones,
        # when every graph of its cells is complete (checked below); one of the two must be given.
        if state == "complete" and ((not ids and not names) or any(milestones[m]["status"] != "complete" for m in ids)):
            raise ValueError(f"{lbl}: state complete needs every listed milestone complete")
        if any(name not in cells for name in names):
            raise ValueError(f"{lbl}: unknown cells {[n for n in names if n not in cells]}")
        out["cells"] = [cell_summary(name) for name in names]
        if state != "complete" and state != "ready" and not names:
            raise ValueError(f"{lbl}: an unfinished component needs graph cells")
        if names:
            out["graphs"] = sum(c["graphs"] for c in out["cells"])
            out["complete"] = sum(c["complete"] for c in out["cells"])
            out["open"] = sum(c["open"] for c in out["cells"])
            if state == "complete" and out["open"]:
                raise ValueError(f"{lbl}: state complete with open graphs")
        nonplanar = comp.get("nonplanar_inventory")
        if nonplanar is not None:
            rows = [row for name in names for row in items[name]]
            out["nonplanar_open"] = sum(1 for row in rows if row["status"] != "complete" and nonplanar in row["family"])
        components.append(out)

    groups = {group["id"]: group for group in families["groups"]}
    nf = spec.get("non_family")
    if not isinstance(nf, dict):
        raise ValueError(f"{where}: missing non_family")
    for key in ("title", "difficulty", "note"):
        text_value(nf, key, f"{where}.non_family")
    nf_groups = text_list(nf.get("groups"), f"{where}.non_family.groups")
    if not nf_groups or any(g not in groups for g in nf_groups):
        raise ValueError(f"{where}.non_family: groups must name families.json groups")
    non_family = deepcopy(nf)
    non_family["by_group"] = [{"id": g, "count": groups[g]["count"], "complete": groups[g]["progress"]["complete"],
                               "open": _open_count(groups[g]["progress"]),
                               "partial": groups[g]["progress"]["partial"] + groups[g]["progress"]["in_progress"],
                               "not_started": groups[g]["progress"]["not_started"]} for g in nf_groups]
    non_family["open"] = sum(g["open"] for g in non_family["by_group"])
    non_family["not_started"] = sum(g["not_started"] for g in non_family["by_group"])
    non_family["partial"] = sum(g["partial"] for g in non_family["by_group"])
    non_family["partial_names"] = sorted(row["name"] for rows in items.values() for row in rows
                                         if row.get("group") in nf_groups and row["status"] != "complete"
                                         and row["status"] != "not_started")

    maximal = families["maximal_families"]
    open_families = [f for f in maximal if _open_count(f["progress"])]
    tiers, claimed = [], set()
    for idx, tier in enumerate(object_list(spec.get("tiers"), f"{where}.tiers")):
        lbl = f"{where}.tiers[{idx}]"
        tid = text_value(tier, "id", lbl)
        for key in ("title", "difficulty", "note"):
            text_value(tier, key, lbl)
        if tier.get("tone") not in CRITICAL_TONES:
            raise ValueError(f"{lbl}: tone must be one of {', '.join(CRITICAL_TONES)}")
        tops = tier.get("top_lines")
        if not isinstance(tier.get("planar"), bool) or not isinstance(tops, list) or not tops or \
                not all(isinstance(t, int) and not isinstance(t, bool) for t in tops):
            raise ValueError(f"{lbl}: planar must be a boolean and top_lines a list of integers")
        members = [f for f in open_families if f["planar"] is tier["planar"] and f["n_top_lines"] in tops
                   and f["n_lines"] == tier.get("lines", 8)]
        if any(f["id"] in claimed for f in members):
            raise ValueError(f"{lbl}: overlaps an earlier tier")
        claimed.update(f["id"] for f in members)
        out = deepcopy(tier)
        out["families"] = len(members)
        out["graphs_open"] = sum(_open_count(f["progress"]) for f in members)
        out["graphs_assigned"] = sum(f["graphs_assigned"] for f in members)
        out["by_top_lines"] = [{"top_lines": t, "families": sum(1 for f in members if f["n_top_lines"] == t),
                                "graphs_open": sum(_open_count(f["progress"]) for f in members if f["n_top_lines"] == t)}
                               for t in tops]
        out["started"] = sum(1 for f in members if f["progress"]["complete"] or f["progress"]["partial"])
        out["masters_new_upper"] = sum((f.get("masters") or {}).get("counts", {}).get("new_genuine_masters", 0) or 0
                                       for f in members)
        tiers.append(out)
    if claimed != {f["id"] for f in open_families}:
        raise ValueError(f"{where}: tiers must cover every open maximal family "
                         f"(missing {sorted({f['id'] for f in open_families} - claimed)})")
    two_loop_open = _open_count(groups["two-loop-families"]["progress"])
    if sum(t["graphs_open"] for t in tiers) != two_loop_open:
        raise ValueError(f"{where}: tier graphs do not add up to the open two-loop-families group")

    audit = families["totals"]["masters"]["audit"]
    gg0 = "gg-two_loop_born-0"
    closed_top = sum(1 for row in items.get(gg0, []) if row["status"] != "complete"
                     and row["family"].startswith("coupled-top-loop"))
    all_graphs = sum(c["graphs"] for c in cells.values())
    complete = sum(c["progress"]["complete"] for c in cells.values())
    if all_graphs - complete != families["totals"]["graphs"]["open_now"]:
        raise ValueError(f"{where}: open graphs disagree with families.json totals")
    if non_family["open"] + two_loop_open != families["totals"]["graphs"]["open_now"]:
        raise ValueError(f"{where}: non-family remainder plus tiers must equal every open graph")
    hardest = [t for t in tiers if t["tone"] == "hardest"]
    summary = {
        "graphs": all_graphs, "complete": complete, "open": all_graphs - complete,
        "percent": round(100 * complete / all_graphs, 1),
        "maximal_families": len(maximal), "maximal_closed": len(maximal) - len(open_families),
        "maximal_open": len(open_families),
        "masters_estimate": audit["estimate"], "masters_new_upper": audit["new_genuine_upper"],
        "masters_not_in_published_upper": audit["not_in_published_upper"],
        "elliptic_flag_classes": audit["elliptic_flag_classes"],
        "gg_closed_top_loop_open": closed_top,
        "hardest_families": sum(t["families"] for t in hardest),
        "hardest_graphs_open": sum(t["graphs_open"] for t in hardest),
    }

    calibration = spec.get("calibration")
    if not isinstance(calibration, dict):
        raise ValueError(f"{where}: missing calibration")
    text_value(calibration, "title", f"{where}.calibration")
    for idx, note in enumerate(object_list(calibration.get("items"), f"{where}.calibration.items")):
        for key in ("label", "text"):
            text_value(note, key, f"{where}.calibration.items[{idx}]")
    result = {key: deepcopy(spec[key]) for key in ("title", "subtitle", "formula", "point", "eta_headline",
                                                     "eta_headline_label", "tiers_title", "tiers_subtitle", "calibration")}
    result.update({"components": components, "non_family": non_family, "tiers": tiers, "summary": summary})
    return result


def _check_https_links(items, label):
    for l_idx, link in enumerate(object_list(items, label)):
        llbl = f"{label}[{l_idx}]"
        text_value(link, "label", llbl)
        raw_url = text_value(link, "url", llbl)
        parsed = urlsplit(raw_url)
        if parsed.scheme != "https" or not parsed.hostname or parsed.username or parsed.password:
            raise ValueError(f"{llbl}: expected public HTTPS URL")


def _walk_strings(value):
    if isinstance(value, str):
        yield value
    elif isinstance(value, list):
        for item in value:
            yield from _walk_strings(item)
    elif isinstance(value, dict):
        for item in value.values():
            yield from _walk_strings(item)


CHANGING_MOMENTA_COST_FIELDS = ("what", "kind", "process", "clock", "setup", "first", "warm", "covers", "outcome")
CHANGING_MOMENTA_LEAD_FIELDS = ("step", "event", "wall", "outcome")
# v77: internal run, review and candidate labels (two equal capitals with a number, or A with two or more digits) stay private.
CHANGING_MOMENTA_INTERNAL = re.compile(r"\b(?:([A-Z])\1\d+|A\d{2,})\b")


def changing_momenta_check(spec, where):
    """v76: the changing-momenta q q̄ nₗ¹ card. What works and what does not, three kinds of timing, measured costs with first and
    warm values and their process, why no full cost exists, dated progress by topic and the kept constraints. Plain sentences
    without semicolons. The card sets no status and moves no count.

    v77 (live review, 17 Dec 2026): each cost row names its own setup and what its time covers, so no column claims a blanket
    setup-inclusive first event. An optional lead shows the latest measured run, one row per operation with a wall time and an
    outcome, with scope notes. Optional dated limits from the independent reviews. Internal labels are refused.

    v78 (17 Dec 2026): an optional newly public block (title, lead, topics and public HTTPS links) for a released package.

    v79 (17 Dec 2026): an optional block of new private progress after the lead (title, plain lead, topics and a models line in
    the timeline's models convention), visible without a click. It names no internal label and moves no count."""
    if not isinstance(spec, dict):
        raise ValueError(f"{where}: expected an object")
    if spec.get("verdict") not in ("partial", "open"):
        raise ValueError(f"{where}: verdict must be partial or open")
    if not re.fullmatch(r"\d{4}-\d{2}-\d{2}", text_value(spec, "as_of", where)):
        raise ValueError(f"{where}: as_of must be YYYY-MM-DD")
    for key in ("id", "label", "verdict_label", "detail", "can_title", "cannot_title", "kinds_title", "cost_title", "cost_note",
                "why_title", "why", "progress_title", "kept_title"):
        text_value(spec, key, where)
    for key in ("can", "cannot", "kept"):
        if not text_list(spec.get(key), f"{where} {key}"):
            raise ValueError(f"{where}: {key} needs at least one line")
    kinds = object_list(spec.get("kinds"), f"{where} kinds")
    if len(kinds) != 3:
        raise ValueError(f"{where}: expected three kinds of timing")
    for idx, kind in enumerate(kinds):
        text_value(kind, "name", f"{where} kinds[{idx}]")
        text_value(kind, "text", f"{where} kinds[{idx}]")
    costs = object_list(spec.get("costs"), f"{where} costs")
    if not costs:
        raise ValueError(f"{where}: at least one measured cost")
    for idx, row in enumerate(costs):
        for key in CHANGING_MOMENTA_COST_FIELDS:
            text_value(row, key, f"{where} costs[{idx}]")
        if row["clock"] not in ("wall", "CPU", "wall / CPU"):
            raise ValueError(f"{where} costs[{idx}]: clock must be wall, CPU or wall / CPU")
    for idx, item in enumerate(object_list(spec.get("progress"), f"{where} progress")):
        text_value(item, "topic", f"{where} progress[{idx}]")
        text_value(item, "text", f"{where} progress[{idx}]")
    if spec.get("lead_rows") is not None:
        for key in ("lead_title", "lead"):
            text_value(spec, key, where)
        lead = object_list(spec.get("lead_rows"), f"{where} lead_rows")
        if not lead:
            raise ValueError(f"{where}: lead_rows needs at least one operation")
        for idx, row in enumerate(lead):
            for key in CHANGING_MOMENTA_LEAD_FIELDS:
                text_value(row, key, f"{where} lead_rows[{idx}]")
        if not text_list(spec.get("lead_notes"), f"{where} lead_notes"):
            raise ValueError(f"{where}: lead_notes must state the clock boundaries")
    # v79: an optional block of new private progress after the lead, visible without a click, with topics and a models line.
    if spec.get("news_items") is not None:
        for key in ("news_title", "news_lead", "news_models"):
            text_value(spec, key, where)
        items = object_list(spec.get("news_items"), f"{where} news_items")
        if not items:
            raise ValueError(f"{where}: news_items needs at least one topic")
        for idx, item in enumerate(items):
            text_value(item, "topic", f"{where} news_items[{idx}]")
            text_value(item, "text", f"{where} news_items[{idx}]")
        keys = list(spec)
        if spec.get("lead_rows") is None or keys.index("news_title") < keys.index("lead_notes"):
            raise ValueError(f"{where}: news_items follows the lead")
    # v78: an optional block for a newly public package, visible without a click, with dated topics and public links.
    if spec.get("public_items") is not None:
        for key in ("public_title", "public_lead"):
            text_value(spec, key, where)
        items = object_list(spec.get("public_items"), f"{where} public_items")
        if not items:
            raise ValueError(f"{where}: public_items needs at least one topic")
        for idx, item in enumerate(items):
            text_value(item, "topic", f"{where} public_items[{idx}]")
            text_value(item, "text", f"{where} public_items[{idx}]")
        if not spec.get("public_links"):
            raise ValueError(f"{where}: public_items needs public links")
        _check_https_links(spec["public_links"], f"{where} public_links")
    if spec.get("limits") is not None:
        text_value(spec, "limits_title", where)
        for idx, item in enumerate(object_list(spec.get("limits"), f"{where} limits")):
            text_value(item, "topic", f"{where} limits[{idx}]")
            text_value(item, "text", f"{where} limits[{idx}]")
    for text in _walk_strings(spec):
        if ";" in text:
            raise ValueError(f"{where}: plain sentences without semicolons, not {text[:60]!r}")
        if CHANGING_MOMENTA_INTERNAL.search(text):
            raise ValueError(f"{where}: internal labels stay private, not {text[:60]!r}")


def build_livered(document, drawing_ids=None):
    """Validate the optional LiveRed + RustFlow dashboard block (dashboard/livered.json)."""
    where = "livered.json"
    if not isinstance(document, dict) or document.get("schema") != "pp-tth-livered-v1":
        raise ValueError(f"{where}: expected schema 'pp-tth-livered-v1'")
    if document.get("basis") not in STRATEGY_BASES:
        raise ValueError(f"{where}: basis must be one of {', '.join(STRATEGY_BASES)}")
    utc_time(text_value(document, "updated_utc", where))
    text_value(document, "title", where)
    text_value(document, "subtitle", where)
    if not numeric(document.get("rate_chf_per_core_h")) or document["rate_chf_per_core_h"] <= 0:
        raise ValueError(f"{where}: rate_chf_per_core_h must be a positive number")
    for text in _walk_strings(document):
        if LIVERED_BAD_CAMEL in text or LIVERED_BAD_127.search(text):
            raise ValueError(f"{where}: forbidden terminology in {text[:60]!r}")
        if not plain_strategy_text(text):
            raise ValueError(f"{where}: plain prose required, no account labels or scheduler words in {text[:60]!r}")
    known_drawings = set(drawing_ids) if drawing_ids is not None else None

    def check_drawing(record, key, label, optional=False):
        gid = text_value(record, key, label, optional=optional)
        if gid is not None and known_drawings is not None and gid not in known_drawings:
            raise ValueError(f"{label}: {key} {gid!r} is not in remaining drawings")

    kpis = object_list(document.get("kpis"), f"{where} kpis")
    if not kpis:
        raise ValueError(f"{where}: at least one kpi")
    for idx, kpi in enumerate(kpis):
        lbl = f"{where} kpis[{idx}]"
        for field_name in ("id", "kicker", "value", "secondary", "cost_15k", "kind", "kind_label", "expected", "note"):
            text_value(kpi, field_name, lbl)

    topologies = object_list(document.get("topologies"), f"{where} topologies")
    if not topologies:
        raise ValueError(f"{where}: at least one topology")
    for idx, topo in enumerate(topologies):
        lbl = f"{where} topologies[{idx}]"
        for field_name in ("id", "title", "family_id", "drawing_id", "drawing_caption", "family_link",
                           "review_badge", "review_tone", "scope", "current_measured", "current_kind",
                           "baseline", "cost_15k", "expected_1j", "expected_sym", "accuracy"):
            text_value(topo, field_name, lbl)
        check_drawing(topo, "drawing_id", lbl)
        if not text_list(topo.get("caveats"), f"{lbl} caveats"):
            raise ValueError(f"{lbl}: at least one caveat")

    rt = document.get("runtime_chart")
    if not isinstance(rt, dict):
        raise ValueError(f"{where}: missing runtime_chart")
    text_value(rt, "title", f"{where} runtime_chart")
    text_value(rt, "subtitle", f"{where} runtime_chart")
    seg_ids = {text_value(s, "id", f"{where} runtime_chart.segments") for s in object_list(rt.get("segments"), f"{where} runtime_chart.segments")}
    if not seg_ids:
        raise ValueError(f"{where} runtime_chart: at least one segment")
    for g_idx, grp in enumerate(object_list(rt.get("groups"), f"{where} runtime_chart.groups")):
        glbl = f"{where} runtime_chart.groups[{g_idx}]"
        text_value(grp, "id", glbl)
        text_value(grp, "title", glbl)
        if not numeric(grp.get("max_s")) or grp["max_s"] <= 0:
            raise ValueError(f"{glbl}: max_s must be positive")
        for b_idx, bar in enumerate(object_list(grp.get("bars"), f"{glbl}.bars")):
            blbl = f"{glbl}.bars[{b_idx}]"
            text_value(bar, "label", blbl)
            text_value(bar, "tag", blbl)
            if bar.get("kind") not in LIVERED_BAR_KINDS:
                raise ValueError(f"{blbl}: kind must be one of {', '.join(LIVERED_BAR_KINDS)}")
            if not numeric(bar.get("total")) or bar["total"] <= 0:
                raise ValueError(f"{blbl}: total must be positive")
            if bar["kind"] == "expected":
                rng = bar.get("range")
                if not isinstance(rng, list) or len(rng) != 2 or not all(numeric(v) and v > 0 for v in rng) or rng[0] > rng[1]:
                    raise ValueError(f"{blbl}: expected bar needs [low, high] positive range")
            else:
                parts = bar.get("parts")
                if not isinstance(parts, dict) or not parts or not set(parts) <= seg_ids:
                    raise ValueError(f"{blbl}: parts must map known segment ids")
                if any(not numeric(v) or v < 0 for v in parts.values()):
                    raise ValueError(f"{blbl}: parts must be non-negative numbers")

    sc = document.get("scaling_chart")
    if not isinstance(sc, dict):
        raise ValueError(f"{where}: missing scaling_chart")
    text_value(sc, "title", f"{where} scaling_chart")
    text_value(sc, "subtitle", f"{where} scaling_chart")
    ticks = sc.get("points_ticks")
    if not isinstance(ticks, list) or len(ticks) < 2 or not all(numeric(v) and v > 0 for v in ticks):
        raise ValueError(f"{where} scaling_chart: points_ticks must be positive numbers")
    if not object_list(sc.get("series"), f"{where} scaling_chart.series"):
        raise ValueError(f"{where} scaling_chart: at least one series")

    for idx, pill in enumerate(object_list(document.get("accuracy_strip"), f"{where} accuracy_strip")):
        plbl = f"{where} accuracy_strip[{idx}]"
        for field_name in ("label", "value", "detail", "status"):
            text_value(pill, field_name, plbl)

    for idx, asset in enumerate(object_list(document.get("one_off_assets"), f"{where} one_off_assets")):
        albl = f"{where} one_off_assets[{idx}]"
        for field_name in ("step", "title", "cost", "detail"):
            text_value(asset, field_name, albl)
        if asset.get("status") not in LIVERED_ASSET_STATUSES:
            raise ValueError(f"{albl}: status must be one of {', '.join(LIVERED_ASSET_STATUSES)}")

    stages = object_list(document.get("pipeline_stages"), f"{where} pipeline_stages")
    if len(stages) != 6:
        raise ValueError(f"{where}: expected 6 pipeline_stages")
    for idx, st in enumerate(stages):
        slbl = f"{where} pipeline_stages[{idx}]"
        for field_name in ("step", "stage", "t1_current", "t1_share", "s127_current", "s127_share",
                           "review", "review_tone", "lever", "expected"):
            text_value(st, field_name, slbl)
    text_value(document, "pipeline_footnote", where)

    tracks = object_list(document.get("tracks"), f"{where} tracks")
    if not tracks:
        raise ValueError(f"{where}: at least one track")
    for idx, tr in enumerate(tracks):
        tlbl = f"{where} tracks[{idx}]"
        for field_name in ("id", "name", "scope", "before_after", "accuracy", "review", "caveats"):
            text_value(tr, field_name, tlbl)
        if tr.get("status") not in LIVERED_TRACK_STATUSES:
            raise ValueError(f"{tlbl}: status must be one of {', '.join(LIVERED_TRACK_STATUSES)}")

    closing = document.get("closing_path")
    if not isinstance(closing, dict):
        raise ValueError(f"{where}: missing closing_path")
    text_value(closing, "title", f"{where} closing_path")
    text_value(closing, "subtitle", f"{where} closing_path")
    cards = object_list(closing.get("cards"), f"{where} closing_path.cards")
    if not cards:
        raise ValueError(f"{where} closing_path: at least one card")
    for idx, card in enumerate(cards):
        clbl = f"{where} closing_path.cards[{idx}]"
        for field_name in ("id", "kicker", "title", "badge", "badge_tone", "drawing_id", "drawing_caption", "family_link"):
            text_value(card, field_name, clbl)
        check_drawing(card, "drawing_id", clbl)
        check_drawing(card, "secondary_drawing_id", clbl, optional=True)
        for m_idx, metric in enumerate(object_list(card.get("metrics"), f"{clbl}.metrics")):
            text_value(metric, "label", f"{clbl}.metrics[{m_idx}]")
            text_value(metric, "value", f"{clbl}.metrics[{m_idx}]")

    prog = document.get("programme_progress")
    if prog is not None:
        plbl = f"{where} programme_progress"
        if not isinstance(prog, dict):
            raise ValueError(f"{plbl}: expected an object")
        text_value(prog, "title", plbl)
        text_value(prog, "subtitle", plbl)
        pillars = object_list(prog.get("pillars"), f"{plbl}.pillars")
        if not pillars:
            raise ValueError(f"{plbl}: at least one pillar")
        seen_pillars = set()
        for idx, pillar in enumerate(pillars):
            ilbl = f"{plbl}.pillars[{idx}]"
            pid = text_value(pillar, "id", ilbl)
            if not kebab(pid) or pid in seen_pillars:
                raise ValueError(f"{ilbl}: pillar id must be unique kebab-case")
            seen_pillars.add(pid)
            for field_name in ("kicker", "status_label", "metric", "percent_text", "bar_label", "bar_value", "delta", "link_label"):
                text_value(pillar, field_name, ilbl)
            if pillar.get("status") not in PROGRAMME_STATUSES:
                raise ValueError(f"{ilbl}: status must be one of {', '.join(PROGRAMME_STATUSES)}")
            pct = pillar.get("progress_pct")
            if not numeric(pct) or not (0 <= pct <= 100):
                raise ValueError(f"{ilbl}: progress_pct must be between 0 and 100")
            href = text_value(pillar, "link", ilbl)
            if not href.startswith("#") or len(href) < 2:
                raise ValueError(f"{ilbl}: link must be an in-page anchor starting with '#'")
            if not text_list(pillar.get("details"), f"{ilbl}.details"):
                raise ValueError(f"{ilbl}: at least one detail line")
            if pillar.get("external_links") is not None:
                _check_https_links(pillar["external_links"], f"{ilbl}.external_links")

    nl1 = document.get("nl1_events")
    if isinstance(nl1, dict) and nl1.get("changing_momenta") is not None:
        changing_momenta_check(nl1["changing_momenta"], f"{where} nl1_events.changing_momenta")

    milestones = document.get("recent_milestones")
    if milestones is not None:
        mlbl = f"{where} recent_milestones"
        if not isinstance(milestones, dict):
            raise ValueError(f"{mlbl}: expected an object")
        text_value(milestones, "title", mlbl)
        text_value(milestones, "subtitle", mlbl)
        items = object_list(milestones.get("items"), f"{mlbl}.items")
        if not items:
            raise ValueError(f"{mlbl}: at least one milestone item")
        seen_items = set()
        for idx, item in enumerate(items):
            ilbl = f"{mlbl}.items[{idx}]"
            mid = text_value(item, "id", ilbl)
            if not kebab(mid) or mid in seen_items:
                raise ValueError(f"{ilbl}: milestone id must be unique kebab-case")
            seen_items.add(mid)
            if item.get("status") not in PROGRAMME_STATUSES:
                raise ValueError(f"{ilbl}: status must be one of {', '.join(PROGRAMME_STATUSES)}")
            utc_time(text_value(item, "utc", ilbl))
            for field_name in ("stream", "summary", "models"):
                text_value(item, field_name, ilbl)
            if item.get("links") is not None:
                _check_https_links(item["links"], f"{ilbl}.links")

    return deepcopy(document)


def build(catalogue, remaining=REMAINING, livered=None):
    if catalogue["schema_version"] != 1:
        raise ValueError("unsupported dashboard schema")
    evidence = Evidence(catalogue)
    result = {"schema_version": 1, "snapshot": {"date": evidence.timestamp[:10],
              "timestamp": evidence.timestamp, "revision": evidence.revision,
              "repository": REPOSITORY, "scope": catalogue["scope"]}}
    if evidence.latest_science and evidence.latest_science != evidence.revision:
        result["snapshot"]["latest_science"] = evidence.latest_science
    for group in ("milestones", "stages", "checks", "campaigns"):
        result[group] = evidence.rows(catalogue, group)
    keys = [(row["channel"], row["flavour"], row["observable"]) for row in result["milestones"]]
    required = {(c, f, o) for c in CHANNELS for f in FLAVOURS for o in OBSERVABLES}
    if len(keys) != len(required) or set(keys) != required:
        raise ValueError("expected one milestone for each channel, flavour power and observable")
    if any(row["id"] != f"{row['channel']}-{row['observable']}-{row['flavour'][-1]}" for row in result["milestones"]):
        raise ValueError("milestone IDs must read <channel>-<observable>-<light power>")
    result["sources"] = list(evidence.sources.values())
    drawing_ids = None
    if remaining is not None and Path(remaining).is_dir():
        result["remaining"] = build_remaining(Path(remaining), result["milestones"])
        drawing_ids = set(result["remaining"].get("drawings", ()))
    if livered is not None and Path(livered).is_file():
        result["livered"] = build_livered(json.loads(Path(livered).read_bytes()), drawing_ids)
        if "critical_path" in result["livered"]:
            if "remaining" not in result:
                raise ValueError("livered.json critical_path needs the remaining-work inventories")
            result["livered"]["critical_path"] = critical_path_view(result["livered"]["critical_path"], Path(remaining),
                                                                    result["milestones"])
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--catalogue", type=Path, default=HERE / "catalogue.json")
    parser.add_argument("--output", type=Path, default=HERE / "data.json")
    parser.add_argument("--remaining", type=Path, default=REMAINING,
                        help="directory of committed remaining-work inventories (omitted from the output if absent)")
    parser.add_argument("--livered", type=Path, default=None,
                        help="optional LiveRed + RustFlow dashboard JSON (default: livered.json when using default --remaining)")
    parser.add_argument("--drawings", type=Path, default=None,
                        help="the representative drawings, served separately so the page renders before they load "
                             "(default: drawings.json next to --output)")
    parser.add_argument("--check", action="store_true", help="compare with the output without writing")
    args = parser.parse_args()
    livered_path = args.livered
    if livered_path is None and args.remaining.resolve() == REMAINING.resolve() and LIVERED_FILE.is_file():
        livered_path = LIVERED_FILE
    try:
        catalogue = json.loads(args.catalogue.read_bytes())
        data = build(catalogue, args.remaining, livered_path)
        drawings = None
        if data.get("remaining", {}).get("drawings"):
            drawings = {"schema_version": 1, "revision": data["snapshot"]["revision"], "drawings": data["remaining"]["drawings"]}
            if SPLIT_DRAWINGS:
                data, drawings = split_drawings(data)
        drawings_path = args.drawings or args.output.with_name("drawings.json")
        pipeline = (data.get("remaining", {}).get("families") or {}).pop("pipeline_file", None)
        if pipeline is not None:
            pipeline = {"revision": data["snapshot"]["revision"], **pipeline}
        drawing_bytes = json_bytes(drawings) if drawings else None
        if args.remaining.resolve() == REMAINING.resolve():
            # The full scientific record stays in memory. Only the current projection is served.
            if __package__:
                from . import current
            else:
                import current
            if not pipeline or not drawing_bytes or livered_path is None or livered_path.resolve() != LIVERED_FILE:
                raise ValueError("current dashboard requires its validated inventories, event evidence and drawings")
            payload = current.encode(current.project(HERE, drawings=drawing_bytes, pipeline=pipeline, catalogue=catalogue))
        else:
            # Custom inventories are offline validation fixtures. Never replace a served asset with one.
            destinations = {args.output.resolve(), drawings_path.resolve(), args.output.with_name(PIPELINE_FILE).resolve()}
            if destinations & {HERE / name for name in ("data.json", "drawings.json", PIPELINE_FILE)}:
                raise ValueError("custom inventories need an isolated output directory")
            payload = json_bytes(data)
        outputs = [(args.output, payload)]
        if drawing_bytes:
            outputs.append((drawings_path, drawing_bytes))
        if pipeline:
            outputs.append((args.output.with_name(PIPELINE_FILE), json_bytes(pipeline)))
        if args.check:
            for path, content in outputs:
                if not path.is_file() or path.read_bytes() != content:
                    parser.exit(1, f"Dashboard data differs from its pinned evidence ({path.name}). Run generate.py.\n")
        else:
            for path, content in outputs:
                write_atomic(path, content)
    except (ValueError, KeyError, IndexError, TypeError, AttributeError, OSError,
            subprocess.CalledProcessError) as error:
        parser.exit(1, f"Dashboard generation failed: {error}\n")


if __name__ == "__main__":
    main()
