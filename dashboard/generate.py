#!/usr/bin/env python3
"""Build the static scientific dashboard from the catalogue and pinned Git objects."""

import argparse
from copy import deepcopy
from datetime import datetime, timezone
import gzip
import json
import math
import os
from pathlib import Path, PurePosixPath
import re
import subprocess
import tempfile
from urllib.parse import quote, urlsplit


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
            os.fchmod(stream.fileno(), 0o644)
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
                stamp = git("log", "-1", "--format=%cI", revision, "--", str(path)).decode().strip()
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


def build(catalogue):
    if catalogue["schema_version"] != 1:
        raise ValueError("unsupported dashboard schema")
    evidence = Evidence(catalogue)
    result = {"schema_version": 1, "snapshot": {"date": evidence.timestamp[:10],
              "timestamp": evidence.timestamp, "revision": evidence.revision,
              "repository": REPOSITORY, "scope": catalogue["scope"]}}
    for group in ("milestones", "stages", "checks", "campaigns"):
        result[group] = evidence.rows(catalogue, group)
    keys = [(row["channel"], row["flavour"], row["observable"]) for row in result["milestones"]]
    required = {(c, f, o) for c in CHANNELS for f in FLAVOURS for o in OBSERVABLES}
    if len(keys) != len(required) or set(keys) != required:
        raise ValueError("expected one milestone for each channel, flavour power and observable")
    result["sources"] = list(evidence.sources.values())
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--catalogue", type=Path, default=HERE / "catalogue.json")
    parser.add_argument("--output", type=Path, default=HERE / "data.json")
    parser.add_argument("--check", action="store_true", help="compare with the output without writing")
    args = parser.parse_args()
    try:
        content = json_bytes(build(json.loads(args.catalogue.read_bytes())))
        if args.check:
            if args.output.read_bytes() != content:
                parser.exit(1, "Dashboard data differs from its pinned evidence. Run generate.py.\n")
        else:
            write_atomic(args.output, content)
    except (ValueError, KeyError, IndexError, OSError, subprocess.CalledProcessError) as error:
        parser.exit(1, f"Dashboard generation failed: {error}\n")


if __name__ == "__main__":
    main()
