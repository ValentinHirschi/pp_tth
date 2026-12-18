"""Current dashboard projection. Only the fields built here can enter the page."""
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path, PurePosixPath
import re

if __package__:
    from . import generate as audit
else:
    import generate as audit


HERE = Path(__file__).resolve().parent
CHANNELS = ("qqbar", "gg")
POWERS = (1, 2, 0)
DOCUMENT = "light_squared_double_virtual/README.md"
TIMINGS = "light_squared_double_virtual/fixtures/timings.json"
MANIFEST = "light_squared_double_virtual/fixtures/manifest.json"
SEED = "benchmarks/transport/bubble.json"
DRIVER = "examples/light_squared_double_virtual.rs"
SQUARE = "ONE_LOOP_SQUARED.md"
TRIANGLE = "light-triangle-to-top-line"
PENTABUBBLE = "penta-bubble"

# Reviewed short names, keyed by the inventory family, never by its position.
# Unrecognised families require an editorial label before they can be published.
TITLES = {
    "light-dressed-gluon-with-top-line-nonabelian": "Light dressing of a gluon in a top-line loop",
    "nlnh-closed-top-and-light-loop": "Mixed light and top loops",
    "light-dressed-gluon-on-top-line": "Light-dressed exchange on the top line",
    "light-triangle-one-beam-top-line": "Light triangle on one beam",
    "massless-light-triangle-or-box-with-gluon-self-coupling": "Massless three-gluon vertex with a light triangle or box",
    "massless-light-bubble-in-gluon-loop": "Light bubble inside a gluon loop",
    "factorised-light-bubble": "Light bubble on a tree gluon × one loop",
    "factorised-light-triangle": "Light triangle on both beams × one loop",
    "light-triangle-with-three-gluon-vertex-top-loop": "Light triangle with a three-gluon vertex and a top line",
    "massless-two-loop-light-subgraph": "Light-quark self-energy and triangle",
    "light-box-both-beams-top-line": "Light box joining both beams to the top line",
    "nonplanar-two-loop": "Non-planar two-loop graphs",
    "coupled-top-loop-higgs-on-loop": "Coupled top loop with Higgs on the loop",
    "planar-two-loop-pentagons": "Planar two-loop pentagons",
    "planar-two-loop-boxes": "Planar two-loop boxes",
    "coupled-top-loop-higgs-on-open-line": "Coupled top loop with Higgs on the open line",
    "two-loop-vertex-top-line": "Two-loop vertex with an internal top line",
    "one-loop-products": "One-loop products without a closed top loop",
    "closed-higgs-factorised": "Higgs on a closed top loop × one loop",
    "scaleless": "Scaleless graphs · exact zeros",
    "two-loop-vertex-pure-gauge": "Massless three-gluon vertex",
    "two-loop-self-energy-insertions": "Two-loop top self-energy",
    "single-top-loop-factorised-open-higgs": "Top loop × one loop with Higgs on the open line",
    "double-closed-top": "Two closed top loops",
    "pure-gauge-gluon-self-energy": "Yang–Mills gluon self-energy in the s channel",
    "on-shell-external-leg-insertions": "On-shell leg insertions with a closed top loop",
    "s-channel-gluon-two-loop-self-energy": "Gluon self-energy with a light loop",
    "light-bubble-x-one-loop-top-current": "Light bubble × one-loop top current",
    "coupled-incoming-vertex-light-loop": "Incoming quark vertex with a light loop",
    "light-bubble-boxes": "Light-dressed boxes between quark and top lines",
    "mixed-light-top-nl-nh": "Mixed light and top loops",
    "s-channel-bubble-chain-gluon-ghost": "Light bubble with a gluon or ghost bubble",
    "top-line-dressed-gluon": "Top line with a light-dressed gluon",
    TRIANGLE: "Light-quark triangle on the top line",
    "nonabelian-top-vertex-light-bubble": "Non-Abelian top vertex with a light bubble",
    "one-loop-incoming-vertex-x-light-bubble": "Incoming quark vertex × light bubble",
    PENTABUBBLE: "Pentabubble between quark and top lines",
    "closed-higgs-coupled": "Top loop carrying the Higgs, coupled to a second loop",
    "gauge-nonplanar": "Non-planar pure-gauge graphs",
    "single-heavy-top-side-and-cross-line": "Top bubble or triangle with Higgs on the open line",
    "gauge-cross-line-planar": "Planar boxes, pentagons and hexagons between quark and top lines",
    "gauge-top-line": "Planar gauge corrections on the open top line",
    "gauge-reducible-products": "One-loop gauge chains on the s-channel gluon",
    "gauge-incoming-vertex": "Planar incoming quark vertex",
    "gauge-s-channel-self-energy": "Gluon self-energy in the s channel",
    "single-heavy-s-channel-and-incoming": "Top loop on the incoming vertex or s-channel gluon",
    "single-heavy-reducible-chains": "Top bubble in a one-loop product",
    "double-heavy": "Two closed top loops",
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def keys(record, names, where):
    require(isinstance(record, dict) and set(record) == set(names.split()), f"Unexpected fields in {where}")


def pinned(root, path, digest):
    name = PurePosixPath(path)
    require(not name.is_absolute() and ".." not in name.parts and str(name) == path, "Unsafe evidence path")
    target = root / name
    require(target.resolve() == target and target.is_file(), "Missing or indirect evidence file")
    data = target.read_bytes()
    require(sha256(data).hexdigest() == digest, f"Evidence changed in {path}")
    return data


# Reviewed setup and measurement records are pinned separately from the public inputs.
CURRENT = "0226c44310dd51b0ff29c8c533bacdd3780bca932643b492bb625bc7d9a91dc7"
SETUP = "c6436dcc13bcca9260f552a6f76ce6080d130855247059eae12f03ab0e0aaed6"
BASE = "70e5c43cb5b2d108ef881b18839710bfb5376c7e"
MEASURED = "90353ff34376667fb352df4ebaadd2c52432a732"
EVALUATOR = "e2930e396b1d469234ac588443145b99c392e3b4"
CONTRACT = "benchmarks/qqbar-nl1-livered/core/data/contract.json"
GROUPS = {"released-before-scoping": "unassigned", "massless-bubble-insertions": "bubble",
          "one-loop-products": "product", "exact-zero-colour": "colour_zero", "exact-zero-scaleless": "scaleless"}
SETTINGS = {"partial", "local", "checked", "input", "direct", "other", "open", "unknown", "zero"}
OUTCOMES = {"unknown", "local", "missing", "fixed", "diagnostic", "checked", "zero", "other"}
SOURCES = {
    "500 GeV result and error budgets": "benchmarks/nl1-archived500-double-virtual/README.md",
    "One-loop squares": SQUARE,
    "Quadratic evaluator": DOCUMENT,
    "Gluon error erratum": "light_squared_double_virtual/HARD_ERROR_ERRATUM.md",
    "Warm call timings": TIMINGS,
    "Quark event inputs": "benchmarks/qqbar-nl1-livered/core/README.md",
    "Planar transport and starting data": "benchmarks/oracle/native_planar/README.md",
    "Graph assignments": "dashboard/remaining/families.json",
    "HEPKit drawing manifest": "dashboard/remaining/renders/render-manifest.json",
}
MEASURED_SOURCES = {
    "Public calculation": DRIVER,
    "500 GeV event": "one_loop_squared/fixtures/squared_amplitudes_500gev.json",
    "1 TeV event": "one_loop_squared/fixtures/squared_amplitudes_1tev.json",
}


def methods_for_graphs(setup):
    """Resolve by inventory class, maximal family and cell. These are overlapping views."""
    records = setup["methods"]
    for key, record in records.items():
        require(re.fullmatch(r"[a-z_]+", key) and len(record["steps"]) == 4, "Invalid setup method")
        for i, (state, text) in enumerate(record["steps"]):
            require(state in (OUTCOMES if i == 3 else SETTINGS) and 1 <= len(text) <= 200,
                    "Invalid setup state or note")
    programme = setup["programme"]
    expected = {(c, p, t) for c in CHANNELS for p in POWERS for t in ("born", "square")}
    require(len(programme) == 12 and {(r["channel"], r["power"], r["term"]) for r in programme} == expected
            and all(row["rows"] and set(row["rows"]) <= records.keys() for row in programme), "Incomplete programme")
    for row in programme:
        power, term = row["power"], row["term"]
        if term == "born":
            expected = "event_method" if power == 2 else "open"
        else:
            expected = "diagnostic" if (row["channel"], power) == ("qqbar", 1) else "benchmarks"
        require(row["evidence"] == expected, "Review new-event eligibility")
    ids = {name: n for n, name in enumerate(records)}
    totals = Counter()
    exceptions = {(entry["cell"], name): entry for entry in setup["zeros"] for name in entry["names"]}
    assignments = set()
    unassigned = set()

    def resolve(cell, group, graph):
        family = graph["integral_family"]
        if family is None:
            code = GROUPS[graph["group"]]
            method = setup["other"][cell][group][code]
            unassigned.add((cell, group, code))
        else:
            method = setup["assignments"][family][cell]
            assignments.add((family, cell))
        totals[method] += 1
        extra = exceptions.pop((cell, graph["name"]), None)
        if extra:
            require(extra["parent"] == method and graph["status"] == "complete", "Incorrect zero subset")
        return [ids[method]] + ([extra["reason"]] if extra else [])

    def conclude():
        require(not exceptions and assignments == {(k, c) for k, v in setup["assignments"].items() for c in v},
                "Unmatched setup assignment")
        require(unassigned == {(c, g, k) for c, groups in setup["other"].items()
                              for g, rules in groups.items() for k in rules}, "Unused graph rule")
        for name, record in records.items():
            if "count" in record:
                require(totals[name] == record["count"], "Method and graph counts disagree")
        for row in programme:
            if row["term"] == "born" and row["power"] == 1:
                require(sum(totals[key] for key in row["rows"]) == (87 if row["channel"] == "qqbar" else 443),
                        "Incomplete linear partition")
        referenced = {name for row in programme for name in row["rows"]}
        require(set(records) == set(totals) | referenced, "Unreferenced setup evidence")
        return {"methods": [dict(id=key, **v) for key, v in records.items()], "programme": programme}
    return resolve, conclude


def point_measurements(costs, sources):
    """Validate reviewed aggregates. Public inputs identify the calculation, not the timing harness."""
    scope = {
        "revision": MEASURED, "reviewed_utc": "2026-12-18", "power": 2, "observable": "double_virtual",
        "harness": "private", "process": "fresh_one_event", "pinned_logical_cpus": 1,
        "host": "shared_linux", "cache": "warm_executable", "independent_ir_check": "separate",
        "launches_per_cell": 11, "statistic": "separate_medians", "wall": "spawn_through_wait4",
        "cpu": "worker_user_plus_system", "peak_rss_bytes": None,
    }
    require(set(costs) == {*scope, "events"} and all(type(costs[k]) is type(v) and costs[k] == v
                                                    for k, v in scope.items()), "Unexpected timing scope")
    events = costs["events"]
    require(isinstance(events, list) and len(events) == 2, "Expected two timed events")
    for energy, event in zip((500, 1000), events):
        keys(event, "energy_GeV both qqbar gg", "timed event")
        require(type(event["energy_GeV"]) is int and event["energy_GeV"] == energy, "Wrong timed event")
        for channel in ("both", *CHANNELS):
            pair = event[channel]
            keys(pair, "wall_ns worker_cpu_us", "timing medians")
            require(all(type(v) is int and 0 < v < 2**53 for v in pair.values()), "Invalid timing median")

    require(audit.git_succeeds("merge-base", "--is-ancestor", MEASURED, BASE), "Unrelated measurement source")
    manifest = json.loads(sources[MANIFEST])
    inputs = manifest["sha256"]
    driver_hash = manifest["generator"]["uncommitted_sources_sha256"][DRIVER]
    for path in (MANIFEST, SEED, *MEASURED_SOURCES.values()):
        raw = sources[path]
        require(raw == audit.git("cat-file", "blob", f"{MEASURED}:{path}"), "Measurement input changed")
        if path != MANIFEST:
            require(sha256(raw).hexdigest() == (driver_hash if path == DRIVER else inputs[path]),
                    "Measurement input differs from the public manifest")
    return costs


def metrics(spec, catalogue, sources, groups, census):
    snapshot = spec["snapshot"]
    require(snapshot["revision"] == BASE and snapshot["latest_science"] == catalogue["latest_science"] == EVALUATOR,
            "Unexpected snapshot or evaluator")
    require(audit.git_succeeds("merge-base", "--is-ancestor", EVALUATOR, BASE), "Unrelated evaluator")
    stamp = audit.utc_time(audit.git("show", "-s", "--format=%cI", BASE).decode().strip())
    require(stamp == snapshot["timestamp"] and stamp[:10] == snapshot["date"], "Incorrect base date")
    rows = spec["coefficients"]
    require([(r["channel"], r["power"]) for r in rows] == [(c, p) for p in POWERS for c in CHANNELS],
            "Expected both channels for every power")
    ledger = {(m["channel"], int(m["flavour"][-1]), m["observable"]): m["status"]
              for m in catalogue["milestones"]}
    require(len(ledger) == len(catalogue["milestones"]) == 18, "Incomplete scientific record")
    for row in rows:
        ch, p = row["channel"], row["power"]
        keys(row, "channel power reference published fresh", "coefficient")
        states = [ledger[ch, p, obs] for obs in audit.OBSERVABLES]
        require(states == (["complete"] * 3 if p == 2 else ["partial", "complete", "open"]),
                "Review both benchmark points")
        require(row["reference"] == {1: ["qualified", "complete", "qualified"], 2: ["complete"] * 3,
                                     0: ["partial", "complete", "open"]}[p], "Unsupported reference status")
        require(row["published"] == (["complete"] * 3 if p == 2 else
                ["partial" if p == 1 else "open", "complete", "open"]), "Unsupported 1 TeV status")
        expected = (["ready", "joint", "ready"] if p == 2 else ["open", "fixed", "open"] if p == 0 else
                    ["diagnostic", "diagnostic", "refused"] if ch == "qqbar" else ["partial", "fixed", "open"])
        require(row["fresh"] == expected, "Unsupported new event")
    costs = point_measurements(spec["point_costs"], sources)
    tallies = {(r["channel"], r["power"]): tuple(r["counts"][k] for k in audit.STATES) for r in census}
    require(tallies == {("qqbar", 1): (87, 0, 0, 0), ("gg", 1): (443, 0, 0, 0),
                        ("qqbar", 0): (451, 0, 0, 188), ("gg", 0): (1954, 1, 0, 1358)}, "Review graph counts")
    refusal = dict(spec["refusal"])
    lead = json.loads(sources["dashboard/livered.json"])["nl1_events"]["changing_momenta"]
    require(lead["verdict"] == "partial" and "77 of the 87 terms" in lead["lead"] and
            len(lead["lead_rows"]) == refusal["refusals"] == 7 and
            all(r["outcome"].startswith("Refused") for r in lead["lead_rows"]), "Refusal changed")
    require([x["family"] for x in refusal["missing"]] == [TRIANGLE, PENTABUBBLE] and
            [x["terms"] for x in refusal["missing"]] == [6, 4] and
            (refusal["terms"], refusal["total"], refusal["groups"]) == (77, 87, 6), "Incomplete refusal")
    refusal["missing"] = [dict(family=groups["qqbar", 1, x["family"]][0], terms=x["terms"]) for x in refusal["missing"]]
    timing = json.loads(sources[TIMINGS])
    joint = spec["joint"]
    require(joint["scope"] == "both_channels_from_momenta" and joint["thread_count"] == 1
            and joint["pinned_cores"] is None and joint["statistic"] == "warm_median", "Invalid joint clock")
    require(joint["setup"] == {"prepare_weights": timing["weights_prepare_seconds"],
                               "parse_bubble": timing["bubble_source_parse_seconds"]}, "Incorrect setup time")
    # The fixture stores a generic repetition count. The end-to-end loop is separate.
    require(b"let t_end = time(20," in sources[DRIVER], "Review timing loops")
    require(len(joint["events"]) == len(timing["events"]) == 2, "Missing warm measurements")
    for energy, label, row, ref in zip((500, 1000), ("archived_500gev", "authors_1tev"), joint["events"], timing["events"]):
        require(row["energy_GeV"] == energy and label == ref["event"] and row["cpu_s"] is row["peak_rss_bytes"] is None
                and row["wall_s"] == ref["median_warm_seconds"]["end_to_end_both_channels_from_momenta"],
                "Warm benchmark differs from the two-channel fixture")
    components = []
    for item in spec["components"]:
        require(item["scope"] == "one_core", "Unknown component scope")
        for m in item["samples"]:
            require(m["wall_s"] > 0 and (m["cpu_s"] is None or m["cpu_s"] > 0) and
                    (m["peak_rss_bytes"] is None or type(m["peak_rss_bytes"]) is int and m["peak_rss_bytes"] > 0),
                    "Invalid component measurement")
        components.append(dict(item, family=groups["qqbar", 1, item["family"]][0]))
    links = {label: f"{audit.REPOSITORY}/blob/{rev}/{path}"
             for rev, paths in ((BASE, SOURCES), (MEASURED, MEASURED_SOURCES)) for label, path in paths.items()}
    return dict(coefficients=rows, snapshot=snapshot, refusal=refusal, point_costs=costs, joint=joint,
                components=components, lower=spec["lower"], sources=links)


def project(here=HERE, *, drawings=None, pipeline=None, catalogue=None):
    """Check the published inventories, then construct a small, closed client schema."""
    spec = json.loads(pinned(here, "evidence/current.json", CURRENT))
    setup = json.loads(pinned(here, "evidence/setup.json", SETUP))
    sources = {p: pinned(here.parent, p, digest) for p, digest in {**spec["basis"], **setup["basis"]}.items()}
    require(set((SOURCES | MEASURED_SOURCES).values()) <= sources.keys(), "Unverified source link")
    for name, content in sources.items():
        require(content == audit.git("cat-file", "blob", f"{BASE}:{name}"), f"Source differs at base: {name}")
    resolve, conclude = methods_for_graphs(setup)
    folder = here / "remaining"
    recorded = json.loads(sources["dashboard/catalogue.json"])
    require(catalogue is None or catalogue == recorded, "Custom catalogue cannot replace the reviewed record")
    catalogue = recorded
    pipeline = pipeline if pipeline is not None else json.loads((here / audit.PIPELINE_FILE).read_bytes())
    drawings = drawings if drawings is not None else (here / "drawings.json").read_bytes()
    assets = json.loads(drawings)
    families = json.loads((folder / "families.json").read_bytes())
    require(assets["revision"] == pipeline["revision"] == catalogue["revision"], "Mixed evidence revisions")
    require(assets["schema_version"] == 1, "Unknown drawings version")
    require(drawings == audit.git("cat-file", "blob", f"{BASE}:dashboard/drawings.json"),
            "Drawings differ from the reviewed collection")
    renders = audit.load_renders(folder)
    pictures = assets["drawings"]
    require(len(renders) == len(pictures) and all(audit.compact_svg(svg) == pictures.get(key)
            for (_, key), svg in renders.items()), "Drawings do not match the HEPKit manifest")
    # The asset stays byte-for-byte unchanged. Compact, sorted positions keep raw IDs off the page.
    slots = {key: i for i, key in enumerate(sorted(pictures))}
    used = set()
    unscoped = Counter()

    def picture(cell, rep):
        key = rep["id"]
        require(audit.find_render(renders, cell, key, "representative") and key in slots,
                "Drawing belongs to another cell")
        used.add(key)
        return slots[key]

    roster = json.loads(sources[CONTRACT])["roster"]
    roles = {h: (name, role) for role, assignments in roster.items() for name, h in assignments.items()}
    require(len(roles) == sum(map(len, roster.values())) == 87, "Invalid evaluator roster")
    route = {"q36": "quark_current", "mixed8": "quark_current", "topline8": "quark_top",
             "topside6": "quark_top", "q11": "quark_product", "crossline8": "quark_boxes",
             "triangle6": "quark_triangles", "penta4": "quark_pentagons"}
    maximal = families["maximal_families"]
    indices = {entry["id"]: i for i, entry in enumerate(maximal)}
    require(len(indices) == len(maximal) == families["totals"]["families"]["maximal_up_to_crossings"],
            "Duplicate or missing maximal families")
    require(sum(not m["planar"] for m in maximal) ==
            families["totals"]["families"]["non_planar_maximal_up_to_crossings"], "Non-planar count differs")
    cells, groups, lookup, binding, census = [], [], {}, {}, []
    for ch in CHANNELS:
        for power in (1, 0):
            cell = f"{ch}-two_loop_born-{power}"
            source = json.loads((folder / f"{cell}.json").read_bytes())
            require(source["cell"] == cell and source["total"]["count"] == families["cells"][cell]["graphs"],
                    f"Wrong graph cell or total in {cell}")
            rows = source["families"]
            items = audit.read_items(folder / f"{cell}-items.jsonl", rows, source["total"]["count"], cell)
            names, tally = set(), Counter()
            for family in rows:
                key = family["id"]
                require(key in TITLES and (ch, power, key) not in lookup, "Unknown or duplicate graph family")
                graphs = family["graphs"] = items[key]
                require(len(graphs) == family["count"] > 0, "Invalid graph family count")
                display = []
                for graph in graphs:
                    name = graph["name"]
                    require(re.fullmatch(r"D\d{3,4}", name) and int(name[1:]) not in names, "Invalid graph name")
                    number = int(name[1:])
                    names.add(number)
                    if (None, graph["id"]) in renders:
                        unscoped[graph["id"]] += 1
                    binding[cell, graph["id"]] = (len(groups), number, graph["integral_family"])
                    integral = graph["integral_family"]
                    tally[graph["status"]] += 1
                    detail = resolve(cell, key, graph)
                    if (ch, power) == ("qqbar", 1):
                        label, role = roles.pop(graph["id"])
                        require(label == name and list(setup["methods"])[detail[0]] == route[role],
                                "Quark terms assigned to the wrong setup row")
                    display.append([number, graph["status"], None if integral is None else indices[integral], *detail])
                examples = []
                for rep in family["representative_graphs"]:
                    location = binding.get((cell, rep["id"]))
                    require(location and location[0] == len(groups) and int(rep["name"][1:]) == location[1],
                            "Representative is outside its graph family")
                    examples.append([location[1], picture(cell, rep)])
                require(examples and len({e[0] for e in examples}) == len(examples),
                        "Missing or repeated representative")
                lookup[ch, power, key] = len(groups), len(graphs)
                groups.append({"channel": ch, "power": power, "title": TITLES[key],
                               "graphs": sorted(display), "examples": examples})
            counts = {key: tally[key] for key in audit.STATES}
            require(counts == source["consistency"]["status_totals"] == families["cells"][cell]["progress"],
                    f"Graph counts disagree in {cell}")
            cells.append(source)
            census.append({"channel": ch, "power": power, "counts": counts})

    require(not roles, "Unmatched quark term")
    require(set(families["cells"]) == {c["cell"] for c in cells}, "Unexpected census cells")
    audit.check_graph_assignments(cells, families)
    require(audit.render_validation(folder, renders, cells, families, pictures), "Missing HEPKit validation")
    validation = json.loads((folder / "renders/validation.json").read_bytes())
    for slot in validation["slots"]:
        for target in slot["targets"]:
            _, number, _ = binding[slot["cell"], target["graph_id"]]
            require(re.fullmatch(r"D\d{3,4}", target["name"]) and int(target["name"][1:]) == number,
                    "HEPKit caption differs from the inventory name")
    stages = [stage for stage, _, _ in audit.PIPELINE_STAGES]
    progress = {row["family"]: row for row in pipeline["rows"]}
    require(len(progress) == len(pipeline["rows"]) and set(progress) == set(indices), "Wrong pipeline families")
    expected = {}
    for item in families["pipeline"]["records"]:
        require(item["family"] in indices and item["stage"] in stages and item["state"] in ("partial", "public"),
                "Unknown family stage")
        key = item["family"], item["stage"]
        if expected.get(key) != "public":
            expected[key] = item["state"]
    integrals = []
    for entry in maximal:
        key = entry["id"]
        rep = entry["representative_graph"]
        group, number, assigned = binding[rep["cell"], rep["id"]]
        require(assigned == key and number == int(rep["name"][1:]), "Wrong maximal family representative")
        row = progress[key]
        require(type(entry["planar"]) is bool and 0 <= entry["n_top_lines"] <= entry["n_lines"]
                and [entry[k] for k in ("n_lines", "n_top_lines", "planar", "graphs_assigned")] ==
                [row[k] for k in ("lines", "top_lines", "planar", "graphs")], "Wrong integral family metadata")
        require({state: sum(v["progress"][state] for v in entry["by_cell"].values()) for state in audit.STATES}
                == entry["progress"] and sum(entry["progress"].values()) == row["graphs"],
                "Wrong integral family coverage")
        states = [row["stages"][stage]["state"] for stage in stages]
        require(states == [expected.get((key, stage), "not started") for stage in stages],
                "Pipeline differs from public records")
        integrals.append({"lines": row["lines"], "topLines": row["top_lines"], "planar": row["planar"],
                          "t1": key == "M50201ed2d8", "example": [group, number, picture(rep["cell"], rep)]})
    require(all(count == 1 for count in unscoped.values()), "Ambiguous HEPKit identity")
    require(used == set(pictures), "Unassigned HEPKit drawings")
    answers = metrics(spec, catalogue, sources, lookup, census)
    # Include only the two front-page illustrations in the first response. All other
    # representatives remain in the separately verified HEPKit asset.
    priority = {}
    names = sorted(pictures)
    for row in answers["refusal"]["missing"]:
        group = groups[row["family"]]
        require(len(group["graphs"]) == row["terms"], "Incorrect missing group")
        slot = group["examples"][0][1]
        priority[str(slot)] = pictures[names[slot]]
    return {"schema": 4, **answers, **conclude(), "census": census, "families": groups,
            "integrals": integrals, "priority": priority, "drawingsSha256": sha256(drawings).hexdigest()}


def encode(payload):
    return (json.dumps(payload, ensure_ascii=False, allow_nan=False, separators=(",", ":")) + "\n").encode()
