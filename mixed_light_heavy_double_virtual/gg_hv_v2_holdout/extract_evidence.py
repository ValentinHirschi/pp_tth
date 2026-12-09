#!/usr/bin/env python3
"""Filter the four raw driver outputs into the released evidence file.

usage: python -B extract_evidence.py RUNS_DIR OUT.json
       python -B extract_evidence.py RUNS_DIR --compare EVIDENCE.json

OUT.json receives everything except the ordered colour amplitudes of the
refit and one-ulp variants, which go to OUT-colour.json next to it (each file
stays below 3 MB). The checker merges the two.

With --compare, the runs present in RUNS_DIR are filtered the same way and
compared with EVIDENCE.json field by field, ignoring only wall-clock timings.
A replay need not contain native_generation_order.json (an earlier driver
revision that summed graphs in generation order); it is then skipped.

RUNS_DIR holds native.json, refits.json, controls.json and
native_generation_order.json written by source/v2_holdout.rs (about 9 MB in
total). The filter keeps every number the checker uses: all five Laurent
orders of every all-graph and per-graph projection at both scales, the
per-helicity eps^2 value and ordered colour amplitudes of every graph, the per-helicity all-order value and
radius components of the all-graph sum, the fit diagnostics and the timings.
Per-graph radii are not used and not kept. It drops the loop-momentum lists of the off-training numerator
holdouts (keeping count and worst error per dimension) and stores repeated
native projections once, with a SHA-256 of their canonical per-graph block.
Standard library only; the output is deterministic.
"""

import hashlib
import json
import sys
from pathlib import Path

SCHEMA = "pp_tth.mixed_light_heavy_double_virtual.gg_hv_v2_holdout.evidence/1"
RUNS = ("native", "refits", "controls", "native_generation_order")
TIMING = {"seconds", "projector_setup_seconds", "total_seconds", "all_projection_seconds", "projection_seconds"}
EVENTS = ("archived_500gev", "authors_1tev")
SCALES = ("mu_mt", "mu2_1")
# (run, variant) -> detail level; every other variant keeps full per-graph detail
DIGEST_ONLY = {("refits", "native"), ("controls", "native")}
ALL_ONLY = {("controls", "eps_direction_zeroed"), ("native_generation_order", "native")}
META = ("class", "terms", "fit_rank", "training_sites", "builtin_holdout_points", "builtin_holdout_scaled_error",
        "builtin_holdout_cartesian_error", "condition", "coefficients_vs_native", "projection_seconds")


def canonical(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False)


def graph_block(variant, ev):
    """Per-graph numbers that define a projection; hashed for repeated natives."""
    out = {}
    for g, x in variant["events"][ev]["graphs"].items():
        out[g] = {s: {"V": x[s]["V"], "per_helicity_eps2": [h[4] for h in x[s]["per_helicity"]]} for s in SCALES}
    return out


def holdout_summary(rows):
    by = {}
    for r in rows:
        d = by.setdefault(str(r["D"]), {"points": 0, "errors": 0, "max_scaled_error": 0.0})
        if "error" in r:
            d["errors"] += 1
        else:
            d["points"] += 1
            d["max_scaled_error"] = max(d["max_scaled_error"], r["scaled_error"])
    return by


def extract_variant(run, v):
    key = (run, v["name"])
    out = {"name": v["name"], "config": v["config"], "resolved": v["resolved"], "seconds": v["seconds"],
           "projector_setup_seconds": v["projector_setup_seconds"], "events": {}}
    for ev in EVENTS:
        e = v["events"][ev]
        oe = {"seconds": e["seconds"], "all_projection_seconds": e["all"]["projection_seconds"], "all": {}}
        for s in SCALES:
            a = e["all"][s]
            oe["all"][s] = {"V": a["V"], "abs_error": a["abs_error"], "abs_error_components": a["abs_error_components"],
                            "per_helicity": a["per_helicity"], "colour_eps2": a["colour_eps2"]}
        if key in DIGEST_ONLY:
            oe["graphs_sha256"] = hashlib.sha256(canonical(graph_block(v, ev)).encode()).hexdigest()
        elif key not in ALL_ONLY:
            graphs = {}
            for g, x in e["graphs"].items():
                row = {k: x[k] for k in META}
                if "numerator_holdouts" in x:
                    row["numerator_holdouts"] = holdout_summary(x["numerator_holdouts"])
                for s in SCALES:
                    row[s] = {"V": x[s]["V"], "per_helicity_eps2": [h[4] for h in x[s]["per_helicity"]],
                              "colour_eps2": x[s]["colour_eps2"]}
                graphs[g] = row
            oe["graphs"] = graphs
        out["events"][ev] = oe
    return out


COLOUR_SCHEMA = "pp_tth.mixed_light_heavy_double_virtual.gg_hv_v2_holdout.evidence_colour/1"


def split_colour(doc):
    """Move per-graph colour_eps2 of every variant except native/native into a separate document."""
    colour = {"schema": COLOUR_SCHEMA, "runs": {}}
    for r, run in doc["runs"].items():
        for v in run["variants"]:
            if (r, v["name"]) == ("native", "native"):
                continue
            for ev, e in v["events"].items():
                for g, row in e.get("graphs", {}).items():
                    for s in SCALES:
                        c = row[s].pop("colour_eps2")
                        colour["runs"].setdefault(r, {}).setdefault(v["name"], {}).setdefault(ev, {}).setdefault(g, {})[s] = c
    return colour


def merge_colour(doc, colour):
    for r, run in doc["runs"].items():
        for v in run["variants"]:
            for ev, e in v["events"].items():
                for g, row in e.get("graphs", {}).items():
                    for s in SCALES:
                        if "colour_eps2" not in row[s]:
                            row[s]["colour_eps2"] = colour["runs"][r][v["name"]][ev][g][s]
    return doc


def colour_path(path):
    return path.with_name(path.stem + "-colour" + path.suffix)


def dump(obj, depth, indent=0):
    """Indented JSON down to `depth`, compact single lines below it."""
    pad = " " * indent
    if depth == 0 or not isinstance(obj, (dict, list)) or not obj:
        return canonical(obj)
    if isinstance(obj, dict):
        items = [f'{pad} {json.dumps(k)}: {dump(obj[k], depth - 1, indent + 1)}' for k in sorted(obj)]
        return "{\n" + ",\n".join(items) + "\n" + pad + "}"
    items = [f"{pad} {dump(x, depth - 1, indent + 1)}" for x in obj]
    return "[\n" + ",\n".join(items) + "\n" + pad + "]"


def differences(a, b, path=""):
    """Paths at which a and b differ, ignoring wall-clock timing fields."""
    if isinstance(a, dict) and isinstance(b, dict):
        out = []
        for k in sorted(a.keys() | b.keys()):
            if k in TIMING:
                continue
            if k not in a or k not in b:
                out.append(f"{path}/{k} missing")
            else:
                out += differences(a[k], b[k], f"{path}/{k}")
        return out
    if isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            return [f"{path} length"]
        return [d for i, (x, y) in enumerate(zip(a, b)) for d in differences(x, y, f"{path}[{i}]")]
    return [] if a == b else [path]


def compare(runs_dir, evidence_path):
    fixture = merge_colour(json.loads(evidence_path.read_text()), json.loads(colour_path(evidence_path).read_text()))
    present = [r for r in RUNS if (runs_dir / f"{r}.json").is_file()]
    raw = {r: json.loads((runs_dir / f"{r}.json").read_text()) for r in present}
    bad = []
    for r in present:
        if raw[r]["graphs"] != fixture["graphs"]:
            bad.append(f"{r}/graphs")
        mine = [extract_variant(r, v) for v in raw[r]["variants"]]
        bad += differences(mine, fixture["runs"][r]["variants"], r)
    print("compared runs:", ", ".join(present), "| skipped:", ", ".join(r for r in RUNS if r not in present) or "none")
    print("Replay", "IDENTICAL (timings excluded)" if not bad else f"DIFFERS at {len(bad)} paths, e.g. {bad[:5]}")
    return 0 if not bad else 2


def main():
    if len(sys.argv) == 4 and sys.argv[2] == "--compare":
        raise SystemExit(compare(Path(sys.argv[1]), Path(sys.argv[3])))
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    runs_dir, out_path = Path(sys.argv[1]), Path(sys.argv[2])
    raw = {r: json.loads((runs_dir / f"{r}.json").read_text()) for r in RUNS}
    first = raw["native"]["variants"][0]
    events = {}
    for ev in EVENTS:
        e = first["events"][ev]
        events[ev] = {"top_mass": e["top_mass"], "born_spin_colour_sum": e["born_spin_colour_sum"],
                      "born_helicity_amplitudes": e["born_helicity_amplitudes"]}
    for r in RUNS:
        if raw[r]["graphs"] != raw["native"]["graphs"]:
            raise SystemExit(f"graph census differs in {r}")
        for v in raw[r]["variants"]:
            for ev in EVENTS:
                e = v["events"][ev]
                if [e["top_mass"], e["born_spin_colour_sum"], e["born_helicity_amplitudes"]] != list(events[ev].values()):
                    raise SystemExit(f"event data differ in {r}/{v['name']}/{ev}")
    doc = {
        "schema": SCHEMA,
        "laurent_orders": [-2, -1, 0, 1, 2],
        "complex_encoding": "[real, imaginary]",
        "units": "GeV^-2; V = 2<B|M1,h>, HV, 16 helicities, unaveraged SU(3) colour sum, g_s = 1, y_t/sqrt2 = 1",
        "graphs": raw["native"]["graphs"],
        "events": events,
        "runs": {r: {"total_seconds": raw[r]["total_seconds"],
                     "variants": [extract_variant(r, v) for v in raw[r]["variants"]]} for r in RUNS},
    }
    colour = split_colour(doc)
    for path, obj, depth in ((out_path, doc, 9), (colour_path(out_path), colour, 6)):
        text = dump(obj, depth) + "\n"
        json.loads(text)
        path.write_text(text)
        print(f"wrote {path} ({len(text)} bytes)")


if __name__ == "__main__":
    main()
