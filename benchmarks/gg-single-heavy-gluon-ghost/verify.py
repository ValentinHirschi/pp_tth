"""Re-select the 28 gluon/ghost graphs, check every stored coefficient and rebuild the published error budgets."""
import argparse
import copy
import json
import math
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import budget
from budget import FIX, read, require
from census import select


def verify_files():
    manifest = read(HERE / "provenance.json")
    for root, block in ((HERE.parents[1], "repository_inputs_sha256"), (HERE, "release_files_sha256")):
        for name, want in manifest[block].items():
            require(budget.sha256(root / name) == want, f"pinned input {name}")
    return manifest


def load():
    selection = select()
    names = {g["name"]: g for g in selection["graphs"]}
    events = {}
    for key in budget.EVENTS:
        event = read(FIX / f"event-{key}.json.gz")
        require(event["key"] == key and event["point"] == budget.EVENTS[key], "event fixture label")
        event["selection"] = names
        events[key] = event
    return selection, events, read(FIX / "controls.json.gz"), read(FIX / "points.json")


def compute(selection, events, control, points, report=None):
    zeros = {k: budget.check_event(k, e) for k, e in events.items()}
    require(all(z == 6 for z in zeros.values()), "four scaleless and two reference zeros per event")
    report = report or budget.open_report()
    return budget.build(selection, events, report, control, points), report


def rejected(name, function):
    try:
        function()
    except (ValueError, KeyError):
        return name
    raise ValueError("deliberate error escaped detection: " + name)


def deliberate_errors(selection, events, control, points, table, report):
    caught = []
    ev = events["500"]
    rows = budget.graph_rows(ev["native"], "raw")
    names = budget.members_of(ev["native"], "union28")
    caught.append(rejected("duplicate graph", lambda: budget.group_sum(rows, names + names[:1])))
    caught.append(rejected("invented graph", lambda: budget.group_sum(rows, names[:-1] + ["D9999"])))

    def mutate(edit):
        bad = copy.deepcopy(ev)
        edit(bad)
        return lambda: budget.check_event("500", bad)

    def flip(e):
        e["native"]["graphs"]["D0711"]["raw"][5][0] *= -1
    caught.append(rejected("sign flip of one finite graph coefficient", mutate(flip)))

    def conjugate(e):
        g = e["native"]["graphs"]["D1590"]
        for rows_ in [g["raw"], g["exp"], *g["helicities"].values()]:
            for z in rows_:
                z[1] = -z[1]
    caught.append(rejected("complex conjugation of one directed graph", mutate(conjugate)))

    def drop(e):
        e["native"]["graphs"]["D0444"]["helicities"]["++++"] = [[0.0, 0.0]] * len(budget.STORED)
    caught.append(rejected("dropped helicity", mutate(drop)))

    def mislabel(e):
        e["native"]["graphs"]["D1815"]["scaleless"] = True
    caught.append(rejected("reference-dependent zero labelled scaleless", mutate(mislabel)))

    def exchange(e):
        g = e["native"]["graphs"]
        for k in ("raw", "exp", "helicities"):
            g["D0765"][k], g["D0711"][k] = g["D0711"][k], g["D0765"][k]
    bad = copy.deepcopy(ev)
    exchange(bad)
    caught.append(rejected("sum-preserving exchange of two graphs", lambda: budget.independent_controls("500", bad)))

    def corrupt(path, value):
        bad = copy.deepcopy(table)
        node = bad
        for p in path[:-1]:
            node = node[p]
        node[path[-1]] = value(node[path[-1]])
        return lambda: budget.compare_tables(computed, bad)
    computed = table
    caught.append(rejected("retracted 33 mu^2=1 finite 2Re error 1.6e-13 in the 61 union", corrupt(
        ["union61", "500mu1", "raw_2Re", "modelled_absolute_error"],
        lambda v: v[:4] + [1.6e-13 + table["union61"]["500mu1"]["raw_2Re"]["components"]
                           ["gluon_ghost28_modelled_absolute_error"][4]] + v[5:])))
    caught.append(rejected("scale-transport source dropped at mu^2=1", corrupt(
        ["events", "500mu1", "groups", "union28", "raw_2Im", "sources", "scale_transport"],
        lambda v: [0.0] * len(v))))
    mu = events["500mu1"]
    log_mu = 2 * math.log(float(mu["mu2"]) / float(events["500"]["mu2"]))
    unsigned = {"2Re": [0.0] * len(budget.ORDERS), "2Im": [0.0] * len(budget.ORDERS)}
    base = budget.helicity_rows(events["500"]["native"])
    for n in names:
        for h in budget.HELICITIES:
            absolute = [complex(abs(z.real), abs(z.imag)) for z in base[n][h]]
            moved = budget.shift(absolute, abs(log_mu))
            for axis in unsigned:
                for i, k in enumerate(budget.ORDERS):
                    unsigned[axis][i] += abs(budget.part(moved[k + 5], axis))
    caught.append(rejected("unsigned magnitudes transported in place of signed amplitudes", corrupt(
        ["events", "500mu1", "groups", "union28", "raw_2Re", "sources", "scale_transport"],
        lambda v: unsigned["2Re"])))
    caught.append(rejected("sign of the 700 GeV union", corrupt(
        ["events", "700", "groups", "union28", "raw_2Re", "central"], lambda v: [-x for x in v])))
    caught.append(rejected("ref-dependent 61 shift reported as zero", corrupt(
        ["union61", "1000", "polarisation_reference", "raw_2Re", "union61_top_minus_beam"], lambda v: [0.0] * len(v))))
    bad_points = copy.deepcopy(points)
    bad_points["q5zr"]["mt"] = "172"
    caught.append(rejected("q5zr top mass 172 GeV", lambda: budget.physical_points(bad_points)))
    bad_control = copy.deepcopy(control)
    bad_control["union28_raw"]["mass1.01"] = bad_control["native_union28_raw"]
    caught.append(rejected("undetected mass change", lambda: budget.controls(bad_control, table_budget500(events))))
    return caught


def table_budget500(events):
    return budget.error_budget("500", events["500"], events)


def compare_fresh(key, fresh, event):
    """Bitwise comparison of a regenerated evaluate28 output with every stored central and helicity."""
    require((fresh["point"], fresh["mu2"], fresh["mt"], fresh["s"]) == (event["point"], event["mu2"], event["mt"], event["s"]),
            "regenerated event differs")
    checks = 0
    for name, g in event["native"]["graphs"].items():
        f = fresh["graphs"][name]
        pairs = [(g[t], f[t]) for t in ("raw", "exp")]
        pairs += [(g["helicities"][h], hr) for h, hr in zip(budget.HELICITIES, f["helicity_raw"], strict=True)]
        for a, b in pairs:
            require(a == [b["complex"][str(k)] for k in budget.STORED], f"{key} regenerated {name}")
            checks += len(budget.STORED)
    return checks


def run():
    t, c = time.perf_counter(), time.process_time()
    manifest = verify_files()
    selection, events, control, points = load()
    result, report = compute(selection, events, control, points)
    table = read(HERE / "results.json")
    budget.compare_tables(result, table)
    result["deliberate_errors_caught"] = deliberate_errors(selection, events, control, points, table, report)
    result["pinned_open33_commit"] = manifest["open33_public_source"]
    return result, events, (time.perf_counter() - t, time.process_time() - c)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--json", type=Path, help="write the recomputed report, including deliberate-error names")
    ap.add_argument("--graph", help="print one directed ID (or name) with all events and 16 helicities")
    ap.add_argument("--regenerated", nargs=2, metavar=("KEY", "FILE"), action="append", default=[])
    a = ap.parse_args()
    result, events, (wall, cpu) = run()
    for key, path in a.regenerated:
        require(key in events, "unknown event key")
        result.setdefault("fresh_reproduction", {})[key] = compare_fresh(key, json.loads(Path(path).read_text()), events[key])
    if a.graph:
        sel = {g["id"]: g for g in result["inventory"]["graphs"]} | {g["name"]: g for g in result["inventory"]["graphs"]}
        require(a.graph in sel, "ID outside the 28")
        g = sel[a.graph]
        print(json.dumps({**g, "events": {k: {**e["graphs"][g["id"]],
                                                "undoubled_complex_helicities_raw": events[k]["native"]["graphs"][g["name"]]["helicities"]}
                                            for k, e in result["events"].items()}}, indent=1))
    if a.json:
        a.json.write_text(json.dumps(result, indent=1, allow_nan=False) + "\n")
    finite = budget.ORDERS.index(0)
    for key, e in result["events"].items():
        u = e["groups"]["union28"]["raw_2Re"]
        print(f"{key:>6} union28 raw 2Re eps^0 {u['central'][finite]:+.10e} +- {u['modelled_absolute_error'][finite]:.2e}")
    for key, e in result["union61"].items():
        u = e["raw_2Re"]
        print(f"{key:>6} union61 raw 2Re eps^0 {u['central'][finite]:+.10e} +- {u['modelled_absolute_error'][finite]:.2e}")
    print(f"PASS {len(result['deliberate_errors_caught'])} deliberate errors caught; {wall:.2f} s wall, {cpu:.2f} s process CPU "
          "(plus the pinned 33 verifier subprocess)")


if __name__ == "__main__":
    main()
