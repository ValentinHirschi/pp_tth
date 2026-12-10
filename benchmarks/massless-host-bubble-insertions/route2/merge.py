"""Merge the route-2 shards (route2/out/shard-*.json) into route2/results.json with per-family summaries."""
import glob
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def main():
    res = None
    secs = []
    for f in sorted(glob.glob(str(HERE / "out" / "shard-*-of-*.json"))):
        d = json.loads(Path(f).read_text())
        secs.append(d["seconds"])
        if res is None:
            res = {k: v for k, v in d.items() if k not in ("graphs", "seconds")}
            res["graphs"] = {}
        res["graphs"].update(d["graphs"])
    import compare as C2
    for gid, g in res["graphs"].items():
        worst = 0.0
        for e, row in g["eps"].items():
            gscale = max(abs(complex(*x["route1"])) for x in row.values())
            for pn, x in row.items():
                x1, x2 = complex(*x["route1"]), complex(*x["route2"])
                x["both_zero"] = C2.is_zero(x1, x2, gscale)
                x["rel_diff"] = None if x["both_zero"] else abs(x1 - x2) / max(abs(x1), abs(x2))
                if not x["both_zero"]:
                    worst = max(worst, x["rel_diff"])
        g["worst_rel_diff"] = worst
    res["zero_criterion"] = "both routes below max(%g GeV^-2, %g x largest part of the same graph at the same eps)" % (C2.ZERO, C2.ZERO_REL)
    fam = {}
    for gid, g in res["graphs"].items():
        key = "%s|%s" % (g["host_family_fixed"], g["channel"])
        f = fam.setdefault(key, dict(graphs=0, values_compared=0, zero_values=0, worst_rel_diff=0.0, worst_graph=None,
                                     max_route2_interpolation_shift_rel=0.0, seconds=0.0))
        f["graphs"] += 1
        f["seconds"] += g["seconds"]
        for e, row in g["eps"].items():
            for pn, x in row.items():
                if x["both_zero"]:
                    f["zero_values"] += 1
                    continue
                f["values_compared"] += 1
                if x["rel_diff"] > f["worst_rel_diff"]:
                    f["worst_rel_diff"], f["worst_graph"] = x["rel_diff"], "%s %s eps=%s" % (g["name"], pn, e)
                big = max(abs(complex(*x["route1"])), 1e-300)
                f["max_route2_interpolation_shift_rel"] = max(f["max_route2_interpolation_shift_rel"], x["route2_interpolation_shift"] / big)
        f["seconds"] = round(f["seconds"], 1)
    res["families"] = dict(sorted(fam.items()))
    res["worst_rel_diff"] = max(f["worst_rel_diff"] for f in fam.values())
    res["graphs_compared"] = len(res["graphs"])
    res["seconds_total_cpu"] = round(sum(secs), 1)
    res["coverage"] = (
        "every one of the 54 graphs, every part (metric/longitudinal or full), at eps = -0.55, -0.65, -0.8, archived event, "
        "mu = m_t, raw measure: the complete value 2<B|G> (Born, colour, Feynman rules, bubble, host integral, phases) "
        "from independent code.  Not covered: the Laurent expansion (checked separately by a contour integral of the exact "
        "forms in verify.py), the second event, the other scale and measure (pure prefactors shared with route 1), and "
        "values at eps outside the convergence window (the exact forms are compared, not their continuation).")
    (HERE / "results.json").write_text(json.dumps(res, indent=1) + "\n")
    print("merged %d graphs; worst rel %.2e" % (len(res["graphs"]), res["worst_rel_diff"]))
    for k, f in res["families"].items():
        print(k, f)


if __name__ == "__main__":
    main()
