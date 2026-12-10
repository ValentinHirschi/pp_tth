"""Route 2 against route 1 at fixed eps in the convergence window, per graph and part (numpy for route 2).

    python3 -B compare.py [names...]        -> route2/results.json

Route-1 side: the exact forms of forms.json evaluated at the same real eps (complex Lanczos Gamma, no expansion),
with route-1 Born overlaps.  Route-2 side: r2graph.graph_value (shares no code with route 1).
Also: a Cauchy-contour check of the route-1 Laurent coefficients against the route-1 exact forms (radius 0.25)."""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import cmath
import json
import math
import sys
import time
from fractions import Fraction as Fr
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(1, str(HERE))
import common                       # noqa: E402  (package paths and fixtures only)
# r2kin and r2graph (numpy) are imported in main(), so that verify.py can use route1_at and is_zero with the standard
# library only (release change; route 2 itself is unchanged)

EPS = (-0.55, -0.65, -0.8)


def route1_at(gid, F, ev, eps, mu2, part):
    """route-1 2<B|G> at real eps from the exact forms"""
    import analyse as A1
    import kinematics as K1
    import observable as O1
    g = F[gid]
    q = K1.vadd((1, ev["p1"]), (1, ev["p2"]))
    s = K1.dot(q, q).real
    if g["channel"] == "gg":
        mc = O1.GGOverlap(ev, g["born_side"])
    else:
        ov = K1.qq_born_overlaps(ev)[g["born_side"]]
        mc = lambda m: ov if m == () else 0
    pre = complex((1j ** (g["phase"] % 4)) * Fr(g["sign"]) / Fr(g["aut"])) * 2 / (16 * math.pi ** 2) ** 2
    tot = 0j
    for ck, rows in g["parts"][part].items():
        kap = g["colour"][ck]["kappa"]
        for m, f in rows:
            c = mc(m)
            if c != 0:
                tot += kap * c * f(eps)
    return pre * tot * (mu2 / s) ** (2 * eps) * cmath.exp(2j * math.pi * eps)


ZERO = 1e-20          # GeV^-2: both routes below this -> recorded as a zero (non-zero graphs are 1e-9 .. 1e-5)
ZERO_REL = 1e-11      # or: both below this fraction of the largest part of the same graph at the same eps


def is_zero(x1, x2, graph_scale):
    return max(abs(x1), abs(x2)) < max(ZERO, ZERO_REL * graph_scale)


def main():
    import r2kin
    import r2graph
    import analyse as A1
    import kinematics as K1
    t0 = time.time()
    Fraw, F = A1.load_forms(common.HERE / "forms.json")
    routes = common.load_routes()
    meta = common.load_graphs()
    args = sys.argv[1:]
    shard = None
    if args and args[0] == "--shard":
        i, N = map(int, args[1].split("/"))
        shard = (i, N)
        args = args[2:]
    sel = args
    wp1 = [g for g in meta if g["role"] == "WP1"]
    wp1.sort(key=lambda g: (g["channel"], g["host_family_fixed"], g["name"]))
    if shard:
        wp1 = wp1[shard[0]::shard[1]]
    ids = {g["id"] for g in wp1}
    res = {"schema": "massless-host-bubble-route2/1", "eps": EPS, "event": "archived", "mu2": "m_t^2", "measure": "raw",
           "graphs": {}}
    ev2 = r2kin.load_event(common.EVENTS["archived"])
    ev1 = K1.load_event(common.EVENTS["archived"])
    mu2 = ev1["mt"] ** 2
    for gm in meta:
        if gm["id"] not in ids or (sel and gm["name"] not in sel):
            continue
        tg = time.time()
        G = r2graph.Graph(routes[gm["id"]], gm["channel"], ev2)
        nlist = [4, 5, 6, 7, 8, 9, 10] if gm["channel"] == "gg" else [4, 6, 8, 10, 12]
        rec = {"name": gm["name"], "channel": gm["channel"], "host_family_fixed": gm["host_family_fixed"], "bubble": gm["bubble"],
               "n_values": nlist, "eps": {}}
        worst = 0.0
        for eps in EPS:
            v2, dg = r2graph.graph_value(G, eps, mu2, nlist)
            row = {}
            v1 = {pn: route1_at(gm["id"], F, ev1, eps, mu2, pn) for pn in v2}
            gscale = max(abs(x) for x in v1.values())
            for pn, x2 in v2.items():
                x1 = v1[pn]
                big = max(abs(x1), abs(x2))
                zero = is_zero(x1, x2, gscale)
                rel = None if zero else abs(x1 - x2) / big
                x2 = complex(x2)
                row[pn] = dict(route1=[float(x1.real), float(x1.imag)], route2=[float(x2.real), float(x2.imag)], abs_diff=float(abs(x1 - x2)),
                               rel_diff=None if rel is None else float(rel), both_zero=bool(zero),
                               route2_interpolation_shift=float(dg["n_interp_shift"].get(pn, 0.0)))
                if not zero:
                    worst = max(worst, rel)
            rec["eps"][str(eps)] = row
        rec["worst_rel_diff"] = float(worst)
        rec["seconds"] = round(time.time() - tg, 2)
        res["graphs"][gm["id"]] = rec
        print("%-6s %-5s %-24s %-12s worst rel %.2e  (%.1f s)" % (gm["name"], gm["channel"], gm["bubble"], gm["host_family_fixed"],
                                                               worst, time.time() - tg), flush=True)
    res["seconds"] = round(time.time() - t0, 1)
    if shard and not sel:
        (HERE / "out").mkdir(exist_ok=True)
        (HERE / "out" / ("shard-%d-of-%d.json" % shard)).write_text(json.dumps(res, indent=1) + "\n")
    elif not sel:
        (HERE / "results.json").write_text(json.dumps(res, indent=1) + "\n")


if __name__ == "__main__":
    main()
