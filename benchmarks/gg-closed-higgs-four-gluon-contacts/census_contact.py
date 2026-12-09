"""The 18 closed-Higgs four-gluon contact routes, derived from the pinned public census (standard library only).

The 5678 -> 1019 -> 180 ledger and the 18 `four_gluon_contact_bubble` routes come from the public selection module of
the 52-graph release (benchmarks/gg-single-heavy-closed-higgs-vp/selection.py, bytes pinned by verify.py), which reads
the pinned native census.  This module derives from each route's edges, vertices and momenta alone:
  * the two-propagator gluon loop between a V_37 (gggg) and a V_36 (ggg) vertex and its momentum Q (k cancels);
  * the bubble leg (the outer leg of the ggg vertex) and the two gggg legs, named g1, g2 or by tree line s, K, R1, R2;
  * the position of the contracted tree ggg vertex (TS: no beam on the closed top; TR2: g2 on the closed top;
    TR1: g1 on the closed top) and the heavy-flow orientation (the attachment after H in fermion-flow order);
  * the momentum-scaleless flag (Q is an on-shell beam momentum), compared with the census' own proven_scaleless set;
  * AutG, fermion-loop sign, ghosts, powers.
"""
import gzip
import json
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "gg-single-heavy-closed-higgs-vp"))
import selection as S  # noqa: E402  (public, pinned)

EXT = ("g1", "g2", "t", "tbar", "H")
PARENT_LEGS = {"TS": {"g1", "g2", "s"}, "TR2": {"g1", "K", "R2"}, "TR1": {"g2", "K", "R1"}}
Q_NAME = {(1, 0, 0, 0): "p1", (0, 1, 0, 0): "p2", (1, 1, 0, 0): "s", (0, 0, 1, 1): "K",
          (1, 0, -1, -1): "R2", (0, 1, -1, -1): "R1"}


class CensusError(ValueError):
    pass


def require(ok, what):
    if not ok:
        raise CensusError(what)


def _norm(t):
    t = tuple(t)
    for x in t:
        if x:
            return t if x > 0 else tuple(-y for y in t)
    return t


def leg_names(route, v, exclude):
    out = [EXT[i] for i, w in enumerate(route["external_vertices"]) if w == v and EXT[i] in ("g1", "g2", "H")]
    out += [S.line_name(S.momentum(e)) for e in S.incident(route, v) if e["edge"] not in exclude]
    return sorted(out)


def analyse(route):
    tr = S.traces(route)
    require(len(tr) == 1 and abs(tr[0]["pdg"]) == 6, f"{route['name']}: one closed top, no light trace")
    top = set(tr[0]["edges"])
    li = S.loop_index(route, top)
    bubble = [e for e in route["edges"] if e["coeff"][1 - li] and e["edge"] not in top]
    require(len(bubble) == 2 and all(e["pdg"] == 21 for e in bubble), f"{route['name']}: two-gluon second loop")
    ends = sorted({e[k] for e in bubble for k in ("source", "target")})
    kinds = {v: route["vertices"][str(v)] for v in ends}
    require(len(ends) == 2 and sorted(kinds.values()) == [S.GGG, S.GGGG], f"{route['name']}: ggg + gggg ends")
    v4 = next(v for v in ends if kinds[v] == S.GGGG)
    v3 = next(v for v in ends if kinds[v] == S.GGG)
    Q, kco = [0, 0, 0, 0], 0
    for e in bubble:
        sg = 1 if e["source"] == v3 else -1
        kco += sg * e["coeff"][1 - li]
        for i in range(4):
            Q[i] += sg * e["coeff"][2 + i]
    require(kco == 0, f"{route['name']}: bubble momentum independent of the loop momentum")
    ids = {e["edge"] for e in bubble}
    legs4, legs3 = leg_names(route, v4, ids), leg_names(route, v3, ids)
    require(len(legs4) == 2 and len(legs3) == 1, f"{route['name']}: leg counts")
    qn = Q_NAME.get(_norm(Q))
    require(qn is not None, f"{route['name']}: bubble momentum {Q}")
    bleg = legs3[0]
    require({"p1": "g1", "p2": "g2"}.get(qn, qn) == bleg, f"{route['name']}: Q is the momentum of the ggg outer leg")
    cyc = S.closed_cycle(route, top)
    on_top = {x for att in cyc for x in att}
    beams = sorted(on_top & {"g1", "g2"})
    pos = {(): "TS", ("g2",): "TR2", ("g1",): "TR1"}.get(tuple(beams))
    require(pos is not None, f"{route['name']}: closed-top beams {beams}")
    require(set(legs4) | {bleg} == PARENT_LEGS[pos], f"{route['name']}: contracted tree vertex legs")
    first = cyc[1]
    require(len(first) == 1, f"{route['name']}: one attachment per closed-top vertex")
    if pos == "TS":
        orientation = "o1" if first[0] == "q1100" else "o2"   # s line right after H
    else:
        orientation = "o1" if first[0] in ("g1", "g2") else "o2"
    aut = int(route["weight"].split("AutG(")[1].split(")")[0])
    return {"name": route["name"], "id": route["id"], "position": pos, "bubble_on": bleg,
            "bubble_leg_role": {"g1": "beam", "g2": "beam", "s": "s", "K": "K", "R1": "q", "R2": "q"}[bleg],
            "Q": qn, "gggg_legs": legs4, "closed_cycle_from_H": [list(x) for x in cyc], "orientation": orientation,
            "scaleless_by_momentum": qn in ("p1", "p2"),
            "opposite_beam_reference_zero": pos == "TS" and bleg == "s",
            "AutG": aut, "fermion_loop_sign": -1 if "InternalFermionLoopSign(-1)" in route["weight"] else 1,
            "ghosts": len(route["ghosts"]), "powers": route["powers"],
            "gggg_vertices": sum(1 for k in route["vertices"].values() if k == S.GGGG)}


def select():
    sel = S.select()
    S.ledger_checks(sel)
    cen = S.census()
    byid = {r["id"]: r for r in cen["routes"]}
    rej = sel["rejected"]["four_gluon_contact_bubble"]
    rows = []
    for x in rej:
        a = analyse(byid[x["id"]])
        a["census_proven_scaleless"] = x["proven_scaleless"]
        rows.append(a)
    rows.sort(key=lambda r: r["name"])
    rel = S.released_sets()
    m = json.loads(gzip.decompress(S.MEMBERSHIP33.read_bytes()))
    # the open-top 92 split (public Class-A package logic is not needed: the 92 are a census stage)
    sets = {"vp52": sorted(g["id"] for g in sel["graphs"]),
            "gauge_ghost_triangles_18": sorted(x["id"] for x in sel["rejected"]["gauge_ghost_triangle_vertex_correction"]),
            "second_loop_open_top_92": sorted(x["id"] for x in sel["rejected"]["second_loop_with_open_top"]),
            "released_33": rel["released_33"], "released_28": rel["released_28"], "released_61": rel["released_61"],
            "nonfactorised_778": sorted(sel["ids"]["nonfactorised_778"]), "open_H_61_census": sorted(sel["ids"]["open_H_61"]),
            "light_siblings_130": sorted({s["id"] for p in sel["pairs"] for s in p["light_siblings"]}),
            "closed_H_180": sorted(sel["ids"]["closed_H_180"])}
    membership_class = {k: sorted(v) for k, v in m["outside_by_directed_id"].items()}
    return {"ledger": sel["ledger"], "routes": rows, "sets": sets, "membership_outside": membership_class,
            "partition_counts": dict(Counter((r["position"], r["bubble_on"]) for r in rows))}


if __name__ == "__main__":
    s = select()
    print(json.dumps([(r["name"], r["position"], r["bubble_on"], r["orientation"], r["Q"], r["gggg_legs"],
                       r["scaleless_by_momentum"], r["census_proven_scaleless"]) for r in s["routes"]]))
