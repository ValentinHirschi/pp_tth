"""Class A of the 92 closed-Higgs routes whose second loop contains an open-top propagator (standard library only).

The 5678 -> 1019 -> 180 -> 92 ledger, the released 33/28/61 sets and the 778 come from the public selection module of
the 52-graph release (benchmarks/gg-single-heavy-closed-higgs-vp/selection.py at 2268296, bytes pinned by verify.py),
which reads the pinned native census.  This module classifies the 92 by the content of their second loop and derives
everything the Class-A assembly needs: dressed open-top momentum, closed-top beam, ordering, orientation partner and
the route colour factors.
"""
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "gg-single-heavy-closed-higgs-vp"))
import selection as S  # noqa: E402  (public, pinned)
import colour_exact as CE  # noqa: E402

EXT = ("g1", "g2", "t", "tbar", "H")
NAMES = ("p1", "p2", "p3", "p4")


def _norm(t):
    t = tuple(t)
    for x in t:
        if x:
            return t if x > 0 else tuple(-y for y in t)
    return t


def second_loop(route):
    top = set(S.traces(route)[0]["edges"])
    li = S.loop_index(route, top)
    return top, li, [e for e in route["edges"] if e["coeff"][1 - li] and e["edge"] not in top]


def classify92(route):
    """Partition label of one of the 92 routes and, for Class A, its derived detail."""
    top, li, sec = second_loop(route)
    ids = {e["edge"] for e in sec}
    ends = {e[k] for e in sec for k in ("source", "target")}
    nt = sum(abs(e["pdg"]) == 6 for e in sec)
    ng = len(sec) - nt
    ext_v = dict(zip(EXT, route["external_vertices"]))
    if len(sec) == 2 and nt == 1 and ng == 1 and all(route["vertices"][str(v)] == S.TTG for v in ends):
        legs = [e for v in ends for e in S.incident(route, v) if e["edge"] not in ids]
        on_ext = any(v in ends for v in ext_v.values())
        if len(legs) == 2 and all(abs(e["pdg"]) == 6 for e in legs) and not on_ext \
                and _norm(legs[0]["coeff"][2:]) == _norm(legs[1]["coeff"][2:]):
            q = _norm(legs[0]["coeff"][2:])
            return "A_open_top_self_energy_internal", {"dressed_momentum_p1p2p3p4": list(q), "self_energy_vertices": sorted(ends),
                                                       "attached_top_edges": sorted(e["edge"] for e in legs)}
        return "Z_other_bubble", None
    if len(sec) == 3:
        return ("B_abelian_top_vertex_triangle" if nt == 2 else "C_nonabelian_top_vertex_triangle"), None
    if len(sec) == 4:
        return f"D_box_{nt}t{ng}g", None
    return f"Z_{len(sec)}prop", None


def closed_top_externals(route):
    top = set(S.traces(route)[0]["edges"])
    tv = {e[k] for e in route["edges"] if e["edge"] in top for k in ("source", "target")}
    return sorted(n for n, v in zip(EXT, route["external_vertices"]) if v in tv)


def select():
    """Return the 92 partition, the Class-A records and the public cross-sets (directed IDs)."""
    sel = S.select()
    S.ledger_checks(sel)
    cen = S.census()
    byid = {r["id"]: r for r in cen["routes"]}
    rej92 = [x["id"] for x in sel["rejected"]["second_loop_with_open_top"]]
    part = {}
    A = []
    for i in rej92:
        r = byid[i]
        cls, det = classify92(r)
        part.setdefault(cls, []).append(r["id"])
        if cls.startswith("A_"):
            ce = closed_top_externals(r)
            beam = [x for x in ce if x != "H"]
            q = det["dressed_momentum_p1p2p3p4"]
            # dressed open-top line: p3 - p_j (beam at the top end) or p_j - p4 (beam at the antitop end)
            at = "t" if q[2] else "tbar"
            A.append({"name": r["name"], "id": r["id"], "weight": r["weight"], "closed_top_externals": ce,
                      "closed_beam": beam[0] if len(beam) == 1 else None, "open_beam": ("g2" if beam == ["g1"] else "g1"),
                      "beam_at": at, "dressed_momentum_p1p2p3p4": q, "colour_factors": CE.route_factors(r), "route": r})
    rel = S.released_sets()
    sets = {"vp52": sorted(g["id"] for g in sel["graphs"]),
            "gauge_ghost_triangles_18": sorted(x["id"] for x in sel["rejected"]["gauge_ghost_triangle_vertex_correction"]),
            "four_gluon_contacts_18": sorted(x["id"] for x in sel["rejected"]["four_gluon_contact_bubble"]),
            "released_33": rel["released_33"], "released_28": rel["released_28"], "released_61": rel["released_61"],
            "nonfactorised_778": sorted(sel["ids"]["nonfactorised_778"]), "closed_H_180": sorted(sel["ids"]["closed_H_180"]),
            "open_H_61_census": sorted(sel["ids"]["open_H_61"]), "second_loop_open_top_92": sorted(rej92)}
    return {"ledger": sel["ledger"], "partition": {k: sorted(v) for k, v in part.items()},
            "partition_counts": dict(sorted(Counter({k: len(v) for k, v in part.items()}).items())), "classA": A, "sets": sets}


if __name__ == "__main__":
    import json
    s = select()
    print(json.dumps({"counts": s["partition_counts"], "A": [(a["name"], a["closed_beam"], a["beam_at"], a["dressed_momentum_p1p2p3p4"]) for a in s["classA"]]}))
