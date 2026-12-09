"""Class C of the 92 closed-Higgs routes whose second loop contains an open-top propagator (standard library only).

The 5678 -> 1019 -> 180 -> 92 ledger, the 18 gauge/ghost triangles, the 18 four-gluon contact bubbles, the 52 VP
graphs, the released 33/28/61 and the 778 non-factorised routes come from the public selection module of the 52-graph
release (benchmarks/gg-single-heavy-closed-higgs-vp/selection.py), and the A/B/C/D partition of the 92 from the public
Class-A module (benchmarks/gg-closed-higgs-open-top-self-energy/census_classA.py); both are byte-pinned by verify.py.
This module re-derives, from each route's edges, vertex types and momenta alone, everything Class C needs:

  * the second loop: one open-top propagator and two gluons meeting at a V_36 (ggg) or V_37 (gggg) vertex;
  * the vertex kind from the non-loop legs of that vertex and of the two ttg vertices:
      V1  ggg, both tops external (on shell), gluon leg = the tree gluon K = p3 + p4 (s-channel of the open line)
      V2  ggg, one top external, one tree top, gluon leg = an external beam gluon (on shell)
      V3  ggg, one top external, one tree top, gluon leg = a gluon of the closed top (q^2 < 0)
      V4  gggg, both tops external, legs = an external beam gluon and a gluon of the closed top
  * the closed-top externals (H plus the beams on the closed trace), the 'direct' flag (a closed-top gluon is the
    outer leg of the non-Abelian vertex) and the one-loop closed-top parent family name used by the parent anchors;
  * AutG, the closed-top fermion-loop sign, ghosts.
"""
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "gg-single-heavy-closed-higgs-vp"))
sys.path.insert(0, str(HERE.parent / "gg-closed-higgs-open-top-self-energy"))
import selection as S  # noqa: E402  (public, pinned)
import census_classA as CA  # noqa: E402  (public, pinned)

EXT = ("g1", "g2", "t", "tbar", "H")
LINE = {(1, 1, 0, 0): "s", (0, 0, 1, 1): "K", (0, 1, -1, -1): "R1", (1, 0, -1, -1): "R2", (1, 0, 0, 0): "p1",
        (0, 1, 0, 0): "p2"}


class CensusError(ValueError):
    pass


def require(ok, what):
    if not ok:
        raise CensusError(what)


def analyse(route):
    top, li, sec = CA.second_loop(route)
    require(len(sec) == 3, f"{route['name']}: three-propagator second loop")
    kinds = Counter("t" if abs(e["pdg"]) == 6 else "g" if e["pdg"] == 21 else "x" for e in sec)
    require(kinds == Counter({"t": 1, "g": 2}), f"{route['name']}: one top and two gluons")
    sid = {e["edge"] for e in sec}
    verts = sorted({e[k] for e in sec for k in ("source", "target")})
    vt = {v: route["vertices"][str(v)] for v in verts}
    gauge = [v for v in verts if vt[v] in (S.GGG, S.GGGG)]
    ttg = [v for v in verts if vt[v] == S.TTG]
    require(len(gauge) == 1 and len(ttg) == 2, f"{route['name']}: one gauge vertex and two ttg vertices")
    gv = gauge[0]
    tv = {e[k] for e in route["edges"] if e["edge"] in top for k in ("source", "target")}
    ext_v = dict(zip(EXT, route["external_vertices"]))

    def outer(v):
        legs = [("ext", n) for n, w in ext_v.items() if w == v]
        for e in S.incident(route, v):
            if e["edge"] in sid:
                continue
            if abs(e["pdg"]) == 6:
                legs.append(("tree_top", S.momentum(e)))
            elif e["pdg"] == 21:
                closed = bool({e["source"], e["target"]} & tv)
                legs.append(("closed_gluon" if closed else "tree_gluon", LINE.get(S.momentum(e), S.momentum(e))))
            else:
                raise CensusError(f"{route['name']}: unexpected leg {e['pdg']}")
        return legs
    tl = [outer(v) for v in ttg]
    for L in tl:
        require(len(L) == 1 and (L[0][0] == "tree_top" or L[0][1] in ("t", "tbar")), f"{route['name']}: ttg legs")
    on_shell = sum(L[0][0] == "ext" for L in tl)
    gl = outer(gv)
    names = sorted(x[0] + ":" + str(x[1]) for x in gl)
    if vt[gv] == S.GGGG:
        require(on_shell == 2 and len(gl) == 2 and names[0].startswith("closed_gluon:")
                and names[1] in ("ext:g1", "ext:g2"), f"{route['name']}: V4 legs {names}")
        kind = "V4"
    elif on_shell == 2:
        require(gl == [("tree_gluon", "K")] or gl == [("closed_gluon", "K")], f"{route['name']}: V1 leg {gl}")
        kind = "V1"
    elif on_shell == 1 and gl[0][0] == "ext":
        require(gl[0][1] in ("g1", "g2"), f"{route['name']}: V2 leg")
        kind = "V2"
    elif on_shell == 1 and gl[0][0] == "closed_gluon":
        require(gl[0][1] in ("R1", "R2"), f"{route['name']}: V3 leg {gl}")
        kind = "V3"
    else:
        raise CensusError(f"{route['name']}: unclassified vertex {on_shell} {gl}")
    closed_ext = CA.closed_top_externals(route)
    require("H" in closed_ext, f"{route['name']}: Higgs on the closed top")
    direct = any(x[0] == "closed_gluon" for x in gl)
    beams = [x for x in closed_ext if x != "H"]
    # closed-top parent family, named by the gluon line joining the closed top to the open line:
    # H + g1 + g2 -> K (box), H alone -> s (TriangleS), H + g1 -> R1 = p1 - pH (TriangleR1), H + g2 -> R2 (TriangleR2)
    parent = {2: "Box", 0: "TriangleS"}.get(len(beams), "TriangleR1" if beams == ["g1"] else "TriangleR2")
    aut = int(route["weight"].split("AutG(")[1].rstrip(")"))
    return {"name": route["name"], "id": route["id"], "vertex_type": kind,
            "gauge_vertex": "ggg" if vt[gv] == S.GGG else "gggg", "closed_top_externals": closed_ext,
            "direct": direct, "subclass": f"{kind}|closed_top:{'+'.join(closed_ext)}|direct:{direct}",
            "closed_parent_family": parent, "AutG": aut,
            "closed_top_fermion_loop_sign": -1 if "InternalFermionLoopSign(-1)" in route["weight"] else 1,
            "ghosts": len(route["ghosts"]), "weight": route["weight"]}


def select():
    """The 32 Class-C records, the 92 partition and the public cross-sets (directed IDs)."""
    base = CA.select()
    cen = S.census()
    byid = {r["id"]: r for r in cen["routes"]}
    cids = base["partition"]["C_nonabelian_top_vertex_triangle"]
    recs = sorted((analyse(byid[i]) for i in cids), key=lambda x: x["name"])
    return {"ledger": base["ledger"], "partition": base["partition"], "partition_counts": base["partition_counts"],
            "classC": recs, "sets": base["sets"]}


if __name__ == "__main__":
    import json
    s = select()
    print(json.dumps({"counts": s["partition_counts"],
                      "types": dict(Counter(r["vertex_type"] for r in s["classC"])),
                      "subclasses": dict(Counter(r["subclass"] for r in s["classC"]))}, indent=1))
