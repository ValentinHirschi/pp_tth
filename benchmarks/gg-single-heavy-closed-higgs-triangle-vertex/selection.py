"""Route-level re-selection and classification of the 18 closed-Higgs gauge/ghost triangle-vertex graphs.

Standard library only; nothing is read from the producer. The census walk is the released 52-graph selector
(../gg-single-heavy-closed-higgs-vp/selection.py, pinned in provenance.json), which already isolates the 18 routes
whose second loop has three gluon/ghost propagators. This module classifies them from route data alone:

  class        which external gluons sit on the one-loop three-point vertex:
               A_s_vertex  g1 and g2 (the third leg is the s-channel line to the closed top; parent TriangleS)
               B_g1_vertex g1 only (g2 and H on the closed top; parent TriangleR2)
               C_g2_vertex g2 only (g1 and H on the closed top; parent TriangleR1)
  loop         g (gluon triangle, three V_36 vertices) or gh (FP-ghost triangle, three V_35 vertices)
  top_cycle    attachments around the closed top in fermion-flow order from the Higgs vertex (two orientations)
  ghost_cycle  vertex legs in ghost-flow order (two orientations per ghost class)
  weight       closed-top sign / AutG from the census weight string
"""
import importlib.util
import sys
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
VP52 = HERE.parent / "gg-single-heavy-closed-higgs-vp"
_spec = importlib.util.spec_from_file_location("vp52_selection", VP52 / "selection.py")
S = importlib.util.module_from_spec(_spec)  # the released 52-graph census selector, under its own module name
sys.modules["vp52_selection"] = S
_spec.loader.exec_module(S)
CLASSES = ["A_s_vertex", "B_g1_vertex", "C_g2_vertex"]
PARENT = {"A_s_vertex": "TriangleS", "B_g1_vertex": "TriangleR2", "C_g2_vertex": "TriangleR1"}
STAGE = "gauge_ghost_triangle_vertex_correction"


def require(ok, what):
    if not ok:
        raise S.SelectionError(what)


def vertex_legs(route, loop_ids, v):
    """Non-loop leg at a triangle vertex: an external gluon label or the virtuality name of the tree line."""
    ext = [S.EXT[i] for i, w in enumerate(route["external_vertices"]) if w == v]
    tree = [e for e in S.incident(route, v) if e["edge"] not in loop_ids]
    require(len(ext) + len(tree) == 1, "one non-loop leg per triangle vertex")
    if ext:
        return ext[0]
    q = S.momentum(tree[0])
    names = {(1, 1, 0, 0): "s", (0, 0, 1, 1): "K", (0, 1, -1, -1): "R1", (1, 0, -1, -1): "R2",
             (1, 0, 0, 0): "p1", (0, 1, 0, 0): "p2"}
    return names.get(q, "q" + "".join(str(c) for c in q))


def classify(route):
    tops = [f for f in S.traces(route) if abs(f["pdg"]) == 6]
    top = set(tops[0]["edges"])
    li = S.loop_index(route, top)
    second = [e for e in route["edges"] if e["coeff"][1 - li] and e["edge"] not in top]
    require(len(second) == 3 and all(abs(e["pdg"]) in (21, 9000005) for e in second), "three-propagator g/ghost loop")
    loop_ids = {e["edge"] for e in second}
    verts = sorted({e[k] for e in second for k in ("source", "target")})
    require(len(verts) == 3, "triangle")
    kinds = sorted(route["vertices"][str(v)] for v in verts)
    ghost = bool(route["ghosts"])
    require(kinds == ([S.GHOST_VERTEX] * 3 if ghost else [S.GGG] * 3), "vertex types")
    legs = {v: vertex_legs(route, loop_ids, v) for v in verts}
    ext = sorted(x for x in legs.values() if x in ("g1", "g2"))
    cls = {("g1", "g2"): "A_s_vertex", ("g1",): "B_g1_vertex", ("g2",): "C_g2_vertex"}[tuple(ext)]
    ghost_cycle = None
    if ghost:
        succ = {e["source"]: e["target"] for e in second}
        start = min(verts, key=lambda v: (legs[v] not in ("g1", "g2"), legs[v]))
        seq, v = [], start
        for _ in range(3):
            seq.append(legs[v])
            v = succ[v]
        require(v == start, "ghost line is a cycle")
        ghost_cycle = tuple(seq)
    sign = -1 if "InternalFermionLoopSign(-1)" in route["weight"] else 1
    aut = int(route["weight"].split("AutG(")[1].rstrip(")"))
    return {"name": route["name"], "id": route["id"], "class": cls, "loop": "gh" if ghost else "g",
            "vertex_legs": sorted(legs.values()), "top_cycle": S.closed_cycle(route, top), "ghost_cycle": ghost_cycle,
            "weight": route["weight"], "weight_value": sign / aut, "powers": route["powers"], "rank": route["rank"]}


def select():
    """The 18, their classes and orientation partners, and the closed-Higgs partition they belong to."""
    full = S.select()
    rows = {r["id"]: r for r in S.census()["routes"]}
    tri = full["rejected"][STAGE]
    graphs = [classify(rows[x["id"]]) for x in tri]
    for g, x in zip(graphs, tri):
        g["proven_scaleless"] = x["proven_scaleless"]
    counts = Counter(f"{g['class']}|{g['loop']}" for g in graphs)
    require(counts == {f"{c}|{l}": n for c in CLASSES for l, n in (("g", 2), ("gh", 4))}, f"class counts {counts}")
    # orientation structure: per class and loop, the closed top runs both ways; ghosts also both ways
    groups = defaultdict(list)
    for g in graphs:
        groups[(g["class"], g["loop"], g["ghost_cycle"])].append(g["name"])
    require(all(len(v) == 2 for v in groups.values()) and len(groups) == 9, "two closed-top orientations per group")
    for (c, l, gc), names in groups.items():
        cyc = {next(x for x in graphs if x["name"] == n)["top_cycle"] for n in names}
        require(len(cyc) == 2, "the two partners differ in closed-top orientation")
    for c in CLASSES:
        gc = {k[2] for k in groups if k[0] == c and k[1] == "gh"}
        require(len(gc) == 2, "two ghost-flow orientations per class")
    require(all(g["weight_value"] == (-1 if g["loop"] == "g" else 1) for g in graphs), "route weights -1 / +1")
    require(all(g["powers"] == [1] * 6 and g["rank"] == 6 for g in graphs), "powers and rank")
    require(not any(g["proven_scaleless"] for g in graphs), "no scaleless triangle route")
    stages = full["ledger"]
    partition = {"closed_H_180": stages["factorised_H_on_closed_top"], "vp_insertion_52": stages["vp_insertion"],
                 "triangle_vertex_18": stages[STAGE], "four_gluon_contact_18": stages["four_gluon_contact_bubble"],
                 "second_loop_with_open_top_92": stages["second_loop_with_open_top"]}
    require(partition == {"closed_H_180": 180, "vp_insertion_52": 52, "triangle_vertex_18": 18,
                          "four_gluon_contact_18": 18, "second_loop_with_open_top_92": 92}, f"partition {partition}")
    ids = {"triangle_18": {g["id"] for g in graphs},
           "vp_52": {g["id"] for g in full["graphs"]},
           "contact_18": {x["id"] for x in full["rejected"]["four_gluon_contact_bubble"]},
           "open_top_92": {x["id"] for x in full["rejected"]["second_loop_with_open_top"]},
           "closed_H_180": set(full["ids"]["closed_H_180"]),
           "nonfactorised_778": set(full["ids"]["nonfactorised_778"]),
           "open_H_61": set(full["ids"]["open_H_61"])}
    rel = S.released_sets()
    ids["released_61"] = set(rel["released_61"])
    overlaps = {k: len(ids["triangle_18"] & v) for k, v in ids.items() if k != "triangle_18"}
    require(overlaps == {"vp_52": 0, "contact_18": 0, "open_top_92": 0, "closed_H_180": 18, "nonfactorised_778": 0,
                         "open_H_61": 0, "released_61": 0}, f"overlaps {overlaps}")
    require(ids["triangle_18"] | ids["vp_52"] | ids["contact_18"] | ids["open_top_92"] == ids["closed_H_180"],
            "18 + 52 + 18 + 92 = the 180 closed-Higgs routes")
    order = {c: i for i, c in enumerate(CLASSES)}
    graphs.sort(key=lambda g: (order[g["class"]], g["loop"], g["ghost_cycle"] or (), g["name"]))
    return {"ledger": {"all_routes": stages["all"], "closed_H": 180, **partition},
            "overlaps_by_directed_id": overlaps, "graphs": graphs,
            "orientation_groups": {f"{c}|{l}|{'-'.join(gc) if gc else 'gluon'}": sorted(n)
                                   for (c, l, gc), n in sorted(groups.items(), key=lambda kv: (order[kv[0][0]], kv[0][1],
                                                                                              kv[0][2] or ()))}}


if __name__ == "__main__":
    import json
    print(json.dumps(select(), indent=1, default=list))
