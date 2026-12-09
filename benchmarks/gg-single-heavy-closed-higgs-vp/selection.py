"""Independent route-level selection of the 52 closed-Higgs vacuum-polarization graphs from the pinned native census.

Standard library only. Nothing here is read from the producer campaign: the classes, the gluon/ghost pairing, the one-loop
parents, the 128 rejected closed-Higgs routes and the 130 light-flavour siblings are rebuilt from the route momenta,
vertex types and fermion/ghost traces of benchmarks/gg-factorized-top-current/fixtures/native-five.json.gz.
"""
import gzip
import hashlib
import json
import math
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
FULL = BENCH / "gg-factorized-top-current/fixtures/native-five.json.gz"
FULL_SHA256 = "274c541839a8824c9be1b670aff9268f0c1aa06d94e80eb7991f85e0deee4994"
MEMBERSHIP33 = BENCH / "gg-single-heavy-open-current/fixtures/membership.json.gz"
RESULTS28 = BENCH / "gg-single-heavy-gluon-ghost/results.json"

GGG, GGGG, GHOST_VERTEX, TTG, HTT = "V_36", "V_37", "V_35", "V_137", "V_141"
LIGHT_PDG = {1: "d", 2: "u", 3: "s", 4: "c", 5: "b"}
EXT = ("g1", "g2", "t", "tbar", "H")
CLASSES = ["bridge_R1", "bridge_R2", "K_line_in_Compton_s_ordering", "S_line_on_H_triangle", "K_line_on_H_triangle",
           "K_line_on_box"]


class SelectionError(ValueError):
    pass


def require(ok, what):
    if not ok:
        raise SelectionError(what)


@lru_cache(maxsize=1)
def census():
    raw = gzip.decompress(FULL.read_bytes())
    require(hashlib.sha256(raw).hexdigest() == FULL_SHA256, "native census bytes")
    return json.loads(raw)


def traces(route):
    return [f for f in route["fermions"] if not f["external"]]


def momentum(edge):
    """External-momentum content (p1, p2, p3, p4) of an edge, sign-normalised."""
    v = tuple(edge["coeff"][2:6])
    for c in v:
        if c:
            return v if c > 0 else tuple(-x for x in v)
    return v


def line_name(q):
    """Name the virtuality of a tree line from its momentum content (all incoming p1, p2; outgoing p3, p4, H)."""
    names = {(1, 1, 0, 0): "s", (0, 0, 1, 1): "K", (0, 1, -1, -1): "R1", (1, 0, -1, -1): "R2"}
    require(q in names, f"unexpected tree-line momentum {q}")
    return names[q]


def factorises(route):
    return not any(e["coeff"][0] and e["coeff"][1] for e in route["edges"])


def loop_index(route, edge_ids):
    idx = {i for e in route["edges"] if e["edge"] in edge_ids for i in (0, 1) if e["coeff"][i]}
    require(len(idx) == 1, "closed top carries one loop momentum")
    return idx.pop()


def incident(route, v):
    return [e for e in route["edges"] if v in (e["source"], e["target"])]


def attachments(route, v, exclude):
    """Labels of everything at vertex v except the edges in `exclude`: external legs and internal tree-line momenta."""
    out = [EXT[i] for i, w in enumerate(route["external_vertices"]) if w == v and EXT[i] not in ("t", "tbar")]
    out += ["q" + "".join(str(c) for c in momentum(e)) for e in incident(route, v) if e["edge"] not in exclude]
    return tuple(sorted(out))


def closed_cycle(route, top):
    """Attachments around the closed top in fermion-flow order, rotated to start at the Higgs vertex."""
    edges = {e["edge"]: e for e in route["edges"] if e["edge"] in top}
    succ = {e["source"]: e["target"] for e in edges.values()}
    hv = route["external_vertices"][4]
    seq, v = [], hv
    for _ in range(len(succ)):
        seq.append(attachments(route, v, top))
        v = succ[v]
    require(v == hv, "closed top is one cycle")
    return tuple(seq)


def classify(route):
    """Return (stage, detail) for every route; detail is a dict for the closed-Higgs routes."""
    tr = traces(route)
    tops = [f for f in tr if abs(f["pdg"]) == 6]
    lights = [f for f in tr if abs(f["pdg"]) in LIGHT_PDG]
    if len(tops) != 1:
        return "not_single_top", None
    if lights:
        return "light_trace", None
    if not factorises(route):
        return "nonfactorised", None
    top = set(tops[0]["edges"])
    hv = route["external_vertices"][4]
    top_vertices = {e[k] for e in route["edges"] if e["edge"] in top for k in ("source", "target")}
    if hv not in top_vertices:
        return "open_H", None
    li = loop_index(route, top)
    second = [e for e in route["edges"] if e["coeff"][1 - li] and e["edge"] not in top]
    if any(abs(e["pdg"]) == 6 for e in second):
        return "closed_H", {"stage": "second_loop_with_open_top"}
    require(all(abs(e["pdg"]) in (21, 9000005) for e in second), "second loop content")
    if len(second) == 3:
        return "closed_H", {"stage": "gauge_ghost_triangle_vertex_correction"}
    require(len(second) == 2, "second loop size")
    ends = {e[k] for e in second for k in ("source", "target")}
    kinds = sorted(route["vertices"][str(v)] for v in ends)
    if len(ends) == 1 or GGGG in kinds:
        return "closed_H", {"stage": "four_gluon_contact_bubble"}
    require(len(ends) == 2 and all(k in (GGG, GHOST_VERTEX) for k in kinds), "bubble vertices")
    loop_ids = {e["edge"] for e in second}
    legs = [e for v in ends for e in incident(route, v) if e["edge"] not in loop_ids]
    if len(legs) != 2 or any(e["coeff"][li] for e in legs):
        return "closed_H", {"stage": "two_propagator_loop_not_on_a_single_line"}
    q = momentum(legs[0])
    require(q == momentum(legs[1]), "both bubble legs carry the same momentum")
    return "closed_H", {"stage": "vp_insertion", "bubble": "gh" if route["ghosts"] else "g", "line": line_name(q),
                        "bubble_ends": sorted(ends), "bubble_legs": [e["edge"] for e in legs], "top": top}


def contracted_signature(route, det):
    """One-loop parent of a dressed route: the closed top, the open line and the tree gauge vertices with the bubble
    replaced by a plain propagator. The dressed line is returned separately."""
    top = det["top"]
    ends = set(det["bubble_ends"])
    skip = set(ends)
    cyc = closed_cycle(route, top)
    trees = []
    for k, v in sorted(route["vertices"].items()):
        v = int(k)
        if v in skip or route["vertices"][k] not in (GGG, GGGG):
            continue
        trees.append(attachments(route, v, set()))
    t_vertex = route["external_vertices"][2]
    open_line = attachments(route, t_vertex, set())
    return (cyc, tuple(sorted(trees)), open_line)


def light_signature(route):
    """The same contracted signature for a closed light-quark bubble sibling (two light edges on one line)."""
    tr = traces(route)
    top = set(next(f for f in tr if abs(f["pdg"]) == 6)["edges"])
    light = next(f for f in tr if abs(f["pdg"]) in LIGHT_PDG)
    ids = set(light["edges"])
    ends = {e[k] for e in route["edges"] if e["edge"] in ids for k in ("source", "target")}
    if len(ids) != 2 or len(ends) != 2:
        return None
    legs = [e for v in ends for e in incident(route, v) if e["edge"] not in ids]
    if len(legs) != 2 or momentum(legs[0]) != momentum(legs[1]) or not any(momentum(legs[0])):
        return None
    if route["external_vertices"][4] not in {e[k] for e in route["edges"] if e["edge"] in top for k in ("source", "target")}:
        return None
    det = {"top": top, "bubble_ends": sorted(ends)}
    return contracted_signature(route, det), line_name(momentum(legs[0])), LIGHT_PDG[abs(light["pdg"])], abs(light["pdg"])


def class_of(sig, line):
    cyc, trees, open_line = sig
    externals = sorted(x for a in cyc for x in a if x in EXT)
    if line in ("R1", "R2"):
        return "bridge_" + line
    if line == "s":
        return "S_line_on_H_triangle"
    require(line == "K", "line")
    if len(cyc) == 4:
        return "K_line_on_box"
    return "K_line_in_Compton_s_ordering" if externals != ["H"] else "K_line_on_H_triangle"


def ggg_role_order(route, det, other_ends):
    """Order in which the open-line (O) and bubble (B) legs appear in the route edge list at the tree ggg vertex."""
    ends = set(det["bubble_ends"])
    t_vertex = route["external_vertices"][2]
    for k, kind in route["vertices"].items():
        v = int(k)
        if kind != GGG or v in ends:
            continue
        roles = []
        for e in route["edges"]:
            if v not in (e["source"], e["target"]):
                continue
            w = e["target"] if e["source"] == v else e["source"]
            if w in ends:
                roles.append("B")
            elif w == t_vertex:
                roles.append("O")
        if "B" in roles:
            return "".join(roles)
    return ""


@lru_cache(maxsize=1)
def select():
    data = census()
    rows = data["routes"]
    require(len(rows) == 5678 and len({r["id"] for r in rows}) == 5678, "5678 distinct directed routes")
    stage = Counter()
    closed_h, vp, rejected = [], [], defaultdict(list)
    scaleless = set(data["singular_sectors"]["proven_scaleless_ids"])
    nonfact, open_h = [], []
    for r in rows:
        s, det = classify(r)
        stage[s] += 1
        if s == "nonfactorised":
            nonfact.append(r["id"])
        elif s == "open_H":
            open_h.append(r["id"])
        elif s == "closed_H":
            closed_h.append(r["id"])
            if det["stage"] == "vp_insertion":
                vp.append((r, det))
            else:
                rejected[det["stage"]].append({"name": r["name"], "id": r["id"], "ghosts": len(r["ghosts"]),
                                               "proven_scaleless": r["id"] in scaleless})
    single_top = stage["nonfactorised"] + stage["open_H"] + stage["closed_H"]
    graphs, parents = [], defaultdict(dict)
    for r, det in vp:
        sig = contracted_signature(r, det)
        cls = class_of(sig, det["line"])
        sign = -1 if "InternalFermionLoopSign(-1)" in r["weight"] else 1
        aut = int(r["weight"].split("AutG(")[1].rstrip(")"))
        g = {"name": r["name"], "id": r["id"], "class": cls, "bubble": det["bubble"], "line": det["line"],
             "weight": r["weight"], "weight_value": sign / aut, "proven_scaleless": r["id"] in scaleless}
        key = (sig, det["line"])
        require(det["bubble"] not in parents[key], "one gluon and one ghost route per dressed parent")
        parents[key][det["bubble"]] = (g, r, det)
        graphs.append(g)
    require(all(set(p) == {"g", "gh"} for p in parents.values()), "every dressed parent has a gluon and a ghost route")
    one_loop = defaultdict(list)
    for (sig, line) in parents:
        one_loop[sig].append(line)
    sig_name = {sig: f"parent{i:02d}" for i, sig in enumerate(sorted(one_loop, key=repr))}
    siblings = defaultdict(list)
    for r in rows:
        tr = traces(r)
        if sum(abs(f["pdg"]) == 6 for f in tr) == 1 and sum(abs(f["pdg"]) in LIGHT_PDG for f in tr) == 1 and factorises(r):
            ls = light_signature(r)
            if ls and (ls[0], ls[1]) in parents:
                siblings[(ls[0], ls[1])].append({"name": r["name"], "id": r["id"], "flavour": ls[2], "pdg": ls[3],
                                                 "weight": r["weight"]})
    pairs = []
    for key, p in sorted(parents.items(), key=lambda kv: kv[1]["g"][0]["name"]):
        (gg, rg, dg), (gh, rh, dh) = p["g"], p["gh"]
        role_g, role_h = ggg_role_order(rg, dg, None), ggg_role_order(rh, dh, None)
        parity = -1 if (role_g and role_h and role_g != role_h) else 1
        sib = sorted(siblings[key], key=lambda x: x["pdg"])
        require(len(sib) == 5 and [x["pdg"] for x in sib] == [1, 2, 3, 4, 5], "five light-flavour siblings per parent")
        for g in (gg, gh):
            g["one_loop_parent"] = sig_name[key[0]]
            g["partner"] = gh["name"] if g is gg else gg["name"]
        pairs.append({"gluon": gg["name"], "ghost": gh["name"], "class": gg["class"], "line": key[1],
                      "one_loop_parent": sig_name[key[0]], "tree_ggg_role_order_gluon_ghost": [role_g, role_h],
                      "tree_ggg_parity": parity, "light_siblings": sib})
    counts = Counter(g["class"] + "|" + g["bubble"] for g in graphs)
    out = {
        "ledger": {"all": len(rows), "single_top_no_light_trace": single_top, "nonfactorised": stage["nonfactorised"],
                   "factorised_H_on_open_line": stage["open_H"], "factorised_H_on_closed_top": stage["closed_H"],
                   **{k: len(v) for k, v in rejected.items()}, "vp_insertion": len(graphs)},
        "class_counts": dict(sorted(counts.items())),
        "graphs": sorted(graphs, key=lambda g: (CLASSES.index(g["class"]), g["bubble"], g["name"])),
        "pairs": pairs,
        "one_loop_parents": {sig_name[s]: sorted(l) for s, l in one_loop.items()},
        "rejected": {k: sorted(v, key=lambda x: x["name"]) for k, v in rejected.items()},
        "ids": {"closed_H_180": sorted(closed_h), "nonfactorised_778": sorted(nonfact), "open_H_61": sorted(open_h)},
        "light_trace_one_top_routes": stage["light_trace"],
    }
    return out


def released_sets():
    """Directed IDs of the released 33 (membership fixture) and 28 (gluon/ghost release)."""
    m = json.loads(gzip.decompress(MEMBERSHIP33.read_bytes()))
    r28 = json.loads(RESULTS28.read_text())
    ids28 = [g["id"] for g in r28["inventory"]["graphs"]]
    return {"released_33": sorted(m["members"]), "released_28": sorted(ids28),
            "released_61": sorted(set(m["members"]) | set(ids28)),
            "membership_closed_H_outside": sorted(i for k, v in m["outside_by_directed_id"].items()
                                                  if k.startswith("closed_H") for i in v),
            "membership_nonfactorised": sorted(m["outside_by_directed_id"]["nonfactorised|ghost0"])}


def ledger_checks(sel):
    """The stepwise ledger and the cross-matches against the released 33/28/61 and the 180/778 split."""
    L = sel["ledger"]
    want = {"all": 5678, "single_top_no_light_trace": 1019, "nonfactorised": 778, "factorised_H_on_open_line": 61,
            "factorised_H_on_closed_top": 180, "second_loop_with_open_top": 92,
            "gauge_ghost_triangle_vertex_correction": 18, "four_gluon_contact_bubble": 18, "vp_insertion": 52}
    require({k: L.get(k, 0) for k in want} == want and "two_propagator_loop_not_on_a_single_line" not in L, "ledger")
    require(sel["class_counts"] == {f"{c}|{b}": n for c, n in zip(CLASSES, (6, 6, 4, 2, 2, 6)) for b in ("g", "gh")},
            "class counts")
    require(len(sel["pairs"]) == 26 and len(sel["one_loop_parents"]) == 20, "26 dressed and 20 one-loop parents")
    require(sum(len(v) == 2 for v in sel["one_loop_parents"].values()) == 6, "six one-loop parents dressed on two lines")
    rel = released_sets()
    vp = {g["id"] for g in sel["graphs"]}
    rej = {x["id"] for v in sel["rejected"].values() for x in v}
    c180, n778, o61 = (set(sel["ids"][k]) for k in ("closed_H_180", "nonfactorised_778", "open_H_61"))
    sib = {s["id"] for p in sel["pairs"] for s in p["light_siblings"]}
    require(len(sib) == 130, "130 distinct light siblings")
    require(vp | rej == c180 and not vp & rej and len(rej) == 128, "52 + 128 = 180")
    require(set(rel["released_61"]) == o61 and len(o61) == 61, "the released 61 equal the factorised open-H routes")
    require(set(rel["membership_closed_H_outside"]) == c180, "the 180 equal the 33-release closed-H outside list")
    require(set(rel["membership_nonfactorised"]) == n778, "the 778 equal the 33-release nonfactorised list")
    inter = {name: {"vp52": len(vp & s), "light_siblings130": len(sib & s), "rejected128": len(rej & s)}
             for name, s in (("released_33", set(rel["released_33"])), ("released_28", set(rel["released_28"])),
                             ("released_61", set(rel["released_61"])), ("closed_H_180", c180),
                             ("nonfactorised_778", n778))}
    for name in ("released_33", "released_28", "released_61", "nonfactorised_778"):
        require(inter[name] == {"vp52": 0, "light_siblings130": 0, "rejected128": 0}, f"disjoint from {name}")
    require(inter["closed_H_180"] == {"vp52": 52, "light_siblings130": 0, "rejected128": 128}, "inside the 180")
    scaleless = [x["name"] for x in sel["rejected"]["four_gluon_contact_bubble"] if x["proven_scaleless"]]
    require(len(scaleless) == 8 and not any(x["proven_scaleless"] for k, v in sel["rejected"].items()
                                            if k != "four_gluon_contact_bubble" for x in v), "8 scaleless contact bubbles")
    require(not any(g["proven_scaleless"] for g in sel["graphs"]), "no VP graph is scaleless")
    for g in sel["graphs"]:
        want_w = -0.5 if g["bubble"] == "g" else 1.0
        require(g["weight_value"] == want_w, f"route weight of {g['name']}")
    return {"intersections": inter, "scaleless_contact_bubbles": scaleless}


if __name__ == "__main__":
    s = select()
    print(json.dumps({"ledger": s["ledger"], "class_counts": s["class_counts"], **ledger_checks(s)}, indent=1))
