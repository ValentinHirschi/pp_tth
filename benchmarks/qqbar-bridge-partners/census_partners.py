"""Independent block census of the native q qbar -> t tbar H two-loop inventories (n_l^1 one-flavour
87 routes, five-flavour 435 routes).  Standard library only; does not import the prior census.py.

Each route is cut at every loop-independent gluon edge.  When every remaining connected component
carries at most one loop momentum, the graph is one-particle reducible ("factorised") and its
s-channel spine is the ordered sequence of blocks from the incoming q qbar vertex to the top line.
Blocks are labelled from their content:
  Vq0     bare incoming q qbar g vertex          Vq1-A   incoming vertex, one-loop Abelian (gluon exchange)
  Vq1-NA  incoming vertex, one-loop with g g g   Bq      closed light-quark bubble
  Bg      closed gluon bubble (two g g g)        Bgh     closed ghost bubble
  Bt      closed top bubble                      T0:H@t / T0:H@tb   tree top line, Higgs next to t / tbar
  T1      one-loop open top current
  python -B census_partners.py ONE.json FIVE.json OUT.json
"""
import collections
import gzip
import hashlib
import json
import sys

LIGHT = {1, 2, 3, 4, 5}
GHOST = 9000005
KIND = {"V_141": "ttH", "V_137": "ttg", "V_74": "qqg", "V_36": "ggg", "V_37": "gggg", "V_35": "ghost"}



def _raw(path):
    """Bytes of an inventory; .gz fixtures are hashed after decompression (= the producer's plain files)."""
    return gzip.open(path, "rb").read() if str(path).endswith(".gz") else open(path, "rb").read()

def kind(name, legs):
    if name in KIND:
        return KIND[name]
    if sorted(legs)[:2] in ([1, 1], [2, 2], [3, 3], [4, 4], [5, 5]) and 21 in legs:
        return "qqg"
    raise ValueError(name)


def analyse(r):
    E = {e["edge"]: e for e in r["edges"]}
    q, qb, t, tb, H = r["external_vertices"]
    legs = collections.defaultdict(list)
    for e in r["edges"]:
        legs[e["source"]].append(abs(e["pdg"]))
        legs[e["target"]].append(abs(e["pdg"]))
    vk = {int(v): kind(n, legs[int(v)]) for v, n in r["vertices"].items()}
    loopdep = lambda e: bool(e["coeff"][0] or e["coeff"][1])
    tree_g = [e for e in r["edges"] if e["pdg"] == 21 and not loopdep(e)]
    parent = {}

    def find(v):
        while parent.setdefault(v, v) != v:
            v = parent[v]
        return v

    for e in r["edges"]:
        if e in tree_g:
            continue
        a, b = find(e["source"]), find(e["target"])
        if a != b:
            parent[a] = b
    comps = collections.defaultdict(set)
    for v in vk:
        comps[find(v)].add(v)
    blocks = {}
    for root, vs in comps.items():
        ed = [e for e in r["edges"] if e not in tree_g and e["source"] in vs and e["target"] in vs]
        lv = {i for e in ed for i in (0, 1) if e["coeff"][i]}
        blocks[root] = {"verts": vs, "edges": ed, "loops": lv}
    out = {"name": r["name"], "id": r["id"], "weight": r["weight"],
           "closed": sorted([abs(f["pdg"]) for f in r["fermions"] if not f["external"]] + [GHOST] * len(r.get("ghosts", [])))}
    if any(len(b["loops"]) > 1 for b in blocks.values()):
        out["class"] = "coupled"
        return out
    loops_used = [b for b in blocks.values() if b["loops"]]
    if len(loops_used) != 2:
        out["class"] = "other-factorised"
        return out
    # spine: walk from the incoming block along tree gluons
    adj = collections.defaultdict(list)
    for e in tree_g:
        a, b = find(e["source"]), find(e["target"])
        adj[a].append((b, e))
        adj[b].append((a, e))
    start = find(q)
    if find(qb) != start or find(t) != find(tb) or find(H) != find(t):
        out["class"] = "other-factorised"
        return out
    order, prev, cur = [start], None, start
    smom = []
    while cur != find(t):
        nxt = [(b, e) for (b, e) in adj[cur] if b != prev]
        if len(nxt) != 1:
            out["class"] = "non-chain"
            return out
        b, e = nxt[0]
        smom.append(tuple(abs(x) for x in e["coeff"][2:]))
        prev, cur = cur, b
        order.append(cur)
    if len(order) != len(blocks):
        out["class"] = "non-chain"
        return out

    def label(root):
        b = blocks[root]
        pd = collections.Counter(abs(e["pdg"]) for e in b["edges"])
        kinds = collections.Counter(vk[v] for v in b["verts"])
        if root == start:
            if not b["edges"]:
                return "Vq0"
            if set(pd) == {1, 21} or (set(pd) <= LIGHT | {21}):
                return "Vq1-NA" if kinds["ggg"] else "Vq1-A"
            return "Vq?"
        if root == find(t):
            if not b["loops"]:
                walk = "H@t" if H == t else "H@tb"
                return "T0:" + walk
            return "T1"
        if set(pd) <= LIGHT and len(b["edges"]) == 2:
            return "Bq"
        if set(pd) == {21} and len(b["edges"]) == 2 and kinds["ggg"] == 2:
            return "Bg"
        if set(pd) == {GHOST} and len(b["edges"]) == 2:
            return "Bgh"
        if set(pd) == {6} and len(b["edges"]) == 2:
            return "Bt"
        return "B?" + ",".join(map(str, sorted(pd)))

    spine = [label(x) for x in order]
    out["spine"] = spine
    out["s_channel_only"] = all(m in {(1, 1, 0, 0)} for m in smom)
    out["class"] = "chain:" + "|".join(x if not x.startswith("T0") else "T0" for x in spine)
    return out


def norm_key(r):
    """Flavour-blind structural key: closed-light pdg -> 1, light vertex names -> qqg."""
    closed_light = set()
    for f in r["fermions"]:
        if not f["external"] and abs(f["pdg"]) in LIGHT:
            closed_light |= set(f["edges"])
    edges = []
    for e in r["edges"]:
        pdg = e["pdg"]
        if e["edge"] in closed_light:
            pdg = 1 if pdg > 0 else -1
        edges.append((e["edge"], e["source"], e["target"], pdg, tuple(e["coeff"])))
    legs = collections.defaultdict(list)
    for e in r["edges"]:
        legs[e["source"]].append(abs(e["pdg"]))
        legs[e["target"]].append(abs(e["pdg"]))
    verts = tuple(sorted((int(v), kind(n, legs[int(v)])) for v, n in r["vertices"].items()))
    return json.dumps([sorted(edges), verts, r["external_vertices"], r["weight"]])


def main(one, five, outp):
    A, F = json.loads(_raw(one)), json.loads(_raw(five))
    rows1 = [analyse(r) for r in A["routes"]]
    rows5 = [analyse(r) for r in F["routes"]]
    by_key1 = {norm_key(r): r for r in A["routes"]}
    parent = {}
    for r in F["routes"]:
        k = norm_key(r)
        parent[r["id"]] = by_key1[k]["id"] if k in by_key1 else None
    c1 = collections.Counter(x["class"] for x in rows1)
    c5 = collections.Counter(x["class"] for x in rows5)
    bridge1 = [x for x in rows1 if x["class"].startswith("chain:") and "Bq" in x["spine"]]
    bridge5 = [x for x in rows5 if x["class"].startswith("chain:") and "Bq" in x["spine"]]
    partners1 = [x for x in bridge1 if x["class"] != "chain:Vq0|Bq|T1" and "Bt" not in x["spine"]]
    partners5 = [x for x in bridge5 if x["class"] != "chain:Vq0|Bq|T1" and "Bt" not in x["spine"]]
    nlnh1 = [x["id"] for x in bridge1 if "Bt" in x["spine"]]
    flav5 = collections.defaultdict(list)
    for r, x in zip(F["routes"], rows5):
        if x in partners5:
            fl = [abs(f["pdg"]) for f in r["fermions"] if not f["external"] and abs(f["pdg"]) in LIGHT]
            flav5[parent[r["id"]]].append((fl[0], r["id"], r["name"]))
    res = {
        "schema": "qqbar-bridge-partners-census/1",
        "input_sha256": {"one": hashlib.sha256(_raw(one)).hexdigest(),
                         "five": hashlib.sha256(_raw(five)).hexdigest()},
        "one_flavour_routes": len(rows1), "five_flavour_routes": len(rows5),
        "one_flavour_classes": dict(sorted(c1.items())), "five_flavour_classes": dict(sorted(c5.items())),
        "five_to_one_unmatched": sorted(k for k, v in parent.items() if v is None),
        "bridge_bubble_one": [{k: x[k] for k in ("name", "id", "weight", "spine", "class", "closed", "s_channel_only")} for x in bridge1],
        "partners_one": [x["id"] for x in partners1],
        "nl_nh_top_bubble_chains_one": nlnh1,
        "partners_five_by_parent": {k: sorted(v) for k, v in flav5.items()},
        "all_one": rows1,
    }
    json.dump(res, open(outp, "w"), indent=1)
    print(json.dumps(res["one_flavour_classes"], indent=0))
    print(json.dumps(res["five_flavour_classes"], indent=0))
    print("unmatched five->one:", len(res["five_to_one_unmatched"]))
    for x in bridge1:
        print(x["name"], x["id"], x["weight"], "|".join(x["spine"]))
    print("partners one:", len(partners1), "five:", len(partners5),
          "flavour sets:", sorted({tuple(sorted(f for f, _, _ in v)) for v in flav5.values()}))


if __name__ == "__main__":
    main(*sys.argv[1:4])
