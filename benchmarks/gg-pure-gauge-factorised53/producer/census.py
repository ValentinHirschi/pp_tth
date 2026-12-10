"""Independent census of factorised pure-gauge graphs in the gg n_l^0 cell (own code).

Input: the public native five-flavour labelled catalogue (benchmarks/gg-factorized-top-current/
fixtures/native-five.json.gz at 7212264) and the 36 public self-energy IDs
(benchmarks/two-loop-gluon-self-energy.json at a9dd4d3).

Two independent factorisation tests are applied to each pure-gauge graph:
  (T1) momentum routing: the loop-momentum coefficient vectors of the loop edges span exactly two
       directions (theta graphs need three);
  (T2) topology only (no momenta): after deleting bridges, the cycle-carrying part is either two
       disjoint simple cycles or two simple cycles sharing exactly one vertex (figure eight).
Scalelessness of a massless loop is decided from the exact integer momentum differences of its
propagators: the loop is scaleless iff every difference r_i - r_j is 0, +-p1 or +-p2 (all invariants
vanish) -- a one-loop integral without any scale.  A loop with a top propagator is never scaleless.
Usage: python3 -B census.py NATIVE_FIVE.json.gz SELF_ENERGY.json OUT.json

Release copy. Changes from the producer's file (sha256 57372ab050b0aa6cf962d6faf20adc5df0c4c786658739b3bc829d387423ec49):
the body of main() is moved into census(d, se) so that ../verify.py can call it; the output is unchanged.
"""
import gzip
import itertools
import json
import sys
from collections import Counter, defaultdict

KIND = {"V_141": "ttH", "V_137": "ttg", "V_36": "ggg", "V_37": "gggg", "V_35": "ghost"}
GHOST = 9000005
EXT = ("g1", "g2", "t", "tbar", "H")


def norm(c):
    c = tuple(c)
    for x in c:
        if x:
            return c if x > 0 else tuple(-y for y in c)
    return c


def bridges(nv, edges):
    """Edges (indices) whose removal disconnects the multigraph (Tarjan, iterative-safe sizes)."""
    adj = defaultdict(list)
    for i, (a, b) in enumerate(edges):
        adj[a].append((b, i))
        adj[b].append((a, i))
    disc, low, out = {}, {}, set()
    t = [0]

    def dfs(u, pe):
        disc[u] = low[u] = t[0]
        t[0] += 1
        for (w, i) in adj[u]:
            if i == pe:
                continue
            if w in disc:
                low[u] = min(low[u], disc[w])
            else:
                dfs(w, i)
                low[u] = min(low[u], low[w])
                if low[w] > disc[u]:
                    out.add(i)
    for v in list(adj):
        if v not in disc:
            dfs(v, None)
    return out


def topo_class(r):
    """T2: classify the cycle part of the internal graph without using momenta."""
    E = r["edges"]
    ed = [(e["source"], e["target"]) for e in E]
    br = bridges(None, ed)
    cyc = [i for i in range(len(ed)) if i not in br]
    deg = Counter()
    for i in cyc:
        a, b = ed[i]
        deg[a] += 1
        deg[b] += 1
    # connected components of the cycle part
    parent = {}

    def find(v):
        while parent.setdefault(v, v) != v:
            v = parent[v]
        return v
    for i in cyc:
        a, b = ed[i]
        parent[find(a)] = find(b)
    comps = defaultdict(list)
    for i in cyc:
        comps[find(ed[i][0])].append(i)
    if len(comps) == 2 and all(max(deg[v] for i in c for v in ed[i]) == 2 for c in comps.values()):
        return "two-disjoint-cycles"
    if len(comps) == 1:
        degs = sorted(deg.values())
        if degs.count(4) == 1 and all(x in (2, 4) for x in degs):
            return "figure-eight"
        if degs.count(3) == 2 and all(x in (2, 3) for x in degs):
            return "theta"
    return "other"


def analyse(r):
    E = r["edges"]
    loop = [e for e in E if e["coeff"][0] or e["coeff"][1]]
    dirs = defaultdict(list)
    for e in loop:
        dirs[norm(e["coeff"][:2])].append(e)
    info = {"id": r["id"], "name": r["name"], "n_dirs": len(dirs), "topology": topo_class(r)}
    if len(dirs) != 2:
        return info
    vk = {int(k): KIND.get(v, v) for k, v in r["vertices"].items()}
    ext = dict(zip(EXT, r["external_vertices"]))
    loops = []
    loop_vertices = []
    for d, es in dirs.items():
        li = 0 if d[0] else 1
        # orient every edge so the loop momentum enters with +1: offset vectors r_i
        offs = []
        for e in es:
            s = 1 if e["coeff"][li] > 0 else -1
            assert abs(e["coeff"][li]) == 1 and e["coeff"][1 - li] == 0, (r["name"], e)
            offs.append(tuple(s * x for x in e["coeff"][2:]))
        diffs = {norm(tuple(x - y for x, y in zip(a, b))) for a, b in itertools.combinations(offs, 2)}
        diffs.discard((0, 0, 0, 0))
        null = {(1, 0, 0, 0), (0, 1, 0, 0)}
        tops = sum(1 for e in es if abs(e["pdg"]) == 6)
        ghosts = sum(1 for e in es if e["pdg"] == GHOST)
        gluons = sum(1 for e in es if e["pdg"] == 21)
        assert tops + ghosts + gluons == len(es)
        content = "ghost" if ghosts else ("top" if tops else "gluon")
        assert not (ghosts and (tops or gluons)), r["name"]
        verts = sorted({e["source"] for e in es} | {e["target"] for e in es})
        loop_vertices.append(set(verts))
        scaleless = (tops == 0) and diffs <= null
        nonzero_inv = sorted(diffs - null)
        loops.append({"edges": sorted(e["edge"] for e in es), "n_prop": len(es), "top_props": tops,
                      "content": content, "vertices": verts,
                      "vertex_kinds": sorted(vk[v] for v in verts),
                      "scaleless": scaleless, "nonnull_invariant_vectors": [list(x) for x in nonzero_inv],
                      "externals_on_loop": sorted(n for n, v in ext.items() if v in verts)})
    shared = sorted(loop_vertices[0] & loop_vertices[1])
    info.update({"loops": loops, "shared_vertices": shared,
                 "shared_vertex_kinds": [vk[v] for v in shared], "weight": r["weight"]})
    return info


def census(d, se):
    """The census document for the native catalogue d and the self-energy file se (both parsed JSON)."""
    pub36 = {g["native_id"] for k in ("proper", "iterated") for g in se["catalogue"]["graphs"][k]}
    assert len(pub36) == 36
    rows = []
    counts = Counter()
    for r in d["routes"]:
        closed = [f for f in r["fermions"] if not f["external"]]
        if closed:
            continue
        counts["pure_gauge"] += 1
        a = analyse(r)
        fact_m = a["n_dirs"] == 2
        fact_t = a["topology"] in ("two-disjoint-cycles", "figure-eight")
        counts[("T1_factorised", fact_m, "T2", a["topology"])] += 1
        if not fact_m:
            continue
        assert fact_t, (r["name"], a["topology"])
        a["ghost_traces"] = len(r.get("ghosts", []))
        a["public_self_energy"] = r["id"] in pub36
        L = a["loops"]
        a["scaleless"] = any(x["scaleless"] for x in L)
        tops = [x for x in L if x["top_props"]]
        ml = [x for x in L if not x["top_props"]]
        shape = {1: "tadpole", 2: "bubble", 3: "triangle", 4: "box"}
        if a["scaleless"]:
            cls = "scaleless"
        elif a["public_self_energy"]:
            cls = "public"
        elif len(tops) == 2:
            cls = "deferred_both_loops_on_top_line"
        elif len(tops) == 1:
            cls = f"{shape[ml[0]['n_prop']]}_x_current"
        else:
            sh = sorted(shape[x["n_prop"]] for x in L)
            cls = f"{sh[0]}_x_{sh[1]}_no_top_loop"
        a["class"] = cls
        rows.append(a)
    pub_in = sum(1 for a in rows if a["public_self_energy"])
    pub_scaleless = [a["id"] for a in rows if a["public_self_energy"] and a["scaleless"]]
    summary = {"pure_gauge": counts["pure_gauge"],
               "factorisation_tests": {str(k): v for k, v in counts.items() if k != "pure_gauge"},
               "factorised": len(rows),
               "factorised_public_self_energy_ids": pub_in,
               "public_ids_also_scaleless": pub_scaleless,
               "by_class": dict(Counter(a["class"] for a in rows)),
               "by_topology": dict(Counter(a["topology"] for a in rows))}
    return {"summary": summary, "rows": rows}


def main():
    native, selfen, out = sys.argv[1:4]
    doc = census(json.load(gzip.open(native)), json.load(open(selfen)))
    json.dump(doc, open(out, "w"), indent=1)
    print(json.dumps(doc["summary"], indent=1))


if __name__ == "__main__":
    main()
