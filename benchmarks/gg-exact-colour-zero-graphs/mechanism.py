"""Which of the three colour mechanisms of the README applies to a graph (standard library only).

Reads the graph on its own (vertex adjacency), independently of methods A and B.

  M1  open top line: three consecutive attachments b x c whose outer gluons b, c meet at one three-gluon
      (or ghost) vertex with third leg a, and x and a meet at a second such vertex.
      identity (I):  f^{abc} T^b T^x T^c = -(i/4) delta^{ax} 1   =>  delta^{ax} f^{ax.} = 0.
  M2  closed quark loop with exactly four attachments b x c y (cyclically) whose b, c meet at one three-gluon
      vertex: f^{abc} Tr(T^b T^x T^c T^y) = -(i/4) delta^{ax} Tr(T^y) = 0.
  M3  adjoint four-cycle: four three-gluon/ghost vertices v1 v2 v3 v4 joined in a cycle by internal adjoint
      lines, whose off-cycle legs at v2 and v4 meet at a fifth such vertex w:
      f^{abc} Tr_adj(F^b F^x F^c F^y) = (i C_A/4) Tr_adj({F^a,F^x} F^y)
                                       + (i/2) f^{abc} f^{xce} Tr_adj({F^b,F^e} F^y) = 0,
      because Tr_adj of an anticommutator times a generator vanishes (the adjoint representation is real).
"""
from itertools import permutations

GAUGE = {21, 9000005}


def _structure(route):
    g1, g2, t, tb, _ = route["external_vertices"]
    adj, quark = {}, {}
    for e in route["edges"]:
        lab = "e%d" % e["edge"]
        if abs(e["pdg"]) in GAUGE:
            adj.setdefault(e["source"], []).append(lab)
            adj.setdefault(e["target"], []).append(lab)
        elif abs(e["pdg"]) <= 6:
            tail, head = (e["source"], e["target"]) if e["pdg"] > 0 else (e["target"], e["source"])
            quark[tail] = (lab, head)          # each quark vertex has one outgoing arrow
    adj.setdefault(g1, []).append("a1")
    adj.setdefault(g2, []).append("a2")
    qv = set(quark) | {h for _, h in quark.values()} | {t, tb}
    gauge = {v: legs for v, legs in adj.items() if v not in qv}
    # open line: from the antitop vertex along the arrows to the top vertex
    word, v, seen = [], tb, set()
    while True:
        seen.add(v)
        word += adj.get(v, [])
        if v == t or v not in quark:
            break
        v = quark[v][1]
    loops = []
    for start in quark:
        if start in seen or any(start in l for l, _ in loops):
            continue
        cyc, v = [], start
        while True:
            cyc.append(v)
            v = quark[v][1]
            if v == start:
                break
        loops.append((cyc, [x for u in cyc for x in adj.get(u, [])]))
    return word, [w for _, w in loops], gauge


def find(route):
    word, loops, gauge = _structure(route)
    tri = [set(legs) for legs in gauge.values() if len(legs) == 3]
    found = []

    def third(b, c):
        for g in tri:
            if b in g and c in g and b != c:
                return g, (g - {b, c}).pop()
        return None, None

    for i in range(len(word) - 2):
        b, x, c = word[i:i + 3]
        g, a = third(b, c)
        if g is not None and any(x in h and a in h for h in tri if h is not g):
            found.append({"mechanism": "M1", "outer": [b, c], "middle": x, "third_leg": a})
    for w in loops:
        if len(w) != 4:
            continue
        for r in range(4):
            b, x, c = (w[r:] + w[:r])[:3]
            g, a = third(b, c)
            if g is not None:
                found.append({"mechanism": "M2", "loop_word": w, "outer": [b, c], "middle": x, "third_leg": a})
                break
    # M3: adjoint four-cycles among three-leg gauge vertices
    verts = [v for v, legs in gauge.items() if len(legs) == 3]
    share = lambda u, v: [l for l in gauge[u] if l in gauge[v] and l.startswith("e")]
    for cyc in permutations(verts, 4):
        if cyc[0] != min(cyc):
            continue
        links = [share(cyc[k], cyc[(k + 1) % 4]) for k in range(4)]
        if any(len(l) != 1 for l in links):
            continue
        used = {l[0] for l in links}
        off = [[l for l in gauge[u] if l not in used] for u in cyc]
        if any(len(o) != 1 for o in off):
            continue
        for k in (0, 1):
            o2, o4 = off[k][0], off[k + 2][0]
            for w in verts:
                if w not in cyc and o2 in gauge[w] and o4 in gauge[w]:
                    found.append({"mechanism": "M3", "cycle": list(cyc), "opposite_off_legs": [o2, o4],
                                  "meet_at": w})
    return found


def mechanisms(route):
    return sorted({f["mechanism"] for f in find(route)})
