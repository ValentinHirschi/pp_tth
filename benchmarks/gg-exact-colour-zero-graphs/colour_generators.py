"""Method B: the colour tensor with explicit SU(N) generator matrices (numpy), N = 2, 3, 4.

Shares no code with method A.  The graph is read vertex by vertex: every internal line carries one colour
index (fundamental for quarks, adjoint for gluons and ghosts), every vertex contributes a tensor:
  quark-quark-gluon  (T^a)_{out,in}  (out = the leg along which the fermion arrow leaves the vertex);
  t-tbar-H           delta_{out,in};
  three gluons or ghost-ghost-gluon  f^{abc} (legs: external gluons first, then increasing line number);
  four gluons        one of f^{abx} f^{cdx}, f^{acx} f^{bdx}, f^{adx} f^{bcx}.
Generators: generalised Gell-Mann matrices / 2; f^{abc} = -2i Tr([T^a, T^b] T^c) from them.  The network is
contracted (numpy.einsum) with each of the conjugated spanning tensors
  P1 = (T^a1 T^a2)_{t,tbar},  P2 = (T^a2 T^a1)_{t,tbar},  P3 = delta^{a1a2} delta_{t,tbar},
giving the numbers <Pk|C> at the given N; tensor() returns the full tensor C[a1, a2, t, tbar] itself.
"""
import itertools

import numpy as np

LETTERS = "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ"
_ALG = {}


def algebra(N):
    if N not in _ALG:
        ms = []
        for j in range(N):
            for k in range(j + 1, N):
                m = np.zeros((N, N), complex); m[j, k] = m[k, j] = 0.5; ms.append(m)
                m = np.zeros((N, N), complex); m[j, k], m[k, j] = -0.5j, 0.5j; ms.append(m)
        for l in range(1, N):
            m = np.zeros((N, N), complex)
            m[np.arange(l), np.arange(l)] = 1.0
            m[l, l] = -l
            ms.append(m / np.sqrt(2.0 * l * (l + 1)))
        T = np.array(ms)
        comm = np.einsum("aij,bjk->abik", T, T) - np.einsum("bij,ajk->abik", T, T)
        f = (-2j * np.einsum("abij,cji->abc", comm, T)).real
        assert np.allclose(np.einsum("aij,bji->ab", T, T), 0.5 * np.eye(N * N - 1))
        assert np.allclose(comm, 1j * np.einsum("abc,cij->abij", f, T))
        _ALG[N] = (T, f)
    return _ALG[N]


def _legs(route):
    g1, g2, t, tb, h = route["external_vertices"]
    legs = {int(v): [] for v in route["vertices"]}
    legs[g1].append(("A", "x1", None))
    legs[g2].append(("A", "x2", None))
    legs[t].append(("F", "t", "out"))
    legs[tb].append(("F", "tb", "in"))
    for e in route["edges"]:
        p, s, d, lab = e["pdg"], e["source"], e["target"], "L%d" % e["edge"]
        if abs(p) in (21, 9000005):
            legs[s].append(("A", lab, None)); legs[d].append(("A", lab, None))
        elif abs(p) in (1, 2, 3, 4, 5, 6):
            tail, head = (s, d) if p > 0 else (d, s)
            legs[tail].append(("F", lab, "out")); legs[head].append(("F", lab, "in"))
    return legs


def _rank(label):
    return (0, label) if label.startswith("x") else (1, int(label[1:]))


def quartic_count(route):
    return sum(1 for L in _legs(route).values() if sum(1 for x in L if x[0] == "A") == 4)


def contract(ops, subs, out=""):
    """Contract a tensor network, keeping the indices in `out` open (a scalar when out is empty): repeatedly
    contract the pair of tensors sharing an index whose result is smallest (pairwise numpy.einsum)."""
    ops, subs = list(ops), list(subs)
    while len(ops) > 1:
        best = None
        for i in range(len(ops)):
            for j in range(i + 1, len(ops)):
                shared = set(subs[i]) & set(subs[j])
                if not shared:
                    continue
                keep = "".join(c for c in subs[i] + subs[j] if c not in shared or c in out or
                               any(c in subs[k] for k in range(len(ops)) if k not in (i, j)))
                keep = "".join(dict.fromkeys(keep))
                size = 1
                for c in keep:
                    size *= ops[i].shape[subs[i].index(c)] if c in subs[i] else ops[j].shape[subs[j].index(c)]
                if best is None or size < best[0]:
                    best = (size, i, j, keep)
        if best is None:                          # disconnected pieces: multiply scalars/outer
            i, j = 0, 1
            keep = "".join(dict.fromkeys(subs[0] + subs[1]))
        else:
            _, i, j, keep = best
        new = np.einsum(subs[i] + "," + subs[j] + "->" + keep, ops[i], ops[j])
        ops = [o for k, o in enumerate(ops) if k not in (i, j)] + [new]
        subs = [x for k, x in enumerate(subs) if k not in (i, j)] + [keep]
    res = np.einsum(subs[0] + "->" + out, ops[0])
    return res if out else complex(res)


def network(route, N, choice=()):
    """The graph's tensors and index strings; returns (ops, subs, external indices x1 x2 t tbar)."""
    T, f = algebra(N)
    ops, subs, idx = [], [], {}
    it = iter(LETTERS)
    L = lambda s: idx.setdefault(s, next(it))
    q = 0
    for v, legs in sorted(_legs(route).items()):
        F = [x for x in legs if x[0] == "F"]
        A = sorted((x[1] for x in legs if x[0] == "A"), key=_rank)
        if F:
            out = [x[1] for x in F if x[2] == "out"][0]
            inn = [x[1] for x in F if x[2] == "in"][0]
            if A:
                ops.append(T); subs.append(L(A[0]) + L(out) + L(inn))
            else:
                ops.append(np.eye(N)); subs.append(L(out) + L(inn))
        elif len(A) == 3:
            ops.append(f); subs.append("".join(L(x) for x in A))
        else:
            a, b, c, d = A
            y = "y%d" % q
            for p in [((a, b), (c, d)), ((a, c), (b, d)), ((a, d), (b, c))][choice[q]]:
                ops.append(f); subs.append(L(p[0]) + L(p[1]) + L(y))
            q += 1
    return ops, subs, L("x1") + L("x2") + L("t") + L("tb")


def tensor(route, N, choice=()):
    """The full colour tensor C[a1, a2, t, tbar] at this N (all open indices kept)."""
    ops, subs, ext = network(route, N, choice)
    return contract(ops, subs, ext)


def projections(route, N, choice=()):
    T, f = algebra(N)
    ops, subs, ext = network(route, N, choice)
    P1 = np.einsum("aij,bjk->abik", T, T)
    P2 = np.einsum("bij,ajk->abik", T, T)
    P3 = np.einsum("ab,ij->abij", np.eye(N * N - 1), np.eye(N))
    return [contract(ops + [np.conj(P)], subs + [ext]) for P in (P1, P2, P3)]


def analyse(route, Ns=(2, 3, 4)):
    out = []
    for ch in itertools.product(range(3), repeat=quartic_count(route)):
        out.append({"four_gluon_structure": list(ch),
                    "values": {str(N): [[round(z.real, 10) + 0.0, round(z.imag, 10) + 0.0]
                                        for z in projections(route, N, ch)] for N in Ns}})
    return out
