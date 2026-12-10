"""Method A: exact SU(N) colour tensor of a g g -> t tbar H graph, for general N (standard library only).

Reading of the graph (independent of method B): every quark line is walked along its fermion arrow; the open
top line (from the antitop leg to the top leg) gives an ordered word W of adjoint labels, every closed quark
loop a cyclic word; every vertex without a quark leg is a gauge vertex (three-gluon, ghost-ghost-gluon: f^{abc}
with legs in a fixed order; four-gluon: one of its three f f structures, each multiplying its own Lorentz
structure, treated separately).

The colour tensor C[a1, a2, t, tbar] of the graph lies in the space of invariant tensors of
adjoint x adjoint x N x Nbar, which is spanned (for every N >= 2; at N = 2 the three are dependent) by
    P1 = (T^a1 T^a2)_{t,tbar},   P2 = (T^a2 T^a1)_{t,tbar},   P3 = delta^{a1 a2} delta_{t,tbar}.
Hence C = 0 if and only if <P1|C> = <P2|C> = <P3|C> = 0, with
    <P1|C> = Tr(W T^a2 T^a1) prod(loops) prod(f),   <P2|C> = Tr(W T^a1 T^a2) ...,   <P3|C> = Tr(W) ... with a2 := a1,
all adjoint indices summed.  Every f is written as -2i [Tr(T^a T^b T^c) - Tr(T^b T^a T^c)] and every repeated
adjoint index is removed with
    Tr(T^a X T^a Y) = 1/2 Tr X Tr Y - 1/(2N) Tr(XY),   Tr(T^a X) Tr(T^a Y) = 1/2 Tr(XY) - 1/(2N) Tr X Tr Y,
    Tr 1 = N,  Tr T^a = 0,
in exact rational arithmetic.  The three projections are Laurent polynomials in N with Gaussian-rational
coefficients; "identically zero" means every coefficient is zero, i.e. zero for every N.
"""
from fractions import Fraction

QUARKS = {1, 2, 3, 4, 5, 6}
ADJOINT = {21, 9000005}


class Poly:
    """Laurent polynomial in N; coefficients are (re, im) pairs of Fractions."""

    def __init__(self, terms=None):
        self.t = {k: v for k, v in (terms or {}).items() if v[0] or v[1]}

    @staticmethod
    def c(re=0, im=0, power=0):
        return Poly({power: (Fraction(re), Fraction(im))})

    def __add__(self, o):
        t = dict(self.t)
        for k, (a, b) in o.t.items():
            x, y = t.get(k, (0, 0))
            t[k] = (x + a, y + b)
        return Poly(t)

    def __mul__(self, o):
        t = {}
        for k1, (a1, b1) in self.t.items():
            for k2, (a2, b2) in o.t.items():
                x, y = t.get(k1 + k2, (0, 0))
                t[k1 + k2] = (x + a1 * a2 - b1 * b2, y + a1 * b2 + b1 * a2)
        return Poly(t)

    def zero(self):
        return not self.t

    def value(self, N):
        return sum(complex(a, b) * N ** k for k, (a, b) in self.t.items())

    def as_text(self):
        if not self.t:
            return "0"
        out = []
        for k in sorted(self.t, reverse=True):
            a, b = self.t[k]
            coef = str(a) if not b else ("(%s%+si)" % (a, b) if a else "%si" % b)
            out.append("%s N^%d" % (coef, k))
        return " + ".join(out)


# ------------------------------------------------------------------ graph reading (fermion walks)
def _arrow(e):
    return (e["source"], e["target"]) if e["pdg"] > 0 else (e["target"], e["source"])


def read(route):
    g1, g2, t, tb, _h = route["external_vertices"]
    edges = {e["edge"]: e for e in route["edges"]}
    adj = {}
    for e in route["edges"]:
        if abs(e["pdg"]) in ADJOINT:
            adj.setdefault(e["source"], []).append("g%d" % e["edge"])
            adj.setdefault(e["target"], []).append("g%d" % e["edge"])
    adj.setdefault(g1, []).append("a1")
    adj.setdefault(g2, []).append("a2")
    quark_vertices = set()

    def follow(start, comp, closed):
        word, v = [], start
        while True:
            quark_vertices.add(v)
            here = adj.get(v, [])
            if len(here) > 1:
                raise ValueError("quark vertex with %d adjoint legs" % len(here))
            word += here
            nxt = [edges[i] for i in comp["edges"] if i in edges and _arrow(edges[i])[0] == v]
            if not nxt:
                return word
            v = _arrow(nxt[0])[1]
            if closed and v == start:
                return word

    open_word, loops = None, []
    for comp in route["fermions"]:
        if comp["external"] == [2, 3]:
            open_word = tuple(reversed(follow(tb, comp, False)))
        elif not comp["external"] and abs(comp["pdg"]) in QUARKS:
            first = edges[comp["edges"][0]]
            loops.append(tuple(reversed(follow(_arrow(first)[0], comp, True))))
        else:
            raise ValueError("unexpected fermion line %s" % comp)
    order = lambda s: (0, s) if s.startswith("a") else (1, int(s[1:]))
    gauge = [sorted(legs, key=order) for v, legs in sorted(adj.items()) if v not in quark_vertices]
    for legs in gauge:
        if len(legs) not in (3, 4):
            raise ValueError("gauge vertex with %d legs" % len(legs))
    return open_word, loops, gauge


def n_quartic(route):
    return sum(1 for g in read(route)[2] if len(g) == 4)


# ------------------------------------------------------------------ trace algebra
def _rot(tr):
    return min(tr[i:] + tr[:i] for i in range(len(tr))) if tr else tr


def _key(trs):
    return tuple(sorted(_rot(tuple(t)) for t in trs))


def _contract(terms):
    total = Poly()
    half, m = Poly.c(Fraction(1, 2)), Poly.c(Fraction(-1, 2), 0, -1)
    while terms:
        nxt = {}
        for trs, coef in terms.items():
            trs = list(trs)
            if any(len(t) == 1 for t in trs):
                continue                                   # Tr T^a = 0
            empty = sum(1 for t in trs if not t)
            trs = [t for t in trs if t]
            if empty:
                coef = coef * Poly.c(1, 0, empty)          # Tr 1 = N
            if not trs:
                total = total + coef
                continue
            a = trs[0][0]
            pos = [(i, j) for i, t in enumerate(trs) for j, x in enumerate(t) if x == a]
            if len(pos) != 2:
                raise ValueError("index %s appears %d times" % (a, len(pos)))
            (i1, j1), (i2, j2) = pos
            rest = [t for k, t in enumerate(trs) if k not in (i1, i2)]
            if i1 == i2:
                t = trs[i1][j1:] + trs[i1][:j1]
                k = t.index(a, 1)
                X, Y = t[1:k], t[k + 1:]
                outs = ((half, rest + [X, Y]), (m, rest + [X + Y]))
            else:
                X = (trs[i1][j1:] + trs[i1][:j1])[1:]
                Y = (trs[i2][j2:] + trs[i2][:j2])[1:]
                outs = ((half, rest + [X + Y]), (m, rest + [X, Y]))
            for c, new in outs:
                k2 = _key(new)
                nxt[k2] = nxt.get(k2, Poly()) + coef * c
        terms = {k: v for k, v in nxt.items() if not v.zero()}
    return total


def _with_f(traces, fs):
    terms = {_key(traces): Poly.c(1)}
    for (a, b, c) in fs:
        nxt = {}
        for k, coef in terms.items():
            for tr, s in (((a, b, c), -2), ((b, a, c), 2)):
                k2 = _key(list(k) + [tr])
                nxt[k2] = nxt.get(k2, Poly()) + coef * Poly.c(0, s)
        terms = nxt
    return terms


def _fs(gauge, choice):
    out, q = [], 0
    for legs in gauge:
        if len(legs) == 3:
            out.append(tuple(legs))
        else:
            a, b, c, d = legs
            x = "q%d" % q
            pa, pb = [((a, b), (c, d)), ((a, c), (b, d)), ((a, d), (b, c))][choice[q]]
            q += 1
            out += [pa + (x,), pb + (x,)]
    return out


def projections(route, choice=()):
    """Exact <P1|C>, <P2|C>, <P3|C> as Laurent polynomials in N."""
    w, loops, gauge = read(route)
    fs = _fs(gauge, choice)
    p1 = _contract(_with_f([w + ("a2", "a1")] + list(loops), fs))
    p2 = _contract(_with_f([w + ("a1", "a2")] + list(loops), fs))
    ren = lambda seq: tuple("a1" if x == "a2" else x for x in seq)
    p3 = _contract(_with_f([ren(w)] + [ren(l) for l in loops], [ren(f) for f in fs]))
    return p1, p2, p3


def analyse(route):
    import itertools
    rows = []
    for ch in itertools.product(range(3), repeat=n_quartic(route)):
        ps = projections(route, ch)
        rows.append({"four_gluon_structure": list(ch), "P1": ps[0].as_text(), "P2": ps[1].as_text(),
                     "P3": ps[2].as_text(), "zero": all(p.zero() for p in ps),
                     "born_projections_zero": ps[0].zero() and ps[1].zero()})
    return {"structures": rows, "tensor_zero": all(r["zero"] for r in rows),
            "born_zero": all(r["born_projections_zero"] for r in rows)}
