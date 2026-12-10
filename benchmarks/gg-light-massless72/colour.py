"""Exact SU(N) colour algebra on products of traces of generators (standard library, rational arithmetic).

A term is (coefficient, [trace, trace, ...]) with every trace a tuple of adjoint index labels, Tr(T^a T^b ...).
Coefficients are Gaussian rationals (re, im) of Fractions. Repeated (summed) indices are removed with
  Tr(A T^i B T^i)      = 1/2 Tr(A) Tr(B) - 1/(2N) Tr(A B)
  Tr(A T^i) Tr(B T^i)  = 1/2 Tr(A B)     - 1/(2N) Tr(A) Tr(B)
and Tr() = N, Tr(T^i) = 0. Normalisation Tr(T^a T^b) = delta^{ab}/2, f^{abc} = -2i Tr([T^a, T^b] T^c),
d^{abc} = 2 Tr({T^a, T^b} T^c).
"""
from collections import Counter
from fractions import Fraction as Fr

ONE = (Fr(1), Fr(0))
IU = (Fr(0), Fr(1))


def cmul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def cadd(a, b):
    return (a[0] + b[0], a[1] + b[1])


def cconj(a):
    return (a[0], -a[1])


def creal(x):
    return (Fr(x), Fr(0))


class Expr:
    """sum of coefficient x product of traces"""

    def __init__(self, terms=None):
        self.terms = {}
        for c, trs in (terms or []):
            self._add(c, trs)

    def _add(self, c, trs):
        key = tuple(sorted(_canon(t) for t in trs))
        old = self.terms.get(key, (Fr(0), Fr(0)))
        new = cadd(old, c)
        if new == (0, 0):
            self.terms.pop(key, None)
        else:
            self.terms[key] = new

    def __add__(self, o):
        out = Expr()
        for k, c in self.terms.items():
            out._add(c, list(k))
        for k, c in o.terms.items():
            out._add(c, list(k))
        return out

    def __mul__(self, o):
        if isinstance(o, tuple):
            out = Expr()
            for k, c in self.terms.items():
                out._add(cmul(c, o), list(k))
            return out
        out = Expr()
        for k1, c1 in self.terms.items():
            for k2, c2 in o.terms.items():
                out._add(cmul(c1, c2), list(k1) + list(k2))
        return out

    def conj(self):
        """complex conjugate for Hermitian generators: Tr(T^a T^b ...)^* = Tr(... T^b T^a)"""
        out = Expr()
        for k, c in self.terms.items():
            out._add(cconj(c), [tuple(reversed(t)) for t in k])
        return out

    def relabel(self, mp):
        out = Expr()
        for k, c in self.terms.items():
            out._add(c, [tuple(mp.get(x, x) for x in t) for t in k])
        return out


def _canon(t):
    """cyclic canonical form of a trace"""
    if not t:
        return t
    rots = [t[i:] + t[:i] for i in range(len(t))]
    return min(rots)


def tr(*idx):
    return Expr([(ONE, [tuple(idx)])])


def f(a, b, c):
    """f^{abc} = -2i [Tr(T^a T^b T^c) - Tr(T^b T^a T^c)]"""
    return Expr([((Fr(0), Fr(-2)), [(a, b, c)]), ((Fr(0), Fr(2)), [(b, a, c)])])


def d(a, b, c):
    return Expr([(creal(2), [(a, b, c)]), (creal(2), [(b, a, c)])])


def contract(expr, Nc):
    """remove every index that appears twice; returns {free-index trace key: coefficient} (fully contracted: {(): c})"""
    Nc = Fr(Nc)
    todo = [(list(k), c) for k, c in expr.terms.items()]
    out = {}
    while todo:
        trs, c = todo.pop()
        fac = ONE
        rest = []
        zero = False
        for t in trs:
            t = tuple(t)
            if len(t) == 0:
                fac = cmul(fac, creal(Nc))  # Tr(1) = N
            elif len(t) == 1:
                zero = True  # Tr(T^a) = 0
                break
            else:
                rest.append(t)
        if zero:
            continue
        c = cmul(c, fac)
        cnt = Counter(x for t in rest for x in t)
        assert all(n <= 2 for n in cnt.values()), "index used more than twice"
        rep = next((x for x, n in cnt.items() if n == 2), None)
        if rep is None:
            k = tuple(sorted(_canon(t) for t in rest))
            out[k] = cadd(out.get(k, (Fr(0), Fr(0))), c)
            continue
        pos = [(i, j) for i, t in enumerate(rest) for j, x in enumerate(t) if x == rep]
        (i1, j1), (i2, j2) = pos
        half, mhalfN = creal(Fr(1, 2)), creal(-1 / (2 * Nc))
        if i1 == i2:
            t = rest[i1]  # Tr(A T^i B T^i) with A = t[:j1] + t[j2+1:] (cyclic), B = t[j1+1:j2]
            A, B = t[j2 + 1:] + t[:j1], t[j1 + 1:j2]
            others = [x for k, x in enumerate(rest) if k != i1]
            todo.append(([A, B] + others, cmul(c, half)))
            todo.append(([A + B] + others, cmul(c, mhalfN)))
        else:
            t1 = rest[i1][j1 + 1:] + rest[i1][:j1]  # Tr(T^i A) = Tr(A T^i)
            t2 = rest[i2][j2 + 1:] + rest[i2][:j2]
            others = [x for k, x in enumerate(rest) if k not in (i1, i2)]
            todo.append(([t1 + t2] + others, cmul(c, half)))
            todo.append(([t1, t2] + others, cmul(c, mhalfN)))
    return {k: v for k, v in out.items() if v != (0, 0)}


def scalar(expr, Nc):
    """value of a fully contracted expression"""
    r = contract(expr, Nc)
    assert all(k == () for k in r), ("free indices remain", list(r)[:3])
    return r.get((), (Fr(0), Fr(0)))


def inner(X, Y, Nc, free=("a1", "a2", "a3")):
    """sum over the free adjoint indices of conj(X) Y"""
    return scalar(X.conj() * Y, Nc)


# ------------------------------------------------------------------ colour tensor of a route's gg side
TOPV = ("V_137", "V_141")
QQG, GGG, GGGG = "V_74", "V_36", "V_37"


def route_colour(route):
    """C^{a1 a2 a3} of the gg side (a1, a2 beams, a3 the s-channel gluon) as an Expr, from the route record: one trace
    per closed light-quark loop (generators in the order met against the fermion flow) and f^{xyz} per three-gluon
    vertex (indices in edge order; an overall sign is irrelevant for the checks made with it). Returns None for a
    route with a four-gluon vertex (its colour does not factor from the Lorentz structure)."""
    ev = route["external_vertices"]
    names = {int(v): n for v, n in route["vertices"].items()}
    if GGGG in names.values():
        return None
    top = {v for v, n in names.items() if n in TOPV}
    gl = [e for e in route["edges"] if e["pdg"] == 21]
    label = {}
    for e in gl:
        ends = {e["source"], e["target"]}
        label[e["edge"]] = "a3" if (ends & top and ends - top) else "g%d" % e["edge"]

    def gluons_at(v):
        out = []
        if v == ev[0]:
            out.append("a1")
        if v == ev[1]:
            out.append("a2")
        for e in gl:
            if v in (e["source"], e["target"]):
                out.append(label[e["edge"]])
        return out

    expr = Expr([(ONE, [])])
    for fl in route["fermions"]:
        if fl["external"]:
            continue  # the open top line: not part of the gg side
        edges = {e["edge"]: e for e in route["edges"] if e["edge"] in fl["edges"]}
        flow = {}
        for e in edges.values():
            a, b = (e["source"], e["target"]) if e["pdg"] > 0 else (e["target"], e["source"])
            flow[a] = b
        start = min(flow)
        order, v = [], start
        while True:
            order.append(v)
            v = flow[v]
            if v == start:
                break
        assert len(order) == len(edges)
        word = []
        for v in reversed(order):
            assert names[v] == QQG, names[v]
            g = gluons_at(v)
            assert len(g) == 1, (v, g)
            word.append(g[0])
        expr = expr * tr(*word)
    for v, n in names.items():
        if n == GGG:
            g = gluons_at(v)
            assert len(g) == 3, (v, g)
            expr = expr * f(*g)
    return expr


def decompose(expr, Nc):
    """C = c_f f^{a1 a2 a3} + c_d d^{a1 a2 a3} + R; returns (c_f, c_d, |C|^2, |R|^2) exactly"""
    other = expr.relabel({x: "h" + x[1:] for t in expr.terms for tt in t for x in tt if x.startswith("g")})
    norm = scalar(expr.conj() * other, Nc)
    fT, dT = f("a1", "a2", "a3"), d("a1", "a2", "a3")
    ff = scalar(fT * fT, Nc)[0]
    dd = scalar(dT * dT, Nc)[0]
    cf = scalar(fT * expr, Nc)
    cd = scalar(dT * expr, Nc)
    cf = (cf[0] / ff, cf[1] / ff)
    cd = (cd[0] / dd, cd[1] / dd) if dd else (Fr(0), Fr(0))  # d^{abc} = 0 for SU(2)
    rest = norm[0] - (cf[0] ** 2 + cf[1] ** 2) * ff - (cd[0] ** 2 + cd[1] ** 2) * dd
    return cf, cd, norm, rest
