#!/usr/bin/env python3
"""Independent derivation of the two-loop closed-top on-shell gluon residue Z_3.

Computes the zero-momentum transverse gluon self-energy Pi(0) with exactly one
closed top loop at one and two loops, from Feynman rules (Peskin & Schroeder
conventions: D = d - i g A t, quark vertex i g gamma t, 3g vertex
g f[g(k-p) + ...], 4g vertex -i g^2 [...], gluon propagator
-i [g - (1-xi) k k / k^2] / k^2), in general covariant gauge with eta = 1-xi.

Everything reduces exactly (Taylor expansion to O(q^2), tensor averaging) to
two-loop vacuum integrals with masses (m, m, 0), which have the closed form
(Euclidean, measure d^dk d^dl / pi^d)

  J(a,b,c) = (m^2)^(d-a-b-c) G(a+b+c-d) G(a+c-d/2) G(b+c-d/2) G(d/2-c)
             / [G(a) G(b) G(d/2) G(a+b+2c-d)].

Each J is a rational function of eps times Gamma(1+eps)^2, so Pi(0) is an
exact rational function of eps times A^2 with A = e^(gamma eps) Gamma(1+eps)
(mu^2/m^2)^eps, the normalisation of the release map. Arithmetic is exact
(fractions.Fraction); Laurent series carry an explicit truncation order.

Conventions of the output: a0 = alpha_s^bare/(4 pi) with the MS-bar measure
(each loop carries (mu^2)^eps and strips (4pi)^eps e^(-gamma eps)). Sum of
1PI diagrams = i Pi^{mu nu}, Pi^{mu nu} = (q^2 g - q q) Pi, so the residue is
Z_3 = 1/(1 - Pi(0)). The on-shell top mass enters through m0 = m (1 + a delta1)
and Pi(m0) = Pi(m) + a delta1 m dPi/dm.

Run from the pp_tth root:
  python -B benchmarks/renormalization/closed_top_gluon_residue_derivation.py [--json out.json]
The committed output is benchmarks/renormalization/closed-top-gluon-residue-derivation.json.
No third-party packages are used.
"""
from __future__ import annotations

import itertools
import json
import sys
import time
from fractions import Fraction as F

# ---------------------------------------------------------------- series ---
TOP = 14  # highest eps power ever kept


class S:
    """Truncated Laurent series in eps: coefficients from `lo`, valid through `hi`."""

    __slots__ = ("lo", "c", "hi")

    def __init__(self, lo, c, hi=TOP):
        self.lo, self.c, self.hi = lo, list(c), hi
        self._trim()

    def _trim(self):
        keep = max(0, self.hi - self.lo + 1)
        self.c = self.c[:keep]
        while self.c and self.c[0] == 0:
            self.c.pop(0)
            self.lo += 1
        if not self.c:
            self.lo = 0

    @staticmethod
    def const(x, hi=TOP):
        return S(0, [F(x)], hi)

    def at(self, p):
        if p > self.hi:
            raise ValueError(f"order {p} beyond truncation {self.hi}")
        i = p - self.lo
        return self.c[i] if 0 <= i < len(self.c) else F(0)

    def __add__(self, o):
        if not isinstance(o, S):
            o = S.const(o)
        hi = min(self.hi, o.hi)
        if not self.c:
            return S(o.lo, o.c, hi)
        if not o.c:
            return S(self.lo, self.c, hi)
        lo = min(self.lo, o.lo)
        out = [F(0)] * (hi - lo + 1)
        for s in (self, o):
            for i, v in enumerate(s.c):
                p = s.lo + i
                if p <= hi:
                    out[p - lo] += v
        return S(lo, out, hi)

    __radd__ = __add__

    def __neg__(self):
        return S(self.lo, [-v for v in self.c], self.hi)

    def __sub__(self, o):
        return self + (-o)

    def __mul__(self, o):
        if not isinstance(o, S):
            return S(self.lo, [v * o for v in self.c], self.hi)
        if not self.c or not o.c:
            hi = min(self.hi + (o.lo if o.c else 10**6), o.hi + (self.lo if self.c else 10**6))
            return S(0, [], min(hi, TOP))
        hi = min(self.lo + o.hi, o.lo + self.hi, TOP)
        lo = self.lo + o.lo
        out = [F(0)] * max(0, hi - lo + 1)
        for i, a in enumerate(self.c):
            for j, b in enumerate(o.c):
                if lo + i + j <= hi:
                    out[i + j] += a * b
        return S(lo, out, hi)

    __rmul__ = __mul__

    def inv(self):
        assert self.c, "division by zero series"
        a0 = self.c[0]
        n = min(self.hi, TOP + 4) - self.lo  # relative precision (exact series capped)
        # 1/(a0 eps^lo (1 + r)) with r relative
        r = [v / a0 for v in self.c[1:]]
        out = [F(1)] + [F(0)] * n
        for k in range(1, n + 1):
            out[k] = -sum(r[j - 1] * out[k - j] for j in range(1, k + 1) if j - 1 < len(r))
        return S(-self.lo, [v / a0 for v in out], -self.lo + n)

    def __truediv__(self, o):
        if not isinstance(o, S):
            return self * (F(1) / F(o))
        return self * o.inv()

    def show(self, upto=None):
        upto = self.hi if upto is None else min(upto, self.hi)
        return {p: self.at(p) for p in range(self.lo, upto + 1)}


EPS = S(1, [F(1)], 10**6)  # exact eps


def lin(j, x):
    """The exact series j + x eps."""
    return S(0, [F(j), F(x)], 10**6)


# ------------------------------------------------- vacuum integrals (m,m,0) ---
def gamma_ratio_shift(n, x):
    """Gamma(n + x eps)/Gamma(1 + x eps) as an exact rational series."""
    out = S.const(1, 10**6)
    if n >= 1:
        for j in range(1, n):
            out = out * lin(j, x)
    else:
        for j in range(n, 1):
            out = out / lin(j, x)
    return out


def gamma_ratio(n1, n2, x):
    """Gamma(n1 + x eps)/Gamma(n2 + x eps)."""
    return gamma_ratio_shift(n1, x) / gamma_ratio_shift(n2, x)


def fact(n):
    out = 1
    for j in range(2, n + 1):
        out *= j
    return out


_JCACHE: dict = {}


def J(a, b, c):
    """Euclidean J(a,b,c)/Gamma(1+eps)^2 at m = 1 in d = 4 - 2 eps."""
    key = (a, b, c)
    if key in _JCACHE:
        return _JCACHE[key]
    if a <= 0 or b <= 0:
        r = S(0, [], TOP)  # scaleless after shifting: exactly zero
    else:
        # d = 4 - 2 eps: a+b+c-d = (a+b+c-4) + 2 eps ; a+b+2c-d = (a+b+2c-4) + 2eps
        r = gamma_ratio(a + b + c - 4, a + b + 2 * c - 4, 2)
        r = r * gamma_ratio_shift(a + c - 2, 1) * gamma_ratio_shift(b + c - 2, 1)
        # Gamma(d/2 - c)/Gamma(d/2) = Gamma(2-c - eps)/Gamma(2 - eps)
        r = r * gamma_ratio(2 - c, 2, -1)
        r = r * F(1, fact(a - 1) * fact(b - 1))
    _JCACHE[key] = r
    return r


def tadpole(n):
    """Euclidean one-loop tadpole int d^dk/pi^(d/2) 1/(k^2+1)^n, over Gamma(1+eps)."""
    if n <= 0:
        return S(0, [], TOP)
    return gamma_ratio_shift(n - 2, 1) * F(1, fact(n - 1))


# --------------------------------------------------------- Lorentz algebra ---
# A slot is ('i', name) for a Lorentz index or ('v', vec) for a momentum with
# vec = (c_l, c_k, c_q). A factor is a pair (slot, slot): g^{mn}, v^m or v.w.
BASIS = 3


def V(l=0, k=0, q=0):
    return ("v", (F(l), F(k), F(q)))


def I(name):
    return ("i", name)


def vadd(*vs):
    return ("v", tuple(sum((v[1][j] for v in vs), F(0)) for j in range(BASIS)))


def vscale(v, x):
    return ("v", tuple(c * x for c in v[1]))


_TRACE: dict = {}


def trace(slots):
    """d-dimensional trace of gamma(slot_1)...gamma(slot_n); Tr 1 = 4.
    Returns a list of (int coefficient, tuple of pairs)."""
    slots = tuple(slots)
    if slots in _TRACE:
        return _TRACE[slots]
    n = len(slots)
    if n % 2:
        out = []
    elif n == 0:
        out = [(4, ())]
    else:
        out = []
        first = slots[0]
        for j in range(1, n):
            sign = 1 if j % 2 == 1 else -1
            rest = slots[1:j] + slots[j + 1 :]
            for c, pairs in trace(rest):
                out.append((sign * c, ((first, slots[j]),) + pairs))
    _TRACE[slots] = out
    return out


# Coefficient polynomials in (d, eta): dict {(pd, pe): Fraction}
def padd(a, b):
    out = dict(a)
    for k, v in b.items():
        out[k] = out.get(k, F(0)) + v
        if out[k] == 0:
            del out[k]
    return out


def pmul(a, b):
    out: dict = {}
    for (d1, e1), v1 in a.items():
        for (d2, e2), v2 in b.items():
            k = (d1 + d2, e1 + e2)
            out[k] = out.get(k, F(0)) + v1 * v2
    return {k: v for k, v in out.items() if v != 0}


ONE = {(0, 0): F(1)}
DIM = {(1, 0): F(1)}
ETA = {(0, 1): F(1)}

# scalar-product monomials: exponents over (ll, lk, lq, kk, kq, qq)
SP_INDEX = {(0, 0): 0, (0, 1): 1, (0, 2): 2, (1, 1): 3, (1, 2): 4, (2, 2): 5}


def sp_of(v, w):
    """v.w as {mono: Fraction}."""
    out: dict = {}
    for i in range(BASIS):
        for j in range(BASIS):
            x = v[1][i] * w[1][j]
            if x == 0:
                continue
            k = SP_INDEX[(min(i, j), max(i, j))]
            mono = tuple(1 if t == k else 0 for t in range(6))
            out[mono] = out.get(mono, F(0)) + x
    return out


def contract(pairs):
    """Contract all repeated indices. Returns (power of d, list of (v, w) dot products)."""
    pairs = list(pairs)
    dpow = 0
    changed = True
    while changed:
        changed = False
        # self-contraction g^{mu}_{mu}
        for t, (x, y) in enumerate(pairs):
            if x[0] == "i" and y[0] == "i" and x[1] == y[1]:
                pairs.pop(t)
                dpow += 1
                changed = True
                break
        if changed:
            continue
        seen = {}
        for t, (x, y) in enumerate(pairs):
            for side, s in ((0, x), (1, y)):
                if s[0] != "i":
                    continue
                if s[1] in seen and seen[s[1]][0] != t:
                    t0, side0 = seen[s[1]]
                    p0, p1 = pairs[t0], pairs[t]
                    other0 = p0[1 - side0]
                    other1 = p1[1 - side]
                    for idx in sorted((t0, t), reverse=True):
                        pairs.pop(idx)
                    pairs.append((other0, other1))
                    changed = True
                    break
                seen[s[1]] = (t, side)
            if changed:
                break
    for x, y in pairs:
        if x[0] == "i" or y[0] == "i":
            raise ValueError(f"free index left: {pairs}")
    return dpow, pairs


def scalar_of_pairs(pairs):
    """Product of dot products as {mono: Fraction}."""
    out = {tuple([0] * 6): F(1)}
    for v, w in pairs:
        sp = sp_of(v, w)
        new: dict = {}
        for m1, c1 in out.items():
            for m2, c2 in sp.items():
                m = tuple(a + b for a, b in zip(m1, m2))
                new[m] = new.get(m, F(0)) + c1 * c2
        out = {k: c for k, c in new.items() if c != 0}
    return out


# A tensor expression: list of (coefpoly, tuple of pairs)
def tmul(a, b):
    return [(pmul(c1, c2), p1 + p2) for c1, p1 in a for c2, p2 in b]


def tensor_to_scalar(expr):
    """Contract every term; return {mono: coefpoly}."""
    out: dict = {}
    for coef, pairs in expr:
        dpow, rest = contract(pairs)
        c = pmul(coef, {(dpow, 0): F(1)}) if dpow else coef
        for mono, x in scalar_of_pairs(rest).items():
            out[mono] = padd(out.get(mono, {}), {k: v * x for k, v in c.items()})
    return {k: v for k, v in out.items() if v}


# Building blocks -----------------------------------------------------------
def quark_prop(p):
    """Numerator slots of (pslash + m), m = 1, as list of (coefpoly, [slots])."""
    return [(ONE, [p]), (ONE, [])]


def gluon_num(a, b, k):
    """Numerator of the gluon propagator times (k^2)^2: g^{ab} k^2 - eta k^a k^b
    (denominator (k^2)^2 accounted for by the caller)."""
    return [(ONE, ((I(a), I(b)), (k, k))), ({(0, 1): F(-1)}, ((k, I(a)), (k, I(b))))]


def three_gluon(i1, p1, i2, p2, i3, p3):
    """Lorentz part of the P&S 3g vertex g f^{a1 a2 a3}[...] (all p incoming)."""
    return [
        (ONE, ((I(i1), I(i2)), (vadd(p1, vscale(p2, -1)), I(i3)))),
        (ONE, ((I(i2), I(i3)), (vadd(p2, vscale(p3, -1)), I(i1)))),
        (ONE, ((I(i3), I(i1)), (vadd(p3, vscale(p1, -1)), I(i2)))),
    ]


def fermion_loop(vertices, props):
    """Dirac trace of a closed loop read against the fermion flow.
    vertices: list of index names in chain order; props: momentum slots, where
    props[j] sits right after vertices[j] in the chain. Returns tensor expr."""
    choices = [quark_prop(p) for p in props]
    out = []
    for combo in itertools.product(*choices):
        slots = []
        coef = ONE
        for vtx, (c, s) in zip(vertices, combo):
            slots.append(I(vtx))
            slots.extend(s)
            coef = pmul(coef, c)
        for c, pairs in trace(slots):
            out.append(({k: v * c for k, v in coef.items()}, pairs))
    return out


# --------------------------------------------------------------- colour ---
def su_n(n):
    """Generalised Gell-Mann generators normalised Tr(t^a t^b) = delta/2."""
    import cmath  # noqa: F401
    gens = []
    for j in range(n):
        for k in range(j + 1, n):
            m = [[0j] * n for _ in range(n)]
            m[j][k] = m[k][j] = 0.5
            gens.append(m)
            m = [[0j] * n for _ in range(n)]
            m[j][k] = -0.5j
            m[k][j] = 0.5j
            gens.append(m)
    for l in range(1, n):
        m = [[0j] * n for _ in range(n)]
        norm = (2 * l * (l + 1)) ** -0.5
        for j in range(l):
            m[j][j] = norm
        m[l][l] = -l * norm
        gens.append(m)
    return gens


def mm(a, b):
    n = len(a)
    return [[sum(a[i][k] * b[k][j] for k in range(n)) for j in range(n)] for i in range(n)]


def tr(m):
    return sum(m[i][i] for i in range(len(m)))


class Colour:
    def __init__(self, n):
        self.n = n
        self.t = su_n(n)
        self.na = len(self.t)
        na = self.na
        self.f = [[[0.0] * na for _ in range(na)] for _ in range(na)]
        for a in range(na):
            for b in range(na):
                comm = [[x - y for x, y in zip(r1, r2)] for r1, r2 in zip(mm(self.t[a], self.t[b]), mm(self.t[b], self.t[a]))]
                for c in range(na):
                    # [t^a, t^b] = i f^{abc} t^c  =>  f^{abc} = -2i Tr([t^a,t^b] t^c)
                    self.f[a][b][c] = (-2j * tr(mm(comm, self.t[c]))).real

    def trace(self, idx):
        m = self.t[idx[0]]
        for i in idx[1:]:
            m = mm(m, self.t[i])
        return tr(m)


def colour_decompose(fn):
    """fn(Colour) -> complex factor for external a = b = 0. Returns exact
    (x, y) with value = x CF TF + y CA TF, checked on SU(4)."""
    vals = {}
    for n in (2, 3, 4):
        vals[n] = fn(Colour(n))
    cf = lambda n: F(n * n - 1, 2 * n)  # noqa: E731
    # solve x cf/2 + y n/2 = v for n=2,3 (real and imaginary separately)
    out = []
    for part in ("real", "imag"):
        v2, v3, v4 = (getattr(vals[n], part) for n in (2, 3, 4))
        a11, a12, a21, a22 = float(cf(2)) / 2, 1.0, float(cf(3)) / 2, 1.5
        det = a11 * a22 - a12 * a21
        x = (v2 * a22 - a12 * v3) / det
        y = (a11 * v3 - a21 * v2) / det
        xf, yf = F(x).limit_denominator(64), F(y).limit_denominator(64)
        pred4 = float(xf * cf(4) / 2 + yf * 2)
        assert abs(pred4 - v4) < 1e-9, (fn, vals, xf, yf)
        assert abs(float(xf) - x) < 1e-9 and abs(float(yf) - y) < 1e-9
        out.append((xf, yf))
    return out  # [(x_re, y_re), (x_im, y_im)]


# ------------------------------------------------------------- diagrams ---
q = V(q=1)
l = V(l=1)
k = V(k=1)
zero = V()


def sym(*vs):
    return vadd(*vs)


class Diagram:
    """One diagram: factor i^ipow * rational * colour, tensor numerator with
    external indices mu (gluon a) and nu (gluon b), denominators."""

    def __init__(self, name, ipow, rational, colour, numerator, dens, topo):
        self.name = name
        self.ipow = ipow  # power of i from vertices, propagators, measure
        self.rational = F(rational)
        self.colour = colour  # function Colour -> complex
        self.numerator = numerator  # tensor expression with free mu, nu
        self.dens = dens  # list of (vec slot, massive)
        self.topo = topo  # (v1 massive, v2 massive) at q=0, v3 = v1-v2 massless


def build_diagrams():
    D = []
    # F1a: self-energy insertion on the line A -> B.
    num = fermion_loop(["mu", "nu", "be", "al"], [l, sym(l, q), sym(l, q, vscale(k, -1)), sym(l, q)])
    num = tmul(num, gluon_num("al", "be", k))
    D.append(
        Diagram(
            "F1a", 4 + 4 + 3 + 2, -1,
            lambda C: sum(C.trace([0, 0, c, c]) for c in range(C.na)),
            num,
            [(l, True), (sym(l, q), True), (sym(l, q, vscale(k, -1)), True), (sym(l, q), True), (k, False), (k, False)],
            (l, sym(l, vscale(k, -1))),
        )
    )
    # F1b: self-energy insertion on the line B -> A.
    num = fermion_loop(["mu", "be", "al", "nu"], [l, sym(l, vscale(k, -1)), l, sym(l, q)])
    num = tmul(num, gluon_num("al", "be", k))
    D.append(
        Diagram(
            "F1b", 4 + 4 + 3 + 2, -1,
            lambda C: sum(C.trace([0, c, c, 0]) for c in range(C.na)),
            num,
            [(l, True), (sym(l, vscale(k, -1)), True), (l, True), (sym(l, q), True), (k, False), (k, False)],
            (l, sym(l, vscale(k, -1))),
        )
    )
    # F2: vertex correction across the loop (gluon l-k between C and D).
    g = sym(l, vscale(k, -1))
    num = fermion_loop(["mu", "be", "nu", "al"], [l, k, sym(k, q), sym(l, q)])
    num = tmul(num, gluon_num("al", "be", g))
    D.append(
        Diagram(
            "F2", 4 + 4 + 3 + 2, -1,
            lambda C: sum(C.trace([0, c, 0, c]) for c in range(C.na)),
            num,
            [(l, True), (k, True), (sym(k, q), True), (sym(l, q), True), (g, False), (g, False)],
            (l, k),
        )
    )
    # G1a: gluon a on the top loop, gluon b at a 3g vertex.
    qk = sym(q, vscale(k, -1))
    num = fermion_loop(["mu", "be", "al"], [l, sym(l, q, vscale(k, -1)), sym(l, q)])
    num = tmul(num, gluon_num("al", "al2", k))
    num = tmul(num, gluon_num("be", "be2", qk))
    num = tmul(num, three_gluon("nu", vscale(q, -1), "al2", k, "be2", qk))
    D.append(
        Diagram(
            "G1a", 3 + 3 + 6 + 2, -1,
            # chain T(A) T(D) T(C) = t^a t^d t^c, vertex f^{b c d}
            lambda C: sum(C.trace([0, d_, c]) * C.f[0][c][d_] for c in range(C.na) for d_ in range(C.na)),
            num,
            [(l, True), (sym(l, q, vscale(k, -1)), True), (sym(l, q), True), (k, False), (k, False), (qk, False), (qk, False)],
            (l, sym(l, vscale(k, -1))),
        )
    )
    # G1b: gluon b on the top loop, gluon a at a 3g vertex.
    num = fermion_loop(["nu", "be", "al"], [sym(l, q), sym(l, k), l])
    num = tmul(num, gluon_num("al", "al2", k))
    num = tmul(num, gluon_num("be", "be2", qk))
    num = tmul(num, three_gluon("mu", q, "al2", vscale(k, -1), "be2", vscale(qk, -1)))
    D.append(
        Diagram(
            "G1b", 3 + 3 + 6 + 2, -1,
            lambda C: sum(C.trace([0, d_, c]) * C.f[0][c][d_] for c in range(C.na) for d_ in range(C.na)),
            num,
            [(sym(l, q), True), (sym(l, k), True), (l, True), (k, False), (k, False), (qk, False), (qk, False)],
            (l, sym(l, k)),
        )
    )
    # G2: gluon bubble with the top loop inserted on one internal gluon line.
    kq = sym(k, q)
    num = fermion_loop(["r1", "r2"], [l, sym(l, k)])
    num = tmul(num, gluon_num("al", "be", kq))  # line 1, V1(al) - V2(be)
    num = tmul(num, gluon_num("ga", "r1", k))  # line 2a, V2(ga) - X1(r1)
    num = tmul(num, gluon_num("r2", "de", k))  # line 2b, X2(r2) - V1(de)
    num = tmul(num, three_gluon("mu", q, "al", vscale(kq, -1), "de", k))
    num = tmul(num, three_gluon("nu", vscale(q, -1), "be", kq, "ga", vscale(k, -1)))
    D.append(
        Diagram(
            "G2", 2 + 2 + 9 + 2, -1,
            # V1: f^{a c1 c3}, V2: f^{b c1 c2}, top loop Tr(t^{c2} t^{c3})
            lambda C: sum(
                C.f[0][c1][c3] * C.f[0][c1][c2] * C.trace([c2, c3])
                for c1 in range(C.na) for c2 in range(C.na) for c3 in range(C.na)
            ),
            num,
            [(l, True), (sym(l, k), True)] + [(kq, False)] * 2 + [(k, False)] * 4,
            (l, sym(l, k)),
        )
    )
    # G3: 4g tadpole with the top loop inserted (symmetry factor 1/2). The
    # vertex has three colour structures; each is its own diagram piece.
    top = fermion_loop(["r1", "r2"], [l, sym(l, k)])
    top = tmul(top, gluon_num("ga", "r1", k))
    top = tmul(top, gluon_num("r2", "de", k))
    # legs (a,mu),(b,nu),(c,ga),(d,de); P&S: -i g^2 [ f^{abe}f^{cde}(g^{mu ga} g^{nu de} - g^{mu de} g^{nu ga})
    #   + f^{ace}f^{bde}(g^{mu nu} g^{ga de} - g^{mu de} g^{nu ga}) + f^{ade}f^{bce}(g^{mu nu} g^{ga de} - g^{mu ga} g^{nu de}) ]
    def gg(a_, b_, c_, d_):
        return ((I(a_), I(b_)), (I(c_), I(d_)))

    structures = [
        ([(ONE, gg("mu", "ga", "nu", "de")), ({(0, 0): F(-1)}, gg("mu", "de", "nu", "ga"))],
         lambda C, c, d_: sum(C.f[0][0][e] * C.f[c][d_][e] for e in range(C.na))),
        ([(ONE, gg("mu", "nu", "ga", "de")), ({(0, 0): F(-1)}, gg("mu", "de", "nu", "ga"))],
         lambda C, c, d_: sum(C.f[0][c][e] * C.f[0][d_][e] for e in range(C.na))),
        ([(ONE, gg("mu", "nu", "ga", "de")), ({(0, 0): F(-1)}, gg("mu", "ga", "nu", "de"))],
         lambda C, c, d_: sum(C.f[0][d_][e] * C.f[0][c][e] for e in range(C.na))),
    ]
    for j, (lor, col) in enumerate(structures):
        # top loop chain T(X1) T(X2), gluon c enters X1 (index ga side), d at X2.
        D.append(
            Diagram(
                f"G3.{j}", 2 + 2 + 6 + 3 + 2, F(-1, 2),
                (lambda col_: lambda C: sum(col_(C, c, d_) * C.trace([c, d_]) for c in range(C.na) for d_ in range(C.na)))(col),
                tmul(top, lor),
                [(l, True), (sym(l, k), True)] + [(k, False)] * 4,
                (l, sym(l, k)),
            )
        )
    return D


# ------------------------------------------------------- evaluation steps ---
def line_key(v, massive):
    c = v[1]
    # normalise overall sign at q = 0
    c0 = (c[0], c[1])
    if c0 < (0, 0) or (c0[0] == 0 and c0[1] < 0) or (c0[0] < 0):
        c0 = (-c0[0], -c0[1])
    return (c0, massive)


def expand_denominators(dens, order):
    """Product of 1/((p0 + alpha q)^2 - m^2) expanded to `order` in q.
    Returns list of (scalar numerator {mono: F}, {line_key: power})."""
    terms = [({tuple([0] * 6): F(1)}, {})]
    for v, massive in dens:
        p0 = ("v", (v[1][0], v[1][1], F(0)))
        alpha = v[1][2]
        key = line_key(v, massive)
        # 1/(D0 + X), X = 2 alpha p0.q + alpha^2 q^2: sum_j (-X)^j / D0^(j+1)
        X = {}
        if alpha != 0:
            for mono, c in sp_of(p0, q).items():
                X[mono] = X.get(mono, F(0)) + 2 * alpha * c
            for mono, c in sp_of(q, q).items():
                X[mono] = X.get(mono, F(0)) + alpha * alpha * c
        series = [({tuple([0] * 6): F(1)}, 1)]
        Xj = {tuple([0] * 6): F(1)}
        for j in range(1, order + 1 if alpha != 0 else 1):
            new = {}
            for m1, c1 in Xj.items():
                for m2, c2 in X.items():
                    m = tuple(a + b for a, b in zip(m1, m2))
                    new[m] = new.get(m, F(0)) - c1 * c2
            Xj = new
            series.append((dict(Xj), j + 1))
        out = []
        for num, powers in terms:
            for snum, p in series:
                prod = {}
                for m1, c1 in num.items():
                    for m2, c2 in snum.items():
                        m = tuple(a + b for a, b in zip(m1, m2))
                        if qdeg(m) <= order:
                            prod[m] = prod.get(m, F(0)) + c1 * c2
                if prod:
                    pw = dict(powers)
                    pw[key] = pw.get(key, 0) + p
                    out.append((prod, pw))
        terms = out
    return terms


def qdeg(m):
    return m[2] + m[4] + 2 * m[5]


def d_series():
    return S(0, [F(4), F(-2)], 10**6)


def poly_to_series(cp):
    """{(pd,pe): F} -> {pe: S}."""
    out = {}
    dd = d_series()
    for (pd, pe), v in cp.items():
        s = S.const(v, 10**6)
        for _ in range(pd):
            s = s * dd
        out[pe] = out.get(pe, S(0, [], 10**6)) + s
    return out


def pairings(items):
    if not items:
        yield []
        return
    a = items[0]
    for j in range(1, len(items)):
        rest = items[1:j] + items[j + 1 :]
        for p in pairings(rest):
            yield [(a, items[j])] + p


def average_q(mono):
    """Replace the q-direction dependence of a monomial by its angular average.
    Returns (power of q^2, {mono without q: F}, n) where the 1/prod(d+2j)
    factor for n directional q's is returned via n."""
    nl, nk = mono[2], mono[4]
    n = nl + nk
    if n % 2:
        return None
    vecs = ["l"] * nl + ["k"] * nk
    acc = {}
    for p in pairings(vecs):
        e = [0, 0, 0]  # ll, lk, kk
        for a, b in p:
            if a == b == "l":
                e[0] += 1
            elif a == b == "k":
                e[2] += 1
            else:
                e[1] += 1
        key = tuple(e)
        acc[key] = acc.get(key, 0) + 1
    base = (mono[0], mono[1], mono[3])
    out = {}
    for (a, b, c), cnt in acc.items():
        m = (base[0] + a, base[1] + b, base[2] + c)
        out[m] = out.get(m, F(0)) + cnt
    return mono[5] + n // 2, out, n


def topo_reduction(topo):
    """For v1 = a l + b k, v2 = c l + e k return functions expressing ll, lk, kk
    through P1 = v1^2, P2 = v2^2, P3 = (v1 - v2)^2 as linear forms."""
    v1, v2 = topo
    a, b = v1[1][0], v1[1][1]
    c, e = v2[1][0], v2[1][1]
    det = a * e - b * c
    assert det != 0
    # l = (e v1 - b v2)/det ; k = (-c v1 + a v2)/det
    L = (e / det, -b / det)
    K = (-c / det, a / det)

    def dot(X, Y):
        # X.Y with X = x1 v1 + x2 v2 : v1v1 = P1, v2v2 = P2, v1v2 = (P1+P2-P3)/2
        x1, x2 = X
        y1, y2 = Y
        cross = x1 * y2 + x2 * y1
        return (x1 * y1 + cross / 2, x2 * y2 + cross / 2, -cross / 2)  # coefficients of P1,P2,P3

    return dot(L, L), dot(L, K), dot(K, K)


def check_lines(dens, topo):
    v1, v2 = topo
    v3 = vadd(v1, vscale(v2, -1))
    keys = {line_key(v1, True): 0, line_key(v2, True): 1, line_key(v3, False): 2}
    for v, massive in dens:
        assert line_key(v, massive) in keys, (v, massive, keys)
    return keys


def poly_power(lin_form, n):
    """(c1 P1 + c2 P2 + c3 P3)^n as {(e1,e2,e3): F} with P1 = D1+1, P2 = D2+1, P3 = D3."""
    # substitute P1 = D1 + 1, P2 = D2 + 1
    c1, c2, c3 = lin_form
    base = {(1, 0, 0): c1, (0, 1, 0): c2, (0, 0, 1): c3, (0, 0, 0): c1 + c2}
    base = {k_: v for k_, v in base.items() if v != 0}
    out = {(0, 0, 0): F(1)}
    for _ in range(n):
        new = {}
        for m1, x in out.items():
            for m2, y in base.items():
                m = tuple(i + j for i, j in zip(m1, m2))
                new[m] = new.get(m, F(0)) + x * y
        out = new
    return out


def integrate_diagram(diag, contraction, qorder):
    """Return {eta power: S} for the coefficient of (q^2)^(qorder/2) of the
    contracted diagram, excluding the overall i-power/rational/colour."""
    t0 = time.time()
    if contraction == "g":
        ext = [(ONE, ((I("mu"), I("nu")),))]
    else:  # q_mu q_nu
        ext = [(ONE, ((q, I("mu")), (q, I("nu"))))]
    scalar = tensor_to_scalar(tmul(diag.numerator, ext))
    keys = check_lines(diag.dens, diag.topo)
    den_terms = expand_denominators(diag.dens, qorder)
    reds = topo_reduction(diag.topo)
    # collect: {(n1,n2,n3, n_dir, qq power): {(ll,lk,kk): coefpoly}}
    acc: dict = {}
    for mono, cp in scalar.items():
        for dnum, powers in den_terms:
            for m2, x in dnum.items():
                m = tuple(a + b for a, b in zip(mono, m2))
                if qdeg(m) != qorder:
                    continue
                avg = average_q(m)
                if avg is None:
                    continue
                qq, rest, ndir = avg
                n = [0, 0, 0]
                for key, pw in powers.items():
                    n[keys[key]] += pw
                for r, cnt in rest.items():
                    bucket = acc.setdefault((tuple(n), ndir), {})
                    cc = {kk_: v * x * cnt for kk_, v in cp.items()}
                    bucket[r] = padd(bucket.get(r, {}), cc)
    result: dict = {}
    for (n, ndir), bucket in acc.items():
        # angular factor 1/(d (d+2) ... (d + ndir - 2))
        ang = S.const(1, 10**6)
        for j in range(ndir // 2):
            ang = ang / (d_series() + S.const(2 * j, 10**6))
        for (ell, lk_, kk_), cp in bucket.items():
            # numerator polynomial in D1, D2, D3
            numpoly = {(0, 0, 0): F(1)}
            for form, power in ((reds[0], ell), (reds[1], lk_), (reds[2], kk_)):
                if power == 0:
                    continue
                pp = poly_power(form, power)
                new = {}
                for m1, x1 in numpoly.items():
                    for m2, x2 in pp.items():
                        m = tuple(a + b for a, b in zip(m1, m2))
                        new[m] = new.get(m, F(0)) + x1 * x2
                numpoly = new
            ints = S(0, [], TOP)
            for (e1, e2, e3), x in numpoly.items():
                if x == 0:
                    continue
                a_, b_, c_ = n[0] - e1, n[1] - e2, n[2] - e3
                # Minkowski: each (p^2 - m^2) = -(Euclidean), so J_M = (-1)^(a+b+c) J_E
                sign = -1 if (a_ + b_ + c_) % 2 else 1
                ints = ints + J(a_, b_, c_) * (x * sign)
            if not ints.c:
                continue
            for pe, s in poly_to_series(cp).items():
                result[pe] = result.get(pe, S(0, [], TOP)) + s * ang * ints
    return result, time.time() - t0


def diagram_prefactor(diag):
    """i^ipow * rational, as (re, im) Fractions, combined with exact colour."""
    ip = diag.ipow % 4
    unit = {0: (1, 0), 1: (0, 1), 2: (-1, 0), 3: (0, -1)}[ip]
    (xr, yr), (xi, yi) = colour_decompose(diag.colour)
    # colour = (xr CF + yr CA) TF + i (xi CF + yi CA) TF
    # prefactor = unit * colour * rational; iPi = sum => Pi = sum / i
    re_c = (xr, yr)
    im_c = (xi, yi)
    # (u_r + i u_i)(c_r + i c_i) = (u_r c_r - u_i c_i) + i (u_r c_i + u_i c_r)
    ur, ui = unit
    tot_re = tuple(ur * a - ui * b for a, b in zip(re_c, im_c))
    tot_im = tuple(ur * b + ui * a for a, b in zip(re_c, im_c))
    # divide by i: (re + i im)/i = im - i re
    pi_re = tuple(x * diag.rational for x in tot_im)
    pi_im = tuple(-x * diag.rational for x in tot_re)
    return pi_re, pi_im  # coefficients of (CF TF, CA TF)


def one_loop_pi0():
    """Pi^(1)(0) from the top bubble with the same machinery, exact."""
    num = fermion_loop(["mu", "nu"], [l, sym(l, q)])
    results = {}
    for contraction, qorder in (("g", 2), ("g", 0), ("q", 4)):
        ext = [(ONE, ((I("mu"), I("nu")),))] if contraction == "g" else [(ONE, ((q, I("mu")), (q, I("nu"))))]
        scalar = tensor_to_scalar(tmul(num, ext))
        den_terms = expand_denominators([(l, True), (sym(l, q), True)], qorder)
        tot = S(0, [], TOP)
        for mono, cp in scalar.items():
            for dnum, powers in den_terms:
                for m2, x in dnum.items():
                    m = tuple(a + b for a, b in zip(mono, m2))
                    if qdeg(m) != qorder:
                        continue
                    qq, rest, ndir = average_q(m)
                    ang = S.const(1, 10**6)
                    for j in range(ndir // 2):
                        ang = ang / (d_series() + S.const(2 * j, 10**6))
                    npow = sum(powers.values())
                    for (ell, lk_, kk_), cnt in rest.items():
                        assert lk_ == 0 and kk_ == 0
                        # l^2 = D + 1 ; Minkowski tadpole: (-1)^n Euclidean
                        acc = S(0, [], TOP)
                        for j in range(ell + 1):
                            binom = fact(ell) // (fact(j) * fact(ell - j))
                            nn = npow - j
                            sign = -1 if nn % 2 else 1
                            acc = acc + tadpole(nn) * (binom * sign)
                        s = poly_to_series(cp)[0]
                        tot = tot + s * ang * acc * (x * cnt)
        results[(contraction, qorder)] = tot
    # factors: vertices i^2, props i^2, fermion -1, measure i, colour TF: i^5 = i
    # iPi = i * (-1) * TF * integral => Pi = -TF * integral
    pi2 = results[("g", 2)] / (d_series() - S.const(1, 10**6))
    return {"Pi0_over_TF": pi2 * F(-1), "g_q0": results[("g", 0)], "qq_q4": results[("q", 4)]}


def main():
    t_start = time.time()
    out = {"conventions": __doc__.strip().splitlines()[0]}
    one = one_loop_pi0()
    # expected: Pi1(0) = -(4/3) TF a0 A / eps
    pi1 = one["Pi0_over_TF"]
    expect1 = S(-1, [F(-4, 3)], 10**6)
    diff1 = pi1 - expect1
    assert all(diff1.at(p) == 0 for p in range(-1, 7)), pi1.show(6)
    assert all(one["g_q0"].at(p) == 0 for p in range(-2, 7))
    assert all(one["qq_q4"].at(p) == 0 for p in range(-2, 7))
    out["one_loop"] = "Pi1(0)/(TF a0 A) = -4/(3 eps) exactly; g-trace O(q^0) and qq O(q^4) vanish"

    diags = build_diagrams()
    per = {}
    totals = {}
    for contraction, qorder in (("g", 2), ("g", 0), ("q", 4)):
        tot = {}
        for dg in diags:
            res, dt = integrate_diagram(dg, contraction, qorder)
            pre_re, pre_im = diagram_prefactor(dg)
            assert pre_im == (0, 0) or all(not s.c for s in res.values()), (dg.name, pre_im)
            for pe, s in res.items():
                for ci, cname in enumerate(("CF", "CA")):
                    if pre_re[ci] == 0:
                        continue
                    key = (cname, pe)
                    val = s * pre_re[ci]
                    tot[key] = tot.get(key, S(0, [], TOP)) + val
                    if contraction == "g" and qorder == 2:
                        per[(dg.name, cname, pe)] = val
            print(f"  {contraction}{qorder} {dg.name}: {dt:.2f}s", file=sys.stderr)
        totals[(contraction, qorder)] = tot
    # transversality and Pi(0) = 0 checks per colour and eta power
    checks = {}
    for key in ("g0", "q4"):
        contraction, qorder = key[0], int(key[1])
        for (cname, pe), s in totals[(contraction, qorder)].items():
            nz = [p for p in range(s.lo, 7) if s.at(p) != 0]
            checks[f"{key}:{cname}:eta^{pe}"] = "zero through eps^6" if not nz else f"NONZERO {s.show(6)}"
    out["gauge_invariance_checks"] = checks
    pi2 = {}
    for (cname, pe), s in totals[("g", 2)].items():
        pi2[(cname, pe)] = s / (d_series() - S.const(1, 10**6))
    # mass counterterm: delta1 D Pi1 with D Pi1 = -2 eps Pi1, delta1 = -CF A (3-2e)/(e(1-2e))
    delta1 = S.const(-3, 10**6) + EPS * 2
    delta1 = delta1 / (EPS * lin(1, -2))  # -(3-2e)/(e(1-2e)) per CF A
    mass_ct = delta1 * (EPS * -2) * pi1  # per CF TF A^2
    z3_cf = pi2.get(("CF", 0), S(0, [], TOP)) + mass_ct
    z3_ca = pi2.get(("CA", 0), S(0, [], TOP))
    gauge = {}
    for (cname, pe), s in pi2.items():
        if pe > 0:
            nz = [p for p in range(s.lo, 7) if s.at(p) != 0]
            gauge[f"{cname}:eta^{pe}"] = "zero through eps^6" if not nz else f"NONZERO {s.show(6)}"
    out["xi_independence"] = gauge
    # Czakon-Mitov-Moch arXiv:0707.4139 eq. (22): per (alpha/2pi)^2 (A)^2 nh TF,
    #   CF (4e^3-7e-1)/(e(4e^3-8e^2-e+2)), CA (-4e^5+15e^3+e^2-11e-3)/(2e^2(4e^4-4e^3-13e^2+7e+6)).
    # In a0 = alpha/(4pi): (alpha/2pi)^2 = 4 a0^2.
    def poly(cs):
        return S(0, [F(c) for c in cs], 10**6)

    cmm_cf = poly([-1, -7, 0, 4]) / (EPS * poly([2, -1, -8, 4])) * 4
    cmm_ca = poly([-3, -11, 1, 15, 0, -4]) / (EPS * EPS * poly([6, 7, -13, -4, 4]) * 2) * 4
    cmp = {}
    for name, mine, ref in (("CF", z3_cf, cmm_cf), ("CA", z3_ca, cmm_ca)):
        d = mine - ref
        last = min(mine.hi, ref.hi, 7)
        bad = [p for p in range(-2, last + 1) if d.at(p) != 0]
        cmp[name] = {"orders_compared": [-2, last], "exact_match": not bad, "mismatch_orders": bad}
    out["cmm_eq22_comparison"] = cmp
    fmt = lambda s, n=6: {str(p): str(s.at(p)) for p in range(s.lo, n + 1)}  # noqa: E731
    out["Z3_two_loop_bare_a0_pole_mass_per_TF_A2"] = {
        "CF": fmt(z3_cf),
        "CA": fmt(z3_ca),
        "CF_without_mass_counterterm": fmt(pi2.get(("CF", 0), S(0, [], TOP))),
        "CF_mass_counterterm_delta1_DPi1": fmt(mass_ct),
    }
    out["per_diagram_Pi2_feynman_gauge"] = {
        f"{n}:{c}": fmt(v / (d_series() - S.const(1, 10**6)), 1) for (n, c, pe), v in per.items() if pe == 0
    }
    out["seconds"] = round(time.time() - t_start, 2)
    text = json.dumps(out, indent=1)
    print(text)
    if "--json" in sys.argv:
        with open(sys.argv[sys.argv.index("--json") + 1], "w") as fh:
            fh.write(text + "\n")
    ok = all(v["exact_match"] for v in cmp.values())
    ok &= all(v.startswith("zero") for v in checks.values()) and all(v.startswith("zero") for v in gauge.values())
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
