"""Exact derivation of the integrated four-gluon contact vertex (standard library, exact rationals).

One-loop correction of a ggg vertex by a gluon bubble between a gggg and a ggg vertex.  Legs (a, mu, k_a) and
(b, nu, k_b) on the gggg vertex, leg (c, rho, k_c = Q) on the ggg vertex, all momenta incoming; internal gluons
e (alpha, l: ggg -> gggg) and f (beta, Q - l); Feynman gauge; symmetry factor 1/2 (the two internal gluons join the
same two vertices).  With Peskin-Schroeder rules (ggg: g f^{abc}[...], gggg: -i g^2 [f f (g g - g g) x 3], gluon
propagator -i g/k^2):

  i M-piece = (1/2) int d^Dl/(2pi)^D  V4^{abef}_{mu nu alpha beta} (-i/l^2) (-i/(Q-l)^2) V3^{cef}_{rho alpha beta}(Q, -l, l-Q)

V4 has no momentum and V3 is linear in l, so int l^alpha /(l^2 (l-Q)^2) = (Q^alpha/2) I2(Q^2) reduces the integrand
numerator to its value at l = Q/2.  Contracted in d = 4..8 dimensions with explicit components and exact rationals
(every term is at most linear in d), the three gggg colour structures give Lorentz coefficients (2, 1, -1) of
X_{mu nu rho} = g_{mu rho} Q_nu - g_{nu rho} Q_mu times 3/2, and nothing along g_{mu nu} Q_rho.  Exact colour
contractions f f f -> f (SU(2) with f = epsilon; SU(3) in Q(sqrt 3)) give (N, N/2, -N/2).  So

  numerator = (3/2) [2 N + N/2 + N/2] f^{abc} X = (9 N / 2) f^{abc} X,
  Gamma^{abc}_{mu nu rho} = (1/2) (-i) (-1) (9N/2) (i/16pi^2) I2 f X = -(9 N/4)/(16 pi^2) I2(Q^2) f^{abc} X,

the factor (i/16pi^2) converting int d^Dl/(2pi)^D to the raw per-loop measure.  Gamma enters i M exactly where the
tree factor f^{abc} V_{mu nu rho} enters.
"""
import random
from fractions import Fraction as Fr
from itertools import permutations, product


def metric(d):
    return [1] + [-1] * (d - 1)


def lorentz_terms(d, Q):
    g = metric(d)
    Ql = [Fr(g[i]) * Q[i] for i in range(d)]
    kc, ke, kf = Ql, [-x / 2 for x in Ql], [-x / 2 for x in Ql]

    def V3(r, a, b):     # g_{rho a}(k_c - k_e)_b + g_{a b}(k_e - k_f)_rho + g_{b rho}(k_f - k_c)_a, lower indices
        v = Fr(0)
        if r == a:
            v += g[r] * (kc[b] - ke[b])
        if a == b:
            v += g[a] * (ke[r] - kf[r])
        if b == r:
            v += g[b] * (kf[a] - kc[a])
        return v

    def gg(x, y):
        return g[x] if x == y else 0
    structs = {1: lambda m, n, a, b: gg(m, a) * gg(n, b) - gg(m, b) * gg(n, a),   # f^{abx} f^{efx}
               2: lambda m, n, a, b: gg(m, n) * gg(a, b) - gg(m, b) * gg(a, n),   # f^{aex} f^{bfx}
               3: lambda m, n, a, b: gg(m, n) * gg(b, a) - gg(m, a) * gg(b, n)}   # f^{afx} f^{bex}
    out = {}
    for t, Sx in structs.items():
        T = {}
        for m, n, r in product(range(d), repeat=3):
            v = Fr(0)
            for a in range(d):
                for b in range(d):
                    s = Sx(m, n, a, b)
                    if s:
                        v += s * g[a] * g[b] * V3(r, a, b)
            T[(m, n, r)] = v
        out[t] = T
    X = {(m, n, r): gg(m, r) * Ql[n] - gg(n, r) * Ql[m] for m, n, r in product(range(d), repeat=3)}
    Y = {(m, n, r): gg(m, n) * Ql[r] for m, n, r in product(range(d), repeat=3)}
    return out, X, Y


def fit(T, X, Y):
    keys = list(T)
    xx = sum(T[k] * X[k] for k in keys)
    xy = sum(X[k] * Y[k] for k in keys)
    yy = sum(Y[k] * Y[k] for k in keys)
    xxn = sum(X[k] * X[k] for k in keys)
    ty = sum(T[k] * Y[k] for k in keys)
    det = xxn * yy - xy * xy
    x = (xx * yy - ty * xy) / det
    y = (ty * xxn - xx * xy) / det
    return x, y, all(T[k] == x * X[k] + y * Y[k] for k in keys)


# ------------------------------------------------------------------ exact colour: numbers a + b sqrt(3)
class Q3:
    __slots__ = ("a", "b")

    def __init__(self, a=0, b=0):
        self.a, self.b = Fr(a), Fr(b)

    def __add__(self, o):
        return Q3(self.a + o.a, self.b + o.b)

    def __mul__(self, o):
        return Q3(self.a * o.a + 3 * self.b * o.b, self.a * o.b + self.b * o.a)

    def __eq__(self, o):
        return self.a == o.a and self.b == o.b

    def iszero(self):
        return self.a == 0 and self.b == 0

    def div(self, o):  # exact division
        den = o.a * o.a - 3 * o.b * o.b
        return Q3((self.a * o.a - 3 * self.b * o.b) / den, (self.b * o.a - self.a * o.b) / den)


def structure_constants(N):
    if N == 2:
        base = {(0, 1, 2): Q3(1)}
    else:
        h, r = Fr(1, 2), Q3(0, Fr(1, 2))
        base = {(0, 1, 2): Q3(1), (0, 3, 6): Q3(h), (1, 3, 5): Q3(h), (1, 4, 6): Q3(h), (2, 3, 4): Q3(h),
                (0, 4, 5): Q3(-h), (2, 5, 6): Q3(-h), (3, 4, 7): r, (5, 6, 7): r}
    f = {}
    for idx, v in base.items():
        for p in permutations(range(3)):
            sg = 1
            for i in range(3):
                for j in range(i + 1, 3):
                    if p[i] > p[j]:
                        sg = -sg
            f[tuple(idx[k] for k in p)] = v * Q3(sg)
    return f, N * N - 1


def colour_terms(N):
    """f^{abx} f^{efx} f^{cef}, f^{aex} f^{bfx} f^{cef}, f^{afx} f^{bex} f^{cef} as exact multiples of f^{abc}."""
    f, n = structure_constants(N)
    F = lambda a, b, c: f.get((a, b, c), Q3())
    nz = list(f)
    out = {}
    for t in (1, 2, 3):
        tens = {}
        for (c, e, ff), v in f.items():          # f^{cef}
            for a in range(n):
                for b in range(n):
                    s = Q3()
                    for x in range(n):
                        if t == 1:
                            s = s + F(a, b, x) * F(e, ff, x)
                        elif t == 2:
                            s = s + F(a, e, x) * F(b, ff, x)
                        else:
                            s = s + F(a, ff, x) * F(b, e, x)
                    if not s.iszero():
                        key = (a, b, c)
                        tens[key] = tens.get(key, Q3()) + s * v
        num = Q3()
        for k in nz:
            num = num + tens.get(k, Q3()) * f[k]
        den = Q3()
        for k in nz:
            den = den + f[k] * f[k]
        coef = num.div(den)
        resid_zero = all((tens.get(k, Q3()) + Q3(-1) * coef * F(*k)).iszero() for k in set(tens) | set(nz))
        out[t] = (coef, resid_zero)
    return out


def contact_vertex_value(ua, ub, uc, Q, mdot):
    """X contracted with three leg vectors: (u_a.u_c)(Q.u_b) - (u_b.u_c)(Q.u_a)."""
    return mdot(ua, uc) * mdot(Q, ub) - mdot(ub, uc) * mdot(Q, ua)


def derive(seed=20261209):
    random.seed(seed)
    lor = {}
    for d in (4, 5, 6, 7, 8):
        Q = [Fr(random.randint(-9, 9), random.randint(1, 7)) for _ in range(d)]
        terms, X, Y = lorentz_terms(d, Q)
        lor[d] = {t: fit(T, X, Y) for t, T in terms.items()}
    col = {N: colour_terms(N) for N in (2, 3)}
    num = {}
    for N, c in col.items():
        num[N] = sum((lor[4][t][0] * c[t][0].a for t in (1, 2, 3)), Fr(0))
    return lor, col, num


def ward_checks(seed=7):
    """Q^rho Gamma_{mu nu rho} = 0 identically; k_a^mu projection non-zero; X odd under (a,mu) <-> (b,nu)."""
    random.seed(seed)
    d = 4
    g = metric(d)
    mdot = lambda x, y: sum(g[i] * x[i] * y[i] for i in range(d))
    Q = [Fr(random.randint(-9, 9), random.randint(1, 5)) for _ in range(d)]
    ok_q, ok_anti, nz_ka = True, True, False
    for _ in range(20):
        ua, ub = ([Fr(random.randint(-9, 9), random.randint(1, 5)) for _ in range(d)] for _ in range(2))
        ok_q &= contact_vertex_value(ua, ub, Q, Q, mdot) == 0
        uc = [Fr(random.randint(-9, 9), random.randint(1, 5)) for _ in range(d)]
        ok_anti &= contact_vertex_value(ua, ub, uc, Q, mdot) == -contact_vertex_value(ub, ua, uc, Q, mdot)
        ka = [Fr(random.randint(-9, 9), random.randint(1, 5)) for _ in range(d)]
        nz_ka |= contact_vertex_value(ka, ub, uc, Q, mdot) != 0
    return {"Q_transverse_exact": ok_q, "antisymmetric_under_gggg_leg_swap": ok_anti,
            "gggg_leg_longitudinal_projection_nonzero": nz_ka}
