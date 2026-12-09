"""Exact massless two-point integrals over Q(eps) (standard library only).

Family (Minkowski, measure d^Dk/(i pi^{D/2}) per loop):
    D1 = k^2, D2 = (k-q)^2, D3 = l^2, D4 = (l-q)^2, D5 = (k-l)^2,
    G_M(a1..a5; s) = int int prod_i D_i^{-a_i}    (a_i any integers; a_i < 0 are numerators).
Wick rotation of both loops gives, for every integer index vector,
    G_M(a; s) = s^{4 - sum a} (-s - i0)^{-2 eps} G_E(a),
with G_E the Euclidean integral at p_E^2 = 1, measure d^Dk_E/pi^{D/2}.  So at s = 1 (timelike)
G_M(a; 1) = exp(2 pi i eps) G_E(a); the Euclidean point -s = mu^2 has no phase.

G_E(a) is returned as {signature: RatE}: a sum of rational functions of eps times products of
Gamma(1 + c eps) (the signature).  Methods:
  * a5 <= 0: (k-l)^2 expanded, the k loop done with the tensor bubble formula, the l loop is a scalar bubble;
  * a5 > 0 and a numerator in one loop: that loop is integrated first (tensor bubble with external k),
    the outer loop is a bubble with a non-integer index;
  * all five indices positive: the triangle rule (integration by parts with d/dk . (k - l)) lowers a3, a4 or a5;
  * scaleless integrals vanish.
The one-loop tensor bubble (Euclidean, Feynman parameters):
  int (k.v)^m / [(k^2)^x ((k-p)^2)^y] = sum_j m!/(j!(m-2j)! 4^j) (v^2 p^2)^j (v.p)^{m-2j} (p^2)^{D/2-x-y}
        Gamma(x+y-j-D/2) Gamma(D/2-x+m-j) Gamma(D/2-y+j) / [Gamma(x) Gamma(y) Gamma(D-x-y+m)].
Only two signatures survive: SIG_P (= G(1,1)^2, product of bubbles) and SIG_U (sunset type); every result is
c_P(eps) P + c_U(eps) U with P = G_E(1,1,1,1,0), U = G_E(0,1,1,0,1).
"""
from fractions import Fraction as Fr
from functools import lru_cache
import math

from exact import RatE, EPS

# exponents are pairs (n, c) meaning n + c*eps
HALF_D = (2, Fr(-1))
FULL_D = (4, Fr(-2))


def eadd(*xs):
    return (sum(x[0] for x in xs), sum((Fr(x[1]) for x in xs), Fr(0)))


def eneg(x):
    return (-x[0], -Fr(x[1]))


class Pole(Exception):
    pass


def gamma_of(x):
    """Gamma(n + c eps) = pref(eps) * Gamma(1 + c eps); returns (RatE pref, c) ; c None for an integer value"""
    n, c = x[0], Fr(x[1])
    if c == 0:
        if n >= 1:
            return RatE.const(math.factorial(n - 1)), None
        raise Pole(n)
    pref = RatE.const(1)
    lin = lambda j: RatE((Fr(j), c))
    if n >= 1:
        for j in range(1, n):
            pref = pref * lin(j)
    else:
        den = RatE.const(1)
        for j in range(n, 1):
            den = den * lin(j)
        pref = pref / den
    return pref, c


def gamma_ratio(num, den):
    """prod Gamma(num) / prod Gamma(den) -> {sig: RatE} (empty dict if a denominator Gamma has a pole)"""
    pref = RatE.const(1)
    sig = {}
    for x in den:
        try:
            p, c = gamma_of(x)
        except Pole:
            return {}
        pref = pref / p
        if c is not None:
            sig[c] = sig.get(c, 0) - 1
    for x in num:
        p, c = gamma_of(x)  # a pole here would be an unregulated divergence: let it raise
        pref = pref * p
        if c is not None:
            sig[c] = sig.get(c, 0) + 1
    key = tuple(sorted((c, e) for c, e in sig.items() if e))
    return {key: pref}


def gmul(A, B):
    out = {}
    for ka, va in A.items():
        for kb, vb in B.items():
            d = {}
            for c, e in ka + kb:
                d[c] = d.get(c, 0) + e
            k = tuple(sorted((c, e) for c, e in d.items() if e))
            out[k] = out[k] + va * vb if k in out else va * vb
    return {k: v for k, v in out.items() if not v.iszero()}


def gadd(A, B, scale=1):
    out = dict(A)
    for k, v in B.items():
        v = v * scale if not (isinstance(scale, int) and scale == 1) else v
        out[k] = out[k] + v if k in out else v
    return {k: v for k, v in out.items() if not v.iszero()}


def gscale(A, r):
    return {k: v * r for k, v in A.items() if not (v * r).iszero()}


def tensor_bubble(x, y, m):
    """int (k.v)^m / [(k^2)^x ((k-p)^2)^y]  ->  list of (j, coefficient {sig: RatE}) multiplying
    (v^2 p^2)^j (v.p)^{m-2j} (p^2)^{D/2-x-y}"""
    out = []
    for j in range(m // 2 + 1):
        comb = Fr(math.factorial(m), math.factorial(j) * math.factorial(m - 2 * j) * 4 ** j)
        g = gamma_ratio([eadd(x, y, (-j, 0), eneg(HALF_D)), eadd(HALF_D, eneg(x), (m - j, 0)), eadd(HALF_D, eneg(y), (j, 0))],
                        [x, y, eadd(FULL_D, eneg(x), eneg(y), (m, 0))])
        if g:
            out.append((j, gscale(g, comb)))
    return out


def scalar_bubble(x, y):
    t = tensor_bubble(x, y, 0)
    return t[0][1] if t else {}


def multinomial3(n):
    for i in range(n + 1):
        for j in range(n - i + 1):
            yield i, j, n - i - j, Fr(math.factorial(n), math.factorial(i) * math.factorial(j) * math.factorial(n - i - j))


def canon(a):
    a1, a2, a3, a4, a5 = a
    return min((a1, a2, a3, a4, a5), (a2, a1, a4, a3, a5), (a3, a4, a1, a2, a5), (a4, a3, a2, a1, a5))


def G(a):
    return _Gc(canon(tuple(a)))


@lru_cache(maxsize=None)
def _Gc(a):
    return _eval(a)


def _eval(a):
    a1, a2, a3, a4, a5 = a
    # scaleless: a loop whose propagators carry no external momentum
    if (a1 <= 0 and a2 <= 0) or (a3 <= 0 and a4 <= 0):
        return {}
    if a5 <= 0:
        return _factorised(a)
    if a1 > 0 and a2 > 0 and a3 > 0 and a4 > 0:
        # orient so that the lowered pair (a3, a4) is the lighter one: min(a1+a2, a3+a4) + a5 then
        # decreases strictly at every step, whatever orientation the canonical cache key picks
        return _triangle(a if a3 + a4 <= a1 + a2 else (a3, a4, a1, a2, a5))
    if a3 > 0 and a4 > 0:          # numerator in the k loop: swap k <-> l
        return _eval((a3, a4, a1, a2, a5))
    if a4 > 0:                     # a3 <= 0 < a4: k -> q - k, l -> q - l
        return _eval((a2, a1, a4, a3, a5))
    return _nested(a)              # a3 > 0 >= a4


def _factorised(a):
    """a5 <= 0: ((k-l)^2)^n = sum (k^2)^i (l^2)^j (-2 k.l)^m"""
    a1, a2, a3, a4, a5 = a
    n = -a5
    tot = {}
    for i, j, m, c in multinomial3(n):
        c = c * (-2) ** m
        x = (a1 - i, 0)
        for r, kco in tensor_bubble(x, (a2, 0), m):     # (l^2)^r (l.q)^{m-2r} (q^2 = 1)
            t = m - 2 * r
            # (l.q)^t = 2^-t (l^2 + 1 - (l-q)^2)^t
            for u, v, w, cc in multinomial3(t):
                coef = c * cc * Fr(1, 2 ** t) * (-1) ** w
                lb = scalar_bubble((a3 - j - r - u, 0), (a4 - w, 0))
                if lb:
                    tot = gadd(tot, gscale(gmul(kco, lb), coef))
    return tot


def _nested(a):
    """a5 > 0, a3 > 0 >= a4: l loop (l^2)^a3 ((l-k)^2)^a5 with numerator ((l-q)^2)^n4 first"""
    a1, a2, a3, a4, a5 = a
    n4 = -a4
    tot = {}
    for u, t, w, c in multinomial3(n4):           # (l^2)^u (-2 l.q)^t (q^2)^w
        c = c * (-2) ** t
        x = (a3 - u, 0)
        for r, lco in tensor_bubble(x, (a5, 0), t):  # (q^2 k^2)^r (q.k)^{t-2r} (k^2)^{D/2-x-a5}
            s = t - 2 * r
            # outer: (k^2)^{-a1 + r + D/2 - x - a5} ((k-q)^2)^{-a2} (k.q)^s ; k.q = (k^2 + 1 - (k-q)^2)/2
            for p, o, z, cc in multinomial3(s):
                coef = c * cc * Fr(1, 2 ** s) * (-1) ** z
                ex1 = eadd((a1 - r - p, 0), x, (a5, 0), eneg(HALF_D))
                kb = scalar_bubble(ex1, (a2 - z, 0))
                if kb:
                    tot = gadd(tot, gscale(gmul(lco, kb), coef))
    return tot


def _triangle(a):
    """(D - a1 - a2 - 2 a5) G = a1 [G(1+ 5-) - G(1+ 3-)] + a2 [G(2+ 5-) - G(2+ 4-)]"""
    a1, a2, a3, a4, a5 = a
    pref = RatE((Fr(4 - a1 - a2 - 2 * a5), Fr(-2)))
    tot = {}
    tot = gadd(tot, G((a1 + 1, a2, a3, a4, a5 - 1)), RatE.const(a1))
    tot = gadd(tot, G((a1 + 1, a2, a3 - 1, a4, a5)), RatE.const(-a1))
    tot = gadd(tot, G((a1, a2 + 1, a3, a4, a5 - 1)), RatE.const(a2))
    tot = gadd(tot, G((a1, a2 + 1, a3, a4 - 1, a5)), RatE.const(-a2))
    return {k: v / pref for k, v in tot.items()}


# ----------------------------------------------------------------------------- masters
SIG_P = next(iter(G((1, 1, 1, 1, 0))))
SIG_U = next(iter(G((0, 1, 1, 0, 1))))
P_NORM = G((1, 1, 1, 1, 0))[SIG_P]
U_NORM = G((0, 1, 1, 0, 1))[SIG_U]


def to_masters(g):
    """{sig: RatE} -> (c_P, c_U) with G = c_P P + c_U U"""
    extra = set(g) - {SIG_P, SIG_U}
    if extra:
        raise ValueError("unexpected Gamma signature %s" % extra)
    cP = g.get(SIG_P, RatE(())) / P_NORM
    cU = g.get(SIG_U, RatE(())) / U_NORM
    return cP, cU


def one_loop(a1, a2):
    """Euclidean one-loop bubble G_E(a1, a2) at p^2 = 1 as {sig: RatE}; G_M = s^{2-a1-a2} (-s-i0)^{-eps} G_E"""
    return scalar_bubble((a1, 0), (a2, 0))


SIG_B = next(iter(one_loop(1, 1)))
B_NORM = one_loop(1, 1)[SIG_B]


def to_B(g):
    extra = set(g) - {SIG_B}
    if extra:
        raise ValueError("unexpected one-loop signature %s" % extra)
    return g.get(SIG_B, RatE(())) / B_NORM


# ----------------------------------------------------------------------------- IBP consistency (general D)
# momenta in the basis (k, l, q); propagator momenta:
PROP_MOM = [(1, 0, 0), (1, 0, -1), (0, 1, 0), (0, 1, -1), (1, -1, 0)]


def dot_D(u, v):
    """u.v (basis k, l, q; q^2 = 1) as {exponent-tuple of D1..D5: Fraction}"""
    # k.k = D1, l.l = D3, q.q = 1, k.q = (D1 - D2 + 1)/2, l.q = (D3 - D4 + 1)/2, k.l = (D1 + D3 - D5)/2
    e = lambda i: tuple(1 if j == i else 0 for j in range(5))
    z = (0, 0, 0, 0, 0)
    base = {
        (0, 0): {e(0): Fr(1)}, (1, 1): {e(2): Fr(1)}, (2, 2): {z: Fr(1)},
        (0, 2): {e(0): Fr(1, 2), e(1): Fr(-1, 2), z: Fr(1, 2)},
        (1, 2): {e(2): Fr(1, 2), e(3): Fr(-1, 2), z: Fr(1, 2)},
        (0, 1): {e(0): Fr(1, 2), e(2): Fr(1, 2), e(4): Fr(-1, 2)},
    }
    out = {}
    for i in range(3):
        for j in range(3):
            c = Fr(u[i]) * Fr(v[j])
            if c:
                for mono, x in base[(min(i, j), max(i, j))].items():
                    out[mono] = out.get(mono, 0) + c * x
    return {m: x for m, x in out.items() if x}


def ibp_residual(a, x, v):
    """sum of the IBP identity int d/dx . (v prod D_i^-a_i) = 0, evaluated with G(); returns {sig: RatE}"""
    xi = {"k": 0, "l": 1}[x]
    tot = {}
    if v[xi]:
        tot = gadd(tot, G(a), RatE((Fr(4), Fr(-2))) * v[xi])
    for i, P in enumerate(PROP_MOM):
        dP = P[xi]
        if not dP or not a[i]:
            continue
        for mono, c in dot_D(v, P).items():
            b = list(a)
            b[i] += 1
            for j, ej in enumerate(mono):
                b[j] -= ej
            tot = gadd(tot, G(tuple(b)), RatE.const(-a[i] * 2 * dP * c))
    return tot
