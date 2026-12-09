"""Exact truncated Laurent series in eps with coefficients in Q[gammaE, zeta2, zeta3, zeta5, ..., zeta19]
(standard library only).

  log Gamma(1+x) = -gammaE x + sum_{k>=2} (-1)^k zeta_k x^k / k
  Gamma(n+x)     = Gamma(1+x) (1+x)...(n-1+x)              (n >= 1)
  Gamma(n+x)     = Gamma(1+x) / (x (x-1) ... (x+n))         (n <= 0, x = a eps, a != 0)
Even zeta values are reduced to zeta2 through Bernoulli numbers (zeta4 = 2/5 zeta2^2,  zeta6 = 8/35 zeta2^3, ...);
odd zeta values are independent symbols (only zeta3 and zeta5 survive in the released orders).  Products of Gamma
functions with arguments n + a eps (n integer, a rational) and rational functions of D = 4 - 2 eps
are therefore expanded with no floating point at any stage.
"""
from fractions import Fraction as Fr

SYMS = ("gE", "z2") + tuple("z%d" % k for k in range(3, 20, 2))
NS = len(SYMS)
ZERO_M = (0,) * NS


# ------------------------------------------------------------------ coefficient ring
def c_const(x):
    return {ZERO_M: Fr(x)} if x else {}


def c_sym(name, power=1):
    m = [0] * NS
    m[SYMS.index(name)] = power
    return {tuple(m): Fr(1)}


def c_add(a, b, s=1):
    out = dict(a)
    for m, v in b.items():
        w = out.get(m, 0) + s * v
        if w:
            out[m] = w
        else:
            out.pop(m, None)
    return out


def c_mul(a, b):
    out = {}
    for m1, v1 in a.items():
        for m2, v2 in b.items():
            m = tuple(x + y for x, y in zip(m1, m2))
            w = out.get(m, 0) + v1 * v2
            if w:
                out[m] = w
            else:
                out.pop(m, None)
    return out


def c_scale(a, x):
    x = Fr(x)
    return {m: v * x for m, v in a.items()} if x else {}


def c_text(a):
    if not a:
        return "0"
    parts = []
    for m in sorted(a, key=lambda m: (sum(m), m)):
        v = a[m]
        mon = "*".join(("%s^%d" % (s, p) if p > 1 else s) for s, p in zip(SYMS, m) if p)
        parts.append(("%s" % v) if not mon else ("%s*%s" % (v, mon) if v != 1 else mon))
    return " + ".join(parts).replace("+ -", "- ")


def c_float(a, consts):
    tot = 0
    for m, v in a.items():
        t = consts["one"] * v.numerator / v.denominator
        for s, p in zip(SYMS, m):
            t *= consts[s] ** p
        tot += t
    return tot


def _bernoulli(n):
    B = [Fr(1)]
    for m in range(1, n + 1):
        B.append(-sum(Fr(_binom(m + 1, k)) * B[k] for k in range(m)) / (m + 1))
    return B[n]


def _binom(n, k):
    from math import comb
    return comb(n, k)


def _zeta(k):
    """zeta_k in the coefficient ring: zeta_2n = (-1)^(n+1) B_2n (24 zeta2)^n / (2 (2n)!)  (pi^2 = 6 zeta2)"""
    from math import factorial
    if k % 2:
        return c_sym("z%d" % k)
    n = k // 2
    return c_scale(c_sym("z2", n), (-1) ** (n + 1) * _bernoulli(k) * Fr(24) ** n / (2 * factorial(k)))


ZETA = {k: _zeta(k) for k in range(2, 20)}


# ------------------------------------------------------------------ series
class S:
    """Laurent series sum_{k=lo}^{N} c_k eps^k (exact through eps^N)"""

    def __init__(self, coeffs, N):
        self.c = {k: v for k, v in coeffs.items() if v and k <= N}
        self.N = N

    @staticmethod
    def const(x, N):
        return S({0: c_const(x)}, N)

    @staticmethod
    def poly(coeffs, N):
        """rational polynomial sum_k coeffs[k] eps^k"""
        return S({k: c_const(v) for k, v in enumerate(coeffs) if v}, N)

    def lo(self):
        return min(self.c) if self.c else None

    def __add__(self, o):
        N = min(self.N, o.N)
        out = dict()
        for k in set(self.c) | set(o.c):
            if k <= N:
                out[k] = c_add(self.c.get(k, {}), o.c.get(k, {}))
        return S(out, N)

    def __sub__(self, o):
        return self + o.scale(-1)

    def scale(self, x):
        return S({k: c_scale(v, x) for k, v in self.c.items()}, self.N)

    def cmul(self, coef):
        return S({k: c_mul(v, coef) for k, v in self.c.items()}, self.N)

    def __mul__(self, o):
        if not self.c or not o.c:
            return S({}, min(self.N + (o.lo() or 0), o.N + (self.lo() or 0)))
        la, lb = self.lo(), o.lo()
        N = min(self.N + lb, o.N + la)
        out = {}
        for i, x in self.c.items():
            for j, y in o.c.items():
                if i + j <= N:
                    out[i + j] = c_add(out.get(i + j, {}), c_mul(x, y))
        return S(out, N)

    def shift(self, k):
        """multiply by eps^k"""
        return S({i + k: v for i, v in self.c.items()}, self.N + k)

    def inv_rational(self):
        """inverse of a series whose coefficients are rational constants (Q only)"""
        l = self.lo()
        a = {k - l: self.c[k] for k in self.c}
        n = self.N - l
        for v in a.values():
            assert set(v) <= {ZERO_M}, "inv_rational: non-rational coefficient"
        a = {k: v.get(ZERO_M, Fr(0)) for k, v in a.items()}
        b = [Fr(0)] * (n + 1)
        b[0] = 1 / a[0]
        for k in range(1, n + 1):
            b[k] = -sum(a.get(j, 0) * b[k - j] for j in range(1, k + 1)) / a[0]
        return S({k: c_const(v) for k, v in enumerate(b)}, n).shift(-l)

    def coef(self, k):
        assert k <= self.N, ("order beyond truncation", k, self.N)
        return self.c.get(k, {})


def s_exp(x):
    """exp of a series with no negative orders and zero constant term"""
    assert all(k >= 1 for k in x.c), "s_exp needs a series O(eps)"
    N = x.N
    out = S.const(1, N)
    term = S.const(1, N)
    for n in range(1, N + 1):
        term = (term * x).scale(Fr(1, n))
        if not term.c:
            break
        out = out + term
    return S(out.c, N)


def lngamma1(a, N):
    """log Gamma(1 + a eps) through eps^N"""
    a = Fr(a)
    out = {}
    if a:
        out[1] = c_scale(c_sym("gE"), -a)
        for k in range(2, N + 1):
            out[k] = c_scale(ZETA[k], Fr((-1) ** k, k) * a ** k)
    return S(out, N)


def gamma(n, a, N):
    """Gamma(n + a eps) as a Laurent series exact through eps^N (n integer, a rational)"""
    n, a = int(n), Fr(a)
    g = s_exp(lngamma1(a, N + 2))
    if n >= 1:
        for j in range(1, n):
            g = g * S.poly([j, a], N + 2)
        return S(g.c, N)
    assert a != 0, "Gamma at a non-positive integer"
    den = S.poly([0, a], N + 4)
    for j in range(n, 0):
        den = den * S.poly([j, a], N + 4)
    r = g * den.inv_rational()
    return S(r.c, N)


def rgamma(n, a, N):
    """1/Gamma(n + a eps)"""
    n, a = int(n), Fr(a)
    g = s_exp(lngamma1(a, N + 2).scale(-1))
    if n >= 1:
        p = S.const(1, N + 2)
        for j in range(1, n):
            p = p * S.poly([j, a], N + 2)
        return S((g * p.inv_rational()).c, N)
    if a == 0:
        return S({}, N)  # 1/Gamma(non-positive integer) = 0
    den = S.poly([0, a], N + 2)
    for j in range(n, 0):
        den = den * S.poly([j, a], N + 2)
    return S((g * den).c, N)


def rational_in_D(P, Q, N):
    """P(D)/Q(D) with Fraction coefficient lists (lowest degree first), D = 4 - 2 eps"""
    def at(poly):
        # substitute D = 4 - 2 eps (Horner with exact polynomial multiplication)
        res = [Fr(0)]
        for c in reversed(poly):
            res = _pmul(res, [Fr(4), Fr(-2)])
            res[0] += c
        return res
    p, q = at(P), at(Q)
    return S.poly(p, N + 8) * S.poly(q, N + 8).inv_rational()


def _pmul(a, b):
    out = [Fr(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def truncate(x, N):
    return S(x.c, min(N, x.N))
