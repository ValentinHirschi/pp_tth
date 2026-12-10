"""Truncated Laurent series in eps with complex coefficients (own code).
A Series is (lo, c): value = sum_k c[k] eps^(lo+k), kept up to order HI (inclusive)."""
import math
import numpy as np
import mpmath as mp

HI = 6           # highest eps order kept internally; graph values are trusted through eps^(6 - 3) >= eps^1
EULER = float(mp.euler)
ZETA = [None, None] + [float(mp.zeta(k)) for k in range(2, 16)]


class S:
    __slots__ = ('lo', 'c')

    def __init__(self, lo, c):
        self.lo = int(lo)
        c = np.asarray(c, complex)
        n = HI - self.lo + 1
        if n <= 0:
            self.c = np.zeros(0, complex)
        else:
            self.c = np.zeros(n, complex)
            m = min(n, len(c))
            self.c[:m] = c[:m]

    @staticmethod
    def const(x):
        return S(0, [x])

    def __mul__(self, o):
        if not isinstance(o, S):
            return S(self.lo, self.c * o)
        lo = self.lo + o.lo
        n = HI - lo + 1
        if n <= 0:
            return S(lo, [])
        out = np.convolve(self.c, o.c)[:n]
        return S(lo, out)

    __rmul__ = __mul__

    def __add__(self, o):
        if not isinstance(o, S):
            o = S.const(o)
        lo = min(self.lo, o.lo)
        n = HI - lo + 1
        out = np.zeros(max(n, 0), complex)
        out[self.lo - lo:self.lo - lo + len(self.c)] += self.c
        out[o.lo - lo:o.lo - lo + len(o.c)] += o.c
        return S(lo, out)

    __radd__ = __add__

    def __neg__(self):
        return S(self.lo, -self.c)

    def __sub__(self, o):
        return self + (-o)

    def coeff(self, k):
        i = k - self.lo
        if 0 <= i < len(self.c):
            return self.c[i]
        return 0j

    def as_dict(self, lo, hi):
        return {k: self.coeff(k) for k in range(lo, hi + 1)}


def exp_series(a0, a1_list):
    """exp(sum_{k>=1} a_k eps^k) as S(0, ...), a1_list = [a1, a2, ...]"""
    n = HI + 1
    a = np.zeros(n, complex)
    for k, v in enumerate(a1_list[:n - 1]):
        a[k + 1] = v
    # power series exponential: b' = a' b
    b = np.zeros(n, complex)
    b[0] = 1
    for m in range(1, n):
        b[m] = sum(k * a[k] * b[m - k] for k in range(1, m + 1)) / m
    return S(0, b * a0)


def gamma1(b):
    """Gamma(1 + b eps)"""
    terms = [-EULER * b] + [(-1) ** k * ZETA[k] * b ** k / k for k in range(2, HI + 8)]
    return exp_series(1.0, terms)


def gamma_int(n, b):
    """Gamma(n + b eps) for integer n (Laurent series; pole for n <= 0)"""
    g = gamma1(b)
    if n >= 1:
        out = g
        for j in range(1, n):
            out = out * S(0, [j, b])          # (j + b eps)
        return out
    # Gamma(n + z) = Gamma(1+z) / [z (z-1) ... (z+n)],  z = b eps
    # 1/z = (1/b) eps^-1
    out = g * S(-1, [1.0 / b])
    for j in range(-1, n - 1, -1):          # factors (z + j) for j = -1 .. n
        # 1/(j + b eps) = (1/j) * 1/(1 + (b/j) eps)
        r = -b / j
        out = out * S(0, [(1.0 / j) * r ** k for k in range(HI + 8)])
    return out


def inv(s):
    """1/s for a series with nonzero leading coefficient"""
    lo = s.lo
    c = s.c
    k0 = 0
    while abs(c[k0]) == 0:
        k0 += 1
    lo = lo + k0
    c = c[k0:]
    n = HI + 8
    cc = np.zeros(n, complex)
    cc[:len(c)] = c
    b = np.zeros(n, complex)
    b[0] = 1 / cc[0]
    for m in range(1, n):
        b[m] = -sum(cc[k] * b[m - k] for k in range(1, m + 1)) / cc[0]
    return S(-lo, b)


def poly(coeffs):
    """polynomial in eps from ascending coefficients"""
    return S(0, coeffs)


def Dpoly_to_eps(dcoeffs):
    """polynomial in D (ascending coefficients) -> series in eps with D = 4 - 2 eps"""
    out = S(0, [0])
    p = S(0, [1])
    Dser = S(0, [4, -2])
    for c in dcoeffs:
        out = out + p * c
        p = p * Dser
    return out


def rational_D(num, den):
    """num(D)/den(D) with ascending coefficient lists"""
    return Dpoly_to_eps(num) * inv(Dpoly_to_eps(den))


def G_bubble():
    """G(eps) = Gamma(eps) Gamma(1-eps)^2 / Gamma(2-2eps)"""
    return gamma_int(0, 1.0) * gamma1(-1.0) * gamma1(-1.0) * inv(gamma_int(2, -2.0))


def mu_transport(s, logmu2_twice):
    """multiply by exp(eps * L)"""
    return s * exp_series(1.0, [logmu2_twice])


def test():
    mp.mp.dps = 30
    for n in (-2, -1, 0, 1, 2, 3):
        for b in (1.0, -2.0, 2.0):
            g = gamma_int(n, b)
            for e in (0.013, -0.021):
                exact = complex(mp.gamma(n + b * e))
                approx = sum(g.coeff(k) * e ** k for k in range(g.lo, HI + 1))
                rel = abs(approx - exact) / abs(exact)
                assert rel < 2e-6 * (abs(e) / 0.02) ** 0, (n, b, e, rel)
    G = G_bubble()
    e = 0.01
    ex = complex(mp.gamma(e) * mp.gamma(1 - e) ** 2 / mp.gamma(2 - 2 * e))
    ap = sum(G.coeff(k) * e ** k for k in range(G.lo, HI + 1))
    assert abs(ap - ex) / abs(ex) < 1e-7, (ap, ex)
    return True


if __name__ == '__main__':
    print(test())
