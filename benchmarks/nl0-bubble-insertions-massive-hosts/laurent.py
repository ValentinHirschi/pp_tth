"""Exact relation coefficients as Taylor series in eps (fractions) and Laurent arithmetic on [Re, Im] tables.
Standard library only (shared with the package verifier)."""
from fractions import Fraction as Fr
import cmath
import math

ORD = list(range(-4, 2))          # eps^-4 .. eps^1 handled internally


def ratfun(num, den, n=8):
    """Taylor coefficients of num(eps)/den(eps); num, den: lists of Fractions (ascending powers)"""
    out = []
    num = list(num) + [Fr(0)] * n
    for k in range(n):
        c = (num[k] - sum(out[j] * (den[k - j] if k - j < len(den) else 0) for j in range(k))) / den[0]
        out.append(c)
    return out


# D = 4 - 2 eps.  Coefficients multiplying C_A/T_F times the light-quark partner's metric (a) and longitudinal (b)
# parts; derived in engine/bubbles.py (gluon loop with symmetry factor 1/2, ghost loop with its closed-loop sign).
COEF = {
    'gluon': {'metric': ratfun([Fr(-19, 16), Fr(12, 16)], [Fr(1), Fr(-1)]),
              'long': ratfun([Fr(-11, 8), Fr(7, 8)], [Fr(1), Fr(-1)])},
    'ghost': {'metric': ratfun([Fr(-1, 16)], [Fr(1), Fr(-1)]),
              'long': [Fr(1, 8)] + [Fr(0)] * 7},
}
R_EPS = ratfun([Fr(-5, 4), Fr(3, 4)], [Fr(1), Fr(-1)])      # r(eps) = -(5-3eps)/(4(1-eps))
CA_OVER_TF = Fr(6)


def mul_taylor(series, taylor, lo=-4, hi=1):
    """series: dict order(int) -> complex; taylor: list of Fractions; returns dict lo..hi"""
    out = {}
    for n in range(lo, hi + 1):
        s = 0j
        for m, v in series.items():
            k = n - m
            if 0 <= k < len(taylor):
                s += v * float(taylor[k])
        out[n] = s
    return out


def exp_taylor(a, n=8):
    """Taylor coefficients of exp(a eps), a real float"""
    return [a ** k / math.factorial(k) for k in range(n)]


def mul_float_taylor(series, taylor, lo=-4, hi=1):
    out = {}
    for n in range(lo, hi + 1):
        s = 0j
        for m, v in series.items():
            k = n - m
            if 0 <= k < len(taylor):
                s += v * taylor[k]
        out[n] = s
    return out


GAMMA_E = 0.57721566490153286060651209008240243


def chart(series_raw_mu2_1, chartname, mt):
    """two-loop value: (mu^2)^(2 eps) and exp measure e^(2 gamma_E eps)"""
    L = 0.0
    if chartname.endswith('mu=mt'):
        L = 2 * math.log(mt ** 2)
    if chartname.startswith('exp'):
        L += 2 * GAMMA_E
    return mul_float_taylor(series_raw_mu2_1, exp_taylor(L)) if L else dict(series_raw_mu2_1)
