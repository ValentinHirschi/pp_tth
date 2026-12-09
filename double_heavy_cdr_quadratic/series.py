"""Truncated Laurent series in epsilon, stored as {power: complex}.

Conjugation is coefficientwise at real epsilon (physical +i0 sheet).
"""

import math

ZETA2 = math.pi**2 / 6
ZETA3 = 1.2020569031595942


def ordered_sum(values):
    """Fixed left-to-right accumulation across CPython summation implementations."""
    value = 0
    for term in values:
        value += term
    return value


def ser(d):
    return {int(k): complex(v) for k, v in d.items()}


def add(*xs):
    out = {}
    for x in xs:
        for p, v in x.items():
            out[p] = out.get(p, 0j) + v
    return out


def scale(a, x):
    return {p: a * v for p, v in x.items()}


def sub(a, b):
    return add(a, scale(-1, b))


def conj(x):
    return {p: v.conjugate() for p, v in x.items()}


def mul(a, b, lo=-4, hi=2):
    """Product truncated to lo..hi; requires both factors known to the orders that feed it."""
    out = {}
    for p in range(lo, hi + 1):
        acc = 0j
        hit = False
        for i, x in a.items():
            j = p - i
            if j in b:
                acc += x * b[j]
                hit = True
        if hit:
            out[p] = acc
    return out


def valid_to(x):
    return max(x)


def product_depth(a, b):
    """Highest power of a*b that is complete given the stored orders."""
    return min(min(a) + max(b), max(a) + min(b))


def mul_exact(a, b):
    hi = product_depth(a, b)
    lo = min(a) + min(b)
    return {p: v for p, v in mul(a, b, lo, hi).items()}


def trunc(x, hi):
    return {p: v for p, v in x.items() if p <= hi}


def poly_eps(coeffs):
    """Polynomial c0 + c1 eps + ... as a series."""
    return {k: complex(c) for k, c in enumerate(coeffs)}


def exp_series(a, order):
    """exp(a eps) through eps^order."""
    return {k: complex(a**k / math.factorial(k)) for k in range(order + 1)}


def gamma_factor(ell, order=3):
    """exp(gamma_E eps) Gamma(1+eps) exp(eps ell), ell = ln(mu^2/m^2), through eps^order."""
    g = {0: 1 + 0j, 1: 0j, 2: complex(ZETA2 / 2), 3: complex(-ZETA3 / 3)}
    return mul(g, exp_series(ell, order), 0, order)


def real_part(x):
    return {p: complex(v.real, 0.0) for p, v in x.items()}


def at(x, p):
    return x.get(p, 0j)
