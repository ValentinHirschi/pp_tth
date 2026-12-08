"""Laurent expansion of the massive fractional triangle on the physical sheet."""

from fractions import Fraction as Q
from functools import cache
from itertools import pairwise
from math import factorial, prod

import mpmath as mp
from evaluate_massless_four_line import jet_mul
from sunset_integrals import number


@cache
def gauss_series(j, n):
    """The nonsingular low powers of the Gauss argument and its order-epsilon² tail."""
    polynomial = [(Q(1), Q(0), Q(0))]
    for k in range(j):
        b = 2 + n + k
        q = k - j
        quotient = jet_mul((q * q, 3 * q, 2), (Q(1, b), Q(1, b * b), Q(1, b**3)))
        polynomial.append(tuple(x / (k + 1) for x in jet_mul(polynomial[-1], quotient)))
    # Partial fractions of the tail coefficient in the summation index k.
    poles = {**{i: 2 for i in range(j + 1)}, **{-i: 1 for i in range(1, n + 2)}}
    constant = 2 * factorial(j) ** 2 * factorial(n + 1)
    fractions = []
    for a, order in poles.items():
        coeff = Q(constant, prod((a - b) ** v for b, v in poles.items() if b != a))
        fractions.append((a, order, coeff))
        if order == 2:
            fractions.append(
                (a, 1, -coeff * sum(Q(v, a - b) for b, v in poles.items() if b != a))
            )
    return polynomial, fractions


def amplitude_prefactors(j, n):
    # Taylor coefficients of epsilon² times the gamma-function prefactor.
    factors = (
        (1, 1, 1),
        (1, -1, 2),
        (1, 2, 1),
        (2 + j + n, -2, 1),
        (2, -2, -1),
        (2 + n, -1, -1),
    )
    p0 = number(Q(factorial(1 + j + n), 2 * factorial(j) * factorial(1 + n)))
    d1 = sum(s * v * mp.digamma(a) for a, s, v in factors) + sum(
        Q(2, k) for k in range(1, j + 1)
    )
    d2 = sum(s * s * v * mp.polygamma(1, a) for a, s, v in factors) + sum(
        Q(4, k * k) for k in range(1, j + 1)
    )
    return (p0, p0 * d1, p0 * (d1 * d1 + d2) / 2)


def log_and_dilog(r, one_minus_r, sign):
    if r == 1 or not one_minus_r:
        return 0, mp.zeta(2)
    if r > 1:
        log_r = mp.log(r)
        return (
            -mp.log(-one_minus_r) + mp.j * mp.pi * sign,
            mp.pi**2 / 3
            - log_r**2 / 2
            - mp.polylog(2, 1 / r)
            + mp.j * mp.pi * sign * log_r,
        )
    return -mp.log(one_minus_r), mp.polylog(2, r)


def tail(j, n, r, log_li):
    if abs(r) < mp.mpf(".15"):
        k = j + 1
        term = r**k * number(
            Q(
                2 * factorial(j) ** 2 * factorial(n + 1),
                factorial(k) * factorial(k + n + 1),
            )
        )
        total = term
        while abs(term) > mp.eps:
            term *= r * (k - j) ** 2 / ((k + 1) * (k + n + 2))
            total += term
            k += 1
        return total
    ans = 0
    for a, p, coeff in gauss_series(j, n)[1]:
        primitive = log_li[p - 1] - sum(r**k / (k**p) for k in range(1, j - a + 1))
        ans += number(coeff) * r**a * primitive
    return ans


def all_kernels(m, z, gap, kernels, prefactors):
    if not m:
        raise ValueError(
            "split the outer integration at the zero of its effective squared mass"
        )
    r = z / m
    logm = mp.log(abs(m)) - (mp.j * mp.pi if m < 0 else 0)
    log_li = log_and_dilog(r, gap / m, mp.sign(m)) if abs(r) >= mp.mpf(".15") else None
    weight = (1, -2 * logm, 2 * logm**2)
    values = []
    for (j, n), pre in zip(kernels, prefactors, strict=True):
        parts = [mp.mpf(0)] * 3
        for k, q in enumerate(gauss_series(j, n)[0]):
            factor = m ** (j - k) * z**k
            for i in range(3):
                parts[i] += factor * number(q[i])
        parts[2] += m**j * tail(j, n, r, log_li)
        values.append(jet_mul(jet_mul(pre, weight), parts))
    return values


def intervals(ma, mb, u2, v2, s):
    """Zeros of the effective mass and of the physical threshold m-z on [0,1]."""
    # m(t)=ma+(mb-ma-s)*t+s*t².
    b = mb - ma - s
    roots = []
    if s:
        disc = b * b - 4 * s * ma
        if disc >= 0:
            rad = mp.sqrt(number(disc))
            roots.extend([(-number(b) + v * rad) / (2 * number(s)) for v in (-1, 1)])
    elif b:
        roots.append(number(-Q(ma, b)))
    delta = (mb - v2) - (ma - u2)
    if delta:
        roots.append(number((u2 - ma) / delta))
    cuts = [mp.mpf(0)]
    for root in sorted(roots):
        if root - cuts[-1] > mp.eps * 32 and 1 - root > mp.eps * 32:
            cuts.append(root)
    return cuts + [mp.mpf(1)]


def integrate(masses, geometry, kernels, needed, nodes, power, prefactors):
    ma, mb = masses
    u2, v2, s = geometry
    cuts = intervals(ma, mb, u2, v2, s)
    u2, v2, s = map(number, (u2, v2, s))
    active = {(f, p): [mp.mpc(0)] * 3 for f, p in needed}
    for lo, hi in pairwise(cuts):
        mid = (lo + hi) / 2
        for x, w in nodes:
            xp = x**power
            for t, half in (
                (lo + (mid - lo) * xp, mid - lo),
                (hi - (hi - mid) * xp, hi - mid),
            ):
                weight = w * half * power * x ** (power - 1)
                m = (1 - t) * ma + t * (mb - (1 - t) * s)
                gap = (1 - t) * (ma - u2) + t * (mb - v2)
                values = all_kernels(m, m - gap, gap, kernels, prefactors)
                for (f, p), jet in active.items():
                    factor = weight * t**p
                    for k, val in enumerate(values[f]):
                        jet[k] += factor * val
    return active


def gauss_nodes(order):
    xs, ws = mp.gauss_quadrature(order, "legendre")
    return [((x + 1) / 2, w / 2) for x, w in zip(xs, ws, strict=True)]
