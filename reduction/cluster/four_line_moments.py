"""Exact ratios of single-scale four-line Schwinger parameter moments to the sector's unit integral."""

from collections import Counter
from fractions import Fraction as Q
from functools import cache
from math import factorial


def gamma_arguments(shape, p, r, powers):
    """(integer, epsilon coefficient, sign in gamma product), including the Schwinger scale integral."""
    i, j, k, l = powers
    if shape in ("B", "B(A+1)"):
        i, j = j, i
        shape = {"B": "A", "B(A+1)": "A(B+1)"}[shape]
    K = 2 + 2 * p + r
    H = i + j - r
    values = [
        (-p, 2, 1),
        (1 + k + H, -1, 1),
        (1 + l + H, -1, 1),
        (2 + k + l + 2 * H, -2, -1),
    ]
    if shape == "coincident":
        values.extend(
            [(j + 1, 0, 1), (r - i - j, 1, 1), (1 + i + p, -2, 1), (2 + r + p, -1, -1)]
        )
    elif shape in ("AB", "A", "A²"):
        left, right = (2 if shape == "A²" else 1), int(shape == "AB")
        values.extend(
            [
                (1 + i + left * p, -2 * left, 1),
                (1 + j + right * p, -2 * right, 1),
                (K - i - j - (left + right) * p - 2, -3 + 2 * (left + right), 1),
                (K, -3, -1),
            ]
        )
    elif shape == "A(B+1)":
        values.extend(
            [
                (1 + i + p, -2, 1),
                (K - i - p - 1, -1, 1),
                (1 + j, 0, 1),
                (K - i - j - 2 * p - 2, 1, 1),
                (K, -3, -1),
                (K - i - 2 * p - 1, 1, -1),
            ]
        )
    else:
        raise ValueError(shape)
    return values


@cache
def ratio(shape, p, r, powers, d_powers):
    base = gamma_arguments(shape, 0, 0, (0, 0, 0, 0))
    shifted = gamma_arguments(shape, p, r, powers)
    # (-1/2)^p times (-s-i0)^p supplies (s/2)^p. The s powers go into the kinematic monomial.
    pref = Q((-2) ** d_powers, (-2 if shape in ("A²", "coincident") else 2) ** p)
    poles = Counter({Q(2): d_powers})
    for (a, s, sign), (b, s0, sign0) in zip(shifted, base, strict=True):
        if (s, sign) != (s0, sign0):
            raise ValueError("gamma slopes differ after an integer moment shift")
        if not s:
            pref *= Q(factorial(a - 1), factorial(b - 1)) ** sign
            continue
        mult = sign if a >= b else -sign
        for n in range(min(a, b), max(a, b)):
            pref *= Q(s) ** mult
            poles[Q(-n, s)] += mult
    return pref, tuple(sorted((q, n) for q, n in poles.items() if n))


@cache
def factor_polynomial(factors):
    poly = [Q(1)]
    for root, n in factors:
        for _ in range(n):
            out = [Q(0)] * (len(poly) + 1)
            for i, x in enumerate(poly):
                out[i] -= root * x
                out[i + 1] += x
            poly = out
    return tuple(poly)


def simplify(terms):
    den = Counter()
    for factors, x in terms.items():
        if x:
            for root, n in factors:
                if n < 0:
                    den[root] = max(den[root], -n)
    total = []
    for factors, x in terms.items():
        if not x:
            continue
        f = Counter(dict(factors))
        f.update(den)
        poly = factor_polynomial(tuple(sorted((q, n) for q, n in f.items() if n)))
        total.extend([Q(0)] * max(0, len(poly) - len(total)))
        for i, y in enumerate(poly):
            total[i] += x * y
    while total and not total[-1]:
        total.pop()
    if not total:
        return None
    for q in sorted(den):
        while den[q] and len(total) > 1:
            quotient = [total[-1]]
            for c in reversed(total[1:-1]):
                quotient.append(c + q * quotient[-1])
            if total[0] + q * quotient[-1]:
                break
            total = quotient[::-1]
            den[q] -= 1
    return {
        "epsilon_numerator": list(map(str, total)),
        "epsilon_denominator_roots": [[str(q), n] for q, n in sorted(den.items()) if n],
    }
