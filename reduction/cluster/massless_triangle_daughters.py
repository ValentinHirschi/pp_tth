"""Integrate every massless four-line daughter of native sector 31 by two one-loop integrals."""

from collections import Counter
from fractions import Fraction as Q
from functools import cache
from math import factorial, prod

from four_line_moments import simplify
from three_line_sunsets import LINES, P1, P2, add, dot, scale


def gamma_factors(mask, a, b, c, d, n, j, m, rank, p, right):
    # (integer part, epsilon slope, sign) for the inner two-point integral
    # and the outer triangle. Both use d^Dq/(i*pi^(D/2)).
    lam = a + b - 2 - m
    total = lam + c + d
    unpaired = rank - 2 * p
    out = [
        (a + b - 2 - j, 1, 1),
        (2 - a + n - j, -1, 1),
        (2 - b + j, -1, 1),
        (a, 0, -1),
        (b, 0, -1),
        (4 - a - b + n, -2, -1),
        (total - 2 - p, 2, 1),
        (lam, 1, -1),
        (c, 0, -1),
        (d, 0, -1),
        (4 - total + rank, -3, -1),
    ]
    timelike = (1, 2) if mask == 23 else (0, 2)
    for i, (const, slope, assigned) in enumerate(
        ((lam, 1, 0), (c, 0, unpaired - right), (d, 0, right))
    ):
        if i in timelike:
            const += 2 - total + p
            slope -= 2
        out.append((const + assigned, slope, 1))
    return out


@cache
def rational_kernel(mask, a, b, c, d, n, j, m, rank, p, right):
    base = gamma_factors(mask, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0)
    shifted = gamma_factors(mask, a, b, c, d, n, j, m, rank, p, right)
    coeff = Q((-1) ** rank, 2 ** (j + p))
    factors = Counter()
    for (new, k, sgn), (old, k0, sgn0) in zip(shifted, base, strict=True):
        if (k, sgn) != (k0, sgn0):
            raise ValueError("nonrational gamma shift")
        if not k:
            if min(new, old) <= 0:
                raise ValueError("singular integer gamma shift")
            coeff *= Q(factorial(new - 1), factorial(old - 1)) ** sgn
        else:
            step = sgn if new >= old else -sgn
            for h in range(min(old, new), max(old, new)):
                coeff *= Q(k) ** step
                factors[Q(-h, k)] += step
    return coeff, tuple(sorted((r, i) for r, i in factors.items() if i))


@cache
def pairings(axes):
    """All metric pairs and residual external indices, including multiplicity."""
    if not axes:
        return (((), (), 1),)
    head, *tail = axes
    out = Counter()
    for pairs, singles, v in pairings(tuple(tail)):
        out[pairs, (head, *singles)] += v
    for i, other in enumerate(tail):
        for pairs, singles, v in pairings(tuple(tail[:i] + tail[i + 1 :])):
            out[tuple(sorted(((head, other), *pairs))), singles] += v
    return tuple((a, b, v) for (a, b), v in out.items())


class MasslessDaughters:
    """Return the exact rational coefficient of the corresponding unit scalar triangle."""

    def __init__(self, mask, chart):
        if mask not in (23, 30):
            raise ValueError("expected a massless daughter of native sector 31")
        self.mask = mask
        self.s = chart[1]
        values = (Q(1), *chart)
        axes = [tuple(int(i == j) for i in range(4)) for j in range(4)]
        self.gram = [
            [sum(a * b for a, b in zip(dot(i, j), values, strict=True)) for j in axes]
            for i in axes
        ]
        null = (0, 0, 0, 0)
        # All records below use (coefficient of x, coefficient of y, external shift).
        # In 23, y=k-p1 and x=l-p1. In 30, y=k-p1 and x=k-l-p1.
        k = (0, 1, P1)
        l = (1, 0, P1) if mask == 23 else (-1, 1, null)
        dirs = {
            "k": k,
            "l": l,
            "k-l": (k[0] - l[0], k[1] - l[1], add(k[2], scale(l[2], -1))),
        }
        self.slots = (4, 2, 1, 0) if mask == 23 else (4, 1, 2, 3)
        r1, r2 = (P1, scale(P2, -1)) if mask == 23 else (P1, add(P1, P2))
        self.centers = (
            [sum(r1[i] * self.gram[i][j] for i in range(4)) for j in range(4)],
            [sum(r2[i] * self.gram[i][j] for i in range(4)) for j in range(4)],
        )
        self.forms = []
        for direction, shift, mass in LINES:
            x, y, origin = dirs[direction]
            r = add(origin, shift)
            coeff = [
                y * y + x * y,
                -x * y,
                x * x + x * y,
                *(2 * x * h for h in r),
                *(2 * y * h for h in r),
            ]
            const = (
                sum(r[i] * r[j] * self.gram[i][j] for i in range(4) for j in range(4))
                - mass
            )
            self.forms.append(self.affine(coeff, const))
        for (x, y, r), axis in ((k, 2), (k, 3), (l, 1)):
            coeff = [0] * 11
            coeff[3 + axis] = x
            coeff[7 + axis] = y
            self.forms.append(
                self.affine(coeff, sum(r[j] * self.gram[j][axis] for j in range(4)))
            )
        self.moments = cache(self.moment)
        self.expansions = cache(self.expand)

    @staticmethod
    def affine(coeff, const):
        forms = {(i,): v for i, v in enumerate(coeff) if v}
        if const:
            forms[()] = const
        return forms

    def expand(self, numerators):
        if not numerators:
            return {(): 1}
        first, *rest = numerators
        out = Counter()
        for w, v in self.expansions(tuple(rest)).items():
            for factors, c in self.forms[first].items():
                out[tuple(sorted(w + factors))] += v * c
        return {k: v for k, v in out.items() if v}

    def moment(self, a, b, c, d, x_power, x_axes, y_axes):
        terms = Counter()
        for pairs, singles, mult in pairings(y_axes):
            j = len(pairs)
            inn = mult * prod(self.gram[i][k] for i, k in pairs)
            if not inn:
                continue
            m = x_power + j
            axes = tuple(sorted(x_axes + singles))
            rank = len(axes)
            for outer, remaining, count in pairings(axes):
                p = len(outer)
                coeff = inn * count * prod(self.gram[i][k] for i, k in outer)
                if not coeff:
                    continue
                # Expand the unpaired tensor legs in beta_1 R1 + beta_2 R2.
                assigned = [1]
                for z in remaining:
                    left, right = (r[z] for r in self.centers)
                    vals = [0] * (len(assigned) + 1)
                    for i, v in enumerate(assigned):
                        vals[i] += v * left
                        vals[i + 1] += v * right
                    assigned = vals
                norm = coeff * self.s ** (4 - a - b - c - d + m + p)
                for i, k in enumerate(assigned):
                    if k:
                        pref, factors = rational_kernel(
                            self.mask, a, b, c, d, len(y_axes), j, m, rank, p, i
                        )
                        terms[factors] += norm * k * pref
        return {k: v for k, v in terms.items() if v}

    def reduction(self, word):
        if {i for i, v in enumerate(word) if v > 0} != set(self.slots):
            raise ValueError("word does not have the requested four propagators")
        a, b, c, d = (word[i] for i in self.slots)
        nums = tuple(i for i, n in enumerate(word) for _ in range(-n))
        coeffs = Counter()
        for mon, coeff in self.expansions(nums).items():
            aa, bb = a - mon.count(0), b - mon.count(1)
            if min(aa, bb) <= 0:
                continue  # Inner single-denominator tensor tadpole.
            xx = tuple(i - 3 for i in mon if 3 <= i < 7)
            yy = tuple(i - 7 for i in mon if i >= 7)
            for k, v in self.moments(aa, bb, c, d, mon.count(2), xx, yy).items():
                coeffs[k] += v * coeff
        return simplify(coeffs)
