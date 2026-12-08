"""Check null-pair tensors by integrating two momentum-space tensor loops and reversing the Euler integrals."""

from collections import Counter
import argparse
import json
from fractions import Fraction as Q
from functools import cache
from math import comb, factorial, prod
from pathlib import Path
from time import perf_counter

import mpmath as mp
from build_massless_four_line import mul
from dotted_null_pair_scalars import contour
from induced_null_pair import (
    MASKS,
    ORDERS,
    NativeSources,
    endpoints,
    node_values,
    requests,
)
from evaluate_fractional_triangle import point_charts
from massless_triangle_daughters import pairings
from null_pair_four_line import sectors
from three_line_sunsets import LINES, P1, P2, add, dot
from sunset_integrals import number
from verify_three_line_sunsets import relative


class TensorRules:
    """Use x=l-p1-t p2 and y=l-k-t p2. The massless bubble has lines y² and (y-x)²."""

    def __init__(self, sector, chart):
        self.order = sectors()[sector][1]
        coords = (Q(1), *chart)
        axes = [tuple(int(i == j) for j in range(4)) for i in range(4)]
        self.gram = [
            [sum(v * c for v, c in zip(dot(i, j), coords, strict=True)) for j in axes]
            for i in axes
        ]
        self.q0 = add(P1, LINES[self.order[3]][1])
        self.qdot = tuple(self.product(self.q0, v) for v in axes)
        self.forms = [self.native_factor(i) for i in range(11)]
        self.expand = cache(self.expansion)
        self.outer = cache(self.outer_contractions)
        self.reduce_monomial = cache(self.tensor_monomial)

    def product(self, u, v):
        return sum(
            a * b * self.gram[i][j] for i, a in enumerate(u) for j, b in enumerate(v)
        )

    def native_factor(self, index):
        # Formal indices denote U=y², V=(y-x)², W=x², x.e_i, y.e_i and t.
        out = Counter()
        if index >= 8:
            axis = (2, 3, 1)[index - 8]
            out[()] = self.gram[0][axis]
            out[(3 + axis,)] = 1
            if index < 10:
                out[(7 + axis,)] = -1
            return out
        kind, shift, mass = LINES[index]
        if kind == "k-l":
            base = shift
            out[(0,)] = 1
            for i, v in enumerate(base):
                out[(7 + i,)] = -2 * v
            out[(8, 11)] = 2
            out[(11,)] = -2 * self.product(base, P2)
        else:
            base = add(P1, shift)
            is_outer = kind == "l"
            out[(2 if is_outer else 1,)] = 1
            for i, v in enumerate(base):
                out[(3 + i,)] = 2 * v
                if not is_outer:
                    out[(7 + i,)] = -2 * v
            if is_outer:
                out[(4, 11)] = 2
                out[(11,)] = 2 * self.product(base, P2)
        out[()] = self.product(base, base) - mass
        return {k: v for k, v in out.items() if v}

    def expansion(self, numerators):
        if not numerators:
            return {(): 1}
        return mul(self.forms[numerators[0]], self.expand(numerators[1:]))

    def metrics(self, pairs):
        return prod(self.gram[i][j] for i, j in pairs)

    def outer_contractions(self, axes):
        rules = Counter()
        for pairs, singles, count in pairings(axes):
            scale = count * self.metrics(pairs)
            if not scale:
                continue
            poly = [scale]
            for i in singles:
                new = [0] * (len(poly) + 1)
                for n, v in enumerate(poly):
                    new[n] += v * self.qdot[i]
                    new[n + 1] += v * self.gram[1][i]
                poly = new
            for i, v in enumerate(poly):
                rules[len(pairs), len(singles), i] += v
        return {k: v for k, v in rules.items() if v}

    def tensor_monomial(self, a, c, w, x_axes, y_axes):
        result = Counter()
        for pairs, singles, count in pairings(y_axes):
            scale = count * self.metrics(pairs)
            if not scale:
                continue
            axes = tuple(sorted(x_axes + singles))
            for (p, n, q), v in self.outer(axes).items():
                result[a, c, len(pairs), len(singles), w, p, n, q] += scale * v
        return {k: v for k, v in result.items() if v}

    def rule(self, word):
        a0, b0, c0, mass = (word[i] for i in self.order)
        if (
            mass != 1
            or min(a0, b0, c0) < 1
            or any(p > 0 and i not in self.order for i, p in enumerate(word))
        ):
            raise ValueError(
                "the null-pair tensor rule needs one unit massive singleton and three massless lines"
            )
        numerators = tuple(i for i, p in enumerate(word) for _ in range(-p))
        factor = Q(factorial(a0 + b0 - 1), factorial(a0 - 1) * factorial(b0 - 1))
        result = Counter()
        for mon, coef in self.expand(numerators).items():
            a, c = a0 + b0 - mon.count(0), c0 - mon.count(1)
            if min(a, c) <= 0:
                continue  # Polynomial tensor tadpole.
            x = tuple(i - 3 for i in mon if 3 <= i < 7)
            y = tuple(i - 7 for i in mon if 7 <= i < 11)
            for key, sc in self.reduce_monomial(a, c, mon.count(2), x, y).items():
                power = key[-1] + mon.count(11) + b0 - 1
                for j in range(a0):
                    result[(*key[:-1], power + j)] += (
                        factor * coef * sc * (-1) ** j * comb(a0 - 1, j)
                    )
        return {k: v for k, v in result.items() if v}


class ReversedEuler:
    """Integrate t first at fixed Euler parameter. Continue each endpoint explicitly in 1/z on the cut."""

    def __init__(self, e, z):
        self.e = e
        self.z = tuple(map(number, z))
        self.gauss = cache(self.at_endpoint)
        self.moment = cache(self.integrated)
        self.gamma = cache(lambda n, p: mp.gamma(n + p * e))
        self.prefactor = cache(self.tensor_prefactor)

    def at_endpoint(self, a, b, c, k):
        A, B, C = a + 2 * self.e, b + self.e, c - self.e
        z = self.z[k]
        if z == 1:
            return mp.gammaprod([C, C - A - B], [C - A, C - B])
        if z < 1:
            return mp.hyp2f1(A, B, C, z)
        log = mp.log(z) - mp.j * mp.pi

        def branch(x, y):
            return (
                mp.gammaprod([C, y - x], [y, C - x])
                * mp.exp(-x * log)
                * mp.hyp2f1(x, 1 - C + x, 1 - y + x, 1 / z)
            )

        return branch(A, B) + branch(B, A)

    def integrated(self, a, b, c, n):
        z0, z1 = self.z
        if z0 == z1:
            return self.gauss(a, b, c, 0) / (n + 1)
        A, B, C = a + 2 * self.e, b + self.e, c - self.e
        # After t integration the two endpoints carry beta-density shifts.
        ratios = [mp.mpf(1)]
        for i in range(1, n + 2):
            ratios.append(ratios[-1] * (C - i) / (B - i))
        left = ratios[n + 1] * self.gauss(a - n - 1, b - n - 1, c - n - 1, 0)
        terms = []
        for j in range(n + 1):
            right = mp.fsum(
                comb(n - j, l)
                * (-z0) ** l
                * ratios[n + 1 - l]
                * self.gauss(a - j - 1, b - n - 1 + l, c - n - 1 + l, 1)
                for l in range(n - j + 1)
            )
            terms.append((-1) ** j * comb(n, j) * (left - right) / (j + 1 - A))
        return mp.fsum(terms) / (z1 - z0) ** (n + 1)

    def tensor_prefactor(self, a, c, j, n, w, p, singles):
        g = self.gamma
        nu = a + c - 2 - j - w
        first = nu - 1 - p
        sign = (-1) ** (a + c + j + w + 1 + p + singles)
        inner = (
            g(a + c - 2 - j, 1)
            * g(2 - a + j + n, -1)
            * g(2 - c + j, -1)
            / (factorial(a - 1) * factorial(c - 1) * g(4 - a - c + 2 * j + n, -2))
        )
        outer = g(first, 2) * g(2 - nu + p + singles, -2) / g(2 + p + singles, -1)
        return sign * inner * outer / 2 ** (j + p), first, nu, 2 + p + singles

    def value(self, key):
        scale, a, b, c = self.prefactor(*key[:-1])
        return scale * self.moment(a, b, c, key[-1])


def check_point(doc):
    mp.mp.dps = 96
    start = perf_counter()
    chart = tuple(map(Q, doc["chart"]))
    if doc["point"] in point_charts() and chart != point_charts()[doc["point"]]:
        raise ValueError("incompatible event coordinates")
    expected, _ = requests()
    if doc["scalar_orders"] != list(ORDERS):
        raise ValueError("wrong Laurent depth")
    radius = mp.mpf(".00031")
    phases = [mp.expj(2 * mp.pi * (i + mp.mpf(".29")) / 29) for i in range(29)]
    stats = {}
    for sector in MASKS:
        then = perf_counter()
        entries = doc["sectors"][str(sector)]["words"]
        words = [tuple(r["word"]) for r in entries]
        if words != expected[sector]:
            raise ValueError("incompatible native tensor labels")
        tensor = TensorRules(sector, chart)
        rows = [tensor.rule(w) for w in words]
        keys = sorted(set().union(*(r.keys() for r in rows)))
        idx = {k: i for i, k in enumerate(keys)}
        matrix = [[(idx[k], number(c)) for k, c in r.items()] for r in rows]
        built = perf_counter()
        samples = []
        for phase in phases:
            at = ReversedEuler(phase * radius, endpoints(sector, chart))
            samples.append([at.value(key) for key in keys])
        jets = [
            [contour(v, phases, radius, n) for n in ORDERS]
            for v in zip(*samples, strict=True)
        ]
        worst = mp.mpf(0)
        count = 0
        for row, record in zip(matrix, entries, strict=True):
            for i, ref in enumerate(record["laurent"]):
                x = mp.fsum(c * jets[k][i] for k, c in row)
                worst = max(worst, relative(x, mp.mpc(*ref)))
                count += 1
        if worst > mp.mpf("2e-35") or count != 2142:
            raise ValueError(
                (
                    sector,
                    "independent tensor or physical-sheet disagreement",
                    mp.nstr(worst, 12),
                    count,
                )
            )
        stats[str(sector)] = {
            "checks": count,
            "largest_scaled_difference": mp.nstr(worst, 14),
            "functions": len(keys),
            "exact_tensor_build_seconds": built - then,
            "total_seconds": perf_counter() - then,
        }
    stats["end_to_end_seconds"] = perf_counter() - start
    return stats


def holdout(name, e):
    mp.mp.dps = 86
    chart = point_charts()[name]
    words, _ = requests()
    report = {}
    for sec in MASKS:
        start = perf_counter()
        tensor = TensorRules(sec, chart)
        rules = [tensor.rule(w) for w in words[sec]]
        calls = ReversedEuler(e, endpoints(sec, chart))
        keys = set().union(*(r.keys() for r in rules))
        val = {k: calls.value(k) for k in keys}
        native = NativeSources(sec, chart)
        source = [native.rule(w) for w in words[sec]]
        keys = sorted(set().union(*(r.keys() for r in source)))
        ref = dict(zip(keys, node_values(keys, e, endpoints(sec, chart)), strict=True))
        gaps = [
            relative(
                mp.fsum(number(c) * val[k] for k, c in row.items()),
                mp.fsum(number(c) * ref[k] for k, c in other.items()),
            )
            for row, other in zip(rules, source, strict=True)
        ]
        if max(gaps) > mp.mpf("1e-61"):
            raise ValueError(
                ("finite-regulator tensor check", sec, mp.nstr(max(gaps), 12))
            )
        report[str(sec)] = {
            "words": len(gaps),
            "maximum_scaled_difference": mp.nstr(max(gaps), 14),
            "seconds": perf_counter() - start,
        }
    return report


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("points", type=Path, nargs="+")
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    mp.mp.dps = 86
    at = {}
    for name, eps in (("500_GeV", Q(1, 7)), ("fixed_mass_paper1", Q(-2, 13))):
        at[name] = {"epsilon": str(eps), "sectors": holdout(name, number(eps))}
    checks = {}
    for path in args.points:
        doc = json.loads(path.read_bytes())
        if doc["point"] in checks:
            raise ValueError("duplicate scalar point")
        checks[doc["point"]] = check_point(doc)
    args.output.write_text(
        json.dumps({"finite_regulator": at, "Laurent": checks}, indent=2) + "\n"
    )
