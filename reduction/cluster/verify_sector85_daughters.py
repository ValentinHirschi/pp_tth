"""Independent tensor-bubble integration, outer Euler IBP and pinched sunset check for sector 85."""

import argparse
import json
from pathlib import Path
from dotted_null_pair_scalars import contour
from collections import Counter
from functools import cache
from fractions import Fraction as Q
from math import prod
from time import perf_counter

from sector85_daughters import (
    Sources,
    induced_weights,
    mask,
    mp,
    node_values,
    number,
    point_charts,
    relative,
    require_unit_outer_lines,
    upper_gauss,
)
from massless_triangle_daughters import MasslessDaughters, pairings


class Tensor:
    def __init__(self, chart, epsilon):
        self.e = epsilon
        self.half = 2 - epsilon
        self.z = number(chart[5])
        # For both sectors 23 and 85, x=l-p1 and v=k-p1. Only the native
        # numerator expansion and Gram matrix of this object are used here.
        self.forms = MasslessDaughters(23, chart)
        self.gram = self.forms.gram
        self.p2 = self.gram[1]
        self.q = [b - a for a, b in zip(self.p2, self.gram[3], strict=True)]  # pbar-p2
        self.outer = cache(self.outer_moment)
        self.pinch = cache(self.sunset)
        self.functions = cache(self.sunset_function)
        self.expanded = cache(self.shift)
        self.moments = cache(self.bubble_moment)
        self.inner = cache(self.inner_factor)

    def shift(self, axes):
        # Expand each x.e = Y.e + p2.e, Y=l-P, to expose homogeneous numerators.
        out = {(): 1}
        for i in axes:
            terms = Counter()
            for present, coef in out.items():
                terms[present] += coef * self.p2[i]
                terms[present + (i,)] += coef
            out = {k: v for k, v in terms.items() if v}
        return out

    def sunset_function(self, l, b, j, n):
        nu = l + self.e
        h = self.half
        g = nu + b - h - j
        return (
            (-1) ** (b + j)
            * mp.gammaprod([g, h - nu + j + n], [b, h + j + n])
            * upper_gauss(g, nu, h + j + n, self.z)
            / 2**j
        )

    def sunset(self, l, b, axes):
        value = 0
        for pairs, singles, count in pairings(axes):
            metric = count * prod(self.gram[i][k] for i, k in pairs)
            if not metric:
                continue
            # In the massive two-point integral the mean of Y is -p2-(1-beta)Q.
            poly = [1]
            for i in singles:
                out = [0] * (len(poly) + 1)
                for n, v in enumerate(poly):
                    out[n] -= v * self.p2[i]
                    out[n + 1] -= v * self.q[i]
                poly = out
            for n, v in enumerate(poly):
                if v:
                    value += number(metric * v) * self.functions(l, b, len(pairs), n)
        return value

    def outer_moment(self, l, axes):
        nu = l + self.e
        return sum(
            number(coeff)
            * (-nu * self.pinch(l + 1, 1, y) + self.pinch(l, 2, y))
            / (2 * self.half + len(y) - nu - 3)
            for y, coeff in self.expanded(axes).items()
        )

    def inner_factor(self, c, d, j, n):
        h = self.half
        return (
            (-1) ** (c + d)
            * mp.gammaprod(
                [c + d - h - j, h - c + j + n, h - d + j],
                [c, d, 2 * h - c - d + 2 * j + n],
            )
            / 2**j
        )

    def bubble_moment(self, c, d, power, outer, inner):
        result = 0
        for pairs, singles, count in pairings(inner):
            metric = count * prod(self.gram[i][k] for i, k in pairs)
            if not metric:
                continue
            j, n = len(pairs), len(singles)
            l = c + d - 2 - power - j
            coeff = (-1) ** (power + j) * number(metric) * self.inner(c, d, j, n)
            result += coeff * self.outer(l, tuple(sorted(outer + singles)))
        return result

    def evaluate(self, word):
        require_unit_outer_lines(word)
        nums = tuple(i for i, n in enumerate(word) for _ in range(-n))
        total = 0
        for mon, coef in self.forms.expansions(nums).items():
            c, d = word[4] - mon.count(0), word[2] - mon.count(1)
            if min(c, d) <= 0:
                continue  # Massless single-denominator tensor tadpole.
            outer = tuple(i - 3 for i in mon if 3 <= i < 7)
            inner = tuple(i - 7 for i in mon if i >= 7)
            total += number(coef) * self.moments(c, d, mon.count(2), outer, inner)
        return total


def check(chart, eps):
    start = perf_counter()
    doc, _ = induced_weights()
    words = sorted(tuple(r[0]) for r in doc["four_line_induced"] if mask(r[0]) == 85)
    sch = Sources(chart)
    rules = [sch.rule(w) for w in words]
    keys = sorted(set().union(*(row.keys() for row in rules)))
    raw = dict(zip(keys, node_values(keys, eps, number(chart[5])), strict=True))
    reducer = Tensor(chart, eps)
    worst = mp.mpf(0)
    for w, row in zip(words, rules, strict=True):
        direct = reducer.evaluate(w)
        schwinger = mp.fsum(number(v) * raw[k] for k, v in row.items())
        gap = relative(direct, schwinger)
        if gap > mp.mpf("1e-54"):
            raise ArithmeticError(
                (w, mp.nstr(gap, 8), mp.nstr(direct, 18), mp.nstr(schwinger, 18))
            )
        worst = max(gap, worst)
    print(
        "independent tensor, pinched-sunset and Schwinger checks",
        len(words),
        "max scaled difference",
        mp.nstr(worst, 12),
        "seconds",
        perf_counter() - start,
        flush=True,
    )


def compare_laurent(path):
    start = perf_counter()
    inp = json.loads(path.read_bytes())
    mp.mp.dps = 93
    radius = mp.mpf(".00031")
    phases = [mp.expj(2 * mp.pi * (j + mp.mpf(".29")) / 29) for j in range(29)]
    chart = tuple(map(Q, inp["chart"]))
    known = point_charts().get(inp["point"])
    if known is not None and known != chart:
        raise ValueError("endpoint coordinates disagree with the native event")
    expected = sorted(
        tuple(r[0])
        for r in induced_weights()[0]["four_line_induced"]
        if mask(r[0]) == 85
    )
    if [tuple(r["word"]) for r in inp["words"]] != expected or inp[
        "scalar_orders"
    ] != list(range(-4, 2)):
        raise ValueError("incomplete sector-85 labels or Laurent depth")
    words = [tuple(r["word"]) for r in inp["words"]]
    samples = []
    for p in phases:
        loop = Tensor(chart, radius * p)
        samples.append([loop.evaluate(w) for w in words])
    checks = []
    for v, r in zip(zip(*samples), inp["words"], strict=True):
        for n, q in zip(inp["scalar_orders"], r["laurent"], strict=True):
            a = contour(v, phases, radius, n)
            checks.append(relative(a, mp.mpc(*q)))
    worst = max(checks)
    if worst > mp.mpf("5e-36"):
        raise ValueError((inp["point"], mp.nstr(worst, 12)))
    out = {
        "point": inp["point"],
        "independent_routing": "inner Feynman tensor bubble, homogeneous outer Euler IBP onto tensor sunsets",
        "orders": inp["scalar_orders"],
        "checks": len(checks),
        "max_scaled_difference": mp.nstr(worst, 14),
        "digits": 93,
        "nodes": 29,
        "radius": str(radius),
        "wall_seconds": perf_counter() - start,
    }
    print(out, flush=True)
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path, nargs="+")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    mp.mp.dps = 82
    charts = point_charts()
    check(charts["500_GeV"], mp.mpf(1) / 7)
    check(charts["fixed_mass_paper1"], -mp.mpf(2) / 13)
    reports = [compare_laurent(path) for path in args.inputs]
    args.output.write_text(json.dumps(reports, indent=2) + "\n")
