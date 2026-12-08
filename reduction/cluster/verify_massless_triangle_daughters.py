"""Independent Schwinger-parameter derivatives for dotted massless four-line tensors."""

import argparse
import json
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import combinations
from math import factorial, prod
from pathlib import Path
from time import perf_counter

from build_massless_four_line import mul
from massless_triangle_daughters import MasslessDaughters
from shared_nonplanar_requests import mask
from shared_triangle_chain import read_gzip
from verify_massless_four_line import forms, integral_ratio
from verify_shared_triangle_chain import value


def evaluate(rule, e):
    if not rule:
        return 0
    return value(tuple(map(Q, rule["epsilon_numerator"])), e) / prod(
        (e - Q(r)) ** n for r, n in rule["epsilon_denominator_roots"]
    )


@cache
def partitions(markers):
    out = {}
    for size in range(len(markers) + 1):
        for indices in combinations(range(len(markers)), size):
            part = tuple(markers[i] for i in indices)
            out[part] = tuple(v for i, v in enumerate(markers) if i not in indices)
    return tuple(out.items())


def binom(x, n):
    return prod((x - i) for i in range(n)) / factorial(n) if n else Q(1)


class SchwingerSources:
    """Extract mixed numerator-source coefficients of the two Symanzik polynomials."""

    def __init__(self, inputs):
        self.inputs = inputs
        self.powers = cache(self.power)
        self.terms = cache(self.coefficients)

    def power(self, which, j, markers):
        if not j:
            return {(): 1} if not markers else {}
        result = Counter()
        for key, left in partitions(markers):
            if key in self.inputs[which] and len(left) >= j - 1:
                result.update(
                    mul(self.inputs[which][key], self.powers(which, j - 1, left))
                )
        return {k: v for k, v in result.items() if v}

    def coefficient_polynomials(self, markers):
        terms = defaultdict(Counter)
        for us, fs in partitions(markers):
            for j in range(len(us) + 1):
                u = self.powers(0, j, us)
                if not u:
                    continue
                for k in range(len(fs) + 1):
                    f = self.powers(1, k, fs)
                    if f:
                        terms[j, k].update(mul(u, f))
        return terms

    def coefficients(self, markers):
        terms = self.coefficient_polynomials(markers)
        return [
            (
                j,
                k,
                [
                    (tuple(mon.count(i) for i in range(4)), c)
                    for mon, c in p.items()
                    if c
                ],
            )
            for (j, k), p in terms.items()
        ]


class Schwinger(SchwingerSources):
    def __init__(self, m, chart):
        self.order, self.shape = (
            ([0, 1, 2, 4], "AB") if m == 23 else ([2, 3, 1, 4], "B")
        )
        self.s = chart[1]
        u, f, self.labels = forms(self.order, chart)
        inputs = []
        for poly in (u, f):
            parts = defaultdict(dict)
            for monomial, c in poly.items():
                marker = tuple(i for i in monomial if i >= 4)
                if marker:
                    parts[marker][tuple(i for i in monomial if i < 4)] = c
            inputs.append(parts)
        super().__init__(inputs)

    def evaluate(self, word, e):
        markers = tuple(
            sorted(self.labels[i] for i, v in enumerate(word) for _ in range(-v))
        )
        dots = tuple(word[i] - 1 for i in self.order)
        delta = len(markers) - sum(dots)
        norm = Q(
            (-1) ** sum(dots) * prod(factorial(n) for n in Counter(markers).values()),
            prod(factorial(i) for i in dots),
        )
        a, b = 3 * e - 2 - delta, delta - 2 * e
        total = 0
        for j, k, terms in self.terms(markers):
            c = binom(a, j) * binom(b, k) * (-self.s) ** (delta - k)
            for powers, v in terms:
                exps = tuple(x + y for x, y in zip(powers, dots, strict=True))
                total += c * v * integral_ratio(self.shape, e, delta, j, k, exps)
        return norm * total


def verify(path):
    clock = perf_counter()
    weights, _ = read_gzip(path)
    runs = []
    for c, e in (
        ([Q(2, 3), 7, -2, -3, -5, -4], Q(3, 11)),
        ([Q(5, 9), -11, 3, -8, -6, 2], Q(-2, 13)),
    ):
        chart = tuple(map(Q, c))
        for m in (23, 30):
            start = perf_counter()
            direct = Schwinger(m, chart)
            loop = MasslessDaughters(m, chart)
            checked = rank = 0
            for w, *_ in weights["four_line_induced"]:
                if mask(w) != m:
                    continue
                got = evaluate(loop.reduction(w), e)
                ref = direct.evaluate(w, e)
                if got != ref:
                    raise ValueError(
                        f"independent Schwinger derivative differs in {w}, epsilon={e}: {got} vs {ref}"
                    )
                checked += 1
                rank = max(
                    rank, sum(-min(0, n) * (2 if i < 8 else 1) for i, n in enumerate(w))
                )
            runs.append(
                {
                    "mask": m,
                    "chart": list(map(str, chart)),
                    "epsilon": str(e),
                    "exact_tensor_identities": checked,
                    "maximum_native_Lorentz_rank": rank,
                    "seconds": perf_counter() - start,
                }
            )
    return {"checks": runs, "in_process_seconds": perf_counter() - clock}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("weights", type=Path)
    args = p.parse_args()
    print(json.dumps(verify(args.weights), indent=2))
