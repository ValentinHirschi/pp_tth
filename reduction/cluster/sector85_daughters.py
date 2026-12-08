"""Expand sector 85 in sources for the numerator, integrate each Schwinger monomial."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import cache
from math import factorial, prod
from pathlib import Path
from time import perf_counter
import argparse
import json

import mpmath as mp
from dotted_null_pair_scalars import contour
from evaluate_fractional_triangle import point_charts
from evaluate_three_line_sunsets import text_pair
from light_box_direct import fixture
from project_undotted_daughters import induced_weights
from shared_nonplanar_requests import mask
from sunset_integrals import number
from verify_massless_four_line import forms
from verify_massless_triangle_daughters import SchwingerSources, binom
from verify_three_line_sunsets import massive_integral, relative, upper_gauss

ORDER = (0, 6, 4, 2)  # A=(l-P)^2, B=(l-P+ptbar)^2-1, K=(k-p1)^2, C=(k-l)^2.


class DaughterExpansion(SchwingerSources):
    order = ORDER
    symmetric_tail = True

    @staticmethod
    def source_terms(u, f):
        inputs = []
        for poly in (u, f):
            parts = defaultdict(dict)
            for monomial, coefficient in poly.items():
                source = tuple(i for i in monomial if i >= 4)
                if source:
                    parts[source][tuple(i for i in monomial if i < 4)] = coefficient
            inputs.append(parts)
        return inputs

    def coefficients(self, markers):
        polynomials = self.coefficient_polynomials(markers)
        return [
            (
                j,
                k,
                [
                    (
                        tuple(m.count(i) for i in range(4)),
                        tuple(v - 4 for v in m if v >= 4),
                        c,
                    )
                    for m, c in poly.items()
                    if c
                ],
            )
            for (j, k), poly in polynomials.items()
        ]

    def integral(self, word):
        markers = tuple(
            sorted(self.labels[i] for i, n in enumerate(word) for _ in range(-n))
        )
        dots = tuple(word[i] - 1 for i in self.order)
        delta = len(markers) - sum(dots)
        norm = Q(
            (-1) ** sum(dots) * prod(factorial(n) for n in Counter(markers).values()),
            prod(factorial(d) for d in dots),
        )
        out = Counter()
        for j, k, terms in self.terms(markers):
            for exps, atoms, weight in terms:
                x, y, t, u = (a + b for a, b in zip(exps, dots, strict=True))
                # Only the exchangeable bubble lines of sector 85 have a symmetric beta integral.
                if self.symmetric_tail and t > u:
                    t, u = u, t
                out[(delta, j, k, x, y, t, u), atoms] += norm * weight
        return {key: value for key, value in out.items() if value}

    def rule(self, word):
        return {
            key: coefficient for (key, _), coefficient in self.integral(word).items()
        }


class Sources(DaughterExpansion):
    def __init__(self, chart):
        u, f, self.labels = forms(ORDER, chart)
        if {t: v for t, v in u.items() if max(t) < 4} != dict.fromkeys(
            [(0, 2), (0, 3), (1, 2), (1, 3), (2, 3)], 1
        ):
            raise ValueError("unexpected sector-85 first Symanzik polynomial")
        expected = {(1, 1, 2): 1, (1, 1, 3): 1, (1, 2, 3): 1 - chart[5]}
        if {t: v for t, v in f.items() if max(t) < 4} != {
            t: v for t, v in expected.items() if v
        }:
            raise ValueError("native F disagrees with the on-shell and null shifts")
        super().__init__(self.source_terms(u, f))


def node_values(keys, epsilon, z):
    @cache
    def gamma(a, b):
        return mp.gamma(a + b * epsilon)

    @cache
    def gauss(a, b, c):
        return upper_gauss(a + 2 * epsilon, b + epsilon, c - epsilon, z)

    @cache
    def derivatives(delta, j, k):
        return (
            gamma(-delta, 2)
            * binom(3 * epsilon - 2 - delta, j)
            * binom(delta - 2 * epsilon, k)
        )

    result = []
    for delta, j, k, x, y, t, u in keys:
        # Gauge t+u=1, v=tu. The two polynomials are U=x+y+v and F=y[y+(1-z)v].
        # Integrate x over [0,infty), set y=v*q, then use beta integrals in t and
        # 1/(1+q). Lower-case symbols here hold integer offsets of gamma arguments.
        ell = 1 + delta + j - x
        lam = k - delta
        p = 1 + y - lam
        c = 1 + j + k - x
        s = c - p
        bt, bu = 1 + t - s, 1 + u - s
        beta_x = factorial(x) * gamma(ell, -3) / gamma(ell + 1 + x, -3)
        beta_in = gamma(bt, -1) * gamma(bu, -1) / gamma(bt + bu, -2)
        beta_q = gamma(p, -2) * gamma(s, 1) / gamma(c, -1)
        result.append(
            derivatives(delta, j, k) * beta_x * beta_in * beta_q * gauss(lam, s, c)
        )
    return result


def require_unit_outer_lines(word):
    if len(word) != 11 or mask(word) != 85 or word[0] != 1 or word[6] != 1:
        raise ValueError(
            "the sector-85 pinch identity requires unit powers on both outer lines"
        )


def pinched_scalar(word, z, epsilon):
    # Outer Euler IBP along y=l-P. 2y.(y+p2)=A+T; 2y.(y+ptbar)=A+B.
    require_unit_outer_lines(word)
    if min(word) < 0:
        raise ValueError("the scalar pinch identity requires a numerator-free integral")
    c, d = word[4], word[2]
    h = 2 - epsilon
    alpha = c + d - h
    return (
        massive_integral(2, c, d, z, epsilon, gauss=upper_gauss)
        + c
        * (h - c - 1)
        / (2 * h - c - d - 1)
        * massive_integral(1, c + 1, d, z, epsilon, gauss=upper_gauss)
    ) / (2 * h - alpha - 3)


def run(args):
    mp.mp.dps = args.digits
    start = perf_counter()
    known = point_charts()
    chart = (
        tuple(Q(v) for v in args.chart.split(",")) if args.chart else known[args.point]
    )
    if len(chart) != 6 or chart[5] == 1:
        raise ValueError("supply six chart coordinates with nondegenerate t24")
    point = next((key for key, coords in known.items() if coords == chart), "custom")
    z = number(chart[5])
    data, digest = induced_weights()
    words = sorted(
        tuple(row[0]) for row in data["four_line_induced"] if mask(row[0]) == 85
    )
    if len(words) != 394 or sum(max(w) > 1 for w in words) != 366:
        raise ValueError("unexpected sector-85 daughter support")
    ready = perf_counter()
    if args.table:
        from generic_sector85_daughters import read_specialized

        rules = read_specialized(args.table, chart, words)
    else:
        graph = Sources(chart)
        rules = [graph.rule(w) for w in words]
    keys = sorted(set().union(*(row.keys() for row in rules)))
    positions = {k: i for i, k in enumerate(keys)}
    matrix = [[(positions[k], number(x)) for k, x in row.items()] for row in rules]
    built = perf_counter()
    print(
        "built",
        len(words),
        "words",
        len(keys),
        "kernels",
        sum(map(len, matrix)),
        "cells",
        round(built - ready, 3),
        "s",
        flush=True,
    )
    # Check the whole assembled parameter map for all incoming scalar powers at a
    # separate regulator using an outer momentum-space IBP onto dotted sunsets.
    hold = mp.mpf(1) / 7
    hv = node_values(keys, hold, z)
    gaps = [
        relative(mp.fsum(v * hv[i] for i, v in row), pinched_scalar(w, z, hold))
        for w, row in zip(words, matrix, strict=True)
        if min(w) >= 0
    ]
    if max(gaps) > mp.mpf("1e-56") or len(gaps) != 6:
        raise ValueError(("pinched sunset control", list(map(str, gaps))))
    checked = perf_counter()
    radius = mp.mpf(args.radius)
    phases = [
        mp.expj(2 * mp.pi * (j + mp.mpf(".17")) / args.nodes) for j in range(args.nodes)
    ]
    node_table = [node_values(keys, radius * p, z) for p in phases]
    integrated = perf_counter()
    orders = tuple(range(-5, 2))
    jets = [
        [contour(column, phases, radius, n) for n in orders]
        for column in zip(*node_table)
    ]
    results = [
        [mp.fsum(v * jets[i][j] for i, v in row) for j in range(len(orders))]
        for row in matrix
    ]
    if max(abs(row[0]) for row in results) > mp.mpf("1e-38"):
        raise ValueError("unexpected fifth-order pole")
    comparisons = []
    if point in known:
        previous = fixture("fractional-triangle-four-line-physical.json.gz")["points"][
            point
        ]
        reference = {tuple(r["word"]): r["laurent"] for r in previous["tensors"]}
        comparisons = [
            relative(a, mp.mpc(*b))
            for w, row in zip(words, results, strict=True)
            if max(w) == 1
            for a, b in zip(row[3:6], reference[w], strict=True)
        ]
        if max(comparisons) > mp.mpf("1e-17"):
            raise ValueError(("unit-power tensor regression", str(max(comparisons))))
    done = perf_counter()
    out = {
        "point": point,
        "chart": list(map(str, chart)),
        "source_weights_digest": digest,
        "scalar_orders": orders[1:],
        "words": [
            {"word": w, "laurent": list(map(text_pair, row[1:]))}
            for w, row in zip(words, results, strict=True)
        ],
        "checks": {
            "pinched_scalar_holdouts": len(gaps),
            "max_relative_pinched_scalar": mp.nstr(max(gaps), 12),
            "archived_undotted_orders": len(comparisons),
            "max_scaled_undotted": mp.nstr(max(comparisons), 12)
            if comparisons
            else None,
            "max_abs_fifth_pole": mp.nstr(max(abs(row[0]) for row in results), 12),
        },
        "parameters": [args.digits, args.nodes, args.radius],
        "distinct_kernels": len(keys),
        "nonzero_cells": sum(map(len, matrix)),
    }
    timing = {
        "read_and_route": ready - start,
        "build_rules_at_chart": built - ready,
        "independent_scalar_control": checked - built,
        "integrate_contour_nodes": integrated - checked,
        "Laurent_and_undotted_checks": done - integrated,
        "total": done - start,
    }
    args.output.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    print(json.dumps({"timing": timing, "validation": out["checks"]}), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    p.add_argument("--point", choices=tuple(point_charts()), default="500_GeV")
    p.add_argument(
        "--chart",
        help="comma-separated h,s,t13,t14,t23,t24, overriding the named point",
    )
    p.add_argument("--nodes", type=int, default=24)
    p.add_argument("--digits", type=int, default=82)
    p.add_argument("--radius", default="0.00042")
    p.add_argument(
        "--table",
        type=Path,
        help="specialize a compiled fixed-mass or variable-mass table",
    )
    run(p.parse_args())
