"""Verify the exact two-master contraction by evaluating each daughter separately."""

import argparse
import gzip
import json
from collections import Counter
from fractions import Fraction as Q
from math import prod
from pathlib import Path
from time import perf_counter

from shared_nonplanar_requests import mask
from shared_triangle_chain import triangle_equation
from verify_shared_triangle_chain import value


def check_unit_corner(point):
    chart = list(map(Q, point["chart"]))
    unit = (1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0)
    dots = {(1, 1, 2, 0, 1): -1, (1, 1, 1, 0, 2): -1, (0, 1, 1, 1, 2): 2}
    rules = {tuple(w): r for w, r in point["scalar_ratios_to_unit"]}
    equation = triangle_equation(unit, chart)
    if equation.pop(unit) != (0, -2) or len(equation) != len(dots):
        raise ValueError("wrong unit-corner pivot")
    for indices, factor in dots.items():
        word = (*indices, 0, 0, 0, 0, 0, 0)
        rule = rules[word]
        if (
            equation[word] != ((1 if factor == 2 else -1), 0)
            or rule["epsilon_denominator_roots"] != [["0", 1]]
            or [2 * chart[1] * Q(v) for v in rule["epsilon_numerator"]]
            != [factor, -5 * factor, 6 * factor]
        ):
            raise ValueError("wrong single-scale scalar triangle normalization")


def compare_sector(rows, ratios, factors, aggregate):
    # Use a product denominator for the equality. The right-hand side can have
    # any denominator, even one with different roots from the left-hand side.
    common = Counter()
    excess = None
    terms = []
    for w, powers, *flavours in rows:
        rule = ratios[tuple(w)]
        roots = Counter(
            {Q(-a, b): n for (a, b), n in zip(factors, powers, strict=True) if n}
        )
        roots.update({Q(r): n for r, n in rule["epsilon_denominator_roots"]})
        scale = prod(b**n for (_, b), n in zip(factors, powers, strict=True))
        scalar = list(map(Q, rule["epsilon_numerator"]))
        cols = [c for components in flavours for c in components]
        growth = max(len(p) - 1 for _, p in cols) + len(scalar) - 1 - roots.total()
        excess = growth if excess is None else max(excess, growth)
        common |= roots
        terms.append((tuple(roots.items()), scale, scalar, cols))
    coefficients = [(list(map(Q, p)), list(map(Q, d))) for p, d in aggregate]
    degree = common.total() + max(
        max(len(p) - 1, excess + len(d) - 1) for p, d in coefficients
    )
    for node in range(-8, -9 - degree, -1):
        sums = [Q(0)] * len(coefficients)
        for roots, scale, scalar, cols in terms:
            den = scale * prod((node - root) ** power for root, power in roots)
            ratio = value(scalar, node) / den
            for i, (divisor, poly) in enumerate(cols):
                sums[i] += ratio * Q(value(poly, node), divisor)
        if any(
            s * value(d, node) != value(p, node) or not value(d, node)
            for s, (p, d) in zip(sums, coefficients, strict=True)
        ):
            raise ValueError(f"signed daughter sum disagrees at epsilon={node}")
    return {
        "words": len(rows),
        "cleared_degree_bound": degree,
        "determining_nodes": degree + 1,
        "exact_real_or_imaginary_comparisons": (degree + 1) * len(coefficients),
    }


def verify(weights, physical):
    start = perf_counter()
    w = json.loads(gzip.decompress(weights.read_bytes()))
    p = json.loads(gzip.decompress(physical.read_bytes()))
    points = p["points"]
    event = points["500_GeV"]
    if p["sources"] != w["sources"] or event["chart"] != w["chart"]:
        raise ValueError("incompatible numerator source or kinematic chart")
    for point in points.values():
        check_unit_corner(point)
    ratios = {tuple(i): r for i, r in event["scalar_ratios_to_unit"]}
    raw = [row for row in w["four_line_induced"] if mask(row[0]) in (23, 30)]
    if len(raw) != len(ratios) or {tuple(row[0]) for row in raw} != set(ratios):
        raise ValueError("inconsistent massless daughter support")
    aggregate = event["signed_recombined_rational_multipliers_nl0_Re_Im_nl1_Re_Im"]
    results = {
        m: compare_sector(
            [r for r in raw if mask(r[0]) == m],
            ratios,
            w["epsilon_factors_constant_then_linear"],
            aggregate[str(m)],
        )
        for m in (23, 30)
    }
    return {
        "unit_scalar_triangle_identity_at_endpoints": list(points),
        "sectors": results,
        "seconds_including_io": perf_counter() - start,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("weights", type=Path)
    parser.add_argument("physical", type=Path)
    args = parser.parse_args()
    print(json.dumps(verify(args.weights, args.physical), indent=2))
