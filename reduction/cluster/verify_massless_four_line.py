"""Verify all massless four-propagator integrals by differentiating the two-loop Symanzik polynomials."""

import argparse
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations_with_replacement
import gzip
import json
from math import prod
from pathlib import Path
from time import perf_counter

from build_massless_four_line import F, EDGES, linear, mul
from three_line_sunsets import ROOT
from verify_d0409_scaleless import external_gram


@cache
def gamma_shift(z, base):
    offset = z - base
    if offset.denominator != 1:
        raise ValueError("noninteger shift in the Euler integral")
    if offset >= 0:
        return prod((base + j for j in range(int(offset))), start=Q(1))
    return 1 / prod((z + j for j in range(-int(offset))), start=Q(1))


def beta_ratio(a, b, old_a, old_b):
    return (
        gamma_shift(a, old_a)
        * gamma_shift(b, old_b)
        / gamma_shift(a + b, old_a + old_b)
    )


def beta_pairs(shape, K, L, powers):
    i, j, k, l = powers
    if shape.startswith("B") and shape != "AB":
        i, j = j, i
    H = i + j + 2 - K + 2 * L
    I = i + (2 if shape == "A²" else 1) * L
    J = j + (L if shape == "AB" else 0)
    extra = L if "+" in shape else 0
    return [(1 + k + H, 1 + l + H), (I + 1, K - I - 1), (J + 1, K - I - J - extra - 2)]


@cache
def integral_ratio(shape, e, n, nu_count, nf_count, powers):
    # After differentiating the Gaussian, do the remaining three beta
    # integrals directly. The overall (-s) power is applied by the caller.
    reg = 2 * e
    k0 = 2 - 3 * e
    unshifted = beta_pairs(shape, k0, -reg, (0, 0, 0, 0))
    shifted = beta_pairs(shape, k0 + n + nu_count, n - reg - nf_count, powers)
    return gamma_shift(reg - n, reg) * prod(
        beta_ratio(*new, *old) for new, old in zip(shifted, unshifted, strict=True)
    )


def forms(order, chart):
    # Use the native edge variables and make the external shift when changing
    # loops. Quadratic sources also include the three linear ISP insertions.
    doc = json.loads(
        (
            ROOT / "benchmarks/two-loop-D0496-D0937-family-scalar-requests.json"
        ).read_bytes()
    )
    raw = {v["edge"]: v for v in doc["native_loop_edge_momenta"]}
    inverse = []
    for idx in range(8):
        e = raw[EDGES[idx]]
        l, k = e["loops"]
        s = list(e["shift"])
        s[0] -= l
        s[1] -= l
        inverse.append(((k, l, s), (k, l, s), int(not e["massless"])))
    null = (0, 0, 0, 0)
    for f, index in [((1, 0), 2), ((1, 0), 3), ((0, 1), 1)]:
        vec = tuple(int(i == index) for i in range(4))
        inverse.append(((*f, null), (0, 0, vec), 0))
    gram = external_gram(chart)
    metric = lambda a, b: sum(
        x * y * gram[k][j] for k, x in enumerate(a) for j, y in enumerate(b)
    )
    remaining = [i for i in range(11) if i not in order]
    specs = [inverse[i] for i in [*order, *remaining]]

    def coeff(get):
        return {(i,): x for i, (a, b, m) in enumerate(specs) if (x := get(a, b, m))}

    mat = [
        [coeff(lambda a, b, m: Q(a[i] * b[j] + a[j] * b[i], 2)) for j in range(2)]
        for i in range(2)
    ]
    shift = [
        [coeff(lambda a, b, m: Q(a[i] * b[2][j] + b[i] * a[2][j], 2)) for j in range(4)]
        for i in range(2)
    ]
    quad = coeff(lambda a, b, m: m - metric(a[2], b[2]))
    u = linear((1, mul(mat[0][0], mat[1][1])), (-1, mul(mat[0][1], mat[0][1])))

    def inner(a, b):
        return linear(
            *[
                (gram[i][j], mul(a[i], b[j]))
                for i in range(4)
                for j in range(4)
                if gram[i][j]
            ]
        )

    f = linear(
        (1, mul(u, quad)),
        (1, mul(mat[1][1], inner(shift[0], shift[0]))),
        (-2, mul(mat[0][1], inner(shift[0], shift[1]))),
        (1, mul(mat[0][0], inner(shift[1], shift[1]))),
    )
    return u, f, {v: i + 4 for i, v in enumerate(remaining)}


def derivative(poly, indices):
    out = Counter()
    for term, c in poly.items():
        extra = tuple(i for i in term if i >= 4)
        if extra == indices:
            out[tuple(i for i in term if i < 4)] += c * (
                2 if len(indices) == 2 and indices[0] == indices[1] else 1
            )
    return dict(out)


def differential_terms(u, f, indices, e):
    n = len(indices)
    a = 3 * e - 2 - n
    b = n - 2 * e
    if n == 0:
        return [(0, 0, {(): 1})]
    i = indices[0]
    ui, fi = derivative(u, (i,)), derivative(f, (i,))
    if n == 1:
        return [(1, 0, linear((a, ui))), (0, 1, linear((b, fi)))]
    j = indices[1]
    uj, fj = derivative(u, (j,)), derivative(f, (j,))
    return [
        (1, 0, linear((a, derivative(u, indices)))),
        (0, 1, linear((b, derivative(f, indices)))),
        (2, 0, linear((a * (a - 1), mul(ui, uj)))),
        (0, 2, linear((b * (b - 1), mul(fi, fj)))),
        (1, 1, linear((a * b, mul(ui, fj)), (a * b, mul(uj, fi)))),
    ]


def evaluate_rule(rule, chart, e):
    total = Q(0)
    for cell in rule:
        pn = cell["epsilon_numerator"]
        num = sum(Q(v) * e**i for i, v in enumerate(pn))
        den = prod(
            (e - Q(root)) ** mult for root, mult in cell["epsilon_denominator_roots"]
        )
        total += num / den * prod(chart[i] for i in cell["kinematic_monomial"])
    return total


def quadratic_charts(
    values=(Q(5, 13), Q(41, 3), Q(-23, 7), Q(-29, 11), Q(-17, 5), Q(-37, 9)),
):
    # Finite differences on this stencil determine the constant, six linear,
    # six pure quadratic and fifteen mixed coefficients independently.
    axes = [(), *((i,) for i in range(6)), *combinations_with_replacement(range(6), 2)]
    return tuple(
        tuple(Q(v) + shift.count(i) for i, v in enumerate(values)) for shift in axes
    )


def check(rules, census):
    baseline = {s["mask"]: s for s in census["sectors"]}
    checks = zeros = 0
    max_rank = 0
    configurations = []
    for values, e in [
        ([Q(2, 3), 7, -2, -3, -5, -4], Q(3, 11)),
        ([Q(5, 9), -11, 3, -8, -6, 2], Q(-2, 13)),
    ]:
        configurations.extend((chart, e) for chart in quadratic_charts(values))
    for chart, e in configurations:
        s = chart[1]
        for sector in rules["sectors"]:
            if (sector["shape"] is None) != (
                baseline[sector["mask"]]["scaleless_reason"] is not None
            ):
                raise ValueError(
                    "four-line sector classification differs from the full generic census"
                )
            if sector["shape"] is None:
                if any(row["coefficient"] for row in sector["rows"]):
                    raise ValueError("nonzero scaleless row")
                zeros += len(sector["rows"])
                continue
            u, f, labels = forms(sector["parameter_order"], chart)
            for row in sector["rows"]:
                markers = tuple(
                    sorted(
                        labels[idx]
                        for idx, p in enumerate(row["word"])
                        for _ in range(max(0, -p))
                    )
                )
                n = len(markers)
                actual = Q(0)
                for nu, nf, poly in differential_terms(u, f, markers, e):
                    for term, c in poly.items():
                        powers = tuple(term.count(i) for i in range(4))
                        actual += (
                            c
                            * (1 if sector["shape"] == "A²" else -s) ** (n - nf)
                            * integral_ratio(sector["shape"], e, n, nu, nf, powers)
                        )
                expected = evaluate_rule(row["coefficient"], chart, e)
                if actual != expected:
                    raise ValueError(
                        f"Schwinger derivative disagreement in {row['word']} at {e}: {actual} vs {expected}"
                    )
                checks += 1
                rank = sum(
                    max(-p, 0) * (2 if i < 8 else 1) for i, p in enumerate(row["word"])
                )
                max_rank = max(max_rank, rank)
    return {
        "regulators": ["3/11", "-2/13"],
        "kinematic_determining_charts_per_regulator": 28,
        "exact_nonzero_sector_comparisons": checks,
        "scaleless_row_comparisons": zeros,
        "max_native_Lorentz_rank": max_rank,
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("table", type=Path)
    p.add_argument(
        "--census", type=Path, default=F / "two-loop-gg-d0937-d0496-scaleless.json"
    )
    args = p.parse_args()
    start = perf_counter()
    result = check(
        json.loads(gzip.decompress(args.table.read_bytes())),
        json.loads(args.census.read_bytes()),
    )
    print(
        json.dumps({**result, "verification_seconds": perf_counter() - start}, indent=2)
    )


if __name__ == "__main__":
    main()
