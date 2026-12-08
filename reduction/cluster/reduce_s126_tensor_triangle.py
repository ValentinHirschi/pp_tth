"""Reduce all native S126 inner numerators to two massless bubble functions."""

import argparse
import gzip
import json
from collections import Counter
from fractions import Fraction
from functools import cache
from math import comb, factorial, prod
from pathlib import Path
from time import perf_counter

# E=0,1,2 denotes p1, top, antitop. Factors in a term represent L.E, p2.E,
# r.E and E.F in that order, with L=l-p2 and r=l-P. Squared top masses are 1.
FACTORS = [
    "L.p1",
    "L.pt",
    "L.ptbar",
    "p2.p1",
    "p2.pt",
    "p2.ptbar",
    "r.p1",
    "r.pt",
    "r.ptbar",
    "p1.pt",
    "p1.ptbar",
    "pt.ptbar",
]
MIXED_METRIC = {(0, 1): 9, (0, 2): 10, (1, 2): 11}


@cache
def gaussian_words(vectors):
    """Return integer multiplicities of parameter monomials and Wick pairings."""
    if not vectors:
        return {(0, 0, 0, ()): 1}
    e, *rest = vectors
    terms = Counter()
    # k = L + alpha_A*p2 - alpha_C*r + the centred integration variable.
    for (m, i, j, dots), weight in gaussian_words(tuple(rest)).items():
        for di, dj, factor, sign in ((0, 0, e, 1), (1, 0, e + 3, 1), (0, 1, e + 6, -1)):
            terms[m, i + di, j + dj, tuple(sorted((*dots, factor)))] += sign * weight
    for pos, f in enumerate(rest):
        if e == f == 0:
            continue
        metric = () if e == f else (MIXED_METRIC[tuple(sorted((e, f)))],)
        for (m, i, j, dots), weight in gaussian_words(
            tuple(rest[:pos] + rest[pos + 1 :])
        ).items():
            terms[m + 1, i, j, tuple(sorted((*dots, *metric)))] += weight
    return terms


def reduction(a, b, c, t, u, v):
    """Expand (k²)^t (k.pt)^u (k.ptbar)^v. Pinching C leaves a null bubble."""
    row = Counter()
    for pinches in range(min(t, c - 1) + 1):
        power = t - pinches
        factor = comb(t, pinches) * 2**power
        vectors = (0,) * power + (1,) * u + (2,) * v
        for (m, i, j, dots), weight in gaussian_words(vectors).items():
            row[(a, b, c - pinches, m, i, j), dots] += factor * weight
    return [(key, dots, w) for (key, dots), w in sorted(row.items()) if w]


def build_table(timings):
    from reduce_s126_scalar_triangle import sector_targets

    start = perf_counter()
    requests = {}
    for graph in ("d0937", "d0496"):
        graph_id, sector = sector_targets(graph)
        signed = sorted(sector)
        keys = [(*n[2:5], -n[5], -n[8], -n[9]) for n in signed]
        if any(min(key[:3]) < 1 or min(key[3:]) < 0 for key in keys):
            raise ValueError("unexpected signed exponent in sector 126")
        requests[graph] = graph_id, signed, keys
    timings["read_sources_and_select_signed_rows_seconds"] = perf_counter() - start
    start = perf_counter()
    targets = sorted({k for _, _, keys in requests.values() for k in keys})
    rows = [reduction(*k) for k in targets]
    kernels = sorted({kernel for row in rows for kernel, _, _ in row})
    kernel_index = {k: i for i, k in enumerate(kernels)}
    target_index = {k: i for i, k in enumerate(targets)}
    table = {
        "schema": "pp-tth-s126-complete-inner-triangle-v1",
        "source_projection": "500 GeV H11 singlet, native mask 222 after known mask-223 daughters. Keep every signed outer spectator factor.",
        "measure": "Raw d^Dk/(i*pi^(D/2)), D=4-2*epsilon. The two bubble functions B11(x), B11(y) share the physical -i0 on x=-(l-p1)^2 and y=-(l-P)^2.",
        "fixed_top_mass_squared": 1,
        "fixed_Higgs_mass_squared": "1562500/3003289",
        "free_invariants": ["s", "t13", "t14", "t23", "t24"],
        "factor_order": FACTORS,
        "kernel_order_a_b_c_metric_pairs_alphaA_alphaC": kernels,
        "row_order_a_b_c_power_k2_power_kpt_power_kptbar": targets,
        "entries_kernel_dot_factors_integer": [
            [[kernel_index[k], dots, weight] for k, dots, weight in row] for row in rows
        ],
        "graph_sources": {
            g: {
                "native_id": ident,
                "signed_targets_with_map_row": [
                    [w, target_index[k]] for w, k in zip(signed, keys, strict=True)
                ],
            }
            for g, (ident, signed, keys) in requests.items()
        },
    }
    timings["symbolic_rule_build_seconds"] = perf_counter() - start
    return table


def power_ratio(q, n):
    """Gamma(q+n)/Gamma(q), including negative integer n."""
    if n >= 0:
        return prod(q + k for k in range(n))
    return 1 / prod(q - k for k in range(1, 1 - n))


def scalar(a, b, c, e, x, y):
    """Triangle coefficients of B11(x), B11(y); at x=y return one coefficient."""
    n = a + b + c
    norm = (
        (-1) ** n
        * power_ratio(e, n - 2)
        * power_ratio(1 - e, 1 - a - b)
        * power_ratio(1 - e, 1 - c)
        / (
            factorial(a - 1)
            * factorial(b - 1)
            * factorial(c - 1)
            * power_ratio(2 - 2 * e, 2 - n)
        )
    )
    if x == y:
        return (
            norm
            * factorial(a - 1)
            * factorial(b - 1)
            / factorial(a + b - 1)
            * x ** (2 - n),
        )
    left, right = x * 0, y * 0
    for s in range(b):
        j = a - 1 + s
        w = (-1) ** s * comb(b - 1, s) / (x - y) ** (j + 1)
        for r in range(j + 1):
            z = r + 3 - n
            w1 = w * comb(j, r) * (-y) ** (j - r) / (z - e)
            left += w1 * x**z
            right -= w1 * y**z
    return norm * left, norm * right


def kernel_value(key, e, x, y, cache_scalar):
    a, b, c, m, i, j = key
    d = m + i + j
    # A rank-2m centred moment raises the dimension by 2m. Each explicit
    # parameter raises its propagator and adds another two dimensions.
    # The tensor/raised-propagator sign (-1)^d cancels the sign from the
    # dimension shift of B11. The sign for each -alpha_C*r is in the table.
    weight = Fraction(power_ratio(a, i) * power_ratio(c, j), 2 ** (m + d)) / prod(
        3 - 2 * e + 2 * z for z in range(d)
    )
    pair = cache_scalar(a + i, b, c + j, e - d, x, y)
    return tuple(weight * scale**d * coeff for scale, coeff in zip((x, y), pair))


def kinematics(invariants, h, loop):
    """Return x,y and the twelve outer dot factors in unit top-mass coordinates."""
    s, t13, t14, t23, t24 = invariants
    l2, l1, l2beam, lt, ltb = loop
    p2 = [s / 2, (1 - t23) / 2, (1 - t24) / 2]
    p1 = [s * 0, (1 - t13) / 2, (1 - t14) / 2]
    l = [l1, lt, ltb]
    offset = [v - p for v, p in zip(l, p2)]
    r = [v - p for v, p in zip(offset, p1)]
    x = -l2 + 2 * l1
    y = -l2 + 2 * (l1 + l2beam) - s
    return (
        x,
        y,
        [*offset, *p2, *r, p1[1], p1[2], (h + 2 - s - t13 - t14 - t23 - t24) / 2],
    )


def evaluate(table, e, x, y, dots):
    cached_scalar = cache(scalar)
    basis = [
        kernel_value(k, e, x, y, cached_scalar)
        for k in table["kernel_order_a_b_c_metric_pairs_alphaA_alphaC"]
    ]
    values = []
    for row in table["entries_kernel_dot_factors_integer"]:
        coeffs = [x * 0] * len(basis[0])
        for k, factors, weight in row:
            multiplier = weight * prod(dots[f] for f in factors)
            for j, value in enumerate(basis[k]):
                coeffs[j] += multiplier * value
        values.append(coeffs)
    return values


def read_table(path):
    with gzip.open(path, "rt") as src:
        return json.load(src)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="mode", required=True)
    build = sub.add_parser("build")
    build.add_argument("output", type=Path)
    build.add_argument("--timings", type=Path)
    point = sub.add_parser(
        "evaluate",
        help="evaluate the inner coefficients as exact rationals at an outer loop sample",
    )
    point.add_argument("table", type=Path)
    point.add_argument("epsilon", type=Fraction)
    point.add_argument("invariants", nargs=5, type=Fraction, metavar="invariant")
    point.add_argument(
        "loop",
        nargs=5,
        type=Fraction,
        metavar="outer_product",
        help="l²,l.p1,l.p2,l.pt,l.ptbar",
    )
    args = parser.parse_args()
    if args.mode == "build":
        timings = {}
        start = perf_counter()
        table = build_table(timings)
        packed = perf_counter()
        payload = json.dumps(table, separators=(",", ":")).encode()
        args.output.write_bytes(gzip.compress(payload, compresslevel=9, mtime=0))
        timings["serialization_compression_and_write_seconds"] = perf_counter() - packed
        timings["build_total_seconds"] = perf_counter() - start
        if args.timings:
            args.timings.write_text(json.dumps(timings, indent=2) + "\n")
    else:
        x, y, dots = kinematics(args.invariants, Fraction(1562500, 3003289), args.loop)
        result = evaluate(read_table(args.table), args.epsilon, x, y, dots)
        print(
            json.dumps(
                {
                    "x": str(x),
                    "y": str(y),
                    "bubble_coefficients_in_row_order": [
                        list(map(str, row)) for row in result
                    ],
                }
            )
        )
