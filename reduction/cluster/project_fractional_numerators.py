"""Sum the routed numerators by flavour before applying any scalar reduction."""

import argparse
import gzip
import hashlib
import json
from collections import defaultdict
from fractions import Fraction as Q
from math import prod
from pathlib import Path
from time import perf_counter

import mpmath as mp
from build_massless_four_line import DIR, ONE, inputs, linear, mul
from evaluate_fractional_triangle import endpoint
from evaluate_three_line_sunsets import text_pair
from fractional_triangle_four_line import KERNELS, derive_sectors, project, topologies
from null_pair_four_line import form, sub
from null_pair_tensor import PARAMETER, affine_kin
from project_fractional_triangle import (
    FLAVOUR,
    add_weight,
    collect,
    moment_rows,
    moments_and_contract,
    word_sum,
)
from three_line_sunsets import (
    LINES,
    P1,
    P2,
    TB,
    ZERO,
    T,
    add,
    check_routing,
    dot,
    scale,
)
from verify_three_line_sunsets import relative

# The remaining eight labels are x.p_i and y.p_i for p_i=(p1,p2,pt,ptbar).
UNIT, X2, Y2, TWO_XY = range(4)
BEAMS_AND_TOPS = (P1, P2, T, TB)


def raw_factors(k, origin, chart):
    """Retain y² and 2x.y in every shifted native propagator and ISP."""
    factors = {None: {UNIT: 1}}
    for i in range(11):
        if i < 8:
            kind, shift, mass = LINES[i]
        else:
            kind, shift = ("k" if i < 10 else "l"), ZERO
        a, b = DIR[kind]
        delta = add(shift, scale(LINES[k][1], -a), scale(origin, -b))
        if i < 8:
            constant = form(dot(delta, delta), chart) - mass
            terms = (
                constant,
                b * b,
                a * a,
                a * b,
                *scale(delta, 2 * b),
                *scale(delta, 2 * a),
            )
        else:
            ext = (T, TB, P2)[i - 8]
            terms = (
                form(dot(delta, ext), chart),
                0,
                0,
                0,
                *scale(ext, b),
                *scale(ext, a),
            )
        factors[i] = {j: x for j, x in enumerate(terms) if x}
    return factors


def combine_numerators(words, weights, factors):
    summed = {}
    for word in sorted(words):
        ids = [i for i, value in enumerate(word) for _ in range(max(0, -value))]
        first, second = [None] * (2 - len(ids)) + ids
        for a, x in factors[first].items():
            for b, y in factors[second].items():
                bucket = summed.setdefault(tuple(sorted((a, b))), {})
                for flavour, series in weights[word].items():
                    add_weight(bucket, flavour, series, x * y)
    return summed


def remove_bubble_pinches(summed):
    # Dividing out either y² or (y-x)² leaves a shifted massless tadpole.
    # On the surviving numerator this implies y²=0 and 2x.y=x².
    out = {}
    for pair, flavours in summed.items():
        if Y2 in pair:
            continue
        key = tuple(sorted(X2 if i == TWO_XY else i for i in pair))
        bucket = out.setdefault(key, {})
        for flavour, series in flavours.items():
            add_weight(bucket, flavour, series, 1)
    return out


def nonzero(flavours):
    return any(c for series in flavours.values() for pair in series for c in pair)


def reduce_numerator(terms, u, v, chart):
    delta = sub(v, u)
    z = linear(
        (1, affine_kin(dot(u, u))),
        (2, mul(PARAMETER, affine_kin(dot(u, delta)))),
        (1, mul(mul(PARAMETER, PARAMETER), affine_kin(dot(delta, delta)))),
    )
    basis = {UNIT: (ONE, 0, ZERO, ZERO), X2: ({}, 1, ZERO, ZERO)}
    for i, ext in enumerate(BEAMS_AND_TOPS):
        basis[4 + i] = ({}, 0, ext, ZERO)
        basis[8 + i] = ({}, 0, ZERO, ext)
    reduced = {}
    for (i, j), flavours in terms.items():
        if not nonzero(flavours):
            continue
        for fn, polynomial in enumerate(project(basis[i], basis[j], u, v, z)):
            for monomial, coef in polynomial.items():
                value = coef * prod(chart[n - 2] for n in monomial if n >= 2)
                bucket = reduced.setdefault((fn, monomial.count(1)), {})
                for label, series in flavours.items():
                    add_weight(bucket, label, series, value, monomial.count(0))
    return {k: v for k, v in reduced.items() if nonzero(v)}


def compare_word_reductions(cases, graphs, targets, chart, signed):
    methods = {}
    for mode in ("per_graph", "shared_word_union"):
        start = perf_counter()
        groups = []
        if mode == "per_graph":
            for graph, (_, _, weights) in graphs.items():
                support = defaultdict(set)
                for word in weights:
                    support[tuple(i for i, p in enumerate(word[:8]) if p > 0)].add(word)
                groups.append(([graph], support))
        else:
            groups.append((list(graphs), targets))
        symbolic = numeric = 0
        sums = {}
        for group, support in groups:
            tic = perf_counter()
            sectors = derive_sectors(cases, support)
            built = perf_counter()
            symbolic += built - tic
            integrals = endpoint({"K_jn": KERNELS, "sectors": sectors}, chart)
            sums.update({g: word_sum(graphs[g][2], integrals) for g in group})
            numeric += perf_counter() - built
        elapsed = perf_counter() - start
        gap = max(
            relative(mp.mpc(*a), mp.mpc(*b))
            for g, values in sums.items()
            for a, b in zip(values, signed[FLAVOUR[g]], strict=True)
        )
        if gap > mp.mpf("1e-33"):
            raise ValueError(f"{mode} signed projection differs")
        methods[mode] = {
            "symbolic_derivation_and_simplification_seconds": symbolic,
            "numerical_point_and_signed_contraction_seconds": numeric,
            "cold_reduction_through_contraction_seconds": elapsed,
            "max_scaled_signed_difference": mp.nstr(gap, 12),
        }
    return methods


def calculate(reference=None, benchmark=False):
    mp.mp.dps = 60
    start = perf_counter()
    check_routing()
    cases = topologies()
    graphs, target_words = inputs(set(cases))
    charts = {tuple(map(Q, v[0])) for v in graphs.values()}
    if len(charts) != 1:
        raise ValueError("numerators belong to different events")
    chart = charts.pop()
    data_read = perf_counter()
    weights = collect((FLAVOUR[g], v[2]) for g, v in graphs.items())
    expected = set().union(*target_words.values())
    if set(weights) != expected:
        raise ValueError("assembled words differ from the native requests")
    sectors = []
    raw = {}
    bases = {}
    for mask, (slots, a, b, k, _, origin) in cases.items():
        raw[mask] = combine_numerators(
            target_words[slots], weights, raw_factors(k, origin, (1, *chart))
        )
        u, v = sub(LINES[a][1], origin), sub(LINES[b][1], origin)
        bases[mask] = u, v
        delta = sub(v, u)
        sectors.append(
            {
                "mask": mask,
                "outer_masses_squared": [LINES[a][2], LINES[b][2]],
                "u2_v2_interval": [dot(u, u), dot(v, v), dot(delta, delta)],
            }
        )
    combined = perf_counter()
    surviving = {mask: remove_bubble_pinches(terms) for mask, terms in raw.items()}
    reduced = {
        mask: reduce_numerator(terms, *bases[mask], chart)
        for mask, terms in surviving.items()
    }
    reduced_at = perf_counter()
    signed = {
        label: list(map(text_pair, jet))
        for label, jet in moments_and_contract(sectors, reduced, chart).items()
    }
    evaluated = perf_counter()
    rows = moment_rows(reduced)
    canonical = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    sources = {g: v[1] for g, v in graphs.items()}
    if reference:
        ref = json.loads(gzip.decompress(reference.read_bytes()))
        if (
            ref["source_sha256"] != sources
            or ref["chart"] != list(map(str, chart))
            or ref["projected_rows"] != json.loads(canonical)
            or ref["signed_laurent"] != signed
        ):
            raise ValueError(
                "native numerator reduction differs from the scalar-word projection"
            )
    result = {
        "scope": "Two signed 500 GeV H11 singlet numerators, separate light-flavour powers. Only native graph data and routing enter the calculation. The optional scalar table comparison runs after numerical assembly.",
        "chart": list(map(str, chart)),
        "source_sha256": sources,
        "raw_nonzero_covariant_products_by_mask": {
            m: sum(map(nonzero, v.values())) for m, v in raw.items()
        },
        "after_inner_pinches_by_mask": {
            m: sum(map(nonzero, v.values())) for m, v in surviving.items()
        },
        "distinct_native_words": len(weights),
        "active_moments": len(rows),
        "canonical_moment_rows_sha256": hashlib.sha256(canonical).hexdigest(),
        "exact_reference_rows_and_signed_laurent_match": True if reference else None,
        "signed_laurent": signed,
        "read_native_routing_and_weights_seconds": data_read - start,
        "collect_complete_native_numerators_seconds": combined - data_read,
        "remove_pinches_and_reduce_collected_numerators_seconds": reduced_at - combined,
        "shared_scalar_moments_and_both_sums_seconds": evaluated - reduced_at,
        "numerators_through_evaluation_excluding_input_io_seconds": evaluated
        - data_read,
        "including_input_io_and_optional_comparison_seconds": perf_counter() - start,
    }
    if benchmark:
        result["other_cold_reductions_from_the_same_inputs"] = compare_word_reductions(
            cases, graphs, target_words, chart, signed
        )
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--compare",
        type=Path,
        help="compare the resulting exact rows with the scalar-word projection",
    )
    p.add_argument(
        "--benchmark",
        action="store_true",
        help="also derive and evaluate the per-graph and shared scalar-word reductions from the same native inputs",
    )
    args = p.parse_args()
    print(json.dumps(calculate(args.compare, args.benchmark), indent=2))
