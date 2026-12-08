"""Prove the projected four-line weights by multiplying independent generic scalar matrices."""

import argparse
import hashlib
import json
from collections import Counter
from fractions import Fraction as Q
from math import prod
from pathlib import Path
from time import perf_counter

from reduce_five_line_triangles import MATRIX_SCHEMA, PREVIOUS, demand
from shared_nonplanar_requests import mask
from shared_triangle_chain import FIVE, ROOT, load_sources, read_gzip
from verify_shared_triangle_chain import (
    apply_table,
    check_source_degree,
    compare,
    prepare_matrix,
    value,
)


def degrees(rows, factors):
    bound = Counter()
    for _, powers, *cols in rows:
        if len(powers) != len(factors) or any(n < 0 for n in powers):
            raise ValueError("invalid dimension denominator")
        bound |= Counter(
            {Q(-a, b): k for (a, b), k in zip(factors, powers, strict=True)}
        )
        if any(
            s <= 0 or len(p) - 1 > sum(powers) + 1 for group in cols for s, p in group
        ):
            raise ValueError("invalid regulator numerator degree")
    return bound


def weights_at(incoming, factors, direct, e):
    cache = {}
    out = {}
    for w, powers, *cols in incoming:
        key = tuple(powers)
        if key not in cache:
            cache[key] = prod(
                (a + b * e) ** k for (a, b), k in zip(factors, powers, strict=True)
            )
        out[tuple(w)] = [
            Q(value(poly, e), scale * cache[key])
            for group in cols
            for scale, poly in group
        ]
    for w, groups in direct.items():
        out[w] = [
            value(poly, e) for graph in groups for poly in zip(*graph, strict=True)
        ]
    return out


def verify(matrix_path, projected_path):
    clock = perf_counter()
    sources, chart, _, meta = load_sources()
    check_source_degree(sources)
    prev, _ = read_gzip(PREVIOUS)
    requested = demand(sources, chart, meta, prev)
    table, _ = read_gzip(matrix_path)
    doc, _ = read_gzip(projected_path)
    if (
        table["schema"] != MATRIX_SCHEMA
        or doc["sources"] != meta
        or doc["chart"] != chart
    ):
        raise ValueError("unexpected five-line matrices or projections")
    incoming = [
        r for r in prev["five_line_weights_after_95_159_221"] if mask(r[0]) in FIVE
    ]
    old_factors = prev["epsilon_factors_constant_then_linear"]
    old_words = {tuple(r[0]) for r in incoming}
    direct = {
        w: [g.get(w, [(0, 0)]) for g in sources]
        for ws in requested["targets"].values()
        for w in ws
        if w not in old_words
    }
    matrices = []
    matrix_bound = Counter()
    for m in FIVE:
        fit = table["tables"][str(m)]
        mat = prepare_matrix(fit, chart, "ordered_four_line_labels")
        if (
            fit["native_mask"] != m
            or not set(requested["targets"][m]).issubset(mat[0])
            or any(mask(w) != m for w in mat[0])
        ):
            raise ValueError(f"matrix has incompatible source support in {m}")
        matrices.append(mat)
        matrix_bound |= Counter({Q(4 + k, 2): v for k, v in mat[-1].items()})
    final = doc["four_line_induced"]
    if [tuple(r[0]) for r in final] != sorted(
        set.union(*(set(mat[1]) for mat in matrices))
    ):
        raise ValueError("incorrect four-line support")
    bound = degrees(incoming, old_factors) + matrix_bound
    new_factors = doc["epsilon_factors_constant_then_linear"]
    if degrees(final, new_factors) - bound:
        raise ValueError("output denominator exceeds the independent product bound")
    degree = sum(bound.values()) + 1
    samples = list(range(-7, -7 - degree - 1, -1))
    holdout = Q(7, 19)
    setup = perf_counter()
    for e in [*samples, holdout]:
        ws = weights_at(incoming, old_factors, direct, e)
        for mat in matrices:
            apply_table(ws, mat, e)
        compare(ws, final, new_factors, e)
    verified = perf_counter()
    from copy import deepcopy

    altered = deepcopy(final[0])
    altered[2][0][1][0] += 1
    try:
        compare(ws, [altered], new_factors, holdout)
    except ValueError as exc:
        if "exact coefficient mismatch" not in str(exc):
            raise
    else:
        raise ValueError("perturbed rational output passed")
    point = json.loads(
        (ROOT / "benchmarks/two-loop-D0937-fixed-mass-paper1-T1.json").read_bytes()
    )["native_event"]["coordinates"]
    if Q(point[0]) != Q(1562500, 3003289):
        raise ValueError("wrong exact rational endpoint mass")
    point_start = perf_counter()
    mats = [
        prepare_matrix(table["tables"][str(m)], point, "ordered_four_line_labels")
        for m in FIVE
    ]
    ready = perf_counter()
    d = Q(34, 9)
    cells = 0
    h = hashlib.sha256()
    for m, (_, _, rows, pool, scale, pivots) in zip(FIVE, mats, strict=True):
        den = scale * prod((d + k) ** v for k, v in pivots.items())
        numbers = [value(poly, d) / den for poly in pool]
        for i, j, k in rows:
            h.update(f"{m} {i} {j} {numbers[k]}\n".encode())
        cells += len(rows)
    return {
        "degree_bound_after_clearing": degree,
        "matrix_denominator_degree": sum(matrix_bound.values()),
        "distinct_determining_points": len(samples),
        "exact_component_equalities_at_determining_points": len(samples)
        * 4
        * len(final),
        "additional_fractional_holdout": str(holdout),
        "component_equalities_at_holdout": 4 * len(final),
        "single_coefficient_mutation_rejected": True,
        "prepared_independent_sources_and_matrices_seconds": setup - clock,
        "determining_and_holdout_evaluations_seconds": verified - setup,
        "fixed_mass_paper1": {
            "chart": point,
            "D": str(d),
            "cells": cells,
            "rational_digest": h.hexdigest(),
            "kinematic_specialization_seconds": ready - point_start,
            "evaluate_and_digest_seconds": perf_counter() - ready,
        },
        "in_process_seconds": perf_counter() - clock,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("matrices", type=Path)
    p.add_argument("weights", type=Path)
    args = p.parse_args()
    print(json.dumps(verify(args.matrices, args.weights), indent=2))
