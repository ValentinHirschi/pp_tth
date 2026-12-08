"""Compare exact numerator-first reductions performed jointly and once per flavour."""

import argparse
import json
from pathlib import Path
from statistics import median
from time import perf_counter

from reduce_shared_triangle_chain import convolve, reduce
from shared_triangle_chain import chain, load_sources, path_denominator, read_gzip


def calculate(sources, chart, upper):
    start = perf_counter()
    rows, daughters, counts = chain(sources, chart, upper)
    roots = path_denominator(rows)
    six, five, _ = reduce(
        sources,
        rows,
        daughters,
        roots,
        len(upper) + counts[223]["triangular_equations"],
    )
    return [*six, *five], roots, perf_counter() - start


def equal_component(a, pow_a, b, pow_b, roots):
    # Single-flavour fractions can have different removable factors.
    da, pa = a
    db, pb = b
    if da == db and pow_a == pow_b and tuple(pa) == tuple(pb):
        return True
    for m, n, (root, _) in zip(pow_a, pow_b, roots, strict=True):
        factor = (-root.numerator, root.denominator)
        for _ in range(max(n - m, 0)):
            pa = convolve(pa, factor)
        for _ in range(max(m - n, 0)):
            pb = convolve(pb, factor)
    return [db * x for x in pa] == [da * x for x in pb]


def check(rows, roots, expected, active):
    if len(rows) != len(expected):
        raise ValueError("different daughter count")
    checked = 0
    for (w, powers, *pairs), (ref, exp, *all_cols) in zip(rows, expected, strict=True):
        if tuple(w) != tuple(ref):
            raise ValueError("different daughter ordering")
        for i, cols in zip(active, pairs, strict=True):
            for a, b in zip(cols, all_cols[i], strict=True):
                if not equal_component(a, powers, b, exp, roots):
                    raise ValueError(
                        f"joint and separate rational coefficients disagree at {w}"
                    )
                checked += 1
    return checked


def benchmark(path):
    initial = perf_counter()
    sources, chart, upper, meta = load_sources()
    doc, _ = read_gzip(path)
    if doc["sources"] != meta or doc["chart"] != chart:
        raise ValueError("unexpected reference inputs")
    expected = (
        doc["six_line_weights_after_223"] + doc["five_line_weights_after_95_159_221"]
    )
    prep = perf_counter() - initial
    elapsed = {"joint": [], "graph_by_graph": []}
    comparisons = 0
    for repeat in range(3):
        for kind in (
            ("joint", "graph_by_graph")
            if repeat % 2 == 0
            else ("graph_by_graph", "joint")
        ):
            modes = [(0, 1)] if kind == "joint" else [(0,), (1,)]
            total = 0
            for active in modes:
                rows, roots, t = calculate([sources[i] for i in active], chart, upper)
                if [[-r.numerator, r.denominator] for r, _ in roots] != doc[
                    "epsilon_factors_constant_then_linear"
                ]:
                    raise ValueError("different shared root factors")
                comparisons += check(rows, roots, expected, active)
                total += t
            elapsed[kind].append(total)
    return {
        "scope": "Same decoded raw graph projections to packed exact rational functions for 1434 six-line and 4044 five-line labels. Each route builds its equations and kinematic coefficients from scratch. Excludes disk I/O and comparison with the archived functions.",
        "setup_sources_and_reference_seconds": prep,
        "three_runs_seconds": elapsed,
        "median_seconds": {k: median(v) for k, v in elapsed.items()},
        "rational_components_checked_across_all_runs": comparisons,
        "benchmark_including_comparisons_seconds": perf_counter() - initial,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("weights", type=Path)
    print(json.dumps(benchmark(p.parse_args().weights), indent=2))
