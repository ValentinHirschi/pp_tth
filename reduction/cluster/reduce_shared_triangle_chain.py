"""Apply the ordinary IBP chain to both native numerators as rational functions of epsilon."""

import argparse
import gzip
import hashlib
import json
from collections import Counter
from fractions import Fraction as Q
from math import gcd, lcm
from pathlib import Path
from time import perf_counter

from shared_triangle_chain import SIX, chain, load_sources, path_denominator

# (positive integer denominator, ascending integer numerator coefficients).
ZERO = (1, ())


def compact(den, coefficients):
    while coefficients and not coefficients[-1]:
        coefficients.pop()
    if not coefficients:
        return ZERO
    common = gcd(den, *coefficients)
    return den // common, tuple(
        x // common for x in coefficients
    ) if common != 1 else tuple(coefficients)


def convolve(left, right):
    out = [0] * (len(left) + len(right) - 1)
    for i, x in enumerate(left):
        if x:
            for j, y in enumerate(right):
                out[i + j] += x * y
    return out


def source_poly(values, envelope):
    d = lcm(*(v.denominator for v in values))
    return compact(d, convolve([int(v * d) for v in values], envelope))


def divide_root(poly, root):
    # Divisibility over Q implies divisibility of the integer numerator by
    # the primitive integer factor root.denominator*epsilon-root.numerator.
    den, coefficients = poly
    if not coefficients:
        return ZERO
    u, v = root.numerator, root.denominator
    tail = 0
    quot = []
    for value in reversed(coefficients[1:]):
        q, rem = divmod(value + u * tail, v)
        if rem:
            return None
        quot.append(q)
        tail = q
    if coefficients[0] + u * tail:
        return None
    return den, tuple(reversed(quot))


def accumulate(current, source, constant, slope, factor_den):
    if source == ZERO:
        return current
    src_den, src = source
    old_den, old = current
    new_den = src_den * factor_den
    denom = lcm(old_den, new_den)
    scale = denom // new_den
    extent = len(src) + bool(slope)
    coeff = [a * (denom // old_den) for a in old]
    coeff.extend([0] * max(0, extent - len(coeff)))
    if constant:
        c = scale * constant
        for k, a in enumerate(src):
            coeff[k] += c * a
    if slope:
        c = scale * slope
        for k, a in enumerate(src):
            coeff[k + 1] += c * a
    return compact(denom, coeff)


def pack(weights, words, roots):
    rows = []
    for w in sorted(words):
        columns = weights.get(w, ())
        if not any(v != ZERO for v in columns):
            raise ValueError(f"identically zero selected daughter {w}")
        remaining = []
        for root, count in roots:
            for _ in range(count):
                quot = [divide_root(poly, root) for poly in columns]
                if any(q is None for q in quot):
                    break
                columns = quot
                count -= 1
            remaining.append(count)
        rows.append(
            [w, remaining, *(columns[i : i + 2] for i in range(0, len(columns), 2))]
        )
    return rows


def start_weights(sources, retained, roots):
    envelope = [1]
    for r, count in roots:
        for _ in range(count):
            envelope = convolve(envelope, [-r.numerator, r.denominator])
    weights = {}
    for w in retained:
        values = []
        for graph in sources:
            if w in graph:
                values.extend(
                    source_poly(v, envelope) for v in zip(*graph[w], strict=True)
                )
            else:
                values.extend((ZERO, ZERO))
        if any(v != ZERO for v in values):
            weights[w] = values
    return weights


def eliminate(weights, equations, retained):
    divisions = 0
    for w, row in equations:
        values = weights.pop(w, None)
        if values is None:
            continue
        a, b = row[w]
        root = Q(-a, b)
        quotients = [divide_root(poly, root) for poly in values]
        if any(q is None for q in quotients):
            raise ValueError(
                f"ordinary pivot did not divide a numerator exactly at {w}, epsilon={root}"
            )
        divisions += sum(p != ZERO for p in values)
        scale = -Q(root.denominator, b)
        for k, (a, b) in row.items():
            if k == w or k not in retained:
                continue
            c, s = a * scale, b * scale
            den = lcm(c.denominator, s.denominator)
            c, s = int(c * den), int(s * den)
            old = weights.get(k, (ZERO,) * len(quotients))
            weights[k] = [
                accumulate(v, q, c, s, den) for v, q in zip(old, quotients, strict=True)
            ]
    return divisions


def reduce(sources, equations, daughters, roots, seven_end):
    final = set.union(*(daughters[m] for m in SIX))
    retained = {w for w, _ in equations} | daughters[223] | final
    weights = start_weights(sources, retained, roots)
    clock = perf_counter()
    divisions = eliminate(weights, equations[:seven_end], retained)
    after_seven = pack(weights, daughters[223], roots)
    six_weights_ready = perf_counter()
    divisions += eliminate(weights, equations[seven_end:], retained)
    done = perf_counter()
    five_rows = pack(weights, final, roots)
    return (
        after_seven,
        five_rows,
        {
            "shared_ordinary_divisions_with_zero_remainder": divisions,
            "upper_and_seven_line_elimination_including_six_line_packing_seconds": six_weights_ready
            - clock,
            "three_six_line_eliminations_seconds": done - six_weights_ready,
            "reduce_common_factors_in_final_weights_seconds": perf_counter() - done,
        },
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    start = perf_counter()
    sources, chart, upper, meta = load_sources()
    read = perf_counter()
    equations, daughters, counts = chain(sources, chart, upper)
    roots = path_denominator(equations)
    prepared = perf_counter()
    six, five, timings = reduce(
        sources,
        equations,
        daughters,
        roots,
        len(upper) + counts[223]["triangular_equations"],
    )
    built = perf_counter()
    doc = {
        "schema": "ttH-shared-native-ordinary-triangle-chain-v1",
        "scope": "500 GeV helicity 11 colour singlet, one massive top. Exact rational functions of epsilon from the high plus low native binary64 numerator components. Recombined coefficients include native terms of the same integral.",
        "chart": chart,
        "sources": meta,
        "flavours": ["n_l^0", "n_l^1"],
        "row_encoding": [
            "canonical integral",
            "denominator factor powers",
            "n_l^0 [Re, Im]",
            "n_l^1 [Re, Im]",
        ],
        "component_encoding": "[positive integer scale, ascending integer numerator]; divide by scale and the product of the row's primitive epsilon factors",
        "epsilon_factors_constant_then_linear": [
            [-r.numerator, r.denominator] for r, _ in roots
        ],
        "six_line_weights_after_223": six,
        "five_line_weights_after_95_159_221": five,
    }
    raw = (json.dumps(doc, separators=(",", ":")) + "\n").encode()
    args.output.write_bytes(gzip.compress(raw, mtime=0))
    pole = next(i for i, (r, _) in enumerate(roots) if r == 0)
    print(
        json.dumps(
            {
                "raw_nonzero_word_counts": [len(s) for s in sources],
                "shared_upper_equations": len(upper),
                "shared_triangle_counts": counts,
                "common_denominator_roots_and_path_bounds": [
                    [str(r), n] for r, n in roots
                ],
                "cleared_degree": sum(n for _, n in roots),
                "direct_source_epsilon_degree": max(
                    i
                    for g in sources
                    for pairs in g.values()
                    for i, p in enumerate(pairs)
                    if any(p)
                ),
                "recombined_six_line_rows": len(six),
                "recombined_five_line_rows": len(five),
                "minimal_joint_epsilon_pole_order_histograms": {
                    k: dict(sorted(Counter(row[1][pole] for row in rows).items()))
                    for k, rows in (("six_line", six), ("five_line", five))
                },
                "logical_sha256": hashlib.sha256(raw).hexdigest(),
                "bytes": len(raw),
                "gzip_bytes": args.output.stat().st_size,
                "read_and_check_raw_sources_seconds": read - start,
                "prepare_and_bound_shared_equations_seconds": prepared - read,
                "projected_symbolic_reduction_and_packing_seconds": built - prepared,
                **timings,
                "in_process_including_file_output_seconds": perf_counter() - start,
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
