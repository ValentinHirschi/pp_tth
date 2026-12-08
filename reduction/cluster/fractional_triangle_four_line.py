"""Reduce the last sixteen direct four-line sectors to a fractional outer triangle."""

import argparse
import gzip
import hashlib
import json
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
from time import perf_counter

from build_massless_four_line import ONE, inputs, linear, mul
from null_pair_four_line import sub
from null_pair_tensor import DIM, PARAMETER, affine_kin, polynomial
from three_line_sunsets import (
    CHART,
    LINES,
    P2,
    TB,
    UNIT,
    ZERO,
    T,
    add,
    check_routing,
    dot,
    scale,
)

KERNELS = ((0, 0), (1, 0), (2, 0), (0, 1), (1, 1), (0, 2))
TRANSVERSE = linear((1, DIM), (-1, ONE))
NORM = linear((4, mul(DIM, TRANSVERSE)))


def topologies(coincident=False):
    result = {}
    for slots in combinations(range(8), 4):
        outer = [i for i in slots if LINES[i][0] == "l"]
        kline = [i for i in slots if LINES[i][0] == "k"]
        cline = [i for i in slots if LINES[i][0] == "k-l"]
        if (
            len(outer) != 2
            or len(kline) != 1
            or len(cline) != 1
            or not any(LINES[i][2] for i in outer)
        ):
            continue
        a, b = outer
        k, c = kline[0], cline[0]
        origin = sub(LINES[k][1], LINES[c][1])
        if any(not LINES[i][2] and LINES[i][1] == origin for i in outer) != coincident:
            continue
        result[sum(1 << i for i in slots)] = (slots, a, b, k, c, origin)
    if len(result) != (4 if coincident else 16):
        raise ValueError("unexpected fractional-triangle sector count")
    return result


def factor(index, k, cross, origin):
    if index is None:
        return ONE, 0, ZERO, ZERO
    if index < 8:
        kind, shift, mass = LINES[index]
        shift = sub(
            shift, {"k": LINES[k][1], "k-l": LINES[cross][1], "l": origin}[kind]
        )
        const = affine_kin(sub(dot(shift, shift), scale(UNIT, mass)))
        vec = scale(shift, 2)
        # y=k+r_k and x=l+r_k-r_c. Either massless inner pinch vanishes.
        x, y = {"k": (ZERO, vec), "k-l": (scale(vec, -1), vec), "l": (vec, ZERO)}[kind]
        return const, int(kind == "l"), x, y
    ext = (T, TB, P2)[index - 8]
    if index == 10:
        return affine_kin(scale(dot(origin, ext), -1)), 0, ext, ZERO
    return affine_kin(scale(dot(LINES[k][1], ext), -1)), 0, ZERO, ext


def along(u, v, vec):
    return linear(
        (1, affine_kin(dot(u, vec))),
        (1, mul(PARAMETER, affine_kin(dot(sub(v, u), vec)))),
    )


def inner_pair(xx, mixed, yy):
    return linear(
        (4, mul(TRANSVERSE, xx)), (2, mul(TRANSVERSE, mixed)), (1, mul(DIM, yy))
    )


def project(first, second, u, v, z):
    c, d, x, y = first
    f, g, vec, s = second
    qx, qy, qv, qs = (along(u, v, w) for w in (x, y, vec, s))
    l1 = linear((1, qx), (Q(1, 2), qy))
    l2 = linear((1, qv), (Q(1, 2), qs))
    yy = affine_kin(dot(y, s))
    trace = inner_pair(
        affine_kin(dot(x, vec)), affine_kin(add(dot(x, s), dot(y, vec))), yy
    )
    long = inner_pair(
        mul(qx, qv), linear((1, mul(qx, qs)), (1, mul(qy, qv))), mul(qy, qs)
    )
    # The normalized bubble gives <y>=x/2 and 4(D-1)<y y>=D*x*x - w*g.
    return [
        mul(NORM, mul(c, f)),
        linear((1, mul(NORM, linear((d, f), (g, c)))), (-1, mul(DIM, yy)), (1, trace)),
        linear((d * g, NORM)),
        mul(NORM, linear((-1, mul(c, l2)), (-1, mul(f, l1)))),
        mul(NORM, linear((-d, l2), (-g, l1))),
        linear((1, mul(DIM, long)), (-1, mul(z, trace))),
    ]


def derive_sectors(cases, targets):
    sectors = []
    for mask, (slots, a, b, k, c, origin) in cases.items():
        u, v = (sub(LINES[i][1], origin) for i in (a, b))
        delta = sub(v, u)
        u2, v2, delta2 = dot(u, u), dot(v, v), dot(delta, delta)
        z = linear(
            (1, affine_kin(u2)),
            (2, mul(PARAMETER, affine_kin(dot(u, delta)))),
            (1, mul(mul(PARAMETER, PARAMETER), affine_kin(delta2))),
        )
        words = sorted(targets[slots])
        factors = {
            i: factor(i, k, c, origin)
            for i in {None} | {i for w in words for i, p in enumerate(w) if p < 0}
        }
        rows = []
        for word in words:
            ids = [i for i, p in enumerate(word) for _ in range(max(-p, 0))]
            i, j = [None] * (2 - len(ids)) + ids
            cells = []
            for fn, poly in enumerate(project(factors[i], factors[j], u, v, z)):
                for monom, value in sorted(poly.items()):
                    ep, tp = monom.count(0), monom.count(1)
                    kin = [i - 2 for i in monom if i >= 2]
                    if max(ep, tp, len(kin)) > 2:
                        raise ValueError("unexpected polynomial degree")
                    cells.append([fn, ep, tp, kin, str(value)])
            rows.append({"word": word, "cells": cells})
        sectors.append(
            {
                "mask": mask,
                "outer_and_inner_slots": [a, b, k, c],
                "outer_masses_squared": [LINES[a][2], LINES[b][2]],
                "u2_v2_interval": [list(map(str, x)) for x in (u2, v2, delta2)],
                "rows": rows,
            }
        )
    return sectors


def build(coincident=False):
    start = perf_counter()
    check_routing()
    cases = topologies(coincident)
    graphs, targets = inputs(set(cases))
    ready = perf_counter()
    sectors = derive_sectors(cases, targets)
    return {
        "schema": "ttH-four-line-fractional-triangle-v1",
        "chart": CHART[1:],
        "common_denominator": "4*D*(D-1), D=4-2*epsilon",
        "K_jn": KERNELS,
        "cell_order": [
            "function",
            "epsilon_power",
            "parameter_power",
            "chart_monomial_indices",
            "coefficient",
        ],
        "graph_input_sha256": {g: d[1] for g, d in graphs.items()},
        "sectors": sectors,
    }, {
        "routing_and_input_seconds": ready - start,
        "symbolic_build_and_simplification_seconds": perf_counter() - ready,
    }


def probe(table, chart, e, t):
    dim = 4 - 2 * e
    if dim in (0, 1):
        raise ValueError("singular projector dimension")
    rows = []
    for sec in table["sectors"]:
        for row in sec["rows"]:
            functions = [Q(0)] * len(KERNELS)
            for (fn, ep, tp), v in polynomial(row, chart).items():
                functions[fn] += v * e**ep * t**tp / (4 * dim * (dim - 1))
            rows.append(
                {"word": row["word"], "coefficients": list(map(str, functions))}
            )
    return rows


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("action", choices=("build", "probe"))
    p.add_argument("table", type=Path)
    p.add_argument("--chart")
    p.add_argument("--epsilon", type=Q)
    p.add_argument("--parameter", type=Q)
    p.add_argument("--output", type=Path)
    args = p.parse_args()
    start = perf_counter()
    if args.action == "build":
        data, times = build()
        raw = (json.dumps(data, indent=2) + "\n").encode()
        args.table.write_bytes(gzip.compress(raw, mtime=0))
    else:
        if (
            not args.output
            or not args.chart
            or len(args.chart.split(",")) != 6
            or args.epsilon is None
            or args.parameter is None
        ):
            p.error(
                "probe requires a six-coordinate chart, epsilon, parameter and output"
            )
        raw = gzip.decompress(args.table.read_bytes())
        rows = probe(
            json.loads(raw),
            tuple(map(Q, args.chart.split(","))),
            args.epsilon,
            args.parameter,
        )
        args.output.write_text(
            json.dumps(
                {
                    "table_sha256": hashlib.sha256(raw).hexdigest(),
                    "chart": args.chart,
                    "epsilon": str(args.epsilon),
                    "parameter": str(args.parameter),
                    "K_jn": KERNELS,
                    "rows": rows,
                },
                indent=2,
            )
            + "\n"
        )
        times = {"word_count": len(rows)}
    print(json.dumps({**times, "total_seconds": perf_counter() - start}, indent=2))
