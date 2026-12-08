"""Reduce every direct word of the eight null-pair four-line sectors through Lorentz rank four."""

import argparse
import gzip
import hashlib
import json
from fractions import Fraction as Q
from math import prod
from pathlib import Path
from time import perf_counter

import mpmath as mp
from build_massless_four_line import ONE, inputs, linear, mul
from evaluate_three_line_sunsets import text_pair
from null_pair_four_line import evaluate, factor_vectors, form, moments, sectors, sub
from sunset_integrals import number
from three_line_sunsets import CHART, add, check_routing, dot
from verify_three_line_sunsets import cauchy

# Sparse polynomial variable 0 is epsilon, 1 is t and 2..7 are the six chart variables.
E = {(0,): 1}
PARAMETER = {(1,): 1}
SIG = linear((-1, ONE), (2, E))
DIM = linear((4, ONE), (-2, E))


def affine_kin(values):
    return {(() if i == 0 else (i + 1,)): v for i, v in enumerate(values) if v}


def linear_in_parameter(values):
    first, second, holdout = values
    delta = sub(second, first)
    if sub(holdout, second) != delta:
        raise ValueError("input contraction is not affine in the null-pair parameter")
    return linear((1, affine_kin(first)), (1, mul(PARAMETER, affine_kin(delta))))


def projection(a, b, gram, z):
    c, x, y = a
    f, v, w = b
    xx, xy, yy = gram
    trace = linear((1, mul(SIG, xx)), (1, mul(E, linear((1, xy), (Q(1, 2), yy)))))
    longitudinal = linear(
        (1, mul(SIG, mul(x, v))),
        (1, mul(E, linear((1, mul(x, w)), (1, mul(y, v)), (Q(1, 2), mul(y, w))))),
    )
    single1 = linear((1, mul(SIG, x)), (1, mul(E, y)))
    single2 = linear((1, mul(SIG, v)), (1, mul(E, w)))
    # Both massless lines in the repeated direction are present in every word.
    # Every remaining factor reduces to c + x_momentum·X + y_momentum·Y.
    return [
        mul(DIM, mul(SIG, mul(c, f))),
        linear((Q(1, 4), mul(DIM, yy)), (1, trace)),
        mul(DIM, linear((-1, mul(c, single2)), (-1, mul(f, single1)))),
        linear((1, mul(DIM, longitudinal)), (-1, mul(z, trace))),
    ]


def build():
    start = perf_counter()
    check_routing()
    cases = sectors()
    graphs, targets = inputs(set(cases))
    ready = perf_counter()
    sections = []
    for mask, (slots, order, signs) in cases.items():
        words = sorted(targets[slots])
        indices = {None} | {i for word in words for i, p in enumerate(word) if p < 0}
        raw = {
            i: [factor_vectors(t, order, signs, i) for t in (0, 1, 2)] for i in indices
        }
        zs = [dot(q, q) for q, _, _, _, _ in raw[None]]
        z = linear_in_parameter(zs)
        if any(r[2] for vals in raw.values() for r in vals):
            raise ValueError(
                "unexpected cancelled propagator in the repeated direction"
            )
        factors = {
            i: (
                linear_in_parameter([r[1] for r in vals]),
                linear_in_parameter([dot(r[0], r[3]) for r in vals]),
                linear_in_parameter([dot(r[0], r[4]) for r in vals]),
            )
            for i, vals in raw.items()
        }
        rows = []
        for word in words:
            ids = [i for i, p in enumerate(word) for _ in range(-min(0, p))]
            i, j = [None] * (2 - len(ids)) + ids
            gram = [[], [], []]
            for a, b in zip(raw[i], raw[j], strict=True):
                x, y = a[3:]
                v, w = b[3:]
                gram[0].append(dot(x, v))
                gram[1].append(add(dot(x, w), dot(y, v)))
                gram[2].append(dot(y, w))
            projected = projection(
                factors[i], factors[j], [linear_in_parameter(g) for g in gram], z
            )
            cells = []
            for fn, poly in enumerate(projected):
                for monomial, c in sorted(poly.items()):
                    e = monomial.count(0)
                    t = monomial.count(1)
                    kin = [v - 2 for v in monomial if v >= 2]
                    if max(e, t, len(kin)) > 2:
                        raise ValueError(
                            "unexpected kinematic, regulator or pair-parameter degree"
                        )
                    cells.append([fn, e, t, kin, str(c)])
            rows.append({"word": word, "cells": cells})
        sections.append(
            {
                "mask": mask,
                "pair_light_massive": order,
                "light_and_massive_signs": signs,
                "z_endpoints": [[str(v) for v in q] for q in zs[:2]],
                "rows": rows,
            }
        )
    return {
        "schema": "ttH-null-pair-complete-four-line-tensors-v1",
        "chart": CHART,
        "common_denominator": "4-2*epsilon",
        "functions": ["K00", "K10", "K01", "K02"],
        "cell_order": [
            "function",
            "epsilon_power",
            "parameter_power",
            "chart_monomial_indices_in_h_s_t13_t14_t23_t24",
            "numerator_coefficient",
        ],
        "graphs": {g: d[1] for g, d in graphs.items()},
        "sectors": sections,
    }, {
        "routing_and_native_input_seconds": ready - start,
        "symbolic_build_and_exact_simplification_seconds": perf_counter() - ready,
    }


def polynomial(row, chart):
    groups = {}
    for fn, ep, tp, monomial, c in row["cells"]:
        key = fn, ep, tp
        groups[key] = groups.get(key, 0) + Q(c) * prod(chart[i] for i in monomial)
    return groups


def point(table, chart, eps, phases, radius):
    lookup = (Q(1), *chart)
    result = {}
    for sec in table["sectors"]:
        z0, z1 = (number(form(v, lookup)) for v in sec["z_endpoints"])
        keys = {(fn, tp) for row in sec["rows"] for fn, _, tp, _, _ in row["cells"]}
        jets = {}
        for fn, tp in keys:
            samples = [e**2 * moments(fn, z0, z1, e, 2)[tp] / (4 - 2 * e) for e in eps]
            jets[fn, tp] = cauchy(samples, phases, radius, 2)
        for row in sec["rows"]:
            values = [mp.mpc(0)] * 3
            for (fn, ep, tp), coeff in polynomial(row, chart).items():
                f = number(coeff)
                jet = jets[fn, tp]
                for k in range(ep, 3):
                    values[k] += f * jet[k - ep]
            result[tuple(row["word"])] = values
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("action", choices=["build", "evaluate", "probe", "point"])
    p.add_argument("table", type=Path)
    p.add_argument("--output", type=Path)
    p.add_argument("--chart")
    p.add_argument("--epsilon", type=Q)
    p.add_argument("--parameter", type=Q)
    a = p.parse_args()
    start = perf_counter()
    if a.action == "build":
        doc, times = build()
        raw = (json.dumps(doc, indent=2) + "\n").encode()
        a.table.write_bytes(gzip.compress(raw, compresslevel=9, mtime=0))
    else:
        if not a.output:
            p.error("an output path is required")
        raw = gzip.decompress(a.table.read_bytes())
        table = json.loads(raw)
        if a.action == "evaluate":
            doc, times = evaluate(table, point, True)
        else:
            if a.chart is None or len(a.chart.split(",")) != 6:
                p.error("supply six rational chart coordinates")
            chart = tuple(map(Q, a.chart.split(",")))
            doc = {"chart": list(map(str, chart))}
            if a.action == "point":
                mp.mp.dps = 78
                phases = [mp.exp(2j * mp.pi * k / 20) for k in range(20)]
                radius = mp.mpf(".00045")
                kernels = point(
                    table, chart, [q * radius for q in phases], phases, radius
                )
                rows = [
                    {"word": w, "laurent": list(map(text_pair, v))}
                    for w, v in kernels.items()
                ]
                doc["laurent_orders"] = [-2, -1, 0]
            else:
                if a.epsilon is None or a.parameter is None or a.epsilon == 2:
                    p.error("probe requires a regular epsilon and the pair parameter")
                rows = []
                doc.update(epsilon=str(a.epsilon), parameter=str(a.parameter))
                for sec in table["sectors"]:
                    for row in sec["rows"]:
                        vals = [Q(0)] * 4
                        for (fn, ep, tp), v in polynomial(row, chart).items():
                            vals[fn] += (
                                v
                                * a.epsilon**ep
                                * a.parameter**tp
                                / (4 - 2 * a.epsilon)
                            )
                        rows.append(
                            {
                                "word": row["word"],
                                "K00_K10_K01_K02": list(map(str, vals)),
                            }
                        )
            times = {"words": len(rows)}
            doc["rows"] = rows
        doc["uncompressed_table_sha256"] = hashlib.sha256(raw).hexdigest()
        a.output.write_text(json.dumps(doc, indent=2) + "\n")
    print(json.dumps({**times, "overall_seconds": perf_counter() - start}, indent=2))
