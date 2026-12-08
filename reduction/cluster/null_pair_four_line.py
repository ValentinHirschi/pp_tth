"""Integrate all unit and single-factor words in eight four-line sectors with a massless null pair."""

import argparse
import gzip
import hashlib
import json
from fractions import Fraction as Q
from functools import cache
from pathlib import Path
from time import perf_counter

import mpmath as mp
from build_massless_four_line import DIR, inputs
from evaluate_massless_four_line import signed
from evaluate_three_line_sunsets import POINTS, text_pair
from on_shell_four_line import prefactor
from sunset_integrals import number
from three_line_sunsets import (
    CHART,
    LINES,
    NIL,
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
from verify_three_line_sunsets import cauchy, sheet


def sub(a, b):
    return add(a, scale(b, -1))


def sectors():
    from itertools import combinations

    out = {}
    for slots in combinations(range(8), 4):
        heavy = [i for i in slots if LINES[i][2]]
        if len(heavy) != 1:
            continue
        mass = heavy[0]
        groups = {k: [i for i in slots if LINES[i][0] == k] for k in DIR}
        pairs = [
            v
            for v in groups.values()
            if len(v) == 2 and all(not LINES[i][2] for i in v)
        ]
        if len(pairs) != 1 or any(not group for group in groups.values()):
            continue
        d0, d1 = pairs[0]
        (light,) = set(slots) - {d0, d1, mass}
        dr = sub(LINES[d1][1], LINES[d0][1])
        if not any(dr) or any(dot(dr, dr)):
            continue
        D, S, H = (DIR[LINES[i][0]] for i in (d0, light, mass))
        signs = [
            (u, h)
            for u in (-1, 1)
            for h in (-1, 1)
            if sub(D, scale(S, u)) == scale(H, h)
        ]
        if len(signs) != 1:
            raise ValueError("ambiguous sunset routing")
        out[sum(1 << i for i in slots)] = (slots, (d0, d1, light, mass), signs[0])
    if len(out) != 8:
        raise ValueError("unexpected null-pair sector count")
    return out


def factor_vectors(t, order, signs, index):
    i, j, light, mass = order
    u, h = signs
    r = add(scale(LINES[i][1], 1 - t), scale(LINES[j][1], t))
    q = add(scale(LINES[mass][1], h), scale(LINES[light][1], u), scale(r, -1))
    if index is None:
        return q, UNIT, 0, ZERO, ZERO
    if index < 8:
        kind, shift, m = LINES[index]
    else:
        kind, shift, m = ("k" if index < 10 else "l"), ZERO, 0
    active = {
        LINES[i][0]: ("dotted", r, 1),
        LINES[light][0]: ("light", LINES[light][1], u),
        LINES[mass][0]: ("massive", LINES[mass][1], h),
    }
    name, origin, sign = active[kind]
    delta = sub(shift, origin)
    if index < 8:
        const = add(dot(delta, delta), scale(UNIT, int(name == "massive") - m))
        vec = scale(delta, 2 * sign)
    else:
        ext = (T, TB, P2)[index - 8]
        const = dot(delta, ext)
        vec = scale(ext, sign)
    qv = dot(q, vec)
    if name == "massive":
        const = add(const, qv)
    x, y = {
        "dotted": (ZERO, vec),
        "light": (scale(vec, -1), vec),
        "massive": (vec, ZERO),
    }[name]
    return q, const, int(index < 8 and name == "dotted"), x, y


def at_parameter(t, order, signs, index):
    q, c, d, x, y = factor_vectors(t, order, signs, index)
    qx, qy = dot(q, x), dot(q, y)
    return dot(q, q), (
        (scale(c, -1), scale(c, 2)),
        (scale(UNIT, d), NIL),
        (qx, sub(scale(qx, -2), qy)),
    )


def build():
    start = perf_counter()
    check_routing()
    cases = sectors()
    graphs, targets = inputs(set(cases))
    ready = perf_counter()
    sections = []
    for mask, (slots, order, signs) in cases.items():
        zs = [at_parameter(t, order, signs, None)[0] for t in (0, 1, 2)]
        if zs[2] != sub(scale(zs[1], 2), zs[0]):
            raise ValueError("nonaffine virtuality")
        rows = []
        for word in sorted(targets[slots]):
            degree = -sum(min(x, 0) for x in word)
            if degree > 1:
                continue
            index = word.index(-1) if degree else None
            endpoints = [at_parameter(t, order, signs, index)[1] for t in (0, 1, 2)]
            cells = []
            for fn in range(3):
                for e in (0, 1):
                    a, b, c = (endpoint[fn][e] for endpoint in endpoints)
                    if c != sub(scale(b, 2), a):
                        raise ValueError("nonaffine numerator rule")
                    for tp, coeff in enumerate((a, sub(b, a))):
                        if any(coeff):
                            cells.append([fn, e, tp, [str(v) for v in coeff]])
            rows.append({"word": word, "cells": cells})
        sections.append(
            {
                "mask": mask,
                "pair_light_massive": order,
                "light_and_massive_signs": signs,
                "z_endpoints": [[str(v) for v in a] for a in zs[:2]],
                "rows": rows,
            }
        )
    doc = {
        "schema": "ttH-null-pair-four-line-one-factor-v1",
        "chart": CHART,
        "scope": "Direct unit and single-factor numerators in eight four-line null-pair sectors. Bare two-loop physical measure, mt²=mu²=1.",
        "functions": [
            "K00: unit four-line",
            "K10: undotted sunset",
            "K01: outer first moment of the four-line integral",
        ],
        "cell_order": [
            "function",
            "epsilon_power",
            "parameter_power",
            "affine_chart_coefficients",
        ],
        "graphs": {g: r[1] for g, r in graphs.items()},
        "sectors": sections,
    }
    return doc, {
        "routing_and_inputs_seconds": ready - start,
        "symbolic_build_and_affinity_checks_seconds": perf_counter() - ready,
    }


def form(value, chart):
    return sum(Q(a) * b for a, b in zip(value, chart, strict=True))


@cache
def gauss(a, b, c, z):
    if z == 1:
        return mp.gamma(c) * mp.gamma(c - a - b) / (mp.gamma(c - a) * mp.gamma(c - b))
    return mp.hyp2f1(a, b, c, sheet(z))


@cache
def moments(fn, z0, z1, e, degree=1):
    j, n = ((0, 0), (1, 0), (0, 1), (0, 2))[fn]
    a, b, c = 2 * e - j, 1 + e - j, 2 - e + n
    scale0 = prefactor(e) * mp.rf(1 - 2 * e + j, n) / mp.rf(2 - e, n)
    if z0 == z1:
        val = scale0 * gauss(a, b, c, z0)
        return tuple(val / (i + 1) for i in range(degree + 1))
    dz = z1 - z0
    if abs(dz) < mp.mpf("1e-9") * max(1, abs(z0), abs(z1)):
        crossing = (1 - z0) / dz
        cuts = [0, crossing, 1] if 0 < crossing < 1 else [0, 1]

        def local(t):
            return scale0 * gauss(a, b, c, z0 + t * dz)

        return tuple(
            mp.quad(lambda t, i=i: t**i * local(t), cuts) for i in range(degree + 1)
        )
    prim = scale0 * (c - 1) / ((a - 1) * (b - 1))
    second = prim * (c - 2) / ((a - 2) * (b - 2))
    p1 = prim * gauss(a - 1, b - 1, c - 1, z1)
    p2 = second * gauss(a - 2, b - 2, c - 2, z1)
    first_two = (
        (p1 - prim * gauss(a - 1, b - 1, c - 1, z0)) / dz,
        p1 / dz
        - second
        * (gauss(a - 2, b - 2, c - 2, z1) - gauss(a - 2, b - 2, c - 2, z0))
        / dz**2,
    )
    if degree == 1:
        return first_two
    third = second * (c - 3) / ((a - 3) * (b - 3))
    twice = (
        p1 / dz
        - 2 * p2 / dz**2
        + 2
        * third
        * (gauss(a - 3, b - 3, c - 3, z1) - gauss(a - 3, b - 3, c - 3, z0))
        / dz**3
    )
    return (*first_two, twice)


def endpoint(table, chart, eps, phases, radius):
    chart = (Q(1), *chart)
    kernels = {}
    for sector in table["sectors"]:
        z0, z1 = (number(form(v, chart)) for v in sector["z_endpoints"])
        raw = {
            (fn, tp): [moments(fn, z0, z1, e)[tp] for e in eps]
            for fn in range(3)
            for tp in (0, 1)
        }
        jets = {
            key: cauchy(
                [e * e * x for e, x in zip(eps, values, strict=True)], phases, radius, 2
            )
            for key, values in raw.items()
        }
        for row in sector["rows"]:
            val = [mp.mpc(0)] * 3
            for fn, ep, tp, affine in row["cells"]:
                q = number(form(affine, chart))
                jet = jets[fn, tp]
                for i in range(ep, 3):
                    val[i] += q * jet[i - ep]
            kernels[tuple(row["word"])] = val
    return kernels


def evaluate(table, integrator=endpoint, complete=False):
    mp.mp.dps = 78
    start = perf_counter()
    graphs, _ = inputs({sec["mask"] for sec in table["sectors"]})
    if any(table["graphs"][g] != v[1] for g, v in graphs.items()):
        raise ValueError("native numerator hash mismatch")
    times = {"read_inputs_seconds": perf_counter() - start}
    out = {
        "schema": "ttH-null-pair-complete-physical-v1"
        if complete
        else "ttH-null-pair-one-factor-physical-v1",
        "laurent_orders": [-2, -1, 0],
        "points": {},
        "signed_graphs_at_500_GeV": {},
    }
    phases = [mp.exp(2j * mp.pi * k / 20) for k in range(20)]
    radius = mp.mpf(".00045")
    eps = [radius * p for p in phases]
    for name, p in POINTS:
        tic = perf_counter()
        chart = tuple(map(Q, json.loads(p.read_bytes())["native_event"]["coordinates"]))
        kernels = integrator(table, chart, eps, phases, radius)
        times[name + "_numeric_seconds"] = perf_counter() - tic
        out["points"][name] = {
            "chart": list(map(str, chart)),
            "tensors": [
                {"word": w, "laurent": list(map(text_pair, v))}
                for w, v in kernels.items()
            ],
        }
        if name == "500_GeV":
            tic = perf_counter()
            for g, (coords, _, weights) in graphs.items():
                supported = (
                    set(weights) <= set(kernels)
                    if complete
                    else set(kernels) <= set(weights)
                )
                if tuple(map(Q, coords)) != chart or not supported:
                    raise ValueError("graph input scope mismatch")
                subset = {w: v for w, v in weights.items() if w in kernels}
                r = signed(subset, kernels)
                r["direct_words"] = r.pop("all_massless_four_line_words")
                out["signed_graphs_at_500_GeV"][g] = r
            times["signed_convolution_seconds"] = perf_counter() - tic
    return out, times


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("action", choices=["build", "evaluate", "probe", "point"])
    p.add_argument("table", type=Path)
    p.add_argument("--output", type=Path)
    p.add_argument("--chart", help="comma-separated h,s,t13,t14,t23,t24")
    p.add_argument("--epsilon", type=Q)
    p.add_argument("--parameter", type=Q)
    a = p.parse_args()
    tic = perf_counter()
    if a.action == "build":
        doc, times = build()
        raw = (json.dumps(doc, indent=2) + "\n").encode()
        a.table.write_bytes(gzip.compress(raw, compresslevel=9, mtime=0))
    elif a.action in ("probe", "point"):
        if a.output is None or a.chart is None or len(a.chart.split(",")) != 6:
            p.error(
                "point and probe require six comma-separated chart coordinates and --output"
            )
        raw = gzip.decompress(a.table.read_bytes())
        table = json.loads(raw)
        chart = tuple(map(Q, a.chart.split(",")))
        if a.action == "probe":
            if a.epsilon is None or a.parameter is None:
                p.error("probe requires --epsilon and --parameter")
            rows = []
            for sec in table["sectors"]:
                for row in sec["rows"]:
                    coeff = [Q(0)] * 3
                    for fn, ep, tp, affine in row["cells"]:
                        coeff[fn] += (
                            form(affine, (Q(1), *chart))
                            * a.epsilon**ep
                            * a.parameter**tp
                        )
                    rows.append(
                        {"word": row["word"], "K00_K10_K01": list(map(str, coeff))}
                    )
            extra = {"epsilon": str(a.epsilon), "parameter": str(a.parameter)}
        else:
            mp.mp.dps = 78
            phases = [mp.exp(2j * mp.pi * k / 20) for k in range(20)]
            radius = mp.mpf(".00045")
            kernels = endpoint(
                table, chart, [radius * q for q in phases], phases, radius
            )
            rows = [
                {"word": word, "laurent": list(map(text_pair, jet))}
                for word, jet in kernels.items()
            ]
            extra = {"laurent_orders": [-2, -1, 0]}
        a.output.write_text(
            json.dumps(
                {
                    "chart": list(map(str, chart)),
                    "table_sha256": hashlib.sha256(raw).hexdigest(),
                    **extra,
                    "rows": rows,
                },
                indent=2,
            )
            + "\n"
        )
        times = {"words": len(rows)}
    else:
        if a.output is None:
            p.error("evaluate requires --output")
        raw = gzip.decompress(a.table.read_bytes())
        doc, times = evaluate(json.loads(raw))
        doc["uncompressed_table_sha256"] = hashlib.sha256(raw).hexdigest()
        a.output.write_text(json.dumps(doc, indent=2) + "\n")
    print(json.dumps({**times, "overall_seconds": perf_counter() - tic}, indent=2))
