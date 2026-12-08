"""Evaluate all direct massless four-line integrals and their signed graph weights at 500 GeV."""

import argparse
from fractions import Fraction as Q
from functools import cache
import gzip
import hashlib
import json
from math import prod
from pathlib import Path
from time import perf_counter

import mpmath as mp

from build_massless_four_line import DIR, LINES, inputs
from evaluate_three_line_sunsets import POINTS, text_pair
from four_line_moments import gamma_arguments
from native_fit_sensitivity import diagnostic
from sunset_integrals import number
from three_line_sunsets import add, dot, scale
from verify_three_line_sunsets import cauchy, relative


def unit_jet(shape, s):
    log = 0 if shape == "A²" else mp.log(abs(s)) - (mp.j * mp.pi if s > 0 else 0)
    c = mp.mpf(1)
    l1, l2 = -2 * log, mp.mpf(0)
    power = 0
    for n, k, sign in gamma_arguments(shape, 0, 0, (0, 0, 0, 0)):
        l1 -= sign * k * mp.euler
        l2 += sign * k * k * mp.zeta(2) / 2
        for j in range(min(n, 1), max(n, 1)):
            q = sign if n >= 1 else -sign
            if j == 0:
                c *= mp.mpf(k) ** q
                power += q
            else:
                c *= mp.mpf(j) ** q
                r = mp.mpf(k) / j
                l1 += q * r
                l2 -= q * r * r / 2
    if power != -2:
        raise ValueError("unexpected pole order in the scalar corner")
    return c, c * l1, c * (l2 + l1 * l1 / 2)


def jet_mul(a, b):
    return tuple(sum(a[i] * b[k - i] for i in range(k + 1)) for k in range(3))


def coefficient_jet(rule, coords):
    total = [Q(0)] * 3
    for cell in rule:
        n = list(map(Q, cell["epsilon_numerator"]))
        res = (n + [Q(0)] * 3)[:3]
        for root, mult in cell["epsilon_denominator_roots"]:
            root = Q(root)
            if not root:
                raise ValueError(
                    "a rational numerator coefficient has a regulator pole"
                )
            fac = [-1 / root, -1 / root**2, -1 / root**3]
            for _ in range(mult):
                res = jet_mul(res, fac)
        kin = prod(coords[i] for i in cell["kinematic_monomial"])
        for j in range(3):
            total[j] += kin * res[j]
    return total


def outer_geometry(slots):
    # After integrating the two singletons, the outer coordinate contains
    # two massless unit lines and one line with exponent epsilon.
    names = [LINES[i][0] for i in slots]
    rep = next(k for k in names if names.count(k) == 2)
    radii = [LINES[i][1] for i in slots if LINES[i][0] == rep]
    singles = [LINES[i] for i in slots if LINES[i][0] != rep]
    (a, ra, _), (b, rb, _) = singles
    ca, cb = next(
        (a0, b0)
        for a0 in (-1, 1)
        for b0 in (-1, 1)
        if add(scale(DIR[a], a0), scale(DIR[b], b0)) == DIR[rep]
    )
    center = add(scale(ra, ca), scale(rb, cb))
    if center in radii:
        return "bubble"
    radii.append(center)
    intervals = []
    for i in range(3):
        for j in range(i):
            delta = add(radii[i], scale(radii[j], -1))
            inv = dot(delta, delta)
            if any(inv):
                if inv != (0, 0, 1, 0, 0, 0, 0):
                    raise ValueError("external pair has a scale other than s")
                intervals.append((i, j))
    ((i, j),) = intervals
    return "triangle_fractional" if 2 in (i, j) else "triangle_unit"


@cache
def iterated_scalar(geometry, s, e):
    log = mp.log(abs(s)) - (mp.j * mp.pi if s > 0 else 0)
    inner = mp.gamma(e) * mp.gamma(1 - e) ** 2 / mp.gamma(2 - 2 * e)
    outer = mp.gamma(2 * e) / mp.gamma(2 - 3 * e)
    if geometry == "bubble":
        pair = mp.gamma(1 - 2 * e) * mp.gamma(1 - e) / mp.gamma(1 + e)
    elif geometry == "triangle_fractional":
        pair = mp.gamma(1 - 2 * e) * mp.gamma(-e) / mp.gamma(e)
    else:
        pair = mp.gamma(1 - 2 * e) ** 2
    return inner * outer * pair * mp.exp(-2 * e * log)


def endpoint(table, doc):
    chart = tuple(map(Q, doc["native_event"]["coordinates"]))
    units = {}
    kernels = {}
    for sector in table["sectors"]:
        if not sector["shape"]:
            continue
        mask = sector["mask"]
        j = unit_jet(sector["shape"], number(chart[1]))
        units[mask] = list(map(text_pair, j))
        for row in sector["rows"]:
            coeff = coefficient_jet(row["coefficient"], chart)
            w = tuple(row["word"])
            kernels[w] = jet_mul(tuple(map(number, coeff)), j)
    return chart, units, kernels


def signed(weights, kernels):
    by = {}
    total = [mp.mpc(0)] * 3
    repeat = [0j] * 3
    graph_terms = 0
    for w, reg in weights.items():
        if w not in kernels:
            continue
        graph_terms += 1
        m = sum(1 << i for i, p in enumerate(w[:8]) if p > 0)
        values = jet_mul([mp.mpc(*reg[i]) for i in range(3)], kernels[w])
        loose = jet_mul(
            [complex(*reg[i]) for i in range(3)], list(map(complex, kernels[w]))
        )
        local = by.setdefault(m, [mp.mpc(0)] * 3)
        for i in range(3):
            total[i] += values[i]
            repeat[i] += loose[i]
            local[i] += values[i]
    return {
        "all_massless_four_line_words": len(weights),
        "fitted_degree_subtotals": diagnostic(weights, kernels),
        "words_in_nonzero_sectors": graph_terms,
        "signed_laurent": list(map(text_pair, total)),
        "by_sector": {m: list(map(text_pair, q)) for m, q in by.items()},
        "finite_binary64_reaccumulation_absolute_difference": mp.nstr(
            abs(total[2] - repeat[2]), 10
        ),
    }


def unexpanded(cell, chart, e):
    vals = [number(Q(x)) for x in cell["epsilon_numerator"]]
    return (
        prod(chart[i] for i in cell["kinematic_monomial"])
        * mp.polyval(vals[::-1], e)
        / prod((e - number(Q(q))) ** n for q, n in cell["epsilon_denominator_roots"])
    )


def independent(table, doc, units, charts, weights, results):
    s = number(charts[1])
    radius = mp.mpf("0.0006")
    phases = [mp.exp(2 * mp.pi * mp.j * k / 16) for k in range(16)]
    eps = [z * radius for z in phases]
    scalar_gap = graph_gap = de_gap = mp.mpf(0)
    tx = tuple(map(number, charts))
    totals = {g: [mp.mpc(0)] * 16 for g in weights}
    unit_checks = 0
    for sect in table["sectors"]:
        if not sect["shape"]:
            continue
        mask = sect["mask"]
        geom = outer_geometry(sect["slots"])
        values = [iterated_scalar(geom, s, e) for e in eps]
        actual = cauchy(
            [e**2 * y for e, y in zip(eps, values, strict=True)], phases, radius, 2
        )
        for v, pair in zip(actual, units[mask], strict=True):
            scalar_gap = max(scalar_gap, relative(v, mp.mpc(*pair)))
            unit_checks += 1
        if mask == 23:
            canon = next(r for r in doc["canonical"] if r["published_row"] == 20)
            crossed = {
                n["edge"]: n["rho"] for n in doc["native_routing_witness"]["edges"]
            }
            if (
                sum(1 << (crossed[table_edges] - 1) for table_edges in (7, 8, 9, 12))
                != 89
            ):
                raise ValueError("incorrect native mask 23 to T1 sector 89 crossing")
            y = cauchy(
                [
                    e * e * (1 - 3 * e) * (1 - 2 * e) * v
                    for e, v in zip(eps, values, strict=True)
                ],
                phases,
                radius,
                4,
            )
            for item, v in zip(canon["coefficients"], y, strict=True):
                for pre in ("", "alternate_"):
                    de = mp.mpc(item[pre + "re"], item[pre + "im"])
                    de_gap = max(de_gap, relative(v, de))
                    if abs(v - de) > 2 * mp.mpf(
                        item["alternate_error" if pre else "primary_error"]
                    ) + mp.mpf("1e-31") * max(1, abs(v)):
                        raise ValueError(
                            "T1 transport differs from the iterated corner"
                        )
        if weights:
            # Aggregate rational cells before evaluating at complex epsilon.
            # Identical cells keep all correlations among repeated graph words.
            aggregated = {g: {} for g in weights}
            for row in sect["rows"]:
                w = tuple(row["word"])
                for g in weights:
                    if w not in weights[g][2]:
                        continue
                    reg = weights[g][2][w]
                    for cell in row["coefficient"]:
                        key = (
                            tuple(cell["epsilon_numerator"]),
                            tuple(map(tuple, cell["epsilon_denominator_roots"])),
                        )
                        tmp = aggregated[g].setdefault(key, [mp.mpc(0)] * 5)
                        kin = prod(tx[i] for i in cell["kinematic_monomial"])
                        for i in range(5):
                            tmp[i] += kin * mp.mpc(*reg[i])
            for g, agg in aggregated.items():
                for (pn, den), reg in agg.items():
                    cell = {
                        "epsilon_numerator": pn,
                        "epsilon_denominator_roots": den,
                        "kinematic_monomial": [],
                    }
                    for i, e in enumerate(eps):
                        totals[g][i] += (
                            values[i]
                            * unexpanded(cell, tx, e)
                            * mp.polyval(reg[::-1], e)
                        )
    for graph, y in totals.items():
        got = cauchy(
            [e * e * v for e, v in zip(eps, y, strict=True)], phases, radius, 2
        )
        for v, pair in zip(got, results[graph]["signed_laurent"], strict=True):
            graph_gap = max(graph_gap, relative(v, mp.mpc(*pair)))
    if max(scalar_gap, graph_gap) > mp.mpf("1e-24"):
        raise ValueError(
            "independent loop-by-loop integration or signed Laurent extraction failed"
        )
    return {
        "unit_laurent_checks": unit_checks,
        "max_scaled_unit_difference": mp.nstr(scalar_gap, 10),
        "T1_row20_two_boundaries_five_weights_max_scaled_difference": mp.nstr(
            de_gap, 10
        ),
        "signed_checks": 3 * len(totals),
        "max_scaled_signed_difference": mp.nstr(graph_gap, 10),
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("table", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    mp.mp.dps = 80
    start = perf_counter()
    raw = gzip.decompress(args.table.read_bytes())
    table = json.loads(raw)
    graphs, _ = inputs()
    if any(table["graphs"][g]["source_sha256"] != v[1] for g, v in graphs.items()):
        raise ValueError("signed graph inputs differ from the symbolic build")
    out = {
        "schema": "ttH-direct-massless-four-line-physical-v1",
        "uncompressed_table_sha256": hashlib.sha256(raw).hexdigest(),
        "powers": [-2, -1, 0],
        "measure": "d^Dk/(i pi^(D/2)) per loop; mt²=mu²=1; +i0; no exponential Euler factors.",
        "scope": "Direct massless four-line terms of the H11 singlet at 500 GeV. The second endpoint is scalar only.",
        "points": {},
        "signed_graphs_at_500_GeV": {},
        "checks": {},
    }
    times = {"input_seconds": perf_counter() - start}
    for name, path in POINTS:
        doc = json.loads(path.read_bytes())
        now = perf_counter()
        charts, units, kernels = endpoint(table, doc)
        times[name + "_point_evaluation_seconds"] = perf_counter() - now
        out["points"][name] = {
            "native_event": doc["native_event"],
            "unit_corners": units,
        }
        full = name == "500_GeV"
        if full:
            if any(tuple(map(Q, rec[0])) != charts for rec in graphs.values()):
                raise ValueError("numerator event mismatch")
            now = perf_counter()
            out["signed_graphs_at_500_GeV"] = {
                g: signed(v[2], kernels) for g, v in graphs.items()
            }
            times["signed_graph_seconds"] = perf_counter() - now
        now = perf_counter()
        out["checks"][name] = independent(
            table,
            doc,
            units,
            charts,
            graphs if full else {},
            out["signed_graphs_at_500_GeV"],
        )
        times[name + "_independent_integration_seconds"] = perf_counter() - now
    args.output.write_text(json.dumps(out, indent=2) + "\n")
    print(
        json.dumps(
            {
                **times,
                "evaluation_and_independent_checks_seconds": perf_counter() - start,
                "finite": {
                    g: r["signed_laurent"][-1]
                    for g, r in out["signed_graphs_at_500_GeV"].items()
                },
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
