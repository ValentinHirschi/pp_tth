"""Integrate all four sectors with one massive line and coincident massless bubble momentum."""

import argparse
from collections import Counter, defaultdict
from math import prod
from functools import cache
from fractions import Fraction as Q
import gzip
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from time import perf_counter

import mpmath as mp

from build_massless_four_line import DIR, KIN, LINES, Sector, inputs
from four_line_moments import ratio, simplify
from evaluate_massless_four_line import coefficient_jet, jet_mul, signed, unit_jet
from evaluate_three_line_sunsets import POINTS, text_pair
from sunset_integrals import number
from three_line_sunsets import add, dot, scale, check_routing
from verify_d0409_scaleless import external_gram, symanzik
from verify_three_line_sunsets import cauchy, relative, sheet


def coincident():
    cases = {}
    for slots in combinations(range(8), 4):
        groups = {g: [i for i in slots if LINES[i][0] == g] for g in DIR}
        if any(len(groups[k]) != 1 for k in ("k", "k-l")) or len(groups["l"]) != 2:
            continue
        a, b = sorted(groups["l"], key=lambda i: -LINES[i][2])
        if not LINES[a][2] or LINES[b][2]:
            continue
        c, d = groups["k"][0], groups["k-l"][0]
        center = add(LINES[c][1], scale(LINES[d][1], -1))
        if center != LINES[b][1]:
            continue
        q = add(LINES[a][1], scale(center, -1))
        cases[sum(1 << i for i in slots)] = (slots, (a, b, c, d), dot(q, q))
    if len(cases) != 4:
        raise ValueError("unexpected coincident massless lines")
    return cases


class CoincidentSector(Sector):
    def __init__(self, order, virtuality):
        self.shape = "A²" if virtuality == (1, 0, 0, 0, 0, 0, 0) else "coincident"
        edges = [
            {
                "loops": DIR[LINES[i][0]],
                "shift": LINES[i][1],
                "massless": not LINES[i][2],
            }
            for i in order
        ]
        for chart in [[0] * 6] + [[int(i == j) for i in range(6)] for j in range(6)]:
            u, f = symanzik(edges, external_gram(chart))
            z = sum(a * b for a, b in zip([1, *chart], virtuality, strict=True))
            # F = a U - z a[b(c+d)+cd] at all values of the external chart.
            expected = Counter(
                {tuple(sorted((0, *term))): value for term, value in u.items()}
            )
            for term in [(0, 1, 2), (0, 1, 3), (0, 2, 3)]:
                expected[term] -= z
            if f != {k: v for k, v in expected.items() if v}:
                raise ValueError("wrong coincident sector F")
        self.prepare_tensors(order, edges, u)

    def reduction(self, word):
        if self.shape == "A²":
            cells = super().reduction(word)
            if any(Q(root) == 0 for cell in cells for root, _ in cell["epsilon_denominator_roots"]):
                raise ValueError("unexpected regulator pole in the on-shell tensor coefficient")
            return cells
        cells = defaultdict(Counter)
        for p, r, poly in self.wick(word):
            for monomial, val in poly.items():
                powers = tuple(monomial.count(i) for i in range(4))
                pref, factors = ratio("coincident", p, r, powers, monomial.count(10))
                coords = tuple(v - 4 for v in monomial if 4 <= v < 10)
                shifts = (-p, r - powers[0], r + p)
                if 2 + shifts[2] <= 0:
                    raise ValueError("the shifted hypergeometric denominator is singular at epsilon=0")
                cells[(coords, shifts)][factors] += val * pref
        out = []
        for (coords, shifts), terms in sorted(cells.items()):
            item = simplify(terms)
            if item:
                if any(Q(q) == 0 for q, _ in item["epsilon_denominator_roots"]):
                    raise ValueError(
                        "unexpected regulator pole outside the common double pole"
                    )
                out.append(
                    {
                        "kinematic_monomial": coords,
                        "hypergeometric_shifts": shifts,
                        **item,
                    }
                )
        return out


def build():
    start = perf_counter()
    check_routing()
    cases = coincident()
    graphs, targets = inputs(set(cases))
    ready = perf_counter()
    sections = []
    for mask, (slots, order, virt) in cases.items():
        sector = CoincidentSector(order, virt)
        rows = [
            {"word": w, "coefficient": sector.reduction(w)}
            for w in sorted(targets[slots])
        ]
        sections.append(
            {
                "mask": mask,
                "parameter_order": order,
                "slots": slots,
                "Q_squared": list(map(str, virt)),
                "shape": sector.shape,
                "rows": rows,
            }
        )
    return {
        "schema": "ttH-four-line-coincident-massless-insertion-v1",
        "kinematic_variables": KIN,
        "sectors": sections,
        "graphs": {g: rec[1] for g, rec in graphs.items()},
    }, {
        "routing_and_source_seconds": ready - start,
        "symbolic_integration_seconds": perf_counter() - ready,
    }


@cache
def prefactor(e):
    return (
        mp.gamma(2 * e)
        * mp.gamma(e)
        * mp.gamma(1 - e) ** 2
        * mp.gamma(1 - 2 * e)
        / (mp.gamma(2 - 2 * e) * mp.gamma(2 - e))
    )


def corner(z, e):
    if z == 1:
        return (
            mp.gamma(2 * e)
            * mp.gamma(e)
            * mp.gamma(1 - e) ** 2
            * mp.gamma(1 - 4 * e)
            / (mp.gamma(2 - 2 * e) * mp.gamma(2 - 3 * e))
        )
    return prefactor(e) * mp.hyp2f1(2 * e, 1 + e, 2 - e, sheet(z))


def off_shell_jet(z):
    # After integrating the unit massless bubble, the outer Euler moment is
    # integral dt t^epsilon (1-t)^(-2epsilon) (1-zt-i0)^(-2epsilon).
    # Move the t-dependent gamma ratio into this Euler representation.
    # The remaining prefactor is Gamma(2e)/e * Gamma(1-e)^2 / Gamma(2-2e).
    phase_log = lambda x: mp.log(x) if x > 0 else mp.log(-x) - mp.j * mp.pi

    def moment(t, n):
        if t in (0, 1) or not 1 - z * t:
            return 0
        log = mp.log(t) - 2 * mp.log1p(-t) - 2 * phase_log(1 - z * t)
        return log**n

    points = [0, 1 / z, 1] if z > 1 else [0, mp.mpf(".5"), 1]
    first = mp.quad(lambda t: moment(t, 1), points)
    second = mp.quad(lambda t: moment(t, 2), points) / 2
    a = 2 - 2 * mp.euler
    b = 2 + mp.zeta(2) + a * a / 2
    return mp.mpf(1) / 2, (first + a) / 2, (second + a * first + b) / 2


@cache
def rational_value(numerator, denominator, e):
    return mp.polyval([number(i) for i in reversed(numerator)], e) / prod(
        (e - number(q)) ** m for q, m in denominator
    )


@cache
def shifted_period(z, e, shifts):
    a, b, c = shifts
    return prefactor(e) * mp.hyp2f1(2 * e + a, 1 + e + b, 2 - e + c, sheet(z))


def sample_rows(sector, z, coords, eps):
    numeric = tuple(map(number, coords))
    out = {}
    for row in sector["rows"]:
        values = [mp.mpc(0)] * len(eps)
        for cell in row["coefficient"]:
            mon = prod(numeric[i] for i in cell["kinematic_monomial"])
            pn = tuple(cell["epsilon_numerator"])
            den = tuple(map(tuple, cell["epsilon_denominator_roots"]))
            shifts = tuple(cell["hypergeometric_shifts"])
            for i, e in enumerate(eps):
                values[i] += (
                    mon * rational_value(pn, den, e) * shifted_period(z, e, shifts)
                )
        out[tuple(row["word"])] = values
    return out


def evaluate(table):
    mp.mp.dps = 80
    graphs, _ = inputs({v["mask"] for v in table["sectors"]})
    if any(table["graphs"][g] != src[1] for g, src in graphs.items()):
        raise ValueError("signed input identity mismatch")
    result = {
        "schema": "ttH-coincident-four-line-physical-v1",
        "orders": [-2, -1, 0],
        "scope": "Raw H11 singlet at 500 GeV. Every direct word in four massive-line sectors, masks 89, 102, 153 and 166. The fixed-mass paper1 point is scalar only.",
        "points": {},
        "signed_graphs_at_500_GeV": {},
    }
    times = {}
    for name, path in POINTS:
        start = perf_counter()
        doc = json.loads(path.read_bytes())
        coords = tuple(map(Q, doc["native_event"]["coordinates"]))
        kernels = {}
        scalar = {}
        jets = {}
        phases = [mp.exp(2 * mp.pi * mp.j * i / 16) for i in range(16)]
        radius = mp.mpf(".0006")
        eps = [ph * radius for ph in phases]
        regulator_samples = {}
        for sec in table["sectors"]:
            z = sum(
                x * Q(k) for x, k in zip([1, *coords], sec["Q_squared"], strict=True)
            )
            if z not in jets:
                jets[z] = unit_jet("A²", 1) if z == 1 else off_shell_jet(number(z))
            j = jets[z]
            scalar[sec["mask"]] = {"z": str(z), "unit": list(map(text_pair, j))}
            if z == 1:
                for row in sec["rows"]:
                    coeff = tuple(
                        map(number, coefficient_jet(row["coefficient"], coords))
                    )
                    w = tuple(row["word"])
                    kernels[w] = jet_mul(coeff, j)
                    regulator_samples[w] = [
                        corner(number(z), e)
                        * sum(
                            prod(number(coords[i]) for i in cell["kinematic_monomial"])
                            * rational_value(
                                tuple(cell["epsilon_numerator"]),
                                tuple(map(tuple, cell["epsilon_denominator_roots"])),
                                e,
                            )
                            for cell in row["coefficient"]
                        )
                        for e in eps
                    ]
            else:
                values = sample_rows(sec, number(z), coords, eps)
                regulator_samples.update(values)
                kernels.update(
                    {
                        w: cauchy(
                            [e * e * y for e, y in zip(eps, v, strict=True)],
                            phases,
                            radius,
                            2,
                        )
                        for w, v in values.items()
                    }
                )
        times[name + "_evaluation_seconds"] = perf_counter() - start
        start = perf_counter()
        graph_values = {}
        if name == "500_GeV":
            for g, (chart, _, weights) in graphs.items():
                if coords != tuple(map(Q, chart)):
                    raise ValueError("wrong graph event")
                kept = {w: c for w, c in weights.items() if w in kernels}
                info = signed(kept, kernels)
                if len(kept) != 144:
                    raise ValueError("signed graph support incomplete")
                info["included_direct_words"] = info.pop("all_massless_four_line_words")
                graph_values[g] = info
            result["signed_graphs_at_500_GeV"] = graph_values
        times[name + "_convolution_seconds"] = perf_counter() - start
        start = perf_counter()
        worst = t1worst = graph_gap = mp.mpf(0)
        if graph_values:
            for graph, record in graph_values.items():
                weights = graphs[graph][2]
                samples = [mp.mpc(0)] * len(eps)
                for w, values in regulator_samples.items():
                    reg = [mp.mpc(*weights[w][k]) for k in range(5)]
                    for i, e in enumerate(eps):
                        samples[i] += values[i] * mp.polyval(reg[::-1], e)
                fit = cauchy(
                    [e * e * y for e, y in zip(eps, samples, strict=True)],
                    phases,
                    radius,
                    2,
                )
                for x, pair in zip(fit, record["signed_laurent"], strict=True):
                    graph_gap = max(graph_gap, relative(x, mp.mpc(*pair)))
        if graph_gap > mp.mpf("1e-24"):
            raise ValueError("signed pre-expansion convolution differs")
        for z, jet in jets.items():
            raw = [corner(number(z), e) for e in eps]
            for actual, value in zip(
                cauchy(
                    [v * e**2 for e, v in zip(eps, raw, strict=True)], phases, radius, 2
                ),
                jet,
                strict=True,
            ):
                worst = max(worst, relative(actual, value))
            if z == 1:
                ma = next(q for q in doc["canonical"] if q["published_row"] == 1)
                norm = [
                    v * 2 * e * e * (1 - 2 * e) * (1 - 3 * e)
                    for e, v in zip(eps, raw, strict=True)
                ]
                for val, item in zip(
                    cauchy(norm, phases, radius, 4), ma["coefficients"], strict=True
                ):
                    for prefix in ("", "alternate_"):
                        given = mp.mpc(item[prefix + "re"], item[prefix + "im"])
                        t1worst = max(t1worst, relative(val, given))
                        if abs(val - given) > 2 * mp.mpf(
                            item["alternate_error" if prefix else "primary_error"]
                        ) + mp.mpf("1e-31") * max(1, abs(val)):
                            raise ValueError(
                                "on-shell normalization disagrees with T1[1]"
                            )
        if worst > mp.mpf("1e-25"):
            raise ValueError(f"physical scalar discrepancy {worst}")
        result["points"][name] = {
            "native_event": doc["native_event"],
            "scalar_rows": scalar,
            "max_scaled_graph_convolution_difference": mp.nstr(graph_gap, 12)
            if graph_values
            else None,
            "max_scaled_unexpanded_scalar_residual": mp.nstr(worst, 12),
            "max_scaled_T1_both_boundaries_weights_0_to_4": mp.nstr(t1worst, 12),
        }
        times[name + "_independent_scalar_validation_seconds"] = perf_counter() - start
    return result, times


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("action", choices=["build", "evaluate"])
    p.add_argument("table", type=Path)
    p.add_argument("--output", type=Path)
    a = p.parse_args()
    start = perf_counter()
    if a.action == "build":
        doc, measures = build()
        raw = (json.dumps(doc, indent=2) + "\n").encode()
        a.table.write_bytes(gzip.compress(raw, compresslevel=9, mtime=0))
        print(
            json.dumps(
                {
                    **measures,
                    "build_and_input_seconds": perf_counter() - start,
                    "rows": sum(len(s["rows"]) for s in doc["sectors"]),
                    "uncompressed_sha256": sha256(raw).hexdigest(),
                }
            )
        )
    else:
        if not a.output:
            p.error("evaluate requires --output")
        raw = gzip.decompress(a.table.read_bytes())
        doc, times = evaluate(json.loads(raw))
        doc["table_uncompressed_sha256"] = sha256(raw).hexdigest()
        a.output.write_text(json.dumps(doc, indent=2) + "\n")
        print(
            json.dumps(
                {
                    **times,
                    "total_seconds": perf_counter() - start,
                    "finite": {
                        g: r["signed_laurent"][-1]
                        for g, r in doc["signed_graphs_at_500_GeV"].items()
                    },
                },
                indent=2,
            )
        )


if __name__ == "__main__":
    main()
