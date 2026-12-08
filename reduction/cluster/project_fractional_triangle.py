"""Collect fixed-event helicity/colour coefficients before evaluating the shared scalar integrals."""

import argparse
import gzip
import hashlib
import json
from collections import defaultdict
from fractions import Fraction as Q
from pathlib import Path
from time import perf_counter

import mpmath as mp
from build_massless_four_line import inputs
from evaluate_fractional_triangle import endpoint, point_charts
from evaluate_massless_four_line import jet_mul
from evaluate_three_line_sunsets import text_pair
from fractional_triangle_four_line import KERNELS
from fractional_triangle_kernels import amplitude_prefactors, gauss_nodes, integrate
from null_pair_four_line import form
from null_pair_tensor import polynomial
from sunset_integrals import number
from verify_three_line_sunsets import relative

# This family has one available native H11 singlet source for each of two powers.
FLAVOUR = {"d0937": "n_l^1", "d0496": "n_l^0"}


def collect(sources):
    weights = defaultdict(dict)
    for power, source in sources:
        for w, coeff in source.items():
            series = weights[w].setdefault(power, [[Q(0), Q(0)] for _ in range(3)])
            for order in range(3):
                for part, x in enumerate(coeff[order]):
                    series[order][part] += Q(x)
    return weights


def add_weight(bucket, flavour, series, coefficient, shift=0):
    jet = bucket.setdefault(flavour, [[Q(0), Q(0)] for _ in range(3)])
    for i in range(3 - shift):
        for part, c in enumerate(series[i]):
            jet[shift + i][part] += coefficient * c


def project(table, weights, chart):
    reduced = {}
    for sector in table["sectors"]:
        sums = {}
        for row in sector["rows"]:
            word = tuple(row["word"])
            for (fn, e, t), v in polynomial(row, chart).items():
                if not v:
                    continue
                bucket = sums.setdefault((fn, t), {})
                for power, series in weights[word].items():
                    add_weight(bucket, power, series, v, e)
        reduced[sector["mask"]] = {
            key: val
            for key, val in sums.items()
            if any(c for jet in val.values() for pair in jet for c in pair)
        }
    return reduced


def moments_and_contract(sectors, reduced, chart):
    nodes = gauss_nodes(48)
    prefs = [amplitude_prefactors(*k) for k in KERNELS]
    denom = tuple(map(number, (Q(1, 48), Q(7, 288), Q(37, 1728))))
    out = defaultdict(lambda: [mp.mpc(0)] * 3)
    for sec in sectors:
        weights = reduced[sec["mask"]]
        geo = [form(x, (1, *chart)) for x in sec["u2_v2_interval"]]
        evaluated = integrate(
            sec["outer_masses_squared"], geo, KERNELS, weights, nodes, 8, prefs
        )
        for key, by_flavour in weights.items():
            jet = jet_mul(denom, evaluated[key])
            for label, coeffs in by_flavour.items():
                weight = [mp.mpc(number(a), number(b)) for a, b in coeffs]
                for i, v in enumerate(jet_mul(weight, jet)):
                    out[label][i] += v
    return out


def word_sum(weights, integrals):
    total = [mp.mpc(0)] * 3
    for word, series in weights.items():
        contribution = jet_mul([mp.mpc(*series[i]) for i in range(3)], integrals[word])
        for i, value in enumerate(contribution):
            total[i] += value
    return list(map(text_pair, total))


def moment_rows(reduced):
    rows = []
    for mask, sector in reduced.items():
        for (f, t), powers in sorted(sector.items()):
            rows.append(
                {
                    "mask": mask,
                    "K_jn": KERNELS[f],
                    "parameter_power": t,
                    "flavour_epsilon_jets_before_common_denominator": {
                        g: [[str(a), str(b)] for a, b in jet]
                        for g, jet in powers.items()
                    },
                }
            )
    return rows


def calculate(table_path, physical_path, output):
    mp.mp.dps = 60
    times = {}
    start = perf_counter()
    raw = gzip.decompress(table_path.read_bytes())
    table = json.loads(raw)
    phy = json.loads(gzip.decompress(physical_path.read_bytes()))
    chart = point_charts()["500_GeV"]
    graphs, _ = inputs({s["mask"] for s in table["sectors"]})
    if {g: v[1] for g, v in graphs.items()} != table["graph_input_sha256"] or any(
        tuple(map(Q, v[0])) != chart for v in graphs.values()
    ):
        raise ValueError("wrong native projected graph source or chart")
    times["read_seconds"] = perf_counter() - start
    tic = perf_counter()
    weights = collect((FLAVOUR[g], v[2]) for g, v in graphs.items())
    times["collect_native_words_seconds"] = perf_counter() - tic
    tic = perf_counter()
    reduced = project(table, weights, chart)
    times["project_to_scalar_moments_seconds"] = perf_counter() - tic
    tic = perf_counter()
    result = moments_and_contract(table["sectors"], reduced, chart)
    times["shared_moments_and_two_flavours_seconds"] = perf_counter() - tic
    times["projection_first_total_excluding_input_io_seconds"] = sum(
        times[k]
        for k in (
            "collect_native_words_seconds",
            "project_to_scalar_moments_seconds",
            "shared_moments_and_two_flavours_seconds",
        )
    )
    # Compare identical fixed-event weights, tolerances and quadrature in all three modes.
    tic = perf_counter()
    common = endpoint(table, chart)
    shared = {g: word_sum(v[2], common) for g, v in graphs.items()}
    times["one_scalar_table_then_both_contractions_seconds"] = perf_counter() - tic
    tic = perf_counter()
    separate = {g: word_sum(v[2], endpoint(table, chart)) for g, v in graphs.items()}
    times["two_independent_word_table_evaluations_and_contractions_seconds"] = (
        perf_counter() - tic
    )
    times["scope"] = (
        "One in-process measurement of each strategy computing the same six signed Laurent coefficients. All three use the same prebuilt symbolic reduction, archived numerators, 60-digit arithmetic and quadrature. Input IO is reported separately. The projection-first time includes exact coefficient collection."
    )
    worst = mp.mpf(0)
    for g, power in FLAVOUR.items():
        ref = phy["signed_graphs_at_500_GeV"][g]["signed_laurent"]
        if shared[g] != separate[g] or ref != separate[g]:
            raise ValueError("shared and individual word evaluations differ")
        for a, b in zip(result[power], ref, strict=True):
            worst = max(worst, relative(a, mp.mpc(*b)))
    if worst > mp.mpf("1e-33"):
        raise ValueError("projection-first contraction differs")
    rows = moment_rows(reduced)
    doc = {
        "schema": "ttH-projected-fractional-triangle-H11-singlet-v1",
        "scope": "One bare H11 colour singlet, two available routed graph sources, fixed 500 GeV numerator and scalar kinematics; one massive top. One common scalar list, separate light-flavour powers.",
        "chart": list(map(str, chart)),
        "common_denominator": table["common_denominator"],
        "source_flavour": FLAVOUR,
        "source_sha256": table["graph_input_sha256"],
        "table_sha256": hashlib.sha256(raw).hexdigest(),
        "native_word_instances": sum(len(v[2]) for v in graphs.values()),
        "distinct_words": len(weights),
        "active_sector_function_moments": len(rows),
        "projected_rows": rows,
        "signed_laurent": {g: list(map(text_pair, v)) for g, v in result.items()},
        "max_scaled_difference_from_word_tables": mp.nstr(worst, 12),
    }
    data = (json.dumps(doc, indent=2) + "\n").encode()
    output.write_bytes(gzip.compress(data, mtime=0))
    return {
        **times,
        "logical_sha256": hashlib.sha256(data).hexdigest(),
        "including_all_three_modes_and_output_seconds": perf_counter() - start,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("table", type=Path)
    p.add_argument("physical", type=Path)
    p.add_argument("output", type=Path)
    a = p.parse_args()
    print(json.dumps(calculate(a.table, a.physical, a.output), indent=2))
