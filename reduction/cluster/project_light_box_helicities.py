"""Integrate the common light-box numerator for every helicity and its unaveraged Born interference."""

import argparse
import gzip
import hashlib
import json
from fractions import Fraction as Q
from pathlib import Path
from statistics import median
from time import perf_counter

import mpmath as mp
from evaluate_three_line_sunsets import text_pair
from light_box_born import born_projectors
from light_box_direct import direct_contributions, fixture, low_sector_kernels
from project_light_box_pair import IDS, ORDERS, higher_contributions
from reduce_shared_triangle_chain import (
    ZERO,
    accumulate,
    eliminate,
    pack,
    start_weights,
)
from shared_triangle_chain import FIVE, SIX, chain, load_sources, path_denominator
from sunset_integrals import number


def decode(packet, *, orientation_difference=False):
    schema = (
        "ttH-D0939-minus-D0937-all-spin-singlet-numerator-v1"
        if orientation_difference
        else "ttH-D0937-D0939-all-spin-singlet-numerator-v1"
    )
    if (
        packet["schema"] != schema
        or tuple(packet["native_graphs"]) != IDS
        or packet["colour_multipliers"] != [-6, -6, 1]
        or packet["regulator_degree"] != 1
    ):
        raise ValueError("unexpected native basis")
    sources = [{} for _ in range(16)]
    for word, power, coefficients in packet["words"]:
        word = tuple(word)
        if (
            len(word) != 11
            or word in sources[0]
            or len(coefficients) != 64
            or power < 0
        ):
            raise ValueError("invalid all-helicity numerator row")
        den = 1 << power
        for h, source in enumerate(sources):
            a, b, c, d = (Q(v, den) for v in coefficients[4 * h : 4 * h + 4])
            source[word] = [(a, b), (c, d)]
    if (
        packet["word_counts_left_right_sum_per_helicity"]
        != [[len(sources[0])] * 3] * 16
    ):
        raise ValueError("inconsistent spin coverage")
    return sources


def project_native(sources, factors, words):
    result = {}
    for w in words:
        parts = [[Q(0), Q(0)], [Q(0), Q(0)]]
        for data, (u, v) in zip(sources, factors, strict=True):
            for k, (x, y) in enumerate(data[w]):
                parts[k][0] += u * x - v * y
                parts[k][1] += v * x + u * y
        if any(any(p) for p in parts):
            result[w] = [tuple(p) for p in parts]
    return result


def project_reduced(columns, factors, labels):
    result = {}
    for w in labels:
        parts = [ZERO, ZERO]
        for (x, y), (u, v) in zip(
            zip(columns[w][::2], columns[w][1::2], strict=True), factors, strict=True
        ):
            for k, term, scale in ((0, x, u), (0, y, -v), (1, x, v), (1, y, u)):
                parts[k] = accumulate(
                    parts[k], term, scale.numerator, 0, scale.denominator
                )
        result[w] = parts
    return result


def integrated(source, columns, roots, labels, zeros, kernels, chart, t1):
    low = direct_contributions(source, zeros, kernels)
    active = {w for w in labels if any(v != ZERO for v in columns.get(w, ()))}
    rows = pack(columns, active, roots)
    factors = [[-r.numerator, r.denominator] for r, _ in roots]
    high = higher_contributions(rows, factors, chart, t1)
    total = {}
    for boundary in ("s4", "s0"):
        terms = [
            high[k]
            for k in (
                "sector31",
                "fourteen_massive_daughters",
                "twelve_five_line_T1_" + boundary,
            )
        ]
        total[boundary] = []
        for i, n in enumerate(ORDERS):
            z = mp.fsum(mp.mpc(*v[i]) for v in terms)
            if n >= -2:
                z += mp.fsum(mp.mpc(*low[k]["laurent"][n + 2]) for k in (3, 4))
            total[boundary].append(text_pair(z))
    return {"direct_three_four": low, "selected_higher": high, "total": total}


def physical(raw, mt):
    # Native tree phase and two loop measures. The native two-loop coefficient is in top-mass units.
    phase = -mp.j / ((16 * mp.pi**2) ** 2 * mt)
    return [2 * mp.re(phase * mp.mpc(*v)) for v in raw]


def run(path, output, benchmark=False):
    start = perf_counter()
    mp.mp.dps = 82
    contents = gzip.decompress(path.read_bytes())
    packet = json.loads(contents)
    sources = decode(packet)
    reference, chart, upper, _ = load_sources((("d0937", "n_l^1"),))
    if chart != packet["chart"] or sources[0].keys() != reference[0].keys():
        raise ValueError("different upper-equation support or event")
    mt = packet["point"]["top_mass_GeV"]
    spins, born, born_checks = born_projectors(
        packet["point"], fixture("light-box-born.json")
    )
    t1 = fixture("shared-five-line-T1-physical.json")["points"]["500_GeV"]
    words_t1 = {tuple(r["word"]) for r in t1["two_boundary_scalar_integrals"]}
    zeros, kernels = low_sector_kernels(chart)
    ready = perf_counter()
    equations, daughters, counts = chain(sources, chart, upper, (223, *SIX, *FIVE))
    roots = path_denominator(equations)
    seeds = {w for w, _ in equations}
    four = set.union(*(daughters[m] for m in FIVE))
    labels = four | words_t1
    if words_t1 & (seeds | four) or len(words_t1) != 12 or len(four) != 2364:
        raise ValueError("incompatible triangle and T1 support")
    retained = seeds | labels

    def reduce(columns):
        result = start_weights(columns, seeds | words_t1, roots)
        calls = eliminate(result, equations, retained)
        return result, calls

    built = perf_counter()
    spin_weights, spin_divisions = reduce(sources)
    spin_done = perf_counter()
    collapsed = project_native(sources, born, sources[0].keys())
    combined = perf_counter()
    early, born_divisions = reduce([collapsed])
    early_done = perf_counter()
    late = project_reduced(spin_weights, born, labels)
    late_done = perf_counter()
    # Integer tuples have identical values after cross-multiplication, even for different scale factors.
    coefficients_checked = 0
    for w in labels:
        for (da, a), (db, b) in zip(early[w], late[w], strict=True):
            if len(a) != len(b) or any(
                x * db != y * da for x, y in zip(a, b, strict=True)
            ):
                raise ValueError(
                    f"Born projection and scalar reduction do not commute for {w}"
                )
            coefficients_checked += len(a)
    verified = perf_counter()
    bench = {}
    if benchmark:
        native_inputs = set(sources[0]) & (seeds | words_t1)
        samples = {"project_then_reduce": [], "reduce_16_then_project": []}
        for trial in range(3):
            for route in list(samples)[:: 1 if trial % 2 == 0 else -1]:
                clock = perf_counter()
                if route == "project_then_reduce":
                    reduced, _ = reduce([project_native(sources, born, native_inputs)])
                    answer = {w: reduced[w] for w in labels}
                else:
                    reduced, _ = reduce(sources)
                    answer = project_reduced(reduced, born, labels)
                samples[route].append(perf_counter() - clock)
                if any(answer[w] != early[w] for w in labels):
                    raise ValueError(
                        "timed routes disagree with the exact Born projection"
                    )
        bench = {
            "decoded_native_words_entering_the_selected_higher_equations": len(
                native_inputs
            ),
            "requested_higher_outputs": len(labels),
            "seconds": samples,
            "median_seconds": {k: median(v) for k, v in samples.items()},
        }
    benchmark_done = perf_counter()
    physical_rows = []
    for h, source in enumerate(sources):
        selected = {w: v[2 * h : 2 * h + 2] for w, v in spin_weights.items()}
        physical_rows.append(
            {
                "index": h,
                "helicities": spins[h],
                **integrated(
                    source, selected, roots, labels, zeros, kernels, chart, t1
                ),
            }
        )
    all_spins = perf_counter()
    first = integrated(collapsed, early, roots, labels, zeros, kernels, chart, t1)
    born_done = perf_counter()
    previous = fixture("light-box-pair-projection.json")
    if (
        physical_rows[11]["total"]
        != previous["direct_three_four_plus_selected_higher_laurent"]
        or physical_rows[11]["selected_higher"] != previous["selected_higher_subtotals"]
    ):
        raise ValueError("H11 result differs from published single-helicity control")
    traces = {}
    closure = []
    for boundary in ("s4", "s0"):
        raw = first["total"][boundary]
        for i, component in enumerate(raw):
            terms = [
                mp.mpc(number(p[0]), number(p[1])) * mp.mpc(*row["total"][boundary][i])
                for p, row in zip(born, physical_rows, strict=True)
            ]
            gap = abs(mp.mpc(*component) - mp.fsum(terms)) / max(
                mp.mpf(1), sum(map(abs, terms))
            )
            closure.append(gap)
        re = physical(raw, mt)
        finite = mp.fsum(
            c * (2 * mp.euler) ** (-k) / mp.factorial(-k)
            for c, k in zip(re, ORDERS, strict=True)
        )
        traces[boundary] = {
            "twice_real_raw_measure_GeV_minus2": [mp.nstr(x, 35) for x in re],
            "finite_with_exp_2gammaE_epsilon_GeV_minus2": mp.nstr(finite, 35),
        }
    if max(closure) > mp.mpf("1e-35"):
        raise ValueError("explicit helicity sum disagrees with Born-first projection")
    doc = {
        "schema": "ttH-light-box-pair-selected-all-spin-v1",
        "scope": "Bare, per light flavour, one massive top and unit couplings. All 16 physical helicities and three ordered SU(3) colour components of the two orientations. All direct three- and four-line terms plus the twelve T1 terms, current sector 31 and fourteen induced massive four-line terms.",
        "chart": chart,
        "regulator_orders": ORDERS,
        "raw_amplitude_measure": "d^Dk/(i pi^(D/2)) per loop and mt^2=mu^2=1.",
        "input_logical_sha256": hashlib.sha256(contents).hexdigest(),
        "native_colour_multipliers_of_singlet": packet["colour_multipliers"],
        "all_helicity_singlets": physical_rows,
        "born_projected_before_IBP": first,
        "born_interference": {
            "definition": "2 Re sum_h B_h^dagger G M_h, physical HV external spins, summed over SU(3) colours with no initial-state averaging. Native phase and loop factor -i/[(16 pi^2)^2 mt].",
            "B_dagger_G_times_colour_exact_rationals": [
                [str(x), str(y)] for x, y in born
            ],
            "boundaries": traces,
            "Born_checks": born_checks,
            "max_scaled_difference_from_explicit_helicity_sum": mp.nstr(
                max(closure), 12
            ),
        },
        "reduction": {
            "upper_equations": len(upper),
            "triangle_sectors": counts,
            "scalar_labels": len(labels),
            "spin_columns_nonzero_divisions": spin_divisions,
            "Born_projection_nonzero_divisions": born_divisions,
            "exact_integer_coefficient_comparisons": coefficients_checked,
            "summed_native_words": len(collapsed),
        },
    }
    output.write_text(json.dumps(doc, indent=2) + "\n")
    return {
        "read_and_decode_input_Born_checks_and_prepare_scalar_kernels": ready - start,
        "build_ordinary_equations_and_bound": built - ready,
        "reduce_16_singlets": spin_done - built,
        "project_all_native_words_onto_Born": combined - spin_done,
        "reduce_Born_single_column": early_done - combined,
        "project_reduced_helicity_weights_onto_Born": late_done - early_done,
        "verify_all_requested_polynomial_coefficients": verified - late_done,
        "higher_reduction_benchmark": bench,
        "integrate_all_16_helicities": all_spins - benchmark_done,
        "integrate_Born_first_projection": born_done - all_spins,
        "verify_H11_spin_sum_and_write": perf_counter() - born_done,
        "driver_wall_seconds": perf_counter() - start,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("input", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument(
        "--benchmark",
        action="store_true",
        help="repeat the two routes on identical higher-sector requests",
    )
    a = p.parse_args()
    print(json.dumps(run(a.input, a.output, a.benchmark), indent=2))
