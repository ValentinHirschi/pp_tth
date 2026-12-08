"""Combine the two light-box orientations at the native 500 GeV H11 colour singlet."""

import argparse
import gzip
import hashlib
import json
from fractions import Fraction as Q
from itertools import zip_longest
from pathlib import Path
from statistics import median
from time import perf_counter

import mpmath as mp
from dotted_null_pair_scalars import weight_parts
from evaluate_massless_five_line import (
    canonical_jets,
    collect,
    gamma_contraction,
    laurent,
)
from evaluate_three_line_sunsets import text_pair
from light_box_direct import direct_contributions, fixture, low_sector_kernels
from reduce_shared_triangle_chain import (
    ZERO,
    accumulate,
    eliminate,
    pack,
    start_weights,
)
from shared_nonplanar_requests import mask
from shared_triangle_chain import (
    FIVE,
    ROOT,
    SIX,
    chain,
    load_sources,
    native_weights,
    path_denominator,
)
from sunset_integrals import number
from verify_shared_triangle_chain import check_source_degree

IDS = ("9c3ea7907140e0a1bf78134d2919657a", "93d3e33e72a58a17083dcf44f8afdd64")
ORDERS = tuple(range(-4, 1))


def check_basis(left, right):
    if (left["native_id"], right["native_id"]) != IDS:
        raise ValueError("expected the two opposite light-box orientations")
    for key in (
        "point",
        "model_fingerprint",
        "exact_kinematic_chart",
        "physical_edge_order",
        "isp_constants",
    ):
        if left[key] != right[key]:
            raise ValueError(f"different {key} for the two orientations")
    if any(
        (doc["helicity_index"], doc["ordered_colour_index"]) != (11, 2)
        for doc in (left, right)
    ):
        raise ValueError("expected H11 singlets")
    for first, second in zip(left["isp_forms"], right["isp_forms"], strict=True):
        if (
            len(first) != 11
            or [(-c if i in (2, 7, 8, 9, 10) else c) for i, c in enumerate(first)]
            != second
        ):
            raise ValueError("second native loop is not reversed in the ISP map")


def sum_numerators(left, right):
    combined = left.copy()
    for w, coeffs in right.items():
        if w not in combined:
            combined[w] = coeffs
            continue
        merged = [
            tuple(x + y for x, y in zip(a, b, strict=True))
            for a, b in zip_longest(combined[w], coeffs, fillvalue=(0, 0))
        ]
        if any(any(c) for c in merged):
            combined[w] = merged
        else:
            del combined[w]
    return combined


def orientation_fit_differences(left, right):
    differences, scales = [Q(0)] * 3, [Q(0)] * 3
    for w in left.keys() | right.keys():
        for i, (a, b) in enumerate(
            zip_longest(left.get(w, ()), right.get(w, ()), fillvalue=(0, 0))
        ):
            differences[i] = max(
                differences[i], (a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2
            )
            scales[i] = max(scales[i], a[0] ** 2 + a[1] ** 2, b[0] ** 2 + b[1] ** 2)
    return {
        "max_absolute_by_epsilon_order": [
            mp.nstr(mp.sqrt(number(x)), 20) for x in differences
        ],
        "max_coefficient_by_epsilon_order": [
            mp.nstr(mp.sqrt(number(x)), 20) for x in scales
        ],
    }


def exact_additivity(separate, combined, labels):
    comparisons = 0
    for word in labels:
        a, b, c, d = separate.get(word, (ZERO,) * 4)
        x, y = combined.get(word, (ZERO,) * 2)
        for (dl, pl), (dr, pr), (ds, ps) in ((a, c, x), (b, d, y)):
            for l, r, s in zip_longest(pl, pr, ps, fillvalue=0):
                if (l * dr + r * dl) * ds != s * dl * dr:
                    raise ValueError(
                        f"sum before and after reduction differs at {word}"
                    )
                comparisons += 1
    return comparisons


def benchmark_addition(left, right, apply, labels, reference):
    """Same decoded inputs and equations in both routes, including the complex additions."""
    times = {"add_before": [], "two_graph_reductions_then_add": []}
    for trial in range(3):
        order = list(times)
        if trial % 2:
            order.reverse()
        for route in order:
            start = perf_counter()
            if route == "add_before":
                result, _ = apply([sum_numerators(left, right)])
            else:
                a, _ = apply([left])
                b, _ = apply([right])
                result = {
                    w: [
                        accumulate(p, q, 1, 0, 1)
                        for p, q in zip(
                            a.get(w, (ZERO, ZERO)), b.get(w, (ZERO, ZERO)), strict=True
                        )
                    ]
                    for w in labels
                }
            times[route].append(perf_counter() - start)
            if any(
                list(result.get(w, (ZERO, ZERO)))
                != list(reference.get(w, (ZERO, ZERO)))
                for w in labels
            ):
                raise ValueError("separate graph and native-first reductions disagree")
    return {
        "scope": "From decoded native numerators and common prebuilt ordinary equations through the summed rational weights. Includes complex additions. Scalar evaluation and output are timed separately.",
        "seconds": times,
        "median_seconds": {k: median(t) for k, t in times.items()},
    }


def reduce_pair(left, right, summed, chart, upper, t1_words, benchmark=False):
    start = perf_counter()
    equations, daughters, counts = chain(
        [left, right], chart, upper, (223, *SIX, *FIVE)
    )
    roots = path_denominator(equations)
    four = set.union(*(daughters[m] for m in FIVE))
    seeds = {w for w, _ in equations}
    if not t1_words.isdisjoint(seeds | four):
        raise ValueError("overlap of T1 terms and solved triangle sectors")
    retained = seeds | t1_words | four
    ready = perf_counter()

    def apply(sources):
        # Direct four-line weights are contracted separately.
        weights = start_weights(sources, seeds | t1_words, roots)
        divisions = eliminate(weights, equations, retained)
        return weights, divisions

    combined, joint_count = apply([summed])
    joint = perf_counter()
    separate, separate_count = apply([left, right])
    separate_done = perf_counter()
    checked = exact_additivity(separate, combined, four | t1_words)
    validated = perf_counter()
    active = {w for w in four | t1_words if any(c != ZERO for c in combined.get(w, ()))}
    rows = pack(combined, active, roots)
    factors = [[-r.numerator, r.denominator] for r, _ in roots]
    spans = {
        "common_equations_and_pivot_bound": ready - start,
        "precombined_initialization_and_substitution": joint - ready,
        "two_separate_columns_initialization_and_substitution": separate_done - joint,
        "exact_polynomial_addition_check": validated - separate_done,
        "pack_precombined_weights": perf_counter() - validated,
    }
    if benchmark:
        spans["addition_benchmark"] = benchmark_addition(
            left, right, apply, four | t1_words, combined
        )
    info = {
        "upper_equations": len(upper),
        "triangle_sectors": counts,
        "four_line_labels": len(four),
        "five_line_T1_labels": len(t1_words),
        "exact_integer_coefficient_comparisons": checked,
        "nonzero_divisions_precombined": joint_count,
        "nonzero_divisions_separate": separate_count,
    }
    return rows, factors, info, spans


def weighted_jets(rows, factors, table):
    """Contract the single complex source with available Laurent orders of each scalar."""
    sums = [mp.mpc(0) for _ in ORDERS]
    deeper = {}
    for row in rows:
        word = tuple(row[0])
        if word not in table:
            continue
        first, scalar = table[word]
        re, im = [laurent(p, d, -first) for p, d in weight_parts(row, factors)]
        weight_orders = re.keys() | im.keys()
        if min(weight_orders, default=0) < -(first + len(scalar) - 1):
            raise ValueError(f"insufficient scalar depth for {word}")
        for j, z in enumerate(scalar, first):
            for k in weight_orders:
                if j + k < ORDERS[0]:
                    coefficient = mp.mpc(number(re.get(k, 0)), number(im.get(k, 0)))
                    deeper[j + k] = deeper.get(j + k, 0) + coefficient * z
            for i, n in enumerate(ORDERS):
                sums[i] += z * mp.mpc(
                    number(re.get(n - j, 0)), number(im.get(n - j, 0))
                )
    if any(abs(v) > mp.mpf("1e-45") * max(1, *map(abs, sums)) for v in deeper.values()):
        raise ValueError("a daughter contribution has a pole deeper than fourth order")
    return list(map(text_pair, sums))


def higher_contributions(rows, factors, chart, t1):
    massless = fixture("massless-five-line-sector-31.json.gz")["points"]["500_GeV"]
    massive = fixture("five-line-dotted-null-pair-scalars.json.gz")["points"]["500_GeV"]
    if (
        massless["chart"] != chart
        or massive["chart"] != chart
        or t1["native_chart"] != chart
    ):
        raise ValueError("scalar tables use different events")
    ratios = {tuple(w): r for w, r in massless["scalar_ratios_to_unit"]}
    phases = [mp.expj(2 * mp.pi * (i + mp.mpf(".13")) / 28) for i in range(28)]
    sums = [mp.mpc(0)] * 5
    for sector in (23, 30):
        selected = [r for r in rows if mask(r[0]) == sector]
        coefficients = collect(selected, factors, ratios, component_count=2)
        canonical_jets(coefficients)
        terms = gamma_contraction(
            sector, Q(chart[1]), coefficients, mp.mpf(".00032"), phases
        )
        sums = [a + b for a, b in zip(sums, terms, strict=True)]
    dotted = {
        tuple(r["word"]): (-4, [mp.mpc(*z) for z in r["laurent"]])
        for r in massive["scalars"]
    }
    result = {
        "sector31": list(map(text_pair, sums)),
        "fourteen_massive_daughters": weighted_jets(rows, factors, dotted),
    }
    for source in ("s4", "s0"):
        kernels = {}
        for r in t1["two_boundary_scalar_integrals"]:
            jet = [mp.mpc(*z) for z in r[source]]
            if len(jet) != 1 + r["last_order"] - r["first_order"]:
                raise ValueError("incomplete T1 scalar series")
            kernels[tuple(r["word"])] = (r["first_order"], jet)
        result["twelve_five_line_T1_" + source] = weighted_jets(rows, factors, kernels)
    return result


def run(right_path, benchmark=False):
    mp.mp.dps = 85
    start = perf_counter()
    first, chart, upper, _ = load_sources((("d0937", "n_l^1"),))
    left = first[0]
    original_bytes = gzip.decompress(
        (ROOT / "benchmarks/two-loop-D0937-uncut-scalar-numerator.json.gz").read_bytes()
    )
    original = json.loads(original_bytes)
    data = right_path.read_bytes()
    right_bytes = gzip.decompress(data) if right_path.suffix == ".gz" else data
    right_doc = json.loads(right_bytes)
    check_basis(original, right_doc)
    right = native_weights(right_doc)
    check_source_degree([left, right])
    loaded = perf_counter()
    summed = sum_numerators(left, right)
    combined = perf_counter()
    zeros, kernels = low_sector_kernels(chart)
    ready = perf_counter()
    low = {
        g: direct_contributions(weights, zeros, kernels)
        for g, weights in (("sum", summed), ("D0937", left), ("D0939", right))
    }
    for n in (3, 4):
        for a, b, c in zip(
            *(low[g][n]["laurent"] for g in ("D0937", "D0939", "sum")), strict=True
        ):
            if abs(mp.mpc(*a) + mp.mpc(*b) - mp.mpc(*c)) > mp.mpf("1e-36") * max(
                1, abs(mp.mpc(*a)), abs(mp.mpc(*b))
            ):
                raise ValueError("direct graph and precombined scalar sums disagree")
    direct_done = perf_counter()
    t1 = fixture("shared-five-line-T1-physical.json")["points"]["500_GeV"]
    t1_words = {tuple(r["word"]) for r in t1["two_boundary_scalar_integrals"]}
    if len(t1_words) != 12:
        raise ValueError("incomplete T1 support")
    rows, factors, elimination, spans = reduce_pair(
        left, right, summed, chart, upper, t1_words, benchmark
    )
    start_physical = perf_counter()
    high = higher_contributions(rows, factors, chart, t1)
    partial = {}
    for boundary in ("s4", "s0"):
        terms = (
            high["sector31"],
            high["fourteen_massive_daughters"],
            high["twelve_five_line_T1_" + boundary],
        )
        values = []
        for i, power in enumerate(ORDERS):
            z = sum(mp.mpc(*term[i]) for term in terms)
            if power >= -2:
                z += sum(mp.mpc(*low["sum"][n]["laurent"][power + 2]) for n in (3, 4))
            values.append(text_pair(z))
        partial[boundary] = values
    assembled = perf_counter()
    original_series = {
        "sector31": fixture("massless-five-line-sector-31.json.gz")["points"][
            "500_GeV"
        ]["signed"]["n_l^1"]["analytic_Gamma"],
        "fourteen_massive_daughters": fixture(
            "five-line-dotted-null-pair-scalars.json.gz"
        )["points"]["500_GeV"]["signed"]["n_l^1"],
        **{
            "twelve_five_line_T1_" + b: t1["signed_graphs"]["n_l^1"][b]["recombined"]
            for b in ("s4", "s0")
        },
    }
    deviations = {
        k: [
            mp.nstr(abs(mp.mpc(*x) - 2 * mp.mpc(*a)), 12)
            for x, a in zip(high[k], reference, strict=True)
        ]
        for k, reference in original_series.items()
    }
    fits = orientation_fit_differences(left, right)
    info = {
        "native_numerators_and_common_upper_equations": loaded - start,
        "add_native_complex_weights": combined - loaded,
        "prepare_direct_three_and_four_line_scalars": ready - combined,
        "contract_direct_sums_and_graph_checks": direct_done - ready,
        **spans,
        "compose_selected_physical_subtotals_from_existing_scalar_data": assembled
        - start_physical,
        "compare_fits_and_individually_archived_subtotals": perf_counter() - assembled,
    }
    doc = {
        "schema": "ttH-D0937-D0939-common-H11-singlet-v1",
        "scope": "One light-flavour coefficient of the two opposite light boxes, one massive top, bare 500 GeV H11 colour singlet. Unit couplings, mt2=mu2=1 and measure d^Dk/(i pi^(D/2)) per loop.",
        "chart": chart,
        "uncompressed_numerator_sha256": {
            "D0937": hashlib.sha256(original_bytes).hexdigest(),
            "D0939": hashlib.sha256(right_bytes).hexdigest(),
        },
        "native_nonzero_word_counts": {
            "D0937": len(left),
            "D0939": len(right),
            "union": len(left.keys() | right.keys()),
            "precombined": len(summed),
        },
        "common_basis_numerator_fit_differences": fits,
        "absolute_difference_from_twice_archived_D0937": deviations,
        "direct_orders": [-2, -1, 0],
        "direct_three_and_four_lines": low,
        "selected_higher_orders": ORDERS,
        "selected_higher_subtotals": high,
        "direct_three_four_plus_selected_higher_laurent": partial,
        "exact_reduction": elimination,
    }
    return doc, info


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("D0939_numerator", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument(
        "--benchmark",
        action="store_true",
        help="time three paired early and late addition runs on the same scalar equations",
    )
    args = parser.parse_args()
    start = perf_counter()
    result, timings = run(args.D0939_numerator, args.benchmark)
    args.output.write_text(json.dumps(result, indent=2) + "\n")
    print(
        json.dumps(
            {**timings, "end_to_end_seconds_including_io": perf_counter() - start},
            indent=2,
        )
    )
