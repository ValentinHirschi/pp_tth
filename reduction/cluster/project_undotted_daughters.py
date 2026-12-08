"""Contract the regular induced weights of the four massive sectors with their undotted scalar kernels."""

import argparse
import gzip
import hashlib
import json
from collections import Counter
from fractions import Fraction as Q
from math import prod
from pathlib import Path
from time import perf_counter

import mpmath as mp
from dotted_null_pair_scalars import weight_parts
from evaluate_three_line_sunsets import text_pair
from light_box_born import born_projectors
from light_box_direct import fixture
from project_light_box_helicities import (
    decode,
    physical,
    project_native,
    project_reduced,
)
from project_light_box_pair import ORDERS, weighted_jets
from reduce_shared_triangle_chain import convolve, eliminate, pack, start_weights
from shared_nonplanar_requests import mask
from shared_triangle_chain import FIVE, ROOT, SIX, chain, load_sources, path_denominator
from sunset_integrals import number

MASKS = (85, 92, 149, 156)


def select_words(weights, digest):
    previous = fixture("five-line-dotted-null-pair-scalars.json.gz")
    if previous["five_to_four_weights_logical_sha256"] != digest:
        raise ValueError("the old scalar contribution uses different induced weights")
    prior = {tuple(r["word"]) for r in previous["points"]["500_GeV"]["scalars"]}
    massive = {tuple(r[0]) for r in weights["four_line_induced"] if mask(r[0]) in MASKS}
    undotted = {w for w in massive if max(w) == 1}
    overlap = undotted & prior
    if (
        len(massive) != 1502
        or len(prior) != 14
        or not prior <= massive
        or Counter(mask(w) for w in undotted) != dict.fromkeys(MASKS, 28)
        or {mask(w) for w in overlap} != {92, 156}
        or len(overlap) != 2
        or any(min(w) < 0 for w in overlap)
    ):
        raise ValueError("unexpected massive-daughter partition")
    return undotted, overlap, len(massive - (prior | undotted))


def induced_weights():
    raw = gzip.decompress(
        (
            ROOT
            / "reduction/fixtures/two-loop-gg-five-to-four-triangle-weights.json.gz"
        ).read_bytes()
    )
    return json.loads(raw), hashlib.sha256(raw).hexdigest()


def archived_kernels(name, chart, selected):
    rows = []
    for kind, masks in (
        ("fractional-triangle-four-line-physical.json.gz", (85, 149)),
        ("null-pair-complete-physical.json", (92, 156)),
    ):
        if masks == (92, 156) and name == "rational_mass_500_GeV":
            ref = fixture("null-pair-rational-mass-500.json.gz")
            coords = [ref["physical_rational_mass_ratio"], *ref["five_invariants"]]
            tensors = ref["fixed_mass_tensors"]
        else:
            ref = fixture(kind)
            point = ref["points"][name]
            coords, tensors = point["chart"], point["tensors"]
        if tuple(map(Q, coords)) != tuple(map(Q, chart)) or ref["laurent_orders"] != [
            -2,
            -1,
            0,
        ]:
            raise ValueError("wrong mass, point or depth in the scalar table")
        rows.extend(
            (tuple(r["word"]), r["laurent"])
            for r in tensors
            if mask(r["word"]) in masks and tuple(r["word"]) in selected
        )
    result = dict(rows)
    if len(result) != len(rows) or result.keys() != selected:
        raise ValueError("scalar tables did not cover the undotted labels exactly once")
    return result


def decimal_contraction(rows, factors, table, count):
    """Sum the archived decimal scalar entries as rationals; differentiate the weight denominator at zero."""
    sums = {m: [[[Q(0), Q(0)] for _ in range(3)] for _ in range(count)] for m in MASKS}
    for word, powers, *columns in rows:
        if len(columns) != count:
            raise ValueError("wrong number of projected weights")
        data = [(a, b, n) for (a, b), n in zip(factors, powers, strict=True) if n]
        if any(a == 0 for a, _, _ in data):
            raise ValueError(
                f"a pole in the induced weight requires deeper scalar input for {word}"
            )
        if word not in table:
            continue
        den = prod(a**n for a, _, n in data)
        first = sum((n * Q(b, a) for a, b, n in data), Q(0))
        second = (first**2 + sum(n * Q(b, a) ** 2 for a, b, n in data)) / Q(2)
        scalar = [tuple(map(Q, x)) for x in table[word]]
        for dest, components in zip(sums[mask(word)], columns, strict=True):
            jets = []
            for scale, p in components:
                p0, p1, p2 = (list(p) + [0, 0, 0])[:3]
                jets.append(
                    [
                        Q(p0, scale * den),
                        (p1 - first * p0) / (scale * den),
                        (p2 - first * p1 + second * p0) / (scale * den),
                    ]
                )
            for i, (a, b) in enumerate(zip(*jets, strict=True)):
                for j, (c, d) in enumerate(scalar[: 3 - i], i):
                    dest[j][0] += a * c - b * d
                    dest[j][1] += a * d + b * c
    return {
        m: [[mp.mpc(number(a), number(b)) for a, b in orders] for orders in cols]
        for m, cols in sums.items()
    }


def interference(series, mt):
    re = physical(series, mt)
    finite = mp.fsum(
        x * (2 * mp.euler) ** (-n) / mp.factorial(-n)
        for x, n in zip(re, ORDERS, strict=True)
    )
    return {
        "twice_real_raw_measure_GeV_minus2": [mp.nstr(x, 35) for x in re],
        "finite_with_exp_2gammaE_epsilon_GeV_minus2": mp.nstr(finite, 35),
    }


def run(output, refined_scalars=None):
    start = perf_counter()
    mp.mp.dps = 82
    weights, weights_sha = induced_weights()
    undotted, overlap, remaining = select_words(weights, weights_sha)
    added = undotted - overlap
    base = fixture("light-box-all-helicity-projection.json")
    packed = gzip.decompress(
        (
            ROOT / "benchmarks/two-loop-D0937-D0939-all-helicity-numerator.json.gz"
        ).read_bytes()
    )
    digest = hashlib.sha256(packed).hexdigest()
    packet = json.loads(packed)
    spins = decode(packet)
    individual, chart, upper, meta = load_sources()
    if (
        digest != base["input_logical_sha256"]
        or chart != packet["chart"]
        or chart != weights["chart"]
        or chart != base["chart"]
        or meta != weights["sources"]
        or weights["flavours"] != ["n_l^0", "n_l^1"]
    ):
        raise ValueError(
            "inconsistent native, reduced or previously integrated sources"
        )
    _, born, _ = born_projectors(packet["point"], fixture("light-box-born.json"))
    if [[str(x), str(y)] for x, y in born] != base["born_interference"][
        "B_dagger_G_times_colour_exact_rationals"
    ]:
        raise ValueError("the reference uses a different Born projector")
    mt = packet["point"]["top_mass_GeV"]
    scalar = archived_kernels("500_GeV", chart, undotted)
    ready = perf_counter()
    equations, daughters, _ = chain(
        [*spins, *individual], chart, upper, (223, *SIX, *FIVE)
    )
    seeds = {w for w, _ in equations}
    output_labels = set.union(*(daughters[m] for m in FIVE))
    if {
        w for w in output_labels if mask(w) in MASKS and max(w) == 1
    } != undotted or seeds & undotted:
        raise ValueError("the common equations have different massive daughter labels")
    roots = path_denominator(equations)
    factors = [[-r.numerator, r.denominator] for r, _ in roots]
    built = perf_counter()
    combined = project_native(spins, born, seeds & spins[0].keys())
    # Initialize only the five- through eight-line sources. Direct four-line weights were integrated earlier.
    columns = start_weights([*spins, combined, *individual], seeds, roots)
    divisions = eliminate(columns, equations, seeds | undotted)
    rows = pack(columns, undotted, roots)
    reduced = perf_counter()
    late = project_reduced({w: columns[w][:32] for w in undotted}, born, undotted)
    previous_rows = {tuple(r[0]): r for r in weights["four_line_induced"]}
    comparisons = 0
    for row in rows:
        w = row[0]
        if late[w] != columns[w][32:34]:
            raise ValueError(f"early and late Born projections disagree for {w}")
        archived = weight_parts(
            previous_rows[w], weights["epsilon_factors_constant_then_linear"]
        )
        current = weight_parts([w, row[1], *row[-2:]], factors)
        for (a, b), (c, d) in zip(archived, current, strict=True):
            if convolve(a, d) != convolve(c, b):
                raise ValueError(f"separate H11 graph weight disagrees for {w}")
            comparisons += 1
    checked = perf_counter()
    fresh = {w: v for w, v in scalar.items() if w in added}
    per_sector = decimal_contraction(rows, factors, fresh, 19)
    table = {w: (-2, [mp.mpc(*z) for z in vals]) for w, vals in fresh.items()}
    increments, gaps = [], []
    for i in range(19):
        sub = [[w, p, cols[i]] for w, p, *cols in rows]
        jet = weighted_jets(sub, factors, table)
        exact = [
            mp.mpc(0),
            mp.mpc(0),
            *(mp.fsum(per_sector[m][i][k] for m in MASKS) for k in range(3)),
        ]
        gaps.extend(
            abs(a - mp.mpc(*b)) / max(1, abs(a))
            for a, b in zip(exact, jet, strict=True)
        )
        increments.append(exact)
    if max(gaps) > mp.mpf("1e-36"):
        raise ValueError(
            "complex Laurent product and independent rational derivatives disagree"
        )

    def cumulative(index, previous):
        return {
            b: [
                text_pair(mp.mpc(*old) + inc)
                for old, inc in zip(vals, increments[index], strict=True)
            ]
            for b, vals in previous["total"].items()
        }

    spin_rows = [
        {
            "index": h,
            "helicities": old["helicities"],
            "induced_increment": list(map(text_pair, increments[h])),
            "selected_cumulative": cumulative(h, old),
        }
        for h, old in enumerate(base["all_helicity_singlets"])
    ]
    born_sum = cumulative(16, base["born_projected_before_IBP"])
    closure = []
    for b in born_sum:
        for k, combined_value in enumerate(born_sum[b]):
            terms = [
                mp.mpc(number(x), number(y)) * mp.mpc(*h["selected_cumulative"][b][k])
                for (x, y), h in zip(born, spin_rows, strict=True)
            ]
            closure.append(
                abs(mp.mpc(*combined_value) - mp.fsum(terms))
                / max(1, sum(map(abs, terms)))
            )
    if max(closure) > mp.mpf("1e-35"):
        raise ValueError(
            "explicit helicity contraction disagrees with the cumulative Born interference"
        )
    result = {
        "schema": "ttH-undotted-massive-daughters-selected-v1",
        "scope": "Induced weights only from the selected 223, six-line and five-line triangle substitutions. The 110 new labels exclude the two previously included massive scalar corners. Bare at the archived 500 GeV point, one massive top and unit couplings.",
        "chart": chart,
        "orders": ORDERS,
        "packed_pair_logical_sha256": digest,
        "two_flavour_H11_weight_table_logical_sha256": weights_sha,
        "previous_all_helicity_result_sha256": hashlib.sha256(
            (
                ROOT
                / "reduction/fixtures/two-loop-gg-light-box-all-helicity-projection.json"
            ).read_bytes()
        ).hexdigest(),
        "112_scalar_inputs_sha256": hashlib.sha256(
            json.dumps(sorted(scalar.items()), separators=(",", ":")).encode()
        ).hexdigest(),
        "new_labels_by_mask": {
            m: sorted(w for w in added if mask(w) == m) for m in MASKS
        },
        "previous_unit_words_excluded": sorted(overlap),
        "remaining_massive_daughter_labels": remaining,
        "n_l^1_D0937_plus_D0939": {
            "all_helicity_singlets": spin_rows,
            "colour_multipliers": packet["colour_multipliers"],
            "Born_induced_increment": interference(
                list(map(text_pair, increments[16])), mt
            ),
            "Born_induced_increment_by_mask": {
                m: interference(
                    [["0", "0"]] * 2 + list(map(text_pair, per_sector[m][16])), mt
                )
                for m in MASKS
            },
            "Born_cumulative": {b: interference(v, mt) for b, v in born_sum.items()},
            "complex_Born_cumulative_before_phase": born_sum,
        },
        "individual_H11_singlet_induced_increment": {
            "n_l^0_D0496": list(map(text_pair, increments[17])),
            "n_l^1_D0937": list(map(text_pair, increments[18])),
        },
        "checks": {
            "weight_functions_against_archived_individual_graphs": comparisons,
            "exact_complex_Born_weight_equalities": len(undotted),
            "regular_regulator_weight_functions_real_or_imag": len(undotted) * 19 * 2,
            "identically_zero_regulator_weight_functions": sum(
                not any(poly)
                for _, _, *columns_by_word in rows
                for pair in columns_by_word
                for _, poly in pair
            ),
            "max_scaled_decimal_contraction_difference": mp.nstr(max(gaps), 12),
            "max_scaled_cumulative_helicity_closure": mp.nstr(max(closure), 12),
        },
    }
    output.write_text(json.dumps(result, indent=2) + "\n")
    times = {
        "read_decode_and_prepare_scalar_inputs": ready - start,
        "shared_equation_construction": built - ready,
        "project_19_complex_columns_eliminate_and_pack": reduced - built,
        "exact_weight_checks": checked - reduced,
        "integrate_validate_and_write": perf_counter() - checked,
        "nonzero_polynomial_divisions_all_columns": divisions,
        "total_in_process_seconds": perf_counter() - start,
    }
    if refined_scalars is not None:
        if refined_scalars.keys() != undotted:
            raise ValueError("refined scalar table has different support")
        t = perf_counter()
        delta = {
            w: [
                text_pair(a - mp.mpc(*b))
                for a, b in zip(refined_scalars[w], vals, strict=True)
            ]
            for w, vals in fresh.items()
        }
        pieces = decimal_contraction(rows, factors, delta, 19)
        shifts = [
            [0, 0, *(mp.fsum(pieces[m][i][j] for m in MASKS) for j in range(3))]
            for i in range(19)
        ]
        times["scalar_refinement_effect"] = {
            "Born_interference_shift": interference(
                list(map(text_pair, shifts[16])), mt
            ),
            "largest_absolute_singlet_finite_shift_over_16_helicities": mp.nstr(
                max(abs(v[-1]) for v in shifts[:16]), 14
            ),
            "H11_D0496_finite_shift": text_pair(shifts[17][-1]),
            "H11_D0937_finite_shift": text_pair(shifts[18][-1]),
        }
        times["propagate_scalar_refinement_seconds"] = perf_counter() - t
    return times


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    print(json.dumps(run(args.output), indent=2))
