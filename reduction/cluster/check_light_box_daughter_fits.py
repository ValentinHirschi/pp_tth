"""Propagate both independent light-box numerator fits through the selected 500 GeV amplitude."""

import argparse
import gzip
import hashlib
import json
from pathlib import Path
from time import perf_counter

import mpmath as mp
from evaluate_three_line_sunsets import text_pair
from light_box_born import born_projectors
from light_box_direct import fixture, low_sector_kernels
from pack_light_box_orientation_fits import DIFFERENCE_FILE, SUM_FILE
from project_light_box_helicities import (
    decode,
    integrated,
    project_native,
    project_reduced,
)
from project_light_box_pair import ORDERS, weighted_jets
from project_undotted_daughters import (
    archived_kernels,
    induced_weights,
    interference,
    select_words,
)
from reduce_shared_triangle_chain import eliminate, pack, start_weights
from shared_nonplanar_requests import mask
from shared_triangle_chain import FIVE, SIX, chain, load_sources, path_denominator
from sunset_integrals import number


def scalar_groups(chart, sector149):
    weights, digest = induced_weights()
    undotted, overlap, _ = select_words(weights, digest)
    old = archived_kernels("500_GeV", chart, undotted - overlap)
    groups = {
        "undotted_110": {w: (-2, [mp.mpc(*z) for z in jet]) for w, jet in old.items()}
    }
    sources = [("sector85", (85,)), ("induced-null-pair", (92, 156))]
    if sector149:
        sources.append(("sector149", (149,)))
    for name, sectors in sources:
        point = fixture(name + "-scalar-points.json.gz")["500_GeV"]
        if (
            point["chart"] != chart
            or point["source_weights_digest"] != digest
            or point["scalar_orders"] != list(range(-4, 2))
        ):
            raise ValueError("wrong event, source weights or Laurent depth")
        for sector in sectors:
            data = point if len(sectors) == 1 else point["sectors"][str(sector)]
            rows = {
                tuple(r["word"]): (-4, [mp.mpc(*z) for z in r["laurent"]])
                for r in data["words"]
                if max(r["word"]) > 1 and (len(sectors) == 1 or min(r["word"]) < 0)
            }
            if any(mask(w) != sector for w in rows):
                raise ValueError("wrong scalar sector")
            groups[f"sector_{sector}"] = rows
    counts = [110, 366, 323, 323] + ([366] if sector149 else [])
    if [len(g) for g in groups.values()] != counts or len(
        set.union(*(set(g) for g in groups.values()))
    ) != sum(counts):
        raise ValueError("unexpected or overlapping daughter sets")
    return groups


def add_series(*series):
    return [
        text_pair(mp.fsum(mp.mpc(*v) for v in parts))
        for parts in zip(*series, strict=True)
    ]


def check_series(actual, expected):
    gaps = [
        abs(mp.mpc(*a) - mp.mpc(*b)) / max(1, abs(mp.mpc(*b)))
        for a, b in zip(actual, expected, strict=True)
    ]
    if max(gaps) > mp.mpf("2e-35"):
        raise ValueError(
            f"series disagrees with reference, scaled difference {max(gaps)}"
        )


def run(difference_path, output, sector149=False):
    start = perf_counter()
    mp.mp.dps = 82
    raw = gzip.decompress(difference_path.read_bytes())
    difference = json.loads(raw)
    difference_sha = hashlib.sha256(raw).hexdigest()
    summed_raw = gzip.decompress(SUM_FILE.read_bytes())
    pair_sha = hashlib.sha256(summed_raw).hexdigest()
    packet = json.loads(summed_raw)
    null_pair = fixture("induced-null-pair-dotted-born.json")
    final = fixture("sector149-dotted-born.json") if sector149 else null_pair
    if (
        pair_sha != difference["pair_sum_logical_sha256"]
        or pair_sha != final["packed_pair_logical_sha256"]
        or any(
            difference[k] != packet[k]
            for k in (
                "chart",
                "point",
                "Cartesian_sha256",
                "native_graphs",
                "model_fingerprint",
            )
        )
    ):
        raise ValueError("inconsistent orientation inputs")
    spins = decode(packet)
    delta = decode(difference, orientation_difference=True)
    if any(s.keys() != d.keys() for s, d in zip(spins, delta, strict=True)):
        raise ValueError("pair sum and orientation difference have different support")
    _, chart, upper, _ = load_sources((("d0937", "n_l^1"),))
    if chart != packet["chart"] or chart != final["chart"]:
        raise ValueError("inconsistent event")
    groups = scalar_groups(chart, sector149)
    _, born, _ = born_projectors(packet["point"], fixture("light-box-born.json"))
    mt = packet["point"]["top_mass_GeV"]
    zeros, kernels = low_sector_kernels(chart)
    t1 = fixture("shared-five-line-T1-physical.json")["points"]["500_GeV"]
    equations, daughters, _ = chain([spins[0]], chart, upper, (223, *SIX, *FIVE))
    roots = path_denominator(equations)
    factors = [[-r.numerator, r.denominator] for r, _ in roots]
    seeds = {w for w, _ in equations}
    t1_words = {tuple(r["word"]) for r in t1["two_boundary_scalar_integrals"]}
    labels = set.union(*(daughters[m] for m in FIVE)) | t1_words
    if any(g.keys() - labels for g in groups.values()):
        raise ValueError("daughter absent from five-to-four reduction")
    native = spins[0].keys() & (
        seeds | t1_words | kernels[3].keys() | kernels[4].keys()
    )
    read = perf_counter()
    sources = [
        *delta,
        project_native(delta, born, native),
        project_native(spins, born, native),
        spins[11],
    ]
    columns = start_weights(sources, seeds | t1_words, roots)
    divisions = eliminate(columns, equations, seeds | labels)
    late = project_reduced({w: columns[w][:32] for w in labels}, born, labels)
    if any(late[w] != columns[w][32:34] for w in labels):
        raise ValueError(
            "Born projection of orientation differences disagrees before and after reduction"
        )
    packed = pack(columns, set.union(*(set(g) for g in groups.values())), roots)
    reduced = perf_counter()
    results = []
    for i, source in enumerate(sources):
        single = {w: cols[2 * i : 2 * i + 2] for w, cols in columns.items()}
        base = integrated(source, single, roots, labels, zeros, kernels, chart, t1)[
            "total"
        ]
        data = {"previous_" + b: s for b, s in base.items()}
        for name, table in groups.items():
            rows = [[w, powers, cols[i]] for w, powers, *cols in packed if w in table]
            data[name] = weighted_jets(rows, factors, table)
        data["null_pair_646"] = add_series(data["sector_92"], data["sector_156"])
        for b in ("s4", "s0"):
            data["cumulative_" + b] = add_series(base[b], *(data[k] for k in groups))
        results.append(data)
    contracted = perf_counter()

    base_fits = fixture("light-box-all-helicity-checks.json")[
        "fit_sensitivity_and_sector31_independent_boundary_checks"
    ]["data"]
    h11_delta, born_delta, born_sum, h11_sum = (results[i] for i in (11, 16, 17, 18))
    for src, key in (
        (h11_delta, "H11_difference"),
        (born_delta, "Born_difference"),
        (born_sum, "Born_sum"),
        (h11_sum, "H11_sum"),
    ):
        for b in ("s4", "s0"):
            check_series(src["previous_" + b], base_fits[key]["raw_complex_total"][b])
    earlier = fixture("undotted-massive-daughters.json")
    sector85 = fixture("sector85-dotted-born.json")
    h11_undotted = earlier["n_l^1_D0937_plus_D0939"]["all_helicity_singlets"][11][
        "induced_increment"
    ]
    # Independent numerator anchor: pair sum minus twice D0937 equals the measured difference.
    anchors = [
        (
            "undotted_110",
            h11_undotted,
            earlier["individual_H11_singlet_induced_increment"]["n_l^1_D0937"],
        ),
        (
            "sector_85",
            sector85["n_l^1_helicities"][11]["increment"],
            sector85["H11_singlet_increment"]["n_l^1_D0937"],
        ),
        (
            "null_pair_646",
            null_pair["n_l^1_helicities"][11]["increment"],
            null_pair["H11_singlet_increment"]["n_l^1_D0937"],
        ),
    ]
    if sector149:
        anchors.append(
            (
                "sector_149",
                final["n_l^1_helicities"][11]["increment"],
                final["H11_singlet_increment"]["n_l^1_D0937"],
            )
        )
    for key, pair, one in anchors:
        check_series(h11_sum[key], pair)
        for z, s, a in zip(h11_delta[key], pair, one, strict=True):
            if abs(mp.mpc(*z) - mp.mpc(*s) + 2 * mp.mpc(*a)) > mp.mpf("2e-35") * max(
                1, abs(mp.mpc(*s))
            ):
                raise ValueError(
                    "separate H11 graph and pair do not reproduce their measured spread"
                )
    for b in ("s4", "s0"):
        check_series(born_sum["cumulative_" + b], final["complex_Born_cumulative"][b])
        check_series(
            h11_sum["cumulative_" + b], final["n_l^1_helicities"][11]["cumulative"][b]
        )

    def spin_interference(h, key):
        u, v = born[h]
        factor = mp.mpc(number(u), number(v))
        return [text_pair(factor * mp.mpc(*z)) for z in results[h][key]]

    parts = {}
    for key, values in born_delta.items():
        direct = [spin_interference(h, key) for h in range(16)]
        check_series(add_series(*direct), values)
        h11_gap = mp.mpc(*h11_delta[key][-1])
        h11_pair = mp.mpc(*h11_sum[key][-1])
        parts[key] = {
            "Born_pair_sum": interference(born_sum[key], mt),
            "Born_orientation_difference": interference(values, mt),
            "orientation_difference_by_helicity": [interference(z, mt) for z in direct],
            "H11_singlet_difference": h11_delta[key],
            "H11_singlet_relative_finite_difference": mp.nstr(
                abs(h11_gap / h11_pair), 18
            ),
        }
    doc = {
        "schema": "pp-tth-light-box-physical-orientation-sensitivity-v1",
        "scope": "Bare unaveraged contribution per light flavour of the two opposite boxes at 500 GeV with one massive top. Unit couplings, three ordered colours, all sixteen helicities.",
        "orientation_difference": "D0939 minus D0937 equals the pair sum minus twice D0937 and twice D0939 minus the pair sum. A fit bias shared by both orientations cancels in this diagnostic.",
        "chart": chart,
        "orders": ORDERS,
        "difference_logical_sha256": difference_sha,
        "pair_sum_logical_sha256": pair_sha,
        "previous_scope": "Direct three- and four-line terms, sector 31, 14 massive daughter labels and 12 five-line T1 labels.",
        "new_induced_word_counts": {k: len(g) for k, g in groups.items()},
        "exact_complex_Born_weight_equalities": len(late),
        "nonzero_ordinary_divisions": divisions,
        "scalar_boundaries": ["s4", "s0"],
        "results": parts,
    }
    output.write_text(json.dumps(doc, indent=2) + "\n")
    print(
        json.dumps(
            {
                "read_inputs_prepare_kernels_and_equations_seconds": read - start,
                "project_reduce_and_check_weights_seconds": reduced - read,
                "contract_19_columns_seconds": contracted - reduced,
                "validate_against_signed_series_and_write_seconds": perf_counter()
                - contracted,
                "total_in_process_seconds": perf_counter() - start,
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--difference", type=Path, default=DIFFERENCE_FILE)
    parser.add_argument(
        "--sector149",
        action="store_true",
        help="include the last 366 massive daughters",
    )
    args = parser.parse_args()
    run(args.difference, args.output, args.sector149)
