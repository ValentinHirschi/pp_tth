"""Replay native 220 at 500 GeV and the scalar-only paper1 controls from portable data."""

import argparse
import hashlib
import json
from pathlib import Path
from time import perf_counter

import h11
import mpmath as mp
from common import (
    CORNERS,
    HERE,
    ROOT,
    ROWS,
    digest,
    encoded,
    packed_scalar_bytes,
    read,
    require,
    table_at,
)
from identities import build_words, verify
from independent_ibp import review
from physics import contour, exact_kernels, kernels_for_graphs, load_table
from refit import refit
from scalars import lower_controls, old_tables, scalar_controls, scalar_values
from signed import calculate, headline, physical_context
from weights import (
    COLUMNS,
    cancellation,
    direct_and_controls,
    for_kernels,
    support,
    weights36,
)


def check_files():
    listing = read(HERE / "files.json")
    for name, sha in listing.items():
        require(
            hashlib.sha256((HERE / name).read_bytes()).hexdigest() == sha,
            f"packaged file digest mismatch: {name}",
        )
    sources = read(HERE / "source-digests.json")
    for name, sha in sources.items():
        require(
            hashlib.sha256((ROOT / name).read_bytes()).hexdigest() == sha,
            f"upstream source digest mismatch: {name}",
        )
    return {"files": len(listing), "upstream": len(sources)}


def rebuild_weights():
    frozen = read(HERE / "weights36.json.gz")
    fresh = weights36()
    require(digest(fresh) == digest(frozen), "regenerated 36-column weight packet")
    return frozen


def regenerate(archive, scalar, m, measured):
    w = measured("rebuild_36_weights", rebuild_weights)
    k, _ = load_table(scalar, m)
    main = for_kernels(w, k)
    a = measured(
        "rebuild_36_weighted_row_kernels", lambda: kernels_for_graphs(main, k, COLUMNS)
    )
    require(
        exact_kernels(a) == read(HERE / "kernels36.json.gz")["kernels"],
        "36-column Laurent kernels",
    )

    rows, factors, _, _ = measured("rebuild_three_H11_weights", h11.build)
    h = for_kernels({"rows": rows, "factors": factors}, k)
    graph_cols = ("D0496", "D0937", "D0939")
    a11 = measured(
        "rebuild_three_H11_kernels", lambda: kernels_for_graphs(h, k, graph_cols)
    )
    require(
        exact_kernels(a11) == read(HERE / "kernels-h11.json.gz")["kernels"],
        "separate H11 kernels",
    )

    d, c = measured(
        "rebuild_direct_and_auxiliary_kernels", lambda: direct_and_controls(w, k)
    )
    require(
        {"direct36": exact_kernels(d), "aux": exact_kernels(c)}
        == read(HERE / "kernels-controls.json.gz"),
        "direct or auxiliary kernels",
    )
    controls = read(HERE / "field-control.json.gz")
    _, ids, op, dwords, cut, de, t = measured(
        "build_momentum_identities_and_direction", lambda: build_words(m)
    )
    require(
        controls["cut"]["targets"] == list(map(list, cut))
        and controls["derivative"]["targets"] == list(map(list, de)),
        "field-control manifests",
    )
    require(
        len(ids) == 15120 and len(cut) == 9434 and len(de) == 249,
        "independent momentum equations",
    )
    ff = measured(
        "field_identities_and_canonical_direction",
        lambda: verify(
            m, scalar, controls["cut"], controls["derivative"], ids, op, dwords, t
        ),
    )
    require(
        len(ff["points"]) == 6
        and all(
            p["identities_checked"] == 15120 and p["A_nonzero_entries"] == 60
            for p in ff["points"]
        ),
        "incomplete finite-field checks",
    )
    ctx = physical_context(m)
    selected = (
        COLUMNS[11],
        COLUMNS[16],
        COLUMNS[28],
        COLUMNS[33],
        COLUMNS[34],
        COLUMNS[35],
    )

    def circle(weights, cols, chosen, expected):
        maximum = mp.mpf(0)
        for class_name, wanted in (("new", False), ("corners", True)):
            out = contour(
                weights,
                k,
                *ctx,
                "s4",
                lambda w, want=wanted: (w in CORNERS) == want,
                cols,
                chosen,
            )
            for col in chosen:
                reference = expected[class_name][col]["s4"]["S"]
                for v, z in zip(out[col], reference, strict=True):
                    maximum = max(maximum, abs(v - mp.mpc(*z)) / max(1, abs(v)))
        require(
            maximum < mp.mpf("1e-40"), "unexpanded physical-regulator contour mismatch"
        )
        return mp.nstr(maximum, 5)

    return {
        "field_points": ff["points"],
        "max_scaled_s4_contour": {
            "six_columns": measured(
                "complex_contour_six_columns",
                lambda: circle(main, COLUMNS, selected, archive["signed_columns"]),
            ),
            "three_H11_graphs": measured(
                "complex_contour_three_H11",
                lambda: circle(
                    h, graph_cols, graph_cols, archive["three_graph_H11_chain_labels"]
                ),
            ),
        },
    }


def independent_summary():
    report = review()
    laporta = report["pure_python_full_sector_laporta"]["direct_table_comparisons"]
    intra = report["full_13_master_intra_table_ibp"]
    exact = report["exact_Q_and_full_rank5_maxcut"]
    require(
        len(laporta) == 6
        and all(
            c["table_words_independently_verified_all_13_masters"] == 76
            for c in laporta
        )
        and intra["failed"] == 0
        and intra["total_distinct_table_words_verified_all_13_masters"] == 230
        and exact["full_rank5_maxcut_identities_checked"] == 15120
        and exact["table_vs_cut_dump_all_13_rows_matched"] == 520,
        "independent full-sector reduction",
    )
    return {
        "field_points": len(laporta),
        "words_reduced_to_13_masters": 76,
        "intra_table_identities_all_13_rows": intra["checked_full_13_master_identities"],
        "words_checked_all_13_rows_through_rank4": 230,
        "rank5_maximal_cut_identities": 15120,
    }


def run(mode):
    mp.mp.dps = 100
    timing = {}
    began = perf_counter()

    def measured(name, cmd):
        started = perf_counter()
        result = cmd()
        timing[name] = perf_counter() - started
        return result

    info = {
        "mode": mode,
        "digests": measured("physical_input_file_hashes", check_files),
    }
    scalar = measured("load_scalar_500", lambda: table_at("500"))
    m = read(HERE / "manifest-500.json.gz")
    if mode in ("refit", "full"):
        recovered = measured("CRT_from_64_prime_images", refit)
        require(recovered == scalar, "64-prime rational reconstruction")
        require(
            measured(
                "bytewise_pack_scalar_table", lambda: packed_scalar_bytes(recovered)
            )
            == (HERE / "table-500.json.gz").read_bytes(),
            "repacked scalar table differs bytewise",
        )
        info["field_fit"] = {
            "nonzero_functions": 6667,
            "cells": len(m["targets"]) * len(ROWS),
            "logical_targets_sha256": digest(recovered["targets"]),
        }
        if mode == "refit":
            timing["end_to_end"] = perf_counter() - began
            return {**info, "seconds": timing}
    w = read(HERE / "weights36.json.gz")
    require(
        [q["word"] for q in scalar["targets"]] == m["targets"],
        "rank class target order",
    )
    info["support"] = support(w, set(map(tuple, m["targets"])))
    info["earlier_exact_tables"] = old_tables(scalar)
    ks, _ = load_table(scalar, m)
    pole = measured("word_level_weight_five", lambda: cancellation(w, ks))
    require(
        pole == read(HERE / "cancellation.json"),
        "row-47 weight-five residue certificate",
    )
    refs = read(HERE / "scalar-controls.json.gz")
    info["scalar_controls"] = {
        point: measured(
            "scalar_controls_" + point,
            lambda p=point, t=table: scalar_controls(p, t, refs[p]),
        )
        for point, table in (
            ("500_GeV", scalar),
            ("fixed_mass_paper1", table_at("paper1")),
        )
    }
    info["direct_lower_masters"] = measured(
        "direct_lower_transport_controls", lower_controls
    )
    physical = measured("both_boundary_signed_contraction", calculate)
    require(
        physical == read(HERE / "results.json.gz")
        and headline(physical) == read(HERE / "born.json"),
        "signed results or masses differ",
    )
    info["born_finite_518"] = {
        nl: rec["total"]["s4"]["binary64_mass"]["raw"][-1]
        for nl, rec in physical["born"]["new"].items()
    }
    if mode == "full":
        checksum = read(HERE / "scalar-digests.json")
        info["all_word_laurent"] = {}
        for point, t in (
            ("500_GeV", scalar),
            ("fixed_mass_paper1", table_at("paper1")),
        ):
            documents = measured(
                "all_scalar_words_" + point,
                lambda pt=point, frozen=t: scalar_values(pt, frozen),
            )
            got = {key: digest(doc) for key, doc in documents.items()}
            require(
                all(checksum[point][key] == sha for key, sha in got.items())
                and got["s4"] == checksum[point]["historical_primary_logical_sha256"],
                "full standalone scalar Laurent values differ at " + point,
            )
            info["all_word_laurent"][point] = {
                **got,
                "coefficients_per_boundary": 5 * len(t["targets"]),
            }
        info["regeneration"] = regenerate(physical, scalar, m, measured)
        info["independent_full_sector"] = measured(
            "independent_13_master_ibp", independent_summary
        )
    timing["end_to_end"] = perf_counter() - began
    return {**info, "seconds": timing}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "mode", choices=["quick", "refit", "full"], default="quick", nargs="?"
    )
    parser.add_argument(
        "--receipt",
        type=Path,
        help="also write a machine-readable timing and scope receipt",
    )
    a = parser.parse_args()
    report = run(a.mode)
    if a.receipt:
        a.receipt.write_bytes(encoded(report))
    print(json.dumps(report, indent=2))
