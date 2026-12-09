"""Re-select the one-heavy graph family and reproduce its fixed-event numerical projections."""

import argparse
import json
import math
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from census import inventory, read
from checks import (
    KEYS,
    closed_components,
    comparing_scales,
    complex_rows,
    independently_reduced,
    observables,
    previous_vertex,
    variations,
)
from points import check as physical_chart
from points import colour_residuals
from projection import (
    ORDERS,
    T1,
    T2,
    B,
    compare_rows,
    contract,
    depth_and_colour,
    encoded,
    group_sum,
    near,
    packet_check,
    require,
)
from refinement import bound_and_estimate, corrected, grid_transport_bounds
from release_checks import check_table, rejection_tests, verify_files
from review import physical_reference, review_event

FIX = HERE / "fixtures"
LIGHT = HERE.parent / "gg-factorized-top-current/fixtures"


def rejected(name, function):
    try:
        function()
    except (ValueError, KeyError):
        return
    raise ValueError(f"deliberate error escaped detection: {name}")


def negative_controls(rows, spin, members):
    ids = list(members)
    total = group_sum(rows, ids)
    rejected("duplicate ID", lambda: group_sum(rows, ids + ids[:1]))
    rejected("invented ID", lambda: group_sum(rows, ids[:-1] + ["unknown"]))
    largest = max(ids, key=lambda g: abs(rows[g][4]))
    rejected(
        "missing graph",
        lambda: near(
            group_sum(rows, [g for g in ids if g != largest])[4],
            total[4],
            "dropped graph",
        ),
    )
    changed = {**rows, largest: [-v for v in rows[largest]]}
    rejected(
        "Fermi sign", lambda: near(group_sum(changed, ids)[4], total[4], "loop sign")
    )
    sheet, _ = contract(spin, members, conjugate=True)
    swapped, _ = contract(spin, members, swap_vectors=True)
    wrong_sheet = abs(group_sum(sheet, ids)[4] - total[4])
    wrong_flow = abs(group_sum(swapped, ids)[4] - total[4])
    require(
        min(wrong_sheet, wrong_flow) > 1e-8,
        "signed boundary or oriented triangle corruption",
    )
    word = next(iter(spin["open_colour"]))
    a, b = [
        g
        for g in ids
        if members[g]["word"].endswith(" x " + word)
        and members[g]["word"].split(" x ")[0] != B
    ]
    exchange = {**rows, a: rows[b], b: rows[a]}
    near(group_sum(exchange, ids)[4], total[4], "fixed-sum permutation")
    rejected(
        "within-triplet ID exchange",
        lambda: near(exchange[a][4], rows[a][4], "wrong oriented row"),
    )
    bad = {**spin, "states": {k: v for k, v in spin["states"].items() if k != "----"}}
    rejected("missing helicity", lambda: packet_check(bad, members))
    return {
        "duplicate_missing_or_sign_ID": True,
        "sum_preserving_triangle_ID_exchange": True,
        "missing_helicity": True,
        "wrong_sheet_complex_finite_shift": wrong_sheet,
        "swapped_kinematic_orientations_complex_finite_shift": wrong_flow,
    }


def anchored_cases(
    key, event, spin, members, rows, helicities, data, closed, ext, tri, old
):
    source = "500" if key == "500mu1" else key
    scale = 2 * math.log(event["mu2_GeV2"] / data[source]["mu2_GeV2"])
    curves = variations(data, key, members)
    total = group_sum(rows, members)
    numeric = observables(total)
    report = {
        "born_GeV_minus2": math.fsum(x["born"] for x in spin["states"].values()),
        "mu2_GeV2": event["mu2_GeV2"],
        "complex_BstarM": encoded(total),
        "orders": list(ORDERS),
        **numeric,
        "grid_variations": curves,
        "helicities": {
            h: encoded(group_sum(v, members)) for h, v in helicities.items()
        },
        "closed_subtotals": {
            w: encoded(
                group_sum(
                    rows,
                    [g for g, z in members.items() if z["word"].split(" x ")[0] == w],
                )
            )
            for w in (B, T1, T2)
        },
        "open_triplets": {
            w: encoded(
                group_sum(
                    rows,
                    [g for g, z in members.items() if z["word"].endswith(" x " + w)],
                )
            )
            for w in spin["open_colour"]
        },
    }
    near(report["born_GeV_minus2"], event["born"], "spin and colour Born", atol=2e-18)
    require(
        max(abs(q) for q in total[:2]) < 1e-20 and abs(total[2]) < 1e-18,
        "summed high poles",
    )
    for arr in report["open_triplets"].values():
        near(complex(*arr[2]), 0, "triplet double-pole cancellation", atol=5e-20)
    comparison = independently_reduced(
        source, spin, helicities, members, closed, ext, scale_log=scale
    )
    a1, a0 = [complex(*z) for z in comparison["independent_2Re_2Im_by_order_minus1_0"]]
    anchor = [0j, 0j, 0j, a1 / 2, a0 / 2]
    report["independent_open_and_closed"] = comparison
    model = corrected(
        key, spin, members, rows, closed[source], ext[KEYS[source]], event["mu2_GeV2"]
    )
    report["analytic_closed_replacement"] = model
    basis_grid = curves if key == source else variations(data, source, members)
    bounds = grid_transport_bounds(basis_grid, scale)
    report["modelled_errors"] = bound_and_estimate(
        numeric, curves, bounds, model, anchor
    )
    if key in ("500", "1000"):
        report["other_one_loop_massive_vertex_differences"] = previous_vertex(
            key, closed
        )
        previous = complex_rows(old["independent_graphs"][key])
        require(
            set(previous) == set(rows),
            "archived independent closed assembly ID coverage",
        )
        worst = max(abs(previous[g][4] - r[4]) for g, r in rows.items())
        require(worst < 1e-13, "independent massive subloops, graphwise finite")
        report["previous_closed_replacement_max_complex_single_graph_finite"] = worst
    if key in tri:
        report["closed_triangle_component_max_relative"] = closed_components(
            key, spin, closed[key], tri[key]
        )
    if "massless" in event:
        massless = complex_rows(event["massless"])
        require(set(massless) == set(members), "closed mass substitution ID coverage")
        report["closed_mass_to_zero_raw_finite_shift"] = (
            2 * (group_sum(massless, members)[4] - total[4]).real
        )
        if key in ("500", "640", "700"):
            light = read(LIGHT / f"{KEYS[key]}-weights.json.gz")["graphs"]
            ratios = []
            for g, h in members.items():
                expected = [
                    complex(*z)
                    for z in light[h["light_partner"]]["graphwise"]["complex_raw"]
                ]
                ratios.append(
                    max(abs(x - y) for x, y in zip(massless[g], expected))
                    / max(map(abs, expected))
                )
            require(
                max(ratios) < 1e-12, "massless closed substitution vs published light"
            )
            report["massless_vs_prior_light_max_relative_by_graph"] = max(ratios)
    if "mass_1p01" in event:
        shift_mass = group_sum(complex_rows(event["mass_1p01"]), members)[4] - total[4]
        require(abs(shift_mass) > 1e-10, "closed mass variation")
        report["closed_mass_1p01_complex_finite_shift"] = encoded([shift_mass])[0]
    return report


def compare_fresh(key, fresh, event, members):
    require(
        fresh["event"] == event["event"]
        and fresh["mu2_GeV2"] == event["mu2_GeV2"]
        and fresh["closed_mass_GeV"] == event["event"]["mt_GeV"]
        and fresh["basis"] == "helicity"
        and fresh["quadrature"] == {"N_box": 44, "lambda": None},
        "fresh event, mass, scale or quadrature",
    )
    packet_check(fresh["spin_packet"], members)
    fre, h = contract(fresh["spin_packet"], members)
    compare_rows(fre, event, members, key + " fresh tensor projection")
    _, frozen_helicities = contract(read(FIX / f"spin-{key}.json.gz"), members)
    for lab, frozen in frozen_helicities.items():
        for g, row in h[lab].items():
            for new, old in zip(row, frozen[g], strict=True):
                near(new, old, f"fresh helicity {lab} graph {g}")
    require(set(fresh["cartesian"]) == set(members), "fresh 3 by 11 current")
    if fresh["graphwise"]:
        require(set(fresh["graphwise"]) == set(members), "fresh graphwise ID inventory")
    for g, m in members.items():
        require(
            fresh["cartesian"][g]["word"] == m["word"]
            and (not fresh["graphwise"] or fresh["graphwise"][g]["word"] == m["word"]),
            "fresh directed word",
        )
    for g, r in fre.items():
        for a, b in zip(r, fresh["cartesian"][g]["complex_raw"], strict=True):
            near(a, complex(*b), "fresh Cartesian")
        if fresh["graphwise"]:
            for a, b in zip(r, fresh["graphwise"][g]["complex_raw"], strict=True):
                near(a, complex(*b), "fresh graphwise")
    return {
        "complete_spin_states": len(h),
        "directed_graphs": len(fre),
        "fresh_family_powers": len(fresh["kernels"]["fresh"]),
        "bank_family_powers": len(fresh["kernels"]["reused_from_bank"]),
    }


def run():
    verify_files()
    inv = inventory()
    require(
        inv == read(FIX / "membership.json.gz"),
        "published graph/word inventory differs from the generated census",
    )
    members = inv["members"]
    data, tri, old, ext, closed = (
        read(FIX / n)
        for n in (
            "campaign.json.gz",
            "triangles.json.gz",
            "closed-checks.json.gz",
            "collier-spin.json.gz",
            "closed-analytic.json.gz",
        )
    )
    data["680"] = read(FIX / "holdout.json.gz")
    pv = read(FIX / "closed-pv.json.gz")
    neon = read(FIX / "independent-review.json.gz")["events"]
    ward = read(FIX / "external-ward.json.gz")
    top_reference = read(FIX / "top-reference.json.gz")
    pv_models = {
        key: {
            **v,
            "factors": {
                B: pv[key]["B"],
                T1: pv[key]["T"],
                T2: pv[key]["T"],
                "sum": pv[key]["sum"],
            },
        }
        for key, v in closed.items()
    }
    reports = {}
    for key, event in data.items():
        spin = read(FIX / f"spin-{key}.json.gz")
        packet_check(spin, members)
        rows, h = contract(spin, members)
        compare_rows(rows, event, members, key)
        reports[key] = anchored_cases(
            key, event, spin, members, rows, h, data, pv_models, ext, tri, old
        )
        reports[key]["five_invariants_GeV2"] = physical_chart(key, event["event"])
        reports[key]["directed_colour"] = colour_residuals(spin, members)
        reports[key]["physical_top_reference"] = physical_reference(
            event, spin, h, members, top_reference[key]
        )
        source = "500" if key == "500mu1" else key
        reports[key]["native_external_Ward"] = review_event(
            key,
            source,
            event,
            reports[key],
            ext[KEYS[source]],
            pv,
            closed[source],
            neon,
            ward[key],
        )
        if key == "500":
            reports[key]["depth_and_colour"] = depth_and_colour(spin, members, rows)
            reports[key]["deliberate_errors"] = negative_controls(rows, spin, members)
    table = read(HERE / "results.json")
    check_table(reports, table)
    rejection_tests(reports, table, rejected)
    return (
        {
            "inventory": {
                "full_labelled": inv["full_labelled"],
                "one_closed_top": 1019,
                "selected": len(members),
                "outside": sum(inv["outside"].values()),
                "scaleless_outside": len(
                    inv["outside_with_scaleless_massless_subloop"]
                ),
                "external_outside": len(
                    inv["outside_with_on_shell_external_insertion"]
                ),
                "amputated_scale_present_outside": inv[
                    "outside_amputated_scale_present"
                ],
            },
            "largest_per_graph_scale_transport_complex_difference": comparing_scales(
                data, members
            ),
            "events": reports,
        },
        data,
        members,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--json",
        type=Path,
        help="write per-event, helicity, graph group, error and control results",
    )
    parser.add_argument("--graph", help="look up one directed native ID in every event")
    parser.add_argument(
        "--regenerated", nargs=2, metavar=("KEY", "FILE"), action="append", default=[]
    )
    a = parser.parse_args()
    t, c = time.perf_counter(), time.process_time()
    result, data, members = run()
    for key, path in a.regenerated:
        require(key in data, "unknown event key")
        result.setdefault("fresh_reproduction", {})[key] = compare_fresh(
            key, read(Path(path)), data[key], members
        )
    if a.graph:
        require(a.graph in members, "ID outside this group")
        result["selected_graph"] = {
            "id": a.graph,
            **members[a.graph],
            "events": {key: event["graphs"][a.graph] for key, event in data.items()},
        }
        result["selected_graph"]["helicities"] = {}
        for key in data:
            _, hs = contract(read(FIX / f"spin-{key}.json.gz"), members)
            result["selected_graph"]["helicities"][key] = {
                h: encoded(r[a.graph]) for h, r in hs.items()
            }
        print(json.dumps(result["selected_graph"], indent=2))
    if a.json:
        a.json.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    for key, event in result["events"].items():
        print(
            f"{key:>6} 2Re finite {event['raw_2Re'][4]:+.11e}, modelled absolute error {event['modelled_errors']['raw_2Re']['modelled_absolute_error'][4]:.3e} GeV^-2"
        )
    print(
        f"PASS {time.perf_counter() - t:.3f} s wall, {time.process_time() - c:.3f} s process CPU."
    )
