"""Blind comparisons with independent PV/Dirac reductions, MadLoop beam rotations, and both Ward substitutions."""

import math
from pathlib import Path

from census import read
from projection import T1, T2, encoded, near, require, shift

HERE = Path(__file__).resolve().parent
LIGHT = HERE.parent / "gg-factorized-top-current/fixtures"


def review_event(key, source, event, report, ext, pv, direct, blind, ward):
    scalar = pv[source]
    for w, b in (("B", "B"), ("T", T1), ("T", T2), ("sum", "sum")):
        for k in (-1, 0, 1, 2):
            near(
                complex(*scalar[w][str(k)]),
                complex(*direct["factors"][b][str(k)]),
                "PV vs direct massive Dirac/contour",
                atol=3e-13,
            )
    mu = event["mu2_GeV2"]
    lg = math.log(mu / direct["mu2_GeV2"])
    oracle = [
        complex(*v)
        for v in report["independent_open_and_closed"][
            "independent_2Re_2Im_by_order_minus1_0"
        ]
    ]
    if key in blind:
        review = blind[key]
        for w, old in (("B", "P_h"), ("T", "T_h"), ("sum", "W_h")):
            conv = shift([complex(*scalar[w][str(k)]) for k in (-1, 0, 1, 2)], lg)
            for k, z in zip((-1, 0, 1, 2), conv):
                near(
                    z,
                    complex(*review["PV"][old][str(k)]),
                    "blind PV projection / scale",
                    atol=4e-15,
                )
        for measured, old in zip(oracle, review["external_2Re_2Im"], strict=True):
            near(
                measured,
                complex(*old),
                "blind COLLIER comparison from independent code",
                atol=3e-19,
            )
        if "madloop_2Re_2Im" in review:
            point = {"500": "archived", "640": "le4", "700": "q5zr"}[source]
            native_light = read(LIGHT / "rotated-madloop-current.json.gz")[point][
                "current33"
            ]
            L = [complex(*ext["analytic_light_W"][str(i)]) for i in (0, 1)]
            H = [complex(*scalar["sum"][str(i)]) for i in (0, 1)]
            ratio = [H[0] / L[0], (H[1] - H[0] / L[0] * L[1]) / L[0]]
            val = {}
            for axis, data in native_light.items():
                lo, fin = (complex(*data[str(k)]) for k in (-1, 0))
                projected = shift(
                    [ratio[0] * lo, ratio[0] * fin + ratio[1] * lo], 2 * lg
                )
                val[axis] = encoded([2 * z for z in projected])
                for o, z in zip(
                    review["madloop_2Re_2Im"][axis], projected, strict=True
                ):
                    near(
                        complex(*o),
                        2 * z,
                        "independent rotated MadLoop vs original light source",
                        atol=3e-19,
                    )
            report["rotated_MadLoop_external_2Re_2Im_by_order_minus1_0"] = val
    physical = []
    time_like = []
    global_ratios = {}
    require(
        set(ward)
        == {
            f"leg{leg}_{mode}"
            for leg in (1, 2)
            for mode in ("helicity", "helicity_ref_top", "time_like")
        },
        "Ward leg or comparison mode missing",
    )
    for label, rows in ward.items():
        require(set(rows) == set(report["open_triplets"]), "Ward triplet membership")
        vals = []
        for j in range(3):
            denom = max(v["bubble_norm"][j] for v in rows.values())
            numerator = max(v["triplet_norm"][j] for v in rows.values())
            require(denom > 0 and numerator >= 0, "Ward norm at order")
            vals.append(numerator / denom)
        global_ratios[label] = vals
        for v in rows.values():
            for i, (a, b, r) in enumerate(
                zip(v["triplet_norm"], v["bubble_norm"], v["ratio"], strict=True)
            ):
                if b:
                    near(r, a / b, "Ward norm ratio", atol=1e-15)
                else:
                    require(
                        r is None, "zero reference norm must not get a numerical ratio"
                    )
            (time_like if label.endswith("time_like") else physical).append(
                v["ratio"][2]
            )
    require(
        max(physical) < 2e-6 and min(time_like) > 0.05,
        "physical vs time-like companion on replaced gluon",
    )
    return {
        "worst_physical_finite_triplet_ratio": max(physical),
        "smallest_time_like_finite_triplet_ratio": min(time_like),
        "largest_residual_over_largest_bubble_by_case_and_order_minus2_to_0": global_ratios,
    }


def physical_reference(event, primary, primary_hel, members, alternative):
    from projection import ORDERS, contract, group_sum, packet_check

    require(
        alternative["basis"] == "helicity_ref_top"
        and alternative["mu2_GeV2"] == event["mu2_GeV2"]
        and set(alternative["states"]) == set(primary_hel)
        and set(alternative.get("current_overrides", {})) <= set(primary_hel),
        "top-reference event or helicities",
    )
    states = {}
    for h, source in primary["states"].items():
        alt = alternative["states"][h]
        near(alt["born"], source["born"], "Born helicity under reference change", atol=1e-17)
        states[h] = {
            **source,
            **alt,
            "current": alternative.get("current_overrides", {}).get(h, source["current"]),
        }
    packet = {**primary, "states": states, "closed": alternative["closed"]}
    packet_check(packet, members)
    rows, helicities = contract(packet, members)
    groups = [
        [g for g, member in members.items() if member["word"].endswith(" x " + word)]
        for word in primary["open_colour"]
    ]
    largest = [0.0] * len(ORDERS)
    for ids in [list(members), *groups]:
        for h, new in helicities.items():
            for i, (x, y) in enumerate(
                zip(group_sum(primary_hel[h], ids), group_sum(new, ids), strict=True)
            ):
                largest[i] = max(largest[i], abs(x - y))
    for value, limit in zip(largest, (1e-18, 1e-18, 1e-19, 2e-15, 8e-15, 8e-14), strict=True):
        require(value < limit, "physical top-reference triplet/helicity response")
    old = alternative.get("producer_graphwise")
    if old is not None:
        require(set(old) == set(members), "original top-reference graph coverage")
        for gid, series in rows.items():
            for x, y in zip(series, old[gid], strict=True):
                near(x, complex(*y), "original independent graphwise top-reference assembly")
    original = event["graphs"]
    largest_directed = max(abs(z[4] - complex(*original[g]["complex_raw"][4])) for g, z in rows.items())
    require(largest_directed > 1e-9, "individual reference-dependent graph control")
    return {
        "basis": "helicity_ref_top",
        "undoubled_complex_helicities": {
            h: encoded(group_sum(v, members)) for h, v in helicities.items()
        },
        "max_undoubled_triplet_or_sum_difference_per_helicity_by_order": largest,
        "largest_undoubled_directed_finite_reference_change": largest_directed,
        "warm_canonical_native_time_seconds": alternative["time_seconds"],
    }
