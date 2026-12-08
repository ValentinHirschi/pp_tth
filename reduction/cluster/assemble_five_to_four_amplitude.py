"""Isolate all induced four-line daughters of the three five-line triangle sectors at 500 GeV."""

import argparse
import hashlib
import json
from collections import Counter
from pathlib import Path

import mpmath as mp
from evaluate_three_line_sunsets import text_pair
from light_box_born import born_projectors
from light_box_direct import fixture
from project_light_box_pair import ORDERS
from project_undotted_daughters import induced_weights, interference
from shared_nonplanar_requests import mask
from sunset_integrals import number


def series_sum(*parts):
    return [
        mp.fsum(mp.mpc(*v) for v in entries) for entries in zip(*parts, strict=True)
    ]


def outside_chain(base, boundary):
    high = base["selected_higher"]["twelve_five_line_T1_" + boundary]
    low = [
        [["0", "0"]] * 2 + base["direct_three_four"][str(n)]["laurent"] for n in (3, 4)
    ]
    return series_sum(high, *low)


def difference_check(x, y):
    return max(abs(a - b) / max(1, abs(a), abs(b)) for a, b in zip(x, y, strict=True))


def assemble(last):
    mp.mp.dps = 82
    weights, digest = induced_weights()
    counts = Counter(mask(r[0]) for r in weights["four_line_induced"])
    if counts != {23: 394, 30: 357, 29: 111, 85: 394, 92: 357, 149: 394, 156: 357}:
        raise ValueError("unexpected five-to-four support")
    base = fixture("light-box-all-helicity-projection.json")
    undotted = fixture("undotted-massive-daughters.json")
    shared = undotted["n_l^1_D0937_plus_D0939"]
    added = [
        fixture("sector85-dotted-born.json"),
        fixture("induced-null-pair-dotted-born.json"),
        last,
    ]
    if (
        last["remaining_dotted"] != 0
        or [r["word_count"] for r in added] != [366, 646, 366]
        or any(
            r["five_to_four_weights_logical_sha256"] != digest
            or r["chart"] != weights["chart"]
            for r in added
        )
        or undotted["two_flavour_H11_weight_table_logical_sha256"] != digest
        or any(
            r["packed_pair_logical_sha256"] != base["input_logical_sha256"]
            for r in added
        )
    ):
        raise ValueError("inconsistent sector, kinematic point or input packet")
    born_tree = fixture("light-box-born.json")
    _, born, _ = born_projectors(born_tree["point"], born_tree)
    mt = born_tree["point"]["top_mass_GeV"]
    spins, gaps = [], []
    for h, src in enumerate(base["all_helicity_singlets"]):
        high = src["selected_higher"]
        correction = [r["n_l^1_helicities"][h]["increment"] for r in added]
        spin = series_sum(
            high["sector31"],
            high["fourteen_massive_daughters"],
            shared["all_helicity_singlets"][h]["induced_increment"],
            *correction,
        )
        for b in ("s4", "s0"):
            total = [mp.mpc(*z) for z in last["n_l^1_helicities"][h]["cumulative"][b]]
            complement = outside_chain(src, b)
            gaps.append(
                difference_check(
                    total, [a + c for a, c in zip(spin, complement, strict=True)]
                )
            )
        spins.append(spin)
    born_sum = [
        mp.fsum(
            mp.mpc(number(a), number(b)) * z
            for (a, b), z in zip(born, col, strict=True)
        )
        for col in zip(*spins, strict=True)
    ]
    for b in ("s4", "s0"):
        complement = outside_chain(base["born_projected_before_IBP"], b)
        total = [mp.mpc(*z) for z in last["complex_Born_cumulative"][b]]
        gaps.append(
            difference_check(
                total, [a + c for a, c in zip(born_sum, complement, strict=True)]
            )
        )
    if max(gaps) > mp.mpf("2e-35"):
        raise ValueError("induced four-line chain and its complement fail to close")
    earlier_massless = fixture("massless-five-line-sector-31.json.gz")["points"][
        "500_GeV"
    ]
    earlier_massive = fixture("five-line-dotted-null-pair-scalars.json.gz")
    if (
        earlier_massive["five_to_four_weights_logical_sha256"] != digest
        or earlier_massless["chart"] != weights["chart"]
    ):
        raise ValueError("different scalar input for individual H11 projections")
    singles = {}
    for flavour, name in (("n_l^0", "n_l^0_D0496"), ("n_l^1", "n_l^1_D0937")):
        raw = series_sum(
            earlier_massless["signed"][flavour]["analytic_Gamma"],
            earlier_massive["points"]["500_GeV"]["signed"][flavour],
            undotted["individual_H11_singlet_induced_increment"][name],
            *(r["H11_singlet_increment"][name] for r in added),
        )
        singles[name] = list(map(text_pair, raw))
    return {
        "schema": "pp-tth-induced-five-to-four-complete-amplitude-v1",
        "scope": "All four-line daughters induced by the five-line triangle substitutions in masks 31, 93 and 157, including their previously transferred higher-sector input. Direct four-line weights and other higher-sector reductions contribute separately.",
        "chart": weights["chart"],
        "orders": ORDERS,
        "five_to_four_weights_logical_sha256": digest,
        "induced_rows_by_mask": dict(sorted(counts.items())),
        "certified_scaleless_mask": 29,
        "colour_multipliers_of_singlet": [-6, -6, 1],
        "n_l^1_D0937_plus_D0939": {
            "singlet_by_helicity": [list(map(text_pair, z)) for z in spins],
            "Born": interference(list(map(text_pair, born_sum)), mt),
        },
        "separate_H11_singlets": singles,
        "largest_scaled_reassembled_cumulative_difference": mp.nstr(max(gaps), 14),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sector149_signed", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    raw = args.sector149_signed.read_bytes()
    result = assemble(json.loads(raw))
    result["sector149_signed_sha256"] = hashlib.sha256(raw).hexdigest()
    args.output.write_text(json.dumps(result, indent=2) + "\n")
