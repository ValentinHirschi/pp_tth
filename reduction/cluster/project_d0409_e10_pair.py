"""Project the e10-cancelled e9,e11 light-bubble class of D0409 and D0410 onto the Born.

Both orientations were reduced independently from their own native numerators. The physical
pair uses each graph's own ordered-colour-0 Laurent series with its own colour multipliers
(D0410 coefficients relative to its own first component are 8*(1/8,-1/8,3/16)). The
precursor convention, D0409 scalar weights for both orientations, is reported as a check.

Usage: python -B project_d0409_e10_pair.py physical-D0409.json physical-D0410.json census.json
       [low-word-physical-D0409.json]
"""

import json
import sys
from fractions import Fraction
from math import factorial, fsum
from pathlib import Path

from project_d0409_reversed_pair import ROOT, born_check, number, project_orientation_series, read, verify_two_sources

KEY = "full_180_source_S95_oriented_component"
CLASS = "open_e10_cancelled_light_bubble_e9_e11"


def series(path):
    d = read(Path(path))
    out = {}
    for row in d["laurent"]:
        v = row[KEY]
        out[row["epsilon"]] = {
            "value": complex(*map(float, v["decimal"])),
            "alternate": complex(*map(float, v["alternate_decimal"])),
            "difference": complex(*v["signed_source_difference"]),
            "bound": v["two_source_master_error_bound"],
            "missing": row["missing_master_orders"],
        }
    return d, out


def main(p409, p410, census_path, low=None):
    d409, s409 = series(p409)
    d410, s410 = series(p410)
    census = read(Path(census_path))
    bench = ROOT / "benchmarks"
    pair = read(bench / "two-loop-D0409-D0410-charge-conjugation.json")
    sources = [read(ROOT / item["file"]) for item in pair["native_source_files"]]
    a, b = sources
    if [s["native_name"] for s in sources] != ["D0409", "D0410"]:
        raise ValueError("expected the two light-triangle orientations")
    coverage = verify_two_sources(a, b, d409["event"]["coordinates"])
    archive = pair["native_cartesian_reversal_check"]
    factors = {
        "D0409": [1, Fraction(1, 8), 0],
        "D0410": [Fraction(1, 8), Fraction(-1, 8), Fraction(3, 16)],
    }
    factors["pair"] = [x + y for x, y in zip(factors["D0409"], factors["D0410"])]
    if [factors["D0409"], factors["D0410"]] != archive[
        "ordered_colour_multipliers_on_D0409_first_component"
    ]:
        raise ValueError("different native colour weights")
    spin = a["helicity_index"]
    mixed = next(
        e
        for e in read(bench / "two-loop-complete-mixed-gg-helicities.json.gz")
        if e["point"] == "archived"
    )
    h = mixed["helicities"][spin]
    tree = archive["colour_summed_Born_dagger_times_loop_factor_GeV_minus2"][spin]
    if tree["index"] != spin or tree["helicities"] != h["helicities"]:
        raise ValueError("helicity mismatch")
    residual = born_check(h, tree, factors, a["point"]["top_mass_GeV"])
    by = [{tuple(r["powers"]): r for r in s["rows"]} for s in sources]
    zero = {
        tuple(c["native_edges"])
        for c in read(ROOT / "reduction/fixtures/two-loop-gg-d0409-scaleless-sectors.json")[
            "scaleless_sector_certificates"
        ]
    }
    selected, deviation, scale = 0, 0.0, 0.0
    faces = {(5, 6, 7, 8, 9, 10, 11, 12), (5, 6, 7, 8, 10, 11, 12), (5, 6, 7, 8, 9, 10, 11)}
    for powers, row in by[0].items():
        on = tuple(i + 5 for i in range(8) if powers[i] > 0)
        if powers[4] > 0 and powers[5] <= 0 and powers[6] > 0 and on not in faces and on not in zero:
            other = by[1][powers]
            for x, y in zip(row["epsilon_coefficients"], other["epsilon_coefficients"], strict=True):
                for u, v in zip(x, y, strict=True):
                    deviation = max(deviation, abs(v - u / 8))
                    scale = max(scale, abs(u / 8))
            selected += 1
    if selected != census["classes"][CLASS]["words"]:
        raise ValueError("selected class differs from the census")
    low_series = series(low)[1] if low else None
    out, twice_gamma = [], 2 * 0.5772156649015328606
    m_pair = number(tree["pair"])
    for k in sorted(s409):
        v9, v10 = s409[k]["value"], s410[k]["value"]
        shared = {g: 2 * (number(tree[g]) * v9).real for g in factors}
        if abs(shared["D0409"] + shared["D0410"] - shared["pair"]) > 1e-13 * (1 + abs(shared["pair"])):
            raise ValueError("Born interference does not close across orientations")
        row = {
            "epsilon": k,
            "D0409_ordered_colour_0_raw": [v9.real, v9.imag],
            "D0409_s4_minus_s0": [s409[k]["difference"].real, s409[k]["difference"].imag],
            "D0409_transport_bound": s409[k]["bound"],
            "D0410_ordered_colour_0_raw": [v10.real, v10.imag],
            "eight_D0410_minus_D0409": [(8 * v10 - v9).real, (8 * v10 - v9).imag],
            "missing_master_orders": {"D0409": s409[k]["missing"], "D0410": s410[k]["missing"]},
            "precursor_convention_D0409_weights_for_both": shared,
            **project_orientation_series(tree, factors, s409[k], s410[k]),
        }
        if low_series:
            lv = low_series[k]["value"]
            row["D0409_low_word_shift_raw"] = [lv.real, lv.imag]
            row["D0409_low_word_shift_GeV_minus2"] = 2 * (number(tree["D0409"]) * lv).real
            row["pair_low_word_shift_under_exact_reversal_GeV_minus2"] = 2 * (m_pair * lv).real
        out.append(row)
    weights = {k: twice_gamma ** (-k) / factorial(-k) for k in s409}
    ms = fsum(weights[r["epsilon"]] * r["twice_real_Born_interference_GeV_minus2"]["pair"] for r in out)
    return {
        "schema": "pp-tth.d0409.e10-bubble-pair.v1",
        "event": d409["event"]["id"],
        "helicity": h["helicities"],
        "class": "Native words with e9 and e11, no e10 line, outside the committed faces and scaleless sectors",
        "selected_words_per_orientation": census["classes"][CLASS]["words"],
        "selected_sectors": census["classes"][CLASS]["sectors"],
        "highest_canonical_order_needed": {
            "D0409": d409["highest_canonical_order_needed"],
            "D0410": d410["highest_canonical_order_needed"],
        },
        "selected_words_checked_one_eighth_in_D0410": selected,
        "selected_D0410_minus_D0409_over_8_max_abs_component": deviation,
        "selected_D0409_over_8_max_abs_component": scale,
        "input_check": coverage,
        "independent_Born_max_relative_difference": residual,
        "colour_multipliers": {k: [str(x) for x in v] for k, v in factors.items()},
        "finite_pair_with_exp_2gammaE_epsilon_GeV_minus2": ms,
        "exp_2gammaE_epsilon_weights": {str(k): w for k, w in weights.items()},
        "scope": "Bare n_l^1, both orientations of this class only, fixed helicity, summed over colours and not averaged, before renormalization. Factor -i/[(16 pi^2)^2 m_t] included in the Born weights.",
        "laurent": out,
    }


if __name__ == "__main__":
    print(json.dumps(main(*sys.argv[1:]), indent=1, allow_nan=False))
