"""Project the e9-cancelled light-bubble class of D0409 onto both light-loop orientations.

D0410 reverses the massless triangle. Its signed scalar words coincide with those of D0409
and the stored ordered-colour-0 coefficients are exactly one eighth of the D0409 ones, so a
single scalar reduction serves both graphs; only the colour multipliers differ. Usage:

    python -B project_d0409_next_pair.py physical.json census.json
"""

import json
import sys
from fractions import Fraction
from math import factorial, fsum
from pathlib import Path

from project_d0409_reversed_pair import ROOT, born_check, number, read, verify_two_sources


def main(physical_path, census_path):
    physical = read(Path(physical_path))
    census = read(Path(census_path))
    bench = ROOT / "benchmarks"
    pair = read(bench / "two-loop-D0409-D0410-charge-conjugation.json")
    sources = [read(ROOT / item["file"]) for item in pair["native_source_files"]]
    a, b = sources
    if [s["native_name"] for s in sources] != ["D0409", "D0410"]:
        raise ValueError("expected the two light-triangle orientations")
    coverage = verify_two_sources(a, b, physical["event"]["coordinates"])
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
    # The selected words are D0410 words too: same powers, coefficient one eighth.
    by = [{tuple(r["powers"]): r for r in s["rows"]} for s in sources]
    zero = {
        tuple(c["native_edges"])
        for c in read(ROOT / "reduction/fixtures/two-loop-gg-d0409-scaleless-sectors.json")[
            "scaleless_sector_certificates"
        ]
    }
    selected, deviation, scale = 0, 0.0, 0.0
    for powers, row in by[0].items():
        on = tuple(i + 5 for i in range(8) if powers[i] > 0)
        if (
            powers[4] <= 0
            and powers[5] > 0
            and powers[6] > 0
            and on != (5, 6, 7, 8, 10, 11, 12)
            and on not in zero
        ):
            other = by[1][powers]
            for x, y in zip(row["epsilon_coefficients"], other["epsilon_coefficients"], strict=True):
                for u, v in zip(x, y, strict=True):
                    deviation = max(deviation, abs(v - u / 8))
                    scale = max(scale, abs(u / 8))
            selected += 1
    if deviation > 1e-9 * (1 + scale):
        raise ValueError("D0410 words are not one eighth of D0409")
    classes = census["classes"]["selected_e9_cancelled_light_bubble_e10_e11"]
    if selected != classes["words"]:
        raise ValueError("selected class differs from the census")
    out, twice_gamma = [], 2 * 0.5772156649015328606
    for row in physical["laurent"]:
        value = complex(*map(float, row["decimal"]))
        delta = complex(*map(float, row["signed_source_difference"]))
        bound = row["transport_error_bound"]
        inter = {g: 2 * (number(tree[g]) * value).real for g in factors}
        if abs(inter["D0409"] + inter["D0410"] - inter["pair"]) > 1e-13 * (1 + abs(inter["pair"])):
            raise ValueError("Born interference does not close across orientations")
        m = number(tree["pair"])
        out.append(
            {
                "epsilon": row["epsilon"],
                "D0409_ordered_colour_0_raw": [value.real, value.imag],
                "pair_ordered_raw": [[(value * t).real, (value * t).imag] for t in factors["pair"]],
                "twice_real_Born_interference_GeV_minus2": inter,
                "pair_s4_minus_s0_GeV_minus2": 2 * (m * delta).real,
                "pair_transport_bound_GeV_minus2": 2 * (abs(m.real) + abs(m.imag)) * bound,
            }
        )
    weights = [twice_gamma**k / factorial(k) for k in range(4, -1, -1)]
    ms = fsum(w * r["twice_real_Born_interference_GeV_minus2"]["pair"] for w, r in zip(weights, out))
    return {
        "schema": "pp-tth.d0409.next-e9-daughter-pair.v1",
        "event": physical["event"]["id"],
        "helicity": h["helicities"],
        "class": "Native words cancelling e9 with undotted light bubble e10,e11, outside the committed e9 face",
        "selected_words_per_orientation": classes["words"],
        "selected_sectors": classes["sectors"],
        "selected_words_checked_one_eighth_in_D0410": selected,
        "selected_D0410_minus_D0409_over_8_max_abs_component": deviation,
        "selected_D0409_over_8_max_abs_component": scale,
        "input_check": coverage,
        "independent_Born_max_relative_difference": residual,
        "colour_multipliers": {k: [str(x) for x in v] for k, v in factors.items()},
        "finite_pair_with_exp_2gammaE_epsilon_GeV_minus2": ms,
        "scope": "Bare n_l^1, both orientations of this class only, fixed helicity, no averages, before renormalization.",
        "laurent": out,
    }


if __name__ == "__main__":
    print(json.dumps(main(*sys.argv[1:]), indent=1, allow_nan=False))
