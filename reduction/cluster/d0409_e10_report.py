"""Collect the checks, word accounting and timings of the e10-cancelled e9,e11 light-bubble class.

Usage: python -B d0409_e10_report.py replay-work-dir
Only the "seconds" member depends on the run; the replay drops it before comparing.
"""

import json
import sys
from pathlib import Path


def read(p):
    return json.loads(Path(p).read_text())


def routes(d):
    out = []
    for p in ("1400000023", "1600000009"):
        r = {s: read(d / f"at-{s}-{p}.json") for s in ("bubble", "direct", "control")}
        names = r["bubble"]["names"]
        if r["direct"]["names"] != names or r["control"]["names"] != names:
            raise ValueError("route comparisons use different raw masters")
        a, b, c = (r[s]["weights_real_imaginary"] for s in ("bubble", "direct", "control"))
        if a != b:
            raise ValueError(f"integrated and direct routes differ at {p}")
        out.append({
            "prime": int(p), "epsilon": r["bubble"]["epsilon"], "raw_master_components": len(a),
            "integrated_equals_direct": sum(x == y for x, y in zip(a, b)),
            "flipped_D6_control_changes": sum(x != y for x, y in zip(c, b)),
            "nonzero_components": sum(1 for x in b if x),
        })
    return names, out


def plan_summary(p):
    sectors = p["sectors"]
    return {
        "sectors": [s["paper_sector"] for s in sectors],
        "input_targets": p["input_targets"],
        "scaleless_inputs": p["scaleless"],
        "selected_ordinary_equations": sum(len(s["selected_ordinary_seed_and_operator"]) for s in sectors),
        "master_definitions": sum(len(s["definitions"]) for s in sectors),
        "seed_limits": [s["attempts"][-1]["limits"] for s in sectors],
    }


def fit_summary(f):
    out = {k: f[k] for k in ("CRT_bits", "all_regulator_attempts", "training_regulators",
                              "off_training_regulators", "final_independent_fields", "raw_labels", "terms",
                              "source_targets")}
    out["primes"] = len(f["primes"])
    return out


def main(work):
    d = Path(work)
    census = read(d / "D0409/source/census.json")
    census410 = read(d / "D0410/source/census.json")
    rational = read(d / "rational-point/source/census.json")
    names, at_event = routes(d / "routes")
    _, at_rational = routes(d / "rational-point/routes")
    replays = [read(d / f"python-replay-{p}.json") for p in ("1400000023", "1600000009")]
    for r in replays:
        if not (r["matched_full_Rust_probe"] and r["prime_absent_from_reconstruction_and_controls"]
                and r["verified_exact_regulator_coefficients"] == 34):
            raise ValueError("python replay failed")
    one = read(d / "one-scale.json")
    paper95 = {}
    for g, l in (("D0409", "all"), ("D0410", "all"), ("D0409", "low_words")):
        s = read(d / f"{g}/source/{l}-paper95.json")
        paper95[f"{g}_{l}"] = {
            "full_spectator_c_before_recurrence": s["full_spectator_c_before_recurrence"],
            "raw_outer_integrals": s["raw_outer_integrals"],
            "weighted_basis_change_rational_checks": s["weighted_basis_change_rational_checks"],
            "proper_outer_integrals_after_recurrence": s["unresolved_proper_outer_integrals"],
            "canonical_weight_pole_orders": {t["T1_row"]: max(c["pole_order"] for c in t["coefficient"]) for t in s["canonical_terms"]},
        }
    embed = read(d / "D0409/native/all/dot9.json")
    phys = read(d / "physical.json")
    seconds = {}
    for line in (d / "times.tsv").read_text().splitlines():
        k, v = line.split("\t")
        seconds[k] = float(v)
    for k in ("plan", "fit-D0409", "fit-D0410", "fit-low"):
        f = d / f"{k}.log"
        if f.exists():
            seconds.setdefault(k, None)
    seconds["census_bubble_internal"] = census["seconds"]
    return {
        "schema": "pp-tth.d0409.e10-bubble-checks.v1",
        "class": "open_e10_cancelled_light_bubble_e9_e11",
        "routing": "Paper T1 (penta-box) after the top exchange: native D1->rho2, D2->rho3, D3->rho1, D4->rho4, D7->rho5, D5->rho7, D6->rho8 (ISP), D8=K^2 -> rho9 (ISP). The words sit in T1 sector 95 and its 12 nonzero subsectors; T2 (the edge-9 bubble family of the precursor) does not contain them.",
        "census": {k: census[k] for k in ("classes", "selected_sectors", "selected_words", "words_by_D6_numerator_power",
                                         "words_by_e12_power", "direct_route_words", "maximum_inner_rank",
                                         "outer_terms_before_merging", "lanes", "exact_feynman_parameter_checks",
                                         "exact_chart_momentum_checks", "numerator_blake3")},
        "D0410_census_identical_classes": census410["classes"] == census["classes"],
        "D0410_feynman_checks": census410["exact_feynman_parameter_checks"],
        "sector95_promotion": paper95,
        "native_embedding": {"physical_proper_words": embed["physical_proper_words"],
                             "native_targets_with_exchange_controls": embed["native_targets_with_exchange_controls"],
                             "checked_uncancelled_gamma_ratios": embed["checked_uncancelled_gamma_ratios"],
                             "fractional_c_counts": embed["fractional_c_counts"]},
        "plans": {k: plan_summary(read(d / f"{k}.json")) for k in ("plan", "plan-routes", "plan-rational")},
        "one_scale_plan": plan_summary(read(d / "one-scale/plan.json")),
        "fits": {k: fit_summary(read(d / f"{k}.json")) for k in ("fit-D0409", "fit-D0410", "fit-low")},
        "raw_masters": names,
        "routes_at_archived_event": at_event,
        "routes_at_fresh_rational_chart": {"chart": rational["event"], "feynman_checks": rational["exact_feynman_parameter_checks"],
                                           "lanes": rational["lanes"], "comparisons": at_rational},
        "python_momentum_replays": [{k: r[k] for k in ("prime", "epsilon", "source_targets", "names", "reverse_source_order",
                                                      "matched_full_Rust_probe", "prime_absent_from_reconstruction_and_controls",
                                                      "verified_exact_regulator_coefficients")} for r in replays],
        "closed_form_sector89": {k: one[k] for k in ("checked_words", "word_field_checks", "scaleless_word_field_checks",
                                                    "other_raw_slots_checked_zero", "controls", "control_rejections", "control_checks")},
        "canonical_inputs": {g: {"highest_canonical_order_needed": phys[g]["highest_canonical_order_needed"],
                                 "literal_paper_Insertion_checks": phys[g]["literal_paper_Insertion_checks"],
                                 "shared_canonical_complex_cells_checked": phys[g]["shared_canonical_complex_cells_checked"]}
                             for g in ("D0409_all", "D0410_all", "D0409_low_words")},
        "seconds": seconds,
    }


if __name__ == "__main__":
    print(json.dumps(main(sys.argv[1]), indent=1))
