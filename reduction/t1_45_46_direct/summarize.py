"""Build results.json, the readable summary of the T1[45,46] direct control, from the receipts.

Deterministic: reads receipts/derived_map.json, receipts/frozen_reference.json and
receipts/post_freeze_comparison.json (or the comparison given by --comparison) and writes
sorted JSON without timestamps of its own.  Standard library only.

    python3 -B summarize.py [--comparison PATH] [--output PATH]
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

PKG = Path(__file__).resolve().parent
REC = PKG / "receipts"
CHARTS = ("archived", "paper1", "fresh")
ROWS = ("T1[45]", "T1[46]")
ROWKEY = {"T1[45]": "T1_45", "T1[46]": "T1_46"}

def sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def cplx(pair):
    return [pair[0], pair[1]]


def build(comparison_path: Path) -> dict:
    dmap = json.loads((REC / "derived_map.json").read_bytes())
    frozen = json.loads((REC / "frozen_reference.json").read_bytes())
    comp = json.loads(comparison_path.read_bytes())
    prov = json.loads((PKG / "provenance.json").read_bytes())

    charts = {}
    for ev in CHARTS:
        fc = frozen["charts"][ev]
        pf = fc["primary_frozen"]
        unc = fc["uncertainties"]
        cc = dmap["charts"][ev]
        rows = {}
        for row in ROWS:
            k = ROWKEY[row]
            ua = unc[f"{k}_weights_0_to_5"]["method_A_primary"]
            ub = unc[f"{k}_weights_0_to_5"]["method_B_cauchy"]
            rows[row] = {
                "method_A_weights_0_to_4_re_im": [cplx(p) for p in pf[f"{k}_weights_0_to_4"]],
                "method_A_weight_5_extra_re_im": cplx(pf[f"{k}_weight_5_extra"]),
                "method_A_modelled_abs_uncertainty_0_to_4": ua["frozen_abs_uncertainty"][:5],
                "method_A_error_components": {
                    n: ua[n][:5]
                    for n in ("quadrature_h48_vs_h32", "quadrature_h32_vs_h16", "contour_theta_err", "precision_dps50_vs_38")
                    if ua.get(n) is not None
                },
                "method_B_minus_A_abs_0_to_4": ub["method_A_vs_B_abs_diff"][:5],
                "method_B_modelled_abs_uncertainty_0_to_4": ub["frozen_abs_uncertainty"][:5],
            }
        cmp = {}
        for name, per_row in comp["comparisons"][ev].items():
            cmp[name] = {
                row: {
                    "max_abs_diff": r["max_abs_diff"],
                    "max_diff_over_combined_uncertainty": r["max_diff_over_combined_uncertainty"],
                    "all_within_uncertainty": r["all_within_uncertainty"],
                }
                for row, r in per_row.items()
            }
        charts[ev] = {
            "paper_chart_top_crossed": cc["derived_top_crossed_paper_chart"],
            "native_chart": cc["native_chart"],
            "sqrtG2": pf["sqrtG2"],
            "row46_factor_qsq_plus_v23_times_v34": pf["r46_kin"],
            "symanzik_exact_equal_native_vs_paper": cc["symanzik_exact_equal_native_vs_paper"],
            "signs_physical": cc["signs_physical"],
            "method_A_quadrature": {k: pf[k] for k in ("inv_h", "npts_1d", "theta", "dps")},
            "rows": rows,
            "exact_analytic_checks": fc["exact_analytic_checks"],
            "method_C_unreduced_3D_rel_diff": {
                lvl: {w: v["rel_diff_3D_vs_2D"] for w, v in fc["method_C_unreduced_3D_cheng_wu"][lvl].items()}
                for lvl in ("level_3", "level_4")
            },
            "comparisons_post_freeze": cmp,
            "worst_ratio_to_combined_uncertainty": max(
                r["max_diff_over_combined_uncertainty"] for c in cmp.values() for r in c.values()
            ),
        }

    controls = {
        name: {
            "description": c["description"],
            "T1_45_max_abs_diff": c["T1_45_max_abs_diff"],
            "T1_46_max_abs_diff": c["T1_46_max_abs_diff"],
            "detection_factor_over_frozen_unc": c["detection_factor_over_frozen_unc"],
            "detected": c["detected"],
        }
        for name, c in comp["sensitivities_archived_500_GeV"].items()
    }

    born = {}
    for feed, per_fl in comp["fixed_basis_born_propagation_500_GeV"].items():
        born[feed] = {}
        for fl, b in per_fl.items():
            da = b["two_row_total_direct_Method_A_GeV_m2"]
            born[feed][fl] = {
                "two_row_s4_raw_finite": b["two_row_total_s4_GeV_m2"]["raw_finite"],
                "two_row_s4_exp_finite": b["two_row_total_s4_GeV_m2"]["exp_finite"],
                "direct_A_minus_s4_raw_finite": da["diff_vs_s4_raw_finite"],
                "direct_A_minus_s4_exp_finite": da["diff_vs_s4_exp_finite"],
                "direct_A_minus_s0_raw_finite": da["diff_vs_s0_raw_finite"],
                "direct_A_minus_native_planar_raw_finite": da["diff_vs_native_planar_raw_finite"],
                "direct_A_minus_compiled_raw_finite": da["diff_vs_compiled_qd_raw_finite"],
                "direct_A_max_abs_diff_vs_s4_orders_m4_to_0": da["max_abs_diff_vs_s4_orders_m4_to_0"],
                "propagated_modelled_unc_raw_finite": da["propagated_frozen_unc_raw_finite"],
                "propagated_modelled_unc_exp_finite": da["propagated_frozen_unc_exp_finite"],
                "direct_B_minus_s4_raw_finite": b["two_row_total_direct_Method_B_cauchy_GeV_m2"]["diff_vs_s4_raw_finite"],
                "induced_direct_A_minus_s4_raw_finite": b["two_row_induced_diff_vs_s4_raw_finite"],
                "direct_class_direct_A_minus_s4_raw_finite": b["two_row_direct_diff_vs_s4_raw_finite"],
                "mutation_raw_finite_shift": {
                    m: v["raw_finite_shift_GeV_m2"] for m, v in b["mutation_shifts_GeV_m2"].items()
                },
                **{k: v for k, v in b.items() if k.startswith("verified_against")},
            }

    ft = frozen["timings_s"]
    return {
        "schema": "ttH-t1-45-46-direct-release-results-v1",
        "units": "T1 weights: dimensionless canonical T1 values (m_t^2 = mu^2 = 1); Born: GeV^-2",
        "target": {
            "published_rows": [45, 46],
            "published_T1_sector": 94,
            "native_mask": 214,
            "native_lines": ["D2", "D3", "D5", "D7", "D8"],
            "not_the_native_mask_94_project": "Native mask 94/158 (five-invariant project, T1 sectors 122/124, rows 49-52) is a separate integral family; see ../five_invariant_94_158.",
            "binding": dmap["native_projections"]["binding"],
            "native_words": {k: v for k, v in dmap["native_projections"].items() if k != "binding"},
            "unique_sector94_map": dmap["unique_sector94_map"],
            "unique_Z_partner_sector87_map": dmap["unique_Z_partner_sector87_map"],
            "basis_m_rows": {r: dmap["basis_m_rows"][r]["literal"] for r in ("45", "46", "39", "40")},
            "roots": dmap["roots_m_expressions"],
        },
        "conventions": frozen["measure_and_conventions"],
        "charts": charts,
        "Z_crossing": {
            k: (v["max_diff_over_combined_uncertainty"] if isinstance(v, dict) else v)
            for k, v in comp["Z_crossing_verification"].items()
            if k != "statement"
        },
        "anti_causal_vs_conjugation_max_abs": comp["anti_causal_vs_conjugation_max_abs"],
        "negative_controls_archived_500_GeV": controls,
        "two_row_fixed_coefficient_born_effects_500_GeV": born,
        "timings_s": {
            "freeze_total_wall": round(frozen["total_wall_s"], 3),
            "freeze_workers": frozen["workers_used"],
            "freeze_method_A_parallel_wall": round(ft["method_A_parallel_wall_s"], 3),
            "freeze_per_chart": ft["per_chart"],
            "comparison_of_this_receipt": comp["timings_s"],
        },
        "chronology": {
            "frozen_utc": frozen["frozen_utc"],
            "frozen_reference_sha256": sha(REC / "frozen_reference.json"),
            "derived_map_sha256_recorded_in_freeze": frozen["derived_map_sha256"],
            "derived_map_sha256": sha(REC / "derived_map.json"),
            "freeze_compared_against_any_T1_value": frozen["compared_against_any_T1_bank_or_compiled_value"],
            "original_review": prov["original_review"],
            "this_receipt_compared_utc": comp["compared_utc"],
        },
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--comparison", type=Path, default=REC / "post_freeze_comparison.json")
    ap.add_argument("--output", type=Path, default=PKG / "results.json")
    a = ap.parse_args()
    a.output.write_text(json.dumps(build(a.comparison), indent=1, sort_keys=True) + "\n")
    print(f"wrote {a.output}")


if __name__ == "__main__":
    main()
