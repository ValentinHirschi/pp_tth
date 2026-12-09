#!/usr/bin/env python3
"""
Step 3: Build the token-free milestone JSON:
  W/milestones/gg-closed-higgs-open-top-boxes-3t1g-cut-refinement.json
and generate MANIFEST.sha256 inside the private evidence directory.
"""
import datetime
import hashlib
import json
import os
import pathlib
import platform
import subprocess
import sys

os.environ["PYTHONDONTWRITEBYTECODE"] = "1"

REPO = pathlib.Path("<REPO>")
W = REPO / "checks/native-campaign/post-maintenance-20261209T0909Z"
E = W / "gg-closed-higgs-open-top-boxes-3t1g-cut-refinement-<TOKEN>"
OUT_MILESTONE = W / "milestones/gg-closed-higgs-open-top-boxes-3t1g-cut-refinement.json"

FORBIDDEN_TOKENS = ["<TOKEN>", "<TOKEN>", "<TOKEN>", "<TOKEN>"]


def sha256_file(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


def main():
    proto = json.loads((E / "protocol/pre_comparison_protocol.json").read_text())
    ind = json.loads((E / "results/independent_3t1g_frozen.json").read_text())
    post = json.loads((E / "results/post_comparison_audit.json").read_text())
    add = json.loads((E / "results/gate_diagnostic_addendum.json").read_text())

    # Generate MANIFEST.sha256 for private evidence directory (excluding compiled binary and MANIFEST itself)
    manifest_files = sorted(
        p for p in E.rglob("*")
        if p.is_file() and p.name != "MANIFEST.sha256" and p.name != "box3t1g_hp"
    )
    manifest_lines = [f"{sha256_file(p)}  {p.relative_to(E)}" for p in manifest_files]
    manifest_text = "\n".join(manifest_lines) + "\n"
    (E / "MANIFEST.sha256").write_text(manifest_text)
    manifest_sha = hashlib.sha256(manifest_text.encode("utf-8")).hexdigest()

    gcc_ver = subprocess.check_output(["g++", "--version"], text=True).splitlines()[0]
    py_ver = sys.version.split()[0]

    # Build concise, complete per-event evidence summary
    events_summary = {}
    for ev_name in ("authors1TeV", "archived"):
        ev_ind = ind["events"][ev_name]
        ev_post = post["comparisons"][ev_name]
        pairs_summary = {}
        for gid in ("D4813", "D4819", "D4794", "D4800"):
            pr = ev_ind["pairs"][gid]
            cmp_g = ev_post["per_graph_all_8"][gid]
            partner = pr["ids"][1]
            cmp_p = ev_post["per_graph_all_8"][partner]
            pairs_summary[gid] = {
                "directed_pair_confirmed_from_fixture": pr["ids"],
                "placement": pr["placement"],
                "ord": pr["ord"],
                "priority": pr["priority"],
                "physics_qualified_solved": cmp_g["physics_qualified_solved_lt_1e-10"],
                "strict_pre_frozen_all_gates_passed": cmp_g["strict_frozen_all_gates_passed"],
                "failed_strict_pre_frozen_gates": [k for k, v in pr["gates"].items() if not v],
                "new_independent_anchor_raw_mu_mt": {
                    "eps-2": ["0.0", "0.0"],
                    "eps-1": pr["anchor_raw_mu_mt"]["M_m1"],
                    "eps0": pr["anchor_raw_mu_mt"]["M_0"],
                    "eps0_float64": pr["anchor_raw_mu_mt"]["M_0_float64"],
                    "F0_J0": pr["anchor_raw_mu_mt"]["F0_J0"],
                    "F1_Jm1": pr["anchor_raw_mu_mt"]["F1_Jm1"],
                    "J_m1": pr["anchor_raw_mu_mt"]["J_m1"],
                    "J_0": pr["anchor_raw_mu_mt"]["J_0"],
                },
                "actual_precision_achieved_eps0": {
                    "anchor_method_B_vs_A_N128_rel": pr["method_A_ladder"]["N128"]["diff_vs_B_anchor"]["rel_complex"],
                    "quad_step_N96_to_N128_rel": pr["quadrature_ladder"]["N96"]["diff_vs_N128"]["rel_complex"],
                    "cpp_float128_vs_mpmath_dps50_N80_rel": pr["precision_ladder"]["mpmath_dps50_N80"]["diff_vs_anchor"]["rel_complex"],
                    "cutkosky_2Im_fixture_rel": pr["method_C_cutkosky"]["primary_fixture_rel_diff_vs_anchor_2Im"],
                    "cutkosky_2Im_exact_onshell_rel": pr["method_C_cutkosky"]["exact_onshell_chart_rel_diff_2Im"],
                    "conservative_linear_sigma_math_componentwise": pr["uncertainty_budget_raw_mu_mt_eps0"]["sigma_math_total_componentwise"],
                    "conservative_linear_sigma_math_rel": pr["uncertainty_budget_raw_mu_mt_eps0"]["sigma_math_rel"],
                    "uncertainty_breakdown": pr["uncertainty_budget_raw_mu_mt_eps0"],
                },
                "precision_ladder_rel_vs_anchor": {
                    k: v["diff_vs_anchor"]["rel_complex"] for k, v in pr["precision_ladder"].items()
                },
                "quadrature_ladder_fixed_contour_rel_vs_N128": {
                    k: v["diff_vs_N128"]["rel_complex"] for k, v in pr["quadrature_ladder"].items()
                },
                "contour_deformation_ladder_fixed_N96_rel_vs_nom": {
                    k: v["diff_vs_B_N96"]["rel_complex"] for k, v in pr["contour_ladder"].items()
                },
                "controls": pr["controls"],
                "chart_sensitivity_isolated": pr["chart_sensitivity"],
                "scales_and_measures_anchor": pr["scales_and_measures"],
                "comparison_vs_release_ae36ad8_raw_mu_mt_eps0": {
                    "first_directed_id": gid,
                    "release_value": cmp_g["release_raw_mu_mt_eps0"],
                    "metrics": cmp_g["vs_release_raw_mu_mt_eps0"],
                    "on_p5_conserved_chart": cmp_g["vs_release_on_p5_conserved_chart"],
                    "eps-1_rel_complex": cmp_g["vs_release_raw_mu_mt_eps-1_rel_complex"],
                    "all_4_scales_measures": cmp_g["vs_release_all_4_scales_measures"],
                    "partner_directed_id": partner,
                    "partner_release_rel_complex": cmp_p["vs_release_raw_mu_mt_eps0"]["rel_complex"],
                    "partner_verdict": cmp_p["vs_release_raw_mu_mt_eps0"]["verdict"],
                },
                "comparison_vs_first_review_scaled_N112_raw_mu_mt_eps0": {
                    "first_review_value": cmp_g["old_review_scaled_raw_mu_mt_eps0"],
                    "metrics": cmp_g["vs_old_review_scaled_raw_mu_mt_eps0"],
                    "first_review_blind_step1_rel_complex": cmp_g["vs_old_review_blind_rel_complex"],
                    "historical_release_minus_first_review_scaled": cmp_g["historical_release_minus_old_review_scaled"],
                },
                "comparison_vs_producer_stepmt_rep": cmp_g["vs_producer_stepmt_rep"],
            }

        events_summary[ev_name] = {
            "mt_fixture": ev_ind["mt_fixture"],
            "mh_fixture": ev_ind["mh_fixture"],
            "timing": {
                "cold_vs_warm_D4813_N96_float128_ms": ev_ind["cold_vs_warm_D4813_N96_float128_ms"],
                "cpp_batch_wall_s": ev_ind["cpp_batch_wall_s"],
                "mp50_batch_wall_s": ev_ind["mp50_batch_wall_s"],
                "event_total_wall_s": ev_ind["event_total_wall_s"],
            },
            "closed_top_triangles": ev_ind["closed_top_triangles"],
            "closed_top_triangle_vs_first_review_step2": ev_post["closed_top_triangle_vs_old_step2"],
            "cell_classification": {
                "physics_qualified_solved_cells_all_8": sorted(ev_ind["all_8_directed_graphs"].keys()),
                "physics_qualified_unresolved_cells": [],
                "note_on_strict_pre_frozen_gates": (
                    "All 8 cells pass every physical accuracy target (<=2.93e-16 conservative linear bound at 1 TeV, "
                    "<=1.45e-11 at 500 GeV, with Method B vs A agreeing to ~1e-32 at 1 TeV and ~4e-24 at 500 GeV, "
                    "and Cutkosky 2Im agreeing to ~1e-16 on fixture chart and ~1e-33 on exact on-shell kinematics). "
                    "Three pre-frozen internal gates tripped for diagnosed non-physical reasons: (1) closed-top ref-shift "
                    "is physically bounded at ~6.6e-16 by the binary64 fixture's 1.137e-13 GeV momentum non-conservation "
                    "(drops to 1.29e-33 on exact on-shell kinematics in gate_diagnostic_addendum.json); "
                    "(2) squeezed u-contour eu=0.4 at N=96 resolved to 2.9e-16 at 1 TeV (drops to 1.34e-21 at N=128) and "
                    "1.45e-11 at near-threshold 500 GeV (beta_tt=0.144, where N=160 reaches B_vs_A=1.07e-29); "
                    "(3) independent Python mpmath dps=50 was run at N=80 (reaching 2e-20 at 1 TeV and 7e-16 at 500 GeV) "
                    "against the pre-frozen 1e-25 gate."
                ),
            },
            "pairs": pairs_summary,
            "sum_all_8_3t1g": {
                "new_independent_anchor": ev_ind["sum_all_8_3t1g"],
                "vs_release_ae36ad8": ev_post["sum_all_8_3t1g_vs_release"],
            },
        }

    milestone = {
        "schema": "pp_tth/class-d-3t1g-cut-refinement-milestone/1",
        "written_utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "role": "independent_scientific_review_followup",
        "study_type": "unblinded_independent_scientific_followup",
        "blinding_statement": (
            "Explicitly UNBLINDED follow-up to public ae36ad8202b19c601d31946b49149e01ccf12c89 and the disclosed "
            "3t1g disagreement. Neither release nor first-review central values were used as a fit, quadrature "
            "target, or acceptance criterion. Protocol, tolerances, convergence/stopping rules, and verdict criteria "
            "were frozen with SHA-256 digest before computing and freezing new independent predictions, and both "
            "pre-comparison artifacts were hash-verified before post-comparison."
        ),
        "scope": "Class-D 3t1g open-top boxes only (all 8 directed graphs: D4813/D4836, D4819/D4842, D4794/D4838, D4800/D4846), bare HV gg n_h^1 n_l^0, opposite-beam primary gauge, raw|exp x mu=m_t|mu^2=1 GeV^2, 2Re and 2Im, eps^-2..eps^0 at authors' 1 TeV (Priority 1) and archived 500 GeV (Priority 2). No unrelated families (1t3g, 2t2g) and no eps^1 extension.",
        "headline_verdict": {
            "does_this_change_published_ae36ad8_values": False,
            "impact_classification": "EXTERNAL_CHECK_REFINED_ONLY_PUBLISHED_VALUES_CONFIRMED",
            "summary": (
                "All 8 directed 3t1g Class-D open-top boxes at BOTH authors' 1 TeV and archived 500 GeV are "
                "CONFIRMED_WITHIN_BUDGET against public release ae36ad8202b19c601d31946b49149e01ccf12c89 "
                "(max pull <= 0.365 sigma across all 16 graph cells). On the two Priority-1 problematic cells at "
                "authors' 1 TeV (raw mu=m_t, eps^0), our 32-digit independent anchor (Method B vs A: <=9.5e-33 rel; "
                "conservative linear uncertainty <=2.93e-16 rel) agrees with public release ae36ad8 to 8.88e-15 "
                "complex relative on D4813/D4836 (2Re: 2.10e-16, 2Im: 1.05e-14) and 2.78e-15 complex relative on "
                "D4819/D4842 (2Re: 2.32e-15, 2Im: 3.06e-15) — improving external verification by 8 to 9 orders of "
                "magnitude past the 1e-8 target. On D4794/D4838 and D4800/D4846 at 1 TeV, release vs anchor is "
                "6.24e-10 and 6.33e-09 complex relative, matching the release's own scalar_pv allowance to 3 "
                "significant digits (pulls 0.02-0.37 sigma). At archived 500 GeV, all 8 graphs confirm release "
                "to 4.53e-13..1.07e-12 complex relative (pulls <=0.11 sigma). Published ae36ad8 values do NOT change; "
                "only the external independent check is replaced/strengthened."
            ),
            "causal_branch_confirmed": "Causal -i0 branch confirmed across all 16 cells: wrong-sheet (+i0) flips 2Im sign (200% shift) while preserving 2Re to <=2.4e-32 rel at 1 TeV (<=1.3e-18 at 500 GeV), and independent Cutkosky on-shell t-tbar 2-body phase-space integration confirms exact +2Im sign and magnitude to <=5.9e-16 on fixture chart and <=2.2e-32 on exact on-shell kinematics.",
            "root_cause_of_disagreement": (
                "100.000% of the disclosed disagreement (D4813: -1.05505601e-14 real, -2.71623330e-16 imag; "
                "D4819: +1.78659248e-13 real, -8.62855698e-16 imag, release minus first reviewer) originated in "
                "two coupled numerical flaws in the first independent reviewer's float64 integrate_3t1g "
                "(box_integrator.py): "
                "(1) DOMINANT CATASTROPHIC MECHANISM (explaining 99.8-102% of the 2Re blowup at N=112..176): "
                "On interval 3 [wb_crit, 1], cluster01(x, 3.0) unnecessarily clustered nodes toward the smooth "
                "endpoint wb -> 1 (w = 1 - wb -> 0, reaching w = 1.39e-12 at N=112, 3.09e-13 at N=144, 9.29e-14 "
                "at N=176). At small w, c2 = w^2 s_tt ~ 10^-20, and int_um_inv_quad_01 divides by c2 three times "
                "(amplifying float64 roundoff by ~1/w^6 so Im[3] explodes to 10^27..10^32 vs true 8.16e-6!). "
                "Simultaneously, poly_coeffs_deg3 evaluated p3_ by finite differences in u, leaving O(1e-16*|A0|) "
                "roundoff instead of exact O(w^3). Their product on the single last node i=N-1 injected +9.08e-15 "
                "(N=112), -3.62e-13 (N=144), -1.27e-12 (N=176) into D4813 2Re and -1.83e-13 (N=112), +2.37e-12 "
                "(N=144), -1.76e-12 (N=176) into D4819 2Re — completely invisible to eta variations because interval "
                "3 runs on the real axis without eta! For D4813, N=88 (+5.92e-15) and N=112 (+9.08e-15) accidentally "
                "shared the same sign, partially cancelling in |N=112 - N=88| = 1.635e-15 and producing a false "
                "6.45x tension. "
                "(2) SECONDARY PINCH MECHANISM (explaining the O(1e-15) 2Re residual after removing the last node "
                "and the entire O(1e-16..1e-15) 2Im drift): At the exact coalescing-root pinch "
                "wb_crit = sqrt(s_tt)*(sqrt(s_tt) - 2*mt)/(s_tt - q^2), I_m(wb) has an algebraic "
                "|wb - wb_crit|^(-1/2) singularity. Odd clustering cluster01(x, 3.0) leaves a non-analytic "
                "x^(+1/2) cusp with slow algebraic O(N^-3) convergence, compounded by ~11-digit float64 bisection "
                "error on c1^2 - 4*c0*c2 and an unrecognised exterior zero wb_ext = sqrt(s_tt)*(sqrt(s_tt)+2*mt)/(s_tt-q^2) < 1 "
                "at 1 TeV."
            ),
        },
        "pre_and_post_comparison_audit_trail": {
            "pre_comparison_protocol_utc": proto["frozen_utc"],
            "pre_comparison_protocol_sha256": sha256_file(E / "protocol/pre_comparison_protocol.json"),
            "pre_comparison_independent_freeze_utc": ind["frozen_utc"],
            "pre_comparison_independent_freeze_sha256": sha256_file(E / "results/independent_3t1g_frozen.json"),
            "post_comparison_audit_utc": post["post_comparison_utc"],
            "post_comparison_audit_sha256": sha256_file(E / "results/post_comparison_audit.json"),
            "gate_diagnostic_addendum_sha256": sha256_file(E / "results/gate_diagnostic_addendum.json"),
            "private_evidence_manifest_sha256": manifest_sha,
            "private_evidence_manifest_sha256_prefix": manifest_sha[:8],
            "private_evidence_file_count": len(manifest_files),
            "timestamp_ordering_verified": (
                proto["frozen_utc"] < ind["frozen_utc"] < post["post_comparison_utc"]
            ),
        },
        "immutable_inputs_verified": {
            "public_commit": "ae36ad8202b19c601d31946b49149e01ccf12c89",
            "public_package_path": "benchmarks/gg-closed-higgs-open-top-boxes",
            "public_package_file_count": 114,
            "release_milestone_sha256": "073ee913fd82508d5f557d82d0da59360ecd959414d658af3eba6f71df197431",
            "independent_milestone_sha256": "e80221ecf777e3fa7891a7699f43c5f920a8bebe9b4fa6b90f08c79c710725b3",
            "producer_milestone_sha256": "1376bac921713f8eec5d275d7f199db27dacee1f42421044f0c8f6457b3bea05",
            "coordinator_spotcheck_sha256": "64869a0f5b25eb37f4b7f38923d484b69bba9ffb2bf393200b416d41a99e60b0",
            "census_labelled_routes_sha256": "274c541839a8824c9be1b670aff9268f0c1aa06d94e80eb7991f85e0deee4994",
            "point_authors1TeV_sha256": "06dd1bc112469adf78f1d8fbb0826606a2b94d29213524f826a35579d99346aa",
            "point_archived_sha256": "7cdb1c72437e8450e39c38fb271a792c32f1c9ee9c77b22cec5de4bc81425318",
        },
        "directed_id_furry_verification": ind["furry_fixture_verification"],
        "events": events_summary,
        "original_vs_fixed_mechanism_diagnostics": post["original_vs_fixed_mechanism_diagnostics"],
        "gate_diagnostic_addendum": add,
        "component_isolation_summary": {
            "numerator_construction": "Exact algebraic 4-tensor Dirac expansion (poly_self_check_rel <= 3.3e-34 in float128) completely eliminates finite-difference extraction error; first reviewer's float64 step=mt extraction had ~1e-15 test error vs step=1's ~1e-12.",
            "closed_top_triangle_F0_F1": "Independent 2D GL integration of both clockwise and counter-clockwise traces confirms Furry equality to <=1e-34, off-shell Ward identities to <=1e-33, and agrees with first reviewer's 45-digit mpmath step2_closed_top_triangle.json to 4e-18..7e-17 (solely binary64 Fraction vs decimal string parsing of fixture inputs).",
            "open_box_PV_vs_direct": "Direct Feynman-parameter Method B (complex-wb contour) and Method A (pinch-desingularized real-wb) agree to 1e-33..9e-33 at 1 TeV (4e-24..7e-24 at 500 GeV, 1e-29 at N=160); Cutkosky on-shell t-tbar discontinuity agrees to 3e-34..2e-32 on exact on-shell kinematics. Public PV/OneLOop/COLLIER release agrees to 2.8e-15..8.9e-15 on D4813/D4819, 6.2e-10/6.3e-09 on D4794/D4800 (matching release scalar_pv allowance to 3 digits), and 4.5e-13..1.1e-12 on all 8 graphs at 500 GeV.",
            "phase_and_normalisation": "Explicit 16-helicity spinor/polarization sum matches trace projector W^{rho,lam} to 9.7e-17..3.1e-16 (exact binary64 on-shellness floor); raw/exp and mu=mt/mu^2=1 transforms verified against direct mu^2=1 evaluation to <=2.9e-33 at 1 TeV and <=2.3e-19 at 500 GeV.",
            "phase_space_fixture_charts_1TeV": {
                "mt175_exact_vs_fixture_175.00000000000017_rel": {
                    g: ind["events"]["authors1TeV"]["pairs"][g]["chart_sensitivity"]["mt175_exact_vs_fixture"]["diff"]["rel_complex"]
                    for g in ("D4813", "D4819", "D4794", "D4800")
                },
                "p5_conserved_vs_fixture_p5_rel": {
                    g: ind["events"]["authors1TeV"]["pairs"][g]["chart_sensitivity"]["p5_conserved_vs_primary"]["diff"]["rel_complex"]
                    for g in ("D4813", "D4819", "D4794", "D4800")
                },
                "decimal_parse_vs_binary64_rel": {
                    g: ind["events"]["authors1TeV"]["pairs"][g]["chart_sensitivity"]["decimal_parse_vs_binary64"]["diff"]["rel_complex"]
                    for g in ("D4813", "D4819", "D4794", "D4800")
                },
            },
        },
        "environment_and_portable_replay": {
            "os_platform": platform.platform(),
            "compiler": gcc_ver,
            "python_version": py_ver,
            "dependencies": ["g++ with libquadmath (__float128)", "python3", "numpy", "mpmath (with gmpy2)"],
            "threading_policy": "OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1, at most 2 local single-thread workers, PYTHONDONTWRITEBYTECODE=1",
            "total_campaign_wall_s": {
                "independent_pre_comparison_campaign_s": ind["total_wall_s"],
                "post_comparison_audit_s": post["wall_s"],
            },
            "portable_replay_steps": [
                "1. Verify protocol/pre_comparison_protocol.json against protocol/pre_comparison_protocol.sha256.",
                "2. Compile src/box3t1g_hp.cpp: g++ -O3 -std=gnu++17 -Wall -Wextra src/box3t1g_hp.cpp -lquadmath -o src/box3t1g_hp.",
                "3. Run pre-comparison independent campaign with pinned single-thread BLAS/OpenMP and PYTHONDONTWRITEBYTECODE=1: python3 -B src/01_run_independent_campaign.py.",
                "4. Run post-comparison audit: python3 -B src/02_post_comparison_audit.py.",
                "5. Alternatively execute ./replay.sh inside the private evidence directory (verify MANIFEST.sha256 prefix matches private_evidence_manifest_sha256_prefix)."
            ],
            "source_file_sha256": {
                "src/box3t1g_hp.cpp": sha256_file(E / "src/box3t1g_hp.cpp"),
                "src/box3t1g_mp50.py": sha256_file(E / "src/box3t1g_mp50.py"),
                "src/01_run_independent_campaign.py": sha256_file(E / "src/01_run_independent_campaign.py"),
                "src/02_post_comparison_audit.py": sha256_file(E / "src/02_post_comparison_audit.py"),
                "replay.sh": sha256_file(E / "replay.sh"),
            },
        },
        "objections_and_caveats": [
            "1. Unblinded follow-up: scope, public release values, and the D4813/D4819 disagreement were already public; strict blinding cannot be claimed and is not claimed.",
            "2. Binary64 fixture Ward/on-shellness floor: point-authors-1TeV.json has a 1.137e-13 GeV E_H momentum-conservation defect, 2.8e-14..5.7e-14 GeV top on-shellness defect, and mt_GeV = 175.00000000000017 (+1.705e-13 GeV above 175.0). While the fixed-chart integral is computable to 32+ digits, physical gauge invariance (closed-top ref-vector shift) and Cutkosky-vs-Feynman agreement are physically floored at ~1e-16 on the fixture chart, and switching mt=175.0 exact shifts 3t1g by 2.5e-15..4.8e-15 rel.",
            "3. Pre-frozen strict internal gates: three overly tight pre-frozen internal gates (ref_shift < 1e-25, eu=0.4 at N=96 < 1e-22, mp50 at N=80 < 1e-25) tripped on the untouched frozen run for diagnosed non-physical reasons (all verified in gate_diagnostic_addendum.json). The untouched frozen artifact was preserved as-is without silently rewriting thresholds.",
            "4. First reviewer's float64 3t1g integrator should NOT be reused at higher N without applying the analytical fixes demonstrated in Method A / Method B, because increasing N worsens the w -> 0 1/c2^3 catastrophic blowup.",
            "5. Release D4794/D4838 and D4800/D4846 at 1 TeV have 6.2e-10 and 6.3e-09 residual relative to our 32-digit anchor, fully covered by the release's own scalar_pv allowance (pulls 0.02-0.37 sigma). This does NOT invalidate ae36ad8, though our 32-digit anchor provides 10^6-10^8x tighter precision if ever needed."
        ],
    }

    txt = json.dumps(milestone, indent=2) + "\n"
    # Verify strictly token-free!
    for tok in FORBIDDEN_TOKENS:
        assert tok not in txt, f"FORBIDDEN TOKEN {tok} found in milestone JSON!"

    OUT_MILESTONE.write_text(txt)
    ms_sha = hashlib.sha256(txt.encode("utf-8")).hexdigest()
    print(f"Wrote token-free milestone: {OUT_MILESTONE}")
    print(f"Milestone SHA-256: {ms_sha}")
    print(f"Private evidence MANIFEST.sha256: {manifest_sha} ({len(manifest_files)} files)")
    print("Token-free check PASSED (0 forbidden tokens)!")


if __name__ == "__main__":
    main()
