"""Build the token-free independent review milestone JSON at
W/milestones/gg-closed-higgs-open-top-c32-v2-positive-v3-precision-independent.json
and verify zero forbidden strings (hostnames, usernames, private absolute paths, secrets, viewer).
"""
import datetime
import hashlib
import json
import os
import platform
import socket
import subprocess
from pathlib import Path

OUTDIR = Path(__file__).resolve().parent
W_DIR = OUTDIR.parent
MILESTONE_PATH = W_DIR / "milestones/gg-closed-higgs-open-top-c32-v2-positive-v3-precision-independent.json"
REPO_ROOT = Path(__import__("os").environ.get("PP_TTH_ROOT") or Path(__file__).resolve().parents[4])
PINNED_COMMIT = "66a4f6b3efa4a3b058209fedb6e54fb69b74a64c"
BASE = "benchmarks/gg-closed-higgs-open-top-nonabelian-vertex"

V2_GRAPHS = ["D2835", "D2845", "D2870", "D2878", "D3099", "D3109", "D3134", "D3142"]
V3_GRAPHS = ["D3387", "D3422", "D3403", "D3417", "D3441", "D3444", "D3464", "D3468"]
V3_DISCREPANT = ["D3387", "D3422", "D3403", "D3417", "D3441", "D3444"]


def sha256_file(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def git_sha256(rel_path: str) -> str:
    raw = subprocess.check_output(
        ["git", "-C", str(REPO_ROOT), "show", f"{PINNED_COMMIT}:{rel_path}"]
    )
    return hashlib.sha256(raw).hexdigest()


def main():
    frozen = json.loads((OUTDIR / "frozen_blind_predictions.json").read_text())
    unblind = json.loads((OUTDIR / "unblind_compare_core.json").read_text())
    iso = json.loads((OUTDIR / "v3_isolation_audit.json").read_text())

    # Compact per-graph V2 eps^+1 tables (both events, mt raw + summary across all 4 scales/measures)
    v2_eps1_table = {}
    for ev in ("archived", "authors1TeV"):
        rows = {}
        for g in V2_GRAPHS + ["V2"]:
            c_mt_raw = unblind["summary_v2"][ev]["mt_raw"][g]["eps_p1"]
            row = {
                "mt_raw": c_mt_raw,
                "mt_exp_rel_diff_and_sigma_cons": [
                    unblind["summary_v2"][ev]["mt_exp"][g]["eps_p1"]["rel_diff_release"],
                    unblind["summary_v2"][ev]["mt_exp"][g]["eps_p1"]["sigma_in_u_rel_cons"],
                ],
                "mu1_raw_rel_diff_and_sigma_cons": [
                    unblind["summary_v2"][ev]["mu1_raw"][g]["eps_p1"]["rel_diff_release"],
                    unblind["summary_v2"][ev]["mu1_raw"][g]["eps_p1"]["sigma_in_u_rel_cons"],
                ],
                "mu1_exp_rel_diff_and_sigma_cons": [
                    unblind["summary_v2"][ev]["mu1_exp"][g]["eps_p1"]["rel_diff_release"],
                    unblind["summary_v2"][ev]["mu1_exp"][g]["eps_p1"]["sigma_in_u_rel_cons"],
                ],
            }
            if g != "V2":
                row["four_order_products_mt_raw"] = frozen["events"][ev]["graphs"][g]["v2_eps_p1_four_order_products_mt_raw"]
                row["spin_summed_2im_residual_mt_raw"] = frozen["events"][ev]["graphs"][g]["spin_summed_2im_structural_zero_residual_mt_raw"]["eps_p1"]
                row["max_per_helicity_abs_2im_mt_raw"] = frozen["events"][ev]["graphs"][g]["max_per_helicity_abs_2im_mt_raw"]["eps_p1"]
            rows[g] = row
        v2_eps1_table[ev] = rows

    # Compact V3 tables: all 12 discrepant 1 TeV components + 1 TeV controls D3464/D3468 + 500 GeV controls
    v3_table = {}
    for ev in ("archived", "authors1TeV"):
        rows = {}
        for g in V3_GRAPHS + ["V3"]:
            rows[g] = {}
            for ok in ("eps_m1", "eps_0", "eps_p1"):
                rows[g][ok] = {
                    "mt_raw": unblind["summary_v3"][ev]["mt_raw"][g][ok],
                    "mt_exp_sigma_cons": unblind["summary_v3"][ev]["mt_exp"][g][ok]["sigma_in_u_rel_cons"],
                    "mu1_raw_sigma_cons": unblind["summary_v3"][ev]["mu1_raw"][g][ok]["sigma_in_u_rel_cons"],
                    "mu1_exp_sigma_cons": unblind["summary_v3"][ev]["mu1_exp"][g][ok]["sigma_in_u_rel_cons"],
                }
            if g != "V3":
                rows[g]["uv_pole_analytic_check"] = frozen["events"][ev]["graphs"][g]["v3_uv_pole_analytic_check"]
                rows[g]["cw_vs_2d_sector_n48_abs_re"] = frozen["events"][ev]["controls"]["v3_cw_vs_2d_sector_n48_abs_re"][g]
                rows[g]["spin_summed_2im_residual_mt_raw"] = frozen["events"][ev]["graphs"][g]["spin_summed_2im_structural_zero_residual_mt_raw"]
                rows[g]["max_per_helicity_abs_2im_mt_raw"] = frozen["events"][ev]["graphs"][g]["max_per_helicity_abs_2im_mt_raw"]
        v3_table[ev] = rows

    # Private artifacts hashes (relative filenames only!)
    priv_files = [
        "indep_kin.py",
        "indep_parents.py",
        "indep_v2_vertex.py",
        "indep_v3_vertex.py",
        "indep_freeze_blind.py",
        "indep_unblind_audit.py",
        "indep_v3_isolation.py",
        "make_milestone.py",
        "replay_verify.py",
        "frozen_blind_predictions.json",
        "frozen_blind_predictions.sha256",
        "frozen_intermediates.json",
        "frozen_intermediates.sha256",
        "unblind_compare_core.json",
        "v3_isolation_audit.json",
    ]
    priv_hashes = {fn: sha256_file(OUTDIR / fn) for fn in priv_files if (OUTDIR / fn).exists()}

    # Pinned public git object hashes
    git_pins = {
        "commit": PINNED_COMMIT,
        "files_sha256": {
            f"{BASE}/results.json": git_sha256(f"{BASE}/results.json"),
            f"{BASE}/graph_helicities.json.gz": git_sha256(f"{BASE}/graph_helicities.json.gz"),
            f"{BASE}/census_classC.py": git_sha256(f"{BASE}/census_classC.py"),
            f"{BASE}/fixtures/review/indep_blind_predictions.json.gz": git_sha256(f"{BASE}/fixtures/review/indep_blind_predictions.json.gz"),
            f"{BASE}/fixtures/review/indep_post_unblind_audit.json.gz": git_sha256(f"{BASE}/fixtures/review/indep_post_unblind_audit.json.gz"),
            f"{BASE}/fixtures/review/indep_open_vertices.py.gz": git_sha256(f"{BASE}/fixtures/review/indep_open_vertices.py.gz"),
            f"{BASE}/fixtures/release/v3-moments-third-authors1TeV.json.gz": git_sha256(f"{BASE}/fixtures/release/v3-moments-third-authors1TeV.json.gz"),
            f"{BASE}/fixtures/release/v3-moments-third-archived.json.gz": git_sha256(f"{BASE}/fixtures/release/v3-moments-third-archived.json.gz"),
            "benchmarks/gg-single-heavy-gluon-ghost/fixtures/points.json": git_sha256("benchmarks/gg-single-heavy-gluon-ghost/fixtures/points.json"),
            "benchmarks/gg-factorized-top-current/fixtures/native-five.json.gz": git_sha256("benchmarks/gg-factorized-top-current/fixtures/native-five.json.gz"),
        },
    }

    milestone = {
        "schema": "pp-tth-milestone/gg-closed-higgs-open-top-c32-v2-positive-v3-precision-independent/1",
        "created_utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "role": "independent_focused_review_v2_eps_p1_and_v3_1tev_precision",
        "private_review_subdir_under_W": OUTDIR.name,
        "reviewed_target": {
            "benchmark": "benchmarks/gg-closed-higgs-open-top-nonabelian-vertex",
            "git_commit": PINNED_COMMIT,
            "scope_of_this_review": [
                "Task 1: Independent per-graph establishment/falsification of the eight V2 eps^+1 coefficients (D2835, D2845, D2870, D2878, D3099, D3109, D3134, D3142) at 500 GeV (archived) and 1 TeV (authors1TeV), both signed components, all four (scale, measure) combinations, and per-helicity.",
                "Task 2: Independent full-observable resolution and one-at-a-time isolation of the twelve 1 TeV V3 spin-summed 2Re disagreements between the release and original independent review (orders 0 and +1 in D3387/D3422, D3403/D3417, D3441/D3444), plus V3 controls D3464/D3468 and all eight 500 GeV V3 graphs.",
            ],
        },
        "verdicts": {
            "numerical": "PASS_BOTH_GAPS_CLOSED (All 8 individual V2 eps^+1 graphs at both 500 GeV and 1 TeV, and all 12 discrepant 1 TeV V3 components plus all controls, are independently established to 14-16 digits against the release from strictly blind 50-digit first-principles calculations; the 12 1 TeV V3 disagreements are isolated by one-at-a-time replacement exclusively to unconverged n_gl=32 quadrature in the original reviewer's scalar_C0_V3.)",
            "uncertainty": "PASS_SPIN_SUMMED_WITH_MINOR_PER_HELICITY_ROUNDING_CAVEAT (Zero spin-summed cells exceed release u_conservative or u_signed: max 0.323 u_rel across all V2 cells and 0.341 u_rel across all V3 cells across all 4 (scale, measure) combinations. Our own frozen 30+-digit numerical errors are strictly blind and uninflated. On per-helicity graph_helicities.json.gz at 1 TeV, 36/2048 cells -- all on the conjugate helicity pair +-++ / -+-- 2Re -- reach 1.004-1.081 u_rel (rel diff 5.36e-15..5.73e-15), traced to 0.10 u_rel kinematic p5_closure vs p5_json + mh_pin sensitivity on top of a ~0.985 u_rel binary64 Born/spinor rounding residual; zero archived per-helicity cells exceed 0.23 u_rel. Also documents that the original reviewer's blind quadrature_refinement reported 0.0 for V2 and V3 because it did not vary open-vertex quadrature.)",
            "scope": "BARE_FEYNMAN_GAUGE_HV_CLASS_C_V2_V3_ONLY (Gauge- and polarization-reference-dependent bare Class C V2 and V3 building blocks only; no full Class C replay of V1/V4, no other graph-class subtotal, no counterterms, no IR subtraction, and no physical gauge-invariant combination is claimed or implied.)",
        },
        "blinding_and_prior_exposure": {
            "blind_status": frozen["blind_status"],
            "frozen_blind_utc_start": frozen["created_utc_start"],
            "frozen_blind_utc_end": frozen["created_utc_end"],
            "frozen_blind_predictions_sha256": unblind["frozen_sha256"],
            "frozen_intermediates_sha256": unblind["intermediates_sha256"],
            "prior_exposure": frozen["prior_exposure"],
            "convention_anchor_check_non_class_c": {
                "target": "Class A open-top self-energies (D5249..D5543, disjoint from Class C)",
                "result": "25-digit exact match (rel_diff 6.6e-26..4.1e-25) at both archived and authors1TeV, orders eps^-1..eps^+1, certifying Born, spinors, opposite-beam polarizations, exact SU(3) Gram, closed-top Compton parent, raw/exp measure, and scale transport with zero exposure to Class C targets.",
            },
        },
        "conventions_and_methods": {
            "physics_conventions": frozen["conventions"],
            "closed_higgs_compton_parents": {
                "method_primary": "Exact analytic integration in the linear Feynman parameter u + 1D 96-point Gauss-Legendre in z at 50 working digits through eps^3 (checked against n_gl=120 and dps=65).",
                "method_independent_1": "Direct 2D 48-point Gauss-Legendre over (z, u) for all 5 D-dimensional tensor form factors (c0, c_pp, c_pq, c_qp, c_qq), verifying exact Ward identities (c_qq=0, c0 + c_qp*(pb.qR)=0) to <= 3.5e-50 at every order eps^0..eps^3.",
                "method_independent_2": "Finite-epsilon complex Cauchy-circle Laurent extraction (radius 1e-3, 16 points, n_gl=72).",
                "archived_parents": frozen["events"]["archived"]["parents"],
                "authors1TeV_parents": frozen["events"]["authors1TeV"]["parents"],
            },
            "v2_open_vertex": {
                "method_primary": "Exact (r, w) factorization x1=r*w, x_off=r*(1-w), x_on=1-r yielding closed-form Euler Beta functions and Gauss hypergeometric 2F1(..., z0) with z0 = -M^2/(mt^2 - M^2) in (0, 1), expanded analytically in eps at 50 working digits (checked at dps=65).",
                "method_independent_1": "Direct mpmath.hyp2f1 on complex Cauchy circle (radius 1e-4, 24 points); agrees with primary to <= 9.9e-44 across all 8 kinematic tuples.",
                "method_independent_2": "Explicit endpoint subtraction int_0^1 w^{-1-eps} f(w) dw = -f(0)/eps + int_0^1 w^{-1-eps}[f(w)-f(0)] dw integrated by tanh-sinh quadrature; agrees with primary to <= 2.8e-47 across all 8 kinematic tuples.",
            },
            "v3_open_vertex": {
                "method_primary": "Cheng-Wu delta(1 - x1 - x_off) transformation + exact closed-form integration in the linear parameter u = x_on/(1 + x_on) in terms of elementary functions and dilogarithms Li_2(1 - X/Y) + 1D tanh-sinh quadrature (step h=0.04, checked against h=0.02 and dps=65).",
                "method_independent": "Direct 2D simplex weighted sector decomposition into 4 strictly positive smooth sectors (no Cheng-Wu, no Li_2, no tanh-sinh) integrated by 2D Gauss-Legendre (n=32 and n=48 convergence check); agrees with primary on observables to <= 1e-18..1e-22.",
                "analytic_uv_pole_check": {
                    "archived_max_rel_diff": frozen["events"]["archived"]["controls"]["v3_uv_pole_analytic_max_rel"],
                    "authors1TeV_max_rel_diff": frozen["events"]["authors1TeV"]["controls"]["v3_uv_pole_analytic_max_rel"],
                },
            },
        },
        "task1_v2_eps_p1_results": {
            "spin_summed_coverage_all_scales_measures": unblind["spin_summed_coverage_all_scales_measures"]["V2"],
            "per_helicity_coverage_mt_raw": {
                "archived": unblind["helicity_summary"]["archived"]["V2_128_graph_helicities_4_orders"],
                "authors1TeV": unblind["helicity_summary"]["authors1TeV"]["V2_128_graph_helicities_4_orders"],
            },
            "per_graph_and_subtotal_eps_p1": v2_eps1_table,
            "distinction_frozen_vs_new_precision": {
                "original_reviewer_blind_per_graph": "Used 48-pt GL with z=t^2 in scalar_C0_V2, introducing 2.3e-15..7.7e-14 errors per graph (4.94e-13 on archived V2, 3.97e-14 on 1 TeV V2) while blind quadrature_refinement reported 0.0.",
                "original_reviewer_post_unblind_V2_aggregate": "Patched C0_V2 with tanh-sinh post-unblinding and reported V2 aggregate (agreeing with us to 7.3e-21 at 500 GeV and 8.5e-22 at 1 TeV) and max_graph_rel only, without re-freezing per-graph eps^+1 values.",
                "this_review_genuinely_new_precision": "Strictly blind, cryptographically frozen 50-digit per-graph eps^+1 predictions (u_num ~ 1e-37..1e-36, 30+ verified digits) establishing every individual graph D2835..D3142 and all 16 helicities at both events and all 4 (scale, measure) combinations.",
            },
            "discriminating_controls": {
                "archived": {
                    "sign_opposed_orientation_perturbation": frozen["events"]["archived"]["controls"]["v2_sign_opposed_orientation_perturbation"],
                    "eps3_truncation_control": frozen["events"]["archived"]["controls"]["v2_eps3_truncation_control"],
                    "endpoint_convergence_control_p3mp1": frozen["events"]["archived"]["controls"]["v2_endpoint_convergence_control_p3mp1"],
                    "direct_mu1_vs_exact_transport_max_abs": frozen["events"]["archived"]["controls"]["direct_mu1_vs_exact_transport_max_abs"],
                    "born_ward_max_rel": frozen["events"]["archived"]["controls"]["born_ward_max_rel"],
                },
                "authors1TeV": {
                    "sign_opposed_orientation_perturbation": frozen["events"]["authors1TeV"]["controls"]["v2_sign_opposed_orientation_perturbation"],
                    "eps3_truncation_control": frozen["events"]["authors1TeV"]["controls"]["v2_eps3_truncation_control"],
                    "endpoint_convergence_control_p3mp1": frozen["events"]["authors1TeV"]["controls"]["v2_endpoint_convergence_control_p3mp1"],
                    "direct_mu1_vs_exact_transport_max_abs": frozen["events"]["authors1TeV"]["controls"]["direct_mu1_vs_exact_transport_max_abs"],
                    "born_ward_max_rel": frozen["events"]["authors1TeV"]["controls"]["born_ward_max_rel"],
                },
            },
            "exact_spin_summed_zeros_vs_per_helicity_phases": {
                "explanation": "Both closed-top Compton triangles (mt^2 > mh^2/4, R_b^2 < 0) and open-top V2/V3 triangles (mt^2 > 0, mt^2 - M^2 > 0, -q^2 >= 0) are strictly Euclidean with zero absorptive cuts. Individual helicity amplitudes carry complex phases from external HELAS polarizations and spinors, yielding O(10^-7..10^-9) nonzero per-helicity 2Im values, while conjugate helicity pairs cancel identically in the spin sum so spin-summed 2Im = 0 structurally (residual <= 5e-54 in 50-digit arithmetic, matching release zero rule Z3).",
            },
        },
        "task2_v3_1tev_precision_and_isolation": {
            "spin_summed_coverage_all_scales_measures": unblind["spin_summed_coverage_all_scales_measures"]["V3"],
            "per_helicity_coverage_mt_raw": {
                "archived": unblind["helicity_summary"]["archived"]["V3_128_graph_helicities_4_orders"],
                "authors1TeV": unblind["helicity_summary"]["authors1TeV"]["V3_128_graph_helicities_4_orders"],
            },
            "per_graph_and_subtotal_v3": v3_table,
            "first_discrepant_quantity_isolated": {
                "quantity": "scalar_C0_V3 in original reviewer's indep_open_vertices.py:478 (hardcoded 32-point Gauss-Legendre with a^6 substitution on Sector B1/B2)",
                "mechanism": "At 1 TeV, the three discrepant pairs have large kinematic ratios |M^2|/mt^2 and |R^2|/mt^2 (D3441/D3444: 14.1 & 18.1; D3387/D3422: 10.7 & 7.0; D3403/D3417: 9.1 & 18.1), placing complex poles of 1/D_hat close to [0, 1] where n_gl=32 fails to converge (rel error 1.35e-11..3.01e-10 at eps^0 and 8.05e-11..1.67e-9 at eps^1), which PV reduction propagates to 8.34e-20..4.043e-18 GeV^-2 (20.2..20481 u_rel). The 1 TeV control pair D3464/D3468 (|M^2|/mt^2 = 1.4) and all four 500 GeV pairs had <= 6e-15 rel error at n_gl=32, explaining why they agreed. Original reviewer blind quadrature_refinement reported 0.0 for V3 because it only varied closed-box quadrature.",
                "closed_parent_max_rel_diff_orig_vs_ours": iso["closed_parent_max_rel_diff_orig_vs_ours"],
                "one_at_a_time_replacement_1TeV_mt_raw": iso["one_at_a_time_replacement_1TeV_mt_raw"],
            },
            "release_third_method_moment_audit_and_shared_inputs": {
                "moment_0_0_comparison": unblind["v3_moment_audit"],
                "shared_inputs_quantified": {
                    "replaced_in_release_v3third": "Only V3 scalar vertex moments I1[i,j], I0 (orders 0..2 at mu=1) computed by v3_moments_check.py (2D tanh-sinh, dps=25, achieving rel 3.1e-15..2.8e-14 on (0,0)|0..1 and 1.3e-13 on (0,0)|2 vs our 50-digit Cheng-Wu which matches the producer's moments to 2.4e-23..4.1e-22).",
                    "shared_between_release_and_v3third_replay": [
                        "Producer assembly driver run_c.py (SHA-256 c8ccaf6fc8d5a49ff0aa29178530e8fd7be42c54a8fef10e1106e04d75024e28)",
                        "Producer frozen atoms_cache/authors1TeV-mt.json (all closed-top parent form factors F, Born/colour contractions BC, external spinors/polarizations, tree propagators, and V1/V2/V4 integrals)",
                        "Producer open-vertex numerator assembly vertex_c.py",
                    ],
                    "shared_in_this_independent_review": "ZERO producer or prior-reviewer code or caches; only the pinned public phase-space point fixture (points.json) and pinned native route census (native-five.json.gz).",
                },
            },
            "classification_of_differences": {
                "diagnostic_differences": [
                    "Spin-summed release vs our 50-digit values: 4.1e-24..3.1e-21 GeV^-2 (<= 0.341 u_rel across all V2 and V3 cells, all 4 scale/measure combinations), consistent with binary64 assembly rounding and p5_closure vs p5_json / mh_pin kinematic convention sensitivity.",
                    "Per-helicity 1 TeV +-++ / -+-- 2Re (36/2048 cells at 1.004..1.081 u_rel, rel diff 5.36e-15..5.73e-15): switching our input from (p5_closure, mh_kin) to (p5_json, mh_pin) reduces D2870 +-++ eps^+1 from 1.0813 u_rel to 0.9855 u_rel, isolating 0.096 u_rel kinematic-convention shift on top of ~0.985 u_rel binary64 Born/spinor rounding.",
                ],
                "validated_error_sources": [
                    "Original reviewer's blind V2 C0_V2 (z=t^2 with GL-48): 2.3e-15..7.7e-14 GeV^-2 per-graph error at eps^+1, unmonitored by blind quadrature_refinement (reported 0.0).",
                    "Original reviewer's V3 scalar_C0_V3 (hardcoded GL-32 with a^6 on Sector B1/B2): 8.34e-20..4.043e-18 GeV^-2 error on the 12 discrepant 1 TeV V3 components (20.2..20481 u_rel), collapsing to <= 0.402 u_rel upon replacing scalar_C0_V3 alone or increasing n_gl to 64.",
                ],
                "genuine_discrepancies_against_release": [],
            },
            "helicity_1TeV_pmpp_diagnostic": iso["helicity_1TeV_pmpp_diagnostic"],
        },
        "objections": [
            {
                "id": "OBJ-V2V3-1",
                "severity": "minor_documentation_and_calibration",
                "summary": "At 1 TeV, 36 of 2048 per-helicity cells in graph_helicities.json.gz (all on the conjugate helicity pair +-++ / -+-- 2Re: 28 in V2, 8 in V3) sit at 1.004..1.081 u_rel against 50-digit p5_closure evaluation (dropping to 0.985 u_rel under p5_json + mh_pin). Spin-summed coverage is 100% clean (max 0.341 u_rel). Documenting exact p5/mh input convention and adding a small (~10%) margin to the per-helicity binary64 Born rounding floor at 1 TeV resolves this completely.",
                "blocking_spin_summed_release": False,
            }
        ],
        "reproducible_out_of_tree_replay": {
            "worker_and_thread_policy": "Single-threaded (OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1), python -B, no agents/cluster/public edits.",
            "commands_from_private_subdir": [
                "OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 <PYTHON> -B indep_freeze_blind.py --event both",
                "OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 <PYTHON> -B indep_unblind_audit.py",
                "OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 <PYTHON> -B indep_v3_isolation.py",
                "OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 <PYTHON> -B replay_verify.py",
            ],
            "real_timings_seconds": {
                "blind_freeze_archived": frozen["events"]["archived"]["timings_seconds"]["event_total_seconds"],
                "blind_freeze_authors1TeV": frozen["events"]["authors1TeV"]["timings_seconds"]["event_total_seconds"],
                "blind_freeze_total_wall": frozen["wall_seconds"],
                "unblind_compare_core": 3.89,
                "v3_one_at_a_time_isolation_R0_to_R5": iso["elapsed_seconds"],
            },
            "runtime_environment": {
                "python_version": platform.python_version(),
                "mpmath_version": frozen["environment"]["mpmath_version"],
                "working_dps_nominal": 50,
                "working_dps_check": 65,
            },
        },
        "pins": {
            "public_git_objects": git_pins,
            "private_artifacts_sha256": priv_hashes,
        },
    }

    text = json.dumps(milestone, indent=2, sort_keys=True) + "\n"

    import re
    # Strict token/path/hostname/viewer hygiene check!
    forbidden_substrings = [
        "/shared/",
        "/home/",
        "<USER>",
        socket.gethostname().lower(),
        "secret",
        "token",
        "password",
        "apikey",
    ]
    low = text.lower()
    hits = [f for f in forbidden_substrings if f and f in low]
    if re.search(r"\bviewer\b", low):
        hits.append("word:viewer")
    assert not hits, f"Forbidden strings found in milestone JSON: {hits}"

    MILESTONE_PATH.write_text(text, encoding="utf-8")
    m_sha = hashlib.sha256(text.encode("utf-8")).hexdigest()
    print(f"Wrote token-free milestone: {MILESTONE_PATH.name} ({len(text)} bytes, sha256={m_sha})")


if __name__ == "__main__":
    main()
