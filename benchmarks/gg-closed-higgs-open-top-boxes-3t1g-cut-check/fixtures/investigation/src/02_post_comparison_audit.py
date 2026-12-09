#!/usr/bin/env python3
"""
Step 2 (POST-COMPARISON): Compare the SHA-256 frozen independent high-precision 3t1g anchor
(results/independent_3t1g_frozen.json) against:
  1. Public release ae36ad8202b19c601d31946b49149e01ccf12c89 (PV / OneLOop / COLLIER)
  2. First independent review e80221ecf777e3fa7891a7699f43c5f920a8bebe9b4fa6b90f08c79c710725b3
  3. Coordinator spot-check 64869a0f5b25eb37f4b7f38923d484b69bba9ffb2bf393200b416d41a99e60b0

Isolates numerator extraction, closed triangle F0/F1, open-box J_{-1}/J_0, phase/normalization,
phase-space fixture chart sensitivity, and original-vs-fixed integrator failure mechanisms.
"""
import datetime
import hashlib
import importlib.util
import json
import math
import os
import pathlib
import subprocess
import sys
import time

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"

import mpmath as mp
import numpy as np

mp.mp.dps = 50

REPO = pathlib.Path("<REPO>")
W = REPO / "checks/native-campaign/post-maintenance-20261209T0909Z"
E = W / "gg-closed-higgs-open-top-boxes-3t1g-cut-refinement-<TOKEN>"
R_OLD = W / "gg-closed-higgs-open-top-boxes-24-independent-<TOKEN>"

PAIRS_3T1G = [
    ("D4813", "D4836", "g1H", 1),
    ("D4819", "D4842", "g1H", 2),
    ("D4794", "D4838", "g2H", 1),
    ("D4800", "D4846", "g2H", 2),
]


def sha256_file(path):
    return hashlib.sha256(pathlib.Path(path).read_bytes()).hexdigest()


def git_json(commit, relpath):
    out = subprocess.check_output(["git", "-C", str(REPO), "show", f"{commit}:{relpath}"])
    return json.loads(out)


def parse_cpx_mp(pair):
    return mp.mpc(mp.mpf(str(pair[0])), mp.mpf(str(pair[1])))


def compare_vs_anchor(z_ext, z_new, sigma_ext_re, sigma_ext_im, sigma_new_re, sigma_new_im, chart_bound_re, chart_bound_im, cell_solved):
    """Apply pre-frozen comparison metrics and verdict rules (Delta = z_ext - z_new)."""
    dre = z_ext.real - z_new.real
    dim = z_ext.imag - z_new.imag
    dcpx = z_ext - z_new
    denom_cpx = abs(z_new)
    denom_re = abs(z_new.real)
    denom_im = abs(z_new.imag)
    rel_cpx = float(abs(dcpx) / denom_cpx)
    rel_re = float(abs(dre) / denom_re)
    rel_im = float(abs(dim) / denom_im)

    comb_quad_re = math.sqrt(float(sigma_new_re)**2 + float(sigma_ext_re)**2)
    comb_quad_im = math.sqrt(float(sigma_new_im)**2 + float(sigma_ext_im)**2)
    comb_quad_cpx = math.sqrt(comb_quad_re**2 + comb_quad_im**2)
    comb_lin_re = float(sigma_new_re) + float(sigma_ext_re)
    comb_lin_im = float(sigma_new_im) + float(sigma_ext_im)

    pull_re = float(abs(dre)) / comb_quad_re if comb_quad_re > 0 else float("inf")
    pull_im = float(abs(dim)) / comb_quad_im if comb_quad_im > 0 else float("inf")
    pull_cpx = float(abs(dcpx)) / comb_quad_cpx if comb_quad_cpx > 0 else float("inf")

    if not cell_solved:
        verdict = "UNRESOLVED"
    elif (float(abs(dre)) <= 3.0 * comb_quad_re and float(abs(dim)) <= 3.0 * comb_quad_im and rel_cpx < 1e-8):
        verdict = "CONFIRMED_WITHIN_BUDGET"
    elif (float(abs(dre)) <= max(3.0 * comb_quad_re, 1.5 * float(chart_bound_re))
          and float(abs(dim)) <= max(3.0 * comb_quad_im, 1.5 * float(chart_bound_im))
          and rel_cpx < 1e-8):
        verdict = "CHART_LIMITED_AGREEMENT"
    elif (float(abs(dre)) > 5.0 * (comb_lin_re + float(chart_bound_re))
          or float(abs(dim)) > 5.0 * (comb_lin_im + float(chart_bound_im))):
        verdict = "DISAGREES_BEYOND_BUDGET"
    else:
        verdict = "TENSION_OR_INTERMEDIATE"

    return {
        "signed_delta_ext_minus_new": [float(dre), float(dim)],
        "abs_delta_complex": float(abs(dcpx)),
        "abs_delta_componentwise": [float(abs(dre)), float(abs(dim))],
        "denominators_from_new_anchor": {
            "abs_Z_new": float(denom_cpx),
            "abs_2Re_new": float(denom_re),
            "abs_2Im_new": float(denom_im),
        },
        "rel_complex": rel_cpx,
        "rel_2Re": rel_re,
        "rel_2Im": rel_im,
        "sigma_ext_componentwise": [float(sigma_ext_re), float(sigma_ext_im)],
        "sigma_new_componentwise": [float(sigma_new_re), float(sigma_new_im)],
        "combined_quad_sigma": [comb_quad_re, comb_quad_im],
        "pull_sigma_quad": {"2Re": pull_re, "2Im": pull_im, "complex": pull_cpx},
        "chart_sensitivity_bound": [float(chart_bound_re), float(chart_bound_im)],
        "verdict": verdict,
    }


def diagnose_original_integrator_mechanisms(ind_frozen):
    """
    Quantify the exact original-vs-fixed mechanism on D4813, D4819, D4794, D4800 at 1 TeV
    (and D4813, D4819 at 500 GeV):
      1. Mechanism 1: last-node w -> 0 catastrophic cancellation in int_um_inv_quad_01 (1/c2^3 ~ 1/w^6)
         amplifying float64 finite-difference noise in p3_!
      2. Mechanism 2: residual algebraic O(N^-3) pinch error from p=3 clustering at wb_crit (leaving x^{1/2} cusp)!
      3. Accidental same-sign cancellation at D4813 N=88 vs N=112 masking the 1.055e-14 error as 1.635e-15!
      4. Numerator extraction isolation: exact algebraic vs float64 scaled (step=mt) vs unscaled (step=1).
    """
    sys.path.insert(0, str(R_OLD / "blind"))
    import box_integrator as bi
    spec3 = importlib.util.spec_from_file_location("b03", str(R_OLD / "blind/03_independent_boxes24.py"))
    b03 = importlib.util.module_from_spec(spec3); spec3.loader.exec_module(b03)
    spec4 = importlib.util.spec_from_file_location("b04", str(R_OLD / "scripts/04_full_audit.py"))
    b04 = importlib.util.module_from_spec(spec4); spec4.loader.exec_module(b04)

    pt1k = json.loads((REPO / "checks/native-campaign/single-heavy-factorised-top-current-20261209/results/point-authors-1TeV.json").read_text())
    F_old = json.loads((R_OLD / "blind/step2_closed_top_triangle.json").read_text())
    p1, p2, p3, p4, p5 = [np.array(v, dtype=np.float64) for v in pt1k["momenta_GeV"]]
    mt = float(pt1k["mt_GeV"]); mt2 = mt * mt

    diag = {"authors1TeV": {}}
    for idx_pair in (8, 9, 10, 11):
        pair = b03.PAIRS_12[idx_pair]
        gid = pair["ids"][0]
        S_eval, r1, r2, r3, r4, phase, kind, params = b03.build_box_spec(pair, p1, p2, p3, p4, p5, mt, p2, p1)
        c0_s, c1_s, c2_s, c3_s = b04.extract_poly3_4d_scaled(S_eval, mt)
        c0_1, c1_1, c2_1, c3_1 = b03.extract_poly3_4d(S_eval)
        A0_fn, B2_fn = b03.make_A0_B2_fns(c0_s, c1_s, c2_s, c3_s, r1, r2, r3, r4)
        mt2_, s_tt, c24, neg_pv1, neg_pv2 = params
        F_mt = np.array(F_old["authors-1TeV"][pair["placement"]]["scales"]["mt"]["F_raw_float"][:3], dtype=np.complex128)
        fac = 2.0 * phase * F_mt[0] / (16.0 * math.pi**2)

        # Anchor from our frozen high-precision result
        anchor_M0 = parse_cpx_mp(ind_frozen["events"]["authors1TeV"]["pairs"][gid]["anchor_raw_mu_mt"]["M_0"])

        # Compare numerator polynomial extraction: step=mt vs step=1 at test vector
        lt = np.array([0.73, -1.19, 0.41, -0.87]) * mt
        def eval_p(c0_, c1_, c2_, c3_, v):
            return c0_ + np.einsum("a,a->", c1_, v) + np.einsum("ab,a,b->", c2_, v, v) + np.einsum("abc,a,b,c->", c3_, v, v, v)
        ex_v = S_eval(lt)
        rel_stepmt = float(abs(eval_p(c0_s, c1_s, c2_s, c3_s, lt) - ex_v) / abs(ex_v))
        rel_step1 = float(abs(eval_p(c0_1, c1_1, c2_1, c3_1, lt) - ex_v) / abs(ex_v))

        # Exact closed-form wb_crit and wb_ext
        neg_q2 = neg_pv1 + neg_pv2
        wb_crit_exact = math.sqrt(s_tt) * (math.sqrt(s_tt) - 2.0 * mt) / (s_tt + neg_q2)
        wb_ext_exact = math.sqrt(s_tt) * (math.sqrt(s_tt) + 2.0 * mt) / (s_tt + neg_q2)

        # Replay original integrate_3t1g and isolate last-node corruption across N=64, 88, 112, 144, 176
        def q_coeffs(w):
            return (mt2_ + w*(1.0-w)*neg_pv2, w*(1.0-w)*(neg_pv1-neg_pv2) - w*w*s_tt, w*w*s_tt)
        def disc_fn(w):
            cc0, cc1, cc2 = q_coeffs(w); return cc1*cc1 - 4.0*cc0*cc2
        ws_scan = np.linspace(1e-6, 1.0, 2000)
        ds_scan = np.array([disc_fn(w) for w in ws_scan])
        idx_neg = np.where(ds_scan <= 0)[0]
        lo = ws_scan[idx_neg[-1]]; hi = ws_scan[min(idx_neg[-1]+1, len(ws_scan)-1)]
        for _ in range(60):
            mid = 0.5*(lo+hi)
            if disc_fn(mid) <= 0: lo = mid
            else: hi = mid
        wb_crit_old = 1.0 - 0.5*(lo+hi)

        a0_const = A0_fn(np.zeros(1), np.zeros(1), np.zeros(1), np.ones(1))[0]
        u4_pts = np.array([0.0, 1/3, 2/3, 1.0], dtype=np.complex128)

        runs = {}
        for nq in (64, 88, 112, 144, 176):
            I_old = bi.integrate_3t1g(mt2_, s_tt, c24, neg_pv1, neg_pv2, mt2_, A0_fn, B2_fn, n_quad=nq, eta=1.0)
            M_old = bi.mul_laurent_taylor(2.0 * phase * I_old, F_mt)[2]

            x, wx = bi.gl01(nq)
            frac, dfrac = bi.cluster01(x, 3.0)
            wb_arr = wb_crit_old + (1.0 - wb_crit_old) * frac
            dwb_arr = (1.0 - wb_crit_old) * dfrac
            # Last node i=nq-1
            wb = wb_arr[-1]; w = 1.0 - wb; wt = wx[-1] * dwb_arr[-1]
            cc0, cc1, cc2 = q_coeffs(w)
            Im = bi.int_um_inv_quad_01(cc0, cc1, cc2)
            sa = A0_fn(w * u4_pts, np.full(4, wb), w * (1.0 - u4_pts), np.zeros(4)) - a0_const
            p0, p1_, p2_, p3_ = bi.poly_coeffs_deg3(sa)
            tp_last = fac * wt * w * (p0 * Im[0] + p1_ * Im[1] + p2_ * Im[2] + p3_ * Im[3]) / (c24 * wb)
            # True residual after subtracting just that ONE corrupted node!
            err_total_re = float(M_old.real - float(anchor_M0.real))
            err_total_im = float(M_old.imag - float(anchor_M0.imag))
            err_minus_last_re = float(err_total_re - tp_last.real)
            runs[f"N{nq}"] = {
                "M0_old": [float(M_old.real), float(M_old.imag)],
                "err_old_minus_anchor": [err_total_re, err_total_im],
                "rel_err_old_vs_anchor": float(abs(complex(err_total_re, err_total_im)) / float(abs(anchor_M0))),
                "last_node_w": float(w),
                "last_node_c2": float(cc2),
                "last_node_Im3_corrupted": float(Im[3].real),
                "last_node_Im3_true_approx": float(1.0 / (4.0 * mt2_)),
                "last_node_tp_contribution_2Re": float(tp_last.real),
                "residual_2Re_after_removing_last_node": err_minus_last_re,
            }

        diag["authors1TeV"][gid] = {
            "wb_crit_exact": wb_crit_exact,
            "wb_crit_old_bisect": wb_crit_old,
            "wb_crit_bisect_error": wb_crit_old - wb_crit_exact,
            "wb_ext_exact": wb_ext_exact,
            "has_exterior_disc_zero_in_01": bool(wb_ext_exact < 1.0),
            "numerator_poly3_test_rel_err": {"step_mt_float64": rel_stepmt, "step_1_float64": rel_step1},
            "runs": runs,
        }
    return diag


def main():
    t0 = time.time()
    # 1. Verify pre-comparison frozen digests!
    proto_sha = sha256_file(E / "protocol/pre_comparison_protocol.json")
    frozen_sha = sha256_file(E / "results/independent_3t1g_frozen.json")
    expected_proto_sha = (E / "protocol/pre_comparison_protocol.sha256").read_text().split()[0]
    expected_frozen_sha = (E / "results/independent_3t1g_frozen.sha256").read_text().split()[0]
    assert proto_sha == expected_proto_sha, "Protocol SHA mismatch!"
    assert frozen_sha == expected_frozen_sha, "Frozen predictions SHA mismatch!"

    # Verify immutable external pins!
    pins = {
        "release_milestone": (W / "milestones/gg-closed-higgs-open-top-boxes-24-release.json", "073ee913fd82508d5f557d82d0da59360ecd959414d658af3eba6f71df197431"),
        "independent_milestone": (W / "milestones/gg-closed-higgs-open-top-boxes-24-independent.json", "e80221ecf777e3fa7891a7699f43c5f920a8bebe9b4fa6b90f08c79c710725b3"),
        "producer_milestone": (W / "milestones/gg-closed-higgs-open-top-boxes-24.json", "1376bac921713f8eec5d275d7f199db27dacee1f42421044f0c8f6457b3bea05"),
        "coordinator_spotcheck": (W / "coordinator-class-d-24-scaled-contour-spotcheck.json", "64869a0f5b25eb37f4b7f38923d484b69bba9ffb2bf393200b416d41a99e60b0"),
    }
    for k, (pth, exp) in pins.items():
        got = sha256_file(pth)
        assert got == exp, f"Pin mismatch for {k}: {got} != {exp}"

    ind_frozen = json.loads((E / "results/independent_3t1g_frozen.json").read_text())
    pub_res = git_json("ae36ad8202b19c601d31946b49149e01ccf12c89", "benchmarks/gg-closed-higgs-open-top-boxes/results.json")
    old_audit = json.loads((R_OLD / "results/full_audit.json").read_text())
    old_step2 = json.loads((R_OLD / "blind/step2_closed_top_triangle.json").read_text())
    old_blind = json.loads((R_OLD / "blind/frozen_predictions.json").read_text())
    prod_stepmt = json.loads((R_OLD / "results/producer_step1_vs_stepmt.json").read_text())

    # Inspect pub_res structure
    # pub_res["points"][ev]["graphs"][gid] and ["families"]["3t1g"] (let's check keys flexibly!)
    print("pub_res top keys:", list(pub_res.keys()))
    print("pub_res events keys:", list(pub_res["events"].keys()))

    comparisons = {}
    for ev_name, old_ev_key in [("authors1TeV", "authors-1TeV"), ("archived", "archived-500GeV")]:
        ev_new = ind_frozen["events"][ev_name]
        ev_pub = pub_res["events"][ev_name]
        ev_old_scaled = old_audit["independent_scaled_vs_producer"][ev_name]["per_pair"]
        ev_old_blind = old_blind["events"][old_ev_key]["gauges"]["opposite_beam"]["per_graph_mt_raw"]

        # Closed-top triangle F0, F1 comparison against old_step2
        tri_cmp = {}
        for pl_name in ("g1H", "g2H"):
            F0_new = mp.mpf(ev_new["closed_top_triangles"][pl_name]["F0_mt"])
            F1_new = mp.mpf(ev_new["closed_top_triangles"][pl_name]["F1_mt"])
            F0_old = mp.mpf(old_step2[old_ev_key][pl_name]["scales"]["mt"]["F_raw"][0])
            F1_old = mp.mpf(old_step2[old_ev_key][pl_name]["scales"]["mt"]["F_raw"][1])
            tri_cmp[pl_name] = {
                "F0_rel_diff_new_vs_old_step2": float(abs(F0_new - F0_old) / abs(F0_new)),
                "F1_rel_diff_new_vs_old_step2": float(abs(F1_new - F1_old) / abs(F1_new)),
            }

        per_graph_cmp = {}
        for gid, partner, pl_name, ord_ in PAIRS_3T1G:
            pr_new = ev_new["pairs"][gid]
            strict_all_gates = (pr_new["status"] == "SOLVED_HIGH_PRECISION")
            # Physics-qualified solved: sigma_math_rel < 1e-10 AND all physical/cross-method/cutkosky/analytic controls pass
            solved = (
                pr_new["uncertainty_budget_raw_mu_mt_eps0"]["sigma_math_rel"] < 1e-10
                and pr_new["gates"]["method_B_vs_A_lt_1e-20"]
                and pr_new["gates"]["cutkosky_2Im_lt_1e-10"]
                and pr_new["gates"]["analytic_eps_m1_lt_1e-25"]
                and pr_new["gates"]["furry_lt_1e-30"]
                and pr_new["gates"]["evanescent_lt_1e-25"]
            )
            M0_new = parse_cpx_mp(pr_new["anchor_raw_mu_mt"]["M_0"])
            Mm1_new = parse_cpx_mp(pr_new["anchor_raw_mu_mt"]["M_m1"])
            sig_new_re, sig_new_im = pr_new["uncertainty_budget_raw_mu_mt_eps0"]["sigma_math_total_componentwise"]

            # Chart sensitivity bound (max over p5_conserved, decimal_parse, and mt175_exact if present)
            ch = pr_new["chart_sensitivity"]
            chart_re = max(
                abs(ch["p5_conserved_vs_primary"]["signed_delta_p5c_minus_prim"][0]),
                abs(ch["decimal_parse_vs_binary64"]["signed_delta_dec_minus_prim"][0]),
                abs(ch["mt175_exact_vs_fixture"]["signed_delta_mt175_minus_prim"][0]) if "mt175_exact_vs_fixture" in ch else 0.0,
            )
            chart_im = max(
                abs(ch["p5_conserved_vs_primary"]["signed_delta_p5c_minus_prim"][1]),
                abs(ch["decimal_parse_vs_binary64"]["signed_delta_dec_minus_prim"][1]),
                abs(ch["mt175_exact_vs_fixture"]["signed_delta_mt175_minus_prim"][1]) if "mt175_exact_vs_fixture" in ch else 0.0,
            )

            # Extract release values for BOTH gid and partner (check Furry equality in release too!)
            for g in (gid, partner):
                g_pub_vals = ev_pub["graphs"][g]["values"]["raw_mu_mt"]
                g_pub_allow = ev_pub["graphs"][g]["allowance"]["raw_mu_mt"]
                pub_M0 = mp.mpc(mp.mpf(repr(g_pub_vals["2Re"][2])), mp.mpf(repr(g_pub_vals["2Im"][2])))
                pub_Mm1 = mp.mpc(mp.mpf(repr(g_pub_vals["2Re"][1])), mp.mpf(repr(g_pub_vals["2Im"][1])))
                pub_allow_re = g_pub_allow["2Re"][2]
                pub_allow_im = g_pub_allow["2Im"][2]

                # Also compare across all 4 (scale, measure) in release!
                pub_all_sm = {}
                for sm in ("raw_mu_mt", "exp_mu_mt", "raw_mu2_1", "exp_mu2_1"):
                    gp = ev_pub["graphs"][g]["values"][sm]
                    z_p0 = mp.mpc(mp.mpf(repr(gp["2Re"][2])), mp.mpf(repr(gp["2Im"][2])))
                    z_n0 = parse_cpx_mp(pr_new["scales_and_measures"][sm]["eps0"])
                    z_pm1 = mp.mpc(mp.mpf(repr(gp["2Re"][1])), mp.mpf(repr(gp["2Im"][1])))
                    z_nm1 = parse_cpx_mp(pr_new["scales_and_measures"][sm]["eps-1"])
                    pub_all_sm[sm] = {
                        "eps0_signed_pub_minus_new": [float(z_p0.real - z_n0.real), float(z_p0.imag - z_n0.imag)],
                        "eps0_rel_complex": float(abs(z_p0 - z_n0) / abs(z_n0)),
                        "eps0_rel_2Re": float(abs(z_p0.real - z_n0.real) / abs(z_n0.real)),
                        "eps0_rel_2Im": float(abs(z_p0.imag - z_n0.imag) / abs(z_n0.imag)),
                        "eps-1_rel_complex": float(abs(z_pm1 - z_nm1) / abs(z_nm1)),
                    }

                # First independent review (scaled step=mt, N=112 vs N=88)
                old_sc = ev_old_scaled[gid]
                old_M0 = mp.mpc(mp.mpf(repr(old_sc["ind_raw_mt_2Re"][2])), mp.mpf(repr(old_sc["ind_raw_mt_2Im"][2])))
                old_err0 = old_sc["ind_quad_err"][2]

                # First independent review blind (unscaled step=1, N=96 vs N=80)
                old_bl = ev_old_blind[g]
                old_bl_M0 = mp.mpc(mp.mpf(repr(old_bl["raw_mt_2Re"][2])), mp.mpf(repr(old_bl["raw_mt_2Im"][2])))

                # Producer scaled step=mt (if rep gid)
                prod_sm_cmp = None
                if gid in prod_stepmt[ev_name]["reps"]:
                    psm_raw = prod_stepmt[ev_name]["reps"][gid]["scaled_mt_raw"]["0"]
                    psm_M0 = mp.mpc(mp.mpf(repr(psm_raw[0])), mp.mpf(repr(psm_raw[1])))
                    prod_sm_cmp = {
                        "prod_stepmt_M0": [float(psm_M0.real), float(psm_M0.imag)],
                        "signed_prod_stepmt_minus_new": [float(psm_M0.real - M0_new.real), float(psm_M0.imag - M0_new.imag)],
                        "rel_complex": float(abs(psm_M0 - M0_new) / abs(M0_new)),
                        "rel_2Re": float(abs(psm_M0.real - M0_new.real) / abs(M0_new.real)),
                        "rel_2Im": float(abs(psm_M0.imag - M0_new.imag) / abs(M0_new.imag)),
                    }

                # Also compare release directly against our p5_conserved chart! (Since producer uses p5 = p1+p2-p3-p4!)
                M0_p5c = parse_cpx_mp(ch["p5_conserved_vs_primary"]["M_0_p5_conserved"])
                pub_vs_p5c = {
                    "signed_pub_minus_new_p5c": [float(pub_M0.real - M0_p5c.real), float(pub_M0.imag - M0_p5c.imag)],
                    "rel_complex": float(abs(pub_M0 - M0_p5c) / abs(M0_p5c)),
                    "rel_2Re": float(abs(pub_M0.real - M0_p5c.real) / abs(M0_p5c.real)),
                    "rel_2Im": float(abs(pub_M0.imag - M0_p5c.imag) / abs(M0_p5c.imag)),
                }

                per_graph_cmp[g] = {
                    "partner": partner if g == gid else gid,
                    "placement": pl_name,
                    "ord": ord_,
                    "strict_frozen_all_gates_passed": strict_all_gates,
                    "physics_qualified_solved_lt_1e-10": solved,
                    "new_anchor_raw_mu_mt_eps0": pr_new["anchor_raw_mu_mt"]["M_0"],
                    "release_raw_mu_mt_eps0": [float(pub_M0.real), float(pub_M0.imag)],
                    "old_review_scaled_raw_mu_mt_eps0": [float(old_M0.real), float(old_M0.imag)],
                    "old_review_blind_raw_mu_mt_eps0": [float(old_bl_M0.real), float(old_bl_M0.imag)],
                    "vs_release_raw_mu_mt_eps0": compare_vs_anchor(
                        pub_M0, M0_new, pub_allow_re, pub_allow_im, sig_new_re, sig_new_im, chart_re, chart_im, solved
                    ),
                    "vs_release_on_p5_conserved_chart": pub_vs_p5c,
                    "vs_release_raw_mu_mt_eps-1_rel_complex": float(abs(pub_Mm1 - Mm1_new) / abs(Mm1_new)),
                    "vs_release_all_4_scales_measures": pub_all_sm,
                    "vs_old_review_scaled_raw_mu_mt_eps0": compare_vs_anchor(
                        old_M0, M0_new, old_err0, old_err0, sig_new_re, sig_new_im, 0.0, 0.0, solved
                    ),
                    "vs_old_review_blind_rel_complex": float(abs(old_bl_M0 - M0_new) / abs(M0_new)),
                    "vs_producer_stepmt_rep": prod_sm_cmp,
                    "historical_release_minus_old_review_scaled": [
                        float(pub_M0.real - old_M0.real),
                        float(pub_M0.imag - old_M0.imag),
                    ],
                }

        # Compare 8-graph 3t1g sum across all 4 (scale, measure)
        sum_cmp = {}
        for sm in ("raw_mu_mt", "exp_mu_mt", "raw_mu2_1", "exp_mu2_1"):
            sp = ev_pub["subsets"]["3t1g"]["values"][sm]
            sa = ev_pub["subsets"]["3t1g"]["allowance"][sm]
            z_p0 = mp.mpc(mp.mpf(repr(sp["2Re"][2])), mp.mpf(repr(sp["2Im"][2])))
            z_n0 = parse_cpx_mp(ev_new["sum_all_8_3t1g"]["scales_and_measures"][sm]["eps0"])
            sum_cmp[sm] = {
                "release_3t1g_sum_eps0": [float(z_p0.real), float(z_p0.imag)],
                "new_3t1g_sum_eps0": [float(z_n0.real), float(z_n0.imag)],
                "signed_release_minus_new": [float(z_p0.real - z_n0.real), float(z_p0.imag - z_n0.imag)],
                "rel_complex": float(abs(z_p0 - z_n0) / abs(z_n0)),
                "rel_2Re": float(abs(z_p0.real - z_n0.real) / abs(z_n0.real)),
                "rel_2Im": float(abs(z_p0.imag - z_n0.imag) / abs(z_n0.imag)),
                "release_allowance": [sa["2Re"][2], sa["2Im"][2]],
            }

        comparisons[ev_name] = {
            "closed_top_triangle_vs_old_step2": tri_cmp,
            "per_graph_all_8": per_graph_cmp,
            "sum_all_8_3t1g_vs_release": sum_cmp,
        }

        print(f"\n=== POST-COMPARISON SUMMARY: {ev_name} (raw mu=mt, eps^0) ===")
        for gid, partner, pl_name, ord_ in PAIRS_3T1G:
            c_rel = per_graph_cmp[gid]["vs_release_raw_mu_mt_eps0"]
            c_p5c = per_graph_cmp[gid]["vs_release_on_p5_conserved_chart"]
            c_old = per_graph_cmp[gid]["vs_old_review_scaled_raw_mu_mt_eps0"]
            print(f"  {gid}/{partner}:")
            print(f"    vs RELEASE (prim): d=({c_rel['signed_delta_ext_minus_new'][0]:+.3e}, {c_rel['signed_delta_ext_minus_new'][1]:+.3e}) "
                  f"rel={c_rel['rel_complex']:.3e} (2Re:{c_rel['rel_2Re']:.2e}, 2Im:{c_rel['rel_2Im']:.2e}) verdict={c_rel['verdict']}")
            print(f"    vs RELEASE (p5_c): d=({c_p5c['signed_pub_minus_new_p5c'][0]:+.3e}, {c_p5c['signed_pub_minus_new_p5c'][1]:+.3e}) "
                  f"rel={c_p5c['rel_complex']:.3e}")
            print(f"    vs OLD_REV (N112): d=({c_old['signed_delta_ext_minus_new'][0]:+.3e}, {c_old['signed_delta_ext_minus_new'][1]:+.3e}) "
                  f"rel={c_old['rel_complex']:.3e} pull_cpx={c_old['pull_sigma_quad']['complex']:.2f}x verdict={c_old['verdict']}")

    # Run original-vs-fixed mechanism diagnostics
    mech_diag = diagnose_original_integrator_mechanisms(ind_frozen)

    post_utc = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    out = {
        "schema": "pp_tth/class-d-3t1g-cut-refinement-post-comparison/1",
        "post_comparison_utc": post_utc,
        "pre_comparison_freeze_utc": ind_frozen["frozen_utc"],
        "pre_comparison_protocol_sha256": proto_sha,
        "pre_comparison_independent_frozen_sha256": frozen_sha,
        "immutable_input_pins_verified": {k: exp for k, (_, exp) in pins.items()},
        "comparisons": comparisons,
        "original_vs_fixed_mechanism_diagnostics": mech_diag,
        "wall_s": round(time.time() - t0, 3),
    }

    out_path = E / "results/post_comparison_audit.json"
    txt = json.dumps(out, indent=2) + "\n"
    out_path.write_text(txt)
    sha = hashlib.sha256(txt.encode("utf-8")).hexdigest()
    (E / "results/post_comparison_audit.sha256").write_text(f"{sha}  post_comparison_audit.json\n")
    print(f"\n=== POST-COMPARISON AUDIT SAVED at {post_utc} ({out['wall_s']}s) ===")
    print(f"SHA-256: {sha}")


if __name__ == "__main__":
    main()
