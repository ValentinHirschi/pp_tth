#!/usr/bin/env python3
"""Build results.json of the 3t1g cut check from the shipped fixtures (Python >= 3.10, standard library only).

    python -B build.py --out FILE      # FILE must not exist; verify.py rebuilds into memory and compares bitwise

All arithmetic on the 36-digit float128 and 45-digit mpmath strings is done with decimal at 60 digits; binary64
release numbers enter as their exact JSON decimal (repr of the parsed float, i.e. the shortest round-trip string).
"""
import argparse
import gzip
import json
import math
import sys
from decimal import Decimal, getcontext
from pathlib import Path

getcontext().prec = 60
PKG = Path(__file__).resolve().parent
sys.path.insert(0, str(PKG / "src"))
sys.dont_write_bytecode = True

import inputs as I  # noqa: E402

D = Decimal
COMBOS = ("raw_mu_mt", "exp_mu_mt", "raw_mu2_1", "exp_mu2_1")
ORD = {"eps-2": 0, "eps-1": 1, "eps0": 2}
EULER = D("0.577215664901532860606512090082402431042159335939923598805767")  # gamma_E, 60 digits
TINY = D("1e-45")

PINS = {
    "release_commit": "ae36ad8202b19c601d31946b49149e01ccf12c89",
    "release_docs_commit": "698eb5cce900403a029a5544de51aa480b61b9e3",
    "release_package": "benchmarks/gg-closed-higgs-open-top-boxes",
    "release_results_json_sha256": "",  # filled from the file, checked against RELEASE_FILE_PINS in verify.py
    "investigation": {
        "milestone_sha256": "f3c6bc22f14a849ea71319bbad2688bf78b12d770fd86f9dc9eb7ae83303c521",
        "manifest_sha256": "cac8285881ea6952bc679370b5b16ad3583c240d7ed7111fbc227f3076271fba",
        "protocol_sha256": "e92cf2ced25833b3db9c0c7b2b9807455253fe85992a61f74e1dc7846053df64",
        "frozen_predictions_sha256": "f2b27d6ba35431976e64e4b41024abb0aed55d6cf743a5e0e8b6809cbe2fb079",
        "post_comparison_audit_sha256": "cbd17af7e3625acc48b93df32a09eda69bb43792301f0521fc302ca4b8305add",
        "gate_diagnostic_addendum_sha256": "99f70f0763a5e1c2d7428231c0f53e17c8e9b0d699f74ae9b508fa50454aa9bb",
        "cpp_source_sha256": "ae14c2d360f988f683cbdbc1dbfb783fdbf6642940ff4acdc4c15e8a21789bb5",
    },
    "earlier_milestones": {
        "producer": "1376bac921713f8eec5d275d7f199db27dacee1f42421044f0c8f6457b3bea05",
        "first_independent_review": "e80221ecf777e3fa7891a7699f43c5f920a8bebe9b4fa6b90f08c79c710725b3",
        "release": "073ee913fd82508d5f557d82d0da59360ecd959414d658af3eba6f71df197431",
        "coordinator_old_N_stress_test": "64869a0f5b25eb37f4b7f38923d484b69bba9ffb2bf393200b416d41a99e60b0",
    },
}


# ----------------------------------------------------------------------------------------------- helpers
def gz(path):
    return json.loads(gzip.decompress((PKG / path).read_bytes()))


def cpx(pair):
    return (D(str(pair[0])), D(str(pair[1])))


def rel_float(x):
    return D(repr(x))


def sub(a, b):
    return (a[0] - b[0], a[1] - b[1])


def add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def mul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def scl(s, a):
    return (s * a[0], s * a[1])


def mod(a):
    return (a[0] * a[0] + a[1] * a[1]).sqrt()


def rc(a, b):
    """|a - b| / |b| (complex)."""
    return mod(sub(a, b)) / max(mod(b), TINY)


def f(x, n=10):
    """Decimal -> float rounded to n significant digits (for human-readable summaries)."""
    return float(f"{float(x):.{n}g}")


def s36(x):
    return format(x, ".35e")


def comp_abs(a):
    return (abs(a[0]), abs(a[1]))


def cmax(a, b):
    return (max(a[0], b[0]), max(a[1], b[1]))


def transport_coeffs(mt):
    """a for each combo: M0' = M0 + a M-1 (M-2 = 0 exactly for 3t1g); exact 60-digit decimal."""
    two_ge = 2 * EULER
    two_L = 2 * (D(1) / (mt * mt)).ln()
    return {"raw_mu_mt": D(0), "exp_mu_mt": two_ge, "raw_mu2_1": two_L, "exp_mu2_1": two_L + two_ge}


# ----------------------------------------------------------------------------------------------- sections
def frozen_mt(ev, frozen_ev):
    from fractions import Fraction
    fr = Fraction(frozen_ev["mt_fixture"])
    return D(fr.numerator) / D(fr.denominator)


def recount_gates(p, tri):
    """Re-evaluate every pre-frozen gate from the stored numbers (not from the stored booleans)."""
    ql, cl, pl, ctl = p["quadrature_ladder"], p["contour_ladder"], p["precision_ladder"], p["controls"]
    M0 = cpx(p["anchor_raw_mu_mt"]["M_0"])
    sc = p["uncertainty_budget_raw_mu_mt_eps0"]["sigma_contour"]
    vals = {
        "quad_converged_lt_1e-24": (max(ql["N96"]["diff_vs_N128"]["rel_2Re"], ql["N96"]["diff_vs_N128"]["rel_2Im"]), 1e-24),
        "contour_invariance_lt_1e-22": (math.hypot(sc[0], sc[1]) / float(mod(M0)), 1e-22),
        "method_B_vs_A_lt_1e-20": (p["method_A_ladder"]["N128"]["diff_vs_B_anchor"]["rel_complex"], 1e-20),
        "cpp128_vs_mp50_lt_1e-25": ([v for k, v in pl.items() if k.startswith("mpmath")][0]["diff_vs_anchor"]["rel_complex"], 1e-25),
        "cutkosky_2Im_lt_1e-10": (p["method_C_cutkosky"]["primary_fixture_rel_diff_vs_anchor_2Im"], 1e-10),
        "analytic_eps_m1_lt_1e-25": (ctl["analytic_eps_m1_rel"], 1e-25),
        "wrong_sheet_lt_1e-22": (max(ctl["wrong_sheet"]["2Re_invariance_rel"], ctl["wrong_sheet"]["2Im_sign_flip_rel"]), 1e-22),
        "mu1_transport_lt_1e-22": (ctl["direct_mu2_1_transport"]["diff"]["rel_complex"], 1e-22),
        "ref_shift_lt_1e-25": (ctl["closed_top_ref_shift"]["diff_vs_anchor"]["rel_complex"], 1e-25),
        "furry_lt_1e-30": (float(tri["furry_max_diff_mt"]), 1e-30),
        "evanescent_lt_1e-25": (ctl["evanescent_HV"]["eps0_contrib_abs"], 1e-25),
        "sigma_math_rel_lt_1e-10": (p["uncertainty_budget_raw_mu_mt_eps0"]["sigma_math_rel"], 1e-10),
    }
    return {k: {"measured": v, "threshold": t, "pass": v < t} for k, (v, t) in vals.items()}


def original_classifier(gates):
    """The pre-registered rule (01_run_independent_campaign.py): all twelve gates, else UNRESOLVED."""
    return "SOLVED_HIGH_PRECISION" if all(g["pass"] for g in gates.values()) else "UNRESOLVED"


def posthoc_six_condition(gates):
    """The criterion first applied in 02_post_comparison_audit.py, AFTER the freeze (not pre-registered)."""
    keys = ("sigma_math_rel_lt_1e-10", "method_B_vs_A_lt_1e-20", "cutkosky_2Im_lt_1e-10",
            "analytic_eps_m1_lt_1e-25", "furry_lt_1e-30", "evanescent_lt_1e-25")
    return all(gates[k]["pass"] for k in keys)


GATE_LABEL = {
    "quad_converged_lt_1e-24": "N96->128 convergence",
    "contour_invariance_lt_1e-22": "deformation spread",
    "cpp128_vs_mp50_lt_1e-25": "mp50 at N80",
    "wrong_sheet_lt_1e-22": "conjugate sheet",
    "mu1_transport_lt_1e-22": "direct scale",
    "ref_shift_lt_1e-25": "off-shell Ward/reference",
}


def followup_section(ev, frozen_ev, fu, fix=None):
    """Post-protocol follow-up (not pre-registered): convergence, squeezed contours, matched-order controls."""
    cpp, m50 = fu["cpp"], fu["mp50_N128"]
    out = {}
    for pr in I.PAIRS:
        gid = pr["ids"][0]
        p = frozen_ev["pairs"][gid]
        tri = frozen_ev["closed_top_triangles"][pr["placement_name"]]
        anchor = cpx(p["anchor_raw_mu_mt"]["M_0"])
        anchor_m1 = cpx(p["anchor_raw_mu_mt"]["M_m1"])
        B = {n: cpx(cpp[f"{gid}_B_N{n}"]["M_0"]) for n in (160, 192, 256)}
        B[128] = anchor
        M = mod(B[256])
        quad = {f"N{n}_vs_N256_rel": f(rc(B[n], B[256])) for n in (128, 160, 192)}
        squeeze = {}
        for v in ("ew0.4", "eu0.4"):
            squeeze[v] = {f"N{n}_vs_nominal_same_N_rel": f(rc(cpx(cpp[f"{gid}_B_{v}_N{n}"]["M_0"]), B[n])) for n in (128, 192, 256)}
            squeeze[v]["N96_vs_nominal_N96_rel_frozen"] = p["contour_ladder"][f"B_{v}"]["diff_vs_B_N96"]["rel_complex"]
        variants192 = {v: f(rc(cpx(cpp[f"{gid}_B_{v}_N192"]["M_0"]), B[192])) for v in ("ew1.3", "eu1.2", "shift")}
        A = {n: cpx(cpp[f"{gid}_A_N{n}"]["M_0"]) for n in (192, 256)}
        mpz = cpx(m50[gid]["M_0"])
        mpm1 = cpx(m50[gid]["M_m1"])
        ws = {}
        mu1 = {}
        a_mu1 = transport_coeffs(frozen_mt(ev, frozen_ev))["raw_mu2_1"]
        for n in (192, 256):
            w = cpx(cpp[f"{gid}_ctrl_wrong_sheet_N{n}"]["M_0"])
            ws[f"N{n}"] = {"2Re_invariance_rel": f(abs(w[0] - B[n][0]) / abs(B[n][0])),
                           "2Im_sign_flip_rel": f(abs(w[1] + B[n][1]) / abs(B[n][1])),
                           "2Im_total_shift_rel": f(abs(w[1] - B[n][1]) / abs(B[n][1]))}
            Bm1 = cpx(cpp[f"{gid}_B_N{n}"]["M_m1"])
            tr = add(B[n], scl(a_mu1, Bm1))
            mu1[f"N{n}"] = f(rc(cpx(cpp[f"{gid}_ctrl_direct_mu1_N{n}"]["M_0"]), tr))
        os_B = cpx(cpp[f"{gid}_onshell_B_N192"]["M_0"])
        os_ref = cpx(cpp[f"{gid}_onshell_ref_shift_N192"]["M_0"])
        prim_ref = cpx(cpp[f"{gid}_ctrl_ref_shift_N192"]["M_0"])
        os_C = D(cpp[f"{gid}_onshell_C_N128"]["M_0_2Im"])
        C128 = D(cpp[f"{gid}_C_N128"]["M_0_2Im"])
        # post-protocol conservative fixed-chart estimate (componentwise linear sum, defined after the freeze)
        comps = {
            "quadrature_N192_vs_N256": comp_abs(sub(B[192], B[256])),
            "squeezed_contours_at_N256": cmax(comp_abs(sub(cpx(cpp[f"{gid}_B_ew0.4_N256"]["M_0"]), B[256])),
                                              comp_abs(sub(cpx(cpp[f"{gid}_B_eu0.4_N256"]["M_0"]), B[256]))),
            "other_contours_at_N192": (max(abs(cpx(cpp[f"{gid}_B_{v}_N192"]["M_0"])[0] - B[192][0]) for v in ("ew1.3", "eu1.2", "shift")),
                                       max(abs(cpx(cpp[f"{gid}_B_{v}_N192"]["M_0"])[1] - B[192][1]) for v in ("ew1.3", "eu1.2", "shift"))),
            "method_A_vs_B_at_N256": comp_abs(sub(A[256], B[256])),
            "mpmath_vs_cpp_at_N128": comp_abs(sub(mpz, anchor)),
        }
        tot = (sum(c[0] for c in comps.values()), sum(c[1] for c in comps.values()))
        out[gid] = {
            "anchor_N128_vs_N256_rel": f(rc(anchor, B[256])),
            "quadrature": quad,
            "squeezed_contours": squeeze,
            "contour_variants_N192_vs_nominal_N192_rel": variants192,
            "method_A_vs_B_same_N_rel": {f"N{n}": f(rc(A[n], B[n])) for n in (192, 256)},
            "mpmath_dps50_N128_vs_cpp_float128_N128": {"eps0_rel": f(rc(mpz, anchor)), "eps-1_rel": f(rc(mpm1, anchor_m1)),
                                                        "frozen_mpmath_N80_vs_cpp_N128_rel": p["precision_ladder"]["mpmath_dps50_N80"]["diff_vs_anchor"]["rel_complex"],
                                                        "mpmath_self_shift_N80_to_N128_rel": f(rc(cpx(p["precision_ladder"]["mpmath_dps50_N80"]["M_0"]), mpz)),
                                                        "mpmath_N128_vs_cpp_N256_rel": f(rc(mpz, B[256])),
                                                        "localisation": "F0, F1 and J_-1 agree to <= 5e-30; the difference is in the box finite part J_0",
                                                        "J_0_rel": f(rc(cpx(m50[gid]["J_0"]), cpx(p["anchor_raw_mu_mt"]["J_0"]))),
                                                        "F0_rel": f(abs(D(m50[gid]["F0"]) - D(tri["F0_mt"])) / abs(D(tri["F0_mt"]))),
                                                        "F1_rel": f(abs(D(m50[gid]["F1"]) - D(tri["F1_mt"])) / abs(D(tri["F1_mt"]))),
                                                        "hel16_projector_rel_diff": m50[gid]["hel16_projector_rel_diff"],
                                                        "tri_furry_diff_mp50": m50[gid]["tri_furry_diff"]},
            "mpmath_taylorfix_dps50_N128_vs_cpp_float128_N128": None if fix is None else {
                "note": "post-protocol: src/box3t1g_mp50_taylorfix.py (five Taylor-coefficient lines in mpmath instead of "
                        "binary64); README sec. 7",
                "eps0_rel": f(rc(cpx(fix[gid]["M_0"]), anchor)), "eps-1_rel": f(rc(cpx(fix[gid]["M_m1"]), anchor_m1)),
                "J_0_rel": f(rc(cpx(fix[gid]["J_0"]), cpx(p["anchor_raw_mu_mt"]["J_0"]))),
                "J_m1_rel": f(rc(cpx(fix[gid]["J_m1"]), cpx(p["anchor_raw_mu_mt"]["J_m1"]))),
                "F0_rel": f(abs(D(fix[gid]["F0"]) - D(tri["F0_mt"])) / abs(D(tri["F0_mt"]))),
                "F1_rel": f(abs(D(fix[gid]["F1"]) - D(tri["F1_mt"])) / abs(D(tri["F1_mt"]))),
                "gate_cpp128_vs_mp50taylorfix_same_N128_lt_1e-25": rc(cpx(fix[gid]["M_0"]), anchor) < D("1e-25")},
            "wrong_sheet_matched_N": ws,
            "direct_mu2_1_vs_transport_matched_N_rel": mu1,
            "reference_shift_N192": {"fixture_chart_rel": f(rc(prim_ref, B[192])), "exact_onshell_chart_rel": f(rc(os_ref, os_B))},
            "cutkosky_2Im": {"exact_onshell_C_N128_vs_B_N192_rel": f(abs(os_C - os_B[1]) / abs(os_B[1])),
                             "fixture_chart_C_N128_vs_anchor_rel": f(abs(C128 - anchor[1]) / abs(anchor[1])),
                             "fixture_chart_C_N96_vs_anchor_rel_frozen": p["method_C_cutkosky"]["primary_fixture_rel_diff_vs_anchor_2Im"]},
            "post_protocol_fixed_chart_estimate": {
                "components": {k: [float(v[0]), float(v[1])] for k, v in comps.items()},
                "total_componentwise": [float(tot[0]), float(tot[1])],
                "total_rel": f(mod(tot) / M),
                "preregistered_rule_rel_frozen": p["uncertainty_budget_raw_mu_mt_eps0"]["sigma_math_rel"],
            },
        }
    return out


def followup_gates(fs, frozen_ev):
    """The pre-registered thresholds re-applied, post hoc, to the higher-order follow-up runs."""
    out = {}
    for gid, r in fs.items():
        tri = frozen_ev["closed_top_triangles"][[p for p in I.PAIRS if p["ids"][0] == gid][0]["placement_name"]]
        g = {
            "quad_N192_to_N256_lt_1e-24": r["quadrature"]["N192_vs_N256_rel"] < 1e-24,
            "squeezed_contours_N256_lt_1e-22": max(r["squeezed_contours"][v]["N256_vs_nominal_same_N_rel"] for v in ("ew0.4", "eu0.4")) < 1e-22,
            "other_contours_N192_lt_1e-22": max(r["contour_variants_N192_vs_nominal_N192_rel"].values()) < 1e-22,
            "method_B_vs_A_N256_lt_1e-20": r["method_A_vs_B_same_N_rel"]["N256"] < 1e-20,
            "cpp128_vs_mp50_same_N128_lt_1e-25": r["mpmath_dps50_N128_vs_cpp_float128_N128"]["eps0_rel"] < 1e-25,
            "wrong_sheet_N256_lt_1e-22": max(r["wrong_sheet_matched_N"]["N256"]["2Re_invariance_rel"], r["wrong_sheet_matched_N"]["N256"]["2Im_sign_flip_rel"]) < 1e-22,
            "mu1_transport_N256_lt_1e-22": r["direct_mu2_1_vs_transport_matched_N_rel"]["N256"] < 1e-22,
            "ref_shift_exact_onshell_lt_1e-25": r["reference_shift_N192"]["exact_onshell_chart_rel"] < 1e-25,
            "cutkosky_exact_onshell_lt_1e-25": r["cutkosky_2Im"]["exact_onshell_C_N128_vs_B_N192_rel"] < 1e-25,
            "furry_lt_1e-30": float(tri["furry_max_diff_mt"]) < 1e-30,
            "post_protocol_estimate_rel_lt_1e-10": r["post_protocol_fixed_chart_estimate"]["total_rel"] < 1e-10,
        }
        out[gid] = {"gates": g, "all_pass": all(g.values()), "failed": sorted(k for k, ok in g.items() if not ok)}
    return out


def partner_classification(direct_status, selection_pair, tri):
    """A partner inherits the direct cell's status only with both pieces of reversal evidence."""
    ok_fixture = all(selection_pair["checks"].values())
    ok_furry = float(tri["furry_max_diff_mt"]) < 1e-30
    if not (ok_fixture and ok_furry):
        return "COPY_REFUSED"
    return direct_status


def values_section(ev, frozen_ev, sel):
    vals, unc = {}, {}
    mt = frozen_mt(ev, frozen_ev)
    a = transport_coeffs(mt)
    for pr, sp in zip(I.PAIRS, sel["pairs"]):
        gid, partner = pr["ids"]
        p = frozen_ev["pairs"][gid]
        tri = frozen_ev["closed_top_triangles"][pr["placement_name"]]
        an = p["anchor_raw_mu_mt"]
        M0, Mm1 = cpx(an["M_0"]), cpx(an["M_m1"])
        F0J0, F1Jm1, J0, Jm1 = cpx(an["F0_J0"]), cpx(an["F1_Jm1"]), cpx(an["J_0"]), cpx(an["J_m1"])
        F0, F1 = D(tri["F0_mt"]), D(tri["F1_mt"])
        split = {
            "F0_mt_N100": tri["F0_mt"], "F1_mt_N100": tri["F1_mt"],
            "J_m1": an["J_m1"], "J_0": an["J_0"], "F0_J0": an["F0_J0"], "F1_Jm1": an["F1_Jm1"],
            "eps0_equals_F0J0_plus_F1Jm1_rel": f(rc(add(F0J0, F1Jm1), M0)),
            "F0J0_over_J0_vs_F0_N100_rel": f(rc(F0J0, scl(F0, J0))),
            "F1Jm1_over_Jm1_vs_F1_N100_rel": f(rc(F1Jm1, scl(F1, Jm1))),
            "epsm1_equals_F0Jm1_rel": f(rc(Mm1, scl(F0, Jm1))),
            "share_F1Jm1_of_eps0_modulus": f(mod(F1Jm1) / mod(M0)),
            "F2_times_Jm2": "zero: J_-2 = 0 for 3t1g (no eps^-2 in the open box), so F2 never enters eps^0",
            "F3": "not computed: the C++ assigns F3 = 0 as an unused placeholder; no F3 evidence or claim",
        }
        # transports, recomputed exactly and checked against the frozen 35-digit strings
        combos = {}
        trans_check = {}
        for c in COMBOS:
            v0 = add(M0, scl(a[c], Mm1))
            fz = p["scales_and_measures"][c]
            trans_check[c] = f(rc(v0, cpx(fz["eps0"])))
            combos[c] = {"eps-2": ["0", "0"], "eps-1": [s36(Mm1[0]), s36(Mm1[1])], "eps0": [s36(v0[0]), s36(v0[1])]}
        # fixed-chart allowance: the pre-registered conservative linear-sum rule (raw mu = m_t, eps0) ...
        bud = p["uncertainty_budget_raw_mu_mt_eps0"]
        s0 = (D(repr(bud["sigma_math_total_componentwise"][0])), D(repr(bud["sigma_math_total_componentwise"][1])))
        # ... eps^-1: implementation difference C++ float128 vs independent mpmath (analytic J_-1, any N)
        mpm1 = cpx(p["precision_ladder"]["mpmath_dps50_N80"]["M_m1"])
        s1 = comp_abs(sub(mpm1, Mm1))
        allow = {}
        chart = {}
        ch = p["chart_sensitivity"]
        cd = [ch["p5_conserved_vs_primary"]["signed_delta_p5c_minus_prim"], ch["decimal_parse_vs_binary64"]["signed_delta_dec_minus_prim"]]
        if "mt175_exact_vs_fixture" in ch:
            cd.append(ch["mt175_exact_vs_fixture"]["signed_delta_mt175_minus_prim"])
        c0 = (max(abs(D(repr(x[0]))) for x in cd), max(abs(D(repr(x[1]))) for x in cd))
        for c in COMBOS:
            aa = abs(a[c])
            allow[c] = {"eps-2": [0.0, 0.0], "eps-1": [float(s1[0]), float(s1[1])],
                        "eps0": [float(s0[0] + aa * s1[0]), float(s0[1] + aa * s1[1])]}
            chart[c] = {"eps0_raw_mu_mt_charts_transported_without_eps-1_term": [float(c0[0]), float(c0[1])]} if c == "raw_mu_mt" else None
        for g in (gid, partner):
            vals[g] = {
                "direct": g == gid,
                "computed_as": gid,
                "partner": partner if g == gid else gid,
                "placement": pr["placement_name"], "ord": pr["ord"], "open_top_order": pr["open_top_order"],
                "route_hash": sp["route_hashes"][0 if g == gid else 1],
                "values": combos,
                "split_raw_mu_mt": split,
                "transport_vs_frozen_strings_rel": trans_check,
            }
            unc[g] = {
                "fixed_chart_allowance": allow,
                "fixed_chart_rel_raw_mu_mt_eps0": bud["sigma_math_rel"],
                "preregistered_components_raw_mu_mt_eps0": {k: bud[k] for k in ("sigma_quad", "sigma_contour", "sigma_method_B_vs_A", "sigma_prec_128_vs_mp50", "sigma_F")},
                "chart_sensitivity_raw_mu_mt_eps0": {
                    "p5_conserved_minus_primary": ch["p5_conserved_vs_primary"]["signed_delta_p5c_minus_prim"],
                    "decimal_parse_minus_primary": ch["decimal_parse_vs_binary64"]["signed_delta_dec_minus_prim"],
                    "mt175_exact_minus_primary": ch["mt175_exact_vs_fixture"]["signed_delta_mt175_minus_prim"] if "mt175_exact_vs_fixture" in ch else None,
                    "max_componentwise": [float(c0[0]), float(c0[1])],
                    "max_rel": f(mod(c0) / mod(M0)),
                },
            }
    return vals, unc


def release_comparison(ev, vals, unc, rel_ev, review_ev, review_blind_ev):
    rows, worst = {}, {"ratio_release_only": (0, None), "ratio_combined_linear": (0, None)}
    per_graph = {}
    for g in I.ALL8:
        rg = rel_ev["graphs"][g]
        rows[g] = {}
        for c in COMBOS:
            rows[g][c] = {}
            for o in ("eps-1", "eps0"):
                k = ORD[o]
                new = cpx(vals[g]["values"][c][o])
                r_v = (rel_float(rg["values"][c]["2Re"][k]), rel_float(rg["values"][c]["2Im"][k]))
                r_a = (rel_float(rg["allowance"][c]["2Re"][k]), rel_float(rg["allowance"][c]["2Im"][k]))
                n_a = [D(repr(x)) for x in unc[g]["fixed_chart_allowance"][c][o]]
                cell = {}
                for j, comp in enumerate(("2Re", "2Im")):
                    d = r_v[j] - new[j]
                    ro = abs(d) / r_a[j] if r_a[j] else None
                    rcmb = abs(d) / (r_a[j] + n_a[j])
                    cell[comp] = {"release": str(r_v[j]), "new": s36(new[j]), "signed_release_minus_new": float(d),
                                  "release_allowance": float(r_a[j]), "new_fixed_chart_allowance": float(n_a[j]),
                                  "ratio_release_only": f(ro) if ro is not None else None, "ratio_combined_linear": f(rcmb)}
                    if o == "eps0":
                        for key, val in (("ratio_release_only", ro), ("ratio_combined_linear", rcmb)):
                            if val is not None and val > worst[key][0]:
                                worst[key] = (val, f"{g} {c} {o} {comp}")
                cell["complex_rel_to_new"] = f(rc(r_v, new))
                rows[g][c][o] = cell
        # historical first-review rows (raw mu = m_t, eps0; reviewer computed the direct graph only)
        direct = vals[g]["computed_as"]
        rv = review_ev.get(direct)
        new0 = cpx(vals[g]["values"]["raw_mu_mt"]["eps0"])
        rel0 = (rel_float(rg["values"]["raw_mu_mt"]["2Re"][2]), rel_float(rg["values"]["raw_mu_mt"]["2Im"][2]))
        hist = {}
        if rv is not None:
            old = (rel_float(rv["ind_raw_mt_2Re"][2]), rel_float(rv["ind_raw_mt_2Im"][2]))
            err = rel_float(rv["ind_quad_err"][2])
            hist = {"first_review_scaled_N112": [float(old[0]), float(old[1])],
                    "first_review_quoted_error": float(err),
                    "signed_release_minus_first_review": [float(rel0[0] - old[0]), float(rel0[1] - old[1])],
                    "signed_new_minus_first_review": [float(new0[0] - old[0]), float(new0[1] - old[1])],
                    "signed_release_minus_new": [float(rel0[0] - new0[0]), float(rel0[1] - new0[1])],
                    "release_vs_first_review_complex_over_quoted_error": f(mod(sub(rel0, old)) / err, 7),
                    "release_vs_first_review_complex_over_quoted_error_plus_release_allowance_2Re_2Im":
                        f(mod(sub(rel0, old)) / (err + rel_float(rg["allowance"]["raw_mu_mt"]["2Re"][2])
                                                 + rel_float(rg["allowance"]["raw_mu_mt"]["2Im"][2])), 7),
                    "new_vs_first_review_complex_rel": f(rc(old, new0)),
                    "fraction_of_release_minus_review_explained_by_new_minus_review": f(mod(sub(new0, old)) / mod(sub(rel0, old)), 12)}
        bl = review_blind_ev.get(g)
        if bl is not None:
            hist["first_review_blind_rel_to_new"] = f(rc((rel_float(bl["raw_mt_2Re"][2]), rel_float(bl["raw_mt_2Im"][2])), new0))
        per_graph[g] = {"raw_mu_mt_eps0_complex_rel_release_vs_new": rows[g]["raw_mu_mt"]["eps0"]["complex_rel_to_new"],
                        "historical": hist}
    n_fields = sum(1 for g in rows for c in rows[g] for comp in ("2Re", "2Im") if rows[g][c]["eps0"][comp]["ratio_release_only"] is not None)
    return rows, per_graph, {"eps0_fields": n_fields,
                             "worst_ratio_release_only": [f(worst["ratio_release_only"][0]), worst["ratio_release_only"][1]],
                             "worst_ratio_combined_linear": [f(worst["ratio_combined_linear"][0]), worst["ratio_combined_linear"][1]],
                             "all_within_release_allowance_alone": worst["ratio_release_only"][0] <= 1}


def build():
    frozen = gz("fixtures/investigation/results/independent_3t1g_frozen.json.gz")
    post = gz("fixtures/investigation/results/post_comparison_audit.json.gz")
    add_ = json.loads((PKG / "fixtures/investigation/results/gate_diagnostic_addendum.json").read_text())
    rc_ = json.loads((PKG / "fixtures/rootcause/rootcause.json").read_text())
    rel = I.release_json("results.json")
    relcmp = I.release_json("comparisons.json")
    review = I.review_fixture("results-full_audit.json.gz")["independent_scaled_vs_producer"]
    blind = I.review_fixture("blind-frozen_predictions.json.gz")["events"]
    sel = I.directed_pairs()
    out = {
        "schema": "pp_tth/gg-closed-higgs-open-top-boxes-3t1g-cut-check/1",
        "conventions": {
            "observable": "the release's: [2Re, 2Im] of 2<B|M2> for one directed Class-D 3t1g graph, bare HV, n_h^1 n_l^0, "
                          "16 helicities and the colour Gram metric summed (unaveraged), g_s = y_t = 1, units GeV^-2",
            "gauge": "Feynman gauge, external-gluon polarisation sums with the opposite-beam reference (r1 = p2, r2 = p1)",
            "measures_and_scales": "raw (mu^{2eps} d^Dk/(i pi^{D/2}) per loop, (16 pi^2)^-2 included) and exp = e^{2 gamma_E eps} raw; "
                                   "mu = m_t (computed) and mu^2 = 1 GeV^2 (exact transport, also computed directly as a check)",
            "transport": "M_-2 = 0 exactly, so M_-1' = M_-1 and M_0' = M_0 + a M_-1 with a = 2 gamma_E (exp), "
                         "2 ln(1 GeV^2/m_t^2) (mu^2 = 1) or their sum; m_t is the event's binary64 m_t, ln and gamma_E to 60 digits",
            "orders": "eps^-2 (exact zero for 3t1g), eps^-1, eps^0; eps^1 not computed or claimed",
            "primary_chart": "every JSON number of the event read as its exact binary64 value (Fraction(x)); fixture p5 and "
                             "fixture m_t (175.00000000000017 GeV at 1 TeV, the binary64 of 173.3 at 500 GeV)",
            "release_chart_note": "the release used p_H = p1 + p2 - p3 - p4 (our p5_conserved chart) and m_t = Fraction(mt_GeV) at "
                                  "1 TeV but the exact decimal 173.3 at 500 GeV (our decimal_parse chart for m_t)",
            "events": {e: {"mt_GeV": frozen["events"][e]["mt_fixture"], "mh_GeV": frozen["events"][e]["mh_fixture"]} for e in I.EVENTS},
            "eps0_formula": "M_0 = F0 J_0 + F1 J_-1 + F2 J_-2 with J_-2 = 0; M_-1 = F0 J_-1 (F: closed-top triangle form factor "
                            "Laurent/Taylor coefficients, J: open-top box)",
        },
        "pins": dict(PINS, release_results_json_sha256=I.sha((I.RELEASE / "results.json").read_bytes())),
        "selection": sel,
    }
    out["values"], out["uncertainty"], out["release_comparison"], out["release_comparison_summary"] = {}, {}, {}, {}
    out["historical_first_review"], out["gates"], out["followup"] = {}, {}, {}
    for ev in I.EVENTS:
        fe = frozen["events"][ev]
        v, u = values_section(ev, fe, sel)
        out["values"][ev], out["uncertainty"][ev] = v, u
        rows, per_graph, summ = release_comparison(ev, v, u, rel["events"][ev], review[ev]["per_pair"],
                                                   blind[{"authors1TeV": "authors-1TeV", "archived": "archived-500GeV"}[ev]]
                                                   ["gauges"]["opposite_beam"]["per_graph_mt_raw"])
        out["release_comparison"][ev] = rows
        out["release_comparison_summary"][ev] = summ
        out["historical_first_review"][ev] = per_graph
        # gates: recount, original classifier, post-hoc six-condition rule, partner copy logic
        g_ev = {}
        for pr, sp in zip(I.PAIRS, sel["pairs"]):
            gid, partner = pr["ids"]
            tri = fe["closed_top_triangles"][pr["placement_name"]]
            gates = recount_gates(fe["pairs"][gid], tri)
            stored = fe["pairs"][gid]["gates"]
            failed = [k for k, x in gates.items() if not x["pass"]]
            status = original_classifier(gates)
            g_ev[gid] = {
                "gates": gates,
                "recount_matches_stored_booleans": all(gates[k]["pass"] == stored[k] for k in stored) and set(stored) == set(gates),
                "failed": failed, "failed_labels": [GATE_LABEL.get(k, k) for k in failed], "n_failed": len(failed),
                "original_classifier": status, "stored_status": fe["pairs"][gid]["status"],
                "posthoc_six_condition_02_audit": posthoc_six_condition(gates),
                "partner": partner,
                "partner_original_classifier": partner_classification(status, sp, tri),
                "partner_posthoc": partner_classification("PASS" if posthoc_six_condition(gates) else "FAIL", sp, tri),
                "closed_top_furry_max_diff_F0_F1_F2": tri["furry_max_diff_mt"],
            }
        out["gates"][ev] = g_ev
        fs = followup_section(ev, fe, gz(f"fixtures/followup/followup-{ev}.json.gz"),
                              gz("fixtures/followup/mp50-taylorfix-N128.json.gz")["events"][ev])
        fg = followup_gates(fs, fe)
        for gid in fs:
            fs[gid]["post_protocol_rethresholded_gates"] = fg[gid]
        out["followup"][ev] = fs
    # historical D4813 exception exactly as the release recorded it
    ex = [c for c in relcmp["authors1TeV"]["review_rows"]["scaled_per_pair"]["D4813"]["cells"] if c["order"] == "0"]
    out["release_documented_exception"] = {
        "statement": "release README sec. 6 and verify.py: scaled first-review table, D4813 eps0 at 1 TeV, "
                     "residual 1.06e-14 against ind_quad_err 1.6e-15, ratio 6.45; preserved unchanged in the release package",
        "release_comparisons_row_D4813_eps0": ex[0],
        "recomputed_complex_ratio": out["historical_first_review"]["authors1TeV"]["D4813"]["historical"]["release_vs_first_review_complex_over_quoted_error"],
    }
    out["investigation_addendum_values"] = add_
    out["investigation_post_audit_mechanism_diagnostics"] = post["original_vs_fixed_mechanism_diagnostics"]
    out["root_cause"] = rc_summary(rc_, frozen)
    return out


def rc_summary(rc_, frozen):
    s = {}
    for ev, per in rc_.items():
        s[ev] = {}
        for gid, r in per.items():
            lad = r["ladder_eta1.0"]
            s[ev][gid] = {
                "first_review_N112_replayed": r["first_review_scaled_table_replay"]["N112_eta1.0_eps0"],
                "quoted_error_replayed": r["first_review_scaled_table_replay"]["quoted_error_abs_N112_minus_N88_eps0"],
                "err_2Re_by_N": {n: lad[n]["err_old_minus_anchor"][0] for n in lad},
                "last_node_share_of_2Re_error_by_N": {n: f(lad[n]["last_node_share_of_2Re_error"], 6) for n in lad},
                "residual_2Re_after_last_node_by_N": {n: lad[n]["residual_after_last_node"][0] for n in lad},
                "last_node_I3_by_N": {n: lad[n]["last_node"]["I3"] for n in lad},
                "true_I3_scale": r["true_I3_scale_1_over_4mt2"],
                "last_node_abs_p3_over_w3_by_N": {n: lad[n]["last_node"]["abs_p3_over_w3"] for n in lad},
                "interior_node_abs_p3_over_w3_N112": lad["N112"]["mid_node_reference"]["abs_p3_over_w3"],
                "eta_0.6_minus_1.0_at_N112_2Re": r["eta_blindness"]["N112"]["eta0.6_minus_eta1.0"][0],
                "residual_slope": f(r["residual_2Re_loglog_slope_N88_to_N176"], 4),
                "wb_crit": r["wb_crit_exact"], "wb_ext": r["wb_ext_exact"],
                "exterior_root_inside_real_interval": r["exterior_root_inside_real_interval"],
            }
    return s


def dumps(obj):
    return json.dumps(obj, indent=1, sort_keys=True, ensure_ascii=True) + "\n"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    p = Path(a.out)
    if p.exists():
        raise SystemExit(f"refusing to overwrite {p}")
    p.write_text(dumps(build()))


if __name__ == "__main__":
    main()
