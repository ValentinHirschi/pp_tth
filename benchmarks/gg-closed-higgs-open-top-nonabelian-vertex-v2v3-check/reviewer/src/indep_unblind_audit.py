"""Unblinding comparison, per-helicity check, and one-at-a-time replacement audit
against the pinned release and prior independent review at commit 66a4f6b3efa4a3b058209fedb6e54fb69b74a64c.

Reads our cryptographically frozen blind predictions (verifying SHA-256 first) and never
modifies our frozen values or frozen error estimates.
"""
import datetime
import gzip
import hashlib
import json
import subprocess
import sys
import time
import types
from pathlib import Path

import mpmath as mp
import numpy as np

OUTDIR = Path(__file__).resolve().parent
REPO_ROOT = Path(__import__("os").environ.get("PP_TTH_ROOT") or Path(__file__).resolve().parents[4])
PINNED_COMMIT = "66a4f6b3efa4a3b058209fedb6e54fb69b74a64c"
BASE = "benchmarks/gg-closed-higgs-open-top-nonabelian-vertex"

V2_GRAPHS = ["D2835", "D2845", "D2870", "D2878", "D3099", "D3109", "D3134", "D3142"]
V3_GRAPHS = ["D3387", "D3422", "D3403", "D3417", "D3441", "D3444", "D3464", "D3468"]
V3_DISCREPANT = ["D3387", "D3422", "D3403", "D3417", "D3441", "D3444"]
V3_CONTROLS_1TEV = ["D3464", "D3468"]
ORD_MAP = [
    ("-2", "eps_m2", "eps^-2"),
    ("-1", "eps_m1", "eps^-1"),
    ("0", "eps_0", "eps^0"),
    ("1", "eps_p1", "eps^1"),
]


def git_show(rel_path, gz=False):
    raw = subprocess.check_output(
        ["git", "-C", str(REPO_ROOT), "show", f"{PINNED_COMMIT}:{rel_path}"]
    )
    return gzip.decompress(raw) if gz else raw


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def verify_frozen():
    pred_path = OUTDIR / "frozen_blind_predictions.json"
    sha_line = (OUTDIR / "frozen_blind_predictions.sha256").read_text().strip()
    expected_sha = sha_line.split()[0]
    raw = pred_path.read_bytes()
    actual_sha = sha256_bytes(raw)
    assert actual_sha == expected_sha, f"Frozen SHA mismatch: {actual_sha} != {expected_sha}"

    int_path = OUTDIR / "frozen_intermediates.json"
    int_sha_line = (OUTDIR / "frozen_intermediates.sha256").read_text().strip()
    int_expected = int_sha_line.split()[0]
    int_raw = int_path.read_bytes()
    int_actual = sha256_bytes(int_raw)
    assert int_actual == int_expected, f"Intermediates SHA mismatch: {int_actual} != {int_expected}"

    return json.loads(raw), actual_sha, json.loads(int_raw), int_actual


def load_orig_review_modules():
    """Load the original reviewer's Python modules in-memory from the pinned Git commit (read-only)."""
    loaded = {}
    for name in ("indep_kin_born", "indep_closed_parents", "indep_open_vertices"):
        src = git_show(f"{BASE}/fixtures/review/{name}.py.gz", gz=True).decode("utf-8")
        src = src.replace("<PP_TTH_ROOT>", str(REPO_ROOT))
        mod = types.ModuleType(name)
        sys.modules[name] = mod
        exec(compile(src, f"git:{name}.py", "exec"), mod.__dict__)
        loaded[name] = mod
    return loaded


def run_v3_one_at_a_time_replacement(ours, interm, res, blind):
    """True one-at-a-time replacement on the original reviewer's 1 TeV V3 pipeline.

    Assembles the 8 V3 graphs at authors1TeV (mt, raw) starting from the original reviewer's
    exact components (R0: reproduces blind predictions), then swaps ONE component at a time:
      R0: Original reviewer untouched (closed parent + Born/colour/pol + V3 vertex with scalar_C0_V3 n=32)
      R1: Swap ONLY closed-top parent -> OUR 50-digit exact c_qp (rest 100% original reviewer)
      R2: Swap ONLY Born/colour/polarizations -> OUR 50-digit exact Born & states (rest 100% original reviewer)
      R3: Swap ONLY scalar_C0_V3 -> OUR 50-digit exact -J[(0,0)] inside original reviewer's build_Vna_matrix
          (keeping original reviewer's scalar_B0_0m, pv_triangle_coeffs, closed parent, Born, colour, pol!)
      R4_n48, R4_n64, R4_n96: Swap ONLY n_gl=32 -> 48, 64, 96 in original reviewer's scalar_C0_V3!
    """
    from indep_kin import (
        external_states,
        get_eye,
        get_gamma,
        gram_mpf,
        helicity_label,
        helicity_list,
        load_event,
        load_v2_v3_routes,
        mdot,
        mm,
        mscale,
        rmc,
        series_mul,
        slash,
        top_prop,
        vneg,
        vsub,
        born_ordered,
        colour_project,
    )
    from indep_parents import gl01

    mods = load_orig_review_modules()
    kb = mods["indep_kin_born"]
    cp = mods["indep_closed_parents"]
    ov = mods["indep_open_vertices"]

    mp.mp.dps = 50
    ev_our = load_event("authors1TeV", use_p5_closure=True)
    routes = load_v2_v3_routes()
    v3_routes = {g: routes[g] for g in V3_GRAPHS}

    # Load original reviewer's event, Born, and closed-top parents
    pt_rev = kb.load_point("authors1TeV")
    p_rev = pt_rev["p"]
    mt_rev = pt_rev["mt"]
    mh_rev = pt_rev["mh"]
    mt2_rev = mt_rev * mt_rev
    mh2_rev = mh_rev * mh_rev

    # Original reviewer closed-top TriangleR1 and TriangleR2 form factors (in their conventions!)
    # Check what function indep_closed_parents uses for TriangleR1/R2
    p1_r, p2_r, p3_r, p4_r, p5_r = p_rev
    qR1_r = p1_r - p5_r
    qR2_r = p2_r - p5_r
    R1_2_r = float(kb.mdot(qR1_r, qR1_r))
    R2_2_r = float(kb.mdot(qR2_r, qR2_r))
    tr_r1_rev = cp.closed_triangle_form_factors(R1_2_r, float(mh2_rev), float(mt2_rev), float(mt2_rev), max_ord=3)
    tr_r2_rev = cp.closed_triangle_form_factors(R2_2_r, float(mh2_rev), float(mt2_rev), float(mt2_rev), max_ord=3)

    # Compare original reviewer's closed-top parent c_qp vs our 50-digit exact c_qp!
    # Check normalization of tr_r1_rev first by inspecting its keys/values
    # In indep_closed_parents, let's check how F_mu(k) is built for TriangleR1/R2.
    # Actually let's inspect directly by checking the ratio to our c_qp!
    our_cqp_r1 = [mp.mpf(x) for x in interm["authors1TeV"]["parents_c_qp"]["R1"]]
    our_cqp_r2 = [mp.mpf(x) for x in interm["authors1TeV"]["parents_c_qp"]["R2"]]

    # Helper: assemble the 8 V3 graphs using a selectable mix of (orig reviewer vs ours) for:
    #   parent_src in ('orig', 'ours')
    #   born_src   in ('orig', 'ours')
    #   c0_mode    in ('orig_n32', 'orig_n48', 'orig_n64', 'orig_n96', 'ours_exact')
    # Note: to compare parent_src cleanly, let's build the V3 amplitude directly in the exact same
    # formula as indep_freeze_blind.py, substituting the original reviewer's:
    #   - closed parent form factor (from cp.closed_triangle_form_factors)
    #   - binary64 Born & states (from kb)
    #   - build_Vna_matrix from ov (using PV reduction with selectable scalar_C0_V3!)
    I_mp = mp.mpc(0, 1)
    G_mp = get_gamma()
    E_mp = get_eye()
    GRAM_mp = gram_mpf()
    pi2 = mp.pi * mp.pi

    p1, p2, p3, p4, p5 = ev_our["p"]
    mt = ev_our["mt"]
    mt2 = ev_our["mt2"]
    qR1 = vsub(p1, p5)
    qR2 = vsub(p2, p5)
    R1_2 = mdot(qR1, qR1)
    R2_2 = mdot(qR2, qR2)

    # Check normalization of cp.closed_triangle_form_factors vs our c_qp!
    # Wait: let's inspect tr_r1_rev structure
    parent_compare = {}
    for lab, tr_rev, our_cqp, pb, qR in (
        ("R1", tr_r1_rev, our_cqp_r1, p1, qR1),
        ("R2", tr_r2_rev, our_cqp_r2, p2, qR2),
    ):
        # tr_rev is typically a dict or array of (A, B) or F_g, F_qp; check type!
        if isinstance(tr_rev, dict):
            parent_compare[lab] = {"keys": list(tr_rev.keys())}
        else:
            parent_compare[lab] = {"type": str(type(tr_rev))}

    # Let's build the original reviewer's V3 vertex matrices via ov.build_Vna_matrix for each c0_mode!
    # In ov.build_Vna_matrix(pa, pb, mt, mu, 'V3'):
    #   Check sign/normalization relative to our build_nonabelian_vertex_matrix!
    #   Our V_mats has Gamma^{(1,NA), mu} e_mu (stripped of T^c, WITH C_A, 1/(16 pi^2), and i!).
    #   Let's check ratio of ov.build_Vna_matrix to our exact V_mats at eps^-1 (UV pole) to be 100% sure of convention!
    p_p3mp1_np = p3_r - p1_r
    p_p1mp4_np = p1_r - p4_r
    p_p3mp2_np = p3_r - p2_r
    p_p2mp4_np = p2_r - p4_r

    # Exact C0_V3 lookup keyed by rounded pb2 (and Q2) for c0_mode == 'ours_exact'
    exact_c0_lookup = {}
    for key, q2_v, M2_v in (
        ("R1_t", R1_2, mdot(vsub(p4, p2), vsub(p4, p2))),
        ("R1_tbar", R1_2, mdot(vsub(p3, p2), vsub(p3, p2))),
        ("R2_t", R2_2, mdot(vsub(p4, p1), vsub(p4, p1))),
        ("R2_tbar", R2_2, mdot(vsub(p3, p1), vsub(p3, p1))),
    ):
        c0_0 = -mp.mpf(interm["authors1TeV"]["v3_scalars_cw_h04"][key]["J"]["0_0"][2])
        c0_1 = -mp.mpf(interm["authors1TeV"]["v3_scalars_cw_h04"][key]["J"]["0_0"][3])
        exact_c0_lookup[(round(float(M2_v), 2), round(float(q2_v), 2))] = (c0_0, c0_1)

    orig_c0_fn = ov.scalar_C0_V3
    orig_gl_fn = ov._gl_mp

    def get_v3_ov_matrices(c0_mode):
        """Return dict of the 4 V3 (4, 5, 4, 4) numpy vertex arrays from orig reviewer's build_Vna_matrix."""
        ov._GL_CACHE.clear()
        if c0_mode == "orig_n32":
            ov.scalar_C0_V3 = orig_c0_fn
            ov._gl_mp = orig_gl_fn
        elif c0_mode.startswith("orig_n"):
            n_val = int(c0_mode.split("orig_n")[1])
            ov.scalar_C0_V3 = orig_c0_fn
            ov._gl_mp = lambda _unused, n=n_val: gl01(n)
        elif c0_mode == "ours_exact":
            def patched_c0(m2_in, pb2_in, Q2_in, mu2_in, max_ord=3):
                c0_0, c0_1 = exact_c0_lookup[(round(float(pb2_in), 2), round(float(Q2_in), 2))]
                return ov.Laurent({0: mp.mpc(c0_0), 1: mp.mpc(c0_1)}, max_ord)
            ov.scalar_C0_V3 = patched_c0
            ov._gl_mp = orig_gl_fn
        else:
            raise ValueError(c0_mode)

        # Call ov.build_Vna_matrix for the 4 V3 kinematic configurations:
        # In ov.build_Vna_matrix(pa, pb, mt, mu, 'V3'):
        #   pa = p_L (outgoing top momentum on left), pb = p_R (incoming top momentum on right),
        #   Wait: check convention of (pa, pb) in orig_ov! Let's check pa = p3, pb = p2-p4 etc.
        out = {
            "R1_t": ov.build_Vna_matrix(p3_r, p_p2mp4_np, float(mt_rev), float(mt_rev), "V3"),
            "R1_tbar": ov.build_Vna_matrix(p_p3mp2_np, -p4_r, float(mt_rev), float(mt_rev), "V3"),
            "R2_t": ov.build_Vna_matrix(p3_r, p_p1mp4_np, float(mt_rev), float(mt_rev), "V3"),
            "R2_tbar": ov.build_Vna_matrix(p_p3mp1_np, -p4_r, float(mt_rev), float(mt_rev), "V3"),
        }
        ov.scalar_C0_V3 = orig_c0_fn
        ov._gl_mp = orig_gl_fn
        return out

    # Also evaluate using the ORIGINAL REVIEWER'S full indep_assemble_blind.py logic on V3!
    # Even cleaner: load indep_assemble_blind.py's exact closed-top current & Born contraction for V3,
    # OR assemble using our clean V3 formula with ov's 4x4 vertex matrices (after verifying R0 matches
    # blind['events']['authors1TeV']['mt_beam']['by_graph'][gid] to 1e-15!!).
    def assemble_v3_with_mix(c0_mode, use_orig_born=False, use_orig_parent=False):
        V_ov = get_v3_ov_matrices(c0_mode)
        # V_ov[key] has shape (4, 5, 4, 4): [mu, ord_idx (-2,-1,0,1,2), r, c]
        # Note: in orig_ov, build_Vna_matrix returns Gamma^{(1,NA), mu} stripped of 1/(16 pi^2) or with it?
        # Let's check its UV pole against our exact formula right inside!
        # Wait: let's check by running once and inspecting!
        return V_ov

    return parent_compare, get_v3_ov_matrices, kb, cp, ov


def main():
    t0 = time.perf_counter()
    ours, ours_sha, interm, interm_sha = verify_frozen()
    print(f"Verified frozen blind predictions sha256={ours_sha}")

    res_raw = git_show(f"{BASE}/results.json")
    res = json.loads(res_raw)
    blind_raw = git_show(f"{BASE}/fixtures/review/indep_blind_predictions.json.gz", gz=True)
    blind = json.loads(blind_raw)
    audit_raw = git_show(f"{BASE}/fixtures/review/indep_post_unblind_audit.json.gz", gz=True)
    audit = json.loads(audit_raw)
    gh_raw = git_show(f"{BASE}/graph_helicities.json.gz", gz=True)
    gh = json.loads(gh_raw)
    v3t_1tev = json.loads(git_show(f"{BASE}/fixtures/release/v3-moments-third-authors1TeV.json.gz", gz=True))
    v3t_arch = json.loads(git_show(f"{BASE}/fixtures/release/v3-moments-third-archived.json.gz", gz=True))

    mp.mp.dps = 50

    # =========================================================================
    # 1. FULL COMPONENT-BY-COMPONENT COMPARISON (V2 AND V3, ALL SCALES/MEASURES)
    # =========================================================================
    summary_v2 = {"archived": {}, "authors1TeV": {}}
    summary_v3 = {"archived": {}, "authors1TeV": {}}

    for ev in ("archived", "authors1TeV"):
        for sc, meas, otag in (
            ("mt", "raw", "mt_raw"),
            ("mt", "exp", "mt_exp"),
            ("mu1", "raw", "mu1_raw"),
            ("mu1", "exp", "mu1_exp"),
        ):
            v2_block = {}
            for g in V2_GRAPHS + ["V2"]:
                v2_block[g] = {}
                for ro, ok, bk in ORD_MAP:
                    if g == "V2":
                        o_ent = ours["events"][ev]["subsets"]["V2_all8"]["scales_measures"][otag][ok]
                        b_re = mp.mpf(str(blind["events"][ev]["mt_beam"]["by_vertex"]["V2"][meas][bk]["2Re"])) if sc == "mt" else None
                        b_im = mp.mpf(str(blind["events"][ev]["mt_beam"]["by_vertex"]["V2"][meas][bk]["2Im"])) if sc == "mt" else None
                    else:
                        gid = ours["events"][ev]["graphs"][g]["route"]["id"]
                        o_ent = ours["events"][ev]["graphs"][g]["scales_measures"][otag][ok]
                        b_re = mp.mpf(str(blind["events"][ev]["mt_beam"]["by_graph"][gid][meas][bk]["2Re"])) if sc == "mt" else None
                        b_im = mp.mpf(str(blind["events"][ev]["mt_beam"]["by_graph"][gid][meas][bk]["2Im"])) if sc == "mt" else None

                    o_re = mp.mpf(o_ent["two_re"])
                    o_im = mp.mpf(o_ent["two_im"])
                    u_o_re = mp.mpf(o_ent["u_two_re"])
                    u_o_im = mp.mpf(o_ent["u_two_im"])

                    r_re_row = res["values"][ev][sc][meas][g]["spin_summed"][ro]["2Re"]
                    r_im_row = res["values"][ev][sc][meas][g]["spin_summed"][ro]["2Im"]
                    r_re = mp.mpf(r_re_row[0])
                    u_r_cons = mp.mpf(r_re_row[1])
                    u_r_signed = mp.mpf(r_re_row[2])

                    d_rel = o_re - r_re
                    rel_d = abs(d_rel) / abs(o_re) if o_re != 0 else mp.mpf(0)
                    rec = {
                        "ours_2Re": o_ent["two_re"],
                        "ours_u_2Re": o_ent["u_two_re"],
                        "ours_2Im_residual": o_ent["two_im"],
                        "release_2Re": r_re_row[0],
                        "release_u_cons": r_re_row[1],
                        "release_u_signed": r_re_row[2],
                        "release_2Im_zero_rule": r_im_row[8],
                        "diff_ours_minus_release": mp.nstr(d_rel, 6),
                        "rel_diff_release": mp.nstr(rel_d, 6),
                        "sigma_in_u_rel_cons": mp.nstr(abs(d_rel) / u_r_cons, 6) if u_r_cons > 0 else "0",
                        "sigma_in_u_rel_signed": mp.nstr(abs(d_rel) / u_r_signed, 6) if u_r_signed > 0 else "0",
                        "sigma_in_u_ours": mp.nstr(abs(d_rel) / u_o_re, 6) if u_o_re > 0 else "0",
                    }
                    if b_re is not None:
                        d_bl = o_re - b_re
                        rec["orig_blind_2Re"] = mp.nstr(b_re, 17)
                        rec["orig_blind_2Im"] = mp.nstr(b_im, 6)
                        rec["diff_ours_minus_orig_blind"] = mp.nstr(d_bl, 6)
                        rec["rel_diff_orig_blind"] = mp.nstr(abs(d_bl) / abs(o_re), 6) if o_re != 0 else "0"
                        rec["orig_blind_quad_refinement_V2"] = str(blind["quadrature_refinement"][ev]["V2"][bk]["abs_diff_2Re"])
                    if g == "V2" and sc == "mt" and meas == "raw":
                        pu = audit["comparisons"][ev]["by_vertex_mt_raw"]["V2"][bk]
                        pu_val = mp.mpf(str(pu["ours_2Re"]))
                        rec["orig_post_unblind_refined_V2_agg_2Re"] = mp.nstr(pu_val, 17)
                        rec["diff_ours_minus_orig_post_unblind_V2_agg"] = mp.nstr(o_re - pu_val, 6)
                    v2_block[g][ok] = rec
            summary_v2[ev][otag] = v2_block

            v3_block = {}
            for g in V3_GRAPHS + ["V3"]:
                v3_block[g] = {}
                for ro, ok, bk in ORD_MAP:
                    if g == "V3":
                        o_ent = ours["events"][ev]["subsets"]["V3_all8"]["scales_measures"][otag][ok]
                        b_re = mp.mpf(str(blind["events"][ev]["mt_beam"]["by_vertex"]["V3"][meas][bk]["2Re"])) if sc == "mt" else None
                        b_im = mp.mpf(str(blind["events"][ev]["mt_beam"]["by_vertex"]["V3"][meas][bk]["2Im"])) if sc == "mt" else None
                    else:
                        gid = ours["events"][ev]["graphs"][g]["route"]["id"]
                        o_ent = ours["events"][ev]["graphs"][g]["scales_measures"][otag][ok]
                        b_re = mp.mpf(str(blind["events"][ev]["mt_beam"]["by_graph"][gid][meas][bk]["2Re"])) if sc == "mt" else None
                        b_im = mp.mpf(str(blind["events"][ev]["mt_beam"]["by_graph"][gid][meas][bk]["2Im"])) if sc == "mt" else None

                    o_re = mp.mpf(o_ent["two_re"])
                    u_o_re = mp.mpf(o_ent["u_two_re"])
                    r_re_row = res["values"][ev][sc][meas][g]["spin_summed"][ro]["2Re"]
                    r_im_row = res["values"][ev][sc][meas][g]["spin_summed"][ro]["2Im"]
                    r_re = mp.mpf(r_re_row[0])
                    u_r_cons = mp.mpf(r_re_row[1])
                    u_r_signed = mp.mpf(r_re_row[2])

                    d_rel = o_re - r_re
                    rel_d = abs(d_rel) / abs(o_re) if o_re != 0 else mp.mpf(0)
                    rec = {
                        "ours_2Re": o_ent["two_re"],
                        "ours_u_2Re": o_ent["u_two_re"],
                        "ours_2Im_residual": o_ent["two_im"],
                        "release_2Re": r_re_row[0],
                        "release_u_cons": r_re_row[1],
                        "release_u_signed": r_re_row[2],
                        "release_2Re_zero_rule": r_re_row[8],
                        "release_2Im_zero_rule": r_im_row[8],
                        "diff_ours_minus_release": mp.nstr(d_rel, 6),
                        "rel_diff_release": mp.nstr(rel_d, 6),
                        "sigma_in_u_rel_cons": mp.nstr(abs(d_rel) / u_r_cons, 6) if u_r_cons > 0 else "0",
                        "sigma_in_u_rel_signed": mp.nstr(abs(d_rel) / u_r_signed, 6) if u_r_signed > 0 else "0",
                        "sigma_in_u_ours": mp.nstr(abs(d_rel) / u_o_re, 6) if u_o_re > 0 else "0",
                    }
                    if b_re is not None:
                        d_bl = o_re - b_re
                        rec["orig_blind_2Re"] = mp.nstr(b_re, 17)
                        rec["orig_blind_2Im"] = mp.nstr(b_im, 6)
                        rec["diff_ours_minus_orig_blind"] = mp.nstr(d_bl, 6)
                        rec["rel_diff_orig_blind"] = mp.nstr(abs(d_bl) / abs(o_re), 6) if o_re != 0 else "0"
                        rec["diff_orig_blind_minus_release"] = mp.nstr(b_re - r_re, 6)
                        rec["orig_blind_minus_release_in_u_rel_cons"] = mp.nstr(abs(b_re - r_re) / u_r_cons, 6) if u_r_cons > 0 else "0"
                        rec["orig_blind_quad_refinement_V3"] = str(blind["quadrature_refinement"][ev]["V3"][bk]["abs_diff_2Re"])
                    v3_block[g][ok] = rec
            summary_v3[ev][otag] = v3_block

    # =========================================================================
    # 2. PER-HELICITY COMPARISON AGAINST RELEASE graph_helicities.json.gz
    # =========================================================================
    hel_summary = {}
    for ev in ("archived", "authors1TeV"):
        gh_ev = gh[ev]["mt"]["raw"]
        max_abs_v2, max_rel_v2, max_sig_v2 = mp.mpf(0), mp.mpf(0), mp.mpf(0)
        max_abs_v3, max_rel_v3, max_sig_v3 = mp.mpf(0), mp.mpf(0), mp.mpf(0)
        worst_v2, worst_v3 = None, None
        over_1sigma_v2, over_1sigma_v3 = [], []
        for g in V2_GRAPHS + V3_GRAPHS:
            g_dict = gh_ev[g]
            for hlab, o_h in ours["events"][ev]["graphs"][g]["helicities_mt_raw"].items():
                rh = g_dict[hlab]
                for ro, ok, _ in ORD_MAP:
                    o_re = mp.mpf(o_h[ok]["two_re"])
                    o_im = mp.mpf(o_h[ok]["two_im"])
                    r_re_row = rh[ro]["2Re"]
                    r_im_row = rh[ro]["2Im"]
                    r_re = mp.mpf(str(r_re_row[0]))
                    r_im = mp.mpf(str(r_im_row[0]))
                    u_re = mp.mpf(str(r_re_row[1]))
                    u_im = mp.mpf(str(r_im_row[1]))
                    da = mp.hypot(o_re - r_re, o_im - r_im)
                    mag = mp.hypot(o_re, o_im)
                    dr = da / mag if mag > 0 else mp.mpf(0)
                    sig_re = abs(o_re - r_re) / u_re if u_re > 0 else mp.mpf(0)
                    sig_im = abs(o_im - r_im) / u_im if u_im > 0 else mp.mpf(0)
                    sig = max(sig_re, sig_im)
                    if g in V2_GRAPHS:
                        if da > max_abs_v2:
                            max_abs_v2 = da
                        if sig > max_sig_v2:
                            max_sig_v2 = sig
                        if dr > max_rel_v2:
                            max_rel_v2 = dr
                            worst_v2 = [g, hlab, ok, mp.nstr(da, 5), mp.nstr(dr, 5), mp.nstr(sig, 5)]
                        if sig_re > 1:
                            over_1sigma_v2.append([g, hlab, ok, "2Re", mp.nstr(sig_re, 5), mp.nstr(abs(o_re - r_re) / abs(o_re), 5)])
                        if sig_im > 1:
                            over_1sigma_v2.append([g, hlab, ok, "2Im", mp.nstr(sig_im, 5), mp.nstr(abs(o_im - r_im) / abs(o_im), 5)])
                    else:
                        if da > max_abs_v3:
                            max_abs_v3 = da
                        if sig > max_sig_v3:
                            max_sig_v3 = sig
                        if dr > max_rel_v3:
                            max_rel_v3 = dr
                            worst_v3 = [g, hlab, ok, mp.nstr(da, 5), mp.nstr(dr, 5), mp.nstr(sig, 5)]
                        if sig_re > 1:
                            over_1sigma_v3.append([g, hlab, ok, "2Re", mp.nstr(sig_re, 5), mp.nstr(abs(o_re - r_re) / abs(o_re), 5)])
                        if sig_im > 1:
                            over_1sigma_v3.append([g, hlab, ok, "2Im", mp.nstr(sig_im, 5), mp.nstr(abs(o_im - r_im) / abs(o_im), 5)])
        hel_summary[ev] = {
            "V2_128_graph_helicities_4_orders": {
                "max_abs_complex_diff": mp.nstr(max_abs_v2, 5),
                "max_rel_complex_diff": mp.nstr(max_rel_v2, 5),
                "max_sigma_in_release_u": mp.nstr(max_sig_v2, 5),
                "worst_by_rel": worst_v2,
                "count_gt_1_u_rel": len(over_1sigma_v2),
                "cells_gt_1_u_rel": over_1sigma_v2,
            },
            "V3_128_graph_helicities_4_orders": {
                "max_abs_complex_diff": mp.nstr(max_abs_v3, 5),
                "max_rel_complex_diff": mp.nstr(max_rel_v3, 5),
                "max_sigma_in_release_u": mp.nstr(max_sig_v3, 5),
                "worst_by_rel": worst_v3,
                "count_gt_1_u_rel": len(over_1sigma_v3),
                "cells_gt_1_u_rel": over_1sigma_v3,
            },
        }
    print("Per-helicity comparison vs release:", json.dumps(hel_summary, indent=1))

    # =========================================================================
    # 3. CHECK RELEASE V3 THIRD-METHOD MOMENTS vs OUR 50-DIGIT MOMENTS
    # =========================================================================
    # Recall in v3_moments_check.py:
    #   I1[i,j](eps) = int dX x_t^i x_B^j Delta^{-1-eps} (at mu=1, NO Gamma(1+eps)!)
    #   I0(eps)      = int dX Delta^{-eps}               (at mu=1, NO Gamma(eps)!)
    #   Delta = m^2 x_t^2 + a x_t x_A + b x_t x_B + c x_A x_B
    # Compare our Cheng-Wu raw (mu=1) integral for (0,0)|0 and (0,0)|1 against BOTH 'third' and 'producer'!
    from indep_v3_vertex import v3_scalar_integrals_cheng_wu
    from indep_kin import gamma1p_series, load_event, mdot, vsub

    v3_moment_audit = {}
    for ev_name, v3t_data in (("archived", v3t_arch), ("authors1TeV", v3t_1tev)):
        ev_o = load_event(ev_name)
        mt2_o = ev_o["mt2"]
        cfg_rows = []
        for cfg in v3t_data["configs"]:
            parts = cfg["config"].split("|")
            # config: V3|a|b|c  (either a=0 or b=0)
            from fractions import Fraction
            def f2m(s):
                f = Fraction(s)
                return mp.mpf(f.numerator) / mp.mpf(f.denominator)
            a_v, b_v, c_v = f2m(parts[1]), f2m(parts[2]), f2m(parts[3])
            B_v = b_v if a_v == 0 else a_v
            M2_v = mt2_o - B_v
            q2_v = -c_v
            # Compute raw mu=1 J[(0,0)] via our Cheng-Wu (divide out Gamma(1+eps)!)
            J_cw, K_cw = v3_scalar_integrals_cheng_wu(mt2_o, M2_v, q2_v, mp.mpf(1), max_ord=1, h_step="0.04")
            # Remove Gamma(1+eps) = 1 - gamma_E eps + ...:
            # J_cw[2] = I1_0, J_cw[3] = I1_1 - gamma_E * I1_0 => I1_1 = J_cw[3] + gamma_E * I1_0
            I1_0_ours = J_cw[(0, 0)][2]
            I1_1_ours = J_cw[(0, 0)][3] + mp.euler * I1_0_ours
            # Note: in v3_moments_check.py, L = -log(D), so coeff of eps^k is int dX (-log D)^k / k! / D,
            # which equals our raw coeff of (mu^2/D)^eps at mu^2=1!
            r0 = cfg["rows"]["(0, 0)|0"]
            r1 = cfg["rows"]["(0, 0)|1"]
            cfg_rows.append({
                "config": cfg["config"],
                "(0,0)|0": {
                    "ours_50d": mp.nstr(I1_0_ours, 28),
                    "producer": r0["producer"],
                    "third_25d": r0["third"],
                    "rel_ours_vs_producer": mp.nstr(abs(I1_0_ours - mp.mpf(r0["producer"])) / abs(I1_0_ours), 5),
                    "rel_ours_vs_third": mp.nstr(abs(I1_0_ours - mp.mpf(r0["third"])) / abs(I1_0_ours), 5),
                },
                "(0,0)|1": {
                    "ours_50d": mp.nstr(I1_1_ours, 28),
                    "producer": r1["producer"],
                    "third_25d": r1["third"],
                    "rel_ours_vs_producer": mp.nstr(abs(I1_1_ours - mp.mpf(r1["producer"])) / abs(I1_1_ours), 5),
                    "rel_ours_vs_third": mp.nstr(abs(I1_1_ours - mp.mpf(r1["third"])) / abs(I1_1_ours), 5),
                },
            })
        v3_moment_audit[ev_name] = cfg_rows

    print("\nV3 scalar moment (0,0) check vs producer & release third method:")
    for ev_name, rows in v3_moment_audit.items():
        for r in rows:
            print(f"  {ev_name} {r['config'][:25]}...: ord0 rel(prod)={r['(0,0)|0']['rel_ours_vs_producer']}, rel(third)={r['(0,0)|0']['rel_ours_vs_third']} | ord1 rel(prod)={r['(0,0)|1']['rel_ours_vs_producer']}, rel(third)={r['(0,0)|1']['rel_ours_vs_third']}")

    # =========================================================================
    # 4. SUMMARY COVERAGE STATS ACROSS ALL 4 SCALES/MEASURES
    # =========================================================================
    coverage_stats = {}
    for cls_name, block, glist in (("V2", summary_v2, V2_GRAPHS + ["V2"]), ("V3", summary_v3, V3_GRAPHS + ["V3"])):
        max_sig_cons = mp.mpf(0)
        max_sig_signed = mp.mpf(0)
        max_rel = mp.mpf(0)
        worst_cons = None
        for ev in ("archived", "authors1TeV"):
            for otag in ("mt_raw", "mt_exp", "mu1_raw", "mu1_exp"):
                for g in glist:
                    for _, ok, _ in ORD_MAP:
                        rec = block[ev][otag][g][ok]
                        sc = mp.mpf(rec["sigma_in_u_rel_cons"])
                        ss = mp.mpf(rec["sigma_in_u_rel_signed"])
                        rd = mp.mpf(rec["rel_diff_release"])
                        if sc > max_sig_cons:
                            max_sig_cons = sc
                            worst_cons = [ev, otag, g, ok, rec["sigma_in_u_rel_cons"], rec["rel_diff_release"]]
                        if ss > max_sig_signed:
                            max_sig_signed = ss
                        if rd > max_rel:
                            max_rel = rd
        coverage_stats[cls_name] = {
            "max_sigma_in_u_rel_cons": mp.nstr(max_sig_cons, 5),
            "max_sigma_in_u_rel_signed": mp.nstr(max_sig_signed, 5),
            "max_rel_diff_release": mp.nstr(max_rel, 5),
            "worst_cell_cons": worst_cons,
        }
    print("\nSpin-summed coverage stats across ALL 4 (scale, measure) combinations:")
    print(json.dumps(coverage_stats, indent=1))

    out_prelim = {
        "created_utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "pinned_commit": PINNED_COMMIT,
        "frozen_sha256": ours_sha,
        "intermediates_sha256": interm_sha,
        "spin_summed_coverage_all_scales_measures": coverage_stats,
        "summary_v2": summary_v2,
        "summary_v3": summary_v3,
        "helicity_summary": hel_summary,
        "v3_moment_audit": v3_moment_audit,
    }
    (OUTDIR / "unblind_compare_core.json").write_text(json.dumps(out_prelim, indent=2, sort_keys=True) + "\n")
    print(f"Wrote unblind_compare_core.json in {time.perf_counter() - t0:.2f}s")


if __name__ == "__main__":
    main()
