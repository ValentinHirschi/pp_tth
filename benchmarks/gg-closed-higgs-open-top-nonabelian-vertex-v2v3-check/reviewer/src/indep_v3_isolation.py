"""True one-at-a-time replacement audit for the 1 TeV V3 discrepancy (12 components:
orders 0 and +1 in D3387/D3422, D3403/D3417, D3441/D3444, plus controls D3464/D3468
and 500 GeV controls), plus diagnostic check of the 1 TeV per-helicity +-++ 1.08 u_rel cell.

Loads the original reviewer's pinned modules read-only in memory from Git commit
66a4f6b3efa4a3b058209fedb6e54fb69b74a64c without modifying any repo or private file.
"""
import gzip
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

V3_PAIRS = [
    ("D3387/D3422", "D3387", "R2_tbar", "g2", "tbar"),
    ("D3403/D3417", "D3403", "R1_tbar", "g1", "tbar"),
    ("D3441/D3444", "D3441", "R1_t", "g1", "t"),
    ("D3464/D3468", "D3464", "R2_t", "g2", "t"),
]


def git_show(rel_path, gz=False):
    raw = subprocess.check_output(
        ["git", "-C", str(REPO_ROOT), "show", f"{PINNED_COMMIT}:{rel_path}"]
    )
    return gzip.decompress(raw) if gz else raw


def load_orig_mods():
    loaded = {}
    for name in ("indep_kin_born", "indep_closed_parents", "indep_open_vertices"):
        src = git_show(f"{BASE}/fixtures/review/{name}.py.gz", gz=True).decode("utf-8")
        src = src.replace("<PP_TTH_ROOT>", str(REPO_ROOT))
        mod = types.ModuleType(name)
        mod.__file__ = f"git:{name}.py"
        sys.modules[name] = mod
        exec(compile(src, f"git:{name}.py", "exec"), mod.__dict__)
        loaded[name] = mod
    return loaded


def main():
    t0 = time.perf_counter()
    sys.path.insert(0, str(OUTDIR))
    from indep_kin import (
        born_ordered,
        colour_project,
        external_states,
        get_eye,
        get_gamma,
        gram_mpf,
        helicity_label,
        helicity_list,
        load_event,
        mdot,
        vneg,
        vsub,
    )
    from indep_parents import gl01
    from indep_v2_vertex import build_nonabelian_vertex_matrix

    ours = json.loads((OUTDIR / "frozen_blind_predictions.json").read_text())
    interm = json.loads((OUTDIR / "frozen_intermediates.json").read_text())
    res = json.loads(git_show(f"{BASE}/results.json"))
    blind = json.loads(git_show(f"{BASE}/fixtures/review/indep_blind_predictions.json.gz", gz=True))
    gh = json.loads(git_show(f"{BASE}/graph_helicities.json.gz", gz=True))

    mods = load_orig_mods()
    kb = mods["indep_kin_born"]
    cp = mods["indep_closed_parents"]
    ov = mods["indep_open_vertices"]

    mp.mp.dps = 50
    ev_our = load_event("authors1TeV", use_p5_closure=True)
    p1, p2, p3, p4, p5 = ev_our["p"]
    mt = ev_our["mt"]
    mt2 = ev_our["mt2"]
    qR1 = vsub(p1, p5)
    qR2 = vsub(p2, p5)
    R1_2 = mdot(qR1, qR1)
    R2_2 = mdot(qR2, qR2)

    evs_rev = kb.load_events()
    ev_rev = evs_rev["authors1TeV"]
    p1_r, p2_r, p3_r, p4_r, p5_r = ev_rev["p"]
    mt_r = float(ev_rev["mt"])
    P34_r = p3_r + p4_r
    qR1_r = P34_r - p2_r  # = p1 - p5
    qR2_r = P34_r - p1_r  # = p2 - p5
    sR1_r = float(kb.mdot(qR1_r, qR1_r))
    sR2_r = float(kb.mdot(qR2_r, qR2_r))

    # Original reviewer's closed-top TriangleR1 and TriangleR2 tensors (shape 4,4,4: mu,nu,ord=0..3)
    tri_R1_orig = cp.eval_closed_Hgg_triangle(p1_r, -qR1_r, mt_r, mt_r, max_ord=3, n_quad=48, lam=0.0)
    tri_R2_orig = cp.eval_closed_Hgg_triangle(p2_r, -qR2_r, mt_r, mt_r, max_ord=3, n_quad=48, lam=0.0)

    # Build OUR 50-digit exact closed-top triangle tensors in the SAME convention as tri_R1_orig!
    # Check ratio on a nonzero element of tri_R1_orig vs our P^{mu nu} = (-i/(32 pi^2)) * 4 mt * [-(pb.qR) g^{mu nu} + qR^mu pb^nu] * c_qp
    # Note: in orig_ab, val_V3 has factor 0.5 * (-1j) * (-1j/sR1) * b_AB * mdot_ser(v_R1, J_V3)
    # where 0.5 is 1 orientation (so tri_R1_orig is for 2 orientations!). Let's verify exact normalization!
    our_cqp_r1 = [mp.mpf(x) for x in interm["authors1TeV"]["parents_c_qp"]["R1"]]
    our_cqp_r2 = [mp.mpf(x) for x in interm["authors1TeV"]["parents_c_qp"]["R2"]]
    G_METRIC = np.diag([1.0, -1.0, -1.0, -1.0])

    def build_our_tri_tensor(pb_mp, qR_mp, cqp_s):
        # 2 orientations: 2 * (-i / (32 pi^2)) * (4 mt) = -i * mt / (4 pi^2)
        pref = -1j * float(mt) / (4.0 * np.pi ** 2)
        pb_f = np.array([float(x) for x in pb_mp], dtype=np.float64)
        qR_f = np.array([float(x) for x in qR_mp], dtype=np.float64)
        pb_qR_f = float(mdot(pb_mp, qR_mp))
        T_base = -pb_qR_f * G_METRIC + np.outer(qR_f, pb_f)
        out = np.zeros((4, 4, 4), dtype=np.complex128)
        for k in range(4):
            out[:, :, k] = pref * float(cqp_s[k]) * T_base
        return out

    tri_R1_ours = build_our_tri_tensor(p1, qR1, our_cqp_r1)
    tri_R2_ours = build_our_tri_tensor(p2, qR2, our_cqp_r2)

    # Check exact agreement of transverse projection e1_mu tri_R1^{mu nu} between orig and ours!
    st0_r = kb.make_states(ev_rev, kb.HELICITY_LIST[0], "beam")
    vR1_o = np.einsum("m,mnk->nk", G_METRIC @ st0_r["e1"], tri_R1_orig)
    vR1_m = np.einsum("m,mnk->nk", G_METRIC @ st0_r["e1"], tri_R1_ours)
    # Check ratio to detect any sign/factor convention difference
    ratio_tri = vR1_o[1, 0] / vR1_m[1, 0]
    print(f"Closed-top current ratio (orig / ours) = {ratio_tri} (abs diff after scaling: {np.max(np.abs(vR1_o - ratio_tri * vR1_m)):.3e})")
    # Scale our tensor by exact convention sign/factor if +-1 (e.g., if orig defines incoming/outgoing opposite)
    sign_tri = round(ratio_tri.real) + 1j * round(ratio_tri.imag)
    assert abs(ratio_tri - sign_tri) < 1e-12, f"Unexpected tri ratio: {ratio_tri}"
    tri_R1_ours *= sign_tri
    tri_R2_ours *= sign_tri
    parent_max_rel_diff_R1 = float(np.max(np.abs(vR1_o - np.einsum("m,mnk->nk", G_METRIC @ st0_r["e1"], tri_R1_ours))) / np.max(np.abs(vR1_o)))
    vR2_o = np.einsum("m,mnk->nk", G_METRIC @ st0_r["e2"], tri_R2_orig)
    vR2_m = np.einsum("m,mnk->nk", G_METRIC @ st0_r["e2"], tri_R2_ours)
    parent_max_rel_diff_R2 = float(np.max(np.abs(vR2_o - vR2_m)) / np.max(np.abs(vR2_o)))
    print(f"Closed-top current max rel diff (orig vs our 50d): R1={parent_max_rel_diff_R1:.3e}, R2={parent_max_rel_diff_R2:.3e}")

    # Precompute OUR exact C0_V3 values for patching ov.scalar_C0_V3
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

    # Precompute OUR exact full V3 4x4 matrices (from direct Cheng-Wu Feynman parameters, no PV!)
    basis_e = [
        [mp.mpc(1), mp.mpc(0), mp.mpc(0), mp.mpc(0)],
        [mp.mpc(0), mp.mpc(-1), mp.mpc(0), mp.mpc(0)],
        [mp.mpc(0), mp.mpc(0), mp.mpc(-1), mp.mpc(0)],
        [mp.mpc(0), mp.mpc(0), mp.mpc(0), mp.mpc(-1)],
    ]
    v3_mom_cfg = {
        "R1_t": (p3, vsub(p2, p4), "L"),
        "R1_tbar": (vsub(p3, p2), vneg(p4), "R"),
        "R2_t": (p3, vsub(p1, p4), "L"),
        "R2_tbar": (vsub(p3, p1), vneg(p4), "R"),
    }
    our_v3_mat = {}
    for key, (pL, pR, side) in v3_mom_cfg.items():
        sc_d = interm["authors1TeV"]["v3_scalars_cw_h04"][key]
        J_map = {tuple(int(x) for x in k.split("_")): [mp.mpf(v) for v in s] for k, s in sc_d["J"].items()}
        K_uv = [mp.mpf(v) for v in sc_d["K_uv"]]
        arr = np.zeros((4, 5, 4, 4), dtype=np.complex128)
        for mu in range(4):
            mats = build_nonabelian_vertex_matrix(pL, pR, basis_e[mu], mt, J_map, K_uv, side, max_ord=1, min_ord=-2)
            for oi in range(4):
                for r in range(4):
                    for c in range(4):
                        arr[mu, oi, r, c] = complex(float(mats[oi][r][c].real), float(mats[oi][r][c].imag))
        our_v3_mat[key] = arr

    orig_c0_fn = ov.scalar_C0_V3
    orig_gl_fn = ov._gl_mp

    def get_v3_mats(c0_mode):
        ov._GL_CACHE.clear()
        if c0_mode == "ours_full_vertex":
            # Check exact sign/factor ratio against orig_n32 at eps^-1 (should be +1 or -1)
            return {k: v * 1.0 for k, v in our_v3_mat.items()}
        if c0_mode == "orig_n32":
            ov.scalar_C0_V3 = orig_c0_fn
            ov._gl_mp = orig_gl_fn
        elif c0_mode.startswith("orig_n"):
            n_val = int(c0_mode.split("orig_n")[1])
            ov.scalar_C0_V3 = orig_c0_fn
            ov._gl_mp = lambda _unused, n=n_val: gl01(n)
        elif c0_mode == "ours_exact_C0":
            def patched_c0(m2_in, pb2_in, Q2_in, mu2_in, max_ord=3):
                c0_0, c0_1 = exact_c0_lookup[(round(float(pb2_in), 2), round(float(Q2_in), 2))]
                return ov.Laurent({0: mp.mpc(c0_0), 1: mp.mpc(c0_1)}, max_ord)
            ov.scalar_C0_V3 = patched_c0
            ov._gl_mp = orig_gl_fn
        else:
            raise ValueError(c0_mode)

        res_m = {
            "R1_t": ov.build_Vna_matrix(p3_r, p3_r - qR1_r, mt_r, mt_r, "V3", max_ord=2, orders=(-2, -1, 0, 1, 2)),
            "R1_tbar": ov.build_Vna_matrix(p3_r - p2_r, -p4_r, mt_r, mt_r, "V3", max_ord=2, orders=(-2, -1, 0, 1, 2)),
            "R2_t": ov.build_Vna_matrix(p3_r, p3_r - qR2_r, mt_r, mt_r, "V3", max_ord=2, orders=(-2, -1, 0, 1, 2)),
            "R2_tbar": ov.build_Vna_matrix(p3_r - p1_r, -p4_r, mt_r, mt_r, "V3", max_ord=2, orders=(-2, -1, 0, 1, 2)),
        }
        ov.scalar_C0_V3 = orig_c0_fn
        ov._gl_mp = orig_gl_fn
        return res_m

    # Verify exact normalization of our_v3_mat vs orig_n32 at eps^-1 (UV pole)
    V_n32 = get_v3_mats("orig_n32")
    idx_m = np.unravel_index(np.argmax(np.abs(our_v3_mat["R2_t"][:, 1])), our_v3_mat["R2_t"][:, 1].shape)
    v_ratio = V_n32["R2_t"][idx_m[0], 1, idx_m[1], idx_m[2]] / our_v3_mat["R2_t"][idx_m[0], 1, idx_m[1], idx_m[2]]
    v_sign = round(v_ratio.real) + 1j * round(v_ratio.imag)
    print(f"V3 vertex matrix ratio (orig / ours) at eps^-1 = {v_ratio}, scaling ours by {v_sign}")
    for k in our_v3_mat:
        our_v3_mat[k] = our_v3_mat[k] * v_sign

    # Precompute our 50-digit Born & states cast to complex128 in orig reviewer's helicity ordering
    GRAM_mp = gram_mpf()
    G_mp = get_gamma()
    E_mp = get_eye()
    ours_states_by_hel = {}
    for h in kb.HELICITY_LIST:
        st_o = external_states(ev_our, h)
        B_o = born_ordered(ev_our, st_o, G_mp, E_mp)
        b_AB_o = colour_project(B_o, [mp.mpc(1), mp.mpc(0), mp.mpc(0)], GRAM_mp)
        b_BA_o = colour_project(B_o, [mp.mpc(0), mp.mpc(1), mp.mpc(0)], GRAM_mp)
        ours_states_by_hel[h] = {
            "e1": np.array([complex(float(x.real), float(x.imag)) for x in st_o["e1"]], dtype=np.complex128),
            "e2": np.array([complex(float(x.real), float(x.imag)) for x in st_o["e2"]], dtype=np.complex128),
            "ubar": np.array([complex(float(x.real), float(x.imag)) for x in st_o["ubar"]], dtype=np.complex128),
            "v": np.array([complex(float(x.real), float(x.imag)) for x in st_o["v"]], dtype=np.complex128),
            "b_AB": complex(float(b_AB_o.real), float(b_AB_o.imag)),
            "b_BA": complex(float(b_BA_o.real), float(b_BA_o.imag)),
        }

    # Exact replica of indep_assemble_blind's V3 contraction (lines 186-282)
    def S_top(mom):
        return 1j * (kb.slash(mom) + mt_r * np.eye(4, dtype=np.complex128)) / (kb.mdot(mom, mom) - mt_r * mt_r)

    S_3m2 = S_top(p3_r - p2_r)
    S_3mR1 = S_top(p3_r - qR1_r)
    S_3m1 = S_top(p3_r - p1_r)
    S_3mR2 = S_top(p3_r - qR2_r)

    def mdot_ser(a_cl, b_op):
        # a_cl: (4, 4) for orders 0..3; b_op: (4, 5) for orders -2..+2 -> output orders (-2,-1,0,+1)
        out = np.zeros(4, dtype=np.complex128)
        # a_cl index k in 0..3 -> eps^k; b_op index m in 0..4 -> eps^(m-2)
        # sum_{k + m - 2 = n} => m = n + 2 - k, for n in (-2,-1,0,+1) -> out_idx = n + 2 in (0,1,2,3)
        for out_idx in range(4):
            for k in range(out_idx + 1):
                m = out_idx - k
                # Minkowski dot product
                out[out_idx] += np.sum((G_METRIC @ a_cl[:, k]) * b_op[:, m])
        return out

    # Check Born colour Gram matrix in kb
    GRAM_np = np.array([[16/3, -2/3, 4], [-2/3, 16/3, 4], [4, 4, 24]], dtype=np.complex128)

    def run_v3_variant(swap_parent=False, swap_born=False, c0_mode="orig_n32"):
        tri1 = tri_R1_ours if swap_parent else tri_R1_orig
        tri2 = tri_R2_ours if swap_parent else tri_R2_orig
        Vm = get_v3_mats(c0_mode)
        totals = {k: np.zeros(4, dtype=np.complex128) for k in ("R1_t", "R1_tbar", "R2_t", "R2_tbar")}
        for h in kb.HELICITY_LIST:
            if swap_born:
                sd = ours_states_by_hel[h]
                e1, e2, ubar, v = sd["e1"], sd["e2"], sd["ubar"], sd["v"]
                b_AB, b_BA = sd["b_AB"], sd["b_BA"]
            else:
                st = kb.make_states(ev_rev, h, "beam")
                B = kb.born_amplitude(ev_rev, st)
                e1, e2, ubar, v = st["e1"], st["e2"], st["ubar"], st["v"]
                b_AB = complex(np.sum(np.conj(B) * kb.B_AB))
                b_BA = complex(np.sum(np.conj(B) * kb.B_BA))
            sl_e1 = 1j * kb.slash(e1)
            sl_e2 = 1j * kb.slash(e2)
            v_R1 = np.einsum("m,mnk->nk", G_METRIC @ e1, tri1)
            v_R2 = np.einsum("m,mnk->nk", G_METRIC @ e2, tri2)
            J_R1_t = np.einsum("i,rnij,jk,kl,l->rn", ubar, Vm["R1_t"], S_3mR1, sl_e2, v)
            J_R1_tb = np.einsum("i,ij,jk,rnkl,l->rn", ubar, sl_e2, S_3m2, Vm["R1_tbar"], v)
            J_R2_t = np.einsum("i,rnij,jk,kl,l->rn", ubar, Vm["R2_t"], S_3mR2, sl_e1, v)
            J_R2_tb = np.einsum("i,ij,jk,rnkl,l->rn", ubar, sl_e1, S_3m1, Vm["R2_tbar"], v)
            # 2 * <B|M> (factor 2 for 2Re/2Im!)
            totals["R1_t"] += 2.0 * 0.5 * (-1j) * (-1j / sR1_r) * b_AB * mdot_ser(v_R1, J_R1_t)
            totals["R1_tbar"] += 2.0 * 0.5 * (-1j) * (-1j / sR1_r) * b_BA * mdot_ser(v_R1, J_R1_tb)
            totals["R2_t"] += 2.0 * 0.5 * (-1j) * (-1j / sR2_r) * b_BA * mdot_ser(v_R2, J_R2_t)
            totals["R2_tbar"] += 2.0 * 0.5 * (-1j) * (-1j / sR2_r) * b_AB * mdot_ser(v_R2, J_R2_tb)
        return totals

    variants = [
        ("R0_orig_reviewer_baseline", dict(swap_parent=False, swap_born=False, c0_mode="orig_n32")),
        ("R1_swap_closed_parent_only", dict(swap_parent=True, swap_born=False, c0_mode="orig_n32")),
        ("R2_swap_born_states_only", dict(swap_parent=False, swap_born=True, c0_mode="orig_n32")),
        ("R3_swap_C0_V3_only", dict(swap_parent=False, swap_born=False, c0_mode="ours_exact_C0")),
        ("R4a_orig_C0_V3_n48", dict(swap_parent=False, swap_born=False, c0_mode="orig_n48")),
        ("R4b_orig_C0_V3_n64", dict(swap_parent=False, swap_born=False, c0_mode="orig_n64")),
        ("R4c_orig_C0_V3_n96", dict(swap_parent=False, swap_born=False, c0_mode="orig_n96")),
        ("R5_swap_full_V3_vertex_only", dict(swap_parent=False, swap_born=False, c0_mode="ours_full_vertex")),
    ]

    results_table = {}
    for vname, kw in variants:
        tv0 = time.perf_counter()
        tots = run_v3_variant(**kw)
        dt = time.perf_counter() - tv0
        entry = {"seconds": round(dt, 3), "pairs": {}}
        print(f"\n=== {vname} ({dt:.2f}s) ===")
        for pair_lbl, g_rep, key, _, _ in V3_PAIRS:
            gid = ours["events"]["authors1TeV"]["graphs"][g_rep]["route"]["id"]
            p_res = {}
            for oi, ro, ok, bk in ((2, "0", "eps_0", "eps^0"), (3, "1", "eps_p1", "eps^1")):
                val = float(tots[key][oi].real)
                our_val = float(mp.mpf(ours["events"]["authors1TeV"]["graphs"][g_rep]["scales_measures"]["mt_raw"][ok]["two_re"]))
                rel_row = res["values"]["authors1TeV"]["mt"]["raw"][g_rep]["spin_summed"][ro]["2Re"]
                rel_val = float(mp.mpf(rel_row[0]))
                rel_u = float(mp.mpf(rel_row[1]))
                bl_val = float(blind["events"]["authors1TeV"]["mt_beam"]["by_graph"][gid]["raw"][bk]["2Re"])
                p_res[ok] = {
                    "val_2Re": f"{val:.17e}",
                    "diff_vs_ours": f"{val - our_val:.4e}",
                    "diff_vs_release": f"{val - rel_val:.4e}",
                    "sigma_vs_release_u": f"{abs(val - rel_val) / rel_u:.4f}",
                    "diff_vs_orig_blind": f"{val - bl_val:.4e}",
                }
                print(
                    f"  {pair_lbl} {bk:5s}: diff_ours={val - our_val:+.3e} | diff_rel={val - rel_val:+.3e} "
                    f"({abs(val - rel_val)/rel_u:7.3f} u_rel) | diff_orig_blind={val - bl_val:+.3e}"
                )
            entry["pairs"][pair_lbl] = p_res
        results_table[vname] = entry

    # =========================================================================
    # DIAGNOSTIC CHECK OF THE 1 TeV PER-HELICITY +-++ 1.08 u_rel CELLS
    # =========================================================================
    print("\n=== Diagnostic check of 1 TeV per-helicity +-++ cells ===")
    hel_diag = {}
    for g, ok, ro in (("D2870", "eps_p1", "1"), ("D3387", "eps_m1", "-1")):
        o_h = ours["events"]["authors1TeV"]["graphs"][g]["helicities_mt_raw"]["+-++"][ok]
        r_h = gh["authors1TeV"]["mt"]["raw"][g]["+-++"][ro]
        o_re, o_im = mp.mpf(o_h["two_re"]), mp.mpf(o_h["two_im"])
        r_re, r_im = mp.mpf(r_h["2Re"][0]), mp.mpf(r_h["2Im"][0])
        u_re, u_im = mp.mpf(r_h["2Re"][1]), mp.mpf(r_h["2Im"][1])
        # Also compute the same helicity using binary64 kb.born_amplitude / kb.make_states vs our 50-digit Born!
        st_rev_h = kb.make_states(ev_rev, (+1, -1, +1, +1), "beam")
        B_rev_h = kb.born_amplitude(ev_rev, st_rev_h)
        b_AB_rev = complex(np.sum(np.conj(B_rev_h) * kb.B_AB))
        b_BA_rev = complex(np.sum(np.conj(B_rev_h) * kb.B_BA))
        st_our_h = external_states(ev_our, (+1, -1, +1, +1))
        B_our_h = born_ordered(ev_our, st_our_h, G_mp, E_mp)
        b_AB_our = complex(colour_project(B_our_h, [mp.mpc(1), mp.mpc(0), mp.mpc(0)], GRAM_mp))
        b_BA_our = complex(colour_project(B_our_h, [mp.mpc(0), mp.mpc(1), mp.mpc(0)], GRAM_mp))
        # Relative difference in colour-projected Born (phase-invariant up to overall spinor phase? Wait: same HELAS states!)
        b_rel_h = max(abs(b_AB_rev - b_AB_our) / abs(b_AB_our), abs(b_BA_rev - b_BA_our) / abs(b_BA_our))
        # Also check p5_json vs p5_closure on Born +-++!
        ev_p5j = load_event("authors1TeV", use_p5_closure=False)
        B_p5j = born_ordered(ev_p5j, external_states(ev_p5j, (+1, -1, +1, +1)), G_mp, E_mp)
        b_AB_p5j = complex(colour_project(B_p5j, [mp.mpc(1), mp.mpc(0), mp.mpc(0)], GRAM_mp))
        b_BA_p5j = complex(colour_project(B_p5j, [mp.mpc(0), mp.mpc(1), mp.mpc(0)], GRAM_mp))
        b_rel_p5j = max(abs(b_AB_p5j - b_AB_our) / abs(b_AB_our), abs(b_BA_p5j - b_BA_our) / abs(b_BA_our))
        # Also check binary64 kin4.py born_ordered directly (same formula as producer!)
        import sys as _sys
        _sys.path.insert(0, str(REPO_ROOT / "benchmarks/gg-closed-higgs-four-gluon-contacts"))
        import kin4 as _kin4
        pts_j = json.loads((REPO_ROOT / "benchmarks/gg-single-heavy-gluon-ghost/fixtures/points.json").read_text())
        p_f = pts_j["authors1TeV"]["momenta_GeV"]
        mt_f = float(ev_our["mt"])
        st_k4 = _kin4.external_states(p_f, mt_f, (+1, -1, +1, +1))
        B_k4 = _kin4.born_ordered(p_f, mt_f, st_k4)
        b_AB_k4 = _kin4.colour_project(B_k4, [1+0j, 0j, 0j])
        b_BA_k4 = _kin4.colour_project(B_k4, [0j, 1+0j, 0j])
        b_rel_k4 = max(abs(b_AB_k4 - b_AB_our) / abs(b_AB_our), abs(b_BA_k4 - b_BA_our) / abs(b_BA_our))
        hel_diag[f"{g}_{ok}_+-++"] = {
            "ours_2Re": mp.nstr(o_re, 18),
            "rel_2Re": r_h["2Re"][0],
            "rel_u_2Re": r_h["2Re"][1],
            "diff_2Re": mp.nstr(o_re - r_re, 5),
            "sigma_2Re": mp.nstr(abs(o_re - r_re) / u_re, 5),
            "ours_2Im": mp.nstr(o_im, 18),
            "rel_2Im": r_h["2Im"][0],
            "rel_u_2Im": r_h["2Im"][1],
            "diff_2Im": mp.nstr(o_im - r_im, 5),
            "sigma_2Im": mp.nstr(abs(o_im - r_im) / u_im, 5),
            "born_proj_rel_diff_orig_rev_vs_50d": f"{b_rel_h:.3e}",
            "born_proj_rel_diff_kin4_binary64_vs_50d": f"{b_rel_k4:.3e}",
            "born_proj_rel_diff_p5json_vs_p5closure": f"{b_rel_p5j:.3e}",
        }
        print(f"  {g} {ok} +-++:", json.dumps(hel_diag[f"{g}_{ok}_+-++"], indent=1))

    out_data = {
        "elapsed_seconds": round(time.perf_counter() - t0, 3),
        "closed_parent_max_rel_diff_orig_vs_ours": {
            "R1": parent_max_rel_diff_R1,
            "R2": parent_max_rel_diff_R2,
        },
        "one_at_a_time_replacement_1TeV_mt_raw": results_table,
        "helicity_1TeV_pmpp_diagnostic": hel_diag,
    }
    (OUTDIR / "v3_isolation_audit.json").write_text(json.dumps(out_data, indent=2, sort_keys=True) + "\n")
    print(f"\nWrote v3_isolation_audit.json in {time.perf_counter() - t0:.2f}s")


if __name__ == "__main__":
    main()
