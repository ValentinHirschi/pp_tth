#!/usr/bin/env python3
"""
Step 1 (PRE-COMPARISON): Independent high-precision 3t1g Class-D open-top box campaign.
Unblinded follow-up to ae36ad8202b19c601d31946b49149e01ccf12c89, governed by frozen protocol
protocol/pre_comparison_protocol.json.

Produces and SHA-256 freezes results/independent_3t1g_frozen.json BEFORE any comparison
against either the public release or the first independent review.

Uses at most 2 local single-threaded workers with BLAS/OpenMP pinned to 1 thread.
Zero dependence on OneLOop, COLLIER, Passarino-Veltman, or producer code.
"""
import concurrent.futures
import datetime
import hashlib
import json
import math
import os
import pathlib
import subprocess
import sys
import time
from fractions import Fraction

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"

import mpmath as mp

mp.mp.dps = 50

REPO = pathlib.Path("<REPO>")
W = REPO / "checks/native-campaign/post-maintenance-20261209T0909Z"
E = W / "gg-closed-higgs-open-top-boxes-3t1g-cut-refinement-<TOKEN>"
BIN = E / "src/box3t1g_hp"

sys.path.insert(0, str(E / "src"))
import box3t1g_mp50 as m50

PAIRS_3T1G = [
    {"ids": ["D4813", "D4836"], "placement": 1, "placement_name": "g1H", "ord": 1, "priority": 1},
    {"ids": ["D4819", "D4842"], "placement": 1, "placement_name": "g1H", "ord": 2, "priority": 1},
    {"ids": ["D4794", "D4838"], "placement": 2, "placement_name": "g2H", "ord": 1, "priority": 2},
    {"ids": ["D4800", "D4846"], "placement": 2, "placement_name": "g2H", "ord": 2, "priority": 2},
]


def sha256_file(path):
    return hashlib.sha256(pathlib.Path(path).read_bytes()).hexdigest()


def f2mp_binary64(x):
    fr = Fraction(x)
    return mp.mpf(fr.numerator) / mp.mpf(fr.denominator)


def f2s_binary64(x):
    return mp.nstr(f2mp_binary64(x), 42)


def f2s_decimal(x):
    return mp.nstr(mp.mpf(str(x)), 42)


def make_chart(pt, chart_name):
    """Build exact 42-digit string inputs for the requested kinematic chart."""
    if chart_name == "primary_binary64":
        p = [[f2s_binary64(c) for c in v] for v in pt["momenta_GeV"]]
        mt_mp = f2mp_binary64(pt["mt_GeV"])
        mh_mp = f2mp_binary64(pt["mh_GeV"])
    elif chart_name == "mt175_exact":
        p = [[f2s_binary64(c) for c in v] for v in pt["momenta_GeV"]]
        mt_mp = mp.mpf("175.0")
        mh_mp = f2mp_binary64(pt["mh_GeV"])
    elif chart_name == "p5_conserved":
        p_mp = [[f2mp_binary64(c) for c in v] for v in pt["momenta_GeV"]]
        p5_c = [p_mp[0][i] + p_mp[1][i] - p_mp[2][i] - p_mp[3][i] for i in range(4)]
        p_mp[4] = p5_c
        p = [[mp.nstr(c, 42) for c in v] for v in p_mp]
        mt_mp = f2mp_binary64(pt["mt_GeV"])
        mh2_c = p5_c[0]**2 - p5_c[1]**2 - p5_c[2]**2 - p5_c[3]**2
        mh_mp = mp.sqrt(mh2_c)
    elif chart_name == "decimal_parse":
        p = [[f2s_decimal(c) for c in v] for v in pt["momenta_GeV"]]
        mt_mp = mp.mpf(str(pt["mt_GeV"]))
        mh_mp = mp.mpf(str(pt["mh_GeV"]))
    elif chart_name == "mt_plus_1pct":
        p = [[f2s_binary64(c) for c in v] for v in pt["momenta_GeV"]]
        mt_mp = f2mp_binary64(pt["mt_GeV"]) * mp.mpf("1.01")
        mh_mp = f2mp_binary64(pt["mh_GeV"])
    elif chart_name == "exact_onshell_test":
        # Construct an exact on-shell, exact momentum-conserving chart from p1, p2, spatial p3, spatial p4
        # to verify Cutkosky vs Method B to 30+ digits without fixture 1e-16 on-shellness defect!
        p_mp = [[f2mp_binary64(c) for c in v] for v in pt["momenta_GeV"]]
        mt_mp = f2mp_binary64(pt["mt_GeV"])
        mt2_mp = mt_mp * mt_mp
        p1_ = [p_mp[0][0], mp.mpf(0), mp.mpf(0), p_mp[0][0]]
        p2_ = [p_mp[1][0], mp.mpf(0), mp.mpf(0), -p_mp[1][0]]
        p3_ = [mp.sqrt(mt2_mp + p_mp[2][1]**2 + p_mp[2][2]**2 + p_mp[2][3]**2), p_mp[2][1], p_mp[2][2], p_mp[2][3]]
        p4_ = [mp.sqrt(mt2_mp + p_mp[3][1]**2 + p_mp[3][2]**2 + p_mp[3][3]**2), p_mp[3][1], p_mp[3][2], p_mp[3][3]]
        p5_ = [p1_[i] + p2_[i] - p3_[i] - p4_[i] for i in range(4)]
        mh2_ = p5_[0]**2 - p5_[1]**2 - p5_[2]**2 - p5_[3]**2
        mh_mp = mp.sqrt(mh2_)
        p = [[mp.nstr(c, 42) for c in v] for v in (p1_, p2_, p3_, p4_, p5_)]
    else:
        raise ValueError(chart_name)

    return {
        "p": p,
        "mt": mp.nstr(mt_mp, 42),
        "mh": mp.nstr(mh_mp, 42),
        "mt2": mp.nstr(mt_mp * mt_mp, 42),
        "mt_mp": mt_mp,
        "mh_mp": mh_mp,
    }


def fmt_task(prec, chart, pl, ord_, method, n1, n2,
             mu2=None, r1_ref=None, r2_ref=None, evan=0,
             ew=0.8, eu=0.8, a1=0.5, ts=3.0, i0=-1):
    p = chart["p"]
    mu2_s = chart["mt2"] if mu2 is None else mu2
    r1_s = p[1] if r1_ref is None else r1_ref
    r2_s = p[0] if r2_ref is None else r2_ref
    return "\n".join([
        str(prec),
        " ".join(p[0]), " ".join(p[1]), " ".join(p[2]), " ".join(p[3]), " ".join(p[4]),
        f"{chart['mt']} {chart['mh']} {mu2_s}",
        " ".join(r1_s), " ".join(r2_s),
        f"{pl} {ord_} {evan} {method} {n1} {n2} {ew} {eu} {a1} {ts} {i0}",
    ]) + "\n"


def run_cpp_batch(task_list):
    """Run a list of (key, task_stdin_str) through a single box3t1g_hp invocation."""
    inp = "".join(t for _, t in task_list)
    out = subprocess.check_output([str(BIN)], input=inp, text=True)
    lines = out.strip().splitlines()
    assert len(lines) == len(task_list), f"Expected {len(task_list)} lines, got {len(lines)}"
    return {k: json.loads(line) for (k, _), line in zip(task_list, lines)}


def parse_cpx(pair_str):
    return mp.mpc(mp.mpf(pair_str[0]), mp.mpf(pair_str[1]))


def rel_cpx(a, b):
    return float(abs(a - b) / max(abs(b), mp.mpf("1e-45")))


def rel_comp(a, b):
    dr = float(abs(a.real - b.real) / max(abs(b.real), mp.mpf("1e-45")))
    di = float(abs(a.imag - b.imag) / max(abs(b.imag), mp.mpf("1e-45")))
    dc = float(abs(a - b) / max(abs(b), mp.mpf("1e-45")))
    return {"rel_2Re": dr, "rel_2Im": di, "rel_complex": dc,
            "abs_2Re": float(abs(a.real - b.real)), "abs_2Im": float(abs(a.imag - b.imag)),
            "abs_complex": float(abs(a - b))}


def verify_fixture_furry_mapping():
    """Re-verify directed IDs and exact Furry reversal directly from checks/two-loop-gg-full-labelled.json."""
    cen = json.loads((REPO / "checks/two-loop-gg-full-labelled.json").read_text())
    by_name = {r["name"]: r for r in cen["routes"]}
    verified = []
    for pr in PAIRS_3T1G:
        g1, g2 = pr["ids"]
        r1, r2 = by_name[g1], by_name[g2]
        def extract_dirs(r):
            ext_v = r["external_vertices"]
            emap = {e["edge"]: e for e in r["edges"]}
            ctl = [f for f in r["fermions"] if len(f["external"]) == 0][0]
            otl = [f for f in r["fermions"] if len(f["external"]) > 0][0]
            ctl_vs = {emap[eid][k] for eid in ctl["edges"] if eid in emap for k in ("source", "target")}
            g_on_ctl = "g1" if ext_v[0] in ctl_vs else "g2"
            bridge = [e for e in r["edges"] if e["pdg"] == 21 and ((e["source"] in ctl_vs) != (e["target"] in ctl_vs))][0]
            b_open_v = bridge["target"] if bridge["source"] in ctl_vs else bridge["source"]
            b_ctl_v = bridge["source"] if bridge["source"] in ctl_vs else bridge["target"]
            other_g_v = ext_v[1] if g_on_ctl == "g1" else ext_v[0]
            ol = {ext_v[2]: "t", ext_v[3]: "tbar", other_g_v: ("g2" if g_on_ctl == "g1" else "g1"), b_open_v: "q"}
            cl = {ext_v[4]: "H", (ext_v[0] if g_on_ctl == "g1" else ext_v[1]): g_on_ctl, b_ctl_v: "q"}
            open_edges = sorted((ol[emap[eid]["source"]], ol[emap[eid]["target"]]) for eid in otl["edges"] if eid in emap)
            ctl_edges = sorted((cl[emap[eid]["source"]], cl[emap[eid]["target"]]) for eid in ctl["edges"] if eid in emap)
            return g_on_ctl + "H", open_edges, ctl_edges
        pl1, o1, c1 = extract_dirs(r1)
        pl2, o2, c2 = extract_dirs(r2)
        c1_rev = sorted((b, a) for a, b in c1)
        assert pl1 == pl2 == pr["placement_name"]
        assert o1 == o2, f"Open-top box mismatch between {g1} and {g2}!"
        assert c2 == c1_rev, f"Closed-top loop not exact reversal between {g1} and {g2}!"
        verified.append({
            "ids": [g1, g2],
            "route_hashes": [r1["id"], r2["id"]],
            "placement": pl1,
            "open_top_edges": o1,
            "closed_top_dir_first": c1,
            "closed_top_dir_partner": c2,
            "exact_furry_reversal_confirmed": True,
        })
    return verified


def scale_and_measure_transforms(M_m1, M_0, mt2_mp):
    """Exact 50-digit raw/exp x mu=mt/mu^2=1 transforms for 3t1g (M_{-2} = 0 exact)."""
    two_ge = 2 * mp.euler
    two_L = 2 * mp.log(mp.mpf(1) / mt2_mp)  # 2 ln(1 / mt^2)
    out = {}
    # raw_mu_mt
    out["raw_mu_mt"] = {
        "eps-2": [mp.mpf(0), mp.mpf(0)],
        "eps-1": [M_m1.real, M_m1.imag],
        "eps0":  [M_0.real, M_0.imag],
    }
    # exp_mu_mt: multiply by 1 + 2*gamma_E*eps
    M_0_exp_mt = M_0 + two_ge * M_m1
    out["exp_mu_mt"] = {
        "eps-2": [mp.mpf(0), mp.mpf(0)],
        "eps-1": [M_m1.real, M_m1.imag],
        "eps0":  [M_0_exp_mt.real, M_0_exp_mt.imag],
    }
    # raw_mu2_1: multiply by 1 + 2*ln(1/mt^2)*eps
    M_0_raw_1 = M_0 + two_L * M_m1
    out["raw_mu2_1"] = {
        "eps-2": [mp.mpf(0), mp.mpf(0)],
        "eps-1": [M_m1.real, M_m1.imag],
        "eps0":  [M_0_raw_1.real, M_0_raw_1.imag],
    }
    # exp_mu2_1: multiply by 1 + (2*ln(1/mt^2) + 2*gamma_E)*eps
    M_0_exp_1 = M_0 + (two_L + two_ge) * M_m1
    out["exp_mu2_1"] = {
        "eps-2": [mp.mpf(0), mp.mpf(0)],
        "eps-1": [M_m1.real, M_m1.imag],
        "eps0":  [M_0_exp_1.real, M_0_exp_1.imag],
    }
    return out


def run_event(ev_name, pt, mp50_n=48):
    t_ev0 = time.time()
    print(f"\n==================== RUNNING EVENT: {ev_name} ====================", flush=True)
    ch_prim = make_chart(pt, "primary_binary64")
    ch_p5c = make_chart(pt, "p5_conserved")
    ch_dec = make_chart(pt, "decimal_parse")
    ch_os = make_chart(pt, "exact_onshell_test")
    ch_mt175 = make_chart(pt, "mt175_exact") if ev_name == "authors1TeV" else None
    ch_mt1p = make_chart(pt, "mt_plus_1pct") if ev_name == "authors1TeV" else None

    # Build C++ task batches (split across at most 2 single-threaded workers!)
    tasks = []

    # 0) Cold vs warm timing check on D4813 (Method B float128 N=96) run sequentially first!
    cold_res = run_cpp_batch([("cold", fmt_task(128, ch_prim, 1, 1, "B", 96, 96))])["cold"]
    warm_res = run_cpp_batch([("warm", fmt_task(128, ch_prim, 1, 1, "B", 96, 96))])["warm"]

    # 1) Closed-top triangle order refinement (N=64, 80, 100) for g1H and g2H at mu=mt and mu^2=1
    for pl in (1, 2):
        for n_tri in (64, 80, 100):
            tasks.append((f"tri_pl{pl}_mt_N{n_tri}", fmt_task(128, ch_prim, pl, 1, "TRI", n_tri, n_tri)))
            tasks.append((f"tri_pl{pl}_mu1_N{n_tri}", fmt_task(128, ch_prim, pl, 1, "TRI", n_tri, n_tri, mu2="1.0")))

    # 2) All 4 pairs: precision ladder, quadrature ladder, contour ladder, Method A, Cutkosky, controls, charts
    for pr in PAIRS_3T1G:
        gid = pr["ids"][0]
        pl, ord_ = pr["placement"], pr["ord"]

        # Precision ladder at fixed contour (Method B, N=96)
        tasks.append((f"{gid}_prec64_N96", fmt_task(64, ch_prim, pl, ord_, "B", 96, 96)))
        tasks.append((f"{gid}_prec80_N96", fmt_task(80, ch_prim, pl, ord_, "B", 96, 96)))

        # Quadrature refinement ladder at fixed contour (Method B, float128): N=48, 64, 96, 128
        for nq in (48, 64, 96, 128):
            tasks.append((f"{gid}_B_N{nq}", fmt_task(128, ch_prim, pl, ord_, "B", nq, nq)))

        # Contour deformation ladder at fixed precision (float128) & fixed order (N=96)
        tasks.append((f"{gid}_B_ew0.4", fmt_task(128, ch_prim, pl, ord_, "B", 96, 96, ew=0.4)))
        tasks.append((f"{gid}_B_ew1.3", fmt_task(128, ch_prim, pl, ord_, "B", 96, 96, ew=1.3)))
        tasks.append((f"{gid}_B_eu0.4", fmt_task(128, ch_prim, pl, ord_, "B", 96, 96, eu=0.4)))
        tasks.append((f"{gid}_B_eu1.2", fmt_task(128, ch_prim, pl, ord_, "B", 96, 96, eu=1.2)))
        tasks.append((f"{gid}_B_shift", fmt_task(128, ch_prim, pl, ord_, "B", 96, 96, a1=0.35, ts=4.5)))

        # Alternative Parametrization Method A (pinch-desingularized real-wb) at N=64, 96, 128
        for nq in (64, 96, 128):
            tasks.append((f"{gid}_A_N{nq}", fmt_task(128, ch_prim, pl, ord_, "A", nq, nq)))

        # Method C (Cutkosky on-shell t-tbar discontinuity) on primary chart (N=64, 96) and exact on-shell test
        tasks.append((f"{gid}_C_N64", fmt_task(128, ch_prim, pl, ord_, "C", 64, 64)))
        tasks.append((f"{gid}_C_N96", fmt_task(128, ch_prim, pl, ord_, "C", 96, 96)))
        tasks.append((f"{gid}_C_onshell_N96", fmt_task(128, ch_os, pl, ord_, "C", 96, 96)))
        tasks.append((f"{gid}_B_onshell_N96", fmt_task(128, ch_os, pl, ord_, "B", 96, 96)))

        # Mandatory controls
        # (a) Wrong-sheet anti-causal i0_sign = +1
        tasks.append((f"{gid}_ctrl_wrong_sheet", fmt_task(128, ch_prim, pl, ord_, "B", 96, 96, i0=+1)))
        # (b) Direct mu^2 = 1 GeV^2
        tasks.append((f"{gid}_ctrl_direct_mu1", fmt_task(128, ch_prim, pl, ord_, "B", 96, 96, mu2="1.0")))
        # (c) Closed-top gluon reference vector invariance (shift r_a -> p3, keep r_b fixed!)
        r1_sh = ch_prim["p"][2] if pl == 1 else ch_prim["p"][1]
        r2_sh = ch_prim["p"][0] if pl == 1 else ch_prim["p"][2]
        tasks.append((f"{gid}_ctrl_ref_shift", fmt_task(128, ch_prim, pl, ord_, "B", 96, 96, r1_ref=r1_sh, r2_ref=r2_sh)))
        # (d) Evanescent HV (-2 eps) check
        tasks.append((f"{gid}_ctrl_evanescent", fmt_task(128, ch_prim, pl, ord_, "B", 64, 64, evan=1)))

        # Chart-sensitivity isolations
        tasks.append((f"{gid}_chart_p5_cons", fmt_task(128, ch_p5c, pl, ord_, "B", 96, 96)))
        tasks.append((f"{gid}_chart_decimal", fmt_task(128, ch_dec, pl, ord_, "B", 96, 96)))
        if ch_mt175 is not None:
            tasks.append((f"{gid}_chart_mt175", fmt_task(128, ch_mt175, pl, ord_, "B", 96, 96)))
        if ch_mt1p is not None and pr["priority"] == 1:
            tasks.append((f"{gid}_ctrl_mt1pct", fmt_task(128, ch_mt1p, pl, ord_, "B", 64, 64)))

    # Split C++ tasks into 2 balanced batches -> run with max_workers=2 single-thread workers!
    batch0 = tasks[0::2]
    batch1 = tasks[1::2]
    print(f"  Launching {len(tasks)} C++ tasks across 2 single-thread workers ({len(batch0)} + {len(batch1)})...", flush=True)
    t_cpp0 = time.time()
    with concurrent.futures.ProcessPoolExecutor(max_workers=2) as ex:
        f0 = ex.submit(run_cpp_batch, batch0)
        f1 = ex.submit(run_cpp_batch, batch1)
        res_cpp = {}
        res_cpp.update(f0.result())
        res_cpp.update(f1.result())
    cpp_wall = round(time.time() - t_cpp0, 3)
    print(f"  C++ batch completed in {cpp_wall}s!", flush=True)

    # 3) Run independent Python mpmath (dps=50) verification on ALL 4 pairs (using 2 workers: 2 pairs each!)
    print(f"  Running independent Python mpmath (dps=50, N={mp50_n}) on all 4 pairs across 2 workers...", flush=True)
    t_mp0 = time.time()
    with concurrent.futures.ProcessPoolExecutor(max_workers=2) as ex:
        fm0 = ex.submit(m50.run_mp50_verification, pt, None, mp50_n, mp50_n, ["D4813", "D4819"])
        fm1 = ex.submit(m50.run_mp50_verification, pt, None, mp50_n, mp50_n, ["D4794", "D4800"])
        mp_res0 = fm0.result()
        mp_res1 = fm1.result()
    mp_pairs = {}
    mp_pairs.update(mp_res0["pairs"])
    mp_pairs.update(mp_res1["pairs"])
    mp_wall = round(time.time() - t_mp0, 3)
    print(f"  mpmath dps=50 verification completed in {mp_wall}s!", flush=True)

    # 4) Assemble structured evidence, internal uncertainty budgets, and SOLVED/UNRESOLVED verdicts!
    tri_summary = {}
    for pl, pl_name in [(1, "g1H"), (2, "g2H")]:
        t64 = res_cpp[f"tri_pl{pl}_mt_N64"]
        t80 = res_cpp[f"tri_pl{pl}_mt_N80"]
        t100 = res_cpp[f"tri_pl{pl}_mt_N100"]
        F0_80, F0_100 = mp.mpf(t80["F0"]), mp.mpf(t100["F0"])
        F1_80, F1_100 = mp.mpf(t80["F1"]), mp.mpf(t100["F1"])
        tri_summary[pl_name] = {
            "F0_mt": t100["F0"],
            "F1_mt": t100["F1"],
            "F0_mu1": res_cpp[f"tri_pl{pl}_mu1_N100"]["F0"],
            "F1_mu1": res_cpp[f"tri_pl{pl}_mu1_N100"]["F1"],
            "max_ward_resid_mt": t100["max_ward_resid"],
            "furry_max_diff_mt": t100["furry_max_diff"],
            "refinement_N80_vs_N100_rel": {
                "F0": float(abs(F0_100 - F0_80) / abs(F0_100)),
                "F1": float(abs(F1_100 - F1_80) / abs(F1_100)),
            },
            "refinement_N64_vs_N100_rel": {
                "F0": float(abs(F0_100 - mp.mpf(t64["F0"])) / abs(F0_100)),
                "F1": float(abs(F1_100 - mp.mpf(t64["F1"])) / abs(F1_100)),
            },
        }

    pairs_out = {}
    all_graphs_out = {}
    sum_8_M_m1 = mp.mpc(0)
    sum_8_M_0 = mp.mpc(0)
    sum_8_sigma_re = mp.mpf(0)
    sum_8_sigma_im = mp.mpf(0)
    solved_cells = []
    unresolved_cells = []

    for pr in PAIRS_3T1G:
        gid, partner = pr["ids"]
        pl, pl_name, ord_ = pr["placement"], pr["placement_name"], pr["ord"]

        # Central high-precision anchor: Method B float128 N=128
        ref = res_cpp[f"{gid}_B_N128"]
        M0_ref = parse_cpx(ref["M_0"])
        Mm1_ref = parse_cpx(ref["M_m1"])
        J0_ref = parse_cpx(ref["J_0"])
        Jm1_ref = parse_cpx(ref["J_m1"])
        F0_J0_ref = parse_cpx(ref["F0_J0"])
        F1_Jm1_ref = parse_cpx(ref["F1_Jm1"])

        # Quadrature ladder (fixed contour)
        quad_ladder = {}
        for nq in (48, 64, 96, 128):
            r = res_cpp[f"{gid}_B_N{nq}"]
            v = parse_cpx(r["M_0"])
            quad_ladder[f"N{nq}"] = {
                "M_0": r["M_0"],
                "M_m1": r["M_m1"],
                "diff_vs_N128": rel_comp(v, M0_ref),
                "corner_cauchy_rel": r["corner_cauchy_rel"],
                "wall_ms": r["wall_ms"],
            }
        v_B96 = parse_cpx(res_cpp[f"{gid}_B_N96"]["M_0"])
        sigma_quad_re = abs(M0_ref.real - v_B96.real)
        sigma_quad_im = abs(M0_ref.imag - v_B96.imag)

        # Precision ladder (fixed contour, N=96 for C++ and N=mp50_n for mpmath)
        v_64 = parse_cpx(res_cpp[f"{gid}_prec64_N96"]["M_0"])
        v_80 = parse_cpx(res_cpp[f"{gid}_prec80_N96"]["M_0"])
        v_128 = v_B96
        v_mp50 = parse_cpx(mp_pairs[gid]["M_0"])
        prec_ladder = {
            "float64_N96": {"M_0": res_cpp[f"{gid}_prec64_N96"]["M_0"], "diff_vs_anchor": rel_comp(v_64, M0_ref), "wall_ms": res_cpp[f"{gid}_prec64_N96"]["wall_ms"]},
            "float80_N96": {"M_0": res_cpp[f"{gid}_prec80_N96"]["M_0"], "diff_vs_anchor": rel_comp(v_80, M0_ref), "wall_ms": res_cpp[f"{gid}_prec80_N96"]["wall_ms"]},
            "float128_N96": {"M_0": res_cpp[f"{gid}_B_N96"]["M_0"], "diff_vs_anchor": rel_comp(v_128, M0_ref), "wall_ms": res_cpp[f"{gid}_B_N96"]["wall_ms"]},
            f"mpmath_dps50_N{mp50_n}": {
                "M_0": mp_pairs[gid]["M_0"],
                "M_m1": mp_pairs[gid]["M_m1"],
                "diff_vs_anchor": rel_comp(v_mp50, M0_ref),
                "hel16_projector_rel_diff": mp_pairs[gid]["hel16_projector_rel_diff"],
                "wall_s": mp_pairs[gid]["wall_s"],
            },
        }
        sigma_prec_re = abs(M0_ref.real - v_mp50.real)
        sigma_prec_im = abs(M0_ref.imag - v_mp50.imag)

        # Contour deformation ladder (fixed N=96, float128)
        contour_keys = ["B_ew0.4", "B_ew1.3", "B_eu0.4", "B_eu1.2", "B_shift"]
        contour_ladder = {}
        sigma_cont_re = mp.mpf(0)
        sigma_cont_im = mp.mpf(0)
        for ck in contour_keys:
            r = res_cpp[f"{gid}_{ck}"]
            vc = parse_cpx(r["M_0"])
            contour_ladder[ck] = {
                "M_0": r["M_0"],
                "diff_vs_B_N96": rel_comp(vc, v_B96),
                "corner_cauchy_rel": r["corner_cauchy_rel"],
                "wall_ms": r["wall_ms"],
            }
            sigma_cont_re = max(sigma_cont_re, abs(vc.real - v_B96.real))
            sigma_cont_im = max(sigma_cont_im, abs(vc.imag - v_B96.imag))

        # Method A (pinch-desingularized real-wb)
        method_A_ladder = {}
        for nq in (64, 96, 128):
            r = res_cpp[f"{gid}_A_N{nq}"]
            va = parse_cpx(r["M_0"])
            method_A_ladder[f"N{nq}"] = {
                "M_0": r["M_0"],
                "diff_vs_B_anchor": rel_comp(va, M0_ref),
                "wall_ms": r["wall_ms"],
            }
        v_A128 = parse_cpx(res_cpp[f"{gid}_A_N128"]["M_0"])
        sigma_meth_re = abs(M0_ref.real - v_A128.real)
        sigma_meth_im = abs(M0_ref.imag - v_A128.imag)

        # Method C (Cutkosky physical discontinuity for 2Im)
        c64 = res_cpp[f"{gid}_C_N64"]
        c96 = res_cpp[f"{gid}_C_N96"]
        c_os = res_cpp[f"{gid}_C_onshell_N96"]
        b_os = res_cpp[f"{gid}_B_onshell_N96"]
        cut_2Im = mp.mpf(c96["M_0_2Im"])
        cut_os_2Im = mp.mpf(c_os["M_0_2Im"])
        b_os_2Im = parse_cpx(b_os["M_0"]).imag
        cutkosky = {
            "primary_fixture_N64_2Im": c64["M_0_2Im"],
            "primary_fixture_N96_2Im": c96["M_0_2Im"],
            "primary_fixture_rel_diff_vs_anchor_2Im": float(abs(cut_2Im - M0_ref.imag) / abs(M0_ref.imag)),
            "primary_fixture_N64_vs_N96_rel": float(abs(mp.mpf(c64["M_0_2Im"]) - cut_2Im) / abs(cut_2Im)),
            "exact_onshell_chart_cutkosky_2Im": c_os["M_0_2Im"],
            "exact_onshell_chart_methodB_2Im": b_os["M_0"][1],
            "exact_onshell_chart_rel_diff_2Im": float(abs(cut_os_2Im - b_os_2Im) / abs(b_os_2Im)),
            "min_neg_D2_on_sphere": c96["min_neg_D2"],
            "wall_ms_N96": c96["wall_ms"],
        }

        # Mandatory controls
        # 1) Exact analytic eps^-1 check (compare C++ M_m1 vs mp50 M_m1!)
        Mm1_mp50 = parse_cpx(mp_pairs[gid]["M_m1"])
        ctrl_eps_m1_rel = rel_cpx(Mm1_ref, Mm1_mp50)

        # 2) Wrong-sheet anti-causal i0_sign = +1
        ws_M0 = parse_cpx(res_cpp[f"{gid}_ctrl_wrong_sheet"]["M_0"])
        ws_Mm1 = parse_cpx(res_cpp[f"{gid}_ctrl_wrong_sheet"]["M_m1"])
        ctrl_wrong_sheet = {
            "M_0_wrong_sheet": res_cpp[f"{gid}_ctrl_wrong_sheet"]["M_0"],
            "2Re_invariance_rel": float(abs(ws_M0.real - M0_ref.real) / abs(M0_ref.real)),
            "2Im_sign_flip_rel": float(abs(ws_M0.imag + M0_ref.imag) / abs(M0_ref.imag)),
            "2Im_total_shift_rel": float(abs(ws_M0.imag - M0_ref.imag) / abs(M0_ref.imag)),
            "eps_m1_2Im_sign_flip_rel": float(abs(ws_Mm1.imag + Mm1_ref.imag) / abs(Mm1_ref.imag)),
        }

        # 3) Direct mu^2=1 vs exact analytic transport
        trans = scale_and_measure_transforms(Mm1_ref, M0_ref, ch_prim["mt_mp"] ** 2)
        M0_trans_mu1 = mp.mpc(trans["raw_mu2_1"]["eps0"][0], trans["raw_mu2_1"]["eps0"][1])
        M0_direct_mu1 = parse_cpx(res_cpp[f"{gid}_ctrl_direct_mu1"]["M_0"])
        ctrl_mu1_transport = {
            "direct_M_0_mu1": res_cpp[f"{gid}_ctrl_direct_mu1"]["M_0"],
            "transported_M_0_mu1": [mp.nstr(M0_trans_mu1.real, 35), mp.nstr(M0_trans_mu1.imag, 35)],
            "diff": rel_comp(M0_direct_mu1, M0_trans_mu1),
        }

        # 4) Closed-top gluon ref-vector invariance
        M0_refsh = parse_cpx(res_cpp[f"{gid}_ctrl_ref_shift"]["M_0"])
        ctrl_ref_shift = {
            "M_0_ref_shifted": res_cpp[f"{gid}_ctrl_ref_shift"]["M_0"],
            "diff_vs_anchor": rel_comp(M0_refsh, M0_ref),
        }

        # 5) Evanescent HV (-2 eps) check: eps^0 contrib = (-2) * M_m1_evan
        evan_r = res_cpp[f"{gid}_ctrl_evanescent"]
        evan_Mm1 = parse_cpx(evan_r["M_m1"])
        evan_eps0_abs = float(abs(mp.mpf(-2) * evan_Mm1))
        ctrl_evanescent = {
            "evan_M_m1": evan_r["M_m1"],
            "eps0_contrib_abs": evan_eps0_abs,
            "eps0_contrib_rel_to_M0": float(evan_eps0_abs / abs(M0_ref)),
        }

        # 6) Finite-term sensitivity controls
        finite_controls = {}
        # Wrong Gamma c2 sign (flip +zeta2/2 -> -zeta2/2 in 1-loop Gamma(1+eps) would shift J0 by -zeta2*J_{-2}=0,
        # while flipping 2-loop exp/raw factor +2*gamma_E -> -2*gamma_E or dropping F1*J_{-1} shifts eps^0 directly!)
        finite_controls["drop_F1_Jm1_shift_rel"] = float(abs(F1_Jm1_ref) / abs(M0_ref))
        finite_controls["exp_vs_raw_shift_rel"] = float(abs(2 * mp.euler * Mm1_ref) / abs(M0_ref))
        if f"{gid}_ctrl_mt1pct" in res_cpp:
            v_1p = parse_cpx(res_cpp[f"{gid}_ctrl_mt1pct"]["M_0"])
            finite_controls["mass_plus_1pct_shift"] = rel_comp(v_1p, M0_ref)

        # Chart-sensitivity ledger (separate from mathematical uncertainty!)
        v_p5c = parse_cpx(res_cpp[f"{gid}_chart_p5_cons"]["M_0"])
        v_dec = parse_cpx(res_cpp[f"{gid}_chart_decimal"]["M_0"])
        chart_sens = {
            "p5_conserved_vs_primary": {
                "M_0_p5_conserved": res_cpp[f"{gid}_chart_p5_cons"]["M_0"],
                "signed_delta_p5c_minus_prim": [float(v_p5c.real - M0_ref.real), float(v_p5c.imag - M0_ref.imag)],
                "diff": rel_comp(v_p5c, M0_ref),
                "born_ward_rel_p5c": res_cpp[f"{gid}_chart_p5_cons"]["born_ward_rel"],
            },
            "decimal_parse_vs_binary64": {
                "M_0_decimal": res_cpp[f"{gid}_chart_decimal"]["M_0"],
                "signed_delta_dec_minus_prim": [float(v_dec.real - M0_ref.real), float(v_dec.imag - M0_ref.imag)],
                "diff": rel_comp(v_dec, M0_ref),
            },
        }
        if f"{gid}_chart_mt175" in res_cpp:
            v_175 = parse_cpx(res_cpp[f"{gid}_chart_mt175"]["M_0"])
            chart_sens["mt175_exact_vs_fixture"] = {
                "M_0_mt175_exact": res_cpp[f"{gid}_chart_mt175"]["M_0"],
                "signed_delta_mt175_minus_prim": [float(v_175.real - M0_ref.real), float(v_175.imag - M0_ref.imag)],
                "diff": rel_comp(v_175, M0_ref),
            }

        # Internal mathematical uncertainty budget (conservative linear sum per frozen protocol!)
        sigma_F_re = abs(M0_ref.real) * max(
            tri_summary[pl_name]["refinement_N80_vs_N100_rel"]["F0"],
            tri_summary[pl_name]["refinement_N80_vs_N100_rel"]["F1"],
        )
        sigma_F_im = abs(M0_ref.imag) * max(
            tri_summary[pl_name]["refinement_N80_vs_N100_rel"]["F0"],
            tri_summary[pl_name]["refinement_N80_vs_N100_rel"]["F1"],
        )
        sigma_math_re = sigma_quad_re + sigma_cont_re + sigma_meth_re + sigma_prec_re + sigma_F_re
        sigma_math_im = sigma_quad_im + sigma_cont_im + sigma_meth_im + sigma_prec_im + sigma_F_im
        sigma_math_cpx = mp.sqrt(sigma_math_re**2 + sigma_math_im**2)
        sigma_math_rel = float(sigma_math_cpx / abs(M0_ref))

        # Check ALL pre-defined acceptance gates from protocol!
        gates = {
            "quad_converged_lt_1e-24": max(quad_ladder["N96"]["diff_vs_N128"]["rel_2Re"], quad_ladder["N96"]["diff_vs_N128"]["rel_2Im"]) < 1e-24,
            "contour_invariance_lt_1e-22": float(mp.sqrt(sigma_cont_re**2 + sigma_cont_im**2) / abs(M0_ref)) < 1e-22,
            "method_B_vs_A_lt_1e-20": method_A_ladder["N128"]["diff_vs_B_anchor"]["rel_complex"] < 1e-20,
            "cpp128_vs_mp50_lt_1e-25": prec_ladder[f"mpmath_dps50_N{mp50_n}"]["diff_vs_anchor"]["rel_complex"] < 1e-25,
            "cutkosky_2Im_lt_1e-10": cutkosky["primary_fixture_rel_diff_vs_anchor_2Im"] < 1e-10,
            "analytic_eps_m1_lt_1e-25": ctrl_eps_m1_rel < 1e-25,
            "wrong_sheet_lt_1e-22": max(ctrl_wrong_sheet["2Re_invariance_rel"], ctrl_wrong_sheet["2Im_sign_flip_rel"]) < 1e-22,
            "mu1_transport_lt_1e-22": ctrl_mu1_transport["diff"]["rel_complex"] < 1e-22,
            "ref_shift_lt_1e-25": ctrl_ref_shift["diff_vs_anchor"]["rel_complex"] < 1e-25,
            "furry_lt_1e-30": float(tri_summary[pl_name]["furry_max_diff_mt"]) < 1e-30,
            "evanescent_lt_1e-25": ctrl_evanescent["eps0_contrib_abs"] < 1e-25,
            "sigma_math_rel_lt_1e-10": sigma_math_rel < 1e-10,
        }
        cell_status = "SOLVED_HIGH_PRECISION" if all(gates.values()) else "UNRESOLVED"
        if cell_status == "SOLVED_HIGH_PRECISION":
            solved_cells.extend([gid, partner])
        else:
            unresolved_cells.extend([gid, partner])

        # All 4 (scale, measure) formatted nicely
        transforms_str = {
            sm: {
                ord_k: [mp.nstr(v[0], 35), mp.nstr(v[1], 35)]
                for ord_k, v in d.items()
            }
            for sm, d in trans.items()
        }

        pair_rec = {
            "ids": [gid, partner],
            "placement": pl_name,
            "ord": ord_,
            "priority": pr["priority"],
            "status": cell_status,
            "gates": gates,
            "anchor_raw_mu_mt": {
                "M_m1": ref["M_m1"],
                "M_0": ref["M_0"],
                "M_0_float64": [float(M0_ref.real), float(M0_ref.imag)],
                "M_m1_float64": [float(Mm1_ref.real), float(Mm1_ref.imag)],
                "J_m1": ref["J_m1"],
                "J_0": ref["J_0"],
                "F0_J0": ref["F0_J0"],
                "F1_Jm1": ref["F1_Jm1"],
                "poly_self_check_rel": ref["poly_self_check_rel"],
                "born_ward_rel": ref["born_ward_rel"],
                "corner_cauchy_rel": ref["corner_cauchy_rel"],
            },
            "uncertainty_budget_raw_mu_mt_eps0": {
                "sigma_quad": [float(sigma_quad_re), float(sigma_quad_im)],
                "sigma_contour": [float(sigma_cont_re), float(sigma_cont_im)],
                "sigma_method_B_vs_A": [float(sigma_meth_re), float(sigma_meth_im)],
                "sigma_prec_128_vs_mp50": [float(sigma_prec_re), float(sigma_prec_im)],
                "sigma_F": [float(sigma_F_re), float(sigma_F_im)],
                "sigma_math_total_componentwise": [float(sigma_math_re), float(sigma_math_im)],
                "sigma_math_total_complex": float(sigma_math_cpx),
                "sigma_math_rel": sigma_math_rel,
            },
            "scales_and_measures": transforms_str,
            "quadrature_ladder": quad_ladder,
            "precision_ladder": prec_ladder,
            "contour_ladder": contour_ladder,
            "method_A_ladder": method_A_ladder,
            "method_C_cutkosky": cutkosky,
            "controls": {
                "analytic_eps_m1_rel": ctrl_eps_m1_rel,
                "wrong_sheet": ctrl_wrong_sheet,
                "direct_mu2_1_transport": ctrl_mu1_transport,
                "closed_top_ref_shift": ctrl_ref_shift,
                "evanescent_HV": ctrl_evanescent,
                "finite_term_sensitivity": finite_controls,
            },
            "chart_sensitivity": chart_sens,
        }
        pairs_out[gid] = pair_rec

        # Copy partner ONLY after verifying Furry equality < 1e-30 (and directed graph reversal)
        assert gates["furry_lt_1e-30"], f"Furry gate failed on {gid}!"
        for g in (gid, partner):
            all_graphs_out[g] = {
                "partner": partner if g == gid else gid,
                "copied_after_furry_verification": (g == partner),
                "status": cell_status,
                "raw_mu_mt_eps-1": ref["M_m1"],
                "raw_mu_mt_eps0": ref["M_0"],
                "sigma_math_componentwise_eps0": [float(sigma_math_re), float(sigma_math_im)],
                "sigma_math_rel_eps0": sigma_math_rel,
                "scales_and_measures": transforms_str,
            }
            sum_8_M_m1 += Mm1_ref
            sum_8_M_0 += M0_ref
            sum_8_sigma_re += sigma_math_re
            sum_8_sigma_im += sigma_math_im

        print(f"  [{ev_name}] {gid}/{partner}: status={cell_status} | "
              f"M0=({mp.nstr(M0_ref.real, 18)}, {mp.nstr(M0_ref.imag, 18)}) | "
              f"sigma_math_rel={sigma_math_rel:.2e} | B_vs_A={method_A_ladder['N128']['diff_vs_B_anchor']['rel_complex']:.2e} | "
              f"128_vs_mp50={prec_ladder[f'mpmath_dps50_N{mp50_n}']['diff_vs_anchor']['rel_complex']:.2e} | "
              f"cutkosky_2Im={cutkosky['primary_fixture_rel_diff_vs_anchor_2Im']:.2e} (os:{cutkosky['exact_onshell_chart_rel_diff_2Im']:.2e})",
              flush=True)

    sum_8_trans = scale_and_measure_transforms(sum_8_M_m1, sum_8_M_0, ch_prim["mt_mp"] ** 2)
    sum_8_trans_str = {
        sm: {ord_k: [mp.nstr(v[0], 35), mp.nstr(v[1], 35)] for ord_k, v in d.items()}
        for sm, d in sum_8_trans.items()
    }

    return {
        "event": ev_name,
        "mt_fixture": pt["mt_GeV"],
        "mh_fixture": pt["mh_GeV"],
        "cold_vs_warm_D4813_N96_float128_ms": {"cold_ms": cold_res["wall_ms"], "warm_ms": warm_res["wall_ms"]},
        "cpp_batch_wall_s": cpp_wall,
        "mp50_batch_wall_s": mp_wall,
        "event_total_wall_s": round(time.time() - t_ev0, 3),
        "closed_top_triangles": tri_summary,
        "solved_cells": sorted(solved_cells),
        "unresolved_cells": sorted(unresolved_cells),
        "pairs": pairs_out,
        "all_8_directed_graphs": all_graphs_out,
        "sum_all_8_3t1g": {
            "raw_mu_mt_eps-1": [mp.nstr(sum_8_M_m1.real, 35), mp.nstr(sum_8_M_m1.imag, 35)],
            "raw_mu_mt_eps0": [mp.nstr(sum_8_M_0.real, 35), mp.nstr(sum_8_M_0.imag, 35)],
            "raw_mu_mt_eps0_float64": [float(sum_8_M_0.real), float(sum_8_M_0.imag)],
            "sigma_math_linear_componentwise_eps0": [float(sum_8_sigma_re), float(sum_8_sigma_im)],
            "sigma_math_rel_eps0": float(mp.sqrt(sum_8_sigma_re**2 + sum_8_sigma_im**2) / abs(sum_8_M_0)),
            "scales_and_measures": sum_8_trans_str,
        },
    }


def main():
    t_all = time.time()
    furry_verified = verify_fixture_furry_mapping()
    print("Verified all 4 Furry pairs directly from checks/two-loop-gg-full-labelled.json!", flush=True)

    pt1k = json.loads((REPO / "checks/native-campaign/single-heavy-factorised-top-current-20261209/results/point-authors-1TeV.json").read_text())
    p500_doc = json.loads((REPO / "benchmarks/two-loop-complete-mixed-gg.json").read_text())
    pt500 = [x for x in p500_doc["points"] if x["point"] == "archived"][0]

    ev1k = run_event("authors1TeV", pt1k, mp50_n=80)
    ev500 = run_event("archived", pt500, mp50_n=80)

    frozen_utc = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    out = {
        "schema": "pp_tth/class-d-3t1g-cut-refinement-independent-frozen/1",
        "frozen_utc": frozen_utc,
        "study_type": "unblinded_independent_scientific_followup_pre_comparison_freeze",
        "protocol_sha256": sha256_file(E / "protocol/pre_comparison_protocol.json"),
        "source_hashes": {
            "box3t1g_hp.cpp": sha256_file(E / "src/box3t1g_hp.cpp"),
            "box3t1g_mp50.py": sha256_file(E / "src/box3t1g_mp50.py"),
            "01_run_independent_campaign.py": sha256_file(E / "src/01_run_independent_campaign.py"),
        },
        "furry_fixture_verification": furry_verified,
        "events": {
            "authors1TeV": ev1k,
            "archived": ev500,
        },
        "total_wall_s": round(time.time() - t_all, 3),
    }

    out_path = E / "results/independent_3t1g_frozen.json"
    txt = json.dumps(out, indent=2) + "\n"
    out_path.write_text(txt)
    sha = hashlib.sha256(txt.encode("utf-8")).hexdigest()
    (E / "results/independent_3t1g_frozen.sha256").write_text(f"{sha}  independent_3t1g_frozen.json\n")
    print(f"\n=== INDEPENDENT 3t1g PREDICTIONS FROZEN at {frozen_utc} ({out['total_wall_s']}s) ===", flush=True)
    print(f"Path: {out_path}", flush=True)
    print(f"SHA-256: {sha}", flush=True)


if __name__ == "__main__":
    main()
