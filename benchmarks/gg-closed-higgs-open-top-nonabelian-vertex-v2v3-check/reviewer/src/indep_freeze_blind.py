"""Blind first-principles computation and cryptographic freezing of all 8 V2 and 8 V3
Class-C graphs at both 500 GeV (archived) and 1 TeV (authors1TeV).

This script reads ONLY:
  - benchmarks/gg-single-heavy-gluon-ghost/fixtures/points.json (pinned phase-space points)
  - benchmarks/gg-factorized-top-current/fixtures/native-five.json.gz (pinned native route census)
It reads ZERO producer, release, or prior-reviewer numerical result arrays.
"""
import argparse
import datetime
import hashlib
import json
import os
import platform
import sys
import time
from pathlib import Path

import mpmath as mp

from indep_kin import (
    CA_FRAC,
    CENSUS_RAW_SHA256,
    GRAM_EXACT,
    born_ordered,
    colour_project,
    external_states,
    frac_to_mpf,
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
    transport_error,
    transport_series,
    vneg,
    vsub,
)
from indep_parents import (
    closed_top_c_qp_cauchy,
    closed_top_c_qp_p1,
    closed_top_full_tensor_p2,
)
from indep_v2_vertex import (
    build_nonabelian_vertex_matrix,
    v2_endpoint_convergence_control,
    v2_scalar_integrals_cauchy_2f1,
    v2_scalar_integrals_endpoint_sub,
    v2_scalar_integrals_exact_2f1,
)
from indep_v3_vertex import (
    v3_scalar_integrals_2d_sector,
    v3_scalar_integrals_cheng_wu,
)

OUTDIR = Path(__file__).resolve().parent
ORDERS = (-2, -1, 0, 1)
ORD_KEYS = ("eps_m2", "eps_m1", "eps_0", "eps_p1")


def nstr32(x):
    return mp.nstr(mp.mpf(x), 32)


def assemble_v2_v3_event(
    ev,
    routes,
    parents_cqp,
    v2_scalars,
    v3_scalars,
    mu2=None,
    collect_details=False,
):
    """Assemble all 16 V2/V3 graphs across all 16 helicities for an event.

    Returns dict with per-graph spin-summed complex series (orders -2, -1, 0, +1),
    optional per-helicity series, V2 four-order-product breakdown at eps^+1,
    and analytical 1-loop tree-open-line parent check for V3 eps^-1 UV pole.
    """
    I = mp.mpc(0, 1)
    G = get_gamma()
    E = get_eye()
    GRAM = gram_mpf()
    pi2 = mp.pi * mp.pi
    CA = frac_to_mpf(CA_FRAC)

    p1, p2, p3, p4, p5 = ev["p"]
    mt = ev["mt"]
    qR1 = vsub(p1, p5)
    qR2 = vsub(p2, p5)
    R1_2 = mdot(qR1, qR1)
    R2_2 = mdot(qR2, qR2)

    hels = helicity_list()
    born_ward_max = mp.mpf(0)

    graph_names = sorted(routes.keys())
    graph_tot = {g: [mp.mpc(0)] * 4 for g in graph_names}
    graph_hel = {g: {} for g in graph_names} if collect_details else None
    v2_four_prod = {g: [mp.mpc(0)] * 4 for g in graph_names if routes[g]["vertex_type"] == "V2"} if collect_details else None
    v3_uv_analytic = {g: mp.mpc(0) for g in graph_names if routes[g]["vertex_type"] == "V3"} if collect_details else None
    born_dump = {} if collect_details else None
    jclosed_dump = {} if collect_details else None

    # Precompute off-shell momenta and top propagators
    p_p3mp1 = vsub(p3, p1)
    p_p1mp4 = vsub(p1, p4)  # -(p4 - p1)
    p_p3mp2 = vsub(p3, p2)
    p_p2mp4 = vsub(p2, p4)  # -(p4 - p2)
    prop_p3mp1 = top_prop(p_p3mp1, mt, G, E)
    prop_p1mp4 = top_prop(p_p1mp4, mt, G, E)
    prop_p3mp2 = top_prop(p_p3mp2, mt, G, E)
    prop_p2mp4 = top_prop(p_p2mp4, mt, G, E)

    # Group graphs by (vtype, closed_beam, vertex_on) -> list of orientation graphs (each pair has identical value!)
    topo_graphs = {}
    for g, info in routes.items():
        key = (info["vertex_type"], info["closed_beam"], info["vertex_on"])
        topo_graphs.setdefault(key, []).append(g)

    for hel in hels:
        hlab = helicity_label(hel)
        st = external_states(ev, hel)
        B = born_ordered(ev, st, G, E)
        if collect_details:
            born_dump[hlab] = [[nstr32(x.real), nstr32(x.imag)] for x in B]
            # Ward check: replace e1 -> p1 and e2 -> p2
            st_w1 = dict(st, e1=p1)
            st_w2 = dict(st, e2=p2)
            bw1 = born_ordered(ev, st_w1, G, E)
            bw2 = born_ordered(ev, st_w2, G, E)
            bnorm = max(abs(x) for x in B)
            if bnorm > 0:
                w1 = max(abs(x) for x in bw1) / bnorm
                w2 = max(abs(x) for x in bw2) / bnorm
                born_ward_max = max(born_ward_max, w1, w2)

        # Colour projections <B|T^a T^b> and <B|T^b T^a>
        cproj_ab = colour_project(B, [mp.mpc(1), mp.mpc(0), mp.mpc(0)], GRAM)
        cproj_ba = colour_project(B, [mp.mpc(0), mp.mpc(1), mp.mpc(0)], GRAM)

        # Precompute closed-top transverse vectors Vvec (stripped of c_qp(eps)) and tree gluon factor
        # J_closed^nu(eps) = pref_closed * Vvec^nu * c_qp(eps)
        closed_data = {}
        for cb in ("g1", "g2"):
            pb = p1 if cb == "g1" else p2
            eb = st["e1"] if cb == "g1" else st["e2"]
            qR = qR1 if cb == "g1" else qR2
            R2 = R1_2 if cb == "g1" else R2_2
            pb_qR = mdot(pb, qR)
            eb_qR = mdot(eb, qR)
            Vvec = [-pb_qR * eb[m] + eb_qR * pb[m] for m in range(4)]
            pref_closed = -mt / (8 * pi2 * R2)
            closed_data[cb] = {
                "Vvec": Vvec,
                "slashV": slash(Vvec, G),
                "pref_closed": pref_closed,
                "cqp": parents_cqp["R1" if cb == "g1" else "R2"],
                "qR": qR,
            }
            if collect_details:
                jclosed_dump.setdefault(hlab, {})[cb] = {
                    "pref_times_Vvec": [[nstr32((pref_closed * v).real), nstr32((pref_closed * v).imag)] for v in Vvec]
                }

        sE1 = slash(st["e1"], G)
        sE2 = slash(st["e2"], G)

        for (vtype, cb, von), g_list in topo_graphs.items():
            ob = "g2" if cb == "g1" else "g1"
            e_open = st["e2"] if ob == "g2" else st["e1"]
            sEo = sE2 if ob == "g2" else sE1
            cd = closed_data[cb]
            cqp = cd["cqp"]  # orders 0, 1, 2, 3

            if vtype == "V2":
                # Open beam gluon enters 3-gluon vertex; closed gluon attaches at opposite top leg.
                if von == "t":
                    # Left: V2(p3, p3 - p_open; e_open), prop(p3 - p_open), right: i slashV
                    p_L = p3
                    p_R = p_p3mp2 if ob == "g2" else p_p3mp1
                    prop = prop_p3mp2 if ob == "g2" else prop_p3mp1
                    sc_key = "p3-p2" if ob == "g2" else "p3-p1"
                    J_map, K_uv = v2_scalars[sc_key]
                    V_mats = build_nonabelian_vertex_matrix(p_L, p_R, e_open, mt, J_map, K_uv, "L", max_ord=1, min_ord=-2)
                    right_mat = mm(prop, mscale(I, cd["slashV"]))
                    v_amps = [rmc(st["ubar"], mm(V_mats[k], right_mat), st["v"]) for k in range(4)]
                    # Colour: T^{open} T^{closed}
                    c_proj = cproj_ba if cb == "g1" else cproj_ab
                else:
                    # von == 'tbar': left: i slashV, prop(p_open - p4), right: V2(p_open - p4, -p4; e_open)
                    p_L = p_p2mp4 if ob == "g2" else p_p1mp4
                    p_R = vneg(p4)
                    prop = prop_p2mp4 if ob == "g2" else prop_p1mp4
                    sc_key = "p4-p2" if ob == "g2" else "p4-p1"
                    J_map, K_uv = v2_scalars[sc_key]
                    V_mats = build_nonabelian_vertex_matrix(p_L, p_R, e_open, mt, J_map, K_uv, "R", max_ord=1, min_ord=-2)
                    left_mat = mm(mscale(I, cd["slashV"]), prop)
                    v_amps = [rmc(st["ubar"], mm(left_mat, V_mats[k]), st["v"]) for k in range(4)]
                    # Colour: T^{closed} T^{open}
                    c_proj = cproj_ab if cb == "g1" else cproj_ba
            else:
                # V3: Closed gluon qR enters 3-gluon vertex (contracted with Vvec); open beam attaches at opposite top leg.
                if von == "t":
                    # Left: V3(p3, p_open - p4; Vvec), prop(p_open - p4), right: i slash(e_open)
                    p_L = p3
                    p_R = p_p2mp4 if ob == "g2" else p_p1mp4
                    prop = prop_p2mp4 if ob == "g2" else prop_p1mp4
                    sc_key = ("R1" if cb == "g1" else "R2") + "_t"
                    J_map, K_uv = v3_scalars[sc_key]
                    V_mats = build_nonabelian_vertex_matrix(p_L, p_R, cd["Vvec"], mt, J_map, K_uv, "L", max_ord=1, min_ord=-2)
                    right_mat = mm(prop, mscale(I, sEo))
                    v_amps = [rmc(st["ubar"], mm(V_mats[k], right_mat), st["v"]) for k in range(4)]
                    # Colour: T^{closed} T^{open}
                    c_proj = cproj_ab if cb == "g1" else cproj_ba
                    if collect_details:
                        # Tree-open-line parent amplitude (replace V3 by tree i slashV):
                        tree_amp = rmc(st["ubar"], mm(mscale(I, cd["slashV"]), right_mat), st["v"])
                else:
                    # von == 'tbar': left: i slash(e_open), prop(p3 - p_open), right: V3(p3 - p_open, -p4; Vvec)
                    p_L = p_p3mp2 if ob == "g2" else p_p3mp1
                    p_R = vneg(p4)
                    prop = prop_p3mp2 if ob == "g2" else prop_p3mp1
                    sc_key = ("R1" if cb == "g1" else "R2") + "_tbar"
                    J_map, K_uv = v3_scalars[sc_key]
                    V_mats = build_nonabelian_vertex_matrix(p_L, p_R, cd["Vvec"], mt, J_map, K_uv, "R", max_ord=1, min_ord=-2)
                    left_mat = mm(mscale(I, sEo), prop)
                    v_amps = [rmc(st["ubar"], mm(left_mat, V_mats[k]), st["v"]) for k in range(4)]
                    # Colour: T^{open} T^{closed}
                    c_proj = cproj_ba if cb == "g1" else cproj_ab
                    if collect_details:
                        tree_amp = rmc(st["ubar"], mm(left_mat, mscale(I, cd["slashV"])), st["v"])

            # Full amplitude for ONE directed graph orientation:
            #   i M^{(2)} = pref_closed * cqp(eps) * v_amps(eps)
            #   M^{(2)}   = -i * (i M^{(2)})
            #   2 <B|M^{(2)}> = 2 * c_proj * (-i) * pref_closed * [cqp(eps) * v_amps(eps)]
            overall = 2 * c_proj * (-I) * cd["pref_closed"]
            prod_s = series_mul(cqp, v_amps, 3)  # index 0=eps^-2, 1=eps^-1, 2=eps^0, 3=eps^+1
            val_s = [overall * prod_s[k] for k in range(4)]

            for g in g_list:
                for k in range(4):
                    graph_tot[g][k] += val_s[k]
                if collect_details:
                    graph_hel[g][hlab] = val_s
                    if vtype == "V2":
                        # 4 order products contributing to eps^+1 (idx 3):
                        # p0*v(+1), p1*v(0), p2*v(-1), p3*v(-2)
                        v2_four_prod[g][0] += overall * cqp[0] * v_amps[3]
                        v2_four_prod[g][1] += overall * cqp[1] * v_amps[2]
                        v2_four_prod[g][2] += overall * cqp[2] * v_amps[1]
                        v2_four_prod[g][3] += overall * cqp[3] * v_amps[0]
                    else:
                        # Analytical V3 UV pole: +(3 CA / (2 * 16 pi^2)) * cqp[0] * tree_amp
                        uv_fac = (3 * CA) / (32 * pi2)
                        v3_uv_analytic[g] += overall * uv_fac * cqp[0] * tree_amp

    return {
        "graph_tot": graph_tot,
        "graph_hel": graph_hel,
        "v2_four_prod": v2_four_prod,
        "v3_uv_analytic": v3_uv_analytic,
        "born_ward_max": born_ward_max,
        "born_dump": born_dump,
        "jclosed_dump": jclosed_dump,
    }


def compute_full_event(ev_name, routes):
    t_start = time.perf_counter()
    timings = {}

    # === 1. Nominal high-precision run (dps=50, parent n_gl=96, V2 exact 2F1, V3 CW h=0.04) ===
    mp.mp.dps = 50
    ev = load_event(ev_name, use_p5_closure=True)
    p1, p2, p3, p4, p5 = ev["p"]
    mt2 = ev["mt2"]
    mh2 = ev["mh2"]
    qR1 = vsub(p1, p5)
    qR2 = vsub(p2, p5)
    R1_2 = mdot(qR1, qR1)
    R2_2 = mdot(qR2, qR2)
    pb_qR1 = mdot(p1, qR1)
    pb_qR2 = mdot(p2, qR2)

    t0 = time.perf_counter()
    parents_n96 = {
        "R1": closed_top_c_qp_p1(mt2, mh2, R1_2, mt2, max_ord=3, n_gl=96),
        "R2": closed_top_c_qp_p1(mt2, mh2, R2_2, mt2, max_ord=3, n_gl=96),
    }
    timings["parents_n96_dps50"] = time.perf_counter() - t0

    t0 = time.perf_counter()
    parents_n120 = {
        "R1": closed_top_c_qp_p1(mt2, mh2, R1_2, mt2, max_ord=3, n_gl=120),
        "R2": closed_top_c_qp_p1(mt2, mh2, R2_2, mt2, max_ord=3, n_gl=120),
    }
    timings["parents_n120_dps50"] = time.perf_counter() - t0

    # Independent parent cross-checks: P2 (2D full tensor + Ward) and P3 (Cauchy circle)
    t0 = time.perf_counter()
    p2_r1, ward_r1 = closed_top_full_tensor_p2(mt2, mh2, R1_2, pb_qR1, mt2, max_ord=3, n_gl=48)
    p2_r2, ward_r2 = closed_top_full_tensor_p2(mt2, mh2, R2_2, pb_qR2, mt2, max_ord=3, n_gl=48)
    p3_r1 = closed_top_c_qp_cauchy(mt2, mh2, R1_2, mt2, max_ord=3, n_gl=72)
    p3_r2 = closed_top_c_qp_cauchy(mt2, mh2, R2_2, mt2, max_ord=3, n_gl=72)
    timings["parents_cross_checks_P2_P3"] = time.perf_counter() - t0

    # V2 scalars: primary exact 2F1, independent Cauchy 2F1, independent endpoint subtraction
    v2_M2 = {
        "p3-p1": mdot(vsub(p3, p1), vsub(p3, p1)),
        "p4-p1": mdot(vsub(p4, p1), vsub(p4, p1)),
        "p3-p2": mdot(vsub(p3, p2), vsub(p3, p2)),
        "p4-p2": mdot(vsub(p4, p2), vsub(p4, p2)),
    }
    t0 = time.perf_counter()
    v2_exact = {k: v2_scalar_integrals_exact_2f1(mt2, M2, mt2, max_ord=1) for k, M2 in v2_M2.items()}
    timings["v2_exact_2f1_dps50"] = time.perf_counter() - t0

    t0 = time.perf_counter()
    v2_sub = {k: v2_scalar_integrals_endpoint_sub(mt2, M2, mt2, max_ord=1) for k, M2 in v2_M2.items()}
    timings["v2_endpoint_sub_dps50"] = time.perf_counter() - t0

    t0 = time.perf_counter()
    v2_cauchy = {k: v2_scalar_integrals_cauchy_2f1(mt2, M2, mt2, max_ord=1) for k, M2 in v2_M2.items()}
    timings["v2_cauchy_2f1_dps50"] = time.perf_counter() - t0

    t0 = time.perf_counter()
    v2_end_ctrl = v2_endpoint_convergence_control(mt2, v2_M2["p3-p1"], mt2)
    timings["v2_endpoint_convergence_control"] = time.perf_counter() - t0

    # V3 scalars: primary CW h=0.04, step-halving CW h=0.02, independent 2D sector n32 and n48
    v3_kin = {
        "R1_t": (R1_2, v2_M2["p4-p2"]),
        "R1_tbar": (R1_2, v2_M2["p3-p2"]),
        "R2_t": (R2_2, v2_M2["p4-p1"]),
        "R2_tbar": (R2_2, v2_M2["p3-p1"]),
    }
    t0 = time.perf_counter()
    v3_cw_h04 = {k: v3_scalar_integrals_cheng_wu(mt2, M2, q2, mt2, max_ord=1, h_step="0.04") for k, (q2, M2) in v3_kin.items()}
    timings["v3_cw_h04_dps50"] = time.perf_counter() - t0

    t0 = time.perf_counter()
    v3_cw_h02 = {k: v3_scalar_integrals_cheng_wu(mt2, M2, q2, mt2, max_ord=1, h_step="0.02") for k, (q2, M2) in v3_kin.items()}
    timings["v3_cw_h02_dps50"] = time.perf_counter() - t0

    t0 = time.perf_counter()
    v3_2d_n32 = {k: v3_scalar_integrals_2d_sector(mt2, M2, q2, mt2, max_ord=1, n_gl=32) for k, (q2, M2) in v3_kin.items()}
    timings["v3_2d_sector_n32_dps50"] = time.perf_counter() - t0

    t0 = time.perf_counter()
    v3_2d_n48 = {k: v3_scalar_integrals_2d_sector(mt2, M2, q2, mt2, max_ord=1, n_gl=48) for k, (q2, M2) in v3_kin.items()}
    timings["v3_2d_sector_n48_dps50"] = time.perf_counter() - t0

    # Assemble nominal and variation runs at dps=50
    t0 = time.perf_counter()
    nom = assemble_v2_v3_event(ev, routes, parents_n96, v2_exact, v3_cw_h04, collect_details=True)
    var_pquad = assemble_v2_v3_event(ev, routes, parents_n120, v2_exact, v3_cw_h04, collect_details=False)
    var_vmethod = assemble_v2_v3_event(ev, routes, parents_n96, v2_sub, v3_cw_h02, collect_details=False)
    var_v3_2d_n32 = assemble_v2_v3_event(ev, routes, parents_n96, v2_cauchy, v3_2d_n32, collect_details=False)
    var_v3_2d_n48 = assemble_v2_v3_event(ev, routes, parents_n96, v2_cauchy, v3_2d_n48, collect_details=False)
    timings["assemble_nominal_and_dps50_variations"] = time.perf_counter() - t0

    # === 2. Direct mu^2 = 1 GeV^2 rebuild check (independent of exact transport!) ===
    t0 = time.perf_counter()
    mu1 = mp.mpf(1)
    parents_mu1 = {
        "R1": closed_top_c_qp_p1(mt2, mh2, R1_2, mu1, max_ord=3, n_gl=96),
        "R2": closed_top_c_qp_p1(mt2, mh2, R2_2, mu1, max_ord=3, n_gl=96),
    }
    v2_mu1 = {k: v2_scalar_integrals_exact_2f1(mt2, M2, mu1, max_ord=1) for k, M2 in v2_M2.items()}
    v3_mu1 = {k: v3_scalar_integrals_cheng_wu(mt2, M2, q2, mu1, max_ord=1, h_step="0.04") for k, (q2, M2) in v3_kin.items()}
    direct_mu1 = assemble_v2_v3_event(ev, routes, parents_mu1, v2_mu1, v3_mu1, collect_details=False)
    timings["direct_mu1_rebuild_dps50"] = time.perf_counter() - t0

    # === 3. Kinematic input sensitivity (p5 from JSON vs p1+p2-p3-p4; pinned mh^2 vs mdot(p5,p5)) ===
    t0 = time.perf_counter()
    ev_p5json = load_event(ev_name, use_p5_closure=False)
    qR1_j = vsub(ev_p5json["p"][0], ev_p5json["p"][4])
    qR2_j = vsub(ev_p5json["p"][1], ev_p5json["p"][4])
    parents_p5j = {
        "R1": closed_top_c_qp_p1(mt2, ev_p5json["mh2"], mdot(qR1_j, qR1_j), mt2, max_ord=3, n_gl=96),
        "R2": closed_top_c_qp_p1(mt2, ev_p5json["mh2"], mdot(qR2_j, qR2_j), mt2, max_ord=3, n_gl=96),
    }
    v3_kin_j = {
        "R1_t": (mdot(qR1_j, qR1_j), v2_M2["p4-p2"]),
        "R1_tbar": (mdot(qR1_j, qR1_j), v2_M2["p3-p2"]),
        "R2_t": (mdot(qR2_j, qR2_j), v2_M2["p4-p1"]),
        "R2_tbar": (mdot(qR2_j, qR2_j), v2_M2["p3-p1"]),
    }
    v3_p5j = {k: v3_scalar_integrals_cheng_wu(mt2, M2, q2, mt2, max_ord=1, h_step="0.04") for k, (q2, M2) in v3_kin_j.items()}
    sens_p5json = assemble_v2_v3_event(ev_p5json, routes, parents_p5j, v2_exact, v3_p5j, collect_details=False)

    parents_mhpin = {
        "R1": closed_top_c_qp_p1(mt2, ev["mh2_pin"], R1_2, mt2, max_ord=3, n_gl=96),
        "R2": closed_top_c_qp_p1(mt2, ev["mh2_pin"], R2_2, mt2, max_ord=3, n_gl=96),
    }
    sens_mhpin = assemble_v2_v3_event(ev, routes, parents_mhpin, v2_exact, v3_cw_h04, collect_details=False)
    timings["kinematic_sensitivity_runs"] = time.perf_counter() - t0

    # === 4. Working-precision check (dps=65) ===
    t0 = time.perf_counter()
    mp.mp.dps = 65
    ev65 = load_event(ev_name, use_p5_closure=True)
    p1_65, p2_65, p3_65, p4_65, p5_65 = ev65["p"]
    mt2_65 = ev65["mt2"]
    mh2_65 = ev65["mh2"]
    R1_2_65 = mdot(vsub(p1_65, p5_65), vsub(p1_65, p5_65))
    R2_2_65 = mdot(vsub(p2_65, p5_65), vsub(p2_65, p5_65))
    parents_65 = {
        "R1": closed_top_c_qp_p1(mt2_65, mh2_65, R1_2_65, mt2_65, max_ord=3, n_gl=96),
        "R2": closed_top_c_qp_p1(mt2_65, mh2_65, R2_2_65, mt2_65, max_ord=3, n_gl=96),
    }
    v2_M2_65 = {
        "p3-p1": mdot(vsub(p3_65, p1_65), vsub(p3_65, p1_65)),
        "p4-p1": mdot(vsub(p4_65, p1_65), vsub(p4_65, p1_65)),
        "p3-p2": mdot(vsub(p3_65, p2_65), vsub(p3_65, p2_65)),
        "p4-p2": mdot(vsub(p4_65, p2_65), vsub(p4_65, p2_65)),
    }
    v2_65 = {k: v2_scalar_integrals_exact_2f1(mt2_65, M2, mt2_65, max_ord=1) for k, M2 in v2_M2_65.items()}
    v3_kin_65 = {
        "R1_t": (R1_2_65, v2_M2_65["p4-p2"]),
        "R1_tbar": (R1_2_65, v2_M2_65["p3-p2"]),
        "R2_t": (R2_2_65, v2_M2_65["p4-p1"]),
        "R2_tbar": (R2_2_65, v2_M2_65["p3-p1"]),
    }
    v3_65 = {k: v3_scalar_integrals_cheng_wu(mt2_65, M2, q2, mt2_65, max_ord=1, h_step="0.04") for k, (q2, M2) in v3_kin_65.items()}
    var_dps65 = assemble_v2_v3_event(ev65, routes, parents_65, v2_65, v3_65, collect_details=False)
    mp.mp.dps = 50
    timings["precision_check_dps65"] = time.perf_counter() - t0

    # === 5. Build structured frozen predictions, error budgets, transports, and discriminating controls ===
    graph_names = sorted(routes.keys())
    v2_graphs = [g for g in graph_names if routes[g]["vertex_type"] == "V2"]
    v3_graphs = [g for g in graph_names if routes[g]["vertex_type"] == "V3"]

    def pack_series_with_err(val_s, u_re_s, u_im_s, mt2_v):
        out = {}
        for tag, mu2_v, meas in (
            ("mt_raw", mt2_v, "raw"),
            ("mt_exp", mt2_v, "exp"),
            ("mu1_raw", mp.mpf(1), "raw"),
            ("mu1_exp", mp.mpf(1), "exp"),
        ):
            tv = transport_series(val_s, -2, mt2_v, mu2_v, meas)
            tu_re = transport_error(u_re_s, mt2_v, mu2_v, meas)
            tu_im = transport_error(u_im_s, mt2_v, mu2_v, meas)
            out[tag] = {
                ORD_KEYS[k]: {
                    "two_re": nstr32(tv[k].real),
                    "two_im": nstr32(tv[k].imag),
                    "u_two_re": mp.nstr(tu_re[k], 6),
                    "u_two_im": mp.nstr(tu_im[k], 6),
                }
                for k in range(4)
            }
        return out

    graphs_out = {}
    u_re_raw = {}
    u_im_raw = {}
    transport_vs_mu1_max = mp.mpf(0)
    v3_uv_pole_max_rel = mp.mpf(0)
    v3_2d_n32_vs_cw = {}
    v3_2d_n48_vs_cw = {}
    sens_out = {}

    for g in graph_names:
        v = nom["graph_tot"][g]
        vp = var_pquad["graph_tot"][g]
        vm = var_vmethod["graph_tot"][g]
        vd = var_dps65["graph_tot"][g]
        v_2d32 = var_v3_2d_n32["graph_tot"][g]
        v_2d48 = var_v3_2d_n48["graph_tot"][g]

        # Componentwise blind numerical error budget (mt, raw):
        # For V3 at eps^-2, value is identically 0 (structural zero) -> u = 0!
        is_v3 = routes[g]["vertex_type"] == "V3"
        ure, uim = [], []
        budget = {}
        for k in range(4):
            if is_v3 and k == 0:
                ure.append(mp.mpf(0))
                uim.append(mp.mpf(0))
                budget[ORD_KEYS[k]] = {"structural_zero": True}
                continue
            ep_re = abs(v[k].real - vp[k].real)
            ep_im = abs(v[k].imag - vp[k].imag)
            ev_re = abs(v[k].real - vm[k].real)
            ev_im = abs(v[k].imag - vm[k].imag)
            ed_re = abs(v[k].real - vd[k].real)
            ed_im = abs(v[k].imag - vd[k].imag)
            ex_re = abs(v[k].real) * mp.mpf("1e-30")
            ex_im = abs(v[k].imag) * mp.mpf("1e-30")
            tot_re = ep_re + ev_re + ed_re + ex_re
            tot_im = ep_im + ev_im + ed_im + ex_im
            ure.append(tot_re)
            uim.append(tot_im)
            budget[ORD_KEYS[k]] = {
                "parent_quad_re": mp.nstr(ep_re, 5),
                "vertex_method_or_h_re": mp.nstr(ev_re, 5),
                "dps50_vs_dps65_re": mp.nstr(ed_re, 5),
                "export_rounding_re": mp.nstr(ex_re, 5),
                "u_total_re": mp.nstr(tot_re, 5),
                "u_total_im": mp.nstr(tot_im, 5),
                "independent_alt_method_diff_re": mp.nstr(abs(v[k].real - v_2d48[k].real), 5),
            }
        u_re_raw[g] = ure
        u_im_raw[g] = uim

        # Check direct mu^2=1 rebuild vs exact transport
        tr_mu1 = transport_series(v, -2, mt2, mp.mpf(1), "raw")
        d_mu1 = direct_mu1["graph_tot"][g]
        for k in range(4):
            transport_vs_mu1_max = max(transport_vs_mu1_max, abs(tr_mu1[k] - d_mu1[k]))

        # Check V3 analytical UV pole
        uv_check = None
        if is_v3:
            ana = nom["v3_uv_analytic"][g]
            diff_uv = abs(v[1] - ana)
            rel_uv = diff_uv / abs(ana) if abs(ana) > 0 else mp.mpf(0)
            v3_uv_pole_max_rel = max(v3_uv_pole_max_rel, rel_uv)
            uv_check = {
                "analytic_eps_m1_two_re": nstr32(ana.real),
                "abs_diff": mp.nstr(diff_uv, 5),
                "rel_diff": mp.nstr(rel_uv, 5),
            }
            v3_2d_n32_vs_cw[g] = {ORD_KEYS[k]: mp.nstr(abs(v[k].real - v_2d32[k].real), 5) for k in range(1, 4)}
            v3_2d_n48_vs_cw[g] = {ORD_KEYS[k]: mp.nstr(abs(v[k].real - v_2d48[k].real), 5) for k in range(1, 4)}

        # Kinematic sensitivity (separate from u_num!)
        sens_out[g] = {
            ORD_KEYS[k]: {
                "s_p5_json_re": mp.nstr(abs(v[k].real - sens_p5json["graph_tot"][g][k].real), 5),
                "s_mh_pin_re": mp.nstr(abs(v[k].real - sens_mhpin["graph_tot"][g][k].real), 5),
            }
            for k in range(4)
        }

        # Per-helicity at (mt, raw)
        hel_out = {}
        max_hel_im = [mp.mpf(0)] * 4
        for hlab, hs in nom["graph_hel"][g].items():
            hel_out[hlab] = {
                ORD_KEYS[k]: {"two_re": nstr32(hs[k].real), "two_im": nstr32(hs[k].imag)}
                for k in range(4)
            }
            for k in range(4):
                max_hel_im[k] = max(max_hel_im[k], abs(hs[k].imag))

        entry = {
            "route": routes[g],
            "scales_measures": pack_series_with_err(v, ure, uim, mt2),
            "error_budget_mt_raw": budget,
            "spin_summed_2im_structural_zero_residual_mt_raw": {ORD_KEYS[k]: mp.nstr(abs(v[k].imag), 5) for k in range(4)},
            "max_per_helicity_abs_2im_mt_raw": {ORD_KEYS[k]: mp.nstr(max_hel_im[k], 6) for k in range(4)},
            "helicities_mt_raw": hel_out,
        }
        if not is_v3:
            fp = nom["v2_four_prod"][g]
            fp_sum = sum(fp, mp.mpc(0))
            entry["v2_eps_p1_four_order_products_mt_raw"] = {
                "p0_x_v_p1": {"two_re": nstr32(fp[0].real), "two_im": nstr32(fp[0].imag)},
                "p1_x_v_0": {"two_re": nstr32(fp[1].real), "two_im": nstr32(fp[1].imag)},
                "p2_x_v_m1": {"two_re": nstr32(fp[2].real), "two_im": nstr32(fp[2].imag)},
                "p3_x_v_m2": {"two_re": nstr32(fp[3].real), "two_im": nstr32(fp[3].imag)},
                "sum_check_diff": mp.nstr(abs(fp_sum - v[3]), 5),
                "truncation_drop_p3_shift_two_re": nstr32(-fp[3].real),
                "truncation_drop_p3_rel_shift": mp.nstr(abs(fp[3].real / v[3].real), 6),
            }
        else:
            entry["v3_uv_pole_analytic_check"] = uv_check
        graphs_out[g] = entry

    # Subtotals: V2_all8, V3_all8, and all 8 orientation pairs
    def make_subset(glist):
        val_s = [sum((nom["graph_tot"][g][k] for g in glist), mp.mpc(0)) for k in range(4)]
        ure_s = [sum((u_re_raw[g][k] for g in glist), mp.mpf(0)) for k in range(4)]
        uim_s = [sum((u_im_raw[g][k] for g in glist), mp.mpf(0)) for k in range(4)]
        hel_s = {}
        for hel in helicity_list():
            hlab = helicity_label(hel)
            hs = [sum((nom["graph_hel"][g][hlab][k] for g in glist), mp.mpc(0)) for k in range(4)]
            hel_s[hlab] = {ORD_KEYS[k]: {"two_re": nstr32(hs[k].real), "two_im": nstr32(hs[k].imag)} for k in range(4)}
        return {
            "graphs": glist,
            "scales_measures": pack_series_with_err(val_s, ure_s, uim_s, mt2),
            "helicities_mt_raw": hel_s,
        }

    subsets = {
        "V2_all8": make_subset(v2_graphs),
        "V3_all8": make_subset(v3_graphs),
        "pair_V2_D2835_D2845": make_subset(["D2835", "D2845"]),
        "pair_V2_D2870_D2878": make_subset(["D2870", "D2878"]),
        "pair_V2_D3099_D3109": make_subset(["D3099", "D3109"]),
        "pair_V2_D3134_D3142": make_subset(["D3134", "D3142"]),
        "pair_V3_D3387_D3422": make_subset(["D3387", "D3422"]),
        "pair_V3_D3403_D3417": make_subset(["D3403", "D3417"]),
        "pair_V3_D3441_D3444": make_subset(["D3441", "D3444"]),
        "pair_V3_D3464_D3468": make_subset(["D3464", "D3468"]),
    }

    # Discriminating control: sign-opposed perturbation of V2 orientation pair (D2835 + delta, D2845 - delta)
    delta_pert = abs(nom["graph_tot"]["D2835"][3].real) * mp.mpf("1e-6")
    pert_d2835 = nom["graph_tot"]["D2835"][3].real + delta_pert
    pert_d2845 = nom["graph_tot"]["D2845"][3].real - delta_pert
    v2_tot_orig = sum((nom["graph_tot"][g][3].real for g in v2_graphs), mp.mpf(0))
    v2_tot_pert = v2_tot_orig + (pert_d2835 - nom["graph_tot"]["D2835"][3].real) + (pert_d2845 - nom["graph_tot"]["D2845"][3].real)
    sign_opposed_control = {
        "pair": ["D2835", "D2845"],
        "order": "eps_p1",
        "perturbation_delta": mp.nstr(delta_pert, 8),
        "v2_subtotal_shift": mp.nstr(abs(v2_tot_pert - v2_tot_orig), 6),
        "d2835_shift_in_sigma": mp.nstr(delta_pert / u_re_raw["D2835"][3], 6),
        "d2845_shift_in_sigma": mp.nstr(delta_pert / u_re_raw["D2845"][3], 6),
    }

    # V2 subtotal 4-order-product summary and eps^3 truncation control
    v2_fp_tot = [sum((nom["v2_four_prod"][g][j].real for g in v2_graphs), mp.mpf(0)) for j in range(4)]
    v2_trunc_ctrl = {
        "V2_all8_four_order_products_eps_p1_mt_raw": {
            "p0_x_v_p1": nstr32(v2_fp_tot[0]),
            "p1_x_v_0": nstr32(v2_fp_tot[1]),
            "p2_x_v_m1": nstr32(v2_fp_tot[2]),
            "p3_x_v_m2": nstr32(v2_fp_tot[3]),
        },
        "V2_all8_drop_p3_abs_shift": nstr32(-v2_fp_tot[3]),
        "V2_all8_drop_p3_rel_shift": mp.nstr(abs(v2_fp_tot[3] / v2_tot_orig), 6),
    }

    # Parent summary
    parents_summary = {}
    for lab, s96, s120, p2t, w2, s3 in (
        ("R1", parents_n96["R1"], parents_n120["R1"], p2_r1, ward_r1, p3_r1),
        ("R2", parents_n96["R2"], parents_n120["R2"], p2_r2, ward_r2, p3_r2),
    ):
        parents_summary[lab] = {
            "R2": nstr32(R1_2 if lab == "R1" else R2_2),
            "pb_qR": nstr32(pb_qR1 if lab == "R1" else pb_qR2),
            "c_qp_n96_dps50": [nstr32(x) for x in s96],
            "diff_n96_vs_n120": [mp.nstr(abs(s96[k] - s120[k]), 5) for k in range(4)],
            "diff_P1_vs_P2_2d_n48": [mp.nstr(abs(s96[k] - p2t["c_qp"][k]), 5) for k in range(4)],
            "diff_P1_vs_P3_cauchy": [mp.nstr(abs(s96[k] - s3[k]), 5) for k in range(4)],
            "ward_w1_p_p2": [mp.nstr(x, 5) for x in w2["w1_p_max"]],
            "ward_w1_q_p2": [mp.nstr(x, 5) for x in w2["w1_q_max"]],
        }

    # Intermediate dump for one-at-a-time replacement after unblinding
    intermediates = {
        "event": ev_name,
        "mt": nstr32(ev["mt"]),
        "mh2": nstr32(ev["mh2"]),
        "parents_c_qp": {lab: [nstr32(x) for x in parents_n96[lab]] for lab in ("R1", "R2")},
        "born_ordered": nom["born_dump"],
        "closed_current_pref_times_Vvec": nom["jclosed_dump"],
        "v2_scalars_exact_2f1": {
            k: {
                "J": {f"{a}_{b}": [nstr32(x) for x in s] for (a, b), s in J.items()},
                "K_uv": [nstr32(x) for x in K],
            }
            for k, (J, K) in v2_exact.items()
        },
        "v3_scalars_cw_h04": {
            k: {
                "J": {f"{a}_{b}": [nstr32(x) for x in s] for (a, b), s in J.items()},
                "K_uv": [nstr32(x) for x in K],
            }
            for k, (J, K) in v3_cw_h04.items()
        },
    }

    timings["event_total_seconds"] = time.perf_counter() - t_start

    event_payload = {
        "event": ev_name,
        "kinematics": {
            "mt": nstr32(ev["mt"]),
            "mh_pin": nstr32(ev["mh_pin"]),
            "mh2_kin_from_p5_closure": nstr32(ev["mh2"]),
            "R1_2": nstr32(R1_2),
            "R2_2": nstr32(R2_2),
            "v2_M2": {k: nstr32(v) for k, v in v2_M2.items()},
        },
        "parents": parents_summary,
        "graphs": graphs_out,
        "subsets": subsets,
        "controls": {
            "born_ward_max_rel": mp.nstr(nom["born_ward_max"], 5),
            "direct_mu1_vs_exact_transport_max_abs": mp.nstr(transport_vs_mu1_max, 5),
            "v3_uv_pole_analytic_max_rel": mp.nstr(v3_uv_pole_max_rel, 5),
            "v2_sign_opposed_orientation_perturbation": sign_opposed_control,
            "v2_eps3_truncation_control": v2_trunc_ctrl,
            "v2_endpoint_convergence_control_p3mp1": v2_end_ctrl,
            "v3_cw_vs_2d_sector_n32_abs_re": v3_2d_n32_vs_cw,
            "v3_cw_vs_2d_sector_n48_abs_re": v3_2d_n48_vs_cw,
        },
        "kinematic_input_sensitivity_mt_raw": sens_out,
        "timings_seconds": {k: round(v, 4) for k, v in timings.items()},
    }
    return event_payload, intermediates


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--event", choices=("archived", "authors1TeV", "both"), default="both")
    args = ap.parse_args()

    t_wall0 = time.perf_counter()
    utc_start = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    routes = load_v2_v3_routes()

    events_to_run = ("archived", "authors1TeV") if args.event == "both" else (args.event,)
    events_out = {}
    interm_out = {}
    for ev_name in events_to_run:
        print(f"[{datetime.datetime.now(datetime.timezone.utc).strftime('%H:%M:%SZ')}] Computing blind predictions for {ev_name} ...", flush=True)
        ev_payload, ev_interm = compute_full_event(ev_name, routes)
        events_out[ev_name] = ev_payload
        interm_out[ev_name] = ev_interm
        print(
            f"  Done {ev_name} in {ev_payload['timings_seconds']['event_total_seconds']:.2f}s | "
            f"BornWard={ev_payload['controls']['born_ward_max_rel']} | "
            f"mu1_vs_tr={ev_payload['controls']['direct_mu1_vs_exact_transport_max_abs']} | "
            f"V3_UV_rel={ev_payload['controls']['v3_uv_pole_analytic_max_rel']}",
            flush=True,
        )

    utc_end = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    payload = {
        "schema": "gg-closed-higgs-open-top-c32-v2pos-v3prec-blind-freeze-v1",
        "created_utc_start": utc_start,
        "created_utc_end": utc_end,
        "wall_seconds": round(time.perf_counter() - t_wall0, 4),
        "blind_status": "STRICTLY_BLIND_BEFORE_ANY_CLASS_C_TARGET_READ",
        "prior_exposure": {
            "class_c_target_files_read": [],
            "non_class_c_convention_anchors_read": [
                "benchmarks/gg-single-heavy-gluon-ghost/fixtures/points.json",
                "benchmarks/gg-factorized-top-current/fixtures/native-five.json.gz",
                "benchmarks/gg-closed-higgs-four-gluon-contacts/kin4.py",
                "benchmarks/gg-closed-higgs-four-gluon-contacts/README.md (conventions section)",
                "benchmarks/gg-closed-higgs-open-top-self-energy/README.md (conventions & Class A table)",
                "benchmarks/gg-closed-higgs-open-top-nonabelian-vertex/census_classC.py (route topology classifier only)",
            ],
        },
        "conventions": {
            "scheme": "HV (t Hooft-Veltman), Feynman gauge, g_s = g_Htt = 1, M = -i (i M)",
            "observable": "bare 2<B|M^{(2)}> in GeV^-2, summed over 16 4D external helicities and SU(3) colour, no initial-state average",
            "colour_basis": ["T^a T^b", "T^b T^a", "delta_ab delta_ij"],
            "colour_gram_exact": [[str(x) for x in row] for row in GRAM_EXACT],
            "polarizations": "HELAS opposite-beam reference (eps^0=0, eps1.p2 = eps2.p1 = 0 exactly)",
            "measure_raw": "(i / (16 pi^2)) mu^(2 eps) d^D k / (i pi^(D/2)) per loop",
            "measure_exp": "raw * exp(2 gamma_E eps) for two loops",
            "scales": ["mu = m_t", "mu^2 = 1 GeV^2"],
            "kinematics_rule": "IEEE binary64 p1..p4 from points.json, p5 := p1+p2-p3-p4, exact rational mt from points.json",
            "census_raw_sha256": CENSUS_RAW_SHA256,
        },
        "environment": {
            "python_version": platform.python_version(),
            "mpmath_version": mp.__version__,
            "omp_num_threads": os.environ.get("OMP_NUM_THREADS"),
            "openblas_num_threads": os.environ.get("OPENBLAS_NUM_THREADS"),
            "working_dps_nominal": 50,
            "working_dps_check": 65,
        },
        "events": events_out,
    }

    suffix = "" if args.event == "both" else f"_{args.event}"
    pred_path = OUTDIR / f"frozen_blind_predictions{suffix}.json"
    sha_path = OUTDIR / f"frozen_blind_predictions{suffix}.sha256"
    interm_path = OUTDIR / f"frozen_intermediates{suffix}.json"

    raw_bytes = (json.dumps(payload, indent=2, sort_keys=True) + "\n").encode("utf-8")
    pred_path.write_bytes(raw_bytes)
    h = hashlib.sha256(raw_bytes).hexdigest()
    sha_path.write_text(f"{h}  {pred_path.name}\n", encoding="utf-8")

    interm_bytes = (json.dumps(interm_out, indent=2, sort_keys=True) + "\n").encode("utf-8")
    interm_path.write_bytes(interm_bytes)
    hi = hashlib.sha256(interm_bytes).hexdigest()
    (OUTDIR / f"frozen_intermediates{suffix}.sha256").write_text(f"{hi}  {interm_path.name}\n", encoding="utf-8")

    print(f"FROZEN: {pred_path.name} sha256={h}")
    print(f"FROZEN: {interm_path.name} sha256={hi}")


if __name__ == "__main__":
    main()
