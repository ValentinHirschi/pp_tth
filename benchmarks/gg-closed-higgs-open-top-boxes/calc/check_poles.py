"""Per-graph IR pole check of the box currents (soft-region analysis; no PV, no OneLOop for the prediction).

For an internal box gluon e whose two neighbouring propagators are on shell at zero gluon momentum (k = k_e0),
  pole(Box) = N(k_e0)/D_opp(k_e0) x pole[ int 1/(D_e D_n1 D_n2) ],
with the triangle poles derived here in Feynman parameters (raw measure, D = 4 - 2 eps, -i0):
  * two massive on-shell neighbours (soft only):  C0 = (1/eps) (1/(s beta)) [ln((1-beta)/(1+beta)) + i pi],
    s = (r1 - r2)^2 > 4 m^2, beta = sqrt(1 - 4 m^2/s)   (eps^-1 exact; eps^-2 = 0)
  * one massive on-shell + one massless neighbour carrying the massless g_j (soft-collinear):
    C0_{eps^-2} = -1/(2 (m^2 - Q^2)),  Q^2 = (r1 - r2)^2.
Checks: 3t1g eps^-1 (complex; the i pi fixes the causal sheet) and eps^-2 = 0; every graph's eps^-2.
Also: the 3t1g soft remainder N(k_e0)/D_opp(k_e0) is rebuilt independently from k7q2 kin routines (eikonal
-4 p3.p4 x box constant x ubar(p3) gamma^X S_mid gamma^Y v(p4)), testing the route-derived numerator (vertex factors,
momentum flow, signs).
"""
import argparse
import json
import math
from pathlib import Path

import mpmath as mp
import numpy as np

import common
from common import kin
import boxes
import dirac
import pv
import run_d


def soft_edges(bx):
    cyc = bx.cyclic_edges
    out = []
    for i, e in enumerate(cyc):
        if e["pdg"] != 21:
            continue
        n1, n2, o = cyc[(i - 1) % 4], cyc[(i + 1) % 4], cyc[(i + 2) % 4]
        sk, r = bx.mom(e)
        k0 = -sk * r
        def D(x):
            s, rr = bx.mom(x)
            p = s * k0 + rr
            m2 = bx.mt ** 2 if x["pdg"] in (6, -6) else 0.0
            return pv.mdot(p, p) - m2, s * p, m2   # offset r' = sigma p in D = (l + r')^2 - m^2, l = k - k0
        d1, p1, m1 = D(n1)
        d2, p2, m2 = D(n2)
        do, po, mo = D(o)
        scale = bx.mt ** 2
        if abs(d1) < 1e-7 * scale and abs(d2) < 1e-7 * scale:
            out.append({"edge": e["edge"], "k0": k0, "n": (n1, n2), "o": o, "p_n": (p1, p2), "m2_n": (m1, m2), "D_opp": do})
    return out


def c0_poles(info, mt):
    p1, p2 = info["p_n"]
    m1, m2 = info["m2_n"]
    s = pv.mdot(p1 - p2, p1 - p2)
    if m1 > 0 and m2 > 0:
        beta = math.sqrt(1 - 4 * mt ** 2 / s)
        return 0.0, (math.log((1 - beta) / (1 + beta)) + 1j * math.pi) / (s * beta), "soft_massive"
    if (m1 > 0) != (m2 > 0):
        return -1 / (2 * (mt ** 2 - s)), None, "soft_collinear"
    raise ValueError("unexpected soft configuration")


def run(a):
    mem, byid = common.members()
    pt, P = common.point(a.point)
    mt = float(kin.MT)
    pv.reset()
    pv.configure(mt)
    pv.set_snap([mt ** 2], float(2 * kin.mdot(pt["momenta"][0], pt["momenta"][1])))
    C0 = dirac.Cliff(0)
    rows, cols = run_d.spinor_rows_cols(C0, pt)
    step = boxes.parse_step(a.step, mt)
    out = {"point": a.point, "step_GeV": step, "graphs": {}}
    m = pt["momenta"]
    for c in mem:
        r = byid[c["id"]]
        bx = boxes.Box(r, P, mt)
        J, _ = run_d.box_current(bx, pt, mt ** 2, step=step)
        pred2 = 0
        pred1 = 0
        kinds = []
        eik = None
        for s in soft_edges(bx):
            N = bx.numerator(C0, s["k0"].astype(complex), rows, cols)
            rem = N / s["D_opp"]
            c2, c1, kind = c0_poles(s, mt)
            kinds.append(kind)
            pred2 = pred2 + rem * c2
            if c1 is not None:
                pred1 = pred1 + rem * c1
            if kind == "soft_massive":
                # independent rebuild: chain t -> [X] -> S_mid -> [Y] -> tbar with kin routines (mp precision)
                vX, vY = bx.chain_vertices[1], bx.chain_vertices[2]
                def ext_of(v):
                    if v == bx.q_vertex:
                        return "q", [mp.mpf(float(x)) for x in bx.q_in]
                    return "g", [x for x in (m[0] if bx.j == 1 else m[1])]
                tX, pX = ext_of(vX)
                tY, pY = ext_of(vY)
                pmid = [m[2][i] - pX[i] for i in range(4)]
                Smid = kin.slash(pmid) + kin.MT * mp.eye(4)
                p34 = kin.mdot(m[2], m[3])
                ref = np.zeros((2, 2, 4, 4), complex)
                for a3, h3 in enumerate((1, -1)):
                    ub = kin.bar(kin.u_spinor(m[2], kin.MT, h3))
                    for a4, h4 in enumerate((1, -1)):
                        v = kin.v_spinor(m[3], kin.MT, h4)
                        for sg in range(4):
                            for la in range(4):
                                GX = kin.GAMMA[sg] if tX == "q" else kin.GAMMA[la]
                                GY = kin.GAMMA[sg] if tY == "q" else kin.GAMMA[la]
                                val = (ub * GX * Smid * GY * v)[0, 0]
                                ref[a3, a4, sg, la] = complex(-4 * p34 * val / (kin.mdot(pmid, pmid) - kin.MT ** 2))
                ref = ref * bx.const
                eik = float(np.max(np.abs(rem - ref)) / np.max(np.abs(ref)))
        sc = float(np.max(np.abs(J[..., :3])))
        rec = {"class": c["class"], "soft_regions": kinds,
               "eps-2_max_abs_pv": float(np.max(np.abs(J[..., 0]))),
               "eps-2_max_abs_diff": float(np.max(np.abs(J[..., 0] - pred2))) if kinds else float(np.max(np.abs(J[..., 0]))),
               "eps-2_rel_to_eps-2": ((float(np.max(np.abs(J[..., 0] - pred2))) / max(float(np.max(np.abs(J[..., 0]))), 1e-300)) if kinds else None),
               "scale_max_abs_orders": sc}
        if "soft_massive" in kinds and "soft_collinear" not in kinds:
            d1 = float(np.max(np.abs(J[..., 1] - pred1)))
            rec["eps-1_rel_diff"] = d1 / float(np.max(np.abs(J[..., 1])))
            # sheet control: conj(C0) i.e. ln - i pi
            c2, c1, _ = c0_poles(soft_edges(bx)[0], mt)
            rem = bx.numerator(C0, soft_edges(bx)[0]["k0"].astype(complex), rows, cols) / soft_edges(bx)[0]["D_opp"]
            rec["eps-1_rel_diff_wrong_sheet"] = float(np.max(np.abs(J[..., 1] - rem * np.conj(c1)))) / float(np.max(np.abs(J[..., 1])))
            rec["eps-1_rel_diff_sign_flip"] = float(np.max(np.abs(J[..., 1] + pred1))) / float(np.max(np.abs(J[..., 1])))
            rec["eikonal_remainder_vs_kin_tree_rel"] = eik
        out["graphs"][c["name"]] = rec
        print(c["name"], {k: (f"{v:.3e}" if isinstance(v, float) else v) for k, v in rec.items()}, flush=True)
    return out
