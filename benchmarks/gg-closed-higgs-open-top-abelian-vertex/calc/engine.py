"""Class-B (28 Abelian open-top vertex graphs) calculator: components, rule levels and factorised assembly.

Every graph is (closed one-loop top parent) x (one-loop Abelian open-line vertex, colour -1/6 relative to the
parent).  Each graph x helicity is exported as factorised cells C(o, k, tag): vertex Laurent order o times parent
order k, tag F1 / F2 (on-shell K vertex: Dirac and Pauli form factors) or G (off-shell Compton vertex matrix).  The
product order is n = o + k; orders -2..+1 are assembled, so the parents are needed through eps^2 and the vertices
through eps^1 (off-shell) / eps^2 (on-shell, F1 starts at eps^-1).

Numerics are those of the independent review engine (calc/vertex.py, parents.py, box2d.py, census.py are copies of
the review's indep_vertex.py, indep_parents.py, indep_box2d.py, indep_census_and_colour.py with only the file paths
made portable and the review-specific drivers removed; see ../README.md).  What is new here: pinned rule levels
L0 / L1 / L2 per component, per-component variation assemblies, tree-vertex parent cells for the external anchors,
the direct mu^2 = 1 run, the controls, and the factorised export.
"""
import math
import time
from fractions import Fraction
from pathlib import Path

import mpmath as mp
import numpy as np

from . import box2d as b2
from . import parents as ip
from . import vertex as iv

REPO = Path(__file__).resolve().parents[3]
DPS = 45

# ---------------------------------------------------------------------------------------------------------------
# Pinned rule levels.  L1 = production (the review's primary rule), L0 = the review's alternative rule
# (different nodes AND chart parameters), L2 = refined (more nodes, same chart as L1) used to measure the actual
# convergence of L1.  Chart variations (contour parameter only) are separate sources.
# ---------------------------------------------------------------------------------------------------------------
EDGES = {
    "500_A": [0.0, 0.01, 0.04, 0.12, 0.25, 0.38, 0.44, 0.50, 0.56, 0.62, 0.75, 0.90, 1.0],
    "500_B": [0.0, 0.02, 0.08, 0.20, 0.36, 0.45, 0.55, 0.64, 0.80, 1.0],
    "1T_A": [0.0, 0.02, 0.08, 0.20, 0.35, 0.50, 0.65, 0.80, 0.92, 1.0],
    "1T_B": [0.0, 0.03, 0.12, 0.25, 0.40, 0.55, 0.72, 0.88, 1.0],
}
RULES = {
    # on-shell K vertex: Gauss-Legendre nodes per contour leg, contour height h (chart)
    "onshell": {"L0": {"n_leg": 40, "h": "0.22"}, "L1": {"n_leg": 56, "h": "0.35"}, "L2": {"n_leg": 80, "h": "0.35"},
                "chart": {"n_leg": 56, "h": "0.28"}},
    # off-shell Compton vertex: tanh-sinh nodes per sector variable (umax 4.4)
    # (with exactly on-shell external legs the WTI converges exponentially: ~1e-15 / 4e-22 / 4e-28 / 1e-39 at
    #  n = 61 / 91 / 121 / 181 on the worst vertex; the review's blind primary was n = 55 with binary64 legs)
    "compton": {"L0": {"n": 91}, "L1": {"n": 121}, "L2": {"n": 181}},
    # closed triangles below threshold (TriangleR1/R2, ComptonR1/R2 parents): Gauss-Legendre nodes, no deformation
    "triR": {"L0": {"n_gl": 32}, "L1": {"n_gl": 48}, "L2": {"n_gl": 64}},
    # closed triangle above threshold (TriangleS): panels x nodes, projective contour lam (chart)
    # (the review's blind primary 6 x 32, lam 0.8 is L0; it left a 2.8e-10 residual at 1 TeV that the review resolved
    #  after unblinding with 10 x 32, lam 1.2 -- adopted here as L1; this is a post-unblinding rule choice)
    "triS": {"L0": {"n_panels": 6, "n_gl": 32, "lam": 0.8}, "L1": {"n_panels": 10, "n_gl": 32, "lam": 1.2},
             "L2": {"n_panels": 14, "n_gl": 40, "lam": 1.2}, "chart": {"n_panels": 10, "n_gl": 32, "lam": 1.0}},
    # closed boxes (2D massless-edge reduction): panel edges, nodes per panel, contour lam (chart)
    "box": {
        "archived": {"L0": {"edges": "500_B", "n_gl": 24, "lam": 2.0}, "L1": {"edges": "500_A", "n_gl": 24, "lam": 2.5},
                     "L2": {"edges": "500_A", "n_gl": 32, "lam": 2.5}, "chart": {"edges": "500_A", "n_gl": 24, "lam": 2.0}},
        "authors1TeV": {"L0": {"edges": "1T_B", "n_gl": 24, "lam": 2.5}, "L1": {"edges": "1T_A", "n_gl": 24, "lam": 2.0},
                        "L2": {"edges": "1T_A", "n_gl": 32, "lam": 2.0}, "chart": {"edges": "1T_A", "n_gl": 24, "lam": 2.5}},
    },
    "self_energy_nx": 161,
}
SOURCES = ("onshell", "compton", "triR", "triS", "box")
ORDERS = (-2, -1, 0, 1)


def setup_precision():
    mp.mp.dps = DPS


# ---------------------------------------------------------------------------------------------------------------
# Kinematics and external states
# ---------------------------------------------------------------------------------------------------------------
class Point:
    def __init__(self, name, ref_top=False):
        setup_precision()
        self.name = name
        self.ref_top = ref_top
        pt = ip.load_public_point(name)
        self.pt = pt
        self.mt_mp = pt["mt"]
        self.mt = float(pt["mt"])
        self.m2_mp = self.mt_mp * self.mt_mp
        p1, p2, p3, p4, p5 = pt["momenta"]
        self.p = (p1, p2, p3, p4, p5)
        self.P_s = [a + b for a, b in zip(p1, p2)]
        self.K = [a + b for a, b in zip(p3, p4)]
        self.R1 = [a - b for a, b in zip(p1, p5)]
        self.R2 = [a - b for a, b in zip(p2, p5)]
        self.s = float(ip.mdot_mp(self.P_s, self.P_s))
        self.K2_mp = ip.mdot_mp(self.K, self.K)
        self.K2 = float(self.K2_mp)
        self.R1_2 = float(ip.mdot_mp(self.R1, self.R1))
        self.R2_2 = float(ip.mdot_mp(self.R2, self.R2))
        self.hels = ip.helicity_list()
        self.states = [ip.external_states(pt, h, ref_top=ref_top) for h in self.hels]
        borns = [ip.born_ordered(pt, st) for st in self.states]
        self.born = [np.array([complex(c) for c in b], dtype=np.complex128) for b in borns]
        self.born_sq = float(sum(mp.re(ip.born_gram_dot(b, b)) for b in borns))
        sigK = iv.sigma_K(self.K)
        self.J_vec, self.J_mag = [], []
        for st in self.states:
            ub, vv = st["ubar"], st["v"]
            self.J_vec.append(np.array([complex((ub * iv.GAMMA[mu] * vv)[0, 0]) for mu in range(4)], dtype=np.complex128))
            self.J_mag.append(np.array([complex((ub * (sigK[mu] / (2 * self.mt_mp)) * vv)[0, 0]) for mu in range(4)],
                                       dtype=np.complex128))
        # The off-shell Compton vertex is expanded around an exactly on-shell corner.  The public momenta are binary64
        # decimals, so p3^2 - m^2 and p4^2 - m^2 are ~1e-16 m^2 (not 0); inside the sector integrand that offset
        # creates a tiny wrong-sign region whose eps^1 log^2 enhancement leaves a ~1e-13 Ward-identity floor.  The
        # vertex (and the self-energies of its WTI) therefore use the mass-shell projections of p3, p4 at mp
        # precision (energy re-derived from the 3-momentum; a ~1e-16 relative change), with the gluon momenta exact.
        def on_shell(v):
            return [mp.sqrt(v[1] ** 2 + v[2] ** 2 + v[3] ** 2 + self.m2_mp)] + list(v[1:])
        p3s, p4s = on_shell(p3), on_shell(p4)
        self.top_offshellness_rel = [float(abs(ip.mdot_mp(v, v) / self.m2_mp - 1)) for v in (p3, p4)]
        neg_p4 = [-c for c in p4s]
        p3mR1 = [a - b for a, b in zip(p3s, self.R1)]
        p3mp2 = [a - b for a, b in zip(p3s, p2)]
        p3mp1 = [a - b for a, b in zip(p3s, p1)]
        p3mR2 = [a - b for a, b in zip(p3s, self.R2)]
        self.offshell_specs = {
            "g2_at_t": (p3s, p3mp2), "g2_at_tbar": (p3mR1, neg_p4),
            "R1_at_t": (p3s, p3mR1), "R1_at_tbar": (p3mp2, neg_p4),
            "g1_at_t": (p3s, p3mp1), "g1_at_tbar": (p3mR2, neg_p4),
            "R2_at_t": (p3s, p3mR2), "R2_at_tbar": (p3mp1, neg_p4),
        }
        f = lambda v: np.array([float(c) for c in v])  # noqa: E731
        self.k_p1, self.k_p2 = f(p1), f(p2)
        self.k_negR1, self.k_negR2 = -f(self.R1), -f(self.R2)
        self.k_Ps, self.k_negK = f(self.P_s), -f(self.K)
        self.q_H = -f(p5)

        def prop(v):
            v = f(v)
            return 1j * (ip.slash_np(v) + self.mt * ip.I4_NP) / (ip.mdot_np(v, v) - self.mt * self.mt)
        self.prop = {"3mR1": prop(p3mR1), "3mp2": prop(p3mp2), "3mp1": prop(p3mp1), "3mR2": prop(p3mR2)}
        self.vmap_by_h12 = {}
        for h1 in (-1, 1):
            for h2 in (-1, 1):
                ih0 = next(k for k, h in enumerate(self.hels) if h[0] == h1 and h[1] == h2)
                e1 = np.array([complex(c) for c in self.states[ih0]["e1"]])
                e2 = np.array([complex(c) for c in self.states[ih0]["e2"]])
                self.vmap_by_h12[(h1, h2)] = {"H": ip.I4_NP, "g1": ip.slash_np(e1), "g2": ip.slash_np(e2)}


# ---------------------------------------------------------------------------------------------------------------
# Components
# ---------------------------------------------------------------------------------------------------------------
def comp_onshell(P, mu2_mp, rule, sheet=-1, evanescent=True):
    r = RULES["onshell"][rule]
    F1, F2 = iv.onshell_form_factors_contour(P.K2_mp, P.m2_mp, mu2_mp, n_leg=r["n_leg"], h=mp.mpf(r["h"]), max_ord=2,
                                             sheet=sheet, evanescent=evanescent)
    return {"F1": {k: complex(v) for k, v in F1.items()}, "F2": {k: complex(v) for k, v in F2.items()},
            "F1_mp": F1, "F2_mp": F2}


def comp_compton(P, mu2_mp, rule, evanescent=True):
    n = RULES["compton"][rule]["n"]
    orig = iv.tanh_sinh_01
    iv.tanh_sinh_01 = lambda n_, umax=mp.mpf("4.4"): orig(n_, umax=umax)
    out, mp_out = {}, {}
    try:
        for nm, (po, pi) in P.offshell_specs.items():
            G = iv.offshell_vertex_2sector(po, pi, P.mt_mp, mu2_mp, n=n, max_ord=1, evanescent=evanescent)
            arr = np.zeros((4, 3, 4, 4), dtype=np.complex128)
            for mu in range(4):
                for ik, k in enumerate((-1, 0, 1)):
                    M = G[mu][k]
                    for a in range(4):
                        for b in range(4):
                            arr[mu, ik, a, b] = complex(M[a, b])
            out[nm] = arr
            mp_out[nm] = G
    finally:
        iv.tanh_sinh_01 = orig
    return out, mp_out


def comp_triR(P, mu2, rule):
    n = RULES["triR"][rule]["n_gl"]
    return {"T_R1": ip.closed_triangle_tensor_np(P.k_p1, P.k_negR1, P.mt, mu2, n_panels=1, n_gl=n, lam=0.0, max_ord=2),
            "T_R2": ip.closed_triangle_tensor_np(P.k_p2, P.k_negR2, P.mt, mu2, n_panels=1, n_gl=n, lam=0.0, max_ord=2)}


def comp_triS(P, mu2, rule, sheet=-1):
    r = RULES["triS"][rule]
    return {"T_S": ip.closed_triangle_tensor_np(P.k_Ps, P.k_negK, P.mt, mu2, n_panels=r["n_panels"], n_gl=r["n_gl"],
                                                lam=r["lam"], max_ord=2, sheet=sheet)}


PRIM_BOX = {
    ("H", "g1", "g2", "K"): ("H", "g1", "g2", "K"),
    ("H", "g2", "g1", "K"): ("H", "g2", "g1", "K"),
    ("H", "g1", "K", "g2"): ("H", "g1", "K", "g2"),
}
REV_BOX = {("H", "K", "g2", "g1"): ("H", "g1", "g2", "K"), ("H", "K", "g1", "g2"): ("H", "g2", "g1", "K"),
           ("H", "g2", "K", "g1"): ("H", "g1", "K", "g2")}


def comp_box(P, mu2, rule, sheet=-1, all_directed=True):
    """All six directed closed-top boxes, each integrated directly (Furry reversal is checked, not assumed)."""
    r = RULES["box"][P.name][rule]
    legs = {"H": P.q_H, "g1": P.k_p1, "g2": P.k_p2, "K": P.k_negK}
    out = {}
    keys = list(PRIM_BOX) + (list(REV_BOX) if all_directed else [])
    for key in keys:
        olegs = [(x, legs[x]) for x in key]
        out[key] = b2.closed_box_2d_exact_np(olegs, P.vmap_by_h12, P.mt, mu2, n_gl=r["n_gl"], lam=r["lam"], max_ord=2,
                                             sheet=sheet, edges=np.array(EDGES[r["edges"]]))
    if not all_directed:
        for rk, pk in REV_BOX.items():
            out[rk] = {hk: -out[pk][hk] for hk in out[pk]}
    return out


# ---------------------------------------------------------------------------------------------------------------
# Assembly
# ---------------------------------------------------------------------------------------------------------------
def parse_col(cc):
    return np.array([complex(float(Fraction(c[0])), float(Fraction(c[1]))) for c in cc], dtype=np.complex128)


TAGS = ("F1", "F2", "G")


def assemble(P, routes, onshell, compton, triR, triS, box, tree_vertex=False, nonborn=True, colour_scale=1.0):
    """Return {graph: [16 x list of (o, k, tag, complex)]}.

    tree_vertex=True replaces the one-loop vertex by the tree vertex (F1 = 1, F2 = 0, G = gamma^mu at o = 0) and the
    colour by the parent colour (x -6): the cells are then the one-loop parent 2<B|M1>_k of each graph's parent.
    nonborn=False keeps only the gamma^mu (Born) projection of the off-shell vertex (control).
    """
    nmax = 2 if tree_vertex else 1      # parents are needed (and anchored) through eps^2
    if tree_vertex:
        F1 = {0: 1.0 + 0j}
        F2 = {}
        colour_scale = colour_scale * (-6.0)
    else:
        F1, F2 = onshell["F1"], onshell["F2"]
    T_R1, T_R2, T_S = triR["T_R1"], triR["T_R2"], triS["T_S"]
    G_off = {}
    for nm, arr in compton.items():
        if tree_vertex:
            g = np.zeros_like(arr)
            g[:, 1] = ip.GAMMA_NP
            G_off[nm] = g
        elif not nonborn:
            g = np.zeros_like(arr)
            for ik in range(3):
                c_born = sum(ip.ETA_NP[mu] * np.trace(ip.GAMMA_NP[mu] @ arr[mu, ik]) for mu in range(4)) / 16.0
                g[:, ik] = c_born * ip.GAMMA_NP
            G_off[nm] = g
        else:
            G_off[nm] = arr
    out = {}
    for r in routes:
        nm, vc = r["name"], r["vertex_class"]
        col_r = parse_col(r["colour_coords"]) * colour_scale
        cells_h = []
        if vc == "K_onshell_box" or vc.startswith("K_onshell_Triangle"):
            if vc == "K_onshell_box":
                key = tuple("K" if x[0].startswith("q") else x[0] for x in r["closed_cycle"])
                D_dict = box[key]
            else:
                col_can = np.array([1j / 12.0, -1j / 12.0, 0j], dtype=np.complex128) * colour_scale
                assert np.allclose(col_r, col_can) or np.allclose(col_r, -col_can)
            for ih, (h, st, B) in enumerate(zip(P.hels, P.states, P.born)):
                p_vec, p_mag = {}, {}
                if vc == "K_onshell_box":
                    cw = 2.0 * complex(np.conj(B) @ ip.GRAM_NP @ col_r)
                    Dv = D_dict[(h[0], h[1])]
                    for k in (0, 1, 2):
                        p_vec[k] = complex(np.einsum("m,m,m->", ip.ETA_NP, Dv[:, k], P.J_vec[ih])) * (-1j / P.K2)
                        p_mag[k] = complex(np.einsum("m,m,m->", ip.ETA_NP, Dv[:, k], P.J_mag[ih])) * (-1j / P.K2)
                else:
                    cw = 2.0 * complex(np.conj(B) @ ip.GRAM_NP @ col_can)
                    e1 = np.array([complex(c) for c in st["e1"]])
                    e2 = np.array([complex(c) for c in st["e2"]])
                    for k in (0, 1, 2):
                        if vc == "K_onshell_TriangleR1":
                            Fv = np.einsum("m,mn->n", e1 * ip.ETA_NP, T_R1[:, :, k])
                            Vg = np.array([complex(c) for c in ip.ggg_vertex(P.R1, [mp.mpc(x) for x in Fv], P.p[1], st["e2"],
                                                                              [-c for c in P.K])])
                            den = P.R1_2 * P.K2
                        elif vc == "K_onshell_TriangleR2":
                            Fv = np.einsum("m,mn->n", e2 * ip.ETA_NP, T_R2[:, :, k])
                            Vg = np.array([complex(c) for c in ip.ggg_vertex(P.p[0], st["e1"], P.R2, [mp.mpc(x) for x in Fv],
                                                                              [-c for c in P.K])])
                            den = P.R2_2 * P.K2
                        else:
                            Vs = np.array([complex(c) for c in ip.ggg_vertex(P.p[0], st["e1"], P.p[1], st["e2"],
                                                                              [-c for c in P.P_s])])
                            Vg = np.einsum("m,mn->n", Vs * ip.ETA_NP, T_S[:, :, k])
                            den = P.s * P.K2
                        p_vec[k] = -ip.mdot_np(Vg, P.J_vec[ih]) / den
                        p_mag[k] = -ip.mdot_np(Vg, P.J_mag[ih]) / den
                cells = []
                for o, f in F1.items():
                    for k, pv in p_vec.items():
                        if o + k <= nmax:
                            cells.append((o, k, "F1", cw * f * pv))
                for o, f in F2.items():
                    for k, pm in p_mag.items():
                        if o + k <= nmax:
                            cells.append((o, k, "F2", cw * f * pm))
                cells_h.append(cells)
        elif vc.startswith("Compton_"):
            is_R1 = "ComptonR1" in vc
            is_bridge = "bridge_R" in vc
            out_t = r["out_corner_is_ext_t"]
            for ih, (h, st, B) in enumerate(zip(P.hels, P.states, P.born)):
                cw = 2.0 * complex(np.conj(B) @ ip.GRAM_NP @ col_r)
                e1 = np.array([complex(c) for c in st["e1"]])
                e2 = np.array([complex(c) for c in st["e2"]])
                ub = np.array([complex(st["ubar"][0, j]) for j in range(4)])
                vv = np.array([complex(st["v"][j, 0]) for j in range(4)])
                if is_R1:
                    T_tri, e_closed_lo, e_open, R_den = T_R1, e1 * ip.ETA_NP, e2, P.R1_2
                    vkey = ("R1_at_t" if out_t else "R1_at_tbar") if is_bridge else ("g2_at_t" if out_t else "g2_at_tbar")
                    R_at_t = out_t if is_bridge else (not out_t)
                    prop_mid = P.prop["3mR1"] if R_at_t else P.prop["3mp2"]
                else:
                    T_tri, e_closed_lo, e_open, R_den = T_R2, e2 * ip.ETA_NP, e1, P.R2_2
                    vkey = ("R2_at_t" if out_t else "R2_at_tbar") if is_bridge else ("g1_at_t" if out_t else "g1_at_tbar")
                    R_at_t = out_t if is_bridge else (not out_t)
                    prop_mid = P.prop["3mR2"] if R_at_t else P.prop["3mp1"]
                F_c = {k: np.einsum("m,mn->n", e_closed_lo, T_tri[:, :, k]) for k in (0, 1, 2)}
                G_arr = G_off[vkey]
                se_open = 1j * ip.slash_np(e_open)
                e_open_lo = e_open * ip.ETA_NP
                cells = []
                for kc in (0, 1, 2):
                    for ikv, kv in enumerate((-1, 0, 1)):
                        if kc + kv > nmax or (tree_vertex and kv != 0):
                            continue
                        if is_bridge:
                            Vb = (1.0 / R_den) * np.einsum("m,mij->ij", F_c[kc] * ip.ETA_NP, G_arr[:, ikv])
                            Vo = se_open
                        else:
                            Vb = (1.0 / R_den) * ip.slash_np(F_c[kc])
                            Vo = 1j * np.einsum("m,mij->ij", e_open_lo, G_arr[:, ikv])
                        amp = ub @ Vb @ prop_mid @ Vo @ vv if R_at_t else ub @ Vo @ prop_mid @ Vb @ vv
                        cells.append((kv, kc, "G", cw * (-1j * complex(amp))))
                cells_h.append(cells)
        else:
            raise ValueError(vc)
        out[nm] = cells_h
    return out


def series_from_cells(cells_h, orders=ORDERS):
    """Per helicity product series {n: complex} from cells."""
    res = []
    for cells in cells_h:
        s = {n: 0j for n in orders}
        for o, k, _, v in cells:
            if o + k in s:
                s[o + k] += v
        res.append(s)
    return res


def parent_series(cells_h):
    """Tree-vertex cells -> per helicity parent series {k: complex}, k = 0..2."""
    res = []
    for cells in cells_h:
        s = {k: 0j for k in (0, 1, 2)}
        for o, k, _, v in cells:
            assert o == 0
            s[k] += v
        res.append(s)
    return res


# ---------------------------------------------------------------------------------------------------------------
# Anchors (computed in the production process, recorded in the run file)
# ---------------------------------------------------------------------------------------------------------------
def compton_wti(P, compton_mp, mu2_mp, with_nonborn=False):
    """Inhomogeneous WTI residual of the 8 off-shell vertices, per order, with a sign-flip control; optionally the
    non-Born (not proportional to gamma^mu) Frobenius fraction per order."""
    wti, nonborn = {}, {}
    nx = RULES["self_energy_nx"]
    orig = iv.tanh_sinh_01
    iv.tanh_sinh_01 = lambda n_, umax=mp.mpf("4.4"): orig(n_, umax=umax)
    try:
        se = {}
        for nm, (po, pi) in P.offshell_specs.items():
            G = compton_mp[nm]
            q = [a - b for a, b in zip(po, pi)]
            for key, pv in (("o", po), ("i", pi)):
                t = tuple(str(x) for x in pv)
                if t not in se:
                    se[t] = iv.self_energy_1loop(pv, P.mt_mp, mu2_mp, n_x=nx, max_ord=1)
            So, Si = se[tuple(str(x) for x in po)], se[tuple(str(x) for x in pi)]
            w = {}
            for k in (-1, 0, 1):
                lhs = q[0] * G[0][k] - q[1] * G[1][k] - q[2] * G[2][k] - q[3] * G[3][k]
                rhs = -(So[k] - Si[k])
                diff = max(abs(lhs[a, b] - rhs[a, b]) for a in range(4) for b in range(4))
                scale = max(abs(rhs[a, b]) for a in range(4) for b in range(4))
                w[f"eps{k}"] = float(diff / scale)
                # sign-flip control: the WTI must reject -Gamma
                lhs_f = -lhs
                w[f"sign_flip_eps{k}"] = float(max(abs(lhs_f[a, b] - rhs[a, b]) for a in range(4) for b in range(4)) / scale)
            wti[nm] = w
            # non-Born fraction at each order (the off-shell vertex is not proportional to gamma^mu)
            nb = {}
            for k in (-1, 0, 1):
                arr = [G[mu][k] for mu in range(4)]
                cb = sum(iv.METRIC[mu] * sum((iv.GAMMA[mu] * arr[mu])[a, a] for a in range(4)) for mu in range(4)) / 16
                rem = mp.sqrt(sum(abs((arr[mu] - cb * iv.GAMMA[mu])[a, b]) ** 2 for mu in range(4) for a in range(4) for b in range(4)))
                tot = mp.sqrt(sum(abs(arr[mu][a, b]) ** 2 for mu in range(4) for a in range(4) for b in range(4)))
                nb[f"eps{k}"] = float(rem / tot)
            nonborn[nm] = nb
    finally:
        iv.tanh_sinh_01 = orig
    return (wti, nonborn) if with_nonborn else wti


def vertex_anchors(P, onshell_L1, compton_mp, mu2_mp, rule):
    out = {}
    F1, F2 = onshell_L1["F1_mp"], onshell_L1["F2_mp"]
    F1_pole = iv.onshell_F1_pole_analytic(P.K2_mp, P.m2_mp)
    F2_ana, F2_disp = iv.onshell_F2_analytic_and_dispersion(P.K2_mp, P.m2_mp, n_leg=64)
    r = RULES["onshell"][rule]
    _, F2_ws = iv.onshell_form_factors_contour(P.K2_mp, P.m2_mp, mu2_mp, n_leg=r["n_leg"], h=mp.mpf(r["h"]), max_ord=2,
                                               sheet=+1)
    out["onshell_K"] = {
        "K2_over_m2": float(P.K2_mp / P.m2_mp), "beta": float(mp.sqrt(1 - 4 * P.m2_mp / P.K2_mp)),
        "F1_pole_vs_analytic_rel": float(abs(F1[-1] - F1_pole) / abs(F1_pole)),
        "F2_eps0_vs_analytic_rel": float(abs(F2[0] - F2_ana) / abs(F2_ana)),
        "F2_eps0_vs_dispersion_rel": float(abs(F2[0] - F2_disp) / abs(F2_disp)),
        "analytic_vs_dispersion_rel": float(abs(F2_ana - F2_disp) / abs(F2_ana)),
        "wrong_sheet_F2_eps0_rel_shift": float(abs(F2_ws[0] - F2[0]) / abs(F2[0])),
        "wrong_sheet_F2_is_conjugate_rel": float(abs(F2_ws[0] - mp.conj(F2[0])) / abs(F2[0])),
        "F1_eps_m1_analytic": [float(mp.re(F1_pole)), float(mp.im(F1_pole))],
        "F1_series": {str(k): [float(mp.re(v)), float(mp.im(v))] for k, v in sorted(F1.items())},
        "F2_series": {str(k): [float(mp.re(v)), float(mp.im(v))] for k, v in sorted(F2.items())},
    }
    # Compton WTI (colour stripped; constrains only the q-longitudinal part): q.Gamma = -(Sigma(p_out) - Sigma(p_in))
    wti, nonborn = compton_wti(P, compton_mp, mu2_mp, with_nonborn=True)
    out["offshell_8_wti_rel"] = wti
    out["offshell_8_nonborn_frobenius_fraction"] = nonborn
    # Schwinger limit (q^2 = 0, point independent but recomputed here)
    F1_0, F2_0 = iv.onshell_form_factors_contour(mp.mpf(0), P.m2_mp, P.m2_mp, n_leg=48, max_ord=1)
    schw = 1 / (8 * mp.pi ** 2)
    out["schwinger"] = {"F2_q0_vs_1_over_8pi2_rel": float(abs(F2_0[0] - schw) / schw),
                        "F1_q0_pole_vs_3_over_16pi2_rel": float(abs(F1_0[-1] - 3 / (16 * mp.pi ** 2)) / (3 / (16 * mp.pi ** 2)))}
    return out


def parent_ward(P, triR, triS):
    out = {}
    for nm, T, v1, v2 in (("T_R1", triR["T_R1"], P.k_p1, P.k_negR1), ("T_R2", triR["T_R2"], P.k_p2, P.k_negR2),
                          ("T_S", triS["T_S"], P.k_Ps, P.k_negK)):
        w1 = float(np.max(np.abs(np.einsum("m,mnk->nk", v1 * ip.ETA_NP, T))) / np.max(np.abs(T) * np.linalg.norm(v1)))
        w2 = float(np.max(np.abs(np.einsum("n,mnk->mk", v2 * ip.ETA_NP, T))) / np.max(np.abs(T) * np.linalg.norm(v2)))
        out[nm] = {"leg1_rel": w1, "leg2_rel": w2}
    return out


def box_checks(P, box):
    furry = []
    for rk, pk in REV_BOX.items():
        for hk in box[pk]:
            furry.append(float(np.max(np.abs(box[rk][hk] + box[pk][hk])) / np.max(np.abs(box[pk][hk]))))
    wk = []
    for hk in P.vmap_by_h12:
        D_tot = box[("H", "g1", "g2", "K")][hk] - box[("H", "g2", "g1", "K")][hk] - box[("H", "g1", "K", "g2")][hk]
        kd = np.einsum("m,mk->k", P.k_negK * ip.ETA_NP, D_tot)
        wk.append(float(np.max(np.abs(kd)) / (np.max(np.abs(D_tot)) * np.linalg.norm(P.k_negK))))
    return {"furry_max_rel": max(furry), "six_box_K_contraction_rel_not_a_ward_identity": max(wk)}


def timed(fn, *a, **kw):
    t0, c0 = time.perf_counter(), time.process_time()
    r = fn(*a, **kw)
    return r, {"wall_s": round(time.perf_counter() - t0, 3), "cpu_s": round(time.process_time() - c0, 3)}


def log_mu2_shift(mt, mu2):
    return 2.0 * math.log(mu2 / mt ** 2)
