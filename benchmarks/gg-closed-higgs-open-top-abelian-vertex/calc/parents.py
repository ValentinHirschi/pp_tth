"""Independent from-scratch 1-loop closed-Higgs parent calculator (all 6 classes, through eps^2).

Computes from first principles (zero producer imports, zero shared engine_g/atoms_g):
  1. Tree Born amplitude (exact 8 diagrams, SU(3) ordered basis (T^aT^b, T^bT^a, delta))
  2. Closed-top triangles {H, g_i, R_i} (ComptonR1, ComptonR2, TriangleR1, TriangleR2) via 2D GL
  3. Closed-top triangle {H, s, K} (TriangleS, above threshold) via projective contour 2D GL
  4. Closed-top 6 directed boxes {H, g1, g2, K} (Box, above threshold, incl. 500 GeV near-threshold)
     via vectorized numpy complex128 projective-contour 3D Gauss-Legendre, returning BOTH:
       - standard vector open current J_vec^mu = ubar(p3) gamma^mu v(p4)
       - magnetic open current J_mag^mu = ubar(p3) (i sigma^{mu nu} K_nu / (2 m_t)) v(p4)
     through eps^2, per directed graph AND per helicity!

Verifies all 6 classes against public MadLoop (closed_higgs_classes.csv, all 16 helicities)
and the 6-box class through eps^2 against public 759b99e (gg-heavy-six-boxes-check/results.json).
"""
import csv
import json
import math
import time
from fractions import Fraction
from pathlib import Path

import mpmath as mp
import numpy as np

mp.mp.dps = 35

REPO = Path(__file__).resolve().parents[3]  # portable: <repo>/benchmarks/<package>/calc/<module>.py

# ---- Exact SU(3) Gram matrix for (T^A T^B, T^B T^A, delta^{AB} delta_{ij}) ----
GRAM_NP = np.array([
    [16.0 / 3.0, -2.0 / 3.0, 4.0],
    [-2.0 / 3.0, 16.0 / 3.0, 4.0],
    [4.0, 4.0, 24.0],
], dtype=np.complex128)

# ---- 4D Dirac algebra (Dirac representation, numpy complex128 + mpmath) ----
I2_NP = np.eye(2, dtype=np.complex128)
Z2_NP = np.zeros((2, 2), dtype=np.complex128)
SIG_NP = [
    np.array([[0, 1], [1, 0]], dtype=np.complex128),
    np.array([[0, -1j], [1j, 0]], dtype=np.complex128),
    np.array([[1, 0], [0, -1]], dtype=np.complex128),
]


def _blk_np(a, b, c, d):
    return np.block([[a, b], [c, d]])


GAMMA_NP = np.array([_blk_np(I2_NP, Z2_NP, Z2_NP, -I2_NP)] + [_blk_np(Z2_NP, s, -s, Z2_NP) for s in SIG_NP])
GAMMA5_NP = 1j * GAMMA_NP[0] @ GAMMA_NP[1] @ GAMMA_NP[2] @ GAMMA_NP[3]
assert np.allclose(GAMMA5_NP @ GAMMA5_NP, np.eye(4))
for _mu in range(4):
    assert np.allclose(GAMMA5_NP @ GAMMA_NP[_mu] + GAMMA_NP[_mu] @ GAMMA5_NP, 0)
ETA_NP = np.array([1.0, -1.0, -1.0, -1.0], dtype=np.complex128)
I4_NP = np.eye(4, dtype=np.complex128)

# mpmath gamma matrices
I2_MP = mp.eye(2)
Z2_MP = mp.zeros(2)
SIG_MP = [
    mp.matrix([[0, 1], [1, 0]]),
    mp.matrix([[0, -1j], [1j, 0]]),
    mp.matrix([[1, 0], [0, -1]]),
]


def _blk_mp(a, b, c, d):
    M = mp.matrix(4, 4)
    for i in range(2):
        for j in range(2):
            M[i, j], M[i, j + 2], M[i + 2, j], M[i + 2, j + 2] = a[i, j], b[i, j], c[i, j], d[i, j]
    return M


GAMMA_MP = [_blk_mp(I2_MP, Z2_MP, Z2_MP, -I2_MP)] + [_blk_mp(Z2_MP, s, -s, Z2_MP) for s in SIG_MP]
I4_MP = mp.eye(4)


def mdot_mp(a, b):
    return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]


def mdot_np(a, b):
    return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]


def slash_mp(p):
    return GAMMA_MP[0] * p[0] - GAMMA_MP[1] * p[1] - GAMMA_MP[2] * p[2] - GAMMA_MP[3] * p[3]


def slash_np(p):
    return GAMMA_NP[0] * p[0] - GAMMA_NP[1] * p[1] - GAMMA_NP[2] * p[2] - GAMMA_NP[3] * p[3]


def _chi_mp(p, lam):
    px, py, pz = p[1], p[2], p[3]
    n = mp.sqrt(px * px + py * py + pz * pz)
    th = mp.acos(pz / n)
    ph = mp.atan2(py, px) if (px or py) else mp.mpf(0)
    if lam > 0:
        return mp.matrix([mp.cos(th / 2), mp.expj(ph) * mp.sin(th / 2)])
    return mp.matrix([-mp.expj(-ph) * mp.sin(th / 2), mp.cos(th / 2)])


def u_spinor_mp(p, m, lam):
    n = mp.sqrt(p[1] ** 2 + p[2] ** 2 + p[3] ** 2)
    c = _chi_mp(p, lam)
    a, b = mp.sqrt(p[0] + m), lam * n / mp.sqrt(p[0] + m)
    return mp.matrix([a * c[0], a * c[1], b * c[0], b * c[1]])


def v_spinor_mp(p, m, lam):
    n = mp.sqrt(p[1] ** 2 + p[2] ** 2 + p[3] ** 2)
    c = _chi_mp(p, -lam)
    a, b = -lam * n / mp.sqrt(p[0] + m), mp.sqrt(p[0] + m)
    return mp.matrix([a * c[0], a * c[1], b * c[0], b * c[1]])


def bar_mp(u):
    return (GAMMA_MP[0].T * u.conjugate()).T


def eps_in_mp(p, lam):
    px, py, pz = p[1], p[2], p[3]
    n = mp.sqrt(px * px + py * py + pz * pz)
    th = mp.acos(pz / n)
    ph = mp.atan2(py, px) if (px or py) else mp.mpf(0)
    s2 = 1 / mp.sqrt(2)
    return [
        mp.mpc(0),
        s2 * (-lam * mp.cos(th) * mp.cos(ph) + 1j * mp.sin(ph)),
        s2 * (-lam * mp.cos(th) * mp.sin(ph) - 1j * mp.cos(ph)),
        s2 * lam * mp.sin(th),
    ]


def helicity_list():
    return [tuple(2 * ((i >> j) & 1) - 1 for j in (3, 2, 1, 0)) for i in range(16)]


def hel_str(h):
    return "".join("+" if x > 0 else "-" for x in h)


def load_public_point(name):
    pts = json.loads((REPO / "benchmarks/gg-single-heavy-gluon-ghost/fixtures/points.json").read_text())
    p = pts[name]
    mt_frac = Fraction(p["mt"])
    mh_frac = Fraction(p["mh"])
    mt = mp.mpf(mt_frac.numerator) / mt_frac.denominator
    mh = mp.mpf(mh_frac.numerator) / mh_frac.denominator
    # Binary64 momenta as stored in public JSON (with p5 := p1 + p2 - p3 - p4 exact closure!)
    moms = [[mp.mpf(c) for c in v] for v in p["momenta_GeV"]]
    p5_closure = [moms[0][i] + moms[1][i] - moms[2][i] - moms[3][i] for i in range(4)]
    moms[4] = p5_closure
    return {"name": name, "mt": mt, "mh": mh, "mt_frac": mt_frac, "momenta": moms}


def external_states(pt, hel, ref_top=False):
    p1, p2, p3, p4, _ = pt["momenta"]
    mt = pt["mt"]
    h1, h2, h3, h4 = hel
    e1 = eps_in_mp(p1, h1)
    e2 = eps_in_mp(p2, h2)
    if ref_top:
        c1 = mdot_mp(e1, p3) / mdot_mp(p1, p3)
        e1 = [a - c1 * b for a, b in zip(e1, p1)]
        c2 = mdot_mp(e2, p3) / mdot_mp(p2, p3)
        e2 = [a - c2 * b for a, b in zip(e2, p2)]
    return {
        "e1": e1,
        "e2": e2,
        "ubar": bar_mp(u_spinor_mp(p3, mt, h3)),
        "v": v_spinor_mp(p4, mt, h4),
    }


def ggg_vertex(k1, e1, k2, e2, k3):
    """Lorentz factor V^{rho}(k1,e1; k2,e2; k3) contracted with e1_mu e2_nu (all k1,k2,k3 incoming):
      V^{mu nu rho} = g^{mu nu}(k1 - k2)^rho + g^{nu rho}(k2 - k3)^mu + g^{rho mu}(k3 - k1)^nu
    Returns contravariant 4-vector V^rho.
    """
    e1e2 = mdot_mp(e1, e2)
    k2mk3_e1 = mdot_mp([a - b for a, b in zip(k2, k3)], e1)
    k3mk1_e2 = mdot_mp([a - b for a, b in zip(k3, k1)], e2)
    return [
        e1e2 * (k1[r] - k2[r]) + k2mk3_e1 * e2[r] + k3mk1_e2 * e1[r]
        for r in range(4)
    ]


def top_prop_mp(p, mt):
    return 1j * (slash_mp(p) + mt * I4_MP) / (mdot_mp(p, p) - mt * mt)


def born_ordered(pt, st):
    """Independent tree Born amplitude M0 in ordered basis (T^A T^B, T^B T^A, delta^{AB} delta_{ij}).
    8 tree diagrams:
      6 Abelian (permutations of g1, g2, H on open top line):
        3 with colour T^A T^B (g1 closer to t, g2 closer to tbar):
          (g1, g2, H), (g1, H, g2), (H, g1, g2)
        3 with colour T^B T^A (g2 closer to t, g1 closer to tbar):
          (g2, g1, H), (g2, H, g1), (H, g2, g1)
      2 s-channel (g1, g2 -> g*(s) -> open top line with H attached to t or tbar):
        colour f^{ABC} T^C = -i (T^A T^B - T^B T^A)!
    Recall i M0 = sum(diagrams) => M0 = -i * sum(diagrams).
    """
    p1, p2, p3, p4, p5 = pt["momenta"]
    mt = pt["mt"]
    e1, e2, ub, vv = st["e1"], st["e2"], st["ubar"], st["v"]
    se1 = 1j * slash_mp(e1)
    se2 = 1j * slash_mp(e2)
    sH = -1j * I4_MP

    def chain(items):
        # items: list of (matrix, incoming_mom_change_to_right)
        # Wait: walking from t (p3, outgoing) toward tbar (p4, outgoing = -p4 incoming):
        # At each vertex with incoming momentum q_in (p1, p2 for gluons, -p5 for outgoing H):
        # momentum flowing along arrow BEFORE vertex = momentum AFTER vertex - q_in.
        # Starting at t: momentum leaving last vertex = p3.
        # After vertex 0 (with q_in0), propagator carries p_mid1 = p3 - q_in0.
        # After vertex 1 (with q_in1), propagator carries p_mid2 = p3 - q_in0 - q_in1.
        # After vertex 2 (with q_in2), momentum = p3 - q_in0 - q_in1 - q_in2 = -p4!
        M = I4_MP
        p_cur = list(p3)
        for idx, (mat, qin) in enumerate(items):
            M = M * mat
            if idx < len(items) - 1:
                p_cur = [a - b for a, b in zip(p_cur, qin)]
                M = M * top_prop_mp(p_cur, mt)
        return (ub * M * vv)[0, 0]

    neg_p5 = [-c for c in p5]
    # T^A T^B (g1 before g2)
    d_ab = (
        chain([(se1, p1), (se2, p2), (sH, neg_p5)])
        + chain([(se1, p1), (sH, neg_p5), (se2, p2)])
        + chain([(sH, neg_p5), (se1, p1), (se2, p2)])
    )
    # T^B T^A (g2 before g1)
    d_ba = (
        chain([(se2, p2), (se1, p1), (sH, neg_p5)])
        + chain([(se2, p2), (sH, neg_p5), (se1, p1)])
        + chain([(sH, neg_p5), (se2, p2), (se1, p1)])
    )
    # s-channel: g1(p1, A), g2(p2, B) -> g*(P_s, C) with incoming k3 = -(p1+p2)
    Ps = [a + b for a, b in zip(p1, p2)]
    neg_Ps = [-c for c in Ps]
    s_val = mdot_mp(Ps, Ps)
    V_ggg = ggg_vertex(p1, e1, p2, e2, neg_Ps)  # contravariant V^rho
    # Gluon propagator: -i g_{rho sigma} / s_val; open ttg vertex: i gamma^sigma T^C
    # Wait: ggg_vertex has f^{ABC}; f^{ABC} T^C = -i (T^A T^B - T^B T^A).
    # Kinematic part of ggg + prop + ttg = (-i / s_val) * (i * slash(V_ggg)) = (1 / s_val) * slash(V_ggg).
    sg = (1 / s_val) * slash_mp(V_ggg)
    d_s = (
        chain([(sg, Ps), (sH, neg_p5)])
        + chain([(sH, neg_p5), (sg, Ps)])
    )
    # Colour of d_s is f^{ABC} T^C = -i (T^A T^B - T^B T^A)
    c_ab = -1j * (d_ab + (-1j) * d_s)
    c_ba = -1j * (d_ba + (+1j) * d_s)
    return [c_ab, c_ba, mp.mpc(0)]


def born_gram_dot(B, M):
    acc = mp.mpc(0)
    for x in range(3):
        for y in range(3):
            acc += mp.conj(B[x]) * mp.mpf(GRAM_NP[x, y].real) * M[y]
    return acc


# =========================================================================
# 2. INDEPENDENT CLOSED-TOP TRIANGLE TENSOR D^{mu nu}_tri(k1, k2; eps)
# =========================================================================
def _gl_01_np(n):
    xs, ws = np.polynomial.legendre.leggauss(n)
    return 0.5 * (xs + 1.0), 0.5 * ws


def gamma1_np(max_ord=4):
    from . import vertex as iv
    g1 = iv.gamma1_series(max_ord)
    return np.array([complex(g1[k]) for k in range(max_ord + 1)], dtype=np.complex128)


def _comp_gl(n_panels, n_gl):
    t1, w1 = _gl_01_np(n_gl)
    if n_panels <= 1:
        return t1, w1
    edges = np.linspace(0.0, 1.0, n_panels + 1)
    t_all = np.concatenate([edges[i] + (edges[i + 1] - edges[i]) * t1 for i in range(n_panels)])
    w_all = np.concatenate([(edges[i + 1] - edges[i]) * w1 for i in range(n_panels)])
    return t_all, w_all


def closed_triangle_tensor_np(k1, k2, mt, mu2, n_panels=1, n_gl=48, lam=0.0, alpha_frac=0.02, max_ord=2, sheet=-1):
    """Exact D-dim HV closed-top triangle D^{mu nu}_tri(k1, k2; eps) (ONE orientation, colour stripped!).
    Uses locally-normalized projective contour deformation with exact analytic Jacobian when lam != 0.
    """
    k1 = np.asarray(k1, dtype=np.complex128)
    k2 = np.asarray(k2, dtype=np.complex128)
    pH = k1 + k2
    k1_2 = mdot_np(k1, k1)
    k2_2 = mdot_np(k2, k2)
    pH_2 = mdot_np(pH, pH)
    m2 = float(mt) ** 2

    t, w = _comp_gl(n_panels, n_gl)
    U, V = np.meshgrid(t, t, indexing="ij")
    WU, WV = np.meshgrid(w, w, indexing="ij")
    x0 = U
    y0 = (1.0 - U) * V
    z0 = (1.0 - U) * (1.0 - V)
    jac0 = 1.0 - U

    if lam != 0.0:
        # Locally-normalized projective contour on 2-simplex:
        # X_a = x0_a + i * sheet * lam * x0_a * (g_a - g_avg) / D_norm
        # where D_norm = sqrt(sum_a (g_a - g_avg)^2 + (alpha_frac * m2)^2).
        a0_sq = (alpha_frac * m2) ** 2
        gx = -z0 * k1_2 - y0 * pH_2
        gy = -z0 * k2_2 - x0 * pH_2
        gz = -x0 * k1_2 - y0 * k2_2
        g_avg = x0 * gx + y0 * gy + z0 * gz
        rx, ry, rz = gx - g_avg, gy - g_avg, gz - g_avg
        r2 = rx * rx + ry * ry + rz * rz + a0_sq
        D_norm = np.sqrt(r2)
        s = (1j * sheet * lam) / D_norm

        x = x0 + s * x0 * rx
        y = y0 + s * y0 * ry
        z = z0 + s * z0 * rz

        # Exact analytic derivatives w.r.t. (U, V)
        dx0_du, dx0_dv = np.ones_like(U), np.zeros_like(U)
        dy0_du, dy0_dv = -V, 1.0 - U
        dz0_du, dz0_dv = -(1.0 - V), -(1.0 - U)

        def deriv_xy(dx0, dy0, dz0):
            dgx = -dz0 * k1_2 - dy0 * pH_2
            dgy = -dz0 * k2_2 - dx0 * pH_2
            dgz = -dx0 * k1_2 - dy0 * k2_2
            dga = (dx0 * gx + x0 * dgx) + (dy0 * gy + y0 * dgy) + (dz0 * gz + z0 * dgz)
            drx, dry, drz = dgx - dga, dgy - dga, dgz - dga
            # d(1/D_norm) = -(rx*drx + ry*dry + rz*drz) / (D_norm^3)
            ds = -s * (rx * drx + ry * dry + rz * drz) / r2
            dx = dx0 + ds * (x0 * rx) + s * (dx0 * rx + x0 * drx)
            dy = dy0 + ds * (y0 * ry) + s * (dy0 * ry + y0 * dry)
            return dx, dy

        dx_du, dy_du = deriv_xy(dx0_du, dy0_du, dz0_du)
        dx_dv, dy_dv = deriv_xy(dx0_dv, dy0_dv, dz0_dv)
        jac = dx_du * dy_dv - dx_dv * dy_du
    else:
        x, y, z, jac = x0, y0, z0, jac0

    Delta = m2 - x * z * k1_2 - y * z * k2_2 - x * y * pH_2
    if lam != 0.0:
        assert np.all(Delta.imag * sheet >= -1e-11 * m2), f"Triangle contour crossed cut: min={np.min(Delta.imag * sheet)}"
    W = WU * WV * jac

    # pA = (1-x) k1 + y k2, pB = -x k1 + y k2, pC = -x k1 - (1-y) k2
    # Express Tr_const^{mu nu} directly in tensor basis:
    #   g^{mu nu}, k1^mu k1^nu, k1^mu k2^nu, k2^mu k1^nu, k2^mu k2^nu!
    pA_1, pA_2 = 1.0 - x, y
    pB_1, pB_2 = -x, y
    pC_1, pC_2 = -x, -(1.0 - y)
    k1k2 = mdot_np(k1, k2)

    def dot_p(a1, a2, b1, b2):
        return a1 * b1 * k1_2 + (a1 * b2 + a2 * b1) * k1k2 + a2 * b2 * k2_2

    pApB = dot_p(pA_1, pA_2, pB_1, pB_2)
    pApC = dot_p(pA_1, pA_2, pC_1, pC_2)
    pBpC = dot_p(pB_1, pB_2, pC_1, pC_2)

    # Inside 4*mt * [ ... ]:
    # g^{mu nu} coeff: (-pApB + pApC - pBpC + m2)
    c_g = -pApB + pApC - pBpC + m2
    # k_i^mu k_j^nu coeffs from:
    #   (pA^mu pB^nu + pA^nu pB^mu) + (pA^mu pC^nu - pA^nu pC^mu) + (pB^mu pC^nu + pB^nu pC^mu)
    c_11 = 2.0 * pA_1 * pB_1 + 0.0 + 2.0 * pB_1 * pC_1
    c_22 = 2.0 * pA_2 * pB_2 + 0.0 + 2.0 * pB_2 * pC_2
    c_12 = (pA_1 * pB_2 + pA_2 * pB_1) + (pA_1 * pC_2 - pA_2 * pC_1) + (pB_1 * pC_2 + pB_2 * pC_1)
    c_21 = (pA_2 * pB_1 + pA_1 * pB_2) + (pA_2 * pC_1 - pA_1 * pC_2) + (pB_2 * pC_1 + pB_1 * pC_2)

    # Expand (mu^2 / Delta)^eps = exp(eps * (log(mu^2) - log(Delta)))
    L = np.log(float(mu2)) - np.log(Delta)
    invD = 1.0 / Delta
    # Integrands for the 5 tensor structures (after dividing by Delta, and adding 4*mt*g^{mu nu} for the quad term)
    # Full integrand before (-i / 16pi^2) * Gamma(1+eps) * 4 * mt:
    #   g^{mu nu}: (1 - c_g / Delta)
    #   k_i^mu k_j^nu: -c_{ij} / Delta
    f_g = 1.0 - c_g * invD
    f_11 = -c_11 * invD
    f_12 = -c_12 * invD
    f_21 = -c_21 * invD
    f_22 = -c_22 * invD

    g1 = gamma1_np(max_ord)
    raw_c = {name: np.zeros(max_ord + 1, dtype=np.complex128) for name in ("g", "11", "12", "21", "22")}
    pw = np.ones_like(L)
    fac = 1.0
    for k in range(max_ord + 1):
        if k > 0:
            pw = pw * L
            fac *= k
        wk = W * (pw / fac)
        raw_c["g"][k] = np.sum(wk * f_g)
        raw_c["11"][k] = np.sum(wk * f_11)
        raw_c["12"][k] = np.sum(wk * f_12)
        raw_c["21"][k] = np.sum(wk * f_21)
        raw_c["22"][k] = np.sum(wk * f_22)

    # Convolve with Gamma(1+eps) and multiply by (-i / 16pi^2) * 4 * mt
    pref = (-1j / (16.0 * math.pi ** 2)) * (4.0 * float(mt))
    G_mat = np.diag(ETA_NP)
    T = np.zeros((4, 4, max_ord + 1), dtype=np.complex128)
    basis_mats = {
        "g": G_mat,
        "11": np.outer(k1, k1),
        "12": np.outer(k1, k2),
        "21": np.outer(k2, k1),
        "22": np.outer(k2, k2),
    }
    for name, mat in basis_mats.items():
        # series multiply g1 * raw_c[name]
        ser = np.zeros(max_ord + 1, dtype=np.complex128)
        for a in range(max_ord + 1):
            for b in range(max_ord + 1 - a):
                ser[a + b] += g1[a] * raw_c[name][b]
        T += pref * mat[:, :, None] * ser[None, None, :]
    return T


# =========================================================================
# 3. INDEPENDENT CLOSED-TOP 6 DIRECTED BOXES (VECTORIZED 3D CONTOUR GL)
# =========================================================================
def _open_box_matrix_batch(W_list, k_idx, S0, S1, S2, S3):
    """Fast vectorized exact HV open-slot 4x4 matrices (N, 4, 4) so that
      Tr[ gamma^mu @ R_0 ] = N0(mu),
      Tr[ gamma^mu @ R_4D ] = T2_4D(mu),
      Tr[ gamma^mu @ R_g5 ] = T2_g5(mu)
    for all mu=0..3 simultaneously without looping over mu!

    Cyclic trace: Tr[ W0 S1 W1 S2 W2 S3 W3 S0 ].
    If we cyclically shift so that slot k_idx (where W_{k_idx} = gamma^mu) is FIRST:
      Tr[ gamma^mu @ (A0 @ B1 @ A1 @ B2 @ A2 @ B3 @ A3) ]
    where:
      S_cyc = [S_{(k_idx+1)%4}, S_{(k_idx+2)%4}, S_{(k_idx+3)%4}, S_{k_idx}]  (the 4 propagators after gamma^mu)
      V_cyc = [W_{(k_idx+1)%4}, W_{(k_idx+2)%4}, W_{(k_idx+3)%4}]             (the 3 other vertices)
    Then:
      R_0 = S_cyc[0] @ V_cyc[0] @ S_cyc[1] @ V_cyc[1] @ S_cyc[2] @ V_cyc[2] @ S_cyc[3]
    and for any replacement matrix G (gamma^rho or gamma5), replacing each of the 6 pairs of S_cyc[0..3] by G:
      Let Q0 = S_cyc[0], Q1 = V_cyc[0]@S_cyc[1], Q2 = V_cyc[1]@S_cyc[2], Q3 = V_cyc[2]@S_cyc[3]
      and for G: G0 = G, G1 = V_cyc[0]@G, G2 = V_cyc[1]@G, G3 = V_cyc[2]@G.
      The 6 pairs of (0,1,2,3) are:
        (0,1): (G0 @ G1) @ (Q2 @ Q3)
        (0,2): (G0 @ Q1) @ (G2 @ Q3)
        (0,3): (G0 @ Q1 @ Q2) @ G3
        (1,2): (Q0 @ G1) @ (G2 @ Q3)
        (1,3): (Q0 @ G1 @ Q2) @ G3
        (2,3): (Q0 @ Q1) @ (G2 @ G3)
    Pure 4x4 `@` multiplies only — 100x faster than 4-operand einsum!
    """
    S_all = [S0, S1, S2, S3]
    Sc = [S_all[(k_idx + 1) % 4], S_all[(k_idx + 2) % 4], S_all[(k_idx + 3) % 4], S_all[k_idx]]
    Vc = [W_list[(k_idx + 1) % 4], W_list[(k_idx + 2) % 4], W_list[(k_idx + 3) % 4]]

    Q0 = Sc[0]
    Q1 = Vc[0] @ Sc[1]
    Q2 = Vc[1] @ Sc[2]
    Q3 = Vc[2] @ Sc[3]
    Q01 = Q0 @ Q1
    Q12 = Q1 @ Q2
    Q23 = Q2 @ Q3
    R0 = Q01 @ Q23

    def pair_mat(G):
        G0 = G
        G1 = Vc[0] @ G
        G2 = Vc[1] @ G
        G3 = Vc[2] @ G
        acc = (G0 @ G1) @ Q23
        acc = acc + (G0 @ Q1) @ (G2 @ Q3)
        acc = acc + (G0 @ Q12) @ G3
        acc = acc + (Q0 @ G1) @ (G2 @ Q3)
        acc = acc + ((Q0 @ G1) @ Q2) @ G3
        acc = acc + Q01 @ (G2 @ G3)
        return acc

    R4D = ETA_NP[0] * pair_mat(GAMMA_NP[0])
    for rho in range(1, 4):
        R4D = R4D + ETA_NP[rho] * pair_mat(GAMMA_NP[rho])
    Rg5 = pair_mat(GAMMA5_NP)
    return R0, R4D, Rg5


def closed_box_all_hels_np(order_legs, vmap_by_h12, mt, mu2, n_panels=3, n_gl=20, lam=0.8, alpha_frac=0.02, max_ord=2, sheet=-1):
    """Evaluate ONE directed closed-top box for ALL (h1, h2) pairs in `vmap_by_h12` in a single 3D pass!
    Uses locally-normalized projective contour deformation with exact analytic Jacobian.
    Returns (dict (h1,h2) -> array(4, max_ord+1), min_im_check).
    """
    q_in = [np.asarray(q, dtype=np.complex128) for _, q in order_legs]
    assert np.allclose(sum(q_in), 0, atol=1e-11), f"Momentum not conserved in box: {sum(q_in)}"
    r = [np.zeros(4, dtype=np.complex128)]
    for a in range(3):
        r.append(r[-1] - q_in[a])
    r = np.array(r, dtype=np.complex128)

    M = np.zeros((4, 4), dtype=np.complex128)
    for a in range(4):
        for b in range(4):
            d = r[b] - r[a]
            M[a, b] = mdot_np(d, d)
    m2 = float(mt) ** 2
    a0_sq = (alpha_frac * m2) ** 2

    t_all, w_all = _comp_gl(n_panels, n_gl)

    k_idx = next(i for i, (nm, _) in enumerate(order_legs) if nm == "K")
    g1_ser = gamma1_np(max_ord)
    log_mu2 = math.log(float(mu2))

    hkeys = list(vmap_by_h12.keys())
    W_lists = {hk: [None if i == k_idx else vmap_by_h12[hk][nm] for i, (nm, _) in enumerate(order_legs)] for hk in hkeys}
    raw_M = {hk: np.zeros((max_ord + 1, 4, 4), dtype=np.complex128) for hk in hkeys}
    min_im_check = 1e99

    U2, U3 = np.meshgrid(t_all, t_all, indexing="ij")
    W2, W3 = np.meshgrid(w_all, w_all, indexing="ij")
    u2f = U2.ravel()
    u3f = U3.ravel()
    w23 = (W2 * W3).ravel()
    N23 = u2f.size

    g_cov = GAMMA_NP * ETA_NP[:, None, None]
    mI = float(mt) * I4_NP[None, :, :]

    for u1_val, w1_val in zip(t_all, w_all):
        u1 = np.full(N23, u1_val, dtype=np.float64)
        x0 = 1.0 - u1
        x1 = u1 * (1.0 - u2f)
        x2 = u1 * u2f * (1.0 - u3f)
        x3 = u1 * u2f * u3f
        X0 = np.stack([x0, x1, x2, x3], axis=1)

        dX0_1 = np.stack([-np.ones(N23), 1.0 - u2f, u2f * (1.0 - u3f), u2f * u3f], axis=1)
        dX0_2 = np.stack([np.zeros(N23), -u1, u1 * (1.0 - u3f), u1 * u3f], axis=1)
        dX0_3 = np.stack([np.zeros(N23), np.zeros(N23), -u1 * u2f, u1 * u2f], axis=1)

        G = -(X0 @ M.T).real  # real on real simplex!
        g_avg = np.sum(X0 * G, axis=1, keepdims=True)
        R = G - g_avg  # (N23, 4)
        R2 = np.sum(R * R, axis=1, keepdims=True) + a0_sq
        D_norm = np.sqrt(R2)
        s_loc = (1j * sheet * lam) / D_norm  # (N23, 1)
        X = X0 + s_loc * X0 * R  # (N23, 4)

        J_cols = []
        for dX0 in (dX0_1, dX0_2, dX0_3):
            dG = -(dX0 @ M.T).real
            dga = np.sum(dX0 * G + X0 * dG, axis=1, keepdims=True)
            dR = dG - dga
            ds = -s_loc * (np.sum(R * dR, axis=1, keepdims=True) / R2)
            dX = dX0 + ds * (X0 * R) + s_loc * (dX0 * R + X0 * dR)
            J_cols.append(dX[:, 1:4])
        jac = np.linalg.det(np.stack(J_cols, axis=2))
        W = w1_val * w23 * jac

        Delta = m2 - 0.5 * np.einsum("na,ab,nb->n", X, M, X)
        im_chk = float(np.min(Delta.imag * sheet))
        if im_chk < min_im_check:
            min_im_check = im_chk
        assert im_chk >= -1e-11 * m2, f"Box contour crossed cut! min Im*sheet = {im_chk}"

        Q = X @ r
        S0 = np.einsum("na,aij->nij", r[0][None, :] - Q, g_cov) + mI
        S1 = np.einsum("na,aij->nij", r[1][None, :] - Q, g_cov) + mI
        S2 = np.einsum("na,aij->nij", r[2][None, :] - Q, g_cov) + mI
        S3 = np.einsum("na,aij->nij", r[3][None, :] - Q, g_cov) + mI

        L = log_mu2 - np.log(Delta)
        invD = 1.0 / Delta
        invD2 = invD * invD
        Lp = [np.ones(N23, dtype=np.complex128)]
        for k in range(1, max_ord + 1):
            Lp.append(Lp[-1] * L / k)
        W_d2 = [W * invD2 * Lp[k] for k in range(max_ord + 1)]
        W_d1 = [W * invD * Lp[k] for k in range(max_ord + 1)]

        for hk in hkeys:
            R0, R4D, Rg5 = _open_box_matrix_batch(W_lists[hk], k_idx, S0, S1, S2, S3)
            for k in range(max_ord + 1):
                M_acc = np.tensordot(W_d2[k], R0, axes=([0], [0])) - 0.5 * np.tensordot(W_d1[k], R4D, axes=([0], [0]))
                if k >= 1:
                    M_acc = M_acc + np.tensordot(W_d2[k - 1], R0, axes=([0], [0])) + np.tensordot(W_d1[k - 1], Rg5, axes=([0], [0]))
                raw_M[hk][k] += M_acc

    pref = 1j / (16.0 * math.pi ** 2)
    out = {}
    for hk in hkeys:
        raw_D = np.einsum("mij,kji->mk", GAMMA_NP, raw_M[hk])
        arr = np.zeros((4, max_ord + 1), dtype=np.complex128)
        for a in range(max_ord + 1):
            for b in range(max_ord + 1 - a):
                arr[:, a + b] += pref * g1_ser[a] * raw_D[:, b]
        out[hk] = arr
    return out, min_im_check


# =========================================================================
