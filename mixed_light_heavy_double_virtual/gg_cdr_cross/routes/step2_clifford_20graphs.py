"""Step 2: Independent integer-D (D=4..9) Clifford & 20 non-box heavy-top graph engine.

Computes from pure event momenta and top mass (zero native reductions/masters):
  - Explicit D-dim Clifford matrices (Tr(1) = 4 at every D = 4, 5, 6, 7, 8, 9)
  - Explicit axial-gauge gluon polarizations (2 physical 4D + (D-4) orthogonal extra axes)
  - Explicit SU(3) Gell-Mann colour Gram matrix (symmetric {Ta,Tb} and commutator [Ta,Tb] projectors)
  - Exact D-dim external spin overlaps for:
      * 2<B|B>_D, 2<B|J_c>_D, 2<J_c|J_c>_D
      * All 6 non-box heavy-top classes (20 diagrams):
        open_H (6), compton_R1 (4), compton_R2 (4),
        triangle_R1 (2), triangle_R2 (2), triangle_S (2)
  - Extracts Delta C_1 (commutator-heavy O(eps^1)), Delta V_1 (Born-heavy O(eps^1)),
    Delta V_2 (Born-heavy O(eps^2)) at both mu=mt and mu^2=1 GeV^2,
    split by class, colour ({Ta,Tb} vs [Ta,Tb]), and extra-axis sector.
  - Validates against D=4 MadLoop/inputs.json/cdr.json anchors and held-out D=7,8,9!
"""

import csv
import json
import math
import time
from pathlib import Path
import numpy as np

# Portable release paths: ROOT is the repository root; WORKDIR receives the route outputs and must be
# given explicitly; NATIVE_DIR holds the archived native pre-IBP exports read by step 4.
import os
ROOT = Path(__file__).resolve().parents[3]
WORKDIR = Path(os.environ["GG_CDR_CROSS_WORKDIR"]).resolve()
NATIVE_DIR = Path(__file__).resolve().parents[1] / "fixtures" / "producer"

PI = math.pi
ZETA3 = 1.2020569031595942854
LOOP = 1.0 / (16.0 * PI * PI)
TF = 0.5
C_LIGHT = (4.0 / 3.0) * TF * LOOP  # 1 / (24 pi^2)
W0_LIGHT = -(2.0 / 3.0) * TF * LOOP  # -1 / (48 pi^2) = -C_LIGHT / 2

NONBOX_CLASSES = ("open_H", "compton_R1", "compton_R2", "triangle_R1", "triangle_R2", "triangle_S")


# ---------------------------------------------------------------------------
# 1. Explicit SU(3) colour metric from Gell-Mann matrices
# ---------------------------------------------------------------------------
def build_su3_gram():
    s3 = 1.0 / math.sqrt(3.0)
    T = [
        np.array([[0, 0.5, 0], [0.5, 0, 0], [0, 0, 0]], dtype=np.complex128),
        np.array([[0, -0.5j, 0], [0.5j, 0, 0], [0, 0, 0]], dtype=np.complex128),
        np.array([[0.5, 0, 0], [0, -0.5, 0], [0, 0, 0]], dtype=np.complex128),
        np.array([[0, 0, 0.5], [0, 0, 0], [0.5, 0, 0]], dtype=np.complex128),
        np.array([[0, 0, -0.5j], [0, 0, 0], [0.5j, 0, 0]], dtype=np.complex128),
        np.array([[0, 0, 0], [0, 0, 0.5], [0, 0.5, 0]], dtype=np.complex128),
        np.array([[0, 0, 0], [0, 0, -0.5j], [0, 0.5j, 0]], dtype=np.complex128),
        np.array([[0.5 * s3, 0, 0], [0, 0.5 * s3, 0], [0, 0, -s3]], dtype=np.complex128),
    ]
    G = np.zeros((3, 3), dtype=np.complex128)
    for a in range(8):
        for b in range(8):
            ab = T[a] @ T[b]
            ba = T[b] @ T[a]
            dd = np.eye(3, dtype=np.complex128) if a == b else np.zeros((3, 3), dtype=np.complex128)
            vecs = (ab, ba, dd)
            for i in range(3):
                for j in range(3):
                    G[i, j] += np.vdot(vecs[i], vecs[j])
    exact = np.array([[16 / 3, -2 / 3, 4], [-2 / 3, 16 / 3, 4], [4, 4, 24]], dtype=np.complex128)
    err = float(np.max(np.abs(G - exact)))
    assert err < 1e-14, f"SU(3) Gram mismatch: {err}"
    return G.real


GG_GRAM = build_su3_gram()
# Sym/comm colour norms:
# (1, 1, 0) -> {Ta, Tb}: norm^2 = 16/3 + 16/3 - 4/3 = 28/3
# (1, -1, 0) -> [Ta, Tb]: norm^2 = 16/3 + 16/3 + 4/3 = 12
# Orthogonal: (1,1,0) G (1,-1,0)^T = 0
G2 = GG_GRAM[:2, :2]  # [[16/3, -2/3], [-2/3, 16/3]]


# ---------------------------------------------------------------------------
# 2. Explicit Integer-D Clifford Algebra (D = 4, 5, 6, 7, 8, 9), Tr(1) = 4
# ---------------------------------------------------------------------------
def build_clifford(D):
    """Return (gammas, K, max_alg_err, max_adj_err, max_odd_tr_err) for integer D >= 4."""
    assert D >= 4
    s0 = np.eye(2, dtype=np.complex128)
    sx = np.array([[0, 1], [1, 0]], dtype=np.complex128)
    sy = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
    sz = np.array([[1, 0], [0, -1]], dtype=np.complex128)

    # 4D chiral Weyl representation
    g4 = [
        np.block([[np.zeros((2, 2)), s0], [s0, np.zeros((2, 2))]]).astype(np.complex128),
        np.block([[np.zeros((2, 2)), sx], [-sx, np.zeros((2, 2))]]).astype(np.complex128),
        np.block([[np.zeros((2, 2)), sy], [-sy, np.zeros((2, 2))]]).astype(np.complex128),
        np.block([[np.zeros((2, 2)), sz], [-sz, np.zeros((2, 2))]]).astype(np.complex128),
    ]
    g5 = np.diag([-1.0, -1.0, 1.0, 1.0]).astype(np.complex128)
    # Check g5 = i g0 g1 g2 g3
    assert np.max(np.abs(1j * g4[0] @ g4[1] @ g4[2] @ g4[3] - g5)) < 1e-15

    n = D - 4
    if n == 0:
        taus = []
        K = 1
    elif n == 1:
        taus = [sx]
        K = 2
    elif n == 2:
        taus = [sx, sy]
        K = 2
    elif n == 3:
        taus = [np.kron(sx, sx), np.kron(sy, sx), np.kron(sz, sx)]
        K = 4
    elif n == 4:
        taus = [np.kron(sx, sx), np.kron(sy, sx), np.kron(sz, sx), np.kron(s0, sy)]
        K = 4
    elif n == 5:
        t4 = [np.kron(sx, sx), np.kron(sy, sx), np.kron(sz, sx), np.kron(s0, sy)]
        taus = [np.kron(t, sx) for t in t4] + [np.kron(np.eye(4, dtype=np.complex128), sy)]
        K = 8
    else:
        raise ValueError(f"Unsupported D={D}")

    IK = np.eye(K, dtype=np.complex128)
    gammas = [np.kron(g, IK) for g in g4] + [np.kron(1j * g5, t) for t in taus]

    # Verify Clifford algebra {g^mu, g^nu} = 2 g^{mu nu} I and Dirac adjoint g0 (g^mu)^dag g0 = g^mu
    I_spin = np.eye(4 * K, dtype=np.complex128)
    max_alg = 0.0
    max_adj = 0.0
    g0 = gammas[0]
    for mu in range(D):
        adj_err = float(np.max(np.abs(g0 @ gammas[mu].conj().T @ g0 - gammas[mu])))
        max_adj = max(max_adj, adj_err)
        for nu in range(D):
            metric = 1.0 if (mu == 0 and nu == 0) else (-1.0 if mu == nu else 0.0)
            alg_err = float(np.max(np.abs(gammas[mu] @ gammas[nu] + gammas[nu] @ gammas[mu] - 2.0 * metric * I_spin)))
            max_alg = max(max_alg, alg_err)
    assert max_alg < 1e-14 and max_adj < 1e-14
    return gammas, K, max_alg, max_adj


def dotD(a, b):
    return a[0] * b[0] - np.dot(a[1:], b[1:])


def slashD(v, gammas):
    res = v[0] * gammas[0]
    for mu in range(1, len(v)):
        if v[mu] != 0:
            res = res - v[mu] * gammas[mu]
    return res


def padD(v4, D):
    out = np.zeros(D, dtype=np.complex128)
    out[:4] = v4
    return out


def build_axial_gluon_pols(p1, p2, D):
    """Build D-2 transverse gluon polarizations for each beam (axial gauge: e1.p2 = e2.p1 = 0).

    Returns (pols1, pols2, completeness_err) where each pols is a list of (vec, is_extra, axis_idx).
    First 2 are physical 4D linear transverse vectors orthogonal to p1 and p2;
    remaining D-4 are unit spatial vectors along extra axes 4..D-1.
    """
    p1 = np.asarray(p1, dtype=np.float64)
    p2 = np.asarray(p2, dtype=np.float64)
    # Build two real orthonormal 3-vectors orthogonal to p1_vec and p2_vec
    # For general non-collinear beams, construct exact Minkowski-orthogonal 4-vectors!
    # We want e.p1 = 0, e.p2 = 0, e.e = -1.
    # Start with trial 4-vectors (0,1,0,0), (0,0,1,0), (0,0,0,1), project out p1 and p2.
    s = 2.0 * (p1[0] * p2[0] - np.dot(p1[1:], p2[1:]))
    basis = []
    for trial in ([0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1], [1, 0, 0, 0]):
        v = np.array(trial, dtype=np.float64)
        # Project out span{p1, p2} under Minkowski metric
        v = v - (2.0 * dotD(v, p2) / s) * p1 - (2.0 * dotD(v, p1) / s) * p2
        for b in basis:
            v = v + dotD(v, b) * b  # since b.b = -1
        norm2 = -dotD(v, v)
        if norm2 > 1e-8:
            basis.append(v / math.sqrt(norm2))
        if len(basis) == 2:
            break
    assert len(basis) == 2

    pols1 = []
    pols2 = []
    for i, b in enumerate(basis):
        v = padD(b, D)
        pols1.append((v, False, i))
        pols2.append((v, False, i))
    for a in range(D - 4):
        e = np.zeros(D, dtype=np.complex128)
        e[4 + a] = 1.0
        pols1.append((e, True, a))
        pols2.append((e, True, a))

    # Verify exact axial-gauge completeness sum_lam e^mu e^nu* = -g^{mu nu} + (p1^mu p2^nu + p2^mu p1^nu)/(p1.p2)
    P1 = padD(p1, D)
    P2 = padD(p2, D)
    gD = np.diag([1.0] + [-1.0] * (D - 1))
    expected = -gD + (np.outer(P1, P2) + np.outer(P2, P1)) / (0.5 * s)
    actual = sum(np.outer(v, v.conj()) for v, _, _ in pols1)
    comp_err = float(np.max(np.abs(actual - expected)))
    assert comp_err < 1e-14, f"Completeness error: {comp_err}"
    return pols1, pols2, comp_err


# ---------------------------------------------------------------------------
# 3. Exact Feynman-parameter loop form factors (independent of native masters)
# ---------------------------------------------------------------------------
_GL_CACHE = {}


def gauss_legendre(n):
    if n not in _GL_CACHE:
        x, w = np.polynomial.legendre.leggauss(n)
        _GL_CACHE[n] = (0.5 * (1.0 + x), 0.5 * w)
    return _GL_CACHE[n]


def gamma1_series(L_scale, n_orders=4):
    """exp(gamma_E eps) Gamma(1+eps) (mu^2/M^2)^eps for eps^0..eps^{n_orders-1}."""
    z2 = PI * PI / 12.0
    c = [
        1.0,
        L_scale,
        0.5 * L_scale**2 + z2,
        L_scale**3 / 6.0 + L_scale * z2 - ZETA3 / 3.0,
    ]
    return np.array(c[:n_orders], dtype=np.complex128)


def exp_neg_eps_logF(logF, n=4):
    x = -logF
    out = [np.ones_like(logF, dtype=np.complex128)]
    for k in range(1, n):
        out.append(out[-1] * x / k)
    return out


def deform_quad_vec(t, lin, quad, scale, do_deform):
    if not do_deform:
        f = 1.0 + lin * t + quad * t * t
        return t.astype(np.complex128), np.ones_like(t, dtype=np.complex128), f.astype(np.complex128), np.log(f).astype(np.complex128)
    k = 1.5 / max(abs(scale), 1e-12)
    slope = lin + 2.0 * quad * t
    im = -k * t * (1.0 - t) * slope
    x = t + 1j * im
    jac = 1.0 + 1j * (-k * ((1.0 - 2.0 * t) * slope + 2.0 * quad * t * (1.0 - t)))
    f = (1.0 + lin * t + quad * (t * t - im * im)) + 1j * (slope * im)
    # Causal -i0 sheet: Im(f) <= 0 everywhere
    logf = np.log(np.abs(f)) + 1j * np.arctan2(np.minimum(f.imag, -0.0), f.real)
    return x, jac, f, logf


def eval_open_H_weight(s_hat, mu2, M, n=256, sheet=+1):
    """Exact D-dim open-H weight W_h(eps, mu) for eps^0, eps^1, eps^2, eps^3.
    sheet=+1 is physical +i0; sheet=-1 conjugates the causal deformation (phase control).
    """
    s = s_hat / (M * M)
    L = math.log(mu2 / (M * M))
    g_sc = gamma1_series(L, 4)
    t, w = gauss_legendre(n)
    deform = s > 4.0
    x, dx, _, logf = deform_quad_vec(t, -s, s, s, deform)
    if sheet == -1:
        x, dx, logf = x.conj(), dx.conj(), logf.conj()
    fe = exp_neg_eps_logF(logf, 4)
    wf = dx * w
    b_int = np.array([np.sum(wf * fe[k]) for k in range(4)], dtype=np.complex128)
    cf = wf / (x * s)
    c_int = np.array([0j, np.sum(cf * logf), np.sum(cf * (-0.5 * logf**2)), np.sum(cf * (logf**3 / 6.0))], dtype=np.complex128)
    a_int = np.ones(4, dtype=np.complex128)

    inv3 = [(2.0 / 3.0) ** k / 3.0 for k in range(4)]
    c_a = [12.0 * (2.0 * inv3[0] if k == 0 else -inv3[k]) / s for k in range(4)]
    massless_b = [-2.0 * sum(inv3[:k]) for k in range(4)]
    c_b = [massless_b[k] - 24.0 * inv3[k] / s for k in range(4)]
    c_c = [-4.0] * 4

    raw = np.zeros(4, dtype=np.complex128)
    for k in range(4):
        raw[k] = sum(c_a[j] * a_int[k - j] + c_b[j] * b_int[k - j] + c_c[j] * c_int[k - j] for j in range(k + 1))
    res = np.array([sum(raw[j] * g_sc[k - j] for j in range(k + 1)) * (TF * LOOP) for k in range(4)], dtype=np.complex128)
    return res  # [eps^0, eps^1, eps^2, eps^3]


def eval_Hgg_triangle_FV(t_phys, h_phys, mu2, M, n=48):
    """Exact D-dim H g(on-shell) g*(spacelike) form factor F_V for eps^0, eps^1, eps^2."""
    t = t_phys / (M * M)
    h = h_phys / (M * M)
    L = math.log(mu2 / (M * M))
    g_sc = gamma1_series(L, 4)
    x3, w3 = gauss_legendre(n)
    u, wu = gauss_legendre(n)
    X3, U = np.meshgrid(x3, u, indexing="ij")
    W3, WU = np.meshgrid(w3, wu, indexing="ij")
    one_m_x3 = 1.0 - X3
    X2 = one_m_x3 * U
    delta = 1.0 - X3 * one_m_x3 * t - X2 * X3 * (h - t)
    logd = np.log(delta)
    fe = exp_neg_eps_logF(logd, 3)
    w = (W3 * WU * one_m_x3) * (1.0 - 4.0 * X2 * X3) / delta
    I_raw = np.array([np.sum(w * fe[k]) for k in range(3)], dtype=np.complex128)
    return np.array([sum(I_raw[j] * g_sc[k - j] for j in range(k + 1)) * (8.0 * TF * LOOP) for k in range(3)], dtype=np.complex128)


def eval_Hgsgs_triangle(s_phys, u_phys, h_phys, mu2, M, n=128, sheet=+1):
    """Exact D-dim H g*(s) g*(u) triangle form factors (fmet, fmom) for eps^0, eps^1, eps^2."""
    s = s_phys / (M * M)
    u = u_phys / (M * M)
    h = h_phys / (M * M)
    qr = 0.5 * (h - s - u)
    L = math.log(mu2 / (M * M))
    g_sc = gamma1_series(L, 4)
    v, wv = gauss_legendre(n)
    t, wt = gauss_legendre(n)
    z = 1.0 - v * v
    wz = wv * (2.0 * v)
    threshold = (s > 4.0) or (u > 4.0) or (h > 4.0)

    Imom = np.zeros(3, dtype=np.complex128)
    Imet = np.zeros(3, dtype=np.complex128)
    # Vectorize over t for each z (fast and clean)
    for zi, wzi in zip(z, wz):
        a = (1.0 - zi) * s + zi * u
        quad = a - h * zi * (1.0 - zi)
        r, dr, f, logf = deform_quad_vec(t, -a, quad, a, threshold)
        if sheet == -1:
            r, dr, f, logf = r.conj(), dr.conj(), f.conj(), logf.conj()
        fe = exp_neg_eps_logF(logf, 3)
        x2 = r * (1.0 - zi)
        x3 = r * zi
        one_m_4 = 1.0 - 4.0 * x2 * x3
        c_mom = one_m_4
        c_met = -qr * one_m_4 + x2 * (1.0 - 2.0 * x2) * s + x3 * (1.0 - 2.0 * x3) * u
        base = (r * dr * wt * wzi) / f
        for k in range(3):
            Imom[k] += np.sum(base * c_mom * fe[k])
            Imet[k] += np.sum(base * c_met * fe[k])
    fac_mom = (8.0 * TF * LOOP) / M
    fac_met = (8.0 * TF * LOOP) * M
    fmom = np.array([sum(Imom[j] * g_sc[k - j] for j in range(k + 1)) * fac_mom for k in range(3)], dtype=np.complex128)
    fmet = np.array([sum(Imet[j] * g_sc[k - j] for j in range(k + 1)) * fac_met for k in range(3)], dtype=np.complex128)
    return fmet, fmom


# ---------------------------------------------------------------------------
# 4. Exact Integer-D Matrix Operators on the Open Top Line
# ---------------------------------------------------------------------------
def build_open_line_ops(mom, mt, mh, D, gammas, e1, e2):
    """Build exact D-dim Dirac matrix operators M (size 4K x 4K) acting between ubar(pt) and v(ptb):
      - B_ord = [B_ab, B_ba] (Born ordered colours)
      - Jc_op (commutator current coefficient of [Ta, Tb])
      - comp_ord = [[comp_R1_ab, comp_R1_ba], [comp_R2_ab, comp_R2_ba]]
      - tri_R = [tri_R1_comm, tri_R2_comm] (coefficients of [Ta, Tb])
      - tri_S_met, tri_S_mom (coefficients of [Ta, Tb])
    """
    p1, p2, pt, ptb, k = [padD(p, D) for p in mom]
    I_spin = np.eye(gammas[0].shape[0], dtype=np.complex128)
    s = 2.0 * dotD(p1, p2).real
    u_hat = dotD(pt + ptb, pt + ptb).real
    t_hat = [mh * mh - 2.0 * dotD(k, p1).real, mh * mh - 2.0 * dotD(k, p2).real]

    def prop(q):
        return (slashD(q, gammas) + mt * I_spin) / (dotD(q, q).real - mt * mt)

    # Open-top H-emission vector current H^mu (as 4K x 4K matrix for each mu)
    p_top_H = prop(pt + k)
    p_anti_H = prop(-ptb - k)

    def H_contract(vec):
        vs = slashD(vec, gammas)
        return p_top_H @ vs + vs @ p_anti_H

    pair = dotD(e1, e2)
    e1p2 = dotD(e1, p2)
    e2p1 = dotD(e2, p1)
    v3g = (pair * (p1 - p2) + 2.0 * e1p2 * e2 - 2.0 * e2p1 * e1) / s
    s_chan = H_contract(v3g)

    trans = pair - 2.0 * e1p2 * e2p1 / s
    Jc_op = trans * H_contract(p1 - p2) / s

    # Born ordered amplitudes [TaTb, TbTa]
    se1 = slashD(e1, gammas)
    se2 = slashD(e2, gammas)
    inp = [p1, p2, -k]
    vtx = [se1, se2, I_spin]
    B_ord = [s_chan.copy(), -s_chan.copy()]
    for order, (first, second) in enumerate(((0, 1), (1, 0))):
        for a, b, c in ((2, first, second), (first, 2, second), (first, second, 2)):
            pL = prop(pt - inp[a])
            pR = prop(inp[c] - ptb)
            B_ord[order] = B_ord[order] + vtx[a] @ pL @ vtx[b] @ pR @ vtx[c]

    # Compton R1 (a=0) and R2 (a=1) ordered amplitudes [TaTb, TbTa]
    beams = [p1, p2]
    pols = [e1, e2]
    spols = [se1, se2]
    comp_ord = []
    for a in range(2):
        b = 1 - a
        pa_hat = beams[a] / mt
        ra_hat = (k - beams[a]) / mt
        ta = t_hat[a] / (mt * mt)
        pr = dotD(pa_hat, ra_hat)
        pL = prop(pt - beams[b])
        pR = prop(beams[b] - ptb)
        left_metric = spols[b] @ pL @ spols[a]
        right_metric = spols[a] @ pR @ spols[b]
        er = dotD(pols[a], ra_hat)
        spa = slashD(pa_hat, gammas)
        left_crossed = (spols[b] @ pL @ spa) * er
        right_crossed = (spa @ pR @ spols[b]) * er
        o = [None, None]
        o[b] = (left_crossed - pr * left_metric) / (mt * ta)
        o[a] = (right_crossed - pr * right_metric) / (mt * ta)
        comp_ord.append(o)

    # Triangle R1 (a=0, +1) and R2 (a=1, -1) commutator operators (multiply [Ta, Tb])
    q_s = p1 + p2
    r_s = -(pt + ptb)
    tri_R = []
    for a, col_sign in ((0, +1.0), (1, -1.0)):
        b = 1 - a
        pa, pb = beams[a], beams[b]
        ea, eb = pols[a], pols[b]
        ra = k - pa
        q1, q2, q3 = -ra, pb, r_s
        t_vec = dotD(ea, ra) * pa - dotD(pa, ra) * ea
        q12, q23, q31 = q1 - q2, q2 - q3, q3 - q1
        # v_con = (t.eb)(q12.Jtop) + (eb.Jtop)(q23.t) + (Jtop.t)(q31.eb)
        vec_eff = dotD(t_vec, eb) * q12 + dotD(q23, t_vec) * eb + dotD(q31, eb) * t_vec
        tri_R.append((col_sign / (mt * t_hat[a] * u_hat)) * slashD(vec_eff, gammas))

    # Triangle S commutator operators (multiply [Ta, Tb])
    tri_S_met = slashD(v3g, gammas) / u_hat
    tri_S_mom = (dotD(v3g, r_s) / u_hat) * slashD(q_s, gammas)

    return B_ord, Jc_op, comp_ord, tri_R, tri_S_met, tri_S_mom


def spin_trace(M_left, M_right, top_proj, anti_proj, g0, K):
    """Exact CDR spin sum sum_{st,stb} (ubar M_left v)^* (ubar M_right v) with Tr(1) = 4."""
    M_left_bar = g0 @ M_left.conj().T @ g0
    # Tr(top_proj @ M_right @ anti_proj @ M_left_bar) / K
    A = top_proj @ M_right
    B = anti_proj @ M_left_bar
    return complex(np.sum(A * B.T) / K)


def col_overlap_2(L_ord, R_ord, top_proj, anti_proj, g0, K, mode="all"):
    """Compute 2 <L | R> summed over spins and SU(3) colours for ordered [TaTb, TbTa] operators.
    mode: 'all', 'sym' ({Ta,Tb} only), 'comm' ([Ta,Tb] only).
    """
    if mode == "sym":
        Ls = 0.5 * (L_ord[0] + L_ord[1])
        Rs = 0.5 * (R_ord[0] + R_ord[1])
        # ||{Ta,Tb}||^2 = 28/3, factor 2 for interference -> 56/3
        return (56.0 / 3.0) * spin_trace(Ls, Rs, top_proj, anti_proj, g0, K)
    if mode == "comm":
        Lc = 0.5 * (L_ord[0] - L_ord[1])
        Rc = 0.5 * (R_ord[0] - R_ord[1])
        # ||[Ta,Tb]||^2 = 12, factor 2 for interference -> 24
        return 24.0 * spin_trace(Lc, Rc, top_proj, anti_proj, g0, K)
    # Full 2x2 colour Gram contraction
    total = 0j
    for i in range(2):
        for j in range(2):
            total += 2.0 * G2[i, j] * spin_trace(L_ord[i], R_ord[j], top_proj, anti_proj, g0, K)
    return total


def eval_kinematic_overlaps_at_D(mom, mt, mh, D):
    """Compute ALL kinematic spin/colour overlaps at integer dimension D, split by axis sector."""
    gammas, K, alg_err, adj_err = build_clifford(D)
    g0 = gammas[0]
    I_spin = np.eye(4 * K, dtype=np.complex128)
    pt = padD(mom[2], D)
    ptb = padD(mom[3], D)
    top_proj = slashD(pt, gammas) + mt * I_spin
    anti_proj = slashD(ptb, gammas) - mt * I_spin
    pols1, pols2, comp_err = build_axial_gluon_pols(mom[0], mom[1], D)

    sectors = ("4D", "1extra", "2equal", "2unequal")
    keys = (
        "2<B|B>", "2<B|Jc>", "2<Jc|Jc>",
        "2<B|comp_R1>_sym", "2<B|comp_R1>_comm", "2<B|comp_R2>_sym", "2<B|comp_R2>_comm",
        "2<Jc|comp_R1>_sym", "2<Jc|comp_R1>_comm", "2<Jc|comp_R2>_sym", "2<Jc|comp_R2>_comm",
        "2<B|tri_R1>", "2<B|tri_R2>", "2<Jc|tri_R1>", "2<Jc|tri_R2>",
        "2<B|tri_S_met>", "2<B|tri_S_mom>", "2<Jc|tri_S_met>", "2<Jc|tri_S_mom>",
    )
    by_sector = {sec: {k: 0j for k in keys} for sec in sectors}

    # Exploit axis symmetry for D > 4? NO! Sum EVERY single pair (lam1, lam2) explicitly to test Clifford algebra!
    for e1, ex1, ax1 in pols1:
        for e2, ex2, ax2 in pols2:
            if not ex1 and not ex2:
                sec = "4D"
            elif ex1 != ex2:
                sec = "1extra"
            elif ax1 == ax2:
                sec = "2equal"
            else:
                sec = "2unequal"

            B_ord, Jc_op, comp_ord, tri_R, tri_S_met, tri_S_mom = build_open_line_ops(
                mom, mt, mh, D, gammas, e1, e2
            )
            Jc_ord = [Jc_op, -Jc_op]
            out = by_sector[sec]
            out["2<B|B>"] += col_overlap_2(B_ord, B_ord, top_proj, anti_proj, g0, K, "all")
            out["2<B|Jc>"] += col_overlap_2(B_ord, Jc_ord, top_proj, anti_proj, g0, K, "all")
            out["2<Jc|Jc>"] += col_overlap_2(Jc_ord, Jc_ord, top_proj, anti_proj, g0, K, "all")

            for a, tag in ((0, "R1"), (1, "R2")):
                out[f"2<B|comp_{tag}>_sym"] += col_overlap_2(B_ord, comp_ord[a], top_proj, anti_proj, g0, K, "sym")
                out[f"2<B|comp_{tag}>_comm"] += col_overlap_2(B_ord, comp_ord[a], top_proj, anti_proj, g0, K, "comm")
                out[f"2<Jc|comp_{tag}>_sym"] += col_overlap_2(Jc_ord, comp_ord[a], top_proj, anti_proj, g0, K, "sym")
                out[f"2<Jc|comp_{tag}>_comm"] += col_overlap_2(Jc_ord, comp_ord[a], top_proj, anti_proj, g0, K, "comm")

                t_ord = [tri_R[a], -tri_R[a]]
                out[f"2<B|tri_{tag}>"] += col_overlap_2(B_ord, t_ord, top_proj, anti_proj, g0, K, "all")
                out[f"2<Jc|tri_{tag}>"] += col_overlap_2(Jc_ord, t_ord, top_proj, anti_proj, g0, K, "all")

            for name, op in (("tri_S_met", tri_S_met), ("tri_S_mom", tri_S_mom)):
                op_ord = [op, -op]
                out[f"2<B|{name}>"] += col_overlap_2(B_ord, op_ord, top_proj, anti_proj, g0, K, "all")
                out[f"2<Jc|{name}>"] += col_overlap_2(Jc_ord, op_ord, top_proj, anti_proj, g0, K, "all")

    totals = {k: sum(by_sector[sec][k] for sec in sectors) for k in keys}
    return totals, by_sector, {"alg_err": alg_err, "adj_err": adj_err, "comp_err": comp_err}


def fit_eps_poly(vals_by_D):
    """Fit F(D) = c0 + c1*eps + c2*eps^2 from D=4,5,6 (n=0,1,2, eps=-n/2) and test D=7,8,9."""
    f4, f5, f6 = vals_by_D[4], vals_by_D[5], vals_by_D[6]
    a0 = f4
    a1 = (-3.0 * f4 + 4.0 * f5 - f6) / 2.0
    a2 = (f4 - 2.0 * f5 + f6) / 2.0
    c0, c1, c2 = a0, -2.0 * a1, 4.0 * a2
    holdout_err = {}
    for D in (7, 8, 9):
        if D in vals_by_D:
            eps = -0.5 * (D - 4)
            pred = c0 + c1 * eps + c2 * eps * eps
            holdout_err[D] = abs(pred - vals_by_D[D])
    return (c0, c1, c2), holdout_err


def run_event(name, mom, mt, mh, event_mu2, native_inputs, cdr_ref):
    t0 = time.perf_counter()
    p1, p2, pt, ptb, k = [np.array(v, dtype=np.float64) for v in mom]
    s_hat = 2.0 * dotD(p1, p2)
    u_hat = dotD(pt + ptb, pt + ptb)
    t_hat = [mh * mh - 2.0 * dotD(k, p1), mh * mh - 2.0 * dotD(k, p2)]

    # Evaluate explicit Clifford traces at D = 4, 5, 6 (fit) and D = 7, 8, 9 (held-out!)
    # Note: D=9 takes ~32x32 matrices with 7x7=49 polarization pairs -> super fast in NumPy!
    by_D = {}
    by_D_sec = {}
    alg_checks = {}
    for D in (4, 5, 6, 7, 8, 9):
        by_D[D], by_D_sec[D], alg_checks[D] = eval_kinematic_overlaps_at_D(mom, mt, mh, D)

    keys = list(by_D[4].keys())
    poly = {}
    max_holdout_rel = 0.0
    holdout_report = {}
    for key in keys:
        coeffs, herr = fit_eps_poly({D: by_D[D][key] for D in by_D})
        poly[key] = coeffs
        scale = max(abs(by_D[D][key]) for D in by_D)
        worst = max(herr.values()) if herr else 0.0
        rel = worst / scale if scale > 1e-30 else worst
        max_holdout_rel = max(max_holdout_rel, rel)
        holdout_report[key] = {"max_abs": worst, "rel": rel, "scale": scale}

    # Check Ward identity at D=6 (p1, e2) and (e1, p2)
    g6, K6, _, _ = build_clifford(6)
    I6 = np.eye(4 * K6, dtype=np.complex128)
    tp6 = slashD(padD(pt, 6), g6) + mt * I6
    ap6 = slashD(padD(ptb, 6), g6) - mt * I6
    p1_6, p2_6 = padD(p1, 6), padD(p2, 6)
    e5 = np.zeros(6, dtype=np.complex128); e5[4] = 1.0
    e6 = np.zeros(6, dtype=np.complex128); e6[5] = 1.0
    ward_max = 0.0
    for ea, eb in ((p1_6, e5), (e5, p2_6), (p1_6, e6), (e6, p2_6)):
        Bw, Jcw, _, _, _, _ = build_open_line_ops(mom, mt, mh, 6, g6, ea, eb)
        # Check ubar Bw v = 0 via spin trace of Bw^dag Bw
        ward_max = max(ward_max, abs(spin_trace(Bw[0], Bw[0], tp6, ap6, g6[0], K6)),
                       abs(spin_trace(Bw[1], Bw[1], tp6, ap6, g6[0], K6)),
                       abs(spin_trace(Jcw, Jcw, tp6, ap6, g6[0], K6)))

    # Evaluate loop form factors at BOTH mu = mt and mu^2 = 1 GeV^2
    scales = {"mu_mt": mt * mt, "mu2_1": 1.0}
    results_by_scale = {}
    for sc_name, mu2 in scales.items():
        w_open = eval_open_H_weight(s_hat, mu2, mt, n=256)
        assert abs(w_open[0]) < 1e-14, f"open_H pole residual: {w_open[0]}"
        w_open_finite = w_open[1:4]  # [eps^0, eps^1, eps^2]
        fv = [eval_Hgg_triangle_FV(t_hat[a], mh * mh, mu2, mt, n=48) for a in range(2)]
        fmet_S, fmom_S = eval_Hgsgs_triangle(s_hat, u_hat, mh * mh, mu2, mt, n=192)

        # Combine kinematic polynomial (c0 + c1 eps + c2 eps^2) with loop series (L0 + L1 eps + L2 eps^2)
        def mul_series(kin, loop):
            # Returns dict of {hv: [eps0, eps1, eps2], extra: [eps0, eps1, eps2]}
            c0, c1, c2 = kin
            L0, L1, L2 = loop[0], loop[1], loop[2]
            hv = [c0 * L0, c0 * L1, c0 * L2]
            extra = [0j, c1 * L0, c1 * L1 + c2 * L0]
            return hv, extra

        cls_out = {}
        # 1. open_H
        hv_V, ex_V = mul_series(poly["2<B|Jc>"], w_open_finite)
        hv_C, ex_C = mul_series(poly["2<Jc|Jc>"], w_open_finite)
        cls_out["open_H"] = {"V_hv": hv_V, "V_extra": ex_V, "C_hv": hv_C, "C_extra": ex_C}

        # 2 & 3. compton_R1, compton_R2 (split sym and comm!)
        for a, cname, tag in ((0, "compton_R1", "R1"), (1, "compton_R2", "R2")):
            hv_Vs, ex_Vs = mul_series(poly[f"2<B|comp_{tag}>_sym"], fv[a])
            hv_Vc, ex_Vc = mul_series(poly[f"2<B|comp_{tag}>_comm"], fv[a])
            hv_Cs, ex_Cs = mul_series(poly[f"2<Jc|comp_{tag}>_sym"], fv[a])
            hv_Cc, ex_Cc = mul_series(poly[f"2<Jc|comp_{tag}>_comm"], fv[a])
            cls_out[cname] = {
                "V_hv": [hv_Vs[k] + hv_Vc[k] for k in range(3)],
                "V_extra": [ex_Vs[k] + ex_Vc[k] for k in range(3)],
                "V_extra_sym": ex_Vs,
                "V_extra_comm": ex_Vc,
                "C_hv": [hv_Cs[k] + hv_Cc[k] for k in range(3)],
                "C_extra": [ex_Cs[k] + ex_Cc[k] for k in range(3)],
                "C_extra_sym": ex_Cs,
                "C_extra_comm": ex_Cc,
            }

        # 4 & 5. triangle_R1, triangle_R2
        for a, cname, tag in ((0, "triangle_R1", "R1"), (1, "triangle_R2", "R2")):
            hv_V, ex_V = mul_series(poly[f"2<B|tri_{tag}>"], fv[a])
            hv_C, ex_C = mul_series(poly[f"2<Jc|tri_{tag}>"], fv[a])
            cls_out[cname] = {"V_hv": hv_V, "V_extra": ex_V, "C_hv": hv_C, "C_extra": ex_C}

        # 6. triangle_S
        hv_Vm, ex_Vm = mul_series(poly["2<B|tri_S_met>"], fmet_S)
        hv_Vp, ex_Vp = mul_series(poly["2<B|tri_S_mom>"], fmom_S)
        hv_Cm, ex_Cm = mul_series(poly["2<Jc|tri_S_met>"], fmet_S)
        hv_Cp, ex_Cp = mul_series(poly["2<Jc|tri_S_mom>"], fmom_S)
        cls_out["triangle_S"] = {
            "V_hv": [hv_Vm[k] + hv_Vp[k] for k in range(3)],
            "V_extra": [ex_Vm[k] + ex_Vp[k] for k in range(3)],
            "C_hv": [hv_Cm[k] + hv_Cp[k] for k in range(3)],
            "C_extra": [ex_Cm[k] + ex_Cp[k] for k in range(3)],
        }

        results_by_scale[sc_name] = cls_out

    # Anchor checks at mu = mt against native inputs.json (HV eps^0..2) and cdr.json (open_H, sym_closed_H Delta V1)
    projs = native_inputs["projections"]
    hv_anchor_rel = {}
    for cname in NONBOX_CLASSES:
        ref = [complex(*v) for v in projs[f"{cname}:central"]["2<B|.>_hv"][2:5]]
        pred = results_by_scale["mu_mt"][cname]["V_hv"]
        rel = max(abs(a - b) for a, b in zip(pred, ref)) / max(abs(b) for b in ref)
        hv_anchor_rel[cname] = rel

    # Check cdr.json open_H and symmetric_closed_H Delta V1!
    ref_open = complex(*cdr_ref["heavy_extra_born_times_one_loop"]["open_H"])
    ref_sym = complex(*cdr_ref["heavy_extra_born_times_one_loop"]["symmetric_closed_H"])
    pred_open_dv1 = results_by_scale["mu_mt"]["open_H"]["V_extra"][1]
    pred_sym_dv1 = (
        results_by_scale["mu_mt"]["compton_R1"]["V_extra_sym"][1]
        + results_by_scale["mu_mt"]["compton_R2"]["V_extra_sym"][1]
    )
    dv1_open_rel = abs(pred_open_dv1 - ref_open) / abs(ref_open)
    dv1_sym_rel = abs(pred_sym_dv1 - ref_sym) / abs(ref_sym)

    # Check scale law on all 6 classes:
    # Delta C_1(mu2=1) == Delta C_1(mu=mt)
    # Delta V_1(mu2=1) == Delta V_1(mu=mt)
    # Delta V_2(mu2=1) - Delta V_2(mu=mt) == ln(1/mt^2) * Delta V_1(mu=mt)
    ell = math.log(1.0 / (mt * mt))
    scale_law = {}
    for cname in NONBOX_CLASSES:
        mt_c = results_by_scale["mu_mt"][cname]
        u1_c = results_by_scale["mu2_1"][cname]
        scale_law[cname] = {
            "dC1_diff": abs(u1_c["C_extra"][1] - mt_c["C_extra"][1]),
            "dV1_diff": abs(u1_c["V_extra"][1] - mt_c["V_extra"][1]),
            "dV2_law_diff": abs((u1_c["V_extra"][2] - mt_c["V_extra"][2]) - ell * mt_c["V_extra"][1]),
        }

    # Check exact zeros proven in theory:
    zero_checks = {
        "2<B|Jc>_eps2": abs(poly["2<B|Jc>"][2]),
        "2<Jc|Jc>_eps2": abs(poly["2<Jc|Jc>"][2]),
        "2<Jc|comp_R1>_sym_maxD": max(abs(by_D[D]["2<Jc|comp_R1>_sym"]) for D in by_D),
        "2<Jc|comp_R2>_sym_maxD": max(abs(by_D[D]["2<Jc|comp_R2>_sym"]) for D in by_D),
        "2<B|tri_R1>_eps2": abs(poly["2<B|tri_R1>"][2]),
        "2<B|tri_R2>_eps2": abs(poly["2<B|tri_R2>"][2]),
        "2<B|tri_S_met>_eps2": abs(poly["2<B|tri_S_met>"][2]),
        "2<B|tri_S_mom>_eps2": abs(poly["2<B|tri_S_mom>"][2]),
        "2<Jc|comp_R1>_comm_eps2": abs(poly["2<Jc|comp_R1>_comm"][2]),
        "2<Jc|comp_R2>_comm_eps2": abs(poly["2<Jc|comp_R2>_comm"][2]),
        "2<Jc|tri_R1>_eps2": abs(poly["2<Jc|tri_R1>"][2]),
        "2<Jc|tri_R2>_eps2": abs(poly["2<Jc|tri_R2>"][2]),
        "2<Jc|tri_S_met>_eps2": abs(poly["2<Jc|tri_S_met>"][2]),
        "2<Jc|tri_S_mom>_eps2": abs(poly["2<Jc|tri_S_mom>"][2]),
    }

    elapsed = time.perf_counter() - t0
    print(f"\n=== {name} (wall {elapsed:.3f}s) ===")
    print(f"  Born 2<B|B>_4D = {poly['2<B|B>'][0].real:.15e} (ref {2*native_inputs['born_spin_colour_sum']:.15e}, rel {abs(poly['2<B|B>'][0].real/(2*native_inputs['born_spin_colour_sum'])-1):.2e})")
    print(f"  Max D=7,8,9 holdout rel error = {max_holdout_rel:.2e}; D=6 Ward max = {ward_max:.2e}")
    print(f"  HV D=4 eps^0..2 anchors vs inputs.json: " + ", ".join(f"{k}:{v:.2e}" for k, v in hv_anchor_rel.items()))
    print(f"  CDR Delta V1 anchors vs cdr.json: open_H rel={dv1_open_rel:.2e}, sym_closed_H rel={dv1_sym_rel:.2e}")
    print(f"  Proven zeros max abs = {max(zero_checks.values()):.2e}")
    print(f"  Two-scale law max diff: dC1={max(v['dC1_diff'] for v in scale_law.values()):.2e}, dV1={max(v['dV1_diff'] for v in scale_law.values()):.2e}, dV2={max(v['dV2_law_diff'] for v in scale_law.values()):.2e}")
    print("  Non-box class contributions (mu = mt):")
    sum_dC1 = 0j
    sum_dV1 = 0j
    sum_dV2_mt = 0j
    sum_dV2_u1 = 0j
    for cname in NONBOX_CLASSES:
        mt_c = results_by_scale["mu_mt"][cname]
        u1_c = results_by_scale["mu2_1"][cname]
        sum_dC1 += mt_c["C_extra"][1]
        sum_dV1 += mt_c["V_extra"][1]
        sum_dV2_mt += mt_c["V_extra"][2]
        sum_dV2_u1 += u1_c["V_extra"][2]
        print(f"    {cname:12s} | dC1 = {mt_c['C_extra'][1]:+.12e} | dV1 = {mt_c['V_extra'][1]:+.12e} | dV2(mt) = {mt_c['V_extra'][2]:+.12e}")
    print(f"    {'NONBOX SUM':12s} | dC1 = {sum_dC1:+.12e} | dV1 = {sum_dV1:+.12e} | dV2(mt) = {sum_dV2_mt:+.12e} | dV2(mu2=1) = {sum_dV2_u1:+.12e}")
    print(f"  Check Compton eps^2 spin coeff (2<B|comp> at eps^2): R1_sym={poly['2<B|comp_R1>_sym'][2]:+.6e}, R1_comm={poly['2<B|comp_R1>_comm'][2]:+.6e}, R2_sym={poly['2<B|comp_R2>_sym'][2]:+.6e}, R2_comm={poly['2<B|comp_R2>_comm'][2]:+.6e}")

    def enc(z):
        return [float(z.real), float(z.imag)]

    def enc_list(zs):
        return [enc(z) for z in zs]

    return {
        "event": name,
        "wall_seconds": elapsed,
        "max_holdout_D789_rel": max_holdout_rel,
        "ward_D6_max": ward_max,
        "hv_anchor_rel": hv_anchor_rel,
        "dv1_open_H_rel": dv1_open_rel,
        "dv1_sym_closed_H_rel": dv1_sym_rel,
        "zero_checks": zero_checks,
        "scale_law": scale_law,
        "kinematic_poly": {k: enc_list(v) for k, v in poly.items()},
        "classes": {
            sc: {
                cname: {k: enc_list(v) for k, v in d.items()}
                for cname, d in sc_d.items()
            }
            for sc, sc_d in results_by_scale.items()
        },
        "nonbox_sum": {
            "dC1": enc(sum_dC1),
            "dV1": enc(sum_dV1),
            "dV2_mu_mt": enc(sum_dV2_mt),
            "dV2_mu2_1": enc(sum_dV2_u1),
        },
    }


def main():
    inputs = json.loads((ROOT / "benchmarks/renormalization/gg-heavy-mass-insertion/inputs.json").read_bytes())
    cdr_doc = json.loads((ROOT / "mixed_light_heavy_double_virtual/fixtures/cdr.json").read_bytes())
    l500 = json.loads((ROOT / "one_loop_squared/fixtures/squared_amplitudes_500gev_positive.json").read_bytes())
    l1tev = json.loads((ROOT / "one_loop_squared/fixtures/squared_amplitudes_1tev.json").read_bytes())

    out = {}
    for name, nat_key, cdr_key, ldoc in (
        ("archived_500gev", "archived_500gev", "archived", l500),
        ("authors_1tev", "authors_1tev", "authors", l1tev),
    ):
        km = ldoc["kinematics"]
        out[name] = run_event(
            name,
            km["momenta"],
            km["top_mass"],
            km["higgs_mass"],
            km["mu_squared"],
            inputs["native"][nat_key],
            cdr_doc["gg"][cdr_key],
        )

    out_path = WORKDIR / "step2_nonbox_20graphs.json"
    out_path.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(f"\nWrote {out_path}")


if __name__ == "__main__":
    main()
