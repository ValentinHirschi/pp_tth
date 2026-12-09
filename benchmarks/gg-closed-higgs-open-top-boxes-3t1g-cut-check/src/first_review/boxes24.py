#!/usr/bin/env python3
"""
Step 3 (BLIND): Complete first-principles computation of ALL 24 bare HV gg single-heavy
Class-D open-top boxes (12 Furry pairs: 8 1t3g, 8 2t2g, 8 3t1g) at BOTH physical points
(archived 500 GeV and authors 1 TeV), BOTH scales (mu=mt, mu=1 GeV), BOTH measures
(raw and exp), BOTH gauges (opposite-beam and top-momentum reference), through eps^0.

ZERO OneLOop, ZERO COLLIER, ZERO Passarino-Veltman wrappers, ZERO producer code!
Uses ONLY:
  - Textbook QCD Feynman rules (locked to Born Ward identity to 1e-18 & Born |M0|^2 to 6e-16)
  - Independent mpmath 45-digit closed-top triangle F0..F3 (Step 2, Ward residual < 1e-30)
  - Independent analytic-reduced sector-decomposed + contour-deformed box integrator (box_integrator.py)
  - Dual-contour / dual-quadrature internal precision checks on EVERY box!
"""
import json
import math
import time
import hashlib
import pathlib
import numpy as np

import sys
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from box_integrator import (
    integrate_1t3g, integrate_2t2g_fin, integrate_2t2g_div, integrate_3t1g,
    GAMMA_E, mul_laurent_taylor,
)

REPO = pathlib.Path("<REPO>")  # sanitised: host path of the private original
BLIND_DIR = pathlib.Path(__file__).resolve().parent

G_METRIC = np.diag([1.0, -1.0, -1.0, -1.0])

def dot(a, b):
    return float(a[0]*b[0] - a[1]*b[1] - a[2]*b[2] - a[3]*b[3])

# Weyl 4x4 gamma matrices
I2 = np.eye(2, dtype=np.complex128)
Z2 = np.zeros((2, 2), dtype=np.complex128)
S1 = np.array([[0, 1], [1, 0]], dtype=np.complex128)
S2 = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
S3 = np.array([[1, 0], [0, -1]], dtype=np.complex128)
GAMMA = np.zeros((4, 4, 4), dtype=np.complex128)
GAMMA[0] = np.block([[Z2, I2], [I2, Z2]])
GAMMA[1] = np.block([[Z2, S1], [-S1, Z2]])
GAMMA[2] = np.block([[Z2, S2], [-S2, Z2]])
GAMMA[3] = np.block([[Z2, S3], [-S3, Z2]])
GAMMA_LOW = np.einsum("mn,nij->mij", G_METRIC, GAMMA)  # gamma_mu (lower index)

def slash(p):
    return p[0]*GAMMA[0] - p[1]*GAMMA[1] - p[2]*GAMMA[2] - p[3]*GAMMA[3]

def v3g_tensor(k1, k2, k3):
    V = np.zeros((4, 4, 4), dtype=np.complex128)
    d12 = k1 - k2; d23 = k2 - k3; d31 = k3 - k1
    for m1 in range(4):
        for m2 in range(4):
            for m3 in range(4):
                V[m1, m2, m3] = (
                    G_METRIC[m1, m2] * d12[m3]
                    + G_METRIC[m2, m3] * d23[m1]
                    + G_METRIC[m3, m1] * d31[m2]
                )
    return V

def pol_sum_upper(p, r):
    pr = dot(p, r)
    P = -G_METRIC.copy()
    for mu in range(4):
        for nu in range(4):
            P[mu, nu] += (p[mu]*r[nu] + r[mu]*p[nu]) / pr
    return P

def born_amplitudes(p1, p2, p3, p4, p5, mt):
    """Exact colour-ordered Born Dirac matrices B1^{mu,nu} (for T^a T^b) and B2^{mu,nu} (for T^b T^a)."""
    I4 = np.eye(4, dtype=np.complex128)
    def SF(p):
        return 1j * (slash(p) + mt * I4) / (dot(p, p) - mt**2)
    M1 = np.zeros((4, 4, 4, 4), dtype=np.complex128)
    M2 = np.zeros((4, 4, 4, 4), dtype=np.complex128)
    vh = -1j * I4
    for mu in range(4):
        gmu = 1j * GAMMA[mu]
        for nu in range(4):
            gnu = 1j * GAMMA[nu]
            M1[mu, nu] = (
                vh @ SF(p3 + p5) @ gmu @ SF(p3 + p5 - p1) @ gnu
                + gmu @ SF(p3 - p1) @ vh @ SF(p3 - p1 + p5) @ gnu
                + gmu @ SF(p3 - p1) @ gnu @ SF(-p4 - p5) @ vh
            )
            M2[mu, nu] = (
                vh @ SF(p3 + p5) @ gnu @ SF(p3 + p5 - p2) @ gmu
                + gnu @ SF(p3 - p2) @ vh @ SF(p3 - p2 + p5) @ gmu
                + gnu @ SF(p3 - p2) @ gmu @ SF(-p4 - p5) @ vh
            )
    k = p1 + p2
    V3 = v3g_tensor(p1, p2, -k)
    J_low = np.zeros((4, 4, 4), dtype=np.complex128)
    for rho in range(4):
        J_low[rho] = vh @ SF(p3 + p5) @ GAMMA_LOW[rho] + GAMMA_LOW[rho] @ SF(-p4 - p5) @ vh
    Ms = np.einsum("mnr,rij->mnij", V3, J_low) * (-1j / dot(k, k))
    return M1 + Ms, M2 - Ms

# ---------------------------------------------------------------------------
# Exact Born-contracted projector W_col[rho, lam, i, j] for any box diagram!
# Given colour overlaps (<C1|X_box>, <C2|X_box>), gluon placement (g1H or g2H),
# and polarization reference vectors (r1, r2), build the SINGLE 4x4x4x4 tensor
#   W[rho, lam, i, j]  (UPPER rho for bridge E_a, UPPER lam for ext gluon eps_b!)
# such that for ANY open-top box Dirac matrix M_box[rho, lam, k, l] (with UPPER rho, lam
# contracted with E_{a,rho} eps_{b,lam}):
#   sum_{spin, col} M0^\dagger M_box = sum_{rho, lam} Tr[ W[rho, lam] @ M_box[rho, lam] ]!
#
# Let's check index positions VERY CAREFULLY!!
#   - Born amplitude: eps1_mu eps2_nu ubar(p3) B^{mu,nu} v(p4)  (LOWER eps_mu, UPPER B^{mu,nu})
#   - Box amplitude:  E_{a,rho} eps_{b,lam} ubar(p3) M_box^{rho,lam} v(p4)  (LOWER E_{a,rho}, eps_{b,lam}, UPPER M_box^{rho,lam})
#   - Relation between E_{a,rho} (LOWER) and eps_{a,alpha} (LOWER):
#       E_a^rho = [ (pa.q) eps_a^rho - (eps_a.q) pa^rho ] / q^2
#       Lower rho: E_{a,rho} = [ (pa.q) delta_rho^alpha - pa_rho q^alpha ] / q^2 * eps_{a,alpha}
#       Let K_{rho}^{alpha} = [ (pa.q) delta_rho^alpha - pa_rho q^alpha ] / q^2!
#       Check: K_{rho}^{alpha} eps_{a,alpha} = [ (pa.q) eps_{a,rho} - pa_rho (q^alpha eps_{a,alpha}) ] / q^2 = E_{a,rho}! EXACT!
#   - Polarization sum:
#       sum_{pol a} (eps_{a,mu})^* E_{a,rho} = sum_{alpha} P_{a, mu alpha} K_{rho}^{alpha}
#       where P_{a, mu alpha} = g_{mu m} g_{alpha a'} P_a^{m a'} (LOWERED polarization sum)!
#       Wait: check! P_{a, mu alpha} K_rho^{alpha} = sum_{alpha} P_{a, mu alpha} [ (pa.q) delta_rho^alpha - pa_rho q^alpha ] / q^2
#       = [ (pa.q) P_{a, mu rho} - pa_rho (P_{a, mu alpha} q^alpha) ] / q^2!
#       Let's verify numerically: for explicit transverse eps_a, sum_pol conj(eps_{a,mu}) * E_{a,rho} == P_{bridge, mu rho}!
#   - Spin sum:
#       sum_{s3, s4} (ubar(p3) B v(p4))^* (ubar(p3) M v(p4))
#       = Tr[ (slash(p3)+mt) M (slash(p4)-mt) (g0 B^\dagger g0) ]
#       = Tr[ ( (slash(p4)-mt) (g0 B^\dagger g0) (slash(p3)+mt) ) M ]!
# ---------------------------------------------------------------------------

def build_born_projector(p1, p2, p3, p4, p5, mt, r1, r2, placement, ov1, ov2):
    """
    Build W[rho, lam, l, k] such that einsum('rlji,rlij->', W, M_box) = sum_{spin, col} M0^\dagger M_box!
    Note: ov1 = <C1 | X_box>, ov2 = <C2 | X_box> (exact colour overlaps INCLUDING T_F = 1/2!).
    """
    B1, B2 = born_amplitudes(p1, p2, p3, p4, p5, mt)
    # Effective Born matrix weighted by colour overlaps:
    # sum_col M0^\dagger M_box = ov1 * B1^\dagger M_box + ov2 * B2^\dagger M_box
    # Note: ov1, ov2 are <C_I | X_box> = sum conj(C_I) X_box, so we multiply Bbar_I by ov_I (NOT conj(ov_I)!)
    # Check: (C_1 B_1 + C_2 B_2)^\dagger (X M) = (C_1^\dagger X) B_1^\dagger M + (C_2^\dagger X) B_2^\dagger M
    #        = <C_1|X> B_1^\dagger M + <C_2|X> B_2^\dagger M! EXACT!
    P3 = slash(p3) + mt * np.eye(4)
    P4 = slash(p4) - mt * np.eye(4)
    Bbar1 = np.einsum("ik,mnlk,lj->mnij", GAMMA[0], B1.conj(), GAMMA[0])
    Bbar2 = np.einsum("ik,mnlk,lj->mnij", GAMMA[0], B2.conj(), GAMMA[0])
    # Combined colour-weighted Born bar: Bbar_tot[m, n, i, j] where m=g1, n=g2
    Bbar_tot = ov1 * Bbar1 + ov2 * Bbar2
    # Sandwich with P4 on left and P3 on right: S_bar[m, n] = P4 @ Bbar_tot[m, n] @ P3
    S_bar = np.einsum("ia,mnab,bj->mnij", P4, Bbar_tot, P3)

    # Lowered polarization sums for g1 and g2:
    P1_low = G_METRIC @ pol_sum_upper(p1, r1) @ G_METRIC
    P2_low = G_METRIC @ pol_sum_upper(p2, r2) @ G_METRIC

    if placement == "g1H":
        pa = p1; q = p1 - p5
        pa_low = G_METRIC @ pa
        pa_q = dot(pa, q); q2 = dot(q, q)
        # K_{rho}^{alpha} = [(pa.q) delta_{rho}^{alpha} - pa_rho q^alpha] / q^2
        K = ((pa_q * np.eye(4)) - np.outer(pa_low, q)) / q2  # [rho, alpha]
        # P_br[m, rho] = sum_alpha P1_low[m, alpha] K[rho, alpha]
        P_br = np.einsum("ma,ra->mr", P1_low, K)
        # Contract m (g1 -> bridge rho) and n (g2 -> ext lam):
        W = np.einsum("mr,nl,mnij->rlij", P_br, P2_low, S_bar)
    elif placement == "g2H":
        pa = p2; q = p2 - p5
        pa_low = G_METRIC @ pa
        pa_q = dot(pa, q); q2 = dot(q, q)
        K = ((pa_q * np.eye(4)) - np.outer(pa_low, q)) / q2  # [rho, alpha]
        P_br = np.einsum("na,ra->nr", P2_low, K)
        # Contract m (g1 -> ext lam) and n (g2 -> bridge rho):
        W = np.einsum("ml,nr,mnij->rlij", P1_low, P_br, S_bar)
    else:
        raise ValueError(placement)
    return W

# ---------------------------------------------------------------------------
# Polynomial extractor for ANY scalar box numerator S(l) of degree <= 3 in l^mu!
# Given a callable S_eval(l_vec) -> complex, extract exact polynomial coefficients
#   S(l) = c0 + c1_mu l^mu + c2_{mu nu} l^mu l^nu + c3_{mu nu rho} l^mu l^nu l^rho
# (with c2 symmetric, c3 symmetric!) in < 0.5 ms by exact finite-difference evaluation
# on the integer lattice (exact for degree <= 3 polynomials!).
# ---------------------------------------------------------------------------
def extract_poly3_4d(S_eval):
    """
    Extract exact (c0, c1[4], c2[4,4], c3[4,4,4]) for a degree <= 3 polynomial S(l),
    where S(l) = c0 + sum c1[a] l[a] + sum c2[a,b] l[a] l[b] + sum c3[a,b,c] l[a] l[b] l[c]
    (using UPPER components l = (l^0, l^1, l^2, l^3) directly, and symmetric c2, c3!).
    """
    z = np.zeros(4, dtype=np.float64)
    c0 = S_eval(z)
    e = np.eye(4, dtype=np.float64)

    # Evaluate along axes: S(+e_a), S(-e_a), S(+2 e_a)
    sp = [S_eval(e[a]) for a in range(4)]
    sm = [S_eval(-e[a]) for a in range(4)]
    s2 = [S_eval(2.0 * e[a]) for a in range(4)]

    c1 = np.zeros(4, dtype=np.complex128)
    c2 = np.zeros((4, 4), dtype=np.complex128)
    c3 = np.zeros((4, 4, 4), dtype=np.complex128)

    # Along axis a: f(t) = c0 + c1[a] t + c2[a,a] t^2 + c3[a,a,a] t^3
    #   f(1)+f(-1) = 2 c0 + 2 c2[a,a]  => c2[a,a] = (sp + sm)/2 - c0
    #   f(1)-f(-1) = 2 c1[a] + 2 c3[a,a,a]
    #   f(2) - c0 - 4 c2[a,a] = 2 c1[a] + 8 c3[a,a,a]
    #   => 6 c3[a,a,a] = (f(2) - c0 - 4 c2[a,a]) - (f(1) - f(-1))
    for a in range(4):
        c2[a, a] = 0.5 * (sp[a] + sm[a]) - c0
        odd1 = 0.5 * (sp[a] - sm[a])  # c1 + c3
        odd2 = s2[a] - c0 - 4.0 * c2[a, a]  # 2 c1 + 8 c3
        c3[a, a, a] = (odd2 - 2.0 * odd1) / 6.0
        c1[a] = odd1 - c3[a, a, a]

    # Off-diagonal pairs (a < b):
    #   S(e_a + e_b) + S(-e_a - e_b) = 2 c0 + 2(c2[a,a] + c2[b,b] + 2 c2[a,b])
    #   Wait: S(e_a + e_b) - S(e_a) - S(e_b) + c0 = 2 c2[a,b] + 3 c3[a,a,b] + 3 c3[a,b,b]
    #   S(e_a - e_b) - S(e_a) - S(-e_b) + c0 = -2 c2[a,b] - 3 c3[a,a,b] + 3 c3[a,b,b]
    #   S(-e_a + e_b) - S(-e_a) - S(e_b) + c0 = -2 c2[a,b] + 3 c3[a,a,b] - 3 c3[a,b,b]
    #   S(-e_a - e_b) - S(-e_a) - S(-e_b) + c0 = +2 c2[a,b] - 3 c3[a,a,b] - 3 c3[a,b,b]
    for a in range(4):
        for b in range(a + 1, 4):
            pp = S_eval(e[a] + e[b]) - sp[a] - sp[b] + c0
            pm = S_eval(e[a] - e[b]) - sp[a] - sm[b] + c0
            mp = S_eval(-e[a] + e[b]) - sm[a] - sp[b] + c0
            mm = S_eval(-e[a] - e[b]) - sm[a] - sm[b] + c0
            # pp + mm = 4 c2[a,b]
            # pp - mm = 6 c3[a,a,b] + 6 c3[a,b,b]
            # pm - mp = -6 c3[a,a,b] + 6 c3[a,b,b]
            cab = 0.25 * (pp + mm)
            c2[a, b] = c2[b, a] = cab
            caab = ((pp - mm) - (pm - mp)) / 12.0
            cabb = ((pp - mm) + (pm - mp)) / 12.0
            c3[a, a, b] = c3[a, b, a] = c3[b, a, a] = caab
            c3[a, b, b] = c3[b, a, b] = c3[b, b, a] = cabb

    # Triples (a < b < c):
    #   coeff of l_a l_b l_c in S is 6 c3[a,b,c]
    #   Exact 3D difference:
    #   S(a+b+c) - S(a+b) - S(a+c) - S(b+c) + S(a) + S(b) + S(c) - S(0) = 6 c3[a,b,c]!
    for a in range(4):
        for b in range(a + 1, 4):
            for c in range(b + 1, 4):
                val = (
                    S_eval(e[a] + e[b] + e[c])
                    - S_eval(e[a] + e[b]) - S_eval(e[a] + e[c]) - S_eval(e[b] + e[c])
                    + sp[a] + sp[b] + sp[c] - c0
                ) / 6.0
                for p in [(a,b,c),(a,c,b),(b,a,c),(b,c,a),(c,a,b),(c,b,a)]:
                    c3[p] = val

    # Self-verify on a random 4-vector!
    l_test = np.array([1.7, -2.3, 0.9, -1.4])
    exact_t = S_eval(l_test)
    poly_t = (
        c0
        + np.einsum("a,a->", c1, l_test)
        + np.einsum("ab,a,b->", c2, l_test, l_test)
        + np.einsum("abc,a,b,c->", c3, l_test, l_test, l_test)
    )
    assert abs(exact_t - poly_t) / max(abs(exact_t), 1e-30) < 1e-12, f"Poly3 fit failed: {exact_t} vs {poly_t}"
    return c0, c1, c2, c3


def make_A0_B2_fns(c0, c1, c2, c3, r1, r2, r3, r4):
    """
    Given polynomial S(l) = c0 + c1.l + c2:ll + c3:lll and propagator shifts r1..r4
    (where D_i = (l + r_i)^2 - m_i^2, so P(alpha) = sum alpha_i r_i, shift l = l' - P):
      A0(alpha) = S(-P(alpha))
      B2(alpha) = g^{mu nu} (c2_{mu nu} - 3 c3_{mu nu rho} P^rho(alpha))
    """
    # Precompute metric contractions:
    # g^{mu nu} c2_{mu nu} (remember c2 contracts with UPPER l^mu l^nu, so in l'^mu l'^nu -> g^{mu nu}/d l'^2,
    # we contract c2_{mu nu} with g^{mu nu} = G_METRIC!)
    tr_c2 = complex(np.einsum("mn,mn->", G_METRIC, c2))
    tr_c3 = np.einsum("mn,mnr->r", G_METRIC, c3)  # shape (4,)

    def A0_fn(a1, a2, a3, a4):
        # a1..a4 are complex arrays of identical shape; compute P^mu = a1 r1^mu + ... + a4 r4^mu
        P = (
            a1[..., None] * r1 + a2[..., None] * r2
            + a3[..., None] * r3 + a4[..., None] * r4
        )  # shape (..., 4)
        mP = -P
        val = (
            c0
            + np.einsum("...a,a->...", mP, c1)
            + np.einsum("...a,...b,ab->...", mP, mP, c2)
            + np.einsum("...a,...b,...c,abc->...", mP, mP, mP, c3)
        )
        return val

    def B2_fn(a1, a2, a3, a4):
        P = (
            a1[..., None] * r1 + a2[..., None] * r2
            + a3[..., None] * r3 + a4[..., None] * r4
        )
        return tr_c2 - 3.0 * np.einsum("...r,r->...", P, tr_c3)

    return A0_fn, B2_fn


# ---------------------------------------------------------------------------
# Numerator builders for all 12 Furry pairs (each representing 2 directed IDs!)
# Returns (S_eval, r1, r2, r3, r4, phase, integrator_kind, integrator_params)
# ---------------------------------------------------------------------------

def build_box_spec(pair_info, p1, p2, p3, p4, p5, mt, r1_ref, r2_ref):
    """
    pair_info dict keys:
      ids: [name1, name2]
      fam: "1t3g" | "2t2g_div" | "2t2g_fin" | "3t1g"
      placement: "g1H" | "g2H"
      ord: 1 | 2  (for 1t3g and 3t1g)
    """
    fam = pair_info["fam"]
    pl = pair_info["placement"]
    mt2 = mt * mt
    I4 = np.eye(4, dtype=np.complex128)
    s_tt = dot(p3 + p4, p3 + p4)

    if pl == "g1H":
        pa, pb = p1, p2
    else:
        pa, pb = p2, p1
    q = pa - p5
    neg_q2 = -dot(q, q)
    assert neg_q2 > 0

    # Exact SU(3) colour overlaps (<C1|X>, <C2|X>) from Step 1 (INCLUDING T_F = 1/2!):
    # Remember: C1 = T^a T^b (g1 left of g2), C2 = T^b T^a (g2 left of g1)!
    # For g1H: bridge has colour a (g1), ext has colour b (g2).
    # For g2H: bridge has colour b (g2), ext has colour a (g1) -> swaps C1 <-> C2!
    if fam == "1t3g":
        if pair_info["ord"] == 1:
            ov = (0.0, -4.5) if pl == "g1H" else (-4.5, 0.0)
        else:
            ov = (-4.5, 0.0) if pl == "g1H" else (0.0, -4.5)
    elif fam in ("2t2g_div", "2t2g_fin"):
        # Pure colour singlet (-i/8 delta^{ab} I) -> symmetric under a <-> b!
        ov = (-0.5j, -0.5j)
    elif fam == "3t1g":
        if pair_info["ord"] == 1:
            ov = (1.0/18.0, 5.0/9.0) if pl == "g1H" else (5.0/9.0, 1.0/18.0)
        else:
            ov = (5.0/9.0, 1.0/18.0) if pl == "g1H" else (1.0/18.0, 5.0/9.0)
    else:
        raise ValueError(fam)

    W = build_born_projector(p1, p2, p3, p4, p5, mt, r1_ref, r2_ref, pl, ov[0], ov[1])
    # Notice W[rho, lam, i, j] contracts with M_box[rho, lam, j, i]!
    # Transpose last two axes of W so einsum('rlij,rlij->', WT, M_box) = sum Tr(W M_box)!
    WT = np.transpose(W, (0, 1, 3, 2))

    if fam == "3t1g":
        phase = +1j  # (+i)^4 * (i^3 * (-i)) * (+i) * (-1) = +i
        if pair_info["ord"] == 1:
            # bridge q closer to t(p3), pb closer to tbar(p4)
            r1 = p3.copy(); r2 = p3 - q; r3 = -p4.copy(); r4 = np.zeros(4)
            c24 = 2.0 * dot(pb, p4)
            neg_pv1, neg_pv2 = neg_q2, 0.0
            def S_eval(l):
                K1 = slash(l + r1) + mt * I4
                K2 = slash(l + r2) + mt * I4
                K3 = slash(l + r3) + mt * I4
                # M^{rho, lam} = sum_a g_{aa} gamma^a K1 gamma^rho K2 gamma^lam K3 gamma^a
                # Contract gamma_a (...) gamma^a -> sum_a GAMMA_LOW[a] @ (...) @ GAMMA[a]
                # Pre-sandwich WT with gamma^a on left and gamma_a on right?
                # Wait: Tr[ W[rho,lam] @ gamma_a @ K1 @ gamma^rho @ K2 @ gamma^lam @ K3 @ gamma^a ]
                # = Tr[ (gamma^a @ W[rho,lam] @ gamma_a) @ K1 @ gamma^rho @ K2 @ gamma^lam @ K3 ]!
                # Let's compute M directly (just 4x4 matrices, < 0.1 ms)!
                # Wait: even faster: compute A[rho] = K1 @ GAMMA[rho] @ K2, B[lam] = GAMMA[lam] @ K3
                A = np.einsum("ij,rjk,kl->ril", K1, GAMMA, K2)
                B = np.einsum("lij,jk->lik", GAMMA, K3)
                AB = np.einsum("rij,ljk->rlik", A, B)
                # Sum_a GAMMA_LOW[a] @ AB @ GAMMA[a]:
                M = np.einsum("aij,rljk,akm->rlim", GAMMA_LOW, AB, GAMMA)
                return complex(np.einsum("rlij,rlij->", WT, M))
        else:
            # pb closer to t(p3), bridge q closer to tbar(p4)
            r1 = p3.copy(); r2 = p3 - pb; r3 = -p4.copy(); r4 = np.zeros(4)
            c24 = 2.0 * dot(pb, p3)
            neg_pv1, neg_pv2 = 0.0, neg_q2
            def S_eval(l):
                K1 = slash(l + r1) + mt * I4
                K2 = slash(l + r2) + mt * I4
                K3 = slash(l + r3) + mt * I4
                A = np.einsum("ij,ljk,km->lim", K1, GAMMA, K2)
                B = np.einsum("rij,jk->rik", GAMMA, K3)
                AB = np.einsum("lij,rjk->rlik", A, B)
                M = np.einsum("aij,rljk,akm->rlim", GAMMA_LOW, AB, GAMMA)
                return complex(np.einsum("rlij,rlij->", WT, M))
        return S_eval, r1, r2, r3, r4, phase, "3t1g", (mt2, s_tt, c24, neg_pv1, neg_pv2)

    elif fam == "2t2g_div":
        # pb at 3g vertex (lam), bridge q on open top line (rho)
        phase = -1.0  # (-i) * (+1) * (+i) * (-1) = -1
        pA = pb; pB = q
        r1 = np.zeros(4); r2 = pA.copy(); r3 = pA - p4; r4 = p3.copy()
        c13 = 2.0 * dot(pb, p4)
        c24 = 2.0 * dot(pb, p3)
        def S_eval(l):
            k1 = l
            k2 = -l - pA
            V = v3g_tensor(pA, k1, k2)  # [lam, alpha, beta] UPPER
            K4 = slash(l + r4) + mt * I4
            K3 = slash(l + r3) + mt * I4
            # gamma_alpha K4 gamma^rho K3 gamma_beta  contracted with V^{lam alpha beta}:
            # Left = GAMMA_LOW[alpha] @ K4  (a, i, j)
            # Mid  = GAMMA[rho] @ K3        (r, j, k)
            # Right = GAMMA_LOW[beta]       (b, k, m)
            Lmat = np.einsum("aij,jk->aik", GAMMA_LOW, K4)
            Mmat = np.einsum("rij,jk->rik", GAMMA, K3)
            # Contract V[lam, alpha, beta] with Lmat[alpha] and GAMMA_LOW[beta]:
            VL = np.einsum("lab,aij->lbij", V, Lmat)
            # Wait: M^{rho, lam}_{i, m} = sum_{a,b,j,k} V[l,a,b] Lmat[a,i,j] Mmat[r,j,k] GAMMA_LOW[b,k,m]
            VLM = np.einsum("lbij,rjk->rlbik", VL, Mmat)
            M = np.einsum("rlbik,bkm->rlim", VLM, GAMMA_LOW)
            return complex(np.einsum("rlij,rlij->", WT, M))
        return S_eval, r1, r2, r3, r4, phase, "2t2g_div", (mt2, neg_q2, c13, c24)

    elif fam == "2t2g_fin":
        # bridge q at 3g vertex (rho), pb on open top line (lam)
        phase = -1.0
        pA = q; pB = pb
        r1 = np.zeros(4); r2 = pA.copy(); r3 = pA - p4; r4 = p3.copy()
        c13 = 2.0 * dot(pb, p3)
        c24 = 2.0 * dot(pb, p4)
        def S_eval(l):
            k1 = l
            k2 = -l - pA
            V = v3g_tensor(pA, k1, k2)  # [rho, alpha, beta] UPPER
            K4 = slash(l + r4) + mt * I4
            K3 = slash(l + r3) + mt * I4
            Lmat = np.einsum("aij,jk->aik", GAMMA_LOW, K4)
            Mmat = np.einsum("lij,jk->lik", GAMMA, K3)
            VL = np.einsum("rab,aij->rbij", V, Lmat)
            VLM = np.einsum("rbij,ljk->rlbik", VL, Mmat)
            M = np.einsum("rlbik,bkm->rlim", VLM, GAMMA_LOW)
            return complex(np.einsum("rlij,rlij->", WT, M))
        return S_eval, r1, r2, r3, r4, phase, "2t2g_fin", (mt2, neg_q2, c13, c24)

    elif fam == "1t3g":
        phase = -1j  # (-1)*(-1)*(+i)*(-1) = -i
        if pair_info["ord"] == 1:
            # v3 = t(p3), v4 = tbar(p4)
            r1 = p3.copy(); r2 = p3 + p4; r3 = pb.copy(); r4 = np.zeros(4)
            c13 = 2.0 * dot(pb, p3)
            def S_eval(l):
                # v1(q): (q, rho, c_q), (pb+l, beta, e), (-p3-p4-l, alpha, d)
                V1 = v3g_tensor(q, pb + l, -(p3 + p4) - l)  # [rho, beta, alpha] UPPER
                # v2(pb): (pb, lam, c_b), (l, gamma, f), (-pb-l, beta', e)
                V2 = v3g_tensor(pb, l, -pb - l)              # [lam, gamma, beta'] UPPER
                # Contract internal gluon prop 3 metric g_{beta beta'}:
                # T[rho, lam, alpha, gamma] = sum_{b, b'} V1[rho, b, alpha] G_METRIC[b, b'] V2[lam, gamma, b']
                V1_lowb = np.einsum("rba,bc->rca", V1, G_METRIC)
                T = np.einsum("rba,lgb->rlag", V1_lowb, V2)
                # Dirac chain (from ubar(p3) to v(p4)): gamma_gamma (slash(p3+l) + mt) gamma_alpha
                K1 = slash(l + r1) + mt * I4
                Dmat = np.einsum("gij,jk,akm->agim", GAMMA_LOW, K1, GAMMA_LOW)
                M = np.einsum("rlag,agim->rlim", T, Dmat)
                return complex(np.einsum("rlij,rlij->", WT, M))
        else:
            # v3 = tbar(p4), v4 = t(p3)
            r1 = p4.copy(); r2 = p3 + p4; r3 = pb.copy(); r4 = np.zeros(4)
            c13 = 2.0 * dot(pb, p4)
            def S_eval(l):
                V1 = v3g_tensor(q, pb + l, -(p3 + p4) - l)  # [rho, beta, alpha] UPPER
                V2 = v3g_tensor(pb, l, -pb - l)              # [lam, gamma, beta'] UPPER
                V1_lowb = np.einsum("rba,bc->rca", V1, G_METRIC)
                T = np.einsum("rba,lgb->rlag", V1_lowb, V2)
                # Dirac chain (from ubar(p3) at v4 to v(p4) at v3): gamma_alpha (slash(-p4-l) + mt) gamma_gamma
                K1 = slash(-l - r1) + mt * I4
                Dmat = np.einsum("aij,jk,gkm->agim", GAMMA_LOW, K1, GAMMA_LOW)
                M = np.einsum("rlag,agim->rlim", T, Dmat)
                return complex(np.einsum("rlij,rlij->", WT, M))
        return S_eval, r1, r2, r3, r4, phase, "1t3g", (mt2, neg_q2, c13, s_tt)

    else:
        raise ValueError(fam)

# Exact 12 Furry pairs from census (Step 1):
PAIRS_12 = [
    {"ids": ["D1497", "D1500"], "fam": "1t3g",     "fam3": "1t3g", "placement": "g1H", "ord": 1},
    {"ids": ["D1505", "D1508"], "fam": "1t3g",     "fam3": "1t3g", "placement": "g1H", "ord": 2},
    {"ids": ["D1414", "D1417"], "fam": "1t3g",     "fam3": "1t3g", "placement": "g2H", "ord": 1},
    {"ids": ["D1422", "D1425"], "fam": "1t3g",     "fam3": "1t3g", "placement": "g2H", "ord": 2},
    {"ids": ["D3148", "D3152"], "fam": "2t2g_div", "fam3": "2t2g", "placement": "g1H", "ord": 1},
    {"ids": ["D3344", "D3352"], "fam": "2t2g_fin", "fam3": "2t2g", "placement": "g1H", "ord": 2},
    {"ids": ["D2884", "D2888"], "fam": "2t2g_div", "fam3": "2t2g", "placement": "g2H", "ord": 1},
    {"ids": ["D3337", "D3354"], "fam": "2t2g_fin", "fam3": "2t2g", "placement": "g2H", "ord": 2},
    {"ids": ["D4813", "D4836"], "fam": "3t1g",     "fam3": "3t1g", "placement": "g1H", "ord": 1},
    {"ids": ["D4819", "D4842"], "fam": "3t1g",     "fam3": "3t1g", "placement": "g1H", "ord": 2},
    {"ids": ["D4794", "D4838"], "fam": "3t1g",     "fam3": "3t1g", "placement": "g2H", "ord": 1},
    {"ids": ["D4800", "D4846"], "fam": "3t1g",     "fam3": "3t1g", "placement": "g2H", "ord": 2},
]

def eval_one_pair(pair_info, p1, p2, p3, p4, p5, mt, mu2, F_series, r1_ref, r2_ref, high_prec=False):
    """
    Evaluate ONE directed graph of the Furry pair:
      returns 2 <M0 | M_2,1dir> as Laurent [eps^-2, eps^-1, eps^0] (complex: real = 2Re, imag = 2Im!),
      plus the bare open-top box integral J = [J_{-2}, J_{-1}, J_0] (including phase and 2 factor!).
    """
    S_eval, r1, r2, r3, r4, phase, kind, params = build_box_spec(pair_info, p1, p2, p3, p4, p5, mt, r1_ref, r2_ref)
    c0, c1, c2, c3 = extract_poly3_4d(S_eval)
    A0_fn, B2_fn = make_A0_B2_fns(c0, c1, c2, c3, r1, r2, r3, r4)

    if kind == "3t1g":
        mt2, s_tt, c24, neg_pv1, neg_pv2 = params
        I_a = integrate_3t1g(mt2, s_tt, c24, neg_pv1, neg_pv2, mu2, A0_fn, B2_fn, n_quad=64 if not high_prec else 80, eta=0.6)
        I_b = integrate_3t1g(mt2, s_tt, c24, neg_pv1, neg_pv2, mu2, A0_fn, B2_fn, n_quad=80 if not high_prec else 96, eta=1.0)
    elif kind == "1t3g":
        mt2, neg_q2, c13, s_tt = params
        I_a = integrate_1t3g(mt2, neg_q2, c13, s_tt, mu2, A0_fn, B2_fn, n_quad=56 if not high_prec else 72, eta=0.6)
        I_b = integrate_1t3g(mt2, neg_q2, c13, s_tt, mu2, A0_fn, B2_fn, n_quad=72 if not high_prec else 88, eta=1.0)
    elif kind == "2t2g_fin":
        mt2, neg_q2, c13, c24 = params
        I_a = integrate_2t2g_fin(mt2, neg_q2, c13, c24, mu2, A0_fn, B2_fn, n_quad=28)
        I_b = integrate_2t2g_fin(mt2, neg_q2, c13, c24, mu2, A0_fn, B2_fn, n_quad=36)
    elif kind == "2t2g_div":
        mt2, neg_q2, c13, c24 = params
        I_a = integrate_2t2g_div(mt2, neg_q2, c13, c24, mu2, A0_fn, B2_fn, n_quad=24)
        I_b = integrate_2t2g_div(mt2, neg_q2, c13, c24, mu2, A0_fn, B2_fn, n_quad=32)

    # 2 <M0 | M_2,1dir> = 2 * phase * F(eps) * I_box(eps)
    J_a = 2.0 * phase * I_a
    J_b = 2.0 * phase * I_b
    F_arr = np.array(F_series[:3], dtype=np.complex128)
    M_a = mul_laurent_taylor(J_a, F_arr)
    M_b = mul_laurent_taylor(J_b, F_arr)
    err = np.abs(M_b - M_a)
    return M_b, J_b, err

def raw_to_exp(L):
    """Multiply 2-loop raw Laurent [c_{-2}, c_{-1}, c_0] by exp(+2 gamma_E eps)."""
    t = 2.0 * GAMMA_E
    T = np.array([1.0, t, 0.5 * t * t], dtype=np.complex128)
    return mul_laurent_taylor(L, T)

def scale_transport(L, mu1_sq, mu2_sq):
    """Multiply 2-loop bare Laurent by (mu2^2 / mu1^2)^{2 eps} = exp(2 eps ln(mu2^2 / mu1^2))."""
    t = 2.0 * math.log(mu2_sq / mu1_sq)
    T = np.array([1.0, t, 0.5 * t * t], dtype=np.complex128)
    return mul_laurent_taylor(L, T)


def main():
    t0 = time.time()
    p500_doc = json.loads((REPO / "benchmarks/two-loop-complete-mixed-gg.json").read_text())
    pt_arch = [pt for pt in p500_doc["points"] if pt["point"] == "archived"][0]
    pt_auth = json.loads((REPO / "checks/native-campaign/single-heavy-factorised-top-current-20261209/results/point-authors-1TeV.json").read_text())
    F_data = json.loads((BLIND_DIR / "step2_closed_top_triangle.json").read_text())

    frozen = {
        "protocol": "BLIND_FIRST_PRINCIPLES_FREEZE",
        "prior_exposure": (
            "ZERO exposure to producer boxes24 candidate values, scripts, logs, README, or milestone JSON. "
            "Only SHA-256 hashes from MANIFEST.sha256 and file paths/hashes from results/input_pins.json "
            "were inspected to verify pins and locate the immutable census (274c5418...4994) and external event fixtures."
        ),
        "method": (
            "Textbook QCD Feynman rules (locked by Born Ward identity to 1e-18 and Born |M0|^2 to 6e-16) "
            "+ 45-digit mpmath closed-top triangle F0..F3 (Ward residual < 1e-30) "
            "+ independent analytic-reduced sector-decomposed & contour-deformed 2D/3D Feynman-parameter box integrator "
            "(zero OneLOop, zero COLLIER, zero PV wrappers)."
        ),
        "events": {},
    }

    for ev_name, pt in [("archived-500GeV", pt_arch), ("authors-1TeV", pt_auth)]:
        p1, p2, p3, p4, p5 = [np.array(v, dtype=np.float64) for v in pt["momenta_GeV"]]
        mt = float(pt["mt_GeV"]); mt2 = mt * mt
        print(f"\n==================== {ev_name} (mt={mt}) ====================")
        ev_res = {"mt_GeV": mt, "mh_GeV": float(pt["mh_GeV"]), "gauges": {}}

        # Run opposite-beam gauge (r1=p2, r2=p1) at mu=mt AND verify exact transport to mu=1!
        # Also run top-momentum reference (r1=p3, r2=p3) at mu=mt, AND gauge-invariance probe (only r_a changed)!
        for gauge_name, (r1_ref, r2_ref) in [("opposite_beam", (p2, p1)), ("ref_top_p3", (p3, p3))]:
            print(f"\n--- Gauge: {gauge_name} (mu = mt, raw) ---")
            per_graph = {}
            fam_sums = {k: np.zeros(3, dtype=np.complex128) for k in ("1t3g", "2t2g", "2t2g_div", "2t2g_fin", "3t1g", "all24")}
            fam_errs = {k: np.zeros(3, dtype=np.float64) for k in ("1t3g", "2t2g", "2t2g_div", "2t2g_fin", "3t1g", "all24")}

            for pair in PAIRS_12:
                F_mt = F_data[ev_name][pair["placement"]]["scales"]["mt"]["F_raw_float"]
                M_1dir, J_1dir, err_1dir = eval_one_pair(
                    pair, p1, p2, p3, p4, p5, mt, mt2, F_mt, r1_ref, r2_ref, high_prec=(gauge_name == "opposite_beam")
                )
                # Both Furry partners in pair have identical value!
                for gid in pair["ids"]:
                    per_graph[gid] = {
                        "fam": pair["fam"],
                        "fam3": pair["fam3"],
                        "placement": pair["placement"],
                        "partner": [x for x in pair["ids"] if x != gid][0],
                        "raw_mt_2Re": [float(v.real) for v in M_1dir],
                        "raw_mt_2Im": [float(v.imag) for v in M_1dir],
                        "J_mt_Re": [float(v.real) for v in J_1dir],
                        "J_mt_Im": [float(v.imag) for v in J_1dir],
                        "dual_contour_abs_err": [float(e) for e in err_1dir],
                    }
                    fam_sums[pair["fam3"]] += M_1dir
                    fam_errs[pair["fam3"]] += err_1dir
                    if pair["fam"] in ("2t2g_div", "2t2g_fin"):
                        fam_sums[pair["fam"]] += M_1dir
                        fam_errs[pair["fam"]] += err_1dir
                    fam_sums["all24"] += M_1dir
                    fam_errs["all24"] += err_1dir

                print(f"  {pair['ids']} ({pair['fam']:8s},{pair['placement']}): "
                      f"e-2=({M_1dir[0].real:+.6e},{M_1dir[0].imag:+.2e}i) "
                      f"e-1=({M_1dir[1].real:+.6e},{M_1dir[1].imag:+.6e}i) "
                      f"e0=({M_1dir[2].real:+.8e},{M_1dir[2].imag:+.8e}i) "
                      f"| err0={err_1dir[2]:.2e}")

            # Build tables for raw/exp at mu=mt and mu=1 (via exact scale transport AND direct mu=1 spot-check!)
            scales_out = {}
            for sc_name, sc_mu2 in [("mt", mt2), ("mu1", 1.0)]:
                scales_out[sc_name] = {}
                for meas in ("raw", "exp"):
                    scales_out[sc_name][meas] = {}
                    for fk, val_mt in fam_sums.items():
                        v = val_mt if sc_name == "mt" else scale_transport(val_mt, mt2, 1.0)
                        if meas == "exp":
                            v = raw_to_exp(v)
                        scales_out[sc_name][meas][fk] = {
                            "2Re": [float(z.real) for z in v],
                            "2Im": [float(z.imag) for z in v],
                        }
            ev_res["gauges"][gauge_name] = {
                "per_graph_mt_raw": per_graph,
                "sums": scales_out,
                "dual_contour_linear_err_mt_raw": {fk: [float(e) for e in v] for fk, v in fam_errs.items()},
            }

            print(f"\n  >>> {ev_name} | {gauge_name} SUMMARY (raw, mu=mt):")
            for fk in ("1t3g", "2t2g", "2t2g_div", "2t2g_fin", "3t1g", "all24"):
                v = fam_sums[fk]; er = fam_errs[fk]
                print(f"    {fk:8s}: 2Re = [{v[0].real:+.10e}, {v[1].real:+.10e}, {v[2].real:+.10e}] | "
                      f"2Im = [{v[0].imag:+.10e}, {v[1].imag:+.10e}, {v[2].imag:+.10e}] | err0={er[2]:.2e}")
            print(f"  >>> {ev_name} | {gauge_name} SUMMARY (exp, mu=mt):")
            for fk in ("1t3g", "2t2g", "3t1g", "all24"):
                v = raw_to_exp(fam_sums[fk])
                print(f"    {fk:8s}: 2Re = [{v[0].real:+.10e}, {v[1].real:+.10e}, {v[2].real:+.10e}] | "
                      f"2Im = [{v[0].imag:+.10e}, {v[1].imag:+.10e}, {v[2].imag:+.10e}]")
            print(f"  >>> {ev_name} | {gauge_name} SUMMARY (raw, mu=1):")
            for fk in ("1t3g", "2t2g", "3t1g", "all24"):
                v = scale_transport(fam_sums[fk], mt2, 1.0)
                print(f"    {fk:8s}: 2Re = [{v[0].real:+.10e}, {v[1].real:+.10e}, {v[2].real:+.10e}] | "
                      f"2Im = [{v[0].imag:+.10e}, {v[1].imag:+.10e}, {v[2].imag:+.10e}]")

        # Spot-check DIRECT mu=1 evaluation vs transported mu=mt -> mu=1 on Pair 1 (1t3g), Pair 5 (2t2g_div), Pair 9 (3t1g)!
        print(f"\n--- Direct mu=1 vs exact scale-transport check ({ev_name}) ---")
        tr_checks = {}
        for idx_p in (0, 4, 8):
            pair = PAIRS_12[idx_p]
            F_mu1 = F_data[ev_name][pair["placement"]]["scales"]["mu1"]["F_raw_float"]
            M_mu1_direct, _, _ = eval_one_pair(pair, p1, p2, p3, p4, p5, mt, 1.0, F_mu1, p2, p1, high_prec=False)
            g0 = ev_res["gauges"]["opposite_beam"]["per_graph_mt_raw"][pair["ids"][0]]
            M_mt = np.array([r + 1j*im for r, im in zip(g0["raw_mt_2Re"], g0["raw_mt_2Im"])])
            M_mu1_trans = scale_transport(M_mt, mt2, 1.0)
            rel_tr = [float(abs(M_mu1_direct[k] - M_mu1_trans[k]) / max(abs(M_mu1_trans[k]), 1e-30)) for k in range(3)]
            tr_checks[pair["ids"][0]] = rel_tr
            print(f"  {pair['ids'][0]} ({pair['fam']}): direct vs transport rel_diff = {rel_tr}")

        # Gauge-invariance check: changing ONLY r_a (gluon on closed-top triangle) must shift by 0!
        pair0 = PAIRS_12[0]  # g1H, so g1 is on closed top triangle; change r1 from p2 to p3, keep r2=p1!
        F_mt = F_data[ev_name][pair0["placement"]]["scales"]["mt"]["F_raw_float"]
        M_ra_shift, _, _ = eval_one_pair(pair0, p1, p2, p3, p4, p5, mt, mt2, F_mt, p3, p1, high_prec=False)
        g0 = ev_res["gauges"]["opposite_beam"]["per_graph_mt_raw"][pair0["ids"][0]]
        M_mt = np.array([r + 1j*im for r, im in zip(g0["raw_mt_2Re"], g0["raw_mt_2Im"])])
        ra_diff = [float(abs(M_ra_shift[k] - M_mt[k]) / max(abs(M_mt[k]), 1e-30)) for k in range(3)]
        print(f"  Closed-top gluon ref-vector invariance ({pair0['ids'][0]}, r1: p2->p3 at fixed r2=p1): rel_diff = {ra_diff}")

        ev_res["direct_mu1_vs_transport_rel_diff"] = tr_checks
        ev_res["closed_top_gluon_ref_invariance_rel_diff"] = ra_diff
        frozen["events"][ev_name] = ev_res

    frozen["wall_seconds"] = round(time.time() - t0, 3)
    out_path = BLIND_DIR / "frozen_predictions.json"
    out_text = json.dumps(frozen, indent=2) + "\n"
    out_path.write_text(out_text)
    sha = hashlib.sha256(out_text.encode("utf-8")).hexdigest()
    (BLIND_DIR / "frozen_predictions.sha256").write_text(f"{sha}  frozen_predictions.json\n")
    print(f"\n=== BLIND PREDICTIONS FROZEN in {frozen['wall_seconds']:.2f}s ===")
    print(f"Path: {out_path}")
    print(f"SHA-256: {sha}")

if __name__ == "__main__":
    main()
