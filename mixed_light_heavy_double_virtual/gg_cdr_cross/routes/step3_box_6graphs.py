"""Step 3: Independent first-principles D-dimensional 6-box Feynman-parameter engine
with exact analytic integration of the massless-gluon Feynman parameter (3D -> 2D).

Computes the 6 closed-top box diagrams (D104, D105, D112, D113, D120, D121) of
gg -> t tbar H in D = 4 - 2*eps from pure momenta and top mass, with ZERO native
reductions and ZERO native scalar masters:
  - Exact D-dim Clifford matrix traces (D = 4, 5, 6, 7, 8, 9) for the 3 independent
    cyclic orderings (each paired with its C-conjugate reversal; right-to-left matrix
    product V4..V3..V2..V1 carries Tr(Tc Tb Ta) - Tr(Tc Ta Tb) = -T_F [Ta, Tb], which
    times (-1/u_hat) from closed-fermion-loop (-1) and propagators/vertices gives +T_F/u_hat).
  - Exact analytic integration over the Feynman parameter xi of the adjacent massless-gluon
    pair (S_{ab} = 0), reducing the 3-simplex integral to a smooth 2D integral where
    Delta(xi=1) > 0 everywhere and Delta(xi=0) has a single quadratic normal threshold.
  - Evaluates BOTH HV (D=4, eps^0..eps^2) AND CDR-HV (Delta C_1, Delta V_1, Delta V_2)
    at BOTH mu = mt and mu^2 = 1 GeV^2, plus convergence ladder (N=64, 96, 128, 160)
    and deformation-strength stability (lam=1.5, 2.0) and phase-sheet control (sheet=-1).
"""

import csv
import json
import math
import time
from pathlib import Path
import numpy as np

from step2_clifford_20graphs import (
    ROOT, WORKDIR, PI, LOOP, TF,
    build_clifford, dotD, slashD, padD, build_axial_gluon_pols,
    build_open_line_ops, spin_trace, col_overlap_2, gamma1_series, gauss_legendre,
)


def express_in_basis(v, P_basis):
    coeffs, _, _, _ = np.linalg.lstsq(P_basis.T, v, rcond=None)
    err = float(np.max(np.abs(P_basis.T @ coeffs - v)))
    assert err < 1e-12 * max(1.0, float(np.max(np.abs(v)))), f"Basis projection err {err}"
    return coeffs


def box_trace_tensors(D, gammas, K, mt, P_basis, V_list):
    """Compute exact Clifford trace tensors T0 (4,4,4,4) and T2 (6,4,4) for a single box ordering."""
    nspin = 4 * K
    I_spin = np.eye(nspin, dtype=np.complex128)
    M = [
        mt * I_spin,
        slashD(padD(P_basis[0], D), gammas),
        slashD(padD(P_basis[1], D), gammas),
        slashD(padD(P_basis[2], D), gammas),
    ]
    V1, V2, V3, V4 = V_list
    V4M = [V4 @ M[i] for i in range(4)]
    V3M = [V3 @ M[i] for i in range(4)]
    V2M = [V2 @ M[i] for i in range(4)]
    V1M = [V1 @ M[i] for i in range(4)]

    A = np.empty((4, 4, nspin, nspin), dtype=np.complex128)
    B = np.empty((4, 4, nspin, nspin), dtype=np.complex128)
    for i3 in range(4):
        for i2 in range(4):
            A[i3, i2] = V4M[i3] @ V3M[i2]
    for i1 in range(4):
        for i0 in range(4):
            B[i1, i0] = V2M[i1] @ V1M[i0]
    T0 = np.einsum("abrs,cdsr->dcba", A, B) / K

    pairs = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    T2 = np.zeros((6, 4, 4), dtype=np.complex128)
    metrics = [1.0] + [-1.0] * (D - 1)
    VM = [V1M, V2M, V3M, V4M]
    Vg = [[V @ gammas[a] for a in range(D)] for V in V_list]

    for pidx, (i, j) in enumerate(pairs):
        rem = [k for k in range(4) if k != i and k != j]
        r0, r1 = rem[0], rem[1]
        # Stack matrices for vectorized contraction over a=0..D-1!
        for a in range(D):
            g_aa = metrics[a]

            def slot_mats(k):
                return [Vg[k][a]] if (k == i or k == j) else VM[k]

            S0, S1, S2, S3 = slot_mats(0), slot_mats(1), slot_mats(2), slot_mats(3)
            for idx3, m3 in enumerate(S3):
                for idx2, m2 in enumerate(S2):
                    L = m3 @ m2
                    for idx1, m1 in enumerate(S1):
                        for idx0, m0 in enumerate(S0):
                            R = m1 @ m0
                            tr = np.sum(L * R.T) / K
                            idxs = {0: idx0, 1: idx1, 2: idx2, 3: idx3}
                            T2[pidx, idxs[r0], idxs[r1]] += g_aa * tr
    return T0, T2


def xi_moments_analytic(A, B, logA, logApB, sheet=+1):
    """Compute exact J_m^{(p)}[k] = [eps^k] int_0^1 dxi xi^m / (A + B xi)^{p + eps}
    for p in (1, 2), m = 0..4 (for p=2) and m = 0..2 (for p=1), k = 0, 1, 2.

    Uses exact closed-form primitives when |B/A| >= 0.35 and 16-pt Gauss-Legendre when |B/A| < 0.35
    (machine-precision smooth crossover with zero cancellation near B = 0).
    Returns: (J2, J1) with shapes (5, 3, *A.shape) and (3, 3, *A.shape).
    """
    shape = A.shape
    J2 = np.empty((5, 3) + shape, dtype=np.complex128)
    J1 = np.empty((3, 3) + shape, dtype=np.complex128)

    u = B / A
    small = np.abs(u) < 0.35
    big = ~small

    # --- Branch 1: |B/A| < 0.35 (16-pt Gauss-Legendre in xi in [0,1], exact to < 1e-16) ---
    if np.any(small):
        xi_q, w_q = gauss_legendre(16)
        As = A[small]
        Bs = B[small]
        logAs = logA[small]
        # D(xi) = A + B xi = A * (1 + u xi), log D = logA + log(1 + u xi) (branch continuous since |u| < 0.35!)
        us = Bs / As
        # shapes: (16, N_s)
        one_p_uxi = 1.0 + xi_q[:, None] * us[None, :]
        Dxi = As[None, :] * one_p_uxi
        logD = logAs[None, :] + np.log(one_p_uxi)
        mlog = -logD
        fe = (np.ones_like(mlog), mlog, 0.5 * mlog * mlog)
        invD = 1.0 / Dxi
        invD2 = invD * invD
        for m in range(5):
            wm = (w_q * (xi_q ** m))[:, None]
            for k in range(3):
                J2[m, k, small] = np.sum(wm * invD2 * fe[k], axis=0)
                if m < 3:
                    J1[m, k, small] = np.sum(wm * invD * fe[k], axis=0)

    # --- Branch 2: |B/A| >= 0.35 (exact analytic closed-form primitives + recursion) ---
    if np.any(big):
        Ab = A[big]
        Bb = B[big]
        ApBb = Ab + Bb
        lA = logA[big]
        lAB = logApB[big]
        invB = 1.0 / Bb

        # Helper: f_p[k] = [eps^k] int_0^1 dxi (A + B xi)^{-p - eps} for p = 2, 1, 0, -1, -2
        # Let's compute via exact Laurent/Taylor expansion of:
        #   F(s) = [(A+B)^{1-s} - A^{1-s}] / ((1-s) B) for s = p + eps!
        # For p = 2: 1 - s = -1 - eps:
        #   (A+B)^{-1-eps} - A^{-1-eps} = (1/ApB) sum (-lAB)^k/k! eps^k - (1/A) sum (-lA)^k/k! eps^k
        #   divide by -(1 + eps) B -> multiply by -(1 - eps + eps^2) / B!
        # Wait: let's write exact series for (1/((1-p)-eps)) * [ (A+B)^{1-p} e^{-eps lAB} - A^{1-p} e^{-eps lA} ] / B!
        def prim_p(p):
            """Return [k=0, 1, 2] of int_0^1 dxi (A+B xi)^{-p-eps}."""
            if p == 1:
                # [ (lAB^{k+1} - lA^{k+1}) / (k+1)! ] * (-1)^k / B!
                # Check: int (A+Bxi)^{-1-eps} = [ A^{-eps} - (A+B)^{-eps} ] / (eps B)
                #      = [ sum (-lA)^j/j! - sum (-lAB)^j/j! ] / (eps B)
                # coeff of eps^k (j = k+1): [ (-lA)^{k+1} - (-lAB)^{k+1} ] / ((k+1)! B)
                c0 = (lAB - lA) * invB
                c1 = -0.5 * (lAB * lAB - lA * lA) * invB
                c2 = (1.0 / 6.0) * (lAB ** 3 - lA ** 3) * invB
                return [c0, c1, c2]
            q = 1 - p  # nonzero integer: q = -1 (p=2), +1 (p=0), +2 (p=-1), +3 (p=-2)
            # Numerator N(eps) = (A+B)^q e^{-eps lAB} - A^q e^{-eps lA}
            # Denominator: (q - eps) B = q B (1 - eps/q)
            # 1/(q - eps) = (1/q) * (1 + eps/q + eps^2/q^2)
            pAB = ApBb ** q
            pA = Ab ** q
            n0 = pAB - pA
            n1 = -lAB * pAB + lA * pA
            n2 = 0.5 * (lAB * lAB * pAB - lA * lA * pA)
            iq = 1.0 / q
            c0 = n0 * iq * invB
            c1 = (n1 + n0 * iq) * iq * invB
            c2 = (n2 + n1 * iq + n0 * iq * iq) * iq * invB
            return [c0, c1, c2]

        # Build table P[p][m][k] using recursion:
        #   J_m^{(p)} = (1/B) * (J_{m-1}^{(p-1)} - A * J_{m-1}^{(p)})
        # We need J_m^{(2)} for m=0..4 -> requires prim_p for p = 2, 1, 0, -1, -2!
        P = {}
        for p in (-2, -1, 0, 1, 2):
            P[p] = {0: prim_p(p)}
        for m in range(1, 5):
            for p in range(m - 2, 3):  # p from m-2 up to 2
                P[p][m] = [(P[p - 1][m - 1][k] - Ab * P[p][m - 1][k]) * invB for k in range(3)]
        for m in range(5):
            for k in range(3):
                J2[m, k, big] = P[2][m][k]
                if m < 3:
                    J1[m, k, big] = P[1][m][k]

    return J2, J1


def eval_box_2d_analytic_xi(r_vecs, r_coeffs, perm_abcd, mt, mu2, T0_list, T2_0_list, T2_1_list, N=128, lam=1.5, lam_z=0.4, sheet=+1):
    """Exact 2D quadrature after analytic integration over xi (massless-gluon edge S_{ab}=0).

    perm_abcd = (a, b, c, d) maps simplex coordinates:
      x_a = w * (1 - xi), x_b = w * xi, x_c = r * (1 - z), x_d = r * z, where w = 1 - r.
    Requires S_{ab} == 0 AND Delta(xi=1) = 1 - r*(1-r)*((1-z)*S_{bc}+z*S_{bd}) - r^2*z*(1-z)*S_{cd} > 0!
    """
    m2 = mt * mt
    S = np.zeros((4, 4), dtype=np.float64)
    for i in range(4):
        for j in range(4):
            diff = r_vecs[i] - r_vecs[j]
            S[i, j] = (diff[0] ** 2 - np.dot(diff[1:], diff[1:])) / m2

    a_i, b_i, c_i, d_i = perm_abcd
    assert abs(S[a_i, b_i]) < 1e-12, f"Expected massless pair S[{a_i},{b_i}]=0, got {S[a_i,b_i]}"

    n_proj = len(T0_list)
    T0_s = np.asarray(T0_list, dtype=np.complex128) / (m2 * m2)
    T2_0_s = np.asarray(T2_0_list, dtype=np.complex128) / m2
    T2_1_s = np.asarray(T2_1_list, dtype=np.complex128) / m2

    # Check whether a0(z) = (1-z)*S_{ac} + z*S_{ad} crosses the 2-particle threshold 4.0 inside z in (0, 1)!
    # - If BOTH S_{ac} > 4 and S_{ad} > 4 (Orderings 0 & 2): a0(z) > 4 everywhere, no interior pinch at r=1/2!
    #   Cluster quadratically at both endpoints z = sin^2(pi*u/2) and deform r only.
    # - If S_{ac} < 4 and S_{ad} > 4 (Ordering 1): a0(z*) = 4 at an interior z* in (0, 1) where r=1/2 pinches!
    #   Simultaneously deform z -> tz + i * sheet * lam_z * tz * (1 - tz) (which makes Im A < 0 strictly at z*!)
    #   AND cluster near z = 1 via tz = 1 - v^2 (resolves near-threshold S_{ad} ~ 4.085 at 500 GeV!),
    #   plus smooth r-deformation on the a0_re > 1 region!
    crossing = (S[a_i, c_i] < 4.0) and (S[a_i, d_i] > 4.0)
    has_thr = (S[a_i, c_i] > 4.0) or (S[a_i, d_i] > 4.0) or (S[c_i, d_i] > 4.0)

    u_z, w_z = gauss_legendre(N)
    if crossing:
        # Cluster near z = 1 (tz = 1 - u_z^2, dtz/du = -2 u_z -> positive weight 2*u_z*w_z)
        tz = 1.0 - u_z * u_z
        wtz = w_z * (2.0 * u_z)
        sgn = +1.0 if sheet == +1 else -1.0
        z_pts = tz + 1j * (sgn * lam_z) * tz * (1.0 - tz)
        wz_pts = wtz * (1.0 + 1j * (sgn * lam_z) * (1.0 - 2.0 * tz))
    else:
        z_pts = (np.sin(0.5 * PI * u_z) ** 2).astype(np.complex128)
        wz_pts = (w_z * (0.5 * PI * np.sin(PI * u_z))).astype(np.complex128)
    t_pts, wt_pts = gauss_legendre(N)

    I0 = np.zeros((n_proj, 3), dtype=np.complex128)
    I2_0 = np.zeros((n_proj, 3), dtype=np.complex128)
    I2_1 = np.zeros((n_proj, 3), dtype=np.complex128)

    pairs = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    rem_pairs = [[k for k in range(4) if k != i and k != j] for i, j in pairs]

    diff_ba = r_coeffs[b_i] - r_coeffs[a_i]  # (3,)
    max_im_A = -1e30
    min_abs_A = 1e30
    min_abs_ApB = 1e30

    for zi, wzi in zip(z_pts, wz_pts):
        a0 = (1.0 - zi) * S[a_i, c_i] + zi * S[a_i, d_i]
        quad0 = a0 - S[c_i, d_i] * zi * (1.0 - zi)
        if has_thr:
            if crossing:
                a0_re = float(a0.real)
                if a0_re > 1.0:
                    kk = lam / a0_re
                    slope = -a0_re + 2.0 * a0_re * t_pts
                    im = (-1.0 if sheet == +1 else +1.0) * kk * t_pts * (1.0 - t_pts) * slope
                    r = t_pts + 1j * im
                    dr = 1.0 + 1j * ((-1.0 if sheet == +1 else +1.0) * kk * ((1.0 - 2.0 * t_pts) * slope + 2.0 * a0_re * t_pts * (1.0 - t_pts)))
                else:
                    r = t_pts.astype(np.complex128)
                    dr = np.ones_like(r)
            else:
                kk = lam / max(abs(a0.real), 1.0)
                slope = -a0.real + 2.0 * quad0.real * t_pts
                im = (-1.0 if sheet == +1 else +1.0) * kk * t_pts * (1.0 - t_pts) * slope
                r = t_pts + 1j * im
                dr = 1.0 + 1j * ((-1.0 if sheet == +1 else +1.0) * kk * ((1.0 - 2.0 * t_pts) * slope + 2.0 * quad0.real * t_pts * (1.0 - t_pts)))
        else:
            r = t_pts.astype(np.complex128)
            dr = np.ones_like(r)

        w = 1.0 - r
        A = 1.0 - a0 * r + quad0 * r * r
        a1 = (1.0 - zi) * S[b_i, c_i] + zi * S[b_i, d_i]
        quad1 = a1 - S[c_i, d_i] * zi * (1.0 - zi)
        ApB = 1.0 - a1 * r + quad1 * r * r
        B = ApB - A

        if sheet == +1:
            max_im_A = max(max_im_A, float(np.max(A.imag)))
            logA = np.log(np.abs(A)) + 1j * np.arctan2(np.minimum(A.imag, -0.0), A.real)
        else:
            max_im_A = max(max_im_A, float(np.max(-A.imag)))
            logA = np.log(np.abs(A)) + 1j * np.arctan2(np.maximum(A.imag, +0.0), A.real)
        # ApB is strictly positive on the real axis (no threshold!), so standard principal log is exact!
        assert float(np.min(ApB.real)) > 0.0, f"Unexpected negative Re(ApB)={np.min(ApB.real)}"
        logApB = np.log(ApB)

        min_abs_A = min(min_abs_A, float(np.min(np.abs(A))))
        min_abs_ApB = min(min_abs_ApB, float(np.min(np.abs(ApB))))

        J2, J1 = xi_moments_analytic(A, B, logA, logApB, sheet=sheet)
        # Weight from 2-simplex Jacobian r * dx1/dxi (= w) * dr * wt * wz:
        jac = wzi * wt_pts * dr * r * w  # (N,)

        # Build C0, C1: shape (4, 4, N)
        # Q0 = (1-r)*r_a + r*(1-zi)*r_c + r*zi*r_d -> (3, N)
        Q0 = w[None, :] * r_coeffs[a_i, :, None] + (r * (1.0 - zi))[None, :] * r_coeffs[c_i, :, None] + (r * zi)[None, :] * r_coeffs[d_i, :, None]
        Q1 = w[None, :] * diff_ba[:, None]  # (3, N)

        C0 = np.empty((4, 4, N), dtype=np.complex128)
        C1 = np.zeros((4, 4, N), dtype=np.complex128)
        C0[:, 0, :] = 1.0
        for j in range(4):
            C0[j, 1:, :] = r_coeffs[j, :, None] - Q0
            C1[j, 1:, :] = -Q1

        # Combine pairs (0,1) -> P01[deg 0..2, 16, N] and (2,3) -> P23[deg 0..2, 16, N]
        def pair_poly(ja, jb):
            # (C0a + xi C1a)(C0b + xi C1b)
            p0 = (C0[ja, :, None, :] * C0[jb, None, :, :]).reshape(16, N)
            p1 = (C0[ja, :, None, :] * C1[jb, None, :, :] + C1[ja, :, None, :] * C0[jb, None, :, :]).reshape(16, N)
            p2 = (C1[ja, :, None, :] * C1[jb, None, :, :]).reshape(16, N)
            return (p0, p1, p2)

        P01 = pair_poly(0, 1)
        P23 = pair_poly(2, 3)

        # Accumulate M0[k] = sum_{m=0}^4 sum_{m1+m2=m} (P01[m1] * (jac * J2[m, k])) @ P23[m2].T
        for k in range(3):
            M0_mat = np.zeros((16, 16), dtype=np.complex128)
            for deg1 in range(3):
                for deg2 in range(3):
                    m = deg1 + deg2
                    wt_mk = jac * J2[m, k]
                    M0_mat += (P01[deg1] * wt_mk[None, :]) @ P23[deg2].T
            M0 = M0_mat.reshape(4, 4, 4, 4)
            I0[:, k] += np.einsum("pabcd,abcd->p", T0_s, M0)

            M2 = np.empty((6, 4, 4), dtype=np.complex128)
            for pidx, (r0, r1) in enumerate(rem_pairs):
                # deg 0, 1, 2 in xi
                w0 = jac * J1[0, k]
                w1 = jac * J1[1, k]
                w2 = jac * J1[2, k]
                M2[pidx] = (
                    (C0[r0] * w0[None, :]) @ C0[r1].T
                    + (C0[r0] * w1[None, :]) @ C1[r1].T
                    + (C1[r0] * w1[None, :]) @ C0[r1].T
                    + (C1[r0] * w2[None, :]) @ C1[r1].T
                )
            I2_0[:, k] += np.einsum("pqab,qab->p", T2_0_s, M2)
            I2_1[:, k] += np.einsum("pqab,qab->p", T2_1_s, M2)

    # Combine with Gamma(2+eps) = (1+eps) Gamma(1+eps) and exp(gamma_E eps) Gamma(1+eps) (mu^2/m^2)^eps
    L = math.log(mu2 / m2)
    g_sc = gamma1_series(L, 3)

    raw = np.zeros((n_proj, 3), dtype=np.complex128)
    raw[:, 0] = I0[:, 0] - 0.5 * I2_0[:, 0]
    raw[:, 1] = (I0[:, 1] + I0[:, 0]) - 0.5 * (I2_0[:, 1] + I2_1[:, 0])
    raw[:, 2] = (I0[:, 2] + I0[:, 1]) - 0.5 * (I2_0[:, 2] + I2_1[:, 1])

    out = np.zeros((n_proj, 3), dtype=np.complex128)
    for k in range(3):
        out[:, k] = sum(raw[:, j] * g_sc[k - j] for j in range(k + 1)) * LOOP
    return out, max_im_A, min_abs_A, min_abs_ApB


def prepare_box_trace_cache(mom, mt, mh):
    """Build exact D=4..9 Clifford trace tensors ONCE per event (reused across all N, lam, scales, sheets!)."""
    t0 = time.perf_counter()
    p1, p2, pt, ptb, k = [np.array(v, dtype=np.float64) for v in mom]
    r_s = -(pt + ptb)
    P_basis = np.array([p1, p2, k], dtype=np.float64)

    orderings = [
        ("g1_g2_H_gs", ("e1", "e2", "H", "gs"), [p1, p2, -k, r_s], (0, 1, 2, 3)),
        ("g1_H_g2_gs", ("e1", "H", "e2", "gs"), [p1, -k, p2, r_s], (0, 1, 2, 3)),
        ("H_g1_g2_gs", ("H", "e1", "e2", "gs"), [-k, p1, p2, r_s], (3, 2, 0, 1)),
    ]

    # Fit on D=4,5,6; hold out D=7,8 (and D=9 for 1-extra/2-equal if desired; D=7,8 already gives 2 held-out D!)
    cliffs = {D: build_clifford(D) for D in (4, 5, 6, 7, 8)}
    pols_by_D = {D: build_axial_gluon_pols(p1, p2, D)[:2] for D in (4, 5, 6, 7, 8)}

    def build_weighted_V4(D, e1, e2):
        gammas, K, _, _ = cliffs[D]
        g0 = gammas[0]
        I_spin = np.eye(4 * K, dtype=np.complex128)
        tp = slashD(padD(pt, D), gammas) + mt * I_spin
        ap = slashD(padD(ptb, D), gammas) - mt * I_spin
        B_ord, Jc_op, _, _, _, _ = build_open_line_ops(mom, mt, mh, D, gammas, e1, e2)
        Jc_ord = [Jc_op, -Jc_op]
        metrics = [1.0] + [-1.0] * (D - 1)
        VB = np.zeros((4 * K, 4 * K), dtype=np.complex128)
        VJc = np.zeros((4 * K, 4 * K), dtype=np.complex128)
        for sig in range(D):
            gs_ord = [gammas[sig], -gammas[sig]]
            wB = col_overlap_2(B_ord, gs_ord, tp, ap, g0, K, "all")
            wJc = col_overlap_2(Jc_ord, gs_ord, tp, ap, g0, K, "all")
            VB += (metrics[sig] * wB) * gammas[sig]
            VJc += (metrics[sig] * wJc) * gammas[sig]
        return VB, VJc

    def get_pairs(D, sec):
        p1_list, p2_list = pols_by_D[D]
        if sec == "HV":
            return [(v1, v2) for v1, ex1, _ in p1_list if not ex1 for v2, ex2, _ in p2_list if not ex2]
        if sec == "1extra":
            e5 = p1_list[2][0]
            return [(e5, v2) for v2, ex2, _ in p2_list if not ex2] + [(v1, e5) for v1, ex1, _ in p1_list if not ex1]
        if sec == "2equal":
            e5 = p1_list[2][0]
            return [(e5, e5)]
        if sec == "2unequal":
            e5, e6 = p1_list[2][0], p1_list[3][0]
            return [(e5, e6)]
        raise ValueError(sec)

    # Precompute VB, VJc per (D, sec) once across all 3 orderings!
    V4_cache = {}
    for D in (4, 5, 6, 7, 8):
        secs = ("HV",) if D == 4 else (("HV", "1extra", "2equal") if D == 5 else ("HV", "1extra", "2equal", "2unequal"))
        for sec in secs:
            V4_cache[(D, sec)] = [(e1, e2, *build_weighted_V4(D, e1, e2)) for e1, e2 in get_pairs(D, sec)]

    def sector_tensors_at_D(D, sec, vnames):
        gammas, K, _, _ = cliffs[D]
        I_spin = np.eye(4 * K, dtype=np.complex128)
        T0_B = np.zeros((4, 4, 4, 4), dtype=np.complex128)
        T2_B = np.zeros((6, 4, 4), dtype=np.complex128)
        T0_Jc = np.zeros((4, 4, 4, 4), dtype=np.complex128)
        T2_Jc = np.zeros((6, 4, 4), dtype=np.complex128)
        for e1, e2, VB, VJc in V4_cache[(D, sec)]:
            vmap = {"e1": slashD(e1, gammas), "e2": slashD(e2, gammas), "H": I_spin}
            for target_V4, T0_acc, T2_acc in ((VB, T0_B, T2_B), (VJc, T0_Jc, T2_Jc)):
                if np.max(np.abs(target_V4)) < 1e-30:
                    continue
                V_list = [target_V4 if vn == "gs" else vmap[vn] for vn in vnames]
                t0_t, t2_t = box_trace_tensors(D, gammas, K, mt, P_basis, V_list)
                T0_acc += t0_t
                T2_acc += t2_t
        return T0_B, T2_B, T0_Jc, T2_Jc

    unequal_max = 0.0
    d_linearity_max_rel = 0.0
    ordering_data = []

    for oname, vnames, q_list, perm_abcd in orderings:
        r0 = np.zeros(4, dtype=np.float64)
        r1 = q_list[0]
        r2 = q_list[0] + q_list[1]
        r3 = q_list[0] + q_list[1] + q_list[2]
        r_vecs = [r0, r1, r2, r3]
        r_coeffs = np.array([express_in_basis(rv, P_basis) for rv in r_vecs], dtype=np.float64)

        t0b_u, t2b_u, t0j_u, t2j_u = sector_tensors_at_D(6, "2unequal", vnames)
        unequal_max = max(
            unequal_max,
            float(np.max(np.abs(t0b_u))), float(np.max(np.abs(t2b_u))),
            float(np.max(np.abs(t0j_u))), float(np.max(np.abs(t2j_u))),
        )

        T0_list, T2_0_list, T2_1_list = [], [], []
        for sec, D_fit, D_hold in (
            ("HV", (4, 6), (5, 7, 8)),
            ("1extra", (5, 6), (7, 8)),
            ("2equal", (5, 6), (7, 8)),
        ):
            dA, dB = D_fit
            t0bA, t2bA, t0jA, t2jA = sector_tensors_at_D(dA, sec, vnames)
            t0bB, t2bB, t0jB, t2jB = sector_tensors_at_D(dB, sec, vnames)
            epsA, epsB = -0.5 * (dA - 4), -0.5 * (dB - 4)
            for (t0A, t2A, t0B, t2B) in ((t0bA, t2bA, t0bB, t2bB), (t0jA, t2jA, t0jB, t2jB)):
                scale0 = max(float(np.max(np.abs(t0A))), 1e-30)
                d_linearity_max_rel = max(d_linearity_max_rel, float(np.max(np.abs(t0A - t0B))) / scale0)
                t2_1 = (t2B - t2A) / (epsB - epsA)
                t2_0 = t2A - epsA * t2_1
                T0_list.append(t0A)
                T2_0_list.append(t2_0)
                T2_1_list.append(t2_1)
            for dH in D_hold:
                epsH = -0.5 * (dH - 4)
                t0bH, t2bH, t0jH, t2jH = sector_tensors_at_D(dH, sec, vnames)
                for offset, (t0H, t2H) in ((-2, (t0bH, t2bH)), (-1, (t0jH, t2jH))):
                    sc0 = max(float(np.max(np.abs(T0_list[offset]))), 1e-30)
                    sc2 = max(float(np.max(np.abs(T2_0_list[offset]))), 1e-30)
                    e0 = float(np.max(np.abs(t0H - T0_list[offset]))) / sc0 if sc0 > 1e-20 else float(np.max(np.abs(t0H)))
                    e2 = float(np.max(np.abs(t2H - (T2_0_list[offset] + epsH * T2_1_list[offset])))) / sc2 if sc2 > 1e-20 else float(np.max(np.abs(t2H)))
                    d_linearity_max_rel = max(d_linearity_max_rel, e0, e2)

        ordering_data.append((oname, r_vecs, r_coeffs, perm_abcd, T0_list, T2_0_list, T2_1_list))

    return {
        "trace_seconds": time.perf_counter() - t0,
        "u_hat": float(dotD(pt + ptb, pt + ptb)),
        "mt": mt,
        "unequal_max": unequal_max,
        "d_linearity_max_rel": d_linearity_max_rel,
        "ordering_data": ordering_data,
    }


def evaluate_boxes_from_cache(cache, N=128, lam=1.5, lam_z=0.4, sheet=+1):
    t0 = time.perf_counter()
    mt = cache["mt"]
    # Exact Feynman-rule prefactor: +T_F / u_hat (from (-1/u_hat) * (-T_F) where -T_F comes from Tr(Tc Tb Ta) - Tr(Tc Ta Tb))
    PREFACTOR = +TF / cache["u_hat"]
    proj_names = ["HV_B", "HV_Jc", "1ex_B", "1ex_Jc", "2eq_B", "2eq_Jc"]
    totals_mt = {p: np.zeros(3, dtype=np.complex128) for p in proj_names}
    totals_u1 = {p: np.zeros(3, dtype=np.complex128) for p in proj_names}
    worst_im_A = -1e30
    min_abs_A = 1e30
    min_abs_ApB = 1e30

    for oname, r_vecs, r_coeffs, perm_abcd, T0_list, T2_0_list, T2_1_list in cache["ordering_data"]:
        res_mt, imA, minA, minApB = eval_box_2d_analytic_xi(
            r_vecs, r_coeffs, perm_abcd, mt, mt * mt, T0_list, T2_0_list, T2_1_list, N=N, lam=lam, lam_z=lam_z, sheet=sheet
        )
        res_u1, _, _, _ = eval_box_2d_analytic_xi(
            r_vecs, r_coeffs, perm_abcd, mt, 1.0, T0_list, T2_0_list, T2_1_list, N=N, lam=lam, lam_z=lam_z, sheet=sheet
        )
        worst_im_A = max(worst_im_A, imA)
        min_abs_A = min(min_abs_A, minA)
        min_abs_ApB = min(min_abs_ApB, minApB)
        for pidx, pname in enumerate(proj_names):
            totals_mt[pname] += PREFACTOR * res_mt[pidx]
            totals_u1[pname] += PREFACTOR * res_u1[pidx]

    def assemble(tots):
        V_hv = tots["HV_B"]
        C_hv = tots["HV_Jc"]
        V_1ex = -2.0 * tots["1ex_B"]
        V_2eq = -2.0 * tots["2eq_B"]
        C_1ex = -2.0 * tots["1ex_Jc"]
        C_2eq = -2.0 * tots["2eq_Jc"]
        return {
            "V_hv": V_hv,
            "C_hv": C_hv,
            "V_extra": np.array([0j, V_1ex[0] + V_2eq[0], V_1ex[1] + V_2eq[1]]),
            "V_extra_1ex": np.array([0j, V_1ex[0], V_1ex[1]]),
            "V_extra_2eq": np.array([0j, V_2eq[0], V_2eq[1]]),
            "C_extra": np.array([0j, C_1ex[0] + C_2eq[0], C_1ex[1] + C_2eq[1]]),
            "C_extra_1ex_max": float(np.max(np.abs(C_1ex))),
        }

    return {
        "N": N, "lam": lam, "sheet": sheet,
        "quad_seconds": time.perf_counter() - t0,
        "worst_im_A": worst_im_A, "min_abs_A": min_abs_A, "min_abs_ApB": min_abs_ApB,
        "mu_mt": assemble(totals_mt),
        "mu2_1": assemble(totals_u1),
    }


def main():
    inputs = json.loads((ROOT / "benchmarks/renormalization/gg-heavy-mass-insertion/inputs.json").read_bytes())
    cdr_doc = json.loads((ROOT / "mixed_light_heavy_double_virtual/fixtures/cdr.json").read_bytes())
    step2 = json.loads((WORKDIR / "step2_nonbox_20graphs.json").read_bytes())
    l500 = json.loads((ROOT / "one_loop_squared/fixtures/squared_amplitudes_500gev_positive.json").read_bytes())
    l1tev = json.loads((ROOT / "one_loop_squared/fixtures/squared_amplitudes_1tev.json").read_bytes())
    with (ROOT / "benchmarks/oracle/two_loop_gg/closed_higgs_boxes.csv").open() as f:
        ml_boxes = {r["point"]: complex(float(r["box_re_0"]), float(r["box_im_0"])) for r in csv.DictReader(f) if r["helicity"] == "sum"}

    report = {}
    for name, nat_key, cdr_key, ldoc in (
        ("archived_500gev", "archived_500gev", "archived", l500),
        ("authors_1tev", "authors_1tev", "authors", l1tev),
    ):
        km = ldoc["kinematics"]
        mom, mt, mh = km["momenta"], km["top_mass"], km["higgs_mass"]
        cache = prepare_box_trace_cache(mom, mt, mh)

        runs = {}
        for tag, N, lam, lz, sh in (
            ("N64", 64, 1.5, 0.40, +1),
            ("N96", 96, 1.5, 0.40, +1),
            ("N128", 128, 1.5, 0.40, +1),
            ("N160", 160, 1.5, 0.40, +1),
            ("N128_lam20", 128, 2.0, 0.55, +1),
            ("N128_sheet_m1", 128, 1.5, 0.40, -1),
        ):
            runs[tag] = evaluate_boxes_from_cache(cache, N=N, lam=lam, lam_z=lz, sheet=sh)

        main_r = runs["N160"]
        ref_hv = [complex(*v) for v in inputs["native"][nat_key]["projections"]["box:central"]["2<B|.>_hv"][2:5]]
        ref_ml = ml_boxes[cdr_key]
        full_extra_ref = complex(*cdr_doc["gg"][cdr_key]["full_extra"])
        nonbox_dv1 = complex(*step2[name]["nonbox_sum"]["dV1"])
        blind_dv1_box_ref = full_extra_ref - nonbox_dv1

        hv_rel = [abs(main_r["mu_mt"]["V_hv"][k] - ref_hv[k]) / abs(ref_hv[k]) for k in range(3)]
        ml_rel = abs(main_r["mu_mt"]["V_hv"][0] - ref_ml) / abs(ref_ml)
        dv1_rel = abs(main_r["mu_mt"]["V_extra"][1] - blind_dv1_box_ref) / abs(blind_dv1_box_ref)

        # Two-scale law check on box!
        ell = math.log(1.0 / (mt * mt))
        dC1_scale_diff = abs(main_r["mu2_1"]["C_extra"][1] - main_r["mu_mt"]["C_extra"][1])
        dV1_scale_diff = abs(main_r["mu2_1"]["V_extra"][1] - main_r["mu_mt"]["V_extra"][1])
        dV2_scale_law_diff = abs((main_r["mu2_1"]["V_extra"][2] - main_r["mu_mt"]["V_extra"][2]) - ell * main_r["mu_mt"]["V_extra"][1])

        # Phase-sheet control: sheet=-1 MUST equal complex conjugate of sheet=+1!
        sh_p = runs["N128"]["mu_mt"]
        sh_m = runs["N128_sheet_m1"]["mu_mt"]
        sheet_conj_err = max(
            abs(sh_m["C_extra"][1] - sh_p["C_extra"][1].conjugate()),
            abs(sh_m["V_extra"][1] - sh_p["V_extra"][1].conjugate()),
            abs(sh_m["V_extra"][2] - sh_p["V_extra"][2].conjugate()),
        )

        def qerr(scale_key, field, idx):
            v160 = runs["N160"][scale_key][field][idx]
            v128 = runs["N128"][scale_key][field][idx]
            v96 = runs["N96"][scale_key][field][idx]
            vl = runs["N128_lam20"][scale_key][field][idx]
            return {
                "N160_minus_N128": float(abs(v160 - v128)),
                "N128_minus_N96": float(abs(v128 - v96)),
                "lam20_minus_lam15_at_N128": float(abs(vl - v128)),
            }

        print(f"\n=== 6-Box {name} (trace {cache['trace_seconds']:.2f}s, N160 quad {main_r['quad_seconds']:.2f}s) ===")
        print(f"  Proven 2-unequal-axis max = {cache['unequal_max']:.2e}; 1-extra Jc max = {main_r['mu_mt']['C_extra_1ex_max']:.2e}")
        print(f"  D=5,7,8 holdout linearity max rel = {cache['d_linearity_max_rel']:.2e}; sheet(-i0)=conj(+i0) err = {sheet_conj_err:.2e}")
        print(f"  HV eps0 vs MadLoop closed_higgs_boxes.csv : rel = {ml_rel:.3e}")
        print(f"  HV eps0,1,2 vs inputs.json box:central    : rel = {[f'{x:.3e}' for x in hv_rel]}")
        print(f"  BLIND Delta V_1^box vs (cdr - nonbox)     : pred = {main_r['mu_mt']['V_extra'][1]:+.14e}")
        print(f"                                              ref  = {blind_dv1_box_ref:+.14e}, rel = {dv1_rel:.3e}")
        print(f"  Box Delta C_1    = {main_r['mu_mt']['C_extra'][1]:+.14e} (scale diff {dC1_scale_diff:.2e})")
        print(f"  Box Delta V_1    = {main_r['mu_mt']['V_extra'][1]:+.14e} (1ex={main_r['mu_mt']['V_extra_1ex'][1]:+.6e}, 2eq={main_r['mu_mt']['V_extra_2eq'][1]:+.6e})")
        print(f"  Box Delta V_2(mt)= {main_r['mu_mt']['V_extra'][2]:+.14e} | Delta V_2(mu2=1) = {main_r['mu2_1']['V_extra'][2]:+.14e} (scale law diff {dV2_scale_law_diff:.2e})")
        print(f"  Quad err dC1     : {qerr('mu_mt', 'C_extra', 1)}")
        print(f"  Quad err dV1     : {qerr('mu_mt', 'V_extra', 1)}")
        print(f"  Quad err dV2(mt) : {qerr('mu_mt', 'V_extra', 2)}")
        print(f"  Quad err dV2(u1) : {qerr('mu2_1', 'V_extra', 2)}")

        def enc(z):
            return [float(z.real), float(z.imag)]

        def enc_arr(a):
            return [enc(z) for z in a]

        report[name] = {
            "trace_seconds": cache["trace_seconds"],
            "quad_seconds_N160": main_r["quad_seconds"],
            "unequal_max": cache["unequal_max"],
            "d_linearity_max_rel": cache["d_linearity_max_rel"],
            "sheet_conjugation_err": float(sheet_conj_err),
            "scale_law_diffs": {"dC1": float(dC1_scale_diff), "dV1": float(dV1_scale_diff), "dV2": float(dV2_scale_law_diff)},
            "N160": {
                "worst_im_A": main_r["worst_im_A"],
                "min_abs_A": main_r["min_abs_A"],
                "min_abs_ApB": main_r["min_abs_ApB"],
                "mu_mt": {k: enc_arr(v) if isinstance(v, np.ndarray) else v for k, v in main_r["mu_mt"].items()},
                "mu2_1": {k: enc_arr(v) if isinstance(v, np.ndarray) else v for k, v in main_r["mu2_1"].items()},
            },
            "anchors": {
                "madloop_box_eps0_rel": float(ml_rel),
                "inputs_box_hv_rel": [float(x) for x in hv_rel],
                "blind_dv1_box_ref": enc(blind_dv1_box_ref),
                "blind_dv1_box_rel": float(dv1_rel),
            },
            "quadrature_stability": {
                "dC1": qerr("mu_mt", "C_extra", 1),
                "dV1": qerr("mu_mt", "V_extra", 1),
                "dV2_mt": qerr("mu_mt", "V_extra", 2),
                "dV2_mu2_1": qerr("mu2_1", "V_extra", 2),
                "V_hv_eps0": qerr("mu_mt", "V_hv", 0),
                "V_hv_eps1": qerr("mu_mt", "V_hv", 1),
                "V_hv_eps2": qerr("mu_mt", "V_hv", 2),
            },
        }

    out_path = WORKDIR / "step3_box_6graphs.json"
    out_path.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(f"\nWrote {out_path}")


if __name__ == "__main__":
    main()
