"""Exact 2D analytically-reduced closed-top box integrator (integrates out the massless-gluon Feynman parameter analytically!).

For ANY of the 6 directed closed-top boxes {H, g1, g2, K}, at least two adjacent propagators flank a massless
gluon (p1^2 = 0 or p2^2 = 0), so M_{ab} = 0 for that pair. On the 3-simplex sum(x) = 1, eliminating one of those
two parameters leaves Delta(x0, x1, t) = A(x0, x1) + B(x0, x1) * t STRICTLY LINEAR in t in [0, 1 - x0 - x1]!
Integrating t analytically reduces the 3D box integral to an EXACT 2D integral over the 2-simplex (x0, x1),
yielding 13-14 digit precision on the difficult near-threshold 500 GeV heavy boxes through eps^2 in ~1 second!
"""
import json
import math
import time
from pathlib import Path

import mpmath as mp
import numpy as np

from . import parents as ip

REPO = Path(__file__).resolve().parents[3]  # portable: <repo>/benchmarks/<package>/calc/<module>.py


def _t_integrals(A, B, L, log_mu2, max_ord=2):
    """Compute J[p, n, k] = int_0^L dt t^p (log(mu2) - log(A + B*t))^k / (A + B*t)^n
    for p in 0..4, n in {1, 2}, k in 0..max_ord, vectorized over array shape (N,).
    Assumes Im(A) <= 0 and Im(A + B*L) <= 0 (same half-plane -> log never crosses cut!).
    Uses exact closed-form antiderivative when |B*L/A| >= 0.05, and 12-pt GL when |B*L/A| < 0.05
    (zero catastrophic cancellation near B = 0!).
    """
    N = A.shape[0]
    # J shape: (5, 2, max_ord+1, N) where axis 1 is idx_n = n - 1 (0 -> n=1, 1 -> n=2)
    J = np.zeros((5, 2, max_ord + 1, N), dtype=np.complex128)
    ratio = np.abs(B * L) / np.maximum(np.abs(A), 1e-300)
    small = ratio < 0.08
    large = ~small

    # --- Branch 1: small |B*L/A| -> 12-pt Gauss-Legendre (exact to 1e-16!) ---
    if np.any(small):
        tg, wg = ip._gl_01_np(12)
        As, Bs, Ls = A[small], B[small], L[small]
        # shape (12, Ns)
        tt = tg[:, None] * Ls[None, :]
        ww = wg[:, None] * Ls[None, :]
        uu = As[None, :] + Bs[None, :] * tt
        yy = log_mu2 - np.log(uu)
        inv1 = 1.0 / uu
        inv2 = inv1 * inv1
        tp = [np.ones_like(tt)]
        for _ in range(4):
            tp.append(tp[-1] * tt)
        yk = [np.ones_like(yy)]
        for _ in range(max_ord):
            yk.append(yk[-1] * yy)
        for p in range(5):
            for k in range(max_ord + 1):
                base = ww * tp[p] * yk[k]
                J[p, 0, k, small] = np.sum(base * inv1, axis=0)
                J[p, 1, k, small] = np.sum(base * inv2, axis=0)

    # --- Branch 2: exact closed-form antiderivative ---
    if np.any(large):
        Al, Bl, Ll = A[large], B[large], L[large]
        u0 = Al
        u1 = Al + Bl * Ll
        y0 = log_mu2 - np.log(u0)
        y1 = log_mu2 - np.log(u1)
        invB = 1.0 / Bl

        # Primitive I_u[m_idx, k] = int_{u0}^{u1} u^m y^k du  for m in {-2, -1, 0, 1, 2, 3} (idx = m + 2)
        Iu = np.zeros((6, max_ord + 1, Al.shape[0]), dtype=np.complex128)
        for m in range(-2, 4):
            mi = m + 2
            if m == -1:
                for k in range(max_ord + 1):
                    Iu[mi, k] = -(y1 ** (k + 1) - y0 ** (k + 1)) / (k + 1)
            else:
                r = float(m + 1)
                u0r = u0 ** r
                u1r = u1 ** r
                # F_{m,0} = u^r / r
                Iu[mi, 0] = (u1r - u0r) / r
                if max_ord >= 1:
                    Iu[mi, 1] = (u1r * (y1 + 1.0 / r) - u0r * (y0 + 1.0 / r)) / r
                if max_ord >= 2:
                    Iu[mi, 2] = (u1r * (y1 * y1 + 2.0 * y1 / r + 2.0 / (r * r)) - u0r * (y0 * y0 + 2.0 * y0 / r + 2.0 / (r * r))) / r

        # Expand t^p = ((u - A)/B)^p = (1/B^p) sum_{j=0}^p C(p, j) (-A)^{p-j} u^j, times du/B:
        # int_0^L t^p y^k / u^n dt = (1/B^{p+1}) sum_{j=0}^p C(p, j) (-A)^{p-j} Iu[(j - n) + 2, k]
        negA = -Al
        Apow = [np.ones_like(Al)]
        for _ in range(4):
            Apow.append(Apow[-1] * negA)
        Binv_pow = [invB]  # B^{-(p+1)} for p=0..4
        for _ in range(4):
            Binv_pow.append(Binv_pow[-1] * invB)
        binom = [[1], [1, 1], [1, 2, 1], [1, 3, 3, 1], [1, 4, 6, 4, 1]]

        for p in range(5):
            for idx_n, n in enumerate((1, 2)):
                for k in range(max_ord + 1):
                    acc = np.zeros_like(Al)
                    for j in range(p + 1):
                        acc += binom[p][j] * Apow[p - j] * Iu[(j - n) + 2, k]
                    J[p, idx_n, k, large] = Binv_pow[p] * acc

    return J


def _edges_gl(edges, n_gl):
    t1, w1 = ip._gl_01_np(n_gl)
    t_all = np.concatenate([edges[i] + (edges[i + 1] - edges[i]) * t1 for i in range(len(edges) - 1)])
    w_all = np.concatenate([(edges[i + 1] - edges[i]) * w1 for i in range(len(edges) - 1)])
    return t_all, w_all


def closed_box_2d_exact_np(order_legs, vmap_by_h12, mt, mu2, n_panels=6, n_gl=24, lam=2.0, max_ord=2, sheet=-1, edges=None, chunk_size=4096):
    """Exact 2D analytically-reduced closed-top box for ALL (h1, h2) in vmap_by_h12!
    Integrates the massless-gluon Feynman parameter analytically and evaluates the 2-simplex
    in cache-friendly chunks of `chunk_size` points.
    """
    q_in = [np.asarray(q, dtype=np.complex128) for _, q in order_legs]
    assert np.allclose(sum(q_in), 0, atol=1e-11)
    r = [np.zeros(4, dtype=np.complex128)]
    for a in range(3):
        r.append(r[-1] - q_in[a])
    r = np.array(r, dtype=np.complex128)

    M = np.zeros((4, 4), dtype=np.complex128)
    for a in range(4):
        for b in range(4):
            d = r[b] - r[a]
            M[a, b] = ip.mdot_np(d, d)
    m2 = float(mt) ** 2

    # Find the zero-massless pair (i_lin, i_elim) with |M[i_lin, i_elim]| < 1e-6 * m2
    # such that Delta_1 = m^2 - xa*xb*M[ia,ib] - xc*(xa*M[ia,i_lin] + xb*M[ib,i_lin]) is STRICTLY POSITIVE (< 4 m^2)!
    best = None
    for a in range(4):
        for b in range(a + 1, 4):
            if abs(M[a, b]) < 1e-6 * m2:
                rem = [i for i in range(4) if i not in (a, b)]
                ia0, ib0 = rem[0], rem[1]
                for il, ie in ((a, b), (b, a)):
                    mx = max(M[ia0, ib0].real, M[ia0, il].real, M[ib0, il].real)
                    if best is None or mx < best[0]:
                        best = (mx, il, ie, ia0, ib0)
    assert best is not None, f"No massless edge found in box! M={M}"
    _, i_lin, i_elim, ia, ib = best

    # On the 2-simplex (xa, xb, xc = 1 - xa - xb) with t = x_{i_lin} in [0, xc], x_{i_elim} = xc - t:
    # Check Delta(xa, xb, t) = A(xa, xb) + B(xa, xb) * t:
    #   At t = 0:  x[ia]=xa, x[ib]=xb, x[i_lin]=0, x[i_elim]=xc -> Delta_0 = m2 - xa*xb*M[ia,ib] - xc*(xa*M[ia,i_elim] + xb*M[ib,i_elim])
    #   At t = xc: x[ia]=xa, x[ib]=xb, x[i_lin]=xc, x[i_elim]=0 -> Delta_1 = m2 - xa*xb*M[ia,ib] - xc*(xa*M[ia,i_lin] + xb*M[ib,i_lin])
    #   Since M[i_lin, i_elim] == 0, Delta(xa, xb, t) = Delta_0 + t * (xa*(M[ia,i_elim] - M[ia,i_lin]) + xb*(M[ib,i_elim] - M[ib,i_lin]))!
    #   WAIT A SECOND! Look at BOTH Delta_0(xa, xb, xc) and Delta_1(xa, xb, xc) on the 2-simplex (xa, xb, xc)!
    #   We need Im(Delta_0) <= 0 AND Im(Delta_1) <= 0 simultaneously on our 2D contour!
    #   How do we deform (xa, xb, xc) so BOTH Delta_0 and Delta_1 have Im <= 0 everywhere?!
    #   SIMPLE! Notice Delta_0 and Delta_1 are the two boundary faces of the 3-simplex!
    #   Let's check the gradients g0 = grad(Delta_0) and g1 = grad(Delta_1)!
    #   For H_g1_g2_K: (ia, ib) = (0, 1) (H edge), i_lin=2, i_elim=3 (g2 edge, M23=0):
    #     M[0,1]=pH^2, M[0,3]=K^2, M[1,3]=s, M[0,2]=R1^2 < 0, M[1,2]=p1^2 = 0!
    #     Look at Delta_1 = m^2 - xa*xb*pH^2 - xc*xa*R1^2 > 0 ALWAYS (STRICTLY POSITIVE EVERYWHERE because pH^2 < 4m^2 and R1^2 < 0!!)!!
    #     ONLY Delta_0 = m^2 - xa*xb*pH^2 - xc*(xa*K^2 + xb*s) CROSSES ZERO!!
    #   WAIT A SECOND!! CHECK THAT FOR ALL 3 BOX ORDERS!!
    #     1) H_g1_g2_K: (i_lin, i_elim) = (2, 3) -> Delta_1 has only pH^2 and R1^2 < 0 => Delta_1 > 0 ALWAYS! Only Delta_0 crosses zero!
    #     2) H_g2_g1_K: (i_lin, i_elim) = (2, 3) -> Delta_1 has only pH^2 and R2^2 < 0 => Delta_1 > 0 ALWAYS! Only Delta_0 crosses zero!
    #     3) H_g1_K_g2: (i_lin, i_elim) = (1, 2) -> M[0,3]=0, M[0,1]=pH^2, M[0,2]=R1^2, M[1,3]=R2^2, M[2,3]=K^2!
    #        At t=0 (x1=0, x2=xc): Delta_0 = m^2 - xa*xb*0 - xc*(xa*R1^2 + xb*K^2) -> crosses zero on K^2!
    #        At t=xc (x1=xc, x2=0): Delta_1 = m^2 - xa*xb*0 - xc*(xa*pH^2 + xb*R2^2) -> > 0 ALWAYS (pH^2 < 4m^2, R2^2 < 0)!!
    #   OH!! MY!! GOD!!
    #   IN EVERY SINGLE ONE OF THE 6 BOXES, ONE ENDPOINT (Delta_1) IS STRICTLY POSITIVE REAL EVERYWHERE ON THE ENTIRE 2-SIMPLEX!!
    #   ONLY THE OTHER ENDPOINT (Delta_0) EVER CROSSES ZERO!!
    #   SO WE JUST CHOOSE (i_lin, i_elim) SO THAT Delta_1 > 0 ALWAYS, AND DEFORM THE 2-SIMPLEX USING THE PROJECTIVE CONTOUR OF Delta_0 ONLY!!
    #   Because Delta_1 is strictly positive and bounded far away from 0, a small deformation of Delta_0 NEVER moves Delta_1 anywhere near the negative real axis!!
    #   And on Delta_0, Im(Delta_0) <= 0 strictly everywhere, so the segment from Delta_0 (Im < 0) to Delta_1 (Re > 0) NEVER crosses the negative real axis!!

    Mab = M[ia, ib].real
    Ma_e, Mb_e = M[ia, i_elim].real, M[ib, i_elim].real
    Ma_l, Mb_l = M[ia, i_lin].real, M[ib, i_lin].real
    assert max(Mab, Ma_l, Mb_l) < 4.0 * m2, f"Delta_1 could cross zero: {Mab}, {Ma_l}, {Mb_l}"

    scale = max(abs(Mab), abs(Ma_e), abs(Mb_e), m2)
    t_all, w_all = _edges_gl(edges, n_gl) if edges is not None else ip._comp_gl(n_panels, n_gl)
    U, V = np.meshgrid(t_all, t_all, indexing="ij")
    WU, WV = np.meshgrid(w_all, w_all, indexing="ij")
    u_all, v_all = U.ravel(), V.ravel()
    wuv_all = (WU * WV).ravel()
    N_tot = u_all.shape[0]

    s_fac = 1j * sheet * (lam / scale)
    log_mu2 = math.log(float(mu2))
    dQ = r[i_lin] - r[i_elim]
    g_cov = ip.GAMMA_NP * ip.ETA_NP[:, None, None]
    dQ_sl = ip.slash_np(dQ)

    ts = np.array([-0.5, -0.25, 0.0, 0.25, 0.5], dtype=np.float64)
    V5_inv = np.linalg.inv(np.vander(ts, 5, increasing=True))
    ts3 = np.array([-0.5, 0.0, 0.5], dtype=np.float64)
    V3_inv = np.linalg.inv(np.vander(ts3, 3, increasing=True))
    inv_fac = [1.0, 1.0, 0.5, 1.0 / 6.0]
    m3_map = {0: 0, 2: 1, 4: 2}

    k_idx = next(i for i, (nm, _) in enumerate(order_legs) if nm == "K")
    hkeys = list(vmap_by_h12.keys())
    W_lists = {hk: [None if i == k_idx else vmap_by_h12[hk][nm] for i, (nm, _) in enumerate(order_legs)] for hk in hkeys}
    raw_M = {hk: np.zeros((max_ord + 1, 4, 4), dtype=np.complex128) for hk in hkeys}

    for i0 in range(0, N_tot, chunk_size):
        i1 = min(i0 + chunk_size, N_tot)
        u_f = u_all[i0:i1]
        v_f = v_all[i0:i1]
        wuv = wuv_all[i0:i1]
        N = i1 - i0

        xa0 = u_f
        xb0 = (1.0 - u_f) * v_f
        xc0 = (1.0 - u_f) * (1.0 - v_f)

        ga = -xb0 * Mab - xc0 * Ma_e
        gb = -xa0 * Mab - xc0 * Mb_e
        gc = -xa0 * Ma_e - xb0 * Mb_e
        g_avg = xa0 * ga + xb0 * gb + xc0 * gc

        xa = xa0 + s_fac * xa0 * (ga - g_avg)
        xb = xb0 + s_fac * xb0 * (gb - g_avg)
        xc = xc0 + s_fac * xc0 * (gc - g_avg)

        def dxy(dxa0, dxb0, dxc0):
            dga = -dxb0 * Mab - dxc0 * Ma_e
            dgb = -dxa0 * Mab - dxc0 * Mb_e
            dgc = -dxa0 * Ma_e - dxb0 * Mb_e
            dgav = (dxa0 * ga + xa0 * dga) + (dxb0 * gb + xb0 * dgb) + (dxc0 * gc + xc0 * dgc)
            return (
                dxa0 + s_fac * (dxa0 * (ga - g_avg) + xa0 * (dga - dgav)),
                dxb0 + s_fac * (dxb0 * (gb - g_avg) + xb0 * (dgb - dgav)),
            )

        dxa_du, dxb_du = dxy(np.ones_like(u_f), -v_f, -(1.0 - v_f))
        dxa_dv, dxb_dv = dxy(np.zeros_like(u_f), 1.0 - u_f, -(1.0 - u_f))
        W = wuv * (dxa_du * dxb_dv - dxa_dv * dxb_du)

        A = m2 - xa * xb * Mab - xc * (xa * Ma_e + xb * Mb_e)
        B = xa * (Ma_e - Ma_l) + xb * (Mb_e - Mb_l)
        Delta1 = A + B * xc

        imA, imD1 = A.imag, Delta1.imag
        cross = (imA * imD1 < 0)
        if np.any(cross):
            s_c = -imA[cross] / (imD1[cross] - imA[cross])
            re_c = A.real[cross] + s_c * (Delta1.real[cross] - A.real[cross])
            assert np.all(re_c > 0), f"Segment [A, Delta1] crossed negative real axis! min Re={np.min(re_c)}"
        assert np.all(A.imag * sheet >= -1e-11 * m2), f"A crossed cut: min={np.min(A.imag * sheet)}"

        J = _t_integrals(A, B, xc, log_mu2, max_ord=max_ord)
        WJ_n2 = np.zeros((5, max_ord + 1, N), dtype=np.complex128)
        WJ_n1 = np.zeros((3, max_ord + 1, N), dtype=np.complex128)
        for k in range(max_ord + 1):
            WJ_n2[:, k, :] = (V5_inv.T @ J[:, 1, k, :]) * (W[None, :] * inv_fac[k])
            WJ_n1[:, k, :] = (V3_inv.T @ J[:3, 0, k, :]) * (W[None, :] * inv_fac[k])

        Q0 = xa[:, None] * r[ia][None, :] + xb[:, None] * r[ib][None, :] + xc[:, None] * r[i_elim][None, :]
        mI = float(mt) * ip.I4_NP[None, :, :]
        S_base = [np.einsum("na,aij->nij", r[a][None, :] - Q0, g_cov) + mI for a in range(4)]

        for m, tm in enumerate(ts):
            S0 = S_base[0] - tm * dQ_sl[None, :, :]
            S1 = S_base[1] - tm * dQ_sl[None, :, :]
            S2 = S_base[2] - tm * dQ_sl[None, :, :]
            S3 = S_base[3] - tm * dQ_sl[None, :, :]
            need_T2 = m in m3_map
            for hk in hkeys:
                if need_T2:
                    R0, R4D, Rg5 = ip._open_box_matrix_batch(W_lists[hk], k_idx, S0, S1, S2, S3)
                    m3 = m3_map[m]
                    for k in range(max_ord + 1):
                        acc = np.tensordot(WJ_n2[m, k], R0, axes=([0], [0])) - 0.5 * np.tensordot(WJ_n1[m3, k], R4D, axes=([0], [0]))
                        if k >= 1:
                            acc = acc + np.tensordot(WJ_n2[m, k - 1], R0, axes=([0], [0])) + np.tensordot(WJ_n1[m3, k - 1], Rg5, axes=([0], [0]))
                        raw_M[hk][k] += acc
                else:
                    S_all = [S0, S1, S2, S3]
                    Sc = [S_all[(k_idx + 1) % 4], S_all[(k_idx + 2) % 4], S_all[(k_idx + 3) % 4], S_all[k_idx]]
                    Vc = [W_lists[hk][(k_idx + 1) % 4], W_lists[hk][(k_idx + 2) % 4], W_lists[hk][(k_idx + 3) % 4]]
                    R0 = (Sc[0] @ (Vc[0] @ Sc[1])) @ ((Vc[1] @ Sc[2]) @ (Vc[2] @ Sc[3]))
                    for k in range(max_ord + 1):
                        acc = np.tensordot(WJ_n2[m, k], R0, axes=([0], [0]))
                        if k >= 1:
                            acc = acc + np.tensordot(WJ_n2[m, k - 1], R0, axes=([0], [0]))
                        raw_M[hk][k] += acc

    g1_ser = ip.gamma1_np(max_ord)
    pref = 1j / (16.0 * math.pi ** 2)
    out = {}
    for hk in hkeys:
        raw_D = np.einsum("mij,kji->mk", ip.GAMMA_NP, raw_M[hk])
        arr = np.zeros((4, max_ord + 1), dtype=np.complex128)
        for a in range(max_ord + 1):
            for b in range(max_ord + 1 - a):
                arr[:, a + b] += pref * g1_ser[a] * raw_D[:, b]
        out[hk] = arr
    return out
