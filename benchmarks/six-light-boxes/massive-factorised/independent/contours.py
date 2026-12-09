"""Independent threshold-split triangle and semicircle box quadratures on the archived chart."""

import math
from itertools import pairwise

import numpy as np
import tensor_series as p3


def triangle_moments_root_centered(A_q, keys, kmax=4, mt_n=70, mw_n=45, R_frac=0.45):
    """Split the parameter domain at its threshold and deform a semicircle around its pole."""
    assert A_q[0][0] == 0
    A = [[float(x) for x in row] for row in A_q]
    c0 = A[2][2]
    c1 = 2 * A[1][2] - 2 * A[2][2]
    c2 = A[1][1] - 2 * A[1][2] + A[2][2]
    splits = [0.0, 1.0]
    if abs(c2) > 1e-15:
        disc = c1 * c1 - 4 * c2 * c0
        if disc >= 0:
            for sgn in (-1.0, 1.0):
                rt = (-c1 + sgn * math.sqrt(disc)) / (2 * c2)
                if 1e-12 < rt < 1.0 - 1e-12:
                    splits.append(rt)
    elif abs(c1) > 1e-15:
        rt = -c0 / c1
        if 1e-12 < rt < 1.0 - 1e-12:
            splits.append(rt)
    splits = sorted(set(splits))

    u_ts, omu_ts, w_ts = p3.tanh_sinh_01(mt_n, L=3.6)
    ts_list, omts_list, wts_list = [], [], []
    for pa, pb in pairwise(splits):
        L = pb - pa
        ts_list.append(pa + L * u_ts)
        omts_list.append((1.0 - pb) + L * omu_ts)
        wts_list.append(L * w_ts)
    T = np.concatenate(ts_list)
    OMT = np.concatenate(omts_list)
    WT = np.concatenate(wts_list)

    B_t = 2 * A[0][1] * T + 2 * A[0][2] * OMT
    A_t = A[1][1] * T * T + 2 * A[1][2] * T * OMT + A[2][2] * OMT * OMT

    # 1D rules for w segments
    sw, omsw, wsw = p3.tanh_sinh_01(mw_n, L=3.6)
    xg, wg = np.polynomial.legendre.leggauss(2 * mw_n)
    phi = 0.5 * math.pi * (xg + 1.0)
    dphi = 0.5 * math.pi * wg

    acc = {k: np.zeros(kmax + 1, dtype=complex) for k in keys}

    # Split T into A_t > 0 (root w* in (0,1)) and A_t <= 0 (no root, real w in [0,1])
    pos_idx = np.where(A_t > 0.0)[0]
    neg_idx = np.where(A_t <= 0.0)[0]

    # Case A: A_t <= 0 (purely real w in [0, 1], lin < 0 strictly -> log(-lin) - i*pi)
    if len(neg_idx) > 0:
        for i0 in range(0, len(neg_idx), 64):
            idx = neg_idx[i0 : i0 + 64]
            t = T[idx, None]
            omt = OMT[idx, None]
            wt = WT[idx, None]
            bt = B_t[idx, None]
            at = A_t[idx, None]
            W = sw[None, :]
            omW = omsw[None, :]
            ws = wsw[None, :]
            lin = at * W + bt * omW
            logD = np.log(W) + (np.log(np.abs(lin)) - 1j * math.pi)
            meas = wt * ws * W
            x0, x1, x2 = omW, W * t, W * omt
            lpow = [np.ones_like(logD)]
            for k in range(kmax):
                lpow.append(lpow[-1] * logD)
            for alpha, lam0 in keys:
                base = meas * np.exp(lam0 * logD) if lam0 != 0 else meas
                if alpha[0]:
                    base = base * (x0 ** alpha[0])
                if alpha[1]:
                    base = base * (x1 ** alpha[1])
                if alpha[2]:
                    base = base * (x2 ** alpha[2])
                for k in range(kmax + 1):
                    acc[(alpha, lam0)][k] += complex(np.sum(base * lpow[k]))

    # Case B: A_t > 0 -> exact root w* = -B_t / (A_t - B_t) in (0, 1), 1 - w* = A_t / (A_t - B_t)
    # Radius r = R_frac * min(w*, 1 - w*) > 0.
    # 3 segments:
    #   Seg 1: [0, w* - r] (real, lin < 0 => log|lin| - i*pi)
    #   Seg 2: w* - r * exp(i*phi), phi in [0, pi] (lower semicircle, Im(lin) = -r*(A-B)*sin(phi) < 0!)
    #   Seg 3: [w* + r, 1] (real, lin > 0 => log(lin) real!)
    if len(pos_idx) > 0:
        for i0 in range(0, len(pos_idx), 64):
            idx = pos_idx[i0 : i0 + 64]
            t = T[idx, None]
            omt = OMT[idx, None]
            wt = WT[idx, None]
            bt = B_t[idx, None]
            at = A_t[idx, None]
            slope = at - bt  # > 0 strictly
            wstar = -bt / slope
            om_wstar = at / slope
            rad = R_frac * np.minimum(wstar, om_wstar)

            # Seg 1: w = (wstar - rad) * s
            L1 = wstar - rad
            W1 = L1 * sw[None, :]
            omW1 = (1.0 - L1) + L1 * omsw[None, :]
            dW1 = L1 * wsw[None, :]
            # lin = slope * (W - wstar) < 0 strictly! Guard underflow W1 -> 0 cleanly:
            lin1 = slope * (W1 - wstar)
            safe_W1 = np.where(W1 > 1e-300, W1, 1.0)
            safe_lin1 = np.where(np.abs(lin1) > 1e-300, np.abs(lin1), 1.0)
            dW1 = np.where((W1 > 1e-300) & (np.abs(lin1) > 1e-300), dW1, 0.0)
            logD1 = np.log(safe_W1) + (np.log(safe_lin1) - 1j * math.pi)

            # Seg 2: w = wstar - rad * exp(i*phi)
            ephi = np.exp(1j * phi[None, :])
            W2 = wstar - rad * ephi
            omW2 = om_wstar + rad * ephi
            dW2 = (-1j * rad * ephi) * dphi[None, :]
            lin2 = -slope * rad * ephi  # EXACT! Avoids cancellation near wstar!
            # Check arg(lin2) = arg(-exp(i*phi)) = phi - pi in (-pi, 0)!
            logD2 = np.log(W2) + np.log(lin2)

            # Seg 3: w = (wstar + rad) + (om_wstar - rad) * s
            L3 = om_wstar - rad
            W3 = (wstar + rad) + L3 * sw[None, :]
            omW3 = L3 * omsw[None, :]
            dW3 = L3 * wsw[None, :]
            lin3 = slope * (rad + L3 * sw[None, :])  # > 0 strictly!
            logD3 = np.log(W3) + np.log(lin3)

            W = np.concatenate([W1.astype(complex), W2, W3.astype(complex)], axis=1)
            omW = np.concatenate([omW1.astype(complex), omW2, omW3.astype(complex)], axis=1)
            dW = np.concatenate([dW1.astype(complex), dW2, dW3.astype(complex)], axis=1)
            logD = np.concatenate([logD1, logD2, logD3], axis=1)

            meas = wt * W * dW
            x0, x1, x2 = omW, W * t, W * omt
            lpow = [np.ones_like(logD)]
            for k in range(kmax):
                lpow.append(lpow[-1] * logD)
            for alpha, lam0 in keys:
                base = meas * np.exp(lam0 * logD) if lam0 != 0 else meas
                if alpha[0]:
                    base = base * (x0 ** alpha[0])
                if alpha[1]:
                    base = base * (x1 ** alpha[1])
                if alpha[2]:
                    base = base * (x2 ** alpha[2])
                for k in range(kmax + 1):
                    acc[(alpha, lam0)][k] += complex(np.sum(base * lpow[k]))
    return acc


def box_moments_clean(A_q, keys, kmax=4, mu_n=85, mv_n=85, mz_n=64, R_semi=0.50):
    """Same universal (u, v, zeta) semicircle contour, cleanly avoiding RuntimeWarning in np.where."""
    A = [[float(x) for x in row] for row in A_q]
    s12 = -2.0 * A[0][1]
    b12 = -2.0 * A[1][2]
    b03 = -2.0 * A[0][3]
    mH2 = 2.0 - 2.0 * A[2][3]

    U1, OMU1, WU1 = p3.tanh_sinh_01(mu_n, L=3.6)
    V1, OMV1, WV1 = p3.tanh_sinh_01(mv_n, L=3.6)
    tz, omtz, wz = p3.tanh_sinh_01(mz_n, L=3.6)

    Z1 = (1.0 - R_semi) * tz
    dZ1 = (1.0 - R_semi) * wz
    xg, wg = np.polynomial.legendre.leggauss(2 * mz_n)
    phi = 0.5 * math.pi * (xg + 1.0)
    dphi = 0.5 * math.pi * wg
    Z2 = 1.0 - R_semi * np.exp(1j * phi)
    dZ2 = (-1j * R_semi * np.exp(1j * phi)) * dphi
    Z3 = (1.0 + R_semi) + omtz / tz
    dZ3 = wz / (tz * tz)

    acc = {k: np.zeros(kmax + 1, dtype=complex) for k in keys}
    a_u = s12 * U1 * OMU1
    u_col = U1[:, None]
    omu_col = OMU1[:, None]
    wu_col = WU1[:, None]

    for vv, omv, wvv in zip(V1, OMV1, WV1):
        qv = 1.0 - mH2 * vv * omv
        buv = b12 * OMU1 * vv + b03 * U1 * omv
        disc = np.sqrt(buv * buv + 4.0 * qv * a_u)
        rho_p = (buv + disc) / (2.0 * qv)
        kappa = a_u / (qv * rho_p * rho_p)
        rp = rho_p[:, None]
        kap = kappa[:, None]

        # Compute each segment cleanly without invalid real log warnings
        # Seg 1: Z1 real in (0, 1-R), P1 = qv * rp^2 * (Z1 - 1) * (Z1 + kap) < 0 strictly
        P1_abs = qv * (rp * rp) * (1.0 - Z1[None, :]) * (Z1[None, :] + kap)
        rho1 = rp * Z1[None, :]
        logD1 = (np.log(P1_abs) - 1j * math.pi) - 2.0 * np.log(1.0 + rho1)

        # Seg 2: Z2 lower semicircle, Im(P2) < 0 strictly
        P2 = qv * (rp * rp) * (Z2[None, :] - 1.0) * (Z2[None, :] + kap)
        rho2 = rp * Z2[None, :]
        logD2 = np.log(P2) - 2.0 * np.log(1.0 + rho2)

        # Seg 3: Z3 real > 1+R, P3 > 0 strictly
        P3 = qv * (rp * rp) * (Z3[None, :] - 1.0) * (Z3[None, :] + kap)
        rho3 = rp * Z3[None, :]
        logD3 = np.log(P3) - 2.0 * np.log(1.0 + rho3)

        rho = np.concatenate([rho1.astype(complex), rho2, rho3.astype(complex)], axis=1)
        dz = np.concatenate([dZ1.astype(complex), dZ2, dZ3.astype(complex)])[None, :]
        logD = np.concatenate([logD1, logD2, logD3], axis=1)

        inv1r = 1.0 / (1.0 + rho)
        meas = wvv * wu_col * (rp * dz) * rho * (inv1r**4)
        lpow = [np.ones_like(logD)]
        for k in range(kmax):
            lpow.append(lpow[-1] * logD)

        for alpha, lam0 in keys:
            a0, a1, a2, a3 = alpha
            uv_fac = (vv**a2) * (omv**a3) * (u_col**a0) * (omu_col**a1)
            tot_a = a0 + a1 + a2 + a3
            base = meas * uv_fac
            if a2 + a3:
                base = base * (rho ** (a2 + a3))
            if tot_a:
                base = base * (inv1r**tot_a)
            if lam0 != 0:
                base = base * np.exp(lam0 * logD)
            for k in range(kmax + 1):
                acc[(alpha, lam0)][k] += complex(np.sum(base * lpow[k]))
    return acc
