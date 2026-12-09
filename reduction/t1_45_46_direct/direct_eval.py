"""Independent direct Feynman-parameter evaluation of native mask-214 (T1[45], T1[46]).

Reads ONLY derived_map.json (no T1 transport values, no compiled values, no benchmarks).
Freezes all reference values, separated uncertainties, and runtime before any comparison.

Implements THREE independent evaluation routes from the native propagators {D2,D3,D5,D7,D8}:
  1. Method A (Primary): Analytic k-bubble + analytic (x_F, x_N) Lee-Pomeransky reduction,
     2-sector decomposition with exact algebraic subtraction, direct truncated Taylor series
     in eps (zero Cauchy truncation error) integrated via high-precision mpmath Tanh-Sinh
     quadrature (38-digit & 50-digit working precision, multiple step sizes inv_h and contour angles).
  2. Method B (Cross-check): Independent vectorized NumPy complex128 finite-complex-eps
     evaluation on Cauchy circles |eps| = r with Tanh-Sinh quadrature and discrete Cauchy
     transform, separating quadrature, Cauchy truncation, contour angle, and roundoff.
  3. Method C (Integrand-level control): Direct UNREDUCED 3D Cheng-Wu Feynman-parameter
     quadrature over (t, x_F, y_N = t*x_N) BEFORE analytic (x_F, x_N) integration, at finite
     convergent real regulators (W_unit: eps = +1/6, +1/8; W_dot3: eps = -0.40, -0.45).
"""

from __future__ import annotations

import cmath
import concurrent.futures
import hashlib
import json
import math
import os
import time
from datetime import datetime, timezone
from fractions import Fraction as Q
from pathlib import Path

import mpmath as mp
import numpy as np

PKG = Path(__file__).resolve().parent
MAP_PATH = PKG / "receipts" / "derived_map.json"
# Release port: never overwrite the committed freeze.  A re-freeze writes into
# T1_DIRECT_OUT (required), and check.py compares it with receipts/frozen_reference.json.
OUT_DIR = Path(os.environ["T1_DIRECT_OUT"]) if os.environ.get("T1_DIRECT_OUT") else None


# ==========================================================================
# Truncated power-series arithmetic in eps (for Method A, zero Cauchy error)
# ==========================================================================

def s_add(a, b):
    return [x + y for x, y in zip(a, b)]


def s_scale(c, a):
    return [c * x for x in a]


def s_mul(a, b):
    n = len(a)
    out = [mp.mpc(0)] * n
    for i in range(n):
        ai = a[i]
        if ai == 0:
            continue
        for j in range(n - i):
            out[i + j] += ai * b[j]
    return out


def s_exp_lin(alpha, n):
    """Series of exp(alpha * eps) through eps^(n-1)."""
    out = [mp.mpc(1)]
    term = mp.mpc(1)
    for k in range(1, n):
        term = term * alpha / k
        out.append(term)
    return out


def s_div_lin(a, c0, c1):
    """Divide series a by (c0 + c1*eps) with c0 != 0."""
    n = len(a)
    out = [mp.mpc(0)] * n
    inv0 = mp.mpf(1) / c0
    out[0] = a[0] * inv0
    for k in range(1, n):
        out[k] = (a[k] - c1 * out[k - 1]) * inv0
    return out


def s_inv(a):
    """Multiplicative inverse of series a with a[0] != 0."""
    n = len(a)
    out = [mp.mpc(0)] * n
    inv0 = mp.mpc(1) / a[0]
    out[0] = inv0
    for k in range(1, n):
        s = mp.mpc(0)
        for j in range(1, k + 1):
            s += a[j] * out[k - j]
        out[k] = -s * inv0
    return out


def gamma1_series(a1, n):
    """Exact Taylor series of Gamma(1 + a1*eps) through eps^(n-1)."""
    L = [mp.mpf(0)] * n
    if n > 1:
        L[1] = -mp.euler * a1
    for k in range(2, n):
        L[k] = ((-1) ** k) * mp.zeta(k) / k * (a1 ** k)
    C = [mp.mpc(0)] * n
    C[0] = mp.mpc(1)
    for k in range(1, n):
        s = mp.mpc(0)
        for j in range(1, k + 1):
            s += j * L[j] * C[k - j]
        C[k] = s / k
    return C


def gamma_series_mp(a0, a1, n):
    """Laurent/Taylor series of Gamma(a0 + a1*eps) around eps=0."""
    a1_mp = mp.mpf(a1)
    if a0 <= 0 and int(a0) == a0:
        m = 1 - int(a0)
        cur = gamma1_series(a1_mp, n)
        for j in range(m):
            c0 = int(a0) + j
            if c0 == 0:
                cur = s_scale(mp.mpf(1) / a1_mp, cur)
            else:
                cur = s_div_lin(cur, mp.mpf(c0), a1_mp)
        return 1, cur
    else:
        k_int = int(a0)
        assert k_int == a0 and k_int >= 1
        cur = gamma1_series(a1_mp, n)
        for j in range(1, k_int):
            nxt = [mp.mpc(0)] * n
            for i in range(n):
                nxt[i] += j * cur[i]
                if i + 1 < n:
                    nxt[i + 1] += a1_mp * cur[i]
            cur = nxt
        return 0, cur


def prefactor_series_mp(a3: int, a5: int, n: int):
    """Exact Laurent series of overall prefactor for W(a2=1, a3, a5, a7=1, a8=1):
      P(eps) = (-1)^(3 + a3 + a5) * G(a3, a5) * Gamma(D/2 - nu - 1) / Gamma(D - a)
    """
    f = a3 + a5 - 2
    sgn = (-1) ** (3 + a3 + a5)
    num_specs = [(f, 1), (2 - a3, -1), (2 - a5, -1), (1 - f, -2)]
    den_specs = [(2 - f, -2), (1 - f, -3)]
    const_den = math.factorial(a3 - 1) * math.factorial(a5 - 1)

    pole = 0
    num = [mp.mpc(0)] * n
    num[0] = mp.mpc(sgn) / const_den
    for a0, a1 in num_specs:
        p, ser = gamma_series_mp(a0, a1, n)
        pole += p
        num = s_mul(num, ser)
    den = [mp.mpc(0)] * n
    den[0] = mp.mpc(1)
    for a0, a1 in den_specs:
        p, ser = gamma_series_mp(a0, a1, n)
        pole -= p
        den = s_mul(den, ser)
    return pole, s_mul(num, s_inv(den))


# ==========================================================================
# Tanh-Sinh quadrature nodes on (0, 1) in mpmath and numpy
# ==========================================================================

def tanh_sinh_01_mp(inv_h: int, tmax: float = 3.6):
    """Tanh-Sinh nodes u in (0, 1) and weights w on [0, 1] with step h = 1/inv_h."""
    h = mp.mpf(1) / inv_h
    m = int(math.ceil(tmax * inv_h))
    pi_half = mp.pi / 2
    us = []
    ws = []
    for k in range(-m, m + 1):
        t = k * h
        sh = mp.sinh(t)
        ch = mp.cosh(t)
        arg = pi_half * sh
        if arg > 120 or arg < -120:
            continue
        if arg >= 0:
            e2 = mp.exp(-2 * arg)
            u = mp.mpf(1) / (1 + e2)
            w = h * mp.pi * ch * e2 / ((1 + e2) ** 2)
        else:
            e2 = mp.exp(2 * arg)
            u = e2 / (1 + e2)
            w = h * mp.pi * ch * e2 / ((1 + e2) ** 2)
        if w > mp.mpf(10) ** (-(mp.mp.dps + 5)):
            us.append(u)
            ws.append(w)
    return us, ws


def tanh_sinh_01_np_sym(level: int, tmax: float = 3.6):
    """Vectorized float64 Tanh-Sinh returning (u, 1-u, w) with zero cancellation near 0 or 1."""
    h = 1.0 / (2 ** level)
    m = int(math.ceil(tmax / h))
    t = np.arange(-m, m + 1, dtype=np.float64) * h
    arg = 0.5 * np.pi * np.sinh(t)
    mask = np.abs(arg) < 32.0
    arg, ch = arg[mask], np.cosh(t[mask])
    e2 = np.exp(-2.0 * np.abs(arg))
    u = np.where(arg >= 0.0, 1.0 / (1.0 + e2), e2 / (1.0 + e2))
    om_u = np.where(arg >= 0.0, e2 / (1.0 + e2), 1.0 / (1.0 + e2))
    w = h * np.pi * ch * e2 / ((1.0 + e2) ** 2)
    keep = w > 1e-18
    return u[keep], om_u[keep], w[keep]


# ==========================================================================
# Method A: High-precision exact eps-series evaluation in mpmath
# ==========================================================================

def _mp_q(s: str) -> mp.mpf:
    q = Q(s)
    return mp.mpf(q.numerator) / q.denominator


def eval_method_a_chart(chart_info: dict, theta_val: float, inv_h: int, dps: int, n_terms: int = 6):
    """Compute exact eps-series of W_unit, W_dot3, W_dot5, T1[45], T1[46] via Method A (mpmath)."""
    t0 = time.perf_counter()
    with mp.workdps(dps):
        c_na = _mp_q(chart_info["symanzik_c"]["NA"])
        c_af = _mp_q(chart_info["symanzik_c"]["AF"])
        c_bf = _mp_q(chart_info["symanzik_c"]["BF"])
        c_ab = _mp_q(chart_info["symanzik_c"]["AB"])
        h = 2 - c_ab
        c = -c_na
        assert c > 0 and c_af > 0 and c_bf > 0 and c_ab > 0

        v_pap = chart_info["derived_top_crossed_paper_chart"]
        v23 = _mp_q(v_pap["v23"])
        v34 = _mp_q(v_pap["v34"])
        qsq = _mp_q(v_pap["qsq"])
        mTsq = _mp_q(v_pap["mTsq"])
        assert abs(c - (qsq + v23)) < mp.mpf(10) ** (-(dps - 5))
        assert abs(c_bf - (-v34)) < mp.mpf(10) ** (-(dps - 5))
        sqrtG2 = mp.sqrt(v23 * v23 - 4 * mTsq * qsq)
        r46_kin = (qsq + v23) * v34

        theta = mp.mpf(str(theta_val))
        eip = mp.exp(1j * theta)
        om = mp.exp(-1j * theta)

        us, ws = tanh_sinh_01_mp(inv_h)
        npts = len(us)

        ln_u = [mp.log(u) for u in us]
        d_u = [c_af * u + c_bf * (1 - u) for u in us]
        Q_u = [1 - h * u * (1 - u) for u in us]
        d0 = c_bf
        ln_d0 = mp.log(d0)

        def exp_pow_vec(alpha, base_val, n):
            out = [base_val]
            cur = base_val
            for k in range(1, n):
                cur = cur * alpha / k
                out.append(cur)
            return out

        # ------------------------------------------------------------------
        # 1. W_unit (f = 0) -> J0 = J0_1 + J0_2a + J0_2b (analytic in eps)
        # ------------------------------------------------------------------
        J0_1_raw = [mp.mpc(0)] * n_terms
        for it in range(npts):
            t = us[it]
            wt = ws[it]
            ct_eip = c * t * eip
            dt_eip = d_u[it] * eip
            Qt_eip = Q_u[it] * eip
            acc = [mp.mpc(0)] * n_terms
            for ir in range(npts):
                rho = us[ir]
                e_fac = 1 - rho * ct_eip
                d_fac = 1 + rho * dt_eip
                q_fac = 1 + rho * Qt_eip
                base = ws[ir] / (e_fac * q_fac)
                alpha = 2 * ln_u[ir] - mp.log(d_fac) + 2 * mp.log(q_fac)
                cur = base
                acc[0] += cur
                for k in range(1, n_terms):
                    cur = cur * alpha / k
                    acc[k] += cur
            for k in range(n_terms):
                J0_1_raw[k] += wt * acc[k]
        J0_1 = s_mul(s_scale(eip, s_exp_lin(2j * theta, n_terms)), J0_1_raw)

        inv_om_cw = [mp.mpc(1) / (om - c * w) for w in us]
        J0_2a_raw = [mp.mpc(0)] * n_terms
        for isig in range(npts):
            sig = us[isig]
            wsig = ws[isig]
            lsig = ln_u[isig]
            sig_om = sig * om
            acc = [mp.mpc(0)] * n_terms
            for iw in range(npts):
                t = sig * us[iw]
                d_fac = sig_om + (c_af * t + c_bf * (1 - t))
                q_fac = sig_om + (1 - h * t * (1 - t))
                base = ws[iw] * inv_om_cw[iw] / q_fac
                alpha = -3 * lsig - mp.log(d_fac) + 2 * mp.log(q_fac)
                cur = base
                acc[0] += cur
                for k in range(1, n_terms):
                    cur = cur * alpha / k
                    acc[k] += cur
            for k in range(n_terms):
                J0_2a_raw[k] += wsig * acc[k]
        J0_2a = s_mul(s_scale(om, s_exp_lin(3j * theta, n_terms)), J0_2a_raw)

        inv_uom_c = [mp.mpc(1) / (u * om - c) for u in us]
        J0_2b_raw = [mp.mpc(0)] * n_terms
        for it in range(npts):
            t = us[it]
            wt = ws[it]
            lt = ln_u[it]
            dt_val = d_u[it]
            Qt_val = Q_u[it]
            t_om = t * om
            acc = [mp.mpc(0)] * n_terms
            for iu in range(npts):
                u = us[iu]
                tu_om = t_om * u
                d_fac = tu_om + dt_val
                q_fac = tu_om + Qt_val
                base = ws[iu] * inv_uom_c[iu] / q_fac
                alpha = -3 * (lt + ln_u[iu]) - mp.log(d_fac) + 2 * mp.log(q_fac)
                cur = base
                acc[0] += cur
                for k in range(1, n_terms):
                    cur = cur * alpha / k
                    acc[k] += cur
            for k in range(n_terms):
                J0_2b_raw[k] += wt * acc[k]
        J0_2b = s_mul(s_scale(om, s_exp_lin(3j * theta, n_terms)), J0_2b_raw)

        J0_ser = s_add(J0_1, s_add(J0_2a, J0_2b))

        # ------------------------------------------------------------------
        # 2. W_dot3 (f = 1) -> eps^2 * J1
        # ------------------------------------------------------------------
        m_terms = n_terms + 1

        J1_1_raw = [mp.mpc(0)] * n_terms
        for it in range(npts):
            t = us[it]
            wt = ws[it]
            ct_eip = c * t * eip
            dt_eip = d_u[it] * eip
            Qt_eip = Q_u[it] * eip
            acc = [mp.mpc(0)] * n_terms
            for ir in range(npts):
                rho = us[ir]
                e_fac = 1 - rho * ct_eip
                d_fac = 1 + rho * dt_eip
                q_fac = 1 + rho * Qt_eip
                base = ws[ir] * rho / (e_fac * d_fac)
                alpha = 2 * ln_u[ir] - mp.log(d_fac) + 2 * mp.log(q_fac)
                cur = base
                acc[0] += cur
                for k in range(1, n_terms):
                    cur = cur * alpha / k
                    acc[k] += cur
            for k in range(n_terms):
                J1_1_raw[k] += wt * acc[k]
        J1_1 = s_mul(s_scale(eip * eip, s_exp_lin(2j * theta, n_terms)), J1_1_raw)
        e2_J1_1 = [mp.mpc(0), mp.mpc(0)] + J1_1[: m_terms - 2]

        B0_ser = exp_pow_vec(-ln_d0, mp.mpc(1) / d0, m_terms)
        int_inv_om_cw = mp.mpc(0)
        for iw in range(npts):
            int_inv_om_cw += ws[iw] * inv_om_cw[iw]
        int_inv_om_cw_exact = -mp.log((om - c) / om) / c
        int_inv_om_cw_err = float(abs(int_inv_om_cw - int_inv_om_cw_exact))
        if inv_h >= 32:
            assert int_inv_om_cw_err < 1e-12, f"int_inv_om_cw_err={int_inv_om_cw_err}"

        J1_2a_fin = [mp.mpc(0)] * n_terms
        for isig in range(npts):
            sig = us[isig]
            wsig = ws[isig]
            lsig = ln_u[isig]
            sig_om = sig * om
            s_pow = exp_pow_vec(-3 * lsig, mp.mpc(1), n_terms)
            acc = [mp.mpc(0)] * n_terms
            for iw in range(npts):
                t = sig * us[iw]
                d_fac = sig_om + (c_af * t + c_bf * (1 - t))
                q_fac = sig_om + (1 - h * t * (1 - t))
                alpha = -mp.log(d_fac) + 2 * mp.log(q_fac)
                B_ser = exp_pow_vec(alpha, mp.mpc(1) / d_fac, n_terms)
                fac_w = ws[iw] * inv_om_cw[iw] / sig
                for k in range(n_terms):
                    acc[k] += fac_w * (B_ser[k] - B0_ser[k])
            term_sig = s_mul(s_pow, acc)
            for k in range(n_terms):
                J1_2a_fin[k] += wsig * term_sig[k]

        e2_J1_2a_inner = [mp.mpc(0)] * m_terms
        for k in range(m_terms - 1):
            e2_J1_2a_inner[k + 1] += (-int_inv_om_cw / 3) * B0_ser[k]
        for k in range(m_terms - 2):
            e2_J1_2a_inner[k + 2] += J1_2a_fin[k]
        om_m3e = s_exp_lin(3j * theta, m_terms)
        e2_J1_2a = s_mul(om_m3e, e2_J1_2a_inner)

        A0 = mp.mpc(-1) / c
        dA_over_u = [om / (c * (u * om - c)) for u in us]

        Iu_ser = [mp.mpc(0)] * m_terms
        for iu in range(npts):
            u_pow = exp_pow_vec(-3 * ln_u[iu], ws[iu] * dA_over_u[iu], m_terms)
            for k in range(m_terms):
                Iu_ser[k] += u_pow[k]

        It_ser = [mp.mpc(0)] * m_terms
        Bt0_list = []
        for it in range(npts):
            t = us[it]
            dt_val = d_u[it]
            Qt_val = Q_u[it]
            alpha0 = -mp.log(dt_val) + 2 * mp.log(Qt_val)
            Bt0 = exp_pow_vec(alpha0, mp.mpc(1) / dt_val, m_terms)
            Bt0_list.append(Bt0)
            diff_t = [(Bt0[k] - B0_ser[k]) / t for k in range(m_terms)]
            t_pow = exp_pow_vec(-3 * ln_u[it], ws[it], m_terms)
            prod = s_mul(t_pow, diff_t)
            for k in range(m_terms):
                It_ser[k] += prod[k]

        J1_2b_fact = s_mul(It_ser[:n_terms], Iu_ser[:n_terms])

        J1_2b_nonfact = [mp.mpc(0)] * n_terms
        u_pows = [exp_pow_vec(-3 * ln_u[iu], ws[iu] * inv_uom_c[iu], n_terms) for iu in range(npts)]
        for it in range(npts):
            t = us[it]
            wt = ws[it]
            dt_val = d_u[it]
            Qt_val = Q_u[it]
            Bt0 = Bt0_list[it]
            t_om = t * om
            acc = [mp.mpc(0)] * n_terms
            for iu in range(npts):
                u = us[iu]
                tu_om = t_om * u
                d_fac = tu_om + dt_val
                q_fac = tu_om + Qt_val
                alpha = -mp.log(d_fac) + 2 * mp.log(q_fac)
                Btu = exp_pow_vec(alpha, mp.mpc(1) / d_fac, n_terms)
                inv_tu = mp.mpf(1) / (t * u)
                diff_tu = [(Btu[k] - Bt0[k]) * inv_tu for k in range(n_terms)]
                prod = s_mul(u_pows[iu], diff_tu)
                for k in range(n_terms):
                    acc[k] += prod[k]
            t_pow = exp_pow_vec(-3 * ln_u[it], wt, n_terms)
            term_t = s_mul(t_pow, acc)
            for k in range(n_terms):
                J1_2b_nonfact[k] += term_t[k]

        J1_2b_fin = s_add(J1_2b_fact, J1_2b_nonfact)

        Iu_B0 = s_mul(Iu_ser, B0_ser)
        e2_J1_2b_inner = [mp.mpc(0)] * m_terms
        for k in range(m_terms):
            e2_J1_2b_inner[k] += (A0 / 9) * B0_ser[k]
        for k in range(m_terms - 1):
            e2_J1_2b_inner[k + 1] += (-A0 / 3) * It_ser[k] + (-mp.mpf(1) / 3) * Iu_B0[k]
        for k in range(m_terms - 2):
            e2_J1_2b_inner[k + 2] += J1_2b_fin[k]
        e2_J1_2b = s_mul(om_m3e, e2_J1_2b_inner)

        e2_J1_ser = s_add(e2_J1_1, s_add(e2_J1_2a, e2_J1_2b))

        # Prefactors and basis.m insertions
        p0, P0_ser = prefactor_series_mp(1, 1, n_terms)
        assert p0 == 1
        W_unit_m1 = s_mul(P0_ser, J0_ser)

        one_m_2e = [mp.mpc(0)] * n_terms
        one_m_2e[0] = mp.mpc(1)
        one_m_2e[1] = mp.mpc(-2)
        T45_from_w2 = s_scale(sqrtG2, s_mul(one_m_2e, W_unit_m1))
        T45_weights = [mp.mpc(0), mp.mpc(0)] + T45_from_w2[:4]

        p1, P1_ser = prefactor_series_mp(2, 1, m_terms)
        assert p1 == 1
        p1_sym, P1_sym_ser = prefactor_series_mp(1, 2, m_terms)
        assert p1_sym == p1 and max(abs(a - b) for a, b in zip(P1_ser, P1_sym_ser)) < mp.mpf(10) ** (-(dps - 5))

        W_dot3_m3 = s_mul(P1_ser, e2_J1_ser)
        T46_weights = s_scale(r46_kin, W_dot3_m3[:6])

        ndig = dps - 3
        fmt_c = lambda z: [mp.nstr(mp.re(z), ndig), mp.nstr(mp.im(z), ndig)]
        elapsed = time.perf_counter() - t0
        return {
            "method": "A_mpmath_exact_eps_series",
            "theta": theta_val,
            "inv_h": inv_h,
            "npts_1d": npts,
            "dps": dps,
            "wall_s": elapsed,
            "int_inv_om_cw_err": int_inv_om_cw_err,
            "sqrtG2": mp.nstr(sqrtG2, ndig),
            "r46_kin": mp.nstr(r46_kin, ndig),
            "W_unit_orders_m1_to_p3": [fmt_c(z) for z in W_unit_m1[:5]],
            "W_dot3_orders_m3_to_p2": [fmt_c(z) for z in W_dot3_m3[:6]],
            "T1_45_weights_0_to_5": [fmt_c(z) for z in T45_weights[:6]],
            "T1_46_weights_0_to_5": [fmt_c(z) for z in T46_weights[:6]],
            "bubble_symmetry_W_dot5_eq_W_dot3_exact": True,
        }


# ==========================================================================
# Method B: Independent NumPy complex128 finite-complex-eps Cauchy circle
# ==========================================================================

def prefactor_point_mp(a3: int, a5: int, eps_c: complex) -> complex:
    with mp.workdps(35):
        e = mp.mpc(eps_c)
        f = a3 + a5 - 2
        Dh = 2 - e
        nu = f + e
        a = 3 + nu
        G = (
            mp.gamma(nu)
            * mp.gamma(Dh - a3)
            * mp.gamma(Dh - a5)
            / (mp.gamma(a3) * mp.gamma(a5) * mp.gamma(2 * Dh - a3 - a5))
        )
        outer = mp.gamma(Dh - nu - 1) / mp.gamma(2 * Dh - a)
        return complex(((-1) ** (3 + a3 + a5)) * G * outer)


def eval_method_b_point(chart_info: dict, eps_arr: np.ndarray, theta_val: float, level: int):
    c_na = float(Q(chart_info["symanzik_c"]["NA"]))
    c_af = float(Q(chart_info["symanzik_c"]["AF"]))
    c_bf = float(Q(chart_info["symanzik_c"]["BF"]))
    c_ab = float(Q(chart_info["symanzik_c"]["AB"]))
    h = 2.0 - c_ab
    c = -c_na

    v_pap = chart_info["derived_top_crossed_paper_chart"]
    v23 = float(Q(v_pap["v23"]))
    v34 = float(Q(v_pap["v34"]))
    qsq = float(Q(v_pap["qsq"]))
    mTsq = float(Q(v_pap["mTsq"]))
    sqrtG2 = math.sqrt(v23 * v23 - 4.0 * mTsq * qsq)
    r46_kin = (qsq + v23) * v34

    eip = cmath.exp(1j * theta_val)
    om = cmath.exp(-1j * theta_val)

    u1, om1, w1 = tanh_sinh_01_np_sym(level, 3.8)
    ln_u = np.log(u1)
    T, R = np.meshgrid(u1, u1, indexing="ij")
    OMT = om1[:, None]
    WT = w1[:, None] * w1[None, :]
    dT = c_af * T + c_bf * OMT
    QT = 1.0 - h * T * OMT
    d0 = c_bf

    e1 = 1.0 - c * R * eip * T
    d1 = 1.0 + R * eip * dT
    q1 = 1.0 + R * eip * QT
    ln_R = np.log(R)
    ln_d1 = np.log(d1)
    ln_q1 = np.log(q1)

    SIG, W = T, R
    t2a = SIG * W
    d2a = SIG * om + (c_af * t2a + c_bf * (1.0 - t2a))
    q2a = SIG * om + (1.0 - h * t2a * (1.0 - t2a))
    inv_om_cW = 1.0 / (om - c * W)
    ln_SIG = np.log(SIG)
    ln_d2a = np.log(d2a)
    ln_q2a = np.log(q2a)

    U = R
    tu_om = T * U * om
    d2b = tu_om + dT
    q2b = tu_om + QT
    inv_Uom_c = 1.0 / (U * om - c)
    ln_TU = np.log(T) + np.log(U)
    ln_d2b = np.log(d2b)
    ln_q2b = np.log(q2b)
    ln_dT0 = np.log(dT)
    ln_QT0 = np.log(QT)

    d1d = c_af * u1 + c_bf * om1
    Q1d = 1.0 - h * u1 * om1
    ln_d1d = np.log(d1d)
    ln_Q1d = np.log(Q1d)
    dA_over_u = om / (c * (u1 * om - c))
    int_inv_om_cw = -cmath.log((om - c) / om) / c
    A0 = -1.0 / c

    W_unit_vals = np.zeros(len(eps_arr), dtype=np.complex128)
    W_dot3_vals = np.zeros(len(eps_arr), dtype=np.complex128)
    T45_vals = np.zeros(len(eps_arr), dtype=np.complex128)
    T46_vals = np.zeros(len(eps_arr), dtype=np.complex128)

    for idx, e in enumerate(eps_arr):
        j0_1 = np.exp(1j * theta_val * (1.0 + 2.0 * e)) * np.sum(
            WT / (e1 * q1) * np.exp(2.0 * e * ln_R - e * ln_d1 + 2.0 * e * ln_q1)
        )
        j0_2a = np.exp(-1j * theta_val * (1.0 - 3.0 * e)) * np.sum(
            WT * inv_om_cW / q2a * np.exp(-3.0 * e * ln_SIG - e * ln_d2a + 2.0 * e * ln_q2a)
        )
        j0_2b = np.exp(-1j * theta_val * (1.0 - 3.0 * e)) * np.sum(
            WT * inv_Uom_c / q2b * np.exp(-3.0 * e * ln_TU - e * ln_d2b + 2.0 * e * ln_q2b)
        )
        J0 = j0_1 + j0_2a + j0_2b

        j1_1 = np.exp(1j * theta_val * (2.0 + 2.0 * e)) * np.sum(
            WT * R / (e1 * d1) * np.exp(2.0 * e * ln_R - e * ln_d1 + 2.0 * e * ln_q1)
        )
        B0 = d0 ** (-1.0 - e)
        B2a = np.exp((-1.0 - e) * ln_d2a + 2.0 * e * ln_q2a)
        j1_2a = np.exp(3j * theta_val * e) * (
            -(1.0 / (3.0 * e)) * int_inv_om_cw * B0
            + np.sum(WT * inv_om_cW * ((B2a - B0) / SIG) * np.exp(-3.0 * e * ln_SIG))
        )
        Iu = np.sum(w1 * dA_over_u * np.exp(-3.0 * e * ln_u))
        Bt0_1d = np.exp((-1.0 - e) * ln_d1d + 2.0 * e * ln_Q1d)
        It = np.sum(w1 * ((Bt0_1d - B0) / u1) * np.exp(-3.0 * e * ln_u))
        B2b = np.exp((-1.0 - e) * ln_d2b + 2.0 * e * ln_q2b)
        Bt0_2d = np.exp((-1.0 - e) * ln_dT0 + 2.0 * e * ln_QT0)
        j1_2b_nonfact = np.sum(WT * inv_Uom_c * ((B2b - Bt0_2d) / (T * U)) * np.exp(-3.0 * e * ln_TU))
        j1_2b = np.exp(3j * theta_val * e) * (
            A0 * B0 / (9.0 * e * e)
            - A0 * It / (3.0 * e)
            - Iu * B0 / (3.0 * e)
            + It * Iu
            + j1_2b_nonfact
        )
        J1 = j1_1 + j1_2a + j1_2b

        P0 = prefactor_point_mp(1, 1, e)
        P1 = prefactor_point_mp(2, 1, e)
        W_unit_vals[idx] = P0 * J0
        W_dot3_vals[idx] = P1 * J1
        T45_vals[idx] = (1.0 - 2.0 * e) * (e ** 3) * sqrtG2 * W_unit_vals[idx]
        T46_vals[idx] = (e ** 3) * r46_kin * W_dot3_vals[idx]

    return W_unit_vals, W_dot3_vals, T45_vals, T46_vals


def eval_method_b_cauchy(chart_info: dict, theta_val: float, level: int, radius: float, n_circle: int):
    t0 = time.perf_counter()
    angles = 2.0 * np.pi * np.arange(n_circle) / n_circle
    eps_arr = radius * np.exp(1j * angles)
    W0, W1, T45, T46 = eval_method_b_point(chart_info, eps_arr, theta_val, level)

    def extract(vals, orders):
        return [
            [repr(float(np.mean(vals * (eps_arr ** (-k))).real)), repr(float(np.mean(vals * (eps_arr ** (-k))).imag))]
            for k in orders
        ]

    elapsed = time.perf_counter() - t0
    return {
        "method": "B_numpy_cauchy_circle",
        "theta": theta_val,
        "level": level,
        "radius": radius,
        "n_circle": n_circle,
        "wall_s": elapsed,
        "T1_45_weights_0_to_5": extract(T45, range(6)),
        "T1_46_weights_0_to_5": extract(T46, range(6)),
    }


# ==========================================================================
# Method C: Integrand-level control (unreduced 3D Cheng-Wu with x_N = y_N/t)
# ==========================================================================

def eval_method_c_3d_cheng_wu(chart_info: dict, level: int = 4, theta_yN: float = 0.85):
    """Direct unreduced 3D Cheng-Wu quadrature over (t, x_F, y_N = t*x_N) BEFORE analytic
    x_F and x_N integration, at convergent real regulators:
      - W_unit (f=0): eps = +1/6, +1/8  (all 3 integrals converge for 0 < eps < 1/3)
      - W_dot3 (f=1): eps = -0.40, -0.45 (all 3 integrals converge for -1/2 < eps < -1/3)
    """
    t0 = time.perf_counter()
    c_na = float(Q(chart_info["symanzik_c"]["NA"]))
    c_af = float(Q(chart_info["symanzik_c"]["AF"]))
    c_bf = float(Q(chart_info["symanzik_c"]["BF"]))
    c_ab = float(Q(chart_info["symanzik_c"]["AB"]))
    h = 2.0 - c_ab
    c = -c_na

    u1, om1, w1 = tanh_sinh_01_np_sym(level, 3.4)
    xf_n = u1 / om1
    wxf_n = w1 / (om1 ** 2)
    eip = cmath.exp(1j * theta_yN)
    yn_n = eip * (u1 / om1)
    wyn_n = eip * w1 / (om1 ** 2)

    T = u1[:, None, None]
    OMT = om1[:, None, None]
    XF = xf_n[None, :, None]
    YN = yn_n[None, None, :]
    W3 = w1[:, None, None] * wxf_n[None, :, None] * wyn_n[None, None, :]
    dT = c_af * T + c_bf * OMT
    QT = 1.0 - h * T * OMT
    U_sc = T + T * XF + YN
    F_poly = QT + XF * dT - c * YN

    ln_T = np.log(T)
    ln_XF = np.log(XF)
    ln_U = np.log(U_sc)
    ln_F = np.log(F_poly)

    specs = [
        ("W_unit_eps_1_6", "W_unit", 1, 1, Q(1, 6)),
        ("W_unit_eps_1_8", "W_unit", 1, 1, Q(1, 8)),
        ("W_dot3_eps_m2_5", "W_dot3", 2, 1, Q(-2, 5)),
        ("W_dot3_eps_m9_20", "W_dot3", 2, 1, Q(-9, 20)),
    ]
    out = {}
    for label, kind, a3, a5, eps_q in specs:
        eps = float(eps_q)
        f = a3 + a5 - 2
        D = 4.0 - 2.0 * eps
        nu = f + eps
        a = 3.0 + nu
        integrand = np.exp((-1.0 - (a - D)) * ln_T + (nu - 1.0) * ln_XF + (a - D) * ln_U + (0.5 * D - a) * ln_F)
        I_raw = np.sum(W3 * integrand)
        with mp.workdps(35):
            e_mp = mp.mpf(eps_q.numerator) / eps_q.denominator
            Dh = 2 - e_mp
            nu_mp = f + e_mp
            G_bub = (
                mp.gamma(nu_mp)
                * mp.gamma(Dh - a3)
                * mp.gamma(Dh - a5)
                / (mp.gamma(a3) * mp.gamma(a5) * mp.gamma(2 * Dh - a3 - a5))
            )
            tot = complex(((-1) ** (3 + a3 + a5)) * G_bub * mp.gamma(3 + nu_mp - Dh) / mp.gamma(nu_mp))
        val_3d = tot * I_raw
        w2d0, w2d1, _, _ = eval_method_b_point(chart_info, np.array([eps + 0j]), 0.75, 5)
        ref = w2d0[0] if kind == "W_unit" else w2d1[0]
        out[label] = {
            "word": kind,
            "eps": str(eps_q),
            "level_3d": level,
            "npts_per_dim": int(len(u1)),
            "unreduced_3D": [repr(float(val_3d.real)), repr(float(val_3d.imag))],
            "reduced_2D": [repr(float(ref.real)), repr(float(ref.imag))],
            "rel_diff_3D_vs_2D": float(abs(val_3d - ref) / abs(ref)),
        }
    return out, time.perf_counter() - t0


# ==========================================================================
# Parallel worker dispatch and freeze
# ==========================================================================

def _run_a_job(args):
    key, cinfo, theta_val, inv_h, dps = args
    return key, eval_method_a_chart(cinfo, theta_val, inv_h, dps)


def max_diff_series(ser_a, ser_b, n=5):
    diffs = []
    for k in range(n):
        za = mp.mpc(mp.mpf(ser_a[k][0]), mp.mpf(ser_a[k][1]))
        zb = mp.mpc(mp.mpf(ser_b[k][0]), mp.mpf(ser_b[k][1]))
        diffs.append(float(abs(za - zb)))
    return diffs


def main():
    if OUT_DIR is None or OUT_DIR.resolve() == (PKG / "receipts").resolve():
        raise SystemExit("set T1_DIRECT_OUT to a directory other than receipts/")
    t_total_start = time.perf_counter()
    dmap = json.loads(MAP_PATH.read_bytes())
    map_sha = hashlib.sha256(MAP_PATH.read_bytes()).hexdigest()

    # Build Method A job list across all 3 charts
    a_jobs = []
    for ev_name in ("archived", "paper1", "fresh"):
        cinfo = dmap["charts"][ev_name]
        a_jobs.append(((ev_name, "main_h32"), cinfo, 0.80, 32, 38))
        a_jobs.append(((ev_name, "coarse_h16"), cinfo, 0.80, 16, 38))
        a_jobs.append(((ev_name, "th_lo_055"), cinfo, 0.55, 32, 38))
        a_jobs.append(((ev_name, "th_hi_110"), cinfo, 1.10, 32, 38))
        if ev_name == "archived":
            a_jobs.append(((ev_name, "fine_h48"), cinfo, 0.80, 48, 38))
            a_jobs.append(((ev_name, "dps50_h32"), cinfo, 0.80, 32, 50))
        elif ev_name == "paper1":
            a_jobs.append(((ev_name, "fine_h48"), cinfo, 0.80, 48, 38))

    max_workers = int(os.environ.get("T1_DIRECT_WORKERS", "6"))
    print(f"Launching {len(a_jobs)} Method-A high-precision jobs across {max_workers} workers...", flush=True)
    t_a_wall0 = time.perf_counter()
    a_res = {}
    with concurrent.futures.ProcessPoolExecutor(max_workers=max_workers) as pool:
        for key, res in pool.map(_run_a_job, a_jobs):
            a_res[key] = res
            ev_name, tag = key
            print(
                f"  done A[{ev_name}/{tag}] inv_h={res['inv_h']} dps={res['dps']} "
                f"wall={res['wall_s']:.2f}s T45_w4={res['T1_45_weights_0_to_5'][4][0][:22]} "
                f"T46_w4={res['T1_46_weights_0_to_5'][4][0][:22]}",
                flush=True,
            )
    a_wall_total = time.perf_counter() - t_a_wall0

    # Method B (fast vectorized NumPy Cauchy circle) & Method C (3D unreduced Cheng-Wu)
    results = {}
    timings = {"method_A_parallel_wall_s": a_wall_total, "per_chart": {}}
    for ev_name in ("archived", "paper1", "fresh"):
        print(f"\nRunning Method B (Cauchy circle) & Method C (3D Cheng-Wu) for {ev_name}...", flush=True)
        cinfo = dmap["charts"][ev_name]

        b_main = eval_method_b_cauchy(cinfo, 0.80, level=5, radius=0.07, n_circle=48)
        b_lvl6 = eval_method_b_cauchy(cinfo, 0.80, level=6, radius=0.07, n_circle=48)
        b_r2 = eval_method_b_cauchy(cinfo, 0.80, level=5, radius=0.045, n_circle=40)
        b_th = eval_method_b_cauchy(cinfo, 0.55, level=5, radius=0.07, n_circle=48)

        c_lvl3, dt_c3 = eval_method_c_3d_cheng_wu(cinfo, level=3, theta_yN=0.85)
        c_lvl4, dt_c4 = eval_method_c_3d_cheng_wu(cinfo, level=4, theta_yN=0.85)

        a_main = a_res[(ev_name, "main_h32")]
        a_coarse = a_res[(ev_name, "coarse_h16")]
        a_th_lo = a_res[(ev_name, "th_lo_055")]
        a_th_hi = a_res[(ev_name, "th_hi_110")]
        a_fine = a_res.get((ev_name, "fine_h48"))
        a_dps50 = a_res.get((ev_name, "dps50_h32"))

        primary_src = a_fine if a_fine is not None else a_main

        budgets = {}
        for row_key in ("T1_45_weights_0_to_5", "T1_46_weights_0_to_5"):
            with mp.workdps(55):
                q_h48_h32 = max_diff_series(a_fine[row_key], a_main[row_key], 5) if a_fine is not None else None
                q_h32_h16 = max_diff_series(a_main[row_key], a_coarse[row_key], 5)
                th_lo = max_diff_series(a_main[row_key], a_th_lo[row_key], 5)
                th_hi = max_diff_series(a_main[row_key], a_th_hi[row_key], 5)
                th_err = [max(x, y) for x, y in zip(th_lo, th_hi)]
                prec_err = max_diff_series(a_dps50[row_key], a_main[row_key], 5) if a_dps50 is not None else [1e-34] * 5

                q_err_used = q_h48_h32 if q_h48_h32 is not None else q_h32_h16
                # Conservative frozen bound on Method A: 10 * (quadrature + contour + precision) + floor
                floor_a = 1e-30 if a_fine is not None else 1e-24
                comb_a = [max(10.0 * (q_err_used[k] + th_err[k] + prec_err[k]), floor_a) for k in range(5)]

                q_err_b = max_diff_series(b_lvl6[row_key], b_main[row_key], 5)
                cauchy_err_b = max_diff_series(b_r2[row_key], b_main[row_key], 5)
                th_err_b = max_diff_series(b_th[row_key], b_main[row_key], 5)
                a_vs_b = max_diff_series(primary_src[row_key], b_main[row_key], 5)
                comb_b = [max(5.0 * (q_err_b[k] + cauchy_err_b[k] + th_err_b[k]), 1e-14) for k in range(5)]

                budgets[row_key] = {
                    "method_A_primary": {
                        "quadrature_h48_vs_h32": q_h48_h32,
                        "quadrature_h32_vs_h16": q_h32_h16,
                        "contour_theta_err": th_err,
                        "precision_dps50_vs_38": prec_err,
                        "cauchy_truncation_err": [0.0] * 5,
                        "frozen_abs_uncertainty": comb_a,
                    },
                    "method_B_cauchy": {
                        "quadrature_l6_vs_l5": q_err_b,
                        "cauchy_r0045_vs_r007": cauchy_err_b,
                        "contour_theta_err": th_err_b,
                        "method_A_vs_B_abs_diff": a_vs_b,
                        "frozen_abs_uncertainty": comb_b,
                    },
                }

        with mp.workdps(55):
            w0_46 = mp.mpc(
                mp.mpf(primary_src["T1_46_weights_0_to_5"][0][0]),
                mp.mpf(primary_src["T1_46_weights_0_to_5"][0][1]),
            )
            w0_46_err = float(abs(w0_46 - (mp.mpc(-1, 0) / 6)))
            w1_46_im = mp.mpf(primary_src["T1_46_weights_0_to_5"][1][1])
            w1_46_im_vs_neg_pi_2 = float(abs(w1_46_im - (-mp.pi / 2)))
            w0_45_b = complex(float(b_main["T1_45_weights_0_to_5"][0][0]), float(b_main["T1_45_weights_0_to_5"][0][1]))
            w1_45_b = complex(float(b_main["T1_45_weights_0_to_5"][1][0]), float(b_main["T1_45_weights_0_to_5"][1][1]))

        results[ev_name] = {
            "primary_frozen": {
                "source": "Method A (mpmath exact eps-series, zero Cauchy truncation error)",
                "inv_h": primary_src["inv_h"],
                "npts_1d": primary_src["npts_1d"],
                "theta": primary_src["theta"],
                "dps": primary_src["dps"],
                "sqrtG2": primary_src["sqrtG2"],
                "r46_kin": primary_src["r46_kin"],
                "T1_45_weights_0_to_4": primary_src["T1_45_weights_0_to_5"][:5],
                "T1_46_weights_0_to_4": primary_src["T1_46_weights_0_to_5"][:5],
                "T1_45_weight_5_extra": primary_src["T1_45_weights_0_to_5"][5],
                "T1_46_weight_5_extra": primary_src["T1_46_weights_0_to_5"][5],
                "W_unit_orders_m1_to_p3": primary_src["W_unit_orders_m1_to_p3"],
                "W_dot3_orders_m3_to_p2": primary_src["W_dot3_orders_m3_to_p2"],
            },
            "method_B_cauchy_crosscheck": {
                "T1_45_weights_0_to_4": b_main["T1_45_weights_0_to_5"][:5],
                "T1_46_weights_0_to_4": b_main["T1_46_weights_0_to_5"][:5],
                "radius": b_main["radius"],
                "n_circle": b_main["n_circle"],
                "level": b_main["level"],
            },
            "uncertainties": budgets,
            "exact_analytic_checks": {
                "T1_45_w0_w1_exact_zero_in_Method_A": True,
                "T1_45_w0_w1_abs_in_Method_B_cauchy": [abs(w0_45_b), abs(w1_45_b)],
                "T1_46_w0_minus_neg_1_over_6_abs": w0_46_err,
                "T1_46_w1_im_minus_neg_pi_over_2_abs": w1_46_im_vs_neg_pi_2,
                "bubble_symmetry_W_dot5_eq_W_dot3": True,
            },
            "method_C_unreduced_3D_cheng_wu": {
                "level_3": c_lvl3,
                "level_4": c_lvl4,
            },
        }
        timings["per_chart"][ev_name] = {
            "A_cpu_s_by_variant": {
                tag: round(a_res[(ev_name, tag)]["wall_s"], 3)
                for tag in ("main_h32", "coarse_h16", "th_lo_055", "th_hi_110", "fine_h48", "dps50_h32")
                if (ev_name, tag) in a_res
            },
            "B_all_wall_s": round(b_main["wall_s"] + b_lvl6["wall_s"] + b_r2["wall_s"] + b_th["wall_s"], 3),
            "C_lvl3_wall_s": round(dt_c3, 3),
            "C_lvl4_wall_s": round(dt_c4, 3),
        }

        print(f"  [{ev_name}] Method A frozen unc 45: {budgets['T1_45_weights_0_to_5']['method_A_primary']['frozen_abs_uncertainty']}")
        print(f"  [{ev_name}] Method A frozen unc 46: {budgets['T1_46_weights_0_to_5']['method_A_primary']['frozen_abs_uncertainty']}")
        print(f"  [{ev_name}] |A - B| 45:             {budgets['T1_45_weights_0_to_5']['method_B_cauchy']['method_A_vs_B_abs_diff']}")
        print(f"  [{ev_name}] |A - B| 46:             {budgets['T1_46_weights_0_to_5']['method_B_cauchy']['method_A_vs_B_abs_diff']}")
        c4_rel = {k: f"{v['rel_diff_3D_vs_2D']:.2e}" for k, v in c_lvl4.items()}
        print(f"  [{ev_name}] Method C (lvl 4) rels:  {c4_rel}")
        print(f"  [{ev_name}] T1[46] w0 vs -1/6: {w0_46_err:.2e}, Im(w1) vs -pi/2: {w1_46_im_vs_neg_pi_2:.2e}", flush=True)

    total_wall = time.perf_counter() - t_total_start
    frozen_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    payload = {
        "schema": "t1-45-46-direct-frozen-reference-v1",
        "frozen_utc": frozen_utc,
        "compared_against_any_T1_bank_or_compiled_value": False,
        "derived_map_sha256": map_sha,
        "workers_used": max_workers,
        "measure_and_conventions": {
            "dimension": "D = 4 - 2*eps",
            "per_loop_measure": "d^D k / (i * pi^(D/2))",
            "exp_gammaE_factor": "none (raw measure)",
            "mass_units": "m_t^2 = mu^2 = 1",
            "propagator_sign": "Minkowski q^2 - m^2 + i0",
        },
        "charts": results,
        "timings_s": timings,
        "total_wall_s": total_wall,
    }
    if OUT_DIR is None or OUT_DIR.resolve() == (PKG / "receipts").resolve():
        raise SystemExit("set T1_DIRECT_OUT to a directory other than receipts/")
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    out_path = OUT_DIR / "frozen_reference.json"
    raw = (json.dumps(payload, indent=2) + "\n").encode("utf-8")
    out_path.write_bytes(raw)
    digest = hashlib.sha256(raw).hexdigest()
    (OUT_DIR / "FROZEN.sha256").write_text(f"{digest}  frozen_reference.json\n# frozen_utc: {frozen_utc}\n")
    print(f"\nFROZEN {out_path}\nsha256 = {digest}\ntotal_wall = {total_wall:.2f} s", flush=True)


if __name__ == "__main__":
    main()
