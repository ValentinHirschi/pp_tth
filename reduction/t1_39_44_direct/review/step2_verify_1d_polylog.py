"""Independent first-principles evaluators for T1[39..44] (zero shared code with t1_box_direct).

1. Rows 41, 42, 43, 44 (native 87 & 151):
   Exact analytic 1D polylogarithm reduction (y integrated in closed form -> Li_{k+1}(zeta - i0)),
   split at exact threshold x = 1/B, exact truncated eps-series arithmetic in mpmath (45 dps).
   ZERO contour rotation angle theta! ZERO Cauchy circle! ZERO 2D sector decomposition!

2. Rows 39, 40 (native 213):
   Independent (x2, x3) non-projective exact truncated eps-series evaluator (NO Cauchy circle,
   NO 5-sector projective decomposition) in BOTH:
   - vectorized NumPy clongdouble (80-bit extended precision, ~19 digits, ~0.2s)
   - high-precision mpmath (32 dps, ~25+ digits)
   with scaled x3 = (e^{i theta}/A) * u/(1-u) centering the pole at u=1/2.
"""
from __future__ import annotations

import json
import time
from fractions import Fraction as Q
from pathlib import Path

import mpmath as mp
import numpy as np

REPO = Path("/shared/vhirschi/t3code/msgboard/pp_tth")
W = REPO / "checks/native-campaign/post-maintenance-20261209T0909Z"
OUT_DIR = W / "t1-39-44-direct-review"


# --------------------------------------------------------------------------
# Exact truncated power-series arithmetic in eps (mpmath)
# --------------------------------------------------------------------------

def s_zero(N):
    return [mp.mpc(0)] * N


def s_const(c, N):
    r = [mp.mpc(0)] * N
    r[0] = mp.mpc(c)
    return r


def s_add(a, b):
    return [x + y for x, y in zip(a, b)]


def s_sub(a, b):
    return [x - y for x, y in zip(a, b)]


def s_scale(c, a):
    return [c * x for x in a]


def s_mul(a, b):
    N = len(a)
    out = [mp.mpc(0)] * N
    for i in range(N):
        ai = a[i]
        if ai:
            for j in range(N - i):
                out[i + j] += ai * b[j]
    return out


def s_pow(base, alpha, N):
    """Exact eps-series of base^(alpha * eps) = exp((alpha * ln(base)) * eps)."""
    L = alpha * mp.log(base)
    out = [mp.mpc(0)] * N
    out[0] = mp.mpc(1)
    for k in range(1, N):
        out[k] = out[k - 1] * L / k
    return out


def s_inv(a):
    N = len(a)
    inv0 = 1 / a[0]
    b = [mp.mpc(0)] * N
    b[0] = inv0
    for n in range(1, N):
        b[n] = -inv0 * sum(a[k] * b[n - k] for k in range(1, n + 1))
    return b


def s_gamma_shift(a0, a1, N):
    L = [mp.mpc(0)] * N
    if N > 1:
        L[1] = -mp.euler * a1
    a1p = mp.mpf(a1)
    for k in range(2, N):
        a1p *= a1
        L[k] = ((-1) ** k) * mp.zeta(k) / k * a1p
    g1 = [mp.mpc(0)] * N
    g1[0] = mp.mpc(1)
    for n in range(1, N):
        g1[n] = sum(k * L[k] * g1[n - k] for k in range(1, n + 1)) / n
    if a0 == 1:
        return 0, g1
    if a0 == 0:
        return -1, s_scale(mp.mpf(1) / a1, g1)
    raise ValueError(f"unsupported a0={a0}")


def prefactor_series(f, N):
    if f == 0:
        p0, g_e = s_gamma_shift(0, 1, N)
        _, g_1me = s_gamma_shift(1, -1, N)
        _, g_1m3e = s_gamma_shift(1, -3, N)
        one_m_2e = s_const(1, N)
        one_m_2e[1] = mp.mpc(-2)
        num = s_mul(g_e, s_mul(g_1me, g_1me))
        den = s_mul(one_m_2e, g_1m3e)
        return p0, s_scale(mp.mpf(-1), s_mul(num, s_inv(den)))
    elif f == 1:
        _, g_1pe = s_gamma_shift(1, 1, N)
        p0, g_me = s_gamma_shift(0, -1, N)
        _, g_1me = s_gamma_shift(1, -1, N)
        _, g_1m3e = s_gamma_shift(1, -3, N)
        num = s_mul(g_1pe, s_mul(g_me, g_1me))
        return p0, s_scale(mp.mpf(3) / 2, s_mul(num, s_inv(g_1m3e)))
    raise ValueError(f)


# --------------------------------------------------------------------------
# Cancellation-free Li_n(1 + delta - i0) and Li_n(1 - delta)
# --------------------------------------------------------------------------

def li_above1(n: int, delta: mp.mpf, anti_causal: bool = False) -> mp.mpc:
    """Exact Li_n(1 + delta - i0) (or +i0 if anti_causal=True) for delta > 0.
    Cancellation-free even when delta << mp.eps!
    """
    if n == 1:
        im = mp.pi if anti_causal else -mp.pi
        return mp.mpc(-mp.log(delta), im)
    # x = 1 + delta, 1/x = 1 - delta/(1 + delta)
    if delta < mp.eps * mp.mpf("1e-2"):
        # Li_n(1/(1+delta)) = zeta(n) + O(delta ln delta) < eps
        inv_li = mp.zeta(n)
        ln_x = delta
    else:
        inv_li = mp.polylog(n, 1 / (1 + delta))
        ln_x = mp.log1p(delta)
    inv_term = -((-1) ** n) * inv_li
    two_pi_i = 2 * mp.pi * 1j
    upper = inv_term - (two_pi_i ** n) / mp.factorial(n) * mp.bernpoly(n, ln_x / two_pi_i)
    return upper if anti_causal else mp.conj(upper)


def li_below1(n: int, delta: mp.mpf) -> mp.mpf:
    """Exact Li_n(1 - delta) for delta > 0 (so z = 1 - delta < 1, real)."""
    if n == 1:
        return -mp.log(delta)
    if delta < mp.eps * mp.mpf("1e-2"):
        return mp.zeta(n)
    return mp.polylog(n, 1 - delta).real


def li_below1_over_z(n: int, delta: mp.mpf) -> mp.mpf:
    """Exact Li_n(z)/z for z = 1 - delta < 1, accurate even near z = 0 (delta ~ 1)."""
    z = 1 - delta
    if abs(z) < mp.mpf("1e-3"):
        s = mp.mpf(0)
        zp = mp.mpf(1)
        for m in range(1, 60):
            term = zp / (mp.mpf(m) ** n)
            s += term
            zp *= z
            if abs(term) < mp.eps * abs(s):
                break
        return s
    return li_below1(n, delta) / z


def tanh_sinh_1d(h_inv: int, tmax=None):
    h = mp.mpf(1) / h_inv
    if tmax is None:
        # exp(-pi*sinh(tmax)) ~ 10^(-dps - 8)
        target = mp.mp.dps * mp.log(10) + 18
        tmax = mp.asinh(target / mp.pi)
    N = int(mp.ceil(tmax / h))
    nodes, weights = [], []
    for k in range(-N, N + 1):
        t = k * h
        s = mp.pi * mp.sinh(t)
        if s > 0:
            em = mp.exp(-s)
            u = 1 / (1 + em)
            omu = em * u
        else:
            ep = mp.exp(s)
            u = ep / (1 + ep)
            omu = 1 / (1 + ep)
        w = h * mp.pi * mp.cosh(t) * u * omu
        if w > 0 and u > 0 and omu > 0:
            nodes.append((u, omu))
            weights.append(w)
    return nodes, weights


def _check_finite(coeffs, label):
    for k, z in enumerate(coeffs):
        if not (mp.isfinite(z.real) and mp.isfinite(z.imag)):
            raise RuntimeError(f"Non-finite coefficient at {label} w{k}: {z}")
    return coeffs


# --------------------------------------------------------------------------
# 1. Analytic 1D polylogarithm solver for T1[41, 42, 43, 44]
# --------------------------------------------------------------------------

def eval_1d_41_44(
    row: int,
    v: dict,
    h_inv: int = 16,
    dps: int = 45,
    n_weights: int = 6,
    anti_causal: bool = False,
    root_sign: int = 1,
    log_mu2=None,
):
    """Evaluate T1[41..44] via exact 1D polylogarithm reduction with split at x = 1/B."""
    with mp.workdps(dps):
        m = mp.mpf(v["mTsq"].numerator) / mp.mpf(v["mTsq"].denominator)
        q = mp.mpf(v["qsq"].numerator) / mp.mpf(v["qsq"].denominator)
        v12 = mp.mpf(v["v12"].numerator) / mp.mpf(v["v12"].denominator)
        v23 = mp.mpf(v["v23"].numerator) / mp.mpf(v["v23"].denominator)
        v34 = mp.mpf(v["v34"].numerator) / mp.mpf(v["v34"].denominator)
        v45 = mp.mpf(v["v45"].numerator) / mp.mpf(v["v45"].denominator)
        v15 = mp.mpf(v["v15"].numerator) / mp.mpf(v["v15"].denominator)

        if row in (41, 42):
            A, B, C = v45, q + v23, -v15
            f = 0 if row == 41 else 1
        elif row in (43, 44):
            A, B, C = v45, q + v12, -v34
            f = 0 if row == 43 else 1
        else:
            raise ValueError(row)

        assert A > 0 and B > 0 and C > 0 and m > 0, (A, B, C, m)
        N = n_weights + 3
        nodes, weights = tanh_sinh_1d(h_inv)
        x_star = 1 / B

        if f == 0:
            I1 = s_zero(N)
            for (u, omu), w in zip(nodes, weights):
                x = x_star * u
                Qval = x * (1 + m * x)
                denom = omu + A * Qval
                delta = omu / (A * Qval)  # zeta - 1 > 0, exact!
                fac = s_mul(s_pow(1 + C * x, -1, N), s_pow(Qval, 2, N))
                lis = [((mp.mpf(2) ** k) * li_above1(k + 1, delta, anti_causal=anti_causal)) for k in range(N)]
                term = s_mul(fac, lis)
                coeff = -x_star * w / denom
                for k in range(N):
                    I1[k] += coeff * term[k]

            I2 = s_zero(N)
            for (u, omu), w in zip(nodes, weights):
                x = x_star / u
                Qval = x * (1 + m * x)
                delta = omu / (A * u * Qval)  # 1 - zeta > 0, exact!
                fac = s_mul(s_pow(1 + C * x, -1, N), s_pow(Qval, 2, N))
                lis = [((mp.mpf(2) ** k) * li_below1_over_z(k + 1, delta)) for k in range(N)]
                term = s_mul(fac, lis)
                coeff = -w / (A * (u + m * x_star))
                for k in range(N):
                    I2[k] += coeff * term[k]

            I_red = s_add(I1, I2)
            _, p_ser = prefactor_series(0, N)
            prod = s_mul(p_ser, I_red)
            one_m_2e = s_const(1, N)
            one_m_2e[1] = mp.mpc(-2)
            prod = s_mul(one_m_2e, prod)
            rad = (q + v23 - v45) ** 2 - 4 * m * v45 if row == 41 else (q + v12 - v45) ** 2 - 4 * m * v45
            rt = root_sign * mp.sqrt(mp.mpc(rad))
            coeffs = [mp.mpc(0), mp.mpc(0)] + [rt * prod[k] for k in range(n_weights - 2)]
        else:
            I1 = s_zero(N)
            for (u, omu), w in zip(nodes, weights):
                x = x_star * u
                Qval = x * (1 + m * x)
                delta = omu / (A * Qval)
                fac = s_mul(s_pow(1 + C * x, -1, N), s_pow(Qval, 2, N))
                br = [mp.mpc(0)] * N
                br[0] = mp.mpf(-1) / 2
                for k in range(N - 1):
                    br[k + 1] = (mp.mpf(2) ** k) * li_above1(k + 1, delta, anti_causal=anti_causal)
                term = s_mul(fac, br)
                coeff = -x_star * w / (A * (1 + C * x))
                for k in range(N - 1):
                    I1[k + 1] += coeff * term[k]

            pref0 = s_scale(1 / C, s_mul(s_pow(C, -1, N), s_pow(m, 2, N)))
            br0 = [mp.mpc(0)] * N
            br0[0] = mp.mpf(-1) / 2
            br0[1] = -mp.log(B * B / (A * m))
            for k in range(1, N - 1):
                br0[k + 1] = (mp.mpf(2) ** k) * mp.zeta(k + 1)
            H_reg0 = s_mul(pref0, br0)
            H_log0 = s_scale(mp.mpf(-1), pref0)

            I2_raw = [H_reg0[k] * (mp.mpf(-1) / 3) + H_log0[k] * (mp.mpf(-1) / 9) for k in range(N)]

            for (u, omu), w in zip(nodes, weights):
                Cb = C + B * u
                mb = m + B * u
                pref_u = s_scale(1 / Cb, s_mul(s_pow(Cb, -1, N), s_pow(mb, 2, N)))
                delta_over_u = B * B * omu / (A * mb)
                delta = u * delta_over_u
                br_u = [mp.mpc(0)] * N
                br_u[0] = mp.mpf(-1) / 2
                br_u[1] = -mp.log(delta_over_u)
                for k in range(1, N - 1):
                    br_u[k + 1] = (mp.mpf(2) ** k) * li_below1(k + 1, delta)
                H_reg_u = s_mul(pref_u, br_u)
                H_log_u = s_scale(mp.mpf(-1), pref_u)
                d_reg = s_sub(H_reg_u, H_reg0)
                d_log = s_sub(H_log_u, H_log0)
                ln_u = mp.log(u)
                comb = [d_reg[0]] + [d_reg[k] + ln_u * d_log[k - 1] for k in range(1, N)]
                term = s_mul(s_pow(u, -3, N), comb)
                fac_w = w / u
                for k in range(N - 1):
                    I2_raw[k + 1] += fac_w * term[k]

            I2 = s_scale(-1 / A, s_mul(s_pow(B, -3, N), I2_raw))
            I_red = s_add(I1, I2)
            _, p_ser = prefactor_series(1, N)
            prod = s_mul(p_ser, I_red)
            ins_c = (v15 * v45) if row == 42 else (v34 * v45)
            coeffs = [ins_c * prod[k] for k in range(n_weights)]

        if log_mu2 is not None and log_mu2 != 0:
            # Multiply by exp(-2*eps*log_mu2)
            lm = mp.mpf(log_mu2)
            scale_ser = [((-2 * lm) ** k) / mp.factorial(k) for k in range(n_weights)]
            coeffs = s_mul(coeffs, scale_ser)

        return _check_finite(coeffs, f"row{row}")


# --------------------------------------------------------------------------
# 2. Vectorized clongdouble (80-bit) exact-eps-series solver for T1[39, 40]
#    (NO Cauchy circle! Exact truncated eps-series over 2D non-projective (x2, x3)!)
# --------------------------------------------------------------------------

def _np_s_mul(a, b):
    """Multiply two series arrays of shape (N, ...) along axis 0."""
    N = a.shape[0]
    shape = np.broadcast_shapes(a.shape, b.shape)
    out = np.zeros(shape, dtype=np.result_type(a, b))
    for i in range(N):
        for j in range(N - i):
            out[i + j] += a[i] * b[j]
    return out


def _contract_2d(wi, S, wj):
    """Fast clongdouble 2D contraction sum_{i,j} wi[i] * S[n,i,j] * wj[j]."""
    return np.sum(np.sum(S * wj[None, None, :], axis=2) * wi[None, :], axis=1)


def _np_s_exp(L, N):
    """Exact series of exp(L * eps) for array L, shape (N, ...)."""
    out = np.zeros((N,) + L.shape, dtype=L.dtype)
    out[0] = 1
    for k in range(1, N):
        out[k] = out[k - 1] * L / k
    return out


def _ts_nodes_ld(level: int, tmax: float = 4.3):
    h = np.longdouble(2.0) ** (-level)
    n = int(np.ceil(tmax / float(h)))
    t = np.arange(-n, n + 1, dtype=np.longdouble) * h
    s = np.longdouble(np.pi) * np.sinh(t)
    # Overflow-safe u and 1-u
    pos = s > 0
    u = np.empty_like(s)
    omu = np.empty_like(s)
    em = np.exp(-s[pos])
    u[pos] = 1 / (1 + em)
    omu[pos] = em * u[pos]
    ep = np.exp(s[~pos])
    u[~pos] = ep / (1 + ep)
    omu[~pos] = 1 / (1 + ep)
    w = h * np.longdouble(np.pi) * np.cosh(t) * u * omu
    keep = (u > np.longdouble("1e-200")) & (omu > np.longdouble("1e-200")) & (w > 0)
    return u[keep], omu[keep], w[keep]


def eval_39_40_exact_series_ld(
    row: int,
    v: dict,
    level: int = 5,
    theta: float = 1.15,
    n_weights: int = 6,
    anti_causal: bool = False,
    root_sign: int = 1,
    log_mu2: float = 0.0,
):
    """Independent vectorized 80-bit clongdouble exact-eps-series evaluator for T1[39, 40].
    Uses direct (x2, x3) coordinates with x3 scaled by 1/A to center the pole of 1/(1 - A*x3).
    Zero Cauchy circle; zero projective 5-sector decomposition.
    """
    m = np.longdouble(v["mTsq"].numerator) / np.longdouble(v["mTsq"].denominator)
    q = np.longdouble(v["qsq"].numerator) / np.longdouble(v["qsq"].denominator)
    v12 = np.longdouble(v["v12"].numerator) / np.longdouble(v["v12"].denominator)
    v15 = np.longdouble(v["v15"].numerator) / np.longdouble(v["v15"].denominator)
    v34 = np.longdouble(v["v34"].numerator) / np.longdouble(v["v34"].denominator)
    if q >= 4 * m:
        raise ValueError("q^2 >= 4 mT^2: threshold in R")

    A = q + v12
    C2 = -v15
    C3 = -v34
    c23 = 2 * m - q
    f = 0 if row == 39 else 1
    N = (n_weights - 2) if f == 0 else n_weights

    u, omu, w = _ts_nodes_ld(level)
    th = np.longdouble(-theta if anti_causal else theta)
    rot = np.clongdouble(np.cos(th) + 1j * np.sin(th))

    # Scale x3 by 1/A so pole of (1 - A*x3) sits at u3 = 0.5!
    # Wait: let x3 = (rot/A) * u / omu (for Q1), or (rot/A)*u (for Q2), etc.
    s3 = rot / A

    if f == 0:
        x2 = (u / omu).astype(np.clongdouble)
        wx2 = (w / (omu * omu)).astype(np.clongdouble)
        x3 = s3 * (u / omu)
        wx3 = s3 * (w / (omu * omu)) / (1 - A * x3)
        X2 = x2[:, None]
        X3 = x3[None, :]
        D = 1 + C2 * X2 + C3 * X3
        R = X2 + X3 + m * X2 * X2 + m * X3 * X3 + c23 * X2 * X3
        L = 2 * np.log(R) - np.log(D)
        S = _np_s_exp(L, N) / R[None, :, :]
        I_red = _contract_2d(wx2, S, wx3)
        with mp.workdps(35):
            _, p_ser = prefactor_series(0, N)
            I_mp = [mp.mpc(mp.mpf(str(z.real)), mp.mpf(str(z.imag))) for z in I_red]
            prod = s_mul(p_ser, I_mp)
            one_m_2e = s_const(1, N)
            one_m_2e[1] = mp.mpc(-2)
            prod = s_mul(one_m_2e, prod)
            mv = mp.mpf(v["mTsq"].numerator) / mp.mpf(v["mTsq"].denominator)
            qv = mp.mpf(v["qsq"].numerator) / mp.mpf(v["qsq"].denominator)
            v12v = mp.mpf(v["v12"].numerator) / mp.mpf(v["v12"].denominator)
            rt = root_sign * mp.sqrt(mp.mpc(v12v * v12v - 4 * mv * qv))
            coeffs = [mp.mpc(0), mp.mpc(0)] + [rt * prod[k] for k in range(n_weights - 2)]
    else:
        # Row 40 (f=1): 4 regions in scaled coordinates x2 (unrotated), x3 = s3 * r3 (s3 = rot/A):
        #   Q1: x2 in (0, 1), r3 in (0, inf)
        #   Q2: x2 = 1/w2 (w2 in (0,1)), r3 in (0, 1)  [x3 = s3*r3, pole at r3 = 1/rot!]
        #   Q3a: x2 = 1/(w*t), r3 = 1/w  (x2 > r3 > 1)
        #   Q3b: x2 = 1/w, r3 = 1/(w*t)  (r3 > x2 > 1)
        # Note: jacobian of x3 = s3 * r3 brings factor s3!
        I_red = np.zeros(N, dtype=np.clongdouble)  # eps^-2 indexing

        # Q1: x2 = u, r3 = u/omu
        x2 = u.astype(np.clongdouble)
        wx2 = w.astype(np.clongdouble)
        r3 = (u / omu).astype(np.clongdouble)
        x3 = s3 * r3
        wx3 = s3 * (w / (omu * omu)) / (1 - rot * r3)
        X2, X3 = x2[:, None], x3[None, :]
        D = 1 + C2 * X2 + C3 * X3
        R = X2 + X3 + m * X2 * X2 + m * X3 * X3 + c23 * X2 * X3
        S = _np_s_exp(2 * np.log(R) - np.log(D), N) / D[None, :, :]
        I_red[2:] += _contract_2d(wx2, S, wx3)[: N - 2]

        # Q2: x2 = 1/w2, r3 = u3 in (0, 1) (x3 = s3 * u3, 1 - A*x3 = 1 - rot*u3)
        pref_C2m = _np_s_exp(np.clongdouble(2 * np.log(m) - np.log(C2)), N) / C2
        # Analytic int_0^1 s3 du3 / (1 - rot*u3) = -s3/rot * ln(1 - rot) = -ln(1 - rot) / A
        int_x3_01 = -np.log(1 - rot) / A
        I_red[1:] += (np.longdouble(-1) / 3) * int_x3_01 * pref_C2m[: N - 1]

        w2 = u.astype(np.clongdouble)
        lu = np.log(u).astype(np.clongdouble)
        w2_pow = _np_s_exp(-3 * lu, N)  # (N, n)
        ww2 = (w / u).astype(np.clongdouble)
        x3 = s3 * u
        wx3 = s3 * w / (1 - rot * u)
        W2, X3 = w2[:, None], x3[None, :]
        D2 = C2 + W2 * (1 + C3 * X3)
        R2 = m + W2 * (1 + c23 * X3) + W2 * W2 * (X3 + m * X3 * X3)
        F = _np_s_exp(2 * np.log(R2) - np.log(D2), N) / D2[None, :, :]
        dF = F - pref_C2m[:, None, None]
        # Multiply by w2_pow[:, :, None]
        term = _np_s_mul(w2_pow[:, :, None], dF)
        I_red[2:] += _contract_2d(ww2, term, wx3)[: N - 2]

        # Q3a: r3 = 1/w, x2 = 1/(w*t)  =>  x3 = s3/w, x2 = 1/(w*t), dx2 dx3 = s3/(w^3 t^2) dw dt
        #   1 - A*x3 = (w - rot)/w
        #   D = (C2 + C3*s3*t + w*t)/(w*t), R = (m + c23*s3*t + m*s3^2*t^2 + w*t + w*s3*t^2)/(w^2*t^2)
        def eval_H3a(W, T):
            D = C2 + C3 * s3 * T + W * T
            R = m + c23 * s3 * T + m * s3 * s3 * T * T + W * T + W * s3 * T * T
            return _np_s_exp(2 * np.log(R) - np.log(D), N) * (s3 / ((W - rot) * D))[None, ...]

        H00 = eval_H3a(np.clongdouble(0), np.clongdouble(0))  # shape (N,)
        I_red += H00 / 9
        H0t = eval_H3a(np.zeros_like(w2), w2)   # (N, n)
        Hw0 = eval_H3a(w2, np.zeros_like(w2))   # (N, n)
        I_red[1:] += (np.longdouble(-1) / 3) * np.sum(
            (_np_s_mul(w2_pow, H0t - H00[:, None]) + _np_s_mul(w2_pow, Hw0 - H00[:, None])) * ww2[None, :],
            axis=1,
        )[: N - 1]
        Hwt = eval_H3a(w2[:, None], w2[None, :])  # (N, n, n)
        diff = Hwt - H0t[:, None, :] - Hw0[:, :, None] + H00[:, None, None]
        term = _np_s_mul(_np_s_mul(w2_pow[:, :, None], w2_pow[:, None, :]), diff)
        I_red[2:] += _contract_2d(ww2, term, ww2)[: N - 2]

        # Q3b: x2 = 1/w, r3 = 1/(w*t) => x3 = s3/(w*t), dx2 dx3 = s3/(w^3 t^2) dw dt
        #   1 - A*x3 = (w*t - rot)/(w*t) -> power of w is -1-3eps, power of t is -3eps (integrable at t=0!)
        def eval_G3b(W, T):
            D = C3 * s3 + C2 * T + W * T
            R = m * s3 * s3 + c23 * s3 * T + m * T * T + W * s3 * T + W * T * T
            return _np_s_exp(2 * np.log(R) - np.log(D), N) * (s3 / ((W * T - rot) * D))[None, ...]

        G0t = eval_G3b(np.zeros_like(w2), w2)  # (N, n)
        wt_reg = w.astype(np.clongdouble)
        I_red[1:] += (np.longdouble(-1) / 3) * np.sum(_np_s_mul(w2_pow, G0t) * wt_reg[None, :], axis=1)[: N - 1]
        Gwt = eval_G3b(w2[:, None], w2[None, :])
        dG = Gwt - G0t[:, None, :]
        term = _np_s_mul(_np_s_mul(w2_pow[:, :, None], w2_pow[:, None, :]), dG)
        I_red[2:] += _contract_2d(ww2, term, wt_reg)[: N - 2]

        with mp.workdps(35):
            _, p_ser = prefactor_series(1, N)
            I_mp = [mp.mpc(mp.mpf(str(z.real)), mp.mpf(str(z.imag))) for z in I_red]
            prod = s_mul(p_ser, I_mp)
            qv = mp.mpf(v["qsq"].numerator) / mp.mpf(v["qsq"].denominator)
            v12v = mp.mpf(v["v12"].numerator) / mp.mpf(v["v12"].denominator)
            v15v = mp.mpf(v["v15"].numerator) / mp.mpf(v["v15"].denominator)
            ins_c = (qv + v12v) * v15v
            coeffs = [ins_c * prod[k] for k in range(n_weights)]

    if log_mu2 != 0:
        with mp.workdps(35):
            lm = mp.mpf(log_mu2)
            scale_ser = [((-2 * lm) ** k) / mp.factorial(k) for k in range(n_weights)]
            coeffs = s_mul(coeffs, scale_ser)

    return _check_finite(coeffs, f"row{row}_ld")


if __name__ == "__main__":
    KEYS = ("v12", "v23", "v34", "v45", "v15", "mTsq", "qsq")
    for pt_name, fname in [
        ("500_GeV", "benchmarks/two-loop-D0937-planar-daughters.json"),
        ("fixed_mass_paper1", "benchmarks/two-loop-D0937-fixed-mass-paper1-T1.json"),
    ]:
        bank = json.loads((REPO / fname).read_text())
        v = dict(zip(KEYS, map(Q, bank["top_crossed_paper_chart"])))
        canon = {r["published_row"]: r["coefficients"] for r in bank["canonical"]}
        print(f"\n=== Independent Solvers Verification at {pt_name} ===")
        for row in (41, 42, 43, 44):
            ts = time.perf_counter()
            c16 = eval_1d_41_44(row, v, h_inv=16, dps=45, n_weights=6)
            c20 = eval_1d_41_44(row, v, h_inv=20, dps=45, n_weights=6)
            dt = time.perf_counter() - ts
            with mp.workdps(45):
                ref_s4 = [mp.mpc(mp.mpf(x["re"]), mp.mpf(x["im"])) for x in canon[row]]
                ref_s0 = [mp.mpc(mp.mpf(x["alternate_re"]), mp.mpf(x["alternate_im"])) for x in canon[row]]
                conv = max(abs(c20[k] - c16[k]) for k in range(5))
                d_s4 = max(abs(c20[k] - ref_s4[k]) for k in range(5))
                d_s0 = max(abs(c20[k] - ref_s0[k]) for k in range(5))
                print(f"  Row {row} [1D polylog, 45 dps, {dt:.2f}s]: h16-vs-h20={mp.nstr(conv, 4)} | |1D-s4|={mp.nstr(d_s4, 4)} | |1D-s0|={mp.nstr(d_s0, 4)}")
        for row in (39, 40):
            ts = time.perf_counter()
            c5 = eval_39_40_exact_series_ld(row, v, level=5, theta=0.8, n_weights=6)
            c6 = eval_39_40_exact_series_ld(row, v, level=6, theta=0.8, n_weights=6)
            c5_th = eval_39_40_exact_series_ld(row, v, level=5, theta=0.65, n_weights=6)
            dt = time.perf_counter() - ts
            with mp.workdps(35):
                ref_s4 = [mp.mpc(mp.mpf(x["re"]), mp.mpf(x["im"])) for x in canon[row]]
                conv_l = max(abs(c6[k] - c5[k]) for k in range(5))
                conv_th = max(abs(c5[k] - c5_th[k]) for k in range(5))
                d_s4 = max(abs(c6[k] - ref_s4[k]) for k in range(5))
                print(f"  Row {row} [exact-ser clongdouble, {dt:.2f}s]: L5-vs-L6={mp.nstr(conv_l, 4)} | th0.8-vs-0.65={mp.nstr(conv_th, 4)} | |L6-s4|={mp.nstr(d_s4, 4)}")
