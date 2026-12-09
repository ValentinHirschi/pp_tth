#!/usr/bin/env python3
"""
First-principles analytic-reduced 1-loop box integrator (ZERO OneLOop, ZERO COLLIER, ZERO PV).
Evaluates ANY rank <= 3 1-loop box integral in raw measure (1/(16 pi^2)) mu^{2eps} int d^d l / (i pi^{d/2})
through eps^0:
  I(eps) = (1/(16 pi^2)) [ Gamma(2+eps) int_{Delta_3} A0(alpha) mu^{2eps}/Delta^{2+eps}
                         - (1/2) Gamma(1+eps) int_{Delta_3} B2(alpha) mu^{2eps}/Delta^{1+eps} ]

Supports all 4 Class-D open-top box singularity classes:
  - integrate_3t1g     (cut in s_tt > 4 mt^2, complex soft 1/eps pole, zero 1/eps^2)
  - integrate_1t3g     (cut in s_tt > 0, soft-collinear 1/eps^2 + complex 1/eps)
  - integrate_2t2g_fin (no cut, IR-finite)
  - integrate_2t2g_div (no cut, soft-collinear 1/eps^2 + 1/eps)
"""
import math
import numpy as np

_GL_CACHE = {}
def gl01(n):
    if n not in _GL_CACHE:
        x, w = np.polynomial.legendre.leggauss(n)
        _GL_CACHE[n] = (0.5 * (x + 1.0), 0.5 * w)
    return _GL_CACHE[n]

GAMMA_E = 0.577215664901532860606512090082402431
ZETA2 = math.pi**2 / 6.0

GAM1 = np.array([1.0, -GAMMA_E, 0.5 * (GAMMA_E**2 + ZETA2)], dtype=np.complex128)
GAM2 = np.array([1.0, 1.0 - GAMMA_E, 0.5 * (GAMMA_E**2 + ZETA2) - GAMMA_E], dtype=np.complex128)

def mul_laurent_taylor(L, T):
    return np.array([
        L[0] * T[0],
        L[0] * T[1] + L[1] * T[0],
        L[0] * T[2] + L[1] * T[1] + L[2] * T[0],
    ], dtype=np.complex128)

def poly_coeffs_deg3(fn_at_4):
    y0, y1, y2, y3 = fn_at_4
    c0 = y0
    c1 = (-11.0*y0 + 18.0*y1 - 9.0*y2 + 2.0*y3) / 2.0
    c2 = (9.0*y0 - 22.5*y1 + 18.0*y2 - 4.5*y3)
    c3 = (-4.5*y0 + 13.5*y1 - 13.5*y2 + 4.5*y3)
    return c0, c1, c2, c3

def poly_coeffs_deg1(fn_at_2):
    y0, y1 = fn_at_2
    return y0, y1 - y0

def clog_neg_i0(z):
    z = np.asarray(z, dtype=np.complex128)
    mask = (z.imag == 0.0) & (z.real < 0.0)
    if np.any(mask):
        z = z.copy()
        z[mask] = z[mask].real - 1j * 1e-300
    return np.log(z)

def cluster01(x, p=2.0):
    xp = x**p
    omxp = (1.0 - x)**p
    den = xp + omxp
    f = xp / den
    df = p * (x**(p - 1.0)) * ((1.0 - x)**(p - 1.0)) / (den * den)
    return f, df

def int_inv_quad_01(c0, c1, c2):
    """Exact analytic int_0^1 du / (c0 + c1*u + c2*u^2 - i0) for real c0, c1, c2 > 0."""
    disc = c1*c1 - 4.0*c0*c2
    if disc < 0.0:
        sd = math.sqrt(-disc)
        return (2.0 / sd) * (math.atan((2.0*c2 + c1) / sd) - math.atan(c1 / sd)) + 0j
    else:
        sd = math.sqrt(disc)
        u1 = (-c1 - sd) / (2.0 * c2)
        u2 = (-c1 + sd) / (2.0 * c2)
        def ln_pm(x, sign):
            return math.log(x) + 0j if x > 0 else math.log(-x) + 1j * sign * math.pi
        return (1.0 / sd) * (
            (ln_pm(1.0 - u2, -1.0) - ln_pm(-u2, -1.0))
            - (ln_pm(1.0 - u1, +1.0) - ln_pm(-u1, +1.0))
        )

def _phi_k(k, A, Q):
    A = np.broadcast_to(A, Q.shape)
    B = Q - A
    z = B / A
    out = np.empty_like(Q, dtype=np.complex128)
    small = np.abs(z) < 1e-2
    if np.any(small):
        zs = z[small]
        As = A[small]
        s = np.zeros_like(zs)
        zm = np.ones_like(zs)
        for m in range(16):
            s += ((-1)**m) * (m + 1) * zm / (k + m + 1)
            zm = zm * zs
        out[small] = s / (As * As)
    if np.any(~small):
        An = A[~small]; Bn = B[~small]; Qn = Q[~small]
        L = clog_neg_i0(Qn) - np.log(An)
        if k == 1:
            out[~small] = (L - Bn / Qn) / (Bn * Bn)
        elif k == 2:
            out[~small] = (Bn - 2.0 * An * L + An * Bn / Qn) / (Bn**3)
        elif k == 3:
            out[~small] = (0.5 * Bn * Bn - 2.0 * An * Bn + 3.0 * An * An * L - An * An * Bn / Qn) / (Bn**4)
    return out

def _psi_k(k, A, Q):
    A = np.broadcast_to(A, Q.shape)
    B = Q - A
    z = B / A
    out = np.empty_like(Q, dtype=np.complex128)
    small = np.abs(z) < 1e-2
    if np.any(small):
        zs = z[small]
        As = A[small]
        s = np.zeros_like(zs)
        zm = np.ones_like(zs)
        for m in range(16):
            s += ((-1)**m) * zm / (k + m + 2)
            zm = zm * zs
        out[small] = s / As
    if np.any(~small):
        An = A[~small]; Bn = B[~small]; Qn = Q[~small]
        L = clog_neg_i0(Qn) - np.log(An)
        if k == 0:
            out[~small] = (Bn - An * L) / (Bn * Bn)
        elif k == 1:
            out[~small] = (0.5 * Bn * Bn - An * Bn + An * An * L) / (Bn**3)
    return out

def _Tk_laurent(k, C0, C1, Cp, mu2):
    C0 = np.asarray(C0, dtype=np.complex128)
    C1 = np.asarray(C1, dtype=np.complex128)
    Cp = np.asarray(Cp, dtype=np.complex128)
    z = C1 / C0
    small = np.abs(z) < 0.08
    t0 = np.empty_like(C0, dtype=np.complex128)
    t1 = np.empty_like(C0, dtype=np.complex128)
    log_mu = math.log(mu2)
    if np.any(small):
        zs = z[small]; C0s = C0[small]
        L0s = log_mu - clog_neg_i0(C0s)
        s0 = np.zeros_like(zs); s1 = np.zeros_like(zs); zm = np.ones_like(zs)
        Hm1 = 0.0
        for m in range(22):
            if m > 0:
                Hm1 += 1.0 / (m + 1.0)
            coeff = ((-1)**m) * (m + 1.0) / (k + m + 1.0)
            s0 += coeff * zm
            s1 += coeff * Hm1 * zm
            zm = zm * zs
        invC02 = 1.0 / (C0s * C0s)
        t0[small] = invC02 * s0
        t1[small] = invC02 * (s1 + L0s * s0)
    if np.any(~small):
        C0n = C0[~small]; C1n = C1[~small]; Cpn = Cp[~small]
        Lp = log_mu - clog_neg_i0(Cpn)
        L0 = log_mu - clog_neg_i0(C0n)
        u0 = np.zeros_like(C0n); u1 = np.zeros_like(C0n)
        for j in range(k + 1):
            binom = math.comb(k, j)
            pref = binom * ((-C0n) ** (k - j))
            if j == 1:
                q0 = -(Lp - L0)
                q1 = -0.5 * (Lp*Lp - L0*L0)
            else:
                m = float(j - 1)
                Xp = Cpn ** m; X0 = C0n ** m
                d0 = Xp - X0; d1 = Xp * Lp - X0 * L0
                q0 = d0 / m; q1 = d1 / m + d0 / (m * m)
            u0 = u0 + pref * q0
            u1 = u1 + pref * q1
        invC = 1.0 / (C1n ** (k + 1))
        t0[~small] = u0 * invC
        t1[~small] = u1 * invC
    return t0, t1


def int_um_inv_quad_01(c0, c1, c2):
    I0 = int_inv_quad_01(c0, c1, c2)
    Q0 = c0; Q1 = c0 + c1 + c2
    I1 = (math.log(Q1 / Q0) - c1 * I0) / (2.0 * c2)
    I2 = (1.0 - c1 * I1 - c0 * I0) / c2
    I3 = (0.5 - c1 * I2 - c0 * I1) / c2
    return (I0, I1, I2, I3)

def _phi_k_no_invQ(k, A, Q):
    A = np.broadcast_to(A, Q.shape); B = Q - A; z = B / A
    out = np.empty_like(Q, dtype=np.complex128)
    small = np.abs(z) < 1e-2
    if np.any(small):
        zs = z[small]; As = A[small]; Qs = Q[small]
        s = np.zeros_like(zs); zm = np.ones_like(zs)
        for m in range(16):
            s += ((-1)**m) * (m + 1) * zm / (k + m + 1)
            zm = zm * zs
        out[small] = s / (As * As) - 1.0 / (As * Qs)
    if np.any(~small):
        An = A[~small]; Bn = B[~small]; Qn = Q[~small]
        L = clog_neg_i0(Qn) - np.log(An)
        if k == 1:
            out[~small] = (L / Bn - 1.0 / An) / Bn
        elif k == 2:
            out[~small] = (Bn - 2.0 * An * L) / (Bn**3) + (An - Bn) / (An * Bn * Bn)
        elif k == 3:
            out[~small] = (0.5 * Bn * Bn - 2.0 * An * Bn + 3.0 * An * An * L) / (Bn**4) - (An*An - An*Bn + Bn*Bn) / (An * (Bn**3))
    return out


def integrate_3t1g(mt2, s_tt, c24, neg_pv1_sq, neg_pv2_sq, mu2, A0_fn, B2_fn, n_quad=80, eta=0.9):
    """
    Exact analytic-lambda 2D integrator for 3t1g box.
    Splits wb into [0, 0.5*wb_crit] (unsplit _phi_k, zero 1/wb amplification),
    [0.5*wb_crit, wb_crit] (analytic 1/Q subtraction + split u-contour),
    and [wb_crit, 1] (analytic 1/Q subtraction + real axis, eta=0).
    """
    x, wx = gl01(n_quad)
    def q_coeffs(w):
        c0 = mt2 + w*(1.0 - w)*neg_pv2_sq
        c1 = w*(1.0 - w)*(neg_pv1_sq - neg_pv2_sq) - (w*w)*s_tt
        c2 = (w*w)*s_tt
        return c0, c1, c2
    def disc_fn(w):
        c0, c1, c2 = q_coeffs(w)
        return c1*c1 - 4.0*c0*c2

    ws_scan = np.linspace(1e-6, 1.0, 2000)
    ds_scan = np.array([disc_fn(w) for w in ws_scan])
    idx_neg = np.where(ds_scan <= 0)[0]
    if len(idx_neg) > 0:
        lo = ws_scan[idx_neg[-1]]
        hi = ws_scan[min(idx_neg[-1] + 1, len(ws_scan) - 1)]
        for _ in range(60):
            mid = 0.5*(lo + hi)
            if disc_fn(mid) <= 0: lo = mid
            else: hi = mid
        wb_crit = 1.0 - 0.5*(lo + hi)
    else:
        wb_crit = 1.0

    a0_const = A0_fn(np.zeros(1), np.zeros(1), np.zeros(1), np.ones(1))[0]
    I0_f0 = int_inv_quad_01(mt2, -s_tt, s_tt) / c24

    xu, dxu = cluster01(x, 2.0)
    wxu = wx * dxu
    def split_u_contour(um, h_scale):
        u_a = um * xu + 1j * h_scale * um * xu * (1.0 - xu)
        du_a = um * (1.0 + 1j * h_scale * (1.0 - 2.0 * xu))
        u_b = um + (1.0 - um) * xu - 1j * h_scale * (1.0 - um) * xu * (1.0 - xu)
        du_b = (1.0 - um) * (1.0 - 1j * h_scale * (1.0 - 2.0 * xu))
        return np.concatenate([u_a, u_b]), np.concatenate([wxu * du_a, wxu * du_b])

    u0, wdu0 = split_u_contour(0.5, eta)
    Q0 = mt2 - u0 * (1.0 - u0) * s_tt
    L0 = math.log(mu2) + clog_neg_i0(Q0) - 2.0 * math.log(c24)
    I0_f1 = np.sum(wdu0 * (L0 - GAMMA_E) / (c24 * Q0))

    c_m1 = -0.5 * a0_const * I0_f0
    c_0 = -0.5 * a0_const * I0_f1

    frac, dfrac = cluster01(x, 3.0)
    u4_pts = np.array([0.0, 1.0/3.0, 2.0/3.0, 1.0], dtype=np.complex128)

    def run_wb_interval(wb_a, wb_b, is_cut_region, split_invQ):
        wb_arr = wb_a + (wb_b - wb_a) * frac
        dwb_arr = (wb_b - wb_a) * dfrac
        acc = 0.0 + 0.0j
        for i_wb in range(n_quad):
            wb = wb_arr[i_wb]; w = 1.0 - wb
            wt_wb = wx[i_wb] * dwb_arr[i_wb]
            c0, c1, c2 = q_coeffs(w)
            Im = int_um_inv_quad_01(c0, c1, c2)
            A = c24 * wb
            acc += wt_wb * a0_const * (w * Im[0] / c24 - I0_f0) / wb
            if is_cut_region:
                sd = math.sqrt(max(0.0, c1*c1 - 4.0*c0*c2))
                u1 = (-c1 - sd) / (2.0 * c2)
                u2 = (-c1 + sd) / (2.0 * c2)
                um = max(0.05, min(0.95, 0.5 * (u1 + u2)))
                u, wdu = split_u_contour(um, eta)
            else:
                um = -c1 / (2.0 * c2) if c2 > 0 else 0.5
                if 0.02 < um < 0.98:
                    u_a = um * xu; u_b = um + (1.0 - um) * xu
                    u = np.concatenate([u_a, u_b]).astype(np.complex128)
                    wdu = np.concatenate([wxu * um, wxu * (1.0 - um)]).astype(np.complex128)
                else:
                    u = x.astype(np.complex128)
                    wdu = wx.astype(np.complex128)
            Q = c0 + c1 * u + c2 * u * u
            lams = [0.0, 1.0/3.0, 2.0/3.0, 1.0]
            A0_vals = [A0_fn(l*w*u, np.full_like(u, l*wb), l*w*(1.0-u), np.full_like(u, 1.0 - l)) for l in lams]
            _, a1, a2, a3 = poly_coeffs_deg3(A0_vals)
            if split_invQ:
                sum_a123_u4 = A0_fn(w*u4_pts, np.full(4, wb), w*(1.0 - u4_pts), np.zeros(4)) - a0_const
                p0, p1, p2, p3 = poly_coeffs_deg3(sum_a123_u4)
                pole_k123 = (p0*Im[0] + p1*Im[1] + p2*Im[2] + p3*Im[3]) / A
                rem_k123 = np.sum(wdu * (
                    a1 * _phi_k_no_invQ(1, A, Q)
                    + a2 * _phi_k_no_invQ(2, A, Q)
                    + a3 * _phi_k_no_invQ(3, A, Q)
                ))
                k123 = pole_k123 + rem_k123
            else:
                k123 = np.sum(wdu * (a1 * _phi_k(1, A, Q) + a2 * _phi_k(2, A, Q) + a3 * _phi_k(3, A, Q)))
            B2_vals = [B2_fn(l*w*u, np.full_like(u, l*wb), l*w*(1.0-u), np.full_like(u, 1.0 - l)) for l in (0.0, 1.0)]
            b0, b1 = poly_coeffs_deg1(B2_vals)
            b2 = np.sum(wdu * (b0 * _psi_k(0, A, Q) + b1 * _psi_k(1, A, Q)))
            acc += wt_wb * w * (k123 - 0.5 * b2)
        return acc

    c_0 += run_wb_interval(0.0, 0.5 * wb_crit, True, False)
    c_0 += run_wb_interval(0.5 * wb_crit, wb_crit, True, True)
    if wb_crit < 1.0 - 1e-15:
        c_0 += run_wb_interval(wb_crit, 1.0, False, True)
    return np.array([0.0, c_m1, c_0], dtype=np.complex128) / (16.0 * math.pi**2)


def integrate_1t3g(mt2, neg_q2, c13, s_tt, mu2, A0_fn, B2_fn, n_quad=64, eta=0.7):
    """
    Exact analytic-t 2D integrator for 1t3g box.
    Uses p=2.0 endpoint clustering (resolving both (0,0) and (1,1) corners while keeping interior smooth!).
    """
    x, wx = gl01(n_quad)
    xc, dxc = cluster01(x, 2.0)
    wxc = wx * dxc
    W2c = wxc[:, None] * wxc[None, :]
    W1c = wxc

    # For 1D v1 integral (smooth interior pole at mt2/s_tt), use unclustered GL!
    def C1t(wb):
        return (1.0 - wb) * c13 + wb * (neg_q2 + s_tt)
    def eval_a0123(r, wb):
        a1 = r * (1.0 - wb); a2 = r * wb; omr = 1.0 - r
        vals = [A0_fn(a1, a2, omr * tv, omr * (1.0 - tv)) for tv in (0.0, 1.0/3.0, 2.0/3.0, 1.0)]
        return poly_coeffs_deg3(vals)
    def eval_b01(r, wb):
        a1 = r * (1.0 - wb); a2 = r * wb; omr = 1.0 - r
        vals = [B2_fn(a1, a2, omr * tv, omr * (1.0 - tv)) for tv in (0.0, 1.0)]
        return poly_coeffs_deg1(vals)

    part1 = np.zeros(3, dtype=np.complex128)
    # Sector A: r clustered (p=2), u clustered (p=2)
    r2 = xc[:, None]; u2 = xc[None, :]
    v2 = u2 + 1j * eta * u2 * (1.0 - u2)
    dv2 = 1.0 + 1j * eta * (1.0 - 2.0 * u2)
    wb_A = r2 * v2
    C0A = (1.0 - wb_A)**2 * mt2 - (1.0 - r2) * v2 * s_tt
    a0_A = A0_fn(r2 * (1.0 - wb_A), r2 * wb_A, np.zeros_like(r2), 1.0 - r2)
    f0_A = dv2 * a0_A / (C1t(wb_A) * C0A)

    # Exact boundary r=0 in Sector A: C0A_0 = mt2 - v * s_tt (linear in v -> exact analytic 1D!)
    # Use unclustered GL on wide contour v1 = x + i*eta*x*(1-x) for 15-digit accuracy on f0_A0 and f1_A0,
    # AND evaluate f0_A0_cl at xc for pointwise subtraction in the 2D integral!
    v1_u = x + 1j * eta * x * (1.0 - x)
    dv1_u = 1.0 + 1j * eta * (1.0 - 2.0 * x)
    C0A_0_u = mt2 - v1_u * s_tt
    a0_const = A0_fn(np.zeros(1), np.zeros(1), np.zeros(1), np.ones(1))[0]
    f0_A0_u = dv1_u * a0_const / (c13 * C0A_0_u)
    f1_A0_u = f0_A0_u * (math.log(mu2) - clog_neg_i0(C0A_0_u))

    v1_c = xc + 1j * eta * xc * (1.0 - xc)
    dv1_c = 1.0 + 1j * eta * (1.0 - 2.0 * xc)
    C0A_0_c = mt2 - v1_c * s_tt
    f0_A0_c = dv1_c * a0_const / (c13 * C0A_0_c)

    part1[1] += np.sum(wx * (-f0_A0_u / 2.0))
    part1[2] += np.sum(wx * (-f1_A0_u / 2.0)) + np.sum(W2c * (f0_A - f0_A0_c[None, :]) / r2)

    # Sector B (STRICTLY NEGATIVE C0B -> NO CONTOUR!): p=3 clustering for smooth ln(x) AND (1,1) corner!
    xc3, dxc3 = cluster01(x, 3.0)
    wxc3 = wx * dxc3
    W2c3 = wxc3[:, None] * wxc3[None, :]

    def eval_fB(wb_, v_):
        r_ = wb_ * v_
        C0B = v_ * (1.0 - wb_)**2 * mt2 - (1.0 - wb_ * v_) * s_tt
        a0_ = A0_fn(r_ * (1.0 - wb_), r_ * wb_, np.zeros_like(r_), 1.0 - r_)
        LB = math.log(mu2) - clog_neg_i0(C0B)
        g0 = a0_ / (C1t(wb_) * C0B)
        return g0, g0 * LB, 0.5 * g0 * LB * LB

    wb_B = xc3[:, None]; v_B = xc3[None, :]
    g0, g1, g2 = eval_fB(wb_B, v_B)
    g0_x0, g1_x0, _ = eval_fB(xc3, np.zeros_like(xc3))
    g0_0y, g1_0y, _ = eval_fB(np.zeros_like(xc3), xc3)
    g0_00, g1_00, g2_00 = [z[0] for z in eval_fB(np.zeros(1), np.zeros(1))]

    a_p, b_p = 2.0, 1.0
    part1[0] += g0_00 / (a_p * b_p)
    part1[1] += (
        g1_00 / (a_p * b_p)
        - np.sum(wxc3 * (g0_x0 - g0_00) / xc3) / b_p
        - np.sum(wxc3 * (g0_0y - g0_00) / xc3) / a_p
    )
    part1[2] += (
        g2_00 / (a_p * b_p)
        - np.sum(wxc3 * ((g1_x0 - g1_00) - a_p * np.log(xc3) * (g0_x0 - g0_00)) / xc3) / b_p
        - np.sum(wxc3 * ((g1_0y - g1_00) - b_p * np.log(xc3) * (g0_0y - g0_00)) / xc3) / a_p
        + np.sum(W2c3 * (g0 - g0_x0[:, None] - g0_0y[None, :] + g0_00) / (xc3[:, None] * xc3[None, :]))
    )

    # Part II: -Cp^{-1-eps} (strictly positive everywhere!)
    r_p2 = xc[:, None]; wb_p2 = xc[None, :]
    Cp = r_p2 * (1.0 - wb_p2)**2 * mt2 + (1.0 - r_p2) * ((1.0 - wb_p2)*c13 + wb_p2*neg_q2)
    a0_p2 = A0_fn(r_p2 * (1.0 - wb_p2), r_p2 * wb_p2, np.zeros_like(r_p2), 1.0 - r_p2)
    f0_p2 = -a0_p2 / (C1t(wb_p2) * Cp)
    Cp0 = (1.0 - xc) * c13 + xc * neg_q2
    f0_p2_0 = -a0_const / (C1t(xc) * Cp0)
    f1_p2_0 = f0_p2_0 * (math.log(mu2) - np.log(Cp0))
    part2 = np.array([
        0.0,
        np.sum(W1c * (-f0_p2_0)),
        np.sum(W1c * (-f1_p2_0)) + np.sum(W2c * (f0_p2 - f0_p2_0[None, :]) / r_p2),
    ], dtype=np.complex128)
    k0_total = mul_laurent_taylor(part1 + part2, GAM1)

    # Part III: k = 1, 2, 3
    part3 = np.zeros(3, dtype=np.complex128)
    C0_A_full = r2 * C0A; C1_A_full = (1.0 - r2) * C1t(wb_A); Cp_A_full = C0_A_full + C1_A_full
    _, a1A, a2A, a3A = eval_a0123(r2, wb_A)
    sA = np.zeros_like(C0_A_full)
    for k_idx, ak in [(1, a1A), (2, a2A), (3, a3A)]:
        tk0, _ = _Tk_laurent(k_idx, C0_A_full, C1_A_full, Cp_A_full, mu2)
        sA = sA + ak * tk0
    part3[2] += np.sum(W2c * dv2 * (1.0 - r2) * sA)

    wb_3 = xc3[:, None]; v_3 = xc3[None, :]; r_3 = wb_3 * v_3
    C0_3 = wb_3 * (v_3 * (1.0 - wb_3)**2 * mt2 - (1.0 - r_3) * s_tt)
    C1_3 = (1.0 - r_3) * C1t(wb_3); Cp_3 = C0_3 + C1_3
    _, a1B, a2B, a3B = eval_a0123(r_3, wb_3)
    h0_B = np.zeros_like(C0_3)
    for k_idx, ak in [(1, a1B), (2, a2B), (3, a3B)]:
        tk0, _ = _Tk_laurent(k_idx, C0_3, C1_3, Cp_3, mu2)
        h0_B = h0_B + ak * tk0
    h0_B = (1.0 - r_3) * h0_B

    C0_30 = -xc3 * s_tt + 0j; C1_30 = C1t(xc3) + 0j; Cp_30 = C0_30 + C1_30
    _, a1B0, a2B0, a3B0 = eval_a0123(np.zeros_like(xc3), xc3)
    h0_B0 = np.zeros_like(C0_30); h1_B0 = np.zeros_like(C0_30)
    for k_idx, ak in [(1, a1B0), (2, a2B0), (3, a3B0)]:
        tk0, tk1 = _Tk_laurent(k_idx, C0_30, C1_30, Cp_30, mu2)
        h0_B0 = h0_B0 + ak * tk0; h1_B0 = h1_B0 + ak * tk1
    h1_B0 = h1_B0 - np.log(xc3) * h0_B0

    part3[1] += np.sum(wxc3 * (-h0_B0))
    part3[2] += np.sum(wxc3 * (-h1_B0)) + np.sum(W2c3 * (h0_B - h0_B0[:, None]) / v_3)
    k123_total = mul_laurent_taylor(part3, GAM2)

    # Part IV: B2
    b0A, b1A = eval_b01(r2, wb_A)
    log_rat_A = clog_neg_i0(Cp_A_full) - clog_neg_i0(C0_A_full)
    b2_A = np.sum(W2c * r2 * dv2 * (1.0 - r2) * (
        b0A * log_rat_A / C1_A_full + b1A * (C1_A_full - C0_A_full * log_rat_A) / (C1_A_full**2)
    ))
    b0B, b1B = eval_b01(r_3, wb_3)
    log_rat_B = clog_neg_i0(Cp_3) - clog_neg_i0(C0_3)
    b2_B = np.sum(W2c3 * wb_3 * (1.0 - r_3) * (
        b0B * log_rat_B / C1_3 + b1B * (C1_3 - C0_3 * log_rat_B) / (C1_3**2)
    ))
    b2_total = np.array([0.0, 0.0, -0.5 * (b2_A + b2_B)], dtype=np.complex128)
    return (k0_total + k123_total + b2_total) / (16.0 * math.pi**2)


def integrate_2t2g_fin(mt2, neg_q2, c13, c24, mu2, A0_fn, B2_fn, n_quad=36):
    x, wx = gl01(n_quad)
    W3 = wx[:, None, None] * wx[None, :, None] * wx[None, None, :]
    tot_A0 = 0.0 + 0.0j; tot_B2 = 0.0 + 0.0j
    s1 = x[:, None, None]; s2 = x[None, :, None]; s3 = x[None, None, :]
    r_c = s1**3; dr_c = 3.0 * s1**2
    t_c = s2**3; dt_c = 3.0 * s2**2
    for is_left in (True, False):
        if is_left:
            v = 1.0 - s3**3; dv = 3.0 * s3**2
        else:
            v = s3**3; dv = 3.0 * s3**2
        for lam_max in (True, False):
            if lam_max:
                lam = r_c; p = r_c * t_c; ls = 1.0; ps = t_c
            else:
                p = r_c; lam = r_c * t_c; ls = t_c; ps = 1.0
            u = 0.5 * p if is_left else (1.0 - 0.5 * p)
            if is_left:
                D_r = r_c * (ls*ls) * mt2 + ((1.0 - lam)**2) * 0.5 * ps * (1.0 - u) * neg_q2 + (1.0 - lam) * ls * (u * v * c13 + (1.0 - u) * (1.0 - v) * c24)
            else:
                D_r = r_c * (ls*ls) * mt2 + ((1.0 - lam)**2) * u * 0.5 * ps * neg_q2 + (1.0 - lam) * ls * (u * v * c13 + (1.0 - u) * (1.0 - v) * c24)
            a1, a2, a3, a4 = (1.0 - lam)*u, (1.0 - lam)*(1.0 - u), lam*v, lam*(1.0 - v)
            A0 = A0_fn(a1, a2, a3, a4); B2 = B2_fn(a1, a2, a3, a4)
            tot_A0 += np.sum(W3 * 0.5 * ls * (1.0 - lam) * dr_c * dt_c * dv * A0 / (D_r * D_r))
            tot_B2 += np.sum(W3 * 0.5 * r_c * ls * (1.0 - lam) * dr_c * dt_c * dv * B2 / D_r)
    return np.array([0.0, 0.0, (tot_A0 - 0.5 * tot_B2) / (16.0 * math.pi**2)], dtype=np.complex128)


def integrate_2t2g_div(mt2, neg_q2, c13, c24, mu2, A0_fn, B2_fn, n_quad=32):
    x, wx = gl01(n_quad)
    W3 = wx[:, None, None] * wx[None, :, None] * wx[None, None, :]
    W2 = wx[:, None] * wx[None, :]
    W1 = wx
    p_pow = 3.0; s_1d = x; x_cl = s_1d ** p_pow

    def eval_reg_quad(u_min, u_max, v_min, v_max):
        du = u_max - u_min; dv = v_max - v_min
        lam = x[:, None, None]; u = u_min + du * x[None, :, None]; v = v_min + dv * x[None, None, :]
        Qv = mt2 + v * (1.0 - v) * neg_q2
        D = lam * Qv + (1.0 - lam) * (u * v * c13 + (1.0 - u) * (1.0 - v) * c24)
        a1, a2, a3, a4 = (1.0 - lam)*u, (1.0 - lam)*(1.0 - u), lam*v, lam*(1.0 - v)
        A0 = A0_fn(a1, a2, a3, a4)
        f0 = du * dv * (1.0 - lam) * A0 / (D * D)
        u0 = u_min + du * x[:, None]; v0 = v_min + dv * x[None, :]
        D0 = u0 * v0 * c13 + (1.0 - u0) * (1.0 - v0) * c24
        A0_0 = A0_fn(u0, 1.0 - u0, np.zeros_like(u0), np.zeros_like(u0))
        f0_0 = du * dv * A0_0 / (D0 * D0)
        f1_0 = f0_0 * np.log(mu2 / D0)
        c_m1 = np.sum(W2 * (-f0_0))
        c_0 = np.sum(W2 * (-f1_0)) + np.sum(W3 * (f0 - f0_0[None, :, :]) / lam)
        B2 = B2_fn(a1, a2, a3, a4)
        b2_val = np.sum(W3 * du * dv * (1.0 - lam) * B2 / D)
        return np.array([0.0, c_m1, c_0], dtype=np.complex128), b2_val

    def eval_sing_quad(is_Q3):
        def map_uv(p, q):
            return (0.5 * p, 1.0 - 0.5 * q) if is_Q3 else (1.0 - 0.5 * p, 0.5 * q)
        def D_div_r(r, lam_s, p_s, q_s):
            u, v = map_uv(r * p_s, r * q_s)
            Qv = mt2 + v * (1.0 - v) * neg_q2
            lin = (0.5 * p_s * v * c13 + 0.5 * (1.0 - u) * q_s * c24) if is_Q3 else (0.5 * u * q_s * c13 + 0.5 * p_s * (1.0 - v) * c24)
            return lam_s * Qv + (1.0 - r * lam_s) * lin

        tot = np.zeros(3, dtype=np.complex128); b2_tot = 0.0 + 0.0j
        r = x[:, None, None]; ps = x[None, :, None]; qs = x[None, None, :]
        D1 = D_div_r(r, np.ones_like(r), ps, qs)
        u, v = map_uv(r * ps, r * qs)
        A0 = A0_fn((1.0 - r)*u, (1.0 - r)*(1.0 - u), r*v, r*(1.0 - v))
        f0 = 0.25 * (1.0 - r) * A0 / (D1 * D1)
        ps2 = x[:, None]; qs2 = x[None, :]
        D1_0 = D_div_r(np.zeros_like(ps2), np.ones_like(ps2), ps2, qs2)
        u0, v0 = map_uv(np.zeros_like(ps2), np.zeros_like(qs2))
        A0_0 = A0_fn(u0, 1.0 - u0, np.zeros_like(u0), np.zeros_like(u0))
        f0_0 = 0.25 * A0_0 / (D1_0 * D1_0)
        f1_0 = f0_0 * np.log(mu2 / D1_0)
        tot[1] += np.sum(W2 * (-f0_0 / 2.0))
        tot[2] += np.sum(W2 * (-f1_0 / 2.0)) + np.sum(W3 * (f0 - f0_0[None, :, :]) / r)
        B2 = B2_fn((1.0 - r)*u, (1.0 - r)*(1.0 - u), r*v, r*(1.0 - v))
        b2_tot += np.sum(W3 * 0.25 * r * (1.0 - r) * B2 / D1)

        for is_pmax in (True, False):
            def eval_f_s23(rv, lsv, ov):
                if is_pmax:
                    D = D_div_r(rv, lsv, np.ones_like(rv), ov); u_, v_ = map_uv(rv, rv * ov)
                else:
                    D = D_div_r(rv, lsv, ov, np.ones_like(rv)); u_, v_ = map_uv(rv * ov, rv)
                lam_ = rv * lsv
                A0_ = A0_fn((1.0 - lam_)*u_, (1.0 - lam_)*(1.0 - u_), lam_*v_, lam_*(1.0 - v_))
                L = np.log(mu2 / D)
                g0 = 0.25 * (1.0 - lam_) * A0_ / (D * D)
                return g0, g0 * L, 0.5 * g0 * L * L, D, u_, v_, lam_

            rv = x_cl[:, None, None]; lsv = x_cl[None, :, None]; ov = x[None, None, :]
            g0, g1, g2, D, u_, v_, lam_ = eval_f_s23(rv, lsv, ov)
            lsv2 = x_cl[:, None]; ov2 = x[None, :]
            g0_0y, g1_0y, _, _, _, _, _ = eval_f_s23(np.zeros_like(lsv2), lsv2, ov2)
            rv2 = x_cl[:, None]
            g0_x0, g1_x0, _, _, _, _, _ = eval_f_s23(rv2, np.zeros_like(rv2), ov2)
            ov1 = x
            g0_00, g1_00, g2_00, _, _, _, _ = eval_f_s23(np.zeros_like(ov1), np.zeros_like(ov1), ov1)

            a_p, b_p = 2.0, 1.0
            s2_col = s_1d[:, None]
            tot[0] += np.sum(W1 * g0_00 / (a_p * b_p))
            tot[1] += (
                np.sum(W1 * g1_00 / (a_p * b_p))
                - np.sum(W2 * p_pow * (g0_x0 - g0_00[None, :]) / s2_col) / b_p
                - np.sum(W2 * p_pow * (g0_0y - g0_00[None, :]) / s2_col) / a_p
            )
            tot[2] += (
                np.sum(W1 * g2_00 / (a_p * b_p))
                - np.sum(W2 * p_pow * ((g1_x0 - g1_00[None, :]) - a_p * np.log(rv2) * (g0_x0 - g0_00[None, :])) / s2_col) / b_p
                - np.sum(W2 * p_pow * ((g1_0y - g1_00[None, :]) - b_p * np.log(lsv2) * (g0_0y - g0_00[None, :])) / s2_col) / a_p
                + np.sum(W3 * (p_pow * p_pow) * (g0 - g0_x0[:, None, :] - g0_0y[None, :, :] + g0_00[None, None, :]) / (s_1d[:, None, None] * s_1d[None, :, None]))
            )
            rv_s = x[:, None, None]; lsv_s = x[None, :, None]; ov_s = x[None, None, :]
            _, _, _, D_s, u_s, v_s, lam_s = eval_f_s23(rv_s, lsv_s, ov_s)
            B2_ = B2_fn((1.0 - lam_s)*u_s, (1.0 - lam_s)*(1.0 - u_s), lam_s*v_s, lam_s*(1.0 - v_s))
            b2_tot += np.sum(W3 * 0.25 * rv_s * (1.0 - lam_s) * B2_ / D_s)
        return tot, b2_tot

    tot_A0 = np.zeros(3, dtype=np.complex128); tot_B2 = 0.0 + 0.0j
    for (umin, umax, vmin, vmax) in [(0.0, 0.5, 0.0, 0.5), (0.5, 1.0, 0.5, 1.0)]:
        a0_q, b2_q = eval_reg_quad(umin, umax, vmin, vmax)
        tot_A0 += a0_q; tot_B2 += b2_q
    for is_Q3 in (True, False):
        a0_q, b2_q = eval_sing_quad(is_Q3)
        tot_A0 += a0_q; tot_B2 += b2_q

    A0_part = mul_laurent_taylor(tot_A0, GAM2)
    B2_part = np.array([0.0, 0.0, -0.5 * tot_B2], dtype=np.complex128)
    return (A0_part + B2_part) / (16.0 * math.pi**2)


if __name__ == "__main__":
    mt2 = 173.3**2; s_tt = 138000.0; neg_q2 = 81723.0; c13 = 95000.0; c24 = 75000.0; mu2 = mt2
    one = lambda a1, a2, a3, a4: np.ones_like(a1, dtype=np.complex128)
    zero = lambda a1, a2, a3, a4: np.zeros_like(a1, dtype=np.complex128)
    poly3 = lambda a1, a2, a3, a4: 1.0 + 2.3*a1 - 1.7*a2 + 3.1*a3*a4 + 0.9*a1*a2*a3 - 2.1*(a3**3) + 1.4*(a4**2)*a1
    poly1 = lambda a1, a2, a3, a4: (0.5 + 1.2*a1 - 0.8*a2 + 0.4*a3) * 1e4

    # Check ALL 4 families on rank-3 polynomial (two distinct quadrature/contour configs)!
    r3a = integrate_3t1g(mt2, s_tt, c24, neg_q2, 0.0, mu2, poly3, poly1, n_quad=64, eta=0.6)
    r3b = integrate_3t1g(mt2, s_tt, c24, neg_q2, 0.0, mu2, poly3, poly1, n_quad=80, eta=1.1)
    print("3t1g   rank-3 rel diffs:", [abs(r3a[i]-r3b[i])/max(abs(r3b[i]), 1e-30) for i in range(3)])

    r1a = integrate_1t3g(mt2, neg_q2, c13, s_tt, mu2, poly3, poly1, n_quad=64, eta=0.6)
    r1b = integrate_1t3g(mt2, neg_q2, c13, s_tt, mu2, poly3, poly1, n_quad=80, eta=1.1)
    print("1t3g   rank-3 rel diffs:", [abs(r1a[i]-r1b[i])/max(abs(r1b[i]), 1e-30) for i in range(3)])

    rfa = integrate_2t2g_fin(mt2, neg_q2, c13, c24, mu2, poly3, poly1, n_quad=28)
    rfb = integrate_2t2g_fin(mt2, neg_q2, c13, c24, mu2, poly3, poly1, n_quad=36)
    print("2t2gf  rank-3 rel diffs:", [abs(rfa[i]-rfb[i])/max(abs(rfb[i]), 1e-30) for i in range(3)])

    r2a = integrate_2t2g_div(mt2, neg_q2, c13, c24, mu2, poly3, poly1, n_quad=24)
    r2b = integrate_2t2g_div(mt2, neg_q2, c13, c24, mu2, poly3, poly1, n_quad=32)
    print("2t2gd  rank-3 rel diffs:", [abs(r2a[i]-r2b[i])/max(abs(r2b[i]), 1e-30) for i in range(3)])
