"""Step 4: Independent integration of the native Rust pre-IBP CDR-HV polynomials
(exported by target/release/examples/evanescent_cartesian) through eps^2.

Integrates all 26 heavy-top graphs (open_H, compton_R1, compton_R2, triangle_R1,
triangle_R2, triangle_S, box) at BOTH archived 500 GeV and authors 1 TeV through
eps^2 (yielding BOTH Delta V_1 and Delta V_2 at mu=mt and mu^2=1 GeV^2!), and
compares class-by-class against the 100% independent Python Clifford+Feynman engine
from Steps 2 and 3.
"""

import json
import math
import time
from collections import defaultdict
from pathlib import Path
import numpy as np

from step2_clifford_20graphs import ROOT, WORKDIR, NATIVE_DIR, PI, LOOP, gamma1_series, gauss_legendre
from step3_box_6graphs import xi_moments_analytic

DOUBLE_FACT = {0: 1.0, 2: 1.0, 4: 3.0}
CLASS_MAP = {
    "open_H": ["D039", "D044", "D111", "D119", "D153", "D158"],
    "compton_R1": ["D114", "D122", "D129", "D135"],
    "compton_R2": ["D107", "D126", "D142", "D145"],
    "triangle_R1": ["D063", "D066"],
    "triangle_R2": ["D049", "D052"],
    "triangle_S": ["D040", "D041"],
    "box": ["D104", "D105", "D112", "D113", "D120", "D121"],
}
GRAPH_TO_CLASS = {g: c for c, gs in CLASS_MAP.items() for g in gs}


def series_mul(a, b, out_len):
    """Multiply Laurent/Taylor series represented as dicts {power: value}."""
    res = defaultdict(complex)
    for pa, va in a.items():
        for pb, vb in b.items():
            if pa + pb <= out_len:
                res[pa + pb] += va * vb
    return dict(res)


def pochhammer_neg_eps(b):
    """(-eps)_b as dict {eps_power: coeff}."""
    if b == 0:
        return {0: 1.0}
    if b == 1:
        return {1: -1.0}
    if b == 2:
        return {1: -1.0, 2: 1.0}
    raise ValueError(f"Unsupported mu2 power b={b}")


def gamma_ratio_series(m_int):
    """Exact Laurent series of Gamma(m_int + eps) / Gamma(1 + eps) through eps^3!
    m_int in {-2, -1, 0, 1, 2}.
    """
    if m_int == 2:
        return {0: 1.0, 1: 1.0}
    if m_int == 1:
        return {0: 1.0}
    if m_int == 0:
        return {-1: 1.0}
    if m_int == -1:
        # 1 / (eps (eps - 1)) = -(1/eps) * (1 + eps + eps^2 + eps^3 + ...)
        return {-1: -1.0, 0: -1.0, 1: -1.0, 2: -1.0, 3: -1.0}
    if m_int == -2:
        # 1 / (eps (eps - 1) (eps - 2)) = (1/(2 eps)) * (1 + eps + eps^2 + ...)(1 + eps/2 + eps^2/4 + ...)
        # = 1/(2 eps) * (1 + 3/2 eps + 7/4 eps^2 + 15/8 eps^3 + ...)
        return {-1: 0.5, 0: 0.75, 1: 0.875, 2: 0.9375, 3: 0.96875}
    raise ValueError(f"Unsupported m_int={m_int}")


def prefactor_series(N, r_tuple, b):
    """Exact Laurent series of:
      (-1)^N * (-1)^{r0/2} * prod((r_mu-1)!!) / 2^R * (-eps)_b * Gamma(N - 2 - R - b + eps) / Gamma(1 + eps)
    where R = sum(r_tuple)//2.
    """
    if any(r % 2 != 0 for r in r_tuple):
        return {}
    R = sum(r_tuple) // 2
    sgn = ((-1) ** N) * ((-1) ** (r_tuple[0] // 2))
    df = 1.0
    for r in r_tuple:
        df *= DOUBLE_FACT[r]
    num = sgn * df / (2.0 ** R)
    m_int = N - 2 - R - b
    s = series_mul(pochhammer_neg_eps(b), gamma_ratio_series(m_int), 3)
    return {p: num * v for p, v in s.items() if abs(v) > 0}


def expand_shifted_monomials(terms, N):
    """Given graph terms [(powers=(a0,a1,a2,a3,b), [c0,c1,c2,c3])], shift k = q - Q
    and group by (m_int = N - 2 - R - b, q_powers = (p0, p1, p2, p3)) -> Laurent dict in eps!
    Here q_powers multiplies (-Q0)^p0 (-Q1)^p1 (-Q2)^p2 (-Q3)^p3 * Delta^{-(m_int + eps)}.
    """
    # Notice: each term has c_poly(eps) = sum_{e=0}^3 c_e eps^e.
    # For each (r0, r1, r2, r3) even with 0 <= r_mu <= a_mu:
    #   factor = prod binom(a_mu, r_mu) * (-Q)^p
    #   times prefactor_series(N, r_tuple, b) * c_poly(eps)
    grouped = defaultdict(lambda: defaultdict(complex))
    for powers, series_pairs in terms:
        a0, a1, a2, a3, b = powers
        c_poly = {e: complex(z[0], z[1]) for e, z in enumerate(series_pairs)}
        for r0 in range(0, a0 + 1, 2):
            b0 = math.comb(a0, r0)
            for r1 in range(0, a1 + 1, 2):
                b1 = b0 * math.comb(a1, r1)
                for r2 in range(0, a2 + 1, 2):
                    b2 = b1 * math.comb(a2, r2)
                    for r3 in range(0, a3 + 1, 2):
                        b3 = b2 * math.comb(a3, r3)
                        R = (r0 + r1 + r2 + r3) // 2
                        m_int = N - 2 - R - b
                        pf = prefactor_series(N, (r0, r1, r2, r3), b)
                        if not pf:
                            continue
                        prod_s = series_mul(c_poly, pf, 3)
                        q_pow = (a0 - r0, a1 - r1, a2 - r2, a3 - r3)
                        key = (m_int, q_pow)
                        for p, v in prod_s.items():
                            grouped[key][p] += b3 * v
    return {k: dict(v) for k, v in grouped.items()}


def integrate_N2_bubble(r_vecs, grouped, N_quad=128):
    """Integrate 1-simplex (x0=1-t, x1=t) for N=2 massive bubble (m=1)."""
    diff = r_vecs[0] - r_vecs[1]
    s = float(diff[0] ** 2 - np.dot(diff[1:], diff[1:]))
    t, wt = gauss_legendre(N_quad)
    if s > 4.0:
        kk = 1.5 / max(abs(s), 1.0)
        slope = -s + 2.0 * s * t
        im = -kk * t * (1.0 - t) * slope
        x = t + 1j * im
        dx = 1.0 + 1j * (-kk * ((1.0 - 2.0 * t) * slope + 2.0 * s * t * (1.0 - t)))
    else:
        x = t.astype(np.complex128)
        dx = np.ones_like(x)
    Delta = 1.0 - s * x * (1.0 - x)
    logD = np.log(np.abs(Delta)) + 1j * np.arctan2(np.minimum(Delta.imag, -0.0), Delta.real)
    # Q(x) = (1-x)*r0 + x*r1 -> shape (4, N)
    Q = (1.0 - x)[None, :] * r_vecs[0][:, None] + x[None, :] * r_vecs[1][:, None]
    mQ = -Q
    mlog = -logD
    fe = [np.ones_like(mlog), mlog, 0.5 * mlog**2, (mlog**3) / 6.0]

    raw = defaultdict(complex)
    for (m_int, (p0, p1, p2, p3)), coeff_s in grouped.items():
        q_mon = (mQ[0] ** p0) * (mQ[1] ** p1) * (mQ[2] ** p2) * (mQ[3] ** p3)
        d_pow = Delta ** (-m_int)
        base = wt * dx * q_mon * d_pow
        for e_c, v_c in coeff_s.items():
            for k in range(4):
                if e_c + k <= 2:
                    raw[e_c + k] += v_c * np.sum(base * fe[k])
    return dict(raw)


def integrate_N3_triangle(r_vecs, grouped, N_quad=128):
    """Integrate 2-simplex (x0=1-r, x1=r*(1-z), x2=r*z) for N=3 massive triangle (m=1)."""
    S = np.zeros((3, 3), dtype=np.float64)
    for i in range(3):
        for j in range(3):
            diff = r_vecs[i] - r_vecs[j]
            S[i, j] = diff[0] ** 2 - np.dot(diff[1:], diff[1:])

    # Pick vertex a_i that has the largest threshold edges so S[a_i, c_i], S[a_i, d_i] carry thresholds cleanly!
    # Check which pairs exceed 4.0:
    thr_pairs = [(i, j) for i in range(3) for j in range(i + 1, 3) if S[i, j] > 4.0]
    if len(thr_pairs) == 2:
        # Common vertex of both threshold edges -> make it vertex 0 (x_a = 1-r)!
        common = set(thr_pairs[0]) & set(thr_pairs[1])
        a_i = next(iter(common))
        rem = [i for i in range(3) if i != a_i]
        c_i, d_i = rem[0], rem[1]
        crossing = False
        has_thr = True
    elif len(thr_pairs) == 1:
        # Put threshold edge as (a_i, d_i) with S[a_i, c_i] < 4 -> crossing=True!
        a_i, d_i = thr_pairs[0]
        c_i = next(i for i in range(3) if i != a_i and i != d_i)
        crossing = True
        has_thr = True
    else:
        a_i, c_i, d_i = 0, 1, 2
        crossing = False
        has_thr = False

    u_z, w_z = gauss_legendre(N_quad)
    t_pts, wt_pts = gauss_legendre(N_quad)
    if crossing:
        tz = 1.0 - u_z * u_z
        wtz = w_z * (2.0 * u_z)
        lam_z = 0.40
        z_pts = tz + 1j * lam_z * tz * (1.0 - tz)
        wz_pts = wtz * (1.0 + 1j * lam_z * (1.0 - 2.0 * tz))
    else:
        z_pts = (np.sin(0.5 * PI * u_z) ** 2).astype(np.complex128)
        wz_pts = (w_z * (0.5 * PI * np.sin(PI * u_z))).astype(np.complex128)

    raw = defaultdict(complex)
    for zi, wzi in zip(z_pts, wz_pts):
        a0 = (1.0 - zi) * S[a_i, c_i] + zi * S[a_i, d_i]
        quad0 = a0 - S[c_i, d_i] * zi * (1.0 - zi)
        if has_thr:
            if crossing:
                a0_re = float(a0.real)
                if a0_re > 1.0:
                    kk = 1.5 / a0_re
                    slope = -a0_re + 2.0 * a0_re * t_pts
                    im = -kk * t_pts * (1.0 - t_pts) * slope
                    r = t_pts + 1j * im
                    dr = 1.0 + 1j * (-kk * ((1.0 - 2.0 * t_pts) * slope + 2.0 * a0_re * t_pts * (1.0 - t_pts)))
                else:
                    r = t_pts.astype(np.complex128)
                    dr = np.ones_like(r)
            else:
                kk = 1.5 / max(abs(a0.real), 1.0)
                slope = -a0.real + 2.0 * quad0.real * t_pts
                im = -kk * t_pts * (1.0 - t_pts) * slope
                r = t_pts + 1j * im
                dr = 1.0 + 1j * (-kk * ((1.0 - 2.0 * t_pts) * slope + 2.0 * quad0.real * t_pts * (1.0 - t_pts)))
        else:
            r = t_pts.astype(np.complex128)
            dr = np.ones_like(r)

        Delta = 1.0 - a0 * r + quad0 * r * r
        logD = np.log(np.abs(Delta)) + 1j * np.arctan2(np.minimum(Delta.imag, -0.0), Delta.real)
        mlog = -logD
        fe = [np.ones_like(mlog), mlog, 0.5 * mlog**2, (mlog**3) / 6.0]
        Q = (1.0 - r)[None, :] * r_vecs[a_i][:, None] + (r * (1.0 - zi))[None, :] * r_vecs[c_i][:, None] + (r * zi)[None, :] * r_vecs[d_i][:, None]
        mQ = -Q
        jac = wzi * wt_pts * dr * r

        for (m_int, (p0, p1, p2, p3)), coeff_s in grouped.items():
            q_mon = (mQ[0] ** p0) * (mQ[1] ** p1) * (mQ[2] ** p2) * (mQ[3] ** p3)
            d_pow = Delta ** (-m_int)
            base = jac * q_mon * d_pow
            for e_c, v_c in coeff_s.items():
                for k in range(4):
                    if e_c + k <= 2:
                        raw[e_c + k] += v_c * np.sum(base * fe[k])
    return dict(raw)


def xi_moments_general(A, B, logA, logApB):
    """Return J_m^{(p)}[k] for p in (0, 1, 2), m = 0..4, k = 0..3 (for boxes of rank <= 4!)."""
    shape = A.shape
    J = {p: np.empty((5, 4) + shape, dtype=np.complex128) for p in (0, 1, 2)}
    u = B / A
    small = np.abs(u) < 0.35
    big = ~small

    if np.any(small):
        xi_q, w_q = gauss_legendre(16)
        As, Bs, logAs = A[small], B[small], logA[small]
        us = Bs / As
        one_p = 1.0 + xi_q[:, None] * us[None, :]
        Dxi = As[None, :] * one_p
        logD = logAs[None, :] + np.log(one_p)
        mlog = -logD
        fe = (np.ones_like(mlog), mlog, 0.5 * mlog**2, (mlog**3) / 6.0)
        for p in (0, 1, 2):
            dp = Dxi ** (-p)
            for m in range(5):
                wm = (w_q * (xi_q ** m))[:, None]
                for k in range(4):
                    J[p][m, k, small] = np.sum(wm * dp * fe[k], axis=0)

    if np.any(big):
        Ab, Bb = A[big], B[big]
        ApBb = Ab + Bb
        lA, lAB = logA[big], logApB[big]
        invB = 1.0 / Bb

        def prim_p(p):
            if p == 1:
                return [
                    (lAB - lA) * invB,
                    -0.5 * (lAB**2 - lA**2) * invB,
                    (1.0 / 6.0) * (lAB**3 - lA**3) * invB,
                    -(1.0 / 24.0) * (lAB**4 - lA**4) * invB,
                ]
            q = 1 - p
            pAB, pA = ApBb ** q, Ab ** q
            n0 = pAB - pA
            n1 = -lAB * pAB + lA * pA
            n2 = 0.5 * (lAB**2 * pAB - lA**2 * pA)
            n3 = -(1.0 / 6.0) * (lAB**3 * pAB - lA**3 * pA)
            iq = 1.0 / q
            c0 = n0 * iq * invB
            c1 = (n1 + n0 * iq) * iq * invB
            c2 = (n2 + n1 * iq + n0 * iq**2) * iq * invB
            c3 = (n3 + n2 * iq + n1 * iq**2 + n0 * iq**3) * iq * invB
            return [c0, c1, c2, c3]

        P = {p: {0: prim_p(p)} for p in range(-4, 3)}
        for m in range(1, 5):
            for p in range(m - 4, 3):
                P[p][m] = [(P[p - 1][m - 1][k] - Ab * P[p][m - 1][k]) * invB for k in range(4)]
        for p in (0, 1, 2):
            for m in range(5):
                for k in range(4):
                    J[p][m, k, big] = P[p][m][k]
    return J


def integrate_N4_box(r_vecs, grouped, N_quad=128):
    """Integrate 3-simplex for N=4 massive box (m=1) using exact analytic xi integration!"""
    S = np.zeros((4, 4), dtype=np.float64)
    for i in range(4):
        for j in range(4):
            diff = r_vecs[i] - r_vecs[j]
            S[i, j] = diff[0] ** 2 - np.dot(diff[1:], diff[1:])

    # Find a massless pair (a_i, b_i) with S[a_i, b_i] == 0 such that the xi=1 face (b_i, c_i, d_i)
    # has NO threshold (all 3 edges < 4.0)!
    chosen = None
    for a_i in range(4):
        for b_i in range(4):
            if a_i == b_i or abs(S[a_i, b_i]) > 1e-10:
                continue
            rem = [i for i in range(4) if i != a_i and i != b_i]
            c_i, d_i = rem[0], rem[1]
            # Check xi=1 face (b_i, c_i, d_i) has all edges < 3.9
            if max(S[b_i, c_i], S[b_i, d_i], S[c_i, d_i]) < 3.9:
                # If exactly one of S[a_i, c_i], S[a_i, d_i] > 4, put it in d_i!
                if S[a_i, c_i] > 4.0 and S[a_i, d_i] <= 4.0:
                    c_i, d_i = d_i, c_i
                chosen = (a_i, b_i, c_i, d_i)
                break
        if chosen is not None:
            break
    assert chosen is not None, f"Could not find threshold-free xi=1 face for S=\n{S}"
    a_i, b_i, c_i, d_i = chosen
    crossing = (S[a_i, c_i] < 4.0) and (S[a_i, d_i] > 4.0)
    has_thr = (S[a_i, c_i] > 4.0) or (S[a_i, d_i] > 4.0) or (S[c_i, d_i] > 4.0)

    u_z, w_z = gauss_legendre(N_quad)
    t_pts, wt_pts = gauss_legendre(N_quad)
    if crossing:
        tz = 1.0 - u_z * u_z
        wtz = w_z * (2.0 * u_z)
        lam_z = 0.40
        z_pts = tz + 1j * lam_z * tz * (1.0 - tz)
        wz_pts = wtz * (1.0 + 1j * lam_z * (1.0 - 2.0 * tz))
    else:
        z_pts = (np.sin(0.5 * PI * u_z) ** 2).astype(np.complex128)
        wz_pts = (w_z * (0.5 * PI * np.sin(PI * u_z))).astype(np.complex128)

    diff_ba = r_vecs[b_i] - r_vecs[a_i]
    raw = defaultdict(complex)

    for zi, wzi in zip(z_pts, wz_pts):
        a0 = (1.0 - zi) * S[a_i, c_i] + zi * S[a_i, d_i]
        quad0 = a0 - S[c_i, d_i] * zi * (1.0 - zi)
        if has_thr:
            if crossing:
                a0_re = float(a0.real)
                if a0_re > 1.0:
                    kk = 1.5 / a0_re
                    slope = -a0_re + 2.0 * a0_re * t_pts
                    im = -kk * t_pts * (1.0 - t_pts) * slope
                    r = t_pts + 1j * im
                    dr = 1.0 + 1j * (-kk * ((1.0 - 2.0 * t_pts) * slope + 2.0 * a0_re * t_pts * (1.0 - t_pts)))
                else:
                    r = t_pts.astype(np.complex128)
                    dr = np.ones_like(r)
            else:
                kk = 1.5 / max(abs(a0.real), 1.0)
                slope = -a0.real + 2.0 * quad0.real * t_pts
                im = -kk * t_pts * (1.0 - t_pts) * slope
                r = t_pts + 1j * im
                dr = 1.0 + 1j * (-kk * ((1.0 - 2.0 * t_pts) * slope + 2.0 * quad0.real * t_pts * (1.0 - t_pts)))
        else:
            r = t_pts.astype(np.complex128)
            dr = np.ones_like(r)

        w = 1.0 - r
        A = 1.0 - a0 * r + quad0 * r * r
        a1 = (1.0 - zi) * S[b_i, c_i] + zi * S[b_i, d_i]
        quad1 = a1 - S[c_i, d_i] * zi * (1.0 - zi)
        ApB = 1.0 - a1 * r + quad1 * r * r
        B = ApB - A
        logA = np.log(np.abs(A)) + 1j * np.arctan2(np.minimum(A.imag, -0.0), A.real)
        logApB = np.log(ApB)
        J = xi_moments_general(A, B, logA, logApB)
        jac = wzi * wt_pts * dr * r * w

        # -Q(xi) = mQ0 + xi * mQ1
        mQ0 = -(w[None, :] * r_vecs[a_i][:, None] + (r * (1.0 - zi))[None, :] * r_vecs[c_i][:, None] + (r * zi)[None, :] * r_vecs[d_i][:, None])
        mQ1 = -(w[None, :] * diff_ba[:, None])

        # Precompute polynomial coefficients in xi for each coordinate power (mQ0[mu] + xi * mQ1[mu])^p for p=0..4
        coord_poly = []
        for mu in range(4):
            a_m, b_m = mQ0[mu], mQ1[mu]
            cp = [
                [np.ones_like(a_m)],
                [a_m, b_m],
                [a_m**2, 2.0 * a_m * b_m, b_m**2],
                [a_m**3, 3.0 * a_m**2 * b_m, 3.0 * a_m * b_m**2, b_m**3],
                [a_m**4, 4.0 * a_m**3 * b_m, 6.0 * a_m**2 * b_m**2, 4.0 * a_m * b_m**3, b_m**4],
            ]
            coord_poly.append(cp)

        for (m_int, (p0, p1, p2, p3)), coeff_s in grouped.items():
            # Multiply the 4 univariate polynomials in xi (total degree <= 4)
            poly = coord_poly[0][p0]
            for mu, p in ((1, p1), (2, p2), (3, p3)):
                if p == 0:
                    continue
                q_p = coord_poly[mu][p]
                new_poly = [np.zeros_like(a0 * r) for _ in range(len(poly) + len(q_p) - 1)]
                for i_a, va in enumerate(poly):
                    for i_b, vb in enumerate(q_p):
                        new_poly[i_a + i_b] = new_poly[i_a + i_b] + va * vb
                poly = new_poly
            Jp = J[m_int]
            for e_c, v_c in coeff_s.items():
                for k in range(4):
                    if e_c + k <= 2:
                        val = 0j
                        for deg, coef_arr in enumerate(poly):
                            val += np.sum(jac * coef_arr * Jp[deg, k])
                        raw[e_c + k] += v_c * val
    return dict(raw)


def run_event(tag, mt, step2_ev, step3_ev, N_quad=128):
    t0 = time.perf_counter()
    path = NATIVE_DIR / f"native_preibp_{tag}.jsonl"
    with path.open() as f:
        hdr = json.loads(f.readline())
        graphs = [json.loads(line) for line in f]

    mom_dimless = np.array(hdr["momenta"], dtype=np.float64)  # 5 x 4 in m_t = 1 units
    p_ext = mom_dimless[:4]  # [p1, p2, pt, ptb]

    # Note from src/two_loop_ir/full_gluon/evanescent.rs line 373:
    #   scale[0] = -1 / mt^2 (strips alpha_s/(4pi) -> divide by 16 pi^2 to get unit-gs GeV^-2!)
    #   AND exp(gamma_E eps) Gamma(1 + eps) (mu^2 / mt^2)^eps multiplies the raw integral!
    #   Wait: check whether evanescent_cartesian uses (k + shift)^2 - 1 or (k - shift)^2 - 1!
    #   Let's check sign of shift on the very first run!
    g_sc_mt = gamma1_series(0.0, 4)  # mu = mt
    g_sc_u1 = gamma1_series(math.log(1.0 / (mt * mt)), 4)  # mu^2 = 1 GeV^2
    conv = -LOOP / (mt * mt)

    by_class_mt = defaultdict(lambda: defaultdict(complex))
    by_class_u1 = defaultdict(lambda: defaultdict(complex))
    by_graph_mt = {}

    for g in graphs:
        gname = g["graph"]
        cname = GRAPH_TO_CLASS[gname]
        props = g["family"]["propagators"]
        N = len(props)
        # r_j = sum_{a=0}^3 shift[a] * p_ext[a]
        r_vecs = [np.sum(np.array(pr["shift"], dtype=np.float64)[:, None] * p_ext, axis=0) for pr in props]
        grouped = expand_shifted_monomials(g["terms"], N)
        if N == 2:
            raw = integrate_N2_bubble(r_vecs, grouped, N_quad=N_quad)
        elif N == 3:
            raw = integrate_N3_triangle(r_vecs, grouped, N_quad=N_quad)
        elif N == 4:
            raw = integrate_N4_box(r_vecs, grouped, N_quad=N_quad)
        else:
            raise ValueError(f"Unexpected N={N}")

        # Multiply raw(eps) by g_sc(eps) * conv!
        def finish(g_sc):
            out = {}
            for p in (-1, 0, 1, 2):
                out[p] = conv * sum(raw.get(p - k, 0j) * g_sc[k] for k in range(4))
            return out

        f_mt = finish(g_sc_mt)
        f_u1 = finish(g_sc_u1)
        by_graph_mt[gname] = f_mt
        for p in (-1, 0, 1, 2):
            by_class_mt[cname][p] += f_mt[p]
            by_class_u1[cname][p] += f_u1[p]

    elapsed = time.perf_counter() - t0
    print(f"\n=== Step 4 Native Pre-IBP Cross-Check: {tag} (N={N_quad}, wall {elapsed:.2f}s) ===")
    comparisons = {}
    tot_nat_mt = {p: 0j for p in (-1, 0, 1, 2)}
    tot_ind_mt = {p: 0j for p in (1, 2)}
    tot_nat_u1 = {p: 0j for p in (-1, 0, 1, 2)}
    tot_ind_u1 = {p: 0j for p in (1, 2)}

    for cname in CLASS_MAP:
        nat_mt = by_class_mt[cname]
        nat_u1 = by_class_u1[cname]
        if cname == "box":
            ind_mt = {1: complex(*step3_ev["N160"]["mu_mt"]["V_extra"][1]), 2: complex(*step3_ev["N160"]["mu_mt"]["V_extra"][2])}
            ind_u1 = {1: complex(*step3_ev["N160"]["mu2_1"]["V_extra"][1]), 2: complex(*step3_ev["N160"]["mu2_1"]["V_extra"][2])}
        else:
            ind_mt = {1: complex(*step2_ev["classes"]["mu_mt"][cname]["V_extra"][1]), 2: complex(*step2_ev["classes"]["mu_mt"][cname]["V_extra"][2])}
            ind_u1 = {1: complex(*step2_ev["classes"]["mu2_1"][cname]["V_extra"][1]), 2: complex(*step2_ev["classes"]["mu2_1"][cname]["V_extra"][2])}
        for p in (-1, 0, 1, 2):
            tot_nat_mt[p] += nat_mt[p]
            tot_nat_u1[p] += nat_u1[p]
        for p in (1, 2):
            tot_ind_mt[p] += ind_mt[p]
            tot_ind_u1[p] += ind_u1[p]

        rel_v1 = abs(nat_mt[1] - ind_mt[1]) / max(abs(ind_mt[1]), 1e-30)
        rel_v2_mt = abs(nat_mt[2] - ind_mt[2]) / max(abs(ind_mt[2]), 1e-30)
        rel_v2_u1 = abs(nat_u1[2] - ind_u1[2]) / max(abs(ind_u1[2]), 1e-30)
        print(
            f"  {cname:11s} | eps-1={abs(nat_mt[-1]):.1e} eps0={abs(nat_mt[0]):.1e} | "
            f"dV1 rel={rel_v1:.2e} | dV2(mt) rel={rel_v2_mt:.2e} | dV2(u1) rel={rel_v2_u1:.2e}"
        )
        comparisons[cname] = {
            "native_eps_m1_abs": float(abs(nat_mt[-1])),
            "native_eps_0_abs": float(abs(nat_mt[0])),
            "native_dV1": [nat_mt[1].real, nat_mt[1].imag],
            "indep_dV1": [ind_mt[1].real, ind_mt[1].imag],
            "dV1_rel_diff": float(rel_v1),
            "native_dV2_mt": [nat_mt[2].real, nat_mt[2].imag],
            "indep_dV2_mt": [ind_mt[2].real, ind_mt[2].imag],
            "dV2_mt_rel_diff": float(rel_v2_mt),
            "native_dV2_u1": [nat_u1[2].real, nat_u1[2].imag],
            "indep_dV2_u1": [ind_u1[2].real, ind_u1[2].imag],
            "dV2_u1_rel_diff": float(rel_v2_u1),
        }

    tot_rel_v1 = abs(tot_nat_mt[1] - tot_ind_mt[1]) / abs(tot_ind_mt[1])
    tot_rel_v2_mt = abs(tot_nat_mt[2] - tot_ind_mt[2]) / abs(tot_ind_mt[2])
    tot_rel_v2_u1 = abs(tot_nat_u1[2] - tot_ind_u1[2]) / abs(tot_ind_u1[2])
    print(f"  {'ALL 26':11s} | eps-1={abs(tot_nat_mt[-1]):.1e} eps0={abs(tot_nat_mt[0]):.1e} | "
          f"dV1 rel={tot_rel_v1:.2e} | dV2(mt) rel={tot_rel_v2_mt:.2e} | dV2(u1) rel={tot_rel_v2_u1:.2e}")
    print(f"    TOTAL dV1       : nat = {tot_nat_mt[1]:+.14e} | ind = {tot_ind_mt[1]:+.14e}")
    print(f"    TOTAL dV2(mt)   : nat = {tot_nat_mt[2]:+.14e} | ind = {tot_ind_mt[2]:+.14e}")
    print(f"    TOTAL dV2(mu2=1): nat = {tot_nat_u1[2]:+.14e} | ind = {tot_ind_u1[2]:+.14e}")

    return {
        "wall_seconds": elapsed,
        "N_quad": N_quad,
        "classes": comparisons,
        "total": {
            "native_eps_m1_abs": float(abs(tot_nat_mt[-1])),
            "native_eps_0_abs": float(abs(tot_nat_mt[0])),
            "native_dV1": [tot_nat_mt[1].real, tot_nat_mt[1].imag],
            "indep_dV1": [tot_ind_mt[1].real, tot_ind_mt[1].imag],
            "dV1_rel_diff": float(tot_rel_v1),
            "native_dV2_mt": [tot_nat_mt[2].real, tot_nat_mt[2].imag],
            "indep_dV2_mt": [tot_ind_mt[2].real, tot_ind_mt[2].imag],
            "dV2_mt_rel_diff": float(tot_rel_v2_mt),
            "native_dV2_u1": [tot_nat_u1[2].real, tot_nat_u1[2].imag],
            "indep_dV2_u1": [tot_ind_u1[2].real, tot_ind_u1[2].imag],
            "dV2_u1_rel_diff": float(tot_rel_v2_u1),
        },
    }


def main():
    s2 = json.loads((WORKDIR / "step2_nonbox_20graphs.json").read_bytes())
    s3 = json.loads((WORKDIR / "step3_box_6graphs.json").read_bytes())
    l5 = json.loads((ROOT / "one_loop_squared/fixtures/squared_amplitudes_500gev_positive.json").read_bytes())
    l1 = json.loads((ROOT / "one_loop_squared/fixtures/squared_amplitudes_1tev.json").read_bytes())

    out = {
        "archived_500gev": run_event("archived_500gev", l5["kinematics"]["top_mass"], s2["archived_500gev"], s3["archived_500gev"], N_quad=128),
        "authors_1tev": run_event("authors_1tev", l1["kinematics"]["top_mass"], s2["authors_1tev"], s3["authors_1tev"], N_quad=128),
    }
    out_path = WORKDIR / "step4_native_preibp_crosscheck.json"
    out_path.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(f"\nWrote {out_path}")


if __name__ == "__main__":
    main()
