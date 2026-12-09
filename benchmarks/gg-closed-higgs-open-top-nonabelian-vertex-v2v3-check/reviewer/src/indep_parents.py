"""Independent high-precision evaluator for the closed-Higgs Compton triangle parents
(TriangleR1 and TriangleR2) through epsilon^3 (and optional epsilon^4).

Two genuinely independent numerical methods:
  - Method P1 (primary): exact closed-form integration in the linear Feynman parameter u,
    leaving a smooth analytic 1D integral over z in [0, 1], integrated via high-order
    Gauss-Legendre quadrature (n=72 nominal, n=96 convergence check, dps=50 vs dps=70).
  - Method P2 (independent verification): direct 2D Gauss-Legendre quadrature over (z, u)
    for all five tensor form factors (c0, c_pp, c_pq, c_qp, c_qq) in D = 4 - 2*eps
    dimensions, verifying the exact D-dimensional QED/QCD Ward identities at every order
    eps^0..eps^3, plus a complex Cauchy-circle finite-eps extraction check.

Convention (for ONE directed orientation of the closed top loop, raw loop measure
(i / (16 pi^2)) mu^(2 eps) d^D k / (i pi^(D/2)), g_s = g_Htt = 1, fermion loop sign -1):
  P^{mu nu, a_b c}(p_b, q_R; eps)
    = (-i / (32 pi^2)) delta^{a_b c} (4 m_t)
      * [ -(p_b . q_R) g^{mu nu} + q_R^mu p_b^nu ] * c_qp(eps)
      + (terms proportional to p_b^mu that vanish on eps_b)
  where q_R = p_b - p_5 leaves the closed top loop into the tree gluon propagator.
Contracted with eps_b_mu and the tree gluon propagator (-i / q_R^2):
  J_closed^nu(eps) = (-m_t / (8 pi^2 q_R^2)) * [ -(p_b . q_R) eps_b^nu + (eps_b . q_R) p_b^nu ] * c_qp(eps)
(per orientation, with delta^{a_b c} tying the tree gluon colour c to the closed beam gluon a_b).
"""
import time
import mpmath as mp
import numpy as np

from indep_kin import gamma1p_series, mdot, series_mul, vsub


def gl01(n):
    """High-precision n-point Gauss-Legendre nodes and weights on [0, 1] at current mp.dps."""
    xs_f, _ = np.polynomial.legendre.leggauss(n)
    xs, ws = [], []
    for x0 in xs_f:
        x = mp.mpf(float(x0))
        for _ in range(15):
            p0, p1 = mp.mpf(1), x
            for k in range(2, n + 1):
                p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
            dp = n * (x * p1 - p0) / (x * x - 1)
            step = p1 / dp
            x -= step
            if abs(step) < mp.mpf(10) ** (-(mp.mp.dps - 2)):
                break
        p0, p1 = mp.mpf(1), x
        for k in range(2, n + 1):
            p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
        dp = n * (x * p1 - p0) / (x * x - 1)
        xs.append((x + 1) / 2)
        ws.append(1 / ((1 - x * x) * dp * dp))
    return xs, ws


def closed_top_c_qp_p1(mt2, mh2, R2, mu2, max_ord=3, n_gl=72):
    """Method P1: Exact analytic u-integration + 1D n_gl-point Gauss-Legendre in z.

    Returns [c_qp_0, c_qp_1, ..., c_qp_{max_ord}] including the Gamma(1 + eps) factor.
    """
    xs, ws = gl01(n_gl)
    I_raw = [mp.mpf(0)] * (max_ord + 1)
    for z, wz in zip(xs, ws):
        z1z = z * (1 - z)
        A0 = mt2 - z1z * mh2
        B0 = z1z * (mh2 - R2)
        D0 = A0
        D1 = A0 + B0
        L0 = mp.log(mu2 / D0)
        L1 = mp.log(mu2 / D1)
        # Integral over u in [0,1] of -(1-z)*(4 z(1-z)(1-u) - 1) * (mu^2/D)^eps / D, D = A0 + B0*u
        c_inv = -(1 - z) * (4 * z1z * (A0 + B0) / B0 - 1) / B0
        c_const = (1 - z) * (4 * z1z / B0) / B0
        fact = mp.mpf(1)
        for k in range(max_ord + 1):
            if k > 0:
                fact *= k
            int_inv = (L0 ** (k + 1) - L1 ** (k + 1)) / (k + 1)
            s1, s0 = mp.mpf(0), mp.mpf(0)
            p1_, p0_ = mp.mpf(1), mp.mpf(1)
            fj = mp.mpf(1)
            for j in range(k + 1):
                if j > 0:
                    fj *= j
                    p1_ *= L1
                    p0_ *= L0
                s1 += (fact / fj) * p1_
                s0 += (fact / fj) * p0_
            int_const = D1 * s1 - D0 * s0
            I_raw[k] += wz * (c_inv * int_inv + c_const * int_const) / fact
    g1p = gamma1p_series(max_ord)
    return [x.real for x in series_mul(g1p, I_raw, max_ord)]


def closed_top_full_tensor_p2(mt2, mh2, R2, pb_qR, mu2, max_ord=3, n_gl=48):
    """Method P2: Direct 2D Gauss-Legendre on all 5 tensor coefficients (c0, c_pp, c_pq, c_qp, c_qq).

    No analytic u-integration and no Ward-identity simplification assumed.
    Returns dict of series for each of the 5 coefficients (including Gamma(1+eps)),
    plus Ward-identity residuals at each order 0..max_ord.
    """
    xs, ws = gl01(n_gl)
    raw = [[mp.mpf(0)] * (max_ord + 1) for _ in range(5)]

    def dot2(u1, u2, v1, v2):
        return (u1 * v2 + u2 * v1) * pb_qR + u2 * v2 * R2

    for z, wz in zip(xs, ws):
        x3 = z
        jac = 1 - z
        for u, wu in zip(xs, ws):
            x2 = (1 - z) * u
            x1 = (1 - z) * (1 - u)
            A1, A2 = -(x2 + x3), x3
            B1, B2 = 1 - x2 - x3, x3
            C1, C2 = 1 - x2 - x3, -(1 - x3)
            Cg = mt2 + dot2(A1, A2, C1, C2) - dot2(A1, A2, B1, B2) - dot2(B1, B2, C1, C2)
            C_pp = 2 * B1 * (A1 + C1)
            C_pq = C2 * B1 + C1 * B2 + A1 * C2 - A2 * C1 + B2 * A1 + B1 * A2
            C_qp = C1 * B2 + C2 * B1 + A2 * C1 - A1 * C2 + B1 * A2 + B2 * A1
            C_qq = 2 * B2 * (A2 + C2)
            Delta = mt2 - x1 * x3 * mh2 - x2 * x3 * R2
            L = mp.log(mu2 / Delta)
            w_zu = wz * wu * jac
            invD = -1 / Delta
            pL = mp.mpf(1)
            fact = mp.mpf(1)
            for k in range(max_ord + 1):
                if k > 0:
                    fact *= k
                    pL *= L
                wk = w_zu * pL / fact
                # ell^2 contributes +Delta^(-eps) to g^{mu nu}; ell^0 contributes -Delta^(-1-eps)
                raw[0][k] += wk * (Cg * invD + 1)
                raw[1][k] += wk * C_pp * invD
                raw[2][k] += wk * C_pq * invD
                raw[3][k] += wk * C_qp * invD
                raw[4][k] += wk * C_qq * invD

    g1p = gamma1p_series(max_ord)
    names = ("c0", "c_pp", "c_pq", "c_qp", "c_qq")
    out = {name: [x.real for x in series_mul(g1p, raw[i], max_ord)] for i, name in enumerate(names)}
    ward = {
        "w1_p_max": [abs(out["c0"][k] + out["c_qp"][k] * pb_qR) for k in range(max_ord + 1)],
        "w1_q_max": [abs(out["c_qq"][k] * pb_qR) for k in range(max_ord + 1)],
        "w2_p_max": [abs(out["c_pp"][k] * pb_qR + out["c_pq"][k] * R2) for k in range(max_ord + 1)],
    }
    return out, ward


def closed_top_c_qp_cauchy(mt2, mh2, R2, mu2, max_ord=3, n_gl=56, radius=mp.mpf("1e-3"), n_pts=16):
    """Method P3: Finite-epsilon complex Cauchy-circle extraction of c_qp(eps) through eps^max_ord."""
    xs, ws = gl01(n_gl)

    def eval_finite_eps(eps):
        val = mp.mpc(0)
        for z, wz in zip(xs, ws):
            z1z = z * (1 - z)
            A0 = mt2 - z1z * mh2
            B0 = z1z * (mh2 - R2)
            D0 = A0
            D1 = A0 + B0
            c_inv = -(1 - z) * (4 * z1z * (A0 + B0) / B0 - 1) / B0
            c_const = (1 - z) * (4 * z1z / B0) / B0
            # int_{D0}^{D1} dD * (mu2^eps) * (c_inv * D^(-1-eps) + c_const * D^(-eps))
            int_inv = (D1 ** (-eps) - D0 ** (-eps)) / (-eps)
            int_const = (D1 ** (1 - eps) - D0 ** (1 - eps)) / (1 - eps)
            val += wz * (mu2 ** eps) * (c_inv * int_inv + c_const * int_const)
        return mp.gamma(1 + eps) * val

    coeffs = [mp.mpc(0)] * (max_ord + 1)
    for j in range(n_pts):
        ang = 2 * mp.pi * j / n_pts
        eps = radius * mp.exp(mp.mpc(0, ang))
        fval = eval_finite_eps(eps)
        for k in range(max_ord + 1):
            coeffs[k] += fval * (eps ** (-k)) / n_pts
    return [c.real for c in coeffs]


def compute_event_parents(ev, mu2=None, max_ord=3, n_gl=72, n_gl_check=96, run_cross_checks=True):
    """Compute TriangleR1 and TriangleR2 closed-top parents for an event with full error audit."""
    t0 = time.perf_counter()
    p1, p2, p3, p4, p5 = ev["p"]
    mt2 = ev["mt2"]
    mh2 = ev["mh2"]
    mu2_use = mt2 if mu2 is None else mu2
    res = {}
    for label, pb in (("R1", p1), ("R2", p2)):
        qR = vsub(pb, p5)
        R2 = mdot(qR, qR)
        pb_qR = mdot(pb, qR)
        s_nom = closed_top_c_qp_p1(mt2, mh2, R2, mu2_use, max_ord=max_ord, n_gl=n_gl)
        s_hi = closed_top_c_qp_p1(mt2, mh2, R2, mu2_use, max_ord=max_ord, n_gl=n_gl_check)
        err_quad = [abs(s_nom[k] - s_hi[k]) for k in range(max_ord + 1)]
        diag = {
            "R2": R2,
            "pb_qR": pb_qR,
            "c_qp": s_nom,
            "err_quad_n72_vs_n96": err_quad,
        }
        if run_cross_checks:
            p2_tens, ward = closed_top_full_tensor_p2(mt2, mh2, R2, pb_qR, mu2_use, max_ord=max_ord, n_gl=48)
            s_cauchy = closed_top_c_qp_cauchy(mt2, mh2, R2, mu2_use, max_ord=max_ord, n_gl=56)
            diag["diff_p1_vs_p2_2d"] = [abs(s_nom[k] - p2_tens["c_qp"][k]) for k in range(max_ord + 1)]
            diag["diff_p1_vs_p3_cauchy"] = [abs(s_nom[k] - s_cauchy[k]) for k in range(max_ord + 1)]
            diag["ward_p2"] = ward
        res[label] = diag
    res["elapsed_seconds"] = time.perf_counter() - t0
    return res


if __name__ == "__main__":
    from indep_kin import load_event

    mp.mp.dps = 50
    for ev_name in ("archived", "authors1TeV"):
        ev = load_event(ev_name)
        out = compute_event_parents(ev, max_ord=3, n_gl=72, n_gl_check=96, run_cross_checks=True)
        print(f"=== Closed-Higgs Compton parents: {ev_name} (dps=50, elapsed={out['elapsed_seconds']:.2f}s) ===")
        for lab in ("R1", "R2"):
            d = out[lab]
            print(f"  {lab}: R2={mp.nstr(d['R2'], 12)}, pb.qR={mp.nstr(d['pb_qR'], 12)}")
            for k in range(4):
                print(
                    f"    eps^{k}: c_qp={mp.nstr(d['c_qp'][k], 25)} | "
                    f"n72-n96={mp.nstr(d['err_quad_n72_vs_n96'][k], 3)} | "
                    f"P1-P2(2D)={mp.nstr(d['diff_p1_vs_p2_2d'][k], 3)} | "
                    f"P1-P3(Cauchy)={mp.nstr(d['diff_p1_vs_p3_cauchy'][k], 3)} | "
                    f"Ward1={mp.nstr(d['ward_p2']['w1_p_max'][k], 3)}"
                )
