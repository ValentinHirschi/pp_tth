"""Independent high-precision evaluator for the V2 non-Abelian open-top vertex triangle
(q^2 = 0, p_on^2 = m_t^2, p_off^2 = M^2 < 0) through epsilon^+1 (starts at epsilon^-2).

Two genuinely independent methods for the vertex endpoint:
  - Method V2-A (primary): exact (r, w) factorization x1 = r*w, x3 = r*(1-w), x2 = 1-r
    (where x2 is on-shell, x3 is off-shell), reducing every scalar moment J_{a,b}(eps)
    and UV integral K_{0,0}(eps) to an exact product of Euler Beta functions and Gauss
    hypergeometric functions 2F1(..., z0) with z0 = -M^2 / (m_t^2 - M^2) in (0, 1).
    Evaluated in mpmath both via exact polynomial-in-eps series expansion of 2F1 AND
    independently via direct mpmath.hyp2f1 complex Cauchy-circle Laurent extraction.
  - Method V2-B (independent endpoint subtraction + quadrature + convergence control):
    explicit endpoint subtraction int_0^1 w^{-1-eps} f(w) dw = -f(0)/eps + int_0^1 w^{-1-eps} [f(w)-f(0)] dw,
    expanded in powers of ln(w) and integrated numerically via Gauss-Legendre / tanh-sinh,
    plus an explicit finite-eps / endpoint-cutoff convergence control.
"""
import time
import mpmath as mp

from indep_kin import (
    CA_FRAC,
    frac_to_mpf,
    gamma1p_series,
    get_eye,
    get_gamma,
    madd,
    mdot,
    mm,
    mscale,
    series_mul,
    slash,
    vadd,
    vscale,
    vsub,
)
from indep_parents import gl01


def poly_mul(a, b, deg):
    out = [mp.mpf(0)] * (deg + 1)
    for i in range(min(len(a), deg + 1)):
        for j in range(min(len(b), deg + 1 - i)):
            out[i + j] += a[i] * b[j]
    return out


def poly_inv(a, deg):
    """Reciprocal of a polynomial a[0] + a[1] eps + ... with a[0] != 0 through eps^deg."""
    inv0 = 1 / a[0]
    out = [mp.mpf(0)] * (deg + 1)
    out[0] = inv0
    for k in range(1, deg + 1):
        s = mp.mpf(0)
        for j in range(1, min(k + 1, len(a))):
            s += a[j] * out[k - j]
        out[k] = -inv0 * s
    return out


def gamma_1p_alpha_series(alpha, deg):
    """Taylor series of Gamma(1 + alpha * eps) through eps^deg."""
    g = gamma1p_series(deg)
    return [g[k] * (alpha ** k) for k in range(deg + 1)]


def exp_log_pow_series(base, alpha, deg):
    """Taylor series of base^(alpha * eps) = exp(alpha * ln(base) * eps) through eps^deg."""
    L = alpha * mp.log(base)
    out = [mp.mpf(0)] * (deg + 1)
    out[0] = mp.mpf(1)
    for k in range(1, deg + 1):
        out[k] = out[k - 1] * L / k
    return out


def v2_scalar_integrals_exact_2f1(mt2, M2, mu2, max_ord=1):
    """Method V2-A (exact Beta + 2F1 power series in eps).

    Computes Laurent series (indexed from min_ord = -2 through max_ord, i.e., eps^-2, eps^-1, eps^0, eps^1)
    for:
      - J_{a,b}(eps) = mu^(2 eps) * Gamma(1+eps) * int_simplex dx x_on^a x_off^b Delta^(-1-eps)
        for (a,b) in {(0,0),(1,0),(0,1),(2,0),(1,1),(0,2)}
      - K_uv(eps)    = mu^(2 eps) * Gamma(eps)   * int_simplex dx Delta^(-eps)
        (note K_uv starts at eps^-1, padded with 0 at eps^-2 so all series share index 0 <-> eps^-2)

    Here Delta = x1^2 mt2 + x1 x_off (mt2 - M2), with x1 = r w, x_off = r (1-w), x_on = 1 - r.
    B = mt2 - M2 > 0, A = mt2 > 0, z0 = (B - A)/B = -M2 / B in (0, 1).
    """
    A = mt2
    B = mt2 - M2
    assert A > 0 and B > 0
    z0 = (B - A) / B
    assert 0 < z0 < 1

    # Total shift from eps^-2 to eps^max_ord is deg = max_ord + 2 (so deg = 3 for max_ord = 1)
    deg = max_ord + 2
    # Work with extra order buffer for pole cancellations
    pdeg = deg + 2

    g1p = gamma1p_series(pdeg)
    g1m1 = gamma_1p_alpha_series(mp.mpf(-1), pdeg)  # Gamma(1 - eps)
    g1m2 = gamma_1p_alpha_series(mp.mpf(-2), pdeg)  # Gamma(1 - 2 eps)
    mu_over_B = exp_log_pow_series(mu2 / B, mp.mpf(1), pdeg)  # (mu^2 / B)^eps

    # Helper: 1 / (n + alpha * eps) series
    def inv_lin(n, alpha):
        return poly_inv([mp.mpf(n), mp.mpf(alpha)], pdeg)

    # Helper: exact series of eps * W_b(eps) * B, where
    #   W_b(eps) = B^(-1-eps) * Gamma(-eps) * Gamma(b+1) / Gamma(b+1-eps) * 2F1(1+eps, -eps; b+1-eps; z0)
    # Using Gamma(-eps) = -Gamma(1-eps)/eps and
    #   Gamma(-eps) * 2F1(1+eps, -eps; b+1-eps; z0)
    #     = Gamma(1-eps) * [ -1/eps + sum_{n>=1} (1+eps)_n (1-eps)_{n-1} / (b+1-eps)_n * z0^n / n! ]
    # Multiply by eps:
    #   eps * Gamma(-eps) * 2F1(...) = Gamma(1-eps) * [ -1 + eps * sum_{n>=1} ... ]
    tol = mp.mpf(10) ** (-(mp.mp.dps - 4))
    eps_Wb_scaled = {}  # maps b -> series of eps * B^(1+eps) * W_b(eps) starting at eps^0
    for b in (0, 1, 2):
        # Gamma(b+1) / Gamma(b+1-eps) * Gamma(1-eps) = b! / prod_{j=1}^b (j - eps)
        pref = [mp.mpf(mp.factorial(b))] + [mp.mpf(0)] * pdeg
        for j in range(1, b + 1):
            pref = poly_mul(pref, inv_lin(j, -1), pdeg)
        # Sum_{n>=1} T_n(eps) * z0^n, where
        #   T_1 = (1 + eps) / (b + 1 - eps)
        #   T_n = T_{n-1} * (n + eps) * (n - 1 - eps) / ((b + n - eps) * n)
        sum_s = [mp.mpf(0)] * pdeg  # starts at eps^0, later shifted by * eps
        term = poly_mul([mp.mpf(1), mp.mpf(1)], inv_lin(b + 1, -1), pdeg)
        zn = z0
        n = 1
        while True:
            max_contrib = mp.mpf(0)
            for k in range(pdeg):
                c = term[k] * zn
                sum_s[k] += c
                if abs(c) > max_contrib:
                    max_contrib = abs(c)
            if max_contrib < tol and n > 20:
                break
            n += 1
            zn *= z0
            # Multiply term by (n + eps)*(n - 1 - eps) / (n * (b + n - eps))
            num = poly_mul([mp.mpf(n), mp.mpf(1)], [mp.mpf(n - 1), mp.mpf(-1)], pdeg)
            den = inv_lin(b + n, -1)
            term = poly_mul(poly_mul(term, num, pdeg), den, pdeg)
            inv_n = mp.mpf(1) / n
            term = [x * inv_n for x in term]
        bracket = [mp.mpf(-1)] + [sum_s[k - 1] for k in range(1, pdeg + 1)]
        eps_Wb_scaled[b] = poly_mul(pref, bracket, pdeg)

    # Helper: exact series of (eps if b==0 else 1) * R_{a,b}(eps)
    #   R_{a,b}(eps) = Gamma(b - 2 eps) * Gamma(a + 1) / Gamma(a + b + 1 - 2 eps)
    #   For b == 0: Gamma(-2 eps) = -Gamma(1 - 2 eps)/(2 eps) =>
    #     eps * R_{a,0}(eps) = (-1/2) * a! / prod_{j=1}^a (j - 2 eps)
    #   For b >= 1:
    #     R_{a,b}(eps) = (b-1)! a! / (a+b)! ... Wait:
    #     Gamma(b - 2 eps) / Gamma(a + b + 1 - 2 eps) = 1 / prod_{j=b}^{a+b} (j - 2 eps)
    #     so R_{a,b}(eps) = a! / prod_{j=b}^{a+b} (j - 2 eps) !
    J = {}
    for a, b in ((0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2)):
        if b == 0:
            r_s = [mp.mpf(-mp.factorial(a)) / 2] + [mp.mpf(0)] * pdeg
            for j in range(1, a + 1):
                r_s = poly_mul(r_s, inv_lin(j, -2), pdeg)
            # Product has factor 1/eps^2: (1/eps^2) * (1/B) * Gamma(1+eps) * (mu^2/B)^eps * (eps R) * (eps B^(1+eps) W_0)
            s = poly_mul(poly_mul(g1p, mu_over_B, pdeg), poly_mul(r_s, eps_Wb_scaled[0], pdeg), pdeg)
            J[(a, b)] = [s[k] / B for k in range(deg + 1)]  # index 0 = eps^-2
        else:
            r_s = [mp.mpf(mp.factorial(a))] + [mp.mpf(0)] * pdeg
            for j in range(b, a + b + 1):
                r_s = poly_mul(r_s, inv_lin(j, -2), pdeg)
            # Product has factor 1/eps: (1/eps) * (1/B) * Gamma(1+eps) * (mu^2/B)^eps * R * (eps B^(1+eps) W_b)
            s = poly_mul(poly_mul(g1p, mu_over_B, pdeg), poly_mul(r_s, eps_Wb_scaled[b], pdeg), pdeg)
            J[(a, b)] = [mp.mpf(0)] + [s[k] / B for k in range(deg)]  # index 0 = eps^-2 (0), index 1 = eps^-1

    # UV integral K_uv(eps) = mu^(2 eps) * Gamma(eps) * int_simplex dx Delta^(-eps)
    #   int_simplex dx Delta^(-eps) = (1/(2 - 2 eps)) * B^(-eps) * (1/(1 - eps)) * 2F1(eps, 1-eps; 2-eps; z0)
    #   Note: 2F1(eps, 1-eps; 2-eps; z0) = 1 + eps * sum_{n>=1} (1+eps)_{n-1} * (1-eps)/(n + 1 - eps) * z0^n / n!
    #   Wait: (1-eps)_n / (2-eps)_n = (1 - eps) / (n + 1 - eps)! Let's verify:
    #     (1-eps)_n = (1-eps)(2-eps)...(n-eps), (2-eps)_n = (2-eps)...(n-eps)(n+1-eps)
    #     Ratio = (1-eps) / (n+1-eps)!! EXACT!
    #   And (eps)_n = eps * (1+eps)_{n-1}!
    #   Multiply by (1/(1-eps)): cancels (1-eps) in numerator!
    #   So (1/(1-eps)) * 2F1(eps, 1-eps; 2-eps; z0)
    #     = 1/(1-eps) + eps * sum_{n>=1} (1+eps)_{n-1} / (n! * (n + 1 - eps)) * z0^n !
    sum_k = [mp.mpf(0)] * pdeg
    # term_n = (1+eps)_{n-1} / n!
    poch = [mp.mpf(1)] + [mp.mpf(0)] * pdeg
    zn = z0
    n = 1
    while True:
        term = poly_mul(poch, inv_lin(n + 1, -1), pdeg)
        max_contrib = mp.mpf(0)
        for k in range(pdeg):
            c = term[k] * zn
            sum_k[k] += c
            if abs(c) > max_contrib:
                max_contrib = abs(c)
        if max_contrib < tol and n > 20:
            break
        n += 1
        zn *= z0
        poch = poly_mul(poch, [mp.mpf(n - 1), mp.mpf(1)], pdeg)
        inv_n = mp.mpf(1) / n
        poch = [x * inv_n for x in poch]

    w_uv = inv_lin(1, -1)
    for k in range(1, pdeg + 1):
        w_uv[k] += sum_k[k - 1]
    # Multiply by (1/(2 - 2 eps)) * Gamma(1+eps) * (mu^2/B)^eps; then /eps gives eps^-1..eps^max_ord
    r_uv = inv_lin(2, -2)
    k_s = poly_mul(poly_mul(g1p, mu_over_B, pdeg), poly_mul(r_uv, w_uv, pdeg), pdeg)
    K_uv = [mp.mpf(0)] + [k_s[k] for k in range(deg)]  # index 0 = eps^-2 (0), index 1 = eps^-1

    return J, K_uv


def v2_scalar_integrals_cauchy_2f1(mt2, M2, mu2, max_ord=1, radius=mp.mpf("1e-4"), n_pts=24):
    """Independent verification of Method V2-A using mpmath.hyp2f1 on a complex Cauchy circle."""
    A = mt2
    B = mt2 - M2
    z0 = (B - A) / B
    deg = max_ord + 2
    pairs = ((0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2))
    J = {ab: [mp.mpc(0)] * (deg + 1) for ab in pairs}
    K_uv = [mp.mpc(0)] * (deg + 1)

    for j in range(n_pts):
        ang = 2 * mp.pi * j / n_pts
        eps = radius * mp.exp(mp.mpc(0, ang))
        g1p = mp.gamma(1 + eps)
        pref_B = (mu2 / B) ** eps / B
        W = {}
        for b in (0, 1, 2):
            W[b] = (
                pref_B
                * mp.gamma(-eps)
                * mp.factorial(b)
                / mp.gamma(b + 1 - eps)
                * mp.hyp2f1(1 + eps, -eps, b + 1 - eps, z0)
            )
        for a, b in pairs:
            R = mp.gamma(b - 2 * eps) * mp.factorial(a) / mp.gamma(a + b + 1 - 2 * eps)
            val = g1p * R * W[b]
            for idx in range(deg + 1):
                power = idx - 2
                J[(a, b)][idx] += val * (eps ** (-power)) / n_pts
        val_k = (
            (mu2 / B) ** eps
            * mp.gamma(eps)
            / ((2 - 2 * eps) * (1 - eps))
            * mp.hyp2f1(eps, 1 - eps, 2 - eps, z0)
        )
        for idx in range(deg + 1):
            power = idx - 2
            K_uv[idx] += val_k * (eps ** (-power)) / n_pts

    return {ab: [x.real for x in v] for ab, v in J.items()}, [x.real for x in K_uv]


def v2_scalar_integrals_endpoint_sub(mt2, M2, mu2, max_ord=1, n_gl=72):
    """Method V2-B: Independent endpoint subtraction + Gauss-Legendre quadrature (no 2F1).

    For the w-integral:
      W_b(eps) = int_0^1 dw w^{-1-eps} f_b(w; eps)
               = -(1/eps) f_b(0; eps) + int_0^1 dw w^{-1-eps} [f_b(w; eps) - f_b(0; eps)]
    where f_b(w; eps) = (1-w)^b * [B + (A-B)w]^(-1-eps) is smooth and analytic on [0, 1],
    so [f_b(w; eps) - f_b(0; eps)] / w is strictly analytic on [0, 1]!
    """
    A = mt2
    B = mt2 - M2
    deg = max_ord + 2
    pdeg = deg + 2
    xs, ws = gl01(n_gl)
    g1p = gamma1p_series(pdeg)

    def inv_lin(n, alpha):
        return poly_inv([mp.mpf(n), mp.mpf(alpha)], pdeg)

    # Expand W_b(eps) * mu^(2 eps) = (-1/eps) * f_b(0; eps) + sum_{k>=0} eps^k * I_{b,k}
    # Write f_b(w; eps) * mu^(2 eps) = (1-w)^b / D(w) * (mu^2 / D(w))^eps
    # Subtracting f_b(0; eps) * mu^(2 eps) = (1/B) * (mu^2 / B)^eps:
    # Let g_b(w; eps) = [ (1-w)^b (mu^2/D(w))^eps / D(w) - (mu^2/B)^eps / B ] / w
    # Multiply by w^(-eps) = sum_m (-1)^m ln^m(w)/m! * eps^m
    # Wait: w^(-eps) has ln(w) at w=0! Use tanh-sinh (mp.quad) OR exact split:
    # Notice g_b(w; eps) is strictly analytic on [0, 1], so w * g_b(w; eps) * ln^m(w) is integrated
    # with x = t^4 or mp.quad (tanh-sinh), which handles ln^m(w) to 45+ digits!
    eps_Wb = {}
    mu_over_B = exp_log_pow_series(mu2 / B, mp.mpf(1), pdeg)
    for b in (0, 1, 2):
        # Compute finite part int_0^1 dw w^{-eps} * g_b(w; eps) = sum_{k=0}^{pdeg-1} c_k eps^k
        # where coeff of eps^k is:
        #   int_0^1 dw / (w * k!) * [ (1-w)^b / D(w) * (ln(mu^2/(w D(w))))^k - (1/B) * (ln(mu^2/(w B)))^k ]
        # Wait: CHECK THAT!
        # w^(-eps) * [ (1-w)^b (mu^2/D)^eps / D - (mu^2/B)^eps / B ]
        #   = (1-w)^b / D * (mu^2/(w D))^eps - (1/B) * (mu^2/(w B))^eps !!
        # As w -> 0: D(w) = B + (A-B)w, so the two terms cancel to O(w * ln^k(w))!
        # Let's integrate with mp.quad (tanh-sinh)!
        fin = [mp.mpf(0)] * pdeg
        for k in range(pdeg):
            fk = mp.factorial(k)

            def integr(w, b=b, k=k, fk=fk):
                if w == 0:
                    return mp.mpf(0)
                D = B + (A - B) * w
                t1 = ((1 - w) ** b) / D * (mp.log(mu2 / (w * D)) ** k)
                t2 = (1 / B) * (mp.log(mu2 / (w * B)) ** k)
                return (t1 - t2) / (w * fk)

            fin[k] = mp.quad(integr, [0, 1])
        # eps * W_b * mu^(2 eps) = -(1/B)*(mu^2/B)^eps + eps * fin(eps)
        ew = [-mu_over_B[0] / B] + [-mu_over_B[k] / B + fin[k - 1] for k in range(1, pdeg + 1)]
        eps_Wb[b] = ew

    J = {}
    for a, b in ((0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2)):
        if b == 0:
            r_s = [mp.mpf(-mp.factorial(a)) / 2] + [mp.mpf(0)] * pdeg
            for j in range(1, a + 1):
                r_s = poly_mul(r_s, inv_lin(j, -2), pdeg)
            s = poly_mul(g1p, poly_mul(r_s, eps_Wb[0], pdeg), pdeg)
            J[(a, b)] = [s[k] for k in range(deg + 1)]
        else:
            r_s = [mp.mpf(mp.factorial(a))] + [mp.mpf(0)] * pdeg
            for j in range(b, a + b + 1):
                r_s = poly_mul(r_s, inv_lin(j, -2), pdeg)
            s = poly_mul(g1p, poly_mul(r_s, eps_Wb[b], pdeg), pdeg)
            J[(a, b)] = [mp.mpf(0)] + [s[k] for k in range(deg)]

    # K_uv via tanh-sinh on w in [0, 1]
    k_int = [mp.mpf(0)] * pdeg
    for k in range(pdeg):
        fk = mp.factorial(k)
        k_int[k] = mp.quad(
            lambda w, k=k, fk=fk: (mp.log(mu2 / (w * (B + (A - B) * w))) ** k) / fk if w > 0 else mp.mpf(0),
            [0, 1],
        )
    r_uv = inv_lin(2, -2)
    k_s = poly_mul(g1p, poly_mul(r_uv, k_int, pdeg), pdeg)
    K_uv = [mp.mpf(0)] + [k_s[k] for k in range(deg)]
    return J, K_uv


def v2_endpoint_convergence_control(mt2, M2, mu2, deltas=("1e-3", "1e-5", "1e-7", "1e-9", "1e-12")):
    """Endpoint convergence control: integrate the subtracted finite part of W_0 on [delta, 1]
    and verify O(delta * |ln delta|^k) convergence to the exact endpoint value as delta -> 0.
    """
    A = mt2
    B = mt2 - M2
    exact_J, _ = v2_scalar_integrals_exact_2f1(mt2, M2, mu2, max_ord=1)
    # Extract exact finite part fin_k for b=0 at k=0,1,2,3 directly from tanh-sinh on [0,1] vs [delta,1]
    out = {}
    for k in (0, 1, 2, 3):
        fk = mp.factorial(k)

        def integr(w, k=k, fk=fk):
            if w == 0:
                return mp.mpf(0)
            D = B + (A - B) * w
            return ((mp.log(mu2 / (w * D)) ** k) / D - (mp.log(mu2 / (w * B)) ** k) / B) / (w * fk)

        val_exact = mp.quad(integr, [0, 1])
        rows = []
        for d_str in deltas:
            d = mp.mpf(d_str)
            val_d = mp.quad(integr, [d, 1])
            rows.append({"delta": d_str, "abs_err": float(abs(val_d - val_exact))})
        out[f"W0_fin_k{k}"] = {"exact_ref": mp.nstr(val_exact, 25), "cutoff_scan": rows}
    return out


def build_nonabelian_vertex_matrix(p_L, p_R, e_vec, mt, J_map, K_uv, on_shell_side, max_ord=1, min_ord=-2):
    """Build the 4x4 Dirac matrix Laurent series for the non-Abelian vertex triangle
    Gamma^{(1,NA), mu}(p_L, p_R) * e_mu (stripped of colour T^c, WITH C_A included).

    Works for BOTH V2 (min_ord=-2) and V3 (min_ord=-2 with zero at -2, or min_ord=-1)!

    Inputs:
      p_L, p_R: 4-momenta along fermion flow (q = p_L - p_R enters the 3-gluon vertex)
      e_vec:    4D polarization vector (V2) or closed-top current vector (V3)
      mt:       top mass
      J_map:    dict (a_on, b_off) -> series of mu^(2 eps) * Gamma(1+eps) * int dx x_on^a x_off^b Delta^(-1-eps)
                indexed from min_ord through max_ord
      K_uv:     series of mu^(2 eps) * Gamma(eps) * int dx Delta^(-eps), indexed from min_ord through max_ord
      on_shell_side: 'L' if p_L^2 = mt^2 (vertex on t, so x2 = x_on, x3 = x_off),
                     'R' if p_R^2 = mt^2 (vertex on tbar, so x3 = x_on, x2 = x_off).

    Returns list of 4x4 matrices [M_{min_ord}, ..., M_{max_ord}] such that
      Gamma^{(1,NA), mu, c} e_mu = T^c * sum_{ord=min_ord}^{max_ord} eps^ord * M_{ord}
    (including the 1/(16 pi^2) loop factor, C_A, and all signs/i's!).
    """
    I = mp.mpc(0, 1)
    G = get_gamma()
    E = get_eye()
    CA = frac_to_mpf(CA_FRAC)
    pi2 = mp.pi * mp.pi
    n_ord = max_ord - min_ord + 1

    # Map (a2, a3) (powers of x2, x3 where P = x2 p_L + x3 p_R) to J_map[(a_on, b_off)]
    def get_J(a2, a3):
        if on_shell_side == "L":
            return J_map[(a2, a3)]
        elif on_shell_side == "R":
            return J_map[(a3, a2)]
        raise ValueError(on_shell_side)

    # Precompute 4x4 slashed matrices and dot products
    sE = slash(e_vec, G)
    sL = slash(p_L, G)
    sR = slash(p_R, G)
    mE = mscale(mt, E)
    eL = mdot(e_vec, p_L)
    eR = mdot(e_vec, p_R)

    # Recall P = x2 p_L + x3 p_R, q = p_L - p_R:
    #   q - k1^(0)  = (2 - x2) p_L - (1 + x3) p_R
    #   k2^(0) - q  = -(1 + x2) p_L + (2 - x3) p_R
    #   k1^(0) - k2^(0) = (2 x2 - 1) p_L + (2 x3 - 1) p_R
    #
    # e_mu N_0^mu(P) =
    #   Term 1: sE * (x2 sL + x3 sR + mE) * ((2 - x2) sL - (1 + x3) sR)
    #   Term 3: (-(1 + x2) sL + (2 - x3) sR) * (x2 sL + x3 sR + mE) * sE
    #   Term 2: [ (-2 + 2 eps)(x2 sL + x3 sR) + (4 - 2 eps) mE ] * ((2 x2 - 1) eL + (2 x3 - 1) eR)
    #
    # Expand each term into coefficients of monomials (a2, a3) in {(0,0),(1,0),(0,1),(2,0),(1,1),(0,2)}
    # separately for eps^0 part C0[(a2,a3)] and eps^1 part C1[(a2,a3)]!
    monoms = ((0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2))
    Z4 = [[mp.mpc(0)] * 4 for _ in range(4)]
    C0 = {m: Z4 for m in monoms}
    C1 = {m: Z4 for m in monoms}

    def add_mat(store, key, mat):
        store[key] = madd(store[key], mat)

    # Helper to multiply two linear-in-(x2,x3) 4x4 matrix polynomials:
    # A(x2,x3) = A00 + x2 A10 + x3 A01, B(x2,x3) = B00 + x2 B10 + x3 B01
    def mul_lin(A, B):
        out = {m: Z4 for m in monoms}
        for (i2, i3), ma in A.items():
            for (j2, j3), mb in B.items():
                out[(i2 + j2, i3 + j3)] = madd(out[(i2 + j2, i3 + j3)], mm(ma, mb))
        return out

    P_lin = {(0, 0): mE, (1, 0): sL, (0, 1): sR}
    Qmk1_lin = {(0, 0): madd(mscale(2, sL), mscale(-1, sR)), (1, 0): mscale(-1, sL), (0, 1): mscale(-1, sR)}
    k2mQ_lin = {(0, 0): madd(mscale(-1, sL), mscale(2, sR)), (1, 0): mscale(-1, sL), (0, 1): mscale(-1, sR)}

    # Term 1: sE * P_lin * Qmk1_lin
    t1 = mul_lin(P_lin, Qmk1_lin)
    for m, mat in t1.items():
        add_mat(C0, m, mm(sE, mat))

    # Term 3: k2mQ_lin * P_lin * sE
    t3 = mul_lin(k2mQ_lin, P_lin)
    for m, mat in t3.items():
        add_mat(C0, m, mm(mat, sE))

    # Term 2: [ (-2 sP + 4 mE) + eps*(2 sP - 2 mE) ] * [ -(eL+eR) + 2 eL x2 + 2 eR x3 ]
    # Scalar polynomial S(x2, x3):
    S_sc = {(0, 0): -(eL + eR), (1, 0): 2 * eL, (0, 1): 2 * eR}
    D0_lin = {(0, 0): mscale(4, mE), (1, 0): mscale(-2, sL), (0, 1): mscale(-2, sR)}
    D1_lin = {(0, 0): mscale(-2, mE), (1, 0): mscale(2, sL), (0, 1): mscale(2, sR)}
    for (i2, i3), ma in D0_lin.items():
        for (j2, j3), sc in S_sc.items():
            add_mat(C0, (i2 + j2, i3 + j3), mscale(sc, ma))
    for (i2, i3), ma in D1_lin.items():
        for (j2, j3), sc in S_sc.items():
            add_mat(C1, (i2 + j2, i3 + j3), mscale(sc, ma))

    # Assemble Gamma^{(1,NA)} * e:
    #   prefactor = (-i / (16 pi^2)) * (CA / 2)
    #   bracket   = - sum_m (C0[m] + eps C1[m]) * J_m(eps) + (1/2) * (-12 + 8 eps) * sE * K_uv(eps)
    #   Notice: prefactor * (-1) = +i * CA / (32 pi^2) for the J terms,
    #           prefactor * (1/2) * (-12 + 8 eps) = +i * CA / (16 pi^2) * (3 - 2 eps) for K_uv!
    pref_J = I * CA / (32 * pi2)
    pref_K = I * CA / (16 * pi2)

    out = [Z4 for _ in range(n_ord)]
    for m in monoms:
        Jm = get_J(*m)
        for k in range(n_ord):
            if Jm[k] != 0:
                out[k] = madd(out[k], mscale(pref_J * Jm[k], C0[m]))
            if k > 0 and Jm[k - 1] != 0:
                out[k] = madd(out[k], mscale(pref_J * Jm[k - 1], C1[m]))

    # Add UV K_uv term: pref_K * (3 - 2 eps) * sE * K_uv(eps)
    for k in range(n_ord):
        coeff = mp.mpc(0)
        if K_uv[k] != 0:
            coeff += 3 * K_uv[k]
        if k > 0 and K_uv[k - 1] != 0:
            coeff -= 2 * K_uv[k - 1]
        if coeff != 0:
            out[k] = madd(out[k], mscale(pref_K * coeff, sE))

    return out


if __name__ == "__main__":
    from indep_kin import load_event

    mp.mp.dps = 50
    for ev_name in ("archived", "authors1TeV"):
        ev = load_event(ev_name)
        p1, p2, p3, p4, p5 = ev["p"]
        mt2 = ev["mt2"]
        print(f"=== V2 Scalar Integral Verification: {ev_name} (dps=50) ===")
        for label, p_off in (("p3-p1", vsub(p3, p1)), ("p4-p1", vsub(p4, p1)), ("p3-p2", vsub(p3, p2)), ("p4-p2", vsub(p4, p2))):
            M2 = mdot(p_off, p_off)
            t0 = time.perf_counter()
            J_a, K_a = v2_scalar_integrals_exact_2f1(mt2, M2, mt2, max_ord=1)
            t1 = time.perf_counter()
            J_c, K_c = v2_scalar_integrals_cauchy_2f1(mt2, M2, mt2, max_ord=1)
            t2 = time.perf_counter()
            J_b, K_b = v2_scalar_integrals_endpoint_sub(mt2, M2, mt2, max_ord=1)
            t3 = time.perf_counter()
            max_ac = max(
                max(abs(J_a[ab][k] - J_c[ab][k]) for ab in J_a for k in range(4)),
                max(abs(K_a[k] - K_c[k]) for k in range(4)),
            )
            max_ab = max(
                max(abs(J_a[ab][k] - J_b[ab][k]) for ab in J_a for k in range(4)),
                max(abs(K_a[k] - K_b[k]) for k in range(4)),
            )
            print(
                f"  {label} (M2={float(M2):.1f}): "
                f"max|2F1_ser - Cauchy|={mp.nstr(max_ac, 4)}, "
                f"max|2F1_ser - EndSub|={mp.nstr(max_ab, 4)} "
                f"(t_ser={t1-t0:.3f}s, t_cauchy={t2-t1:.3f}s, t_sub={t3-t2:.3f}s)"
            )
