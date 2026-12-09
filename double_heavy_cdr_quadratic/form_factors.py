"""Fixed-event contour form factors, extracted by freeze.py from the pinned source."""

import math

from series import ordered_sum

PI = math.pi
ZETA3 = 1.2020569031595942854
LOOP = 1 / (16 * PI**2)
TF = 0.5
_GL_CACHE = {}


def gauss_legendre(n):
    if n in _GL_CACHE:
        return _GL_CACHE[n]
    pts = []
    for i in range(n):
        x = math.cos(PI * (i + 0.75) / (n + 0.5))
        for _ in range(30):
            p0, p1 = 1.0, x
            for j in range(2, n + 1):
                p0, p1 = p1, ((2 * j - 1) * x * p1 - (j - 1) * p0) / j
            dp = n * (p0 - x * p1) / (1.0 - x * x)
            dx = p1 / dp
            x -= dx
            if abs(dx) < 1e-15:
                break
        pts.append((0.5 * (1.0 + x), 1.0 / ((1.0 - x * x) * dp * dp)))
    _GL_CACHE[n] = pts
    return pts


def gamma1_series(L_scale):
    """Expand exp(gamma_E epsilon) Gamma(1+epsilon) (mu²/M²)^epsilon."""
    z2 = PI * PI / 12.0
    log_scale = L_scale
    return [
        1.0,
        log_scale,
        0.5 * log_scale * log_scale + z2,
        log_scale**3 / 6.0 + log_scale * z2 - ZETA3 / 3.0,
    ]


def exp_neg_eps_logF(logF, n=4):
    """F^{-eps} = sum_{k=0..n-1} (-logF)^k / k! eps^k."""
    x = -logF
    out = [1.0 + 0j]
    for k in range(1, n):
        out.append(out[-1] * x / k)
    return out


def deform_quad(t, lin, quad, scale, do_deform):
    if not do_deform:
        f = 1.0 + lin * t + quad * t * t
        return complex(t), 1.0 + 0j, complex(f), complex(math.log(f))
    k = 1.5 / max(abs(scale), 1e-12)
    slope = lin + 2.0 * quad * t
    im = -k * t * (1.0 - t) * slope
    x = complex(t, im)
    jac = complex(1.0, -k * ((1.0 - 2.0 * t) * slope + 2.0 * quad * t * (1.0 - t)))
    f = complex(1.0 + lin * t + quad * (t * t - im * im), slope * im)
    logf = complex(math.log(abs(f)), math.atan2(min(f.imag, -0.0), f.real))
    return x, jac, f, logf


def eval_open_H_weight(s_hat, mu2, M, n=256):
    """Evaluate the reduced open-H coefficient from the massive tadpole, bubble and on-shell triangle."""
    s = s_hat / (M * M)
    L = math.log(mu2 / (M * M))
    g_sc = gamma1_series(L)  # exp(gamma_E eps) Gamma(1+eps) (mu^2/M^2)^eps
    rule = gauss_legendre(n)
    deform = s > 4.0
    b_int = [0j] * 4
    c_int = [0j] * 4
    for t, w in rule:
        x, dx, _, logf = deform_quad(t, -s, s, s, deform)
        fe = exp_neg_eps_logF(logf, 4)  # [1, -logF, logF^2/2, -logF^3/6]
        wf = dx * w
        for k in range(4):
            b_int[k] += wf * fe[k]
        # Integrating one parameter gives C0=−Γ(1+ε) ∫(F^(−ε)−1)/(s ε x) dx.
        cf = wf / (x * s)
        c_int[1] += cf * logf
        c_int[2] += cf * (-0.5 * logf * logf)
        c_int[3] += cf * (logf**3 / 6.0)

    if s > 4.0:
        beta = math.sqrt(1.0 - 4.0 / s)
        xs = (1.0 - beta) / (1.0 + beta)
        ln_x_ipi = complex(math.log(xs), PI)
        b0_exact_0 = 2.0 + beta * ln_x_ipi
        c0_exact_0 = 0.5 * ln_x_ipi * ln_x_ipi / s
        b0_analytic_dev = abs(b_int[1] - b0_exact_0)
        c0_analytic_dev = abs(c_int[1] - c0_exact_0)
    else:
        b0_analytic_dev = 0.0
        c0_analytic_dev = 0.0

    a_int = [1.0 + 0j, 1.0 + 0j, 1.0 + 0j, 1.0 + 0j]

    inv3 = [(2.0 / 3.0) ** k / 3.0 for k in range(4)]
    # In D=4−2ε the A0, B0, C0 coefficients are 12(D−2)/[(D−1)s],
    # 2(D−4)/[(D−2)(D−1)]−24/[(D−1)s] and −8/(D−2).
    c_a = [12.0 * (2.0 * inv3[0] if k == 0 else -inv3[k]) / s for k in range(4)]
    massless_b = [-2.0 * ordered_sum(inv3[:k]) for k in range(4)]
    c_b = [massless_b[k] - 24.0 * inv3[k] / s for k in range(4)]
    c_c = [-4.0] * 4

    raw = [0j] * 4
    for k in range(4):
        raw[k] = ordered_sum(
            c_a[j] * a_int[k - j] + c_b[j] * b_int[k - j] + c_c[j] * c_int[k - j] for j in range(k + 1)
        )
    res = [ordered_sum(raw[j] * g_sc[k - j] for j in range(k + 1)) * (TF * LOOP) for k in range(4)]
    return res, (b0_analytic_dev, c0_analytic_dev)


def eval_Hgg_triangle_FV(t_phys, h_phys, mu2, M, n=48):
    """Evaluate the dimensionless Hg g* form factor for one on-shell gluon. The current supplies its 1/M factor."""
    t = t_phys / (M * M)
    h = h_phys / (M * M)
    L = math.log(mu2 / (M * M))
    g_sc = gamma1_series(L)
    rule = gauss_legendre(n)
    I_raw = [0j] * 4  # eps^0..eps^3
    for x3, w3 in rule:
        one_m_x3 = 1.0 - x3
        base = 1.0 - x3 * one_m_x3 * t
        for u, wu in rule:
            x2 = one_m_x3 * u
            delta = base - x2 * x3 * (h - t)
            logd = math.log(delta)
            fe = exp_neg_eps_logF(logd, 4)
            w = (w3 * wu * one_m_x3) * (1.0 - 4.0 * x2 * x3) / delta
            for k in range(4):
                I_raw[k] += w * fe[k]
    # Two loop orientations and the Dirac trace give 8 T_F ℓ. The integral
    # tends to 1/3 in the low-energy limit of the fixed unit Yukawa coupling.
    f_eps0_to_2 = [ordered_sum(I_raw[j] * g_sc[k - j] for j in range(k + 1)) * (8.0 * TF * LOOP) for k in range(3)]
    return [0j, f_eps0_to_2[0], f_eps0_to_2[1], f_eps0_to_2[2]]


def eval_Hgsgs_triangle(s_phys, u_phys, h_phys, mu2, M, n=96):
    """Evaluate metric and momentum form factors of H g* g* on a deformed contour, with q²=s, r²=u and (q+r)²=h."""
    s = s_phys / (M * M)
    u = u_phys / (M * M)
    h = h_phys / (M * M)
    qr = 0.5 * (h - s - u)
    L = math.log(mu2 / (M * M))
    g_sc = gamma1_series(L)
    rule_z = gauss_legendre(n)
    rule_t = gauss_legendre(n)
    threshold = (s > 4.0) or (u > 4.0) or (h > 4.0)
    Imom = [0j] * 4
    Imet = [0j] * 4
    for v, wv in rule_z:
        # Cluster above the two-heavy threshold of u with z=1−v².
        z = 1.0 - v * v
        wz = wv * (2.0 * v)
        a = (1.0 - z) * s + z * u
        quad = a - h * z * (1.0 - z)
        for t, wt in rule_t:
            r, dr, f, logf = deform_quad(t, -a, quad, a, threshold)
            fe = exp_neg_eps_logF(logf, 4)
            x2 = r * (1.0 - z)
            x3 = r * z
            one_m_4 = 1.0 - 4.0 * x2 * x3
            # Decompose the Dirac trace into g^μν and r^μ q^ν.
            c_mom = one_m_4
            c_met = -qr * one_m_4 + x2 * (1.0 - 2.0 * x2) * s + x3 * (1.0 - 2.0 * x3) * u
            base = (r * dr * wt * wz) / f
            for k in range(3):
                Imom[k] += base * c_mom * fe[k]
                Imet[k] += base * c_met * fe[k]
    fac_mom = (8.0 * TF * LOOP) / M
    fac_met = (8.0 * TF * LOOP) * M
    fmom = [0j] + [ordered_sum(Imom[j] * g_sc[k - j] for j in range(k + 1)) * fac_mom for k in range(3)]
    fmet = [0j] + [ordered_sum(Imet[j] * g_sc[k - j] for j in range(k + 1)) * fac_met for k in range(3)]
    return fmet, fmom
