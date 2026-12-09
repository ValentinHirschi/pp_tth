"""Independent, signed Feynman-parameter controls for the six non-box gg classes.

Predictions use only the event momenta and mass. The reference projections enter
in compare_event after every central and mass derivative has been calculated.
The colour basis is TaTb, TbTa, δab1, with all couplings and the top Yukawa unity.
The mass variation leaves the spinors, momenta, Yukawa and scale fixed.
"""

import csv
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
PI = math.pi
ZETA3 = 1.2020569031595942854
LOOP = 1 / (16 * PI**2)
TF = 0.5
CLASSES = ("open_H", "compton_R1", "compton_R2", "triangle_R1", "triangle_R2", "triangle_S")


def check(condition, message):
    if not condition:
        raise ValueError(message)


def gell_mann_T():
    """Return 8 generators T^a = lambda^a / 2 as 3x3 complex matrices."""
    s3 = 1.0 / math.sqrt(3.0)
    mats = [
        [[0, 0.5, 0], [0.5, 0, 0], [0, 0, 0]],
        [[0, -0.5j, 0], [0.5j, 0, 0], [0, 0, 0]],
        [[0.5, 0, 0], [0, -0.5, 0], [0, 0, 0]],
        [[0, 0, 0.5], [0, 0, 0], [0.5, 0, 0]],
        [[0, 0, -0.5j], [0, 0, 0], [0.5j, 0, 0]],
        [[0, 0, 0], [0, 0, 0.5], [0, 0.5, 0]],
        [[0, 0, 0], [0, 0, -0.5j], [0, 0.5j, 0]],
        [[0.5 * s3, 0, 0], [0, 0.5 * s3, 0], [0, 0, -s3]],
    ]
    return [[[complex(x) for x in row] for row in m] for m in mats]


def build_su3_gram():
    T = gell_mann_T()
    gram = [[0j] * 3 for _ in range(3)]
    for a in range(8):
        for b in range(8):
            for k in range(3):
                for l in range(3):
                    ab = sum(T[a][k][m] * T[b][m][l] for m in range(3))
                    ba = sum(T[b][k][m] * T[a][m][l] for m in range(3))
                    dd = 1.0 + 0j if (a == b and k == l) else 0j
                    vec = (ab, ba, dd)
                    for i in range(3):
                        for j in range(3):
                            gram[i][j] += vec[i].conjugate() * vec[j]
    return gram


GG_GRAM = build_su3_gram()


def col_ip(left, right):
    s = 0j
    for i in range(3):
        for j in range(3):
            s += left[i].conjugate() * GG_GRAM[i][j] * right[j]
    return s


def dot4(a, b):
    return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]


def gamma_act(mu, x):
    """Contravariant chiral-basis gamma^mu acting on 4-spinor x."""
    if mu == 0:
        return (x[2], x[3], x[0], x[1])
    if mu == 1:
        return (x[3], x[2], -x[1], -x[0])
    if mu == 2:
        return (-1j * x[3], 1j * x[2], 1j * x[1], -1j * x[0])
    if mu == 3:
        return (x[2], -x[3], -x[0], x[1])
    raise ValueError(mu)


def slash_act(v, x):
    g0 = gamma_act(0, x)
    g1 = gamma_act(1, x)
    g2 = gamma_act(2, x)
    g3 = gamma_act(3, x)
    return tuple(g0[j] * v[0] - g1[j] * v[1] - g2[j] * v[2] - g3[j] * v[3] for j in range(4))


def bil(u_row, v_col):
    return sum(u_row[j] * v_col[j] for j in range(4))


def ubar_from_u(u):
    return (u[2].conjugate(), u[3].conjugate(), u[0].conjugate(), u[1].conjugate())


def build_massive_spinors(p, m):
    """Construct chiral-basis helicity spinors and check their Dirac equations."""
    E, px, py, pz = p
    pmag = math.sqrt(px * px + py * py + pz * pz)
    if pmag < 1e-15:
        chi_p = (1.0 + 0j, 0j)
        chi_m = (0j, 1.0 + 0j)
    else:
        if pmag + pz > 1e-15 * pmag:
            den = math.sqrt(2.0 * pmag * (pmag + pz))
            chi_p = ((pmag + pz) / den + 0j, complex(px, py) / den)
            chi_m = (complex(-px, py) / den, (pmag + pz) / den + 0j)
        else:
            chi_p = (0j, 1.0 + 0j)
            chi_m = (-1.0 + 0j, 0j)
    sp = math.sqrt(max(0.0, E + pmag))
    sm = math.sqrt(max(0.0, E - pmag))
    u_plus = (sm * chi_p[0], sm * chi_p[1], sp * chi_p[0], sp * chi_p[1])
    u_minus = (sp * chi_m[0], sp * chi_m[1], sm * chi_m[0], sm * chi_m[1])
    v_plus = (sp * chi_m[0], sp * chi_m[1], -sm * chi_m[0], -sm * chi_m[1])
    v_minus = (sm * chi_p[0], sm * chi_p[1], -sp * chi_p[0], -sp * chi_p[1])
    for u in (u_minus, u_plus):
        res = [slash_act(p, u)[j] - m * u[j] for j in range(4)]
        check(max(map(abs, res)) < 1e-11 * E, "external spinor Dirac equation")
    for v in (v_minus, v_plus):
        res = [slash_act(p, v)[j] + m * v[j] for j in range(4)]
        check(max(map(abs, res)) < 1e-11 * E, "external spinor Dirac equation")
    return (ubar_from_u(u_minus), ubar_from_u(u_plus)), (v_minus, v_plus)


def build_gluon_pols(p):
    """Exact transverse circular polarizations for massless gluon along +-z (or general direction)."""
    E, px, py, pz = p
    pt = math.hypot(px, py)
    pmag = math.sqrt(px * px + py * py + pz * pz)
    if pt < 1e-13 * pmag:
        s = 1.0 if pz >= 0 else -1.0
        em = (0j, 1.0 / math.sqrt(2.0), -1j * s / math.sqrt(2.0), 0j)
        ep = (0j, -1.0 / math.sqrt(2.0), -1j * s / math.sqrt(2.0), 0j)
    else:
        ct, st = pz / pmag, pt / pmag
        cp, sp = px / pt, py / pt
        eth = (0.0, ct * cp, ct * sp, -st)
        eph = (0.0, -sp, cp, 0.0)
        em = tuple((eth[mu] - 1j * eph[mu]) / math.sqrt(2.0) for mu in range(4))
        ep = tuple((-eth[mu] - 1j * eph[mu]) / math.sqrt(2.0) for mu in range(4))
    for e in (em, ep):
        check(abs(dot4(e, p)) < 1e-12 * E, "gluon transversality")
        check(abs(dot4(e, [x.conjugate() for x in e]) + 1) < 1e-14, "gluon polarization normalization")
    return (em, ep)


def prop_apply(p, M, x):
    d = 1.0 / (dot4(p, p) - M * M)
    px = slash_act(p, x)
    return tuple((px[j] + M * x[j]) * d for j in range(4))


def prop_ins(p, M, x, m_scale):
    """m_scale * d/dM [(p/+M)/(p^2-M^2)] x."""
    d = 1.0 / (dot4(p, p) - M * M)
    s = prop_apply(p, M, x)
    return tuple(m_scale * (x[j] * d + 2.0 * M * s[j] * d) for j in range(4))


def prop_apply_row(u, p, M):
    """Row u (p/+M)/(p^2-M^2)."""
    d = 1.0 / (dot4(p, p) - M * M)
    res = []
    for j in range(4):
        ej = [0j] * 4
        ej[j] = 1.0 + 0j
        res.append((bil(u, slash_act(p, ej)) + M * u[j]) * d)
    return tuple(res)


def prop_ins_row(u, p, M, m_scale):
    d = 1.0 / (dot4(p, p) - M * M)
    s = prop_apply_row(u, p, M)
    return tuple(m_scale * (u[j] * d + 2.0 * M * s[j] * d) for j in range(4))


def eval_tree_and_currents(mom, m_on, mh, ext, M, insertion=False):
    """Return the ordered Born, open-H and Compton currents, the three-gluon current divided by s, and the top vector current."""
    p1, p2, pt, ptb, k = mom
    e1, e2, u, v = ext
    s = 2.0 * dot4(p1, p2)
    pair = dot4(e1, e2)
    e1p2 = dot4(e1, p2)
    e2p1 = dot4(e2, p1)
    # Incoming gluons p1,p2 give (e1·e2)(p1−p2) plus the two transverse terms.
    v3g = tuple(
        (pair * (p1[mu] - p2[mu]) + 2.0 * e2[mu] * e1p2 - 2.0 * e1[mu] * e2p1) / s for mu in range(4)
    )

    q_top = [pt[i] + k[i] for i in range(4)]
    q_anti = [-ptb[i] - k[i] for i in range(4)]
    if not insertion:
        u_top = prop_apply_row(u, q_top, M)
        v_anti = prop_apply(q_anti, M, v)
    else:
        u_top = prop_ins_row(u, q_top, M, m_on)
        v_anti = prop_ins(q_anti, M, v, m_on)
    h_cur = tuple(bil(u_top, gamma_act(mu, v)) + bil(u, gamma_act(mu, v_anti)) for mu in range(4))
    s_chan = dot4(h_cur, v3g)

    trans = pair - 2.0 * e1p2 * e2p1 / s
    pdiff = [p1[i] - p2[i] for i in range(4)]
    j_light = trans * dot4(h_cur, pdiff) / s

    inp = [p1, p2, [-x for x in k]]

    def vtx(idx, x):
        if idx == 2:
            return x
        return slash_act(e1 if idx == 0 else e2, x)

    # In the TaTb, TbTa basis the s-channel commutator has opposite entries.
    born = [s_chan, -s_chan]
    for order, (first, second) in enumerate(((0, 1), (1, 0))):
        for a, b, c_i in ((2, first, second), (first, 2, second), (first, second, 2)):
            p_left = [pt[mu] - inp[a][mu] for mu in range(4)]
            p_right = [inp[c_i][mu] - ptb[mu] for mu in range(4)]
            vc = vtx(c_i, v)
            if not insertion:
                sr = prop_apply(p_right, M, vc)
                mb = vtx(b, sr)
                sl = prop_apply(p_left, M, mb)
                born[order] += bil(u, vtx(a, sl))
            else:
                sr = prop_apply(p_right, M, vc)
                dsr = prop_ins(p_right, M, vc, m_on)
                mb = vtx(b, sr)
                dsl = prop_ins(p_left, M, mb, m_on)
                sl_dsr = prop_apply(p_left, M, vtx(b, dsr))
                born[order] += bil(u, vtx(a, tuple(dsl[j] + sl_dsr[j] for j in range(4))))

    beams = [p1, p2]
    pols = [e1, e2]
    compton = []
    for a in range(2):
        b = 1 - a
        pa_hat = [beams[a][i] / m_on for i in range(4)]
        ra_hat = [(k[i] - beams[a][i]) / m_on for i in range(4)]
        ta = (mh * mh - 2.0 * dot4(k, beams[a])) / (m_on * m_on)
        pr = dot4(pa_hat, ra_hat)
        p_left = [pt[i] - beams[b][i] for i in range(4)]
        p_right = [beams[b][i] - ptb[i] for i in range(4)]
        vb = slash_act(pols[b], v)
        va = slash_act(pols[a], v)
        vp = slash_act(pa_hat, v)
        if not insertion:
            rs = prop_apply(p_right, M, vb)
            ls = prop_apply(p_left, M, va)
            lp = prop_apply(p_left, M, vp)
        else:
            rs = prop_ins(p_right, M, vb, m_on)
            ls = prop_ins(p_left, M, va, m_on)
            lp = prop_ins(p_left, M, vp, m_on)
        left_metric = bil(u, slash_act(pols[b], ls))
        right_metric = bil(u, slash_act(pols[a], rs))
        er = dot4(pols[a], ra_hat)
        left_crossed = bil(u, slash_act(pols[b], lp)) * er
        right_crossed = bil(u, slash_act(pa_hat, rs)) * er
        o = [0j, 0j]
        o[b] = (left_crossed - pr * left_metric) / (m_on * ta)
        o[a] = (right_crossed - pr * right_metric) / (m_on * ta)
        compton.append(tuple(o))

    j_top = tuple(bil(u, gamma_act(mu, v)) for mu in range(4))
    return born, j_light, compton, v3g, j_top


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
    massless_b = [-2.0 * sum(inv3[:k]) for k in range(4)]
    c_b = [massless_b[k] - 24.0 * inv3[k] / s for k in range(4)]
    c_c = [-4.0] * 4

    raw = [0j] * 4
    for k in range(4):
        raw[k] = sum(
            c_a[j] * a_int[k - j] + c_b[j] * b_int[k - j] + c_c[j] * c_int[k - j] for j in range(k + 1)
        )
    res = [sum(raw[j] * g_sc[k - j] for j in range(k + 1)) * (TF * LOOP) for k in range(4)]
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
    f_eps0_to_2 = [sum(I_raw[j] * g_sc[k - j] for j in range(k + 1)) * (8.0 * TF * LOOP) for k in range(3)]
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
    fmom = [0j] + [sum(Imom[j] * g_sc[k - j] for j in range(k + 1)) * fac_mom for k in range(3)]
    fmet = [0j] + [sum(Imet[j] * g_sc[k - j] for j in range(k + 1)) * fac_met for k in range(3)]
    return fmet, fmom


def five_pt_deriv(f, h):
    a, b, c, d = f(1.0 + 2 * h), f(1.0 + h), f(1.0 - h), f(1.0 - 2 * h)
    return [(-a[k] + 8 * b[k] - 8 * c[k] + d[k]) / (12.0 * h) for k in range(len(a))]


def richardson_deriv(f, h):
    d1 = five_pt_deriv(f, h)
    d2 = five_pt_deriv(f, h / 2.0)
    return [(16.0 * d2[k] - d1[k]) / 15.0 for k in range(len(d1))]


def calculate(mom, mt):
    p1, p2, pt, ptb, k = mom
    mu2 = mt * mt
    mh = math.sqrt(dot4(k, k))
    s_hat = 2.0 * dot4(p1, p2)
    u_hat = dot4([pt[i] + ptb[i] for i in range(4)], [pt[i] + ptb[i] for i in range(4)])
    t_hat = [mh * mh - 2.0 * dot4(k, p1), mh * mh - 2.0 * dot4(k, p2)]

    pol1 = build_gluon_pols(p1)
    pol2 = build_gluon_pols(p2)
    ubars, _ = build_massive_spinors(pt, mt)
    _, vs = build_massive_spinors(ptb, mt)
    exts = [
        (pol1[a], pol2[b], ubars[c], vs[d])
        for a in range(2)
        for b in range(2)
        for c in range(2)
        for d in range(2)
    ]

    born_list = []
    ward_max = 0.0
    bb_2 = 0.0
    bdb_2 = 0j
    bdb_hel_im_max = 0.0
    for ext in exts:
        b, _, _, _, _ = eval_tree_and_currents(mom, mt, mh, ext, mt, False)
        db, _, _, _, _ = eval_tree_and_currents(mom, mt, mh, ext, mt, True)
        born_list.append(b)
        b3 = (b[0], b[1], 0j)
        db3 = (db[0], db[1], 0j)
        bb_2 += 2.0 * col_ip(b3, b3).real
        ip_db = 2.0 * col_ip(b3, db3)
        bdb_2 += ip_db
        bdb_hel_im_max = max(bdb_hel_im_max, abs(ip_db.imag))
        for wext in ((p1, ext[1], ext[2], ext[3]), (ext[0], p2, ext[2], ext[3])):
            bw, jlw, _, _, _ = eval_tree_and_currents(mom, mt, mh, wext, mt, False)
            ward_max = max(ward_max, abs(bw[0]), abs(bw[1]), abs(jlw))

    def bb_at(lam):
        s_val = 0.0
        for ext in exts:
            b, _, _, _, _ = eval_tree_and_currents(mom, mt, mh, ext, lam * mt, False)
            b3 = (b[0], b[1], 0j)
            s_val += col_ip(b3, b3).real
        return [s_val]

    d_bb_fd = richardson_deriv(bb_at, 1e-3)[0]
    born_relation_dev = abs(d_bb_fd - bdb_2.real) / abs(bdb_2.real)

    def eval_6_classes(lam, n_open=192, n_tri=36, n_triS=44):
        M = lam * mt
        w_open, _ = eval_open_H_weight(s_hat, mu2, M, n=n_open)
        fv = [eval_Hgg_triangle_FV(t_hat[a], mh * mh, mu2, M, n=n_tri) for a in range(2)]
        fmet_S, fmom_S = eval_Hgsgs_triangle(s_hat, u_hat, mh * mh, mu2, M, n=n_triS)

        res = {key: [0j] * 4 for key in CLASSES}
        q_s = [p1[i] + p2[i] for i in range(4)]
        r_s = [-(pt[i] + ptb[i]) for i in range(4)]

        for idx, ext in enumerate(exts):
            b3 = (born_list[idx][0], born_list[idx][1], 0j)
            _, jl, comp, v3g, jtop = eval_tree_and_currents(mom, mt, mh, ext, M, False)
            e1, e2, _, _ = ext

            c_open = 2.0 * col_ip(b3, (jl, -jl, 0j))
            for o in range(4):
                res["open_H"][o] += c_open * w_open[o]

            for a, key in ((0, "compton_R1"), (1, "compton_R2")):
                c_comp = 2.0 * col_ip(b3, (comp[a][0], comp[a][1], 0j))
                for o in range(4):
                    res[key][o] += c_comp * (fv[a][o] / lam)

            beams_p = [p1, p2]
            pols_e = [e1, e2]
            # The commutator changes sign when the incoming beam is reversed.
            # Three-gluon momenta enter as −r_a, p_b and −(p_t+p_tbar).
            for a, key, col_sign in ((0, "triangle_R1", +1.0), (1, "triangle_R2", -1.0)):
                b_i = 1 - a
                pa = beams_p[a]
                pb = beams_p[b_i]
                ea = pols_e[a]
                eb = pols_e[b_i]
                ra = [k[i] - pa[i] for i in range(4)]
                q1 = [-x for x in ra]
                q2 = pb
                q3 = r_s
                ea_ra = dot4(ea, ra)
                pa_ra = dot4(pa, ra)
                t_vec = tuple(ea_ra * pa[nu] - pa_ra * ea[nu] for nu in range(4))
                q12 = [q1[i] - q2[i] for i in range(4)]
                q23 = [q2[i] - q3[i] for i in range(4)]
                q31 = [q3[i] - q1[i] for i in range(4)]
                v_con = (
                    dot4(t_vec, eb) * dot4(q12, jtop)
                    + dot4(eb, jtop) * dot4(q23, t_vec)
                    + dot4(jtop, t_vec) * dot4(q31, eb)
                )
                amp_c = col_sign * v_con / (M * t_hat[a] * u_hat)
                c_tri = 2.0 * col_ip(b3, (amp_c, -amp_c, 0j))
                for o in range(4):
                    res[key][o] += c_tri * fv[a][o]

            # The s-channel uses [Ta,Tb] and the same outgoing top current.
            c_met_kin = dot4(v3g, jtop) / u_hat
            c_mom_kin = (dot4(v3g, r_s) * dot4(q_s, jtop)) / u_hat
            ip_met = 2.0 * col_ip(b3, (c_met_kin, -c_met_kin, 0j))
            ip_mom = 2.0 * col_ip(b3, (c_mom_kin, -c_mom_kin, 0j))
            for o in range(4):
                res["triangle_S"][o] += ip_met * fmet_S[o] + ip_mom * fmom_S[o]

        return res

    _, (b0_dev, c0_dev) = eval_open_H_weight(s_hat, mu2, mt, n=256)
    c_lam1 = eval_6_classes(1.0, n_open=256, n_tri=48, n_triS=160)

    thr_s = math.sqrt(s_hat / (4.0 * mt * mt)) - 1.0
    thr_u = math.sqrt(u_hat / (4.0 * mt * mt)) - 1.0
    step = min(thr_s / 25.0, thr_u / 25.0, 2e-3)

    lam_pts = [1.0 + s * h for h in (step, step / 2.0) for s in (-2, -1, 1, 2)]
    cache = {lam: eval_6_classes(lam, n_open=256, n_tri=40, n_triS=144) for lam in dict.fromkeys(lam_pts)}

    derivatives = {key: richardson_deriv(lambda lam, cls=key: cache[lam][cls], step) for key in CLASSES}
    diagnostics = {
        "born_2bb": bb_2,
        "born_2bdb": [bdb_2.real, bdb_2.imag],
        "born_squared_derivative_relative": born_relation_dev,
        "max_single_helicity_born_derivative_imag_over_sum": bdb_hel_im_max / abs(bdb_2.real),
        "ward_absolute": ward_max,
        "bubble_closed_form_absolute": b0_dev,
        "triangle_closed_form_absolute": c0_dev,
        "mass_step": step,
    }
    return c_lam1, derivatives, diagnostics


def relative_difference(predicted, reference):
    return max(abs(x - y) for x, y in zip(predicted, reference, strict=True)) / max(map(abs, reference))


def compare_event(event, native, packet, madloop_row, prediction):
    central, derivative, diag = prediction
    projections = native["projections"]
    b2 = 2 * native["born_spin_colour_sum"]
    check(abs(diag["born_2bb"] / b2 - 1) < 1e-13, f"{event}: spin/colour Born")
    bdb = complex(*packet["born_mass_interference_hv"])
    check(abs(complex(*diag["born_2bdb"]) / bdb - 1) < 1e-13, f"{event}: Born mass insertion")
    check(
        diag["born_squared_derivative_relative"] < 1e-9 and diag["ward_absolute"] < 1e-12,
        f"{event}: Born differentiation or Ward identity",
    )
    check(
        max(diag["bubble_closed_form_absolute"], diag["triangle_closed_form_absolute"]) < 1e-12,
        f"{event}: analytic scalar values",
    )

    def projected(key, part):
        return [complex(*v) for v in projections[f"{key}:{part}"]["2<B|.>_hv"][1:5]]

    differences = {}
    for key in CLASSES:
        c = relative_difference(central[key], projected(key, "central"))
        d = relative_difference(derivative[key], projected(key, "total"))
        near_threshold = event == "archived_500gev" and key == "triangle_S"
        check(
            c < (5e-11 if near_threshold else 5e-12),
            f"{event} {key}: signed central relative difference {c}",
        )
        check(
            d < (2e-8 if near_threshold else 6e-11),
            f"{event} {key}: signed derivative relative difference {d}",
        )
        differences[key] = {
            "central_relative": c,
            "derivative_relative": d,
            "central": [[z.real, z.imag] for z in central[key]],
            "derivative": [[z.real, z.imag] for z in derivative[key]],
        }
    closed_higgs = complex(
        float(madloop_row["finite_closed_higgs_re"]), float(madloop_row["finite_closed_higgs_im"])
    )
    box = closed_higgs - sum(central[key][1] for key in CLASSES if key != "open_H")
    reference = complex(*projections["box:central"]["2<B|.>_hv"][2])
    residual = abs(box - reference) / abs(reference)
    check(residual < 6e-11, f"{event}: finite box from MadLoop subtraction {residual}")
    return {"classes": differences, "finite_box_central_relative": residual, "checks": diag}


def verify(fixture):
    exact = ((16 / 3, -2 / 3, 4), (-2 / 3, 16 / 3, 4), (4, 4, 24))
    gram_error = max(
        abs(x - y) for row, ref in zip(GG_GRAM, exact, strict=True) for x, y in zip(row, ref, strict=True)
    )
    check(gram_error < 1e-13, "explicit SU(3) colour traces")
    with (ROOT / "benchmarks/oracle/two_loop_gg/closed_higgs_colours.csv").open() as f:
        ml = {r["point"]: r for r in csv.DictReader(f) if r["helicity"] == "sum"}
    events = {}
    for event, short in (("authors_1tev", "authors"), ("archived_500gev", "archived")):
        n = fixture["native"][event]
        result = calculate(n["momenta"], n["top_mass"])
        packet = fixture["packets"][event]
        events[event] = compare_event(event, n, packet, ml[short], result)
        # Invert one reference class at a time without touching the prediction.
        # Failure must come from that same signed comparison, before box subtraction.
        tested = 0
        for key in CLASSES:
            for part, label in (("central", "central"), ("total", "derivative")):
                name = f"{key}:{part}"
                projections = n["projections"].copy()
                row = projections[name]
                projections[name] = {**row, "2<B|.>_hv": [[-r, -i] for r, i in row["2<B|.>_hv"]]}
                try:
                    compare_event(event, {**n, "projections": projections}, packet, ml[short], result)
                except ValueError as exc:
                    check(str(exc).startswith(f"{event} {key}: signed {label}"), str(exc))
                else:
                    raise ValueError(f"undetected sign inversion in {event} {name}")
                tested += 1
        events[event]["rejected_separate_class_sign_inversions"] = tested
    return events


if __name__ == "__main__":
    print(json.dumps(verify(json.loads((HERE / "inputs.json").read_bytes())), indent=2, sort_keys=True))
