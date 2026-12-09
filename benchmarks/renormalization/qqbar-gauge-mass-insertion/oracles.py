"""Independent four-dimensional Dirac traces, soft poles and UV counterterm convolutions.

The trace and counterterm formulas operate directly on the physical event and
input projection registers. They use Python complex arithmetic and the standard
library, independently of the Rust graph, reduction and UV implementations.
"""
import math

CF = 4.0 / 3.0
CA = 3.0
TF = 0.5
PI = math.pi
ZETA = {
    2: PI * PI / 6.0,
    3: 1.202_056_903_159_594_2,
    4: PI**4 / 90.0,
    5: 1.036_927_755_143_369_9,
}
LOOP = 1.0 / (16.0 * PI * PI)

# 4x4 chiral-basis gamma matrices (mostly-minus metric).
I4 = [[1.0 if i == j else 0.0 for j in range(4)] for i in range(4)]
GAMMA = [
    [[0, 0, 1, 0], [0, 0, 0, 1], [1, 0, 0, 0], [0, 1, 0, 0]],
    [[0, 0, 0, 1], [0, 0, 1, 0], [0, -1, 0, 0], [-1, 0, 0, 0]],
    [[0, 0, 0, -1j], [0, 0, 1j, 0], [0, 1j, 0, 0], [-1j, 0, 0, 0]],
    [[0, 0, 1, 0], [0, 0, 0, -1], [-1, 0, 0, 0], [0, 1, 0, 0]],
]
METRIC = [1.0, -1.0, -1.0, -1.0]


def mm(A, B):
    return [[sum(A[i][r] * B[r][j] for r in range(4)) for j in range(4)] for i in range(4)]


def ma(A, B, c=1.0):
    return [[A[i][j] + c * B[i][j] for j in range(4)] for i in range(4)]


def ms(A, c):
    return [[A[i][j] * c for j in range(4)] for i in range(4)]


def tr4(A):
    return sum(A[i][i] for i in range(4))


def vdot(a, b):
    return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]


def sl(p):
    M = [[0j] * 4 for _ in range(4)]
    for mu, s in enumerate(METRIC):
        M = ma(M, GAMMA[mu], s * p[mu])
    return M


def bar(A):
    Ad = [[A[j][i].conjugate() for j in range(4)] for i in range(4)]
    return mm(GAMMA[0], mm(Ad, GAMMA[0]))


class Series:
    """Truncated Laurent series in epsilon with exact depth tracking."""

    def __init__(self, lowest, coeffs, last=None):
        self.lowest = lowest
        self.coeffs = [complex(c) for c in coeffs]
        self.last = (lowest + len(coeffs) - 1) if last is None else last

    @staticmethod
    def exact(lowest, coeffs):
        return Series(lowest, coeffs, last=10**6)

    @staticmethod
    def zero():
        return Series(0, [], last=10**6)

    def is_exact_zero(self):
        return self.last >= 5 * 10**5 and all(c == 0 for c in self.coeffs)

    def at(self, p):
        if p > self.last:
            return None
        idx = p - self.lowest
        if 0 <= idx < len(self.coeffs):
            return self.coeffs[idx]
        return 0j

    def scale(self, f):
        if f == 0:
            return Series.zero()
        return Series(self.lowest, [c * f for c in self.coeffs], self.last)

    def add(self, o):
        if self.is_exact_zero():
            return o
        if o.is_exact_zero():
            return self
        lo = min(self.lowest, o.lowest)
        la = min(self.last, o.last)
        hi = min(la, max(self.lowest + len(self.coeffs) - 1, o.lowest + len(o.coeffs) - 1))
        return Series(lo, [self.at(p) + o.at(p) for p in range(lo, hi + 1)], la)

    def mul(self, o):
        if self.is_exact_zero() or o.is_exact_zero():
            return Series.zero()
        lo = self.lowest + o.lowest
        la = min(self.last + o.lowest, o.last + self.lowest)
        hi = min(la, (self.lowest + len(self.coeffs) - 1) + (o.lowest + len(o.coeffs) - 1))
        out = []
        for p in range(lo, hi + 1):
            s = 0j
            for i, a in enumerate(self.coeffs):
                q = p - (self.lowest + i)
                j = q - o.lowest
                if 0 <= j < len(o.coeffs):
                    s += a * o.coeffs[j]
            out.append(s)
        return Series(lo, out, la)


def exp_series(x):
    n = len(x)
    out = [0j] * n
    out[0] = 1.0 + 0j
    for k in range(1, n):
        out[k] = sum(j * x[j] * out[k - j] for j in range(1, k + 1)) / k
    return out


def series_mul_list(a, b, n):
    out = [0j] * n
    for i in range(n):
        for j in range(n - i):
            out[i + j] += a[i] * b[j]
    return out


def analytic_P_light(s_hat, mu2):
    """Exact massless-quark 1-loop bubble factor P(s, mu^2) in a-units, eps^-2..eps^2."""
    n = 6
    log_g = [0j] * n
    for k in range(2, n):
        sign = 1.0 if k % 2 == 0 else -1.0
        log_g[k] = (sign + 2.0 - 2.0**k) * ZETA[k] / k
    gamma = exp_series(log_g)
    lc = complex(math.log(s_hat / mu2), -PI)
    power = [1.0 + 0j]
    for k in range(1, n):
        power.append(power[-1] * (-lc) / k)
    geom = [complex(2.0**k, 0.0) for k in range(n)]
    inv3 = [complex((2.0 / 3.0) ** k / 3.0, 0.0) for k in range(n)]
    b0_reg = series_mul_list(series_mul_list(gamma, power, n), geom, n)
    num = [-2.0 + 0j, 2.0 + 0j] + [0j] * (n - 2)
    p_reg = series_mul_list(series_mul_list(num, inv3, n), b0_reg, n)
    return [0j] + p_reg[:4]


def on_shell_A(mt, mu2):
    L = math.log(mu2) - 2.0 * math.log(mt)
    return [
        1.0,
        L,
        0.5 * L * L + PI * PI / 12.0,
        L**3 / 6.0 + L * PI * PI / 12.0 - ZETA[3] / 3.0,
    ]


def build_uv_constants(mt, mu2):
    A = on_shell_A(mt, mu2)
    L = math.log(mu2) - 2.0 * math.log(mt)
    mass_c = [sum([3.0, 4.0, 8.0, 16.0][j] * A[k - j] for j in range(k + 1)) for k in range(4)]
    delta1 = Series(-1, [-CF * x for x in mass_c])
    beta0_g = 11.0 * CA / 3.0
    beta0_l = -4.0 * TF / 3.0
    z0 = Series.exact(-1, [-beta0_g])
    zl = Series.exact(-1, [-beta0_l])
    zh = Series(-1, [4.0 / 3.0 * TF * x for x in A])
    zeta1 = Series(0, [4.0 / 3.0 * TF * x for x in A[1:]])

    p2 = PI * PI
    x = p2 * math.log(2.0)

    def pub(v):
        return Series(-2, v)

    zq_nh = pub([0.0, 0.25, 0.5 * L - 5.0 / 24.0])
    z_top_cf = pub([
        9.0 / 8.0,
        51.0 / 16.0 + 9.0 / 4.0 * L,
        433.0 / 32.0 + 51.0 / 8.0 * L + 9.0 / 4.0 * L * L - 49.0 * p2 / 16.0 + 4.0 * x - 6.0 * ZETA[3],
    ])
    z_top_ca = pub([
        11.0 / 8.0,
        -127.0 / 48.0,
        -1705.0 / 96.0 - 215.0 / 24.0 * L - 11.0 / 8.0 * L * L + 5.0 * p2 / 4.0 - 2.0 * x + 3.0 * ZETA[3],
    ])
    z_top_nh = pub([0.0, 0.25 + L, 947.0 / 72.0 + 11.0 / 6.0 * L + 1.5 * L * L - 5.0 * p2 / 4.0])
    z_top_nl = pub([-0.5, 11.0 / 12.0, 113.0 / 24.0 + 19.0 / 6.0 * L + 0.5 * L * L + p2 / 3.0])
    zm_cf = pub([
        9.0 / 8.0,
        45.0 / 16.0 + 9.0 / 4.0 * L,
        199.0 / 32.0 + 45.0 / 8.0 * L + 9.0 / 4.0 * L * L - 17.0 * p2 / 16.0 + 2.0 * x - 3.0 * ZETA[3],
    ])
    zm_ca = pub([
        11.0 / 8.0,
        -97.0 / 48.0,
        -1111.0 / 96.0 - 185.0 / 24.0 * L - 11.0 / 8.0 * L * L + p2 / 3.0 - x + 1.5 * ZETA[3],
    ])
    zm_nh = pub([-0.5, 5.0 / 12.0, 143.0 / 24.0 + 13.0 / 6.0 * L + 0.5 * L * L - 2.0 * p2 / 3.0])
    zm_nl = pub([-0.5, 5.0 / 12.0, 71.0 / 24.0 + 13.0 / 6.0 * L + 0.5 * L * L + p2 / 3.0])
    zeta_cf = Series(0, [15.0 / 4.0 + L])
    zeta_ca = Series(0, [-8.0 / 9.0 + 5.0 / 3.0 * L])

    beta1_g = 34.0 / 3.0 * CA * CA
    beta1_l = -TF * (20.0 * CA / 3.0 + 4.0 * CF)

    zQ_g = z_top_cf.scale(4 * CF * CF).add(z_top_ca.scale(4 * CF * CA))
    zQ_l = z_top_nl.scale(4 * CF * TF)
    zQ_h = z_top_nh.scale(4 * CF * TF).add(zeta1.mul(delta1))

    zm_g = zm_cf.scale(4 * CF * CF).add(zm_ca.scale(4 * CF * CA))
    zm_l = zm_nl.scale(4 * CF * TF)
    zm_h = zm_nh.scale(4 * CF * TF).add(zeta1.mul(delta1))

    za_g = z0.mul(z0).add(Series.exact(-1, [-beta1_g / 2.0]))
    za_l = z0.mul(zl).scale(2.0).add(Series.exact(-1, [-beta1_l / 2.0]))
    za_h = (
        z0.mul(zh)
        .scale(2.0)
        .add(Series.exact(-1, [-beta1_l / 2.0]))
        .add(zeta_cf.scale(4 * TF * CF))
        .add(zeta_ca.scale(4 * TF * CA))
    )
    zext_h = zq_nh.scale(4 * CF * TF)

    Z1_g = delta1.scale(2.0).add(z0)
    Z1_l = zl
    Z1_h = zh
    F1_g = Z1_g.add(z0)
    F1_l = Z1_l.add(zl)
    F1_h = Z1_h.add(zh)

    Z2_g = zQ_g.add(za_g).add(zm_g).add(delta1.mul(delta1)).add(delta1.mul(z0).scale(2.0))
    Z2_h = zext_h.add(zQ_h).add(za_h).add(zm_h).add(delta1.mul(zh).scale(2.0))
    Z2_l = zQ_l.add(za_l).add(zm_l).add(delta1.mul(zl).scale(2.0))

    return dict(
        delta1=delta1,
        Z1_g=Z1_g,
        Z1_l=Z1_l,
        Z1_h=Z1_h,
        F1_g=F1_g,
        F1_l=F1_l,
        F1_h=F1_h,
        Z2_g=Z2_g,
        Z2_l=Z2_l,
        Z2_h=Z2_h,
        zm_g=zm_g,
        zm_l=zm_l,
        zm_h=zm_h,
    )


def check_born_and_leading_poles(P, m, ev_res, p_proj):
    """Pure 4x4 Dirac trace computation of 2<B|B>, 2<B|DB>, 2<B|D2B>,
    2<B|DB_num>, 2<B|DB_den>, and exact first-principles eps^-2 poles of
    numerator, tree, dotted, and total D M1_gauge."""
    p1, p2, p3, p4, k = P
    s12 = 2.0 * vdot(p1, p2)
    p3k = [p3[i] + k[i] for i in range(4)]
    p4k = [p4[i] + k[i] for i in range(4)]
    d3 = vdot(p3k, p3k) - m * m
    d4 = vdot(p4k, p4k) - m * m
    num3 = ma(sl(p3k), I4, m)
    num4 = ma(ms(sl(p4k), -1.0), I4, m)

    H3 = [ms(mm(num3, GAMMA[mu]), 1.0 / d3) for mu in range(4)]
    H4 = [ms(mm(GAMMA[mu], num4), 1.0 / d4) for mu in range(4)]
    H0 = [ma(H3[mu], H4[mu]) for mu in range(4)]

    DH_num = [ma(ms(GAMMA[mu], m / d3), ms(GAMMA[mu], m / d4)) for mu in range(4)]
    DH_den = [
        ma(
            ms(mm(num3, GAMMA[mu]), 2.0 * m * m / (d3 * d3)),
            ms(mm(GAMMA[mu], num4), 2.0 * m * m / (d4 * d4)),
        )
        for mu in range(4)
    ]
    DH = [ma(DH_num[mu], DH_den[mu]) for mu in range(4)]

    # True second derivative m^2 d^2/dM^2 [ (p3/+k/+M)/(q3^2-M^2) ] at M=m:
    # d/dM [ N/D ] = N'/D + 2M N/D^2
    # d^2/dM^2 [ N/D ] = 4M N'/D^2 + 2 N/D^2 + 8M^2 N/D^3
    D2H = [
        ma(
            ma(
                ms(GAMMA[mu], 4.0 * m**3 / (d3 * d3)),
                ms(mm(num3, GAMMA[mu]), 2.0 * m * m / (d3 * d3) + 8.0 * m**4 / (d3**3)),
            ),
            ma(
                ms(GAMMA[mu], 4.0 * m**3 / (d4 * d4)),
                ms(mm(GAMMA[mu], num4), 2.0 * m * m / (d4 * d4) + 8.0 * m**4 / (d4**3)),
            ),
        )
        for mu in range(4)
    ]

    sp1, sp2 = sl(p1), sl(p2)
    sp3, sp4 = ma(sl(p3), I4, m), ma(sl(p4), I4, -m)

    def interf(HL, HR, L_ins=None, R_ins=None):
        tot = 0j
        for mu in range(4):
            for nu in range(4):
                L = tr4(mm(sp2, mm(GAMMA[mu], mm(sp1, GAMMA[nu])))) * METRIC[mu] * METRIC[nu]
                if abs(L) < 1e-30:
                    continue
                M = HR[nu]
                if L_ins is not None:
                    M = mm(L_ins, M)
                if R_ins is not None:
                    M = mm(M, R_ins)
                tot += L * tr4(mm(sp3, mm(M, mm(sp4, bar(HL[mu])))))
        return (4.0 * tot / (s12 * s12)).real

    BB = interf(H0, H0)
    BDB_num = interf(H0, DH_num)
    BDB_den = interf(H0, DH_den)
    BDB = BDB_num + BDB_den
    BD2B = interf(H0, D2H)

    # First-principles collinear-soft mass-shift anomaly for all 4 massless-massive pairs:
    pairs = [
        ("13", p1, p3, -7.0 / 6.0, 3),
        ("14", p1, p4, -1.0 / 3.0, 4),
        ("23", p2, p3, -1.0 / 3.0, 3),
        ("24", p2, p4, -7.0 / 6.0, 4),
    ]
    sum_slash = 0.0
    sum_pent_dx = 0.0
    for _, pi, pj, col, leg in pairs:
        pipj = vdot(pi, pj)
        if leg == 3:
            sum_slash += col * interf(H0, H0, L_ins=ms(sl(pi), m / (2.0 * pipj)))
            dH = [
                ma(
                    ms(mm(sl(pi), GAMMA[mu]), 1.0 / d3),
                    ms(mm(num3, GAMMA[mu]), -2.0 * vdot(pi, p3k) / (d3 * d3)),
                )
                for mu in range(4)
            ]
            sum_pent_dx += col * (m * m / pipj) * interf(H0, dH)
        else:
            sum_slash += col * interf(H0, H0, R_ins=ms(sl(pi), -m / (2.0 * pipj)))
            dH = [
                ma(
                    ms(mm(GAMMA[mu], sl(pi)), -1.0 / d4),
                    ms(mm(GAMMA[mu], num4), -2.0 * vdot(pi, p4k) / (d4 * d4)),
                )
                for mu in range(4)
            ]
            sum_pent_dx += col * (m * m / pipj) * interf(H0, dH)

    pred_M1g_m2 = -2.0 * CF * LOOP * BB
    pred_tree_m2 = -(7.0 / 6.0) * LOOP * BDB_den
    pred_num_m2 = -2.0 * CF * LOOP * BDB_num + LOOP * sum_slash
    pred_dot_m2 = -1.5 * LOOP * BDB_den + LOOP * sum_pent_dx
    pred_tot_m2 = pred_tree_m2 + pred_num_m2 + pred_dot_m2
    naive_catani_D = -2.0 * CF * LOOP * BDB

    actual_M1g_m2 = ev_res["M1_gauge_hv"]["2<B|.>_hv"][0][0]
    actual_tree_m2 = ev_res["D_M1_gauge_parts_hv"]["tree"]["2<B|.>_hv"][0][0]
    actual_num_m2 = ev_res["D_M1_gauge_parts_hv"]["numerator"]["2<B|.>_hv"][0][0]
    actual_dot_m2 = ev_res["D_M1_gauge_parts_hv"]["dotted"]["2<B|.>_hv"][0][0]
    actual_tot_m2 = ev_res["D_M1_gauge_hv"]["2<B|.>_hv"][0][0]

    # Heavy eps^-1 exact open-line split:
    pred_heavy_tree_m1 = -(2.0 / 3.0) * LOOP * BDB_den
    pred_heavy_num_plus_dot_m1 = -(2.0 / 3.0) * LOOP * BDB_num
    actual_heavy_tree_m1 = ev_res["D_M1_heavy_parts_hv"]["tree"]["2<B|.>_hv"][1][0]
    actual_heavy_nd_m1 = (
        ev_res["D_M1_heavy_parts_hv"]["numerator"]["2<B|.>_hv"][1][0]
        + ev_res["D_M1_heavy_parts_hv"]["dotted"]["2<B|.>_hv"][1][0]
    )

    return {
        "born_traces": {
            "2<B|B>": BB,
            "rel_vs_prior_B": (BB - p_proj["B"]["hv"][0]) / BB,
            "2<B|DB>": BDB,
            "2<B|DB_num>": BDB_num,
            "2<B|DB_den>": BDB_den,
            "rel_vs_prior_DB": (BDB - p_proj["DB"]["hv"][0]) / BDB,
            "2<B|D2B>": BD2B,
            "rel_vs_prior_D2B": (BD2B - p_proj["D2B"]["hv"][0]) / BD2B,
        },
        "gauge_eps_m2_analytic": {
            "M1_gauge_pred": pred_M1g_m2,
            "M1_gauge_rel_err": abs(actual_M1g_m2 - pred_M1g_m2) / abs(actual_M1g_m2),
            "tree_pred": pred_tree_m2,
            "tree_rel_err": abs(actual_tree_m2 - pred_tree_m2) / abs(actual_tree_m2),
            "numerator_pred": pred_num_m2,
            "numerator_rel_err": abs(actual_num_m2 - pred_num_m2) / abs(actual_num_m2),
            "dotted_pred": pred_dot_m2,
            "dotted_rel_err": abs(actual_dot_m2 - pred_dot_m2) / abs(actual_dot_m2),
            "total_pred": pred_tot_m2,
            "total_rel_err": abs(actual_tot_m2 - pred_tot_m2) / abs(actual_tot_m2),
            "naive_catani_D_rel_discrepancy": abs(actual_tot_m2 - naive_catani_D) / abs(actual_tot_m2),
        },
        "heavy_eps_m1_analytic": {
            "tree_pred": pred_heavy_tree_m1,
            "tree_rel_err": abs(actual_heavy_tree_m1 - pred_heavy_tree_m1) / abs(actual_heavy_tree_m1),
            "num_plus_dot_pred": pred_heavy_num_plus_dot_m1,
            "num_plus_dot_rel_err": abs(actual_heavy_nd_m1 - pred_heavy_num_plus_dot_m1) / abs(actual_heavy_nd_m1),
        },
    }


def check_one_loop_ir_poles_and_scale(P, mt, mu2, ev_res, BB, BDB):
    """Independent Becher-Neubert one-loop IR pole check for renormalized M1_gauge
    and M1_total (n_l=5) at eps^-2 and eps^-1, plus 500 GeV scale shift to mu=mt."""
    p1, p2, p3, p4, _ = P
    L_mu = math.log(mu2) - 2.0 * math.log(mt)
    gram = [[vdot(P[i], P[j]) / (mt * mt) for j in range(4)] for i in range(4)]

    # Massive cusp beta34: p3.p4 / m^2 = cosh(eta)
    w = gram[2][3]
    sinh_eta = math.sqrt((w - 1.0) * (w + 1.0))
    eta = math.log(w + sinh_eta)
    cusp = complex(-eta * w / sinh_eta, PI * w / sinh_eta)

    kin = [
        complex(L_mu - math.log(2.0 * gram[0][1]), PI),  # (1,2)
        complex(0.5 * L_mu - math.log(2.0 * gram[0][2]), 0.0),  # (1,3)
        complex(0.5 * L_mu - math.log(2.0 * gram[0][3]), 0.0),  # (1,4)
        complex(0.5 * L_mu - math.log(2.0 * gram[1][2]), 0.0),  # (2,3)
        complex(0.5 * L_mu - math.log(2.0 * gram[1][3]), 0.0),  # (2,4)
        cusp,  # (3,4)
    ]
    # <B|T_i.T_j|B> / <B|B> for octet qqbar:
    col_corr = [1.0 / 6.0, -7.0 / 6.0, -1.0 / 3.0, -1.0 / 3.0, -7.0 / 6.0, 1.0 / 6.0]
    # Single IR pole of renormalized qqbar (independent of n_l!):
    # (-3 CF - 2 CF + 2 * sum kin * col_corr) * LOOP * (2<B|B>)
    ir_m2 = -2.0 * CF * LOOP * BB
    ir_m1 = (-5.0 * CF + 2.0 * sum(k * c for k, c in zip(kin, col_corr))) * LOOP * BB

    # Add 1-loop UV counterterm for gauge (n_l=0, n_h=0):
    # Z1_gauge[-1] = -beta0_pure - 6 CF = -11 - 8 = -19; delta1[-1] = -3 CF = -4.
    uv_g_m1 = LOOP * ((-11.0 * CA / 3.0 - 6.0 * CF) * BB + (-3.0 * CF) * BDB)
    M1g = [complex(*z) for z in ev_res["M1_gauge_hv"]["2<B|.>_hv"]]
    ren_g_m2 = M1g[0]
    ren_g_m1 = M1g[1] + uv_g_m1

    return {
        "ir_pred_m2": [ir_m2, 0.0],
        "ren_gauge_m2_rel_err": abs(ren_g_m2 - ir_m2) / abs(ir_m2),
        "ir_pred_m1": [ir_m1.real, ir_m1.imag],
        "ren_gauge_m1": [ren_g_m1.real, ren_g_m1.imag],
        "ren_gauge_m1_rel_err": abs(ren_g_m1 - ir_m1) / abs(ir_m1),
    }




def projection(item):
    return Series(-2, [complex(*z) for z in item["2<B|.>_hv"]])


def born_series(prior, cdr=False):
    def one(item):
        values = [z[0] for z in item["cdr_eps0_to_top"]] if cdr else [item["hv"][0]]
        return Series.exact(0, values)
    return tuple(one(prior[k]) for k in ("B", "DB", "D2B"))


def uv_terms(constants, flavour, born, gauge, central, derivative):
    """The six counterterms in native loop units for gauge, unit n_h or unit n_l."""
    b, db, d2b = born
    c = constants
    f = c["F1_g"].mul(central)
    if flavour != "g":
        f = f.add(c["F1_" + flavour].mul(gauge))
    return {
        "one_loop_coupling_and_field": f.scale(LOOP),
        "one_loop_mass_insertion": c["delta1"].mul(derivative).scale(LOOP),
        "born_mass_times_one_loop_factor": c["Z1_" + flavour].mul(c["delta1"]).mul(db).scale(LOOP**2),
        "born_mass_two_loop": c["zm_" + flavour].mul(db).scale(LOOP**2),
        "born_second_mass_derivative": c["delta1"].mul(c["delta1"]).mul(d2b).scale(0.5*LOOP**2)
        if flavour == "g" else Series.zero(),
        "born_two_loop_constant": c["Z2_" + flavour].mul(b).scale(LOOP**2),
    }


def sum_terms(terms):
    total = Series.zero()
    for value in terms.values():
        total = total.add(value)
    return total


def uv_response(factor, errors):
    result = []
    for power in range(-4, 1):
        response = 0.
        for order, error in enumerate(errors, -2):
            coefficient = factor.at(power-order)
            if coefficient is None:
                raise ValueError(f"UV factor requires epsilon^{power-order} for the uncertainty response")
            response += abs(coefficient)*error
        result.append(LOOP*response)
    return result


def convention_controls(e, constants, poles):
    """Mutate the physical registers, reconstruct the UV total and test the analytic leading pole."""
    born = e["uv"]["born_projections_from_prior"]
    bv = born_series(born)
    gauge, derivative, heavy, dheavy = (projection(e[k + "_hv"]) for k in
        ("M1_gauge", "D_M1_gauge", "M1_heavy", "D_M1_heavy"))
    num, tree, dot = (projection(e["D_M1_gauge_parts_hv"][k]) for k in ("numerator", "tree", "dotted"))
    epsilon = Series.exact(1, [1.])

    def total(b, m, dm):
        return sum_terms(uv_terms(constants, "g", b, m, m, dm))

    baseline = total(bv, gauge, derivative).at(0)
    def change(b, m, dm):
        trial = total(b, m, dm).at(0)
        return {"finite_uv_relative_shift": abs(trial-baseline) / abs(baseline),
                "leading_pole_relative_shift": abs(dm.at(-2)-poles["total_pred"])/abs(poles["total_pred"])}

    # Differentiating the fixed reference normalization (mu^2/m^2)^epsilon
    # spuriously contributes -2 epsilon M1. Moving mu along mu/M=constant
    # instead changes the fixed-mu derivative by +2 epsilon M1.
    scale_change = epsilon.mul(gauge).scale(-2.)
    results = {
        "derivative_sign": change(bv, gauge, derivative.scale(-1)),
        "yukawa_varied": change(bv, gauge, derivative.add(gauge)),
        "dotted_sign": change(bv, gauge, num.add(tree).add(dot.scale(-1))),
        "tree_sign": change(bv, gauge, num.add(tree.scale(-1)).add(dot)),
        "missing_factor_two": change(bv, gauge, num.add(tree.add(dot).scale(0.5))),
        "wrong_scale_register": change(bv, gauge, derivative.add(scale_change)),
        "wrong_flavour_split": change(bv, gauge.add(heavy), derivative),
        "cdr_born_with_hv_loop": change(born_series(born, cdr=True), gauge, derivative),
    }
    results["wrong_scale_register"]["moving_mu_over_M_finite_relative_shift"] = change(
        bv, gauge, derivative.add(scale_change.scale(-1.)))["finite_uv_relative_shift"]
    results["wrong_scale_register"]["closed_top_finite_relative_shift"] = abs(
        epsilon.mul(heavy).scale(-2).at(0)/dheavy.at(0))
    truncations = [total(bv, Series(-2, gauge.coeffs[:3]), derivative),
                   total(bv, gauge, Series(-2, derivative.coeffs[:3]))]
    return results, [s.last for s in truncations]
