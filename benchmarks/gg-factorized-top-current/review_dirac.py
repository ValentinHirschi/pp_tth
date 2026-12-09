"""Independent Dirac-representation external states, colour algebra and light and self-energy form factors."""
import itertools
import math

import mpmath as mp
import numpy as np

METRIC = np.diag([1.0, -1.0, -1.0, -1.0])
I2 = np.eye(2, dtype=complex)
Z2 = np.zeros((2, 2), dtype=complex)
S1 = np.array([[0, 1], [1, 0]], dtype=complex)
S2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
S3 = np.array([[1, 0], [0, -1]], dtype=complex)


def _blk(a, b, c, d):
    return np.block([[a, b], [c, d]])


GAM_D = np.array([
    _blk(I2, Z2, Z2, -I2),
    _blk(Z2, S1, -S1, Z2),
    _blk(Z2, S2, -S2, Z2),
    _blk(Z2, S3, -S3, Z2),
], dtype=complex)
I4 = np.eye(4, dtype=complex)


def mdot(a, b):
    return a[0]*b[0] - a[1]*b[1] - a[2]*b[2] - a[3]*b[3]


def slash(p):
    return GAM_D[0]*p[0] - GAM_D[1]*p[1] - GAM_D[2]*p[2] - GAM_D[3]*p[3]


def chi_hel(p, h):
    px, py, pz = float(p[1]), float(p[2]), float(p[3])
    pm = math.sqrt(px*px + py*py + pz*pz)
    th = math.acos(max(-1.0, min(1.0, pz / pm)))
    ph = math.atan2(py, px) if (px != 0.0 or py != 0.0) else 0.0
    if h > 0:
        return np.array([math.cos(th/2), np.exp(1j*ph)*math.sin(th/2)], dtype=complex)
    return np.array([-np.exp(-1j*ph)*math.sin(th/2), math.cos(th/2)], dtype=complex)


def u_dirac(p, m, h):
    pm = math.sqrt(p[1]**2 + p[2]**2 + p[3]**2)
    E = float(p[0])
    c = chi_hel(p, h)
    a = math.sqrt(E + m)
    b = h * pm / a if a > 0 else 0.0
    return np.concatenate([a * c, b * c])


def v_dirac(p, m, h):
    pm = math.sqrt(p[1]**2 + p[2]**2 + p[3]**2)
    E = float(p[0])
    c = chi_hel(p, -h)
    b = math.sqrt(E + m)
    a = -h * pm / b if b > 0 else 0.0
    return np.concatenate([a * c, b * c])


def dbar(psi):
    return np.conj(psi) @ GAM_D[0]


def eps_trans(p, h):
    px, py, pz = float(p[1]), float(p[2]), float(p[3])
    pm = math.sqrt(px*px + py*py + pz*pz)
    th = math.acos(max(-1.0, min(1.0, pz / pm)))
    ph = math.atan2(py, px) if (px != 0.0 or py != 0.0) else 0.0
    e1 = np.array([0.0, math.cos(th)*math.cos(ph), math.cos(th)*math.sin(ph), -math.sin(th)], dtype=complex)
    e2 = np.array([0.0, -math.sin(ph), math.cos(ph), 0.0], dtype=complex)
    return (-h * e1 - 1j * e2) / math.sqrt(2.0)


def build_su3():
    lam = np.zeros((8, 3, 3), dtype=complex)
    lam[0, 0, 1] = lam[0, 1, 0] = 1
    lam[1, 0, 1], lam[1, 1, 0] = -1j, 1j
    lam[2, 0, 0], lam[2, 1, 1] = 1, -1
    lam[3, 0, 2] = lam[3, 2, 0] = 1
    lam[4, 0, 2], lam[4, 2, 0] = -1j, 1j
    lam[5, 1, 2] = lam[5, 2, 1] = 1
    lam[6, 1, 2], lam[6, 2, 1] = -1j, 1j
    lam[7, 0, 0] = lam[7, 1, 1] = 1 / math.sqrt(3)
    lam[7, 2, 2] = -2 / math.sqrt(3)
    T = lam / 2.0
    fabc = np.real(-2j * (np.einsum("aij,bjk,cki->abc", T, T, T) - np.einsum("bij,ajk,cki->abc", T, T, T)))
    return T, fabc

T_SU3, F_SU3 = build_su3()
COL_AB = np.einsum("aik,bkj->abij", T_SU3, T_SU3)
COL_BA = np.einsum("bik,akj->abij", T_SU3, T_SU3)
COL_F = np.einsum("abc,cij->abij", F_SU3, T_SU3)
D_SU3 = 2*np.real(np.einsum("aij,bjk,cki->abc",T_SU3,T_SU3,T_SU3) +
                  np.einsum("bij,ajk,cki->abc",T_SU3,T_SU3,T_SU3))
COL_D = np.einsum("abc,cij->abij",D_SU3,T_SU3)


def top_prop(p, m):
    return 1j * (slash(p) + m * I4) / (mdot(p, p) - m * m)


def J0_tree(p3, p4, p5, mt, h3, h4):
    ub = dbar(u_dirac(p3, mt, h3))
    v = v_dirac(p4, mt, h4)
    S1 = top_prop(p3 + p5, mt)
    S2 = top_prop(-p4 - p5, mt)
    out = np.zeros(4, dtype=complex)
    for mu in range(4):
        M = (-1j * I4) @ S1 @ (1j * GAM_D[mu]) + (1j * GAM_D[mu]) @ S2 @ (-1j * I4)
        out[mu] = ub @ M @ v
    return out


def born_qq_scalar(k1, k2, p3, p4, p5, mt, h1, h2, h3, h4):
    u1 = u_dirac(k1, 0.0, h1)
    v2b = dbar(v_dirac(k2, 0.0, h2))
    Q = np.array([v2b @ (1j * GAM_D[mu]) @ u1 for mu in range(4)], dtype=complex)
    J0 = J0_tree(p3, p4, p5, mt, h3, h4)
    q = k1 + k2
    s = mdot(q, q)
    diag = mdot(Q, J0) * (-1j / s)
    return -1j * diag, Q


def born_gg_colour(p1, p2, p3, p4, p5, mt, h1, h2, h3, h4):
    e1, e2 = eps_trans(p1, h1), eps_trans(p2, h2)
    ub = dbar(u_dirac(p3, mt, h3))
    v = v_dirac(p4, mt, h4)
    q = p1 + p2
    s = mdot(q, q)

    u_ggg = mdot(e1, e2)*(p1 - p2) + e2*mdot(p2 + q, e1) + e1*mdot(-q - p1, e2)
    J0 = J0_tree(p3, p4, p5, mt, h3, h4)
    B = COL_F * (-1j * mdot(u_ggg, J0) * (-1j / s))

    vmap = {
        "g1": (1j * slash(e1), -p1),
        "g2": (1j * slash(e2), -p2),
        "H": (-1j * I4, p5),
    }
    import itertools
    for perm in itertools.permutations(["g1", "g2", "H"]):
        mat = ub.copy()
        mom = p3.copy()
        for idx, tok in enumerate(perm):
            V, dp = vmap[tok]
            mat = mat @ V
            mom = mom + dp
            if idx < 2:
                mat = mat @ top_prop(mom, mt)
        diag = mat @ v
        col = COL_AB if perm.index("g1") < perm.index("g2") else COL_BA
        B = B + col * (-1j * diag)
    return B


def laurent_from_fn(fn, orders=(-2, -1, 0, 1), rho=mp.mpf("0.2"), M=64):
    vals = [fn(rho * mp.expj(2 * mp.pi * k / M)) for k in range(M)]
    return {n: complex(sum(v * mp.expj(-2 * mp.pi * k * n / M) for k, v in enumerate(vals)) / M / rho**n) for n in orders}


def ser_mul(a, b, orders=(-2, -1, 0, 1)):
    out = {}
    for k in orders:
        out[k] = sum(a[i] * b[k - i] for i in a if (k - i) in b)
    return out


def analytic_light_factors(s, mu2):
    """Evaluate the analytic bubble P and the three-vertex form factor W on the timelike Feynman boundary."""
    mp.mp.dps = 50
    sm, mu2m = mp.mpf(s), mp.mpf(mu2)
    K = mp.mpf("0.5") / (16 * mp.pi**2)
    def B(e):
        return mp.gamma(e) * mp.gamma(1 - e)**2 / mp.gamma(2 - 2*e) * mp.power(mu2m / sm, e) * mp.expj(mp.pi * e)
    P = laurent_from_fn(lambda e: K * B(e) * (-2 * (2 - 2*e) / (3 - 2*e)), orders=(-2, -1, 0, 1, 2))
    W = laurent_from_fn(lambda e: K * B(e) * (2 * (-2*e) / ((3 - 2*e) * (2 - 2*e))), orders=(-2, -1, 0, 1, 2))
    return P, W


def analytic_top_se_insertion(p, mt, mu2):
    """Bare massive self-energy with its SU(3) colour factor. Integrate the deformed one-dimensional Feynman parameter at 50 digits."""

    mp.mp.dps = 50
    p2 = mp.mpf(float(mdot(p, p)))
    m2 = mp.mpf(mt)**2
    mu2m = mp.mpf(mu2)
    CF = mp.mpf(4) / 3

    def I_b(e, b):
        def f(t):
            y = t + 1j * mp.mpf("0.3") * t * (1 - t)
            dy = 1 + 1j * mp.mpf("0.3") * (1 - 2*t)
            return mp.power(1 - y, -e) * (y**b) * mp.power(m2 - y * p2, -e) * dy
        return mp.quad(f, [0, mp.mpf("0.5"), 1])

    def c_p(e):
        D = 4 - 2*e
        return CF * (1j / (16 * mp.pi**2)) * (-1) * mp.power(mu2m, e) * mp.gamma(e) * (2 - D) * I_b(e, 1)

    def c_m(e):
        D = 4 - 2*e
        return CF * (1j / (16 * mp.pi**2)) * (-1) * mp.power(mu2m, e) * mp.gamma(e) * D * mp.mpf(mt) * I_b(e, 0)

    cp_ser = laurent_from_fn(c_p, orders=(-1, 0, 1, 2))
    cm_ser = laurent_from_fn(c_m, orders=(-1, 0, 1, 2))
    psl = slash(p)
    return {k: cp_ser[k] * psl + cm_ser[k] * I4 for k in (-1, 0, 1, 2)}


def analytic_D0439_D0447(p1, p2, p3, p4, p5, mt, mu2):
    """Compute the complex Born interference for the analytic shared pair directly from Dirac matrices and the massive self-energy."""

    q = p1 + p2
    s = float(mdot(q, q))
    P_ser, _ = analytic_light_factors(s, mu2)
    X_hg = analytic_top_se_insertion(p3 + p5, mt, mu2)
    X_gh = analytic_top_se_insertion(-p4 - p5, mt, mu2)
    S_hg = top_prop(p3 + p5, mt)
    S_gh = top_prop(-p4 - p5, mt)

    tot = {k: 0j for k in (-2, -1, 0, 1)}
    for h1 in (-1, 1):
        for h2 in (-1, 1):
            e1, e2 = eps_trans(p1, h1), eps_trans(p2, h2)
            u_ggg = mdot(e1, e2)*(p1 - p2) + e2*mdot(p2 + q, e1) + e1*mdot(-q - p1, e2)
            for h3 in (-1, 1):
                for h4 in (-1, 1):
                    ub = dbar(u_dirac(p3, mt, h3))
                    v = v_dirac(p4, mt, h4)
                    B = born_gg_colour(p1, p2, p3, p4, p5, mt, h1, h2, h3, h4)
                    c_fac = complex(np.sum(np.conj(B) * COL_F))

                    J_se_dot_u = {}
                    u_sl = slash(u_ggg)
                    for k in (-1, 0, 1, 2):
                        M_mat = (-1j * I4) @ S_hg @ X_hg[k] @ S_hg @ (1j * u_sl) + (1j * u_sl) @ S_gh @ X_gh[k] @ S_gh @ (-1j * I4)
                        J_se_dot_u[k] = complex(ub @ M_mat @ v)
                    prod = ser_mul(P_ser, J_se_dot_u, orders=(-2, -1, 0, 1))
                    for k in (-2, -1, 0, 1):
                        tot[k] += c_fac * (-1j) * (-1j / s) * prod[k]
    return tot

CF, CA = 4.0/3.0, 3.0


def eval_4d_string(tokens):
    M = I4.copy()
    for tok in tokens:
        if tok[0] == "P":
            M = M @ (slash(tok[1]) + tok[2] * I4)
        elif tok[0] == "V":
            M = M @ slash(tok[1])
        else:
            raise ValueError(tok)
    return M


def add_dpoly(a, b, scale=1.0):
    out = dict(a)
    for p, m in b.items():
        out[p] = out[p] + scale * m if p in out else scale * m
    return out


def shift_dpoly(a, dp=1):
    return {p + dp: m for p, m in a.items()}


def contract_D_string(tokens, active_lab=None):
    """Contract the Dirac string in D dimensions with four-dimensional external states."""

    pos = None
    if active_lab is not None:
        for i, tok in enumerate(tokens):
            if tok[0] == "G" and tok[1] == active_lab:
                pos = i
                lab = active_lab
                break
    if pos is None:
        for i, tok in enumerate(tokens):
            if tok[0] == "G":
                pos = i
                lab = tok[1]
                break
    if pos is None:
        return {0: eval_4d_string(tokens)}

    pos2 = None
    for j in range(pos + 1, len(tokens)):
        if tokens[j][0] == "G" and tokens[j][1] == lab:
            pos2 = j
            break
    assert pos2 is not None, f"Unpaired label {lab}"

    if pos2 == pos + 1:
        rest = contract_D_string(tokens[:pos] + tokens[pos2 + 1:])
        return shift_dpoly(rest, 1)

    nxt = tokens[pos + 1]
    if nxt[0] == "V":
        t1 = contract_D_string(tokens[:pos] + [nxt, ("G", lab)] + tokens[pos + 2:], active_lab=lab)
        t2_toks = list(tokens[:pos] + tokens[pos + 2:])
        p2_new = pos2 - 2
        assert t2_toks[p2_new] == ("G", lab)
        t2_toks[p2_new] = ("V", nxt[1])
        t2 = contract_D_string(t2_toks)
        return add_dpoly(add_dpoly({}, t1, -1.0), t2, 2.0)
    elif nxt[0] == "P":
        vec, m = nxt[1], nxt[2]
        t_m = contract_D_string(tokens[:pos] + [("G", lab)] + tokens[pos + 2:], active_lab=lab) if m != 0 else {}
        t1 = contract_D_string(tokens[:pos] + [("V", vec), ("G", lab)] + tokens[pos + 2:], active_lab=lab)
        t2_toks = list(tokens[:pos] + tokens[pos + 2:])
        p2_new = pos2 - 2
        t2_toks[p2_new] = ("V", vec)
        t2 = contract_D_string(t2_toks)
        res = add_dpoly(add_dpoly({}, t1, -1.0), t2, 2.0)
        if m != 0:
            res = add_dpoly(res, t_m, m)
        return res
    elif nxt[0] == "G":
        lab_b = nxt[1]
        t1 = contract_D_string(tokens[:pos] + [nxt, ("G", lab)] + tokens[pos + 2:], active_lab=lab)
        t2_toks = list(tokens[:pos] + tokens[pos + 2:])
        p2_new = pos2 - 2
        t2_toks[p2_new] = ("G", lab_b)
        t2 = contract_D_string(t2_toks)
        return add_dpoly(add_dpoly({}, t1, -1.0), t2, 2.0)
    raise ValueError(nxt)
