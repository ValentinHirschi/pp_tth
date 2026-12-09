"""Independent epsilon^-1..epsilon^1 evaluation of the two Abelian soft boxes of the qq -> ttH
s-channel top current, projected on the colour/spin-summed Born:

    D125  ta~G~H~atb  : ubar3 g_rho S(p3+l) g^mu S(l-p4-pH) [H] S(l-p4) g^rho v4 / l^2
    D126  ta~H~G~atb  : ubar3 g_rho S(p3+l) [H] S(l+p3+pH) g^mu S(l-p4) g^rho v4 / l^2

Written from first principles for this check; imports nothing from the campaign, the native
solver, COLLIER wrappers or earlier reviews.  Method (no epsilon circle, no momentum-space
quadrature, no tensor reduction library):

  * exact D-dimensional Clifford algebra for the loop-index contractions via the rank identity
    gamma_rho G^(k) gamma^rho = (-1)^k (D-2k) G^(k) on the 16-element 4-dim basis; external
    s-channel index and spinors 4-dimensional (helicity-summed Dirac traces);
  * Feynman parametrisation, analytic loop-momentum integration in D dims, exact epsilon
    expansion of Gamma functions and Delta^{-n-eps};
  * the soft singularity is removed at integrand level by subtracting
    Gamma(l=0)/(c d0 d1 d3) (c = d2(l=0)), whose triangle is done analytically in t and on a
    deformed 1-D contour in u to 30 digits (mpmath);
  * the finite remainder is a 3-D Feynman-parameter integral on two soft-corner sectors with a
    causal complex contour deformation (Im Delta <= 0 checked at every node), Gauss-Legendre
    with polynomial endpoint smoothing.

Normalisation: per-word observable = sum_{hel,col} B^* M1 (undoubled), colour factor
kappa = C_F - C_A/2 included, couplings 1, raw measure (mu^2)^eps d^Dl/(i pi^{D/2}) / (16 pi^2), GeV^-2.

  python -B soft_box_eps1.py EVENT.json MU2 N LAMBDA SHEET OUT.json
"""
import itertools, json, math, sys, time
import numpy as np
import sympy as sp
import mpmath as mp

GE = 0.57721566490153286060651209
TF, CF, CA = 0.5, 4.0 / 3.0, 3.0
KAPPA = CF - CA / 2.0
METRIC = np.array([1.0, -1.0, -1.0, -1.0])

# ---------------------------------------------------------------- Dirac algebra (Dirac rep.)
I2, Z2 = np.eye(2), np.zeros((2, 2))
SIG = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], complex)]
G = [np.block([[I2, Z2], [Z2, -I2]]).astype(complex)] + [np.block([[Z2, s], [-s, Z2]]) for s in SIG]
ID4 = np.eye(4, dtype=complex)


def sl(p):
    return sum(METRIC[m] * p[m] * G[m] for m in range(4))


def mdot(a, b):
    return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]


BASIS = {}
for k in range(5):
    BASIS[k] = []
    for A in itertools.combinations(range(4), k):
        B = ID4.copy()
        for a in A:
            B = B @ G[a]
        BASIS[k].append((B, np.linalg.inv(B)))


def rank_parts(W):
    return [sum(np.trace(Bi @ W) / 4.0 * B for B, Bi in BASIS[k]) for k in range(5)]


def contract(Wp):
    """gamma_rho W(D) gamma^rho in D dims.  Wp = list of matrices, coefficient of D^j."""
    out = [np.zeros((4, 4), complex) for _ in range(len(Wp) + 1)]
    for j, W in enumerate(Wp):
        for k, P in enumerate(rank_parts(W)):
            out[j + 1] += (-1) ** k * P
            out[j] += (-1) ** k * (-2 * k) * P
    return out


def pmul(Ap, Bp):
    out = [np.zeros((4, 4), complex) for _ in range(len(Ap) + len(Bp) - 1)]
    for i, A in enumerate(Ap):
        for j, B in enumerate(Bp):
            out[i + j] += A @ B
    return out


def explicit_clifford(D):
    """Explicit D-dim (D=4,6,8) gamma matrices containing the 4-dim ones as G[m] (x) 1."""
    g5 = 1j * G[0] @ G[1] @ G[2] @ G[3]
    if D == 4:
        return G, 1
    n = (D - 4) // 2
    paulis = [np.eye(2, dtype=complex)] + SIG
    dim2 = 2 ** n
    # extra gammas: g5 (x) (i * Euclidean Clifford of dimension D-4 in 2^n)
    eu = []
    if n == 1:
        eu = [SIG[0], SIG[1]]
    elif n == 2:
        eu = [np.kron(SIG[0], ID2) for ID2 in [np.eye(2)]] + [np.kron(SIG[1], np.eye(2))] + \
             [np.kron(SIG[2], SIG[0]), np.kron(SIG[2], SIG[1])]
    big = [np.kron(g, np.eye(dim2)) for g in G] + [np.kron(g5, 1j * e) for e in eu]
    return big, dim2


# ---------------------------------------------------------------- kinematics & Born
def load_event(path):
    ev = json.load(open(path))
    p = [np.array(v, float) for v in ev["momenta_GeV"]]
    return ev, p, float(ev["mt_GeV"]), float(ev["mh_GeV"])


def born_projectors(p, m):
    p1, p2, p3, p4, pH = p
    s = mdot(p1 + p2, p1 + p2)
    S = lambda k: (sl(k) + m * ID4) / (mdot(k, k) - m * m)
    GB = [G[mu] @ S(-p4 - pH) + S(p3 + pH) @ G[mu] for mu in range(4)]
    GBbar = [G[0] @ M.conj().T @ G[0] for M in GB]
    L = np.array([[np.trace(G[a] @ sl(p1) @ G[b] @ sl(p2)) for b in range(4)] for a in range(4)])
    proj = []
    for mu in range(4):
        P = np.zeros((4, 4), complex)
        for nu in range(4):
            P += METRIC[mu] * METRIC[nu] * L[mu, nu] * (sl(p4) - m * ID4) @ GBbar[nu] @ (sl(p3) + m * ID4)
        proj.append(P)
    born = 2.0 / s ** 2 * sum(np.trace(GB[mu] @ proj[mu]) for mu in range(4))
    return proj, born.real, abs(born.imag), s, L


# ---------------------------------------------------------------- numerator polynomials
def numerator_tables(p, m, order, proj, s4dim_index=True):
    """Return Born-projected coefficient tables.
    lo[mono]  : coefficient (list over D powers) of R^mono in Gamma(l -> -R)
    pairs[mono]: coefficient of R^mono in sum_pairs gamma_alpha..gamma^alpha structure (l^a l^b -> g^{ab})
    """
    p1, p2, p3, p4, pH = p
    a1 = sl(p3) + m * ID4
    if order == "GH":
        a2 = sl(-p4 - pH) + m * ID4
        X, Y = "mu", None
    else:
        a2 = sl(p3 + pH) + m * ID4
        X, Y = None, "mu"
    a3 = sl(-p4) + m * ID4
    A = [a1, a2, a3]
    Rg = [-METRIC[n] * G[n] for n in range(4)]  # coefficient of R^n in (a - Rslash)

    def ins(tag, mu):
        return G[mu] if tag == "mu" else ID4

    def proj_scalar(Wp, mu):
        return np.array([np.trace(W @ proj[mu]) for W in Wp])

    lo, pairs = {}, {}

    def add(tab, key, val):
        if key in tab:
            n = max(len(tab[key]), len(val))
            a = np.zeros(n, complex); a[:len(tab[key])] += tab[key]; a[:len(val)] += val
            tab[key] = a
        else:
            tab[key] = np.array(val, complex)

    choices = [[((), A[i])] + [((n,), Rg[n]) for n in range(4)] for i in range(3)]
    for mu in range(4):
        Xm, Ym = ins(X, mu), ins(Y, mu)
        for (k1, s1), (k2, s2), (k3, s3) in itertools.product(*choices):
            W = s1 @ Xm @ s2 @ Ym @ s3
            add(lo, tuple(sorted(k1 + k2 + k3)), proj_scalar(contract([W]), mu))
        for (k, sk) in choices[0]:  # pairs (2,3) with slot 1 free
            inner = contract([Ym])
            W = pmul(pmul([sk @ Xm], [ID4]), inner)
            add(pairs, k, proj_scalar(contract(W), mu))
        for (k, sk) in choices[1]:  # pairs (1,3) with slot 2 free
            inner = contract([Xm @ sk @ Ym])
            add(pairs, k, proj_scalar(contract(inner), mu))
        for (k, sk) in choices[2]:  # pairs (1,2) with slot 3 free
            inner = contract([Xm])
            W = pmul(inner, [Ym @ sk])
            add(pairs, k, proj_scalar(contract(W), mu))
    return lo, pairs, A, (X, Y)


def check_d_algebra(p, m, order, rng):
    """Compare the rank-identity contraction with explicit D=4,6,8 Clifford matrices for a random
    complex R: full string gamma_rho (a1-R)X(a2-R)Y(a3-R) gamma^rho and one nested pair term."""
    p1, p2, p3, p4, pH = p
    R = rng.normal(size=4) + 1j * rng.normal(size=4)
    worst = 0.0
    for D in (4, 6, 8):
        big, dim2 = explicit_clifford(D)
        met = np.concatenate([METRIC, -np.ones(D - 4)])
        emb = lambda M: np.kron(M, np.eye(dim2))
        a1 = sl(p3) + m * ID4
        a2 = (sl(-p4 - pH) if order == "GH" else sl(p3 + pH)) + m * ID4
        a3 = sl(-p4) + m * ID4
        Rs = sl(R)
        b = [a1 - Rs, a2 - Rs, a3 - Rs]
        for mu in range(4):
            X = G[mu] if order == "GH" else ID4
            Y = ID4 if order == "GH" else G[mu]
            Wd = sum(met[r] * big[r] @ emb(b[0] @ X @ b[1] @ Y @ b[2]) @ big[r] for r in range(D))
            Wi = contract([b[0] @ X @ b[1] @ Y @ b[2]])
            Wi = sum(Wi[j] * D ** j for j in range(len(Wi)))
            worst = max(worst, np.abs(Wd - emb(Wi)).max() / np.abs(Wd).max())
            # nested pair (1,3): gamma_rho gamma_alpha X b2 Y gamma^alpha gamma^rho
            inner = sum(met[r] * big[r] @ emb(X @ b[1] @ Y) @ big[r] for r in range(D))
            Wd = sum(met[r] * big[r] @ inner @ big[r] for r in range(D))
            Wi = contract(contract([X @ b[1] @ Y]))
            Wi = sum(Wi[j] * D ** j for j in range(len(Wi)))
            worst = max(worst, np.abs(Wd - emb(Wi)).max() / np.abs(Wd).max())
    return worst


# ---------------------------------------------------------------- epsilon series helpers
def dpoly_series(cD, nord=3):
    """c(D) with D = 4 - 2 eps -> coefficients eps^0..eps^{nord-1}."""
    out = np.zeros(nord, complex)
    for j, c in enumerate(cD):
        # (4-2e)^j
        for k in range(min(j, nord - 1) + 1):
            out[k] += c * math.comb(j, k) * 4.0 ** (j - k) * (-2.0) ** k
    return out


def ser_mul(a, b, n):
    out = np.zeros(n, complex)
    for i in range(min(len(a), n)):
        for j in range(min(len(b), n - i)):
            out[i + j] += a[i] * b[j]
    return out


# ---------------------------------------------------------------- analytic soft triangle
def soft_triangle(p3, p4, m, sheet=+1, dps=30):
    """C0(eps) = int d^Dl/(i pi^{D/2}) 1/(l^2 ((l+p3)^2-m^2) ((l-p4)^2-m^2))
                = Gamma(1+eps)/(2 eps) * int_0^1 du (Q(u) - i0)^{-1-eps}.
    Returns J_k = int du Q^{-1} ln^k Q, k=0..3 on a deformed contour (sheet=-1: wrong +i0 sheet)."""
    mp.mp.dps = dps
    m2 = mp.mpf(m) ** 2
    pp = mp.mpf(mdot(p3, p4))
    Q = lambda u: u * u * m2 + (1 - u) ** 2 * m2 - 2 * u * (1 - u) * pp
    lam = mp.mpf("0.5") * sheet
    def J(k):
        def f(v):
            u = v + 1j * lam * v * (1 - v) * (1 - 2 * v)
            du = 1 + 1j * lam * (1 - 6 * v + 6 * v * v)
            q = Q(u)
            assert sheet * mp.im(q) <= mp.mpf(10) ** (-dps + 5) * abs(q)
            return du * mp.log(q) ** k / q
        return mp.quad(f, [0, mp.mpf(1) / 4, mp.mpf(1) / 2, mp.mpf(3) / 4, 1])
    Js = [complex(J(k)) for k in range(4)]
    s34 = mdot(p3 + p4, p3 + p4)
    beta = math.sqrt(1 - 4 * m * m / s34)
    x = (1 - beta) / (1 + beta)
    analytic_J0 = 2 * (math.log(x) + 1j * math.pi * sheet) / (s34 * beta)
    return Js, analytic_J0, beta


def triangle_series(Js):
    """C0 coefficients eps^-1 .. eps^1 (array index 0 -> eps^-1)."""
    J = np.array([Js[0], -Js[1], Js[2] / 2.0, -Js[3] / 6.0])  # J(eps) series eps^0..eps^3
    g1 = np.array([1.0, -GE, (GE ** 2 + math.pi ** 2 / 6) / 2.0, 0.0])  # Gamma(1+eps)
    g1[3] = float(mp.taylor(lambda e: mp.gamma(1 + e), 0, 3)[3])
    prod = ser_mul(g1, J, 4) / 2.0  # times 1/eps
    return prod[:3]  # eps^-1, eps^0, eps^1


# ---------------------------------------------------------------- sector maps (sympy)
def build_sectors(p, m, order):
    p1, p2, p3, p4, pH = p
    r = [np.zeros(4), p3, (-p4 - pH) if order == "GH" else (p3 + pH), -p4]
    c = mdot(r[2], r[2]) - m * m
    Gm = np.array([[mdot(r[i], r[j]) for j in range(4)] for i in range(4)])
    x1, x2, x3 = sp.symbols("x1 x2 x3")
    sectors = {}
    for name in ("S1", "S2"):
        if name == "S1":
            t, w = x1, x1 * x2
            jac = x1 ** 3 * (1 - x1 * x2)
            mono = [(0, 2)]              # Delta = t^2 * G1
        else:
            w, t = x1, x1 * x2
            jac = x1 ** 3 * x2 ** 2 * (1 - x1)
            mono = [(0, 2), (1, 1)]      # Delta = w^2 tau * G2
        u = x3
        y = [None, (1 - w) * u, w, (1 - w) * (1 - u)]
        X = [1 - t, t * y[1], t * y[2], t * y[3]]
        Ry2 = sum(sp.Float(Gm[i, j], 30) * y[i] * y[j] for i in range(1, 4) for j in range(1, 4))
        # Delta = t^2 Ry^2 - t y2 c  -> reduced polynomial after removing the monomial
        Gred = sp.expand(Ry2 - sp.Float(c, 30) * x2) if name == "S1" else sp.expand(x2 * Ry2 - sp.Float(c, 30))
        Delta = sp.expand(sum(sp.Float(Gm[i, j], 30) * X[i] * X[j] for i in range(1, 4) for j in range(1, 4)) - sp.Float(c, 30) * X[2])
        monoexpr = sp.Integer(1)
        for v_, e_ in mono:
            monoexpr *= (x1, x2, x3)[v_] ** e_
        assert sp.expand(Delta - monoexpr * Gred) == 0 or abs(float(sp.Poly(sp.expand(Delta - monoexpr * Gred), x1, x2, x3).max_norm())) < 1e-6 * float(sp.Poly(Delta, x1, x2, x3).max_norm())
        grad = [sp.diff(Gred, v) for v in (x1, x2, x3)]
        hess = [[sp.diff(g, v) for v in (x1, x2, x3)] for g in grad]
        f = lambda e: sp.lambdify((x1, x2, x3), e, "numpy")
        sectors[name] = dict(X=[f(e) for e in X], jac=f(jac), G=f(Gred), mono=mono, grad=[f(g) for g in grad],
                             hess=[[f(h) for h in row] for row in hess])
    return sectors, r, c


SMOOTH = __import__("os").environ.get("SOFTBOX_SMOOTH", "cubic")


def gl_nodes(n):
    x, w = np.polynomial.legendre.leggauss(n)
    v = 0.5 * (x + 1); wv = 0.5 * w
    if SMOOTH == "cubic":    # phi(v) = v^2 (3 - 2 v)
        phi = v * v * (3 - 2 * v); dphi = 6 * v * (1 - v)
    elif SMOOTH == "quintic":  # phi(v) = v^3 (10 - 15 v + 6 v^2)
        phi = v ** 3 * (10 - 15 * v + 6 * v * v); dphi = 30 * v * v * (1 - v) ** 2
    else:
        raise ValueError(SMOOTH)
    return phi, wv * dphi


def finite_integral(p, m, order, lo, pairs, N, lam, sheet, chunk=200000):
    """Integral over the 3-simplex of the soft-subtracted integrand, Born-projected; returns
    eps^0, eps^1 coefficients and the deformation diagnostics."""
    sectors, r, c = build_sectors(p, m, order)
    s = mdot(p[0] + p[1], p[0] + p[1])
    nz = [k for k in lo if len(k) > 0]
    G0 = dpoly_series(lo[()])  # Gamma(0), eps-series
    lo_ser = {k: dpoly_series(lo[k]) for k in nz}
    pr_ser = {k: dpoly_series(pairs[k]) for k in pairs}
    r2 = r[2]
    nodes, wts = gl_nodes(N)
    res = np.zeros(2, complex)
    diag = {"n_points": 0, "bad_im_count": 0, "max_rel_im_violation": 0.0}
    g2 = np.array([1.0, 1.0 - GE])  # Gamma(2+eps)
    g1 = np.array([1.0, -GE])       # Gamma(1+eps)
    for name, S in sectors.items():
        V = np.array(list(itertools.product(range(N), repeat=3)))
        for c0 in range(0, len(V), chunk):
            idx = V[c0:c0 + chunk]
            xv = [nodes[idx[:, j]] for j in range(3)]
            wv = wts[idx[:, 0]] * wts[idx[:, 1]] * wts[idx[:, 2]]
            gr = [np.broadcast_to(np.asarray(g(*xv), float), xv[0].shape) for g in S["grad"]]
            z = [xv[j] - 1j * sheet * lam * xv[j] * (1 - xv[j]) * gr[j] / s for j in range(3)]
            Jm = np.zeros((len(wv), 3, 3), complex)
            for j in range(3):
                for k in range(3):
                    h = np.broadcast_to(np.asarray(S["hess"][j][k](*xv), float), xv[0].shape)
                    Jm[:, j, k] = (1.0 if j == k else 0.0) - 1j * sheet * lam / s * (
                        ((1 - 2 * xv[j]) * gr[j] if j == k else 0.0) + xv[j] * (1 - xv[j]) * h)
            detJ = np.linalg.det(Jm)
            X = [np.broadcast_to(np.asarray(f(*z), complex), z[0].shape) for f in S["X"]]
            jac = S["jac"](*z)
            Rv = [X[1] * r[1][n] + X[2] * r[2][n] + X[3] * r[3][n] for n in range(4)]
            Gz = np.broadcast_to(np.asarray(S["G"](*z), complex), z[0].shape)
            bad = sheet * Gz.imag > 1e-13 * np.abs(Gz)
            diag["bad_im_count"] += int(bad.sum())
            diag["max_rel_im_violation"] = max(diag["max_rel_im_violation"], float(np.max(sheet * Gz.imag / np.abs(Gz))))
            diag["min_abs_G_over_s"] = min(diag.get("min_abs_G_over_s", np.inf), float(np.min(np.abs(Gz)) / s))
            diag["n_points"] += len(wv)
            # Delta = monomial(z) * G(z);  ln Delta on the physical sheet = sum e ln z_v + ln G
            mono = np.ones_like(Gz); L = np.log(Gz)
            for v_, e_ in S["mono"]:
                mono = mono * z[v_] ** e_
                L = L + e_ * np.log(z[v_])
            Dl = mono * Gz
            R2 = Rv[0] ** 2 - Rv[1] ** 2 - Rv[2] ** 2 - Rv[3] ** 2
            Rr2 = Rv[0] * r2[0] - Rv[1] * r2[1] - Rv[2] * r2[2] - Rv[3] * r2[3]
            # N'_0 = c (Gamma(-R) - Gamma(0)) - Gamma(0) (R^2 - 2 R.r2) ; eps-series (2 orders)
            Np = [np.zeros_like(Dl) for _ in range(2)]
            for k in nz:
                mono = np.ones_like(Dl)
                for n in k:
                    mono = mono * Rv[n]
                for o in range(2):
                    Np[o] = Np[o] + c * lo_ser[k][o] * mono
            for o in range(2):
                Np[o] = Np[o] - G0[o] * (R2 - 2 * Rr2)
            # K = -(1/2) c Pairs(R) + (D/2) Gamma(0)
            Kp = [np.zeros_like(Dl) for _ in range(2)]
            for k, cs in pr_ser.items():
                mono = Rv[k[0]] if k else np.ones_like(Dl)
                for o in range(2):
                    Kp[o] = Kp[o] - 0.5 * c * cs[o] * mono
            Dh = np.array([2.0, -1.0])  # D/2 = 2 - eps
            DG0 = ser_mul(Dh, G0, 2)
            for o in range(2):
                Kp[o] = Kp[o] + DG0[o]
            # Gamma(2+eps) N' Delta^{-2-eps} + Gamma(1+eps) K Delta^{-1-eps}
            iD2, iD1 = 1.0 / Dl ** 2, 1.0 / Dl
            f0 = g2[0] * Np[0] * iD2 + g1[0] * Kp[0] * iD1
            f1 = (g2[1] * Np[0] + Np[1] - Np[0] * L) * iD2 + (g1[1] * Kp[0] + Kp[1] - Kp[0] * L) * iD1
            meas = wv * detJ * jac
            res[0] += np.sum(meas * f0)
            res[1] += np.sum(meas * f1)
    return res / c, diag, c, G0


def evaluate(event_path, mu2, N, lam, sheet=+1, orders=("GH", "HG")):
    ev, p, m, mh = load_event(event_path)
    proj, born, born_im, s, L = born_projectors(p, m)
    rng = np.random.default_rng(12345)
    out = {"event": ev["name"], "mt_GeV": m, "mh_GeV": mh, "s_GeV2": s, "mu2_GeV2": mu2, "N": N, "lambda": lam,
           "sheet": sheet, "born_colour_summed": born, "born_imag_residual": born_im, "words": {}}
    q = p[0] + p[1]
    qP = sum(METRIC[mu] * q[mu] * proj[mu] for mu in range(4))
    out["longitudinal_projector_rel"] = float(np.abs(qP).max() / max(np.abs(P_).max() for P_ in proj) / math.sqrt(s))
    pref = 2.0 * KAPPA / (s * s * 16 * math.pi ** 2)
    lmu = math.log(mu2)
    Js, J0an, beta = soft_triangle(p[2], p[3], m, sheet)
    C0 = triangle_series(Js)
    out["soft_triangle"] = {"J": [[z.real, z.imag] for z in Js], "J0_analytic": [J0an.real, J0an.imag],
                            "J0_rel_diff": abs(Js[0] - J0an) / abs(J0an), "beta34": beta,
                            "C0_raw_eps_-1_0_1": [[z.real, z.imag] for z in C0]}
    for order, word in (("GH", "ta~G~H~atb"), ("HG", "ta~H~G~atb")):
        if order not in orders:
            continue
        t0 = time.time()
        lo, pairs, A, XY = numerator_tables(p, m, order, proj)
        dalg = check_d_algebra(p, m, order, rng)
        fin, diag, c, G0 = finite_integral(p, m, order, lo, pairs, N, lam, sheet)
        # Box(eps) = (1/c) [ I_fin(eps) + Gamma0(D) C0(eps) ]   orders eps^-1, eps^0, eps^1
        G0s = dpoly_series(lo[()], 3)
        box = np.zeros(3, complex)
        box += ser_mul(G0s, C0, 3) / c  # eps^-1.. (C0 indexed from eps^-1)
        box[1] += fin[0]; box[2] += fin[1]
        # (mu^2)^eps and prefactor
        mu_ser = np.array([1.0, lmu, lmu ** 2 / 2])
        val = pref * ser_mul(box, mu_ser, 3)
        G0_D = [complex(z) for z in lo[()]]
        out["words"][word] = {
            "order": order, "c_GeV2": c,
            "BstarM1_raw": {str(k): [val[k + 1].real, val[k + 1].imag] for k in (-1, 0, 1)},
            "finite_remainder_eps0_eps1": [[z.real, z.imag] for z in fin * pref],
            "Gamma0_born_projected_D_poly": [[z.real, z.imag] for z in G0_D],
            "Gamma0_D_dependence_rel": abs(G0_D[1]) / abs(G0_D[0]) if len(G0_D) > 1 else 0.0,
            "eikonal_check_rel": None,
            "d_algebra_explicit_D468_max_rel": dalg,
            "deformation": diag, "seconds": time.time() - t0}
        # eikonal identity: Gamma(0) = -4 p3.p4 * ubar3 [Born-like single-diagram string] v4
        p1, p2, p3, p4, pH = p
        Sx = lambda k: (sl(k) + m * ID4)
        if order == "GH":
            st = [G[mu] @ Sx(-p4 - pH) for mu in range(4)]
        else:
            st = [Sx(p3 + pH) @ G[mu] for mu in range(4)]
        eik = -4 * mdot(p3, p4) * sum(np.trace(st[mu] @ proj[mu]) for mu in range(4))
        out["words"][word]["eikonal_check_rel"] = abs(eik - sum(G0_D[j] * 4 ** j for j in range(len(G0_D)))) / abs(eik)
    return out


if __name__ == "__main__":
    ev, mu2, N, lam, sheet, outp = sys.argv[1:7]
    mu2 = float(mu2) if mu2 != "mt2" else load_event(ev)[2] ** 2
    t = time.time(); c = time.process_time()
    r = evaluate(ev, mu2, int(N), float(lam), int(sheet))
    r["wall_s"] = time.time() - t; r["cpu_s"] = time.process_time() - c
    r["smoothing"] = SMOOTH
    if len(sys.argv) > 7 and sys.argv[7] == "warm":  # in-process repeat: imports, BLAS and mpmath warm
        t2 = time.time(); c2 = time.process_time()
        r2 = evaluate(ev, mu2, int(N), float(lam), int(sheet))
        r["warm_repeat"] = {"wall_s": time.time() - t2, "cpu_s": time.process_time() - c2,
                            "max_abs_diff_vs_first": max(abs(complex(*r2["words"][w]["BstarM1_raw"][k]) - complex(*r["words"][w]["BstarM1_raw"][k]))
                                                         for w in r["words"] for k in ("-1", "0", "1"))}
    import platform, os
    r["provenance"] = {"python": platform.python_version(), "numpy": np.__version__, "sympy": sp.__version__, "mpmath": mp.__version__,
                       "host": platform.node(), "loadavg_at_end": os.getloadavg(),
                       "threads": {k: os.environ.get(k) for k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS")},
                       "argv": sys.argv[1:]}
    json.dump(r, open(outp, "w"), indent=1)
    for w, v in r["words"].items():
        print(w, json.dumps(v["deformation"]), "dalg", v["d_algebra_explicit_D468_max_rel"], "G0Ddep", v["Gamma0_D_dependence_rel"], "eik", v["eikonal_check_rel"])
    print("born", r["born_colour_summed"], "J0rel", r["soft_triangle"]["J0_rel_diff"], "wall", r["wall_s"])
