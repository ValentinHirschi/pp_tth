"""Independent eps-circle evaluation of the three non-abelian open-top-current diagrams through eps^1.

First-principles Feynman rules (Peskin-Schroeder, g_s = |g_Htt| = 1, kin.py conventions):
  q q g: i gamma^mu T^a; t t g: i gamma^mu T^a; t t H: -i; g g g: f^{abc} V^{mu nu rho}(k_a,k_b,k_c),
  V = g^{mu nu}(k_a-k_b)^rho + g^{nu rho}(k_b-k_c)^mu + g^{rho mu}(k_c-k_a)^nu (momenta incoming);
  gluon -i g/k^2; top i(pslash+m)/(p^2-m^2); i M = sum of diagrams; loop (i/16pi^2)(mu^2)^eps d^Dk/(i pi^{D/2}).
  Colour: f^{abc} T^b T^c = (i C_A/2) T^a, octet T^a x T^a as in the Born (colour sum 2).

Numerator: D-dimensional Clifford algebra in explicit even integer dimension D = 4..12 (4-d externals
embedded with a normalized spectator trace), quadratic loop-momentum form taken by symmetric second
differences along each D-dimensional axis; the result is fitted as a polynomial in D (D = 4,6,8,10)
and checked at D = 12.  Externals: Dirac-representation spinors and q qbar Born of review_dirac.py.

Integration: Feynman parameters, primary + secondary sector decomposition, contour deformation
z = t - i lam t(1-t) dDelta/dt (Feynman -i0), Gauss-Legendre with t = u^3 near the singular corners,
on a circle of K complex eps values; Laurent coefficients by the discrete Cauchy formula.
No native graph, kernel, tensor or route is used.
  python -B nonabelian_eps1.py RUN.json.gz OUT.json [--N 48] [--lam 0.5] [--K 16] [--rho 0.12]
"""
import argparse, itertools, json, math, sys, time
from pathlib import Path
import numpy as np
import mpmath as mp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "benchmarks" / "gg-factorized-top-current"))
import review_dirac as d  # noqa: E402  (independent Dirac-rep spinors, Born)

G4 = np.array(d.GAM_D, dtype=complex)
G5 = 1j * G4[0] @ G4[1] @ G4[2] @ G4[3]
SX = np.array([[0, 1], [1, 0]], complex); SY = np.array([[0, -1j], [1j, 0]], complex)
SZ = np.array([[1, 0], [0, -1]], complex); I2 = np.eye(2, dtype=complex)


def euclid_clifford(n):
    """n (even) anticommuting hermitian matrices squaring to 1, size 2^(n/2)."""
    if n == 0:
        return [], np.eye(1, dtype=complex)
    out = []
    m = n // 2
    for j in range(m):
        for s in (SX, SY):
            mats = [SZ] * j + [s] + [I2] * (m - j - 1)
            M = mats[0]
            for x in mats[1:]:
                M = np.kron(M, x)
            out.append(M)
    return out, np.eye(2 ** m, dtype=complex)


class Cliff:
    def __init__(self, D):
        self.D = D
        sig, Ie = euclid_clifford(D - 4)
        self.dim_e = Ie.shape[0]
        self.Ie = Ie
        self.G = [np.kron(G4[m], Ie) for m in range(4)] + [np.kron(1j * G5, s) for s in sig]
        self.g = np.array([1.0, -1, -1, -1] + [-1.0] * (D - 4))
        self.one = np.eye(4 * self.dim_e, dtype=complex)
        for a in range(D):
            for b in range(D):
                ac = self.G[a] @ self.G[b] + self.G[b] @ self.G[a]
                assert np.allclose(ac, 2 * (self.g[a] if a == b else 0) * self.one)

    def emb(self, M4):
        return np.kron(M4, self.Ie)

    def sl(self, k):
        # k: contravariant D-vector (complex); slash = Gamma^mu g_mumu k^mu
        return sum((self.G[m] * (self.g[m] * k[m]) for m in range(self.D) if k[m] != 0), 0 * self.one)

    def sandwich(self, ub, M, v):
        """(1/d_e) sum_i (ub x e_i^T) M (v x e_i): normalized spectator trace."""
        d_e = self.dim_e
        Mr = M.reshape(4, d_e, 4, d_e)
        return np.einsum("a,aibi,b->", ub, Mr, v) / d_e


def ext(p, D):
    out = np.zeros(D, dtype=complex)
    out[:4] = p
    return out


def mdotD(a, b, D):
    g = np.array([1.0, -1, -1, -1] + [-1.0] * (D - 4))
    return np.sum(g * a * b)


# ------------------------------------------------------------------ diagrams
def diagrams(p3, p4, p5, mt):
    q = p3 + p4 + p5
    p35 = p3 + p5
    S35 = d.top_prop(p35, mt)          # i(pslash+m)/(p^2-m^2), 4-d
    S45 = d.top_prop(-p4 - p5, mt)
    # each: propagators [(r_i, m_i^2)] for (k + r_i)^2 - m_i^2, and the string factory X1, X2(k), X3
    return {
        "tH-n~ntb": {"props": [(np.zeros(4), 0.0), (-q, 0.0), (-p35, mt * mt)],
                     "X1": lambda C: C.emb(-1j * np.eye(4) @ S35),
                     "X2": lambda C, k: 1j * (C.sl(ext(p35, C.D) - k) + mt * C.one),
                     "X3": lambda C: C.one},
        "tn~n-Htb": {"props": [(np.zeros(4), 0.0), (-q, 0.0), (-p3, mt * mt)],
                     "X1": lambda C: C.one,
                     "X2": lambda C, k: 1j * (C.sl(ext(p3, C.D) - k) + mt * C.one),
                     "X3": lambda C: C.emb(S45 @ (-1j * np.eye(4)))},
        "tn~H~ntb": {"props": [(np.zeros(4), 0.0), (-q, 0.0), (-p3, mt * mt), (-p35, mt * mt)],
                     "X1": lambda C: C.one,
                     "X2": lambda C, k: 1j * (C.sl(ext(p3, C.D) - k) + mt * C.one) @ (-1j * C.one) @ (1j * (C.sl(ext(p35, C.D) - k) + mt * C.one)),
                     "X3": lambda C: C.one},
    }, q


def numerator(C, dg, k, hel, q4):
    """sum_h 2 conj(A0) * [Q^alpha V_alpha nu rho(q,-k,k-q) ub X1 gamma^nu X2 gamma^rho X3 v]."""
    D = C.D
    qD = ext(q4, D)
    X1, X2, X3 = dg["X1"](C), dg["X2"](C, k), dg["X3"](C)
    contr = X1 @ sum(C.g[n] * (C.G[n] @ X2 @ C.G[n]) for n in range(D)) @ X3   # helicity independent
    A = X2 @ C.sl(qD + k) @ X3
    B = X1 @ C.sl(k - 2 * qD) @ X2
    tot = 0j
    for h in hel:
        QD = ext(h["Q"], D)
        Qs = C.sl(QD)
        M = X1 @ Qs @ A + (mdotD(QD, qD, D) - 2 * mdotD(QD, k, D)) * contr + B @ Qs @ X3
        tot += h["w"] * C.sandwich(h["ub"], M, h["v"])
    return tot


def helicity_data(pt):
    p1, p2, p3, p4, p5 = map(np.asarray, pt["momenta_GeV"])
    mt = pt["mt_GeV"]
    out, born = [], 0.0
    for h1, h2, h3, h4 in itertools.product((-1, 1), repeat=4):
        A0, Q = d.born_qq_scalar(p1, p2, p3, p4, p5, mt, h1, h2, h3, h4)
        born += 2 * abs(A0) ** 2
        out.append({"Q": np.asarray(Q), "w": 2 * np.conj(A0), "ub": d.dbar(d.u_dirac(p3, mt, h3)), "v": d.v_dirac(p4, mt, h4)})
    return out, born


# ------------------------------------------------------------------ numerator polynomials in x and D
def monomials(n, deg):
    return [a for a in itertools.product(range(deg + 1), repeat=n) if sum(a) <= deg]


def fit_numerators(dg, hel, q4, Ds=(4, 6, 8, 10), hold=12, deg=3):
    """N0(x) = N(-R(x)), Q2(x) = sum_mu g_mumu [N(e-R)+N(-e-R)-2N(-R)]/2 as polynomials in x (simplex
    coordinates of all n parameters, degree <= 3) for each integer D, then in D."""
    r = [np.asarray(ri, complex) for ri, _ in dg["props"]]
    n = len(r)
    mons = monomials(n, deg)
    rng = np.random.default_rng(7)
    pts = rng.random((len(mons) + 12, n))
    pts /= pts.sum(axis=1, keepdims=True)
    res = {}
    for D in tuple(Ds) + (hold,):
        C = Cliff(D)
        V0, V2 = [], []
        for x in pts:
            R = sum(xi * ri for xi, ri in zip(x, r))
            k0 = -ext(R, D)
            N0 = numerator(C, dg, k0, hel, q4)
            Q2 = 0j
            for mu in range(D):
                e = np.zeros(D, complex); e[mu] = 1
                Q2 += C.g[mu] * (numerator(C, dg, k0 + e, hel, q4) + numerator(C, dg, k0 - e, hel, q4) - 2 * N0) / 2
            V0.append(N0); V2.append(Q2)
        A = np.array([[np.prod(x ** np.array(a)) for a in mons] for x in pts])
        c0, *_ = np.linalg.lstsq(A, np.array(V0), rcond=None)
        c2, *_ = np.linalg.lstsq(A, np.array(V2), rcond=None)
        r0 = np.max(abs(A @ c0 - V0)) / max(np.max(abs(np.array(V0))), 1e-300)
        r2 = np.max(abs(A @ c2 - V2)) / max(np.max(abs(np.array(V2))), 1e-300)
        res[D] = (c0, c2, max(r0, r2))
    # polynomial in D through Ds, held out at `hold`
    Dv = np.array(Ds, float)
    VD = np.vander(Dv, len(Ds), increasing=True)
    coefD = {}
    for which in (0, 1):
        Y = np.array([res[D][which] for D in Ds])
        cD = np.linalg.solve(VD, Y)
        pred = sum(cD[j] * hold ** j for j in range(len(Ds)))
        coefD[which] = (cD, float(np.max(abs(pred - res[hold][which])) / max(np.max(abs(res[hold][which])), 1e-300)))
    return mons, coefD, max(v[2] for v in res.values())


def poly_eval(mons, c, X):
    """X: (..., n) complex -> (...)"""
    out = 0
    for a, ca in zip(mons, c):
        term = ca
        for i, ai in enumerate(a):
            if ai:
                term = term * X[..., i] ** ai
        out = out + term
    return out


# ------------------------------------------------------------------ Feynman-parameter integration
def gl(N):
    x, w = np.polynomial.legendre.leggauss(N)
    return (x + 1) / 2, w / 2


def integrate(dg, mons, coefD, eps_list, mu2, N=48, lam=0.5):
    r = [np.asarray(ri, float) for ri, _ in dg["props"]]
    m2 = np.array([mi for _, mi in dg["props"]])
    n = len(r)
    A = np.array([[float(np.dot(ri * np.array([1, -1, -1, -1]), rj)) for rj in r] for ri in r])
    b = np.array([A[i, i] - m2[i] for i in range(n)])
    M = A - 0.5 * (b[:, None] + b[None, :])        # Delta_h(x) = x^T M x (homogeneous, = Delta on the simplex)
    lam = lam / np.max(np.abs(M))                   # dimensionless deformation: lam * t(1-t) dDelta/dt / max|M|
    u, wu = gl(N)
    t, wt = u ** 3, wu * 3 * u ** 2                  # clustering at 0 (singular corners)
    out = {e: 0j for e in eps_list}
    for j in range(n):                                # primary sector: x_j = 1
        free = [i for i in range(n) if i != j]
        m = len(free)
        for kmax in range(m):                         # secondary: t_free[kmax] = tau is the largest
            grids = np.meshgrid(*([t] * m), indexing="ij")
            wg = np.meshgrid(*([wt] * m), indexing="ij")
            W = np.prod(np.array(wg), axis=0).ravel()
            Y = np.array([g.ravel() for g in grids])  # Y[0] = tau, Y[1:] = s (ratios)
            tau = Y[0]
            T = np.zeros((m, tau.size))
            T[kmax] = tau
            others = [i for i in range(m) if i != kmax]
            for oi, srow in zip(others, Y[1:]):
                T[oi] = tau * srow
            jac_sec = tau ** (m - 1)
            # contour deformation in the primary variables T (t in [0,1])
            X = np.zeros((n, tau.size))
            X[j] = 1.0
            for fi, i in enumerate(free):
                X[i] = T[fi]
            grad = 2 * (M @ X)                        # dDelta/dx_i
            G = grad[free]                            # dDelta/dT
            Z = T - 1j * lam * T * (1 - T) * G
            # Jacobian dZ/dT: d/dT_l [T_i(1-T_i) G_i] = (1-2T_i) G_i delta_il + T_i(1-T_i) 2 M[free_i, free_l]
            Mf = M[np.ix_(free, free)]
            J = np.zeros((tau.size, m, m), complex)
            for a in range(m):
                for c in range(m):
                    J[:, a, c] = (1.0 if a == c else 0.0) - 1j * lam * (((1 - 2 * T[a]) * G[a]) * (a == c) + T[a] * (1 - T[a]) * 2 * Mf[a, c])
            detJ = np.linalg.det(J)
            XZ = np.zeros((n, tau.size), complex)
            XZ[j] = 1.0
            for fi, i in enumerate(free):
                XZ[i] = Z[fi]
            Delta = np.einsum("ip,ij,jp->p", XZ, M, XZ)
            U = XZ.sum(axis=0)
            Xs = (XZ / U).T                            # simplex point for the numerator polynomials
            for e in eps_list:
                D = 4 - 2 * e
                N0 = poly_eval(mons, sum(coefD[0][0][q] * D ** q for q in range(len(coefD[0][0]))), Xs)
                Q2 = poly_eval(mons, sum(coefD[1][0][q] * D ** q for q in range(len(coefD[1][0]))), Xs)
                logD = np.log(Delta)                   # Im Delta < 0 on the deformed contour (Feynman -i0)
                logU = np.log(U)
                g0 = complex((-1) ** n * mp.gamma(n - D / 2))
                g1 = complex((-1) ** (n + 1) * (D / 2) * mp.gamma(n - 1 - D / 2)) / D
                f = (g0 * np.exp((D / 2 - n) * logD + (n - D) * logU) * N0 +
                     g1 * np.exp((D / 2 + 1 - n) * logD + (n - D - 2) * logU) * Q2)
                out[e] += np.sum(W * jac_sec * detJ * f) * complex(mp.power(mu2, e))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--N", type=int, default=48)
    ap.add_argument("--lam", type=float, default=0.5)
    ap.add_argument("--K", type=int, default=16)
    ap.add_argument("--rho", type=float, default=0.12)
    ap.add_argument("--words", default="tH-n~ntb,tn~n-Htb,tn~H~ntb")
    a = ap.parse_args()
    import gzip
    run = json.load(gzip.open(a.run, "rt"))
    pt = run["event"]
    p1, p2, p3, p4, p5 = map(np.asarray, pt["momenta_GeV"])
    mt = pt["mt_GeV"]
    mu2 = mt * mt
    key = next(k for k in run["scales"] if abs(float(k) - mu2) < 1e-6 * mu2)
    sc = run["scales"][key]
    hel, born = helicity_data(pt)
    dgs, q = diagrams(p3, p4, p5, mt)
    s = float(d.mdot(q, q))
    CA = 3.0
    # A1 = -i * (-i/s) * (i C_A/2) * (i/16pi^2) * I_N ; <B|M1> = sum_h 2 conj(A0) A1 (w = 2 conj A0 inside I_N)
    const = -1j * (-1j / s) * (1j * CA / 2) * (1j / (16 * math.pi ** 2))
    eps = [a.rho * complex(math.cos(2 * math.pi * (i + 0.5) / a.K), math.sin(2 * math.pi * (i + 0.5) / a.K)) for i in range(a.K)]
    res = {"event": pt["name"], "mu2": mu2, "born_dirac": born, "settings": vars(a) | {"run": str(a.run), "out": str(a.out)}, "words": {}}
    for w in a.words.split(","):
        t0 = time.perf_counter()
        mons, coefD, fitres = fit_numerators(dgs[w], hel, q)
        t1 = time.perf_counter()
        vals = integrate(dgs[w], mons, coefD, eps, mu2, N=a.N, lam=a.lam)
        t2 = time.perf_counter()
        lau = {k: complex(np.mean([const * vals[e] * e ** (-k) for e in eps])) for k in range(-2, 3)}
        nat = sc["one_loop_current_per_word"][w]["complex_raw"]   # <B|M1>, orders -4..1
        row = {"fit_residual_x": fitres, "D_holdout_rel": {str(k): v[1] for k, v in coefD.items()},
               "seconds": {"numerator_fit": t1 - t0, "integration": t2 - t1}}
        for k in (-2, -1, 0, 1):
            nv = complex(*nat[k + 4])
            iv = lau[k]
            row[str(k)] = {"independent": [iv.real, iv.imag], "native": [nv.real, nv.imag], "abs_diff": abs(iv - nv),
                           "rel_diff": abs(iv - nv) / max(abs(nv), 1e-300)}
        row["eps2_independent"] = [lau[2].real, lau[2].imag]
        res["words"][w] = row
        print(w, json.dumps({k: (row[k]["rel_diff"], row[k]["abs_diff"]) for k in ("-1", "0", "1")}), "fit", fitres, row["D_holdout_rel"], row["seconds"], flush=True)
    a.out.write_text(json.dumps(res, indent=1) + "\n")


if __name__ == "__main__":
    main()
