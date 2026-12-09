"""Independent one-loop scalar N-point integrals on the physical sheet, Laurent coefficients through eps^2.

Convention (must match the masters it is compared with; checked against OneLOop at eps^-2..0):
  I_N = int d^Dk/(i pi^(D/2)) prod_i 1/(q_i^2 - m_i^2 + i0),  D = 4 - 2 eps,  m_t^2 = mu^2 = 1, no S_eps factor,
      = (-1)^N Gamma(N - D/2) int_{x>=0} d^Nx delta(1 - sum x) U^(N-D) (F - i0)^(D/2 - N),
  U = sum_i x_i,  F = x^T S x,  S_ij = (m_i^2 + m_j^2 - p_ij^2)/2   (F = Delta of anchor_squared on the simplex).

Method (shares nothing with OneLOop, the native IBP/transport or AMF):
  1. primary sectors x_l = 1, x_j = t_j in [0,1]; exact rational polynomial algebra (fractions.Fraction) for
     U and F from the binary64 chart; iterated sector decomposition (minimal vanishing variable set) until
     every F polynomial has a nonzero constant term; the factorised monomials t^(alpha + beta eps) are exact.
  2. contour deformation z_k = t_k - i lam t_k (1 - t_k) dF/dt_k applied to ALL variables (monomials included,
     z^a = t^a (z/t)^a with z/t = 1 - i lam (1 - t) dF/dt smooth), so it is an exact change of variables.
     For quadratic F, Im F(z) = -lam sum_k t_k (1 - t_k) (dF/dt_k)^2 <= 0 exactly: the -i0 sheet.
  3. endpoint singularities t^(-1 + beta eps) by nested subtraction (plus distributions), then either
       'expand': exp(eps L) expanded to the needed order and integrated (Laurent coefficients directly), or
       'circle': the subtracted integrand at finite complex eps on a circle |eps| = r, coefficients by DFT.
  4. product quadrature on [0,1]^d after a polynomial end-point transform: Gauss-Legendre ('gl') or
     tanh-sinh ('ts').
"""
import itertools
import math
from fractions import Fraction

import numpy as np

EULER = 0.57721566490153286061
ZETA = {2: math.pi ** 2 / 6, 3: 1.2020569031595942854, 4: math.pi ** 4 / 90, 5: 1.0369277551433699263,
        6: math.pi ** 6 / 945}


# ----------------------------------------------------------------------------------------- polynomials
def poly_mul(a, b):
    out = {}
    for ea, ca in a.items():
        for eb, cb in b.items():
            e = tuple(x + y for x, y in zip(ea, eb))
            out[e] = out.get(e, 0) + ca * cb
    return {e: c for e, c in out.items() if c != 0}


def build_UF(m2, S):
    """Primary-sector polynomials: list of (l, U, F) in the N-1 variables t_j (j != l)."""
    N = len(m2)
    out = []
    for l in range(N):
        others = [j for j in range(N) if j != l]
        d = N - 1

        def var(j):
            if j == l:
                return {(0,) * d: Fraction(1)}
            e = [0] * d
            e[others.index(j)] = 1
            return {tuple(e): Fraction(1)}
        U = {}
        for j in range(N):
            for e, c in var(j).items():
                U[e] = U.get(e, 0) + c
        F = {}
        for i in range(N):
            for j in range(N):
                if S[i][j] != 0:
                    for e, c in poly_mul(var(i), var(j)).items():
                        F[e] = F.get(e, 0) + c * S[i][j]
        F = {e: c for e, c in F.items() if c != 0}
        out.append((l, U, F))
    return out


def substitute(P, S, k):
    """t_j -> t_k t_j for j in S \\ {k}."""
    out = {}
    for e, c in P.items():
        e2 = list(e)
        e2[k] = e[k] + sum(e[j] for j in S if j != k)
        e2 = tuple(e2)
        out[e2] = out.get(e2, 0) + c
    return {e: c for e, c in out.items() if c != 0}


def factor_monomial(P):
    d = len(next(iter(P)))
    mins = [min(e[i] for e in P) for i in range(d)]
    return mins, {tuple(x - m for x, m in zip(e, mins)): c for e, c in P.items()}


def vanishes_on(P, S):
    return all(any(e[j] > 0 for j in S) for e in P)


def decompose_full(U, F, d):
    """Iterated decomposition carrying an explicit monomial prefactor through every substitution.
    Returns sectors as (a_J, a_U, a_F, U, F): integrand = t^a_J * (t^a_U U)^(eU) * (t^a_F F)^(eF)."""
    work = [([0] * d, [0] * d, [0] * d, U, F, 0)]
    done = []
    while work:
        aJ, aU, aF, U, F, depth = work.pop()
        zero = (0,) * d
        if zero in F:
            done.append((aJ, aU, aF, U, F))
            continue
        if depth > 12:
            raise RuntimeError("sector decomposition did not terminate")
        S = None
        for size in range(1, d + 1):
            for cand in itertools.combinations(range(d), size):
                if vanishes_on(F, cand):
                    S = cand
                    break
            if S:
                break
        for k in S:
            def mono(a):
                a2 = list(a)
                a2[k] = a[k] + sum(a[j] for j in S if j != k)
                return a2
            U2, F2 = substitute(U, S, k), substitute(F, S, k)
            mU, U2 = factor_monomial(U2)
            mF, F2 = factor_monomial(F2)
            J = mono(aJ)
            J[k] += len(S) - 1
            nU = [x + y for x, y in zip(mono(aU), mU)]
            nF = [x + y for x, y in zip(mono(aF), mF)]
            work.append((J, nU, nF, U2, F2, depth + 1))
    return done


class Poly:
    """Numerical evaluation of an exact polynomial (value, gradient, Hessian) at complex/real points."""

    def __init__(self, P, d):
        self.d = d
        self.E = np.array(list(P.keys()), dtype=np.int64).reshape(-1, d)
        self.C = np.array([float(c) for c in P.values()])

    def _powers(self, z):
        maxe = int(self.E.max()) if self.E.size else 0
        pw = [[np.ones_like(z[k])] for k in range(self.d)]
        for k in range(self.d):
            for _ in range(maxe):
                pw[k].append(pw[k][-1] * z[k])
        return pw

    def value(self, z, pw=None):
        pw = pw or self._powers(z)
        out = 0
        for c, e in zip(self.C, self.E):
            term = c
            for k in range(self.d):
                if e[k]:
                    term = term * pw[k][e[k]]
            out = out + term
        return out + 0 * z[0]

    def grad(self, z, pw=None):
        pw = pw or self._powers(z)
        g = [0 * z[0] for _ in range(self.d)]
        for c, e in zip(self.C, self.E):
            for j in range(self.d):
                if e[j] == 0:
                    continue
                term = c * e[j]
                for k in range(self.d):
                    p = e[k] - (1 if k == j else 0)
                    if p:
                        term = term * pw[k][p]
                g[j] = g[j] + term
        return g

    def hess(self, z, pw=None):
        pw = pw or self._powers(z)
        H = [[0 * z[0] for _ in range(self.d)] for _ in range(self.d)]
        for c, e in zip(self.C, self.E):
            for i in range(self.d):
                for j in range(i, self.d):
                    ee = list(e)
                    f = c * ee[i]
                    ee[i] -= 1
                    if f == 0:
                        continue
                    f = f * ee[j]
                    ee[j] -= 1
                    if f == 0:
                        continue
                    term = f
                    for k in range(self.d):
                        if ee[k]:
                            term = term * pw[k][ee[k]]
                    H[i][j] = H[i][j] + term
        for i in range(self.d):
            for j in range(i):
                H[i][j] = H[j][i]
        return H


# ------------------------------------------------------------------------------------------ quadrature
def korobov(u, p):
    """Regularised incomplete beta I_u(p+1, p+1) and its derivative (integer p): t(u), dt/du."""
    from math import comb
    c = math.factorial(2 * p + 1) / (math.factorial(p) ** 2)
    dt = c * u ** p * (1 - u) ** p
    # integral of u^p (1-u)^p = sum_k comb(p,k) (-1)^k u^(p+k+1)/(p+k+1)
    t = c * sum(comb(p, k) * (-1) ** k * u ** (p + k + 1) / (p + k + 1) for k in range(p + 1))
    return t, dt


def rule_1d(kind, n):
    """Nodes/weights on (0,1).  'glP' = Gauss-Legendre after the Korobov transform of order P
    (dt/du ~ u^P (1-u)^P); 'ts' = tanh-sinh (double exponential) with n ~ number of nodes."""
    if kind.startswith("gl"):
        p = int(kind[2:] or 1)
        u, w = np.polynomial.legendre.leggauss(n)
        u, w = 0.5 * (u + 1), 0.5 * w
        t, dt = korobov(u, p)
        return t, w * dt
    if kind == "ts":
        h = 6.4 / n
        tau = np.arange(-3.2, 3.2 + h / 2, h)
        y = 0.5 * math.pi * np.sinh(tau)
        t = 1.0 / (1.0 + np.exp(-2.0 * y))
        w = h * 0.5 * math.pi * np.cosh(tau) / (2.0 * np.cosh(y) ** 2)
        keep = (t > 1e-15) & (t < 1 - 1e-15)
        return t[keep], w[keep]
    raise ValueError(kind)


def gamma_series(a, K):
    """Taylor coefficients of Gamma(a + eps), a integer >= 1, through eps^K."""
    # log Gamma(1+eps) = -gamma eps + sum_{k>=2} (-1)^k zeta_k eps^k / k
    lg = [0.0, -EULER] + [(-1) ** k * ZETA[k] / k for k in range(2, K + 1)]
    g1 = exp_series(np.array(lg[:K + 1]), K)
    out = g1
    for j in range(1, a):           # Gamma(a+eps) = prod_{j=1}^{a-1} (j + eps) * Gamma(1+eps)
        out = np.convolve(out, [j, 1.0])[:K + 1]
    return out


def zeta_int(k, n=200):
    """Riemann zeta at integer k >= 2 by Euler-Maclaurin (binary64 accurate)."""
    s = sum(j ** -float(k) for j in range(1, n))
    N = float(n)
    return s + N ** (1 - k) / (k - 1) + 0.5 * N ** -k + k * N ** (-k - 1) / 12 - k * (k + 1) * (k + 2) * N ** (-k - 3) / 720


def gamma_at(a, eps, kmax=40):
    """Gamma(a + eps) at complex |eps| < 1 (a integer >= 1): exp(-gamma eps + sum_k (-1)^k zeta_k eps^k / k) times
    prod_{j=1}^{a-1} (j + eps).  Used only by the finite-eps (circle) representation."""
    lg = -EULER * eps
    for k in range(2, kmax + 1):
        lg = lg + (-1) ** k * zeta_int(k) * eps ** k / k
    out = np.exp(lg)
    for j in range(1, a):
        out = out * (j + eps)
    return out


def exp_series(c, K):
    """Coefficients of exp(sum_n c_n eps^n) through eps^K, c_0 must be 0."""
    out = np.zeros(K + 1)
    out[0] = 1.0
    # recursive: f' = c' f
    for n in range(1, K + 1):
        out[n] = sum(k * c[k] * out[n - k] for k in range(1, n + 1) if k < len(c)) / n
    return out


def safe_logF(Fz):
    """log(F - i0): principal log with the argument in (-3pi/2, pi/2]; a value on the negative real axis
    (deformation vanishing) gets -i pi."""
    ang = np.angle(Fz)
    ang = np.where(ang > 0.5 * math.pi, ang - 2 * math.pi, ang)
    return np.log(np.abs(Fz)) + 1j * ang, float(np.max(np.where(ang > 0, ang, 0.0))) if ang.size else 0.0


# --------------------------------------------------------------------------------------------- driver
class OneLoop:
    def __init__(self, m2, pairs, label="", D0=4):
        """m2: list of exact masses^2; pairs: dict {(i,j): exact p_ij^2} for i<j; D = D0 - 2 eps (D0 = 4 or 6)."""
        self.N = N = len(m2)
        self.label = label
        self.D0 = D0
        self.m2, self.pairs = list(m2), dict(pairs)
        self.ga = N - D0 // 2          # Gamma(ga + eps) prefactor
        if self.ga < 1:
            raise ValueError("UV-divergent prefactor not supported")
        S = [[Fraction(0)] * N for _ in range(N)]
        for i in range(N):
            S[i][i] = Fraction(m2[i])
            for j in range(i + 1, N):
                S[i][j] = S[j][i] = (Fraction(m2[i]) + Fraction(m2[j]) - Fraction(pairs[(i, j)])) / 2
        self.S = S
        self.d = N - 1
        self.eU = (N - D0, 2)        # U^(N-D0 + 2 eps)
        self.eF = (D0 // 2 - N, -1)  # F^(D0/2-N - eps)
        self.sectors = []
        for l, U, F in build_UF(m2, S):
            for aJ, aU, aF, Us, Fs in decompose_full(U, F, self.d):
                alpha = [aJ[k] + self.eU[0] * aU[k] + self.eF[0] * aF[k] for k in range(self.d)]
                beta = [self.eU[1] * aU[k] + self.eF[1] * aF[k] for k in range(self.d)]
                for a, b in zip(alpha, beta):
                    if a < -1 or (a == -1 and b == 0):
                        raise RuntimeError(f"unregulated or power-divergent sector alpha={alpha} beta={beta}")
                self.sectors.append({"primary": l, "alpha": alpha, "beta": beta, "U": Us, "F": Fs,
                                     "Up": Poly(Us, self.d), "Fp": Poly(Fs, self.d)})

    def pinch(self, i, D0=None):
        """The (N-1)-point integral with line i removed (same external kinematics)."""
        keep = [j for j in range(self.N) if j != i]
        pairs = {(a, b): self.pairs[(keep[a], keep[b])] for a in range(len(keep)) for b in range(a + 1, len(keep))}
        return OneLoop([self.m2[j] for j in keep], pairs, f"{self.label}/pinch{i}", self.D0 if D0 is None else D0)

    def shifted(self, D0):
        return OneLoop(self.m2, self.pairs, f"{self.label}/D{D0}", D0)

    def recurrence_b(self):
        """b = S^-1 (1,...,1) exactly (Fractions) and B = sum b."""
        N = self.N
        M = [row[:] + [Fraction(1)] for row in self.S]
        for c in range(N):
            p = next(r for r in range(c, N) if M[r][c] != 0)
            M[c], M[p] = M[p], M[c]
            for r in range(N):
                if r != c and M[r][c] != 0:
                    f = M[r][c] / M[c][c]
                    M[r] = [x - f * y for x, y in zip(M[r], M[c])]
        b = [M[i][N] / M[i][i] for i in range(N)]
        return b, sum(b)

    def describe(self):
        return [{"primary": s["primary"], "alpha": s["alpha"], "beta": s["beta"], "nF": len(s["F"]), "nU": len(s["U"])}
                for s in self.sectors]

    # ---- integrand pieces at real points t (d, n) of one sector, with the variables in `zero` set to 0
    def _pieces(self, sec, t, lam):
        d = self.d
        Fp, Up = sec["Fp"], sec["Up"]
        pw = Fp._powers(t)
        g = Fp.grad(t, pw)
        H = Fp.hess(t, pw)
        n = t.shape[1]
        z = np.empty((d, n), dtype=complex)
        r = np.empty((d, n), dtype=complex)
        M = np.zeros((n, d, d), dtype=complex)
        lamv = np.broadcast_to(np.asarray(lam, float), (d,)) if d else []
        for k in range(d):
            z[k] = t[k] - 1j * lamv[k] * t[k] * (1 - t[k]) * g[k]
            r[k] = 1 - 1j * lamv[k] * (1 - t[k]) * g[k]
            for j in range(d):
                M[:, k, j] = (1.0 if k == j else 0.0) - 1j * lamv[k] * (
                    ((1 - 2 * t[k]) * g[k] if k == j else 0.0) + t[k] * (1 - t[k]) * H[k][j])
        detJ = np.linalg.det(M) if d > 0 else np.ones(n, complex)
        Fz = Fp.value(z)
        Uz = Up.value(z)
        lF, worst = safe_logF(Fz)
        lU = np.log(Uz)
        return z, r, detJ, Fz, Uz, lF, lU, worst

    def sector_integral(self, sec, t, w, lam, mode="expand", K=4, eps_points=None):
        """Laurent pieces of one sector. Returns dict {pole_order a: series J (array K+1)} meaning
        sum_a eps^(-a) * prod(1/beta) * sum_n J[n] eps^n, already combined (coefficient array from eps^-P)."""
        d = self.d
        alpha, beta = sec["alpha"], sec["beta"]
        Ksing = [k for k in range(d) if alpha[k] == -1]
        res = {}
        diag = {"max_positive_arg": 0.0, "min_reU": np.inf, "min_absF": np.inf}
        for A_size in range(len(Ksing) + 1):
            for A in itertools.combinations(Ksing, A_size):
                rest = [k for k in Ksing if k not in A]
                nmax = K + len(A)
                acc = np.zeros(nmax + 1, complex) if mode == "expand" else np.zeros(len(eps_points), complex)
                for B_size in range(len(rest) + 1):
                    for B in itertools.combinations(rest, B_size):
                        tz = t.copy()
                        for k in A + B:
                            tz[k] = 0.0
                        z, r, detJ, Fz, Uz, lF, lU, worst = self._pieces(sec, tz, lam)
                        diag["max_positive_arg"] = max(diag["max_positive_arg"], worst)
                        diag["min_reU"] = min(diag["min_reU"], float(np.min(Uz.real)))
                        diag["min_absF"] = min(diag["min_absF"], float(np.min(np.abs(Fz))))
                        G0 = detJ * Uz ** self.eU[0] * Fz ** self.eF[0]
                        L = self.eU[1] * lU + self.eF[1] * lF
                        for k in range(d):
                            G0 = G0 * r[k] ** alpha[k]
                            L = L + beta[k] * np.log(r[k])
                            if alpha[k] != -1:
                                if alpha[k]:
                                    G0 = G0 * tz[k] ** alpha[k]
                                if beta[k]:
                                    with np.errstate(divide="ignore", invalid="ignore"):
                                        L = L + beta[k] * np.where(tz[k] > 0, np.log(np.where(tz[k] > 0, tz[k], 1.0)), 0.0)
                        # the plus-distribution factors for the remaining singular variables (true t)
                        for k in rest:
                            G0 = G0 / t[k]
                            L = L + beta[k] * np.log(t[k])
                        sign = (-1) ** len(B)
                        if mode == "expand":
                            Ln = np.ones_like(L)
                            for nn in range(nmax + 1):
                                acc[nn] += sign * np.sum(w * G0 * Ln) / math.factorial(nn)
                                Ln = Ln * L
                        else:
                            for q, e in enumerate(eps_points):
                                acc[q] += sign * np.sum(w * G0 * np.exp(e * L))
                fac = 1.0
                for k in A:
                    fac /= beta[k]
                res[A] = (len(A), fac, acc)
        return res, diag

    def grid(self, kind, n):
        t1, w1 = rule_1d(kind, n)
        mesh = np.meshgrid(*([t1] * self.d), indexing="ij")
        wm = np.meshgrid(*([w1] * self.d), indexing="ij")
        t = np.array([m.ravel() for m in mesh])
        w = np.prod(np.array([x.ravel() for x in wm]), axis=0)
        return t, w

    def laurent(self, kind="gl", n=32, lam=0.5, mode="expand", radius=0.25, npts_circle=16, chunk=200000,
                lam_scale=True):
        """Coefficients of eps^-2..eps^2 (dict power -> complex) of I_N."""
        K = 4
        P = 2
        t_all, w_all = self.grid(kind, n)
        total = {p: 0j for p in range(-P, 3)}
        diags = []
        eps_points = radius * np.exp(2j * math.pi * (np.arange(npts_circle) + 0.5) / npts_circle) if mode == "circle" else None
        circ_total = np.zeros(npts_circle, complex) if mode == "circle" else None
        for sec in self.sectors:
            # lambda scaled per sector by |dF/dt| on a coarse sample and validated (choose_lambda)
            lam_s, _ = self.choose_lambda(sec, lam, lam_scale)
            sec_acc = None
            for c0 in range(0, t_all.shape[1], chunk):
                t, w = t_all[:, c0:c0 + chunk], w_all[c0:c0 + chunk]
                res, diag = self.sector_integral(sec, t, w, lam_s, mode, K, eps_points)
                diags.append(diag)
                if sec_acc is None:
                    sec_acc = res
                else:
                    for A in res:
                        sec_acc[A] = (res[A][0], res[A][1], sec_acc[A][2] + res[A][2])
            for A, (a, fac, acc) in sec_acc.items():
                if mode == "expand":
                    for nn in range(len(acc)):
                        p = nn - a
                        if -P <= p <= 2:
                            total[p] += fac * acc[nn]
                else:
                    circ_total += fac * acc * eps_points ** (-a)
        if mode == "circle":
            # finite-eps sector sum at the circle points; poles up to eps^-2 times Gamma(N-2+eps)
            vals = circ_total * gamma_at(self.ga, eps_points) * (-1) ** self.N
            # Laurent coefficients c_p = (1/M) sum f(e) e^-p  (trapezoid on the circle)
            out = {p: complex(np.mean(vals * eps_points ** (-p))) for p in range(-P, 3)}
            return out, diags
        g = gamma_series(self.ga, K + P)
        out = {}
        for p in range(-P, 3):
            out[p] = (-1) ** self.N * sum(g[k] * total.get(p - k, 0j) for k in range(0, p + P + 1))
        return out, diags


def chart_invariants(point):
    """[1, h, s, t13, t14, t23, t24] as exact fractions (binary64 chart)."""
    return [Fraction(1), Fraction(point["h"])] + [Fraction(c) for c in point["coordinates"]]


def master_from_definition(defn, point, label=""):
    inv = chart_invariants(point)
    m2 = [{"zero": Fraction(0), "top": Fraction(1)}[m] for m in defn["masses"]]
    N = len(m2)
    pairs = {}
    it = iter(defn["intervals"])
    for i in range(N):
        for j in range(i + 1, N):
            pairs[(i, j)] = sum(Fraction(c) * x for c, x in zip(next(it), inv))
    return OneLoop(m2, pairs, label)


# ------------------------------------------------------------------------- pointwise + adaptive cubature
P_LO, P_HI = -2, 2


def sector_values(self, sec, t, lam):
    """Raw (pre-Gamma) Laurent contributions eps^-2..eps^2 of one sector at the points t (d, n):
    complex array (5, n); integrate with any rule on [0,1]^d."""
    d = self.d
    alpha, beta = sec["alpha"], sec["beta"]
    Ksing = [k for k in range(d) if alpha[k] == -1]
    out = np.zeros((P_HI - P_LO + 1, t.shape[1]), complex)
    for A_size in range(len(Ksing) + 1):
        for A in itertools.combinations(Ksing, A_size):
            rest = [k for k in Ksing if k not in A]
            fac = 1.0
            for k in A:
                fac /= beta[k]
            nmax = P_HI + len(A)
            for B_size in range(len(rest) + 1):
                for B in itertools.combinations(rest, B_size):
                    tz = t.copy()
                    for k in A + B:
                        tz[k] = 0.0
                    z, r, detJ, Fz, Uz, lF, lU, worst = self._pieces(sec, tz, lam)
                    G0 = detJ * Uz ** self.eU[0] * Fz ** self.eF[0]
                    L = self.eU[1] * lU + self.eF[1] * lF
                    for k in range(d):
                        G0 = G0 * r[k] ** alpha[k]
                        L = L + beta[k] * np.log(r[k])
                        if alpha[k] != -1:
                            if alpha[k]:
                                G0 = G0 * tz[k] ** alpha[k]
                            if beta[k]:
                                pos = tz[k] > 0
                                L = L + beta[k] * np.where(pos, np.log(np.where(pos, tz[k], 1.0)), 0.0)
                    for k in rest:
                        G0 = G0 / t[k]
                        L = L + beta[k] * np.log(t[k])
                    sign = (-1) ** len(B) * fac
                    Ln = np.ones_like(L)
                    for nn in range(nmax + 1):
                        p = nn - len(A)
                        if p >= P_LO:
                            out[p - P_LO] += sign * G0 * Ln / math.factorial(nn)
                        Ln = Ln * L
    return out


OneLoop.sector_values = sector_values


DE_T = 3.0
SPLIT_FRACTION = 0.1   # at least this fraction of the boxes (largest errors first) is split per pass


def genz_malik(d):
    l2, l3, l4, l5 = math.sqrt(9 / 70), math.sqrt(9 / 10), math.sqrt(9 / 10), math.sqrt(9 / 19)
    pts, w7, w5 = [], [], []
    def add(p, a, b):
        pts.append(p); w7.append(a); w5.append(b)
    add([0.0] * d, (12824 - 9120 * d + 400 * d * d) / 19683, (729 - 950 * d + 50 * d * d) / 729)
    for i in range(d):
        for s in (1, -1):
            p = [0.0] * d; p[i] = s * l2; add(p, 980 / 6561, 245 / 486)
    for i in range(d):
        for s in (1, -1):
            p = [0.0] * d; p[i] = s * l3; add(p, (1820 - 400 * d) / 19683, (265 - 100 * d) / 1458)
    for i in range(d):
        for j in range(i + 1, d):
            for s1 in (1, -1):
                for s2 in (1, -1):
                    p = [0.0] * d; p[i] = s1 * l4; p[j] = s2 * l4; add(p, 200 / 19683, 25 / 729)
    for signs in itertools.product((1, -1), repeat=d):
        add([s * l5 for s in signs], 6859 / 19683 / 2 ** d, 0.0)
    return np.array(pts), np.array(w7), np.array(w5), l2, l3


def adaptive(f, d, tol_abs, max_evals=5_000_000, init_split=2, batch=4000, korobov_p=3):
    """Vectorised adaptive Genz-Malik cubature of the complex vector function f(t (d,n)) -> (m, n) over
    [0,1]^d (after a Korobov(p) end-point transform per axis).  Stops when the summed embedded error
    estimate max_component |Q7 - Q5| <= tol_abs or the budget is exhausted.  Returns (Q, err, evals, boxes)."""
    X, W7, W5, l2, l3 = genz_malik(d)
    npt = len(X)
    grid = np.array(list(itertools.product(*[range(init_split)] * d)), float)
    lo = grid / init_split
    hw = np.full_like(lo, 0.5 / init_split)
    done_Q = 0
    done_E = 0
    evals = 0
    active_Q = active_E = None

    def evaluate(lo, hw):
        c = lo + hw                                       # centres (nb, d)
        U = c[:, None, :] + hw[:, None, :] * X[None]      # (nb, npt, d)
        u = U.reshape(-1, d).T
        if korobov_p == "de":
            tau = DE_T * (2 * u - 1)
            y = math.pi * np.sinh(tau)
            t = 1.0 / (1.0 + np.exp(-y))
            jac = np.prod(2 * DE_T * math.pi * np.cosh(tau) * t * (1.0 / (1.0 + np.exp(y))), axis=0)
        elif korobov_p:
            t, dt = korobov(u, korobov_p)
            jac = np.prod(dt, axis=0)
        else:
            t, jac = u, np.ones(u.shape[1])
        vals = f(t) * jac                                 # (m, nb*npt)
        m = vals.shape[0]
        vals = vals.reshape(m, len(lo), npt)
        vol = np.prod(2 * hw, axis=1)
        Q7 = np.einsum("mbp,p->mb", vals, W7) * vol
        Q5 = np.einsum("mbp,p->mb", vals, W5) * vol
        err = np.max(np.abs(Q7 - Q5), axis=0)
        # split axis: largest fourth difference (sum over components)
        f0 = vals[:, :, 0]
        diffs = []
        for i in range(d):
            a = vals[:, :, 1 + 2 * i] + vals[:, :, 2 + 2 * i] - 2 * f0
            b = vals[:, :, 1 + 2 * d + 2 * i] + vals[:, :, 2 + 2 * d + 2 * i] - 2 * f0
            diffs.append(np.sum(np.abs(a - (l2 / l3) ** 2 * b), axis=0))
        axis = np.argmax(np.array(diffs), axis=0)
        return Q7, err, axis

    boxes_lo, boxes_hw = lo, hw
    Q, E, AX = [], [], []
    for s in range(0, len(boxes_lo), batch):
        q, e, ax = evaluate(boxes_lo[s:s + batch], boxes_hw[s:s + batch])
        Q.append(q); E.append(e); AX.append(ax)
    Q = np.concatenate(Q, axis=1); E = np.concatenate(E); AX = np.concatenate(AX)
    evals += len(boxes_lo) * npt
    finalQ = np.zeros(Q.shape[0], complex)
    finalE = 0.0
    while True:
        total_E = finalE + E.sum()
        if total_E <= tol_abs or evals >= max_evals or len(E) == 0:
            break
        # split the worst boxes: those holding the largest errors, up to `batch` at a time
        order = np.argsort(-E)
        cum = np.cumsum(E[order])
        need = total_E - 0.5 * tol_abs
        k = int(np.searchsorted(cum, min(need, cum[-1]) * 0.9)) + 1
        k = max(1, min(max(k, int(math.ceil(SPLIT_FRACTION * len(E)))), batch // 2, len(E)))
        pick = order[:k]
        keep = np.ones(len(E), bool); keep[pick] = False
        # boxes with negligible error are retired to save memory
        retire = keep & (E < 1e-6 * tol_abs / max(1, len(E)))
        finalQ += Q[:, retire].sum(axis=1); finalE += E[retire].sum()
        keep &= ~retire
        nlo, nhw = [], []
        for b in pick:
            ax = AX[b]
            h = boxes_hw[b].copy(); h[ax] *= 0.5
            l1 = boxes_lo[b].copy()
            l2_ = boxes_lo[b].copy(); l2_[ax] += h[ax] * 2
            nlo += [l1, l2_]; nhw += [h, h]
        nlo, nhw = np.array(nlo), np.array(nhw)
        q, e, ax = evaluate(nlo, nhw)
        evals += len(nlo) * npt
        boxes_lo = np.concatenate([boxes_lo[keep], nlo]); boxes_hw = np.concatenate([boxes_hw[keep], nhw])
        Q = np.concatenate([Q[:, keep], q], axis=1); E = np.concatenate([E[keep], e]); AX = np.concatenate([AX[keep], ax])
    return finalQ + Q.sum(axis=1), finalE + E.sum(), evals, len(E)


def laurent_adaptive(self, lam=1.0, tol_abs=1e-9, max_evals=4_000_000, korobov_p="de", init_split=2, lam_scale=True):
    """Coefficients eps^-2..eps^2 with adaptive Genz-Malik cubature per sector; returns (dict, info)."""
    raw = np.zeros(P_HI - P_LO + 1, complex)
    info = []
    ntot = 0
    for si, sec in enumerate(self.sectors):
        lam_s, halvings = self.choose_lambda(sec, lam, lam_scale)
        f = lambda t, sec=sec, lam_s=lam_s: self.sector_values(sec, t, lam_s)
        Q, E, ev, nb = adaptive(f, self.d, tol_abs / len(self.sectors), max_evals, init_split, korobov_p=korobov_p)
        raw += Q
        ntot += ev
        info.append({"sector": si, "alpha": sec["alpha"], "beta": sec["beta"], "err": float(E), "evals": int(ev), "boxes": int(nb),
                     "lam": np.atleast_1d(lam_s).tolist(), "lambda_halvings": halvings})
        import sys as _s, time as _t
        print(f"[{_t.strftime('%H:%M:%S')}] {self.label} sector {si}/{len(self.sectors)} err {E:.1e} evals {ev}", file=_s.stderr, flush=True)
    g = gamma_series(self.ga, P_HI - P_LO)
    out = {}
    for p in range(P_LO, P_HI + 1):
        out[p] = complex((-1) ** self.N * sum(g[k] * raw[p - k - P_LO] for k in range(0, p - P_LO + 1)))
    return out, {"sectors": info, "evals": ntot, "err_sum": sum(i["err"] for i in info)}


OneLoop.laurent_adaptive = laurent_adaptive


def choose_lambda(self, sec, lam, lam_scale=True, n_check=10):
    """Deformation parameter(s) of one sector.  lam_scale True: lam / max(1, max|grad F|) (one value);
    'pervar': lam / max(1, max|dF/dt_k|) per variable.  The choice is then validated on a fixed grid
    (Gauss-Legendre n_check^d plus the end-point layers): Im F(z) must be <= 1e-12 |F(z)| everywhere (the -i0
    sheet; F is not quadratic after iterated decomposition, so this is checked, not assumed); otherwise all
    lam are halved (at most 8 times)."""
    ts, _ = self.grid("gl1", 6)
    g = sec["Fp"].grad(ts)
    if lam_scale == "pervar":
        lam_s = np.array([lam / max(1.0, float(np.max(np.abs(x)))) for x in g])
    elif lam_scale:
        lam_s = lam / max(1.0, max(float(np.max(np.abs(x))) for x in g))
    else:
        lam_s = lam
    u, _ = np.polynomial.legendre.leggauss(n_check)
    u = np.concatenate([0.5 * (u + 1), [1e-6, 1e-3, 1 - 1e-3, 1 - 1e-6]])
    tc = np.array([m.ravel() for m in np.meshgrid(*([u] * self.d), indexing="ij")])
    for halvings in range(9):
        z, r, detJ, Fz, Uz, lF, lU, worst = self._pieces(sec, tc, lam_s)
        if np.all(Fz.imag <= 1e-12 * np.abs(Fz)) and np.all(Uz.real > 0):
            return lam_s, halvings
        lam_s = lam_s * 0.5
    raise RuntimeError("no valid contour deformation found")


OneLoop.choose_lambda = choose_lambda


# ------------------------------------------------------------- finite-eps (circle) representation, adaptive
def sector_terms(self, sec, t, lam):
    """Yield (|A|, coefficient, G0, L) of the nested subtraction: the sector integrand at finite eps is
    sum coefficient * eps^-|A| * G0 * exp(eps L)."""
    d = self.d
    alpha, beta = sec["alpha"], sec["beta"]
    Ksing = [k for k in range(d) if alpha[k] == -1]
    for A_size in range(len(Ksing) + 1):
        for A in itertools.combinations(Ksing, A_size):
            rest = [k for k in Ksing if k not in A]
            fac = 1.0
            for k in A:
                fac /= beta[k]
            for B_size in range(len(rest) + 1):
                for B in itertools.combinations(rest, B_size):
                    tz = t.copy()
                    for k in A + B:
                        tz[k] = 0.0
                    z, r, detJ, Fz, Uz, lF, lU, worst = self._pieces(sec, tz, lam)
                    G0 = detJ * Uz ** self.eU[0] * Fz ** self.eF[0]
                    L = self.eU[1] * lU + self.eF[1] * lF
                    for k in range(d):
                        G0 = G0 * r[k] ** alpha[k]
                        L = L + beta[k] * np.log(r[k])
                        if alpha[k] != -1:
                            if alpha[k]:
                                G0 = G0 * tz[k] ** alpha[k]
                            if beta[k]:
                                pos = tz[k] > 0
                                L = L + beta[k] * np.where(pos, np.log(np.where(pos, tz[k], 1.0)), 0.0)
                    for k in rest:
                        G0 = G0 / t[k]
                        L = L + beta[k] * np.log(t[k])
                    yield len(A), (-1) ** len(B) * fac, G0, L


OneLoop.sector_terms = sector_terms


def laurent_adaptive_circle(self, lam=2.0, radius=0.15, M=24, tol_abs=1e-9, max_evals=1_000_000, lam_scale=True):
    """Finite complex eps on |eps| = radius (M points, offset by half a step); every sector integrated at all
    M points simultaneously with the adaptive Genz-Malik/DE cubature; Laurent coefficients by trapezoidal DFT
    after multiplying by (-1)^N Gamma(N-2+eps) evaluated exactly (gamma_at).  Shares the sector polynomials
    and contour with the expanded form, but not the eps expansion, the plus-distribution series or the
    Gamma-series bookkeeping."""
    eps = radius * np.exp(2j * math.pi * (np.arange(M) + 0.5) / M)
    tot = np.zeros(M, complex)
    info = []
    ntot = 0
    for si, sec in enumerate(self.sectors):
        lam_s, halvings = self.choose_lambda(sec, lam, lam_scale)

        def f(t, sec=sec, lam_s=lam_s):
            out = np.zeros((M, t.shape[1]), complex)
            for a, c, G0, L in self.sector_terms(sec, t, lam_s):
                out += (c * eps[:, None] ** (-a)) * G0[None, :] * np.exp(eps[:, None] * L[None, :])
            return out
        # the tolerance applies to eps^-2 r^-2 scaled values; rescale so the eps^2 coefficient meets tol_abs
        Q, E, ev, nb = adaptive(f, self.d, tol_abs * radius ** 2 / len(self.sectors), max_evals, 2, korobov_p="de")
        tot += Q
        ntot += ev
        info.append({"sector": si, "err": float(E), "evals": int(ev), "boxes": int(nb), "lam": np.atleast_1d(lam_s).tolist(),
                     "lambda_halvings": halvings})
        import sys as _s, time as _t
        print(f"[{_t.strftime('%H:%M:%S')}] {self.label} circle sector {si}/{len(self.sectors)} err {E:.1e} evals {ev}", file=_s.stderr, flush=True)
    vals = tot * gamma_at(self.ga, eps) * (-1) ** self.N
    out = {p: complex(np.mean(vals * eps ** (-p))) for p in range(P_LO, P_HI + 1)}
    return out, {"sectors": info, "evals": ntot, "radius": radius, "M": M}


OneLoop.laurent_adaptive_circle = laurent_adaptive_circle
