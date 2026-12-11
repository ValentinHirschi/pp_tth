"""Route A kernel: one-loop integrals with arbitrary propagator powers nu_i = n_i + a_i eps (e.g. a light-bubble
dressed line at 1+eps or 2+eps), any numerator table, soft/collinear singularities and physical thresholds.

  I = sum_r (-1/2)^r Gamma(nu - r - D/2)/prod Gamma(nu_i) int dx delta(1 - sum x) prod x_i^{nu_i - 1}
        U^{nu - D - 2r} F^{D/2 - nu + r} N_r(w),   w = x/U,
  measure d^Dk/(i pi^{D/2}), D_i = -(k+q_i)^2 + m_i^2 - i0, U = sum x, F = sum_{i<j} x_i x_j (m_i^2+m_j^2-(q_i-q_j)^2)
  + sum x_i^2 m_i^2  (minus i0).

Steps: primary sectors (x_l = 1); iterated sector decomposition of F (minimal set S of variables whose vanishing
kills F, split |S| ways) until F = t^c * Ftilde with Ftilde(0) != 0; per sector the integrand is
prod t_j^{A_j + B_j eps} * H(t, eps).  Every direction with A_j = -1 is subtracted, the subtraction term
integrated analytically (1/(A_j + 1 + B_j eps)); A_j <= -2 or (A_j = -1, B_j = 0) raise.  Contour deformation
z_j = t_j - i lam t_j (1 - t_j) dFtilde/dt_j / S applied consistently to every occurrence of t (the monomials
contribute (z_j/t_j)^{e_j}, regular), with the exact Jacobian; Ftilde - i0 on undeformed boundary points.
All eps values share the same points and logarithms.
"""
import itertools, math
import numpy as np
import mpmath as mp


# ---------------- polynomials: dict exps(tuple) -> coef ----------------
def padd(a, b, f=1.0):
    out = dict(a)
    for k, v in b.items():
        out[k] = out.get(k, 0) + f * v
    return {k: v for k, v in out.items() if v != 0}


def pmul(a, b):
    out = {}
    for k1, v1 in a.items():
        for k2, v2 in b.items():
            k = tuple(x + y for x, y in zip(k1, k2))
            out[k] = out.get(k, 0) + v1 * v2
    return {k: v for k, v in out.items() if v != 0}


def pdiff(a, j):
    out = {}
    for k, v in a.items():
        if k[j]:
            kk = list(k); kk[j] -= 1
            out[tuple(kk)] = out.get(tuple(kk), 0) + v * k[j]
    return out


def mdot(a, b):
    return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]


def symanzik(props, tol=1e-9):
    """U, F as polynomials in x (n variables); coefficients below tol*max are set to exactly zero (on-shell
    conditions p^2 = 0, p4^2 = m^2 that binary64 momenta satisfy only to rounding).  Returns U, F, cleaned list."""
    n = len(props)
    F = {}
    for i in range(n):
        for j in range(i, n):
            e = [0] * n; e[i] += 1; e[j] += 1
            if i == j:
                c = props[i]['m'] ** 2
            else:
                d = props[i]['q'] - props[j]['q']
                c = props[i]['m'] ** 2 + props[j]['m'] ** 2 - mdot(d, d)
            F[tuple(e)] = c
    big = max(abs(v) for v in F.values())
    cleaned = {str(k): v for k, v in F.items() if v != 0 and abs(v) < tol * big}
    F = {k: v for k, v in F.items() if abs(v) >= tol * big}
    U = {tuple(1 if k == i else 0 for k in range(n)): 1.0 for i in range(n)}
    return U, F, cleaned


def primary(P, l, n):
    """substitute x_l = 1: drop exponent l."""
    out = {}
    for k, v in P.items():
        kk = tuple(x for i, x in enumerate(k) if i != l)
        out[kk] = out.get(kk, 0) + v
    return {k: v for k, v in out.items() if v != 0}


def _hitting_sets(P, nv):
    mons = [k for k in P]
    for size in range(1, nv + 1):
        for S in itertools.combinations(range(nv), size):
            if all(any(m[j] > 0 for j in S) for m in mons):
                yield S
        # only minimal size
    return


def decompose(P, nv, strategy='minimal', depth=0):
    """returns list of sectors: dict(T (nv x nv int: old var i = prod_j new_j^T[i][j]), J (jac exps), c (monomial
    exps factored from P), Pt (remaining polynomial with nonzero constant term))."""
    T0 = np.eye(nv, dtype=int)
    out = []

    def factor(P):
        c = [min(k[j] for k in P) for j in range(nv)]
        Pt = {tuple(x - y for x, y in zip(k, c)): v for k, v in P.items()}
        return c, Pt

    def rec(P, T, J, C, d):
        c, Pt = factor(P)
        C = [x + y for x, y in zip(C, c)]
        if tuple([0] * nv) in Pt:
            out.append(dict(T=T.copy(), J=list(J), c=list(C), Pt=Pt))
            return
        if d > 12:
            raise RuntimeError('sector decomposition does not terminate')
        sets = list(_hitting_sets(Pt, nv))
        if strategy == 'minimal':
            msize = min(len(s) for s in sets)
            S = [s for s in sets if len(s) == msize][0]
        else:   # 'last': the last minimal set in lexicographic order (route B uses a different choice)
            msize = min(len(s) for s in sets)
            S = [s for s in sets if len(s) == msize][-1]
        for k in S:
            others = [j for j in S if j != k]
            def tr(e):
                e = list(e)
                e[k] = e[k] + sum(e[j] for j in others)
                return e
            P2 = {}
            for e, v in Pt.items():
                P2[tuple(tr(e))] = P2.get(tuple(tr(e)), 0) + v
            T2 = T.copy()
            T2[:, k] = T[:, k] + sum(T[:, j] for j in others)
            J2 = tr(J); J2[k] += len(S) - 1
            C2 = tr(C)
            rec(P2, T2, J2, C2, d + 1)

    rec(P, T0, [0] * nv, [0] * nv, 0)
    return out


class Compiled:
    """fast evaluation of a polynomial dict on complex arrays (columns = variables)."""

    def __init__(self, P, nv):
        self.nv = nv
        self.E = np.array(list(P.keys()), dtype=int).reshape(-1, nv) if P else np.zeros((0, nv), int)
        self.C = np.array(list(P.values()), dtype=complex)
        self.maxe = self.E.max(axis=0) if len(self.E) else np.zeros(nv, int)

    def __call__(self, Z, pw=None):
        if pw is None:
            pw = powers(Z, self.maxe)
        out = 0
        for e, c in zip(self.E, self.C):
            term = c
            for j in range(self.nv):
                if e[j]:
                    term = term * pw[j][e[j]]
            out = out + term
        return out if not np.isscalar(out) else np.full(Z[0].shape, out, complex)


def powers(Z, maxe):
    pw = []
    for j, z in enumerate(Z):
        lst = [None, z]
        for k in range(2, int(maxe[j]) + 1 if j < len(maxe) else 2):
            lst.append(lst[-1] * z)
        pw.append(lst)
    return pw


def gl(n):
    x, w = np.polynomial.legendre.leggauss(n)
    return (x + 1) / 2, w / 2


def nodes(n, p):
    """Gauss-Legendre nodes on [0,1].  p > 0: t = u^p (clusters at 0).  p = 'q': quintic map
    t = 10u^3 - 15u^4 + 6u^5 (clusters at both ends).  p = ('qp', k): quintic map composed with u^k."""
    u, w = gl(n)
    if p == 'q':
        return 10 * u ** 3 - 15 * u ** 4 + 6 * u ** 5, w * 30 * u ** 2 * (1 - u) ** 2
    if isinstance(p, tuple):
        k = p[1]
        a = u ** k; wa = w * k * u ** (k - 1)
        return 10 * a ** 3 - 15 * a ** 4 + 6 * a ** 5, wa * 30 * a ** 2 * (1 - a) ** 2
    return u ** p, w * p * u ** (p - 1)


def clog(z):
    """principal log, with exact-real negative values taken on the -i0 side."""
    out = np.log(z.astype(complex))
    neg = (z.imag == 0) & (z.real < 0)
    if np.any(neg):
        out = np.where(neg, np.log(np.abs(z.real)) - 1j * np.pi, out)
    return out


def nu_value(nu, eps):
    return nu[0] + nu[1] * eps


class SectorIntegrator:
    def __init__(self, props, tables, strategy='minimal', tol=1e-9):
        self.props = props
        self.n = len(props)
        self.tables = tables
        U, F, self.cleaned = symanzik(props, tol)
        self.U, self.F = U, F
        nv = self.n - 1
        self.sectors = []
        for l in range(self.n):
            Fl = primary(F, l, self.n)
            if not Fl:
                continue
            for s in decompose(Fl, nv, strategy):
                s['l'] = l
                self.sectors.append(s)
        self.nint = sum(p['nu'][0] for p in props)
        self.aeps = sum(p['nu'][1] for p in props)

    def exponents(self, s, r):
        """A_j (int) and B_j (eps coefficient) of t_j in sector s for tensor rank r."""
        nv = self.n - 1
        idx = [i for i in range(self.n) if i != s['l']]
        A, B = [], []
        for j in range(nv):
            a = s['J'][j] + s['c'][j] * (2 - self.nint + r)
            b = -s['c'][j] * (1 + self.aeps)
            for ii, i in enumerate(idx):
                a += s['T'][ii][j] * (self.props[i]['nu'][0] - 1)
                b += s['T'][ii][j] * self.props[i]['nu'][1]
            A.append(a); B.append(b)
        return A, B

    def describe(self):
        out = []
        for s in self.sectors:
            d = dict(primary=s['l'], T=s['T'].tolist(), J=s['J'], c=s['c'], Ftilde_terms=len(s['Pt']))
            for r in self.tables:
                d['A_B_r%d' % r] = self.exponents(s, r)
            out.append(d)
        return out

    def singular_eps(self):
        """nearest |eps| where an integrated subtraction or a power t^(A+B eps) integral has a pole (1/(A+1+B eps))."""
        best = np.inf
        for s in self.sectors:
            for r in self.tables:
                A, B = self.exponents(s, r)
                for a, b in zip(A, B):
                    if b and a + 1 != 0:
                        best = min(best, abs((a + 1) / b))
        return best

    def integrate(self, eps_list, npts=24, pmap='q', lam=8.0, chunk=60000, return_diag=False, subtract=True,
                  conj_i0=False, drop_integrated=False):
        eps_list = np.asarray(eps_list, complex)
        n, nv = self.n, self.n - 1
        res = np.zeros(len(eps_list), complex)
        diag = dict(max_ImF_over_absF=-np.inf, min_absF=np.inf, npoints=0, sectors=len(self.sectors))
        # eps-dependent constants
        gam = {}
        for k, e in enumerate(eps_list):
            D = 4 - 2 * e
            nu = self.nint + self.aeps * e
            g0 = 1
            for p in self.props:
                g0 = g0 * mp.gamma(mp.mpc(nu_value(p['nu'], e)))
            for r in self.tables:
                gam[k, r] = complex((-0.5) ** r * mp.gamma(mp.mpc(nu - r - D / 2)) / g0)
        if isinstance(npts, int):
            npts = [npts] * nv
        grids = [nodes(npts[j], pmap) for j in range(nv)]
        Tg = np.meshgrid(*[g[0] for g in grids], indexing='ij')
        Wg = np.meshgrid(*[g[1] for g in grids], indexing='ij')
        tpts = np.array([t.ravel() for t in Tg])
        wpts = np.prod(np.array([w.ravel() for w in Wg]), axis=0)
        diag['npoints'] = int(tpts.shape[1]) * len(self.sectors)
        for s in self.sectors:
            idx = [i for i in range(n) if i != s['l']]
            Pt = s['Pt']
            scale = max(abs(v) for v in Pt.values())
            Fc = Compiled(Pt, nv)
            dF = [Compiled(pdiff(Pt, j), nv) for j in range(nv)]
            ddF = [[Compiled(pdiff(pdiff(Pt, j), k), nv) for k in range(nv)] for j in range(nv)]
            sign = 1.0 if conj_i0 else -1.0       # z = t + sign*i*lam*... ; causal: -i
            AB = {r: self.exponents(s, r) for r in self.tables}
            for r, (A, B) in AB.items():
                for a, b in zip(A, B):
                    if subtract and (a <= -2 or (a == -1 and b == 0)):
                        raise RuntimeError('unsupported exponent %s %s in sector %s' % (a, b, s))
            Sset = sorted({j for r in AB for j in range(nv) if AB[r][0][j] == -1})
            subsets = [W for k in range(len(Sset) + 1) for W in itertools.combinations(Sset, k)] if subtract else [()]
            for c0 in range(0, tpts.shape[1], chunk):
                tp = tpts[:, c0:c0 + chunk]
                wp = wpts[c0:c0 + chunk]
                logt = np.log(tp)
                acc = np.zeros(len(eps_list), complex)
                for W in subsets:
                    t = tp.copy()
                    for j in W:
                        t[j] = 0.0
                    tc = [t[j].astype(complex) for j in range(nv)]
                    pw = powers(tc, np.maximum(Fc.maxe, 2))
                    g = [d(tc) if len(d.E) else np.zeros(t.shape[1], complex) for d in dF]
                    gr = [gg.real / scale for gg in g]
                    z = [t[j] + sign * 1j * lam * t[j] * (1 - t[j]) * gr[j] for j in range(nv)]
                    # exact Jacobian det dz/dt
                    Jm = np.zeros((t.shape[1], nv, nv), complex)
                    for j in range(nv):
                        for k in range(nv):
                            h = ddF[j][k](tc).real / scale if len(ddF[j][k].E) else 0.0
                            Jm[:, j, k] = (1.0 if j == k else 0.0) + sign * 1j * lam * (
                                (1 - 2 * t[j]) * gr[j] * (1.0 if j == k else 0.0) + t[j] * (1 - t[j]) * h)
                    detJ = np.linalg.det(Jm) if nv > 1 else Jm[:, 0, 0]
                    # ratio z_j/t_j (regular): 1 + sign i lam (1-t_j) g_j
                    lratio = [clog(1 + sign * 1j * lam * (1 - t[j]) * gr[j]) for j in range(nv)]
                    Ft = Fc(z)
                    if conj_i0:
                        Ft = np.conj(np.conj(Ft))
                        lF = np.where((Ft.imag == 0) & (Ft.real < 0), np.log(np.abs(Ft.real)) + 1j * np.pi, np.log(Ft))
                    else:
                        lF = clog(Ft)
                    if not W:
                        diag['max_ImF_over_absF'] = max(diag['max_ImF_over_absF'], float(np.max(Ft.imag / np.abs(Ft))))
                        diag['min_absF'] = min(diag['min_absF'], float(np.min(np.abs(Ft)) / scale))
                    # x_i(z), U, w
                    x = [None] * n
                    x[s['l']] = np.ones(t.shape[1], complex)
                    for ii, i in enumerate(idx):
                        xi = np.ones(t.shape[1], complex)
                        for j in range(nv):
                            e = s['T'][ii][j]
                            if e:
                                xi = xi * z[j] ** e
                        x[i] = xi
                    U = sum(x)
                    lU = np.log(U)
                    w = [xi / U for xi in x]
                    for r, tab in self.tables.items():
                        A, B = AB[r]
                        # numerator coefficients per power of D
                        Ncoef = {}
                        for mono, arr in tab.items():
                            term = np.ones(t.shape[1], complex)
                            for wi, e in zip(w, mono):
                                if e:
                                    term = term * wi ** e
                            for p, c in enumerate(arr):
                                if c != 0:
                                    Ncoef[p] = Ncoef.get(p, 0) + c * term
                        for k, e in enumerate(eps_list):
                            D = 4 - 2 * e
                            nu = self.nint + self.aeps * e
                            Nv = sum(c * D ** p for p, c in Ncoef.items())
                            ex = (nu - D - 2 * r) * lU + (D / 2 - nu + r) * lF
                            cW = np.ones(t.shape[1], complex)
                            for j in range(nv):
                                ej = A[j] + B[j] * e
                                ex = ex + ej * lratio[j]
                                if j in W:
                                    integ = 0.0 if drop_integrated else 1.0 / (ej + 1)
                                    cW = cW * (integ - np.exp(ej * logt[j]))
                                else:
                                    cW = cW * np.exp(ej * logt[j])
                            if A and any(A[j] == -1 for j in Sset) and not subtract:
                                pass
                            acc[k] += gam[k, r] * np.sum(wp * cW * detJ * np.exp(ex) * Nv)
                res += acc
        return (res, diag) if return_diag else res


def circle(K, rho):
    return rho * np.exp(2j * np.pi * (np.arange(K) + 0.5) / K)


def laurent(eps_list, vals, nmin=-4, nmax=2):
    return {n: complex(np.mean(vals * eps_list ** (-n))) for n in range(nmin, nmax + 1)}
