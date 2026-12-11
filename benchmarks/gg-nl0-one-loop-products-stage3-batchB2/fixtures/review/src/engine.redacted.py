# redacted copy (sha256 of the original: 651ba576ef48870c4e044ed66b152a65e39393478938eff3c3487ddfe3aec1d8); redaction rule: a campaign directory prefix (the campaign's checks directory followed by one directory name) -> '<private directory>/'; the campaign's checks directory itself -> removed | a path under a private file-system root -> '<private path>' | the name of any directory of the campaign's private checks tree (a worker directory), with any path continuation -> '<private directory>' | a quota-receipt file name -> '<quota receipt>' | the account name after the model name, and any other account name -> removed | the producer's two-letter account label -> 'producer', also inside notation (u_<label> -> u_producer, |<reviewer label>-<producer label>| -> |reviewer-producer|; possessive -> "producer's"); the reviewer's -> 'reviewer'; any other two-letter account label -> 'another account' | the at-sign -> ' at '
"""Reviewer's own one-loop engine: HV tensor numerators by explicit D = 4+2j Clifford algebra,
symmetric D-dim integration of the shifted numerator, Feynman parameters, analytic Gamma-function
eps expansion, numerical simplex integration with a variance-type contour deformation.
Measure: d^Dk/(i pi^{D/2}) (no mu^{2 eps}; units m_t = 1, mu = m_t => factor 1).
I(eps) = sum_j (-1)^{n+j} Gamma(n-j-D/2) int_simplex Qt_j(x) (Delta - i0)^{D/2+j-n}."""
import itertools, numpy as np, mpmath as mp
from alg import *

DS = (4, 6, 8, 10)

def monos(nvar, deg):
    out = []
    for d in range(deg + 1):
        for c in itertools.combinations_with_replacement(range(nvar), d):
            e = [0] * nvar
            for i in c: e[i] += 1
            out.append(tuple(e))
    return out

def evalmonos(ms, X):
    """X: (N, nvar) array -> (N, len(ms))"""
    N, nv = X.shape; maxd = max(max(m) for m in ms) if ms else 0
    pw = [np.ones((N, nv), dtype=X.dtype)]
    for d in range(maxd): pw.append(pw[-1] * X)
    out = np.empty((N, len(ms)), dtype=complex)
    for i, m in enumerate(ms):
        v = np.ones(N, dtype=complex)
        for a, e in enumerate(m):
            if e: v = v * pw[e][:, a]
        out[:, i] = v
    return out

class Numerator:
    """numer(k, D) -> complex, k a length-D complex vector (4-dim part + hat part along axis 4).
    Fitted as a polynomial in (k0..k3, mu^2) of total degree <= R (mu^2 counts 2)."""
    def __init__(self, numer, R, Ds=DS, seed=1, scale=1.0):
        self.R = R; self.Ds = Ds; rng = np.random.default_rng(seed)
        self.mk = [m for m in monos(5, R) if (m[4] % 2 == 0 and sum(m) <= R)]   # mu appears in even powers
        self.coef = {}; self.resid = {}
        nm = len(self.mk); ns = 3 * nm
        for D in Ds:
            K4 = rng.uniform(-1, 1, (ns, 4)) * scale; MU = rng.uniform(0.2, 1.0, ns) * scale
            if D == 4: MU[:] = 0.0
            vals = []
            for i in range(ns):
                k = np.zeros(D, dtype=complex); k[:4] = K4[i]
                if D > 4: k[4] = MU[i]
                vals.append(np.atleast_1d(numer(k, D)))
            vals = np.array(vals)                     # (ns, m)
            self.m = vals.shape[1]
            mk = self.mk if D > 4 else [m for m in self.mk if m[4] == 0]
            A = evalmonos(mk, np.column_stack([K4, MU]))
            c, *_ = np.linalg.lstsq(A, vals, rcond=None)
            res = np.max(np.abs(A  at  c - vals)) / max(1e-300, np.max(np.abs(vals)))
            full = np.zeros((len(self.mk), self.m), dtype=complex)
            idx = {m: i for i, m in enumerate(self.mk)}
            for m, cc in zip(mk, c): full[idx[m]] = cc
            self.coef[D] = full; self.resid[D] = float(res)

    def qtilde(self, P):
        """P: (N,4) complex shift vectors (k = l - P). Returns {D: [Qt_0, Qt_1, Qt_2] arrays (N,)}."""
        g = [1, -1, -1, -1]; out = {}
        mP = -P
        for D in self.Ds:
            j = (D - 4) // 2; c = self.coef[D]
            q0 = np.zeros((self.m, len(P)), dtype=complex); box = np.zeros_like(q0); box2 = np.zeros_like(q0)
            # helper: value of d/dl derivatives at l=0 of prod (l_a - P_a)^{e_a}
            def term(e, der):
                v = np.ones(len(P), dtype=complex); f = 1.0
                for a in range(4):
                    ea, da = e[a], der[a]
                    if da > ea: return None, 0.0
                    for t in range(da): f *= (ea - t)
                    if ea - da: v = v * mP[:, a] ** (ea - da)
                return v, f
            for m, cc in zip(self.mk, c):
                if not np.any(cc): continue
                cc = cc[:, None]
                e4 = m[:4]; emu = m[4] // 2          # coefficient of mu^{2 emu}
                if emu == 0:
                    v, f = term(e4, (0, 0, 0, 0)); q0 += cc * v
                    for a in range(4):
                        d = [0]*4; d[a] = 2; v, f = term(e4, d)
                        if v is not None and f: box += cc * g[a] * f * v
                        d = [0]*4; d[a] = 4; v, f = term(e4, d)
                        if v is not None and f: box2 += cc * f * v
                        for b in range(4):
                            if b == a: continue
                            d = [0]*4; d[a] = 2; d[b] = 2; v, f = term(e4, d)
                            if v is not None and f: box2 += cc * g[a] * g[b] * f * v
                elif emu == 1:
                    v, f = term(e4, (0, 0, 0, 0)); box += cc * (-4 * j) * v
                    for a in range(4):
                        d = [0]*4; d[a] = 2; v, f = term(e4, d)
                        if v is not None and f: box2 += 2 * (-4 * j) * cc * g[a] * f * v
                elif emu == 2:
                    v, f = term(e4, (0, 0, 0, 0)); box2 += cc * 16 * j * (2 * j + 2) * v
            out[D] = [q0, box / 4, box2 / 32]
        return out

def dpoly_to_eps(vals_by_D, Ds=DS):
    """values at D=4,6,8,.. (arrays) -> coefficients of eps^0..eps^{len-1} with D = 4 - 2 eps (exact interpolation)."""
    xs = np.array([(4 - D) / 2.0 for D in Ds])                 # eps value for each D
    V = np.vander(xs, len(Ds), increasing=True)
    Vi = np.linalg.inv(V)
    stack = np.array([vals_by_D[D] for D in Ds])
    return np.tensordot(Vi, stack, axes=(1, 0))                 # [order, ...]

mp.mp.dps = 30
def gamma_series(a, omax, omin=-2):
    """Laurent coefficients of Gamma(a + eps), orders omin..omax (dict)."""
    r = mp.mpf('0.25'); N = 64; out = {}
    pts = [r * mp.expj(2 * mp.pi * k / N) for k in range(N)]
    vals = [mp.gamma(a + z) for z in pts]
    for o in range(omin, omax + 1):
        s = sum(v * mp.expj(-2 * mp.pi * k * o / N) for k, v in enumerate(vals)) / N / r ** o
        out[o] = complex(s) if abs(s) > 1e-28 else 0j
    return out

class Loop:
    """propagators D_i = (k + r_i)^2 - m2_i ; r_i 4-vectors (units m_t=1)."""
    def __init__(self, rs, m2s):
        self.r = np.array(rs, dtype=float); self.m2 = np.array(m2s, dtype=float); self.n = len(rs)
        gm = np.diag([1., -1, -1, -1])
        self.RR = self.r  at  gm  at  self.r.T                                   # r_i.r_j
        dg = np.diag(self.RR)
        self.Rij = dg[:, None] + dg[None, :] - 2 * self.RR                 # (r_i - r_j)^2
        self.H = -self.Rij                                                  # Hessian of the homogeneous form
        # cancellation-free form on sum x = 1: Delta = 1/2 sum_ij x_i x_j K_ij, K_ij = m_i^2 + m_j^2 - (r_i - r_j)^2,
        # with on-shell / massless entries snapped to exact zero (|K_ij| < 1e-11 max|R|)
        K = self.m2[:, None] + self.m2[None, :] - self.Rij
        K[np.abs(K) < 1e-11 * max(1.0, np.max(np.abs(self.Rij)))] = 0.0
        self.K = K
    def delta(self, X):
        return 0.5 * np.einsum('ni,ij,nj->n', X, self.K, X)
    def grad(self, X):
        return self.m2[None, :] - X  at  self.Rij

def simplex_rule(nfree, N, p=2):
    """points X (M, nfree+1) on the simplex (x_0 = 1 - sum) and weights, via stick breaking and
    Gauss-Legendre with sigmoid endpoint map u = t^p/(t^p+(1-t)^p) per cube direction."""
    t, w = np.polynomial.legendre.leggauss(N); t = (t + 1) / 2; w = w / 2
    u = t**p / (t**p + (1 - t)**p)
    du = p * (t * (1 - t))**(p - 1) / (t**p + (1 - t)**p)**2
    wu = w * du
    grids = np.meshgrid(*([u] * nfree), indexing='ij'); W = np.ones_like(grids[0])
    for wg in np.meshgrid(*([wu] * nfree), indexing='ij'): W = W * wg
    U = [g.ravel() for g in grids]; W = W.ravel()
    X = np.zeros((len(W), nfree + 1)); rest = np.ones(len(W))
    for a in range(nfree):
        X[:, a + 1] = rest * U[a]
        rest = rest * (1 - U[a])
    X[:, 0] = rest
    # Jacobian of stick breaking: prod_a (1-u_1)...(1-u_{a-1}) for coordinate a
    J = np.ones(len(W)); rest = np.ones(len(W))
    for a in range(nfree):
        J = J * rest; rest = rest * (1 - U[a])
    return X, W * J

def sector_rule(n, N, p=3):
    """Simplex points via primary sectors (x_l largest) and one level of sub-sectors (largest of the rest):
    x ~ (t with t_l = 1), t_k = lam, t_i = lam s_i; lam = u^p, s_i = v^p ... Gauss-Legendre in u, v.
    Homogeneous extension of degree -n: weight (sum t)^-n. Returns X (M, n) and W (M,)."""
    t, w = np.polynomial.legendre.leggauss(N); t = (t + 1) / 2; w = w / 2
    u = t ** p; wu = w * p * t ** (p - 1)
    Xs, Ws = [], []
    if n == 1: return np.ones((1, 1)), np.ones(1)
    for l in range(n):
        others = [i for i in range(n) if i != l]
        for k in others:
            rest = [i for i in others if i != k]
            grids = np.meshgrid(*([u] * (1 + len(rest))), indexing='ij'); wg = np.meshgrid(*([wu] * (1 + len(rest))), indexing='ij')
            lam = grids[0].ravel(); W = np.ones_like(lam)
            for a in wg: W = W * a.ravel()
            T = np.zeros((len(lam), n)); T[:, l] = 1.0; T[:, k] = lam
            for j, i in enumerate(rest): T[:, i] = lam * grids[1 + j].ravel()
            W = W * lam ** len(rest)
            S = T.sum(1); Xs.append(T / S[:, None]); Ws.append(W * S ** (-n))
    return np.vstack(Xs), np.concatenate(Ws)

def integrate(loop, num, omax, N=64, lam=0.5, p=2, order_free=None, chunk=200000, omin=-2, rule='simplex', auto_lam=False):
    """returns dict order -> complex for I(eps) (measure d^Dk/(i pi^{D/2}), mu = m_t = 1)."""
    n = loop.n; nfree = n - 1
    if rule == 'sector': X, W = sector_rule(n, N, p)
    else: X, W = simplex_rule(nfree, N, p)
    if auto_lam:
        dmin = min(np.min(loop.delta(X[s:s + chunk])) for s in range(0, len(W), chunk))
        if dmin >= 0: lam = 0.0
    if order_free is not None:          # permute which parameter is x_0 (the dependent one)
        X = X[:, order_free]
    res = {o: np.zeros(num.m, dtype=complex) for o in range(omin, omax + 1)}
    gs = {j: gamma_series(n - j - 2, omax + 2, omin) for j in range(3)}
    gmax = max(np.max(np.abs(loop.grad(X[s:s + chunk]))) for s in range(0, len(W), chunk))
    scale = lam / max(1e-300, gmax)          # ONE deformation scale for the whole domain (continuous contour)
    for s in range(0, len(W), chunk):
        Xc = X[s:s + chunk]; Wc = W[s:s + chunk]
        g = loop.grad(Xc); xg = np.sum(Xc * g, axis=1)
        v = Xc * (g - xg[:, None])
        Z = Xc - 1j * scale * v
        # Jacobian: free coordinates are x_1..x_{n-1}; x_0 = 1 - sum
        H = loop.H
        Hx = Xc  at  H                                              # (N, n): sum_i x_i H_ik
        # dv_a/dx_k
        dv = np.einsum('ak,na->nak', np.eye(n), g - xg[:, None]) + Xc[:, :, None] * (H[None, :, :] - g[:, None, :] - Hx[:, None, :])
        Jred = np.eye(nfree)[None] - 1j * scale * (dv[:, 1:, 1:] - dv[:, 1:, 0:1])
        jac = np.linalg.det(Jred) if nfree > 0 else np.ones(len(Wc))
        dlt = loop.delta(Z)
        assert np.max(dlt.imag) <= 1e-12 * max(1.0, np.max(np.abs(dlt))), 'Im Delta > 0'
        dlt = dlt.real + 1j * np.where(dlt.imag >= 0, -0.0, dlt.imag)     # Delta - i0 on the cut
        L = np.log(dlt)
        P = Z  at  loop.r                                            # (N,4) complex
        Q = num.qtilde(P)
        Qe = [dpoly_to_eps({D: Q[D][j] for D in num.Ds}, num.Ds) for j in range(3)]   # [order_D, N]
        for j in range(3):
            a = n - j - 2
            base = Wc * jac * (-1) ** (n + j) * dlt ** (-a)
            # series in eps: Gamma(a+eps) * Qt_j(eps) * exp(-eps L)
            for o in range(omin, omax + 1):
                acc = np.zeros((num.m, len(Wc)), dtype=complex)
                for og, gv in gs[j].items():
                    if gv == 0: continue
                    for oq in range(Qe[j].shape[0]):
                        ol = o - og - oq
                        if ol < 0: continue
                        acc += gv * Qe[j][oq] * (-L) ** ol / mp.factorial(ol).__float__()
                res[o] += np.sum(base * acc, axis=-1)
    return res

def integrate_poly(loop, num, omax, N=64, lam=8.0, p=5, chunk=200000, omin=-2, rule='sector', auto_lam=True, seed=7):
    """Same integral as integrate(), but the shifted numerator Qt_j(P(Z)), P = Z  at  r, is first fitted exactly as a
    polynomial in the free Feynman parameters (Z_1..Z_{n-1}, Z_0 = 1 - sum) of degree <= rank; the quadrature then only
    computes scalar moments  S[j, alpha, l] = sum w jac (-1)^{n+j} Delta^{-a} Z^alpha (-L)^l / l!."""
    n = loop.n; nfree = n - 1
    X, W = sector_rule(n, N, p) if rule == 'sector' else simplex_rule(nfree, N, p)
    if auto_lam:
        dmin = min(np.min(loop.delta(X[s:s + chunk])) for s in range(0, len(W), chunk))
        if dmin >= 0: lam = 0.0
    R = num.R
    ms = monos(nfree, R)
    # ---- polynomial fit of Qt_j in free parameters (complex sample points)
    rng = np.random.default_rng(seed); M = 3 * len(ms) + 5
    Zf = rng.uniform(-1, 1, (M, nfree)) + 1j * rng.uniform(-1, 1, (M, nfree))
    Zs = np.column_stack([1 - Zf.sum(1), Zf]) if nfree else np.ones((M, 1), dtype=complex)
    Q = num.qtilde(Zs  at  loop.r)
    A = evalmonos(ms, Zf) if nfree else np.ones((M, 1), dtype=complex)
    C = {}; fitres = 0.0
    for j in range(3):
        Qe = dpoly_to_eps({D: Q[D][j] for D in num.Ds}, num.Ds)        # [oq, m, M]
        for oq in range(Qe.shape[0]):
            c, *_ = np.linalg.lstsq(A, Qe[oq].T, rcond=None)          # [mono, m]
            sc = max(1e-300, np.max(np.abs(Qe)))
            fitres = max(fitres, float(np.max(np.abs(A  at  c - Qe[oq].T)) / sc) if sc > 1e-300 else 0.0)
            C[(j, oq)] = c
    noq = Qe.shape[0]
    lmax = omax - omin + 4
    gs = {j: gamma_series(n - j - 2, omax + 2, omin) for j in range(3)}
    S = np.zeros((3, len(ms), lmax + 1), dtype=complex)
    gmax = max(np.max(np.abs(loop.grad(X[s:s + chunk]))) for s in range(0, len(W), chunk))
    scale = lam / max(1e-300, gmax)
    H = loop.H
    for s in range(0, len(W), chunk):
        Xc = X[s:s + chunk]; Wc = W[s:s + chunk]
        g = loop.grad(Xc); xg = np.sum(Xc * g, axis=1)
        v = Xc * (g - xg[:, None]); Z = Xc - 1j * scale * v
        if scale:
            Hx = Xc  at  H
            dv = np.einsum('ak,na->nak', np.eye(n), g - xg[:, None]) + Xc[:, :, None] * (H[None, :, :] - g[:, None, :] - Hx[:, None, :])
            Jred = np.eye(nfree)[None] - 1j * scale * (dv[:, 1:, 1:] - dv[:, 1:, 0:1])
            jac = np.linalg.det(Jred) if nfree > 0 else np.ones(len(Wc))
        else: jac = np.ones(len(Wc))
        dlt = loop.delta(Z)
        assert np.max(dlt.imag) <= 1e-12 * max(1.0, np.max(np.abs(dlt))), 'Im Delta > 0'
        dlt = dlt.real + 1j * np.where(dlt.imag >= 0, -0.0, dlt.imag)
        L = np.log(dlt)
        Am = evalmonos(ms, Z[:, 1:]) if nfree else np.ones((len(Wc), 1), dtype=complex)   # [pts, mono]
        Lp = [np.ones_like(L)]
        for l in range(1, lmax + 1): Lp.append(Lp[-1] * (-L) / l)
        for j in range(3):
            a = n - j - 2
            base = Wc * jac * (-1) ** (n + j) * dlt ** (-a)
            for l in range(lmax + 1):
                S[j, :, l] += (base * Lp[l])  at  Am
    res = {o: np.zeros(num.m, dtype=complex) for o in range(omin, omax + 1)}
    for j in range(3):
        for oq in range(noq):
            c = C[(j, oq)]
            if not np.any(c): continue
            for og, gv in gs[j].items():
                if gv == 0: continue
                for o in range(omin, omax + 1):
                    l = o - og - oq
                    if 0 <= l <= lmax: res[o] += gv * (S[j, :, l]  at  c)
    integrate_poly.last_fit_residual = fitres
    return res

def integrate_ir3(loop, num, omax, N=128, lam=8.0, p=5, omin=-2, s0=1e-5, seed=7):
    """Triangles (n = 3) with a possible collinear endpoint: sector blocks (l largest, k next) with t_l = 1,
    t_k = lam_, t_i = lam_ s. Where Delta vanishes identically at s = 0, Delta = s Dt and
    int ds s^(-1-eps) G(s) = int ds s^(-1-eps) [G(s) - G(0)] - G(0)/eps  (G(0) by quadratic extrapolation).
    Returns (res, info)."""
    n = loop.n; assert n == 3
    R = loop.Rij.copy(); R[np.abs(R) < 1e-12 * np.max(np.abs(R))] = 0.0; loop.Rij = R; loop.H = -R
    t, w = np.polynomial.legendre.leggauss(N); t = (t + 1) / 2; w = w / 2
    uu = t ** p; wu = w * p * t ** (p - 1)
    ms = monos(2, num.R)
    rng = np.random.default_rng(seed); M = 3 * len(ms) + 5
    Zf = rng.uniform(-1, 1, (M, 2)) + 1j * rng.uniform(-1, 1, (M, 2))
    Q = num.qtilde(np.column_stack([1 - Zf.sum(1), Zf])  at  loop.r)
    A = evalmonos(ms, Zf); C = {}
    for j in range(3):
        Qe = dpoly_to_eps({D: Q[D][j] for D in num.Ds}, num.Ds)
        for oq in range(Qe.shape[0]):
            C[(j, oq)] = np.linalg.lstsq(A, Qe[oq].T, rcond=None)[0]
    noq = Qe.shape[0]; lmax = omax - omin + 4
    gs = {j: gamma_series(n - j - 2, omax + 3, omin - 1) for j in range(3)}
    blocks = [(l, k, [i for i in range(3) if i not in (l, k)][0]) for l in range(3) for k in range(3) if k != l]
    def X_of(l, k, i, la, s):
        T = np.zeros((len(la), 3)); T[:, l] = 1; T[:, k] = la; T[:, i] = la * s
        S_ = T.sum(1); return T / S_[:, None], la * S_ ** (-3.0)
    LA, SS = [a.ravel() for a in np.meshgrid(uu, uu, indexing='ij')]
    WW = np.outer(wu, wu).ravel()
    gmax = max(np.max(np.abs(loop.grad(X_of(l, k, i, LA, SS)[0]))) for l, k, i in blocks)
    scale = lam / gmax
    if min(np.min(loop.delta(X_of(l, k, i, LA, SS)[0])) for l, k, i in blocks) >= 0: scale = 0.0
    H = loop.H
    def pointdata(l, k, i, la, s):
        X, w0 = X_of(l, k, i, la, s)
        g = loop.grad(X); xg = np.sum(X * g, axis=1); v = X * (g - xg[:, None]); Z = X - 1j * scale * v
        if scale:
            Hx = X  at  H
            dv = np.einsum('ak,na->nak', np.eye(3), g - xg[:, None]) + X[:, :, None] * (H[None] - g[:, None, :] - Hx[:, None, :])
            jac = np.linalg.det(np.eye(2)[None] - 1j * scale * (dv[:, 1:, 1:] - dv[:, 1:, 0:1]))
        else: jac = np.ones(len(la))
        dlt = loop.delta(Z)
        assert np.max(dlt.imag) <= 1e-12 * max(1.0, np.max(np.abs(dlt)))
        return w0 * jac, Z, dlt
    S = np.zeros((3, len(ms), lmax + 2), dtype=complex)     # l index shifted by +1 (l = -1 allowed)
    info = {'singular_blocks': [], 'scale': scale}
    for (l, k, i) in blocks:
        # singular in s?  Delta(s = 0) == 0 identically (relative to its size at s = 1)
        test = rng.uniform(0.1, 0.9, 5)
        d0 = np.abs(loop.delta(X_of(l, k, i, test, np.zeros(5))[0])); d1 = np.abs(loop.delta(X_of(l, k, i, test, np.ones(5))[0]))
        sing = bool(np.max(d0) < 1e-13 * max(1e-300, np.max(d1)))
        # lam-direction order check (must be integrable with the lam^1 jacobian)
        dA = np.abs(loop.delta(X_of(l, k, i, np.full(5, 1e-4), test)[0])); dB = np.abs(loop.delta(X_of(l, k, i, np.full(5, 2e-4), test)[0]))
        qlam = float(np.max(np.log2(np.maximum(dB, 1e-300) / np.maximum(dA, 1e-300))))
        assert qlam < 1.5, ('lam-singular block', l, k, qlam)
        wt, Z, dlt = pointdata(l, k, i, LA, SS)
        Am = evalmonos(ms, Z[:, 1:])
        if sing:
            info['singular_blocks'].append([l, k, i])
            Dt = dlt / SS; Ls = -np.log(SS); Lt = -np.log(Dt.real + 1j * np.where(Dt.imag >= 0, -0.0, Dt.imag))
            # s -> 0 limits at each lam node (quadratic extrapolation)
            ex = []
            for c in (1, 2, 3):
                wt_, Z_, d_ = pointdata(l, k, i, uu, np.full(N, c * s0))
                Dt_ = d_ / (c * s0)
                ex.append((wt_, evalmonos(ms, Z_[:, 1:]), Dt_))
            def ext(f): return 3 * f(ex[0]) - 3 * f(ex[1]) + f(ex[2])
            for j in range(3):
                a = n - j - 2
                if a == 1:
                    base = WW * wt * (-1) ** (n + j) / Dt                 # times s^-1 s^-eps
                    for b in range(lmax + 1):
                        Gb = (base * Lt ** b / mp.factorial(b).__float__())[:, None] * Am        # [pts, mono]
                        G0 = ext(lambda e: ((e[0] * (-1) ** (n + j) / e[2]) * (-np.log(e[2].real + 1j * np.where(e[2].imag >= 0, -0.0, e[2].imag))) ** b / mp.factorial(b).__float__())[:, None] * e[1])   # [N lam nodes, mono]
                        # regular part: (Gb - G0 * w_lam w_s) / s, times (-ln s)^a / a!
                        G0pts = np.repeat(G0, N, axis=0) * WW[:, None]
                        diff = (Gb - G0pts) / SS[:, None]
                        for a_ in range(lmax + 1 - b):
                            S[j, :, b + a_ + 1] += np.sum(diff * (Ls ** a_ / mp.factorial(a_).__float__())[:, None], axis=0)
                        # counterterm: int_0^1 s^(-1-eps) ds = -1/eps, lam weights only
                        S[j, :, b - 1 + 1] += -np.sum(G0 * wu[:, None], axis=0)
                else:
                    base = WW * wt * (-1) ** (n + j) * dlt ** (-a)
                    Ltot = Ls + Lt
                    for lp in range(lmax + 1):
                        S[j, :, lp + 1] += (base * Ltot ** lp / mp.factorial(lp).__float__())  at  Am
        else:
            L = -np.log(dlt.real + 1j * np.where(dlt.imag >= 0, -0.0, dlt.imag))
            for j in range(3):
                a = n - j - 2; base = WW * wt * (-1) ** (n + j) * dlt ** (-a)
                for lp in range(lmax + 1):
                    S[j, :, lp + 1] += (base * L ** lp / mp.factorial(lp).__float__())  at  Am
    res = {o: np.zeros(num.m, dtype=complex) for o in range(omin, omax + 1)}
    for j in range(3):
        for oq in range(noq):
            c = C[(j, oq)]
            if not np.any(c): continue
            for og, gv in gs[j].items():
                if gv == 0: continue
                for o in range(omin, omax + 1):
                    lp = o - og - oq
                    if -1 <= lp <= lmax: res[o] += gv * (S[j, :, lp + 1]  at  c)
    return res, info

def integrate_coll(loop, num, omax, N=64, kappa=0.5, p=3, omin=-2, seed=7):
    """Triangle with two massless propagators g, g' meeting an on-shell massless leg ((r_g - r_g')^2 = 0) and one
    massive (m = 1) top propagator. Parametrisation: x_top = y, x_g = (1-y) u, x_g' = (1-y)(1-u); then
    Delta = y Dt, Dt = 1 - (1-y)(u a + (1-u) b), a = R_{g,top}, b = R_{g',top}. Deformation in u only:
    u -> u - i kappa u(1-u) dDt/du (exact Im Dt <= 0, Dt linear in u). Collinear endpoint y^(-1-eps) subtracted
    exactly at y = 0. Pieces split at the edge zeros y* (u = 0 or 1), with a Duffy map at each singular corner."""
    n = loop.n; assert n == 3
    m2 = loop.m2; it = int(np.argmax(m2)); ig = [i for i in range(3) if i != it]
    assert m2[it] == 1.0 and m2[ig[0]] == 0 and m2[ig[1]] == 0
    Rij = loop.Rij; assert abs(Rij[ig[0], ig[1]]) < 1e-9 * np.max(np.abs(Rij))
    a = Rij[ig[0], it]; b = Rij[ig[1], it]
    ms = monos(2, num.R)
    rng = np.random.default_rng(seed); M = 3 * len(ms) + 5
    Zf = rng.uniform(-1, 1, (M, 2)) + 1j * rng.uniform(-1, 1, (M, 2))
    Q = num.qtilde(np.column_stack([1 - Zf.sum(1), Zf])  at  loop.r)
    A = evalmonos(ms, Zf); C = {}
    for j in range(3):
        Qe = dpoly_to_eps({D: Q[D][j] for D in num.Ds}, num.Ds)
        for oq in range(Qe.shape[0]): C[(j, oq)] = np.linalg.lstsq(A, Qe[oq].T, rcond=None)[0]
    noq = Qe.shape[0]; lmax = omax - omin + 4
    gs = {j: gamma_series(n - j - 2, omax + 3, omin - 1) for j in range(3)}
    fact = [float(mp.factorial(k)) for k in range(lmax + 2)]
    def dt_of(y, uc): return 1 - (1 - y) * (uc * a + (1 - uc) * b)
    def deform(y, u):
        d = -(1 - y) * (a - b)                      # dDt/du
        uc = u - 1j * kappa * u * (1 - u) * d
        J = 1 - 1j * kappa * (1 - 2 * u) * d
        return uc, J
    def Zs(y, uc):
        Z = np.zeros((len(y), 3), dtype=complex); Z[:, it] = y; Z[:, ig[0]] = (1 - y) * uc; Z[:, ig[1]] = (1 - y) * (1 - uc)
        return Z
    t, w = np.polynomial.legendre.leggauss(N); t = (t + 1) / 2; w = w / 2
    tp = t ** p; wp = w * p * t ** (p - 1)
    # split points in y: zeros of Dt on the u = 0 and u = 1 edges
    ys = []
    for c, uedge in ((b, 0.0), (a, 1.0)):
        if c > 1: ys.append((1 - 1 / c, uedge))
    cuts = sorted(set([0.0, 1.0] + [y for y, _ in ys] + [0.5 * min(y for y, _ in ys)] if ys else [0.0, 1.0]))  # y*/2 keeps y = 0 away from Duffy pieces
    S = np.zeros((3, len(ms), lmax + 2), dtype=complex)
    def add_points(y, u, wt):
        """accumulate integrand at points (y, u) with weights wt (already includes dy du measure)"""
        uc, J = deform(u, u) if False else deform(y, u)
        Z = Zs(y, uc); Am = evalmonos(ms, Z[:, [1, 2]])
        Dt = dt_of(y, uc); assert np.max(Dt.imag) <= 1e-12 * max(1, np.max(np.abs(Dt)))
        Lt = -np.log(Dt.real + 1j * np.where(Dt.imag >= 0, -0.0, Dt.imag)); Ly = -np.log(y)
        meas = wt * (1 - y) * J
        # j = 0 (a = 1): y^(-1-eps) Dt^(-1-eps), subtract the y = 0 value at the same u
        uc0, J0 = deform(np.zeros_like(y), u); Z0 = Zs(np.zeros_like(y), uc0); Am0 = evalmonos(ms, Z0[:, [1, 2]])
        Dt0 = dt_of(0.0, uc0); Lt0 = -np.log(Dt0.real + 1j * np.where(Dt0.imag >= 0, -0.0, Dt0.imag))
        sgn = (-1) ** (n + 0)
        for bb in range(lmax + 1):
            G = (meas * sgn / Dt * Lt ** bb / fact[bb])[:, None] * Am
            G0 = (wt * 1.0 * J0 * sgn / Dt0 * Lt0 ** bb / fact[bb])[:, None] * Am0
            diff = (G - G0) / y[:, None]
            for aa in range(lmax + 1 - bb):
                S[0, :, bb + aa + 1] += np.sum(diff * (Ly ** aa / fact[aa])[:, None], axis=0)
        # j = 1, 2: regular, Delta = y Dt
        for j in (1, 2):
            aexp = n - j - 2
            base = meas * (-1) ** (n + j) * (y * Dt) ** (-aexp); Ltot = Ly + Lt
            for lp in range(lmax + 1):
                S[j, :, lp + 1] += (base * Ltot ** lp / fact[lp])  at  Am
    # counterterm of j = 0: int_0^1 y^(-1-eps) dy = -1/eps times int du G_b(0, u)  (u on [0,1], map clustering both ends)
    uu = np.concatenate([0.5 * tp, 1 - 0.5 * tp]); wu = np.concatenate([0.5 * wp, 0.5 * wp])
    uc0, J0 = deform(np.zeros_like(uu), uu); Z0 = Zs(np.zeros_like(uu), uc0); Am0 = evalmonos(ms, Z0[:, [1, 2]])
    Dt0 = dt_of(0.0, uc0); Lt0 = -np.log(Dt0.real + 1j * np.where(Dt0.imag >= 0, -0.0, Dt0.imag))
    for bb in range(lmax + 1):
        S[0, :, bb - 1 + 1] += -((wu * J0 * (-1) ** n / Dt0 * Lt0 ** bb / fact[bb])  at  Am0)
    # 2D pieces: y in [c0, c1], u in [0, 1/2] and [1/2, 1]; Duffy map at a singular corner (y*, u_edge)
    sing = set(ys)
    for c0, c1 in zip(cuts[:-1], cuts[1:]):
        for u0, u1 in ((0.0, 0.5), (0.5, 1.0)):
            corners = [(yc, ue) for yc, ue in sing if yc in (c0, c1) and ue in (u0, u1)]
            assert len(corners) <= 1
            if corners:
                yc, ue = corners[0]
                Ay = (c1 - c0); Bu = (u1 - u0)
                sy = 1 if yc == c0 else -1; su = 1 if ue == u0 else -1
                R_, Sg = [x.ravel() for x in np.meshgrid(tp, t, indexing='ij')]
                WR = np.outer(wp, w).ravel()
                for tri in (0, 1):
                    if tri == 0: dy, du = Ay * R_, Bu * R_ * Sg
                    else: dy, du = Ay * R_ * Sg, Bu * R_
                    y = yc + sy * dy; u = ue + su * du
                    add_points(y, u, WR * Ay * Bu * R_)
            else:
                # y endpoints: cluster at y = 0 (collinear) on the first piece; u clustered at the edges
                Ty, Uu = [x.ravel() for x in np.meshgrid(tp, tp, indexing='ij')]
                Wt = np.outer(wp, wp).ravel()
                y = c0 + (c1 - c0) * Ty
                u = (u0 + (u1 - u0) * Uu) if u0 == 0.0 else (u1 - (u1 - u0) * Uu)
                add_points(y, u, Wt * (c1 - c0) * (u1 - u0))
    res = {o: np.zeros(num.m, dtype=complex) for o in range(omin, omax + 1)}
    for j in range(3):
        for oq in range(noq):
            c = C[(j, oq)]
            if not np.any(c): continue
            for og, gv in gs[j].items():
                if gv == 0: continue
                for o in range(omin, omax + 1):
                    lp = o - og - oq
                    if -1 <= lp <= lmax: res[o] += gv * (S[j, :, lp + 1]  at  c)
    return res, {'a': float(a), 'b': float(b), 'y_cuts': cuts, 'singular_corners': sorted(sing)}
