#!/usr/bin/env python3
"""q qbar -> t tbar H: light-quark vacuum polarisation on the gluon exchanged along the top line.

Class: the C_F T_F n_l (Abelian, "top-line") coefficient of 2<M0|M2> in quark annihilation,
i.e. the eight native two-loop graphs in which a closed massless-quark bubble dresses a gluon whose
two ends both sit on the open top line (D128 D130 D131 D132 D144 D151 D156 D160), plus the matching
on-shell top mass / Yukawa / wave-function counterterms and the n_l part of the MS-bar coupling
counterterm.  The g*tt vertex and box graphs carry full colour (C_F - C_A/2); only their C_F part
belongs to this class, the -C_A/2 remainder is reported separately per graph.

Method (independent of the Rust/RustRed stack):
  * the massless bubble is integrated analytically, giving the gluon propagator power 1+eps,
  * the remaining one-loop integrals use Feynman parameters, primary sectors, a SecDec-type
    contour deformation and Gauss-Legendre quadrature, evaluated at complex eps on a circle;
    Laurent coefficients follow from the discrete Cauchy formula,
  * the soft corner of the two boxes is removed by the exact scalar soft triangle (analytic radial
    integral and a deformed one-dimensional angular integral),
  * Dirac traces use explicit Clifford representations in d=4,6,8 (checked at d=10) and are
    interpolated as polynomials in D (HV: four-dimensional external spinors and s-channel index).

Release copy (benchmarks/qqbar_topline_nl/tl_radial.py).  Vendored from the producer
checks/native-campaign/qqbar-double-virtual-topline/topline.py (sha256 63d4cdf1...e949fc); the physics
code is unchanged.  Numerical refinements, all switchable back to the producer settings:
  * LADDER: geometric breakpoints of the composite Gauss-Legendre rule.  The producer ladder stops at
    1e-4 / 1-1e-4, so the y^{c eps} endpoint behaviour of the dressed vertices converged only
    algebraically in q (two-loop Vg_B at 750 GeV: 1.2e-4 per eps point at q=6, 3e-5 at q=16).  The
    release ladder 10^-k, 1-10^-k (k <= depth, default 12) restores fast convergence.
    set_ladder(None) gives the producer ladder.
  * SE_GRID: nodes and end-clustering power of the one-variable self-energy rule (producer: 200, 2;
    release: 400, 3), which removes a 5e-9 relative self-energy error.
"""
import hashlib, itertools, json, math, os, sys, time
import tl_env  # noqa: F401  (mpmath locator, single-thread BLAS)
import numpy as np
import mpmath as mp

mp.mp.dps = 30
HERE = tl_env.HERE
ROOT = tl_env.ROOT

# ----------------------------------------------------------------------------- kinematics
MT = 173.3


def frac(s):
    a, b = s.split('/')
    return int(a) / int(b)


def point_from_chart(coords, mt=MT):
    """Port of PhaseSpacePoint::from_invariants (Orientation::Positive), GeV units."""
    h, s, t13, t14, t23, t24 = coords
    mh = mt * math.sqrt(h)
    rs = math.sqrt(s)

    def longitudinal(t1, t2):
        minus = (1 - t1) / rs
        plus = (1 - t2) / rs
        return (plus + minus) / 2, (plus - minus) / 2, plus * minus - 1

    et, zt, rt2 = longitudinal(t13, t23)
    eu, zu, ru2 = longitudinal(t14, t24)
    dot_tu = (h + 2 - s - t13 - t14 - t23 - t24) / 2
    tdot = et * eu - zt * zu - dot_tu
    rt, ru = math.sqrt(max(rt2, 0)), math.sqrt(max(ru2, 0))
    if rt >= ru:
        xu = tdot / rt
        xt, yt, yu = rt, 0.0, -math.sqrt(max(ru2 - xu * xu, 0))
    else:
        xt = tdot / ru
        yt, xu, yu = math.sqrt(max(rt2 - xt * xt, 0)), ru, 0.0
    beam = rs / 2
    P = np.array([[beam, 0, 0, beam], [beam, 0, 0, -beam], [et, xt, yt, zt], [eu, xu, yu, zu],
                  [rs - et - eu, -xt - xu, -yt - yu, -zt - zu]]) * mt
    return P, mt, mh


def mdot(a, b):
    return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]


# ----------------------------------------------------------------------------- Clifford algebra
def clifford(d):
    X = np.array([[0, 1], [1, 0]], complex)
    Y = np.array([[0, -1j], [1j, 0]], complex)
    Z = np.array([[1, 0], [0, -1]], complex)
    I = np.eye(2, dtype=complex)
    n = d // 2
    es = []
    for k in range(n):
        for P in (X, Y):
            ops = [Z] * k + [P] + [I] * (n - k - 1)
            m = ops[0]
            for o in ops[1:]:
                m = np.kron(m, o)
            es.append(m)
    g = [es[0]] + [1j * e for e in es[1:]]
    metric = np.array([1.0] + [-1.0] * (d - 1))
    for a in range(d):
        for b in range(d):
            ac = g[a] @ g[b] + g[b] @ g[a]
            assert np.allclose(ac, 2 * (metric[a] if a == b else 0) * np.eye(2 ** n))
    return g, metric


class Dirac:
    def __init__(self, d):
        self.d = d
        self.g, self.metric = clifford(d)
        self.dim = 2 ** (d // 2)
        self.one = np.eye(self.dim, dtype=complex)
        self.norm = 4.0 / self.dim

    def sl(self, p):
        return p[0] * self.g[0] - p[1] * self.g[1] - p[2] * self.g[2] - p[3] * self.g[3]

    def bar(self, M):
        return self.g[0] @ M.conj().T @ self.g[0]

    def tr(self, M):
        return np.trace(M) * self.norm


# ----------------------------------------------------------------------------- polynomials
# poly-matrix: dict exponent-tuple -> matrix
def pm_mul(A, B):
    out = {}
    for ka, ma in A.items():
        for kb, mb in B.items():
            k = tuple(x + y for x, y in zip(ka, kb))
            v = ma @ mb
            out[k] = out[k] + v if k in out else v
    return out


def pm_const(M, nv):
    return {(0,) * nv: M}


# ----------------------------------------------------------------------------- process set-up
class Process:
    def __init__(self, P, mt, mh):
        self.P = P
        self.m = mt
        self.mh = mh
        self.p1, self.p2, self.pt, self.ptb, self.pH = P
        self.s = mdot(self.p1 + self.p2, self.p1 + self.p2)

    # top line, left (u-bar(pt)) to right (v(ptb)); segment momenta flow towards the left end
    def topology(self, which):
        pt, ptb, pH = self.pt, self.ptb, self.pH
        if which == 'A':  # Higgs on the top side
            return [pt, pt + pH, -ptb], ['Y', 'V']
        return [pt, pt - (self.p1 + self.p2), -ptb], ['V', 'Y']


def born_ops(proc, dr):
    m = proc.m
    Y = -1j * dr.one

    def S(p):
        return 1j * (dr.sl(p) + m * dr.one) / (mdot(p, p) - m * m)

    def dmS(p):  # m dS/dm
        den = mdot(p, p) - m * m
        return 1j * m * (dr.one / den + 2 * m * (dr.sl(p) + m * dr.one) / den ** 2)

    O0, Odm = [], []
    qa, _ = proc.topology('A')
    qb, _ = proc.topology('B')
    for mu in range(4):
        V = -1j * dr.g[mu]
        O0.append(Y @ S(qa[1]) @ V + V @ S(qb[1]) @ Y)
        Odm.append(Y @ dmS(qa[1]) @ V + V @ dmS(qb[1]) @ Y + O0[-1])
    return O0, Odm


def projector(proc, dr, O0):
    """W_mu with P(X) = sum_mu tr(X^mu W_mu) = (1/s^2) sum g g L^{mu nu} Tr[X^mu (ptb-m) Obar0^nu (pt+m)]."""
    m = proc.m
    p1, p2 = proc.p1, proc.p2
    g = np.array([1., -1, -1, -1])
    L = np.zeros((4, 4))
    for a in range(4):
        for b in range(4):
            L[a, b] = 4 * (p1[a] * p2[b] + p1[b] * p2[a] - (g[a] if a == b else 0) * mdot(p1, p2))
    A = dr.sl(proc.ptb) - m * dr.one
    B = dr.sl(proc.pt) + m * dr.one
    W = []
    for mu in range(4):
        acc = np.zeros_like(dr.one)
        for nu in range(4):
            acc = acc + g[mu] * g[nu] * L[mu, nu] * (A @ dr.bar(O0[nu]) @ B)
        W.append(acc / proc.s ** 2)
    return W


def proj(dr, W, X):
    return sum(dr.tr(X[mu] @ W[mu]) for mu in range(4))


# ----------------------------------------------------------------------------- diagrams
DIAGRAMS = {
    # name: (topology, left segment, right segment, full QCD colour in units of the C_F part)
    'SE_A': ('A', 1, 1, 'C_F'),
    'SE_B': ('B', 1, 1, 'C_F'),
    'VH_A': ('A', 0, 1, 'C_F'),
    'VH_B': ('B', 1, 2, 'C_F'),
    'Vg_A': ('A', 1, 2, 'C_F-C_A/2'),
    'Vg_B': ('B', 0, 1, 'C_F-C_A/2'),
    'BOX_A': ('A', 0, 2, 'C_F-C_A/2'),
    'BOX_B': ('B', 0, 2, 'C_F-C_A/2'),
}


def chain(proc, which, a, b):
    """Element list for a gluon from segment a to segment b (k flows b -> a)."""
    q, verts = proc.topology(which)
    el = []
    loop = []
    for seg in range(3):
        internal = seg == 1
        p = q[seg]
        if seg < a or seg > b:
            if internal:
                el.append(('S', p))
        elif seg == a == b:
            el += [('S', p), ('G',), ('L', len(loop)), ('G',), ('S', p)]
            loop.append(p)
        elif seg == a:
            if internal:
                el.append(('S', p))
            el += [('G',), ('L', len(loop))]
            loop.append(p)
        elif seg < b:
            el.append(('L', len(loop)))
            loop.append(p)
        else:
            el += [('L', len(loop)), ('G',)]
            loop.append(p)
            if internal:
                el.append(('S', p))
        if seg < 2:
            el.append(('Y',) if verts[seg] == 'Y' else ('V',))
    return el, loop


def numerator_polys(proc, dr, W, el, loop):
    """Projected N0(x) and N2(x) (pair-contracted) as dict monomial -> complex, at this d."""
    m = proc.m
    nv = len(loop)
    one = dr.one
    d = dr.d

    def base_factor(e, mu, alpha_list):
        kind = e[0]
        if kind == 'S':
            p = e[1]
            return pm_const(1j * (dr.sl(p) + m * one) / (mdot(p, p) - m * m), nv)
        if kind == 'Y':
            return pm_const(-1j * one, nv)
        if kind == 'V':
            return pm_const(-1j * dr.g[mu], nv)
        if kind == 'G':
            return pm_const(-1j * dr.g[alpha_list.pop(0)], nv)
        if kind == 'L':  # -i [ (p_i-slash + m) - sum_j x_j p_j-slash ]
            p = loop[e[1]]
            out = {(0,) * nv: -1j * (dr.sl(p) + m * one)}
            for j in range(nv):
                k = tuple(1 if i == j else 0 for i in range(nv))
                out[k] = 1j * dr.sl(loop[j])
            return out
        raise ValueError(kind)

    Lpos = [i for i, e in enumerate(el) if e[0] == 'L']
    N0, N2 = {}, {}

    def accumulate(target, poly, mu, weight):
        for k, M in poly.items():
            v = weight * dr.tr(M @ W[mu])
            target[k] = target.get(k, 0) + v

    for mu in range(4):
        for al in range(d):
            galpha = dr.metric[al]
            # N0
            poly = pm_const(one, nv)
            alist = [al, al]
            for e in el:
                poly = pm_mul(poly, base_factor(e, mu, alist))
            accumulate(N0, poly, mu, galpha * 1j)  # +i from the gluon propagator i g/A_g
            # N2: replace a pair of loop numerators by gamma^rho ... gamma_rho (each -l-slash: (-1)^2)
            for (pa, pb) in itertools.combinations(Lpos, 2):
                for rho in range(d):
                    poly = pm_const(one, nv)
                    alist = [al, al]
                    for i, e in enumerate(el):
                        if i == pa or i == pb:
                            fac = pm_const(-1j * dr.g[rho], nv)
                        else:
                            fac = base_factor(e, mu, alist)
                        poly = pm_mul(poly, fac)
                    accumulate(N2, poly, mu, galpha * dr.metric[rho] * 1j)
    return N0, N2


def fit_in_D(samples, degree=2):
    """samples: {d: {mono: value}} -> {mono: np.array(coeffs in D, increasing)} via exact interpolation."""
    ds = sorted(samples)
    keys = set()
    for dd in ds:
        keys |= set(samples[dd])
    out = {}
    V = np.vander(np.array(ds[:degree + 1], float), degree + 1, increasing=True)
    for k in keys:
        y = np.array([samples[dd].get(k, 0) for dd in ds[:degree + 1]])
        out[k] = np.linalg.solve(V, y)
    return out


def eval_D(coeffs, D):
    return sum(c * D ** i for i, c in enumerate(coeffs))


# ----------------------------------------------------------------------------- integration engine
def gl01(n, power):
    x, w = np.polynomial.legendre.leggauss(n)
    u = (x + 1) / 2
    w = w / 2
    t = u ** power
    wt = w * power * u ** (power - 1)
    return t, wt


class Sector:
    """Precomputed deformed grid for one primary sector of a one-loop integral."""

    def __init__(self, loop, m, sector, n, power, lam):
        nF = len(loop)
        nvar = nF + 1  # index 0 gluon, 1.. fermions
        free = [j for j in range(nvar) if j != sector]
        t1, w1 = gl01(n, power) if n > 0 else composite01(-n, BASE_BREAKS)
        grids = np.meshgrid(*([t1] * len(free)), indexing='ij')
        wgrid = np.ones_like(grids[0])
        for ws in np.meshgrid(*([w1] * len(free)), indexing='ij'):
            wgrid = wgrid * ws
        T = [g.ravel() for g in grids]
        self.w = wgrid.ravel()
        npts = self.w.size
        c = np.array([m * m - mdot(p, p) for p in loop])  # m^2 - p_i^2
        G = np.array([[mdot(a, b) for b in loop] for a in loop])
        # Hessian of F(x) = U*sum_F x_i c_i + sum_ij x_i x_j p_i.p_j
        H = np.zeros((nvar, nvar))
        for i in range(nF):
            H[0, i + 1] = H[i + 1, 0] = c[i]
            for j in range(nF):
                H[i + 1, j + 1] = c[i] + c[j] + 2 * G[i, j]
        xr = np.ones((nvar, npts))
        for k, j in enumerate(free):
            xr[j] = T[k]
        grad = H @ xr / 1.0  # F is quadratic and homogeneous: grad = H x (no linear part)
        scale = np.max(np.abs(H))
        lamv = lam / scale
        xz = xr.astype(complex)
        for j in free:
            xz[j] = xr[j] - 1j * lamv * xr[j] * (1 - xr[j]) * grad[j]
        # Jacobian of the free block
        nf = len(free)
        J = np.zeros((npts, nf, nf), complex)
        for a, ja in enumerate(free):
            ta = xr[ja]
            for b, jb in enumerate(free):
                J[:, a, b] = -1j * lamv * ta * (1 - ta) * H[ja, jb]
            J[:, a, a] += 1 - 1j * lamv * (1 - 2 * ta) * grad[ja]
        self.detJ = np.linalg.det(J) if nf else np.ones(npts, complex)
        U = xz.sum(axis=0)
        Q = np.einsum('jn,jm->nm', xz[1:], np.array(loop))  # unnormalised Q (npts,4)
        Q2 = Q[:, 0] ** 2 - Q[:, 1] ** 2 - Q[:, 2] ** 2 - Q[:, 3] ** 2
        F = U * (xz[1:].T @ c) + Q2
        self.U, self.F = U, F
        self.logU, self.logF = np.log(U), np.log(F)
        self.xhat = (xz[1:] / U).T  # (npts, nF)
        self.gluon_free = sector != 0
        self.logxg = np.log(xz[0]) if sector != 0 else np.zeros(npts)
        # sign audit: where Re F < 0 the continuation needs Im F <= 0
        neg = F.real < 0
        self.bad = int(np.sum(neg & (F.imag > 1e-12 * np.abs(F))))
        self.minImF = float(np.max(F.imag / (np.abs(F) + 1e-300)))
        self.loop = loop

    def monomials(self, poly):
        """Evaluate {mono: coeffs-in-D} -> list over D-powers of arrays."""
        out = None
        for k, cD in poly.items():
            mono = np.ones(self.w.size, complex)
            for j, e in enumerate(k):
                if e:
                    mono = mono * self.xhat[:, j] ** e
            if out is None:
                out = [np.zeros(self.w.size, complex) for _ in range(len(cD))]
            for i, c in enumerate(cD):
                out[i] = out[i] + c * mono
        return out


def one_loop_integral(sectors, N0D, N2D, eps, nu_shift):
    """Raw  int d^Dk/(i pi^{D/2}) N(k) / (A_g^nu prod A_i), nu = 1 + nu_shift*eps, at complex eps."""
    D = 4 - 2 * eps
    nu = 1 + nu_shift * eps
    nF = len(sectors[0].loop)
    N = nu + nF
    gA = complex(mp.gamma(N - D / 2) / mp.gamma(nu))
    gB = complex(mp.gamma(N - 1 - D / 2) / mp.gamma(nu))
    tot = 0j
    for S, n0, n2 in zip(sectors, N0D, N2D):
        num0 = sum(a * D ** i for i, a in enumerate(n0))
        val = gA * num0 * np.exp((D / 2 - N) * S.logF + (N - D) * S.logU)
        if n2 is not None:
            num2 = sum(a * D ** i for i, a in enumerate(n2))
            val = val - 0.5 * gB * num2 * np.exp((D / 2 - N + 1) * S.logF + (N - D - 2) * S.logU)
        if S.gluon_free:
            val = val * np.exp((nu - 1) * S.logxg)
        tot += np.sum(val * S.detJ * S.w)
    return tot


def build_sectors(loop, m, n, power, lam):
    return [Sector(loop, m, l, n, power, lam) for l in range(len(loop) + 1)]


# ----------------------------------------------------------------------------- soft triangle
def soft_triangle(pa, pb, m, eps, nu_shift, n=400, lam=0.4):
    """int_raw 1/(A_g^nu A_a A_b) with p_a^2=p_b^2=m^2 (on-shell, eikonal pair)."""
    nu = 1 + nu_shift * eps
    x, w = np.polynomial.legendre.leggauss(n)
    u = (x + 1) / 2
    w = w / 2
    ab = mdot(pa, pb)
    # Dd(u) = (u pa + (1-u) pb)^2 = m^2 (u^2 + (1-u)^2) + 2 u (1-u) pa.pb
    Dp = lambda uu: 2 * m * m * (2 * uu - 1) + 2 * (1 - 2 * uu) * ab
    sc = abs(ab) + m * m
    uz = u - 1j * (lam / sc) * u * (1 - u) * Dp(u)
    du = 1 - 1j * (lam / sc) * ((1 - 2 * u) * Dp(u) + u * (1 - u) * (4 * m * m - 4 * ab))
    Dd = m * m * (uz ** 2 + (1 - uz) ** 2) + 2 * uz * (1 - uz) * ab
    U = np.sum(w * du * np.exp(-(nu + eps) * np.log(Dd)))
    pref = complex(mp.gamma(nu + eps) / mp.gamma(nu) * mp.beta(2 - 2 * nu - 2 * eps, nu))
    return pref * U


# ----------------------------------------------------------------------------- self energy (analytic)
def self_energy_os(m, eps, nu_shift):
    """Sigma = m*SigS + pslash*SigV, raw measure, coefficient of the gluon factor; returns
    (SigS+SigV, SigV + 2 m^2 (SigS'+SigV')) at p^2=m^2."""
    eps = mp.mpc(eps)
    D = 4 - 2 * eps
    nu = 1 + nu_shift * eps
    a = D / 2 - 1 - nu  # exponent of Delta
    pre = mp.gamma(1 + nu - D / 2) / mp.gamma(nu)
    m2 = mp.mpf(m) ** 2

    def I(j):  # int (1-x)^{nu-1} x^j (x^2 m^2)^a
        return pre * m2 ** a * mp.beta(j + 1 + 2 * a, nu)

    def dI(j):  # d/dp^2 at on shell
        return pre * (-a) * m2 ** (a - 1) * mp.beta(j + 2 * a, nu + 1)

    SigV = -(D - 2) * (I(0) - I(1))
    SigS = D * I(0)
    dSigV = -(D - 2) * (dI(0) - dI(1))
    dSigS = D * dI(0)
    return complex(SigS + SigV), complex(SigV + 2 * m2 * (dSigS + dSigV))


# ----------------------------------------------------------------------------- dressing
def dressing(eps):
    """T_F n_l c(D) G(eps) with T_F=1/2, n_l=1 (raw light-loop measure)."""
    eps = mp.mpc(eps)
    D = 4 - 2 * eps
    G = mp.gamma(eps) * mp.gamma(1 - eps) ** 2 / mp.gamma(2 - 2 * eps)
    c = -2 * (D - 2) / (D - 1)
    return complex(mp.mpf(1) / 2 * c * G)


ENGINE = {'name': 'radial'}


# ----------------------------------------------------------------------------- per-diagram data
def diagram_numerators(proc, dims=(4, 6, 8), check_dim=10):
    """Projected numerator polynomials, interpolated in D, with a held-out dimension check."""
    out = {}
    drs = {d: Dirac(d) for d in tuple(dims) + ((check_dim,) if check_dim else ())}
    Ws = {}
    for d, dr in drs.items():
        O0, _ = born_ops(proc, dr)
        Ws[d] = projector(proc, dr, O0)
    for name, (which, a, b, _) in DIAGRAMS.items():
        el, loop = chain(proc, which, a, b)
        s0, s2 = {}, {}
        for d, dr in drs.items():
            s0[d], s2[d] = numerator_polys(proc, dr, Ws[d], el, loop)
        N0 = fit_in_D({d: s0[d] for d in dims})
        N2 = fit_in_D({d: s2[d] for d in dims})
        resid = 0.0
        scale = 1e-300
        if check_dim:
            for (fit, samp) in ((N0, s0[check_dim]), (N2, s2[check_dim])):
                for k, cD in fit.items():
                    v = samp.get(k, 0)
                    resid = max(resid, abs(eval_D(cD, check_dim) - v))
                    scale = max(scale, abs(v))
        out[name] = dict(el=el, loop=loop, N0=N0, N2=N2, heldout_rel=resid / scale)
    return out


def scalar_R_polys(loop):
    """N0 = Qhat^2 - 2 p_mid.Qhat, N2 = D  (box remainder after removing the soft triangle)."""
    nv = len(loop)
    N0 = {}
    for j in range(nv):
        for k in range(nv):
            key = tuple((1 if i == j else 0) + (1 if i == k else 0) for i in range(nv))
            N0[key] = N0.get(key, 0) + np.array([mdot(loop[j], loop[k]), 0, 0], complex)
        key = tuple(1 if i == j else 0 for i in range(nv))
        N0[key] = N0.get(key, 0) - 2 * np.array([mdot(loop[1], loop[j]), 0, 0], complex)
    N2 = {(0,) * nv: np.array([0, 1, 0], complex)}
    return N0, N2


def diagram_values(proc, nums, eps_list, nu_shift, n, power, lam, timings=None):
    """Raw projected one-loop integrals (no colour, no measure/dressing constants) per diagram."""
    m = proc.m
    res = {}
    audit = {}
    for name, dat in nums.items():
        t0 = time.perf_counter()
        loop = dat['loop']
        if ENGINE['name'] == 'radial':
            secs = build_radial(loop, m, n, power, lam)
            integ = radial_integral
        else:
            secs = build_sectors(loop, m, n if len(loop) > 1 else -16, power, lam)
            integ = one_loop_integral
        audit[name] = dict(bad_sign_points=sum(S.bad for S in secs),
                           max_ImF_over_absF=max(S.minImF for S in secs))
        N0 = dict(dat['N0'])
        is_box = name.startswith('BOX')
        if is_box:
            c00 = N0.pop((0,) * len(loop))
            N0R, N2R = scalar_R_polys(loop)
            R0 = [S.monomials(N0R) for S in secs]
            R2 = [S.monomials(N2R) for S in secs]
        n0 = [S.monomials(N0) for S in secs]
        n2 = [S.monomials(dat['N2']) for S in secs]
        vals = []
        for eps in eps_list:
            v = integ(secs, n0, n2, eps, nu_shift)
            if is_box:
                D = 4 - 2 * eps
                A1 = m * m - mdot(loop[1], loop[1])
                T0 = soft_triangle(loop[0], loop[2], m, eps, nu_shift)
                IR = integ(secs, R0, R2, eps, nu_shift)
                v = v + eval_D(c00, D) * (T0 + IR) / A1
            vals.append(v)
        res[name] = np.array(vals)
        if timings is not None:
            timings[name] = time.perf_counter() - t0
    return res, audit


def laurent(eps_list, vals, jmin=-3, jmax=2):
    K = len(eps_list)
    e = np.array(eps_list)
    return {j: complex(np.sum(np.array(vals) * e ** (-j)) / K) for j in range(jmin, jmax + 1)}


def circle(K, rho):
    return [rho * complex(math.cos(2 * math.pi * (k + 0.5) / K), math.sin(2 * math.pi * (k + 0.5) / K))
            for k in range(K)]


# ----------------------------------------------------------------------------- assembly
CF, CA, TF = 4.0 / 3.0, 3.0, 0.5
A_LOOP = 1 / (16 * math.pi ** 2)  # alpha_s/(4 pi) at g_s = 1


def cplx(z):
    return [z.real, z.imag]


def massive_dipole(proc):
    w = mdot(proc.pt, proc.ptb) / proc.m ** 2
    br = math.acosh(w)
    bcoth = (br - 1j * math.pi) / math.tanh(br)  # beta coth beta, principal arccosh(-w-i0)
    G0 = 4 * CF * (bcoth - 1)
    G1nl = -(80.0 / 9.0) * TF * CF * (bcoth - 1)  # n_l=1: gamma_cusp,1 (beta coth beta - 1)
    return dict(w=w, beta_r=br, G0=G0, G1nl=G1nl)


def mass_relation_check(m, K=32, rho=0.15):
    """Z_m^OS and Z_2^OS, n_l=1 part at a^2 with MS-bar coupling, mu=m, in units C_F T_F a^2."""
    eps = circle(K, rho)
    zm, z2 = [], []
    for e in eps:
        S = complex(mp.exp(e * mp.euler))  # mu = m: (mu^2/m^2)^eps = 1 after scaling below
        s1 = self_energy_os(m, e, 0)
        s2 = self_energy_os(m, e, 1)
        sc1 = m ** (2 * e)          # restore mu=m: raw integrals carry (m^2)^{-eps} per loop
        sc2 = m ** (4 * e)
        dres = dressing(e)
        zm1 = -s1[0] * S * sc1
        z21 = s1[1] * S * sc1
        zm2 = -s2[0] * dres * S * S * sc2
        z22 = s2[1] * dres * S * S * sc2
        ct = (4.0 / 3.0) * TF / e
        zm.append((zm2 + ct * zm1) / TF)
        z2.append((z22 + ct * z21) / TF)
    return laurent(eps, zm, -2, 1), laurent(eps, z2, -2, 1)


def run_event(P, mt, mh, n=40, power=2, lam=0.5, K=16, rho=0.1, mus=(1.0, MT), nums=None):
    proc = Process(P, mt, mh)
    t_all = time.perf_counter()
    dr = Dirac(4)
    O0, Odm = born_ops(proc, dr)
    W = projector(proc, dr, O0)
    B = proj(dr, W, O0).real   # sum over spins, colour stripped (multiply by 2 for SU(3) colour sum)
    Bdm = proj(dr, W, Odm).real
    t = time.perf_counter()
    if nums is None:
        nums = diagram_numerators(proc)
    t_num = time.perf_counter() - t
    eps = circle(K, rho)
    tim1, tim2 = {}, {}
    v1, aud1 = diagram_values(proc, nums, eps, 0, n, power, lam, tim1)
    v2, aud2 = diagram_values(proc, nums, eps, 1, n, power, lam, tim2)
    col = 2 * CF  # Born colour sum times C_F
    dres = np.array([dressing(e) for e in eps])
    se1 = [self_energy_os(mt, e, 0) for e in eps]
    se2 = [self_energy_os(mt, e, 1) for e in eps]
    zm1 = np.array([-CF * A_LOOP * x[0] for x in se1])
    z21 = np.array([CF * A_LOOP * x[1] for x in se1])
    zm2 = np.array([-CF * A_LOOP ** 2 * x[0] for x in se2]) * dres
    z22 = np.array([CF * A_LOOP ** 2 * x[1] for x in se2]) * dres
    # 2<M0|X> for each piece, raw measure, mu = 1 GeV
    two = 2.0
    d1 = {k: two * col * 1j * A_LOOP * v for k, v in v1.items()}
    d2 = {k: two * col * 1j * A_LOOP ** 2 * dres * v for k, v in v2.items()}
    M1b = sum(d1.values())
    M2b = sum(d2.values())
    ct1 = two * 2 * (z21 * B + zm1 * Bdm)
    ct2 = two * 2 * (z22 * B + zm2 * Bdm)
    e = np.array(eps)
    out = dict(born_colour_summed=2 * B, born_mass_derivative_projection=2 * Bdm,
               s=proc.s, mt=mt, mh=mh, momenta_GeV=P.tolist())
    dip = massive_dipole(proc)
    out['massive_dipole'] = dict(w_pt_ptb_over_mt2=dip['w'], beta_r=dip['beta_r'], Gamma0=cplx(dip['G0']),
                                 Gamma1_nl=cplx(dip['G1nl']))
    out['raw_bare_mu1GeV'] = dict(
        one_loop_total={j: cplx(v) for j, v in laurent(eps, M1b).items()},
        two_loop_total={j: cplx(v) for j, v in laurent(eps, M2b).items()},
        two_loop_per_diagram={k: {j: cplx(v) for j, v in laurent(eps, d2[k]).items()} for k in d2},
        one_loop_per_diagram={k: {j: cplx(v) for j, v in laurent(eps, d1[k]).items()} for k in d1},
        two_loop_onshell_counterterms={j: cplx(v) for j, v in laurent(eps, ct2).items()})
    ren = {}
    for mu in mus:
        S = np.exp(e * np.euler_gamma) * (mu * mu) ** e
        M1r = S * (M1b + ct1)
        M2r = S * S * (M2b + ct2) + (4.0 / 3.0) * TF / e * A_LOOP * M1r
        L1 = laurent(eps, M1r)
        L2 = laurent(eps, M2r)
        pred1 = dip['G0'] / 2 * A_LOOP * 2 * B * 2
        pred2m2 = (TF / 3.0) * dip['G0'] * A_LOOP ** 2 * 2 * B * 2
        pred2m1 = dip['G1nl'] / 4 * A_LOOP ** 2 * 2 * B * 2
        fin = L2[0]  # Z^(2) has no finite part; Z^(1) M_fin^(1) carries no n_l
        ren[f'mu={mu:g}GeV'] = dict(
            one_loop_ren={j: cplx(v) for j, v in L1.items()},
            two_loop_ren={j: cplx(v) for j, v in L2.items()},
            predicted_one_loop_pole=cplx(pred1),
            predicted_two_loop_poles={-2: cplx(pred2m2), -1: cplx(pred2m1)},
            pole_rel_dev={-2: abs(L2[-2] - pred2m2) / abs(pred2m2), -1: abs(L2[-1] - pred2m1) / abs(pred2m1),
                          -3: abs(L2[-3]) / abs(pred2m2), 'one_loop_-1': abs(L1[-1] - pred1) / abs(pred1),
                          'one_loop_-2': abs(L1[-2]) / abs(pred1)},
            ir_subtracted_finite=cplx(fin))
    out['msbar_onshell'] = ren
    out['audit'] = dict(one_loop=aud1, two_loop=aud2,
                        numerator_heldout_D10=max(v['heldout_rel'] for v in nums.values()))
    out['seconds'] = dict(numerators=t_num, one_loop_diagrams=tim1, two_loop_diagrams=tim2,
                          total=time.perf_counter() - t_all)
    out['settings'] = dict(n=n, power=power, lam=lam, K=K, rho=rho)
    return out, nums


# ----------------------------------------------------------------------------- radial sector engine
class Poly:
    """Sparse multivariate polynomial with complex coefficients."""

    def __init__(self, nv, terms=None):
        self.nv = nv
        self.t = dict(terms or {})

    @staticmethod
    def var(nv, i):
        return Poly(nv, {tuple(1 if j == i else 0 for j in range(nv)): 1.0})

    @staticmethod
    def const(nv, c):
        return Poly(nv, {(0,) * nv: c})

    def __add__(self, o):
        if not isinstance(o, Poly):
            o = Poly.const(self.nv, o)
        r = dict(self.t)
        for k, v in o.t.items():
            r[k] = r.get(k, 0) + v
        return Poly(self.nv, r)

    __radd__ = __add__

    def __neg__(self):
        return Poly(self.nv, {k: -v for k, v in self.t.items()})

    def __sub__(self, o):
        return self + (-o if isinstance(o, Poly) else -o)

    def __rsub__(self, o):
        return (-self) + o

    def __mul__(self, o):
        if not isinstance(o, Poly):
            return Poly(self.nv, {k: v * o for k, v in self.t.items()})
        r = {}
        for ka, va in self.t.items():
            for kb, vb in o.t.items():
                k = tuple(a + b for a, b in zip(ka, kb))
                r[k] = r.get(k, 0) + va * vb
        return Poly(self.nv, r)

    __rmul__ = __mul__

    def d(self, i):
        r = {}
        for k, v in self.t.items():
            if k[i]:
                kk = list(k)
                kk[i] -= 1
                r[tuple(kk)] = r.get(tuple(kk), 0) + v * k[i]
        return Poly(self.nv, r)

    def __pow__(self, k):
        out = Poly.const(self.nv, 1.0)
        for _ in range(k):
            out = out * self
        return out

    def __call__(self, X):
        out = 0
        for k, v in self.t.items():
            term = v
            for i, e in enumerate(k):
                if e:
                    term = term * X[i] ** e
            out = out + term
        return out * np.ones_like(X[0])

    def scale(self):
        return max(abs(v) for v in self.t.values())


PRODUCER_BREAKS = [0.0, 1e-4, 1e-3, 1e-2, 0.05, 0.2, 0.5, 0.8, 0.95, 0.99, 0.999, 0.9999, 1.0]
BASE_BREAKS = list(PRODUCER_BREAKS)
SE_GRID = [400, 3]   # nodes, end-clustering power of the self-energy rule (producer: 200, 2)


def set_ladder(depth):
    """Geometric breakpoint ladder 10^-k and 1-10^-k, k = 1..depth (None: producer ladder)."""
    global BASE_BREAKS
    if depth is None:
        BASE_BREAKS = list(PRODUCER_BREAKS)
    else:
        BASE_BREAKS = sorted(set([0.0, 1.0, 0.05, 0.2, 0.5, 0.8, 0.95] + [10.0 ** -k for k in range(1, depth + 1)]
                                 + [1 - 10.0 ** -k for k in range(1, depth + 1)]))
    return BASE_BREAKS


set_ladder(12)


def composite01(q, breaks):
    """Composite Gauss-Legendre with q nodes on every sub-interval of the sorted breakpoints."""
    x, w = np.polynomial.legendre.leggauss(q)
    br = sorted(set([0.0, 1.0] + [b for b in breaks if 0 < b < 1]))
    ts, ws = [], []
    for a, b in zip(br[:-1], br[1:]):
        ts.append(a + (b - a) * (x + 1) / 2)
        ws.append(w * (b - a) / 2)
    return np.concatenate(ts), np.concatenate(ws)


def map01(n, power):
    """Gauss-Legendre nodes on [0,1] clustered at both ends: t = u^p / (u^p + (1-u)^p)."""
    x, w = np.polynomial.legendre.leggauss(n)
    u = (x + 1) / 2
    w = w / 2
    a, b = u ** power, (1 - u) ** power
    t = a / (a + b)
    dt = power * (u ** (power - 1) * b + a * (1 - u) ** (power - 1)) / (a + b) ** 2
    return t, w * dt


class RadialSector:
    """x_g = 1-r, x_i = r y_i.  Delta = r (r Q_y^2 + C_y) = Mono * P with the r/y_off corner split."""

    def __init__(self, loop, m, kind, n, power, lam):
        nF = len(loop)
        c = [m * m - mdot(p, p) for p in loop]
        off = [i for i in range(nF) if abs(c[i]) > 1e-9 * m * m]
        G = [[mdot(a, b) for b in loop] for a in loop]
        nv = nF  # number of integration variables
        V = [Poly.var(nv, i) for i in range(nv)]
        one = Poly.const(nv, 1.0)
        mono = [0] * nv  # Delta monomial exponents
        if nF == 1:
            r = V[0]
            y = [one]
            jac = one
            mono = [1]
            Pfac = lambda Q2, C: r * Q2 + C
        else:
            o = off[0]
            on = [i for i in range(nF) if i != o]
            assert len(off) == 1
            if kind == 'I':      # r = rho * w ; vars: rho, w (, v)
                rho, w = V[0], V[1]
                r = rho * w
            else:                # w = sigma * r ; vars: r, sigma (, v)
                r, sig = V[0], V[1]
                w = sig * r
            y = [None] * nF
            y[o] = w
            if nF == 2:
                y[on[0]] = one - w
                jy = one
            else:
                v = V[2]
                y[on[0]] = (one - w) * v
                y[on[1]] = (one - w) * (one - v)
                jy = one - w
            # dx_F = r^(nF-1) dr dy ; sector I: dr = w drho ; sector II: dw = r dsigma
            if kind == 'I':
                jac = r ** (nF - 1) * w * jy
                mono = [1, 2] + ([0] if nF == 3 else [])
                Pfac = lambda Q2, C: rho * Q2 + C
            else:
                jac = r ** (nF - 1) * r * jy
                mono = [2, 0] + ([0] if nF == 3 else [])
                Pfac = lambda Q2, C: Q2 + C
        Q2 = Poly.const(nv, 0.0)
        for i in range(nF):
            for j in range(nF):
                Q2 = Q2 + y[i] * y[j] * G[i][j]
        if nF == 1:
            P = Pfac(Q2, Poly.const(nv, c[0]))
        else:
            o = off[0]
            Cy = (Poly.const(nv, c[o]) if kind == 'I' else (sig * c[o]))
            P = Pfac(Q2, Cy)
        self.P = P
        grad = [P.d(i) for i in range(nv)]
        hess = [[g.d(j) for j in range(nv)] for g in grad]
        if n > 0:
            grids = [map01(n, power)] * nv
        else:
            extra = [[] for _ in range(nv)]
            if nF == 3:  # Coulomb zeros of D(v) = (v p_a + (1-v) p_b)^2 on the y_off = 0 face
                pa, pb = loop[on[0]], loop[on[1]]
                A2 = mdot(pa - pb, pa - pb)
                B1 = 2 * mdot(pb, pa - pb)
                C0 = mdot(pb, pb)
                disc = B1 * B1 - 4 * A2 * C0
                vs = [-B1 / (2 * A2)]
                if disc > 0:
                    vs += [(-B1 - math.sqrt(disc)) / (2 * A2), (-B1 + math.sqrt(disc)) / (2 * A2)]
                for v0 in vs:
                    for dv in (0.0, 0.02, -0.02, 0.06, -0.06):
                        extra[2].append(v0 + dv)
            grids = [composite01(-n, BASE_BREAKS + extra[i]) for i in range(nv)]
        mesh = np.meshgrid(*[g[0] for g in grids], indexing='ij')
        wm = np.ones_like(mesh[0])
        for ww in np.meshgrid(*[g[1] for g in grids], indexing='ij'):
            wm = wm * ww
        X = [g.ravel().astype(complex) for g in mesh]
        self.w = wm.ravel()
        lamv = lam / P.scale()
        gX = [g(X).real for g in grad]
        Z = [X[i] - 1j * lamv * X[i] * (1 - X[i]) * gX[i] for i in range(nv)]
        npts = self.w.size
        J = np.zeros((npts, nv, nv), complex)
        for i in range(nv):
            xi = X[i].real
            for j in range(nv):
                J[:, i, j] = -1j * lamv * xi * (1 - xi) * hess[i][j](X).real
            J[:, i, i] += 1 - 1j * lamv * (1 - 2 * xi) * gX[i]
        self.detJ = np.linalg.det(J)
        Pz = P(Z)
        logP = np.log(Pz)
        fix = (Pz.real < 0) & (Pz.imag >= 0)
        self.bad = int(np.sum(fix & (Pz.imag > 1e-13 * np.abs(Pz))))
        logP = np.where(fix, np.log(np.abs(Pz)) - 1j * np.pi, logP)
        self.logP = logP
        self.logMono = sum(e * np.log(Z[i]) for i, e in enumerate(mono) if e)
        if not isinstance(self.logMono, np.ndarray):
            self.logMono = np.zeros(npts, complex)
        self.jac = jac(Z) * self.detJ
        rz = r(Z) if isinstance(r, Poly) else r
        self.log1mr = np.log(1 - rz)
        self.xhat = np.array([rz * yi(Z) for yi in y]).T
        self.loop = loop
        self.minImF = float(np.max(Pz.imag / (np.abs(Pz) + 1e-300)))

    def monomials(self, poly):
        out = None
        for k, cD in poly.items():
            mono = np.ones(self.w.size, complex)
            for j, e in enumerate(k):
                if e:
                    mono = mono * self.xhat[:, j] ** e
            if out is None:
                out = [np.zeros(self.w.size, complex) for _ in range(len(cD))]
            for i, cc in enumerate(cD):
                out[i] = out[i] + cc * mono
        return out


def radial_integral(sectors, N0D, N2D, eps, nu_shift):
    D = 4 - 2 * eps
    nu = 1 + nu_shift * eps
    nF = len(sectors[0].loop)
    N = nu + nF
    gA = complex(mp.gamma(N - D / 2) / mp.gamma(nu))
    gB = complex(mp.gamma(N - 1 - D / 2) / mp.gamma(nu))
    b = D / 2 - N
    tot = 0j
    for S, n0, n2 in zip(sectors, N0D, N2D):
        lD = S.logMono + S.logP
        num0 = sum(a * D ** i for i, a in enumerate(n0))
        val = gA * num0 * np.exp(b * lD)
        if n2 is not None:
            num2 = sum(a * D ** i for i, a in enumerate(n2))
            val = val - 0.5 * gB * num2 * np.exp((b + 1) * lD)
        val = val * np.exp((nu - 1) * S.log1mr)
        tot += np.sum(val * S.jac * S.w)
    return tot


def build_radial(loop, m, n, power, lam):
    if len(loop) == 1:
        return [RadialSector(loop, m, None, SE_GRID[0], SE_GRID[1], lam)]
    return [RadialSector(loop, m, k, n, power, lam) for k in ('I', 'II')]


# ----------------------------------------------------------------------------- independent self-energy route
def offshell_self_energy_raw(p2, m, eps, nu_shift):
    """Sigma_raw(p) = pslash*A + m*B for the (dressed) gluon, by mpmath tanh-sinh quadrature of the
    one-parameter representation with explicit -i0 (independent of the sector engine)."""
    eps = mp.mpc(eps)
    D = 4 - 2 * eps
    nu = 1 + nu_shift * eps
    a = D / 2 - 1 - nu
    pre = mp.gamma(1 + nu - D / 2) / mp.gamma(nu)
    p2 = mp.mpf(p2)
    m2 = mp.mpf(m) ** 2

    def powa(x, e):
        dl = x * (m2 - (1 - x) * p2)
        if dl >= 0:
            return dl ** e
        return (-dl) ** e * mp.exp(-1j * mp.pi * e)

    pts = [0, 1]
    if p2 > m2:
        pts = [0, 1 - m2 / p2, 1]

    def I(j):
        return pre * mp.quad(lambda x: (1 - x) ** (nu - 1) * x ** j * powa(x, a), pts)

    I0, I1 = I(0), I(1)
    A = -(D - 2) * (I0 - I1)
    B = D * I0
    return complex(A), complex(B)
