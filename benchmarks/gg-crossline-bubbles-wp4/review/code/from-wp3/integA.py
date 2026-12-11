"""Route A one-loop integrator: one massless line (index 0) at power nu0 = n0 + eps, all other lines at power 1.

    I = int d^Dk/(i pi^{D/2}) N(k) / [ (-k^2 - i0)^{nu0} prod_{j>=1} ( -(k+s_j)^2 + m_j^2 - i0 ) ]
      = sum_r (-1/2)^r Gamma(nu-r-D/2)/Gamma(nu0) int_{x>=0} delta(1 - x_l) x0^{nu0-1}
            U^{nu-D-2r} F^{D/2-nu+r} N_r(x/U)                    (any Cheng-Wu choice l; nu = nu0 + N - 1)
    U = sum x,  F = x^T A x,  A_ij = (m_i^2 + m_j^2 - (s_i - s_j)^2)/2,  numerator tables N_r(w) as produced by
    the public dirac.reduce_loop (w_j = x_j/U, j >= 1; P = sum_j w_j s_j; k = l - P).

Method: projective Feynman parameters; primary sectors (x_l = 1, l = 0..N-1) and iterated sector decomposition
on the exact support of F (exact zeros of A from on-shell invariants), until the remaining polynomial F' has a
constant term; per sector, contour deformation t -> t - i lam t(1-t) dF'/dt / S (Jacobian analytic, exact);
tensor-product Gauss-Legendre in u with t = u^p (endpoint clustering at t = 0); eps on a circle (values returned
per eps, Laurent coefficients by discrete Cauchy).  Sectors whose monomial exponent reaches -1 at eps = 0 are
logarithmically divergent (soft endpoint): they are handled by an endpoint subtraction per variable
(G(t) = t^{1-b eps} f(t);  int_0^1 t^{-1+b eps} G = G(0)/(b eps) + int t^{-1+b eps} (G(t)-G(0)) ) when
subtract=True.
"""
import itertools, math
import os
import numpy as np
import mpmath as mp


def gl(n):
    x, w = np.polynomial.legendre.leggauss(n)
    return (x + 1) / 2, w / 2


def cgamma(z):
    return complex(mp.gamma(mp.mpc(z)))


# ------------------------------------------------------------------ kinematics -> A
def A_matrix(masses2, shifts, P, ext_masses2):
    """masses2[i]: exact squared mass; shifts[i]: int 4-tuples over (p1,p2,pt,ptb); P: momenta rows p1,p2,pt,ptb,pH.
    (s_i - s_j)^2 is set exactly when s_i - s_j = +-(one external leg, or pH, or 0)."""
    N = len(masses2)
    legs = {(1, 0, 0, 0): ext_masses2['p1'], (0, 1, 0, 0): ext_masses2['p2'], (0, 0, 1, 0): ext_masses2['pt'],
            (0, 0, 0, 1): ext_masses2['ptb'], (1, 1, -1, -1): ext_masses2['pH'], (0, 0, 0, 0): 0.0}
    A = np.zeros((N, N))
    exact = np.zeros((N, N), bool)
    for i in range(N):
        for j in range(N):
            d = tuple(a - b for a, b in zip(shifts[i], shifts[j]))
            md = tuple(-x for x in d)
            if d in legs:
                q2 = legs[d]; exact[i, j] = True
            elif md in legs:
                q2 = legs[md]; exact[i, j] = True
            else:
                v = sum(float(c) * np.asarray(P[k], float) for k, c in enumerate(d))
                q2 = v[0] ** 2 - v[1] ** 2 - v[2] ** 2 - v[3] ** 2
            A[i, j] = (masses2[i] + masses2[j] - q2) / 2
            if exact[i, j] and A[i, j] == 0:
                A[i, j] = 0.0
    return A, exact


# ------------------------------------------------------------------ sector decomposition
def support(A):
    N = len(A)
    return [(i, j) for i in range(N) for j in range(N) if A[i, j] != 0]


def sectors(A, max_depth=12):
    """returns list of dict(l, M (N x (N-1) int), jac (N-1), f (N-1), mons [(coef, exps)] of F')."""
    N = len(A)
    sup = support(A)
    out = []
    for l in range(N):
        var = [i for i in range(N) if i != l]
        M = np.zeros((N, N - 1), int)
        for c, i in enumerate(var):
            M[i, c] = 1
        _iterate(A, sup, l, M, np.zeros(N - 1, int), out, 0, max_depth)
    return out


def _fpoly(A, sup, M):
    mons = {}
    for (i, j) in sup:
        e = tuple(M[i] + M[j])
        mons[e] = mons.get(e, 0.0) + A[i, j]
    mons = {e: c for e, c in mons.items() if c != 0}
    return mons


def _iterate(A, sup, l, M, jac, out, depth, max_depth):
    mons = _fpoly(A, sup, M)
    E = np.array(list(mons.keys()))
    f = E.min(axis=0)
    R = E - f
    nv = M.shape[1]
    if np.any(np.all(R == 0, axis=1)):
        out.append(dict(l=l, M=M.copy(), jac=jac.copy(), f=f.copy(),
                        mons=[(c, np.array(e) - f) for e, c in mons.items()]))
        return
    if depth >= max_depth:
        raise RuntimeError('sector decomposition does not terminate')
    best = None
    for size in range(1, nv + 1):
        for H in itertools.combinations(range(nv), size):
            if all(any(R[m, h] > 0 for h in H) for m in range(len(R))):
                best = H
                break
        if best:
            break
    for k in best:
        M2 = M.copy(); j2 = jac.copy()
        for i in best:
            if i != k:
                M2[:, k] += M[:, i]
                j2[k] += jac[i]
        j2[k] += len(best) - 1
        _iterate(A, sup, l, M2, j2, out, depth + 1, max_depth)


# ------------------------------------------------------------------ integrand evaluation
class Sector:
    def __init__(self, sec, N):
        self.l = sec['l']; self.M = sec['M']; self.jac = sec['jac']; self.f = sec['f']
        self.c = np.array([c for c, e in sec['mons']])
        self.e = np.array([e for c, e in sec['mons']])       # (nmon, nv)
        self.N = N
        self.nv = N - 1

    def Fp(self, t):
        """F'(t), gradient, Hessian at real or complex points t (npts, nv)"""
        npt = t.shape[0]
        nv = self.nv
        F = np.zeros(npt, complex)
        g = np.zeros((npt, nv), complex)
        Hs = np.zeros((npt, nv, nv), complex)
        for c, e in zip(self.c, self.e):
            # monomial and derivatives with integer exponents (safe at t = 0)
            val = c * np.prod(t ** e, axis=1)
            F += val
            for j in range(nv):
                if e[j] == 0:
                    continue
                ej = e.copy(); ej[j] -= 1
                dj = c * e[j] * np.prod(t ** ej, axis=1)
                g[:, j] += dj
                for k in range(nv):
                    if ej[k] == 0:
                        continue
                    ek = ej.copy(); ek[k] -= 1
                    Hs[:, j, k] += c * e[j] * ej[k] * np.prod(t ** ek, axis=1)
        return F, g, Hs

    def x_of(self, logt):
        """x_i (i = 0..N-1) as exp(M log t) (complex), x_l = 1"""
        return np.exp(logt @ self.M.T)


DEFORM_KAPPA = [float(os.environ.get('WP3_KAPPA', '0'))]   # 0: original deformation (unchanged default)


def deform(sec, t, lam, S):
    """t -> t - i lam t(1-t) g / Nrm,  g = grad F'(t) (real t);  Nrm = S (kappa = 0) or S + kappa |g| (bounded
    deformation: |t-shift| <= lam t(1-t)/kappa).  Jacobian exact (H = Hessian of F')."""
    F, g, H = sec.Fp(t.astype(complex))
    g = g.real; H = H.real
    kap = DEFORM_KAPPA[0]
    a = t * (1 - t)
    nv = t.shape[1]
    if kap:
        gn = np.sqrt(np.sum(g * g, axis=1))
        Nr = 1.0 / (S + kap * gn)                                   # (npt,)
        dgn = np.einsum('pm,pmk->pk', g, H) / np.maximum(gn, 1e-300)[:, None]
        dN = -kap * Nr[:, None] ** 2 * dgn                          # d Nr / d t_k
    else:
        Nr = np.full(t.shape[0], 1.0 / S)
        dN = np.zeros_like(t)
    c = -1j * lam
    tt = t + c * a * g * Nr[:, None]
    J = np.zeros((t.shape[0], nv, nv), complex)
    for j in range(nv):
        J[:, j, j] += 1 + c * (1 - 2 * t[:, j]) * g[:, j] * Nr
        for k in range(nv):
            J[:, j, k] += c * a[:, j] * (H[:, j, k] * Nr + g[:, j] * dN[:, k])
    det = np.linalg.det(J) if nv > 1 else J[:, 0, 0]
    return tt, det


DEFORM_GLOBAL = [os.environ.get('WP3_GLOBAL', '0') == '1']   # False: sector-wise deformation (default)
DELTA_FACE = 1e-7


def deform_global(sec, t, lam, S, A):
    """'deform, then decompose': the projective x-space deformation z_i = x_i (1 - i lam G_i/(S U)), G = 2 A x,
    U = sum x, read in sector variables t' (log t' = log t + Minv (h_var - h_l), h = log(1 - i lam G/(S U))).
    It does not vanish on the internal sector faces t_k = 1 (they are matched by the neighbouring sector under the
    same global map) and vanishes at t_k = 0.  Returns log t', dt'/dt (determinant), F(z), z, U(z), h_l."""
    N = sec.N; l = sec.l
    var = [i for i in range(N) if i != l]
    Minv = np.linalg.inv(sec.M[var].astype(float))
    logt = np.log(t)
    x = np.exp(logt @ sec.M.T)
    U = x.sum(1)
    G = 2 * x @ A
    SU = S * U
    q = 1 - 1j * lam * G / SU[:, None]
    h = np.log(q)
    dq = -1j * lam * (2 * A[None, :, :] / SU[:, None, None] - G[:, :, None] / (SU[:, None, None] * U[:, None, None]))
    dh = dq / q[:, :, None]
    dh_dlt = np.einsum('pim,pm,mk->pik', dh, x, sec.M.astype(float))
    Dm = dh_dlt[:, var, :] - dh_dlt[:, [l], :]
    Jlog = np.eye(len(var))[None] + np.einsum('ij,pjk->pik', Minv, Dm)
    dl = (h[:, var] - h[:, [l]]) @ Minv.T
    det = np.exp(dl.sum(1)) * np.linalg.det(Jlog)
    z = x * q
    Fz = np.einsum('pi,ij,pj->p', z, A, z)
    return logt + dl, det, Fz, z, z.sum(1), h[:, l]


def global_point(sec, t, lam, S, A, Minv):
    """global contour at sector points t that may contain exact zeros (subtraction faces): returns
    lt (= log t' on free variables, log(t'_j/t_j) on zero variables), t' (exact zeros kept), det dt'/dt, F(z), h_l."""
    N = sec.N; l = sec.l
    var = [i for i in range(N) if i != l]
    npt, nv = t.shape
    x = np.ones((npt, N))
    for i in range(N):
        for j in range(nv):
            if sec.M[i, j]:
                x[:, i] *= t[:, j] ** sec.M[i, j]
    U = x.sum(1)
    G = 2 * x @ A
    SU = S * U
    q = 1 - 1j * lam * G / SU[:, None]
    h = np.log(q)
    dq = -1j * lam * (2 * A[None, :, :] / SU[:, None, None] - G[:, :, None] / (SU[:, None, None] * U[:, None, None]))
    dh = dq / q[:, :, None]
    dh_dlt = np.einsum('pim,pm,mk->pik', dh, x, sec.M.astype(float))
    Dm = dh_dlt[:, var, :] - dh_dlt[:, [l], :]
    Jlog = np.eye(nv)[None] + np.einsum('ij,pjk->pik', Minv, Dm)
    dl = (h[:, var] - h[:, [l]]) @ Minv.T
    det = np.exp(dl.sum(1)) * np.linalg.det(Jlog)
    zero = (t == 0)
    with np.errstate(divide='ignore'):
        lt = np.where(zero, dl, np.log(np.where(zero, 1.0, t)) + dl)
    tt = np.where(zero, 0.0, np.exp(lt))
    z = x * q
    Fz = np.einsum('pi,ij,pj->p', z, A, z)
    return lt, tt, det, Fz, h[:, l]


def grid1(n, p, q=0):
    """1D nodes on [0,1]: t = u^p (q = 0) or t = u^p/(u^p + (1-u)^q) (q > 0: clustering at both ends)"""
    u, wu = gl(n)
    if not q:
        return u ** p, wu * p * u ** (p - 1)
    den = u ** p + (1 - u) ** q
    t = u ** p / den
    dt = (p * u ** (p - 1) * (1 - u) ** q + q * u ** p * (1 - u) ** (q - 1)) / den ** 2
    return t, wu * dt


GRID_Q = [0]          # module default for the second-end clustering (0: pure power map)


def grid(nv, n, p, q=None):
    t1, w1 = grid1(n, p, GRID_Q[0] if q is None else q)
    T = np.array(list(itertools.product(t1, repeat=nv)))
    W = np.prod(np.array(list(itertools.product(w1, repeat=nv))), axis=1)
    return T, W


def prepare_tables(tables):
    """tables: {name: {r: {mono: arr}}} -> list of (name, r, monos (nm, nl), coeff (nm, dmax+1))"""
    out = []
    for name, tab in tables.items():
        for r, d in tab.items():
            monos = sorted(d)
            if not monos:
                continue
            dm = max(len(d[mo]) for mo in monos)
            Cm = np.zeros((len(monos), dm), complex)
            for i, mo in enumerate(monos):
                Cm[i, :len(d[mo])] = d[mo]
            out.append((name, r, np.array(monos, int), Cm))
    return out


def integrate(A, tables, n0, eps_list, n=32, p=3, lam=1.0, chunk=20000, scale=None, diag=None,
              integer_power=False):
    """Returns {name: array over eps} of I (as defined above).  integer_power: nu0 = n0 exactly (D still 4-2eps)."""
    N = len(A)
    secs = [Sector(s, N) for s in sectors(A)]
    S = scale or float(np.max(np.abs(A)))
    T, W = grid(N - 1, n, p)
    TP = prepare_tables(tables)
    eps_list = np.asarray(eps_list)
    K = len(eps_list)
    res = {name: np.zeros(K, complex) for name in tables}
    rset = sorted(set(r for _, r, _, _ in TP))
    # eps-dependent constants
    cons = []
    for e in eps_list:
        D = 4 - 2 * e
        nu0 = n0 + (0 if integer_power else e)
        nu = nu0 + (N - 1)
        cons.append(dict(D=D, nu0=nu0, nu=nu, g0=cgamma(nu0),
                         gr={r: (-0.5) ** r * cgamma(nu - r - D / 2) for r in rset}))
    info = dict(nsectors=len(secs), npoints=int(len(T) * len(secs)), max_ImFp_over_absFp_on_negative=-np.inf,
                min_absFp=np.inf, lam_used=[], min_exponent_eps0=np.inf)
    for sec in secs:
        # monomial exponents (eps = 0, r = 0): jac + M0 (nu0-1) + f (D/2 - nu)
        lam_s = lam
        # lambda control: Im F' must stay <= 0 where Re F' < 0, on a coarse probe of this sector
        Tp, _ = grid(N - 1, 12, p)
        glob_ = DEFORM_GLOBAL[0]
        for _ in range(8):
            if glob_:
                Fv = deform_global(sec, Tp, lam_s, S, A)[2]
                bad = Fv.imag > 1e-12 * np.abs(Fv)
            else:
                tt, det = deform(sec, Tp, lam_s, S)
                Fv = sec.Fp(tt)[0]
                bad = (Fv.real < 0) & (Fv.imag > 1e-12 * np.abs(Fv))
            if not np.any(bad):
                break
            lam_s /= 2
        info['lam_used'].append(lam_s)
        for c0 in range(0, len(T), chunk):
            t = T[c0:c0 + chunk]; w = W[c0:c0 + chunk]
            if glob_:
                logt, det, Fv, z, Uz, hl = deform_global(sec, t, lam_s, S, A)
                info['max_ImF_over_absF_all'] = max(info.get('max_ImF_over_absF_all', -np.inf),
                                                    float(np.max(Fv.imag / np.abs(Fv))))
                info['n_ImF_positive'] = info.get('n_ImF_positive', 0) + int(np.sum(Fv.imag > 0))
                info['min_absFp'] = min(info['min_absFp'], float(np.min(np.abs(Fv))))
                logU = np.log(Uz) - hl
                lmf_ = logt @ sec.f
                logF = np.log(Fv) - 2 * hl - lmf_      # so that lmf + logF = log F(z) - 2 log z_l
                wv = z[:, 1:] / Uz[:, None]
            else:
                tt, det = deform(sec, t, lam_s, S)
                Fv = sec.Fp(tt)[0]
                neg = Fv.real < 0
                if np.any(neg):
                    info['max_ImFp_over_absFp_on_negative'] = max(info['max_ImFp_over_absFp_on_negative'],
                                                                  float(np.max(Fv.imag[neg] / np.abs(Fv[neg]))))
                info['min_absFp'] = min(info['min_absFp'], float(np.min(np.abs(Fv))))
                logt = np.log(tt)
                x = sec.x_of(logt)                       # (npt, N)
                U = np.sum(x, axis=1)
                logU = np.log(U)
                logF = np.log(Fv)
                wv = x[:, 1:] / U[:, None]               # w_j, j >= 1
            # numerator: per table entry, sum_mono C(D) w^mono -> (npt, dmax) per (name, r)
            nump = []
            for (name, r, monos, Cm) in TP:
                mv = np.ones((len(t), len(monos)), complex)
                for j in range(monos.shape[1]):
                    ex = monos[:, j]
                    if np.any(ex):
                        mv *= wv[:, j][:, None] ** ex[None, :]
                nump.append(mv @ Cm)                 # (npt, dmax)
            ljac = logt @ sec.jac
            lx0 = logt @ sec.M[0]
            lmf = logt @ sec.f
            base = w * det
            for k, cs in enumerate(cons):
                D, nu0, nu = cs['D'], cs['nu0'], cs['nu']
                Dp = D ** np.arange(8)
                common = base * np.exp(ljac + (nu0 - 1) * lx0)
                fac = {}
                for r in rset:
                    a = D / 2 - nu + r
                    fac[r] = common * cs['gr'][r] / cs['g0'] * np.exp((nu - D - 2 * r) * logU + a * (lmf + logF))
                for (name, r, monos, Cm), Nv in zip(TP, nump):
                    Nd = Nv @ Dp[:Nv.shape[1]]
                    res[name][k] += np.sum(fac[r] * Nd)
        e0 = sec.jac + sec.M[0] * (n0 - 1) + sec.f * (2 - n0 - (N - 1))
        info['min_exponent_eps0'] = min(info['min_exponent_eps0'], float(np.min(e0)))
    if diag is not None:
        diag.update(info)
    return res


# ------------------------------------------------------------------ integrator with soft-endpoint subtraction
def _cw(n, p, b, eps):
    """1D correction constant C = 1/(b eps) - Q[t^{-1+b eps}] on the same 1D grid as grid()"""
    t, w = grid1(n, p, GRID_Q[0])
    return 1 / (b * eps) - np.sum(w * t ** (-1 + b * eps))


def grid_mixed(ps, n, q=0):
    """tensor grid with per-variable map powers ps"""
    if not ps:
        return np.zeros((1, 0)), np.ones(1)
    ts, ws = zip(*[grid1(n, pj, q) for pj in ps])
    T = np.array(list(itertools.product(*ts)))
    W = np.prod(np.array(list(itertools.product(*ws))), axis=1)
    return T, W


def integrate_sub(A, tables, n0, eps_list, n=32, p=3, lam=1.0, chunk=20000, scale=None, diag=None,
                  integer_power=False, p_soft=None):
    """As integrate(), with per-sector endpoint subtraction.  In a sector, an entry (table, r, numerator monomial)
    has the t-power  t^{e0 + b eps},  e0 = jac + (n0-1) M0 + (3-n0-N+r) f + mono.M[1:],  b = M0 - 2 f.
    Variables with e0_j = -1 (soft/collinear endpoints) are subtracted:  for W subset of S(entry) the integrand is
    evaluated on the face t_W = 0 with the singular factors stripped (deformed: (t_j - i lam t_j(1-t_j) g_j/S)/t_j
    -> 1 - i lam g_j/S) and weighted by prod_{j in W} C_j,  C_j = 1/(b_j eps) - Q_j[t^{-1+b_j eps}]."""
    N = len(A)
    nv = N - 1
    secs = [Sector(s, N) for s in sectors(A)]
    S = scale or float(np.max(np.abs(A)))
    eps_list = np.asarray(eps_list)
    K = len(eps_list)
    res = {name: np.zeros(K, complex) for name in tables}
    TP = prepare_tables(tables)
    rset = sorted(set(r for _, r, _, _ in TP))
    cons = []
    for e in eps_list:
        D = 4 - 2 * e
        nu0 = n0 + (0 if integer_power else e)
        nu = nu0 + (N - 1)
        cons.append(dict(D=D, nu0=nu0, nu=nu, g0=cgamma(nu0),
                         gr={r: (-0.5) ** r * cgamma(nu - r - D / 2) for r in rset}))
    u1, wu1 = gl(n)
    info = dict(nsectors=len(secs), npoints=0, lam_used=[], subtracted_sectors=0, max_subtraction_dim=0,
                max_ImFp_over_absFp_on_negative=-np.inf, min_absFp=np.inf, per_sector=[])
    for sec in secs:
        before = {k: v.copy() for k, v in res.items()}
        b = sec.M[0] - 2 * sec.f                       # eps coefficient of the t-exponent
        if integer_power:
            b = -sec.f                                 # nu0 = n0: only F^{D/2-nu+r} carries eps (-eps f)
        ent = []
        for (name, r, monos, Cm) in TP:
            E0 = sec.jac[None, :] + (n0 - 1) * sec.M[0][None, :] + (3 - n0 - N + r) * sec.f[None, :] \
                 + monos @ sec.M[1:]
            if np.any(E0 < -1):
                raise RuntimeError('endpoint exponent < -1 needs higher subtraction: sector l=%d' % sec.l)
            sing = (E0 == -1)
            for j in range(nv):
                if np.any(sing[:, j]) and b[j] == 0:
                    raise RuntimeError('unregulated endpoint singularity')
            ent.append((name, r, monos, Cm, E0, sing))
        Ssec = sorted(set(j for e in ent for j in np.nonzero(e[5].any(axis=0))[0]))
        if Ssec:
            info['subtracted_sectors'] += 1
            info['max_subtraction_dim'] = max(info['max_subtraction_dim'], len(Ssec))
        # lambda control on a coarse probe
        lam_s = lam
        Tp, _ = grid(nv, 12, p)
        glob_ = DEFORM_GLOBAL[0]
        if glob_:
            Minv = np.linalg.inv(sec.M[[i for i in range(N) if i != sec.l]].astype(float))
        for _ in range(8):
            if glob_:
                Fv = deform_global(sec, Tp, lam_s, S, A)[2]
                bad = Fv.imag > 1e-12 * np.abs(Fv)
            else:
                tt, det = deform(sec, Tp, lam_s, S)
                Fv = sec.Fp(tt)[0]
                bad = (Fv.real < 0) & (Fv.imag > 1e-12 * np.abs(Fv))
            if not np.any(bad):
                break
            lam_s /= 2
        info['lam_used'].append(lam_s)
        pv = [p if (p_soft is None or b[j] == 0) else p_soft for j in range(nv)]
        Cj = {j: np.array([_cw(n, pv[j], b[j], e) for e in eps_list]) for j in Ssec}
        for nW in range(len(Ssec) + 1):
            for W in itertools.combinations(Ssec, nW):
                free = [j for j in range(nv) if j not in W]
                Tf, Wf = grid_mixed([pv[j] for j in free], n, GRID_Q[0])
                # entries active for this W: every monomial row with W subset of its singular set
                act = []
                for (name, r, monos, Cm, E0, sing) in ent:
                    mask = np.all(sing[:, list(W)], axis=1) if W else np.ones(len(monos), bool)
                    if np.any(mask):
                        act.append((name, r, E0[mask], Cm[mask], monos[mask]))
                if not act:
                    continue
                wfac = np.ones(K, complex)
                for j in W:
                    wfac = wfac * Cj[j]
                for c0 in range(0, len(Tf), chunk):
                    tf = Tf[c0:c0 + chunk]; w = Wf[c0:c0 + chunk]
                    npt = len(tf)
                    t = np.zeros((npt, nv)); t[:, free] = tf
                    if glob_:
                        lt, tt, det, Fz, hl = global_point(sec, t, lam_s, S, A, Minv)
                        F = sec.Fp(tt)[0]
                        okz = np.abs(Fz) > 0
                        rz = Fz.imag[okz] / np.abs(Fz[okz])
                        if len(rz):
                            info['max_ImF_over_absF_all'] = max(info.get('max_ImF_over_absF_all', -np.inf), float(rz.max()))
                        info['n_ImF_positive'] = info.get('n_ImF_positive', 0) + int(np.sum(rz > 0))
                        # branch of log F': continued from log F(z) - 2 log z_l - f.log t' (Im F(z) <= 0); on faces
                        # (F(z) = 0) the 2 pi k of the principal log F'(t') is fixed at t_W = DELTA_FACE
                        if W:
                            td = t.copy(); td[:, list(W)] = DELTA_FACE
                            ltd, _, _, Fzd, hld = global_point(sec, td, lam_s, S, A, Minv)
                            ref = np.log(Fzd) - 2 * hld - ltd @ sec.f
                        else:
                            ref = np.log(Fz) - 2 * hl - lt @ sec.f
                        lF0 = np.log(F)
                        kk = np.round((ref.imag - lF0.imag) / (2 * np.pi))
                        logF_glob = lF0 + 2j * np.pi * kk
                        info['n_branch_shift'] = info.get('n_branch_shift', 0) + int(np.sum(kk != 0))
                        if not W:
                            info['max_branch_residual'] = max(info.get('max_branch_residual', 0.0),
                                                              float(np.max(np.abs(logF_glob - ref))))
                    else:
                        tt, det = deform(sec, t, lam_s, S)
                        F, g, _ = sec.Fp(tt)
                    info['npoints'] += npt
                    neg = F.real < 0
                    if np.any(neg):
                        info['max_ImFp_over_absFp_on_negative'] = max(
                            info['max_ImFp_over_absFp_on_negative'], float(np.max(F.imag[neg] / np.abs(F[neg]))))
                    info['min_absFp'] = min(info['min_absFp'], float(np.min(np.abs(F))))
                    rp = F.imag / np.abs(F)
                    info['max_ImFp_over_absFp_all'] = max(info.get('max_ImFp_over_absFp_all', -np.inf), float(rp.max()))
                    info['n_ImFp_positive'] = info.get('n_ImFp_positive', 0) + int(np.sum(rp > 1e-13))
                    if not glob_:
                        F0, g0, _ = sec.Fp(t.astype(complex))
                        # effective log t: log tt (free), log of the deformation ratio (on W)
                        lt = np.zeros((npt, nv), complex)
                        for j in range(nv):
                            if j in W:
                                lt[:, j] = np.log(1 - 1j * lam_s / S * (1 - t[:, j]) * g0[:, j].real)
                            else:
                                lt[:, j] = np.log(tt[:, j])
                    # x_i = prod tt^{M_i} (exact zeros on W faces)
                    xs = np.ones((npt, N), complex)
                    for i in range(N):
                        for j in range(nv):
                            if sec.M[i, j]:
                                xs[:, i] *= tt[:, j] ** sec.M[i, j]
                    U = np.sum(xs, axis=1)
                    logU = np.log(U)
                    logF = logF_glob if glob_ else np.log(F)
                    lb = lt @ b                                 # eps-coefficient log
                    base = w * det
                    for (name, r, E0, Cm, monos) in act:
                        deg = monos.sum(axis=1)
                        mv = np.exp(lt @ E0.T.astype(float)) * U[:, None] ** (-deg[None, :].astype(float))
                        Nv = mv @ Cm                            # (npt, dmax)
                        for k, cs in enumerate(cons):
                            D, nu0, nu = cs['D'], cs['nu0'], cs['nu']
                            a = D / 2 - nu + r
                            fac = base * np.exp(eps_list[k] * lb + (nu - D - 2 * r) * logU + a * logF) \
                                * cs['gr'][r] / cs['g0']
                            Nd = Nv @ (D ** np.arange(Nv.shape[1]))
                            res[name][k] += wfac[k] * np.sum(fac * Nd)
        info['per_sector'].append(dict(l=int(sec.l), jac=sec.jac.tolist(), f=sec.f.tolist(), S=[int(j) for j in Ssec],
                                       b=b.tolist(), val={k: res[k] - before[k] for k in res}))
    if diag is not None:
        diag.update(info)
    return res
