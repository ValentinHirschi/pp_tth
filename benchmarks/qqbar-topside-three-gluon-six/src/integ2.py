"""One-loop integrals with one massless line of power nu0 (x0 line) and n further lines (k + r_i, mass m_i,
power 1), raw measure d^Dk/(i pi^{D/2}), propagators -(k+r)^2 + m^2 - i0, (-k^2 - i0)^{nu0}:

  I = (1/Gamma(nu0)) int_0^inf dx0 x0^{nu0-1} int_simplex sum_r (-1/2)^r Gamma(nu-r-D/2)
        U^{nu-D-2r} F^{D/2-nu+r} N_r(w),   U = 1 + x0,  w_i = x_i/U,
  F = (sum x r)^2 + U sum x_i beta_i = A(x) + x0 B(x),   beta_i = m_i^2 - r_i^2 .

Route 1 (primary, `oneloop`): Cheng-Wu on the n lines; t = summed parameter of the lines with beta != 0
(S1) when on-shell lines (S0) exist, x0 = y/t (so F = A + y B/t), Duffy split of the (t, y) corner,
deformation of (t, u) against A, rotation y -> y e^{i phi}.  Generalises the public integ.oneloop
(qqbar-topline-eight-bubble) to massless lines and to S1 with two lines.
Route 2 (`fullsimplex`): all n+1 lines in one simplex, x0 = 1 - rho, x_i = rho xi_i, F = rho Ft,
Ft = rho (sum xi r)^2 + sum xi beta; deformation of (rho, xi) against Ft; no rotation, no y scaling.
"""
import numpy as np
import mpmath as mp
from integ import G, gl, eval_tab
from dirac import mdot


class Lines:
    def __init__(self, rvecs, masses, mt):
        self.r = [np.asarray(v, float) for v in rvecs]
        self.mass = list(masses)
        self.n = len(self.r)
        self.m = mt
        self.G = np.array([[mdot(a, b) for b in self.r] for a in self.r])
        self.beta = np.array([mm * mm - mdot(a, a) for a, mm in zip(self.r, self.mass)])
        sc = max(np.abs(self.beta).max(), mt * mt)
        self.S0 = [i for i in range(self.n) if abs(self.beta[i]) < 1e-9 * sc]
        self.S1 = [i for i in range(self.n) if i not in self.S0]
        n0, n1 = len(self.S0), len(self.S1)
        if self.n == 1:
            assert n1 == 1
            self.mode = 'n1'
        elif n0 == 0:
            assert self.n == 2
            self.mode = 'u'
        else:
            self.mode = {(1, 1): 't', (2, 1): 'tu1', (1, 2): 'tu0'}[(n1, n0)]
        self.has_t = self.mode in ('t', 'tu1', 'tu0')
        self.has_u = self.mode in ('u', 'tu1', 'tu0')
        self.cy = mt * mt / max(np.abs(self.beta[self.S1]).max(), 1.0)
        # cancellation-free (homogeneous) form of A on sum(x) = 1:
        #   A = sum_i m_i^2 x_i^2 + sum_{i<j} x_i x_j (m_i^2 + m_j^2 - (r_i - r_j)^2)
        m2 = [mm * mm for mm in self.mass]
        self.C = np.array([[m2[i] if i == j else
                            (m2[i] + m2[j] - mdot(self.r[i] - self.r[j], self.r[i] - self.r[j]) if i < j else 0.0)
                            for j in range(self.n)] for i in range(self.n)])

    def x_of(self, t, u, tc=None, uc=None):
        """tc = 1 - t and uc = 1 - u may be passed explicitly (exact near t = 1 or u = 1)"""
        x = [None] * self.n
        md = self.mode
        if tc is None:
            tc = 1 - t
        if uc is None:
            uc = 1 - u
        if md == 'n1':
            x[0] = 1.0 + 0 * u
            return x, 1.0
        if md == 'u':
            x[self.S1[0]] = u; x[self.S1[1]] = uc
            return x, 1.0
        if md == 't':
            x[self.S1[0]] = t; x[self.S0[0]] = tc
            return x, 1.0
        if md == 'tu1':
            x[self.S1[0]] = t * u; x[self.S1[1]] = t * uc; x[self.S0[0]] = tc
            return x, t
        if md == 'tu0':
            x[self.S1[0]] = t; x[self.S0[0]] = tc * u; x[self.S0[1]] = tc * uc
            return x, tc
        raise ValueError(md)

    def A(self, t, u, tc=None, uc=None):
        x, _ = self.x_of(t, u, tc, uc)
        q = 0
        for i in range(self.n):
            for j in range(i, self.n):
                if self.C[i, j] != 0:
                    q = q + self.C[i, j] * x[i] * x[j]
        return q

    def A_old(self, t, u):
        """original (cancelling) form, kept for the equivalence test"""
        x, _ = self.x_of(t, u)
        q = 0
        for i in range(self.n):
            for j in range(self.n):
                q = q + self.G[i, j] * x[i] * x[j]
            q = q + self.beta[i] * x[i]
        return q

    def Bt(self, t, u, tc=None, uc=None):
        """B / t (t-modes) or B (others)"""
        x, _ = self.x_of(t, u, tc, uc)
        b = 0
        for i in self.S1:
            b = b + self.beta[i] * x[i]
        return b / t if self.has_t else b


def _grad(f, t, u, tc, uc, h=1e-30):
    return (f(t + 1j * h, u, tc - 1j * h, uc)).imag / h, (f(t, u + 1j * h, tc, uc - 1j * h)).imag / h


def deform(L, t, u, lam, scale, tc=None, uc=None, return_c=False):
    """t -> t - i lam t(1-t) A_t/scale, u -> u - i lam u(1-u) A_u/scale (active variables only);
    exact Jacobian (A is quadratic in t at fixed u and in u at fixed t)."""
    if tc is None:
        tc = 1 - t
    if uc is None:
        uc = 1 - u
    c = -1j * lam / scale
    f = L.A
    At, Au = _grad(f, t, u, tc, uc)
    at = 1.0 if L.has_t else 0.0
    au = 1.0 if L.has_u else 0.0
    dt = at * c * t * tc * At
    du = au * c * u * uc * Au
    tt, ttc = t + dt, tc - dt
    uu, uuc = u + du, uc - du
    h = 0.5
    Atp, Aup = _grad(f, t + h, u, tc - h, uc); Atm, Aum = _grad(f, t - h, u, tc + h, uc)
    Att = (Atp - Atm) / (2 * h); Aut = (Aup - Aum) / (2 * h)
    Atp, Aup = _grad(f, t, u + h, tc, uc - h); Atm, Aum = _grad(f, t, u - h, tc, uc + h)
    Atu = (Atp - Atm) / (2 * h); Auu = (Aup - Aum) / (2 * h)
    J11 = 1 + at * c * ((tc - t) * At + t * tc * Att)
    J12 = at * c * t * tc * Atu
    J21 = au * c * u * uc * Aut
    J22 = 1 + au * c * ((uc - u) * Au + u * uc * Auu)
    if return_c:
        return tt, uu, J11 * J22 - J12 * J21, ttc, uuc
    return tt, uu, J11 * J22 - J12 * J21


def pmap(n, p):
    a, w = gl(n)
    return a ** p, w * p * a ** (p - 1)


def qmap01(n):
    """quintic map on (0,1): clusters both endpoints"""
    a, w = gl(n)
    return 10 * a ** 3 - 15 * a ** 4 + 6 * a ** 5, w * 30 * a ** 2 * (1 - a) ** 2


def sq_duffy(nr, nv, p_r, p_v):
    """unit square, integrable corner singularity at (0,0): two Duffy sectors"""
    rad, wr = pmap(nr, p_r); v, wv = pmap(nv, p_v)
    R, V = np.meshgrid(rad, v, indexing='ij'); WR, WV = np.meshgrid(wr, wv, indexing='ij')
    a = np.concatenate([R.ravel(), (R * V).ravel()]); b = np.concatenate([(R * V).ravel(), R.ravel()])
    w = np.concatenate([(WR * WV * R).ravel()] * 2)
    return a, b, w


def cube_duffy_sectors(nr, nv, p_r, p_v):
    """as cube_duffy, one Duffy sector at a time (memory)"""
    rad, wr = pmap(nr, p_r); v, wv = pmap(nv, p_v)
    R, V1, V2 = np.meshgrid(rad, v, v, indexing='ij')
    WR, W1, W2 = np.meshgrid(wr, wv, wv, indexing='ij')
    R, V1, V2 = R.ravel(), V1.ravel(), V2.ravel()
    wgt = (WR * W1 * W2).ravel() * R ** 2
    del WR, W1, W2
    yield R, R * V1, R * V2, wgt
    yield R * V1, R, R * V2, wgt
    yield R * V1, R * V2, R, wgt


def cube_duffy(nr, nv, p_r, p_v):
    """unit cube, corner singularity at the origin: three Duffy sectors"""
    rad, wr = pmap(nr, p_r); v, wv = pmap(nv, p_v)
    R, V1, V2 = np.meshgrid(rad, v, v, indexing='ij')
    WR, W1, W2 = np.meshgrid(wr, wv, wv, indexing='ij')
    R, V1, V2 = R.ravel(), V1.ravel(), V2.ravel()
    wgt = (WR * W1 * W2).ravel() * R ** 2
    sectors = ((R, R * V1, R * V2), (R * V1, R, R * V2), (R * V1, R * V2, R))
    xs = [np.concatenate([s[i] for s in sectors]) for i in range(3)]   # coordinate i across sectors
    return xs[0], xs[1], xs[2], np.concatenate([wgt] * 3)


BLK = []
CORNER_MAP, CORNER_P = 'sqrt', 6


def point_blocks(L, npts, p_rad=3, p_v=3):
    """(t, u, y, w).  Singular corners handled by Duffy sectors: (t=0, y=0) of the x0 = y/t scaling, and
    the massless-only corner (gluon parameter -> 1, y -> 0) where A = 0 (three-gluon graphs; harmless
    otherwise).  Region B: y = c/s, s in (0,1)."""
    nr, nv, nu = npts
    c = L.cy
    md = L.mode
    def add(t, u, y, w, tc=None, uc=None):
        one = np.ones_like(w)
        t = np.asarray(t, float) * one; u = np.asarray(u, float) * one
        return (t, u, y * one, w, 1 - t if tc is None else np.asarray(tc, float) * one,
                1 - u if uc is None else np.asarray(uc, float) * one)

    sb, wsb = pmap(nv, p_v)                       # region B variable s (y = c/s)
    if md == 'n1':
        a, wa = pmap(nr, p_rad)
        yield add(1.0, 0.5, c * a, c * wa)
        yield add(1.0, 0.5, c / sb, wsb * c / sb ** 2)
    elif md == 't' or md == 'tu0':
        a, b, w = sq_duffy(nr, nv, p_rad, p_v)
        tq, wq = qmap01(nr)
        Tq, S = np.meshgrid(tq, sb, indexing='ij'); Wq, WS = np.meshgrid(wq, wsb, indexing='ij')
        blocks = (lambda: add(0.5 * a, 0.5, c * b, 0.5 * c * w),                 # A1: t in (0,1/2), corner (0,0)
                  lambda: add(1 - 0.5 * a, 0.5, c * b, 0.5 * c * w, tc=0.5 * a),  # A2: t in (1/2,1), corner (1,0)
                  lambda: add(Tq.ravel(), 0.5, (c / S).ravel(), (Wq * WS * c / S ** 2).ravel()))
        uu, wu = gl(nu)
        for mk in blocks:
            t, _, y, w_, tc, _ = mk()
            if md == 't':
                yield t, _, y, w_, tc, 1 - _
            else:
                yield (np.repeat(t, nu), np.tile(uu, t.size), np.repeat(y, nu), np.repeat(w_, nu) * np.tile(wu, t.size),
                       np.repeat(tc, nu), np.tile(1 - uu, t.size))
    elif md == 'u':
        # power 2 maps: with a = R or R V, a^(-1/2) R^(-eps) -> smooth up to r^(-2 eps), sqrt(a) analytic
        a, b, w = sq_duffy(nr, nv, CORNER_P, CORNER_P)
        # corner (u=1, y=0): A ~ (1-u)^2 m^2 (gluon + top adjacent to an on-shell leg): 1-u = sqrt(a)/2
        if CORNER_MAP == 'sqrt':
            yield add(1.0, 1 - 0.5 * np.sqrt(a), c * b, 0.25 * c * w / np.sqrt(a), uc=0.5 * np.sqrt(a))
        else:
            yield add(1.0, 1 - 0.5 * a, c * b, 0.5 * c * w, uc=0.5 * a)
        uq, wq = qmap01(nu); z, wz = pmap(nr, p_rad)
        Uq, Z = np.meshgrid(0.5 * uq, z, indexing='ij'); Wq, WZ = np.meshgrid(0.5 * wq, wz, indexing='ij')
        yield add(1.0, Uq.ravel(), (c * Z).ravel(), (Wq * WZ * c).ravel())
        uq, wq = qmap01(nu)
        Uq, S = np.meshgrid(uq, sb, indexing='ij'); Wq, WS = np.meshgrid(wq, wsb, indexing='ij')
        yield add(1.0, Uq.ravel(), (c / S).ravel(), (Wq * WS * c / S ** 2).ravel())
    elif md == 'tu1':
        uq, wq = qmap01(nu)
        a, b, w = sq_duffy(nr, nv, p_rad, p_v)                # A1: t in (0,1/2), corner (t=0, y=0), u full
        h = a.size // 2                                       # the two Duffy sectors as separate blocks
        for sl in (slice(0, h), slice(h, None)):
            A_, Uq = np.meshgrid(a[sl], uq, indexing='ij'); B_, _ = np.meshgrid(b[sl], uq, indexing='ij')
            W_, Wq = np.meshgrid(w[sl], wq, indexing='ij')
            yield add((0.5 * A_).ravel(), Uq.ravel(), (c * B_).ravel(), (0.5 * c * W_ * Wq).ravel())
            del A_, B_, W_, Uq, Wq
        tq, wtq = qmap01(nr); uh, wuh = qmap01(nu); z, wz = pmap(nv, p_v)   # A2: t,u in (1/2,1)x(0,1/2)
        Tq, Uh, Z = np.meshgrid(0.5 + 0.5 * tq, 0.5 * uh, z, indexing='ij')
        WT, WU, WZ = np.meshgrid(0.5 * wtq, 0.5 * wuh, wz, indexing='ij')
        TQC, _, _ = np.meshgrid(0.5 - 0.5 * tq, uh, z, indexing='ij')            # 1 - t, exact
        yield add(Tq.ravel(), Uh.ravel(), (c * Z).ravel(), (WT * WU * WZ * c).ravel(), tc=TQC.ravel())
        for x1, x2, x3, w in cube_duffy_sectors(nr, nv, CORNER_P, CORNER_P):   # A3: corner (t=1, u=1, y=0)
          # A ~ (m^2 - qB^2) (1-t) + m^2 (1-u)^2 near the corner: 1-u = sqrt(x2)/2 makes it linear
          if CORNER_MAP == 'sqrt':
            yield add(1 - 0.5 * x1, 1 - 0.5 * np.sqrt(x2), c * x3, 0.125 * c * w / np.sqrt(x2), tc=0.5 * x1, uc=0.5 * np.sqrt(x2))
          else:
            yield add(1 - 0.5 * x1, 1 - 0.5 * x2, c * x3, 0.25 * c * w, tc=0.5 * x1, uc=0.5 * x2)
          del x1, x2, x3, w
        tq, wtq = qmap01(nr)                                   # B: y > c
        Tq, Uq, S = np.meshgrid(tq, uq, sb, indexing='ij')
        WT, WU, WS = np.meshgrid(wtq, wq, wsb, indexing='ij')
        yield add(Tq.ravel(), Uq.ravel(), (c / S).ravel(), (WT * WU * WS * c / S ** 2).ravel())
    else:
        raise ValueError(md)


def points(L, npts, p_rad=3, p_v=3):
    """all blocks concatenated: (t, u, y, w, 1-t, 1-u); block sizes in BLK"""
    bl = list(point_blocks(L, npts, p_rad, p_v))
    BLK.clear(); BLK.extend(len(b[3]) for b in bl)
    return tuple(np.concatenate([b[k] for b in bl]) for k in range(6))


def oneloop(L, tabs, nu0_int, eps_list, npts=(48, 48, 48), lam=1.0, phi=0.3, p_rad=3, p_v=3,
            eps_coeff=1, return_diag=False, chunk=30000, block=None):
    """nu0 = nu0_int + eps_coeff*eps (eps_coeff = 0: integer power, bubble factor set to 1).
    block=j restricts to the j-th point block of points() (diagnostics)."""
    BLK.clear()
    scale = max(np.abs(L.beta).max(), L.m ** 2, np.abs(L.G).max(), 1.0)
    n = L.n
    res = np.zeros(len(eps_list), complex)
    diag = dict(max_ImF_over_absF=-np.inf, min_absF=np.inf, npoints=0)
    consts = []
    for eps in eps_list:
        D = 4 - 2 * eps
        nu0 = nu0_int + eps_coeff * eps
        nu = nu0 + n
        consts.append((D, nu0, nu, {r: G(nu - r - D / 2) for r in tabs}, G(nu0)))
    for ib, (T_all, U_all, Y_all, W_all, TC_all, UC_all) in enumerate(point_blocks(L, npts, p_rad, p_v)):
      BLK.append(len(W_all))
      if block is not None and ib != block:
        continue
      diag['npoints'] += int(T_all.size)
      for c0 in range(0, T_all.size, chunk):
        sl = slice(c0, c0 + chunk)
        T, Uu, Y, W = T_all[sl], U_all[sl], Y_all[sl], W_all[sl]
        tt, uu, J, ttc, uuc = deform(L, T, Uu, lam, scale, TC_all[sl], UC_all[sl], return_c=True)
        yy = Y * np.exp(1j * phi)
        x, Js = L.x_of(tt, uu, ttc, uuc)
        if L.has_t:
            lx0 = np.log(yy) - np.log(tt)
            lU = np.log(tt + yy) - np.log(tt)
            U = (tt + yy) / tt
            F = L.A(tt, uu, ttc, uuc) + yy * L.Bt(tt, uu, ttc, uuc)
            base = W * J * np.exp(1j * phi) / tt * Js
        else:
            lx0 = np.log(yy)
            lU = np.log(1 + yy)
            U = 1 + yy
            F = L.A(tt, uu, ttc, uuc) + yy * L.Bt(tt, uu, ttc, uuc)
            base = W * J * np.exp(1j * phi) * Js
        diag['max_ImF_over_absF'] = max(diag['max_ImF_over_absF'], float(np.max(F.imag / np.abs(F))))
        diag['min_absF'] = min(diag['min_absF'], float(np.min(np.abs(F))))
        lF = np.log(F)
        w = [xi / U for xi in x]
        for k, (D, nu0, nu, gr, g0) in enumerate(consts):
            common = base * np.exp((nu0 - 1) * lx0) / g0
            acc = 0
            for r, tab in tabs.items():
                N = eval_tab(tab, w, D)
                if np.isscalar(N) and N == 0:
                    continue
                acc = acc + np.sum(common * (-0.5) ** r * gr[r] *
                                   np.exp((nu - D - 2 * r) * lU + (D / 2 - nu + r) * lF) * N)
            res[k] += acc
    return (res, diag) if return_diag else res


# ------------------------------------------------------------------ route 2
def qmap(n):
    a, w = gl(n)
    return 10 * a ** 3 - 15 * a ** 4 + 6 * a ** 5, w * 30 * a ** 2 * (1 - a) ** 2


def fullsimplex(L, tabs, nu0_int, eps_list, npts=(64, 64, 32), lam=0.5, eps_coeff=1, return_diag=False,
                chunk=30000):
    """all lines in one simplex; x0 = 1 - rho, (x_1..x_n) = rho (xi_1..xi_n); n = 1, 2 or 3.
    Deformation z -> z - i lam z(1-z) dFt/dz / scale of every variable (rho, v1, v2), exact-enough
    Jacobian by complex-step gradient and central differences (Ft is at most quadratic per variable)."""
    n = L.n
    nr, nv1, nv2 = npts
    rho, wr = qmap(nr)
    if n == 1:
        grids = [rho]; wts = [wr]
    elif n == 2:
        v1, w1 = qmap(nv1)
        R, V1 = np.meshgrid(rho, v1, indexing='ij'); WR, W1 = np.meshgrid(wr, w1, indexing='ij')
        grids = [R.ravel(), V1.ravel()]; wts = [(WR * W1).ravel()]
    else:
        v1, w1 = qmap(nv1); v2, w2 = qmap(nv2)
        R, V1, V2 = np.meshgrid(rho, v1, v2, indexing='ij')
        WR, W1, W2 = np.meshgrid(wr, w1, w2, indexing='ij')
        grids = [R.ravel(), V1.ravel(), V2.ravel()]; wts = [(WR * W1 * W2).ravel()]
    Wt = wts[0] if n > 1 else wr
    scale = max(np.abs(L.beta).max(), L.m ** 2, np.abs(L.G).max(), 1.0)

    def xis(v):
        if n == 1:
            return [1.0 + 0 * v[0]], 1.0
        if n == 2:
            return [v[1], 1 - v[1]], 1.0
        return [v[1], (1 - v[1]) * v[2], (1 - v[1]) * (1 - v[2])], (1 - v[1])

    def Ft(v):
        xi, _ = xis(v)
        q = 0
        for i in range(n):
            for j in range(n):
                q = q + L.G[i, j] * xi[i] * xi[j]
        q = q * v[0]
        for i in range(n):
            q = q + L.beta[i] * xi[i]
        return q

    nv = len(grids)
    consts = []
    for eps in eps_list:
        D = 4 - 2 * eps
        nu0 = nu0_int + eps_coeff * eps
        nu = nu0 + n
        consts.append((D, nu0, nu, {r: G(nu - r - D / 2) for r in tabs}, G(nu0)))
    res = np.zeros(len(eps_list), complex)
    diag = dict(max_ImF_over_absF=-np.inf, npoints=int(grids[0].size))
    c = -1j * lam / scale
    Ffull = lambda v: v[0] * Ft(v)          # deform against F = rho Ft itself
    h = 1e-30

    def zmap(vr):
        g = [Ffull([x + 1j * h * (b == a) for b, x in enumerate(vr)]).imag / h for a in range(nv)]
        return [vr[a] + c * vr[a] * (1 - vr[a]) * g[a] for a in range(nv)]

    for c0 in range(0, grids[0].size, chunk):
        v = [g[c0:c0 + chunk].astype(float) for g in grids]
        W = Wt[c0:c0 + chunk]
        z = zmap(v)
        hh = 1e-5
        Jm = np.zeros((nv, nv) + v[0].shape, complex)
        for b in range(nv):
            vp = [x.copy() for x in v]; vm = [x.copy() for x in v]
            vp[b] = vp[b] + hh; vm[b] = vm[b] - hh
            zp, zm = zmap(vp), zmap(vm)
            for a in range(nv):
                Jm[a, b] = (zp[a] - zm[a]) / (2 * hh)
        if nv == 1:
            J = Jm[0, 0]
        elif nv == 2:
            J = Jm[0, 0] * Jm[1, 1] - Jm[0, 1] * Jm[1, 0]
        else:
            J = (Jm[0, 0] * (Jm[1, 1] * Jm[2, 2] - Jm[1, 2] * Jm[2, 1])
                 - Jm[0, 1] * (Jm[1, 0] * Jm[2, 2] - Jm[1, 2] * Jm[2, 0])
                 + Jm[0, 2] * (Jm[1, 0] * Jm[2, 1] - Jm[1, 1] * Jm[2, 0]))
        rho_c = z[0]
        xi, Jxi = xis(z)
        Fv = Ft(z)
        F = rho_c * Fv
        diag['max_ImF_over_absF'] = max(diag['max_ImF_over_absF'], float(np.max(F.imag / np.abs(F))))
        lrho = np.log(rho_c); lF = lrho + np.log(Fv); lx0 = np.log(1 - rho_c)
        w = [rho_c * x for x in xi]
        base = W * J * Jxi * np.exp((n - 1) * lrho)
        for k, (D, nu0, nu, gr, g0) in enumerate(consts):
            common = base * np.exp((nu0 - 1) * lx0) / g0
            acc = 0
            for r, tab in tabs.items():
                N = eval_tab(tab, w, D)
                if np.isscalar(N) and N == 0:
                    continue
                acc = acc + np.sum(common * (-0.5) ** r * gr[r] * np.exp((D / 2 - nu + r) * lF) * N)
            res[k] += acc
    return (res, diag) if return_diag else res
