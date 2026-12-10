"""Dressed one-loop integrator for two further lines (n = 2) that are NOT of the public type (one on-shell top next
to the soft corner): both tops off shell, or the four-gluon geometry (top + massless bare gluon).

Same integrand as integ.oneloop / integ_ext.oneloop2 (Cheng-Wu on the two lines, x_off = t, x_other = 1 - t,
U = 1 + x0, F = Q(t) + x0 S(t) with Q = x^T G x + sum x_i L'_i, S = sum x_i L'_i), different point set:

* Q(t) is a real quadratic and S(t) real linear in t, so every real zero is known exactly.  [0,1] is broken at
  the zeros of Q and of S, each piece is halved, and every half has its special end at delta = 0.
* Q-type end (Q ~ q delta^k, k = 1, 2, S != 0): x0 = delta^(k-1) y; F = delta^(k-1) (q delta + y S) is
  homogeneous in (delta, y) -> Duffy split of (delta, y) in (0,Delta) x (0,Yc); the rest x0 = delta^(k-1) Yc / s.
* S-type end (S ~ sigma delta, Q != 0) and plain ends: x0 in (0, Xc) tensor; w = 1/x0 in (0, 1/Xc) with a Duffy
  split of (delta, w) (F/x0 = Q w + S is homogeneous there).
* No (t) deformation (Q real).  At each t the x0 ray is rotated, x0 -> x0 exp(-i sign(S(t)) phi): then
  Im F = |x0| S sin(-sign(S) phi) <= 0 everywhere, the zero x0* = -Q/S (real) is never swept from the -i0 side
  and the arc at infinity vanishes (integrand ~ x0^(-2+O(eps))).  Each inner x0 integral is independent (Fubini).
  flip=True rotates to the wrong side (negative control)."""
import numpy as np
import integ
from integ import G, gl, eval_tab


# positions of the external top (p3) and antitop (p4) momenta in the integer coefficient vectors over
# (k1, k2, p1, p2, p3, p4) of the native routes (strings.py)
EXTERNAL_TOPS = {4: 'p3 (top)', 5: 'p4 (antitop)'}


def external_top_identity(rcoefs):
    """The momentum identity behind d12 = m_t^2: returns 'p3 (top)' or 'p4 (antitop)' if r1 - r2 equals plus or minus
    one external on-shell top momentum exactly (integer coefficients, no loop momentum), else None."""
    d = [int(a) - int(b) for a, b in zip(rcoefs[0], rcoefs[1])]
    nz = [i for i, c in enumerate(d) if c != 0]
    if len(nz) == 1 and nz[0] in EXTERNAL_TOPS and abs(d[nz[0]]) == 1:
        return EXTERNAL_TOPS[nz[0]]
    return None


def stable_quad(geo):
    """Q(t) = x1 m1^2 + x2 m2^2 - x1 x2 d12 (x_off = t, x_other = 1 - t), d12 = (r1 - r2)^2 from the momenta
    (no cancellation between x^T G x and sum x_i L'_i).  If r1 - r2 is an external on-shell top momentum (a momentum
    identity of the route, tested on the integer coefficients geo.rcoefs), d12 is m_t^2 exactly; the binary64 value
    from the archived event (off by ~1e-15 relative) is replaced.  No tolerance is involved.  Returns (c2, c1, c0) and
    the replacement record (None if the identity does not hold)."""
    from dirac import mdot
    if getattr(geo, 'rcoefs', None) is None:
        raise ValueError('geometry without integer momentum coefficients (rcoefs): the d12 identity cannot be tested')
    o = geo.off; p = 1 - o
    d = geo.rvecs[0] - geo.rvecs[1]
    d12 = float(mdot(d, d))
    snapped = None
    which = external_top_identity(geo.rcoefs)
    if which is not None:
        mm = float(geo.m) ** 2
        snapped = dict(d12_raw=d12, d12=mm, identity='r1 - r2 = +-' + which)
        d12 = mm
    mo2, mp2 = float(geo.masses[o]) ** 2, float(geo.masses[p]) ** 2
    # t mo2 + (1-t) mp2 - t (1-t) d12
    return np.array([d12, mo2 - mp2 - d12, mp2]), snapped


def _quad_coeffs(f):
    a0 = f(0.0); a1 = f(1.0); ah = f(0.5)
    c2 = 2 * (a1 + a0 - 2 * ah); c1 = a1 - a0 - c2
    return np.array([c2, c1, a0])            # c2 t^2 + c1 t + c0


def breakpoints(geo, tol=1e-10):
    """real zeros of Q and S in [0,1] with their type and local data."""
    def Qf(t):
        x = geo.x_of(t, 0.0)
        return float(sum(geo.G[i, j] * x[i] * x[j] for i in range(2) for j in range(2)) +
                     sum(x[i] * geo.L[i] for i in range(2)))

    def Sf(t):
        x = geo.x_of(t, 0.0)
        return float(sum(x[i] * geo.L[i] for i in range(2)))
    cq, _ = stable_quad(geo); cs = np.array([Sf(1.0) - Sf(0.0), Sf(0.0)])
    assert abs(np.polyval(cq, 0.37) - Qf(0.37)) < 1e-9 * max(abs(cq).max(), geo.m ** 2)
    scale = max(abs(cq).max(), geo.m ** 2)
    pts = {0.0: None, 1.0: None}
    roots = []
    if abs(cq[0]) > tol * scale:
        roots = [r.real for r in np.roots(cq) if abs(r.imag) < 1e-12]
    elif abs(cq[1]) > tol * scale:
        roots = [-cq[2] / cq[1]]
    for r in roots:
        if -1e-9 < r < 1 + 1e-9:
            pts[min(max(r, 0.0), 1.0)] = 'Q'
    if abs(cs[0]) > tol * scale:
        r = -cs[1] / cs[0]
        if -1e-9 < r < 1 + 1e-9:
            r = min(max(r, 0.0), 1.0)
            assert pts.get(r) != 'Q', 'Q and S vanish together'
            pts[r] = 'S'
    # snap near-duplicates
    ts = sorted(pts)
    return ts, pts, cq, cs


def points_n2(geo, npts, p_rad=3, p_v=3):
    """(t, x0, weight, sign) arrays."""
    ts, typ, cq, cs = breakpoints(geo)
    nr, nv = npts[0], npts[1]
    a, wa = gl(nr); b, wb = gl(nv)
    rad = a ** p_rad; wrad = wa * p_rad * a ** (p_rad - 1)
    v = b ** p_v; wv = wb * p_v * b ** (p_v - 1)
    R, V = np.meshgrid(rad, v, indexing='ij'); WR, WV = np.meshgrid(wrad, wv, indexing='ij')
    R, V, WR, WV = R.ravel(), V.ravel(), WR.ravel(), WV.ravel()
    Qf = lambda t: np.polyval(cq, t)
    dQ = lambda t: np.polyval(np.polyder(cq), t)
    Sf = lambda t: cs[0] * t + cs[1]
    scale = max(abs(cq).max(), geo.m ** 2)
    out = []
    info = []
    for lo, hi in zip(ts[:-1], ts[1:]):
        mid = 0.5 * (lo + hi)
        for tb, dr in ((lo, 1.0), (hi, -1.0)):
            Dl = abs(mid - tb)
            kind = typ.get(tb)
            if kind == 'Q':
                q1 = dQ(tb)
                if abs(q1) > 1e-8 * scale:
                    k, q = 1, abs(q1)
                else:
                    k, q = 2, abs(cq[0])
                S0 = abs(Sf(tb))
                Yc = q * Dl / S0
                # region A: Duffy on (delta/Dl, y/Yc)
                for sec in (0, 1):
                    A_, B_ = (R, R * V) if sec == 0 else (R * V, R)
                    d = Dl * A_; y = Yc * B_
                    x0 = d ** (k - 1) * y
                    w = WR * WV * R * Dl * Yc * d ** (k - 1)
                    out.append((tb + dr * d, x0, w))
                # region B: x0 = d^(k-1) Yc / s
                d = Dl * R; s = V
                x0 = d ** (k - 1) * Yc / s
                w = WR * WV * Dl * d ** (k - 1) * Yc / s ** 2
                out.append((tb + dr * d, x0, w))
                info.append(dict(end=tb, side=dr, kind='Q', order=k, Yc=Yc, Delta=Dl))
            else:
                Q0 = abs(Qf(tb)); s1 = abs(cs[0])
                Xc = Q0 / max(abs(Sf(tb)), s1 * Dl)
                # region A: tensor (delta, x0) clustered at 0 in both
                d = Dl * R; x0 = Xc * V
                out.append((tb + dr * d, x0, WR * WV * Dl * Xc))
                # region B: w = 1/x0 in (0, 1/Xc), Duffy on (delta/Dl, w Xc)
                for sec in (0, 1):
                    A_, B_ = (R, R * V) if sec == 0 else (R * V, R)
                    d = Dl * A_
                    x0 = Xc / B_
                    w = WR * WV * R * Dl * Xc / B_ ** 2
                    out.append((tb + dr * d, x0, w))
                info.append(dict(end=tb, side=dr, kind=kind or 'plain', Xc=Xc, Delta=Dl))
    t = np.concatenate([o[0] for o in out]); x0 = np.concatenate([o[1] for o in out])
    w = np.concatenate([o[2] for o in out])
    sgn = -np.sign(Sf(t)); sgn[sgn == 0] = 1.0
    return t, x0, w, sgn, dict(breaks=[(t_, typ[t_]) for t_ in ts], ends=info, Q_coeffs=list(map(float, cq)),
                               S_coeffs=list(map(float, cs)))


def oneloop_n2(geo, tabs, nu0_int, eps_list, npts=(256, 256, 1), phi=0.3, p_rad=3, p_v=3, flip=False,
               eps_in_nu0=True, chunk=40000, return_diag=False):
    assert geo.n == 2
    T_all, X_all, W_all, S_all, pinfo = points_n2(geo, npts, p_rad, p_v)
    cq, snapped = stable_quad(geo); cs = np.array(pinfo['S_coeffs'])
    pinfo['d12_snap'] = snapped
    if flip:
        S_all = -S_all
    n = 2
    res = np.zeros(len(eps_list), complex)
    diag = dict(max_ImF_over_absF=-np.inf, min_absF=np.inf, npoints=int(T_all.size), points=pinfo,
                flipped_rotation_points=int(np.count_nonzero(S_all < 0)), param='n2-breakpoints')
    consts = []
    for eps in eps_list:
        D = 4 - 2 * eps
        nu0 = nu0_int + (eps if eps_in_nu0 else 0)
        nu = nu0 + n
        consts.append((D, nu0, nu, {r: G(nu - r - D / 2) for r in tabs}, G(nu0)))
    for c0 in range(0, T_all.size, chunk):
        sl = slice(c0, c0 + chunk)
        tt, X, W, sg = T_all[sl], X_all[sl], W_all[sl], S_all[sl]
        x = geo.x_of(tt, 0 * tt)
        rot = np.exp(1j * phi * sg)
        yy = X * rot
        U = 1 + yy
        w = [xi / U for xi in x]
        # F = Q + x0 S with the stable Q (see stable_quad); S = sum x_i L'_i
        F = np.polyval(cq, tt) + yy * (cs[0] * tt + cs[1])
        diag['max_ImF_over_absF'] = max(diag['max_ImF_over_absF'], float(np.max(F.imag / np.abs(F))))
        diag['min_absF'] = min(diag['min_absF'], float(np.min(np.abs(F))))
        lx0 = np.log(yy)
        lU = np.log(U)
        lF = np.log(F)
        base = W * rot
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
