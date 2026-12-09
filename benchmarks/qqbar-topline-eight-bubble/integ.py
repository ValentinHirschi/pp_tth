"""One-loop integrals with a massless line of power nu0 (= 1+eps metric, 2+eps longitudinal)
and n top lines, raw measure d^Dk/(i pi^{D/2}), all propagators -(k+r)^2+m^2-i0, (-k^2-i0)^nu0:
   I = (1/Gamma(nu0)) int_0^inf dx0 x0^{nu0-1} int_simplex dx_t  sum_r (-1/2)^r Gamma(nu-r-D/2)
         U^{nu-D-2r} F^{D/2-nu+r} N_r(w),     U = 1 + x0,  w_t = x_t/U,  F = x^T G x + U x_s L'
(Cheng-Wu on the top parameters; x_s = parameter of the single off-shell top, L' = m^2 - r_s^2).
Variables: t = x_s, u (remaining on-shell simplex), y = x0 t  (soft scaling), Duffy split of the
(t, z(y)) corner, deformation t,u -> t - i lam t(1-t) dQ/dt ... (Q = F at y = 0) and y -> y e^{i phi}.
All eps on a circle are evaluated from the same logs."""
import math
import numpy as np
import mpmath as mp


def G(z):
    """complex Gamma of a scalar (double precision from mpmath)"""
    return complex(mp.gamma(mp.mpc(z)))


def gl(n):
    x, w = np.polynomial.legendre.leggauss(n)
    return (x + 1) / 2, w / 2


def eval_tab(tab_r, w, D):
    out = 0
    for mono, arr in tab_r.items():
        c = np.polyval(arr[::-1], D)
        if c == 0:
            continue
        term = c
        for wt, e in zip(w, mono):
            if e:
                term = term * wt ** e
        out = out + term
    return out


class Geometry:
    def __init__(self, rvecs, off, m):
        from dirac import mdot
        self.n = len(rvecs)
        self.off = off
        self.m = m
        self.G = np.array([[mdot(a, b) for b in rvecs] for a in rvecs])
        self.Lp = m * m - self.G[off, off]
        self.on = [i for i in range(self.n) if i != off]

    def x_of(self, t, u):
        x = [None] * self.n
        x[self.off] = t
        if self.n == 3:
            x[self.on[0]] = (1 - t) * u
            x[self.on[1]] = (1 - t) * (1 - u)
        elif self.n == 2:
            x[self.on[0]] = 1 - t
        return x

    def Q(self, t, u):
        x = self.x_of(t, u)
        q = 0
        for i in range(self.n):
            for j in range(self.n):
                q = q + self.G[i, j] * x[i] * x[j]
        return q + t * self.Lp

    def grad(self, t, u, h=1e-30):
        # complex-step derivatives of the real polynomial Q
        dt = (self.Q(t + 1j * h, u)).imag / h
        du = (self.Q(t, u + 1j * h)).imag / h if self.n == 3 else 0 * t
        return dt, du


def deform(geo, t, u, lam, scale, jac='exact'):
    """returns tt, uu (complex) and the Jacobian det d(tt,uu)/d(t,u) of
        tt = t - i lam t(1-t) Q_t / scale,   uu = u - i lam u(1-u) Q_u / scale.
    Q is quadratic in t at fixed u and quadratic in u at fixed t (x is bilinear in t, u), so Q_t, Q_u
    (complex step) are exact and their central differences with a finite step h = 1/2 give Q_tt, Q_tu,
    Q_uu exactly: the Jacobian is exact up to rounding.  jac='fd' is the historical producer Jacobian
    (central differences of tt, uu with h = 1e-6, an O(h^2) ~ 1e-12 relative bias), kept as a mutation."""
    c = -1j * lam / scale
    Qt, Qu = geo.grad(t, u)
    tt = t + c * t * (1 - t) * Qt
    uu = u + c * u * (1 - u) * Qu
    if jac == 'fd':
        def dfm(t, u):
            dt, du = geo.grad(t, u)
            return t + c * t * (1 - t) * dt, u + c * u * (1 - u) * du
        h = 1e-6
        tp, up = dfm(t + h, u); tm, um = dfm(t - h, u)
        J11 = (tp - tm) / (2 * h); J21 = (up - um) / (2 * h)
        if geo.n == 3:
            tp, up = dfm(t, u + h); tm, um = dfm(t, u - h)
            return tt, uu, J11 * (up - um) / (2 * h) - (tp - tm) / (2 * h) * J21
        return tt, uu, J11
    h = 0.5
    Qt_p, Qu_p = geo.grad(t + h, u); Qt_m, Qu_m = geo.grad(t - h, u)
    Qtt = (Qt_p - Qt_m) / (2 * h)
    J11 = 1 + c * ((1 - 2 * t) * Qt + t * (1 - t) * Qtt)
    if geo.n != 3:
        return tt, uu, J11
    Qut = (Qu_p - Qu_m) / (2 * h)
    Qt_p, Qu_p = geo.grad(t, u + h); Qt_m, Qu_m = geo.grad(t, u - h)
    Qtu = (Qt_p - Qt_m) / (2 * h); Quu = (Qu_p - Qu_m) / (2 * h)
    J12 = c * t * (1 - t) * Qtu
    J21 = c * u * (1 - u) * Qut
    J22 = 1 + c * ((1 - 2 * u) * Qu + u * (1 - u) * Quu)
    return tt, uu, J11 * J22 - J12 * J21


def points(geo, npts, p_rad=3, p_v=3, ycut=None):
    """real integration points (t, u, y) with weights.  Region A: y in (0, c), Duffy split of the
    (t, z = y/c) corner; region B: y = c/s in (c, inf), tensor product in (t, s).  c = m^2/|L'|."""
    c = geo.m ** 2 / abs(geo.Lp) if ycut is None else ycut
    nr, nv, nu = npts
    a, wa = gl(nr); b, wb = gl(nv)
    rad = a ** p_rad; wrad = wa * p_rad * a ** (p_rad - 1)
    v = b ** p_v; wv = wb * p_v * b ** (p_v - 1)
    R, V = np.meshgrid(rad, v, indexing='ij'); WR, WV = np.meshgrid(wrad, wv, indexing='ij')
    pts = []
    for sector in (0, 1):
        if sector == 0:   # z = t v, radial t
            t = R; z = R * V; wgt = WR * WV * R
        else:             # t = z v, radial z
            z = R; t = R * V; wgt = WR * WV * R
        pts.append((t.ravel(), (c * z).ravel(), (wgt * c).ravel()))
    # region B: t = rad (power map), y = c / s, s = v (power map)
    t = R; s = V
    pts.append((t.ravel(), (c / s).ravel(), (WR * WV * c / s ** 2).ravel()))
    t = np.concatenate([p[0] for p in pts]); y = np.concatenate([p[1] for p in pts])
    w = np.concatenate([p[2] for p in pts])
    if geo.n == 3:
        uu, wu = gl(nu)
        T = np.repeat(t, nu); Y = np.repeat(y, nu); W = np.repeat(w, nu) * np.tile(wu, t.size)
        U = np.tile(uu, t.size)
        return T, U, Y, W
    return t, np.zeros_like(t), y, w


def oneloop(geo, tabs, nu0_int, eps_list, npts=(40, 40, 40), lam=1.0, phi=0.3, p_rad=3, p_v=3,
            return_diag=False, chunk=40000, jac='exact'):
    """tabs: {r: {mono: arr}} numerator tables. nu0 = nu0_int + eps. Returns array over eps.
    The point set is processed in chunks (memory only; the sum is unchanged up to rounding)."""
    T_all, U_all, Y_all, W_all = points(geo, npts, p_rad, p_v)
    scale = abs(geo.Lp) + geo.m ** 2 + max(abs(geo.G).max(), 1.0)
    n = geo.n
    res = np.zeros(len(eps_list), complex)
    diag = dict(max_ImF_over_absF=-np.inf, min_absF=np.inf, npoints=int(T_all.size))
    consts = []
    for eps in eps_list:
        D = 4 - 2 * eps
        nu0 = nu0_int + eps
        nu = nu0 + n
        consts.append((D, nu0, nu, {r: G(nu - r - D / 2) for r in tabs}, G(nu0)))
    for c0 in range(0, T_all.size, chunk):
        sl = slice(c0, c0 + chunk)
        T, Uu, Y, W = T_all[sl], U_all[sl], Y_all[sl], W_all[sl]
        tt, uu, J = deform(geo, T, Uu, lam, scale, jac)
        yy = Y * np.exp(1j * phi)
        x = geo.x_of(tt, uu)
        U = (tt + yy) / tt
        w = [xi / U for xi in x]
        F = 0
        for i in range(n):
            for j in range(n):
                F = F + geo.G[i, j] * x[i] * x[j]
        F = F + (tt + yy) * geo.Lp
        diag['max_ImF_over_absF'] = max(diag['max_ImF_over_absF'], float(np.max(F.imag / np.abs(F))))
        diag['min_absF'] = min(diag['min_absF'], float(np.min(np.abs(F))))
        lx0 = np.log(yy) - np.log(tt)
        lU = np.log(tt + yy) - np.log(tt)
        lF = np.log(F)
        base = W * J * np.exp(1j * phi) / tt * (1 - tt) ** (n - 2)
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


def two_point_numeric(m, q2, tabs, nu0_int, eps_list, n=200, phi=0.3, cmap='quintic'):
    """n = 1 top (r^2 = q2): x_t = 1, U = 1+x0, F = m^2 + x0 (m^2 - q2), x0 = c z/(1-z) rotated by e^{i phi}.
    cmap 'quintic': z = 10a^3 - 15a^4 + 6a^5 clusters both endpoints (the (1-z)^{O(eps)} end of the
    half line and the x0^eps end); 'square': z = a^2 (the historical producer map, kept as a mutation)."""
    Lp = m * m - q2
    c = m * m / abs(Lp)
    a, wa = gl(n)
    if cmap == 'quintic':
        z = 10 * a ** 3 - 15 * a ** 4 + 6 * a ** 5; wz = wa * 30 * a ** 2 * (1 - a) ** 2
    elif cmap == 'square':
        z = a ** 2; wz = wa * 2 * a
    else:
        raise ValueError(cmap)
    x0 = c * z / (1 - z) * np.exp(1j * phi); jac = wz * c / (1 - z) ** 2 * np.exp(1j * phi)
    U = 1 + x0; F = m * m + x0 * Lp
    w = [1 / U]
    res = []
    for eps in eps_list:
        D = 4 - 2 * eps; nu0 = nu0_int + eps; nu = nu0 + 1
        acc = 0
        for r, tab in tabs.items():
            N = eval_tab(tab, w, D)
            acc = acc + np.sum(jac * np.exp((nu0 - 1) * np.log(x0)) / G(nu0) * (-0.5) ** r * G(nu - r - D / 2)
                               * np.exp((nu - D - 2 * r) * np.log(U) + (D / 2 - nu + r) * np.log(F)) * N)
        res.append(acc)
    return np.array(res)


def two_point_closed(m, q2, tabs, nu0_int, eps, prec=30, sheet=-1):
    """Closed form of the same one-top integral.  With F = m^2 (1 + z x0), z = (m^2 - q2 + sheet*i0)/m^2,
    every monomial w^e = (1+x0)^-e gives
      int_0^inf x^{a-1} (1+x)^{-rho} (1+z x)^{-sigma} dx = B(a, rho+sigma-a) 2F1(sigma, a; rho+sigma; 1-z),
    a = nu0, rho = D+2r+e-nu, sigma = nu-r-D/2.  sheet=-1 is the causal -i0 of all propagators;
    sheet=+1 is the anti-causal mutation."""
    with mp.workdps(prec):
        e = mp.mpc(eps)
        D = 4 - 2 * e; nu0 = nu0_int + e; nu = nu0 + 1
        m2 = mp.mpf(m) ** 2
        one_minus_z = mp.mpf(q2) / m2 - sheet * mp.mpc(0, mp.mpf(10) ** (-prec + 5))
        acc = mp.mpc(0)
        for r, tab in tabs.items():
            for mono, arr in tab.items():
                ee = mono[0] if mono else 0
                cD = mp.mpc(0)
                for k in range(len(arr) - 1, -1, -1):
                    cD = cD * D + mp.mpc(complex(arr[k]))
                if cD == 0:
                    continue
                sig = nu - r - D / 2
                rho = D + 2 * r + ee - nu
                a = nu0
                val = (mp.mpf(-0.5) ** r * mp.gamma(sig) * m2 ** (-sig)
                       * mp.gamma(rho + sig - a) / mp.gamma(rho + sig) * mp.hyp2f1(sig, a, rho + sig, one_minus_z))
                acc += cD * val
        return complex(acc)


# ---------------- analytic pieces ----------------
def pinched_closed(m, q2, eps, prec=30):
    """Pi = int d^Dk/(i pi^{D/2}) (qslash + kslash + m)/((-k^2)^{2+eps}(-(q+k)^2+m^2))
       = a * 1 + b * qslash   (hypergeometric closed form, q^2 + i0)."""
    with mp.workdps(prec):
        e = mp.mpc(eps)
        z = mp.mpf(q2) / mp.mpf(m) ** 2 + mp.mpc(0, mp.mpf(10) ** (-prec + 5))
        pre = mp.gamma(1 + 2 * e) / mp.gamma(2 + e) * (mp.mpf(m) ** 2) ** (-1 - 2 * e)
        a = pre * m * mp.beta(2 + e, -2 * e) * mp.hyp2f1(1 + 2 * e, 2 + e, 2 - e, z)
        b = pre * mp.beta(3 + e, -2 * e) * mp.hyp2f1(1 + 2 * e, 3 + e, 3 - e, z)
        return complex(a), complex(b)


def pinched_param(m, q2, eps, prec=30):
    """same integral, direct 1D Feynman-parameter quadrature on a deformed contour xi(x) = x + i lam x(1-x)
    (Im xi > 0 <-> -i0 on m^2 - xi q^2), with the (1-xi)^{-1-2eps} endpoint subtracted analytically."""
    with mp.workdps(prec):
        e = mp.mpc(eps); m2 = mp.mpf(m) ** 2; q2 = mp.mpf(q2)
        lam = mp.mpf('0.5')
        pre = mp.gamma(1 + 2 * e) / mp.gamma(2 + e)
        beta = -2 * e

        def g(xi, which):
            return xi ** (1 + e) * (m2 - xi * q2) ** (-1 - 2 * e) * (m if which == 0 else xi)

        out = []
        for which in (0, 1):
            g1 = g(mp.mpc(1, mp.mpf(10) ** (-prec + 3)), which)   # m^2 - q^2 - i0

            def f(x):
                xi = x + 1j * lam * x * (1 - x)
                dxi = 1 + 1j * lam * (1 - 2 * x)
                return (1 - xi) ** (beta - 1) * (g(xi, which) - g1) * dxi
            out.append(pre * (g1 / beta + mp.quad(f, [0, m2 / q2, 1])))
        return complex(out[0]), complex(out[1])


def soft_u_closed(m, stt, eps, prec=30):
    """int_0^1 du (m^2 - u(1-u) stt - i0)^{-1-2eps} = A^{-a} 2F1(a,1/2;3/2;-stt/(4A)), A = m^2 - stt/4 - i0."""
    with mp.workdps(prec):
        e = mp.mpc(eps); a = 1 + 2 * e
        tiny = mp.mpf(10) ** (-prec + 5)
        A = mp.mpf(m) ** 2 - mp.mpf(stt) / 4 - 1j * tiny * mp.mpf(stt)
        return A ** (-a) * mp.hyp2f1(a, mp.mpf(1) / 2, mp.mpf(3) / 2, -mp.mpf(stt) / (4 * A))


def soft_u_quad(m, stt, eps, prec=30):
    with mp.workdps(prec):
        e = mp.mpc(eps); m2 = mp.mpf(m) ** 2; stt = mp.mpf(stt)
        lam = mp.mpf('0.4') / stt

        def f(u):
            dq = -(1 - 2 * u) * stt
            uu = u - 1j * lam * u * (1 - u) * dq
            du = 1 - 1j * lam * ((1 - 2 * u) * dq + u * (1 - u) * 2 * stt)
            return (m2 - uu * (1 - uu) * stt) ** (-1 - 2 * e) * du
        disc = 1 - 4 * m2 / stt
        pts = [0, mp.mpf(1) / 2, 1]
        if disc > 0:
            pts = [0, (1 - mp.sqrt(disc)) / 2, mp.mpf(1) / 2, (1 + mp.sqrt(disc)) / 2, 1]
        return mp.quad(f, pts, maxdegree=10)


def soft_triangle(m, stt, eps, prec=30, route='closed'):
    """S = int d^Dk/(i pi^{D/2}) 1/((-k^2)^{1+eps} (-(k+p3)^2+m^2)(-(k-p4)^2+m^2)),
       p3^2 = p4^2 = m^2, (p3+p4)^2 = stt:  Gamma(1+2eps)/Gamma(1+eps) B(1+eps,-4eps) int_0^1 du Q0^{-1-2eps}."""
    with mp.workdps(prec):
        e = mp.mpc(eps)
        val = soft_u_closed(m, stt, eps, prec) if route == 'closed' else soft_u_quad(m, stt, eps, prec)
        return complex(mp.gamma(1 + 2 * e) / mp.gamma(1 + e) * mp.beta(1 + e, -4 * e) * val)


def cG(eps):
    """c(D) G(eps) of the bubble, c = -2(D-2)/(D-1), G = Gamma(eps)Gamma(1-eps)^2/Gamma(2-2eps)."""
    D = 4 - 2 * eps
    return -2 * (D - 2) / (D - 1) * G(eps) * G(1 - eps) ** 2 / G(2 - 2 * eps)


def circle(K, rho):
    return rho * np.exp(2j * np.pi * (np.arange(K) + 0.5) / K)


def laurent(eps_list, vals, nmin=-4, nmax=2):
    """discrete Cauchy coefficients on the circle eps_k = rho e^{2 pi i (k+1/2)/K}; aliasing is
    c_{n+K} rho^K (+ c_{n-K} rho^-K, absent here since the series starts at eps^-3 at worst)."""
    return {n: complex(np.mean(vals * eps_list ** (-n))) for n in range(nmin, nmax + 1)}
