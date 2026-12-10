"""Generalisation of the public dressed one-loop integrator (qqbar-topline-eight-bubble/integ.py, 5623f7e) to
lines that are all off shell and/or massless, and to an integer-power control.

Lines: the dressed massless line (momentum k, power nu0 = nu0_int + eps_flag * eps) and n further lines with
momenta k + r_i and masses m_i.  With U = 1 + x0, Cheng-Wu sum_i x_i = 1 on the n lines:
    F = x^T G x + U sum_i x_i L'_i,   G_ij = r_i.r_j,   L'_i = m_i^2 - r_i^2.
The public code has a single non-zero L' (line 'off'); here every L'_i enters.  Everything else (points,
Duffy split of the (t, y) corner, deformation t,u -> t - i lam t(1-t) dQ/dt ..., y -> y e^{i phi}, exact
Jacobian, chunking) is the public algorithm, copied with the F generalisation only.  With one non-zero L' and
equal masses the result is identical to integ.oneloop (tested).

In this package oneloop2 is NOT used for any released number: every triangle is integrated with integ_x0.  It is
kept, with the fixed rotation of the public algorithm only, as the negative control of tests/run_tests.py:
on triangles whose two loop tops are both off shell, S = sum_i x_i L'_i changes sign inside the simplex, the fixed
ray y -> y e^{i phi} then puts F on the anti-causal side, and the integer-power control fails (D1073: 2.5e-3).
The producer's private variant with a pointwise choice of the rotation side is deliberately not included."""
import numpy as np
import integ
from integ import G, gl, eval_tab


class Geometry2:
    def __init__(self, rvecs, masses, off, mscale, map_lp=None):
        from dirac import mdot
        self.n = len(rvecs)
        self.rvecs = [np.asarray(r, float) for r in rvecs]
        self.masses = list(masses)
        self.off = off
        self.m = mscale                    # scale used by the point map (c = m^2/|Lp|)
        self.G = np.array([[mdot(a, b) for b in rvecs] for a in rvecs])
        self.L = np.array([masses[i] ** 2 - self.G[i, i] for i in range(self.n)])
        # Lp only sets the point-map and deformation scales (F uses the full vector L); default L'_off
        self.Lp = self.L[off] if map_lp is None else map_lp
        self.on = [i for i in range(self.n) if i != off]
        self.rcoefs = None                 # integer momentum coefficients of the lines (set by compute.GSetup)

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
            q = q + x[i] * self.L[i]
        return q

    def grad(self, t, u, h=1e-30):
        dt = (self.Q(t + 1j * h, u)).imag / h
        du = (self.Q(t, u + 1j * h)).imag / h if self.n == 3 else 0 * t
        return dt, du


def oneloop2(geo, tabs, nu0_int, eps_list, npts=(40, 40, 40), lam=1.0, phi=0.3, p_rad=3, p_v=3,
             return_diag=False, chunk=40000, jac='exact', eps_in_nu0=True):
    """Public algorithm with fixed rotation y -> y e^{i phi} everywhere (variables (t, y = x0 t)).
    Returns the integral per eps (and diagnostics: max Im F/|F| over the points)."""
    T_all, U_all, Y_all, W_all = integ.points(geo, npts, p_rad, p_v)
    scale = abs(geo.Lp) + geo.m ** 2 + max(abs(geo.G).max(), 1.0)
    n = geo.n
    res = np.zeros(len(eps_list), complex)
    diag = dict(max_ImF_over_absF=-np.inf, min_absF=np.inf, npoints=int(T_all.size))
    consts = []
    for eps in eps_list:
        D = 4 - 2 * eps
        nu0 = nu0_int + (eps if eps_in_nu0 else 0)
        nu = nu0 + n
        consts.append((D, nu0, nu, {r: G(nu - r - D / 2) for r in tabs}, G(nu0)))
    rot = np.exp(1j * phi)
    for c0 in range(0, T_all.size, chunk):
        sl = slice(c0, c0 + chunk)
        T, Uu, Y, W = T_all[sl], U_all[sl], Y_all[sl], W_all[sl]
        tt, uu, J = integ.deform(geo, T, Uu, lam, scale, jac)
        x = geo.x_of(tt, uu)
        yy = Y * rot
        U = (tt + yy) / tt
        w = [xi / U for xi in x]
        F = 0
        for i in range(n):
            for j in range(n):
                F = F + geo.G[i, j] * x[i] * x[j]
        Fl = 0
        for i in range(n):
            Fl = Fl + x[i] * geo.L[i]
        F = F + U * Fl
        diag['max_ImF_over_absF'] = max(diag['max_ImF_over_absF'], float(np.max(F.imag / np.abs(F))))
        diag['min_absF'] = min(diag['min_absF'], float(np.min(np.abs(F))))
        lx0 = np.log(yy) - np.log(tt)
        lU = np.log(tt + yy) - np.log(tt)
        base = W * J * rot / tt * (1 - tt) ** (n - 2)
        lF = np.log(F)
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
