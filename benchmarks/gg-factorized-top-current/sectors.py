"""Sector-decomposed Feynman-parameter kernels  K[alpha, a, k] = int_simplex x^alpha Q^a log^k Q dmu.

Primary sectors (Cheng-Wu, x_l = 1, other x in [0,1]) of the projective form
    x^alpha Q^a (sum x)^(-n-|alpha|-2a) log^k(Q/(sum x)^2),
then iterated splits of every sector whose polynomial vanishes at the origin: among the smallest set
S of variables whose vanishing kills the polynomial, the largest one is factored out
(z_j = w_j, z_k = w_j w_k), until the remainder P' is non-zero at the origin.  Q = prod z^p P',
log Q = sum p log z + log P' (the analytic continuation from the real contour where z^p > 0 and
P' - i0).  The leaf integrals use a tanh-sinh product rule with the global simplex deformation
x_i -> x_i - i lambda x_i [(2 A x)_i - 2 Q]. For quadratic Q this yields
Im Q = -lambda sum_i x_i [(2 A x)_i - 2 Q]^2 on the real simplex.

IBP in Feynman parameters (b = A^{-1} 1, Q = x.A.x, c = a - ep):
    K(alpha, c) = -1/(2(c+1)) sum_i b_i [ [alpha_i=0] F_i(alpha, c+1) + alpha_i K(alpha-e_i, c+1)
                                           + (e-1) K(alpha, c+1) ],   e - 1 = -n - |alpha| - 2c - 1,
F_i the kernel of the face x_i = 0.  It lowers the box kernels Q^{-2-ep} to Q^{-1-ep}.
The soft face (massless line between two on-shell lines of equal mass) is done exactly:
    int x_g^{a_g} x_1^{a_1} x_2^{a_2} Q^{-1-ep} = B(a_g+1, a_1+a_2-2ep) int_0^1 u^{a_1}(1-u)^{a_2} A^{-1-ep},
A = m^2 - u(1-u) s_12.
"""
import itertools
import math
from functools import lru_cache

import mpmath as mp
import numpy as np
import sympy as sp

import oneloop as ol


def causal_log(Q):
    """log(Q - i0) on the deformed contour.

    The global deformation gives Im Q = -lam sum_i x_i [(2 A x)_i - 2 Q]^2 <= 0 exactly, so the
    contour never leaves the closed lower half plane.  Where the deformation vanishes at an interior
    stationary point of Q (for example the equal-mass bubble at x = (1/2, 1/2), reached by the
    tanh-sinh nodes that accumulate at the Cheng-Wu seam z -> 1), Im Q is O(dist^2) and binary64
    rounding of 2 A x - 2 Q can make it +0.0 or slightly positive while Re Q < 0.  The principal
    branch then returns +i pi instead of the Feynman value -i pi.  Take the limit from below there.
    """
    Q = np.asarray(Q)
    upper = (Q.real < 0) & (Q.imag >= 0)
    if not np.any(upper):
        return np.log(Q)
    return np.where(upper, np.log(-Q) - 1j * np.pi, np.log(Q))


# ------------------------------------------------------------------ symbolic decomposition
def _min_kill_set(P, zs):
    for r in range(1, len(zs) + 1):
        for S in itertools.combinations(range(len(zs)), r):
            if sp.expand(P.subs({zs[i]: 0 for i in S})) == 0:
                return S
    raise ValueError("polynomial does not vanish on any coordinate set")


def _factor_monomial(P, z):
    """Largest power of z dividing polynomial P."""
    poly = sp.Poly(P, z)
    low = min(m[0] for m in poly.monoms())
    return low, sp.expand(sp.cancel(P / z**low))


class Sectorized:
    """Symbolic sector decomposition of one family (scaled A) into numeric leaf integrands."""

    def __init__(self, A, lam=1.0):
        if not lam > 0:
            raise ValueError("the -i0 contour (and causal_log) needs a positive deformation lam")
        self.A = np.asarray(A, dtype=float)
        self.n = n = self.A.shape[0]
        self.lam = lam
        self.leaves = []
        m = n - 1
        zs = sp.symbols(f"z0:{m}", positive=True)
        self.zs = zs
        for l in range(n):
            others = [i for i in range(n) if i != l]
            xs = [None] * n
            xs[l] = sp.Integer(1)
            for k, i in enumerate(others):
                xs[i] = zs[k]
            Asym = sp.Matrix(n, n, lambda i, j: sp.Float(self.A[i, j], 20))
            P = sp.expand((sp.Matrix([xs]) * Asym * sp.Matrix(xs))[0, 0])
            for leaf in self._decomp(P, list(zs), [xs[i] for i in range(n)], sp.Integer(1), []):
                leaf["sector"] = l
                self.leaves.append(leaf)
        for leaf in self.leaves:
            self._monomials(leaf)

    def _decomp(self, P, zs, xmap, jac, factors, depth=0):
        if P.subs({z: 0 for z in zs}) != 0:
            return [{"xmap": xmap, "jac": jac, "factors": factors, "P": P}]
        if depth > 6:
            raise RuntimeError("no termination")
        S = _min_kill_set(P, zs)
        out = []
        for j in S:
            sub = {zs[k]: zs[j] * zs[k] for k in S if k != j}
            Pn = sp.expand(P.subs(sub, simultaneous=True))
            p, Pp = _factor_monomial(Pn, zs[j])
            xm = [sp.expand(x.subs(sub, simultaneous=True)) for x in xmap]
            jn = sp.expand(jac.subs(sub, simultaneous=True) * zs[j] ** (len(S) - 1))
            fn = [(sp.expand(f.subs(sub, simultaneous=True)), q) for f, q in factors] + [(zs[j], p)]
            out += self._decomp(Pp, zs, xm, jn, fn, depth + 1)
        return out

    def _monomials(self, leaf):
        zs = self.zs
        # Q = prod(factor monomials) * P ; each factor monomial is a product of z powers
        expo = np.zeros(len(zs))
        for f, q in leaf["factors"]:
            d = sp.Poly(f, *zs).monoms()
            assert len(d) == 1
            expo += q * np.array(d[0], dtype=float)
        leaf["qexp"] = expo
        jd = sp.Poly(leaf["jac"], *zs)
        assert len(jd.monoms()) == 1
        leaf["jexp"] = np.array(jd.monoms()[0], dtype=float)
        leaf["jcoef"] = float(jd.coeffs()[0])
        leaf["xexp"] = []
        for x in leaf["xmap"]:
            dx = sp.Poly(x, *zs) if x.free_symbols else None
            if dx is None:
                leaf["xexp"].append((float(x), np.zeros(len(zs))))
            else:
                assert len(dx.monoms()) == 1
                leaf["xexp"].append((float(dx.coeffs()[0]), np.array(dx.monoms()[0], dtype=float)))

    def kernels(self, mons, powers, kmax, N=30, h=None, logscale=0.0, scale=1.0, tmin=1e-40):
        """K[alpha, a, k] for the given (degree-homogeneous) monomials; global simplex deformation
        x -> x - i lam x_i (dQ/dx_i - 2Q) (vanishes only on the faces x_i = 0)."""
        h = h or 3.0 / N
        t1, o1, w1 = ol.tanh_sinh(N, h)
        keep = (t1 > tmin) & (o1 > tmin)
        t1, o1, w1 = t1[keep], o1[keep], w1[keep]
        m = self.n - 1
        n = self.n
        A = self.A
        mons = np.array(mons)
        out = np.zeros((len(mons), len(powers), kmax + 1), dtype=complex)
        lam = self.lam
        self.max_imQ = -np.inf
        grids = np.meshgrid(*([np.arange(len(t1))] * m), indexing="ij")
        idx = [g.ravel() for g in grids]
        logt = np.log(t1)
        w = np.prod([w1[i] for i in idx], axis=0)
        logz = np.stack([logt[i] for i in idx], axis=-1)
        for leaf in self.leaves:
            X = np.stack([c * np.exp(logz @ e) for c, e in leaf["xexp"]], axis=-1)  # real projective x
            S = X.sum(axis=-1)
            xh = X / S[:, None]
            jac = leaf["jcoef"] * np.exp(logz @ leaf["jexp"]) * S ** (-n)
            Ax = xh @ A
            Qr = np.einsum("pi,pi->p", xh, Ax)
            dQ = 2 * Ax
            Dv = xh * (dQ - 2 * Qr[:, None])
            xt = xh - 1j * lam * Dv
            # Jacobian of the deformation on the simplex (coordinates x_1..x_{n-1})
            dD = np.zeros((len(Qr), n, n))
            for i in range(n):
                for j in range(n):
                    dD[:, i, j] = (dQ[:, i] - 2 * Qr) * (i == j) + xh[:, i] * (2 * A[i, j] - 2 * dQ[:, j])
            Mr = dD[:, :m, :m] - dD[:, :m, m:m + 1]
            Jd = np.linalg.det(np.eye(m)[None] - 1j * lam * Mr) if m > 1 else (1 - 1j * lam * Mr[:, 0, 0])
            Qc = np.einsum("pi,ij,pj->p", xt, A, xt)
            self.max_imQ = max(self.max_imQ, float(np.max(Qc.imag / np.abs(Qc))))
            base = w * jac * Jd
            logQ = causal_log(Qc)
            L = logQ + logscale
            for im, al in enumerate(mons):
                xm = np.prod(xt ** al[None, :], axis=1)
                for ia, a in enumerate(powers):
                    val = base * xm * np.exp(a * logQ) * scale**a
                    lk = np.ones_like(val)
                    for k in range(kmax + 1):
                        out[im, ia, k] += np.sum(val * lk)
                        lk = lk * L
        return out


# ------------------------------------------------------------------ series-valued family kernels
def _snap(A, scale, tol=1e-9):
    A = np.array(A, dtype=float)
    A[np.abs(A) < tol * scale] = 0.0
    return A


def soft_face_info(A):
    """(g, t1, t2) if the 3-parameter family is a soft triangle: one massless line whose two
    neighbours have equal mass and are on shell (A_g,t = 0), else None."""
    n = A.shape[0]
    if n != 3:
        return None
    zero = [i for i in range(3) if A[i, i] == 0]
    if len(zero) != 1:
        return None
    g = zero[0]
    t = [i for i in range(3) if i != g]
    if A[g, t[0]] == 0 and A[g, t[1]] == 0 and abs(A[t[0], t[0]] - A[t[1], t[1]]) < 1e-12 * abs(A[t[0], t[0]]):
        return g, t[0], t[1]
    return None


def soft_face_kernels(A, mons, kmax, rho=0.25, M=48, dps=30):
    """Ser kernels int x^beta Q^{-1-ep} for a soft triangle (physical units)."""
    g, t1, t2 = soft_face_info(A)
    m2 = A[t1, t1]
    s12 = 2 * (m2 - A[t1, t2])  # A_12 = -s12/2 + m2
    mp.mp.dps = dps
    m2m, s12m = mp.mpf(m2), mp.mpf(s12)
    lam = mp.mpf(1) / abs(s12m)

    def Ulog(b1, b2, k):
        def f(t):
            dA = -(1 - 2 * t) * s12m
            u = t - 1j * lam * t * (1 - t) * dA
            du = 1 - 1j * lam * ((1 - 2 * t) * dA + t * (1 - t) * 2 * s12m)
            a = m2m - u * (1 - u) * s12m
            return u**b1 * (1 - u) ** b2 * mp.log(a) ** k / a * du
        return mp.quad(f, [0, mp.mpf(1) / 4, mp.mpf(1) / 2, mp.mpf(3) / 4, 1])

    out = np.zeros((ol.NORD, len(mons)), dtype=complex)
    eps = [rho * mp.expj(2 * mp.pi * q / M) for q in range(M)]
    for im, be in enumerate(mons):
        bg, b1, b2 = be[g], be[t1], be[t2]
        U = [Ulog(b1, b2, k) for k in range(kmax + 1)]
        vals = []
        for e in eps:
            B = mp.gamma(bg + 1) * mp.gamma(b1 + b2 - 2 * e) / mp.gamma(bg + 1 + b1 + b2 - 2 * e)
            Us = sum((-e) ** k / mp.factorial(k) * U[k] for k in range(kmax + 1))
            vals.append(B * Us)
        for k in range(ol.LO, ol.HI + 1):
            c = sum(v * mp.expj(-2 * mp.pi * q * k / M) for q, v in enumerate(vals)) / M / rho**k
            out[k - ol.LO, im] = complex(c)
    # truncation of the U expansion limits the reliable orders to ep^(kmax - 1)
    out[(kmax - 1) - ol.LO + 1:, :] = 0
    return ol.Ser(out)


class FamilyKernels:
    """Ser-valued kernels Kser[a] (array over monomials of degree DEG) for one family."""

    LAM = {2: 1.0, 3: 8.0, 4: 8.0}
    NDIM = {2: 80, 3: 64}

    def __init__(self, A_phys, deg, kmax, N=34, lam=None, Nface=64, box_u_max=3.0):
        A_phys = np.asarray(A_phys, dtype=float)
        d = np.diag(A_phys)
        inv = -2 * A_phys + d[:, None] + d[None, :]
        self.scale = float(max(np.max(np.abs(inv)), np.max(np.abs(d)))) or 1.0
        self.A = _snap(A_phys, self.scale)
        self.n = self.A.shape[0]
        self.box_u_max = box_u_max
        self.deg, self.kmax, self.N, self.Nface = deg, kmax, N, Nface
        self.lam_override = lam
        self.lam = lam if lam is not None else self.LAM[self.n]
        self.mons = ol.monomials(self.n, deg)
        self.cache = {}
        self.meta = {}

    def _taylor_to_ser(self, K):
        """K[alpha, k] Taylor data of Q^{a-ep} -> Ser over alpha."""
        c = np.zeros((ol.NORD, K.shape[0]), dtype=complex)
        for k in range(K.shape[1]):
            if k - ol.LO < ol.NORD:
                c[k - ol.LO] = (-1) ** k / math.factorial(k) * K[:, k]
        return ol.Ser(c)

    def direct(self, a, A=None, N=None):
        A = self.A if A is None else A
        n = A.shape[0]
        S = Sectorized(A / self.scale, lam=self.lam)
        order = N or self.NDIM.get(n, self.N)
        K = S.kernels(ol.monomials(n, self.deg), (a,), self.kmax, N=order,
                      h=self.box_u_max/order if n==4 else None, logscale=math.log(self.scale), scale=self.scale)
        self.meta.setdefault("max_rel_imQ", []).append(S.max_imQ)
        return self._taylor_to_ser(K[:, 0, :])

    def get(self, a):
        if a in self.cache:
            return self.cache[a]
        if a >= -1:
            ser = self.direct(a)
        else:
            assert a == -2 and self.n == 4
            ser = self.ibp()
        self.cache[a] = ser
        return ser

    def ibp(self):
        n, A = self.n, self.A
        b = np.linalg.solve(A, np.ones(n))
        K1 = self.get(-1)  # Ser over degree-3 monomials of the box
        idx = {m: i for i, m in enumerate(self.mons)}
        faces = {}
        for i in range(n):
            keep = [j for j in range(n) if j != i]
            Af = A[np.ix_(keep, keep)]
            fmons = ol.monomials(n - 1, self.deg)
            if soft_face_info(Af) is not None:
                F = soft_face_kernels(Af, fmons, self.kmax + 1)
                kind = "soft-analytic"
            else:
                S = Sectorized(Af / self.scale, lam=self.lam_override or self.LAM[n - 1])
                K = S.kernels(fmons, (-1,), self.kmax, N=self.Nface, logscale=math.log(self.scale), scale=self.scale)
                F = self._taylor_to_ser(K[:, 0, :])
                kind = "numeric"
            faces[i] = (keep, {m: j for j, m in enumerate(fmons)}, F)
            self.meta.setdefault("faces", []).append(kind)
        out = np.zeros((ol.NORD, len(self.mons)), dtype=complex)
        pref = ol.ser_inv_linear(1) * 0.5  # -1/(2(c+1)) with c+1 = -1-ep  ->  1/(2(1+ep))
        em1 = ol.Ser.from_coeffs({0: -n - self.deg + 3.0, 1: 2.0})  # e-1 = -n-|alpha|-2c-1, c=-2-ep
        for im, al in enumerate(self.mons):
            acc = ol.Ser.const(0.0)
            for i in range(n):
                term = ol.Ser.const(0.0)
                if al[i] == 0:
                    keep, fidx, F = faces[i]
                    fa = tuple(al[j] for j in keep)
                    term = term + ol.Ser(F.c[:, fidx[fa]])
                else:
                    red = list(al)
                    red[i] -= 1
                    for j in range(n):  # homogenize x^{alpha-e_i} = sum_j x^{alpha-e_i+e_j}
                        r2 = list(red)
                        r2[j] += 1
                        term = term + ol.Ser(K1.c[:, idx[tuple(r2)]]) * al[i]
                term = term + em1 * ol.Ser(K1.c[:, im])
                acc = acc + term * b[i]
            out[:, im] = (pref * acc).c
        return ol.Ser(out)
