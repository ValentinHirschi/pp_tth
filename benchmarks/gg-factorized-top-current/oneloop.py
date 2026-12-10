"""One-loop blocks in Feynman parameters, D = 4 - 2 ep, measure d^Dk/(i pi^{D/2}).

With D_i = (k + r_i)^2 - m_i^2, Q(x) = sum_{i<j} x_i x_j (-(r_i-r_j)^2) + (sum x_i m_i^2)(sum x_j)
and k = l - sum x_i r_i,
  int N(k)/prod D_i = int dmu [ (-1)^n Gamma(n-2+ep) N_0(x) Q^{2-n-ep}
                              + (-1)^{n-1} Gamma(n-3+ep)/2 N_2(x) Q^{3-n-ep} ],     Q -> Q - i0,
where N_2 contains l^mu l^nu -> g_D^{mu nu}.  The numerators are fitted exactly as homogeneous
polynomials of degree d on the principal lattice of the simplex.  Kernels
  K[alpha, a, k] = int dmu x^alpha Q^a log^k Q
are 'common scalar kernels': every graph with the same propagator family reuses them.

Massive families: tanh-sinh product rule in stick-breaking coordinates with the contour
deformation t -> t - i lam t(1-t) dQ/dt (so Im Q <= 0).  Massless families with a single
invariant (Q = -s x_a x_b): exact Dirichlet integrals.
"""
import itertools
import math
from functools import lru_cache

import mpmath as mp
import numpy as np
import sympy as sp

LO, HI = -4, 4
NORD = HI - LO + 1


# ------------------------------------------------------------------ Laurent series in ep
class Ser:
    """Laurent series sum_{k=LO}^{HI} c_k ep^k with array-valued coefficients (axis 0)."""

    def __init__(self, c):
        self.c = np.asarray(c, dtype=complex)
        assert self.c.shape[0] == NORD

    @staticmethod
    def const(x, shape=()):
        c = np.zeros((NORD,) + np.shape(x), dtype=complex)
        c[-LO] = x
        return Ser(c)

    @staticmethod
    def from_coeffs(d, shape=()):
        c = np.zeros((NORD,) + shape, dtype=complex)
        for k, v in d.items():
            if LO <= k <= HI:
                c[k - LO] = v
        return Ser(c)

    def __add__(self, o):
        if not isinstance(o, Ser):
            o = Ser.const(o, ())
        a, b = self.c, o.c
        if a.ndim < b.ndim:
            a = a.reshape(a.shape + (1,) * (b.ndim - a.ndim))
        elif b.ndim < a.ndim:
            b = b.reshape(b.shape + (1,) * (a.ndim - b.ndim))
        return Ser(a + b)

    def __sub__(self, o):
        return self + (o * -1)

    def __mul__(self, o):
        if not isinstance(o, Ser):
            return Ser(self.c * o)
        a, b = self.c, o.c
        if a.ndim < b.ndim:
            a = a.reshape(a.shape + (1,) * (b.ndim - a.ndim))
        elif b.ndim < a.ndim:
            b = b.reshape(b.shape + (1,) * (a.ndim - b.ndim))
        out = np.zeros(np.broadcast_shapes(a.shape, b.shape), dtype=complex)
        for i in range(NORD):
            for j in range(NORD):
                kk = i + j + LO  # order (i+LO)+(j+LO) sits at index (i+j+2LO)-LO
                if 0 <= kk < NORD:
                    out[kk] = out[kk] + a[i] * b[j]
        return Ser(out)

    __rmul__ = __mul__

    def coef(self, k):
        return self.c[k - LO]

    def map(self, f):
        return Ser(np.array([f(x) for x in self.c]))


def ser_eps(power=1):
    return Ser.from_coeffs({power: 1.0})


@lru_cache(None)
def _gamma1_taylor():
    mp.mp.dps = max(mp.mp.dps, 40)
    return [complex(x) for x in mp.taylor(lambda e: mp.gamma(1 + e), 0, HI - LO + 2)]


def ser_gamma(m):
    """Gamma(m + ep) for integer m."""
    g1 = Ser.from_coeffs({k: v for k, v in enumerate(_gamma1_taylor()) if k <= HI})
    out = g1
    if m >= 1:
        for i in range(1, m):
            out = out * Ser.from_coeffs({0: i, 1: 1.0})
        return out
    for i in range(m, 1):  # divide by (i + ep) for i = m..0
        out = out * ser_inv_linear(i)
    return out


def ser_inv_linear(i):
    """1/(i + ep)."""
    if i == 0:
        return Ser.from_coeffs({-1: 1.0})
    return Ser.from_coeffs({k: (-1) ** k / i ** (k + 1) for k in range(0, HI + 1)})


def ser_exp(x):
    """exp(x ep)."""
    return Ser.from_coeffs({k: x**k / math.factorial(k) for k in range(0, HI + 1)})


def ser_npow(p):
    """n^p with n = D - 4 = -2 ep."""
    return Ser.from_coeffs({p: (-2.0) ** p})


# ------------------------------------------------------------------ lattice and monomials
@lru_cache(None)
def monomials(n, d):
    return [a for a in itertools.product(range(d + 1), repeat=n) if sum(a) == d]


@lru_cache(None)
def lattice(n, d):
    pts = np.array(monomials(n, d), dtype=float) / d
    X = np.array([[np.prod(p ** np.array(a)) for a in monomials(n, d)] for p in pts])
    return pts, np.linalg.inv(X)


def fit(values, n, d):
    """values: array (npts, ...) of a polynomial on the lattice -> coefficients (nmon, ...)."""
    _, Xinv = lattice(n, d)
    v = np.asarray(values)
    return np.tensordot(Xinv, v, axes=(1, 0))


# ------------------------------------------------------------------ families
def mdot(a, b):
    return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]


class Family:
    def __init__(self, r, m2):
        self.r = [np.real_if_close(np.asarray(x)) for x in r]
        self.m2 = [float(x) for x in m2]
        self.n = len(r)
        n = self.n
        A = np.zeros((n, n))
        for i in range(n):
            for j in range(n):
                if i != j:
                    d = np.real(self.r[i] - self.r[j])
                    A[i, j] = -mdot(d, d) / 2 + (self.m2[i] + self.m2[j]) / 2
                else:
                    A[i, i] = self.m2[i]
        self.A = A

    def invariants(self):
        n = self.n
        return [[float(np.real(mdot(self.r[i] - self.r[j], self.r[i] - self.r[j]))) for j in range(n)] for i in range(n)]

    def Q(self, x):
        return np.einsum("...i,ij,...j->...", x, self.A, x)


# ------------------------------------------------------------------ tanh-sinh on [0, 1]
@lru_cache(None)
def tanh_sinh(N, h):
    u = np.arange(-N, N + 1) * h
    a = np.pi / 2 * np.sinh(u)
    t = 1 / (1 + np.exp(-2 * a))
    omt = 1 / (1 + np.exp(2 * a))
    w = h * (np.pi / 2) * np.cosh(u) / (2 * np.cosh(a) ** 2)
    keep = (t > 0) & (omt > 0) & (w > 1e-300)
    return t[keep], omt[keep], w[keep]


class NumericKernels:
    """K[alpha, a, k] for one massive family by deformed tanh-sinh quadrature.

    WARNING (2026-12-10): not used by any code in this repository, and not valid above threshold.  Where the
    gradient of Q vanishes (for example the equal-mass bubble at the central node t = 1/2) the deformation
    vanishes, Q stays real and negative, and np.log(Q) returns +i pi instead of the Feynman value -i pi.  The
    log kernels of an equal-mass bubble above threshold are then wrong by several percent.  Use
    sectors.Sectorized / sectors.FamilyKernels.  Construction is refused unless known_branch_cut_defect=True.
    """

    def __init__(self, fam, d, powers, kmax, N=60, h=None, lam=0.5, scale=None, known_branch_cut_defect=False):
        if not known_branch_cut_defect:
            raise RuntimeError("oneloop.NumericKernels has a branch-cut defect above threshold and no caller; "
                               "use sectors.FamilyKernels (pass known_branch_cut_defect=True to run it anyway)")
        self.fam, self.d, self.powers, self.kmax = fam, d, tuple(powers), kmax
        self.scale = scale or max(abs(x) for row in fam.invariants() for x in row) or max(fam.m2)
        self.N, self.h, self.lam = N, h or (3.2 / N), lam
        self._build_sym()

    def _build_sym(self):
        n = self.fam.n
        ts = sp.symbols(f"t0:{n - 1}")
        x = []
        rem = 1
        for i in range(n - 1):
            x.append(rem * ts[i])
            rem = rem * (1 - ts[i])
        x.append(rem)
        A = sp.Matrix(self.fam.A / self.scale)
        Q = sp.expand((sp.Matrix([x]) * A * sp.Matrix(x))[0, 0])
        grad = [sp.diff(Q, t) for t in ts]
        hess = [[sp.diff(g, t) for t in ts] for g in grad]
        self._grad = sp.lambdify(ts, grad, "numpy")
        self._hess = sp.lambdify(ts, hess, "numpy")

    def compute(self):
        fam, n = self.fam, self.fam.n
        t1, o1, w1 = tanh_sinh(self.N, self.h)
        mons = np.array(monomials(n, self.d))
        npow, K = len(self.powers), self.kmax + 1
        out = np.zeros((len(mons), npow, K), dtype=complex)
        max_imQ = -np.inf
        grids = np.meshgrid(*([np.arange(len(t1))] * (n - 1)), indexing="ij")
        idx = [g.ravel() for g in grids]
        P = idx[0].size
        chunk = 200000
        lam = self.lam
        for s0 in range(0, P, chunk):
            sl = [ix[s0:s0 + chunk] for ix in idx]
            t = [t1[i] for i in sl]
            o = [o1[i] for i in sl]
            w = np.prod([w1[i] for i in sl], axis=0)
            g = self._grad(*t)
            H = self._hess(*t)
            g = [np.broadcast_to(np.asarray(gi, dtype=float), t[0].shape) for gi in g]
            z, omz = [], []
            for i in range(n - 1):
                dz = lam * t[i] * o[i] * g[i]
                z.append(t[i] - 1j * dz)
                omz.append(o[i] + 1j * dz)
            # dz/dt
            M = np.zeros(t[0].shape + (n - 1, n - 1), dtype=complex)
            for i in range(n - 1):
                for j in range(n - 1):
                    Hij = np.broadcast_to(np.asarray(H[i][j], dtype=float), t[0].shape)
                    val = -1j * lam * t[i] * o[i] * Hij
                    if i == j:
                        val = val + 1 - 1j * lam * (o[i] - t[i]) * g[i]
                    M[..., i, j] = val
            detM = np.linalg.det(M) if n > 1 else 1
            x = []
            rem = np.ones_like(z[0])
            jac = np.ones_like(z[0])
            for i in range(n - 1):
                x.append(rem * z[i])
                jac = jac * (rem if i > 0 else 1)
                rem = rem * omz[i]
            x.append(rem)
            # Jacobian of stick-breaking: prod_{k=1}^{n-1} prod_{i<k} (1-z_i)
            jac = np.ones_like(z[0])
            acc = np.ones_like(z[0])
            for k in range(n - 1):
                jac = jac * acc
                acc = acc * omz[k]
            X = np.stack(x, axis=-1)
            Qv = np.einsum("pi,ij,pj->p", X, fam.A / self.scale, X)
            max_imQ = max(max_imQ, float(np.max(Qv.imag / np.maximum(1e-300, np.abs(Qv)))))
            base = w * jac * detM
            lQ = np.log(Qv) + math.log(self.scale)
            F = np.empty((len(Qv), npow, K), dtype=complex)
            for ia, a in enumerate(self.powers):
                qa = (Qv * self.scale) ** a if a != 0 else np.ones_like(Qv)
                lk = np.ones_like(Qv)
                for k in range(K):
                    F[:, ia, k] = base * qa * lk
                    lk = lk * lQ
            Xm = np.ones((len(mons), len(Qv)), dtype=complex)
            for im, al in enumerate(mons):
                for i, p in enumerate(al):
                    if p:
                        Xm[im] *= X[:, i] ** p
            out += np.einsum("mp,pak->mak", Xm, F)
        self.max_rel_imQ = max_imQ
        self.K = out
        return out


def exact_massless_kernel(alpha, a, ab, sinv, ep):
    """int dmu x^alpha (-s x_a x_b - i0)^(a - ep) for Q = -sinv x_a x_b (mpmath, complex ep)."""
    c = a - ep
    ia, ib = ab
    num = mp.mpf(1)
    tot = 0
    for i, al in enumerate(alpha):
        b = al + 1 + (c if i in (ia, ib) else 0)
        num *= mp.gamma(b)
        tot += b
    val = num / mp.gamma(tot)
    # (-s - i0)^c = s^c e^{-i pi c} for s > 0;  for s < 0: |s|^c
    if sinv > 0:
        ph = mp.power(sinv, c) * mp.expj(-mp.pi * c)
    else:
        ph = mp.power(-sinv, c)
    return val * ph


def soft_triangle_logs(m2, s12, kmax, dps=30):
    """int_0^1 du A^-1 log^k A, A = m2 - u(1-u) s12 - i0, k = 0..kmax (contour-deformed)."""
    mp.mp.dps = dps
    m2, s12 = mp.mpf(m2), mp.mpf(s12)
    lam = mp.mpf("0.5") / abs(s12)

    def A(u):
        return m2 - u * (1 - u) * s12

    def dA(u):
        return -(1 - 2 * u) * s12

    res = []
    for k in range(kmax + 1):
        def f(t, k=k):
            u = t - 1j * lam * t * (1 - t) * dA(t)
            du = 1 - 1j * lam * ((1 - 2 * t) * dA(t) + t * (1 - t) * 2 * s12)
            a = A(u)
            return mp.log(a) ** k / a * du
        res.append(complex(mp.quad(f, [0, mp.mpf(1) / 4, mp.mpf(1) / 2, mp.mpf(3) / 4, 1])))
    return res
