"""Corrected copy of Sectorized.kernels from benchmarks/gg-factorized-top-current/sectors.py, used ONLY for the
native cross-check of this package.  The public file is not modified.

Defect in the public routine.  The global simplex deformation makes Im Q <= 0 exactly (Im Q = -lambda sum_i x_i
[(2Ax)_i - 2Q]^2 on the simplex), so log Q must be taken on the causal sheet arg Q in (-pi, 0].  Near the Cheng-Wu
sector seam of the massive bubble (x -> (1/2, 1/2), where Re Q < 0 above threshold) the analytic Im Q ~ -(1-z)^2
is below binary64 resolution of the einsum; the computed Im Q can come out as +0.0 or slightly positive, and
np.log then returns arg = +pi instead of -pi on those nodes (a jump of 2 pi i).  The resulting error of the fresh
massive-bubble kernel does not decrease with the quadrature order (it plateaus near 1e-8 relative).

Fix (the only change, marked "CAUSAL"): evaluate the logarithm on conj(Q) wherever the computed Im Q >= 0.
That moves +0.0 and roundoff-positive imaginary parts to the causal sheet and changes nothing where Im Q < 0.
A second marked line counts the affected nodes with Re Q < 0 (the nodes where the public code jumps by 2 pi i).

verify.py checks that this function differs from the public one only in the marked lines.
"""
import numpy as np

import oneloop as ol

FLIPPED = {"nodes_re_negative_im_nonnegative": 0}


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
        logQ = np.log(np.where(Qc.imag >= 0, Qc.conj(), Qc))  # CAUSAL: log on the sheet Im Q <= 0
        FLIPPED["nodes_re_negative_im_nonnegative"] += int(np.sum((Qc.imag >= 0) & (Qc.real < 0)))  # CAUSAL: count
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


def apply():
    import sectors
    sectors.Sectorized.kernels = kernels
