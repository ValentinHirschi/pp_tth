"""Faster, parallel composite-Gauss evaluation of the parametric integral families
(same mathematics as boxes.param_integrals: projective contour z = x - i lam x (g - x.g))."""
import os
import sys

import numpy as np
import multiprocessing as _mp

sys.path.insert(0, os.path.dirname(__file__))
import boxes as B

M4 = np.array(B.MONO4)
M2 = np.array(B.MONO2)
KEYS = [(2, 4), (1, 2), (3, 4), (2, 2)]


def composite_rule(panels, k, grade=0):
    """Composite Gauss-Legendre on [0,1]; grade=1 clusters panel edges toward both ends (cosine)."""
    t = np.linspace(0, 1, panels + 1)
    if grade == 1:
        t = 0.5 - 0.5 * np.cos(np.pi * t)
    x, w = np.polynomial.legendre.leggauss(k)
    xs, ws = [], []
    for a, b in zip(t[:-1], t[1:]):
        xs.append(a + (b - a) * (x + 1) / 2)
        ws.append((b - a) * w / 2)
    return np.concatenate(xs), np.concatenate(ws)


def _work(args):
    A, mu2, lam, U1, w1, t, w = args
    U2, U3 = np.meshgrid(t, t, indexing='ij')
    W = (w1 * w[:, None] * w[None, :]).ravel()
    U2 = U2.ravel()
    U3 = U3.ravel()
    n = len(U2)
    x = np.empty((n, 4))
    x[:, 0] = U1
    x[:, 1] = (1 - U1) * U2
    x[:, 2] = (1 - U1) * (1 - U2) * U3
    x[:, 3] = (1 - U1) * (1 - U2) * (1 - U3)
    jac_u = (1 - U1) ** 2 * (1 - U2)
    g = 2 * x @ A
    xg = np.einsum('pi,pi->p', x, g)
    v = x * (g - xg[:, None])
    z = x - 1j * lam * v
    dv = x[:, :, None] * (2 * A[None] - 2 * g[:, None, :])
    dv[:, range(4), range(4)] += g - xg[:, None]
    dz = (-1j * lam) * dv
    dz[:, range(4), range(4)] += 1
    J = dz[:, :3, :3] - dz[:, :3, 3:4]
    det = (J[:, 0, 0] * (J[:, 1, 1] * J[:, 2, 2] - J[:, 1, 2] * J[:, 2, 1])
           - J[:, 0, 1] * (J[:, 1, 0] * J[:, 2, 2] - J[:, 1, 2] * J[:, 2, 0])
           + J[:, 0, 2] * (J[:, 1, 0] * J[:, 2, 1] - J[:, 1, 1] * J[:, 2, 0]))
    Dz = np.einsum('pi,ij,pj->p', z, A, z)
    wt = W * jac_u * det
    L = -np.log(Dz / mu2)
    ser = np.empty((n, B.NORD), complex)
    ser[:, 0] = 1
    for k in range(1, B.NORD):
        ser[:, k] = ser[:, k - 1] * L / k
    pw = np.empty((n, 4, 5), complex)
    pw[:, :, 0] = 1
    for k in range(1, 5):
        pw[:, :, k] = pw[:, :, k - 1] * z
    z4 = pw[:, 0, M4[:, 0]] * pw[:, 1, M4[:, 1]] * pw[:, 2, M4[:, 2]] * pw[:, 3, M4[:, 3]]
    z2 = pw[:, 0, M2[:, 0]] * pw[:, 1, M2[:, 1]] * pw[:, 2, M2[:, 2]] * pw[:, 3, M2[:, 3]]
    out = {}
    inv = 1 / Dz
    for (npow, deg) in KEYS:
        base = wt * inv ** npow
        zz = z4 if deg == 4 else z2
        out[(npow, deg)] = (zz * base[:, None]).T @ ser
    return out


_POOL = None


def pool(nproc):
    global _POOL
    if _POOL is None:
        _POOL = _mp.get_context("fork").Pool(nproc)
    return _POOL


def param_integrals(rvec, M, mu2, panels=4, k=16, lam0=1.5, sheet=-1, nproc=32, grade=0):
    r = np.array(rvec)
    s = np.array([[B.mdot(r[i] - r[j], r[i] - r[j]) for j in range(4)] for i in range(4)])
    A = M * M - 0.5 * s
    np.fill_diagonal(A, M * M)
    lam = lam0 / np.max(np.abs(A)) * (-sheet)
    t, w = composite_rule(panels, k, grade)
    jobs = [(A, mu2, lam, t[i], w[i], t, w) for i in range(len(t))]
    res = pool(nproc).map(_work, jobs, chunksize=1)
    return {key: sum(r_[key] for r_ in res) for key in KEYS}
