"""Independent box tensor integrals from COLLIER 1.2.9 (COLI = mode 1, DD = mode 2; built from source by external/build_externals.py), in the pv.tensor format.

Used only to cross-check the production PV + OneLOop box tensors (pv.py).  COLLIER returns, for
D(n0,n1,n2,n3) with T^{mu..} = sum {g^n0 p1^n1 p2^n2 p3^n3} D_{n0 n1 n2 n3}, the finite part for given
Delta_UV, Delta_IR1, Delta_IR2; results are linear in the Deltas, so the pole coefficients are obtained
from unit variations.  The normalisation relative to the raw measure (pv.py) is fixed by CONV below, which is
determined (not assumed) by probe_conventions() on scalar integrals against analytic/OneLOop values.
"""
import ctypes
import itertools
import math
import os
from pathlib import Path

import numpy as np

import pv

_ext = os.environ.get("PPTTH_EXT")
if not _ext:
    raise SystemExit("COLLIER checks need PPTTH_EXT (external/build_externals.py)")
_lib = ctypes.CDLL(str(Path(_ext) / "lib" / "collier_wrap.so"))
_d = ctypes.c_double
_lib.cw_init.argtypes = [ctypes.c_int]
_lib.cw_set.argtypes = [_d] * 5
P6 = np.ctypeslib.ndpointer(dtype=np.float64, flags="F_CONTIGUOUS")
_lib.cw_d.argtypes = [P6] * 7
_state = {"mode": None}
EG = 0.57721566490153286061
ZETA2 = math.pi ** 2 / 6


def init(mode):
    _lib.cw_init(int(mode))
    _state["mode"] = mode


def _dcoef(minv, m2, mu2, duv, d1, d2):
    _lib.cw_set(float(mu2), float(mu2), duv, d1, d2)
    mi = np.asarray(minv, complex)
    mm = np.asarray(m2, complex)
    dre = np.zeros((2, 4, 4, 4), order="F")
    dim = np.zeros((2, 4, 4, 4), order="F")
    err = np.zeros(4, order="F")
    _lib.cw_d(np.asfortranarray(mi.real), np.asfortranarray(mi.imag), np.asfortranarray(mm.real),
              np.asfortranarray(mm.imag), dre, dim, err)
    return dre + 1j * dim, err.copy()


def dcoef_laurent(minv, m2, mu2):
    """Laurent [eps^-2, eps^-1, eps^0] of COLLIER coefficients in COLLIER's own normalisation."""
    F, err = _dcoef(minv, m2, mu2, 0.0, 0.0, 0.0)
    Fuv, _ = _dcoef(minv, m2, mu2, 1.0, 0.0, 0.0)
    F1, _ = _dcoef(minv, m2, mu2, 0.0, 1.0, 0.0)
    F2, _ = _dcoef(minv, m2, mu2, 0.0, 0.0, 1.0)
    # Delta_IR2 multiplies 1/eps^2, Delta_IR1 and Delta_UV multiply 1/eps (UV and IR not separated here)
    return np.stack([F2 - F, (F1 - F) + (Fuv - F), F], axis=-1), err


# raw = CONV(eps) * collier ; CONV = exp(-gamma eps + c2 eps^2) Taylor; c2 fixed by probe (Gamma(1+eps): +zeta2/2)
CONV = {"c2": None}


def to_raw(L):
    c2 = CONV["c2"]
    c = np.array([1.0, -EG, EG ** 2 / 2 + c2], complex)
    return pv.lt(L, c) if L.ndim == 1 else np.apply_along_axis(lambda x: pv.lt(x, c), -1, L)


def tensor0(props, mu2):
    """props with r_0 = 0: rank<=3 tensors in pv.tensor format (raw measure)."""
    r = [np.array(p[0], float) for p in props]
    assert not np.any(r[0])
    m2 = [p[1] for p in props]
    minv = [pv.inv(r[1]), pv.inv(r[2], r[1]), pv.inv(r[3], r[2]), pv.inv(r[3]), pv.inv(r[2]), pv.inv(r[3], r[1])]
    Dc, err = dcoef_laurent(minv, m2, mu2)
    D = to_raw(Dc)
    p = [r[1], r[2], r[3]]

    def cnt(idx):
        c = [0, 0, 0]
        for i in idx:
            c[i] += 1
        return tuple(c)
    T0 = D[0, 0, 0, 0]
    T1 = sum(np.einsum("m,k->mk", p[i], D[(0,) + cnt([i])]) for i in range(3))
    g00 = D[1, 0, 0, 0]
    t2 = sum(np.einsum("m,n,k->mnk", p[i], p[j], D[(0,) + cnt([i, j])]) for i, j in itertools.product(range(3), repeat=2))
    gV = sum(np.einsum("m,k->mk", p[i], D[(1,) + cnt([i])]) for i in range(3))
    t3 = sum(np.einsum("m,n,r,k->mnrk", p[i], p[j], p[k], D[(0,) + cnt([i, j, k])])
             for i, j, k in itertools.product(range(3), repeat=3))
    return [T0, T1, (g00, t2), (gV, t3)], err


def tensor(props, P, mu2):
    a = np.array(props[0][0], dtype=float)
    shifted = [(np.array(r, float) - a, m) for r, m in props]
    T, err = tensor0(shifted, mu2)
    _state["last_err"] = err
    if np.any(a):
        T = pv._shift(T, -a)
    return T
