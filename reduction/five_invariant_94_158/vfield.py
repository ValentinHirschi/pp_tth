"""Batched finite-field evaluation of the native 94/158 pipeline.

VMod is a drop-in replacement for sector126_family.Mod whose value is a numpy
int64 array of residues (one per sample point, p < 2^31 so products fit int64).
The tracked pipeline (sector94_158_map.evaluate_map and everything it calls) is
generic in the field, so running it with VMod replays the *same* recorded Laporta
pivot plan at N points at once.  Only two chart-reading helpers that coerce the
chart to Fraction are replaced in-process (Kinematics, paper_chart); no tracked
file is modified.

Truthiness: an element is "nonzero" if any point is nonzero (structural zeros are
dropped exactly as in the scalar code).  A division by an element that vanishes at
some points marks those points bad (BAD mask); they are discarded by the caller.
"""

from fractions import Fraction as Q
from unittest.mock import patch

import numpy as np

import probe

# isort: split
import sector94_158_map as M
import sector126_family
import sector126_ibp
import sector126_rows


class VMod:
    __slots__ = ("v",)
    p = 2147483647
    n = 1
    BAD = None

    def __init__(self, v):
        if isinstance(v, VMod):
            self.v = v.v
        elif isinstance(v, Q):
            p = VMod.p
            self.v = np.int64(v.numerator % p * pow(v.denominator % p, -1, p) % p)
        elif isinstance(v, np.ndarray):
            self.v = v.astype(np.int64) % VMod.p
        else:
            self.v = np.int64(int(v) % VMod.p)

    @staticmethod
    def _w(v):
        r = VMod.__new__(VMod)
        r.v = v
        return r

    @staticmethod
    def _c(o):
        return o if isinstance(o, VMod) else VMod(o)

    def __add__(a, b):
        return VMod._w((a.v + VMod._c(b).v) % VMod.p)

    __radd__ = __add__

    def __sub__(a, b):
        return VMod._w((a.v - VMod._c(b).v) % VMod.p)

    def __rsub__(a, b):
        return VMod._w((VMod._c(b).v - a.v) % VMod.p)

    def __neg__(a):
        return VMod._w((-a.v) % VMod.p)

    def __mul__(a, b):
        return VMod._w((a.v * VMod._c(b).v) % VMod.p)

    __rmul__ = __mul__

    def inv(a):
        p = VMod.p
        x = np.broadcast_to(a.v, (VMod.n,)).copy() if np.ndim(a.v) else a.v
        if np.ndim(x):
            zero = x == 0
            if zero.any():
                if zero.all():
                    raise ZeroDivisionError("division by structural zero")
                VMod.BAD |= zero
                x = np.where(zero, 1, x)
            # Fermat: x^(p-2)
            e, r, b = p - 2, np.ones_like(x), x
            while e:
                if e & 1:
                    r = r * b % p
                b = b * b % p
                e >>= 1
            return VMod._w(r)
        if int(x) == 0:
            raise ZeroDivisionError
        return VMod._w(np.int64(pow(int(x), p - 2, p)))

    def __truediv__(a, b):
        return a * VMod._c(b).inv()

    def __rtruediv__(a, b):
        return VMod._c(b) * a.inv()

    def __pow__(a, n):
        if n < 0:
            return (a ** (-n)).inv()
        r = VMod._w(np.int64(1))
        b = a
        while n:
            if n & 1:
                r = r * b
            b = b * b
            n >>= 1
        return r

    def __bool__(self):
        return bool(np.any(self.v))

    def __repr__(self):
        return f"VMod({self.v})"


def affine_coordinates(fn):
    """Extract the coefficients of the shared affine chart conversion over Q once."""
    zero = fn([0] * 6)
    directions = [fn([int(i == j) for j in range(6)]) for i in range(6)]
    return {
        key: (v, [(i, col[key] - v) for i, col in enumerate(directions) if col[key] != v])
        for key, v in zero.items()
    }


_PRODUCT_CHART = affine_coordinates(lambda chart: sector126_family.Kinematics(chart, Q).q)
PAPER_CHART_AFFINE = affine_coordinates(sector126_rows.paper_chart)


def apply_chart(stencil, chart, scalar=VMod):
    return {key: sum((chart[i] * c for i, c in weights), scalar(v)) for key, (v, weights) in stencil.items()}


class VKinematics(sector126_family.Kinematics):
    def __init__(self, chart, field):
        self.chart, self.field, self.s = chart, field, chart[1]
        self.q = apply_chart(_PRODUCT_CHART, chart)


def batch(mask, X, E, prime, *, fixed, alternate=False, words=None, Hs=None):
    """X: int array (N,5) of residues (s,t13,t14,t23,t24); E: (N,) eps residues.
    Returns (rows, wordlist, values[nw, nr, N] int64, good mask[N], roots)."""
    if not 2 < prime < 2**31:
        raise ValueError("batched field requires an odd prime below 2^31")
    table, allwords, plans = probe.setup(fixed, mask, alternate)
    if words is not None:
        allwords = {w: allwords[w] for w in words}
    X = np.asarray(X, dtype=np.int64) % prime
    E = np.asarray(E, dtype=np.int64) % prime
    N = len(E)
    VMod.p, VMod.n = prime, N
    VMod.BAD = np.zeros(N, dtype=bool)
    hv = VMod(probe.H) if Hs is None else VMod(np.asarray(Hs, dtype=np.int64) % prime)
    chart = [hv] + [VMod(X[:, i]) for i in range(5)]
    # The scalar implementation owns the chart polynomials and the complete IBP solver.
    # Scope the vector adapters and ordering to this call (one solver per process).
    with (
        patch.object(M, "Kinematics", VKinematics),
        patch.object(sector126_rows, "paper_chart", lambda c: apply_chart(PAPER_CHART_AFFINE, c)),
        patch.object(sector126_ibp, "ALTERNATE", alternate),
    ):
        sol, res, roots, timing = M.evaluate_map(mask, table, allwords, plans, chart, VMod(E), VMod)
    good = ~VMod.BAD
    for r in res.values():
        for x in r:
            arr = np.broadcast_to(x.v, (N,))
            good &= arr == 0
    wl = sorted(sol)
    rows = M.ROWS[mask]
    vals = np.zeros((len(wl), len(rows), N), dtype=np.int64)
    for i, w in enumerate(wl):
        for j, r in enumerate(rows):
            v = sol[w].get(r)
            if v is not None:
                vals[i, j] = np.broadcast_to(v.v, (N,))
    return rows, wl, vals, good, roots, timing
