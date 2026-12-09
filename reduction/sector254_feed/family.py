"""Canonical 11-index D0937/D0496 family and its twelve ordinary momentum-space IBP generators.

Index n = (n_1..n_8, n_x, n_y, n_z); the integrand is prod_i X_i^{-n_i} with
  D1=(l-p1-p2)^2, D2=l^2, D3=(k-l)^2, D4=(k-l+p2)^2, D5=(k-p1)^2, D6=k^2,
  D7=(l-p1-p2+ptb)^2-m^2, D8=(l-pt)^2-m^2, x=k.pt, y=k.ptb, z=l.p2     (m=1)
(three_line_sunsets.LINES, canonical loop basis k_can = l_native, l_can = k_native+p1+p2).
The chart is (h, s, t13, t14, t23, t24) in units of m_t^2 and the external scalar products come
from three_line_sunsets.dot, i.e. exactly the convention of the archived exact rows.

Generators: O[q, v] = d/dq . (v * integrand), q in (k, l), v in (k, l, p1, p2, pt, ptb).
A relation is returned as {index: (a, b)} meaning coefficient a + b*eps with D = 4 - 2 eps.
Coefficients are exact rational functions affine in epsilon.
"""

import sys
from fractions import Fraction as Q
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "reduction/cluster"))

from three_line_sunsets import dot

N = 11
# scalar products: kk ll kl k1 k2 kt kb l1 l2 lt lb
SP = ("kk", "ll", "kl", "k1", "k2", "kt", "kb", "l1", "l2", "lt", "lb")
SPI = {s: i for i, s in enumerate(SP)}
EXT = ("p1", "p2", "pt", "pb")


def external_products(chart):
    """{(a, b): Fraction} for a, b in EXT, from the chart (h, s, t13, t14, t23, t24), m=1."""
    c = (Q(1), *map(Q, chart))
    basis = {e: tuple(int(i == j) for j in range(4)) for i, e in enumerate(EXT)}
    out = {}
    for a in EXT:
        for b in EXT:
            coeffs = dot(basis[a], basis[b])
            out[a, b] = sum(x * y for x, y in zip(coeffs, c))
    return out


class Family:
    def __init__(self, chart):
        self.chart = tuple(map(Q, chart))
        g = self.g = external_products(self.chart)
        s = 2 * g["p1", "p2"]
        const7 = s - 2 * g["p1", "pb"] - 2 * g["p2", "pb"] + g["pb", "pb"] - 1
        rows = []  # (dict sp->coeff, constant)
        rows.append(({"ll": 1, "l1": -2, "l2": -2}, s))
        rows.append(({"ll": 1}, 0))
        rows.append(({"kk": 1, "kl": -2, "ll": 1}, 0))
        rows.append(({"kk": 1, "kl": -2, "ll": 1, "k2": 2, "l2": -2}, 0))
        rows.append(({"kk": 1, "k1": -2}, 0))
        rows.append(({"kk": 1}, 0))
        rows.append(({"ll": 1, "l1": -2, "l2": -2, "lb": 2}, const7))
        rows.append(({"ll": 1, "lt": -2}, g["pt", "pt"] - 1))
        rows.append(({"kt": 1}, 0))
        rows.append(({"kb": 1}, 0))
        rows.append(({"l2": 1}, 0))
        self.M = [[Q(r.get(sp, 0)) for sp in SP] for r, _ in rows]
        self.c = [Q(c) for _, c in rows]
        self.Minv = invert(self.M)
        # sp_j = sum_i Minv[j][i] (X_i - c_i)
        self.sp_in_X = []
        for j in range(N):
            lin = {i: self.Minv[j][i] for i in range(N) if self.Minv[j][i]}
            const = -sum(self.Minv[j][i] * self.c[i] for i in range(N))
            self.sp_in_X.append((lin, const))
        self._deriv = {}
        for q in ("k", "l"):
            for v in ("k", "l", *EXT):
                self._deriv[q, v] = [self._dX(i, q, v) for i in range(N)]

    def vdot(self, v, w):
        """v.w as (dict sp->coeff, constant); v, w in (k, l, p1, p2, pt, pb)."""
        if v in EXT and w in EXT:
            return {}, self.g[v, w]
        if v in EXT:
            v, w = w, v
        if w in EXT:
            return {v + {"p1": "1", "p2": "2", "pt": "t", "pb": "b"}[w]: Q(1)}, Q(0)
        key = "".join(sorted((v, w)))  # kk, kl, ll
        return {key: Q(1)}, Q(0)

    def _dX(self, i, q, v):
        """v . d/dq X_i expressed in the X basis: (dict X_j -> coeff, constant)."""
        lin, const = {}, Q(0)
        for j, mij in enumerate(self.M[i]):
            if not mij:
                continue
            sp = SP[j]
            # d/dq^mu of the scalar product sp, contracted with v
            terms = []
            if sp == q + q:  # kk or ll
                terms.append((2, q))
            elif sp == "kl":
                terms.append((1, "l" if q == "k" else "k"))
            elif sp[0] == q:  # k1, kt, l2, ...
                terms.append((1, {"1": "p1", "2": "p2", "t": "pt", "b": "pb"}[sp[1]]))
            for f, w in terms:
                d, c0 = self.vdot(v, w)
                for s2, x in d.items():
                    lin[s2] = lin.get(s2, 0) + mij * f * x
                const += mij * f * c0
        # convert sp -> X
        out = {}
        for s2, x in lin.items():
            l2, c2 = self.sp_in_X[SPI[s2]]
            for k2, y in l2.items():
                out[k2] = out.get(k2, 0) + x * y
            const += x * c2
        return {k2: y for k2, y in out.items() if y}, const

    def ibp(self, n, q, v):
        """Relation O[q,v] applied at index n: {index: (a, b)} with coefficient a + b eps."""
        rel = {}

        def add(idx, a, b=Q(0)):
            if a or b:
                x = rel.get(idx, (Q(0), Q(0)))
                rel[idx] = (x[0] + a, x[1] + b)

        if q == v:
            add(tuple(n), Q(4), Q(-2))
        for i in range(N):
            ni = n[i]
            if not ni:
                continue
            lin, const = self._deriv[q, v][i]
            up = list(n)
            up[i] += 1
            if const:
                add(tuple(up), -ni * const)
            for j, a in lin.items():
                w = list(up)
                w[j] -= 1
                add(tuple(w), -ni * a)
        return {k: c for k, c in rel.items() if c[0] or c[1]}


def invert(M):
    n = len(M)
    A = [list(r) + [Q(int(i == j)) for j in range(n)] for i, r in enumerate(M)]
    for c in range(n):
        p = next(r for r in range(c, n) if A[r][c])
        A[c], A[p] = A[p], A[c]
        inv = 1 / A[c][c]
        A[c] = [x * inv for x in A[c]]
        for r in range(n):
            if r != c and A[r][c]:
                f = A[r][c]
                A[r] = [x - f * y for x, y in zip(A[r], A[c])]
    return [r[n:] for r in A]
