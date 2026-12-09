"""Equal-mass three-gluon tensor through finite order by one-loop tensor reduction.

D0=l²−1, D1=(l+p)²−1, D2=(l+q)²−1 with p²=0. A cubic polynomial
in the three inverse propagators determines the orientation trace.
The transverse tensor average retains 1/(D−2), D=4−2ε.
"""

import math
from itertools import product

from reconstruct import require

EULER = 0.5772156649015329
ZERO = (0.0,) * 4
MONOMIALS = [n for n in product(range(4), repeat=3) if sum(n) <= 3]
TRACE_PAIRINGS = []
for j in range(1, 6):
    a, b, c, d = [i for i in range(1, 6) if i != j]
    sign = 4 if j % 2 else -4
    TRACE_PAIRINGS.extend(
        [
            (sign, ((0, j), (a, b), (c, d))),
            (-sign, ((0, j), (a, c), (b, d))),
            (sign, ((0, j), (a, d), (b, c))),
        ]
    )


def dot(a, b):
    return a[0] * b[0] - sum(x * y for x, y in zip(a[1:], b[1:], strict=True))


def add(a, b):
    return tuple(x + y for x, y in zip(a, b, strict=True))


def scale(k, a):
    return tuple(k * x for x in a)


def sub(a, b):
    return add(a, scale(-1, b))


def tree(k, e):
    return sum(
        dot(e[i], e[(i + 1) % 3]) * dot(sub(k[i], k[(i + 1) % 3]), e[(i + 2) % 3]) for i in range(3)
    )


def bubble(x):
    """The raw massive B0(ε⁰) with Δ−i0, including −γ_E."""
    if abs(x) < 1e-13:
        return -EULER
    if 0 < x < 4:
        return 2 - EULER - 2 * math.sqrt(4 / x - 1) * math.asin(math.sqrt(x) / 2)
    beta = math.sqrt(1 - 4 / x)
    return 2 - EULER - beta * complex(math.log(abs((beta + 1) / (beta - 1))), -math.pi if x > 4 else 0.0)


def primitive(x):
    """Integral of log[1−x y(1−y)−i0]/y. Its divided difference is the finite C0."""
    if abs(x) < 1e-13:
        return 0j
    if 0 < x < 4:
        return -2 * math.asin(math.sqrt(x) / 2) ** 2
    beta = math.sqrt(1 - 4 / x)
    return 0.5 * complex(math.log(abs((beta + 1) / (beta - 1))), -math.pi if x > 4 else 0.0) ** 2


def binomial_polynomial(n, h):
    # Coefficients of (D/h choose n), in ascending powers of D.
    v = [1.0]
    for k in range(n):
        out = [0.0] * (len(v) + 1)
        for power, a in enumerate(v):
            out[power] -= k * a / (k + 1)
            out[power + 1] += a / (h * (k + 1))
        v = out
    return v


class Vertex:
    """Integrate the oriented rank-three trace using scalar A0, B0 and C0."""

    def __init__(self, p, q):
        self.p = p
        self.q = q
        self.t = dot(q, q).real
        self.s = dot(sub(q, p), sub(q, p)).real
        self.g = (self.t - self.s) / 2
        self.shift = (ZERO, p, q)
        require(
            abs(dot(p, p)) < 1e-11 and abs(self.g) > 1e-9,
            "expected one on-shell leg and a nonzero Gram determinant",
        )
        self.dist = ((0.0, 0.0, self.t), (0.0, 0.0, self.s), (self.t, self.s, 0.0))
        self.step = max(1.0, abs(self.t), abs(self.s))
        # Newton interpolation on the integer simplex. Integrate each binomial
        # basis polynomial once, then apply its forward differences to the trace.
        moments = {n: self.moment(n) for n in MONOMIALS}
        weights = {n: [0j, 0j] for n in MONOMIALS}
        for n in MONOMIALS:
            pol = [binomial_polynomial(k, self.step) for k in n]
            terms = list(product(*(range(k + 1) for k in n)))
            bm = [
                sum(math.prod(pol[i][a[i]] for i in range(3)) * moments[a][j] for a in terms)
                for j in (0, 1)
            ]
            for a in terms:
                w = math.prod(math.comb(k, x) for k, x in zip(n, a, strict=True)) * (-1) ** (
                    sum(n) - sum(a)
                )
                for j in (0, 1):
                    weights[a][j] += w * bm[j]
        self.weights = weights

    def moment(self, n):
        """Integral of D^n/(D0 D1 D2) through ε⁰, including pinched tensor bubbles."""
        remaining = [i for i, k in enumerate(n) if k == 0]
        A = (1.0, 1.0 - EULER)
        if len(remaining) == 3:
            return (0.0, (primitive(self.t) - primitive(self.s)) / (self.t - self.s))
        if not remaining:
            return (0.0, 0.0)
        if len(remaining) == 1:
            pos = next((i for i, k in enumerate(n) if k > 1), None)
            return scale(1.0 if pos is None else self.dist[pos][remaining[0]], A)
        j, m = remaining
        i = 3 - j - m
        x = self.dist[j][m]
        w2 = self.dist[i][j]
        wv = (w2 + x - self.dist[i][m]) / 2
        a = w2 - wv
        B = (1.0, bubble(x))
        k = n[i] - 1
        if k == 0:
            return B
        if k == 1:
            return add(A, scale(a, B))
        if x == 0.0:
            return add(
                scale(4 * (self.t - self.g), A),
                scale(self.t**2 - 2 * self.t * self.g + 4 * self.g**2 / 3, B),
            )
        wperp = w2 - wv**2 / x
        b22num = add(scale(0.5, A), scale(1 - x / 4, B))
        b22 = (b22num[0] / 3, b22num[1] / 3 + 2 * b22num[0] / 9)
        return add(
            add(scale(x + 2 * w2 - 4 * wv + 2 * wv**2 / x, A), scale(a * a, B)), scale(4 * wperp, b22)
        )

    def transverse(self, a, b):
        ap, aq = dot(a, self.p), dot(a, self.q)
        bp, bq = dot(b, self.p), dot(b, self.q)
        return dot(a, b) + self.t * ap * bp / self.g**2 - (ap * bq + aq * bp) / self.g

    def numerator(self, ext, d):
        d0, d1, d2 = d
        xp = (d1 - d0) / 2
        xq = (d2 - d0 - self.t) / 2
        u = xq / self.g - self.t * xp / self.g**2
        v = xp / self.g
        lp = add(scale(u, self.p), scale(v, self.q))
        lp2 = d0 + 1 - xp * u - xq * v
        mixed = [[dot(e, add(lp, shift)) for shift in self.shift] for e in ext]

        def pair(i, j):
            a, b = i // 2, j // 2
            if i % 2 == j % 2 == 0:
                return dot(ext[a], ext[b]), None
            if i % 2 == j % 2 == 1:
                return (d[a] + d[b] + 2 - self.dist[a][b]) / 2, None
            return (mixed[a][b], a) if i % 2 == 0 else (mixed[b][a], b)

        scalar = 0j
        trans = 0j
        for sign, indices in TRACE_PAIRINGS:
            z = [pair(*p) for p in indices]
            scalar += sign * z[0][0] * z[1][0] * z[2][0]
            for i in range(3):
                j = (i + 1) % 3
                if z[i][1] is not None and z[j][1] is not None:
                    trans += sign * lp2 * self.transverse(ext[z[i][1]], ext[z[j][1]]) * z[(i + 2) % 3][0]

        def tr4(a, b, c, d):
            return 4 * (dot(a, b) * dot(c, d) - dot(a, c) * dot(b, d) + dot(a, d) * dot(b, c))

        a, b, c = ext
        scalar += tr4(a, b, c, add(lp, self.q)) + tr4(a, lp, b, c) + tr4(a, b, add(lp, self.p), c)
        return scalar, trans

    def evaluate(self, ext, mu2, mt):
        raw = [0j, 0j]
        for n, w in self.weights.items():
            scalar, trans = self.numerator(ext, scale(self.step, n))
            central = scalar + trans / 2
            raw[0] += w[0] * central
            raw[1] += w[1] * central + w[0] * trans / 2
        # Trace reversal gives (A−B)=2A. Tr([Ta,Tb]Tc)=i f^abc T_F fixes the sign.
        factor = 2 / (64 * math.pi**2)
        return {-1: factor * raw[0], 0: factor * (raw[1] + (EULER + math.log(mu2 / mt**2)) * raw[0])}
