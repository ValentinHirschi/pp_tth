"""Schwinger kernels of native sector 149 as reduced Appell F1 Euler periods.

Order (A,B,K,C) = native edges (0,7,4,2).  With the Cheng-Wu gauge
alpha_K + alpha_C = 1 and v = t(1-t) the Symanzik polynomials are

    U = A + B + v,      F = B*G,   G = B + (1-X)A + (1-Y)v = U - X*A - Y*v,

with X = s + t13 + t23 - 1 and Y = t13.  A kernel key (delta, j, k, i, h, p, q)
stands for the raw integral

    Gamma(2eps-delta) binom(3eps-2-delta, j) binom(delta-2eps, k)
      * int dA dB dt A^i B^h t^p (1-t)^q U^(3eps-2-delta-j) (F - i0)^(delta-2eps-k).

Scaling (A,B) by v factors out B(1+p+H, 1+q+H) with H = i+h+delta-j-2k-eps.
The projective coordinates rho = A/U, sigma = v/U, tau = B/U give the Appell
simplex integral, and Euler's one-dimensional form of F1 gives

    raw = derivatives * B(1+p+H,1+q+H) * Gamma(i+1) Gamma(-H) Gamma(h+beta+1)
          / (Gamma(a) Gamma(c-a)) * E,
    E   = int_gamma u^(a-1) (1-u)^(c-a-1) (1-(X+i0)u)^(-i-1) (1-Yu)^H du,

with beta = delta-2eps-k, a = -beta and c = 2+j+k-eps.  (F-i0) gives X+i0.  For
X>1 the pole of (1-Xu)^(-i-1) lies just below (0,1).  The path gamma bulges into
the upper half plane.  Every E is a twisted period of
Phi = u^(2eps) (1-u)^(-3eps) (1-Yu)^(-eps) times a rational function, so
integration by parts reduces it to the masters int Phi, int Phi u and
int Phi/(1-Xu).
"""

from fractions import Fraction as Q
from functools import cache
from math import comb

import mpmath as mp

# Linear factors l_s(u): s=0 -> u, s=1 -> 1-u, s="X" -> 1-Xu, s="Y" -> 1-Yu.
BRANCH = (0, 1, "Y")


def euler_vector(key):
    """Integer exponents (n0, n1, nX, nY) of u, 1-u, 1-Xu, 1-Yu relative to Phi."""
    delta, j, k, i, h, p, q = key
    return (k - delta - 1, 1 + j + delta, -(i + 1), i + h + delta - j - 2 * k)


# ---------------------------------------------------------------- exact algebra
def pmul(a, b):
    out = [Q(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] += x * y
    return out


def ppow(a, n):
    out = [Q(1)]
    for _ in range(n):
        out = pmul(out, a)
    return out


def pdivmod(num, den):
    num = list(num)
    if len(num) < len(den):
        return [Q(0)], num
    quo = [Q(0)] * (len(num) - len(den) + 1)
    for i in range(len(quo) - 1, -1, -1):
        c = num[i + len(den) - 1] / den[-1]
        quo[i] = c
        for j, d in enumerate(den):
            num[i + j] -= c * d
    return quo, num[: len(den) - 1]


def taylor(poly, r, order):
    """Coefficients of poly(r + w) up to w^(order-1)."""
    out = []
    for k in range(order):
        out.append(
            sum(
                (c * comb(n, k) * r ** (n - k) for n, c in enumerate(poly) if n >= k),
                Q(0),
            )
        )
    return out


def series_inverse(a, order):
    out = [Q(1) / a[0]]
    for n in range(1, order):
        out.append(
            -sum(a[m] * out[n - m] for m in range(1, min(n, len(a) - 1) + 1)) / a[0]
        )
    return out


class EulerFamily:
    """Exact partial fractions and numerical IBP reduction at fixed (X, Y)."""

    def __init__(self, X, Y):
        self.X, self.Y = Q(X), Q(Y)
        if not (self.X > 1 and self.Y < 0):
            raise ValueError("this continuation assumes X>1 (upper cut) and Y<0")
        # l_s(u) = slope*(u - root)
        self.lin = {
            0: [Q(0), Q(1)],
            1: [Q(1), Q(-1)],
            "X": [Q(1), -self.X],
            "Y": [Q(1), -self.Y],
        }
        self.root = {0: Q(0), 1: Q(1), "X": 1 / self.X, "Y": 1 / self.Y}
        self.slope = {s: l[1] for s, l in self.lin.items()}
        self.decompose = cache(self._decompose)

    def _decompose(self, n):
        """R = prod l_s^n_s as {('P',m): c} + {(s,m): c * l_s^-m}, exact."""
        names = (0, 1, "X", "Y")
        num, den = [Q(1)], [Q(1)]
        for s, e in zip(names, n, strict=True):
            if e > 0:
                num = pmul(num, ppow(self.lin[s], e))
            elif e < 0:
                den = pmul(den, ppow(self.lin[s], -e))
        quo, rem = pdivmod(num, den)
        out = {("P", m): c for m, c in enumerate(quo) if c}
        for s, e in zip(names, n, strict=True):
            if e >= 0:
                continue
            m = -e
            r = self.root[s]
            # rem/den = rem / (slope^m (u-r)^m * other) ; expand g = rem/(slope^m other)
            other = [Q(1)]
            for s2, e2 in zip(names, n, strict=True):
                if s2 != s and e2 < 0:
                    other = pmul(other, ppow(self.lin[s2], -e2))
            g = pmul(
                taylor(rem, r, m),
                series_inverse(taylor(other, r, m) + [Q(0)] * m, m),
            )[:m]
            for k in range(m):
                # coefficient of (u-r)^(k-m) -> l_s^(k-m) * slope^(m-k)
                if g[k]:
                    out[(s, m - k)] = out.get((s, m - k), Q(0)) + g[k] / self.slope[
                        s
                    ] ** m * self.slope[s] ** (m - k)
        return out

    def check_decomposition(self, n, u):
        """Exact consistency of the partial fractions at a rational sample u."""
        value = Q(1)
        for s, e in zip((0, 1, "X", "Y"), n, strict=True):
            value *= (self.lin[s][0] + self.lin[s][1] * u) ** e
        total = Q(0)
        for (s, m), c in self.decompose(n).items():
            if s == "P":
                total += c * u**m
            else:
                total += c * (self.lin[s][0] + self.lin[s][1] * u) ** (-m)
        return value == total


class Reducer:
    """IBP reduction of twisted periods to masters at one numerical eps."""

    def __init__(self, family, eps):
        self.f = family
        self.eps = eps
        self.alpha = {0: 2 * eps, 1: -3 * eps, "Y": -eps, "X": 0}
        self.lin = {s: [mp.mpf(c.numerator) / c.denominator for c in l] for s, l in family.lin.items()}
        self.root = {s: mp.mpf(r.numerator) / r.denominator for s, r in family.root.items()}
        self.memo = {("P", 0): (1, 0, 0), ("P", 1): (0, 1, 0), ("X", 1): (0, 0, 1)}

    @staticmethod
    def _mul(a, b):
        out = [0] * (len(a) + len(b) - 1)
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                out[i + j] += x * y
        return out

    def _prod(self, names):
        out = [1]
        for s in names:
            out = self._mul(out, self.lin[s])
        return out

    @staticmethod
    def _add(a, b, c=1):
        n = max(len(a), len(b))
        a = list(a) + [0] * (n - len(a))
        for i, y in enumerate(b):
            a[i] += c * y
        return a

    @staticmethod
    def _deriv(a):
        return [i * c for i, c in enumerate(a)][1:] or [0]

    def reduce(self, elem):
        if elem in self.memo:
            return self.memo[elem]
        kind, m = elem
        a = self.alpha
        if kind == "P":
            # g = u^(m-1) (1-u)(1-Yu): d(Phi g)/Phi = polynomial of degree m.
            W = self._prod([1, "Y"])
            g = self._mul([0] * (m - 1) + [1], W)
            T = self._deriv(g)
            for b in BRANCH:
                others = [x for x in BRANCH if x != b]
                # omega g = sum_b alpha_b l_b'/l_b * u^(m-1) (1-u)(1-Yu)
                if b == 0:
                    term = self._mul([0] * (m - 2) + [1], W) if m >= 2 else None
                    if term is None:
                        raise ValueError("u^1 is a master")
                else:
                    term = self._mul([0] * (m - 1) + [1], self._prod([x for x in others if x != 0]))
                T = self._add(T, term, a[b] * self.lin[b][1])
            T = T + [0] * (m + 1 - len(T))
            lead = T[m]
            out = [0, 0, 0]
            for d in range(m):
                if T[d]:
                    v = self.reduce(("P", d))
                    out = [o - T[d] * x / lead for o, x in zip(out, v)]
            self.memo[elem] = tuple(out)
            return self.memo[elem]
        s = kind
        # g = l_s^(1-m) * W_s ; W_s = product of branch factors other than s.
        W = self._prod([b for b in BRANCH if b != s])
        ls, slope, r = self.lin[s], self.lin[s][1], self.root[s]
        # d/du[Phi l_s^(1-m) W] / Phi = l_s^(-m) * T(u)
        T = self._add([(1 - m) * slope * c for c in W], self._mul(ls, self._deriv(W)))
        tail = ls if s == "X" else [1]
        for b in BRANCH:
            rest = self._prod([x for x in BRANCH if x != b])
            T = self._add(T, self._mul(rest, tail), a[b] * self.lin[b][1])
        # expand T about the root: T = sum tau_k (u-r)^k = sum tau_k slope^-k l_s^k
        tau = [
            sum(c * mp.binomial(n, k) * r ** (n - k) for n, c in enumerate(T) if n >= k)
            for k in range(len(T))
        ]
        lead = tau[0]
        out = [0, 0, 0]
        for k in range(1, len(tau)):
            coeff = tau[k] / slope**k
            if not coeff:
                continue
            power = k - m  # l_s^power
            if power < 0:
                v = self.reduce((s, -power))
            else:
                v = self.polynomial(s, power)
            out = [o - coeff * x / lead for o, x in zip(out, v)]
        self.memo[elem] = tuple(out)
        return self.memo[elem]

    def polynomial(self, s, power):
        poly = [1]
        for _ in range(power):
            poly = self._mul(poly, self.lin[s])
        out = [0, 0, 0]
        for d, c in enumerate(poly):
            if c:
                v = self.reduce(("P", d))
                out = [o + c * x for o, x in zip(out, v)]
        return out

    def period(self, n):
        out = [0, 0, 0]
        for elem, c in self.f.decompose(n).items():
            v = self.reduce(elem)
            cc = mp.mpf(c.numerator) / c.denominator
            out = [o + cc * x for o, x in zip(out, v)]
        return out


def contour_period(eps, X, Y, rational, kappa=mp.mpf(1) / 2, maxdegree=None):
    """Direct quadrature of int_gamma Phi R du along the upper bulge (X+i0).

    gamma: u = t + i kappa t(1-t).  Each half is parametrized from its own
    endpoint so that u and 1-u keep full relative precision at the endpoint
    singularities.  rational(u, w) receives u and w = 1-u.
    """

    def piece(x, near_one):
        z = x - 1j * kappa * x * (1 - x)  # 1-u on the half that ends at u=1
        if near_one:
            w = z
            u = 1 - w
            du = 1 - 1j * kappa * (1 - 2 * x)  # du/dt at t = 1-x
        else:
            u = x + 1j * kappa * x * (1 - x)
            w = 1 - u
            du = 1 + 1j * kappa * (1 - 2 * x)
        return (
            u ** (2 * eps) * w ** (-3 * eps) * (1 - Y * u) ** (-eps) * rational(u, w) * du
        )

    half = mp.mpf(1) / 2
    opts = {} if maxdegree is None else {"maxdegree": maxdegree}
    return mp.quad(lambda x: piece(x, False), [0, half], **opts) + mp.quad(
        lambda x: piece(x, True), [0, half], **opts
    )


def masters(eps, X, Y, kappa=mp.mpf(1) / 2):
    """int Phi, int Phi u (Gauss functions, Y<0) and int Phi/(1-(X+i0)u)."""
    m0 = mp.beta(1 + 2 * eps, 1 - 3 * eps) * mp.hyp2f1(eps, 1 + 2 * eps, 2 - eps, Y)
    m1 = mp.beta(2 + 2 * eps, 1 - 3 * eps) * mp.hyp2f1(eps, 2 + 2 * eps, 3 - eps, Y)
    m2 = contour_period(eps, X, Y, lambda u, w: 1 / (1 - X * u), kappa)
    return m0, m1, m2


def kernel_prefactor(key, eps, gamma=None):
    """Everything multiplying E, including the derivative binomials.

    gamma(n, c) must return Gamma(n + c*eps); arguments are integer + c*eps.
    """
    if gamma is None:
        gamma = lambda n, c: mp.gamma(n + c * eps)
    delta, j, k, i, h, p, q = key
    n_h = i + h + delta - j - 2 * k  # H = n_h - eps
    binoms = mp.binomial(3 * eps - 2 - delta, j) * mp.binomial(delta - 2 * eps, k)
    return (
        gamma(-delta, 2)
        * binoms
        * gamma(1 + p + n_h, -1)
        * gamma(1 + q + n_h, -1)
        / gamma(2 + p + q + 2 * n_h, -2)
        * mp.factorial(i)
        * gamma(-n_h, 1)
        * gamma(h + delta - k + 1, -2)
        / (gamma(k - delta, 2) * gamma(2 + j + delta, -3))
    )


def node_values(keys, eps, family, X, Y, kappa=mp.mpf(1) / 2, master_values=None):
    """Values of every kernel key at one regulator value."""
    red = Reducer(family, eps)
    mv = master_values if master_values is not None else masters(eps, X, Y, kappa)
    gamma = cache(lambda n, c: mp.gamma(n + c * eps))
    cache_e = {}
    out = []
    for key in keys:
        n = euler_vector(key)
        if n not in cache_e:
            v = red.period(n)
            cache_e[n] = mp.fsum(x * y for x, y in zip(v, mv))
        out.append(kernel_prefactor(key, eps, gamma) * cache_e[n])
    return out
