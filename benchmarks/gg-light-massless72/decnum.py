"""Standard-library high-precision numerics for the GG-NL1-MASSLESS72 verifier.

Decimal arithmetic (working precision PREC digits), a minimal complex type over Decimal, truncated Laurent series in
eps, and the constants pi, gamma_E and zeta(k) computed from scratch (no tables, no mpmath).
"""
from decimal import Decimal, getcontext, localcontext
from fractions import Fraction

PREC = 80
getcontext().prec = PREC
D0, D1 = Decimal(0), Decimal(1)


def dec(x):
    """exact conversion of int / Fraction / str / Decimal to Decimal (rounded to the context precision)"""
    if isinstance(x, Decimal):
        return +x
    if isinstance(x, Fraction):
        return Decimal(x.numerator) / Decimal(x.denominator)
    if isinstance(x, (int, str)):
        return +Decimal(x)
    if isinstance(x, float):
        return +Decimal(repr(x))
    raise TypeError(type(x))


class C:
    """complex number with Decimal parts"""
    __slots__ = ("re", "im")

    def __init__(self, re=D0, im=D0):
        self.re = re if isinstance(re, Decimal) else dec(re)
        self.im = im if isinstance(im, Decimal) else dec(im)

    def __add__(self, o):
        o = cx(o)
        return C(self.re + o.re, self.im + o.im)

    __radd__ = __add__

    def __sub__(self, o):
        o = cx(o)
        return C(self.re - o.re, self.im - o.im)

    def __rsub__(self, o):
        return cx(o) - self

    def __neg__(self):
        return C(-self.re, -self.im)

    def __mul__(self, o):
        if isinstance(o, C):
            return C(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)
        o = dec(o)
        return C(self.re * o, self.im * o)

    __rmul__ = __mul__

    def __truediv__(self, o):
        if isinstance(o, C):
            n = o.re * o.re + o.im * o.im
            return C((self.re * o.re + self.im * o.im) / n, (self.im * o.re - self.re * o.im) / n)
        o = dec(o)
        return C(self.re / o, self.im / o)

    def conj(self):
        return C(self.re, -self.im)

    def abs(self):
        return (self.re * self.re + self.im * self.im).sqrt()

    def is_zero(self):
        return self.re == 0 and self.im == 0

    def __repr__(self):
        return "C(%s, %s)" % (self.re, self.im)


def cx(x):
    return x if isinstance(x, C) else C(dec(x), D0)


I = C(D0, D1)


# ------------------------------------------------------------------------------------------------ constants
_CONST = {}


def pi():
    if "pi" not in _CONST:
        with localcontext() as ctx:
            ctx.prec = PREC + 10
            # Python decimal documentation recipe (Taylor series of arcsin-type), exact to working precision
            three = Decimal(3)
            lasts, t, s, n, na, d, da = 0, three, 3, 1, 0, 0, 24
            while s != lasts:
                lasts = s
                n, na = n + na, na + 8
                d, da = d + da, da + 32
                t = (t * n) / d
                s += t
            _CONST["pi"] = +s
    return +_CONST["pi"]


def euler_gamma():
    """Brent-McMillan algorithm B1: gamma = U/V - ln n with A_k, B_k recursions"""
    if "gamma" not in _CONST:
        with localcontext() as ctx:
            ctx.prec = PREC + 20
            n = 60  # error ~ exp(-4n) ~ 1e-104
            N = int(4.971 * n) + 10
            ln_n = Decimal(n).ln()
            A = -ln_n
            B = Decimal(1)
            U, V = A, B
            for k in range(1, N):
                kk = Decimal(k)
                B = B * n * n / (kk * kk)
                A = (A * n * n / kk + B) / kk
                U += A
                V += B
            _CONST["gamma"] = +(U / V)
    return +_CONST["gamma"]


def zeta(k):
    """Riemann zeta(k), k >= 2, by Borwein's algorithm for the alternating series eta(k) = (1 - 2^{1-k}) zeta(k)"""
    key = ("zeta", k)
    if key not in _CONST:
        with localcontext() as ctx:
            ctx.prec = PREC + 20
            n = 140  # error ~ 3 / (3 + sqrt 8)^n ~ 1e-107
            # d_k = n sum_{i=0}^{k} (n+i-1)! 4^i / ((n-i)! (2i)!)
            from math import factorial
            ds = []
            acc = Fraction(0)
            for i in range(n + 1):
                acc += Fraction(n * factorial(n + i - 1) * 4 ** i, factorial(n - i) * factorial(2 * i))
                ds.append(acc)
            dn = ds[n]
            s = Fraction(0)
            for j in range(n):
                s += Fraction((-1) ** j) * (ds[j] - dn) / Fraction((j + 1) ** k)
            eta = -s / dn
            z = eta / (1 - Fraction(1, 2 ** (k - 1)))
            _CONST[key] = dec(z)
    return +_CONST[key]


# ------------------------------------------------------------------------------------------------ Laurent series
class Ser:
    """truncated Laurent series sum_{n=lo}^{hi} c_n eps^n, coefficients C (complex) or Fraction; hi is the truncation"""
    __slots__ = ("c", "hi")

    def __init__(self, coeffs, hi):
        self.c = {k: v for k, v in coeffs.items() if k <= hi}
        self.hi = hi

    @property
    def lo(self):
        return min(self.c) if self.c else self.hi + 1

    def __add__(self, o):
        hi = min(self.hi, o.hi)
        out = dict()
        for k in set(self.c) | set(o.c):
            if k <= hi:
                a, b = self.c.get(k), o.c.get(k)
                out[k] = a if b is None else (b if a is None else a + b)
        return Ser(out, hi)

    def __neg__(self):
        return Ser({k: -v for k, v in self.c.items()}, self.hi)

    def __sub__(self, o):
        return self + (-o)

    def __mul__(self, o):
        if not isinstance(o, Ser):
            return Ser({k: v * o for k, v in self.c.items()}, self.hi)
        if not self.c or not o.c:
            return Ser({}, min(self.hi - 0, o.hi))
        hi = min(self.hi + o.lo, o.hi + self.lo)
        out = {}
        for i, a in self.c.items():
            for j, b in o.c.items():
                if i + j <= hi:
                    t = a * b
                    out[i + j] = t if (i + j) not in out else out[i + j] + t
        return Ser(out, hi)

    __rmul__ = __mul__

    def map(self, f):
        return Ser({k: f(v) for k, v in self.c.items()}, self.hi)

    def get(self, k):
        return self.c.get(k, None)


def ser_exp(c, hi):
    """exp(c eps) as a series to order hi; c Decimal or C"""
    out, t = {0: C(D1)}, C(D1)
    cc = cx(c)
    for n in range(1, hi + 1):
        t = t * cc / n
        out[n] = t
    return Ser(out, hi)


def fser_inverse(coeffs, hi):
    """1 / sum_{n>=0} a_n x^n (exact Fractions, a_0 != 0) to order hi"""
    a0 = coeffs[0]
    out = [Fraction(1) / a0]
    for n in range(1, hi + 1):
        s = sum((coeffs[k] if k < len(coeffs) else 0) * out[n - k] for k in range(1, n + 1))
        out.append(-s / a0)
    return out
