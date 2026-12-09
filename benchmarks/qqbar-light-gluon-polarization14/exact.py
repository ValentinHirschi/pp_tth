"""Exact arithmetic used by the package (standard library only).

* Poly / RatE: polynomials and rational functions of eps (D = 4 - 2 eps) with Fraction coefficients.
* AlphaRat: polynomials in the gauge parameter alpha = 1 - xi_cov with RatE coefficients.
* ZPoly: polynomials over Q in the symbols gE (Euler's gamma), z2, z3, z5, z7, z9, z11 (even zeta values are
  reduced to powers of z2 = pi^2/6); ZSeries: truncated Laurent series in eps with ZPoly coefficients.
* gamma_signature_series: exact eps expansion of prod_c Gamma(1 + c eps)^e_c from
  ln Gamma(1+x) = -gE x + sum_{k>=2} (-1)^k zeta_k x^k / k.
* Decimal evaluation of pi, gE and odd zeta values to any precision (Machin, Brent-McMillan, Borwein), used
  only to turn exact coefficients into numbers.
"""
from decimal import Decimal, getcontext, localcontext
from fractions import Fraction as Fr
from functools import lru_cache
import math

# ----------------------------------------------------------------------------- univariate polynomials in eps
def ptrim(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return tuple(p)


def padd(a, b):
    n = max(len(a), len(b))
    return ptrim([(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)])


def pneg(a):
    return tuple(-x for x in a)


def pmul(a, b):
    if not a or not b:
        return ()
    out = [Fr(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] += x * y
    return ptrim(out)


def pscale(a, c):
    return ptrim([x * c for x in a])


def pdivmod(a, b):
    a = list(a)
    q = [Fr(0)] * max(len(a) - len(b) + 1, 1)
    lb, cb = len(b) - 1, b[-1]
    while len(ptrim(a)) - 1 >= lb and ptrim(a):
        a = list(ptrim(a))
        d = len(a) - 1 - lb
        c = a[-1] / cb
        q[d] = c
        for i, y in enumerate(b):
            a[i + d] -= c * y
    return ptrim(q), ptrim(a)


def pgcd(a, b):
    a, b = ptrim(a), ptrim(b)
    while b:
        a, b = b, pdivmod(a, b)[1]
    return pscale(a, 1 / a[-1]) if a else (Fr(1),)


def peval(p, x):
    r = 0
    for c in reversed(p):
        r = r * x + c
    return r


def poly_from_D(pD):
    """polynomial in D (low degree first) -> polynomial in eps with D = 4 - 2 eps"""
    out = ()
    base = (Fr(4), Fr(-2))
    pw = (Fr(1),)
    for c in pD:
        if c:
            out = padd(out, pscale(pw, Fr(c)))
        pw = pmul(pw, base)
    return out


class RatE:
    """num(eps)/den(eps), reduced, den monic."""
    __slots__ = ("n", "d")

    def __init__(self, n, d=(Fr(1),), reduce=True):
        n = ptrim(tuple(Fr(x) for x in n))
        d = ptrim(tuple(Fr(x) for x in d))
        if not d:
            raise ZeroDivisionError
        if not n:
            self.n, self.d = (), (Fr(1),)
            return
        if reduce:
            g = pgcd(n, d)
            if len(g) > 1:
                n, d = pdivmod(n, g)[0], pdivmod(d, g)[0]
        c = d[-1]
        self.n, self.d = pscale(n, 1 / c), pscale(d, 1 / c)

    @staticmethod
    def const(c):
        return RatE((Fr(c),))

    def iszero(self):
        return not self.n

    def __add__(self, o):
        if not isinstance(o, RatE):
            o = RatE.const(o)
        if self.d == o.d:
            return RatE(padd(self.n, o.n), self.d)
        return RatE(padd(pmul(self.n, o.d), pmul(o.n, self.d)), pmul(self.d, o.d))

    __radd__ = __add__

    def __neg__(self):
        return RatE(pneg(self.n), self.d, reduce=False)

    def __sub__(self, o):
        return self + (-o if isinstance(o, RatE) else RatE.const(-o))

    def __rsub__(self, o):
        return (-self) + o

    def __mul__(self, o):
        if not isinstance(o, RatE):
            return RatE(pscale(self.n, Fr(o)), self.d, reduce=False) if o else RatE(())
        return RatE(pmul(self.n, o.n), pmul(self.d, o.d))

    __rmul__ = __mul__

    def __truediv__(self, o):
        if not isinstance(o, RatE):
            o = RatE.const(o)
        return RatE(pmul(self.n, o.d), pmul(self.d, o.n))

    def __eq__(self, o):
        if not isinstance(o, RatE):
            o = RatE.const(o)
        return self.n == o.n and self.d == o.d

    def __hash__(self):
        return hash((self.n, self.d))

    def at(self, x):
        return peval(self.n, Fr(x)) / peval(self.d, Fr(x))

    def laurent(self, hi):
        """exact Laurent coefficients {k: Fraction} for k <= hi (eps expansion at 0)"""
        if not self.n:
            return {}
        d = list(self.d)
        sh = 0
        while d[0] == 0:
            d.pop(0)
            sh += 1
        n = list(self.n)
        nmax = hi + sh
        out = {}
        # power series n/d: q_k = (n_k - sum_{j>=1} d_j q_{k-j}) / d_0
        q = []
        for k in range(0, max(nmax + 1, 0)):
            v = n[k] if k < len(n) else Fr(0)
            for j in range(1, min(k, len(d) - 1) + 1):
                v -= d[j] * q[k - j]
            q.append(v / d[0])
        for k, v in enumerate(q):
            if v:
                out[k - sh] = v
        return out

    def pole_order(self):
        d = self.d
        k = 0
        while d[k] == 0:
            k += 1
        n = self.n
        j = 0
        while n[j] == 0:
            j += 1
        return k - j

    def __repr__(self):
        return "RatE(%s / %s)" % (pstr(self.n), pstr(self.d))

    def to_json(self):
        return {"num_eps_low_first": [str(x) for x in self.n], "den_eps_low_first": [str(x) for x in self.d]}


def pstr(p, var="ep"):
    if not p:
        return "0"
    s = []
    for i, c in enumerate(p):
        if c:
            s.append("%s%s" % (("+" if c > 0 else "-") + str(abs(c)), "" if i == 0 else "*%s^%d" % (var, i)))
    return "".join(s)


EPS = RatE((Fr(0), Fr(1)))
DIM = RatE((Fr(4), Fr(-2)))


class AlphaRat:
    """sum_k alpha^k c_k, c_k RatE (alpha = 1 - xi_cov; Feynman gauge alpha = 0)."""
    __slots__ = ("c",)

    def __init__(self, c=None):
        self.c = {k: v for k, v in (c or {}).items() if not v.iszero()}

    def __add__(self, o):
        out = dict(self.c)
        for k, v in o.c.items():
            out[k] = out[k] + v if k in out else v
        return AlphaRat(out)

    def __sub__(self, o):
        return self + o.scale(-1)

    def scale(self, x):
        return AlphaRat({k: v * x for k, v in self.c.items()})

    def iszero(self):
        return not self.c

    def at_alpha(self, a):
        tot = RatE(())
        for k, v in self.c.items():
            tot = tot + v * (Fr(a) ** k)
        return tot

    def __eq__(self, o):
        return (self - o).iszero()


# ----------------------------------------------------------------------------- zeta ring
SYMS = ("gE", "z2", "z3", "z5", "z7", "z9", "z11", "z13")
NS = len(SYMS)


def _mono(**kw):
    return tuple(kw.get(s, 0) for s in SYMS)


ONE_M = _mono()


class ZPoly:
    """polynomial over Q in SYMS: dict monomial-exponent-tuple -> Fraction"""
    __slots__ = ("t",)

    def __init__(self, t=None):
        self.t = {k: Fr(v) for k, v in (t or {}).items() if v}

    @staticmethod
    def const(c):
        return ZPoly({ONE_M: Fr(c)})

    @staticmethod
    def sym(name, power=1):
        return ZPoly({tuple(power if s == name else 0 for s in SYMS): Fr(1)})

    def __add__(self, o):
        if not isinstance(o, ZPoly):
            o = ZPoly.const(o)
        out = dict(self.t)
        for k, v in o.t.items():
            out[k] = out.get(k, 0) + v
        return ZPoly(out)

    __radd__ = __add__

    def __neg__(self):
        return ZPoly({k: -v for k, v in self.t.items()})

    def __sub__(self, o):
        return self + (-o if isinstance(o, ZPoly) else ZPoly.const(-o))

    def __mul__(self, o):
        if not isinstance(o, ZPoly):
            o = Fr(o)
            return ZPoly({k: v * o for k, v in self.t.items()})
        out = {}
        for k1, v1 in self.t.items():
            for k2, v2 in o.t.items():
                k = tuple(a + b for a, b in zip(k1, k2))
                out[k] = out.get(k, 0) + v1 * v2
        return ZPoly(out)

    __rmul__ = __mul__

    def iszero(self):
        return not self.t

    def __eq__(self, o):
        if not isinstance(o, ZPoly):
            o = ZPoly.const(o)
        return (self - o).iszero()

    def subs_gE(self, value_poly):
        """replace gE by a ZPoly (used to drop gE: value 0)"""
        out = ZPoly()
        for k, v in self.t.items():
            term = ZPoly({tuple(0 if i == 0 else e for i, e in enumerate(k)): v})
            for _ in range(k[0]):
                term = term * value_poly
            out = out + term
        return out

    def __str__(self):
        if not self.t:
            return "0"
        parts = []
        for k in sorted(self.t, key=lambda m: (sum(m), m)):
            v = self.t[k]
            mon = "*".join(("%s^%d" % (s, e)) if e > 1 else s for s, e in zip(SYMS, k) if e)
            parts.append("%s%s" % (v, ("*" + mon) if mon else ""))
        return " + ".join(parts)

    def evaluate(self, consts):
        tot = Decimal(0)
        for k, v in self.t.items():
            term = Decimal(v.numerator) / Decimal(v.denominator)
            for s, e in zip(SYMS, k):
                if e:
                    term *= consts[s] ** e
            tot += term
        return tot


def zeta_even_over_z2(n):
    """zeta(2m) / zeta(2)^m as a Fraction (n = 2m)"""
    m = n // 2
    B = bernoulli(n)
    # zeta(2m) = (-1)^{m+1} B_{2m} (2 pi)^{2m} / (2 (2m)!),  zeta(2)^m = pi^{2m} / 6^m
    return Fr((-1) ** (m + 1)) * B * Fr(2) ** n * Fr(6) ** m / (2 * math.factorial(n))


@lru_cache(None)
def bernoulli(n):
    A = [Fr(0)] * (n + 1)
    for m in range(n + 1):
        A[m] = Fr(1, m + 1)
        for j in range(m, 0, -1):
            A[j - 1] = j * (A[j - 1] - A[j])
    return A[0] if n != 1 else Fr(-1, 2)


def zeta_poly(k):
    if k % 2 == 0:
        return ZPoly.sym("z2", k // 2) * zeta_even_over_z2(k)
    name = "z%d" % k
    if name not in SYMS:
        raise ValueError("zeta(%d) beyond the symbol table" % k)
    return ZPoly.sym(name)


# ----------------------------------------------------------------------------- series in eps
class ZSeries:
    """truncated Laurent series sum_{k<=hi} eps^k c_k, c_k ZPoly; hi = last valid order"""
    __slots__ = ("c", "hi")

    def __init__(self, c, hi):
        self.c = {k: v for k, v in c.items() if k <= hi and not v.iszero()}
        self.hi = hi

    def lo(self):
        return min(self.c) if self.c else self.hi

    def __add__(self, o):
        hi = min(self.hi, o.hi)
        out = {}
        for s in (self, o):
            for k, v in s.c.items():
                if k <= hi:
                    out[k] = out[k] + v if k in out else v
        return ZSeries(out, hi)

    def __mul__(self, o):
        if not isinstance(o, ZSeries):
            return ZSeries({k: v * o for k, v in self.c.items()}, self.hi)
        hi = min(self.hi + o.lo(), o.hi + self.lo())
        out = {}
        for i, a in self.c.items():
            for j, b in o.c.items():
                if i + j <= hi:
                    out[i + j] = out[i + j] + a * b if i + j in out else a * b
        return ZSeries(out, hi)

    def scale(self, x):
        return ZSeries({k: v * x for k, v in self.c.items()}, self.hi)

    def coef(self, k):
        if k > self.hi:
            raise ValueError("order %d beyond series depth %d" % (k, self.hi))
        return self.c.get(k, ZPoly())


def rat_series(r, hi):
    return ZSeries({k: ZPoly.const(v) for k, v in r.laurent(hi).items()}, hi)


def exp_series(lin, hi):
    """exp(L) for L = sum_{k>=1} eps^k L_k (ZSeries with no k<=0 terms), to order hi"""
    # E' = L' E  ->  n E_n = sum_{k=1}^n k L_k E_{n-k}
    E = {0: ZPoly.const(1)}
    for n in range(1, hi + 1):
        acc = ZPoly()
        for k in range(1, n + 1):
            Lk = lin.c.get(k)
            if Lk is not None and (n - k) in E:
                acc = acc + Lk * E[n - k] * k
        E[n] = acc * Fr(1, n)
    return ZSeries(E, hi)


def lngamma1_series(c, hi):
    """ln Gamma(1 + c eps) as ZSeries (orders 1..hi)"""
    c = Fr(c)
    out = {1: ZPoly.sym("gE") * (-c)}
    for k in range(2, hi + 1):
        out[k] = zeta_poly(k) * (Fr((-1) ** k) * c ** k / k)
    return ZSeries(out, hi)


def gamma_signature_series(sig, hi):
    """prod_c Gamma(1 + c eps)^e for sig = {c: e}, exact to eps^hi"""
    L = ZSeries({}, hi)
    for c, e in sig.items():
        if e:
            L = L + lngamma1_series(c, hi).scale(e)
    return exp_series(L, hi)


# ----------------------------------------------------------------------------- Decimal constants
def _pi(prec):
    with localcontext() as ctx:
        ctx.prec = prec + 10

        def arctan_inv(x):
            x = Decimal(x)
            x2 = x * x
            term = 1 / x
            s = term
            n = 1
            eps = Decimal(10) ** -(prec + 8)
            while abs(term) > eps:
                term /= -x2
                n += 2
                s += term / n
            return s
        return 4 * (4 * arctan_inv(5) - arctan_inv(239))


def _euler_gamma(prec):
    # Brent-McMillan B1: gamma = A/B - ln n, A = sum (n^k/k!)^2 (H_k - ln n), B = sum (n^k/k!)^2
    with localcontext() as ctx:
        ctx.prec = prec + 20
        n = int(prec * math.log(10) / 4) + 5
        ln_n = Decimal(n).ln()
        a = -ln_n
        b = Decimal(1)
        A, B = a, b
        k = 1
        eps = Decimal(10) ** -(prec + 15)
        while True:
            b = b * n * n / (k * k)
            a = (a * n * n / k + b) / k
            A += a
            B += b
            if b < eps * B and abs(a) < eps * abs(A):
                break
            k += 1
        return A / B


def _zeta_odd(s, prec):
    # Borwein (1991) algorithm 2
    with localcontext() as ctx:
        ctx.prec = prec + 20
        n = int((prec + 10) / math.log10(3 + math.sqrt(8))) + 2
        d = []
        acc = Decimal(0)
        for i in range(n + 1):
            acc += Decimal(math.factorial(n + i - 1)) * Decimal(4) ** i / (Decimal(math.factorial(n - i)) * Decimal(math.factorial(2 * i)))
            d.append(n * acc)
        tot = Decimal(0)
        for k in range(n):
            tot += Decimal((-1) ** k) * (d[k] - d[n]) / Decimal(k + 1) ** s
        return -tot / (d[n] * (1 - Decimal(2) ** (1 - s)))


@lru_cache(None)
def constants(prec=70):
    pi = _pi(prec)
    with localcontext() as ctx:
        ctx.prec = prec + 10
        out = {"pi": +pi, "gE": +_euler_gamma(prec), "z2": pi * pi / 6}
        for s in (3, 5, 7, 9, 11, 13):
            out["z%d" % s] = +_zeta_odd(s, prec)
    return out


# published reference digits (OEIS A000796, A001620, A002117, A013663) for the self-test of the Decimal code
REFERENCE_DIGITS = {
    "pi": "3.14159265358979323846264338327950288419716939937510582097494459",
    "gE": "0.57721566490153286060651209008240243104215933593992359880576723",
    "z3": "1.20205690315959428539973816151144999076498629234049888179227155",
    "z5": "1.03692775514336992633136548645703416805708091950191281197419267",
}


class C:
    """complex number with Decimal parts"""
    __slots__ = ("re", "im")

    def __init__(self, re, im=Decimal(0)):
        self.re, self.im = Decimal(re), Decimal(im)

    def __add__(self, o):
        return C(self.re + o.re, self.im + o.im)

    def __sub__(self, o):
        return C(self.re - o.re, self.im - o.im)

    def __mul__(self, o):
        if isinstance(o, C):
            return C(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)
        return C(self.re * o, self.im * o)

    def __abs__(self):
        return (self.re * self.re + self.im * self.im).sqrt()


def parse_zpoly(s):
    """parse strings like '-1711/18 + 24*z4 + 152/3*z3 - 16*z2*z3' (z_even reduced to z2 powers)"""
    s = s.replace(" ", "").replace("-", "+-")
    out = ZPoly()
    for term in s.split("+"):
        if not term:
            continue
        sign = 1
        if term.startswith("-"):
            sign, term = -1, term[1:]
        val = ZPoly.const(sign)
        for f in term.split("*"):
            if f.startswith("z"):
                name, _, pw = f.partition("^")
                k = int(name[1:])
                val = val * _zpow(zeta_poly(k), int(pw or 1))
            elif f.startswith("gE"):
                _, _, pw = f.partition("^")
                val = val * ZPoly.sym("gE", int(pw or 1))
            else:
                val = val * Fr(f)
        out = out + val
    return out


def _zpow(p, n):
    out = ZPoly.const(1)
    for _ in range(n):
        out = out * p
    return out
