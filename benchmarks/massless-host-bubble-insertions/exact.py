"""Exact functions of eps (standard library only).

RF     rational function of eps: polynomial numerator (Fraction coefficients) over a product of linear factors
       (eps - rho)^m with rational roots rho.  Every denominator met in one-loop massless integrals is of this form
       (Gamma recursions, symmetric-integration factors 1/(D (D+2) ...), D = 4 - 2 eps).
Form   finite sum  sum_sig RF_sig(eps) * prod_c Gamma(1 + c eps)^{n_c}  (sig = sorted tuple of (c, n_c)).
       Gamma(n + c eps) with integer n is normalised to Gamma(1 + c eps) times a rational factor.
Laurent expansion of a Form: RF parts exactly (Fractions), Gamma(1 + c eps) through
       log Gamma(1 + x) = -gamma_E x + sum_{k>=2} zeta(k) (-x)^k / k  with constants computed in Decimal arithmetic.
Finite-eps evaluation (for comparisons with the numerical route): RF exactly, Gamma by math.lgamma / complex Lanczos.
"""
from fractions import Fraction as Fr
from decimal import Decimal, getcontext
import cmath
import math

# ============================================================================ polynomials in eps (dict deg -> Fr)


def p_add(a, b, c=1):
    out = dict(a)
    for k, v in b.items():
        out[k] = out.get(k, 0) + c * v
    return {k: v for k, v in out.items() if v != 0}


def p_mul(a, b):
    out = {}
    for i, x in a.items():
        for j, y in b.items():
            out[i + j] = out.get(i + j, 0) + x * y
    return {k: v for k, v in out.items() if v != 0}


def p_eval(a, x):
    return sum(v * x ** k for k, v in a.items())


def p_divlin(a, rho):
    """divide polynomial a by (eps - rho) (synthetic division); exact when a(rho) == 0"""
    if not a:
        return {}
    n = max(a)
    q = {}
    b = Fr(0)
    for k in range(n, 0, -1):
        b = Fr(a.get(k, 0)) + b * rho
        q[k - 1] = b
    return {k: v for k, v in q.items() if v != 0}


P_ONE = {0: Fr(1)}
P_EPS = {1: Fr(1)}
P_D = {0: Fr(4), 1: Fr(-2)}          # D = 4 - 2 eps


def p_const(c):
    c = Fr(c)
    return {0: c} if c else {}


def p_lin(a, b):
    """a + b eps"""
    return p_add(p_const(a), {1: Fr(b)} if b else {})


# ============================================================================ rational functions
class RF:
    __slots__ = ("num", "den")

    def __init__(self, num=None, den=None):
        self.num = dict(num) if num else {}
        self.den = dict(den) if den else {}
        self._reduce()

    def _reduce(self):
        if not self.num:
            self.den = {}
            return
        for rho in list(self.den):
            while self.den.get(rho, 0) > 0 and p_eval(self.num, rho) == 0:
                self.num = p_divlin(self.num, rho)
                self.den[rho] -= 1
                if self.den[rho] == 0:
                    del self.den[rho]

    @staticmethod
    def const(c):
        return RF(p_const(c))

    @staticmethod
    def poly(p):
        return RF(p)

    @staticmethod
    def inv_lin(a, b):
        """1/(a + b eps)"""
        a, b = Fr(a), Fr(b)
        if b == 0:
            if a == 0:
                raise ZeroDivisionError("1/0 in RF.inv_lin")
            return RF({0: 1 / a})
        rho = -a / b
        return RF({0: 1 / b}, {rho: 1})

    def is_zero(self):
        return not self.num

    def __mul__(self, o):
        if not isinstance(o, RF):
            return RF({k: v * Fr(o) for k, v in self.num.items()}, self.den)
        den = dict(self.den)
        for r, m in o.den.items():
            den[r] = den.get(r, 0) + m
        return RF(p_mul(self.num, o.num), den)

    __rmul__ = __mul__

    def __add__(self, o):
        if o.is_zero():
            return self
        if self.is_zero():
            return o
        den = {}
        for r in set(self.den) | set(o.den):
            den[r] = max(self.den.get(r, 0), o.den.get(r, 0))
        a = dict(self.num)
        for r, m in den.items():
            for _ in range(m - self.den.get(r, 0)):
                a = p_mul(a, {0: -r, 1: Fr(1)})
        b = dict(o.num)
        for r, m in den.items():
            for _ in range(m - o.den.get(r, 0)):
                b = p_mul(b, {0: -r, 1: Fr(1)})
        return RF(p_add(a, b), den)

    def __neg__(self):
        return self * -1

    def __sub__(self, o):
        return self + (-o)

    def __call__(self, x):
        """evaluate at x (Fraction, float or complex)"""
        v = p_eval(self.num, x)
        for r, m in self.den.items():
            v = v / (x - r) ** m
        return v

    def laurent(self, nmax):
        """exact Laurent coefficients {order: Fr} for orders <= nmax"""
        low = -self.den.get(Fr(0), 0)
        depth = nmax - low
        series = {k: v for k, v in self.num.items() if k <= depth}
        for r, m in self.den.items():
            if r == 0:
                continue
            inv = {n: -(Fr(1) / r) ** (n + 1) for n in range(0, depth + 1)}     # 1/(eps - r)
            for _ in range(m):
                series = {k: v for k, v in p_mul(series, inv).items() if k <= depth}
        return {k + low: v for k, v in series.items() if v != 0}

    def key(self):
        return (tuple(sorted(self.num.items())), tuple(sorted(self.den.items())))

    def to_json(self):
        return {"num": {str(k): str(v) for k, v in sorted(self.num.items())},
                "den": {str(k): m for k, m in sorted(self.den.items())}}

    @staticmethod
    def from_json(d):
        return RF({int(k): Fr(v) for k, v in d["num"].items()}, {Fr(k): m for k, m in d["den"].items()})


# ============================================================================ Gamma products
def gamma_norm(n, c, inverse=False):
    """Gamma(n + c eps) = RF * Gamma(1 + c eps)  ->  (RF, sig);  inverse=True returns the RF of 1/Gamma(n + c eps)"""
    n, c = int(n), Fr(c)
    if c == 0:
        if n <= 0:
            raise ZeroDivisionError("Gamma at a non-positive integer")
        f = Fr(math.factorial(n - 1))
        return RF.const(1 / f if inverse else f), ()
    rf = RF.const(1)
    if n >= 1:
        for j in range(1, n):
            rf = rf * (RF.inv_lin(j, c) if inverse else RF(p_lin(j, c)))
    else:
        for j in range(n, 1):          # Gamma(1+x) = x (x-1) ... (x+n) Gamma(x+n),  x = c eps
            rf = rf * (RF(p_lin(j, c)) if inverse else RF.inv_lin(j, c))
    return rf, ((c, 1),)


def sig_mul(a, b):
    d = dict(a)
    for c, n in b:
        d[c] = d.get(c, 0) + n
    return tuple(sorted((c, n) for c, n in d.items() if n != 0))


def sig_inv(a):
    return tuple((c, -n) for c, n in a)


class Form:
    """sum_sig RF_sig * Gamma-signature"""
    __slots__ = ("t",)

    def __init__(self, t=None):
        self.t = {k: v for k, v in (t or {}).items() if not v.is_zero()}

    @staticmethod
    def rf(rf, sig=()):
        return Form({sig: rf})

    @staticmethod
    def const(c):
        return Form({(): RF.const(c)})

    @staticmethod
    def gamma(n, c, power=1):
        """Gamma(n + c eps)^power, power = +1 or -1"""
        rf, s = gamma_norm(n, c, inverse=(power == -1))
        return Form({s if power == 1 else sig_inv(s): rf})

    def is_zero(self):
        return not self.t

    def __add__(self, o):
        t = dict(self.t)
        for k, v in o.t.items():
            t[k] = t[k] + v if k in t else v
        return Form(t)

    def __mul__(self, o):
        if not isinstance(o, Form):
            return Form({k: v * o for k, v in self.t.items()})
        t = {}
        for k1, v1 in self.t.items():
            for k2, v2 in o.t.items():
                k = sig_mul(k1, k2)
                v = v1 * v2
                t[k] = t[k] + v if k in t else v
        return Form(t)

    __rmul__ = __mul__

    def __neg__(self):
        return self * Fr(-1)

    def to_json(self):
        return [{"gamma": [[str(c), n] for c, n in k], "rf": v.to_json()} for k, v in sorted(self.t.items(), key=lambda kv: str(kv[0]))]

    @staticmethod
    def from_json(L):
        return Form({tuple((Fr(c), n) for c, n in e["gamma"]): RF.from_json(e["rf"]) for e in L})

    def __call__(self, x):
        """value at finite (real or complex) eps"""
        tot = 0
        for sig, rf in self.t.items():
            g = 1
            for c, n in sig:
                g *= cgamma(1 + complex(c) * x) ** n
            tot += complex(rf(x)) * g
        return tot

    def laurent(self, nmax, prec=50):
        """Laurent coefficients as Decimal pairs? -> real Decimal list {order: Decimal}"""
        out = {}
        for sig, rf in self.t.items():
            r = rf.laurent(nmax + 12)
            low = min(r) if r else 0
            g = gamma_series(sig, nmax - low + 1, prec)
            for i, a in r.items():
                for j, b in g.items():
                    o = i + j
                    if o <= nmax:
                        out[o] = out.get(o, Decimal(0)) + Decimal(a.numerator) / Decimal(a.denominator) * b
        return out


# ============================================================================ constants (Decimal)
def _pi(prec):
    getcontext().prec = prec + 10
    # Machin
    def arctan_inv(x):
        x = Decimal(x)
        s, term, n, x2 = Decimal(0), 1 / x, 1, x * x
        while True:
            t = term / n
            if t == 0 or abs(t) < Decimal(10) ** (-(prec + 8)):
                break
            s += t if (n // 2) % 2 == 0 else -t
            term /= x2
            n += 2
        return s
    return 4 * (4 * arctan_inv(5) - arctan_inv(239))


def _zeta(s, prec):
    """Borwein's algorithm for eta(s), zeta = eta/(1 - 2^(1-s))"""
    getcontext().prec = prec + 10
    n = int(prec * 1.4) + 10
    # standard form: d_k = n sum_{i=0}^k (n+i-1)! 4^i / ((n-i)! (2i)!)
    d = []
    acc = Decimal(0)
    for i in range(n + 1):
        acc += Decimal(n) * Decimal(math.factorial(n + i - 1)) * Decimal(4) ** i / (Decimal(math.factorial(n - i)) * Decimal(math.factorial(2 * i)))
        d.append(acc)
    tot = Decimal(0)
    for k in range(n):
        tot += Decimal((-1) ** k) * (d[k] - d[n]) / Decimal(k + 1) ** s
    eta = -tot / d[n]
    return eta / (1 - Decimal(2) ** (1 - s))


def _euler_gamma(prec):
    """Brent-McMillan B1"""
    getcontext().prec = prec + 20
    N = int(prec * 0.6) + 10
    logN = Decimal(N).ln()
    A = -logN
    B = Decimal(1)
    U, V = A, B
    k = 1
    while True:
        B = B * Decimal(N) * Decimal(N) / (Decimal(k) * Decimal(k))
        A = (A * Decimal(N) * Decimal(N) / Decimal(k) + B) / Decimal(k)
        U += A
        V += B
        if k > 4 * N and abs(A) < Decimal(10) ** (-(prec + 15)) * abs(U):
            break
        k += 1
    return U / V


_CONST = {}


def constants(prec=50):
    if prec not in _CONST:
        pi = _pi(prec)
        z = {k: _zeta(k, prec) for k in range(2, 14)}
        _CONST[prec] = {"pi": pi, "gamma": _euler_gamma(prec), "zeta": z}
    return _CONST[prec]


def series_exp(a, n):
    """exp of a power series a (dict k>=1 -> Decimal) through order n"""
    out = {0: Decimal(1)}
    term = {0: Decimal(1)}
    for m in range(1, n + 1):
        new = {}
        for i, x in term.items():
            for j, y in a.items():
                if i + j <= n:
                    new[i + j] = new.get(i + j, Decimal(0)) + x * y
        term = {k: v / m for k, v in new.items()}
        if not term:
            break
        for k, v in term.items():
            out[k] = out.get(k, Decimal(0)) + v
    return out


def gamma_series(sig, n, prec=50):
    """prod Gamma(1 + c eps)^p  as {order: Decimal} through order n"""
    C = constants(prec)
    getcontext().prec = prec + 10
    lg = {}
    for c, p in sig:
        cd = Decimal(c.numerator) / Decimal(c.denominator)
        lg[1] = lg.get(1, Decimal(0)) - C["gamma"] * cd * p
        for k in range(2, n + 1):
            lg[k] = lg.get(k, Decimal(0)) + C["zeta"][k] * (-cd) ** k / k * p
    return series_exp({k: v for k, v in lg.items() if k <= n}, n)


# ============================================================================ complex Gamma (Lanczos, g=7, n=9)
_LG = [0.99999999999980993, 676.5203681218851, -1259.1392167224028, 771.32342877765313, -176.61502916214059,
       12.507343278686905, -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7]


def cgamma(z):
    z = complex(z)
    if z.real < 0.5:
        return cmath.pi / (cmath.sin(cmath.pi * z) * cgamma(1 - z))
    z -= 1
    x = _LG[0]
    for i in range(1, 9):
        x += _LG[i] / (z + i)
    t = z + 7.5
    return cmath.sqrt(2 * cmath.pi) * t ** (z + 0.5) * cmath.exp(-t) * x
