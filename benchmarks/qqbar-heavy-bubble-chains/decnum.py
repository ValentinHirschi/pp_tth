"""Standard-library (decimal) numerics for the top-bubble chains: constants, complex numbers, truncated Laurent
series, and the closed top and light vacuum polarisations pi_t(s), pi_l(s) in the raw measure.

Nothing here comes from mpmath, numpy or the producer's code.  Conventions (per closed flavour, T_F = 1/2):

    i Pi^{mu nu}(q) = i (q^2 g^{mu nu} - q^mu q^nu) pi(q^2),   q = p1 + p2,  s = q^2 > 4 m_t^2,
    raw measure per loop: (mu^2)^eps / (16 pi^2) * d^Dk / (i pi^{D/2}),  D = 4 - 2 eps,

    pi_t = -8 T_F/(16 pi^2) Gamma(eps) (mu^2)^eps  int_0^1 dx x(1-x) (m_t^2 - x(1-x) s - i0)^(-eps)
    pi_l = -8 T_F/(16 pi^2) Gamma(eps) (mu^2)^eps  Gamma(2-eps)^2/Gamma(4-2eps) (-s - i0)^(-eps)

pi_t is expanded under the integral: (d - i0)^(-eps) = sum_n (-eps)^n/n! log^n(d - i0), and the moments
I_n = int_0^1 x(1-x) log^n(d - i0) dx are integrated by tanh-sinh quadrature on [0, x_-] and [x_-, 1/2]
(x_pm = (1 -+ beta)/2, beta = sqrt(1 - 4 m^2/s)), with d written as s*delta*(beta +- delta) in the distance
delta to the threshold so that no cancellation occurs near it.  Gamma(1+eps) uses log Gamma(1+z) =
-gamma_E z + sum_k (-1)^k zeta(k) z^k/k with zeta(k) from Borwein's alternating series; pi by Machin's formula
and gamma_E by the Brent-McMillan algorithm, all at the working precision.
"""
from decimal import Decimal, getcontext, localcontext

PREC = 60
getcontext().prec = PREC
D0, D1, D2 = Decimal(0), Decimal(1), Decimal(2)


# ----------------------------------------------------------------------------------------------- constants
def _atan_inv(n):
    """atan(1/n) for integer n > 1."""
    x = D1 / n
    x2 = x * x
    term, s, k = x, x, 1
    eps = Decimal(10) ** (-(getcontext().prec + 5))
    while abs(term) > eps:
        term *= -x2
        k += 2
        s += term / k
    return s


def compute_pi():
    with localcontext() as c:
        c.prec = PREC + 10
        p = 16 * _atan_inv(5) - 4 * _atan_inv(239)
    return +p


def compute_euler_gamma():
    """Brent-McMillan: gamma = A/B - ln n, A = sum (n^k/k!)^2 (H_k - ln n), B = sum (n^k/k!)^2; error ~ exp(-4n)."""
    n = 48
    with localcontext() as c:
        c.prec = PREC + 50
        ln_n = Decimal(n).ln()
        a = -ln_n
        b = D1
        A, B = a, b
        u = D1
        k = 0
        eps = Decimal(10) ** (-(PREC + 45))
        while True:
            k += 1
            u = u * n * n / (k * k)
            a = a + D1 / k          # running H_k - ln n
            tA, tB = u * a, u
            A += tA
            B += tB
            if k > 2 * n and abs(tB) < eps * B:
                break
        g = A / B
    return +g


def compute_zeta(s):
    """zeta(s), s >= 2 integer, via Borwein's algorithm for eta(s) (error < 3/(3+sqrt 8)^n)."""
    n = 110
    with localcontext() as c:
        c.prec = PREC + 20
        d = []
        acc = D0
        # d_k = n sum_{i=0}^k (n+i-1)! 4^i / ((n-i)! (2i)!)
        fact = [D1]
        for i in range(1, 2 * n + 1):
            fact.append(fact[-1] * i)
        for k in range(n + 1):
            acc += fact[n + k - 1] * Decimal(4) ** k / (fact[n - k] * fact[2 * k])
            d.append(n * acc)
        dn = d[n]
        eta = D0
        for k in range(n):
            eta += (-1) ** k * (d[k] - dn) / Decimal(k + 1) ** s
        eta = -eta / dn
        z = eta / (1 - D2 ** (1 - s))
    return +z


PI = compute_pi()
GAMMA_E = compute_euler_gamma()
ZETA = {k: compute_zeta(k) for k in range(2, 12)}


# ----------------------------------------------------------------------------------------------- complex
class C:
    __slots__ = ("re", "im")

    def __init__(self, re=D0, im=D0):
        self.re = re if isinstance(re, Decimal) else Decimal(re)
        self.im = im if isinstance(im, Decimal) else Decimal(im)

    @staticmethod
    def of(z):
        """exact conversion of a binary64 pair / complex / Decimal"""
        if isinstance(z, C):
            return z
        if isinstance(z, (list, tuple)):
            return C(Decimal(z[0]), Decimal(z[1]))
        if isinstance(z, complex):
            return C(Decimal(z.real), Decimal(z.imag))
        return C(Decimal(z), D0)

    def __add__(self, o):
        o = C.of(o)
        return C(self.re + o.re, self.im + o.im)

    __radd__ = __add__

    def __sub__(self, o):
        o = C.of(o)
        return C(self.re - o.re, self.im - o.im)

    def __rsub__(self, o):
        return C.of(o) - self

    def __neg__(self):
        return C(-self.re, -self.im)

    def __mul__(self, o):
        if isinstance(o, (Decimal, int)):
            return C(self.re * o, self.im * o)
        o = C.of(o)
        return C(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)

    __rmul__ = __mul__

    def __truediv__(self, o):
        if isinstance(o, (Decimal, int)):
            return C(self.re / o, self.im / o)
        o = C.of(o)
        den = o.re * o.re + o.im * o.im
        return C((self.re * o.re + self.im * o.im) / den, (self.im * o.re - self.re * o.im) / den)

    def abs(self):
        return (self.re * self.re + self.im * self.im).sqrt()

    def conj(self):
        return C(self.re, -self.im)

    def pair(self):
        return [float(self.re), float(self.im)]

    def __repr__(self):
        return "C(%s, %s)" % (self.re, self.im)


ZERO = C()
ONE = C(D1)


# ----------------------------------------------------------------------------------------------- series
# A series is a dict {order: C}.  Products are truncated to [lo, hi].
def smul(a, b, lo, hi):
    out = {}
    for o in range(lo, hi + 1):
        acc = C()
        for i, x in a.items():
            j = o - i
            if j in b:
                acc = acc + x * b[j]
        out[o] = acc
    return out


def sexp(f, n):
    """exp of a Taylor series f (f[0] may be non-zero only if real and handled by caller: here f[0] must be 0)"""
    assert f.get(0, ZERO).re == 0 and f.get(0, ZERO).im == 0
    E = {0: ONE}
    for k in range(1, n + 1):
        acc = C()
        for j in range(1, k + 1):
            if j in f:
                acc = acc + f[j] * E[k - j] * j
        E[k] = acc / k
    return E


def sdiv(a, b, n):
    """Taylor-series quotient a/b through order n (b[0] != 0)."""
    q = {}
    for k in range(n + 1):
        acc = a.get(k, ZERO)
        for j in range(1, k + 1):
            if j in b:
                acc = acc - b[j] * q[k - j]
        q[k] = acc / b[0]
    return q


def log_gamma_1p(a, n):
    """Taylor series of log Gamma(1 + a eps) through eps^n (a: Decimal)."""
    out = {0: ZERO, 1: C(-GAMMA_E * a)}
    for k in range(2, n + 1):
        out[k] = C((-1) ** k * ZETA[k] * a ** k / k)
    return out


def log_1m(a, n):
    """Taylor series of log(1 - a eps)."""
    out = {0: ZERO}
    for k in range(1, n + 1):
        out[k] = C(-(a ** k) / k)
    return out


def sadd(*ss):
    out = {}
    for s in ss:
        for k, v in s.items():
            out[k] = out.get(k, ZERO) + v
    return out


def sscale(s, c):
    return {k: v * c for k, v in s.items()}


def exp_measure_factor(n, sign=1):
    """Taylor series of exp(2 gamma_E eps) (two loops), the raw -> exp conversion."""
    g = 2 * GAMMA_E * sign
    out, t = {}, D1
    for k in range(n + 1):
        out[k] = C(t)
        t = t * g / (k + 1)
    return out


def scale_factor(L, n):
    """Taylor series of exp(L eps) for a real Decimal L."""
    out, t = {}, D1
    for k in range(n + 1):
        out[k] = C(t)
        t = t * L / (k + 1)
    return out


# ----------------------------------------------------------------------------------------------- moments
def _tanh_sinh_nodes(h, tmax):
    """nodes on [0, 1]: (distance to 0, distance to 1, weight) with full relative accuracy at both ends."""
    nodes = []
    k = 0
    half_pi = PI / 2
    while True:
        t = h * k
        if t > tmax:
            break
        et = t.exp()
        sh = (et - 1 / et) / 2
        ch = (et + 1 / et) / 2
        u = half_pi * sh
        E = u.exp()
        E2 = E * E
        cu = E + 1 / E
        w = h * PI * ch / (cu * cu)   # = h (pi/2) cosh t / (2 cosh^2 u) ... on [0, 1]
        dl = 1 / (1 + E2)              # distance to 0 for +t
        dr = E2 / (1 + E2)             # distance to 1 for +t (=1 - dl)
        if k == 0:
            nodes.append((dl, dr, w))
        else:
            nodes.append((dl, dr, w))
            nodes.append((dr, dl, w))   # mirror -t
        k += 1
    return nodes


def moments(s, m2, nmax, h=Decimal(1) / 64, tmax=Decimal("4.6"), i0_sign=-1):
    """I_n = int_0^1 x(1-x) log^n(m^2 - x(1-x) s + i0_sign*i0) dx, n = 0..nmax, for s > 4 m^2.
    i0_sign = -1 is the Feynman prescription (s + i0); +1 is the wrong sheet (negative control)."""
    s, m2 = Decimal(s), Decimal(m2)
    assert s > 4 * m2
    beta = (1 - 4 * m2 / s).sqrt()
    xm = (1 - beta) / 2
    half = D1 / 2
    nodes = _tanh_sinh_nodes(h, tmax)
    out = [C() for _ in range(nmax + 1)]
    ipi = C(D0, i0_sign * PI)
    for (a, b, sign) in ((D0, xm, +1), (xm, half, -1)):
        width = b - a
        for (dl, dr, w) in nodes:
            da, db = width * dl, width * dr     # distances to a and to b
            if sign > 0:            # [0, x_-]: d = s (x_- - x)(x_+ - x) > 0
                x = a + da if da < db else b - db
                d = s * db * (beta + db)
                L = C(d.ln())
            else:                   # [x_-, 1/2]: d = -s (x - x_-)(x_+ - x) < 0 -> log|d| -+ i pi
                x = a + da if da < db else b - db
                d = s * da * (beta - da)
                if d <= 0:
                    continue
                L = C(d.ln()) + ipi
            f = x * (1 - x) * w * width
            p = ONE
            for n in range(nmax + 1):
                out[n] = out[n] + p * f
                p = p * L
    return [2 * v for v in out]   # symmetric about x = 1/2


# ----------------------------------------------------------------------------------------------- polarisations
TF = Decimal(1) / 2


def pi_top(s, m2, mu2, hi=5, loop_sign=1, i0_sign=-1, h=Decimal(1) / 64, mom=None):
    """Laurent coefficients {-1..hi} of pi_t (raw measure)."""
    n = hi + 2
    I = mom if mom is not None else moments(s, m2, n, h=h, i0_sign=i0_sign)
    fact = D1
    c = {}
    for k in range(n + 1):
        if k:
            fact *= k
        c[k] = I[k] * (Decimal((-1) ** k) / fact)
    g = sexp(log_gamma_1p(D1, n), n)                               # Gamma(1+eps)
    mu = scale_factor(Decimal(mu2).ln(), n)                         # (mu^2)^eps
    reg = smul(smul(g, mu, 0, n), c, 0, n)                          # eps * pi_t / pref
    pref = -8 * TF / (16 * PI * PI) * loop_sign
    return {k - 1: reg[k] * pref for k in range(0, hi + 2)}


def pi_light(s, mu2, hi=5, i0_sign=-1):
    """Laurent coefficients {-1..hi} of pi_l (massless, raw measure)."""
    n = hi + 2
    s = Decimal(s)
    lg = sadd(log_gamma_1p(D1, n),                      # Gamma(1+eps)
              sscale(log_1m(D1, n), D2),                # Gamma(2-eps)^2 = (1-eps)^2 Gamma(1-eps)^2
              sscale(log_gamma_1p(-D1, n), D2),
              sscale(log_1m(Decimal(2) / 3, n), -1),    # 1/Gamma(4-2eps) = 1/[6 (1-2eps/3)(1-eps)(1-2eps) Gamma(1-2eps)]
              sscale(log_1m(D1, n), -1),
              sscale(log_1m(D2, n), -1),
              sscale(log_gamma_1p(-D2, n), -1))
    lg = sadd(lg, {1: C(Decimal(mu2).ln() - s.ln(), -i0_sign * PI)})   # (mu^2/(-s - i0))^eps = exp(eps (ln mu2 - ln s + i pi))
    reg = sexp(lg, n)
    pref = -8 * TF / (16 * PI * PI) / 6
    return {k - 1: reg[k] * pref for k in range(0, hi + 2)}


def ratio(pt, pl, hi=6):
    """R = pi_t / pi_l as a Taylor series 0..hi (both start at eps^-1)."""
    a = {k + 1: v for k, v in pt.items()}
    b = {k + 1: v for k, v in pl.items()}
    n = min(hi, max(a), max(b))
    return sdiv(a, b, n)
