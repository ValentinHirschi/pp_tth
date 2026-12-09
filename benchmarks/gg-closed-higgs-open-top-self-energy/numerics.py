"""Decimal complex numbers, Laurent series, constants and the one-loop open-top self-energy (standard library only).

Self-energy convention (Feynman gauge, HV, unit g_s, i M = sum of diagrams):
    -i Sigma(p) = (i / 16 pi^2) C_F sigma(p),   sigma = a(eps) pslash - b(eps) m,
    a = (D - 2) B1',  b = D B0,  D = 4 - 2 eps,
    B0 = Gamma(eps) [e^{gamma eps}] int_0^1 dx (Delta / mu^2)^{-eps},  B1' = same with (1 - x),
    Delta = x (m^2 - (1 - x) p^2 - i0).
The x integrals of log^j(Delta/mu^2) use tanh-sinh quadrature in Decimal arithmetic (split at the sign change of Delta
above threshold); two step sizes give the quadrature error estimate.
"""
from decimal import Decimal as Dm, getcontext, localcontext
from fractions import Fraction as Fr

PREC = 60
getcontext().prec = PREC


# ---------------------------------------------------------------- complex Decimal
class Cx:
    __slots__ = ("re", "im")

    def __init__(self, re=0, im=0):
        self.re = re if isinstance(re, Dm) else Dm(re)
        self.im = im if isinstance(im, Dm) else Dm(im)

    @staticmethod
    def of(x):
        if isinstance(x, Cx):
            return x
        if isinstance(x, (list, tuple)):
            return Cx(dec(x[0]), dec(x[1]))
        return Cx(dec(x), Dm(0))

    def __add__(self, o):
        o = Cx.of(o)
        return Cx(self.re + o.re, self.im + o.im)

    __radd__ = __add__

    def __sub__(self, o):
        o = Cx.of(o)
        return Cx(self.re - o.re, self.im - o.im)

    def __rsub__(self, o):
        return Cx.of(o) - self

    def __neg__(self):
        return Cx(-self.re, -self.im)

    def __mul__(self, o):
        if isinstance(o, (Dm, int)):
            return Cx(self.re * o, self.im * o)
        if isinstance(o, Fr):
            return Cx(self.re * o.numerator / o.denominator, self.im * o.numerator / o.denominator)
        o = Cx.of(o)
        return Cx(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)

    __rmul__ = __mul__

    def __truediv__(self, o):
        if isinstance(o, (Dm, int)):
            return Cx(self.re / o, self.im / o)
        o = Cx.of(o)
        n = o.re * o.re + o.im * o.im
        return Cx((self.re * o.re + self.im * o.im) / n, (self.im * o.re - self.re * o.im) / n)

    def conj(self):
        return Cx(self.re, -self.im)

    def __abs__(self):
        return (self.re * self.re + self.im * self.im).sqrt()

    def pair(self, digits=30):
        return [fmt(self.re, digits), fmt(self.im, digits)]


I = Cx(0, 1)
ZERO = Cx(0, 0)


def dec(x):
    if isinstance(x, Dm):
        return x
    if isinstance(x, Fr):
        return Dm(x.numerator) / Dm(x.denominator)
    return Dm(str(x))


def fmt(x, digits=25):
    if x == 0:
        return "0"
    return f"{x:.{digits - 1}E}"


def gauss_rat(z):
    """Gaussian rational (Fraction, Fraction) -> Cx."""
    return Cx(dec(z[0]), dec(z[1]))


# ---------------------------------------------------------------- series (dict order -> Cx or Decimal)
def smul(a, b, hi=8):
    out = {}
    for i, x in a.items():
        for j, y in b.items():
            if i + j <= hi:
                out[i + j] = out.get(i + j, 0) + x * y
    return out


def sadd(a, b, scale=1):
    out = dict(a)
    for k, v in b.items():
        out[k] = out.get(k, 0) + v * scale
    return out


def exp_series(c, n=8):
    """exp(c eps) Taylor coefficients 0..n (c Decimal)."""
    out, t = {}, Dm(1)
    for k in range(n + 1):
        out[k] = t
        t = t * c / (k + 1)
    return out


# ---------------------------------------------------------------- constants
def _pi():
    with localcontext() as ctx:
        ctx.prec = PREC + 10

        def atan_inv(x):
            x = Dm(x)
            s, t, n, x2, sign = Dm(0), 1 / x, 1, x * x, 1
            while True:
                term = t / n
                if abs(term) < Dm(10) ** (-(PREC + 8)):
                    break
                s += sign * term
                t /= x2
                n += 2
                sign = -sign
            return s
        return +(16 * atan_inv(5) - 4 * atan_inv(239))


PI = _pi()
# Euler-Mascheroni and zeta(3), 64 digits (checked below by independent series)
EULER = Dm("0.5772156649015328606065120900824024310421593359399235988057672348849")
ZETA3 = Dm("1.2020569031595942853997381615114499907649862923404988817922715553418")
ZETA2 = PI * PI / 6
ZETA4 = PI ** 4 / 90


def bernoulli(n):
    B = [Fr(0)] * (n + 1)
    B[0] = Fr(1)
    for m in range(1, n + 1):
        B[m] = -sum(Fr(_binom(m + 1, k)) * B[k] for k in range(m)) / (m + 1)
    return B


def _binom(n, k):
    r = 1
    for i in range(k):
        r = r * (n - i) // (i + 1)
    return r


def constant_checks():
    """gamma_E by Euler-Maclaurin on the harmonic sum, zeta(3) by Apery's series; returns absolute differences."""
    with localcontext() as ctx:
        ctx.prec = PREC + 10
        N = 1000
        B = bernoulli(40)
        H = sum(Dm(1) / k for k in range(1, N + 1))
        g = H - Dm(N).ln() - Dm(1) / (2 * N)
        for k in range(1, 20):
            g += dec(B[2 * k]) / (2 * k * Dm(N) ** (2 * k))
        z3, t = Dm(0), Dm(1)
        for k in range(1, 200):
            z3 += (-1) ** (k + 1) / (Dm(k) ** 3 * _binom(2 * k, k))
        z3 *= Dm(5) / 2
        return {"euler_gamma": abs(g - EULER), "zeta3": abs(z3 - ZETA3), "pi_vs_machin_digits": str(PI)[:20]}


def gamma1p_series(n=6, normalised=False):
    """Gamma(1 + eps) [x e^{gamma eps}] Taylor coefficients 0..n."""
    lg = {1: -EULER, 2: ZETA2 / 2, 3: -ZETA3 / 3, 4: ZETA4 / 4}
    if normalised:
        lg[1] = Dm(0)
    out = {0: Dm(1)}
    term = {0: Dm(1)}
    L = {k: v for k, v in lg.items() if k <= n}
    for m in range(1, n + 1):  # exp(L) = sum L^m / m!
        term = {k: v / m for k, v in smul(term, L, hi=n).items()}
        out = sadd(out, term)
    return {k: out.get(k, Dm(0)) for k in range(n + 1)}


# ---------------------------------------------------------------- tanh-sinh
_TS = {}


def ts_nodes(level):
    """Nodes (x, 1 - x, weight) on (0, 1), step h = 2^-level."""
    if level in _TS:
        return _TS[level]
    h = Dm(1) / (2 ** level)
    half_pi = PI / 2
    out = []
    k = 0
    tiny = Dm(10) ** (-(PREC + 15))
    while True:
        added = False
        for t in ((h * k,) if k == 0 else (h * k, -h * k)):
            et = t.exp()
            sh, ch = (et - 1 / et) / 2, (et + 1 / et) / 2
            u = half_pi * sh
            if u >= 0:
                e = (-2 * u).exp()
                x, omx = 1 / (1 + e), e / (1 + e)
                dxdu = 2 * e / (1 + e) ** 2
            else:
                e = (2 * u).exp()
                x, omx = e / (1 + e), 1 / (1 + e)
                dxdu = 2 * e / (1 + e) ** 2
            w = h * half_pi * ch * dxdu
            if w > tiny and x > 0 and omx > 0:
                out.append((x, omx, w))
                added = True
        if not added and k > 0:
            break
        k += 1
    _TS[level] = out
    return out


def integrate(f, a, b, level):
    """int_a^b f(x) dx with f(x, b - x relative pieces) via tanh-sinh mapped from (0, 1); f gets (x, x - a, b - x)."""
    L = b - a
    s = None
    for y, omy, w in ts_nodes(level):
        v = f(a + L * y, L * y, L * omy) * (w * L)
        s = v if s is None else s + v
    return s


# ---------------------------------------------------------------- self-energy
def se_series(p2, m2, mu2, normalised, kmax=2, level=6):
    """a_k, b_k (k = -1..kmax) of sigma = a pslash - b m; complex above threshold (-i0). Returns (a, b, err)."""
    p2, m2, mu2 = dec(p2), dec(m2), dec(mu2)
    jmax = kmax + 1
    lmu = mu2.ln()

    def powers(x, r):
        # log(Delta) with Delta = x r - i0, r = m2 - (1 - x) p2 supplied without cancellation
        if r > 0:
            L = Cx(x.ln() + r.ln() - lmu, 0)
        else:
            L = Cx(x.ln() + (-r).ln() - lmu, -PI)
        out, t = [], Cx(1, 0)
        for j in range(jmax + 1):
            out.append(t)
            t = t * L
        return out

    def ints(level):
        cuts = [Dm(0), Dm(1)]
        if p2 > m2:  # Delta changes sign at x = 1 - m2/p2
            cuts = [Dm(0), 1 - m2 / p2, Dm(1)]
        I0 = [ZERO] * (jmax + 1)
        I1 = [ZERO] * (jmax + 1)
        for seg, (a, b) in enumerate(zip(cuts, cuts[1:])):
            for y, omy, w in ts_nodes(level):
                x = a + (b - a) * y
                omx = 1 - x if b < 1 else (b - a) * omy  # 1 - x without cancellation near x = 1
                if len(cuts) == 2:
                    r = m2 - omx * p2
                elif seg == 0:   # x = c y, r = m2 - p2 + c y p2 = -c p2 (1 - y)
                    r = -(b - a) * p2 * omy
                else:            # x = c + (1 - c) y, r = m2 y
                    r = m2 * y
                ww = w * (b - a)
                p0 = powers(x, r)
                for j in range(jmax + 1):
                    I0[j] = I0[j] + p0[j] * ww
                    I1[j] = I1[j] + p0[j] * (omx * ww)
        return I0, I1

    def build(I0, I1):
        g = gamma1p_series(kmax + 2, normalised)
        G = {k - 1: g[k] for k in g}  # Gamma(eps) from eps^-1
        fact = 1
        ex0, ex1 = {}, {}
        for j in range(jmax + 1):
            if j:
                fact *= j
            ex0[j] = I0[j] * ((-1) ** j) / fact
            ex1[j] = I1[j] * ((-1) ** j) / fact
        B0 = {k: v for k, v in smul({k: Cx(v) for k, v in G.items()}, ex0, hi=kmax).items()}
        B1 = {k: v for k, v in smul({k: Cx(v) for k, v in G.items()}, ex1, hi=kmax).items()}
        a = {k: B1.get(k, ZERO) * 2 - B1.get(k - 1, ZERO) * 2 for k in range(-1, kmax + 1)}
        b = {k: B0.get(k, ZERO) * 4 - B0.get(k - 1, ZERO) * 2 for k in range(-1, kmax + 1)}
        return a, b
    a, b = build(*ints(level))
    a2, b2 = build(*ints(level - 1))
    err = {k: max(abs(a[k] - a2[k]), abs(b[k] - b2[k])) for k in a}
    return a, b, err


def se_closed_form(p2, m2, mu2, normalised):
    """eps^-1, eps^0 closed forms (B0(p^2; 0, m), A0, PV B1' = ((m^2 + p^2) B0 - A0) / (2 p^2)), spacelike/below threshold."""
    p2, m2, mu2 = dec(p2), dec(m2), dec(mu2)
    L = (m2 / mu2).ln()
    g = Dm(0) if normalised else EULER
    B0 = {-1: Dm(1), 0: -g + 2 - L + (m2 - p2) / p2 * ((m2 - p2) / m2).ln()}
    A0 = {-1: m2, 0: m2 * (-g + 1 - L)}
    B1 = {k: ((m2 + p2) * B0[k] - A0[k]) / (2 * p2) for k in (-1, 0)}
    return {-1: 2 * B1[-1], 0: 2 * B1[0] - 2 * B1[-1]}, {-1: 4 * B0[-1], 0: 4 * B0[0] - 2 * B0[-1]}
