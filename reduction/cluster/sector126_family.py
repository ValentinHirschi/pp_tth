"""[sector126 release copy of checks/native-campaign/s126-outer-next-xy/xy_family.py, unchanged logic.]

Outer one-loop X/Y families for native mask 222 (published T1 sector 126).

After the analytic inner triangle reduction every two-loop word becomes

    G(eps) * int d^Dl/(i pi^(D/2)) [cX(l) x^(-eps) + cY(l) y^(-eps)] / (l^2 d7 d8),

with x=-(l-p1)^2, y=-(l-P)^2 and G=Gamma(eps)Gamma(1-eps)^2/Gamma(2-2eps).
The coefficients are Laurent polynomials in x, y and Lin=x-y=s-2 l.p2.  The X
part is an ordinary one-loop integral over the five "lines"

    P1=l^2, P2=(l-P+ptbar)^2-1, P3=(l-pt)^2-1, F=x, Lin=s-2 l.p2,

with F raised to a power shifted by eps; Y uses F=y instead.  Both share a
fixed principal-value-free prescription on the linear line, which cancels in
the regular sum.  Every coefficient below is an element of an arbitrary field
(Fraction, mpmath, or the modular class Mod), so the same code serves exact
checks and multiprecision Laurent extraction.
"""

from collections import defaultdict
from fractions import Fraction as Q
from math import comb, factorial, prod

NV = 5  # P1, P2, P3, F, Lin


class Mod:
    """Element of Z/pZ with operator overloading; p is a class attribute."""

    __slots__ = ("v",)
    p = 2305843009213693951  # 2^61-1

    def __init__(self, v):
        if isinstance(v, Mod):
            self.v = v.v
        elif isinstance(v, Q):
            self.v = v.numerator % Mod.p * pow(v.denominator % Mod.p, -1, Mod.p) % Mod.p
        else:
            self.v = int(v) % Mod.p

    @staticmethod
    def _c(o):
        return o if isinstance(o, Mod) else Mod(o)

    def __add__(a, b):
        r = Mod.__new__(Mod)
        r.v = (a.v + Mod._c(b).v) % Mod.p
        return r

    __radd__ = __add__

    def __sub__(a, b):
        r = Mod.__new__(Mod)
        r.v = (a.v - Mod._c(b).v) % Mod.p
        return r

    def __rsub__(a, b):
        return Mod._c(b) - a

    def __neg__(a):
        r = Mod.__new__(Mod)
        r.v = -a.v % Mod.p
        return r

    def __mul__(a, b):
        r = Mod.__new__(Mod)
        r.v = a.v * Mod._c(b).v % Mod.p
        return r

    __rmul__ = __mul__

    def __truediv__(a, b):
        b = Mod._c(b)
        if not b.v:
            raise ZeroDivisionError("modular division by zero")
        r = Mod.__new__(Mod)
        r.v = a.v * pow(b.v, -1, Mod.p) % Mod.p
        return r

    def __rtruediv__(a, b):
        return Mod._c(b) / a

    def __pow__(a, n):
        if n < 0:
            return Mod(1) / Mod(pow(a.v, -n, Mod.p))
        r = Mod.__new__(Mod)
        r.v = pow(a.v, n, Mod.p)
        return r

    def __eq__(a, b):
        return a.v == Mod._c(b).v

    def __hash__(self):
        return hash(self.v)

    def __bool__(self):
        return self.v != 0

    def __repr__(self):
        return f"Mod({self.v})"


class Kinematics:
    """Scalar products of p1,p2,pt,ptbar at m_t^2=1 for the native chart (h,s,t13,t14,t23,t24)."""

    def __init__(self, chart, field):
        h, s, t13, t14, t23, t24 = map(Q, chart)
        self.chart = (h, s, t13, t14, t23, t24)
        self.q = {
            ("p1", "p1"): Q(0), ("p2", "p2"): Q(0), ("p1", "p2"): s / 2,
            ("p1", "pt"): (1 - t13) / 2, ("p1", "tb"): (1 - t14) / 2,
            ("p2", "pt"): (1 - t23) / 2, ("p2", "tb"): (1 - t24) / 2,
            ("pt", "pt"): Q(1), ("tb", "tb"): Q(1),
            ("pt", "tb"): (h + 2 - s - t13 - t14 - t23 - t24) / 2,
        }
        self.field = field
        self.s = field(s)

    def sp(self, a, b):
        return self.q[(a, b)] if (a, b) in self.q else self.q[(b, a)]


# ---------------------------------------------------------------------------
# Laurent polynomials in (P1,P2,P3,F,Lin): dict exponent tuple -> coefficient
# ---------------------------------------------------------------------------

def padd(p, q, c=1):
    out = dict(p)
    for k, v in q.items():
        w = out.get(k)
        w = v * c if w is None else w + v * c
        if w:
            out[k] = w
        else:
            out.pop(k, None)
    return out


def pmul(p, q):
    out = {}
    for a, x in p.items():
        for b, y in q.items():
            k = (a[0] + b[0], a[1] + b[1], a[2] + b[2], a[3] + b[3], a[4] + b[4])
            w = out.get(k)
            w = x * y if w is None else w + x * y
            if w:
                out[k] = w
            else:
                out.pop(k)
    return out


def pscale(p, c):
    return {k: v * c for k, v in p.items() if v * c} if c else {}


def mono(exps, c):
    return {tuple(exps): c}


def ppow(p, n, one):
    out = {(0,) * NV: one}
    for _ in range(n):
        out = pmul(out, p)
    return out


class Outer:
    """Linear forms of l^2 and l.E in the X or Y family, plus x, y, Z and the inner dot factors."""

    def __init__(self, kin, family):
        F = kin.field
        self.kin, self.family, self.F = kin, family, F
        one, half = F(1), F(Q(1, 2))
        e = [tuple(int(i == j) for j in range(NV)) for i in range(NV)]
        z = (0,) * NV
        s = F(kin.s if not isinstance(kin.s, Q) else kin.s)
        sq = kin.chart[1]
        P1 = mono(e[0], one)
        P2 = mono(e[1], one)
        P3 = mono(e[2], one)
        Fv = mono(e[3], one)
        Lv = mono(e[4], one)
        const = lambda c: {z: F(c)} if c else {}
        self.one = {z: one}
        self.l2 = P1
        self.lp2 = padd(const(sq / 2), Lv, -half)
        if family == "X":
            self.x, self.y = Fv, padd(Fv, Lv, -one)
            self.lp1 = pscale(padd(Fv, P1), half)
        else:
            self.y, self.x = Fv, padd(Fv, Lv)
            self.lp1 = pscale(padd(padd(Fv, P1), Lv), half)
        self.lpt = pscale(padd(P1, P3, -one), half)
        Ptb = kin.sp("p1", "tb") + kin.sp("p2", "tb")
        # P2 = l^2 - 2 l.P + 2 l.ptbar + s - 2 P.ptbar
        lP = padd(self.lp1, self.lp2)
        self.ltb = pscale(padd(padd(padd(P2, P1, -one), lP, F(2)), const(-sq + 2 * Ptb)), half)
        self.Z = self.lp2
        self.lin = Lv
        self.ldot = {"p1": self.lp1, "p2": self.lp2, "pt": self.lpt, "tb": self.ltb}

    def dot_factors(self):
        """The twelve FACTORS of reduce_s126_tensor_triangle in order, as polynomials."""
        k, F = self.kin, self.F
        c = lambda v: {(0,) * NV: F(v)} if v else {}
        out = []
        # L=l-p2: L.E ; p2.E ; r=l-P: r.E for E=p1,pt,ptbar
        for E in ("p1", "pt", "tb"):
            out.append(padd(self.ldot[E], c(k.sp("p2", E)), -F(1)))
        for E in ("p1", "pt", "tb"):
            out.append(c(k.sp("p2", E)))
        for E in ("p1", "pt", "tb"):
            out.append(padd(self.ldot[E], c(k.sp("p1", E) + k.sp("p2", E)), -F(1)))
        out += [c(k.sp("p1", "pt")), c(k.sp("p1", "tb")), c(k.sp("pt", "tb"))]
        return out


def power_ratio(q, n):
    if n >= 0:
        return prod((q + k for k in range(n)), start=q * 0 + 1)
    return 1 / prod((q - k for k in range(1, 1 - n)), start=q * 0 + 1)


def triangle_parts(a, b, c, e, outer):
    """Symbolic version of reduce_s126_tensor_triangle.scalar for the bubble attached to F.

    Returns the coefficient of B11(F) as a Laurent polynomial: for family X the
    x-coefficient ('left'), for family Y the y-coefficient ('right').
    """
    F = outer.F
    n = a + b + c
    norm = ((-1) ** n * power_ratio(e, n - 2) * power_ratio(1 - e, 1 - a - b)
            * power_ratio(1 - e, 1 - c)
            / (F(factorial(a - 1) * factorial(b - 1) * factorial(c - 1))
               * power_ratio(2 - 2 * e, 2 - n)))
    out = {}
    sign = 1 if outer.family == "X" else -1
    # In X: x=F, -y = -(F - Lin).  In Y: y=F, and the (-y)^(j-r) factor is (-F)^(j-r).
    minus_y = pscale(outer.y, F(-1))
    for s_ in range(b):
        j = a - 1 + s_
        for r in range(j + 1):
            z = r + 3 - n
            coef = F((-1) ** s_ * comb(b - 1, s_) * comb(j, r)) / (z - e) * norm * sign
            exps = [0] * NV
            exps[3] = z
            exps[4] = -(j + 1)
            term = pmul(mono(exps, coef), ppow(minus_y, j - r, F(1)))
            out = padd(out, term)
    return out


def kernel_poly(key, e, outer, cache):
    """kernel_value of reduce_s126_tensor_triangle as the coefficient of B11(F) (D dimensions)."""
    if key in cache:
        return cache[key]
    F = outer.F
    a, b, c, m, i, j = key
    d = m + i + j
    weight = F(Q(power_ratio(Q(a), i) * power_ratio(Q(c), j), 2 ** (m + d)))
    weight = weight / prod((3 - 2 * e + 2 * z for z in range(d)), start=F(1))
    tri = triangle_parts(a + i, b, c + j, e - d, outer)
    exps = [0] * NV
    exps[3] = d
    out = pmul(mono(exps, weight), tri)
    cache[key] = out
    return out


def word_integrand(word, row, table, e, outer, cache, dots):
    """X or Y integrand of one native S126 word: monomial exponents -> coefficient of B11(F)."""
    if [word[1], word[6], word[7]] != [1, 1, 1] or word[0] > 0 or word[10] > 0:
        raise ValueError(f"unexpected outer powers in {word}")
    F = outer.F
    kernels = table["kernel_order_a_b_c_metric_pairs_alphaA_alphaC"]
    acc = {}
    for k, factors, weight in table["entries_kernel_dot_factors_integer"][row]:
        term = pscale(kernel_poly(tuple(kernels[k]), e, outer, cache), F(weight))
        for f in factors:
            term = pmul(term, dots[f])
        acc = padd(acc, term)
    minus_y = pscale(outer.y, F(-1))
    acc = pmul(acc, ppow(minus_y, -word[0], F(1)))
    acc = pmul(acc, ppow(outer.Z, -word[10], F(1)))
    acc = pmul(acc, mono((-1, -1, -1, 0, 0), F(1)))
    return acc
