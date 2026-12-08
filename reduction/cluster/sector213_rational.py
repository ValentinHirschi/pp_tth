"""Univariate exact rational-function and truncated-Laurent utilities in eps."""

from fractions import Fraction as Q


# ---------------------------------------------------------------------------
# Polynomials: ascending lists of Fractions
# ---------------------------------------------------------------------------


def ptrim(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return p


def padd(a, b):
    n = max(len(a), len(b))
    return ptrim([(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)])


def pmul(a, b):
    if not a or not b:
        return []
    out = [Q(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] += x * y
    return ptrim(out)


def peval(p, x):
    v = Q(0)
    for c in reversed(p):
        v = v * x + c
    return v


# ---------------------------------------------------------------------------
# Thiele continued fractions
# ---------------------------------------------------------------------------


class Thiele:
    """Incremental Thiele interpolation of f(x) from exact samples."""

    def __init__(self):
        self.x = []
        self.a = []  # continued-fraction coefficients

    def value(self, x):
        if not self.a:
            return Q(0)
        v = self.a[-1]
        for k in range(len(self.a) - 2, -1, -1):
            if v == 0:
                raise ZeroDivisionError
            v = self.a[k] + (x - self.x[k]) / v
        return v

    def add(self, x, y):
        """Append a sample; return False if the current fraction is unchanged."""
        if self.a:
            try:
                if self.value(x) == y:
                    return False
            except ZeroDivisionError:
                pass
        # Inverse differences.
        r = y
        for k in range(len(self.a)):
            if r == self.a[k]:
                raise ArithmeticError("degenerate Thiele sample")
            r = (x - self.x[k]) / (r - self.a[k])
        self.x.append(x)
        self.a.append(r)
        return True

    def rational(self):
        """Return (numerator, denominator) polynomials, denominator monic-free."""
        num, den = [self.a[-1]], [Q(1)]
        for k in range(len(self.a) - 2, -1, -1):
            # a_k + (x - x_k)/(num/den) = (a_k num + (x-x_k) den)/num
            lin = [-self.x[k], Q(1)]
            num, den = padd(pmul([self.a[k]], num), pmul(lin, den)), num
        # Normalize: denominator constant-or-lowest coefficient to one.
        lead = next(c for c in den if c)
        return [c / lead for c in num], [c / lead for c in den]


def reconstruct(samples, extra=3):
    """Reconstruct a rational function from an ordered list of (x, y).

    The fraction must reproduce ``extra`` consecutive samples that were not
    used to build it.  Returns (num, den, points_used) or None.
    """
    t = Thiele()
    streak = 0
    for x, y in samples:
        if t.add(x, y):
            streak = 0
        else:
            streak += 1
            if streak >= extra:
                num, den = t.rational()
                return ptrim(num), ptrim(den), len(t.a)
    return None


# ---------------------------------------------------------------------------
# Truncated Laurent series with exact coefficients and tracked precision
# ---------------------------------------------------------------------------


class Laurent:
    """sum_{k=v}^{prec-1} c[k-v] eps^k, exact through eps^(prec-1)."""

    __slots__ = ("v", "c", "prec")
    CAP = 16  # global truncation: no result is tracked beyond eps^(CAP-1)

    def __init__(self, v, c, prec):
        prec = min(prec, Laurent.CAP)
        c = list(c)
        while c and c[0] == 0:
            c.pop(0)
            v += 1
        c = c[: max(0, prec - v)]
        while c and c[-1] == 0:
            c.pop()
        self.v, self.c, self.prec = (v if c else prec), c, prec

    @staticmethod
    def const(x, prec):
        return Laurent(0, [Q(x)], prec)

    def coeff(self, k):
        if k >= self.prec:
            raise ValueError(f"order {k} beyond tracked precision {self.prec}")
        i = k - self.v
        return self.c[i] if 0 <= i < len(self.c) else Q(0)

    def _lift(self, other):
        if isinstance(other, Laurent):
            return other
        return Laurent(0, [Q(other)], Laurent.CAP)

    def __add__(self, other):
        o = self._lift(other)
        prec = min(self.prec, o.prec)
        v = min(self.v, o.v)
        c = [self.coeff(k) + o.coeff(k) for k in range(v, prec)]
        return Laurent(v, c, prec)

    __radd__ = __add__

    def __neg__(self):
        return Laurent(self.v, [-x for x in self.c], self.prec)

    def __sub__(self, other):
        return self + (-self._lift(other))

    def __rsub__(self, other):
        return self._lift(other) + (-self)

    def __mul__(self, other):
        o = self._lift(other)
        v = self.v + o.v
        prec = min(self.prec + o.v, o.prec + self.v)
        if not self.c or not o.c:
            return Laurent(0, [], prec)
        n = prec - v
        c = [Q(0)] * max(n, 0)
        for i, x in enumerate(self.c):
            if i >= n:
                break
            for j, y in enumerate(o.c):
                if i + j >= n:
                    break
                c[i + j] += x * y
        return Laurent(v, c, prec)

    __rmul__ = __mul__

    def inverse(self):
        if not self.c:
            raise ZeroDivisionError("series is zero to tracked precision")
        n = self.prec - self.v  # relative precision
        inv0 = 1 / self.c[0]
        out = [inv0]
        for k in range(1, n):
            s = sum(self.c[j] * out[k - j] for j in range(1, min(k, len(self.c) - 1) + 1))
            out.append(-s * inv0)
        return Laurent(-self.v, out, -self.v + n)

    def __truediv__(self, other):
        return self * self._lift(other).inverse()

    def __rtruediv__(self, other):
        return self._lift(other) * self.inverse()

    def __repr__(self):
        return f"Laurent(v={self.v}, prec={self.prec}, c={[str(x) for x in self.c]})"


def rational_laurent(num, den, prec):
    """Laurent expansion of num(eps)/den(eps) exact through eps^(prec-1)."""
    num = [Q(x) for x in num]
    den = [Q(x) for x in den]
    if not any(num):
        return Laurent(0, [], prec)
    dv = next(i for i, x in enumerate(den) if x)
    nv = next(i for i, x in enumerate(num) if x)
    v = nv - dv
    n = max(prec - v, 0)
    d = den[dv:]
    m = num[nv:]
    out = []
    inv = 1 / d[0]
    for k in range(n):
        s = m[k] if k < len(m) else 0
        for j in range(1, min(k, len(d) - 1) + 1):
            s -= d[j] * out[k - j]
        out.append(s * inv)
    return Laurent(v, out, prec)
