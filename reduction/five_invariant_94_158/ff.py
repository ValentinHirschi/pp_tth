"""Finite-field univariate tools on plain ints (fast): Newton interpolation, rational
reconstruction by the extended Euclidean algorithm, evaluation, products, and
rational-number reconstruction (Wang) + CRT for lifting to Q.

Polynomials are lists of ints mod p, ascending.
"""

from math import isqrt


def trim(a):
    while a and a[-1] == 0:
        a.pop()
    return a


def pev(c, x, p):
    v = 0
    for a in reversed(c):
        v = (v * x + a) % p
    return v


def pmul(a, b, p):
    if not a or not b:
        return []
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] += x * y
    return trim([v % p for v in out])


def psub(a, b, p):
    n = max(len(a), len(b))
    return trim([((a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0)) % p for i in range(n)])


def pdivmod(a, b, p):
    a = list(a)
    b = trim(list(b))
    if not b:
        raise ZeroDivisionError
    inv = pow(b[-1], -1, p)
    q = [0] * max(0, len(a) - len(b) + 1)
    while len(a) >= len(b) and a:
        c = a[-1] * inv % p
        k = len(a) - len(b)
        q[k] = c
        for i, y in enumerate(b):
            a[k + i] = (a[k + i] - c * y) % p
        trim(a)
    return trim(q), a


def newton(xs, ys, p):
    """Interpolating polynomial (ascending coefficients) through (xs, ys)."""
    n = len(xs)
    dd = list(ys)
    coef = [dd[0] % p]
    for k in range(1, n):
        dd = [(dd[i + 1] - dd[i]) * pow(xs[i + k] - xs[i], -1, p) % p for i in range(n - k)]
        coef.append(dd[0])
    poly = [0] * n
    basis = [1]
    for k in range(n):
        for i, c in enumerate(basis):
            poly[i] = (poly[i] + coef[k] * c) % p
        nb = [0] * (len(basis) + 1)
        for i, c in enumerate(basis):
            nb[i] = (nb[i] - xs[k] * c) % p
            nb[i + 1] = (nb[i + 1] + c) % p
        basis = nb
    return trim(poly)


def from_roots(xs, p):
    poly = [1]
    for x in xs:
        nb = [0] * (len(poly) + 1)
        for i, c in enumerate(poly):
            nb[i] = (nb[i] - x * c) % p
            nb[i + 1] = (nb[i + 1] + c) % p
        poly = nb
    return poly


def ratrec(xs, ys, p, check=3):
    """Rational function N/D (D monic-normalised to D(0)=1 if possible, else leading 1)
    through n-check points by EEA, verified on the last `check` points.  Returns
    (N, D) or None.  Tries every degree split consistent with n-check points and returns
    the one of minimal total degree that verifies."""
    n = len(xs) - check
    fx, fy = xs[:n], ys[:n]
    f = newton(fx, fy, p)
    m = from_roots(fx, p)
    # EEA on (m, f): r_i = s_i m + t_i f ; candidate N=r_i, D=t_i with deg r_i + deg t_i < n
    r0, r1 = m, f
    t0, t1 = [], [1]
    while r1:
        if len(r1) - 1 + len(t1) - 1 < n:
            N, D = r1, t1
            if all((dv := pev(D, x, p)) and pev(N, x, p) == y * dv % p for x, y in zip(xs[n:], ys[n:])):
                d0 = D[0] if D[0] else D[-1]
                inv = pow(d0, -1, p)
                return trim([c * inv % p for c in N]), trim([c * inv % p for c in D])
        q, r = pdivmod(r0, r1, p)
        r0, r1 = r1, r
        t0, t1 = t1, psub(t0, pmul(q, t1, p), p)
    return None


# ---------------------------------------------------------------- Q lifting
def ratnum(a, p):
    """Wang rational reconstruction of a mod p -> Fraction or None."""
    from fractions import Fraction

    a %= p
    bound = isqrt(p // 2)
    r0, r1, s0, s1 = p, a, 0, 1
    while r1 > bound:
        q = r0 // r1
        r0, r1 = r1, r0 - q * r1
        s0, s1 = s1, s0 - q * s1
    if s1 == 0 or abs(s1) > bound:
        return None
    from math import gcd

    if gcd(r1, abs(s1)) != 1:
        return None
    return Fraction(r1, s1) if s1 > 0 else Fraction(-r1, -s1)


def crt(residues, primes):
    """Combine residues -> (value mod prod, prod)."""
    x, m = 0, 1
    for r, p in zip(residues, primes):
        t = (r - x) * pow(m, -1, p) % p
        x, m = x + m * t, m * p
    return x % m, m
