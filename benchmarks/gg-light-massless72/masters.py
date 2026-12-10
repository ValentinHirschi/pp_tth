"""Massless two-loop masters of GG-NL1-MASSLESS72 in closed form (standard library only).

Every master of the package is a two-loop integral with p1^2 = p2^2 = 0 and one scale s = (p1 + p2)^2 whose loop
momenta can be chosen so that one loop is a massless bubble. Integrating the bubble gives a propagator raised to a
non-integer power, and the remaining one-loop integral is a bubble or a triangle with two light-like legs:

  bubble    int d^Dk/(i pi^{D/2}) (-k^2)^{-a} (-(k+Q)^2)^{-b}
              = Gamma(a+b-D/2) Gamma(D/2-a) Gamma(D/2-b) / (Gamma(a) Gamma(b) Gamma(D-a-b)) (-Q^2)^{D/2-a-b}
  triangle  props k (a1), k+p1 (a2), k+p1+p2 (a3), p1^2 = p2^2 = 0, a = a1+a2+a3:
              = Gamma(a-D/2) Gamma(D/2-a1-a2) Gamma(D/2-a2-a3) / (Gamma(a1) Gamma(a3) Gamma(D-a)) (-s)^{D/2-a}

E(eps) below is the Euclidean value at -s = 1 (all (-Q^2)^x = 1), D = 4 - 2 eps. Exponents are pairs (n, m) = n + m eps.
The time-like value used by the producer is exp(2 pi i eps) E(eps) (sheet (-s - i0)^{-2 eps}, s > 0); verify.py checks that
this convention reproduces the producer's stored form factors.
"""
from fractions import Fraction as Fr
import itertools

import decnum as N
from decnum import Ser

HI = 10  # truncation order of master series in eps (masters start at eps^-2)


def _gamma1(m, hi):
    """Gamma(1 + m eps) as a real Ser (Decimal coefficients wrapped in C) to order hi:
    log Gamma(1+x) = -gamma_E x + sum_{k>=2} (-1)^k zeta(k) x^k / k"""
    lg = {1: -N.euler_gamma() * N.dec(m)}
    for k in range(2, hi + 1):
        lg[k] = (-1) ** k * N.zeta(k) / k * N.dec(m) ** k
    e = [N.D1] + [N.D0] * hi
    for k in range(1, hi + 1):
        e[k] = sum(j * lg[j] * e[k - j] for j in range(1, k + 1)) / k
    return Ser({k: N.C(v) for k, v in enumerate(e)}, hi)


def _lin(c0, c1, hi):
    return Ser({0: N.C(N.dec(c0)), 1: N.C(N.dec(c1))}, hi)


def _inv_lin(c0, c1, hi):
    """1/(c0 + c1 eps) as a Laurent series"""
    c0, c1 = Fr(c0), Fr(c1)
    if c0 == 0:
        return Ser({-1: N.C(N.dec(1 / c1))}, hi)
    out = {k: N.C(N.dec((1 / c0) * (-c1 / c0) ** k)) for k in range(hi + 1)}
    return Ser(out, hi)


def gamma_ser(n, m, hi=HI + 4):
    """Gamma(n + m eps) as a Laurent series; n integer, m integer or Fraction (m != 0) or m == 0 with n >= 1"""
    n = Fr(n)
    assert n.denominator == 1
    n = int(n)
    if m == 0:
        assert n >= 1, "Gamma at a non-positive integer"
        f = 1
        for j in range(1, n):
            f *= j
        return Ser({0: N.C(N.dec(f))}, hi + 2)
    g = _gamma1(m, hi + 2)
    if n >= 1:
        for j in range(1, n):
            g = g * _lin(j, m, hi + 2)
    else:
        for j in range(n, 1):
            g = g * _inv_lin(j, m, hi + 2)
    return g


def rgamma_ser(n, m, hi=HI + 4):
    """1/Gamma(n + m eps)"""
    if m == 0 and n <= 0:
        return Ser({}, hi)
    g = gamma_ser(n, m, hi)
    lo = g.lo
    a0 = g.c[lo]
    # invert: g = eps^lo a0 (1 + r), 1/g = eps^-lo / a0 * sum (-r)^k
    r = Ser({k - lo: v / a0 for k, v in g.c.items() if k != lo}, g.hi - lo)
    inv = Ser({0: N.C(N.D1)}, g.hi - lo)
    p = Ser({0: N.C(N.D1)}, g.hi - lo)
    for _ in range(g.hi - lo):
        p = p * (-r)
        inv = inv + p
    out = Ser({k - lo: v / a0 for k, v in inv.c.items()}, g.hi - 2 * lo)
    return out


def gprod(num, den, hi=HI + 4):
    r = Ser({0: N.C(N.D1)}, hi + 6)
    for (n, m) in den:
        if m == 0 and n <= 0:
            return Ser({}, hi)  # 1/Gamma(non-positive integer) = 0
    for (n, m) in num:
        r = r * gamma_ser(n, m, hi)
    for (n, m) in den:
        r = r * rgamma_ser(n, m, hi)
    return r


def padd(a, b):
    return (a[0] + b[0], a[1] + b[1])


def psub(a, b):
    return (a[0] - b[0], a[1] - b[1])


HALF_D, FULL_D = (2, -1), (4, -2)


def G2(a, b):
    return gprod([psub(padd(a, b), HALF_D), psub(HALF_D, a), psub(HALF_D, b)], [a, b, psub(FULL_D, padd(a, b))])


def T3(a1, a2, a3):
    """a2 is the propagator between the two light-like legs"""
    a = padd(padd(a1, a2), a3)
    return gprod([psub(a, HALF_D), psub(psub(HALF_D, a1), a2), psub(psub(HALF_D, a2), a3)],
                 [a1, a3, psub(FULL_D, a)])


# momenta: 4-tuples of integer coefficients over (l1, l2, p1, p2); p1^2 = p2^2 = 0, (p1+p2)^2 = s
def ext_sq(e):
    """coefficient of s in (x p1 + y p2)^2 = 2 x y p1.p2 = x y s"""
    return e[2] * e[3]


def neg(q):
    return tuple(-x for x in q)


def one_loop(items):
    """items: [(offset 4-tuple with zero loop part, power (n, m))]; the loop momentum enters every propagator as +l.
    Returns (kind, Ser) or ('zero', None)."""
    merged = {}
    for e, p in items:
        merged[e] = padd(merged.get(e, (0, 0)), p)
    merged = {e: p for e, p in merged.items() if p != (0, 0)}
    offs = list(merged)
    if len(offs) <= 1:
        return "zero", None
    if len(offs) == 2:
        d = tuple(x - y for x, y in zip(offs[0], offs[1]))
        if ext_sq(d) == 0:
            return "zero", None
        assert ext_sq(d) == 1, d  # Q = +-(p1 + p2)
        return "bubble", G2(merged[offs[0]], merged[offs[1]])
    if len(offs) == 3:
        for mid in range(3):
            o = [offs[i] for i in range(3) if i != mid]
            dq = tuple(x - y for x, y in zip(o[0], o[1]))
            d1 = tuple(x - y for x, y in zip(offs[mid], o[0]))
            d2 = tuple(x - y for x, y in zip(offs[mid], o[1]))
            if ext_sq(dq) == 1 and ext_sq(d1) == 0 and ext_sq(d2) == 0 and {abs(d1[2]) + abs(d1[3]), abs(d2[2]) + abs(d2[3])} == {1}:
                return "triangle", T3(merged[o[0]], merged[offs[mid]], merged[o[1]])
        raise ValueError("unsupported one-loop kinematics %s" % offs)
    raise ValueError("one-loop with more than three propagators %s" % offs)


def _unimodular():
    for a, b, c, d in itertools.product((-1, 0, 1), repeat=4):
        if a * d - b * c in (1, -1):
            yield ((a, b), (c, d))


def two_loop(props):
    """props: [(momentum 4-tuple over (k1, k2, p1, p2), power (n, m))]. Returns (description, Ser) with Ser = E(eps),
    or ('zero', None) for a scaleless integral."""
    props = [(tuple(q), p) for q, p in props if p != (0, 0)]
    for (q, p) in props:
        assert not (p[1] == 0 and p[0] < 0), "numerator in a master"
    for M in _unimodular():
        # k = M l: k1 = M00 l1 + M01 l2, k2 = M10 l1 + M11 l2
        tr = []
        for q, p in props:
            l1 = q[0] * M[0][0] + q[1] * M[1][0]
            l2 = q[0] * M[0][1] + q[1] * M[1][1]
            tr.append(((l1, l2, q[2], q[3]), p))
        inner = [(q, p) for q, p in tr if q[1] != 0]
        outer = [(q, p) for q, p in tr if q[1] == 0]
        if any(abs(q[1]) != 1 for q, _ in inner) or any(abs(q[0]) > 1 for q, _ in outer):
            continue
        inner = [((q if q[1] == 1 else neg(q)), p) for q, p in inner]
        if all(q[0] == 0 for q, _ in inner):
            if any(q[0] == 0 for q, _ in outer):
                continue
            k2, I2 = one_loop([((0, 0, q[2], q[3]), p) for q, p in inner])
            o = [((q if q[0] == 1 else neg(q)), p) for q, p in outer]
            k1, I1 = one_loop([((0, 0, q[2], q[3]), p) for q, p in o])
            if I1 is None or I2 is None:
                return "zero", None
            return "factorised %s x %s" % (k1, k2), I1 * I2
        kinds = {}
        for q, p in inner:
            kinds[q] = padd(kinds.get(q, (0, 0)), p)
        if len(kinds) == 1:
            return "zero", None
        if len(kinds) != 2:
            continue
        (qa, pa), (qb, pb) = list(kinds.items())
        g = G2(pa, pb)
        newp = psub(padd(pa, pb), HALF_D)
        diff = tuple(x - y for x, y in zip(qa, qb))
        diff = (diff[0], 0, diff[2], diff[3])
        allo = outer + [(diff, newp)]
        if all(q[0] == 0 for q, _ in allo):
            continue
        cons = [(q, p) for q, p in allo if q[0] == 0]
        for q, p in cons:
            if ext_sq(q) == 0:
                return "zero", None
            assert ext_sq(q) == 1
        allo = [(q, p) for q, p in allo if q[0] != 0]
        o = [((q if q[0] == 1 else neg(q)), p) for q, p in allo]
        kind, I1 = one_loop([((0, 0, q[2], q[3]), p) for q, p in o])
        if I1 is None:
            return "zero", None
        return "bubble inserted, outer %s" % kind, g * I1
    raise ValueError("no nested or factorised form for %s" % (props,))


def master_props(family_props, nu):
    """[(4-tuple over k1, k2, p1, p2), power] of a master nu (positive entries only) of a producer family"""
    out = []
    for j, a in enumerate(nu):
        if a == 0:
            continue
        assert a > 0 and j < len(family_props), (nu, family_props)
        q = family_props[j]
        out.append(((q.get("k1", 0), q.get("k2", 0), q.get("p1", 0), q.get("p2", 0)), (a, 0)))
    return out


def canonical(props):
    """canonical key of a propagator set (each momentum up to overall sign), for counting distinct masters"""
    keys = []
    for q, p in props:
        q = tuple(q)
        keys.append((max(q, neg(q)), p))
    return tuple(sorted(keys))
