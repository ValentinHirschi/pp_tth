"""Exact Gamma-product form of the masters and of the route-2 counterterm integrals (standard library).

Mirrors compute.eval_master / compute._nested / compute.one_loop and route2.tri, but keeps every Gamma
argument as a linear form  n + a eps  (Fractions) and strips the (-s-i0) phases:

  eval_master(nu, eps) = K_nu(eps) * exp(2 i pi eps)     (two-loop masters, s = 1)
  route2.tri(...)      = (-1)^a K(eps) * exp(i pi eps)   (one-loop, integer total power a)

K is the value at s = -1 (Euclidean region), where no phase occurs.  The identity with the complex
evaluator is asserted numerically for every object used (poles.py), so the exact expansion below is the
expansion of exactly the functions that produce the released numbers.
"""
from fractions import Fraction as Fr

from algebra import vdot

D = (Fr(4), Fr(-2))  # D = 4 - 2 eps


def L(c0, c1=0):
    return (Fr(c0), Fr(c1))


def ladd(*xs):
    return (sum((x[0] for x in xs), Fr(0)), sum((x[1] for x in xs), Fr(0)))


def lneg(x):
    return (-x[0], -x[1])


def lsub(x, y):
    return ladd(x, lneg(y))


def lhalf(x):
    return (x[0] / 2, x[1] / 2)


class GP:
    """rational * prod Gamma(num) / prod Gamma(den); zero if rat == 0"""

    def __init__(self, rat=Fr(1), num=(), den=()):
        self.rat, self.num, self.den = Fr(rat), list(num), list(den)

    def __mul__(self, o):
        return GP(self.rat * o.rat, self.num + o.num, self.den + o.den)

    def is_zero(self):
        return self.rat == 0

    def series(self, N):
        import series as SR
        out = SR.S.const(self.rat, N + 6)
        for (n, a) in self.num:
            assert n.denominator == 1, ("non-integer Gamma argument", n)
            out = out * SR.gamma(n, a, N + 6)
        for (n, a) in self.den:
            assert n.denominator == 1, ("non-integer Gamma argument", n)
            out = out * SR.rgamma(n, a, N + 6)
        return out

    def numeric(self, eps, mp):
        v = mp.mpf(self.rat.numerator) / self.rat.denominator
        for (n, a) in self.num:
            v *= mp.gamma(mp.mpf(n.numerator) / n.denominator + mp.mpf(a.numerator) / a.denominator * eps)
        for (n, a) in self.den:
            v *= mp.rgamma(mp.mpf(n.numerator) / n.denominator + mp.mpf(a.numerator) / a.denominator * eps)
        return v


ZERO = GP(0)


def G2(a, b):
    """bubble with powers a, b (linear forms):  Gamma(a+b-D/2) Gamma(D/2-a) Gamma(D/2-b) / (G(a) G(b) G(D-a-b))"""
    h = lhalf(D)
    return GP(1, [lsub(ladd(a, b), h), lsub(h, a), lsub(h, b)], [a, b, lsub(D, ladd(a, b))])


def vsq(q):
    v = vdot(q, q)
    return sum(v.values(), Fr(0)) if v else Fr(0)


LOOP_BASES = [((1, 0), (0, 1)), ((1, 1), (0, 1)), ((1, -1), (0, 1)), ((1, 0), (1, 1)), ((1, 0), (-1, 1))]


def _inv2(M):
    (a, b), (c, d) = M
    det = a * d - b * c
    assert abs(det) == 1
    return ((d * det, -b * det), (-c * det, a * det))


def _norm(q, l):
    c = q.get(l, 0)
    return {k: v * c for k, v in q.items()}


def master(fam, nu):
    """K_nu as a GP (Euclidean, s = -1, propagators (-q^2)^nu): same nesting as compute.eval_master."""
    props = [(dict(fam.props[j]), L(nu[j])) for j in range(fam.nprop) if nu[j] > 0]
    for M in LOOP_BASES:
        inv = _inv2(M)
        sub = {"k1": {"k1": inv[0][0], "k2": inv[0][1]}, "k2": {"k1": inv[1][0], "k2": inv[1][1]}}
        newprops = []
        for q, a in props:
            r = {k: v for k, v in q.items() if k not in ("k1", "k2")}
            for kk in ("k1", "k2"):
                for ll, c in sub[kk].items():
                    r[ll] = r.get(ll, 0) + q.get(kk, 0) * c
            newprops.append(({k: v for k, v in r.items() if v}, a))
        if any(abs(q.get(x, 0)) > 1 for q, _ in newprops for x in ("k1", "k2")):
            continue
        for loop in (("k1", "k2"), ("k2", "k1")):
            val = _nested(newprops, loop)
            if val is not None:
                return val
    raise NotImplementedError(("no bubble subloop", nu))


def _nested(props, order):
    inner, outer = order
    dep = [(q, a) for q, a in props if q.get(inner, 0)]
    rest = [(q, a) for q, a in props if not q.get(inner, 0)]
    if len(dep) <= 1:
        return ZERO
    if len(dep) > 2:
        return None
    (qa, a), (qb, bb) = dep
    qa, qb = _norm(qa, inner), _norm(qb, inner)
    Q = {k: qb.get(k, 0) - qa.get(k, 0) for k in set(qa) | set(qb)}
    Q = {k: v for k, v in Q.items() if v}
    fac = G2(a, bb)
    x = lsub(lsub(lhalf(D), a), bb)
    if not (Q.get("k1") or Q.get("k2")):
        if vsq(Q) == 0:
            return ZERO
        assert abs(vsq(Q)) == 1
        return fac * one_loop(rest, outer)
    merged = False
    new = []
    for q, p in rest:
        if all(q.get(k, 0) == Q.get(k, 0) for k in set(q) | set(Q)) or \
           all(q.get(k, 0) == -Q.get(k, 0) for k in set(q) | set(Q)):
            new.append((q, lsub(p, x)))
            merged = True
        else:
            new.append((q, p))
    if not merged:
        new.append((Q, lneg(x)))
    return fac * one_loop(new, outer)


def one_loop(props, l):
    props = [(_norm(q, l), a) for q, a in props if a != (0, 0)]
    if len(props) <= 1:
        return ZERO
    ext = [{k: v for k, v in q.items() if k != l} for q, _ in props]
    pw = [a for _, a in props]
    h = lhalf(D)
    if len(props) == 2:
        Q = {k: ext[1].get(k, 0) - ext[0].get(k, 0) for k in set(ext[0]) | set(ext[1])}
        Q2 = vsq({k: v for k, v in Q.items() if v})
        if Q2 == 0:
            return ZERO
        assert abs(Q2) == 1
        return G2(pw[0], pw[1])
    if len(props) == 3:
        for i, j, k in ((0, 1, 2), (0, 2, 1), (1, 2, 0)):
            Qij = {x: ext[j].get(x, 0) - ext[i].get(x, 0) for x in set(ext[i]) | set(ext[j])}
            Qik = {x: ext[k].get(x, 0) - ext[i].get(x, 0) for x in set(ext[i]) | set(ext[k])}
            Qjk = {x: ext[k].get(x, 0) - ext[j].get(x, 0) for x in set(ext[j]) | set(ext[k])}
            if vsq(Qij) != 0 and vsq(Qik) == 0 and vsq(Qjk) == 0:
                a1, a2, a3 = pw[i], pw[k], pw[j]
                a = ladd(a1, a2, a3)
                return GP(1, [lsub(a, h), ladd(lsub(h, a), a1), ladd(lsub(h, a), a3)], [a1, a3, lsub(D, a)])
        raise NotImplementedError("one-loop triangle kinematics")
    raise NotImplementedError("one-loop with >3 propagators")


def tri(aB, aA, aC):
    """route2.tri without its phase:  Gamma(a-D/2) Gamma(D/2-a+aB) Gamma(D/2-a+aC) / (G(aB) G(aC) G(D-a))
    (the stripped phase is exp(-i pi (D/2 - a)))"""
    a = ladd(aA, aB, aC)
    h = lhalf(D)
    x = lsub(h, a)
    return GP(1, [lsub(a, h), ladd(x, aB), ladd(x, aC)], [aB, aC, lsub(D, a)])
