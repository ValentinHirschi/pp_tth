"""Form factors F_{c,P}(eps) of GG-NL1-MASSLESS72 from the exact reduction coefficients and the closed-form masters.

F_{c,P}(eps) = exp(+2 pi i eps) * sum_nu [R^{re}_{c,P,nu}(D) + i R^{im}_{c,P,nu}(D)] E_nu(eps),   D = 4 - 2 eps,

with the colour coefficient, the phase, the closed-loop sign and 1/AutG folded into R (producer's convention) and
E_nu the Euclidean master at -s = 1 (masters.py). Units m^2 s^{-2 eps}, m = (mu^2)^eps/(16 pi^2) per loop, s = 1.
"""
from fractions import Fraction as Fr

import decnum as N
import masters as M
from decnum import Ser

PROJS = ("A1", "A2", "B1", "C2", "E211", "E212")
LONG = ("E111", "E112", "E221", "E222")
FF_HI = 2  # form factors are released through eps^2


def poly_at_D(coeffs, hi):
    """polynomial sum_k c_k D^k at D = 4 - 2 eps as exact eps coefficients [a_0 .. a_hi]"""
    out = [Fr(0)] * (hi + 1)
    for k, c in enumerate(coeffs):
        c = Fr(c)
        if c == 0:
            continue
        # (4 - 2 eps)^k = sum_j binom(k, j) 4^{k-j} (-2)^j eps^j
        b = 1
        for j in range(0, min(k, hi) + 1):
            out[j] += c * b * Fr(4) ** (k - j) * Fr(-2) ** j
            b = b * (k - j) // (j + 1)
    return out


def ratfun_series(P, Q, hi):
    """Laurent series of P(D)/Q(D) at D = 4 - 2 eps (exact Fractions), returned as {order: Fraction}, to order hi"""
    deg = max(len(P), len(Q)) + hi + 4
    p = poly_at_D(P, deg)
    q = poly_at_D(Q, deg)
    v = next(k for k, x in enumerate(q) if x != 0)  # Q ~ eps^v
    qs = q[v:]
    inv = N.fser_inverse(qs, hi + v)
    out = {}
    for n in range(0, hi + v + 1):
        s = sum(p[i] * inv[n - i] for i in range(0, n + 1) if i < len(p))
        if s != 0:
            out[n - v] = s
    return out


_PHASE = {}


def phase(hi, sheet=+1):
    """exp(sheet * 2 pi i eps)"""
    key = (hi, sheet)
    if key not in _PHASE:
        _PHASE[key] = N.ser_exp(N.C(N.D0, sheet * 2 * N.pi()), hi)
    return _PHASE[key]


class MasterBank:
    """E_nu for every (family, nu) by closed form, cached by propagator set"""

    def __init__(self):
        self.cache = {}

    def value(self, family_props, nu):
        props = M.master_props(family_props, nu)
        key = tuple(sorted((q, p[0]) for q, p in props))
        if key not in self.cache:
            desc, s = M.two_loop(props)
            assert s is not None, ("scaleless master", key)
            self.cache[key] = s
        return self.cache[key]


def side_form_factors(side, bank, keys=None, sheet=+1, hi=FF_HI, perturb=None):
    """{(c, P): Ser} for one gg side of the reduction fixture. perturb: optional (c, P, order, Fraction) added to F."""
    fp = side["family_props"]
    acc = {}
    for key, d in side["coeffs"].items():
        c, P, reim = key.split("|")
        if keys is not None and P not in keys:
            continue
        tot = None
        for nu, (num, den) in d.items():
            E = bank.value(fp, [int(x) for x in nu.split(",")])
            r = ratfun_series([Fr(x) for x in num], [Fr(x) for x in den], hi + 4)
            rs = Ser({k: N.C(N.dec(v)) for k, v in r.items()}, hi + 4)
            term = rs * E
            tot = term if tot is None else tot + term
        if reim == "im":
            tot = tot * N.I
        acc[(c, P)] = tot if (c, P) not in acc else acc[(c, P)] + tot
    out = {}
    for k, s in acc.items():
        f = s * phase(hi + 6, sheet)
        f = Ser({o: v for o, v in f.c.items() if o <= hi}, hi)
        assert f.hi >= hi, ("series truncated below eps^%d" % hi, k, f.hi)
        out[k] = f
    if perturb is not None:
        c, P, o, delta = perturb
        f = out[(c, P)]
        cc = dict(f.c)
        cc[o] = cc.get(o, N.C()) + N.C(N.dec(delta))
        out[(c, P)] = Ser(cc, f.hi)
    return out


def ratfun_sum_by_series(side, master_series_of, part, proj, reim):
    """exact rational function sum_nu R_nu(D) grouped by the distinct master series: {series id: (P, Q)} reduced to
    a common denominator, for exact structural comparisons (Furry)."""
    fp = side["family_props"]
    d = side["coeffs"].get("%s|%s|%s" % (part, proj, reim), {})
    groups = {}
    for nu, (num, den) in d.items():
        sid = master_series_of(fp, [int(x) for x in nu.split(",")])
        groups.setdefault(sid, []).append(([Fr(x) for x in num], [Fr(x) for x in den]))
    out = {}
    for sid, fs in groups.items():
        P, Q = [Fr(0)], [Fr(1)]
        for a, b in fs:
            P = _padd(_pmul(P, b), _pmul(a, Q))
            Q = _pmul(Q, b)
        out[sid] = (P, Q)
    return out


def _pmul(A, B):
    out = [Fr(0)] * (len(A) + len(B) - 1)
    for i, a in enumerate(A):
        for j, b in enumerate(B):
            out[i + j] += a * b
    return out


def _padd(A, B):
    n = max(len(A), len(B))
    return [(A[i] if i < len(A) else 0) + (B[i] if i < len(B) else 0) for i in range(n)]


def ratfun_equal(f, g, sign=1):
    """P1/Q1 == sign * P2/Q2 exactly"""
    (P1, Q1), (P2, Q2) = f, g
    lhs = _pmul(P1, Q2)
    rhs = [sign * x for x in _pmul(P2, Q1)]
    n = max(len(lhs), len(rhs))
    return all((lhs[i] if i < len(lhs) else 0) == (rhs[i] if i < len(rhs) else 0) for i in range(n))
