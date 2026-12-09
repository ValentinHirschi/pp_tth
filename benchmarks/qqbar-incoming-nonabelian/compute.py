"""Graph/tensor route driver: native graph -> projected integrand -> exact IBP at rational D -> rational
reconstruction in D -> masters (Gamma-function nested evaluation, exact in eps) -> Laurent series.

All coefficients c_G(eps) are defined by  G = c_G B_k  (B_k the Born diagram sharing the top line), with
the raw measure m = (mu^2)^eps/(16 pi^2) per loop factored out:  c_G = m^2 s^{-2 eps} chat_G(eps)  and
chat_G is returned (s = 1 units; (-s-i0) phases are included).
"""
from fractions import Fraction as Fr
import time

import mpmath as mp

from algebra import NSP, vdot, vec, BASIS
import colour as XC
import graphs
from ibp import Family, Reducer, seeds_for, subsectors, lin_sp

SP_ORDER = [3, 4, 5, 6, 2, 0, 1]  # preference for ISPs: k.p first


def family_for(b, name):
    props = []
    for q in b["dens"]:
        if not (q.get("k1") or q.get("k2")):
            continue
        if not any(all(p.get(x, 0) == s * q.get(x, 0) for x in BASIS) for p in props for s in (1, -1)):
            props.append(q)
    # choose ISPs to complete an invertible basis
    rows = [lin_sp(vdot(q, q))[0] for q in props]
    isps = []
    for i in SP_ORDER:
        if len(props) + len(isps) == NSP:
            break
        trial = rows + [[Fr(1) if j == i else Fr(0) for j in range(NSP)]]
        if rank(trial) == len(trial):
            rows = trial
            isps.append(i)
    return Family(name, props, isps)


def rank(rows):
    M = [list(r) for r in rows]
    rk, col = 0, 0
    ncol = len(M[0])
    for col in range(ncol):
        piv = next((r for r in range(rk, len(M)) if M[r][col] != 0), None)
        if piv is None:
            continue
        M[rk], M[piv] = M[piv], M[rk]
        for r in range(len(M)):
            if r != rk and M[r][col] != 0:
                f = M[r][col] / M[rk][col]
                M[r] = [x - f * y for x, y in zip(M[r], M[rk])]
        rk += 1
    return rk


def const_dens(b):
    """product of loop-independent denominators (s = 1 units, Minkowski q^2)"""
    out = Fr(1)
    for q in b["dens"]:
        if not (q.get("k1") or q.get("k2")):
            out /= sum(vdot(q, q).values(), Fr(0)) if vdot(q, q) else Fr(0)
    return out


def reduce_at(b, fam, Dval, max_dots=1, extra_numer=1, stats=None):
    num = b["num"]
    tree = graphs.tree_projection()
    trv = sum(v * Fr(Dval) ** m[7] for m, v in tree.items())
    ints = fam.integrand_to_integrals(num, [q for q in b["dens"] if q.get("k1") or q.get("k2")], Dval)
    cd = const_dens(b)
    ints = {k: v * cd / trv for k, v in ints.items()}
    top = 0
    for k in ints:
        for j in range(fam.nprop):
            if k[j] > 0:
                top |= 1 << j
    maxnum = max(-sum(x for x in k if x < 0) for k in ints)
    t0 = time.perf_counter()
    red = Reducer(fam, Dval)
    seeds = seeds_for(fam, subsectors(top, fam.nprop), max_dots, maxnum + extra_numer)
    red.run(seeds)
    res = red.reduce(ints)
    bad = [k for k in res if any(x > 1 for x in k) or any(x < 0 for x in k)]
    if bad:
        raise RuntimeError("unreduced dotted/numerator integrals survive: %s" % bad[:4])
    if stats is not None:
        stats.update({"seeds": len(seeds), "rules": len(red.rules), "seconds": time.perf_counter() - t0,
                      "targets": len(ints), "max_numerator": maxnum})
    return res


# ------------------------------------------------------------------ masters: nested Gamma evaluation
def G2(a, b, D):
    """int d^Dk/(i pi^{D/2}) 1/((-k^2)^a (-(k+Q)^2)^b) = G2 * (-Q^2)^{D/2-a-b}"""
    return mp.gamma(a + b - D / 2) * mp.gamma(D / 2 - a) * mp.gamma(D / 2 - b) / (
        mp.gamma(a) * mp.gamma(b) * mp.gamma(D - a - b))


def rgamma(x):
    return mp.rgamma(x)


def vsq(q):
    return sum(vdot(q, q).values(), Fr(0)) if vdot(q, q) else Fr(0)


def is_const_zero(x):
    return abs(x) < mp.mpf(10) ** (-mp.mp.dps + 5)


SHEET = [1]  # +1: physical (-s - i0); -1: wrong sheet (negative control only)


def phase_pow(Q2, x):
    """(-Q^2 - i0)^x for constant Q^2 (s = 1 units)"""
    Q2 = mp.mpf(Q2)
    if Q2 > 0:
        return mp.power(Q2, x) * mp.expj(-SHEET[0] * mp.pi * x)
    return mp.power(-Q2, x)


def eval_master(fam, nu, eps):
    """Euclidean-normalised value  J(nu) = prod_j (q_j^2)^{-nu_j} integrated, at s = 1, complex eps."""
    D = 4 - 2 * eps
    assert all(x >= 0 for x in nu[fam.nprop:]) and all(x >= 0 for x in nu[:fam.nprop]), nu
    sign = (-1) ** sum(nu)
    props = [(dict(fam.props[j]), mp.mpf(nu[j])) for j in range(fam.nprop) if nu[j] > 0]
    pref = mp.mpc(sign)
    # loop-momentum bases (l1, l2) = M (k1, k2), unimodular; props rewritten in the new variables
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
            val = _nested(newprops, loop, D)
            if val is not None:
                return pref * val
    raise NotImplementedError(("no bubble subloop", nu))


LOOP_BASES = [((1, 0), (0, 1)), ((1, 1), (0, 1)), ((1, -1), (0, 1)), ((1, 0), (1, 1)), ((1, 0), (-1, 1))]


def _inv2(M):
    (a, b), (c, d) = M
    det = a * d - b * c
    assert abs(det) == 1
    return ((d * det, -b * det), (-c * det, a * det))


def _norm(q, l):
    c = q.get(l, 0)
    return {k: v * c for k, v in q.items()}  # makes coefficient of l equal +1 (c = +-1)


def _nested(props, order, D):
    inner, outer = order
    dep = [(q, a) for q, a in props if q.get(inner, 0)]
    rest = [(q, a) for q, a in props if not q.get(inner, 0)]
    if len(dep) == 0:
        return mp.mpf(0)  # scaleless
    if len(dep) == 1:
        return mp.mpf(0)
    if len(dep) > 2:
        return None
    (qa, a), (qb, bb) = dep
    qa, qb = _norm(qa, inner), _norm(qb, inner)
    Q = {k: qb.get(k, 0) - qa.get(k, 0) for k in set(qa) | set(qb)}
    Q = {k: v for k, v in Q.items() if v}
    fac = G2(a, bb, D)
    x = D / 2 - a - bb  # (-Q^2)^x  ->  propagator power -x on Q
    if not (Q.get("k1") or Q.get("k2")):
        Q2 = vsq(Q)
        if Q2 == 0:
            return mp.mpf(0)
        fac *= phase_pow(Q2, x)
        return fac * one_loop(rest, outer, D)
    # merge with an existing outer propagator
    merged = False
    new = []
    for q, p in rest:
        if all(q.get(k, 0) == s * Q.get(k, 0) for k in set(q) | set(Q) for s in [1]) or \
           all(q.get(k, 0) == -Q.get(k, 0) for k in set(q) | set(Q)):
            new.append((q, p - x))
            merged = True
        else:
            new.append((q, p))
    if not merged:
        new.append((Q, -x))
    return fac * one_loop(new, outer, D)


def one_loop(props, l, D):
    """massless one-loop with external p1, p2 (p_i^2 = 0, s = 1); Euclidean-type powers (complex allowed)"""
    props = [(_norm(q, l), a) for q, a in props if a != 0]
    if len(props) <= 1:
        return mp.mpf(0)
    ext = [{k: v for k, v in q.items() if k != l} for q, _ in props]
    pw = [a for _, a in props]
    if len(props) == 2:
        Q = {k: ext[1].get(k, 0) - ext[0].get(k, 0) for k in set(ext[0]) | set(ext[1])}
        Q2 = vsq({k: v for k, v in Q.items() if v})
        if Q2 == 0:
            return mp.mpf(0)
        return G2(pw[0], pw[1], D) * phase_pow(Q2, D / 2 - pw[0] - pw[1])
    if len(props) == 3:
        # find the pair separated by the off-shell momentum; the third is the 'middle' propagator
        for i, j, k in ((0, 1, 2), (0, 2, 1), (1, 2, 0)):
            Qij = {x: ext[j].get(x, 0) - ext[i].get(x, 0) for x in set(ext[i]) | set(ext[j])}
            Qik = {x: ext[k].get(x, 0) - ext[i].get(x, 0) for x in set(ext[i]) | set(ext[k])}
            Qjk = {x: ext[k].get(x, 0) - ext[j].get(x, 0) for x in set(ext[j]) | set(ext[k])}
            if vsq(Qij) != 0 and vsq(Qik) == 0 and vsq(Qjk) == 0:
                a1, a2, a3 = pw[i], pw[k], pw[j]
                a = a1 + a2 + a3
                S = vsq(Qij)
                return (mp.gamma(a - D / 2) * mp.gamma(D / 2 - a + a1) * mp.gamma(D / 2 - a + a3)
                        * rgamma(a1) * rgamma(a3) * rgamma(D - a) * phase_pow(S, D / 2 - a))
        raise NotImplementedError("one-loop triangle kinematics")
    raise NotImplementedError("one-loop with >3 propagators")


# ------------------------------------------------------------------ rational reconstruction in D
def thiele(xs, ys):
    """Thiele continued-fraction coefficients (exact)."""
    n = len(xs)
    rho = [list(ys)]
    a = [ys[0]]
    # inverse differences
    phi = [list(ys)]
    for k in range(1, n):
        prev = phi[-1]
        cur = [None] * n
        for i in range(k, n):
            num = xs[i] - xs[k - 1]
            den = prev[i] - prev[k - 1]
            if den == 0:
                return a, True  # terminated
            cur[i] = num / den
        phi.append(cur)
        a.append(cur[k])
    return a, False


def thiele_eval(a, xs, x):
    v = a[-1]
    for k in range(len(a) - 2, -1, -1):
        v = a[k] + (x - xs[k]) / v
    return v


class RatFun:
    """P(D)/Q(D) with Fraction coefficients (lowest degree first)"""

    def __init__(self, P, Q):
        self.P, self.Q = P, Q

    def __call__(self, x):
        return _peval(self.P, x) / _peval(self.Q, x)


def _peval(P, x):
    v = 0
    for c in reversed(P):
        v = v * x + c
    return v


def _pmul(A, B):
    out = [Fr(0)] * (len(A) + len(B) - 1)
    for i, a in enumerate(A):
        for j, b in enumerate(B):
            out[i + j] += a * b
    return out


def _padd(A, B):
    n = max(len(A), len(B))
    return [(A[i] if i < len(A) else 0) + (B[i] if i < len(B) else 0) for i in range(n)]


def thiele_to_ratfun(a, xs):
    # v_k = a_k + (x - x_k)/v_{k+1}  ->  P_k/Q_k
    P, Q = [a[-1]], [Fr(1)]
    for k in range(len(a) - 2, -1, -1):
        # a_k + (x - x_k) Q/P  = (a_k P + (x - x_k) Q) / P
        P, Q = _padd([a[k] * c for c in P], _pmul([-xs[k], Fr(1)], Q)), P
    # normalise: strip, make Q monic-ish
    while len(P) > 1 and P[-1] == 0:
        P.pop()
    while len(Q) > 1 and Q[-1] == 0:
        Q.pop()
    g = _pgcd(P, Q)
    if len(g) > 1:
        P, Q = _pdiv(P, g), _pdiv(Q, g)
    lc = Q[-1]
    return RatFun([c / lc for c in P], [c / lc for c in Q])


def _pdivmod(A, B):
    A = list(A)
    out = [Fr(0)] * max(1, len(A) - len(B) + 1)
    while len(A) >= len(B) and any(A):
        c = A[-1] / B[-1]
        d = len(A) - len(B)
        out[d] = c
        for i, b in enumerate(B):
            A[i + d] -= c * b
        A.pop()
        while len(A) > 1 and A[-1] == 0:
            A.pop()
        if len(A) < len(B):
            break
    return out, A


def _pdiv(A, B):
    q, r = _pdivmod(A, B)
    assert not any(r), r
    return q


def _pgcd(A, B):
    A, B = list(A), list(B)
    while any(B):
        _, r = _pdivmod(A, B)
        while len(r) > 1 and r[-1] == 0:
            r.pop()
        A, B = B, r
        if len(B) == 1 and B[0] == 0:
            break
    return A if A[-1] != 0 else [Fr(1)]


def reconstruct(samples_fn, start=Fr(37, 7), step=Fr(13, 11), max_pts=60, checks=3):
    """samples_fn(D) -> dict master -> Fraction.  Returns dict master -> RatFun, verified on extra points."""
    xs, data = [], []
    out = {}
    pending = None
    n = 0
    while n < max_pts:
        x = start + n * step
        xs.append(x)
        data.append(samples_fn(x))
        n += 1
        keys = set().union(*[d.keys() for d in data])
        done = True
        for k in keys:
            ys = [d.get(k, Fr(0)) for d in data]
            a, term = thiele(xs, ys)
            if not term:
                done = False
                break
        if done and n >= 4:
            break
    keys = set().union(*[d.keys() for d in data])
    for k in keys:
        ys = [d.get(k, Fr(0)) for d in data]
        a, _ = thiele(xs, ys)
        out[k] = thiele_to_ratfun(a, xs[:len(a)])
    # verification on fresh points
    for c in range(checks):
        x = start + (n + 7 + 3 * c) * step + Fr(1, 97)
        d = samples_fn(x)
        for k in set(d) | set(out):
            assert out[k](x) == d.get(k, Fr(0)), ("reconstruction check failed", k)
    return out, n + checks


# ------------------------------------------------------------------ per-graph assembly
def graph_coefficients(route, name, max_dots=None, extra_numer=0, log=None):
    """Exact reconstruction: returns dict with family, prefactor and {master: RatFun in D}."""
    b = graphs.build(route)
    fam = family_for(b, name)
    if max_dots is None:  # repeated (split) propagators need dotted seeds
        base = {}
        for q in b["dens"]:
            if q.get("k1") or q.get("k2"):
                j = fam.match_prop(q)
                base[j] = base.get(j, 0) + 1
        max_dots = max(base.values()) - 1
    stats = []

    def fn(Dv):
        st = {}
        r = reduce_at(b, fam, Dv, max_dots=max_dots, extra_numer=extra_numer, stats=st)
        stats.append(st)
        return r
    t0 = time.perf_counter()
    coeffs, npts = reconstruct(fn)
    pref = XC.ipow(b["i_pow"] - 1) * b["real"] * b["colour"]   # exact Gaussian rational: i^k (+-1) C / i
    return {"build": b, "family": fam, "coeffs": coeffs, "prefactor": pref, "points": npts,
            "seconds": time.perf_counter() - t0, "per_point": stats}


def chat(gc, eps):
    """chat_G(eps) at s = 1: c_G = m^2 s^{-2 eps} chat_G (m = (mu^2)^eps / 16 pi^2)."""
    D = 4 - 2 * eps
    tot = mp.mpc(0)
    for nu, rf in gc["coeffs"].items():
        P = sum(mp.mpf(c.numerator) / c.denominator * D ** i for i, c in enumerate(rf.P))
        Q = sum(mp.mpf(c.numerator) / c.denominator * D ** i for i, c in enumerate(rf.Q))
        tot += P / Q * eval_master(gc["family"], nu, eps)
    pr = gc["prefactor"]
    if isinstance(pr, XC.GQ):
        return mp.mpc(mp.mpf(pr.re.numerator) / pr.re.denominator, mp.mpf(pr.im.numerator) / pr.im.denominator) * tot
    return mp.mpc(pr.real, pr.imag) * tot


def laurent(f, lo, hi, rho=mp.mpf("0.1"), M=64):
    pts = [rho * mp.expj(2 * mp.pi * j / M) for j in range(M)]
    vals = [f(z) for z in pts]
    return {k: sum(v * mp.expj(-2 * mp.pi * j * k / M) for j, v in enumerate(vals)) / M / rho ** k
            for k in range(lo, hi + 1)}
