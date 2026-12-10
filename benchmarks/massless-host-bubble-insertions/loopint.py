"""Exact one-loop massless tensor integrals with symbolic (integer + c eps) propagator powers (standard library only).

    I = int d^Dq/(i pi^{D/2})  N(q) / prod_i [-(q + r_i)^2]^{a_i},     a_i = n_i + c_i eps,  D = 4 - 2 eps

Feynman parameters, shift q = l - sum x_i r_i, symmetric integration
    (l.v1)...(l.v_2m) -> (l^2)^m sum_pairings prod (v.v) / prod_{j<m} (D + 2j),
    int d^Dl/(i pi^{D/2}) (l^2)^t / (-l^2 + X)^A = (-1)^t Gamma(t + D/2) Gamma(A - t - D/2) / (Gamma(D/2) Gamma(A)) X^{D/2+t-A},
with X = x_i0 x_j0 Y for the single pair (i0, j0) with (r_i0 - r_j0)^2 = -Y != 0 (all other pairs light-like: massless
on-shell kinematics), and the Dirichlet integral  int delta(1 - sum x) prod x_i^{c_i - 1} = prod Gamma(c_i) / Gamma(sum c_i).
Result: polynomial in the remaining scalar products with exact Form coefficients; the pseudo-pair ('Y','Y') carries the
integer part of the power of Y, the common factor Y^{-(1 + sum c_i) eps} is returned separately.
"""
from fractions import Fraction as Fr
from itertools import combinations

from exact import Form, RF, p_lin, p_mul, p_add
from tensor import vkey, pair, mono_mul, s_mul, s_add, s_dot, P_ONE

YP = ("Y", "Y")


def _pairings(items):
    if not items:
        yield []
        return
    a = items[0]
    for k in range(1, len(items)):
        rest = items[1:k] + items[k + 1:]
        for p in _pairings(rest):
            yield [(a, items[k])] + p


def integrate(poly, q, props, scale_pair, onshell):
    """poly: scalar polynomial (monomial -> eps-poly) containing dots with basis vector q;
    props: list of (r_i vector (dict, no q), (n_i, c_i));  scale_pair = (i0, j0);
    onshell: function scalar-poly -> scalar-poly applying external on-shell rules (used for the Gram checks).
    Returns (dict monomial -> Form, ceps) with the common factor Y^{ceps * eps}."""
    k = len(props)
    nsum = sum(n for _, (n, c) in props)
    csum = sum(Fr(c) for _, (n, c) in props)
    i0, j0 = scale_pair
    # light-cone checks of the other pairs, and the scale of (i0, j0)
    for i, j in combinations(range(k), 2):
        d = {kk: props[i][0].get(kk, 0) - props[j][0].get(kk, 0) for kk in set(props[i][0]) | set(props[j][0])}
        d = {kk: v for kk, v in d.items() if v != 0}
        sq = onshell(s_dot(d, d))
        if (i, j) != (min(i0, j0), max(i0, j0)):
            if sq:
                raise ValueError("pair %s not light-like: %s" % ((i, j), sq))
    # expand: each monomial -> sum over (x-exponents, l-structure)
    # l-structure: (lsq power, tuple of other vectors' names for l.v factors); x-exponents tuple length k
    acc = {}       # (rest_monomial, xexp, lpow, lvecs) -> eps-poly

    def push(key, c):
        if key in acc:
            v = p_add(acc[key], c)
            if v:
                acc[key] = v
            else:
                del acc[key]
        elif c:
            acc[key] = c

    for mono, coef in poly.items():
        # states: list of (rest_mono, xexp tuple, lpow, lvecs tuple, coefficient Fraction)
        states = [((), (0,) * k, 0, (), Fr(1))]
        for (a, b), n in mono:
            if q not in (a, b):
                states = [(mono_mul(rm, (((a, b), n),)), xe, lp, lv, c) for rm, xe, lp, lv, c in states]
                continue
            if n < 0:
                raise ValueError("negative power of a loop scalar product")
            for _ in range(n):
                new = []
                if a == q and b == q:
                    # q.q = l.l - 2 sum x_i l.r_i + sum_ij x_i x_j r_i.r_j
                    for rm, xe, lp, lv, c in states:
                        new.append((rm, xe, lp + 1, lv, c))
                        for i, (ri, _) in enumerate(props):
                            for name, w in ri.items():
                                xe2 = tuple(e + (1 if t == i else 0) for t, e in enumerate(xe))
                                new.append((rm, xe2, lp, tuple(sorted(lv + (name,))), c * (-2) * w))
                        for i, (ri, _) in enumerate(props):
                            for j, (rj, _) in enumerate(props):
                                for (m2, w2) in s_dot(ri, rj).items():
                                    xe2 = tuple(e + (1 if t == i else 0) + (1 if t == j else 0) for t, e in enumerate(xe))
                                    new.append((mono_mul(rm, m2), xe2, lp, lv, c * w2[0]))
                else:
                    v = b if a == q else a
                    for rm, xe, lp, lv, c in states:
                        new.append((rm, xe, lp, tuple(sorted(lv + (v,))), c))
                        for i, (ri, _) in enumerate(props):
                            for name, w in ri.items():
                                xe2 = tuple(e + (1 if t == i else 0) for t, e in enumerate(xe))
                                new.append((mono_mul(rm, ((pair(name, v), 1),)), xe2, lp, lv, -c * w))
                # merge
                md = {}
                for rm, xe, lp, lv, c in new:
                    kk = (rm, xe, lp, lv)
                    md[kk] = md.get(kk, 0) + c
                states = [(rm, xe, lp, lv, c) for (rm, xe, lp, lv), c in md.items() if c != 0]
        for rm, xe, lp, lv, c in states:
            push((rm, xe, lp, lv), p_mul(coef, {0: c}))

    out = {}
    D2 = (2, -1)                     # D/2 = 2 - eps
    cache = {}
    for (rm, xe, lp, lv), coef in acc.items():
        if len(lv) % 2:
            continue
        m = len(lv) // 2
        t = lp + m
        # symmetric integration over pairings
        pr = {}
        for p in _pairings(list(lv)):
            mm = ()
            for a, b in p:
                mm = mono_mul(mm, ((pair(a, b), 1),))
            pr[mm] = pr.get(mm, 0) + 1
        key = (xe, t, m)
        if key not in cache:
            # rational part: 1/prod_{j<m}(D+2j) * (-1)^t * prod_{j<t}(D/2 + j)  * 1/prod Gamma(a_i) (in Form)
            f = Form.const(1)
            for jj in range(m):
                f = f * Form.rf(RF.inv_lin(4 + 2 * jj, -2))
            for jj in range(t):
                f = f * Form.rf(RF(p_lin(2 + jj, -1)))
            if t % 2:
                f = f * Fr(-1)
            # Gamma(A - t - D/2)
            f = f * Form.gamma(nsum - t - 2, csum + 1)
            # 1/prod Gamma(a_i)
            for _, (n, c) in props:
                f = f * Form.gamma(n, c, -1)
            # Dirichlet: c_i = a_i + xe_i (+ D/2 + t - A for i0, j0)
            cs = []
            for i, (_, (n, c)) in enumerate(props):
                ni, ci = n + xe[i], Fr(c)
                if i in (i0, j0):
                    ni += 2 + t - nsum
                    ci += -1 - csum
                cs.append((ni, ci))
            for ni, ci in cs:
                f = f * Form.gamma(ni, ci)
            f = f * Form.gamma(sum(n for n, _ in cs), sum(c for _, c in cs), -1)
            cache[key] = (f, 2 + t - nsum)
        f, ypow = cache[key]
        fco = f * Form.rf(RF(coef))
        for mm, mult in pr.items():
            mono = mono_mul(mono_mul(rm, mm), ((YP, ypow),) if ypow else ())
            v = fco * Fr(mult)
            out[mono] = out[mono] + v if mono in out else v
    out = {kk: v for kk, v in out.items() if not v.is_zero()}
    return out, -1 - csum
