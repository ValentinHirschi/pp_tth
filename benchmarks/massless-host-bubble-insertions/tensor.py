"""Exact D-dimensional Lorentz and Dirac algebra reduced to polynomials in scalar products (standard library only).

Vectors are linear combinations of named basis vectors: dict name -> Fraction.
A scalar polynomial maps a monomial to a polynomial in eps (exact.p_* dicts).  A monomial is a sorted tuple of
((a, b), power) with a <= b basis names; the pseudo-pair ('Y', 'Y') carries powers of a scale (may be negative).
A tensor term is (coefficient polynomial, list of factors, trace slots):
   ('g', i, j)      metric g^{ij}
   ('v', V, i)      vector V^i
   trace slots      ('i', name) gamma^name or ('v', V) slashed V; at most one Dirac trace per term
Every index occurs exactly twice in a term.  Contraction: metrics first, then vectors, then the trace.  Inside the
trace gamma^r X gamma_r is removed by the recursion  gamma^r a X gamma_r = 2 X a - a (gamma^r X gamma_r),
gamma^r gamma_r = D, and traces of slashed vectors are expanded with Tr 1 = 4.
"""
from fractions import Fraction as Fr
from functools import lru_cache

from exact import p_add, p_mul, P_ONE, P_D


# ============================================================================ vectors and scalar polynomials
def vkey(V):
    return tuple(sorted((k, Fr(v)) for k, v in V.items() if v != 0))


def vec(**kw):
    return {k: Fr(v) for k, v in kw.items() if v != 0}


def v_add(a, b, c=1):
    out = dict(a)
    for k, v in b.items():
        out[k] = out.get(k, 0) + c * v
    return {k: v for k, v in out.items() if v != 0}


def v_scale(a, c):
    return {k: v * c for k, v in a.items() if v * c != 0}


def mono_mul(m1, m2):
    d = dict(m1)
    for k, n in m2:
        d[k] = d.get(k, 0) + n
    return tuple(sorted((k, n) for k, n in d.items() if n != 0))


def pair(a, b):
    return (a, b) if a <= b else (b, a)


def s_add(a, b, c=None):
    out = dict(a)
    for k, v in b.items():
        v2 = v if c is None else p_mul(v, c)
        out[k] = p_add(out[k], v2) if k in out else v2
        if not out[k]:
            del out[k]
    return out


def s_mul(a, b):
    out = {}
    for m1, c1 in a.items():
        for m2, c2 in b.items():
            m = mono_mul(m1, m2)
            c = p_mul(c1, c2)
            if m in out:
                c = p_add(out[m], c)
                if c:
                    out[m] = c
                else:
                    del out[m]
            elif c:
                out[m] = c
    return out


def s_scale(a, c):
    """c: polynomial in eps"""
    return {m: p_mul(v, c) for m, v in a.items() if p_mul(v, c)}


S_ONE = {(): P_ONE}
S_D = {(): P_D}


def s_const(c):
    c = Fr(c)
    return {(): {0: c}} if c else {}


@lru_cache(maxsize=None)
def _dot(ka, kb):
    out = {}
    for a, x in ka:
        for b, y in kb:
            m = ((pair(a, b), 1),)
            out[m] = out.get(m, 0) + x * y
    return tuple((m, v) for m, v in out.items() if v != 0)


def s_dot(A, B):
    return {m: {0: Fr(v)} for m, v in _dot(vkey(A), vkey(B))}


# ============================================================================ traces
@lru_cache(maxsize=None)
def _trace_vecs(vs):
    n = len(vs)
    if n == 0:
        return ((((), 4),),)
    if n % 2:
        return ()
    out = {}
    a = vs[0]
    for j in range(1, n):
        sign = 1 if j % 2 == 1 else -1
        rest = vs[1:j] + vs[j + 1:]
        d = dict(_dot(a, vs[j]))
        for m_r, c_r in _trace_poly(rest):
            for m_d, c_d in d.items():
                m = mono_mul(m_d, m_r)
                out[m] = out.get(m, 0) + sign * c_d * c_r
    return (tuple((m, v) for m, v in out.items() if v != 0),)


def _trace_poly(vs):
    t = _trace_vecs(vs)
    return t[0] if t else ()


def trace_vectors(vs):
    """Tr(v1slash ... vnslash), vs tuple of vkeys -> scalar poly"""
    return {m: {0: Fr(v)} for m, v in _trace_poly(tuple(vs))}


def _pair_contract(X):
    """gamma^r X gamma_r -> list of (eps-poly coefficient, slot list)"""
    if not X:
        return [(P_D, [])]
    x1, Xr = X[0], X[1:]
    out = [({0: Fr(2)}, Xr + [x1])]
    for c, sl in _pair_contract(Xr):
        out.append((p_mul(c, {0: Fr(-1)}), [x1] + sl))
    return out


def trace_slots(slots):
    """slots: list of ('i', name) / ('v', vkey); every index name appears twice -> scalar poly"""
    names = [s[1] for s in slots if s[0] == "i"]
    if not names:
        return trace_vectors(tuple(s[1] for s in slots))
    r = names[0]
    i = next(j for j, s in enumerate(slots) if s == ("i", r))
    rot = slots[i:] + slots[:i]
    j = next(j for j in range(1, len(rot)) if rot[j] == ("i", r))
    X, Y = rot[1:j], rot[j + 1:]
    out = {}
    for c, sl in _pair_contract(list(X)):
        out = s_add(out, s_scale(trace_slots(sl + list(Y)), c))
    return out


# ============================================================================ contraction of one term
def contract(coef, factors, slots=None):
    """coef: eps-poly; factors: list of ('g', i, j) / ('v', V, i); slots: trace slot list or None -> scalar poly"""
    facs = list(factors)
    slots = list(slots) if slots else []
    scal = {(): dict(coef)}
    # metrics
    while True:
        gi = next((k for k, f in enumerate(facs) if f[0] == "g"), None)
        if gi is None:
            break
        _, i, j = facs.pop(gi)
        if i == j:
            scal = s_scale(scal, P_D)
            continue
        done = False
        for k, f in enumerate(facs):
            if f[0] == "g" and (f[1] == j or f[2] == j):
                a = i if f[1] == j else f[1]
                b = i if f[2] == j else f[2]
                facs[k] = ("g", a, b)
                done = True
                break
            if f[0] == "v" and f[2] == j:
                facs[k] = ("v", f[1], i)
                done = True
                break
        if not done:
            for k, s in enumerate(slots):
                if s == ("i", j):
                    slots[k] = ("i", i)
                    done = True
                    break
        if not done:
            raise ValueError("dangling metric index %r" % (j,))
    # vectors
    while facs:
        _, V, i = facs.pop()
        done = False
        for k, f in enumerate(facs):
            if f[2] == i:
                facs.pop(k)
                scal = s_mul(scal, s_dot(V, f[1]))
                done = True
                break
        if not done:
            for k, s in enumerate(slots):
                if s == ("i", i):
                    slots[k] = ("v", vkey(V))
                    done = True
                    break
        if not done:
            raise ValueError("dangling vector index %r" % (i,))
    if slots:
        slots = [("v", s[1]) if s[0] == "v" and isinstance(s[1], tuple) else s for s in slots]
        slots = [("v", vkey(s[1])) if s[0] == "v" and isinstance(s[1], dict) else s for s in slots]
        scal = s_mul(scal, trace_slots(slots))
    return scal


def contract_all(terms):
    """sum over terms (coef, factors, slots)"""
    out = {}
    for t in terms:
        out = s_add(out, contract(*t))
    return out


# ============================================================================ substitution helpers
def s_subst_pair(poly, rule):
    """rule: dict pair -> scalar poly (replacement for one power of that dot product)"""
    out = {}
    for m, c in poly.items():
        acc = {(): c}
        for k, n in m:
            if k in rule and n > 0:
                rep = rule[k]
                for _ in range(n):
                    acc = s_mul(acc, rep)
            else:
                acc = s_mul(acc, {((k, n),): P_ONE})
        out = s_add(out, acc)
    return out
