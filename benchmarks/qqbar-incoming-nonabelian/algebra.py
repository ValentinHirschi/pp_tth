"""Exact D-dimensional algebra for the incoming q qbar -> g* vertex at two loops (graph/tensor route).

Standard library only (fractions).  Polynomials are dicts  monomial -> Fraction, where a monomial is a
tuple of 8 exponents over  SP = (k1k1, k2k2, k1k2, k1p1, k1p2, k2p1, k2p2)  and  D  (last slot).
On-shell massless quarks: p1^2 = p2^2 = 0, and the single scale is fixed to s = 2 p1.p2 = 1 (restored
analytically by dimension).  Dirac traces are evaluated symbolically in D dimensions with Tr 1 = 4 (HV
with four-dimensional external states; no gamma5 occurs).
"""
from fractions import Fraction as Fr
from itertools import product

BASIS = ("k1", "k2", "p1", "p2")
NSP = 7
ZERO_MONO = (0,) * 8
S_VALUE = Fr(1)  # s = (p1+p2)^2


def padd(a, b, c=1):
    out = dict(a)
    for m, v in b.items():
        out[m] = out.get(m, 0) + c * v
        if out[m] == 0:
            del out[m]
    return out


def pmul(a, b):
    out = {}
    for m1, v1 in a.items():
        for m2, v2 in b.items():
            m = tuple(x + y for x, y in zip(m1, m2))
            out[m] = out.get(m, 0) + v1 * v2
    return {m: v for m, v in out.items() if v != 0}


def pconst(c):
    return {ZERO_MONO: Fr(c)} if c != 0 else {}


def pscale(a, c):
    return {m: v * c for m, v in a.items()} if c != 0 else {}


PD = {tuple(1 if i == 7 else 0 for i in range(8)): Fr(1)}


def sp_var(i):
    return {tuple(1 if j == i else 0 for j in range(8)): Fr(1)}


# dot products of basis vectors
_DOT = {}
_names = {("k1", "k1"): 0, ("k2", "k2"): 1, ("k1", "k2"): 2, ("k1", "p1"): 3, ("k1", "p2"): 4,
          ("k2", "p1"): 5, ("k2", "p2"): 6}
for a in BASIS:
    for b in BASIS:
        key = (a, b) if (a, b) in _names else (b, a)
        if key in _names:
            _DOT[(a, b)] = sp_var(_names[key])
        elif {a, b} == {"p1", "p2"}:
            _DOT[(a, b)] = pconst(S_VALUE / 2)
        else:  # p1.p1 = p2.p2 = 0
            _DOT[(a, b)] = {}


def vdot(u, v):
    """u, v: dict basis -> int coefficient."""
    out = {}
    for a, ca in u.items():
        for b, cb in v.items():
            if ca and cb:
                out = padd(out, _DOT[(a, b)], ca * cb)
    return out


def vec(c):
    """native coefficient list [k1,k2,p1,p2,(p3,p4)] -> vector dict"""
    assert all(x == 0 for x in c[4:]), c
    return {b: int(x) for b, x in zip(BASIS, c[:4]) if x}


def vneg(u):
    return {k: -v for k, v in u.items()}


def vadd(u, v, c=1):
    out = dict(u)
    for k, x in v.items():
        out[k] = out.get(k, 0) + c * x
        if out[k] == 0:
            del out[k]
    return out


# ------------------------------------------------------------------ tensors
# A tensor term: (poly, factors) with factors a tuple of ('g', i, j) or ('v', vec_tuple, i).
def vkey(u):
    return tuple(sorted(u.items()))


def trace(slots):
    """Tr of a product of gamma slots; slot = ('v', vec) or ('i', name).  Returns list of (poly, factors)."""
    n = len(slots)
    if n % 2:
        return []
    if n == 0:
        return [(pconst(4), ())]
    out = []
    first = slots[0]
    for j in range(1, n):
        sign = 1 if j % 2 == 1 else -1
        rest = slots[1:j] + slots[j + 1:]
        a, b = first, slots[j]
        if a[0] == "v" and b[0] == "v":
            c, f = vdot(a[1], b[1]), ()
        elif a[0] == "v":
            c, f = pconst(1), (("v", vkey(a[1]), b[1]),)
        elif b[0] == "v":
            c, f = pconst(1), (("v", vkey(b[1]), a[1]),)
        else:
            c, f = pconst(1), (("g",) + tuple(sorted((a[1], b[1]))),)
        if not c:
            continue
        for pc, pf in trace(rest):
            out.append((pscale(pmul(c, pc), sign), f + pf))
    return out


def contract(factors):
    """Contract all repeated index names; returns (poly, remaining_factors)."""
    poly = pconst(1)
    fs = list(factors)
    changed = True
    while changed:
        changed = False
        for x in range(len(fs)):
            fx = fs[x]
            if fx[0] == "g" and fx[1] == fx[2]:
                poly = pmul(poly, PD)
                fs.pop(x)
                changed = True
                break
            idx_x = [fx[1], fx[2]] if fx[0] == "g" else [fx[2]]
            hit = None
            for y in range(x + 1, len(fs)):
                fy = fs[y]
                idx_y = [fy[1], fy[2]] if fy[0] == "g" else [fy[2]]
                common = set(idx_x) & set(idx_y)
                if common:
                    hit = (y, common.pop())
                    break
            if hit is None:
                continue
            y, i = hit
            fy = fs[y]
            if fx[0] == "v" and fy[0] == "v":
                poly = pmul(poly, vdot(dict(fx[1]), dict(fy[1])))
                new = None
            elif fx[0] == "g" and fy[0] == "g":
                ox = fx[1] if fx[2] == i else fx[2]
                oy = fy[1] if fy[2] == i else fy[2]
                new = ("g",) + tuple(sorted((ox, oy)))
            else:
                g, v = (fx, fy) if fx[0] == "g" else (fy, fx)
                og = g[1] if g[2] == i else g[2]
                new = ("v", v[1], og)
            for z in sorted((x, y), reverse=True):
                fs.pop(z)
            if new is not None:
                fs.append(new)
            changed = True
            break
    return poly, tuple(fs)


def tensor_mul(A, B):
    out = []
    for pa, fa in A:
        for pb, fb in B:
            out.append((pmul(pa, pb), fa + fb))
    return out


def full_scalar(terms):
    """Contract each term completely; all indices must be dummy.  Returns poly."""
    tot = {}
    for p, f in terms:
        c, rem = contract(f)
        assert not rem, rem
        tot = padd(tot, pmul(p, c))
    return tot
