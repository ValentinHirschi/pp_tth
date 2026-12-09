"""Symbolic D-dimensional Dirac engine (step 1) + numeric 4x4 evaluation (step 2).

Step 1 works on strings of opaque gamma tokens:
  'L'          slashed D-dim loop momentum l (after the Feynman shift k = l - P)
  'P'          slashed shift vector P = sum_t w_t r_t (4-dim)
  'A'          4-dim gamma^alpha (s-channel index, HV)
  other str    slashed fixed 4-dim vector (looked up numerically in step 2)
  int          D-dim Lorentz index (each appears exactly twice -> contracted)
Coefficients are dicts {(m_power, D_power): int}.  Contraction uses
  g^mu X a g_mu = - (g^mu X g_mu) a + 2 a X,   g^mu g_mu = D,
valid for any gamma 'a' (slashed vector, 4-dim or D-dim index) - no trace is taken here.
Loop-momentum pairs: l^{mu1}..l^{mu2r} -> sum over pairings of D-dim metrics (the
(-1/2)^r Gamma(nu-r-D/2) Delta^{D/2-nu+r} weight is applied by the integrator).
"""
from functools import lru_cache
from itertools import product
import numpy as np


def cadd(acc, key, c):
    v = acc.get(key, 0) + c
    if v:
        acc[key] = v
    else:
        acc.pop(key, None)


def cmul(a, b):
    out = {}
    for (m1, d1), c1 in a.items():
        for (m2, d2), c2 in b.items():
            cadd(out, (m1 + m2, d1 + d2), c1 * c2)
    return out


ONE = {(0, 0): 1}
MASS = {(1, 0): 1}


class Expr:
    """sum of coef * string"""

    def __init__(self, terms=None):
        self.t = {} if terms is None else terms

    @staticmethod
    def tok(tok, coef=ONE):
        return Expr({(tok,): dict(coef)})

    @staticmethod
    def scalar(coef=ONE):
        return Expr({(): dict(coef)})

    def __add__(self, o):
        out = {k: dict(v) for k, v in self.t.items()}
        for k, v in o.t.items():
            acc = out.setdefault(k, {})
            for kk, c in v.items():
                cadd(acc, kk, c)
            if not acc:
                del out[k]
        return Expr(out)

    def scale(self, coef):
        return Expr({k: cmul(v, coef) for k, v in self.t.items() if cmul(v, coef)})

    def __neg__(self):
        return self.scale({(0, 0): -1})

    def __sub__(self, o):
        return self + (-o)

    def __mul__(self, o):
        out = {}
        for s1, c1 in self.t.items():
            for s2, c2 in o.t.items():
                acc = out.setdefault(s1 + s2, {})
                for kk, c in cmul(c1, c2).items():
                    cadd(acc, kk, c)
        return Expr({k: v for k, v in out.items() if v})


def prod(exprs):
    e = Expr.scalar()
    for x in exprs:
        e = e * x
    return e


@lru_cache(maxsize=None)
def _C(X):
    """g^mu X g_mu for a tuple of gamma tokens X; returns tuple of ((dpow, coef), string)."""
    if not X:
        return (((1, 1), ()),)
    head, a = X[:-1], X[-1]
    out = {}
    for (dp, c), s in _C(head):
        cadd(out, (s + (a,), dp), -c)
    cadd(out, ((a,) + head, 0), 2)
    return tuple(((dp, c), s) for (s, dp), c in out.items())


def contract_string(s):
    """fully contract all integer (D-dim) index pairs; returns dict string -> {dpow: int}"""
    work = {s: {0: 1}}
    done = {}
    while work:
        s, poly = work.popitem()
        idx = None
        for i, x in enumerate(s):
            if isinstance(x, int):
                j = s.index(x, i + 1)
                idx = (i, j)
                break
        if idx is None:
            acc = done.setdefault(s, {})
            for d, c in poly.items():
                cadd(acc, d, c)
            continue
        i, j = idx
        pre, X, post = s[:i], s[i + 1:j], s[j + 1:]
        for (dp, c), r in _C(X):
            ns = pre + r + post
            acc = work.setdefault(ns, {})
            for d, cc in poly.items():
                cadd(acc, d + dp, cc * c)
    return {k: v for k, v in done.items() if v}


def pairings(positions):
    if not positions:
        yield []
        return
    a = positions[0]
    for k in range(1, len(positions)):
        rest = positions[1:k] + positions[k + 1:]
        for p in pairings(rest):
            yield [(a, positions[k])] + p


def reduce_loop(expr, fresh=1000):
    """Replace L's by pairings, contract everything.  Returns {r: {string: {(mpow,dpow): int}}}"""
    out = {}
    for s, coef in expr.t.items():
        pos = [i for i, x in enumerate(s) if x == 'L']
        if len(pos) % 2:
            continue
        r = len(pos) // 2
        for pr in pairings(pos):
            s2 = list(s)
            for n, (a, b) in enumerate(pr):
                s2[a] = s2[b] = fresh + n
            for cs, dpoly in contract_string(tuple(s2)).items():
                acc = out.setdefault(r, {}).setdefault(cs, {})
                for (mp, dp0), c in coef.items():
                    for dp, c2 in dpoly.items():
                        cadd(acc, (mp, dp0 + dp), c * c2)
    return out


# ---------------- step 2: numeric 4x4 Dirac matrices ----------------
I2 = np.eye(2)
SIG = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], complex)]
G0 = np.block([[I2, 0 * I2], [0 * I2, -I2]]).astype(complex)
GAM = [G0] + [np.block([[0 * I2, s], [-s, 0 * I2]]) for s in SIG]   # gamma^mu (upper)
METRIC = np.diag([1.0, -1.0, -1.0, -1.0])


def slash(p):
    p = np.asarray(p)
    return GAM[0] * p[0] - GAM[1] * p[1] - GAM[2] * p[2] - GAM[3] * p[3]


def mdot(a, b):
    return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]


def evaluate_tables(red, vecs, rlist, R_alpha, mval):
    """red: output of reduce_loop.  vecs: token -> 4-vector.  rlist: tokens of r_t (P = sum w_t r_t).
    R_alpha: list of 4 matrices (closing the trace; index alpha lower via L_{alpha beta}).
    Returns {r: {mono(tuple exps): np.array over D powers (complex)}}."""
    n = len(rlist)
    mats = {k: slash(v) for k, v in vecs.items()}
    rm = [slash(vecs[t]) for t in rlist]
    out = {}
    for r, strings in red.items():
        tab = out.setdefault(r, {})
        for s, coef in strings.items():
            # scalar coefficient as D-poly
            if not coef:
                continue
            dmax = max(dp for (_, dp) in coef)
            cD = np.zeros(dmax + 1, complex)
            for (mp, dp), c in coef.items():
                cD[dp] += c * mval ** mp
            if not np.any(cD):
                continue
            ppos = [i for i, x in enumerate(s) if x == 'P']
            apos = s.index('A')
            for assign in product(range(n), repeat=len(ppos)):
                mono = [0] * n
                for t in assign:
                    mono[t] += 1
                seq = []
                it = iter(assign)
                for x in s:
                    if x == 'P':
                        seq.append(rm[next(it)])
                    elif x == 'A':
                        seq.append(None)
                    else:
                        seq.append(mats[x])
                left = np.eye(4, dtype=complex)
                for M in seq[:apos]:
                    left = left @ M
                right = np.eye(4, dtype=complex)
                for M in seq[apos + 1:]:
                    right = right @ M
                val = 0j
                for a in range(4):
                    val += np.trace(left @ GAM[a] @ right @ R_alpha[a])
                key = tuple(mono)
                arr = tab.get(key)
                if arr is None or len(arr) < len(cD):
                    na = np.zeros(max(len(cD), 0 if arr is None else len(arr)), complex)
                    if arr is not None:
                        na[:len(arr)] += arr
                    arr = na
                arr[:len(cD)] += val * cD
                tab[key] = arr
    return out
