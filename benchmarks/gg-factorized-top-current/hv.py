"""'t Hooft-Veltman one-loop numerator algebra with four-dimensional external data.

A loop block is a sum of terms.  Each term is
    coef * (Dirac string or trace) * product of scalar factors
with the loop momentum k entering linearly through vector expressions VE = (a, v): a*k + v,
v a contravariant complex four-vector.  Lorentz labels are D-dimensional and occur exactly twice.

After the Feynman-parameter shift k = l + P, the l-polynomial is reduced with
    l^mu l^nu -> g_D^{mu nu} (the factor l^2/D is absorbed in the l-integral)
and odd powers dropped.  D-dimensional contractions are split as g_D = g_4 + g_hat.  In the
tensor-product representation gamma_hat^j = gamma5 (x) Gamma^j, a hat label replaces both of its
gamma slots by gamma5 and multiplies by the contracted Clifford word in n = D - 4 dimensions,
which is a polynomial in n.  Every external vector is four-dimensional, so a hat component
survives only between two gamma slots (or as the trace of a metric, D = 4 + n).

Element kinds in a string:
  ('M', mat)            constant 4x4 matrix
  ('P', VE, m)          slash(VE) + m
  ('S', VE)             slash(VE)
  ('G', lab)            gamma^lab
Scalar factor kinds:
  ('VV', VE, VE)        dot product
  ('VI', VE, lab)       VE^lab
  ('II', lab, lab)      metric
  ('VVm', VE, m2)       VE.VE - m2  (an inverse propagator used as a numerator)
"""
from functools import lru_cache
import itertools

import numpy as np

from kin import GAM, ONE, METRIC

G5 = 1j * GAM[0] @ GAM[1] @ GAM[2] @ GAM[3]
GLOW = [METRIC[m, m] * GAM[m] for m in range(4)]  # gamma_mu (lower index)


def slash(v):
    return GAM[0] * v[0] - GAM[1] * v[1] - GAM[2] * v[2] - GAM[3] * v[3]


def mdot(a, b):
    return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]


# ------------------------------------------------------------------ polynomials in n = D - 4
def padd(a, b):
    n = max(len(a), len(b))
    out = [0] * n
    for i, x in enumerate(a):
        out[i] = out[i] + x
    for i, x in enumerate(b):
        out[i] = out[i] + x
    return out


def pmul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] = out[i + j] + x * y
    return out


@lru_cache(None)
def clifford_word(word):
    """Fully contracted Clifford word Gamma_{w0} Gamma_{w1} ... (labels as small ints, each twice)
    in n dimensions with {G_a, G_b} = 2 g_ab, g_a^a = n.  Returns polynomial coefficients in n."""
    if not word:
        return (1,)
    return tuple(_move((), word[0], word[1:]))


def _move(prefix, a, suffix):
    """Value of prefix + (a,) + suffix with a's partner inside suffix; moves G_a to the right."""
    b = suffix[0]
    if b == a:  # G_a G^a = n
        return pmul([0, 1], list(clifford_word(_canon(prefix + suffix[1:]))))
    # G_a G_b = -G_b G_a + 2 g_ab
    t1 = [-x for x in _move(prefix + (b,), a, suffix[1:])]
    rest = tuple(a if x == b else x for x in prefix + suffix[1:])
    t2 = [2 * x for x in clifford_word(_canon(rest))]
    return padd(t1, t2)


def _canon(word):
    m = {}
    out = []
    for x in word:
        if x not in m:
            m[x] = len(m)
        out.append(m[x])
    return tuple(out)


# ------------------------------------------------------------------ term reduction
class Term:
    __slots__ = ("coef", "string", "scalars")

    def __init__(self, coef, string, scalars):
        self.coef = coef
        self.string = string
        self.scalars = scalars


def _split_ve(ve, P):
    """(a, v) -> (l-coefficient, constant four-vector) after k = l + P."""
    a, v = ve
    return a, (a * P + v) if a else v


def reduce_terms(terms, P, mode, sandwich=None):
    """Reduce a block at shift P.

    mode: 'string' (open Dirac string -> 4x4 matrix), 'trace' (closed fermion loop -> scalar),
          'scalar' (no Dirac algebra).
    Returns {j: {p: value}} with j in (0, 2) the power of l and p the power of n = D-4."""
    out = {0: {}, 2: {}}
    for t in terms:
        # each l-capable factor becomes a list of alternatives (lpow, payload)
        alts_s = []
        for el in t.string:
            k = el[0]
            if k == "M" or k == "G":
                alts_s.append([(0, el)])
            elif k == "S":
                a, c = _split_ve(el[1], P)
                al = [(0, ("M", slash(c)))]
                if a:
                    al.append((1, ("L", a)))
                alts_s.append(al)
            elif k == "P":
                a, c = _split_ve(el[1], P)
                al = [(0, ("M", slash(c) + el[2] * ONE))]
                if a:
                    al.append((1, ("L", a)))
                alts_s.append(al)
            else:
                raise ValueError(k)
        alts_c = []
        for sc in t.scalars:
            k = sc[0]
            if k == "VV":
                a1, c1 = _split_ve(sc[1], P)
                a2, c2 = _split_ve(sc[2], P)
                al = [(0, ("C", mdot(c1, c2)))]
                if a1:
                    al.append((1, ("Ld", a1, c2)))
                if a2:
                    al.append((1, ("Ld", a2, c1)))
                if a1 and a2:
                    al.append((2, ("LL", a1 * a2)))
                alts_c.append(al)
            elif k == "VVm":
                a1, c1 = _split_ve(sc[1], P)
                al = [(0, ("C", mdot(c1, c1) - sc[2]))]
                if a1:
                    al.append((1, ("Ld", 2 * a1, c1)))
                    al.append((2, ("LL", a1 * a1)))
                alts_c.append(al)
            elif k == "VI":
                a1, c1 = _split_ve(sc[1], P)
                al = [(0, ("VI", c1, sc[2]))]
                if a1:
                    al.append((1, ("Li", a1, sc[2])))
                alts_c.append(al)
            elif k == "II":
                alts_c.append([(0, sc)])
            elif k == "C":
                alts_c.append([(0, sc)])
            else:
                raise ValueError(k)
        for choice in itertools.product(*(alts_s + alts_c)):
            lp = sum(c[0] for c in choice)
            if lp not in (0, 2):
                continue
            items = [c[1] for c in choice]
            ns = len(alts_s)
            string = items[:ns]
            scal = items[ns:]
            coef = t.coef
            # pair the two l-slots (if any) into a fresh label "LP"
            if lp == 2:
                newstr, newsc = [], []
                for el in string:
                    if el[0] == "L":
                        coef *= el[1]
                        newstr.append(("G", "LP"))
                    else:
                        newstr.append(el)
                for sc in scal:
                    if sc[0] == "Ld":
                        coef *= sc[1]
                        newsc.append(("VI", sc[2], "LP"))
                    elif sc[0] == "Li":
                        coef *= sc[1]
                        newsc.append(("II", sc[2], "LP"))
                    elif sc[0] == "LL":
                        coef *= sc[1]
                        newsc.append(("II", "LP", "LP"))
                    else:
                        newsc.append(sc)
                string, scal = newstr, newsc
            val = _contract(coef, string, scal, mode)
            for p, x in enumerate(val):
                if isinstance(x, (int, float)) and x == 0:
                    continue
                out[lp][p] = out[lp].get(p, 0) + x
    return out


def _contract(coef, string, scal, mode):
    """Contract all labels; returns polynomial in n with matrix/scalar coefficients."""
    poly = [1]
    string = list(string)
    scal = list(scal)
    # 1. metrics
    changed = True
    while changed:
        changed = False
        for i, sc in enumerate(scal):
            if sc[0] == "II":
                a, b = sc[1], sc[2]
                del scal[i]
                if a == b:
                    poly = pmul(poly, [4, 1])
                else:
                    string = [("G", a) if (el[0] == "G" and el[1] == b) else el for el in string]
                    scal = [_rename(x, b, a) for x in scal]
                changed = True
                break
    # 2. four-vectors on labels
    changed = True
    while changed:
        changed = False
        for i, sc in enumerate(scal):
            if sc[0] == "VI":
                c, a = sc[1], sc[2]
                del scal[i]
                hit = False
                for j, s2 in enumerate(scal):
                    if s2[0] == "VI" and s2[2] == a:
                        scal[j] = ("C", mdot(c, s2[1]))
                        hit = True
                        break
                if not hit:
                    for j, el in enumerate(string):
                        if el[0] == "G" and el[1] == a:
                            string[j] = ("M", slash(c))
                            hit = True
                            break
                assert hit, f"dangling label {a}"
                changed = True
                break
    const = coef
    for sc in scal:
        assert sc[0] == "C", sc
        const = const * sc[1]
    labels = []
    for el in string:
        if el[0] == "G" and el[1] not in labels:
            labels.append(el[1])
    # 3. gamma-gamma contractions: four-dimensional part or hat part per label
    res = [0] * 1
    for hats in itertools.product((False, True), repeat=len(labels)):
        hatset = {lab for lab, h in zip(labels, hats) if h}
        word = _canon(tuple(el[1] for el in string if el[0] == "G" and el[1] in hatset))
        cw = list(clifford_word(word))
        four = [lab for lab in labels if lab not in hatset]
        acc = None
        for mus in itertools.product(range(4), repeat=len(four)):
            asg = dict(zip(four, mus))
            sign = 1.0
            for m in mus:
                sign *= METRIC[m, m]
            seen = set()
            mats = []
            for el in string:
                if el[0] == "M":
                    mats.append(el[1])
                elif el[1] in hatset:
                    mats.append(G5)
                else:
                    m = asg[el[1]]
                    if el[1] in seen:
                        mats.append(GLOW[m] * METRIC[m, m])  # gamma^mu ... gamma_mu with sign in 'sign'
                    else:
                        mats.append(GAM[m])
                        seen.add(el[1])
            # Sum_mu gamma^mu X gamma_mu = Sum_mu g_mumu gamma^mu X gamma^mu; we placed gamma^mu
            # at the first slot and gamma_mu * g_mumu = gamma^mu at the second, then multiply sign.
            M = ONE.copy()
            for x in mats:
                M = M @ x
            if mode == "trace":
                M = np.trace(M)
            elif mode == "scalar":
                M = 1.0 + 0j
            v = sign * M
            acc = v if acc is None else acc + v
        if acc is None:
            continue
        term = [x * acc for x in cw]
        res = padd(res, term) if not (len(res) == 1 and isinstance(res[0], int)) else term
    if mode == "scalar" and not labels:
        res = [1.0 + 0j]
    return [const * x for x in pmul(poly, res)]


def _rename(sc, b, a):
    k = sc[0]
    if k == "II":
        return ("II", a if sc[1] == b else sc[1], a if sc[2] == b else sc[2])
    if k == "VI":
        return ("VI", sc[1], a if sc[2] == b else sc[2])
    return sc
