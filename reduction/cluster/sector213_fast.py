"""Fast exact contraction K_r = sum_w W_w S_{w,r} (replaces the Laurent loop).

The previous driver expanded every weight W_w = N_w(eps)/(den * D_w(eps)) into a
Fraction Laurent series and multiplied it with the nine series S_{w,r}, once per
column and subset (302 s for 19 columns x 5 subsets).  Three exact, purely
algebraic rearrangements remove almost all of that work:

  1. D_w (the product of ordinary-IBP pivot factors left after packing) is the
     same for every column, so T_{w,r} = S_{w,r}/D_w is formed once per word.
  2. The signed result needs K_r only through eps^0 (orders -4..0 times T1
     weights 0..4), and N_w is a polynomial, so T_{w,r} is truncated at eps^0.
     The tracked precision of every product is still checked to reach eps^0.
  3. All T_{w,r} are put over one global integer denominator and each column's
     numerators over the lcm of their scales, so the sum over words is a pure
     integer accumulation; subsets are contracted only on disjoint word sets
     and added afterwards.

The result is returned as exact Laurent objects (orders <= 0, prec = 1), the
same interface signed_series() checks and consumes.
"""

from fractions import Fraction as Q
from math import lcm

from reduce_shared_triangle_chain import convolve

from sector213_rational import Laurent, rational_laurent

TOP = 0  # highest regulator order of K that the signed sum uses


class Prepared:
    def __init__(self, S_by_word, factors, nrows):
        self.S = S_by_word
        self.factors = factors
        self.nrows = nrows
        self._raw = {}

    def _T(self, w, powers):
        key = (w, tuple(powers))
        if key in self._raw:
            return self._raw[key]
        den = [1]
        for f, n in zip(self.factors, powers, strict=True):
            for _ in range(n):
                den = convolve(den, f)
        inv = rational_laurent([Q(1)], [Q(x) for x in den], Laurent.CAP)
        rows = []
        for s in self.S[w]:
            if not s.c:
                rows.append(None)
                continue
            t = s * inv
            if t.prec <= TOP:
                raise ValueError(f"{w}: S/D tracked only below eps^{TOP}")
            hi = min(t.prec - 1, TOP)
            rows.append((t.v, [t.coeff(k) for k in range(t.v, hi + 1)], t.prec))
        L = lcm(1, *(c.denominator for r in rows if r for c in r[1]))
        ints = [None if r is None else (r[0], [c.numerator * (L // c.denominator) for c in r[1]], r[2]) for r in rows]
        self._raw[key] = (L, ints)
        return self._raw[key]


def contract_columns(prep, rows, columns, words):
    """Exact K[c] = (K_re, K_im), each a list over T1 rows of Laurent(prec=1).

    rows: packed weights [w, powers, *column pairs]; columns: column indices;
    words: the word subset to contract.
    """
    sel = [r for r in rows if tuple(r[0]) in words]
    T = {tuple(r[0]): prep._T(tuple(r[0]), r[1]) for r in sel}
    Lg = lcm(1, *(T[w][0] for w in T))
    out = {}
    for c in columns:
        parts = []
        for part in (0, 1):
            terms = []
            for r in sel:
                scale, poly = r[2 + c][part]
                if poly:
                    terms.append((tuple(r[0]), scale, poly))
            M = lcm(1, *(s for _, s, _ in terms))
            acc = [dict() for _ in range(prep.nrows)]
            prec = [Laurent.CAP] * prep.nrows
            for w, scale, poly in terms:
                L, trows = T[w]
                mult = (M // scale) * (Lg // L)
                vp = next(i for i, x in enumerate(poly) if x)
                for ri, tr in enumerate(trows):
                    if tr is None:
                        continue
                    v, ints, tprec = tr
                    prec[ri] = min(prec[ri], tprec + vp)
                    a = acc[ri]
                    for i, x in enumerate(poly):
                        if not x:
                            continue
                        xm = x * mult
                        for j, y in enumerate(ints):
                            k = v + i + j
                            if k > TOP:
                                break
                            a[k] = a.get(k, 0) + xm * y
            den = M * Lg
            K = []
            for ri in range(prep.nrows):
                if prec[ri] <= TOP:
                    raise ValueError("contracted series not tracked through eps^0")
                a = acc[ri]
                if not a:
                    K.append(Laurent(0, [], TOP + 1))
                    continue
                lo = min(a)
                K.append(Laurent(lo, [Q(a.get(k, 0), den) for k in range(lo, TOP + 1)], TOP + 1))
            parts.append(K)
        out[c] = tuple(parts)
    return out


def add(K1, K2):
    return tuple([x + y for x, y in zip(a, b, strict=True)] for a, b in zip(K1, K2, strict=True))
