"""Reader/evaluator for rank-3 word objects (lift3.py output).

Obj.restrict(x, h) -> {(word, row): (num_eps [Fraction asc], eps_den [int asc], kd Fraction)}
with b = num(eps) / (eps_den(eps) * kd), the same format as the rank<=2 evalobj, so the
rank<=2 physical machinery (to_map_format, laurent_q) is reused unchanged.
x = (s, t13, t14, t23, t24), h = m_H^2/m_t^2; all distinct inputs.
"""

import gzip
import json
from fractions import Fraction as Q


def eps_factor(name):
    a, b = name[4:-1].split("+")
    return int(a), int(b[:-1] if b.endswith("e") else b)


def adapted(x, h, mask=158):
    s, t13, t14, t23, t24 = [Q(v) for v in x]
    h = Q(h)
    if mask == 158:
        return (1 - t14, 1 - t24, h + 2 - s - t13 - t14 - t23 - t24, s, t13, t23)
    return (1 - t13, 1 - t23, h + 2 - s - t13 - t14 - t23 - t24, s, t14, t24)


class Obj:
    def __init__(self, doc):
        self.doc = doc
        self.word = tuple(doc["word"])
        self.kin = {nm: [(tuple(m), int(c)) for m, c in v] for nm, v in doc["kinematic_factor_polynomials"].items()}
        self.rows = doc["rows"]

    def kin_den(self, r, x):
        x = [Q(v) for v in x]
        d = Q(int(r["scale"]))
        for f, e in r["den_exponents"].items():
            if not f.startswith("eps:"):
                acc = Q(0)
                for mon, c in self.kin[f]:
                    t = Q(c)
                    for v, k in zip(x, mon):
                        if k:
                            t *= v ** k
                    acc += t
                d *= acc ** e
        return d

    @staticmethod
    def eps_den_poly(r):
        poly = [1]
        for f, e in r["den_exponents"].items():
            if f.startswith("eps:"):
                a, b = eps_factor(f)
                for _ in range(e):
                    nxt = [0] * (len(poly) + 1)
                    for k, c in enumerate(poly):
                        nxt[k] += a * c
                        nxt[k + 1] += b * c
                    poly = nxt
        return poly

    def num_eps(self, r, x, h):
        z = adapted(x, h, self.doc["mask"])
        pw = [{} for _ in z]
        acc = {}
        for k, c in r["terms"]:
            t = Q(int(c))
            for j, kk in enumerate(k[1:]):
                if kk:
                    if kk not in pw[j]:
                        pw[j][kk] = z[j] ** kk
                    t *= pw[j][kk]
            acc[k[0]] = acc.get(k[0], Q(0)) + t
        deg = max(acc) if acc else 0
        return [acc.get(e, Q(0)) for e in range(deg + 1)]

    def restrict(self, x, h):
        return {(self.word, r["row"]): (self.num_eps(r, x, h), self.eps_den_poly(r), self.kin_den(r, x)) for r in self.rows}

    def at_Q(self, eps, x, h):
        eps = Q(eps)
        out = {}
        for k, (num, den, kd) in self.restrict(x, h).items():
            n = sum((c * eps ** j for j, c in enumerate(num)), Q(0))
            d = sum((c * eps ** j for j, c in enumerate(den)), Q(0))
            out[k] = n / (d * kd)
        return out

    def at_mod(self, eps, x, h, p):
        out = {}
        for k, (num, den, kd) in self.restrict(x, h).items():
            n = sum((c * Q(eps) ** j for j, c in enumerate(num)), Q(0))
            d = sum((c * Q(eps) ** j for j, c in enumerate(den)), Q(0)) * kd
            v = n / d
            out[k] = v.numerator % p * pow(v.denominator % p, -1, p) % p
        return out


def load(path):
    with gzip.open(path, "rt") as f:
        return Obj(json.load(f))
