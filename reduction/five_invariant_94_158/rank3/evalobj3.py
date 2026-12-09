"""Readable exact evaluator for the numerator-rank-3 maps of native masks 94 and 158.

Each released object maps one native word w onto the literal T1 rows r of its sector,

    I_w = sum_r b_{w,r}(eps, h, s, t13, t14, t23, t24) * T1[r] / root_r ,

    b_{w,r} = N_{w,r}(z) / ( scale_{w,r} * D_eps(eps) * D_kin(x) ),

with all invariants in units of m_t^2, h = m_H^2/m_t^2 and x = (s, t13, t14, t23, t24).  The
numerator is stored as integer monomials in adapted coordinates z = (eps, a1, a2, a3, r1, r2, r3):

    mask 158: a1 = 1 - t14, a2 = 1 - t24, a3 = h + 2 - s - t13 - t14 - t23 - t24, (r1,r2,r3) = (s, t13, t23)
    mask  94: a1 = 1 - t13, a2 = 1 - t23, a3 = h + 2 - s - t13 - t14 - t23 - t24, (r1,r2,r3) = (s, t14, t24)

This is a unimodular affine change of the six kinematic variables, so eps, h and the five invariants
stay independent.  The denominator is an explicit product of named kinematic polynomials (in
s, t13, t14, t23, t24; only the three rational axes occur) and regulator factors (a + b*eps).  Only
row 16 (158, sqrtG4) or row 14 (94, sqrtG3) carries a root, which lives in T1[r]/root_r; b is rational.

Python 3.11+, standard library only.

    >>> m = load_word(158, (0, 1, 2, 1, 2, 0, -1, 1, 0, 0, -2))
    >>> b = m.at(eps="7/19", h="3/7", s=41, t13=-23, t14=-6, t23=-5, t24=-14)   # {row: Fraction}
    >>> r = m.restrict(h="3/7", x=(41, -23, -6, -5, -14))  # exact rational functions of eps
"""

import gzip
import json
from fractions import Fraction

from shared3 import MASKS, OBJECTS, ROOT_ROW, ROWS, wid


class PoleError(ZeroDivisionError):
    """The requested point lies on a declared denominator surface of the map."""


def adapted(mask, h, x):
    """(h, s, t13, t14, t23, t24) -> (a1, a2, a3, r1, r2, r3) for the given mask."""
    s, t13, t14, t23, t24 = x
    a3 = h + 2 - s - t13 - t14 - t23 - t24
    if mask == 158:
        return (1 - t14, 1 - t24, a3, s, t13, t23)
    if mask == 94:
        return (1 - t13, 1 - t23, a3, s, t14, t24)
    raise ValueError(f"unknown mask {mask}")


def eps_factor(name):
    """'eps:-1+3e' -> (a, b) for the factor a + b*eps."""
    a, b = name[4:].split("+")
    return int(a), int(b.removesuffix("e"))


class Entry:
    """One coefficient b_{w,r}: integer monomials over a scale, named denominator factors."""

    def __init__(self, row):
        self.row = row["row"]
        self.scale = int(row["scale"])
        self.kin = {f: e for f, e in row["den_exponents"].items() if not f.startswith("eps:")}
        self.eps = {eps_factor(f): e for f, e in row["den_exponents"].items() if f.startswith("eps:")}
        self.terms = [(tuple(k), int(c)) for k, c in row["terms"]]

    def eps_denominator(self):
        """Ascending coefficients of prod (a + b eps)^e."""
        poly = [1]
        for (a, b), e in self.eps.items():
            for _ in range(e):
                nxt = [0] * (len(poly) + 1)
                for k, c in enumerate(poly):
                    nxt[k] += a * c
                    nxt[k + 1] += b * c
                poly = nxt
        return poly

    def numerator(self, z, one=1, prime=None):
        """N(eps, z) as ascending coefficients in eps at fixed adapted kinematics z (6 values).
        With `prime`, z are residues and the result is reduced mod prime."""
        powers = [{} for _ in z]
        acc = {}
        for k, c in self.terms:
            t = c * one
            for j, kk in enumerate(k[1:]):
                if kk:
                    p = powers[j]
                    if kk not in p:
                        p[kk] = z[j] ** kk if prime is None else pow(z[j], kk, prime)
                    t *= p[kk]
            if prime is not None:
                t %= prime
            acc[k[0]] = acc.get(k[0], 0) + t
        return [acc.get(e, 0 * one) for e in range(max(acc, default=-1) + 1)]


class WordMap:
    """Exact map of one native word; all arguments may be ints, Fractions or fraction strings."""

    def __init__(self, doc):
        self.mask = doc["mask"]
        self.word = tuple(doc["word"])
        self.wid = doc["wid"]
        self.fit_primes = doc["fit_primes"]
        self.factors = {
            name: [(tuple(m), int(c)) for m, c in poly] for name, poly in doc["kinematic_factor_polynomials"].items()
        }
        self.entries = [Entry(r) for r in doc["rows"]]
        if any(e.row not in ROWS[self.mask] for e in self.entries):
            raise ValueError("row outside the T1 basis of the sector")

    def factor_values(self, x, field=Fraction):
        out = {}
        for name, poly in self.factors.items():
            v = field(0)
            for mon, c in poly:
                t = field(c)
                for xi, k in zip(x, mon):
                    t *= xi**k
                v += t
            out[name] = v
        return out

    def restrict(self, h, x):
        """{row: (numerator in eps, eps denominator, kinematic denominator)}: b = num / (den_eps * kin)."""
        h, x = Fraction(h), tuple(map(Fraction, x))
        z = adapted(self.mask, h, x)
        fv = self.factor_values(x)
        out = {}
        for e in self.entries:
            kd = Fraction(e.scale)
            for name, k in e.kin.items():
                if fv[name] == 0:
                    raise PoleError(f"{self.wid} row {e.row}: kinematic factor {name} vanishes")
                kd *= fv[name] ** k
            out[e.row] = (e.numerator(z, Fraction(1)), e.eps_denominator(), kd)
        return out

    def at(self, eps, h, s, t13, t14, t23, t24):
        """{row: b_{w,r}} as exact Fractions; rows absent from the object are zero."""
        eps = Fraction(eps)
        out = {}
        for row, (num, den, kd) in self.restrict(h, (s, t13, t14, t23, t24)).items():
            d = sum(c * eps**j for j, c in enumerate(den))
            if d == 0:
                raise PoleError(f"{self.wid} row {row}: regulator denominator vanishes at eps={eps}")
            out[row] = sum((c * eps**j for j, c in enumerate(num)), Fraction(0)) / (d * kd)
        return out

    def at_mod(self, eps, h, x, p):
        """{row: b mod p} for integers or Fractions reduced mod the prime p."""

        def red(v):
            v = Fraction(v)
            return v.numerator % p * pow(v.denominator, -1, p) % p

        e, x = red(eps), tuple(red(v) for v in x)
        z = [v % p for v in adapted(self.mask, red(h), x)]
        fv = {name: val % p for name, val in self.factor_values(x, field=int).items()}
        out = {}
        for en in self.entries:
            num = sum(c * pow(e, j, p) for j, c in enumerate(en.numerator(z, prime=p))) % p
            den = sum(c * pow(e, j, p) for j, c in enumerate(en.eps_denominator())) * en.scale % p
            for name, k in en.kin.items():
                den = den * pow(fv[name], k, p) % p
            if den == 0:
                raise PoleError(f"{self.wid} row {en.row}: denominator vanishes mod {p}")
            out[en.row] = num * pow(den, -1, p) % p
        return out

    def root(self, row):
        r, label = ROOT_ROW[self.mask]
        return label if row == r else "1"


def load_word(mask, word):
    path = OBJECTS / str(mask) / f"{word if isinstance(word, str) else wid(word)}.json.gz"
    with gzip.open(path, "rt") as f:
        return WordMap(json.load(f))


class Block:
    """All (or selected) rank-3 words of one mask; keys are (word, row) as in the rank <= 2 reader."""

    def __init__(self, mask, words=None):
        if mask not in MASKS:
            raise ValueError(f"mask must be one of {MASKS}")
        self.mask = mask
        paths = sorted((OBJECTS / str(mask)).glob("*.json.gz"))
        if words is not None:
            keep = {w if isinstance(w, str) else wid(w) for w in words}
            paths = [p for p in paths if p.name[: -len(".json.gz")] in keep]
            if len(paths) != len(keep):
                raise ValueError("unknown word requested")
        self.maps = {}
        for p in paths:
            with gzip.open(p, "rt") as f:
                m = WordMap(json.load(f))
            self.maps[m.word] = m
        self.words = set(self.maps)
        self.keys = {(w, e.row) for w, m in self.maps.items() for e in m.entries}

    def restrict(self, x, h):
        """Signature of the rank <= 2 evalobj: {(word, row): (num_eps, den_eps, kin_den)}."""
        return {(w, r): v for w, m in self.maps.items() for r, v in m.restrict(h, x).items()}

    def at_Q(self, eps, x, h):
        return {(w, r): v for w, m in self.maps.items() for r, v in m.at(eps, h, *x).items()}

    def at_mod(self, eps, x, p, h):
        return {(w, r): v for w, m in self.maps.items() for r, v in m.at_mod(eps, h, x, p).items()}


def load(mask, words=None):
    return Block(mask, words)
