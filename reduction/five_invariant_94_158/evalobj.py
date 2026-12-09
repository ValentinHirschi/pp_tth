"""Exact point evaluation and fixed-chart restriction of the symbolic-h objects."""

from dataclasses import dataclass
from fractions import Fraction as Q
from functools import cache
from math import prod

import numpy as np

from shared import VARS, features, read_json

# isort: split
from sector213_rational import peval, pmul


def eps_factor(name):
    return tuple(map(int, name.removeprefix("eps:").removesuffix("e").split("+")))


@cache
def eps_denominator(factors):
    den = [1]
    for name, power in factors:
        for _ in range(power):
            den = pmul(den, eps_factor(name))
    return tuple(map(int, den))


@dataclass
class Entry:
    key: tuple
    factors: dict
    scale: int
    powers: np.ndarray
    coefficients: np.ndarray

    @classmethod
    def parse(cls, row):
        word, canonical_row, factors, scale, terms = row
        terms = np.asarray(terms, dtype=np.int64)
        powers = terms[:, :-1]
        if powers.shape[1] != 7 or powers.min() < 0 or powers.max() > 255:
            raise ValueError("invalid exponents in symbolic-h numerator")
        return cls(
            (tuple(word), canonical_row), factors, int(scale), powers.astype(np.uint8), terms[:, -1].copy()
        )


class Object:
    """All coefficient keys are (native 11-index word, one-based published T1 row)."""

    def __init__(self, metadata, entries):
        if metadata["schema"] != "ttH-five-invariant-s94-158-block-v1" or metadata["variables"] != [
            "eps",
            "h",
            *VARS,
        ]:
            raise ValueError("expected a symbolic-h five-invariant reduction object")
        self.metadata = metadata
        self.mask = metadata["mask"]
        self.entries = entries
        self.keys = [entry.key for entry in entries]
        if len(set(self.keys)) != len(self.keys):
            raise ValueError("duplicate word/row")
        self.words = {w for w, _ in self.keys}
        self.kin = metadata["kinematic_factors"]
        self.eps_den = []
        self.kin_factors = []
        for entry in entries:
            self.eps_den.append(
                eps_denominator(tuple((k, n) for k, n in entry.factors.items() if k.startswith("eps:")))
            )
            self.kin_factors.append([(k, n) for k, n in entry.factors.items() if not k.startswith("eps:")])

        # Most entries share kinematic monomials. Evaluate each distinct monomial once per chart.
        # Six unsigned one-byte powers fit losslessly in a uint64.
        shifts = np.arange(6, dtype=np.uint64) * 8
        codes = [np.sum(e.powers[:, 1:].astype(np.uint64) << shifts, axis=1) for e in entries]
        unique, inverse = np.unique(np.concatenate(codes), return_inverse=True)
        self.kin_powers = ((unique[:, None] >> shifts) & 255).astype(np.uint8)
        offsets = np.cumsum([len(e.coefficients) for e in entries])[:-1]
        self.monomials = np.split(inverse, offsets)
        self.max_kin_degrees = [int(v) for v in self.kin_powers.max(axis=0)]
        self.eps_groups = []
        for entry in entries:
            powers = entry.powers[:, 0]
            if np.any(powers[1:] < powers[:-1]):
                raise ValueError("numerator terms must be sorted by epsilon degree")
            starts = np.r_[0, np.flatnonzero(powers[1:] != powers[:-1]) + 1]
            self.eps_groups.append((powers[starts], starts))

    def _kin_values(self, x, h, prime=None):
        if len(x) != 5:
            raise ValueError("expected (s,t13,t14,t23,t24)")
        vals = list(map(Q, (h, *x)))
        if prime is None:
            # Common denominator for every monomial in h and the five invariants.
            denom = prod(v.denominator**k for v, k in zip(vals, self.max_kin_degrees))
            tables = [
                [v.numerator**j * v.denominator ** (k - j) for j in range(k + 1)]
                for v, k in zip(vals, self.max_kin_degrees)
            ]
            mon = np.ones(len(self.kin_powers), dtype=object)
        else:
            if prime < 2:
                raise ValueError("modular evaluation requires a positive prime")
            vals = [(v.numerator * pow(v.denominator, -1, prime)) % prime for v in vals]
            denom = 1
            tables = [[pow(v, j, prime) for j in range(k + 1)] for v, k in zip(vals, self.max_kin_degrees)]
            # Residue products fit signed int64 below 2^31. Larger primes use Python integers.
            mon = np.ones(len(self.kin_powers), dtype=np.int64 if prime < 2**31 else object)
        for i, tab in enumerate(tables):
            mon *= np.asarray(tab, dtype=mon.dtype)[self.kin_powers[:, i]]
            if prime is not None:
                mon %= prime
        # Kinematic denominator factors are polynomials only in x.
        xvals = vals[1:]
        kin = {
            name: sum(c * prod(v**k for v, k in zip(xvals, ex) if k) for ex, c in terms)
            for name, terms in self.kin.items()
        }
        return mon, denom, kin

    def restrict(self, x, h):
        """Return (ascending epsilon numerator, ascending epsilon denominator, kinematic denominator) per key."""
        mon, common, kin = self._kin_values(x, h)
        out = {}
        for i, e in enumerate(self.entries):
            powers, starts = self.eps_groups[i]
            sums = np.add.reduceat(mon[self.monomials[i]] * e.coefficients, starts)
            num = [Q(0)] * (int(powers[-1]) + 1)
            for j, total in zip(powers, sums):
                num[j] = Q(int(total), common)
            kd = e.scale * prod(kin[name] ** k for name, k in self.kin_factors[i])
            if not kd:
                raise ZeroDivisionError(f"kinematic denominator vanishes for {e.key}")
            out[e.key] = (num, self.eps_den[i], kd)
        return out

    def at_Q(self, eps, x, h):
        """Evaluate over Q, with integer, Fraction or rational-string coordinates."""
        eps = Q(eps)
        return {
            key: peval(num, eps) / (kd * peval(den, eps))
            for key, (num, den, kd) in self.restrict(x, h).items()
        }

    def numerators_mod(self, eps, x, prime, h):
        """Evaluate primitive numerators even on a denominator hypersurface."""
        mon, _, kin = self._kin_values(x, h, prime)
        eps = Q(eps)
        ev = eps.numerator * pow(eps.denominator, -1, prime) % prime
        values = {}
        for i, entry in enumerate(self.entries):
            powers, starts = self.eps_groups[i]
            coefficients = entry.coefficients if prime < 2**31 else entry.coefficients.astype(object)
            terms = (mon[self.monomials[i]] * (coefficients % prime)) % prime
            sums = np.add.reduceat(terms, starts)
            values[entry.key] = sum(int(s) * pow(ev, int(j), prime) for j, s in zip(powers, sums)) % prime
        return values, kin, ev

    def at_mod(self, eps, x, prime, h):
        """Evaluate rational inputs in GF(prime), away from denominator roots."""
        out, kin, ev = self.numerators_mod(eps, x, prime, h)
        for entry in self.entries:
            den = entry.scale
            for name, k in entry.factors.items():
                if name.startswith("eps:"):
                    a, b = eps_factor(name)
                    factor = a + b * ev
                else:
                    factor = kin[name]
                den = den * pow(factor, k, prime) % prime
            out[entry.key] = out[entry.key] * pow(den, -1, prime) % prime
        return out


def load(path, rank=None):
    doc = read_json(path)
    rows = doc.pop("entries")
    if len(rows) != doc["entries_count"] or sum(len(e[4]) for e in rows) != doc["terms"]:
        raise ValueError("object extent differs from header")
    return Object(
        doc, [Entry.parse(row) for row in rows if rank is None or features(row[0], doc["mask"])[2] <= rank]
    )
