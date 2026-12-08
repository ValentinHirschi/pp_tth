"""Sparse Laporta elimination for the five-slot one-loop fractional-line family.

Generic coefficient arithmetic: exact Fractions at a finite rational regulator,
or exact truncated Laurent series.  Slots 0-3 are integer powers (A,N,B,C),
slot 4 is the fractional power f+eps of Ft.
"""

from itertools import product

from sector87_family import IBP, scaleless


def fkey(f):
    return 2 * f - 1 if f >= 1 else -2 * f


def weight(idx):
    outer, f = idx[:4], idx[4]
    lines = sum(a > 0 for a in outer)
    dots = sum(a - 1 for a in outer if a > 0)
    numer = sum(-a for a in outer if a < 0)
    return (lines, dots + numer + fkey(f), dots, numer, fkey(f), idx)


def is_zero(x):
    return x == 0


def seeds(targets):
    """Per-sector envelopes (dots, numerators, fmin, fmax) of the requested integrals."""
    sectors = {}
    for idx in targets:
        s = tuple(a > 0 for a in idx[:4])
        e = sectors.setdefault(s, [0, 0, 10**9, -(10**9)])
        outer = idx[:4]
        e[0] = max(e[0], sum(a - 1 for a in outer if a > 0))
        e[1] = max(e[1], sum(-a for a in outer if a < 0))
        e[2] = min(e[2], idx[4])
        e[3] = max(e[3], idx[4])
    # Every subsector of a requested sector inherits its envelope, so reductions
    # never depend on which lower-sector integrals happen to be requested.
    for s, e in list(sectors.items()):
        for sub in product(*((False, True) if on else (False,) for on in s)):
            t = sectors.setdefault(sub, [0, 0, 10**9, -(10**9)])
            t[0], t[1] = max(t[0], e[0]), max(t[1], e[1])
            t[2], t[3] = min(t[2], e[2]), max(t[3], e[3])
    return sectors


def generate(sectors, extra_dots=0, extra_numer=0, frange=(0, 0)):
    out = set()
    for s, (dots, numer, fmin, fmax) in sectors.items():
        dots += extra_dots
        numer += extra_numer
        ranges = [range(1, 2 + dots) if on else range(-numer, 1) for on in s]
        for outer in product(*ranges):
            if sum(a - 1 for a in outer if a > 0) > dots:
                continue
            if sum(-a for a in outer if a < 0) > numer:
                continue
            # The masters sit at f=0 and f=1, so every sector is seeded there too.
            for f in range(min(fmin, 0) - frange[0], max(fmax, 1) + frange[1] + 1):
                idx = (*outer, f)
                if not scaleless(idx):
                    out.add(idx)
    return out


class Laporta:
    def __init__(self, kin, eps):
        self.ibp = IBP(kin)
        self.eps = eps
        self.pivots = {}
        self.divisions = 0

    def reduce_row(self, row):
        row = dict(row)
        while True:
            hits = [k for k in row if k in self.pivots]
            if not hits:
                return row
            k = max(hits, key=weight)
            c = row.pop(k)
            for j, v in self.pivots[k].items():
                t = c * v
                if j in row:
                    s = row[j] + t
                    if is_zero(s):
                        del row[j]
                    else:
                        row[j] = s
                else:
                    row[j] = t

    def add(self, row):
        row = {k: v for k, v in row.items() if not is_zero(v)}
        row = self.reduce_row(row)
        if not row:
            return False
        p = max(row, key=weight)
        inv = 1 / row.pop(p)
        self.divisions += 1
        self.pivots[p] = {k: -v * inv for k, v in row.items()}
        return True

    def run(self, seed_set):
        for seed in sorted(seed_set, key=weight):
            for eq in self.ibp.equation(seed, self.eps):
                self.add(eq)

    def solve(self, target):
        if not hasattr(self, "_done"):
            self._done = {}
        return self._resolve(target)

    def _resolve(self, k):
        if k in self._done:
            return self._done[k]
        if k not in self.pivots:
            self._done[k] = {k: 1}
            return self._done[k]
        out = {}
        for j, v in self.pivots[k].items():
            for m, w in self._resolve(j).items():
                t = v * w
                if m in out:
                    s = out[m] + t
                    if is_zero(s):
                        del out[m]
                    else:
                        out[m] = s
                else:
                    out[m] = t
        self._done[k] = out
        return out
