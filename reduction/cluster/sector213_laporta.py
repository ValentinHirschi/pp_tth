"""Sparse Laporta elimination for the one-loop fractional-line family.

The coefficient arithmetic is generic: the same code runs with Fractions at a
finite rational regulator, or with exact truncated Laurent series in eps.
"""

from itertools import product

from sector213_family import IBP, scaleless


def fkey(f):
    # f=0 and f=1 are the simplest fractional powers, then -1, 2, -2, ...
    return 2 * f - 1 if f >= 1 else -2 * f


def weight(idx):
    aA, aB, aC, f, aN = idx
    outer = (aA, aB, aC)
    lines = sum(a > 0 for a in outer)
    dots = sum(a - 1 for a in outer if a > 0)
    numer = sum(-a for a in outer if a < 0) - aN
    return (lines, dots + numer + fkey(f), dots, numer, fkey(f), idx)


def is_zero(x):
    return x == 0


def seeds(targets):
    """All seeds inside the per-sector envelope of the requested integrals."""
    out = set()
    sectors = {}
    for idx in targets:
        s = tuple(a > 0 for a in idx[:3])
        e = sectors.setdefault(s, [0, 0, 10**9, -(10**9), 0])
        outer = idx[:3]
        e[0] = max(e[0], sum(a - 1 for a in outer if a > 0))
        e[1] = max(e[1], sum(-a for a in outer if a < 0) - idx[4])
        e[2] = min(e[2], idx[3])
        e[3] = max(e[3], idx[3])
        e[4] = max(e[4], -idx[4])
    return sectors


def generate(sectors, extra_dots=0, extra_numer=0, frange=(0, 0)):
    out = set()
    for s, (dots, numer, fmin, fmax, nmax) in sectors.items():
        dots += extra_dots
        numer += extra_numer
        ranges = []
        for on in s:
            ranges.append(range(1, 2 + dots) if on else range(-numer, 1))
        for outer in product(*ranges):
            d = sum(a - 1 for a in outer if a > 0)
            if d > dots:
                continue
            nm = sum(-a for a in outer if a < 0)
            for aN in range(-numer, 1):
                if nm - aN > numer:
                    continue
                for f in range(fmin - frange[0], fmax + frange[1] + 1):
                    idx = (*outer, f, aN)
                    if not scaleless(idx):
                        out.add(idx)
    return out


class Laporta:
    def __init__(self, kin, eps):
        self.ibp = IBP(kin)
        self.eps = eps
        self.pivots = {}  # pivot integral -> {other: coeff}, meaning I = sum
        self.divisions = 0

    def reduce_row(self, row):
        """Substitute known pivots until no pivot integral remains."""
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
        """Fully reduce one integral; memoized back substitution."""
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
