"""[sector126 release copy of checks/native-campaign/s126-outer-next-xy/xy_ibp.py; import renamed only.]

Ordinary IBP and sparse Laporta elimination for the outer X/Y one-loop families.

Index a=(a1,a2,a3,aF,aL) denotes
    int d^Dl/(i pi^(D/2)) P1^-a1 P2^-a2 P3^-a3 F^-(aF+eps) Lin^-aL,
with P1=l^2, P2=(l-P+ptbar)^2-1, P3=(l-pt)^2-1, F=-(l-p1)^2 (X) or -(l-P)^2 (Y),
Lin=s-2 l.p2.  The coefficient field is arbitrary.
"""

from itertools import product

from sector126_family import NV, Outer, padd, pmul, pscale


class Family:
    def __init__(self, kin, family, e):
        self.o = Outer(kin, family)
        self.kin, self.family, self.e = kin, family, e
        F = kin.field
        self.F = F
        k = kin
        # Shift vectors c_i (line momentum l+c_i) in the basis p1,p2,pt,tb; sign sigma_i.
        if family == "X":
            fshift = {"p1": -1}
        else:
            fshift = {"p1": -1, "p2": -1}
        self.quad = {
            0: (1, {}),
            1: (1, {"p1": -1, "p2": -1, "tb": 1}),
            2: (1, {"pt": -1}),
            3: (-1, fshift),
        }
        o = self.o
        # v.l and v.c for v in (l, p1, p2, pt, tb).
        self.vl = {"l": o.l2, **o.ldot}

        def lc(shift):
            out = {}
            for E, c in shift.items():
                out = padd(out, o.ldot[E], F(c))
            return out

        self.vdot = {}
        for v in ("l", "p1", "p2", "pt", "tb"):
            for i, (sig, shift) in self.quad.items():
                if v == "l":
                    poly = padd(o.l2, lc(shift))
                else:
                    const = sum((c * k.sp(v, E) for E, c in shift.items()), start=0 * k.sp("p1", "p1"))
                    poly = padd(o.ldot[v], {(0,) * NV: F(const)} if const else {})
                self.vdot[v, i] = pscale(poly, F(2 * sig))
            # Linear line: v.d(Lin) = -2 v.p2
            if v == "l":
                self.vdot[v, 4] = pscale(o.lp2, F(-2))
            else:
                c = k.sp(v, "p2")
                self.vdot[v, 4] = {(0,) * NV: F(-2 * c)} if c else {}
        self.D = F(4) - 2 * e

    def equations(self, a):
        """Five IBP relations generated from seed a, as dicts index->coefficient."""
        out = []
        F = self.F
        for v in ("l", "p1", "p2", "pt", "tb"):
            row = {}
            if v == "l":
                row[a] = self.D
            for i in range(NV):
                ai = a[i] + self.e if i == 3 else a[i]
                if (i != 3 and a[i] == 0):
                    continue
                coef = -ai if i == 3 else F(-a[i])
                for ex, c in self.vdot[v, i].items():
                    b = list(a)
                    b[i] += 1
                    for j in range(NV):
                        b[j] -= ex[j]
                    b = tuple(b)
                    w = row.get(b)
                    t = coef * c
                    w = t if w is None else w + t
                    if w:
                        row[b] = w
                    else:
                        row.pop(b, None)
            out.append(row)
        return out


def sector(a):
    return (a[0] > 0, a[1] > 0, a[2] > 0, a[4] > 0)


def fkey(f):
    return 2 * f - 1 if f >= 1 else -2 * f


import os

ALTERNATE = os.environ.get("S126_XY_ORDER") == "alternate"


def weight(a):
    if ALTERNATE:
        return weight_alternate(a)
    lines = (a[0] > 0) + (a[1] > 0) + (a[2] > 0) + (a[4] > 0)
    idx = (a[0], a[1], a[2], a[4])
    dots = sum(x - 1 for x in idx if x > 0)
    numer = sum(-x for x in idx if x < 0)
    return (lines, sector(a), dots + numer + fkey(a[3]), dots, numer, fkey(a[3]), a)


class Laporta:
    def __init__(self, zero=None, record=False):
        self.pivots = {}
        self.zero = zero
        self.record = record
        self.used = None

    def reduce_row(self, row):
        pivots = self.pivots
        while True:
            hits = [k for k in row if k in pivots]
            if not hits:
                return row
            k = max(hits, key=weight)
            if self.used is not None:
                self.used.add(k)
            c = row.pop(k)
            for j, v in pivots[k].items():
                t = c * v
                w = row.get(j)
                w = t if w is None else w + t
                if w:
                    row[j] = w
                else:
                    row.pop(j, None)

    def add(self, row):
        """Insert one equation; return (pivot or None, pivots used while reducing it)."""
        row = {k: v for k, v in row.items() if v}
        self.used = set() if self.record else None
        row = self.reduce_row(row)
        used, self.used = self.used, None
        if not row:
            return None, used
        p = max(row, key=weight)
        inv = 1 / row.pop(p)
        self.pivots[p] = {k: -v * inv for k, v in row.items()}
        return p, used

    def resolve(self, k, memo):
        if k in memo:
            return memo[k]
        if k not in self.pivots:
            memo[k] = {k: 1}
            return memo[k]
        out = {}
        for j, v in self.pivots[k].items():
            for m, w in self.resolve(j, memo).items():
                t = v * w
                x = out.get(m)
                x = t if x is None else x + t
                if x:
                    out[m] = x
                else:
                    out.pop(m, None)
        memo[k] = out
        return out


def seeds_for(targets, extra_dots=0, extra_numer=0, frange=(0, 0)):
    """All seeds in the per-sector envelopes of the targets and of every subsector."""
    env = {}
    for a in targets:
        s = sector(a)
        idx = (a[0], a[1], a[2], a[4])
        dots = sum(x - 1 for x in idx if x > 0)
        numer = sum(-x for x in idx if x < 0)
        for sub in product(*[(0, 1) if on else (0,) for on in s]):
            e = env.setdefault(sub, [0, 0, 10**9, -10**9])
            e[0] = max(e[0], dots)
            e[1] = max(e[1], numer + dots)
            e[2] = min(e[2], a[3])
            e[3] = max(e[3], a[3])
    out = set()
    for s, (dots, numer, fmin, fmax) in env.items():
        dots += extra_dots
        numer += extra_numer
        ranges = [range(1, 2 + dots) if on else range(-numer, 1) for on in s]
        for a1, a2, a3, aL in product(*ranges):
            idx = (a1, a2, a3, aL)
            d = sum(x - 1 for x in idx if x > 0)
            n = sum(-x for x in idx if x < 0)
            if d > dots or n > numer:
                continue
            for f in range(fmin - frange[0], fmax + frange[1] + 1):
                out.add((a1, a2, a3, f, aL))
    return out


def weight_alternate(a):
    """Independent ordering: numerators before dots, positive F shifts preferred, reversed ties."""
    lines = (a[0] > 0) + (a[1] > 0) + (a[2] > 0) + (a[4] > 0)
    idx = (a[0], a[1], a[2], a[4])
    dots = sum(x - 1 for x in idx if x > 0)
    numer = sum(-x for x in idx if x < 0)
    f = a[3]
    fk = 2 * (-f) - 1 if f <= -1 else 2 * f
    return (lines, sector(a), dots + numer + fk, numer, dots, fk, tuple(-x for x in a))
