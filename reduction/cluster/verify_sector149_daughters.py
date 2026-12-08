"""Independent physical test of the 394 induced sector-149 daughters.

Native sector 149 keeps the four denominators (order A, B, K, C)

    A=(l-P)^2, B=(l-pt)^2-1, K=(k-p1)^2, C=(k-l)^2,

with P=p1+p2, word slots 0, 7, 4, 2 of the native D0937/D0496 routing. The
remaining slots are numerators: 1:l^2, 3:(k-l+p2)^2, 5:k^2, 6:(l-P+pbar)^2-1,
8:k.pt, 9:k.pbar, 10:l.p2. All denominators are q^2-m^2+i0 and every loop has
the measure d^Dk/(i pi^(D/2)), D=4-2 eps, m_t=mu=1.

The construction deliberately avoids Schwinger sources and Appell functions.

* Tensor algebra: momentum-space Feynman parameters. The massless k bubble is
  shifted, k=p1+L+u x with x=l-p1, and its tensor moments are taken by explicit
  metric pairings. Powers of x^2 are absorbed into the fractional line
  (-x^2-i0)^(-nu). The outer triangle in l is shifted, l=M+R, and its moments are
  taken in the same way. Each monomial is homogenised for Cheng-Wu separately.
* Branch: the outer second Symanzik polynomial is x2 (x2 + c1 x1 + c3 x3) with
  c1=1-(P-pt)^2<0 (the open ptbar+H cut) and c3=1-t13. Route A integrates x1 over
  [0,inf) in closed form, giving a Gauss function at 1-c1/K>1. Its +i0 boundary
  value is written with the 1/z connection formula and explicit phases exp(+i pi a).
  The last parameter x2 is integrated numerically; endpoint powers with eps are
  continued analytically through Cauchy-sampled endpoint Taylor series.
  Route B integrates x2 over [0,inf) instead and integrates x1 numerically on a
  complex contour above the interior branch point, as a separate finite-eps check.
* Laurent coefficients come from a circle of complex regulator values.

Run Python with -B. The script only reads repository data and writes to the
output directory given on the command line.
"""

import argparse
import gzip
import hashlib
import json
import multiprocessing
import sys
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial
from pathlib import Path
from time import perf_counter

import mpmath as mp

ROOT = Path(__file__).resolve().parents[2]
FIX = ROOT / "reduction/fixtures"
POINT_FILES = {
    "500_GeV": ROOT / "benchmarks/two-loop-D0937-planar-daughters.json",
    "fixed_mass_paper1": ROOT / "benchmarks/two-loop-D0937-fixed-mass-paper1-T1.json",
}
RATIONAL_H = Q(125) ** 2 / Q("173.3") ** 2
SECTOR_SLOTS = (0, 2, 4, 7)
EXTERNAL = ("p1", "p2", "pt", "pb")


# --------------------------------------------------------------------------
# Inputs
# --------------------------------------------------------------------------


def mask(word):
    return sum(1 << i for i, power in enumerate(word[:8]) if power > 0)


def charts():
    out = {}
    for name, path in POINT_FILES.items():
        out[name] = tuple(map(Q, json.loads(path.read_bytes())["native_event"]["coordinates"]))
    out["rational_mass_500_GeV"] = (RATIONAL_H, *out["500_GeV"][1:])
    return out


def sector_words():
    raw = gzip.decompress((FIX / "two-loop-gg-five-to-four-triangle-weights.json.gz").read_bytes())
    data = json.loads(raw)
    words = sorted({tuple(row[0]) for row in data["four_line_induced"] if mask(row[0]) == 149})
    return words, hashlib.sha256(raw).hexdigest()


def prior_unit_tensors():
    raw = gzip.decompress((FIX / "two-loop-gg-fractional-triangle-four-line-physical.json.gz").read_bytes())
    data = json.loads(raw)
    if data["laurent_orders"] != [-2, -1, 0]:
        raise ValueError("unexpected prior Laurent depth")
    out = {}
    for point, entry in data["points"].items():
        rows = {tuple(r["word"]): r["laurent"] for r in entry["tensors"] if mask(r["word"]) == 149}
        out[point] = (tuple(map(Q, entry["chart"])), rows)
    return out, hashlib.sha256(raw).hexdigest()


def check_word(word):
    if len(word) != 11 or mask(word) != 149:
        raise ValueError(("not a sector-149 word", word))
    if word[0] != 1 or word[7] != 1:
        raise ValueError(("outer lines must have unit power", word))
    if word[2] < 1 or word[4] < 1 or word[3] > 0:
        raise ValueError(("unsupported bubble or numerator slot", word))
    if any(word[i] > 0 for i in (1, 5, 6, 8, 9, 10)):
        raise ValueError(("non-sector denominator", word))


# --------------------------------------------------------------------------
# Exact polynomial algebra
# --------------------------------------------------------------------------

VARS = (
    "eps", "u", "x1", "x2", "x3",
    "LL", "Lx", "Lp1", "Lp2", "Lpt", "Lpb",
    "xx", "xp1", "xp2", "xpt", "xpb",
    "MM", "Mp1", "Mp2", "Mpt", "Mpb",
)
IDX = {v: i for i, v in enumerate(VARS)}
NV = len(VARS)
ZERO_EXP = (0,) * NV


def pconst(c):
    return {ZERO_EXP: Q(c)} if c else {}


def pvar(name, c=1):
    e = [0] * NV
    e[IDX[name]] = 1
    return {tuple(e): Q(c)}


def padd(*ps):
    out = defaultdict(Q)
    for p in ps:
        for k, v in p.items():
            out[k] += v
    return {k: v for k, v in out.items() if v}


def pscale(p, c):
    return {k: v * c for k, v in p.items()} if c else {}


def pmul(a, b):
    out = defaultdict(Q)
    for ka, va in a.items():
        for kb, vb in b.items():
            out[tuple(x + y for x, y in zip(ka, kb))] += va * vb
    return {k: v for k, v in out.items() if v}


def ppow(p, n):
    out = pconst(1)
    for _ in range(n):
        out = pmul(out, p)
    return out


class Kinematics:
    """Exact Gram matrix of p1, p2, pt, ptbar from (h, s, t13, t14, t23, t24)."""

    def __init__(self, chart):
        h, s, t13, t14, t23, t24 = chart
        half = Q(1, 2)
        g = {
            ("p1", "p1"): Q(0),
            ("p2", "p2"): Q(0),
            ("pt", "pt"): Q(1),
            ("pb", "pb"): Q(1),
            ("p1", "p2"): s * half,
            ("p1", "pt"): (1 - t13) * half,
            ("p1", "pb"): (1 - t14) * half,
            ("p2", "pt"): (1 - t23) * half,
            ("p2", "pb"): (1 - t24) * half,
            ("pt", "pb"): (h - s + 2 - t13 - t14 - t23 - t24) * half,
        }
        self.gram = {}
        for (a, b), v in g.items():
            self.gram[a, b] = self.gram[b, a] = v
        self.chart = chart
        ph = {"p1": 1, "p2": 1, "pt": -1, "pb": -1}
        if self.dot_ext(ph, ph) != h:
            raise ValueError("Higgs mass shell")
        # Outer triangle: q_A=P (m=0), q_B=pt (m=1), q_F=p1 (fractional, m=0).
        qa, qb, qf = {"p1": 1, "p2": 1}, {"pt": 1}, {"p1": 1}

        def sq(a, b):
            d = dict(a)
            for k, v in b.items():
                d[k] = d.get(k, 0) - v
            return self.dot_ext(d, d)

        s_ab, s_af, s_bf = sq(qa, qb), sq(qa, qf), sq(qb, qf)
        if s_af != 0:
            raise ValueError("the A/F leg must be the null p2")
        # F = U x_B m^2 - x_A x_B s_ab - x_B x_F s_bf = x_B (x_B + c1 x_A + c3 x_F)
        self.q2 = s_ab
        self.c1 = 1 - s_ab
        self.c3 = 1 - s_bf
        if self.q2 != s + t13 + t23 - 1 or s_bf != t13:
            raise ValueError("outer invariants")

    def dot_ext(self, a, b):
        return sum(x * y * self.gram[i, j] for i, x in a.items() for j, y in b.items())


LOOP_ORDER = ("L", "M", "x")


def sym(a, b):
    """Dot product of two basis symbols, as a polynomial or None for externals."""
    if a in EXTERNAL and b in EXTERNAL:
        return None
    if a not in EXTERNAL and b not in EXTERNAL:
        if a == b:
            return a + a  # LL, MM, xx
        a, b = sorted((a, b), key=LOOP_ORDER.index)
        if (a, b) == ("L", "x"):
            return "Lx"
        raise ValueError(("unexpected loop pair", a, b))
    loop, ext = (a, b) if b in EXTERNAL else (b, a)
    return loop + ext


def vdot(kin, a, b):
    """a, b: dict basis -> polynomial coefficient."""
    terms = []
    for s, cs in a.items():
        for t, ct in b.items():
            name = sym(s, t)
            base = pconst(kin.gram[s, t]) if name is None else pvar(name)
            if base:
                terms.append(pmul(pmul(cs, ct), base))
    return padd(*terms)


def poch_eps(base, n):
    """(base)_n with base a polynomial in eps."""
    out = pconst(1)
    for j in range(n):
        out = pmul(out, padd(base, pconst(j)))
    return out


HALF_D = padd(pconst(2), pvar("eps", -1))


def pair_sum(counts, gram):
    """Sum over perfect matchings of a multiset of vectors; gram[i][j] are polynomials."""

    @lru_cache(maxsize=None)
    def rec(c):
        if not any(c):
            return pconst(1)
        b = next(i for i, n in enumerate(c) if n)
        out = []
        for j, n in enumerate(c):
            mult = n - (1 if j == b else 0)
            if mult <= 0 or not gram[b][j]:
                continue
            rest = list(c)
            rest[b] -= 1
            rest[j] -= 1
            out.append(pscale(pmul(gram[b][j], rec(tuple(rest))), mult))
        return padd(*out)

    return rec(tuple(counts))


def take_moments(poly, scal, dots, labels, gram):
    """Replace loop-momentum monomials by symmetric-integration pairings.

    poly is a polynomial containing the loop variables scal (l^2) and dots (l.v).
    Returns dict J -> polynomial, with (l^2)^J left for the master formula and
    the factor (D/2+m/2)_a / 2^(m/2) included.
    """
    si = IDX[scal]
    di = [IDX[d] for d in dots]
    out = defaultdict(list)
    for e, c in poly.items():
        a = e[si]
        m = [e[i] for i in di]
        tot = sum(m)
        if tot % 2:
            continue
        rest = list(e)
        rest[si] = 0
        for i in di:
            rest[i] = 0
        pairs = pair_sum(tuple(m), gram)
        if not pairs:
            continue
        factor = pscale(poch_eps(padd(HALF_D, pconst(Q(tot, 2))), a), Q(1, 2 ** (tot // 2)))
        term = pmul(pmul({tuple(rest): c}, pairs), factor)
        out[a + tot // 2].append(term)
    return {j: padd(*ts) for j, ts in out.items()}


class Expansion:
    """Expand a sector-149 word into (inner, outer) kernel keys with eps polynomials."""

    def __init__(self, chart, absorb_x2=True):
        self.kin = Kinematics(chart)
        self.absorb = absorb_x2
        g = self.kin.gram
        # Inner labels: x, p1, p2, pt, pb.
        lab = ("x", *EXTERNAL)
        self.inner_gram = [
            [
                (pvar("xx") if a == b == "x" else pvar("x" + (b if a == "x" else a)))
                if "x" in (a, b)
                else pconst(g[a, b])
                for b in lab
            ]
            for a in lab
        ]
        self.outer_gram = [[pconst(g[a, b]) for b in EXTERNAL] for a in EXTERNAL]
        self.inner = lru_cache(maxsize=None)(self._inner)
        self.outer = lru_cache(maxsize=None)(self._outer)

    def _inner(self, e3, e5, e8, e9):
        """k = p1 + L + u x. Returns dict (J_in, i_u, r, xdots) -> eps polynomial."""
        k = {"p1": pconst(1), "L": pconst(1), "x": pvar("u")}
        # k - l + p2 = L + (u-1) x + p2, since l = x + p1.
        k3 = {"p2": pconst(1), "L": pconst(1), "x": padd(pvar("u"), pconst(-1))}
        kin = self.kin
        num = pmul(
            pmul(ppow(vdot(kin, k, k), e5), ppow(vdot(kin, k, {"pt": pconst(1)}), e8)),
            ppow(vdot(kin, k, {"pb": pconst(1)}), e9),
        )
        num = pmul(num, ppow(vdot(kin, k3, k3), e3))
        mom = take_moments(num, "LL", ("Lx", "Lp1", "Lp2", "Lpt", "Lpb"), ("x", *EXTERNAL), self.inner_gram)
        out = defaultdict(lambda: defaultdict(Q))
        ie, iu, ixx = IDX["eps"], IDX["u"], IDX["xx"]
        xd = [IDX[v] for v in ("xp1", "xp2", "xpt", "xpb")]
        for J, poly in mom.items():
            for e, c in poly.items():
                r = e[ixx]
                if self.absorb:
                    key = (J, e[iu], r, tuple(e[i] for i in xd))
                    out[key][e[ie]] += c * (-1) ** r
                else:
                    key = (J, e[iu], 0, tuple(e[i] for i in xd), r)
                    out[key][e[ie]] += c
        res = {}
        for key, d in out.items():
            d = {p: v for p, v in d.items() if v}
            if d:
                res[key] = d
        return res

    def _outer(self, e1, e6, e10, a1, a2, a3, a4, rx):
        """l = M + x1 (p1+p2) + x2 pt + x3 p1, x = l - p1."""
        kin = self.kin
        x1, x2, x3 = pvar("x1"), pvar("x2"), pvar("x3")
        l = {"M": pconst(1), "p1": padd(x1, x3), "p2": x1, "pt": x2}
        x = {"M": pconst(1), "p1": padd(x1, x3, pconst(-1)), "p2": x1, "pt": x2}
        b6 = {"M": pconst(1), "p1": padd(x1, x3, pconst(-1)), "p2": padd(x1, pconst(-1)),
              "pt": x2, "pb": pconst(1)}
        one = pconst(1)
        num = ppow(vdot(kin, l, l), e1)
        num = pmul(num, ppow(padd(vdot(kin, b6, b6), pconst(-1)), e6))
        num = pmul(num, ppow(vdot(kin, l, {"p2": one}), e10))
        for v, n in zip(EXTERNAL, (a1, a2, a3, a4)):
            num = pmul(num, ppow(vdot(kin, x, {v: one}), n))
        num = pmul(num, ppow(vdot(kin, x, x), rx))
        mom = take_moments(num, "MM", ("Mp1", "Mp2", "Mpt", "Mpb"), EXTERNAL, self.outer_gram)
        out = defaultdict(lambda: defaultdict(Q))
        ie = IDX["eps"]
        i1, i2, i3 = IDX["x1"], IDX["x2"], IDX["x3"]
        for J, poly in mom.items():
            for e, c in poly.items():
                out[(J, e[i1], e[i2], e[i3])][e[ie]] += c
        return {k: {p: v for p, v in d.items() if v} for k, d in out.items() if any(d.values())}

    def word(self, word):
        check_word(word)
        nK, nC = word[4], word[2]
        e1, e3, e5, e6, e8, e9, e10 = (-word[i] for i in (1, 3, 5, 6, 8, 9, 10))
        total = defaultdict(lambda: defaultdict(Q))
        for key, cin in self.inner(e3, e5, e8, e9).items():
            if self.absorb:
                (J, iu, r, xd), rx = key, 0
            else:
                J, iu, r, xd, rx = key
            for (Jo, i1, i2, i3), cout in self.outer(e1, e6, e10, *xd, rx).items():
                dest = total[(nK, nC, J, iu, r, Jo, i1, i2, i3)]
                for p, v in cin.items():
                    for q, w in cout.items():
                        dest[p + q] += v * w
        out = {}
        for key, d in total.items():
            d = {p: v for p, v in d.items() if v}
            if d:
                out[key] = d
        return out


# --------------------------------------------------------------------------
# Numerics
# --------------------------------------------------------------------------


def num(q):
    return mp.mpf(q.numerator) / q.denominator


def taylor_weights(nodes, h, expo, count, inv_m):
    """W_j = (1/M) sum_{k<count} x_j^{-k} h^{expo+k+1}/(expo+k+1)."""
    out = []
    hp = [h ** (expo + k + 1) / (expo + k + 1) for k in range(count)]
    for x in nodes:
        inv = 1 / x
        acc = mp.mpc(0)
        p = mp.mpc(1)
        for k in range(count):
            acc += p * hp[k]
            p *= inv
        out.append(acc * inv_m)
    return out


class Geometry:
    """Fixed sample points shared by every kernel at one chart."""

    def __init__(self, c1, c3, route, M, K, order, frac_rho, frac_h):
        self.route = route
        gl_x, gl_w = gauss_legendre(order)
        if route == "A":
            # g(x2) is singular where K=c3+(1-c3)x2 vanishes or equals c1 (z=0).
            sing = [c3 / (c3 - 1), (c3 - c1) / (c3 - 1)]
            r0 = min([mp.mpf(1)] + [abs(s) for s in sing])
            r1 = min([mp.mpf(1)] + [abs(s - 1) for s in sing])
        else:
            # Route B: L = c3 + (c1-c3) x1 vanishes at the interior point xs.
            xs = c3 / (c3 - c1)
            self.xs = xs
            r0 = min(mp.mpf(1), xs)
            r1 = min(mp.mpf(1), 1 - xs)
        self.h0, self.h1 = frac_h * r0, frac_h * r1
        rho0, rho1 = frac_rho * r0, frac_rho * r1
        phases = [mp.expj(2 * mp.pi * (j + mp.mpf("0.5")) / M) for j in range(M)]
        self.e0 = [rho0 * p for p in phases]
        self.e1 = [rho1 * p for p in phases]
        self.inv_m = mp.mpf(1) / M
        self.K = K
        a, b = self.h0, 1 - self.h1
        nodes, weights = [], []
        if route == "A":
            # Real panels graded geometrically toward both ends.
            left = [a]
            while left[-1] < mp.mpf("0.5"):
                left.append(min(mp.mpf("0.5"), left[-1] * mp.mpf("1.5")))
            right = [b]
            while right[-1] > mp.mpf("0.5"):
                right.append(max(mp.mpf("0.5"), 1 - (1 - right[-1]) * mp.mpf("1.5")))
            breaks = left + right[::-1][1:]
            breaks = sorted(set(breaks))
            for lo, hi in zip(breaks, breaks[1:]):
                for t, w in zip(gl_x, gl_w):
                    nodes.append((lo + hi) / 2 + (hi - lo) / 2 * t)
                    weights.append((hi - lo) / 2 * w)
        else:
            # Upper semicircle from a to b over the interior branch point,
            # split into equal angular panels.
            # Angular panels graded geometrically toward both real end points,
            # where the arc approaches the end-point powers at 0 and 1.
            c, rad = (a + b) / 2, (b - a) / 2
            lo_ang = [min(self.h0, self.h1) / rad]
            while lo_ang[-1] < mp.pi / 4:
                lo_ang.append(min(mp.pi / 4, lo_ang[-1] * mp.mpf("1.5")))
            mid = [mp.pi / 4 + (mp.pi / 2) * j / 8 for j in range(1, 8)]
            angles = sorted(set([mp.mpf(0)] + lo_ang + mid + [mp.pi - t for t in lo_ang] + [mp.pi]), reverse=True)
            for th0, th1 in zip(angles, angles[1:]):
                for t, w in zip(gl_x, gl_w):
                    th = (th0 + th1) / 2 + (th1 - th0) / 2 * t
                    z = c + rad * mp.expj(th)
                    dz = 1j * rad * mp.expj(th) * (th1 - th0) / 2 * w
                    nodes.append(z)
                    weights.append(dz)
        self.mid, self.mid_w = nodes, weights


@lru_cache(maxsize=None)
def gauss_legendre(n):
    xs, ws = [], []
    for k in range(1, n + 1):
        x = mp.cos(mp.pi * (k - mp.mpf(1) / 4) / (n + mp.mpf(1) / 2))
        for _ in range(100):
            p0, p1 = mp.mpf(1), x
            for j in range(2, n + 1):
                p0, p1 = p1, ((2 * j - 1) * x * p1 - (j - 1) * p0) / j
            dp = n * (x * p1 - p0) / (x * x - 1)
            dx = p1 / dp
            x -= dx
            if abs(dx) < mp.mpf(10) ** (-mp.mp.dps - 5):
                break
        p0, p1 = mp.mpf(1), x
        for j in range(2, n + 1):
            p0, p1 = p1, ((2 * j - 1) * x * p1 - (j - 1) * p0) / j
        dp = n * (x * p1 - p0) / (x * x - 1)
        xs.append(x)
        ws.append(2 / ((1 - x * x) * dp * dp))
    return xs, ws


class Evaluator:
    """All kernels at one chart and one complex regulator value."""

    def __init__(self, chart, eps, route="A", sign=+1, M=160, K=72, order=20,
                 frac_rho=mp.mpf("0.6"), frac_h=mp.mpf("0.2")):
        kin = Kinematics(chart)
        self.c1, self.c3 = num(kin.c1), num(kin.c3)
        if not self.c1 < 0 < self.c3:
            raise ValueError("expected an open (P-pt)^2 cut and spacelike t13")
        self.eps = mp.mpc(eps)
        self.sign = sign
        self.route = route
        self.geo = Geometry(self.c1, self.c3, route, M, K, order, frac_rho, frac_h)
        self.group_cache = {}
        self.a_cache = {}
        self.b_cache = {}
        self.inner_cache = {}
        self.outer_cache = {}

    # ---- Gauss function on the physical sheet --------------------------------
    def f_side(self, pre, a, b, c, z, side):
        """2F1(a,b;c;z) for z near (1,inf), boundary value from Im z = side*0+."""
        g1, g2 = pre
        iz = 1 / z
        t1 = g1 * mp.expj(side * mp.pi * a) * z ** (-a) * mp.hyp2f1(a, a - c + 1, a - b + 1, iz)
        t2 = g2 * mp.expj(side * mp.pi * b) * z ** (-b) * mp.hyp2f1(b, b - c + 1, b - a + 1, iz)
        return t1 + t2

    @staticmethod
    def connection(a, b, c):
        return (
            mp.gamma(c) * mp.gamma(b - a) / (mp.gamma(b) * mp.gamma(c - a)),
            mp.gamma(c) * mp.gamma(a - b) / (mp.gamma(a) * mp.gamma(c - b)),
        )

    # ---- Route A: x1 in [0,inf) analytic, x2 numeric ---------------------------
    def group_A(self, gam, alp, bet):
        key = (gam, alp, bet)
        if key in self.group_cache:
            return self.group_cache[key]
        e = self.eps
        a = gam + 2 * e
        b = mp.mpf(alp)
        c = bet - 3 * e + a
        pre = self.connection(a, b, c)
        c1, c3 = self.c1, self.c3
        side = self.sign

        def g(x2):
            K = c3 + (1 - c3) * x2
            return K ** (-a) * self.f_side(pre, a, b, c, 1 - c1 / K, side)

        geo = self.geo
        vals = (
            [g(x) for x in geo.e0],
            [g(1 - y) for y in geo.e1],
            [g(x) for x in geo.mid],
        )
        beta = mp.gamma(b) * mp.gamma(c - b) / mp.gamma(c)
        self.group_cache[key] = (vals, beta * mp.gamma(a))
        return self.group_cache[key]

    def powers_A(self, A_int):
        """Arrays depending on the x2 exponent A = A_int - 2 eps."""
        if A_int in self.a_cache:
            return self.a_cache[A_int]
        geo = self.geo
        A = A_int - 2 * self.eps
        w0 = taylor_weights(geo.e0, geo.h0, A, geo.K, geo.inv_m)
        p1 = [(1 - y) ** A for y in geo.e1]
        pm = [w * x ** A for x, w in zip(geo.mid, geo.mid_w)]
        self.a_cache[A_int] = (w0, p1, pm)
        return self.a_cache[A_int]

    def powers_B(self, B_int):
        """Arrays depending on the x3=1-x2 exponent B = B_int + eps."""
        if B_int in self.b_cache:
            return self.b_cache[B_int]
        geo = self.geo
        B = B_int + self.eps
        p0 = [(1 - x) ** B for x in geo.e0]
        w1 = taylor_weights(geo.e1, geo.h1, B, geo.K, geo.inv_m)
        pm = [(1 - x) ** B for x in geo.mid]
        self.b_cache[B_int] = (p0, w1, pm)
        return self.b_cache[B_int]

    # ---- Route B: x2 in [0,inf) analytic, x1 numeric on a deformed contour -----
    def group_B(self, gam, alp_int, bet):
        """g(x1) = L^-gamma 2F1(gamma, alpha'; beta'+gamma; 1-1/L) with L-i0."""
        key = (gam, alp_int, bet)
        if key in self.group_cache:
            return self.group_cache[key]
        e = self.eps
        a = gam + 2 * e
        b = alp_int - 2 * e  # alpha' = i2 + 1 - gamma, with the integer part supplied
        c = bet - 3 * e + a
        pre = self.connection(a, b, c)
        c1, c3 = self.c1, self.c3
        side = self.sign

        def g_principal(x1):
            L = c3 + (c1 - c3) * x1
            return L ** (-a) * mp.hyp2f1(a, b, c, 1 - 1 / L)

        def g_cut(x1):
            # Near x1=1 (L<0): (L - i0)^-a = (-L)^-a exp(i pi a); z=1-1/L from below.
            L = c3 + (c1 - c3) * x1
            return (-L) ** (-a) * mp.expj(side * mp.pi * a) * self.f_side(pre, a, b, c, 1 - 1 / L, -side)

        geo = self.geo
        if side < 0:
            raise ValueError("route B is only used with the physical +i0")
        vals = (
            [g_principal(x) for x in geo.e0],
            [g_cut(1 - y) for y in geo.e1],
            [g_principal(x) for x in geo.mid],
        )
        beta = mp.gamma(b) * mp.gamma(c - b) / mp.gamma(c)
        self.group_cache[key] = (vals, beta * mp.gamma(a))
        return self.group_cache[key]

    def powers_B_route(self, kind, n_int):
        key = (kind, n_int)
        if key in self.a_cache:
            return self.a_cache[key]
        geo = self.geo
        if kind == "x1":  # integer exponent, regular at x1=0
            P = mp.mpf(n_int)
            out = (
                taylor_weights(geo.e0, geo.h0, P, geo.K, geo.inv_m),
                [(1 - y) ** P for y in geo.e1],
                [w * x ** P for x, w in zip(geo.mid, geo.mid_w)],
            )
        else:  # (1-x1)^(B_int + eps)
            B = n_int + self.eps
            out = (
                [(1 - x) ** B for x in geo.e0],
                taylor_weights(geo.e1, geo.h1, B, geo.K, geo.inv_m),
                [(1 - x) ** B for x in geo.mid],
            )
        self.a_cache[key] = out
        return out

    # ---- kernels ---------------------------------------------------------------
    def inner_factor(self, nK, nC, J, iu, r):
        key = (nK, nC, J, iu, r)
        if key not in self.inner_cache:
            e = self.eps
            omega = nK + nC - J - 2 + e
            nu = omega - r
            # (-1)^r of (x^2)^r = (-1)^r (-x^2)^r is already in the coefficient.
            val = (-1) ** (nK + nC + J) * mp.rf(nu, r) / (factorial(nK - 1) * factorial(nC - 1))
            val *= mp.gamma(nC + iu - omega) * mp.gamma(nK - omega) / mp.gamma(nC + nK + iu - 2 * omega)
            self.inner_cache[key] = val
        return self.inner_cache[key]

    def outer_kernel(self, n0, J, i1, i2, i3):
        key = (n0, J, i1, i2, i3)
        if key in self.outer_cache:
            return self.outer_cache[key]
        d = i1 + i2 + i3
        gam = n0 - J
        bet = -n0 + 2 + d + 2 * J
        if self.route == "A":
            (v0, v1, vm), pref = self.group_A(gam, i1 + 1, bet)
            w0, a1, am = self.powers_A(i2 + J - n0)
            b0, w1, bm = self.powers_B(n0 - 1 + i3)
        else:
            # x2 exponent i2 - gamma -> alpha' = i2 + 1 - gamma; its eps part is
            # -2 eps, carried in group_B.
            (v0, v1, vm), pref = self.group_B(gam, i2 + 1 - gam, bet)
            w0, a1, am = self.powers_B_route("x1", i1)
            b0, w1, bm = self.powers_B_route("x3", n0 - 1 + i3)
        x = (
            mp.fdot(zip(v0, [p * q for p, q in zip(w0, b0)]))
            + mp.fdot(zip(v1, [p * q for p, q in zip(a1, w1)]))
            + mp.fdot(zip(vm, [p * q for p, q in zip(am, bm)]))
        )
        val = (-1) ** J * pref * x
        self.outer_cache[key] = val
        return val

    def word_value(self, terms):
        e = self.eps
        acc = []
        for (nK, nC, J, iu, r, Jo, i1, i2, i3), poly in terms.items():
            n0 = nK + nC - J - r - 2
            coef = mp.fsum(num(v) * e**p for p, v in poly.items())
            acc.append(coef * self.inner_factor(nK, nC, J, iu, r) * self.outer_kernel(n0, Jo, i1, i2, i3))
        return mp.fsum(acc)


# --------------------------------------------------------------------------
# Drivers
# --------------------------------------------------------------------------

_STATE = {}


def _worker(job):
    chart, eps_text, route, sign, dps, settings = job
    mp.mp.dps = dps
    eps = mp.mpc(*eps_text)
    ev = Evaluator(chart, eps, route=route, sign=sign, **settings)
    t = perf_counter()
    vals = [ev.word_value(terms) for terms in _STATE["terms"]]
    return [(mp.nstr(v.real, dps), mp.nstr(v.imag, dps)) for v in vals], perf_counter() - t, len(ev.group_cache), len(ev.outer_cache)


def run_points(terms, chart, eps_list, route="A", sign=+1, dps=50, procs=8, settings=None):
    _STATE["terms"] = terms
    settings = settings or {}
    jobs = [(chart, (mp.nstr(mp.re(e), dps + 10), mp.nstr(mp.im(e), dps + 10)), route, sign, dps, settings)
            for e in eps_list]
    ctx = multiprocessing.get_context("fork")
    if procs <= 1:
        res = [_worker(j) for j in jobs]
    else:
        with ProcessPoolExecutor(max_workers=min(procs, len(jobs)), mp_context=ctx) as pool:
            res = list(pool.map(_worker, jobs))
    values = [[mp.mpc(*v) for v in r[0]] for r in res]
    return values, [r[1] for r in res], res[0][2], res[0][3]


def laurent(values_by_node, phases, radius, orders):
    n = len(phases)
    out = []
    for w in range(len(values_by_node[0])):
        col = [values_by_node[j][w] for j in range(n)]
        out.append([mp.fsum(v * ph ** (-k) for v, ph in zip(col, phases)) / (n * radius**k) for k in orders])
    return out


def scaled(a, b, scale):
    return abs(a - b) / max(1, scale)


def text_pair(z, digits=40):
    return [mp.nstr(mp.re(z), digits), mp.nstr(mp.im(z), digits)]


def build_terms(words, chart, absorb=True):
    exp = Expansion(chart, absorb_x2=absorb)
    t = perf_counter()
    terms = [exp.word(w) for w in words]
    return terms, perf_counter() - t


def kernel_census(terms):
    keys = set()
    outer = set()
    for t in terms:
        for k in t:
            keys.add(k)
            nK, nC, J, iu, r, Jo, i1, i2, i3 = k
            outer.add((nK + nC - J - r - 2, Jo, i1, i2, i3))
    return len(keys), len(outer), sum(len(t) for t in terms)


def compare_laurent(mine, mine_orders, theirs, their_orders, tol):
    """Return (max scaled difference, count, per-word list)."""
    common = [o for o in their_orders if o in mine_orders]
    rows = []
    for w, (a, b) in enumerate(zip(mine, theirs)):
        bb = [mp.mpc(*x) for x in b]
        scale = max(abs(x) for x in bb)
        diffs = [scaled(a[mine_orders.index(o)], bb[their_orders.index(o)], scale) for o in common]
        rows.append(max(diffs))
    return max(rows), len(rows) * len(common), rows


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("outdir", type=Path)
    p.add_argument("--stage", choices=("prior", "laurent", "finite", "verify", "census"), required=True)
    p.add_argument("--point", default="500_GeV")
    p.add_argument("--chart", help="h,s,t13,t14,t23,t24 overriding --point")
    p.add_argument("--words", choices=("induced", "prior", "subset"), default="induced")
    p.add_argument("--subset", type=int, default=0, help="take every n-th induced word")
    p.add_argument("--epsilon", default="3/11", help="finite rational regulator")
    p.add_argument("--radius", default="1/100")
    p.add_argument("--nodes", type=int, default=20)
    p.add_argument("--dps", type=int, default=50)
    p.add_argument("--procs", type=int, default=20)
    p.add_argument("--M", type=int, default=160)
    p.add_argument("--K", type=int, default=72)
    p.add_argument("--order", type=int, default=20)
    p.add_argument("--route", choices=("A", "B"), default="A")
    p.add_argument("--expand-x2", action="store_true", help="alternative tensor path: expand x^2 instead of absorbing it")
    p.add_argument("--input", type=Path, help="producer JSON to verify")
    p.add_argument("--reference", type=Path, help="this script's Laurent JSON for --stage verify")
    p.add_argument("--tol", type=float, default=1e-15)
    a = p.parse_args()
    mp.mp.dps = a.dps
    a.outdir.mkdir(parents=True, exist_ok=True)
    known = charts()
    chart = tuple(map(Q, a.chart.split(","))) if a.chart else known[a.point]
    point = next((k for k, v in known.items() if v == chart), "custom")
    settings = {"M": a.M, "K": a.K, "order": a.order}
    t0 = perf_counter()
    induced, digest = sector_words()
    if len(induced) != 394 or sum(max(w) > 1 for w in induced) != 366:
        raise ValueError("unexpected sector-149 support")
    prior, prior_digest = prior_unit_tensors()
    if a.words == "prior":
        words = sorted(prior[point][1]) if point in prior else []
    elif a.subset:
        words = induced[:: a.subset]
    else:
        words = induced
    for w in words:
        check_word(w)
    terms, t_build = build_terms(words, chart, absorb=not a.expand_x2)
    nkeys, nouter, ncells = kernel_census(terms)
    info = {
        "point": point,
        "chart": list(map(str, chart)),
        "source_weights_digest": digest,
        "words": len(words),
        "repeated_propagator_words": sum(max(w) > 1 for w in words),
        "term_keys": nkeys,
        "outer_kernels": nouter,
        "cells": ncells,
        "build_seconds": t_build,
        "tensor_path": "expand-x2" if a.expand_x2 else "absorb-x2",
    }
    print(json.dumps(info), flush=True)
    if a.stage == "census":
        return
    if a.stage in ("prior", "laurent"):
        r = mp.mpf(Q(a.radius).numerator) / Q(a.radius).denominator
        phases = [mp.expj(2 * mp.pi * (j + mp.mpf("0.31")) / a.nodes) for j in range(a.nodes)]
        t1 = perf_counter()
        vals, times, ngroups, nkern = run_points(terms, chart, [r * ph for ph in phases], route=a.route,
                                                 dps=a.dps, procs=a.procs, settings=settings)
        t2 = perf_counter()
        orders = list(range(-6, 2))
        coeffs = laurent(vals, phases, r, orders)
        out = dict(info)
        out.update({
            "route": a.route,
            "scalar_orders": orders,
            "parameters": {"dps": a.dps, "nodes": a.nodes, "radius": a.radius, **settings},
            "node_seconds": times,
            "groups_per_node": ngroups,
            "kernels_per_node": nkern,
            "wall_seconds_nodes": t2 - t1,
            "words_laurent": [{"word": list(w), "laurent": [text_pair(c) for c in row]}
                              for w, row in zip(words, coeffs)],
        })
        report = {}
        if point in prior:
            ref = prior[point][1]
            sel = [(i, w) for i, w in enumerate(words) if w in ref]
            if sel:
                diff = []
                for i, w in sel:
                    b = [mp.mpc(*x) for x in ref[w]]
                    scale = max(abs(x) for x in b)
                    diff.append(max(scaled(coeffs[i][orders.index(o)], b[j], scale) for j, o in enumerate((-2, -1, 0))))
                hp = [max(abs(coeffs[i][orders.index(o)]) for o in (-6, -5, -4, -3)) for i, _ in sel]
                report["prior_unit_power"] = {
                    "words": len(sel),
                    "orders": [-2, -1, 0],
                    "max_scaled_difference": mp.nstr(max(diff), 6),
                    "max_abs_eps^-3..-6_in_these_words": mp.nstr(max(hp), 6),
                    "prior_digest": prior_digest,
                }
        lead = []
        for row in coeffs:
            scale = max(abs(c) for c in row)
            lead.append(next((o for o, c in zip(orders, row) if abs(c) > mp.mpf(10) ** (-20) * max(1, scale)), None))
        report["leading_order_census"] = dict(Counter(map(str, lead)))
        report["max_abs_eps^-6,-5"] = mp.nstr(max(max(abs(row[0]), abs(row[1])) for row in coeffs), 6)
        out["checks"] = report
        out["total_seconds"] = perf_counter() - t0
        name = f"laurent-{point}-{a.route}-{a.words}{a.subset or ''}{'-x2' if a.expand_x2 else ''}-dps{a.dps}.json"
        (a.outdir / name).write_text(json.dumps(out, indent=1) + "\n")
        # Same layout as the producer's per-point files, orders eps^-4..eps^1.
        keep = [orders.index(o) for o in range(-4, 2)]
        plain = {
            "point": point,
            "chart": list(map(str, chart)),
            "source_weights_digest": digest,
            "scalar_orders": list(range(-4, 2)),
            "words": [{"word": list(w), "laurent": [text_pair(row[i]) for i in keep]}
                      for w, row in zip(words, coeffs)],
            "method": "independent momentum-space Feynman tensors, route " + a.route,
        }
        (a.outdir / name.replace("laurent-", "producer-format-")).write_text(json.dumps(plain, indent=1) + "\n")
        print(json.dumps({k: v for k, v in out.items() if k != "words_laurent"}, indent=1), flush=True)
    elif a.stage == "finite":
        e = Q(a.epsilon)
        t1 = perf_counter()
        res = {}
        for route, sign in ((a.route, +1), (a.route, -1)) if a.route == "A" else (("B", +1),):
            v, times, ngroups, nkern = run_points(terms, chart, [num(e)], route=route, sign=sign,
                                                 dps=a.dps, procs=1, settings=settings)
            res[(route, sign)] = (v[0], times[0])
        out = dict(info)
        out.update({
            "epsilon": str(e),
            "parameters": {"dps": a.dps, **settings},
            "values": {f"{r}{'+' if s > 0 else '-'}i0": [text_pair(x) for x in v]
                       for (r, s), (v, _) in res.items()},
            "seconds": {f"{r}{'+' if s > 0 else '-'}i0": t for (r, s), (_, t) in res.items()},
            "word_list": [list(w) for w in words],
        })
        if (a.route, -1) in res:
            vp, vm = res[(a.route, 1)][0], res[(a.route, -1)][0]
            conj = max(abs(x - mp.conj(y)) / max(1, abs(x)) for x, y in zip(vp, vm))
            flip = sorted(abs(x - y) / max(1, abs(x)) for x, y in zip(vp, vm))
            out["cut_sign"] = {
                "max_scaled_|v(+i0)-conj(v(-i0))|": mp.nstr(conj, 6),
                "min_scaled_|v(+i0)-v(-i0)|": mp.nstr(flip[0], 6),
                "median_scaled_|v(+i0)-v(-i0)|": mp.nstr(flip[len(flip) // 2], 6),
            }
        name = f"finite-{point}-{a.route}-{str(e).replace('/', 'o').replace('-', 'm')}-{a.words}{a.subset or ''}{'-x2' if a.expand_x2 else ''}-dps{a.dps}.json"
        out["total_seconds"] = perf_counter() - t0
        (a.outdir / name).write_text(json.dumps(out, indent=1) + "\n")
        print(json.dumps({k: v for k, v in out.items() if k not in ("values", "word_list")}, indent=1))
    elif a.stage == "verify":
        verify(a, words, point, chart)


def load_laurent(path):
    d = json.loads(path.read_bytes())
    orders = d["scalar_orders"]
    rows = d.get("words_laurent") or d["words"]
    values = {tuple(r["word"]): [mp.mpc(*x) for x in r["laurent"]] for r in rows}
    if len(values) != len(rows) or len(orders) != len(set(orders)):
        raise ValueError(f"duplicate integral or Laurent order in {path}")
    if not set(range(-4, 2)).issubset(orders):
        raise ValueError(f"missing required Laurent orders in {path}")
    if any(len(row) != len(orders) or not all(map(mp.isfinite, row)) for row in values.values()):
        raise ValueError(f"incomplete or non-finite Laurent series in {path}")
    return d, orders, values


def verify(a, words, point, chart):
    """Compare a producer table with this script's independent Laurent table."""
    ref_doc, ref_orders, ref = load_laurent(a.reference)
    doc, orders, prod = load_laurent(a.input)
    if any(tuple(map(Q, table["chart"])) != tuple(chart) for table in (doc, ref_doc)):
        raise ValueError("producer or reference differs from the requested chart")
    if set(ref) != set(map(tuple, words)):
        raise ValueError("reference support differs from the selected sector words")
    missing = sorted(set(map(tuple, words)) - set(prod))
    extra = sorted(set(prod) - set(map(tuple, words)))
    common = [o for o in orders if o in ref_orders]
    worst, failures, zeros_checked = mp.mpf(0), [], 0
    for w in ref:
        if w not in prod:
            continue
        mine, theirs = ref[w], prod[w]
        scale = max(abs(x) for x in mine)
        for o in common:
            dlt = scaled(mine[ref_orders.index(o)], theirs[orders.index(o)], scale)
            if abs(mine[ref_orders.index(o)]) < mp.mpf(10) ** -20 * max(1, scale):
                zeros_checked += 1
            worst = max(worst, dlt)
            if dlt > a.tol:
                failures.append((w, o, mp.nstr(dlt, 6)))
    absent_pole = [w for w in ref if all(abs(x) < mp.mpf(10) ** -20 * max(1, max(abs(y) for y in ref[w]))
                                         for x, o in zip(ref[w], ref_orders) if o < min(orders))]
    # False-positive controls on the producer table itself.
    controls = {}
    if not any(w in prod for w in ref):
        out = {"input": str(a.input), "words_compared": 0, "missing_from_input": len(missing),
               "unexpected_in_input": len(extra), "passed": False}
        (a.outdir / f"verify-{a.input.stem}.json").write_text(json.dumps(out, indent=1) + "\n")
        print(json.dumps(out, indent=1))
        sys.exit(1)
    w0 = next(w for w in ref if w in prod)
    bumped = [x for x in prod[w0]]
    k = max(range(len(bumped)), key=lambda i: abs(bumped[i]))
    bumped[k] *= 1 + mp.mpf(10) ** -10
    sc = max(abs(x) for x in ref[w0])
    controls["relative_1e-10_bump_detected"] = max(
        scaled(ref[w0][ref_orders.index(o)], bumped[orders.index(o)], sc) for o in common) > a.tol
    ws = [w for w in ref if w in prod]
    w1 = ws[len(ws) // 2]
    controls["swapped_word_detected"] = max(
        scaled(ref[w0][ref_orders.index(o)], prod[w1][orders.index(o)], sc) for o in common) > a.tol
    # A producer on the wrong side of the (P-pt)^2 cut gives conjugated coefficients.
    conj_hits = 0
    for w in ws:
        sc = max(abs(x) for x in ref[w])
        if max(scaled(ref[w][ref_orders.index(o)], mp.conj(prod[w][orders.index(o)]), sc) for o in common) > a.tol:
            conj_hits += 1
    controls["conjugated_input_detected"] = conj_hits > 0
    out = {
        "conjugated_input_words_failing": conj_hits,
        "input": str(a.input),
        "reference": str(a.reference),
        "words_compared": len([w for w in ref if w in prod]),
        "missing_from_input": len(missing),
        "unexpected_in_input": len(extra),
        "orders": common,
        "comparisons": len(common) * len([w for w in ref if w in prod]),
        "vanishing_reference_coefficients_compared": zeros_checked,
        "max_scaled_difference": mp.nstr(worst, 6),
        "tolerance": a.tol,
        "failures": failures[:20],
        "failure_count": len(failures),
        "words_without_poles_beyond_input_depth": len(absent_pole),
        "false_positive_controls": controls,
        "passed": not failures and not missing and not extra and len(absent_pole) == len(ref) and all(controls.values()),
    }
    (a.outdir / f"verify-{a.input.stem}.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))
    if not out["passed"]:
        sys.exit(1)


if __name__ == "__main__":
    main()
