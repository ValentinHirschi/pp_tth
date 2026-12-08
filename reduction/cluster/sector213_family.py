"""Native sector 213 as a one-loop box with a fractional massless line.

Canonical two-loop words use the D0937 family ordering of
``reduction/cluster/three_line_sunsets.py``.  Sector 213 keeps the lines

    A=(l-P)^2, B=(l-P+ptbar)^2-1, C=(l-pt)^2-1   (outer, loop l)
    K=(k-p1)^2, L=(k-l)^2                        (massless bubble, loop k)

and numerators l^2, (k-l+p2)^2, k^2, X=k.pt, Y=k.ptbar, Z=l.p2.  With
y=k-p1 and q=l-p1 the k bubble is integrated in closed form for any tensor
rank, which leaves the one-loop family

    J[aA,aB,aC,f,aN] = int d^Dl/(i pi^(D/2)) (l^2)^(-aN)
                       / (A^aA B^aB C^aC Ft^(f+eps)),   Ft = -(l-p1)^2 - i0.

Every two-loop word becomes G0 * sum_c coefficient(eps) * J, with the common
factor G0 = Gamma(eps) Gamma(1-eps)^2 / Gamma(2-2eps) of the unit bubble.
Nothing here depends on how eps is represented: the coefficient arithmetic
accepts Fractions (finite regulator) or the truncated Laurent series below.
"""

from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from math import factorial
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT / "reduction/cluster") not in sys.path:
    sys.path.insert(0, str(ROOT / "reduction/cluster"))

from three_line_sunsets import EDGES as EDGES_CHECK, LINES, dot  # noqa: E402

SECTOR = 213
OUTER = (0, 6, 7)  # A, B, C as canonical line indices
K_LINE, L_LINE = 4, 2
# One-loop propagator data (sign, shift over (p1,p2,pt,ptbar), mass^2).
PROPS = (
    (1, (-1, -1, 0, 0), 0),  # A
    (1, (-1, -1, 0, 1), 1),  # B
    (1, (0, 0, -1, 0), 1),  # C
    (-1, (-1, 0, 0, 0), 0),  # Ft = -(l-p1)^2
    (1, (0, 0, 0, 0), 0),  # N = l^2 (numerator only)
)
NAMES = ("A", "B", "C", "F", "N")


def mask(word):
    return sum(1 << i for i, n in enumerate(word[:8]) if n > 0)


class Kinematics:
    """Exact Gram matrix of (p1,p2,pt,ptbar) for chart (h,s,t13,t14,t23,t24)."""

    def __init__(self, chart):
        self.chart = tuple(map(Q, chart))
        coords = (Q(1), *self.chart)
        basis = [tuple(int(i == j) for j in range(4)) for i in range(4)]
        self.gram = [
            [sum(c * x for c, x in zip(dot(a, b), coords, strict=True)) for b in basis]
            for a in basis
        ]
        self._lforms()

    def sp(self, a, b):
        return sum(
            a[i] * b[j] * self.gram[i][j] for i in range(4) for j in range(4) if a[i] and b[j]
        )

    def _lforms(self):
        # Solve D_i = s_i (N + 2 l.r_i + r_i^2 - m_i^2) for N and l.e_j.
        # Unknown order: N, l.p1, l.p2, l.pt, l.ptbar.  Right-hand sides are
        # vectors over (A,B,C,Ft,N,1).
        rows = []
        for i, (sign, r, m2) in enumerate(PROPS):
            lhs = [Q(1), *(Q(2 * x) for x in r)]
            rhs = [Q(0)] * 6
            rhs[i] = Q(sign)  # D_i/s_i with s_i=+-1
            rhs[5] = -(self.sp(r, r) - m2)
            rows.append([lhs, rhs])
        n = 5
        for c in range(n):
            p = next(r for r in range(c, n) if rows[r][0][c])
            rows[c], rows[p] = rows[p], rows[c]
            inv = 1 / rows[c][0][c]
            rows[c] = [[x * inv for x in rows[c][0]], [x * inv for x in rows[c][1]]]
            for r in range(n):
                if r != c and rows[r][0][c]:
                    f = rows[r][0][c]
                    rows[r] = [
                        [x - f * y for x, y in zip(rows[r][0], rows[c][0])],
                        [x - f * y for x, y in zip(rows[r][1], rows[c][1])],
                    ]
        self.N_form = tuple(rows[0][1])
        self.l_dot = [tuple(rows[j + 1][1]) for j in range(4)]  # l.e_j

    def l_dot_vec(self, v):
        """Linear form of l.v over (A,B,C,Ft,N,1)."""
        out = [Q(0)] * 6
        for j, c in enumerate(v):
            if c:
                for k in range(6):
                    out[k] += c * self.l_dot[j][k]
        return out


# ---------------------------------------------------------------------------
# Polynomials over (A,B,C,Ft,N) with Fraction coefficients
# ---------------------------------------------------------------------------


def poly_mul(p, q):
    out = defaultdict(Q)
    for a, x in p.items():
        for b, y in q.items():
            out[tuple(i + j for i, j in zip(a, b))] += x * y
    return {k: v for k, v in out.items() if v}


def form_poly(form):
    out = {}
    for k in range(5):
        if form[k]:
            out[tuple(int(i == k) for i in range(5))] = form[k]
    if form[5]:
        out[(0,) * 5] = form[5]
    return out


def poly_pow(p, n):
    out = {(0,) * 5: Q(1)}
    for _ in range(n):
        out = poly_mul(out, p)
    return out


# ---------------------------------------------------------------------------
# Massless tensor bubble
# ---------------------------------------------------------------------------

P1, P2, PT, PTB = (tuple(int(i == j) for j in range(4)) for i in range(4))
TENSOR_VECTORS = (P1, P2, PT, PTB)


@cache
def wick(counts, gram_key):
    """Sum over partial pairings of y.v_i monomials.

    Returns {(j, unpaired counts): coefficient}, where each pair contributes
    v_a.v_b and each unpaired vector a factor q.v.
    """
    gram = gram_key
    counts = list(counts)
    t = next((i for i, n in enumerate(counts) if n), None)
    if t is None:
        return {(0, (0, 0, 0, 0)): Q(1)}
    out = defaultdict(Q)
    rest = counts.copy()
    rest[t] -= 1
    for (j, m), c in wick(tuple(rest), gram).items():
        m2 = list(m)
        m2[t] += 1
        out[(j, tuple(m2))] += c
    for u in range(4):
        n = rest[u]
        if n and gram[t][u]:
            r2 = rest.copy()
            r2[u] -= 1
            for (j, m), c in wick(tuple(r2), gram).items():
                out[(j + 1, m)] += c * n * gram[t][u]
    return {k: v for k, v in out.items() if v}


def pochhammer_ratio(base, k):
    """Gamma(base+k)/Gamma(base) for integer k; base supports field ops."""
    out = 1
    if k >= 0:
        for i in range(k):
            out = out * (base + i)
    else:
        for i in range(k, 0):
            out = out * (base + i)
        out = 1 / out
    return out


def bubble_factor(a1, a2, j, m, eps):
    """Coefficient of (Ft)^(-(n-j-D/2)) * (pairing sum) relative to G0.

    int d^Dy/(i pi^(D/2)) prod (y.v) / ((y^2+i0)^a1 ((y-q)^2+i0)^a2)
      = (-1)^n (-1/2)^j Gamma(n-j-D/2) Gamma(a2+m+D/2+j-n) Gamma(a1+D/2+j-n)
        / (Gamma(a1) Gamma(a2) Gamma(m+D+2j-n)) (-q^2-i0)^(D/2+j-n) * sum.
    """
    n = a1 + a2
    sign = (-1) ** n * (-1) ** j
    value = Q(sign, 2**j) / (factorial(a1 - 1) * factorial(a2 - 1))
    one = 1 - eps
    value = value * pochhammer_ratio(eps, n - j - 2)
    value = value * pochhammer_ratio(one, a2 + m + j - n + 1)
    value = value * pochhammer_ratio(one, a1 + j - n + 1)
    value = value / pochhammer_ratio(2 - 2 * eps, m + 2 * j - n + 2)
    return value


class BubbleMap:
    """Map sector-213 two-loop words onto one-loop J integrals."""

    def __init__(self, kin):
        self.kin = kin
        g = kin.gram
        self.gram_key = tuple(tuple(r) for r in g)
        # q.v = l.v - p1.v as linear forms over (A,B,C,Ft,N,1).
        self.q_dot = []
        for v in TENSOR_VECTORS:
            f = kin.l_dot_vec(v)
            f[5] -= kin.sp(P1, v)
            self.q_dot.append(form_poly(f))
        self.N = form_poly(kin.N_form)
        self.Z = form_poly(kin.l_dot_vec(P2))

    def structure(self, word):
        """Return {(J index, (a1,a2,j,m)): Fraction}; coefficient = sum of
        Fraction * bubble_factor(a1,a2,j,m,eps)."""
        w = tuple(word)
        if len(w) != 11 or mask(w) & ~SECTOR:
            raise ValueError(f"not in sector {SECTOR} or its daughters: {w}")
        aA, aB, aC = (w[i] for i in OUTER)
        a1, a2 = w[K_LINE], w[L_LINE]
        nN, nM, nK2 = -w[1], -w[3], -w[5]
        nX, nY, nZ = -w[8], -w[9], -w[10]
        if min(nN, nM, nK2, nX, nY, nZ) < 0:
            raise ValueError("unexpected denominator on a numerator line")
        kin = self.kin
        # k-side polynomial in (e_y2, e_L, n_p1, n_p2, n_pt, n_ptb) with
        # l-side polynomial coefficients.  y^2 = K, (y-q)^2 = L.
        one = {(0,) * 5: Q(1)}
        kpoly = {(0, 0, 0, 0, 0, 0): one}

        def kmul(factor):
            nonlocal kpoly
            out = defaultdict(dict)
            for km, lp in kpoly.items():
                for fm, fl in factor:
                    key = tuple(a + b for a, b in zip(km, fm))
                    prod_ = poly_mul(lp, fl)
                    tgt = out[key]
                    for mon, c in prod_.items():
                        tgt[mon] = tgt.get(mon, 0) + c
            kpoly = {k: {m: c for m, c in v.items() if c} for k, v in out.items()}

        e = lambda i: tuple(int(j == i) for j in range(6))  # noqa: E731
        # k^2 = y^2 + 2 y.p1
        for _ in range(nK2):
            kmul([(e(0), one), (e(2), {(0,) * 5: Q(2)})])
        # (k-l+p2)^2 = (y-q)^2 + 2 y.p2 - 2 q.p2
        for _ in range(nM):
            qp2 = {m: -2 * c for m, c in self.q_dot[1].items()}
            kmul([(e(1), one), (e(3), {(0,) * 5: Q(2)}), ((0,) * 6, qp2)])
        # k.pt = y.pt + p1.pt ; k.ptbar = y.ptbar + p1.ptbar
        for _ in range(nX):
            kmul([(e(4), one), ((0,) * 6, {(0,) * 5: kin.sp(P1, PT)})])
        for _ in range(nY):
            kmul([(e(5), one), ((0,) * 6, {(0,) * 5: kin.sp(P1, PTB)})])
        lfac = poly_mul(poly_pow(self.N, nN), poly_pow(self.Z, nZ))
        out = defaultdict(Q)
        for (eK, eL, *counts), lp in kpoly.items():
            b1, b2 = a1 - eK, a2 - eL
            if b1 <= 0 or b2 <= 0:
                continue  # scaleless massless bubble
            for (j, unpaired), c in wick(tuple(counts), self.gram_key).items():
                m = sum(unpaired)
                qpoly = {(0,) * 5: c}
                for v, k in enumerate(unpaired):
                    if k:
                        qpoly = poly_mul(qpoly, poly_pow(self.q_dot[v], k))
                total = poly_mul(poly_mul(qpoly, lp), lfac)
                f0 = b1 + b2 - j - 2
                for (xA, xB, xC, xF, xN), coeff in total.items():
                    idx = (aA - xA, aB - xB, aC - xC, f0 - xF, -xN)
                    out[(idx, (b1, b2, j, m))] += coeff
        return {k: v for k, v in out.items() if v}

    def expand(self, word, eps, structure=None):
        s = self.structure(word) if structure is None else structure
        cache_ = {}
        out = {}
        for (idx, key), c in s.items():
            if key not in cache_:
                cache_[key] = bubble_factor(*key, eps)
            term = cache_[key] * c
            out[idx] = out[idx] + term if idx in out else term
        return out


def scaleless(idx):
    aA, aB, aC, f, aN = idx
    return aB <= 0 and aC <= 0


# ---------------------------------------------------------------------------
# One-loop IBP relations
# ---------------------------------------------------------------------------


class IBP:
    def __init__(self, kin):
        self.kin = kin
        self.vectors = [None, P1, P2, PT, PTB]  # None stands for l
        self.forms = {}
        for vi, v in enumerate(self.vectors):
            for i, (sign, r, _) in enumerate(PROPS):
                # 2 s_i v.(l + r_i) over (A,B,C,Ft,N,1)
                if v is None:
                    f = list(kin.N_form)
                    lr = kin.l_dot_vec(r)
                    f = [a + b for a, b in zip(f, lr)]
                else:
                    f = kin.l_dot_vec(v)
                    f[5] += kin.sp(v, r)
                self.forms[vi, i] = [2 * sign * x for x in f]

    def equation(self, seed, eps):
        """IBP for d/dl.v on J[seed]; returns {index: coefficient}."""
        out_all = []
        for vi in range(len(self.vectors)):
            out = defaultdict(lambda: 0)
            if vi == 0:
                out[seed] = out[seed] + (4 - 2 * eps)
            for i in range(5):
                a = seed[i] + eps if i == 3 else seed[i]
                if i != 3 and a == 0:
                    continue
                form = self.forms[vi, i]
                raised = list(seed)
                raised[i] += 1
                for k in range(6):
                    c = form[k]
                    if not c:
                        continue
                    idx = list(raised)
                    if k < 5:
                        idx[k] -= 1
                    idx = tuple(idx)
                    out[idx] = out[idx] - a * c
            out_all.append({k: v for k, v in out.items() if not scaleless(k)})
        return out_all
