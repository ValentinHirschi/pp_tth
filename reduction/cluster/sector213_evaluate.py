"""Express sector-213 words through the nine archived T1 canonical masters.

For each word w the exact Laurent series S_{w,r}(eps) satisfy

    I_w = sum_r S_{w,r}(eps) * T1_r(eps) / root_r ,

where T1_r are the published canonical rows 5,6,7,8,17,18,19,39,40 (weights 0
through 4, two boundary transports) and root_r the principal-sheet square root
in the row normalization.  Signed sums contract the exact weights with S first,
so the canonical depth requirement is checked on the contracted series.
"""

import hashlib
import json
from fractions import Fraction as Q

import mpmath as mp

from sector213_family import EDGES_CHECK, BubbleMap, Kinematics, bubble_factor, scaleless
from sector213_masters import ORDER, ROWS, crossed, roots, row_terms
from sector213_rational import Laurent, peval, rational_laurent
from sector213_tables import MASTERS

ORDERS = tuple(range(-4, 1))


def eps_series():
    return Laurent(1, [Q(1)], Laurent.CAP)


def poly_series(p):
    return rational_laurent([Q(x) for x in p], [Q(1)], Laurent.CAP) if any(p) else Laurent(0, [], Laurent.CAP)


class Reduction:
    def __init__(self, chart, tables_doc):
        if tables_doc["chart"] != [str(Q(x)) for x in chart]:
            raise ValueError("reduction table belongs to another event")
        self.chart = chart
        self.kin = Kinematics(chart)
        self.bm = BubbleMap(self.kin)
        self.targets = {tuple(j) for j in tables_doc["targets"]}
        self.rational = {
            tuple(j): {tuple(m): ([Q(x) for x in n], [Q(x) for x in d]) for m, n, d in ms}
            for j, ms in tables_doc["table"]
        }
        self.c = {
            j: {m: rational_laurent(n, d, Laurent.CAP) for m, (n, d) in row.items()}
            for j, row in self.rational.items()
        }
        self.E = eps_series()
        self.rows = row_terms(chart)
        self._master_matrix()

    def master_coefficients(self, word, eps=None, numeric=False):
        """A_{w,m}: I_w = G0 sum_m A_{w,m} J_m."""
        e = self.E if eps is None else eps
        out = {}
        for j, beta in self.bm.expand(word, e).items():
            if scaleless(j):
                continue
            if j not in self.targets:
                raise ValueError(f"{j} outside the reduction support")
            row = self.rational.get(j, {}) if numeric else self.c.get(j, {})
            for m, c in row.items():
                if numeric:
                    num, den = c
                    c = _peval_mp(num, e) / _peval_mp(den, e)
                t = beta * c
                out[m] = out[m] + t if m in out else t
        return out

    def _master_matrix(self):
        # R[r][m]: T1_r / root_r = G0 sum_m R[r][m] J_m
        R = []
        for r in ORDER:
            _, terms = self.rows[r]
            row = {m: Laurent(0, [], Laurent.CAP) for m in MASTERS}
            for poly, w in terms:
                p = poly_series(poly)
                for m, a in self.master_coefficients(w).items():
                    row[m] = row[m] + p * a
            R.append([row[m] for m in MASTERS])
        self.R = R
        self.Rinv = invert(R)

    def word_series(self, word):
        """S_{w,r} for r in ORDER."""
        a = self.master_coefficients(word)
        out = []
        for ri in range(len(ORDER)):
            s = Laurent(0, [], Laurent.CAP)
            for mi, m in enumerate(MASTERS):
                if m in a:
                    s = s + a[m] * self.Rinv[mi][ri]
            out.append(s)
        return out

    # Numeric route at complex eps, used only by the regulator contour check.
    def numeric_word_vector(self, word, e, Rinv_num):
        a = self.master_coefficients(word, e, numeric=True)
        return [
            mp.fsum(a[m] * Rinv_num[mi][ri] for mi, m in enumerate(MASTERS) if m in a)
            for ri in range(len(ORDER))
        ]

    def numeric_inverse(self, e):
        R = []
        for r in ORDER:
            _, terms = self.rows[r]
            row = {m: mp.mpc(0) for m in MASTERS}
            for poly, w in terms:
                p = _peval_mp(poly, e)
                for m, a in self.master_coefficients(w, e, numeric=True).items():
                    row[m] += p * a
            R.append([row[m] for m in MASTERS])
        return mp.inverse(mp.matrix(R)).tolist()


def _peval_mp(p, e):
    v = mp.mpc(0)
    for c in reversed(p):
        v = v * e + (mp.mpf(c.numerator) / c.denominator if isinstance(c, Q) else c)
    return v


def invert(M):
    """Gauss-Jordan inverse over truncated Laurent series (lowest-valuation pivots)."""
    n = len(M)
    A = [list(r) + [Laurent.const(int(i == j), Laurent.CAP) for j in range(n)] for i, r in enumerate(M)]
    for c in range(n):
        p = min((r for r in range(c, n) if A[r][c].c), key=lambda r: A[r][c].v)
        A[c], A[p] = A[p], A[c]
        inv = A[c][c].inverse()
        A[c] = [x * inv for x in A[c]]
        for r in range(n):
            if r != c and A[r][c].c:
                f = A[r][c]
                A[r] = [x - f * y for x, y in zip(A[r], A[c])]
    return [row[n:] for row in A]


# ---------------------------------------------------------------------------
# Archived canonical T1 rows
# ---------------------------------------------------------------------------


def load_bank(path, chart):
    raw = path.read_bytes()
    bank = json.loads(raw)
    h, s, t13, t14, t23, t24 = map(Q, chart)
    c = crossed(chart)
    expect = [c[k] for k in ("v12", "v23", "v34", "v45", "v15", "m", "q")]
    w = bank["native_routing_witness"]
    rho = {e["edge"]: e["rho"] for e in w["edges"]}
    if (
        list(map(Q, bank["native_event"]["coordinates"])) != list(map(Q, chart))
        or list(map(Q, bank["top_crossed_paper_chart"])) != expect
        or bank["ordering"] != ["v12", "v23", "v34", "v45", "v15", "mt²", "q²"]
        or (w["parent"], w["beam_exchange"], w["top_exchange"]) != ("T1", False, True)
        or [rho.get(EDGES_CHECK[i]) for i in (0, 6, 7, 4, 2)] != [1, 2, 3, 5, 7]
        or [x["source"] for x in bank["sources"]] != ["s4", "s0"]
        or not all(x["all_physical_destination_sheets_checked"] for x in bank["sources"])
    ):
        raise ValueError("T1 bank has a different event, crossing, routing or sheet")
    canon = {r["published_row"]: r["coefficients"] for r in bank["canonical"]}
    out = {}
    for b, pre, err in (("s4", "", "primary_error"), ("s0", "alternate_", "alternate_error")):
        rows = []
        for r in ORDER:
            co = canon[r]
            if [x["weight"] for x in co] != list(range(5)):
                raise ValueError(f"T1 row {r} lacks weights 0-4")
            rows.append(
                (
                    [mp.mpc(x[pre + "re"], x[pre + "im"]) for x in co],
                    [mp.mpf(x[err]) for x in co],
                )
            )
        out[b] = rows
    return out, hashlib.sha256(raw).hexdigest()


def scalar_series(S, bank, root_values, upto):
    """Laurent coefficients of sum_r S_r T1_r/root_r through eps^upto."""
    lo = min((s.v for s in S if s.c), default=0)
    depth = min((s.v + 5 for s in S if s.c), default=upto + 1)  # T1 known through eps^4
    known = min(depth - 1, min(s.prec for s in S) - 1 + 0, upto)
    out = {}
    for b, rows in bank.items():
        vals, errs = [], []
        for n in range(lo, known + 1):
            z, e = mp.mpc(0), mp.mpf(0)
            for s, (can, err), r in zip(S, rows, ORDER):
                if not s.c:
                    continue
                rv = root_values[r]
                for k in range(s.v, n + 1):
                    j = n - k
                    if 0 <= j <= 4:
                        c = s.coeff(k)
                        if c:
                            cm = mp.mpf(c.numerator) / c.denominator
                            z += cm * can[j] / rv
                            e += abs(cm) * err[j] / abs(rv)
            vals.append(z)
            errs.append(e)
        out[b] = (lo, vals, errs)
    return out, known


def contract(weight_series, S_by_word, nroots):
    """K_r = sum_w W_w S_{w,r} for one real weight component."""
    K = [Laurent(0, [], Laurent.CAP) for _ in range(nroots)]
    for w, W in weight_series.items():
        if not W.c:
            continue
        for i, s in enumerate(S_by_word[w]):
            if s.c:
                K[i] = K[i] + W * s
    return K


def signed_series(K_re, K_im, bank, root_values):
    """sum_r (K_re + i K_im)_r T1_r/root_r through eps^0; checks canonical depth."""
    for K in (K_re, K_im):
        for s, r in zip(K, ORDER):
            if s.c and s.v < -4:
                raise ValueError(f"T1 row {r} would need canonical weight above four")
            if s.prec < 1:
                raise ValueError("insufficient tracked precision in the contracted series")
    out = {}
    for b, rows in bank.items():
        vals, errs = [], []
        for n in ORDERS:
            z, e = mp.mpc(0), mp.mpf(0)
            for sr, si, (can, err), r in zip(K_re, K_im, rows, ORDER):
                rv = root_values[r]
                for j in range(5):
                    k = n - j
                    a, bb = sr.coeff(k), si.coeff(k)
                    if a or bb:
                        c = mp.mpc(mp.mpf(a.numerator) / a.denominator, mp.mpf(bb.numerator) / bb.denominator)
                        z += c * can[j] / rv
                        e += abs(c) * err[j] / abs(rv)
            vals.append(z)
            errs.append(e)
        out[b] = (vals, errs)
    return out


def row_roots(chart):
    values, radicands = roots(chart)
    return {r: values[ROWS[r][1]] for r in ORDER}, radicands


def min_valuation(K):
    return min((s.v for s in K if s.c), default=None)
