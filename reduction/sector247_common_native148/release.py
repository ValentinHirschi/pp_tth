"""Complete grouped native-247 row on native mask 148 = T1 sector 84, rows T1[7] and T1[8], at the archived 500 GeV
point.  Standard library only (no mpmath, no network, no temporary files, no native binary, no subprocess).

From the tracked package files (exact Q(eps) coefficients, an extract of the review's fresh-field evaluations, literal T1
tables, producer and reviewer reference numbers, provenance) and the tracked repository inputs (D0409 transports s4/s0,
the native planar bank, the scalar-request kinematics, the released four-line, five-line, native23_86, native149_101,
native165, native100 and native84 fixtures, the released D0409 complete-95 fixture and the released sector247_feed
coefficients), this script

  * verifies MANIFEST.sha256 (every shipped file and every repository input, complete, nothing extra);
  * derives the crossing of native 247 onto T1 223 and native 148 -> T1 sector 84 -> rows 7 and 8, the four feeding
    six-line parents, the 15-mask Boolean lattice on {D1, D2, D6, D7} (32 Hasse edges, 24 paths), the producer's 28
    adjacent routed edges plus 4 skip feeds, the 36 rows below T1 223;
  * parses the literal basis.m rows T1[7], T1[8] and re-derives from them the raw directions X148 = T1[7]/eps^2 =
    (1 + v34) W37 and Y148 = T1[8]/eps^2 = 2 W37 - v34 W57 as dotted native integrals; the released D0409 linear map of
    S84_37, S84_57 must be their exact inverse;
  * re-derives the sunset virtuality s = (p1 - pt)^2 = 1 + v34 = native t13 < 0 (below threshold: real, no cut) and
    evaluates the one-mass sunset in closed form (Gamma functions x 2F1, Cauchy contour in eps) against the tabulated
    T1[7], T1[8] of s4, s0 and the bank; s = 1 - v34, s = -v34 (the producer's rejected Q^2), the uncrossed chart and s
    without m_t^2 must fail;
  * reproduces the published rows-7/8 contributions of the released complete-95 diagram from its exact S84_37/S84_57
    coefficients through the literal rotation and the s4 masters; the uncrossed chart, swapped rows, a flipped Y sign
    and an eps power off by one must fail with the review's values;
  * checks the CRT reconstruction threshold of both fits and the lowest eps orders, re-evaluates every shipped column-16
    function modulo the review's fresh primes (both 247 orderings, alternate plans), the W-basis route, the sum of the
    four single-parent shares, their ordering dependence, and fresh-field corruptions (a doubled or omitted parent, one
    share as the total, mixed-ordering shares), which must disagree everywhere;
  * runs the cross-check with the producer's argument list (RUNSET MUTATE PRIMES EPS): every error is fatal, and the
    producer's own failure mode (the empty MUTATE slot left out) must stop with its reason;
  * rotates the released sector247_feed 215-only share (S84_37, S84_57) onto X148/Y148: it must equal the review's
    from215 share in both 247 orderings and must differ from the complete class (never added);
  * checks exact Q(eps) identity of every function shared with the released four-line (212), five-line (244, 214, 213,
    181, 151), native23_86 (151, 214), native149_101 (151, 181, 213 and X149 = the released T1[17] coefficient),
    native165 (181), native100 (244) and native84 (sources 245/215, 244, 214, 213, 212) fixtures;
  * contracts the complete class with s4, s0 and the bank (transport-route check, s0 lineage): both flavours,
    total / induced / direct, every raw order, the exp(2 gamma_E eps) measure, the T1[7]/T1[8] split, s4 - s0 and the
    propagated T1 bound; recomputes every printed producer number and the reviewer's own contraction values;
  * forms the exact spin / orientation ledger (total kind), the class split, the binary64 top-mass control, the
    contraction-level negative controls (uncrossed chart, X/Y sign flips, row swap 7 <-> 8, bank), counts the public
    row union, scans every shipped text for private strings and compares everything with the tracked projections.json
    (or writes one with --output).

Every check group must compare something: a group with nothing compared fails the replay.

    python3 -B -I reduction/sector247_common_native148/release.py
    python3 -B -I reduction/sector247_common_native148/release.py --output OUT/projections.json
    python3 -B -I reduction/sector247_common_native148/release.py --manifest     (rewrite MANIFEST.sha256 only)
    python3 -B -I reduction/sector247_common_native148/release.py xcheck RUNSET MUTATE PRIMES EPS
"""
import argparse
import ast
import gzip
import hashlib
import itertools
import json
import math
import re
import sys
import time
from decimal import Decimal as D, getcontext, localcontext
from fractions import Fraction as Q
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
PKG = "reduction/sector247_common_native148"
PREC = 80
getcontext().prec = PREC

# ------------------------------------------------------------------------------------------------ target
TARGET = {
    "native": 148,                         # D3 D5 D8
    "T1_sector": 84,
    "rows": {"X148": 7, "Y148": 8},        # raw direction -> T1 row; raw direction = T1[row] / eps^EPS_POWER
    "eps_power": 2,
    "row_text": {7: "Topology[{0, 0, 1, 0, 1, 0, 1, 0, 0, 0, 0}, Insertion[(ep^2*(mTsq + v34))/(z3*z7)]]",
                 8: "Topology[{0, 0, 1, 0, 1, 0, 1, 0, 0, 0, 0}, Insertion[(ep^2*((2*mTsq)/z3 - v34/z5))/z7]]"},
    "u_symbol": "v34",                     # the chart variable of the rows: X = (1 + u) W1, Y = 2 W1 - u W2
    "sources": [246, 245, 215, 183],
    "lowest_order": {"X148": -2, "Y148": -2},
    "d0409_raw": {"S84_37": "W37", "S84_57": "W57"},
    "x149_row": 17,                        # released native149_101 direction X149 = I149(D3^2) = T1[17]/(eps^3 c17)
}
INPUTS = {
    "table": "benchmarks/two-loop-D0409-matched-masters.json",
    "alternate": "benchmarks/two-loop-D0409-independent-sources.json",
    "bank": "benchmarks/oracle/native_planar/bank-archived.json.gz",
    "requests": "benchmarks/two-loop-D0496-D0937-family-scalar-requests.json",
    "four_line": "reduction/sector247_common_four_line/coefficients.json.gz",
    "four_line_spin": "reduction/sector247_common_four_line/spin-coefficients.json.gz",
    "five_line": "reduction/sector247_common_five_line/coefficients.json.gz",
    "native23_86": "reduction/sector247_common_native23_86/coefficients.json.gz",
    "native149_101": "reduction/sector247_common_native149_101/coefficients.json.gz",
    "native149_101_tables": "reduction/sector247_common_native149_101/paper-tables.json",
    "native165": "reduction/sector247_common_native165/coefficients.json.gz",
    "native100": "reduction/sector247_common_native100/coefficients.json.gz",
    "native84": "reduction/sector247_common_native84/coefficients.json.gz",
    "d0409_95": "reduction/fixtures/two-loop-gg-d0409-complete-95-ordinary.json.gz",
    "sector247_feed": "reduction/sector247_feed/coefficients.json.gz",
}
FIXTURES = ("coefficients.json.gz", "ledger.json.gz", "paper-tables.json", "producer.json", "review.json")
SHIPPED = ("README.md", "build.py", "release.py", "test_release.py", "verify_archive.py", "provenance.json",
           "projections.json", "clean-replay.json") + FIXTURES
MANIFEST = "MANIFEST.sha256"
MT_DEC = Q(1733, 10)
MT_BIN64 = Q(3048725841497293, 17592186044416)            # float(173.3).as_integer_ratio()
FLAVOURS = ("n_l^0", "n_l^1")
KINDS = ("total", "induced", "direct")
SOURCES = ("s4", "s0", "bank")
TOP = 247
EXPECTED_LINE_MAP = {1: 1, 2: 4, 3: 5, 5: 7, 6: 8, 7: 2, 8: 3}
PRECISION = 24
SIDE = +1                                                   # Feynman prescription m^2 - i0  ->  s + i0 (s > 1 only)


class ReleaseError(Exception):
    pass


def check(cond, msg):
    if not cond:
        raise ReleaseError(msg)


def group(name, compared, equal):
    """A check group passes only if it compared something and everything it compared is equal."""
    check(compared > 0, f"check group '{name}' compared nothing")
    check(equal == compared, f"check group '{name}': {equal}/{compared} equal")
    return f"{equal}/{compared}"


def sha256_bytes(b):
    return hashlib.sha256(b).hexdigest()


# ----------------------------------------------------------------------------------------------- numerics (stdlib)
def dec(x):
    if isinstance(x, D):
        return +x
    if isinstance(x, str):
        return +D(x)
    x = Q(x)
    return D(x.numerator) / D(x.denominator)


def fmt(x, n=PRECISION):
    x = dec(x)
    if not x:
        return "0"
    s = f"{x:.{n - 1}e}"
    mant, exp = s.split("e")
    return f"{mant}e{int(exp)}"


def pi_dec():
    with localcontext() as c:
        c.prec = PREC + 10
        lasts, t, s, n, na, d_, da = 0, D(3), D(3), 1, 0, 0, 24
        while s != lasts:
            lasts = s
            n, na = n + na, na + 8
            d_, da = d_ + da, da + 32
            t = (t * n) / d_
            s += t
    return +s


def euler_gamma_dec():
    """Brent-McMillan: gamma = U/V - O(exp(-4n)); n = 60 gives ~1e-104."""
    with localcontext() as c:
        c.prec = PREC + 30
        n = 60
        nn = D(n * n)
        a = -D(n).ln()
        b = D(1)
        u, v = a, D(1)
        tiny = D(10) ** (-(PREC + 25))
        k = 1
        while True:
            b = b * nn / (k * k)
            a = (a * nn / k + b) / k
            u += a
            v += b
            if k > n and abs(a) < tiny * abs(u) and b < tiny * v:
                break
            k += 1
        return +(u / v)


PI = pi_dec()
GAMMA_E = euler_gamma_dec()
PI_REF = "3.14159265358979323846264338327950288419716939937510582097494"
GAMMA_REF = "0.577215664901532860606512090082402431042159335939923598805767"
check(abs(PI - D(PI_REF)) < D("1e-59") and abs(GAMMA_E - D(GAMMA_REF)) < D("1e-59"), "pi / gamma_E constants")


def with_exp(by_order):
    """Finite part of e^{2 gamma_E eps} * sum_k c_k eps^k (k <= 0)."""
    g = 2 * GAMMA_E
    return sum((dec(c) * g ** (-k) / math.factorial(-k) for k, c in by_order.items() if k <= 0), D(0))


# ----------------------------------------------------------------------------------------------- complex Decimal
class Cx:
    """Minimal complex arithmetic on Decimal (the closed-form sunset only)."""
    __slots__ = ("re", "im")

    def __init__(self, re, im=0):
        self.re, self.im = dec(re), dec(im)

    def __add__(a, b):
        b = cx(b)
        return Cx(a.re + b.re, a.im + b.im)

    __radd__ = __add__

    def __sub__(a, b):
        b = cx(b)
        return Cx(a.re - b.re, a.im - b.im)

    def __rsub__(a, b):
        return cx(b) - a

    def __mul__(a, b):
        b = cx(b)
        return Cx(a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re)

    __rmul__ = __mul__

    def __truediv__(a, b):
        b = cx(b)
        d = b.re * b.re + b.im * b.im
        return Cx((a.re * b.re + a.im * b.im) / d, (a.im * b.re - a.re * b.im) / d)

    def __rtruediv__(a, b):
        return cx(b) / a

    def __neg__(a):
        return Cx(-a.re, -a.im)

    def __abs__(a):
        return (a.re * a.re + a.im * a.im).sqrt()


def cx(x):
    return x if isinstance(x, Cx) else Cx(x)


def _sin_cos(x):
    tp = 2 * PI
    x = x - tp * (x / tp).to_integral_value()
    s, c, term, k = D(0), D(0), D(1), 0
    eps = D(10) ** (-(getcontext().prec + 2))
    while True:                                  # term = x^k / k!
        if k % 4 == 0:
            c += term
        elif k % 4 == 1:
            s += term
        elif k % 4 == 2:
            c -= term
        else:
            s -= term
        k += 1
        term = term * x / k
        if abs(term) < eps and k > 4:
            return s, c


def _atan(x):
    """arctan for real Decimal x via argument halving and the Taylor series."""
    if x < 0:
        return -_atan(-x)
    if x > 1:
        return PI / 2 - _atan(1 / x)
    halvings = 0
    while x > D("0.05"):
        x = x / (1 + (1 + x * x).sqrt())
        halvings += 1
    s, term, k, x2 = D(0), x, 0, x * x
    eps = D(10) ** (-(getcontext().prec + 2))
    while abs(term) > eps:
        s += term / (2 * k + 1)
        term = -term * x2
        k += 1
    return s * (2 ** halvings)


def _atan2(y, x):
    if x > 0:
        return _atan(y / x)
    if x < 0:
        return _atan(y / x) + (PI if y >= 0 else -PI)
    return PI / 2 if y > 0 else -PI / 2


def cexp(z):
    s, c = _sin_cos(z.im)
    m = z.re.exp()
    return Cx(m * c, m * s)


def clog(z):
    return Cx(((z.re * z.re + z.im * z.im).ln()) / 2, _atan2(z.im, z.re))


def bernoulli(n):
    """B_0 .. B_n exact (Akiyama-Tanigawa), B_1 = +1/2 convention (only even indices are used)."""
    a, out = [Q(0)] * (n + 1), []
    for m in range(n + 1):
        a[m] = Q(1, m + 1)
        for j in range(m, 0, -1):
            a[j - 1] = j * (a[j - 1] - a[j])
        out.append(a[0])
    return out


_B = bernoulli(80)
_STIRLING = [Q(_B[2 * k], 2 * k * (2 * k - 1)) for k in range(1, 40)]


def cgamma(z):
    """Gamma(z) for complex Decimal z away from the poles: shift to Re >= 40, Stirling series (error < 1e-60)."""
    z = cx(z)
    shift, w, prod = 0, z, Cx(1)
    while w.re < 40:
        prod = prod * w
        w = w + 1
        shift += 1
    lw = clog(w)
    s = (w - D("0.5")) * lw - w + (2 * PI).ln() / 2
    wp, w2 = w, w * w
    for c in _STIRLING:
        s = s + Cx(dec(c)) / wp
        wp = wp * w2
    return cexp(s) / prod


def hyp2f1_series(a, b, c, x):
    """2F1(a, b; c; x) by its series, |x| < 1 (x real Decimal)."""
    term, s, n = Cx(1), Cx(1), 0
    eps = D(10) ** (-(getcontext().prec - 3))
    while True:
        term = term * (a + n) * (b + n) / ((c + n) * (n + 1)) * x
        s = s + term
        n += 1
        if abs(term) < eps * abs(s) and n > 5:
            return s


def hyp2f1_beyond_one(a, b, c, s, side):
    """2F1(a, b; c; s + side*i0) for real |s| > 1 by the 1/z transformation (DLMF 15.8.2): log(-z) = ln s - side*i*pi
    above the cut (s > 1), log(-z) = ln(-s) for s < -1."""
    dab = a - b
    check(abs(dab.im) > D("1e-30") or abs(dab.re - dab.re.to_integral_value()) > D("1e-30"),
          "2F1 1/z transformation: a - b is an integer (degenerate case, not needed here)")
    lmz = Cx(s.ln(), -side * PI) if s > 1 else Cx((-s).ln(), 0)
    t1 = cgamma(c) * cgamma(b - a) / (cgamma(b) * cgamma(c - a)) * cexp(-a * lmz) * hyp2f1_series(a, a - c + 1, a - b + 1, 1 / s)
    t2 = cgamma(c) * cgamma(a - b) / (cgamma(a) * cgamma(c - b)) * cexp(-b * lmz) * hyp2f1_series(b, b - c + 1, b - a + 1, 1 / s)
    return t1 + t2


def hyp2f1(a, b, c, s, side):
    if abs(s) > 1:
        return hyp2f1_beyond_one(a, b, c, s, side)
    check(abs(s) < 1, "closed form: |s| = 1 is not needed here")
    return hyp2f1_series(a, b, c, s)


def sunset(am, a5, ab, eps, s, side):
    """One-mass sunset, measure d^Dl/(i pi^{D/2}) per loop, m = 1: massive line power am, massless bubble powers a5, ab.
    Massless bubble -> G(a5, ab) (-(k)^2)^(D/2 - a5 - ab); outer one-mass bubble with external momentum squared s."""
    d2 = 2 - eps
    e = a5 + ab - d2
    gb = cgamma(e) * cgamma(d2 - a5) * cgamma(d2 - ab) / (cgamma(Cx(a5)) * cgamma(Cx(ab)) * cgamma(2 * d2 - a5 - ab))
    outer = cgamma(am + e - d2) * cgamma(d2 - e) / (cgamma(Cx(am)) * cgamma(d2))
    sign = -1 if (am + a5 + ab) % 2 else 1
    return gb * outer * hyp2f1(am + e - d2, e, d2, s, side) * sign


# ----------------------------------------------------------------------------------------------- exact algebra
def rat(pair):
    return [Q(x) for x in pair[0]], [Q(x) for x in pair[1]]


def pmul(a, b):
    out = [Q(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] += x * y
    return out


def padd(a, b, s=1):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) + s * (b[i] if i < len(b) else 0) for i in range(n)]


def radd(a, b, s=1):
    (n1, d1), (n2, d2) = a, b
    return padd(pmul(n1, d2), pmul(n2, d1), s), pmul(d1, d2)


def rscale(a, c):
    return [x * c for x in a[0]], a[1]


def rational_equal(a, b):
    return not any(padd(pmul(a[0], b[1]), pmul(b[0], a[1]), -1))


def laurent(num, den, high):
    """Exact Laurent coefficients {k: Fraction} of num/den for k <= high."""
    if not any(num):
        return {}
    vn = next(i for i, x in enumerate(num) if x)
    vd = next(i for i, x in enumerate(den) if x)
    n, d = num[vn:], den[vd:]
    v = vn - vd
    terms = high - v + 1
    if terms <= 0:
        return {}
    inv = [1 / d[0]]
    for k in range(1, terms):
        inv.append(-sum(d[j] * inv[k - j] for j in range(1, min(k, len(d) - 1) + 1)) / d[0])
    out = {}
    for k in range(terms):
        c = sum(n[i] * inv[k - i] for i in range(min(k, len(n) - 1) + 1))
        if c:
            out[k + v] = c
    return out


def mod_eval(r, x, p):
    def ev(poly):
        acc = 0
        for c in reversed(poly):
            acc = (acc * x + c.numerator % p * pow(c.denominator % p, -1, p)) % p
        return acc
    d = ev(r[1])
    return None if d == 0 else ev(r[0]) * pow(d, -1, p) % p


def lines(mask):
    return [k for k in range(1, 9) if mask >> (k - 1) & 1]


# ----------------------------------------------------------------------------------------------- literal text algebra
def parse_insertion(expr, env):
    """Literal basis.m insertion -> {(eps power, (z1..z8 powers)): Fraction}; names in env are chart values."""
    def mono(ep=0, z=(0,) * 8, c=Q(1)):
        return {(ep, z): c}

    def mul(a, b):
        out = {}
        for (e1, z1), c1 in a.items():
            for (e2, z2), c2 in b.items():
                k = (e1 + e2, tuple(x + y for x, y in zip(z1, z2)))
                out[k] = out.get(k, 0) + c1 * c2
        return {k: v for k, v in out.items() if v}

    def add(a, b, s=1):
        out = dict(a)
        for k, v in b.items():
            out[k] = out.get(k, 0) + s * v
        return {k: v for k, v in out.items() if v}

    def ev(n):
        if isinstance(n, ast.Expression):
            return ev(n.body)
        if isinstance(n, ast.Constant) and isinstance(n.value, int):
            return mono(c=Q(n.value))
        if isinstance(n, ast.Name):
            if n.id == "ep":
                return mono(ep=1)
            m = re.fullmatch(r"z([1-8])", n.id)
            if m:
                return mono(z=tuple(int(i == int(m.group(1)) - 1) for i in range(8)))
            check(n.id in env, f"unknown symbol {n.id} in a literal row")
            return mono(c=env[n.id])
        if isinstance(n, ast.UnaryOp) and isinstance(n.op, ast.USub):
            return mul(mono(c=Q(-1)), ev(n.operand))
        if isinstance(n, ast.BinOp):
            a, b = ev(n.left), ev(n.right)
            if isinstance(n.op, ast.Add):
                return add(a, b)
            if isinstance(n.op, ast.Sub):
                return add(a, b, -1)
            if isinstance(n.op, ast.Mult):
                return mul(a, b)
            if isinstance(n.op, ast.Div):
                check(len(b) == 1, "division by a non-monomial in a literal row")
                (e, z), c = next(iter(b.items()))
                return mul(a, mono(-e, tuple(-x for x in z), 1 / c))
            if isinstance(n.op, ast.Pow) and len(b) == 1 and next(iter(b)) == (0, (0,) * 8):
                k = next(iter(b.values()))
                check(k.denominator == 1 and k >= 0, "non-integer power in a literal row")
                out = mono()
                for _ in range(int(k)):
                    out = mul(out, a)
                return out
        raise ReleaseError(f"unsupported node in a literal row: {ast.dump(n)[:60]}")
    return ev(ast.parse(expr.replace("^", "**"), mode="eval"))


def split_row(text):
    m = re.fullmatch(r"Topology\[\{([^}]*)\}, Insertion\[(.*)\]\]", text)
    check(m is not None, f"not a literal basis.m row: {text[:60]}")
    return [int(x) for x in m.group(1).split(",")], m.group(2)


# ----------------------------------------------------------------------------------------------- inputs and manifest
def package_listing(here=HERE):
    out = {}
    for p in sorted(here.iterdir()):
        if p.is_file():
            out[p.name] = p.read_bytes()
        elif p.name != "__pycache__":
            out[p.name + "/"] = b""
    return out


def read_files(root=ROOT, here=HERE):
    files = {f"{PKG}/{k}": v for k, v in package_listing(here).items()}
    for rel in INPUTS.values():
        files[rel] = (root / rel).read_bytes()
    return files


def parse_manifest(text):
    entries = {}
    for line in text.splitlines():
        m = re.fullmatch(r"([0-9a-f]{64})  (\S+)", line)
        check(m is not None, f"malformed manifest line: {line[:80]!r}")
        check(m.group(2) not in entries, f"duplicate manifest entry {m.group(2)}")
        entries[m.group(2)] = m.group(1)
    return entries


def manifest_text(files):
    rows = [(files[f"{PKG}/{name}"], name) for name in sorted(SHIPPED)]
    rows += [(files[rel], "../../" + rel) for rel in sorted(INPUTS.values())]
    return "".join(f"{sha256_bytes(b)}  {p}\n" for b, p in rows)


def verify_manifest(files):
    key = f"{PKG}/{MANIFEST}"
    check(key in files, "MANIFEST.sha256 missing")
    entries = parse_manifest(files[key].decode())
    check(not privacy_hits(files[key].decode()), "privacy scan: MANIFEST.sha256")
    present = {k[len(PKG) + 1:] for k in files if k.startswith(PKG + "/")} - {MANIFEST}
    listed_pkg = {p for p in entries if not p.startswith("../")}
    listed_repo = {p[6:] for p in entries if p.startswith("../../")}
    check(listed_pkg == set(SHIPPED), f"manifest package entries differ: {sorted(listed_pkg ^ set(SHIPPED))}")
    check(listed_repo == set(INPUTS.values()), f"manifest repository entries differ: {sorted(listed_repo ^ set(INPUTS.values()))}")
    check(present == set(SHIPPED), f"package directory content differs from the manifest: {sorted(present ^ set(SHIPPED))}")
    bad = [p for p, digest in entries.items()
           if sha256_bytes(files[p[6:] if p.startswith("../../") else f"{PKG}/{p}"]) != digest]
    check(not bad, f"manifest digest mismatch: {bad}")
    return {"entries": len(entries), "package_files": len(listed_pkg), "repository_inputs": len(listed_repo),
            "pins": {"coefficients.json.gz (exact X148/Y148, chain and spin functions)": entries["coefficients.json.gz"]}}


def parse(files):
    def load(name, raw):
        return json.loads(gzip.decompress(raw) if name.endswith(".gz") else raw)
    data = {"files": files}
    for key, rel in INPUTS.items():
        data[key] = load(rel, files[rel])
    for name in FIXTURES + ("provenance.json",):
        data[name.split(".")[0]] = load(name, files[f"{PKG}/{name}"])
    prov = data["provenance"]
    for name in FIXTURES:
        check(sha256_bytes(files[f"{PKG}/{name}"]) == prov["fixtures"][name], f"provenance pin of {name} differs")
    return data


def rec(data, f, col, kind, name):
    return data["coefficients"]["records"][f"{TARGET['native']}|{f}|{col}|{kind}|{name}"]


# ----------------------------------------------------------------------------------------------- structure
def crossing(data):
    """Unique (gluon, top) crossing of the literal T1 propagators onto native 247; also returns p1..p5 in the native
    external basis (k1, k2, pt, ptb)."""
    req = data["requests"]
    order = req["canonical_D0937_family"]["ordered_inverse_propagator_native_edges"]
    by_edge = {e["edge"]: e for e in req["native_loop_edge_momenta"]}
    native = {}
    for i, eid in enumerate(order):
        e = by_edge[eid]
        ck, cl = e["loops"]
        s1, s2, st, stb = e["shift"]
        native[i + 1] = ((Q(cl), Q(ck), Q(s1 - ck), Q(s2 - ck), Q(st), Q(stb)), Q(0) if e["massless"] else Q(1))

    def canon(v):
        for x in v:
            if x:
                return tuple(-y for y in v) if x < 0 else v
        return v

    unit = {n: tuple(Q(int(i == j)) for j in range(6)) for i, n in enumerate(("k", "l", "k1", "k2", "pt", "ptb"))}

    def lin(*terms):
        return tuple(sum(c * v[i] for c, v in terms) for i in range(6))

    l1 = lin((1, unit["k1"]), (1, unit["k2"]), (-1, unit["l"]))
    l2 = lin((1, unit["k"]), (-1, unit["k1"]), (-1, unit["k2"]))
    lookup = {(canon(v), m): k for k, (v, m) in native.items() if k != 4}
    valid = []
    for glabel, p4, p5 in (("k1,k2", unit["k1"], unit["k2"]), ("k2,k1", unit["k2"], unit["k1"])):
        for tlabel, p1, p3 in (("t=-p1, tbar=-p3 (uncrossed)", lin((-1, unit["pt"])), lin((-1, unit["ptb"]))),
                               ("tbar=-p1, t=-p3 (top-crossed)", lin((-1, unit["ptb"])), lin((-1, unit["pt"])))):
            p2 = lin((-1, p1), (-1, p3), (-1, p4), (-1, p5))
            mom = {"l1": l1, "l2": l2, "p1": p1, "p2": p2, "p3": p3, "p4": p4, "p5": p5}
            t1 = {rho: (canon(lin(*((1, mom[s]) for s in expr.split("+")))), Q(mass))
                  for rho, (expr, mass) in data["paper-tables"]["T1_propagators"].items()}
            if all(v in lookup for r, v in t1.items() if r != "rho6"):
                valid.append({"gluons": glabel, "tops": tlabel, "p": {k: mom[k] for k in ("p1", "p2", "p3", "p4", "p5")},
                              "map": {lookup[v]: int(r[3:]) for r, v in t1.items() if r != "rho6"}})
    check(len(valid) == 1, f"expected one valid crossing of native 247, found {len(valid)}")
    c = valid[0]
    check(c["tops"].startswith("tbar=-p1"), "the valid crossing is not the top-crossed one")
    check(c["map"] == EXPECTED_LINE_MAP, f"native line map {c['map']} differs from the released witness map")
    return c


def tsector(v):
    check(all(x in (0, 1) for x in v[:8]) and v[8:] == [0, 0, 0], "T1 topology with dots or numerators")
    return sum(1 << i for i, x in enumerate(v[:8]) if x)
def structure(data):
    cross = crossing(data)
    lm = cross["map"]
    tables = data["paper-tables"]
    rows = tables["rows"]
    check(len(rows) == 111 and sorted(map(int, rows)) == list(range(1, 112)), "basis.m must have 111 T1 rows")
    topo = {int(r): split_row(t)[0] for r, t in rows.items()}
    pub = data["native149_101_tables"]["topologies"]
    check(all(topo[int(r)] == v for r, v in pub.items()) and len(pub) == 111,
          "the 111 topologies differ from the released native149_101 paper tables")
    check(all(rows[r] == t for r, t in data["native149_101_tables"]["definitions"].items()),
          "rows 17/22 differ from the released native149_101 definitions")

    def sec(m):
        return sum(1 << (lm[k] - 1) for k in lines(m))

    check(4 not in lines(TOP) and sec(TOP) == 223, "native 247 does not map onto T1 223")
    below = sorted(r for r, v in topo.items() if tsector(v) & ~223 == 0 and tsector(v) != 223)
    check(len(below) == 36, f"{len(below)} T1 rows below T1 223")
    q = TARGET["native"]
    check(sec(q) == TARGET["T1_sector"], f"native {q} maps to T1 sector {sec(q)}")
    trows = sorted(r for r, v in topo.items() if tsector(v) == TARGET["T1_sector"])
    check(trows == sorted(TARGET["rows"].values()), f"T1 sector {TARGET['T1_sector']} rows are {trows}")
    daughters = [TOP & ~(1 << (k - 1)) for k in lines(TOP)]
    sources = sorted((dd for dd in daughters if dd & q == q), reverse=True)
    check(sources == TARGET["sources"], f"parents containing native {q}: {sources}")
    refused = {dd: [f"D{k}" for k in lines(q) if not dd >> (k - 1) & 1] for dd in daughters if dd & q != q}
    nm = data["coefficients"]["native_masters"]
    check(sorted(map(int, nm["chain_sources"]), reverse=True) == sources, "fixture chain sources differ")
    pc = data["producer"]["census"]
    check(set(map(int, pc["nf247_masks_k"])) == set(daughters) == set(map(int, pc["nf247_masks_kalt"])),
          "producer census: the 247 rows must route into the seven 247 daughters in both orderings")
    for o in ("k", "kalt"):
        check(sorted(map(int, pc[f"masks_containing_148_{o}"]), reverse=True) == sources,
              f"producer census ({o}): the words containing native {q} sit on other masks")
    check(pc["T1_rows_on_target_sector"] == trows, "producer census rows")
    rv = data["review"]["checks"]["routing"]
    m = re.search(r"Boolean lattice on \{([^}]*)\}: sources ([\d/]+) \(([\d/]+) excluded\), (\d+) mids, (\d+) four-line", rv)
    check(m is not None, "review routing statement")
    nontarget = [k for k in lines(TOP) if k not in lines(q)]
    check(m.group(1).replace(" ", "") == ",".join(f"D{k}" for k in nontarget), "review lattice generators differ")
    check(sorted(map(int, m.group(2).split("/")), reverse=True) == sources and
          sorted(map(int, m.group(3).split("/"))) == sorted(refused), "review sources differ")
    masks = {}
    for r in range(len(nontarget) + 1):
        for sub in itertools.combinations(nontarget, r):
            masks[q | sum(1 << (k - 1) for k in sub)] = len(lines(q)) + r
    lattice = {n: sorted(mm for mm, c in masks.items() if c == n) for n in sorted(set(masks.values()))}
    hasse = [(a, b) for a in masks for b in masks if masks[a] == masks[b] + 1 and a & b == b]
    paths = {q: 1}
    for mm in sorted(masks, key=masks.get):
        if mm != q:
            paths[mm] = sum(paths[b] for b in masks if masks[mm] == masks[b] + 1 and mm & b == b)
    below_top = len(masks) - 1
    check(lattice[6] == sorted(sources) and lattice[7] == [TOP], "lattice levels")
    check(len(lattice[5]) == int(m.group(4)) and len(lattice[4]) == int(m.group(5)), "review mid counts")
    check(paths[TOP] == pc["n_removal_orderings_247_to_148"], f"paths 247 -> {q}: {paths[TOP]}")
    chain = [int(x) for x in nm["chain_order"]]
    check(sorted(chain) == sorted(mm for mm, c in masks.items() if c < 6) and chain[-1] == q,
          "the fit's chain order does not visit every lower mask once, ending at the target")
    check(all(masks[a] > masks[b] for a, b in zip(chain, chain[1:]) if a & b == b),
          "the fit's chain order visits a sub-mask before its parent")
    # producer routing (one point, both orderings): 28 adjacent edges below the sources plus 4 single-word skip feeds
    adjacent_below = sorted((a, b) for a, b in hasse if a != TOP)
    edges = {}
    for name in ("routing148", "routing148-kalt"):
        rw = data["producer"]["routing"][name]
        routed = [tuple(map(int, k.split("->"))) for k in rw]
        check(all(a in masks and b in masks and a & b == b and a != b for a, b in routed), f"{name} leaves the lattice")
        adj = sorted(e for e in routed if masks[e[0]] == masks[e[1]] + 1)
        skip = sorted(e for e in routed if masks[e[0]] - masks[e[1]] > 1)
        check(adj == adjacent_below, f"{name}: adjacent routed edges differ from the lattice edges below the sources")
        check(all(v > 0 for v in rw.values()), f"{name}: an inactive edge")
        edges[name] = (adj, skip, rw)
    check(edges["routing148"][1] == edges["routing148-kalt"][1], "skip feeds differ between the orderings")
    adj, skip, rw = edges["routing148"]
    check(len(hasse) == 32 and len(adj) == 28 and len(skip) == 4, f"edges: {len(hasse)} Hasse, {len(adj)} adjacent, {len(skip)} skip")
    four = sorted(lattice[len(lines(q)) + 1], reverse=True)
    into = {a: rw[f"{a}->{q}"] for a in four}
    tm = nm["target"]
    unit = [1 if k + 1 in lines(q) else 0 for k in range(8)] + [0, 0, 0]
    check(tm[0] == unit, f"the first sector-{q} master is not the unit integral")
    zero = sorted(int(k) for k, v in nm["mid"].items() if not v)
    return {"crossing": {"gluons": cross["gluons"], "tops": cross["tops"],
                         "native_line_to_T1_rho": {f"D{k}": f"rho{v}" for k, v in sorted(lm.items())}},
            "rows_below_T1_223": below,
            "target": {"native_lines": [f"D{k}" for k in lines(q)], "T1_rho": sorted(lm[k] for k in lines(q)),
                       "T1_sector": TARGET["T1_sector"], "T1_rows": trows, "parents_containing_target": sources,
                       "parents_refused": {str(k): f"lacks {', '.join(v)}" for k, v in sorted(refused.items())},
                       "lattice_generators": [f"D{k}" for k in nontarget],
                       "lattice_by_line_count": {str(k): v for k, v in lattice.items()},
                       "hasse_edges_including_247": len(hasse), "paths_247_to_target": paths[TOP],
                       "masks_below_247": below_top, "fit_chain_order": chain,
                       "routed_edges": {"adjacent_below_the_sources": len(adj),
                                        "single_word_skip_feeds": [f"{a}->{b}" for a, b in skip],
                                        "statement": ("the producer's '32 edges' are the 28 adjacent lattice edges below "
                                                      "the six-line sources plus these 4 skip feeds (both orderings); "
                                                      "the 32 Hasse edges of [148, 247] include the 4 edges from 247")},
                       "row_words_into_target_by_four_line_mask": {str(a): into[a] for a in four},
                       "mids_without_master": zero,
                       "native_masters": tm, "intermediate_masters": nm["mid"]}}, cross


def literal_basis(data, st, cross):
    """Re-derive X148, Y148, u = v34 and the sunset virtuality from the literal rows, the crossing and the native event."""
    tables, table = data["paper-tables"], data["table"]
    check(table["ordering"] == ["v12", "v23", "v34", "v45", "v15", "mt²", "q²"], "unexpected chart ordering")
    charts = {"crossed": [Q(x) for x in table["top_crossed_paper_chart"]],
              "uncrossed": [Q(x) for x in table["native_paper_chart"]]}

    def env(ch, shift=0):
        e = dict(zip(("v12", "v23", "v34", "v45", "v15", "mTsq", "qsq"), ch, strict=True))
        e[TARGET["u_symbol"]] += shift
        return e

    check(env(charts["crossed"])["mTsq"] == 1, "m_t must be 1 on the chart")
    lm = cross["map"]
    inv = {rho: k for k, rho in lm.items()}
    q = TARGET["native"]
    unit = [1 if k + 1 in lines(q) else 0 for k in range(8)] + [0, 0, 0]
    out = {"rows": {}, "raw_directions": {}}
    terms, slopes = {}, {}
    for name, row in TARGET["rows"].items():
        text = tables["rows"][str(row)]
        check(text == TARGET["row_text"][row], f"T1[{row}] is not the literal basis.m row (byte check)")
        topo, ins = split_row(text)
        check(tsector(topo) == TARGET["T1_sector"], f"T1[{row}] topology")
        for shift in (0, 1):
            parsed = parse_insertion(ins, env(charts["crossed"], shift))
            dirs = []
            for (e, z), c in sorted(parsed.items()):
                check(e == TARGET["eps_power"], f"T1[{row}]: eps power {e}")
                check(all(x <= 0 for x in z), f"T1[{row}]: numerator z")
                idx = list(unit)
                for i, x in enumerate(z):
                    if x:
                        check(topo[i] == 1, f"T1[{row}]: dot on a line outside the sector")
                        idx[inv[i + 1] - 1] += -x
                dirs.append([idx, c])
            if shift == 0:
                terms[name] = dirs
            else:                                       # the rows are affine in u: coefficient(u) = c0 + c1 u
                check([i for i, _ in dirs] == [i for i, _ in terms[name]], f"T1[{row}]: directions depend on u")
                slopes[name] = [c1 - c0 for (_, c1), (_, c0) in zip(dirs, terms[name])]
        out["rows"][f"T1[{row}]"] = text
        out["raw_directions"][name] = " + ".join(f"({c}) I{tuple(i[:8])}" for i, c in terms[name])
    xn, yn = TARGET["rows"]
    w1 = next(i for i, _ in terms[xn])
    w2 = next(i for i, _ in terms[yn] if i != w1)
    one_plus_u = terms[xn][0][1]
    u = one_plus_u - 1
    check(u == evaluate_chart(TARGET["u_symbol"], env(charts["crossed"])), f"u is not {TARGET['u_symbol']} on the crossed chart")
    check(dict((tuple(i), c) for i, c in terms[yn]) == {tuple(w1): Q(2), tuple(w2): -u}, f"{yn} = 2 W1 - u W2")
    check(slopes == {xn: [1], yn: [0, -1]} or slopes == {xn: [1], yn: [-1, 0]}, f"u dependence of the rows: {slopes}")

    def wname(w):                                       # named by the T1 propagators carrying the dots (z indices)
        return "W" + "".join(sorted(str(lm[k + 1]) for k in range(8) if w[k] > 1))
    n1, n2 = wname(w1), wname(w2)
    check([n1, n2] == list(TARGET["d0409_raw"].values()), f"dotted directions {n1}, {n2}")
    fx = data["coefficients"]["native_masters"]["raw_directions"]
    for name in TARGET["rows"]:
        check(sorted((tuple(i), Q(c[0])) for i, c in fx[name]) == sorted((tuple(i), c) for i, c in terms[name]),
              f"fixture raw direction {name} differs from the literal row")
    # released D0409 linear map (separate producer): S84_37 = W37, S84_57 = W57 through the literal rows
    lmap = [mm for mm in data["d0409_95"]["physical"]["linear_map_from_raw_directions_to_published_T1"]
            if mm["raw"] in TARGET["d0409_raw"]]
    rec_ = {}
    for mm in lmap:
        den = [Q(x) for x in mm["denominator"]]
        check(den[:2] == [0, 0] and len(den) == 3 and mm["also_divide_by_root"] == "one" and mm["used_in_this_fit"],
              f"D0409 map {mm['raw']} form")
        rec_.setdefault(mm["raw"], {})[mm["canonical"]] = Q(mm["numerator"][0]) / den[2]
    rx, ry = TARGET["rows"][xn], TARGET["rows"][yn]
    expect = {n1: {rx: 1 / one_plus_u}, n2: {rx: 2 / (one_plus_u * u), ry: -1 / u}}
    d0409 = {}
    for raw, name in TARGET["d0409_raw"].items():
        check(rec_.get(raw) == expect[name], f"released D0409 map {raw} is not the exact inverse for {name}")
        d0409[raw] = name
    check(len(lmap) == 3, "released D0409 map: three S84 entries expected")
    # the map is the exact inverse of (X, Y) = M (W1, W2): M * map = identity, as exact rationals
    Mx = {xn: {n1: one_plus_u, n2: Q(0)}, yn: {n1: Q(2), n2: -u}}
    inv_map = {n1: {xn: expect[n1].get(rx, 0), yn: expect[n1].get(ry, 0)}, n2: {xn: expect[n2].get(rx, 0), yn: expect[n2].get(ry, 0)}}
    ident = {(a, b): sum(Mx[a][w] * inv_map[w][b] for w in (n1, n2)) for a in (xn, yn) for b in (xn, yn)}
    check(all(v == (1 if a == b else 0) for (a, b), v in ident.items()), "D0409 map is not the exact inverse")
    # virtuality of the one-mass sunset from the literal propagators and the crossing
    props = tables["T1_propagators"]
    rhos = st["target"]["T1_rho"]
    massive = [r for r in rhos if props[f"rho{r}"][1] == 1]
    check(len(massive) == 1 and props[f"rho{massive[0]}"][0].startswith("l1+") and "l2" not in props[f"rho{massive[0]}"][0],
          "sector is not a one-mass sunset (massive line)")
    check(5 in rhos and props["rho5"][0] == "l1+l2", "sector is not a one-mass sunset (l1+l2 line)")
    bub = [r for r in rhos if r not in massive and r != 5]
    check(len(bub) == 1 and props[f"rho{bub[0]}"][0].startswith("l2") and props[f"rho{bub[0]}"][1] == 0,
          "sector is not a one-mass sunset (l2 line)")
    pm = props[f"rho{massive[0]}"][0].split("+")[1:]
    pb = props[f"rho{bub[0]}"][0].split("+")[1:]
    p = cross["p"]
    K = tuple(sum(p[s][i] for s in pm + pb) for i in range(6))
    check(K[0] == K[1] == 0, "sunset momentum depends on the loop momenta")
    ev = data["table"]["native_event"]
    check(ev["chart"] == ["h", "s", "t13", "t14", "t23", "t24"], "native event chart")
    h, s, t13, t14, t23, t24 = (Q(x) for x in ev["coordinates"])
    check(data["requests"]["exact_kinematic_chart"] == ev["coordinates"], "requests file uses another event")
    g = {(0, 0): Q(0), (1, 1): Q(0), (2, 2): Q(1), (3, 3): Q(1), (0, 1): s / 2,
         (0, 2): (1 - t13) / 2, (0, 3): (1 - t14) / 2, (1, 2): (1 - t23) / 2, (1, 3): (1 - t24) / 2}
    g[(2, 3)] = (h - s - 2 + 2 * (g[(0, 2)] + g[(0, 3)] + g[(1, 2)] + g[(1, 3)])) / 2
    gram = lambda i, j: g[(min(i, j), max(i, j))]     # noqa: E731
    v = K[2:]
    K2 = sum(v[i] * v[j] * gram(i, j) for i in range(4) for j in range(4))
    pts = data["requests"]["point"]["external_momenta_GeV"]
    mt = data["requests"]["point"]["top_mass_GeV"]

    def dot(a, b):
        return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]

    def sq(a, b, sg=-1):
        c = [x + sg * y for x, y in zip(a, b)]
        return dot(c, c) / mt ** 2
    numeric = {"s": sq(pts[0], pts[1], 1), "t13": sq(pts[0], pts[2]), "t14": sq(pts[0], pts[3]), "t23": sq(pts[1], pts[2]),
               "t24": sq(pts[1], pts[3]), "h": dot(pts[4], pts[4]) / mt ** 2}
    worst = max(abs(numeric[k] - float(x)) / max(1, abs(float(x))) for k, x in zip(("h", "s", "t13", "t14", "t23", "t24"),
                                                                                 (h, s, t13, t14, t23, t24)))
    check(worst < 1e-9, f"native invariant convention does not match the explicit event momenta ({worst})")
    check(K2 == 1 + u, f"sunset virtuality {K2} differs from 1 + u")
    named = [k for k, x in zip(("s", "t13", "t14", "t23", "t24"), (s, t13, t14, t23, t24)) if x == K2]
    check(K2 < 0, "the sunset virtuality must be below threshold (s < 0) on this chart")
    u_unc = evaluate_chart(TARGET["u_symbol"], env(charts["uncrossed"]))
    check(1 + u_unc != K2, "the uncrossed chart must give another virtuality")
    named_unc = [k for k, x in zip(("s", "t13", "t14", "t23", "t24"), (s, t13, t14, t23, t24)) if x == 1 + u_unc]
    check(Q(data["review"]["sunset_feynman"]["t13"]) == K2 == t13, "the review's sunset virtuality differs")
    powers = {tuple(w): (w[inv[massive[0]] - 1], w[inv[5] - 1], w[inv[bub[0]] - 1]) for w in (w1, w2)}
    sun = {TARGET["rows"][n]: [(powers[tuple(i)], c - c1 * u, c1) for (i, c), c1 in zip(terms[n], slopes[n])]
           for n in TARGET["rows"]}
    out.update({"u_symbol": TARGET["u_symbol"], "u_crossed": str(u), "one_plus_u": str(one_plus_u), n1: w1, n2: w2,
                "u_uncrossed_native_chart": str(u_unc),
                "virtuality": {"sunset": (f"massive rho{massive[0]} ({props[f'rho{massive[0]}'][0]}), massless rho5 (l1+l2) "
                                          f"and rho{bub[0]} ({props[f'rho{bub[0]}'][0]}): external momentum "
                                          f"K = {'+'.join(pm + pb)}"),
                               "K_in_native_basis_k1_k2_pt_ptb": [str(x) for x in v],
                               "K2_from_native_event": str(K2), "equals_one_plus_u_crossed": True,
                               "equals_native_invariants": named, "below_threshold": True,
                               "one_plus_u_uncrossed": str(1 + u_unc), "uncrossed_equals_native_invariants": named_unc,
                               "decimal": fmt(K2, 20),
                               "invariant_convention_vs_explicit_momenta_max_rel": f"{worst:.1e}"},
                "sunset_powers_massive_l1l2_l2line": {n1: list(powers[tuple(w1)]), n2: list(powers[tuple(w2)])},
                "released_D0409_linear_map": {**{k: f"{v_} (exact, through the literal rows)" for k, v_ in d0409.items()},
                                              "exact_inverse_of_the_literal_rows": True}})
    return out, u, u_unc, sun


def evaluate_chart(expr, env):
    parsed = parse_insertion(expr, env)
    check(list(parsed) == [(0, (0,) * 8)], f"{expr} is not a chart polynomial")
    return parsed[(0, (0,) * 8)]
def master_tables(data):
    t, a = data["table"], data["alternate"]
    check(a["native_event"] == t["native_event"], "the two transports use different events")
    alts = {r["published_row"]: {c["weight"]: c for c in r["coefficients"]} for r in a["canonical"]}
    rows = sorted(TARGET["rows"].values())
    out = {"s4": {}, "s0": {}, "bank": {}}
    for r in t["canonical"]:
        row = r["published_row"]
        if row in rows:
            out["s4"][row] = {c["weight"]: ((Q(c["re"]), Q(c["im"])), Q(c["absolute_error"])) for c in r["coefficients"]}
            out["s0"][row] = {w: ((Q(c["alternate_re"]), Q(c["alternate_im"])), Q(c["alternate_error"]))
                              for w, c in alts[row].items()}
    check([Q(x) for x in data["bank"]["chart_v12_v23_v34_v45_v15_mt2_q2"]] == [Q(x) for x in t["top_crossed_paper_chart"]],
          "bank chart differs from the archived chart")
    lab = {x["label"]: x for x in data["bank"]["labels"]}
    for row in rows:
        out["bank"][row] = {w["weight"]: ((Q(w["re"]), Q(w["im"])), Q(w["abs_error"])) for w in lab[f"T1[{row}]"]["weights"]}
    for src, tab in out.items():
        for row in rows:
            check(sorted(tab.get(row, {}))[:5] == [0, 1, 2, 3, 4], f"{src}: T1[{row}] lacks a weight 0..4")
    zeros = {}
    rx, ry = TARGET["rows"].values()
    for src in SOURCES:
        check(out[src][rx][0][0] == (0, 0), f"{src}: weight 0 of T1[{rx}] must vanish")
        check(out[src][ry][0][0] != (0, 0), f"{src}: weight 0 of T1[{ry}] must not vanish")
        # s < 0: the rows are real; the transports carry exact zeros, the bank numerical noise inside its own error
        im = max(abs(out[src][r][w][0][1]) for r in rows for w in range(5))
        check(im == 0 if src != "bank" else all(abs(out[src][r][w][0][1]) <= out[src][r][w][1] for r in rows for w in range(5)),
              f"{src}: T1[{rx}], T1[{ry}] must be real (s < 0)")
        zeros[src] = {f"T1[{rx}]_w0": "0", f"T1[{ry}]_w0": fmt(out[src][ry][0][0][0], 12),
                      "max_abs_imaginary_part_w0_4": "0" if not im else fmt(im, 3)}
    return out, zeros


def closed_form(masters, u, u_unc, sun, review, producer):
    """Closed-form one-mass sunset vs the tabulated T1 rows; the controls must fail for the stated reason."""
    rows = TARGET["rows"]
    N, r = 64, Q(1, 10)
    out = {}
    with localcontext() as c:
        c.prec = 52
        pts = []
        for k in range(N):
            sn, cs = _sin_cos(2 * PI * k / N)
            pts.append(Cx(dec(r) * cs, dec(r) * sn))
        cache = {}

        def T(eps, sv, side, uu):
            res = {}
            for row in rows.values():
                acc = Cx(0)
                for powers, c0, c1 in sun[row]:
                    key = (powers, id(eps), sv, side)
                    if key not in cache:
                        cache[key] = sunset(*powers, eps, dec(sv), side)
                    acc = acc + cache[key] * dec(c0 + c1 * uu)
                res[row] = acc * eps * eps
            return res

        def series(sv, side, uu):
            vals = [T(e, sv, side, uu) for e in pts]
            outr = {}
            for row in rows.values():
                coeffs = {}
                for n in range(-2, 5):
                    acc = Cx(0)
                    for v, e in zip(vals, pts):
                        en = Cx(1)
                        for _ in range(abs(n)):
                            en = en * e
                        acc = acc + (v[row] * en if n < 0 else v[row] / en)
                    coeffs[n] = acc / N
                outr[row] = coeffs
            return outr

        # each variant changes the virtuality s; the row prefactors follow it (1 + u -> s, u -> s - 1)
        variants = {"crossed s = 1 + u (physical, below threshold)": (1 + u, +SIDE),
                    "s = 1 - u": (1 - u, +SIDE),
                    "s = -u (the producer's rejected Q^2 = -v34)": (-u, +SIDE),
                    "uncrossed chart s = 1 + u'": (1 + u_unc, +SIDE),
                    "s = u (no m_t^2)": (u, +SIDE)}
        for name, (sv, side) in variants.items():
            ser = series(sv, side, sv - 1)
            cmp, rel = {}, {}
            for src in SOURCES:
                for row in rows.values():
                    tab = masters[src][row]
                    d = [(abs(ser[row][w] - Cx(tab[w][0][0], tab[w][0][1])), abs(Cx(tab[w][0][0], tab[w][0][1])))
                         for w in range(5)]
                    cmp[f"{src} T1[{row}]"] = max(x / max(1, t) for x, t in d)
                    rel[f"{src} T1[{row}]"] = max(x / t for x, t in d if t)
            low = max(abs(ser[row][n]) for row in rows.values() for n in (-2, -1))
            out[name] = (cmp, low, rel)
    phys = out["crossed s = 1 + u (physical, below threshold)"]
    check(all(v < D("1e-25") for v in phys[0].values()), f"closed form vs tables: {phys[0]}")
    check(phys[1] < D("1e-40"), "closed form: eps^-2, eps^-1 of the two rows must vanish")
    res = {"method": ("Gamma functions x 2F1 (1/z transformation for |s| > 1: real logarithm for s < -1, +i0 above "
                      "threshold), Cauchy contour |eps| = 1/10 with 64 points, 52 digits; measure d^Dl/(i pi^{D/2}) per "
                      "loop, m_t = 1, no exp(gamma eps)"),
           "metric": "max over weights 0..4 of |closed form - table| / max(1, |table|) (complex modulus)",
           "physical": {k: fmt(v, 4) for k, v in phys[0].items()} | {"max_abs_eps^-2_eps^-1": fmt(phys[1], 3)},
           "i0_side": "s < 0: the sunset is real and has no cut here, so the i0 side plays no role (no side control)",
           "controls_must_fail": {}}
    for name, (cmp, _, rel) in out.items():
        if name.startswith("crossed"):
            continue
        worst = min(cmp.values())
        check(worst > D("0.01"), f"closed-form control '{name}' does not fail ({worst})")
        res["controls_must_fail"][name] = {"min_over_sources_and_rows": fmt(worst, 4), "fails": True,
                                           "by_source_and_row": {k: fmt(v, 5) for k, v in cmp.items()},
                                           "max_relative_by_source_and_row": {k: fmt(v, 5) for k, v in rel.items()}}
    # the reviewer's own Feynman-parameter sunset (same metric, per weight): physical agreement, same uncrossed failure
    rv = review["scaled"]
    unc = out["uncrossed chart s = 1 + u'"][0]
    for row in rows.values():
        theirs = max(D(rv[f"uncrossed|{row}|w{w}"]) for w in range(5))
        check(abs(unc[f"s4 T1[{row}]"] - theirs) / theirs < D("5e-3"),
              f"uncrossed control T1[{row}]: {unc[f's4 T1[{row}]']} vs review {theirs}")
        check(all(D(rv[f"crossed|{row}|w{w}"]) < D("1e-25") for w in range(5)), f"review sunset T1[{row}]")
    res["review_feynman_parameter_sunset"] = {
        "method": review["method"],
        "crossed_max_scaled": max(rv[f"crossed|{row}|w{w}"] for row in rows.values() for w in range(5)),
        "uncrossed_max_scaled_by_row": {f"T1[{row}]": max(rv[f"uncrossed|{row}|w{w}"] for w in range(5)) for row in rows.values()},
        "rows_swapped_max_scaled": rv["crossed|swap_max"], "uncrossed_metric_agrees_to_5e-3": True}
    # the producer's scalar check and its two rejected virtualities (its own construction: reported, must fail)
    pc = producer
    check(D(pc["scalar148"]["max_scaled_diff_weights_le_4"]) < D("1e-25"), "producer scalar check")
    check(all(D(pc[k]["max_scaled_diff_weights_le_4"]) > D("0.01") for k in pc if "rejected" in k), "producer rejections")
    res["producer_scalar_check"] = {k: pc[k]["max_scaled_diff_weights_le_4"] for k in sorted(pc)} | {
        "statement": ("the producer's own closed-form check agrees and both of its rejected virtualities fail; its "
                      "rejected-variant figures keep the physical row prefactors, so they are not equal to the controls "
                      "above, which move the prefactors with s")}
    return res


def s95_control(data, masters, u, u_unc):
    """Released complete-95 diagram (another graph): its exact S84 coefficients through the literal rotation and the s4
    masters must reproduce its published rows-7/8 contributions; every corruption the review ran must fail by its value."""
    s = data["d0409_95"]
    check(s["physical"]["event"]["coordinates"] == data["table"]["native_event"]["coordinates"], "S95 event differs")
    terms = {}
    for t in s["fit"]["terms"]:
        if t["raw_master"] in TARGET["d0409_raw"]:
            terms[(t["raw_master"], {"real": "re", "imaginary": "im"}[t["component"]])] = (
                [Q(x) for x in t["numerator"]], [Q(x) for x in t["denominator"]])
    check(len(terms) == 4, "S95: four S84 coefficient components expected")
    (r1, _), (r2, _) = TARGET["d0409_raw"].items()
    xn, yn = TARGET["rows"]
    pub = {}
    for r in s["physical"]["canonical_rows"]:
        if r["canonical"] in TARGET["rows"].values():
            for c in r["contributions"]:
                if c["label"] == "complete":
                    pub[(r["canonical"], c["epsilon"])] = Cx(D(c["physical"]["decimal"][0]), D(c["physical"]["decimal"][1]))

    def coeffs(uu):
        by = {xn: {}, yn: {}}
        for part in ("re", "im"):
            b = rscale(terms[(r2, part)], -1 / uu)
            a = rscale(radd(terms[(r1, part)], rscale(b, 2), -1), 1 / (1 + uu))
            by[xn][part], by[yn][part] = a, b
        return by

    def contract(by, swap=False, flip_y=False, p=TARGET["eps_power"]):
        """sum_n c_n eps^n x sum_w T_w eps^(w - p), every available weight, orders k <= 0 kept (as in the review)."""
        out = {}
        for name, r in by.items():
            row = TARGET["rows"][yn if name == xn else xn] if swap else TARGET["rows"][name]
            sg = -1 if (flip_y and name == yn) else 1
            re_, im_ = laurent(*r["re"], 8), laurent(*r["im"], 8)
            for n in set(re_) | set(im_):
                cr, ci = sg * re_.get(n, Q(0)), sg * im_.get(n, Q(0))
                for w, ((vr, vi), _) in masters["s4"][row].items():
                    k = n + w - p
                    if k <= 0:
                        acc = out.setdefault((row, k), [Q(0), Q(0)])
                        acc[0] += cr * vr - ci * vi
                        acc[1] += cr * vi + ci * vr
        worst, n = D(0), 0
        for key, v in pub.items():
            z = out.get(key, [Q(0), Q(0)])
            d = abs(Cx(dec(z[0]), dec(z[1])) - v)
            worst, n = max(worst, d / abs(v) if abs(v) else d), n + 1
        return worst, n

    cases = {"crossed": contract(coeffs(u)), "uncrossed": contract(coeffs(u_unc)),
             "rows_swapped": contract(coeffs(u), swap=True), "Y_sign_flipped": contract(coeffs(u), flip_y=True),
             "eps_power_3": contract(coeffs(u), p=3)}
    rv = data["review"]["s95_anchor"]
    w, n = cases["crossed"]
    check(n == rv["crossed"]["cells"] and w < D("1e-30"), f"S95 control crossed: {w} ({n})")
    res = {"crossed": {"cells": n, "max_relative_difference": fmt(w, 3), "review": rv["crossed"]["max_rel"]},
           "corruptions_must_fail": {}}
    for name, (wc, nc) in cases.items():
        if name == "crossed":
            continue
        theirs = D(rv[name]["max_rel"])
        check(wc > D("0.01"), f"S95 corruption {name} does not fail ({wc})")
        check(nc == rv[name]["cells"] and abs(wc - theirs) / theirs < D("1e-4"), f"S95 corruption {name}: {wc} vs review {theirs}")
        res["corruptions_must_fail"][name] = {"max_relative_difference": fmt(wc, 6), "review": rv[name]["max_rel"], "fails": True}
    prod = data["producer"]["s95_controls"]
    check(abs(D(prod["s95-row7-8"]["max_relative_difference"]) - D(fmt(w, 5))) / w < D("1e-3") and
          abs(D(prod["s95-row7-8-uncrossed"]["max_relative_difference"]) - cases["uncrossed"][0]) < D("1e-4"),
          "S95 control differs from the producer's")
    res["statement"] = ("released complete-95 diagram (another graph, disjoint from this row): its exact coefficients of "
                        f"{r1} and {r2}, rotated onto {xn}/{yn} with the literal rows and contracted with the s4 masters, "
                        f"reproduce its published T1[7], T1[8] contributions ({n} cells); uncrossed chart, swapped rows, a "
                        "flipped Y sign and an eps power off by one fail with the review's values (the eps-power control "
                        "keeps every available weight and the orders k <= 0, as the review did). This fixes the rotation, "
                        "the chart and the masters, not the 247-row coefficient")
    return res


def reconstruction(data):
    out, all_primes = {}, set()
    co = data["coefficients"]
    for tag, fit in co["fits"].items():
        crt = [int(p) for p in fit["crt_primes"]]
        extra = [int(p) for p in fit["stability_primes"] + fit["fresh_primes"]]
        check(len(set(crt)) == len(crt) and not set(crt) & set(extra), f"{tag}: CRT primes repeat or overlap held-out primes")
        M = math.prod(crt)
        recs = [r for k, r in co["records"].items() if (k.split("|")[2] == "16") == (tag == "main")]
        H = max(max(abs(x.numerator), x.denominator) for r in recs for p in ("re", "im") for x in rat(r[p])[0] + rat(r[p])[1])
        deg = max(len(rat(r[p])[i]) - 1 for r in recs for p in ("re", "im") for i in (0, 1))
        check(M.bit_length() == fit["recorded_crt_bits"], f"{tag}: CRT modulus has {M.bit_length()} bits")
        check(H.bit_length() <= fit["max_height_bits_all_functions"], f"{tag}: shipped height exceeds the recorded one")
        check(M > 2 * H * H, f"{tag}: symmetric rational reconstruction threshold M > 2 H^2 fails")
        check(deg <= max(fit["recorded_max_degrees"]) and fit["fit_points_per_prime"] >= 2 * deg + 1, f"{tag}: degrees")
        check(all(fit["fresh_primes_pass"].values()) and len(fit["fresh_primes_pass"]) == 4, f"{tag}: fresh primes")
        all_primes |= set(crt) | set(extra)
        out[tag] = {"crt_primes": len(crt), "crt_modulus_bits": M.bit_length(), "max_height_bits_shipped": H.bit_length(),
                    "log2_M_over_2H2_shipped": f"{math.log2(M) - 1 - 2 * math.log2(H):.2f}", "max_degree": deg,
                    "fit_points_per_prime": fit["fit_points_per_prime"], "holdout_points_per_prime": fit["holdout_points_per_prime"],
                    "stability_primes": len(fit["stability_primes"]), "fresh_primes": len(fit["fresh_primes"]),
                    "functions_in_fit": fit["functions_in_fit"], "functions_shipped": fit["functions_shipped"]}
    out["statement"] = ("M > 2 H^2 with H the largest recovered numerator/denominator: a reconstruction check conditional on "
                        "that height (plus held-out stability and fresh primes), not an a-priori bound.")
    return out, all_primes
def lowest_orders(data):
    by = {}
    for name, lo in TARGET["lowest_order"].items():
        for f in FLAVOURS:
            for kind in ("total", "induced"):
                r = rec(data, f, 16, kind, name)
                got = min(min(laurent(*rat(r[p]), 2) or {99: 0}) for p in ("re", "im"))
                check(got == lo, f"{name} {f} {kind}: lowest order {got}, expected {lo}")
                by[f"{name}|{f}|{kind}"] = got
    rx, ry = TARGET["rows"].values()
    return {"lowest_orders": by,
            "statement": (f"X148 and Y148 both start at eps^-2; with T1[{rx}], T1[{ry}] starting at eps^2 the Born series "
                          f"starts at eps^-4 and needs T1 weights 0..4 through eps^0. Weight 0 of T1[{rx}] is exactly zero, "
                          f"so the eps^-4 term comes from Y148 = T1[{ry}]/eps^2 only (checked exactly below)")}


# ----------------------------------------------------------------------------------------------- fresh-field ledger


def classes(data, f):
    out = {}
    for name in TARGET["rows"]:
        tot, ind = rec(data, f, 16, "total", name), rec(data, f, 16, "induced", name)
        direct = {p: [[str(x) for x in y] for y in radd(rat(tot[p]), rat(ind[p]), -1)] for p in ("re", "im")}
        out.setdefault("total", {})[name] = tot
        out.setdefault("induced", {})[name] = ind
        out.setdefault("direct", {})[name] = direct
    return out
def exact_mod(data, cache, key, name, p, x):
    f, col, kind, part = key.split("|")
    ck = (key, name, p, x)
    if ck not in cache:
        cache[ck] = mod_eval(rat(rec(data, f, int(col), kind, name)["re" if part == "0" else "im"]), x, p)
    return cache[ck]


LEDGER_SETS = {"default": "k ordering, default plans", "kalt": "k-alt ordering, its own rows and plans",
               "alt": "k ordering, alternate plans 182/180/150/149/148-alt and 212-alt"}


def ledger_points(data, variant=None):
    """[(run, prime, eps, {key: {class: {function: value}}})] of the pinned review ledger."""
    out = []
    for tag, run in sorted(data["ledger"]["runs"].items()):
        if variant is None or run["variant"] == variant:
            for x, vals in zip(run["eps"], run["values"]):
                out.append((tag, int(run["prime"]), int(x), vals))
    return out


def is_prime(n):
    if n < 2:
        return False
    for sp in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % sp == 0:
            return n == sp
    d, s = n - 1, 0
    while d % 2 == 0:
        d, s = d // 2, s + 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):         # deterministic below 3.3e24
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


MUTATIONS = r"(?:double|omit|only)(246|245|215|183)"


def xcheck(data, argv, fit_primes=None, cache=None):
    """Cross-check of the shipped exact functions against the pinned fresh-field ledger, with the argument list of the
    producer's cross-check script: RUNSET MUTATE PRIMES EPS (all four slots required; pass '' for no mutation).
    Every error is fatal (ReleaseError, exit status 1); the result passes only if every compared cell is equal.
    MUTATE: '' | double<S> | omit<S> | only<S> (S a parent): the complete class is replaced by all + share(S), all -
    share(S) or share(S) alone, which must then disagree with the exact function in every target cell."""
    check(len(argv) == 4, f"xcheck: {len(argv)} argument slots given, exactly 4 required (RUNSET MUTATE PRIMES EPS; an "
                          "empty MUTATE must be passed as ''): a slot is missing, so the list would be shifted")
    runset, mutate, primes_s, eps_s = argv
    check(runset in LEDGER_SETS, f"xcheck: unknown RUNSET {runset!r} (one of {sorted(LEDGER_SETS)})")
    check(mutate == "" or re.fullmatch(MUTATIONS, mutate) is not None,
          f"xcheck: MUTATE {mutate!r} is not a mutation ('' or double/omit/only + a parent): the argument list is shifted")
    try:
        primes = [int(x) for x in primes_s.split(",")]
        eps = [int(x) for x in eps_s.split(",")]
    except ValueError:
        raise ReleaseError(f"xcheck: PRIMES {primes_s!r} or EPS {eps_s!r} is not a comma list of integers") from None
    for p in primes:
        check(is_prime(p), f"xcheck: {p} is not prime{f' ({p} = ' + ' * '.join(map(str, factor_small(p))) + ')' if p > 1 else ''}")
        check(p.bit_length() > 40, f"xcheck: prime {p} is too small for a fresh-field check (needs > 40 bits)")
        check(fit_primes is None or p not in fit_primes, f"xcheck: prime {p} is used by the fit")
        for x in eps:
            check(x % p != 0, f"xcheck: eps = {x} is 0 mod {p}: the regulator is not invertible")
    pts = {(p, x): vals for _, p, x, vals in ledger_points(data, runset)}
    missing = [(p, x) for p in primes for x in eps if (p, x) not in pts]
    check(not missing, f"xcheck: no pinned fresh-field record for {runset} at (prime, eps) {missing}")
    if mutate:
        check(all("from246" in pts[(p, x)][k] for p in primes for x in eps for k in pts[(p, x)]),
              f"xcheck: MUTATE {mutate} needs the single-parent shares, which the {runset} records at these points lack")
    cache = {} if cache is None else cache
    mode, src = (re.fullmatch(r"(double|omit|only)(\d+)", mutate).groups() if mutate else ("", ""))
    names = set(TARGET["rows"]) if mutate else None
    compared = equal = 0
    groups = {}
    for p in primes:
        for x in eps:
            for key, by in pts[(p, x)].items():
                for name, v in by["all"].items():
                    if name.endswith("viaW") or (names is not None and name not in names):
                        continue
                    if mode:
                        sh = by[f"from{src}"][name]
                        v = {"double": v + sh, "omit": v - sh, "only": sh}[mode] % p
                    e = int(exact_mod(data, cache, key, name, p, x) == v)
                    g = groups.setdefault(name, [0, 0])
                    g[0], g[1] = g[0] + 1, g[1] + e
                    compared, equal = compared + 1, equal + e
    check(compared > 0, "xcheck: nothing compared")
    return {"runset": runset, "mutate": mutate, "primes": [str(p) for p in primes], "eps": [str(x) for x in eps],
            "compared": compared, "equal": equal, "passed": equal == compared,
            "functions": len(groups)}


def factor_small(n):
    out, d = [], 2
    while d * d <= n and d < 10 ** 6:
        while n % d == 0:
            out.append(d)
            n //= d
        d += 1
    return out + ([n] if n > 1 else [])


def ledger_checks(data, fit_primes):
    L = data["ledger"]["runs"]
    cache, out = {}, {"runs": {}}
    prod = data["producer"]
    prod_primes = {int(p) for v in list(prod["xchecks"].values()) + list(prod["negatives"].values()) for p in v["primes"]}
    prod_primes |= {int(v["prime"]) for v in prod["share_poles"].values()}
    fit_names = {k.split("|", 4)[4] for k in data["coefficients"]["records"] if k.split("|")[2] == "16"}
    keys = {"|".join(k.split("|")[1:4]) for k in data["coefficients"]["records"] if k.split("|")[2] == "16"}
    total = [0, 0]
    for tag, run in sorted(L.items()):
        p = int(run["prime"])
        check(is_prime(p) and p not in fit_primes and p not in prod_primes, f"ledger {tag}: prime {p} is not fresh")
        check(all(int(x) % p for x in run["eps"]), f"ledger {tag}: eps 0 mod p")
        res = xcheck(data, [run["variant"], "", run["prime"], ",".join(run["eps"])], fit_primes, cache)
        check(res["functions"] == len(fit_names), f"ledger {tag}: {res['functions']} functions, the fit has {len(fit_names)}")
        check({k.rsplit("|", 1)[0] for pt in run["values"] for k in pt} == keys, f"ledger {tag}: flavour/kind keys")
        out["runs"][tag] = {"set": run["variant"], "prime": run["prime"], "eps": run["eps"], "functions": res["functions"],
                            "cells_equal": group(f"ledger {tag}", res["compared"], res["equal"]),
                            "single_parent_shares": run["shares"]}
        total[0], total[1] = total[0] + res["compared"], total[1] + res["equal"]
    rs = data["review"]["fresh_field_summary"]["_summary"]
    check(total == [rs["fit_cells_compared"], rs["fit_cells_equal"]], f"ledger total {total} differs from the review's")
    out["total"] = f"{total[1]}/{total[0]}"
    # W-basis route: the target directions through {W37, W57} and the exact change of basis
    n = e = n_alt = 0
    for tag, p, x, vals in ledger_points(data):
        for key, by in vals.items():
            for cls, fv in by.items():
                for name in TARGET["rows"]:
                    if f"{name}viaW" in fv:
                        n, e = n + 1, e + int(fv[f"{name}viaW"] == fv[name])
                        n_alt += L[tag]["variant"] == "alt"
    m = re.search(r"W-basis route (\d+)/(\d+)", data["review"]["checks"]["exactness_own_eliminator"])
    check(m is not None and int(m.group(2)) == n - n_alt, f"W-basis cells {n - n_alt} (without the alternate plans) "
                                                          "differ from the review's count")
    out["w_basis_route"] = group("W-basis route = direct rotation", n, e)
    # single-parent shares: their sum is the class for every function; ordering dependence
    srcs = [f"from{s}" for s in TARGET["sources"]]
    n = e = 0
    share_runs = {L[t]["variant"]: t for t in L if L[t]["shares"]}
    check(sorted(share_runs) == ["default", "kalt"], "single-parent shares must exist in both orderings")
    for tag, p, x, vals in ledger_points(data):
        if not L[tag]["shares"]:
            continue
        for key, by in vals.items():
            for name in by["from246"]:
                if name.endswith("viaW"):
                    continue
                n += 1
                e += int(sum(by[s][name] for s in srcs) % p == by["all"][name])
    m = re.search(r"share sums (\d+)/(\d+)", data["review"]["checks"]["exactness_own_eliminator"])
    check(m is not None and int(m.group(2)) == n, f"share-sum cells {n} differ from the review's")
    out["sum_of_four_shares_equals_class"] = group("sum of the four single-parent shares = complete class", n, e)
    a = {(p, x): v for t, p, x, v in ledger_points(data) if t == share_runs["default"]}
    b = {(p, x): v for t, p, x, v in ledger_points(data) if t == share_runs["kalt"]}
    check(set(a) == set(b), "the two share runs use different points")
    dep = {}
    for cls in ["all"] + srcs:
        cells = [(a[pt][k][cls][nm], b[pt][k][cls][nm]) for pt in a for k in a[pt] for nm in TARGET["rows"]]
        dep[cls] = sum(1 for u_, v_ in cells if u_ == v_), len(cells)
    check(dep["all"][0] == dep["all"][1] > 0, "the complete class differs between the 247 orderings")
    check(all(dep[s][0] == 0 for s in srcs), f"a single-parent share does not depend on the 247 ordering: {dep}")
    check({k: list(v)[::-1] for k, v in dep.items()} == {k: [v[0], v[1]] for k, v in data["review"]["ordering_dependence"].items()},
          "ordering dependence differs from the review's")
    out["ordering_dependence"] = {k: f"{v[0]}/{v[1]} equal (k vs k-alt)" for k, v in dep.items()}
    out["shares_statement"] = ("the complete class is the same in both 247 orderings; every single-parent share differs "
                               "between them: shares are an ordering-dependent ledger, never physical")
    # fresh-field negative controls (the review's gate 5): a doubled or omitted parent, one share used as the total,
    # mixed-ordering shares: each must disagree with the exact X148/Y148 in every cell
    neg = {}
    for mode in ("double", "omit", "only"):
        for s in TARGET["sources"]:
            for variant in ("default", "kalt"):
                t = share_runs[variant]
                r = xcheck(data, [variant, f"{mode}{s}", L[t]["prime"], ",".join(L[t]["eps"])], fit_primes, cache)
                check(r["equal"] == 0, f"negative control {mode}{s} ({variant}): {r['equal']}/{r['compared']} cells still equal")
                neg.setdefault(f"{mode}{s}", []).append(f"{r['compared'] - r['equal']}/{r['compared']} differ ({variant})")
    mixed = {"default shares 246, 245 + k-alt shares 215, 183": (("from246", "from245"), ("from215", "from183")),
             "default shares 215, 183 + k-alt shares 246, 245": (("from215", "from183"), ("from246", "from245"))}
    for label, (from_a, from_b) in mixed.items():
        cnt = same = 0
        for pt in a:
            p = pt[0]
            for k in a[pt]:
                for nm in TARGET["rows"]:
                    v = (sum(a[pt][k][s][nm] for s in from_a) + sum(b[pt][k][s][nm] for s in from_b)) % p
                    cnt, same = cnt + 1, same + int(v == exact_mod(data, cache, k, nm, p, pt[1]))
        check(cnt and same == 0, f"mixed-ordering shares ({label}): {same}/{cnt} cells equal the class")
        neg[f"mixed: {label}"] = [f"{cnt}/{cnt} differ"]
    out["negative_controls_fresh_field"] = neg
    out["scope"] = ("an EXTRACT of the independent review's fresh-field evaluations (its own eliminator and driver on the "
                    "stored plan IBP systems): every shipped column-16 function is re-evaluated here modulo primes that no "
                    "producer record uses and must agree with every recorded value; the spin fit has no fresh-field "
                    "ledger of the review (its fresh primes and the exact spin overlaps below cover it)")
    return out


def share215_anchor(data, u):
    """Public anchor of one share: the released sector247_feed 215-only rows (S84_37 = W37, S84_57 = W57) rotated onto
    X/Y must equal the review's from215 share at its fresh primes in both orderings; the share is not the class."""
    feed = data["sector247_feed"]
    check(feed["event"] == data["table"]["native_event"]["coordinates"], "sector247_feed uses another event")
    dirs = feed["ordinary_directions"]
    (r1, n1), (r2, n2) = TARGET["d0409_raw"].items()
    i1, i2 = dirs.index(r1), dirs.index(r2)
    xn, yn = TARGET["rows"]

    def rotated(order, f, kind, part):
        col = feed["columns"][f"{order}/{f.replace('^', '')}-{kind}-16"]["ordinary"]
        c1, c2 = rat(col[i1][part]), rat(col[i2][part])
        b = rscale(c2, -1 / u)                                 # c1 W37 + c2 W57 = A (1+u) W37 + B (2 W37 - u W57)
        a = rscale(radd(c1, rscale(b, 2), -1), 1 / (1 + u))
        return {xn: a, yn: b}
    L = data["ledger"]["runs"]
    n = e = 0
    per = {}
    for tag, run in sorted(L.items()):
        if not run["shares"]:
            continue
        order = {"default": "k", "kalt": "kalt"}[run["variant"]]
        nn = ee = 0
        for _, p, x, vals in ledger_points(data):
            if _ != tag:
                continue
            for key, by in vals.items():
                f, col, kind, part = key.split("|")
                for name in (xn, yn):
                    nn += 1
                    ee += int(mod_eval(rotated(order, f, kind, int(part))[name], x, p) == by["from215"][name])
        per[tag] = group(f"sector247_feed 215 share vs review {tag}", nn, ee)
        n, e = n + nn, e + ee
    pl = data["producer"]["ledger215"]
    check(all(v["equal"] == v["compared"] > 0 for v in pl.values()), "producer's 215 ledgers")
    same = diff = cnt = 0
    for f in FLAVOURS:
        for kind in ("total", "induced"):
            for part, pn in ((0, "re"), (1, "im")):
                k, ka = rotated("k", f, kind, part), rotated("kalt", f, kind, part)
                for name in (xn, yn):
                    cnt += 1
                    same += rational_equal(k[name], rat(rec(data, f, 16, kind, name)[pn]))
                    diff += not rational_equal(k[name], ka[name])
    check(same == 0, f"the released 215-only share equals the complete class in {same} functions")
    check(diff > 0, "the 215-only share does not depend on the 247 ordering")
    return {"cells_equal": f"{e}/{n}", "by_run": per,
            "producer_ledgers": {k: f"{v['equal']}/{v['compared']}" for k, v in pl.items()},
            "rotation": f"{r1} = {n1}, {r2} = {n2}: B = -c({r2}) / u, A = (c({r1}) - 2 B) / (1 + u)",
            "share_equals_complete_class_exactly": f"{same}/{cnt} (must be 0)",
            "share_differs_between_orderings": f"{diff}/{cnt}",
            "statement": ("an exact public anchor of ONE single-parent share (the 215-only share released in "
                          "sector247_feed) at the review's fresh primes, both orderings; the share is contained in the "
                          "complete class and must never be added to it. Not an anchor of the 247-row coefficient")}


def overlaps(data, mutate=None):
    """Exact Q(eps) identity of every function shared with the released fixtures (fails on empty groups)."""
    q = TARGET["native"]
    recs = data["coefficients"]["records"]
    four = data["four_line"]["targets"]["212"]["records"]
    four_spin = data["four_line_spin"]["targets"]["212"]["functions"]
    five = data["five_line"]["targets"]
    rows = data["paper-tables"]["rows"]
    _, ins = split_row(rows[str(TARGET["x149_row"])])
    chart = dict(zip(("v12", "v23", "v34", "v45", "v15", "mTsq", "qsq"), [Q(x) for x in data["table"]["top_crossed_paper_chart"]]))
    parsed = parse_insertion(ins, chart)
    check(len(parsed) == 1, f"T1[{TARGET['x149_row']}] is not a single dotted direction")
    (ep, z), c17 = next(iter(parsed.items()))
    check(ep == 3 and sum(z) == -1, f"T1[{TARGET['x149_row']}] form")
    check(c17 == chart["qsq"] + chart["v12"] - chart["v34"], "c17 = qsq + v12 - v34 (released convention)")
    nd = data["coefficients"]["native_masters"]["intermediate_directions"]["149"]
    check(nd == {"X149": [[[1, 0, 2, 0, 1, 0, 0, 1, 0, 0, 0], ["1"]]]}, "X149 is not I149(D3^2) with coefficient 1")

    def mine(f, col, kind, name, part):
        r = rat(recs[f"{q}|{f}|{col}|{kind}|{name}"][part])
        if mutate and (f, col, kind, name, part) == mutate:
            r = ([r[0][0] + 1] + r[0][1:], r[1])
        return r

    def released(pkg, targets):
        recs_ = data[pkg]["records"]

        def get(f, col, kind, n, p):
            for t in targets:
                k = f"{t}|{f}|{col}|{kind}|{n}" if t else f"{f}|{col}|{kind}|{n}"
                if k in recs_:
                    return recs_[k][p]
            return None
        return get

    def ab(name):
        return ("UNIT" if name[0] == "A" else "DOT3")
    spin_cols = (("n_l^0", 19), ("n_l^1", 19), ("cprime", 1))
    specs = {
        "four_line_212": (("X212", "Y212"), lambda f, col, k, n, p: four[f"{f}|16|{k}|combined"][f"{n[0]}_{p}"] if col == 16 else
                          four_spin.get(f"{'cp^0' if f == 'cprime' else f}|{col}|total|{0 if p == 're' else 1}|"
                                        f"{'' if n[0] in 'ab' else 'all|'}{n}")),
    }
    for t in ("244", "214", "213", "181", "151"):
        specs[f"five_line_{t}"] = ((f"A{t}", f"B{t}"),
                                   lambda f, col, k, n, p, t=t: (five[t]["records"][f"{f}|16|{k}|combined"] if col == 16 else
                                                                 five[t]["records_cprime"]["n_l^0|cprime1|total|combined"]
                                                                 if f == "cprime" else
                                                                 five[t]["records"][f"{f}|19|total|combined"])[f"{ab(n)}_{p}"])
    for label, pkg, targets, names in (
            ("native23_86", "native23_86", ("23", "86"), ("A151", "B151", "A214", "B214")),
            ("native149_101", "native149_101", ("149", "101"), ("A151", "B151", "A181", "B181", "A213", "B213", "X149")),
            ("native165", "native165", ("",), ("A181", "B181")),
            ("native100", "native100", ("100",), ("A244", "B244")),
            ("native84", "native84", ("84",), ("alpha245", "beta245", "alpha215", "beta215", "A244", "B244", "A214",
                                               "B214", "A213", "B213", "X212", "Y212"))):
        g = released(pkg, targets)
        specs[label] = (names, lambda f, col, k, n, p, g=g: g(f, col, k, n, p))
    res = {}
    for label, (names, other_of) in specs.items():
        n16 = e16 = ns = es = 0
        for name in names:
            for part in ("re", "im"):
                for f in FLAVOURS:
                    for kind in ("total", "induced"):
                        other = other_of(f, 16, kind, name, part)
                        check(other is not None, f"{label}: {name} {f} {kind} missing in the released fixture")
                        n16 += 1
                        e16 += rational_equal(mine(f, 16, kind, name, part), other if isinstance(other, tuple) else rat(other))
                for f, col in spin_cols:
                    other = other_of(f, col, "total", name, part)
                    check(other is not None, f"{label}: {name} {f} column {col} missing in the released fixture")
                    ns += 1
                    es += rational_equal(mine(f, col, "total", name, part), other if isinstance(other, tuple) else rat(other))
        res[label] = {"functions": list(names),
                      "column16_total_induced": group(f"exact identity with released {label} (column 16)", n16, e16),
                      "spin_columns_total": group(f"exact identity with released {label} (spin columns)", ns, es)}
    extra = sorted({k.rsplit("|", 1)[1] for k in four_spin} - {"X212", "Y212"})
    ns = es = 0
    for name in extra:
        for part in ("re", "im"):
            for f, col in spin_cols:
                ns += 1
                es += rational_equal(mine(f, col, "total", name, part), rat(specs["four_line_212"][1](f, col, "total", name, part)))
    res["four_line_212_spin_other_functions"] = {"functions": extra,
                                                 "spin_columns_total": group("exact identity with released four-line spin "
                                                                             "(other functions)", ns, es)}
    # X149 = the released T1[17] coefficient: identity above; the same function times c17 must differ everywhere
    n149 = released("native149_101", ("149",))
    same = sum(rational_equal(rscale(mine(f, 16, k, "X149", p), c17), rat(n149(f, 16, k, "X149", p)))
               for f in FLAVOURS for k in ("total", "induced") for p in ("re", "im"))
    check(same == 0, f"X149 x c17 equals the released X149 in {same} cells")
    res["X149_identity"] = {"cells_equal": res["native149_101"]["column16_total_induced"],
                            "control_X149_times_c17": f"{same}/8 equal (must be 0)",
                            "c17": f"{c17} (qsq + v12 - v34 from the literal T1[{TARGET['x149_row']}] on the crossed chart)",
                            "statement": ("X149, the coefficient of I149(D3^2) = T1[17]/(eps^3 c17) fitted inside this "
                                          "chain, is identical to the released 149/101 coefficient of the same direction "
                                          "(column 16 and spin columns); this replaces the producer's open item on the "
                                          "149/101 overlap")}
    # the review's '5Lcp:cprime0' group: the five-line c' record of its other packing must differ from c' column 1
    cp0 = sum(rational_equal(mine("cprime", 1, "total", f"{x}{t}", p),
                             rat(five[t]["records_cprime"]["n_l^0|cprime0|total|combined"][f"{ab(x)}_{p}"]))
              for t in ("244", "214", "213", "181", "151") for x in "AB" for p in ("re", "im"))
    res["five_line_cprime0_pairing"] = {"cells_equal": f"{cp0}/20",
                                        "statement": ("the review's overlap file also pairs c' column 1 with the five-line "
                                                      "'cprime0' record and finds 0/20, as here: that record is not the c' "
                                                      "column-1 function; the matching pairing (cprime1) is 20/20 above. "
                                                      "The review's '806/806' therefore counts 786 equal cells of 806 "
                                                      "compared, the 20 being this non-matching pairing")}
    # cell counts against the review's overlap file
    rv = data["review"]["overlaps"]

    def cells(label, which):
        return int(res[label][which].split("/")[1])
    mapping = {"4L": cells("four_line_212", "column16_total_induced"),
               "5L": sum(cells(f"five_line_{t}", "column16_total_induced") for t in ("244", "214", "213", "181", "151"))
               + sum(cells(f"five_line_{t}", "spin_columns_total") for t in ("244", "214", "213", "181", "151")) * 2 // 3,
               "149/101": cells("native149_101", "column16_total_induced") + cells("native149_101", "spin_columns_total"),
               "23/86": cells("native23_86", "column16_total_induced") + cells("native23_86", "spin_columns_total"),
               "165": cells("native165", "column16_total_induced") + cells("native165", "spin_columns_total"),
               "fit84(sibling)": cells("native84", "column16_total_induced"),
               "spin84(sibling)": cells("native84", "spin_columns_total")}
    for k, v in mapping.items():
        check(rv[k]["compared"] == rv[k]["equal"] == v, f"overlap {k}: {v} cells here, the review compared {rv[k]['compared']}")
    check(rv["5Lcp:cprime1"]["equal"] == 20 and rv["5Lcp:cprime0"]["equal"] == 0, "review c' pairings")
    res["cell_counts_match_review"] = mapping
    res["native100_note"] = ("the review compared 56 cells with the native-100 fit before its release (alpha/beta 245 and "
                             "A/B 244); the released native-100 package ships A/B 244 (and not alpha/beta 245), compared here")
    return res


class Contractor:
    def __init__(self, masters, rows=None, mt=None):
        self.m = masters
        self.rows = dict(TARGET["rows"]) if rows is None else rows
        self.p = TARGET["eps_power"]
        self.norm = 256 * PI ** 4 * dec(MT_DEC if mt is None else mt)

    def series(self, r):
        re_, im_ = laurent(*rat(r["re"]), self.p), laurent(*rat(r["im"]), self.p)
        return {k: (re_.get(k, Q(0)), im_.get(k, Q(0))) for k in sorted(set(re_) | set(im_))}

    def contract(self, name, ser, source):
        row = self.rows[name]
        tab = self.m[source][row]
        res = {}
        for n, (cr, ci) in ser.items():
            for w in range(0, 1 - n + self.p):
                k = n + w - self.p
                check(w in tab, f"T1[{row}] weight {w} beyond the available range is needed (order {k})")
                (vr, vi), err = tab[w]
                acc = res.setdefault(k, [Q(0), Q(0), D(0)])
                acc[0] += cr * vr - ci * vi
                acc[1] += cr * vi + ci * vr
                acc[2] += dec(cr * cr + ci * ci).sqrt() * dec(err)
        return res

    def born(self, z_im):
        return 2 * dec(z_im) / self.norm


def born_class(con, by_name, sources=SOURCES):
    """{source: {order: Born}}, {source: {order: complex z}}, {source: {order: bound}}, per direction (s4)."""
    born, z, bound, per = {}, {}, {}, {}
    for s in sources:
        tot = {}
        for name, r in by_name.items():
            res = con.contract(name, con.series(r), s)
            for k, v in res.items():
                t = tot.setdefault(k, [Q(0), Q(0), D(0)])
                t[0] += v[0]
                t[1] += v[1]
                t[2] += v[2]
            if s == "s4":
                per[name] = {k: con.born(v[1]) for k, v in sorted(res.items())}
        born[s] = {k: con.born(v[1]) for k, v in sorted(tot.items())}
        z[s] = {k: (v[0], v[1]) for k, v in tot.items()}
        bound[s] = {k: v[2] for k, v in tot.items()}
    return born, z, bound, per


def physics(data, con):
    phys, raw = {}, {}
    for f in FLAVOURS:
        cl = classes(data, f)
        phys[f] = {}
        for kind in KINDS:
            born, z, bound, per = born_class(con, cl[kind])
            check(set(born["s4"]) == set(range(-4, 1)), f"{f} {kind}: Born orders {sorted(born['s4'])}")
            e = {s: {"raw": {str(k): fmt(v) for k, v in born[s].items()}, "finite_exp": fmt(with_exp(born[s]))} for s in SOURCES}
            scale = 2 / con.norm
            e["by_direction_s4"] = {n: {str(k): fmt(v) for k, v in per[n].items()} for n in TARGET["rows"]}
            e["propagated_T1_bound_finite_born"] = fmt(scale * bound["s4"][0], 5)
            e["s4_minus_s0_complex_max"] = fmt(max(abs(Cx(z["s4"][k][0] - z["s0"][k][0], z["s4"][k][1] - z["s0"][k][1]))
                                                   for k in z["s4"]), 5)
            e["propagated_T1_bound_complex"] = {str(k): fmt(v, 5) for k, v in sorted(bound["s4"].items())}
            for s in ("s0", "bank"):
                e[f"s4_minus_{s}_born_max_all_orders"] = fmt(max(abs(born["s4"][k] - born[s][k]) for k in born["s4"]), 5)
                e[f"s4_minus_{s}_finite_raw"] = fmt(born["s4"][0] - born[s][0], 5)
                e[f"s4_minus_{s}_finite_exp"] = fmt(with_exp(born["s4"]) - with_exp(born[s]), 5)
            phys[f][kind] = e
            raw[(f, kind)] = {"born": born, "bound": {k: scale * v for k, v in bound["s4"].items()}, "per": per}
        # total = induced + direct exactly (class closure); removing a class breaks it
        for s in SOURCES:
            for k in range(-4, 1):
                b = raw[(f, "total")]["born"][s][k] - raw[(f, "induced")]["born"][s][k] - raw[(f, "direct")]["born"][s][k]
                check(abs(b) < D("1e-70"), f"{f} {s}: total != induced + direct at eps^{k}")
        check(abs(raw[(f, "total")]["born"]["s4"][0] - raw[(f, "direct")]["born"]["s4"][0]) > D("1e-6"),
              f"{f}: removing the induced class must change the total")
    return phys, raw
def cancellation(raw):
    """Class split of the exp total: how much a bias confined to one class would be amplified."""
    out = {}
    for f in FLAVOURS:
        t, i, d = (with_exp(raw[(f, k)]["born"]["s4"]) for k in KINDS)
        rt, ri, rd = (raw[(f, k)]["born"]["s4"][0] for k in KINDS)
        out[f] = {"exp_total": fmt(t, 10), "exp_induced": fmt(i, 10), "exp_direct": fmt(d, 10),
                  "exp_total_over_induced": fmt(t / i, 4),
                  "amplification_of_a_bias_in_the_induced_class_only": fmt(abs(i / t), 4),
                  "amplification_of_a_bias_in_the_direct_class_only": fmt(abs(d / t), 4),
                  "raw_total": fmt(rt, 10), "raw_induced": fmt(ri, 10), "raw_direct": fmt(rd, 10)}
    amp = max(D(out[f][k]) for f in FLAVOURS for k in ("amplification_of_a_bias_in_the_induced_class_only",
                                                        "amplification_of_a_bias_in_the_direct_class_only"))
    check(amp < 10, f"class split: amplification {amp} (a strong cancellation would need its own disclosure)")
    out["statement"] = (f"no strong cancellation between the classes: a relative bias confined to one class moves the exp "
                        f"total by at most {fmt(amp, 3)} times that bias; a bias common to all classes rescales the total. "
                        "Neither kind of bias of the binary64 numerator inputs is bounded")
    return out




def mass_control(raw):
    check(Q(173.3) == MT_BIN64, "float(173.3) changed?")
    ratio = MT_DEC / MT_BIN64
    out = {"decimal_mt": str(MT_DEC), "binary64_mt_exact": str(MT_BIN64), "relative_change_of_prefactor": fmt(ratio - 1, 12),
           "scope": ("only the explicit 1/m_t of the native phase changes; numerator packets, chart, coefficients and "
                     "masters are fixed; not a bound on any other binary64 effect of the numerators"),
           "signed_shift_binary64_minus_decimal": {}}
    for f in FLAVOURS:
        c = raw[(f, "total")]["born"]["s4"]
        out["signed_shift_binary64_minus_decimal"][f] = {"finite_raw": fmt(c[0] * dec(ratio - 1), 6),
                                                         "finite_exp": fmt(with_exp(c) * dec(ratio - 1), 6)}
    return out
def spin_ledger(data, con, raw):
    def born(by_name):
        return born_class(con, by_name, ("s4", "s0"))[0]

    def e2(r):
        return {p: [["0", "0"] + r[p][0], r[p][1]] for p in ("re", "im")}

    def summ(a, b, s=1, sc=None):
        out = {}
        for p in ("re", "im"):
            bb = rat(b[p])
            if sc is not None:
                bb = (pmul(bb[0], sc), bb[1])
            out[p] = [[str(x) for x in y] for y in radd(rat(a[p]), bb, s)]
        return out

    names = list(TARGET["rows"])
    packed = {n: rec(data, "n_l^0", 19, "total", n) for n in names}
    cp = {n: rec(data, "cprime", 1, "total", n) for n in names}
    orient = {n: rec(data, "n_l^1", 19, "total", n) for n in names}
    eff = {"n_l^0": {"P_minus_L68_full_spin_shift": {n: summ(packed[n], e2(cp[n])) for n in names},
                     "packed_col19_2cprime_plus_3cprime_eps": packed,
                     "cprime_eps2": {n: e2(cp[n]) for n in names}},
           "n_l^1": {"orientation_D0939_minus_D0937_col19": orient}}
    out = {}
    for f, effs in eff.items():
        sub = raw[(f, "total")]["born"]["s4"][0]
        radius = raw[(f, "total")]["bound"][0]
        out[f] = {}
        for name, r in effs.items():
            b = born(r)
            fin, ex = b["s4"].get(0, D(0)), with_exp(b["s4"])
            out[f][name] = {"laurent_raw_s4": {str(k): fmt(v, 12) for k, v in b["s4"].items()},
                            "finite_raw": fmt(fin, 12), "finite_exp": fmt(ex, 12),
                            "s4_minus_s0_finite_raw": fmt(fin - b["s0"].get(0, 0), 3),
                            "relative_to_column16_total_raw": fmt(abs(fin / sub), 4),
                            "over_propagated_T1_bound_raw": fmt(abs(fin) / radius, 4)}
    c = born(cp)["s4"]
    lo = min(c)
    z = D(0)
    l67 = {k: (c.get(k, z) + c.get(k - 1, z)) / 2 for k in range(lo, 1)}
    l78 = {k: -(c.get(k, z) + c.get(k - 1, z) / 2) for k in range(lo, 1)}
    out["n_l^0"]["L67_minus_L68"] = {"finite_raw": fmt(l67[0], 12), "finite_exp": fmt(with_exp(l67), 12)}
    out["n_l^0"]["L78_minus_L68"] = {"finite_raw": fmt(l78[0], 12), "finite_exp": fmt(with_exp(l78), 12)}
    # packing quantization: column 19 against (2 + 3 eps) c' formed exactly from the c' fit
    q23 = {n: summ(packed[n], cp[n], -1, [Q(2), Q(3)]) for n in names}
    b = born(q23)["s4"]
    out["n_l^0"]["quantization_col19_minus_2_3eps_cprime"] = {"finite_raw": fmt(b.get(0, D(0)), 12),
                                                              "finite_exp": fmt(with_exp(b), 12)}
    out["identities"] = ("P - L68 = c'(eps+1)(eps+2) = (2c' + 3c' eps) + c' eps^2 for the quadratic fit through D_s = 6, 7, 8; "
                         "L67 - L68 = c'(1+eps)/2; L78 - L68 = -c'(1+eps/2); all formed exactly before contraction")
    out["scope"] = ("total kind from the producer's exact spin fit (its inputs are total-only); the central values use L68 "
                    "(linear spin fit through D_s = 6, 8). The induced/direct split of these effects is NOT established")
    return out


def chart_control(data, u, u_unc, f, kind):
    """Producer's uncrossed-chart corruption: keep c1 W1 + c2 W2 fixed and re-express it with u' (exact)."""
    cl = classes(data, f)[kind]
    xn, yn = TARGET["rows"]
    out = {xn: {}, yn: {}}
    bp = u / u_unc
    for p in ("re", "im"):
        A, B = rat(cl[xn][p]), rat(cl[yn][p])
        out[yn][p] = [[str(x) for x in y] for y in rscale(B, bp)]
        xa = rscale(A, (1 + u) / (1 + u_unc))
        xb = rscale(B, (2 - 2 * bp) / (1 + u_unc))
        out[xn][p] = [[str(x) for x in y] for y in radd(xa, xb)]
    return out


def control_born(data, masters, name, f, kind, u=None, u_unc=None):
    """Born series {order: value} (s4) of one contraction-level corruption of the complete class."""
    cl = classes(data, f)[kind]
    xn, yn = TARGET["rows"]
    if name == "uncrossed":
        by, con, src = chart_control(data, u, u_unc, f, kind), Contractor(masters), "s4"
    elif name.startswith("flip"):
        by = {n: ({p: [[str(-Q(x)) for x in r[p][0]], r[p][1]] for p in ("re", "im")} if n[0] == name[-1] else r)
              for n, r in cl.items()}
        con, src = Contractor(masters), "s4"
    elif name == "rowswap":
        by, con, src = cl, Contractor(masters, rows={xn: TARGET["rows"][yn], yn: TARGET["rows"][xn]}), "s4"
    else:
        by, con, src = cl, Contractor(masters), "bank"
    return born_class(con, by, (src,))[0][src]


def negative_controls(data, masters, raw, u, u_unc):
    """Contraction-level corruptions: each must move the result; the producer's own controls are reproduced."""
    prod = data["producer"]["contraction_controls"]
    xn, yn = TARGET["rows"]
    out, worst = {}, D(0)
    check(set(prod) == {"uncrossed", "flipX", "flipY", "rowswap", "bank"}, "producer control set changed")
    for name in ("uncrossed", "flipX", "flipY", "rowswap", "bank"):
        res = {}
        for f in FLAVOURS:
            res[f] = {}
            for kind in ("total", "induced"):
                b = control_born(data, masters, name, f, kind, u, u_unc)
                fin, ex = b[0], with_exp(b)
                central = raw[(f, kind)]["born"]["s4"][0]
                moved = abs(fin - central) / abs(central)
                entry = {"finite_raw": fmt(fin, 12), "finite_exp": fmt(ex, 12), "relative_move_from_central": fmt(moved, 3)}
                ref = prod[name][f][kind]
                pf, pe = D(ref["born_GeV_minus2_s4"]["0"]), D(ref["born_finite_exp_2gammaE_s4"])
                d = max(abs(fin - pf) / abs(pf), abs(ex - pe) / abs(pe))
                worst = max(worst, d)
                check(d < D("2e-15"), f"control {name} {f} {kind}: {fin} / {ex} vs producer {pf} / {pe}")
                entry["reproduces_the_producer_control"] = True
                if name != "bank":
                    check(moved > D("1e-3"), f"control {name} {f} {kind} does not move the finite value")
                res[f][kind] = entry
        out[name] = res
    out["agreement_with_the_producer_controls_max_rel"] = fmt(worst, 3)
    out["statement"] = (f"uncrossed chart (u -> u' of the native chart in the T1[7]/T1[8] directions), sign flip of {xn} or "
                        f"{yn}, and the T1 row swap 7 <-> 8 each move the finite values by > 0.1 %; the bank masters "
                        "(transport-route check, s0 lineage) do not. All five reproduce the producer's own control "
                        "contractions to binary64 printing precision; the swap and both flips also reproduce the "
                        "reviewer's own contractions (comparisons)")
    return out


def compare_external(data, phys, raw, spin, recon, masters):
    prod = data["producer"]["born_column16"]
    xn, yn = TARGET["rows"]
    out = {}
    n = nfig = 0
    worst = D(0)
    for f in FLAVOURS:
        for kind in KINDS:
            p = prod[f][kind]
            mine = raw[(f, kind)]
            pairs = []
            for s in ("s4", "s0"):
                for k, v in p[f"born_GeV_minus2_{s}"].items():
                    pairs.append((mine["born"][s][int(k)], D(v)))
                pairs.append((with_exp(mine["born"][s]), D(p[f"born_finite_exp_2gammaE_{s}"])))
            for name, by in p["born_by_direction_s4"].items():
                nm = {"X": xn, "Y": yn}[name]
                for k, v in by.items():
                    pairs.append((mine["per"][nm].get(int(k), D(0)), D(v)))
            for a, b in pairs:
                n += 1
                d = abs(a - b) / abs(b) if b else abs(a)
                check(d < D("1e-15") or (not b and abs(a) < D("1e-40")), f"{f} {kind}: recontraction {a} vs producer {b}")
                worst = max(worst, d if b else D(0))
            for key, mine_v in (() if kind == "direct" else (("born_bound_finite", mine["bound"][0]),)):
                b = D(p[key])
                check(abs(mine_v - b) / b < D("1e-4"), f"{f} {kind}: propagated bound {mine_v} vs {b}")
            m = max(abs(mine["born"]["s4"][k] - mine["born"]["s0"][k]) for k in mine["born"]["s4"])
            b = D(p["born_s4_minus_s0_max"])
            check(abs(m - b) / b < D("1e-3"), f"{f} {kind}: s4 - s0 {m} vs {b}")
            m, b = D(phys[f][kind]["s4_minus_s0_complex_max"]), D(p["s4_minus_s0_complex_max"])
            check(abs(m - b) / b < D("1e-3"), f"{f} {kind}: complex s4 - s0 {m} vs {b}")
            nfig += 2
            if kind != "direct":
                pb = p["propagated_T1_bound_complex"]
                mb = phys[f][kind]["propagated_T1_bound_complex"]
                check(set(pb) == set(mb), f"{f} {kind}: bound orders")
                for k in pb:
                    check(abs(D(mb[k]) - D(pb[k])) / D(pb[k]) < D("1e-3"), f"{f} {kind}: complex bound eps^{k}")
                    nfig += 1
                nfig += 1
    out["producer_s4_minus_s0_and_bound_figures"] = {
        "compared": nfig, "tolerance": "1e-3 relative (printed to 5 digits)",
        "scope": ("max_k |Born s4 - s0| and max_k |z s4 - z s0| for all three classes; the propagated T1 bound (finite Born "
                  "and complex, every order) for total and induced; the producer's direct-class bound is total + induced, "
                  "below")}
    out["producer_printed_numbers"] = {"compared": n, "max_relative_difference": fmt(worst, 3),
                                       "scope": ("Born s4 and s0 orders eps^-4..eps^0, exp finite s4 and s0, T1[7]/T1[8] "
                                                 "split; total, induced, direct; both flavours (printed to 16 digits)")}
    bnd = {}
    for f in FLAVOURS:
        b = D(prod[f]["direct"]["born_bound_finite"])
        s = raw[(f, "total")]["bound"][0] + raw[(f, "induced")]["bound"][0]
        own = raw[(f, "direct")]["bound"][0]
        check(abs(s - b) / b < D("1e-4"), f"{f}: direct bound convention")
        bnd[f] = {"producer_direct_bound_equals_total_plus_induced_bounds": fmt(s, 5),
                  "bound_from_the_direct_coefficients_themselves": fmt(own, 5)}
    out["propagated_bound_convention"] = bnd
    # eps^-4 from Y only: the X direction contributes exactly zero there (T1[7] weight 0 = 0)
    for f in FLAVOURS:
        for kind in KINDS:
            check(raw[(f, kind)]["per"][xn].get(-4, D(0)) == 0 and raw[(f, kind)]["per"][yn].get(-4, D(0)) != 0,
                  f"{f} {kind}: the eps^-4 Born term must come from {yn} only")
    out["eps^-4_from_Y_only"] = f"exact: the {xn} contribution at eps^-4 is 0 for every flavour and class"
    # the reviewer's own contraction (about 20 digits): every order, s4 and s0, exp finite, by direction
    rv = data["review"]["contraction"]
    worst, m = D(0), 0

    def close(a, b, what):
        nonlocal worst, m
        b = D(b)
        d = abs(a - b) / abs(b) if b else abs(a)
        check(d < D("1e-18") if b else abs(a) < D("1e-40"), f"{what}: review {b} vs {a}")
        worst, m = max(worst, d if b else D(0)), m + 1
    for col, r in rv["default"]["columns"].items():
        f, kind = col.split("|")
        for s in ("s4", "s0"):
            if s not in r:
                continue
            for k, v in r[s]["born"].items():
                close(raw[(f, kind)]["born"][s][int(k)], v, f"{col} {s} eps^{k}")
            close(with_exp(raw[(f, kind)]["born"][s]), r[s]["finite_exp"], f"{col} {s} exp")
            if s == "s4" and "by_dir" in r[s]:
                for nm, by in r[s]["by_dir"].items():
                    for k, v in by.items():
                        close(raw[(f, kind)]["per"][nm].get(int(k), D(0)), v, f"{col} {nm} eps^{k}")
                check(r[s]["lowest_coef_order"] == TARGET["lowest_order"], f"{col}: review lowest orders")
    out["review_contraction_values"] = {"compared": m, "max_relative_difference": fmt(worst, 3),
                                        "columns": sorted(rv["default"]["columns"]),
                                        "tolerance": "1e-18 relative (the review prints about 20 digits)"}
    worst, m = D(0), 0
    for mode, name in (("ROWSWAP", "rowswap"), ("SIGNX", "flipX"), ("SIGNY", "flipY")):
        for col, r in rv[mode]["columns"].items():
            f, kind = col.split("|")
            if kind == "direct":
                continue
            b = control_born(data, masters, name, f, kind)
            for k, v in r["s4"]["born"].items():
                close(b[int(k)], v, f"review {mode} {col} eps^{k}")
    out["review_corruption_contractions"] = {"compared": m, "max_relative_difference": fmt(worst, 3),
                                             "controls": ["rows 7 <-> 8 swapped", "X sign flipped", "Y sign flipped"]}
    hr = data["review"]["headline_reproduced"]
    m = 0
    for f, key in (("n_l^0", "n_l^0 (D0496)"), ("n_l^1", "n_l^1 (D0937+D0939)")):
        for a, b in ((raw[(f, "total")]["born"]["s4"][0], D(hr[key]["finite_raw"])),
                     (with_exp(raw[(f, "total")]["born"]["s4"]), D(hr[key]["finite_exp"]))):
            check(abs(a - b) / abs(b) < D("1e-15"), f"{f}: review headline {b} vs {a}")
            m += 1
    out["review_headline_values"] = {"compared": m, "tolerance": "1e-15 relative (printed to 17 digits)"}
    ps = data["producer"]["spin"]
    pairs = [(spin["n_l^0"]["P_minus_L68_full_spin_shift"], ps["n_l^0"]["P_minus_L68_full_spin_shift|total"]),
             (spin["n_l^0"]["packed_col19_2cprime_plus_3cprime_eps"], ps["n_l^0"]["packed_col19|total"]),
             (spin["n_l^0"]["cprime_eps2"], ps["n_l^0"]["cprime_eps2|total"]),
             (spin["n_l^1"]["orientation_D0939_minus_D0937_col19"], ps["n_l^1"]["orientation_D0939_minus_D0937_col19|total"])]
    worst, m = D(0), 0
    for mine, theirs in pairs:
        for key in ("finite_raw", "finite_exp"):
            d = abs(D(mine[key]) - D(theirs[key])) / abs(D(theirs[key]))
            check(d < D("1e-10"), f"spin {key}: {mine[key]} vs {theirs[key]}")
            worst, m = max(worst, d), m + 1
    cu = ps["n_l^0"]["cprime_unshifted|total"]
    for mine, theirs in ((spin["n_l^0"]["L67_minus_L68"], ("L67_minus_L68_finite_raw", "L67_minus_L68_finite_exp")),
                         (spin["n_l^0"]["L78_minus_L68"], ("L78_minus_L68_finite_raw", "L78_minus_L68_finite_exp"))):
        for key, tk in zip(("finite_raw", "finite_exp"), theirs):
            d = abs(D(mine[key]) - D(cu[tk])) / abs(D(cu[tk]))
            check(d < D("1e-10"), f"spin {tk}")
            worst, m = max(worst, d), m + 1
    out["spin_orientation_vs_producer"] = {"compared": m, "max_relative_difference": fmt(worst, 3)}
    sr = data["review"]["spin"]
    worst, m = D(0), 0
    for mine, key in ((spin["n_l^0"]["P_minus_L68_full_spin_shift"], "n_l0_P_minus_L68_raw_exp"),
                      (spin["n_l^0"]["packed_col19_2cprime_plus_3cprime_eps"], "n_l0_packed_col19_raw_exp"),
                      (spin["n_l^0"]["L67_minus_L68"], "n_l0_L67_minus_L68_raw_exp"),
                      (spin["n_l^0"]["L78_minus_L68"], "n_l0_L78_minus_L68_raw_exp"),
                      (spin["n_l^1"]["orientation_D0939_minus_D0937_col19"], "n_l1_orientation_col19_raw_exp"),
                      (spin["n_l^0"]["cprime_eps2"], "n_l0_cprime_eps2_raw")):
        theirs = sr[key] if isinstance(sr[key], list) else [sr[key]]
        for k, t in zip(("finite_raw", "finite_exp"), theirs):
            d = abs(D(mine[k]) - D(t)) / abs(D(t))
            check(d < D("1e-10"), f"spin vs review {key} {k}: {mine[k]} vs {t}")
            worst, m = max(worst, d), m + 1
    qz = spin["n_l^0"]["quantization_col19_minus_2_3eps_cprime"]
    check(abs(D(qz["finite_raw"])) <= D(sr["quantization_col19_minus_(2+3eps)cprime_max_abs"]) * 2, "spin quantization")
    out["spin_orientation_vs_review"] = {"compared": m, "max_relative_difference": fmt(worst, 3),
                                         "quantization_review_max_abs": sr["quantization_col19_minus_(2+3eps)cprime_max_abs"]}
    out["reconstruction_margin"] = {t: recon[t]["log2_M_over_2H2_shipped"] + " bits" for t in ("main", "spin")}
    return out


def coverage(data, st):
    u = data["provenance"]["public_row_union"]
    below = st["rows_below_T1_223"]
    public = sorted(u["public_rows_at_parent"])
    new = sorted(TARGET["rows"].values())
    check(sorted({r for v in u["packages"].values() for r in v["rows"]}) == public, "union of the package rows")
    check(set(public) <= set(below), "public rows outside the 36")
    check(not set(public) & set(new), f"rows {new} were already public")
    check(len(public) == u["public_count_at_parent"], "public count at the parent")
    check(not any(f"native{TARGET['native']}" in p for p in u["packages"]), "this package counted at its own parent")
    after = sorted(set(public) | set(new))
    open_rows = sorted(set(below) - set(after))
    check(len(after) == len(public) + len(new), "coverage after the release")
    return {"parent": u["parent"], "public_rows_at_parent": public, "public_count_at_parent": f"{len(public)}/{len(below)}",
            "new_directions": new, "public_rows_after_release": after,
            "public_count_after_release": f"{len(after)}/{len(below)}", "open_rows": open_rows,
            "statement": (f"T1[7] and T1[8] are two of the six three-line directions below T1 223; "
                          f"{'no row remains open' if not open_rows else f'rows {open_rows} remain open'} in the count of "
                          "directions of the complete 247 row; counted from the Git objects of the released packages at "
                          "the parent; in-progress private work is never counted. A direction count, not an amplitude: "
                          "other parents feed the same rows")}


def double_counting(data):
    return {"never_add_to_this_class": {
                "single-parent shares": ("from246, from245, from215, from183 are ordering-dependent routing ledgers "
                                         "contained in the complete class (they differ between the two 247 orderings while "
                                         "the class does not); never add one to the class, to each other across orderings, "
                                         "or to any other result"),
                "sector247_feed whole-word diagnostic": ("the released sector247_feed '17 lower directions' diagnostic "
                                                         "contains the from215 S84 share of this row (equal to the "
                                                         "review's from215 share at fresh primes, checked above)"),
                "D0409 S95 / complete-215 rows 7, 8": "another graph (used here only as a rotation and master anchor)",
                "native-220 rank-six table rows 7, 8": "another parent, disjoint words"},
            "review_list": data["review"]["never_add_to_this_class"],
            "other_247_projections": ("the released four-line, five-line, native23_86, native149_101, native165, native100 "
                                      "and native84 packages share intermediate functions with this chain (identical, "
                                      "checked above) but project onto other rows")}


PUBLIC_NATIVE_CORES = frozenset({"0", "23", "84", "86", "23-86", "31", "33", "87", "100", "101", "148", "149", "149-101",
                                 "165", "213", "215", "244", "247", "247-245", "254"})


NATIVE_TOKEN = r"(?:gg-common-)?native(\d+(?:-\d+(?![A-Za-z]))?)(?:-[A-Za-z0-9]+)?(?:-cluster)?(?:\.json)?"


# Private fragments are written {~...~} and stored REVERSED (decoded at run time), so that this file and its tests
# contain none of them in any form and the scan below also runs, unexempted, over this file itself.


def decode(stored):
    return re.sub(r"\{~(.*?)~\}", lambda m: m.group(1)[::-1], stored)


FORBIDDEN_STORED = (r"/{~derahs~}/", r"/{~emoh~}/", r"/{~egarots~}/", r"/{~ehcac-dliub/nommoc~}", r"/{~pmt~}/",
                    r"(?i){~ihcsrihv~}", r"(?i){~seilhpti~}", r"(?i){~xilebu~}", r"\b[a-z]{~edon~}\d+",
                    r"(?i){~atadytiratinulacol_pti~}", r"\b{~sitarg~}\b", r"\b{~tsevni-upc~}\b",
                    r"(?i){~elbatpmeerp_upc_boj~}", r"(?i)\b(?:account|partition|qos)\s*=", r"(?i)\b{~soq~}\s*[:=]",
                    r"(?i)bearer\s+[A-Za-z0-9]", r"{~-tna-ks~}",
                    r"(?i)(?:password|passwd|secret|token)\s*[=:]\s*['\"]?[A-Za-z0-9/+_.-]{12,}", r"-----BEGIN [A-Z ]*PRIVATE KEY",
                    r"\b[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}\b", r"\b{~f3862f2e~}\b",
                    r"(?i)\b{~inimeg~}\b", r"(?i)\b{~edualc~}\b", r"(?i){~ciporhtna~}", r"(?i)\b{~ianepo~}\b",
                    r"(?i)\b{~-tpg~}\d", r"(?i)\b{~xedoc~}\b", r"(?i)\b{~daerht 3T~}",
                    r"(?<![A-Za-z0-9._%+-])[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\.[A-Za-z]{2,}",
                    r"(?i){~tnuocca-edualc~}", r"(?i)\b{~_phg~}[A-Za-z0-9]{20,}", r"(?i)\b{~supo~}\b",
                    r"(?i)\b{~tennos~}\b", r"(?i)\b{~ukiah~}\b", r"(?i){~tnega-bus~}", r"(?i)\b{~hctabs~}\b")


FORBIDDEN = tuple(decode(rx) for rx in FORBIDDEN_STORED)


ABSOLUTE_TOKEN = r"(?:^|[\s\"'=(\[,])/(?!(?:bin/bash|usr/bin/env)\b)[A-Za-z][A-Za-z0-9_.-]*/"
# a date-time with a clock but without a zone label (the scheduler's local times): every shipped time must end in Z


LOCAL_TIME = r"\b\d{4}-\d\d-\d\dT\d\d:\d\d(?::\d\d(?:\.\d+)?)?(?![\d:.]|Z)"


_FORBIDDEN_RX = [re.compile(rx) for rx in FORBIDDEN]
# The one sanctioned use of a model name: the coordinator-requested credit of the independent review, exact text only.


REVIEWER_CREDIT = decode("{~edualC~} {~supO~} 5.5, fresh context, separate account, single-model review")


def privacy_hits(text):
    text = text.replace(REVIEWER_CREDIT, "<reviewer credit>")
    hits = [m.group(0) for c in _FORBIDDEN_RX for m in c.finditer(text)]
    hits += [m.group(0) for m in re.finditer(ABSOLUTE_TOKEN, text, re.M)]
    hits += [m.group(0) for m in re.finditer(LOCAL_TIME, text)]
    hits += [m.group(0) for m in re.finditer(NATIVE_TOKEN, text) if m.group(1) not in PUBLIC_NATIVE_CORES]
    return hits


def privacy_scan(files):
    texts = {}
    for k, b in files.items():
        if not k.startswith(PKG + "/") or k.endswith("/") or k == f"{PKG}/{MANIFEST}":
            continue
        texts[k] = (gzip.decompress(b) if k.endswith(".gz") else b).decode()
    hits = {k: privacy_hits(t)[:3] for k, t in texts.items()}
    hits = {k: v for k, v in hits.items() if v}
    check(not hits, f"privacy scan: {hits}")
    credited = sorted(k.split("/")[-1] for k, t in texts.items() if REVIEWER_CREDIT in t)
    return {"files_scanned": len(texts), "forbidden_patterns": len(FORBIDDEN),
            "rules": ("forbidden patterns (private paths, user, host, cluster, compute-node, account, partition and QOS "
                      "names, scheduler option assignments, provider and model names, thread id, the private producer "
                      "directory suffix, token, key, e-mail), absolute-path tokens, date-times without a UTC label, "
                      "other private native lanes; no file of the package is exempt, its own sources included"),
            "sanctioned_text": ("the exact reviewer credit sentence requested by the coordinator is the only allowed model "
                                "name; it is replaced before the scan, nothing else is"),
            "files_carrying_the_credit": credited, "hits": 0}


def provenance_checks(data):
    p = data["provenance"]
    times = []

    def walk(o, key=""):
        if isinstance(o, dict):
            for k, v in o.items():
                walk(v, k)
        elif isinstance(o, str) and re.fullmatch(r"\d{4}-\d\d-\d\dT[\d:]+(?:\.\d+)?(Z)?", o):
            times.append((key, o))
    walk(p["cluster_jobs_utc"])
    walk(p["timestamps_utc"])
    bad = [k for k, t in times if not t.endswith("Z")]
    check(times and not bad, f"provenance times without a UTC label: {bad}")
    cb = p["code_by_product"]
    fit = next(v for k, v in cb.items() if k.startswith("fit148"))
    spin = next(v for k, v in cb.items() if k.startswith("spin148"))
    check(fit == spin and p["private_code_pins"]["fitK.py"] == fit["fitK.py"] and
          p["private_code_pins"]["chainK.py"] == fit["chainK.py"], "per-product script digests")
    hexd = re.compile(r"[0-9a-f]{64}")
    pins = p["chain_inputs_by_file"]
    req = p["public_digest_pins_requested"]
    check(all(hexd.fullmatch(v["sha256"]) for v in pins.values()), "chain input pins")
    missing = [f for f in req["files"] if f not in pins]
    check(not missing, f"requested public pins missing: {missing}")
    check(pins["rows183-spinT.pkl"]["used_by"] == ["cfg148-spinT"], "rows183-spinT feeds the spin fit only")
    check(data["review"]["reviewer"] == REVIEWER_CREDIT, "reviewer credit")
    return {"timestamps_checked": len(times), "all_utc_labelled": True,
            "scripts_by_product": {"fit148 and spin148": fit},
            "requested_public_pins": {f: pins[f]["sha256"] for f in req["files"]},
            "chain_input_files_pinned": len(pins)}


def argument_list_controls(data, fit_primes):
    """The producer's failure mode itself: a cross-check called with its empty MUTATE slot left out. Every variant must
    stop with an error naming the reason; none may produce a comparison."""
    run = data["ledger"]["runs"]["def-p61-e1"]
    good = ["default", "", run["prime"], ",".join(run["eps"])]
    cases = {
        "MUTATE slot left out (the cluster job line)": (["default", "1210039931", "13,901"], "argument slots given"),
        "shifted into a fourth slot (MUTATE = a prime)": (["default", "1210039931", "13,901", "13,1234567,98765431,901"],
                                                          "is not a mutation"),
        "primes 13 and 901 (901 = 17 * 53)": (["default", "", "901", run["eps"][0]], "is not prime (901 = 17 * 53)"),
        "a 4-bit prime with eps = 13": (["default", "", "13", "13"], "too small"),
        "eps = 0 mod p": (["default", "", run["prime"], run["prime"]], "is 0 mod"),
        "a point without a pinned record": (["default", "", "1152921504606846883", "13"], "no pinned fresh-field record"),
    }
    out = {}
    for label, (argv, reason) in cases.items():
        try:
            xcheck(data, argv, fit_primes)
        except ReleaseError as e:
            check(reason in str(e), f"argument-list control '{label}' failed for another reason: {e}")
            out[label] = {"argv": argv, "fatal": True, "error": str(e)}
            continue
        raise ReleaseError(f"argument-list control '{label}' produced a comparison instead of an error")
    ok = xcheck(data, good, fit_primes)
    check(ok["passed"], "the correct argument list must pass")
    out["correct list"] = {"argv": good, "fatal": False, "cells_equal": f"{ok['equal']}/{ok['compared']}"}
    return out


def disclosure_i(data):
    xc = data["producer"]["xchecks"]
    bad = {k: xc[k] for k in ("x-order", "x-kalt-defaultplans")}
    for k, v in bad.items():
        check(v["mutate"] == "1210039931" and v["primes"] == ["13", "901"] and v["eps"] == ["13", "1234567", "98765431", "901"]
              and "not invertible" in (v["error"] or "") and v["compared"] == 0, f"{k}: recorded failure differs")
    for k in ("x-order-p62", "x-order-p31-local", "x-kalt-defaultplans-p62", "x-main", "x-alt", "x-kalt"):
        check(xc[k]["mutate"] == "" and xc[k]["error"] is None and xc[k]["equal"] == xc[k]["compared"] > 0, f"{k} record")
    for k, v in data["producer"]["negatives"].items():
        check(v["primes"] == ["1210039931"] and v["eps"] == ["13", "901"] and v["mutate"] != "1210039931",
              f"{k}: a negative control ran with a shifted argument list")
    check(not is_prime(901) and is_prime(13), "901 / 13")
    return {
        "what_failed": ("the cluster cross-checks s43 (k-alt rows and mids with the default new plans) and s44 (another "
                        "processing order of the mids)"),
        "cause": ("their job lines omit the empty MUTATE slot that every other cross-check call passes, so the check script "
                  "read MUTATE = '1210039931' (a no-op string), PRIMES = [13, 901] and its default eps list [13, 1234567, "
                  "98765431, 901]. At p = 13 the regulator eps = 13 is 0 mod p and an inverse fails ('base is not "
                  "invertible'); 901 = 17 * 53 is not prime. The script recorded the error and exited 0, and the job gated "
                  "only two other stages, so both stages were marked done while holding an error and no comparison. It "
                  "was not a two-thread transient (the handoff's wording is wrong)."),
        "recorded": {k: {kk: v[kk] for kk in ("mutate", "primes", "eps", "error", "compared")} for k, v in bad.items()},
        "not_rerun_on_the_cluster": True,
        "every_other_check_ran_with_its_intended_arguments": ("the main, alternate-plan and k-alt cross-checks (3 primes x 4 "
                                                              "eps), the known answers and all 16 negatives (prime "
                                                              "1210039931, eps 13 and 901, intended MUTATE) record their "
                                                              "intended lists (checked above)"),
        "substitute": ("the reviewer's fresh-field ledger (primes 2^61-1 and 1152921504606846883, eps 271828 and 314159265; "
                       "1368/1368 cells; both 247 orderings and the alternate plans), shipped as a pinned fixture and "
                       "re-checked here"),
        "what_the_substitute_replaces": ("the purpose of s43/s44: exact agreement of the complete class across a different "
                                         "247 ordering (k-alt) and across different plans, at primes outside the fit"),
        "what_it_does_not_replace": ("the two specific configurations: the mixed one (k-alt rows and mids with the default "
                                     "new plans) and the other processing order of the mids. The reviewer's driver uses its "
                                     "own interleaved order, the k-alt runs use the k-alt plans and the alternate run the "
                                     "alternate plans. For those two configurations only the producer's local reruns exist: "
                                     "the other processing order at p = 4611686018427387761 and at p = 1210039931; the mixed "
                                     "k-alt/default-plans configuration only at p = 4611686018427387761 (one run, not two "
                                     "as the handoff says)"),
        "local_reruns": {k: f"{xc[k]['equal']}/{xc[k]['compared']} at p = {', '.join(xc[k]['primes'])}, eps {', '.join(xc[k]['eps'])}"
                         for k in ("x-order-p62", "x-order-p31-local", "x-kalt-defaultplans-p62")},
        "fix_in_this_package": ("release.py xcheck takes RUNSET MUTATE PRIMES EPS with all four slots required; a missing "
                                "slot, a MUTATE that is not a mutation, a composite or small prime, eps = 0 mod p or a point "
                                "without a pinned record stops with an error and exit status 1, and a result passes only if "
                                "every compared cell is equal (argument_list_controls)")}


def run(data, timings=None):
    t0 = time.perf_counter()

    def stage(name, fn, *a):
        t = time.perf_counter()
        r = fn(*a)
        if timings is not None:
            timings[name] = round(time.perf_counter() - t, 3)
        return r

    st, cross = stage("structure", structure, data)
    lit, u, u_unc, sun = stage("literal_basis", literal_basis, data, st, cross)
    masters, zeros = stage("masters", master_tables, data)
    closed = stage("closed_form", closed_form, masters, u, u_unc, sun, data["review"]["sunset_feynman"],
                   data["producer"]["closed_form_controls"])
    s95 = stage("s95_control", s95_control, data, masters, u, u_unc)
    recon, fit_primes = stage("reconstruction", reconstruction, data)
    lows = stage("lowest_orders", lowest_orders, data)
    ledger = stage("ledger", ledger_checks, data, fit_primes)
    args = stage("argument_list_controls", argument_list_controls, data, fit_primes)
    disc = disclosure_i(data)
    anchor = stage("share215_anchor", share215_anchor, data, u)
    ov = stage("overlaps", overlaps, data)
    con = Contractor(masters)
    phys, raw = stage("physics", physics, data, con)
    canc = cancellation(raw)
    mass = mass_control(raw)
    spin = stage("spin", spin_ledger, data, con, raw)
    neg = stage("negative_controls", negative_controls, data, masters, raw, u, u_unc)
    ext = stage("compare_external", compare_external, data, phys, raw, spin, recon, masters)
    cov = coverage(data, st)
    prov = provenance_checks(data)
    priv = stage("privacy", privacy_scan, data["files"])
    if timings is not None:
        timings["total"] = round(time.perf_counter() - t0, 3)
    return {
        "schema": "ttH-common247-native148-projections-v1",
        "scope": ("complete grouped parent-247 coefficient projected onto T1[7] and T1[8] (native 148, T1 sector 84) at "
                  "the archived 500 GeV event, both flavour sectors, through the finite order; per-row terms of ONE parent "
                  "row of the two-loop gg amplitude: NOT an amplitude, not a per-row sum (other parents also feed T1[7] and "
                  "T1[8]), one phase-space point, binary64 numerator inputs"),
        "conventions": {"observable": "bare unaveraged 2 Re sum_h B_h^dagger G M_h in GeV^-2, g_s = |g_Htt| = 1",
                        "scale": "m_t = mu = 173.3 GeV (decimal), archived 500 GeV event, crossed paper chart (m_t = 1)",
                        "measure_raw": "d^Dk/(i pi^{D/2}) per loop, D = 4 - 2 eps; native phase -i/[(16 pi^2)^2 m_t]",
                        "measure_exp": "whole Laurent series times e^{2 gamma_E eps}",
                        "flavours": "n_l^1 = D0937 + D0939 (per light flavour), n_l^0 = D0496",
                        "classes": "total = all weighted 247 words; induced = eight-line upper-row tails; direct = total - induced (exact)",
                        "directions": "X148 = T1[7]/eps^2 = (1+v34) W37, Y148 = T1[8]/eps^2 = 2 W37 - v34 W57",
                        "sunset": "s = (p1-pt)^2 = 1 + v34 = native t13 < 0: below threshold, real, no cut",
                        "spin_scheme": "D0496 numerators of the central values: linear spin fit L68 through D_s = 6, 8",
                        "sources": ("s4 = D0409-matched transport, s0 = independent boundary, bank = native planar bank "
                                    "(transport-route check with s0 lineage, NOT an independent master source)"),
                        "column": "16 = Born route A"},
        "structure": st, "literal_basis": lit, "closed_form_sunset": closed, "s95_control": s95,
        "masters": {"explicit_zeros": zeros}, "reconstruction": recon, "lowest_orders": lows,
        "fresh_field_ledger": ledger, "argument_list_controls": args, "disclosure_i_cluster_crosschecks": disc,
        "share215_anchor": anchor, "overlaps_with_released_fixtures": ov,
        "physics": phys, "class_split": canc, "mass_control": mass, "spin_orientation": spin,
        "negative_controls": neg, "comparisons": ext, "coverage": cov,
        "double_counting": double_counting(data), "provenance_checks": prov, "privacy": priv,
        "independent_review": {
            "credit": REVIEWER_CREDIT, "verdict": data["review"]["verdict"],
            "reach": ("own modular eliminator and driver on the stored plan IBP systems at two fresh primes and two "
                      "regulators (1368/1368 fit cells, both orderings, alternate plans), own IBP-identity check of "
                      "72,926 sampled rows of all 30 plans (0 failures), own Feynman-parameter sunset, own S95 anchor and "
                      "contraction; the 247-row inputs (source rows and MU definitions) are released upstream fixtures "
                      "and were not re-derived"),
            "not_verified_by_the_review": ("the per-parent share pole statements (the eps^-3 cancellation between the "
                                           "246 and 183 shares) at Laurent level; the review verified the complete class's "
                                           "lowest order and the ordering dependence of the shares"),
            "unanchored": data["review"]["unanchored"]},
        "orders": ("poles eps^-4..eps^-1 and the finite part are complete (T1 weights 0..4); eps^1 would need T1 weight 5, "
                   "which is not tabulated, so the finite order is the highest available"),
        "disclosures": {
            "cluster_crosschecks": disc["cause"],
            "spin_inputs": "the spin fit's source rows are total-only; no induced/direct split of spin or orientation",
            "numerator_bias": ("a common degree-0/1 bias of the binary64 numerator inputs is unbounded (the transport bound "
                               "covers the masters only)"),
            "scope": "one fixed event with binary64 inputs; exact in eps at fixed kinematics, not a function of kinematics",
            "anchors": ("no external anchor of the complete-class coefficient on T1[7], T1[8]; the part of the 246, 245 and "
                        "183 contributions that passes through the last four-line -> 148 step (212/180/150/149 -> 148) has "
                        "internal checks only (exact IBP identities, ordering independence, alternate plans, fresh fields)"),
            "reconstruction_margin": (f"log2(M / 2 H^2) = {recon['main']['log2_M_over_2H2_shipped']} bits (main), "
                                      f"{recon['spin']['log2_M_over_2H2_shipped']} bits (spin) for the shipped functions; "
                                      "held-out stability primes, four fresh primes per fit and the review's fresh-field "
                                      "cells all agree")},
        "not_established": [
            "nothing bounds a bias of the binary64 numerator inputs (common degree-0/1 or class-specific)",
            "the induced/direct split of the spin and orientation effects (spin inputs total-only)",
            "a helicity split (columns 0-15 not computed)",
            "eps^1 (needs T1 weight 5)",
            "a second kinematic point (one archived event only)",
            "an external anchor of the complete-class coefficient on T1[7], T1[8] (the closed form, the S95 anchor, the "
            "D0409 map, the bank and the sector247_feed 215 share fix masters, conventions and one share only)",
            "the per-parent share pole statements at Laurent level (not re-verified by the review)",
            "no amplitude and no per-row sum: other parents feed T1[7] and T1[8]",
        ],
    }


def dump(obj):
    return json.dumps(obj, indent=1, sort_keys=True) + "\n"


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if argv[:1] == ["xcheck"]:
        files = read_files()
        verify_manifest(files)
        data = parse(files)
        _, fit_primes = reconstruction(data)
        res = xcheck(data, argv[1:], fit_primes)
        print(json.dumps(res))
        return 0 if res["passed"] else 1
    ap = argparse.ArgumentParser(epilog="cross-check: release.py xcheck RUNSET MUTATE PRIMES EPS (all four slots required)")
    ap.add_argument("--output", type=Path, help="write projections.json here instead of comparing with the tracked one")
    ap.add_argument("--timings", action="store_true", help="print per-stage wall times to stderr")
    ap.add_argument("--manifest", action="store_true", help="rewrite MANIFEST.sha256 from the current files and exit")
    a = ap.parse_args(argv)
    t0 = time.perf_counter()
    files = read_files()
    if a.manifest:
        text = manifest_text(files)
        (HERE / MANIFEST).write_text(text)
        print(sha256_bytes(text.encode()))
        return 0
    man = None if a.output else verify_manifest(files)
    data = parse(files)
    timings = {}
    proj = run(data, timings)
    text = dump(proj)
    if a.output:
        a.output.write_text(text)
        print(f"wrote {a.output}")
    else:
        tracked = files[f"{PKG}/projections.json"].decode()
        check(text == tracked, "recomputed projections differ from the tracked projections.json")
        print(json.dumps({"replay": "PASS", "manifest_entries": man["entries"], "projections_identical": True,
                          "wall_seconds": round(time.perf_counter() - t0, 2)}))
    if a.timings:
        print(json.dumps(timings), file=sys.stderr)
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except ReleaseError as e:
        print(f"REPLAY FAILED: {e}", file=sys.stderr)
        sys.exit(1)
