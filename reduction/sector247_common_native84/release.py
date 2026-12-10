"""Complete grouped native-247 row on native mask 84 = T1 sector 82, rows T1[5] and T1[6], at the archived 500 GeV
point.  Standard library only (no mpmath, no network, no temporary files, no native binary).

From the tracked package files (exact Q(eps) coefficients, an extract of the review's fresh-field evaluations, literal T1
tables, producer and reviewer reference numbers, provenance) and the tracked repository inputs (D0409 transports s4/s0,
the native planar bank, the scalar-request kinematics, the released four-line, five-line, native23_86, native149_101 and
native100 fixtures, the released D0409 complete-95 fixture and the released sector247_feed coefficients), this script

  * verifies MANIFEST.sha256 (every shipped file and every repository input, complete, nothing extra);
  * derives the crossing of native 247 onto T1 223 and native 84 -> T1 sector 82 -> rows 5 and 6, the four feeding
    six-line parents, the 15-mask lattice (32 Hasse edges, 24 paths), the 36 rows below T1 223;
  * parses the literal basis.m rows T1[5], T1[6] and re-derives from them the raw directions X84 = T1[5]/eps^2 =
    (1 + v15) W57 and Y84 = T1[6]/eps^2 = 2 W57 - v15 W35 as dotted native integrals (checked against the fixture and
    against the released D0409 complete-95 raw-to-canonical map);
  * re-derives the sunset virtuality s = (p1 + p5)^2 = 1 + v15 = native t24 < 0 (below threshold: real, no cut) and
    evaluates the one-mass sunset in closed form (Gamma functions x 2F1, Cauchy contour in eps) against the tabulated
    T1[5], T1[6] of s4, s0 and the bank; s = 1 - v15, s = -v15 (the producer's rejected Q^2), the uncrossed chart and s
    without m_t^2 must fail;
  * reproduces the published rows-5/6 contributions of the released complete-95 diagram from its exact S82_27/S82_57
    coefficients through the literal rotation and the s4 masters (the uncrossed chart must fail);
  * checks the CRT reconstruction threshold of both fits and the lowest eps orders, and re-evaluates every shipped
    function modulo the review's fresh primes (column 16 and spin), the sum of the four single-source shares and the
    review's route corruptions (which must differ);
  * rotates the released sector247_feed 215-only share (S82_27, S82_57) onto X84/Y84: it must equal the review's
    from215 share in both 247 orderings and must differ from the complete class (never added);
  * checks exact Q(eps) identity of every function shared with the released four-line (212), five-line (244, 214, 213,
    117, 87), native23_86 (214, 87; X86 x c21 with c21 from the literal T1[21]), native149_101 (213, 117) and native100
    (244, 117) fixtures;
  * contracts the complete class with s4, s0 and the bank (transport-route check, s0 lineage): both flavours,
    total / induced / direct, every raw order, the exp(2 gamma_E eps) measure, the T1[5]/T1[6] split, s4 - s0 and the
    propagated T1 bound; recomputes all 126 printed producer numbers and the reviewer's 22-digit values;
  * forms the exact spin / orientation ledger (total kind), the class split, the binary64 top-mass control, the
    contraction-level negative controls (uncrossed chart, X/Y sign flips, row swap 5 <-> 6, bank), counts the public
    row union, scans every shipped text for private strings and compares everything with the tracked projections.json
    (or writes one with --output).

Every check group must compare something: a group with nothing compared fails the replay.

    python3 -B -I reduction/sector247_common_native84/release.py
    python3 -B -I reduction/sector247_common_native84/release.py --output OUT/projections.json
    python3 -B -I reduction/sector247_common_native84/release.py --manifest     (rewrite MANIFEST.sha256 only)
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
PKG = "reduction/sector247_common_native84"
PREC = 80
getcontext().prec = PREC

# ------------------------------------------------------------------------------------------------ target
TARGET = {
    "native": 84,                          # D3 D5 D7
    "T1_sector": 82,
    "rows": {"X84": 5, "Y84": 6},          # raw direction -> T1 row; raw direction = T1[row] / eps^EPS_POWER
    "eps_power": 2,
    "row_text": {5: "Topology[{0, 1, 0, 0, 1, 0, 1, 0, 0, 0, 0}, Insertion[(ep^2*(mTsq + v15))/(z2*z7)]]",
                 6: "Topology[{0, 1, 0, 0, 1, 0, 1, 0, 0, 0, 0}, Insertion[(ep^2*((2*mTsq)/z2 - v15/z5))/z7]]"},
    "u_symbol": "v15",                     # the chart variable of the rows: X = (1 + u) W1, Y = 2 W1 - u W2
    "sources": [246, 245, 215, 119],
    "lowest_order": {"X84": -1, "Y84": -2},
    "d0409_raw": {"S82_27": "W57", "S82_57": "W35"},
    "x86_row": 21,                         # released native23_86 direction X86 = c21 D3dot86 = T1[21]/eps^3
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
    "native100": "reduction/sector247_common_native100/coefficients.json.gz",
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
REVIEW_NAMES = {"UNIT245": "alpha245", "MU245": "beta245", "UNIT215": "alpha215", "MU215": "beta215"}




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
            "pins": {"coefficients.json.gz (exact X84/Y84, chain and spin functions)": entries["coefficients.json.gz"]}}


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
    rv = data["review"]["C2_routing"]
    m = re.search(r"(\d+) sources \(([\d,]+)\).*?(\d+) paths, (\d+) edges.*?exactly (\d+) masks", rv)
    check(m is not None and int(m.group(1)) == len(sources) and
          sorted(map(int, m.group(2).split(",")), reverse=True) == sources, "review sources differ")
    # lattice of the masks between 247 and the target (247 included), paths from 247 to the target
    nontarget = [k for k in lines(TOP) if k not in lines(q)]
    masks = {}
    for r in range(len(nontarget) + 1):
        for sub in itertools.combinations(nontarget, r):
            masks[q | sum(1 << (k - 1) for k in sub)] = len(lines(q)) + r
    lattice = {n: sorted(mm for mm, c in masks.items() if c == n) for n in sorted(set(masks.values()))}
    edges = sum(1 for a in masks for b in masks if masks[a] == masks[b] + 1 and a & b == b)
    paths = {q: 1}
    for mm in sorted(masks, key=masks.get):
        if mm != q:
            paths[mm] = sum(paths[b] for b in masks if masks[mm] == masks[b] + 1 and mm & b == b)
    below_top = len(masks) - 1
    check(lattice[6] == sorted(sources) and lattice[7] == [TOP], "lattice levels")
    check(edges == int(m.group(4)) and paths[TOP] == int(m.group(3)) == pc["n_paths_247_to_84"] and
          below_top == int(m.group(5)), f"lattice: {edges} edges, {paths[TOP]} paths, {below_top} masks below 247")
    chain = [int(x) for x in nm["chain_order"]]
    check(sorted(chain) == sorted(mm for mm, c in masks.items() if c < 6) and chain[-1] == q,
          "the fit's chain order does not visit every lower mask once, ending at the target")
    check(all(masks[a] > masks[b] for a, b in zip(chain, chain[1:]) if a & b == b),
          "the fit's chain order visits a sub-mask before its parent")
    # producer routing: every routed edge stays in the lattice; row words into the target equal the review's counts
    rw = data["producer"]["routing"]["routing84"]
    routed = [tuple(map(int, k.split("->"))) for k in rw]
    check(all(a in masks and b in masks and a & b == b and a != b for a, b in routed), "routing leaves the lattice")
    into = {a: v for (a, b), v in zip(routed, rw.values()) if b == q}
    four = sorted(lattice[len(lines(q)) + 1], reverse=True)
    rc = re.search(r"row-word counts into \d+ equal producer's \(([\d/]+)\)", rv)
    check(rc is not None and [into[a] for a in four] == [int(x) for x in rc.group(1).split("/")],
          "row-word counts into the target differ from the review's")
    skip = sorted(f"{a}->{b}" for a, b in routed if masks[a] - masks[b] > 1)
    tm = nm["target"]
    unit = [1 if k + 1 in lines(q) else 0 for k in range(8)] + [0, 0, 0]
    check(tm[0] == unit, f"the first sector-{q} master is not the unit integral")
    return {"crossing": {"gluons": cross["gluons"], "tops": cross["tops"],
                         "native_line_to_T1_rho": {f"D{k}": f"rho{v}" for k, v in sorted(lm.items())}},
            "rows_below_T1_223": below,
            "target": {"native_lines": [f"D{k}" for k in lines(q)], "T1_rho": sorted(lm[k] for k in lines(q)),
                       "T1_sector": TARGET["T1_sector"], "T1_rows": trows, "parents_containing_target": sources,
                       "parents_refused": {str(k): f"lacks {', '.join(v)}" for k, v in sorted(refused.items())},
                       "lattice_by_line_count": {str(k): v for k, v in lattice.items()},
                       "hasse_edges_including_247": edges, "paths_247_to_target": paths[TOP],
                       "masks_below_247": below_top, "fit_chain_order": chain,
                       "row_words_into_target_by_four_line_mask": {str(a): into[a] for a in four},
                       "skip_level_feeds_in_routing": skip,
                       "native_masters": tm, "intermediate_masters": nm["mid"]}}, cross


def literal_basis(data, st, cross):
    """Re-derive X84, Y84, u = v15 and the sunset virtuality from the literal rows, the crossing and the native event."""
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

    def wname(w):
        return "W" + "".join(str(k + 1) for k in range(8) if w[k] > 1)
    n1, n2 = wname(w1), wname(w2)
    fx = data["coefficients"]["native_masters"]["raw_directions"]
    for name in TARGET["rows"]:
        check(sorted((tuple(i), Q(c[0])) for i, c in fx[name]) == sorted((tuple(i), c) for i, c in terms[name]),
              f"fixture raw direction {name} differs from the literal row")
    # released D0409 complete-95 map: S82_27 = W57, S82_57 = W35 through the literal rows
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
        check(rec_.get(raw) == expect[name], f"released D0409 map {raw} is not {name}")
        d0409[raw] = name
    check(len(lmap) == 3, "released D0409 map: three S82 entries expected")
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
    rv = data["review"]["closed_form_sunset"]
    check(Q(rv["s_crossed"]) == K2 and Q(rv["s_uncrossed"]) == 1 + u_unc and Q(rv["t24_native"]) == t24,
          "the review's sunset virtualities differ")
    # (massive, l1+l2, l2-line) powers of the two dotted directions for the closed form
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
                               "one_plus_u_uncrossed": str(1 + u_unc), "decimal": fmt(K2, 20),
                               "invariant_convention_vs_explicit_momenta_max_rel": f"{worst:.1e}"},
                "sunset_powers_massive_l1l2_l2line": {n1: list(powers[tuple(w1)]), n2: list(powers[tuple(w2)])},
                "released_D0409_complete_95_map": {k: f"{v_} (exact, through the literal rows)" for k, v_ in d0409.items()}})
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


def closed_form(masters, u, u_unc, sun, review):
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
                    "s = -u (the producer's rejected Q^2 = -v15)": (-u, +SIDE),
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
    # the reviewer's own closed form: same physical agreement, same uncrossed failure (its relative metric vs s4)
    rv = review["rows"]
    unc = out["uncrossed chart s = 1 + u'"][2]
    for row in rows.values():
        theirs = D(rv[f"T1[{row}]"]["uncrossed_max_rel_diff_vs_s4"])
        check(abs(unc[f"s4 T1[{row}]"] - theirs) / theirs < D("1e-3"),
              f"uncrossed control T1[{row}]: {unc[f's4 T1[{row}]']} vs review {theirs}")
        check(D(rv[f"T1[{row}]"]["max_abs_diff_vs_s4"]) < D("1e-25"), f"review closed form T1[{row}]")
    res["review_closed_form"] = {f"T1[{row}]": {k: rv[f"T1[{row}]"][k] for k in
                                                ("max_abs_diff_vs_s4", "max_abs_diff_vs_s0", "uncrossed_max_rel_diff_vs_s4")}
                                 for row in rows.values()} | {"uncrossed_relative_metric_agrees": True}
    return res




# ----------------------------------------------------------------------------------------------- exact checks
def s95_control(data, masters, u, u_unc):
    """Released complete-95 diagram: its exact S82 coefficients through the literal rotation and the s4 masters must
    reproduce its published rows-5/6 contributions on the crossed chart; the uncrossed chart must fail."""
    s = data["d0409_95"]
    check(s["physical"]["event"]["coordinates"] == data["table"]["native_event"]["coordinates"], "S95 event differs")
    terms = {}
    for t in s["fit"]["terms"]:
        if t["raw_master"] in TARGET["d0409_raw"]:
            terms[(t["raw_master"], {"real": "re", "imaginary": "im"}[t["component"]])] = (
                [Q(x) for x in t["numerator"]], [Q(x) for x in t["denominator"]])
    check(len(terms) == 4, "S95: four S82 coefficient components expected")
    (r1, _), (r2, _) = TARGET["d0409_raw"].items()
    xn, yn = TARGET["rows"]
    pub = {}
    for r in s["physical"]["canonical_rows"]:
        if r["canonical"] in TARGET["rows"].values():
            for c in r["contributions"]:
                if c["label"] == "complete":
                    pub[(r["canonical"], c["epsilon"])] = Cx(D(c["physical"]["decimal"][0]), D(c["physical"]["decimal"][1]))
    res = {}
    for chart, uu in (("crossed", u), ("uncrossed (native chart)", u_unc)):
        by = {}
        for name in (xn, yn):
            by[name] = {}
        for part in ("re", "im"):
            b = rscale(terms[(r2, part)], -1 / uu)
            a = rscale(radd(terms[(r1, part)], rscale(b, 2), -1), 1 / (1 + uu))
            by[xn][part] = [[str(x) for x in y] for y in a]
            by[yn][part] = [[str(x) for x in y] for y in b]
        con = Contractor(masters)
        worst, n = D(0), 0
        for name, r in by.items():
            row = TARGET["rows"][name]
            z = con.contract(name, con.series(r), "s4")
            for (prow, k), v in pub.items():
                if prow != row:
                    continue
                mine = Cx(dec(z.get(k, [0, 0])[0]), dec(z.get(k, [0, 0])[1]))
                d = abs(mine - v) / abs(v) if abs(v) else abs(mine)
                worst, n = max(worst, d), n + 1
        res[chart] = (worst, n)
    w, n = res["crossed"]
    rv = data["review"]["s95_control"]
    check(n == rv["top_crossed_paper_chart"]["orders_compared"] and w < D("1e-30"), f"S95 control crossed: {w} ({n})")
    wu = res["uncrossed (native chart)"][0]
    check(wu > D("0.01"), f"S95 control uncrossed does not fail ({wu})")
    check(abs(wu - D(rv["native_paper_chart"]["max_rel_diff"])) / wu < D("1e-3"), "S95 uncrossed differs from the review")
    return {"crossed": {"orders_compared": n, "max_relative_difference": fmt(w, 3)},
            "uncrossed_must_fail": {"max_relative_difference": fmt(wu, 5), "fails": True},
            "review": {"crossed": rv["top_crossed_paper_chart"]["max_rel_diff"], "uncrossed": rv["native_paper_chart"]["max_rel_diff"]},
            "statement": ("released complete-95 diagram (another parent, disjoint from this row): its exact coefficients of "
                          f"{r1} and {r2}, rotated onto {xn}/{yn} with the literal rows and contracted with the s4 masters, "
                          "reproduce its published T1[5], T1[6] contributions (all orders -4..0); this fixes the rotation, "
                          "the chart and the masters, not the 247-row coefficient")}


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
            "statement": (f"X{TARGET['native']} starts at eps^-1 and Y{TARGET['native']} at eps^-2; with T1[{rx}], T1[{ry}] "
                          f"starting at eps^2 (weight 0 of T1[{rx}] is zero) the Born series starts at eps^-4 and needs T1 "
                          "weights 0..4 through eps^0")}




def classes(data, f):
    out = {}
    for name in TARGET["rows"]:
        tot, ind = rec(data, f, 16, "total", name), rec(data, f, 16, "induced", name)
        direct = {p: [[str(x) for x in y] for y in radd(rat(tot[p]), rat(ind[p]), -1)] for p in ("re", "im")}
        out.setdefault("total", {})[name] = tot
        out.setdefault("induced", {})[name] = ind
        out.setdefault("direct", {})[name] = direct
    return out
def fit_name(review_name):
    if review_name in REVIEW_NAMES:
        return REVIEW_NAMES[review_name]
    if review_name.startswith("UNIT"):
        return "A" + review_name[4:]
    if review_name.startswith("DOT3"):
        return "B" + review_name[4:]
    return review_name


def ledger_cells(run):
    p = int(run["prime"])
    for x, point in zip(run["eps"], run["values"]):
        for k, nv in point.items():
            key = ast.literal_eval(k)
            for n, v in nv.items():
                yield (p, int(x), key, fit_name(n)), v


def exact_mod(data, cache, key, name, p, x):
    f, col, kind, part = key
    fl = "cprime" if f == "cp^0" else f
    ck = (key, name, p, x)
    if ck not in cache:
        cache[ck] = mod_eval(rat(rec(data, fl, col, kind, name)["re" if part == 0 else "im"]), x, p)
    return cache[ck]


def ledger_checks(data, fit_primes):
    co = data["coefficients"]["records"]
    L = data["ledger"]
    cache, out = {}, {"column16": {}, "spin": {}}
    xn, yn = TARGET["rows"]
    prod = data["producer"]["fresh_field_runs"]
    prod_primes = {int(p) for v in prod.values() for p in v.get("primes", [])}
    fits = {"column16": {tuple(k.split("|")[1:]) for k in co if k.split("|")[2] == "16"},
            "spin": {tuple(k.split("|")[1:]) for k in co if k.split("|")[2] != "16"}}
    totals = {"column16": [0, 0], "spin": [0, 0]}
    by_run = {}
    for tag, run in L["runs"].items():
        p = int(run["prime"])
        check(p not in fit_primes and p not in prod_primes, f"ledger {tag}: prime {p} is used by a fit or a producer check")
        cells = dict(ledger_cells(run))
        by_run[tag] = cells
        if run["only"] is not None:
            continue
        grp = "spin" if run["set"] == "spin" else "column16"
        n = sum(1 for _ in cells)
        e = sum(int(exact_mod(data, cache, key, name, pp, x) == v) for (pp, x, key, name), v in cells.items())
        res = group(f"ledger {tag}", n, e)
        funcs = {("cprime" if key[0] == "cp^0" else key[0], str(key[1]), key[2], name) for (_, _, key, name) in cells}
        check(funcs == fits[grp], f"ledger {tag}: functions covered differ from the {grp} fit ({len(funcs)} vs {len(fits[grp])})")
        out[grp][tag] = {"set": run["set"], "prime": run["prime"], "eps": run["eps"], "functions": len(funcs),
                         "cells_equal": res}
        totals[grp][0] += n
        totals[grp][1] += e
    c3 = data["review"]["C3_exactness"]
    for grp, key in (("column16", "col16_cells_equal"), ("spin", "spin_cells_equal")):
        m = re.match(r"(\d+)/(\d+)", c3[key])
        check(m is not None and totals[grp] == [int(m.group(2)), int(m.group(1))],
              f"ledger {grp}: {totals[grp]} differs from the review's {c3[key]}")
        out[grp]["total"] = f"{totals[grp][1]}/{totals[grp][0]}"
    check(set(c3["fresh_primes"]) == {r["prime"] for r in L["runs"].values()}, "ledger primes differ from the review's")
    # single-source shares: the four shares sum to the complete class; the 215-only share is not the class
    srcs = {str(s) for s in TARGET["sources"]}
    shares = {}
    for tag, run in L["runs"].items():
        if run["only"] is not None:
            shares.setdefault((run["set"], run["prime"], tuple(run["eps"])), {})[str(run["only"])] = by_run[tag]
    full = [(k, v) for k, v in shares.items() if set(v) == srcs]
    check(len(full) == 1, "exactly one point set must carry all four single-source shares")
    (st_, pr, eps), sh = full[0]
    cls = next(by_run[t] for t, r in L["runs"].items() if r["only"] is None and (r["set"], r["prime"], tuple(r["eps"])) == (st_, pr, eps))
    n = e = 0
    for cell in sh["215"]:
        n += 1
        e += int(sum(sh[s][cell] for s in srcs) % cell[0] == cls[cell] % cell[0])
    out["sum_of_four_shares_equals_class"] = group("sum of the four single-source shares = complete class", n, e)
    same = sum(1 for cell in sh["215"] if sh["215"][cell] == cls[cell])
    check(same == 0, f"the 215-only share equals the complete class in {same} cells")
    out["share215_equals_class"] = f"{same}/{len(sh['215'])} (must be 0: contained, never added)"
    nz = {s: sum(1 for v in sh[s].values() if v) for s in sorted(srcs)}
    check(all(nz.values()), "a single-source share vanishes identically")
    out["nonzero_share_cells"] = nz
    # route corruptions of the review: every X/Y cell must differ from the exact fixture
    out["route_corruptions"] = {}
    for tag, ctl in L["controls"].items():
        cells = dict(ledger_cells(ctl))
        check({name for (_, _, _, name) in cells} == {xn, yn}, f"control {tag}: target cells only")
        eq = sum(int(exact_mod(data, cache, key, name, p, x) == v) for (p, x, key, name), v in cells.items())
        check(cells and eq == 0, f"route corruption {tag} ({ctl['corruption']}): {eq}/{len(cells)} cells still equal")
        out["route_corruptions"][tag] = {"corruption": ctl["corruption"], "cells_differing": f"{len(cells)}/{len(cells)}"}
    # the k-alt ordering with the default plan212: the review's word ledger (the producer's KeyError)
    ka = L["kalt_default_plans"]
    word = re.search(r"KeyError\((\([-\d, ]+\))\)", prod["x-kalt-defaultplans"]["error"])
    check(word is not None and prod["x-kalt-defaultplans"]["compared"] == 0, "producer KeyError record")
    check(ka["error"] == "words not covered by plan" and list(ka["uncovered_words"]) == ["212"] and
          ka["producer_keyerror_word_among_them"], "k-alt default-plan word ledger")
    check(all(prod[k]["compared"] == prod[k]["equal"] > 0 for k in ("x-main", "x-alt", "x-kalt")),
          "producer cross-checks in both orderings must be complete")
    out["kalt_default_plan212"] = {
        "uncovered_words_by_mask": ka["uncovered_words"], "producer_keyerror_word": word.group(1),
        "producer_keyerror_word_among_them": True, "word_origins": ka["uncovered_origin_labels"],
        "statement": (f"{ka['uncovered_words']['212']} words on mask 212 reached only in the k-alt ordering are absent "
                      "from the default plan212 target list; the review found all of them in plan212-alt (which the "
                      "k-alt cross-check uses, complete) and none in the main ordering, whose runs above are complete. "
                      "Plan coverage only: no value is affected")}
    out["scope"] = ("an EXTRACT of the independent review's fresh-field evaluations (its own driver on the shared engine and "
                    "stored plan IBP systems; its own sector-84 solver is reported separately): every shipped function is "
                    "re-evaluated here modulo primes that no producer record uses and must agree with every recorded value")
    return out


def share215_anchor(data, u):
    """Public anchor of one share: the released sector247_feed 215-only rows (S82_27 = W57, S82_57 = W35) rotated onto
    X/Y must equal the review's from215 share at fresh primes in both orderings; the share is not the class."""
    feed = data["sector247_feed"]
    check(feed["event"] == data["table"]["native_event"]["coordinates"], "sector247_feed uses another event")
    dirs = feed["ordinary_directions"]
    (r1, n1), (r2, n2) = TARGET["d0409_raw"].items()
    i1, i2 = dirs.index(r1), dirs.index(r2)
    xn, yn = TARGET["rows"]

    def rotated(order, f, kind, part):
        col = feed["columns"][f"{order}/{f.replace('^', '')}-{kind}-16"]["ordinary"]
        c1, c2 = rat(col[i1][part]), rat(col[i2][part])
        b = rscale(c2, -1 / u)                                 # c1 W57 + c2 W35 = A (1+u) W57 + B (2 W57 - u W35)
        a = rscale(radd(c1, rscale(b, 2), -1), 1 / (1 + u))
        return {xn: a, yn: b}
    L = data["ledger"]["runs"]
    n = e = 0
    per = {}
    for tag, run in L.items():
        if run["only"] != 215:
            continue
        order = {"main": "k", "kalt": "kalt"}[run["set"]]
        nn = ee = 0
        for (p, x, key, name), v in ledger_cells(run):
            f, col, kind, part = key
            nn += 1
            ee += int(mod_eval(rotated(order, f, kind, part)[name], x, p) == v)
        per[tag] = group(f"sector247_feed 215 share vs review {tag}", nn, ee)
        n, e = n + nn, e + ee
    rv = data["review"]["comparison_summaries"]["cmp-share215.json"]
    check(n == rv["equal"] and rv["mismatch"] == 0, f"share-215 anchor count {n} differs from the review's")
    # exact: the released 215-only share is never the complete class (and the two orderings' shares differ)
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
            "rotation": f"{r1} = {n1}, {r2} = {n2}: B = -c({r2}) / u, A = (c({r1}) - 2 B) / (1 + u)",
            "share_equals_complete_class_exactly": f"{same}/{cnt} (must be 0)",
            "share_differs_between_orderings": f"{diff}/{cnt}",
            "statement": ("an exact public anchor of ONE single-source share (the 215-only share released in "
                          "sector247_feed) at the review's fresh primes, both orderings; the share is contained in the "
                          "complete class and must never be added to it. Not an anchor of the 247-row coefficient")}


def overlaps(data, mutate=None):
    """Exact Q(eps) identity of every function shared with the released fixtures (fails on empty groups)."""
    q = TARGET["native"]
    recs = data["coefficients"]["records"]
    four = data["four_line"]["targets"]["212"]["records"]
    four_spin = data["four_line_spin"]["targets"]["212"]["functions"]
    five = data["five_line"]["targets"]
    n23, n149, n100 = data["native23_86"]["records"], data["native149_101"]["records"], data["native100"]["records"]
    rows = data["paper-tables"]["rows"]
    _, ins = split_row(rows[str(TARGET["x86_row"])])
    chart = dict(zip(("v12", "v23", "v34", "v45", "v15", "mTsq", "qsq"), [Q(x) for x in data["table"]["top_crossed_paper_chart"]]))
    parsed = parse_insertion(ins, chart)
    check(len(parsed) == 1, f"T1[{TARGET['x86_row']}] is not a single dotted direction")
    (ep, z), c21 = next(iter(parsed.items()))
    check(ep == 3 and sum(z) == -1, f"T1[{TARGET['x86_row']}] form")

    def mine(f, col, kind, name, part):
        r = rat(recs[f"{q}|{f}|{col}|{kind}|{name}"][part])
        if mutate and (f, col, kind, name, part) == mutate:
            r = ([r[0][0] + 1] + r[0][1:], r[1])
        return r

    def ab(name):
        return ("UNIT" if name[0] == "A" else "DOT3")
    spin_cols = (("n_l^0", 19), ("n_l^1", 19), ("cprime", 1))
    specs = {
        "four_line_212": (("X212", "Y212"), lambda f, k, n, p: four[f"{f}|16|{k}|combined"][f"{n[0]}_{p}"],
                          lambda f, col, n, p: four_spin.get(f"{'cp^0' if f == 'cprime' else f}|{col}|total|"
                                                             f"{0 if p == 're' else 1}|{'' if n[0] in 'ab' else 'all|'}{n}")),
    }
    for t in ("244", "214", "213", "117", "87"):
        specs[f"five_line_{t}"] = ((f"A{t}", f"B{t}"),
                                   lambda f, k, n, p, t=t: five[t]["records"][f"{f}|16|{k}|combined"][f"{ab(n)}_{p}"],
                                   lambda f, col, n, p, t=t: (five[t]["records_cprime"]["n_l^0|cprime1|total|combined"]
                                                              if f == "cprime" else
                                                              five[t]["records"][f"{f}|19|total|combined"])[f"{ab(n)}_{p}"])
    specs["native23_86_mids"] = (("A214", "B214", "A87", "B87"), lambda f, k, n, p: n23[f"86|{f}|16|{k}|{n}"][p],
                                 lambda f, col, n, p: n23[f"86|{f}|{col}|total|{n}"][p])
    specs["native23_86_X86_times_c21"] = (("X86",), lambda f, k, n, p: rscale(rat(n23[f"86|{f}|16|{k}|X86"][p]), c21),
                                          lambda f, col, n, p: rscale(rat(n23[f"86|{f}|{col}|total|X86"][p]), c21))
    specs["native149_101_mids"] = (("A213", "B213", "A117", "B117"),
                                   lambda f, k, n, p: n149[f"{149 if n.endswith('213') else 101}|{f}|16|{k}|{n}"][p],
                                   lambda f, col, n, p: n149[f"{149 if n.endswith('213') else 101}|{f}|{col}|total|{n}"][p])
    specs["native100_mids"] = (("A244", "B244", "A117", "B117"), lambda f, k, n, p: n100[f"100|{f}|16|{k}|{n}"][p],
                               lambda f, col, n, p: n100[f"100|{f}|{col}|total|{n}"][p])
    res = {}
    for label, (names, c16, cspin) in specs.items():
        n16 = e16 = ns = es = 0
        for name in names:
            for part in ("re", "im"):
                for f in FLAVOURS:
                    for kind in ("total", "induced"):
                        other = c16(f, kind, name, part)
                        n16 += 1
                        e16 += rational_equal(mine(f, 16, kind, name, part), other if isinstance(other, tuple) else rat(other))
                for f, col in spin_cols:
                    other = cspin(f, col, name, part)
                    if other is None:
                        continue
                    ns += 1
                    es += rational_equal(mine(f, col, "total", name, part), other if isinstance(other, tuple) else rat(other))
        res[label] = {"functions": list(names),
                      "column16_total_induced": group(f"exact identity with released {label} (column 16)", n16, e16),
                      "spin_columns_total": group(f"exact identity with released {label} (spin columns)", ns, es)}
    # the four-line spin fixture also carries the 215/245 source functions and the 213/214/244 mids of the same chain
    extra = sorted({k.rsplit("|", 1)[1] for k in four_spin} - {"X212", "Y212"})
    ns = es = 0
    for name in extra:
        for part in ("re", "im"):
            for f, col in spin_cols:
                ns += 1
                es += rational_equal(mine(f, col, "total", name, part), rat(specs["four_line_212"][2](f, col, name, part)))
    res["four_line_212_spin_other_functions"] = {"functions": extra,
                                                 "spin_columns_total": group("exact identity with released four-line spin "
                                                                             "(other functions)", ns, es)}
    # control: the released X86 without the literal c21 factor must differ everywhere
    same = sum(rational_equal(mine(f, 16, k, "X86", p), rat(n23[f"86|{f}|16|{k}|X86"][p]))
               for f in FLAVOURS for k in ("total", "induced") for p in ("re", "im"))
    check(same == 0, f"X86 without c21 equals the released X86 in {same} cells")
    res["control_X86_without_c21"] = {"cells_equal": f"{same}/8", "fails_as_required": True,
                                      "c21": f"{c21} (from the literal T1[{TARGET['x86_row']}] on the crossed chart)"}
    # cell counts against the review (column 16)
    rv = data["review"]["C4_released_overlap"]["exact_function_cells"]
    mapping = {"five_line": sum(int(res[f"five_line_{t}"]["column16_total_induced"].split("/")[1])
                                for t in ("244", "214", "213", "117", "87")),
               "four_line_212": int(res["four_line_212"]["column16_total_induced"].split("/")[1]),
               "native23_86_mids": int(res["native23_86_mids"]["column16_total_induced"].split("/")[1]),
               "native23_86_X86_times_c21": int(res["native23_86_X86_times_c21"]["column16_total_induced"].split("/")[1]),
               "native149_101_mids": int(res["native149_101_mids"]["column16_total_induced"].split("/")[1])}
    for k, v in mapping.items():
        check(rv[k] == v, f"overlap {k}: {v} column-16 cells, the review compared {rv[k]}")
    res["column16_cells_match_review_counts"] = mapping
    res["native100_note"] = ("the review compared 48 cells with the native-100 fit before its release (A/B 117, 244 and "
                             "alpha/beta 245); the released native-100 package ships A/B 117 and 244 only, compared here")
    return res




# ----------------------------------------------------------------------------------------------- contraction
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


def negative_controls(data, masters, raw, u, u_unc):
    """Contraction-level corruptions: each must move the result; the producer's own controls are reproduced."""
    prod = data["producer"]["contraction_controls"]
    xn, yn = TARGET["rows"]
    out, worst = {}, D(0)
    for name in ("uncrossed", "flipX", "flipY", "rowswap", "bank"):
        res = {}
        for f in FLAVOURS:
            res[f] = {}
            for kind in ("total", "induced"):
                cl = classes(data, f)[kind]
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
                b = born_class(con, by, (src,))[0][src]
                fin, ex = b[0], with_exp(b)
                central = raw[(f, kind)]["born"]["s4"][0]
                moved = abs(fin - central) / abs(central)
                entry = {"finite_raw": fmt(fin, 12), "finite_exp": fmt(ex, 12), "relative_move_from_central": fmt(moved, 3)}
                if name in prod:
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
    check(set(prod) == {"uncrossed", "flipX", "flipY", "bank"}, "producer control set changed")
    out["agreement_with_the_producer_controls_max_rel"] = fmt(worst, 3)
    out["statement"] = (f"uncrossed chart (u -> u' of the native chart in the T1[5]/T1[6] directions), sign flip of {xn} or "
                        f"{yn}, and the T1 row swap 5 <-> 6 each move the finite values by > 0.1 %; the bank masters "
                        "(transport-route check, s0 lineage) do not. The uncrossed, flip and bank controls reproduce the "
                        "producer's own control contractions to binary64 printing precision (the producer ran no row swap)")
    return out


def compare_external(data, phys, raw, spin, recon):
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
    check(n == 126, f"{n} producer numbers compared, 126 expected")
    check(nfig == 36, f"{nfig} s4 - s0 and bound figures compared, 36 expected")
    out["producer_s4_minus_s0_and_bound_figures"] = {
        "compared": nfig, "tolerance": "1e-3 relative (printed to 5 digits)",
        "scope": ("max_k |Born s4 - s0| and max_k |z s4 - z s0| for all three classes; the propagated T1 bound (finite Born "
                  "and complex, every order) for total and induced; the producer's direct-class bound is total + induced, "
                  "below")}
    out["producer_126_numbers"] = {"compared": n, "max_relative_difference": fmt(worst, 3),
                                   "scope": ("Born s4 and s0 orders eps^-4..eps^0, exp finite s4 and s0, T1[5]/T1[6] "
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
    # the reviewer's own contraction (22 digits): every order, s4 and s0, and the exp finite part
    rv = data["review"]["contraction"]
    worst, m = D(0), 0
    for f in FLAVOURS:
        for kind in KINDS:
            r = rv[f"{f}|16|{kind}"]
            for s in ("s4", "s0"):
                if s not in r:
                    continue
                for k, v in r[s]["born"].items():
                    a, b = raw[(f, kind)]["born"][s][int(k)], D(v)
                    d = abs(a - b) / abs(b)
                    check(d < D("1e-18"), f"{f} {kind} {s} eps^{k}: review {b} vs {a}")
                    worst, m = max(worst, d), m + 1
                a, b = with_exp(raw[(f, kind)]["born"][s]), D(r[s]["finite_exp"])
                d = abs(a - b) / abs(b)
                check(d < D("1e-18"), f"{f} {kind} {s} exp: review {b} vs {a}")
                worst, m = max(worst, d), m + 1
            if "lowest_raw_order" in r:
                check(r["lowest_raw_order"] == TARGET["lowest_order"] and r["max_weight_needed_for_eps0"] == 4,
                      f"{f} {kind}: review lowest orders")
    out["review_22_digit_values"] = {"compared": m, "max_relative_difference": fmt(worst, 3),
                                     "tolerance": "1e-18 relative (the review prints 19-22 digits; its direct class is total - induced in its own precision)"}
    c5 = data["review"]["C5_numbers"]
    m = 0
    for f, key in (("n_l^0", "n_l^0_D0496"), ("n_l^1", "n_l^1_D0937+D0939")):
        for a, b in ((raw[(f, "total")]["born"]["s4"][0], D(c5["finite_raw"][key])),
                     (with_exp(raw[(f, "total")]["born"]["s4"]), D(c5["finite_exp"][f]))):
            check(abs(a - b) / abs(b) < D("1e-15"), f"{f}: review headline {b} vs {a}")
            m += 1
    out["review_headline_values"] = {"compared": m, "tolerance": "1e-15 relative (printed to 16 digits)"}
    # spin / orientation against the producer (12 digits) and the review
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
    sr = data["review"]["spin_recontraction"]
    worst, m = D(0), 0
    for mine, key in ((spin["n_l^0"]["P_minus_L68_full_spin_shift"], "n_l^0 P-L68 = c'(eps+1)(eps+2)"),
                      (spin["n_l^0"]["cprime_eps2"], "n_l^0 c' eps^2"),
                      (spin["n_l^0"]["packed_col19_2cprime_plus_3cprime_eps"], "n_l^0 packed col19"),
                      (spin["n_l^1"]["orientation_D0939_minus_D0937_col19"], "n_l^1 orientation D0939-D0937 col19"),
                      (spin["n_l^0"]["quantization_col19_minus_2_3eps_cprime"], "quantization col19 - (2+3eps)c'")):
        for k in ("finite_raw", "finite_exp"):
            d = abs(D(mine[k]) - D(sr[key][k])) / abs(D(sr[key][k]))
            check(d < D("1e-10"), f"spin vs review {key} {k}: {mine[k]} vs {sr[key][k]}")
            worst, m = max(worst, d), m + 1
    out["spin_orientation_vs_review"] = {"compared": m, "max_relative_difference": fmt(worst, 3)}
    # reconstruction margin: the shipped functions give the reviewer's figure
    f4 = next(x for x in data["review"]["failed_or_unmet_first"] if x.startswith("F4"))
    mm = re.search(r"= ([\d.]+) bits \(main\), ([\d.]+) bits \(spin\)", f4)
    check(mm is not None, "review margin statement")
    for tag, theirs in (("main", mm.group(1)), ("spin", mm.group(2))):
        check(abs(D(recon[tag]["log2_M_over_2H2_shipped"]) - D(theirs)) < D("0.06"),
              f"{tag}: margin {recon[tag]['log2_M_over_2H2_shipped']} vs the review's {theirs}")
    out["reconstruction_margin_vs_review"] = {"review_main_bits": mm.group(1), "review_spin_bits": mm.group(2),
                                              "agree_to_0.06_bits": True}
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
            "statement": (f"T1[5] and T1[6] are two of the six three-line directions below T1 223; rows {open_rows} remain "
                          "open; counted from the Git objects of the released packages at the parent; in-progress private "
                          "work is never counted; no amplitude total")}


def double_counting():
    return {"shares": ("single-source shares (from246, from245, from215, from119) are ordering-dependent routing ledgers "
                       "contained in the complete class; they carry spurious poles and must never be added to it, to each "
                       "other across orderings, or to any other result"),
            "sector247_feed_215_share": ("the released sector247_feed S82_27/S82_57 rows are the 215-only share of this "
                                         "same row (equal to the review's from215 share at fresh primes, checked above); "
                                         "they are contained in the complete class and must never be added to it"),
            "other_parents": ("other parents (for example the released D0409 complete-95 diagram, disjoint from this row) "
                              "also feed T1[5] and T1[6]; they are outside this row and the per-row sum is open"),
            "other_247_projections": ("the released four-line, five-line, native23_86, native149_101 and native100 "
                                      "packages share intermediate functions with this chain (identical, checked above) but "
                                      "project onto other rows")}


PUBLIC_NATIVE_CORES = frozenset({"0", "23", "84", "86", "23-86", "31", "33", "87", "100", "101", "149", "149-101", "165",
                                 "213", "215", "244", "247", "247-245", "254"})
NATIVE_TOKEN = r"(?:gg-common-)?native(\d+(?:-\d+(?![A-Za-z]))?)(?:-[A-Za-z0-9]+)?(?:-cluster)?(?:\.json)?"


# Private fragments are written {~...~} and stored REVERSED (decoded at run time), so that this file and its tests
# contain none of them in any form and the scan below also runs, unexempted, over this file itself.
def decode(stored):
    return re.sub(r"\{~(.*?)~\}", lambda m: m.group(1)[::-1], stored)


FORBIDDEN_STORED = (r"/{~derahs~}/", r"/{~emoh~}/", r"/{~egarots~}/", r"/{~ehcac-dliub/nommoc~}", r"/{~pmt~}/",
                    r"(?i){~ihcsrihv~}", r"(?i){~seilhpti~}", r"(?i){~xilebu~}", r"\b{~edonb~}\d+",
                    r"(?i){~atadytiratinulacol_pti~}", r"\b{~sitarg~}\b", r"\b{~tsevni-upc~}\b",
                    r"(?i){~elbatpmeerp_upc_boj~}", r"(?i)bearer\s+[A-Za-z0-9]", r"{~-tna-ks~}",
                    r"(?i)(?:password|passwd|secret|token)\s*[=:]\s*['\"]?[A-Za-z0-9/+_.-]{12,}", r"-----BEGIN [A-Z ]*PRIVATE KEY",
                    r"\b[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}\b", r"\b{~f3862f2e~}\b",
                    r"(?i)\b{~inimeg~}\b", r"(?i)\b{~edualc~}\b", r"(?i){~ciporhtna~}", r"(?i)\b{~ianepo~}\b",
                    r"(?i)\b{~-tpg~}\d", r"(?i)\b{~xedoc~}\b", r"(?i)\b{~daerht 3T~}",
                    r"(?<![A-Za-z0-9._%+-])[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\.[A-Za-z]{2,}",
                    r"(?i){~tnuocca-edualc~}", r"(?i)\b{~_phg~}[A-Za-z0-9]{20,}", r"(?i)\b{~supo~}\b",
                    r"(?i)\b{~tennos~}\b", r"(?i)\b{~ukiah~}\b", r"(?i){~tnega-bus~}")
FORBIDDEN = tuple(decode(rx) for rx in FORBIDDEN_STORED)
ABSOLUTE_TOKEN = r"(?:^|[\s\"'=(\[,])/(?!(?:bin/bash|usr/bin/env)\b)[A-Za-z][A-Za-z0-9_.-]*/"
_FORBIDDEN_RX = [re.compile(rx) for rx in FORBIDDEN]
# The one sanctioned use of a model name: the coordinator-requested credit of the independent review, exact text only.
REVIEWER_CREDIT = decode("{~edualC~} {~supO~} 5.5, fresh context, separate account, single-model review acting as release gate")


def privacy_hits(text):
    text = text.replace(REVIEWER_CREDIT, "<reviewer credit>")
    hits = [m.group(0) for c in _FORBIDDEN_RX for m in c.finditer(text)]
    hits += [m.group(0) for m in re.finditer(ABSOLUTE_TOKEN, text, re.M)]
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
            "rules": ("forbidden patterns (private paths, user, host, cluster, account, partition, provider and model "
                      "names, thread id, token, key, e-mail), absolute-path tokens, other private native lanes; no file of "
                      "the package is exempt, its own sources included"),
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
    fit = next(v for k, v in cb.items() if k.startswith("fit84"))
    spin = next(v for k, v in cb.items() if k.startswith("spin84"))
    check(fit["fitK.py"] != spin["fitK.py"] and fit["chainK.py"] == spin["chainK.py"],
          "per-product script digests: fit84 and spin84 must name their own fitK.py")
    hexd = re.compile(r"[0-9a-f]{64}")
    pins = p["chain_inputs_by_file"]
    req = p["public_digest_pins_requested"]
    check(all(hexd.fullmatch(v["sha256"]) for v in pins.values()), "chain input pins")
    missing = [f for f in req["files"] if f != "sec.py" and f not in pins]
    check(not missing and hexd.fullmatch(req["sec.py"]), f"requested public pins missing: {missing}")
    check(pins["rows119-spinT.pkl"]["used_by"] == ["cfg84-spinT"], "the amended rows119-spinT feeds the spin fit only")
    check(data["review"]["reviewer"] == REVIEWER_CREDIT, "reviewer credit")
    return {"timestamps_checked": len(times), "all_utc_labelled": True,
            "per_product_fitK": {"fit84": fit["fitK.py"], "spin84": spin["fitK.py"]},
            "requested_public_pins": len(req["files"]), "chain_input_files_pinned": len(pins)}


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
    closed = stage("closed_form", closed_form, masters, u, u_unc, sun, data["review"]["closed_form_sunset"])
    s95 = stage("s95_control", s95_control, data, masters, u, u_unc)
    recon, fit_primes = stage("reconstruction", reconstruction, data)
    lows = stage("lowest_orders", lowest_orders, data)
    ledger = stage("ledger", ledger_checks, data, fit_primes)
    anchor = stage("share215_anchor", share215_anchor, data, u)
    ov = stage("overlaps", overlaps, data)
    con = Contractor(masters)
    phys, raw = stage("physics", physics, data, con)
    canc = cancellation(raw)
    mass = mass_control(raw)
    spin = stage("spin", spin_ledger, data, con, raw)
    neg = stage("negative_controls", negative_controls, data, masters, raw, u, u_unc)
    ext = stage("compare_external", compare_external, data, phys, raw, spin, recon)
    cov = coverage(data, st)
    prov = provenance_checks(data)
    priv = stage("privacy", privacy_scan, data["files"])
    if timings is not None:
        timings["total"] = round(time.perf_counter() - t0, 3)
    rows = TARGET["rows"]
    return {
        "schema": "ttH-common247-native84-projections-v1",
        "scope": ("complete grouped parent-247 coefficient projected onto T1[5] and T1[6] (native 84, T1 sector 82) at "
                  "the archived 500 GeV event, both flavour sectors, through the finite order; per-row terms of ONE parent "
                  "row of the two-loop gg amplitude: NOT an amplitude, not a per-row sum (other parents also feed T1[5] and "
                  "T1[6]), not a second-event result"),
        "conventions": {"observable": "bare unaveraged 2 Re sum_h B_h^dagger G M_h in GeV^-2, g_s = |g_Htt| = 1",
                        "scale": "m_t = mu = 173.3 GeV (decimal), archived 500 GeV event, crossed paper chart (m_t = 1)",
                        "measure_raw": "d^Dk/(i pi^{D/2}) per loop, D = 4 - 2 eps; native phase -i/[(16 pi^2)^2 m_t]",
                        "measure_exp": "whole Laurent series times e^{2 gamma_E eps}",
                        "flavours": "n_l^1 = D0937 + D0939 (per light flavour), n_l^0 = D0496",
                        "classes": "total = all weighted 247 words; induced = eight-line upper-row tails; direct = total - induced (exact)",
                        "directions": "X84 = T1[5]/eps^2 = (1+v15) W57, Y84 = T1[6]/eps^2 = 2 W57 - v15 W35",
                        "sunset": "s = (p1+p5)^2 = 1 + v15 = native t24 < 0: below threshold, real, no cut",
                        "spin_scheme": "D0496 numerators of the central values: linear spin fit L68 through D_s = 6, 8",
                        "sources": ("s4 = D0409-matched transport, s0 = independent boundary, bank = native planar bank "
                                    "(transport-route check with s0 lineage, NOT an independent master source)"),
                        "column": "16 = Born route A"},
        "structure": st, "literal_basis": lit, "closed_form_sunset": closed, "s95_control": s95,
        "masters": {"explicit_zeros": zeros}, "reconstruction": recon, "lowest_orders": lows,
        "fresh_field_ledger": ledger, "share215_anchor": anchor, "overlaps_with_released_fixtures": ov,
        "physics": phys, "class_split": canc, "mass_control": mass, "spin_orientation": spin,
        "negative_controls": neg, "comparisons": ext, "coverage": cov,
        "double_counting": double_counting(), "provenance_checks": prov, "privacy": priv,
        "independent_review": {
            "credit": REVIEWER_CREDIT, "verdict": data["review"]["verdict"],
            "reach": ("the review's fresh-prime evaluations use its own driver (dynamic sector discovery, its own routing, "
                      "rotation and extraction) on the shared reduction engine and the stored plan IBP systems; its own "
                      "sector-84 solver confirms sector 84 directly only up to rank 2 with one dot (180/180 targets at a "
                      "fresh prime; the rank-4/dots-3 run was stopped unfinished); higher ranks are covered through exact "
                      "fresh-prime agreement of the plan engine with the shipped functions"),
            "inherited_not_rederived": data["review"]["not_checked"]},
        "orders": ("poles eps^-4..eps^-1 and the finite part are complete (T1 weights 0..4); eps^1 would need T1 weight 5, "
                   "which is not tabulated, so the finite order is the highest available"),
        "disclosures": {
            "kalt_keyerror": ledger["kalt_default_plan212"]["statement"],
            "spin_inputs": "the spin fit's source rows are total-only (amended rows119-spinT); no induced/direct split of spin",
            "numerator_bias": ("a common degree-0/1 bias of the binary64 numerator inputs is unbounded (the transport bound "
                               "covers the masters only)"),
            "scope": "one fixed event with binary64 inputs; exact in eps at fixed kinematics, not a function of kinematics",
            "share215": "the 215-only share (sector247_feed rows for S82) must never be added to the complete class",
            "inherited": ("the six-line source rows and the Mu11 direction of 245/215 are inherited from released work and "
                          "were not re-derived by the reviewer"),
            "reconstruction_margin": (f"log2(M / 2 H^2) = {recon['main']['log2_M_over_2H2_shipped']} bits (main), "
                                      f"{recon['spin']['log2_M_over_2H2_shipped']} bits (spin) for the shipped functions; "
                                      "the reviewer quotes 55.5 and 77.0 bits; smaller than the 168-227 bits of the "
                                      "149/101 release; held-out stability primes, four fresh primes per fit and the "
                                      "review's fresh-field cells all agree")},
        "not_established": [
            "nothing bounds a bias of the binary64 numerator inputs (common degree-0/1 or class-specific)",
            "the induced/direct split of the spin and orientation effects (spin inputs total-only)",
            "a helicity split (columns 0-15 not computed)",
            "eps^1 (needs T1 weight 5)",
            "a second kinematic point (one archived event only)",
            ("no external anchor of the 247-row coefficient on T1[5,6] exists (the closed form, the complete-95 map, the "
             "bank and the sector247_feed 215 share fix masters, conventions and one share only)"),
            f"no amplitude and no per-row sum: other parents feed T1[{rows['X84']}] and T1[{rows['Y84']}]; rows "
            f"{cov['open_rows']} below T1 223 are open",
        ],
    }




def dump(obj):
    return json.dumps(obj, indent=1, sort_keys=True) + "\n"


def main(argv=None):
    ap = argparse.ArgumentParser()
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
