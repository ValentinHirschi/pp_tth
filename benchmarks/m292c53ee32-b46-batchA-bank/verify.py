"""Offline verifier of the M292c53ee32 (b46) batch-A (public bank) Born-interference values (94 graphs in two cells; stdlib only).

    python3 -B -I verify.py            # all checks and negative controls; compares with results.json; exit code 0 = pass
    python3 -B -I verify.py --write    # regenerate results.json (release steward only)

Every graph is identified by (stable_id, cell); display names are not unique (7 also name an already complete graph in
another cell, 36 differ from the generator's internal name) and are never used as keys.

From the shipped exact numerators and the exact reduction cells (rules lane, literal M292 basis of charts m292_heavy and
m292_beam rotated onto T1 rows of the public master bank) it rebuilds every master coefficient C_r[o] in exact
Gaussian-rational arithmetic and compares it with the producer's 40-digit coefficients; it evaluates the roots at the public
bank chart, contracts with the PUBLIC master bank (benchmarks/oracle/native_planar/bank-archived.json.gz) at 110 digits and
recomputes S, every value (2 Im S and -2 Re S scaled; raw/exp x mu = m_t / mu^2 = 1 GeV^2; eps^-4..eps^0), every uncertainty
(master bound + rounding bound) and the complete / compatible-with-zero flags, which must agree with the producer's prints.
For the two exact zeros (D1649 and D1651 in gg-two_loop_born-0) it shows the cancellation exactly: nonzero numerators whose
reduction onto T1[4] sums to the zero rational function. It checks that the released values are the producer's unchanged,
compares the reviewer's own independent values, the identities, the display-name clashes and every per-graph label of the
independent review, then runs negative controls, each of which must make a stated check fail.

The master-row route is written 'T1[4] at bank' (label, ' at ', route) throughout this package.
"""
import argparse
import ast
import copy
import gzip
import hashlib
import json
import re
import sys
from decimal import Decimal as Dec, getcontext
from fractions import Fraction as Fr
from pathlib import Path

getcontext().prec = 110
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
CELLS = ["gg-two_loop_born-0", "qqbar-two_loop_born-0"]
CHARTS = ["m292_heavy", "m292_beam"]
KEYS = [
    ("25685d28425fcc0c3342871881a77c85", "gg-two_loop_born-0"),
    ("b8c436766b357b0a0719066bb91f328b", "gg-two_loop_born-0"),
    ("436f6ab752754ad20a7c6c7560b7639b", "gg-two_loop_born-0"),
    ("e7893be74f0935308341a08848e453d1", "gg-two_loop_born-0"),
    ("96b4faacf262bcc86f703d9a680bd9a5", "gg-two_loop_born-0"),
    ("bc55a1a8add1da666ad3077122c88f0b", "gg-two_loop_born-0"),
    ("a0849c5fc08a904ec2352f48e7cee81b", "gg-two_loop_born-0"),
    ("beba4d6f80895e3ca6cf4cb21a8930c1", "gg-two_loop_born-0"),
    ("0e9a987e7069806845047e85c835872d", "gg-two_loop_born-0"),
    ("176d9a421b223f6440c25022c82f5f9d", "gg-two_loop_born-0"),
    ("79f68d579f65cf54ede3d5074cc8fa0d", "gg-two_loop_born-0"),
    ("de35b51c58a3e320bfb2f22cff0ceb7d", "gg-two_loop_born-0"),
    ("8d001ab408bb8918a584c1b397486b7d", "gg-two_loop_born-0"),
    ("c1b7547d3ec0aa14cbd9ec042b0e3f2d", "gg-two_loop_born-0"),
    ("c9f1f2566a678144f9771604f1ce77dd", "gg-two_loop_born-0"),
    ("ce3820a8a14fb5d074b94285afa1b20d", "gg-two_loop_born-0"),
    ("a60689a32d69604e5e90ac431f88c86b", "gg-two_loop_born-0"),
    ("922b554f523c15ae183a93925e9cbfdb", "gg-two_loop_born-0"),
    ("6319cf7ad41815ba874289eaa9de2beb", "gg-two_loop_born-0"),
    ("fdf81570bb59c99a79f9cb0ad2a5415b", "gg-two_loop_born-0"),
    ("a4b875b9b28acbda23d28002b33496ff", "gg-two_loop_born-0"),
    ("49edafceb7a7f55a8216fa0f2df1fdcf", "gg-two_loop_born-0"),
    ("0afa07c534aea5b6158c5a2ebfdf0f0f", "gg-two_loop_born-0"),
    ("b02f41da39cbcf367398b80c170e14df", "gg-two_loop_born-0"),
    ("123a871026cd8256a813d3e0ef13c6bb", "gg-two_loop_born-0"),
    ("8be1f22efcfcbfc677398d2aefbe26c3", "gg-two_loop_born-0"),
    ("356b219bda51c8023c1881f6becb113b", "gg-two_loop_born-0"),
    ("854daf71b40294725dc381ddc35f1cc3", "gg-two_loop_born-0"),
    ("e9a6bfceefb2be280392184b05f9914b", "gg-two_loop_born-0"),
    ("26bddc16b30eba54bd8e9230e3718fab", "gg-two_loop_born-0"),
    ("c637baf1c28f3d365a98a7f6f579dad9", "gg-two_loop_born-0"),
    ("c81d521167b6904236497ddfba4418c5", "gg-two_loop_born-0"),
    ("6a5a5d6365192ede3f65e3ab6085fda5", "gg-two_loop_born-0"),
    ("73a370e71554a3383b4b497bbf3543f3", "gg-two_loop_born-0"),
    ("2c67a2af12656535378dc9bf326bcac2", "gg-two_loop_born-0"),
    ("6a61936370167ec1406d6870c88e9d1e", "gg-two_loop_born-0"),
    ("0a60794adc7726831ea161d932f4ae90", "gg-two_loop_born-0"),
    ("ec798e8c81166f5f9915af3886176464", "gg-two_loop_born-0"),
    ("bee20ab400eb679bd523a72ae0abd100", "gg-two_loop_born-0"),
    ("c023de9a24b6ff9da88c6dbe908318aa", "gg-two_loop_born-0"),
    ("0135b626090c2d791473aac0553ab0e6", "gg-two_loop_born-0"),
    ("39a9b8b3f0a9e8b5bdce6631967cb1d2", "gg-two_loop_born-0"),
    ("58cfb3b1694c31b7f3cc85c0385d6ff4", "gg-two_loop_born-0"),
    ("f762bc5072371a13de8451515a632a68", "gg-two_loop_born-0"),
    ("f9bba4915f5af2df0a8b6a080de8fdf4", "gg-two_loop_born-0"),
    ("0637f1643c96185161c1bc31a873497e", "gg-two_loop_born-0"),
    ("eb2a2da7e371c63f32f6f88b3704af9e", "gg-two_loop_born-0"),
    ("a9d1534c23950c5b188496d37d9d22b2", "gg-two_loop_born-0"),
    ("f1446a27e01d61adab6164a333dfe3ec", "gg-two_loop_born-0"),
    ("1d921f1e9e3d40b9bd05b859b3f777f0", "gg-two_loop_born-0"),
    ("590be7038fd7b2c12071c71c9c33bf48", "gg-two_loop_born-0"),
    ("c063788603d45f0de63c85fc7986191c", "gg-two_loop_born-0"),
    ("1c9eb51a012c969b875de5f0c020fc56", "gg-two_loop_born-0"),
    ("77acb7e5984fbe5bc31032c2d77798ca", "gg-two_loop_born-0"),
    ("348fc8565020f93ff54a8623dabc06ea", "gg-two_loop_born-0"),
    ("341bd69c30349cffdec9f1f79e81b67e", "gg-two_loop_born-0"),
    ("91d2c34171041adf7c68e83fb86ac832", "gg-two_loop_born-0"),
    ("f29c0a938ca4db1f45d95b4eaf39e186", "gg-two_loop_born-0"),
    ("0b135249ab39ec8aa3659bf27a8ee787", "gg-two_loop_born-0"),
    ("70ab0773bfa6749e67f1057df7765267", "gg-two_loop_born-0"),
    ("f045a1d594bf907439aeaa7562bf16b7", "qqbar-two_loop_born-0"),
    ("b8e99375519bd3ba3cc18973d993dc21", "qqbar-two_loop_born-0"),
    ("5e3ad84704d569fee716e8283608fd51", "qqbar-two_loop_born-0"),
    ("ecde2f175c03b41cc506a4e311bfcc7b", "qqbar-two_loop_born-0"),
    ("da64cb2983870ca7f69714e61dff0aa6", "qqbar-two_loop_born-0"),
    ("96648b9fdd07eded2af237e638f11520", "qqbar-two_loop_born-0"),
    ("8b522aa984916c9793c2e96393cd2ed2", "qqbar-two_loop_born-0"),
    ("3122da10418757cd435f14845c4af5ac", "qqbar-two_loop_born-0"),
    ("c8c842a0db3099830fdd6e799c195cd8", "qqbar-two_loop_born-0"),
    ("b4dd3ac9e27368954fab471e8af5a142", "qqbar-two_loop_born-0"),
    ("7e8ba7f02370729d0d371e4ddcddbcb2", "qqbar-two_loop_born-0"),
    ("b441106da67812bfb1332c97dea13ae4", "qqbar-two_loop_born-0"),
    ("3cc32dbe990666ee043aa66f47b4eba3", "qqbar-two_loop_born-0"),
    ("ed4cce8abbcb61c2a113197c3eb285bf", "qqbar-two_loop_born-0"),
    ("e2f0cf2ba8bbcdfc05fccf67a189a5a1", "qqbar-two_loop_born-0"),
    ("fb6f452e31184380a72d55fc3b5e212d", "qqbar-two_loop_born-0"),
    ("bb1078d5761cc5d8f847f37b96fbdb75", "qqbar-two_loop_born-0"),
    ("0b773f7c1be1a52c0ef4d2d7eb187241", "qqbar-two_loop_born-0"),
    ("295d294a3706316d0e7a6ff9fdb27eb0", "qqbar-two_loop_born-0"),
    ("5780e71ad5ecc9ef13386357fc53656e", "qqbar-two_loop_born-0"),
    ("84f467a1f5d5f7ff85c30842319756c2", "qqbar-two_loop_born-0"),
    ("5007df9aaa6a6bb103987dbcf1806380", "qqbar-two_loop_born-0"),
    ("c41b77ba9b859b4de5ab81822f32a7bc", "qqbar-two_loop_born-0"),
    ("36f1ace6717b7fff2ed628fc134a025a", "qqbar-two_loop_born-0"),
    ("76ae41ce0280700f83ac30b9488de1be", "qqbar-two_loop_born-0"),
    ("8d6b2ebc862a5621095aebb2a629158c", "qqbar-two_loop_born-0"),
    ("929635f35ba0665dd667e7adb71fe07c", "qqbar-two_loop_born-0"),
    ("9f56aad182bf5eb5bcb61bf8faa90f10", "qqbar-two_loop_born-0"),
    ("d02681b29dec9a9cdbd2f10a92558a5f", "qqbar-two_loop_born-0"),
    ("65d50a704b934126f3c88ddfcfbf0df9", "qqbar-two_loop_born-0"),
    ("089a394d0c69eccf28371a03d91889e2", "qqbar-two_loop_born-0"),
    ("2418012aa0f351e7fa6e9c2e86bc74e6", "qqbar-two_loop_born-0"),
    ("fa1bf749f58603dfcbfba04abed2ce5e", "qqbar-two_loop_born-0"),
    ("9fe19e2a0b1e72d7e51bb4657475b712", "qqbar-two_loop_born-0"),
]
GRAPHS = ["%s|%s" % k for k in KEYS]
ZEROS = {"D1649": "348fc8565020f93ff54a8623dabc06ea|gg-two_loop_born-0", "D1651": "341bd69c30349cffdec9f1f79e81b67e|gg-two_loop_born-0"}
ZERO_ROW = (25, "T1[4]")
ZERO_EPS = [Fr(1, 7), Fr(3, 11), Fr(5, 13), Fr(2, 17), Fr(7, 19), Fr(11, 23)]
ORD = [-4, -3, -2, -1, 0]
VARIANTS = ["raw|mu=m_t", "exp|mu=m_t", "raw|mu^2=1GeV^2", "exp|mu^2=1GeV^2"]
MT_FR = Fr(3048725841497293, 2 ** 44)  # binary64(173.3)
PREC_BITS = 512
SEP = " at "
PRODUCER_SHA = "3daf6899fd59de0547cbbea28044e4090fab1d780d442e7a2fd67f5c99efd8eb"
REVIEW_SHA = "d2e425dc8b1b26bd72fba9d8464c75627e60d8a7da0e33463c83cb27a7733119"
PREREG_SHA = "e6d3efa900eb925afe32b087d636132e74d4d0f3c74a5c246f4b13394f245b48"
PRODUCER_PREREG_SHA = "7e7abf89d99c24417297030ae06cf5bfbba6a8bcae19475fb25f6fc31789139a"
BANK = "benchmarks/oracle/native_planar/bank-archived.json.gz"
BANK_SHA = "cfc2e965acc9192d443ccd86aec32c2522d52bee1206189f636139ee4260afdc"
CONV = "benchmarks/t1-family-born-values/fixtures/conventions.json"
BARE_LABEL = "bare Feynman-gauge single graph (not gauge invariant)"
ZERO_LABEL = "exactly zero at the archived event: the reduction coefficients onto T1[4] at bank cancel identically"
CAL = {"D0128": "fe791035d566558a938cec76eeb61b07", "D0373": "f7e8afd040e723c079a0051e1c0e774d", "D0911": "d0fcf97adaefd300d477b1592f3c11d1"}
MOVES = {"release": "not_started -> complete", "release-with-label": "not_started -> complete (release with label)"}
README_STATEMENTS = [
    "GAUGE-DEPENDENT SUBSET",
    "92 release, 2 release-with-label, 0 withhold",
    "(stable_id, cell)",
    "archived 500 GeV",
    "1 TeV",
    "D1649 [gg-two_loop_born-0]",
    "D1651 [gg-two_loop_born-0]",
    "T1[4] at bank",
    "exactly zero",
    "not_started -> complete",
    "not_started -> complete (release with label)",
    "7 of the 94",
    "36",
    "5.749e-18",
    "python3 -B -I verify.py",
    "4 significant digits",
    "worker_directory",
    "Claude Opus 5.5, fresh context, independent account",
    "catalogue-entry.json",
    "not committed",
    "public release bank T1 rows only",
    "1.608e-15",
    "D376 [qqbar-two_loop_born-0]",
    "sampler",
]
# ------------------------------------------------------------------ hygiene: names and path roots matched by sha256 only
NAME_SHA = {"19ea4ac2e1a53b1267fe5a61a3b6b81f760ce4223a25b495a5e2b6183da68717", "35b5b4cea1f329d9716d48781aede7c38ae4efca52e61030672adf6ef8ed93cd",
            "57a4674dc1e772291c45d703d128ad13011e4dd769b1a756fea107431072de8a", "57de4cf40144bdf7d00010f2f5557a7d642c2b9705309bfade167dd313e2ca93",
            "7d8f4efd71c08133a8c332b4dd3c9bbe0dc7cf9ec55351eb2cd9536ffb7dee8f", "9822f98a7c35610041ccc27ef502ee91670d773bb020a4b4cf2e8229c26fb89a",
            "9e343bcfba4cb6b971aa00376a9aa443d1a3c0487a73a4311d87163a9addf492", "aae4a1510591e53df0352a34b5b7090d39d59918f9a4ce62f4c6744fe3dda007",
            "bfb301b26ca5590c4cd741bea37c36d5b4e5fb92dc4880e8c89448bf82b2b94c", "c1122c588e9dfb7bbf72185c2c46ef2215a6c7a94c490e7b3f6b177acb9abedc",
            "f14cf9b862c9f0dc4f85d607dd0c97b3a987fe1e6b217167344a92f71852c1f0"}
ROOT_SHA = {"49a25f9feefaffecad0fcd30c50dc9331cff8b55ece53def6285c09e17e6f5d7", "4ea140588150773ce3aace786aeef7f4049ce100fa649c94fbbddb960f1da942",
            "5a9cb6b54ea56d52a69891af8c21afb73d3841611bbabb5d7c61312d81e6e041", "7dfb4cf67742cb0660305e56ef816c53fcec892cae7f6ee39b75f34e659d672c",
            "92a5dc04bd6f9fb8f29f8066fed8a5c1e81bc59ad48a11283b63736867e4f2a8", "a0745f7ed88cfac6058d1d4cfb57bc71127a28ad7c6756004142a90aab5ee99f",
            "a4d26868017c0ccffe2efe50944ef4211834660cca834c6e9f86dec6a88246fa", "cf10d3eb4b80f1fdd74306ab6e6152f1822b19451b959eba448ba2d0b2beb22b"}
WORD_RE = re.compile(rb"[A-Z]?[a-z]+|[a-z0-9]+")
ROOT_RE = re.compile(rb"/([A-Za-z]+)/")
LABEL_RE = re.compile(rb"(?<![A-Za-z0-9])([A-Z])\1(?![A-Za-z0-9])")
TILDE_RE = re.compile(rb"(?<![A-Za-z0-9])\x7e/")
AT_SIGN = bytes([64])
SUFFIX_RE = re.compile(rb"-([A-Za-z0-9]{8})\b")
BARE_RE = re.compile(r"(?<![A-Za-z0-9])D[0-9]{3,4}(?![0-9])(?! \[(?:gg|qqbar)-two_loop_born-[01]\])")


# ============================================================================================ helpers
def sha(b):
    return hashlib.sha256(b).hexdigest()


def private(b):
    words = {w.lower() for w in WORD_RE.findall(b)} | {w.lower() for w in re.findall(rb"[A-Za-z0-9]+", b)}
    if any(sha(w) in NAME_SHA for w in words):
        return "name"
    if any(sha(w.lower()) in ROOT_SHA for w in set(ROOT_RE.findall(b))):
        return "private root"
    if LABEL_RE.search(b):
        return "account label"
    if AT_SIGN in b:
        return "at-sign"
    if TILDE_RE.search(b):
        return "home path"
    if any(re.search(rb"[a-z]", m) and re.search(rb"[A-Z]", m) and re.search(rb"[0-9]", m)
           and not re.fullmatch(rb"[a-z0-9]*D[0-9]{4}[a-z]*", m) for m in SUFFIX_RE.findall(b)):
        return "private suffix"
    return None


def gpath(k):
    sid, cell = k.split("|")
    return f"fixtures/graphs/{cell}/{sid}.json.gz"


def fdec(x):
    return Dec(x.numerator) / Dec(x.denominator)


def C(x, y=0):
    return (Dec(x), Dec(y))


def cmul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def cdiv(a, b):
    n = b[0] * b[0] + b[1] * b[1]
    return ((a[0] * b[0] + a[1] * b[1]) / n, (a[1] * b[0] - a[0] * b[1]) / n)


def cabs(a):
    return (a[0] * a[0] + a[1] * a[1]).sqrt()


def csqrt(z):
    a, b = z
    if b == 0 and a < 0:
        return (Dec(0), (-a).sqrt())
    r = cabs(z)
    re_, im = ((r + a) / 2).sqrt(), ((r - a) / 2).sqrt()
    return (re_, -im if b < 0 else im)


def pi_dec():
    def atan_inv(n):
        s, n2, k, term = Dec(0), n * n, 0, Dec(1) / n
        while True:
            t = term / (2 * k + 1)
            if t == 0 or abs(t) < Dec(10) ** -(getcontext().prec + 2):
                return s
            s += t if k % 2 == 0 else -t
            term /= n2
            k += 1
    return 16 * atan_inv(5) - 4 * atan_inv(239)


def euler_gamma_dec():
    """Brent-McMillan: gamma = U/V - ln n, B_k = (n^k/k!)^2, A_k = B_k H_k; n = 70."""
    n = 70
    getcontext().prec += 30
    U, V, B, Hk, k = Dec(0), Dec(0), Dec(1), Dec(0), 0
    while True:
        if k > 0:
            B = B * n * n / (k * k)
            Hk += Dec(1) / k
        U += B * Hk
        V += B
        k += 1
        if k > 10 * n and B < Dec(10) ** -(getcontext().prec + 5) * V:
            break
    g = U / V - Dec(n).ln()
    getcontext().prec -= 30
    return +g


PI = pi_dec()
GAMMA = euler_gamma_dec()


def ev_formula(text, env):
    def ev(node):
        if isinstance(node, ast.Expression):
            return ev(node.body)
        if isinstance(node, ast.BinOp):
            x, y = ev(node.left), ev(node.right)
            if isinstance(node.op, ast.Add):
                return (x[0] + y[0], x[1] + y[1])
            if isinstance(node.op, ast.Sub):
                return (x[0] - y[0], x[1] - y[1])
            if isinstance(node.op, ast.Mult):
                return cmul(x, y)
            if isinstance(node.op, ast.Div):
                return cdiv(x, y)
            if isinstance(node.op, ast.Pow) and isinstance(node.right, ast.Constant) and isinstance(node.right.value, int):
                out = C(1)
                for _ in range(node.right.value):
                    out = cmul(out, x)
                return out
            raise ValueError("operator not allowed")
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.USub, ast.UAdd)):
            x = ev(node.operand)
            return (-x[0], -x[1]) if isinstance(node.op, ast.USub) else x
        if isinstance(node, ast.Name):
            return env[node.id]
        if isinstance(node, ast.Constant) and isinstance(node.value, int) and not isinstance(node.value, bool):
            return C(node.value)
        raise ValueError(f"node not allowed: {type(node).__name__}")
    return ev(ast.parse(text, mode="eval"))


def ulp(s):
    return Dec(10) ** Dec(s).as_tuple().exponent


def halfulp(s):
    return ulp(s) / 2


def gauss(s):
    s = s.replace(" ", "")
    if s == "0":
        return (Fr(0), Fr(0))
    if s.endswith("*I"):
        body = s[:-2]
        for i in range(len(body) - 1, 0, -1):
            if body[i] in "+-" and body[i - 1] not in "+-/":
                return (Fr(body[:i]), Fr(body[i:].lstrip("+")))
        return (Fr(0), Fr(body))
    return (Fr(s), Fr(0))


def pmul(a, b):
    out = [Fr(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def peval(p, x):
    out = Fr(0)
    for c in reversed(p):
        out = out * x + c
    return out


def laurent(num, den, shift, hi):
    n0 = next((i for i, x in enumerate(num) if x != 0), None)
    if n0 is None:
        return None
    d0 = next(i for i, x in enumerate(den) if x != 0)
    lead = n0 - d0 + shift
    N, Dn = num[n0:], den[d0:]
    out = []
    for k in range(max(0, hi - lead + 1)):
        v = (N[k] if k < len(N) else Fr(0)) - sum(out[j] * (Dn[k - j] if k - j < len(Dn) else Fr(0)) for j in range(k))
        out.append(v / Dn[0])
    return lead, out


# ============================================================================================ context
class Ctx:
    def __init__(self):
        self.override = {}
        self.graphs = {k: self.jl(gpath(k)) for k in GRAPHS}
        self.red = {c: self.jl(f"fixtures/reduction-{c}.json.gz") for c in CHARTS}
        self.table = self.jl("fixtures/release-table.json")
        self.identity = self.jl("fixtures/identity.json")
        self.prov = self.jl("fixtures/provenance.json")
        self.rec_prod = self.jl("records/producer-record.json.gz")
        self.rec_rev = self.jl("records/review-record.json.gz")
        self.prereg = self.jl("records/review-preregistration.json")
        self.rev_vals = self.jl("review/reviewer-values.json.gz")
        self.catalogue = self.jl("catalogue-entry.json")
        self.bank_b = (ROOT / BANK).read_bytes()
        self.bank = json.loads(gzip.decompress(self.bank_b))
        self.conv_b = (ROOT / CONV).read_bytes()
        self.conv = json.loads(self.conv_b)
        self.flags = {}
        self._A, self._V, self._roots, self._masters = {}, {}, None, None
        self.rows = {}
        for c, r in self.red.items():
            rm = {x["row"]: x for x in r["basis"]["row_map"]}
            self.rows[c] = {b["row"]: {"a": b["normalization"]["epsilon_power"],
                                       "den": [Fr(x) for x in b["normalization"]["denominator"]],
                                       "route": rm[b["row"]]["route"], "label": rm[b["row"]]["label"], "root": rm[b["row"]]["root"]}
                            for b in r["basis"]["basis"]}
        self._kc = {}

    def bytes(self, rel):
        return self.override[rel] if rel in self.override else (HERE / rel).read_bytes()

    def raw(self, rel):
        b = self.bytes(rel)
        return gzip.decompress(b) if rel.endswith(".gz") else b

    def jl(self, rel):
        return json.loads(self.raw(rel))

    def masters(self):
        if self._masters is None:
            m = {}
            for e in self.bank["labels"]:
                ws = sorted(e["weights"], key=lambda w: w["weight"])
                z = [C(Dec(w["re"]), Dec(w["im"])) for w in ws]
                if self.flags.get("master_shift") and self.flags["master_shift"][0] == e["label"]:
                    k = self.flags["master_shift"][1]
                    z[k] = (z[k][0] + Dec(ws[k]["abs_error"]) * 1000 + Dec("1e-20"), z[k][1])
                m[e["label"]] = (z, [Dec(w["abs_error"]) for w in ws])
            self._masters = m
        return self._masters

    def roots(self):
        if self._roots is None:
            names = ("v12", "v23", "v34", "v45", "v15", "mTsq", "qsq")
            env = {n: C(fdec(Fr(v))) for n, v in zip(names, self.bank["chart_v12_v23_v34_v45_v15_mt2_q2"])}
            out = {}
            for f in self.conv["roots"]["formulas"]:
                x = ev_formula(f["python"], env)
                if f["kind"] == "principal_sqrt":
                    x = csqrt(x)
                env[f["name"]] = out[f["name"]] = x
            self._roots = out
        return self._roots


# ============================================================================================ rebuild and contraction
def numerators(ctx, g):
    sign = Fr(-1) if ctx.flags.get("negate") else Fr(1)
    out = []
    for w, cs in ctx.graphs[g]["numerators"]["requests"]:
        P = [gauss(x) for x in cs]
        P = [(x[0] * sign, x[1] * sign) if ctx.flags.get("no_mt_division") else (x[0] * sign / MT_FR, x[1] * sign / MT_FR) for x in P]
        out.append(("|".join(map(str, w)), P))
    return out


def rebuild(ctx, g):
    if g in ctx._A:
        return ctx._A[g]
    chart = ctx.graphs[g]["graph"]["chart"]
    R, words = ctx.rows[chart], ctx.red[chart]["words"]
    A, L1, missing = {}, {}, []
    for k, P in numerators(ctx, g):
        if k not in words:
            missing.append(k)
            continue
        for ti, t in enumerate(words[k]):
            r = t["T1_row"]
            row = R[r]
            ck = (chart, k, ti)
            if ck not in ctx._kc:
                ctx._kc[ck] = laurent(pmul([Fr(x) for x in t["function"]["numerator"]], row["den"]),
                                      [Fr(x) for x in t["function"]["denominator"]], -row["a"], 0)
            s = ctx._kc[ck]
            if s is None:
                continue
            lead, ks = s
            for i, kv in enumerate(ks):
                if kv == 0:
                    continue
                for j, pj in enumerate(P):
                    o = lead + i + j
                    if pj == (0, 0) or o > 0:
                        continue
                    c = (pj[0] * kv, pj[1] * kv)
                    cur = A.setdefault(r, {}).get(o, (Fr(0), Fr(0)))
                    A[r][o] = (cur[0] + c[0], cur[1] + c[1])
                    L1.setdefault(r, {})[o] = L1.get(r, {}).get(o, Dec(0)) + cabs((fdec(c[0]), fdec(c[1])))
    A = {r: {o: c for o, c in m.items() if c != (0, 0)} for r, m in A.items()}
    A = {r: m for r, m in A.items() if m}
    ctx._A[g] = (A, L1, missing)
    return ctx._A[g]


def contract(ctx, g):
    if g in ctx._V:
        return ctx._V[g]
    A, L1, missing = rebuild(ctx, g)
    chart = ctx.graphs[g]["graph"]["chart"]
    R = ctx.rows[chart]
    ms, rt = ctx.masters(), ctx.roots()
    omin = min([o for m in A.values() for o in m] + [-4])
    orders = list(range(omin, 1))
    S = {n: C(0) for n in orders}
    B = {n: Dec(0) for n in orders}
    WL = {n: Dec(0) for n in orders}
    incomplete, used = set(), set()
    for r, m in A.items():
        row = R[r]
        used.add(row["label"] + SEP + row["route"])
        z, e = ms[row["label"]]
        root = C(1) if (row["root"] is None or ctx.flags.get("drop_root")) else rt[row["root"]]
        aroot = cabs(root)
        for n in orders:
            acc, b, lw = C(0), Dec(0), Dec(0)
            for o, c in m.items():
                k = n - o
                if k < 0:
                    continue
                if k > 4:
                    incomplete.add(n)
                    continue
                cd = (fdec(c[0]), fdec(c[1]))
                x = cmul(cd, z[k])
                acc = (acc[0] + x[0], acc[1] + x[1])
                b += cabs(cd) * e[k]
                lw += L1[r][o] * cabs(z[k])
            v = cdiv(acc, root)
            S[n] = (S[n][0] + v[0], S[n][1] + v[1])
            B[n] += b / aroot
            WL[n] += lw / aroot
    mt = fdec(MT_FR)
    scale = 2 / ((16 * PI * PI) ** 2 * mt)
    lmu = ctx.flags.get("mu_power", 2) * (1 / (mt * mt)).ln()
    tg = 2 * GAMMA * ctx.flags.get("gamma_factor", 1)
    consts = {"raw|mu=m_t": Dec(0), "exp|mu=m_t": tg, "raw|mu^2=1GeV^2": lmu, "exp|mu^2=1GeV^2": tg + lmu}
    rr = Dec(2) ** -(PREC_BITS - 64)
    vals = {}
    for vn, c in consts.items():
        f, fa = [Dec(1)], [Dec(1)]
        for k in range(1, -omin + 1):
            f.append(f[-1] * c / k)
            fa.append(fa[-1] * abs(c) / k)
        out = {}
        for n in ORD:
            sv, bv, lv = C(0), Dec(0), Dec(0)
            for k in range(0, n - omin + 1):
                m_ = n - k
                sv = (sv[0] + S[m_][0] * f[k], sv[1] + S[m_][1] * f[k])
                bv += B[m_] * fa[k]
                lv += WL[m_] * fa[k]
            value, second = scale * sv[1], -scale * sv[0]
            u = scale * bv + scale * lv * rr
            out[n] = {"value": value, "second": second, "u": u, "complete": n not in incomplete, "compatible": abs(value) <= u}
        vals[vn] = out
    poles = max([Dec(0)] + [cabs(S[n]) / (B[n] + WL[n] * rr) if (B[n] + WL[n] * rr) else (Dec(0) if cabs(S[n]) == 0 else Dec("Infinity"))
                            for n in orders if n < -4])
    res = {"A": A, "S": S, "B": B, "WL": WL, "omin": omin, "vals": vals, "used": used, "missing": missing, "poles": poles,
           "incomplete": incomplete, "scale": scale}
    ctx._V[g] = res
    return res


# ============================================================================================ checks
def package_files(ctx):
    files = {str(p.relative_to(HERE)) for p in HERE.rglob("*") if p.is_file() and "__pycache__" not in p.parts}
    return sorted(files | set(ctx.override))


def check_manifest(ctx, out):
    lines = ctx.bytes("MANIFEST.sha256").decode().splitlines()
    listed = {ln.split("  ", 1)[1]: ln.split("  ", 1)[0] for ln in lines if ln.strip()}
    files = set(package_files(ctx)) - {"MANIFEST.sha256", "results.json"}
    mism = sorted(k for k, h in listed.items() if k in files and sha(ctx.bytes(k)) != h)
    unl, miss = sorted(files - set(listed)), sorted(set(listed) - files)
    content = ctx.prov["shipped_content_sha256"]
    cbad = sorted(k for k, h in content.items() if sha(ctx.raw(k)) != h)
    out["manifest"] = {"pass": not mism and not unl and not miss and not cbad, "compared": len(listed) + len(content),
                       "measured": {"files": len(listed), "mismatches": mism, "unlisted": unl, "missing": miss,
                                    "provenance_content_mismatches": cbad, "results_json": "checked by regeneration, not by hash"}}
    return mism + unl + miss + cbad


def check_records(ctx, out):
    bad = []
    rp, rv = ctx.rec_prod, ctx.rec_rev
    pr = ctx.prov["records"]
    if pr["producer"]["sha256"] != PRODUCER_SHA or pr["review"]["sha256"] != REVIEW_SHA or pr["review_prereg"]["sha256"] != PREREG_SHA \
            or pr["producer_prereg"]["sha256"] != PRODUCER_PREREG_SHA or rp["preregistration"]["sha256"] != PRODUCER_PREREG_SHA:
        bad.append("record pins")
    if rv["subject"]["sha256"] != PRODUCER_SHA or rv["preregistration"]["sha256"] != PREREG_SHA:
        bad.append("review subject or preregistration")
    vt_rev = {"%s|%s" % (x["stable_id"], x["cell"]): x for x in rv["release_table"]}
    if rv["verdict"]["summary"] != "92 release, 2 release-with-label, 0 withhold of 94" or sorted(vt_rev) != sorted(GRAPHS) \
            or sorted(g for g, x in vt_rev.items() if x["verdict"] == "release-with-label") != sorted(ZEROS.values()) \
            or {x["verdict"] for x in vt_rev.values()} != {"release", "release-with-label"}:
        bad.append("review verdict")
    vt = {"%s|%s" % (x["stable_id"], x["cell"]): x for x in rp["values"]["table"]}
    if sorted(vt) != sorted(GRAPHS):
        bad.append("producer values table graph list")
    for g in GRAPHS:
        gf = ctx.graphs[g]
        if vt.get(g, {}).get("values_GeV-2") != gf["released_values_GeV-2"]:
            bad.append(f"{g}: released values are not the record's")
        if vt.get(g, {}).get("rows_used") != gf["producer_output"]["rows_used"]:
            bad.append(f"{g}: rows used differ from the record's")
        if vt.get(g, {}).get("exact_zero") != (g in ZEROS.values()):
            bad.append(f"{g}: exact-zero flag in the record")
        po = gf["producer_output"]["values_GeV-2"]
        for v in VARIANTS:
            for n in map(str, ORD):
                q, a = po[v][n], gf["released_values_GeV-2"][v][n]
                if a != [q["value"], q["second_component_minus2ReS"], q["uncertainty"], q["complete"], q["compatible_with_zero"]]:
                    bad.append(f"{g}|{v}|{n}: record value differs from the contraction output")
    files = rp["values"]["files"]
    pf = ctx.prov["producer_and_reviewer_files_sha256"]
    for k in ("out/contract/Abank/batchAbank.json", "out/contract/Abank/config-batchAbank.json"):
        if pf.get("producer:" + k) != files.get(k):
            bad.append(f"provenance pin {k}")
    for c in CHARTS:
        src = ctx.red[c]["source_sha256"]
        if src["table"] != rp["reduction_checks"]["P2_rules"][c]["sha256"] or src["table"] != pf.get(f"producer:out/rules/recon-Abank-bank-{c}.json") \
                or src["basis"] != pf.get(f"producer:out/rotation/v2/basis-bank-{c}.json"):
            bad.append(f"reduction source pins {c}")
        if pf.get(f"reviewer:out/V-{c}-base.json") != rv["files"].get(f"out/V-{c}-base.json"):
            bad.append(f"reviewer values pin {c}")
    if rp["worker_directory"] != "<withheld>":
        bad.append("worker_directory not withheld")
    out["records"] = {"pass": not bad, "compared": 10 + 4 * len(GRAPHS) + len(GRAPHS) * 20, "measured": {"failures": bad[:10]}}
    return bad


def check_public_inputs(ctx, out):
    ok_bank = sha(ctx.bank_b) == BANK_SHA == ctx.prov["public_inputs"][BANK]
    ok_conv = sha(ctx.conv_b) == ctx.prov["public_inputs"][CONV]
    bank_labels = {e["label"] for e in ctx.bank["labels"]}
    routes = {r["route"] for c in ctx.rows.values() for r in c.values()}
    used, used_routes = set(), set()
    for g in GRAPHS:
        used |= set(ctx.graphs[g]["producer_output"]["rows_used"])
        R = ctx.rows[ctx.graphs[g]["graph"]["chart"]]
        used_routes |= {R[r]["route"] for r in rebuild(ctx, g)[0]}
    suf = SEP + "bank"
    fams = sorted({re.sub(r"\[.*", "", u) for u in used})
    rows_ok = all(u.endswith(suf) and u[:-len(suf)] in bank_labels for u in used)
    ok = ok_bank and ok_conv and used_routes == {"bank"} and rows_ok and fams == ["T1"]
    out["public_inputs"] = {"pass": ok, "compared": len(used) + 2,
                            "measured": {"bank_sha256": sha(ctx.bank_b), "bank_pinned": ok_bank, "conventions_pinned": ok_conv,
                                         "rows_used_by_batch": len(used), "row_families_used": fams,
                                         "all_rows_used_are_public_bank_rows": rows_ok,
                                         "routes_of_rows_with_nonzero_rebuilt_coefficients": sorted(used_routes),
                                         "basis_routes_present_in_the_literal_basis": sorted(routes),
                                         "note": "the literal basis of each chart also has direct and identity rows; no graph of this batch has a nonzero coefficient on them"}}
    return [] if ok else ["public inputs"]


def check_exact_coefficients(ctx, out, only=None):
    bad, n, worst = [], 0, Dec(0)
    for g in only or GRAPHS:
        A, _, missing = rebuild(ctx, g)
        R = ctx.rows[ctx.graphs[g]["graph"]["chart"]]
        prod = ctx.graphs[g]["producer_output"]["coefficients_C_r_o"]
        mine = {f"{r}|{R[r]['label'] or ''}": m for r, m in A.items()}
        fail = missing or sorted(mine) != sorted(prod)
        for key, lst in prod.items():
            m = mine.get(key, {})
            if sorted(o for o, _, _ in lst) != sorted(m):
                fail = True
                continue
            for o, re_, im in lst:
                n += 1
                c = m[o]
                for x, s in ((c[0], re_), (c[1], im)):
                    d = abs(fdec(x) - Dec(s))
                    tol = halfulp(s) + Dec("1e-90") if Dec(s) != 0 else Dec("1e-90")
                    if Dec(s) != 0:
                        worst = max(worst, d / ulp(s))
                    if d > tol:
                        fail = True
        if fail:
            bad.append(g)
    out["exact_coefficients"] = {"pass": not bad, "compared": n,
                                 "measured": {"rule": "exact C_r[o] from words x reduction cells equals the producer's 40-digit print within half a unit in the last place; same (row, order) support",
                                              "failing_graphs": bad, "max_diff_in_units_of_last_printed_digit": float("%.3g" % worst)}}
    return bad


def check_values(ctx, out, only=None):
    bad, n = [], 0
    worst = {"value": Dec(0), "S": Dec(0), "u_rel": Dec(0)}
    for g in only or GRAPHS:
        res = contract(ctx, g)
        po = ctx.graphs[g]["producer_output"]
        fail = []
        smax = max(cabs(res["S"][k]) for k in res["S"])
        for e in po["S_raw_mu_mt"]:
            k = e["order"]
            for x, s in ((res["S"][k][0], e["re"]), (res["S"][k][1], e["im"])):
                n += 1
                d = abs(x - Dec(s))
                if smax:
                    worst["S"] = max(worst["S"], d / smax)
                if d > halfulp(s) + Dec("1e-95") * smax:
                    fail.append(f"S{k}")
            if abs(res["B"][k] - Dec(e["master_bound"])) > halfulp(e["master_bound"]) * Dec("1.0001"):
                fail.append(f"B{k}")
        for v in VARIANTS:
            vmax = max(max(abs(res["vals"][v][k]["value"]), abs(res["vals"][v][k]["second"])) for k in ORD)
            for k in ORD:
                q = po["values_GeV-2"][v][str(k)]
                r = res["vals"][v][k]
                for x, s in ((r["value"], q["value"]), (r["second"], q["second_component_minus2ReS"])):
                    n += 1
                    d = abs(x - Dec(s))
                    if vmax:
                        worst["value"] = max(worst["value"], d / vmax)
                    if d > halfulp(s) + Dec("1e-95") * vmax:
                        fail.append(f"{v}|{k}|value")
                n += 1
                du = abs(r["u"] - Dec(q["uncertainty"]))
                worst["u_rel"] = max(worst["u_rel"], du / r["u"] if r["u"] else du)
                if du > halfulp(q["uncertainty"]) * Dec("1.0001"):
                    fail.append(f"{v}|{k}|u")
                if r["complete"] != q["complete"] or r["compatible"] != q["compatible_with_zero"]:
                    fail.append(f"{v}|{k}|flags")
        if fail or sorted(res["used"]) != sorted(po["rows_used"]) or res["omin"] != po["lowest_coefficient_order"]:
            bad.append(g)
    out["values"] = {"pass": not bad, "compared": n,
                     "measured": {"rule": "S and values within half a unit of the producer's 45-digit print (+1e-95 of the series maximum); uncertainty within half a unit of its 4-digit print; flags equal; rows used equal",
                                  "failing_graphs": bad, "max_S_diff_over_series_max": float("%.3g" % worst["S"]),
                                  "max_value_diff_over_series_max": float("%.3g" % worst["value"]),
                                  "max_rel_diff_uncertainty_vs_4_digit_print": float("%.3g" % worst["u_rel"])}}
    return bad


def check_exact_zeros(ctx, out):
    """D1649 and D1651: nonzero exact numerators whose reduction onto T1[4] sums to the zero rational function."""
    bad, meas = [], {}
    for name, g in ZEROS.items():
        gf = ctx.graphs[g]
        chart = gf["graph"]["chart"]
        R, words = ctx.rows[chart], ctx.red[chart]["words"]
        nums = numerators(ctx, g)
        fail = []
        if gf["graph"]["display_name"] != name or len(nums) != 6 or any(all(p == (0, 0) for p in P) for _, P in nums):
            fail.append("numerator words")
        rows_touched = sorted({t["T1_row"] for k, _ in nums for t in words.get(k, [])})
        to_zero = sorted(k for k, _ in nums if k in words and not words[k])
        if rows_touched != [ZERO_ROW[0]] or R[ZERO_ROW[0]]["label"] != ZERO_ROW[1] or R[ZERO_ROW[0]]["route"] != "bank" or len(to_zero) != 1 \
                or any(k not in words for k, _ in nums):
            fail.append("reduction support")
        nonzero_terms = []
        for x in ZERO_EPS:
            tot, nz = [Fr(0), Fr(0)], 0
            for k, P in nums:
                pre = sum(P[i][0] * x ** i for i in range(len(P))), sum(P[i][1] * x ** i for i in range(len(P)))
                for t in words.get(k, []):
                    f = peval([Fr(c) for c in t["function"]["numerator"]], x) / peval([Fr(c) for c in t["function"]["denominator"]], x)
                    term = (pre[0] * f, pre[1] * f)
                    nz += term != (0, 0)
                    tot[0] += term[0]
                    tot[1] += term[1]
            nonzero_terms.append(nz)
            if tot != [0, 0]:
                fail.append(f"sum at eps={x} is not 0")
        if min(nonzero_terms) < 2:
            fail.append("cancellation not between words")
        A, _, _ = rebuild(ctx, g)
        po = gf["producer_output"]
        if A or po["coefficients_C_r_o"] or po["rows_used"]:
            fail.append("coefficients")
        for v in VARIANTS:
            for n in map(str, ORD):
                val, sec, u, comp, compat = gf["released_values_GeV-2"][v][n]
                q = ctx.rev_vals["graphs"][g]["values_GeV-2"][v][n]
                if Dec(val) != 0 or Dec(sec) != 0 or Dec(u) != 0 or not comp or not compat or Dec(q["value"]) != 0 or Dec(q["second"]) != 0 or Dec(q["u"]) != 0:
                    fail.append(f"{v}|{n} not an exact zero")
        if not ctx.rev_vals["graphs"][g]["exact_zero"]:
            fail.append("reviewer exact_zero flag")
        meas[f"{name} [{g.split('|')[1]}]"] = {"stable_id": g.split("|")[0], "words": len(nums), "rows_touched": [R[r]["label"] + SEP + R[r]["route"] for r in rows_touched],
                                               "words_reducing_to_zero": to_zero, "nonzero_word_row_terms_per_eps_point": nonzero_terms,
                                               "exact_eps_points": [str(x) for x in ZERO_EPS], "failures": fail}
        if fail:
            bad.append(g)
    others = [g for g in GRAPHS if g not in ZEROS.values() and not rebuild(ctx, g)[0]]
    if others:
        bad += others
    out["exact_zeros"] = {"pass": not bad, "compared": 2 * (len(ZERO_EPS) + 4 + 40) + len(GRAPHS) - 2,
                          "measured": {"rule": "for each exact zero: 6 nonzero numerator words; the reduction support is the single bank row T1[4] (one word, scaleless, reduces to 0); "
                                               "sum over words of P_w(eps) x reduction coefficient(eps) is exactly 0 at 6 rational eps points with >= 2 nonzero "
                                               "terms cancelling; the exact rebuild has no coefficient; every released and reviewer value and uncertainty is 0. "
                                               "Every other graph has a nonzero exact rebuild.",
                                       "graphs": meas, "other_graphs_with_empty_rebuild": others}}
    return bad


def check_poles_and_completeness(ctx, out):
    bad = []
    for g in GRAPHS:
        res = contract(ctx, g)
        po = ctx.graphs[g]["producer_output"]
        if res["poles"] > 1 or po["poles_below_eps^-4_max_abs_over_bound"] > 1 or res["incomplete"] & set(ORD) \
                or po["orders_needing_weight_above_4"] or po["unavailable_rows_with_nonzero_coefficients"] or po["words_missing_from_tables"]:
            bad.append(g)
    out["poles_and_completeness"] = {"pass": not bad, "compared": len(GRAPHS),
                                     "measured": {"rule": "no pole beyond eps^-4 (|S_n| <= bound for n < -4), every order eps^-4..eps^0 complete (weights <= 4), no unavailable row, no missing word",
                                                  "failing_graphs": bad,
                                                  "lowest_coefficient_order": sorted({contract(ctx, g)["omin"] for g in GRAPHS})}}
    return bad


def check_print_precision(ctx, out):
    """half a unit in the last printed place of every released value is below its released uncertainty."""
    bad, n = [], 0
    for g in GRAPHS:
        for v in VARIANTS:
            for k in map(str, ORD):
                val, sec, u = ctx.graphs[g]["released_values_GeV-2"][v][k][:3]
                for s in (val, sec):
                    n += 1
                    if Dec(s) != 0 and halfulp(s) > Dec(u):
                        bad.append(f"{g}|{v}|{k}")
    out["print_precision"] = {"pass": not bad, "compared": n, "measured": {"entries_where_print_is_coarser_than_u": bad}}
    return bad


def check_reviewer_values(ctx, out):
    bad, n, worst, worst_rel = [], 0, Dec(0), Dec(0)
    for g in GRAPHS:
        res = contract(ctx, g)
        q = ctx.rev_vals["graphs"][g]
        fail = q["stable_id"] + "|" + q["cell"] != g or q["chart"] != ctx.graphs[g]["graph"]["chart"] \
            or sorted(x + SEP + "bank" for x in q["rows_used"]) != sorted(ctx.graphs[g]["producer_output"]["rows_used"]) \
            or q["unavailable_rows_with_nonzero_coefficients"] or q["exact_zero"] != (g in ZEROS.values())
        for v in VARIANTS:
            vmax = max(max(abs(res["vals"][v][k]["value"]), abs(res["vals"][v][k]["second"])) for k in ORD)
            for k in ORD:
                e = q["values_GeV-2"][v][str(k)]
                r = res["vals"][v][k]
                comb = r["u"] + Dec(e["u"])
                for x, s in ((r["value"], e["value"]), (r["second"], e["second"])):
                    n += 1
                    d = abs(x - Dec(s))
                    worst = max(worst, d / comb if comb else d)
                    if vmax:
                        worst_rel = max(worst_rel, d / vmax)
                    if d > comb:
                        fail = True
                if e["complete"] != r["complete"]:
                    fail = True
        if fail:
            bad.append(g)
    out["reviewer_values"] = {"pass": not bad, "compared": n,
                              "measured": {"rule": "the reviewer's own contraction (pre-registered V): every value and second component within the combined uncertainty of the rebuild and the reviewer; completeness, rows and exact-zero flag equal",
                                           "failing_graphs": bad, "max_diff_over_combined_uncertainty": float("%.3g" % worst),
                                           "max_diff_over_series_max": float("%.3g" % worst_rel)}}
    return bad


def check_identity(ctx, out):
    bad = []
    vt = {"%s|%s" % (x["stable_id"], x["cell"]): x for x in ctx.rec_prod["values"]["table"]}
    rg = {"%s|%s" % (x["stable_id"], x["cell"]): x for x in ctx.rec_rev["release_table"]}
    ig, tg = ctx.identity["graphs"], ctx.table["graphs"]
    for name, keys in (("identity", ig), ("release table", tg), ("reviewer values", ctx.rev_vals["graphs"])):
        if sorted(keys) != sorted(GRAPHS):
            bad.append(f"{name}: keys are not (stable_id|cell)")
    for g in GRAPHS:
        sid, cell = g.split("|")
        gf = ctx.graphs[g]["graph"]
        name, chart = gf["display_name"], gf["chart"]
        for src, x in (("graph fixture", (gf["stable_id"], gf["cell"], gf["display_name"], gf["chart"])),
                       ("identity", (ig.get(g, {}).get("stable_id"), ig.get(g, {}).get("cell"), ig.get(g, {}).get("display_name"), ig.get(g, {}).get("chart"))),
                       ("release table", (tg.get(g, {}).get("stable_id"), tg.get(g, {}).get("cell"), tg.get(g, {}).get("display_name"), tg.get(g, {}).get("chart"))),
                       ("producer record", (vt[g]["stable_id"], vt[g]["cell"], vt[g]["name"], vt[g]["chart"])),
                       ("review record", (rg[g]["stable_id"], rg[g]["cell"], rg[g]["display_name"], rg[g]["chart"]))):
            if x != (sid, cell, name, chart):
                bad.append(f"{g}: {src}")
        if ig.get(g, {}).get("integral_family") != "M292c53ee32":
            bad.append(f"{g}: family")
        if gf["class"] != ig.get(g, {}).get("class"):
            bad.append(f"{g}: class")
    if len(set(GRAPHS)) != len(GRAPHS) or ctx.identity["stable_id_collisions"]:
        bad.append("duplicate (stable_id, cell)")
    nclash = 0
    for g in GRAPHS:
        for c in ig.get(g, {}).get("display_name_clashes", []):
            nclash += 1
            if "%s|%s" % (c["other_stable_id"], c["other_cell"]) in GRAPHS or c["other_cell"] == g.split("|")[1]:
                bad.append(f"{g}: clash record")
    clashed = sum(1 for g in GRAPHS if ig.get(g, {}).get("display_name_clashes"))
    gen = sum(1 for g in GRAPHS if ig.get(g, {}).get("generator_internal_name_note"))
    for g in GRAPHS:
        note = ig.get(g, {}).get("generator_internal_name_note")
        if note and not (note.endswith("(dashboard display name %s); identify by stable_id" % ctx.graphs[g]["graph"]["display_name"])):
            bad.append(f"{g}: generator-name note")
    st = sorted({ig.get(g, {}).get("dashboard_status_at_snapshot") for g in GRAPHS})
    if clashed != 7 or gen != 36 or st != ["not_started"]:
        bad.append("counts (clashes 7, generator names 36, all not_started)")
    percell = {c: sum(1 for g in GRAPHS if g.endswith("|" + c)) for c in CELLS}
    perchart = {}
    for g in GRAPHS:
        kk = g.split("|")[1] + "|" + ctx.graphs[g]["graph"]["chart"]
        perchart[kk] = perchart.get(kk, 0) + 1
    if percell != {"gg-two_loop_born-0": 60, "qqbar-two_loop_born-0": 34} or perchart != ctx.rec_prod["counts"]["per_cell_chart"]:
        bad.append("per-cell or per-chart counts")
    out["identity"] = {"pass": not bad, "compared": 5 * len(GRAPHS) + 4 + nclash,
                       "measured": {"failures": bad[:10], "per_cell": percell, "per_cell_chart": dict(sorted(perchart.items())),
                                    "graphs_with_display_name_clashes": clashed,
                                    "graphs_with_generator_internal_name_notes": gen, "dashboard_status_at_snapshot": st}}
    return bad


def check_labels(ctx, out):
    bad = []
    rg = {"%s|%s" % (x["stable_id"], x["cell"]): x for x in ctx.rec_rev["release_table"]}
    counts = {"bare": 0, "exact_zero": 0, "notes": 0}
    for g in GRAPHS:
        t = ctx.table["graphs"].get(g)
        if t is None:
            bad.append(f"{g}: no release-table row")
            continue
        labs = t["labels"]
        if labs != rg[g]["labels"] or t["notes"] != ([rg[g]["exact_zero_note"]] if rg[g].get("exact_zero_note") else []):
            bad.append(f"{g}: labels or notes differ from the review")
        zero = not rebuild(ctx, g)[0]
        want = [BARE_LABEL, ZERO_LABEL] if zero else [BARE_LABEL]
        if labs != want:
            bad.append(f"{g}: labels are not {'gauge + exact-zero' if zero else 'gauge only'}")
        counts["bare"] += labs[:1] == [BARE_LABEL]
        counts["exact_zero"] += ZERO_LABEL in labs
        counts["notes"] += bool(t["notes"])
        if bool(t["notes"]) != zero:
            bad.append(f"{g}: exact-zero note")
    if counts != {"bare": 94, "exact_zero": 2, "notes": 2}:
        bad.append(f"label counts {counts}")
    out["labels"] = {"pass": not bad, "compared": 3 * len(GRAPHS) + 1,
                     "measured": {"counts": counts, "failures": bad[:10],
                                  "rule": "every graph carries exactly the independent review's labels and notes: the gauge label; the exact-zero label and note "
                                          "iff the exact rebuild of the graph has no coefficient"}}
    return bad


def check_release_table(ctx, out):
    bad = []
    t = ctx.table
    rg = {"%s|%s" % (x["stable_id"], x["cell"]): x for x in ctx.rec_rev["release_table"]}
    moves = {}
    for g in GRAPHS:
        r = t["graphs"].get(g, {})
        if r.get("decision") != rg[g]["verdict"] or r.get("review_verdict") != rg[g]["verdict"] \
                or r.get("decision") != ("release-with-label" if g in ZEROS.values() else "release"):
            bad.append(g)
        mv = MOVES.get(r.get("decision"))
        if r.get("dashboard_move") != mv or ctx.identity["graphs"][g]["dashboard_status_at_snapshot"] != "not_started":
            bad.append(f"{g}: move")
        moves[mv] = moves.get(mv, 0) + 1
        rc = r.get("review_checks", {})
        if any(rc.get(x) != rg[g][x] for x in ("numerator_primes_equal", "max_diff_over_combined_u", "max_rel_diff", "max_u_rel_diff")) \
                or rc.get("numerator_primes_equal") != 3:
            bad.append(f"{g}: review checks")
    pl = " ".join(t["package_labels"])
    if "GAUGE-DEPENDENT" not in pl or "archived 500 GeV" not in pl or "public release bank T1 rows only" not in pl:
        bad.append("package labels")
    p8 = ctx.rec_prod["rust_contraction"]["P8_release_reproduction"]
    note = " ".join(t["package_notes"])
    if not p8["pass_1e-13"] or any("%s [gg-two_loop_born-1] (%s)" % (n, i) not in note or p8["max_rel_diff"][n] not in note for n, i in CAL.items()):
        bad.append("P8 calibration note")
    if any(f"{n} [gg-two_loop_born-0] ({g.split('|')[0]})" not in note for n, g in ZEROS.items()):
        bad.append("exact-zero package note")
    if moves != {MOVES["release"]: 92, MOVES["release-with-label"]: 2} or t["dashboard_moves"] != moves:
        bad.append("dashboard moves")
    out["release_table"] = {"pass": not bad, "compared": 3 * len(GRAPHS) + 4,
                            "measured": {"failures": bad, "decisions": {d: sum(1 for g in GRAPHS if t["graphs"].get(g, {}).get("decision") == d) for d in MOVES},
                                         "dashboard_moves": moves, "p8_producer_max_rel": p8["max_rel_diff"]}}
    return bad


def check_catalogue(ctx, out):
    bad = []
    srcs = ctx.catalogue["sources"]
    ids = [s["id"] for s in srcs]
    if len(set(ids)) != len(ids):
        bad.append("duplicate ids")
    pref = "benchmarks/" + HERE.name + "/"
    for s in srcs:
        p = s["path"]
        if not p.startswith(pref) or not (HERE / p[len(pref):]).is_file():
            bad.append(f"not a file of this package: {p}")
        if s.get("revision") is not None:
            bad.append(f"revision set: {s['id']}")
        if BARE_RE.search(s["title"]):
            bad.append(f"bare display name in title: {s['id']}")
    for need in ("README.md", "results.json", "verify.py", "fixtures/release-table.json", "fixtures/identity.json"):
        if pref + need not in [s["path"] for s in srcs]:
            bad.append(f"missing {need}")
    out["catalogue"] = {"pass": not bad, "compared": len(srcs),
                        "measured": {"rule": "every source path is an existing FILE of this package (dashboard generation accepts blobs only), "
                                             "unique ids, revision left to the dashboard steward, no bare display name", "sources": len(srcs), "failures": bad}}
    return bad


def check_hygiene(ctx, out):
    flagged, n = {}, 0
    for rel in package_files(ctx):
        if rel == "results.json":
            continue
        n += 1
        why = private(ctx.raw(rel))
        if why:
            flagged[rel] = why
    out["hygiene"] = {"pass": not flagged, "compared": n,
                      "measured": {"files": n, "files_with_private_strings": flagged,
                                   "rule": "no user or host name and no private file-system root (both matched by sha256 of words, so neither appears in this file), "
                                           "no two-letter account label, no at-sign, no home-relative path, no mixed-case directory suffix, in any file but results.json "
                                           "(gzip files are checked decompressed)"}}
    return list(flagged)


def check_readme(ctx, out):
    t = ctx.bytes("README.md").decode()
    miss = [g.split("|")[0] for g in GRAPHS if g.split("|")[0] not in t]
    missn = [x for x in README_STATEMENTS if x not in t]
    bare = sorted({m.group(0) for m in BARE_RE.finditer(t)})
    out["readme"] = {"pass": not miss and not missn and not bare, "compared": len(GRAPHS) + len(README_STATEMENTS) + 1,
                     "measured": {"stable_ids_missing": miss, "statements_missing": missn, "bare_display_names": bare}}
    return miss + missn + bare


# ============================================================================================ negative controls
def fresh(ctx, keep_A=True, **flags):
    c = copy.copy(ctx)
    c.flags = dict(flags)
    c._A = ctx._A if keep_A else {}
    c._V, c._roots, c._masters = {}, None, None
    c._kc = ctx._kc
    c.override = dict(ctx.override)
    return c


def by_name(ctx, name, cell):
    return next(g for g in GRAPHS if g.endswith("|" + cell) and ctx.graphs[g]["graph"]["display_name"] == name)


def scale_word(gf, words, pick, factor):
    reqs = [x for x in gf["numerators"]["requests"] if gauss(x[1][0]) != (0, 0) and words.get("|".join(map(str, x[0])))]
    w = pick(reqs)
    x = gauss(w[1][0])
    w[1][0] = f"{x[0] * factor}+{x[1] * factor}*I".replace("+-", "-")
    return w


def controls(ctx):
    out = {}

    def ctl(name, target, change, must_fail, got, want):
        out[name] = {"target": target, "change": change, "check_that_must_fail": must_fail, "failures": got,
                     "failed_for_stated_reason": got == want}

    gg, qq = CELLS
    # value controls
    g1 = by_name(ctx, "D0583", gg)
    c = fresh(ctx)
    c._A = {k: v for k, v in ctx._A.items() if k != g1}
    c.graphs = dict(ctx.graphs)
    gf = copy.deepcopy(ctx.graphs[g1])
    words = ctx.red[gf["graph"]["chart"]]["words"]
    scale_word(gf, words, lambda r: max(r, key=lambda x: len(words["|".join(map(str, x[0]))])), Fr(1000001, 1000000))
    c.graphs[g1] = gf
    ctl("value_corrupt_one_numerator", [g1, "the request with the most reduction terms", "eps^0"], "x (1 + 1e-6)", "exact_coefficients, for that graph only",
        check_exact_coefficients(c, {}), [g1])
    g2 = by_name(ctx, "D378", qq)
    c = fresh(ctx, keep_A=False, no_mt_division=True)
    ctl("value_numerators_not_divided_by_m_t", g2, "P_w = coefficient (no division by binary64(173.3))", "exact_coefficients",
        check_exact_coefficients(c, {}, [g2]), [g2])
    g3 = by_name(ctx, "D0598", gg)
    c = fresh(ctx, keep_A=False, negate=True)
    ctl("sign_negate_numerators", g3, "every numerator times -1", "exact_coefficients and values",
        check_exact_coefficients(c, {}, [g3]) + check_values(c, {}, [g3]), [g3, g3])
    g4, g4b = by_name(ctx, "D0898", gg), by_name(ctx, "D207", qq)
    c = fresh(ctx, drop_root=True)
    ctl("value_drop_roots", [g4, g4b], "every root_r -> 1", "values", check_values(c, {}, [g4, g4b]), [g4, g4b])
    g5 = by_name(ctx, "D0005", gg)
    c = fresh(ctx, gamma_factor=0)
    ctl("value_drop_exp_gamma", g5, "exp(2 gamma_E eps) -> 1", "values", check_values(c, {}, [g5]), [g5])
    g6 = by_name(ctx, "D0050", gg)
    c = fresh(ctx, mu_power=1)
    ctl("value_one_loop_mu_factor", g6, "(mu^2/m_t^2)^eps instead of ^(2 eps)", "values", check_values(c, {}, [g6]), [g6])
    c = fresh(ctx, master_shift=("T1[4]", 0))
    users = [g for g in GRAPHS if "T1[4]" + SEP + "bank" in ctx.graphs[g]["producer_output"]["rows_used"]]
    ctl("value_perturb_one_bank_master", ["T1[4]", "weight 0", "Re"], "+ 1000 abs_error + 1e-20",
        "values, for exactly the graphs that use T1[4] (not the exact zeros, whose T1[4] coefficients cancel)", check_values(c, {}), users)
    g7 = by_name(ctx, "D0583", gg)
    c = fresh(ctx)
    c.graphs = dict(ctx.graphs)
    c.graphs[g7] = copy.deepcopy(ctx.graphs[g7])
    e = c.graphs[g7]["released_values_GeV-2"]["raw|mu=m_t"]["0"]
    e[0] = e[0][:-5] + ("1" if e[0][-5] != "1" else "2") + e[0][-4:]
    got = check_records(c, {})
    ctl("value_change_one_released_value", [g7, "raw|mu=m_t", "eps^0"], "one digit of the released value changed",
        "records (released values = the producer's)", [b.split(":")[0] for b in got], [g7, g7 + "|raw|mu=m_t|0"])
    c = fresh(ctx)
    c.graphs = dict(ctx.graphs)
    c.graphs[g7] = copy.deepcopy(ctx.graphs[g7])
    e = c.graphs[g7]["producer_output"]["values_GeV-2"]["exp|mu=m_t"]["-1"]
    e["uncertainty"] = "%.3e" % (float(e["uncertainty"]) / 10)
    ctl("value_shrink_one_uncertainty", [g7, "exp|mu=m_t", "eps^-1"], "producer u / 10", "values", check_values(c, {}, [g7]), [g7])
    # exact-zero controls
    z1, z2 = ZEROS["D1649"], ZEROS["D1651"]
    c = fresh(ctx)
    c._A = {k: v for k, v in ctx._A.items() if k != z1}
    c.graphs = dict(ctx.graphs)
    gf = copy.deepcopy(ctx.graphs[z1])
    scale_word(gf, ctx.red[gf["graph"]["chart"]]["words"], lambda r: r[0], Fr(1000001, 1000000))
    c.graphs[z1] = gf
    ctl("zero_corrupt_one_numerator_word", [z1, "first word with a nonzero reduction", "eps^0"], "x (1 + 1e-6)",
        "exact_zeros and exact_coefficients, for that graph only", check_exact_zeros(c, {}) + check_exact_coefficients(c, {}), [z1, z1])
    c = fresh(ctx)
    c._A = {k: v for k, v in ctx._A.items() if k != z2}
    c.graphs = dict(ctx.graphs)
    gf = copy.deepcopy(ctx.graphs[z2])
    wds = ctx.red[gf["graph"]["chart"]]["words"]
    gf["numerators"]["requests"] = [x for i, x in enumerate(gf["numerators"]["requests"])
                                    if not (wds.get("|".join(map(str, x[0]))) and i == next(j for j, y in enumerate(gf["numerators"]["requests"]) if wds.get("|".join(map(str, y[0])))))]
    c.graphs[z2] = gf
    ctl("zero_drop_one_numerator_word", z2, "the first word with a nonzero reduction removed", "exact_zeros", check_exact_zeros(c, {}), [z2])
    c = fresh(ctx)
    c.graphs = dict(ctx.graphs)
    c.graphs[z1] = copy.deepcopy(ctx.graphs[z1])
    c.graphs[z1]["released_values_GeV-2"]["exp|mu=m_t"]["0"][2] = "1.000e-40"
    ctl("zero_released_nonzero_uncertainty", [z1, "exp|mu=m_t", "eps^0"], "released u 0 -> 1e-40", "exact_zeros", check_exact_zeros(c, {}), [z1])
    # identity and clash controls
    ga, gb = by_name(ctx, "D0005", gg), by_name(ctx, "D0583", gg)
    c = fresh(ctx)
    c.identity = copy.deepcopy(ctx.identity)
    ig = c.identity["graphs"]
    ig[ga]["stable_id"], ig[gb]["stable_id"] = ig[gb]["stable_id"], ig[ga]["stable_id"]
    ctl("clash_swap_two_stable_ids", [ga, gb], "identity fixture ids swapped", "identity", check_identity(c, {}),
        [f"{ga}: identity", f"{gb}: identity"])
    gc = by_name(ctx, "D116", qq)
    c = fresh(ctx)
    c.identity = copy.deepcopy(ctx.identity)
    clash = c.identity["graphs"][gc]["display_name_clashes"][0]
    clash["other_stable_id"], clash["other_cell"] = gc.split("|")
    ctl("clash_point_a_clash_at_this_graph", gc, "the clash partner recorded as this very (stable_id, cell)", "identity",
        check_identity(c, {}), [f"{gc}: clash record"])
    c = fresh(ctx)
    c.table = copy.deepcopy(ctx.table)
    c.table["graphs"]["D116"] = c.table["graphs"].pop(gc)
    ctl("clash_bare_display_name_key", gc, "release-table row keyed by the bare display name", "identity",
        check_identity(c, {})[:1], ["release table: keys are not (stable_id|cell)"])
    # label controls
    c = fresh(ctx)
    c.table = copy.deepcopy(ctx.table)
    c.table["graphs"][z1]["labels"] = [BARE_LABEL]
    ctl("label_drop_exact_zero_label", z1, "the exact-zero label removed from the release table", "labels",
        check_labels(c, {})[:1], [f"{z1}: labels or notes differ from the review"])
    c = fresh(ctx)
    c.table = copy.deepcopy(ctx.table)
    c.rec_rev = copy.deepcopy(ctx.rec_rev)
    for obj in (c.table["graphs"][g5]["labels"], next(x for x in c.rec_rev["release_table"] if "%s|%s" % (x["stable_id"], x["cell"]) == g5)["labels"]):
        obj.append(ZERO_LABEL)
    ctl("label_exact_zero_on_a_nonzero_graph", g5, "the exact-zero label added in both the table and the review record", "labels",
        check_labels(c, {})[:1], [f"{g5}: labels are not gauge only"])
    c = fresh(ctx)
    c.table = copy.deepcopy(ctx.table)
    c.table["graphs"][g5]["decision"] = "release-with-label"
    ctl("release_decision_differs_from_review", g5, "decision release -> release-with-label", "release_table",
        check_release_table(c, {})[:1], [g5])
    # privacy and manifest controls (forbidden strings are assembled from character codes)
    c = fresh(ctx)
    c.override["records/review-preregistration.json"] = ctx.bytes("records/review-preregistration.json") + b" " + "/".join(["", bytes([104, 111, 109, 101]).decode(), "someone", "x"]).encode()
    ctl("privacy_home_path_in_a_record", "records/review-preregistration.json", "a home-directory path appended", "hygiene",
        check_hygiene(c, {}), ["records/review-preregistration.json"])
    c = fresh(ctx)
    c.override["fixtures/identity.json"] = ctx.bytes("fixtures/identity.json").replace(b'"key"', ('"key ' + chr(76) * 2 + '"').encode(), 1)
    ctl("privacy_account_label", "fixtures/identity.json", "a two-letter account label added to a key", "hygiene",
        check_hygiene(c, {}), ["fixtures/identity.json"])
    c = fresh(ctx)
    c.override["fixtures/release-table.json"] = ctx.bytes("fixtures/release-table.json").replace(SEP.encode() + b"bank", AT_SIGN + b"bank", 1)
    ctl("privacy_at_sign_route_suffix", "fixtures/release-table.json", "one ' at bank' written with the at-sign", "hygiene",
        check_hygiene(c, {}), ["fixtures/release-table.json"])
    c = fresh(ctx)
    c.override["fixtures/identity.json"] = ctx.bytes("fixtures/identity.json") + b" "
    ctl("manifest_one_byte_appended", "fixtures/identity.json", "one space appended", "manifest (MANIFEST hash and provenance content hash)",
        check_manifest(c, {}), ["fixtures/identity.json", "fixtures/identity.json"])
    c = fresh(ctx)
    c.override["fixtures/extra.json"] = b"{}\n"
    ctl("manifest_unlisted_file", "fixtures/extra.json", "an extra file", "manifest", check_manifest(c, {}), ["fixtures/extra.json"])
    return out


def run():
    ctx = Ctx()
    out = {}
    check_manifest(ctx, out)
    check_records(ctx, out)
    check_public_inputs(ctx, out)
    check_exact_coefficients(ctx, out)
    check_values(ctx, out)
    check_exact_zeros(ctx, out)
    check_poles_and_completeness(ctx, out)
    check_print_precision(ctx, out)
    check_reviewer_values(ctx, out)
    check_identity(ctx, out)
    check_labels(ctx, out)
    check_release_table(ctx, out)
    check_catalogue(ctx, out)
    check_hygiene(ctx, out)
    check_readme(ctx, out)
    ctl = controls(ctx)
    return {"schema": "pp-tth/m292c53ee32-b46-batchA-bank/results/v1",
            "package": "M292c53ee32 (b46) batch A, public-bank subset: 94 graphs in gg-two_loop_born-0 (60), qqbar-two_loop_born-0 (34); "
                       "GAUGE-DEPENDENT SUBSET; keyed by (stable_id, cell)",
            "checks": out, "controls": ctl,
            "summary": {"checks": len(out), "checks_passed": sum(1 for v in out.values() if v["pass"]),
                        "values_compared": sum(v["compared"] for v in out.values()),
                        "controls": len(ctl), "controls_failed_for_stated_reason": sum(1 for v in ctl.values() if v["failed_for_stated_reason"])}}


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--write", action="store_true", help="write results.json (release steward)")
    a = ap.parse_args()
    res = run()
    text = json.dumps(res, indent=1, ensure_ascii=False) + "\n"
    for k, v in res["checks"].items():
        print("%-24s %s  %s" % (k, "PASS" if v["pass"] else "FAIL", json.dumps(v.get("measured", ""), ensure_ascii=False)[:150]))
    for k, v in res["controls"].items():
        print("control %-40s %s" % (k, "fails as required" if v["failed_for_stated_reason"] else "DID NOT FAIL AS REQUIRED"))
    s = res["summary"]
    print("checks %d/%d passed, %d items compared; controls %d/%d failed for the stated reason"
          % (s["checks_passed"], s["checks"], s["values_compared"], s["controls_failed_for_stated_reason"], s["controls"]))
    ok = s["checks_passed"] == s["checks"] and s["controls_failed_for_stated_reason"] == s["controls"]
    path = HERE / "results.json"
    if a.write:
        path.write_text(text)
        print("wrote results.json sha256 %s" % hashlib.sha256(text.encode()).hexdigest())
    else:
        same = path.exists() and path.read_text() == text
        print("results.json regenerated identically (sha256 %s)" % hashlib.sha256(text.encode()).hexdigest() if same else "results.json DIFFERS from this run")
        ok = ok and same
    print("VERIFY: %s" % ("PASS" if ok else "FAIL"))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
