"""Offline verifier of the M292c53ee32 (b46) batch-C Born-interference values (96 graphs in three cells; stdlib only).

    python3 -B -I verify.py            # all checks and negative controls; compares with results.json; exit code 0 = pass
    python3 -B -I verify.py --write    # regenerate results.json (release steward only)

Every graph is identified by (stable_id, cell); display names are not unique (22 clash with a different graph in another
cell, 44 differ from the generator's internal name) and are never used as keys.

From the shipped exact numerators and the exact reduction cells (rules lane, literal M292 basis rotated onto rows of the
public master bank, T1, T2 and ZT2) it rebuilds every master coefficient C_r[o] in exact Gaussian-rational arithmetic and
compares it with the producer's 40-digit coefficients; it evaluates the roots at the public bank chart, contracts with the
PUBLIC master bank (benchmarks/oracle/native_planar/bank-archived.json.gz) at 110 digits and recomputes S, every value
(2 Im S and -2 Re S scaled; raw/exp x mu = m_t / mu^2 = 1 GeV^2; eps^-4..eps^0), every uncertainty (master bound + rounding
bound) and the complete / compatible-with-zero flags, which must agree with the producer's prints; it checks that the
released values are the producer's unchanged, compares the reviewer's own independent values, the identities, the
display-name clashes, every per-graph label of the independent review, then runs negative controls, each of which must
make a stated check fail.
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
CELLS = ["gg-two_loop_born-1", "gg-two_loop_born-0", "qqbar-two_loop_born-0"]
KEYS = [
    ("6ef0243ef925c839e4eb82e36490b0fa", "gg-two_loop_born-1"),
    ("a8896291971ab3b3574182bd83db2e98", "gg-two_loop_born-1"),
    ("5a4163bb8f7b6acda5d1fbc10fde635e", "gg-two_loop_born-1"),
    ("f4f2673c5f8b062d9926f0ae0db34dca", "gg-two_loop_born-1"),
    ("3e6901896ad19e079d91051970e2d688", "gg-two_loop_born-1"),
    ("0cf5a2e55da99411791d240a820ec366", "gg-two_loop_born-1"),
    ("03d24d5e579365973675dfdb14728450", "gg-two_loop_born-1"),
    ("09d61eb8e4f5d5d7225f895b9c4d5ddc", "gg-two_loop_born-1"),
    ("a62b38ef298233c7e26289ecd3eda508", "gg-two_loop_born-1"),
    ("ce52cf0e11b05319f8c81497bd4331d6", "gg-two_loop_born-1"),
    ("2ff5410a7c2a1b55ae06f0ea565aaefe", "gg-two_loop_born-1"),
    ("f56093aae4605b95ce043609657ce90a", "gg-two_loop_born-1"),
    ("ecc3843b6e08e92c7fb0a9d8f9fe66d5", "gg-two_loop_born-1"),
    ("83d7034efdfcfdb8666ffd5ab4aad6e1", "gg-two_loop_born-1"),
    ("9b36f5edf36ebc34b3812d2768e73f8d", "gg-two_loop_born-1"),
    ("4ab443a9142a815cdfdfb36c044d4d81", "gg-two_loop_born-1"),
    ("326ee1bc679f9be0b85a5cb95c943ad9", "gg-two_loop_born-1"),
    ("68730718beaacc3c28d7d9d2d2ff062d", "gg-two_loop_born-1"),
    ("30f196247e3cd90aaf3cca2af026d4c7", "gg-two_loop_born-1"),
    ("59ee82416b8d5df2ab1bea1e9bb29b3f", "gg-two_loop_born-1"),
    ("a9acab6c03d7de08baa4b9e9517e434d", "gg-two_loop_born-1"),
    ("b934c76dbab84b689fc2c5fe55a4fad5", "gg-two_loop_born-1"),
    ("94c61a7a16830f70be00e4dd6fbffc05", "gg-two_loop_born-1"),
    ("8d663e13a9015a78d7df2f0a0eb7a72d", "gg-two_loop_born-1"),
    ("6d2fd510b85c2b58c582daceb53dfcb5", "gg-two_loop_born-1"),
    ("4f629cce512e6fa09ed94b59f279ee65", "gg-two_loop_born-1"),
    ("467a7871bb92e8387a979858872794bd", "gg-two_loop_born-1"),
    ("276de598aa60f6e4d4e0abf757fbab8d", "gg-two_loop_born-1"),
    ("0bcfcd9868976817f9cbb4358dd70798", "gg-two_loop_born-0"),
    ("b8e1bb8164e0e9efa4c6b08ad1f4c414", "gg-two_loop_born-0"),
    ("52ada98544617065600bc953229d8826", "gg-two_loop_born-0"),
    ("c85968df7075ae715e0913c090549e62", "gg-two_loop_born-0"),
    ("37f2c1448d2e1dd51ba755828c0a9c66", "gg-two_loop_born-0"),
    ("047a1aa5dd8e340dd31e01326f52f882", "gg-two_loop_born-0"),
    ("d5eded39201a8c937e0f3fc986237f2c", "gg-two_loop_born-0"),
    ("5ecc13adac67b30f91a17a7992074108", "gg-two_loop_born-0"),
    ("be278c87d9a1f6a1b291a188030532fa", "gg-two_loop_born-0"),
    ("9863fa92ef3b83c9ecb0be6d79f99fb6", "gg-two_loop_born-0"),
    ("a4eddb4c96058ff12276c787a4e06ada", "gg-two_loop_born-0"),
    ("6b0a63109bf8f5ad90aeee37e94dc216", "gg-two_loop_born-0"),
    ("8144f3084ec0904e99ebc2567c42ac67", "gg-two_loop_born-0"),
    ("f0f9a9bfea98b8ca92270bab22f2cfdb", "gg-two_loop_born-0"),
    ("7cec7d283c944b3e8bcec869ce9d4bb7", "gg-two_loop_born-0"),
    ("30307056e9cca8aea2e83710f65c1b43", "gg-two_loop_born-0"),
    ("13d3fa2f34cc78ba80cf6143e224aaab", "gg-two_loop_born-0"),
    ("c77290882594c18696b26f50e6dc4277", "gg-two_loop_born-0"),
    ("7ae241360a364ddc35ac63e13ec58051", "gg-two_loop_born-0"),
    ("ac99cd1d55d8da0c0d2b91db40e71261", "gg-two_loop_born-0"),
    ("ce9d578fb0e86e8add18d72fc774efb7", "gg-two_loop_born-0"),
    ("7d0bb2ac6da0b462d974bb9b7722374f", "gg-two_loop_born-0"),
    ("a2dde3e7d866eb5a2a004d4066da2757", "gg-two_loop_born-0"),
    ("4446f10ae2b0e5cad63510b60bcceaf7", "gg-two_loop_born-0"),
    ("c634f0f00299eea22cd0b5ccc3b5b18f", "gg-two_loop_born-0"),
    ("d5e9ce8aecb3039aa0e81fad4d768f97", "gg-two_loop_born-0"),
    ("d602dcb31427f5fa6e114b6ff6196827", "gg-two_loop_born-0"),
    ("451f6d342ccecee615b6b2f8d0c3b387", "gg-two_loop_born-0"),
    ("e40e7b82fd85c099004db6f7815f5b3e", "gg-two_loop_born-0"),
    ("d1caccc817e25ba12319bf94f3927c1e", "gg-two_loop_born-0"),
    ("aee1c9558bf6ffed8396036ecc75d182", "gg-two_loop_born-0"),
    ("0050fdce775053ad75ce1a1e82f8bd4a", "gg-two_loop_born-0"),
    ("9cd6d947543ca8e75fd8a50f295b6d5c", "gg-two_loop_born-0"),
    ("99924bca273df84fba6a74353ab7a8bc", "gg-two_loop_born-0"),
    ("ca3931967681a4d0d73f919ee27266c1", "gg-two_loop_born-0"),
    ("3b1586da21d4cc680631ddb5c962f725", "gg-two_loop_born-0"),
    ("36f34396a63901cce94bce5607067f2d", "gg-two_loop_born-0"),
    ("7ae8fc185926534e42ee80e6bc2a90d3", "gg-two_loop_born-0"),
    ("0f54ca02e21a08f01fe280a5bca11a15", "gg-two_loop_born-0"),
    ("326b7cd41c9f67d04b16e3d630315ebd", "gg-two_loop_born-0"),
    ("679ed3d7bb3643381bb8b88a0eabbd8d", "gg-two_loop_born-0"),
    ("fb353f812dc7395c76856810331790d5", "gg-two_loop_born-0"),
    ("c845a6c3695311216816747b191a96f0", "gg-two_loop_born-0"),
    ("2306f4293c799f4ffaa27bcc22258cf6", "gg-two_loop_born-0"),
    ("b1c05dec4cdd5f0b496bae8a1b28bed2", "gg-two_loop_born-0"),
    ("95f730afd898a111cc54d551dd910a90", "gg-two_loop_born-0"),
    ("1ff185e37dd80b0f925171ecd6e488a6", "gg-two_loop_born-0"),
    ("d4fe57b0aacdee7bdf4673db121a5d72", "gg-two_loop_born-0"),
    ("7737bd44edc99165a44af29eda70ec86", "gg-two_loop_born-0"),
    ("b57aeb2152f8f87b047714eb3600f4dc", "gg-two_loop_born-0"),
    ("abb00f12ff8441317b2342832a353f3e", "gg-two_loop_born-0"),
    ("fd5261e7527de7e141c9a399e9997812", "gg-two_loop_born-0"),
    ("db6356373fb82bedd37e3ba6491b3546", "gg-two_loop_born-0"),
    ("7d5a7cc65d620c4d7dc58755c1b287d2", "gg-two_loop_born-0"),
    ("219ba88b0905cf29a79aab47f293679e", "gg-two_loop_born-0"),
    ("29431cdd9e90af955229cfc58bda0d0a", "gg-two_loop_born-0"),
    ("97861c40d5271c26e5c1594de7a7372d", "qqbar-two_loop_born-0"),
    ("5a95f52fc14620689fdc9b3eee23878f", "qqbar-two_loop_born-0"),
    ("06edf1c5a6241eb0f73c2e499e7d809f", "qqbar-two_loop_born-0"),
    ("1b282a0dcd219342cf73dfd7ae2dedc5", "qqbar-two_loop_born-0"),
    ("a111f7f30198e28484ff4fd1f52c18fb", "qqbar-two_loop_born-0"),
    ("2e89dfaaf6918d76ac1aeaa1ddb4ca2d", "qqbar-two_loop_born-0"),
    ("1892707460ebc024fef9b92b44e072ff", "qqbar-two_loop_born-0"),
    ("9af43cc231a1dd5200559b73de62e285", "qqbar-two_loop_born-0"),
    ("470731b8e2726f869a472e5847f9bae5", "qqbar-two_loop_born-0"),
    ("2078a7461389c646d5751e8afc0a73fd", "qqbar-two_loop_born-0"),
    ("ab04d9ef4e832692146a18aa4bf64e9d", "qqbar-two_loop_born-0"),
    ("80f7f9dae47bf780db247ac84fa17cb3", "qqbar-two_loop_born-0"),
]
GRAPHS = ["%s|%s" % k for k in KEYS]
PARTIAL = ["03d24d5e579365973675dfdb14728450|gg-two_loop_born-1", "09d61eb8e4f5d5d7225f895b9c4d5ddc|gg-two_loop_born-1"]
ORD = [-4, -3, -2, -1, 0]
VARIANTS = ["raw|mu=m_t", "exp|mu=m_t", "raw|mu^2=1GeV^2", "exp|mu^2=1GeV^2"]
MT_FR = Fr(3048725841497293, 2 ** 44)  # binary64(173.3)
assert float(MT_FR) == 173.3
PREC_BITS = 512
PRODUCER_SHA = "f27265762491891997e8a393f90312cb4ec1f154c9c52d5b69cb643b6d4704f7"
REVIEW_SHA = "91773c1d305ed946a35ae279e2e53a60e3a4e1b5df5125c04c0dc7dafaa5a9ff"
PREREG_SHA = "d5c841a30f039c7d38529af872b97da8536e6f4ea47e98d388097d4663dd388d"
BANK = "benchmarks/oracle/native_planar/bank-archived.json.gz"
BANK_SHA = "cfc2e965acc9192d443ccd86aec32c2522d52bee1206189f636139ee4260afdc"
CONV = "benchmarks/t1-family-born-values/fixtures/conventions.json"
BARE_LABEL = "bare Feynman-gauge single graph (not gauge invariant)"
SZ_LABEL = ("numerator verified word-by-word at one fresh prime (N1); the second prime (N2) by Schwartz-Zippel at 4 random rho points "
            "(pre-registered budget substitute)")
PARTIAL_LABEL = ("dashboard status before this batch: partial (earlier benchmark work on this graph exists, no released value): the release "
                 "supersedes it and should set the status explicitly")
CAL = {"D0128": "fe791035d566558a938cec76eeb61b07", "D0373": "f7e8afd040e723c079a0051e1c0e774d", "D0911": "d0fcf97adaefd300d477b1592f3c11d1"}
MOVES = {"not_started": "not_started -> complete (release with label)", "partial": "partial -> complete (release with label)"}
README_STATEMENTS = ["GAUGE-DEPENDENT SUBSET", "0 release, 96 release-with-label, 0 withhold", "(stable_id, cell)", "archived 500 GeV",
                     "1 TeV", "T2", "ZT2", "Schwartz-Zippel", "S3", "partial -> complete (release with label)",
                     "not_started -> complete (release with label)", "22", "44", "1.83e-15", "30 printed significant digits",
                     "gg-light-massless72", "7.3e-18", "python3 -B -I verify.py", "4 significant digits", "worker_directory",
                     "Claude Opus 5.5, fresh context, independent account", "catalogue-entry.json", "not committed"]
# private-string rules; the user and host names are matched by sha256 so that neither appears in this file
_L = "|".join(a + a for a in "CJOQLHAEPFGNIKBMD")
PRIV_RE = re.compile(("/sh" + "ared/|/ho" + "me/|/com" + "mon/|/t" + "mp/|/n" + "ix/|~" + "/|claude-acc" + "ount|native-camp" + "aign|"
                      "(?<![A-Za-z0-9_<])chec" + "ks/|quota-ch" + "eck|wck" + "ey|licen[cs]e.?key|"
                      "(?<![A-Za-z0-9])(" + _L + "|Ne" + "on)(?![A-Za-z0-9])|(?<![A-Za-z])(" + _L + ")(?=dump)|"
                      "(?<![A-Za-z0-9])(j" + "j|l" + "l|o" + "o|q" + "q)_|\\x40(?!bank\\b)[A-Za-z]").encode())
SUFFIX_RE = re.compile(rb"-([A-Za-z0-9]{8})\b")
NAME_SHA = {"c1122c588e9dfb7bbf72185c2c46ef2215a6c7a94c490e7b3f6b177acb9abedc", "f14cf9b862c9f0dc4f85d607dd0c97b3a987fe1e6b217167344a92f71852c1f0"}
WORD8_RE = re.compile(rb"[a-z]{8}")
BARE_RE = re.compile(r"(?<![A-Za-z0-9])D[0-9]{3,4}(?![0-9])(?! \[(?:gg|qqbar)-two_loop_born-[01]\])")


# ============================================================================================ helpers
def sha(b):
    return hashlib.sha256(b).hexdigest()


def private(b):
    if PRIV_RE.search(b):
        return True
    if any(hashlib.sha256(w).hexdigest() in NAME_SHA for w in set(WORD8_RE.findall(b.lower()))):
        return True
    return any(re.search(rb"[a-z]", m) and re.search(rb"[A-Z]", m) and re.search(rb"[0-9]", m) for m in SUFFIX_RE.findall(b))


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
        self.red = {c: self.jl(f"fixtures/reduction-{c}.json.gz") for c in ("m292_id", "m292_beam_heavy")}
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
def rebuild(ctx, g):
    if g in ctx._A:
        return ctx._A[g]
    gf = ctx.graphs[g]
    chart = gf["graph"]["chart"]
    R, words = ctx.rows[chart], ctx.red[chart]["words"]
    sign = Fr(-1) if ctx.flags.get("negate") else Fr(1)
    A, L1, missing = {}, {}, []
    for w, cs in gf["numerators"]["requests"]:
        k = "|".join(map(str, w))
        if k not in words:
            missing.append(k)
            continue
        P = [gauss(x) for x in cs]
        P = [(x[0] * sign, x[1] * sign) if ctx.flags.get("no_mt_division") else (x[0] * sign / MT_FR, x[1] * sign / MT_FR) for x in P]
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
        used.add(f"{row['label']}@{row['route']}")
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
    if pr["producer"]["sha256"] != PRODUCER_SHA or pr["review"]["sha256"] != REVIEW_SHA or pr["review_prereg"]["sha256"] != PREREG_SHA:
        bad.append("record pins")
    if rv["subject"]["sha256"] != PRODUCER_SHA or rv["preregistration"]["sha256"] != PREREG_SHA:
        bad.append("review subject or preregistration")
    if rv["verdict"]["summary"] != "0 release, 96 release-with-label, 0 withhold of 96" \
            or sorted("%s|%s" % (x["stable_id"], x["cell"]) for x in rv["graphs"]) != sorted(GRAPHS) \
            or {x["verdict"] for x in rv["graphs"]} != {"release-with-label"}:
        bad.append("review verdict")
    vt = {"%s|%s" % (x["id"], x["cell"]): x for x in rp["batchC"]["values_table"]}
    if sorted(vt) != sorted(GRAPHS):
        bad.append("producer values_table graph list")
    for g in GRAPHS:
        gf = ctx.graphs[g]
        if vt.get(g, {}).get("values_GeV-2") != gf["released_values_GeV-2"]:
            bad.append(f"{g}: released values are not the record's")
        po = gf["producer_output"]["values_GeV-2"]
        for v in VARIANTS:
            for n in map(str, ORD):
                q, a = po[v][n], gf["released_values_GeV-2"][v][n]
                if a != [q["value"], q["second_component_minus2ReS"], q["uncertainty"], q["complete"], q["compatible_with_zero"]]:
                    bad.append(f"{g}|{v}|{n}: record value differs from the contraction output")
    files = rp["batchC"]["files"]
    pf = ctx.prov["producer_and_reviewer_files_sha256"]
    for k in ("out/contract/C/batchC.json", "out/contract/C/config-batchC.json"):
        if pf.get("producer:" + k) != files[k]:
            bad.append(f"provenance pin {k}")
    if rp["worker_directory"] != "<withheld>":
        bad.append("worker_directory not withheld")
    out["records"] = {"pass": not bad, "compared": 6 + 2 * len(GRAPHS) * 21, "measured": {"failures": bad[:10]}}
    return bad


def check_public_inputs(ctx, out):
    ok_bank = sha(ctx.bank_b) == BANK_SHA == ctx.prov["public_inputs"][BANK]
    ok_conv = sha(ctx.conv_b) == ctx.prov["public_inputs"][CONV]
    bank_labels = {e["label"] for e in ctx.bank["labels"]}
    routes = {r["route"] for c in ctx.rows.values() for r in c.values()}
    used = set()
    for g in GRAPHS:
        used |= set(ctx.graphs[g]["producer_output"]["rows_used"])
    fams = sorted({re.sub(r"\[.*", "", u) for u in used})
    ok = ok_bank and ok_conv and routes <= {"bank"} and all(u.endswith("@bank") and u[:-5] in bank_labels for u in used)
    out["public_inputs"] = {"pass": ok, "compared": len(used) + 2,
                            "measured": {"bank_sha256": sha(ctx.bank_b), "bank_pinned": ok_bank, "conventions_pinned": ok_conv,
                                         "rows_used_by_batch": len(used), "row_families_used": fams,
                                         "all_rows_used_are_public_bank_rows": all(u.endswith("@bank") and u[:-5] in bank_labels for u in used),
                                         "basis_routes": sorted(routes)}}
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
            or sorted(x + "@bank" for x in q["rows_used"]) != sorted(ctx.graphs[g]["producer_output"]["rows_used"]) \
            or q["unavailable_rows_with_nonzero_coefficients"]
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
                              "measured": {"rule": "the reviewer's own contraction (pre-registered V): every value and second component within the combined uncertainty of the rebuild and the reviewer; completeness and rows equal",
                                           "failing_graphs": bad, "max_diff_over_combined_uncertainty": float("%.3g" % worst),
                                           "max_diff_over_series_max": float("%.3g" % worst_rel)}}
    return bad


def check_identity(ctx, out):
    bad = []
    vt = {"%s|%s" % (x["id"], x["cell"]): x for x in ctx.rec_prod["batchC"]["values_table"]}
    rg = {"%s|%s" % (x["stable_id"], x["cell"]): x for x in ctx.rec_rev["graphs"]}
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
                       ("producer record", (vt[g]["id"], vt[g]["cell"], vt[g]["name"], vt[g]["chart"])),
                       ("review record", (rg[g]["stable_id"], rg[g]["cell"], rg[g]["name"], rg[g]["chart"]))):
            if x != (sid, cell, name, chart):
                bad.append(f"{g}: {src}")
        if ig.get(g, {}).get("integral_family") != "M292c53ee32":
            bad.append(f"{g}: family")
    ids = [g for g in GRAPHS]
    if len(set(ids)) != len(ids) or ctx.identity["stable_id_collisions"]:
        bad.append("duplicate (stable_id, cell)")
    nclash = 0
    for g in GRAPHS:
        for c in ig.get(g, {}).get("display_name_clashes", []):
            nclash += 1
            if "%s|%s" % (c["other_stable_id"], c["other_cell"]) in GRAPHS or c["other_cell"] == g.split("|")[1]:
                bad.append(f"{g}: clash record")
    clashed = sum(1 for g in GRAPHS if ig.get(g, {}).get("display_name_clashes"))
    gen = sum(1 for g in GRAPHS if ig.get(g, {}).get("generator_internal_name_note"))
    st = {s: sorted(g for g in GRAPHS if ig.get(g, {}).get("dashboard_status_at_snapshot") == s) for s in ("partial", "not_started")}
    if clashed != 22 or gen != 44 or st["partial"] != sorted(PARTIAL) or len(st["not_started"]) != 94:
        bad.append("counts (clashes 22, generator names 44, partial 2, not_started 94)")
    percell = {c: sum(1 for g in GRAPHS if g.endswith("|" + c)) for c in CELLS}
    if percell != {"gg-two_loop_born-1": 28, "gg-two_loop_born-0": 56, "qqbar-two_loop_born-0": 12}:
        bad.append("per-cell counts")
    out["identity"] = {"pass": not bad, "compared": 5 * len(GRAPHS) + 4 + nclash,
                       "measured": {"failures": bad[:10], "per_cell": percell, "graphs_with_display_name_clashes": clashed,
                                    "graphs_with_generator_internal_name_notes": gen, "dashboard_partial": st["partial"],
                                    "dashboard_not_started": len(st["not_started"])}}
    return bad


def check_labels(ctx, out):
    bad = []
    rg = {"%s|%s" % (x["stable_id"], x["cell"]): x for x in ctx.rec_rev["graphs"]}
    only = ctx.rec_rev["checks"]["R"]["t2zt2_only_rows"]
    counts = {"bare": 0, "t2zt2": 0, "sz": 0, "partial": 0, "clash": 0, "generator_note": 0}
    for g in GRAPHS:
        sid, cell = g.split("|")
        t = ctx.table["graphs"].get(g)
        if t is None:
            bad.append(f"{g}: no release-table row")
            continue
        labs, chart = t["labels"], t["chart"]
        expect = 1
        if labs != rg[g]["labels"] or t["notes"] != ([rg[g]["note"]] if rg[g].get("note") else []):
            bad.append(f"{g}: labels or notes differ from the review")
        if labs[:1] == [BARE_LABEL]:
            counts["bare"] += 1
        else:
            bad.append(f"{g}: gauge label")
        fam = "T2" if chart == "m292_id" else "ZT2"
        mine = sorted({u[:-5] for u in ctx.graphs[g]["producer_output"]["rows_used"]} & set(only[chart]), key=lambda x: int(x.split("[")[1][:-1]))
        tl = [x for x in labs if x.startswith("uses master rows ")]
        if len(tl) == 1 and mine and tl[0] == "uses master rows %s reached only through the public bank %s" % (", ".join(mine), fam) + tl[0][len("uses master rows %s reached only through the public bank %s" % (", ".join(mine), fam)):] \
                and tl[0][len("uses master rows %s reached only through the public bank %s" % (", ".join(mine), fam)):].startswith(" with no second T1 contraction route"):
            counts["t2zt2"] += 1
            expect += 1
        else:
            bad.append(f"{g}: T2/ZT2-only row label (rows used: {mine})")
        s3 = rg[g]["checks"]["N_primes_word_by_word"] == 3
        if (SZ_LABEL in labs) == (not s3):
            counts["sz"] += SZ_LABEL in labs
            expect += SZ_LABEL in labs
        else:
            bad.append(f"{g}: Schwartz-Zippel label")
        part = ctx.identity["graphs"][g]["dashboard_status_at_snapshot"] == "partial"
        if (PARTIAL_LABEL in labs) == part:
            counts["partial"] += part
            expect += part
        else:
            bad.append(f"{g}: partial-status label")
        cl = ctx.identity["graphs"][g]["display_name_clashes"]
        cls = [x for x in labs if x.startswith("display name ")]
        want = ["display name %s also names a different graph in %s: identify by (stable_id, cell) = (%s, %s)" % (
            t["display_name"], " and ".join(sorted({c["other_cell"] for c in cl})), sid, cell)] if cl else []
        if cls == want:
            counts["clash"] += bool(cl)
            expect += bool(cl)
        else:
            bad.append(f"{g}: clash label")
        note = ctx.identity["graphs"][g]["generator_internal_name_note"]
        if (note is not None) != bool(t["notes"]) or (note and not (t["notes"][0] == note and "identify by stable_id" in note)):
            bad.append(f"{g}: generator-name note")
        counts["generator_note"] += bool(t["notes"])
        if len(labs) != expect:
            bad.append(f"{g}: unexpected extra label")
    if counts != {"bare": 96, "t2zt2": 96, "sz": 88, "partial": 2, "clash": 22, "generator_note": 44}:
        bad.append(f"label counts {counts}")
    out["labels"] = {"pass": not bad, "compared": 6 * len(GRAPHS) + 1,
                     "measured": {"counts": counts, "failures": bad[:10],
                                  "rule": "every graph carries exactly the independent review's labels: gauge label; the exact list of its T2/ZT2-only "
                                          "master rows (rows used by the graph that the review lists as having no T1 route); the Schwartz-Zippel note "
                                          "iff outside the pre-registered S3 set; the partial-status note iff partial at the snapshot; the clash label "
                                          "iff its display name names another graph in another cell; the generator-name note (not a label)"}}
    return bad


def check_release_table(ctx, out):
    bad = []
    t = ctx.table
    for g in GRAPHS:
        r = t["graphs"].get(g, {})
        if r.get("decision") != "release-with-label" or r.get("review_verdict") != "release-with-label":
            bad.append(g)
    pl = " ".join(t["package_labels"])
    if "GAUGE-DEPENDENT" not in pl or "archived 500 GeV" not in pl or "T2 or ZT2" not in pl:
        bad.append("package labels")
    p8 = ctx.rec_rev["checks"]["V"]["P8"]["vs_release_gg_light_massless72"]
    note = " ".join(t["package_notes"])
    rel = [p8[n]["max_diff_rel_to_largest_coefficient"] for n in CAL]
    if any(p8[n]["stable_id"] != i or "%s [gg-two_loop_born-1] (%s)" % (n, i) not in note for n, i in CAL.items()) \
            or any(x not in note for x in rel) or not max(float(x) for x in rel) <= 1.83e-15 or "<= 1.83e-15" not in note \
            or "30 printed significant digits" not in note:
        bad.append("P8 calibration note")
    moves = {}
    for g in GRAPHS:
        moves[MOVES[ctx.identity["graphs"][g]["dashboard_status_at_snapshot"]]] = moves.get(MOVES[ctx.identity["graphs"][g]["dashboard_status_at_snapshot"]], 0) + 1
    if moves != {MOVES["not_started"]: 94, MOVES["partial"]: 2}:
        bad.append("dashboard moves")
    out["release_table"] = {"pass": not bad, "compared": len(GRAPHS) + 3,
                            "measured": {"failures": bad, "release_with_label": sum(1 for g in GRAPHS if t["graphs"].get(g, {}).get("decision") == "release-with-label"),
                                         "dashboard_moves": moves, "p8_reviewer_max_rel_to_largest_coefficient": rel}}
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
    for need in ("README.md", "results.json", "verify.py", "fixtures/release-table.json"):
        if pref + need not in [s["path"] for s in srcs]:
            bad.append(f"missing {need}")
    out["catalogue"] = {"pass": not bad, "compared": len(srcs),
                        "measured": {"rule": "every source path is an existing FILE of this package (dashboard generation accepts blobs only), "
                                             "unique ids, revision left to the dashboard steward, no bare display name", "sources": len(srcs), "failures": bad}}
    return bad


def check_hygiene(ctx, out):
    hits, n = [], 0
    for rel in package_files(ctx):
        if rel == "results.json":
            continue
        n += 1
        if private(ctx.raw(rel)):
            hits.append(rel)
    out["hygiene"] = {"pass": not hits, "compared": n, "measured": {"files": n, "hits": hits,
                      "rule": "no private path, private checks tree, account label (also lower-case key or file forms), quota-receipt name, "
                              "worker-directory suffix, e-mail, user or host name (matched by sha256 of 8-letter words) in any file but results.json",
                      "note": "'@bank' (a master-row route suffix) is exempt from the at-sign rule"}}
    return hits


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


def controls(ctx):
    out = {}

    def ctl(name, target, change, must_fail, got, want):
        out[name] = {"target": target, "change": change, "check_that_must_fail": must_fail, "failures": got,
                     "failed_for_stated_reason": got == want}

    b1, b0, q0 = CELLS
    g1 = by_name(ctx, "D0992", b1)
    c = fresh(ctx, keep_A=False)
    c.graphs = dict(ctx.graphs)
    gf = copy.deepcopy(ctx.graphs[g1])
    words = ctx.red[gf["graph"]["chart"]]["words"]
    w = max((x for x in gf["numerators"]["requests"] if gauss(x[1][0]) != (0, 0)), key=lambda x: len(words.get("|".join(map(str, x[0])), [])))
    x = gauss(w[1][0])
    w[1][0] = f"{x[0] * Fr(1000001, 1000000)}+{x[1] * Fr(1000001, 1000000)}*I".replace("+-", "-")
    c.graphs[g1] = gf
    ctl("value_corrupt_one_numerator", [g1, "the request with the most reduction terms", "eps^0"], "x (1 + 1e-6)", "exact_coefficients, for that graph only",
        check_exact_coefficients(c, {}), [g1])
    g2 = by_name(ctx, "D240", q0)
    c = fresh(ctx, keep_A=False, no_mt_division=True)
    ctl("value_numerators_not_divided_by_m_t", g2, "P_w = coefficient (no division by binary64(173.3))", "exact_coefficients",
        check_exact_coefficients(c, {}, [g2]), [g2])
    g3 = by_name(ctx, "D0541", b0)
    c = fresh(ctx, keep_A=False, negate=True)
    ctl("sign_negate_numerators", g3, "every numerator times -1", "exact_coefficients and values",
        check_exact_coefficients(c, {}, [g3]) + check_values(c, {}, [g3]), [g3, g3])
    g4 = by_name(ctx, "D0399", b1)
    c = fresh(ctx, drop_root=True)
    ctl("value_drop_roots", g4, "every root_r -> 1", "values", check_values(c, {}, [g4]), [g4])
    g5 = by_name(ctx, "D0415", b1)
    c = fresh(ctx, gamma_factor=0)
    ctl("value_drop_exp_gamma", g5, "exp(2 gamma_E eps) -> 1", "values", check_values(c, {}, [g5]), [g5])
    g6 = by_name(ctx, "D428", q0)
    c = fresh(ctx, mu_power=1)
    ctl("value_one_loop_mu_factor", g6, "(mu^2/m_t^2)^eps instead of ^(2 eps)", "values", check_values(c, {}, [g6]), [g6])
    c = fresh(ctx, master_shift=("ZT2[7]", 0))
    users = [g for g in GRAPHS if "ZT2[7]@bank" in ctx.graphs[g]["producer_output"]["rows_used"]]
    ctl("value_perturb_one_bank_master", ["ZT2[7]", "weight 0", "Re"], "+ 1000 abs_error + 1e-20",
        "values, for exactly the graphs that use ZT2[7]", check_values(c, {}), users)
    g7 = by_name(ctx, "D1010", b1)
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
    # identity and clash controls
    ga, gb = by_name(ctx, "D0399", b1), by_name(ctx, "D0400", b1)
    c = fresh(ctx)
    c.identity = copy.deepcopy(ctx.identity)
    ig = c.identity["graphs"]
    ig[ga]["stable_id"], ig[gb]["stable_id"] = ig[gb]["stable_id"], ig[ga]["stable_id"]
    ctl("clash_swap_two_stable_ids", [ga, gb], "identity fixture ids swapped", "identity", check_identity(c, {}),
        [f"{ga}: identity", f"{gb}: identity"])
    gc = by_name(ctx, "D0409", b1)
    c = fresh(ctx)
    c.identity = copy.deepcopy(ctx.identity)
    clash = c.identity["graphs"][gc]["display_name_clashes"][0]
    clash["other_stable_id"], clash["other_cell"] = gc.split("|")
    ctl("clash_point_a_clash_at_this_graph", gc, "the clash partner recorded as this very (stable_id, cell)", "identity",
        check_identity(c, {}), [f"{gc}: clash record"])
    c = fresh(ctx)
    c.table = copy.deepcopy(ctx.table)
    c.table["graphs"]["D0409"] = c.table["graphs"].pop(gc)
    ctl("clash_bare_display_name_key", gc, "release-table row keyed by the bare display name 'D0409'", "identity",
        check_identity(c, {})[:1], ["release table: keys are not (stable_id|cell)"])
    # label controls
    gl = by_name(ctx, "D0401", b1)
    c = fresh(ctx)
    c.table = copy.deepcopy(ctx.table)
    c.table["graphs"][gl]["labels"] = [x for x in c.table["graphs"][gl]["labels"] if not x.startswith("display name ")]
    ctl("label_drop_clash_label", gl, "the clash label removed", "labels", check_labels(c, {})[:1], [f"{gl}: labels or notes differ from the review"])
    c = fresh(ctx)
    c.table = copy.deepcopy(ctx.table)
    c.rec_rev = copy.deepcopy(ctx.rec_rev)
    for obj in (c.table["graphs"][gl]["labels"], next(x for x in c.rec_rev["graphs"] if "%s|%s" % (x["stable_id"], x["cell"]) == gl)["labels"]):
        i = next(j for j, x in enumerate(obj) if x.startswith("uses master rows "))
        obj[i] = obj[i].replace("ZT2[7], ", "", 1).replace("T2[7], ", "", 1)
    ctl("label_t2zt2_row_list_dropped_row", gl, "one row removed from the T2/ZT2-only list in both the table and the review record",
        "labels", check_labels(c, {})[:1], [f"{gl}: T2/ZT2-only row label (rows used: %s)" % sorted(
            {u[:-5] for u in ctx.graphs[gl]["producer_output"]["rows_used"]} & set(ctx.rec_rev["checks"]["R"]["t2zt2_only_rows"][ctx.graphs[gl]["graph"]["chart"]]),
            key=lambda x: int(x.split("[")[1][:-1]))])
    c = fresh(ctx)
    c.table = copy.deepcopy(ctx.table)
    c.rec_rev = copy.deepcopy(ctx.rec_rev)
    for obj in (c.table["graphs"][gc]["labels"], next(x for x in c.rec_rev["graphs"] if "%s|%s" % (x["stable_id"], x["cell"]) == gc)["labels"]):
        obj.remove(PARTIAL_LABEL)
    ctl("label_drop_partial_status_note", gc, "the partial-status label removed from table and review record", "labels",
        check_labels(c, {})[:1], [f"{gc}: partial-status label"])
    # privacy and manifest controls
    c = fresh(ctx)
    c.override["records/review-preregistration.json"] = ctx.bytes("records/review-preregistration.json") + b" /ho" + b"me/someone/x"
    ctl("privacy_home_path_in_a_record", "records/review-preregistration.json", "a home-directory path appended", "hygiene",
        check_hygiene(c, {}), ["records/review-preregistration.json"])
    c = fresh(ctx)
    c.override["fixtures/identity.json"] = ctx.bytes("fixtures/identity.json").replace(b'"key"', b'"jj' + b'_key"', 1)
    ctl("privacy_lowercase_account_label_key", "fixtures/identity.json", "a key renamed '<label>_key'", "hygiene",
        check_hygiene(c, {}), ["fixtures/identity.json"])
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
    return {"schema": "pp-tth/m292c53ee32-b46-batchC/results/v1",
            "package": "M292c53ee32 (b46) batch C: 96 graphs in gg-two_loop_born-1 (28), gg-two_loop_born-0 (56), qqbar-two_loop_born-0 (12); "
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
