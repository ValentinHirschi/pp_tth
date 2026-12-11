"""Offline verifier of the T1 direct-chart sector-255 final five (D0055, D0056, D0540, D0935, D0936); standard library only.

    python3 -B -I verify.py            # all checks and negative controls; compares with results.json; exit code 0 = pass
    python3 -B -I verify.py --write    # regenerate results.json (release steward only)

From the shipped exact rational master coefficients A_r[o] (the producer's files, byte-identical after gunzip and pinned
by sha256), the shipped direct-chart master rows (111 rows x weights 0..4 with abs_error) and the rows-64/65 rotation
Q = M T^-1 (built here from the T1 root formulas at the direct chart, itself derived from the archived native
kinematics), it recomputes every value and every uncertainty of the 5 graphs x 4 blocks (raw/exp x mu = m_t /
mu^2 = 1 GeV^2) x 5 orders (eps^-4..eps^0) at 120 digits and requires agreement with the producer's 40-digit prints
within half a unit in the last printed place.  It also checks the released values (the prints unchanged, half-ulp
below u, intervals covering the rebuild), the raw/exp and mu relations on the prints, zero-consistent versus genuine
poles, the labels (verbatim from the authoritative corrected review), stable ids, cells and the display-name clashes,
the M50201ed2d8 closure, the catalogue entry, hygiene and the README; then runs negative controls, each of which must
make its stated check fail.  Private names are matched only through sha256 digests and generic patterns.
"""
import argparse
import ast
import copy
import gzip
import hashlib
import json
import math
import re
import sys
from decimal import Decimal as Dec, getcontext
from fractions import Fraction as Fr
from pathlib import Path

getcontext().prec = 120
HERE = Path(__file__).resolve().parent
GRAPHS = ["D0055", "D0056", "D0540", "D0935", "D0936"]
ZERO_POLES = ["D0055", "D0056", "D0935", "D0936"]
GENUINE_POLES = ["D0540"]
ORD = [-4, -3, -2, -1, 0]
SCALES = ("mu=m_t", "mu^2=1GeV^2")
MEAS = ("raw", "exp")
MT_FR = Fr(3048725841497293, 2 ** 44)  # binary64(173.3)
assert float(MT_FR) == 173.3
FAMILY = "M50201ed2d8"
IDS = {"D0055": "54ead8ff7622a19d8567576e1ee341a2", "D0056": "8cb12033448680bd7cf4a765b22086e6",
       "D0540": "f75b8dfad5b482c72626f3a2fc731054", "D0935": "e26bb2660b441d25e5fef862ae66dfea",
       "D0936": "4dbcee7904ba33e77d7ae9513a15d880"}
CELLS = {"D0055": "gg-two_loop_born-0", "D0056": "gg-two_loop_born-0", "D0540": "gg-two_loop_born-0",
         "D0935": "gg-two_loop_born-1", "D0936": "gg-two_loop_born-1"}
MOVES = {"D0055": "not_started -> complete (release with label)", "D0056": "not_started -> complete (release with label)",
         "D0540": "not_started -> complete (release with label)", "D0935": "partial -> complete (release with label)",
         "D0936": "partial -> complete (release with label)"}
CLASH = {"D0935": ("1cd50842a6a065774a58b77dc272b95e", "gg-two_loop_born-0"),
         "D0936": ("a21cf1c14167f7916e9a9cba4067f894", "gg-two_loop_born-0")}
PINS = {"producer_values": "fff811af5134fa041286e340fc987782ea222528dc611c76ba884a9a9ba9c48b",
        "producer_values_content": "820cb2a309b1974e83fe23486edf107dbdecda1e35198ebcc27583bbbae556a4",
        "producer_prereg": "39cdc8a698bf14e4b08d30cb9eaf7a2eebf9a818499cadaca81f7fdb43e95728",
        "review": "5acef9fd3e4e571639039abb3976deb527d11319c6cc9b1b2f28562a5b3dd8a1",
        "review_content": "860d336cd25922d8a50c0f3636aa32d1d394e7477ac7112629673f71979213f2",
        "review_superseded": "03c46f5bb0ace697524b39d8e875659cf2fc98a72fc3b1e982ba82e515ea35c7",
        "review_prereg": "c807dc82b0d415bce3fe94dd714ef66bf3d4fadccec4d7cc6fc5a8851d780ced",
        "masters_direct": "699dbc61896c9c798e7e7a0cbaf5f30498a0610f9460665927dacb31a0b47da3",
        "masters_fixture_s251_s255": "79e710988d2c655cdf99fc08e335e6231a95ee2028fc09853d2bfb2fd1c9bbf9"}
COEF_SHA = {"D0055": "962e6edded9106b3f5415d91db74c0931569f939f5fe2683d99b0c5350c1fdfd",
            "D0056": "d2987db8c6b57b9318ff54705785b2a9a216a9cbf65566436f6b3f8169a2eecc",
            "D0540": "512327b41e9df211e68790958af2bec0752c9925a46ccf00c504fda6bb1feeb1",
            "D0935": "a82cb1ec2152c4c2f8a5092e5aa47a6c6b839ff36af5cf1473b82cfa4ff0301b",
            "D0936": "d20c63bf39e90342439754fad61e8075d86a805db5db125b113e13bc102bb561"}
ROT_WORDS = {"D0055": 110, "D0056": 110, "D0540": 182, "D0935": 149, "D0936": 149}
# the six standard labels (opening words), the pole notes and the clash labels, verbatim in the reviewer's table
STD_LABELS = ["bare Feynman-gauge single graph (not gauge invariant)",
              "archived 500 GeV event only (direct chart)",
              "master integrals not re-derived by the reviewer (common mode",
              "reduction tables: the pilot / prod-direct / s254 tables",
              "rows 64/65 via Q = M T^-1",
              "numerators: exact-direct-s255.json, exact reconstruction confirmed on a fresh verification prime"]
ZERO_LABEL = "eps^-4..eps^-2 are zero within uncertainty (|v|/u <= 4e-6, |v| <= 6e-27 |eps^-1|): residual cancellation, treat as 0 +- u"
GENUINE_LABEL = "genuine poles eps^-4..eps^-2 (|v|/u >= 5e22)"
CLASH_LABEL = "display-name clash:"
README_STATEMENTS = ["131 / 131", "100%", FAMILY, "GAUGE-DEPENDENT SUBSET", "archived 500 GeV", "Q = M T^-1",
                     "half a unit in the last printed place", "40 significant digits", "release with label",
                     "Claude Opus 5.5, fresh context, independent account", "PASS-WITH-FINDINGS", "superseded",
                     "5acef9fd", "03c46f5b", "fff811af", "1cd50842a6a065774a58b77dc272b95e",
                     "a21cf1c14167f7916e9a9cba4067f894", "python3 -B -I verify.py", "not re-derived",
                     "not_started -> complete", "partial -> complete", "zero within uncertainty", "genuine poles"]
# ---- hygiene: forbidden private words are matched by sha256 only (no name literal in this file), plus generic patterns
WORD_SHA = {  # user, host, cluster and scheduler words
    "c1122c588e9dfb7bbf72185c2c46ef2215a6c7a94c490e7b3f6b177acb9abedc", "f14cf9b862c9f0dc4f85d607dd0c97b3a987fe1e6b217167344a92f71852c1f0",
    "aae4a1510591e53df0352a34b5b7090d39d59918f9a4ce62f4c6744fe3dda007", "bfb301b26ca5590c4cd741bea37c36d5b4e5fb92dc4880e8c89448bf82b2b94c",
    "1c13014e76da39bcfe59fdd27555720625591a4acbd0bcb85b9156b6e1f6a917", "9e343bcfba4cb6b971aa00376a9aa443d1a3c0487a73a4311d87163a9addf492",
    "57a4674dc1e772291c45d703d128ad13011e4dd769b1a756fea107431072de8a", "9822f98a7c35610041ccc27ef502ee91670d773bb020a4b4cf2e8229c26fb89a",
    "7d8f4efd71c08133a8c332b4dd3c9bbe0dc7cf9ec55351eb2cd9536ffb7dee8f", "35b5b4cea1f329d9716d48781aede7c38ae4efca52e61030672adf6ef8ed93cd",
    "530ba61cb91092870520bfb351babcf75eb3dc7640f166f103540d9f3aa1adbf"}
ROOT_SHA = {  # private filesystem roots and the untracked workspace root, when followed by a slash
    "a4d26868017c0ccffe2efe50944ef4211834660cca834c6e9f86dec6a88246fa", "4ea140588150773ce3aace786aeef7f4049ce100fa649c94fbbddb960f1da942",
    "92a5dc04bd6f9fb8f29f8066fed8a5c1e81bc59ad48a11283b63736867e4f2a8", "cf10d3eb4b80f1fdd74306ab6e6152f1822b19451b959eba448ba2d0b2beb22b",
    "a0745f7ed88cfac6058d1d4cfb57bc71127a28ad7c6756004142a90aab5ee99f", "961f787b0cd3443fbc7c456886ecd25749c0485c4ae9a02f10599b17dad9f944"}
COMPOUND_SHA = {  # campaign, quota-receipt and account compounds (hyphenated word pairs)
    "c404d882d3b139854a193520e50370cd3516417eeac3cec933547c4dd58da7b7", "d80211816271a3ca9c788e8be5c52c0e62c76b85f8eea3564d2860846641a928",
    "aa8fbffb101a9609892e1658cccd1d69b2e06f91a04dbeb448b9d3064481b8d7", "c1a8eaf79d52c03e4009a9bbb8d40aea616996d81ea23ecbdfc60a733e2add32"}
GENERIC = {
    "tilde_path": re.compile(rb"\x7e/"),
    "at_sign": re.compile(rb"\x40[A-Za-z0-9]"),
    "account_label": re.compile(rb"(?<![A-Za-z0-9])([A-Z])\1(?![A-Za-z0-9])"),
    "account_key_part": re.compile(rb"(?<![A-Za-z0-9])([a-z])\1_(?!tth)|_([a-z])\2(?![A-Za-z0-9])"),
    "job_id_8_digits": re.compile(rb"(?<![0-9A-Za-z./_-])[0-9]{8}(?![0-9A-Za-z/]|\.\.\.)"),
}
SUFFIX_RE = re.compile(rb"-([A-Za-z0-9]{8})\b")


# ============================================================================================ helpers
def sha(b):
    return hashlib.sha256(b).hexdigest()


def private_hits(b):
    out = []
    low = b.lower()
    if any(sha(w) in WORD_SHA for w in set(re.findall(rb"[a-z]+", low))):
        out.append("private_word")
    if any(sha(w) in ROOT_SHA for w in set(re.findall(rb"(?<![A-Za-z0-9_.-])([a-z]+)/", low))):
        out.append("private_root")
    pairs = set()
    for c in set(re.findall(rb"[a-z]+(?:-[a-z]+)+", low)):
        p = c.split(b"-")
        pairs.update(p[i] + b"-" + p[i + 1] for i in range(len(p) - 1))
    if any(sha(w) in COMPOUND_SHA for w in pairs):
        out.append("private_compound")
    out += [k for k, r in GENERIC.items() if r.search(b)]
    if any(re.search(rb"[a-z]", m) and re.search(rb"[A-Z]", m) and re.search(rb"[0-9]", m) for m in SUFFIX_RE.findall(b)):
        out.append("mixed_case_suffix")
    return out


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


def neg(z):
    return (-z[0], -z[1])


def csqrt(z, branch=1):
    """principal square root; a negative real radicand gives +i sqrt(-x)."""
    a, b = z
    if b == 0 and a < 0:
        return (Dec(0), branch * (-a).sqrt())
    if b == 0:
        return (branch * a.sqrt(), Dec(0))
    r = cabs(z)
    re_, im = ((r + a) / 2).sqrt(), ((r - a) / 2).sqrt()
    return (branch * re_, branch * (-im if b < 0 else im))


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
            return neg(x) if isinstance(node.op, ast.USub) else x
        if isinstance(node, ast.Name):
            return env[node.id]
        if isinstance(node, ast.Constant) and isinstance(node.value, int) and not isinstance(node.value, bool):
            return C(node.value)
        raise ValueError(f"node not allowed: {type(node).__name__}")
    return ev(ast.parse(text, mode="eval"))


def ulp(s):
    return Dec(10) ** Dec(s).as_tuple().exponent


def conv(x, c):
    """series x(eps) times exp(c eps), orders eps^-4..eps^0."""
    return {k: sum((x[j] * (c ** (k - j) if k > j else Dec(1)) / math.factorial(k - j) for j in ORD if j <= k), Dec(0)) for k in ORD}


def conv_tol(x_print, y_print, c):
    """rounding tolerance of y = conv(x, c) when both x and y are independently rounded prints."""
    return {k: ulp(y_print[str(k)]) / 2 + sum((abs(c) ** (k - j) / math.factorial(k - j)) * ulp(x_print[str(j)]) / 2
                                               for j in ORD if j <= k) for k in ORD}


def chart_from_native(native, perm):
    h, s, t13, t14, t23, t24 = native
    g = [[Fr(0)] * 4 for _ in range(4)]
    g[2][2] = g[3][3] = Fr(1)
    g[0][1] = s / 2
    g[0][2] = (1 - t13) / 2
    g[0][3] = (1 - t14) / 2
    g[1][2] = (1 - t23) / 2
    g[1][3] = (1 - t24) / 2
    g[2][3] = (h - s) / 2 - 1 + g[0][2] + g[0][3] + g[1][2] + g[1][3]
    for i in range(4):
        for j in range(i + 1, 4):
            g[j][i] = g[i][j]

    def dot(a, b):
        return sum(a[i] * b[j] * g[perm[i]][perm[j]] for i in range(4) for j in range(4))
    P1, P2, P3, P4, P5 = [0, 0, -1, 0], [-1, -1, 1, 1], [0, 0, 0, -1], [1, 0, 0, 0], [0, 1, 0, 0]
    return [2 * dot(P1, P2), 2 * dot(P2, P3), 2 * dot(P3, P4), 2 * dot(P4, P5), 2 * dot(P1, P5), Fr(1), dot(P2, P2)]


# ============================================================================================ context
class Ctx:
    def __init__(self, files):
        self.files = files  # rel path -> bytes (as on disk)
        self.flags = {}
        self._parsed = {}
        self._vals = {}
        self._roots = None

    def raw(self, rel):
        b = self.files[rel]
        return gzip.decompress(b) if rel.endswith(".gz") else b

    def j(self, rel):
        if rel not in self._parsed:
            self._parsed[rel] = json.loads(self.raw(rel))
        return self._parsed[rel]

    def coef(self, g):
        key = ("coef", g)
        if key not in self._parsed:
            d = self.j(f"fixtures/coefficients/{g}.json.gz")
            A = {r: {int(o): (Fr(v[0]), Fr(v[1])) for o, v in s.items()} for r, s in d["master_coefficients_exact"].items()}
            self._parsed[key] = A
        return self._parsed[key]

    def chart(self):
        ev = self.j("fixtures/conventions.json")["event"]
        return chart_from_native([Fr(x) for x in ev["native_h_s_t13_t14_t23_t24"]], [0, 1, 2, 3])

    def roots(self):
        if self._roots is None:
            names = ("v12", "v23", "v34", "v45", "v15", "mTsq", "qsq")
            env = {n: C(fdec(v)) for n, v in zip(names, self.chart())}
            out = {}
            for f in self.j("fixtures/conventions.json")["roots"]["formulas"]:
                x = ev_formula(f["python"], env)
                if f["kind"] == "principal_sqrt":
                    x = csqrt(x, -1 if self.flags.get("flip_branch") == f["name"] else 1)
                env[f["name"]] = out[f["name"]] = x
            self._roots = out
        return self._roots


def qmatrix(ctx, mode="standard"):
    """rows 64/65 stand-in rotation Q = M T^-1, T = [[sqrtN1, sqrtC1 sqrtN2], [sqrtN2, sqrtC1 sqrtN1]], M = [[2, 3], [3, 2]]."""
    rt = ctx.roots()
    n1, n2, c1 = rt["sqrtN1"], rt["sqrtN2"], rt["sqrtC1"]
    T = [[n1, cmul(c1, n2)], [n2, cmul(c1, n1)]]
    a, b = cmul(T[0][0], T[1][1]), cmul(T[0][1], T[1][0])
    det = (a[0] - b[0], a[1] - b[1])
    Ti = [[cdiv(T[1][1], det), cdiv(neg(T[0][1]), det)], [cdiv(neg(T[1][0]), det), cdiv(T[0][0], det)]]
    M = [[2, 3], [3, 2]]
    Q = [[(Ti[0][j][0] * M[i][0] + Ti[1][j][0] * M[i][1], Ti[0][j][1] * M[i][0] + Ti[1][j][1] * M[i][1]) for j in range(2)]
         for i in range(2)]
    if mode == "identity":  # the rotation omitted: stand-in rows treated as the canonical rows
        Q = [[C(1), C(0)], [C(0), C(1)]]
    elif mode == "transpose":
        Q = [[Q[j][i] for j in range(2)] for i in range(2)]
    elif mode == "drop":
        Q = [[C(0), C(0)], [C(0), C(0)]]
    return Q, det


def values(ctx, g):
    """rebuilt values and uncertainties (120-digit contraction of the shipped exact coefficients)."""
    if g in ctx._vals:
        return ctx._vals[g]
    A = ctx.coef(g)
    rt = ctx.roots()
    Q, _ = qmatrix(ctx, ctx.flags.get("rotation_mode", "standard"))
    mfix = ctx.j("fixtures/masters-direct-rows.json.gz")
    mrows, roots_of = mfix["rows"], mfix["root_of_row"]
    mcache = {}

    def master(r):
        if r not in mcache:
            ws = sorted(mrows[r], key=lambda x: x["weight"])
            assert [w["weight"] for w in ws] == [0, 1, 2, 3, 4]
            z = [C(Dec(x["re"]), Dec(x["im"])) for x in ws]
            ms = ctx.flags.get("master_shift")
            if ms and ms[0] == r:
                z[ms[1]] = (z[ms[1]][0] + Dec(ms[2]), z[ms[1]][1] + Dec(ms[2]))
            mcache[r] = (z, [Dec(x["abs_error"]) for x in ws])
        return mcache[r]
    S = {n: C(0) for n in ORD}
    L1 = {n: Dec(0) for n in ORD}
    B = {n: Dec(0) for n in ORD}
    for r, ser in A.items():
        if r in ("64", "65"):
            i = int(r) - 64
            parts = [(Q[i][m], master(str(64 + m))) for m in (0, 1)]
        else:
            rn = roots_of[r]
            rv = rt[rn] if rn else C(1)
            parts = [(cdiv(C(1), rv), master(r))]
        for o, av in ser.items():
            if av == (0, 0):
                continue
            ac = (fdec(av[0]), fdec(av[1]))
            aa = cabs(ac)
            for n in ORD:
                k = n - o
                if k < 0:
                    continue
                if k > 4:
                    raise AssertionError(f"{g}: weight {k} > 4 needed (row {r}, order {o})")
                for q, (z, e) in parts:
                    t = cmul(cmul(ac, q), z[k])
                    S[n] = (S[n][0] + t[0], S[n][1] + t[1])
                    L1[n] += cabs(t)
                    B[n] += aa * cabs(q) * e[k]
    mt = fdec(MT_FR)
    scale = 2 / ((16 * PI * PI) ** 2 * mt)
    L = ctx.flags.get("mu_power", 2) * (1 / (mt * mt)).ln()
    g2 = 2 * GAMMA * ctx.flags.get("gamma_factor", 1)
    raw_ = {n: scale * S[n][1] for n in ORD}
    rawb = {n: scale * (B[n] + Dec(2) ** -200 * L1[n]) for n in ORD}
    out = {}
    for sc in SCALES:
        r_, rb = (conv(raw_, L), conv(rawb, abs(L))) if sc == "mu^2=1GeV^2" else (raw_, rawb)
        out[sc] = {"raw": r_, "raw_uncertainty": rb, "exp": conv(r_, g2), "exp_uncertainty": conv(rb, g2)}
    ctx._vals[g] = out
    return out


def gfix(ctx, g):
    return ctx.j(f"fixtures/graphs/{g}.json")


def fmt(x):
    return float("%.4g" % x)


# ============================================================================================ checks
def check_manifest(ctx, out):
    lines = ctx.raw("MANIFEST.sha256").decode().splitlines()
    listed = {ln.split("  ", 1)[1]: ln.split("  ", 1)[0] for ln in lines if ln.strip()}
    files = set(ctx.files) - {"MANIFEST.sha256", "results.json"}
    mism = sorted(k for k, h in listed.items() if k in ctx.files and sha(ctx.files[k]) != h)
    unl, miss = sorted(files - set(listed)), sorted(set(listed) - files)
    content = ctx.j("fixtures/provenance.json")["shipped_content_sha256"]
    cbad = sorted(k for k, h in content.items() if k not in ctx.files or sha(ctx.raw(k)) != h)
    cpin = sorted(k for k, h in content.items() if h != COEF_SHA[k.split("/")[-1].split(".")[0]])
    ok = not (mism or unl or miss or cbad or cpin) and len(content) == len(GRAPHS)
    out["manifest"] = {"pass": ok, "compared": len(listed) + 2 * len(content),
                       "measured": {"files": len(listed), "mismatches": mism, "unlisted": unl, "missing": miss,
                                    "coefficient_content_hashes": len(content), "content_mismatches": cbad,
                                    "content_pins_differ_from_verifier": cpin,
                                    "results_json": "checked by regeneration, not by hash"}}


def check_records(ctx, out):
    bad = []
    pv = ctx.j("fixtures/provenance.json")
    rec = pv["records"]
    pairs = [("producer_values", "sha256", "producer_values"), ("producer_values", "content_sha256", "producer_values_content"),
             ("producer_prereg", "sha256", "producer_prereg"),
             ("review_authoritative_corrected", "sha256", "review"),
             ("review_authoritative_corrected", "content_sha256", "review_content"),
             ("review_superseded", "sha256", "review_superseded"), ("review_prereg", "sha256", "review_prereg")]
    for a, b, k in pairs:
        if rec[a][b] != PINS[k]:
            bad.append(f"provenance {a}.{b} != pinned {k}")
    if rec["review_authoritative_corrected"].get("authoritative") is not True or rec["review_superseded"].get("authoritative") is not False:
        bad.append("authoritative flags")
    if pv["producer_inputs"]["masters_direct"]["sha256"] != PINS["masters_direct"]:
        bad.append("masters_direct pin")
    if sha(ctx.files["fixtures/masters-direct-rows.json.gz"]) != PINS["masters_fixture_s251_s255"] or \
            pv["masters_fixture_sha256_in_benchmarks_t1_direct_chart_s251_s255"] != PINS["masters_fixture_s251_s255"]:
        bad.append("masters fixture is not the s251-s255 fixture")
    if pv["producer_inputs"]["exact_coefficients_sha256"] != COEF_SHA:
        bad.append("coefficient pins")
    rv = ctx.j("records/review-record-corrected.redacted.json")
    if rv["verdict"] != "PASS-WITH-FINDINGS":
        bad.append("review verdict")
    bc = rv["blocking_checks"]
    if len(bc) != 16 or not all(v is True for v in bc.values()):
        bad.append("review blocking checks not 16/16")
    if rv["content_sha256"]["value"] != PINS["review_content"]:
        bad.append("review record content_sha256")
    if rv["supersedes"]["sha256"] != PINS["review_superseded"]:
        bad.append("review does not supersede the first record")
    if rv["subject"]["values_record"]["sha256"] != PINS["producer_values"] or \
            rv["subject"]["values_record"]["content_sha256"] != PINS["producer_values_content"] or \
            rv["subject"]["producer_prereg_sha256"] != PINS["producer_prereg"]:
        bad.append("review subject pins")
    if rv["prereg"]["sha256"] != PINS["review_prereg"]:
        bad.append("review prereg pin")
    if not rv["failed_or_unmet_first"][0].startswith("none"):
        bad.append("review failed_or_unmet_first")
    vr = ctx.j("records/producer-values.redacted.json.gz")
    if vr["content_sha256"]["value"] != PINS["producer_values_content"]:
        bad.append("values record content_sha256")
    if vr["prereg"]["sha256"] != PINS["producer_prereg"]:
        bad.append("values record prereg pin")
    if not all(vr["checks"]["pass_summary"].values()):
        bad.append("producer pass summary")
    for g in GRAPHS:
        v = vr["values"][g]
        if v["values_GeV-2"] != gfix(ctx, g)["producer_values_GeV-2"]:
            bad.append(f"{g}: graph fixture producer values differ from the record")
        if v["exact_coefficients"]["sha256"] != COEF_SHA[g]:
            bad.append(f"{g}: record coefficient sha")
        if v["stable_id"] != IDS[g] or v["cell"] != CELLS[g]:
            bad.append(f"{g}: record identity")
        if v["words_reaching_rows_64_65"] != ROT_WORDS[g]:
            bad.append(f"{g}: words reaching rows 64/65")
    out["records"] = {"pass": not bad, "compared": len(pairs) + 14 + 4 * len(GRAPHS), "measured": {"failures": bad}}


def check_direct_chart(ctx, out):
    conv_ = ctx.j("fixtures/conventions.json")
    ch = [str(x) for x in ctx.chart()]
    m = ctx.j("fixtures/masters-direct-rows.json.gz")
    ok1 = ch == conv_["event"]["direct_chart_v12_v23_v34_v45_v15_mTsq_qsq"]
    ok2 = [Fr(x) for x in ch] == [Fr(x) for x in m["chart_v12_v23_v34_v45_v15_mt2_q2"]]
    ok3 = conv_["event"]["m_t_GeV"].endswith(f"{MT_FR.numerator}/{MT_FR.denominator}")
    out["direct_chart"] = {"pass": ok1 and ok2 and ok3, "compared": 3,
                           "measured": {"direct_chart_from_native": ch, "equals_conventions": ok1,
                                        "equals_master_transport_chart": ok2, "m_t_is_binary64_173.3": ok3}}


def check_rotation(ctx, out):
    Q, det = qmatrix(ctx)
    pv = ctx.j("fixtures/provenance.json")
    ref, py = pv["producer_Q_used_60_digits"], pv["producer_python_Q_reference"]

    def dmax(R):
        return max(cabs((Q[i][j][0] - Dec(R["Q"][i][j][0]), Q[i][j][1] - Dec(R["Q"][i][j][1]))) for i in range(2) for j in range(2))

    def ddet(R):
        return cabs((det[0] - Dec(R["det_T_spec_form"][0]), det[1] - Dec(R["det_T_spec_form"][1])))
    dq, dd, dqp, ddp = dmax(ref), ddet(ref), dmax(py), ddet(py)
    ok = dq <= Dec("1e-58") and dd <= Dec("1e-56") and dqp <= Dec("1e-54") and ddp <= Dec("1e-52")
    out["rotation"] = {"pass": ok, "compared": 10,
                       "measured": {"rule": "|Q - producer's 60-digit Q_used| <= 1e-58 per entry, |det T - producer's| <= 1e-56; against the producer's ~55-decimal python reference print: <= 1e-54 / 1e-52",
                                    "max_abs_dQ_vs_Q_used": fmt(dq), "abs_ddet_T_vs_Q_used": fmt(dd),
                                    "max_abs_dQ_vs_python_reference": fmt(dqp), "abs_ddet_T_vs_python_reference": fmt(ddp)}}


def check_coefficients(ctx, out):
    bad, n, nz, stats = [], 0, 0, {}
    mroots = ctx.j("fixtures/masters-direct-rows.json.gz")["root_of_row"]
    for g in GRAPHS:
        d = ctx.j(f"fixtures/coefficients/{g}.json.gz")
        A = ctx.coef(g)
        if d["graph"] != g or d["graph_id"] != IDS[g]:
            bad.append(f"{g}: graph / graph_id")
        if sorted(A, key=int) != [str(r) for r in range(1, 112)]:
            bad.append(f"{g}: rows are not 1..111")
        for r, s in A.items():
            if not set(s) <= set(ORD):
                bad.append(f"{g}: row {r} orders {sorted(s)}")
            n += len(s)
            nz += sum(1 for v in s.values() if v != (0, 0))
        rr = {k: v for k, v in d["root_of_row"].items() if k not in ("64", "65")}
        if rr != {k: v for k, v in mroots.items() if k not in ("64", "65")} or d["root_of_row"]["64"] != d["root_of_row"]["65"]:
            bad.append(f"{g}: root_of_row")
        if d["words_reaching_rows_64_65"] != ROT_WORDS[g] or not any(v != (0, 0) for r in ("64", "65") for v in A[r].values()):
            bad.append(f"{g}: rows 64/65 not reached as recorded")
        mino = min(o for s in A.values() for o, v in s.items() if v != (0, 0))
        stats[g] = {"entries": sum(len(s) for s in A.values()), "nonzero": sum(1 for s in A.values() for v in s.values() if v != (0, 0)),
                    "min_order": mino, "words_reaching_rows_64_65": d["words_reaching_rows_64_65"]}
        if gfix(ctx, g)["exact_coefficients"]["content_sha256"] != COEF_SHA[g]:
            bad.append(f"{g}: graph fixture coefficient pin")
    out["coefficients"] = {"pass": not bad, "compared": n, "measured": {"nonzero_entries": nz, "per_graph": stats, "failures": bad}}


def check_values(ctx, out):
    worst_v, worst_u, bad, n = Dec(0), Dec(0), [], 0
    for g in GRAPHS:
        v = values(ctx, g)
        p = gfix(ctx, g)["producer_values_GeV-2"]
        for sc in SCALES:
            for m in MEAS:
                for kind, key in ((m, "v"), (m + "_uncertainty", "u")):
                    for o in ORD:
                        s = p[sc][kind][str(o)]
                        d = abs(v[sc][kind][o] - Dec(s)) / ulp(s)
                        n += 1
                        if key == "v":
                            worst_v = max(worst_v, d)
                        else:
                            worst_u = max(worst_u, d)
                        if d > Dec("0.5"):
                            bad.append(f"{g} {sc} {kind} eps^{o}: {fmt(d)} ulp")
    out["values"] = {"pass": not bad, "compared": n,
                     "measured": {"rule": "|rebuild - producer 40-digit print| <= 0.5 unit in the last printed place, every value and uncertainty",
                                  "worst_value_ulp": fmt(worst_v), "worst_uncertainty_ulp": fmt(worst_u),
                                  "failures": bad[:20], "n_failures": len(bad)}}


def check_release(ctx, out):
    bad, n, cover = [], 0, Dec(0)
    rt = ctx.j("fixtures/release-table.json")
    for g in GRAPHS:
        f = gfix(ctx, g)
        if f["released_values_GeV-2"] != f["producer_values_GeV-2"]:
            bad.append(f"{g}: released != producer prints")
        if f["decision"] != "release-with-label":
            bad.append(f"{g}: decision")
        v = values(ctx, g)
        rel = f["released_values_GeV-2"]
        for sc in SCALES:
            for m in MEAS:
                for o in ORD:
                    n += 1
                    s, us = rel[sc][m][str(o)], rel[sc][m + "_uncertainty"][str(o)]
                    u = Dec(us)
                    if len(Dec(s).as_tuple().digits) != 40 or len(Dec(us).as_tuple().digits) != 40:
                        bad.append(f"{g} {sc} {m} eps^{o}: not 40 significant digits")
                    if not ulp(s) / 2 < u:
                        bad.append(f"{g} {sc} {m} eps^{o}: half-ulp not below u")
                    r = abs(Dec(s) - v[sc][m][o]) / u
                    cover = max(cover, r)
                    if r > 1:
                        bad.append(f"{g} {sc} {m} eps^{o}: interval does not cover the rebuild")
    if [x["display_name"] for x in rt["graphs"]] != GRAPHS or any(x["decision"] != "release-with-label" for x in rt["graphs"]):
        bad.append("release table decisions")
    out["release"] = {"pass": not bad, "compared": n,
                      "measured": {"released_equals_producer_prints": not any("released !=" in b for b in bad),
                                   "max_abs_released_minus_rebuild_over_u": fmt(cover), "failures": bad[:20]}}


def check_relations(ctx, out):
    L = 2 * (1 / (fdec(MT_FR) ** 2)).ln()
    g2 = 2 * GAMMA
    bad, n, worst = [], 0, Dec(0)
    for g in GRAPHS:
        p = gfix(ctx, g)["released_values_GeV-2"]
        rel = [(("mu=m_t", "raw"), ("mu=m_t", "exp"), g2, g2), (("mu^2=1GeV^2", "raw"), ("mu^2=1GeV^2", "exp"), g2, g2),
               (("mu=m_t", "raw"), ("mu^2=1GeV^2", "raw"), L, abs(L)), (("mu=m_t", "exp"), ("mu^2=1GeV^2", "exp"), L, abs(L))]
        for (s1, m1), (s2, m2), cv, cu in rel:
            for suf, c in (("", cv), ("_uncertainty", cu)):
                x = {o: Dec(p[s1][m1 + suf][str(o)]) for o in ORD}
                y = conv(x, c)
                tol = conv_tol(p[s1][m1 + suf], p[s2][m2 + suf], c)
                for o in ORD:
                    n += 1
                    d = abs(y[o] - Dec(p[s2][m2 + suf][str(o)]))
                    worst = max(worst, d / tol[o])
                    if d > tol[o]:
                        bad.append(f"{g} {s1}/{m1} -> {s2}/{m2}{suf} eps^{o}")
    out["relations"] = {"pass": not bad, "compared": n,
                        "measured": {"rule": "exp = exp(2 gamma_E eps) raw and mu^2 = 1 GeV^2 = exp(2 eps ln(1/m_t^2)) x mu = m_t (uncertainties with |ln|), on the printed strings, within the propagated half-ulp rounding of the prints",
                                     "worst_diff_over_rounding_tolerance": fmt(worst), "failures": bad[:20]}}


def check_poles(ctx, out):
    bad, meas, n = [], {}, 0
    for g in GRAPHS:
        p = gfix(ctx, g)["released_values_GeV-2"]
        labels = gfix(ctx, g)["labels"]
        rmax, rmin, emax = Dec(0), None, Dec(0)
        for sc in SCALES:
            for m in MEAS:
                for o in (-4, -3, -2):
                    n += 1
                    v, u = abs(Dec(p[sc][m][str(o)])), Dec(p[sc][m + "_uncertainty"][str(o)])
                    rmax = max(rmax, v / u)
                    rmin = v / u if rmin is None else min(rmin, v / u)
                    emax = max(emax, v / abs(Dec(p[sc][m]["-1"])))
        meas[g] = {"max_abs_v_over_u_eps-4..-2": fmt(rmax), "min_abs_v_over_u_eps-4..-2": fmt(rmin),
                   "max_abs_v_over_abs_eps-1": fmt(emax)}
        rref = min(abs(Dec(p["mu=m_t"]["raw"][str(o)])) / Dec(p["mu=m_t"]["raw_uncertainty"][str(o)]) for o in (-4, -3, -2))
        meas[g]["min_abs_v_over_u_raw_mu=m_t"] = fmt(rref)
        zero = rmax <= Dec("4e-6") and emax <= Dec("6e-27")
        genuine = rref >= Dec("4.9e22") and rmin >= Dec("1e22")
        if g in ZERO_POLES and not (zero and ZERO_LABEL in labels and GENUINE_LABEL not in labels):
            bad.append(f"{g}: expected zero-consistent poles with the zero label")
        if g in GENUINE_POLES and not (genuine and GENUINE_LABEL in labels and ZERO_LABEL not in labels):
            bad.append(f"{g}: expected genuine poles with the genuine-poles label")
    out["poles"] = {"pass": not bad, "compared": n,
                    "measured": {"rule": "zero-consistent: |v|/u <= 4e-6 and |v| <= 6e-27 |eps^-1| at eps^-4..eps^-2 in all 4 blocks (D0055, D0056, D0935, D0936); genuine (D0540): |v|/u >= 4.9e22 in raw mu = m_t (the reviewer's block; the label's 5e22 rounds the measured 4.98e22) and >= 1e22 in all 4 blocks; labels match",
                                 "per_graph": meas, "failures": bad}}


def check_labels(ctx, out):
    bad, n = [], 0
    rt = {x["display_name"]: x for x in ctx.j("fixtures/release-table.json")["graphs"]}
    rv = {x["graph"]: x for x in ctx.j("records/review-record-corrected.redacted.json")["release_table_for_the_release_steward"]}
    orig = ctx.j("fixtures/provenance.json")["original_label_list_sha256"]
    for g in GRAPHS:
        labs = rt[g]["labels"]
        n += len(labs)
        if labs != gfix(ctx, g)["labels"] or labs != rv[g]["labels"]:
            bad.append(f"{g}: labels differ between release table, graph fixture and the review record")
        if sha(json.dumps(labs, ensure_ascii=False).encode()) != orig[g] or rt[g]["label_list_sha256"] != orig[g]:
            bad.append(f"{g}: labels not verbatim (sha256 of the original label list)")
        for s in STD_LABELS:
            if sum(1 for x in labs if x.startswith(s)) != 1:
                bad.append(f"{g}: standard label missing: {s}")
        want = 8 if g in CLASH else 7
        if len(labs) != want:
            bad.append(f"{g}: {len(labs)} labels, expected {want}")
        cl = [x for x in labs if x.startswith(CLASH_LABEL)]
        if g in CLASH:
            oid, ocell = CLASH[g]
            if len(cl) != 1 or oid not in cl[0] or ocell not in cl[0] or IDS[g] not in cl[0] or CELLS[g] not in cl[0]:
                bad.append(f"{g}: display-name clash label missing or incomplete")
        elif cl:
            bad.append(f"{g}: unexpected clash label")
    out["labels"] = {"pass": not bad, "compared": n, "measured": {"failures": bad}}


def check_identity(ctx, out):
    bad = []
    ident = ctx.j("fixtures/identity.json")
    rt = {x["display_name"]: x for x in ctx.j("fixtures/release-table.json")["graphs"]}
    for g in GRAPHS:
        gr = gfix(ctx, g)["graph"]
        srcs = [(gr["stable_id"], gr["cell"]), (rt[g]["stable_id"], rt[g]["cell"]),
                (ident["graphs"][g]["stable_id"], ident["graphs"][g]["cell"]),
                (ctx.j(f"fixtures/coefficients/{g}.json.gz")["graph_id"], CELLS[g])]
        if any(s != (IDS[g], CELLS[g]) for s in srcs):
            bad.append(f"{g}: stable id / cell differ from the pinned identity")
        if gr["integral_family"] != FAMILY or rt[g]["integral_family"] != FAMILY:
            bad.append(f"{g}: family")
        if ident["graphs"][g]["move"] != MOVES[g] or rt[g]["dashboard_move"] != MOVES[g]:
            bad.append(f"{g}: dashboard move")
    if len(set(IDS.values())) != len(GRAPHS):
        bad.append("stable ids not distinct")
    for g, (oid, ocell) in CLASH.items():
        c = ident["display_name_clashes"].get(g, {})
        dc = rt[g].get("display_name_clash", {})
        if c.get("other_stable_id") != oid or c.get("other_cell") != ocell or dc.get("other_stable_id") != oid:
            bad.append(f"{g}: clash record")
        if oid in IDS.values() or ocell == CELLS[g]:
            bad.append(f"{g}: clash would be ambiguous")
    if set(ident["display_name_clashes"]) != set(CLASH):
        bad.append("clash set")
    out["identity"] = {"pass": not bad, "compared": 6 * len(GRAPHS) + 4 * len(CLASH),
                       "measured": {"key": "(stable_id, cell)", "failures": bad}}


def check_closure(ctx, out):
    bad = []
    fc = ctx.j("fixtures/identity.json")["family_closure"]
    snap = fc["at_snapshot"]
    statuses = {g: ctx.j("fixtures/identity.json")["graphs"][g]["dashboard_status_at_snapshot"] for g in GRAPHS}
    if fc["integral_family"] != FAMILY or fc["graphs_assigned"] != 131 or sum(snap.values()) != 131:
        bad.append("family size")
    if snap.get("complete") != 126 or snap.get("not_started") != sum(1 for s in statuses.values() if s == "not_started") or \
            snap.get("partial") != sum(1 for s in statuses.values() if s == "partial"):
        bad.append("snapshot counts do not match the 5 open graphs")
    if sorted(fc["open_at_snapshot"]) != GRAPHS:
        bad.append("open set")
    after = fc["after_this_release"]
    if (after["complete"], after["open"], after["of"], after["percent"]) != (snap["complete"] + len(GRAPHS), 0, 131, 100):
        bad.append("after-release counts")
    rc = ctx.j("records/review-record-corrected.redacted.json")["closure"]
    if rc["family"] != FAMILY or rc["after"] != {"complete": 131, "open": 0, "of": 131} or rc["before"] != snap:
        bad.append("reviewer closure record disagrees")
    out["closure"] = {"pass": not bad, "compared": 6,
                      "measured": {"family": FAMILY, "before": snap, "after": f"{after['complete']} / {after['of']}", "failures": bad}}


def check_catalogue(ctx, out):
    cat = ctx.j("catalogue-entry.json")
    bad = []
    ids = [s["id"] for s in cat["sources"]]
    if len(set(ids)) != len(ids):
        bad.append("duplicate ids")
    pre = "benchmarks/" + HERE.name + "/"
    for s in cat["sources"]:
        p = s["path"]
        if not p.startswith(pre) or (p[len(pre):] not in ctx.files and p[len(pre):] != "results.json"):
            bad.append(f"not a shipped file: {p}")
        if s.get("revision") is not None:
            bad.append(f"revision set in-package: {p}")
    need = {pre + x for x in ("README.md", "fixtures/release-table.json", "results.json", "verify.py")}
    if not need <= {s["path"] for s in cat["sources"]}:
        bad.append("README, release table, results.json and verify.py must be listed")
    out["catalogue"] = {"pass": not bad, "compared": len(ids), "measured": {"sources": len(ids), "failures": bad}}


def check_hygiene(ctx, out):
    hits = {}
    for k in sorted(ctx.files):
        h = private_hits(ctx.raw(k))
        if h:
            hits[k] = h
    out["hygiene"] = {"pass": not hits, "compared": len(ctx.files),
                      "measured": {"rule": "no private word / root / compound (sha256 digests), no tilde path, at-sign, two-letter account label or key part, 8-digit job id, mixed-case worker suffix",
                                   "files_scanned": len(ctx.files), "hits": hits}}


def check_readme(ctx, out):
    t = ctx.raw("README.md").decode()
    miss = [s for s in README_STATEMENTS if s not in t]
    miss += [f"{g} {IDS[g]}" for g in GRAPHS if g not in t or IDS[g] not in t]
    out["readme"] = {"pass": not miss, "compared": len(README_STATEMENTS) + len(GRAPHS), "measured": {"missing": miss}}


CHECKS = [check_manifest, check_records, check_direct_chart, check_rotation, check_coefficients, check_values,
          check_release, check_relations, check_poles, check_labels, check_identity, check_closure, check_catalogue,
          check_hygiene, check_readme]


def run_checks(ctx):
    out = {}
    for c in CHECKS:
        c(ctx, out)
    return out


# ============================================================================================ negative controls
def _set_json(ctx, rel, fn):
    d = copy.deepcopy(ctx.j(rel))
    fn(d)
    ctx._parsed[rel] = d


def c_mutate_coefficient(ctx):
    A = copy.deepcopy(ctx.coef("D0540"))
    re_, im = A["12"][-1]
    A["12"][-1] = (re_, im + Fr(1, 10 ** 6))
    ctx._parsed[("coef", "D0540")] = A


def c_omit_q_rotation(ctx):
    ctx.flags["rotation_mode"] = "identity"


def c_drop_rows_64_65(ctx):
    ctx.flags["rotation_mode"] = "drop"


def c_transpose_q(ctx):
    ctx.flags["rotation_mode"] = "transpose"


def c_swap_graph_ids(ctx):
    def f(d, other):
        d["graph"]["stable_id"] = IDS[other]
    a, b = copy.deepcopy(gfix(ctx, "D0935")), copy.deepcopy(gfix(ctx, "D0936"))
    f(a, "D0936")
    f(b, "D0935")
    ctx._parsed["fixtures/graphs/D0935.json"], ctx._parsed["fixtures/graphs/D0936.json"] = a, b


def c_corrupt_file_hash(ctx):
    rel = "fixtures/coefficients/D0055.json.gz"
    raw = bytearray(gzip.decompress(ctx.files[rel]))
    i = raw.index(b"/")
    raw[i - 1] = ord("1") if raw[i - 1] != ord("1") else ord("3")
    ctx.files = dict(ctx.files)
    ctx.files[rel] = gzip.compress(bytes(raw), mtime=0)


def c_wrong_root_branch(ctx):
    ctx.flags["flip_branch"] = "sqrtG3"


def c_wrong_sheet_sqrtN1(ctx):
    ctx.flags["flip_branch"] = "sqrtN1"


def c_perturb_master_row_65(ctx):
    ctx.flags["master_shift"] = ("65", 2, "1e-20")


def c_drop_exp_gamma(ctx):
    ctx.flags["gamma_factor"] = 0


def c_one_loop_mu_factor(ctx):
    ctx.flags["mu_power"] = 1


def c_change_released_value(ctx):
    def f(d):
        s = d["released_values_GeV-2"]["mu=m_t"]["raw"]["0"]
        d["released_values_GeV-2"]["mu=m_t"]["raw"]["0"] = s[:-6] + ("1" if s[-6] != "1" else "2") + s[-5:]
    _set_json(ctx, "fixtures/graphs/D0936.json", f)


def c_shrink_released_uncertainty(ctx):
    def f(d):
        u = d["released_values_GeV-2"]["mu^2=1GeV^2"]["exp_uncertainty"]["-1"]
        d["released_values_GeV-2"]["mu^2=1GeV^2"]["exp_uncertainty"]["-1"] = "1" + u[1:u.index("e")] + "e-60"
        d["producer_values_GeV-2"] = copy.deepcopy(d["released_values_GeV-2"])
    _set_json(ctx, "fixtures/graphs/D0055.json", f)


def c_break_exp_relation(ctx):
    def f(d):
        for blk in ("released_values_GeV-2", "producer_values_GeV-2"):
            s = d[blk]["mu=m_t"]["exp"]["-1"]
            d[blk]["mu=m_t"]["exp"]["-1"] = s[:-6] + ("7" if s[-6] != "7" else "8") + s[-5:]
    _set_json(ctx, "fixtures/graphs/D0056.json", f)


def c_drop_clash_label(ctx):
    for rel in ("fixtures/release-table.json",):
        def f(d):
            for x in d["graphs"]:
                if x["display_name"] == "D0936":
                    x["labels"] = [l for l in x["labels"] if not l.startswith(CLASH_LABEL)]
        _set_json(ctx, rel, f)


def c_swap_pole_labels(ctx):
    def f(d, new):
        d["labels"] = [new if l in (ZERO_LABEL, GENUINE_LABEL) else l for l in d["labels"]]
    a, b = copy.deepcopy(gfix(ctx, "D0055")), copy.deepcopy(gfix(ctx, "D0540"))
    f(a, GENUINE_LABEL)
    f(b, ZERO_LABEL)
    ctx._parsed["fixtures/graphs/D0055.json"], ctx._parsed["fixtures/graphs/D0540.json"] = a, b


def c_clash_cell_collapsed(ctx):
    def f(d):
        d["display_name_clashes"]["D0935"]["other_cell"] = CELLS["D0935"]
    _set_json(ctx, "fixtures/identity.json", f)


def c_superseded_review_as_verdict(ctx):
    def f(d):
        d["records"]["review_authoritative_corrected"]["sha256"] = PINS["review_superseded"]
    _set_json(ctx, "fixtures/provenance.json", f)


def c_closure_miscount(ctx):
    def f(d):
        d["family_closure"]["after_this_release"]["complete"] = 130
    _set_json(ctx, "fixtures/identity.json", f)


def c_directory_in_catalogue(ctx):
    def f(d):
        d["sources"].append({"id": "x", "title": "x", "path": "benchmarks/" + HERE.name + "/fixtures/graphs", "revision": None})
    _set_json(ctx, "catalogue-entry.json", f)


def c_private_strings_in_record(ctx):
    rel = "records/review-record-corrected.redacted.json"
    job = str(2 * 10 ** 7 + 4858158).encode()
    lab = chr(74).encode() * 2
    ctx.files = dict(ctx.files)
    ctx.files[rel] = ctx.files[rel].replace(b'"verdict":', b'"note": "job ' + job + b" by " + lab + b' \x40example",\n "verdict":', 1)


def c_readme_without_closure(ctx):
    ctx.files = dict(ctx.files)
    ctx.files["README.md"] = ctx.files["README.md"].replace(b"131 / 131", b"130 / 131")


CONTROLS = [
    ("mutate_one_exact_coefficient", c_mutate_coefficient, "values"),
    ("omit_Q_rotation_rows_64_65", c_omit_q_rotation, "values"),
    ("drop_rows_64_65", c_drop_rows_64_65, "values"),
    ("transpose_Q", c_transpose_q, "values"),
    ("wrong_root_branch_sqrtG3", c_wrong_root_branch, "values"),
    ("wrong_sheet_sqrtN1", c_wrong_sheet_sqrtN1, "rotation"),
    ("perturb_master_row_65_by_1e-20", c_perturb_master_row_65, "values"),
    ("drop_exp_gamma", c_drop_exp_gamma, "values"),
    ("one_loop_mu_factor", c_one_loop_mu_factor, "values"),
    ("swap_two_stable_ids", c_swap_graph_ids, "identity"),
    ("corrupt_one_coefficient_file", c_corrupt_file_hash, "manifest"),
    ("change_one_released_value", c_change_released_value, "release"),
    ("shrink_one_released_uncertainty", c_shrink_released_uncertainty, "release"),
    ("break_the_exp_relation_in_the_prints", c_break_exp_relation, "relations"),
    ("drop_the_D0936_clash_label", c_drop_clash_label, "labels"),
    ("swap_zero_and_genuine_pole_labels", c_swap_pole_labels, "poles"),
    ("collapse_the_D0935_clash_cell", c_clash_cell_collapsed, "identity"),
    ("superseded_review_as_verdict", c_superseded_review_as_verdict, "records"),
    ("closure_miscount", c_closure_miscount, "closure"),
    ("directory_in_catalogue", c_directory_in_catalogue, "catalogue"),
    ("private_strings_in_a_record", c_private_strings_in_record, "hygiene"),
    ("readme_without_the_closure_statement", c_readme_without_closure, "readme"),
]


def load_files():
    return {str(p.relative_to(HERE)): p.read_bytes() for p in sorted(HERE.rglob("*"))
            if p.is_file() and "__pycache__" not in p.parts}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--write", action="store_true")
    a = ap.parse_args()
    files = load_files()
    base = Ctx(files)
    checks = run_checks(base)
    controls = []
    for name, fn, stated in CONTROLS:
        ctx = Ctx(base.files)
        ctx._parsed = dict(base._parsed)
        if fn not in (c_omit_q_rotation, c_drop_rows_64_65, c_transpose_q, c_wrong_root_branch, c_wrong_sheet_sqrtN1,
                      c_perturb_master_row_65, c_drop_exp_gamma, c_one_loop_mu_factor, c_mutate_coefficient):
            ctx._vals = dict(base._vals)
        fn(ctx)
        res = run_checks(ctx)
        failed = sorted(k for k, v in res.items() if not v["pass"])
        controls.append({"control": name, "stated_check": stated, "failed_checks": failed, "pass": stated in failed})
    allpass = all(v["pass"] for v in checks.values()) and all(c["pass"] for c in controls)
    result = {"schema": "pp-tth/t1-direct-chart-s255-final5/results/v1", "package": HERE.name,
              "verdict": "PASS" if allpass else "FAIL",
              "summary": {"checks_passed": sum(v["pass"] for v in checks.values()), "checks": len(checks),
                          "items_compared": sum(v["compared"] for v in checks.values()),
                          "controls_failing_as_stated": sum(c["pass"] for c in controls), "controls": len(controls)},
              "checks": checks, "negative_controls": controls}
    text = json.dumps(result, indent=1, ensure_ascii=False) + "\n"
    rp = HERE / "results.json"
    if a.write:
        rp.write_text(text)
        print("results.json written")
    same = rp.is_file() and rp.read_text() == text
    print(json.dumps(result["summary"]), "verdict", result["verdict"], "results.json identical:", same)
    for k, v in checks.items():
        if not v["pass"]:
            print("FAILED CHECK", k, json.dumps(v["measured"])[:1500])
    for c in controls:
        if not c["pass"]:
            print("CONTROL DID NOT FAIL AS STATED", c)
    sys.exit(0 if allpass and same else 1)


if __name__ == "__main__":
    main()
