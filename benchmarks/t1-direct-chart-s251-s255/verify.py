"""Offline verifier of the T1 direct-chart s251 + s255 Born-interference values (9 graphs; standard library only).

    python3 -B -I verify.py            # all checks and negative controls; compares with results.json; exit code 0 = pass
    python3 -B -I verify.py --write    # regenerate results.json (release steward only)

From the shipped exact numerators and exact reduction rows it rebuilds every master coefficient C_r[o] in exact
Gaussian-rational arithmetic (the producer's assembly rule, rows 64/65 included) and requires exact equality with the
shipped coefficients and with the reviewer's own exact coefficients.  It derives the direct chart from the public native
kinematics, evaluates the T1 roots there, builds the rows-64/65 rotation Q = M T^-1 (compared with the reviewer's own
Q), contracts with the shipped direct-chart master rows at 100 digits and recomputes every value and every uncertainty,
which must agree with the producer's 40-digit prints within half a unit in the last printed place.  It requires the
released values and uncertainties to be the producer's prints unchanged (no print-precision rule is needed at 40
digits), every released interval to cover the rebuild, and compares the reviewer's independent values, the D0067/D0068
eps^-1 coincidence, the master rows shared with benchmarks/t1-direct-chart-s253, the labels and the coordinator's
rulings, the stable ids and the D0948 display-name clash, the catalogue entry (files only), hygiene and the README;
then runs negative controls, each of which must make a stated check fail.
"""
import argparse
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

getcontext().prec = 100
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
S251 = ["D0067", "D0068", "D0568", "D0947", "D0948", "D157", "D460"]
S255 = ["D143", "D432"]
GRAPHS = S251 + S255
ORD = [-4, -3, -2, -1, 0]
SORD = [str(o) for o in ORD]
SCALES = ("mu=m_t", "mu^2=1GeV^2")
SERIES = [(sc, m) for sc in SCALES for m in ("raw", "exp")]
MT_FR = Fr(3048725841497293, 2 ** 44)  # binary64(173.3)
assert float(MT_FR) == 173.3
PINS = {"producer_s251": "720a16187fdfd1b9775dc23d60ee75a5fc02451c0b876f1b9ca98eeb20e770e0",
        "producer_s255": "3843aebf82ffa84fdad567f980aa016adb51c32f8ba0630df5f4ef8ab0087f9d",
        "producer_s255_prereg": "a862c63012eefbcb28d0df0b1b3d315796456f589b03b002762c17af7c99587b",
        "numerators": "b992796c496db9a37d750b811299a637b8d21b7cf225b6bd9bfbc95a55e62392",
        "review": "de17e66bc64a7811e55a2ae71d109c2a00ceb2a5e42044f909edeb7c8f8e23b8",
        "review_prereg": "69190a6fdf582b18850bd42701ff7030321887350a7175c2fe614a7574bed2b2"}
IDS = {"D0067": "36b7d1a447bf3a6b8f36906f18a17790", "D0068": "39c1c05d75809d8bceb4cc94c6b99c44",
       "D0568": "879eacb5423c5bc582f8af026e4729c2", "D0947": "484133521377e4d3f533e4ddd88c22f8",
       "D0948": "f83bd048829d2a651285f64a4f993b2e", "D157": "bcfddf21bca24bb24a360b9a4d786781",
       "D460": "dcbe3c3ec98e645c437f596fafb2aa47", "D143": "f6b48e38ca248044f075524690b9c4a3",
       "D432": "7d334e272192523ef99be5d1a4252679"}
CELLS = {"D0067": "gg-two_loop_born-0", "D0068": "gg-two_loop_born-0", "D0568": "gg-two_loop_born-0",
         "D0947": "gg-two_loop_born-1", "D0948": "gg-two_loop_born-1", "D157": "qqbar-two_loop_born-0",
         "D460": "qqbar-two_loop_born-0", "D143": "qqbar-two_loop_born-0", "D432": "qqbar-two_loop_born-0"}
NATIVE5 = {"D0947": "D3773", "D0948": "D3774"}
RELEASED_D0948 = "dc340366a145b147e5e95215e2055a0e"
RELEASED_T1_PACKAGES = ["benchmarks/t1-family-born-values", "benchmarks/t1-direct-chart-s253"]
ROT_WORDS = {"D143": 89, "D432": 88}
# which labels (by their opening words) each graph must carry: the reviewer's (verbatim) and the coordinator's
LABEL_RULES = {"bare Feynman-gauge single graph (not gauge invariant)": GRAPHS,
               "master integrals not re-derived by the reviewer": GRAPHS,
               "reduction tables verified by fresh-prime modular IBP closure": GRAPHS,
               "numerators: the producer exact-direct-prod.json": S251,
               "N2 (D=6) Feynman-rule check met only on the 8-point replicate": ["D0067"],
               "eps^-1 coefficient equals that of D0068": ["D0067"],
               "eps^-1 coefficient equals that of D0067": ["D0068"],
               "display-name clash: released D0948 is a different graph": ["D0948"],
               "K6 ruled COARSE-FIT ARTIFACT": S255,
               "rows 64/65 via Q = M T^-1": S255,
               "N3 fresh-prime numerator reconstruction not done": S255}
COORD_RULES = {"coordinator ruling (post hoc, recorded as such): the pre-registered N2 rule literally says withhold": ["D0067"],
               "coordinator ruling: the producer's pre-registered K6": S255}
README_STATEMENTS = ["GAUGE-DEPENDENT SUBSET", "not the released D0948", RELEASED_D0948, "D3773", "D3774",
                     "half a unit in the last printed place", "40 significant digits", "Q = M T^-1",
                     "coordinator", "post hoc", "coarse-fit artifact", "not re-derived", "fresh-prime",
                     "1136808", "N3", "6e-27", "python3 -B -I verify.py"]
_L = "|".join(a + a for a in "CJOQLHAEPFGNIKBMD")
_ROOTS = "|".join("/" + x + "/" for x in ("sha" + "red", "ho" + "me", "com" + "mon", "t" + "mp")) + "|~" + "/"
_WORDS = "|".join(("claude-" + "account", "native-" + "campaign", "chec" + "ks/", "quota-" + "check"))
PRIV_RE = re.compile((_ROOTS + "|" + _WORDS + r"|(?<![A-Za-z0-9])(" + _L + "|" + "Ne" + "on" +
                      r")(?![A-Za-z0-9])|(?<![A-Za-z0-9])(hh|mm|ll)(?=[_|])|(?<=[_|])(hh|mm|ll)(?![A-Za-z0-9])|\"(hh|mm|ll)\"|"
                      r"\x40[A-Za-z]").encode())
SUFFIX_RE = re.compile(rb"-([A-Za-z0-9]{8})\b")
# the user and host names are matched by sha256 of 8-letter words so that neither appears in this file
NAME_SHA = {"c1122c588e9dfb7bbf72185c2c46ef2215a6c7a94c490e7b3f6b177acb9abedc", "f14cf9b862c9f0dc4f85d607dd0c97b3a987fe1e6b217167344a92f71852c1f0"}
WORD8_RE = re.compile(rb"[a-z]{8}")


# ============================================================================================ helpers
def sha(b):
    return hashlib.sha256(b).hexdigest()


def private(b):
    if PRIV_RE.search(b):
        return True
    if any(hashlib.sha256(w).hexdigest() in NAME_SHA for w in set(WORD8_RE.findall(b.lower()))):
        return True
    return any(re.search(rb"[a-z]", m) and re.search(rb"[A-Z]", m) and re.search(rb"[0-9]", m) for m in SUFFIX_RE.findall(b))


def raw(rel):
    if not (HERE / rel).is_file() and (HERE / (rel + ".gz")).is_file():
        rel += ".gz"
    b = (HERE / rel).read_bytes()
    return gzip.decompress(b) if rel.endswith(".gz") else b


def jl(rel):
    return json.loads(raw(rel))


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


def csqrt(z, branch=1):
    """principal square root; a negative real radicand gives +i sqrt(-x)."""
    a, b = z
    if b == 0 and a < 0:
        return (Dec(0), branch * (-a).sqrt())
    if b == 0:  # positive real radicand: exact real branch (no rounding residue in the imaginary part)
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
    """Brent-McMillan: gamma = U/V - ln n, U = sum_k A_k, V = sum_k B_k, B_k = (n^k/k!)^2, A_k = B_k H_k; n = 60."""
    n = 60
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
    import ast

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
    d = Dec(s)
    return Dec(10) ** d.as_tuple().exponent


def halfulp(s):
    return ulp(s) / 2


def conv(x, c):
    return {k: sum((x[j] * (c ** (k - j) if k > j else Dec(1)) / math.factorial(k - j) for j in ORD if j <= k), Dec(0)) for k in ORD}


def pmul(a, b):
    out = [Fr(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def series(num, den, upto):
    n0 = next((i for i, x in enumerate(num) if x != 0), None)
    if n0 is None:
        return None, []
    d0 = next(i for i, x in enumerate(den) if x != 0)
    lead = n0 - d0
    N, Dn = num[n0:], den[d0:]
    out = []
    for k in range(max(0, upto - lead + 1)):
        s = (N[k] if k < len(N) else Fr(0)) - sum(out[j] * (Dn[k - j] if k - j < len(Dn) else Fr(0)) for j in range(k))
        out.append(s / Dn[0])
    return lead, out


def word_sector(w):
    return sum(1 << j for j in range(8) if w[j] > 0)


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
    def __init__(self):
        self.conv = jl("fixtures/conventions.json")
        self.table = jl("fixtures/release-table.json")
        self.identity = jl("fixtures/identity.json")
        self.prov = jl("fixtures/provenance.json")
        self.red = jl("fixtures/reduction-rows.json")
        self.masters = jl("fixtures/masters-direct-rows.json")
        self.graphs = {g: jl(f"fixtures/graphs/{g}.json") for g in GRAPHS}
        self.rec = {"producer_s251": jl("records/producer-record-s251.json"),
                    "producer_s255": jl("records/producer-record-s255.json"),
                    "numerators": jl("records/numerator-record-s255.json"),
                    "review": jl("records/review-record.json")}
        self.rev_asm = jl("review/reviewer-assembly.json")
        self.rev_rot = jl("review/rotation-check.json")
        self.rev_ids = jl("review/ids-check.json")
        self.catalogue = jl("catalogue-entry.json")
        self.events = json.loads((ROOT / "benchmarks/oracle/native_planar/events.json").read_bytes())
        self.perm = [0, 1, 2, 3]
        self.flags = {}
        self._kc = {}
        self._A = {}
        self._vals = {}
        self._roots = None

    def chart(self):
        return chart_from_native([Fr(x) for x in self.events["archived"]["native"]], self.perm)

    def roots(self):
        if self._roots is None:
            names = ("v12", "v23", "v34", "v45", "v15", "mTsq", "qsq")
            env = {n: C(fdec(v)) for n, v in zip(names, self.chart())}
            out = {}
            for f in self.conv["roots"]["formulas"]:
                x = ev_formula(f["python"], env)
                if f["kind"] == "principal_sqrt":
                    x = csqrt(x, -1 if self.flags.get("flip_branch") == f["name"] else 1)
                env[f["name"]] = out[f["name"]] = x
            self._roots = out
        return self._roots

    def producer_graph(self, g):
        return self.rec["producer_s251"]["graphs"][g] if g in S251 else self.rec["producer_s255"]["values"][g]


def neg(z):
    return (-z[0], -z[1])


def qmatrix(ctx):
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
    mode = ctx.flags.get("rotation_mode", "standard")
    if mode == "identity":
        Q = [[C(1), C(0)], [C(0), C(1)]]
    elif mode == "transpose":
        Q = [[Q[j][i] for j in range(2)] for i in range(2)]
    elif mode == "inverse":  # Q^-1 = T M^-1, M^-1 = [[-2, 3], [3, -2]] / 5
        Mi = [[-2, 3], [3, -2]]
        Q = [[((T[i][0][0] * Mi[0][j] + T[i][1][0] * Mi[1][j]) / 5, (T[i][0][1] * Mi[0][j] + T[i][1][1] * Mi[1][j]) / 5)
               for j in range(2)] for i in range(2)]
    elif mode == "drop":
        Q = [[C(0), C(0)], [C(0), C(0)]]
    return Q, det


# ============================================================================================ rebuild
def numerators(ctx, g):
    out = []
    for w, cs in ctx.graphs[g]["numerators"]["words"]:
        c = [(Fr(a), Fr(b)) for a, b in cs]
        if ctx.flags.get("times_173"):
            c = [(x * MT_FR, y * MT_FR) for x, y in c]
        out.append((w, c))
    return out


def rebuild(ctx, g):
    """exact C_r[o] from words x reduction rows (the producer's assembly rule); returns (C, statistics)."""
    if g in ctx._A:
        return ctx._A[g]
    red = ctx.red
    nonzero = set(red["nonzero_sectors"])
    A, nz, used, missing, rows, rot = {}, 0, 0, [], set(), set()
    for w, cw in numerators(ctx, g):
        if word_sector(w) not in nonzero:
            nz += 1
            continue
        k = "|".join(map(str, w))
        if k not in red["words"]:
            missing.append(k)
            continue
        used += 1
        for ti, t in enumerate(red["words"][k]["terms"]):
            b = red["basis_rows"][str(t["T1_row"])]
            fold = b["identified_with_row"] is not None and not ctx.flags.get("drop_fold")
            canon = b["identified_with_row"] if fold else b["row"]
            if canon in (64, 65):
                rot.add(k)
                if ctx.flags.get("refuse_rows_64_65"):
                    continue
            ck = (k, ti)
            if ck not in ctx._kc:
                nn = pmul([Fr(x) for x in t["function"]["numerator"]], [Fr(x) for x in b["denominator"]])
                dd = [Fr(0)] * b["epsilon_power"] + [Fr(x) for x in t["function"]["denominator"]]
                ctx._kc[ck] = series(nn, dd, 0)
            lead, ser = ctx._kc[ck]
            if lead is None:
                continue
            rows.add(canon)
            dst = A.setdefault(str(canon), {})
            for i, sv in enumerate(ser):
                if sv == 0:
                    continue
                for j, cj in enumerate(cw):
                    o = lead + i + j
                    if o > 0 or cj == (0, 0):
                        continue
                    x = dst.get(str(o), (Fr(0), Fr(0)))
                    dst[str(o)] = (x[0] + cj[0] * sv, x[1] + cj[1] * sv)
    st = {"words_nonzero": len(ctx.graphs[g]["numerators"]["words"]), "zero_sector": nz, "used": used,
          "rows_used": sorted(rows), "missing": missing, "words_reaching_rows_64_65": len(rot)}
    ctx._A[g] = (A, st)
    return ctx._A[g]


def shipped_C(ctx, g):
    return {r: {o: (Fr(v[0]), Fr(v[1])) for o, v in s.items()} for r, s in ctx.graphs[g]["master_coefficients_exact"].items()}


def same_exact(a, b):
    keys = {(r, o) for r in a for o in a[r]} | {(r, o) for r in b for o in b[r]}
    z = (Fr(0), Fr(0))
    bad = [f"{r}|{o}" for r, o in sorted(keys) if a.get(r, {}).get(o, z) != b.get(r, {}).get(o, z)]
    return len(keys), bad


def values(ctx, g):
    """rebuilt values and uncertainties (100-digit contraction of the shipped exact coefficients)."""
    if g in ctx._vals:
        return ctx._vals[g]
    A = shipped_C(ctx, g)
    rt = ctx.roots()
    Q, _ = qmatrix(ctx)
    mrows = ctx.masters["rows"]

    def master(r):
        ws = mrows[r]
        z = [C(Dec(x["re"]), Dec(x["im"])) for x in ws]
        ms = ctx.flags.get("master_shift")
        if ms and ms[0] == r:
            z[ms[1]] = (z[ms[1]][0] + Dec(ms[2]), z[ms[1]][1])
        return z, [Dec(x["abs_error"]) for x in ws]
    S = {n: C(0) for n in ORD}
    L1 = {n: Dec(0) for n in ORD}
    B = {n: Dec(0) for n in ORD}
    for r, ser in A.items():
        if r in ("64", "65"):
            i = int(r) - 64
            parts = [(Q[i][m], master(str(64 + m))) for m in (0, 1)]
        else:
            rn = ctx.masters["root_of_row"][r]
            rv = rt[rn] if rn else C(1)
            parts = [(cdiv(C(1), rv), master(r))]
        for o, av in ser.items():
            o = int(o)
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


def series_max(v, sc, m):
    return max(abs(v[sc][m][n]) for n in ORD)


# ============================================================================================ checks
def check_manifest(ctx, out):
    lines = (HERE / "MANIFEST.sha256").read_text().splitlines()
    listed = {ln.split("  ", 1)[1]: ln.split("  ", 1)[0] for ln in lines if ln.strip()}
    files = {str(p.relative_to(HERE)) for p in HERE.rglob("*") if p.is_file() and "__pycache__" not in p.parts}
    files -= {"MANIFEST.sha256", "results.json"}
    mism = sorted(k for k, h in listed.items() if (HERE / k).is_file() and sha((HERE / k).read_bytes()) != h)
    unl, miss = sorted(files - set(listed)), sorted(set(listed) - files)
    content = ctx.prov["shipped_content_sha256"]
    cbad = sorted(k for k, h in content.items() if sha(raw(k[:-3] if k.endswith(".gz") else k)) != h)
    out["manifest"] = {"pass": not mism and not unl and not miss and not cbad, "compared": len(listed) + len(content),
                       "measured": {"files": len(listed), "mismatches": mism, "unlisted": unl, "missing": miss,
                                    "provenance_content_hashes": len(content), "provenance_content_mismatches": cbad,
                                    "results_json": "checked by regeneration, not by hash"}}


def check_records(ctx, out):
    bad = []
    pr = ctx.prov["records"]
    for k, h in PINS.items():
        if pr[k]["sha256"] != h:
            bad.append(f"{k} pin")
    subj = json.dumps(ctx.rec["review"]["subjects"])
    for k in ("producer_s251", "producer_s255", "producer_s255_prereg", "numerators"):
        if PINS[k] not in subj:
            bad.append(f"review subjects do not name {k}")
    if ctx.rec["review"]["prereg"]["sha256"] != PINS["review_prereg"]:
        bad.append("review pre-registration pin")
    if ctx.rec["producer_s255"]["inputs"]["numerators_record"]["sha256"] != PINS["numerators"]:
        bad.append("s255 record does not use the numerator record")
    for g in GRAPHS:
        pg = ctx.producer_graph(g)
        st = ctx.graphs[g]["statistics"]
        if pg["values_GeV-2"] != ctx.graphs[g]["producer_values_GeV-2"]:
            bad.append(f"{g}: producer values differ from the record")
        if pg["rows_used"] != st["rows_used"]:
            bad.append(f"{g}: rows_used differ from the record")
        if g in S255 and pg["words_reaching_rows_64_65"] != st["words_reaching_rows_64_65"]:
            bad.append(f"{g}: words reaching rows 64/65 differ from the record")
    out["records"] = {"pass": not bad, "compared": len(PINS) + 6 + 2 * len(GRAPHS), "measured": {"failures": bad}}
    return bad


def check_direct_chart(ctx, out):
    ch = [str(x) for x in ctx.chart()]
    bank = [str(x) for x in chart_from_native([Fr(x) for x in ctx.events["archived"]["native"]], [0, 1, 3, 2])]
    ok_direct = ch == ctx.conv["event"]["direct_chart_v12_v23_v34_v45_v15_mTsq_qsq"]
    ok_masters = [Fr(x) for x in ch] == [Fr(x) for x in ctx.masters["chart_v12_v23_v34_v45_v15_mt2_q2"]]
    ok_bank = bank == ctx.events["archived"]["chart"]
    out["direct_chart"] = {"pass": ok_direct and ok_masters and ok_bank, "compared": 3,
                           "measured": {"direct_chart_from_native_identity_permutation": ch,
                                        "equals_conventions": ok_direct, "equals_master_transport_chart": ok_masters,
                                        "bank_permutation_reproduces_public_bank_chart": ok_bank}}
    return not (ok_direct and ok_masters and ok_bank)


def check_rotation(ctx, out):
    Q, det = qmatrix(ctx)
    rq = ctx.rev_rot["rotation_mine"]["direct"]
    rdet = rq["det_T_spec_form"]
    pq = ctx.prov["steward_Q_standard_60_digits"]
    dmine = max(cabs((Q[i][j][0] - Dec(rq["Q"][i][j][0]), Q[i][j][1] - Dec(rq["Q"][i][j][1]))) for i in range(2) for j in range(2))
    dprod = max(cabs((Q[i][j][0] - Dec(pq[i][j][0]), Q[i][j][1] - Dec(pq[i][j][1]))) for i in range(2) for j in range(2))
    ddet = cabs((det[0] - Dec(rdet[0]), det[1] - Dec(rdet[1])))
    ok = dmine <= Dec("1e-58") and dprod <= Dec("1e-58") and ddet <= Dec("1e-56")
    out["rotation"] = {"pass": ok, "compared": 9,
                       "measured": {"rule": "|Q - reviewer's own 60-digit Q| <= 1e-58 per entry; same against the producer's Q_used (steward copy); |det T - reviewer's| <= 1e-56",
                                    "max_abs_dQ_vs_reviewer": float("%.3g" % dmine), "max_abs_dQ_vs_producer": float("%.3g" % dprod),
                                    "abs_ddet_T": float("%.3g" % ddet)}}
    return not ok


def check_exact_coefficients(ctx, out, only=None):
    bad, n, stats = [], 0, {}
    for g in only or GRAPHS:
        A, st = rebuild(ctx, g)
        k, diff = same_exact(A, shipped_C(ctx, g))
        n += k
        want = ctx.graphs[g]["statistics"]
        sbad = [x for x in ("words_nonzero", "zero_sector", "used", "rows_used", "words_reaching_rows_64_65") if st[x] != want[x]]
        if diff or sbad or st["missing"] or st["words_reaching_rows_64_65"] != ROT_WORDS.get(g, 0):
            bad.append(g)
        stats[g] = {"coefficients": k, "differ": diff[:5], "statistics_differ": sbad, "missing_words": len(st["missing"]),
                    "words_reaching_rows_64_65": st["words_reaching_rows_64_65"], "words_used": st["used"],
                    "zero_sector_words": st["zero_sector"], "rows": len(st["rows_used"])}
    out["exact_coefficients"] = {"pass": not bad, "compared": n, "measured": {"failing_graphs": bad, "per_graph": stats}}
    return bad


def check_reviewer_exact_coefficients(ctx, out):
    bad, n, per = [], 0, {}
    for g in GRAPHS:
        ra = ctx.rev_asm["graphs"][g]
        rv = {r: {o: (Fr(v[0]), Fr(v[1])) for o, v in s.items()} for r, s in ra["C_exact"].items()}
        k, diff = same_exact(shipped_C(ctx, g), rv)
        n += k
        st = ctx.graphs[g]["statistics"]
        per[g] = {"coefficients": k, "differ": len(diff)}
        if (diff or ra["rows_used"] != st["rows_used"] or ra["words_reaching_rows_64_65"] != st["words_reaching_rows_64_65"]
                or ra["words_used"] != st["used"] or len(ra["missing"]) != st["zero_sector"] or ra["id"] != IDS[g]):
            bad.append(g)
    out["reviewer_exact_coefficients"] = {"pass": not bad, "compared": n,
                                          "measured": {"rule": "reviewer C_exact == shipped C exactly (both after the division by binary64(173.3)); same rows, words used, words reaching rows 64/65; the reviewer's unreduced words are exactly the zero-sector words",
                                                       "failing_graphs": bad, "per_graph": per}}
    return bad


def check_values(ctx, out, only=None):
    """rebuild vs the producer's 40-digit prints: values and uncertainties within half a unit in the last place."""
    bad, n, worst = [], 0, {"value": Dec(0), "uncertainty": Dec(0)}
    for g in only or GRAPHS:
        v = values(ctx, g)
        pv = ctx.graphs[g]["producer_values_GeV-2"]
        for sc, m in SERIES:
            slack = Dec("1e-60") * series_max(v, sc, m)
            for kind, lab in ((m, "value"), (m + "_uncertainty", "uncertainty")):
                for n_ in ORD:
                    s = pv[sc][kind][str(n_)]
                    d = abs(v[sc][kind][n_] - Dec(s))
                    n += 1
                    if Dec(s) != 0:
                        worst[lab] = max(worst[lab], d / ulp(s))
                    if d > halfulp(s) + slack:
                        bad.append(f"{g}|{sc}|{kind}|{n_}")
    out["values"] = {"pass": not bad, "compared": n,
                     "measured": {"failures": bad[:10], "n_failures": len(bad),
                                  "max_value_diff_in_units_of_last_printed_digit": float("%.4g" % worst["value"]),
                                  "max_uncertainty_diff_in_units_of_last_printed_digit": float("%.4g" % worst["uncertainty"])}}
    return sorted({b.split("|")[0] for b in bad})


def check_release(ctx, out):
    """released = producer prints unchanged (values and u); no entry needs a print-precision rule; coverage."""
    bad, n, digits = [], 0, set()
    for g in GRAPHS:
        gf = ctx.graphs[g]
        pv, rv = gf["producer_values_GeV-2"], gf["released_values_GeV-2"]
        v = values(ctx, g)
        for sc, m in SERIES:
            for o in SORD:
                n += 1
                s, u = pv[sc][m][o], pv[sc][m + "_uncertainty"][o]
                digits.add(len(Dec(s).as_tuple().digits))
                if rv[sc][m][o] != s:
                    bad.append(f"{g}|{sc}|{m}|{o}: value changed")
                if rv[sc][m + "_uncertainty"][o] != u:
                    bad.append(f"{g}|{sc}|{m}|{o}: uncertainty changed")
                if Dec(s) != 0 and halfulp(s) > Dec(u):
                    bad.append(f"{g}|{sc}|{m}|{o}: print coarser than u")
                if abs(v[sc][m][int(o)] - Dec(rv[sc][m][o])) > Dec(rv[sc][m + "_uncertainty"][o]):
                    bad.append(f"{g}|{sc}|{m}|{o}: rebuild not covered")
    out["release"] = {"pass": not bad, "compared": 4 * n,
                      "measured": {"rule": "released value and u = the producer's prints, unchanged; half a unit in the last printed place <= u everywhere; |rebuild - released| <= released u everywhere",
                                   "failures": bad[:10], "significant_digits_printed": sorted(digits)}}
    return bad


def check_reviewer_values(ctx, out):
    bad, n, worst_rel = [], 0, Dec(0)
    for g in GRAPHS:
        v = values(ctx, g)
        rv = ctx.rev_asm["graphs"][g]["values_GeV-2"]
        gf = ctx.graphs[g]
        for sc, m in SERIES:
            smax = series_max(v, sc, m)
            for o in ORD:
                n += 1
                s = rv[sc][m][str(o)]
                d = abs(v[sc][m][o] - Dec(s))
                worst_rel = max(worst_rel, d / smax)
                if d > Dec("1e-38") * smax:
                    bad.append(f"{g}|{sc}|{m}|{o}: reviewer vs rebuild")
                if abs(Dec(s) - Dec(gf["released_values_GeV-2"][sc][m][str(o)])) > Dec(gf["released_values_GeV-2"][sc][m + "_uncertainty"][str(o)]):
                    bad.append(f"{g}|{sc}|{m}|{o}: reviewer outside the released interval")
    out["reviewer_values"] = {"pass": not bad, "compared": 2 * n,
                              "measured": {"rule": "|reviewer - rebuild| <= 1e-38 x series maximum; reviewer inside every released interval",
                                           "failures": bad[:10], "max_diff_vs_rebuild_over_series_maximum": float("%.3g" % worst_rel)}}
    return bad


def check_d0067_d0068(ctx, out):
    a, b = values(ctx, "D0067"), values(ctx, "D0068")
    rel_m1, rel_0 = [], []
    for sc, m in SERIES:
        rel_m1.append(abs(a[sc][m][-1] - b[sc][m][-1]) / abs(a[sc][m][-1]))
        rel_0.append(abs(a[sc][m][0] - b[sc][m][0]) / abs(a[sc][m][0]))
    ok = max(rel_m1) <= Dec("1e-26") and min(rel_0) >= Dec("1e-3")
    out["d0067_d0068"] = {"pass": ok, "compared": 8,
                          "measured": {"rule": "eps^-1 of D0067 and D0068 equal to <= 1e-26 relative in all 4 series (the labels say 6e-27); eps^0 differs by >= 1e-3 relative (not a copy)",
                                       "eps^-1_relative_difference": [float("%.3g" % x) for x in rel_m1],
                                       "eps^0_relative_difference": [float("%.3g" % x) for x in rel_0]}}
    return not ok


def check_masters(ctx, out):
    bad = []
    rows = ctx.masters["rows"]
    s253 = json.loads(gzip.decompress((ROOT / "benchmarks/t1-direct-chart-s253/fixtures/masters-direct-rows.json").read_bytes())
                      if not (ROOT / "benchmarks/t1-direct-chart-s253/fixtures/masters-direct-rows.json").is_file()
                      else (ROOT / "benchmarks/t1-direct-chart-s253/fixtures/masters-direct-rows.json").read_bytes())
    shared = sorted(set(rows) & set(s253["rows"]), key=int)
    diff = [r for r in shared if rows[r] != s253["rows"][r] or ctx.masters["root_of_row"][r] != s253["root_of_row"][r]]
    if diff or len(shared) != len(s253["rows"]):
        bad.append(f"rows differ from benchmarks/t1-direct-chart-s253: {diff}")
    if s253["chart_v12_v23_v34_v45_v15_mt2_q2"] != ctx.masters["chart_v12_v23_v34_v45_v15_mt2_q2"]:
        bad.append("chart differs from benchmarks/t1-direct-chart-s253")
    if sorted(map(int, rows)) != list(range(1, 112)):
        bad.append("not rows 1..111")
    if any([x["weight"] for x in rows[r]] != [0, 1, 2, 3, 4] for r in rows):
        bad.append("weights")
    used = sorted({int(r) for g in GRAPHS for r in ctx.graphs[g]["master_coefficients_exact"]})
    if any(ctx.masters["root_of_row"][r] != "mixed:sqrtC1+sqrtN1+sqrtN2" for r in ("64", "65")):
        bad.append("rows 64/65 root")
    names = {f["name"] for f in ctx.conv["roots"]["formulas"]}
    if any(v and not v.startswith("mixed:") and v not in names for v in ctx.masters["root_of_row"].values()):
        bad.append("unknown root")
    out["masters"] = {"pass": not bad, "compared": len(rows) + len(shared),
                      "measured": {"rows_shipped": len(rows), "rows_used": len(used),
                                   "rows_identical_to_t1_direct_chart_s253": len(shared) - len(diff), "failures": bad,
                                   "note": "the masters are the producer's transport; not re-derived by the reviewer (label)"}}
    return bad


def check_labels(ctx, out):
    bad = []
    rt = ctx.rec["review"]["release_table"]
    for g in GRAPHS:
        t = ctx.table["graphs"][g]
        if t["decision"] != "release-with-label" or rt[g]["recommendation"] != "release-with-label":
            bad.append(f"{g}: decision")
        if t["labels"] != rt[g]["labels"]:
            bad.append(f"{g}: labels not verbatim")
        if ctx.graphs[g]["labels"] != t["labels"] + t["coordinator_labels"] or ctx.graphs[g]["decision"] != t["decision"]:
            bad.append(f"{g}: graph fixture labels")
        if (t["literal_prereg_rule"] == "withhold") != (g == "D0067") or t["literal_prereg_rule"] != rt[g]["literal_prereg_rule"]:
            bad.append(f"{g}: literal pre-registered rule")
        for start, gs in LABEL_RULES.items():
            if any(lb.startswith(start) for lb in t["labels"]) != (g in gs):
                bad.append(f"{g}: label '{start}' {'missing' if g in gs else 'unexpected'}")
        for start, gs in COORD_RULES.items():
            if any(lb.startswith(start) for lb in t["coordinator_labels"]) != (g in gs):
                bad.append(f"{g}: coordinator label '{start[:40]}' {'missing' if g in gs else 'unexpected'}")
        if len(t["labels"]) != sum(1 for start, gs in LABEL_RULES.items() if g in gs):
            bad.append(f"{g}: label count")
    out["labels"] = {"pass": not bad, "compared": len(GRAPHS) * (5 + len(LABEL_RULES) + len(COORD_RULES)),
                     "measured": {"failures": bad}}
    return bad


def released_t1():
    out = {}
    for pk in RELEASED_T1_PACKAGES:
        for p in sorted((ROOT / pk / "fixtures/graphs").glob("*.json.gz")):
            gr = json.loads(gzip.decompress(p.read_bytes()))["graph"]
            out[gr["stable_id"]] = (gr.get("display_name") or p.name.split(".")[0], pk)
    return out


def check_identity(ctx, out):
    bad = []
    idg = ctx.identity["graphs"]
    for g in GRAPHS:
        for src, sid, cell in (("identity", idg[g]["stable_id"], idg[g]["cell"]),
                               ("graph fixture", ctx.graphs[g]["graph"]["stable_id"], ctx.graphs[g]["graph"]["cell"]),
                               ("release table", ctx.table["graphs"][g]["stable_id"], ctx.table["graphs"][g]["cell"]),
                               ("producer record", IDS[g] if ctx.producer_graph(g).get("stable_id", ctx.producer_graph(g).get("graph_id")) == IDS[g] else None, CELLS[g]),
                               ("reviewer", ctx.rev_ids["graphs"][g]["id"], ctx.rev_ids["graphs"][g]["cell"])):
            if sid != IDS[g] or cell != CELLS[g]:
                bad.append(f"{g}: {src}")
        if idg[g]["dashboard_status_at_snapshot"] != "not_started":
            bad.append(f"{g}: dashboard status")
    n5 = {g: ctx.rev_ids["graphs"][g]["native_inventory_name"] for g in GRAPHS if ctx.rev_ids["graphs"][g]["native_inventory_name"] != g}
    if n5 != NATIVE5 or {g: idg[g].get("native_five_global_name") for g in NATIVE5} != NATIVE5 or \
            any("native_five_global_name" in idg[g] for g in GRAPHS if g not in NATIVE5):
        bad.append("native-five global names")
    rel = released_t1()
    same_name = sorted((g, sid) for sid, (nm, _) in rel.items() for g in GRAPHS if nm == g)
    col = ctx.identity["name_collisions"]
    if same_name != [("D0948", RELEASED_D0948)] or len(col) != 1 or col[0]["display_name"] != "D0948" or \
            col[0]["already_released"]["stable_id"] != RELEASED_D0948 or col[0]["this_package"]["stable_id"] != IDS["D0948"]:
        bad.append("D0948 name collision not recorded correctly")
    clash = sorted(set(IDS.values()) & set(rel))
    if clash or ctx.identity["stable_id_collisions"] != clash:
        bad.append(f"stable-id collision with released T1 graphs: {clash}")
    out["identity"] = {"pass": not bad, "compared": 6 * len(GRAPHS) + 3,
                       "measured": {"failures": bad, "released_T1_graphs_scanned": len(rel),
                                    "released_same_display_name": same_name, "stable_id_collisions": clash}}
    return bad


def check_catalogue(ctx, out):
    bad = []
    srcs = ctx.catalogue["sources"]
    ids = [s["id"] for s in srcs]
    if len(set(ids)) != len(ids):
        bad.append("duplicate ids")
    pref = str(HERE.relative_to(ROOT)).replace("\\", "/") + "/"
    for s in srcs:
        p = s["path"]
        if not p.startswith(pref) or not (ROOT / p).is_file():
            bad.append(f"not a file of this package: {p}")
        if s.get("revision") is not None:
            bad.append(f"revision set: {s['id']}")
    for need in ("README.md", "fixtures/release-table.json", "results.json", "verify.py"):
        if pref + need not in [s["path"] for s in srcs]:
            bad.append(f"missing {need}")
    out["catalogue"] = {"pass": not bad, "compared": len(srcs),
                        "measured": {"rule": "every source path is an existing FILE of this package (dashboard generation accepts blobs only), unique ids, revision left to the dashboard steward",
                                     "sources": len(srcs), "failures": bad}}
    return bad


def check_hygiene(ctx, out, extra=None):
    hits, n = [], 0
    for p in sorted(HERE.rglob("*")):
        if not p.is_file() or "__pycache__" in p.parts or p.name in ("verify.py", "results.json"):
            continue
        n += 1
        b = p.read_bytes()
        if p.suffix == ".gz":
            b = gzip.decompress(b)
        if extra and p.name == extra[0]:
            b += extra[1]
        if private(b):
            hits.append(str(p.relative_to(HERE)))
    out["hygiene"] = {"pass": not hits, "compared": n, "measured": {"files": n, "hits": hits,
                                                                     "not_scanned": "verify.py (holds the patterns), results.json (generated)"}}
    return hits


def check_readme(ctx, out):
    t = (HERE / "README.md").read_text()
    miss = [x for x in GRAPHS + list(IDS.values()) if x not in t]
    missn = [x for x in README_STATEMENTS if x not in t]
    out["readme"] = {"pass": not miss and not missn, "compared": 2 * len(GRAPHS) + len(README_STATEMENTS),
                     "measured": {"names_or_ids_missing": miss, "statements_missing": missn}}
    return miss + missn


# ============================================================================================ negative controls
def fresh(ctx, **flags):
    c = copy.copy(ctx)
    c.flags = dict(flags)
    c._A, c._vals, c._roots = {}, {}, None
    c._kc = ctx._kc  # K series do not depend on any control flag
    return c


def controls(ctx):
    out = {}

    def ctl(name, target, change, must_fail, got, want):
        out[name] = {"target": target, "change": change, "check_that_must_fail": must_fail, "failures": got,
                     "failed_for_stated_reason": got == want}

    c = fresh(ctx)
    c.graphs = dict(ctx.graphs)
    g = copy.deepcopy(ctx.graphs["D0568"])
    w = g["numerators"]["words"][7]
    w[1][0] = [str(Fr(w[1][0][0]) * Fr(1000001, 1000000)), str(Fr(w[1][0][1]) * Fr(1000001, 1000000))]
    c.graphs["D0568"] = g
    ctl("corrupt_one_numerator", ["D0568", "word 8", "eps^0"], "x (1 + 1e-6)", "exact_coefficients, for that graph only",
        check_exact_coefficients(c, {}), ["D0568"])
    c = fresh(ctx, times_173=True)
    ctl("numerators_not_divided_by_m_t", "D157", "P_w = producer coefficient (no division by binary64(173.3))",
        "exact_coefficients", check_exact_coefficients(c, {}, ["D157"]), ["D157"])
    c = fresh(ctx, drop_fold=True)
    ctl("symmetry_rows_not_folded", "D0068", "identified rows kept as their own rows", "exact_coefficients",
        check_exact_coefficients(c, {}, ["D0068"]), ["D0068"])
    c = fresh(ctx, refuse_rows_64_65=True)
    ctl("rows_64_65_refused", "all graphs", "terms on rows 64/65 dropped (the sector-253 package's rule)",
        "exact_coefficients, for D143 and D432 only", check_exact_coefficients(c, {}), S255)
    c = fresh(ctx, flip_branch="sqrtG3")
    ctl("wrong_root_branch", "sqrtG3", "-principal root", "values, for every graph (all use sqrtG3)",
        check_values(c, {}), sorted(GRAPHS))
    c = fresh(ctx, flip_branch="sqrtN1")
    ctl("wrong_sheet_sqrtN1", "sqrtN1 (and sqrtN2 through its formula)", "-principal root",
        "values, for D143 and D432 only (Q changes sign)", check_values(c, {}), sorted(S255))
    for mode in ("identity", "transpose", "inverse", "drop"):
        c = fresh(ctx, rotation_mode=mode)
        ctl(f"rotation_{mode}", "rows 64/65 rotation Q", f"Q -> {mode}", "values, for D143 and D432 only",
            check_values(c, {}), sorted(S255))
    c = fresh(ctx, master_shift=("64", 2, "1e-20"))
    ctl("perturb_master_row_64", ["row 64", "weight 2", "Re"], "+ 1e-20 (above its abs_error)",
        "values, for D143 and D432 only (no s251 graph reaches row 64)", check_values(c, {}), sorted(S255))
    c = fresh(ctx, gamma_factor=0)
    ctl("drop_exp_gamma", "exp measure", "exp(2 gamma_E eps) -> 1", "values", check_values(c, {}, ["D460"]), ["D460"])
    c = fresh(ctx, mu_power=1)
    ctl("one_loop_mu_factor", "mu^2 = 1 GeV^2", "(mu^2/m_t^2)^eps instead of ^(2 eps)", "values",
        check_values(c, {}, ["D0947"]), ["D0947"])
    c = fresh(ctx)
    c.perm = [0, 1, 3, 2]
    ctl("bank_chart_instead_of_direct", "chart", "bank permutation [0, 1, 3, 2]", "direct_chart", check_direct_chart(c, {}), True)
    c = fresh(ctx)
    c.graphs = copy.deepcopy(ctx.graphs)
    s = c.graphs["D0948"]["released_values_GeV-2"]["mu=m_t"]["raw"]["0"]
    c.graphs["D0948"]["released_values_GeV-2"]["mu=m_t"]["raw"]["0"] = s[:-5] + ("1" if s[-5] != "1" else "2") + s[-4:]
    ctl("change_one_released_value", ["D0948", "mu=m_t", "raw", "eps^0"], "one printed digit changed",
        "release (values unchanged)", check_release(c, {}), ["D0948|mu=m_t|raw|0: value changed"])
    c = fresh(ctx)
    c.graphs = copy.deepcopy(ctx.graphs)
    rv = c.graphs["D432"]["released_values_GeV-2"]["mu=m_t"]
    rv["exp_uncertainty"]["-1"] = format(Dec(rv["exp_uncertainty"]["-1"]) / 10, "e")
    ctl("shrink_one_released_uncertainty", ["D432", "mu=m_t", "exp", "eps^-1"], "u / 10",
        "release (uncertainty unchanged)", check_release(c, {}), ["D432|mu=m_t|exp|-1: uncertainty changed"])
    c = fresh(ctx)
    c.table = copy.deepcopy(ctx.table)
    c.table["graphs"]["D0948"]["labels"] = [x for x in c.table["graphs"]["D0948"]["labels"] if not x.startswith("display-name clash")]
    ctl("drop_the_D0948_clash_label", "D0948", "the display-name clash label removed", "labels, for that graph only",
        sorted({b.split(":")[0] for b in check_labels(c, {})}), ["D0948"])
    c = fresh(ctx)
    c.table = copy.deepcopy(ctx.table)
    c.table["graphs"]["D0067"]["coordinator_labels"] = []
    ctl("drop_the_D0067_coordinator_label", "D0067", "the coordinator's post-hoc ruling removed",
        "labels, for that graph only", sorted({b.split(":")[0] for b in check_labels(c, {})}), ["D0067"])
    c = fresh(ctx)
    c.identity = copy.deepcopy(ctx.identity)
    ig = c.identity["graphs"]
    ig["D0947"]["stable_id"], ig["D0948"]["stable_id"] = ig["D0948"]["stable_id"], ig["D0947"]["stable_id"]
    ctl("swap_two_stable_ids", ["D0947", "D0948"], "identity fixture ids swapped", "identity",
        check_identity(c, {}), ["D0947: identity", "D0948: identity"])
    c = fresh(ctx)
    c.identity = copy.deepcopy(ctx.identity)
    c.identity["name_collisions"][0]["already_released"]["stable_id"] = IDS["D0948"]
    ctl("hide_the_D0948_name_collision", "identity", "released D0948 recorded with this package's id", "identity",
        check_identity(c, {}), ["D0948 name collision not recorded correctly"])
    c = fresh(ctx)
    c.catalogue = copy.deepcopy(ctx.catalogue)
    pref = str(HERE.relative_to(ROOT)).replace("\\", "/")
    c.catalogue["sources"].append({"id": "x-graphs", "title": "x", "path": pref + "/fixtures/graphs", "revision": None})
    ctl("directory_in_catalogue", "catalogue-entry.json", "a directory path added (the sector-253 entry had one)",
        "catalogue", check_catalogue(c, {}), [f"not a file of this package: {pref}/fixtures/graphs"])
    ctl("private_path_in_a_record", "records/numerator-record-s255.json", "a home-directory path appended", "hygiene",
        check_hygiene(ctx, {}, ("numerator-record-s255.json", (" /ho" + "me/someone/x").encode())), ["records/numerator-record-s255.json"])
    ctl("account_label_as_key_part", "review/ids-check.json", "an account label joined to a key by '_'", "hygiene",
        check_hygiene(ctx, {}, ("ids-check.json", ('{"' + "H" + "H_union_tables" + '": 1}').encode())), ["review/ids-check.json"])
    return out


def run():
    ctx = Ctx()
    out = {}
    check_manifest(ctx, out)
    check_records(ctx, out)
    check_direct_chart(ctx, out)
    check_rotation(ctx, out)
    check_exact_coefficients(ctx, out)
    check_reviewer_exact_coefficients(ctx, out)
    check_values(ctx, out)
    check_release(ctx, out)
    check_reviewer_values(ctx, out)
    check_d0067_d0068(ctx, out)
    check_masters(ctx, out)
    check_labels(ctx, out)
    check_identity(ctx, out)
    check_catalogue(ctx, out)
    check_hygiene(ctx, out)
    check_readme(ctx, out)
    ctl = controls(ctx)
    return {"schema": "pp-tth/t1-direct-chart-s251-s255/results/v1",
            "package": "T1 direct chart, s251 + s255: D0067, D0068, D0568, D0947, D0948, D157, D460, D143, D432 (GAUGE-DEPENDENT SUBSET)",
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
        print("%-28s %s  %s" % (k, "PASS" if v["pass"] else "FAIL", json.dumps(v.get("measured", ""), ensure_ascii=False)[:150]))
    for k, v in res["controls"].items():
        print("control %-34s %s" % (k, "fails as required" if v["failed_for_stated_reason"] else "DID NOT FAIL AS REQUIRED"))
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
