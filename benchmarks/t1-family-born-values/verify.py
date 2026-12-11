"""Offline verifier of the T1-family per-graph Born-interference values, exact numerators (standard library only).

    python3 -B -I benchmarks/t1-family-born-values/verify.py [--output RECEIPT.json] [--graphs D0061,D098,...]

From the shipped exact numerators, the exact reduction rows (fixtures/reduction-rows.json.gz and its two supplements),
the public T1 master bank and the T1 roots evaluated at the archived event, it rebuilds every master coefficient in
exact Gaussian-rational arithmetic, applies the rows-64/65 rotation, proves the six exactly-zero graphs and the exact
zero of eps^-4 where all C_r[o <= -4] vanish, recomputes every value (eps^-4..eps^0, raw and exp, mu = m_t and
mu^2 = 1 GeV^2), every master bound, rounding bound and quoted uncertainty, and checks hashes, conventions, labels, the
release table, the fitted-to-exact supersession list and the embedding map.  Then it runs negative controls, each of
which must make a check fail.  Exit code 0 only if every check passes and every control fails.  --graphs restricts the
exact rebuild to some graphs (a quick run; the receipt then says it is partial and the exit code is 2).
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

getcontext().prec = 60
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
ORD = [-4, -3, -2, -1, 0]
SORD = [str(o) for o in ORD]
SCALES = ("mu=m_t", "mu^2=1GeV^2")
MIXED = ("64", "65")
EXPECTED_RELEASED = 108
ZERO = {"D0130", "D0131", "D0609", "D0612", "D0837", "D0838"}
POLES = {"D0506", "D0514", "D0554", "D0570", "D396", "D410", "D446", "D457", "D429", "D0542"}
EPS4_EXACT_ZERO_REQUIRED = {"D012", "D013", "D014", "D015"}
PP10 = {"D0110", "D0111", "D0522", "D0391", "D0392", "D016", "D017", "D106", "D144", "D429"}
FF5 = {"D0054", "D0058", "D0542", "D0934", "D0938"}
ROTATED = PP10 | FF5 | {"D0944"}
EMB = {"D002", "D006", "D0120", "D0122", "D0837", "D0838"}
B3_NEW = {"D0948", "D002", "D006", "D009", "D010", "D011", "D019"}
G6 = {"D009", "D010", "D011"}
GROUP_A = {"D0112", "D0526", "D0113", "D0393", "D0394", "D018", "D110", "D117", "D118", "D0948", "D019"}
GROUP_C = {"D0061", "D0062", "D0066", "D0070", "D0114", "D0115", "D020", "D021", "D0395", "D0396", "D0530", "D0554",
           "D0570", "D0941", "D0942", "D0944", "D0946", "D0950", "D0952", "D111", "D112", "D114", "D123", "D124", "D150",
           "D158", "D446", "D457"}
ELSEWHERE = {"D111", "D112"}
PREVIOUSLY_PUBLIC = 32
ROT1 = "t1-rows-64-65-rotation-independent.json"
ROT2 = "t1-rows-64-65-rotation-independent-batch2.json"
ROT3 = "t1-rows-64-65-rotation-independent-batch3.json"
TCHK = "t1-uncovered-words-23-independent.json"
RL = ("rl-bank-S127", "rl-bank-S223", "rl-bank-S255")
REC = "t1-family-grouped-values-stage2-batch2.json"
REV = "t1-family-grouped-values-stage2-batch2-independent.json"
REC3 = "t1-family-grouped-values-stage2-batch3.json"
REV3 = "t1-family-grouped-values-stage2-batch3-independent.json"
LBL_BARE = "bare Feynman-gauge single graph (not gauge invariant)"
LBL_V3 = "V3 passed (run level)"
LBL_GA = "V3 reach: chart-dependent masters fully cross-checked by V3"
LBL_GB = "V3 reach: no chart-dependent master rows; V3 cross-checks numerators and tables only"
LBL_GC = ("V3 reach: chart-dependent master rows not exercised by V3; these masters rest on the published-DE anchor "
          "(121c6269) and the transport benchmarks")
LBL_GPP = ("V3 reach: not classified by the V3 review (never frozen by the producer's gate, only withheld for rows 64/65, "
           "since cleared); chart-dependent rows 64/65 rest on the rotation check (33e0ea85) and the published-DE anchor "
           "(121c6269)")
LBL_B3_DIRECT = "V3 chart independence directly exercised (chart-sensitive master rows)"
LBL_B3_EMB = ("4 bank-chart embeddings, all give identical values (own numerators); master rows used (4, 29) have "
              "chart-independent values")
LBL_POLE = "real eps^-4 pole"
LBL_ZERO = "exactly zero at this chart and point (all contracted coefficients vanish in exact arithmetic)"
LBL_ROT_PP = ("rows-64/65 rotation independently reproduced with own assembly (33e0ea85); post-hoc parser fix in the check, "
              "disclosed; numerators, tables and master bank are shared inputs")
LBL_GFF = ("V3 reach: not classified by the V3 review (never frozen by the producer's gate, only withheld for rows 64/65 and "
           "tables, since cleared); chart-dependent rows 64/65 rest on the rotation check (d9a677f7) and the published-DE "
           "anchor (121c6269)")
LBL_ROT_FF = ("rows-64/65 rotation independently reproduced with own assembly (d9a677f7); producer's eps^0 values seen before "
              "the check's pre-registration, disclosed; numerators, tables and master bank are shared inputs")
LBL_TAB_FF = "tables S127, S223, S255 from the parametric-IBP rules lane, independently checked against own Laporta"
LBL_NUM_FF = "numerators read as data by the assembly check; independent numerator regeneration in progress"
LBL_ROT_D0944 = "rows-64/65 rotated stand-ins; rotation independently checked (0e98f2e2)"
LBL_EMB_A = "embedding variant 2 (the producer's choice); all 4 embeddings give identical values (reviewer's own assembly)"
LBL_EMB_B = ("embedding: stage-2 membership embedding (the producer's variant 2); the library default embedding has 1 word "
             "without a table")
REVIEWER = "Claude Opus 5.5, independent account"
_ABS = "|".join("/" + d + "/" for d in ("shared", "home", "common"))
_ACCT = r"\b(" + "|".join(c + c for c in "COJQLHMAEPF") + r")\b"
_SCRATCH = r"(?<![\w/.])(" + "|".join(("stage" + "2", "scripts", "logs", "out", "pilot", "checks")) + r")/[\w./-]+"
PRIVATE = re.compile(_ABS + "|" + "claude" + "-account|" + "native" + "-campaign|" + _ACCT + "|" + _SCRATCH + "|"
                     + r"[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\.[A-Za-z]{2,}")
MT_FR = Fr(173.3)
_KCACHE = {}
GAMMA_F = 0.57721566490153286  # binary64 constants of the published rounding-bound rule
LN_F = math.log(1.0 / 173.3 ** 2)


# ============================================================ numbers
def sha(b):
    return hashlib.sha256(b).hexdigest()


def canon(obj):
    return sha(json.dumps(obj, sort_keys=True, separators=(",", ":")).encode())


def D(x):
    return x if isinstance(x, Dec) else Dec(str(x))


def C(re_, im=0):
    return (D(re_), D(im))


def cadd(a, b):
    return (a[0] + b[0], a[1] + b[1])


def csub(a, b):
    return (a[0] - b[0], a[1] - b[1])


def cmul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def cdiv(a, b):
    n = b[0] * b[0] + b[1] * b[1]
    return ((a[0] * b[0] + a[1] * b[1]) / n, (a[1] * b[0] - a[0] * b[1]) / n)


def cabs(a):
    return (a[0] * a[0] + a[1] * a[1]).sqrt()


def cpow(a, n):
    out = C(1)
    for _ in range(n):
        out = cmul(out, a)
    return out


def csqrt(z, branch=1):
    """principal square root; a negative real radicand gives +i sqrt(-x). branch=-1 is a negative control."""
    a, b = z
    if b == 0 and a < 0:
        return (Dec(0), branch * (-a).sqrt())
    r = cabs(z)
    re_ = ((r + a) / 2).sqrt()
    im = ((r - a) / 2).sqrt()
    if b < 0:
        im = -im
    return (branch * re_, branch * im)


def fdec(x):
    return Dec(x.numerator) / Dec(x.denominator)


def pi_dec():
    def atan_inv(n):
        x, n2, k, s, term = Dec(1) / n, n * n, 0, Dec(0), Dec(1) / n
        while True:
            t = term / (2 * k + 1)
            if t == 0 or abs(t) < Dec(10) ** -(getcontext().prec + 2):
                return s
            s += t if k % 2 == 0 else -t
            term /= n2
            k += 1
    return 16 * atan_inv(5) - 4 * atan_inv(239)


def euler_gamma_dec(n=1000):
    bern = [Fr(1, 6), Fr(-1, 30), Fr(1, 42), Fr(-1, 30), Fr(5, 66), Fr(-691, 2730), Fr(7, 6), Fr(-3617, 510),
            Fr(43867, 798), Fr(-174611, 330)]
    H = sum(Dec(1) / k for k in range(1, n + 1))
    g = H - Dec(n).ln() - Dec(1) / (2 * n)
    for k, b in enumerate(bern, 1):
        g += Dec(b.numerator) / Dec(b.denominator) / (2 * k * Dec(n) ** (2 * k))
    return g


PI = pi_dec()
GAMMA = euler_gamma_dec()


def ev_formula(text, env):
    def ev(node):
        if isinstance(node, ast.Expression):
            return ev(node.body)
        if isinstance(node, ast.BinOp):
            x, y = ev(node.left), ev(node.right)
            if isinstance(node.op, ast.Add):
                return cadd(x, y)
            if isinstance(node.op, ast.Sub):
                return csub(x, y)
            if isinstance(node.op, ast.Mult):
                return cmul(x, y)
            if isinstance(node.op, ast.Div):
                return cdiv(x, y)
            if isinstance(node.op, ast.Pow) and isinstance(node.right, ast.Constant) and isinstance(node.right.value, int):
                return cpow(x, node.right.value)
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




def gfr(s):
    return Fr(s)


# ============================================================ loading
def load_ctx():
    prov_b = (HERE / "provenance.json").read_bytes()
    ctx = {"files": {}, "prov": json.loads(prov_b), "mt": fdec(MT_FR), "mu_power": 2, "gamma_factor": 1,
           "root_branch": 1, "flip_root": None, "chart_key": "chart", "only": None}
    for p in sorted(HERE.rglob("*")):
        if p.is_file() and "__pycache__" not in p.parts and p.name != "provenance.json":
            ctx["files"][str(p.relative_to(HERE))] = p.read_bytes()
    ctx["public"] = {k: (ROOT / k).read_bytes() for k in ctx["prov"]["public_inputs_sha256"]}
    parse(ctx)
    return ctx


def parse(ctx):
    f = ctx["files"]
    ctx["conv"] = json.loads(f["fixtures/conventions.json"])
    ctx["table"] = json.loads(f["fixtures/release-table.json"])
    ctx["sup"] = json.loads(f["fixtures/supersession.json"])
    ctx["emb"] = json.loads(f["fixtures/embeddings.json"])
    ctx["graphs"] = {}
    for k, b in f.items():
        if k.startswith("fixtures/graphs/") and k.endswith(".json.gz"):
            g = json.loads(gzip.decompress(b))
            ctx["graphs"][g["graph"]["display_name"]] = g
    bank = json.loads(gzip.decompress(ctx["public"]["benchmarks/oracle/native_planar/bank-archived.json.gz"]))
    ctx["bank"] = bank
    ctx["T1"] = {e["row"]: e for e in bank["labels"] if e["family"] == "T1"}
    ctx["events"] = json.loads(ctx["public"]["benchmarks/oracle/native_planar/events.json"])
    ctx["paper"] = json.loads(ctx["public"]["reduction/sector247_common_native84/paper-tables.json"])["rows"]
    ctx["red_orig"] = json.loads(gzip.decompress(f["fixtures/reduction-rows.json.gz"]))
    ctx["red_sup"] = json.loads(gzip.decompress(f["fixtures/reduction-rows-batch2.json.gz"]))
    ctx["red_ff5"] = json.loads(gzip.decompress(f["fixtures/reduction-rows-ff5.json.gz"]))
    merge_red(ctx)


def merge_red(ctx):
    o = ctx["red_orig"]
    words, basis = dict(o["words"]), dict(o["basis_rows"])
    for s in (ctx["red_sup"], ctx["red_ff5"]):
        words.update(s["words"])
        basis.update(s["basis_rows"])
    ctx["red"] = {"words": words, "basis_rows": basis, "nonzero_sectors": o["nonzero_sectors"]}


# ============================================================ physics helpers
def scale(ctx):
    return 2 / ((16 * PI * PI) ** 2 * ctx["mt"])


def factors(ctx):
    L = ctx["mu_power"] * (1 / (ctx["mt"] * ctx["mt"])).ln()
    g2 = 2 * GAMMA * ctx["gamma_factor"]
    return L, g2


def conv(x, c):
    return {k: sum((x[j] * c ** (k - j) / math.factorial(k - j) for j in ORD if j <= k), Dec(0)) for k in ORD}


def roots_at_event(ctx):
    key = (ctx["chart_key"], ctx["root_branch"])
    cache = ctx.setdefault("_roots", {})
    if key in cache:
        return cache[key]
    names = ("v12", "v23", "v34", "v45", "v15", "mTsq", "qsq")
    chart = [Fr(x) for x in ctx["events"]["archived"][ctx["chart_key"]]]
    env = {n: C(fdec(v)) for n, v in zip(names, chart)}
    out = {}
    for f in ctx["conv"]["roots"]["formulas"]:
        x = ev_formula(f["python"], env)
        if f["kind"] == "principal_sqrt":
            x = csqrt(x, ctx["root_branch"])
        env[f["name"]] = out[f["name"]] = x
    cache[key] = out
    return out


def root_of(ctx, g, r):
    name = g["root_of_row"][str(r)]
    if not name:
        return C(1)
    rv = roots_at_event(ctx)[name]
    if ctx["flip_root"] == name:
        rv = (-rv[0], -rv[1])
    return rv


def masters_of(g, r):
    m = g["masters"]["rows"][str(r)]
    return [C(*w) for w in m["weights"]], [D(e) for e in m["abs_error"]]


def contract(ctx, g, vec):
    """S_n, row-level L1_n and master bound B_n (before the 2/((16 pi^2)^2 m_t) factor); vec: row -> order -> complex."""
    S = {n: C(0) for n in ORD}
    L1 = {n: Dec(0) for n in ORD}
    B = {n: Dec(0) for n in ORD}
    for r, ser in vec.items():
        z, e = masters_of(g, r)
        rv = root_of(ctx, g, r)
        arv = cabs(rv)
        for o, a in ser.items():
            for n in ORD:
                k = n - int(o)
                if k < 0:
                    continue
                if k > 4:
                    raise AssertionError(f"term needs weight {k} > 4 (row {r}, order {o})")
                t = cdiv(cmul(a, z[k]), rv)
                S[n] = cadd(S[n], t)
                L1[n] += cabs(t)
                B[n] += cabs(a) * e[k] / arv
    return S, L1, B


def shipped_vec(g):
    return {r: {o: C(*x) for o, x in s.items()} for r, s in g["master_coefficients"]["raw|mu=m_t"].items()}


def rotation_Q(ctx):
    """g'_r = sum_m Q[r][m] g_m: stand-ins g' = M (X, Y), M = [[2, 3], [3, 2]]; canonical g = T (X, Y),
    T = [[sqrtN1, sqrtC1 sqrtN2], [sqrtN2, sqrtC1 sqrtN1]] (published T1 basis, principal roots); Q = M T^-1."""
    rt = roots_at_event(ctx)
    n1, n2, c1 = rt["sqrtN1"], rt["sqrtN2"], rt["sqrtC1"]
    T = [[n1, cmul(c1, n2)], [n2, cmul(c1, n1)]]
    det = csub(cmul(T[0][0], T[1][1]), cmul(T[0][1], T[1][0]))
    Ti = [[cdiv(T[1][1], det), cdiv((-T[0][1][0], -T[0][1][1]), det)],
          [cdiv((-T[1][0][0], -T[1][0][1]), det), cdiv(T[0][0], det)]]
    M = [[C(2), C(3)], [C(3), C(2)]]
    Q = [[cadd(cmul(M[i][0], Ti[0][j]), cmul(M[i][1], Ti[1][j])) for j in range(2)] for i in range(2)]
    if ctx.get("transpose_rotation"):
        Q = [[Q[j][i] for j in range(2)] for i in range(2)]
    if ctx.get("drop_rotation"):
        Q = [[C(1), C(0)], [C(0), C(1)]]
    return Q


# ============================================================ exact master coefficients from words x reduction rows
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



def chart_from_native(native):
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
    perm = [0, 1, 3, 2]

    def dot(a, b):
        return sum(a[i] * b[j] * g[perm[i]][perm[j]] for i in range(4) for j in range(4))
    P1, P2, P3, P4, P5 = [0, 0, -1, 0], [-1, -1, 1, 1], [0, 0, 0, -1], [1, 0, 0, 0], [0, 1, 0, 0]
    return [2 * dot(P1, P2), 2 * dot(P2, P3), 2 * dot(P3, P4), 2 * dot(P4, P5), 2 * dot(P1, P5), Fr(1), dot(P2, P2)]




# ============================================================ exact master coefficients from words x reduction rows
def numerators(ctx, g):
    """the shipped words: exact P_w[j] = deedc58 coefficient / binary64(173.3), as 'p/q' strings [re, im]."""
    out = []
    for w, cs, _mag in g["numerators"]["words"]:
        c = [(gfr(re_), gfr(im)) for re_, im in cs]
        if ctx.get("times_173"):
            c = [(x * MT_FR, y * MT_FR) for x, y in c]
        if ctx.get("shift_P"):
            c = [(Fr(0), Fr(0))] + c[:2]
        out.append((w, c))
    return out


def _flags(ctx):
    return tuple(bool(ctx.get(k)) for k in ("times_173", "shift_P", "drop_fold", "drop_rotation", "transpose_rotation")) + (
        ctx["chart_key"], ctx["root_branch"], id(ctx["red"]))


def coefficients_from_words(ctx, g):
    """Exact C_r[o] (Gaussian rationals) per row before the rotation; then the stand-in rows 64/65 rotated with Q at 60
    digits. Returns (rotated Decimal vector, word-level |.| sums, zero-sector words, words used, missing, exact vector)."""
    key = (id(g), _flags(ctx))
    cache = ctx.setdefault("_coef", {})
    if key in cache:
        return cache[key]
    red = ctx["red"]
    nonzero = set(red["nonzero_sectors"])
    A, Wst, zero, used, missing = {}, {}, 0, 0, []
    for w, c in numerators(ctx, g):
        if word_sector(w) not in nonzero:
            zero += 1
            continue
        k = "|".join(map(str, w))
        if k not in red["words"]:
            missing.append(k)
            continue
        used += 1
        for t, cell in enumerate(red["words"][k]["terms"]):
            b = red["basis_rows"][str(cell["T1_row"])]
            fold = b["identified_with_row"] is not None and not ctx.get("drop_fold")
            r = str(b["identified_with_row"] if fold else b["row"])
            ck = (k, t, id(cell), id(b))
            ks = _KCACHE.get(ck)
            if ks is None:
                num = pmul([Fr(x) for x in cell["function"]["numerator"]], [Fr(x) for x in b["denominator"]])
                lead, ser = series(num, [Fr(x) for x in cell["function"]["denominator"]], b["epsilon_power"])
                ks = _KCACHE[ck] = (False,) if lead is None else (True, lead - b["epsilon_power"], ser,
                                                                  [fdec(x) for x in ser])
            if not ks[0]:
                continue
            _, lead, ser, serd = ks
            dst, ab = A.setdefault(r, {}), Wst.setdefault(r, {})
            for j in range(3):
                cj = c[j]
                if cj == (0, 0):
                    continue
                acj = cabs((fdec(cj[0]), fdec(cj[1])))
                for i, sv in enumerate(ser):
                    o = lead + i + j
                    if o > 0:
                        break
                    if sv == 0:
                        continue
                    x = dst.get(o)
                    dst[o] = (cj[0] * sv, cj[1] * sv) if x is None else (x[0] + cj[0] * sv, x[1] + cj[1] * sv)
                    ab[o] = ab.get(o, Dec(0)) + acj * abs(serd[i])
    Q = rotation_Q(ctx)
    out, W = {}, {}
    for r, ser in A.items():
        for o, x in ser.items():
            v = (fdec(x[0]), fdec(x[1]))
            targets = [(r, C(1))] if r not in MIXED else [(m, Q[MIXED.index(r)][kk]) for kk, m in enumerate(MIXED)]
            for m, q in targets:
                d = out.setdefault(m, {})
                d[o] = cadd(d.get(o, C(0)), cmul(v, q))
                W.setdefault(m, {})[o] = W.get(m, {}).get(o, Dec(0)) + Wst[r][o] * cabs(q)
    res = (out, W, zero, used, missing, A)
    cache[key] = res
    return res


def selected(ctx, only=None):
    names = sorted(ctx["graphs"])
    if only:
        return [n for n in names if n in only]
    if ctx["only"]:
        return [n for n in names if n in ctx["only"]]
    return names


# ============================================================ checks
def check_pins(ctx):
    p = ctx["prov"]
    bad = [k for k, h in p["package_files_sha256"].items() if k not in ctx["files"] or sha(ctx["files"][k]) != h]
    extra = sorted(set(ctx["files"]) - set(p["package_files_sha256"]))
    badp = [k for k, h in p["public_inputs_sha256"].items() if sha(ctx["public"][k]) != h]
    srcs = {(r["name"], r["sha256"]) for r in (p["private_sources_pinned"]["producer_record_batch2"],
                                                p["private_sources_pinned"]["producer_record_batch3"])}
    reqs = p["private_sources_pinned"]["exact_request_files_sha256"]
    bads = [n for n, g in ctx["graphs"].items() if (g["source_record"]["name"], g["source_record"]["sha256"]) not in srcs
            or (g["source_record"]["name"] == REC3) != (n in B3_NEW or n in FF5 or n == "D0944")
            or (n in FF5) != (g["source_record"].get("values_file_sha256") == p["private_sources_pinned"]["values_file_ff5"]["sha256"])]
    badr = [n for n, g in ctx["graphs"].items()
            if reqs.get(f"{n} ({g['graph']['stable_id']})") != g["numerators"]["request_file_sha256"]]
    ok = not bad and not extra and not badp and not bads and not badr and len(reqs) == len(ctx["graphs"])
    return ok, {"package_files": len(p["package_files_sha256"]), "mismatched": bad, "unlisted": extra,
                "public_inputs": len(p["public_inputs_sha256"]), "public_mismatched": badp,
                "graph_source_record_mismatch": bads, "request_file_pin_mismatch": badr}


def check_reduction_rows(ctx):
    """The batch-2 supplement names the unchanged original file by hash, the ff5 supplement names both; the three are
    disjoint and together cover every nonzero-sector word of every released graph; unused words are exactly the listed
    ones; the 23 rules-lane words are in the ff5 supplement, each from one of the three checked tables."""
    o, s, f5 = ctx["red_orig"], ctx["red_sup"], ctx["red_ff5"]
    sup = s["supplements"]
    tchk = {c["name"]: c for c in ctx["table"]["decisions"]["tables_checks"]}.get(TCHK, {"clears": {}})
    rlw = [k for k, v in f5["words"].items() if v["table"] in RL]
    nonzero = set(o["nonzero_sectors"])
    need = set()
    for g in ctx["graphs"].values():
        for w, _c, _m in g["numerators"]["words"]:
            if word_sector(w) in nonzero:
                need.add("|".join(map(str, w)))
    have = set(o["words"]) | set(s["words"]) | set(f5["words"])
    rows_needed = {str(c["T1_row"]) for k in need & have for c in ctx["red"]["words"][k]["terms"]}
    res = {
        "supplement_names_the_original_by_hash": sup["file"] == "fixtures/reduction-rows.json.gz"
        and sup["sha256"] == sha(ctx["files"]["fixtures/reduction-rows.json.gz"]),
        "ff5_supplement_names_both_by_hash": f5["supplements"] == [
            {"file": "fixtures/reduction-rows.json.gz", "sha256": sha(ctx["files"]["fixtures/reduction-rows.json.gz"])},
            {"file": "fixtures/reduction-rows-batch2.json.gz", "sha256": sha(ctx["files"]["fixtures/reduction-rows-batch2.json.gz"])}],
        "words_disjoint": not (set(o["words"]) & set(s["words"])) and not ((set(o["words"]) | set(s["words"])) & set(f5["words"])),
        "basis_rows_disjoint": not (set(o["basis_rows"]) & set(s["basis_rows"]))
        and not ((set(o["basis_rows"]) | set(s["basis_rows"])) & set(f5["basis_rows"])),
        "rules_lane_words_are_the_23_and_their_tables_cleared": len(rlw) == 23
        and {t: sum(1 for k in rlw if f5["words"][k]["table"] == t) for t in RL} == {"rl-bank-S127": 9, "rl-bank-S223": 9, "rl-bank-S255": 5}
        and all(f5["rules_lane_tables"][t]["table_sha256"] == tchk["clears"].get(t, {}).get("table_sha256")
                and tchk["clears"][t]["verdict"] == "CLEARED" and tchk["clears"][t]["mismatches"] == 0 for t in RL),
        "ff5_words_used_only_by_the_five": all(
            not ({"|".join(map(str, w)) for w, _c, _m in g["numerators"]["words"]} & set(f5["words"]))
            for n, g in ctx["graphs"].items() if n not in FF5),
        "every_needed_word_covered": need <= have,
        "every_term_row_has_a_basis_row": rows_needed <= set(ctx["red"]["basis_rows"]),
        "unused_words_exactly_the_listed_ones": sorted(have - need) == sorted(s["unused_words_of_the_supplemented_file"]["words"])
        and s["unused_words_of_the_supplemented_file"]["count"] == len(have - need),
        "no_supplement_word_unused": not (set(s["words"]) - need) and not (set(f5["words"]) - need),
    }
    return all(res.values()), {**res, "words_needed": len(need), "original_words": len(o["words"]),
                               "supplement_words": len(s["words"]), "supplement_basis_rows": len(s["basis_rows"]),
                               "ff5_supplement_words": len(f5["words"]), "ff5_supplement_basis_rows": len(f5["basis_rows"]),
                               "unused_original_words": len(have - need)}


def check_conventions(ctx):
    cv, ev, bank = ctx["conv"], ctx["events"]["archived"], ctx["bank"]
    native = [Fr(x) for x in ev["native"]]
    chart = [Fr(x) for x in ev["chart"]]
    ur = cv["uncertainty_rule"]
    res = {
        "m_t_is_binary64_173.3": MT_FR == Fr(3048725841497293, 2 ** 44)
        and cv["event"]["m_t_GeV"].startswith("binary64(173.3) = 3048725841497293/17592186044416"),
        "m_H_125": cv["event"]["m_H_GeV"] == 125,
        "native_event_matches_public_events_and_bank": [str(x) for x in native] == cv["event"][
            "native_h_s_t13_t14_t23_t24_in_units_of_m_t^2"] == bank["native_event_h_s_t13_t14_t23_t24"],
        "chart_matches_public_events_and_bank": [str(x) for x in chart] == cv["event"][
            "chart_v12_v23_v34_v45_v15_mTsq_qsq"] == bank["chart_v12_v23_v34_v45_v15_mt2_q2"],
        "chart_recomputed_from_native": chart_from_native(native) == chart,
        "s_over_h_is_16": native[1] / native[0] == 16,
        "h_is_(125/m_t)^2_to_binary64": abs(float(native[0] * MT_FR ** 2 / 125 ** 2) - 1) < 1e-15,
        "pi_check": abs(float(PI) - math.pi) < 1e-15,
        "euler_gamma_check": abs(float(GAMMA) - 0.5772156649015329) < 1e-16,
        "quantity_normalisation_stated": "2 Im S / [(16 pi^2)^2 m_t]" in cv["quantity"],
        "mu_rule_stated": "(mu^2/m_t^2)^{2 eps}" in cv["scales"]["mu^2=1GeV^2"],
        "exp_measure_stated": "exp(2 gamma_E eps)" in cv["measures"]["exp"],
        "numerator_rule_exact": "binary64(173.3)" in cv["numerator_rule"] and "exact" in cv["numerator_rule"],
        "uncertainty_rule_stated": "1e-55 x word-level L1" in ur["rounding_bound"] and "exp(|L| eps)" in ur["master_bound"],
        "bank_convention_raw_measure": "no exp(eps*gamma_E)" in bank["convention"] and "mt^2 = mu^2 = 1" in bank["convention"],
    }
    return all(res.values()), res


def check_roots(ctx):
    rts = roots_at_event(ctx)
    bad, n = [], 0
    for gname, g in ctx["graphs"].items():
        for name, v in g["roots"].items():
            n += 1
            v = C(*v)
            if cabs(csub(rts[name], v)) > Dec(10) ** -35 * cabs(v):
                bad.append([gname, name])
    return (not bad and len(rts) == 14), {"roots_evaluated": len(rts), "graph_roots_compared": n, "mismatched": bad}


def check_root_assignment(ctx):
    bad = []
    for gname, g in ctx["graphs"].items():
        for r, name in g["root_of_row"].items():
            pub = sorted(set(re.findall(r"sqrt\w+", ctx["paper"][r])))
            if r in MIXED:
                if name is not None or pub != ["sqrtC1", "sqrtN1", "sqrtN2"] or "rows_64_65_rotation" not in g:
                    bad.append([gname, r, name, pub, "rows 64/65 need the rotation"])
                continue
            if pub != ([name] if name else []):
                bad.append([gname, r, name, pub])
    return not bad, {"mismatched": bad}


def check_masters(ctx):
    bad, n = [], 0
    for gname, g in ctx["graphs"].items():
        for r, m in g["masters"]["rows"].items():
            n += 1
            ws = sorted(ctx["T1"][int(r)]["weights"], key=lambda w: w["weight"])
            if m["weights"] != [[w["re"], w["im"]] for w in ws] or m["abs_error"] != [w["abs_error"] for w in ws]:
                bad.append([gname, r])
        if set(g["masters"]["rows"]) != set(g["master_coefficients"]["raw|mu=m_t"]):
            bad.append([gname, "row set differs from the coefficient rows"])
    return not bad, {"graph_rows_compared_with_public_bank": n, "mismatched": bad}


def check_coefficients_from_words(ctx, only=None):
    bad, n, worst, done = [], 0, Dec(0), 0
    for gname in selected(ctx, only):
        g = ctx["graphs"][gname]
        A, W, zero, used, missing, _ex = coefficients_from_words(ctx, g)
        done += 1
        st = g["statistics"]
        if missing or used != st["words_used"] or zero != st["zero_sector_words"] or len(g["numerators"]["words"]) != st["exact_nonzero_words"]:
            bad.append([gname, "words", len(missing), used, zero])
        prim = g["master_coefficients"]["raw|mu=m_t"]
        wl = g["word_level_abs_sum"]["by_row"]
        if set(A) != set(prim):
            bad.append([gname, "row set", sorted(A), sorted(prim)])
            continue
        for r in prim:
            for o in set(map(str, A[r])) | set(prim[r]):
                n += 1
                have = C(*prim[r].get(o, ["0", "0"]))
                mine = A[r].get(int(o), C(0))
                wsum = W[r].get(int(o), Dec(0))
                d = cabs(csub(have, mine))
                if d > Dec("1e-38") * (cabs(have) + wsum) or (o in wl.get(r, {}) and abs(D(wl[r][o]) - wsum) > Dec("1e-30") * wsum):
                    bad.append([gname, r, o])
                if wsum > 0:
                    worst = max(worst, d / wsum)
    return not bad, {"graphs_rebuilt": done, "coefficients_compared": n, "mismatched": bad[:10], "n_mismatched": len(bad),
                     "max_diff_over_word_sum": f"{worst:.2e}",
                     "exact_arithmetic": "Gaussian rationals; rows 64/65 rotated at 60 digits"}


def check_exact_zeros(ctx, only=None):
    """Exactly-zero graphs: every exact C_r[o] vanishes (masters independent => value exactly 0), and the shipped values
    and uncertainties are 0. eps^-4: where every exact C_r[o <= -4] vanishes, the shipped eps^-4 value is within its
    rounding-level uncertainty, and for D012-D015 it is given as exactly 0."""
    res, zero_found, eps4_zero, bad = {}, set(), set(), []
    for gname in selected(ctx, only):
        g = ctx["graphs"][gname]
        *_r, ex = coefficients_from_words(ctx, g)
        allzero = all(x == (0, 0) for s in ex.values() for x in s.values())
        if allzero:
            zero_found.add(gname)
        e4 = all(x == (0, 0) for s in ex.values() for o, x in s.items() if o <= -4)
        V = g["values_GeV-2"]
        if e4:
            eps4_zero.add(gname)
            if any(abs(D(V[sc][k]["-4"])) > D(V[sc][f"uncertainty_{k}"]["-4"]) for sc in SCALES for k in ("raw", "exp")):
                bad.append([gname, "eps^-4 coefficients vanish but |value| > uncertainty"])
            if gname in EPS4_EXACT_ZERO_REQUIRED and any(D(V[sc][k]["-4"]) != 0 for sc in SCALES for k in ("raw", "exp")):
                bad.append([gname, "eps^-4 must be given as exactly 0"])
        if allzero != (gname in ZERO) or allzero != g["label"]["exactly_zero_graph"]:
            bad.append([gname, "exactly-zero status"])
        if allzero and not all(V[sc][k][o] == "0" for sc in SCALES for k in ("raw", "exp", "uncertainty_raw", "uncertainty_exp") for o in SORD):
            bad.append([gname, "exactly-zero graph without 0 +- 0"])
    sel = set(selected(ctx, only))
    res["exactly_zero_graphs_are_the_six"] = zero_found == (ZERO & sel)
    res["D012_D015_eps^-4_exactly_zero"] = (EPS4_EXACT_ZERO_REQUIRED & sel) <= eps4_zero
    res["no_mismatch"] = not bad
    return all(res.values()), {**res, "exactly_zero": sorted(zero_found), "graphs_with_all_C_r[o<=-4]_zero": len(eps4_zero),
                               "mismatched": bad}


def values_all(ctx, g, vec=None):
    S, L1, B = contract(ctx, g, shipped_vec(g) if vec is None else vec)
    sc = scale(ctx)
    L, g2 = factors(ctx)
    raw = {n: sc * S[n][1] for n in ORD}
    l1 = {n: sc * L1[n] for n in ORD}
    rb = {n: sc * B[n] for n in ORD}
    out = {"mu=m_t": {"raw": raw, "exp": conv(raw, g2), "raw_bound": rb, "exp_bound": conv(rb, g2),
                      "_l1": l1, "_l1e": conv(l1, abs(g2))}}
    rmu, bmu = conv(raw, L), conv(rb, abs(L))
    out["mu^2=1GeV^2"] = {"raw": rmu, "exp": conv(rmu, g2), "raw_bound": bmu, "exp_bound": conv(bmu, g2),
                          "_l1": conv(l1, abs(L)), "_l1e": conv(conv(l1, abs(L)), abs(g2))}
    return out


def check_values(ctx, only=None):
    """All four variants of every nonzero graph from the shipped coefficients, masters and recomputed roots (exactly-zero
    graphs: check_exact_zeros)."""
    worst, bad, n = Dec(0), [], 0
    for gname in selected(ctx, only):
        g = ctx["graphs"][gname]
        if g["label"]["exactly_zero_graph"]:
            continue
        mine = values_all(ctx, g)
        for scn in SCALES:
            for k in ("raw", "exp"):
                l1 = mine[scn]["_l1" if k == "raw" else "_l1e"]
                for o in ORD:
                    n += 1
                    r = D(g["values_GeV-2"][scn][k][str(o)])
                    d = abs(mine[scn][k][o] - r)
                    if d > Dec("1e-15") * abs(r) + Dec("1e-30") * l1[o]:
                        bad.append([gname, scn, k, o, str(mine[scn][k][o])[:24], str(r)])
                    if l1[o] > 0:
                        worst = max(worst, d / (abs(r) + l1[o]))
    return not bad, {"values_compared": n, "mismatched": bad[:10], "n_mismatched": len(bad),
                     "max_diff_over_(|value|+L1)": f"{worst:.2e}"}


def check_bounds(ctx, only=None):
    bad, n = [], 0
    for gname in selected(ctx, only):
        g = ctx["graphs"][gname]
        mine = values_all(ctx, g)
        for scn in SCALES:
            comp = g["values_GeV-2"][scn]["components"]
            for k, key in (("raw_bound", "master_bound_raw"), ("exp_bound", "master_bound_exp")):
                for o in ORD:
                    n += 1
                    r = D(comp[key][str(o)])
                    if abs(mine[scn][k][o] - r) > Dec("1e-15") * abs(r) + Dec("1e-300"):
                        bad.append([gname, scn, k, o, str(mine[scn][k][o])[:20], str(r)])
    return not bad, {"bounds_compared": n, "mismatched": bad[:10], "n_mismatched": len(bad)}


def _propagate(noise, c):
    return {N: sum(abs(c[k]) * noise[str(int(N) - k)] for k in range(0, 5) if str(int(N) - k) in noise) for N in SORD}


def _series_exp(x):
    return [x ** k / math.factorial(k) for k in range(5)]


def rounding_rule(l1_strings):
    r = {o: 1e-55 * float(l1_strings.get(o, 0) or 0) for o in SORD}
    return {"mu=m_t": (r, _propagate(r, _series_exp(2 * GAMMA_F))),
            "mu^2=1GeV^2": (_propagate(r, _series_exp(2 * LN_F)), _propagate(r, _series_exp(2 * (GAMMA_F + LN_F))))}


def check_uncertainty_rule(ctx, only=None):
    """word-level L1 from the shipped word sums and masters; rounding bound 1e-55 x L1 carried by the published binary64
    rule; uncertainty = float(master bound) + rounding bound (%.3e) reproduced string for string; zero-compatible orders
    and the eps^-4 class recomputed."""
    bad, n = [], 0
    for gname in selected(ctx, only):
        g = ctx["graphs"][gname]
        V = g["values_GeV-2"]
        stated = g["word_level_abs_sum"]["word_level_L1_raw_per_order"]
        wvec = {r: {o: (D(x), Dec(0)) for o, x in s.items()} for r, s in g["word_level_abs_sum"]["by_row"].items()}
        S, L1, _B = contract_abs(ctx, g, wvec)
        sc = scale(ctx)
        for o in ORD:
            mine, st = sc * L1[o], D(stated.get(str(o), "0") or "0")
            if abs(mine - st) > Dec("5e-4") * st + Dec("1e-300"):
                bad.append([gname, "word-level L1", o, f"{mine:.4e}", str(st)])
        rr = rounding_rule(stated)
        ez = g["label"]["exactly_zero_graph"]
        for scn in SCALES:
            nr, nx = rr[scn]
            comp = V[scn]["components"]
            for o in SORD:
                n += 1
                want_r = "0" if ez else f"{float(comp['master_bound_raw'][o]) + nr[o]:.3e}"
                want_x = "0" if ez else f"{float(comp['master_bound_exp'][o]) + nx[o]:.3e}"
                if V[scn]["uncertainty_raw"][o] != want_r or V[scn]["uncertainty_exp"][o] != want_x \
                        or comp["rounding_bound_raw"][o] != f"{nr[o]:.1e}":
                    bad.append([gname, scn, o, "uncertainty"])
        if not ez:
            v, nr = V["mu=m_t"], rr["mu=m_t"][0]
            zc = [o for o in ("-3", "-2", "-1", "0") if abs(float(v["raw"][o])) <= float(v["components"]["master_bound_raw"][o]) + nr[o]]
            e4 = "zero within the rounding bound (no eps^-4 pole)" if abs(float(v["raw"]["-4"])) <= \
                float(v["components"]["master_bound_raw"]["-4"]) + nr["-4"] else "nonzero eps^-4 pole"
        else:
            zc, e4 = ["all (exact)"], "exactly zero (graph exactly zero)"
        if g["label"]["orders_compatible_with_zero_mu=m_t"] != zc or g["label"]["eps^-4"] != e4:
            bad.append([gname, "zero-compatible orders / eps^-4 class", zc, e4])
    return not bad, {"uncertainties_compared": 2 * n, "mismatched": bad[:10], "n_mismatched": len(bad)}


def contract_abs(ctx, g, wvec):
    """sum_r sum_o W_r[o] |g_r[n-o]| / |root_r| (word-level L1 before the scale factor)."""
    L1 = {n: Dec(0) for n in ORD}
    for r, ser in wvec.items():
        z, _e = masters_of(g, r)
        arv = cabs(root_of(ctx, g, r))
        for o, a in ser.items():
            for n in ORD:
                k = n - int(o)
                if 0 <= k <= 4:
                    L1[n] += a[0] * cabs(z[k]) / arv
    return None, L1, None


def check_variants(ctx, only=None):
    """The exp and mu^2 = 1 GeV^2 values follow from raw mu = m_t by exp(c eps) (c = 2 gamma_E, 2 ln(1/m_t^2))."""
    L, g2 = factors(ctx)
    bad, n = [], 0
    for gname in selected(ctx, only):
        V = ctx["graphs"][gname]["values_GeV-2"]
        raw = {o: D(V["mu=m_t"]["raw"][str(o)]) for o in ORD}
        for scn, k, c in (("mu=m_t", "exp", g2), ("mu^2=1GeV^2", "raw", L), ("mu^2=1GeV^2", "exp", L + g2)):
            want = conv(raw, c)
            scl = conv({o: abs(x) for o, x in raw.items()}, abs(c))
            for o in ORD:
                n += 1
                have = D(V[scn][k][str(o)])
                if abs(want[o] - have) > Dec("1e-15") * abs(have) + Dec("1e-16") * scl[o]:
                    bad.append([gname, scn, k, o])
    return not bad, {"entries_compared": n, "mismatched": bad[:10], "n_mismatched": len(bad)}


def check_rows_64_65_rotation(ctx):
    """Q from the published roots equals the shipped Q and each independent reviewer's Q; each rotated graph names a
    pinned rotation check that clears it, with the verdicts the release rests on."""
    Q = rotation_Q(ctx)
    pv = ctx["prov"]["private_sources_pinned"]
    checks = {c["name"]: c for c in ctx["table"]["decisions"]["rows_64_65_rotation_checks"]}
    res, detail = {}, {}
    users = {k for k, g in ctx["graphs"].items() if "rows_64_65_rotation" in g}
    rowusers = {k for k, g in ctx["graphs"].items() if set(MIXED) & set(g["root_of_row"])}
    res["rotated_graphs_are_the_sixteen"] = users == rowusers == ROTATED
    res["checks_pinned_in_release_table_and_provenance"] = all(
        checks[n]["sha256"] == pv["rows_64_65_rotation_checks"][n]["sha256"] for n in (ROT1, ROT2, ROT3))
    for gname in sorted(users):
        g = ctx["graphs"][gname]
        rot = g["rows_64_65_rotation"]
        ic = rot["independent_checks"]
        rec = ROT1 if gname == "D0944" else ROT3 if gname in FF5 else ROT2
        res[f"{gname}_one_check_named"] = len(ic) == 1 and ic[0]["record"] == rec and ic[0]["sha256"] == checks[rec]["sha256"] \
            and gname in checks[rec]["clears"] and gname in pv["rows_64_65_rotation_checks"][rec]["clears"]
        for key, q in (("shipped", rot["Q_standin_from_canonical"]), ("reviewer", ic[0]["Q_reviewer"])):
            d = max(cabs(csub(Q[i][j], C(*q[i][j]))) / cabs(Q[i][j]) for i in range(2) for j in range(2) if cabs(Q[i][j]) > 0)
            detail[f"{gname} Q vs {key}"] = f"{d:.1e}"
            res[f"{gname}_Q_equals_{key}"] = d < Dec("1e-35")
        v = ic[0]
        if gname == "D0944":
            vv = v["verdicts"]
            res["D0944_review_verdicts"] = (vv["structure"] == "PASS" and vv["tables_fresh_prime"] == "PASS"
                                            and vv["values"] == "AGREE" and vv["branches"] == "CONSISTENT"
                                            and float(vv["Q_vs_producer_max_rel"]) < 1e-25)
            rv = D(v["eps0_raw_mu_mt_reviewer_exact"])
        else:
            res[f"{gname}_check_verdict"] = (v["verdict"] == "clears" and v["all_20_entries_agree"] is True
                                             and float(v["max_deviation_over_tolerance"]) < 1
                                             and all(v["controls_fail_as_required"].values())
                                             and float(v["Q_vs_producer_rotation_bank_max_rel"]) < 1e-25
                                             and ("post_hoc_parser_fix" in v if gname in PP10 else "seen_before_preregistration" in v)
                                             and "shared_inputs" in v)
            rv = D(v["eps0_raw_mu_mt_reviewer"])
        x = D(g["values_GeV-2"]["mu=m_t"]["raw"]["0"])
        res[f"{gname}_reviewer_eps0_equals_value"] = abs(rv - x) <= Dec("1e-12") * abs(x)
    if "D0944" in users and (not ctx["only"] or "D0944" in ctx["only"]):
        g = ctx["graphs"]["D0944"]
        c2 = dict(ctx, drop_rotation=True)
        A, *_ = coefficients_from_words(c2, g)
        S, _, _ = contract(ctx, g, A)
        S0, _, _ = contract(ctx, g, shipped_vec(g))
        rel = (S[0][1] - S0[0][1]) / S0[0][1]
        reviewed = D(g["rows_64_65_rotation"]["independent_checks"][0]["no_rotation_effect_eps0_raw_mu_mt"]["D0944"])
        detail["D0944 eps0 change without rotation (exact numerators)"] = f"{rel:+.4f}"
        res["D0944_no_rotation_effect_as_reviewed_(fitted)"] = abs(rel - reviewed) < Dec("0.01")
    return all(res.values()), {**res, "detail": detail}


def reach_label(gname):
    if gname in PP10:
        return LBL_GPP
    if gname in FF5:
        return LBL_GFF
    return LBL_GA if gname in GROUP_A else LBL_GC if gname in GROUP_C else LBL_GB


def expected_labels(gname):
    lab = [LBL_BARE, LBL_V3, reach_label(gname)]
    if gname in B3_NEW:
        lab.append(LBL_B3_DIRECT if gname in ("D0948", "D019") else LBL_B3_EMB)
    if gname in POLES:
        lab.append(LBL_POLE)
    if gname in ZERO:
        lab.append(LBL_ZERO)
    if gname in ("D0120", "D0122"):
        lab.append(LBL_EMB_A)
    if gname in ("D0837", "D0838"):
        lab.append(LBL_EMB_B)
    if gname in PP10:
        lab.append(LBL_ROT_PP)
    if gname == "D0944":
        lab.append(LBL_ROT_D0944)
    if gname in FF5:
        lab += [LBL_ROT_FF, LBL_TAB_FF, LBL_NUM_FF]
    return lab


def check_labels(ctx):
    bad, poles = [], set()
    for gname, g in ctx["graphs"].items():
        lab = g["label"]
        if lab["labels"] != expected_labels(gname) or lab["text"] != "; ".join(lab["labels"]):
            bad.append([gname, "labels"])
        if lab["numerator_source"] != "exact" or "rounding bound" not in lab["uncertainty_type"] or "no fit-noise" not in lab["uncertainty_type"]:
            bad.append([gname, "numerator source / uncertainty type"])
        if "not gauge invariant" not in lab["gauge"] or "archived 500 GeV event only" not in lab["scope"] \
                or lab["public_value_of_this_graph_V2"] != "none exists":
            bad.append([gname, "gauge / scope / V2"])
        V = g["values_GeV-2"]["mu=m_t"]
        if not lab["exactly_zero_graph"] and abs(D(V["raw"]["-4"])) > D(V["uncertainty_raw"]["-4"]):
            poles.add(gname)
        if (lab["eps^-4"] == "nonzero eps^-4 pole") != (gname in POLES):
            bad.append([gname, "eps^-4 class"])
    return not bad and poles == POLES & set(ctx["graphs"]), {"real_eps^-4_poles": sorted(poles), "mismatched": bad}


def check_release_table(ctx):
    t = ctx["table"]
    rel = {e["graph"]: e for e in t["graphs"] if e["status"] == "released"}
    nr = {e["graph"]: e for e in t["not_released_graphs"]}
    cells = {}
    for e in rel.values():
        cells[e["cell"]] = cells.get(e["cell"], 0) + 1
    dec = t["decisions"]
    res = {
        "released_count": len(rel) == t["released"] == EXPECTED_RELEASED == len(ctx["graphs"]) and set(rel) == set(ctx["graphs"]),
        "fixture_per_released_graph": all(e["fixture"] in ctx["files"] and e["fixture"] == f"fixtures/graphs/{k}.json.gz" for k, e in rel.items()),
        "rows_match_fixtures": all(ctx["graphs"][k]["graph"]["stable_id"] == e["stable_id"] and ctx["graphs"][k]["graph"]["cell"] == e["cell"]
                                   and ctx["graphs"][k]["label"]["labels"] == e["labels"]
                                   and ctx["graphs"][k]["values_GeV-2"]["mu=m_t"]["raw"]["0"] == e["raw_eps0_mu_mt"]
                                   and ctx["graphs"][k]["values_GeV-2"]["mu=m_t"]["uncertainty_raw"]["0"] == e["uncertainty_raw_eps0_mu_mt"]
                                   for k, e in rel.items()),
        "cells_add_up": cells == t["released_by_cell"] and all(cells.get(c, 0) <= n for c, n in t["graphs_in_T1_by_cell"].items())
        and sum(t["graphs_in_T1_by_cell"].values()) == 110 == len(rel) + len(nr),
        "no_graph_not_released": not {k for k, e in nr.items() if e["status"] != "released elsewhere"} and t["not_released"] == 0,
        "the_five_held_graphs_released_with_both_checks": all(
            k in rel and "previously" in rel[k] and "independent check of the three rules-lane tables" in rel[k]["decision"]
            and "rows-64/65 rotation and assembly check of batch 3" in rel[k]["decision"]
            and ctx["graphs"][k]["tables_check"]["record"] == TCHK and ctx["graphs"][k]["tables_check"]["verdict"] == "tables cleared"
            and ctx["graphs"][k]["tables_check"]["sha256"] == ctx["prov"]["private_sources_pinned"]["tables_check"]["sha256"]
            and ctx["graphs"][k]["tables_check"]["other_words_in_tables_without_independent_check"] == 0 for k in FF5)
        and [c["name"] for c in dec["tables_checks"]] == [TCHK] and dec["tables_checks"][0]["reviewer"] == REVIEWER
        and len(dec["tables_checks"][0]["caveats"]) == 2,
        "D111_D112_released_elsewhere": {k for k, e in nr.items() if e["status"] == "released elsewhere"} == ELSEWHERE == set(t["released_elsewhere"]),
        "decisions_by_review_or_coordinator": all(
            (e["decision"].startswith("release with label (independent review of batch 2") and k not in ROTATED | B3_NEW)
            or (e["decision"].startswith("release with label (independent review of batch 3") and k in B3_NEW)
            or (k in PP10 and "rotation check of batch 2" in e["decision"])
            or (k in FF5 and e["decision"].startswith("released by the release coordinator after the independent check"))
            or (k == "D0944" and "released after independent rotation check" in e["decision"]) for k, e in rel.items()),
        "reviews_release_with_label": [r["release_with_label"] for r in dec["reviews"]] == [85, 10]
        and all(r["reviewer"] == REVIEWER for r in dec["reviews"]) and [r["name"] for r in dec["reviews"]] == [REV, REV3]
        and sum(1 for k in rel if k not in ROTATED | B3_NEW) == 85 and set(dec["reviews"][1]["released_here"]) == B3_NEW | {"D0944"},
        "V3_reach_groups": set(dec["V3"]["reach_groups"]["A_chart_dependent_masters_fully_cross_checked"]) == GROUP_A
        and set(dec["V3"]["reach_groups"]["C_chart_dependent_rows_not_exercised"]) == GROUP_C
        and set(dec["V3"]["reach_groups"]["B_no_chart_dependent_master_rows"]) == set(rel) - GROUP_A - GROUP_C - PP10 - FF5
        and len(dec["V3"]["reach_groups"]["B_no_chart_dependent_master_rows"]) == 56
        and set(dec["V3"]["reach_groups"]["not_classified_rows_64_65_check_graphs"]) == PP10
        and set(dec["V3"]["reach_groups"]["not_classified_rows_64_65_and_tables_check_graphs"]) == FF5
        and "D019 and D0948" in dec["V3"]["caveat_G1"],
        "previously_public": {k for k, e in rel.items() if e["previously_public"]} == set(ctx["sup"]["graphs"])
        and len(ctx["sup"]["graphs"]) == PREVIOUSLY_PUBLIC,
        "exactly_zero_and_poles_listed": set(dec["exactly_zero_graphs"]["graphs"]) == ZERO and set(dec["real_eps^-4_poles"]) == POLES,
        "batch_3_used_for_its_graphs": all(k in dec["batch_3"] for k in B3_NEW | {"D0944"}),
    }
    return all(res.values()), res


def check_supersession(ctx):
    """The 32 graphs public since the fitted release: exact numbers equal the current fixtures, every fitted value lies
    within its released uncertainty of the exact value (ratio recomputed), and the summary agrees."""
    s = ctx["sup"]
    bad, worst, outside, n = [], [], 0, 0
    for gname, e in s["graphs"].items():
        g = ctx["graphs"].get(gname)
        if g is None or g["graph"]["stable_id"] != e["stable_id"]:
            bad.append([gname, "no released fixture"])
            continue
        V = g["values_GeV-2"]
        mx = Dec(-1)
        for x in e["entries"]:
            n += 1
            sc, k, o = x["scale"], x["measure"], str(x["order"])
            if x["exact"] != V[sc][k][o] or x["exact_uncertainty"] != V[sc][f"uncertainty_{k}"][o]:
                bad.append([gname, sc, k, o, "exact value differs from the fixture"])
            d, u = abs(D(x["fitted"]) - D(x["exact"])), D(x["fitted_uncertainty"])
            r = d / u if u > 0 else (Dec(0) if d == 0 else Dec("Infinity"))
            if f"{r:.5e}" != x["|fitted-exact|/fitted_uncertainty"]:
                bad.append([gname, sc, k, o, "ratio"])
            outside += r > 1
            mx = max(mx, r)
        if f"{mx:.5e}" != e["max_|fitted-exact|/fitted_uncertainty"]:
            bad.append([gname, "max ratio"])
        worst.append((mx, gname))
    worst.sort(reverse=True)
    res = {"no_mismatch": not bad, "no_fitted_value_outside_its_uncertainty": outside == 0 == s["result"]["entries_outside_the_fitted_uncertainty"],
           "entries": n == s["result"]["entries_compared"] == 20 * PREVIOUSLY_PUBLIC,
           "largest_listed": [x["graph"] for x in s["result"]["largest"]] == [w[1] for w in worst[:6]]}
    return all(res.values()), {**res, "largest": [[w[1], f"{w[0]:.3e}"] for w in worst[:6]], "mismatched": bad[:10]}


def check_embeddings(ctx):
    em = ctx["emb"]["graphs"]
    res = {"six_graphs": set(em) == EMB}
    for gname, e in em.items():
        ch = e["chosen_variant"]
        vs = e["variants"]
        ok = [v["variant"] for v in vs] == [0, 1, 2, 3] and vs[ch]["nonzero_words_outside_the_fitted_support"] == 0
        g = ctx["graphs"].get(gname)
        if e["released_here"] != (g is not None):
            ok = False
        if g is not None:
            ok = ok and g["graph"]["embedding"] == {"variants": 4, "chosen_variant": ch, "map": "fixtures/embeddings.json"} \
                and g["graph"]["T1_denominator_powers"] == vs[ch]["T1_denominator_powers"] \
                and len(g["numerators"]["words"]) == vs[ch]["exact_words"] and g["graph"]["stable_id"] == e["stable_id"]
        res[gname] = ok
    f5 = ctx["emb"].get("single_embedding_graphs_added_ff5", {})
    res["ff5_entries"] = set(f5) == FF5 and all(
        e["variants"] == 1 and ctx["graphs"][k]["graph"]["stable_id"] == e["stable_id"]
        and ctx["graphs"][k]["graph"]["T1_denominator_powers"] == e["T1_denominator_powers"]
        and len(ctx["graphs"][k]["numerators"]["words"]) == e["exact_words"] for k, e in f5.items() if k in ctx["graphs"])
    res["others_single_embedding"] = all(g["graph"]["embedding"] == {"variants": 1} for k, g in ctx["graphs"].items() if k not in EMB | G6)
    res["D009_D011_reviewer_enumeration"] = all(ctx["graphs"][k]["graph"]["embedding"].get("reviewer_enumerated_bank_chart_embeddings") == 4
                                                for k in G6 if k in ctx["graphs"])
    res["statement"] = "all table-covered embeddings give identical values" in ctx["emb"]["statement"]
    return all(res.values()), res


def check_hygiene(ctx):
    hits = []
    texts = dict(ctx["files"])
    texts["provenance.json"] = json.dumps(ctx["prov"]).encode()
    for k, b in texts.items():
        if k.endswith(".gz"):
            b = gzip.decompress(b)
        m = PRIVATE.search(b.decode("utf-8", "replace"))
        if m:
            hits.append([k, m.group(0)])
    return not hits, {"files_scanned": len(texts), "hits": hits}


def check_readme(ctx):
    t = ctx["files"]["README.md"].decode()
    need = ["108 graphs", ROT3, TCHK, LBL_GFF, LBL_ROT_FF, LBL_TAB_FF, LBL_NUM_FF, "shares the family compiler",
            "no stored per-table hashes", "reduction-rows-ff5.json.gz", ROT1, ROT2, REC3, REV3, LBL_GA, LBL_GB, "G1", "G2", "G3", "G5", "only D019 and D0948", "Q = M T^-1", "D0837", "D012", "Claude Opus 5.5, independent account", "D0944",
            "python3 -B -I benchmarks/t1-family-born-values/verify.py", "binary64(173.3)", "2 Im S / [(16 pi^2)^2 m_t]",
            LBL_V3, LBL_POLE, LBL_ROT_PP, "supersession, not an erratum", "byte-exact copies", "edited after the record",
            "D0948", "D0054", "D111", "parser", "values.before-extra-tables.py.txt"]
    miss = [x for x in need if x not in t]
    return not miss, {"missing": miss}


CHECKS = [("pins", check_pins), ("reduction_rows", check_reduction_rows), ("conventions", check_conventions),
          ("roots", check_roots), ("root_assignment", check_root_assignment), ("masters", check_masters),
          ("coefficients_from_words", check_coefficients_from_words), ("exact_zeros", check_exact_zeros),
          ("values", check_values), ("bounds", check_bounds), ("uncertainty_rule", check_uncertainty_rule),
          ("variants", check_variants), ("rows_64_65_rotation", check_rows_64_65_rotation), ("labels", check_labels),
          ("release_table", check_release_table), ("supersession", check_supersession), ("embeddings", check_embeddings),
          ("hygiene", check_hygiene), ("readme", check_readme)]


# ============================================================ negative controls
def controls(ctx):
    out = []

    def run(name, mutate, check, **kw):
        c = dict(ctx)  # flags live on the copy; mutated containers are deep-copied
        c["_coef"] = {}
        c["graphs"] = dict(ctx["graphs"])
        c["table"], c["sup"], c["emb"], c["files"] = copy.deepcopy(ctx["table"]), copy.deepcopy(ctx["sup"]), copy.deepcopy(ctx["emb"]), dict(ctx["files"])
        mutate(c)
        try:
            ok, _detail = check(c, **kw) if kw else check(c)
        except Exception as e:  # noqa: BLE001  a crash also counts as a failure of the mutated input
            ok, _detail = False, {"exception": repr(e)[:200]}
        out.append({"control": name, "check": check.__name__, "fails_as_required": not ok})

    def own(c, gname):
        c["graphs"][gname] = copy.deepcopy(ctx["graphs"][gname])
        return c["graphs"][gname]

    g1 = next(n for n in ("D0952", "D098") if n in ctx["graphs"] and ctx["graphs"][n]["roots"])
    rname = next(iter(ctx["graphs"][g1]["roots"]))

    def flip_root(c):
        c["flip_root"] = rname
    run(f"n1 sign of {rname} flipped ({g1})", flip_root, check_values, only={g1})

    def mt173(c):
        c["mt"] = Dec(173)
    run("n2 m_t = 173 instead of binary64(173.3) in the normalisation", mt173, check_values, only={g1})

    def shift_eps(c):
        g = own(c, g1)
        v = g["master_coefficients"]["raw|mu=m_t"]
        g["master_coefficients"]["raw|mu=m_t"] = {r: {str(int(o) + 1): x for o, x in s.items() if int(o) + 1 <= 0} for r, s in v.items()}
    run("n3 coefficients shifted by one eps order", shift_eps, check_values, only={g1})

    def mu_one_loop(c):
        c["mu_power"] = 1
    run("n4 mu rule (mu^2/m_t^2)^eps instead of ^(2 eps)", mu_one_loop, check_variants, only={g1})

    def no_gamma(c):
        c["gamma_factor"] = 0
    run("n5 exp(2 gamma_E eps) measure factor dropped", no_gamma, check_variants, only={g1})

    def tamper(c):
        k = "fixtures/graphs/D123.json.gz"
        b = bytearray(c["files"][k])
        b[len(b) // 2] ^= 1
        c["files"][k] = bytes(b)
    run("n6 one byte of a graph fixture changed", tamper, check_pins)

    def times173(c):
        c["times_173"] = True
    run("n7 numerators multiplied back by binary64(173.3)", times173, check_coefficients_from_words, only={g1})

    def swap_masters(c):
        g = own(c, g1)
        rows = sorted(g["masters"]["rows"], key=int)
        g["masters"]["rows"][rows[0]], g["masters"]["rows"][rows[1]] = g["masters"]["rows"][rows[1]], g["masters"]["rows"][rows[0]]
    run("n8 masters of two rows swapped", swap_masters, check_masters)

    def private(c):
        c["files"]["README.md"] = c["files"]["README.md"] + ("\nsee " + "/" + "home/" + "someone/checks/scratch\n").encode()
    run("n9 private path in the README", private, check_hygiene)

    def branch(c):
        c["root_branch"] = -1
    run("n10 non-principal square-root branch", branch, check_roots)

    def wrong_chart(c):
        c["chart_key"] = "crossed_family_chart"
    run("n11 wrong chart: roots at events.json crossed_family_chart (values)", wrong_chart, check_values, only={g1})

    gfold = next(n for n in sorted(ctx["graphs"]) if not ctx["graphs"][n]["label"]["exactly_zero_graph"] and any(
        ctx["red"]["basis_rows"][str(t["T1_row"])]["identified_with_row"] is not None
        for w, _c, _m in ctx["graphs"][n]["numerators"]["words"] if "|".join(map(str, w)) in ctx["red"]["words"]
        for t in ctx["red"]["words"]["|".join(map(str, w))]["terms"]))

    def drop_fold(c):
        c["drop_fold"] = True
    run(f"n12 symmetry fold of rows 1000+ dropped ({gfold})", drop_fold, check_coefficients_from_words, only={gfold})

    def shift_p(c):
        c["shift_P"] = True
    run("n13 numerator P shifted by one eps order", shift_p, check_coefficients_from_words, only={g1})

    def drop_rotation(c):
        c["drop_rotation"] = True
    run("n14 rows-64/65 rotation dropped (D0944)", drop_rotation, check_coefficients_from_words, only={"D0944"})
    run("n14b rows-64/65 rotation dropped (D429)", drop_rotation, check_coefficients_from_words, only={"D429"})

    def transpose_rotation(c):
        c["transpose_rotation"] = True
    run("n15 rows-64/65 rotation transposed (D0110)", transpose_rotation, check_coefficients_from_words, only={"D0110"})

    gsup = next(n for n in sorted(ctx["graphs"]) if any("|".join(map(str, w)) in ctx["red_sup"]["words"]
                                                     for w, _c, _m in ctx["graphs"][n]["numerators"]["words"]))

    def tamper_supplement(c):
        c["red_sup"] = copy.deepcopy(ctx["red_sup"])
        k = next(k for k in sorted(c["red_sup"]["words"]) if any("|".join(map(str, w)) == k for w, _c, _m in c["graphs"][gsup]["numerators"]["words"]))
        f = c["red_sup"]["words"][k]["terms"][0]["function"]
        f["numerator"][0] = str(Fr(f["numerator"][0]) + 1)
        merge_red(c)
    run(f"n16 a supplement reduction row altered ({gsup})", tamper_supplement, check_coefficients_from_words, only={gsup})

    def zero_word(c):
        g = own(c, "D0130")
        w = g["numerators"]["words"]
        i = next(i for i, x in enumerate(w) if "|".join(map(str, x[0])) in c["red"]["words"])
        w[i] = [w[i][0], [[str(Fr(w[i][1][0][0]) + 1), w[i][1][0][1]]] + w[i][1][1:], w[i][2]]
    run("n17 one numerator of exactly-zero D0130 changed", zero_word, check_exact_zeros, only={"D0130"})

    def eps4_value(c):
        g = own(c, "D012")
        g["values_GeV-2"]["mu=m_t"]["raw"]["-4"] = "7.4896004897399246e-20"
    run("n18 D012 eps^-4 set back to the fitted 7.49e-20", eps4_value, check_exact_zeros, only={"D012"})

    def release_sixth(c):
        for e in c["table"]["not_released_graphs"]:
            if e["graph"] == "D111":
                e["status"] = "released"
                e["fixture"] = "fixtures/graphs/D111.json.gz"
        c["table"]["graphs"].append(dict(next(e for e in c["table"]["not_released_graphs"] if e["graph"] == "D111"),
                                         labels=[], decision="released"))
        c["table"]["released"] += 1
    run("n19 a 6th unreleased graph (D111, released elsewhere, not here) marked released", release_sixth, check_release_table)

    def drop_v3_label(c):
        g = own(c, "D0089")
        g["label"]["labels"] = [x for x in g["label"]["labels"] if x != LBL_V3]
        g["label"]["text"] = "; ".join(g["label"]["labels"])
    run("n20 V3 label dropped from D0089", drop_v3_label, check_labels)

    def drop_pole(c):
        g = own(c, "D429")
        g["label"]["labels"] = [x for x in g["label"]["labels"] if x != LBL_POLE]
        g["label"]["text"] = "; ".join(g["label"]["labels"])
    run("n21 eps^-4 pole label dropped from D429", drop_pole, check_labels)

    def lower_unc(c):
        g = own(c, g1)
        g["values_GeV-2"]["mu=m_t"]["uncertainty_raw"]["0"] = "1.000e-40"
    run("n22 one quoted uncertainty lowered below the rule", lower_unc, check_uncertainty_rule, only={g1})

    def sup_outside(c):
        x = c["sup"]["graphs"]["D098"]["entries"][-1]
        x["fitted"] = str(D(x["exact"]) + 2 * D(x["fitted_uncertainty"]))
    run("n23 a fitted value moved outside its uncertainty (supersession)", sup_outside, check_supersession)

    def emb_variant(c):
        c["emb"]["graphs"]["D0837"]["chosen_variant"] = 0
    run("n24 D0837 embedding switched to the library default (variant 0)", emb_variant, check_embeddings)

    def rot_record(c):
        g = own(c, "D016")
        g["rows_64_65_rotation"]["independent_checks"][0]["sha256"] = "0" * 64
    run("n25 D016 rotation check record hash changed", rot_record, check_rows_64_65_rotation)

    def pp_label(c):
        g = own(c, "D106")
        g["label"]["labels"] = [x for x in g["label"]["labels"] if x != LBL_ROT_PP]
        g["label"]["text"] = "; ".join(g["label"]["labels"])
    run("n26 D106 released without the rotation-check label", pp_label, check_labels)

    def reach_swap(c):
        g = own(c, "D0061")
        g["label"]["labels"] = [LBL_GA if x == LBL_GC else x for x in g["label"]["labels"]]
        g["label"]["text"] = "; ".join(g["label"]["labels"])
    run("n27 D0061 claimed fully V3-cross-checked (group C relabelled A)", reach_swap, check_labels)

    def ff_drop_num_label(c):
        g = own(c, "D0542")
        g["label"]["labels"] = [x for x in g["label"]["labels"] if x != LBL_NUM_FF]
        g["label"]["text"] = "; ".join(g["label"]["labels"])
    run("n28 D0542 released without the numerators-read-as-data label", ff_drop_num_label, check_labels)

    def ff_tamper_rl(c):
        c["red_ff5"] = copy.deepcopy(ctx["red_ff5"])
        k = next(k for k in sorted(c["red_ff5"]["words"]) if c["red_ff5"]["words"][k]["table"] == "rl-bank-S255")
        f = c["red_ff5"]["words"][k]["terms"][0]["function"]
        f["numerator"][0] = str(Fr(f["numerator"][0]) + 1)
        merge_red(c)
    run("n29 a rules-lane (S255) reduction row altered (D0054)", ff_tamper_rl, check_coefficients_from_words, only={"D0054"})

    def ff_rot_record(c):
        g = own(c, "D0934")
        g["rows_64_65_rotation"]["independent_checks"][0]["record"] = ROT2
    run("n30 D0934 rotation check swapped to the batch-2 record (which does not clear it)", ff_rot_record, check_rows_64_65_rotation)
    return out


# ============================================================ main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--output", help="write the JSON receipt here (outside the package)")
    ap.add_argument("--graphs", help="comma-separated graphs: restrict the exact rebuild (partial run, exit code 2)")
    a = ap.parse_args()
    ctx = load_ctx()
    if a.graphs:
        ctx["only"] = set(a.graphs.split(","))
    res = []
    for name, f in CHECKS:
        try:
            ok, detail = f(ctx)
        except Exception as e:  # noqa: BLE001
            ok, detail = False, {"exception": repr(e)[:300]}
        res.append({"check": name, "pass": bool(ok), "detail": detail})
        print(f"{'PASS' if ok else 'FAIL'}  {name}", flush=True)
    ctl = controls(ctx)
    for c in ctl:
        print(f"{'ok  ' if c['fails_as_required'] else 'BAD '}  control {c['control']} -> {c['check']} "
              f"{'fails as required' if c['fails_as_required'] else 'DID NOT FAIL'}")
    allok = all(r["pass"] for r in res) and all(c["fails_as_required"] for c in ctl)
    receipt = {"verifier": "benchmarks/t1-family-born-values/verify.py", "python": sys.version.split()[0],
               "graphs": len(ctx["graphs"]), "partial": sorted(ctx["only"]) if ctx["only"] else None,
               "checks": res, "negative_controls": ctl,
               "checks_passed": sum(r["pass"] for r in res), "checks_total": len(res),
               "controls_failing_as_required": sum(c["fails_as_required"] for c in ctl), "controls_total": len(ctl),
               "pass": allok and not ctx["only"]}
    if a.output:
        Path(a.output).write_text(json.dumps(receipt, indent=1) + "\n")
    print(json.dumps({k: receipt[k] for k in ("graphs", "partial", "checks_passed", "checks_total",
                                              "controls_failing_as_required", "controls_total", "pass")}))
    sys.exit(0 if receipt["pass"] else (2 if allok else 1))


if __name__ == "__main__":
    main()
