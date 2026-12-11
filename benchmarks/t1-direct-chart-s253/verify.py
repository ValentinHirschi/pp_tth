"""Offline verifier of the T1 direct-chart sector-253 Born-interference values (7 graphs; standard library only).

    python3 -B -I verify.py            # all checks and negative controls; compares with results.json; exit code 0 = pass
    python3 -B -I verify.py --write    # regenerate results.json (release steward only)

From the shipped exact numerators and exact reduction rows it rebuilds every master coefficient C_r[o] in exact
Gaussian-rational arithmetic (the producer's assembly rule) and requires exact equality with the shipped coefficients
and with the reviewer's own exact coefficients (from the reviewer's own reduction tables).  It derives the direct chart
from the public native kinematics, evaluates the T1 roots there, contracts with the shipped direct-chart master rows at
100 digits and recomputes every value and every uncertainty (master bound + rounding bound), which must agree with the
producer's 25-digit prints within half a unit in the last printed place.  It applies the print-precision release rule
and requires the released uncertainties to be exactly the rule's output, the released values to be the producer's
prints unchanged, and the released intervals to cover the rebuild everywhere.  It compares the reviewer's independent
values, the reviewer's nine independently computed master rows, the producer's 40-digit reprint (pilot erratum E3),
the labels and the release table, the stable ids and the D0944 name collision, then runs negative controls, each of
which must make a stated check fail.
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
GRAPHS = ["D0064", "D0060", "D0556", "D0940", "D0944", "D443", "D151"]
ORD = [-4, -3, -2, -1, 0]
SORD = [str(o) for o in ORD]
SCALES = ("mu=m_t", "mu^2=1GeV^2")
SERIES = [(sc, m) for sc in SCALES for m in ("raw", "exp")]
MT_FR = Fr(3048725841497293, 2 ** 44)  # binary64(173.3)
assert float(MT_FR) == 173.3
REVIEW_SHA = "68624ced4ba6fd883071e31bd4ca64d266986b68850ec3ba4baef1d49593655c"
PRODUCER_SHA = "abbc2220b402bf3bcefe633b6a965a084112a53ab763c5f0f1cf0aa0b7cc15cb"
PILOT_SHA = "388c33cfd3cb3a68ade5424baedc32ba77307d647361f97fa3e44c9f20711f09"
IDS = {"D0064": "7768a00070f1bd77973c9e6c89ef0ee0", "D0060": "102c4abe6a383f6796c069a45c1c856c",
       "D0556": "22aa4a91f8426c213fff6193f78ec0c6", "D0940": "3ad7f165573015c917fa94c494825cbe",
       "D0944": "13e3111fc50ed2435aa3eb880c62bfc4", "D443": "05d23c4e5a0272c62c13dd8d79150b21",
       "D151": "de060e8d8613b34c7ebfb1c1140377f3"}
CELLS = {"D0064": "gg-two_loop_born-0", "D0060": "gg-two_loop_born-0", "D0556": "gg-two_loop_born-0",
         "D0940": "gg-two_loop_born-1", "D0944": "gg-two_loop_born-1", "D443": "qqbar-two_loop_born-0",
         "D151": "qqbar-two_loop_born-0"}
NATIVE = {"D0940": "D3766", "D0944": "D3770"}
RELEASED_D0944 = "1653c4133c2130415bceb71ad2a70800"
REVIEWER_CHECKED_ROWS = [1, 2, 3, 4, 7, 8, 11, 27, 29]
UNCHECKED_ROWS = [16, 17, 20, 23, 24, 34, 35, 36, 43, 44, 51, 52, 57, 59, 70, 71, 76, 77, 87, 102, 103, 104]
# coordinator's rule 1: which reviewer label (by its opening words) each graph must carry
LABEL_RULES = {"bare Feynman-gauge single graph": GRAPHS,
               "master rows 16,": GRAPHS,
               "printed 25 digits coarser than quoted u": ["D0556", "D443"],
               "A, N run as extension beyond the pre-registered sample": ["D0556", "D0940", "D0944"],
               "D0940/D0944 are native D3766/D3770": ["D0940", "D0944"],
               "numerator eps^1, eps^2 coefficients checked only as c0 - c1 + c2": ["D443"]}
README_STATEMENTS = ["GAUGE-DEPENDENT SUBSET", "not the released D0944", "1653c4133c2130415bceb71ad2a70800",
                     "D3766", "D3770", "half a unit in the last printed place", "12 entries", "Amendments 1 and 2",
                     "pilot-erratum-1", "Born gluon index", "not independently checked", "c0 - c1 + c2",
                     "sector-255", "python3 -B -I verify.py"]
PRIV_RE = re.compile(rb"/shared/|/home/|/common/|/tmp/|~/|vhirschi|claude-account|native-campaign|checks/|"
                     rb"(?<![A-Za-z0-9])(CC|OO|JJ|QQ|LL|HH|MM|AA|EE|PP|FF|DD|Neon)(?![A-Za-z0-9])|@[A-Za-z]")
SUFFIX_RE = re.compile(rb"-([A-Za-z0-9]{8})\b")


# ============================================================================================ helpers
def sha(b):
    return hashlib.sha256(b).hexdigest()


def private(b):
    if PRIV_RE.search(b):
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
        self.rec_prod = jl("records/producer-record.json")
        self.rec_rev = jl("records/review-record.json")
        self.rec_pilot = jl("records/pilot-record.json")
        self.erratum = jl("records/pilot-erratum-1.json")
        self.rev_asm = jl("review/reviewer-assembly.json")
        self.rev_masters = jl("review/masters-check.json")
        self.rev_nl1 = jl("review/numcheck6-nl1.json")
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
    A, nz, used, missing, rows, mixed = {}, 0, 0, [], set(), []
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
                mixed.append(k)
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
          "rows_used": sorted(rows), "missing": missing, "rows_64_65": mixed}
    ctx._A[g] = (A, st)
    return ctx._A[g]


def shipped_C(ctx, g):
    return {r: {o: (Fr(v[0]), Fr(v[1])) for o, v in s.items()} for r, s in ctx.graphs[g]["master_coefficients_exact"].items()}


def same_exact(a, b, scale_b=Fr(1)):
    keys = {(r, o) for r in a for o in a[r]} | {(r, o) for r in b for o in b[r]}
    z = (Fr(0), Fr(0))
    bad = []
    for r, o in sorted(keys):
        x, y = a.get(r, {}).get(o, z), b.get(r, {}).get(o, z)
        if (x[0] * scale_b, x[1] * scale_b) != y:
            bad.append(f"{r}|{o}")
    return len(keys), bad


def values(ctx, g):
    """rebuilt values and uncertainties (100-digit contraction of the shipped exact coefficients)."""
    if g in ctx._vals:
        return ctx._vals[g]
    A = shipped_C(ctx, g)
    rt = ctx.roots()
    mrows = ctx.masters["rows"]
    S = {n: C(0) for n in ORD}
    L1 = {n: Dec(0) for n in ORD}
    B = {n: Dec(0) for n in ORD}
    for r, ser in A.items():
        rn = ctx.masters["root_of_row"][r]
        rv = rt[rn] if rn else C(1)
        arv = cabs(rv)
        ws = mrows[r]
        z = [C(Dec(x["re"]), Dec(x["im"])) for x in ws]
        if ctx.flags.get("master_shift") and ctx.flags["master_shift"][0] == r:
            k0 = ctx.flags["master_shift"][1]
            z[k0] = (z[k0][0] + Dec(ctx.flags["master_shift"][2]), z[k0][1])
        e = [Dec(x["abs_error"]) for x in ws]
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
                t = cdiv(cmul(ac, z[k]), rv)
                S[n] = (S[n][0] + t[0], S[n][1] + t[1])
                L1[n] += cabs(t)
                B[n] += aa * e[k] / arv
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
    if ctx.prov["records"]["producer"]["sha256"] != PRODUCER_SHA:
        bad.append("producer pin")
    if ctx.prov["records"]["review"]["sha256"] != REVIEW_SHA:
        bad.append("review pin")
    if ctx.prov["records"]["pilot"]["sha256"] != PILOT_SHA:
        bad.append("pilot pin")
    if ctx.rec_rev["subject"].get("sha256") != PRODUCER_SHA:
        bad.append("review subject is not the producer record")
    if ctx.erratum["erratum_to"]["sha256"] != PILOT_SHA:
        bad.append("erratum is not to the pilot record")
    for g in GRAPHS:
        if ctx.rec_prod["graphs"][g]["values_GeV-2"] != ctx.graphs[g]["producer_values_GeV-2"]:
            bad.append(f"{g}: producer values differ from the record")
        if ctx.rec_prod["graphs"][g]["rows_used"] != ctx.graphs[g]["statistics"]["rows_used"]:
            bad.append(f"{g}: rows_used differ from the record")
    out["records"] = {"pass": not bad, "compared": 5 + 2 * len(GRAPHS), "measured": {"failures": bad}}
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


def check_exact_coefficients(ctx, out, only=None):
    bad, n, stats = [], 0, {}
    for g in only or GRAPHS:
        A, st = rebuild(ctx, g)
        k, diff = same_exact(A, shipped_C(ctx, g))
        n += k
        want = ctx.graphs[g]["statistics"]
        sbad = [x for x in ("words_nonzero", "zero_sector", "used", "rows_used") if st[x] != want[x]]
        if diff or sbad or st["missing"] or st["rows_64_65"]:
            bad.append(g)
        stats[g] = {"coefficients": k, "differ": diff[:5], "statistics_differ": sbad, "missing_words": len(st["missing"]),
                    "words_reaching_rows_64_65": len(st["rows_64_65"]), "words_used": st["used"],
                    "zero_sector_words": st["zero_sector"], "rows": len(st["rows_used"])}
    out["exact_coefficients"] = {"pass": not bad, "compared": n, "measured": {"failing_graphs": bad, "per_graph": stats}}
    return bad


def check_reviewer_exact_coefficients(ctx, out):
    bad, n, per = [], 0, {}
    for g in GRAPHS:
        rv = {r: {o: (Fr(v[0]), Fr(v[1])) for o, v in s.items()} for r, s in ctx.rev_asm["graphs"][g]["C_exact"].items()}
        k, diff = same_exact(shipped_C(ctx, g), rv, MT_FR)
        n += k
        per[g] = {"coefficients": k, "differ": len(diff)}
        if diff or ctx.rev_asm["graphs"][g]["missing"] or ctx.rev_asm["graphs"][g]["rows_used"] != ctx.graphs[g]["statistics"]["rows_used"]:
            bad.append(g)
    out["reviewer_exact_coefficients"] = {"pass": not bad, "compared": n,
                                          "measured": {"rule": "reviewer C_exact == shipped C x binary64(173.3), exactly",
                                                       "failing_graphs": bad, "per_graph": per}}
    return bad


def check_values(ctx, out, only=None):
    """rebuild vs the producer's 25-digit prints: values and uncertainties within half a unit in the last place."""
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
                                  "max_value_diff_in_units_of_last_printed_digit": float(worst["value"]),
                                  "max_uncertainty_diff_in_units_of_last_printed_digit": float(worst["uncertainty"])}}
    return sorted({b.split("|")[0] for b in bad})


def rule_entries(pv):
    out = []
    for sc, m in SERIES:
        for o in SORD:
            s, u = pv[sc][m][o], pv[sc][m + "_uncertainty"][o]
            if Dec(s) != 0 and halfulp(s) > Dec(u):
                out.append(f"{sc}|{m}|{o}")
    return out


def reviewer_eight(ctx):
    item = next(x for x in ctx.rec_rev["failures_first"] if "entries" in x)
    return sorted(f"{e['graph']}|{e['scale']}|{e['measure']}|{e['order']}" for e in item["entries"])


def check_print_precision_rule(ctx, out):
    bad, n, all_entries = [], 0, []
    for g in GRAPHS:
        gf = ctx.graphs[g]
        pv, rv = gf["producer_values_GeV-2"], gf["released_values_GeV-2"]
        want = rule_entries(pv)
        all_entries += [f"{g}|{e}" for e in want]
        if want != gf["print_precision_rule_entries"] or want != ctx.table["graphs"][g]["print_precision_rule_entries"]:
            bad.append(f"{g}: rule entries differ")
        for sc, m in SERIES:
            for o in SORD:
                n += 1
                if rv[sc][m][o] != pv[sc][m][o]:
                    bad.append(f"{g}|{sc}|{m}|{o}: value changed")
                u, ru = pv[sc][m + "_uncertainty"][o], rv[sc][m + "_uncertainty"][o]
                exp_u = Dec(u) + halfulp(pv[sc][m][o]) if f"{sc}|{m}|{o}" in want else Dec(u)
                if Dec(ru) != exp_u or (f"{sc}|{m}|{o}" not in want and ru != u):
                    bad.append(f"{g}|{sc}|{m}|{o}: released u is not the rule's output")
    eight = reviewer_eight(ctx)
    extra = sorted(set(all_entries) - set(eight))
    ok_sets = set(eight) <= set(all_entries) and len(all_entries) == 12 and all(e.startswith("D0556|") and e.endswith("|-4") for e in extra)
    if not ok_sets:
        bad.append("entry set is not the reviewer's 8 plus D0556 eps^-4 (4 series)")
    if sorted(all_entries) != sorted(ctx.table["print_precision_rule_entries"]):
        bad.append("release-table entry list differs")
    out["print_precision_rule"] = {"pass": not bad, "compared": n,
                                   "measured": {"failures": bad[:10], "entries": len(all_entries),
                                                "reviewer_listed": len(eight), "beyond_reviewer_list": extra}}
    return bad


def check_released_coverage(ctx, out):
    """the released interval (producer print +- released u) holds the 100-digit rebuild at every entry; and the entries
    where the producer's own u does not hold it are exactly the reviewer's 8."""
    bad, n, over_u = [], 0, []
    for g in GRAPHS:
        v = values(ctx, g)
        gf = ctx.graphs[g]
        for sc, m in SERIES:
            for o in ORD:
                n += 1
                s = gf["released_values_GeV-2"][sc][m][str(o)]
                d = abs(v[sc][m][o] - Dec(s))
                if d > Dec(gf["released_values_GeV-2"][sc][m + "_uncertainty"][str(o)]):
                    bad.append(f"{g}|{sc}|{m}|{o}")
                if d > Dec(gf["producer_values_GeV-2"][sc][m + "_uncertainty"][str(o)]):
                    over_u.append(f"{g}|{sc}|{m}|{o}")
    same8 = sorted(over_u) == reviewer_eight(ctx)
    out["released_coverage"] = {"pass": not bad and same8, "compared": n,
                                "measured": {"not_covered": bad, "not_covered_by_producer_u": sorted(over_u),
                                             "equals_reviewer_list_of_8": same8}}
    return bad


def check_reviewer_values(ctx, out):
    bad, n, worst, worst_rel = [], 0, Dec(0), Dec(0)
    for g in GRAPHS:
        v = values(ctx, g)
        rv = ctx.rev_asm["graphs"][g]["values_GeV-2"]
        gf = ctx.graphs[g]
        for sc, m in SERIES:
            slack = Dec("1e-45") * series_max(v, sc, m)
            for o in ORD:
                n += 1
                s = rv[sc][m][str(o)]
                d = abs(v[sc][m][o] - Dec(s))
                worst = max(worst, d / ulp(s))
                worst_rel = max(worst_rel, d / series_max(v, sc, m))
                if d > halfulp(s) + slack:
                    bad.append(f"{g}|{sc}|{m}|{o}: reviewer vs rebuild")
                if abs(Dec(s) - Dec(gf["released_values_GeV-2"][sc][m][str(o)])) > Dec(gf["released_values_GeV-2"][sc][m + "_uncertainty"][str(o)]) + halfulp(s):
                    bad.append(f"{g}|{sc}|{m}|{o}: reviewer outside the released interval")
    out["reviewer_values"] = {"pass": not bad, "compared": n,
                              "measured": {"rule": "|reviewer - rebuild| <= half a unit in the reviewer's 30th digit + 1e-45 x series maximum (the reviewer contracts at 60 digits); reviewer inside every released interval",
                                           "failures": bad[:10], "max_diff_vs_rebuild_over_series_maximum": float("%.3g" % worst_rel),
                                           "max_diff_vs_rebuild_in_units_of_reviewer_last_digit": float("%.3g" % worst)}}
    return bad


def check_erratum_reprint(ctx, out):
    e3 = next(x for x in ctx.erratum["errata"] if x["id"] == "E3")
    bad, n = [], 0
    for g, d in e3["values_GeV-2_40_digits"].items():
        v = values(ctx, g)
        for sc in SCALES:
            for kind, x in d[sc].items():
                m = kind.split("_")[0]
                slack = Dec("1e-65") * series_max(v, sc, m)
                for o, s in x.items():
                    n += 1
                    if abs(v[sc][kind][int(o)] - Dec(s)) > halfulp(s) + slack:
                        bad.append(f"{g}|{sc}|{kind}|{o}")
    e3_listed = sorted(f"D443|" + e.split(":")[0].replace("|eps^", "|") for e in e3["entries"]["D443"])
    mine = sorted(f"D443|{e}" for e in rule_entries(ctx.graphs["D443"]["producer_values_GeV-2"]))
    ok_list = e3_listed == mine
    out["erratum_reprint"] = {"pass": not bad and ok_list, "compared": n + 1,
                              "measured": {"graphs": sorted(e3["values_GeV-2_40_digits"]), "failures": bad[:10],
                                           "E3_D443_entries_equal_rule_entries": ok_list}}
    return bad


def check_masters(ctx, out):
    bad, n = [], 0
    rows = sorted(r["row"] for r in ctx.rev_masters["rows"])
    used = sorted(int(r) for r in ctx.masters["rows"])
    for r in ctx.rev_masters["rows"]:
        ws = ctx.masters["rows"][str(r["row"])]
        for w in r["weights"]:
            k = w["weight"]
            n += 1
            d = cabs((Dec(w["mine_re"]) - Dec(ws[k]["re"]), Dec(w["mine_im"]) - Dec(ws[k]["im"])))
            if d > 10 * (Dec(ws[k]["abs_error"]) + Dec(w["my_error_est"])) or w["bank_abs_error"] != ws[k]["abs_error"]:
                bad.append(f"{r['row']}|{k}")
    unchecked = [r for r in used if r not in rows]
    ok = not bad and rows == REVIEWER_CHECKED_ROWS and unchecked == UNCHECKED_ROWS and ctx.rev_masters["M_pass"] is True
    out["masters"] = {"pass": ok, "compared": n,
                      "measured": {"rule": "|reviewer - shipped| <= 10 (abs_error + reviewer's error estimate) per weight",
                                   "rows_independently_checked": rows, "rows_not_independently_checked": unchecked,
                                   "failures": bad}}
    return bad


def check_labels(ctx, out):
    bad = []
    rt = ctx.rec_rev["release_table"]
    for g in GRAPHS:
        t = ctx.table["graphs"][g]
        if t["decision"] != "release-with-label" or rt[g]["decision"] != "release-with-label":
            bad.append(f"{g}: decision")
        if t["labels"] != rt[g]["labels"]:
            bad.append(f"{g}: labels not verbatim")
        if ctx.graphs[g]["labels"] != t["labels"] + t["steward_labels"]:
            bad.append(f"{g}: graph fixture labels")
        if bool(t["steward_labels"]) != bool(t["print_precision_rule_entries"]):
            bad.append(f"{g}: steward label vs rule entries")
        for start, gs in LABEL_RULES.items():
            has = any(lb.startswith(start) for lb in t["labels"])
            if has != (g in gs):
                bad.append(f"{g}: label '{start}' {'missing' if g in gs else 'unexpected'}")
        lb = next(x for x in t["labels"] if x.startswith("master rows 16,"))
        if [int(x) for x in re.findall(r"\d+", lb.split("not independently")[0])] != UNCHECKED_ROWS:
            bad.append(f"{g}: unchecked-row label lists other rows")
    out["labels"] = {"pass": not bad, "compared": len(GRAPHS) * (5 + len(LABEL_RULES)), "measured": {"failures": bad}}
    return bad


def check_identity(ctx, out):
    bad = []
    idg = ctx.identity["graphs"]
    for g in GRAPHS:
        for src, sid, cell in (("identity", idg[g]["stable_id"], idg[g]["cell"]),
                               ("graph fixture", ctx.graphs[g]["graph"]["stable_id"], ctx.graphs[g]["graph"]["cell"]),
                               ("release table", ctx.table["graphs"][g]["stable_id"], ctx.table["graphs"][g]["cell"]),
                               ("producer record", ctx.rec_prod["graphs"][g]["stable_id"], ctx.rec_prod["graphs"][g]["cell"])):
            if sid != IDS[g] or cell != CELLS[g]:
                bad.append(f"{g}: {src}")
    nl1 = {r["graph"]: r["native_route"] for r in ctx.rev_nl1["results"] if r["graph"] in NATIVE}
    if nl1 != NATIVE or {g: idg[g].get("native_route") for g in NATIVE} != NATIVE:
        bad.append("native routes")
    if any(g not in NATIVE and "native_route" in idg[g] for g in GRAPHS):
        bad.append("unexpected native route")
    # the already released D0944 (bank chart) is another graph
    rel = json.loads(gzip.decompress((ROOT / "benchmarks/t1-family-born-values/fixtures/graphs/D0944.json.gz").read_bytes()))
    rel_id = rel["graph"]["stable_id"]
    col = ctx.identity["name_collisions"]
    if rel_id != RELEASED_D0944 or rel_id == IDS["D0944"] or not col or col[0]["already_released"]["stable_id"] != rel_id:
        bad.append("D0944 name collision not recorded correctly")
    released_ids = set()
    for p in sorted((ROOT / "benchmarks/t1-family-born-values/fixtures/graphs").glob("*.json.gz")):
        released_ids.add(json.loads(gzip.decompress(p.read_bytes()))["graph"]["stable_id"])
    clash = sorted(set(IDS.values()) & released_ids)
    if clash or ctx.identity["stable_id_collisions"] != clash:
        bad.append(f"stable-id collision with released T1 graphs: {clash}")
    out["identity"] = {"pass": not bad, "compared": 4 * len(GRAPHS) + 4,
                       "measured": {"failures": bad, "released_T1_graphs_scanned": len(released_ids),
                                    "released_D0944_stable_id": rel_id, "this_D0944_stable_id": IDS["D0944"],
                                    "stable_id_collisions": clash}}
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
    g = copy.deepcopy(ctx.graphs["D443"])
    w = g["numerators"]["words"][7]
    w[1][0] = [str(Fr(w[1][0][0]) * Fr(1000001, 1000000)), str(Fr(w[1][0][1]) * Fr(1000001, 1000000))]
    c.graphs["D443"] = g
    ctl("corrupt_one_numerator", ["D443", "word 8", "eps^0"], "x (1 + 1e-6)", "exact_coefficients, for that graph only",
        check_exact_coefficients(c, {}), ["D443"])
    c = fresh(ctx, times_173=True)
    ctl("numerators_not_divided_by_m_t", "D0060", "P_w = producer coefficient (no division by binary64(173.3))",
        "exact_coefficients", check_exact_coefficients(c, {}, ["D0060"]), ["D0060"])
    c = fresh(ctx, drop_fold=True)
    ctl("symmetry_rows_not_folded", "D0556", "identified rows kept as their own rows", "exact_coefficients",
        check_exact_coefficients(c, {}, ["D0556"]), ["D0556"])
    c = fresh(ctx, flip_branch="sqrtG4")
    ctl("wrong_root_branch", "sqrtG4", "-principal root", "values, for every graph (all use sqrtG4)",
        check_values(c, {}), sorted(GRAPHS))
    c = fresh(ctx, master_shift=("16", 2, "1e-20"))
    ctl("perturb_one_unchecked_master", ["row 16", "weight 2", "Re"], "+ 1e-20 (above its abs_error)", "values, for every graph",
        check_values(c, {}), sorted(GRAPHS))
    c = fresh(ctx, gamma_factor=0)
    ctl("drop_exp_gamma", "exp measure", "exp(2 gamma_E eps) -> 1", "values", check_values(c, {}, ["D151"]), ["D151"])
    c = fresh(ctx, mu_power=1)
    ctl("one_loop_mu_factor", "mu^2 = 1 GeV^2", "(mu^2/m_t^2)^eps instead of ^(2 eps)", "values",
        check_values(c, {}, ["D0064"]), ["D0064"])
    c = fresh(ctx)
    c.perm = [0, 1, 3, 2]
    ctl("bank_chart_instead_of_direct", "chart", "bank permutation [0, 1, 3, 2]", "direct_chart", check_direct_chart(c, {}), True)
    c = fresh(ctx)
    c.graphs = copy.deepcopy(ctx.graphs)
    c.table = copy.deepcopy(ctx.table)
    for g in GRAPHS:
        rv = c.graphs[g]["released_values_GeV-2"]
        for sc, m in SERIES:
            rv[sc][m + "_uncertainty"] = dict(c.graphs[g]["producer_values_GeV-2"][sc][m + "_uncertainty"])
    ctl("release_rule_not_applied", "all graphs", "released u = producer u", "released_coverage (the reviewer's 8 not covered)",
        sorted(check_released_coverage(c, {})), reviewer_eight(ctx))
    c = fresh(ctx)
    c.graphs = copy.deepcopy(ctx.graphs)
    rv = c.graphs["D0556"]["released_values_GeV-2"]
    for sc, m in SERIES:
        rv[sc][m + "_uncertainty"]["-4"] = c.graphs["D0556"]["producer_values_GeV-2"][sc][m + "_uncertainty"]["-4"]
    got = check_print_precision_rule(c, {})
    ctl("rule_only_on_the_listed_8", "D0556 eps^-4", "rule applied to the reviewer's 8 entries only",
        "print_precision_rule (4 entries meet the criterion)", len([b for b in got if "released u" in b]), 4)
    c = fresh(ctx)
    c.graphs = copy.deepcopy(ctx.graphs)
    s = c.graphs["D0940"]["released_values_GeV-2"]["mu=m_t"]["raw"]["0"]
    c.graphs["D0940"]["released_values_GeV-2"]["mu=m_t"]["raw"]["0"] = s[:-5] + ("1" if s[-5] != "1" else "2") + s[-4:]
    got = check_print_precision_rule(c, {})
    ctl("change_one_released_value", ["D0940", "mu=m_t", "raw", "eps^0"], "last printed digit changed",
        "print_precision_rule (values unchanged)", got, ["D0940|mu=m_t|raw|0: value changed"])
    c = fresh(ctx)
    c.table = copy.deepcopy(ctx.table)
    c.table["graphs"]["D443"]["labels"] = [x for x in c.table["graphs"]["D443"]["labels"] if not x.startswith("numerator eps^1")]
    got = check_labels(c, {})
    ctl("drop_one_label", "D443", "the c0 - c1 + c2 label removed", "labels, for that graph only",
        sorted({b.split(":")[0] for b in got}), ["D443"])
    c = fresh(ctx)
    c.identity = copy.deepcopy(ctx.identity)
    ig = c.identity["graphs"]
    ig["D0940"]["stable_id"], ig["D0944"]["stable_id"] = ig["D0944"]["stable_id"], ig["D0940"]["stable_id"]
    ctl("swap_two_stable_ids", ["D0940", "D0944"], "identity fixture ids swapped", "identity",
        check_identity(c, {}), ["D0940: identity", "D0944: identity"])
    c = fresh(ctx)
    c.identity = copy.deepcopy(ctx.identity)
    c.identity["name_collisions"][0]["already_released"]["stable_id"] = IDS["D0944"]
    ctl("hide_the_D0944_name_collision", "identity", "released D0944 recorded with this package's id", "identity",
        check_identity(c, {}), ["D0944 name collision not recorded correctly"])
    ctl("private_path_in_a_record", "records/producer-record.json", "a home-directory path appended", "hygiene",
        check_hygiene(ctx, {}, ("producer-record.json", b" /home/someone/x")), ["records/producer-record.json"])
    return out


def run():
    ctx = Ctx()
    out = {}
    check_manifest(ctx, out)
    check_records(ctx, out)
    check_direct_chart(ctx, out)
    check_exact_coefficients(ctx, out)
    check_reviewer_exact_coefficients(ctx, out)
    check_values(ctx, out)
    check_print_precision_rule(ctx, out)
    check_released_coverage(ctx, out)
    check_reviewer_values(ctx, out)
    check_erratum_reprint(ctx, out)
    check_masters(ctx, out)
    check_labels(ctx, out)
    check_identity(ctx, out)
    check_hygiene(ctx, out)
    check_readme(ctx, out)
    ctl = controls(ctx)
    return {"schema": "pp-tth/t1-direct-chart-s253/results/v1",
            "package": "T1 direct chart, sector 253: D0064, D0060, D0556, D0940, D0944, D443, D151 (GAUGE-DEPENDENT SUBSET)",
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
