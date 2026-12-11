"""Offline verifier of the gg n_l^0 family M292c53ee32 (b46) batch-B Born-interference values (23 graphs; stdlib only).

    python3 -B -I verify.py            # all checks and negative controls; compares with results.json; exit code 0 = pass
    python3 -B -I verify.py --write    # regenerate results.json (release steward only)

From the shipped exact numerators and the exact reduction cells (rules lane, literal M292 basis rotated onto bank T1
rows) it rebuilds every master coefficient C_r[o] in exact Gaussian-rational arithmetic and compares it with the
producer's 40-digit coefficients; it evaluates the T1 roots at the public bank chart, contracts with the PUBLIC master
bank (benchmarks/oracle/native_planar/bank-archived.json.gz) at 110 digits and recomputes S, every value (2 Im S and
-2 Re S scaled; raw/exp x mu = m_t / mu^2 = 1 GeV^2; eps^-4..eps^0), every uncertainty (master bound + rounding bound)
and the complete / compatible-with-zero flags, which must agree with the producer's prints; it checks that the released
values are the producer's unchanged, compares the reviewer's own independent values, the identities and the
display-name collisions, then runs negative controls, each of which must make a stated check fail.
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

getcontext().prec = 110
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
CELL = "gg-two_loop_born-0"
ID20 = "D0921 D0923 D0929 D0931 D0935 D0937 D0955 D0963 D0969 D1880 D1881 D1885 D1886 D1911 D1912 D1914 D1931 D3497 D3500 D3501".split()
BH3 = "D0957 D0961 D0971".split()
GRAPHS = sorted(ID20 + BH3)
ORD = [-4, -3, -2, -1, 0]
VARIANTS = ["raw|mu=m_t", "exp|mu=m_t", "raw|mu^2=1GeV^2", "exp|mu^2=1GeV^2"]
MT_FR = Fr(3048725841497293, 2 ** 44)  # binary64(173.3)
assert float(MT_FR) == 173.3
PREC_BITS = 512
PRODUCER_SHA = "181f2dc03815b9a4bffd03636858af8943de840f39d2c8296ac91a2359b85e72"
REVIEW_SHA = "f915cbec7bd405d49622cb82b3799aac18daf97cfacee040b5a5a96756892386"
BANK = "benchmarks/oracle/native_planar/bank-archived.json.gz"
BANK_SHA = "cfc2e965acc9192d443ccd86aec32c2522d52bee1206189f636139ee4260afdc"
CONV = "benchmarks/t1-family-born-values/fixtures/conventions.json"
README_STATEMENTS = ["GAUGE-DEPENDENT SUBSET", "23 pass, 0 fail, 0 withhold", "fresh primes", "19,038", "634,524",
                     "eps -> eps + 1", "D0373", "graphs_expected", "names_match_batch_list", "archived 500 GeV",
                     "1 TeV", "gg-two_loop_born-1", "not committed", "python3 -B -I verify.py", "4 significant digits"]
PRIV_RE = re.compile(rb"/shared/|/home/|/common/|/tmp/|~/|vhirschi|claude-account|native-campaign|checks/|wckey|licen[cs]e.?key|"
                     rb"(?<![A-Za-z0-9])(CC|OO|JJ|QQ|LL|HH|MM|AA|EE|PP|FF|DD|Neon)(?![A-Za-z0-9])|@(?!bank\b)[A-Za-z]")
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
        self.graphs = {g: jl(f"fixtures/graphs/{g}.json") for g in GRAPHS}
        self.red = {c: jl(f"fixtures/reduction-{c}.json") for c in ("m292_id", "m292_beam_heavy")}
        self.table = jl("fixtures/release-table.json")
        self.identity = jl("fixtures/identity.json")
        self.prov = jl("fixtures/provenance.json")
        self.rec_prod = jl("records/producer-record.json")
        self.rec_rev = jl("records/review-record.json")
        self.rev_vals = jl("review/reviewer-values.json")
        self.bank_b = (ROOT / BANK).read_bytes()
        self.bank = json.loads(gzip.decompress(self.bank_b))
        self.conv = json.loads((ROOT / CONV).read_bytes())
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

    def masters(self):
        if self._masters is None:
            m = {}
            for e in self.bank["labels"]:
                ws = sorted(e["weights"], key=lambda w: w["weight"])
                z = [C(Dec(w["re"]), Dec(w["im"])) for w in ws]
                if self.flags.get("master_shift") and self.flags["master_shift"][0] == e["label"]:
                    k, d = self.flags["master_shift"][1:]
                    z[k] = (z[k][0] + Dec(d), z[k][1])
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
                                    "provenance_content_mismatches": cbad, "results_json": "checked by regeneration, not by hash"}}


def check_records(ctx, out):
    bad = []
    rp, rv = ctx.rec_prod, ctx.rec_rev
    if ctx.prov["records"]["producer"]["sha256"] != PRODUCER_SHA or ctx.prov["records"]["review"]["sha256"] != REVIEW_SHA:
        bad.append("record pins")
    if rv["subject"]["sha256"] != PRODUCER_SHA:
        bad.append("review subject is not the producer record")
    if rv["verdict"]["summary"] != "23 pass, 0 fail, 0 withhold of 23" or sorted(rv["verdict_per_graph"]) != GRAPHS \
            or set(rv["verdict_per_graph"].values()) != {"pass"}:
        bad.append("review verdict")
    vt = {x["name"]: x for x in rp["batchB"]["values_table"]}
    if sorted(vt) != GRAPHS:
        bad.append("producer values_table graph list")
    for g in GRAPHS:
        gf = ctx.graphs[g]
        if vt[g]["values_GeV-2"] != gf["released_values_GeV-2"]:
            bad.append(f"{g}: released values are not the record's")
        po = gf["producer_output"]["values_GeV-2"]
        for v in VARIANTS:
            for n in map(str, ORD):
                q, a = po[v][n], gf["released_values_GeV-2"][v][n]
                if a != [q["value"], q["second_component_minus2ReS"], q["uncertainty"], q["complete"], q["compatible_with_zero"]]:
                    bad.append(f"{g}|{v}|{n}: record value differs from the contraction output")
        if vt[g]["id"] != gf["graph"]["stable_id"] or vt[g]["chart"] != gf["graph"]["chart"]:
            bad.append(f"{g}: id/chart")
    # the producer's clerical metadata (disclosed): graphs_expected 1, names_match_batch_list false, against 23 rows
    meta = (rp["batchB"]["graphs_expected"], rp["batchB"]["names_match_batch_list"], rp["batchB"]["graphs_in_values_table"])
    files = rp["batchB"]["files"]
    pf = ctx.prov["producer_and_reviewer_files_sha256"]
    for k in ("out/contract/v3/batchB.json", "out/exact-batchB/graphs.json"):
        if pf.get("producer:" + k) != files[k]:
            bad.append(f"provenance pin {k}")
    if rp["worker_directory"] != "<withheld>":
        bad.append("worker_directory not withheld")
    out["records"] = {"pass": not bad, "compared": 4 + 2 * len(GRAPHS) * 21,
                      "measured": {"failures": bad[:10], "producer_clerical_metadata_graphs_expected_names_match_rows": list(meta)}}
    return bad


def check_public_inputs(ctx, out):
    ok_bank = sha(ctx.bank_b) == BANK_SHA == ctx.prov["public_inputs"][BANK]
    labels = {f"{r['label']}@{r['route']}" for c in ctx.rows.values() for r in c.values() if r["label"]}
    bank_labels = {e["label"] for e in ctx.bank["labels"]}
    routes = {r["route"] for c in ctx.rows.values() for r in c.values()}
    used = set()
    for g in GRAPHS:
        used |= set(ctx.graphs[g]["producer_output"]["rows_used"])
    ok = ok_bank and routes <= {"bank", "identity"} and all(u.endswith("@bank") and u[:-5] in bank_labels for u in used)
    out["public_inputs"] = {"pass": ok, "compared": len(used) + 1,
                            "measured": {"bank_sha256": sha(ctx.bank_b), "bank_pinned": ok_bank,
                                         "rows_used_by_batch": len(used), "all_rows_used_are_public_bank_rows": all(u.endswith("@bank") for u in used),
                                         "note": "unlabelled 'identity' basis rows are rule residuals with no master; no graph of this batch has a nonzero coefficient on them (values check: rows used equal, none unavailable)",
                                         "basis_routes": sorted(routes), "basis_rows_with_labels": len(labels)}}
    return not ok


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
        fail = q["id"] != ctx.graphs[g]["graph"]["stable_id"] or sorted(q["rows_used"]) != sorted(ctx.graphs[g]["producer_output"]["rows_used"]) \
            or not q["leading_poles_ok"]
        for v in VARIANTS:
            vmax = max(max(abs(res["vals"][v][k]["value"]), abs(res["vals"][v][k]["second"])) for k in ORD)
            for k in ORD:
                e = q["values_GeV-2"][v][str(k)]
                r = res["vals"][v][k]
                comb = r["u"] + Dec(e["uncertainty"])
                for x, s in ((r["value"], e["value_2ImS"]), (r["second"], e["second_m2ReS"])):
                    n += 1
                    d = abs(x - Dec(s))
                    worst = max(worst, d / comb if comb else d)
                    if vmax:
                        worst_rel = max(worst_rel, d / vmax)
                    if d > comb:
                        fail = True
                if e["complete"] != r["complete"] or e["compatible_with_zero"] != r["compatible"]:
                    fail = True
        if fail:
            bad.append(g)
    out["reviewer_values"] = {"pass": not bad, "compared": n,
                              "measured": {"rule": "the reviewer's own contraction (pre-registered R5): every value and second component within the combined uncertainty of the rebuild and the reviewer; flags and rows equal",
                                           "failing_graphs": bad, "max_diff_over_combined_uncertainty": float("%.3g" % worst),
                                           "max_diff_over_series_max": float("%.3g" % worst_rel)}}
    return bad


def check_identity(ctx, out):
    bad = []
    vt = {x["name"]: x for x in ctx.rec_prod["batchB"]["values_table"]}
    rg = {x["name"]: x for x in ctx.rec_rev["graphs"]}
    for g in GRAPHS:
        sid = ctx.graphs[g]["graph"]["stable_id"]
        chart = "m292_id" if g in ID20 else "m292_beam_heavy"
        for src, s, c, cell in (("graph fixture", sid, ctx.graphs[g]["graph"]["chart"], ctx.graphs[g]["graph"]["cell"]),
                                ("identity", ctx.identity["graphs"][g]["stable_id"], ctx.identity["graphs"][g]["chart"], ctx.identity["graphs"][g]["cell"]),
                                ("release table", ctx.table["graphs"][g]["stable_id"], ctx.table["graphs"][g]["chart"], ctx.table["graphs"][g]["cell"]),
                                ("producer record", vt[g]["id"], vt[g]["chart"], vt[g]["cell"]),
                                ("review record", rg[g]["id"], rg[g]["chart"], rg[g]["cell"])):
            if s != sid or c != chart or cell != CELL:
                bad.append(f"{g}: {src}")
        if ctx.identity["graphs"][g]["integral_family"] != "M292c53ee32":
            bad.append(f"{g}: family")
    ids = [ctx.graphs[g]["graph"]["stable_id"] for g in GRAPHS]
    if len(set(ids)) != len(ids):
        bad.append("duplicate stable id")
    for c in ctx.identity["display_name_collisions"]:
        if c["other_stable_id"] in ids or c["this_stable_id"] != ctx.graphs[c["display_name"]]["graph"]["stable_id"] or c["other_cell"] == CELL:
            bad.append(f"collision record {c['display_name']}")
    if ctx.identity["stable_id_collisions"]:
        bad.append("stable-id collision listed")
    out["identity"] = {"pass": not bad, "compared": 5 * len(GRAPHS) + 1 + len(ctx.identity["display_name_collisions"]),
                       "measured": {"failures": bad, "charts": {"m292_id": len(ID20), "m292_beam_heavy": len(BH3)},
                                    "display_name_collisions_recorded": [c["display_name"] for c in ctx.identity["display_name_collisions"]]}}
    return bad


def check_release_table(ctx, out):
    bad = []
    t = ctx.table
    for g in GRAPHS:
        r = t["graphs"][g]
        if r["decision"] != "release" or r["review_verdict"] != "pass" or r["review_verdict"] != ctx.rec_rev["verdict_per_graph"][g]:
            bad.append(g)
    if not any("GAUGE-DEPENDENT" in x for x in t["package_labels"]) or not any("archived 500 GeV" in x for x in t["package_labels"]):
        bad.append("package labels")
    out["release_table"] = {"pass": not bad, "compared": len(GRAPHS) + 1, "measured": {"failures": bad,
                            "counts": {"release": sum(1 for g in GRAPHS if t["graphs"][g]["decision"] == "release")}}}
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
                      "not_scanned": "verify.py (holds the patterns), results.json (generated)",
                      "note": "'@bank' (a master-row route suffix) is exempt from the at-sign rule"}}
    return hits


def check_readme(ctx, out):
    t = (HERE / "README.md").read_text()
    miss = [x for x in GRAPHS + [ctx.graphs[g]["graph"]["stable_id"] for g in GRAPHS] if x not in t]
    missn = [x for x in README_STATEMENTS if x not in t]
    out["readme"] = {"pass": not miss and not missn, "compared": 2 * len(GRAPHS) + len(README_STATEMENTS),
                     "measured": {"names_or_ids_missing": miss, "statements_missing": missn}}
    return miss + missn


# ============================================================================================ negative controls
def fresh(ctx, **flags):
    c = copy.copy(ctx)
    c.flags = dict(flags)
    c._A, c._V, c._roots, c._masters = {}, {}, None, None
    c._kc = ctx._kc
    return c


def controls(ctx):
    out = {}

    def ctl(name, target, change, must_fail, got, want):
        out[name] = {"target": target, "change": change, "check_that_must_fail": must_fail, "failures": got,
                     "failed_for_stated_reason": got == want}

    c = fresh(ctx)
    c.graphs = dict(ctx.graphs)
    gf = copy.deepcopy(ctx.graphs["D1880"])
    w = gf["numerators"]["requests"][3]
    x = gauss(w[1][0])
    w[1][0] = f"{x[0] * Fr(1000001, 1000000)}+{x[1] * Fr(1000001, 1000000)}*I".replace("+-", "-")
    c.graphs["D1880"] = gf
    ctl("corrupt_one_numerator", ["D1880", "request 4", "eps^0"], "x (1 + 1e-6)", "exact_coefficients, for that graph only",
        check_exact_coefficients(c, {}), ["D1880"])
    c = fresh(ctx, no_mt_division=True)
    ctl("numerators_not_divided_by_m_t", "D3497", "P_w = coefficient (no division by binary64(173.3))", "exact_coefficients",
        check_exact_coefficients(c, {}, ["D3497"]), ["D3497"])
    c = fresh(ctx, negate=True)
    ctl("negate_numerators", "D0957", "every numerator times -1", "exact_coefficients and values",
        check_exact_coefficients(c, {}, ["D0957"]) + check_values(c, {}, ["D0957"]), ["D0957", "D0957"])
    c = fresh(ctx, drop_root=True)
    ctl("drop_roots", "D0921", "every root_r -> 1", "values", check_values(c, {}, ["D0921"]), ["D0921"])
    c = fresh(ctx, gamma_factor=0)
    ctl("drop_exp_gamma", "exp measure", "exp(2 gamma_E eps) -> 1", "values", check_values(c, {}, ["D1885"]), ["D1885"])
    c = fresh(ctx, mu_power=1)
    ctl("one_loop_mu_factor", "mu^2 = 1 GeV^2", "(mu^2/m_t^2)^eps instead of ^(2 eps)", "values", check_values(c, {}, ["D3500"]), ["D3500"])
    c = fresh(ctx, master_shift=("T1[7]", 2, "1e-20"))
    users = sorted(g for g in GRAPHS if "T1[7]@bank" in ctx.graphs[g]["producer_output"]["rows_used"])
    ctl("perturb_one_bank_master", ["T1[7]", "weight 2", "Re"], "+ 1e-20 (above its abs_error)",
        "values, for exactly the graphs that use T1[7]", check_values(c, {}), users)
    c = fresh(ctx)
    c.graphs = copy.deepcopy(ctx.graphs)
    e = c.graphs["D0961"]["released_values_GeV-2"]["raw|mu=m_t"]["0"]
    e[0] = e[0][:-5] + ("1" if e[0][-5] != "1" else "2") + e[0][-4:]
    got = check_records(c, {})
    ctl("change_one_released_value", ["D0961", "raw|mu=m_t", "eps^0"], "one digit of the released value changed",
        "records (released values = the producer's)", [b.split(":")[0] for b in got], ["D0961", "D0961|raw|mu=m_t|0"])
    c = fresh(ctx)
    c.graphs = copy.deepcopy(ctx.graphs)
    e = c.graphs["D1912"]["producer_output"]["values_GeV-2"]["exp|mu=m_t"]["-1"]
    e["uncertainty"] = "%.3e" % (float(e["uncertainty"]) / 10)
    ctl("shrink_one_uncertainty", ["D1912", "exp|mu=m_t", "eps^-1"], "producer u / 10", "values", check_values(c, {}, ["D1912"]), ["D1912"])
    c = fresh(ctx)
    c.identity = copy.deepcopy(ctx.identity)
    ig = c.identity["graphs"]
    ig["D0921"]["stable_id"], ig["D0923"]["stable_id"] = ig["D0923"]["stable_id"], ig["D0921"]["stable_id"]
    ctl("swap_two_stable_ids", ["D0921", "D0923"], "identity fixture ids swapped", "identity", check_identity(c, {}),
        ["D0921: identity", "D0923: identity"])
    c = fresh(ctx)
    c.identity = copy.deepcopy(ctx.identity)
    col = next(x for x in c.identity["display_name_collisions"] if x["display_name"] == "D0957")
    col["other_stable_id"] = ctx.graphs["D0957"]["graph"]["stable_id"]
    ctl("hide_a_display_name_collision", "D0957", "the gg n_l^1 D0957 recorded with this package's id", "identity",
        check_identity(c, {}), ["collision record D0957"])
    ctl("private_path_in_a_record", "records/producer-record.json", "a home-directory path appended", "hygiene",
        check_hygiene(ctx, {}, ("producer-record.json.gz", b" /home/someone/x")), ["records/producer-record.json.gz"])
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
    check_release_table(ctx, out)
    check_hygiene(ctx, out)
    check_readme(ctx, out)
    ctl = controls(ctx)
    return {"schema": "pp-tth/gg-nl0-m292-b46-batchB/results/v1",
            "package": "gg n_l^0, family M292c53ee32 (b46), batch B: 23 graphs (GAUGE-DEPENDENT SUBSET)",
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
