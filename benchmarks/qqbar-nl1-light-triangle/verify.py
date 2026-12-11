"""Offline verifier of the q qbar n_l^1 light-triangle Born-interference values (standard library only, no network).

    python3 -B -I benchmarks/qqbar-nl1-light-triangle/verify.py [--output RECEIPT.json]

From the shipped exact numerators, the reduction rows (shipped, or referenced by hash in the public T1 package), the
public T1 master bank and the T1 roots evaluated at the archived event, it rebuilds every master coefficient exactly,
applies the rows-64/65 rotation, recomputes every value (eps^-4..eps^0, raw and exp, mu = m_t and mu^2 = 1 GeV^2) and
every master bound, and checks hashes, conventions, labels and the release table.  Then it runs negative controls, each
of which must make a check fail.  Exit code 0 only if every check passes and every control fails.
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
SCALES = ("mu=m_t", "mu^2=1GeV^2")
RELEASED = {"D111", "D112", "D117", "D118", "D123", "D124"}
OPEN = {"D107", "D108", "D109", "D110"}
ROTATED = {"D111", "D112"}
MIXED = ("64", "65")
LABEL = ("500 GeV archived event only, eps^-4..eps^0; exact Born-projected numerators; uncertainty is the master error "
         "bound; reduction tables from the T1 grouped campaign (checked at fresh primes); not gauge invariant")
LABEL_ROT = "rows-64/65 rotation reproduced independently (two checks)"
ROTATION_RECORD = "t1-rows-64-65-rotation-independent.json"
REVIEW_RECORD = "qqbar-nl1-topline-and-light-triangle-independent.json"
_ABS = "|".join("/" + d + "/" for d in ("shared", "home", "common"))
_ACCT = r"\b(" + "|".join(c + c for c in "COJQLHMA") + r")\b"
_SCRATCH = r"(?<![\w/.])(" + "|".join(("stage" + "2", "scripts", "logs", "out", "pilot", "checks")) + r")/[\w./-]+"
PRIVATE = re.compile(_ABS + "|" + "claude" + "-account|" + _ACCT + "|" + _SCRATCH + "|"
                     + r"[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\.[A-Za-z]{2,}")
MT_FR = Fr(173.3)
_KCACHE = {}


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


def gauss(s):
    """deedc58 Gaussian-rational string: 're+im*I' (im may carry its own sign), 'im*I', 're' or '0'."""
    s = s.strip()
    if s == "0":
        return Fr(0), Fr(0)
    if s.endswith("*I"):
        b = s[:-2]
        if "+" in b:
            r, i = b.split("+")
            return Fr(r), Fr(i)
        return Fr(0), Fr(b)
    return Fr(s), Fr(0)


# ============================================================ loading
def load_ctx():
    prov_b = (HERE / "provenance.json").read_bytes()
    ctx = {"files": {}, "prov": json.loads(prov_b), "mt": fdec(MT_FR), "mu_power": 2, "gamma_factor": 1,
           "root_branch": 1, "flip_root": None, "chart_key": "chart"}
    for p in sorted(HERE.rglob("*")):
        if p.is_file() and "__pycache__" not in p.parts and p.name != "provenance.json":
            ctx["files"][str(p.relative_to(HERE))] = p.read_bytes()
    ctx["public"] = {k: (ROOT / k).read_bytes() for k in ctx["prov"]["public_inputs_sha256"]}
    ref = ctx["prov"]["referenced_public_file"]["path"]
    ctx["referenced"] = (ROOT / ref).read_bytes()
    parse(ctx)
    return ctx


def parse(ctx):
    f = ctx["files"]
    ctx["conv"] = json.loads(f["fixtures/conventions.json"])
    ctx["table"] = json.loads(f["fixtures/release-table.json"])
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
    ctx["red_pkg"] = json.loads(gzip.decompress(f["fixtures/reduction-rows.json.gz"]))
    ctx["red_ref"] = json.loads(gzip.decompress(ctx["referenced"]))
    rp, rr = ctx["red_pkg"], ctx["red_ref"]
    words = dict(rp["words"])
    for k in rp["words_by_reference"]:
        if k in rr["words"]:
            words[k] = rr["words"][k]
    ctx["red"] = {"words": words, "basis_rows": {k: rr["basis_rows"][k] for k in rp["basis_rows_by_reference"] if k in rr["basis_rows"]},
                  "nonzero_sectors": rr["nonzero_sectors"]}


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


def numerators(ctx, g):
    div = Fr(1) if ctx.get("no_173") else MT_FR
    out = []
    for w, cs in g["numerators"]["words"]:
        c = [tuple(x / div for x in gauss(s)) for s in cs]
        if ctx.get("shift_P"):
            c = [(Fr(0), Fr(0))] + c[:2]
        out.append((w, c))
    return out


def coefficients_from_words(ctx, g):
    """Exact C_r[o] (Gaussian rationals) per row, the stand-in rows 64/65 then rotated with Q; word-level |.| sums."""
    red = ctx["red"]
    nonzero = set(red["nonzero_sectors"])
    A, Wst, zero, used, missing = {}, {}, 0, 0, []
    for w, c in numerators(ctx, g):
        if word_sector(w) not in nonzero:
            zero += 1
            continue
        key = "|".join(map(str, w))
        if key not in red["words"]:
            missing.append(key)
            continue
        used += 1
        for t, cell in enumerate(red["words"][key]["terms"]):
            b = red["basis_rows"][str(cell["T1_row"])]
            fold = b["identified_with_row"] is not None and not ctx.get("drop_fold")
            r = str(b["identified_with_row"] if fold else b["row"])
            ck = (key, t, canon(cell))
            ks = _KCACHE.get(ck)
            if ks is None:
                num = pmul([Fr(x) for x in cell["function"]["numerator"]], [Fr(x) for x in b["denominator"]])
                lead, ser = series(num, [Fr(x) for x in cell["function"]["denominator"]], b["epsilon_power"])
                ks = _KCACHE[ck] = (False,) if lead is None else (True, lead - b["epsilon_power"], ser)
            if not ks[0]:
                continue
            _, lead, ser = ks
            dst, ab = A.setdefault(r, {}), Wst.setdefault(r, {})
            for i, sv in enumerate(ser):
                for j in range(3):
                    o = lead + i + j
                    if o > 0 or c[j] == (0, 0):
                        continue
                    v = (c[j][0] * sv, c[j][1] * sv)
                    x = dst.get(o, (Fr(0), Fr(0)))
                    dst[o] = (x[0] + v[0], x[1] + v[1])
                    ab[o] = ab.get(o, Dec(0)) + cabs((fdec(v[0]), fdec(v[1])))
    Q = rotation_Q(ctx)
    out, W = {}, {}
    for r, ser in A.items():
        for o, x in ser.items():
            v = (fdec(x[0]), fdec(x[1]))
            targets = [(r, C(1))] if r not in MIXED else [(m, Q[MIXED.index(r)][k]) for k, m in enumerate(MIXED)]
            for m, q in targets:
                d = out.setdefault(m, {})
                d[o] = cadd(d.get(o, C(0)), cmul(v, q))
                W.setdefault(m, {})[o] = W.get(m, {}).get(o, Dec(0)) + Wst[r][o] * cabs(q)
    return out, W, zero, used, missing


# ============================================================ checks
def check_pins(ctx):
    p = ctx["prov"]
    bad = [k for k, h in p["package_files_sha256"].items() if k not in ctx["files"] or sha(ctx["files"][k]) != h]
    extra = sorted(set(ctx["files"]) - set(p["package_files_sha256"]))
    badp = [k for k, h in p["public_inputs_sha256"].items() if sha(ctx["public"][k]) != h]
    src = p["private_sources_pinned"]["producer_record"]
    bads = [n for n, g in ctx["graphs"].items() if (g["source_record"]["name"], g["source_record"]["sha256"]) != (src["name"], src["sha256"])]
    ok = not bad and not extra and not badp and not bads
    return ok, {"package_files": len(p["package_files_sha256"]), "mismatched": bad, "unlisted": extra,
                "public_inputs": len(p["public_inputs_sha256"]), "public_mismatched": badp, "graph_source_record_mismatch": bads,
                "referenced_file_identical_to_release": sha(ctx["referenced"]) == p["referenced_public_file"]["sha256_at_commit"]}


def check_reduction_reference(ctx):
    """Every referenced word and basis row exists in the public T1 package file with the pinned hash."""
    rp, rr = ctx["red_pkg"], ctx["red_ref"]
    bad_w = [k for k, h in rp["words_by_reference"].items() if k not in rr["words"] or canon(rr["words"][k]) != h]
    bad_b = [k for k, h in rp["basis_rows_by_reference"].items() if k not in rr["basis_rows"] or canon(rr["basis_rows"][k]) != h]
    both = sorted(set(rp["words"]) & set(rp["words_by_reference"]))
    nz = canon(sorted(rr["nonzero_sectors"])) == rp["nonzero_sectors_sha256"]
    need = set()
    nonzero = set(rr["nonzero_sectors"])
    for g in ctx["graphs"].values():
        for w, _c in g["numerators"]["words"]:
            if word_sector(w) in nonzero:
                need.add("|".join(map(str, w)))
    uncovered = sorted(need - set(rp["words"]) - set(rp["words_by_reference"]))
    unused = sorted((set(rp["words"]) | set(rp["words_by_reference"])) - need)
    ok = not bad_w and not bad_b and not both and nz and not uncovered and not unused
    return ok, {"words_by_reference": len(rp["words_by_reference"]), "words_shipped": len(rp["words"]),
                "basis_rows_by_reference": len(rp["basis_rows_by_reference"]), "mismatched_words": bad_w[:5],
                "n_mismatched_words": len(bad_w), "mismatched_basis_rows": bad_b, "in_both": both,
                "nonzero_sectors_match": nz, "nonzero_sector_words_needed": len(need), "uncovered": uncovered[:5], "unused": unused[:5]}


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


def check_conventions(ctx):
    cv, ev, bank = ctx["conv"], ctx["events"]["archived"], ctx["bank"]
    native = [Fr(x) for x in ev["native"]]
    chart = [Fr(x) for x in ev[ctx["chart_key"]]]
    res = {
        "m_t_is_binary64_173.3": MT_FR == Fr(3048725841497293, 2 ** 44)
        and cv["event"]["m_t_GeV"].startswith("binary64(173.3) = 3048725841497293/17592186044416"),
        "native_event_matches_public_events_and_bank": [str(x) for x in native] == cv["event"][
            "native_h_s_t13_t14_t23_t24_in_units_of_m_t^2"] == bank["native_event_h_s_t13_t14_t23_t24"],
        "chart_is_the_bank_chart": [str(x) for x in chart] == cv["event"]["chart_v12_v23_v34_v45_v15_mTsq_qsq"]
        == bank["chart_v12_v23_v34_v45_v15_mt2_q2"],
        "chart_recomputed_from_native": chart_from_native(native) == chart,
        "s_over_h_is_16": native[1] / native[0] == 16,
        "pi_check": abs(float(PI) - math.pi) < 1e-15,
        "euler_gamma_check": abs(float(GAMMA) - 0.5772156649015329) < 1e-16,
        "quantity_normalisation_stated": "2 Im S / [(16 pi^2)^2 m_t]" in cv["quantity"],
        "mu_rule_stated": "(mu^2/m_t^2)^{2 eps}" in cv["scales"]["mu^2=1GeV^2"],
        "exp_measure_stated": "exp(2 gamma_E eps)" in cv["measures"]["exp"],
        "numerator_rule_stated": "binary64(173.3)" in cv["numerator_rule"],
        "bound_transport_stated": "|L| + 2 gamma_E" in cv["uncertainty_rule"]["transport"],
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
    bad, n, worst = [], 0, Dec(0)
    for gname, g in sorted(ctx["graphs"].items()):
        if only and gname not in only:
            continue
        A, W, zero, used, missing = coefficients_from_words(ctx, g)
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
    return not bad, {"coefficients_compared": n, "mismatched": bad[:10], "n_mismatched": len(bad),
                     "max_diff_over_word_sum": f"{worst:.2e}", "exact_arithmetic": "Gaussian rationals; rows 64/65 rotated at 60 digits"}


def values_all(ctx, g):
    S, L1, B = contract(ctx, g, shipped_vec(g))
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
    """All four variants of every value from the shipped coefficients, masters and recomputed roots."""
    worst, bad, n = Dec(0), [], 0
    for gname, g in sorted(ctx["graphs"].items()):
        if only and gname not in only:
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


def check_bounds(ctx):
    bad, n = [], 0
    for gname, g in sorted(ctx["graphs"].items()):
        mine = values_all(ctx, g)
        for scn in SCALES:
            for k in ("raw_bound", "exp_bound"):
                for o in ORD:
                    n += 1
                    r = D(g["values_GeV-2"][scn][k][str(o)])
                    if abs(mine[scn][k][o] - r) > Dec("1e-15") * abs(r) + Dec("1e-300"):
                        bad.append([gname, scn, k, o, str(mine[scn][k][o])[:20], str(r)])
    return not bad, {"bounds_compared": n, "mismatched": bad[:10], "n_mismatched": len(bad)}


def check_variants(ctx):
    """The exp and mu^2 = 1 GeV^2 values follow from raw mu = m_t by exp(c eps) (c = 2 gamma_E, 2 ln(1/m_t^2))."""
    L, g2 = factors(ctx)
    bad, n = [], 0
    for gname, g in sorted(ctx["graphs"].items()):
        V = g["values_GeV-2"]
        raw = {o: D(V["mu=m_t"]["raw"][str(o)]) for o in ORD}
        for scn, k, c in (("mu=m_t", "exp", g2), ("mu^2=1GeV^2", "raw", L), ("mu^2=1GeV^2", "exp", L + g2)):
            want = conv(raw, c)
            scl = conv({o: abs(x) for o, x in raw.items()}, abs(c))  # the inputs are 17-digit decimal strings
            for o in ORD:
                n += 1
                have = D(V[scn][k][str(o)])
                if abs(want[o] - have) > Dec("1e-15") * abs(have) + Dec("1e-16") * scl[o]:
                    bad.append([gname, scn, k, o])
    return not bad, {"entries_compared": n, "mismatched": bad[:10], "n_mismatched": len(bad)}


def check_labels(ctx):
    bad, zc_all = [], {}
    for gname, g in ctx["graphs"].items():
        lab = g["label"]
        V = g["values_GeV-2"]["mu=m_t"]
        zc = [str(o) for o in ORD if abs(D(V["raw"][str(o)])) <= D(V["raw_bound"][str(o)])]
        zc_all[gname] = zc
        want = LABEL + ("; " + LABEL_ROT if gname in ROTATED else "")
        if lab["text"] != want:
            bad.append([gname, "label text"])
        if lab["orders_compatible_with_zero_within_bound"] != zc:
            bad.append([gname, "zero-compatible orders", lab["orders_compatible_with_zero_within_bound"], zc])
        if lab["numerator_source"] != "exact" or "master error bound" not in lab["uncertainty_type"]:
            bad.append([gname, "numerator source / uncertainty type"])
        if "not gauge invariant" not in lab["gauge"] or "archived 500 GeV event only" not in lab["scope"]:
            bad.append([gname, "gauge / scope"])
        if "eps^-3 compatible with zero" not in lab["review_label"] or (gname in ROTATED) != ("rows 64/65" in lab["review_label"]):
            bad.append([gname, "review label"])
    return not bad, {"orders_compatible_with_zero": zc_all, "mismatched": bad}


def check_rows_64_65_rotation(ctx):
    Q = rotation_Q(ctx)
    pv = ctx["prov"]["private_sources_pinned"]
    res, detail = {}, {}
    users = {k for k, g in ctx["graphs"].items() if "rows_64_65_rotation" in g}
    rowusers = {k for k, g in ctx["graphs"].items() if set(MIXED) & set(g["root_of_row"])}
    res["only_D111_D112_use_and_carry_the_rotation"] = users == rowusers == ROTATED
    for gname in sorted(users):
        g = ctx["graphs"][gname]
        rot = g["rows_64_65_rotation"]
        ch = {c["record"]: c for c in rot["independent_checks"]}
        qs = {"shipped": (rot["Q_standin_from_canonical"], Dec("1e-35")),
              "rotation_review": (ch[ROTATION_RECORD]["Q_reviewer"], Dec("1e-35")),
              "release_review": (ch[REVIEW_RECORD]["Q_reviewer"], Dec("1e-24"))}
        for key, (q, tol) in qs.items():
            d = max(cabs(csub(Q[i][j], C(*q[i][j]))) / cabs(Q[i][j]) for i in range(2) for j in range(2) if cabs(Q[i][j]) > 0)
            detail[f"{gname} Q vs {key}"] = f"{d:.1e}"
            res[f"{gname}_Q_equals_{key}"] = d < tol
        a, b = ch[ROTATION_RECORD], ch[REVIEW_RECORD]
        res[f"{gname}_two_checks_pinned"] = (
            len(ch) == 2 and a["sha256"] == pv["rotation_review_record"]["sha256"]
            and a["content_sha256"] == pv["rotation_review_record"]["content_sha256"] and gname in pv["rotation_review_record"]["clears"]
            and b["sha256"] == pv["independent_review_record"]["sha256"]
            and b["content_signature"] == pv["independent_review_record"]["content_signature"])
        v = a["verdicts"]
        res[f"{gname}_rotation_review_verdicts"] = (v["structure"] == "PASS" and v["Q_vs_T1_rotation_bank"] == "AGREE"
                                                     and v["branches"] == "CONSISTENT" and v["values_s0"] == "AGREE"
                                                     and float(v["Q_max_rel_diff"]) < 1e-25)
        res[f"{gname}_reviewer_eps0_equals_value"] = abs(D(v["eps0_raw_mu_mt_reviewer"]) - D(g["values_GeV-2"]["mu=m_t"]["raw"]["0"])) \
            <= Dec("1e-15") * abs(D(g["values_GeV-2"]["mu=m_t"]["raw"]["0"]))
        c2 = dict(ctx, drop_rotation=True)
        A, _W, _z, _u, _m = coefficients_from_words(c2, g)
        S, _, _ = contract(ctx, g, A)
        S0, _, _ = contract(ctx, g, shipped_vec(g))
        rel = (S[0][1] - S0[0][1]) / S0[0][1]
        detail[f"{gname} eps0 change without rotation"] = f"{rel:+.4f}"
        res[f"{gname}_no_rotation_effect_as_reviewed"] = f"{rel:+.4f}" == a["no_rotation_effect_eps0_raw_mu_mt"]
    return all(res.values()), {**res, "detail": detail}


def check_release_table(ctx):
    t = ctx["table"]
    rel = {e["graph"]: e for e in t["graphs"] if e["status"] == "released"}
    op = {e["graph"]: e for e in t["graphs"] if e["status"].startswith("open")}
    res = {
        "released_six": set(rel) == RELEASED == set(ctx["graphs"]) and t["released"] == 6,
        "fixture_per_released_graph": all(e["fixture"] in ctx["files"] for e in rel.values()),
        "review_says_release_with_label": all(e["review_decision"] == "release with label" for e in rel.values()),
        "stable_ids_match": all(ctx["graphs"][k]["graph"]["stable_id"] == e["stable_id"] for k, e in rel.items()),
        "labels_match_fixtures": all(ctx["graphs"][k]["label"]["text"] == e["label"] for k, e in rel.items()),
        "values_equal_release_table": all(ctx["graphs"][k]["values_GeV-2"]["mu=m_t"]["raw"]["0"] == e["raw_eps0_mu_mt"] for k, e in rel.items()),
        "D107_D110_open_with_auxiliary_rho": set(op) == OPEN and all(
            "auxiliary rho" in e["reason"] and "outside the published master sectors" in e["reason"] and e["review_decision"] == "withhold"
            for e in op.values()),
        "word_coverage_counts_distinct_words": "119 (graph, word) incidences of 59 distinct words" in t["word_coverage"]
        and "exactly zero in the exact numerators" in t["word_coverage"],
        "cell": t["cell"] == "qqbar-two_loop_born-1" and all(g["graph"]["cell"] == t["cell"] for g in ctx["graphs"].values()),
    }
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
    need = ["D111", "D112", "D117", "D118", "D123", "D124", "D107", "D110", LABEL, LABEL_ROT, "Claude Opus 5.5, independent account",
            "59 distinct words", "auxiliary rho", "binary64(173.3)", "python3 -B -I benchmarks/qqbar-nl1-light-triangle/verify.py",
            "Q = M T^-1", "not gauge invariant", ROTATION_RECORD]
    miss = [x for x in need if x not in t]
    return not miss, {"missing": miss}


CHECKS = [("pins", check_pins), ("reduction_reference", check_reduction_reference), ("conventions", check_conventions),
          ("roots", check_roots), ("root_assignment", check_root_assignment), ("masters", check_masters),
          ("coefficients_from_words", check_coefficients_from_words), ("values", check_values), ("bounds", check_bounds),
          ("variants", check_variants), ("rows_64_65_rotation", check_rows_64_65_rotation), ("labels", check_labels),
          ("release_table", check_release_table), ("hygiene", check_hygiene), ("readme", check_readme)]


# ============================================================ negative controls
def controls(ctx):
    out = []

    def run(name, mutate, check, **kw):
        c = dict(ctx)  # flags live on the copy; mutated containers are deep-copied
        c["graphs"], c["table"], c["files"] = copy.deepcopy(ctx["graphs"]), copy.deepcopy(ctx["table"]), dict(ctx["files"])
        mutate(c)
        try:
            ok, _detail = check(c, **kw) if kw else check(c)
        except Exception as e:  # noqa: BLE001  a crash also counts as a failure of the mutated input
            ok, _detail = False, {"exception": repr(e)[:200]}
        out.append({"control": name, "check": check.__name__, "fails_as_required": not ok})

    g1 = "D117"
    rname = next(n for n in ctx["graphs"][g1]["roots"])

    def flip_root(c):
        c["flip_root"] = rname
    run(f"n1 sign of {rname} flipped", flip_root, check_values, only={g1})

    def mt173(c):
        c["mt"] = Dec(173)
    run("n2 m_t = 173 instead of binary64(173.3) in the normalisation", mt173, check_values, only={g1})

    def shift_eps(c):
        v = c["graphs"][g1]["master_coefficients"]["raw|mu=m_t"]
        c["graphs"][g1]["master_coefficients"]["raw|mu=m_t"] = {
            r: {str(int(o) + 1): x for o, x in s.items() if int(o) + 1 <= 0} for r, s in v.items()}
    run("n3 coefficients shifted by one eps order", shift_eps, check_values, only={g1})

    def mu_one_loop(c):
        c["mu_power"] = 1
    run("n4 mu rule (mu^2/m_t^2)^eps instead of ^(2 eps)", mu_one_loop, check_variants)

    def no_gamma(c):
        c["gamma_factor"] = 0
    run("n5 exp(2 gamma_E eps) measure factor dropped", no_gamma, check_variants)

    def tamper(c):
        k = "fixtures/graphs/D123.json.gz"
        b = bytearray(c["files"][k])
        b[len(b) // 2] ^= 1
        c["files"][k] = bytes(b)
    run("n6 one byte of a graph fixture changed", tamper, check_pins)

    def no173(c):
        c["no_173"] = True
    run("n7 numerators not divided by binary64(173.3)", no173, check_coefficients_from_words, only={g1})

    def swap_masters(c):
        g = c["graphs"][g1]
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
    run("n11b wrong chart: roots at events.json crossed_family_chart (D111 coefficients via Q)", wrong_chart,
        check_coefficients_from_words, only={"D111"})

    def drop_fold(c):
        c["drop_fold"] = True
    run("n12 symmetry fold of rows 1000+ dropped (D111)", drop_fold, check_coefficients_from_words, only={"D111"})

    def shift_p(c):
        c["shift_P"] = True
    run("n13 numerator P shifted by one eps order", shift_p, check_coefficients_from_words, only={g1})

    def drop_rotation(c):
        c["drop_rotation"] = True
    run("n14 rows-64/65 rotation dropped (D111)", drop_rotation, check_coefficients_from_words, only={"D111"})
    run("n14b rows-64/65 rotation dropped (D112)", drop_rotation, check_coefficients_from_words, only={"D112"})

    def transpose_rotation(c):
        c["transpose_rotation"] = True
    run("n15 rows-64/65 rotation transposed (D111)", transpose_rotation, check_coefficients_from_words, only={"D111"})

    def tamper_reference(c):
        c["red_ref"] = copy.deepcopy(ctx["red_ref"])
        k = next(iter(c["red_pkg"]["words_by_reference"]))
        c["red_ref"]["words"][k]["terms"][0]["function"]["numerator"][0] = str(Fr(c["red_ref"]["words"][k]["terms"][0]["function"]["numerator"][0]) + 1)
    run("n16 a referenced reduction row of the T1 package altered", tamper_reference, check_reduction_reference)

    def release_open(c):
        for e in c["table"]["graphs"]:
            if e["graph"] == "D107":
                e["status"] = "released"
    run("n17 open D107 marked released", release_open, check_release_table)

    def zc_label(c):
        c["graphs"]["D111"]["label"]["orders_compatible_with_zero_within_bound"] = ["-4", "-3"]
    run("n18 D111 eps^-2 zero-compatibility dropped from the label", zc_label, check_labels)

    def rot_label(c):
        c["graphs"]["D112"]["label"]["text"] = LABEL
    run("n19 D112 label without the rotation statement", rot_label, check_labels)
    return out


# ============================================================ main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--output", help="write the JSON receipt here (outside the package)")
    a = ap.parse_args()
    ctx = load_ctx()
    res = []
    for name, f in CHECKS:
        try:
            ok, detail = f(ctx)
        except Exception as e:  # noqa: BLE001
            ok, detail = False, {"exception": repr(e)[:300]}
        res.append({"check": name, "pass": bool(ok), "detail": detail})
        print(f"{'PASS' if ok else 'FAIL'}  {name}")
    ctl = controls(ctx)
    for c in ctl:
        print(f"{'ok  ' if c['fails_as_required'] else 'BAD '}  control {c['control']} -> {c['check']} "
              f"{'fails as required' if c['fails_as_required'] else 'DID NOT FAIL'}")
    allok = all(r["pass"] for r in res) and all(c["fails_as_required"] for c in ctl)
    receipt = {"verifier": "benchmarks/qqbar-nl1-light-triangle/verify.py", "python": sys.version.split()[0],
               "graphs": len(ctx["graphs"]), "checks": res, "negative_controls": ctl,
               "checks_passed": sum(r["pass"] for r in res), "checks_total": len(res),
               "controls_failing_as_required": sum(c["fails_as_required"] for c in ctl), "controls_total": len(ctl),
               "pass": allok}
    if a.output:
        Path(a.output).write_text(json.dumps(receipt, indent=1) + "\n")
    print(json.dumps({k: receipt[k] for k in ("graphs", "checks_passed", "checks_total",
                                              "controls_failing_as_required", "controls_total", "pass")}))
    sys.exit(0 if allok else 1)


if __name__ == "__main__":
    main()
