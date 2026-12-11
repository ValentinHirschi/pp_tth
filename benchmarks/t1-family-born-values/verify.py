"""Offline verifier of the T1-family per-graph Born-interference values (standard library only, no network).

    python3 -B -I benchmarks/t1-family-born-values/verify.py [--output RECEIPT.json]

Recomputes every released value (eps^-4..eps^0, raw and exp, mu = m_t and mu^2 = 1 GeV^2), the master bounds, the
fit-noise ESTIMATE and the quoted uncertainties from the shipped master coefficients, the public T1 master bank and
the T1 roots evaluated at the archived event; checks hashes, conventions and labels; then runs negative controls,
each of which must make a check fail.  Exit code 0 only if every check passes and every control fails.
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
VARIANTS = ["raw|mu=m_t", "exp|mu=m_t", "raw|mu^2=1GeV^2", "exp|mu^2=1GeV^2"]
ZERO_COMPATIBLE = {"D0130", "D0131", "D0609", "D0612", "D0838"}  # recomputed by check_labels on the released set
WITHHELD = {"D0837": "exact-numerator check inconclusive"}
EPS4_RAISED = {"D012", "D013", "D014", "D015"}  # review addendum finding 1
EXPECTED_RELEASED = 32
MIXED = ("64", "65")  # paper rows with mixed square roots (sector 182), reduced onto stand-ins and rotated
ROTATED = {"D0944"}  # released graphs that use rows 64/65 (coordinator release after the independent rotation check)
ROTATION_RECORD = "t1-rows-64-65-rotation-independent.json"
_ABS = "|".join("/" + d + "/" for d in ("shared", "home", "common"))  # absolute paths of the build host
_ACCT = r"\b(" + "|".join(c + c for c in "COJQL") + r")\b"  # account labels
_SCRATCH = r"(?<![\w/.])(" + "|".join(("stage" + "2", "scripts", "add", "logs", "out", "pilot")) + r")/[\w./-]+"
PRIVATE = re.compile(_ABS + "|" + "claude" + "-account|" + _ACCT + "|" + _SCRATCH + "|"
                     + r"[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\.[A-Za-z]{2,}")


# ============================================================ numbers
def sha(b):
    return hashlib.sha256(b).hexdigest()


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


def pi_dec():
    """Machin: pi = 16 atan(1/5) - 4 atan(1/239)."""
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
    """Euler-Maclaurin: gamma = H_n - ln n - 1/(2n) + sum_k B_2k/(2k n^2k), error ~ 1e-57 at n = 1000, K = 10."""
    bern = [Fr(1, 6), Fr(-1, 30), Fr(1, 42), Fr(-1, 30), Fr(5, 66), Fr(-691, 2730), Fr(7, 6), Fr(-3617, 510),
            Fr(43867, 798), Fr(-174611, 330)]
    H = sum(Dec(1) / k for k in range(1, n + 1))
    g = H - Dec(n).ln() - Dec(1) / (2 * n)
    for k, b in enumerate(bern, 1):
        g += Dec(b.numerator) / Dec(b.denominator) / (2 * k * Dec(n) ** (2 * k))
    return g


PI = pi_dec()
GAMMA = euler_gamma_dec()
MT_FR = Fr(173.3)


def fact(k):
    return math.factorial(k)


# ============================================================ safe evaluation of the root formulas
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


# ============================================================ loading
def load_ctx():
    prov_b = (HERE / "provenance.json").read_bytes()
    ctx = {"files": {}, "prov": json.loads(prov_b), "mt": D(MT_FR.numerator) / D(MT_FR.denominator),
           "mu_power": 2, "gamma_factor": 1, "root_branch": 1, "flip_root": None}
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
    ctx["red"] = json.loads(gzip.decompress(f["fixtures/reduction-rows.json.gz"]))


# ============================================================ physics helpers
def scale(ctx):
    return 2 / ((16 * PI * PI) ** 2 * ctx["mt"])


def factors(ctx):
    L = ctx["mu_power"] * (1 / (ctx["mt"] * ctx["mt"])).ln()
    g2 = 2 * GAMMA * ctx["gamma_factor"]
    return {"raw|mu=m_t": Dec(0), "exp|mu=m_t": g2, "raw|mu^2=1GeV^2": L, "exp|mu^2=1GeV^2": L + g2}, L, g2


def conv(x, c):
    return {k: sum((x[j] * c ** (k - j) / fact(k - j) for j in ORD if j <= k), Dec(0)) for k in ORD}


def masters_of(g, r):
    m = g["masters"]["rows"][str(r)]
    return [C(*w) for w in m["weights"]], [D(e) for e in m["abs_error"]]


def root_of(ctx, g, r):
    name = g["root_of_row"][str(r)]
    if not name:
        return C(1)
    rv = C(*g["roots"][name])
    if ctx["flip_root"] == name:
        rv = (-rv[0], -rv[1])
    return rv


def contract(ctx, g, vec):
    """S_n, row-level L1_n, master bound B_n (all before the 2/((16pi^2)^2 m_t) factor)."""
    S = {n: C(0) for n in ORD}
    L1 = {n: Dec(0) for n in ORD}
    B = {n: Dec(0) for n in ORD}
    for r, ser in vec.items():
        z, e = masters_of(g, r)
        rv = root_of(ctx, g, r)
        arv = cabs(rv)
        for o, a in ser.items():
            a = C(*a)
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


def close(x, ref, tol):
    return abs(x - ref) <= tol


# ============================================================ master coefficients from words x reduction rows
def pmul(a, b):
    out = [Fr(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def series(num, den, upto):
    """Laurent coefficients of num/den (ascending lists of Fractions) from the leading order through eps^upto."""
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


def rotation_Q(ctx):
    """Q with g'_r = sum_m Q[r][m] g_m: stand-ins g' = M (X, Y), M = [[2, 3], [3, 2]]; canonical g = T (X, Y),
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
    return Q


def coefficients_from_words(ctx, g, cache):
    """C_r[o] = sum_w sum_j P_w[j] [eps^(o-j)] (R den_r eps^-a_r) and the word-level |.| sums, orders o <= 0.
    A stand-in row r in {64, 65} contributes with weight Q[r][m] to the canonical rows m in {64, 65}."""
    red = ctx["red"]
    Q = rotation_Q(ctx)
    if ctx.get("drop_rotation"):
        Q = [[C(1), C(0)], [C(0), C(1)]]
    nonzero = set(red["nonzero_sectors"])
    A, W, zero, used, missing = {}, {}, 0, 0, []
    for w, co, _m in g["request_words"]["words"]:
        if word_sector(w) not in nonzero:
            zero += 1
            continue
        key = "|".join(map(str, w))
        if key not in red["words"]:
            missing.append(key)
            continue
        used += 1
        c = [(Dec(x[0]), Dec(x[1])) for x in co]
        if ctx.get("shift_P"):
            c = [C(0)] + c[:2]
        for t, cell in enumerate(red["words"][key]["terms"]):
            b = red["basis_rows"][str(cell["T1_row"])]
            fold = b["identified_with_row"] is not None and not ctx.get("drop_fold")
            r = str(b["identified_with_row"] if fold else b["row"])
            ks = cache.get((key, t))
            if ks is None:
                num = pmul([Fr(x) for x in cell["function"]["numerator"]], [Fr(x) for x in b["denominator"]])
                lead, ser = series(num, [Fr(x) for x in cell["function"]["denominator"]], b["epsilon_power"])
                ks = cache[(key, t)] = None if lead is None else (
                    lead - b["epsilon_power"], [Dec(x.numerator) / Dec(x.denominator) for x in ser])
            if ks is None:
                continue
            lead, ser = ks
            targets = [(r, C(1))] if r not in MIXED else [(m, Q[MIXED.index(r)][k]) for k, m in enumerate(MIXED)]
            for rr, q in targets:
                dst, ab = A.setdefault(rr, {}), W.setdefault(rr, {})
                for i, sv in enumerate(ser):
                    for j in range(3):
                        o = lead + i + j
                        if o > 0 or c[j] == (0, 0):
                            continue
                        v = cmul((c[j][0] * sv, c[j][1] * sv), q)
                        dst[o] = cadd(dst.get(o, C(0)), v)
                        ab[o] = ab.get(o, Dec(0)) + cabs(v)
    return A, W, zero, used, missing


# ============================================================ checks
def check_pins(ctx):
    p = ctx["prov"]
    bad = [k for k, h in p["package_files_sha256"].items() if k not in ctx["files"] or sha(ctx["files"][k]) != h]
    extra = sorted(set(ctx["files"]) - set(p["package_files_sha256"]))
    badp = [k for k, h in p["public_inputs_sha256"].items() if sha(ctx["public"][k]) != h]
    srcs = {r["name"]: r["sha256"] for r in p["private_sources_pinned"]["producer_records"]}
    bads = [n for n, g in ctx["graphs"].items() if srcs.get(g["source_record"]["name"]) != g["source_record"]["sha256"]]
    ok = not bad and not extra and not badp and not bads
    return ok, {"package_files": len(p["package_files_sha256"]), "mismatched": bad, "unlisted": extra,
                "public_inputs": len(p["public_inputs_sha256"]), "public_mismatched": badp,
                "graph_source_record_mismatch": bads}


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
    chart = [Fr(x) for x in ev["chart"]]
    res = {
        "m_t_is_binary64_173.3": MT_FR == Fr(3048725841497293, 2 ** 44)
        and cv["event"]["m_t_GeV"].startswith("binary64(173.3) = 3048725841497293/17592186044416"),
        "normalisation_uses_m_t": ctx["mt"] == D(MT_FR.numerator) / D(MT_FR.denominator),
        "m_H_125": cv["event"]["m_H_GeV"] == 125,
        "native_event_matches_public_events_and_bank": [str(x) for x in native] == cv["event"][
            "native_h_s_t13_t14_t23_t24_in_units_of_m_t^2"] == bank["native_event_h_s_t13_t14_t23_t24"],
        "chart_matches_public_events_and_bank": [str(x) for x in chart] == cv["event"][
            "chart_v12_v23_v34_v45_v15_mTsq_qsq"] == bank["chart_v12_v23_v34_v45_v15_mt2_q2"],
        "chart_recomputed_from_native": chart_from_native(native) == chart,
        "s_over_h_is_16": native[1] / native[0] == 16,
        "h_is_(125/m_t)^2_to_binary64": abs(float(native[0] * MT_FR ** 2 / 125 ** 2) - 1) < 1e-15,
        "sqrt_s_500": abs(float(native[1] * MT_FR ** 2) - 500.0 ** 2) < 1e-9,
        "pi_check": abs(float(PI) - math.pi) < 1e-15,
        "euler_gamma_check": abs(float(GAMMA) - 0.5772156649015329) < 1e-16,
        "quantity_normalisation_stated": "2 Im S / [(16 pi^2)^2 m_t]" in cv["quantity"],
        "mu_rule_stated": "(mu^2/m_t^2)^{2 eps}" in cv["scales"]["mu^2=1GeV^2"],
        "exp_measure_stated": "exp(2 gamma_E eps)" in cv["measures"]["exp"],
        "bank_convention_raw_measure": "no exp(eps*gamma_E)" in bank["convention"] and "mt^2 = mu^2 = 1" in bank["convention"],
    }
    return all(res.values()), res


def roots_at_event(ctx):
    names = ("v12", "v23", "v34", "v45", "v15", "mTsq", "qsq")
    chart = [Fr(x) for x in ctx["events"]["archived"]["chart"]]
    env = {n: C(D(v.numerator) / D(v.denominator)) for n, v in zip(names, chart)}
    out = {}
    for f in ctx["conv"]["roots"]["formulas"]:
        x = ev_formula(f["python"], env)
        if f["kind"] == "principal_sqrt":
            x = csqrt(x, ctx["root_branch"])
        env[f["name"]] = out[f["name"]] = x
    return out


def check_roots(ctx):
    rts = roots_at_event(ctx)
    bad = []
    n = 0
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
            if r in MIXED:  # mixed roots: no division, the roots enter through Q (check rows_64_65_rotation)
                pub = sorted(set(re.findall(r"sqrt\w+", ctx["paper"][r])))
                if name is not None or pub != ["sqrtC1", "sqrtN1", "sqrtN2"] or not g.get("rows_64_65_rotation"):
                    bad.append([gname, r, name, pub, "rows 64/65 need the rotation"])
                continue
            pub = sorted(set(re.findall(r"sqrt\w+", ctx["paper"][r])))
            if pub != ([name] if name else []):
                bad.append([gname, r, name, pub])
    return not bad, {"mismatched": bad}


def check_masters(ctx):
    bad = []
    n = 0
    for gname, g in ctx["graphs"].items():
        for r, m in g["masters"]["rows"].items():
            n += 1
            ws = sorted(ctx["T1"][int(r)]["weights"], key=lambda w: w["weight"])
            if m["weights"] != [[w["re"], w["im"]] for w in ws] or m["abs_error"] != [w["abs_error"] for w in ws]:
                bad.append([gname, r])
        if set(g["masters"]["rows"]) != set(g["master_coefficients"]["by_variant"]["raw|mu=m_t"]):
            bad.append([gname, "row set differs from the coefficient rows"])
    return not bad, {"graph_rows_compared_with_public_bank": n, "mismatched": bad}


def values_of(ctx, g, variant):
    vec = g["master_coefficients"]["by_variant"][variant]
    S, L1, B = contract(ctx, g, vec)
    sc = scale(ctx)
    return {n: sc * S[n][1] for n in ORD}, {n: sc * L1[n] for n in ORD}


def check_values(ctx, only=None):
    worst, bad, n = Dec(0), [], 0
    for gname, g in ctx["graphs"].items():
        if only and gname not in only:
            continue
        for v in VARIANTS:
            meas, sc = v.split("|")
            val, L1 = values_of(ctx, g, v)
            ref = g["values_GeV-2"][sc][meas]
            for o in ORD:
                n += 1
                r = D(ref[str(o)])
                tol = Dec("1e-15") * abs(r) + Dec("1e-30") * L1[o]
                d = abs(val[o] - r)
                if d > tol:
                    bad.append([gname, v, o, str(val[o])[:24], ref[str(o)]])
                if L1[o] > 0:
                    worst = max(worst, d / (abs(r) + L1[o]))
    return not bad, {"values_compared": n, "mismatched": bad[:10], "n_mismatched": len(bad),
                     "max_diff_over_(|value|+L1)": f"{worst:.2e}"}


def check_variants(ctx):
    fac, _, _ = factors(ctx)
    bad, n = [], 0
    for gname, g in ctx["graphs"].items():
        prim = g["master_coefficients"]["by_variant"]["raw|mu=m_t"]
        for v in VARIANTS[1:]:
            c = fac[v]
            got = g["master_coefficients"]["by_variant"][v]
            for r, ser in prim.items():
                lo = min(int(o) for o in ser)
                mag = max(cabs(C(*x)) for x in ser.values())
                for o in range(lo, 1):
                    acc = C(0)
                    for o2, x in ser.items():
                        j = o - int(o2)
                        if j >= 0:
                            f = c ** j / fact(j)
                            acc = cadd(acc, (D(x[0]) * f, D(x[1]) * f))
                    n += 1
                    have = C(*got[r].get(str(o), ["0", "0"]))
                    if cabs(csub(acc, have)) > Dec("1e-36") * mag * (1 + abs(c)) ** 8:
                        bad.append([gname, v, r, o])
    return not bad, {"entries_compared": n, "mismatched": bad[:10], "n_mismatched": len(bad)}


def bounds_of(ctx, g):
    _, L, g2 = factors(ctx)
    _, _, B = contract(ctx, g, g["master_coefficients"]["by_variant"]["raw|mu=m_t"])
    sc = scale(ctx)
    rb = {n: sc * B[n] for n in ORD}
    out = {}
    for name, base in (("mu=m_t", rb), ("mu^2=1GeV^2", conv(rb, abs(L)))):
        out[name] = {"master_bound_raw": base, "master_bound_exp": conv(base, g2)}
    return out


def check_bounds(ctx):
    bad, n = [], 0
    for gname, g in ctx["graphs"].items():
        bd = bounds_of(ctx, g)
        for sc, comps in bd.items():
            for k, ser in comps.items():
                ref = g["values_GeV-2"][sc]["components"][k]
                for o in ORD:
                    n += 1
                    r = D(ref[str(o)])
                    if abs(ser[o] - r) > Dec("1e-15") * abs(r) + Dec("1e-300"):
                        bad.append([gname, sc, k, o, str(ser[o])[:20], ref[str(o)]])
    return not bad, {"bounds_compared": n, "mismatched": bad[:10], "n_mismatched": len(bad)}


def propagate(noise, c):
    return {N: sum(abs(c[k]) * noise[N - k] for k in range(5) if N - k in noise) for N in ORD}


def check_noise_and_uncertainty(ctx):
    GAMMA_F = 0.57721566490153286
    LF = math.log(1.0 / 173.3 ** 2)
    ser = lambda a: [a ** k / math.factorial(k) for k in range(5)]  # noqa: E731
    bad, n = [], 0
    sc = scale(ctx)
    for gname, g in ctx["graphs"].items():
        W = g["word_level_abs_sum"]["by_row"]
        L1w = {n_: Dec(0) for n_ in ORD}
        for r, s_ in W.items():
            z, _ = masters_of(g, r)
            arv = cabs(root_of(ctx, g, r))
            for o, w in s_.items():
                for N in ORD:
                    k = N - int(o)
                    if 0 <= k <= 4:
                        L1w[N] += D(w) * cabs(z[k]) / arv
        V = g["values_GeV-2"]
        rec_noise = {o: float(V["mu=m_t"]["components"]["fit_noise_ESTIMATE_raw"][str(o)]) for o in ORD}
        for o in ORD:
            n += 1
            est = float(Dec("1e-10") * sc * L1w[o])
            if abs(est - rec_noise[o]) > 5e-3 * est + 1e-300:
                bad.append([gname, "noise from word sums", o, est, rec_noise[o]])
        nr = rec_noise
        prop = {"mu=m_t": (nr, propagate(nr, ser(2 * GAMMA_F))),
                "mu^2=1GeV^2": (propagate(nr, ser(2 * LF)), propagate(nr, ser(2 * (GAMMA_F + LF))))}
        for scn, (r_, x_) in prop.items():
            comp = V[scn]["components"]
            for o in ORD:
                n += 1
                so = str(o)
                checks = [(comp["fit_noise_ESTIMATE_raw"][so], f"{r_[o]:.3e}"),
                          (comp["fit_noise_ESTIMATE_exp"][so], f"{x_[o]:.3e}"),
                          (V[scn]["uncertainty_raw"][so], f"{float(comp['master_bound_raw'][so]) + r_[o]:.3e}"),
                          (V[scn]["uncertainty_exp"][so], f"{float(comp['master_bound_exp'][so]) + x_[o]:.3e}")]
                adj = {(x["scale"], x["measure"]): x for x in g.get("uncertainty_adjustments", []) if x["order"] == o}
                for i, (have, want) in enumerate(checks):
                    x = adj.get((scn, ("raw", "exp")[i - 2])) if i >= 2 else None
                    if x is not None:  # raised: stated must follow the rule, released = max(stated, |value|) rounded up
                        val = abs(D(V[scn][("raw", "exp")[i - 2]][so]))
                        ok = (x["stated_uncertainty"] == want and x["released_uncertainty"] == have
                              and D(have) >= val and D(have) >= D(want)
                              and (D(have) == D(want) or D(have) <= val * (1 + Dec("1e-3"))))
                        if not ok:
                            bad.append([gname, scn, o, "adjusted", have, want])
                    elif have != want:
                        bad.append([gname, scn, o, have, want])
        adjusted = {x["order"] for x in g.get("uncertainty_adjustments", [])}
        if (gname in EPS4_RAISED) != bool(adjusted) or adjusted - {-4}:
            bad.append([gname, "adjustment set", sorted(adjusted)])
    return not bad, {"entries_compared": n, "mismatched": bad[:10], "n_mismatched": len(bad)}


def check_labels(ctx):
    bad = []
    zc_found = set()
    for gname, g in ctx["graphs"].items():
        lab = g["label"]
        V = g["values_GeV-2"]["mu=m_t"]
        zc = all(abs(float(V["raw"][o])) <= float(V["uncertainty_raw"][o]) for o in ("-3", "-2", "-1", "0"))
        if zc:
            zc_found.add(gname)
        src = lab["numerator_source"].split(":")[0]
        if src not in ("fitted", "exact"):
            bad.append([gname, "numerator source"])
        if src == "fitted" and not ("ESTIMATE" in lab["uncertainty_type"] and "not a bound" in lab["uncertainty_type"]):
            bad.append([gname, "uncertainty type"])
        if lab["zero_compatible"] != zc or lab["zero_compatible"] != (gname in ZERO_COMPATIBLE):
            bad.append([gname, "zero-compatible label", lab["zero_compatible"], zc])
        if zc != ("COMPATIBLE WITH ZERO" in lab["review_label_verbatim"]):
            bad.append([gname, "review label"])
        if "not gauge invariant" not in lab["gauge"]:
            bad.append([gname, "gauge"])
    return not bad and zc_found == ZERO_COMPATIBLE, {"zero_compatible": sorted(zc_found), "mismatched": bad}


def check_release_table(ctx):
    t = ctx["table"]
    rel = {e["graph"]: e for e in t["graphs"] if e["status"] == "released"}
    res = {
        "released_count": len(rel) == t["released"] == EXPECTED_RELEASED == len(ctx["graphs"]),
        "fixture_per_released_graph": set(rel) == set(ctx["graphs"])
        and all(e["fixture"] in ctx["files"] for e in rel.values()),
        "released_rows_say_release_with_label_or_coordinator_release": all(
            e["review_row"]["after_fixes"].startswith("release with label")
            or (e.get("decided_by") == "release coordinator" and e.get("release_basis")
                and t["decisions"].get("coordinator_released", {}).get(k) == e["release_basis"]
                and e["release_basis"].startswith("released after independent rotation check"))
            for k, e in rel.items()),
        "withheld": all(any(e["graph"] == k and e["status"] == "withheld" for e in t["graphs"]) for k in WITHHELD),
        "eps4_notes": all(("eps^-4 uncertainty raised per review addendum finding 1" in e.get("notes", []))
                          == (k in EPS4_RAISED) for k, e in rel.items()),
        "rows_64_65_only_with_rotation_check": {k for k, g in ctx["graphs"].items() if set(MIXED) & set(g["root_of_row"])}
        == {k for k, e in rel.items() if "independent rotation check" in (e.get("release_basis") or "")}
        == set(t["decisions"].get("coordinator_released", {})) == ROTATED
        and ROTATED <= set(t["decisions"]["rows_64_65_rotation_check"]["clears"]),
        "values_equal_release_table": all(
            ctx["graphs"][k]["values_GeV-2"]["mu=m_t"]["raw"]["0"] == e["raw_eps0_mu_mt"] for k, e in rel.items()),
    }
    return all(res.values()), res


def check_rows_64_65_rotation(ctx):
    """Q recomputed from the published roots equals the shipped Q and the independent reviewer's Q; the pinned
    review record is the one the release table and provenance name; dropping the rotation moves eps^0 as reviewed."""
    Q = rotation_Q(ctx)
    prov = ctx["prov"]["private_sources_pinned"]["rows_64_65_rotation_review_record"]
    dec = ctx["table"]["decisions"]["rows_64_65_rotation_check"]
    res, worst = {}, {}
    users = {k for k, g in ctx["graphs"].items() if g.get("rows_64_65_rotation")}
    res["only_rotated_graphs_carry_the_rotation"] = users == ROTATED
    for gname in sorted(users):
        rot = ctx["graphs"][gname]["rows_64_65_rotation"]
        ic = rot["independent_check"]
        for key in ("Q_standin_from_canonical", "Q_reviewer"):
            d = max(cabs(csub(Q[i][j], C(*rot[key][i][j]))) / cabs(Q[i][j]) for i in range(2) for j in range(2)
                    if cabs(Q[i][j]) > 0)
            worst[f"{gname} {key}"] = f"{d:.1e}"
            res[f"{gname}_{key}_equals_verifier_Q"] = d < Dec("1e-35")
        res[f"{gname}_review_record_pinned"] = (
            ic["name"] == dec["name"] == prov["name"] == ROTATION_RECORD and ic["sha256"] == dec["sha256"] == prov["sha256"]
            and ic["content_sha256"] == dec["content_sha256"] == prov["content_sha256"]
            and gname in dec["clears"] and gname in prov["clears"])
        v = ic["verdicts"]
        res[f"{gname}_review_verdicts"] = (v["structure"] == "PASS" and v["tables_fresh_prime"] == "PASS"
                                           and v["values"] == "AGREE" and v["branches"] == "CONSISTENT"
                                           and float(v["Q_vs_producer_max_rel"]) < 1e-25 and v == dec["verdicts"])
        # sensitivity: the same words with the stand-in coefficients left on rows 64/65 unrotated
        g = ctx["graphs"][gname]
        c2 = dict(ctx, drop_rotation=True)
        A, _W, _z, _u, _m = coefficients_from_words(c2, g, {})
        vec = {r: {str(o): [str(x[0]), str(x[1])] for o, x in s.items()} for r, s in A.items()}
        S, _, _ = contract(ctx, g, vec)
        S0, _, _ = contract(ctx, g, g["master_coefficients"]["by_variant"]["raw|mu=m_t"])
        rel_ = (S[0][1] - S0[0][1]) / S0[0][1]
        worst[f"{gname} eps0 change without rotation"] = f"{rel_:+.4f}"
        res[f"{gname}_no_rotation_effect_as_reviewed"] = f"{rel_:+.4f}" == ic["no_rotation_effect_eps0_raw_mu_mt"][gname]
    return all(res.values()), {**res, "detail": worst}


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
    need = ["32 graphs", ROTATION_RECORD, "Q = M T^-1", "released after independent rotation check", "D0837", "eps^-4 uncertainty raised per review addendum finding 1", "Claude Opus 5.5, independent account", "D0944", "ESTIMATE", "not a bound",
            "python3 -B -I benchmarks/t1-family-born-values/verify.py", "binary64(173.3)", "2 Im S / [(16 pi^2)^2 m_t]"]
    miss = [x for x in need if x not in t]
    return not miss, {"missing": miss}


def check_coefficients_from_words(ctx, only=None):
    """Rebuild every primary coefficient vector and the word-level sums from the request words and reduction rows."""
    bad, n, worst = [], 0, Dec(0)
    cache = ctx.setdefault("_kcache", {}) if not (ctx.get("drop_fold") or ctx.get("shift_P")) else {}
    for gname, g in ctx["graphs"].items():
        if only and gname not in only:
            continue
        A, W, zero, used, missing = coefficients_from_words(ctx, g, cache)
        st = g["statistics"]
        if missing or used != st["words_used"] or zero != st["zero_sector_words"]:
            bad.append([gname, "words", len(missing), used, zero])
        prim = g["master_coefficients"]["by_variant"]["raw|mu=m_t"]
        wl = g["word_level_abs_sum"]["by_row"]
        if set(A) != set(prim) or set(W) != set(wl):
            bad.append([gname, "row set", sorted(A), sorted(prim)])
            continue
        for r in prim:
            if set(map(str, A[r])) != set(prim[r]):
                bad.append([gname, "orders of row", r])
                continue
            for o, x in prim[r].items():
                n += 1
                have, mine, wsum = C(*x), A[r][int(o)], W[r][int(o)]
                d = cabs(csub(have, mine))
                if d > Dec("1e-38") * (cabs(have) + wsum):
                    bad.append([gname, r, o])
                if abs(D(wl[r][o]) - wsum) > Dec("1e-38") * wsum:
                    bad.append([gname, r, o, "word-level sum"])
                if wsum > 0:
                    worst = max(worst, d / wsum)
    return not bad, {"coefficients_compared": n, "mismatched": bad[:10], "n_mismatched": len(bad),
                     "words_in_reduction_rows": len(ctx["red"]["words"]), "max_diff_over_word_sum": f"{worst:.2e}"}


CHECKS = [("pins", check_pins), ("conventions", check_conventions), ("roots", check_roots),
          ("root_assignment", check_root_assignment), ("masters", check_masters),
          ("coefficients_from_words", check_coefficients_from_words), ("values", check_values),
          ("variants", check_variants), ("bounds", check_bounds), ("noise_and_uncertainty", check_noise_and_uncertainty),
          ("rows_64_65_rotation", check_rows_64_65_rotation),
          ("labels", check_labels), ("release_table", check_release_table), ("hygiene", check_hygiene),
          ("readme", check_readme)]


# ============================================================ negative controls
def controls(ctx):
    out = []

    def run(name, mutate, check, **kw):
        c = copy.deepcopy(ctx)
        mutate(c)
        try:
            ok, detail = check(c, **kw) if kw else check(c)
        except Exception as e:  # noqa: BLE001  a crash also counts as a failure of the mutated input
            ok, detail = False, {"exception": repr(e)[:200]}
        out.append({"control": name, "check": check.__name__, "fails_as_required": not ok})

    g1 = "D0061" if "D0061" in ctx["graphs"] else sorted(ctx["graphs"])[0]
    rname = next(x for x in ctx["graphs"][g1]["roots"])

    def flip_root(c):
        c["flip_root"] = rname
    run(f"n1 sign of {rname} flipped", flip_root, check_values, only={g1})

    def mt173(c):
        c["mt"] = Dec(173)
    run("n2 m_t = 173 instead of binary64(173.3) in the normalisation", mt173, check_values, only={g1})

    def shift_eps(c):
        g = c["graphs"][g1]
        v = g["master_coefficients"]["by_variant"]["raw|mu=m_t"]
        g["master_coefficients"]["by_variant"]["raw|mu=m_t"] = {
            r: {str(int(o) + 1): x for o, x in s.items() if int(o) + 1 <= 0} for r, s in v.items()}
    run("n3 coefficients shifted by one eps order", shift_eps, check_values, only={g1})

    def mu_one_loop(c):
        c["mu_power"] = 1
    run("n4 mu rule (mu^2/m_t^2)^eps instead of ^(2 eps)", mu_one_loop, check_variants)

    def no_gamma(c):
        c["gamma_factor"] = 0
    run("n5 exp(2 gamma_E eps) measure factor dropped", no_gamma, check_variants)

    def tamper(c):
        k = next(k for k in c["files"] if k.startswith("fixtures/graphs/"))
        b = bytearray(c["files"][k])
        b[len(b) // 2] ^= 1
        c["files"][k] = bytes(b)
    run("n6 one byte of a graph fixture changed", tamper, check_pins)

    def drop_label(c):
        z = sorted(ZERO_COMPATIBLE & set(c["graphs"]))[0]
        c["graphs"][z]["label"]["zero_compatible"] = False
    run("n7 zero-compatible label removed", drop_label, check_labels)

    def swap_masters(c):
        g = c["graphs"][g1]
        rows = sorted(g["masters"]["rows"], key=int)
        a, b = rows[0], rows[1]
        g["masters"]["rows"][a], g["masters"]["rows"][b] = g["masters"]["rows"][b], g["masters"]["rows"][a]
    run("n8 masters of two rows swapped", swap_masters, check_masters)
    run("n8b masters of two rows swapped (values)", swap_masters, check_values, only={g1})

    def private(c):
        c["files"]["README.md"] = c["files"]["README.md"] + ("\nsee " + "/" + "home/" + "someone/checks/scratch\n").encode()
    run("n9 private path in the README", private, check_hygiene)

    def branch(c):
        c["root_branch"] = -1
    run("n10 non-principal square-root branch", branch, check_roots)

    def d0944_without_check(c):
        for e in c["table"]["graphs"]:
            if e["graph"] == "D0944":
                e.pop("release_basis", None)
        c["table"]["decisions"]["coordinator_released"].pop("D0944", None)
    run("n11 D0944 released without the rotation check", d0944_without_check, check_release_table)

    def release_d0837(c):
        for e in c["table"]["graphs"]:
            if e["graph"] == "D0837":
                e["status"] = "released"
    run("n11b withheld D0837 marked released", release_d0837, check_release_table)

    def eps4_back(c):
        g = c["graphs"][sorted(EPS4_RAISED & set(c["graphs"]))[0]]
        for x in g["uncertainty_adjustments"]:
            g["values_GeV-2"][x["scale"]]["uncertainty_" + x["measure"]]["-4"] = x["stated_uncertainty"]
            x["released_uncertainty"] = x["stated_uncertainty"]
    run("n14 eps^-4 uncertainty of a D012-D015 graph left at the stated value below |value|", eps4_back,
        check_noise_and_uncertainty)

    gs = next((k for k, g in ctx["graphs"].items() if any(
        ctx["red"]["basis_rows"][str(c["T1_row"])]["identified_with_row"] is not None
        for w, _c, _m in g["request_words"]["words"] for c in ctx["red"]["words"].get("|".join(map(str, w)), {"terms": []})["terms"])), g1)

    def drop_fold(c):
        c["drop_fold"] = True
    run(f"n12 symmetry fold of rows 1000+ dropped ({gs})", drop_fold, check_coefficients_from_words, only={gs})

    def shift_p(c):
        c["shift_P"] = True
    run("n13 numerator P shifted by one eps order", shift_p, check_coefficients_from_words, only={g1})

    def drop_rotation(c):
        c["drop_rotation"] = True
    run("n15 rows-64/65 rotation dropped (D0944)", drop_rotation, check_coefficients_from_words, only={"D0944"})

    def transpose_rotation(c):
        c["transpose_rotation"] = True
    run("n15b rows-64/65 rotation transposed (D0944)", transpose_rotation, check_coefficients_from_words,
        only={"D0944"})
    run("n15c rows-64/65 rotation transposed (shipped and reviewer Q)", transpose_rotation, check_rows_64_65_rotation)

    def d0944_rows_unrotated(c):
        del c["graphs"]["D0944"]["rows_64_65_rotation"]
    run("n15d D0944 rows 64/65 without the rotation record", d0944_rows_unrotated, check_root_assignment)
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
    receipt = {"verifier": "benchmarks/t1-family-born-values/verify.py", "python": sys.version.split()[0],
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
