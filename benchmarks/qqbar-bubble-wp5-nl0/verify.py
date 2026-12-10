"""Offline verifier of the q qbar WP5 bubble-insertion release (20 n_l^0 graphs; standard library only, no network).

    python3 -B -I benchmarks/qqbar-bubble-wp5-nl0/verify.py [--output RECEIPT.json]

Batch A (16 gluon- and ghost-loop graphs) is recomputed from the released n_l^1 partner values
(benchmarks/qqbar-crossline-dressed-boxes8/fixtures/values.json) and the exact rho factors; batch B (4 light-quark
self-energy boxes) is recomputed from the shipped route-A Laurent coefficients and the release rule. The verifier also
checks hashes, conventions, stable ids and the name mapping, the BRST identity of the rho factors, charge conjugation,
the leading pole, the recorded failures, the labels, the review record, the README and the hygiene of every file; then
it runs negative controls, each of which must make a check fail. Exit code 0 only if every check passes and every
control fails.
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
from fractions import Fraction as Fr
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
PKG = "benchmarks/qqbar-bubble-wp5-nl0"
EVENTS = ["archived500", "authors1tev"]
CHARTS = ["raw_mu2=1", "raw_mu=mt", "exp_mu2=1", "exp_mu=mt"]
PARTS = ["metric", "long", "total"]
ORD_A = [-4, -3, -2, -1, 0, 1]
ORD_B = [-4, -3, -2, -1, 0]
GE = 0.57721566490153286061
BQ_M1 = -1 / (16 * math.pi ** 2)  # b_q = (2-D)/2 G(eps)/(16 pi^2) = -1/(16 pi^2 eps) + O(1)
MAP = {"D113": "D436", "D114": "D437", "D115": "D438", "D116": "D439", "D119": "D450", "D120": "D451", "D121": "D452",
       "D122": "D453"}
LABEL_A = "GAUGE-DEPENDENT SUBSET: single Feynman-gauge graphs; no sum of them is a physical quantity"
LABEL_B = ("GAUGE-DEPENDENT SUBSET: single Feynman-gauge graphs; no sum is a physical quantity. archived500 (500 GeV): "
           "confirmed by an independent second route (own trace algebra + sector decomposition/QMC, independent review) "
           "within the published allowances. authors1tev (1 TeV): SINGLE-ROUTE (producer route A only; supported by C "
           "conjugation, the analytic leading pole and an integer-power library control).")
HV = ("HV: loop momentum and internal gluon indices D-dimensional; external momenta, the Born gluon index and the "
      "closing spin sums 4-dimensional")
COUNT = ("28 q qbar WP5 graphs = 8 released n_l^1 (benchmarks/qqbar-crossline-dressed-boxes8) + 16 batch A + 4 batch B; "
         "the 20 of batches A and B are n_l^0 and are released here")
REVIEWER = "Claude Opus 5.5, independent account"
RHO = {"gluon loop": ("-3*(12*eps - 19)/(8*(eps - 1))", "-3*(7*eps - 11)/(4*(eps - 1))"),
       "ghost loop": ("3/(8*(eps - 1))", "3/4")}
# hygiene: patterns are assembled from fragments so that this file does not match itself
_ABS = "|".join("/" + d + "/" for d in ("shared", "home", "common", "tmp"))
_ACCT = r"\b(" + "|".join(c + c for c in "COJQLH") + r")\b"
_WORK = "|".join(("native" + "-campaign", "checks" + "/", "xRow" + "I1s0", "okvu" + "hvxv", "8ec7" + "0e2d",
                  "027w" + "kzm3", "post-main" + "tenance"))
_SCRATCH = r"(?<![\w/.\-])(" + "|".join(("src", "runs", "ref", "route" + "A", "jobs" + "B", "logs", "out")) + r")/[\w./-]+"
PRIVATE = re.compile(_ABS + "|" + "claude" + "-account|" + _ACCT + "|" + _WORK + "|" + _SCRATCH + "|"
                     + r"[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\.[A-Za-z]{2,}")


def sha(b):
    return hashlib.sha256(b).hexdigest()


# ============================================================ exact rational functions of eps
class Poly:
    def __init__(self, c):
        c = [Fr(x) for x in c]
        while len(c) > 1 and c[-1] == 0:
            c.pop()
        self.c = c or [Fr(0)]

    def __add__(self, o):
        n = max(len(self.c), len(o.c))
        return Poly([(self.c[i] if i < len(self.c) else 0) + (o.c[i] if i < len(o.c) else 0) for i in range(n)])

    def __neg__(self):
        return Poly([-x for x in self.c])

    def __mul__(self, o):
        r = [Fr(0)] * (len(self.c) + len(o.c) - 1)
        for i, x in enumerate(self.c):
            for j, y in enumerate(o.c):
                r[i + j] += x * y
        return Poly(r)

    def __eq__(self, o):
        return self.c == o.c


class Rat:
    def __init__(self, n, d=None):
        self.n, self.d = n, d or Poly([1])

    def __add__(self, o):
        return Rat(self.n * o.d + o.n * self.d, self.d * o.d)

    def __sub__(self, o):
        return self + (-o)

    def __neg__(self):
        return Rat(-self.n, self.d)

    def __mul__(self, o):
        return Rat(self.n * o.n, self.d * o.d)

    def __truediv__(self, o):
        return Rat(self.n * o.d, self.d * o.n)

    def same(self, o):
        return self.n * o.d == o.n * self.d

    def series(self, k):
        n = self.n.c + [Fr(0)] * k
        d = self.d.c + [Fr(0)] * k
        assert d[0] != 0
        s = []
        for i in range(k):
            s.append((n[i] - sum(d[j] * s[i - j] for j in range(1, i + 1))) / d[0])
        return s


def rat(expr):
    """Exact rational function of eps from an arithmetic string (numbers, eps, + - * /, parentheses)."""
    def ev(node):
        if isinstance(node, ast.Expression):
            return ev(node.body)
        if isinstance(node, ast.Constant) and isinstance(node.value, int):
            return Rat(Poly([node.value]))
        if isinstance(node, ast.Name) and node.id == "eps":
            return Rat(Poly([0, 1]))
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.USub):
            return -ev(node.operand)
        if isinstance(node, ast.BinOp):
            x, y = ev(node.left), ev(node.right)
            return {ast.Add: lambda: x + y, ast.Sub: lambda: x - y, ast.Mult: lambda: x * y,
                    ast.Div: lambda: x / y}[type(node.op)]()
        raise ValueError("unsupported expression " + ast.dump(node))
    return ev(ast.parse(expr, mode="eval"))


# ============================================================ context
def load_json(b, gz=False):
    return json.loads(gzip.decompress(b) if gz else b)


def load_ctx():
    prov = json.loads((HERE / "provenance.json").read_bytes())
    ctx = {"files": {}, "prov": prov, "flags": {}}
    for p in sorted(HERE.rglob("*")):
        if p.is_file() and "__pycache__" not in p.parts and p.name != "provenance.json":
            ctx["files"][str(p.relative_to(HERE))] = p.read_bytes()
    ctx["public"] = {k: (ROOT / k).read_bytes() for k in prov["public_inputs_sha256"]}
    f, pub = ctx["files"], ctx["public"]
    ctx["conv"] = load_json(f["fixtures/conventions.json"])
    ctx["graphs"] = load_json(f["fixtures/graphs.json"])
    ctx["review"] = load_json(f["fixtures/review.json"])
    ctx["producer"] = load_json(f["fixtures/producer-record.json"])
    ctx["va"] = load_json(f["fixtures/values-batchA.json.gz"], True)
    ctx["vb"] = load_json(f["fixtures/values-batchB.json.gz"], True)
    ctx["ra_b"] = load_json(f["fixtures/route-a-batchB.json.gz"], True)
    ctx["inv"] = load_json(f["fixtures/inventory-excerpt.json.gz"], True)
    ctx["readme"] = f["README.md"].decode()
    ctx["Q"] = load_json(pub["benchmarks/qqbar-crossline-dressed-boxes8/fixtures/values.json"])["results_per_graph"]
    ctx["ra_q"] = load_json(pub["benchmarks/qqbar-crossline-dressed-boxes8/fixtures/route-a-laurent.json.gz"], True)["entries"]
    ctx["pub87"] = {r["name"]: r for r in load_json(pub["benchmarks/qqbar-bridge-partners/fixtures/qqbar-native-one.json.gz"], True)["routes"]}
    ctx["events"] = {ev: load_json(pub["benchmarks/qqbar-bridge-partners/fixtures/%s-point.json" % ("archived" if ev == "archived500" else ev)])
                     for ev in EVENTS}
    ctx["mt"] = {ev: ctx["events"][ev]["mt_GeV"] for ev in EVENTS}
    return ctx


def gA(ctx):
    return [g for g in ctx["graphs"]["graphs"] if g["batch"] == "A"]


def gB(ctx):
    return [g for g in ctx["graphs"]["graphs"] if g["batch"] == "B"]


def ell(ctx, ev, ch):
    return (math.log(ctx["mt"][ev] ** 2) if "mu=mt" in ch else 0.0) + (GE if ch.startswith("exp") else 0.0)


def transport(raw, l, orders):
    """multiply an [Re, Im, aRe, aIm] Laurent series by exp(2 eps l) (allowances with absolute values)."""
    t = [(2 * l) ** j / math.factorial(j) for j in range(len(orders))]
    out = {}
    for n in orders:
        re_ = im = are = aim = 0.0
        for j, tj in enumerate(t):
            m = n - j
            if m < orders[0]:
                break
            x = raw[str(m)]
            re_ += tj * x[0]; im += tj * x[1]; are += abs(tj) * x[2]; aim += abs(tj) * x[3]
        out[str(n)] = [re_, im, are, aim]
    return out


# ============================================================ checks
def check_pins(ctx):
    p = ctx["prov"]
    bad = []
    pk = p["package_files_sha256"]
    if set(pk) != set(ctx["files"]):
        bad.append(["file set", sorted(set(pk) ^ set(ctx["files"]))])
    for k, b in ctx["files"].items():
        if pk.get(k) != sha(b):
            bad.append([k, "sha256"])
    for k, b in ctx["public"].items():
        if p["public_inputs_sha256"][k] != sha(b):
            bad.append([k, "public input sha256"])
    rec = {r["role"]: r["sha256"] for r in p["private_sources_pinned"]["records"]}
    rv = ctx["review"]
    if rv["record"]["sha256"] != rec.get("independent review") or rv["reviewed"]["batchA"]["sha256"] != rec.get("batch A record") \
            or rv["reviewed"]["batchB"]["sha256"] != rec.get("batch B record"):
        bad.append(["review/record hashes disagree with provenance"])
    pr = ctx["producer"]["records"]
    if pr["batchA"]["sha256"] != rec.get("batch A record") or pr["batchB"]["sha256"] != rec.get("batch B record"):
        bad.append(["producer record hashes disagree with provenance"])
    if ctx["inv"]["source"]["sha256"] != p["private_sources_pinned"]["full_inventory_sha256"]:
        bad.append(["inventory source sha256"])
    if ctx["ra_b"]["description"].find(rec.get("batch B record", "-")) < 0:
        bad.append(["route-A fixture does not cite the batch-B record"])
    return not bad, {"package_files": len(pk), "public_inputs": len(ctx["public"]), "bad": bad}


def check_conventions(ctx):
    c, bad = ctx["conv"], []
    if c["scheme"] != HV:
        bad.append("HV text (F2)")
    if c["labels"] != {"A": LABEL_A, "B": LABEL_B}:
        bad.append("labels")
    if c["count"] != COUNT or ctx["graphs"]["count"] != COUNT:
        bad.append("count statement (F6)")
    for ev, want in (("archived500", (500.0, 173.3)), ("authors1tev", (1000.0, 175.0))):
        e = c["events"][ev]
        pe = ctx["events"][ev]
        if e["file"] not in ctx["public"] or e["sha256"] != sha(ctx["public"][e["file"]]):
            bad.append(ev + " event file")
        if abs(pe["momenta_GeV"][0][0] * 2 - want[0]) > 1e-9 or abs(pe["mt_GeV"] - want[1]) > 1e-9 or e["m_t_GeV"] != pe["mt_GeV"]:
            bad.append(ev + " kinematics")
    for b, (rg, rl) in RHO.items():
        if c["rho"][b] != {"rho_g": rg, "rho_L": rl}:
            bad.append("rho " + b)
    if "Feynman gauge" not in c["observable"] or "bare" not in c["observable"] or set(c["charts"]) != set(CHARTS + ["transport"]):
        bad.append("observable/charts")
    n = 16 * 2 * 4 * 3
    shape_a = sum(1 for g in ctx["va"]["values"] for ev in EVENTS for ch in CHARTS for p in PARTS
                  if [int(o) for o in ctx["va"]["values"][g][ev][ch][p]] == ORD_A)
    shape_b = sum(1 for g in ctx["vb"]["values"] for ev in EVENTS for ch in CHARTS
                  if [int(o) for o in ctx["vb"]["values"][g][ev]["total"][ch]] == ORD_B)
    if shape_a != n or shape_b != 4 * 2 * 4:
        bad.append(["value shapes", shape_a, shape_b])
    return not bad, {"bad": bad, "series_A": shape_a, "series_B": shape_b}


def check_inventory(ctx):
    """F3: stable ids, name spaces, the public87 -> full728 map, host identity of each batch-A pair."""
    G, inv, bad = ctx["graphs"], ctx["inv"]["routes"], []
    if G["public87_to_full728"] != MAP:
        bad.append("name map")
    for p in G["partners_nl1"]:
        full, pub = p["full728_name"], p["public87_name"]
        if MAP.get(pub) != full:
            bad.append(["partner map", pub, full])
        r87, r728 = ctx["pub87"].get(pub), inv.get(full)
        if not r87 or not r728 or not (r87["id"] == r728["id"] == p["stable_id"]):
            bad.append(["partner id", pub, full])
            continue
        keys = [k for k in r87 if k != "name" and r87[k] is not None]  # the public file leaves some fields null
        if len(keys) < 10 or any(r87[k] != r728.get(k) for k in keys):
            bad.append(["partner route differs between inventories", pub, full])
    names = [g["name"] for g in G["graphs"]]
    if len(names) != 20 or len(set(names)) != 20 or len(set(g["stable_id"] for g in G["graphs"])) != 20:
        bad.append("20 distinct graphs and ids")
    ids28 = set(g["stable_id"] for g in G["graphs"]) | set(p["stable_id"] for p in G["partners_nl1"])
    if len(ids28) != 28 or set(inv) != set(names) | set(MAP.values()):
        bad.append("28 routes")
    host_ok = 0
    for g in G["graphs"]:
        r = inv.get(g["name"])
        if not r or r["id"] != g["stable_id"] or r["weight"] != g["census_weight"]:
            bad.append(["graph id/weight", g["name"]])
            continue
        cp = g["c_partner"]
        if cp["name"] not in inv or inv[cp["name"]]["id"] != cp["stable_id"] or cp["name"] not in names:
            bad.append(["C partner", g["name"]])
        if g["batch"] == "A":
            q = g["partner_nl1"]
            rq = inv.get(q["full728_name"])
            if MAP.get(q["public87_name"]) != q["full728_name"] or not rq or rq["id"] != q["stable_id"] or rq["weight"] != q["census_weight"]:
                bad.append(["partner", g["name"]])
                continue
            ext = lambda x: [(f["pdg"], f["external"]) for f in x["fermions"] if f["external"]]
            same = r["family"] == rq["family"] and r["powers"] == rq["powers"] and ext(r) == ext(rq)
            loop_g = [f for f in rq["fermions"] if not f["external"]]
            kind = "ghost loop" if r["ghosts"] else "gluon loop"
            if not same or len(loop_g) != 1 or g["bubble"] != kind or r["trace_class"][:6] != "light0" or rq["trace_class"][:6] != "light1":
                bad.append(["host identity", g["name"], q["public87_name"]])
            else:
                host_ok += 1
    return not bad, {"graphs": len(names), "routes": len(inv), "partners": len(G["partners_nl1"]),
                     "batchA_host_identical": host_ok, "bad": bad}


def rho_of(ctx, g, part):
    f = ctx["flags"]
    b = g["bubble"]
    if f.get("swap_parts"):
        part = "long" if part == "metric" else "metric"
    r = rat(g["rho_g"] if part == "metric" else g["rho_L"])
    if f.get("ghost_sign") and b == "ghost loop":
        r = -r
    if f.get("colour_CF"):
        r = r * Rat(Poly([Fr(4, 9)]))  # C_F/T_F instead of C_A/T_F
    s = r.series(6)
    if f.get("drop_eps"):
        s = [s[0]] + [Fr(0)] * 5
    return s


def check_rho(ctx):
    bad = []
    ex = {b: (rat(x), rat(y)) for b, (x, y) in RHO.items()}
    for g in gA(ctx):
        for part, i in (("metric", 0), ("long", 1)):
            if not rat(g["rho_g"] if i == 0 else g["rho_L"]).same(ex[g["bubble"]][i]):
                bad.append(["rho", g["name"], part])
        cx, cq = Fr(g["colour"]), Fr(g["partner_nl1"]["colour"])
        if cx / cq != (6 if g["bubble"] == "gluon loop" else -6):
            bad.append(["colour ratio", g["name"], str(cx / cq)])
    f = ctx["flags"]
    sgn = -1 if f.get("ghost_sign") else 1
    gl, gh = ex["gluon loop"], ex["ghost loop"]
    gh = (gh[0] * Rat(Poly([sgn])), gh[1] * Rat(Poly([sgn])))
    D = Rat(Poly([4, -2]))
    r = Rat(Poly([0])) - (D * Rat(Poly([3])) - Rat(Poly([2]))) / (Rat(Poly([4])) * (D - Rat(Poly([2]))))
    brst = Rat(Poly([6])) * r
    tg, tl = gl[0] + gh[0], gl[1] + gh[1]
    if not (tg.same(brst) and tl.same(brst)):
        bad.append("BRST: gluon + ghost not transverse with C_A/T_F r(eps)")
    if (gl[0]).same(gl[1]):
        bad.append("gluon alone transverse (unexpected)")
    ser = {b: [[str(x) for x in rat(RHO[b][i]).series(5)] for i in (0, 1)] for b in RHO}
    want = {"gluon loop": [["-57/8"] + ["-21/8"] * 4, ["-33/4"] + ["-3"] * 4],
            "ghost loop": [["-3/8"] * 5, ["3/4"] + ["0"] * 4]}
    if ser != want:
        bad.append(["Taylor series", ser])
    return not bad, {"bad": bad, "series_eps0_to_eps4": ser, "brst_sum": "6 r(eps) = -3(5-3eps)/(2(1-eps))"}


def recompute_A(ctx, g, ev, ch):
    """batch-A series of one graph, event and chart from the released partner (float, producer order)."""
    f = ctx["flags"]
    q = g["partner_nl1"]["public87_name"]
    q = f.get("partner_override", {}).get(g["name"], q)
    colq = float(Fr(ctx["graphs"]["partners_nl1"][[p["public87_name"] for p in ctx["graphs"]["partners_nl1"]].index(q)]["colour"]))
    out = {}
    for part in ("metric", "long"):
        rho = [float(x) for x in rho_of(ctx, g, part)]
        Q = ctx["Q"][ev][q][part][ch]
        s = {}
        for n in ORD_A:
            if n == -4:
                z = ctx["ra_q"]["%s|%s|%s|n80" % (q, ev, part)]["laurent"]["-4"]
                a = 2 * abs(rho[0] * colq) * max(abs(z[0]), abs(z[1])) * f.get("eps4_scale", 1)
                s["-4"] = [0.0, 0.0, a, a]
                continue
            re_ = im = are = aim = 0.0
            for j in range(0, n + 4):
                k = str(n - j)
                if k not in Q:
                    continue
                re_ += rho[j] * Q[k][0]; im += rho[j] * Q[k][1]; are += abs(rho[j]) * Q[k][2]; aim += abs(rho[j]) * Q[k][3]
            s[str(n)] = [re_, im, are, aim]
        out[part] = s
    out["total"] = {o: [out["metric"][o][i] + out["long"][o][i] for i in range(4)] for o in out["metric"]}
    return out


def check_batchA(ctx, only=None):
    bad, nbit, n4, worst4 = [], 0, 0, 0.0
    for g in gA(ctx):
        if only and g["name"] not in only:
            continue
        for ev in EVENTS:
            for ch in CHARTS:
                calc = recompute_A(ctx, g, ev, ch)
                rec = ctx["va"]["values"][g["name"]][ev][ch]
                for part in PARTS:
                    for o in map(str, ORD_A):
                        x, y = rec[part][o], calc[part][o]
                        if o == "-4":
                            n4 += 1
                            ok = x[0] == 0 and x[1] == 0 and all(abs(x[i] - y[i]) <= 1e-14 * abs(y[i]) for i in (2, 3))
                            worst4 = max(worst4, max(abs(x[i] - y[i]) / abs(y[i]) for i in (2, 3)))
                        else:
                            ok = x == y
                            nbit += 4 * ok
                        if not ok:
                            bad.append([g["name"], ev, ch, part, o])
    return not bad, {"components_bit_identical": nbit, "eps_m4_entries": n4,
                     "eps_m4_allowance_max_rel_dev": "%.1e" % worst4, "n_mismatched": len(bad), "first": bad[:5]}


def check_transport_A(ctx):
    worst, n = 0.0, 0
    for g in gA(ctx):
        for ev in EVENTS:
            V = ctx["va"]["values"][g["name"]][ev]
            for ch in CHARTS[1:]:
                l = ell(ctx, ev, ch)
                for part in PARTS:
                    t = transport(V["raw_mu2=1"][part], l, ORD_A)
                    for o in map(str, ORD_A):
                        sc = max(max(abs(V[ch][p][o][0]), abs(V[ch][p][o][1])) for p in PARTS) or 1.0
                        d = max(abs(t[o][0] - V[ch][part][o][0]), abs(t[o][1] - V[ch][part][o][1])) / sc
                        worst, n = max(worst, d), n + 1
    return worst <= 1e-11, {"series": n, "max_diff_over_order_scale": "%.2e" % worst, "threshold": 1e-11}


def check_c_conjugation_A(ctx):
    """X at C(E) (rho x released route-A partner run at the conjugated event) vs the C partner X' at E."""
    f, res, worst = ctx["flags"], {}, 0.0
    byname = {g["name"]: g for g in gA(ctx)}
    for g in gA(ctx):
        q = g["partner_nl1"]["public87_name"]
        if q not in ("D113", "D114", "D115", "D116"):
            continue
        xp = f.get("c_override", {}).get(g["name"], g["c_partner"]["name"])
        colq = float(Fr(g["partner_nl1"]["colour"]))
        for ev in EVENTS:
            w = 0.0
            for part in ("metric", "long"):
                rho = [float(x) for x in rho_of(ctx, g, part)]
                L = ctx["ra_q"]["%s|%s|%s|n80|C" % (q, ev, part)]["laurent"]
                V = ctx["va"]["values"][xp][ev]["raw_mu2=1"]
                for n in range(-3, 2):
                    re_ = sum(rho[j] * colq * L[str(n - j)][0] for j in range(0, n + 4))
                    im = sum(rho[j] * colq * L[str(n - j)][1] for j in range(0, n + 4))
                    sc = max(max(abs(V[p][str(n)][0]), abs(V[p][str(n)][1])) for p in PARTS)
                    d = max(abs(re_ - V[part][str(n)][0]), abs(im - V[part][str(n)][1])) / sc
                    w = max(w, d)
            res["%s(C(%s)) vs %s(%s)" % (g["name"], ev, xp, ev)] = "%.2e" % w
            worst = max(worst, w)
    ok = len(res) == 16 and worst <= 1e-8 and all(byname[g]["c_partner"]["name"] in byname for g in byname)
    return ok, {"pairs": len(res), "max_diff_over_order_scale": "%.2e" % worst, "threshold": 1e-8, "per": res}


def lau(ctx, key):
    return {int(k): complex(*v) for k, v in ctx["ra_b"]["entries"][key]["laurent"].items()}


def raw_B(ctx, g, ev):
    f = ctx["flags"]
    col = ctx["ra_b"]["colour_float_used"][g]
    L = lau(ctx, "%s|%s|se|n80" % (g, ev))
    var = {t: lau(ctx, "%s|%s|se|%s" % (g, ev, t)) for t in ("n64", "K32", "lam5")}
    A3 = BQ_M1 / 3 * complex(*ctx["ra_b"]["entries"]["%s|%s|intpower|ninjars" % (g, ev)]["value"]["-2"])
    raw = {}
    for o in ORD_B:
        c = L[o]
        sre = max(abs((var[t][o] - c).real) for t in var)
        sim = max(abs((var[t][o] - c).imag) for t in var)
        are = abs(col) * max(sre, 3 * abs((var["n64"][o] - c).real))
        aim = abs(col) * max(sim, 3 * abs((var["n64"][o] - c).imag))
        if o == -4:
            k = f.get("eps4_scale_B", 1)
            are = max(are, k * 2 * abs(col * c.real)); aim = max(aim, k * 2 * abs(col * c.imag))
        if o == -3:
            are = max(are, 2 * abs(col * (c - A3).real)); aim = max(aim, 2 * abs(col * (c - A3).imag))
        raw[str(o)] = [col * c.real, col * c.imag, are, aim]
    return raw


def check_batchB(ctx):
    bad, nbit, worst = [], 0, 0.0
    for g in gB(ctx):
        n = g["name"]
        col = ctx["ra_b"]["colour_float_used"][n]
        if abs(col - float(Fr(g["colour"]))) > 1e-14 or g["colour_float_used"] != col:
            bad.append([n, "colour"])
        for ev in EVENTS:
            raw = raw_B(ctx, n, ev)
            V = ctx["vb"]["values"][n][ev]["total"]
            if raw != V["raw_mu2=1"]:
                bad.append([n, ev, "raw_mu2=1"])
            else:
                nbit += 4 * len(ORD_B)
            for ch in CHARTS[1:]:
                t = transport(raw, ell(ctx, ev, ch), ORD_B)
                for o in map(str, ORD_B):
                    x, y = V[ch][o], t[o]
                    if x == y:
                        nbit += 4
                        continue
                    sc = max(abs(x[0]), abs(x[1]))
                    d = max(abs(x[i] - y[i]) / (abs(y[i]) if i > 1 else sc) for i in range(4))
                    worst = max(worst, d)
                    if d > 1e-13:
                        bad.append([n, ev, ch, o])
    return not bad, {"components_bit_identical": nbit, "components": 4 * 2 * 4 * 5 * 4,
                     "max_rel_dev_not_bit_identical": "%.1e" % worst, "bad": bad[:6]}


def check_batchB_support(ctx):
    """leading pole, C conjugation and the integer-power control (the 1 TeV single-route support)."""
    f, bad, out = ctx["flags"], [], {"leading_pole_max_rel": 0.0, "c_conjugation_max_rel": 0.0, "intpower_max_rel": 0.0}
    for g in gB(ctx):
        n = g["name"]
        col = ctx["ra_b"]["colour_float_used"][n]
        for ev in EVENTS:
            L = lau(ctx, "%s|%s|se|n80" % (n, ev))
            Li = lau(ctx, "%s|%s|int|n80" % (n, ev))
            pred = f.get("bq_sign", 1) * BQ_M1 / 3 * Li[-2]
            rel = abs(L[-3] - pred) / abs(pred)
            out["leading_pole_max_rel"] = max(out["leading_pole_max_rel"], rel)
            a = ctx["vb"]["values"][n][ev]["total"]["raw_mu2=1"]["-3"]
            if rel > 1e-9 or abs(col * (L[-3] - pred).real) > a[2] or abs(L[-4]) / abs(L[-3]) > 1e-10:
                bad.append([n, ev, "leading pole", rel])
            for lib in ("ninjars", "tirust"):
                v = ctx["ra_b"]["entries"]["%s|%s|intpower|%s" % (n, ev, lib)]["value"]
                for o in (-2, -1, 0):
                    r = abs(complex(*v[str(o)]) - Li[o]) / abs(Li[o])
                    out["intpower_max_rel"] = max(out["intpower_max_rel"], r)
                    if r > 1e-6:
                        bad.append([n, ev, lib, o])
        if n in ("D434", "D435"):
            gp = f.get("c_override_B", {}).get(n, g["c_partner"]["name"])
            colp = ctx["ra_b"]["colour_float_used"][gp]
            for ev in EVENTS:
                Lc = lau(ctx, "%s|%s|se|n80|C" % (n, ev))
                Lp = lau(ctx, "%s|%s|se|n80" % (gp, ev))
                for o in (-3, -2, -1, 0):
                    r = abs(col * Lc[o] - colp * Lp[o]) / abs(colp * Lp[o])
                    out["c_conjugation_max_rel"] = max(out["c_conjugation_max_rel"], r)
                    if r > 1e-10:
                        bad.append(["%s(C(%s)) vs %s" % (n, ev, gp), o, r])
    return not bad, {k: "%.2e" % v for k, v in out.items()} | {"bad": bad[:6]}


def check_recorded_failures(ctx):
    """F4: the producer's n96 failure (D435/archived500/eps^-3) is reproduced and kept; the reviewer's R is added."""
    bad, n96, n48 = [], [], 0
    for g in gB(ctx):
        n = g["name"]
        col = ctx["ra_b"]["colour_float_used"][n]
        for ev in EVENTS:
            L = lau(ctx, "%s|%s|se|n80" % (n, ev))
            raw = ctx["vb"]["values"][n][ev]["total"]["raw_mu2=1"]
            for t in ("n96", "n48"):
                V = lau(ctx, "%s|%s|se|%s" % (n, ev, t))
                for o in ORD_B[1:]:
                    d = V[o] - L[o]
                    r = max(abs(col * d.real) / raw[str(o)][2], abs(col * d.imag) / raw[str(o)][3])
                    if r > 1:
                        if t == "n96":
                            n96.append(["%s/%s/%d" % (n, ev, o), round(r, 4)])
                        else:
                            n48 += 1
    if [x[0] for x in n96] != ["D435/archived500/-3"] or abs(n96[0][1] - 1.0215) > 1e-3:
        bad.append(["n96 failure not reproduced as recorded", n96])
    if n48 != 32:
        bad.append(["n48 count", n48])
    rv = ctx["review"]["B3_eps_m3_allowance"]["per_point"]
    f4 = {}
    for n, rec in rv.items():
        g = n.split("/")[0]
        col = ctx["ra_b"]["colour_float_used"][g]
        P = ctx["vb"]["values"][g]["archived500"]["total"]["raw_mu2=1"]["-3"]
        a = P[2]
        if P[0] != rec["P_n80"] or a != rec["published_allowance"]:
            bad.append([n, "P or allowance differs from the review"])
        r80 = abs(P[0] - rec["R"]) / a
        if r80 > 1:
            bad.append([n, "|n80 - R| > allowance"])
        f4[n] = {"abs_n80_minus_R_over_allowance": round(r80, 4)}
        cx = float(Fr(next(x["colour"] for x in gB(ctx) if x["name"] == g)))
        e = ctx["ra_b"]["entries"]
        Ak = cx * (BQ_M1 / 3 * lau(ctx, g + "|archived500|int|n80")[-2]).real          # leading pole on the kernel box
        An = cx * (BQ_M1 / 3 * complex(*e[g + "|archived500|intpower|ninjars"]["value"]["-2"])).real  # A of rule R3
        rk, rn = abs(rec["R"] - Ak) / abs(Ak), abs(rec["R"] - An) / abs(An)
        f4[n].update(rel_R_minus_pole_on_kernel_box="%.3e" % rk, rel_R_minus_A_ninjars="%.2e" % rn,
                     abs_R_minus_A_ninjars_over_allowance=round(abs(rec["R"] - An) / a, 3))
        if rk > 1e-13 or rn > 2e-12 or abs(rec["R"] - An) > a:
            bad.append([n, "R vs leading-pole relation", rk, rn])
        if g == "D435":
            n96v = col * lau(ctx, "D435|archived500|se|n96")[-3].real
            r96 = abs(n96v - rec["R"]) / a
            f4[n].update(abs_n96_minus_R_over_allowance=round(r96, 4))
            if abs(r80 - 0.386) > 1e-3 or abs(r96 - 1.4076) > 1e-3 or rk != rec["rel_R_minus_analytic_A"]:
                bad.append(["F4 numbers", r80, r96, rk])
    return not bad, {"n96_outside_allowance": n96, "n48_outside_allowance": n48, "F4_reviewer_R": f4, "bad": bad}


def label_classes(ctx):
    G = ctx["graphs"]["graphs"]
    return {"A: " + LABEL_A: [{"graph": g["name"], "stable_id": g["stable_id"]} for g in G if g["label_class"] == "A"],
            "B: " + LABEL_B: [{"graph": g["name"], "stable_id": g["stable_id"]} for g in G if g["label_class"] == "B"]}


def check_labels(ctx):
    bad = []
    G = ctx["graphs"]
    if G["labels"] != {"A": LABEL_A, "B": LABEL_B} or ctx["va"]["label"] != LABEL_A or ctx["vb"]["label"] != LABEL_B:
        bad.append("label text")
    rt = ctx["review"]["release_table"]
    if sorted(rt) != sorted(g["name"] for g in G["graphs"]):
        bad.append("release table graph set")
    for g in G["graphs"]:
        r = rt.get(g["name"], {})
        want = LABEL_A if g["batch"] == "A" else LABEL_B
        if g["label_class"] != g["batch"] or r.get("decision") != "release with label" or r.get("label") != want:
            bad.append(["label", g["name"]])
        if g["batch"] == "B":
            ic = g["independent_confirmation"]
            if not ic["authors1tev"].startswith("SINGLE-ROUTE") or "second route (B1)" not in ic["archived500"]:
                bad.append(["batch-B event labels", g["name"]])
        elif g["partner_nl1"]["public87_name"] != r.get("partner_public87_name"):
            bad.append(["partner name vs review", g["name"]])
    na = sum(g["batch"] == "A" for g in G["graphs"])
    if (na, len(G["graphs"]) - na) != (16, 4):
        bad.append("16 + 4")
    return not bad, {"bad": bad, "class_A": na, "class_B": len(G["graphs"]) - na}


def check_review(ctx):
    r, bad = ctx["review"], []
    if r["reviewer"] != REVIEWER:
        bad.append("reviewer")
    if not r["overall_verdict"].startswith("PASS-WITH-FIXES"):
        bad.append("verdict")
    if [x["id"] for x in r["findings"]] != ["F%d" % i for i in range(1, 10)]:
        bad.append("findings F1-F9")
    v = r["criteria_verdicts"]
    if v.get("A1") != "PASS" or v.get("A2") != "PASS" or v.get("A3") != "PASS" or v.get("B2") != "PASS" \
            or not v.get("B1", "").startswith("PASS (archived500") or v.get("B3") != "PASS-WITH-FIXES":
        bad.append(["criteria", v])
    if r["A2_recomputation"].get("components") != 4608 or r["A2_recomputation"].get("max_abs_diff") != 0.0:
        bad.append("A2")
    t = r["B1_second_route"]["targets"]
    if len(t) != 4 or not all(x["pass_"] for x in t.values()):
        bad.append("B1 targets")
    if "not covered" not in r["B1_second_route"]["authors1tev"]:
        bad.append("B1 1 TeV not covered must be stated")
    return not bad, {"bad": bad, "verdict": r["overall_verdict"][:60]}


def check_hygiene(ctx):
    hits = []
    texts = dict(ctx["files"])
    texts["provenance.json"] = json.dumps(ctx["prov"]).encode()
    for k, b in texts.items():
        if k.endswith(".gz"):
            b = gzip.decompress(b)
        for m in PRIVATE.finditer(b.decode("utf-8", "replace")):
            hits.append([k, m.group(0)])
    return not hits, {"files_scanned": len(texts), "hits": hits[:10]}


def check_readme(ctx):
    t = ctx["readme"]
    need = [LABEL_A, LABEL_B, HV, COUNT, REVIEWER, "python3 -B -I benchmarks/qqbar-bubble-wp5-nl0/verify.py", "not a bound",
            "d6c3a5b", "0.39", "1.41", "7.7e-14", "1.5e-12", "library-based leading-pole relation", "1.02"]
    need += ["%s = %s" % (k, v) for k, v in MAP.items()]
    need += [g["stable_id"] for g in ctx["graphs"]["graphs"]] + [p["stable_id"] for p in ctx["graphs"]["partners_nl1"]]
    miss = [x for x in need if x not in t]
    return not miss, {"required": len(need), "missing": miss[:10]}


CHECKS = [("pins", check_pins), ("conventions", check_conventions), ("inventory_stable_ids", check_inventory),
          ("rho_exact_and_brst", check_rho), ("batchA_recomputed_from_partners", check_batchA),
          ("batchA_chart_transport", check_transport_A), ("batchA_c_conjugation", check_c_conjugation_A),
          ("batchB_recomputed_from_route_a", check_batchB), ("batchB_pole_c_intpower", check_batchB_support),
          ("recorded_failures_and_F4", check_recorded_failures), ("labels_and_release_table", check_labels),
          ("review_record", check_review), ("hygiene", check_hygiene), ("readme", check_readme)]


# ============================================================ negative controls
def controls(ctx):
    out = []

    def run(name, mutate, check, **kw):
        c = copy.deepcopy(ctx)
        mutate(c)
        try:
            ok, _ = check(c, **kw) if kw else check(c)
        except Exception as e:  # noqa: BLE001  a crash also counts as a failure of the mutated input
            ok = False
        out.append({"control": name, "check": check.__name__, "fails_as_required": not ok})

    def flag(k, v=True):
        return lambda c: c["flags"].__setitem__(k, v)

    run("n1 wrong partner: D057 from D114 instead of D113", flag("partner_override", {"D057": "D114"}), check_batchA,
        only={"D057"})
    run("n2 wrong partner: D148 from D116 instead of D115", flag("partner_override", {"D148": "D116"}), check_batchA,
        only={"D148"})
    run("n3 ghost-loop sign flipped (values)", flag("ghost_sign"), check_batchA)
    run("n3b ghost-loop sign flipped (BRST transversality)", flag("ghost_sign"), check_rho)
    run("n4 C partner as partner: D057 from D120 (C image of D113)", flag("partner_override", {"D057": "D120"}),
        check_batchA, only={"D057"})
    run("n4b C partner as partner: D147 from D119 (C image of D114)", flag("partner_override", {"D147": "D119"}),
        check_batchA, only={"D147"})
    run("n5 metric and long rho swapped", flag("swap_parts"), check_batchA)
    run("n6 eps dependence of rho dropped", flag("drop_eps"), check_batchA)
    run("n7 colour ratio C_F/T_F instead of C_A/T_F", flag("colour_CF"), check_batchA)
    run("n8 eps^-4 allowance halved (batch A)", flag("eps4_scale", 0.5), check_batchA)
    run("n9 batch A C check against the wrong C partner (D057 vs D061)", flag("c_override", {"D057": "D061"}),
        check_c_conjugation_A)
    run("n10 batch B C check against the wrong C partner (D434 vs D448)", flag("c_override_B", {"D434": "D448"}),
        check_batchB_support)
    run("n11 b_q sign flipped in the leading-pole relation", flag("bq_sign", -1), check_batchB_support)
    run("n12 eps^-4 allowance rule of batch B halved", flag("eps4_scale_B", 0.5), check_batchB)

    def mt_wrong(c):
        c["mt"]["authors1tev"] = 173.3
    run("n13 m_t = 173.3 at 1 TeV in the chart transport", mt_wrong, check_batchB)

    def tamper(c):
        b = bytearray(c["files"]["fixtures/values-batchA.json.gz"])
        b[len(b) // 2] ^= 1
        c["files"]["fixtures/values-batchA.json.gz"] = bytes(b)
    run("n14 one byte of the batch-A values changed", tamper, check_pins)

    def one_value(c):
        x = c["va"]["values"]["D146"]["authors1tev"]["exp_mu=mt"]["total"]["0"]
        x[0] = x[0] * (1 + 1e-12)
    run("n15 one batch-A value changed by 1e-12 relative", one_value, check_batchA, only={"D146"})

    def two_route(c):
        for g in c["graphs"]["graphs"]:
            if g["batch"] == "B":
                g["independent_confirmation"]["authors1tev"] = "confirmed by an independent second route"
    run("n16 batch-B 1 TeV values labelled two-route", two_route, check_labels)

    def bad_map(c):
        c["graphs"]["public87_to_full728"]["D113"] = "D437"
    run("n17 name map D113 = D437", bad_map, check_inventory)

    def bad_partner_id(c):
        g = next(x for x in c["graphs"]["graphs"] if x["name"] == "D061")
        g["partner_nl1"] = dict(g["partner_nl1"], full728_name="D113")
    run("n18 partner given under its colliding public name in the full inventory", bad_partner_id, check_inventory)

    def no_hv(c):
        c["conv"]["scheme"] = "HV"
    run("n19 HV convention without the 4-dimensional Born index (F2)", no_hv, check_conventions)

    def private(c):
        c["files"]["README.md"] = c["files"]["README.md"] + ("\nsee " + "checks" + "/native" + "-campaign/x\n").encode()
    run("n20 link into a private work directory in the README", private, check_hygiene)

    def hide_failure(c):
        k = "D435|archived500|se|n96"
        L = c["ra_b"]["entries"][k]["laurent"]
        L["-3"] = c["ra_b"]["entries"]["D435|archived500|se|n80"]["laurent"]["-3"]
    run("n21 recorded n96 failure removed", hide_failure, check_recorded_failures)

    def withhold(c):
        c["review"]["release_table"]["D449"]["decision"] = "withhold"
    run("n22 a graph withheld in the release table", withhold, check_labels)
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
    receipt = {"verifier": PKG + "/verify.py", "python": sys.version.split()[0],
               "graphs": len(ctx["graphs"]["graphs"]), "label_classes": label_classes(ctx), "checks": res,
               "negative_controls": ctl, "checks_passed": sum(r["pass"] for r in res), "checks_total": len(res),
               "controls_failing_as_required": sum(c["fails_as_required"] for c in ctl), "controls_total": len(ctl),
               "pass": allok}
    if a.output:
        Path(a.output).write_text(json.dumps(receipt, indent=1) + "\n")
    print(json.dumps({k: receipt[k] for k in ("graphs", "checks_passed", "checks_total",
                                              "controls_failing_as_required", "controls_total", "pass")}))
    sys.exit(0 if allok else 1)


if __name__ == "__main__":
    main()
