#!/usr/bin/env python3
"""Verifier of the q qbar n_l^0 one-loop-product package (38 graphs, poles of D462/D463).

Standard library only, no network.  Run from the package directory of a checkout or of a `git archive`:

    python3 -B verify.py            # checks, mutation tests, then compares results.json
    python3 -B verify.py --write    # (maintainer) rewrite results.json

It recomputes every published value from the stored factor and heavy-side series, re-derives the factor
series from their closed forms, rebuilds the public-input parts of the heavy series from the pinned public
files, and runs five mutation tests that must fail for their stated reason.
"""
import cmath
import gzip
import hashlib
import json
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
EG = 0.57721566490153286060651209008240243
CF, CA, TF = 4.0 / 3.0, 3.0, 0.5
EVS = ("archived", "authors")
SCALES = ("mu_mt", "mu2_1")
ZERO_REL = 1e-11            # a stored coefficient below this fraction of its series' largest is a numerical zero
TOL_RECOMPUTE = 1e-12       # recomputed vs published, relative to the largest published coefficient of the block
TOL_EXP = 1e-12             # exp vs exp(2 gamma_E eps) x raw over the full series
TOL_FACTOR = 1e-13          # stored factor series vs the stdlib closed-form expansion
TOL_PUBLIC = 1e-13          # stored heavy series vs rebuilt from the public files
TOL_LIGHT = 1e-12           # 2 x Pi_q x M (route A word) vs the public light-bubble graph


def jload(p):
    b = Path(p).read_bytes()
    return json.loads(gzip.decompress(b) if str(p).endswith(".gz") else b)


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def cser(d):
    return {int(k): complex(*v) for k, v in d.items()}


def conv(a, b, o):
    return sum(a[i] * b[o - i] for i in a if (o - i) in b)


def mul(a, b, lo, hi):
    return {o: conv(a, b, o) for o in range(lo, hi + 1)}


def expser(c, n=10):
    return {k: c ** k / math.factorial(k) for k in range(n)}


def shift(s, L, lo, hi):
    return mul(s, expser(L), lo, hi)


def smax(s):
    return max(abs(v) for v in s.values())


def lead(s):
    """first order whose coefficient is not a numerical zero, and the largest numerical zero below it (relative)"""
    m = smax(s)
    ks = sorted(s)
    for k in ks:
        if abs(s[k]) > ZERO_REL * m:
            below = [abs(s[j]) / m for j in ks if j < k]
            return k, max(below) if below else 0.0
    raise ValueError("zero series")


def g3(x):
    return float("%.3g" % x) if x else 0.0


# ---------------------------------------------------------------- closed-form factor series (stdlib)
def zeta(k):
    if k == 2:
        return math.pi ** 2 / 6
    N = 1000
    return sum(n ** -k for n in range(1, N)) + N ** (1 - k) / (k - 1) + 0.5 * N ** -k + k * N ** (-k - 1) / 12


def ps_exp(a, n):
    """exp of a power series a (a[0] may be nonzero), coefficients 0..n-1"""
    e = [0j] * n
    e[0] = cmath.exp(a[0])
    for k in range(1, n):
        e[k] = sum(j * a[j] * e[k - j] for j in range(1, k + 1)) / k
    return e


def ps_mul(a, b, n):
    return [sum(a[i] * b[k - i] for i in range(k + 1)) for k in range(n)]


def factor_series(s, mu2, lo=-2, hi=5):
    n = hi + 3
    L = math.log(s / mu2) - 1j * math.pi
    lr = [0j] * n
    lr[1] = -EG
    for k in range(2, n):
        lr[k] = zeta(k) / k * ((-1) ** k + 2 - 2 ** k)
    ms = [(-L) ** k / math.factorial(k) / (16 * math.pi ** 2) for k in range(n)]
    base = ps_mul(ps_exp(lr, n), ms, n)                      # rG x ms, Taylor
    geo = lambda r, c: [c * r ** k for k in range(n)]        # c / (1 - r eps)
    eB0 = ps_mul(base, geo(2, 1), n)                         # eps x B0
    e2C = base                                               # eps^2 x sC0

    def lin(c0, c1):
        return [c0, c1] + [0] * (n - 2)

    def laur(t, p):                                           # Taylor t of eps^p f -> Laurent of f
        return {k - p: t[k] for k in range(n) if lo <= k - p <= hi}
    third = geo(2 / 3, 1 / 3)                                 # 1/(3 - 2 eps)
    out = {"q": laur(ps_mul(ps_mul(lin(-TF * 4, TF * 4), third, n), eB0, n), 1),
           "Bg": laur(ps_mul(ps_mul(lin(CA * 19 / 4, -CA * 3), third, n), eB0, n), 1),
           "Bgh": laur(ps_mul(ps_mul(lin(CA / 4, 0), third, n), eB0, n), 1),
           "Vq1-NA": laur([-(CA / 2) * c for c in eB0], 1)}
    eps2B0 = [0j] + eB0[:-1]                                  # eps^2 x B0
    va = [(CF - CA / 2) * (-2 * e2C[k] - (3 * eps2B0[k] + 2 * (eps2B0[k - 1] if k else 0))) for k in range(n)]
    out["Vq1-A"] = laur(va, 2)
    for k in out:
        out[k] = {o: out[k].get(o, 0j) for o in range(lo, hi + 1)}
    return out


# ---------------------------------------------------------------- inputs
PUBLIC = {
    "top_current_results": "benchmarks/qqbar-bridge-top-current/results.json",
    "external_controls": "benchmarks/qqbar-bridge-top-current/fixtures/external-controls.json.gz",
    "independent_eps1": "benchmarks/qqbar-bridge-top-current/fixtures/independent-eps1.json.gz",
    "soft_box_check": "benchmarks/qqbar-bridge-soft-box-check/results.json",
    "partners_results": "benchmarks/qqbar-bridge-partners/results.json",
    "double_heavy_fixture": "double_heavy_double_virtual/fixtures/fixed_events.json.gz",
    "archived_point": "benchmarks/two-loop-complete-mixed-gg.json",
    "authors_point": "benchmarks/qqbar-bridge-top-current/fixtures/authors-point.json",
}


class Data:
    def __init__(self):
        f = HERE / "fixtures"
        self.pins = jload(f / "pins.json")
        self.events = jload(f / "events.json")["events"]
        self.fac = {k: cser(v) for k, v in jload(f / "factor-series.json")["series"].items()}
        h = jload(f / "heavy-series.json")
        self.heavy_doc = h
        self.MA = {k: cser(v) for k, v in h["route_A"].items()}
        self.MB = {k: cser(v) for k, v in h["route_B"].items()}
        self.MBN = {k: cser(v) for k, v in h["route_B_N_minus_1"].items()}
        self.values = jload(f / "values.json.gz")
        self.table = jload(f / "producer-table.json.gz")["graphs"]
        self.cl = jload(f / "classification.json")
        self.pub = {k: jload(REPO / p) for k, p in PUBLIC.items()}


def published(g, blk, m):
    b = g["blocks"][blk][m]
    return {o: complex(re, im) for o, re, im in zip(b["orders"], b["2Re"], b["2Im"])}


def composition(D, n):
    g = D.values["graphs"][n]
    return g["composition"]


def series_inputs(D, n, ev, sc, route):
    """(list of factor series, heavy series or Born overlap) for graph n"""
    c = composition(D, n)
    if "spine" in c:
        keys = [x for x in c["spine"].split("|")[:-1] if x != "Vq0"]
        ov = D.events[ev]["born_overlap"][c["born_diagram"]]
        return [D.fac[f"{ev}|{sc}|{k}|s"] for k in keys], {0: complex(*ov)}
    F = D.fac[f"{ev}|{sc}|{c['light_factor']['name']}|{c['light_factor']['argument']}"]
    M = (D.MA if route == "A" else D.MB)[f"{ev}|{sc}|{c['heavy']['object']}"]
    return [F], M


def recompute(D, n, ev, sc, route, orders):
    Fs, M = series_inputs(D, n, ev, sc, route)
    prod = Fs[0]
    for F in Fs[1:]:
        prod = mul(prod, F, -4, 5)
    lo = min(orders)
    true_lead = sum(lead(F)[0] for F in Fs) + lead(M)[0]
    raw = {o: 2 * conv(prod, M, o) for o in range(min(lo, true_lead), max(orders) + 1)}
    exp = shift({o: v for o, v in raw.items() if o >= true_lead}, 2 * EG, true_lead, max(orders))
    return {"raw": {o: raw[o] for o in orders}, "exp": {o: exp[o] for o in orders}}


def rel(a, b, ref):
    return max(abs(a[o] - b[o]) for o in a) / ref


# ---------------------------------------------------------------- checks
def check_pins(D):
    bad = []
    for name, h in D.pins["fixtures"].items():
        if sha(HERE / "fixtures" / name) != h:
            bad.append(name)
    for name, h in D.pins["public"].items():
        if sha(REPO / name) != h:
            bad.append(name)
    for name, h in D.pins["code"].items():
        if sha(HERE / name) != h:
            bad.append(name)
    n = len(D.pins["fixtures"]) + len(D.pins["public"]) + len(D.pins["code"])
    return not bad, {"files": n, "mismatches": bad}


def check_events(D):
    arch = next(x for x in D.pub["archived_point"]["points"] if x["point"] == "archived")
    pts = {"archived": arch, "authors": D.pub["authors_point"]}
    fx = {e["event"]: e for e in D.pub["double_heavy_fixture"]["events"]}
    worst, worst_fx = 0.0, 0.0
    ok = True
    mink = lambda a, b: (a[0] + b[0]) ** 2 - sum((a[i] + b[i]) ** 2 for i in (1, 2, 3))
    for ev, e in D.events.items():
        p = e["momenta_GeV"]
        ok &= p == pts[ev]["momenta_GeV"] and e["mt_GeV"] == pts[ev]["mt_GeV"] and e["mh_GeV"] == pts[ev]["mh_GeV"]
        worst = max(worst, abs(mink(p[0], p[1]) - e["s_GeV2"]) / e["s_GeV2"], abs(mink(p[2], p[3]) - e["K2_GeV2"]) / e["K2_GeV2"])
        worst_fx = max(worst_fx, max(abs(a - b) for u, v in zip(p, fx[ev]["momenta_GeV"]) for a, b in zip(u, v)) / p[0][0])
        ok &= e["mt_GeV"] == fx[ev]["top_mass_GeV"]
    return ok and worst < 1e-12 and worst_fx < 1e-13, {
        "momenta_mt_mh_equal_public_points": ok, "max_rel_s_K2_from_momenta": g3(worst),
        "double_heavy_fixture_momenta_max_rel_difference": g3(worst_fx), "mt_GeV": {ev: D.events[ev]["mt_GeV"] for ev in EVS}}


def check_factor_series(D):
    worst = 0.0
    for ev, e in D.events.items():
        for sc in SCALES:
            mu2 = e["mt_GeV"] ** 2 if sc == "mu_mt" else 1.0
            for arg in ("s", "K2"):
                ref = factor_series(e[arg + "_GeV2"], mu2)
                for k, sr in ref.items():
                    st = D.fac[f"{ev}|{sc}|{k}|{arg}"]
                    worst = max(worst, max(abs(st[o] - sr[o]) for o in sr) / smax(sr))
    return worst <= TOL_FACTOR, {"series": len(D.fac), "max_rel_stored_minus_stdlib_closed_form": g3(worst), "tolerance": TOL_FACTOR,
                                 "orders": "eps^-2 .. eps^5"}


def check_public_heavy(D):
    """rebuild the public-input parts of the heavy series"""
    P = D.pub
    out = {}
    # T_H route A from the double-heavy fixture
    worst = 0.0
    for e in P["double_heavy_fixture"]["events"]:
        q = e["qqbar"]
        w = [{r["power"]: complex(r["re"], r["im"]) for r in ws} for ws in q["one_loop_weights_born_metric_momentum"]]
        ov = {k: 0j for k in range(-2, 3)}
        for h in q["helicities"]:
            B, J, L = [complex(*z) if isinstance(z, list) else complex(z["re"], z["im"]) for z in h["currents_born_metric_momentum"]]
            for k in range(-2, 3):
                ov[k] += 2 * B.conjugate() * (J * w[1][k] + L * w[2][k]) / 2
        raw = mul(ov, expser(-EG), -2, 2)
        for sc in SCALES:
            m2 = e["top_mass_GeV"] ** 2 if sc == "mu_mt" else 1.0
            t = shift(raw, math.log(m2 / e["mu_squared_GeV2"]), -2, 2)
            st = D.MA[f"{e['event']}|{sc}|TH"]
            worst = max(worst, max(abs(t[k] - st[k]) for k in t) / smax(t))
    out["T_H_route_A_vs_double_heavy_fixture"] = g3(worst)
    # soft boxes route B
    worst = 0.0
    xc = P["external_controls"]
    sb = P["soft_box_check"]
    for ev in EVS:
        mt2 = D.events[ev]["mt_GeV"] ** 2
        for w in D.cl["soft_box_words"]:
            if ev == "archived":
                row = [r for r in xc["radial-projective-eps1.json"]["rows"].values() if r["word"] == w][0]
                kap = complex(*row["kappa_native"])
                s1 = {o: complex(*row[str(o)]["radial"]) * kap / (2 * CF) for o in range(-2, 2)}
                S = {"mu2_1": s1, "mu_mt": shift(s1, math.log(mt2), -2, 1)}
            else:
                v = sb["one_loop_per_graph"][w]["independent_BstarM1_raw_mu_mt"]
                s1 = {o: complex(*v[str(o)]) for o in range(-1, 2)}
                s1[-2] = 0j
                S = {"mu_mt": s1, "mu2_1": shift(s1, math.log(1 / mt2), -2, 1)}
            for sc in SCALES:
                st = D.MB[f"{ev}|{sc}|{w}"]
                worst = max(worst, max(abs(S[sc][k] - st[k]) for k in st) / smax(S[sc]))
    out["soft_box_route_B_vs_public"] = g3(worst)
    # finite box route B eps^0, eps^1 = public deps cube
    worst = 0.0
    BOX = D.cl["finite_box_word"]
    for ev in EVS:
        dc = P["independent_eps1"]["sources"]["review_exact_deps_cube"]["events"][ev][BOX]["central"]
        st = D.MB[f"{ev}|mu_mt|{BOX}"]
        ref = smax(st)
        worst = max(worst, abs(st[0] - complex(*dc["0"])) / ref, abs(st[1] - complex(*dc["1"])) / ref, abs(st[-1]) / ref, abs(st[-2]) / ref)
        circ = D.MBN[f"{ev}|mu_mt|{BOX}_circle_N200"]
        worst = max(worst, abs(st[2] - circ[2]) / ref)
    out["finite_box_route_B_vs_public_deps_cube"] = g3(worst)
    # route A words: 2 x Pi_q x M equals the public light-bubble graph through eps^0
    worst = 0.0
    tc = P["top_current_results"]["events"]
    for ev in EVS:
        for sc in SCALES:
            Fq = D.fac[f"{ev}|{sc}|q|s"]
            for w, lg in D.heavy_doc["light_graph_of_word"].items():
                pubg = tc[ev][sc]["graphs"][lg["id"]]
                assert pubg["name"] == lg["name"]
                p = {o: complex(*pubg["raw"][o + 4]) for o in range(-4, 1)}
                M = D.MA[f"{ev}|{sc}|{w}"]
                v = {o: 2 * conv(Fq, M, o) for o in range(-4, 1)}
                worst = max(worst, max(abs(v[o] - p[o]) for o in p) / smax(p))
    light = g3(worst)
    ok = all(v <= TOL_PUBLIC for v in out.values()) and light <= TOL_LIGHT
    out["route_A_words_2_Piq_M_vs_public_light_graphs"] = light
    return ok, dict(out, tolerance=TOL_PUBLIC, tolerance_light_graphs=TOL_LIGHT)


def check_recompute(D, focus=("D080", "D082", "D181", "D183", "D284", "D285", "D487", "D488")):
    """every published value and every stored producer value recomputed from the stored series"""
    worst = {"published": 0.0, "producer_route_A": 0.0, "producer_route_B": 0.0}
    per_order = {}
    fails = []
    for n, g in D.values["graphs"].items():
        T = D.table[n]
        for blk, b in g["blocks"].items():
            ev, sc = blk.split("|")
            for m in ("raw", "exp"):
                pub = published(g, blk, m)
                ref = smax(pub)
                rc = recompute(D, n, ev, sc, b["central_route"], sorted(pub))[m]
                d = rel(rc, pub, ref)
                worst["published"] = max(worst["published"], d)
                if d > TOL_RECOMPUTE:
                    fails.append([n, blk, m, g3(d)])
                for route in ("A", "B"):
                    if route not in T["blocks"][blk][m]:
                        continue
                    if route == "B" and "spine" in composition(D, n):
                        continue
                    pt = cser(T["blocks"][blk][m][route])
                    rr = recompute(D, n, ev, sc, route, sorted(pt))[m]
                    dd = rel(rr, pt, smax(pt))
                    worst["producer_route_" + route] = max(worst["producer_route_" + route], dd)
                    if dd > TOL_RECOMPUTE:
                        fails.append([n, blk, m, "producer route " + route, g3(dd)])
                    if n in focus:
                        po = per_order.setdefault(n, {})
                        for o in pt:
                            po[str(o)] = max(po.get(str(o), 0.0), abs(rr[o] - pt[o]) / smax(pt))
    per_order = {n: {o: g3(v) for o, v in sorted(po.items(), key=lambda kv: int(kv[0]))} for n, po in sorted(per_order.items())}
    return not fails, {"graphs": len(D.values["graphs"]), "max_rel": {k: g3(v) for k, v in worst.items()}, "tolerance": TOL_RECOMPUTE,
                       "failures": fails[:10], "failing_graphs": sorted({f[0] for f in fails}), "per_order_producer_table_vs_recomputed_for_graphs_outside_review_sample": per_order}


def check_leading_pole(D):
    """the published series starts at the true leading pole read from the stored coefficients; exp = exp(2 gamma_E eps) x raw"""
    rows, fails = {}, []
    worst_exp, worst_zero = 0.0, 0.0
    for n, g in D.values["graphs"].items():
        for blk, b in g["blocks"].items():
            ev, sc = blk.split("|")
            Fs, M = series_inputs(D, n, ev, sc, b["central_route"])
            lf = [lead(F) for F in Fs]
            lm = lead(M) if len(M) > 1 else (0, 0.0)
            worst_zero = max([worst_zero, lm[1]] + [x[1] for x in lf])
            tl = sum(x[0] for x in lf) + lm[0]
            raw, exp = published(g, blk, "raw"), published(g, blk, "exp")
            first = min(raw)
            ok_lead = first == tl and min(exp) == tl and abs(raw[tl]) > ZERO_REL * smax(raw)
            sh = shift(raw, 2 * EG, min(first, tl), max(raw))
            de = max(abs(sh[o] - exp.get(o, 0j)) for o in sh) / smax(exp)
            worst_exp = max(worst_exp, de)
            if not ok_lead or de > TOL_EXP:
                fails.append([n, blk, first, tl, g3(de)])
            r = rows.setdefault(n, {"lead_factors": [x[0] for x in lf], "lead_heavy": lm[0], "true_lead": tl, "first_published": first})
            if r["true_lead"] != tl or r["first_published"] != first:
                r["varies"] = True
    return not fails, {"graphs": len(rows), "blocks": 4 * len(rows), "failures": fails[:10], "failing_graphs": sorted({f[0] for f in fails}), "max_rel_exp_minus_exp2gE_raw": g3(worst_exp),
                       "tolerance_exp": TOL_EXP, "numerical_zero_threshold": ZERO_REL,
                       "largest_numerical_zero_below_a_leading_order_rel": g3(worst_zero), "per_graph": rows}


def check_words(D):
    cl = D.cl
    uv = set(cl["uv_divergent_open_top_words"])
    word = {}
    for n in D.values["graphs"]:
        objs = []
        for fid in cl["graphs"][n]["factors"]:
            f = cl["factors"][fid]
            if f["word"]:
                objs.append(f["word"])
            elif f["census_type"].startswith("closed-top Higgs triangle"):
                objs.append("T_H")
        word[n] = objs[0] if objs else "none (s-channel chain: two light factors x Born)"
        c = composition(D, n)
        if "heavy" in c:
            assert c["heavy"]["object"] in (word[n], "TH" if word[n] == "T_H" else None), (n, c, word[n])
    bad = [n for n, w in word.items() if w in uv]
    return not bad, {"graphs": len(word), "using_a_uv_divergent_word": bad, "uv_divergent_words": sorted(uv), "word_per_graph": word}


def chain_route_B(D, n, ev, sc):
    """public native light-bubble sibling x analytic ratio F_x/F_q (raw), every available sibling"""
    c = composition(D, n)
    spine = c["spine"].split("|")
    fac, tail = spine[:-1], spine[-1]
    P = D.pub["partners_results"]
    lab = ("archived" if ev == "archived" else "authors1tev") + ("|mu=mt" if sc == "mu_mt" else "|mu2=1GeV2")
    lv = P["values"][lab]["raw"]["graphs"]
    bysp = {"|".join(g["spine"]): gid for gid, g in P["graphs"].items()}
    out = {}
    for j, x in enumerate(fac):
        if x not in ("Bg", "Bgh"):
            continue
        sib = list(fac)
        sib[j] = "Bq"
        sid = bysp.get("|".join(sib + [tail]))
        if sid is None:
            continue
        nat = {o: complex(lv[sid]["2Re"][o + 4], lv[sid]["2Im"][o + 4]) for o in range(-4, 2)}
        Fx, Fq = D.fac[f"{ev}|{sc}|{x}|s"], D.fac[f"{ev}|{sc}|q|s"]
        # ratio Fx/Fq as a Taylor series (both start at eps^-1)
        a = [Fx.get(k - 1, 0j) for k in range(7)]
        b = [Fq.get(k - 1, 0j) for k in range(7)]
        r = []
        for k in range(7):
            r.append((a[k] - sum(r[i] * b[k - i] for i in range(k))) / b[0])
        ratio = dict(enumerate(r))
        out[P["graphs"][sid]["native_name_one_flavour"]] = {o: conv(nat, ratio, o) for o in range(-4, 1)}
    return out


def check_route_agreement(D):
    """the second route against the central one, within the class uncertainty (relative to the block's largest coefficient)"""
    rows, fails = {}, []
    for n, g in D.values["graphs"].items():
        c = composition(D, n)
        for blk, b in g["blocks"].items():
            ev, sc = blk.split("|")
            for m in ("raw", "exp"):
                pub = published(g, blk, m)
                orders = sorted(pub)
                ref = smax(pub)
                if "spine" in c:
                    tl = min(orders)
                    seconds = {}
                    for name, s in chain_route_B(D, n, ev, sc).items():
                        full = {o: s[o] for o in range(tl, max(orders) + 1)}
                        seconds["public sibling " + name] = full if m == "raw" else shift(full, 2 * EG, tl, max(orders))
                else:
                    other = "A" if b["central_route"] == "B" else "B"
                    obj = c["heavy"]["object"]
                    if f"{ev}|{sc}|{obj}" not in (D.MA if other == "A" else D.MB):
                        continue
                    Ms = (D.MA if other == "A" else D.MB)[f"{ev}|{sc}|{obj}"]
                    hi_needed = max(orders) - lead(D.fac[f"{ev}|{sc}|{c['light_factor']['name']}|{c['light_factor']['argument']}"])[0]
                    if max(Ms) < hi_needed:
                        continue
                    seconds = {"route " + other: recompute(D, n, ev, sc, other, orders)[m]}
                for name, s in seconds.items():
                    d = max(abs(s[o] - pub[o]) for o in orders) / ref
                    allowed = b["relative_uncertainty"]
                    note = None
                    if g["class"].startswith("X x soft box") and ev == "authors":
                        allowed, note = 2e-5, "1 TeV soft box: native route A is the less precise one (public soft-box check); B is central"
                    r = rows.setdefault(n, {})
                    key = f"{ev}|{name}"
                    r[key] = max(r.get(key, 0.0), d)
                    if d > allowed:
                        fails.append([n, blk, m, name, g3(d), allowed])
                    if note:
                        rows.setdefault("_notes", {})["authors soft box"] = note
    notes = rows.pop("_notes", {})
    worst = {}
    for n, r in rows.items():
        cls = D.values["graphs"][n]["class"]
        for k, v in r.items():
            ev = k.split("|")[0]
            worst.setdefault(f"{cls}|{ev}", 0.0)
            worst[f"{cls}|{ev}"] = max(worst[f"{cls}|{ev}"], v)
    return not fails, {"max_rel_second_route_minus_central_by_class_and_event": {k: g3(v) for k, v in sorted(worst.items())},
                       "failures": fails[:10], "notes": notes}


def check_poles_vs_collier(D):
    """X x word graphs, mu = m_t, raw: pole orders that need the word only through eps^0, against factor x public COLLIER word"""
    col = D.pub["external_controls"]["collier-qq.json"]
    worst = {}
    for n, g in D.values["graphs"].items():
        c = composition(D, n)
        if "heavy" not in c or c["heavy"]["object"] == "TH":
            continue
        for ev in EVS:
            blk = f"{ev}|mu_mt"
            pub = published(g, blk, "raw")
            F = D.fac[f"{ev}|mu_mt|{c['light_factor']['name']}|{c['light_factor']['argument']}"]
            cw = col["archived" if ev == "archived" else "authors1tev"]["per_word"][c["heavy"]["object"]]
            M = {-2: 0j, -1: complex(*cw["-1"]["collier"]), 0: complex(*cw["0"]["collier"])}
            lf = lead(F)[0]
            poles = [o for o in sorted(pub) if o < 0 and o - lf <= 0]
            pred = {o: 2 * conv(F, M, o) for o in poles}
            ref = max(abs(pub[o]) for o in sorted(pub) if o < 0)
            d = max(abs(pred[o] - pub[o]) for o in poles) / ref
            k = f"{g['class']}|{ev}"
            worst[k] = max(worst.get(k, 0.0), d)
    ok = all(v < 1e-6 for v in worst.values())
    return ok, {"max_rel_to_largest_pole": {k: g3(v) for k, v in sorted(worst.items())}, "tolerance": 1e-6,
                "note": "COLLIER eps^-1 and eps^0 of the word (public external-controls.json.gz, mu = m_t)"}


def check_internal_precision(D):
    """eps-circle resolution and T_H orientation checks (route B inputs)"""
    out = {}
    for ev in EVS:
        for sc in SCALES:
            a, b = D.MB[f"{ev}|{sc}|TH"], D.MBN[f"{ev}|{sc}|TH"]
            o = D.MBN[f"{ev}|{sc}|TH_other_orientation"]
            ref = max(abs(a[k]) for k in (0, 1, 2))
            out[f"{ev}|{sc}|T_H N720 vs N480"] = g3(max(abs(a[k] - b[k]) for k in (0, 1, 2)) / ref)
            out[f"{ev}|{sc}|T_H orientation A vs B"] = g3(max(abs(a[k] - o[k]) for k in (0, 1, 2)) / ref)
            c2, c1 = D.MBN[f"{ev}|{sc}|tn~H~ntb_circle_N200"], D.MBN[f"{ev}|{sc}|tn~H~ntb_circle_N140"]
            ref = max(abs(c2[k]) for k in (0, 1, 2))
            out[f"{ev}|{sc}|box eps^2 N200 vs N140"] = g3(abs(c2[2] - c1[2]) / ref)
            ma = D.MA[f"{ev}|{sc}|TH"]
            out[f"{ev}|{sc}|T_H route A vs B"] = g3(max(abs(a[k] - ma[k]) for k in (0, 1, 2)) / max(abs(ma[k]) for k in (0, 1, 2)))
    ok = all(v < 1e-5 for v in out.values())
    return ok, out


def check_scope(D):
    cl = D.cl["graphs"]
    from collections import Counter
    st = Counter(g["release_status"] for g in cl.values())
    cls = Counter(g["class"] for n, g in cl.items() if g["release_status"] == "released")
    vals = D.values["graphs"]
    released = sorted(n for n, g in cl.items() if g["release_status"] == "released")
    poles = sorted(n for n, g in cl.items() if g["release_status"].startswith("poles only"))
    ok = len(cl) == 106 and st["released"] == 38 and len(poles) == 2 and st["not reached"] == 34
    ok &= sum(v for k, v in st.items() if k.startswith("waiting")) == 32
    ok &= sorted(vals) == sorted(released + poles) and sorted(D.table) == sorted(released + poles)
    ok &= dict(cls) == {"chains": 16, "T_H x light": 12, "X x finite non-Abelian box": 4, "X x soft box": 6}
    # no eps^0 of D462/D463 anywhere
    e0 = []
    for n in poles:
        for blk, b in vals[n]["blocks"].items():
            for m in ("raw", "exp"):
                if max(b[m]["orders"]) >= 0:
                    e0.append([n, blk, m])
                for route, s in D.table[n]["blocks"][blk][m].items():
                    if isinstance(s, dict) and any(k.lstrip("-").isdigit() and int(k) >= 0 for k in s):
                        e0.append([n, blk, m, route])
    soft_max_order = max(max(s) for k, s in list(D.MA.items()) + list(D.MB.items()) if k.split("|")[2] in D.cl["soft_box_words"])
    ok &= not e0 and soft_max_order <= 1
    for n in released:
        ok &= max(vals[n]["orders"]) == 0
    withheld = [n for n, g in cl.items() if g["release_status"] not in ("released",) and not g["release_status"].startswith("poles")]
    blob = json.dumps(D.values) + json.dumps(D.table)
    leaked = [n for n in withheld if f'"{n}"' in blob]
    ok &= not leaked
    return ok, {"status_counts": dict(sorted(st.items())), "released_by_class": dict(sorted(cls.items())),
                "eps0_of_poles_only_graphs_present": e0, "soft_box_word_series_highest_order": soft_max_order,
                "withheld_or_not_reached_ids_present_in_value_files": leaked}


README_STATEMENTS = [
    "38 graphs", "D462", "D463", "poles only", "not complete", "32 graphs", "36 graphs", "34", "not reached",
    "ε⁻¹ has two routes", "μ² numerator is supplied explicitly", "automatic R2", "FDH",
    "route B", "COLLIER", "1.8e-5", "gauge dependent", "no sum over graphs",
    "Claude Opus 5.5, fresh context, separate account, single-model review acting as release gate",
    "2-4e-12", "9e-12", "D241", "shares public native data", "no library was run",
]


def check_readme(D):
    t = (HERE / "README.md").read_text() + (HERE / "review" / "RECORD.md").read_text()
    missing = [s for s in README_STATEMENTS if s not in t]
    names = [n for n, g in D.cl["graphs"].items() if g["release_status"] != "released" and n not in t]
    names += [n for n in D.values["graphs"] if n not in t]
    return not missing and not names, {"statements_missing": missing, "names_missing": names}


CHECKS = [("pins", check_pins), ("events", check_events), ("factor_series", check_factor_series),
          ("heavy_series_public_inputs", check_public_heavy), ("recompute", check_recompute),
          ("leading_pole_and_exp", check_leading_pole), ("words", check_words),
          ("route_agreement", check_route_agreement), ("poles_vs_collier", check_poles_vs_collier),
          ("internal_precision", check_internal_precision), ("scope", check_scope), ("readme", check_readme)]


# ---------------------------------------------------------------- mutation tests
def mut_dropped_leading_pole(D):
    """the defect of R1: series reported from one order above the true leading pole, exp shifted from there"""
    for g in D.values["graphs"].values():
        for b in g["blocks"].values():
            raw = b["raw"]
            for k in ("orders", "2Re", "2Im"):
                raw[k] = raw[k][1:]
            r = {o: complex(x, y) for o, x, y in zip(raw["orders"], raw["2Re"], raw["2Im"])}
            e = shift(r, 2 * EG, min(r), max(r))
            b["exp"] = dict(b["exp"], orders=raw["orders"], **{"2Re": [e[o].real for o in raw["orders"]], "2Im": [e[o].imag for o in raw["orders"]]})
    return "leading_pole_and_exp", lambda d: len(d["failing_graphs"]) == len(D.values["graphs"])


def mut_exp_wrong(D):
    """exp measure taken as exp(gamma_E eps) x raw instead of exp(2 gamma_E eps) x raw"""
    for g in D.values["graphs"].values():
        for b in g["blocks"].values():
            r = {o: complex(x, y) for o, x, y in zip(b["raw"]["orders"], b["raw"]["2Re"], b["raw"]["2Im"])}
            e = shift(r, EG, min(r), max(r))
            b["exp"]["2Re"] = [e[o].real for o in b["raw"]["orders"]]
            b["exp"]["2Im"] = [e[o].imag for o in b["raw"]["orders"]]
    return "leading_pole_and_exp", lambda d: d["max_rel_exp_minus_exp2gE_raw"] > 1e-3


def mut_colour_sign(D):
    """colour sign flipped in every heavy-side series and Born overlap"""
    for M in (D.MA, D.MB):
        for k in M:
            M[k] = {o: -v for o, v in M[k].items()}
    for e in D.events.values():
        e["born_overlap"] = {k: [-v[0], -v[1]] for k, v in e["born_overlap"].items()}
    return "recompute", lambda d: d["max_rel"]["published"] > 1.9


def mut_factor_finite_part(D):
    """finite part (eps^0) of every stored factor series changed by 1e-6 relative"""
    for k in D.fac:
        D.fac[k][0] *= 1 + 1e-6
    return "factor_series", lambda d: d["max_rel_stored_minus_stdlib_closed_form"] > 1e-8


def mut_swapped_soft_boxes(D):
    """the two soft-box words exchanged"""
    a, b = D.cl["soft_box_words"]
    for M in (D.MA, D.MB):
        for ev in EVS:
            for sc in SCALES:
                ka, kb = f"{ev}|{sc}|{a}", f"{ev}|{sc}|{b}"
                M[ka], M[kb] = M[kb], M[ka]
    soft = {n for n, g in D.values["graphs"].items() if g["class"].startswith("X x soft box")}
    return "recompute", lambda d: set(d["failing_graphs"]) == soft


MUTATIONS = [("dropped_leading_pole", mut_dropped_leading_pole), ("exp_not_exp_2gammaE_times_raw", mut_exp_wrong),
             ("colour_sign_flip", mut_colour_sign), ("factor_finite_part_1e-6", mut_factor_finite_part),
             ("swapped_soft_boxes", mut_swapped_soft_boxes)]


def main():
    write = "--write" in sys.argv
    res = {"schema": "qqbar-nl0-one-loop-products38/results/1", "checks": {}, "mutations": {}}
    D = Data()
    for name, fn in CHECKS:
        ok, detail = fn(D)
        res["checks"][name] = {"pass": bool(ok), "measured": detail}
        print("%-28s %s  %s" % (name, "PASS" if ok else "FAIL", json.dumps(detail)[:160]))
    fnmap = dict(CHECKS)
    for name, mfn in MUTATIONS:
        Dm = Data()
        target, failed_for_reason = mfn(Dm)
        ok, detail = fnmap[target](Dm)
        good = (not ok) and failed_for_reason(detail)
        short = {k: v for k, v in detail.items() if k in ("failing_graphs", "max_rel", "max_rel_exp_minus_exp2gE_raw", "max_rel_stored_minus_stdlib_closed_form")}
        if "failing_graphs" in short:
            short["failing_graph_count"] = len(short["failing_graphs"])
        res["mutations"][name] = {"check_that_must_fail": target, "check_failed": not ok, "failed_for_stated_reason": good,
                                  "reason": mfn.__doc__.strip(), "measured": short}
        print("mutation %-30s %s" % (name, "fails as required" if good else "DID NOT FAIL AS REQUIRED"))
    npass = sum(c["pass"] for c in res["checks"].values())
    nmut = sum(m["failed_for_stated_reason"] for m in res["mutations"].values())
    res["summary"] = {"checks": len(CHECKS), "passed": npass, "mutations": len(MUTATIONS), "failed_for_stated_reason": nmut}
    text = json.dumps(res, indent=1, sort_keys=True) + "\n"
    rp = HERE / "results.json"
    print("checks %d/%d passed; mutations %d/%d failed for the stated reason" % (npass, len(CHECKS), nmut, len(MUTATIONS)))
    all_ok = npass == len(CHECKS) and nmut == len(MUTATIONS)
    if write:
        rp.write_text(text)
        print("results.json written")
    else:
        same = rp.exists() and rp.read_text() == text
        print("results.json regenerated identically (sha256 %s)" % hashlib.sha256(text.encode()).hexdigest() if same else "results.json DIFFERS from the regenerated output")
        all_ok &= same
    print("VERIFY:", "PASS" if all_ok else "FAIL")
    sys.exit(0 if all_ok else 1)


if __name__ == "__main__":
    main()
