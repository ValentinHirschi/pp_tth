"""Verifier of the q qbar n_l^0 one-loop-product package uv32 (32 graphs: a light factor x a UV-divergent open-top word).

Standard library only, no network.  Run from the package directory of a checkout or of a `git archive`:

    python3 -B verify.py            # checks, mutation tests, then compares results.json
    python3 -B verify.py --write    # (maintainer) rewrite results.json

It recomputes every published value and every stored producer value (both routes) from the stored factor and word
series, reads the leading order from the stored coefficients, checks exp = exp(2 gamma_E eps) x raw over the full
series, compares route B and the reviewers' values under the stated uncertainties, re-derives the factor series from
their closed forms, ties the route-A words to the public light-bubble graphs and COLLIER, shows what was wrong in the
superseded first table, runs the leading-order check on the 16 chain graphs of the sibling package, and runs five
mutation tests that must fail for their stated reason.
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
P38 = "benchmarks/qqbar-nl0-one-loop-products38"
EG = 0.57721566490153286060651209008240243
CF, CA, TF = 4.0 / 3.0, 3.0, 0.5
EVS = ("archived", "authors")
SCALES = ("mu_mt", "mu2_1")
MEAS = ("raw", "exp")
REL_U = 1e-9                # release uncertainty, relative to the block's largest published coefficient
ZERO_REL = 1e-11            # a stored coefficient below this fraction of its series' largest is a numerical zero
TOL_RECOMPUTE = 1e-12       # recomputed vs published / producer, relative to the block's largest coefficient
TOL_EXP = 1e-12             # exp vs exp(2 gamma_E eps) x raw over the full series
TOL_FACTOR = 1e-13          # stored factor series vs the stdlib closed-form expansion
TOL_LIGHT = 1e-12           # 2 x Pi_q x M (route A word) vs the public light-bubble graph
TOL_COLLIER = 1e-9          # poles that need the word only through eps^0 vs factor x COLLIER word
TOL_REVIEW_FLOOR = 1e-8     # the correction reviewer's frozen criterion C1: max(1e-8, 10 x err_k / block max)
THN = "tH-n~ntb"            # the word whose independent check is limited by the reviewer's engine


def jload(p):
    b = Path(p).read_bytes()
    return json.loads(gzip.decompress(b) if str(p).endswith(".gz") else b)


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def cser(d):
    return {int(k): complex(*v) for k, v in d.items() if k.lstrip("-").isdigit()}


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


# ---------------------------------------------------------------- closed-form factor series (stdlib), as in the 38 package
def zeta(k):
    if k == 2:
        return math.pi ** 2 / 6
    N = 1000
    return sum(n ** -k for n in range(1, N)) + N ** (1 - k) / (k - 1) + 0.5 * N ** -k + k * N ** (-k - 1) / 12


def ps_exp(a, n):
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
    base = ps_mul(ps_exp(lr, n), ms, n)
    geo = lambda r, c: [c * r ** k for k in range(n)]
    eB0 = ps_mul(base, geo(2, 1), n)
    e2C = base

    def lin(c0, c1):
        return [c0, c1] + [0] * (n - 2)

    def laur(t, p):
        return {k - p: t[k] for k in range(n) if lo <= k - p <= hi}
    third = geo(2 / 3, 1 / 3)
    out = {"q": laur(ps_mul(ps_mul(lin(-TF * 4, TF * 4), third, n), eB0, n), 1),
           "Bg": laur(ps_mul(ps_mul(lin(CA * 19 / 4, -CA * 3), third, n), eB0, n), 1),
           "Bgh": laur(ps_mul(ps_mul(lin(CA / 4, 0), third, n), eB0, n), 1),
           "Vq1-NA": laur([-(CA / 2) * c for c in eB0], 1)}
    eps2B0 = [0j] + eB0[:-1]
    va = [(CF - CA / 2) * (-2 * e2C[k] - (3 * eps2B0[k] + 2 * (eps2B0[k - 1] if k else 0))) for k in range(n)]
    out["Vq1-A"] = laur(va, 2)
    for k in out:
        out[k] = {o: out[k].get(o, 0j) for o in range(lo, hi + 1)}
    return out


# ---------------------------------------------------------------- inputs
PUBLIC = {
    "top_current_results": "benchmarks/qqbar-bridge-top-current/results.json",
    "external_controls": "benchmarks/qqbar-bridge-top-current/fixtures/external-controls.json.gz",
    "archived_point": "benchmarks/two-loop-complete-mixed-gg.json",
    "authors_point": "benchmarks/qqbar-bridge-top-current/fixtures/authors-point.json",
    "cl38": P38 + "/fixtures/classification.json",
    "values38": P38 + "/fixtures/values.json.gz",
    "table38": P38 + "/fixtures/producer-table.json.gz",
}


class Data:
    def __init__(self):
        f = HERE / "fixtures"
        self.pins = jload(f / "pins.json")
        self.events = jload(f / "events.json")["events"]
        self.fac = {k: cser(v) for k, v in jload(f / "factor-series.json")["series"].items()}
        w = jload(f / "word-series.json")
        self.word_doc = w
        self.MA = {k: cser(v) for k, v in w["route_A"].items()}
        self.MB = {k: cser(v) for k, v in w["route_B"].items()}
        self.MB480 = {k: cser(v) for k, v in w["route_B_N480"].items()}
        self.values = jload(f / "values.json.gz")
        self.table = jload(f / "producer-table.json.gz")["graphs"]
        self.stage1 = jload(f / "stage1-superseded.json.gz")["graphs"]
        self.rev = jload(f / "review-values.json.gz")
        self.cl = jload(f / "classification.json")
        self.pub = {k: jload(REPO / p) for k, p in PUBLIC.items()}
        self.review2 = jload(HERE / "review" / "fix32-independent-review.json")


def published(g, blk, m):
    b = g["blocks"][blk][m]
    return {o: complex(re, im) for o, re, im in zip(b["orders"], b["2Re"], b["2Im"])}


def inputs(D, n, ev, sc, route):
    c = D.values["graphs"][n]["composition"]
    F = D.fac[f"{ev}|{sc}|{c['light_factor']['name']}|{c['light_factor']['argument']}"]
    M = (D.MA if route == "A" else D.MB)[f"{ev}|{sc}|{c['word']['object']}"]
    return F, M


def recompute(D, n, ev, sc, route, orders):
    F, M = inputs(D, n, ev, sc, route)
    true_lead = lead(F)[0] + lead(M)[0]
    lo = min(min(orders), true_lead)
    raw = {o: 2 * conv(F, M, o) for o in range(lo, max(orders) + 1)}
    exp = shift({o: v for o, v in raw.items() if o >= true_lead}, 2 * EG, true_lead, max(orders))
    return {"raw": {o: raw[o] for o in orders}, "exp": {o: exp.get(o, 0j) for o in orders}}


def rel(a, b, ref):
    return max(abs(a[o] - b[o]) for o in a) / ref


# ---------------------------------------------------------------- checks
def check_pins(D):
    bad = []
    groups = {"fixtures": HERE / "fixtures", "public": REPO, "code": HERE, "review": HERE}
    n = 0
    for grp, base in groups.items():
        for name, h in D.pins[grp].items():
            n += 1
            if sha(base / name) != h:
                bad.append(name)
    same = {f: sha(HERE / "fixtures" / f) == sha(REPO / P38 / "fixtures" / f) for f in ("events.json", "factor-series.json")}
    return not bad and all(same.values()), {"files": n, "mismatches": bad, "byte_identical_to_the_38_package": same}


def check_events(D):
    arch = next(x for x in D.pub["archived_point"]["points"] if x["point"] == "archived")
    pts = {"archived": arch, "authors": D.pub["authors_point"]}
    ok, worst = True, 0.0
    mink = lambda a, b: (a[0] + b[0]) ** 2 - sum((a[i] + b[i]) ** 2 for i in (1, 2, 3))
    for ev, e in D.events.items():
        p = e["momenta_GeV"]
        ok &= p == pts[ev]["momenta_GeV"] and e["mt_GeV"] == pts[ev]["mt_GeV"] and e["mh_GeV"] == pts[ev]["mh_GeV"]
        worst = max(worst, abs(mink(p[0], p[1]) - e["s_GeV2"]) / e["s_GeV2"])
    return ok and worst < 1e-12, {"momenta_mt_mh_equal_public_points": ok, "max_rel_s_from_momenta": g3(worst),
                                  "mt_GeV": {ev: D.events[ev]["mt_GeV"] for ev in EVS}}


def check_factor_series(D):
    worst = 0.0
    used = sorted({c["light_factor"]["name"] for c in (g["composition"] for g in D.values["graphs"].values())})
    for ev, e in D.events.items():
        for sc in SCALES:
            mu2 = e["mt_GeV"] ** 2 if sc == "mu_mt" else 1.0
            ref = factor_series(e["s_GeV2"], mu2)
            for k in used + ["q"]:
                st = D.fac[f"{ev}|{sc}|{k}|s"]
                worst = max(worst, max(abs(st[o] - ref[k][o]) for o in ref[k]) / smax(ref[k]))
    return worst <= TOL_FACTOR, {"factors": used + ["q"], "argument": "s", "max_rel_stored_minus_stdlib_closed_form": g3(worst),
                                 "tolerance": TOL_FACTOR, "orders": "eps^-2 .. eps^5"}


def check_words_public(D):
    """route A words: 2 x Pi_q x M equals the public light-bubble graph (qqbar-bridge-top-current) through eps^0"""
    tc = D.pub["top_current_results"]["events"]
    worst, per = 0.0, {}
    for ev in EVS:
        for sc in SCALES:
            Fq = D.fac[f"{ev}|{sc}|q|s"]
            for w, lg in D.word_doc["light_graph_of_word"].items():
                pubg = tc[ev][sc]["graphs"][lg["id"]]
                assert pubg["name"] == lg["name"] and pubg["top_word"] == w
                p = {o: complex(*pubg["raw"][o + 4]) for o in range(-4, 1)}
                M = D.MA[f"{ev}|{sc}|{w}"]
                v = {o: 2 * conv(Fq, M, o) for o in range(-4, 1)}
                d = max(abs(v[o] - p[o]) for o in p) / smax(p)
                worst = max(worst, d)
                per[w] = max(per.get(w, 0.0), d)
    return worst <= TOL_LIGHT, {"max_rel_2_Piq_M_minus_public_light_graph": g3(worst), "tolerance": TOL_LIGHT,
                                "per_word": {w: g3(v) for w, v in sorted(per.items())},
                                "public_graph_of_word": {w: lg["name"] for w, lg in sorted(D.word_doc["light_graph_of_word"].items())}}


def check_recompute(D):
    """every published value and every stored producer value (routes A and B) recomputed from the stored series"""
    worst = {"published": 0.0, "producer_route_A": 0.0, "producer_route_B": 0.0}
    per_order = {"A": {}, "B": {}}
    fails = []
    for n, g in D.values["graphs"].items():
        T = D.table[n]
        for blk in g["blocks"]:
            ev, sc = blk.split("|")
            for m in MEAS:
                pub = published(g, blk, m)
                rc = recompute(D, n, ev, sc, "A", sorted(pub))[m]
                d = rel(rc, pub, smax(pub))
                worst["published"] = max(worst["published"], d)
                if d > TOL_RECOMPUTE:
                    fails.append([n, blk, m, "published", g3(d)])
                for route in ("A", "B"):
                    pt = cser(T["values"][blk][m][route])
                    rr = recompute(D, n, ev, sc, route, sorted(pt))[m]
                    ref = smax(pt)
                    dd = rel(rr, pt, ref)
                    worst["producer_route_" + route] = max(worst["producer_route_" + route], dd)
                    if dd > TOL_RECOMPUTE:
                        fails.append([n, blk, m, "producer route " + route, g3(dd)])
                    for o in pt:
                        k = "eps^%d" % o
                        per_order[route][k] = max(per_order[route].get(k, 0.0), abs(rr[o] - pt[o]) / ref)
    po = {r: {k: g3(v) for k, v in sorted(d.items(), key=lambda kv: int(kv[0][4:]))} for r, d in per_order.items()}
    return not fails, {"graphs": len(D.values["graphs"]), "blocks": 8 * len(D.values["graphs"]), "max_rel": {k: g3(v) for k, v in worst.items()},
                       "tolerance": TOL_RECOMPUTE, "failures": fails[:10], "failing_graphs": sorted({f[0] for f in fails}),
                       "max_rel_by_order_producer_table_vs_recomputed": po}


def check_leading_pole(D):
    """the published series starts at the true leading pole read from the stored coefficients; exp = exp(2 gamma_E eps) x raw"""
    rows, fails = {}, []
    worst_exp, worst_zero, worst_exp_B = 0.0, 0.0, 0.0
    for n, g in D.values["graphs"].items():
        for blk in g["blocks"]:
            ev, sc = blk.split("|")
            leads = {}
            for route in ("A", "B"):
                F, M = inputs(D, n, ev, sc, route)
                lf, lm = lead(F), lead(M)
                worst_zero = max(worst_zero, lf[1], lm[1])
                leads[route] = (lf[0], lm[0])
            tl = sum(leads["A"])
            raw, exp = published(g, blk, "raw"), published(g, blk, "exp")
            first = min(raw)
            ok_lead = leads["A"] == leads["B"] and first == tl and min(exp) == tl and abs(raw[tl]) > ZERO_REL * smax(raw)
            sh = shift(raw, 2 * EG, min(first, tl), max(raw))
            de = max(abs(sh[o] - exp.get(o, 0j)) for o in sh) / smax(exp)
            worst_exp = max(worst_exp, de)
            T = D.table[n]["values"][blk]
            rB, eB = cser(T["raw"]["B"]), cser(T["exp"]["B"])
            shB = shift(rB, 2 * EG, min(rB), max(rB))
            deB = max(abs(shB[o] - eB.get(o, 0j)) for o in shB) / smax(eB)
            worst_exp_B = max(worst_exp_B, deB)
            ok_lead &= min(rB) == tl
            if not ok_lead or de > TOL_EXP or deB > TOL_EXP:
                fails.append([n, blk, first, tl, g3(de), g3(deB)])
            r = rows.setdefault(n, {"lead_factor": leads["A"][0], "lead_word": leads["A"][1], "true_lead": tl, "first_published": first})
            if r["true_lead"] != tl or r["first_published"] != first:
                r["varies"] = True
    by = {}
    for n, r in rows.items():
        X = D.values["graphs"][n]["composition"]["light_factor"]["name"]
        by.setdefault(X, set()).add((r["lead_factor"], r["lead_word"], r["true_lead"]))
    by = {X: sorted(list(v)) for X, v in sorted(by.items())}
    return not fails, {"graphs": len(rows), "blocks": 4 * len(rows), "failures": fails[:10], "failing_graphs": sorted({f[0] for f in fails}),
                       "leads_by_factor_class_(factor,word,graph)": by,
                       "max_rel_exp_minus_exp2gE_raw": g3(worst_exp), "max_rel_exp_minus_exp2gE_raw_producer_route_B": g3(worst_exp_B),
                       "tolerance_exp": TOL_EXP, "numerical_zero_threshold": ZERO_REL,
                       "largest_numerical_zero_below_a_leading_order_rel": g3(worst_zero)}


def check_words(D):
    """light factor and word of each graph: the package's classification, the sibling package's classification and the producer table agree"""
    cl, cl38 = D.cl, D.pub["cl38"]
    uv = cl["uv_divergent_open_top_words"]
    mirror = cl["mirror_word"]
    bad = []
    for n, g in D.values["graphs"].items():
        c = g["composition"]
        X, w = c["light_factor"]["name"], c["word"]["object"]
        r38 = cl38["graphs"][n]
        words38 = [cl38["factors"][f]["word"] for f in r38["factors"] if cl38["factors"][f]["word"]]
        prod = D.table[n]["factors"]
        if not (words38 == [w] and set(r38["factors"]) == {c["light_factor"]["id"], c["word"]["id"]}
                and prod["light"][1:] == [X, "s"] and prod["heavy"][1] == w and cl["graphs"][n]["word"]["object"] == w
                and r38["id"] == g["id"] and w in uv):
            bad.append(n)
    from collections import Counter
    grid = Counter((g["composition"]["light_factor"]["name"], g["composition"]["word"]["object"]) for g in D.values["graphs"].values())
    complete = len(grid) == 32 and set(grid.values()) == {1} and {w for _, w in grid} == set(uv)
    inv = all(mirror[mirror[w]] == w and mirror[w] != w for w in uv) and set(mirror) == set(uv)
    return not bad and complete and inv, {"graphs": len(D.values["graphs"]), "mismatches": bad,
                                          "every_factor_x_word_once": complete, "mirror_map_is_an_involution_on_the_8_words": inv,
                                          "uv_divergent_words": uv}


def check_route_agreement(D):
    """route B (stored producer values and recomputed from the stored eps-circle words) against central route A, <= 1e-9 of the block maximum"""
    worst, fails, where = {}, [], {}
    for n, g in D.values["graphs"].items():
        X = g["composition"]["light_factor"]["name"]
        for blk in g["blocks"]:
            ev, sc = blk.split("|")
            for m in MEAS:
                pub = published(g, blk, m)
                orders = sorted(pub)
                ref = smax(pub)
                stored = cser(D.table[n]["values"][blk][m]["B"])
                rec = recompute(D, n, ev, sc, "B", orders)[m]
                for name, s in (("stored", stored), ("recomputed", rec)):
                    d = max(abs(s[o] - pub[o]) for o in orders) / ref
                    k = f"{X}|{name}"
                    if d > worst.get(k, -1):
                        worst[k] = d
                        where[k] = f"{n} {blk} {m}"
                    if d > g["blocks"][blk]["relative_uncertainty"]:
                        fails.append([n, blk, m, name, g3(d)])
    overall = max(worst.values())
    return not fails, {"max_rel_B_minus_A_by_factor_class": {k: g3(v) for k, v in sorted(worst.items())},
                       "worst": {"rel": g3(overall), "at": where[max(worst, key=worst.get)]},
                       "allowed": REL_U, "failures": fails[:10]}


def check_reviewer_values(D):
    """the correction reviewer's own values (all 32) and the first reviewer's blind predictions (5) against the published values"""
    fr = D.rev["fix32_reviewer"]["graphs"]
    w28, w4, w4_thr, lead_bad, fails = 0.0, {}, 0.0, [], []
    for n, g in D.values["graphs"].items():
        word = g["composition"]["word"]["object"]
        R = fr[n]
        for blk in g["blocks"]:
            for m in MEAS:
                pub = published(g, blk, m)
                ref = smax(pub)
                mine = cser(R["blocks"][f"{blk}|{m}"])
                err = {int(k): v for k, v in R["err"][f"{blk}|{m}"].items()}
                if R["lead"][f"{blk}|{m}"] != min(pub) or sorted(mine) != sorted(pub):
                    lead_bad.append([n, blk, m])
                for o in pub:
                    r = abs(mine[o] - pub[o]) / ref
                    if word == THN:
                        thr = max(TOL_REVIEW_FLOOR, 10 * err[o] / ref)
                        w4[n] = max(w4.get(n, 0.0), r)
                        w4_thr = max(w4_thr, r / thr)
                        if r > thr:
                            fails.append([n, blk, m, o, g3(r), g3(thr)])
                    else:
                        w28 = max(w28, r)
                        if r > REL_U:
                            fails.append([n, blk, m, o, g3(r), REL_U])
    # first reviewer, blind (predict1: public-word route; predict2: own words)
    first, nfirst = {}, 0
    for src in ("predict1", "predict2"):
        for n, blocks in D.rev["stage1_reviewer"][src].items():
            g = D.values["graphs"][n]
            for key, s in blocks.items():
                if key.count("|") != 2:
                    continue
                ev, sc, m = key.split("|")
                pub = published(g, f"{ev}|{sc}", m)
                pr = cser(s)
                common = [o for o in pr if o in pub]
                if min(pr) != min(pub):
                    lead_bad.append([n, key, src])
                d = max(abs(pr[o] - pub[o]) for o in common) / smax(pub)
                nfirst += 1
                first[f"{src}|{n}"] = max(first.get(f"{src}|{n}", 0.0), d)
                if d > REL_U:
                    fails.append([n, key, src, g3(d)])
    ok = not fails and not lead_bad
    return ok, {"fix32_reviewer_28_graphs_with_the_7_other_words_max_rel": g3(w28), "allowed_28": REL_U,
                "fix32_reviewer_tH-n~ntb_graphs_max_rel": {k: g3(v) for k, v in sorted(w4.items())},
                "fix32_reviewer_tH-n~ntb_graphs_worst_ratio_to_frozen_criterion": g3(w4_thr),
                "frozen_criterion_tH-n~ntb": "max(1e-8, 10 x reviewer err_k / block max) (the reviewer's C1); their 1e-9 rests on the producer's two routes",
                "first_reviewer_blind_blocks": nfirst, "first_reviewer_blind_max_rel": {k: g3(v) for k, v in sorted(first.items())},
                "allowed_first_reviewer": REL_U, "reviewer_lead_differs": lead_bad, "failures": fails[:10]}


def check_poles_vs_collier(D):
    """pole orders that need the word only through eps^0, against factor x the public COLLIER word (mu = m_t, raw)"""
    col = D.pub["external_controls"]["collier-qq.json"]
    worst = {}
    for n, g in D.values["graphs"].items():
        c = g["composition"]
        for ev in EVS:
            pub = published(g, f"{ev}|mu_mt", "raw")
            F = D.fac[f"{ev}|mu_mt|{c['light_factor']['name']}|s"]
            cw = col["archived" if ev == "archived" else "authors1tev"]["per_word"][c["word"]["object"]]
            M = {-2: 0j, -1: complex(*cw["-1"]["collier"]), 0: complex(*cw["0"]["collier"])}
            lf = lead(F)[0]
            poles = [o for o in sorted(pub) if o - lf <= 0]
            d = max(abs(2 * conv(F, M, o) - pub[o]) for o in poles) / max(abs(pub[o]) for o in poles)
            k = f"{c['light_factor']['name']}|{ev}|eps^{poles[0]}..eps^{poles[-1]}"
            worst[k] = max(worst.get(k, 0.0), d)
    ok = all(v <= TOL_COLLIER for v in worst.values())
    return ok, {"max_rel_to_largest_of_those_poles": {k: g3(v) for k, v in sorted(worst.items())}, "tolerance": TOL_COLLIER,
                "note": "COLLIER eps^-1 and eps^0 of the word (public external-controls.json.gz, mu = m_t)"}


def check_internal_precision(D):
    """words, orders eps^-1 .. eps^2, relative to the word's largest |coefficient| there: native (route A) against the
    eps circle at N = 720 (route B), and the eps circle N = 720 against N = 480; at graph level, route B with N = 480"""
    AB, NN = {}, {}
    for k, a in D.MB.items():
        A, b = D.MA[k], D.MB480[k]
        ref = max(abs(a[o]) for o in (-1, 0, 1, 2))
        for o in (-1, 0, 1, 2):
            AB["eps^%d" % o] = max(AB.get("eps^%d" % o, 0.0), abs(A[o] - a[o]) / ref)
            NN["eps^%d" % o] = max(NN.get("eps^%d" % o, 0.0), abs(b[o] - a[o]) / ref)
    worst_g = 0.0
    for n, g in D.values["graphs"].items():
        c = g["composition"]
        for blk in g["blocks"]:
            ev, sc = blk.split("|")
            F = D.fac[f"{ev}|{sc}|{c['light_factor']['name']}|s"]
            for m in MEAS:
                pub = published(g, blk, m)
                tl = min(pub)
                for_ = {o: 2 * conv(F, D.MB480[f"{ev}|{sc}|{c['word']['object']}"], o) for o in range(tl, 1)}
                s = for_ if m == "raw" else shift(for_, 2 * EG, tl, 0)
                worst_g = max(worst_g, max(abs(s[o] - pub[o]) for o in pub) / smax(pub))
    ok = max(AB.values()) <= REL_U and max(NN.values()) <= 1e-8 and worst_g <= REL_U
    return ok, {"word_native_minus_eps_circle_N720_max_rel_by_order": {k: g3(v) for k, v in AB.items()}, "allowed_native_vs_N720": REL_U,
                "word_eps_circle_N720_minus_N480_max_rel_by_order": {k: g3(v) for k, v in NN.items()}, "allowed_N720_vs_N480": 1e-8,
                "graphs_route_B_at_N480_minus_central_max_rel": g3(worst_g), "allowed_graphs": REL_U,
                "note": "N720 is closer to native than N480 is to N720: the circle converges onto route A"}


def check_history(D):
    """the superseded first table: one order short, raw bitwise unchanged at its orders, exp = shift of the truncated raw"""
    short, raw_diff, raw_bitwise, trunc_shift, exp_err, bad, exp_blk = [], 0.0, True, 0.0, 0.0, [], (0.0, None)
    for n, g in D.values["graphs"].items():
        s = D.stage1[n]
        T = D.table[n]
        tl = g["orders"][0]
        if s["orders"] != [tl + 1, 0]:
            bad.append(n)
        else:
            short.append(n)
        for blk in g["blocks"]:
            for route in ("A", "B"):
                old = s["values"][blk]["raw"][route]
                new = T["values"][blk]["raw"][route]
                for o, v in old.items():
                    raw_bitwise &= v == new[o]
                    raw_diff = max(raw_diff, abs(complex(*v) - complex(*new[o])))
                full = cser(new)
                trunc = {o: v for o, v in full.items() if o > tl}
                sh = shift(trunc, 2 * EG, tl + 1, 0)
                oe = cser(s["values"][blk]["exp"][route])
                trunc_shift = max(trunc_shift, max(abs(sh[o] - oe[o]) for o in oe) / smax(oe))
                ne = cser(T["values"][blk]["exp"][route])
                exp_err = max(exp_err, max(abs(oe[o] - ne[o]) / abs(ne[o]) for o in oe))
                d = max(abs(oe[o] - ne[o]) for o in oe) / smax(ne)
                if d > exp_blk[0]:
                    exp_blk = (d, f"{n} {blk} route {route}")
    ok = not bad and raw_bitwise and trunc_shift <= TOL_EXP and exp_err > 1e-3
    return ok, {"graphs_whose_first_table_starts_one_order_above_the_true_leading_pole": len(short), "other": bad,
                "raw_at_the_first_table_orders_bitwise_unchanged_routes_A_and_B": raw_bitwise, "max_abs_raw_difference": raw_diff,
                "first_table_exp_equals_exp2gE_times_raw_without_its_leading_pole_max_rel": g3(trunc_shift),
                "worst_error_of_the_first_table_exp_values_rel_to_the_block_max": {"rel": g3(exp_blk[0]), "at": exp_blk[1]},
                "worst_error_of_the_first_table_exp_values_rel_to_the_same_order": g3(exp_err)}


def check_chains_leadcheck(D):
    """review item N3: the producer's leading-order check (leadcheck.py) has no input format for chains; the same three tests
    on the 16 chain graphs of the sibling package: (1) reported orders = lead(F1) + lead(F2) .. 0, leads read from the stored
    factor series; (2) raw A = 2 F1 F2 <B|B_k> rebuilt from the true leading pole; (3) exp A = exp(2 gamma_E eps) x full raw"""
    vals, tab = D.pub["values38"]["graphs"], D.pub["table38"]["graphs"]
    chains = sorted(n for n, g in vals.items() if g["class"] == "chains")
    fails, worst_raw, worst_exp, leads = [], 0.0, 0.0, {}
    for n in chains:
        c = vals[n]["composition"]
        keys = [x for x in c["spine"].split("|")[:-1] if x != "Vq0"]
        for ev in EVS:
            ov = complex(*D.events[ev]["born_overlap"][c["born_diagram"]])
            for sc in SCALES:
                Fs = [D.fac[f"{ev}|{sc}|{k}|s"] for k in keys]
                tl = sum(lead(F)[0] for F in Fs)
                Ft = [{o: v for o, v in F.items() if o >= lead(F)[0]} for F in Fs]
                prod = mul(Ft[0], Ft[1], tl, 0)
                G = {o: 2 * prod[o] * ov for o in range(tl, 1)}
                Ge = shift(G, 2 * EG, tl, 0)
                blk = tab[n]["blocks"][f"{ev}|{sc}"]
                rA, eA = cser(blk["raw"]["A"]), cser(blk["exp"]["A"])
                dr = max(abs(rA.get(o, 0j) - G[o]) for o in G) / smax(G)
                de = max(abs(eA.get(o, 0j) - Ge[o]) for o in Ge) / smax(Ge)
                worst_raw, worst_exp = max(worst_raw, dr), max(worst_exp, de)
                leads.setdefault(n, set()).add(tl)
                if sorted(rA) != list(range(tl, 1)) or sorted(eA) != list(range(tl, 1)) or dr > 1e-10 or de > TOL_EXP:
                    fails.append([n, ev, sc, sorted(rA)[0], tl, g3(dr), g3(de)])
    return len(chains) == 16 and not fails, {"chains": len(chains), "passed": len(chains) - len({f[0] for f in fails}), "failures": fails[:10],
                                             "leading_orders": {n: sorted(v) for n, v in sorted(leads.items())},
                                             "max_rel_raw_A_minus_rebuilt": g3(worst_raw), "max_rel_exp_A_minus_exp2gE_full_raw": g3(worst_exp),
                                             "inputs": "the 38 package's producer-table.json.gz (identical to the producer's chain table) and factor series"}


def check_route_B_orders_D462_D463(D):
    """review item N1: in the sibling package's producer table, route B of D462 and D463 is present at eps^-3, eps^-2 and
    eps^-1 in all 4 blocks and both measures (the producer's text said eps^-2 and eps^-1)"""
    tab = D.pub["table38"]["graphs"]
    rows, ok = {}, True
    for n in ("D462", "D463"):
        for blk, b in tab[n]["blocks"].items():
            for m in MEAS:
                o = sorted(int(k) for k in b[m]["B"])
                rows.setdefault(n, set()).add(tuple(o))
                ok &= o == [-3, -2, -1] and sorted(int(k) for k in b[m]["A"]) == [-3, -2, -1]
        ok &= len(tab[n]["blocks"]) == 4
    return ok, {"route_B_orders": {n: [list(x) for x in sorted(v)] for n, v in rows.items()}, "blocks_each": 4}


def check_scope(D):
    cl = D.cl["graphs"]
    ids = sorted(D.values["graphs"])
    waiting38 = sorted(n for n, g in D.pub["cl38"]["graphs"].items() if g["release_status"].startswith("waiting"))
    review = sorted(D.review2["release_now"]["graphs"])
    ok = len(ids) == 32 and ids == sorted(D.table) == sorted(cl) == sorted(D.stage1) == sorted(D.rev["fix32_reviewer"]["graphs"]) == waiting38 == review
    classes = {k: sorted(v) for k, v in D.cl["classes"].items()}
    ok &= all(len(v) == 8 for v in classes.values()) and len(classes) == 4
    full = all(sorted(g["blocks"]) == sorted(f"{e}|{s}" for e in EVS for s in SCALES) and g["orders"][1] == 0
               and all(g["blocks"][b][m]["orders"] == list(range(g["orders"][0], 1)) for b in g["blocks"] for m in MEAS)
               and all(g["blocks"][b]["central_route"] == "A" and g["blocks"][b]["relative_uncertainty"] == REL_U for b in g["blocks"])
               for g in D.values["graphs"].values())
    u_ok = all(g["blocks"][b][m]["u"] >= REL_U * smax(published(g, b, m)) for g in D.values["graphs"].values() for b in g["blocks"] for m in MEAS)
    ok &= full and u_ok
    return ok, {"graphs": len(ids), "equal_to_the_38_package_waiting_list_and_the_review_release_list": ok,
                "classes": {k: len(v) for k, v in classes.items()}, "complete_lead_to_eps0_both_events_scales_measures": full,
                "u_covers_1e-9_of_block_max": u_ok}


README_STATEMENTS = [
    "32 graphs", "dropped", "leading pole", "caught in review before anything was published", "bitwise unchanged",
    "lead(F) + lead(M)", "exp(2γ_E ε)", "13 %", "44 %", "follow-up", "benchmarks/qqbar-nl0-one-loop-products38",
    "ε⁻³ through ε⁻¹", "1.2e-6", "2.3e-5", "first-principles", "16 chain graphs",
    "one graph per factor class", "D078, D177, D159 and D489", "6 graphs without f^abc", "26", "value comparison",
    "not independent of route A", "Claude Opus 5.5, fresh context, separate account, single-model review acting as release gate",
    "gauge dependent", "no sum over graphs", "1e-9",
]


def check_readme(D):
    t = (HERE / "README.md").read_text() + (HERE / "review" / "RECORD.md").read_text()
    missing = [s for s in README_STATEMENTS if s not in t]
    names = [n for n in D.values["graphs"] if n not in t]
    return not missing and not names, {"statements_missing": missing, "names_missing": names}


CHECKS = [("pins", check_pins), ("events", check_events), ("factor_series", check_factor_series),
          ("words_vs_public_light_graphs", check_words_public), ("recompute", check_recompute),
          ("leading_pole_and_exp", check_leading_pole), ("words", check_words), ("route_agreement", check_route_agreement),
          ("reviewer_values", check_reviewer_values), ("poles_vs_collier", check_poles_vs_collier),
          ("internal_precision", check_internal_precision), ("history", check_history),
          ("chains_leadcheck", check_chains_leadcheck), ("route_B_orders_D462_D463", check_route_B_orders_D462_D463),
          ("scope", check_scope), ("readme", check_readme)]


# ---------------------------------------------------------------- mutation tests
def mut_dropped_leading_pole(D):
    """the defect of the first table: series reported from one order above the true leading pole, exp shifted from there"""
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
    """colour sign flipped in every stored word series (routes A and B)"""
    for M in (D.MA, D.MB):
        for k in M:
            M[k] = {o: -v for o, v in M[k].items()}
    return "recompute", lambda d: d["max_rel"]["published"] > 1.9 and len(d["failing_graphs"]) == len(D.values["graphs"])


def mut_factor_finite_part(D):
    """finite part (eps^0) of every stored factor series changed by 1e-6 relative"""
    for k in D.fac:
        D.fac[k][0] *= 1 + 1e-6
    return "factor_series", lambda d: d["max_rel_stored_minus_stdlib_closed_form"] > 1e-8


def mut_mirror_word(D):
    """the word tH-n~ntb swapped with its mirror word tn~n-Htb (routes A and B)"""
    a = THN
    b = D.cl["mirror_word"][a]
    for M in (D.MA, D.MB):
        for ev in EVS:
            for sc in SCALES:
                ka, kb = f"{ev}|{sc}|{a}", f"{ev}|{sc}|{b}"
                M[ka], M[kb] = M[kb], M[ka]
    hit = {n for n, g in D.values["graphs"].items() if g["composition"]["word"]["object"] in (a, b)}
    return "recompute", lambda d: set(d["failing_graphs"]) == hit and len(hit) == 8


MUTATIONS = [("dropped_leading_pole", mut_dropped_leading_pole), ("exp_not_exp_2gammaE_times_raw", mut_exp_wrong),
             ("colour_sign_flip", mut_colour_sign), ("factor_finite_part_1e-6", mut_factor_finite_part),
             ("word_swapped_with_its_mirror", mut_mirror_word)]


def main():
    write = "--write" in sys.argv
    res = {"schema": "qqbar-nl0-one-loop-products-uv32/results/1", "checks": {}, "mutations": {}}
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
