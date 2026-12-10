"""Verifier of the q qbar n_l^1 cross-line dressed-box package QQ-NL1-CROSS8 (D113, D114, D115, D116, D119, D120,
D121, D122).  GAUGE-DEPENDENT SUBSET: single Feynman-gauge graphs; no sum over graphs is a physical quantity.

Standard library only, no network.  Run from the package directory of a checkout or of a `git archive`:

    python3 -B -I verify.py            # checks, negative controls, then compares results.json byte for byte
    python3 -B -I verify.py --write    # (maintainer) rewrite results.json

What it recomputes from the fixtures: the published raw values from the producer's route-A Laurent coefficients and
the exact SU(3) colour; the colour itself from the census; the producer allowances; the transport to the three other
charts as an exact transform of the full series from the leading pole; the charge-conjugation pairs from the producer's
conjugated-event runs; the eps^-3 soft poles against the reviewers' analytic values; the release allowances (review
conditions R1-R3) from the reviewers' frozen values; the comparison with the reviewers' frozen values under the
published allowances; the eight-graph signed sum.  Negative controls corrupt the data in memory and must make a named
check fail for a stated reason.
"""
import copy
import gzip
import hashlib
import json
import math
import re
import sys
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
GE = 0.57721566490153286061
G8 = ("D113", "D114", "D115", "D116", "D119", "D120", "D121", "D122")
SIX = ("D114", "D115", "D116", "D119", "D121", "D122")
EV = ("archived500", "authors1tev")
PARTS = ("metric", "long", "total")
ORD = tuple(str(n) for n in range(-3, 2))
CHARTS = ("raw_mu2=1", "raw_mu=mt", "exp_mu2=1", "exp_mu=mt")
ZERO_M2 = ("D113", "D114", "D119", "D120")          # longitudinal eps^-2 analytically zero (type A)
PAIRS = (("D113", "D120"), ("D114", "D119"), ("D115", "D122"), ("D116", "D121"))
LABEL = "GAUGE-DEPENDENT SUBSET"
EVENT_FILES = {"archived500": "benchmarks/qqbar-bridge-partners/fixtures/archived-point.json",
               "authors1tev": "benchmarks/qqbar-bridge-partners/fixtures/authors1tev-point.json"}
INVENTORY = "benchmarks/qqbar-bridge-partners/fixtures/qqbar-native-one.json.gz"
SIX_REVIEW = "qqbar-crossline-dressed-boxes-six-independent.json"
SIX_REVIEW_SHA = "5c42fe5fb1ef99ffb6bfabf54b1672907c7123313110ad0d03284d89d409aa6b"
FAILED_PRODUCER = ("L2_D114_authors1tev", "L2_D115_authors1tev", "L2_D116_archived500", "RBL_D114_authors1tev")
CREDIT = "Claude Opus 5.5, fresh context, separate account, single-model review acting as release gate"

TOL_RECOMPUTE = 1e-14     # published raw value vs colour x route-A n80, relative to the order scale
TOL_CC = 1e-8             # X(C E) vs partner(E), route A n80, relative to the largest coefficient of the part
TOL_POLE = 1e-9           # published eps^-3 vs the reviewers' analytic soft pole, relative
TOL_POLE_PRODUCER = 1e-8  # published eps^-3 vs the producer's own pole prediction x colour, relative (producer P3)
TOL_ZERO = 1e-9           # analytically zero entries: |value| / order scale


def jload(p):
    b = Path(p).read_bytes()
    return json.loads(gzip.decompress(b) if str(p).endswith(".gz") else b)


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def r3(x):
    """round reported numbers to 3 significant digits (results.json must not depend on the last bits of libm)"""
    if isinstance(x, float):
        return float("%.3g" % x) if math.isfinite(x) else str(x)
    if isinstance(x, dict):
        return {k: r3(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [r3(v) for v in x]
    return x


def coef(j, ell):
    return (2 * ell) ** j / math.factorial(j)


class Data:
    def __init__(self):
        F = HERE / "fixtures"
        self.values = jload(F / "values.json")
        self.ptable = jload(F / "producer-table.json.gz")
        self.lau = jload(F / "route-a-laurent.json.gz")["entries"]
        self.census = jload(F / "census.json")
        self.poles = jload(F / "analytic-poles.json")["poles"]
        self.prov = jload(F / "allowance-provenance.json")["components"]
        self.excerpt = jload(F / "producer-record-excerpt.json")
        self.pins = jload(F / "pins.json")
        self.fr6 = jload(HERE / "review" / "six" / "frozen" / "six-frozen-values.json")["values"]
        self.fr2 = jload(HERE / "review" / "pair" / "frozen-predictions.json")["values"]
        self.rev6 = jload(HERE / "review" / "six" / "independent-review.json")
        self.rev2 = jload(HERE / "review" / "pair" / "independent-review.json")
        self.readme = (HERE / "README.md").read_text()
        self.record = (HERE / "review" / "RECORD.md").read_text()
        self.mt = {ev: float(jload(REPO / f)["mt_GeV"]) for ev, f in EVENT_FILES.items()}
        self.colour = {g: Fraction(self.census["colour"][g]["value"]) for g in G8}

    def ell(self, ev, ch):
        L = math.log(self.mt[ev] ** 2)
        return {"raw_mu2=1": 0.0, "raw_mu=mt": L, "exp_mu2=1": GE, "exp_mu=mt": L + GE}[ch]

    def T(self):
        return self.values["results_per_graph"]

    def L(self, g, ev, part, tag, conj=False):
        e = self.lau["%s|%s|%s|%s%s" % (g, ev, part, tag, "|C" if conj else "")]["laurent"]
        return {int(k): complex(*v) for k, v in e.items()}


def oscale(tab, ch, o):
    return max(max(abs(tab[p][ch][o][0]), abs(tab[p][ch][o][1])) for p in PARTS)


# ------------------------------------------------------------------------------------------------- checks
def chk_pins(D):
    bad = []
    n = 0
    for group in ("fixtures", "review", "producer"):
        for rel, h in D.pins[group].items():
            n += 1
            h = h if isinstance(h, str) else h["sha256"]
            if not (HERE / rel).exists() or sha(HERE / rel) != h:
                bad.append(rel)
    for rel, h in D.pins["public"]["files"].items():
        n += 1
        if not (REPO / rel).exists() or sha(REPO / rel) != h:
            bad.append(rel)
    man = {}
    for line in (HERE / "MANIFEST.sha256").read_text().splitlines():
        h, rel = line.split(None, 1)
        man[rel.strip()] = h
    files = sorted(str(p.relative_to(HERE)) for p in HERE.rglob("*") if p.is_file() and p.name != "MANIFEST.sha256"
                   and "__pycache__" not in p.parts)
    missing = [f for f in files if f not in man]
    extra = [f for f in man if f not in files]
    mism = [f for f in files if f in man and f != "results.json" and sha(HERE / f) != man[f]]
    ok = not bad and not missing and not extra and not mism
    return ok, {"pinned_files": n, "pin_mismatches": bad, "manifest_files": len(man), "manifest_missing": missing,
                "manifest_extra": extra, "manifest_mismatches": mism,
                "note": "results.json is compared byte for byte at the end instead"}


def chk_census_colour(D):
    C = D.census
    inv = jload(REPO / INVENTORY)
    ids = {r["id"] for r in inv["routes"]}
    issues = []
    N = Fraction(3)
    dd, ff, TF = (N * N - 4) * (N * N - 1) / N, N * (N * N - 1), Fraction(1, 2)
    if sha(REPO / INVENTORY) != C["inventory_sha256_gz"]:
        issues.append("inventory hash")
    gr = C["graphs"]
    if sorted(gr) != list(G8):
        issues.append("graph set")
    for g in G8:
        x = gr[g]
        if x["stable_id"] not in ids:
            issues.append("%s id not in public inventory" % g)
        light = x["light_q_to_qbar"]
        topg = [v for v in x["top_t_to_tbar"] if v != "H"]
        same_trace = list(reversed(light)) == topg
        col = TF / 16 * (dd - ff) if same_trace else TF / 16 * (dd + ff)
        if col != D.colour[g]:
            issues.append("%s colour %s != SU(3) %s" % (g, D.colour[g], col))
        if abs(float(col) - x["colour_T_F_included"]) > 1e-15:
            issues.append("%s census colour" % g)
        p = x["charge_conjugation_partner"]
        y = gr[p]
        if y["charge_conjugation_partner"] != g:
            issues.append("%s partner not symmetric" % g)
        if y["light_q_to_qbar"] != list(reversed(light)) or y["top_t_to_tbar"] != list(reversed(x["top_t_to_tbar"])):
            issues.append("%s partner is not the C image" % g)
        if D.colour[p] != D.colour[g] or y["soft_type"] != x["soft_type"]:
            issues.append("%s partner colour/soft type" % g)
        wc = {"middle": "middle", "end": "start", "start": "end"}[x["longitudinal_ward_case"]]
        if y["longitudinal_ward_case"] != wc:
            issues.append("%s partner Ward case" % g)
    pairs = sorted(tuple(sorted(p)) for p in C["charge_conjugation_pairs"])
    if pairs != sorted(PAIRS):
        issues.append("pair list")
    typec = sorted(g for g in G8 if gr[g]["soft_type"] == "C")
    if typec != ["D115", "D116", "D121", "D122"]:
        issues.append("type-C set")
    for g in SIX:
        for ev in EV:
            eta = D.poles["%s/%s" % (g, ev)]["reviewer_source"]["eta_soft"]
            if eta != (1 if gr[g]["soft_type"] == "C" else 0):
                issues.append("%s/%s reviewer soft weight vs soft type" % (g, ev))
    return not issues, {"issues": issues, "colour": {g: str(D.colour[g]) for g in G8},
                        "SU3": {"d.d": str(dd), "f.f": str(ff), "opposite_order": str(TF / 16 * (dd - ff)), "same_order": str(TF / 16 * (dd + ff))},
                        "type_C": typec, "ids_in_public_inventory": sum(gr[g]["stable_id"] in ids for g in G8)}


def chk_central_unchanged(D):
    T, P0 = D.T(), D.ptable["results_per_graph"]
    changed, lowered, n = [], [], 0
    for ev in EV:
        for g in G8:
            for p in PARTS:
                for ch in CHARTS:
                    for o in ORD:
                        a, b = T[ev][g][p][ch][o], P0[ev][g][p][ch][o]
                        n += 1
                        if a[0] != b[0] or a[1] != b[1]:
                            changed.append("%s/%s/%s/%s/%s" % (g, ev, p, ch, o))
                        if a[2] < b[2] or a[3] < b[3]:
                            lowered.append("%s/%s/%s/%s/%s" % (g, ev, p, ch, o))
    S, S0 = D.values["eight_graph_signed_sum"]["values"], D.ptable["eight_graph_signed_sum"]["values"]
    for ev in EV:
        for p in PARTS:
            for ch in CHARTS:
                for o in ORD:
                    a, b = S[ev][p][ch][o], S0[ev][p][ch][o]
                    if a[0] != b[0] or a[1] != b[1]:
                        changed.append("sum/%s/%s/%s/%s" % (ev, p, ch, o))
                    if a[2] < b[2] or a[3] < b[3]:
                        lowered.append("sum/%s/%s/%s/%s" % (ev, p, ch, o))
    return not changed and not lowered, {"entries": n, "central_values_changed": changed[:20], "n_changed": len(changed),
                                         "allowances_lowered": lowered[:20], "n_lowered": len(lowered)}


def chk_recompute(D):
    """published raw = colour x route-A n80; producer allowance = |colour| max(variant spread, 3|n80 - n64|)"""
    T, P0 = D.T(), D.ptable["results_per_graph"]
    fails, maxdev, maxadev, lead = set(), 0.0, 0.0, 0.0
    for ev in EV:
        for g in G8:
            col = float(D.colour[g])
            rec = {}
            for p in ("metric", "long"):
                c80 = D.L(g, ev, p, "n80")
                var = [D.L(g, ev, p, t) for t in ("n64", "K32", "lam5")]
                n64 = var[0]
                val, are, aim = {}, {}, {}
                for n in range(-3, 2):
                    val[n] = col * c80[n]
                    ire = max(abs(c80[n].real - v[n].real) for v in var)
                    iim = max(abs(c80[n].imag - v[n].imag) for v in var)
                    are[n] = abs(col) * max(ire, 3.0 * abs(c80[n].real - n64[n].real))
                    aim[n] = abs(col) * max(iim, 3.0 * abs(c80[n].imag - n64[n].imag))
                rec[p] = (val, are, aim)
                if p == "metric":
                    lead = max(lead, abs(c80[-4]) / abs(c80[-3]))
            rec["total"] = tuple({n: rec["metric"][i][n] + rec["long"][i][n] for n in range(-3, 2)} for i in range(3))
            tab = T[ev][g]
            for p in PARTS:
                for o in ORD:
                    n = int(o)
                    sc = oscale(tab, "raw_mu2=1", o)
                    pub = tab[p]["raw_mu2=1"][o]
                    dv = abs(complex(pub[0], pub[1]) - rec[p][0][n]) / sc
                    maxdev = max(maxdev, dv)
                    pa = P0[ev][g][p]["raw_mu2=1"][o]
                    da = max(abs(pa[2] - rec[p][1][n]), abs(pa[3] - rec[p][2][n])) / max(pa[2], pa[3], 1e-300)
                    maxadev = max(maxadev, da)
                    if dv > TOL_RECOMPUTE or da > 1e-12:
                        fails.add(g)
    return not fails and lead < 1e-9, {"failing_graphs": sorted(fails), "max_rel_value_dev": maxdev,
                                       "max_rel_producer_allowance_dev": maxadev,
                                       "max_metric_eps-4_over_eps-3_route_A": lead}


def transport(raw, ell):
    return {n: sum(coef(j, ell) * raw[n - j] for j in range(0, n + 4)) for n in range(-3, 2)}


def chk_transport(D):
    """every derived chart = exp(2 eps ell) x raw over the full series from eps^-3; allowances >= |.|-transport"""
    T = D.T()
    fails, afails, maxrel = set(), set(), 0.0
    tabs = [(ev, g, T[ev][g]) for ev in EV for g in G8] + [(ev, "sum", D.values["eight_graph_signed_sum"]["values"][ev]) for ev in EV]
    for ev, g, tab in tabs:
        for p in PARTS:
            raw = {int(o): complex(*tab[p]["raw_mu2=1"][o][:2]) for o in ORD}
            ar = {int(o): tab[p]["raw_mu2=1"][o][2] for o in ORD}
            ai = {int(o): tab[p]["raw_mu2=1"][o][3] for o in ORD}
            big = max(abs(x) for x in raw.values())
            for ch in CHARTS[1:]:
                ell = D.ell(ev, ch)
                t = transport(raw, ell)
                for o in ORD:
                    n = int(o)
                    terms = sum(abs(coef(j, ell) * raw[n - j]) for j in range(0, n + 4))
                    v = complex(*tab[p][ch][o][:2])
                    dev = abs(v - t[n])
                    maxrel = max(maxrel, dev / terms if terms else 0.0)
                    if dev > 1e-12 * terms + 1e-15 * big:
                        fails.add(g)
                    tre = sum(abs(coef(j, ell)) * ar[n - j] for j in range(0, n + 4))
                    tim = sum(abs(coef(j, ell)) * ai[n - j] for j in range(0, n + 4))
                    if g != "sum" and (tab[p][ch][o][2] < tre * (1 - 1e-12) or tab[p][ch][o][3] < tim * (1 - 1e-12)):
                        afails.add(g)
    return not fails and not afails, {"failing_graphs": sorted(fails), "allowance_not_transported": sorted(afails),
                                      "max_dev_over_sum_of_terms": maxrel,
                                      "charts": {"raw_mu=mt": "2 ln(m_t^2)", "exp_mu2=1": "2 gamma_E", "exp_mu=mt": "2 (ln(m_t^2) + gamma_E)"}}


def chk_cc(D):
    """route A at n80: X at the C-conjugated event (p1<->p2, p3<->p4) equals its partner at the event"""
    worst, fails = {}, []
    for a, b in PAIRS:
        for ev in EV:
            for p in ("metric", "long", "int"):
                x = D.L(a, ev, p, "n80", conj=True)
                y = D.L(b, ev, p, "n80")
                sc = max(abs(y[n]) for n in range(-3, 2))
                r = max(abs(x[n] - y[n]) for n in range(-3, 2)) / sc
                worst["%s(C %s) vs %s/%s" % (a, ev, b, p)] = r
                if r > TOL_CC:
                    fails.append("%s-%s/%s/%s" % (a, b, ev, p))
    return not fails, {"failing": fails, "max_rel": max(worst.values()), "per_pair_event_part": worst,
                       "note": "colour stripped; partners have equal colour (census_colour)"}


def chk_soft_poles(D):
    T = D.T()
    fails, rel, relp, out = set(), 0.0, 0.0, {}
    for g in G8:
        for ev in EV:
            pl = D.poles["%s/%s" % (g, ev)]
            A = complex(*pl["c3_analytic_reviewer"])
            pp = complex(*pl["producer_prediction_colour_stripped"]) * float(D.colour[g])
            for p in ("metric", "total"):
                c = T[ev][g][p]["raw_mu2=1"]["-3"]
                v = complex(c[0], c[1])
                r = abs(v - A) / abs(A)
                rp = abs(v - pp) / abs(pp)
                cov = abs(v.real - A.real) <= c[2] and abs(v.imag - A.imag) <= c[3] + 1e-300
                rel, relp = max(rel, r), max(relp, rp)
                out["%s/%s/%s" % (g, ev, p)] = r
                if r > TOL_POLE or rp > TOL_POLE_PRODUCER or not cov:
                    fails.add(g)
            lg = T[ev][g]["long"]["raw_mu2=1"]["-3"]
            if abs(complex(lg[0], lg[1])) > TOL_POLE * abs(A):
                fails.add(g)
    return not fails, {"failing_graphs": sorted(fails), "max_rel_vs_reviewer_analytic": rel,
                       "max_rel_vs_producer_prediction": relp, "per_graph": out,
                       "note": "metric and total eps^-3 (raw, mu^2 = 1); analytic difference covered by the published allowance; long eps^-3 numerically zero"}


def zero_entries():
    for g in G8:
        for ev in EV:
            yield g, ev, "-3"
            if g in ZERO_M2:
                yield g, ev, "-2"


def chk_zeros(D):
    """R1: analytically zero longitudinal entries are covered by their allowance, in all four charts"""
    T = D.T()
    fails, n, worst = [], 0, 0.0
    for g, ev, o in zero_entries():
        for ch in CHARTS:
            c = T[ev][g]["long"][ch][o]
            n += 2
            sc = oscale(T[ev][g], ch, o)
            worst = max(worst, max(abs(c[0]), abs(c[1])) / sc)
            if abs(c[0]) > c[2] or abs(c[1]) > c[3] or max(abs(c[0]), abs(c[1])) > TOL_ZERO * sc:
                fails.append("%s/%s/long/%s/eps^%s" % (g, ev, ch, o))
    return not fails, {"entries": n, "failing": fails, "max_abs_over_order_scale": worst,
                       "entries_definition": "long eps^-3 of all eight; long eps^-2 of D113, D114, D119, D120"}


def rule(D, g, ev, part, o, i, P):
    on = int(o)
    if part == "long" and (on == -3 or (on == -2 and g in ZERO_M2)):
        return "R1_analytic_zero_2abs_value", 2 * abs(P)
    if g in SIX and on == -3 and part in ("metric", "total"):
        A = D.poles["%s/%s" % (g, ev)]["c3_analytic_reviewer"][i]
        return "R3_eps-3_2abs_P_minus_analytic", 2 * abs(P - A)
    if g in SIX:
        rv = D.fr6["%s/%s" % (g, ev)]["values"]["raw_mu2=1"][part][o]
        if g in ("D114", "D119"):
            return "R3_closed_route_2abs_P_minus_R", 2 * abs(P - rv[i])
        return "R3_split_route_abs_P_minus_R_plus_aR", abs(P - rv[i]) + rv[2 + i]
    return "G1_pair_unchanged", 0.0


def chk_allowances(D):
    """R2/R3: published raw allowance = max(producer, rule) for every component; provenance file consistent"""
    T, P0 = D.T(), D.ptable["results_per_graph"]
    fails, prov_bad, n, raised = [], [], 0, 0
    maxrel = {}
    for ev in EV:
        for g in G8:
            for p in PARTS:
                for o in ORD:
                    for i in (0, 1):
                        n += 1
                        c = T[ev][g][p]["raw_mu2=1"][o]
                        aP = P0[ev][g][p]["raw_mu2=1"][o][2 + i]
                        nm, rv = rule(D, g, ev, p, o, i, c[i])
                        want = max(aP, rv)
                        raised += want > aP
                        if c[2 + i] != want:
                            fails.append("%s/%s/%s/%s/%s" % (g, ev, p, o, "ReIm"[2 * i:2 * i + 2]))
                        pr = D.prov["%s|%s|%s|%s|%s" % (g, ev, p, o, "ReIm"[2 * i:2 * i + 2])]
                        if pr["rule"] != nm or pr["published_allowance"] != c[2 + i] or pr["producer_allowance"] != aP:
                            prov_bad.append("%s/%s/%s/%s" % (g, ev, p, o))
                        if not (p == "long" and (o == "-3" or (o == "-2" and g in ZERO_M2))):
                            k = "%s/%s" % (g, ev)
                            maxrel[k] = max(maxrel.get(k, 0.0), c[2 + i] / oscale(T[ev][g], "raw_mu2=1", o))
    r2 = {}
    for p in ("metric", "total"):
        for o in ("-3", "1"):
            c = T["authors1tev"]["D119"][p]["raw_mu2=1"][o]
            rv = D.fr6["D119/authors1tev"]["values"]["raw_mu2=1"][p][o]
            r2["%s eps^%s Re" % (p, o)] = {"published_allowance": c[2], "abs_P_minus_R": abs(c[0] - rv[0]),
                                           "producer_allowance": P0["authors1tev"]["D119"][p]["raw_mu2=1"][o][2]}
    ok = not fails and not prov_bad and all(v["published_allowance"] >= v["abs_P_minus_R"] for v in r2.values())
    return ok, {"components": n, "raised_above_producer": raised, "not_equal_to_max_of_producer_and_rule": fails[:20],
                "n_failing": len(fails), "provenance_inconsistent": prov_bad[:20], "R2_D119_authors1tev": r2,
                "max_published_allowance_over_order_scale": maxrel}


def compare_one(x, y, aP, aR, sc):
    d = abs(x - y)
    if d <= aP:
        st = "PASS"
    elif d <= aP + aR:
        st = "UNRESOLVED"
    else:
        st = "FAIL"
    return st, d, (d > 10 * (aP + aR) and d > 1e-6 * sc)


def chk_review(D):
    """reviewers' frozen values vs the published values under the published allowances (criteria C1 of the review)"""
    T = D.T()
    cnt = {"six": {"PASS": 0, "UNRESOLVED": 0, "FAIL": 0}, "pair": {"PASS": 0, "UNRESOLVED": 0, "FAIL": 0}}
    failg, vfail, worst = set(), 0, {"six": 0.0, "pair": 0.0}
    for g in G8:
        for ev in EV:
            if g in SIX:
                src, rev, charts = "six", D.fr6["%s/%s" % (g, ev)]["values"], ("raw_mu2=1",)
            else:
                src, rev, charts = "pair", D.fr2["%s/%s" % (g, ev)], CHARTS
            for ch in charts:
                for p in PARTS:
                    for o in ORD:
                        if o not in rev[ch][p]:
                            continue
                        sc = oscale(T[ev][g], ch, o)
                        c, r = T[ev][g][p][ch][o], rev[ch][p][o]
                        for i in (0, 1):
                            st, d, vf = compare_one(c[i], r[i], c[2 + i], r[2 + i], sc)
                            cnt[src][st] += 1
                            vfail += vf
                            worst[src] = max(worst[src], d / sc)
                            if st == "FAIL":
                                failg.add(g)
    ok = not failg and vfail == 0
    return ok, {"failing_graphs": sorted(failg), "value_fails": vfail, "counts": cnt, "max_d_over_order_scale": worst,
                "rule": "PASS d <= a_pub; UNRESOLVED a_pub < d <= a_pub + a_R; FAIL d > a_pub + a_R; six: raw mu^2=1 "
                        "(360 components, as the review's compare6.py); pair: every entry of the pair review's frozen file, all four charts"}


def chk_sum(D):
    T, S = D.T(), D.values["eight_graph_signed_sum"]
    worst, aworst, fails = 0.0, 0.0, []
    for ev in EV:
        for p in PARTS:
            for ch in CHARTS:
                ell = D.ell(ev, ch)
                for o in ORD:
                    n = int(o)
                    v = sum(complex(*T[ev][g][p][ch][o][:2]) for g in G8)
                    a0 = sum(T[ev][g][p][ch][o][2] for g in G8)
                    a1 = sum(T[ev][g][p][ch][o][3] for g in G8)
                    s = S["values"][ev][p][ch][o]
                    # scale: sum over graphs of the |terms| of the transport (= |value| in the raw chart)
                    sc = sum(abs(coef(j, ell) * complex(*T[ev][g][p]["raw_mu2=1"][str(n - j)][:2]))
                             for g in G8 for j in range(0, n + 4))
                    dv = abs(complex(s[0], s[1]) - v) / sc
                    da = max(abs(s[2] - a0) / max(a0, 1e-300), abs(s[3] - a1) / max(a1, 1e-300))
                    worst, aworst = max(worst, dv), max(aworst, da)
                    if dv > 1e-13 or da > 1e-12:
                        fails.append("%s/%s/%s/%s" % (ev, p, ch, o))
    lab = S["label"].startswith(LABEL)
    return not fails and lab, {"failing": fails, "max_rel_value_dev": worst, "max_rel_allowance_dev": aworst, "label": lab,
                               "note": "central values equal the sum of the per-graph values; allowances are the linear sum of the published per-graph allowances"}


PHYS_KEYS = re.compile(r"cross.?section|k.?factor|sigma_|xsec|channel.?total", re.I)


def chk_labels(D):
    """R5: every per-graph table and the signed sum carry the label; every README value table has it in its caption"""
    T = D.T()
    missing = [ "%s/%s" % (ev, g) for ev in EV for g in G8 if not str(T[ev][g].get("label", "")).startswith(LABEL)]
    if not str(D.values["eight_graph_signed_sum"].get("label", "")).startswith(LABEL):
        missing.append("eight_graph_signed_sum")
    if D.values.get("label") != LABEL:
        missing.append("values.json top level")
    keys = []

    def walk(o):
        if isinstance(o, dict):
            for k, v in o.items():
                if PHYS_KEYS.search(k):
                    keys.append(k)
                walk(v)
    walk(D.values)
    lines = D.readme.splitlines()
    tables, unl = 0, []
    i = 0
    while i < len(lines):
        if lines[i].startswith("|"):
            j = i
            while j < len(lines) and lines[j].startswith("|"):
                j += 1
            block = "\n".join(lines[i:j])
            if re.search(r"\d\.\d+e[-+]\d", block) and re.search(r"\bD1(1[3-6]|19|2[0-2])\b|sum", block):
                tables += 1
                cap = "\n".join(lines[max(0, i - 3):i])
                if LABEL not in cap:
                    unl.append(lines[i][:60])
            i = j
        else:
            i += 1
    ok = not missing and not keys and not unl and tables > 0
    return ok, {"missing_label": missing, "physics_keys": keys, "readme_value_tables": tables, "readme_tables_without_label": unl}


def chk_disclosures(D):
    """R4 and the review disclosures"""
    issues = []
    ex = D.excerpt
    allc = ex["checks"]["all"]
    for c in FAILED_PRODUCER:
        if allc[c]["passed"] is not False:
            issues.append("%s not failed in excerpt" % c)
        if c not in ex["failed_or_unmet_first"]["failed_checks"]:
            issues.append("%s missing from failed_checks" % c)
        for name, txt in (("README", D.readme), ("RECORD", D.record)):
            if not re.search(re.escape(c) + r"[^\n]{0,200}FAILED|FAILED[^\n]{0,200}" + re.escape(c), txt):
                issues.append("%s not shown as FAILED in %s" % (c, name))
    if ex["checks"]["summary"] != {"passed": 178, "failed": 4}:
        issues.append("producer check summary")
    if sum(1 for v in allc.values() if v.get("passed") is False) != 4:
        issues.append("number of failed producer checks")
    blob = json.dumps(ex)
    if re.search(r"no independent laurent-level check", blob, re.I) or "NO independent" in blob:
        issues.append("excerpt still states that the six have no independent check")
    for name, txt in (("README", D.readme), ("RECORD", D.record), ("excerpt", blob)):
        if SIX_REVIEW not in txt or SIX_REVIEW_SHA not in txt:
            issues.append("%s lacks the six-graph review reference" % name)
    if sha(HERE / "review" / "six" / "independent-review.json") != SIX_REVIEW_SHA:
        issues.append("six-graph review copy is not the pinned record")
    for name, txt in (("README", D.readme), ("RECORD", D.record)):
        if CREDIT not in txt:
            issues.append("credit line missing in %s" % name)
    # every item of the reviews' failed / unmet / not-established lists, verbatim in RECORD.md
    items = []
    f6 = D.rev6["failed_or_unmet_first"]
    items += [f6["C1_fails_allowance_understated"]["summary"], f6["C5_allowance_honesty"], f6["C4_own_criterion_error"],
              f6["C1_unresolved"]] + list(f6["not_established"])
    f2 = D.rev2["failed_or_unmet_first"]
    items += [f2["unresolved_small_exceedances"], f2["allowance_level_claim"], f2["producer_failed_check"], f2["blindness"]]
    items += list(f2["not_done"])
    missing = [it[:70] for it in items if it not in D.record]
    if missing:
        issues.append("review items missing from RECORD.md: %d" % len(missing))
    for e in f6["C1_fails_allowance_understated"]["entries"]:
        tag = "%s %s %s eps^%d %s" % (e["graph"], e["event"], e["part"], e["order"], e["comp"])
        if tag not in D.record:
            missing.append(tag)
            issues.append("understated entry missing: " + tag)
    ue = f2["allowance_understated"]["entry"]
    if ue not in D.record:
        issues.append("pair review understated entry missing")
    if "wrong for the type-C graphs D115, D116, D121, D122" not in D.record:
        issues.append("reviewer's own correction missing")
    return not issues, {"issues": issues, "review_items_checked": len(items) + len(f6["C1_fails_allowance_understated"]["entries"]) + 1,
                        "missing_items": missing[:10], "failed_producer_checks": list(FAILED_PRODUCER)}


README_MUST = ("## Read this first", "D113/D120", "D114/D119", "D115/D122", "D116/D121", "gauge dependent", "not a channel total",
               "MadLoop", "two events", "type-C", "split-route accuracy", "no K-factor", "HV", "Feynman gauge", "per light flavour")


def chk_readme(D):
    miss = [s for s in README_MUST if s not in D.readme]
    return not miss, {"missing": miss, "required": len(README_MUST)}


CHECKS = [("pins", chk_pins), ("census_colour", chk_census_colour), ("central_values_unchanged", chk_central_unchanged),
          ("recompute_from_route_a", chk_recompute), ("transport", chk_transport), ("charge_conjugation", chk_cc),
          ("soft_poles", chk_soft_poles), ("analytic_zeros_R1", chk_zeros), ("allowance_rules_R2_R3", chk_allowances),
          ("review_comparison", chk_review), ("eight_graph_sum", chk_sum), ("labels_R5", chk_labels),
          ("disclosures_R4", chk_disclosures), ("readme", chk_readme)]


# ------------------------------------------------------------------------------------------------- negative controls
def _apply(D, g, f):
    for ev in EV:
        for p in PARTS:
            for ch in CHARTS:
                for o in ORD:
                    v = D.T()[ev][g][p][ch][o]
                    z = f(complex(v[0], v[1]), o)
                    D.T()[ev][g][p][ch][o] = [z.real, z.imag] + v[2:]


def neg_conjugated_i0(D):
    """conjugated i0: every coefficient of D121 complex-conjugated (wrong side of the cut)"""
    _apply(D, "D121", lambda z, o: z.conjugate())
    return "review_comparison", lambda d: d["failing_graphs"] == ["D121"]


def neg_colour_swap_values(D):
    """colour factors swapped between the two colour classes in the values: -1/3 graphs x (7/6)/(-1/3), 7/6 graphs x (-1/3)/(7/6)"""
    for g in G8:
        r = Fraction(7, 6) / Fraction(-1, 3) if D.colour[g] == Fraction(-1, 3) else Fraction(-1, 3) / Fraction(7, 6)
        _apply(D, g, lambda z, o, r=float(r): z * r)
    return "soft_poles", lambda d: d["failing_graphs"] == list(G8)


def neg_colour_swap_census(D):
    """colour factors swapped between the two colour classes in the colour fixture (published values untouched)"""
    for g in G8:
        D.colour[g] = Fraction(7, 6) if D.colour[g] == Fraction(-1, 3) else Fraction(-1, 3)
    return "recompute_from_route_a", lambda d: d["failing_graphs"] == list(G8)


def neg_dropped_leading_pole(D):
    """dropped leading pole: eps^-3 of D122 set to zero in every chart (series published from one order above)"""
    _apply(D, "D122", lambda z, o: 0j if o == "-3" else z)
    return "transport", lambda d: d["failing_graphs"] == ["D122"]


def neg_swap_pair_D115_D122(D):
    """swapped pair of graphs: the tables of the C-partners D115 and D122 exchanged"""
    for ev in EV:
        T = D.T()[ev]
        T["D115"], T["D122"] = T["D122"], T["D115"]
    return "review_comparison", lambda d: d["failing_graphs"] == ["D115", "D122"]


def neg_swap_pair_D114_D119(D):
    """swapped pair of graphs: the tables of the C-partners D114 and D119 exchanged"""
    for ev in EV:
        T = D.T()[ev]
        T["D114"], T["D119"] = T["D119"], T["D114"]
    return "review_comparison", lambda d: d["failing_graphs"] == ["D114", "D119"]


def neg_conjugated_cc_run(D):
    """conjugated i0 in the producer's conjugated-event run of D115 (route A, n80, metric)"""
    e = D.lau["D115|archived500|metric|n80|C"]["laurent"]
    for k in e:
        e[k] = [e[k][0], -e[k][1]]
    return "charge_conjugation", lambda d: d["failing"] == ["D115-D122/archived500/metric"]


def neg_R1_reverted(D):
    """R1 reverted: producer allowances restored on the analytically zero longitudinal entries (all charts)"""
    P0 = D.ptable["results_per_graph"]
    for g, ev, o in zero_entries():
        for ch in CHARTS:
            D.T()[ev][g]["long"][ch][o][2:] = P0[ev][g]["long"][ch][o][2:]
    return "analytic_zeros_R1", lambda d: len(d["failing"]) > 0 and all("/long/" in f for f in d["failing"])


def neg_R2_reverted(D):
    """R2 reverted: D119 1 TeV metric and total eps^-3 Re and eps^1 Re allowances back to the producer's (raw chart)"""
    P0 = D.ptable["results_per_graph"]
    for p in ("metric", "total"):
        for o in ("-3", "1"):
            D.T()["authors1tev"]["D119"][p]["raw_mu2=1"][o][2] = P0["authors1tev"]["D119"][p]["raw_mu2=1"][o][2]
    return "review_comparison", lambda d: d["failing_graphs"] == ["D119"]


def neg_label_dropped(D):
    """R5 violated: the label removed from the D116 1 TeV table"""
    D.T()["authors1tev"]["D116"]["label"] = "single Feynman-gauge graph D116"
    return "labels_R5", lambda d: d["missing_label"] == ["authors1tev/D116"]


NEGATIVE = [("conjugated_i0_D121", neg_conjugated_i0), ("colour_swap_classes_values", neg_colour_swap_values),
            ("colour_swap_classes_colour_fixture", neg_colour_swap_census), ("dropped_leading_pole_D122", neg_dropped_leading_pole),
            ("swapped_pair_D115_D122", neg_swap_pair_D115_D122), ("swapped_pair_D114_D119", neg_swap_pair_D114_D119),
            ("conjugated_i0_cc_run_D115", neg_conjugated_cc_run), ("R1_reverted", neg_R1_reverted),
            ("R2_reverted", neg_R2_reverted), ("label_dropped_D116", neg_label_dropped)]


def main():
    write = "--write" in sys.argv
    res = {"schema": "qqbar-crossline-dressed-boxes8/results/1", "label": LABEL, "checks": {}, "negative_controls": {}}
    D0 = Data()
    for name, fn in CHECKS:
        ok, detail = fn(D0)
        res["checks"][name] = {"pass": bool(ok), "measured": r3(detail)}
        print("%-26s %s  %s" % (name, "PASS" if ok else "FAIL", json.dumps(r3(detail))[:150]))
    fnmap = dict(CHECKS)
    for name, mfn in NEGATIVE:
        Dm = Data()
        target, reason_ok = mfn(Dm)
        ok, detail = fnmap[target](Dm)
        good = (not ok) and bool(reason_ok(detail))
        short = {k: v for k, v in detail.items() if k in ("failing_graphs", "failing", "missing_label", "max_rel_vs_reviewer_analytic",
                                                          "max_dev_over_sum_of_terms", "max_rel_value_dev", "counts", "value_fails", "max_rel")}
        if "failing" in short and isinstance(short["failing"], list):
            short["failing"] = short["failing"][:6] + (["... %d in all" % len(detail["failing"])] if len(detail["failing"]) > 6 else [])
        res["negative_controls"][name] = {"check_that_must_fail": target, "check_failed": not ok, "failed_for_stated_reason": good,
                                          "reason": mfn.__doc__.strip(), "measured": r3(short)}
        print("negative control %-36s %s" % (name, "fails as required" if good else "DID NOT FAIL AS REQUIRED"))
    npass = sum(c["pass"] for c in res["checks"].values())
    nneg = sum(m["failed_for_stated_reason"] for m in res["negative_controls"].values())
    res["summary"] = {"checks": len(CHECKS), "passed": npass, "negative_controls": len(NEGATIVE), "failed_for_stated_reason": nneg}
    text = json.dumps(res, indent=1, sort_keys=True) + "\n"
    rp = HERE / "results.json"
    print("checks %d/%d passed; negative controls %d/%d failed for the stated reason" % (npass, len(CHECKS), nneg, len(NEGATIVE)))
    all_ok = npass == len(CHECKS) and nneg == len(NEGATIVE)
    if write:
        rp.write_text(text)
        print("results.json written")
    else:
        same = rp.exists() and rp.read_text() == text
        print("results.json regenerated identically (sha256 %s)" % hashlib.sha256(text.encode()).hexdigest() if same
              else "results.json DIFFERS from the regenerated output")
        all_ok &= same
    print("VERIFY:", "PASS" if all_ok else "FAIL")
    sys.exit(0 if all_ok else 1)


if __name__ == "__main__":
    main()
