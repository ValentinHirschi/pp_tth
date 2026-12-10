#!/usr/bin/env python3
"""Standard-library verifier of GG-NL0 one-loop products, stage 2: 36 triangle x current graphs and the six
bubble x soft-box current graphs of g g -> t tbar H at two loops (n_l^0).

Run from a checkout or a clean `git archive` of the repository (no network, no private path, no third-party module):
    python3 -B -I verify.py            # all checks and negative controls; compares with results.json; exit code 0 = pass
    python3 -B -I verify.py --write    # regenerate results.json (release steward only)

Checks (all from the shipped fixtures and pinned public files of this repository):
  manifest        sha256 of every package file against MANIFEST.sha256; no unlisted file (results.json is checked by
                  regeneration instead)
  pins            sha256 of the public inputs this verifier reads
  events          the two events equal their public sources; masses (m_t = 175 GeV at 1 TeV); shells; momentum conservation
  census_words    the 36 are exactly the census class triangle_x_current, the six exactly the bubble x current graphs with
                  a soft-box top word; every top word recomputed from the public native routes; gauge loop; figure-eight flag
  components      2Re, 2Im = 2 x the complex parts and 2u = 2 x u, exactly
  exp_raw         exp series = exp(2 gamma_E eps) x raw series, every graph, configuration and order
  mu_scaling      f(mu^2 = 1) = exp(-2 eps ln m_t^2) x f(mu = m_t) (two loops, (mu^2)^(2 eps)), with the event's m_t
  poles           eps^-4 is zero; the deepest pole is eps^-3; the leading order of every graph-event is recomputed and
                  is the same in every configuration; leading-order counts
  u_rule          u = max(2 |a_A|, eps_ind x max over orders |f_G|) exactly for every value; graph max recomputed
  reference_zeros D1805 and D1806 are exact zeros at the opposite-beam reference and non-zero at the top reference
  labels          the value-vs-label table: one release-table entry per graph and event; decisions 48 / 36 / 0; central
                  route A; every label required by the review's fixes present exactly where its structural rule says;
                  u_max_rel_to_graph_max of the table recomputed from the values
  supplementary   route B is shipped only for the soft-box-word graphs at 1 TeV, only as a labelled supplementary value
  disclosures     protocol hash history v1..v8; post-data changes C5-C9 with C8 / C9 applied to exactly the graphs the
                  values identify; calibration misses B3, B4, B5, B6, F; the shared census input equals the public census
  readme          every graph name and every required statement appears in README.md
Negative controls (in memory; each must make its named check fail, and only for the stated reason):
  corrupt_one_value, drop_one_label, alter_one_u, wrong_mt_at_1TeV, supplementary_on_a_non_soft_graph
"""
import argparse
import copy
import gzip
import hashlib
import json
import math
import sys
from fractions import Fraction as Fr
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
STAGE1 = REPO / "benchmarks/gg-pure-gauge-factorised53"
sys.path.insert(0, str(STAGE1 / "producer"))
import topword as TW  # noqa: E402  (public, standard library only; pinned below)

PUBLIC = {
    "native_five": "benchmarks/gg-factorized-top-current/fixtures/native-five.json.gz",
    "stage1_census": "benchmarks/gg-pure-gauge-factorised53/fixtures/census.json",
    "stage1_topword": "benchmarks/gg-pure-gauge-factorised53/producer/topword.py",
    "stage1_events": "benchmarks/gg-pure-gauge-factorised53/fixtures/events.json",
    "mixed_points": "benchmarks/two-loop-complete-mixed-gg.json",
    "points": "benchmarks/gg-single-heavy-gluon-ghost/fixtures/points.json",
}
PINS = {
    "benchmarks/gg-factorized-top-current/fixtures/native-five.json.gz": "3516bf319f8451f63783927807767a494b10964540495a719957e04e4596ff0c",
    "benchmarks/gg-pure-gauge-factorised53/fixtures/census.json": "6dd9827e5f8b23d25685885b7c348f039f09b78b85f8d9c6fe4874f77cd2524f",
    "benchmarks/gg-pure-gauge-factorised53/producer/topword.py": "1fd7c063de92a608b5b233faed40fc70adb41a8926808593629028f79b3e48eb",
    "benchmarks/gg-pure-gauge-factorised53/fixtures/events.json": "caa26b69c4dbc3f9f71838f32f8dcebaecaad35bb8119a7799e965204e2ffe88",
    "benchmarks/two-loop-complete-mixed-gg.json": "7cdb1c72437e8450e39c38fb271a792c32f1c9ee9c77b22cec5de4bc81425318",
    "benchmarks/gg-single-heavy-gluon-ghost/fixtures/points.json": "9ded8d36767d7d58fc5eca40a967aab0a79d081b2591543993d42d139a973fa2",
}
EVENTS = ("archived", "1TeV")
CONFIGS = [f"{mu}|{b}" for mu in ("mt", "1") for b in ("helicity", "helicity_ref_top")]
MEAS = ("raw", "exp")
SIX = ["D0313", "D0314", "D0697", "D0698", "D1805", "D1806"]
SOFT_WORDS = {"ta~G~H~atb", "ta~H~G~atb"}
BOX4_WORDS = {"tn~H~ntb", "tm~H~mtb"}          # the two four-propagator box currents (C8 at 1 TeV)
NIR = "not independently resolved"
EG = 0.5772156649015329
DOC = {"lead_counts_36": {"-3": 20, "-2": 48, "-1": 4}, "lead_counts_six": {"-2": 12},
       "decisions": {"release": 48, "release with label": 36, "withheld": 0}}
README_STATEMENTS = [
    "m_t = 175 GeV", "173.3", "NinjaRS", "TIRust", "COLLIER", "oneloopmaster", "1e-13", "by construction",
    "SUPPLEMENTARY", NIR, "C5", "C6", "C7", "C8", "C9", "N 120", "v7", "v8", "census-raw.json",
    "B3", "B4", "B5", "B6", "1.1e-12", "route-agreement uncertainty", "third value", "PASS-WITH-FIXES",
    "Claude Opus 5.5", "separate account", "48", "36",
]


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def load(p):
    p = Path(p)
    return json.load(gzip.open(p, "rt")) if p.suffix == ".gz" else json.loads(p.read_text())


def e3(x):
    return float("%.3g" % x)


def cx(L):
    return [complex(a, b) for a, b in L]


def conv(c, f):
    return [sum(c[j] * f[k - j] for j in range(k + 1)) for k in range(len(f))]


class Ctx:
    def __init__(self):
        self.values = load(HERE / "fixtures/values.json.gz")
        self.table = load(HERE / "fixtures/release-table.json")
        self.events = load(HERE / "fixtures/events.json")
        self.disc = load(HERE / "fixtures/disclosures.json")
        self.review = load(HERE / "fixtures/review.json")
        self.census = {r["name"]: r for r in load(REPO / PUBLIC["stage1_census"])["rows"]}
        self.n5 = {r["id"]: r for r in load(REPO / PUBLIC["native_five"])["routes"]}

    def mt(self, ev, override=None):
        if override and ev in override:
            return override[ev]
        e = self.events[ev]
        return e["mt_GeV"] if "mt_GeV" in e else float(Fr(e["mt"]))


def each_value(graphs):
    for g in graphs:
        for ev in EVENTS:
            for cf in CONFIGS:
                for m in MEAS:
                    yield g, ev, cf, m, g["events"][ev]["configs"][cf][m]


# ============================================================================================ checks
def check_manifest(ctx, out):
    lines = [x for x in (HERE / "MANIFEST.sha256").read_text().splitlines() if x.strip()]
    listed = {}
    for x in lines:
        h, p = x.split(None, 1)
        listed[p.strip()] = h
    present = {str(p.relative_to(HERE)) for p in HERE.rglob("*") if p.is_file() and "__pycache__" not in p.parts}
    present.discard("MANIFEST.sha256")
    bad = sorted(p for p, h in listed.items() if p != "results.json" and (not (HERE / p).is_file() or sha(HERE / p) != h))
    unlisted = sorted(present - set(listed))
    missing = sorted(set(listed) - present)
    out["manifest"] = {"pass": not bad and not unlisted and not missing, "compared": len(listed),
                       "measured": {"files": len(listed), "mismatches": bad, "unlisted": unlisted, "missing": missing,
                                    "results_json": "checked by regeneration, not by hash"}}


def check_pins(ctx, out):
    bad = sorted(p for p, h in PINS.items() if sha(REPO / p) != h)
    out["pins"] = {"pass": not bad and set(PINS) == set(PUBLIC.values()), "compared": len(PINS),
                   "measured": {"files": len(PINS), "mismatches": bad}}


def check_events(ctx, out, mt_override=None):
    ev = ctx.events
    mixed = load(REPO / PUBLIC["mixed_points"])
    arch = next(x for x in mixed["points"] if x["point"] == "archived")
    pts = load(REPO / PUBLIC["points"])["authors1TeV"]
    s1 = load(REPO / PUBLIC["stage1_events"])
    same = (ev["archived"]["momenta_GeV"] == arch["momenta_GeV"] and ev["archived"]["mt_GeV"] == arch["mt_GeV"]
            and ev["archived"]["mh_GeV"] == arch["mh_GeV"] and ev["1TeV"]["momenta_GeV"] == pts["momenta_GeV"]
            and ev["1TeV"]["mt"] == pts["mt"] and ev["1TeV"]["mh"] == pts["mh"]
            and all(ev[e]["momenta_GeV"] == s1[e]["momenta_GeV"] for e in EVENTS))
    worst = 0.0
    masses = {}
    for name in EVENTS:
        mt = ctx.mt(name, mt_override)
        mh = ev[name]["mh_GeV"] if "mh_GeV" in ev[name] else float(Fr(ev[name]["mh"]))
        p = ev[name]["momenta_GeV"]
        md = lambda a: a[0] ** 2 - a[1] ** 2 - a[2] ** 2 - a[3] ** 2  # noqa: E731
        E = p[0][0] + p[1][0]
        worst = max(worst, abs(md(p[0])) / E ** 2, abs(md(p[1])) / E ** 2, abs(md(p[2]) - mt ** 2) / mt ** 2,
                    abs(md(p[3]) - mt ** 2) / mt ** 2, abs(md(p[4]) - mh ** 2) / mh ** 2,
                    max(abs(p[0][i] + p[1][i] - p[2][i] - p[3][i] - p[4][i]) for i in range(4)) / E)
        masses[name] = {"sqrt_s_GeV": round(E, 9), "mt_GeV": round(mt, 9), "mh_GeV": round(mh, 9)}
    mt_ok = abs(masses["1TeV"]["mt_GeV"] - 175.0) < 1e-9 and masses["archived"]["mt_GeV"] == 173.3
    out["events"] = {"pass": same and worst < 1e-9 and mt_ok, "compared": 2,
                     "measured": {"equal_to_public_sources": same, "max_rel_shell_or_conservation": e3(worst), "events": masses}}


def check_census_words(ctx, out):
    gs = ctx.values["graphs"]
    tri = sorted(n for n, r in ctx.census.items() if r["class"] == "triangle_x_current")
    soft = sorted(n for n, r in ctx.census.items()
                  if r["class"] == "bubble_x_current" and TW.top_word(ctx.n5[r["id"]]) in SOFT_WORDS)
    got36 = sorted(g["name"] for g in gs if g["block"] == "triangle_x_current")
    got6 = sorted(g["name"] for g in gs if g["block"] == "bubble_x_soft_box_current")
    bad = []
    for g in gs:
        r = ctx.census.get(g["name"])
        if r is None or r["id"] != g["id"]:
            bad.append((g["name"], "id"))
            continue
        if TW.top_word(ctx.n5[g["id"]]) != g["top_word"]:
            bad.append((g["name"], "top_word"))
        gauge = [lp["content"] for lp in r["loops"] if lp["content"] != "top"]
        if gauge != [g["gauge_loop"]]:
            bad.append((g["name"], "gauge_loop"))
        if (r["shared_vertex_kinds"] == ["gggg"]) != g["figure_eight"]:
            bad.append((g["name"], "figure_eight"))
    words = sorted({g["top_word"] for g in gs})
    ok = got36 == tri and len(tri) == 36 and got6 == soft == SIX and not bad and len(gs) == 42
    out["census_words"] = {"pass": ok, "compared": len(gs),
                           "measured": {"triangle_x_current_in_census": len(tri), "shipped_36_equal": got36 == tri,
                                        "soft_box_bubble_graphs_in_census": soft, "shipped_six_equal": got6 == soft,
                                        "top_words": words, "figure_eight": sorted(g["name"] for g in gs if g["figure_eight"]),
                                        "mismatches": bad}}


def check_components(ctx, out, graphs=None):
    gs = ctx.values["graphs"] if graphs is None else graphs
    bad = []
    n = 0
    for g, ev, cf, m, v in each_value(gs):
        n += 1
        if (v["2Re"] != [2 * a for a, b in v["complex"]] or v["2Im"] != [2 * b for a, b in v["complex"]]
                or v["2u"] != [2 * x for x in v["u"]]):
            bad.append((g["name"], ev, cf, m))
    out["components"] = {"pass": not bad, "compared": n, "measured": {"not_exactly_twice": bad}}
    return bad


def exp_raw_rows(gs):
    ce = [(2 * EG) ** j / math.factorial(j) for j in range(6)]
    rows = []
    for g in gs:
        for ev in EVENTS:
            for cf in CONFIGS:
                c = g["events"][ev]["configs"][cf]
                raw, ex = cx(c["raw"]["complex"]), cx(c["exp"]["complex"])
                M = max(map(abs, ex))
                d = max(abs(a - b) for a, b in zip(conv(ce, raw), ex))
                rows.append((g["name"], ev, cf, d / M if M else d))
    return rows


def check_exp_raw(ctx, out, graphs=None):
    rows = exp_raw_rows(ctx.values["graphs"] if graphs is None else graphs)
    tol = 1e-13
    bad = [r[:3] for r in rows if r[3] > tol]
    out["exp_raw"] = {"pass": not bad, "compared": len(rows) * 6,
                      "measured": {"max_rel_graph_max": e3(max(r[3] for r in rows)), "tolerance": tol, "failures": bad}}
    return bad


def mu_rows(ctx, gs, mt_override=None):
    rows = []
    for g in gs:
        for ev in EVENTS:
            L = -2 * math.log(ctx.mt(ev, mt_override) ** 2)
            cm = [L ** j / math.factorial(j) for j in range(6)]
            for b in ("helicity", "helicity_ref_top"):
                for m in MEAS:
                    fm = cx(g["events"][ev]["configs"][f"mt|{b}"][m]["complex"])
                    f1 = cx(g["events"][ev]["configs"][f"1|{b}"][m]["complex"])
                    M = max(map(abs, f1))
                    if M == 0 and max(map(abs, fm)) == 0:
                        continue
                    d = max(abs(a - b2) for a, b2 in zip(conv(cm, fm), f1))
                    rows.append((g["name"], ev, b, m, d / M if M else math.inf))
    return rows


def check_mu_scaling(ctx, out, graphs=None, mt_override=None):
    rows = mu_rows(ctx, ctx.values["graphs"] if graphs is None else graphs, mt_override)
    tol = 1e-10
    bad = [r[:4] for r in rows if r[4] > tol]
    out["mu_scaling"] = {"pass": not bad, "compared": len(rows) * 6,
                         "measured": {"relation": "f(mu^2=1) = sum_j (-2 ln m_t^2)^j / j! f_{k-j}(mu=m_t)",
                                      "m_t_GeV": {ev: round(ctx.mt(ev, mt_override), 9) for ev in EVENTS},
                                      "max_rel_graph_max": e3(max(r[4] for r in rows)), "tolerance": tol,
                                      "n_failures": len(bad), "failures": bad[:12]}}
    return bad


def check_poles(ctx, out):
    gs = ctx.values["graphs"]
    worst4 = 0.0
    bad4, badlead, inconsistent = [], [], []
    counts = {"triangle_x_current": {}, "bubble_x_soft_box_current": {}}
    eps3 = set()
    for g in gs:
        for ev in EVENTS:
            leads = set()
            for cf in CONFIGS:
                for m in MEAS:
                    v = g["events"][ev]["configs"][cf][m]
                    A = cx(v["complex"])
                    M = max(map(abs, A))
                    if M == 0:
                        continue
                    r4 = abs(A[0]) / M
                    worst4 = max(worst4, r4)
                    if r4 > 1e-13 or abs(A[0]) > v["u"][0]:
                        bad4.append((g["name"], ev, cf, m))
                    if m == "raw":
                        leads.add(next(k - 4 for k in range(6) if abs(A[k]) > 1e-9 * M))
            if len(leads) != 1:
                inconsistent.append((g["name"], ev, sorted(leads)))
                continue
            ld = leads.pop()
            if ld != g["events"][ev]["leading_order"] or ld < -3:
                badlead.append((g["name"], ev, ld))
            c = counts[g["block"]]
            c[str(ld)] = c.get(str(ld), 0) + 1
            if ld == -3:
                eps3.add((g["name"], g["gauge_loop"]))
    ok = (not bad4 and not badlead and not inconsistent and counts["triangle_x_current"] == DOC["lead_counts_36"]
          and counts["bubble_x_soft_box_current"] == DOC["lead_counts_six"] and all(gl == "gluon" for _, gl in eps3))
    out["poles"] = {"pass": ok, "compared": len(gs) * 2,
                    "measured": {"eps^-4_max_rel_graph_max": e3(worst4), "eps^-4_tolerance": "1e-13 of graph max and <= u",
                                 "deepest_pole": -3, "leading_order_counts": counts,
                                 "eps^-3_graphs": sorted(n for n, _ in eps3), "eps^-3_only_gluon_loop": all(gl == "gluon" for _, gl in eps3),
                                 "failures": bad4 + badlead + inconsistent}}


def u_rows(gs):
    rows = []
    for g, ev, cf, m, v in each_value(gs):
        A = v["complex"]
        # graph max: the producer took it with numpy's complex abs, which may differ from math.hypot by an ulp
        M = max(math.hypot(a, b) for a, b in A)
        Ms = v["max_abs_f"]
        mok = abs(M - Ms) <= 4e-16 * M
        e = g["events"][ev]["eps_ind"]
        for k in range(6):
            want = max(2 * math.hypot(*v["a_A"][k]), e * Ms)
            rows.append((g["name"], ev, cf, m, k, mok and v["u"][k] == want and e >= 1e-12))
    return rows


def check_u_rule(ctx, out, graphs=None):
    rows = u_rows(ctx.values["graphs"] if graphs is None else graphs)
    bad = [r[:5] for r in rows if not r[5]]
    out["u_rule"] = {"pass": not bad, "compared": len(rows),
                     "measured": {"rule": "u = max(2 |a_A|, eps_ind x max over orders |f_G|), bit for bit with the shipped graph max; "
                                          "the shipped graph max equals the recomputed max modulus to <= 4e-16 relative",
                                  "failures": bad, "note": "|A - B| <= u holds by construction (eps_ind is the measured A-B agreement); this check cannot fail against route B"}}
    return bad


def check_reference_zeros(ctx, out):
    zero, nonzero, others = [], [], []
    for g, ev, cf, m, v in each_value(ctx.values["graphs"]):
        z = all(a == 0 and b == 0 for a, b in v["complex"])
        if g["name"] in ("D1805", "D1806"):
            (zero if cf.endswith("|helicity") else nonzero).append(z == cf.endswith("|helicity") and v.get("exact_zero", False) == z)
        elif z or v.get("exact_zero"):
            others.append((g["name"], ev, cf, m))
    ok = all(zero) and all(nonzero) and len(zero) == 16 and len(nonzero) == 16 and not others
    out["reference_zeros"] = {"pass": ok, "compared": len(zero) + len(nonzero),
                              "measured": {"D1805_D1806_exact_zero_at_beam": all(zero), "nonzero_at_top": all(nonzero),
                                           "other_exact_zeros": others}}


def required_labels(g, ev):
    """The structural rule for each label the review's fixes require: label key -> required?"""
    w = g["top_word"]
    soft = w in SOFT_WORDS
    return {
        "nir_figure_eight": g["figure_eight"],
        "nir_tnHntb_500": ev == "archived" and w == "tn~H~ntb",
        "C8": ev == "1TeV" and w in BOX4_WORDS,
        # C9 (N 120) changed the 500 GeV second route; the six carry the note "... C9 at 500 GeV" on both events
        "C9": soft and (ev == "archived" or g["block"] == "bubble_x_soft_box_current"),
        "route_A_precision_limited_1TeV": ev == "1TeV" and soft,
        "a_B_incomplete_C6": ev == "1TeV" and w == "tm~H~mtb",
        "six_separate_block": g["block"] == "bubble_x_soft_box_current",
    }


def present_labels(t):
    L = t["labels_review"] + t["labels_release_steward"]
    j = " | ".join(L)
    return {
        "nir_figure_eight": any(x.startswith(NIR + ": figure-eight") for x in t["labels_release_steward"]),
        "nir_tnHntb_500": any(x.startswith(NIR + ": tn~H~ntb at 500 GeV") for x in t["labels_release_steward"]),
        "C8": "post-data C8" in j,
        "C9": "post-data C9" in j,
        "route_A_precision_limited_1TeV": ("route-A precision-limited" in j or "u set by the native soft-box quadrature" in j) and "supplementary" in j.lower(),
        "a_B_incomplete_C6": "a_B incomplete (C6)" in j,
        "six_separate_block": "separate block" in j,
    }


def check_labels(ctx, out, table=None, graphs=None):
    tab = ctx.table if table is None else table
    gs = ctx.values["graphs"] if graphs is None else graphs
    G = {g["name"]: g for g in gs}
    T = {}
    dup = []
    for t in tab["entries"]:
        k = (t["graph"], t["event"])
        if k in T:
            dup.append(k)
        T[k] = t
    want = {(g["name"], ev) for g in gs for ev in EVENTS}
    missing, extra = sorted(want - set(T)), sorted(set(T) - want)
    dec = {"release": 0, "release with label": 0, "withheld": 0}
    bad = []
    for k in sorted(want & set(T)):
        t, g = T[k], G[k[0]]
        d = t["decision"] if t["decision"] in dec else "withheld"
        dec[d] += 1
        if not t["central"].startswith("route A") or t["id"] != g["id"] or t["top_word"] != g["top_word"]:
            bad.append((k, "central/id/word"))
        if not t["labels_review"] or not t["labels_review"][0].startswith("bare HV building block"):
            bad.append((k, "bare HV label"))
        req, pres = required_labels(g, k[1]), present_labels(t)
        for lab in req:
            if req[lab] != pres[lab]:
                bad.append((k, lab, "required" if req[lab] else "not allowed"))
        needs_label = any(req.values())
        if (t["decision"] == "release with label") != needs_label:
            bad.append((k, "decision vs label rule"))
        # u_max_rel_to_graph_max recomputed from the values
        um = 0.0
        for cf in CONFIGS:
            for m in MEAS:
                v = g["events"][k[1]]["configs"][cf][m]
                if v["max_abs_f"]:
                    um = max(um, max(v["u"]) / v["max_abs_f"])
        # the review computed this from the handoff's u, which is rounded to 4 significant digits (<= 4.7e-4 relative)
        if abs(um / t["u_max_rel_to_graph_max"] - 1) > 1e-3:
            bad.append((k, "u_max_rel_to_graph_max", e3(um), e3(t["u_max_rel_to_graph_max"])))
    ok = (not missing and not extra and not dup and not bad and dec == DOC["decisions"]
          and tab["counts"] == {"entries": 84, "release": 48, "release_with_label": 36, "withheld": 0}
          and len(tab["labels_on_every_value"]) == 2 and "by construction" in tab["labels_on_every_value"][1])
    out["labels"] = {"pass": ok, "compared": len(want),
                     "measured": {"entries": len(T), "decisions": dec, "missing": missing, "extra": extra, "duplicates": dup,
                                  "rule_failures": bad,
                                  "labelled": {lab: sorted("%s@%s" % k for k in want if required_labels(G[k[0]], k[1])[lab])
                                               for lab in ("nir_figure_eight", "nir_tnHntb_500", "C8")}}}
    return bad, missing


def check_supplementary(ctx, out, graphs=None):
    gs = ctx.values["graphs"] if graphs is None else graphs
    bad, ratio, n = [], 0.0, 0
    for g in gs:
        for ev in EVENTS:
            e = g["events"][ev]
            should = ev == "1TeV" and g["top_word"] in SOFT_WORDS
            s = e.get("supplementary_route_B")
            if bool(s) != should:
                bad.append((g["name"], ev, "present" if s else "absent"))
                continue
            if not s:
                continue
            if "SUPPLEMENTARY" not in s["label"] or "NOT the central" not in s["label"]:
                bad.append((g["name"], ev, "label"))
            for cf in CONFIGS:
                for m in MEAS:
                    c, b = e["configs"][cf][m], s["configs"][cf][m]
                    if b["2Re"] != [2 * x for x, y in b["complex"]] or b["2Im"] != [2 * y for x, y in b["complex"]]:
                        bad.append((g["name"], ev, cf, m, "components"))
                    for k in range(6):
                        n += 1
                        d = abs(complex(*c["complex"][k]) - complex(*b["complex"][k]))
                        if c["u"][k]:
                            ratio = max(ratio, d / c["u"][k])
    out["supplementary"] = {"pass": not bad and n == 12 * len(CONFIGS) * len(MEAS) * 6, "compared": n,
                            "measured": {"graphs_events": sorted("%s@1TeV" % g["name"] for g in gs if g["events"]["1TeV"].get("supplementary_route_B")),
                                         "max_|A-B|/u": e3(ratio), "note": "<= 1 by construction of u; shown, not a test", "failures": bad}}
    return bad


def check_disclosures(ctx, out):
    d = ctx.disc
    gs = ctx.values["graphs"]
    hist = d["protocol"]["hash_history"]
    hist_ok = [h["version"] for h in hist] == [f"v{k}" for k in range(1, 9)] and d["protocol"]["final_sha256"] == hist[-1]["sha256"]
    pc = {c["id"]: c for c in d["post_data_changes"]}
    c8 = sorted(g["name"] for g in gs if g["top_word"] in BOX4_WORDS)
    c9 = sorted(g["name"] for g in gs if g["top_word"] in SOFT_WORDS)
    c8_ok = all(n in pc["C8"]["applies_to"] for n in c8) and "1 TeV" in pc["C8"]["applies_to"]
    c9_ok = all(n in pc["C9"]["applies_to"] for n in c9) and "500 GeV" in pc["C9"]["applies_to"] and "N 120" in pc["C9"]["what"]
    miss = [m["id"] for m in d["calibration_misses_confirmed_by_review"]]
    census_ok = d["shared_inputs"]["census_raw_sha256"] == sha(REPO / PUBLIC["stage1_census"])
    ok = hist_ok and sorted(pc) == ["C5", "C6", "C7", "C8", "C9"] and c8_ok and c9_ok and miss == ["B3", "B4", "B5", "B6", "F"] and census_ok
    out["disclosures"] = {"pass": ok, "compared": 5,
                          "measured": {"protocol_versions": len(hist), "post_data_changes": sorted(pc), "C8_graphs": c8,
                                       "C9_graphs": c9, "calibration_misses": miss,
                                       "census_raw_equals_public_stage1_census": census_ok}}


def check_readme(ctx, out):
    t = (HERE / "README.md").read_text()
    names = sorted(g["name"] for g in ctx.values["graphs"])
    miss = [n for n in names if n not in t]
    missn = [x for x in README_STATEMENTS if x not in t]
    out["readme"] = {"pass": not miss and not missn, "compared": len(names) + len(README_STATEMENTS),
                     "measured": {"names_missing": miss, "statements_missing": missn}}


# ============================================================================================ negative controls
def controls(ctx):
    out = {}
    gs0 = ctx.values["graphs"]

    def find(gs, name):
        return next(g for g in gs if g["name"] == name)

    # 1 corrupt one value (consistently in complex and 2Re, so only the physics relations can see it)
    gs = copy.deepcopy(gs0)
    tgt = ("D0165", "archived", "mt|helicity", "raw", 4)
    v = find(gs, tgt[0])["events"][tgt[1]]["configs"][tgt[2]][tgt[3]]
    v["complex"][tgt[4]][0] *= 1 + 1e-6
    v["2Re"][tgt[4]] = 2 * v["complex"][tgt[4]][0]
    be = check_exp_raw(ctx, {}, gs)
    bm = check_mu_scaling(ctx, {}, gs)
    bc = check_components(ctx, {}, gs)
    out["corrupt_one_value"] = {"target": list(tgt), "change": "Re x (1 + 1e-6), 2Re kept consistent",
                                "check_that_must_fail": "exp_raw and mu_scaling, on that graph and configuration only",
                                "exp_raw_failures": be, "mu_scaling_failures": bm,
                                "failed_for_stated_reason": be == [tgt[:3]] and bm == [(tgt[0], tgt[1], "helicity", "raw")] and not bc}
    # 2 drop one label
    tab = copy.deepcopy(ctx.table)
    t = next(x for x in tab["entries"] if x["graph"] == "D0906" and x["event"] == "1TeV")
    t["labels_release_steward"] = [x for x in t["labels_release_steward"] if not x.startswith(NIR)]
    bad, _ = check_labels(ctx, {}, table=tab)
    out["drop_one_label"] = {"target": ["D0906", "1TeV", NIR], "check_that_must_fail": "labels, on that entry only",
                             "rule_failures": [list(map(str, b)) for b in bad],
                             "failed_for_stated_reason": [b[:2] for b in bad] == [(("D0906", "1TeV"), "nir_figure_eight")]}
    # 3 alter one u
    gs = copy.deepcopy(gs0)
    tgt = ("D0557", "1TeV", "mt|helicity_ref_top", "raw", 5)
    v = find(gs, tgt[0])["events"][tgt[1]]["configs"][tgt[2]][tgt[3]]
    v["u"][tgt[4]] *= 0.5
    v["2u"][tgt[4]] = 2 * v["u"][tgt[4]]
    bu = check_u_rule(ctx, {}, gs)
    out["alter_one_u"] = {"target": list(tgt), "change": "u x 0.5, 2u kept consistent", "check_that_must_fail": "u_rule, on that value only",
                          "failures": bu, "failed_for_stated_reason": bu == [tgt]}
    # 4 the protocol text's m_t = 173.3 at 1 TeV
    o = {}
    bm = check_mu_scaling(ctx, o, mt_override={"1TeV": 173.3})
    oe = {}
    check_events(ctx, oe, mt_override={"1TeV": 173.3})
    n1 = sum(1 for r in mu_rows(ctx, gs0) if r[1] == "1TeV")
    out["wrong_mt_at_1TeV"] = {"change": "m_t = 173.3 GeV at the 1 TeV point (the protocol text's value)",
                               "check_that_must_fail": "mu_scaling at every non-zero 1 TeV row, and events",
                               "mu_scaling_failures": len(bm), "rows_at_1TeV": n1, "worst": o["mu_scaling"]["measured"]["max_rel_graph_max"],
                               "failed_for_stated_reason": len(bm) == n1 and all(r[1] == "1TeV" for r in bm) and not oe["events"]["pass"]}
    # 5 supplementary route-B value attached to a non-soft graph
    gs = copy.deepcopy(gs0)
    g = find(gs, "D0165")
    g["events"]["1TeV"]["supplementary_route_B"] = copy.deepcopy(find(gs0, "D0154")["events"]["1TeV"]["supplementary_route_B"])
    bs = check_supplementary(ctx, {}, gs)
    out["supplementary_on_a_non_soft_graph"] = {"check_that_must_fail": "supplementary, for that graph only", "failures": bs,
                                                "failed_for_stated_reason": bs == [("D0165", "1TeV", "present")]}
    return out


# ============================================================================================ main
def run():
    ctx = Ctx()
    out = {}
    check_manifest(ctx, out)
    check_pins(ctx, out)
    check_events(ctx, out)
    check_census_words(ctx, out)
    check_components(ctx, out)
    check_exp_raw(ctx, out)
    check_mu_scaling(ctx, out)
    check_poles(ctx, out)
    check_u_rule(ctx, out)
    check_reference_zeros(ctx, out)
    check_labels(ctx, out)
    check_supplementary(ctx, out)
    check_disclosures(ctx, out)
    check_readme(ctx, out)
    ctl = controls(ctx)
    return {"schema": "gg-nl0-one-loop-products-stage2/results/1",
            "package": "GG-NL0 one-loop products, stage 2 (36 triangle x current graphs + six bubble x soft-box current graphs)",
            "checks": out, "controls": ctl,
            "summary": {"checks": len(out), "checks_passed": sum(1 for v in out.values() if v["pass"]),
                        "values_compared": sum(v["compared"] for v in out.values()),
                        "controls": len(ctl), "controls_failed_for_stated_reason": sum(1 for v in ctl.values() if v["failed_for_stated_reason"])}}


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--write", action="store_true", help="write results.json (release steward)")
    a = ap.parse_args()
    res = run()
    text = json.dumps(res, indent=1) + "\n"
    for k, v in res["checks"].items():
        print("%-18s %s  %s" % (k, "PASS" if v["pass"] else "FAIL", json.dumps(v.get("measured", ""))[:150]))
    for k, v in res["controls"].items():
        print("control %-36s %s" % (k, "fails as required" if v["failed_for_stated_reason"] else "DID NOT FAIL AS REQUIRED"))
    s = res["summary"]
    print("checks %d/%d passed, %d values compared; controls %d/%d failed for the stated reason"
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
