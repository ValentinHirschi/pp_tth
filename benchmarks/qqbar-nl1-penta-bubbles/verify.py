#!/usr/bin/env python3
"""Standard-library verifier of the q qbar n_l^1 penta-bubble graphs D107, D108, D109, D110 of q qbar -> t tbar H at two
loops (cell qqbar-two_loop_born-1; GAUGE-DEPENDENT SUBSET: single Feynman-gauge graphs), archived 500 GeV event,
raw mu^2 = 1 GeV^2, graph orders eps^-3..eps^0.

Run from a checkout or a clean `git archive` of the repository (no network, no private path, no third-party module):
    python3 -B -I verify.py            # all checks and negative controls; compares with results.json; exit code 0 = pass
    python3 -B -I verify.py --write    # regenerate results.json (release steward only)

Checks:
  manifest            sha256 of every package file against MANIFEST.sha256; no unlisted or missing file
  pins                every shipped producer / review file has the sha256 its record cites; every file listed in
                      fixtures/provenance.json has its sha256; the record extracts name the pinned record sha256
  selection           D107-D110 in the producer's record, the review, the release values and the release table; the
                      stable ids agree; status release for all four
  structure           4 graphs x 4 orders x 4 components x [Re, Im, aRe, aIm], finite, allowances > 0
  sums                total = metric + longW (value and allowance) and total_with_colour = colour x total (allowance
                      |colour| x), exactly to 1e-15 relative
  colour              colour 7/6 for D107/D110 and -1/3 for D108/D109
  release_rule        every released number equals the producer's record, except the 8 longitudinal eps^-3 allowances,
                      which are 2|value| (F1; values unchanged)
  analytic_zero       the reviewer's longitudinal eps^-3 values are exactly 0 (Re and Im, all four graphs)
  independent_values  |reviewer - released| <= a + 3 sigma_reviewer for every metric, longW, total and total-with-colour
                      component (with colour: |colour| (a + 3 sigma) on colour x reviewer); worst |diff|/a reproduces the
                      review (0.49 excluding the analytically zero entries)
  review_reproduced   the review's per-entry diff/tol for metric, longW and total is reproduced from the shipped numbers
                      (the 8 F1 entries failed the review's rule against the producer's allowance, as the review says)
  review_files        the reviewer's compare file (byte-exact) holds the same reviewer values and producer values
  sign                every coefficient with |value| > a has the same sign of Re and Im for reviewer and producer
  leading_pole        the producer's metric eps^-3 agrees with the analytic soft pole (T2) within its allowance, and the
                      reviewer's to 1e-8 relative
  c_pairs             C partners D107/D110 and D108/D109: the producer's C-image runs reproduce the partner within the
                      allowance (record T4)
  hygiene             no private path, account label or e-mail in any package file (gzip files decompressed)
  readme              every graph name and every required statement appears in README.md
Negative controls (in memory; each must make its named check fail, and only for the stated reason):
  corrupt_one_value, flip_sign_of_one_graph, F1_not_applied, widen_another_allowance, wrong_colour,
  alter_one_producer_byte, alter_one_reviewer_value
"""
import argparse
import copy
import gzip
import hashlib
import json
import math
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
RECORDS = {"producer": "c775ec9cedadfc74d4a6e9d07dd6aa68320edca0f241f133f3e56bfbc7fcfc51",
           "independent_review": "c5c801ae706b55e55274db752c439398f766055e7f4ff03c5309b46e3771cdbd"}
G4 = ["D107", "D108", "D109", "D110"]
ORD = ["-3", "-2", "-1", "0"]
COMP = ["metric", "longW", "total", "total_with_colour"]
COLOUR = {"D107": 7 / 6, "D108": -1 / 3, "D109": -1 / 3, "D110": 7 / 6}
PAIRS = {"D107/D110", "D108/D109"}
REVIEWER = "Claude Opus 5.5, fresh context, independent account"
README_STATEMENTS = [
    REVIEWER, "GAUGE-DEPENDENT SUBSET", "D107", "D110", "7/6", "−1/3", "F1", "F2", "F3", "2|value|", "analytically zero",
    "exactly 0", "unchanged", "share the builder", "analytic leading pole", "Independence of the released values comes from the reviewer's route", "0.49", "conservative",
    "archived 500 GeV", "μ² = 1 GeV²", "ε⁻³", "ε⁰", "estimate, not a bound", "TIRust", "not blind", "complete",
    "redaction", "in_progress", "release",
]
PRIV_RE = re.compile(rb"/shared/|/home/|/common/|/tmp/|~/|vhirschi|claude-account|native-campaign|checks/|"
                     rb"\b(CC|OO|JJ|QQ|LL|HH|MM|AA|EE|PP|FF|DD|Neon)\b|@[A-Za-z]")
SUFFIX_RE = re.compile(rb"-([A-Za-z0-9]{8})\b")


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


class Ctx:
    def __init__(self):
        self.rel = json.loads(raw("fixtures/release-values.json"))
        self.vals = self.rel["graphs"]
        self.table = json.loads(raw("fixtures/release-table.json"))
        self.prov = json.loads(raw("fixtures/provenance.json"))
        self.records = {k: json.loads(raw(f"fixtures/records/{k}.json")) for k in RECORDS}
        self.prod = self.records["producer"]["record"]
        self.rv = self.records["independent_review"]["record"]
        self.mine = {g: self.rv["per_graph"][g]["reviewer_values_colour_stripped"] for g in G4}
        self.pfiles = {f: raw(p) for f, p in self.prov["producer_cited_files"]["shipped_byte_exact"].items()}
        self.rfiles = {f: raw(p) for f, p in self.prov["review_cited_files"]["shipped_byte_exact"].items()}


def is_f1(o, c):
    return o == "-3" and c == "longW"


# ============================================================================================ checks
def check_manifest(ctx, out):
    lines = (HERE / "MANIFEST.sha256").read_text().splitlines()
    listed = {ln.split("  ", 1)[1]: ln.split("  ", 1)[0] for ln in lines if ln.strip()}
    files = {str(p.relative_to(HERE)) for p in HERE.rglob("*") if p.is_file() and "__pycache__" not in p.parts}
    files -= {"MANIFEST.sha256", "results.json"}
    mism = sorted(k for k, h in listed.items() if (HERE / k).is_file() and sha((HERE / k).read_bytes()) != h)
    unl, miss = sorted(files - set(listed)), sorted(set(listed) - files)
    out["manifest"] = {"pass": not mism and not unl and not miss, "compared": len(listed),
                       "measured": {"files": len(listed), "mismatches": mism, "unlisted": unl, "missing": miss,
                                    "results_json": "checked by regeneration, not by hash"}}


def check_pins(ctx, out, pfiles=None):
    pfiles = ctx.pfiles if pfiles is None else pfiles
    bad = []
    for k, h in RECORDS.items():
        if ctx.records[k]["source_record"]["sha256"] != h or ctx.prov["records_sha256"][k] != h:
            bad.append("record " + k)
    if ctx.rv["subject"]["sha256"] != RECORDS["producer"]:
        bad.append("review subject")
    for f, b in sorted(pfiles.items()):
        if sha(b) != ctx.prod["files"][f]:
            bad.append("producer/" + f)
    for f, b in sorted(ctx.rfiles.items()):
        if sha(b) != ctx.rv["files"][f]:
            bad.append("review/" + f)
    by_file = {v: k for k, v in ctx.prov["producer_cited_files"]["shipped_byte_exact"].items()}
    for rel, h in ctx.prov["files_sha256"].items():
        if rel == "fixtures/provenance.json":
            continue
        b = pfiles[by_file[rel]] if rel in by_file else raw(rel)
        if sha(b) != h:
            bad.append(rel)
    out["pins"] = {"pass": not bad, "compared": 3 + len(pfiles) + len(ctx.rfiles) + len(ctx.prov["files_sha256"]),
                   "measured": {"producer_files_byte_exact": len(pfiles), "review_files_byte_exact": len(ctx.rfiles),
                                "producer_files_kept_privately": sorted(ctx.prov["producer_cited_files"]["kept_privately"]),
                                "review_files_not_shipped": sorted(ctx.prov["review_cited_files"]["not_shipped"]),
                                "mismatches": bad}}
    return bad


def check_selection(ctx, out):
    sets = {"producer": ctx.prod["graphs"], "review": ctx.rv["subject"]["graphs"], "values": sorted(ctx.vals),
            "table": [r["graph"] for r in ctx.table["graphs"]], "review table": sorted(ctx.rv["criteria"]["C7_release_table"]["table"])}
    bad = [k for k, v in sets.items() if v != G4]
    for r in ctx.table["graphs"]:
        g = r["graph"]
        if not (r["stable_id"] == ctx.prod["stable_ids"][g] == ctx.vals[g]["stable_id"]) or not re.fullmatch(r"[0-9a-f]{32}", r["stable_id"]):
            bad.append((g, "id"))
        if r["status"] != "release" or r["dashboard_status"] != "complete" or r["cell"] != "qqbar-two_loop_born-1":
            bad.append((g, "status"))
    if ctx.table["counts"] != {"release": 4, "release with label": 0, "withhold": 0}:
        bad.append("counts")
    if ctx.rv["criteria"]["C7_release_table"]["counts"] != {"release": 0, "release_with_label": 4, "withhold": 0}:
        bad.append("review counts")
    out["selection"] = {"pass": not bad, "compared": 5 * 4 + 8, "measured": {"graphs": G4, "failures": bad}}


def check_structure(ctx, out):
    bad, n = [], 0
    for g in G4:
        for o in ORD:
            for c in COMP:
                x = ctx.vals[g]["orders"][o][c]
                n += 4
                if len(x) != 4 or not all(isinstance(v, float) and math.isfinite(v) for v in x) or x[2] <= 0 or x[3] <= 0:
                    bad.append((g, o, c))
    out["structure"] = {"pass": not bad, "compared": n, "measured": {"failures": bad}}


def check_sums(ctx, out, vals=None):
    vals = ctx.vals if vals is None else vals
    bad, n = [], 0
    for g in G4:
        col = vals[g]["colour"]
        for o in ORD:
            d = vals[g]["orders"][o]
            p = ctx.prod["values_archived500"][g]["orders"][o]
            m, t, w = d["metric"], d["total"], d["total_with_colour"]
            l = d["longW"][:2] + p["longW"][2:]  # allowance sum uses the producer's longW allowance (F1 changes only longW)
            scale = max(abs(t[0]), abs(t[1]))
            for i in (0, 1):
                n += 2
                if abs(m[i] + l[i] - t[i]) > 1e-15 * scale or abs(col * t[i] - w[i]) > 1e-15 * abs(col) * scale:
                    bad.append((g, o, i))
            for i in (2, 3):
                n += 2
                if abs(m[i] + l[i] - t[i]) > 1e-15 * t[i] or abs(abs(col) * t[i] - w[i]) > 1e-15 * w[i]:
                    bad.append((g, o, i))
    out["sums"] = {"pass": not bad, "compared": n, "measured": {"failures": bad}}
    return bad


def check_colour(ctx, out, vals=None):
    vals = ctx.vals if vals is None else vals
    bad = [g for g in G4 if vals[g]["colour"] != COLOUR[g] or ctx.prod["values_archived500"][g]["colour"] != COLOUR[g]]
    out["colour"] = {"pass": not bad, "compared": 8, "measured": {"colour": {g: vals[g]["colour"] for g in G4}, "failures": bad}}
    return bad


def check_release_rule(ctx, out, vals=None):
    vals = ctx.vals if vals is None else vals
    bad, n, changed = [], 0, 0
    for g in G4:
        if vals[g]["colour"] != ctx.prod["values_archived500"][g]["colour"]:
            bad.append((g, "colour"))
        for o in ORD:
            for c in COMP:
                x, p = vals[g]["orders"][o][c], ctx.prod["values_archived500"][g]["orders"][o][c]
                n += 4
                want = [p[0], p[1], 2 * abs(p[0]), 2 * abs(p[1])] if is_f1(o, c) else p
                if x != want:
                    bad.append((g, o, c))
                changed += x[2:] != p[2:]
    ok = not bad and changed == 4
    out["release_rule"] = {"pass": ok, "compared": n,
                           "measured": {"entries_with_changed_allowance": changed, "values_changed": 0 if not bad else "see failures",
                                        "rule": "longW eps^-3: allowance 2|value|; everything else as the producer's record",
                                        "failures": [list(x) for x in bad]}}
    return bad


def check_analytic_zero(ctx, out):
    bad = [g for g in G4 if ctx.mine[g]["-3"]["longW"] != [0.0, 0.0, 0.0, 0.0]]
    t3 = {g: ctx.prod["checks"]["T3_zeros"][g]["checks"] for g in G4}
    out["analytic_zero"] = {"pass": not bad, "compared": 8,
                            "measured": {"reviewer_longW_eps-3": "exactly 0 (Re, Im) for all four" if not bad else bad,
                                         "producer_stored_abs_max": max(abs(v) for g in G4 for v in ctx.vals[g]["orders"]["-3"]["longW"][:2]),
                                         "producer_T3_zero_checks_pass": all(c["ok"] for g in G4 for c in t3[g].values())}}


def compare(ctx, vals, g, o, c, i):
    """(diff, a, tol) for component i (0 Re, 1 Im) of the released value vs the reviewer's"""
    x = vals[g]["orders"][o][c]
    col = vals[g]["colour"]
    if c == "total_with_colour":
        m = ctx.mine[g][o]["total"]
        mine, sig = COLOUR[g] * m[i], abs(COLOUR[g]) * m[2 + i]
    else:
        m = ctx.mine[g][o][c]
        mine, sig = m[i], m[2 + i]
    return mine - x[i], x[2 + i], x[2 + i] + 3 * sig


def check_independent_values(ctx, out, vals=None):
    vals = ctx.vals if vals is None else vals
    bad, n, worst, worst_f1 = [], 0, 0.0, 0.0
    for g in G4:
        for o in ORD:
            for c in COMP:
                for i in (0, 1):
                    d, a, tol = compare(ctx, vals, g, o, c, i)
                    n += 1
                    if abs(d) > tol:
                        bad.append((g, o, c, ("Re", "Im")[i]))
                    if is_f1(o, c):
                        worst_f1 = max(worst_f1, abs(d) / a)
                    else:
                        worst = max(worst, abs(d) / a)
    keys = sorted({x[0] for x in bad})
    rv_worst = max(ctx.rv["per_graph"][g]["max_absdiff_over_a_qq_excluding_longW_m3"] for g in G4)
    ok = not bad and abs(worst - rv_worst) <= 1e-6 * rv_worst and worst <= 0.49 + 0.005
    out["independent_values"] = {"pass": ok, "compared": n,
                                 "measured": {"entries": n, "max_abs_diff_over_allowance_excluding_analytic_zeros": float("%.4g" % worst),
                                              "review_value": float("%.4g" % rv_worst),
                                              "analytic_zero_entries_abs_diff_over_allowance": float("%.4g" % worst_f1),
                                              "failing_entries": [list(x) for x in bad]}}
    return keys


def check_review_reproduced(ctx, out):
    bad, n, f1 = [], 0, []
    for g in G4:
        cmpd = ctx.rv["per_graph"][g]["comparison"]
        prod = ctx.prod["values_archived500"][g]["orders"]
        for o in ORD:
            for c in ("metric", "longW", "total"):
                for i, ri in ((0, "r"), (1, "i")):
                    e = cmpd[f"{c}_{o}"][ri]
                    p = prod[o][c]
                    m = ctx.mine[g][o][c]
                    n += 1
                    tol = p[2 + i] + 3 * m[2 + i]
                    dt = (m[i] - p[i]) / tol
                    if e["qq"] != p[i] or e["mine"] != m[i] or e["a_qq"] != p[2 + i] or abs(dt - e["diff_over_tol"]) > 1e-9 * max(1, abs(dt)):
                        bad.append((g, o, c, ri))
                    if e["verdict"] == "FAIL":
                        f1.append((g, o, c, ri))
            for i in (0, 1):
                e = cmpd[f"with_colour_{o}"]
                n += 1
                if e["qq"][i] != prod[o]["total_with_colour"][i]:
                    bad.append((g, o, "with_colour", i))
    want = [(g, "-3", "longW", ri) for g in G4 for ri in ("r", "i")]
    if sorted(f1) != sorted(want):
        bad.append(("review FAIL set", f1))
    out["review_reproduced"] = {"pass": not bad, "compared": n,
                                "measured": {"review_FAIL_entries": len(f1), "which": "longW eps^-3 Re/Im of all four graphs (F1), against the producer's allowance",
                                             "failures": [list(map(str, x)) for x in bad]}}


def check_review_files(ctx, out, mine=None):
    mine = ctx.mine if mine is None else mine
    c = json.loads(ctx.rfiles["out/compare-final2.json"])
    bad, n = [], 0
    for g in G4:
        for o in ORD:
            for comp in ("metric", "longW", "total"):
                for i, ri in ((0, "r"), (1, "i")):
                    e = c[g][f"{comp}_{o}"][ri]
                    n += 1
                    if e["mine"] != mine[g][o][comp][i] or e["sig"] != mine[g][o][comp][2 + i] or \
                            e["qq"] != ctx.prod["values_archived500"][g]["orders"][o][comp][i]:
                        bad.append((g, o, comp, ri))
    keys = sorted({x[0] for x in bad})
    out["review_files"] = {"pass": not bad, "compared": n, "measured": {"file": "review/out/compare-final2.json", "failures": [list(x) for x in bad]}}
    return keys


def check_sign(ctx, out, vals=None):
    vals = ctx.vals if vals is None else vals
    bad, n = [], 0
    for g in G4:
        for o in ORD:
            for c in ("metric", "longW", "total"):
                x = vals[g]["orders"][o][c]
                m = ctx.mine[g][o][c]
                for i in (0, 1):
                    if abs(x[i]) > x[2 + i]:
                        n += 1
                        if (x[i] > 0) != (m[i] > 0):
                            bad.append((g, o, c, ("Re", "Im")[i]))
    keys = sorted({x[0] for x in bad})
    out["sign"] = {"pass": not bad, "compared": n, "measured": {"significant_coefficients": n, "failures": [list(x) for x in bad]}}
    return keys


def check_leading_pole(ctx, out):
    bad, worst = [], 0.0
    for g in G4:
        t2 = ctx.prod["checks"]["T2_analytic_leading_pole"][g]["metric_m3"]
        x = ctx.vals[g]["orders"]["-3"]["metric"]
        R = t2["R"][0]
        if t2["P"] != x[:2] or abs(x[0] - R) > x[2] or not t2["ok"]:
            bad.append((g, "producer"))
        w = abs(ctx.mine[g]["-3"]["metric"][0] - R) / abs(R)
        worst = max(worst, w)
        if w > 1e-8:
            bad.append((g, "reviewer"))
    out["leading_pole"] = {"pass": not bad, "compared": 8,
                           "measured": {"reviewer_metric_eps-3_vs_analytic_max_rel": float("%.3g" % worst), "failures": bad}}


def check_c_pairs(ctx, out):
    t4 = ctx.prod["checks"]["T4_C_conjugation"]
    bad, n = [], 0
    if set(t4) != PAIRS:
        bad.append(("pairs", sorted(t4)))
    for pr, v in t4.items():
        for k, e in v["checks"].items():
            n += 1
            if not e.get("ok", False):
                bad.append((pr, k))
    out["c_pairs"] = {"pass": not bad, "compared": n,
                      "measured": {"pairs": sorted(t4), "note": "tests the builder's C mapping (F2), not the grid error",
                                   "failures": bad}}


def check_hygiene(ctx, out):
    hits, n = [], 0
    for p in sorted(HERE.rglob("*")):
        if not p.is_file() or "__pycache__" in p.parts or p.name in ("verify.py", "results.json"):
            continue
        n += 1
        b = p.read_bytes()
        if p.suffix == ".gz":
            b = gzip.decompress(b)
        if private(b):
            hits.append(str(p.relative_to(HERE)))
    out["hygiene"] = {"pass": not hits, "compared": n, "measured": {"files": n, "hits": hits,
                                                                     "not_scanned": "verify.py (holds the patterns), results.json (generated)"}}


def check_readme(ctx, out):
    t = (HERE / "README.md").read_text()
    miss = [n for n in G4 if n not in t]
    missn = [x for x in README_STATEMENTS if x not in t]
    out["readme"] = {"pass": not miss and not missn, "compared": len(G4) + len(README_STATEMENTS),
                     "measured": {"names_missing": miss, "statements_missing": missn}}


# ============================================================================================ negative controls
def controls(ctx):
    out = {}
    vals = copy.deepcopy(ctx.vals)
    vals["D109"]["orders"]["0"]["metric"][0] *= 1 + 1e-6
    bs, br = check_sums(ctx, {}, vals), check_release_rule(ctx, {}, vals)
    out["corrupt_one_value"] = {"target": ["D109", "eps^0", "metric", "Re"], "change": "x (1 + 1e-6)",
                                "check_that_must_fail": "sums and release_rule, for that entry only",
                                "sums_failures": [list(x) for x in bs], "release_rule_failures": [list(x) for x in br],
                                "failed_for_stated_reason": bs == [("D109", "0", 0)] and br == [("D109", "0", "metric")]}
    vals = copy.deepcopy(ctx.vals)
    for o in ORD:
        for c in COMP:
            x = vals["D110"]["orders"][o][c]
            x[0], x[1] = -x[0], -x[1]
    bi, bsg, bsu = check_independent_values(ctx, {}, vals), check_sign(ctx, {}, vals), check_sums(ctx, {}, vals)
    out["flip_sign_of_one_graph"] = {"target": "D110", "change": "every value times -1, allowances unchanged",
                                     "check_that_must_fail": "independent_values and sign, for that graph only (sums cannot see it)",
                                     "independent_values_graphs": bi, "sign_graphs": bsg,
                                     "failed_for_stated_reason": bi == ["D110"] and bsg == ["D110"] and not bsu}
    vals = copy.deepcopy(ctx.vals)
    for g in G4:
        vals[g]["orders"]["-3"]["longW"][2:] = ctx.prod["values_archived500"][g]["orders"]["-3"]["longW"][2:]
    o = {}
    bi, br = check_independent_values(ctx, o, vals), check_release_rule(ctx, {}, vals)
    fl = o["independent_values"]["measured"]["failing_entries"]
    out["F1_not_applied"] = {"change": "the producer's allowance kept on the longitudinal eps^-3 entries",
                             "check_that_must_fail": "independent_values on exactly the 8 longW eps^-3 entries, and release_rule",
                             "independent_values_failing_entries": fl, "release_rule_failures": [list(x) for x in br],
                             "failed_for_stated_reason": sorted(map(tuple, fl)) == sorted((g, "-3", "longW", c) for g in G4 for c in ("Re", "Im"))
                             and sorted(br) == sorted((g, "-3", "longW") for g in G4)}
    vals = copy.deepcopy(ctx.vals)
    vals["D108"]["orders"]["-1"]["metric"][2] *= 2
    br = check_release_rule(ctx, {}, vals)
    out["widen_another_allowance"] = {"target": ["D108", "eps^-1", "metric", "aRe"], "change": "x 2",
                                      "check_that_must_fail": "release_rule, for that entry only (only F1 may change an allowance)",
                                      "failures": [list(x) for x in br], "failed_for_stated_reason": br == [("D108", "-1", "metric")]}
    vals = copy.deepcopy(ctx.vals)
    vals["D107"]["colour"] = -1 / 3
    bc, bs = check_colour(ctx, {}, vals), check_sums(ctx, {}, vals)
    out["wrong_colour"] = {"target": "D107", "change": "colour -1/3 instead of 7/6",
                           "check_that_must_fail": "colour and sums (total_with_colour), for that graph only",
                           "colour_failures": bc, "sums_graphs": sorted({x[0] for x in bs}),
                           "failed_for_stated_reason": bc == ["D107"] and sorted({x[0] for x in bs}) == ["D107"]}
    pf = dict(ctx.pfiles)
    rel = "runs/pb-compare.json"
    pf[rel] = pf[rel][:-2] + bytes([pf[rel][-2] ^ 1]) + pf[rel][-1:]
    bp = check_pins(ctx, {}, pf)
    out["alter_one_producer_byte"] = {"target": "producer/" + rel, "check_that_must_fail": "pins, for that file only", "failures": bp,
                                      "failed_for_stated_reason": bp == ["producer/" + rel, ctx.prov["producer_cited_files"]["shipped_byte_exact"][rel]]}
    mine = copy.deepcopy(ctx.mine)
    mine["D108"]["0"]["metric"][0] *= 1 + 1e-9
    bf = check_review_files(ctx, {}, mine)
    out["alter_one_reviewer_value"] = {"target": ["D108", "eps^0", "metric", "Re"], "change": "x (1 + 1e-9) in the record extract's reviewer values",
                                       "check_that_must_fail": "review_files, for that graph only",
                                       "failures": bf, "failed_for_stated_reason": bf == ["D108"]}
    return out


def run():
    ctx = Ctx()
    out = {}
    for f in (check_manifest, check_pins, check_selection, check_structure, check_sums, check_colour, check_release_rule,
              check_analytic_zero, check_independent_values, check_review_reproduced, check_review_files, check_sign,
              check_leading_pole, check_c_pairs, check_hygiene, check_readme):
        f(ctx, out)
    ctl = controls(ctx)
    return {"schema": "qqbar-nl1-penta-bubbles/results/1",
            "package": "q qbar n_l^1 penta-bubbles D107-D110 (GAUGE-DEPENDENT SUBSET)",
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
        print("%-19s %s  %s" % (k, "PASS" if v["pass"] else "FAIL", json.dumps(v.get("measured", ""), ensure_ascii=False)[:150]))
    for k, v in res["controls"].items():
        print("control %-28s %s" % (k, "fails as required" if v["failed_for_stated_reason"] else "DID NOT FAIL AS REQUIRED"))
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
