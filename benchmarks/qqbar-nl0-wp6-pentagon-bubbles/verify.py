#!/usr/bin/env python3
"""Standard-library verifier of the q qbar n_l^0 WP6 graphs on the pentagon hosts D107-D110 of q qbar -> t tbar H at two
loops (cell qqbar-two_loop_born-0; GAUGE-DEPENDENT SUBSET: single Feynman-gauge graphs), archived 500 GeV event, raw
mu^2 = 1 GeV^2, graph orders eps^-3..eps^0: the 8 relation transfers D053-D056 (ghost loop) and D139-D142 (gluon loop),
and the light-quark self-energy insertions D420 and D421.

Run from a checkout or a clean `git archive` of the repository (no network, no private path, no third-party module):
    python3 -B -I verify.py            # all checks and negative controls; compares with results.json; exit code 0 = pass
    python3 -B -I verify.py --write    # regenerate results.json (release steward only)

Checks:
  manifest               sha256 of every package file against MANIFEST.sha256; no unlisted or missing file
  pins                   every byte-exact producer / review file has the sha256 its record cites; every file listed in
                         fixtures/provenance.json has its sha256; the record extracts name the pinned records; each review
                         names its producer record's sha256; the D420/D421 follow-up is pinned (1bbaa52f...)
  selection              the 10 graphs and their stable ids agree across the records, the release values and the release
                         table; cell qqbar-two_loop_born-0; status release with label; previous status not_started
  structure              10 graphs x 4 orders x every component x [Re, Im, aRe, aIm], finite, allowances > 0
  sums_and_colour        transfers: total = metric + longW (values and allowances), colour C_X = 6 C_Q exactly (7 or -2);
                         D420/D421: total_with_colour = colour x total (allowance |colour| x), colour 28/9 and -8/9 =
                         C_F x C_Q / T_F of the one-loop host, census colour exactly half
  release_rule           every released number equals the producer's record (no value or allowance changed)
  transfer_relation      the 8 transfers recomputed here from the shipped released host values (byte-exact copy of the
                         D107-D110 release) with the exact rho series: equal to the released values and allowances
  analytic_zero          transfers: longitudinal eps^-3 allowance = 2|value| exactly, and the reviewer's direct value there
                         is exactly 0
  precision_label        D420/D421: per-order relative allowance equals the producer's and is <= 5.0e-4 (D420), <= 4.6e-4 (D421)
  independent_transfers  each transfer against the reviewer's accepted direct run (byte-exact compare files): |direct -
                         released| <= a + 3 sigma for every part, order, Re/Im; worst |d|/a (non-zero entries) 0.49; the
                         disclosed biased run d2/D053 fails as the review says, and is not used
  independent_D420_D421  the reviewer's values (about 1e3 x more precise) against the released ones: |d| <= a + 3 sigma for
                         every order, Re/Im; max |d|/a 0.241 (D420) and 0.156 (D421); reviewer's eps^-4 exactly 0
  review_files           the reviewer's compare files hold the same released and reviewer numbers as the record extracts
  leading_pole           D420/D421 eps^-3: the producer's value within its allowance of the analytic pole; the reviewer's
                         within 3 sigma + 1e-8 relative (the post-hoc replacement calibration)
  calibration_disclosed  the reviewer's pre-registered nu = 1 calibration failed (reproduced from the compare file); the
                         stated diagnosis |R| = 3.0000 x 16 pi^2 x |analytic D420 eps^-3| holds to 1e-6
  hygiene                no private path, account label or e-mail in any package file (gzip files decompressed)
  readme                 every graph name and every required statement appears in README.md
Negative controls (in memory; each must make its named check fail, and only for the stated reason):
  corrupt_one_value, flip_sign_of_one_graph, substitute_reviewer_values, wrong_colour, widen_precision_allowance,
  F1_allowance_dropped, alter_one_producer_byte, alter_one_reviewer_value
"""
import argparse
import copy
import gzip
import hashlib
import json
import math
import re
import sys
from fractions import Fraction as F
from pathlib import Path

HERE = Path(__file__).resolve().parent
RECORDS = {"producer_transfers": "70a228570eb7f376f04bbf9ff4276903977ae1017ae74b1337eefdb88c8b80f6",
           "review_transfers": "28e0f9e4e74bfaf069c87ce704915574ac6d00f139c02d757edfd36bb8d80917",
           "producer_D420_D421": "5c489f5ba32745107630b5d2f40b5d7255ad3ddbaeeb16a52809977e6f87cf02",
           "review_D420_D421": "42cd11f940a4f81a5ee9901e5e9c048fdf5aa0ec88911c3044984286b937147b"}
FOLLOWUP = "1bbaa52fb9f4b1d3210b58edfa7dcc2f69d5e0358e185ca40fbe8da661a7346c"
CELL = "qqbar-two_loop_born-0"
T8 = ["D053", "D054", "D055", "D056", "D139", "D140", "D141", "D142"]
Q2 = ["D420", "D421"]
G10 = T8 + Q2
ORD = ["-3", "-2", "-1", "0"]
IDS = {"D053": "9bffbbda8d802ee41aecd343ad72d567", "D054": "aff01bb529b2333ea225eac7e63eb05d",
       "D055": "1a7b95d36dc8726a1a4403ebf9d0efcd", "D056": "2800a2ee8def4de81c30ec65e5d1f227",
       "D139": "8f56bb4409a0005e53f05a0697b3e371", "D140": "ce1abf92fd30204872570269fca5ba9f",
       "D141": "20e83e90f650e2f6f95838a9016da091", "D142": "50c4d3f87ef7dd842161615acf117b1b",
       "D420": "53fa2f91e5933460c4cbdaa350365763", "D421": "0321c212a8479fc42aab5a11fe605b67"}
HOSTS = {"D053": "D107", "D054": "D108", "D055": "D109", "D056": "D110", "D139": "D107", "D140": "D108", "D141": "D109",
         "D142": "D110", "D420": "D107", "D421": "D108"}
COLOUR = {g: F(7) if HOSTS[g] in ("D107", "D110") else F(-2) for g in T8} | {"D420": F(28, 9), "D421": F(-8, 9)}
CENSUS = {"D420": F(14, 9), "D421": F(-4, 9)}
HOST_COLOUR = {"D107": F(7, 6), "D108": F(-1, 3), "D109": F(-1, 3), "D110": F(7, 6)}
REL_CAP = {"D420": 5.0e-4, "D421": 4.6e-4}
C_F, T_F = F(4, 3), F(1, 2)
TCOMP = ["metric_with_colour", "longW_with_colour", "total_with_colour"]
QCOMP = ["total", "total_with_colour"]
PART = {"metric": "metric_with_colour", "longW": "longW_with_colour", "total": "total_with_colour"}


def geo(c0, c1, n=4):
    """(c0 + c1 eps)/(1 - eps) as a series to eps^(n-1)"""
    return [F(c0) if k == 0 else F(c0) + F(c1) for k in range(n)]


# the public bubble relation (WP5 conventions): rho = C_A/T_F x (bubble / light-quark bubble), exact in D = 4 - 2 eps
RHO = {"gluon": {"metric": [x * F(-3, 8) for x in geo(19, -12)], "longW": [x * F(-3, 4) for x in geo(11, -7)]},
       "ghost": {"metric": [x * F(-3, 8) for x in geo(1, 0)], "longW": [F(3, 4), F(0), F(0), F(0)]}}
REVIEWER = "Claude Opus 5.5, fresh context, independent account"
README_STATEMENTS = [
    REVIEWER, "GAUGE-DEPENDENT SUBSET", "archived 500 GeV", "μ² = 1 GeV²", "ε⁻³", "ε⁰", "release with label", "precision label",
    "5.0e-4", "4.6e-4", "28/9", "−8/9", "14/9", "−4/9", "exactly half", "7/12", "7/2", "estimate, not a bound",
    "T0", "C1 is not a new reference", "C4 is a code path", "written after", "Cheng–Wu", "N = 3 × 10⁵", "N = 10⁶",
    "pre-registered calibration failed", "post hoc", "partly independent", "kernel × one-loop", "about 40 lines",
    "drives an existing library", "within the rules", "not substituted", "independent route", "0.49", "0.241", "0.156",
    "2|value|", "analytically zero", "not_started", "complete", "redaction", "1bbaa52f",
]
PRIV_RE = re.compile(rb"/shared/|/home/|/common/|/tmp/|~/|vhirschi|claude-account|native-campaign|checks/|"
                     rb"(?<![A-Za-z0-9])(CC|OO|JJ|QQ|LL|HH|MM|AA|EE|PP|FF|DD|Neon)(?![A-Za-z0-9])|@[A-Za-z]")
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


def frac(s):
    return F(s)


class Ctx:
    def __init__(self):
        self.vals = json.loads(raw("fixtures/release-values.json"))["graphs"]
        self.table = json.loads(raw("fixtures/release-table.json"))
        self.prov = json.loads(raw("fixtures/provenance.json"))
        self.records = {k: json.loads(raw(f"fixtures/records/{k}.json")) for k in RECORDS}
        self.pa = self.records["producer_transfers"]["record"]
        self.ra = self.records["review_transfers"]["record"]
        self.pb = self.records["producer_D420_D421"]["record"]
        self.rb = self.records["review_D420_D421"]["record"]
        self.files = {k: {f: raw(p) for f, p in self.prov["cited_files"][k]["shipped_byte_exact"].items()} for k in RECORDS}
        self.hosts = json.loads(raw("producer/runs/v5/release-values-c4f8872.json"))["graphs"]
        runs = json.loads(raw("review-transfers/out/compare-d1-d2.json")) | json.loads(raw("review-transfers/out/compare-d3.json"))
        self.runs = runs
        self.cmp4 = json.loads(raw("review-D420-D421/out/compare4-final.redacted.json"))
        self.mine = {g: self.rb["graphs"][g]["reviewer_value_colour_stripped"] for g in Q2}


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


def check_pins(ctx, out, files=None):
    files = ctx.files if files is None else files
    bad, n = [], 0
    for k, h in RECORDS.items():
        n += 1
        if ctx.records[k]["source_record"]["sha256"] != h or ctx.prov["records_sha256"][k] != h:
            bad.append("record " + k)
    for rv, pk in (("review_transfers", "producer_transfers"), ("review_D420_D421", "producer_D420_D421")):
        n += 1
        if ctx.records[rv]["record"]["subject"]["sha256"] != RECORDS[pk]:
            bad.append("subject of " + rv)
    n += 2
    if ctx.rb["preregistration"]["followup_sha256"] != FOLLOWUP or ctx.prov["pinned_followup"]["sha256"] != FOLLOWUP:
        bad.append("follow-up pin")
    if not raw(ctx.prov["pinned_followup"]["shipped_redacted"]).decode().startswith(
            "# Redacted copy of the reviewer's file PREREGISTER-followup.txt (sha256 of the original: %s)" % FOLLOWUP):
        bad.append("follow-up redacted copy")
    by_path = {}
    for k in RECORDS:
        cited = ctx.records[k]["record"]["files"]
        for f, b in sorted(files[k].items()):
            n += 1
            if sha(b) != cited[f]:
                bad.append(k + ":" + ctx.prov["cited_files"][k]["shipped_byte_exact"][f])
            by_path[ctx.prov["cited_files"][k]["shipped_byte_exact"][f]] = b
        if set(cited) != set(ctx.prov["cited_files"][k]["shipped_byte_exact"]) | set(ctx.prov["cited_files"][k]["kept_privately"]):
            bad.append("file list " + k)
    for rel, h in ctx.prov["files_sha256"].items():
        n += 1
        b = by_path.get(rel, by_path.get(rel + ".gz"))
        if sha(b if b is not None else raw(rel)) != h:
            bad.append(rel)
    out["pins"] = {"pass": not bad, "compared": n,
                   "measured": {"byte_exact_files": {k: len(v) for k, v in files.items()},
                                "kept_privately": {k: len(ctx.prov["cited_files"][k]["kept_privately"]) for k in RECORDS},
                                "shipped_redacted": sorted(p for k in RECORDS for p in ctx.prov["cited_files"][k]["shipped_redacted"].values()),
                                "followup_sha256": FOLLOWUP, "mismatches": sorted(set(bad))}}
    return sorted(set(bad))


def check_selection(ctx, out):
    bad = []
    sets = {"producer transfers": sorted(ctx.pa["graphs"]), "producer D420/D421": sorted(ctx.pb["graphs"]),
            "review transfers": sorted(ctx.ra["release_table"]), "review D420/D421": sorted(ctx.rb["graphs"])}
    if sets["producer transfers"] != T8 or sets["review transfers"] != T8:
        bad.append("transfer set")
    if sets["producer D420/D421"] != Q2 or sets["review D420/D421"] != Q2:
        bad.append("D420/D421 set")
    if sorted(ctx.vals) != sorted(G10) or [r["graph"] for r in ctx.table["graphs"]] != G10:
        bad.append("release set")
    for r in ctx.table["graphs"]:
        g = r["graph"]
        src = ctx.pa["graphs"][g] if g in T8 else ctx.pb["graphs"][g]
        ids = {r["stable_id"], ctx.vals[g]["stable_id"], src["stable_id"], IDS[g]}
        if g in Q2:
            ids.add(ctx.rb["graphs"][g]["identity"]["stable_id"])
        if len(ids) != 1 or not re.fullmatch(r"[0-9a-f]{32}", r["stable_id"]):
            bad.append((g, "id"))
        if not (r["cell"] == ctx.vals[g]["cell"] == src["cell"] == CELL):
            bad.append((g, "cell"))
        want_kind = "release-with-label" if g in T8 else "precision-label"
        if r["status"] != "release with label" or r["label_kind"] != want_kind or r["previous_dashboard_status"] != "not_started" \
                or r["dashboard_status"] != "complete":
            bad.append((g, "status"))
        host = ctx.pa["graphs"][g]["host"] if g in T8 else ctx.pb["graphs"][g]["one_loop_diagram_at_nu1"]
        if host != HOSTS[g] or r["host"] != HOSTS[g]:
            bad.append((g, "host"))
    if ctx.table["counts"] != {"release": 0, "release with label": 10, "withhold": 0}:
        bad.append("counts")
    if ctx.ra["release_table_counts"] != {"release": 0, "release_with_label": 8, "withhold": 0} or \
            any(ctx.ra["release_table"][g]["decision"] != "release-with-label" for g in T8):
        bad.append("review transfers decisions")
    if ctx.rb["verdict_per_graph"] != {g: "pass-with-precision-label" for g in Q2}:
        bad.append("review D420/D421 verdicts")
    out["selection"] = {"pass": not bad, "compared": 10 * 6 + 4,
                        "measured": {"graphs": G10, "cell": CELL, "failures": [list(x) if isinstance(x, tuple) else x for x in bad]}}


def check_structure(ctx, out):
    bad, n = [], 0
    for g in G10:
        for o in ORD:
            for c in (TCOMP if g in T8 else QCOMP):
                x = ctx.vals[g]["orders"][o][c]
                n += 4
                if len(x) != 4 or not all(isinstance(v, float) and math.isfinite(v) for v in x) or x[2] <= 0 or x[3] <= 0:
                    bad.append((g, o, c))
    out["structure"] = {"pass": not bad, "compared": n, "measured": {"failures": [list(x) for x in bad]}}


def check_sums_and_colour(ctx, out, vals=None):
    vals = ctx.vals if vals is None else vals
    bad, n = [], 0
    for g in T8:
        cq = F(vals[g]["host_colour"]).limit_denominator(12)
        n += 2
        if cq != HOST_COLOUR[HOSTS[g]] or 6 * cq != COLOUR[g] or frac(vals[g]["colour"]) != COLOUR[g]:
            bad.append((g, "colour"))
        if abs(ctx.ra["colour"]["per_graph"][g]["C_X"] - float(COLOUR[g])) > 1e-12:
            bad.append((g, "review colour"))
        for o in ORD:
            d = vals[g]["orders"][o]
            for i in range(4):
                n += 1
                if d["metric_with_colour"][i] + d["longW_with_colour"][i] != d["total_with_colour"][i]:
                    bad.append((g, o, i))
    for g in Q2:
        col = frac(vals[g]["colour"])
        cen = frac(vals[g]["census_colour"])
        rcol = ctx.rb["graphs"][g]["colour"]
        n += 3
        if col != COLOUR[g] or col != C_F * HOST_COLOUR[HOSTS[g]] / T_F:
            bad.append((g, "colour"))
        if cen != CENSUS[g] or 2 * cen != COLOUR[g] or frac(rcol["census_colour_exact_SU3"]) != CENSUS[g] or frac(rcol["release"]) != COLOUR[g]:
            bad.append((g, "census"))
        if frac(ctx.pb["graphs"][g]["colour_release"]) != COLOUR[g]:
            bad.append((g, "producer colour"))
        c = float(col)
        for o in ORD:
            t, w = vals[g]["orders"][o]["total"], vals[g]["orders"][o]["total_with_colour"]
            for i in (0, 1):
                n += 1
                if abs(c * t[i] - w[i]) > 1e-15 * abs(w[i]):
                    bad.append((g, o, i))
            for i in (2, 3):
                n += 1
                if abs(abs(c) * t[i] - w[i]) > 1e-15 * w[i]:
                    bad.append((g, o, i))
    out["sums_and_colour"] = {"pass": not bad, "compared": n,
                              "measured": {"colour": {g: vals[g]["colour"] for g in G10},
                                           "census_colour": {g: vals[g]["census_colour"] for g in Q2},
                                           "rule": "transfers C_X = 6 C_Q (C_A/T_F inside rho); D420/D421 colour = C_F C_Q/T_F = 2 x census",
                                           "failures": [list(x) for x in bad]}}
    return sorted({x[0] for x in bad})


def check_release_rule(ctx, out, vals=None):
    vals = ctx.vals if vals is None else vals
    bad, n = [], 0
    for g in T8:
        p = ctx.pa["graphs"][g]
        if vals[g]["host_colour"] != p["host_colour_released"]:
            bad.append((g, "host_colour"))
        for o in ORD:
            for part, c in PART.items():
                n += 4
                if vals[g]["orders"][o][c] != p["values_with_colour"][part][o]:
                    bad.append((g, o, c))
    for g in Q2:
        p = ctx.pb["graphs"][g]
        if vals[g]["rel_allowance_per_order"] != p["rel_allowance_per_order"]:
            bad.append((g, "rel_allowance_per_order"))
        for o in ORD:
            n += 8
            if vals[g]["orders"][o]["total"] != p["values_colour_stripped"][o]:
                bad.append((g, o, "total"))
            if vals[g]["orders"][o]["total_with_colour"] != p["values_with_colour"][o]:
                bad.append((g, o, "total_with_colour"))
    out["release_rule"] = {"pass": not bad, "compared": n,
                           "measured": {"rule": "every value and allowance as the producer's record; nothing changed",
                                        "failures": [list(x) for x in bad]}}
    return sorted({x[0] for x in bad})


def transfer(hq, kind, part, col):
    res = {}
    for n in range(-3, 1):
        v, a = [0.0, 0.0], [0.0, 0.0]
        for j in range(0, n + 4):
            x = hq["orders"][str(n - j)][part]
            r = float(RHO[kind][part][j]) * col
            v[0] += r * x[0]
            v[1] += r * x[1]
            a[0] += abs(r) * x[2]
            a[1] += abs(r) * x[3]
        res[str(n)] = [v[0], v[1], a[0], a[1]]
    return res


def check_transfer_relation(ctx, out, vals=None):
    vals = ctx.vals if vals is None else vals
    bad, n, worst = [], 0, 0.0
    for g in T8:
        q = HOSTS[g]
        hq = ctx.hosts[q]
        if hq["stable_id"] != vals[g]["host_stable_id"] or hq["colour"] != vals[g]["host_colour"]:
            bad.append((g, "host"))
        kind = "ghost" if vals[g]["bubble"].startswith("ghost") else "gluon"
        parts = {p: transfer(hq, kind, p, hq["colour"]) for p in ("metric", "longW")}
        parts["total"] = {o: [parts["metric"][o][i] + parts["longW"][o][i] for i in range(4)] for o in ORD}
        for o in ORD:
            for p, c in PART.items():
                mine, rel = parts[p][o], vals[g]["orders"][o][c]
                for i in range(4):
                    n += 1
                    d = abs(mine[i] - rel[i]) / max(abs(mine[i]), 1e-300)
                    worst = max(worst, d if abs(mine[i]) > 0 else abs(rel[i]))
                    if d > 1e-15:
                        bad.append((g, o, c, i))
    sib = HERE.parent / "qqbar-nl1-penta-bubbles" / "fixtures" / "release-values.json"
    host_file = raw("producer/runs/v5/release-values-c4f8872.json")
    sib_state = ("identical" if sib.read_bytes() == host_file else "DIFFERENT") if sib.is_file() else "not present (package checked alone)"
    if sib_state == "DIFFERENT":
        bad.append(("host file", "differs from the released package"))
    keys = sorted({x[0] for x in bad})
    out["transfer_relation"] = {"pass": not bad, "compared": n,
                                "measured": {"relation": "V_X^P[n] = C_Q sum_j rho_P[j] V_Q^P[n-j], a_X^P[n] = |C_Q| sum_j |rho_P[j]| a_Q^P[n-j]; "
                                                         "total = metric + longW",
                                             "host_values": "producer/runs/v5/release-values-c4f8872.json (sha256 %s)" % sha(host_file),
                                             "released_host_package_file": sib_state,
                                             "worst_rel_diff": worst, "failing_graphs": keys}}
    return keys


def run_for(ctx, g):
    return ctx.runs[ctx.ra["release_table"][g]["D_run"]]


def check_analytic_zero(ctx, out, vals=None):
    vals = ctx.vals if vals is None else vals
    bad = []
    for g in T8:
        x = vals[g]["orders"]["-3"]["longW_with_colour"]
        if x[2] != 2 * abs(x[0]) or x[3] != 2 * abs(x[1]):
            bad.append((g, "allowance"))
        d = [r["direct"] for r in run_for(ctx, g)["rows"] if r["part"] == "longW" and r["order"] == -3]
        if d != [0.0, 0.0]:
            bad.append((g, "direct"))
        fe = ctx.ra["A_allowances"]["F1_entries"][g]
        if fe["value"] != x[:2] or fe["allowance"] != x[2:] or not fe["covers_zero"]:
            bad.append((g, "review F1 entry"))
    out["analytic_zero"] = {"pass": not bad, "compared": 8 * 3,
                            "measured": {"what": "longitudinal eps^-3 of every transfer: analytically zero; shipped value is propagated host noise",
                                         "abs_value_max": max(abs(v) for g in T8 for v in vals[g]["orders"]["-3"]["longW_with_colour"][:2]),
                                         "reviewer_direct": "exactly 0 (Re, Im) for all eight" if not any(b[1] == "direct" for b in bad) else "see failures",
                                         "failures": [list(x) for x in bad]}}
    return sorted({x[0] for x in bad})


def check_precision_label(ctx, out, vals=None):
    vals = ctx.vals if vals is None else vals
    bad, worst = [], {}
    for g in Q2:
        rel = {}
        for o in ORD:
            t = vals[g]["orders"][o]["total"]
            rel[o] = max(t[2], t[3]) / max(abs(t[0]), abs(t[1]))
        worst[g] = max(rel.values())
        if rel != vals[g]["rel_allowance_per_order"] or worst[g] > REL_CAP[g]:
            bad.append(g)
        row = next(r for r in ctx.table["graphs"] if r["graph"] == g)
        if row["rel_allowance_cap"] != REL_CAP[g] or ("%.1e" % REL_CAP[g]) not in row["label"]:
            bad.append(g)
    out["precision_label"] = {"pass": not bad, "compared": 2 * 4 + 2,
                              "measured": {"definition": "max(aRe, aIm) / max(|Re|, |Im|) per order, colour stripped",
                                           "max_rel_allowance": {g: float("%.4g" % worst[g]) for g in Q2},
                                           "cap": REL_CAP, "failures": sorted(set(bad))}}
    return sorted(set(bad))


def check_independent_transfers(ctx, out, vals=None):
    vals = ctx.vals if vals is None else vals
    bad, n, worst, used = [], 0, 0.0, {}
    for g in T8:
        run = run_for(ctx, g)
        used[g] = ctx.ra["release_table"][g]["D_run"]
        if run["graph"] != g or run["verdict"] != "PASS" or len(run["rows"]) != 24:
            bad.append((g, "run"))
        for r in run["rows"]:
            x = vals[g]["orders"][str(r["order"])][PART[r["part"]]]
            i = 0 if r["comp"] == "Re" else 1
            n += 1
            d = abs(r["direct"] - x[i])
            if d > x[2 + i] + 3 * r["sigma_direct"]:
                bad.append((g, r["part"], r["order"], r["comp"]))
            if not (r["part"] == "longW" and r["order"] == -3):
                worst = max(worst, d / x[2 + i])
    t = ctx.runs["d2/D053"]
    tension = sorted((r["part"], r["order"], r["comp"]) for r in t["rows"]
                     if abs(r["direct"] - r["transfer"]) > r["a_transfer"] + 3 * r["sigma_direct"])
    ok = not bad and abs(worst - 0.4855) < 5e-5 and t["verdict"] == "TENSION" and tension == [("metric", 0, "Re"), ("total", 0, "Re")] \
        and ctx.ra["D_direct"]["runs"]["d2/D053"]["verdict"] == "TENSION" and used["D053"] == "d3/D053"
    keys = sorted({x[0] for x in bad})
    out["independent_transfers"] = {"pass": ok, "compared": n,
                                    "measured": {"runs_used": used, "max_abs_diff_over_allowance_excluding_analytic_zeros": float("%.4g" % worst),
                                                 "disclosed_biased_run": {"run": "d2/D053 (N = 300007; not used)", "verdict": t["verdict"],
                                                                          "entries_outside_a_plus_3sigma": [list(x) for x in tension]},
                                                 "failing_entries": [list(x) for x in bad]}}
    return keys


def check_independent_D420_D421(ctx, out, vals=None, mine=None):
    vals = ctx.vals if vals is None else vals
    mine = ctx.mine if mine is None else mine
    bad, n, mx = [], 0, {}
    for g in Q2:
        mx[g] = 0.0
        if mine[g]["-4"] != [0.0, 0.0, 0.0, 0.0]:
            bad.append((g, "-4"))
        for o in ORD:
            x, m = vals[g]["orders"][o]["total"], mine[g][o]
            for i in (0, 1):
                n += 1
                d = abs(m[i] - x[i])
                mx[g] = max(mx[g], d / x[2 + i])
                if d > x[2 + i] + 3 * m[2 + i]:
                    bad.append((g, o, ("Re", "Im")[i]))
        if abs(mx[g] - ctx.rb["allowance_test"]["max_r"][g]) > 1e-9 * mx[g]:
            bad.append((g, "max_r"))
    out["independent_D420_D421"] = {"pass": not bad, "compared": n,
                                    "measured": {"max_abs_diff_over_allowance": {g: float("%.4g" % mx[g]) for g in Q2},
                                                 "reviewer_rel_sigma_max": {g: float("%.3g" % max(max(mine[g][o][2], mine[g][o][3]) /
                                                                                                  max(abs(mine[g][o][0]), abs(mine[g][o][1])) for o in ORD)) for g in Q2},
                                                 "failing_entries": [list(x) for x in bad]}}
    return sorted({x[0] for x in bad})


def check_review_files(ctx, out, mine=None):
    mine = ctx.mine if mine is None else mine
    bad, n = [], 0
    for g in Q2:
        c = ctx.cmp4[g]
        for o in ORD + ["-4"]:
            n += 1
            if c["values"][o] != mine[g][o]:
                bad.append((g, o, "values"))
        for r in c["rows"]:
            o, i = str(r["order"]), 0 if r["comp"] == "Re" else 1
            n += 1
            if r["mine"] != mine[g][o][i] or r["sigma_mine"] != mine[g][o][2 + i] or r["qq"] != ctx.pb["graphs"][g]["values_colour_stripped"][o][i] \
                    or r["a_qq"] != ctx.pb["graphs"][g]["values_colour_stripped"][o][2 + i]:
                bad.append((g, o, r["comp"]))
        n += 1
        if c["rows"] != ctx.rb["graphs"][g]["comparison_rows"]:
            bad.append((g, "rows vs record"))
    for g in T8:
        rid = ctx.ra["release_table"][g]["D_run"]
        rows = {(r["part"], r["order"], r["comp"]): r for r in ctx.runs[rid]["rows"]}
        for e in ctx.ra["D_direct"]["runs"][rid]["total_eps0"]:
            r = rows[("total", 0, e["comp"])]
            n += 1
            if (r["direct"], r["sigma_direct"], r["transfer"], r["a_transfer"]) != (e["direct"], e["sigma_direct"], e["transfer"], e["a"]):
                bad.append((g, "total_eps0", e["comp"]))
        for r in ctx.runs[rid]["rows"]:
            n += 1
            p = ctx.pa["graphs"][g]["values_with_colour"][r["part"]][str(r["order"])]
            i = 0 if r["comp"] == "Re" else 1
            if r["transfer"] != p[i] or r["a_transfer"] != p[2 + i]:
                bad.append((g, r["part"], r["order"], r["comp"]))
    keys = sorted({x[0] for x in bad})
    out["review_files"] = {"pass": not bad, "compared": n,
                           "measured": {"files": ["review-D420-D421/out/compare4-final.redacted.json", "review-transfers/out/compare-d1-d2.json.gz",
                                                  "review-transfers/out/compare-d3.json"],
                                        "failures": [list(map(str, x)) for x in bad]}}
    return keys


def check_leading_pole(ctx, out):
    bad, worst = [], 0.0
    for g in Q2:
        c2 = ctx.pb["graphs"][g]["C2"]
        x = ctx.vals[g]["orders"]["-3"]["total"]
        R = c2["R"][0]
        if c2["P"] != x[:2] or abs(x[0] - R) > x[2] or abs(x[1] - c2["R"][1]) > x[3] or not c2["ok"]:
            bad.append((g, "producer"))
        m = ctx.mine[g]["-3"]
        w = abs(m[0] - R)
        worst = max(worst, w / abs(R))
        cal = ctx.rb["graphs"][g]["calibration_em3_vs_analytic"]
        if w > 3 * m[2] + 1e-8 * abs(R) or cal["analytic"] != R or not cal["ok"]:
            bad.append((g, "reviewer"))
    out["leading_pole"] = {"pass": not bad, "compared": 6,
                           "measured": {"reviewer_eps-3_vs_analytic_max_rel": float("%.3g" % worst),
                                        "rule": "producer within its allowance; reviewer |d| <= 3 sigma + 1e-8 relative (post-hoc replacement calibration)",
                                        "failures": bad}}


def check_calibration_disclosed(ctx, out):
    cal = ctx.cmp4["calibration_nu1_D107_vs_producer_C1_R"]
    rows = {(r["order"], r["comp"]): r for r in cal["rows"]}
    failed = sorted(k for k, r in rows.items() if abs(r["mine"] - r["ref"]) > r["tol"])
    R = rows[("-2", "Re")]["ref"]
    an = ctx.rb["graphs"]["D420"]["calibration_em3_vs_analytic"]["analytic"]
    ratio = abs(R) / (16 * math.pi ** 2 * abs(an))
    c1 = ctx.pb["graphs"]["D420"]["C1"]["-2"]["R"][0]
    ok = (cal["ok"] is False and ("-2", "Re") in failed and abs(ratio - 3) < 3e-6 and c1 == R
          and "FAILED" in ctx.rb["failed_or_unmet_first"][0]["item"])
    out["calibration_disclosed"] = {"pass": ok, "compared": len(rows) + 2,
                                    "measured": {"preregistered_calibration": "failed (as disclosed)", "entries_failing": [list(x) for x in failed],
                                                 "R_over_16pi2_analytic_D420_eps-3": float("%.9g" % ratio),
                                                 "R_is_the_producer_C1_reference": c1 == R}}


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
    miss = [x for x in G10 + [IDS[g] for g in G10] if x not in t]
    missn = [x for x in README_STATEMENTS if x not in t]
    out["readme"] = {"pass": not miss and not missn, "compared": 2 * len(G10) + len(README_STATEMENTS),
                     "measured": {"names_or_ids_missing": miss, "statements_missing": missn}}


# ============================================================================================ negative controls
def controls(ctx):
    out = {}
    vals = copy.deepcopy(ctx.vals)
    vals["D141"]["orders"]["0"]["metric_with_colour"][0] *= 1 + 1e-6
    br, bt, bs = check_release_rule(ctx, {}, vals), check_transfer_relation(ctx, {}, vals), check_sums_and_colour(ctx, {}, vals)
    out["corrupt_one_value"] = {"target": ["D141", "eps^0", "metric_with_colour", "Re"], "change": "x (1 + 1e-6)",
                                "check_that_must_fail": "release_rule, transfer_relation and sums_and_colour, for that graph only",
                                "release_rule_graphs": br, "transfer_relation_graphs": bt, "sums_and_colour_graphs": bs,
                                "failed_for_stated_reason": br == ["D141"] and bt == ["D141"] and bs == ["D141"]}
    vals = copy.deepcopy(ctx.vals)
    for o in ORD:
        for c in TCOMP:
            x = vals["D142"]["orders"][o][c]
            x[0], x[1] = -x[0], -x[1]
    bi, bt, bs = check_independent_transfers(ctx, {}, vals), check_transfer_relation(ctx, {}, vals), check_sums_and_colour(ctx, {}, vals)
    out["flip_sign_of_one_graph"] = {"target": "D142", "change": "every value times -1, allowances unchanged",
                                     "check_that_must_fail": "independent_transfers and transfer_relation, for that graph only (sums cannot see it)",
                                     "independent_transfers_graphs": bi, "transfer_relation_graphs": bt,
                                     "failed_for_stated_reason": bi == ["D142"] and bt == ["D142"] and not bs}
    vals = copy.deepcopy(ctx.vals)
    c = float(COLOUR["D420"])
    for o in ORD:
        m = ctx.mine["D420"][o]
        vals["D420"]["orders"][o]["total"][:2] = m[:2]
        vals["D420"]["orders"][o]["total_with_colour"][:2] = [c * m[0], c * m[1]]
    br, bs = check_release_rule(ctx, {}, vals), check_sums_and_colour(ctx, {}, vals)
    out["substitute_reviewer_values"] = {"target": "D420", "change": "the reviewer's (more precise) values in place of the producer's, "
                                                                     "producer's allowances kept, colour applied",
                                         "check_that_must_fail": "release_rule, for that graph only (colour x total still passes: "
                                                                 "only the release rule keeps the producer's values)",
                                         "release_rule_graphs": br, "sums_and_colour_graphs": bs,
                                         "failed_for_stated_reason": br == ["D420"] and not bs}
    vals = copy.deepcopy(ctx.vals)
    vals["D421"]["colour"] = "-4/9"
    bs = check_sums_and_colour(ctx, {}, vals)
    out["wrong_colour"] = {"target": "D421", "change": "colour -4/9 (the census value) instead of -8/9",
                           "check_that_must_fail": "sums_and_colour (colour and colour x total), for that graph only",
                           "sums_and_colour_graphs": bs, "failed_for_stated_reason": bs == ["D421"]}
    vals = copy.deepcopy(ctx.vals)
    vals["D420"]["orders"]["0"]["total"][3] *= 1.01
    bp, br = check_precision_label(ctx, {}, vals), check_release_rule(ctx, {}, vals)
    out["widen_precision_allowance"] = {"target": ["D420", "eps^0", "total", "aIm"], "change": "x 1.01 (relative allowance 5.04e-4 > 5.0e-4)",
                                        "check_that_must_fail": "precision_label and release_rule, for that graph only",
                                        "precision_label_graphs": bp, "release_rule_graphs": br,
                                        "failed_for_stated_reason": bp == ["D420"] and br == ["D420"]}
    vals = copy.deepcopy(ctx.vals)
    vals["D139"]["orders"]["-3"]["longW_with_colour"][2:] = [1e-40, 1e-40]
    ba, br = check_analytic_zero(ctx, {}, vals), check_release_rule(ctx, {}, vals)
    out["F1_allowance_dropped"] = {"target": ["D139", "eps^-3", "longW_with_colour", "aRe, aIm"], "change": "1e-40 instead of 2|value|",
                                   "check_that_must_fail": "analytic_zero and release_rule, for that graph only",
                                   "analytic_zero_graphs": ba, "release_rule_graphs": br,
                                   "failed_for_stated_reason": ba == ["D139"] and br == ["D139"]}
    files = copy.copy(ctx.files)
    k = "producer_transfers"
    files[k] = dict(files[k])
    f = next(f for f, p in ctx.prov["cited_files"][k]["shipped_byte_exact"].items() if p == "producer/runs/v5/transfer-v5b.json")
    b = files[k][f]
    files[k][f] = b[:-2] + bytes([b[-2] ^ 1]) + b[-1:]
    bp = check_pins(ctx, {}, files)
    out["alter_one_producer_byte"] = {"target": "producer/runs/v5/transfer-v5b.json", "check_that_must_fail": "pins, for that file only",
                                      "failures": bp,
                                      "failed_for_stated_reason": bp == sorted({"producer/runs/v5/transfer-v5b.json", k + ":producer/runs/v5/transfer-v5b.json"})}
    mine = copy.deepcopy(ctx.mine)
    mine["D421"]["0"][0] *= 1 + 1e-9
    bf = check_review_files(ctx, {}, mine)
    out["alter_one_reviewer_value"] = {"target": ["D421", "eps^0", "Re"], "change": "x (1 + 1e-9) in the record extract's reviewer values",
                                       "check_that_must_fail": "review_files, for that graph only",
                                       "failures": bf, "failed_for_stated_reason": bf == ["D421"]}
    return out


def run():
    ctx = Ctx()
    out = {}
    for f in (check_manifest, check_pins, check_selection, check_structure, check_sums_and_colour, check_release_rule,
              check_transfer_relation, check_analytic_zero, check_precision_label, check_independent_transfers,
              check_independent_D420_D421, check_review_files, check_leading_pole, check_calibration_disclosed, check_hygiene,
              check_readme):
        f(ctx, out)
    ctl = controls(ctx)
    return {"schema": "qqbar-nl0-wp6-pentagon-bubbles/results/1",
            "package": "q qbar n_l^0 WP6 pentagon-host bubbles: D053-D056, D139-D142 (relation transfers), D420, D421 (GAUGE-DEPENDENT SUBSET)",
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
        print("%-22s %s  %s" % (k, "PASS" if v["pass"] else "FAIL", json.dumps(v.get("measured", ""), ensure_ascii=False)[:150]))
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
