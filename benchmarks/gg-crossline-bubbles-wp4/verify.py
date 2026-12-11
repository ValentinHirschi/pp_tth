#!/usr/bin/env python3
"""Standard-library verifier of the gg cross-line bubble insertions, WP4 (72 graphs): two-loop g g -> t tbar H graphs
in which a light-quark, ghost or gluon loop dresses a massless gluon line of a one-loop host with a three-gluon vertex
in the loop (16 fixed families, 24 light-quark hosts, each with its ghost-loop and gluon-loop partner).

Run from a checkout or a clean `git archive` of the repository (no network, no private path, no third-party module):
    python3 -B -I verify.py            # all checks and negative controls; compares with results.json; exit code 0 = pass
    python3 -B -I verify.py --write    # regenerate results.json (release steward only)

Checks:
  manifest          sha256 of every package file against MANIFEST.sha256; no unlisted or missing file
  pins              every shipped producer file (decompressed) has the sha256 of the producer record; every shipped
                    reviewer file has the sha256 of the review record; the two redacted reviewer documents name the
                    pinned source sha256; the pilot README has the pilot record's sha256; the record extracts name the
                    pinned full-record sha256s; commit and production binary sha256 agree with the producer record; the
                    kernel source in this checkout has the sha256 of the production binary commit
  ids_cells         72 graphs, one 32-hex stable id each, unique, equal to the producer's plan (24 hosts, each with a
                    ghost-loop and a gluon-loop partner); cells 48 gg-two_loop_born-0 / 24 gg-two_loop_born-1, equal to
                    the reviewer's inventory; previous status not_started for all 72
  structure         values.json: 72 graphs x 2 events x 4 charts x 3 parts x eps^-4..eps^0, finite; identical to the
                    primary values in the producer's summary-final.json; quoted u equal to the producer record
  graph_sum         graph part = metric part + longitudinal part, every series
  chart_transport   mu2=1|exp, mu=mt|raw, mu=mt|exp equal exact exp(l eps) transport of mu2=1|raw (l = 2 gamma_E,
                    2 ln m_t^2, 2 ln m_t^2 + 2 gamma_E; m_t = 173.3 / 175 GeV); per graph the worst mismatch relative to the largest
                    coefficient of the target series: <= 1e-12 on every graph without the chart-transport label,
                    > 1e-12 on every graph with it, <= 1.32e-11 overall and <= 1.5% of the graph's quoted u
  bubble_relation   ghost-loop and gluon-loop values follow from the light-quark host's metric and longitudinal parts
                    by the bubble relation (exact rational coefficients in D = 4 - 2 eps), <= 1e-12 of the largest
                    coefficient
  x943_zero         the longitudinal part is identically zero for the 24 graphs of cross family X943a7fd494 and
                    non-zero for the other 48; the reviewer's unreduced route C gives |longitudinal| <= 1e-12 of the
                    metric scale on its two sampled X943a7fd494 hosts
  route_c           the reviewer's independent route C values (12 hosts, 36 graphs, both events), turned into the
                    three bubbles and four charts here, agree with the released values within the quoted u
                    (d <= u for every graph; same sign at the leading order of every series); d_max reproduces the
                    review's table
  release_table     10 release / 62 release with label / 0 withheld (the reviewer's recommended column); every graph
                    released in all four charts; labels exactly where their rules put them (chart-transport text
                    verbatim; single-route on the 15 unsampled graphs with a single-route metric part; the A-direct
                    note on D0387; the conservative-uncertainty note on the D0470 family); agrees with the review record
  c4_statement      the C4 finding recomputed from the reviewer's c4.json: graphs whose A-direct spreads exceed the
                    quoted u (beyond 1e-8 relative), the largest ratio, how many of them route C sampled
  hygiene           no private path, account label or e-mail in any package file (gzip files decompressed)
  readme            every graph name and every required statement appears in README.md
  review_addendum   review/addendum-20261211 (two later records of the same reviewer): every file has the sha256 in
                    index.json; the extracts name the pinned full-record sha256s and the reviewer line; the
                    supplement's 36 graphs are exactly the 36 graphs route C had not sampled, with cell, host,
                    release decision and released u equal to graphs.json; every one agrees in sign and within the
                    released u (d/u = d_max/u, max <= 0.13); the 15 single-route graphs are among them; counts,
                    X943a7fd494 host coverage (8 of 8) and graph coverage (72 of 72) recomputed; the erratum's
                    c5.events reconciliation (rotation about the beam axis, momenta to <= 1e-12 GeV, invariants
                    unchanged, 1 TeV identical); no value or label changed
Negative controls (in memory; each must make the named checks fail, and only for the stated reason):
  flip_sign_of_one_graph, perturb_one_chart_value_above_tolerance, mark_one_labelled_graph_released, alter_one_u,
  make_one_x943_longitudinal_nonzero, alter_one_producer_byte, alter_one_addendum_byte,
  mark_one_supplement_graph_disagree
"""
import argparse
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
RECORDS = {"producer": "863d6d592764da0e89b7f970d16034295f1838d72ae7089740a397aa59a68fea",
           "independent-review": "d6d6705f9960c96153a943518ea927d2db9a8e1ca316c396717a846c1e04c3ee",
           "pilot": "2514b6c80e650b1eab56396d24a3683c27574b93308029f9fda345b0ff2b5c74"}
HEAD = "fe34df3325f0ac90d2a7132627cea566b6f75621"
BIN_SHA = "e87a1fa6cb2ea2b9fade9523f0b243cb5847a67686fcd5a988e4ae3ec6aba41a"
RV = "gg-wp4-crossline-review-20261211/"
REVIEWER = "Claude Opus 5.5, fresh context, independent account"
CHART_LABEL = ("μ=m_t and exp charts match exact transport of the raw chart to ≤ 1.3e-11 of the largest coefficient "
               "(≤ 1.5% of the quoted u); pre-registered 1e-12 missed")
EVENTS = ("archived", "authors1tev")
CHARTS = ("mu2=1|raw", "mu2=1|exp", "mu=mt|raw", "mu=mt|exp")
PARTS = ("graph", "metric", "longitudinal")
ORD = list(range(-4, 1))
EG = 0.57721566490153286061
X943 = "X943a7fd494"
MT = {"archived": 173.3, "authors1tev": 175.0}   # GeV; the event files carry 173.3 and 175.00000000000017
CELLS = {"gg-two_loop_born-0": 48, "gg-two_loop_born-1": 24}
ADD = "review/addendum-20261211/"
ADDENDUM_RECORDS = {"supplement": "0f6c85a71887b34abf230b958ca9fe41d6d64dca9e0c59808ca2e8beeff9868b",
                    "erratum_1": "b948eeb3772cab27e9276925004d624ab661f1266d2274f0d043cd5185890cc4"}
ADDENDUM_FILES = {"supplement": "supplement/extract.json", "erratum_1": "erratum-1/extract.json"}
README_STATEMENTS = [
    REVIEWER, CHART_LABEL, "10 release", "62 release with label", "0 withheld", "A-reduced variations only", "21 graphs",
    "5.8×", "5.3×", "max d/u 0.89", "identically zero", "24 graphs", "Ward reduction", "unreduced", "2e-20",
    "changed after seeing the data", "compare_c2_v2.py", "hostC.py", "c5_conventions_v2.py", "strict", "−0.9", "−1.3",
    "no code is shared", "graph definitions", "public conventions", "bubble relation", "1.3e-3", "conservative",
    "single-route", "D0387", "a266842", BIN_SHA, "fe34df3", "src/two_loop/crossline", "gg_crossline", "redaction",
    "not_started", "verify.py", "pre-registered",
    "0f6c85a7", "b948eeb3", "72 of 72", "8 of 8", "max d/u 0.13", "−179.865°", "4.9e-13 GeV", "beam axis",
    "No value or label changes", "superseded",
]
PRIV_RE = re.compile(rb"/shared/|/home/|/common/|/tmp/|~/|vhirschi|claude-account|native-campaign|checks/|"
                     rb"\b(CC|OO|JJ|QQ|LL|HH|MM|AA|EE|PP|FF|DD|Neon)\b|@(?!generated\b)[A-Za-z]")
SUFFIX_RE = re.compile(rb"-([A-Za-z0-9]{8})\b")


def sha(b):
    return hashlib.sha256(b).hexdigest()


def private(b):
    if PRIV_RE.search(b):
        return True
    return any(re.search(rb"[a-z]", m) and re.search(rb"[A-Z]", m) and re.search(rb"[0-9]", m) for m in SUFFIX_RE.findall(b))


def raw(rel):
    b = (HERE / rel).read_bytes()
    return gzip.decompress(b) if rel.endswith(".gz") else b


def ser(s):
    assert list(s["orders"]) == ORD, s["orders"]
    return {o: complex(a, b) for o, a, b in zip(s["orders"], s["two_re"], s["two_im"])}


class Ctx:
    def __init__(self):
        self.pins = json.loads(raw("fixtures/pins.json"))
        self.table = json.loads(raw("fixtures/graphs.json"))
        self.values = json.loads(raw("fixtures/values.json"))
        self.rec = {k: json.loads(raw(f"fixtures/records/{k}.extract.json")) for k in RECORDS}
        self.summary = json.loads(raw("producer/runs/summary-final.json.gz"))
        self.plan = json.loads(raw("producer/runs/plan-wp4.json"))
        self.mt = dict(MT)
        self.mt_event_files = {ev: json.loads(raw(f"producer/events/{ev}-b-point.json"))["mt_GeV"] for ev in EVENTS}
        self.rows = {r["graph"]: r for r in self.table["graphs"]}
        self.routec = {}
        for p in sorted((HERE / "review/out").glob("*/D*.json")):
            host, ev, setting = p.stem.split("-")
            self.routec[(host, "archived" if ev == "archived500" else ev, setting)] = json.loads(p.read_bytes())
        self.c4 = json.loads(raw("review/out/c4/c4.json.gz"))


def vals_series(vals, g, ev, ch, part):
    return ser(vals[g][ev][f"{ev}|{ch}"][part])


# ------------------------------------------------------------------ exact bubble-relation series in eps
def pmul(a, b):
    out = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def pdiv_series(num, den, n=8):
    num = num + [Fraction(0)] * n
    out = []
    for k in range(n):
        c = (num[k] - sum(out[j] * den[k - j] for j in range(max(0, k - len(den) + 1), k))) / den[0]
        out.append(c)
    return out


F = Fraction
# c(D) = -2(D-2)/(D-1), D = 4 - 2 eps: numerator and denominator polynomials in eps
C_Q = ([F(-4), F(4)], [F(3), F(-2)])
C_X = {"gluon loop": (([F(19), F(-12)], [F(12), F(-8)]), ([F(22), F(-14)], [F(12), F(-8)])),
       "ghost loop": (([F(1)], [F(12), F(-8)]), ([F(-2), F(2)], [F(12), F(-8)]))}
CA_TF = F(6)


def relation_series(bub):
    """(C_A/T_F) c_X / c as Taylor series in eps, for the metric and the longitudinal part."""
    out = []
    for (nx, dx) in C_X[bub]:
        num = [CA_TF * x for x in pmul(nx, C_Q[1])]
        den = pmul(dx, C_Q[0])
        out.append([float(x) for x in pdiv_series(num, den)])
    return out


REL = {b: relation_series(b) for b in C_X}


def mul(s, t):
    return {n: sum(t[k] * s.get(n - k, 0) for k in range(0, n + 5) if k < len(t)) for n in ORD}


def transport(s, l):
    return {n: sum(l ** k / math.factorial(k) * s.get(n - k, 0) for k in range(0, n + 5)) for n in ORD}


def chart_l(ch, mt):
    mu, ex = ch.startswith("mu=mt"), ch.endswith("exp")
    return (2 * math.log(mt * mt) if mu else 0.0) + (2 * EG if ex else 0.0)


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


def check_pins(ctx, out, override=None):
    bad = []
    P, R = ctx.pins, {k: v["record"] for k, v in ctx.rec.items()}
    for k, h in RECORDS.items():
        if ctx.rec[k]["full_record_sha256"] != h:
            bad.append(f"fixtures/records/{k}.extract.json")
    files_rec = R["producer"]["files_sha256_paths_relative_to_worktree"]
    n = 0
    for rel, meta in P["producer_files"].items():
        b = (override or {}).get(rel) or raw(rel)
        n += 1
        if not (sha(b) == meta["sha256"] == files_rec.get(meta["source"])):
            bad.append(rel)
    for src, meta in P["producer_files_not_shipped"].items():
        n += 1
        if files_rec.get(src) != meta["sha256"]:
            bad.append(src)
    if sorted(set(m["source"] for m in P["producer_files"].values()) | set(P["producer_files_not_shipped"])) != sorted(files_rec):
        bad.append("producer file list")
    ev = R["independent-review"]["evidence_files_sha256"]
    for rel, meta in P["review_files"].items():
        n += 1
        if meta.get("redacted"):
            src = meta["source"]
            pin = ev.get(RV + src) or (R["independent-review"]["preregistration"]["sha256"] if src == "prereg/PREREGISTRATION.md" else None)
            head = raw(rel).decode().splitlines()[0]
            if not (pin and pin == meta["sha256_of_source"] and pin in head):
                bad.append(rel)
        else:
            b = (override or {}).get(rel) or raw(rel)
            if not (sha(b) == meta["sha256"] == ev.get(RV + meta["source"])):
                bad.append(rel)
    for src, meta in P["review_files_not_shipped"].items():
        n += 1
        if ev.get(RV + src) != meta["sha256"]:
            bad.append(src)
    pr = P["pilot_readme"]
    n += 1
    if not (sha(raw(pr["file"])) == pr["sha256"] == R["pilot"]["files_sha256_paths_relative_to_worktree"][pr["source"]]):
        bad.append(pr["file"])
    c = R["producer"]["commits"]
    if not (c["head"] == P["producer_commit"] == HEAD and c["production_binary_sha256"] == P["production_binary_sha256"] == BIN_SHA
            and P["production_binary_commit"].startswith(c["production_binary_commit"])):
        bad.append("commits")
    kern = {}
    for p, h in P["kernel_source_sha256_at_production_binary_commit"].items():
        n += 1
        f = REPO / p
        kern[p] = "match" if f.is_file() and sha(f.read_bytes()) == h else "MISSING OR DIFFERENT"
        if kern[p] != "match":
            bad.append(p)
    if R["independent-review"]["reviewer"] != REVIEWER or R["independent-review"]["subject"]["record_sha256"] != RECORDS["producer"]:
        bad.append("review subject")
    out["pins"] = {"pass": not bad, "compared": n, "measured": {"failures": bad, "kernel_source_in_this_checkout": kern,
                                                                "production_binary_sha256": BIN_SHA}}
    return bad


def check_ids_cells(ctx, out):
    bad = []
    rows = ctx.table["graphs"]
    plan = {}
    for h in ctx.plan["hosts"]:
        plan[h["name"]] = (h["id"], "light-quark loop", h["name"])
        for bub, p in h["partners"].items():
            plan[p["name"]] = (p["id"], bub, h["name"])
    ids = [r["graph_id"] for r in rows]
    if len(rows) != 72 or len(set(ids)) != 72 or not all(re.fullmatch(r"[0-9a-f]{32}", i) for i in ids):
        bad.append("ids")
    if len(ctx.plan["hosts"]) != 24 or any(set(h["partners"]) != {"ghost loop", "gluon loop"} for h in ctx.plan["hosts"]):
        bad.append("plan")
    for r in rows:
        if plan.get(r["graph"]) != (r["graph_id"], r["bubble"], r["host"]):
            bad.append(r["graph"])
    hosts_ids = raw("producer/runs/hosts.ids").decode().split()
    if sorted(hosts_ids) != sorted(r["graph_id"] for r in rows if r["bubble"] == "light-quark loop"):
        bad.append("hosts.ids")
    cells = {c: sum(r["cell"] == c for r in rows) for c in CELLS}
    if cells != CELLS:
        bad.append("cells")
    c1 = ctx.rec["independent-review"]["record"]["c1"]["c_f4d00ab"]["per_graph"]
    if sorted(c1) != sorted(f"{r['graph']}|{r['cell']}" for r in rows):
        bad.append("cells vs review inventory")
    prev = sorted({r["previous_status"] for r in rows})
    if prev != ["not_started"]:
        bad.append("previous status")
    out["ids_cells"] = {"pass": not bad, "compared": len(rows), "measured": {"failures": bad, "cells": cells, "previous_status": prev,
                                                                           "dashboard_snapshot": ctx.table["dashboard_snapshot"]["revision"]}}


def check_structure(ctx, out, vals=None):
    vals = vals if vals is not None else ctx.values["graphs"]
    bad = []
    n = 0
    for g in ctx.rows:
        for ev in EVENTS:
            if sorted(vals[g][ev]) != sorted(f"{ev}|{c}" for c in CHARTS):
                bad.append((g, ev))
                continue
            for ch in CHARTS:
                for part in PARTS:
                    s = vals[g][ev][f"{ev}|{ch}"][part]
                    n += 1
                    if s["orders"] != ORD or not all(math.isfinite(x) for x in s["two_re"] + s["two_im"]):
                        bad.append((g, ev, ch, part))
    summ = {x["graph"]: x for x in ctx.summary["graphs"]}
    same = sorted(vals) == sorted(summ) == sorted(ctx.rows) and all(vals[g] == summ[g]["values_primary_high_resolution_A_reduced"] for g in vals)
    if not same:
        bad.append("values differ from summary-final.json")
    recu = {x["graph"]: x["uncertainty_relative_to_max_coefficient"] for x in ctx.rec["producer"]["record"]["graphs"]}
    ubad = [g for g, r in ctx.rows.items() if r["u_quoted"] != recu[g]]
    bad += ubad
    out["structure"] = {"pass": not bad, "compared": n, "measured": {"failures": bad[:10], "identical_to_summary_final": same,
                                                                    "series": n, "u_mismatch": ubad}}
    return bad


def check_graph_sum(ctx, out, vals=None):
    vals = vals if vals is not None else ctx.values["graphs"]
    worst, at, bad, n = 0.0, None, [], 0
    for g in ctx.rows:
        for ev in EVENTS:
            for ch in CHARTS:
                G, Mt, L = (vals_series(vals, g, ev, ch, p) for p in PARTS)
                S = max(abs(G[o]) for o in ORD)
                r = max(abs(G[o] - Mt[o] - L[o]) for o in ORD) / S
                n += 1
                if r > worst:
                    worst, at = r, [g, ev, ch]
                if r > 1e-12:
                    bad.append((g, ev, ch))
    out["graph_sum"] = {"pass": not bad, "compared": n, "measured": {"worst": worst, "at": at, "tolerance": 1e-12, "failures": bad[:10]}}
    return bad


def transport_mismatch(ctx, vals):
    per, zero = {}, 0
    for g in ctx.rows:
        w = 0.0
        for ev in EVENTS:
            for part in PARTS:
                base = vals_series(vals, g, ev, "mu2=1|raw", part)
                for ch in CHARTS[1:]:
                    tgt = vals_series(vals, g, ev, ch, part)
                    S = max(abs(tgt[o]) for o in ORD)
                    if S == 0:
                        zero += 1
                        S = 1.0
                    tr = transport(base, chart_l(ch, ctx.mt[ev]))
                    w = max(w, max(abs(tr[o] - tgt[o]) for o in ORD) / S)
        per[g] = w
    return per, zero


def check_chart_transport(ctx, out, vals=None, table=None):
    vals = vals if vals is not None else ctx.values["graphs"]
    rows = {r["graph"]: r for r in (table or ctx.table)["graphs"]}
    per, zero = transport_mismatch(ctx, vals)
    bad = []
    for g, m in per.items():
        lab = any(l["kind"] == "chart-transport" and l["text"] == CHART_LABEL for l in rows[g]["labels"])
        if m > 1.32e-11 or m > 0.015 * rows[g]["u_quoted"] or (m > 1e-12) != lab:
            bad.append(g)
        if abs(m - rows[g]["c5b_transport_mismatch"]) > 1e-3 * rows[g]["c5b_transport_mismatch"]:
            bad.append(g + " (review value not reproduced)")
    worst = max(per, key=per.get)
    out["chart_transport"] = {"pass": not bad, "compared": len(per) * 2 * 3 * 3, "measured": {
        "worst": per[worst], "worst_graph": worst, "graphs_above_1e-12": sum(m > 1e-12 for m in per.values()),
        "max_mismatch_over_u": max(per[g] / rows[g]["u_quoted"] for g in per), "identically_zero_targets": zero,
        "failures": sorted(set(bad))}}
    return sorted(set(bad))


def check_bubble_relation(ctx, out, vals=None):
    vals = vals if vals is not None else ctx.values["graphs"]
    hosts = {}
    for r in ctx.rows.values():
        hosts.setdefault(r["host"], {})[r["bubble"]] = r["graph"]
    worst, at, bad, n = 0.0, None, [], 0
    for h, gs in hosts.items():
        q = gs["light-quark loop"]
        for bub in ("ghost loop", "gluon loop"):
            cg, cl = REL[bub]
            g = gs[bub]
            for ev in EVENTS:
                for ch in CHARTS:
                    for part, coef in (("metric", cg), ("longitudinal", cl)):
                        pred = mul(vals_series(vals, q, ev, ch, part), coef)
                        tgt = vals_series(vals, g, ev, ch, part)
                        S = max(abs(tgt[o]) for o in ORD) or 1.0
                        r = max(abs(pred[o] - tgt[o]) for o in ORD) / S
                        n += 1
                        if r > worst:
                            worst, at = r, [g, ev, ch, part]
                        if r > 1e-12:
                            bad.append(g)
    out["bubble_relation"] = {"pass": not bad, "compared": n, "measured": {
        "worst": worst, "at": at, "tolerance": 1e-12, "failures": sorted(set(bad)),
        "coefficients": "(C_A/T_F) c_X/c with c = -2(D-2)/(D-1); gluon c_g = (6D-5)/(4(D-1)), c_L = (7D-6)/(4(D-1)); "
                        "ghost c_g = 1/(4(D-1)), c_L = -(D-2)/(4(D-1))"}}
    return sorted(set(bad))


def check_x943_zero(ctx, out, vals=None):
    vals = vals if vals is not None else ctx.values["graphs"]
    bad, n = [], 0
    for g, r in ctx.rows.items():
        zero = all(vals_series(vals, g, ev, ch, "longitudinal")[o] == 0 for ev in EVENTS for ch in CHARTS for o in ORD)
        n += 1
        if zero != (r["cross_family"] == X943):
            bad.append(g)
    rc = {}
    for (host, ev, setting), d in ctx.routec.items():
        if setting == "nominal" and ctx.rows[host]["cross_family"] == X943:
            lon = max(abs(complex(*v)) for k, v in d["parts"]["long"]["full"].items() if -4 <= int(k) <= 0)
            met = max(abs(complex(*v)) for k, v in d["parts"]["metric"]["full"].items() if -4 <= int(k) <= 0)
            rc[f"{host}|{ev}"] = {"max_abs_longitudinal": lon, "metric_scale": met, "ratio": lon / met}
            if lon > 1e-12 * met:
                bad.append(f"{host}|{ev} route C")
    out["x943_zero"] = {"pass": not bad and len(rc) == 4, "compared": n + len(rc), "measured": {
        "x943_graphs_identically_zero": sum(1 for g, r in ctx.rows.items() if r["cross_family"] == X943 and g not in bad),
        "route_c_unreduced": rc, "failures": bad}}
    return bad


def route_c_d(ctx, vals, rows):
    res = {}
    for g, r in rows.items():
        if not r["sampled_by_route_c"]:
            continue
        setting = r["route_c_setting"]
        dmax, sign_ok, worst_at = 0.0, True, None
        for ev in EVENTS:
            d = ctx.routec[(r["host"], ev, setting)]
            rawp = {p: {int(k): complex(*v) for k, v in d["parts"][p]["full"].items()} for p in ("metric", "long")}
            cg, cl = ([1.0] + [0.0] * 7, [1.0] + [0.0] * 7) if r["bubble"] == "light-quark loop" else REL[r["bubble"]]
            met = mul({**rawp["metric"]}, cg)
            lon = mul({**rawp["long"]}, cl)
            # orders below -4 are absent; mul only needs n >= -4
            for ch in CHARTS:
                l = chart_l(ch, ctx.mt[ev])
                m_, l_ = transport(met, l), transport(lon, l)
                mine = {"metric": m_, "longitudinal": l_, "graph": {o: m_[o] + l_[o] for o in ORD}}
                P = {p: vals_series(vals, g, ev, ch, p) for p in PARTS}
                for part in PARTS:
                    pr = P[part]
                    S = max(abs(pr[o]) for o in ORD) or max(abs(P["graph"][o]) for o in ORD)
                    dd = max(abs(mine[part][o] - pr[o]) for o in ORD) / S
                    if dd > dmax:
                        dmax, worst_at = dd, [ev, ch, part]
                    lead = next((o for o in ORD if abs(pr[o]) > 1e-6 * S), None)
                    if lead is not None:
                        q = mine[part][lead] / pr[lead]
                        if abs(q.real - 1) > 1e-3 or abs(q.imag) > 1e-3:
                            sign_ok = False
        res[g] = {"d_max": dmax, "u": r["u_quoted"], "d_over_u": dmax / r["u_quoted"], "sign_ok": sign_ok, "setting": setting, "worst_at": worst_at}
    return res


def check_route_c(ctx, out, vals=None, table=None):
    vals = vals if vals is not None else ctx.values["graphs"]
    rows = {r["graph"]: r for r in (table or ctx.table)["graphs"]}
    res = route_c_d(ctx, vals, rows)
    bad = []
    for g, x in res.items():
        rep = rows[g]["reviewer_d_max"]
        if not x["sign_ok"] or x["d_max"] > x["u"] or abs(x["d_max"] - rep) > 1e-3 * rep:
            bad.append(g)
    hosts = sorted({rows[g]["host"] for g in res})
    worst = max(res, key=lambda g: res[g]["d_over_u"])
    fam = {g: rows[g]["u_quoted"] / res[g]["d_max"] for g in ("D0470", "D0358", "D0842")}
    out["route_c"] = {"pass": not bad and len(res) == 36 and len(hosts) == 12, "compared": len(res), "measured": {
        "graphs": len(res), "hosts": hosts, "max_d_over_u": res[worst]["d_over_u"], "at": worst,
        "max_d": max(x["d_max"] for x in res.values()), "D0470_family_u_over_d": fam, "failures": bad,
        "per_graph": {g: {k: x[k] for k in ("d_max", "d_over_u", "sign_ok", "setting")} for g, x in sorted(res.items())}}}
    return bad


def expected_labels(r):
    kinds = []
    if r["c5b_transport_mismatch"] > 1e-12:
        kinds.append("chart-transport")
    if r["metric_part_production"].startswith("single-route") and not r["sampled_by_route_c"]:
        kinds.append("single-route")
    if r["graph"] == "D0387":
        kinds.append("a-direct-spread")
    if r["u_quoted"] > 1e-4:
        kinds.append("uncertainty-conservative")
    return sorted(kinds)


def check_release_table(ctx, out, table=None):
    table = table or ctx.table
    rows = table["graphs"]
    rv = {x["graph"]: x for x in ctx.rec["independent-review"]["record"]["release_table"]}
    bad = []
    for r in rows:
        kinds = sorted(l["kind"] for l in r["labels"])
        segs = [s.strip() for s in (rv[r["graph"]]["recommended_label"] or "").split(" ; ") if s.strip()]
        ok = (kinds == expected_labels(r)
              and r["release"] == ("release" if not kinds else "release-with-label") == rv[r["graph"]]["recommended"]
              and r["charts_released"] == list(CHARTS)
              and all((l["text"] == CHART_LABEL and l["reviewer_text"] in segs) if l["kind"] == "chart-transport" else l["text"] in segs
                      for l in r["labels"])
              and len(segs) == len(r["labels"]))
        if not ok:
            bad.append(r["graph"])
    counts = {k: sum(r["release"] == k for r in rows) for k in ("release", "release-with-label", "withhold")}
    lab = {k: sorted(r["graph"] for r in rows if any(l["kind"] == k for l in r["labels"]))
           for k in ("chart-transport", "single-route", "a-direct-spread", "uncertainty-conservative")}
    rc = ctx.rec["independent-review"]["record"]["release_table_counts"]["recommended"]
    if counts != {"release": 10, "release-with-label": 62, "withhold": 0} or rc != {"release-with-label": 62, "release": 10}:
        bad.append("counts")
    out["release_table"] = {"pass": not bad, "compared": len(rows), "measured": {
        "counts": counts, "label_counts": {k: len(v) for k, v in lab.items()}, "single_route": lab["single-route"],
        "a_direct_spread": lab["a-direct-spread"], "uncertainty_conservative": lab["uncertainty-conservative"], "failures": bad}}
    return bad


def check_c4_statement(ctx, out):
    rows = []
    for g, v in ctx.c4.items():
        sp = {k: s["spread"] for k, s in v["spreads"].items() if "A-direct" in k and not k.split("|")[1].startswith("lam4_")}
        if not sp:
            continue
        k = max(sp, key=sp.get)
        rows.append((sp[k] / v["u_quoted"], g, k))
    above = sorted([x for x in rows if x[0] > 1 + 1e-8], reverse=True)
    equal = sorted(g for r, g, _ in rows if 1 < r <= 1 + 1e-8)
    sampled = [g for _, g, _ in above if ctx.rows[g]["sampled_by_route_c"]]
    fam = max(r for r, g, _ in above if g in ("D0470", "D0358", "D0842"))
    m = {"graphs_above_u": len(above), "largest_ratio": above[0][0], "largest_at": [above[0][1], above[0][2]],
         "D0470_family_ratio": fam, "sampled_by_route_c": len(sampled), "unsampled": [g for _, g, _ in above if g not in sampled],
         "spread_equal_to_u_within_1e-8": equal,
         "rule": "max over the producer's A-direct spreads (nominal, high resolution, lambda=12, lambda=4 high resolution, last set; "
                 "not the nominal lambda=4 runs) at both events, divided by the quoted u"}
    ok = len(above) == 21 and round(above[0][0], 1) == 5.8 and above[0][1] == "D0384" and round(fam, 1) == 5.3 and len(sampled) == 20
    out["c4_statement"] = {"pass": ok, "compared": len(rows), "measured": m}


def check_hygiene(ctx, out):
    hits = []
    for p in sorted(HERE.rglob("*")):
        if not p.is_file() or "__pycache__" in p.parts or p.name == "verify.py":
            continue
        b = p.read_bytes()
        if p.suffix == ".gz":
            b = gzip.decompress(b)
        if private(b):
            hits.append(str(p.relative_to(HERE)))
    out["hygiene"] = {"pass": not hits, "compared": len(list(HERE.rglob("*"))), "measured": {"hits": hits}}


def check_readme(ctx, out):
    t = (HERE / "README.md").read_text()
    miss = [n for n in ctx.rows if n not in t]
    missn = [x for x in README_STATEMENTS if x not in t]
    out["readme"] = {"pass": not miss and not missn, "compared": len(ctx.rows) + len(README_STATEMENTS),
                     "measured": {"names_missing": miss, "statements_missing": missn}}


# ============================================================================================ review addendum
def check_review_addendum(ctx, out, override=None):
    """override: {relative path under the addendum directory: bytes} (negative controls only)."""
    bad = []
    n = 0
    ov = override or {}
    get = lambda rel: ov.get(rel) or (HERE / ADD / rel).read_bytes()
    idx = json.loads(get("index.json"))
    for rel, h in idx["files_sha256"].items():
        n += 1
        if sha(get(rel)) != h:
            bad.append(rel)
    if sorted(idx["files_sha256"]) != sorted(ADDENDUM_FILES.values()):
        bad.append("index file list")
    ex = {k: json.loads(get(rel)) for k, rel in ADDENDUM_FILES.items()}
    for k, h in ADDENDUM_RECORDS.items():
        n += 1
        e = ex[k]
        if not (e["source_record"]["sha256"] == h == idx["records"][k]["sha256"] and e["reviewer_line"] == REVIEWER
                and idx["reviewer_line"] == REVIEWER and e["record"]["reviewer"].startswith(REVIEWER)
                and e["record"]["signature"]["signed_by"] == REVIEWER):
            bad.append(f"{k} record pin")
    sup, err = ex["supplement"]["record"], ex["erratum_1"]["record"]
    if not (sup["subject"]["review_record"]["sha256"] == RECORDS["independent-review"]
            == err["erratum_to"]["sha256"] == idx["corrects"]["sha256"]):
        bad.append("corrected record")
    # the supplement: per graph
    rows = ctx.rows
    unsampled = sorted(g for g, r in rows.items() if not r["sampled_by_route_c"])
    pg = {p["graph"]: p for p in sup["per_graph"]}
    if len(pg) != len(sup["per_graph"]) or sorted(pg) != unsampled or len(unsampled) != 36:
        bad.append("supplement graph set")
    dmax = 0.0
    for g, p in sorted(pg.items()):
        n += 1
        r = rows.get(g)
        d_u = p["d_max"] / p["u_released"] if r else math.inf
        ok = (r is not None and p["cell"] == r["cell"] and p["host"] == r["host"] and p["released_as"] == r["release"]
              and p["u_released"] == r["u_quoted"] and abs(d_u - p["d_over_u"]) <= 1e-12 * max(1.0, d_u)
              and p["d_max"] <= p["u_released"] and p["verdict"] == "agree" and p["c2_verdict"] == "PASS"
              and p["sign_ok"] is True and p["beyond_released_u"] is False)
        if not ok:
            bad.append(g)
        dmax = max(dmax, d_u)
    if dmax > 0.13:
        bad.append("supplement max d/u")
    single = sorted(g for g, r in rows.items() if any(l["kind"] == "single-route" for l in r["labels"]))
    agree = sorted(g for g, p in pg.items() if p["verdict"] == "agree")
    c36 = {"agree": len(agree), "disagree": len(pg) - len(agree), "not run": 36 - len(pg)}
    c15 = {"agree": len(set(single) & set(agree)), "disagree": len(set(single) & (set(pg) - set(agree))),
           "not run": len(set(single) - set(pg))}
    if not (c36 == sup["counts_36"] == idx["records"]["supplement"]["counts_36"] == {"agree": 36, "disagree": 0, "not run": 0}
            and c15 == sup["counts_15_single_route_S"] == idx["records"]["supplement"]["counts_15_single_route"]
            == {"agree": 15, "disagree": 0, "not run": 0} and len(single) == 15):
        bad.append("supplement counts")
    x943 = {r["host"] for r in rows.values() if r["cross_family"] == X943}
    x943_cov = {r["host"] for r in rows.values() if r["cross_family"] == X943 and (r["sampled_by_route_c"] or r["graph"] in agree)}
    cover = sum(1 for g, r in rows.items() if r["sampled_by_route_c"] or g in agree)
    if not (len(x943) == 8 and x943_cov == x943 and sup["X943a7fd494_hosts_now_recomputed"].startswith("8 of 8")
            and cover == 72 and sup["coverage_after_supplement"].startswith("72 of 72")):
        bad.append("supplement coverage")
    # the erratum: c5.events
    ev = err["evidence"]
    a = ev["archived"]
    n += 1
    if not (-179.87 < a["azimuth_deg"] < -179.86 and a["max_abs_momentum_diff_GeV_as_recorded"] > 79
            and a["max_abs_momentum_diff_GeV_after_rotation"] <= 1e-12 and a["all_pi_dot_pj_max_rel_diff"] <= 1e-15
            and a["parity_odd_eps_p1_p2_pt_ptb_rel_diff"] <= 1e-13 and a["eps_sign_same"] is True
            and a["masses_GeV"]["mt"] == [MT["archived"]] * 2 and a["masses_GeV"]["mh"][0] == a["masses_GeV"]["mh"][1]
            and ev["authors1tev"]["max_abs_momentum_diff_GeV"] == 0.0 and ev["passed_same_event_up_to_azimuth"] is True
            and err["erratum_to"]["entry"].startswith("c5.events")):
        bad.append("erratum c5.events")
    if not (idx["values_changed"] == 0 and idx["labels_changed"] == 0):
        bad.append("values or labels changed")
    out["review_addendum"] = {"pass": not bad, "compared": n, "measured": {
        "failures": bad, "supplement_graphs": len(pg), "supplement_max_d_over_released_u": dmax,
        "single_route_graphs_recomputed": c15["agree"], "x943_hosts_recomputed": f"{len(x943_cov)} of {len(x943)}",
        "graphs_independently_recomputed": f"{cover} of {len(rows)}",
        "erratum_azimuth_deg": a["azimuth_deg"], "erratum_momentum_diff_after_rotation_GeV": a["max_abs_momentum_diff_GeV_after_rotation"]}}
    return bad


# ============================================================================================ negative controls
def controls(ctx):
    out = {}
    V = ctx.values["graphs"]
    # 1 flip the overall sign of one graph (every value, both events)
    vals = copy.deepcopy(V)
    g = "D0472"
    for ev in EVENTS:
        for ch in vals[g][ev].values():
            for s in ch.values():
                s["two_re"] = [-x for x in s["two_re"]]
                s["two_im"] = [-x for x in s["two_im"]]
    rc, gs, ct = check_route_c(ctx, {}, vals), check_graph_sum(ctx, {}, vals), check_chart_transport(ctx, {}, vals)
    br = check_bubble_relation(ctx, {}, vals)
    out["flip_sign_of_one_graph"] = {
        "target": g, "change": "every value of the graph times -1 (both events, all charts and parts)",
        "check_that_must_fail": "route_c for that graph only, and bubble_relation for its two partners (graph_sum and chart_transport cannot see a sign)",
        "route_c_failures": rc, "bubble_relation_failures": br,
        "failed_for_stated_reason": rc == [g] and br == ["D0356", "D0840"] and not gs and not ct}
    # 2 one chart value perturbed above the transport tolerance (a graph that carries the chart-transport label)
    vals = copy.deepcopy(V)
    g, ev, ch, part, o = "D0478", "archived", "mu=mt|exp", "longitudinal", -1
    s = vals[g][ev][f"{ev}|{ch}"][part]
    S = max(abs(complex(a, b)) for a, b in zip(s["two_re"], s["two_im"]))
    for p in ("graph", part):
        vals[g][ev][f"{ev}|{ch}"][p]["two_re"][ORD.index(o)] += 1e-10 * S
    ct = check_chart_transport(ctx, {}, vals)
    out["perturb_one_chart_value_above_tolerance"] = {
        "target": [g, ev, ch, part + " (and graph part, so that graph = metric + longitudinal still holds)", o],
        "change": "two_re + 1e-10 x the largest coefficient of the series (the chart-transport bound is 1.32e-11)",
        "check_that_must_fail": "chart_transport, for that graph only", "failures": ct,
        "failed_for_stated_reason": g in ct and all(x.split()[0] == g for x in ct) and not check_graph_sum(ctx, {}, vals)}
    # 3 one labelled graph wrongly marked released
    tab = copy.deepcopy(ctx.table)
    g = "D0465"
    r = next(x for x in tab["graphs"] if x["graph"] == g)
    r["release"], r["labels"] = "release", []
    rt, ct = check_release_table(ctx, {}, tab), check_chart_transport(ctx, {}, table=tab)
    out["mark_one_labelled_graph_released"] = {
        "target": g, "change": "release = 'release', labels removed (the graph carries the chart-transport and single-route labels)",
        "check_that_must_fail": "release_table (that graph, and the 10/62 counts) and chart_transport (that graph only)", "release_table_failures": rt,
        "chart_transport_failures": ct, "failed_for_stated_reason": rt == [g, "counts"] and ct == [g]}
    # 4 alter one quoted u (the D0470 conservative uncertainty replaced by a value below the route C agreement)
    tab = copy.deepcopy(ctx.table)
    g = "D0470"
    r = next(x for x in tab["graphs"] if x["graph"] == g)
    r["u_quoted"] = 1e-10
    rc = check_route_c(ctx, {}, table=tab)
    rt = check_release_table(ctx, {}, tab)
    out["alter_one_u"] = {"target": g, "change": "u_quoted 1.3e-3 -> 1e-10", "check_that_must_fail":
                          "route_c (d 5.4e-10 > u) and release_table (the conservative-uncertainty label no longer applies), for that graph only",
                          "route_c_failures": rc, "release_table_failures": rt, "failed_for_stated_reason": rc == [g] and rt == [g]}
    # 5 one X943 longitudinal coefficient made non-zero
    vals = copy.deepcopy(V)
    g = "D0461"
    vals[g]["archived"]["archived|mu2=1|raw"]["longitudinal"]["two_re"][3] = 1e-30
    xz = check_x943_zero(ctx, {}, vals)
    out["make_one_x943_longitudinal_nonzero"] = {"target": [g, "archived", "mu2=1|raw", "longitudinal", -1], "change": "0 -> 1e-30",
                                                 "check_that_must_fail": "x943_zero, for that graph only", "failures": xz,
                                                 "failed_for_stated_reason": xz == [g]}
    # 6 one byte of a shipped producer file changed
    rel = "producer/analyse.py"
    b = raw(rel)
    bp = check_pins(ctx, {}, {rel: b[:-1] + bytes([b[-1] ^ 1])})
    out["alter_one_producer_byte"] = {"target": rel, "check_that_must_fail": "pins, for that file only", "failures": bp,
                                      "failed_for_stated_reason": bp == [rel]}
    # 7 one byte of an addendum file changed
    rel = "supplement/extract.json"
    b = (HERE / ADD / rel).read_bytes()
    ba = check_review_addendum(ctx, {}, {rel: b[:-1] + b" "})
    out["alter_one_addendum_byte"] = {"target": ADD + rel, "change": "final newline -> space (the JSON still parses)",
                                      "check_that_must_fail": "review_addendum, for that file only",
                                      "failures": ba, "failed_for_stated_reason": ba == [rel]}
    # 8 one supplement graph marked as disagreeing (index.json rehashed, so only the content can fail)
    e = json.loads((HERE / ADD / rel).read_bytes())
    g = e["record"]["per_graph"][0]["graph"]
    e["record"]["per_graph"][0]["verdict"] = "disagree"
    eb = (json.dumps(e, indent=1, ensure_ascii=False) + "\n").encode()
    idx = json.loads((HERE / ADD / "index.json").read_bytes())
    idx["files_sha256"][rel] = sha(eb)
    ba = check_review_addendum(ctx, {}, {rel: eb, "index.json": json.dumps(idx).encode()})
    out["mark_one_supplement_graph_disagree"] = {
        "target": [ADD + rel, g], "change": "verdict agree -> disagree, index.json sha256 updated to match",
        "check_that_must_fail": "review_addendum: that graph and the supplement counts (and the coverage it carries)",
        "failures": ba, "failed_for_stated_reason": ba == [g, "supplement counts", "supplement coverage"]}
    return out


# ============================================================================================ main
def run():
    ctx = Ctx()
    out = {}
    check_manifest(ctx, out)
    check_pins(ctx, out)
    check_ids_cells(ctx, out)
    check_structure(ctx, out)
    check_graph_sum(ctx, out)
    check_chart_transport(ctx, out)
    check_bubble_relation(ctx, out)
    check_x943_zero(ctx, out)
    check_route_c(ctx, out)
    check_release_table(ctx, out)
    check_c4_statement(ctx, out)
    check_hygiene(ctx, out)
    check_readme(ctx, out)
    check_review_addendum(ctx, out)
    ctl = controls(ctx)
    return {"schema": "gg-crossline-bubbles-wp4/results/1",
            "package": "gg cross-line bubble insertions, WP4 (72 graphs)",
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
        print("%-16s %s  %s" % (k, "PASS" if v["pass"] else "FAIL", json.dumps(v.get("measured", ""), ensure_ascii=False)[:150]))
    for k, v in res["controls"].items():
        print("control %-40s %s" % (k, "fails as required" if v["failed_for_stated_reason"] else "DID NOT FAIL AS REQUIRED"))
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
