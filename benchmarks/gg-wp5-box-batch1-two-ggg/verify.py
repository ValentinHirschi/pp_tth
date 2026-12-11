#!/usr/bin/env python3
"""Standard-library verifier of the WP5 v5 batch-1 gg box graphs with two three-gluon vertices in the host (family
X4a2ee4496e; 12 graphs, 18 graph-events) of g g -> t tbar H at two loops: 4 light-quark-loop graphs (n_l^1) and 8 ghost-loop
and gluon-loop graphs (n_l^0). Values and uncertainties are the producer's, unchanged; the release table is the reviewer's
binding table of supplement 3; 42 graph-events of the batch are withheld and none of their values ships.

Run from a checkout or a clean `git archive` of the repository (no network, no private path, no third-party module):
    python3 -B -I verify.py            # all checks and negative controls; compares with results.json; exit code 0 = pass
    python3 -B -I verify.py --write    # regenerate results.json (release steward only)

Checks:
  manifest            sha256 of every package file against MANIFEST.sha256; no unlisted or missing file; the listed files are
                      exactly the provenance list plus README.md and verify.py
  pins                the six record copies name the pinned record sha256; every byte-exact copy has the sha256 of its
                      original; every masked or redacted copy names it; every original is the one the producer's record
                      (files_sha256) or a review record (sha256_pins, pre-registration, deviation) cites; provenance hashes
  selection           18 released graph-events (D0159, D0165 at both events; D0160, D0166 at 500 GeV only), equal in the
                      release values, the release table, both binding tables of supplement 3 and the reviewer's comparison;
                      24 released elsewhere (one-ggg package); 42 withheld (18 unconverged 1 TeV, 24 not computed X3e34784514)
  ids_cells           one stable id per graph (32 hex), unique, equal to the producer's, the reviewer's and the dashboard's
                      graph_id; light-quark loop -> gg-two_loop_born-1 (4), ghost and gluon loop -> gg-two_loop_born-0 (8)
  central_values      every released per-graph entry equals the producer's record entry (bit for bit), and every released
                      value and u_abs equals the producer column of the reviewer's comparison
  producer_not_reviewer
                      no released value is the reviewer's value (where the two differ)
  structure           4 charts x 3 parts x eps^-4..eps^0, finite; U_abs = max u_abs; M = max |graph coefficient| over the
                      charts; U_over_M = U_abs / M; max_U_over_M <= 1e-3; graph = metric + longitudinal to 1e-14 M
  chart_transport     mu2=1 exp, mu=mt raw and mu=mt exp equal exact exp(l eps) transport of mu2=1 raw (l = 2 gamma_E,
                      2 ln m_t^2, both; m_t = 173.3 / 175 GeV) to 1e-9 M (M = the graph-event's largest graph coefficient;
                      the near-cancelling mu=mt charts make the chart's own largest coefficient an unsuitable scale)
  bubble_relation     (host sharing) the ghost-loop and gluon-loop graphs of a host equal (C_A/T_F) c_X/c times its
                      light-quark-loop graph, metric and longitudinal parts, as exact series in eps, to 1e-12
  producer_status     the producer's per-chart near-cancellation labels, eps^0 relative uncertainties and status strings
                      recomputed from the released values with the producer's rule; the only flag is the failed sign control
  release_labels      every released row's labels: the near-cancellation labels of the producer's entry, the sign-control
                      note where the producer's sign control failed, the exact route label of its route_label, the
                      archived-only flag where the 1 TeV event is withheld; equal to both binding tables (redaction applied);
                      the per-host-event integration-precision label recomputed from supplement 3's psd_integrations; the
                      review's u-resolution and integration-precision notes as release-wide labels
  review_comparison   the reviewer's comparison recomputed from the released values and the shipped reviewer values
                      (u_mine = 3 err + 1e-12 |mine|, s = hypot(u, u_mine), floor 1e-7 max|mine| per chart and part, PASS
                      Delta <= max(3 s, floor)): every entry, the per-graph-event statistics, the sign test, the table's max
                      Delta/s, the u audit and all 42 controls (flipped and mixed three-gluon vertex, wrong host, wrong relation)
  withheld            no withheld graph-event in the release values or the reviewer copies; every withheld per-graph entry,
                      host-level pySecDec comparison and 1 TeV host-piece number is null in the record copies; no number
                      of any package file has a digest in fixtures/withheld-digests.json
  catalogue           catalogue-entry.json lists only existing FILES of this package, unique ids, revision unset
  hygiene             no private path, user or host name, account label, quota-receipt name or e-mail in any package file
  readme              every graph name, stable id and required statement appears in README.md
Negative controls (in memory; each must make exactly its stated checks fail):
  ship_withheld_graph_event, unmask_withheld_record_entry, withheld_number_in_a_file, reviewer_value_instead_of_producer,
  other_graph_value_substituted, alter_one_u, drop_near_cancellation_label, drop_sign_control_note, drop_archived_only_flag,
  drop_u_resolution_label, weaken_precision_label, wrong_cell, flip_reviewer_sign, directory_in_catalogue,
  account_label_in_a_file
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
ROOT = HERE.parent.parent
RECORDS = {"producer_record": "79ece55777707a7afcbb1e95b7f101ee710a85260d7cb4382b328c9dfbdf93ba",
           "producer_addendum_r3": "e587f1311847b4417995b93933677f9cf9cc29aab2b6280d9b67269b50ac7831",
           "independent_review": "5233311934b55fcb50ae2c066396d175f1f6ee2ea03e75212eb8d85b81f9831c",
           "independent_review_supplement": "f0a53a08bf1e2b607432d349622c25327b45f230dbc53bcd2dee1fecacbedcf7",
           "independent_review_supplement_2": "206efcb16d8e6205f8664c1079b022dd3480a5a40cfb643687be3b222ffca184",
           "independent_review_supplement_3": "a32183f2693d76af23dda130a17a86a708515666ad80d4beeedd6cfb90856401"}
REVIEWS = ("independent_review", "independent_review_supplement", "independent_review_supplement_2", "independent_review_supplement_3")
S3 = "independent_review_supplement_3"
EVENTS = ("archived", "authors1tev")
MT = {"archived": 173.3, "authors1tev": 175.0}
EG = 0.5772156649015329
ORD = [-4, -3, -2, -1, 0]
CH = ("mu2=1|exp", "mu2=1|raw", "mu=mt|exp", "mu=mt|raw")
PARTS = ("graph", "longitudinal", "metric")
ARCHIVED_ONLY = {"D0160": ["D0160", "D0264", "D0546"], "D0166": ["D0166", "D0270", "D0560"]}
BOTH = {"D0159": ["D0159", "D0263", "D0545"], "D0165": ["D0165", "D0269", "D0559"]}
RELEASED = sorted([(g, "archived") for h in ARCHIVED_ONLY for g in ARCHIVED_ONLY[h]] +
                  [(g, ev) for h in BOTH for g in BOTH[h] for ev in EVENTS])
GRAPHS = sorted({g for g, _ in RELEASED})
WITHHELD_COUNTS = {"1 TeV not converged": 18, "X3e34784514": 24}
CELL = {"light-quark loop": "gg-two_loop_born-1", "ghost loop": "gg-two_loop_born-0", "gluon loop": "gg-two_loop_born-0"}
ROUTE = {"two-route": "producer route: two-route (metric and longitudinal cross-checked by producer); values independently "
                      "confirmed by this review",
         "metric two-route, longitudinal single-route (route A)": "producer route: metric two-route, longitudinal single-route "
                                                                  "(route A); longitudinal piece independently confirmed only by this review",
         "single-route (route A)": "producer route: single-route (route A; producer pySecDec metric QMC aborted at authors1tev, "
                                   "addendum r3); metric and longitudinal pieces independently confirmed only by this review"}
SIGN = ("producer sign control (npts=24 perm) failed; overall sign independently confirmed by this review (sign confirmed, "
        "flipped hypothesis rejected)")
ARCH_ONLY = "archived only: authors1tev withheld (not converged)"
U_RES = ("u resolution (independent review): producer u not confirmable below ~1e-6 M (my integration errors are coarser); no u "
         "understated; Delta/u_producer up to 5.53e+03 (my error dominated).")
QMC_HEAD = "integration precision (independent review): "
COARSE = 1e-5
REVIEWER = "Claude Opus 5.5, fresh context, independent account"
CMP_SRC = "<review directory>/out/cmp/compare-supp.json"
FITRES = 1e-12
README_STATEMENTS = [
    REVIEWER, "a32183f2", "18", "42", "12", "24", "gg-two_loop_born-1", "gg-two_loop_born-0", "500 GeV", "1 TeV", "173.3", "175 GeV",
    "archived only", "near-cancellation", "two-route", "route A", "sign control", "~1e-6 M", "5.53e+03", "1.3e-04", "X4a2ee4496e",
    "X3e34784514", "not converged", "withheld", "masked", "redaction", "digest", "u_abs", "pySecDec", "python3 -B -I verify.py",
    "not_started", "complete (release with label)", "gg-wp5-box-batch1-one-ggg", "catalogue-entry.json",
]
_L = "|".join(a + a for a in "CJOQLHAEPFGNIKBMD")
PRIV_RE = re.compile(("/sh" + "ared/|/ho" + "me/|/com" + "mon/|/t" + "mp/|/n" + "ix/|~" + "/|claude-acc" + "ount|"
                      "native-camp" + "aign|chec" + "ks/|quota-ch" + "eck|wck" + "ey|licen[cs]e.?key|gg-wp5-b1-rev" + "iew-2|"
                      "(?<![A-Za-z0-9])(" + _L + "|uL" + "L|Ne" + "on)(?![A-Za-z0-9])|\\x40[A-Za-z]").encode())
SUFFIX_RE = re.compile(rb"-([A-Za-z0-9]{8})\b")
# the user and host names are matched by sha256 of 8-letter words so that neither appears in this file
NAME_SHA = {"c1122c588e9dfb7bbf72185c2c46ef2215a6c7a94c490e7b3f6b177acb9abedc", "f14cf9b862c9f0dc4f85d607dd0c97b3a987fe1e6b217167344a92f71852c1f0"}
WORD8_RE = re.compile(rb"[a-z]{8}")
NUM_RE = re.compile(rb"(?<![0-9A-Za-z_.])-?(?:\d+\.\d+(?:[eE][-+]?\d+)?|\d+[eE][-+]?\d+)(?![0-9A-Za-z_.])")


def sha(b):
    return hashlib.sha256(b).hexdigest()


def private(b):
    if PRIV_RE.search(b):
        return True
    if any(hashlib.sha256(w).hexdigest() in NAME_SHA for w in set(WORD8_RE.findall(b.lower()))):
        return True
    return any(re.search(rb"[a-z]", m) and re.search(rb"[A-Z]", m) and re.search(rb"[0-9]", m)
               and not re.fullmatch(rb"[a-z0-9]*D[0-9]{4}[a-z]*", m) for m in SUFFIX_RE.findall(b))


def raw(rel):
    if not (HERE / rel).is_file() and (HERE / (rel + ".gz")).is_file():
        rel += ".gz"
    b = (HERE / rel).read_bytes()
    return gzip.decompress(b) if rel.endswith(".gz") else b


def cx(v):
    return complex(v[0], v[1])


class Ctx:
    def __init__(self):
        self.prov = json.loads(raw("fixtures/provenance.json"))
        self.vals = json.loads(raw("fixtures/release-values.json"))["graph_events"]
        self.table = json.loads(raw("fixtures/release-table.json"))
        self.graphs = json.loads(raw("fixtures/graphs.json"))
        self.dig = json.loads(raw("fixtures/withheld-digests.json"))
        self.catalogue = json.loads(raw("catalogue-entry.json"))
        self.recs = {k: json.loads(raw(f"fixtures/records/{k}.json")) for k in RECORDS}
        self.copies = {}
        for rel in self.prov["shipped_copies"]:
            b = (HERE / rel).read_bytes()
            self.copies[rel] = gzip.decompress(b) if rel.endswith(".gz") else b
        self.by_source = {v["source"]: k for k, v in self.prov["shipped_copies"].items()}
        self.cmp = self.content(CMP_SRC)
        self.mine = {}
        for src in self.by_source:
            if re.fullmatch(r"<review directory>/out/mine-supp/D\d{4}_(archived|authors1tev)\w*\.json", src):
                d = self.content(src)
                self.mine[(d["host"], d["event"], d["ctrl"] or "")] = d
        self.extra_files = {}  # in-memory additions (negative controls)

    def content(self, source):
        rel = self.by_source[source]
        d = json.loads(self.copies[rel])
        return d["content"] if self.prov["shipped_copies"][rel]["how"] != "byte-exact" else d

    def rec(self, k):
        return self.recs[k]["record"]

    def rows(self):
        return {(r["graph"], r["event"]): r for r in self.table["released"]}


def ser(e):
    return {n: cx(e["value"][str(n)]) for n in ORD}


def host_of(g):
    return next(h for H in (ARCHIVED_ONLY, BOTH) for h, gs in H.items() if g in gs)


# ------------------------------------------------------------------ exact bubble relation and chart transport
def pmul(a, b):
    out = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def pdiv_series(num, den, n=8):
    num = num + [F(0)] * n
    out = []
    for k in range(n):
        out.append((num[k] - sum(out[j] * den[k - j] for j in range(max(0, k - len(den) + 1), k))) / den[0])
    return out


# c(D) = -2(D-2)/(D-1), D = 4 - 2 eps; gluon c_g = (6D-5)/(4(D-1)), c_L = (7D-6)/(4(D-1)); ghost c_g = 1/(4(D-1)), c_L = -(D-2)/(4(D-1))
C_Q = ([F(-4), F(4)], [F(3), F(-2)])
C_X = {"gluon loop": (([F(19), F(-12)], [F(12), F(-8)]), ([F(22), F(-14)], [F(12), F(-8)])),
       "ghost loop": (([F(1)], [F(12), F(-8)]), ([F(-2), F(2)], [F(12), F(-8)]))}
REL = {b: [[float(x) for x in pdiv_series([6 * x for x in pmul(nx, C_Q[1])], pmul(dx, C_Q[0]))] for nx, dx in C_X[b]] for b in C_X}


def mul(s, t):
    return {n: sum(t[k] * s.get(n - k, 0) for k in range(0, n + 5) if k < len(t)) for n in ORD}


def transport(s, lam):
    return {n: sum(lam ** k / math.factorial(k) * s.get(n - k, 0) for k in range(0, n + 5)) for n in ORD}


# ============================================================================================ checks
def check_manifest(ctx, out):
    lines = (HERE / "MANIFEST.sha256").read_text().splitlines()
    listed = {ln.split("  ", 1)[1]: ln.split("  ", 1)[0] for ln in lines if ln.strip()}
    files = {str(p.relative_to(HERE)) for p in HERE.rglob("*") if p.is_file() and "__pycache__" not in p.parts}
    files -= {"MANIFEST.sha256", "results.json"}
    mism = sorted(k for k, h in listed.items() if (HERE / k).is_file() and sha((HERE / k).read_bytes()) != h)
    unl, miss = sorted(files - set(listed)), sorted(set(listed) - files)
    expected = set(ctx.prov["files_sha256"]) | {"fixtures/provenance.json.gz", "README.md", "verify.py"}
    odd = sorted(set(listed) ^ expected)
    out["manifest"] = {"pass": not mism and not unl and not miss and not odd, "compared": len(listed),
                       "measured": {"files": len(listed), "mismatches": mism, "unlisted": unl, "missing": miss,
                                    "not_in_provenance_list": odd, "results_json": "checked by regeneration, not by hash"}}


def review_cited(ctx):
    rcited = {}
    for k in REVIEWS:
        P = ctx.rec(k)["sha256_pins"]
        for kind in ("code", "outputs", "receipts", "logs"):
            v = P.get(kind)
            if isinstance(v, dict):
                rcited.update(v)
    for pre in (ctx.rec("independent_review_supplement")["preregistration"], ctx.rec(S3)["preregistration"],
                ctx.rec(S3)["preregistration"]["deviation"]):
        rcited[pre["file"]] = pre["sha256"]
    return rcited


def check_pins(ctx, out):
    bad = []
    for k, h in RECORDS.items():
        if ctx.recs[k]["source_record"]["sha256"] != h or ctx.prov["records_sha256"][k] != h:
            bad.append("record " + k)
    s3 = ctx.rec(S3)
    if (s3["supplements"]["supplement2"]["sha256"] != RECORDS["independent_review_supplement_2"]
            or s3["supplements"]["supplement1"]["sha256"] != RECORDS["independent_review_supplement"]
            or s3["supplements"]["base"]["sha256"] != RECORDS["independent_review"]
            or s3["reviewed"]["record"]["sha256"] != RECORDS["producer_record"]
            or s3["reviewed"]["addendum_r3"]["sha256"] != RECORDS["producer_addendum_r3"]
            or s3["sha256_pins"]["deviation_prereg"] != s3["preregistration"]["deviation"]["sha256"]):
        bad.append("supplement-3 chain")
    pcited = ctx.rec("producer_record")["files_sha256"]
    rcited = review_cited(ctx)
    if dict(pcited) != ctx.prov["producer_record_cited_files"]:
        bad.append("producer cited list")
    if any(rcited.get(k) != v for k, v in ctx.prov["review_pins"].items()):
        bad.append("review pin list")
    n_cited = 0
    for rel, info in sorted(ctx.prov["shipped_copies"].items()):
        b = ctx.copies[rel]
        if info["how"] == "byte-exact":
            if sha(b) != info["sha256_of_original"]:
                bad.append(rel)
        elif rel.endswith((".json", ".json.gz")):
            w = json.loads(b)
            if w["source_file"]["sha256"] != info["sha256_of_original"] or w["source_file"]["file"] != info["source"]:
                bad.append(rel + " (wrapper)")
        elif info["sha256_of_original"] not in "\n".join(b.decode("utf-8", "replace").split("\n", 2)[:2]):
            bad.append(rel + " (header)")
        cited = pcited.get(info["source"], rcited.get(info["source"]))
        if cited is None or cited != info["sha256_of_original"]:
            bad.append(rel + " (cited)")
        n_cited += 1
    for rel, h in ctx.prov["files_sha256"].items():
        b = ctx.copies[rel] if rel in ctx.copies else raw(rel[:-3] if rel.endswith(".gz") else rel)
        if sha(b) != h:
            bad.append(rel)
    out["pins"] = {"pass": not bad, "compared": 2 * len(RECORDS) + 6 + 2 * n_cited + len(ctx.prov["files_sha256"]),
                   "measured": {"shipped_copies": len(ctx.prov["shipped_copies"]), "copies_whose_original_a_record_cites": n_cited,
                                "listed_files": len(ctx.prov["files_sha256"]), "mismatches": bad}}


def withheld_category(r):
    if r["event"] == "authors1tev" and r["reason"].startswith("authors1tev not converged"):
        return "1 TeV not converged"
    if r["family"].startswith("X3e34784514"):
        return "X3e34784514"
    return "other"


def check_selection(ctx, out):
    s3 = ctx.rec(S3)
    ut = s3["unified_release_table"]
    sup1 = ctx.rec("independent_review_supplement")["unified_release_table"]
    elsewhere = sorted((r["graph"], r["event"]) for r in sup1 if r["verdict"] == "release-with-label")
    sets = {"release values": sorted(tuple(k.split("|")) for k in ctx.vals),
            "release table": sorted((r["graph"], r["event"]) for r in ctx.table["released"]),
            "binding table (release_table_new18)": sorted((r["graph"], r["event"]) for r in s3["release_table_new18"]
                                                          if r["verdict"] == "release-with-label"),
            "binding unified table, minus the one-ggg release": sorted((r["graph"], r["event"]) for r in ut if r["verdict"] == "release-with-label"
                                                                       and (r["graph"], r["event"]) not in set(elsewhere)),
            "reviewer comparison": sorted(tuple(k.split("|")) for k in ctx.cmp["graph_events"]),
            "reviewer entries": sorted(tuple(k.split("|")) for k in ctx.cmp["entries"])}
    bad = [k for k, v in sets.items() if v != RELEASED]
    if len(s3["release_table_new18"]) != 18:
        bad.append("release_table_new18 length")
    wt = [(r["graph"], r["event"]) for r in ctx.table["withheld"]]
    ws = [(r["graph"], r["event"]) for r in ut if r["verdict"] == "withhold"]
    cnt = {}
    for r in ctx.table["withheld"]:
        cnt[withheld_category(r)] = cnt.get(withheld_category(r), 0) + 1
    if wt != ws or len(wt) != 42 or cnt != WITHHELD_COUNTS or set(wt) & set(RELEASED):
        bad.append(("withheld", len(wt), cnt))
    re_ = sorted((r["graph"], r["event"]) for r in ctx.table["released_elsewhere"])
    if re_ != elsewhere or len(re_) != 24 or set(re_) & set(RELEASED) or set(re_) & set(wt) or \
            [list(k) for k in re_] != ctx.prov["released_elsewhere"]["graph_events"]:
        bad.append("released elsewhere")
    if ctx.table["counts"] != {"release-with-label": 18, "withhold": 42, "graphs_released": 12,
                               "graph_events_by_cell": {"gg-two_loop_born-1": 6, "gg-two_loop_born-0": 12},
                               "released_elsewhere": {"package": "benchmarks/gg-wp5-box-batch1-one-ggg", "graph_events": 24}} or \
            s3["unified_release_table_summary"]["counts"] != {"release-with-label": 42, "withhold": 42} or len(ut) != 84:
        bad.append("counts")
    out["selection"] = {"pass": not bad, "compared": len(sets) * 18 + 42 + 24,
                        "measured": {"released_graph_events": len(RELEASED), "graphs": len(GRAPHS), "withheld": cnt,
                                     "released_elsewhere": len(re_), "failures": bad}}


def check_ids_cells(ctx, out):
    bad = []
    rows = ctx.rows()
    gl = {x["graph"]: x for x in ctx.graphs["graphs"]}
    sup = {(r["graph"], r["event"]): r for r in ctx.rec(S3)["unified_release_table"]}
    if sorted(gl) != GRAPHS:
        bad.append("graph list")
    for g in GRAPHS:
        x = gl[g]
        sid = x["stable_id"]
        if not re.fullmatch(r"[0-9a-f]{32}", sid) or x["cell"] != CELL[x["bubble"]] or x["host"] != host_of(g) or x["family"] != "X4a2ee4496e":
            bad.append((g, "id, cell, host or family"))
        d = x["dashboard_row_at_parent"]
        if d["graph_id"] != sid or d["name"] != g or d["status"] != "not_started":
            bad.append((g, "dashboard"))
        if any(o["graph_id"] == sid for o in x["same_name_in_other_cell"]):
            bad.append((g, "collision"))
        want_move = "not_started -> complete (release with label)" + (
            "; archived (500 GeV) only, the 1 TeV event is withheld (not converged)" if host_of(g) in ARCHIVED_ONLY else "")
        if x["dashboard_move"] != want_move:
            bad.append((g, "dashboard move"))
        for ev in EVENTS:
            if (g, ev) in rows:
                if (ctx.vals[f"{g}|{ev}"]["graph_id"] != sid or rows[(g, ev)]["stable_id"] != sid or rows[(g, ev)]["cell"] != x["cell"]
                        or sup[(g, ev)]["graph_id"] != sid or ctx.vals[f"{g}|{ev}"]["bubble"] != x["bubble"]):
                    bad.append((g, ev, "id"))
    ids = [x["stable_id"] for x in ctx.graphs["graphs"]]
    ncell = {c: sum(x["cell"] == c for x in ctx.graphs["graphs"]) for c in ("gg-two_loop_born-1", "gg-two_loop_born-0")}
    if len(set(ids)) != 12 or ncell != {"gg-two_loop_born-1": 4, "gg-two_loop_born-0": 8} or ctx.graphs["stable_id_collisions"]:
        bad.append(("ids", len(set(ids)), ncell))
    out["ids_cells"] = {"pass": not bad, "compared": 12 * 7 + 18 * 5,
                        "measured": {"unique_ids": len(set(ids)), "cells": ncell,
                                     "same_name_in_other_cell": sorted(g for g, x in gl.items() if x["same_name_in_other_cell"]),
                                     "failures": bad}}


def check_central_values(ctx, out):
    bad, n = [], 0
    pg = {(e["graph"], e["event"]): e for e in ctx.rec("producer_record")["per_graph"]}
    for g, ev in RELEASED:
        v = ctx.vals.get(f"{g}|{ev}")
        if v != pg[(g, ev)]:
            bad.append((g, ev, "record entry"))
        for e in ctx.cmp["entries"].get(f"{g}|{ev}", []):
            n += 1
            L = v["charts"][f"{ev}|{e['chart']}"][e["part"]]
            if cx(L["value"][str(e["order"])]) != cx(e["producer"]) or L["u_abs"][str(e["order"])] != e["u_producer"]:
                bad.append((g, ev, e["chart"], e["part"], e["order"]))
    out["central_values"] = {"pass": not bad, "compared": len(RELEASED) + n,
                             "measured": {"graph_events": len(RELEASED), "comparison_entries": n, "failures": bad[:20]}}


def check_producer_not_reviewer(ctx, out):
    bad, n = [], 0
    for g, ev in RELEASED:
        v = ctx.vals[f"{g}|{ev}"]
        for e in ctx.cmp["entries"][f"{g}|{ev}"]:
            if cx(e["mine"]) == cx(e["producer"]):
                continue
            n += 1
            if cx(v["charts"][f"{ev}|{e['chart']}"][e["part"]]["value"][str(e["order"])]) == cx(e["mine"]):
                bad.append((g, ev, e["chart"], e["part"], e["order"]))
    out["producer_not_reviewer"] = {"pass": not bad, "compared": n, "measured": {"entries_where_values_differ": n, "failures": bad}}


def check_structure(ctx, out):
    bad, worst_sum, worst_um = [], 0.0, 0.0
    for g, ev in RELEASED:
        v = ctx.vals[f"{g}|{ev}"]
        C = v["charts"]
        if sorted(C) != sorted(f"{ev}|{c}" for c in CH) or any(sorted(C[c]) != sorted(PARTS) for c in C):
            bad.append((g, ev, "keys"))
            continue
        M = max(abs(cx(C[c]["graph"]["value"][str(n)])) for c in C for n in ORD)
        if M != v["M"]:
            bad.append((g, ev, "M"))
        mx = 0.0
        for c in C:
            for p in PARTS:
                e = C[c][p]
                if sorted(e["value"]) != sorted(map(str, ORD)) or sorted(e["u_abs"]) != sorted(map(str, ORD)):
                    bad.append((g, ev, c, p, "orders"))
                    continue
                if not all(math.isfinite(x) for z in e["value"].values() for x in z) or not all(math.isfinite(x) and x >= 0 for x in e["u_abs"].values()):
                    bad.append((g, ev, c, p, "finite"))
                if e["U_abs"] != max(e["u_abs"].values()) or e["U_over_M"] != e["U_abs"] / v["M"]:
                    bad.append((g, ev, c, p, "U"))
                mx = max(mx, e["U_over_M"])
            a, m, lo = ser(C[c]["graph"]), ser(C[c]["metric"]), ser(C[c]["longitudinal"])
            r = max(abs(a[n] - m[n] - lo[n]) for n in ORD) / M
            worst_sum = max(worst_sum, r)
            if r > 1e-14:
                bad.append((g, ev, c, "graph != metric + longitudinal"))
        if mx != v["max_U_over_M"] or mx > 1e-3:
            bad.append((g, ev, "max_U_over_M"))
        worst_um = max(worst_um, mx)
    out["structure"] = {"pass": not bad, "compared": len(RELEASED) * 4 * 3,
                        "measured": {"worst_graph_minus_parts_over_M": worst_sum, "tolerance": 1e-14,
                                     "largest_max_U_over_M": worst_um, "failures": bad[:20]}}


def check_chart_transport(ctx, out):
    bad, worst, at, worst_u, worst_c = [], 0.0, None, 0.0, 0.0
    for g, ev in RELEASED:
        C = ctx.vals[f"{g}|{ev}"]["charts"]
        M = ctx.vals[f"{g}|{ev}"]["M"]
        L2 = 2 * math.log(MT[ev] ** 2)
        for p in PARTS:
            base = ser(C[f"{ev}|mu2=1|raw"][p])
            for c, lam in (("mu2=1|exp", 2 * EG), ("mu=mt|raw", L2), ("mu=mt|exp", L2 + 2 * EG)):
                e = C[f"{ev}|{c}"][p]
                t, tg = transport(base, lam), ser(e)
                S = max(abs(tg[n]) for n in ORD)
                d = max(abs(t[n] - tg[n]) for n in ORD)
                if d / M > worst:
                    worst, at = d / M, [g, ev, c, p]
                worst_c = max(worst_c, d / S)
                worst_u = max(worst_u, d / e["U_abs"])
                if d > 1e-9 * M:
                    bad.append((g, ev, c, p))
    out["chart_transport"] = {"pass": not bad, "compared": len(RELEASED) * 9,
                              "measured": {"worst_over_M": worst, "at": at, "tolerance": "1e-9 M",
                                           "worst_over_the_chart_part_largest_coefficient": worst_c,
                                           "worst_over_U_abs": worst_u, "failures": bad}}


def check_bubble_relation(ctx, out):
    bad, worst, at, n = [], 0.0, None, 0
    for hosts in (ARCHIVED_ONLY, BOTH):
        for h, gs in hosts.items():
            for ev in (("archived",) if hosts is ARCHIVED_ONLY else EVENTS):
                es = [ctx.vals[f"{g}|{ev}"] for g in gs]
                byb = {e["bubble"]: e for e in es}
                if sorted(byb) != ["ghost loop", "gluon loop", "light-quark loop"] or any(e["host"] != h for e in es):
                    bad.append((h, ev, "host sharing"))
                    continue
                q = byb["light-quark loop"]
                if q["graph"] != h:
                    bad.append((h, ev, "light-quark graph is not the host's name"))
                for b in ("ghost loop", "gluon loop"):
                    for c in CH:
                        for p, co in (("metric", REL[b][0]), ("longitudinal", REL[b][1])):
                            pred = mul(ser(q["charts"][f"{ev}|{c}"][p]), co)
                            tg = ser(byb[b]["charts"][f"{ev}|{c}"][p])
                            S = max(abs(tg[k]) for k in ORD)
                            r = max(abs(pred[k] - tg[k]) for k in ORD) / S
                            n += 1
                            if r > worst:
                                worst, at = r, [byb[b]["graph"], ev, c, p]
                            if r > 1e-12:
                                bad.append((byb[b]["graph"], ev, c, p))
    out["bubble_relation"] = {"pass": not bad, "compared": n,
                              "measured": {"worst": worst, "at": at, "tolerance": 1e-12, "failures": bad[:20],
                                           "host_groups": {h: gs for H in (BOTH, ARCHIVED_ONLY) for h, gs in H.items()},
                                           "coefficients": "(C_A/T_F) c_X/c with c = -2(D-2)/(D-1); gluon c_g = (6D-5)/(4(D-1)), "
                                                           "c_L = (7D-6)/(4(D-1)); ghost c_g = 1/(4(D-1)), c_L = -(D-2)/(4(D-1))"}}


def producer_labels(v, ev):
    """the producer's rule (v5lib.graph_entry): per mu=mt chart and part, R = U/|c0|; labelled when R > 1e-3"""
    out = {}
    for c in (f"{ev}|mu=mt|exp", f"{ev}|mu=mt|raw"):
        for p in PARTS:
            e = v["charts"][c][p]
            c0 = abs(cx(e["value"]["0"]))
            R = e["U_abs"] / c0 if c0 > 0 else math.inf
            lab = None
            if R > 1e-3:
                lab = ("mu=mt eps^0 relative uncertainty %.2g is large only because of the near-cancellation (|c0|/M = %.2g, U/M = %.2g)"
                       % (R, c0 / v["M"], e["U_abs"] / v["M"]) if e["U_abs"] / v["M"] <= 1e-3 else
                       "mu=mt eps^0 relative uncertainty %.2g (|c0|/M = %.2g); U/M = %.2g exceeds the status bound" % (R, c0 / v["M"], e["U_abs"] / v["M"]))
            out[(c, p)] = (R, lab)
    return out


def producer_status(v, ev):
    reasons, labels = [], []
    worst = max(e["U_over_M"] for cs in v["charts"].values() for e in cs.values())
    if worst > 1e-3:
        reasons.append("status bound: max U/M = %.2g > 1e-3" % worst)
    for c in (f"{ev}|mu2=1|exp", f"{ev}|mu2=1|raw"):
        e = v["charts"][c]["graph"]
        up = max(e["u_abs"][str(n)] for n in (-4, -3, -2, -1))
        mp = max(math.hypot(*e["value"][str(n)]) for n in (-4, -3, -2, -1))
        if up > 1e-3 * mp:
            reasons.append("pole bound in %s: max pole u / max |pole| = %.2g > 1e-3" % (c, up / mp))
    for name, ck in v["pySecDec"].items():
        if not ck["agree"]:
            reasons.append("pySecDec %s disagrees: d %.2g > 3 x %.2g" % (name, ck["d"], ck["combined"]))
    if v["sign_control_pass"] is False:
        reasons.append("sign control failed")
    elif v["sign_control_pass"] is None:
        reasons.append("sign control missing")
    pl = producer_labels(v, ev)
    for c in v["charts"]:
        for p in v["charts"][c]:
            if (c, p) in pl and pl[(c, p)][1]:
                labels.append("%s %s: %s" % (c, p, pl[(c, p)][1]))
    if reasons:
        return "flagged: " + "; ".join(reasons + labels), reasons
    if labels:
        return "ok, labelled near-cancellation: " + "; ".join(labels), reasons
    return "ok", reasons


def check_producer_status(ctx, out):
    bad, nlab, nsign = [], 0, 0
    for g, ev in RELEASED:
        v = ctx.vals[f"{g}|{ev}"]
        pl = producer_labels(v, ev)
        for c in v["charts"]:
            for p, e in v["charts"][c].items():
                if (c, p) in pl:
                    R, lab = pl[(c, p)]
                    if abs(e["eps0_relative_uncertainty"] - R) > 1e-15 * R or e.get("label") != lab:
                        bad.append((g, ev, c, p, "label"))
                    nlab += lab is not None
                    if lab is not None and "exceeds the status bound" in lab:
                        bad.append((g, ev, c, p, "status-bound label"))
                elif "label" in e or "eps0_relative_uncertainty" in e:
                    bad.append((g, ev, c, p, "unexpected label"))
        st, reasons = producer_status(v, ev)
        if st != v["status"] or reasons not in ([], ["sign control failed"]):
            bad.append((g, ev, "status"))
        nsign += reasons == ["sign control failed"]
    out["producer_status"] = {"pass": not bad, "compared": len(RELEASED) * 7,
                              "measured": {"near_cancellation_labels": nlab, "flagged_only_by_sign_control": nsign, "failures": bad}}


def prec_values(ctx):
    P = ctx.rec(S3)["psd_integrations"]
    return {(h, ev): P[f"{h}_{ev}_long.psd.json"]["max_err_over_max_J"] for h, ev in {(host_of(g), ev) for g, ev in RELEASED}}


def prec_label(ctx, h, ev):
    pv = prec_values(ctx)
    fine = [x for x in pv.values() if x <= COARSE]
    x = pv[(h, ev)]
    s = ("integration precision (independent review) [host %s, %s]: the reviewer's longitudinal integral reached max err/max|J| = %.1e"
         % (h, ev, x))
    if x > COARSE:
        s += (" (coarser than the %.1e to %.1e of the other two-ggg host-events: a correspondingly weaker, but still pre-registered, "
              "check; the review's PASS holds under its pre-registered rule)" % (min(fine), max(fine)))
    return s


def expected_labels(v, ev):
    labs = ["near-cancellation [%s %s]: %s" % (c, p, v["charts"][c][p]["label"]) for c in v["charts"] for p in v["charts"][c]
            if "label" in v["charts"][c][p]]
    if v["sign_control_pass"] is False:
        labs.append(SIGN)
    labs.append(ROUTE[v["route_label"]])
    if v["host"] in ARCHIVED_ONLY and ev == "archived":
        labs.append(ARCH_ONLY)
    return labs


def check_release_labels(ctx, out):
    bad, n = [], 0
    rows = ctx.rows()
    s3 = ctx.rec(S3)
    uni = {(r["graph"], r["event"]): r for r in s3["unified_release_table"]}
    new = {(r["graph"], r["event"]): r for r in s3["release_table_new18"]}
    fuf = s3["failed_or_unmet_first"]
    qmc = QMC_HEAD + fuf[3]
    if (ctx.table["release_wide_labels"] != [U_RES, qmc] or "u resolution (independent review): " + fuf[2] != U_RES
            or "%.2e" % s3["u_audit_new"]["max_Delta_over_u_producer"] not in U_RES
            or "D0159_archived_long %.1e" % prec_values(ctx)[("D0159", "archived")] not in qmc):
        bad.append("release-wide labels")
    gl = {x["graph"]: x for x in ctx.graphs["graphs"]}
    ncoarse = 0
    for g, ev in RELEASED:
        r = rows[(g, ev)]
        v = ctx.vals[f"{g}|{ev}"]
        want = expected_labels(v, ev)
        pl = prec_label(ctx, v["host"], ev)
        ncoarse += "coarser than" in pl
        n += len(want) + 3
        if r["labels"] != want:
            bad.append((g, ev, "labels"))
        if r["binding_row"] != new[(g, ev)] or uni[(g, ev)] != new[(g, ev)] or new[(g, ev)]["labels"] != r["labels"] \
                or new[(g, ev)]["verdict"] != "release-with-label":
            bad.append((g, ev, "binding row"))
        if r["precision_label"] != pl:
            bad.append((g, ev, "precision label"))
        if r["release_wide_labels"] != [U_RES, qmc] or gl[g]["labels_by_event"].get(ev) != r["labels"] + [pl, U_RES, qmc]:
            bad.append((g, ev, "labels by event"))
        if (ev == "archived" and v["host"] in ARCHIVED_ONLY) != gl[g]["archived_only"] or \
                gl[g]["released_events"] != [e for e in EVENTS if (g, e) in rows] or \
                gl[g]["route_label_by_event"].get(ev) != v["route_label"]:
            bad.append((g, ev, "archived-only flag or route"))
    if ncoarse != 3:
        bad.append(("coarse precision labels", ncoarse))
    out["release_labels"] = {"pass": not bad, "compared": n,
                             "measured": {"labels": n, "coarse_precision_labels": ncoarse,
                                          "precision_by_host_event": {"%s|%s" % k: "%.1e" % x for k, x in sorted(prec_values(ctx).items())},
                                          "failures": bad}}


def verdict(D, s, f):
    return "PASS" if D <= max(3 * s, f) else "MARGINAL" if D <= max(10 * s, 10 * f) else "FAIL"


def compare_one(v, mg, ev, sgn=1.0, parts=("graph", "metric", "longitudinal")):
    ents = []
    for ch in ("mu2=1|raw", "mu2=1|exp", "mu=mt|raw", "mu=mt|exp"):
        for part in parts:
            L = v["charts"][f"{ev}|{ch}"][part]
            Mv = mg["charts"][ch][part]
            M = {n: cx(Mv["value"][str(n)]) for n in ORD}
            Mmax = max(abs(M[n]) for n in ORD)
            f = 1e-7 * Mmax
            for n in ORD:
                lv = sgn * cx(L["value"][str(n)])
                uL = L["u_abs"][str(n)]
                um = 3 * Mv["err"][str(n)] + FITRES * abs(M[n])
                D = abs(lv - M[n])
                s = math.hypot(uL, um)
                ents.append({"chart": ch, "part": part, "order": n, "producer": [lv.real, lv.imag], "mine": [M[n].real, M[n].imag],
                             "Delta": D, "u_producer": uL, "u_mine": um, "s": s, "floor": f, "M_mine": Mmax, "verdict": verdict(D, s, f),
                             "Delta_over_s": D / s if s > 0 else None, "rel_to_M": D / Mmax if Mmax else None})
    return ents


def worst_of(ents):
    return max((e["verdict"] for e in ents), key=["PASS", "MARGINAL", "FAIL"].index)


SWAP = {"D0159": "D0165", "D0165": "D0159", "D0160": "D0166", "D0166": "D0160"}


def recompute_control(ctx, key, c):
    """the reviewer's controls (compare_s.py): ctrl|graph|event"""
    kind, g, ev = key.split("|")
    v = ctx.vals[f"{g}|{ev}"]
    h = v["host"]
    if kind in ("ggg_flip_long", "ggg_mixed"):
        CP = {"ggg_mixed": ("metric", "graph"), "ggg_flip_long": ("longitudinal", "graph")}[kind]
        ents = compare_one(v, ctx.mine[(h, ev, kind)]["graphs"][g], ev, parts=CP)
        w = worst_of(ents)
        return {"control": kind, "graph": g, "event": ev, "verdict": w, "bites": w == "FAIL",
                "n_fail": sum(e["verdict"] == "FAIL" for e in ents), "parts_judged": list(CP),
                "n_fail_by_part": {p: sum(e["verdict"] == "FAIL" and e["part"] == p for e in ents) for p in CP}}
    if kind == "NC2_wrong_host":
        oh = SWAP[h]
        og = next(x for x in ctx.mine[(oh, ev, "")]["graphs"].values() if x["bubble"] == v["bubble"])
        w = worst_of(compare_one(v, og, ev))
        return {"control": "NC2 wrong host (%s value used)" % oh, "graph": g, "event": ev, "verdict": w, "bites": w == "FAIL"}
    if kind == "NC3_wrong_rho":
        b = {"gluon loop": "ghost loop", "ghost loop": "gluon loop", "light-quark loop": "gluon loop"}[v["bubble"]]
        gb = next(x for x in ctx.mine[(h, ev, "")]["graphs"].values() if x["bubble"] == b)
        w = worst_of(compare_one(v, gb, ev))
        return {"control": "NC3 wrong relation (%s assembled as %s)" % (v["bubble"], b), "graph": g, "event": ev, "verdict": w,
                "bites": w == "FAIL"}
    return None


def check_review_comparison(ctx, out):
    bad, n = [], 0
    rows = ctx.rows()
    s3 = ctx.rec(S3)
    worst, worst_u, worst_rel, und_all = 0.0, 0.0, 0.0, 0
    for g, ev in RELEASED:
        v = ctx.vals[f"{g}|{ev}"]
        mg = ctx.mine[(v["host"], ev, "")]["graphs"][g]
        ents = compare_one(v, mg, ev)
        entsF = compare_one(v, mg, ev, -1.0)
        if ents != ctx.cmp["entries"][f"{g}|{ev}"]:
            bad.append((g, ev, "entries"))
        n += len(ents)
        bite = [e for e in entsF if e["verdict"] == "FAIL" and math.hypot(*e["mine"]) > 10 * e["s"]]
        G = ctx.cmp["graph_events"][f"{g}|{ev}"]
        r = rows[(g, ev)]
        und = [e for e in ents if e["Delta"] > 3 * e["s"] and e["Delta"] > 3 * e["u_mine"]]
        w = worst_of(ents)
        want = {"graph": g, "host": v["host"], "event": ev, "bubble": v["bubble"], "producer_status": v["status"], "verdict": w,
                "parts_compared": ["graph", "metric", "longitudinal"], "n_entries": len(ents),
                "n_pass": sum(e["verdict"] == "PASS" for e in ents), "n_marginal": sum(e["verdict"] == "MARGINAL" for e in ents),
                "n_fail": sum(e["verdict"] == "FAIL" for e in ents), "flipped_verdict": worst_of(entsF),
                "flipped_biting_entries": len(bite), "sign_confirmed": w in ("PASS", "MARGINAL") and len(bite) > 0,
                "max_Delta_over_s": max(e["Delta_over_s"] for e in ents if e["Delta_over_s"] is not None),
                "max_Delta_over_u_producer": max(e["Delta"] / e["u_producer"] for e in ents if e["u_producer"] > 0),
                "max_rel_to_M_raw": max(e["rel_to_M"] for e in ents if e["chart"] == "mu2=1|raw" and e["part"] == "graph"),
                "u_producer_understated_entries": len(und), "u_producer_understated_examples": und[:5]}
        if G != want or want["n_pass"] != 60 or not want["sign_confirmed"] or s3["new_graph_event_comparisons"][f"{g}|{ev}"] != want:
            bad.append((g, ev, "statistics"))
        sa = s3["sign_audit_new"]["per_graph_event"][f"{g}|{ev}"]
        if sa["sign_confirmed"] is not True or sa["flipped_biting_entries"] != len(bite) or sa["flipped_hypothesis"] != want["flipped_verdict"]:
            bad.append((g, ev, "sign audit"))
        worst = max(worst, want["max_Delta_over_s"])
        worst_u = max(worst_u, want["max_Delta_over_u_producer"])
        worst_rel = max(worst_rel, want["max_rel_to_M_raw"])
        und_all += len(und)
        br = r["binding_row"]
        if (br["max_Delta_over_s"] != want["max_Delta_over_s"] or br["sign_confirmed"] is not True or br["review_verdict"] != "PASS"
                or br["u_producer_understated_entries"] != 0 or r["review_max_Delta_over_u_producer"] != want["max_Delta_over_u_producer"]
                or r["review_n_entries"] != 60 or r["review_n_pass"] != 60):
            bad.append((g, ev, "table"))
    ua = s3["u_audit_new"]
    if (ua["max_Delta_over_s"] != worst or ua["max_Delta_over_u_producer"] != worst_u or ua["u_producer_understated_entries"] != und_all
            or ua["max_rel_to_M"] != worst_rel or not s3["sign_audit_new"]["all_sign_confirmed"]):
        bad.append(("u audit", worst, worst_u, worst_rel))
    nctl, kinds = 0, {}
    for key, c in ctx.cmp["controls"].items():
        nctl += 1
        rc = recompute_control(ctx, key, c)
        kinds[key.split("|")[0]] = kinds.get(key.split("|")[0], 0) + 1
        if rc != c or not c["bites"] or c["verdict"] != "FAIL":
            bad.append(("control", key))
    if nctl != 42 or s3["controls_new"]["n"] != 42 or s3["controls_new"]["n_biting"] != 42 or s3["controls_new"]["entries"] != ctx.cmp["controls"]:
        bad.append(("controls", nctl))
    out["review_comparison"] = {"pass": not bad, "compared": n + len(RELEASED) * 20 + 4 + nctl,
                                "measured": {"entries": n, "max_Delta_over_s": worst, "max_Delta_over_u_producer": worst_u,
                                             "max_rel_to_M_raw": worst_rel, "u_producer_understated_entries": und_all,
                                             "controls_recomputed": nctl, "controls_by_kind": kinds, "failures": bad[:20]}}


def package_texts(ctx):
    """(name, bytes) of every package file as shipped (gzip decompressed), plus in-memory additions"""
    for p in sorted(HERE.rglob("*")):
        if p.is_file() and "__pycache__" not in p.parts and p.name not in ("results.json",):
            rel = str(p.relative_to(HERE))
            if rel in ctx.copies:
                yield rel, ctx.copies[rel]
            else:
                b = p.read_bytes()
                yield rel, gzip.decompress(b) if rel.endswith(".gz") else b
    for rel, b in ctx.extra_files.items():
        yield rel, b


def check_withheld(ctx, out):
    bad = []
    rel = set(RELEASED)
    if any(tuple(k.split("|")) not in rel for k in ctx.vals):
        bad.append("withheld graph-event in the release values")
    pr = ctx.rec("producer_record")
    ut = ctx.rec(S3)["unified_release_table"]
    wge = {(r["graph"], r["event"]) for r in ut if r["verdict"] == "withhold"}
    whe = {(r["host"], r["event"]) for r in ut if r["verdict"] == "withhold"}
    elsewhere = {(r["graph"], r["event"]) for r in ctx.table["released_elsewhere"]}
    nm = 0
    for e in pr["per_graph"]:
        k = (e["graph"], e["event"])
        if k in wge:
            for f in ("charts", "M", "host_piece_u", "pySecDec"):
                nm += 1
                if e.get(f) is not None:
                    bad.append((e["graph"], e["event"], f))
        elif k not in rel and k not in elsewhere:
            bad.append((e["graph"], e["event"], "neither released nor withheld"))
    for hk, v in pr["pySecDec"].items():
        h, ev = hk.split(" ")
        if (h, ev) in whe:
            nm += 1
            if v not in (None, {}):
                bad.append(("host pySecDec", hk))
    for h, v in ctx.rec("producer_addendum_r3")["explanations"][2]["authors1tev_piece_e_res"].items():
        if (h, "authors1tev") in whe:
            nm += 1
            if v is not None:
                bad.append(("addendum", h))
    for key in ("entries", "graph_events"):
        if any(tuple(k.split("|")) not in rel for k in ctx.cmp[key]):
            bad.append("a graph-event outside the release in the reviewer comparison")
    if any((c["graph"], c["event"]) not in rel for c in ctx.cmp["controls"].values()):
        bad.append("a control outside the release")
    rhe = {(ctx.vals[f"{g}|{ev}"]["host"], ev) for g, ev in RELEASED}
    for src in ctx.by_source:
        m = re.search(r"/(D\d{4})_(archived|authors1tev)", src)
        if src.startswith("<review directory>/out/") and m and (m.group(1), m.group(2)) not in rhe:
            bad.append(("reviewer file of a host-event outside the release", src))
    salt = ctx.dig["salt"]
    D = set(ctx.dig["digests"])
    hits, scanned = [], 0
    for name, b in package_texts(ctx):
        if name == "fixtures/withheld-digests.json.gz":
            continue
        for m in NUM_RE.finditer(b):
            x = abs(float(m.group(0)))
            if x == 0.0 or not math.isfinite(x):
                continue
            scanned += 1
            if sha((salt + x.hex()).encode()) in D:
                hits.append((name, m.group(0).decode()))
    if len(D) != ctx.dig["count"] or ctx.dig["count"] != ctx.prov["withheld_value_scan"]["withheld_numbers"]:
        bad.append("digest count")
    out["withheld"] = {"pass": not bad and not hits, "compared": nm + scanned,
                       "measured": {"withheld_graph_events": len(wge), "masked_fields_checked": nm, "numbers_scanned": scanned,
                                    "withheld_digests": len(D), "digest_hits": hits[:20], "failures": bad[:20]}}


def check_catalogue(ctx, out):
    bad = []
    srcs = ctx.catalogue["sources"]
    ids = [s["id"] for s in srcs]
    if len(set(ids)) != len(ids):
        bad.append("duplicate ids")
    pref = "benchmarks/" + HERE.name + "/"
    for s in srcs:
        p = s["path"]
        if not p.startswith(pref) or not (HERE / p[len(pref):]).is_file():
            bad.append(f"not a file of this package: {p}")
        if s.get("revision") is not None:
            bad.append(f"revision set: {s['id']}")
    for need in ("README.md", "fixtures/release-table.json", "results.json", "verify.py"):
        if not {pref + need, pref + need + ".gz"} & {s["path"] for s in srcs}:
            bad.append(f"missing {need}")
    out["catalogue"] = {"pass": not bad, "compared": len(srcs),
                        "measured": {"rule": "every source path is an existing FILE of this package (dashboard generation accepts "
                                             "blobs only), unique ids, revision left to the dashboard steward",
                                     "sources": len(srcs), "failures": bad}}


def check_hygiene(ctx, out):
    bad = sorted({name for name, b in package_texts(ctx) if private(b)})
    out["hygiene"] = {"pass": not bad, "compared": sum(1 for _ in package_texts(ctx)), "measured": {"files_with_private_strings": bad}}


def check_readme(ctx, out):
    t = (HERE / "README.md").read_text()
    miss = [s for s in README_STATEMENTS if s not in t]
    miss += [x["graph"] for x in ctx.graphs["graphs"] if x["graph"] not in t]
    miss += [x["stable_id"] for x in ctx.graphs["graphs"] if x["stable_id"] not in t]
    out["readme"] = {"pass": not miss, "compared": len(README_STATEMENTS) + 24, "measured": {"missing": miss}}


CHECKS = [check_manifest, check_pins, check_selection, check_ids_cells, check_central_values, check_producer_not_reviewer,
          check_structure, check_chart_transport, check_bubble_relation, check_producer_status, check_release_labels,
          check_review_comparison, check_withheld, check_catalogue, check_hygiene, check_readme]


def run_checks(ctx):
    out = {}
    for c in CHECKS:
        try:
            c(ctx, out)
        except Exception as exc:  # a mutated input that breaks a check counts as that check failing
            out[c.__name__[6:]] = {"pass": False, "compared": 0, "measured": {"exception": repr(exc)[:200]}}
    return out


# ============================================================================================ negative controls
def _v(ctx, key):
    return ctx.vals[key]["charts"]


def _row(ctx, g, ev):
    return next(x for x in ctx.table["released"] if (x["graph"], x["event"]) == (g, ev))


def ctl_ship_withheld(ctx):
    e = copy.deepcopy(ctx.vals["D0160|archived"])
    e["event"] = "authors1tev"
    e["charts"] = {k.replace("archived|", "authors1tev|"): v for k, v in e["charts"].items()}
    ctx.vals["D0160|authors1tev"] = e


def ctl_unmask_record(ctx):
    for e in ctx.rec("producer_record")["per_graph"]:
        if (e["graph"], e["event"]) == ("D0166", "authors1tev"):
            e["charts"] = copy.deepcopy(ctx.vals["D0166|archived"]["charts"])


def ctl_withheld_number(ctx):
    x = abs(_v(ctx, "D0264|archived")["archived|mu=mt|exp"]["graph"]["value"]["0"][0])
    ctx.dig["digests"] = ctx.dig["digests"] + [sha((ctx.dig["salt"] + x.hex()).encode())]
    ctx.dig["count"] += 1
    ctx.prov["withheld_value_scan"]["withheld_numbers"] += 1


def ctl_reviewer_value(ctx):
    e = next(x for x in ctx.cmp["entries"]["D0264|archived"] if (x["chart"], x["part"], x["order"]) == ("mu=mt|exp", "graph", 0))
    _v(ctx, "D0264|archived")["archived|mu=mt|exp"]["graph"]["value"]["0"] = list(e["mine"])


def ctl_other_graph(ctx):
    _v(ctx, "D0264|archived")["archived|mu2=1|raw"]["metric"]["value"]["-1"] = \
        list(_v(ctx, "D0270|archived")["archived|mu2=1|raw"]["metric"]["value"]["-1"])


def ctl_alter_u(ctx):
    _v(ctx, "D0559|authors1tev")["authors1tev|mu2=1|raw"]["longitudinal"]["u_abs"]["0"] *= 2


def ctl_drop_nc_label(ctx):
    r = _row(ctx, "D0263", "archived")
    r["labels"] = r["labels"][1:]


def ctl_drop_sign(ctx):
    r = _row(ctx, "D0166", "archived")
    r["labels"] = [x for x in r["labels"] if x != SIGN]


def ctl_drop_archived_only(ctx):
    r = _row(ctx, "D0546", "archived")
    r["labels"] = [x for x in r["labels"] if x != ARCH_ONLY]


def ctl_drop_u_res(ctx):
    L = next(x for x in ctx.graphs["graphs"] if x["graph"] == "D0559")["labels_by_event"]["authors1tev"]
    L.remove(U_RES)


def ctl_weaken_precision(ctx):
    r = _row(ctx, "D0545", "archived")
    r["precision_label"] = r["precision_label"].split(" (coarser")[0]


def ctl_wrong_cell(ctx):
    next(x for x in ctx.graphs["graphs"] if x["graph"] == "D0160")["cell"] = "gg-two_loop_born-0"


def ctl_flip_reviewer(ctx):
    for g in ARCHIVED_ONLY["D0166"]:
        for c in ctx.mine[("D0166", "archived", "")]["graphs"][g]["charts"].values():
            for p in c.values():
                p["value"] = {k: [-z[0], -z[1]] for k, z in p["value"].items()}


def ctl_catalogue_dir(ctx):
    ctx.catalogue["sources"].append({"id": "x-fixtures", "title": "x", "path": "benchmarks/" + HERE.name + "/fixtures", "revision": None})


def ctl_account_label(ctx):
    ctx.extra_files["fixtures/notes.txt"] = ("computed by " + "L" + "L").encode()


CONTROLS = [  # (name, mutation, checks that must fail, and only these)
    ("ship_withheld_graph_event", ctl_ship_withheld, ["selection", "withheld"]),
    ("unmask_withheld_record_entry", ctl_unmask_record, ["withheld"]),
    ("withheld_number_in_a_file", ctl_withheld_number, ["withheld"]),
    ("reviewer_value_instead_of_producer", ctl_reviewer_value, ["central_values", "chart_transport", "producer_not_reviewer",
                                                                 "producer_status", "review_comparison", "structure"]),
    ("other_graph_value_substituted", ctl_other_graph, ["bubble_relation", "central_values", "chart_transport",
                                                       "review_comparison", "structure"]),
    ("alter_one_u", ctl_alter_u, ["central_values", "review_comparison", "structure"]),
    ("drop_near_cancellation_label", ctl_drop_nc_label, ["release_labels"]),
    ("drop_sign_control_note", ctl_drop_sign, ["release_labels"]),
    ("drop_archived_only_flag", ctl_drop_archived_only, ["release_labels"]),
    ("drop_u_resolution_label", ctl_drop_u_res, ["release_labels"]),
    ("weaken_precision_label", ctl_weaken_precision, ["release_labels"]),
    ("wrong_cell", ctl_wrong_cell, ["ids_cells"]),
    ("flip_reviewer_sign", ctl_flip_reviewer, ["review_comparison"]),
    ("directory_in_catalogue", ctl_catalogue_dir, ["catalogue"]),
    ("account_label_in_a_file", ctl_account_label, ["hygiene"]),
]


def run_controls(base):
    res = {}
    for name, mut, want in CONTROLS:
        ctx = copy.deepcopy(base)
        mut(ctx)
        out = run_checks(ctx)
        failed = sorted(k for k, v in out.items() if not v["pass"])
        res[name] = {"failed_checks": failed, "expected": want, "pass": want is not None and failed == sorted(want)}
    return res


def run():
    ctx = Ctx()
    checks = run_checks(ctx)
    controls = run_controls(ctx)
    return {"schema": "gg-wp5-box-batch1-two-ggg/results/1",
            "all_checks_pass": all(v["pass"] for v in checks.values()),
            "all_controls_fail_as_required": all(v["pass"] for v in controls.values()),
            "checks": checks, "negative_controls": controls}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--write", action="store_true")
    a = ap.parse_args()
    res = run()
    text = json.dumps(res, indent=1, sort_keys=True) + "\n"
    for k, v in res["checks"].items():
        print("%-22s %s  (%s compared)" % (k, "PASS" if v["pass"] else "FAIL", v["compared"]))
    for k, v in res["negative_controls"].items():
        print("control %-36s %s  fails: %s" % (k, "ok" if v["pass"] else "NOT AS REQUIRED", ", ".join(v["failed_checks"])))
    ok = res["all_checks_pass"] and res["all_controls_fail_as_required"]
    if a.write:
        (HERE / "results.json").write_text(text)
        print("wrote results.json sha256 %s" % hashlib.sha256(text.encode()).hexdigest())
    else:
        same = (HERE / "results.json").is_file() and (HERE / "results.json").read_text() == text
        print("results.json regenerated identically (sha256 %s)" % hashlib.sha256(text.encode()).hexdigest() if same else "results.json DIFFERS from this run")
        ok = ok and same
    print("ALL PASS" if ok else "FAILURES")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
