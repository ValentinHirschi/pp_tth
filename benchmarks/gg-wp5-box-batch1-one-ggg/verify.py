#!/usr/bin/env python3
"""Standard-library verifier of the WP5 v5 batch-1 gg box graphs with one three-gluon vertex in the host (18 graphs,
24 graph-events) of g g -> t tbar H at two loops: 6 light-quark-loop graphs (n_l^1) and 12 ghost-loop and gluon-loop
graphs (n_l^0). Values and uncertainties are the producer's, unchanged; the release table is the reviewer's binding
unified table; 60 graph-events of the batch are withheld and none of their values ships.

Run from a checkout or a clean `git archive` of the repository (no network, no private path, no third-party module):
    python3 -B -I verify.py            # all checks and negative controls; compares with results.json; exit code 0 = pass
    python3 -B -I verify.py --write    # regenerate results.json (release steward only)

Checks:
  manifest            sha256 of every package file against MANIFEST.sha256; no unlisted or missing file
  pins                the four record copies name the pinned record sha256; every byte-exact copy has the sha256 of its
                      original; every masked or redacted copy names it; every original is the one the producer's record
                      (files_sha256) or the review (sha256_pins) cites; provenance file hashes
  selection           24 released graph-events (D0464, D0466, D0471, D0477 at 500 GeV only; D0494, D0505 at both events),
                      equal in the release values, the release table, the binding table and the reviewer's comparison;
                      60 withheld (18 two-ggg X4a2ee4496e, 18 unconverged 1 TeV, 24 not computed X3e34784514)
  ids_cells           one stable id per graph (32 hex), unique, equal to the producer's, the reviewer's and the dashboard's
                      graph_id; light-quark loop -> gg-two_loop_born-1 (6), ghost and gluon loop -> gg-two_loop_born-0 (12)
  central_values      every released per-graph entry equals the producer's record entry (bit for bit), and every released
                      value and u_abs equals the producer column of the reviewer's comparison
  producer_not_reviewer
                      no released value is the reviewer's value (where the two differ)
  structure           4 charts x 3 parts x eps^-4..eps^0, finite; U_abs = max u_abs; M = max |graph coefficient| over the
                      charts; U_over_M = U_abs / M; max_U_over_M; graph = metric + longitudinal to 1e-14 M
  chart_transport     mu2=1 exp, mu=mt raw and mu=mt exp equal exact exp(l eps) transport of mu2=1 raw (l = 2 gamma_E,
                      2 ln m_t^2, both; m_t = 173.3 / 175 GeV) to 1e-9 of the largest coefficient
  bubble_relation     ghost-loop and gluon-loop metric and longitudinal parts equal (C_A/T_F) c_X/c times the light-quark
                      loop's, as exact series in eps, to 1e-12 of the largest coefficient
  producer_status     the producer's per-chart near-cancellation labels, eps^0 relative uncertainties and status strings
                      recomputed from the released values with the producer's rule (v5lib.graph_entry / graph_status)
  release_labels      every released row's labels: the near-cancellation labels of the producer's entry, the exact route
                      label of its route_label, the archived-only flag where the 1 TeV event is withheld; equal to the
                      binding table (redaction applied); the review's u-resolution note as the release-wide label
  review_comparison   the reviewer's comparison recomputed from the released values and the shipped reviewer values
                      (u_mine = 3 err + 1e-12 |mine|, s = hypot(u, u_mine), floor 1e-7 max|mine| per chart and part, PASS
                      Delta <= max(3 s, floor)): every entry, the per-graph-event statistics, the table's max Delta/s, signs
  withheld            no withheld graph-event in the release values or the reviewer copies; every withheld per-graph entry,
                      host-level pySecDec comparison and 1 TeV host-piece number is null in the record copies; no number
                      of any package file has a digest in fixtures/withheld-digests.json
  hygiene             no private path, user or host name, account label, quota-receipt name or e-mail in any package file
  readme              every graph name, stable id and required statement appears in README.md
Negative controls (in memory; each must make exactly its stated checks fail):
  ship_withheld_graph_event, unmask_withheld_record_entry, withheld_number_in_a_file, reviewer_value_instead_of_producer,
  other_graph_value_substituted, alter_one_u, drop_near_cancellation_label, drop_archived_only_flag, drop_u_resolution_label,
  wrong_cell, flip_reviewer_sign, account_label_in_a_file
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
RECORDS = {"producer_record": "79ece55777707a7afcbb1e95b7f101ee710a85260d7cb4382b328c9dfbdf93ba",
           "producer_addendum_r3": "e587f1311847b4417995b93933677f9cf9cc29aab2b6280d9b67269b50ac7831",
           "independent_review": "5233311934b55fcb50ae2c066396d175f1f6ee2ea03e75212eb8d85b81f9831c",
           "independent_review_supplement": "f0a53a08bf1e2b607432d349622c25327b45f230dbc53bcd2dee1fecacbedcf7"}
EVENTS = ("archived", "authors1tev")
MT = {"archived": 173.3, "authors1tev": 175.0}
EG = 0.5772156649015329
ORD = [-4, -3, -2, -1, 0]
CH = ("mu2=1|exp", "mu2=1|raw", "mu=mt|exp", "mu=mt|raw")
PARTS = ("graph", "longitudinal", "metric")
ARCHIVED_ONLY = {"D0464": ["D0344", "D0821", "D0464"], "D0466": ["D0346", "D0824", "D0466"],
                 "D0471": ["D0354", "D0838", "D0471"], "D0477": ["D0360", "D0847", "D0477"]}
BOTH = {"D0494": ["D0374", "D0866", "D0494"], "D0505": ["D0388", "D0889", "D0505"]}
RELEASED = sorted([(g, "archived") for h in ARCHIVED_ONLY for g in ARCHIVED_ONLY[h]] +
                  [(g, ev) for h in BOTH for g in BOTH[h] for ev in EVENTS])
GRAPHS = sorted({g for g, _ in RELEASED})
WITHHELD_COUNTS = {"X4a2ee4496e": 18, "1 TeV not converged": 18, "X3e34784514": 24}
CELL = {"light-quark loop": "gg-two_loop_born-1", "ghost loop": "gg-two_loop_born-0", "gluon loop": "gg-two_loop_born-0"}
ROUTE = {"two-route": "producer route: two-route (metric and longitudinal cross-checked by producer); values independently "
                      "confirmed by this review",
         "metric two-route, longitudinal single-route (route A)": "producer route: metric two-route, longitudinal single-route "
                                                                  "(route A); longitudinal piece independently confirmed only by this review"}
ARCH_ONLY = "archived only: authors1tev withheld (not converged)"
U_RES = ("u resolution (independent review): producer u not confirmable below ~1e-6 M: my integration errors are coarser than "
         "producer quoted u; no u understated, but Delta/u_producer reaches 2.77e+03 (my error dominated).")
REVIEWER = "Claude Opus 5.5, fresh context, independent account"
CMP_SRC = "<review directory>/out/cmp/compare-final.json"
FITRES = 1e-12
README_STATEMENTS = [
    REVIEWER, "f0a53a08", "24", "60", "18", "gg-two_loop_born-1", "gg-two_loop_born-0", "500 GeV", "1 TeV", "173.3", "175 GeV",
    "archived only", "near-cancellation", "two-route", "route A", "~1e-6 M", "2.77e+03", "X4a2ee4496e", "X3e34784514",
    "not converged", "withheld", "masked", "redaction", "digest", "u_abs", "pySecDec", "python3 -B -I verify.py", "not_started",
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
        self.recs = {k: json.loads(raw(f"fixtures/records/{k}.json")) for k in RECORDS}
        self.copies = {}
        for rel in self.prov["shipped_copies"]:
            b = (HERE / rel).read_bytes()
            self.copies[rel] = gzip.decompress(b) if rel.endswith(".gz") else b
        self.by_source = {v["source"]: k for k, v in self.prov["shipped_copies"].items()}
        self.cmp = self.content(CMP_SRC)
        self.mine = {}
        for src in self.by_source:
            m = re.fullmatch(r"<review directory>/out/mine-final/(D\d{4})_(archived|authors1tev)(_ggg_mixed)?\.json", src)
            if m:
                self.mine[(m.group(1), m.group(2), m.group(3) or "")] = self.content(src)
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
    out["manifest"] = {"pass": not mism and not unl and not miss, "compared": len(listed),
                       "measured": {"files": len(listed), "mismatches": mism, "unlisted": unl, "missing": miss,
                                    "results_json": "checked by regeneration, not by hash"}}


def check_pins(ctx, out):
    bad = []
    for k, h in RECORDS.items():
        if ctx.recs[k]["source_record"]["sha256"] != h or ctx.prov["records_sha256"][k] != h:
            bad.append("record " + k)
    pcited = ctx.rec("producer_record")["files_sha256"]
    rcited = {}
    for k in ("independent_review", "independent_review_supplement"):
        P = ctx.rec(k)["sha256_pins"]
        for kind in ("code", "outputs", "receipts"):
            rcited.update(P.get(kind) or {})
    pre = ctx.rec("independent_review_supplement")["preregistration"]
    rcited[pre["file"]] = pre["sha256"]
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
        elif info["sha256_of_original"] not in b.decode("utf-8", "replace").split("\n", 2)[0] + b.decode("utf-8", "replace").split("\n", 2)[1]:
            bad.append(rel + " (header)")
        cited = pcited.get(info["source"], rcited.get(info["source"]))
        if cited is None or cited != info["sha256_of_original"]:
            bad.append(rel + " (cited)")
        n_cited += 1
    for rel, h in ctx.prov["files_sha256"].items():
        b = ctx.copies[rel] if rel in ctx.copies else raw(rel[:-3] if rel.endswith(".gz") else rel)
        if sha(b) != h:
            bad.append(rel)
    out["pins"] = {"pass": not bad, "compared": 2 * len(RECORDS) + 2 * n_cited + len(ctx.prov["files_sha256"]),
                   "measured": {"shipped_copies": len(ctx.prov["shipped_copies"]), "copies_whose_original_a_record_cites": n_cited,
                                "listed_files": len(ctx.prov["files_sha256"]), "mismatches": bad}}


def withheld_category(r):
    if r["event"] == "authors1tev" and r["reason"].startswith("authors1tev not converged"):
        return "1 TeV not converged"
    if r["family"] == "X4a2ee4496e":
        return "X4a2ee4496e"
    if r["family"].startswith("X3e34784514"):
        return "X3e34784514"
    return "other"


def check_selection(ctx, out):
    sup = ctx.rec("independent_review_supplement")["unified_release_table"]
    sets = {"release values": sorted(tuple(k.split("|")) for k in ctx.vals),
            "release table": sorted((r["graph"], r["event"]) for r in ctx.table["released"]),
            "binding table": sorted((r["graph"], r["event"]) for r in sup if r["verdict"] == "release-with-label"),
            "reviewer comparison": sorted(tuple(k.split("|")) for k in ctx.cmp["graph_events"]),
            "reviewer entries": sorted(tuple(k.split("|")) for k in ctx.cmp["entries"])}
    bad = [k for k, v in sets.items() if v != RELEASED]
    wt = [(r["graph"], r["event"]) for r in ctx.table["withheld"]]
    ws = [(r["graph"], r["event"]) for r in sup if r["verdict"] == "withhold"]
    cnt = {}
    for r in ctx.table["withheld"]:
        cnt[withheld_category(r)] = cnt.get(withheld_category(r), 0) + 1
    if wt != ws or len(wt) != 60 or cnt != WITHHELD_COUNTS or set(wt) & set(RELEASED):
        bad.append(("withheld", len(wt), cnt))
    if ctx.table["counts"] != {"release-with-label": 24, "withhold": 60, "graphs_released": 18,
                               "graph_events_by_cell": {"gg-two_loop_born-1": 6, "gg-two_loop_born-0": 18}}:
        bad.append("counts")
    out["selection"] = {"pass": not bad, "compared": len(sets) * 24 + 60,
                        "measured": {"released_graph_events": len(RELEASED), "graphs": len(GRAPHS), "withheld": cnt, "failures": bad}}


def check_ids_cells(ctx, out):
    bad = []
    rows = ctx.rows()
    gl = {x["graph"]: x for x in ctx.graphs["graphs"]}
    sup = {(r["graph"], r["event"]): r for r in ctx.rec("independent_review_supplement")["unified_release_table"]}
    if sorted(gl) != GRAPHS:
        bad.append("graph list")
    for g in GRAPHS:
        x = gl[g]
        sid = x["stable_id"]
        if not re.fullmatch(r"[0-9a-f]{32}", sid) or x["cell"] != CELL[x["bubble"]]:
            bad.append((g, "id or cell"))
        d = x["dashboard_row_at_parent"]
        if d["graph_id"] != sid or d["name"] != g or d["status"] != "not_started":
            bad.append((g, "dashboard"))
        if any(o["graph_id"] == sid for o in x["same_name_in_other_cell"]):
            bad.append((g, "collision"))
        for ev in EVENTS:
            if (g, ev) in rows:
                if (ctx.vals[f"{g}|{ev}"]["graph_id"] != sid or rows[(g, ev)]["stable_id"] != sid or rows[(g, ev)]["cell"] != x["cell"]
                        or sup[(g, ev)]["graph_id"] != sid):
                    bad.append((g, ev, "id"))
    ids = [x["stable_id"] for x in ctx.graphs["graphs"]]
    ncell = {c: sum(x["cell"] == c for x in ctx.graphs["graphs"]) for c in ("gg-two_loop_born-1", "gg-two_loop_born-0")}
    if len(set(ids)) != 18 or ncell != {"gg-two_loop_born-1": 6, "gg-two_loop_born-0": 12} or ctx.graphs["stable_id_collisions"]:
        bad.append(("ids", len(set(ids)), ncell))
    out["ids_cells"] = {"pass": not bad, "compared": 18 * 6 + 24 * 4,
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
    bad, worst_sum = [], 0.0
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
        if mx != v["max_U_over_M"]:
            bad.append((g, ev, "max_U_over_M"))
    out["structure"] = {"pass": not bad, "compared": len(RELEASED) * 4 * 3,
                        "measured": {"worst_graph_minus_parts_over_M": worst_sum, "tolerance": 1e-14, "failures": bad[:20]}}


def check_chart_transport(ctx, out):
    bad, worst, at, worst_u = [], 0.0, None, 0.0
    for g, ev in RELEASED:
        C = ctx.vals[f"{g}|{ev}"]["charts"]
        L2 = 2 * math.log(MT[ev] ** 2)
        for p in PARTS:
            base = ser(C[f"{ev}|mu2=1|raw"][p])
            for c, lam in (("mu2=1|exp", 2 * EG), ("mu=mt|raw", L2), ("mu=mt|exp", L2 + 2 * EG)):
                e = C[f"{ev}|{c}"][p]
                t, tg = transport(base, lam), ser(e)
                S = max(abs(tg[n]) for n in ORD)
                d = max(abs(t[n] - tg[n]) for n in ORD)
                if d / S > worst:
                    worst, at = d / S, [g, ev, c, p]
                worst_u = max(worst_u, d / e["U_abs"])
                if d > 1e-9 * S:
                    bad.append((g, ev, c, p))
    out["chart_transport"] = {"pass": not bad, "compared": len(RELEASED) * 9,
                              "measured": {"worst_over_largest_coefficient": worst, "at": at, "tolerance": 1e-9,
                                           "worst_over_U_abs": worst_u, "failures": bad}}


def check_bubble_relation(ctx, out):
    bad, worst, at, n = [], 0.0, None, 0
    for hosts in (ARCHIVED_ONLY, BOTH):
        for h, gs in hosts.items():
            for ev in (("archived",) if hosts is ARCHIVED_ONLY else EVENTS):
                byb = {ctx.vals[f"{g}|{ev}"]["bubble"]: ctx.vals[f"{g}|{ev}"] for g in gs}
                q = byb["light-quark loop"]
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
        return "flagged: " + "; ".join(reasons + labels)
    if labels:
        return "ok, labelled near-cancellation: " + "; ".join(labels)
    return "ok"


def check_producer_status(ctx, out):
    bad, nlab = [], 0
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
                elif "label" in e or "eps0_relative_uncertainty" in e:
                    bad.append((g, ev, c, p, "unexpected label"))
        st = producer_status(v, ev)
        if st != v["status"] or not st.startswith("ok"):
            bad.append((g, ev, "status"))
    out["producer_status"] = {"pass": not bad, "compared": len(RELEASED) * 7,
                              "measured": {"near_cancellation_labels": nlab, "failures": bad}}


def expected_labels(v, g, ev):
    labs = ["near-cancellation [%s %s]: %s" % (c, p, v["charts"][c][p]["label"]) for c in v["charts"] for p in v["charts"][c]
            if "label" in v["charts"][c][p]]
    labs.append(ROUTE[v["route_label"]])
    if v["host"] in ARCHIVED_ONLY and ev == "archived":
        labs.append(ARCH_ONLY)
    return labs


def check_release_labels(ctx, out):
    bad, n = [], 0
    rows = ctx.rows()
    sup = {(r["graph"], r["event"]): r for r in ctx.rec("independent_review_supplement")["unified_release_table"]}
    rv = ctx.rec("independent_review")["failed_or_unmet_first"][2]
    if ctx.table["release_wide_label"] != U_RES or "u resolution (independent review): " + rv != U_RES:
        bad.append("release-wide label")
    gl = {x["graph"]: x for x in ctx.graphs["graphs"]}
    for g, ev in RELEASED:
        r = rows[(g, ev)]
        want = expected_labels(ctx.vals[f"{g}|{ev}"], g, ev)
        n += len(want) + 1
        if r["labels"] != want:
            bad.append((g, ev, "labels"))
        if r["binding_row"] != sup[(g, ev)] or sup[(g, ev)]["labels"] != r["labels"] or sup[(g, ev)]["verdict"] != "release-with-label":
            bad.append((g, ev, "binding row"))
        if r["release_wide_label"] != U_RES or gl[g]["labels_by_event"].get(ev) != r["labels"] + [U_RES]:
            bad.append((g, ev, "release-wide"))
        if (ev == "archived" and ctx.vals[f"{g}|{ev}"]["host"] in ARCHIVED_ONLY) != gl[g]["archived_only"] or \
                gl[g]["released_events"] != [e for e in EVENTS if (g, e) in rows]:
            bad.append((g, ev, "archived-only flag"))
    out["release_labels"] = {"pass": not bad, "compared": n, "measured": {"labels": n, "failures": bad}}


def compare_one(v, mg, ev, sgn=1.0):
    ents = []
    for ch in ("mu2=1|raw", "mu2=1|exp", "mu=mt|raw", "mu=mt|exp"):
        for part in ("graph", "metric", "longitudinal"):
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
                vd = "PASS" if D <= max(3 * s, f) else "MARGINAL" if D <= max(10 * s, 10 * f) else "FAIL"
                ents.append({"chart": ch, "part": part, "order": n, "producer": [lv.real, lv.imag], "mine": [M[n].real, M[n].imag],
                             "Delta": D, "u_producer": uL, "u_mine": um, "s": s, "floor": f, "M_mine": Mmax, "verdict": vd,
                             "Delta_over_s": D / s if s > 0 else None, "rel_to_M": D / Mmax if Mmax else None})
    return ents


def check_review_comparison(ctx, out):
    bad, n = [], 0
    rows = ctx.rows()
    worst = 0.0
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
        mds = max(e["Delta_over_s"] for e in ents if e["Delta_over_s"] is not None)
        worst = max(worst, mds)
        want = {"verdict": "PASS", "n_entries": 60, "n_pass": sum(e["verdict"] == "PASS" for e in ents), "n_fail": 0,
                "flipped_biting_entries": len(bite), "sign_confirmed": len(bite) > 0, "max_Delta_over_s": mds,
                "max_Delta_over_u_producer": max(e["Delta"] / e["u_producer"] for e in ents if e["u_producer"] > 0),
                "u_producer_understated_entries": sum(e["Delta"] > 3 * e["s"] and e["Delta"] > 3 * e["u_mine"] for e in ents)}
        if any(G[k] != x for k, x in want.items()) or want["n_pass"] != 60 or not want["sign_confirmed"]:
            bad.append((g, ev, "statistics"))
        br = r["binding_row"]
        if (br["max_Delta_over_s"] != mds or br["sign_confirmed"] is not True or br["review_verdict"] != "PASS"
                or br["u_producer_understated_entries"] != 0 or r["review_max_Delta_over_u_producer"] != want["max_Delta_over_u_producer"]):
            bad.append((g, ev, "table"))
    ctl = [c for c in ctx.cmp["controls"].values() if (c["graph"], c["event"]) in set(RELEASED)]
    if not ctl or any(c["verdict"] != "FAIL" or not c["bites"] for c in ctl):
        bad.append("controls")
    mixed = ctx.mine.get(("D0466", "archived", "_ggg_mixed"))
    nm = 0
    for g in ARCHIVED_ONLY["D0466"]:
        if mixed is None or g not in mixed["graphs"]:
            continue
        e2 = []
        for ch in ("mu2=1|raw", "mu2=1|exp", "mu=mt|raw", "mu=mt|exp"):
            sub = {"charts": {f"archived|{ch}": {"metric": ctx.vals[f"{g}|archived"]["charts"][f"archived|{ch}"]["metric"]}}}
            mg = {"charts": {ch: {"metric": mixed["graphs"][g]["charts"][ch]["metric"]}}}
            for part in ("metric",):
                L, Mv = sub["charts"][f"archived|{ch}"][part], mg["charts"][ch][part]
                M = {k: cx(Mv["value"][str(k)]) for k in ORD}
                f = 1e-7 * max(abs(M[k]) for k in ORD)
                for k in ORD:
                    s = math.hypot(L["u_abs"][str(k)], 3 * Mv["err"][str(k)] + FITRES * abs(M[k]))
                    e2.append(abs(cx(L["value"][str(k)]) - M[k]) > max(10 * s, 10 * f))
        nf = sum(e2)
        c = ctx.cmp["controls"].get(f"ggg_mixed|{g}|archived")
        nm += 1
        if c is None or c["n_fail"] != nf or nf == 0:
            bad.append((g, "ggg_mixed control"))
    out["review_comparison"] = {"pass": not bad, "compared": n + len(RELEASED) * 10 + len(ctl) + nm,
                                "measured": {"entries": n, "max_Delta_over_s": worst, "controls_on_released": len(ctl),
                                             "ggg_mixed_recomputed": nm, "failures": bad}}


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
    sup = ctx.rec("independent_review_supplement")["unified_release_table"]
    wge = {(r["graph"], r["event"]) for r in sup if r["verdict"] == "withhold"}
    whe = {(r["host"], r["event"]) for r in sup if r["verdict"] == "withhold"}
    nm = 0
    for e in pr["per_graph"]:
        if (e["graph"], e["event"]) in wge:
            for k in ("charts", "M", "host_piece_u", "pySecDec"):
                nm += 1
                if e.get(k) is not None:
                    bad.append((e["graph"], e["event"], k))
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
        if any(tuple(k.split("|")) in wge for k in ctx.cmp[key]):
            bad.append("withheld graph-event in the reviewer comparison")
    rhe = {(ctx.vals[f"{g}|{ev}"]["host"], ev) for g, ev in RELEASED}
    for src in ctx.by_source:
        m = re.search(r"/(D\d{4})_(archived|authors1tev)", src)
        if src.startswith("<review directory>/out/") and m and (m.group(1), m.group(2)) not in rhe:
            bad.append(("reviewer file of a withheld host-event", src))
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


def check_hygiene(ctx, out):
    bad = sorted({name for name, b in package_texts(ctx) if private(b)})
    out["hygiene"] = {"pass": not bad, "compared": sum(1 for _ in package_texts(ctx)), "measured": {"files_with_private_strings": bad}}


def check_readme(ctx, out):
    t = (HERE / "README.md").read_text()
    miss = [s for s in README_STATEMENTS if s not in t]
    miss += [x["graph"] for x in ctx.graphs["graphs"] if x["graph"] not in t]
    miss += [x["stable_id"] for x in ctx.graphs["graphs"] if x["stable_id"] not in t]
    out["readme"] = {"pass": not miss, "compared": len(README_STATEMENTS) + 36, "measured": {"missing": miss}}


CHECKS = [check_manifest, check_pins, check_selection, check_ids_cells, check_central_values, check_producer_not_reviewer,
          check_structure, check_chart_transport, check_bubble_relation, check_producer_status, check_release_labels,
          check_review_comparison, check_withheld, check_hygiene, check_readme]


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


def ctl_ship_withheld(ctx):
    e = copy.deepcopy(ctx.vals["D0466|archived"])
    e["event"] = "authors1tev"
    e["charts"] = {k.replace("archived|", "authors1tev|"): v for k, v in e["charts"].items()}
    ctx.vals["D0466|authors1tev"] = e


def ctl_unmask_record(ctx):
    for e in ctx.rec("producer_record")["per_graph"]:
        if (e["graph"], e["event"]) == ("D0466", "authors1tev"):
            e["charts"] = copy.deepcopy(ctx.vals["D0466|archived"]["charts"])


def ctl_withheld_number(ctx):
    x = abs(_v(ctx, "D0346|archived")["archived|mu=mt|exp"]["graph"]["value"]["0"][0])
    ctx.dig["digests"] = ctx.dig["digests"] + [sha((ctx.dig["salt"] + x.hex()).encode())]
    ctx.dig["count"] += 1
    ctx.prov["withheld_value_scan"]["withheld_numbers"] += 1


def ctl_reviewer_value(ctx):
    e = next(x for x in ctx.cmp["entries"]["D0346|archived"] if (x["chart"], x["part"], x["order"]) == ("mu=mt|exp", "graph", 0))
    _v(ctx, "D0346|archived")["archived|mu=mt|exp"]["graph"]["value"]["0"] = list(e["mine"])


def ctl_other_graph(ctx):
    _v(ctx, "D0354|archived")["archived|mu2=1|raw"]["metric"]["value"]["-1"] = \
        list(_v(ctx, "D0360|archived")["archived|mu2=1|raw"]["metric"]["value"]["-1"])


def ctl_alter_u(ctx):
    e = _v(ctx, "D0505|authors1tev")["authors1tev|mu2=1|raw"]["longitudinal"]
    e["u_abs"]["0"] *= 2


def ctl_drop_nc_label(ctx):
    r = next(x for x in ctx.table["released"] if (x["graph"], x["event"]) == ("D0866", "authors1tev"))
    r["labels"] = r["labels"][1:]


def ctl_drop_archived_only(ctx):
    r = next(x for x in ctx.table["released"] if (x["graph"], x["event"]) == ("D0471", "archived"))
    r["labels"] = [x for x in r["labels"] if x != ARCH_ONLY]


def ctl_drop_u_res(ctx):
    next(x for x in ctx.graphs["graphs"] if x["graph"] == "D0889")["labels_by_event"]["authors1tev"].pop()


def ctl_wrong_cell(ctx):
    next(x for x in ctx.graphs["graphs"] if x["graph"] == "D0464")["cell"] = "gg-two_loop_born-0"


def ctl_flip_reviewer(ctx):
    for g in ARCHIVED_ONLY["D0477"]:
        for c in ctx.mine[("D0477", "archived", "")]["graphs"][g]["charts"].values():
            for p in c.values():
                p["value"] = {k: [-z[0], -z[1]] for k, z in p["value"].items()}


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
    ("drop_archived_only_flag", ctl_drop_archived_only, ["release_labels"]),
    ("drop_u_resolution_label", ctl_drop_u_res, ["release_labels"]),
    ("wrong_cell", ctl_wrong_cell, ["ids_cells"]),
    ("flip_reviewer_sign", ctl_flip_reviewer, ["review_comparison"]),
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
    return {"schema": "gg-wp5-box-batch1-one-ggg/results/1",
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
