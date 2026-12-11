#!/usr/bin/env python3
"""Standard-library verifier of the WP5 v5 batch-2 gg box graphs of g g -> t tbar H at two loops (9 graphs, 15 graph-events):
3 light-quark-loop graphs (n_l^1) and 6 ghost-loop and gluon-loop graphs (n_l^0) of hosts D0492, D0499 (family X46cee4b052,
one three-gluon vertex in the host) and D0156 (family X4d7f8148ea). Values and uncertainties are the producer's, unchanged;
the release table is the independent review's binding table (6 release, 9 release with label); 21 graph-events of the
reviewed batch are withheld and none of their values ships.

Run from a checkout or a clean `git archive` of the repository (no network, no private path, no third-party module):
    python3 -B -I verify.py            # all checks and negative controls; compares with results.json; exit code 0 = pass
    python3 -B -I verify.py --write    # regenerate results.json (release steward only)

Checks:
  manifest            sha256 of every package file against MANIFEST.sha256; no unlisted or missing file; the listed files are
                      exactly the provenance list plus README.md and verify.py
  pins                the two record copies name the pinned record sha256; every shipped copy names the sha256 of its
                      original, which a record cites (producer files_sha256, review pins or files_sha256); byte-exact copies
                      hash to it; provenance hashes of every fixture
  selection           15 released graph-events (hosts D0492, D0499 at both events; D0156 at 500 GeV only), equal in the release
                      values, the release table, the review record's table and the reviewer's comparison; 6 release and
                      9 release-with-label; 21 withheld
  ids_cells           one stable id per graph (32 hex), unique, equal to the producer's, the reviewer's and the dashboard's
                      graph_id; light-quark loop -> gg-two_loop_born-1 (3), ghost and gluon loop -> gg-two_loop_born-0 (6);
                      every dashboard row not_started at the parent commit; the move
  central_values      every released per-graph entry equals the producer record entry (bit for bit); every released value and
                      u_abs equals the producer column of the reviewer's comparison
  producer_not_reviewer
                      no released value is the reviewer's value (where the two differ)
  structure           4 charts x 3 parts x eps^-4..eps^0, finite; U_abs = max u_abs; M = max |graph coefficient|; U_over_M =
                      U_abs / M; max_U_over_M <= 1e-3; graph = metric + longitudinal to 1e-14 M
  chart_transport     mu2=1 exp, mu=mt raw and mu=mt exp against exact exp(l eps) transport of mu2=1 raw (l = 2 gamma_E,
                      2 ln m_t^2, both): every order within 1e-9 M (M = the graph-event's largest graph coefficient), or
                      else within 0.2 of the producer's own u_abs of that order (the review's transport_vs_u reading); measured:
                      every chart within 1e-9 M
  bubble_relation     the ghost-loop and gluon-loop graphs of a host equal (C_A/T_F) c_X/c times its light-quark-loop graph,
                      metric and longitudinal parts, as exact series in eps, to 1e-12
  producer_status     the producer's near-cancellation labels, eps^0 relative uncertainties and status strings recomputed from
                      the released values with the producer's rule; no released graph-event is flagged
  release_labels      every released row's labels equal the review's public_labels_verbatim, recomputed: the producer's
                      near-cancellation labels "<chart> <part>: <label>" and the route label + " (independently confirmed by
                      this review)"; release-with-label exactly where a near-cancellation label exists; graphs.json labels,
                      archived-only flag (host D0156) and caveats
  review_comparison   the reviewer's 900 entries recomputed (Delta = |mine - prod|, s = hypot(u_prod, u_mine), floor = 1e-7
                      max|mine| per chart and part; PASS Delta <= max(3 s, floor), MARGINAL <= 10x): every verdict and count,
                      max Delta/s of the table, the sign test (flipped producer values FAIL on the reviewer's biting entries,
                      |mine| > 10 s), the u audit (0 understated)
  withheld            no withheld graph-event in the release values, the table's released rows or the reviewer's comparison;
                      every per-graph entry outside the release and every host-level pySecDec comparison outside the 5 released
                      host-events is null in the producer copy; every withheld statistic is null in the review copy; no number
                      of any package file has a digest in fixtures/withheld-digests.json
  catalogue           catalogue-entry.json lists only existing FILES of this package, unique ids, revision unset
  hygiene             no private path root, user or host name, account label, at-sign or private suffix in any package file
                      (names and roots are matched by sha256, so none of them is spelled in this file)
  readme              every graph name, stable id and required statement appears in README.md
Negative controls (in memory; each must make exactly its stated checks fail):
  ship_withheld_graph_event, unmask_withheld_record_entry, withheld_number_in_a_file, reviewer_value_instead_of_producer,
  other_graph_value_substituted, alter_one_u, drop_near_cancellation_label, drop_route_label, label_as_release,
  drop_archived_only_flag, wrong_cell, flip_reviewer_sign, directory_in_catalogue, account_label_in_a_file, private_root_in_a_file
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
RECORDS = {"producer_record": "1084356ee2ba64b29378367ae0360be40dbeb308c08a079568ebcda8c8a895be",
           "independent_review": "855f9e9155966c3979dab6289a2cfcc49e33eabdd4b6f8f7093ff9c43390b159"}
EVENTS = ("archived", "authors1tev")
MT = {"archived": 173.3, "authors1tev": 175.0}
EG = 0.5772156649015329
ORD = [-4, -3, -2, -1, 0]
CH = ("mu2=1|exp", "mu2=1|raw", "mu=mt|exp", "mu=mt|raw")
PARTS = ("graph", "longitudinal", "metric")
HOSTS = {"D0492": ["D0492", "D0372", "D0863"], "D0499": ["D0499", "D0382", "D0880"], "D0156": ["D0156", "D0265", "D0547"]}
BOTH = ("D0492", "D0499")
ARCHIVED_ONLY = ("D0156",)
RELEASED = sorted([(g, ev) for h in BOTH for g in HOSTS[h] for ev in EVENTS] + [(g, "archived") for h in ARCHIVED_ONLY for g in HOSTS[h]])
RELEASED_HE = sorted({(h, ev) for h in HOSTS for g, ev in RELEASED if g in HOSTS[h]})
N_WITHHELD = 21
CELL = {"light-quark loop": "gg-two_loop_born-1", "ghost loop": "gg-two_loop_born-0", "gluon loop": "gg-two_loop_born-0"}
CONFIRMED = " (independently confirmed by this review)"
REVIEWER = "Claude Opus 5.5, fresh context, independent account"
MOVE = {"release": "not_started -> complete", "release-with-label": "not_started -> complete (release with label)"}
README_STATEMENTS = [
    REVIEWER, "855f9e91", "1084356e", "15", "21", "9 graphs", "gg-two_loop_born-1", "gg-two_loop_born-0", "500 GeV", "1 TeV", "173.3",
    "175 GeV", "archived only", "near-cancellation", "route A", "X46cee4b052", "X4d7f8148ea", "withheld", "masked", "redaction", "digest",
    "u_abs", "pySecDec", "python3 -B -I verify.py", "not_started", "complete (release with label)", "catalogue-entry.json",
    "PARTIALLY CONFIRMED", "transport", "UNMET", "not computed by this review", "(stable_id, cell)",
]
# ------------------------------------------------------------------ hygiene: names and path roots matched by sha256 only
NAME_SHA = {"19ea4ac2e1a53b1267fe5a61a3b6b81f760ce4223a25b495a5e2b6183da68717", "35b5b4cea1f329d9716d48781aede7c38ae4efca52e61030672adf6ef8ed93cd",
            "57a4674dc1e772291c45d703d128ad13011e4dd769b1a756fea107431072de8a", "57de4cf40144bdf7d00010f2f5557a7d642c2b9705309bfade167dd313e2ca93",
            "7d8f4efd71c08133a8c332b4dd3c9bbe0dc7cf9ec55351eb2cd9536ffb7dee8f", "9822f98a7c35610041ccc27ef502ee91670d773bb020a4b4cf2e8229c26fb89a",
            "9e343bcfba4cb6b971aa00376a9aa443d1a3c0487a73a4311d87163a9addf492", "aae4a1510591e53df0352a34b5b7090d39d59918f9a4ce62f4c6744fe3dda007",
            "bfb301b26ca5590c4cd741bea37c36d5b4e5fb92dc4880e8c89448bf82b2b94c", "c1122c588e9dfb7bbf72185c2c46ef2215a6c7a94c490e7b3f6b177acb9abedc",
            "f14cf9b862c9f0dc4f85d607dd0c97b3a987fe1e6b217167344a92f71852c1f0"}
ROOT_SHA = {"49a25f9feefaffecad0fcd30c50dc9331cff8b55ece53def6285c09e17e6f5d7", "4ea140588150773ce3aace786aeef7f4049ce100fa649c94fbbddb960f1da942",
            "5a9cb6b54ea56d52a69891af8c21afb73d3841611bbabb5d7c61312d81e6e041", "7dfb4cf67742cb0660305e56ef816c53fcec892cae7f6ee39b75f34e659d672c",
            "92a5dc04bd6f9fb8f29f8066fed8a5c1e81bc59ad48a11283b63736867e4f2a8", "a0745f7ed88cfac6058d1d4cfb57bc71127a28ad7c6756004142a90aab5ee99f",
            "a4d26868017c0ccffe2efe50944ef4211834660cca834c6e9f86dec6a88246fa", "cf10d3eb4b80f1fdd74306ab6e6152f1822b19451b959eba448ba2d0b2beb22b"}
WORD_RE = re.compile(rb"[A-Z]?[a-z]+|[a-z0-9]+")
ROOT_RE = re.compile(rb"/([A-Za-z]+)/")
LABEL_RE = re.compile(rb"(?<![A-Za-z0-9])([A-Z])\1(?![A-Za-z0-9])")
TILDE_RE = re.compile(rb"(?<![A-Za-z0-9])\x7e/")
AT_SIGN = bytes([64])
SUFFIX_RE = re.compile(rb"-([A-Za-z0-9]{8})\b")
NUM_RE = re.compile(rb"(?<![0-9A-Za-z_.])-?(?:\d+\.\d+(?:[eE][-+]?\d+)?|\d+[eE][-+]?\d+)(?![0-9A-Za-z_.])")


def sha(b):
    return hashlib.sha256(b).hexdigest()


def private(b):
    words = {w.lower() for w in WORD_RE.findall(b)} | {w.lower() for w in re.findall(rb"[A-Za-z0-9]+", b)}
    if any(sha(w) in NAME_SHA for w in words):
        return "name"
    if any(sha(w.lower()) in ROOT_SHA for w in set(ROOT_RE.findall(b))):
        return "private root"
    if LABEL_RE.search(b):
        return "account label"
    if AT_SIGN in b:
        return "at-sign"
    if TILDE_RE.search(b):
        return "home path"
    if any(re.search(rb"[a-z]", m) and re.search(rb"[A-Z]", m) and re.search(rb"[0-9]", m)
           and not re.fullmatch(rb"[a-z0-9]*D[0-9]{4}[a-z]*", m) for m in SUFFIX_RE.findall(b)):
        return "private suffix"
    return None


def raw(rel):
    b = (HERE / rel).read_bytes()
    return gzip.decompress(b) if rel.endswith(".gz") else b


def cx(v):
    return complex(v[0], v[1])


class Ctx:
    def __init__(self):
        self.prov = json.loads(raw("fixtures/provenance.json.gz"))
        self.vals = json.loads(raw("fixtures/release-values.json.gz"))["graph_events"]
        self.table = json.loads(raw("fixtures/release-table.json.gz"))
        self.graphs = json.loads(raw("fixtures/graphs.json"))
        self.dig = json.loads(raw("fixtures/withheld-digests.json.gz"))
        self.catalogue = json.loads(raw("catalogue-entry.json"))
        self.recs = {k: json.loads(raw(f"fixtures/records/{k}.json.gz")) for k in RECORDS}
        self.cmpf = json.loads(raw("fixtures/review/compare-released.json.gz"))
        self.cmp = self.cmpf["content"]
        self.extra_files = {}  # in-memory additions (negative controls)

    def rec(self, k):
        return self.recs[k]["record"]

    def rows(self):
        return {(r["graph"], r["event"]): r for r in self.table["released"]}


def ser(e):
    return {n: cx(e["value"][str(n)]) for n in ORD}


def host_of(g):
    return next(h for h, gs in HOSTS.items() if g in gs)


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
    expected = set(ctx.prov["files_sha256"]) | {"fixtures/provenance.json.gz", "README.md", "verify.py", "catalogue-entry.json"}
    odd = sorted(set(listed) ^ expected)
    out["manifest"] = {"pass": not mism and not unl and not miss and not odd, "compared": len(listed),
                       "measured": {"files": len(listed), "mismatches": mism, "unlisted": unl, "missing": miss,
                                    "not_in_provenance_list": odd, "results_json": "checked by regeneration, not by hash"}}


def check_pins(ctx, out):
    bad, n = [], 0
    for k, h in RECORDS.items():
        n += 1
        if ctx.recs[k]["original_sha256"] != h or ctx.prov["records_sha256"][k] != h:
            bad.append(("record pin", k))
    prc = ctx.rec("producer_record")["files_sha256"]
    rv = ctx.rec("independent_review")
    rcited = dict(rv["files_sha256"])
    rcited[rv["pins"]["preregistration"]["path"]] = rv["pins"]["preregistration"]["sha256"]
    if rv["pins"]["producer_record"]["sha256"] != RECORDS["producer_record"]:
        bad.append("review does not pin the producer record")
    if prc != ctx.prov["producer_record_cited_files"]:
        bad.append("producer cited files differ from provenance")
    for rel, c in ctx.prov["shipped_copies"].items():
        n += 1
        b = (HERE / rel).read_bytes()
        if ctx.prov["files_sha256"].get(rel) != sha(b):
            bad.append(("provenance hash", rel))
        src, h = c["source"], c["sha256_of_original"]
        if rel.startswith("fixtures/records/"):
            continue
        cited = prc.get(src) if src.startswith("benchmarks/") else rcited.get(src)
        if cited != h:
            bad.append(("not cited by a record", rel))
        if c["how"] == "byte-exact":
            if sha(b) != h:
                bad.append(("byte-exact copy differs", rel))
        elif rel.startswith("fixtures/review/compare"):
            if ctx.cmpf["sha256_of_original"] != h:
                bad.append(("filtered copy does not name its original", rel))
        elif h.encode() not in b[:400]:
            bad.append(("redacted copy does not name its original", rel))
    for rel, h in ctx.prov["files_sha256"].items():
        n += 1
        if not (HERE / rel).is_file() or sha((HERE / rel).read_bytes()) != h:
            bad.append(("fixture hash", rel))
    out["pins"] = {"pass": not bad, "compared": n,
                   "measured": {"shipped_copies": len(ctx.prov["shipped_copies"]), "listed_files": len(ctx.prov["files_sha256"]),
                                "mismatches": bad[:20]}}


def check_selection(ctx, out):
    bad = []
    rel = set(RELEASED)
    rt = ctx.rec("independent_review")["release_table"]
    rrel = {(r["graph"], r["event"]) for r in rt if r["decision"] in ("release", "release-with-label")}
    rwh = {(r["graph"], r["event"]) for r in rt if r["decision"] == "withhold"}
    sets = {"release values": {tuple(k.split("|")) for k in ctx.vals}, "release table": set(ctx.rows()),
            "review record": rrel, "reviewer comparison": {tuple(k.split("|")) for k in ctx.cmp["graph_events"]},
            "provenance": {tuple(x) for x in ctx.prov["released_graph_events"]}}
    for k, s in sets.items():
        if s != rel:
            bad.append(f"released set differs: {k}")
    twh = {(r["graph"], r["event"]) for r in ctx.table["withheld"]}
    if twh != rwh or len(twh) != N_WITHHELD or twh & rel or twh != {tuple(x) for x in ctx.prov["withheld_graph_events"]}:
        bad.append("withheld set")
    cnt = {d: sum(r["decision"] == d for r in rt) for d in ("release", "release-with-label", "withhold")}
    if cnt != {"release": 6, "release-with-label": 9, "withhold": 21} or ctx.table["counts"] != cnt \
            or ctx.rec("independent_review")["release_table_counts"] != cnt:
        bad.append(("counts", cnt))
    out["selection"] = {"pass": not bad, "compared": len(rel) + len(twh),
                        "measured": {"released": len(rel), "withheld": len(twh), "counts": cnt, "failures": bad}}


def check_ids_cells(ctx, out):
    bad, n = [], 0
    pg = {(e["graph"], e["event"]): e for e in ctx.rec("producer_record")["per_graph"]}
    rt = {(r["graph"], r["event"]): r for r in ctx.rec("independent_review")["release_table"]}
    gl = ctx.graphs["graphs"]
    ids = [x["stable_id"] for x in gl]
    if len(set(ids)) != len(ids) or len(gl) != 9 or sorted(x["graph"] for x in gl) != sorted(g for gs in HOSTS.values() for g in gs):
        bad.append("graph list or unique ids")
    cells = {}
    for x in gl:
        g = x["graph"]
        n += 1
        if not re.fullmatch(r"[0-9a-f]{32}", x["stable_id"]):
            bad.append((g, "id format"))
        if x["cell"] != CELL[x["bubble"]]:
            bad.append((g, "cell"))
        d = x["dashboard_row_at_parent"]
        if d["graph_id"] != x["stable_id"] or d["name"] != g or d["status"] != "not_started" or d["group"] != "massless-bubble-insertions":
            bad.append((g, "dashboard row"))
        if x["host"] != host_of(g):
            bad.append((g, "host"))
        for ev in EVENTS:
            n += 1
            if pg[(g, ev)]["graph_id"] != x["stable_id"] or rt[(g, ev)]["graph_id"] != x["stable_id"]:
                bad.append((g, ev, "producer or reviewer graph_id"))
            if (g, ev) in ctx.rows() and (ctx.rows()[(g, ev)]["stable_id"] != x["stable_id"] or ctx.rows()[(g, ev)]["cell"] != x["cell"]):
                bad.append((g, ev, "table id or cell"))
        dec = set(x["decision_by_event"].values())
        if x["dashboard_move"] != MOVE["release-with-label" if "release-with-label" in dec else "release"]:
            bad.append((g, "move"))
        cells[x["cell"]] = cells.get(x["cell"], 0) + 1
    if cells != {"gg-two_loop_born-1": 3, "gg-two_loop_born-0": 6}:
        bad.append(("cells", cells))
    out["ids_cells"] = {"pass": not bad, "compared": n,
                        "measured": {"unique_ids": len(set(ids)), "cells": cells, "keyed_by": "(stable_id, cell)",
                                     "same_name_in_other_cell": sorted(x["graph"] for x in gl if x["same_name_in_other_cell"]),
                                     "moves": {x["graph"]: x["dashboard_move"] for x in gl}, "failures": bad}}


def check_central_values(ctx, out):
    bad, n = [], 0
    pg = {(e["graph"], e["event"]): e for e in ctx.rec("producer_record")["per_graph"]}
    for g, ev in RELEASED:
        v = ctx.vals[f"{g}|{ev}"]
        n += 1
        if v != pg[(g, ev)]:
            bad.append((g, ev, "differs from the producer record"))
        for e in ctx.cmp["graph_events"][f"{g}|{ev}"]["entries"]:
            n += 1
            L = v["charts"][f"{ev}|{e['chart']}"][e["part"]]
            if L["value"][str(e["order"])] != e["prod"] or L["u_abs"][str(e["order"])] != e["u_prod"]:
                bad.append((g, ev, e["chart"], e["part"], e["order"]))
    out["central_values"] = {"pass": not bad, "compared": n,
                             "measured": {"graph_events": len(RELEASED), "comparison_entries": n - len(RELEASED), "failures": bad[:20]}}


def check_producer_not_reviewer(ctx, out):
    bad, n, differ = [], 0, 0
    for g, ev in RELEASED:
        v = ctx.vals[f"{g}|{ev}"]
        for e in ctx.cmp["graph_events"][f"{g}|{ev}"]["entries"]:
            n += 1
            sv = v["charts"][f"{ev}|{e['chart']}"][e["part"]]["value"][str(e["order"])]
            if e["mine"] != e["prod"]:
                differ += 1
                if sv == e["mine"]:
                    bad.append((g, ev, e["chart"], e["part"], e["order"]))
    out["producer_not_reviewer"] = {"pass": not bad, "compared": n,
                                    "measured": {"entries_where_values_differ": differ, "failures": bad[:20]}}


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
    bad, worst, at, worst_u, above = [], 0.0, None, 0.0, []
    for g, ev in RELEASED:
        C = ctx.vals[f"{g}|{ev}"]["charts"]
        M = ctx.vals[f"{g}|{ev}"]["M"]
        L2 = 2 * math.log(MT[ev] ** 2)
        for p in PARTS:
            base = ser(C[f"{ev}|mu2=1|raw"][p])
            for c, lam in (("mu2=1|exp", 2 * EG), ("mu=mt|raw", L2), ("mu=mt|exp", L2 + 2 * EG)):
                e = C[f"{ev}|{c}"][p]
                t, tg = transport(base, lam), ser(e)
                d = {n: abs(t[n] - tg[n]) for n in ORD}
                dm = max(d.values())
                ru = max(d[n] / e["u_abs"][str(n)] if e["u_abs"][str(n)] > 0 else (0.0 if d[n] == 0 else math.inf) for n in ORD)
                if dm / M > worst:
                    worst, at = dm / M, [g, ev, c, p]
                if dm > 1e-9 * M:
                    above.append(f"{g}|{ev}|{c}|{p}")
                    worst_u = max(worst_u, ru)
                    if ru > 0.2:
                        bad.append((g, ev, c, p))
    hosts_above = sorted({"%s|%s" % (host_of(x.split("|")[0]), x.split("|")[1]) for x in above})
    out["chart_transport"] = {"pass": not bad, "compared": len(RELEASED) * 9,
                              "measured": {"worst_over_M": worst, "at": at, "tolerance": "1e-9 M, else 0.2 u_abs at every order",
                                           "above_1e-9_M": len(above), "host_events_above_1e-9_M": hosts_above,
                                           "worst_over_u_abs_where_above_1e-9_M": worst_u, "failures": bad}}


def check_bubble_relation(ctx, out):
    bad, worst, at, n = [], 0.0, None, 0
    for h, gs in HOSTS.items():
        for ev in (EVENTS if h in BOTH else ("archived",)):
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
                              "measured": {"worst": worst, "at": at, "tolerance": 1e-12, "failures": bad[:20], "host_groups": HOSTS,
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
        return "flagged: " + "; ".join(reasons + labels), reasons, labels
    if labels:
        return "ok, labelled near-cancellation: " + "; ".join(labels), reasons, labels
    return "ok", reasons, labels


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
        st, reasons, _ = producer_status(v, ev)
        if st != v["status"] or reasons:
            bad.append((g, ev, "status"))
    out["producer_status"] = {"pass": not bad, "compared": len(RELEASED) * 7,
                              "measured": {"near_cancellation_labels": nlab, "flagged": 0 if not bad else None, "failures": bad}}


def expected_labels(v, ev):
    _, _, labels = producer_status(v, ev)
    return sorted(labels) + [v["route_label"] + CONFIRMED]


def check_release_labels(ctx, out):
    bad, n = [], 0
    rows = ctx.rows()
    rt = {(r["graph"], r["event"]): r for r in ctx.rec("independent_review")["release_table"]}
    gl = {x["graph"]: x for x in ctx.graphs["graphs"]}
    nwl = 0
    for g, ev in RELEASED:
        r = rows[(g, ev)]
        v = ctx.vals[f"{g}|{ev}"]
        want = expected_labels(v, ev)
        n += len(want) + 2
        dec = "release-with-label" if len(want) > 1 else "release"
        nwl += dec == "release-with-label"
        if r["labels"] != want or rt[(g, ev)]["public_labels_verbatim"] != want:
            bad.append((g, ev, "labels"))
        if r["decision"] != dec or rt[(g, ev)]["decision"] != dec or gl[g]["decision_by_event"].get(ev) != dec:
            bad.append((g, ev, "decision"))
        if r["binding_row"] != rt[(g, ev)]:
            bad.append((g, ev, "binding row"))
        if gl[g]["labels_by_event"].get(ev) != want or gl[g]["route_label_by_event"].get(ev) != v["route_label"]:
            bad.append((g, ev, "labels by event"))
    for g, x in gl.items():
        n += 1
        ao = host_of(g) in ARCHIVED_ONLY
        if x["archived_only"] != ao or x["released_events"] != (["archived"] if ao else list(EVENTS)) \
                or x["withheld_events"] != (["authors1tev"] if ao else []):
            bad.append((g, "archived-only flag"))
        if ao and not any("1 TeV event of this graph is withheld" in c for c in x["caveats_by_event"].get("archived", [])):
            bad.append((g, "archived-only caveat"))
    if nwl != 9:
        bad.append(("release-with-label rows", nwl))
    out["release_labels"] = {"pass": not bad, "compared": n,
                             "measured": {"labels": n, "release_with_label": nwl, "release": len(RELEASED) - nwl, "failures": bad}}


def verdict(D, s, f):
    return "PASS" if D <= max(3 * s, f) else "MARGINAL" if D <= max(10 * s, 10 * f) else "FAIL"


def judge(ents, sgn=1.0):
    mm = {}
    for e in ents:
        k = (e["chart"], e["part"])
        mm[k] = max(mm.get(k, 0.0), abs(cx(e["mine"])))
    res = []
    for e in ents:
        D = abs(sgn * cx(e["prod"]) - cx(e["mine"]))
        s = math.hypot(e["u_prod"], e["u_mine"])
        f = 1e-7 * mm[(e["chart"], e["part"])]
        res.append((D, s, f, verdict(D, s, f)))
    return res


def check_review_comparison(ctx, out):
    bad, n, worst = [], 0, 0.0
    rt = {(r["graph"], r["event"]): r for r in ctx.rec("independent_review")["release_table"]}
    for g, ev in RELEASED:
        c = ctx.cmp["graph_events"][f"{g}|{ev}"]
        ents = c["entries"]
        res = judge(ents)
        n += len(ents)
        if len(ents) != 60 or sorted({(e["chart"], e["part"]) for e in ents}) != sorted((f, p) for f in CH for p in PARTS):
            bad.append((g, ev, "entries"))
        for e, (D, s, f, vd) in zip(ents, res):
            if vd != e["verdict"] or abs(D - e["Delta"]) > 1e-12 * max(D, 1e-300) or abs(f - e["floor"]) > 1e-12 * f \
                    or abs(s - e["s"]) > 1e-12 * s:
                bad.append((g, ev, e["chart"], e["part"], e["order"], "entry"))
        cnt = {k: sum(r[3] == k for r in res) for k in ("PASS", "MARGINAL", "FAIL")}
        mds = max(r[0] / r[1] for r in res if r[1] > 0)
        worst = max(worst, mds)
        und = sum(r[0] > max(3 * r[1], r[2]) and r[0] > 3 * e["u_mine"] for r, e in zip(res, ents))
        flip = sum(r[3] == "FAIL" and abs(cx(e["mine"])) > 10 * r[1] for r, e in zip(judge(ents, -1.0), ents))
        row = rt[(g, ev)]
        if cnt != {"PASS": 60, "MARGINAL": 0, "FAIL": 0} or (c["n_pass"], c["n_marginal"], c["n_fail"]) != (60, 0, 0) \
                or c["verdict"] != "PASS" or row["review_verdict"] != "PASS":
            bad.append((g, ev, "verdict"))
        if abs(mds - c["max_Delta_over_s"]) > 1e-9 * mds or abs(mds - row["max_Delta_over_s"]) > 1e-9 * mds:
            bad.append((g, ev, "max Delta/s"))
        if flip != c["flipped_biting_entries"] or flip == 0 or not c["sign_confirmed"] or row["sign"] != "CONFIRMED":
            bad.append((g, ev, "sign"))
        if und != 0 or row["u_prod_understated_entries"] != 0:
            bad.append((g, ev, "u audit"))
    out["review_comparison"] = {"pass": not bad, "compared": n,
                                "measured": {"entries": n, "graph_events": len(RELEASED), "all_pass": not bad,
                                             "largest_max_Delta_over_s": worst,
                                             "rule": "PASS Delta <= max(3 s, 1e-7 max|mine|), s = hypot(u_prod, u_mine)",
                                             "failures": bad[:20]}}


def package_texts(ctx):
    """(name, bytes) of every package file as shipped (gzip decompressed), plus in-memory additions"""
    for p in sorted(HERE.rglob("*")):
        if p.is_file() and "__pycache__" not in p.parts and p.name != "results.json":
            rel = str(p.relative_to(HERE))
            b = p.read_bytes()
            yield rel, gzip.decompress(b) if rel.endswith(".gz") else b
    for rel, b in ctx.extra_files.items():
        yield rel, b


def floats_in(o):
    if isinstance(o, float):
        yield o
    elif isinstance(o, dict):
        for v in o.values():
            yield from floats_in(v)
    elif isinstance(o, list):
        for v in o:
            yield from floats_in(v)


def check_withheld(ctx, out):
    bad = []
    rel = set(RELEASED)
    rhe = set(RELEASED_HE)
    if any(tuple(k.split("|")) not in rel for k in ctx.vals):
        bad.append("withheld graph-event in the release values")
    if any((r["graph"], r["event"]) not in rel for r in ctx.table["released"]):
        bad.append("withheld graph-event among the released rows")
    if any(r.get("value_shipped") is not False for r in ctx.table["withheld"]):
        bad.append("withheld row without value_shipped false")
    pr = ctx.rec("producer_record")
    nm = 0
    for e in pr["per_graph"]:
        if (e["graph"], e["event"]) not in rel:
            for f in ("charts", "M", "max_U_over_M", "host_piece_u", "pySecDec"):
                nm += 1
                if e.get(f) is not None:
                    bad.append((e["graph"], e["event"], f))
    for hk, v in pr["pySecDec"].items():
        h, ev = hk.split(" ")
        if (h, ev) not in rhe:
            nm += 1
            if v not in (None, {}):
                bad.append(("host pySecDec", hk))
    rv = ctx.rec("independent_review")
    wh = {(r["graph"], r["event"]) for r in ctx.table["withheld"]}
    for sect in ("comparison_summary", "metric_only_comparison_X4d", "near_cancellation_audit"):
        for key, v in rv[sect].items():
            if tuple(key.split("|")) in wh:
                nm += 1
                if any(x is not None for x in floats_in(v)):
                    bad.append((sect, key))
    for key, v in rv["structural_checks_on_producer_values"].items():
        if tuple(key.split("|")[1:]) in wh:
            nm += 1
            if any(x is not None for x in floats_in(v)):
                bad.append(("structural", key))
    for r in rv["release_table"]:
        if (r["graph"], r["event"]) in wh and any(x is not None for x in floats_in(r)):
            bad.append(("review table row", r["graph"], r["event"]))
    for key in ctx.cmp["graph_events"]:
        if tuple(key.split("|")) not in rel:
            bad.append(("reviewer comparison", key))
    for c in ctx.cmp["controls"].values():
        if any(tuple(k.split("|")) not in rel for k in c.get("per_graph_event", {})):
            bad.append("a control outside the release")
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
                       "measured": {"withheld_graph_events": len(wh), "masked_fields_checked": nm, "numbers_scanned": scanned,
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
    for need in ("README.md", "fixtures/release-table.json.gz", "fixtures/graphs.json", "results.json", "verify.py"):
        if pref + need not in {s["path"] for s in srcs}:
            bad.append(f"missing {need}")
    out["catalogue"] = {"pass": not bad, "compared": len(srcs),
                        "measured": {"rule": "every source path is an existing FILE of this package (dashboard generation accepts "
                                             "blobs only), unique ids, revision left to the dashboard steward",
                                     "sources": len(srcs), "failures": bad}}


def check_hygiene(ctx, out):
    flagged = {}
    k = 0
    for name, b in package_texts(ctx):
        k += 1
        why = private(b)
        if why:
            flagged[name] = why
    out["hygiene"] = {"pass": not flagged, "compared": k, "measured": {"files_with_private_strings": flagged}}


def check_readme(ctx, out):
    t = (HERE / "README.md").read_text()
    miss = [s for s in README_STATEMENTS if s not in t]
    miss += [x["graph"] for x in ctx.graphs["graphs"] if x["graph"] not in t]
    miss += [x["stable_id"] for x in ctx.graphs["graphs"] if x["stable_id"] not in t]
    out["readme"] = {"pass": not miss, "compared": len(README_STATEMENTS) + 18, "measured": {"missing": miss}}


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
    e = copy.deepcopy(ctx.vals["D0156|archived"])
    e["event"] = "authors1tev"
    e["charts"] = {k.replace("archived|", "authors1tev|"): v for k, v in e["charts"].items()}
    ctx.vals["D0156|authors1tev"] = e


def ctl_unmask_record(ctx):
    for e in ctx.rec("producer_record")["per_graph"]:
        if (e["graph"], e["event"]) == ("D0158", "archived"):
            e["charts"] = copy.deepcopy(ctx.vals["D0156|archived"]["charts"])


def ctl_withheld_number(ctx):
    x = abs(_v(ctx, "D0265|archived")["archived|mu=mt|exp"]["graph"]["value"]["0"][0])
    ctx.dig["digests"] = ctx.dig["digests"] + [sha((ctx.dig["salt"] + x.hex()).encode())]
    ctx.dig["count"] += 1
    ctx.prov["withheld_value_scan"]["withheld_numbers"] += 1


def ctl_reviewer_value(ctx):
    e = next(x for x in ctx.cmp["graph_events"]["D0382|archived"]["entries"] if (x["chart"], x["part"], x["order"]) == ("mu=mt|exp", "graph", 0))
    _v(ctx, "D0382|archived")["archived|mu=mt|exp"]["graph"]["value"]["0"] = list(e["mine"])


def ctl_other_graph(ctx):
    _v(ctx, "D0372|archived")["archived|mu2=1|raw"]["metric"]["value"]["-1"] = \
        list(_v(ctx, "D0382|archived")["archived|mu2=1|raw"]["metric"]["value"]["-1"])


def ctl_alter_u(ctx):
    _v(ctx, "D0863|authors1tev")["authors1tev|mu2=1|raw"]["longitudinal"]["u_abs"]["0"] *= 2


def ctl_drop_nc_label(ctx):
    r = _row(ctx, "D0547", "archived")
    r["labels"] = r["labels"][1:]


def ctl_drop_route(ctx):
    r = _row(ctx, "D0492", "authors1tev")
    r["labels"] = [x for x in r["labels"] if not x.endswith(CONFIRMED)]


def ctl_label_as_release(ctx):
    _row(ctx, "D0880", "authors1tev")["decision"] = "release"


def ctl_drop_archived_only(ctx):
    next(x for x in ctx.graphs["graphs"] if x["graph"] == "D0265")["archived_only"] = False


def ctl_wrong_cell(ctx):
    next(x for x in ctx.graphs["graphs"] if x["graph"] == "D0499")["cell"] = "gg-two_loop_born-0"


def ctl_flip_reviewer(ctx):
    for e in ctx.cmp["graph_events"]["D0863|archived"]["entries"]:
        e["mine"] = [-e["mine"][0], -e["mine"][1]]


def ctl_catalogue_dir(ctx):
    ctx.catalogue["sources"].append({"id": "x-fixtures", "title": "x", "path": "benchmarks/" + HERE.name + "/fixtures", "revision": None})


def ctl_account_label(ctx):
    ctx.extra_files["fixtures/notes.txt"] = ("computed by account " + chr(76) * 2).encode()


def ctl_private_root(ctx):
    ctx.extra_files["fixtures/notes.txt"] = ("see " + "/".join(["", bytes([116, 109, 112]).decode(), "x.json"])).encode()


CONTROLS = [  # (name, mutation, checks that must fail, and only these)
    ("ship_withheld_graph_event", ctl_ship_withheld, ["selection", "withheld"]),
    ("unmask_withheld_record_entry", ctl_unmask_record, ["withheld"]),
    ("withheld_number_in_a_file", ctl_withheld_number, ["withheld"]),
    ("reviewer_value_instead_of_producer", ctl_reviewer_value, ["central_values", "chart_transport", "producer_not_reviewer",
                                                                 "producer_status", "structure"]),
    ("other_graph_value_substituted", ctl_other_graph, ["bubble_relation", "central_values", "chart_transport", "structure"]),
    ("alter_one_u", ctl_alter_u, ["central_values", "structure"]),
    ("drop_near_cancellation_label", ctl_drop_nc_label, ["release_labels"]),
    ("drop_route_label", ctl_drop_route, ["release_labels"]),
    ("label_as_release", ctl_label_as_release, ["release_labels"]),
    ("drop_archived_only_flag", ctl_drop_archived_only, ["release_labels"]),
    ("wrong_cell", ctl_wrong_cell, ["ids_cells"]),
    ("flip_reviewer_sign", ctl_flip_reviewer, ["review_comparison"]),
    ("directory_in_catalogue", ctl_catalogue_dir, ["catalogue"]),
    ("account_label_in_a_file", ctl_account_label, ["hygiene"]),
    ("private_root_in_a_file", ctl_private_root, ["hygiene"]),
]


def run_controls(base):
    res = {}
    for name, mut, want in CONTROLS:
        ctx = copy.deepcopy(base)
        mut(ctx)
        out = run_checks(ctx)
        failed = sorted(k for k, v in out.items() if not v["pass"])
        res[name] = {"failed_checks": failed, "expected": sorted(want), "pass": failed == sorted(want)}
    return res


def run():
    ctx = Ctx()
    checks = run_checks(ctx)
    controls = run_controls(ctx)
    return {"schema": "gg-wp5-box-batch2/results/1",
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
