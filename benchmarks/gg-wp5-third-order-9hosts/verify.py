#!/usr/bin/env python3
"""Standard-library verifier of the WP5 third-order gg graphs of g g -> t tbar H at two loops (12 hosts reviewed; 9 hosts
released): 36 graph-events released with label (27 at 500 GeV on 9 hosts; 9 at 1 TeV on 3 hosts) of 27 graphs, 9 light-quark-loop
graphs (n_l^1, gg-two_loop_born-1) and 18 ghost-loop and gluon-loop graphs (n_l^0, gg-two_loop_born-0). Values and uncertainties
are the producer's, unchanged; the release table is the reviewer's binding release_table.rows; 36 graph-events are withheld and
none of their values, uncertainties, M or host-piece numbers ships. Every graph is keyed by (stable_id, cell); every graph-event
by (stable_id, cell, event).

Run from a checkout or a clean `git archive` of the repository (no network, no private path, no third-party module):
    python3 -B -I verify.py            # all checks and negative controls; compares with results.json; exit code 0 = pass
    python3 -B -I verify.py --write    # regenerate results.json (release steward only)

Checks:
  manifest            sha256 of every package file against MANIFEST.sha256; no unlisted or missing file; the listed files are
                      exactly the provenance list plus provenance, catalogue entry, README.md and verify.py
  pins                the four record copies name the pinned record sha256; the pin chain (review -> producer record and review
                      pre-registration; review pre-registration -> producer record and producer pre-registration; producer record
                      -> its pre-registration); provenance hashes of every listed file
  selection           36 released (27 archived on 9 hosts, 9 authors1tev on D0163, D0490, D0502), 36 withheld, equal in the
                      release values, the release table, the mu=mt audit and the review's binding rows; the release rule
                      recomputed from the record copies (producer status ok, review PASS with sign confirmed, no producer u
                      understated, reviewer max U/M <= 1e-3); the post-hoc precision gate's graph-events equal the review's list
  ids_cells           one stable id per graph (32 hex), unique, equal to the producer's, the reviewer's and the dashboard's
                      graph_id; keys stable_id|cell(|event); light-quark loop -> gg-two_loop_born-1 (9), ghost and gluon loop ->
                      gg-two_loop_born-0 (18); dashboard rows not_started at the parent; dashboard moves; same-name rows in the
                      other cell have other ids
  central_values      every released per-graph entry equals the producer record copy's entry
  structure           4 charts x 3 parts x eps^-4..eps^0, finite; U_abs = max u_abs; M = max |graph coefficient| over the charts;
                      U_over_M = U_abs / M; max_U_over_M <= 1e-3; graph = metric + longitudinal to 1e-14 M
  chart_transport     mu2=1 exp equals the exact exp(2 gamma_E eps) transport of mu2=1 raw to 1e-11 of the chart part's largest
                      coefficient; every mu=mt deviation from the exact (m_t^2)^(2 eps) transport (m_t = 173.3 / 175 GeV) equals
                      the audit fixture's and is <= 1e-6 of the chart part's largest coefficient
  mu_mt_allowance     allowance_supported = max(u_producer, transport deviation) at every mu=mt entry; the audit's u_producer is
                      the released u_abs; the raised entries (deviation > u_producer) are exactly the 56 listed (eps^-4, eps^-3
                      only); the audit label and every graph-event's transport label recomputed
  bubble_relation     (host sharing) the ghost-loop and gluon-loop graphs of a host equal (C_A/T_F) c_X/c times its
                      light-quark-loop graph, metric and longitudinal parts, as exact series in eps, to 1e-11
  producer_status     the producer's near-cancellation labels, eps^0 relative uncertainties and status strings recomputed from
                      the released values with the producer's rule; no released graph-event is flagged
  release_labels      every released row's labels equal the binding row's labels (redaction applied) plus the archived-only label
                      where the host's 1 TeV event is withheld; the near-cancellation labels equal the producer entry's; the route
                      label follows the producer's route_label; the u-resolution label's numbers equal the review statistics;
                      the release-wide labels (numerator-independence disclosure, post-hoc precision gate, kernel validation,
                      chart-transport finding, transport audit) equal the record copies' text
  review_rows         every released row: review PASS, sign confirmed, no producer u understated, reviewer max U/M <= 1e-3,
                      near-cancellation rule match; the kernel validation verdict PASS
  withheld            no withheld graph-event in the release values or the audit; every withheld per-graph entry and withheld
                      host-event section is null in the record copies; no number of any package file has a digest in
                      fixtures/withheld-digests.json
  catalogue           catalogue-entry.json lists only existing FILES of this package, unique ids, revision unset
  hygiene             no private path, user or host name, account label (any case), quota-receipt name or e-mail in any file
  readme              every graph display name, stable id and required statement appears in README.md
Negative controls (in memory; each must make exactly its stated checks fail): see CONTROLS.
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
RECORDS = {"producer_record": "20d97d732193da0e19c7653928139b6c010f6856fad43681b563c0562e8728f4",
           "producer_preregistration": "5cff69735ee7ee599f73051488295d5a8c817e38a143b833ecf3467f0ea80023",
           "independent_review": "5fb9f6e031ebced2591f9942c7fcaf6709501f4a578baec173795d6f320464f8",
           "independent_review_preregistration": "90d5d2a28c987f2c54f827f5ead0f804adb331fd4e78fa0beffbab19bd6cfb37"}
EVENTS = ("archived", "authors1tev")
MT = {"archived": 173.3, "authors1tev": 175.0}
EG = 0.5772156649015329
ORD = [-4, -3, -2, -1, 0]
CH = ("mu2=1|exp", "mu2=1|raw", "mu=mt|exp", "mu=mt|raw")
PARTS = ("graph", "longitudinal", "metric")
BOTH = {"D0163": ["D0163", "D0274", "D0564"], "D0490": ["D0380", "D0490", "D0872"], "D0502": ["D0391", "D0502", "D0892"]}
ARCHIVED_ONLY = {"D0155": ["D0155", "D0267", "D0549"], "D0157": ["D0157", "D0268", "D0550"], "D0161": ["D0161", "D0273", "D0563"],
                 "D0462": ["D0352", "D0462", "D0830"], "D0474": ["D0363", "D0474", "D0850"], "D0487": ["D0377", "D0487", "D0869"]}
NONE = {"D0459": ["D0349", "D0459", "D0827"], "D0468": ["D0357", "D0468", "D0841"], "D0496": ["D0385", "D0496", "D0883"]}
RELEASED_GN = sorted([(g, "archived") for H in (BOTH, ARCHIVED_ONLY) for gs in H.values() for g in gs] +
                     [(g, "authors1tev") for gs in BOTH.values() for g in gs])
WITHHELD_GN = sorted({(g, ev) for H in (BOTH, ARCHIVED_ONLY, NONE) for gs in H.values() for g in gs for ev in EVENTS} - set(RELEASED_GN))
WITHHELD_HE = sorted([(h, ev) for h in NONE for ev in EVENTS] + [(h, "authors1tev") for h in ARCHIVED_ONLY])
GATED = ["D0157|authors1tev", "D0268|authors1tev", "D0357|archived", "D0377|authors1tev", "D0468|archived", "D0487|authors1tev",
         "D0550|authors1tev", "D0841|archived", "D0869|authors1tev"]
CELL = {"light-quark loop": "gg-two_loop_born-1", "ghost loop": "gg-two_loop_born-0", "gluon loop": "gg-two_loop_born-0"}
ROUTE = {"metric two-route, longitudinal single-route (route A)": "producer route: metric two-route, longitudinal single-route "
                                                                  "(route A); longitudinal piece independently confirmed only by this review",
         "single-route (route A)": "producer route: single-route (route A); values independently confirmed only by this review"}
REVIEWER = "Claude Opus 5.5, fresh context, review sub-agent; no producer binary, build, package or value-producing code used"
N_RAISED = 56
GE_FIELDS = ("charts", "M", "host_piece_u", "pySecDec", "leading_pole")
HE_SECTIONS = ("pySecDec", "pySecDec_auxiliary_vs_another_account_union_packages", "grid_and_lambda", "leading_pole_checks")
README_STATEMENTS = [
    REVIEWER, "5fb9f6e0", "20d97d73", "36", "27", "9", "gg-two_loop_born-1", "gg-two_loop_born-0", "500 GeV", "1 TeV", "173.3",
    "175 GeV", "archived only", "near-cancellation", "route A", "single-route", "allowance_supported", "8.4e-07", "56",
    "eps^-4", "eps^-3", "Numerator independence not claimed", "U/M <= 1e-3", "D0459", "D0468", "D0496", "withheld", "masked",
    "redaction", "digest", "u_abs", "pySecDec", "python3 -B -I verify.py", "not_started", "complete (release with label)",
    "catalogue-entry.json", "stable_id", "X3e34784514", "X9e7ebc6e72", "Xf4a1339106", "kernel validation", "integer-key",
]
_L = "|".join(a + a for a in "CJOQLHAEPFGNIKBMD")
_LC = "|".join(a + a for a in "cjoqlhaefnikbmd")
PRIV_RE = re.compile(("/sh" + "ared/|/ho" + "me/|/com" + "mon/|/t" + "mp/|/n" + "ix/|(?<![A-Za-z0-9])~" + "/|claude-acc" + "ount|"
                      "native-camp" + "aign|chec" + "ks/|quota-ch" + "eck|wck" + "ey|licen[cs]e.?key|third-order-rev" + "iew-|"
                      "(?<![A-Za-z0-9])(" + _L + "|uL" + "L|uH" + "H|Ne" + "on)(?![A-Za-z0-9])|\\x40[A-Za-z]|"
                      "(?<![A-Za-z0-9])(" + _LC + ")[-_](?=[a-z0-9])").encode())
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
        self.vals = json.loads(raw("fixtures/release-values.json"))
        self.audit = json.loads(raw("fixtures/mu-mt-transport-audit.json"))
        self.table = json.loads(raw("fixtures/release-table.json"))
        self.graphs = json.loads(raw("fixtures/graphs.json"))
        self.dig = json.loads(raw("fixtures/withheld-digests.json"))
        self.catalogue = json.loads(raw("catalogue-entry.json"))
        self.recs = {k: json.loads(raw(f"fixtures/records/{k}.json")) for k in RECORDS}
        self.extra_files = {}  # in-memory additions (negative controls)

    def rec(self, k):
        return self.recs[k]["record"]

    def ge(self):
        """released graph-events: (graph, event) -> (key, entry)"""
        return {(e["graph"], e["event"]): (k, e) for k, e in self.vals["graph_events"].items()}

    def rows(self):
        return {(r["graph"], r["event"]): r for r in self.table["released"]}


def ser(e):
    return {n: cx(e["value"][str(n)]) for n in ORD}


def host_of(g):
    return next(h for H in (BOTH, ARCHIVED_ONLY, NONE) for h, gs in H.items() if g in gs)


def gekey(e):
    return "%s|%s|%s" % (e["graph_id"], CELL[e["bubble"]], e["event"])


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
    expected = set(ctx.prov["files_sha256"]) | {"fixtures/provenance.json.gz", "catalogue-entry.json", "README.md", "verify.py"}
    odd = sorted(set(listed) ^ expected)
    out["manifest"] = {"pass": not mism and not unl and not miss and not odd, "compared": len(listed),
                       "measured": {"files": len(listed), "mismatches": mism, "unlisted": unl, "missing": miss,
                                    "not_in_provenance_list": odd, "results_json": "checked by regeneration, not by hash"}}


def check_pins(ctx, out):
    bad = []
    for k, h in RECORDS.items():
        if ctx.recs[k]["source_record"]["sha256"] != h or ctx.prov["records_sha256"][k] != h:
            bad.append("record " + k)
    rv, rp, pr = ctx.rec("independent_review"), ctx.rec("independent_review_preregistration"), ctx.rec("producer_record")
    chain = [(rv["pins"]["producer_record"]["sha256"], "producer_record"), (rv["pins"]["prereg"]["sha256"], "independent_review_preregistration"),
             (rp["pinned_inputs"]["producer_record"]["sha256"], "producer_record"),
             (rp["pinned_inputs"]["producer_prereg"]["sha256"], "producer_preregistration"),
             (pr["preregistration"]["sha256"], "producer_preregistration")]
    for h, k in chain:
        if h != RECORDS[k]:
            bad.append(("chain", k))
    if list(ctx.prov["record_chain"].values()) != [h for h, _ in chain]:
        bad.append("provenance chain")
    if rv["reviewer"] != REVIEWER:
        bad.append("reviewer")
    for rel, h in ctx.prov["files_sha256"].items():
        b = (HERE / rel).read_bytes()
        if sha(gzip.decompress(b) if rel.endswith(".gz") else b) != h:
            bad.append(rel)
    out["pins"] = {"pass": not bad, "compared": 2 * len(RECORDS) + len(chain) + 2 + len(ctx.prov["files_sha256"]),
                   "measured": {"records": len(RECORDS), "chain_links": len(chain), "listed_files": len(ctx.prov["files_sha256"]),
                                "mismatches": bad}}


def release_rule(prod_entry, row):
    rv = row["review"]
    return (prod_entry["status"].startswith("ok") and rv is not None and rv["review_verdict"] == "PASS" and rv["sign_confirmed"] is True
            and rv["u_understated_entries"] == 0 and rv["reviewer_max_U_over_M"] <= 1e-3)


def check_selection(ctx, out):
    bad = []
    rows = ctx.rec("independent_review")["release_table"]["rows"]
    pg = {(e["graph"], e["event"]): e for e in ctx.rec("producer_record")["per_graph"]}
    sets = {"release values": sorted(ctx.ge()),
            "release values key list": sorted(tuple(ctx.vals["graph_events"][k][f] for f in ("graph", "event")) for k in ctx.vals["released"]),
            "release table": sorted(ctx.rows()),
            "mu=mt audit": sorted((e["graph"], e["event"]) for k, e in ctx.vals["graph_events"].items() if k in ctx.audit["graph_events"]),
            "binding rows": sorted(tuple(k.split("|")) for k, r in rows.items() if r["verdict"] == "release-with-label"),
            "provenance": sorted((ctx.vals["graph_events"][k]["graph"], ctx.vals["graph_events"][k]["event"])
                                 for k in ctx.prov["released_graph_events"] if k in ctx.vals["graph_events"])}
    bad += [k for k, v in sets.items() if v != RELEASED_GN]
    if sorted(ctx.audit["graph_events"]) != sorted(ctx.vals["graph_events"]) or sorted(ctx.prov["released_graph_events"]) != sorted(ctx.vals["graph_events"]):
        bad.append("key sets")
    wt = sorted((r["graph"], r["event"]) for r in ctx.table["withheld"])
    ws = sorted(tuple(k.split("|")) for k, r in rows.items() if r["verdict"] == "withhold")
    if wt != WITHHELD_GN or ws != WITHHELD_GN or len(rows) != 72:
        bad.append("withheld")
    rule = {k: release_rule(pg[tuple(k.split("|"))], r) for k, r in rows.items()}
    if any(rule[k] != (r["verdict"] == "release-with-label") for k, r in rows.items()):
        bad.append("release rule")
    gated = sorted(k for k, r in rows.items() if r["verdict"] == "withhold" and pg[tuple(k.split("|"))]["status"].startswith("ok"))
    if gated != GATED or ctx.rec("independent_review")["failed_or_unmet_first"][0]["graph_events"] != GATED:
        bad.append("precision gate")
    byev = {ev: sum(1 for _, e in RELEASED_GN if e == ev) for ev in EVENTS}
    if ctx.table["counts"]["graph_events_by_event"] != byev or byev != {"archived": 27, "authors1tev": 9} or \
            ctx.table["counts"]["release-with-label"] != 36 or ctx.table["counts"]["withhold"] != 36 or ctx.table["counts"]["graphs_released"] != 27:
        bad.append("counts")
    if ctx.rec("independent_review")["verdict"]["release_counts"] != {"archived": {"release-with-label": 27, "withhold": 9},
                                                                      "authors1tev": {"withhold": 27, "release-with-label": 9}}:
        bad.append("review counts")
    out["selection"] = {"pass": not bad, "compared": len(sets) * 36 + 72 + 72 + 9 + 4,
                        "measured": {"released_graph_events": len(RELEASED_GN), "by_event": byev, "withheld": len(WITHHELD_GN),
                                     "precision_gated_withheld": len(gated), "failures": bad}}


def check_ids_cells(ctx, out):
    bad = []
    rows = ctx.rows()
    gl = {x["graph"]: x for x in ctx.graphs["graphs"]}
    brow = ctx.rec("independent_review")["release_table"]["rows"]
    pg = {(e["graph"], e["event"]): e for e in ctx.rec("producer_record")["per_graph"]}
    allg = sorted({g for H in (BOTH, ARCHIVED_ONLY, NONE) for gs in H.values() for g in gs})
    if sorted(gl) != allg:
        bad.append("graph list")
    for g in allg:
        x = gl[g]
        sid, cell = x["stable_id"], x["cell"]
        if not re.fullmatch(r"[0-9a-f]{32}", sid) or cell != CELL[x["bubble"]] or x["host"] != host_of(g) or x["key"] != f"{sid}|{cell}" \
                or x["display_name"] != f"{g} [{cell}]":
            bad.append((g, "id, cell, key or host"))
        d = x["dashboard_row_at_parent"]
        if d["graph_id"] != sid or d["name"] != g or d["status"] != "not_started":
            bad.append((g, "dashboard"))
        if any(o["graph_id"] == sid for o in x["same_name_in_other_cell"]) or \
                any(o["file"] == "dashboard/remaining/%s-items.jsonl" % cell for o in x["same_name_in_other_cell"]):
            bad.append((g, "same-name row"))
        h = host_of(g)
        want_move = ("not_started -> complete (release with label)" + ("; archived (500 GeV) only, the 1 TeV event is withheld"
                                                                       if h in ARCHIVED_ONLY else "")) if h not in NONE else \
            "stays not_started (both events withheld)"
        if x["dashboard_move"] != want_move:
            bad.append((g, "dashboard move"))
        for ev in EVENTS:
            if pg[(g, ev)]["graph_id"] != sid or brow[f"{g}|{ev}"]["graph_id"] != sid or pg[(g, ev)]["bubble"] != x["bubble"]:
                bad.append((g, ev, "id"))
            if (g, ev) in rows:
                k, e = ctx.ge()[(g, ev)]
                r = rows[(g, ev)]
                if k != f"{sid}|{cell}|{ev}" or r["key"] != k or r["stable_id"] != sid or r["cell"] != cell or e["graph_id"] != sid \
                        or r["display_name"] != x["display_name"]:
                    bad.append((g, ev, "key"))
        for w in ctx.table["withheld"]:
            if w["graph"] == g and (w["stable_id"] != sid or w["cell"] != cell or w["key"] != f"{sid}|{cell}|{w['event']}"):
                bad.append((g, w["event"], "withheld key"))
    ids = [x["stable_id"] for x in ctx.graphs["graphs"]]
    rel = {g for g, _ in RELEASED_GN}
    ncell = {c: sum(x["cell"] == c for x in ctx.graphs["graphs"] if x["graph"] in rel) for c in ("gg-two_loop_born-1", "gg-two_loop_born-0")}
    if len(set(ids)) != 36 or len(set(x["key"] for x in ctx.graphs["graphs"])) != 36 or \
            ncell != {"gg-two_loop_born-1": 9, "gg-two_loop_born-0": 18} or ctx.graphs["stable_id_collisions"]:
        bad.append(("ids", len(set(ids)), ncell))
    out["ids_cells"] = {"pass": not bad, "compared": len(allg) * 9 + len(RELEASED_GN) * 6,
                        "measured": {"unique_ids": len(set(ids)), "released_graphs_by_cell": ncell,
                                     "same_name_in_other_cell": sorted(g for g, x in gl.items() if x["same_name_in_other_cell"]),
                                     "failures": bad}}


def check_central_values(ctx, out):
    bad = []
    pg = {(e["graph"], e["event"]): e for e in ctx.rec("producer_record")["per_graph"]}
    ge = ctx.ge()
    for k in RELEASED_GN:
        if k not in ge or ge[k][1] != pg[k]:
            bad.append(k)
    out["central_values"] = {"pass": not bad, "compared": len(RELEASED_GN), "measured": {"graph_events": len(RELEASED_GN), "failures": bad}}


def check_structure(ctx, out):
    bad, worst_sum, worst_um = [], 0.0, 0.0
    for (g, ev), (_, v) in sorted(ctx.ge().items()):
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
    out["structure"] = {"pass": not bad, "compared": len(ctx.ge()) * 4 * 3,
                        "measured": {"worst_graph_minus_parts_over_M": worst_sum, "tolerance": 1e-14,
                                     "largest_max_U_over_M": worst_um, "failures": bad[:20]}}


def mumt_deviations(v):
    """{chart|part: (deviation per order, the chart part's largest coefficient)} for the mu=mt charts"""
    ev = v["event"]
    C = v["charts"]
    L2 = 2 * math.log(MT[ev] ** 2)
    res = {}
    for c, lam in (("mu=mt|raw", L2), ("mu=mt|exp", L2 + 2 * EG)):
        for p in PARTS:
            t, tg = transport(ser(C[f"{ev}|mu2=1|raw"][p]), lam), ser(C[f"{ev}|{c}"][p])
            res[f"{ev}|{c}|{p}"] = ({str(n): abs(t[n] - tg[n]) for n in ORD}, max(abs(tg[n]) for n in ORD))
    return res


def check_chart_transport(ctx, out):
    bad, worst_exp, worst_mt, at = [], 0.0, 0.0, None
    for (g, ev), (k, v) in sorted(ctx.ge().items()):
        C = v["charts"]
        for p in PARTS:
            t, tg = transport(ser(C[f"{ev}|mu2=1|raw"][p]), 2 * EG), ser(C[f"{ev}|mu2=1|exp"][p])
            r = max(abs(t[n] - tg[n]) for n in ORD) / max(abs(tg[n]) for n in ORD)
            worst_exp = max(worst_exp, r)
            if r > 1e-11:
                bad.append((g, ev, "mu2=1|exp", p))
        A = ctx.audit["graph_events"].get(k, {})
        for cp, (dev, S) in mumt_deviations(v).items():
            r = max(dev.values()) / S
            if r > worst_mt:
                worst_mt, at = r, [g, ev, cp]
            if r > 1e-6:
                bad.append((g, ev, cp, "mu=mt deviation"))
            if cp not in A or A[cp]["transport_deviation"] != dev or A[cp]["max_deviation_over_chart_part_max"] != r:
                bad.append((g, ev, cp, "audit deviation"))
    out["chart_transport"] = {"pass": not bad, "compared": len(ctx.ge()) * 9,
                              "measured": {"mu2=1_exp_worst_over_chart_part_max": worst_exp, "tolerance_exp": 1e-11,
                                           "mu_mt_worst_over_chart_part_max": worst_mt, "at": at, "tolerance_mu_mt": 1e-6,
                                           "failures": bad[:20]}}


def transport_label(A, ev, nr):
    mx = max(x["max_deviation_over_chart_part_max"] for x in A.values())
    return ("mu=mt transport [%s]: max deviation from the exact transport %.2g of the chart part's largest coefficient; %s"
            % (ev, mx, "%d eps^-4/eps^-3 entries carry allowance_supported > u_producer" % nr if nr else
               "producer u covers the deviation at every order"))


def audit_label(ctx, raised, worst, at, worst_m, n_all):
    return ("mu=mt transport audit (release steward, review finding on chart transport): every released mu=mt entry was compared "
            "with the exact (m_t^2)^(2 eps) transport (times exp(2 gamma_E eps) for exp) of the producer's mu2=1 raw chart; the "
            "largest deviation is %.2g of the chart part's largest coefficient (%s %s %s %s, eps^%d) and %.2g M; the producer u "
            "covers the deviation at every entry of eps^-2..eps^0; at eps^-4 and eps^-3 (coefficients zero up to double-precision "
            "rounding) the deviation exceeds the producer u in %d of %d mu=mt entries (by up to %.2gx, at most %.2g M): those "
            "entries carry allowance_supported = max(u_producer, transport deviation) (fixtures/mu-mt-transport-audit.json); "
            "central values unchanged"
            % (worst, at[0], at[1], at[2], at[3], at[4], worst_m, len(raised), n_all, max(r["ratio"] for r in raised),
               max(r["deviation_over_M"] for r in raised)))


def check_mu_mt_allowance(ctx, out):
    bad, raised, n = [], [], 0
    worst, at, worst_m = 0.0, None, 0.0
    rows = ctx.rows()
    for g, ev in RELEASED_GN:
        k, v = ctx.ge()[(g, ev)]
        A = ctx.audit["graph_events"].get(k, {})
        nr = 0
        for c in ("mu=mt|raw", "mu=mt|exp"):
            for p in PARTS:
                cp = f"{ev}|{c}|{p}"
                dev, S = mumt_deviations(v)[cp]
                u = v["charts"][f"{ev}|{c}"][p]["u_abs"]
                a = A.get(cp, {})
                if a.get("u_producer") != u or a.get("allowance_supported") != {o: max(u[o], dev[o]) for o in u}:
                    bad.append((g, ev, cp))
                for o in ORD:
                    n += 1
                    if dev[str(o)] > u[str(o)]:
                        nr += 1
                        raised.append({"graph_event": k, "graph": g, "event": ev, "chart": f"{ev}|{c}", "part": p, "order": o,
                                       "u_producer": u[str(o)], "transport_deviation": dev[str(o)],
                                       "allowance_supported": max(u[str(o)], dev[str(o)]), "ratio": dev[str(o)] / u[str(o)],
                                       "deviation_over_M": dev[str(o)] / v["M"]})
                r = max(dev.values()) / S
                if r > worst:
                    worst, at = r, [g, ev, c, p, max(ORD, key=lambda o: dev[str(o)])]
                worst_m = max(worst_m, max(dev.values()) / v["M"])
        if rows[(g, ev)]["transport_label"] != transport_label(A, ev, nr):
            bad.append((g, ev, "transport label"))
    if raised != ctx.audit["raised_entries"] or len(raised) != N_RAISED or {r["order"] for r in raised} != {-4, -3}:
        bad.append(("raised entries", len(raised)))
    lab = audit_label(ctx, raised, worst, at, worst_m, n) if raised else None
    if ctx.audit["label"] != lab or lab not in ctx.table["release_wide_labels"] or \
            ctx.audit["counts"] != {"mu_mt_entries": n, "raised": len(raised), "raised_orders": [-4, -3],
                                    "max_raise_ratio": max(r["ratio"] for r in raised), "max_deviation_over_chart_part_max": worst,
                                    "at": at, "max_deviation_over_M": worst_m}:
        bad.append("audit label or counts")
    out["mu_mt_allowance"] = {"pass": not bad, "compared": n + len(RELEASED_GN) + 2,
                              "measured": {"mu_mt_entries": n, "raised": len(raised), "max_raise_ratio": max((r["ratio"] for r in raised), default=0),
                                           "max_deviation_over_chart_part_max": worst, "at": at, "max_deviation_over_M": worst_m,
                                           "failures": bad[:20]}}


def check_bubble_relation(ctx, out):
    bad, worst, at, n = [], 0.0, None, 0
    ge = ctx.ge()
    for hosts in (BOTH, ARCHIVED_ONLY):
        for h, gs in hosts.items():
            for ev in (EVENTS if hosts is BOTH else ("archived",)):
                es = [ge[(g, ev)][1] for g in gs if (g, ev) in ge]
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
                            if r > 1e-11:
                                bad.append((byb[b]["graph"], ev, c, p))
    out["bubble_relation"] = {"pass": not bad, "compared": n,
                              "measured": {"worst": worst, "at": at, "tolerance": 1e-11, "failures": bad[:20],
                                           "host_groups": {h: gs for H in (BOTH, ARCHIVED_ONLY) for h, gs in H.items()},
                                           "coefficients": "(C_A/T_F) c_X/c with c = -2(D-2)/(D-1); gluon c_g = (6D-5)/(4(D-1)), "
                                                           "c_L = (7D-6)/(4(D-1)); ghost c_g = 1/(4(D-1)), c_L = -(D-2)/(4(D-1))"}}


def producer_labels(v, ev):
    """the producer's rule: per mu=mt chart and part, R = U/|c0|; labelled when R > 1e-3"""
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
    bad, nlab = [], 0
    for (g, ev), (_, v) in sorted(ctx.ge().items()):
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
        if st != v["status"] or reasons:
            bad.append((g, ev, "status"))
    out["producer_status"] = {"pass": not bad, "compared": len(ctx.ge()) * 7,
                              "measured": {"near_cancellation_labels": nlab, "failures": bad}}


def wide_labels(ctx):
    rf = ctx.rec("independent_review")["failed_or_unmet_first"]
    pf = ctx.rec("producer_record")["failed_or_unmet_first"]
    gate = ("review precision gate (independent review, added after pre-registration, disclosed): " + rf[0]["item"] + " Withheld by "
            "this gate: " + ", ".join(rf[0]["graph_events"]) + ". " + rf[0]["detail"])
    return ["review disclosure (independent review): " + rf[7]["item"], gate, "kernel validation (producer): " + pf[0]["item"],
            "chart transport (independent review): " + rf[2]["item"], ctx.audit["label"]]


def check_release_labels(ctx, out):
    bad, n = [], 0
    rows = ctx.rows()
    brow = ctx.rec("independent_review")["release_table"]["rows"]
    rf = ctx.rec("independent_review")["failed_or_unmet_first"]
    W = wide_labels(ctx)
    if ctx.table["release_wide_labels"] != W or not rf[7]["item"].startswith("Numerator independence not claimed") or \
            not rf[0]["item"].startswith("Producer-ok graph-events NOT independently confirmed") or "8.7e-7" not in rf[2]["item"] or \
            not ctx.rec("producer_record")["failed_or_unmet_first"][0]["item"].startswith("Kernel validation (KV, pre-registered)"):
        bad.append("release-wide labels")
    gl = {x["graph"]: x for x in ctx.graphs["graphs"]}
    for g, ev in RELEASED_GN:
        r = rows[(g, ev)]
        _, v = ctx.ge()[(g, ev)]
        b = brow[f"{g}|{ev}"]
        h = host_of(g)
        arch = ["archived only: authors1tev withheld (%s)" % brow[f"{h}|authors1tev"]["reason"].split(": ")[0]] if h in ARCHIVED_ONLY else []
        want = b["labels"] + arch
        n += len(want) + 3
        if r["labels"] != want or r["binding_row"] != b or b["verdict"] != "release-with-label":
            bad.append((g, ev, "labels"))
        nc = ["near-cancellation [%s %s]: %s" % (c, p, v["charts"][c][p]["label"]) for c in v["charts"] for p in v["charts"][c]
              if "label" in v["charts"][c][p]]
        if [x for x in r["labels"] if x.startswith("near-cancellation [")] != nc:
            bad.append((g, ev, "near-cancellation labels"))
        if [x for x in r["labels"] if x.startswith("producer route: ")] != [ROUTE[v["route_label"]]]:
            bad.append((g, ev, "route label"))
        ur = [x for x in r["labels"] if x.startswith("u resolution (independent review): ")]
        if ur and ur != ["u resolution (independent review): producer u not confirmable below the reviewer's own precision (reviewer max "
                         "U/M = %.2g); no producer u understated (max Delta/u_producer = %.3g)"
                         % (b["review"]["reviewer_max_U_over_M"], b["review"]["max_delta_over_u_producer"])]:
            bad.append((g, ev, "u-resolution label"))
        if (h in ARCHIVED_ONLY) != any(x.startswith("archived only: ") for x in r["labels"]) or \
                (h in ARCHIVED_ONLY) != gl[g]["archived_only"]:
            bad.append((g, ev, "archived-only flag"))
        if r["release_wide_labels"] != W or gl[g]["labels_by_event"].get(ev) != r["labels"] + [r["transport_label"]] + W or \
                gl[g]["released_events"] != [e for e in EVENTS if (g, e) in rows] or gl[g]["route_label_by_event"].get(ev) != v["route_label"]:
            bad.append((g, ev, "labels by event"))
    for w in ctx.table["withheld"]:
        if w["binding_row"] != brow[f"{w['graph']}|{w['event']}"]:
            bad.append((w["graph"], w["event"], "withheld row"))
    out["release_labels"] = {"pass": not bad, "compared": n + len(W) + len(ctx.table["withheld"]),
                             "measured": {"labels": n, "release_wide_labels": len(W),
                                          "archived_only_rows": sum(host_of(g) in ARCHIVED_ONLY for g, _ in RELEASED_GN),
                                          "failures": bad}}


def check_review_rows(ctx, out):
    bad = []
    rv = ctx.rec("independent_review")
    brow = rv["release_table"]["rows"]
    worst_um = 0.0
    for g, ev in RELEASED_GN:
        x = brow[f"{g}|{ev}"]["review"]
        if not (x and x["review_verdict"] == "PASS" and x["sign_confirmed"] is True and x["u_understated_entries"] == 0
                and x["reviewer_max_U_over_M"] <= 1e-3 and x["near_cancellation_rule_recomputed_match"] is True):
            bad.append((g, ev))
        else:
            worst_um = max(worst_um, x["reviewer_max_U_over_M"])
    if rv["verdict"]["KV"] != "PASS" or rv["KV"]["verdict"] != "PASS":
        bad.append("KV")
    out["review_rows"] = {"pass": not bad, "compared": len(RELEASED_GN) * 6 + 2,
                          "measured": {"largest_reviewer_max_U_over_M": worst_um, "failures": bad}}


def package_texts(ctx):
    """(name, bytes) of every package file as shipped (gzip decompressed), plus in-memory additions"""
    for p in sorted(HERE.rglob("*")):
        if p.is_file() and "__pycache__" not in p.parts and p.name not in ("results.json",):
            rel = str(p.relative_to(HERE))
            b = p.read_bytes()
            yield rel, gzip.decompress(b) if rel.endswith(".gz") else b
    for rel, b in ctx.extra_files.items():
        yield rel, b


def check_withheld(ctx, out):
    bad = []
    rel = set(RELEASED_GN)
    if any(k not in rel for k in ctx.ge()) or any(r["graph_event"] not in ctx.vals["graph_events"] for r in ctx.audit["raised_entries"]):
        bad.append("withheld graph-event in the release values or the audit")
    pr = ctx.rec("producer_record")
    nm = 0
    for e in pr["per_graph"]:
        k = (e["graph"], e["event"])
        if k in set(WITHHELD_GN):
            for f in GE_FIELDS:
                nm += 1
                if e.get(f) is not None:
                    bad.append((e["graph"], e["event"], f))
        elif k not in rel:
            bad.append((e["graph"], e["event"], "neither released nor withheld"))
    for sec in HE_SECTIONS:
        for h, ev in WITHHELD_HE:
            nm += 1
            if pr[sec].get(f"{h} {ev}") is not None:
                bad.append((sec, h, ev))
    for h, ev in WITHHELD_HE:
        nm += 1
        if ctx.rec("independent_review")["host_piece_comparison"].get(f"{h} {ev}") is not None:
            bad.append(("host_piece_comparison", h, ev))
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
                       "measured": {"withheld_graph_events": len(WITHHELD_GN), "withheld_host_events": len(WITHHELD_HE),
                                    "masked_fields_checked": nm, "numbers_scanned": scanned, "withheld_digests": len(D),
                                    "digest_hits": hits[:20], "failures": bad[:20]}}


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
    for need in ("README.md", "fixtures/release-table.json", "fixtures/mu-mt-transport-audit.json", "results.json", "verify.py"):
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
    miss += [x["display_name"] for x in ctx.graphs["graphs"] if x["display_name"] not in t]
    miss += [x["stable_id"] for x in ctx.graphs["graphs"] if x["stable_id"] not in t]
    out["readme"] = {"pass": not miss, "compared": len(README_STATEMENTS) + 72, "measured": {"missing": miss}}


CHECKS = [check_manifest, check_pins, check_selection, check_ids_cells, check_central_values, check_structure, check_chart_transport,
          check_mu_mt_allowance, check_bubble_relation, check_producer_status, check_release_labels, check_review_rows, check_withheld,
          check_catalogue, check_hygiene, check_readme]


def run_checks(ctx):
    out = {}
    for c in CHECKS:
        try:
            c(ctx, out)
        except Exception as exc:  # a mutated input that breaks a check counts as that check failing
            out[c.__name__[6:]] = {"pass": False, "compared": 0, "measured": {"exception": repr(exc)[:200]}}
    return out


# ============================================================================================ negative controls
def _e(ctx, g, ev):
    return ctx.ge()[(g, ev)][1]


def _row(ctx, g, ev):
    return next(x for x in ctx.table["released"] if (x["graph"], x["event"]) == (g, ev))


def _pe(ctx, g, ev):
    return next(e for e in ctx.rec("producer_record")["per_graph"] if (e["graph"], e["event"]) == (g, ev))


def ctl_ship_withheld(ctx):
    e = copy.deepcopy(_pe(ctx, "D0462", "archived"))
    e["event"] = "authors1tev"
    e["charts"] = {k.replace("archived|", "authors1tev|"): v for k, v in e["charts"].items()}
    ctx.vals["graph_events"][gekey(e)] = e


def ctl_unmask_record(ctx):
    _pe(ctx, "D0459", "archived")["charts"] = copy.deepcopy(_e(ctx, "D0462", "archived")["charts"])


def ctl_unmask_host_piece(ctx):
    H = ctx.rec("independent_review")["host_piece_comparison"]
    H["D0468 archived"] = copy.deepcopy(H["D0462 archived"])


def ctl_withheld_number(ctx):
    x = abs(_e(ctx, "D0830", "archived")["charts"]["archived|mu=mt|exp"]["graph"]["value"]["0"][0])
    ctx.dig["digests"] = ctx.dig["digests"] + [sha((ctx.dig["salt"] + x.hex()).encode())]
    ctx.dig["count"] += 1
    ctx.prov["withheld_value_scan"]["withheld_numbers"] += 1


def ctl_release_gated(ctx):
    ctx.rec("independent_review")["release_table"]["rows"]["D0157|authors1tev"]["verdict"] = "release-with-label"


def ctl_other_graph(ctx):
    _e(ctx, "D0830", "archived")["charts"]["archived|mu2=1|raw"]["metric"]["value"]["-1"] = \
        list(_e(ctx, "D0850", "archived")["charts"]["archived|mu2=1|raw"]["metric"]["value"]["-1"])


def ctl_alter_u(ctx):
    _e(ctx, "D0564", "authors1tev")["charts"]["authors1tev|mu2=1|raw"]["longitudinal"]["u_abs"]["0"] *= 2


def ctl_lower_allowance(ctx):
    r = ctx.audit["raised_entries"][0]
    a = ctx.audit["graph_events"][r["graph_event"]]["%s|%s" % (r["chart"], r["part"])]
    a["allowance_supported"][str(r["order"])] = a["u_producer"][str(r["order"])]


def ctl_drop_raised(ctx):
    ctx.audit["raised_entries"] = ctx.audit["raised_entries"][1:]


def ctl_drop_nc_label(ctx):
    r = _row(ctx, "D0380", "archived")
    r["labels"] = r["labels"][1:]


def ctl_drop_archived_only(ctx):
    r = _row(ctx, "D0550", "archived")
    r["labels"] = [x for x in r["labels"] if not x.startswith("archived only: ")]


def ctl_drop_numerator(ctx):
    ctx.table["release_wide_labels"] = ctx.table["release_wide_labels"][1:]


def ctl_drop_gate(ctx):
    L = next(x for x in ctx.graphs["graphs"] if x["graph"] == "D0157")["labels_by_event"]["archived"]
    L.remove(next(x for x in L if x.startswith("review precision gate")))


def ctl_drop_transport_label(ctx):
    _row(ctx, "D0490", "authors1tev")["transport_label"] = "mu=mt transport: ok"


def ctl_wrong_cell(ctx):
    next(x for x in ctx.graphs["graphs"] if x["graph"] == "D0462")["cell"] = "gg-two_loop_born-0"


def ctl_swap_id(ctx):
    a = next(x for x in ctx.table["released"] if x["graph"] == "D0155")
    b = next(x for x in ctx.table["released"] if x["graph"] == "D0157")
    a["stable_id"], b["stable_id"] = b["stable_id"], a["stable_id"]


def ctl_catalogue_dir(ctx):
    ctx.catalogue["sources"].append({"id": "x-fixtures", "title": "x", "path": "benchmarks/" + HERE.name + "/fixtures", "revision": None})


def ctl_account_label(ctx):
    ctx.extra_files["fixtures/notes.txt"] = ("computed by " + "H" + "H").encode()


def ctl_lowercase_label(ctx):
    ctx.extra_files["fixtures/notes.txt"] = ("see " + "h" + "h_review notes").encode()


def ctl_quota_name(ctx):
    ctx.extra_files["fixtures/notes.txt"] = ("pinned by quota-" + "check-20261211T1416Z-" + "X.json").encode()


CONTROLS = [  # (name, mutation, checks that must fail, and only these)
    ("ship_withheld_graph_event", ctl_ship_withheld, ["chart_transport", "selection", "withheld"]),
    ("unmask_withheld_record_entry", ctl_unmask_record, ["withheld"]),
    ("unmask_withheld_host_piece", ctl_unmask_host_piece, ["withheld"]),
    ("withheld_number_in_a_file", ctl_withheld_number, ["withheld"]),
    ("release_a_precision_gated_graph_event", ctl_release_gated, ["release_labels", "selection"]),
    ("other_graph_value_substituted", ctl_other_graph, ["bubble_relation", "central_values", "chart_transport", "mu_mt_allowance", "structure"]),
    ("alter_one_u", ctl_alter_u, ["central_values", "structure"]),
    ("lower_one_allowance", ctl_lower_allowance, ["mu_mt_allowance"]),
    ("drop_one_raised_entry", ctl_drop_raised, ["mu_mt_allowance"]),
    ("drop_near_cancellation_label", ctl_drop_nc_label, ["release_labels"]),
    ("drop_archived_only_label", ctl_drop_archived_only, ["release_labels"]),
    ("drop_numerator_disclosure", ctl_drop_numerator, ["release_labels"]),
    ("drop_precision_gate_note", ctl_drop_gate, ["release_labels"]),
    ("weaken_transport_label", ctl_drop_transport_label, ["mu_mt_allowance", "release_labels"]),
    ("wrong_cell", ctl_wrong_cell, ["ids_cells"]),
    ("swap_stable_ids", ctl_swap_id, ["ids_cells"]),
    ("directory_in_catalogue", ctl_catalogue_dir, ["catalogue"]),
    ("account_label_in_a_file", ctl_account_label, ["hygiene"]),
    ("lowercase_account_label_in_a_file", ctl_lowercase_label, ["hygiene"]),
    ("quota_receipt_name_in_a_file", ctl_quota_name, ["hygiene"]),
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
    return {"schema": "gg-wp5-third-order-9hosts/results/1",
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
        print("control %-40s %s  fails: %s" % (k, "ok" if v["pass"] else "NOT AS REQUIRED", ", ".join(v["failed_checks"])))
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
