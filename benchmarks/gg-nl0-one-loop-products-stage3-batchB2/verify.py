#!/usr/bin/env python3
"""Standard-library verifier of gg n_l^0 one-loop products, stage 3, batch B2 (28 graphs) of g g -> t tbar H at two loops
(n_l^0): every graph has an 8-sector box factor. Central route B-sub (the producer's, unchanged); 328 of 336
graph-event-orders released with label, 8 withheld, as in the reviewer's unified 28-graph release table.

Run from a checkout or a clean `git archive` of the repository (no network, no private path, no third-party module):
    python3 -B -I verify.py            # all checks and negative controls; compares with results.json; exit code 0 = pass
    python3 -B -I verify.py --write    # regenerate results.json (release steward only)

Checks:
  manifest            sha256 of every package file against MANIFEST.sha256; no unlisted or missing file
  pins                the public events file; the record extracts name the pinned record sha256; every byte-exact copy has
                      the sha256 of its original, and that sha256 is the one the producer's or reviewer's record cites (where
                      cited); every masked or redacted copy names the cited sha256 of its original; provenance file hashes
  selection           the 28 graphs agree across the producer's record, the reviewer's unified table, the release values, the
                      release table and the producer's B-sub files; 23 complete + 5 partial; 328 released + 8 withheld
  ids                 one stable id per graph (32 hex), unique, equal to the producer's graph id in every value file and to
                      the dashboard row of the identity snapshot; no name or id collision
  structure           every graph and event: 8 blocks x 6 orders, finite; G_released and max_abs_f_released recomputed;
                      G null or equal to G_released, and present wherever the graph-event has no withheld order
  central_route       every released value equals the producer's B-sub value, and the producer's cmp/B2.json and
                      release/batchB2-values.json values (bit for bit)
  producer_not_reviewer
                      no released value was replaced by a reviewer value: every released value is the producer's, and the
                      number of released complex values equal to the reviewer's value is the number where the reviewer's
                      value equals the producer's
  u_producer          u_producer equals the producer's u (cmp/B2.json and batchB2-values.json, exactly) and |B-sub - B-subN45|
                      recomputed from the shipped variant files (post-stop Amendment 3: sublam03 dropped), to 1e-15 relative
  u_rule              u = u_producer where no floor label; u = max(u_producer, |reviewer-producer| [, 3 e_mine]) per complex
                      value where the release table's verbatim label says so (|reviewer-producer| = max over Re, Im)
  withheld            value, u_producer and u are null exactly at the 8 withheld graph-event-orders (all 8 blocks), and so
                      is every per-order value of those entries in every masked copy (producer central, variants, library,
                      cmp, values file; reviewer value and negative controls); no other null
  exp_raw             exp series = exp(2 gamma_E eps) x raw series (orders below the first withheld order)
  mu_scaling          f(mu^2 = 1 GeV^2) = exp(-2 eps ln m_t^2) f(mu = m_t), m_t = 173.3 / 175 GeV (same orders)
  review_statistics   the reviewer's comparison recomputed from the shipped reviewer values (review or supplement, as the
                      table says), B-sub and u_producer: every statistic of the unified table (max d/u, d/G, d/T1, 3e/G, u/G,
                      resolving entries) to 1e-12 relative; R1 and R2 hold for every released entry, except R2 at D2852
                      archived eps^1 (released by the supplement's registered decision with the floor label); where G is
                      masked the conservative G_released is used and only G-free statistics are compared
  reviewer_reach      every released order is within the reviewer's reach (factor kmax of the review or the supplement)
  sign                leading-order ratio reviewer / producer per block: no sign flip; outside 1e-6 exactly at 1TeV D3094 and
                      1TeV D3117 (the review's F4)
  negative_controls   the reviewer's box x -1 (N1) and box conjugated (N2) values fail R1 at the leading order of every
                      block (review), and fail wherever they bite at the supplement orders
  labels              every per-order label of the release table equals the reviewer's unified table (redaction applied);
                      floor labels, poorly determined boxes, sign-control and Amendment-3 labels where required; statuses
  hygiene             no private path, account label, quota-receipt name or e-mail in any package file (gzip decompressed)
  readme              every graph name and every required statement appears in README.md
Negative controls (in memory; each must make its named check fail, and only for the stated reason):
  ship_one_withheld_entry, reviewer_value_instead_of_producer, corrupt_one_value, drop_floor_on_one_entry,
  alter_u_producer, unmask_one_fixture_value, drop_one_label, flip_sign_of_one_graph, alter_one_reviewer_value,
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
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
EVENTS_FILE = "benchmarks/gg-nl0-one-loop-products-stage2/fixtures/events.json"
PINS = {EVENTS_FILE: "59512d210b1d032ae0ef36d19ef51e146fb3b06b1459abbe1fd73706565a6200"}
RECORDS = {"producer_B2": "cd88b26b20678954327d872987d40efa58cc2efdb44e4abd30ed8631fcfdcf70",
           "independent_review": "7921a03195b2039dbf0f4670770c887538f59bf199a66e77ebd3c4d00fdc0590",
           "independent_review_supplement": "edda98c07ff21347e00a6372549e038c31a5164154d3dade7e83fb31f9fd0920"}
GRAPHS = ["D1334", "D1336", "D1340", "D1341", "D2830", "D2833", "D2840", "D2842", "D2852", "D2853", "D2856", "D2858", "D2950",
          "D2970", "D3006", "D3046", "D3094", "D3097", "D3104", "D3106", "D3116", "D3117", "D3120", "D3122", "D3214", "D3234",
          "D3270", "D3310"]
PARTIAL = ["D1340", "D1341", "D2840", "D3094", "D3310"]
WITHHELD = [("D1340", "1TeV", 1), ("D1340", "archived", 1), ("D1341", "1TeV", 1), ("D1341", "archived", 1),
            ("D2840", "1TeV", 1), ("D3094", "1TeV", 0), ("D3310", "archived", 0), ("D3310", "archived", 1)]
WSET = set(WITHHELD)
POORLY = {"archived": ["d2b46faf", "f3e84345"], "1TeV": ["cd8d3f2c", "e0c2db21", "c18f6e38", "c8297b12", "df73bb3e"]}
SIGN_CONTROL_INCOMPLETE = ["D3046", "D3106"]
EVENTS = ("archived", "1TeV")
ORDERS = [-4, -3, -2, -1, 0, 1]
BLOCKS = [f"{mu}|{r}|{m}" for mu in ("mt", "1") for r in ("helicity", "helicity_ref_top") for m in ("raw", "exp")]
EG = 0.5772156649015329
REVIEWER = "Claude Opus 5.5 (independent account; not fresh context)"
FLOOR_D = "max(u_producer, |reviewer-producer|)"
FLOOR_3E = "max(u_producer, |reviewer-producer|, 3 e_mine)"
FLOOR_RE = re.compile(r"use u >= max\(u_producer, \|reviewer-producer\|(, 3 e_mine)?\)")
STAT_KEYS = ("max_d_over_u", "max_d_over_G", "max_d_over_T1", "max_e3_over_G", "max_u_over_G")
README_STATEMENTS = [
    REVIEWER, "same session", "batch B1 review", "not a fresh context", "35 CPU-h", "Amendment 3", "post-stop", "sublam03",
    "T10/T11", "noise floor", "cause not found", "NinjaRS", "not oneloopmaster", "TIRust", "pySecDec 1.6.6", "coarse",
    "d2b46faf", "f3e84345", "cd8d3f2c", "e0c2db21", "c18f6e38", "c8297b12", "df73bb3e", "D3046", "D3106", "sign control",
    FLOOR_D, FLOOR_3E, "328", "withheld", "complete-with-label", "partial-with-label", "masked", "redaction",
    "u_producer", "|reviewer-producer|", "175 GeV", "D2852", "python3 -B -I verify.py",
]
_L = "|".join(a + a for a in "CJOQLHAEPFGNIKBMD")
PRIV_RE = re.compile(("/sh" + "ared/|/ho" + "me/|/com" + "mon/|/t" + "mp/|~" + "/|claude-acc" + "ount|native-camp" + "aign|"
                      "chec" + "ks/|quota-ch" + "eck|wck" + "ey|licen[cs]e.?key|(?<![A-Za-z0-9])(" + _L + "|Ne" + "on)(?![A-Za-z0-9])|\\x40[A-Za-z]").encode())
SUFFIX_RE = re.compile(rb"-([A-Za-z0-9]{8})\b")
# the user and host names are matched by sha256 of 8-letter words so that neither appears in this file
NAME_SHA = {"c1122c588e9dfb7bbf72185c2c46ef2215a6c7a94c490e7b3f6b177acb9abedc", "f14cf9b862c9f0dc4f85d607dd0c97b3a987fe1e6b217167344a92f71852c1f0"}
WORD8_RE = re.compile(rb"[a-z]{8}")
PROD = "<private directory>/out5/"


def sha(b):
    return hashlib.sha256(b).hexdigest()


def private(b):
    if PRIV_RE.search(b):
        return True
    if any(hashlib.sha256(w).hexdigest() in NAME_SHA for w in set(WORD8_RE.findall(b.lower()))):
        return True
    return any(re.search(rb"[a-z]", m) and re.search(rb"[A-Z]", m) and re.search(rb"[0-9]", m) for m in SUFFIX_RE.findall(b))


def raw(rel):
    if not (HERE / rel).is_file() and (HERE / (rel + ".gz")).is_file():
        rel += ".gz"
    b = (HERE / rel).read_bytes()
    return gzip.decompress(b) if rel.endswith(".gz") else b


class Ctx:
    def __init__(self):
        self.table = json.loads(raw("fixtures/release-table.json"))
        self.rel = json.loads(raw("fixtures/release-values.json"))
        self.vals = self.rel["graphs"]
        self.prov = json.loads(raw("fixtures/provenance.json"))
        self.ident = json.loads(raw("fixtures/identity.json"))
        self.records = {k: json.loads(raw(f"fixtures/records/{k}.json")) for k in RECORDS}
        self.events = json.loads((REPO / EVENTS_FILE).read_text())
        self.by_source = {v["source"]: k for k, v in self.prov["shipped_copies"].items()}
        self.copies = {}
        for rel in self.prov["shipped_copies"]:
            b = (HERE / rel).read_bytes()
            self.copies[rel] = gzip.decompress(b) if rel.endswith(".gz") else b
        self.B = {ev: {v: self.content(PROD + f"graphs/B2-B-{ev}-{v}.json")["graphs"] for v in ("sub", "subN45", "L")} for ev in EVENTS}
        self.cmp = self.content(PROD + "cmp/B2.json")["events"]
        self.pvals = self.content(PROD + "release/batchB2-values.json")["graphs"]
        self.rev = {}
        for base, tag in (("evidence", "review"), ("supp/evidence", "supplement")):
            for ev in EVENTS:
                for g in GRAPHS:
                    for kind in ("c", "N1", "N2"):
                        src = f"{base}/graphX/{ev}/{g}-{kind}.json"
                        if src in self.by_source:
                            self.rev[(tag, ev, g, kind)] = self.content(src)
        self.kmax = {"review": self.content("evidence/facX/kmax.json"), "supplement": self.content("supp/evidence/facX/kmax.json")}
        self.trows = {r["graph"]: r for r in self.table["graphs"]}
        self.review = self.records["independent_review"]["record"]["body"]
        self.supp = self.records["independent_review_supplement"]["record"]["body"]
        self.ut = self.supp["unified_release_table"]

    def content(self, source):
        rel = self.by_source[source]
        d = json.loads(self.copies[rel])
        return d["content"] if self.prov["shipped_copies"][rel]["how"] != "byte-exact" else d


def arr(d, blk):
    mu, r, m = blk.split("|")
    return [None if x is None else complex(*x) for x in d[f"{mu}|{r}"][m]]


def cval(v):
    return None if v is None else complex(*v)


def mul_exp(c, s):
    return [sum(c ** k / math.factorial(k) * s[n - k] for k in range(n + 1)) for n in range(len(s))]


def prefix_len(g, ev):
    return min([ORDERS.index(o) for g2, e2, o in WITHHELD if (g2, e2) == (g, ev)] + [6])


def rev_tag(ctx, g, ev, o):
    return ctx.vals[g]["events"][ev]["reviewer_value_from"][str(o)]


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


def check_pins(ctx, out, copies=None):
    copies = ctx.copies if copies is None else copies
    bad = [k for k, h in PINS.items() if sha((REPO / k).read_bytes()) != h]
    for k, h in RECORDS.items():
        if ctx.records[k]["source_record"]["sha256"] != h or ctx.prov["records_sha256"][k] != h:
            bad.append("record " + k)
    pcited = dict(ctx.records["producer_B2"]["record"]["files_sha256"])
    pcited.update({"<private directory>/" + k: v for k, v in ctx.records["producer_B2"]["record"]["pins_sha256"].items()})
    rcited = dict(ctx.review["evidence_sha256"])
    rcited.update(ctx.supp["evidence_sha256"])
    n_cited = 0
    for rel, info in sorted(ctx.prov["shipped_copies"].items()):
        b = copies[rel]
        cited = pcited.get(info["source"], rcited.get(info["source"]))
        if info["how"] == "byte-exact":
            if sha(b) != info["sha256_of_original"]:
                bad.append(rel)
        else:
            w = json.loads(b) if rel.endswith((".json", ".json.gz")) else None
            if w is not None and (w["source_file"]["sha256"] != info["sha256_of_original"] or w["source_file"]["file"] != info["source"]):
                bad.append(rel + " (wrapper)")
            if w is None and not rel.endswith(".jsonl") and info["sha256_of_original"] not in b.decode("utf-8", "replace"):
                bad.append(rel + " (header)")
        if cited is not None:
            n_cited += 1
            if cited != info["sha256_of_original"]:
                bad.append(rel + " (cited)")
    for rel, h in ctx.prov["files_sha256"].items():
        if rel == "fixtures/provenance.json":
            continue
        b = copies[rel] if rel in copies else raw(rel[:-3] if rel.endswith(".gz") else rel)
        if sha(b) != h:
            bad.append(rel)
    out["pins"] = {"pass": not bad, "compared": len(PINS) + 2 * len(RECORDS) + len(ctx.prov["shipped_copies"]) + n_cited + len(ctx.prov["files_sha256"]),
                   "measured": {"shipped_copies": len(ctx.prov["shipped_copies"]),
                                "copies_whose_original_a_record_cites": n_cited,
                                "listed_files": len(ctx.prov["files_sha256"]), "mismatches": bad}}
    return bad


def check_selection(ctx, out):
    rec = ctx.records["producer_B2"]["record"]
    sets = {"producer record": sorted(rec["graphs"]["B2"]), "unified table": sorted(ctx.ut),
            "unified table by graph": sorted(ctx.supp["unified_release_table_by_graph"]), "release values": sorted(ctx.vals),
            "release table": sorted(ctx.trows), "B-sub file": sorted(ctx.B["archived"]["sub"])}
    bad = [k for k, v in sets.items() if v != GRAPHS]
    cnt = {}
    for r in ctx.table["graphs"]:
        cnt[r["status"]] = cnt.get(r["status"], 0) + 1
    if cnt != {"release with label": 23, "release with label (partial)": 5}:
        bad.append(("graph counts", cnt))
    wh = sorted((g, ev, int(o)) for g in ctx.ut for ev in EVENTS for o, e in ctx.ut[g][ev].items() if e["decision"] == "withhold")
    nrel = sum(e["decision"] == "release-with-label" for g in ctx.ut for ev in EVENTS for e in ctx.ut[g][ev].values())
    if wh != sorted(WITHHELD) or nrel != 328:
        bad.append(("entries", nrel, wh))
    uc = ctx.supp["summary"]["unified_counts"]
    if (uc["entries"], uc["release_with_label"], uc["withhold"]) != (336, 328, 8):
        bad.append("supplement counts")
    part = sorted(g for g, r in ctx.supp["unified_release_table_by_graph"].items() if "partial" in r["decision"])
    if part != PARTIAL or sorted(g for g, r in ctx.trows.items() if r["status"].endswith("(partial)")) != PARTIAL:
        bad.append("partial set")
    out["selection"] = {"pass": not bad, "compared": 6 * 28 + 336,
                        "measured": {"graphs": len(GRAPHS), "statuses": cnt, "released_graph_event_orders": nrel,
                                     "withheld": [list(x) for x in wh], "failures": bad}}


def check_ids(ctx, out):
    bad = []
    rows = ctx.ident["dashboard_rows"]
    for g in GRAPHS:
        r, sid = ctx.trows[g], ctx.trows[g]["stable_id"]
        if r["cell"] != "gg-two_loop_born-0" or not re.fullmatch(r"[0-9a-f]{32}", sid) or sid != ctx.vals[g]["stable_id"]:
            bad.append(g)
        if rows[g]["graph_id"] != sid or rows[g]["name"] != g:
            bad.append((g, "dashboard row"))
        if any(ctx.B[ev][v][g]["id"] != sid for ev in EVENTS for v in ("sub", "subN45", "L")):
            bad.append((g, "producer id"))
    ids = [r["stable_id"] for r in ctx.table["graphs"]]
    if ctx.ident["same_name_or_id_elsewhere"]:
        bad.append("collision")
    out["ids"] = {"pass": not bad and len(set(ids)) == 28, "compared": 28 * 9, "measured": {"unique": len(set(ids)), "failures": bad}}


def check_structure(ctx, out):
    bad, n = [], 0
    for g in GRAPHS:
        if set(ctx.vals[g]["events"]) != set(EVENTS):
            bad.append((g, "events"))
            continue
        for ev, E in ctx.vals[g]["events"].items():
            if set(E["blocks"]) != set(BLOCKS):
                bad.append((g, ev, "blocks"))
                continue
            mx = 0.0
            has_w = prefix_len(g, ev) < 6
            for bk, Bk in E["blocks"].items():
                if any(len(Bk[k]) != 6 for k in ("value", "u_producer", "u")):
                    bad.append((g, ev, bk, "length"))
                    continue
                vs = [v for v in Bk["value"] if v is not None]
                n += len(vs)
                if not all(math.isfinite(x) for v in vs for x in v) or not all(math.isfinite(x) for x in Bk["u"] if x is not None):
                    bad.append((g, ev, bk, "finite"))
                b = arr(ctx.B[ev]["sub"][g], bk)
                Gr = max(abs(c) for c in b if c is not None)
                if Bk["G_released"] != Gr or (Bk["G"] is not None and Bk["G"] != Gr) or (Bk["G"] is None and not has_w):
                    bad.append((g, ev, bk, "G"))
                mx = max(mx, Gr)
            if E["max_abs_f_released"] != mx:
                bad.append((g, ev, "max_abs_f_released"))
    out["structure"] = {"pass": not bad, "compared": n, "measured": {"released_complex_values": n, "failures": bad[:20]}}


def check_central_route(ctx, out, vals=None):
    vals = ctx.vals if vals is None else vals
    bad, n = [], 0
    for g in GRAPHS:
        for ev in EVENTS:
            for bk in BLOCKS:
                b = arr(ctx.B[ev]["sub"][g], bk)
                c1 = [cval(v) for v in ctx.cmp[ev][g]["blocks"][bk]["value"]]
                c2 = [cval(v) for v in ctx.pvals[g]["events"][ev]["blocks"][bk]["value"]]
                for i, v in enumerate(vals[g]["events"][ev]["blocks"][bk]["value"]):
                    if v is None:
                        continue
                    n += 1
                    if not (complex(*v) == b[i] == c1[i] == c2[i]):
                        bad.append((g, ev, bk, ORDERS[i]))
    out["central_route"] = {"pass": not bad, "compared": n, "measured": {"failures": bad[:20], "n_failures": len(bad)}}
    return bad


def reviewer_value(ctx, g, ev, bk, o, rev=None):
    rev = ctx.rev if rev is None else rev
    R = rev[(rev_tag(ctx, g, ev, o), ev, g, "c")]
    return R["blocks"][bk][str(o)], R["e_mine"][bk][str(o)]


def check_producer_not_reviewer(ctx, out, vals=None):
    vals = ctx.vals if vals is None else vals
    bad, n, same_rev, same_both = [], 0, 0, 0
    for g in GRAPHS:
        for ev in EVENTS:
            for bk in BLOCKS:
                b = arr(ctx.B[ev]["sub"][g], bk)
                for i, v in enumerate(vals[g]["events"][ev]["blocks"][bk]["value"]):
                    if v is None:
                        continue
                    n += 1
                    m, _ = reviewer_value(ctx, g, ev, bk, ORDERS[i])
                    eq_rev = list(v) == list(m)
                    eq_both = complex(*m) == b[i]
                    same_rev += eq_rev
                    same_both += eq_both
                    if complex(*v) != b[i] or (eq_rev and not eq_both):
                        bad.append((g, ev, bk, ORDERS[i]))
    out["producer_not_reviewer"] = {"pass": not bad and same_rev == same_both, "compared": n,
                                    "measured": {"released_equal_to_reviewer_value": same_rev,
                                                 "reviewer_equal_to_producer": same_both, "failures": bad[:20]}}
    return bad


def check_u_producer(ctx, out, vals=None):
    vals = ctx.vals if vals is None else vals
    bad, n, worst = [], 0, 0.0
    for g in GRAPHS:
        for ev in EVENTS:
            for bk in BLOCKS:
                b, n45 = arr(ctx.B[ev]["sub"][g], bk), arr(ctx.B[ev]["subN45"][g], bk)
                u1 = ctx.cmp[ev][g]["blocks"][bk]["u"]
                u2 = ctx.pvals[g]["events"][ev]["blocks"][bk]["u"]
                up = vals[g]["events"][ev]["blocks"][bk]["u_producer"]
                for i in range(6):
                    if up[i] is None:
                        continue
                    n += 1
                    w = abs(abs(b[i] - n45[i]) - u1[i]) / max(u1[i], 1e-300)
                    worst = max(worst, w)
                    if not (up[i] == u1[i] == u2[i]) or w > 1e-15:
                        bad.append((g, ev, bk, ORDERS[i]))
    out["u_producer"] = {"pass": not bad, "compared": n,
                         "measured": {"max_rel_vs_abs_Bsub_minus_subN45": float("%.3g" % worst), "failures": bad[:20]}}
    return bad


def floor_of(labels):
    kinds = {("3e" if m.group(1) else "d") for lb in labels for m in FLOOR_RE.finditer(lb)}
    return FLOOR_3E if "3e" in kinds else FLOOR_D if kinds else None


def check_u_rule(ctx, out, vals=None, table=None):
    vals = ctx.vals if vals is None else vals
    trows = ctx.trows if table is None else {r["graph"]: r for r in table["graphs"]}
    bad, n, raised, nfl = [], 0, 0, 0
    for g in GRAPHS:
        for ev in EVENTS:
            E = vals[g]["events"][ev]
            for o in ORDERS:
                if (g, ev, o) in WSET:
                    continue
                row = trows[g]["by_event_order"][ev][str(o)]
                fk = floor_of(row["labels"])
                if fk != row["u_floor"] or fk != E["u_floor_by_order"][str(o)]:
                    bad.append((g, ev, o, "floor kind"))
                nfl += fk is not None
                i = ORDERS.index(o)
                for bk in BLOCKS:
                    Bk = E["blocks"][bk]
                    n += 1
                    up = Bk["u_producer"][i]
                    if fk is None:
                        want = up
                    else:
                        m, e = reviewer_value(ctx, g, ev, bk, o)
                        d = max(abs(m[0] - Bk["value"][i][0]), abs(m[1] - Bk["value"][i][1]))
                        want = max(up, d, 3 * e) if fk == FLOOR_3E else max(up, d)
                    raised += want > up
                    if Bk["u"][i] != want:
                        bad.append((g, ev, bk, o))
    out["u_rule"] = {"pass": not bad, "compared": n,
                     "measured": {"graph_event_orders_with_floor_label": nfl, "complex_values_where_floor_raises_u": raised,
                                  "failures": bad[:20], "n_failures": len(bad)}}
    return bad


def masked_null_positions(ctx, copies=None):
    """every (graph, event, order, block) whose value is null in a masked copy, per copy"""
    res = {}
    for rel, info in ctx.prov["shipped_copies"].items():
        if "masked" not in info["how"]:
            continue
        w = json.loads((copies or ctx.copies)[rel])
        c = w["content"]
        src = info["source"]
        nulls = set()
        if "/graphs/B2-B-" in src:
            ev = src.split("B2-B-")[1].split("-")[0]
            for g in c["graphs"]:
                for bk in BLOCKS:
                    for i, x in enumerate(arr(c["graphs"][g], bk)):
                        if x is None:
                            nulls.add((g, ev, ORDERS[i], bk))
        elif src.endswith("cmp/B2.json"):
            for ev in EVENTS:
                for g, G in c["events"][ev].items():
                    for bk in BLOCKS:
                        for i, x in enumerate(G["blocks"][bk]["value"]):
                            if x is None:
                                nulls.add((g, ev, ORDERS[i], bk))
        elif src.endswith("batchB2-values.json"):
            for g, G in c["graphs"].items():
                for ev in EVENTS:
                    for bk in BLOCKS:
                        for i, x in enumerate(G["events"][ev]["blocks"][bk]["value"]):
                            if x is None:
                                nulls.add((g, ev, ORDERS[i], bk))
        elif "/graphX/" in src:
            ev, g = src.split("/graphX/")[1].split("/")[0], c["graph"]
            for bk in BLOCKS:
                for o in ORDERS:
                    if c["blocks"][bk][str(o)] is None:
                        nulls.add((g, ev, o, bk))
        res[rel] = (nulls, [tuple(x) for x in w["masked_entries"]], src)
    return res


def check_withheld(ctx, out, vals=None, copies=None):
    vals = ctx.vals if vals is None else vals
    bad, nnull = [], 0
    for g in GRAPHS:
        for ev in EVENTS:
            E = vals[g]["events"][ev]
            if E["withheld_orders"] != sorted(o for g2, e2, o in WITHHELD if (g2, e2) == (g, ev)):
                bad.append((g, ev, "withheld_orders"))
            for bk in BLOCKS:
                Bk = E["blocks"][bk]
                for i, o in enumerate(ORDERS):
                    isnull = (Bk["value"][i] is None, Bk["u_producer"][i] is None, Bk["u"][i] is None)
                    nnull += isnull[0]
                    if isnull != (((g, ev, o) in WSET),) * 3:
                        bad.append((g, ev, bk, o))
    want = {(g, ev, o, bk) for g, ev, o in WITHHELD for bk in BLOCKS}
    mc = masked_null_positions(ctx, copies)
    for rel, (nulls, ents, src) in sorted(mc.items()):
        if sorted(ents) != sorted(WITHHELD):
            bad.append((rel, "masked_entries"))
        if "/graphX/" in src:
            ev = src.split("/graphX/")[1].split("/")[0]
            g = src.rsplit("/", 1)[1].split("-")[0]
            exp = {x for x in want if x[:2] == (g, ev)}
        elif "/graphs/B2-B-" in src:
            ev = src.split("B2-B-")[1].split("-")[0]
            exp = {x for x in want if x[1] == ev}
        else:
            exp = want
        if nulls != exp:
            bad.append((rel, "masked positions", len(nulls ^ exp)))
    # every reviewer value file of a graph-event with a withheld order is a masked copy
    for (tag, ev, g, kind), _ in ctx.rev.items():
        src = ("evidence" if tag == "review" else "supp/evidence") + f"/graphX/{ev}/{g}-{kind}.json"
        if any((g, ev) == (g2, e2) for g2, e2, _ in WITHHELD) and "masked" not in ctx.prov["shipped_copies"][ctx.by_source[src]]["how"]:
            bad.append((src, "not masked"))
    out["withheld"] = {"pass": not bad and nnull == 64, "compared": 56 * 48 + len(mc),
                       "measured": {"withheld_complex_values": nnull, "expected": "8 graph-event-orders x 8 blocks = 64",
                                    "masked_copies_checked": len(mc), "failures": bad[:20]}}
    return bad


def check_exp_raw(ctx, out, vals=None):
    vals = ctx.vals if vals is None else vals
    bad, worst, n = [], 0.0, 0
    for g in GRAPHS:
        for ev, E in vals[g]["events"].items():
            k = prefix_len(g, ev)
            for mu in ("mt", "1"):
                for r in ("helicity", "helicity_ref_top"):
                    rw = [cval(v) for v in E["blocks"][f"{mu}|{r}|raw"]["value"][:k]]
                    ex = [cval(v) for v in E["blocks"][f"{mu}|{r}|exp"]["value"][:k]]
                    d = max(abs(x - y) for x, y in zip(mul_exp(2 * EG, rw), ex)) / E["max_abs_f_released"]
                    n += k
                    worst = max(worst, d)
                    if d > 1e-13:
                        bad.append((g, ev, f"{mu}|{r}"))
    out["exp_raw"] = {"pass": not bad, "compared": n, "measured": {"max_rel_graph_max": float("%.3g" % worst), "failures": bad[:20]}}
    return bad


def check_mu_scaling(ctx, out, vals=None, mt_override=None):
    vals = ctx.vals if vals is None else vals
    mt = {"archived": float(ctx.events["archived"]["mt_GeV"]), "1TeV": float(Fraction(ctx.events["1TeV"]["mt"]))}
    mt.update(mt_override or {})
    bad, worst, n = [], 0.0, 0
    for g in GRAPHS:
        for ev, E in vals[g]["events"].items():
            k = prefix_len(g, ev)
            c = -2 * math.log(mt[ev] ** 2)
            for r in ("helicity", "helicity_ref_top"):
                for m in ("raw", "exp"):
                    a = [cval(v) for v in E["blocks"][f"mt|{r}|{m}"]["value"][:k]]
                    one = [cval(v) for v in E["blocks"][f"1|{r}|{m}"]["value"][:k]]
                    d = max(abs(x - y) for x, y in zip(mul_exp(c, a), one)) / E["max_abs_f_released"]
                    n += k
                    worst = max(worst, d)
                    if d > 1e-12:
                        bad.append((g, ev, r, m))
    out["mu_scaling"] = {"pass": not bad, "compared": n, "measured": {"m_t_GeV": mt, "max_rel_graph_max": float("%.3g" % worst),
                                                                     "failures": len(bad)}}
    return bad


def stats(ctx, g, ev, o, vals=None, rev=None):
    """the reviewer's per-entry comparison at one graph-event-order (cmp_b2 / cmp_s rules)"""
    vals = ctx.vals if vals is None else vals
    i = ORDERS.index(o)
    st = {"max_d_over_u": 0.0, "max_d_over_G": 0.0, "max_d_over_T1": 0.0, "max_e3_over_G": 0.0, "max_u_over_G": 0.0}
    R1 = R2 = True
    fails2, res, n, exact_G = [], 0, 0, True
    for bk in BLOCKS:
        Bk = vals[g]["events"][ev]["blocks"][bk]
        G = Bk["G"] if Bk["G"] is not None else Bk["G_released"]
        exact_G &= Bk["G"] is not None
        u = Bk["u_producer"][i]
        m, e = reviewer_value(ctx, g, ev, bk, o, rev)
        for c in (0, 1):
            d = abs(m[c] - Bk["value"][i][c])
            T1, T2 = max(3 * u, 3 * e, 1e-12 * G), max(u, 3 * e, 1e-12 * G)
            st["max_d_over_u"] = max(st["max_d_over_u"], d / u if u > 0 else 0)
            st["max_d_over_G"] = max(st["max_d_over_G"], d / G)
            st["max_d_over_T1"] = max(st["max_d_over_T1"], d / T1)
            st["max_e3_over_G"] = max(st["max_e3_over_G"], 3 * e / G)
            st["max_u_over_G"] = max(st["max_u_over_G"], u / G)
            R1 &= d <= T1
            if d > T2:
                R2 = False
                fails2.append((bk, ("Re", "Im")[c]))
            res += 3 * e < u
            n += 1
    return st, R1, R2, fails2, res, n, exact_G


def check_review_statistics(ctx, out, vals=None, rev=None):
    bad, n, worst, cons = [], 0, 0.0, 0
    for g in GRAPHS:
        for ev in EVENTS:
            for o in ORDERS:
                if (g, ev, o) in WSET:
                    continue
                e = ctx.ut[g][ev][str(o)]
                row = ctx.trows[g]["by_event_order"][ev][str(o)]
                st, R1, R2, f2, res, nn, exact_G = stats(ctx, g, ev, o, vals, rev)
                cons += not exact_G
                for k in STAT_KEYS:
                    if k not in e:
                        continue
                    if row.get(k) != e[k]:
                        bad.append((g, ev, o, k, "table vs record"))
                    if e[k] is None:
                        continue
                    n += 1
                    if exact_G:
                        w = abs(st[k] - e[k]) / max(abs(e[k]), 1e-300)
                        worst = max(worst, w)
                        if w > 1e-12:
                            bad.append((g, ev, o, k))
                    elif k == "max_d_over_u" and abs(st[k] - e[k]) > 1e-12 * max(abs(e[k]), 1e-300):
                        bad.append((g, ev, o, k))
                if "resolving_entries" in e and (e["resolving_entries"], e["entries"]) != (res, nn):
                    bad.append((g, ev, o, "resolving"))
                special = (g, ev, o) == ("D2852", "archived", 1)
                if not R1 or (not R2 and not special):
                    bad.append((g, ev, o, "R1" if not R1 else "R2"))
                if special:
                    want = sorted((x["block"], x["comp"]) for x in e["parent_entry"]["failing_entries"])
                    if R2 or sorted(f2) != want:
                        bad.append((g, ev, o, "D2852 R2 failing entries"))
    out["review_statistics"] = {"pass": not bad, "compared": n,
                                "measured": {"max_rel_vs_unified_table": float("%.3g" % worst),
                                             "graph_event_orders_with_masked_G_(conservative)": cons, "failures": bad[:20]}}
    return bad


def check_reviewer_reach(ctx, out):
    bad = []
    for g in GRAPHS:
        for ev in EVENTS:
            for o in ORDERS:
                if (g, ev, o) in WSET:
                    continue
                tag = rev_tag(ctx, g, ev, o)
                km = ctx.kmax["review"][f"{ev}|{g}"] if tag == "review" else ctx.kmax["supplement"][f"{ev}|{g}"]["kmax"]
                if o > km:
                    bad.append((g, ev, o, tag, km))
                if tag == "supplement" and o <= ctx.kmax["review"][f"{ev}|{g}"] and ctx.ut[g][ev][str(o)].get("source") != "supplement":
                    bad.append((g, ev, o, "source"))
    out["reviewer_reach"] = {"pass": not bad, "compared": 328, "measured": {"failures": bad}}


def check_sign(ctx, out, vals=None, rev=None):
    vals = ctx.vals if vals is None else vals
    rev = ctx.rev if rev is None else rev
    flips, outside, n = [], set(), 0
    for g in GRAPHS:
        for ev in EVENTS:
            R = rev[("review", ev, g, "c")]
            for bk in BLOCKS:
                Bk = vals[g]["events"][ev]["blocks"][bk]
                G = Bk["G"] if Bk["G"] is not None else Bk["G_released"]
                k0 = next(i for i, v in enumerate(Bk["value"]) if v is not None and abs(complex(*v)) > 1e-9 * G)
                z = complex(*R["blocks"][bk][str(ORDERS[k0])]) / complex(*Bk["value"][k0])
                n += 1
                if z.real <= 0:
                    flips.append((g, ev, bk))
                if abs(z - 1) >= 1e-6:
                    outside.add(f"{ev}|{g}")
    want = sorted(ctx.review["summary"]["sign"]["outside_1e6"])
    ok = not flips and sorted(outside) == want == ["1TeV|D3094", "1TeV|D3117"] and ctx.review["summary"]["sign"]["flips"] == 0
    out["sign"] = {"pass": ok, "compared": n, "measured": {"flips": flips, "outside_1e-6": sorted(outside)}}
    return flips


def check_negative_controls(ctx, out):
    bad, n_lead, bite, bite_fail = [], 0, 0, 0
    for g in GRAPHS:
        for ev in EVENTS:
            for bk in BLOCKS:
                Bk = ctx.vals[g]["events"][ev]["blocks"][bk]
                G = Bk["G"] if Bk["G"] is not None else Bk["G_released"]
                b = arr(ctx.B[ev]["sub"][g], bk)
                k0 = next(i for i, v in enumerate(b) if v is not None and abs(v) > 1e-9 * G)
                o = ORDERS[k0]
                R = ctx.rev[("review", ev, g, "c")]
                T0 = max(3 * ctx.cmp[ev][g]["blocks"][bk]["u"][k0], 3 * R["e_mine"][bk][str(o)], 1e-12 * G)
                for nk in ("N1", "N2"):
                    x = complex(*ctx.rev[("review", ev, g, nk)]["blocks"][bk][str(o)])
                    n_lead += 1
                    if max(abs(x.real - b[k0].real), abs(x.imag - b[k0].imag)) <= T0:
                        bad.append((g, ev, bk, nk))
    # supplement orders: where the box contribution bites (|N - mine| > 2 T1), N fails R1
    for g in GRAPHS:
        for ev in EVENTS:
            for o in ORDERS:
                if (g, ev, o) in WSET or rev_tag(ctx, g, ev, o) != "supplement":
                    continue
                i = ORDERS.index(o)
                for bk in BLOCKS:
                    Bk = ctx.vals[g]["events"][ev]["blocks"][bk]
                    if Bk["G"] is None:
                        continue
                    M = ctx.rev[("supplement", ev, g, "c")]
                    m, e = complex(*M["blocks"][bk][str(o)]), M["e_mine"][bk][str(o)]
                    b = complex(*Bk["value"][i])
                    T1 = max(3 * Bk["u_producer"][i], 3 * e, 1e-12 * Bk["G"])
                    for nk in ("N1", "N2"):
                        x = complex(*ctx.rev[("supplement", ev, g, nk)]["blocks"][bk][str(o)])
                        for f in (lambda z: z.real, lambda z: z.imag):
                            if abs(f(x) - f(m)) > 2 * T1:
                                bite += 1
                                if abs(f(x) - f(b)) > T1:
                                    bite_fail += 1
                                else:
                                    bad.append((g, ev, o, bk, nk))
    nc = ctx.supp["summary"]["negative_controls"]
    ok = not bad and ctx.review["summary"]["negative_controls"]["N1_box_times_minus1_fails_everywhere"] and \
        ctx.review["summary"]["negative_controls"]["N2_box_conjugated_fails_everywhere"] and \
        nc["N1_biting_entries"] == nc["N1_biting_and_fail"] and nc["N2_biting_entries"] == nc["N2_biting_and_fail"]
    out["negative_controls"] = {"pass": ok, "compared": n_lead + bite,
                                "measured": {"leading_order_controls_failing": n_lead - len(bad), "of": n_lead,
                                             "supplement_biting_entries_recomputed": bite, "biting_and_failing": bite_fail,
                                             "supplement_record_counts": nc,
                                             "note": "recomputed where G is shipped (graph-events with a masked G excluded)",
                                             "failures": bad[:20]}}


def check_labels(ctx, out, table=None):
    table = ctx.table if table is None else table
    bad = []
    for r in table["graphs"]:
        g = r["graph"]
        p = g in PARTIAL
        if r["status"] != ("release with label (partial)" if p else "release with label") or \
                r["dashboard_status"] != ("partial-with-label" if p else "complete-with-label") or \
                r["reviewer_decision_verbatim"] != ctx.supp["unified_release_table_by_graph"][g]["decision"]:
            bad.append((g, "status"))
        if sorted((w["event"], w["order"]) for w in r["withheld"]) != sorted((ev, o) for g2, ev, o in WITHHELD if g2 == g):
            bad.append((g, "withheld"))
        allab = []
        for ev in EVENTS:
            for o in ORDERS:
                e, row = ctx.ut[g][ev][str(o)], r["by_event_order"][ev][str(o)]
                if row["decision"] != e["decision"]:
                    bad.append((g, ev, o, "decision"))
                if e["decision"] == "withhold":
                    if row.get("reason") != e["reason"]:
                        bad.append((g, ev, o, "reason"))
                    continue
                if row["labels"] != e["labels"]:
                    bad.append((g, ev, o, "labels"))
                allab += [(ev, lb) for lb in row["labels"]]
        txt = " ".join(lb for _, lb in allab)
        if not any(lb.startswith("post-stop Amendment 3") and "sublam03 dropped" in lb for _, lb in allab):
            bad.append((g, "Amendment 3 label"))
        if ("producer sign control incomplete" in txt) != (g in SIGN_CONTROL_INCOMPLETE):
            bad.append((g, "sign-control label"))
        for ev in EVENTS:
            for key in POORLY[ev]:
                gk = [lb for e2, lb in allab if e2 == ev and key in lb]
                if gk and "poorly determined" not in gk[0]:
                    bad.append((g, ev, key))
    present = {key for r in table["graphs"] for ev in EVENTS for o in ORDERS
               for lb in r["by_event_order"][ev][str(o)].get("labels", []) for key in POORLY[ev] if key in lb}
    if present != {k for v in POORLY.values() for k in v}:
        bad.append(("poorly determined keys present", sorted(present)))
    out["labels"] = {"pass": not bad, "compared": 336,
                     "measured": {"partial": [r["graph"] for r in table["graphs"] if r["withheld"]],
                                  "poorly_determined_keys_in_labels": sorted(present), "failures": bad[:20]}}
    return bad


def check_hygiene(ctx, out, extra=None):
    hits, n = [], 0
    blobs = []
    for p in sorted(HERE.rglob("*")):
        if not p.is_file() or "__pycache__" in p.parts or p.name in ("verify.py", "results.json"):
            continue
        b = p.read_bytes()
        blobs.append((str(p.relative_to(HERE)), gzip.decompress(b) if p.suffix == ".gz" else b))
    for rel, b in blobs + list((extra or {}).items()):
        n += 1
        if private(b):
            hits.append(rel)
    out["hygiene"] = {"pass": not hits, "compared": n, "measured": {"files": n, "hits": hits,
                                                                     "not_scanned": "verify.py (holds the patterns), results.json (generated)"}}
    return hits


def check_readme(ctx, out):
    t = (HERE / "README.md").read_text()
    miss = [n for n in GRAPHS if n not in t]
    missn = [x for x in README_STATEMENTS if x not in t]
    out["readme"] = {"pass": not miss and not missn, "compared": len(GRAPHS) + len(README_STATEMENTS),
                     "measured": {"names_missing": miss, "statements_missing": missn}}


# ============================================================================================ negative controls
def controls(ctx):
    out = {}
    # 1 ship one withheld entry (D2840 1TeV eps^1, one block): a number in the withheld slot
    vals = copy.deepcopy(ctx.vals)
    tgt = ("D2840", "1TeV", "1|helicity|raw", 1)
    Bk = vals[tgt[0]]["events"][tgt[1]]["blocks"][tgt[2]]
    Bk["value"][5], Bk["u_producer"][5], Bk["u"][5] = list(Bk["value"][4]), Bk["u_producer"][4], Bk["u"][4]
    bw = check_withheld(ctx, {}, vals)
    out["ship_one_withheld_entry"] = {"target": list(tgt), "change": "a number (with u) in the withheld slot",
                                      "check_that_must_fail": "withheld, at that entry only",
                                      "failures": [list(x) for x in bw], "failed_for_stated_reason": bw == [tgt]}
    # 2 a producer value replaced by the reviewer's value
    vals = copy.deepcopy(ctx.vals)
    tgt = ("D3120", "archived", "1|helicity_ref_top|exp", 0)
    m, _ = reviewer_value(ctx, *tgt)
    vals[tgt[0]]["events"][tgt[1]]["blocks"][tgt[2]]["value"][ORDERS.index(tgt[3])] = list(m)
    bc, bp = check_central_route(ctx, {}, vals), check_producer_not_reviewer(ctx, {}, vals)
    out["reviewer_value_instead_of_producer"] = {
        "target": list(tgt), "change": "the released value replaced by the reviewer's value at that entry",
        "check_that_must_fail": "central_route and producer_not_reviewer, at that entry only",
        "central_route_failures": [list(x) for x in bc], "producer_not_reviewer_failures": [list(x) for x in bp],
        "failed_for_stated_reason": bc == [tgt] and bp == [tgt]}
    # 3 corrupt one value
    vals = copy.deepcopy(ctx.vals)
    tgt = ("D1336", "archived", "mt|helicity|raw", 3)
    vals[tgt[0]]["events"][tgt[1]]["blocks"][tgt[2]]["value"][tgt[3]][0] *= 1 + 1e-6
    be, bm = check_exp_raw(ctx, {}, vals), check_mu_scaling(ctx, {}, vals)
    out["corrupt_one_value"] = {"target": list(tgt), "check_that_must_fail": "exp_raw and mu_scaling, on that graph and configuration only",
                                "exp_raw_failures": be, "mu_scaling_failures": bm,
                                "failed_for_stated_reason": be == [("D1336", "archived", "mt|helicity")] and bm == [("D1336", "archived", "helicity", "raw")]}
    # 4 drop the floor at one entry where it raises u
    vals = copy.deepcopy(ctx.vals)
    tgt = next((g, ev, bk, o) for g in GRAPHS for ev in EVENTS for o in ORDERS if (g, ev, o) not in WSET
               and ctx.vals[g]["events"][ev]["u_floor_by_order"][str(o)] == FLOOR_3E for bk in BLOCKS
               if ctx.vals[g]["events"][ev]["blocks"][bk]["u"][ORDERS.index(o)] > ctx.vals[g]["events"][ev]["blocks"][bk]["u_producer"][ORDERS.index(o)])
    Bk = vals[tgt[0]]["events"][tgt[1]]["blocks"][tgt[2]]
    Bk["u"][ORDERS.index(tgt[3])] = Bk["u_producer"][ORDERS.index(tgt[3])]
    bu = check_u_rule(ctx, {}, vals)
    out["drop_floor_on_one_entry"] = {"target": list(tgt), "change": "u set back to u_producer at a floor-labelled entry",
                                      "check_that_must_fail": "u_rule, at that entry only", "failures": [list(x) for x in bu],
                                      "failed_for_stated_reason": bu == [tgt]}
    # 5 alter one u_producer
    vals = copy.deepcopy(ctx.vals)
    tgt = ("D3214", "1TeV", "mt|helicity_ref_top|raw", -1)
    vals[tgt[0]]["events"][tgt[1]]["blocks"][tgt[2]]["u_producer"][ORDERS.index(tgt[3])] *= 0.5
    bq = check_u_producer(ctx, {}, vals)
    out["alter_u_producer"] = {"target": list(tgt), "change": "u_producer x 0.5", "check_that_must_fail": "u_producer, at that entry only",
                               "failures": [list(x) for x in bq], "failed_for_stated_reason": bq == [tgt]}
    # 6 unmask one value in a masked copy (the producer's B-sub file at 1TeV, D1341 eps^1)
    copies = dict(ctx.copies)
    rel = ctx.by_source[PROD + "graphs/B2-B-1TeV-sub.json"]
    w = json.loads(copies[rel])
    w["content"]["graphs"]["D1341"]["mt|helicity"]["raw"][5] = [1.0, 0.0]
    copies[rel] = json.dumps(w).encode()
    bw = check_withheld(ctx, {}, None, copies)
    bp = check_pins(ctx, {}, copies)
    out["unmask_one_fixture_value"] = {"target": [rel, "D1341", "mt|helicity|raw", 1], "change": "a number in the masked slot",
                                       "check_that_must_fail": "withheld (that copy only) and pins (that copy only)",
                                       "withheld_failures": [list(x) for x in bw], "pins_failures": bp,
                                       "failed_for_stated_reason": bw == [(rel, "masked positions", 1)] and bp == [rel]}
    # 7 drop one label (the sign-control label of D3106 at archived eps^-3)
    table = copy.deepcopy(ctx.table)
    row = next(r for r in table["graphs"] if r["graph"] == "D3106")["by_event_order"]["archived"]["-3"]
    row["labels"] = [lb for lb in row["labels"] if "sign control" not in lb]
    bl = check_labels(ctx, {}, table)
    out["drop_one_label"] = {"target": ["D3106", "archived", -3], "change": "the producer sign-control label removed",
                             "check_that_must_fail": "labels, at that graph-event-order only", "failures": [list(x) for x in bl],
                             "failed_for_stated_reason": bl == [("D3106", "archived", -3, "labels")]}
    # 8 flip the sign of one graph
    vals = copy.deepcopy(ctx.vals)
    g = "D2970"
    for E in vals[g]["events"].values():
        for Bk in E["blocks"].values():
            Bk["value"] = [None if v is None else [-v[0], -v[1]] for v in Bk["value"]]
    bs = check_sign(ctx, {}, vals)
    br = check_review_statistics(ctx, {}, vals)
    out["flip_sign_of_one_graph"] = {"target": g, "change": "every value of the graph x -1",
                                     "check_that_must_fail": "sign (every block of that graph) and review_statistics (that graph only)",
                                     "sign_failures": len(bs), "review_statistics_failures": len(br),
                                     "failed_for_stated_reason": sorted(bs) == sorted((g, ev, bk) for ev in EVENTS for bk in BLOCKS)
                                     and bool(br) and all(x[0] == g for x in br)}
    # 9 one reviewer value changed
    rev = copy.deepcopy(ctx.rev)
    tgt = ("supplement", "archived", "D3270", "c")
    rev[tgt]["blocks"]["1|helicity|exp"]["0"][1] *= 1 + 1e-3
    br = check_review_statistics(ctx, {}, None, rev)
    out["alter_one_reviewer_value"] = {"target": ["D3270", "archived", "1|helicity|exp", 0, "Im"], "change": "x (1 + 1e-3)",
                                       "check_that_must_fail": "review_statistics, at that graph-event-order only",
                                       "failures": [list(x) for x in br],
                                       "failed_for_stated_reason": bool(br) and all(x[:3] == ("D3270", "archived", 0) for x in br)}
    # 10 an account label in a file
    bh = check_hygiene(ctx, {}, {"fixtures/injected.json": b'{"reviewer": "' + ("E" + "E").encode() + b'"}'})
    out["account_label_in_a_file"] = {"change": "a file naming the reviewer's account label", "check_that_must_fail": "hygiene, that file only",
                                      "failures": bh, "failed_for_stated_reason": bh == ["fixtures/injected.json"]}
    return out


# ============================================================================================ main
def run():
    ctx = Ctx()
    out = {}
    check_manifest(ctx, out)
    check_pins(ctx, out)
    check_selection(ctx, out)
    check_ids(ctx, out)
    check_structure(ctx, out)
    check_central_route(ctx, out)
    check_producer_not_reviewer(ctx, out)
    check_u_producer(ctx, out)
    check_u_rule(ctx, out)
    check_withheld(ctx, out)
    check_exp_raw(ctx, out)
    check_mu_scaling(ctx, out)
    check_review_statistics(ctx, out)
    check_reviewer_reach(ctx, out)
    check_sign(ctx, out)
    check_negative_controls(ctx, out)
    check_labels(ctx, out)
    check_hygiene(ctx, out)
    check_readme(ctx, out)
    ctl = controls(ctx)
    return {"schema": "gg-nl0-one-loop-products-stage3-batchB2/results/1",
            "package": "gg n_l^0 one-loop products, stage 3, batch B2 (28 graphs)",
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
        print("%-21s %s  %s" % (k, "PASS" if v["pass"] else "FAIL", json.dumps(v.get("measured", ""), ensure_ascii=False)[:150]))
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
