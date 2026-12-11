#!/usr/bin/env python3
"""Standard-library verifier of GG-NL0 one-loop products, stage 3, batches A (84 graphs) and A2 (24 graphs) of
g g -> t tbar H at two loops (n_l^0). Batch A3 is withheld; batch B is not part of this release.

Run from a checkout or a clean `git archive` of the repository (no network, no private path, no third-party module):
    python3 -B -I verify.py            # all checks and negative controls; compares with results.json; exit code 0 = pass
    python3 -B -I verify.py --write    # regenerate results.json (release steward only)

Checks (all from the shipped fixtures and one pinned public file of this repository):
  manifest           sha256 of every package file against MANIFEST.sha256; no unlisted or missing file (results.json is
                     checked by regeneration instead)
  pins               the public events file; every shipped frozen producer file decompresses to the sha256 its records
                     cite; the two release values files have exactly the sha256 cited by the batch-A and batch-A2 records
  selection          the values files hold exactly the 84 + 24 graphs of the release table; decisions 42/42 (A) and
                     10/14 (A2); no A3 graph or A3 factor (T19-T22) in any values-bearing file; the 16 A3 graphs only as
                     'withheld', without numbers
  ids                one stable id per graph, unique; batch-A ids equal the producer's diagram_id; cell gg n_l^0
  structure          every graph and event: 8 blocks (mu x reference x measure) x 6 orders, finite; max|f_G| recomputed
  exp_raw            exp series = exp(2 gamma_E eps) x raw series (tolerance 1e-13 of max|f_G|)
  mu_scaling         f(mu^2 = 1 GeV^2) = exp(-2 eps ln m_t^2) f(mu = m_t), with the event's m_t (173.3 / 175 GeV)
  u_rule             batch A: u = max(2 a_A, eps_ind max|f_G|); batch A2: u = max(|A - B|, a_A, a_B); exactly
  labels             structural label rules recomputed from the values and the producer's per-factor support; the
                     A2 large-u numbers recomputed; status 'release with label' exactly where a label applies
  independent_sample the reviewer's own values (17 graphs x 2 events, every block, order and component) agree with
                     the released values within T = max(3 u, 3 e_mine, 1e-12 G), G = largest |value| of the block;
                     this is the only check that sees an overall sign
  disclosures        the F2 hash list (187 cited files, 8 changed, frozen copies only where unchanged); flags
  hygiene            no private path, account label or e-mail in any package file (frozen files decompressed)
  readme             every graph name and every required statement appears in README.md
  review_addendum    review/addendum-20261211: every file has the sha256 its index lists, no unlisted file; the two
                     extracts name the full records by the pinned sha256; the selection file is the one the coverage
                     record cites; the 30 graphs are released graphs, all factor-covered; the sign-audit table counts
                     124 = 109 agree + 0 flipped + 15 not checked; the 11 chosen graphs' independent values, compared
                     with the released values under the stage-3 rule, pass and reproduce the record's max |diff|/T;
                     sign-audit-15 (record 218bb6c5, a second reviewer): its 15 graphs are exactly the 15 'not checked'
                     above, all 15 agree in sign (both the pre-registered and the n = 72 remedy pair), 0 flipped, so
                     124 = 109 + 15 independently sign-checked; q qbar magnitudes within the released u (remedy pair),
                     gg stage-2 magnitudes within 1e-8 of the series scale (13..73 x u, the reviewer's precision)
Negative controls (in memory; each must make its named check fail, and only for the stated reason):
  corrupt_one_value, flip_sign_of_one_released_graph, alter_one_u, drop_one_label, wrong_mt_at_1TeV,
  add_an_A3_graph, alter_one_frozen_byte, alter_one_addendum_byte, flip_one_sign_audit_15_result
"""
import argparse
import cmath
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
VALUES = {"A": ("out/release/batchA-values.json", "d538c7dd275a7cea1c576ff460f666d96a06cde25a802f25502bf7bda9a474c9"),
          "A2": ("out/release/batchA2-values.json", "e6c6fcb3e67c7d4e4841b858ebbc2f0098e82297443dac1c6a98b67bca63d98e")}
RECORDS = {"batchA": "2dc7d34ba25c57e98cf5940191c341dc092f5fc430dcad8fb128bd3302fed96c",
           "batchA-supplement": "f8ec4337ac3622e38e4db565672b8d073893cfa50af8bb275f28f3eb4c34dd7b",
           "batchA2": "154444d21eea5281b73f37b040af36cd78b713f7ec52a1ac5f6d1119b4c23ea8",
           "batchA2-supplement": "fdbf481cebbfaa2e7503eb3033d4eff77e74a68708fca8ee5519c8a920478c4d"}
REVIEW_SHA = "fa52e8ce0a6e8f21803e39dfb3e15d96c98642a3bd7011cc31c1a4678ae0b20c"
ADDENDUM = "review/addendum-20261211"
ADDENDUM_RECORDS = {"factor_coverage": "183d121f7e56e6d599760ae9c056f8786caba88f7fe6a45fbe2d493a90de768f",
                    "sign_audit": "4580b8e29f23100ac85f3bd170dfb75dd04dcfbf1a532460324b416f5638de7c",
                    "sign_audit_15": "218bb6c5631c8c15bde255a6a266359299d8eec158d28b938f3c9083d2896dae"}
SA15_REVIEWER = "Claude Opus 5.5, fresh context, independent account"
ADDENDUM_SELECTION = "1d360730ef9cfc187ecbc684e60d6d21ed8d6d5f8b62aa5443483573c01910d7"
A3 = ["D2903", "D2907", "D2999", "D3005", "D3020", "D3040", "D3045", "D3059", "D3167", "D3171", "D3263", "D3269", "D3284",
      "D3304", "D3309", "D3323"]
DRIFT = ["logs/EVENTS.log", "logs/costs.jsonl", "out/L/summary-archived-L.json", "src/a3_prep.py", "src/make_batch.py",
         "src/olm_call.py", "src/rb3_run.py", "srcA/ra3_run.py"]
EVENTS = ("archived", "1TeV")
BLOCKS = [f"{mu}|{r}|{m}" for mu in ("mt", "1") for r in ("helicity", "helicity_ref_top") for m in ("raw", "exp")]
EG = 0.5772156649015329
SHORT_TWO = "two-route-only at eps^0, eps^1"
SHORT_D3 = "producer criterion D3 missed its threshold at 1 TeV"
SHORT_U = "u inflated by route-B box non-convergence"
REVIEWER = "Claude Opus 5.5 (independent account), fresh context"
DOC = {"A": {"release": 42, "release with label": 42}, "A2": {"release": 10, "release with label": 14}}
README_STATEMENTS = [
    REVIEWER, SHORT_TWO, SHORT_D3, SHORT_U, "D2721", "D2766", "withheld", "A3", "[gtg]", "overall sign", "Batch B",
    "route-agreement uncertainty", "NinjaRS", "oneloopmaster", "Routes A, B, P, B-sub", "independent-sample",
    "post-comparison", "F2", "cited", "frozen", "erratum", "lock", "present/absent", "T21", "A3-only", "m_t = 175 GeV",
    "173.3", "not adopted", "108", "84", "24", "1e-9", "D3", "T44", "complete-with-label", "218bb6c5",
    "all 124 public one-loop-product graphs", "Claude Opus 5.5, fresh context, independent account", "13–73×",
    "not at u", "within the released u", "No value changes",
]
PRIV_RE = re.compile(rb"/shared/|/home/|/common/|/tmp/|~/|vhirschi|itphlies|claude-account|native-campaign|checks/|"
                     rb"\b(CC|OO|JJ|QQ|LL|HH|MM|AA|EE|PP|FF|DD)\b|@[A-Za-z]")
SUFFIX_RE = re.compile(rb"-([A-Za-z0-9]{8})\b")


def sha(b):
    return hashlib.sha256(b).hexdigest()


def private(b):
    if PRIV_RE.search(b):
        return True
    return any(re.search(rb"[a-z]", m) and re.search(rb"[A-Z]", m) and re.search(rb"[0-9]", m) for m in SUFFIX_RE.findall(b))


def jload(rel):
    p = HERE / rel
    b = p.read_bytes()
    return json.loads(gzip.decompress(b) if rel.endswith(".gz") else b)


class Ctx:
    def __init__(self):
        self.table = jload("fixtures/release-table.json")
        self.disc = jload("fixtures/disclosures.json")
        self.review = jload("fixtures/review.json")
        self.sample = jload("fixtures/independent-sample.json.gz")
        self.events = json.loads((REPO / EVENTS_FILE).read_text())
        self.frozen = {}
        for p in sorted((HERE / "fixtures/producer-frozen").rglob("*.gz")):
            rel = str(p.relative_to(HERE / "fixtures/producer-frozen"))[:-3]
            self.frozen[rel] = gzip.decompress(p.read_bytes())
        self.vals = {b: json.loads(self.frozen[VALUES[b][0]])["graphs"] for b in VALUES}
        self.rows = {g["graph"]: g for g in self.table["graphs"]}


def all_values(vals):
    for b in ("A", "A2"):
        for g, G in vals[b].items():
            yield b, g, G


def cser(block):
    return [complex(*x) for x in block["value"]]


def mul_exp(c, s):
    return [sum(c ** k / math.factorial(k) * s[n - k] for k in range(n + 1)) for n in range(len(s))]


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


def check_pins(ctx, out, frozen=None):
    frozen = ctx.frozen if frozen is None else frozen
    bad = [k for k, h in PINS.items() if sha((REPO / k).read_bytes()) != h]
    cited = {e["file"]: e for e in ctx.disc["provenance_F2"]["files"]}
    for rel, b in sorted(frozen.items()):
        e = cited.get(rel)
        if e is None or not e["current_equals_every_citation"] or any(h != sha(b) for h in e["cited_sha256_by_record"].values()):
            bad.append(rel)
    for blk, (rel, h) in VALUES.items():
        if rel not in frozen or sha(frozen[rel]) != h:
            bad.append("values " + blk)
    recs = {k: v["sha256"] for k, v in ctx.disc["provenance_F2"]["records"].items()}
    if recs != RECORDS or ctx.review["record"]["sha256"] != REVIEW_SHA:
        bad.append("records")
    out["pins"] = {"pass": not bad, "compared": len(PINS) + len(frozen) + 2 + 5,
                   "measured": {"public_files": len(PINS), "frozen_files": len(frozen), "values_files": 2, "mismatches": bad}}
    return bad


def check_selection(ctx, out, vals=None, table=None):
    vals = ctx.vals if vals is None else vals
    table = ctx.table if table is None else table
    rows = table["graphs"]
    bad = []
    for b in ("A", "A2"):
        if set(vals[b]) != {r["graph"] for r in rows if r["batch"] == b}:
            bad.append(("graph set", b))
        cnt = {}
        for r in rows:
            if r["batch"] == b:
                cnt[r["status"]] = cnt.get(r["status"], 0) + 1
        if cnt != DOC[b]:
            bad.append(("decisions", b, cnt))
    a3re = re.compile(r"\b(" + "|".join(A3) + r"|T19|T20|T21|T22)\b")
    for b in ("A", "A2"):
        for g, G in vals[b].items():
            if g in A3 or any(f in ("T19", "T20", "T21", "T22") for f in G["factors_in_line_order"]):
                bad.append(("A3 graph in values", g))
    for name, text in (("values A", json.dumps(vals["A"])), ("values A2", json.dumps(vals["A2"])),
                       ("independent sample", json.dumps(ctx.sample["values"]))):
        if a3re.search(text):
            bad.append(("A3 name in", name))
    wh = table["withheld"]
    if sorted(wh["graphs"]) != A3 or any(r["graph"] in A3 for r in rows) or set(wh) - {"batch", "graphs", "count", "reason", "dashboard_status"}:
        bad.append(("withheld list",))
    out["selection"] = {"pass": not bad, "compared": len(rows) + len(A3),
                        "measured": {"A": len(vals["A"]), "A2": len(vals["A2"]), "withheld_A3": len(wh["graphs"]), "failures": bad}}
    return bad


def check_ids(ctx, out):
    rows = ctx.table["graphs"]
    ids = [r["stable_id"] for r in rows]
    bad = [r["graph"] for r in rows if r["batch"] == "A" and ctx.vals["A"][r["graph"]]["diagram_id"] != r["stable_id"]]
    bad += [r["graph"] for r in rows if r["cell"] != "gg-two_loop_born-0" or not re.fullmatch(r"[0-9a-f]{32}", r["stable_id"])]
    ok = not bad and len(set(ids)) == len(ids) == 108
    out["ids"] = {"pass": ok, "compared": len(rows), "measured": {"unique": len(set(ids)), "failures": bad}}


def check_structure(ctx, out):
    bad, n = [], 0
    for b, g, G in all_values(ctx.vals):
        if set(G["events"]) != set(EVENTS):
            bad.append((g, "events"))
            continue
        for ev, E in G["events"].items():
            if set(E["blocks"]) != set(BLOCKS):
                bad.append((g, ev, "blocks"))
                continue
            m = 0.0
            for bk, B in E["blocks"].items():
                for key in ("value", "u", "a_A", "a_B", "abs_A_minus_B"):
                    if len(B[key]) != 6:
                        bad.append((g, ev, bk, key))
                for v in B["value"]:
                    n += 1
                    if not all(math.isfinite(x) for x in v):
                        bad.append((g, ev, bk, "finite"))
                    m = max(m, math.hypot(*v))
            if abs(m - E["max_abs_f"]) > 4e-16 * m:
                bad.append((g, ev, "max_abs_f"))
    out["structure"] = {"pass": not bad, "compared": n, "measured": {"failures": bad[:20]}}


def check_exp_raw(ctx, out, vals=None):
    vals = ctx.vals if vals is None else vals
    bad, worst, n = [], 0.0, 0
    for b, g, G in all_values(vals):
        for ev, E in G["events"].items():
            for mu in ("mt", "1"):
                for r in ("helicity", "helicity_ref_top"):
                    raw, ex = cser(E["blocks"][f"{mu}|{r}|raw"]), cser(E["blocks"][f"{mu}|{r}|exp"])
                    d = max(abs(x - y) for x, y in zip(mul_exp(2 * EG, raw), ex)) / E["max_abs_f"]
                    n += 6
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
    for b, g, G in all_values(vals):
        for ev, E in G["events"].items():
            c = -2 * math.log(mt[ev] ** 2)
            for r in ("helicity", "helicity_ref_top"):
                for m in ("raw", "exp"):
                    a, one = cser(E["blocks"][f"mt|{r}|{m}"]), cser(E["blocks"][f"1|{r}|{m}"])
                    d = max(abs(x - y) for x, y in zip(mul_exp(c, a), one)) / E["max_abs_f"]
                    n += 6
                    worst = max(worst, d)
                    if d > 1e-12:
                        bad.append((g, ev, r, m))
    out["mu_scaling"] = {"pass": not bad, "compared": n, "measured": {"m_t_GeV": mt, "max_rel_graph_max": float("%.3g" % worst),
                                                                     "failures": len(bad)}}
    return bad


def check_u_rule(ctx, out, vals=None):
    vals = ctx.vals if vals is None else vals
    bad, n = [], 0
    for b, g, G in all_values(vals):
        for ev, E in G["events"].items():
            for bk, B in E["blocks"].items():
                for i in range(6):
                    n += 1
                    if b == "A":
                        want = max(2 * B["a_A"][i], E["eps_ind"] * E["max_abs_f"])
                    else:
                        want = max(B["abs_A_minus_B"][i], B["a_A"][i], B["a_B"][i])
                    if B["u"][i] != want:
                        bad.append((g, ev, bk, i))
    out["u_rule"] = {"pass": not bad, "compared": n, "measured": {"failures": bad[:20]}}
    return bad


def label_rules(ctx, vals, rows):
    """Expected labels from the values, the producer's per-factor support and the independent sample."""
    exp = {}
    for r in rows:
        g, b = r["graph"], r["batch"]
        G = vals[b][g]
        want = set()
        if b == "A" and not r["independent_sample"]:
            sup = G["independent_support_per_factor"].values()
            if any(s.startswith("none (two routes only)") for s in sup):
                want.add(SHORT_TWO)
            if "T44" in G["factors_in_line_order"]:
                want.add(SHORT_D3)
        if b == "A2":
            for ev, E in G["events"].items():
                q = max(x / E["max_abs_f"] for B in E["blocks"].values() for x in B["abs_A_minus_B"])
                if q > 1e-9:
                    want.add((ev, q))
        exp[g] = want
    return exp


def check_labels(ctx, out, table=None):
    table = ctx.table if table is None else table
    rows = table["graphs"]
    exp = label_rules(ctx, ctx.vals, rows)
    bad = []
    for r in rows:
        g, want = r["graph"], exp[r["graph"]]
        have = set()
        if SHORT_TWO in r["labels"]:
            have.add(SHORT_TWO)
        if SHORT_D3 in r["labels"]:
            have.add(SHORT_D3)
        for ev, (short, text) in r["labels_by_event"].items():
            m = re.search(r"max\|A-B\|/max\|f\| = ([0-9.e+-]+)\)", text)
            q = next((x[1] for x in want if isinstance(x, tuple) and x[0] == ev), None)
            if short != SHORT_U or f"{ev}: {SHORT_U}" not in r["labels"] or m is None or q is None or float(m.group(1)) != float("%.2e" % q):
                bad.append((g, ev, "large-u label"))
            have.add((ev, q))
        if have != want:
            bad.append((g, "label set", sorted(map(str, want - have)), sorted(map(str, have - want))))
        if (r["status"] == "release with label") != bool(r["labels"]) or r["dashboard_status"] != ("complete-with-label" if r["labels"] else "complete"):
            bad.append((g, "status"))
    n2 = sum(1 for w in exp.values() for x in w if isinstance(x, tuple))
    ok = not bad and n2 == 14 and sum(1 for w in exp.values() if SHORT_TWO in w) == 40
    out["labels"] = {"pass": ok, "compared": len(rows),
                     "measured": {"two_route_only": sum(1 for w in exp.values() if SHORT_TWO in w),
                                  "D3_at_1TeV": sorted(g for g, w in exp.items() if SHORT_D3 in w), "A2_large_u_pairs": n2,
                                  "every_value": table["labels_on_every_value"], "failures": bad[:20]}}
    return bad


def check_independent_sample(ctx, out, vals=None):
    vals = ctx.vals if vals is None else vals
    smp = ctx.sample["values"]
    rows = ctx.rows
    bad, n, worst = [], 0, {}
    sampled = sorted(g for g, r in rows.items() if r["independent_sample"])
    if sorted(smp) != sampled or len(sampled) != 17:
        bad.append(("sample set",))
    for g in sorted(smp):
        b = rows[g]["batch"]
        for ev in EVENTS:
            E, S = vals[b][g]["events"][ev], smp[g][ev]
            gw = 0.0
            for bk in BLOCKS:
                B = E["blocks"][bk]
                G = max(math.hypot(*v) for v in B["value"])
                for i, o in enumerate(range(-4, 2)):
                    mine = S["blocks"][bk][str(o)]
                    T = max(3 * B["u"][i], 3 * S["e_mine"][bk][str(o)], 1e-12 * G)
                    for c in (0, 1):
                        n += 1
                        d = abs(mine[c] - B["value"][i][c])
                        if G > 0:
                            gw = max(gw, d / G)
                        if d > T:
                            bad.append((g, ev, bk, o, "Re" if c == 0 else "Im"))
            worst[b] = max(worst.get(b, 0.0), gw)
    keys = sorted({(x[0], x[1]) for x in bad if len(x) > 2})
    out["independent_sample"] = {"pass": not bad, "compared": n,
                                 "measured": {"graphs": len(smp), "graph_events": 2 * len(smp),
                                              "max_abs_diff_over_G": {k: float("%.3g" % v) for k, v in sorted(worst.items())},
                                              "failing_graph_events": [list(k) for k in keys], "failing_entries": len(bad)}}
    return keys


def check_review_addendum(ctx, out, files=None):
    base = HERE / ADDENDUM
    if files is None:
        files = {str(p.relative_to(base)): p.read_bytes() for p in sorted(base.rglob("*")) if p.is_file()}
    idx = json.loads(files["index.json"])
    bad = [("sha256", k) for k, h in idx["files_sha256"].items() if k not in files or sha(files[k]) != h]
    bad += [("unlisted", k) for k in sorted(set(files) - set(idx["files_sha256"]) - {"index.json"})]
    if bad:
        out["review_addendum"] = {"pass": False, "compared": len(idx["files_sha256"]), "measured": {"failures": bad}}
        return bad
    cov = json.loads(files["factor-coverage/extract.json"])
    sig = json.loads(files["sign-audit/extract.json"])
    for key, ext in (("factor_coverage", cov), ("sign_audit", sig)):
        if not (idx["records"][key]["sha256"] == ext["source_record"]["sha256"] == ADDENDUM_RECORDS[key]):
            bad.append(("record pin", key))
    cb, sb = cov["body"], sig["body"]
    if sha(files["factor-coverage/selection.json"]) != ADDENDUM_SELECTION or cb["selection_rule"]["selection_sha256"] != ADDENDUM_SELECTION:
        bad.append(("selection pin",))
    if idx["reviewer_line"] != "Claude Opus 5.5 (independent account)" or idx["fresh_context"] is not False:
        bad.append(("reviewer line",))
    rel = {r["graph"] for r in ctx.table["graphs"]}
    pg = cb["per_graph"]
    if len(pg) != 30 or any(g["graph"] not in rel or g["status"] != "factor-covered" for g in pg) or cb["counts"]["factor_covered"] != 30:
        bad.append(("coverage table",))
    signs = [g["sign"] for g in sb["per_graph"]]
    c = sb["counts"]
    if not (len(signs) == c["in_scope"] == 124 and signs.count("sign agrees") == c["sign agrees"] == 109
            and c["flipped"] == 0 == signs.count("flipped") and signs.count("not checked") == c["not checked"] == 15):
        bad.append(("sign-audit counts",))
    s15 = json.loads(files["sign-audit-15/extract.json"])
    r15 = idx["records"]["sign_audit_15"]
    if not (r15["sha256"] == s15["source_record"]["sha256"] == ADDENDUM_RECORDS["sign_audit_15"]) or s15["reviewer_line"] != SA15_REVIEWER \
            or r15["reviewer_line"] != SA15_REVIEWER or not s15["record"]["body"]["reviewer"].startswith(SA15_REVIEWER):
        bad.append(("record pin", "sign_audit_15"))
    b15 = s15["record"]["body"]
    pg15 = b15["per_graph"]
    nc = sorted(g["graph"] for g in sb["per_graph"] if g["sign"] == "not checked")
    if sorted(g["graph"] for g in pg15) != nc or len(nc) != 15 or b15["closes_gap_in"]["sha256"] != ADDENDUM_RECORDS["sign_audit"]:
        bad.append(("sign-audit-15 graph set",))
    res, rem = [g["result"] for g in pg15], [g["remedy_n72"]["result"] for g in pg15]
    if res.count("sign agrees") != 15 or rem.count("sign agrees") != 15 or b15["FAILURES"]["flipped_public_graphs"] \
            or b15["counts_15"] != {"sign agrees": 15, "flipped": 0, "magnitude mismatch": 0, "not run": 0}:
        bad.append(("sign-audit-15 counts",))
    qq15 = [g["remedy_n72"] for g in pg15 if g["cell"].startswith("qqbar")]
    gg15 = [g["remedy_n72"] for g in pg15 if g["cell"].startswith("gg")]
    q_du = max(x["max_d_over_u"] for x in qq15)
    g_du = (min(x["max_d_over_u"] for x in gg15), max(x["max_d_over_u"] for x in gg15))
    g_ds = max(x["max_d_over_S"] for x in gg15)
    if len(qq15) != 6 or len(gg15) != 9 or q_du > 1 or g_ds > 1e-8 or not (13 <= g_du[0] and g_du[1] <= 74):
        bad.append(("sign-audit-15 magnitudes",))
    comb = idx["combined_sign_audit"]
    if not (comb["independently_sign_checked"] == comb["public_one_loop_product_graphs_in_scope"] == c["sign agrees"] + len(pg15) == 124
            and comb["flipped"] == 0 and comb["values_changed"] == 0):
        bad.append(("combined sign audit",))
    n, worst = 0, 0.0
    chosen = cb["selection_rule"]["chosen"]
    if len(chosen) != 11 or set(chosen.values()) != set(cb["comparison_chosen"]):
        bad.append(("chosen set",))
    for f, g in sorted(chosen.items()):
        b = ctx.rows[g]["batch"]
        for ev in EVENTS:
            S = json.loads(files[f"factor-coverage/values/{ev}/{g}.json"])
            E = ctx.vals[b][g]["events"][ev]
            mx = 0.0
            for bk in BLOCKS:
                B = E["blocks"][bk]
                G = max(math.hypot(*v) for v in B["value"])
                for i, o in enumerate(range(-4, 2)):
                    mine = S["blocks"][bk][str(o)]
                    T = max(3 * B["u"][i], 3 * S["e_mine"][bk][str(o)], 1e-12 * G)
                    for cc in (0, 1):
                        n += 1
                        mx = max(mx, abs(mine[cc] - B["value"][i][cc]) / T)
            rec = cb["comparison_chosen"][g]["events"][ev]["max_diff_over_T"]
            worst = max(worst, mx)
            if mx > 1 or abs(mx - rec) > 1e-6 * max(rec, 1e-300) or not cb["comparison_chosen"][g]["pass_"]:
                bad.append(("chosen comparison", g, ev, mx, rec))
    out["review_addendum"] = {"pass": not bad, "compared": n,
                              "measured": {"files": len(idx["files_sha256"]), "coverage_graphs": len(pg), "chosen": len(chosen),
                                           "chosen_max_diff_over_T": float("%.4g" % worst),
                                           "sign_audit": {k: c[k] for k in ("in_scope", "sign agrees", "flipped", "not checked")},
                                           "sign_audit_15": {"graphs": len(pg15), "sign agrees": res.count("sign agrees"),
                                                             "qqbar_max_d_over_u_remedy": float("%.3g" % q_du),
                                                             "gg_d_over_u_remedy": [float("%.3g" % x) for x in g_du],
                                                             "gg_max_d_over_S_remedy": float("%.3g" % g_ds)},
                                           "independently_sign_checked": comb["independently_sign_checked"],
                                           "failures": [list(map(str, x)) for x in bad]}}
    return bad


def check_disclosures(ctx, out):
    d = ctx.disc
    F2 = d["provenance_F2"]
    files = F2["files"]
    drift = sorted(e["file"] for e in files if not e["current_equals_every_citation"])
    ok_drift = drift == DRIFT == sorted(F2["changed_after_records"])
    frozen_ok = all(e["frozen_copy"].startswith("shipped") == (e["file"] in ctx.frozen) for e in files) \
        and all(e["current_equals_every_citation"] for e in files if e["file"] in ctx.frozen) \
        and all(e["frozen_copy"].startswith("none") for e in files if not e["current_equals_every_citation"])
    counts_ok = F2["counts"]["cited_files"] == len(files) == 187 and F2["counts"]["shipped_frozen"] == len(ctx.frozen)
    fl = d["flags"]
    flags_ok = fl["D3_at_1TeV"]["graphs"] == ["D2721", "D2766"] and fl["route_P_T21_1TeV_miss"]["graphs_released_here"] == [] \
        and "lock" in fl["lock_breach_and_correction"]["statement"] and "routes A, B, P, B-sub" in d["independence"]["statement"]
    rv = ctx.review
    rv_ok = rv["reviewer"] == REVIEWER and rv["release_table_counts"]["A3"] == {"withhold": 16}
    ok = ok_drift and frozen_ok and counts_ok and flags_ok and rv_ok
    out["disclosures"] = {"pass": ok, "compared": len(files),
                          "measured": {"cited_files": len(files), "changed_after_records": drift, "shipped_frozen": len(ctx.frozen),
                                       "flags_present": flags_ok, "review_line": rv["reviewer"]}}


def check_hygiene(ctx, out, extra=None):
    hits = []
    for p in sorted(HERE.rglob("*")):
        if not p.is_file() or "__pycache__" in p.parts or p.name == "verify.py":
            continue
        b = p.read_bytes()
        if p.suffix == ".gz":
            b = gzip.decompress(b)
        if private(b):
            hits.append(str(p.relative_to(HERE)))
    for name, b in (extra or {}).items():
        if private(b):
            hits.append(name)
    out["hygiene"] = {"pass": not hits, "compared": len(list(HERE.rglob("*"))), "measured": {"hits": hits}}
    return hits


def check_readme(ctx, out):
    t = (HERE / "README.md").read_text()
    names = sorted(ctx.rows)
    miss = [n for n in names if n not in t]
    missn = [x for x in README_STATEMENTS if x not in t]
    out["readme"] = {"pass": not miss and not missn, "compared": len(names) + len(README_STATEMENTS),
                     "measured": {"names_missing": miss, "statements_missing": missn}}


# ============================================================================================ negative controls
def controls(ctx):
    out = {}
    # 1 corrupt one value (A, real part x (1 + 1e-6))
    vals = copy.deepcopy(ctx.vals)
    tgt = ("A", "D1229", "archived", "mt|helicity|raw", 4)
    vals[tgt[0]][tgt[1]]["events"][tgt[2]]["blocks"][tgt[3]]["value"][tgt[4]][0] *= 1 + 1e-6
    be, bm = check_exp_raw(ctx, {}, vals), check_mu_scaling(ctx, {}, vals)
    out["corrupt_one_value"] = {"target": list(tgt[1:]), "check_that_must_fail": "exp_raw and mu_scaling, on that graph and configuration only",
                                "exp_raw_failures": be, "mu_scaling_failures": bm,
                                "failed_for_stated_reason": be == [("D1229", "archived", "mt|helicity")] and bm == [("D1229", "archived", "helicity", "raw")]}
    # 2 flip the overall sign of one released graph (every value, both events)
    vals = copy.deepcopy(ctx.vals)
    g = "D1233"
    for E in vals["A"][g]["events"].values():
        for B in E["blocks"].values():
            B["value"] = [[-x, -y] for x, y in B["value"]]
    bs = check_independent_sample(ctx, {}, vals)
    be, bm, bu = check_exp_raw(ctx, {}, vals), check_mu_scaling(ctx, {}, vals), check_u_rule(ctx, {}, vals)
    out["flip_sign_of_one_released_graph"] = {
        "target": g, "change": "every value of the graph times -1 (both events, all blocks), u unchanged",
        "check_that_must_fail": "independent_sample, for that graph at both events only (exp_raw, mu_scaling and u_rule cannot see a sign)",
        "independent_sample_failures": [list(x) for x in bs],
        "failed_for_stated_reason": bs == [(g, "1TeV"), (g, "archived")] and not be and not bm and not bu}
    # 3 alter one u
    vals = copy.deepcopy(ctx.vals)
    tgt = ("A2", "D4925", "1TeV", "1|helicity_ref_top|exp", 5)
    vals[tgt[0]][tgt[1]]["events"][tgt[2]]["blocks"][tgt[3]]["u"][tgt[4]] *= 0.5
    bu = check_u_rule(ctx, {}, vals)
    out["alter_one_u"] = {"target": list(tgt[1:]), "change": "u x 0.5", "check_that_must_fail": "u_rule, on that value only",
                          "failures": bu, "failed_for_stated_reason": bu == [tgt[1:]]}
    # 4 drop one label (an A2 large-u label)
    tab = copy.deepcopy(ctx.table)
    r = next(x for x in tab["graphs"] if x["graph"] == "D5179")
    r["labels"] = [x for x in r["labels"] if SHORT_U not in x and "non-convergence" not in x]
    r["labels_by_event"] = {}
    bl = check_labels(ctx, {}, tab)
    out["drop_one_label"] = {"target": ["D5179", "archived", SHORT_U], "check_that_must_fail": "labels, for that graph only",
                             "failures": [list(map(str, x)) for x in bl],
                             "failed_for_stated_reason": len(bl) >= 1 and all(x[0] == "D5179" for x in bl)}
    # 5 the protocol text's m_t = 173.3 at 1 TeV
    o = {}
    bm = check_mu_scaling(ctx, o, mt_override={"1TeV": 173.3})
    n1 = sum(4 for b, g, G in all_values(ctx.vals))
    out["wrong_mt_at_1TeV"] = {"change": "m_t = 173.3 GeV at the 1 TeV point", "check_that_must_fail": "mu_scaling at every 1 TeV row",
                               "failures": len(bm), "rows_at_1TeV": n1, "worst": o["mu_scaling"]["measured"]["max_rel_graph_max"],
                               "failed_for_stated_reason": len(bm) == n1 and all(x[1] == "1TeV" for x in bm)}
    # 6 an A3 graph slipped into the release (values copied from a batch-A graph, renamed)
    vals = copy.deepcopy(ctx.vals)
    tab = copy.deepcopy(ctx.table)
    vals["A"]["D3304"] = copy.deepcopy(vals["A"]["D1229"])
    vals["A"]["D3304"]["factors_in_line_order"] = ["T13", "T22"]
    tab["graphs"].append(dict(next(x for x in tab["graphs"] if x["graph"] == "D1229"), graph="D3304"))
    bsel = check_selection(ctx, {}, vals, tab)
    out["add_an_A3_graph"] = {"target": "D3304", "check_that_must_fail": "selection",
                              "failures": [list(map(str, x)) for x in bsel],
                              "failed_for_stated_reason": any(x[0] == "A3 graph in values" for x in bsel) and any(x[0] == "decisions" for x in bsel)}
    # 7 one byte of a frozen producer file changed
    fr = dict(ctx.frozen)
    rel = "src/rb_core.py"
    fr[rel] = fr[rel][:-1] + bytes([fr[rel][-1] ^ 1])
    bp = check_pins(ctx, {}, fr)
    out["alter_one_frozen_byte"] = {"target": rel, "check_that_must_fail": "pins, for that file only", "failures": bp,
                                    "failed_for_stated_reason": bp == [rel]}
    # 8 one byte added to an addendum file (an independent value file of the coverage review)
    base = HERE / ADDENDUM
    files = {str(p.relative_to(base)): p.read_bytes() for p in sorted(base.rglob("*")) if p.is_file()}
    rel = "factor-coverage/values/archived/D4926.json"
    files[rel] = files[rel] + b" "
    ba = check_review_addendum(ctx, {}, files)
    out["alter_one_addendum_byte"] = {"target": ADDENDUM + "/" + rel, "change": "one trailing byte added (the JSON still parses)",
                                      "check_that_must_fail": "review_addendum, for that file's sha256 only", "failures": [list(x) for x in ba],
                                      "failed_for_stated_reason": ba == [("sha256", rel)]}
    # 9 one result of the second sign audit set to 'flipped' (file and index sha256 updated consistently in memory)
    files = {str(p.relative_to(base)): p.read_bytes() for p in sorted(base.rglob("*")) if p.is_file()}
    rel = "sign-audit-15/extract.json"
    ext = json.loads(files[rel])
    ext["record"]["body"]["per_graph"][0]["result"] = "flipped"
    files[rel] = (json.dumps(ext, indent=1, ensure_ascii=False) + "\n").encode()
    idx = json.loads(files["index.json"])
    idx["files_sha256"][rel] = sha(files[rel])
    files["index.json"] = (json.dumps(idx, indent=1, ensure_ascii=False) + "\n").encode()
    ba = check_review_addendum(ctx, {}, files)
    out["flip_one_sign_audit_15_result"] = {"target": ADDENDUM + "/" + rel + " per_graph[0] (" + ext["record"]["body"]["per_graph"][0]["graph"] + ")",
                                            "change": "result 'sign agrees' -> 'flipped', hashes kept consistent",
                                            "check_that_must_fail": "review_addendum, on the sign-audit-15 counts only",
                                            "failures": [list(x) for x in ba], "failed_for_stated_reason": ba == [("sign-audit-15 counts",)]}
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
    check_exp_raw(ctx, out)
    check_mu_scaling(ctx, out)
    check_u_rule(ctx, out)
    check_labels(ctx, out)
    check_independent_sample(ctx, out)
    check_disclosures(ctx, out)
    check_hygiene(ctx, out)
    check_readme(ctx, out)
    check_review_addendum(ctx, out)
    ctl = controls(ctx)
    return {"schema": "gg-nl0-one-loop-products-stage3-batchA-A2/results/1",
            "package": "GG-NL0 one-loop products, stage 3, batches A (84) and A2 (24); A3 withheld",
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
