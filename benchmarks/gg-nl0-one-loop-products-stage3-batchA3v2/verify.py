#!/usr/bin/env python3
"""Standard-library verifier of GG-NL0 one-loop products, stage 3, batch A3 v2 (16 graphs) of g g -> t tbar H at two
loops (n_l^0): the 16 graphs with a factor T19-T22, withheld in the A/A2 release and re-issued after the sign defect was
fixed.

Run from a checkout or a clean `git archive` of the repository (no network, no private path, no third-party module):
    python3 -B -I verify.py            # all checks and negative controls; compares with results.json; exit code 0 = pass
    python3 -B -I verify.py --write    # regenerate results.json (release steward only)

Checks:
  manifest            sha256 of every package file against MANIFEST.sha256; no unlisted or missing file
  pins                the public events file; the values file decompresses to the sha256 the producer's A3 v2 record and
                      the A3 v2 review cite; every shipped frozen copy has the sha256 its directory and the F2 erratum
                      name; every shipped file has the sha256 fixtures/provenance.json lists; the record extracts name
                      the pinned full-record sha256
  selection           exactly the 16 A3 graphs, each with a T19-T22 factor; decisions 8 release / 8 release with label
  ids                 one stable id per graph (32 hex), unique; cell gg n_l^0
  structure           every graph and event: 8 blocks x 6 orders, value/u/a_P/a_B/|P-B|, finite; max|f_G| recomputed
  exp_raw             exp series = exp(2 gamma_E eps) x raw series
  mu_scaling          f(mu^2 = 1 GeV^2) = exp(-2 eps ln m_t^2) f(mu = m_t), m_t = 173.3 / 175 GeV
  u_rule              u = max(|P - B|, a_P, a_B), exactly
  flags               the producer's graph-level criteria C and D1 pass for every graph at both events
  labels              T19 label exactly on the graphs with a T19 factor, T21 label exactly on those with T21; status
                      and dashboard status follow the labels
  independent_values  the stage-3 reviewer's own values (16 graphs x 2 events, every block, order and component) agree
                      with the released values within T = max(3 u, 3 e_mine, 1e-12 G), same overall sign; the worst
                      |diff|/T per graph and event reproduces the A3 v2 review's table (within 10% or 0.005; the
                      graph-events that differ at 4 decimals are listed)
  sign_control        the shipped records agree: the orientation control passes 32/32 on A3 v2; the graphs whose
                      withdrawn value had the wrong sign are the same 8 in the producer's control, the root cause, the
                      A3 v2 review and the release table
  hygiene             no private path, account label or e-mail in any package file (gzip files decompressed)
  readme              every graph name and every required statement appears in README.md
Negative controls (in memory; each must make its named check fail, and only for the stated reason):
  corrupt_one_value, flip_sign_of_one_A3_graph, alter_one_u, drop_one_label, wrong_mt_at_1TeV, alter_one_frozen_byte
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
VALUES = ("fixtures/producer/out4/release/batchA3v2-values.json.gz", "9ea157ecc2df983d1b03eb4253efb2faddf94782039a7cfa08c9848afbb2c814")
RECORDS = {"producer_A3v2": "94538dc2d9b45aa99c8d56d2418500addc918d85d25c3178db96953e76be3d94",
           "root_cause": "da993b983d3fb6c875409b046003110a41fb9fe3e7059faa52514b70c77be9e5",
           "sign_control": "0bf7012e184eb263a78505de8eca9544fd35c111d09de1329bfdece631cd8761",
           "erratum_F2": "4ac0af9c86d58cc50feb3653f00da7fd10b9057530353dbcb7971adda02f089f",
           "independent_review": "1c25624c02bb4e0569cf45270d755f039d86be9071a7942586e56e74721f051e"}
A3 = ["D2903", "D2907", "D2999", "D3005", "D3020", "D3040", "D3045", "D3059", "D3167", "D3171", "D3263", "D3269", "D3284",
      "D3304", "D3309", "D3323"]
FLIPPED_WITHDRAWN = ["D2999", "D3020", "D3040", "D3059", "D3263", "D3284", "D3304", "D3323"]
EVENTS = ("archived", "1TeV")
BLOCKS = [f"{mu}|{r}|{m}" for mu in ("mt", "1") for r in ("helicity", "helicity_ref_top") for m in ("raw", "exp")]
EG = 0.5772156649015329
LBL_T19 = "factor-level C check misses at ε² (1 of 64 components) at the archived event; graph-level C passes"
LBL_T21 = "route P misses P1/P2 thresholds at 1 TeV; u (via a_B) covers it; independent value agrees within T at 1 TeV"
REVIEWER = "Claude Opus 5.5 (independent account)"
DOC = {"release": 8, "release with label": 8}
README_STATEMENTS = [
    REVIEWER, LBL_T19, LBL_T21, "not a fresh context", "T1e", "factor-reuse key", "routes.py", "5e-15", "32/32", "SC-L",
    "SC-O", "orientation", "independence limits", "e_mine = 0", "post-comparison", "pre-registered", "frozen",
    "summary-archived-L.json", "no value pipeline reads it", "redaction", "u = max(|P − B|, a_P, a_B)", "175 GeV",
    "withdrawn", "erratum", "complete-with-label", "16 graphs",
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


def raw(rel):
    b = (HERE / rel).read_bytes()
    return gzip.decompress(b) if rel.endswith(".gz") else b


class Ctx:
    def __init__(self):
        self.table = json.loads(raw("fixtures/release-table.json"))
        self.prov = json.loads(raw("fixtures/provenance.json"))
        self.records = {k: json.loads(raw(f"fixtures/records/{k}.json")) for k in RECORDS}
        self.events = json.loads((REPO / EVENTS_FILE).read_text())
        self.values_bytes = raw(VALUES[0])
        self.vals = json.loads(self.values_bytes)["graphs"]
        self.indep = {ev: {g: json.loads(raw(f"fixtures/independent-values/{ev}/{g}.json")) for g in A3} for ev in EVENTS}
        self.frozen = {str(p.relative_to(HERE / "fixtures/producer-frozen"))[:-3]: gzip.decompress(p.read_bytes())
                       for p in sorted((HERE / "fixtures/producer-frozen").rglob("*.gz"))}
        self.rows = {r["graph"]: r for r in self.table["graphs"]}


def cser(block):
    return [complex(*x) for x in block["value"]]


def mul_exp(c, s):
    return [sum(c ** k / math.factorial(k) * s[n - k] for k in range(n + 1)) for n in range(len(s))]


def factors(g, vals):
    return {f.rstrip("+-") for f in vals[g]["factors_in_line_order"]}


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
    if sha(ctx.values_bytes) != VALUES[1] or ctx.prov["values_file"]["sha256_decompressed"] != VALUES[1]:
        bad.append("values file")
    rv = ctx.records["independent_review"]["record"]
    if rv["Q4_A3v2_values"]["provenance"]["values_file_sha256"] != VALUES[1] or ctx.records["producer_A3v2"]["record"]["values"]["sha256"] != VALUES[1]:
        bad.append("values citation")
    for k, h in RECORDS.items():
        if ctx.records[k]["source_record"]["sha256"] != h or ctx.prov["records_sha256"][k] != h:
            bad.append("record " + k)
    cited = {}
    for e in ctx.records["erratum_F2"]["record"]["changed_cited_files"]:
        cited.setdefault(e["file_local"], set()).add(e["cited_sha256"])
    shipped = {f["frozen_copy"][len("frozen/"):]: f for f in ctx.prov["F2_erratum"]["frozen_copies"] if f["shipped"]}
    if set(shipped) != set(frozen):
        bad.append("frozen set")
    for rel, b in sorted(frozen.items()):
        d, path = rel.split("/", 1)
        if not sha(b).startswith(d) or sha(b) not in cited.get(path, ()):
            bad.append(rel)
    for rel, h in ctx.prov["files_sha256"].items():
        if rel == "fixtures/provenance.json":
            continue
        if rel.startswith("fixtures/producer-frozen/"):
            b = frozen.get(rel[len("fixtures/producer-frozen/"):-3], b"")
        else:
            b = raw(rel)
        if sha(b) != h:
            bad.append(rel)
    out["pins"] = {"pass": not bad, "compared": len(PINS) + 2 + len(RECORDS) + 2 * len(frozen) + len(ctx.prov["files_sha256"]),
                   "measured": {"frozen_files": len(frozen), "listed_files": len(ctx.prov["files_sha256"]), "mismatches": bad}}
    return bad


def check_selection(ctx, out, vals=None, table=None):
    vals = ctx.vals if vals is None else vals
    table = ctx.table if table is None else table
    rows = table["graphs"]
    bad = []
    if sorted(vals) != A3 or sorted(r["graph"] for r in rows) != A3:
        bad.append(("graph set",))
    for g in vals:
        if not factors(g, vals) & {"T19", "T20", "T21", "T22"}:
            bad.append(("no T19-T22 factor", g))
    cnt = {}
    for r in rows:
        cnt[r["status"]] = cnt.get(r["status"], 0) + 1
    if cnt != DOC or table["counts"] != {"release": 8, "release with label": 8, "withhold": 0}:
        bad.append(("decisions", cnt))
    out["selection"] = {"pass": not bad, "compared": len(rows), "measured": {"graphs": len(rows), "decisions": cnt, "failures": bad}}
    return bad


def check_ids(ctx, out):
    rows = ctx.table["graphs"]
    ids = [r["stable_id"] for r in rows]
    bad = [r["graph"] for r in rows if r["cell"] != "gg-two_loop_born-0" or not re.fullmatch(r"[0-9a-f]{32}", r["stable_id"])]
    ok = not bad and len(set(ids)) == len(ids) == 16
    out["ids"] = {"pass": ok, "compared": len(rows), "measured": {"unique": len(set(ids)), "failures": bad}}


def check_structure(ctx, out):
    bad, n = [], 0
    for g, G in ctx.vals.items():
        if set(G["events"]) != set(EVENTS):
            bad.append((g, "events"))
            continue
        for ev, E in G["events"].items():
            if set(E["blocks"]) != set(BLOCKS):
                bad.append((g, ev, "blocks"))
                continue
            m = 0.0
            for bk, B in E["blocks"].items():
                for key in ("value", "u", "a_P", "a_B", "abs_P_minus_B"):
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
    for g, G in vals.items():
        for ev, E in G["events"].items():
            for mu in ("mt", "1"):
                for r in ("helicity", "helicity_ref_top"):
                    rw, ex = cser(E["blocks"][f"{mu}|{r}|raw"]), cser(E["blocks"][f"{mu}|{r}|exp"])
                    d = max(abs(x - y) for x, y in zip(mul_exp(2 * EG, rw), ex)) / E["max_abs_f"]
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
    for g, G in vals.items():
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
    for g, G in vals.items():
        for ev, E in G["events"].items():
            for bk, B in E["blocks"].items():
                for i in range(6):
                    n += 1
                    if B["u"][i] != max(B["abs_P_minus_B"][i], B["a_P"][i], B["a_B"][i]):
                        bad.append((g, ev, bk, i))
    out["u_rule"] = {"pass": not bad, "compared": n, "measured": {"failures": bad[:20]}}
    return bad


def check_flags(ctx, out):
    bad = [(g, ev) for g, G in ctx.vals.items() for ev, E in G["events"].items() if E["C"] is not True or E["D1"] is not True]
    out["flags"] = {"pass": not bad, "compared": 2 * len(ctx.vals), "measured": {"failures": bad}}


def check_labels(ctx, out, table=None):
    table = ctx.table if table is None else table
    bad = []
    for r in table["graphs"]:
        g = r["graph"]
        f = factors(g, ctx.vals)
        want = ([LBL_T19] if "T19" in f else []) + ([LBL_T21] if "T21" in f else [])
        if r["labels"] != want:
            bad.append((g, "labels"))
        if (r["status"] == "release with label") != bool(r["labels"]) or r["dashboard_status"] != ("complete-with-label" if r["labels"] else "complete"):
            bad.append((g, "status"))
        if len(r["reviewer_labels_verbatim"]) != len(want) or any(not x.startswith(("T19:" if "T19" in f else "T21:")) for x in r["reviewer_labels_verbatim"]):
            bad.append((g, "reviewer labels"))
    out["labels"] = {"pass": not bad, "compared": len(table["graphs"]),
                     "measured": {"with_label": sum(1 for r in table["graphs"] if r["labels"]), "failures": [list(map(str, x)) for x in bad]}}
    return bad


def check_independent_values(ctx, out, vals=None):
    vals = ctx.vals if vals is None else vals
    bad, n, worst, diffs = [], 0, 0.0, []
    for g in A3:
        row = ctx.rows[g]
        for ev in EVENTS:
            E, S = vals[g]["events"][ev], ctx.indep[ev][g]
            if S["graph"] != g or S["event"] != ev:
                bad.append((g, ev, "file"))
                continue
            mx, sgn = 0.0, None
            for bk in BLOCKS:
                B = E["blocks"][bk]
                G = max(math.hypot(*v) for v in B["value"])
                lead = next((i for i, v in enumerate(B["value"]) if math.hypot(*v) > 1e-6 * G), None)
                for i, o in enumerate(range(-4, 2)):
                    mine = S["blocks"][bk][str(o)]
                    T = max(3 * B["u"][i], 3 * S["e_mine"][bk][str(o)], 1e-12 * G)
                    for c in (0, 1):
                        n += 1
                        r = abs(mine[c] - B["value"][i][c]) / T
                        mx = max(mx, r)
                        if r > 1:
                            bad.append((g, ev, bk, o, c))
                if lead is not None:
                    z = complex(*S["blocks"][bk][str(lead - 4)]) / complex(*B["value"][lead])
                    s = 1 if z.real > 0 else -1
                    if sgn is None:
                        sgn = s
                    elif s != sgn:
                        bad.append((g, ev, bk, "sign mixed"))
            worst = max(worst, mx)
            if sgn != 1 or row["independent_check"]["sign_vs_independent"][ev] != 1:
                bad.append((g, ev, "sign", sgn))
            hh = row["independent_check"]["worst_ratio_to_T"][ev]
            if round(mx, 4) != hh:
                diffs.append([g, ev, round(mx, 4), hh])
            if abs(round(mx, 4) - hh) > max(0.005, 0.1 * hh):
                bad.append((g, ev, "worst ratio vs review", round(mx, 4), hh))
    keys = sorted({(x[0], x[1]) for x in bad})
    out["independent_values"] = {"pass": not bad, "compared": n,
                                 "measured": {"graph_events": 2 * len(A3), "entries": n, "max_diff_over_T": float("%.4g" % worst),
                                              "worst_ratio_differing_from_the_review_at_4_decimals": diffs,
                                              "failing_graph_events": [list(k) for k in keys], "failing_entries": len(bad)}}
    return keys


def check_sign_control(ctx, out):
    pr = ctx.records["producer_A3v2"]["record"]["sign_control"]["results"]
    rc = ctx.records["root_cause"]["record"]["sign_control"]["summary"]
    rv = ctx.records["independent_review"]["record"]
    bad = []
    for k in ("SC-L_vs_new_A3", "SC-O_vs_new_A3"):
        if pr[k] != {"n_pass": 32, "n_fail": 0, "failing_graphs": []} or len(rc[k]["pass"]) != 32 or rc[k]["fail"]:
            bad.append(k)
    sets = {"producer SC-L vs withdrawn": sorted(pr["SC-L_vs_withdrawn_A3"]["failing_graphs"]),
            "review T1b": sorted(rv["Q1_root_cause"]["T1b_flipped_set"]["mine"]),
            "review Q4": sorted(rv["Q4_A3v2_values"]["summary"]["v2_eq_minus_withdrawn"]),
            "release table": sorted(r["graph"] for r in ctx.table["graphs"] if r["withdrawn_value_relation"] == -1)}
    for k, v in sets.items():
        if v != FLIPPED_WITHDRAWN:
            bad.append(k)
    if float(rv["Q4_A3v2_values"]["summary"]["v2_vs_withdrawn_max_rel"]) > 5.1e-15:
        bad.append("v2 vs withdrawn")
    out["sign_control"] = {"pass": not bad, "compared": 64 + 4 * 8,
                           "measured": {"SC_L_and_SC_O_on_A3v2": "32/32 each", "withdrawn_sign_wrong": FLIPPED_WITHDRAWN, "failures": bad}}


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
    miss = [n for n in A3 if n not in t]
    missn = [x for x in README_STATEMENTS if x not in t]
    out["readme"] = {"pass": not miss and not missn, "compared": len(A3) + len(README_STATEMENTS),
                     "measured": {"names_missing": miss, "statements_missing": missn}}


# ============================================================================================ negative controls
def controls(ctx):
    out = {}
    # 1 corrupt one value
    vals = copy.deepcopy(ctx.vals)
    tgt = ("D3304", "archived", "mt|helicity|raw", 4)
    vals[tgt[0]]["events"][tgt[1]]["blocks"][tgt[2]]["value"][tgt[3]][0] *= 1 + 1e-6
    be, bm = check_exp_raw(ctx, {}, vals), check_mu_scaling(ctx, {}, vals)
    out["corrupt_one_value"] = {"target": list(tgt), "check_that_must_fail": "exp_raw and mu_scaling, on that graph and configuration only",
                                "exp_raw_failures": be, "mu_scaling_failures": bm,
                                "failed_for_stated_reason": be == [("D3304", "archived", "mt|helicity")] and bm == [("D3304", "archived", "helicity", "raw")]}
    # 2 flip the overall sign of one A3 graph (every value, both events)
    vals = copy.deepcopy(ctx.vals)
    g = "D3040"
    for E in vals[g]["events"].values():
        for B in E["blocks"].values():
            B["value"] = [[-x, -y] for x, y in B["value"]]
    bs = check_independent_values(ctx, {}, vals)
    be, bm, bu = check_exp_raw(ctx, {}, vals), check_mu_scaling(ctx, {}, vals), check_u_rule(ctx, {}, vals)
    out["flip_sign_of_one_A3_graph"] = {
        "target": g, "change": "every value of the graph times -1 (both events, all blocks), u unchanged (the withdrawn defect, re-introduced)",
        "check_that_must_fail": "independent_values, for that graph at both events only (exp_raw, mu_scaling and u_rule cannot see a sign)",
        "independent_values_failures": [list(x) for x in bs],
        "failed_for_stated_reason": bs == [(g, "1TeV"), (g, "archived")] and not be and not bm and not bu}
    # 3 alter one u
    vals = copy.deepcopy(ctx.vals)
    tgt = ("D3171", "1TeV", "1|helicity_ref_top|exp", 5)
    vals[tgt[0]]["events"][tgt[1]]["blocks"][tgt[2]]["u"][tgt[3]] *= 0.5
    bu = check_u_rule(ctx, {}, vals)
    out["alter_one_u"] = {"target": list(tgt), "change": "u x 0.5", "check_that_must_fail": "u_rule, on that value only",
                          "failures": bu, "failed_for_stated_reason": bu == [tgt]}
    # 4 drop one label (T21 on D3269)
    tab = copy.deepcopy(ctx.table)
    r = next(x for x in tab["graphs"] if x["graph"] == "D3269")
    r["labels"] = []
    bl = check_labels(ctx, {}, tab)
    out["drop_one_label"] = {"target": ["D3269", LBL_T21], "check_that_must_fail": "labels, for that graph only",
                             "failures": [list(map(str, x)) for x in bl],
                             "failed_for_stated_reason": len(bl) >= 1 and all(x[0] == "D3269" for x in bl)}
    # 5 m_t = 173.3 at 1 TeV
    o = {}
    bm = check_mu_scaling(ctx, o, mt_override={"1TeV": 173.3})
    n1 = 4 * len(ctx.vals)
    out["wrong_mt_at_1TeV"] = {"change": "m_t = 173.3 GeV at the 1 TeV point", "check_that_must_fail": "mu_scaling at every 1 TeV row",
                               "failures": len(bm), "rows_at_1TeV": n1, "worst": o["mu_scaling"]["measured"]["max_rel_graph_max"],
                               "failed_for_stated_reason": len(bm) == n1 and all(x[1] == "1TeV" for x in bm)}
    # 6 one byte of a frozen copy changed
    fr = dict(ctx.frozen)
    rel = next(k for k in sorted(fr) if k.endswith("srcA/ra3_run.py"))
    fr[rel] = fr[rel][:-1] + bytes([fr[rel][-1] ^ 1])
    bp = check_pins(ctx, {}, fr)
    out["alter_one_frozen_byte"] = {"target": rel, "check_that_must_fail": "pins, for that file only", "failures": bp,
                                    "failed_for_stated_reason": bp == [rel, "fixtures/producer-frozen/" + rel + ".gz"]}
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
    check_flags(ctx, out)
    check_labels(ctx, out)
    check_independent_values(ctx, out)
    check_sign_control(ctx, out)
    check_hygiene(ctx, out)
    check_readme(ctx, out)
    ctl = controls(ctx)
    return {"schema": "gg-nl0-one-loop-products-stage3-batchA3v2/results/1",
            "package": "GG-NL0 one-loop products, stage 3, batch A3 v2 (16 graphs)",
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
