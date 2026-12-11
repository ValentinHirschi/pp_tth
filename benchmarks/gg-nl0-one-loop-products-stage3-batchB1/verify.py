#!/usr/bin/env python3
"""Standard-library verifier of GG-NL0 one-loop products, stage 3, batch B1 (38 graphs) of g g -> t tbar H at two loops
(n_l^0): every graph has an a3 = 0 collinear [gtg] triangle (T09-T12). Central route B-sub; independent reviewer values
at every order; graph order eps^1 at 1 TeV withheld for 5 graphs.

Run from a checkout or a clean `git archive` of the repository (no network, no private path, no third-party module):
    python3 -B -I verify.py            # all checks and negative controls; compares with results.json; exit code 0 = pass
    python3 -B -I verify.py --write    # regenerate results.json (release steward only)

Checks:
  manifest            sha256 of every package file against MANIFEST.sha256; no unlisted or missing file
  pins                the public events file; every byte-exact producer file has the sha256 the producer's record cites;
                      every byte-exact review file the review record hashes has that sha256; every file listed in
                      fixtures/provenance.json has its sha256; the record extracts name the pinned record sha256
  selection           the 38 graphs: the producer's record, its pre-declaration, the review's release table, the release
                      values and the release table agree; counts 33 release with label + 5 partial
  ids                 one stable id per graph (32 hex), unique, equal to the producer's graph id; cell gg n_l^0
  structure           every graph and event: 8 blocks x 6 orders, finite; G and max|f_G| recomputed
  central_route       every released value equals the producer's B-sub value (byte-exact file), withheld entries aside
  a_B_rule            a_B = |B - subN45| + |B - sublam03| recomputed from the shipped variant files, exactly; equal to the
                      producer's cmp/B1.json a_B to 1e-15 relative
  u_rule              u = a_B at graph orders eps^-4..eps^0; u = max(a_B, floor x G) at eps^1 with the review's floor
  floor               the review's u_eps1_floor_over_G recomputed from the reviewer's values and B-sub (1e-12 relative)
  withheld            value and u are null exactly at graph order eps^1, 1 TeV, all 8 blocks, of the 5 partial graphs
  exp_raw             exp series = exp(2 gamma_E eps) x raw series (released orders)
  mu_scaling          f(mu^2 = 1 GeV^2) = exp(-2 eps ln m_t^2) f(mu = m_t), m_t = 173.3 / 175 GeV (released orders)
  review_rows         the reviewer's value files reproduce the 'mine' column of the review's hashed comparison files,
                      and their 'Bsub' column is the B-sub value
  prereg_rule         the review's pre-registered rule (T = max(3 a_B, 3 e_mine, 1e-12 G), per component) recomputed:
                      71/76 graph-events pass; the 5 failures are the partial graphs at 1 TeV, at graph order eps^1, with
                      exactly the failing entries and d/T the review lists
  independent_values  the released values against the reviewer's values with the released u (T = max(3 u, 3 e_mine,
                      1e-12 G)): every released entry passes; sign +1 at the leading order of every block
  library             library L vs B-sub and vs the reviewer at graph orders eps^-4..eps^-2
  control_C           route P (the pre-registered central route) is invalid for all 38: |P - reviewer| >= 1e-4 G at
                      some order in every graph-event; B-sub vs reviewer <= 1e-6 G at eps^-4..eps^-1
  sign_control        the pre-declared sign control (against route P) fails 76/76 in the producer's file and record; the
                      post-data diagnostic against B-sub passes (SC-O 0); the review's sign statement
  library_finding     oneloopmaster: every request whose on-shell invariant is 1 + O(1e-16) instead of exactly 1 returns
                      no eps^-2 pole; the same requests snapped to exactly 1 return it and agree with the reviewer's
                      scalar C0 to <= 1e-15
  labels              the two labels on all 38, the withholding label exactly on the 5 partial graphs; statuses
  hygiene             no private path, account label or e-mail in any package file (gzip files decompressed)
  readme              every graph name and every required statement appears in README.md
Negative controls (in memory; each must make its named check fail, and only for the stated reason):
  corrupt_one_value, flip_sign_of_one_graph, ship_one_withheld_entry, drop_floor_on_one_graph, wrong_mt_at_1TeV,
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
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
EVENTS_FILE = "benchmarks/gg-nl0-one-loop-products-stage2/fixtures/events.json"
PINS = {EVENTS_FILE: "59512d210b1d032ae0ef36d19ef51e146fb3b06b1459abbe1fd73706565a6200"}
RECORDS = {"producer_B1": "107ec8d8edac9d31c6ae9683ae1676032316ac2d7ba58c2af91c9534d7a26603",
           "independent_review": "f531314343168be6805849d39e43aebfe0dbe3cbc5dfc30f44fe7b61e4f94da9"}
B1 = ["D1335", "D1347", "D1375", "D1382", "D1406", "D1407", "D2838", "D2848", "D2871", "D2879", "D2949", "D2953", "D2967",
      "D2969", "D2973", "D2987", "D3004", "D3021", "D3026", "D3044", "D3060", "D3065", "D3102", "D3112", "D3135", "D3143",
      "D3213", "D3217", "D3231", "D3233", "D3237", "D3251", "D3268", "D3285", "D3290", "D3308", "D3324", "D3329"]
PARTIAL = ["D2838", "D2949", "D2953", "D2967", "D2973"]
EVENTS = ("archived", "1TeV")
ORDERS = [-4, -3, -2, -1, 0, 1]
BLOCKS = [f"{mu}|{r}|{m}" for mu in ("mt", "1") for r in ("helicity", "helicity_ref_top") for m in ("raw", "exp")]
EG = 0.5772156649015329
LBL_ROUTE = ("single producer route (B-sub) at graph orders ε⁻¹..ε¹; library L agrees at graph orders ε⁻⁴..ε⁻²; "
             "independent reviewer value at every order")
LBL_FLOOR = ("ε¹ uncertainty floor: at graph order ε¹, u = max(a_B, |B-sub − reviewer value|), applied mechanically "
             "from the review's per-graph u_eps1_floor_over_G")
LBL_PART = "ε¹ at 1 TeV withheld: route disagreement"
REVIEWER = "Claude Opus 5.5 (independent account)"
PROD = "fixtures/producer/out5/"
README_STATEMENTS = [
    REVIEWER, "not a fresh context", LBL_ROUTE, LBL_FLOOR, LBL_PART, "38 graphs", "33", "partial", "D2973",
    "route P", "a3 = 0", "control C", "38/38", "pre-registered", "post-data", "B-sub", "a_B", "u_eps1_floor_over_G",
    "mechanically", "the only change", "oneloopmaster", "1.0000000000000002", "exactly 1", "+1", "Addendum 1", "Addendum 2",
    "Addendum 3", "post-comparison", "redaction", "175 GeV", "complete-with-label", "partial-with-label", "library L",
    "withheld", "71/76", "sign control",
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
        self.table = json.loads(raw("fixtures/release-table.json"))
        self.rel = json.loads(raw("fixtures/release-values.json"))
        self.vals = self.rel["graphs"]
        self.prov = json.loads(raw("fixtures/provenance.json"))
        self.records = {k: json.loads(raw(f"fixtures/records/{k}.json")) for k in RECORDS}
        self.events = json.loads((REPO / EVENTS_FILE).read_text())
        self.pfiles = {f: raw(v["file"]) for f, v in self.prov["producer_files_shipped_byte_exact"].items()}
        self.rfiles = {f: raw(p) for f, p in self.prov["review_files_shipped"].items()}
        J = lambda f: json.loads(self.pfiles[f])
        self.B = {ev: {v: J(f"out5/graphs/B-{ev}-{v}.json")["graphs"] for v in ("sub", "sublam03", "subN45")} for ev in EVENTS}
        self.L = {ev: J(f"out5/graphs/L-{ev}.json")["graphs"] for ev in EVENTS}
        self.cmp = J("out5/cmp/B1.json")["events"]
        self.indep = {ev: {g: json.loads(raw(f"fixtures/independent-values/{ev}/{g}.json")) for g in B1} for ev in EVENTS}
        self.rows = {}
        for f in ("evidence/cmp-b1-o3.json", "evidence/cmp-b1-o3-s2.json"):
            self.rows.update(json.loads(self.rfiles[f])["per_graph"])
        self.trows = {r["graph"]: r for r in self.table["graphs"]}
        self.review = self.records["independent_review"]["record"]["body"]
        self.rt = {r["graph"]: r for r in self.review["release_table"]}


def arr(d, blk):
    mu, r, m = blk.split("|")
    return [complex(*x) for x in d[f"{mu}|{r}"][m]]


def cval(v):
    return None if v is None else complex(*v)


def mul_exp(c, s):
    return [sum(c ** k / math.factorial(k) * s[n - k] for k in range(n + 1)) for n in range(len(s))]


def released_len(E):
    return 5 if E["eps1_withheld"] else 6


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
    bad = [k for k, h in PINS.items() if sha((REPO / k).read_bytes()) != h]
    for k, h in RECORDS.items():
        if ctx.records[k]["source_record"]["sha256"] != h or ctx.prov["records_sha256"][k] != h:
            bad.append("record " + k)
    cited = ctx.records["producer_B1"]["record"]["files_sha256"]
    for f, b in sorted(pfiles.items()):
        if sha(b) != cited.get("<private directory>/" + f) or sha(b) != ctx.prov["producer_files_shipped_byte_exact"][f]["sha256"]:
            bad.append(f)
    ev = ctx.review["evidence_sha256"]
    nrev = 0
    for f, b in sorted(ctx.rfiles.items()):
        if f in ev:
            nrev += 1
            if sha(b) != ev[f]:
                bad.append(f)
    by_file = {v["file"]: k for k, v in ctx.prov["producer_files_shipped_byte_exact"].items()}
    for rel, h in ctx.prov["files_sha256"].items():
        if rel == "fixtures/provenance.json":
            continue
        b = pfiles[by_file[rel]] if rel in by_file else raw(rel)
        if sha(b) != h:
            bad.append(rel)
    out["pins"] = {"pass": not bad, "compared": len(PINS) + 2 * len(RECORDS) + len(pfiles) + nrev + len(ctx.prov["files_sha256"]),
                   "measured": {"producer_files_byte_exact": len(pfiles), "review_files_with_cited_sha256": nrev,
                                "listed_files": len(ctx.prov["files_sha256"]), "mismatches": bad}}
    return bad


def check_selection(ctx, out):
    rec = ctx.records["producer_B1"]["record"]
    pB = json.loads(ctx.pfiles["out5/protocol-B.json"])
    sets = {"producer record": sorted(rec["graphs"]["B1"]), "pre-declaration": sorted(pB["B1"]["graphs"]),
            "review release table": sorted(ctx.rt), "release values": sorted(ctx.vals),
            "release table": sorted(ctx.trows), "B-sub file": sorted(ctx.B["archived"]["sub"])}
    bad = [k for k, v in sets.items() if v != B1]
    cnt = {}
    for r in ctx.table["graphs"]:
        cnt[r["status"]] = cnt.get(r["status"], 0) + 1
    if cnt != {"release with label": 33, "release with label (partial)": 5}:
        bad.append(("counts", cnt))
    part = sorted(g for g, r in ctx.rt.items() if "partial" in r["decision"])
    if part != PARTIAL or sorted(g for g, r in ctx.trows.items() if r["status"].endswith("(partial)")) != PARTIAL:
        bad.append("partial set")
    rc = ctx.review["release_counts"]
    if (rc["release_with_label"], rc["release_with_label_partial_eps1_withheld"], rc["withhold"], rc["graph_events_pass"]) != (33, 5, 0, 71):
        bad.append("review counts")
    out["selection"] = {"pass": not bad, "compared": 6 * 38, "measured": {"graphs": len(B1), "statuses": cnt, "failures": bad}}


def check_ids(ctx, out):
    bad = []
    for g in B1:
        r, sid = ctx.trows[g], ctx.trows[g]["stable_id"]
        if r["cell"] != "gg-two_loop_born-0" or not re.fullmatch(r"[0-9a-f]{32}", sid) or sid != ctx.vals[g]["stable_id"]:
            bad.append(g)
        if any(ctx.B[ev][v][g]["id"] != sid for ev in EVENTS for v in ("sub", "sublam03", "subN45")):
            bad.append((g, "producer id"))
    ids = [r["stable_id"] for r in ctx.table["graphs"]]
    out["ids"] = {"pass": not bad and len(set(ids)) == 38, "compared": 38 * 7, "measured": {"unique": len(set(ids)), "failures": bad}}


def check_structure(ctx, out):
    bad, n = [], 0
    for g in B1:
        if set(ctx.vals[g]["events"]) != set(EVENTS):
            bad.append((g, "events"))
            continue
        for ev, E in ctx.vals[g]["events"].items():
            if set(E["blocks"]) != set(BLOCKS):
                bad.append((g, ev, "blocks"))
                continue
            mx = 0.0
            for bk, Bk in E["blocks"].items():
                if any(len(Bk[k]) != 6 for k in ("value", "u", "a_B")):
                    bad.append((g, ev, bk, "length"))
                    continue
                vs = [v for v in Bk["value"] if v is not None]
                n += len(vs)
                if not all(math.isfinite(x) for v in vs for x in v) or not all(math.isfinite(x) for x in Bk["a_B"]):
                    bad.append((g, ev, bk, "finite"))
                G = max(abs(c) for c in arr(ctx.B[ev]["sub"][g], bk))
                if Bk["G"] != G:
                    bad.append((g, ev, bk, "G"))
                mx = max(mx, G)
            if E["max_abs_f"] != mx:
                bad.append((g, ev, "max_abs_f"))
    out["structure"] = {"pass": not bad, "compared": n, "measured": {"released_complex_values": n, "failures": bad[:20]}}


def check_central_route(ctx, out, vals=None):
    vals = ctx.vals if vals is None else vals
    bad, n = [], 0
    for g in B1:
        for ev in EVENTS:
            for bk in BLOCKS:
                b = arr(ctx.B[ev]["sub"][g], bk)
                for i, v in enumerate(vals[g]["events"][ev]["blocks"][bk]["value"]):
                    if v is None:
                        continue
                    n += 1
                    if complex(*v) != b[i]:
                        bad.append((g, ev, bk, ORDERS[i]))
    out["central_route"] = {"pass": not bad, "compared": n, "measured": {"failures": bad[:20], "n_failures": len(bad)}}
    return bad


def check_a_B_rule(ctx, out):
    bad, n, worst = [], 0, 0.0
    for g in B1:
        for ev in EVENTS:
            for bk in BLOCKS:
                b, l3, n45 = (arr(ctx.B[ev][v][g], bk) for v in ("sub", "sublam03", "subN45"))
                aB = [abs(x - y) + abs(x - z) for x, y, z in zip(b, n45, l3)]
                rel = ctx.vals[g]["events"][ev]["blocks"][bk]["a_B"]
                dd = ctx.cmp[ev]["graphs"][g]["blocks"][bk]["a_B"]
                for i in range(6):
                    n += 1
                    w = abs(aB[i] - dd[i]) / max(abs(dd[i]), 1e-300)
                    worst = max(worst, w)
                    if rel[i] != aB[i] or w > 1e-15:
                        bad.append((g, ev, bk, ORDERS[i]))
    out["a_B_rule"] = {"pass": not bad, "compared": n,
                       "measured": {"max_rel_vs_producer_cmp_a_B": float("%.3g" % worst), "failures": bad[:20]}}


def check_u_rule(ctx, out, vals=None):
    vals = ctx.vals if vals is None else vals
    bad, n, bind = [], 0, 0
    for g in B1:
        fl_rev = ctx.rt[g]["u_eps1_floor_over_G"]
        for ev in EVENTS:
            E = vals[g]["events"][ev]
            fl = E["eps1_floor_over_G"]
            if fl != fl_rev[ev] or ctx.trows[g]["u_eps1_floor_over_G"][ev] != fl_rev[ev]:
                bad.append((g, ev, "floor value"))
            for bk in BLOCKS:
                Bk = E["blocks"][bk]
                for i in range(released_len(E)):
                    n += 1
                    want = Bk["a_B"][i] if i < 5 else max(Bk["a_B"][5], fl * Bk["G"])
                    if i == 5 and fl * Bk["G"] > Bk["a_B"][5]:
                        bind += 1
                    if Bk["u"][i] != want:
                        bad.append((g, ev, bk, ORDERS[i]))
    out["u_rule"] = {"pass": not bad, "compared": n,
                     "measured": {"eps1_entries_where_floor_raises_u": bind, "failures": bad[:20], "n_failures": len(bad)}}
    return bad


def check_floor(ctx, out, indep=None):
    indep = ctx.indep if indep is None else indep
    bad, worst = [], 0.0
    for g in B1:
        for ev in EVENTS:
            f = 0.0
            for bk in BLOCKS:
                b = arr(ctx.B[ev]["sub"][g], bk)
                G = max(abs(x) for x in b)
                m = complex(*indep[ev][g]["blocks"][bk]["1"])
                f = max(f, abs(m.real - b[5].real) / G, abs(m.imag - b[5].imag) / G)
            want = ctx.rt[g]["u_eps1_floor_over_G"][ev]
            w = abs(f - want) / want
            worst = max(worst, w)
            if w > 1e-12:
                bad.append((g, ev))
    out["floor"] = {"pass": not bad, "compared": 76, "measured": {"max_rel_vs_review": float("%.3g" % worst), "failures": bad}}
    return bad


def check_withheld(ctx, out, vals=None):
    vals = ctx.vals if vals is None else vals
    bad, nnull = [], 0
    for g in B1:
        for ev in EVENTS:
            E = vals[g]["events"][ev]
            want = g in PARTIAL and ev == "1TeV"
            if E["eps1_withheld"] != want:
                bad.append((g, ev, "flag"))
            for bk in BLOCKS:
                Bk = E["blocks"][bk]
                for i in range(6):
                    isnull = Bk["value"][i] is None, Bk["u"][i] is None
                    nnull += isnull[0]
                    if isnull != ((want and i == 5),) * 2:
                        bad.append((g, ev, bk, ORDERS[i]))
    out["withheld"] = {"pass": not bad and nnull == 40, "compared": 76 * 48,
                       "measured": {"withheld_entries": nnull, "expected": "5 graphs x 1 TeV x 8 blocks x eps^1 = 40",
                                    "failures": bad[:20]}}
    return bad


def check_exp_raw(ctx, out, vals=None):
    vals = ctx.vals if vals is None else vals
    bad, worst, n = [], 0.0, 0
    for g in B1:
        for ev, E in vals[g]["events"].items():
            k = released_len(E)
            for mu in ("mt", "1"):
                for r in ("helicity", "helicity_ref_top"):
                    rw = [cval(v) for v in E["blocks"][f"{mu}|{r}|raw"]["value"][:k]]
                    ex = [cval(v) for v in E["blocks"][f"{mu}|{r}|exp"]["value"][:k]]
                    d = max(abs(x - y) for x, y in zip(mul_exp(2 * EG, rw), ex)) / E["max_abs_f"]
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
    for g in B1:
        for ev, E in vals[g]["events"].items():
            k = released_len(E)
            c = -2 * math.log(mt[ev] ** 2)
            for r in ("helicity", "helicity_ref_top"):
                for m in ("raw", "exp"):
                    a = [cval(v) for v in E["blocks"][f"mt|{r}|{m}"]["value"][:k]]
                    one = [cval(v) for v in E["blocks"][f"1|{r}|{m}"]["value"][:k]]
                    d = max(abs(x - y) for x, y in zip(mul_exp(c, a), one)) / E["max_abs_f"]
                    n += k
                    worst = max(worst, d)
                    if d > 1e-12:
                        bad.append((g, ev, r, m))
    out["mu_scaling"] = {"pass": not bad, "compared": n, "measured": {"m_t_GeV": mt, "max_rel_graph_max": float("%.3g" % worst),
                                                                     "failures": len(bad)}}
    return bad


def check_review_rows(ctx, out, indep=None):
    indep = ctx.indep if indep is None else indep
    bad, n = [], 0
    for g in B1:
        for ev in EVENTS:
            R = ctx.rows.get(f"{g}|{ev}")
            S = indep[ev][g]
            if R is None or S["graph"] != g or S["event"] != ev or len(R["rows"]) != 96:
                bad.append((g, ev, "missing"))
                continue
            for r in R["rows"]:
                c = 0 if r["comp"] == "Re" else 1
                b = arr(ctx.B[ev]["sub"][g], r["block"])[ORDERS.index(r["order"])]
                n += 1
                if S["blocks"][r["block"]][str(r["order"])][c] != r["mine"] or (b.real, b.imag)[c] != r["Bsub"]:
                    bad.append((g, ev))
                    break
    out["review_rows"] = {"pass": not bad, "compared": n, "measured": {"graph_events": 76, "failures": bad}}
    return bad


def compare(ctx, g, ev, vals, use_u, indep=None):
    """per-component comparison; returns (failing entries [(block, order, comp, d/T)], max d/T, signs)"""
    indep = ctx.indep if indep is None else indep
    S = indep[ev][g]
    fails, mx, signs = [], 0.0, set()
    for bk in BLOCKS:
        Bk = vals[g]["events"][ev]["blocks"][bk]
        aB = ctx.cmp[ev]["graphs"][g]["blocks"][bk]["a_B"]
        G = Bk["G"]
        for i, o in enumerate(ORDERS):
            if Bk["value"][i] is None:
                continue
            mine = S["blocks"][bk][str(o)]
            T = max(3 * (Bk["u"][i] if use_u else aB[i]), 3 * S["e_mine"][bk][str(o)], 1e-12 * G)
            for c in (0, 1):
                r = abs(mine[c] - Bk["value"][i][c]) / T
                mx = max(mx, r)
                if r > 1:
                    fails.append((bk, o, ("Re", "Im")[c], r))
        lead = next(i for i, v in enumerate(Bk["value"]) if v is not None and math.hypot(*v) > 1e-9 * G)
        z = complex(*S["blocks"][bk][str(ORDERS[lead])]) / complex(*Bk["value"][lead])
        signs.add(1 if z.real > 0 else -1)
    return fails, mx, signs


def check_prereg_rule(ctx, out):
    # the review's rule, on the unwithheld B-sub values (from the byte-exact file) with u_DD = a_B (producer's cmp/B1.json)
    full = {g: {"events": {ev: {"blocks": {bk: {"value": [[c.real, c.imag] for c in arr(ctx.B[ev]["sub"][g], bk)],
                                                "G": ctx.vals[g]["events"][ev]["blocks"][bk]["G"]} for bk in BLOCKS}} for ev in EVENTS}} for g in B1}
    bad, failing, n = [], [], 0
    for g in B1:
        for ev in EVENTS:
            f, mx, _ = compare(ctx, g, ev, full, use_u=False)
            n += 96
            R = ctx.rows[f"{g}|{ev}"]
            if bool(f) == R["pass_"] or abs(mx - R["max_d_over_T"]) > 1e-9 * R["max_d_over_T"]:
                bad.append((g, ev, "vs review comparison"))
            if f:
                failing.append([g, ev])
                want = {(e["block"], e["order"], e["comp"]): e["d_over_T"] for e in ctx.rt[g].get("failing_entries", [])}
                got = {(b, o, c): r for b, o, c, r in f}
                if ev != "1TeV" or set(got) != set(want) or any(abs(got[k] - want[k]) > 1e-9 * want[k] for k in got) \
                        or any(o != 1 for _, o, _ in got):
                    bad.append((g, ev, "failing entries differ from the review's"))
    if failing != [[g, "1TeV"] for g in PARTIAL]:
        bad.append(("failing graph-events", failing))
    out["prereg_rule"] = {"pass": not bad, "compared": n,
                          "measured": {"graph_events_pass": 76 - len(failing), "graph_events": 76, "failing": failing, "failures": bad}}


def check_independent_values(ctx, out, vals=None):
    vals = ctx.vals if vals is None else vals
    bad, n, worst = [], 0, 0.0
    for g in B1:
        for ev in EVENTS:
            f, mx, signs = compare(ctx, g, ev, vals, use_u=True)
            n += sum(2 for bk in BLOCKS for v in vals[g]["events"][ev]["blocks"][bk]["value"] if v is not None)
            worst = max(worst, mx)
            if f or signs != {1}:
                bad.append((g, ev))
    out["independent_values"] = {"pass": not bad, "compared": n,
                                 "measured": {"graph_events": 76, "released_components": n, "max_diff_over_T": float("%.4g" % worst),
                                              "sign": "+1 at the leading order of every block" if not bad else "see failures",
                                              "failing_graph_events": [list(x) for x in bad]}}
    return bad


def check_library(ctx, out):
    wLB, wLM, wLB_m1, n, bad = 0.0, 0.0, 0.0, 0, []
    for g in B1:
        for ev in EVENTS:
            for bk in BLOCKS:
                b, l = arr(ctx.B[ev]["sub"][g], bk), arr(ctx.L[ev][g], bk)
                G = max(abs(x) for x in b)
                for i in range(3):
                    m = complex(*ctx.indep[ev][g]["blocks"][bk][str(ORDERS[i])])
                    n += 1
                    x, y = abs(l[i] - b[i]) / G, abs(l[i] - m) / G
                    wLB, wLM = max(wLB, x), max(wLM, y)
                    if x > 1e-7 or y > 1e-11:
                        bad.append((g, ev, bk, ORDERS[i]))
                wLB_m1 = max(wLB_m1, abs(l[3] - b[3]) / G)
    out["library"] = {"pass": not bad, "compared": 2 * n,
                      "measured": {"graph_orders": "eps^-4..eps^-2", "max_abs_L_minus_Bsub_over_G": float("%.3g" % wLB),
                                   "max_abs_L_minus_reviewer_over_G": float("%.3g" % wLM),
                                   "tolerances": "1e-7 G (vs B-sub), 1e-11 G (vs reviewer)",
                                   "eps^-1_for_information": {"max_abs_L_minus_Bsub_over_G": float("%.3g" % wLB_m1),
                                                              "why": "library factors stop at eps^0; graph order eps^-1 needs the partner at eps^+1"},
                                   "failures": bad[:20]}}


def check_control_C(ctx, out):
    bad, minP, maxB, n = [], 1e300, 0.0, 0
    for g in B1:
        for ev in EVENTS:
            if ctx.cmp[ev]["graphs"][g]["C"] is not False:
                bad.append((g, ev, "producer C flag"))
            mP = 0.0
            for bk in BLOCKS:
                P = [complex(*v) for v in ctx.cmp[ev]["graphs"][g]["blocks"][bk]["value"]]
                b = arr(ctx.B[ev]["sub"][g], bk)
                G = max(abs(x) for x in b)
                for i, o in enumerate(ORDERS):
                    m = complex(*ctx.indep[ev][g]["blocks"][bk][str(o)])
                    n += 1
                    mP = max(mP, abs(P[i] - m) / G)
                    if i <= 3:
                        maxB = max(maxB, abs(b[i] - m) / G)
            minP = min(minP, mP)
            if mP < 1e-4:
                bad.append((g, ev, "route P not far from the reviewer"))
    if maxB > 1e-6:
        bad.append(("B-sub vs reviewer at eps^-4..eps^-1", maxB))
    out["control_C"] = {"pass": not bad, "compared": n,
                        "measured": {"min_over_graph_events_of_max_abs_P_minus_reviewer_over_G": float("%.3g" % minP),
                                     "max_abs_Bsub_minus_reviewer_over_G_eps^-4..eps^-1": float("%.3g" % maxB),
                                     "producer_C_false": 76 - sum(1 for x in bad if x[-1] == "producer C flag"), "failures": bad}}


def check_sign_control(ctx, out):
    rec = ctx.records["producer_B1"]["record"]["sign_control"]
    sc = json.loads(ctx.pfiles["out5/cmp/sign-control-B1.json"])["events"]
    bad = []
    nf = {k: sum(1 for ev in EVENTS for g in B1 if sc[ev][g][k]["pass"] is False) for k in ("SC-L_vs_B1", "SC-O_vs_B1")}
    if nf != {"SC-L_vs_B1": 76, "SC-O_vs_B1": 76}:
        bad.append(("pre-declared control file", nf))
    pre = rec["as_pre_declared_vs_central_P"]
    if not (pre["SC-O"].startswith("fails 76/76") and pre["SC-L"].startswith("fails 76/76")):
        bad.append("record pre-declared")
    post = rec["vs_route_B_sub_post_data_diagnostic"]
    if post["SC-O_max_rel"] != 0.0 or "post-data diagnostic" not in post["label"]:
        bad.append("record post-data")
    f8 = next(f for f in ctx.review["FAILURES_AND_FINDINGS_FIRST"] if f["id"] == "F8")
    if "[1.0]" not in f8["detail"] or "all 8 blocks of all 38 graphs" not in f8["detail"] or "stays failed" not in f8["detail"]:
        bad.append("review F8")
    out["sign_control"] = {"pass": not bad, "compared": 152 + 3,
                           "measured": {"pre_declared_vs_route_P_fails": nf, "post_data_vs_Bsub_SC_O_max_rel": post["SC-O_max_rel"],
                                        "post_data_vs_Bsub_SC_L": post["SC-L_max_rel"], "failures": bad}}


def check_library_finding(ctx, out):
    J = lambda f: json.loads(ctx.rfiles["evidence/" + f])
    rq, rs, sq, ss, sc = J("olm-req-coll0.json"), J("olm-res-coll0.json"), J("olm-req-coll0-snapped.json"), J("olm-res-coll0-snapped.json"), J("scal-coll0-cmp-snapped.json")
    bad, perturbed, exact = [], 0, 0
    if not (len(rq) == len(rs) == len(sq) == len(ss) == len(sc) == 8):
        bad.append("lengths")
    for q, r, q2, r2, c in zip(rq, rs, sq, ss, sc):
        if q2["tag"] != q["tag"] + "|snapped" or q["args"][3:] != q2["args"][3:]:
            bad.append((q["tag"], "pairing"))
            continue
        inv, inv2 = q["args"][:3], q2["args"][:3]
        pole, pole2 = abs(complex(*r[2])) > 0, abs(complex(*r2[2])) > 0
        if inv == inv2:
            exact += 1
            ok = pole and pole2 and r == r2
        else:
            perturbed += 1
            ok = (1.0 in inv2 and not pole and pole2 and
                  all(x == y or (x != 1.0 and y == 1.0 and 0 < x - 1 <= 2e-15) for x, y in zip(inv, inv2)))
        if not ok:
            bad.append((q["tag"], "pole pattern"))
        if c["lib"] != r2 or max(c["rel"]["over_r_Gamma"].values()) > 1e-15:
            bad.append((q["tag"], "scalar C0 vs snapped library"))
    out["library_finding"] = {"pass": not bad and perturbed > 0, "compared": 3 * 8,
                              "measured": {"triangles": len(rq), "requests_with_invariant_1_plus_O(1e-16)": perturbed,
                                           "of_which_without_eps^-2_pole": perturbed if not bad else "see failures",
                                           "requests_already_exact": exact, "failures": bad}}


def check_labels(ctx, out, table=None):
    table = ctx.table if table is None else table
    bad = []
    for r in table["graphs"]:
        g = r["graph"]
        p = g in PARTIAL
        want = [LBL_ROUTE, LBL_FLOOR] + ([LBL_PART] if p else [])
        if r["labels"] != want:
            bad.append((g, "labels"))
        if r["status"] != ("release with label (partial)" if p else "release with label") or \
                r["dashboard_status"] != ("partial-with-label" if p else "complete-with-label"):
            bad.append((g, "status"))
        if bool(r["withheld"]) != p or ("WITHHELD" in r["reviewer_label_verbatim"]) != p:
            bad.append((g, "withheld"))
    out["labels"] = {"pass": not bad, "compared": len(table["graphs"]),
                     "measured": {"partial": [r["graph"] for r in table["graphs"] if LBL_PART in r["labels"]], "failures": bad}}
    return bad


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
    miss = [n for n in B1 if n not in t]
    missn = [x for x in README_STATEMENTS if x not in t]
    out["readme"] = {"pass": not miss and not missn, "compared": len(B1) + len(README_STATEMENTS),
                     "measured": {"names_missing": miss, "statements_missing": missn}}


# ============================================================================================ negative controls
def controls(ctx):
    out = {}
    # 1 corrupt one value
    vals = copy.deepcopy(ctx.vals)
    tgt = ("D3102", "archived", "mt|helicity|raw", 4)
    vals[tgt[0]]["events"][tgt[1]]["blocks"][tgt[2]]["value"][tgt[3]][0] *= 1 + 1e-6
    be, bm = check_exp_raw(ctx, {}, vals), check_mu_scaling(ctx, {}, vals)
    out["corrupt_one_value"] = {"target": list(tgt), "check_that_must_fail": "exp_raw and mu_scaling, on that graph and configuration only",
                                "exp_raw_failures": be, "mu_scaling_failures": bm,
                                "failed_for_stated_reason": be == [("D3102", "archived", "mt|helicity")] and bm == [("D3102", "archived", "helicity", "raw")]}
    # 2 flip the overall sign of one graph
    vals = copy.deepcopy(ctx.vals)
    g = "D1335"
    for E in vals[g]["events"].values():
        for Bk in E["blocks"].values():
            Bk["value"] = [None if v is None else [-v[0], -v[1]] for v in Bk["value"]]
    bs = check_independent_values(ctx, {}, vals)
    be, bm, bu = check_exp_raw(ctx, {}, vals), check_mu_scaling(ctx, {}, vals), check_u_rule(ctx, {}, vals)
    out["flip_sign_of_one_graph"] = {
        "target": g, "change": "every value of the graph times -1 (both events, all blocks), u unchanged",
        "check_that_must_fail": "independent_values, for that graph at both events only (exp_raw, mu_scaling and u_rule cannot see a sign)",
        "independent_values_failures": [list(x) for x in bs],
        "failed_for_stated_reason": bs == [(g, "archived"), (g, "1TeV")] and not be and not bm and not bu}
    # 3 ship one withheld entry (eps^1 at 1 TeV, D2949, with u = a_B)
    vals = copy.deepcopy(ctx.vals)
    tgt = ("D2949", "1TeV", "1|helicity_ref_top|raw", 5)
    Bk = vals[tgt[0]]["events"][tgt[1]]["blocks"][tgt[2]]
    b = arr(ctx.B[tgt[1]]["sub"][tgt[0]], tgt[2])[5]
    Bk["value"][5], Bk["u"][5] = [b.real, b.imag], Bk["a_B"][5]
    bw, bs = check_withheld(ctx, {}, vals), check_independent_values(ctx, {}, vals)
    out["ship_one_withheld_entry"] = {
        "target": list(tgt), "change": "the B-sub value at graph order eps^1 restored, with u = a_B",
        "check_that_must_fail": "withheld (that entry only) and independent_values (that graph-event only)",
        "withheld_failures": [list(x) for x in bw], "independent_values_failures": [list(x) for x in bs],
        "failed_for_stated_reason": bw == [tgt[:3] + (1,)] and bs == [tgt[:2]]}
    # 4 drop the eps^1 floor on one graph-event (u = a_B at eps^1; the floor raises u in all 8 blocks there)
    vals = copy.deepcopy(ctx.vals)
    g, ev = "D3329", "archived"
    for Bk in vals[g]["events"][ev]["blocks"].values():
        Bk["u"][5] = Bk["a_B"][5]
    bu = check_u_rule(ctx, {}, vals)
    out["drop_floor_on_one_graph"] = {"target": [g, ev], "change": "u at graph order eps^1 set back to a_B in all 8 blocks",
                                      "check_that_must_fail": "u_rule, on the 8 eps^1 entries of that graph-event only",
                                      "failures": [list(x) for x in bu],
                                      "failed_for_stated_reason": sorted(bu) == sorted((g, ev, bk, 1) for bk in BLOCKS)}
    # 5 m_t = 173.3 at 1 TeV
    o = {}
    bm = check_mu_scaling(ctx, o, mt_override={"1TeV": 173.3})
    out["wrong_mt_at_1TeV"] = {"change": "m_t = 173.3 GeV at the 1 TeV point", "check_that_must_fail": "mu_scaling at every 1 TeV row",
                               "failures": len(bm), "rows_at_1TeV": 4 * 38, "worst": o["mu_scaling"]["measured"]["max_rel_graph_max"],
                               "failed_for_stated_reason": len(bm) == 4 * 38 and all(x[1] == "1TeV" for x in bm)}
    # 6 one byte of a byte-exact producer file changed
    pf = dict(ctx.pfiles)
    rel = "out5/graphs/B-1TeV-sub.json"
    pf[rel] = pf[rel][:-2] + bytes([pf[rel][-2] ^ 1]) + pf[rel][-1:]
    bp = check_pins(ctx, {}, pf)
    out["alter_one_producer_byte"] = {"target": rel, "check_that_must_fail": "pins, for that file only", "failures": bp,
                                      "failed_for_stated_reason": bp == [rel, ctx.prov["producer_files_shipped_byte_exact"][rel]["file"]]}
    # 7 one reviewer value changed
    ind = copy.deepcopy(ctx.indep)
    ind["1TeV"]["D2838"]["blocks"]["1|helicity|raw"]["0"][0] *= 1 + 1e-9
    br = check_review_rows(ctx, {}, ind)
    out["alter_one_reviewer_value"] = {"target": ["D2838", "1TeV", "1|helicity|raw", 0, "Re"], "change": "x (1 + 1e-9)",
                                       "check_that_must_fail": "review_rows, for that graph-event only",
                                       "failures": [list(x) for x in br], "failed_for_stated_reason": br == [("D2838", "1TeV")]}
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
    check_a_B_rule(ctx, out)
    check_u_rule(ctx, out)
    check_floor(ctx, out)
    check_withheld(ctx, out)
    check_exp_raw(ctx, out)
    check_mu_scaling(ctx, out)
    check_review_rows(ctx, out)
    check_prereg_rule(ctx, out)
    check_independent_values(ctx, out)
    check_library(ctx, out)
    check_control_C(ctx, out)
    check_sign_control(ctx, out)
    check_library_finding(ctx, out)
    check_labels(ctx, out)
    check_hygiene(ctx, out)
    check_readme(ctx, out)
    ctl = controls(ctx)
    return {"schema": "gg-nl0-one-loop-products-stage3-batchB1/results/1",
            "package": "GG-NL0 one-loop products, stage 3, batch B1 (38 graphs)",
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
