#!/usr/bin/env python3
"""Standard-library verifier of the independent check of the 11 class (a) graphs of q qbar -> t tbar H, two loops, n_l^0
(cell qqbar-two_loop_born-0, the single-heavy top-bubble chains with spine Vq0|Bt|T1) and of the binary64 round-off allowance
floor for D356, D372, D613, D621, D636, D649. Additive companion of benchmarks/qqbar-heavy-bubble-chains/: that package is read,
pinned by the sha256 of every file, and never modified; no central value, class (b) graph or selection is restated or changed.
Every graph is keyed by (stable_id, cell).

Run from a checkout or a clean `git archive` of the repository that also contains benchmarks/qqbar-heavy-bubble-chains/
(no network, no private path, no third-party module):
    python3 -B -I verify.py            # all checks and negative controls; compares with results.json; exit code 0 = pass
    python3 -B -I verify.py --write    # regenerate results.json (release steward only)

Checks:
  manifest           sha256 of every package file against MANIFEST.sha256; no unlisted or missing file; the listed files are exactly
                     the provenance list plus provenance, catalogue entry, README.md and verify.py
  base_pins          every file of benchmarks/qqbar-heavy-bubble-chains/ has the sha256 pinned in fixtures/provenance.json (17 files,
                     none missing or added); the review record's own package pins agree; 11 class (a) and 12 class (b) graphs
  pins               every fixture has its provenance sha256; the three verbatim review copies have the sha256 the review record
                     names; the record, pre-registration and blind-table copies name the pinned originals; the pin chain record ->
                     pre-registration, blind table, comparison, internal checks, controls; quota receipts by sha256 only
  ids_cells          the 11 stable ids (32 hex, unique) and display names, equal in the floor table, the base package, the blind
                     table, the comparison and the record; every key is stable_id|qqbar-two_loop_born-0; top words equal
  central_values     every shipped value and allowance quoted by the comparison (880 per-graph, 80 selection entries) and every
                     shipped allowance and graph scale of the floor table equals the base package's, bit for bit; no value restated
  review_reproduced  the review's comparison recomputed from the blind table and the base package with the shipped allowances and
                     the pre-registered thresholds: every row equal; 880 entries, 862 pass, 18 fail, 0 gross, 746 adequate,
                     12 understated, 122 untestable; selection a_top_current_11 80/80; per-graph counts equal the record's
  allowance_floor    allowance_supported = max(shipped allowance, 3e-13 x S) on the six patched graphs, = shipped on the other five;
                     S = max |shipped coefficient| over eps^-4..eps^0 and [2Re, 2Im] per event, scale and measure; the patched set
                     is the record's release_patch_required; every failed or understated entry is raised; raised counts
  agreement          with allowance_supported: 880/880 per-graph entries pass |delta| <= sqrt(a^2 + u^2) + f, 0 gross, 0
                     understated; selection a_top_current_11 80/80 with its unchanged allowance
  disclosures        122 entries untestable against the shipped allowances (u_reviewer > shipped allowance); W3 convergence
                     target unmet only for D613, D621 (max 3.2e-08 relative), their eps^0 u_reviewer below the shipped allowance
  withheld           every eps^1 entry of the blind-table copy is null (368 arrays); no eps^1 row in any comparison
  verdict            record verdict: 5 complete as released + 6 release_patch_required = the 11, nothing withheld, path to complete
                     (allowance floor; public documentation); reviewer's controls all fail loudly; the 11 dashboard moves
  catalogue          catalogue-entry.json lists only existing FILES of this package, unique ids, revision unset
  hygiene            no private path, user or host name, account label (any case), quota-receipt name or e-mail in any file
  readme             every display name, stable id and required statement appears in README.md
Negative controls (in memory; each must make exactly its stated checks fail): see CONTROLS.
"""
import argparse
import gzip
import hashlib
import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
BASE = HERE.parent / "qqbar-heavy-bubble-chains"
CELL = "qqbar-two_loop_born-0"
FLOOR = 3e-13
ORDS = [-4, -3, -2, -1, 0]
MEAS = ["raw", "exp"]
GRAPHS = [  # stable_id, display name, top word, floor applied
    ("84760f20f1ca04d6d8216c8a6b457115", "D335", "tn~H~ntb", False),
    ("f5b3e91957441d4c4cd7e404563b395b", "D356", "tH-n~ntb", True),
    ("5253d51ba6efa4f4ee5e63c2385e7d03", "D372", "tn~n-Htb", True),
    ("5f88176a41c17e6d9a73379400ade584", "D613", "ta~G~H~atb", True),
    ("88285233738cad1d2cb1765d03069a04", "D621", "ta~H~G~atb", True),
    ("3bc144630d3121c95782c4adce204044", "D636", "tG-a~H~atb", True),
    ("7bb8aa3fdba9a4d5c3670de0568283d8", "D649", "ta~H~a-Gtb", True),
    ("3b33824367b376ff4e3457c95a0ad82e", "D683", "tH-a~G~atb", False),
    ("9d147ab484b81abb21bf1e4a129be06a", "D700", "tH-a~a-Gtb", False),
    ("c04e93587199ec711da7158946bd9bf8", "D716", "ta~G~a-Htb", False),
    ("6fc5e23075444865a69669d93ba997b0", "D722", "tG-a~a-Htb", False),
]
PATCHED = [n for _, n, _, p in GRAPHS if p]
RECORD_SHA = "12c36b86e047020f4482986ff51d8b01677d94634e0f0307a9d7e7a80af1c4da"
REVIEW_SUMMARY = {"entries": 880, "pass": 862, "fail": 18, "gross": 0, "adequate": 746, "understated": 12, "untestable": 122}
N_RAISED = 410
FIX = ["fixtures/review-record.json", "fixtures/review-prereg.json", "fixtures/blind-values.json.gz", "fixtures/review-comparison.json.gz",
       "fixtures/review-internal-checks.json.gz", "fixtures/review-negative-controls.json.gz", "fixtures/allowance-floor.json.gz"]
README_STATEMENTS = [
    "qqbar-two_loop_born-0", "(stable_id, cell)", "benchmarks/qqbar-heavy-bubble-chains/", "b0ee72b", "6143811", "12c36b86",
    "allowance_supported", "3e-13", "880/880", "862", "18", "12 understated", "122", "untestable", "410", "3.2e-08", "W3",
    "a_top_current_11", "class (b)", "unchanged", "eps^1", "withheld", "partial", "complete (release with label)",
    "python3 -B -I verify.py", "catalogue-entry.json", "independent", "blind", "redact", "not shipped", "N1", "REF",
]
_L = "|".join(a + a for a in "CJOQLHAEPFGNIKBMD")
_LC = "|".join(a + a for a in "cjolhaefnikbmd")  # gg (the process), pp (pp_tth), qq (q qbar) excluded
PRIV_RE = re.compile(("/sh" + "ared/|/ho" + "me/|/com" + "mon/|/t" + "mp/|/n" + "ix/|(?<![A-Za-z0-9])~" + "/|claude-acc" + "ount|"
                      "native-camp" + "aign|chec" + "ks/|quota-ch" + "eck|licen[cs]e.?key|review-m" + "m|"
                      "(?<![A-Za-z0-9])(" + _L + "|uL" + "L|uH" + "H|Ne" + "on)(?![A-Za-z0-9])|\\x40[A-Za-z]|"
                      "(?<![A-Za-z0-9])(" + _LC + ")[-_](?=[a-z0-9])").encode())
SUFFIX_RE = re.compile(rb"-([A-Za-z0-9]{8})\b")
# the user and host names are matched by sha256 of 8-letter words so that neither appears in this file
NAME_SHA = {"c1122c588e9dfb7bbf72185c2c46ef2215a6c7a94c490e7b3f6b177acb9abedc", "f14cf9b862c9f0dc4f85d607dd0c97b3a987fe1e6b217167344a92f71852c1f0"}
WORD8_RE = re.compile(rb"[a-z]{8}")


def sha(b):
    return hashlib.sha256(b).hexdigest()


def private(b):
    if PRIV_RE.search(b):
        return True
    if any(hashlib.sha256(w).hexdigest() in NAME_SHA for w in set(WORD8_RE.findall(b.lower()))):
        return True
    return any(re.search(rb"[a-z]", m) and re.search(rb"[A-Z]", m) and re.search(rb"[0-9]", m)
               and not re.fullmatch(rb"[a-z0-9]*D[0-9]{4}[a-z]*", m) for m in SUFFIX_RE.findall(b))


def read(p):
    b = p.read_bytes()
    return gzip.decompress(b) if p.name.endswith(".gz") else b


class Ctx:
    """all inputs as bytes (decompressed); parsed on demand; controls mutate a clone"""

    def __init__(self, clone=None):
        if clone is not None:
            self.b, self.base, self.extra_files = dict(clone.b), dict(clone.base), dict(clone.extra_files)
            self.readme, self.catalogue_b = clone.readme, clone.catalogue_b
        else:
            self.b = {k: read(HERE / k) for k in FIX + ["fixtures/provenance.json"]}
            self.base = {str(p.relative_to(BASE)): p.read_bytes() for p in sorted(BASE.rglob("*"))
                         if p.is_file() and "__pycache__" not in p.parts}
            self.readme = (HERE / "README.md").read_text()
            self.catalogue_b = (HERE / "catalogue-entry.json").read_bytes()
            self.extra_files = {}
        self._c = {}

    def j(self, k):
        src = self.base if k.startswith("base:") else self.b
        kk = k[5:] if k.startswith("base:") else k
        b = src[kk]
        if k not in self._c or self._c[k][0] is not b:
            raw = gzip.decompress(b) if kk.endswith(".gz") and k.startswith("base:") else b
            self._c[k] = (b, json.loads(raw))
        return self._c[k][1]

    def put(self, k, obj):
        b = (json.dumps(obj, indent=1, ensure_ascii=False) + "\n").encode()
        if k.startswith("base:"):
            self.base[k[5:]] = b
        else:
            self.b[k] = b
        self._c.pop(k, None)

    # (no decorator syntax: the hygiene scan treats an at-sign before a letter as an e-mail address)
    rec = property(lambda self: self.j("fixtures/review-record.json")["record"])
    floor = property(lambda self: self.j("fixtures/allowance-floor.json.gz"))
    blind = property(lambda self: self.j("fixtures/blind-values.json.gz")["blind"])
    comp = property(lambda self: self.j("fixtures/review-comparison.json.gz"))
    R = property(lambda self: self.j("base:results.json"))
    prov = property(lambda self: self.j("fixtures/provenance.json"))


# ============================================================================================ review arithmetic (pre-registered)
def judge(sv, mv, a, u, f, structural_zero):
    d = abs(sv - mv)
    if structural_zero:
        ok = abs(sv) <= max(a, f, 1e-20)
        return d, ok, False, ("adequate" if ok else "understated")
    comb = (a * a + u * u) ** 0.5 + f
    ok = d <= comb
    gross = d > 10 * comb
    ad = "adequate" if d <= a + 2 * u + f else "understated"
    if ok and ad == "understated":
        ad = "untestable"
    elif u > a and ok and d > a + f:
        ad = "untestable"
    return d, ok, gross, ad


def compare(ctx, allowance):
    """the review's comparison (scripts/compare.py, re-implemented); allowance(sid, blk, meas) -> [5][2]"""
    mine, R = ctx.blind, ctx.R
    rows = []
    summ = {"entries": 0, "pass": 0, "fail": 0, "gross": 0, "adequate": 0, "understated": 0, "untestable": 0}
    for sid, g in mine["graphs"].items():
        sg = R["graphs"][sid]
        for blk, mm in g["values"].items():
            for meas in MEAS:
                sv = sg["values"][blk][meas]
                al = allowance(sid, blk, meas)
                mv = mm[meas]["value"]
                mu = mm[meas]["u_mine"]
                f = 1e-14 * max(abs(x) for o in mv[:5] for x in o)
                for k, o in enumerate(ORDS):
                    for c in range(2):
                        sz = all(abs(x) == 0.0 for x in mv[k])
                        d, ok, gross, ad = judge(sv[k][c], mv[k][c], al[k][c], mu[k][c], f, sz)
                        summ["entries"] += 1
                        summ["pass" if ok else "fail"] += 1
                        summ["gross"] += gross
                        summ[ad] += 1
                        scale = max(abs(x) for oo in mv[:5] for x in oo)
                        rows.append({"stable_id": sid, "name": g["name"], "cell": "%s|%s|eps^%d|%s" % (blk, meas, o, ["2Re", "2Im"][c]),
                                     "shipped": sv[k][c], "mine": mv[k][c], "delta": sv[k][c] - mv[k][c],
                                     "rel_to_graph_scale": d / scale if scale else 0.0, "allowance": al[k][c], "u_mine": mu[k][c],
                                     "pass": ok, "gross": gross, "allowance_check": ad, "structural_zero_mine": sz})
    sel = []
    for blk, mm in mine["selection_a_top_current_11"].items():
        s = R["selections"][blk]["a_top_current_11"]
        if s["orders"] != ORDS:
            raise ValueError("selection orders")
        for meas in MEAS:
            mv = mm[meas]["value"]
            mu = mm[meas]["u_mine_linear_sum"]
            al = s["allowance"][meas]
            f = 1e-14 * max(abs(x) for o in mv[:5] for x in o)
            for k, o in enumerate(ORDS):
                for c in range(2):
                    sz = all(abs(x) == 0.0 for x in mv[k])
                    d, ok, gross, ad = judge(s[meas][k][c], mv[k][c], al[k][c], mu[k][c], f, sz)
                    sel.append({"cell": "%s|%s|eps^%d|%s" % (blk, meas, o, ["2Re", "2Im"][c]), "shipped": s[meas][k][c], "mine": mv[k][c],
                                "delta": s[meas][k][c] - mv[k][c], "allowance": al[k][c], "u_mine": mu[k][c], "pass": ok, "gross": gross,
                                "allowance_check": ad})
    ssum = {"entries": len(sel), "pass": sum(r["pass"] for r in sel), "gross": sum(r["gross"] for r in sel),
            "understated": sum(r["allowance_check"] == "understated" for r in sel),
            "untestable": sum(r["allowance_check"] == "untestable" for r in sel)}
    return rows, summ, sel, ssum


def bound_ratio(ctx, r):
    """|delta| / (sqrt(a^2 + u^2) + f), the PASS test as a ratio (<= 1 passes) for a non-structural-zero row"""
    blk, meas = r["cell"].split("|")[:2]
    mv = ctx.blind["graphs"][r["stable_id"]]["values"][blk][meas]["value"]
    f = 1e-14 * max(abs(x) for o in mv[:5] for x in o)
    return abs(r["delta"]) / ((r["allowance"] ** 2 + r["u_mine"] ** 2) ** 0.5 + f)


def shipped_allowance(ctx):
    R = ctx.R
    return lambda sid, blk, meas: R["graphs"][sid]["values"][blk]["allowance"][meas]


def supported_allowance(ctx):
    G = ctx.floor["graphs"]
    return lambda sid, blk, meas: G[sid + "|" + CELL]["blocks"][blk][meas]["allowance_supported"]


def floor_rule(ctx):
    """allowance_supported recomputed from the base package alone: {sid: {blk: {meas: (S, supported, raised)}}}"""
    out = {}
    for sid, name, _, patched in GRAPHS:
        bg = ctx.R["graphs"][sid]
        out[sid] = {}
        for blk in bg["values"]:
            out[sid][blk] = {}
            for meas in MEAS:
                sv, al = bg["values"][blk][meas], bg["values"][blk]["allowance"][meas]
                S = max(abs(x) for o in sv[:5] for x in o)
                sup = [[(max(al[k][c], FLOOR * S) if patched else al[k][c]) for c in range(2)] for k in range(5)]
                out[sid][blk][meas] = (S, sup, [[sup[k][c] > al[k][c] for c in range(2)] for k in range(5)])
    return out


# ============================================================================================ checks
def check_manifest(ctx, out):
    lines = (HERE / "MANIFEST.sha256").read_text().splitlines()
    listed = {ln.split("  ", 1)[1]: ln.split("  ", 1)[0] for ln in lines if ln.strip()}
    files = {str(p.relative_to(HERE)) for p in HERE.rglob("*") if p.is_file() and "__pycache__" not in p.parts}
    files -= {"MANIFEST.sha256", "results.json"}
    mism = sorted(k for k, h in listed.items() if (HERE / k).is_file() and sha((HERE / k).read_bytes()) != h)
    unl, miss = sorted(files - set(listed)), sorted(set(listed) - files)
    expected = set(ctx.prov["files_sha256"]) | {"fixtures/provenance.json", "catalogue-entry.json", "README.md", "verify.py"}
    odd = sorted(set(listed) ^ expected)
    out["manifest"] = {"pass": not mism and not unl and not miss and not odd, "compared": len(listed),
                       "measured": {"files": len(listed), "mismatches": mism, "unlisted": unl, "missing": miss,
                                    "not_in_provenance_list": odd, "results_json": "checked by regeneration, not by hash"}}


def check_base_pins(ctx, out):
    bad = []
    pins = ctx.prov["base_package"]["files_sha256"]
    have = {k: sha(b) for k, b in ctx.base.items()}
    bad += ["missing or added base file: %s" % k for k in sorted(set(pins) ^ set(have))]
    bad += ["base file changed: %s" % k for k in sorted(set(pins) & set(have)) if pins[k] != have[k]]
    rp = ctx.rec["pins"]["public_package"]
    bad += ["record pin differs: %s" % k for k, h in rp["files_sha256"].items() if pins.get(k) != h]
    for k in ("last_commit_touching_package", "package_tree"):
        if rp[k] != ctx.prov["base_package"][k] or ctx.floor["base"][k] != rp[k]:
            bad.append("record/provenance/floor %s differ" % k)
    if ctx.floor["base"]["results_sha256"] != pins.get("results.json"):
        bad.append("floor table base results sha256")
    cls = [g["class"] for g in ctx.R["graphs"].values()]
    if (cls.count("a"), cls.count("b"), len(cls)) != (11, 12, 23):
        bad.append("base classes %s" % [cls.count("a"), cls.count("b")])
    out["base_pins"] = {"pass": not bad, "compared": len(pins),
                        "measured": {"base_package": "benchmarks/qqbar-heavy-bubble-chains", "files": len(have),
                                     "last_commit_touching_package": rp["last_commit_touching_package"],
                                     "package_tree": rp["package_tree"], "failures": bad[:20]}}


def check_pins(ctx, out):
    bad = []
    P = ctx.prov
    for k, h in P["files_sha256"].items():
        if sha(ctx.b.get(k, b"")) != h:
            bad.append("provenance sha256: %s" % k)
    if set(P["files_sha256"]) != set(FIX):
        bad.append("provenance file list")
    rv, rec = P["review"], ctx.rec
    if rv["record_sha256"] != RECORD_SHA or ctx.j("fixtures/review-record.json")["original_sha256"] != RECORD_SHA:
        bad.append("record sha256")
    pairs = [("fixtures/review-comparison.json.gz", rec["comparison"]["full_entry_table"]["sha256"], rv["comparison_sha256"]),
             ("fixtures/review-internal-checks.json.gz", rec["internal_checks"]["file"]["sha256"], rv["internal_checks_sha256"]),
             ("fixtures/review-negative-controls.json.gz", rec["negative_controls"]["file"]["sha256"], rv["negative_controls_sha256"])]
    for k, h_rec, h_prov in pairs:
        if not (sha(ctx.b[k]) == h_rec == h_prov):
            bad.append("verbatim copy sha256: %s" % k)
    if not (ctx.j("fixtures/blind-values.json.gz")["original_sha256"] == rec["blind_freeze"]["sha256"] == rv["blind_values_sha256"]):
        bad.append("blind table pin")
    if not (ctx.j("fixtures/review-prereg.json")["original_sha256"] == rec["pins"]["prereg"]["sha256"] == rv["prereg_sha256"]):
        bad.append("pre-registration pin")
    q = rec["pins"]["quota_receipt"]
    if q["path"] != "<quota receipt>" or q["sha256"] != rv["reviewer_quota_receipt_sha256"] or not re.fullmatch("[0-9a-f]{64}", q["sha256"]):
        bad.append("reviewer quota receipt not pinned by sha256 only")
    if not re.fullmatch("[0-9a-f]{64}", P["release_steward_quota_receipt_sha256"]):
        bad.append("steward quota receipt")
    out["pins"] = {"pass": not bad, "compared": len(P["files_sha256"]) + 6,
                   "measured": {"record_sha256": RECORD_SHA, "verbatim_copies": [k for k, _, _ in pairs], "failures": bad}}


def check_ids_cells(ctx, out):
    bad = []
    ids = [g[0] for g in GRAPHS]
    if len(set(ids)) != 11 or not all(re.fullmatch("[0-9a-f]{32}", s) for s in ids):
        bad.append("stable ids")
    want = {s + "|" + CELL: (s, n, t) for s, n, t, _ in GRAPHS}
    G = ctx.floor["graphs"]
    if set(G) != set(want):
        bad.append("floor table keys %s" % sorted(set(G) ^ set(want))[:4])
    for key, (s, n, t) in want.items():
        e = G.get(key)
        if e is None or (e["stable_id"], e["cell"], e["display_name"], e["top_word"]) != (s, CELL, n, t):
            bad.append("floor entry %s" % key)
        bg = ctx.R["graphs"].get(s)
        if bg is None or bg["class"] != "a" or bg["name"] != n:
            bad.append("base graph %s" % n)
        if ctx.blind["graphs"].get(s, {}).get("name") != n:
            bad.append("blind graph %s" % n)
        pg = ctx.rec["comparison"]["per_graph"].get(s, {})
        if (pg.get("name"), pg.get("cell"), pg.get("top_word")) != (n, CELL, t):
            bad.append("record per_graph %s" % n)
    if sorted(s for s, g in ctx.R["graphs"].items() if g["class"] == "a") != sorted(ids):
        bad.append("base class (a) set")
    if set(ctx.blind["graphs"]) != set(ids) or set(ctx.rec["comparison"]["per_graph"]) != set(ids):
        bad.append("blind/record graph sets")
    names = dict((s, n) for s, n, _, _ in GRAPHS)
    if any(names.get(r["stable_id"]) != r["name"] for r in ctx.comp["rows"]):
        bad.append("comparison rows: stable_id/name")
    sc = ctx.rec["scope"]
    if sc["cell"] != CELL or sc["key"] != "(stable_id, cell)" or sc["graphs"] != 11:
        bad.append("record scope")
    out["ids_cells"] = {"pass": not bad, "compared": 11,
                        "measured": {"key": "stable_id|" + CELL, "graphs": [{"stable_id": s, "cell": CELL, "display_name": n} for s, n, _, _ in GRAPHS],
                                     "failures": bad[:20]}}


def check_central_values(ctx, out):
    bad = []
    R = ctx.R
    n = 0
    for r in ctx.comp["rows"]:
        blk, meas, o, c = r["cell"].split("|")
        k, ci = ORDS.index(int(o[4:])), ["2Re", "2Im"].index(c)
        bv = R["graphs"][r["stable_id"]]["values"][blk]
        if r["shipped"] != bv[meas][k][ci] or r["allowance"] != bv["allowance"][meas][k][ci]:
            bad.append("comparison %s %s" % (r["name"], r["cell"]))
        n += 1
    for r in ctx.comp["selection_rows"]:
        blk, meas, o, c = r["cell"].split("|")
        k, ci = ORDS.index(int(o[4:])), ["2Re", "2Im"].index(c)
        s = R["selections"][blk]["a_top_current_11"]
        if r["shipped"] != s[meas][k][ci] or r["allowance"] != s["allowance"][meas][k][ci]:
            bad.append("selection %s" % r["cell"])
        n += 1
    for key, e in ctx.floor["graphs"].items():
        bg = R["graphs"].get(e["stable_id"])
        for blk, bm in e["blocks"].items():
            for meas, x in bm.items():
                sv, al = bg["values"][blk][meas], bg["values"][blk]["allowance"][meas]
                if x["shipped_allowance"] != al or x["graph_scale"] != max(abs(v) for o in sv[:5] for v in o):
                    bad.append("floor table %s %s %s" % (e["display_name"], blk, meas))
                if set(x) != {"graph_scale", "floor", "shipped_allowance", "allowance_supported", "raised"}:
                    bad.append("floor table restates a value: %s" % key)
                n += 1
    out["central_values"] = {"pass": not bad and n == 880 + 80 + 88, "compared": n,
                             "measured": {"central_value_changes": 0 if not bad else None, "per_graph_entries": len(ctx.comp["rows"]),
                                          "selection_entries": len(ctx.comp["selection_rows"]), "floor_table_blocks": 88,
                                          "failures": bad[:20]}}


def check_review_reproduced(ctx, out):
    bad = []
    rows, summ, sel, ssum = compare(ctx, shipped_allowance(ctx))
    C = ctx.comp
    if rows != C["rows"]:
        bad.append("rows differ: %d" % sum(1 for a, b in zip(rows, C["rows"]) if a != b))
    if sel != C["selection_rows"]:
        bad.append("selection rows differ")
    if not (summ == C["summary"] == ctx.rec["comparison"]["summary"] == REVIEW_SUMMARY):
        bad.append("summary %s" % summ)
    if not (ssum == C["selection_summary"]) or (ssum["entries"], ssum["pass"], ssum["gross"]) != (80, 80, 0):
        bad.append("selection summary %s" % ssum)
    per = {}
    for r in rows:
        p = per.setdefault(r["stable_id"], {"pass": 0, "fail": 0, "adequate": 0, "understated": 0, "untestable": 0})
        p["pass" if r["pass"] else "fail"] += 1
        p[r["allowance_check"]] += 1
    for sid, pg in ctx.rec["comparison"]["per_graph"].items():
        p = per.get(sid, {})
        al = {k: pg["allowance"].get(k, 0) for k in ("adequate", "understated", "untestable")}
        if (p.get("pass"), p.get("fail")) != (pg["pass"], pg["fail"]) or al != {k: p.get(k) for k in al}:
            bad.append("per_graph %s" % pg["name"])
    failing = sorted({r["name"] for r in rows if not r["pass"] or r["allowance_check"] == "understated"})
    if failing != sorted(PATCHED):
        bad.append("graphs with failed/understated entries %s" % failing)
    out["review_reproduced"] = {"pass": not bad, "compared": len(rows) + len(sel),
                                "measured": {"summary": summ, "selection_summary": ssum,
                                             "fail_per_graph": {ctx.blind["graphs"][s]["name"]: p["fail"] for s, p in per.items() if p["fail"]},
                                             "graphs_with_failed_or_understated_entries": failing, "failures": bad[:20]}}


def check_allowance_floor(ctx, out):
    bad = []
    F = floor_rule(ctx)
    G = ctx.floor["graphs"]
    raised = {}
    for sid, name, _, patched in GRAPHS:
        e = G.get(sid + "|" + CELL)
        if e is None:
            bad.append("missing %s" % name)
            continue
        if e["floor_applied"] != patched:
            bad.append("floor_applied %s" % name)
        nr = 0
        for blk, bm in F[sid].items():
            for meas, (S, sup, rz) in bm.items():
                x = e["blocks"][blk][meas]
                if x["allowance_supported"] != sup or x["raised"] != rz or x["floor"] != (FLOOR * S if patched else None):
                    bad.append("%s %s %s" % (name, blk, meas))
                if any(sup[k][c] < x["shipped_allowance"][k][c] for k in range(5) for c in range(2)):
                    bad.append("supported below shipped %s" % name)
                nr += sum(map(sum, rz))
        if e["raised_entries"] != nr:
            bad.append("raised count %s" % name)
        raised[name] = nr
    if sorted(ctx.rec["verdict"]["release_patch_required"]) != sorted(PATCHED):
        bad.append("patched set != record release_patch_required")
    if ctx.floor["rule"]["floor_coefficient"] != FLOOR or ctx.floor["summary"] != {"entries": 880, "raised": sum(raised.values())}:
        bad.append("rule/summary")
    if sum(raised.values()) != N_RAISED:
        bad.append("raised total %d" % sum(raised.values()))
    # every entry the review failed or found understated is raised
    uncovered = []
    for r in ctx.comp["rows"]:
        if not r["pass"] or r["allowance_check"] == "understated":
            blk, meas, o, c = r["cell"].split("|")
            k, ci = ORDS.index(int(o[4:])), ["2Re", "2Im"].index(c)
            x = G.get(r["stable_id"] + "|" + CELL)
            if x is None or not x["blocks"][blk][meas]["raised"][k][ci]:
                uncovered.append("%s %s" % (r["name"], r["cell"]))
    bad += ["not raised: " + u for u in uncovered]
    out["allowance_floor"] = {"pass": not bad, "compared": 880,
                              "measured": {"rule": ctx.floor["rule"]["allowance_supported"], "floor_coefficient": FLOOR,
                                           "raised_per_graph": raised, "raised_total": sum(raised.values()),
                                           "review_failed_or_understated_entries_raised": 30 - len(uncovered) if not uncovered else None,
                                           "failures": bad[:20]}}


def check_agreement(ctx, out):
    bad = []
    rows, summ, sel, ssum = compare(ctx, supported_allowance(ctx))
    if (summ["entries"], summ["pass"], summ["fail"], summ["gross"], summ["understated"]) != (880, 880, 0, 0, 0):
        bad.append("summary %s" % summ)
    if (ssum["entries"], ssum["pass"], ssum["gross"], ssum["understated"]) != (80, 80, 0, 0):
        bad.append("selection %s" % ssum)
    fin = [r for r in rows if not r["structural_zero_mine"]]
    worst = max(fin, key=lambda r: bound_ratio(ctx, r))
    wr = bound_ratio(ctx, worst)
    out["agreement"] = {"pass": not bad, "compared": len(rows) + len(sel),
                        "measured": {"rule": "|delta| <= sqrt(allowance_supported^2 + u_reviewer^2) + 1e-14 x graph scale (structural "
                                             "zeros: |shipped| <= max(allowance_supported, f, 1e-20))",
                                     "summary": summ, "selection_a_top_current_11": ssum,
                                     "worst_delta_over_pass_bound": {"name": worst["name"], "cell": worst["cell"], "ratio": wr},
                                     "failures": bad}}


def check_disclosures(ctx, out):
    bad = []
    rows = ctx.comp["rows"]
    unt = sum(r["allowance_check"] == "untestable" for r in rows)
    u_gt_a = sum(r["u_mine"] > r["allowance"] for r in rows if not r["structural_zero_mine"])
    if unt != 122:
        bad.append("untestable %d" % unt)
    W3 = ctx.j("fixtures/review-internal-checks.json.gz")["W3_convergence"]
    v = W3["max_rel_variation_per_graph_eps-4..eps0"]
    over = sorted(n for n, x in v.items() if x > W3["target_rel"])
    if over != ["D613", "D621"] or W3["pass"] is not False or round(W3["max"], 9) != 3.2e-08:
        bad.append("W3 %s" % over)
    others = max(x for n, x in v.items() if n not in over)
    if others > 3.8e-11:
        bad.append("W3 others %g" % others)
    soft = [r for r in rows if r["name"] in ("D613", "D621") and "|eps^0|" in r["cell"]]
    if len(soft) != 32 or any(r["u_mine"] >= r["allowance"] for r in soft):
        bad.append("D613/D621 eps^0 u_reviewer not below the shipped allowance")
    rec_f = " ".join(ctx.rec["failed_or_unmet_first"])
    for s in ("122 entries 'untestable_by_my_precision'", "3.2e-08", "W3 convergence target"):
        if s not in rec_f:
            bad.append("record statement missing: %s" % s)
    out["disclosures"] = {"pass": not bad, "compared": len(rows),
                          "measured": {"untestable_vs_shipped_allowance": unt, "nonzero_entries_u_reviewer_gt_shipped_allowance": u_gt_a,
                                       "W3_target_rel": W3["target_rel"], "W3_unmet": {n: v[n] for n in over}, "W3_max_other_graphs": others,
                                       "D613_D621_eps0_max_u_over_shipped_allowance": max((r["u_mine"] / r["allowance"] for r in soft), default=None),
                                       "failures": bad}}


def check_withheld(ctx, out):
    bad = []
    n = 0
    B = ctx.blind
    if B is None or ctx.j("fixtures/blind-values.json.gz")["masked_eps1_entries"] != 368:
        bad.append("masked count")
    for g in B["graphs"].values():
        for mm in g["values"].values():
            for v in mm.values():
                for f in ("value", "u_mine", "quad_diff", "deform_diff"):
                    n += 1
                    if len(v[f]) != 6 or v[f][5] is not None:
                        bad.append("eps^1 present")
    for mm in B["selection_a_top_current_11"].values():
        for v in mm.values():
            for f in ("value", "u_mine_linear_sum"):
                n += 1
                if len(v[f]) != 6 or v[f][5] is not None:
                    bad.append("selection eps^1 present")
    for r in ctx.comp["rows"] + ctx.comp["selection_rows"]:
        if "|eps^1|" in r["cell"]:
            bad.append("eps^1 comparison row")
    for blob in (ctx.b["fixtures/review-internal-checks.json.gz"], ctx.b["fixtures/review-negative-controls.json.gz"]):
        if b"eps^1" in blob:
            bad.append("eps^1 in a review copy")
    out["withheld"] = {"pass": not bad and n == 368, "compared": n,
                       "measured": {"rule": "eps^1 of the 11 class (a) graphs and of every selection containing them is withheld by "
                                            "the public release; the reviewer's eps^1 numbers are null in the blind-table copy",
                                    "null_eps1_arrays": n, "failures": sorted(set(bad))}}


def check_verdict(ctx, out):
    bad = []
    v = ctx.rec["verdict"]
    names = [n for _, n, _, _ in GRAPHS]
    if sorted(v["complete_as_released"] + v["release_patch_required"]) != sorted(names) or v["withhold"]:
        bad.append("verdict lists")
    if sorted(v["release_patch_required"]) != sorted(PATCHED):
        bad.append("release_patch_required")
    if "(1) allowance floor" not in v["path_to_complete"] or "(2) public documentation" not in v["path_to_complete"]:
        bad.append("path_to_complete")
    for sid, pg in ctx.rec["comparison"]["per_graph"].items():
        if pg["verdict"] != ("release_patch_required" if pg["name"] in PATCHED else "complete_as_released"):
            bad.append("per_graph verdict %s" % pg["name"])
    nc = ctx.j("fixtures/review-negative-controls.json.gz")
    if not (ctx.rec["negative_controls"]["all_fail_loudly"] and nc["summary"]
            and all(x["control_fails_loudly"] for x in nc["summary"].values())):
        bad.append("reviewer controls")
    moves = [{"stable_id": s, "cell": CELL, "display_name": n, "from": "partial", "to": "complete (release with label)"} for s, n, _, _ in GRAPHS]
    out["verdict"] = {"pass": not bad, "compared": 11,
                      "measured": {"complete_as_released": v["complete_as_released"], "release_patch_required": v["release_patch_required"],
                                   "conditions": {"1_allowance_floor": "fixtures/allowance-floor.json.gz (checks allowance_floor, agreement)",
                                                  "2_public_documentation": "README.md, fixtures/review-*.json*, fixtures/blind-values.json.gz"},
                                   "dashboard_moves": moves, "failures": bad}}


def package_texts(ctx):
    for p in sorted(HERE.rglob("*")):
        if p.is_file() and "__pycache__" not in p.parts and p.name != "results.json":
            rel = str(p.relative_to(HERE))
            if rel in ctx.b:
                yield rel, ctx.b[rel]
            elif rel == "README.md":
                yield rel, ctx.readme.encode()
            elif rel == "catalogue-entry.json":
                yield rel, ctx.catalogue_b
            else:
                yield rel, read(p)
    for rel, b in ctx.extra_files.items():
        yield rel, b


def check_catalogue(ctx, out):
    bad = []
    cat = json.loads(ctx.catalogue_b)
    srcs = cat["sources"]
    ids = [s["id"] for s in srcs]
    if len(set(ids)) != len(ids):
        bad.append("duplicate ids")
    pref = "benchmarks/" + HERE.name + "/"
    for s in srcs:
        p = s["path"]
        if not p.startswith(pref) or not (HERE / p[len(pref):]).is_file():
            bad.append("not a file of this package: %s" % p)
        if s.get("revision") is not None:
            bad.append("revision set: %s" % s["id"])
    for need in ("README.md", "fixtures/allowance-floor.json.gz", "fixtures/review-record.json", "fixtures/blind-values.json.gz",
                 "fixtures/review-comparison.json.gz", "results.json", "verify.py"):
        if pref + need not in {s["path"] for s in srcs}:
            bad.append("missing %s" % need)
    out["catalogue"] = {"pass": not bad, "compared": len(srcs),
                        "measured": {"rule": "every source path is an existing FILE of this package (dashboard generation accepts "
                                             "blobs only), unique ids, revision left to the dashboard steward",
                                     "sources": len(srcs), "failures": bad}}


def check_hygiene(ctx, out):
    texts = list(package_texts(ctx))
    bad = sorted({name for name, b in texts if private(b)})
    out["hygiene"] = {"pass": not bad, "compared": len(texts), "measured": {"files_with_private_strings": bad}}


def check_readme(ctx, out):
    t = ctx.readme
    miss = [s for s in README_STATEMENTS if s not in t]
    miss += [n for _, n, _, _ in GRAPHS if n not in t] + [s for s, _, _, _ in GRAPHS if s not in t]
    out["readme"] = {"pass": not miss, "compared": len(README_STATEMENTS) + 22, "measured": {"missing": miss}}


CHECKS = [check_manifest, check_base_pins, check_pins, check_ids_cells, check_central_values, check_review_reproduced,
          check_allowance_floor, check_agreement, check_disclosures, check_withheld, check_verdict, check_catalogue, check_hygiene,
          check_readme]


def run_checks(ctx):
    out = {}
    for c in CHECKS:
        try:
            c(ctx, out)
        except Exception as exc:  # a mutated input that breaks a check counts as that check failing
            out[c.__name__[6:]] = {"pass": False, "compared": 0, "measured": {"exception": repr(exc)[:200]}}
    return out


# ============================================================================================ negative controls
FL = "fixtures/allowance-floor.json.gz"


def _floor_entry(ctx, name):
    o = ctx.floor
    return o, next(e for e in o["graphs"].values() if e["display_name"] == name)


def ctl_unfloor_failed_entry(ctx):  # D649 archived_mu_mt raw eps^-1 2Im failed the review: undo its floor
    o, e = _floor_entry(ctx, "D649")
    x = e["blocks"]["archived_mu_mt"]["raw"]
    x["allowance_supported"][3][1] = x["shipped_allowance"][3][1]
    ctx.put(FL, o)


def ctl_half_floor(ctx):  # floor coefficient halved on every patched entry (1.5e-13)
    o = ctx.floor
    for e in o["graphs"].values():
        if e["floor_applied"]:
            for bm in e["blocks"].values():
                for x in bm.values():
                    x["allowance_supported"] = [[max(a, 0.5 * x["floor"]) for a in row] for row in x["shipped_allowance"]]
    ctx.put(FL, o)


def ctl_floor_unpatched_graph(ctx):
    o, e = _floor_entry(ctx, "D335")
    x = e["blocks"]["authors_mu2_1"]["exp"]
    x["allowance_supported"][4][0] = 3e-13 * x["graph_scale"] * 2
    ctx.put(FL, o)


def ctl_central_value_changed(ctx):  # one class (a) central value of the base package altered
    R = ctx.R
    R["graphs"]["7bb8aa3fdba9a4d5c3670de0568283d8"]["values"]["archived_mu_mt"]["raw"][4][0] *= 1 + 1e-9
    ctx.put("base:results.json", R)


def ctl_class_b_value_changed(ctx):
    R = ctx.R
    sid = next(s for s, g in R["graphs"].items() if g["class"] == "b")
    R["graphs"][sid]["values"]["archived_mu_mt"]["raw"][4][0] *= 1 + 1e-9
    ctx.put("base:results.json", R)


def ctl_selection_allowance_changed(ctx):
    R = ctx.R
    R["selections"]["archived_mu_mt"]["a_top_current_11"]["allowance"]["raw"][4][0] *= 2
    ctx.put("base:results.json", R)


def ctl_blind_value_tampered(ctx):
    o = ctx.j("fixtures/blind-values.json.gz")
    o["blind"]["graphs"]["5253d51ba6efa4f4ee5e63c2385e7d03"]["values"]["authors_mu_mt"]["exp"]["value"][4][1] *= 1 + 1e-6
    ctx.put("fixtures/blind-values.json.gz", o)


def ctl_eps1_unmasked(ctx):
    o = ctx.j("fixtures/blind-values.json.gz")
    o["blind"]["graphs"]["84760f20f1ca04d6d8216c8a6b457115"]["values"]["archived_mu_mt"]["raw"]["value"][5] = [1.0e-6, -2.0e-6]
    ctx.put("fixtures/blind-values.json.gz", o)


def ctl_drop_graph(ctx):
    o = ctx.floor
    del o["graphs"]["88285233738cad1d2cb1765d03069a04|" + CELL]
    ctx.put(FL, o)


def ctl_wrong_cell(ctx):
    o, e = _floor_entry(ctx, "D700")
    e["cell"] = "qqbar-two_loop_born-1"
    ctx.put(FL, o)


def ctl_swap_ids(ctx):
    o = ctx.floor
    a, b = (next(e for e in o["graphs"].values() if e["display_name"] == n) for n in ("D683", "D716"))
    a["stable_id"], b["stable_id"] = b["stable_id"], a["stable_id"]
    ctx.put(FL, o)


def ctl_verdict_changed(ctx):
    o = ctx.j("fixtures/review-record.json")
    v = o["record"]["verdict"]
    v["release_patch_required"].remove("D372")
    v["complete_as_released"].append("D372")
    ctx.put("fixtures/review-record.json", o)


def ctl_drop_untestable_disclosure(ctx):
    ctx.readme = ctx.readme.replace("untestable", "unexamined")


def ctl_catalogue_dir(ctx):
    cat = json.loads(ctx.catalogue_b)
    cat["sources"].append({"id": "x-fixtures", "title": "x", "path": "benchmarks/" + HERE.name + "/fixtures", "revision": None})
    ctx.catalogue_b = json.dumps(cat).encode()


def ctl_account_label(ctx):
    ctx.extra_files["fixtures/notes.txt"] = ("reviewed by " + "M" + "M").encode()


def ctl_lowercase_label(ctx):
    ctx.extra_files["fixtures/notes.txt"] = ("see " + "m" + "m_review notes").encode()


def ctl_quota_name(ctx):
    ctx.extra_files["fixtures/notes.txt"] = ("pinned by quota-" + "check-20261211T1450Z-" + "X.json").encode()


def ctl_private_path(ctx):
    ctx.extra_files["fixtures/notes.txt"] = ("evaluator in /sh" + "ared/x/t1rev").encode()


CONTROLS = [  # (name, mutation, checks that must fail, and only these)
    ("undo_floor_on_a_failed_entry", ctl_unfloor_failed_entry, ["agreement", "allowance_floor", "pins"]),
    ("halve_the_floor_coefficient", ctl_half_floor, ["agreement", "allowance_floor", "pins"]),
    ("floor_on_a_graph_not_patched", ctl_floor_unpatched_graph, ["allowance_floor", "pins"]),
    ("base_class_a_central_value_changed", ctl_central_value_changed, ["agreement", "base_pins", "central_values", "review_reproduced"]),
    ("base_class_b_value_changed", ctl_class_b_value_changed, ["base_pins"]),
    ("base_selection_allowance_changed", ctl_selection_allowance_changed, ["base_pins", "central_values", "review_reproduced"]),
    ("blind_value_tampered", ctl_blind_value_tampered, ["agreement", "pins", "review_reproduced"]),
    ("eps1_unmasked", ctl_eps1_unmasked, ["pins", "withheld"]),
    ("drop_a_graph", ctl_drop_graph, ["agreement", "allowance_floor", "central_values", "ids_cells", "pins"]),
    ("wrong_cell", ctl_wrong_cell, ["ids_cells", "pins"]),
    ("swap_stable_ids", ctl_swap_ids, ["central_values", "ids_cells", "pins"]),
    ("verdict_changed", ctl_verdict_changed, ["allowance_floor", "pins", "verdict"]),
    ("drop_untestable_disclosure", ctl_drop_untestable_disclosure, ["readme"]),
    ("directory_in_catalogue", ctl_catalogue_dir, ["catalogue"]),
    ("account_label_in_a_file", ctl_account_label, ["hygiene"]),
    ("lowercase_account_label_in_a_file", ctl_lowercase_label, ["hygiene"]),
    ("quota_receipt_name_in_a_file", ctl_quota_name, ["hygiene"]),
    ("private_path_in_a_file", ctl_private_path, ["hygiene"]),
]


def run_controls(base):
    res = {}
    for name, mut, want in CONTROLS:
        ctx = Ctx(clone=base)
        mut(ctx)
        out = run_checks(ctx)
        failed = sorted(k for k, v in out.items() if not v["pass"])
        res[name] = {"failed_checks": failed, "expected": want, "pass": want is not None and failed == sorted(want)}
    return res


def run():
    ctx = Ctx()
    checks = run_checks(ctx)
    controls = run_controls(ctx)
    return {"schema": "qqbar-heavy-bubble-chains-classA-independent/results/1",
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
        print("%-18s %s  (%s compared)" % (k, "PASS" if v["pass"] else "FAIL", v["compared"]))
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
