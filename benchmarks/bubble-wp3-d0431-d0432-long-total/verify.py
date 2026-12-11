#!/usr/bin/env python3
"""Standard-library verifier of the longitudinal and total parts of D0431 [gg-two_loop_born-1] (stable_id
46292b812a3fce8b5a9b3c601f152f4e) and D0432 [gg-two_loop_born-1] (f10370996c99ce337ad58cb5a0a86c46): the producer's route-A
values unchanged, allowances restated to the reviewer's supported allowance, under release conditions RL1-RL5 of the
independent review (sha256 5157282b...).

Run from a checkout or a clean `git archive` of the repository (no network, no private path, no third-party module):
    python3 -B -I verify.py            # all checks and negative controls; compares with results.json; exit code 0 = pass
    python3 -B -I verify.py --write    # regenerate results.json (release steward only)

Checks:
  manifest            sha256 of every package file against MANIFEST.sha256; no unlisted or missing file; the listed files are
                      exactly the provenance list plus README.md and verify.py
  pins                every shipped copy against the sha256 of its original (dispatch pins, the review's input pins and its
                      evidence manifest); the review record's own pins of the producer values, table, blind file and released metric
  identity_RL4        every graph, fixture key, catalogue title and README mention keyed by (stable_id, cell); the dashboard rows
                      at the parent commit (both partial, gg-two_loop_born-1); the same-name gg-two_loop_born-0 graphs
                      (cb625212..., 4966ea2d...) and the 4 n_l^0 partners (D0319, D0703, D0320, D0704) named as NOT included
  central_values      every shipped re, im and producer internal allowance equals the producer's values file, bit for bit
                      (metric, long, total; 2 graphs x 2 events x 4 charts x 4 components x 5 orders)
  metric_released     the producer metric equals the stage-1 released metric (benchmarks/bubble-insertions-massive-boxes-stage1/
                      results.json, sha256 dd303af5...) bit for bit; its released allowance ships unchanged
  sum_exact           metric + long == total exactly (0 ulp), Re and Im, in the shipped values
  cd_zeros_RL3        the 80 c_d entries of each of metric, long and total (and of the released metric) are exact zeros with
                      allowance 0
  allowance_RL1_RL2   the supported allowance recomputed from the shipped inputs with the pre-registered rule equals the table;
                      every shipped long/total allowance_supported >= A_supported (1 - 1e-9) on all 640 entries; the total
                      carries the released metric uncertainty (A_total >= |delta metric| + A_long); never the producer's floor
                      where the review found it understated
  transport_crit4     criterion 4: every shipped allowance of raw_mu=mt, exp_mu2=1, exp_mu=mt >= the |l|^k/k! transport of the
                      shipped raw_mu2=1 allowances (long and total)
  chart_transport     the values of the four charts are exp(l eps) transports of raw_mu2=1 (metric, long, total)
  review_comparison   the reviewer's blind longitudinal values against the shipped long (320 entries AGREE) and the released
                      metric + reviewer long against the shipped total (320 AGREE, within allowance), with the review's classes
  ward                Ward identity D0431^L = -D0449^L = -D0450^L/8, D0432^L = -D0443^L = -D0444^L/8 against the public nl0
                      partner rows (both events) and BUB54 (500 GeV, all charts), for the shipped producer values and the reviewer's
  catalogue           catalogue-entry.json lists only existing FILES of this package, unique ids, revision unset
  hygiene_RL5         no private path, user or host name, account label, quota-receipt name or e-mail in any package file; no
                      file of the producer's logs/ directory shipped
  readme              every stable id and required statement appears in README.md
Negative controls (in memory; each must make exactly its stated checks fail):
  understate_long_allowance, producer_floor_on_total, drop_metric_from_total_allowance, alter_one_long_value, metric_not_released,
  nonzero_c_d, bare_display_name_key, born0_stable_id, wrong_ward_partner, flip_reviewer_sign, producer_log_shipped,
  directory_in_catalogue
"""
import argparse
import copy
import gzip
import hashlib
import json
import math
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
CELL = "gg-two_loop_born-1"
ID = {"D0431": "46292b812a3fce8b5a9b3c601f152f4e", "D0432": "f10370996c99ce337ad58cb5a0a86c46"}
ID_BORN0 = {"D0431": "cb62521210c4013f408cfc81d8663dfc", "D0432": "4966ea2df41cc0c1479e37bc041e7e76"}
PARTNERS = {"D0431": [("D0319", "01c1e1ea70f7af2d4067b565e56f1418"), ("D0703", "57ccf34158ca719df0a82f0d95a0d600")],
            "D0432": [("D0320", "636b5add67c138bd5834ca55ef6fef60"), ("D0704", "0137a0e92db403ed5bf89548322655a8")]}
KEY = {g: f"{ID[g]}|{CELL}" for g in ID}
G = ["D0431", "D0432"]
EV = ["archived500", "authors1tev"]
CH = ["raw_mu2=1", "raw_mu=mt", "exp_mu2=1", "exp_mu=mt"]
CO = ["c_AB", "c_BA", "c_d", "full"]
OR = ["-3", "-2", "-1", "0", "1"]
EG = 0.5772156649015329
MOVE = "partial -> complete (release with label)"
SHA = {  # sha256 of the originals
    "producer_values": "ec3ac8978df7d48c7940852ffd3f5b40ebc03a1d4ca33a9b0bcce5e6d5da96c9",
    "producer_milestone": "0eb88f6e748ac441afe61de9fb6cb5207d9d0dbd8c09fc47b5fed297d4a18518",
    "independent_review": "5157282baa2cf971e325887a1650626bc9f34c581a72f850551ac1a10e0818bd",
    "supported_allowance_table": "868bf5d2179f20312c08848c58d4ac5585d5f1b31d10b648b811f12cc9e38879",
    "stage1_release_receipt": "5d42643769fa37785286aab765fece8ab96e976671e55e8f9dc8284dd4f3004a",
    "released_stage1_results": "dd303af5369557182006126babae5ec92fda3498988416222e515f1a4ccc1b29",
    "nl0_evaluations": "2e5ed59dc6d19bea8dcc76ffd9c9c917f6538e98f7ae397958a706355bace9ba",
    "bub54_values": "bf0c49b6b4033f0ae982a8ecc9f08b7163f7b74d098a33e5d20ab06871f961bd",
    "archived_point": "f249cecbe396fc8ea5c21a370212d905454248e3c20ebdad923048280001ff1b",
    "authors1tev_point": "12dc7cab48c4503f71704a456d2b8dc247d90baf7f985b815b3c431f66e0ffa7",
    "blind": "9db6a67b62529232dcea19ee296e64891bda413dbc8db574a8724b3bd108c4d5",
}
SRC = {"producer_values": "fixtures/inputs/producer-values.json.gz", "released_stage1_results": "fixtures/inputs/released-stage1-results.json.gz",
       "nl0_evaluations": "fixtures/inputs/nl0-evaluations.json.gz", "bub54_values": "fixtures/inputs/bub54-values.json.gz",
       "archived_point": "fixtures/inputs/archived-point.json", "authors1tev_point": "fixtures/inputs/authors1tev-point.json",
       "independent_review": "fixtures/records/independent-review.redacted.json.gz",
       "producer_milestone": "fixtures/records/producer-milestone.redacted.json.gz",
       "stage1_release_receipt": "fixtures/records/stage1-release-receipt.json",
       "supported_allowance_table": "fixtures/review/evidence/supported_allowance_table.redacted.json.gz",
       "blind": "fixtures/review/blind/mine_long_frozen.redacted.json", "se_s": "fixtures/review/evidence/se_s_mine.json"}
README_STATEMENTS = [
    "46292b812a3fce8b5a9b3c601f152f4e", "f10370996c99ce337ad58cb5a0a86c46", "cb62521210c4013f408cfc81d8663dfc",
    "4966ea2df41cc0c1479e37bc041e7e76", "01c1e1ea70f7af2d4067b565e56f1418", "57ccf34158ca719df0a82f0d95a0d600",
    "636b5add67c138bd5834ca55ef6fef60", "0137a0e92db403ed5bf89548322655a8", "RL1", "RL2", "RL3", "RL4", "RL5",
    "allowance_supported", "A_supported", "criterion-4", "0 ulp", "c_d", "Ward", "D0449", "D0450", "D0443", "D0444", "BUB54",
    "not_started", MOVE, "different graphs", "NOT included", "logs/", "5157282b", "868bf5d2", "dd303af5", "438",
    "Claude Opus 5.5, fresh context, independent account", "python3 -B -I verify.py", "gauge-dependent", "catalogue-entry.json",
]
_L = "|".join(a + a for a in "CJOQLHAEPFGNIKBMD")
PRIV_RE = re.compile(("/sh" + "ared/|/ho" + "me/|/com" + "mon/|/t" + "mp/|/n" + "ix/|~" + "/|claude-acc" + "ount|"
                      "native-camp" + "aign|chec" + "ks/|quota-ch" + "eck|wck" + "ey|licen[cs]e.?key|"
                      "(?<![A-Za-z0-9_])q" + "q(?=-review|long|-wp3|-2026)|"
                      "(?<![A-Za-z0-9])(" + _L + "|Ne" + "on)(?![A-Za-z0-9])|\\x40[A-Za-z]").encode())
SUFFIX_RE = re.compile(rb"-([A-Za-z0-9]{8})\b")
# the user and host names are checked by sha256 so that neither ships in this file (both are 8 lower-case letters)
NAME_SHA = {"c1122c588e9dfb7bbf72185c2c46ef2215a6c7a94c490e7b3f6b177acb9abedc", "f14cf9b862c9f0dc4f85d607dd0c97b3a987fe1e6b217167344a92f71852c1f0"}
WORD8_RE = re.compile(rb"[a-z]{8}")
# a graph name must be qualified by its cell ("D0431 [gg-two_loop_born-1]", also "D0431/D0432 [gg-two_loop_born-1]"); the dashboard
# row field "name" (stored next to its graph_id) is exempt
BARE_RE = re.compile(r"(?<![A-Za-z0-9])(D0431|D0432|D0319|D0320|D0703|D0704)(?![0-9])(?!(/D0\d{3})* \[gg-two_loop_born-[01]\])")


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
    b = (HERE / rel).read_bytes()
    return gzip.decompress(b) if rel.endswith(".gz") else b


class Ctx:
    def __init__(self):
        self.prov = json.loads(raw("fixtures/provenance.json.gz"))
        self.vals = json.loads(raw("fixtures/release-values.json.gz"))["graphs"]
        self.graphs = json.loads(raw("fixtures/graphs.json"))
        self.catalogue = json.loads(raw("catalogue-entry.json"))
        self.copies = {rel: (HERE / rel).read_bytes() for rel in self.prov["shipped_copies"]}
        self.j = {}
        for k, rel in SRC.items():
            d = json.loads(raw(rel))
            self.j[k] = d["content"] if rel in self.prov["shipped_copies"] and self.prov["shipped_copies"][rel]["how"] == "redacted" else d
        self.P = self.j["producer_values"]["graphs"]
        self.REL = self.j["released_stage1_results"]["graphs"]
        self.M = self.j["blind"]["graphs"]
        self.MT = {"archived500": float(self.j["archived_point"]["mt_GeV"]), "authors1tev": float(self.j["authors1tev_point"]["mt_GeV"])}
        self.ward_pairs = {"D0431": ("D0449", "D0450"), "D0432": ("D0443", "D0444")}
        self.extra_files = {}
        self.key = dict(KEY)

    def v(self, g, ev, ch, co, part, o):
        return self.vals[self.key[g]]["values"][ev][ch][co][part][o]


def cx(e):
    return complex(e["re"], e["im"])


def ell(ctx, ev, ch):
    lm = 2 * math.log(ctx.MT[ev] ** 2)
    return {"raw_mu2=1": 0.0, "raw_mu=mt": lm, "exp_mu2=1": 2 * EG, "exp_mu=mt": lm + 2 * EG}[ch]


def transport_abs(a_raw, l):
    out = []
    for n in range(5):
        s, f = 0.0, 1.0
        for k in range(n + 1):
            if k:
                f *= abs(l) / k
            s += f * a_raw[n - k]
        out.append(s)
    return out


def classify(d, S, n):
    if S == 0:
        return "AGREE" if d == 0 else "FAIL"
    r = d / S
    if n <= 0:
        return "AGREE" if r <= 1e-9 else ("FAIL" if r > 1e-6 else "MARGINAL")
    return "AGREE" if r <= 1e-8 else ("FAIL" if r > 1e-5 else "MARGINAL")


def tol(S, n):
    return (1e-9 if n <= 0 else 1e-8) * S


def iter_entries():
    for g in G:
        for ev in EV:
            for ch in CH:
                for co in CO:
                    for o in OR:
                        yield g, ev, ch, co, o


# ============================================================================================ checks
def check_manifest(ctx, out):
    lines = (HERE / "MANIFEST.sha256").read_text().splitlines()
    listed = {ln.split("  ", 1)[1]: ln.split("  ", 1)[0] for ln in lines if ln.strip()}
    files = {str(p.relative_to(HERE)) for p in HERE.rglob("*") if p.is_file() and "__pycache__" not in p.parts}
    files -= {"MANIFEST.sha256", "results.json"}
    mism = sorted(k for k, h in listed.items() if (HERE / k).is_file() and sha((HERE / k).read_bytes()) != h)
    unl, miss = sorted(files - set(listed)), sorted(set(listed) - files)
    odd = sorted(set(listed) ^ (set(ctx.prov["files_sha256"]) | {"fixtures/provenance.json.gz", "README.md", "verify.py"}))
    out["manifest"] = {"pass": not (mism or unl or miss or odd), "compared": len(listed),
                       "measured": {"files": len(listed), "mismatches": mism, "unlisted": unl, "missing": miss, "not_in_provenance_list": odd}}


def check_pins(ctx, out):
    bad, n = [], 0
    for rel, info in sorted(ctx.prov["shipped_copies"].items()):
        b = ctx.copies[rel]
        n += 1
        if info["how"].startswith("byte-exact"):
            content = b if info["how"] == "byte-exact (the original gzip file)" else (gzip.decompress(b) if rel.endswith(".gz") else b)
            if sha(content) != info["sha256_of_original"]:
                bad.append(rel)
        elif rel.endswith((".json", ".json.gz")):
            w = json.loads(gzip.decompress(b) if rel.endswith(".gz") else b)
            if w["source_file"]["sha256"] != info["sha256_of_original"] or w["source_file"]["file"] != info["source"]:
                bad.append(rel + " (wrapper)")
        else:
            t = b.decode("utf-8", "replace").split("\n", 3)
            if info["sha256_of_original"] not in "\n".join(t[:3]):
                bad.append(rel + " (header)")
    for k, rel in SRC.items():
        if k != "se_s" and ctx.prov["shipped_copies"][rel]["sha256_of_original"] != SHA[k]:
            bad.append(("pin", k))
    rv = ctx.j["independent_review"]
    I = rv["inputs"]
    if (I["producer_values"]["sha256"] != SHA["producer_values"] or I["producer_milestone"]["sha256"] != SHA["producer_milestone"]
            or I["stage1_release_receipt"]["sha256"] != SHA["stage1_release_receipt"] or I["released_metric"]["sha256"] != SHA["released_stage1_results"]
            or I["public_ward_targets"]["nl0 evaluations"]["sha256"] != SHA["nl0_evaluations"]
            or I["public_ward_targets"]["BUB54 values"]["sha256"] != SHA["bub54_values"]
            or I["events"]["archived500"] != SHA["archived_point"] or I["events"]["authors1tev"] != SHA["authors1tev_point"]
            or rv["supported_allowance"]["table_sha256"] != SHA["supported_allowance_table"] or rv["blind"]["sha256"] != SHA["blind"]):
        bad.append("review record pins")
    for rel, h in ctx.prov["files_sha256"].items():
        if sha(raw(rel) if not rel.endswith("bub54-values.json.gz") else (HERE / rel).read_bytes()) != h:
            bad.append(("file", rel))
    out["pins"] = {"pass": not bad, "compared": 2 * n + len(SRC) + 10 + len(ctx.prov["files_sha256"]),
                   "measured": {"shipped_copies": n, "byte_exact": sum(v["how"].startswith("byte-exact") for v in ctx.prov["shipped_copies"].values()),
                                "redacted": sum(v["how"] == "redacted" for v in ctx.prov["shipped_copies"].values()), "failures": bad}}


def strings(x):
    if isinstance(x, str):
        yield x
    elif isinstance(x, dict):
        for k, v in x.items():
            yield k
            if k != "name":
                yield from strings(v)
    elif isinstance(x, list):
        for v in x:
            yield from strings(v)


def check_identity(ctx, out):
    bad = []
    if sorted(ctx.vals) != sorted(KEY.values()):
        bad.append(("release-value keys", sorted(ctx.vals)))
    gl = {(x["stable_id"], x["cell"]): x for x in ctx.graphs["graphs"]}
    if sorted(gl) != sorted((ID[g], CELL) for g in G):
        bad.append("graph keys")
    for g in G:
        v = ctx.vals.get(KEY[g], {})
        if v.get("stable_id") != ID[g] or v.get("cell") != CELL or v.get("display_name") != f"{g} [{CELL}]":
            bad.append((g, "release-value identity"))
        x = gl.get((ID[g], CELL))
        if x is None:
            continue
        d = x["dashboard_row_at_parent"]
        if x["display_name"] != f"{g} [{CELL}]" or d["graph_id"] != ID[g] or d["name"] != g or d["status"] != "partial" \
                or x["dashboard_move"] != MOVE:
            bad.append((g, "dashboard"))
        o = x["same_display_name_other_graph"]
        if (o["stable_id"] != ID_BORN0[g] or o["cell"] != "gg-two_loop_born-0" or o["dashboard_row_at_parent"]["graph_id"] != ID_BORN0[g]
                or o["dashboard_row_at_parent"]["status"] != "not_started" or "NOT touched" not in o["note"]):
            bad.append((g, "born-0 same-name graph"))
        ps = x["n_l0_partners_not_included"]
        if [(p["display_name"], p["stable_id"]) for p in ps] != [(f"{n} [gg-two_loop_born-0]", i) for n, i in PARTNERS[g]] or \
                any(p["dashboard_row_at_parent"]["status"] != "not_started" or p["cell"] != "gg-two_loop_born-0"
                    or "NOT included" not in p["note"] for p in ps):
            bad.append((g, "partners"))
        if ctx.REL[f"{g} [{CELL}]"]["graph_id"] != ID[g]:
            bad.append((g, "stage-1 graph_id"))
    if set(ID.values()) & set(ID_BORN0.values()) or any(i in json.dumps(ctx.vals) for i in ID_BORN0.values()):
        bad.append("born-0 id in the release values")
    for e in ctx.j["supported_allowance_table"]["entries"]:
        if e["stable_id"] != ID[e["graph"]] or e["cell"] != CELL:
            bad.append(("table identity", e["graph"]))
            break
    bare = []
    for name, obj in (("graphs.json", ctx.graphs), ("release-values", {k: {kk: vv for kk, vv in v.items() if kk != "values"} for k, v in ctx.vals.items()}),
                      ("catalogue", ctx.catalogue)):
        bare += [(name, s[:60]) for s in strings(obj) if BARE_RE.search(s)]
    bare += [("README.md", m.group(0)) for m in BARE_RE.finditer((HERE / "README.md").read_text())]
    out["identity_RL4"] = {"pass": not bad and not bare, "compared": 40 + len(bare),
                           "measured": {"keys": sorted(ctx.vals), "bare_display_names": bare[:10], "failures": bad}}


def check_central_values(ctx, out):
    bad, n = [], 0
    for g, ev, ch, co, o in iter_entries():
        for part in ("metric", "long", "total"):
            p = ctx.P[g]["events"][ev][ch][co][part][o]
            s = ctx.v(g, ev, ch, co, part, o)
            n += 1
            if s["re"] != p["re"] or s["im"] != p["im"] or s["allowance_internal_producer"] != p["allowance_internal"]:
                bad.append((g, ev, ch, co, part, o))
    if sorted(ctx.P) != G or any(ctx.P[g]["cell"] != CELL for g in G):
        bad.append("producer file graphs")
    out["central_values"] = {"pass": not bad, "compared": n, "measured": {"entries": n, "failures": bad[:20]}}


def check_metric_released(ctx, out):
    bad, n = [], 0
    for g, ev, ch, co, o in iter_entries():
        r = ctx.REL[f"{g} [{CELL}]"]["values"][ev][ch][co]["metric"][o]
        p = ctx.P[g]["events"][ev][ch][co]["metric"][o]
        s = ctx.v(g, ev, ch, co, "metric", o)
        n += 1
        if r[0] != p["re"] or r[1] != p["im"] or s["allowance_released_stage1"] != [r[2], r[3]]:
            bad.append((g, ev, ch, co, o))
    for g in G:
        x = ctx.REL[f"{g} [{CELL}]"]
        if x["parts_released"] != ["metric"] or sorted(x["not_released"]) != ["long", "total"]:
            bad.append((g, "stage-1 scope"))
    out["metric_released"] = {"pass": not bad, "compared": n, "measured": {"entries": n, "bitwise_mismatches": bad[:20]}}


def check_sum_exact(ctx, out):
    bad, n = [], 0
    for g, ev, ch, co, o in iter_entries():
        m, l, t = (ctx.v(g, ev, ch, co, p, o) for p in ("metric", "long", "total"))
        for c in ("re", "im"):
            n += 1
            if m[c] + l[c] != t[c]:
                bad.append((g, ev, ch, co, o, c))
    out["sum_exact"] = {"pass": not bad, "compared": n, "measured": {"comparisons": n, "nonzero_ulp": bad[:20]}}


def check_cd_zeros(ctx, out):
    bad, n = [], 0
    for g, ev, ch, co, o in iter_entries():
        if co != "c_d":
            continue
        for part in ("metric", "long", "total"):
            s = ctx.v(g, ev, ch, co, part, o)
            n += 1
            al = s.get("allowance_supported", 0.0) if part != "metric" else max(s["allowance_released_stage1"])
            if s["re"] != 0.0 or s["im"] != 0.0 or al != 0.0 or s["allowance_internal_producer"] != 0.0:
                bad.append((g, ev, ch, part, o))
        r = ctx.REL[f"{g} [{CELL}]"]["values"][ev][ch][co]["metric"][o]
        n += 1
        if r[0] != 0.0 or r[1] != 0.0:
            bad.append((g, ev, ch, "released metric", o))
    out["cd_zeros_RL3"] = {"pass": not bad and n == 320, "compared": n,
                           "measured": {"c_d_entries": n, "per_part": n // 4, "nonzero": bad[:20]}}


def recompute_allowances(ctx):
    """the pre-registered rule (review prereg section 4 C4), from the shipped inputs"""
    A = {}
    for g in G:
        for ev in EV:
            for co in CO:
                A_long_raw = A_tot_raw = None
                for ch in CH:
                    l = ell(ctx, ev, ch)
                    P = ctx.P[g]["events"][ev][ch][co]
                    Mv = ctx.M[g][ev][ch][co]
                    S = max(max(abs(cx(P["long"][o])) for o in OR[1:]), max(abs(complex(*Mv[i][:2])) for i in range(1, 5)))
                    ST = max(abs(cx(P["total"][o])) for o in OR[1:])
                    dl, ul, aPl, dt, aPt, Amet = [], [], [], [], [], []
                    for i, o in enumerate(OR):
                        pv, mv = cx(P["long"][o]), complex(*Mv[i][:2])
                        r = ctx.REL[f"{g} [{CELL}]"]["values"][ev][ch][co]["metric"][o]
                        dl.append(abs(pv - mv)); ul.append(Mv[i][2]); aPl.append(P["long"][o]["allowance_internal"])
                        dt.append(abs(cx(P["total"][o]) - (complex(r[0], r[1]) + mv))); aPt.append(P["total"][o]["allowance_internal"])
                        Amet.append(math.hypot(r[2], r[3]))
                    if co == "c_d":
                        A_long, A_tot = [0.0] * 5, [0.0] * 5
                    elif ch == "raw_mu2=1":
                        A_long = [max(aPl[i], dl[i] + ul[i]) for i in range(5)]
                        A_tot = [max(aPt[i], Amet[i] + A_long[i], dt[i] + ul[i]) for i in range(5)]
                        A_long_raw, A_tot_raw = A_long, A_tot
                    else:
                        T, TT = transport_abs(A_long_raw, l), transport_abs(A_tot_raw, l)
                        A_long = [max(aPl[i], dl[i] + ul[i], T[i]) for i in range(5)]
                        A_tot = [max(aPt[i], Amet[i] + A_long[i], dt[i] + ul[i], TT[i]) for i in range(5)]
                    for i, o in enumerate(OR):
                        A[(g, ev, ch, co, "long", o)] = (A_long[i], aPl[i], S, Amet[i])
                        A[(g, ev, ch, co, "total", o)] = (A_tot[i], aPt[i], ST, Amet[i])
    return A


def check_allowance(ctx, out):
    bad, n, raised, worst_factor, table_diff = [], 0, 0, 0.0, 0.0
    A = recompute_allowances(ctx)
    T = {(e["graph"], e["event"], e["chart"], e["component"], e["part"], str(e["order"])): e for e in ctx.j["supported_allowance_table"]["entries"]}
    if len(T) != 640 or set(T) != set(A):
        bad.append(("table keys", len(T)))
    for k, (a, aP, S, amet) in sorted(A.items()):
        g, ev, ch, co, part, o = k
        t = T.get(k)
        s = ctx.v(g, ev, ch, co, part, o)["allowance_supported"]
        n += 1
        if t is None or t["a_P"] != aP:
            bad.append((k, "table"))
            continue
        table_diff = max(table_diff, abs(t["A_supported"] - a) / a if a else abs(t["A_supported"]))
        if abs(t["A_supported"] - a) > 1e-12 * a:
            bad.append((k, "recomputed A differs from the table"))
        if not s >= a * (1 - 1e-9) or not s >= t["A_supported"] * (1 - 1e-9) or s < aP:
            bad.append((k, "allowance below A_supported"))
        if co != "c_d" and part == "total":
            al = ctx.v(g, ev, ch, co, "long", o)["allowance_supported"]
            if not s >= (amet + al) * (1 - 1e-9):
                bad.append((k, "total does not carry the released metric allowance"))
        if a > aP * (1 + 1e-12) and a > 0:
            raised += 1
            worst_factor = max(worst_factor, a / aP)
            if s <= aP:
                bad.append((k, "producer floor shipped"))
    if raised != 438:
        bad.append(("raised", raised))
    out["allowance_RL1_RL2"] = {"pass": not bad, "compared": 3 * n,
                                "measured": {"entries": n, "raised_above_producer_internal": raised, "worst_factor_A_over_a_P": worst_factor,
                                             "max_rel_table_vs_recomputed": table_diff, "tolerance": "shipped >= A_supported (1 - 1e-9)",
                                             "failures": bad[:20]}}


def check_transport_crit4(ctx, out):
    bad, n = [], 0
    for g in G:
        for ev in EV:
            for co in CO:
                for part in ("long", "total"):
                    araw = [ctx.v(g, ev, "raw_mu2=1", co, part, o)["allowance_supported"] for o in OR]
                    for ch in CH[1:]:
                        T = transport_abs(araw, ell(ctx, ev, ch))
                        for i, o in enumerate(OR):
                            n += 1
                            if not ctx.v(g, ev, ch, co, part, o)["allowance_supported"] >= T[i] * (1 - 1e-9):
                                bad.append((g, ev, ch, co, part, o))
    out["transport_crit4"] = {"pass": not bad, "compared": n, "measured": {"entries": n, "failures": bad[:20]}}


def check_chart_transport(ctx, out):
    bad, worst, at, n = [], 0.0, None, 0
    for g in G:
        for ev in EV:
            for co in CO:
                for part in ("metric", "long", "total"):
                    base = [cx(ctx.v(g, ev, "raw_mu2=1", co, part, o)) for o in OR]
                    S = max(abs(z) for z in base[1:])
                    for ch in CH[1:]:
                        l = ell(ctx, ev, ch)
                        for i, o in enumerate(OR):
                            pred = sum(l ** k / math.factorial(k) * base[i - k] for k in range(i + 1))
                            d = abs(pred - cx(ctx.v(g, ev, ch, co, part, o)))
                            n += 1
                            r = d / S if S else (0.0 if d == 0 else math.inf)
                            if r > worst:
                                worst, at = r, [g, ev, ch, co, part, int(o)]
                            if r > (1e-12 if int(o) <= 0 else 1e-11):
                                bad.append((g, ev, ch, co, part, o))
    out["chart_transport"] = {"pass": not bad, "compared": n,
                              "measured": {"worst_over_S": worst, "at": at, "tolerance": "1e-12 S (eps^-3..0), 1e-11 S (eps^1); S = max |raw_mu2=1| over eps^-2..1",
                                           "failures": bad[:20]}}


def check_review_comparison(ctx, out):
    bad = []
    cl, ct = {}, {}
    worst_l, worst_t, nl, nt = 0.0, 0.0, 0, 0
    A = recompute_allowances(ctx)
    for g in G:
        for ev in EV:
            for ch in CH:
                for co in CO:
                    P = ctx.P[g]["events"][ev][ch][co]
                    Mv = ctx.M[g][ev][ch][co]
                    S = max(max(abs(cx(ctx.v(g, ev, ch, co, "long", o))) for o in OR[1:]), max(abs(complex(*Mv[i][:2])) for i in range(1, 5)))
                    ST = max(abs(cx(ctx.v(g, ev, ch, co, "total", o))) for o in OR[1:])
                    for i, o in enumerate(OR):
                        n = int(o)
                        mv, u = complex(*Mv[i][:2]), Mv[i][2]
                        d = abs(cx(ctx.v(g, ev, ch, co, "long", o)) - mv)
                        c = classify(d, S, n)
                        cl[c] = cl.get(c, 0) + 1
                        nl += 1
                        worst_l = max(worst_l, d / S if S else 0.0)
                        r = ctx.REL[f"{g} [{CELL}]"]["values"][ev][ch][co]["metric"][o]
                        dt = abs(cx(ctx.v(g, ev, ch, co, "total", o)) - (complex(r[0], r[1]) + mv))
                        c2 = classify(dt, ST, n) if co != "c_d" else ("AGREE" if dt == 0 else "FAIL")
                        ok = dt <= math.hypot(r[2], r[3]) + u + tol(ST, n) if co != "c_d" else dt == 0
                        ct[c2] = ct.get(c2, 0) + 1
                        nt += 1
                        worst_t = max(worst_t, dt / ST if ST else 0.0)
                        if c != "AGREE" or c2 != "AGREE" or not ok:
                            bad.append((g, ev, ch, co, o))
                        if d > ctx.v(g, ev, ch, co, "long", o)["allowance_supported"] * (1 + 1e-9) + 1e-300:
                            bad.append((g, ev, ch, co, o, "long difference above allowance_supported"))
    rv = ctx.j["independent_review"]
    if rv["comparison_long"]["classes"] != {"AGREE": 320} or rv["comparison_total_vs_released_metric_plus_my_long"]["classes"] != {"AGREE": 320}:
        bad.append("review classes")
    if any(rv["verdicts"][f"{g} [{CELL}]"]["verdict"] != "release-after-allowance-fix" for g in G):
        bad.append("review verdict")
    out["review_comparison"] = {"pass": not bad and cl == {"AGREE": 320} and ct == {"AGREE": 320}, "compared": nl + nt + 3,
                                "measured": {"long_classes": cl, "total_classes": ct, "worst_long_diff_over_S": worst_l,
                                             "worst_total_diff_over_S": worst_t, "failures": bad[:20]}}


def ward_rows(ctx):
    NL = ctx.j["nl0_evaluations"]["partners"]
    BUB = ctx.j["bub54_values"]["graphs"]
    SEm = ctx.j["se_s"]
    res = []
    for g in G:
        vg, se = ctx.ward_pairs[g]
        for ev in EV:
            targets = {}
            for src in ("E2_central", "B_central"):
                e = NL["gg:" + vg]["events"][ev][src]["long"]
                targets["-Vg^L %s nl0 %s" % (vg, src)] = ([-complex(*e.get(o, (0.0, 0.0))) for o in OR], [0.0] * 5)
            for src in ("SE2F1", "E2_central", "B_central"):
                e = NL["gg:" + se]["events"][ev][src]["long"]
                targets["-SE^L/8 %s nl0 %s" % (se, src)] = ([-complex(*e.get(o, (0.0, 0.0))) / 8 for o in OR], [0.0] * 5)
            e = SEm[se + " " + ev]["long"]
            targets["-SE^L/8 %s reviewer (same code, identity)" % se] = ([-complex(*z) / 8 for z in e], [0.0] * 5)
            for ch in (CH if ev == "archived500" else ["raw_mu2=1"]):
                tg = dict(targets) if ch == "raw_mu2=1" else {}
                if ev == "archived500":
                    b = BUB[vg]["charts"][ch]["long"]
                    tg["-Vg^L %s BUB54 public" % vg] = ([-complex(b[o][0], b[o][1]) for o in OR], [math.hypot(b[o][2], b[o][3]) for o in OR])
                mine = [complex(*ctx.M[g][ev][ch]["full"][i][:2]) for i in range(5)]
                uR = [ctx.M[g][ev][ch]["full"][i][2] for i in range(5)]
                prod = [cx(ctx.v(g, ev, ch, "full", "long", o)) for o in OR]
                for name, (t, dt) in tg.items():
                    S = max(abs(x) for x in t[1:])
                    for who, vals in (("producer (shipped)", prod), ("reviewer", mine)):
                        worst, ok = 0.0, True
                        for i, o in enumerate(OR):
                            n = int(o)
                            d = abs(vals[i] - t[i])
                            thr = max(tol(S, n), dt[i] + (uR[i] if who == "reviewer" else 0.0))
                            if n >= -2:
                                worst = max(worst, d / S)
                                ok = ok and d <= thr
                        res.append({"graph": f"{g} [{CELL}]", "event": ev, "chart": ch, "target": name, "who": who,
                                    "worst_diff_over_S_eps-2..1": worst, "PASS": ok})
    return res


def check_ward(ctx, out):
    rows = ward_rows(ctx)
    fail = [(r["graph"], r["event"], r["chart"], r["target"], r["who"]) for r in rows if not r["PASS"]]
    prod = [r for r in rows if r["who"].startswith("producer")]
    out["ward"] = {"pass": not fail and len(rows) == 64 and ctx.j["independent_review"]["ward_identity"]["all_pass"] is True,
                   "compared": len(rows),
                   "measured": {"rows": len(rows), "producer_rows": len(prod),
                                "worst_producer_diff_over_S": max(r["worst_diff_over_S_eps-2..1"] for r in prod),
                                "worst_reviewer_diff_over_S": max(r["worst_diff_over_S_eps-2..1"] for r in rows if r["who"] == "reviewer"),
                                "relations": "D0431^L = -D0449^L = -D0450^L/8; D0432^L = -D0443^L = -D0444^L/8 (gg-two_loop_born-1 graphs; "
                                             "targets from the public nl0 and BUB54 packages)",
                                "failures": fail[:20]}}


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
    for need in ("README.md", "results.json", "verify.py"):
        if pref + need not in [s["path"] for s in srcs]:
            bad.append(f"missing {need}")
    out["catalogue"] = {"pass": not bad, "compared": len(srcs),
                        "measured": {"rule": "every source path is an existing FILE of this package (dashboard generation accepts blobs only), "
                                             "unique ids, revision left to the dashboard steward", "sources": len(srcs), "failures": bad}}


def package_texts(ctx):
    for p in sorted(HERE.rglob("*")):
        if p.is_file() and "__pycache__" not in p.parts and p.name != "results.json":
            b = p.read_bytes()
            yield str(p.relative_to(HERE)), gzip.decompress(b) if p.name.endswith(".gz") else b
    for rel, b in ctx.extra_files.items():
        yield rel, b


def check_hygiene(ctx, out):
    names = [n for n, _ in package_texts(ctx)]
    bad = sorted({n for n, b in package_texts(ctx) if private(b)})
    logs = sorted(n for n in names if "/logs/" in "/" + n or n.endswith(".log"))
    logs += sorted(r for r, v in ctx.prov["shipped_copies"].items() if v["source"].startswith("<producer directory>/logs"))
    nots = [k for k in ctx.prov["not_shipped"] if k.startswith("<producer directory>/logs/")]
    out["hygiene_RL5"] = {"pass": not bad and not logs and len(nots) == 1, "compared": len(names) + 1,
                          "measured": {"files_with_private_strings": bad, "producer_log_files_shipped": logs, "logs_listed_as_not_shipped": nots}}


def check_readme(ctx, out):
    t = (HERE / "README.md").read_text()
    miss = [s for s in README_STATEMENTS if s not in t]
    out["readme"] = {"pass": not miss, "compared": len(README_STATEMENTS), "measured": {"missing": miss}}


CHECKS = [check_manifest, check_pins, check_identity, check_central_values, check_metric_released, check_sum_exact, check_cd_zeros,
          check_allowance, check_transport_crit4, check_chart_transport, check_review_comparison, check_ward, check_catalogue,
          check_hygiene, check_readme]
NAMES = {"check_identity": "identity_RL4", "check_cd_zeros": "cd_zeros_RL3", "check_allowance": "allowance_RL1_RL2",
         "check_hygiene": "hygiene_RL5"}


def run_checks(ctx):
    out = {}
    for c in CHECKS:
        try:
            c(ctx, out)
        except Exception as exc:  # a mutated input that breaks a check counts as that check failing
            out[NAMES.get(c.__name__, c.__name__[6:])] = {"pass": False, "compared": 0, "measured": {"exception": repr(exc)[:200]}}
    return out


# ============================================================================================ negative controls
def ctl_understate_long(ctx):
    e = ctx.v("D0432", "authors1tev", "exp_mu=mt", "c_AB", "long", "1")
    e["allowance_supported"] = e["allowance_internal_producer"]


def ctl_floor_total(ctx):
    for o in OR:
        e = ctx.v("D0431", "archived500", "raw_mu2=1", "full", "total", o)
        e["allowance_supported"] = e["allowance_internal_producer"]


def ctl_drop_metric(ctx):
    e = ctx.v("D0431", "authors1tev", "raw_mu=mt", "c_BA", "total", "0")
    e["allowance_supported"] = ctx.v("D0431", "authors1tev", "raw_mu=mt", "c_BA", "long", "0")["allowance_supported"]


def ctl_alter_long(ctx):  # the smallest upward change of one long value that changes metric + long
    m, e, t = (ctx.v("D0431", "archived500", "exp_mu2=1", "c_AB", p, "0") for p in ("metric", "long", "total"))
    while m["re"] + e["re"] == t["re"]:
        e["re"] = math.nextafter(e["re"], math.inf)


def ctl_metric_not_released(ctx):
    r = ctx.REL[f"D0432 [{CELL}]"]["values"]["archived500"]["raw_mu2=1"]["c_BA"]["metric"]["-1"]
    r[0] = math.nextafter(r[0], math.inf)


def ctl_nonzero_cd(ctx):
    ctx.v("D0432", "archived500", "raw_mu=mt", "c_d", "long", "0")["re"] = 1e-30


def ctl_bare_key(ctx):
    ctx.vals["D0431"] = ctx.vals.pop(KEY["D0431"])
    ctx.key["D0431"] = "D0431"


def ctl_born0_id(ctx):
    next(x for x in ctx.graphs["graphs"] if x["stable_id"] == ID["D0432"])["stable_id"] = ID_BORN0["D0432"]


def ctl_wrong_ward(ctx):
    ctx.ward_pairs = {"D0431": ("D0443", "D0444"), "D0432": ("D0449", "D0450")}


def ctl_flip_reviewer(ctx):
    for ev in EV:
        for ch in CH:
            for co in CO:
                ctx.M["D0431"][ev][ch][co] = [[-z[0], -z[1], z[2]] for z in ctx.M["D0431"][ev][ch][co]]


def ctl_log_shipped(ctx):
    ctx.extra_files["fixtures/producer/logs/run-D0432.log"] = ("reading /sh" + "ared/<user>/runs").encode()


def ctl_catalogue_dir(ctx):
    ctx.catalogue["sources"].append({"id": "x-fixtures", "title": "x", "path": "benchmarks/" + HERE.name + "/fixtures", "revision": None})


CONTROLS = [  # (name, mutation, checks that must fail, and only these)
    ("understate_long_allowance", ctl_understate_long, ["allowance_RL1_RL2", "transport_crit4"]),
    ("producer_floor_on_total", ctl_floor_total, ["allowance_RL1_RL2"]),
    ("drop_metric_from_total_allowance", ctl_drop_metric, ["allowance_RL1_RL2", "transport_crit4"]),
    ("alter_one_long_value", ctl_alter_long, ["central_values", "sum_exact"]),
    ("metric_not_released", ctl_metric_not_released, ["metric_released"]),
    ("nonzero_c_d", ctl_nonzero_cd, ["cd_zeros_RL3", "central_values", "chart_transport", "review_comparison", "sum_exact"]),
    ("bare_display_name_key", ctl_bare_key, ["identity_RL4"]),
    ("born0_stable_id", ctl_born0_id, ["identity_RL4"]),
    ("wrong_ward_partner", ctl_wrong_ward, ["ward"]),
    ("flip_reviewer_sign", ctl_flip_reviewer, ["allowance_RL1_RL2", "review_comparison", "ward"]),
    ("producer_log_shipped", ctl_log_shipped, ["hygiene_RL5"]),
    ("directory_in_catalogue", ctl_catalogue_dir, ["catalogue"]),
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
    return {"schema": "bubble-wp3-d0431-d0432-long-total/results/1",
            "graphs": {f"{g} [{CELL}]": {"stable_id": ID[g], "cell": CELL} for g in G},
            "release_conditions": {"RL1": ["allowance_RL1_RL2", "transport_crit4"], "RL2": ["allowance_RL1_RL2"], "RL3": ["cd_zeros_RL3"],
                                   "RL4": ["identity_RL4"], "RL5": ["hygiene_RL5"]},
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
        print("control %-34s %s  fails: %s" % (k, "ok" if v["pass"] else "NOT AS REQUIRED", ", ".join(v["failed_checks"])))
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
