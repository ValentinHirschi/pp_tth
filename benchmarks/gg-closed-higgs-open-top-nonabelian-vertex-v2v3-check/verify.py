#!/usr/bin/env python3
"""Verifier for the independent numerical check of the Class C V2 and V3 routes (standard library only).

    python -B verify.py               # every gate, and results.json rebuilt byte for byte
    python -B verify.py --mutations   # additionally: every corruption must be refused by a gate that passes unmutated
    python -B verify.py --write       # maintainer: rewrite results.json

Reads only this package and pinned public files of this checkout (sha256-checked).  No mpmath, numpy, network or
private path; all comparisons in 60-digit decimal arithmetic.  The heavy computations live in reviewer/src (frozen
review, mpmath) and check/ (release-added, mpmath); replay.sh reruns them out of tree.
"""
import argparse
import copy
import gzip
import hashlib
import json
import re
import sys
from decimal import Decimal as D, getcontext
from fractions import Fraction
from pathlib import Path

getcontext().prec = 60
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
C = "benchmarks/gg-closed-higgs-open-top-nonabelian-vertex"
CA = "benchmarks/gg-closed-higgs-open-top-self-energy"

REVIEW_SHA = "bcb4c648691019fa8f038eef4b4ffc31f89225271f64ee5cc4fadd20b4770163"
READBACK_SHA = "a84d856a61dcd85a1b959d6d67144c07097c4bc6fd25233b1311c2156a0a2871"
REPLAY_RECEIPT_SHA = "58625f9df3fc0b3360c19f6f747cf9669652ddb4c00f237097a1aaef5e2dca76"
TARGET_COMMIT = "66a4f6b3efa4a3b058209fedb6e54fb69b74a64c"
TARGET_COMMIT_UTC = "2026-12-09T18:55:45Z"  # git log -1 --format=%cI 66a4f6b
PUBLIC_PINS = {
    f"{C}/results.json": "2e16f469f8d7ac82c3132a5196ee82ec2af8c34f7041cecce9495244d7c981bc",
    f"{C}/graph_helicities.json.gz": "94ca5f86a24d770159934710751652310c79e4e16a232bbf4f298ac1129315cd",
    f"{C}/census_classC.py": "154f87381a9096aceb72072ed4c4466d012c16982c9cc9bc6fe495ae437f96b3",
    f"{C}/fixtures/review/indep_blind_predictions.json.gz": "4ae58cf0a28f5415b8087605017ec00c6a9c42b8b52c4b3a5572c93311c430ff",
    f"{C}/fixtures/review/indep_post_unblind_audit.json.gz": "24adc95a31c94f175fbf5cff1f81929d50f6ea05b3339548c6509d6d9c7e2a77",
    f"{C}/fixtures/release/v3-moments-third-archived.json.gz": "e98dd235a04e4d8c582cd1a67905c91c35ca24ed5abc3e854e52251d326d54d9",
    f"{C}/fixtures/release/v3-moments-third-authors1TeV.json.gz": "4b44b96b2b39c1ca3ed6eaffbd2a6be7e868d3f5d8b503472d24c7b00760fe4a",
    f"{CA}/results.json": "29669b7ee65858e036bc881f005f67a50f9e1193c73079df163a1c453d139134",
    "benchmarks/gg-single-heavy-gluon-ghost/fixtures/points.json": "9ded8d36767d7d58fc5eca40a967aab0a79d081b2591543993d42d139a973fa2",
    "benchmarks/gg-factorized-top-current/fixtures/native-five.json.gz": "3516bf319f8451f63783927807767a494b10964540495a719957e04e4596ff0c",
}
# Re-pin of 2026-12-10 (sectors branch-cut corrections): the reviewer saw the bytes of C/results.json at 66a4f6b. The
# current file differs from them only in two embedded upstream pin strings; gate (b) substitutes them back.
REVIEWED_C_RESULTS_SHA = "39a053e4aea51219733c5407c264f233e32269ad07af585040efa2bfab29321c"  # reviewed at 66a4f6b
REPIN_SUBSTITUTIONS = (  # (reviewed string, current string, upstream file whose sha256 prefix it is)
    ("0a35a5f72e78", "7d8d149ae952", "benchmarks/gg-closed-higgs-four-gluon-contacts/results.json"),
    ("928a36300eec", "258b91985e2c", "benchmarks/gg-single-heavy-gluon-ghost/results.json"),
)
REVIEWER_OUT = {  # bundled gz -> name in the review MANIFEST / milestone pins
    "frozen_blind_predictions.json.gz": "frozen_blind_predictions.json",
    "frozen_intermediates.json.gz": "frozen_intermediates.json",
    "unblind_compare_core.json.gz": "unblind_compare_core.json",
    "v3_isolation_audit.json.gz": "v3_isolation_audit.json",
}
EVENTS = ("archived", "authors1TeV")
TAGS = (("mt", "raw"), ("mt", "exp"), ("mu1", "raw"), ("mu1", "exp"))
OK = ("eps_m2", "eps_m1", "eps_0", "eps_p1")
RO = ("-2", "-1", "0", "1")
V2 = ("D2835", "D2845", "D2870", "D2878", "D3099", "D3109", "D3134", "D3142")
V3 = ("D3387", "D3403", "D3417", "D3422", "D3441", "D3444", "D3464", "D3468")
V3_DISCREPANT = ("D3387", "D3422", "D3403", "D3417", "D3441", "D3444")
GAMMA_E = D("0.577215664901532860606512090082402431042159335939923598805767")
GRAM = [[Fraction(16, 3), Fraction(-2, 3), Fraction(4)], [Fraction(-2, 3), Fraction(16, 3), Fraction(4)],
        [Fraction(4), Fraction(4), Fraction(24)]]
# Release-added, separately named check floor for per-helicity cells (does NOT change any released u):
#   u_check = u_release + RHO_COLOUR_LEAK * leak(h, c) * |cell|,
#   leak(h, c) = max(|<B|G|other channel>|, |<B|G|delta>|) / |<B|G|this channel>| from the producer-chart Born.
RHO_COLOUR_LEAK = D("1e-15")
# Statements made in README.md / results.json that the gates recompute (a mislabelled denominator is refused).
CLAIMS = {
    "D3441_eps0_2Re_orig_minus_release_over_u_release": ("20481.0", "0.1"),
    "D3441_eps0_2Re_orig_minus_release_over_u_release_plus_u_reviewer_published_u": ("18508.4", "0.1"),
    "D3441_eps0_2Re_orig_minus_release_over_u_release_plus_u_reviewer_internal_u": ("18504.2", "0.1"),
    "per_helicity_1TeV_closure_max_ratio": ("1.08130355", "0.00000001"),
}
# The release readback's internal (unrounded) inputs for the 18,504 figure (coordinator-class-c32-release-readback).
READBACK_D3444_EPS0 = {"abs_diff": D("4.042947e-18"), "u_release": D("1.974495e-22"), "u_reviewer": D("2.10383e-23")}


# ----------------------------------------------------------------------------------------------- helpers
def sha(b):
    return hashlib.sha256(b).hexdigest()


def rd(p):
    return (ROOT / p).read_bytes()


def gzj(b):
    return json.loads(gzip.decompress(b))


def cx(re_, im_):
    return (D(re_), D(im_))


def cabs(z):
    return (z[0] * z[0] + z[1] * z[1]).sqrt()


def cmul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def cdiv(a, b):
    n = b[0] * b[0] + b[1] * b[1]
    return ((a[0] * b[0] + a[1] * b[1]) / n, (a[1] * b[0] - a[0] * b[1]) / n)


def csub(a, b):
    return (a[0] - b[0], a[1] - b[1])


def fe(x, n=4):
    return "0" if x == 0 else f"{float(x):.{n}e}"


def channel(route):
    vt, cb, von = route["vertex_type"], route["closed_beam"], route["vertex_on"]
    if vt == "V2":
        return ("ba" if cb == "g1" else "ab") if von == "t" else ("ab" if cb == "g1" else "ba")
    return ("ab" if cb == "g1" else "ba") if von == "t" else ("ba" if cb == "g1" else "ab")


def mt2_of(ctx, ev):
    f = Fraction(ctx["points"][ev]["mt"])
    return D(f.numerator * f.numerator) / D(f.denominator * f.denominator)


def alpha(ctx, ev, scale, meas):
    a = D(0)
    if scale == "mu1":
        a = 2 * (D(1) / mt2_of(ctx, ev)).ln() if not ctx.get("mut_wrong_scale") else 2 * (D(1) / mt2_of(ctx, ev).sqrt()).ln()
    if meas == "exp":
        a += (GAMMA_E if ctx.get("mut_wrong_measure") else 2 * GAMMA_E)
    return a


def transport(series, a):
    """series: list of complex (orders min..), exact multiplication by exp(a eps)."""
    t = [D(1)]
    for k in range(1, len(series)):
        t.append(t[-1] * a / k)
    return [(sum(t[j] * series[k - j][0] for j in range(k + 1)), sum(t[j] * series[k - j][1] for j in range(k + 1)))
            for k in range(len(series))]


# ----------------------------------------------------------------------------------------------- inputs
def load():
    ctx = {"raw": {}}
    for p in PUBLIC_PINS:
        ctx["raw"][p] = rd(p)
    for f in REVIEWER_OUT:
        ctx["raw"][f"reviewer/out/{f}"] = (HERE / "reviewer/out" / f).read_bytes()
    for f in ("frozen_blind_predictions.sha256", "frozen_intermediates.sha256", "MANIFEST.sha256"):
        ctx["raw"][f"reviewer/out/{f}"] = (HERE / "reviewer/out" / f).read_bytes()
    for f in ("reviewer/milestone.json.gz", "reviewer/PORTABLE.json", "check/out/chart_audit.json.gz",
              "check/out/class_a_anchor.json.gz", "runs/cold-replay.json",
              "coordinator/coordinator-class-c32-v2-v3-holdout-readback.json",
              "coordinator/coordinator-class-c32-v2-v3-replay.json"):
        ctx["raw"][f] = (HERE / f).read_bytes()
    for f in sorted((HERE / "reviewer/src").glob("*.py")):
        ctx["raw"][f"reviewer/src/{f.name}"] = f.read_bytes()
    parse(ctx)
    return ctx


def parse(ctx):
    r = ctx["raw"]
    ctx["F"] = gzj(r["reviewer/out/frozen_blind_predictions.json.gz"])
    ctx["I"] = gzj(r["reviewer/out/frozen_intermediates.json.gz"])
    ctx["U"] = gzj(r["reviewer/out/unblind_compare_core.json.gz"])
    ctx["ISO"] = gzj(r["reviewer/out/v3_isolation_audit.json.gz"])
    ctx["M"] = gzj(r["reviewer/milestone.json.gz"])
    ctx["PORT"] = json.loads(r["reviewer/PORTABLE.json"])
    ctx["CH"] = gzj(r["check/out/chart_audit.json.gz"])
    ctx["CAA"] = gzj(r["check/out/class_a_anchor.json.gz"])
    ctx["REPLAY"] = json.loads(r["runs/cold-replay.json"])
    ctx["RB"] = json.loads(r["coordinator/coordinator-class-c32-v2-v3-holdout-readback.json"])
    ctx["RR"] = json.loads(r["coordinator/coordinator-class-c32-v2-v3-replay.json"])
    ctx["R"] = json.loads(r[f"{C}/results.json"])
    ctx["GH"] = gzj(r[f"{C}/graph_helicities.json.gz"])
    ctx["BL"] = gzj(r[f"{C}/fixtures/review/indep_blind_predictions.json.gz"])
    ctx["PU"] = gzj(r[f"{C}/fixtures/review/indep_post_unblind_audit.json.gz"])
    ctx["CAR"] = json.loads(r[f"{CA}/results.json"])
    ctx["points"] = json.loads(r["benchmarks/gg-single-heavy-gluon-ghost/fixtures/points.json"])


# ----------------------------------------------------------------------------------------------- gates
class Gates:
    def __init__(self):
        self.rows = []

    def __call__(self, name, ok, detail=""):
        self.rows.append((name, bool(ok), str(detail)))
        return bool(ok)


def gate_provenance(ctx, g, res):
    r, M = ctx["raw"], ctx["M"]
    g("provenance:review milestone (bundled, decompressed) sha256 = coordinator pin", sha(gzip.decompress(r["reviewer/milestone.json.gz"])) == REVIEW_SHA)
    pins = M["pins"]["private_artifacts_sha256"]
    man = dict(reversed(line.split()) for line in r["reviewer/out/MANIFEST.sha256"].decode().splitlines() if line.strip())
    for f, name in REVIEWER_OUT.items():
        h = sha(gzip.decompress(r[f"reviewer/out/{f}"]))
        g(f"provenance:reviewer/out/{name} sha256 = review pin = MANIFEST", h == pins[name] == man[name], h[:16])
    for f in ("frozen_blind_predictions.sha256", "frozen_intermediates.sha256"):
        b = r[f"reviewer/out/{f}"]
        g(f"provenance:{f} bytes = review pin; names the pinned digest", sha(b) == pins[f] and b.decode().split()[0] == pins[f.replace(".sha256", ".json")])
    g("provenance:frozen digests in the milestone blinding section", M["blinding_and_prior_exposure"]["frozen_blind_predictions_sha256"] == pins["frozen_blind_predictions.json"]
      and M["blinding_and_prior_exposure"]["frozen_intermediates_sha256"] == pins["frozen_intermediates.json"])
    port = ctx["PORT"]
    root_new = port["root_lookup"]
    ok_all = True
    for name, rec in port["files"].items():
        b = r[f"reviewer/src/{name}"]
        canon = b.decode().replace(root_new, 'Path("<PP_TTH_ROOT>")')
        ok = sha(b) == rec["bundled_sha256"] and sha(canon.encode()) == rec["canonical_sha256"] and rec["original_sha256"] == pins[name]
        ok &= (rec["root_literal_replaced"] + rec["user_literal_replaced"] == 0) == (rec["original_sha256"] == rec["bundled_sha256"])
        ok_all &= ok
        g(f"provenance:reviewer/src/{name} = pinned original up to the recorded literals", ok)
    g("provenance:all nine pinned reviewer scripts bundled", sorted(port["files"]) == sorted(k for k in pins if k.endswith(".py")) and ok_all)
    for p, h in PUBLIC_PINS.items():
        g(f"provenance:public input {p.split('/')[-1]} ({p.split('/')[1]}) sha256 pinned", sha(r[p]) == h)
    for p, h in M["pins"]["public_git_objects"]["files_sha256"].items():
        if p == f"{C}/results.json":
            b = r[p]
            for old, new, _ in REPIN_SUBSTITUTIONS:
                b = b.replace(new.encode(), old.encode()) if b.count(new.encode()) == 1 else b""
            g("provenance:review pin for results.json = reviewed literal (66a4f6b)", h == REVIEWED_C_RESULTS_SHA)
            g("provenance:results.json with the re-pinned hash strings substituted back = reviewed bytes", sha(b) == REVIEWED_C_RESULTS_SHA)
        elif p in PUBLIC_PINS:
            g(f"provenance:review pin for {p.split('/')[-1]} = this release's pin", PUBLIC_PINS[p] == h)
    rb, rr = ctx["RB"], ctx["RR"]
    g("provenance:coordinator readback sha256 and its review/commit references",
      sha(r["coordinator/coordinator-class-c32-v2-v3-holdout-readback.json"]) == READBACK_SHA and rb["review_sha256"] == REVIEW_SHA and rb["target_commit"] == TARGET_COMMIT)
    g("provenance:coordinator cold-replay receipt sha256, milestone and driver digests",
      sha(r["coordinator/coordinator-class-c32-v2-v3-replay.json"]) == REPLAY_RECEIPT_SHA and rr["milestone_sha256"] == REVIEW_SHA
      and rr["driver_sha256"] == pins["replay_verify.py"] and rr["exit_code"] == 0)
    g("provenance:review targets commit 66a4f6b", M["reviewed_target"]["git_commit"] == TARGET_COMMIT == M["pins"]["public_git_objects"]["commit"])
    # no private path / account string anywhere in this package (word hashes, so this file names none)
    bad_words = {sha(b"vhirsch" + b"i")}
    hits = []
    for f in sorted(HERE.rglob("*")):
        if f.is_dir() or f.suffix == ".pyc":
            continue
        b = f.read_bytes()
        if f.suffix == ".gz":
            b = gzip.decompress(b)
        t = b.decode("utf-8", "replace")
        if re.search(r"/(shared|home)/[A-Za-z0-9_.-]+", t):
            hits.append(f.name + ":path")
        if any(sha(w.lower().encode()) in bad_words for w in set(re.findall(r"[A-Za-z0-9_]+", t))):
            hits.append(f.name + ":account")
    g("provenance:no private checkout path or account name in any package file (incl. gz)", not hits, ",".join(hits[:5]))


def gate_chronology(ctx, g, res):
    F, M, U = ctx["F"], ctx["M"], ctx["U"]
    s, e = F["created_utc_start"], F["created_utc_end"]
    b = M["blinding_and_prior_exposure"]
    g("chronology:frozen stamps = milestone stamps", (s, e) == (b["frozen_blind_utc_start"], b["frozen_blind_utc_end"]))
    order = [("release commit 66a4f6b", TARGET_COMMIT_UTC), ("freeze start", s), ("freeze end", e),
             ("unblind comparison", U["created_utc"]), ("review milestone", M["created_utc"]),
             ("coordinator cold replay", ctx["RR"]["checked_utc"][:19] + "Z"), ("coordinator readback", ctx["RB"]["checked_utc"][:19] + "Z")]
    g("chronology:release < freeze < unblind < milestone < coordinator replay < readback", all(order[i][1] < order[i + 1][1] for i in range(len(order) - 1)),
      " < ".join(f"{a} {t}" for a, t in order))
    g("chronology:no Class C target read before the freeze (declared, frozen and in milestone)",
      F["prior_exposure"]["class_c_target_files_read"] == [] == b["prior_exposure"]["class_c_target_files_read"] and F["blind_status"] == b["blind_status"])
    g("chronology:frozen file carries only reviewer-side quantities (no release value field)",
      not re.search(r"release|producer", json.dumps(F["events"]).lower()))
    rp = ctx["REPLAY"]
    g("chronology:out-of-tree cold replay of the bundled sources reproduces all four frozen review artifacts",
      rp["all_identical"] and {a["artifact"] for a in rp["artifacts"] if a["identical"]} >= {f"reviewer/out/{f}" for f in REVIEWER_OUT})
    byte = {a["artifact"]: a for a in rp["artifacts"]}
    g("chronology:frozen intermediates reproduced byte for byte (sha256 398432...)", byte["reviewer/out/frozen_intermediates.json.gz"]["byte_identical"]
      and byte["reviewer/out/frozen_intermediates.json.gz"]["fresh_sha256"] == ctx["M"]["pins"]["private_artifacts_sha256"]["frozen_intermediates.json"])
    for a in rp["artifacts"]:
        g(f"chronology:replay record digest of {a['artifact']} = bundled bytes", a["bundled_sha256"] == sha(gzip.decompress(ctx["raw"][a["artifact"]])))
    res["chronology"] = {"order": order, "caveat": "Blindness is declared by the reviewer and supported by (i) the file timestamps, (ii) the absence of any release field in the frozen file and (iii) the exact out-of-tree reproduction of the frozen values from the bundled sources, which read only points.json and the census. The digests were not deposited with a third party before unblinding; the coordinator first recorded them at 19:44-19:47Z."}


def gate_parents(ctx, g, res):
    out = {}
    for ev in EVENTS:
        P = ctx["F"]["events"][ev]["parents"]
        for lab in ("R1", "R2"):
            p = P[lab]
            c = [D(x) for x in p["c_qp_n96_dps50"]]
            mx = max(abs(x) for x in c)
            n120 = max(D(x) for x in p["diff_n96_vs_n120"])
            p2 = max(D(x) for x in p["diff_P1_vs_P2_2d_n48"])
            p3 = max(D(x) for x in p["diff_P1_vs_P3_cauchy"])
            ward = max(D(x) for x in p["ward_w1_p_p2"] + p["ward_w1_q_p2"])
            g(f"parents:{ev} {lab} Compton c_qp through eps^3 (four nonzero orders)", len(c) == 4 and all(x != 0 for x in c))
            g(f"parents:{ev} {lab} GL n96 vs n120 <= 1e-38 relative", n120 / mx <= D("1e-38"), fe(n120 / mx))
            g(f"parents:{ev} {lab} independent Cauchy-circle Laurent extraction (radius 1e-3, 16 points) <= 1e-28 relative", p3 / mx <= D("1e-28"), fe(p3 / mx))
            g(f"parents:{ev} {lab} independent 2D full-tensor quadrature (n48) <= 1e-19 relative", p2 / mx <= D("1e-19"), fe(p2 / mx))
            g(f"parents:{ev} {lab} Ward identities of the full tensor <= 1e-48", ward <= D("1e-48"), fe(ward))
            ch = ctx["CH"]["events"][ev]["charts"]["closure"]["parents_c_qp"][lab]
            g(f"parents:{ev} {lab} release-added chart audit recomputation = frozen intermediates", ch == ctx["I"][ev]["parents_c_qp"][lab] == p["c_qp_n96_dps50"])
            out[f"{ev}:{lab}"] = {"c_qp_eps0_to_eps3": p["c_qp_n96_dps50"], "rel_n96_vs_n120": fe(n120 / mx), "rel_cauchy": fe(p3 / mx), "rel_2d_tensor": fe(p2 / mx), "ward": fe(ward)}
    res["compton_parents"] = out


def gate_v2(ctx, g, res):
    out = {}
    for ev in EVENTS:
        E = ctx["F"]["events"][ev]
        mx_alt, mx_sub, mx_sum = D(0), D(0), D(0)
        for gname in V2:
            G = E["graphs"][gname]
            for ok in OK:
                b = G["error_budget_mt_raw"][ok]
                v = abs(D(G["scales_measures"]["mt_raw"][ok]["two_re"]))
                mx_alt = max(mx_alt, D(b["independent_alt_method_diff_re"]) / v)
                mx_sub = max(mx_sub, D(b["vertex_method_or_h_re"]) / v)
            fp = G["v2_eps_p1_four_order_products_mt_raw"]
            parts = [cx(fp[k]["two_re"], fp[k]["two_im"]) for k in ("p0_x_v_p1", "p1_x_v_0", "p2_x_v_m1", "p3_x_v_m2")]
            tot = cx(G["scales_measures"]["mt_raw"]["eps_p1"]["two_re"], G["scales_measures"]["mt_raw"]["eps_p1"]["two_im"])
            s = (sum(p[0] for p in parts), sum(p[1] for p in parts))
            mx_sum = max(mx_sum, cabs(csub(s, tot)) / cabs(tot))
            g(f"v2:{ev} {gname} eps^+1 = p0*v(+1) + p1*v(0) + p2*v(-1) + p3*v(-2), all four 2Re nonzero",
              cabs(csub(s, tot)) / cabs(tot) <= D("1e-30") and all(p[0] != 0 for p in parts))
        g(f"v2:{ev} exact 2F1 vs Cauchy-circle 2F1 <= 1e-39 relative (every V2 graph, order)", mx_alt <= D("1e-39"), fe(mx_alt))
        g(f"v2:{ev} exact 2F1 vs explicit endpoint subtraction (tanh-sinh) <= 1e-45 relative", mx_sub <= D("1e-45"), fe(mx_sub))
        ctl = E["controls"]
        tr = ctl["v2_eps3_truncation_control"]
        shift = D(tr["V2_all8_drop_p3_rel_shift"])
        g(f"v2:{ev} dropping the eps^3 parent moves the V2 eps^+1 subtotal by > 5 % (eps^3 required)", shift > D("0.05"), tr["V2_all8_drop_p3_rel_shift"])
        sc = ctl["v2_endpoint_convergence_control_p3mp1"]
        mono = all(all(x["abs_err"] > y["abs_err"] for x, y in zip(v["cutoff_scan"], v["cutoff_scan"][1:])) and v["cutoff_scan"][-1]["abs_err"] < 1e-13 for v in sc.values())
        g(f"v2:{ev} endpoint cutoff scan delta = 1e-3..1e-12 converges monotonically to the exact value (< 1e-13)", mono)
        # quadrature-n scan of the endpoint-subtracted integrals (release-added; replaces tanh-sinh by GL-n)
        scan = ctx["CH"]["events"][ev]["v2_endpoint_n_scan_mt_raw"]
        ref = ctx["CH"]["events"][ev]["v2_exact_reference_mt_raw"]
        errs = {}
        for meth, gr in scan.items():
            m = D(0)
            for gname, s_ in gr.items():
                for ok in OK:
                    a, b = cx(*s_[ok]), cx(*ref[gname][ok])
                    if cabs(b):
                        m = max(m, cabs(csub(a, b)) / cabs(b))
            errs[meth] = m
        accepted = sorted(k for k, v in errs.items() if v <= D("1e-30"))
        g(f"v2:{ev} endpoint quadrature: only tanh-sinh accepted (<= 1e-30); GL n = 8, 16, 32, 64 refused", accepted == ["tanh_sinh"], {k: fe(v, 2) for k, v in errs.items()})
        for gname in V2:
            g(f"v2:{ev} {gname} exact reference of the chart audit = frozen eps^-2..+1", all(
                ref[gname][ok] == [E["graphs"][gname]["scales_measures"]["mt_raw"][ok]["two_re"], E["graphs"][gname]["scales_measures"]["mt_raw"][ok]["two_im"]] for ok in OK))
        out[ev] = {"max_rel_exact_vs_cauchy": fe(mx_alt), "max_rel_exact_vs_endpoint_subtraction": fe(mx_sub), "four_products_closure_max_rel": fe(mx_sum),
                   "drop_eps3_parent_rel_shift_V2_eps1": tr["V2_all8_drop_p3_rel_shift"], "four_products_V2_all8_eps1_2Re": tr["V2_all8_four_order_products_eps_p1_mt_raw"],
                   "endpoint_gl_n_scan_max_rel": {k: fe(v, 3) for k, v in sorted(errs.items())}}
    res["v2_methods"] = out


def rel_cell(ctx, ev, scale, meas, setname, o, comp):
    return ctx["R"]["values"][ev][scale][meas][setname]["spin_summed"][o][comp]


def gate_spin_summed(ctx, g, res):
    out = {"V2": {}, "V3": {}}
    for vt, graphs, sub in (("V2", V2, "V2_all8"), ("V3", V3, "V3_all8")):
        nz_ind = nz_sub = zero = 0
        sub_bad, zero_bad = [], []
        worst = {(kind, w): (D(0), None) for kind in ("individual", "subtotal") for w in ("cons", "signed")}
        for ev in EVENTS:
            E = ctx["F"]["events"][ev]
            present = [x for x in graphs if x in E["graphs"]]
            for scale, meas in TAGS:
                tag = f"{scale}_{meas}"
                # subtotal identity: frozen subset = sum of the frozen graphs (exact decimal)
                for k, ok in enumerate(OK):
                    s = sum((D(E["graphs"][x]["scales_measures"][tag][ok]["two_re"]) for x in present), D(0))
                    fs = D(E["subsets"][sub]["scales_measures"][tag][ok]["two_re"])
                    sa = sum((abs(D(E["graphs"][x]["scales_measures"][tag][ok]["two_re"])) for x in present), D(0))
                    if abs(s - fs) > D("1e-30") * max(sa, D("1e-30")):  # 32-digit printing of nine numbers
                        sub_bad.append(f"{ev} {tag} {ok} {fe(s - fs)}")
                for setname, val_of in [(x, lambda ok, comp, x=x: E["graphs"][x]["scales_measures"][tag][ok]) for x in present] + [(vt, lambda ok, comp: E["subsets"][sub]["scales_measures"][tag][ok])]:
                    for k, ok in enumerate(OK):
                        for comp, key in (("2Re", "two_re"), ("2Im", "two_im")):
                            rc = rel_cell(ctx, ev, scale, meas, setname, RO[k], comp)
                            ours = D(val_of(ok, comp)[key])
                            if rc[8] is not None:  # release structural zero
                                zero += 1
                                if not (D(rc[0]) == 0 and abs(ours) <= D("1e-45")):
                                    zero_bad.append(f"{ev} {tag} {setname} {ok} {comp} {rc[8]} {fe(ours)}")
                                continue
                            if setname == vt:
                                nz_sub += 1
                            else:
                                nz_ind += 1
                            d = abs(ours - D(rc[0]))
                            kind = "subtotal" if setname == vt else "individual"
                            for which, col in (("cons", 1), ("signed", 2)):
                                x = d / D(rc[col])
                                if x > worst[(kind, which)][0]:
                                    worst[(kind, which)] = (x, f"{ev} {tag} {setname} {ok} {comp}")
        g(f"spin:{vt} frozen subtotal = sum of the eight frozen graphs (all events, scales, measures, orders)", not sub_bad, "; ".join(sub_bad[:3]))
        g(f"spin:{vt} every released structural zero is exact and the frozen value vanishes (<= 1e-45 GeV^-2)", not zero_bad, "; ".join(zero_bad[:3]))
        g(f"spin:{vt} nonzero spin-summed 2Re fields: individual + subtotal = " + ("256 + 32 = 288" if vt == "V2" else "192 + 24 = 216"),
          (nz_ind, nz_sub) == ((256, 32) if vt == "V2" else (192, 24)), f"{nz_ind} + {nz_sub}")
        g(f"spin:{vt} allowed structural-zero fields (2Im Z3, V3 eps^-2 Z1) = " + ("288" if vt == "V2" else "360") + ", all exact zero vs residual <= 1e-45",
          zero == (288 if vt == "V2" else 360), zero)
        for kind in ("individual", "subtotal"):
            for which in ("cons", "signed"):
                w = worst[(kind, which)]
                g(f"spin:{vt} every nonzero {kind} field within the released u_{which} (all events, scales, measures)", w[0] <= 1, f"{fe(w[0])} at {w[1]}")
        out[vt] = {"nonzero_individual": nz_ind, "nonzero_subtotal": nz_sub, "zero_fields": zero}
        for kind in ("individual", "subtotal"):
            for which, lab in (("cons", "u_conservative"), ("signed", "u_signed")):
                out[vt][f"max_ratio_{kind}_{lab}"] = fe(worst[(kind, which)][0], 5)
                out[vt][f"worst_{kind}_{lab}"] = worst[(kind, which)][1]
    # exact summed 2Im zero versus complex helicities
    mn = None
    for ev in EVENTS:
        for x in V2 + V3:
            G = ctx["F"]["events"][ev]["graphs"].get(x)
            if G is None:
                continue
            for k, ok in enumerate(OK):
                hel = [cx(G["helicities_mt_raw"][h][ok]["two_re"], G["helicities_mt_raw"][h][ok]["two_im"]) for h in G["helicities_mt_raw"]]
                s_im = sum(z[1] for z in hel)
                a_im = sum(abs(z[1]) for z in hel)
                if a_im == 0:
                    continue
                r_ = abs(s_im) / a_im
                mn = r_ if mn is None else max(mn, r_)
    g("spin:spin-summed 2Im cancels between complex helicities to <= 1e-40 of sum_h |2Im_h| (every graph, order, event)", mn is not None and mn <= D("1e-40"), fe(mn))
    out["max_spin_sum_2Im_over_sum_abs_helicity_2Im"] = fe(mn)
    res["spin_summed"] = out


def frozen_hel(ctx, ev, gname):
    G = ctx["F"]["events"][ev]["graphs"][gname]
    return {h: [cx(s[ok]["two_re"], s[ok]["two_im"]) for ok in OK] for h, s in G["helicities_mt_raw"].items()}


def chart_hel(ctx, ev, chart, gname):
    s = ctx["CH"]["events"][ev]["charts"][chart]["helicities_mt_raw"][gname]
    return {h: [cx(*v[ok]) for ok in OK] for h, v in s.items()}


def born_proj(ctx, ev, chart):
    bp = ctx["CH"]["events"][ev]["charts"][chart]["born_colour_projections"]
    return {h: {c: cx(bp[h][c]["re"], bp[h][c]["im"]) for c in ("ab", "ba")} for h in bp}


def leak_table(ctx, ev, chart):
    out = {}
    bp = ctx["CH"]["events"][ev]["charts"][chart]["born_colour_projections"]
    for h, row in bp.items():
        B = [cx(*z) for z in row["born_ordered"]]
        proj = []
        for j in range(3):
            re_ = sum(B[i][0] * D(GRAM[i][j].numerator) / D(GRAM[i][j].denominator) for i in range(3))
            im_ = -sum(B[i][1] * D(GRAM[i][j].numerator) / D(GRAM[i][j].denominator) for i in range(3))
            proj.append((re_, im_))
        for me, c in ((0, "ab"), (1, "ba")):
            out[(h, c)] = max(cabs(proj[1 - me]), cabs(proj[2])) / cabs(proj[me])
    return out


def series_by_chart(ctx, ev, chart):
    """{graph: {hel: [complex x4]}} at mu = m_t raw; 'mixed' = producer chart (JSON p5 in the Born, closure in loops)."""
    out = {}
    for gname in V2 + V3:
        if gname not in ctx["F"]["events"][ev]["graphs"]:
            continue
        if chart == "frozen":
            out[gname] = frozen_hel(ctx, ev, gname)
        elif chart == "mixed":
            ch = channel(ctx["F"]["events"][ev]["graphs"][gname]["route"])
            bc, bj = born_proj(ctx, ev, "closure"), born_proj(ctx, ev, "p5json")
            base = chart_hel(ctx, ev, "closure", gname)
            out[gname] = {h: [cmul(z, cdiv(bj[h][ch], bc[h][ch])) for z in s] for h, s in base.items()}
        else:
            out[gname] = chart_hel(ctx, ev, chart, gname)
    return out


def count_over(ctx, ev, ser, scale, meas, leak=None):
    a = alpha(ctx, ev, scale, meas)
    n = n_over = 0
    over, mx, where = [], D(0), None
    for gname, hs in ser.items():
        ch = channel(ctx["F"]["events"][ev]["graphs"][gname]["route"])
        for h, s in hs.items():
            t = transport(s, a) if (scale, meas) != ("mt", "raw") else s
            for k in range(4):
                rc = ctx["GH"][ev][scale][meas][gname][h][RO[k]]
                for ci, comp in enumerate(("2Re", "2Im")):
                    n += 1
                    v, u = D(rc[comp][0]), D(rc[comp][1])
                    d = abs(t[k][ci] - v)
                    if rc[comp][3] is not None:
                        if d != 0 or v != 0:
                            over.append((gname, h, RO[k], comp, "zero"))
                        continue
                    if leak is not None:
                        u = u + RHO_COLOUR_LEAK * leak[(h, ch)] * cabs(t[k])
                    x = d / u
                    if x > mx:
                        mx, where = x, f"{gname} {h} eps^{RO[k]} {comp}"
                    if x > 1:
                        over.append((gname, h, RO[k], comp, fe(x, 8)))
    return n, over, mx, where


def gate_helicity(ctx, g, res):
    out = {}
    for ev in EVENTS:
        # closure chart of the audit = frozen blind values, string for string
        bad = 0
        for gname in V2 + V3:
            if gname not in ctx["F"]["events"][ev]["graphs"]:
                continue
            for h, s in ctx["F"]["events"][ev]["graphs"][gname]["helicities_mt_raw"].items():
                for ok in OK:
                    if [s[ok]["two_re"], s[ok]["two_im"]] != ctx["CH"]["events"][ev]["charts"]["closure"]["helicities_mt_raw"][gname][h][ok]:
                        bad += 1
        g(f"helicity:{ev} release-added closure-chart recomputation = frozen blind per-helicity values (32 digits, 1024 complex cells)", bad == 0, bad)
        lk = leak_table(ctx, ev, "p5json")
        evout = {}
        for chart in ("frozen", "p5json", "mhpin", "p5json_mhpin", "mixed"):
            ser = series_by_chart(ctx, ev, chart)
            evout[chart] = {}
            for scale, meas in TAGS:
                n, over, mx, where = count_over(ctx, ev, ser, scale, meas)
                n2, over2, mx2, where2 = count_over(ctx, ev, ser, scale, meas, leak=lk)
                nv2 = sum(1 for o in over if o[0] in V2)
                evout[chart][f"{scale}_{meas}"] = {"cells": n, "over_release_u": len(over), "over_V2": nv2, "over_V3": len(over) - nv2,
                                                   "max_ratio_release_u": fe(mx, 8), "worst": where,
                                                   "over_check_floor": len(over2), "max_ratio_check_floor": fe(mx2, 6),
                                                   "helicities_over": sorted({o[1] for o in over})}
        out[ev] = evout
        fz = evout["frozen"]["mt_raw"]
        if ev == "archived":
            g("helicity:archived 0 of 2048 cells over the released per-helicity u (closure chart, mu = m_t raw)", fz["cells"] == 2048 and fz["over_release_u"] == 0, fz["max_ratio_release_u"])
        else:
            g("helicity:1 TeV 36 of 2048 cells over the released per-helicity u (28 V2, 8 V3), all 2Re of +-++ / -+--",
              (fz["cells"], fz["over_release_u"], fz["over_V2"], fz["over_V3"]) == (2048, 36, 28, 8) and fz["helicities_over"] == ["+-++", "-+--"])
            c, tol = CLAIMS["per_helicity_1TeV_closure_max_ratio"]
            g("helicity:1 TeV closure max ratio = 1.08130355 (D2870/D2878 +-++ eps^+1 2Re)", abs(D(fz["max_ratio_release_u"]) - D(c)) <= D(tol) and fz["worst"].startswith("D2870 +-++ eps^1 2Re"), fz["max_ratio_release_u"])
        for chart in evout:
            allz = all(evout[chart][t]["over_check_floor"] == 0 for t in evout[chart])
            g(f"helicity:{ev} {chart} chart: 0 cells over the separately named check floor at all four scale/measure", allz)
        mixed_zero = all(evout["mixed"][t]["over_release_u"] == 0 for t in evout["mixed"])
        g(f"helicity:{ev} producer chart (JSON p5 in the Born, closure in loops): 0 of 2048 over the released u at all four scale/measure", mixed_zero,
          {t: evout["mixed"][t]["max_ratio_release_u"] for t in evout["mixed"]})
        # shared factor per (helicity, colour channel) in the producer chart
        ser = series_by_chart(ctx, ev, "mixed")
        groups = {}
        for gname, hs in ser.items():
            chn = channel(ctx["F"]["events"][ev]["graphs"][gname]["route"])
            for h, s in hs.items():
                for k in range(4):
                    if cabs(s[k]) == 0:
                        continue
                    rc = ctx["GH"][ev]["mt"]["raw"][gname][h][RO[k]]
                    groups.setdefault((h, chn), []).append(csub(cdiv(cx(rc["2Re"][0], rc["2Im"][0]), s[k]), (D(1), D(0))))
        worst_spread, worst_ratio, worst_delta, tab = D(0), D(0), D(0), {}
        for key, L in groups.items():
            m = (sum(z[0] for z in L) / len(L), sum(z[1] for z in L) / len(L))
            spread = max(cabs(csub(z, m)) for z in L)
            worst_spread = max(worst_spread, spread)
            worst_delta = max(worst_delta, cabs(m))
            worst_ratio = max(worst_ratio, cabs(m) / lk[key])
            tab[f"{key[0]} {key[1]}"] = {"delta_re": fe(m[0], 3), "delta_im": fe(m[1], 3), "abs_delta": fe(cabs(m), 3), "leak": fe(lk[key], 3), "spread": fe(spread, 2), "cells": len(L)}
        g(f"helicity:{ev} release/ours - 1 is one complex factor per (helicity, colour channel): spread over its 28 graph x order cells <= 6e-16", worst_spread <= D("6e-16"), fe(worst_spread))
        g(f"helicity:{ev} |shared factor| / leak(h,c) <= RHO_COLOUR_LEAK = 1e-15 (binary64 colour-coordinate leakage)", worst_ratio <= RHO_COLOUR_LEAK, fe(worst_ratio))
        out[ev]["shared_factor_producer_chart"] = {"max_abs_delta": fe(worst_delta), "max_abs_delta_over_leak": fe(worst_ratio), "max_spread": fe(worst_spread), "by_helicity_channel": tab}
        # u_signed vs u_conservative per graph-helicity cell
        same = all(ctx["GH"][ev][s_][m_][x][h][o][c][1] == ctx["GH"][ev][s_][m_][x][h][o][c][2]
                   for s_, m_ in TAGS for x in V2 + V3 for h in ctx["GH"][ev]["mt"]["raw"][x] for o in RO for c in ("2Re", "2Im"))
        g(f"helicity:{ev} per graph x helicity the released u_signed = u_conservative (single graph: no cross-graph cancellation)", same)
    res["per_helicity"] = out


def gate_transport(ctx, g, res):
    mx = D(0)
    for ev in EVENTS:
        for x in V2 + V3:
            G = ctx["F"]["events"][ev]["graphs"].get(x)
            if G is None:
                continue
            base = [cx(G["scales_measures"]["mt_raw"][ok]["two_re"], G["scales_measures"]["mt_raw"][ok]["two_im"]) for ok in OK]
            for scale, meas in TAGS[1:]:
                t = transport(base, alpha(ctx, ev, scale, meas))
                for k, ok in enumerate(OK):
                    f = cx(G["scales_measures"][f"{scale}_{meas}"][ok]["two_re"], G["scales_measures"][f"{scale}_{meas}"][ok]["two_im"])
                    sc = max(cabs(f), cabs(base[k]), D("1e-30"))
                    mx = max(mx, cabs(csub(t[k], f)) / sc)
    g("transport:decimal exp(alpha eps) transport of mu = m_t raw reproduces the frozen mu^2 = 1 and exp series (<= 1e-30)", mx <= D("1e-30"), fe(mx))
    for ev in EVENTS:
        c = ctx["F"]["events"][ev]["controls"]["direct_mu1_vs_exact_transport_max_abs"]
        g(f"transport:{ev} reviewer's direct mu^2 = 1 rebuild vs exact transport <= 1e-50 GeV^-2", D(c) <= D("1e-50"), c)
    res["transport_max_rel"] = fe(mx)


def gate_v3(ctx, g, res):
    R, BL, F = ctx["R"], ctx["BL"], ctx["F"]
    ev = "authors1TeV"
    table, flagged = {}, []
    for x in V3:
        if x not in F["events"][ev]["graphs"]:
            continue
        gid = F["events"][ev]["graphs"][x]["route"]["id"]
        for o, bk, ok in (("0", "eps^0", "eps_0"), ("1", "eps^1", "eps_p1")):
            rc = R["values"][ev]["mt"]["raw"][x]["spin_summed"][o]["2Re"]
            rv, ur = D(rc[0]), D(rc[1])
            n120 = D(repr(BL["events"][ev]["mt_beam"]["by_graph"][gid]["raw"][bk]["2Re"]))
            n96 = D(repr(BL["events"][ev]["mt_beam_N96"]["by_graph"][gid]["raw"][bk]["2Re"]))
            urev = 2 * abs(n120 - n96) + D("1e-15") * abs(n120)
            ours = D(F["events"][ev]["graphs"][x]["scales_measures"]["mt_raw"][ok]["two_re"])
            row = {"orig_blind_minus_release": fe(n120 - rv), "ratio_u_release": fe(abs(n120 - rv) / ur, 6),
                   "ratio_u_release_plus_u_reviewer": fe(abs(n120 - rv) / (ur + urev), 6), "ours_minus_release_over_u_release": fe(abs(ours - rv) / ur, 4),
                   "ours_minus_orig_blind": fe(ours - n120)}
            table[f"{x} eps^{o}"] = row
            if abs(n120 - rv) / (ur + urev) > 1:
                flagged.append(f"{x} eps^{o}")
            g(f"v3:1 TeV {x} eps^{o} 2Re: new 50-digit full observable within 0.25 u_release", abs(ours - rv) / ur <= D("0.25"), row["ours_minus_release_over_u_release"])
    g("v3:exactly the 12 original-review discrepancies (3 Furry pairs x eps^0, eps^+1 x 2 orientations) exceed u_release + u_reviewer at 1 TeV",
      sorted(flagged) == sorted(f"{x} eps^{o}" for x in V3_DISCREPANT for o in ("0", "1")), len(flagged))
    d41 = table.get("D3441 eps^0")
    if d41:
        for key, col in (("D3441_eps0_2Re_orig_minus_release_over_u_release", "ratio_u_release"),
                         ("D3441_eps0_2Re_orig_minus_release_over_u_release_plus_u_reviewer_published_u", "ratio_u_release_plus_u_reviewer")):
            c, tol = CLAIMS[key]
            g(f"v3:denominator check {key}", abs(D(d41[col]) - D(c)) <= D(tol), f"{d41[col]} vs claim {c}")
    rbk = READBACK_D3444_EPS0
    internal = rbk["abs_diff"] / (rbk["u_release"] + rbk["u_reviewer"])
    c, tol = CLAIMS["D3441_eps0_2Re_orig_minus_release_over_u_release_plus_u_reviewer_internal_u"]
    g("v3:denominator check D3441_eps0_2Re_orig_minus_release_over_u_release_plus_u_reviewer_internal_u (unrounded u_release 1.974495e-22 + u_reviewer 2.10383e-23; published u = its 4-digit rounding)",
      abs(internal - D(c)) <= D(tol) and fe(rbk["u_release"], 3) == R["values"][ev]["mt"]["raw"]["D3441"]["spin_summed"]["0"]["2Re"][1], f"{fe(internal, 6)} vs claim {c}")
    iso = ctx["ISO"]["one_at_a_time_replacement_1TeV_mt_raw"]
    pairs = ("D3387/D3422", "D3403/D3417", "D3441/D3444")
    s = lambda v, p, o: D(iso[v]["pairs"][p][o]["sigma_vs_release_u"])
    g("v3:one-at-a-time: original pipeline (R0), parent swap (R1) and Born/state swap (R2) all keep >= 20 u_release on the 6 pair-orders",
      all(s(v, p, o) >= 20 for v in ("R0_orig_reviewer_baseline", "R1_swap_closed_parent_only", "R2_swap_born_states_only") for p in pairs for o in ("eps_0", "eps_p1")))
    g("v3:one-at-a-time: replacing scalar C0_V3 alone (R3) or the full V3 vertex (R5) collapses all 6 to <= 0.41 u_release",
      all(s(v, p, o) <= D("0.41") for v in ("R3_swap_C0_V3_only", "R5_swap_full_V3_vertex_only") for p in pairs for o in ("eps_0", "eps_p1")))
    g("v3:original C0_V3 at n = 48 still leaves D3441/D3444 eps^0 > 1 u_release; n = 64 and n = 96 converge to the R3 values",
      s("R4a_orig_C0_V3_n48", "D3441/D3444", "eps_0") > 1 and all(s(v, p, o) == s("R3_swap_C0_V3_only", p, o) or abs(s(v, p, o) - s("R3_swap_C0_V3_only", p, o)) <= D("0.01")
                                                                  for v in ("R4b_orig_C0_V3_n64", "R4c_orig_C0_V3_n96") for p in pairs for o in ("eps_0", "eps_p1")))
    g("v3:control pair D3464/D3468 and every 500 GeV V3 graph agree in the original pipeline (R0 <= 1)", s("R0_orig_reviewer_baseline", "D3464/D3468", "eps_0") <= 1
      and s("R0_orig_reviewer_baseline", "D3464/D3468", "eps_p1") <= 1)
    # third route (release-side moments, shared assembly) vs the new full observable (no shared code)
    mo = ctx["U"]["v3_moment_audit"]
    mx_p = mx_t = D(0)
    for e in mo.values():
        for row in e:
            for k, v in row.items():
                if k == "config":
                    continue
                mx_p = max(mx_p, D(v["rel_ours_vs_producer"]))
                mx_t = max(mx_t, D(v["rel_ours_vs_third"]))
    g("v3:scalar moment (0,0), orders 0 and 1, all 8 V3 configurations: new 50-digit Cheng-Wu vs producer <= 5e-22; vs the release's third route (25 digits) <= 2e-13", mx_p <= D("5e-22") and mx_t <= D("2e-13"), f"{fe(mx_p)} / {fe(mx_t)}")
    sh = ctx["M"]["task2_v3_1tev_precision_and_isolation"]["release_third_method_moment_audit_and_shared_inputs"]["shared_inputs_quantified"]
    g("v3:third route shares the producer's run_c.py, atoms cache and vertex_c.py; the new observable shares none (declared and listed)",
      len(sh["shared_between_release_and_v3third_replay"]) == 3 and sh["shared_in_this_independent_review"].startswith("ZERO"))
    # V3 second method of the review: 2D sector GL, converging (n32 -> n48) but only to ~1e-11 relative
    worst48 = worst32 = D(0)
    conv = True
    for e in EVENTS:
        c32, c48 = ctx["F"]["events"][e]["controls"]["v3_cw_vs_2d_sector_n32_abs_re"], ctx["F"]["events"][e]["controls"]["v3_cw_vs_2d_sector_n48_abs_re"]
        for x in c48:
            for ok in c48[x]:
                v = abs(D(ctx["F"]["events"][e]["graphs"][x]["scales_measures"]["mt_raw"][ok]["two_re"]))
                worst48, worst32 = max(worst48, D(c48[x][ok]) / v), max(worst32, D(c32[x][ok]) / v)
                if D(c32[x][ok]) / v > D("1e-40"):  # eps^-1 (analytic UV pole) cells sit at round-off
                    conv &= D(c48[x][ok]) <= D(c32[x][ok])
    g("v3:review's second V3 method (2D sector GL) converges n32 -> n48 toward Cheng-Wu; agreement only <= 2e-11 relative", conv and worst48 <= D("2e-11"), f"n32 {fe(worst32)}, n48 {fe(worst48)}")
    uv = max(D(ctx["F"]["events"][e]["controls"]["v3_uv_pole_analytic_max_rel"]) for e in EVENTS)
    g("v3:analytic V3 UV pole (3 C_A/(32 pi^2) x tree) reproduced <= 1e-49 relative", uv <= D("1e-49"), fe(uv))
    res["v3"] = {"one_TeV_table": table, "isolation_sigma_vs_release_u": {v: {p: iso[v]["pairs"][p] for p in iso[v]["pairs"]} for v in iso},
                 "denominators": {"D3441_eps0_over_u_release": d41 and d41["ratio_u_release"], "D3441_eps0_over_u_release_plus_u_reviewer_published": d41 and d41["ratio_u_release_plus_u_reviewer"],
                                  "D3444_eps0_over_internal_u_release_plus_u_reviewer": fe(internal, 6)},
                 "moments_max_rel_vs_producer": fe(mx_p), "moments_max_rel_vs_third_route": fe(mx_t), "second_method_2d_sector_max_rel": {"n32": fe(worst32), "n48": fe(worst48)}}


def gate_original_blind(ctx, g, res):
    F, BL, PU = ctx["F"], ctx["BL"], ctx["PU"]
    out = {}
    for ev in EVENTS:
        diffs = []
        for x in V2:
            if x not in F["events"][ev]["graphs"]:
                continue
            gid = F["events"][ev]["graphs"][x]["route"]["id"]
            n120 = D(repr(BL["events"][ev]["mt_beam"]["by_graph"][gid]["raw"]["eps^1"]["2Re"]))
            ours = D(F["events"][ev]["graphs"][x]["scales_measures"]["mt_raw"]["eps_p1"]["two_re"])
            ur = D(ctx["R"]["values"][ev]["mt"]["raw"][x]["spin_summed"]["1"]["2Re"][1])
            diffs.append((x, ours - n120, abs(ours - n120) / ur))
        rng = (min(abs(d[1]) for d in diffs), max(abs(d[1]) for d in diffs))
        g(f"blind:{ev} original blind per-graph V2 eps^+1 differs from the new values by 2e-15..1e-13 GeV^-2, i.e. > 1 u_release (never released per graph)",
          D("2e-15") <= rng[0] and rng[1] <= D("1e-13") and all(d[2] > 1 for d in diffs), f"{fe(rng[0])}..{fe(rng[1])}")
        agg = PU["comparisons"][ev]["by_vertex_mt_raw"]["V2"]
        sub = F["events"][ev]["subsets"]["V2_all8"]["scales_measures"]["mt_raw"]
        ad = {o: abs(D(repr(agg[o]["ours_2Re"])) - D(sub[ok]["two_re"])) for o, ok in zip(("eps^-2", "eps^-1", "eps^0", "eps^1"), OK)}
        g(f"blind:{ev} original resolved (post-unblind) V2 aggregate = new V2 subtotal to <= 1e-20 GeV^-2 at every order", max(ad.values()) <= D("1e-20"), {k: fe(v, 2) for k, v in ad.items()})
        out[ev] = {"per_graph_eps1_new_minus_orig_blind": {d[0]: fe(d[1]) for d in diffs}, "per_graph_over_u_release": {d[0]: fe(d[2], 3) for d in diffs},
                   "resolved_aggregate_abs_diff": {k: fe(v) for k, v in ad.items()}}
        # sign-opposed pair: aggregate blind to it, per-graph comparison not
        x1, x2 = "D2835", "D2845"
        if x1 in F["events"][ev]["graphs"] and x2 in F["events"][ev]["graphs"]:
            v1 = D(F["events"][ev]["graphs"][x1]["scales_measures"]["mt_raw"]["eps_p1"]["two_re"])
            dl = abs(v1) * D("1e-6")
            ur1 = D(ctx["R"]["values"][ev]["mt"]["raw"][x1]["spin_summed"]["1"]["2Re"][1])
            urs = D(ctx["R"]["values"][ev]["mt"]["raw"]["V2"]["spin_summed"]["1"]["2Re"][1])
            out[ev]["sign_opposed_pair_control"] = {"delta": fe(dl), "per_graph_shift_over_u_release": fe(dl / ur1, 3), "subtotal_shift_over_u_release": fe(D(0) / urs)}
            g(f"blind:{ev} sign-opposed pair (D2835 +d, D2845 -d, d = 1e-6 |D2835 eps^+1|): subtotal unchanged, per-graph shift >> u_release", dl / ur1 > 1000)
    res["original_blind"] = out


def gate_class_a(ctx, g, res):
    A, CAR = ctx["CAA"], ctx["CAR"]
    out = {}
    names = [r["name"] for r in CAR["census"]["classA"]]
    g("classA:anchor used the public Class A census (8 graphs, closed beam, open-beam side)", [r["name"] for r in A["census_read"]] == names and len(names) == 8)
    for ev in EVENTS:
        a50, a65 = A["events"][ev]["dps50"]["graph_helicity_mt_raw"], A["events"][ev]["dps65"]["graph_helicity_mt_raw"]
        g(f"classA:{ev} anchor at 50 digits = anchor at 65 digits (32-digit strings)", a50 == a65)
        mh = mss = mi = D(0)
        mtag = D(0)
        for x in names:
            pub = CAR["graph_helicity_mt_raw"][ev][x]
            for ih, h in enumerate(a50[x]):
                for o in ("-1", "0", "1"):
                    z = cx(*h[o])
                    if cabs(z):
                        mh = max(mh, cabs(csub(z, cx(*pub[ih][o]))) / cabs(z))
            ser = [(D(0), D(0))] + [(sum(D(h[o][0]) for h in a50[x]), sum(D(h[o][1]) for h in a50[x])) for o in ("-1", "0", "1")]
            for scale, meas in TAGS:
                t = transport(ser, alpha(ctx, ev, scale, meas)) if (scale, meas) != ("mt", "raw") else ser
                v = CAR["values"][f"{ev}|{scale}|{meas}"][f"graph:{x}"]
                for k, o in ((1, "-1"), (2, "0"), (3, "1")):
                    p = D(v[o]["two_re"])
                    r_ = abs(t[k][0] - p) / abs(p)
                    if (scale, meas) == ("mt", "raw"):
                        mss = max(mss, r_)
                    mtag = max(mtag, r_)
                    mi = max(mi, abs(t[k][1]))
        g(f"classA:{ev} 8 graphs x 16 helicities x 3 orders complex = public 20-digit values (<= 1e-19 of |cell|)", mh <= D("1e-19"), fe(mh))
        g(f"classA:{ev} 8 graphs spin-summed 2Re, mu = m_t raw = public 25-digit values (<= 1e-24 relative)", mss <= D("1e-24"), fe(mss))
        g(f"classA:{ev} same at mu^2 = 1 and exp after decimal transport (<= 1e-24 relative)", mtag <= D("1e-24"), fe(mtag))
        g(f"classA:{ev} spin-summed 2Im of each graph cancels (<= 1e-40 GeV^-2)", mi <= D("1e-40"), fe(mi))
        out[ev] = {"per_helicity_max_rel_vs_20_digit": fe(mh), "spin_summed_mt_raw_max_rel_vs_25_digit": fe(mss), "all_scale_measure_max_rel": fe(mtag)}
    res["class_a_anchor"] = out


GATE_GROUPS = (gate_provenance, gate_chronology, gate_parents, gate_v2, gate_spin_summed, gate_transport, gate_helicity, gate_v3,
               gate_original_blind, gate_class_a)


def run(ctx):
    g, res = Gates(), {}
    for fn in GATE_GROUPS:
        try:
            fn(ctx, g, res)
        except Exception as e:  # a corrupted input must fail a gate, not crash the verifier
            g(f"{fn.__name__}:completed without exception", False, f"{type(e).__name__}: {e}")
    return g.rows, res


# ----------------------------------------------------------------------------------------------- mutations
def _each_tag(G):
    for tag in G["scales_measures"]:
        yield G["scales_measures"][tag]


def m_drop(ev_graph):
    def f(ctx):
        for ev in EVENTS:
            del ctx["F"]["events"][ev]["graphs"][ev_graph]
    return f


def m_cancelling_pair(ctx):
    for ev in EVENTS:
        Gs = ctx["F"]["events"][ev]["graphs"]
        dl = abs(D(Gs["D2835"]["scales_measures"]["mt_raw"]["eps_p1"]["two_re"])) * D("1e-6")
        for x, sgn in (("D2835", 1), ("D2845", -1)):
            for sm in _each_tag(Gs[x]):
                sm["eps_p1"]["two_re"] = str(D(sm["eps_p1"]["two_re"]) + sgn * dl)


def m_endpoint_n(ctx):
    for ev in EVENTS:
        sc = ctx["CH"]["events"][ev]["v2_endpoint_n_scan_mt_raw"]
        sc["tanh_sinh"], sc["gl64"] = sc["gl64"], sc["tanh_sinh"]


def m_flag(name):
    def f(ctx):
        ctx[name] = True
    return f


def m_phase(ctx):
    for ev in EVENTS:
        for G in ctx["F"]["events"][ev]["graphs"].values():
            for s in G["helicities_mt_raw"].values():
                for ok in OK:
                    s[ok]["two_im"] = str(-D(s[ok]["two_im"]))


def m_mask_im(ctx):
    for ev in EVENTS:
        for G in ctx["F"]["events"][ev]["graphs"].values():
            for s in G["helicities_mt_raw"].values():
                for ok in OK:
                    s[ok]["two_im"] = "0.0"


def m_unmask(ctx):
    for ev in EVENTS:
        for sm in _each_tag(ctx["F"]["events"][ev]["graphs"]["D3387"]):
            sm["eps_m2"]["two_re"] = "1e-30"


def m_chart_swap(ctx):
    for ev in EVENTS:
        alt = ctx["CH"]["events"][ev]["charts"]["p5json_mhpin"]["helicities_mt_raw"]
        for x, G in ctx["F"]["events"][ev]["graphs"].items():
            for h, s in G["helicities_mt_raw"].items():
                for ok in OK:
                    s[ok]["two_re"], s[ok]["two_im"] = alt[x][h][ok]


def m_common_shift_ours(ctx):
    for ev in EVENTS:
        for G in ctx["F"]["events"][ev]["graphs"].values():
            for s in G["helicities_mt_raw"].values():
                for ok in OK:
                    for c in ("two_re", "two_im"):
                        s[ok][c] = str(D(s[ok][c]) * (1 + D("1e-20")))


def m_common_shift_release(ctx):
    ev = "authors1TeV"
    for x in V2 + V3:
        if channel(ctx["F"]["events"][ev]["graphs"][x]["route"]) != "ab":
            continue
        for s_, m_ in TAGS:
            for o in RO:
                cell = ctx["GH"][ev][s_][m_][x]["+-++"][o]
                for c in ("2Re", "2Im"):
                    cell[c][0] = str(D(cell[c][0]) * (1 + D("2e-14")))


def m_class_a_shift(ctx):
    for ev in EVENTS:
        for dps in ("dps50", "dps65"):
            for hl in ctx["CAA"]["events"][ev][dps]["graph_helicity_mt_raw"].values():
                for h in hl:
                    for o in h:
                        h[o] = [str(D(v) * (1 + D("1e-22"))) for v in h[o]]


def m_class_a_sign(ctx):
    for ev in EVENTS:
        for dps in ("dps50", "dps65"):
            for hl in ctx["CAA"]["events"][ev][dps]["graph_helicity_mt_raw"].values():
                for h in hl:
                    for o in h:
                        h[o] = [str(-D(v)) for v in h[o]]


def m_denominator(ctx):
    a, b = "D3441_eps0_2Re_orig_minus_release_over_u_release", "D3441_eps0_2Re_orig_minus_release_over_u_release_plus_u_reviewer_internal_u"
    CLAIMS[a], CLAIMS[b] = CLAIMS[b], CLAIMS[a]


def m_tamper_frozen(ctx):
    raw = bytearray(gzip.decompress(ctx["raw"]["reviewer/out/frozen_blind_predictions.json.gz"]))
    i = raw.index(b'"two_re": "-0.0000000') + 22
    raw[i] = ord("1") if raw[i] != ord("1") else ord("2")
    ctx["raw"]["reviewer/out/frozen_blind_predictions.json.gz"] = gzip.compress(bytes(raw), mtime=0)
    parse(ctx)


def m_isolation(ctx):
    ctx["ISO"]["one_at_a_time_replacement_1TeV_mt_raw"]["R4a_orig_C0_V3_n48"]["pairs"]["D3441/D3444"]["eps_0"]["sigma_vs_release_u"] = "0.4023"


def m_floor(ctx):
    global RHO_COLOUR_LEAK
    ctx["_rho"] = RHO_COLOUR_LEAK
    RHO_COLOUR_LEAK = D("1e-16")


def m_repin_value(ctx):
    raw = bytearray(ctx["raw"][f"{C}/results.json"])
    i = re.search(rb'"-?[0-9]\.([0-9]+)e[-+][0-9]+"', bytes(raw)).start(1)  # first mantissa digit of a numeric value
    raw[i] = ord("1") if raw[i] != ord("1") else ord("2")
    ctx["raw"][f"{C}/results.json"] = bytes(raw)
    parse(ctx)


MUTATIONS = (
    ("V2 omission: D2870 removed from the frozen evidence", m_drop("D2870")),
    ("V3 omission: D3441 removed from the frozen evidence", m_drop("D3441")),
    ("cancelling pair: D2835 +d / D2845 -d at eps^+1 (subtotal unchanged)", m_cancelling_pair),
    ("insufficient endpoint n: GL n = 64 put in place of tanh-sinh for the V2 endpoint integrals", m_endpoint_n),
    ("wrong scale: mu^2 = 1 transport with ln(1/m_t) instead of ln(1/m_t^2)", m_flag("mut_wrong_scale")),
    ("wrong measure: exp with exp(gamma_E eps) instead of exp(2 gamma_E eps)", m_flag("mut_wrong_measure")),
    ("phase: every per-helicity value complex-conjugated (spin sums unchanged)", m_phase),
    ("mask misuse: spin-summed 2Im zero applied per helicity", m_mask_im),
    ("unmask: V3 eps^-2 structural zero replaced by 1e-30 in D3387", m_unmask),
    ("p5/mh: per-helicity values taken from the p5_json + mh_pin chart and presented as closure", m_chart_swap),
    ("hidden common shift (ours): all per-helicity values x (1 + 1e-20)", m_common_shift_ours),
    ("hidden common shift (release): +-++ ab-channel cells x (1 + 2e-14) at 1 TeV", m_common_shift_release),
    ("Class A anchor: common shift x (1 + 1e-22)", m_class_a_shift),
    ("Class A anchor: self-energy sign flipped", m_class_a_sign),
    ("wrong denominator: 20,481 and 18,504 labels swapped", m_denominator),
    ("tampered frozen byte (one digit)", m_tamper_frozen),
    ("isolation: n = 48 claimed converged for D3441/D3444 eps^0", m_isolation),
    ("check floor RHO_COLOUR_LEAK / 10", m_floor),
    ("re-pin gate: one digit changed in a value of the current Class C results.json", m_repin_value),
)


def run_mutations(base_rows):
    global CLAIMS, RHO_COLOUR_LEAK
    passing = {n for n, ok, _ in base_rows if ok}
    out, ok_all = [], True
    pristine = load()
    for label, fn in MUTATIONS:
        claims0, rho0 = dict(CLAIMS), RHO_COLOUR_LEAK
        ctx = copy.deepcopy(pristine)
        fn(ctx)
        rows, _ = run(ctx)
        CLAIMS, RHO_COLOUR_LEAK = claims0, rho0
        failing = [n for n, ok, _ in rows if not ok and n in passing]
        failing += [n for n, ok, _ in rows if not ok and n.endswith("without exception")]
        refused = bool(failing)
        ok_all &= refused
        out.append({"mutation": label, "refused": refused, "gates_failing": len(failing), "example": failing[0] if failing else ""})
        print(f"{'REFUSED ' if refused else 'ACCEPTED'} {label}  ({len(failing)} gates)  {failing[0][:100] if failing else ''}")
    return out, ok_all


# ----------------------------------------------------------------------------------------------- main
def build_results(rows, res, mutations=None):
    return {
        "schema": "pp-tth/gg-closed-higgs-open-top-nonabelian-vertex-v2v3-check/1",
        "scope": "Independent numerical check of the 16 bare Class C V2 and V3 routes (Feynman gauge, HV, opposite-beam reference) at the archived 500 GeV and authors' 1 TeV events. A check, not a result: no released Class C value, uncertainty or coverage statement is changed, and nothing about full Class C, gauge invariance or channel coverage is inferred.",
        "review_milestone_sha256": REVIEW_SHA, "target_commit": TARGET_COMMIT,
        "check_floor": {"name": "u_check (per-helicity, release-added)", "definition": "u_release + RHO_COLOUR_LEAK * leak(h, c) * |cell|", "RHO_COLOUR_LEAK": str(RHO_COLOUR_LEAK),
                        "leak": "max(|<B|G|other channel>|, |<B|G|delta delta>|) / |<B|G|this channel>| with the producer-chart Born (JSON p5)",
                        "status": "named check-side allowance; the released per-helicity u is unchanged"},
        "results": res,
        "gates": {"count": len(rows), "passed": sum(1 for _, ok, _ in rows if ok), "rows": [[n, ok, d] for n, ok, d in rows]},
        "mutations": mutations,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mutations", action="store_true")
    ap.add_argument("--write", action="store_true")
    a = ap.parse_args()
    ctx = load()
    rows, res = run(ctx)
    bad = [r for r in rows if not r[1]]
    for n, ok, d in rows:
        if not ok:
            print(f"FAIL {n}  {d}")
    print(f"{len(rows) - len(bad)}/{len(rows)} gates pass")
    prev = json.loads((HERE / "results.json").read_text()) if (HERE / "results.json").exists() else None
    muts = prev.get("mutations") if prev else None
    mut_ok = True
    if a.mutations:
        muts, mut_ok = run_mutations(rows)
        print(f"{sum(m['refused'] for m in muts)}/{len(muts)} corruptions refused")
    text = json.dumps(build_results(rows, res, muts), indent=1, sort_keys=True) + "\n"
    if a.write:
        (HERE / "results.json").write_text(text)
        print("wrote results.json")
        same = True
    else:
        same = prev is not None and (HERE / "results.json").read_text() == text
        print("results.json reproduced byte for byte" if same else "results.json DIFFERS from the rebuild")
    sys.exit(0 if (not bad and mut_ok and same) else 1)


if __name__ == "__main__":
    main()
