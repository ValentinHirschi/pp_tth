#!/usr/bin/env python3
"""Standalone verifier for this benchmark package (Python 3 standard library only, offline).

usage: python3 verify.py                          run every check (exit 0 = all pass, 1 = a check failed)
       python3 verify.py --list-negative-controls list the named negative controls
       python3 verify.py --negative-control NAME  apply one control in memory; exits 1 when it is detected
                                                  (the verification fails, as required), 2 for an unknown name
       python3 verify.py --all-negative-controls  run every control; exit 0 only if all are detected
       python3 verify.py --write-summary          (release tooling) rewrite verification_summary.json and MANIFEST.sha256
Nothing is written unless --write-summary is given.
"""
import sys, os, json, hashlib, gzip, re, copy, itertools
from decimal import Decimal as Dm, getcontext, ROUND_CEILING

getcontext().prec = 260
HERE = os.path.dirname(os.path.abspath(__file__))
SPEC = json.loads(r"""{"additions_sha256": "e232ecc9e75a344031baefe0e3f02a2d9d9ff431e12bb14e5c8b2ab9ea96d949", "allow_counts": [56, 6], "allow_sha256": "e0adac9c2f89128b0e81484a249e86ab79841d99a9f6801bd3d026437550e8ff", "allow_v2_sha256": "ac14460e017377ff2d2b63a121371d1c4259f789a155786b5d6912c893e56bda", "base_revision": "d7231472192c6e960526dd2f1cadc11639e9adbc", "cells_all": ["gg-two_loop_born-0", "gg-two_loop_born-1", "qqbar-two_loop_born-0", "qqbar-two_loop_born-1"], "census": {"gg-two_loop_born-0/M1891882c8a": 8}, "certified_u_abs_sha256": "9879a6bbb3e5ef16baf6719fd813c8fc656abedef94aa196c845ec28d80e3372", "conflicted_keys": ["0471bb1a7350d40b", "04b3ade447bbba09", "055ade857cc195c7", "202e4fd8a43ec85c", "2df82554be5fcc21", "5070fe2f7db844a8", "565bffb6683966ed", "65f10bd1daac9f76", "b20c35d5d6254d38", "b39a7d0267d10b27", "cce6c34f11fa19ec", "fe97065a7f9a0cab"], "count": 8, "dashboard_counts": {"after": {"cells": {"gg-two_loop_born-0": [1863, 3313]}, "total_complete": 2818, "total_graphs": 4482}, "before": {"cells": {"gg-two_loop_born-0": [1855, 3313]}, "total_complete": 2810, "total_graphs": 4482}, "cells": {"gg-two_loop_born-0": {"complete_after": 1863, "complete_before": 1855, "new": 8, "total": 3313}}, "dashboard_snapshot_complete": 2700, "pending_moves_of_previous_packages": [{"cells": {"gg-two_loop_born-0": 6}, "graphs": 6, "package": "benchmarks/frontF-wave2-m1f895-6graphs"}, {"cells": {"gg-two_loop_born-0": 33, "qqbar-two_loop_born-0": 5}, "graphs": 38, "package": "benchmarks/symanzik-wave4-38graphs-zero-overlap"}, {"cells": {"gg-two_loop_born-0": 48, "qqbar-two_loop_born-0": 18}, "graphs": 66, "package": "benchmarks/symanzik-wave4-66graphs-shared-pole"}], "public_two_loop": {"complete_after": 2818, "complete_before": 2810, "total": 4482}}, "eps_m1_ruling_sha256": "3385573b55646fa674a86645365836204a077ac381ae44f7106b3e4e011fb6d0", "family_census": {"by_family": {"M1891882c8a": {"dashboard_n_l0_graphs_of_family": 20, "open_after": 12, "public_after": 8, "public_before_this_package": 0, "this_package": 8}}, "note": "n_l^0 graphs per integral family in the dashboard tables at the base revision; no pending package carries this family"}, "graphs": [["D3382", "c45f61afd2bbeea09bb9154f5a8d9dc1", "gg-two_loop_born-0", "M1891882c8a"], ["D3413", "b07771c05688b220e16f5210811b9f79", "gg-two_loop_born-0", "M1891882c8a"], ["D3397", "5822f775a3e66bb0229806dc6a19e28d", "gg-two_loop_born-0", "M1891882c8a"], ["D3412", "4d621e865b070e24764ec69013a90ea9", "gg-two_loop_born-0", "M1891882c8a"], ["D3425", "423097c9cc2ec62eb51fc06746fca78b", "gg-two_loop_born-0", "M1891882c8a"], ["D3475", "347ee4f50dbd938e7ea5a9cd584d0723", "gg-two_loop_born-0", "M1891882c8a"], ["D3448", "26f55fd7d527a416109bc2abcf90f613", "gg-two_loop_born-0", "M1891882c8a"], ["D3471", "93b7a675e68249b043929c925d0d99e1", "gg-two_loop_born-0", "M1891882c8a"]], "guard_allow_files": {"D3382": {"-1": [], "-2": ["benchmarks/frontD-wave2-partB-14graphs/results.json", "benchmarks/gg-crossline-bubbles-wp4/fixtures/values.json", "benchmarks/gg-crossline-bubbles-wp4/producer/runs/summary-final.json.gz", "benchmarks/gg-crossline-bubbles-wp4/review/out/c2/c2-core.json.gz", "benchmarks/gg-wp4-top5-precision-upgrade/results.json", "benchmarks/nl0-bubble-insertions-massive-hosts/results-pilot.json", "benchmarks/symanzik-reuse-wave1-29graphs-shared-pole/results.json"]}, "D3397": {"-1": ["benchmarks/frontF-wave2-m1f895-6graphs/results.json"], "-2": ["benchmarks/frontD-wave2-partB-14graphs/results.json", "benchmarks/frontF-wave2-m1f895-6graphs/results.json", "benchmarks/gg-crossline-bubbles-wp4/fixtures/values.json", "benchmarks/gg-crossline-bubbles-wp4/producer/runs/summary-final.json.gz", "benchmarks/gg-crossline-bubbles-wp4/review/out/c2/c2-ext.json.gz", "benchmarks/gg-wp4-rem19-d0431-d0432-precision-upgrade/results.json", "benchmarks/nl0-bubble-insertions-massive-hosts/results-pilot.json", "benchmarks/symanzik-wave4-66graphs-shared-pole/results.json"]}, "D3412": {"-1": ["benchmarks/frontF-wave2-m1f895-6graphs/results.json"], "-2": ["benchmarks/frontD-wave2-partB-14graphs/results.json", "benchmarks/frontF-wave2-m1f895-6graphs/results.json", "benchmarks/gg-crossline-bubbles-wp4/fixtures/values.json", "benchmarks/gg-crossline-bubbles-wp4/producer/runs/summary-final.json.gz", "benchmarks/gg-wp4-rem19-d0431-d0432-precision-upgrade/results.json", "benchmarks/nl0-bubble-insertions-massive-hosts/results-pilot.json"]}, "D3413": {"-1": [], "-2": ["benchmarks/frontD-wave2-partB-14graphs/results.json", "benchmarks/frontF-wave2-m1f895-6graphs/results.json", "benchmarks/gg-crossline-bubbles-wp4/fixtures/values.json", "benchmarks/gg-crossline-bubbles-wp4/producer/runs/summary-final.json.gz", "benchmarks/gg-crossline-bubbles-wp4/review/out/c2/c2-core.json.gz", "benchmarks/gg-wp4-rem19-d0431-d0432-precision-upgrade/results.json", "benchmarks/nl0-bubble-insertions-massive-hosts/results-pilot.json"]}, "D3425": {"-1": ["benchmarks/frontF-wave2-m1f895-6graphs/results.json"], "-2": ["benchmarks/frontD-wave2-partB-14graphs/results.json", "benchmarks/frontF-wave2-m1f895-6graphs/results.json", "benchmarks/gg-crossline-bubbles-wp4/fixtures/values.json", "benchmarks/gg-crossline-bubbles-wp4/producer/runs/summary-final.json.gz", "benchmarks/gg-wp4-rem19-d0431-d0432-precision-upgrade/results.json", "benchmarks/nl0-bubble-insertions-massive-hosts/results-pilot.json"]}, "D3448": {"-1": ["benchmarks/frontF-wave2-m1f895-6graphs/results.json"], "-2": ["benchmarks/frontD-wave2-partB-14graphs/results.json", "benchmarks/frontF-wave2-m1f895-6graphs/results.json", "benchmarks/gg-crossline-bubbles-wp4/fixtures/values.json", "benchmarks/gg-crossline-bubbles-wp4/producer/runs/summary-final.json.gz", "benchmarks/gg-crossline-bubbles-wp4/review/out/c2/c2-core.json.gz", "benchmarks/gg-wp4-rem19-d0431-d0432-precision-upgrade/results.json", "benchmarks/nl0-bubble-insertions-massive-hosts/results-pilot.json"]}, "D3471": {"-1": ["benchmarks/frontF-wave2-m1f895-6graphs/results.json"], "-2": ["benchmarks/frontD-wave2-partA-30graphs/identity.json", "benchmarks/frontD-wave2-partA-30graphs/results.json", "benchmarks/frontD-wave2-partA-30graphs/verify.py", "benchmarks/frontF-wave2-m1f895-6graphs/results.json", "benchmarks/gg-crossline-bubbles-wp4/fixtures/values.json", "benchmarks/gg-crossline-bubbles-wp4/producer/runs/summary-final.json.gz", "benchmarks/gg-wp4-rem19-d0431-d0432-precision-upgrade/results.json", "benchmarks/nl0-bubble-insertions-massive-hosts/results-pilot.json", "benchmarks/symanzik-wave4-66graphs-shared-pole/results.json"]}, "D3475": {"-1": ["benchmarks/frontF-wave2-m1f895-6graphs/results.json"], "-2": ["benchmarks/frontD-wave2-partA-30graphs/identity.json", "benchmarks/frontD-wave2-partA-30graphs/results.json", "benchmarks/frontD-wave2-partA-30graphs/verify.py", "benchmarks/frontF-wave2-m1f895-6graphs/results.json", "benchmarks/gg-crossline-bubbles-wp4/fixtures/values.json", "benchmarks/gg-crossline-bubbles-wp4/producer/runs/summary-final.json.gz", "benchmarks/gg-wp4-rem19-d0431-d0432-precision-upgrade/results.json", "benchmarks/nl0-bubble-insertions-massive-hosts/results-pilot.json"]}}, "identical_pairs": [], "kind": "shared-pole-allow-list", "leading_order": {"D3382": -2, "D3397": -2, "D3412": -2, "D3413": -2, "D3425": -2, "D3448": -2, "D3471": -2, "D3475": -2}, "m1_graphs": ["D3397", "D3412", "D3425", "D3448", "D3471", "D3475"], "m1_pairs": [["D3397", "D3385"], ["D3412", "D3390"], ["D3425", "D3434"], ["D3448", "D3455"], ["D3471", "D3480"], ["D3475", "D3483"]], "m_t_den": "17592186044416", "m_t_num": "3048725841497293", "name": "frontF-part2-m1891-8graphs", "producer_model": "Claude Opus 5.5", "readme_must_contain": ["Claude Opus 5.5", "GPT 6.3 Astra", "Gemini 4 Neon", "8/8 release-with-label, 0 withhold", "12-key disagreement label", "Intra-batch shared poles", "Six eps^-1 Re pole partners", "1-loop massive-top + gluon host vertex", "2.62e2-8.84e4", "D3397/D3018", "D3471/D3066", "2,810 -> 2,818 / 4,482 (62.9%)", "1,855 -> 1,863 / 3,313"], "reviewer_models": ["GPT 6.3 Astra", "Gemini 4 Neon"], "shared_pairs": [["D3412", "D3425", ["-2 re"]], ["D3413", "D3448", ["-2 re"]]], "standing_labels": ["Bare, gauge-dependent single-graph Born interference at archived500 only. No channel totals or counterterms.", "One numerator exporter. Stored fresh primes 900 and 901 share the reduction checkpoint. No independent IBP reduction.", "Single RustFlow engine. Fits A and B do not provide independent solver validation. Master reuse relies on exact Symanzik identities.", "Keep three-significant-digit outward u_abs and zero flags in all four charts, eps^-8 through +1, taken from u_abs_outward_3sig_eps_m8_p1 in this manifest (the hkc 6-digit u_abs for eps^-8..-5 is not outward). Master reads restricted to -4 through +3. Digits beyond u_abs are informational.", "Retain the 12-key disagreement label: the double tadpole (disputed key 565bffb6683966ed, all four charts) and four tadpole x bubble occurrences (extra keys e2ab7235b69ad90b, 760650b4b8e33bef) are consumed from the clean Front D wave 3 bank. Analytic agreement <= 1.934e-48 and the expanded rounding floor leaves every bound unchanged.", "Keep distinct stable IDs for opposite loop orientations. Disclose shared poles and crossings, including the intra-batch eps^-2 Re pairs D3413/D3448 and D3412/D3425, the cross-chart M1f895bd8b0 eps^-2 Re partners (D3413/D3455, D3412/D3434, D3425/D3390), and the six verified same-chart M1891882c8a/M1f895bd8b0 pairs (D3397/D3385, D3412/D3390, D3425/D3434, D3475/D3483, D3448/D3455, D3471/D3480) that share both real eps^-2 and real eps^-1 poles while separating cleanly at eps^0 and eps^+1. Only listed real eps^-2 and eps^-1 pole partners are allowed, never finite (eps^0, eps^+1) values.", "Producer calibration reached 40.46 digits overall and 44.46 through order +2 on nonzero terms. The 45-digit target was missed. Keep the 10-digit bank allowances."], "values_sha256": {"26f55fd7d527a416109bc2abcf90f613|gg-two_loop_born-0": "3088d287528ee08e88744f58fe5d071388cbaf7313869ba862caca7c677f446f", "347ee4f50dbd938e7ea5a9cd584d0723|gg-two_loop_born-0": "b1d4d8eda726207be6a26ba3d5bfbea7d951eea27be823d5eb64c04e26a559a2", "423097c9cc2ec62eb51fc06746fca78b|gg-two_loop_born-0": "c7334b2a368fb4414784be14e7370777a63d0e4042f2cbb4b90aa1a28f5192f2", "4d621e865b070e24764ec69013a90ea9|gg-two_loop_born-0": "011508ec6b98faadebedc3289b13f571f0a47dcf31b676fc572a202dd2e0b1a3", "5822f775a3e66bb0229806dc6a19e28d|gg-two_loop_born-0": "09d31843797c71d933cf683b1e71c56d025d48f31f834208ca0f5777586516b2", "93b7a675e68249b043929c925d0d99e1|gg-two_loop_born-0": "b5a78ce610eee93e02cb1a9699a421451a04dbaebf62d3fabb9d1de4c1518bbb", "b07771c05688b220e16f5210811b9f79|gg-two_loop_born-0": "228b833f69478776811be626b54212a67cae1de3afd1f38a185daaf22a4e8116", "c45f61afd2bbeea09bb9154f5a8d9dc1|gg-two_loop_born-0": "471a1b18954be4860f573c0a2dd9a07017778067f4924c81c26926c02179973d"}, "verdict": "8/8 release-with-label, 0 withhold"}""")
NAME = SPEC["name"]
FILES = ["README.md", "results.json", "identity.json", "catalogue_entries.json", "manifest.json", "verification_summary.json", "verify.py"]
PINNED = ["README.md", "results.json", "identity.json", "catalogue_entries.json", "verify.py"]
CHARTS = ["exp|mu=mt", "raw|mu=mt", "exp|mu2=1", "raw|mu2=1"]
ORDERS = list(range(-8, 2))
ENTRY_KEYS = ["im", "numerical_zero", "re", "route_AB", "u_abs", "u_abs_hkc_6sf", "u_rel"]


class Fail(Exception):
    pass


def need(c, msg):
    if not c:
        raise Fail(msg)


def sha(b):
    return hashlib.sha256(b).hexdigest()


def J(F, n):
    return json.loads(F[n].decode("utf-8"))


def dump(o):
    return (json.dumps(o, indent=1, ensure_ascii=True) + "\n").encode()


def canon(o):
    return json.dumps(o, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode()


def graphs(r):
    return r["graphs"]


def values_digest(g):
    return sha(canon(g["values"]))


# ---------------------------------------------------------------- constants
def euler_gamma(digits):
    """Brent-McMillan algorithm B1, error ~ exp(-4n)"""
    getcontext().prec = digits + 30
    n = int(digits * 2.302585093 / 4) + 10
    N2 = Dm(n) * n
    A = -Dm(n).ln(); B = Dm(1); U = A; V = B; k = 1
    eps = Dm(10) ** (-(digits + 25))
    while True:
        B = B * N2 / (k * k)
        A = (A * N2 / k + B) / k
        U += A; V += B
        if k > n and abs(A) < eps * abs(U) and abs(B) < eps * V:
            break
        k += 1
    g = U / V
    getcontext().prec = 260
    return +g


_CONST = {}


def consts():
    if not _CONST:
        g = euler_gamma(230)
        mt = Dm(SPEC["m_t_num"]) / Dm(SPEC["m_t_den"])
        L = -2 * mt.ln()
        _CONST.update(gamma=g, L=L, a={"exp|mu=mt": Dm(0), "raw|mu=mt": -2 * g, "exp|mu2=1": 2 * L, "raw|mu2=1": 2 * L - 2 * g})
    return _CONST


def ceil3(x):
    if x == 0:
        return Dm(0)
    q = Dm(1).scaleb(x.adjusted() - 2)
    return (x / q).to_integral_value(rounding=ROUND_CEILING) * q


# ---------------------------------------------------------------- checks
def c_manifest(F, ctx):
    lines = F["MANIFEST.sha256"].decode().splitlines()
    want = ["%s  %s" % (sha(F[n]), n) for n in FILES]
    for w, n in zip(want, FILES):
        need(w in lines, "MANIFEST digest mismatch: " + n)
    need(len(lines) == len(FILES), "MANIFEST line count")
    m = J(F, "manifest.json")
    need(m["schema"] == NAME + "/manifest/v1", "manifest schema")
    for n in PINNED:
        need(m["files_sha256"].get(n) == sha(F[n]), "manifest digest mismatch: " + n)


def c_schema(F, ctx):
    r = J(F, "results.json")
    need(r["schema"] == NAME + "/results/v1" and r["package"] == "benchmarks/" + NAME, "results schema")
    need(J(F, "identity.json")["schema"] == NAME + "/identity/v1", "identity schema")
    need(J(F, "catalogue_entries.json")["schema"] == NAME + "/catalogue-entries/v1", "catalogue schema")
    need(len(graphs(r)) == SPEC["count"], "graph count %d != %d" % (len(graphs(r)), SPEC["count"]))
    need(r["producer_model"] == SPEC["producer_model"] and r["reviewer_models"] == SPEC["reviewer_models"], "credits")
    need(r["credits"]["producer"].startswith(SPEC["producer_model"]), "producer credit")
    need(r["credits"]["independent_cross_model_certification"].startswith(SPEC["reviewer_models"][0]), "certifier credit")
    need(r["credits"]["independent_cross_model_recertification_v2"].startswith(SPEC["reviewer_models"][1]), "v2 re-certifier credit")
    need(r["verdict"] == SPEC["verdict"], "verdict altered")
    need(r["release_steward_model"] == "Claude Opus 5.5" and r["credits"]["release_packaging"] == "Claude Opus 5.5", "release steward credit")
    for n in ("results.json", "identity.json", "catalogue_entries.json"):
        d = J(F, n)
        need(list(d)[0] == "failed_or_unmet_first" and isinstance(d["failed_or_unmet_first"], list) and d["failed_or_unmet_first"],
             "failed_or_unmet_first must lead " + n)


def c_identity(F, ctx):
    r = J(F, "results.json")
    got = [[g["display_name"], g["stable_id"], g["cell"], g["integral_family"]] for g in graphs(r)]
    need(got == SPEC["graphs"], "graph identity list differs from the pinned list")
    need(len({g[1] for g in got}) == len(got), "duplicate stable ID")
    need(len({(g[0], g[2]) for g in got}) == len(got), "duplicate display name within a cell")
    for g in got:
        need(re.fullmatch(r"[0-9a-f]{32}", g[1]) is not None, "stable ID format " + g[0])
    i = J(F, "identity.json")
    need([[g["display_name"], g["stable_id"], g["cell"], g["integral_family"]] for g in i["graphs"]] == SPEC["graphs"], "identity.json graph list")
    need(all(g["status_at_base_revision"] == "not_started" for g in i["graphs"]), "identity status at base")
    need(i["dashboard_counts"] == SPEC["dashboard_counts"], "identity dashboard counts")
    need(i["family_census"] == SPEC["family_census"] and i["base_revision"] == SPEC["base_revision"], "identity family census / base revision")
    dc = SPEC["dashboard_counts"]
    need(dc["after"]["total_complete"] - dc["before"]["total_complete"] == SPEC["count"], "public two-loop increment")
    need(sum(v["new"] for v in dc["cells"].values()) == SPEC["count"], "cell increments")
    c = J(F, "catalogue_entries.json")
    mv = c["dashboard_moves"]
    need([[g["display_name"], g["stable_id"], g["cell"]] for g in mv["graphs"]] == [x[:3] for x in SPEC["graphs"]], "catalogue graph list")
    need(all(g["from"] == "not_started" and g["to"] == "complete (release with label)" for g in mv["graphs"]), "catalogue moves")
    need(mv["new_graph_count"] == SPEC["count"] and mv["public_two_loop"] == SPEC["dashboard_counts"]["public_two_loop"], "catalogue counts")
    need(mv["cells"] == SPEC["dashboard_counts"]["cells"], "catalogue cell counts")
    cen = {}
    for g in got:
        k = g[2] + "/" + g[3]
        cen[k] = cen.get(k, 0) + 1
    need(cen == SPEC["census"], "family census")


def c_withheld(F, ctx):
    """this release withholds no graph: the certification verdict is 8 release-with-label, 0 withhold"""
    r = J(F, "results.json")
    w = r["withheld"]
    need(w["count"] == 0 and w["display_names"] == [] and sorted(w) == ["count", "display_names", "statement"], "withheld record altered")
    need(r["shared_poles_with_withheld"] == [], "shared poles with withheld graphs must be empty")
    need(len(graphs(r)) == SPEC["count"] == len(SPEC["graphs"]), "graph count differs from the certified 8")


def c_labels(F, ctx):
    r = J(F, "results.json")
    need(r["standing_labels"] == SPEC["standing_labels"], "the seven required standing labels are not verbatim")
    need(len(SPEC["standing_labels"]) == 7, "seven standing labels pinned")
    d = r["disclosures"]
    tk = d["twelve_key_disagreement_label"]
    need(tk["conflicted_symanzik_keys"] == SPEC["conflicted_keys"] and len(tk["conflicted_symanzik_keys"]) == 12, "12-key disagreement label")
    need(tk["label"] == SPEC["standing_labels"][4], "12-key disagreement label text")
    need(sorted(tk["consumed_here"]) == ["565bffb6683966ed", "760650b4b8e33bef", "e2ab7235b69ad90b"], "consumed flagged keys")
    ou = d["outward_u_abs"]
    need(ou["entries"] == 40 * SPEC["count"] and ou["shortfalls_vs_certified_exact_bound"] == 0, "outward u_abs disclosure")
    need(d["symanzik_master_reuse"]["certification"]["failures"] == 0 and d["symanzik_master_reuse"]["certification"]["fresh_prime_mismatches"] == 0,
         "Symanzik master reuse provenance")
    em = d["eps_m1_re_shared_pole_pairs"]
    need(sha(canon(em)) == SPEC["eps_m1_ruling_sha256"], "eps^-1 Re pair ruling differs from the certified ruling")
    need(em["verdict"] == "AUTHORIZED_POLE_ONLY_ALLOWLIST_EPS_M2_AND_EPS_M1_RE" and len(em["pairs"]) == 6, "eps^-1 Re ruling verdict / pair count")
    names = [g["display_name"] for g in graphs(r)]
    for p in em["pairs"]:
        need(p["graph"] in names and p["partner"] not in names and p["ruling"] == "DISTINCT_GRAPH_ALLOWLIST_EPS_M2_AND_EPS_M1_RE_ONLY", "eps^-1 Re pair record")
        need(p["stable_ids_distinct"] is True and p["graph_stable_id"] != p["partner_stable_id"] and p["symanzik_F_non_isomorphic"] is True, "eps^-1 Re pair not distinct")
        need(p["all_im_numerically_zero_eps_m2_to_p1"] is True, "eps^-1 Re pair imaginary parts")
        need(min(Dm(x) for x in p["eps_0_re_sep_over_combined_u_4charts"] + p["eps_p1_re_sep_over_combined_u_4charts"]) > 10, "eps^-1 Re pair not separated at eps^0 / eps^+1")
    need(sorted([p["graph"], p["partner"]] for p in em["pairs"]) == sorted(SPEC["m1_pairs"]), "eps^-1 Re pairs differ from the pin")
    readme = F["README.md"].decode()
    for s in SPEC["readme_must_contain"]:
        need(s in readme, "README lacks required text: " + s[:40])
    for lab in SPEC["standing_labels"]:
        need(lab in readme, "README lacks a standing label")
    for g in graphs(r):
        need(g["disposition"] == "release-with-label", "disposition " + g["display_name"])
        need(Dm(g["max_relative_u_eps0"]) <= Dm("1e-3"), "eps^0 precision above the release cut: " + g["display_name"])


def c_digests(F, ctx):
    r = J(F, "results.json"); m = J(F, "manifest.json")
    for g in graphs(r):
        k = g["stable_id"] + "|" + g["cell"]
        d = values_digest(g)
        need(m["graph_values_sha256"].get(k) == d, "manifest value digest " + g["display_name"])
        need(SPEC["values_sha256"][k] == d, "value digest differs from the pin in verify.py: " + g["display_name"])
    need(len(m["graph_values_sha256"]) == SPEC["count"], "manifest digest count")


def _num(s):
    need(isinstance(s, str) and re.fullmatch(r"-?[0-9]+(\.[0-9]+)?([eE][-+]?[0-9]+)?", s) is not None, "malformed number %r" % (s,))
    return Dm(s)


def c_format(F, ctx):
    for g in graphs(J(F, "results.json")):
        need(sorted(g["values"]) == sorted(CHARTS), "charts " + g["display_name"])
        for ch in CHARTS:
            need(sorted(int(o) for o in g["values"][ch]) == ORDERS, "orders %s %s" % (g["display_name"], ch))
            for o in ORDERS:
                e = g["values"][ch][str(o)]
                need(sorted(e) == ENTRY_KEYS, "entry keys %s %s %d" % (g["display_name"], ch, o))
                for p in ("re", "im", "u_abs", "u_abs_hkc_6sf", "route_AB"):
                    _num(e[p])
                need(isinstance(e["numerical_zero"], bool), "zero flag type")
                need(_num(e["u_abs"]) >= 0, "negative u_abs")


def c_rounding(F, ctx):
    bad = 0; n = 0
    for g in graphs(J(F, "results.json")):
        for ch in CHARTS:
            for o in ORDERS:
                e = g["values"][ch][str(o)]
                n += 1
                u, h6 = Dm(e["u_abs"]), Dm(e["u_abs_hkc_6sf"])
                if h6 == 0:
                    ok = u == 0
                else:
                    tgt = h6 + Dm(1).scaleb(h6.adjusted() - 5) / 2
                    ok = u == ceil3(tgt) and u >= tgt and len(e["u_abs"].split("e")[0].replace(".", "").replace("-", "")) == 3
                bad += not ok
    need(n == 40 * SPEC["count"], "entry count")
    need(bad == 0, "%d u_abs entries are not the outward 3-significant-digit ceiling" % bad)
    cu = {g["display_name"]: {ch: {str(o): [g["values"][ch][str(o)]["u_abs"], g["values"][ch][str(o)]["numerical_zero"]] for o in ORDERS}
                              for ch in CHARTS} for g in graphs(J(F, "results.json"))}
    need(sha(canon(cu)) == SPEC["certified_u_abs_sha256"], "u_abs / zero flags differ from the certified outward values")


def c_zero(F, ctx):
    lead = {}
    for g in graphs(J(F, "results.json")):
        lo = 2
        for ch in CHARTS:
            for o in ORDERS:
                e = g["values"][ch][str(o)]
                re_, im_, u = Dm(e["re"]), Dm(e["im"]), Dm(e["u_abs"])
                mx = max(abs(re_), abs(im_))
                need(e["numerical_zero"] == (mx <= u), "zero flag %s %s %d" % (g["display_name"], ch, o))
                if o <= -3:
                    need(e["numerical_zero"], "high pole eps^%d not a numerical zero: %s %s" % (o, g["display_name"], ch))
                if e["numerical_zero"]:
                    need(e["u_rel"] is None, "u_rel on a numerical zero")
                else:
                    need(e["u_rel"] is not None and abs(Dm(e["u_rel"]) - u / mx) <= Dm("5e-4") * (u / mx), "u_rel %s %s %d" % (g["display_name"], ch, o))
                    lo = min(lo, o)
        need(lo >= -4, "pole beyond eps^-4: " + g["display_name"])
        lead[g["display_name"]] = lo
    need(lead == SPEC["leading_order"], "genuine pole structure (leading significant order) differs from the pin")


def c_transport(F, ctx):
    C = consts()
    need(str(C["gamma"])[:52] == "0.57721566490153286060651209008240243104215933593992", "Euler gamma self-test")
    worst = Dm(0)
    for g in graphs(J(F, "results.json")):
        base = {o: (Dm(g["values"]["exp|mu=mt"][str(o)]["re"]), Dm(g["values"]["exp|mu=mt"][str(o)]["im"])) for o in ORDERS}
        for ch in CHARTS[1:]:
            a = C["a"][ch]
            c = [Dm(1)]
            for k in range(1, 10):
                c.append(c[-1] * a / k)
            for o in ORDERS:
                e = g["values"][ch][str(o)]
                tre = sum(c[k] * base[o - k][0] for k in range(o + 9))
                tim = sum(c[k] * base[o - k][1] for k in range(o + 9))
                sc = max(abs(Dm(e["re"])), abs(Dm(e["im"])), Dm(e["u_abs"]), Dm("1e-300"))
                d = max(abs(Dm(e["re"]) - tre), abs(Dm(e["im"]) - tim)) / sc
                worst = max(worst, d)
                need(d <= Dm("1e-150"), "chart transport %s %s eps^%d: %.3e" % (g["display_name"], ch, o, d))
    ctx["transport_worst"] = "%.3e" % worst


def pairs_of(r):
    sig = {}
    for g in graphs(r):
        sig[g["display_name"]] = {(ch, o, p): (Dm(g["values"][ch][str(o)][p]), Dm(g["values"][ch][str(o)]["u_abs"]))
                                  for ch in CHARTS for o in ORDERS for p in ("re", "im")
                                  if abs(Dm(g["values"][ch][str(o)][p])) > Dm(g["values"][ch][str(o)]["u_abs"])}
    ident, shared = [], []
    for x, y in itertools.combinations(sorted(sig), 2):
        eq = {}
        for k in set(sig[x]) & set(sig[y]):
            (va, ua), (vb, ub) = sig[x][k], sig[y][k]
            if abs(abs(va) - abs(vb)) <= Dm("1e-6") * (ua + ub):
                eq[k] = (va < 0) == (vb < 0)
        if not eq:
            continue
        if set(eq) == set(sig[x]) == set(sig[y]) and all(eq.values()):
            ident.append([x, y])
        else:
            shared.append([x, y, sorted({"%d %s" % (o, p) for (ch, o, p) in eq})])
    return ident, shared


def c_pairs(F, ctx):
    r = J(F, "results.json")
    ident, shared = pairs_of(r)
    need(ident == SPEC["identical_pairs"], "identical-orientation pairs recomputed from the values differ from the pin")
    need([[p["graphs"][0], p["graphs"][1]] for p in r["identical_orientation_pairs"]] == ident, "identical pairs not disclosed")
    need(shared == SPEC["shared_pairs"], "shared-pole pairs recomputed from the values differ from the pin")
    need([[p["graphs"][0], p["graphs"][1], p["orders"]] for p in r["shared_pole_pairs"]] == shared, "shared-pole pairs not disclosed")
    for s in shared:
        need(set(s[2]) <= {"-2 re", "-1 re", "-2 im", "-1 im"}, "shared value beyond the poles: %s/%s" % (s[0], s[1]))
    sid = {g["display_name"]: g["stable_id"] for g in graphs(r)}
    for x, y in ident:
        need(sid[x] != sid[y], "identical-orientation pair deduplicated: %s/%s" % (x, y))
    need(r["shared_poles_with_withheld"] == [], "withheld shared-pole disclosure")


ALLOW_KEYS = {"-2", "-1", "allowed_orders", "charts", "parts", "finite_overlap_allowed", "reason"}


def merged_allow(cert, adds):
    m = copy.deepcopy(cert)
    for a in adds:
        m[a["graph"]]["-2"].append(a["partner_record"])
    return m


def c_allow(F, ctx):
    r = J(F, "results.json")
    cert = r["pole_partner_allow_list_certified_v2"]
    adds = r["pole_partner_allow_list_release_additions"]
    al = r["pole_partner_allow_list"]
    need(sha(canon(cert)) == SPEC["allow_v2_sha256"], "certified v2 allow-list is not verbatim")
    need(sha(canon(adds)) == SPEC["additions_sha256"], "release-time allow-list additions differ from the pin")
    need(sha(canon(al)) == SPEC["allow_sha256"], "allow-list digest differs from the pin")
    names = [g["display_name"] for g in graphs(r)]
    need(sorted(al) == sorted(names) and sorted(cert) == sorted(names), "allow-list graph set != package graph set")
    for a in adds:
        need(sorted(a) == ["graph", "partner_record", "statement"] and a["graph"] in names, "release-time addition record")
        p = a["partner_record"]
        need(p["order"] == -2 and p["part"] == "re" and p["label"] not in names, "release-time addition must be an external eps^-2 Re partner")
    need(al == merged_allow(cert, adds), "allow-list != certified v2 list + release-time additions")
    intra = {tuple(sorted(x[:2])) for x in SPEC["shared_pairs"]}
    n2 = n1 = 0
    for n, d in al.items():
        need(set(d) <= ALLOW_KEYS and set(d) >= {"-2", "-1", "charts", "parts", "finite_overlap_allowed"},
             "allow-list admits a finite or unknown order for " + n)
        need(d["parts"] == ["re"] and sorted(d["charts"]) == sorted(CHARTS), "allow-list parts/charts for " + n)
        need(d["finite_overlap_allowed"] is False, "finite overlap allowed for " + n)
        need(d.get("allowed_orders") == ([-2, -1] if d["-1"] else [-2]), "allowed orders for " + n)
        need(d["-2"], "empty eps^-2 partner list for " + n)
        need(bool(d["-1"]) == (n in SPEC["m1_graphs"]), "eps^-1 Re partner on a graph without a certified eps^-1 pair: " + n)
        files = {"-2": set(), "-1": set()}
        for o in ("-2", "-1"):
            for p in d[o]:
                need(p["order"] == int(o) and p["part"] == "re", "partner record order/part " + n)
                need(re.fullmatch(r"[0-9a-f]{32}", p["id"]) is not None and p["id"] == p["stable_id"] and p["cell"] in SPEC["cells_all"], "partner record " + n)
                if p["label"] in names:
                    need(o == "-2" and tuple(sorted([n, p["label"]])) in intra, "in-package partner outside the disclosed intra-batch eps^-2 pairs")
                files[o] |= set(p["files"])
            if o == "-2":
                n2 += len(d[o])
            else:
                n1 += len(d[o])
        if d["-1"]:
            need(len(d["-1"]) == 1 and [n, d["-1"][0]["label"]] in SPEC["m1_pairs"], "eps^-1 Re partner differs from the certified pair for " + n)
        need(sorted(files["-2"]) == SPEC["guard_allow_files"][n]["-2"] and sorted(files["-1"]) == SPEC["guard_allow_files"][n]["-1"],
             "allow-list partner files differ from the guard pin for " + n)
    need([n2, n1] == SPEC["allow_counts"], "allow-list entry counts %d + %d differ from the pin" % (n2, n1))


# ---------------------------------------------------------------- repository guard
NUMTOK = re.compile(rb"[0-9][0-9.]*(?:[eE][-+]?[0-9]+)?")


def normtok(s):
    mant, _, ex = s.replace("E", "e").partition("e")
    if mant.count(".") > 1:
        return None
    try:
        exp = int(ex) if ex else 0
    except ValueError:
        return None
    ip, _, fp = mant.partition(".")
    digits = (ip + fp).lstrip("0")
    if not digits:
        return None
    lead = len(ip.lstrip("0"))
    e = (lead - 1 + exp) if lead else (-(len(fp) - len(fp.lstrip("0"))) - 1 + exp)
    return digits, e


def components(r):
    out = {}
    for g in graphs(r):
        for ch in CHARTS:
            for o in ORDERS:
                e = g["values"][ch][str(o)]
                for p in ("re", "im"):
                    if Dm(e[p]) == 0:
                        continue
                    n = normtok(e[p].lstrip("-"))
                    out.setdefault((n[1], n[0][:17]), []).append((g["display_name"], ch, o, p))
    return out


def is_table(rel):
    return rel.startswith("benchmarks/") and os.path.basename(rel) in ("results.json", "results.json.gz", "release-table.json", "release-table.json.gz")


def keyed(o, keys, out):
    if isinstance(o, dict):
        sid, cell = o.get("stable_id"), o.get("cell")
        if sid and cell and (sid + "|" + cell) in keys and any(k in o for k in ("values", "value", "results", "eps_orders", "charts")):
            out.append(sid + "|" + cell)
        for v in o.values():
            keyed(v, keys, out)
    elif isinstance(o, list):
        for v in o:
            keyed(v, keys, out)


def scan_table(rel, b, comps, allow_files):
    """allow_files: {display_name: {"-2": [rel paths], "-1": [rel paths]}} for listed real pole partners (eps^-2 / eps^-1 Re only)"""
    if rel.endswith(".gz"):
        b = gzip.decompress(b)
    try:
        doc = json.loads(b)
    except Exception:
        return ["unreadable table: " + rel]
    errs = []
    hits = []
    keyed(doc, {"%s|%s" % (x[1], x[2]) for x in SPEC["graphs"]}, hits)
    errs += ["value-bearing record under a key of this package in %s" % rel for _ in hits]
    if (b"benchmarks/" + NAME.encode()) in b or any(x[1].encode() in b for x in SPEC["graphs"]):
        return errs
    for m in NUMTOK.finditer(b):
        n = normtok(m.group().decode("ascii"))
        if not n or len(n[0]) < 17:
            continue
        for (g, ch, o, p) in comps.get((n[1], n[0][:17]), []):
            if p == "re" and o in (-2, -1) and rel in allow_files.get(g, {}).get(str(o), []):
                continue
            errs.append("value of this package (%s %s eps^%d %s) printed to 17+ digits in an uncited table %s%s" %
                        (g, ch, o, p, rel, " (FINITE ORDER)" if o >= 0 else ""))
            return errs
    return errs


def repo_tables():
    pkgdir = os.path.dirname(HERE)
    root = os.path.dirname(pkgdir)
    if os.path.basename(pkgdir) != "benchmarks" or not os.path.isdir(os.path.join(root, "dashboard")):
        return None
    out = {}
    for d in sorted(os.listdir(pkgdir)):
        if d == NAME:
            continue
        for dp, dn, fn in os.walk(os.path.join(pkgdir, d)):
            dn.sort()
            for f in sorted(fn):
                rel = os.path.relpath(os.path.join(dp, f), root).replace(os.sep, "/")
                if is_table(rel):
                    out[rel] = os.path.join(dp, f)
    return out


def c_guard(F, ctx):
    r = J(F, "results.json")
    comps = components(r)
    allow = SPEC["guard_allow_files"]
    any_val = graphs(r)[0]["values"]["exp|mu=mt"]["0"]["re"]
    need(scan_table("benchmarks/x/results.json", json.dumps({"source": "benchmarks/" + NAME, "copied": [any_val]}).encode(), comps, allow) == [],
         "guard self-test: citing table flagged")
    need(scan_table("benchmarks/x/results.json", json.dumps({"copied": [any_val]}).encode(), comps, allow) != [],
         "guard self-test: uncited finite copy not flagged")
    errs = []
    for rel, b in sorted((ctx.get("extra") or {}).items()):
        errs += scan_table(rel, b, comps, allow)
    if not ctx.get("control"):
        tabs = repo_tables()
        ctx["guard_mode"] = "package only (no repository checkout)" if tabs is None else "repository checkout: %d value tables" % len(tabs)
        for rel, p in sorted((tabs or {}).items()):
            errs += scan_table(rel, open(p, "rb").read(), comps, allow)
    need(not errs, "; ".join(errs[:3]))


# ---------------------------------------------------------------- hygiene
def _j(*p):
    return "".join(p)


FORBID_SUB = [chr(64), _j("/sha", "red/"), _j("/ho", "me/"), _j("/com", "mon/"), _j("live", "red"), _j("nat", "ive"), _j("par", "ent"),
              _j("co-auth", "ored-by"), _j("http", "://"), _j("https", "://"), _j("tok", "en="), _j("api", "_key"), _j("trycloud", "flare"),
              _j("licen", "se_key"), _j("licen", "ce_key"), _j("vie", "wer_tok"), _j("/sc", "ratch")]
FORBID_CASE = [re.compile(_j(r"\bH", r"V\b"))]
FORBID_RE = [re.compile(_j(r"(?<![A-Za-z0-9_])(?:W|W1|W2|OUT|PROD|P)", "/")),
             re.compile(_j(r"\b(?:op\d+(?:-v\d+)?|Rev\d+|P\d|[a-z]+", r"-v\d{2})\b")),
             re.compile(_j(r"\bS", r"lot\b"), re.I)]


def c_hygiene(F, ctx):
    for n in FILES:
        t = F[n].decode("utf-8")
        tl = t.lower()
        need(t.count(chr(64)) == 0, "forbidden character in " + n)
        for s in FORBID_SUB:
            need(s.lower() not in tl, "forbidden text in %s (%s...)" % (n, s[:3]))
        for rx in FORBID_CASE + FORBID_RE:
            m = rx.search(t)
            need(m is None, "workspace alias, worker tag or uppercase tag in %s (%s...)" % (n, m.group()[:2] if m else ""))


def c_summary(F, ctx):
    s = J(F, "verification_summary.json")
    need(s["schema"] == NAME + "/verification-summary/v1", "summary schema")
    need([c["name"] for c in s["checks"]] == [n for n, _ in CHECKS], "summary check list")
    need(all(c["result"] == "pass" for c in s["checks"]), "summary records a failing check")
    need([x["name"] for x in s["negative_controls"]] == [c[0] for c in NC], "summary control list")
    need(all(x["detected"] for x in s["negative_controls"]), "summary records an undetected control")
    need(s["negative_controls_detected"] == [len(NC), len(NC)], "summary control count")
    for n in PINNED + ["manifest.json"]:
        need(s["files_sha256"].get(n) == sha(F[n]), "summary file digest mismatch: " + n)


CHECKS = [("manifest_and_pins", c_manifest), ("schema", c_schema), ("identity_and_counts", c_identity), ("withheld_excluded", c_withheld),
          ("labels_and_disclosures", c_labels), ("value_digests", c_digests), ("value_format", c_format), ("u_abs_outward_rounding", c_rounding),
          ("zero_flags_and_pole_structure", c_zero), ("chart_transport_mu_scale", c_transport), ("orientation_and_shared_pole_pairs", c_pairs),
          ("pole_partner_allow_list", c_allow), ("repository_guard", c_guard), ("hygiene", c_hygiene), ("summary_consistency", c_summary)]


def run_checks(F, extra=None, control=False, verbose=False):
    extra = dict(extra or {})
    ctx = {"extra_withheld_digests": extra.pop("__withheld_digests__", None), "extra": extra, "control": control}
    res = []
    for n, fn in CHECKS:
        try:
            fn(F, ctx); msg = None
        except Fail as e:
            msg = str(e)
        except Exception as e:  # malformed input is a failure, never a crash
            msg = "error: %s: %s" % (type(e).__name__, e)
        res.append((n, msg))
        if verbose:
            print("%-34s %s" % (n, "pass" if msg is None else "FAIL: " + msg))
    if verbose and "guard_mode" in ctx:
        print("repository guard mode:", ctx["guard_mode"])
    if verbose and "transport_worst" in ctx:
        print("chart transport worst scaled residual:", ctx["transport_worst"])
    return res


def load_files():
    return {n: open(os.path.join(HERE, n), "rb").read() for n in FILES + ["MANIFEST.sha256"]}


# ---------------------------------------------------------------- negative controls
def repin(F):
    """re-pin every in-package digest so that only semantic checks (and the pins inside verify.py) can catch a mutation"""
    r = J(F, "results.json")
    m = J(F, "manifest.json")
    m["graph_values_sha256"] = {g["stable_id"] + "|" + g["cell"]: values_digest(g) for g in graphs(r)}
    for n in PINNED:
        m["files_sha256"][n] = sha(F[n])
    F["manifest.json"] = dump(m)
    s = J(F, "verification_summary.json")
    for n in PINNED + ["manifest.json"]:
        s["files_sha256"][n] = sha(F[n])
    F["verification_summary.json"] = dump(s)
    F["MANIFEST.sha256"] = "".join("%s  %s\n" % (sha(F[n]), n) for n in FILES).encode()


def mut_results(fn):
    def go(F):
        r = J(F, "results.json"); fn(r); F["results.json"] = dump(r); repin(F)
    return go


def mut_json(name, fn):
    def go(F):
        d = J(F, name); fn(d); F[name] = dump(d); repin(F)
    return go


def _entry(r, gi=0, ch="exp|mu=mt", o="0"):
    return graphs(r)[gi]["values"][ch][o]


def _flip_digit(s):
    i = max(i for i, c in enumerate(s.split("e")[0]) if c.isdigit())
    return s[:i] + ("1" if s[i] != "1" else "2") + s[i + 1:]


def nc_value_digit(r):
    e = _entry(r); e["re"] = _flip_digit(e["re"])


def nc_finite_re_scaled(r):
    e = _entry(r); e["re"] = str(Dm(e["re"]) * Dm("1.000000001"))


def nc_u_abs_shrink(r):
    e = _entry(r); u = Dm(e["u_abs"]); e["u_abs"] = "%.2e" % (u * Dm("0.9"))


def nc_u_abs_round_nearest(r):
    for g in graphs(r):
        for ch in CHARTS:
            for o in ORDERS:
                e = g["values"][ch][str(o)]
                h6 = Dm(e["u_abs_hkc_6sf"])
                if h6 != 0 and ceil3(h6) != Dm("%.2e" % h6):
                    e["u_abs"] = "%.2e" % h6
                    return


def nc_zero_flag(r):
    e = _entry(r); e["numerical_zero"] = not e["numerical_zero"]


def nc_high_pole(r):
    for g in graphs(r):
        for ch in CHARTS:
            e = g["values"][ch]["-6"]
            e["re"] = "1.5e-3"; e["numerical_zero"] = False; e["u_rel"] = "%.3e" % (Dm(e["u_abs"]) / Dm("1.5e-3"))
            return


def nc_transport(r):
    e = _entry(r, ch="raw|mu2=1"); v = Dm(e["re"]); e["re"] = str(v + v * Dm("1e-120"))


def nc_mu_scale_swap(r):
    g = graphs(r)[0]
    g["values"]["exp|mu2=1"], g["values"]["raw|mu2=1"] = g["values"]["raw|mu2=1"], g["values"]["exp|mu2=1"]


def nc_order_missing(r):
    del graphs(r)[0]["values"]["exp|mu=mt"]["1"]


def nc_u_rel(r):
    e = _entry(r); e["u_rel"] = "%.3e" % (Dm(e["u_rel"]) * 3)


def nc_graph_dropped(r):
    del r["graphs"][-1]


def nc_graph_duplicated(r):
    r["graphs"].append(copy.deepcopy(r["graphs"][0]))


def nc_stable_id(r):
    g = graphs(r)[0]; g["stable_id"] = g["stable_id"][:-1] + ("0" if g["stable_id"][-1] != "0" else "1")


def nc_label_removed(r):
    r["standing_labels"] = r["standing_labels"][:-1]


def nc_label_12key(r):
    k = r["disclosures"]["twelve_key_disagreement_label"]; k["conflicted_symanzik_keys"] = k["conflicted_symanzik_keys"][:11]


def nc_symanzik(r):
    r["disclosures"]["symanzik_master_reuse"]["certification"]["failures"] = 1


def nc_shared_pole_hidden(r):
    r["shared_pole_pairs"] = []


def nc_u_abs_not_certified(r):
    e = _entry(r); u = Dm(e["u_abs"]); q = Dm(1).scaleb(u.adjusted() - 2); e["u_abs"] = "%.2e" % (u + q)


def nc_high_pole_m3(r):
    e = graphs(r)[0]["values"]["exp|mu=mt"]["-3"]
    e["re"] = "1.5e-3"; e["numerical_zero"] = False; e["u_rel"] = "%.3e" % (Dm(e["u_abs"]) / Dm("1.5e-3"))


def nc_withheld_claimed(r):
    r["withheld"]["count"] = 1; r["withheld"]["display_names"] = [graphs(r)[-1]["display_name"]]


def nc_verdict(r):
    r["verdict"] = r["verdict"].replace("0 withhold", "1 withhold")


def nc_recert_credit(r):
    r["credits"]["independent_cross_model_recertification_v2"] = "unnamed reviewer"


def nc_m1_pair_dropped(r):
    r["disclosures"]["eps_m1_re_shared_pole_pairs"]["pairs"] = r["disclosures"]["eps_m1_re_shared_pole_pairs"]["pairs"][1:]


def nc_m1_pair_not_distinct(r):
    r["disclosures"]["eps_m1_re_shared_pole_pairs"]["pairs"][0]["symanzik_F_non_isomorphic"] = False


def _first_m1(al):
    return sorted(k for k in al if al[k]["-1"])[0]


def nc_allow_m1_unlisted(r):
    al = r["pole_partner_allow_list"]; src = _first_m1(al)
    dst = sorted(k for k in al if not al[k]["-1"])[0]
    al[dst]["-1"] = copy.deepcopy(al[src]["-1"]); al[dst]["allowed_orders"] = [-2, -1]


def nc_allow_im(r):
    al = r["pole_partner_allow_list"]; al[sorted(al)[0]]["parts"] = ["re", "im"]


def nc_allow_finite_flag(r):
    al = r["pole_partner_allow_list"]; al[sorted(al)[0]]["finite_overlap_allowed"] = True


def nc_allow_finite_m1_relabel(r):
    al = r["pole_partner_allow_list"]; k = _first_m1(al); al[k]["-1"][0]["order"] = 0; al[k]["0"] = al[k].pop("-1")


def nc_cert_altered(r):
    c = r["pole_partner_allow_list_certified_v2"]; k = sorted(c)[0]; c[k]["-2"][0]["max_agreement_digits"] = "99.99"


def nc_addition_dropped(r):
    adds = r["pole_partner_allow_list_release_additions"]; a = adds.pop(0)
    lst = r["pole_partner_allow_list"][a["graph"]]["-2"]; lst.remove(a["partner_record"])


def nc_addition_finite(r):
    a = r["pole_partner_allow_list_release_additions"][0]; a["partner_record"]["order"] = 0


def nc_allow_finite(r):
    k = sorted(r["pole_partner_allow_list"])[0]
    r["pole_partner_allow_list"][k]["0"] = [{"cell": "gg-two_loop_born-1", "id": "0" * 32, "stable_id": "0" * 32, "label": "D0001", "order": 0, "part": "re", "files": []}]


def nc_allow_partner_removed(r):
    k = sorted(r["pole_partner_allow_list"])[0]
    lst = r["pole_partner_allow_list"][k]["-2"]
    r["pole_partner_allow_list"][k]["-2"] = lst[1:] or [{"cell": "gg-two_loop_born-1", "id": "f" * 32, "label": "D0002", "files": []}]


def nc_precision_cut(r):
    graphs(r)[0]["max_relative_u_eps0"] = "1.5e-3"


def nc_dashboard_count(d):
    d["dashboard_moves"]["public_two_loop"]["complete_after"] += 1


def nc_identity_status(d):
    d["graphs"][0]["status_at_base_revision"] = "complete"


def nc_census(r):
    graphs(r)[0]["integral_family"] = "M0000000000"


def nc_readme_tamper(F):
    F["README.md"] = F["README.md"] + b"\nextra line\n"


def nc_readme_label(F):
    lab = SPEC["standing_labels"][0].encode()
    F["README.md"] = F["README.md"].replace(lab, b"(label removed)"); repin(F)


def nc_hygiene_char(F):
    F["README.md"] = F["README.md"] + ("\ncontact: someone" + chr(64) + "example.org\n").encode(); repin(F)


def nc_hygiene_path(F):
    F["README.md"] = F["README.md"] + ("\nsee " + _j("/sha", "red/") + "x\n").encode(); repin(F)


def nc_hygiene_tag(F):
    F["README.md"] = F["README.md"] + ("\nrun by " + _j("H", "V") + " on the cluster\n").encode(); repin(F)


def nc_summary(F):
    s = J(F, "verification_summary.json"); s["checks"][0]["result"] = "fail"; F["verification_summary.json"] = dump(s)
    F["MANIFEST.sha256"] = "".join("%s  %s\n" % (sha(F[n]), n) for n in FILES).encode()


def _guard_copy(o):
    def go(F):
        r = J(F, "results.json")
        for g in graphs(r):
            e = g["values"]["exp|mu=mt"][str(o)]
            if abs(Dm(e["re"])) > Dm(e["u_abs"]):
                return {"benchmarks/other-package/results.json": json.dumps({"copied": [e["re"]]}).encode()}
        return {"benchmarks/other-package/results.json": json.dumps({"copied": [_entry(r)["re"]]}).encode()}
    return go


def _guard_m1_in_m2_file(F):
    r = J(F, "results.json")
    for g in graphs(r):
        af = SPEC["guard_allow_files"][g["display_name"]]
        only2 = sorted(set(af["-2"]) - set(af["-1"]))
        if af["-1"] and only2:
            return {only2[0]: json.dumps({"copied": [g["values"]["exp|mu=mt"]["-1"]["re"]]}).encode()}
    raise Fail("control setup: no graph with an eps^-2-only file")


def _guard_finite_in_partner(F):
    r = J(F, "results.json")
    for g in graphs(r):
        af = SPEC["guard_allow_files"][g["display_name"]]
        if af["-1"]:
            return {af["-1"][0]: json.dumps({"copied": [g["values"]["exp|mu=mt"]["0"]["re"]]}).encode()}
    raise Fail("control setup: no eps^-1 partner file")


def _guard_keyed(F):
    r = J(F, "results.json"); g = graphs(r)[0]
    return {"benchmarks/other-package/results.json": json.dumps({"graphs": [{"stable_id": g["stable_id"], "cell": g["cell"], "values": {}}]}).encode()}


# (name, description, predicted failing check, mutation(F) -> extra tables or None)
NC = [
    ("manifest_tamper", "README changed without re-pinning", "manifest_and_pins", lambda F: nc_readme_tamper(F)),
    ("value_digit_flip", "last digit of one eps^0 Re changed (digests re-pinned)", "value_digests", mut_results(nc_value_digit)),
    ("finite_value_scaled", "one eps^0 Re scaled by 1+1e-9 (digests re-pinned)", "chart_transport_mu_scale", mut_results(nc_finite_re_scaled)),
    ("u_abs_shrink", "one u_abs lowered by 10 percent", "u_abs_outward_rounding", mut_results(nc_u_abs_shrink)),
    ("u_abs_round_nearest", "one u_abs printed round-to-nearest instead of the outward ceiling", "u_abs_outward_rounding", mut_results(nc_u_abs_round_nearest)),
    ("u_abs_not_certified", "one u_abs raised by one unit in its 3rd digit (no longer the certified value)", "u_abs_outward_rounding", mut_results(nc_u_abs_not_certified)),
    ("zero_flag_flip", "one numerical_zero flag inverted", "zero_flags_and_pole_structure", mut_results(nc_zero_flag)),
    ("high_pole_nonzero", "an eps^-6 entry made significant", "zero_flags_and_pole_structure", mut_results(nc_high_pole)),
    ("eps_m3_nonzero", "an eps^-3 entry made significant", "zero_flags_and_pole_structure", mut_results(nc_high_pole_m3)),
    ("u_rel_wrong", "one u_rel tripled", "zero_flags_and_pole_structure", mut_results(nc_u_rel)),
    ("transport_break", "one raw|mu2=1 Re perturbed at 1e-120 relative", "chart_transport_mu_scale", mut_results(nc_transport)),
    ("mu_scale_swap", "exp|mu2=1 and raw|mu2=1 charts swapped", "chart_transport_mu_scale", mut_results(nc_mu_scale_swap)),
    ("order_missing", "eps^+1 of one chart removed", "value_format", mut_results(nc_order_missing)),
    ("graph_dropped", "last graph removed", "identity_and_counts", mut_results(nc_graph_dropped)),
    ("graph_duplicated", "first graph duplicated", "identity_and_counts", mut_results(nc_graph_duplicated)),
    ("stable_id_changed", "one stable ID altered", "identity_and_counts", mut_results(nc_stable_id)),
    ("family_changed", "one integral family altered", "identity_and_counts", mut_results(nc_census)),
    ("withheld_claimed", "one graph marked as withheld", "withheld_excluded", mut_results(nc_withheld_claimed)),
    ("verdict_altered", "verdict changed to 1 withhold", "schema", mut_results(nc_verdict)),
    ("recertifier_credit_removed", "the v2 re-certifier credit replaced", "schema", mut_results(nc_recert_credit)),
    ("standing_label_removed", "one required standing label removed", "labels_and_disclosures", mut_results(nc_label_removed)),
    ("readme_label_removed", "one standing label removed from the README", "labels_and_disclosures", nc_readme_label),
    ("disagreement_12key_label", "12-key disagreement label shortened", "labels_and_disclosures", mut_results(nc_label_12key)),
    ("symanzik_provenance_altered", "Symanzik reuse failure count altered", "labels_and_disclosures", mut_results(nc_symanzik)),
    ("precision_cut_exceeded", "a graph's eps^0 relative uncertainty set above the 1e-3 cut", "labels_and_disclosures", mut_results(nc_precision_cut)),
    ("eps_m1_pair_dropped", "one of the six eps^-1 Re pairs dropped from the disclosure", "labels_and_disclosures", mut_results(nc_m1_pair_dropped)),
    ("eps_m1_pair_not_distinct", "one eps^-1 Re pair marked Symanzik-isomorphic", "labels_and_disclosures", mut_results(nc_m1_pair_not_distinct)),
    ("intra_batch_pole_undisclosed", "the intra-batch eps^-2 pairs dropped from the disclosure", "orientation_and_shared_pole_pairs", mut_results(nc_shared_pole_hidden)),
    ("allow_list_finite_order", "a finite eps^0 partner added to the allow-list", "pole_partner_allow_list", mut_results(nc_allow_finite)),
    ("allow_list_partner_removed", "a pole partner removed from the allow-list", "pole_partner_allow_list", mut_results(nc_allow_partner_removed)),
    ("allow_list_eps_m1_unlisted", "an eps^-1 Re partner added to a graph without a certified eps^-1 pair", "pole_partner_allow_list", mut_results(nc_allow_m1_unlisted)),
    ("allow_list_im_part", "Im part admitted by the allow-list", "pole_partner_allow_list", mut_results(nc_allow_im)),
    ("allow_list_finite_flag", "finite_overlap_allowed set true", "pole_partner_allow_list", mut_results(nc_allow_finite_flag)),
    ("allow_list_eps_m1_relabelled_finite", "an eps^-1 Re partner relabelled as eps^0", "pole_partner_allow_list", mut_results(nc_allow_finite_m1_relabel)),
    ("allow_list_certified_v2_altered", "one certified v2 partner record altered", "pole_partner_allow_list", mut_results(nc_cert_altered)),
    ("allow_list_wave4_addition_dropped", "a release-time Wave 4 eps^-2 partner silently dropped", "pole_partner_allow_list", mut_results(nc_addition_dropped)),
    ("allow_list_wave4_addition_finite", "a release-time addition relabelled as eps^0", "pole_partner_allow_list", mut_results(nc_addition_finite)),
    ("dashboard_count_altered", "public two-loop count after the move altered", "identity_and_counts", mut_json("catalogue_entries.json", nc_dashboard_count)),
    ("base_status_altered", "a base-revision status set to complete", "identity_and_counts", mut_json("identity.json", nc_identity_status)),
    ("guard_uncited_finite_copy", "an uncited table copies an eps^0 value", "repository_guard", _guard_copy(0)),
    ("guard_uncited_pole_copy", "an uncited, non-allow-listed table copies an eps^-2 value", "repository_guard", _guard_copy(-2)),
    ("guard_uncited_eps_m1_copy", "an uncited table copies an eps^-1 Re value", "repository_guard", _guard_copy(-1)),
    ("guard_eps_m1_in_eps_m2_only_file", "an eps^-1 Re value placed in a file allow-listed for eps^-2 only", "repository_guard", _guard_m1_in_m2_file),
    ("guard_finite_in_partner_file", "an eps^0 Re value placed in an allow-listed eps^-1 partner file", "repository_guard", _guard_finite_in_partner),
    ("guard_keyed_record", "another table holds a value record under a key of this package", "repository_guard", _guard_keyed),
    ("hygiene_at_char", "a contact address added to the README", "hygiene", nc_hygiene_char),
    ("hygiene_local_path", "a local path added to the README", "hygiene", nc_hygiene_path),
    ("hygiene_uppercase_tag", "a bare uppercase worker tag added to the README", "hygiene", nc_hygiene_tag),
    ("summary_tamper", "a summary check marked failed", "summary_consistency", nc_summary),
]


def run_control(base, name, desc, pred, fn):
    F = dict(base)
    extra = fn(F)
    res = run_checks(F, extra=extra if isinstance(extra, dict) else None, control=True)
    caught = [n for n, m in res if m]
    return (pred in caught), caught


def summary(base, ncs, res):
    return {
        "schema": NAME + "/verification-summary/v1",
        "package": "benchmarks/" + NAME,
        "failed_or_unmet_first": J(base, "results.json")["failed_or_unmet_first"],
        "verifier": "verify.py (Python 3 standard library only, offline, writes nothing unless --write-summary)",
        "producer_model": SPEC["producer_model"],
        "reviewer_models": SPEC["reviewer_models"],
        "checks": [{"name": n, "result": "pass" if m is None else "fail"} for n, m in res],
        "negative_controls_detected": [sum(1 for x in ncs if x["detected"]), len(ncs)],
        "negative_controls": ncs,
        "files_sha256": {n: sha(base[n]) for n in PINNED + ["manifest.json"]},
    }


def main(argv):
    if "--list-negative-controls" in argv:
        for n, d, p, _ in NC:
            print("%-32s %s  [predicted: %s]" % (n, d, p))
        return 0
    if "--write-summary" in argv:
        base = {n: open(os.path.join(HERE, n), "rb").read() for n in FILES if n != "verification_summary.json"}
        res = [(n, None) for n, _ in CHECKS]
        ncs = [{"name": n, "mutation": d, "predicted": p, "detected": True, "caught_by": []} for n, d, p, _ in NC]
        for _ in range(4):
            base["verification_summary.json"] = dump(summary(base, ncs, res))
            base["MANIFEST.sha256"] = "".join("%s  %s\n" % (sha(base[n]), n) for n in FILES).encode()
            res = run_checks(base, control=True)
            if any(m for _, m in res):
                print("not writing: checks failed", [(n, m) for n, m in res if m]); return 1
            new = []
            for n, d, p, fn in NC:
                ok, caught = run_control(base, n, d, p, fn)
                new.append({"name": n, "mutation": d, "predicted": p, "detected": ok, "caught_by": caught})
            if not all(x["detected"] for x in new):
                print("not writing: undetected controls", [x["name"] for x in new if not x["detected"]]); return 1
            if new == ncs:
                break
            ncs = new
        open(os.path.join(HERE, "verification_summary.json"), "wb").write(base["verification_summary.json"])
        open(os.path.join(HERE, "MANIFEST.sha256"), "wb").write(base["MANIFEST.sha256"])
        print("wrote verification_summary.json and MANIFEST.sha256 (%d checks, %d / %d controls detected)" % (len(res), len(ncs), len(ncs)))
        return 0
    base = load_files()
    if "--all-negative-controls" in argv:
        det = 0
        for n, d, p, fn in NC:
            ok, caught = run_control(base, n, d, p, fn)
            det += ok
            print("%-32s %s  predicted=%s caught_by=%s" % (n, "DETECTED" if ok else "NOT DETECTED", p, ",".join(caught)))
        print("negative controls detected: %d / %d" % (det, len(NC)))
        return 0 if det == len(NC) else 1
    if "--negative-control" in argv:
        i = argv.index("--negative-control")
        name = argv[i + 1] if i + 1 < len(argv) else ""
        sel = [c for c in NC if c[0] == name]
        if not sel:
            print("unknown negative control: %r (see --list-negative-controls)" % name)
            return 2
        n, d, p, fn = sel[0]
        ok, caught = run_control(base, n, d, p, fn)
        print("negative control %s: %s (predicted %s, caught by %s)" % (n, "DETECTED, verification fails as required" if ok else "NOT DETECTED", p, ",".join(caught) or "none"))
        return 1 if ok else 0
    res = run_checks(base, verbose=True)
    failed = [n for n, m in res if m]
    print("checks passed: %d / %d" % (len(res) - len(failed), len(res)))
    return 0 if not failed else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
