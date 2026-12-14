#!/usr/bin/env python3
"""Self-contained verifier for benchmarks/frontF-wave3-mc49b-4graphs (Python 3 standard library only, offline).

python3 verify.py                          run every check (exit 0 on success)
python3 verify.py --list-negative-controls list the named negative controls
python3 verify.py --negative-control NAME  apply one control in memory; exit 1 when it is detected (as required), 2 for an unknown name
python3 verify.py --all-negative-controls  run every control; exit 0 only when all are detected
python3 verify.py --write-summary          (maintainers) rewrite verification_summary.json and MANIFEST.sha256
"""
import copy, gzip, hashlib, itertools, json, os, re, sys
from decimal import Decimal as Dm, getcontext, ROUND_CEILING, ROUND_HALF_EVEN, ROUND_DOWN

getcontext().prec = 260
HERE = os.path.dirname(os.path.abspath(__file__))
SPEC = json.loads(r"""{"allow_list_note": "empty and binding: no graph needs an allow list under the 16-digit rule; the eps^-1 shared UV poles are disclosed in eps_m1_shared_uv_pole_disclosure", "base_revision": "1118e6e8c127e89c9ab5f5fa38ee3fa19d1704cf", "census": {"gg-two_loop_born-0/Mc49b92b1ca": 4}, "certified_u_abs_sha256": "709739615b72b95d36de070ae09c2113b976fcb0a5be4e78bed4b9206d40fbb4", "conflicted_keys": ["0471bb1a7350d40b", "04b3ade447bbba09", "055ade857cc195c7", "202e4fd8a43ec85c", "2df82554be5fcc21", "5070fe2f7db844a8", "565bffb6683966ed", "65f10bd1daac9f76", "b20c35d5d6254d38", "b39a7d0267d10b27", "cce6c34f11fa19ec", "fe97065a7f9a0cab"], "count": 4, "dashboard_counts": {"after": {"cells": {"gg-two_loop_born-0": [1867, 3313]}, "open": 1660, "total_complete": 2822, "total_graphs": 4482}, "before": {"cells": {"gg-two_loop_born-0": [1863, 3313]}, "open": 1664, "total_complete": 2818, "total_graphs": 4482}, "cells": {"gg-two_loop_born-0": {"complete_after": 1867, "complete_before": 1863, "new": 4, "total": 3313}}, "dashboard_snapshot_complete": 2818, "pending_moves_of_previous_packages": [], "public_two_loop": {"complete_after": 2822, "complete_before": 2818, "total": 4482}, "unchanged_cells": {"n_l^1 (gg-two_loop_born-1 + qqbar-two_loop_born-1)": [530, 530], "qqbar-two_loop_born-0": [425, 639]}}, "eps_m1_disclosure_sha256": "c8b6b66c6b4f575e7e07331982531caf9aa2c08f791f6372a968ec56e9d74193", "eps_m1_partners": [["D5437", "D1073", "cd5bc822f38ff743f8b3fce0ff2a6b98"], ["D5557", "D1085", "cf08ff13cce793210e99daca66f29646"], ["D5676", "D1096", "80fe9a8fa0025f875092517a77675ff0"], ["D5677", "D1097", "df37f7a0e888271748f1a8221062d8c8"]], "family_census": {"by_family": {"Mc49b92b1ca": {"dashboard_n_l0_graphs_of_family": 24, "open_after": 20, "public_after": 4, "public_before_this_package": 0, "this_package": 4}}, "note": "n_l^0 graphs per integral family in the dashboard tables at the base revision; no pending package carries this family"}, "graphs": [["D5437", "71fc94c4cc060c4f8520c2cc4b3023f4", "gg-two_loop_born-0", "Mc49b92b1ca"], ["D5557", "2b708537cd5dae9133ccd09d883a1a7a", "gg-two_loop_born-0", "Mc49b92b1ca"], ["D5676", "2128d4cef2a46101babfef71d02d5d62", "gg-two_loop_born-0", "Mc49b92b1ca"], ["D5677", "a4b63930e323fb95af04b42971567a92", "gg-two_loop_born-0", "Mc49b92b1ca"]], "guard_allow_files": {"D5437": ["benchmarks/bubble-wp3-d0431-d0432-long-total/fixtures/inputs/bub54-values.json.gz", "benchmarks/gg-light-bubble-three-point26/fixtures/values.json.gz", "benchmarks/gg-nl1-443-finite-remainder/results.json", "benchmarks/gg-threepoint26-wp5-next7-precision-upgrade/results.json"], "D5557": ["benchmarks/bubble-wp3-d0431-d0432-long-total/fixtures/inputs/bub54-values.json.gz", "benchmarks/gg-light-bubble-three-point26/fixtures/review-predictions-frozen.json", "benchmarks/gg-light-bubble-three-point26/fixtures/values.json.gz", "benchmarks/gg-light-bubble-three-point26/review/independent-review.json", "benchmarks/gg-nl1-443-finite-remainder/results.json", "benchmarks/gg-threepoint26-wp5-next7-precision-upgrade/results.json"], "D5676": ["benchmarks/bubble-wp3-d0431-d0432-long-total/fixtures/inputs/bub54-values.json.gz", "benchmarks/gg-light-bubble-three-point26/fixtures/values.json.gz", "benchmarks/gg-nl1-443-finite-remainder/results.json", "benchmarks/gg-threepoint26-wp5-next7-precision-upgrade/results.json"], "D5677": ["benchmarks/bubble-wp3-d0431-d0432-long-total/fixtures/inputs/bub54-values.json.gz", "benchmarks/gg-light-bubble-three-point26/fixtures/values.json.gz", "benchmarks/gg-nl1-443-finite-remainder/results.json", "benchmarks/gg-threepoint26-wp5-next7-precision-upgrade/results.json"]}, "inputs_sha256": {"certification_milestone": "d333f3d138daa61b645f968f2a8ec4ead2e7f37daf92548b2e19733593c6d041", "certification_release_manifest": "035beecd2fcd7414cb83307af0e4dd1ce172929f78f174cadbaccd26335d0fb0", "producer_hkc_contract_D5437": "7287a0fc738669f2630cf67f3fbc95d2340bf0d7620fa428714d9fac69cf3ca6", "producer_hkc_contract_D5557": "b9559302db3c7dd5d0a37643abd0840c20596316bbca861a40ca8cfe6d878da4", "producer_hkc_contract_D5676": "7586d5bc3dd596c9a6f2a7fea85cecde2d7f9b5c8f254aaa99dffaed67a7f5f2", "producer_hkc_contract_D5677": "1899a914aece09b9bb4de3b05e4fe0b1007f9ef400e93b3f41f9ec756c576503", "producer_milestone": "01526b8118d6e51b17d1c2bc575e49346f718be4cf1e378491c8a709b45b482e", "producer_results": "a56ab08dbb73d1d920947699d21c4d5bb409cbe30ffc73bcf4f847d73bcc3689"}, "integral_charts": ["FamId", "FamBeam", "FamHeavy", "FamBeamHeavy"], "leading_order": {"D5437": -1, "D5557": -1, "D5676": -1, "D5677": -1}, "m_t_den": "17592186044416", "m_t_num": "3048725841497293", "name": "frontF-wave3-mc49b-4graphs", "partitions": {"release_shared_pole_allowlist": [], "release_zero_overlap": ["D5437", "D5557", "D5676", "D5677"], "withhold": []}, "producer_model": "Gemini 4 Neon", "readme_must_contain": ["Gemini 4 Neon", "Claude Opus 5.5", "4/4 release_zero_overlap, 0 release_shared_pole_allowlist, 0 withhold", "12-key disagreement label", "eps^-1 shared UV pole disclosure", "identical one-loop UV 1/eps pole", "release_allow_list", "2,818 -> 2,822 / 4,482 (63.0%)", "1,863 -> 1,867 / 3,313", "1,664 -> 1,660", "425 / 639", "530 / 530"], "reviewer_models": ["Claude Opus 5.5"], "standing_labels": ["Bare, gauge-dependent single-graph Born interference at archived500 only. No channel totals or counterterms.", "One numerator exporter. Stored fresh primes 900 and 901 share the reduction checkpoint. No independent IBP reduction.", "Single RustFlow engine. Fits A and B do not provide independent solver validation. Master reuse relies on exact Symanzik identities; the s00001111 sector (2 masters per chart) was computed locally under compact bank4 mass_mode=branch, chart by chart.", "Keep three-significant-digit outward u_abs and zero flags in all four charts, eps^-8 through +1, taken from u_abs_outward_3sig_eps_m8_p1 in this manifest. Master reads restricted to -4 through +3. Digits beyond u_abs are informational.", "Retain the 12-key disagreement label: the double tadpole (disputed key 565bffb6683966ed), disputed keys b20c35d5d6254d38 and 202e4fd8a43ec85c, and extra keys 573e6e1f43dc55fb, e2ab7235b69ad90b, 1f36cf9559f02351, 760650b4b8e33bef are consumed from the clean Front D wave 3 bank; analytic agreement <= 1.934e-48 where checked and the expanded rounding floor leaves every bound unchanged.", "Keep distinct stable IDs for opposite loop orientations. Disclose the shared real leading eps^-1 UV pole of each graph with its n_l = 1 light-quark-bubble partner (D5437/D1073, D5557/D1085, D5676/D1096, D5677/D1097; 12.3-15.3 matching digits, 0 matches at >= 16 digits). Never share finite values."], "values_sha256": {"2128d4cef2a46101babfef71d02d5d62|gg-two_loop_born-0": "de01dc6cc5272213be178b75f74c1d9798d290c34488ffc4e5d3c7fa0df281dc", "2b708537cd5dae9133ccd09d883a1a7a|gg-two_loop_born-0": "e011581a87ec2239994a35c709ae147fbebf3676d35c574bc9ac24d7237246ab", "71fc94c4cc060c4f8520c2cc4b3023f4|gg-two_loop_born-0": "c80c0bbfbfdf0c82a2e0cc3c4e16f04e1dabf2613f1df7882e9743900d204a64", "a4b63930e323fb95af04b42971567a92|gg-two_loop_born-0": "b7f8d3c200e09b44ed466129dbc85240c428fda26496f4f8c821211b930b3cb9"}, "verdict": "4/4 release_zero_overlap, 0 release_shared_pole_allowlist, 0 withhold"}""")
NAME = SPEC["name"]
FILES = ["README.md", "results.json", "identity.json", "catalogue_entries.json", "manifest.json", "verification_summary.json", "verify.py"]
PINNED = ["README.md", "results.json", "identity.json", "catalogue_entries.json", "verify.py"]
CHARTS = ["exp|mu=mt", "raw|mu=mt", "exp|mu2=1", "raw|mu2=1"]
ORDERS = list(range(-8, 2))
ENTRY_KEYS = ["im", "numerical_zero", "re", "route_AB", "u_abs", "u_abs_hkc_6sf", "u_rel"]
KMIN = 12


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
    need(m["base_revision"] == SPEC["base_revision"], "manifest base revision")
    need(m["inputs_sha256"] == SPEC["inputs_sha256"], "pinned input digests differ from verify.py")


def c_schema(F, ctx):
    r = J(F, "results.json")
    need(r["schema"] == NAME + "/results/v1" and r["package"] == "benchmarks/" + NAME, "results schema")
    need(J(F, "identity.json")["schema"] == NAME + "/identity/v1", "identity schema")
    need(J(F, "catalogue_entries.json")["schema"] == NAME + "/catalogue-entries/v1", "catalogue schema")
    need(len(graphs(r)) == SPEC["count"], "graph count %d != %d" % (len(graphs(r)), SPEC["count"]))
    need(r["producer_model"] == SPEC["producer_model"] and r["reviewer_models"] == SPEC["reviewer_models"], "credits")
    need(r["credits"]["producer"].startswith(SPEC["producer_model"]), "producer credit")
    need(r["credits"]["independent_cross_model_certification"].startswith(SPEC["reviewer_models"][0]), "certifier credit")
    need(r["verdict"] == SPEC["verdict"], "verdict altered")
    need(r["release_steward_model"] == "Claude Opus 5.5" and r["credits"]["release_packaging"] == "Claude Opus 5.5", "release steward credit")
    for n in ("results.json", "identity.json", "catalogue_entries.json", "manifest.json"):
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
    need([g["integral_chart"] for g in graphs(r)] == SPEC["integral_charts"], "integral charts differ from the pin")
    i = J(F, "identity.json")
    need([[g["display_name"], g["stable_id"], g["cell"], g["integral_family"]] for g in i["graphs"]] == SPEC["graphs"], "identity.json graph list")
    need(all(g["status_at_base_revision"] == "not_started" for g in i["graphs"]), "identity status at base")
    need(i["dashboard_counts"] == SPEC["dashboard_counts"], "identity dashboard counts")
    need(i["family_census"] == SPEC["family_census"] and i["base_revision"] == SPEC["base_revision"], "identity family census / base revision")
    dc = SPEC["dashboard_counts"]
    need(dc["after"]["total_complete"] - dc["before"]["total_complete"] == SPEC["count"], "public two-loop increment")
    need(dc["before"]["open"] - dc["after"]["open"] == SPEC["count"], "open count decrement")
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
    """this release withholds no graph: the certification verdict is 4 release_zero_overlap, 0 withhold"""
    r = J(F, "results.json")
    w = r["withheld"]
    need(w["count"] == 0 and w["display_names"] == [] and sorted(w) == ["count", "display_names", "statement"], "withheld record altered")
    need(r["shared_poles_with_withheld"] == [], "shared poles with withheld graphs must be empty")
    need(len(graphs(r)) == SPEC["count"] == len(SPEC["graphs"]), "graph count differs from the certified 4")
    need(r["certified_partitions"] == SPEC["partitions"], "certified partitions altered")


def c_labels(F, ctx):
    r = J(F, "results.json")
    m = J(F, "manifest.json")
    need(r["standing_labels"] == SPEC["standing_labels"], "the six required standing labels are not verbatim")
    need(m["standing_labels"] == SPEC["standing_labels"], "manifest standing labels are not verbatim")
    need(len(SPEC["standing_labels"]) == 6, "six standing labels pinned")
    for g in graphs(r):
        need(g["standing_labels"] == "all six standing_labels of this release apply", "per-graph standing-label reference " + g["display_name"])
    for blk, where in ((r.get("eps_m1_shared_uv_pole_disclosure"), "results.json"), (m.get("eps_m1_shared_uv_pole_disclosure"), "manifest.json")):
        need(blk is not None, "eps_m1_shared_uv_pole_disclosure missing from " + where)
        need(sha(canon(blk)) == SPEC["eps_m1_disclosure_sha256"], "eps_m1_shared_uv_pole_disclosure is not the certified block verbatim in " + where)
    blk = r["eps_m1_shared_uv_pole_disclosure"]
    names = [g["display_name"] for g in graphs(r)]
    need(sorted(blk) == sorted(names), "disclosure must cover every graph of the release")
    for n, d in blk.items():
        need([n, d["partner_label"], d["partner_stable_id"]] in SPEC["eps_m1_partners"], "disclosed partner differs from the pin: " + n)
        need(d["orders"] == [-1] and sorted(d["charts"]) == sorted(CHARTS) and d["parts"] == ["re", "im"], "disclosure scope (eps^-1 only) " + n)
        need(d["hits_ge16_sig"] == 0 and d["partner_cell"] == "gg-two_loop_born-1" and d["partner_label"] not in names, "disclosure partner record " + n)
        need(all(v["consistent_within_u"] is True for v in d["consistency_vs_partner_precision_value"].values()), "disclosure consistency " + n)
        need(Dm(d["max_agreement_digits"]) < 16, "disclosed agreement reaches 16 digits: " + n)
    ra = r["release_allow_list"]
    need(ra == {} and r["release_allow_list_note"] == SPEC["allow_list_note"], "release allow-list must stay empty and binding")
    need(r["intra_batch_shared_poles"] == [], "intra-batch shared poles must be empty")
    d = r["disclosures"]
    tk = d["twelve_key_disagreement_label"]
    need(tk["label"] == SPEC["standing_labels"][4], "12-key disagreement label text")
    need(tk["conflicted_symanzik_keys"] == SPEC["conflicted_keys"] and len(tk["conflicted_symanzik_keys"]) == 12, "12-key disagreement label")
    ou = d["outward_u_abs"]
    need(ou["entries"] == 40 * SPEC["count"] and ou["shortfalls_vs_certified_exact_bound"] == 0, "outward u_abs disclosure")
    sm = d["symanzik_master_reuse"]["certification"]
    need(sm["failures"] == 0 and sm["fresh_prime_mismatches"] == 0 and sm["witness_failures"] == 0, "Symanzik master reuse provenance")
    readme = F["README.md"].decode()
    for s in SPEC["readme_must_contain"]:
        need(s in readme, "README lacks required text: " + s[:40])
    for lab in SPEC["standing_labels"]:
        need(lab in readme, "README lacks a standing label")
    for n, d in blk.items():
        need("%s/%s" % (n, d["partner_label"]) in readme and d["partner_stable_id"] in readme, "README lacks the eps^-1 partner disclosure for " + n)
    for g in graphs(r):
        need(g["disposition"] == "release_zero_overlap", "disposition " + g["display_name"])
        need(Dm(g["max_relative_u_eps0"]) <= Dm("1e-3"), "eps^0 precision above the release cut: " + g["display_name"])


def c_digests(F, ctx):
    r = J(F, "results.json"); m = J(F, "manifest.json")
    for g in graphs(r):
        k = g["stable_id"] + "|" + g["cell"]
        d = values_digest(g)
        need(m["graph_values_sha256"].get(k) == d, "manifest value digest " + g["display_name"])
        need(SPEC["values_sha256"].get(k) == d, "value digest differs from the pin in verify.py: " + g["display_name"])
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
                if o >= -4 and not e["numerical_zero"]:
                    need(len(e["re"].lstrip("-").replace(".", "").split("e")[0].split("E")[0].lstrip("0")) >= 150, "value precision lost %s %s %d" % (g["display_name"], ch, o))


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
                    tgt = h6 + Dm(1).scaleb(h6.adjusted() - 5) / 2   # exact propagated bound <= 6-digit print + half a unit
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
                if o <= -2:
                    need(e["numerical_zero"], "pole eps^%d not a numerical zero: %s %s" % (o, g["display_name"], ch))
                if o <= -5:
                    need(re_ == 0 and im_ == 0 and u == 0, "eps^%d must be an exact zero: %s %s" % (o, g["display_name"], ch))
                if e["numerical_zero"]:
                    need(e["u_rel"] is None, "u_rel on a numerical zero")
                else:
                    need(e["u_rel"] is not None and abs(Dm(e["u_rel"]) - u / mx) <= Dm("5e-4") * (u / mx), "u_rel %s %s %d" % (g["display_name"], ch, o))
                    lo = min(lo, o)
        lead[g["display_name"]] = lo
        rel = {ch: Dm(g["values"][ch]["0"]["u_abs"]) / max(abs(Dm(g["values"][ch]["0"]["re"])), abs(Dm(g["values"][ch]["0"]["im"]))) for ch in CHARTS}
        need(all(abs(Dm(g["relative_u_eps0"][ch]) - rel[ch]) <= Dm("5e-4") * rel[ch] for ch in CHARTS), "relative_u_eps0 " + g["display_name"])
        need(abs(Dm(g["max_relative_u_eps0"]) - max(rel.values())) <= Dm("5e-4") * max(rel.values()), "max_relative_u_eps0 " + g["display_name"])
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
    shared = []
    for x, y in itertools.combinations(sorted(sig), 2):
        eq = set()
        for k in set(sig[x]) & set(sig[y]):
            (va, ua), (vb, ub) = sig[x][k], sig[y][k]
            if abs(abs(va) - abs(vb)) <= ua + ub:
                eq.add(k)
        if eq:
            shared.append([x, y, sorted({"%d %s" % (o, p) for (ch, o, p) in eq})])
    return shared


def _rk(x, k):
    return x.quantize(Dm(1).scaleb(x.adjusted() - k + 1), rounding=ROUND_HALF_EVEN)


def c_pairs(F, ctx):
    r = J(F, "results.json")
    need(pairs_of(r) == [], "intra-batch shared values within combined u_abs recomputed from the values")
    # no 12-digit coincidence between distinct graphs on any chart, order or part (tuple keys)
    seen = {}
    for g in graphs(r):
        for ch in CHARTS:
            for o in ORDERS:
                for p in ("re", "im"):
                    v = Dm(g["values"][ch][str(o)][p])
                    if v == 0:
                        continue
                    key = (_rk(abs(v), KMIN).adjusted(), str(_rk(abs(v), KMIN).scaleb(-_rk(abs(v), KMIN).adjusted())))
                    seen.setdefault(key, set()).add(g["display_name"])
    need(all(len(s) == 1 for s in seen.values()), "12-digit intra-batch collision between distinct graphs")
    # the leading genuine eps^-1 coefficient is chart invariant up to the numerically-zero eps^-4..-2 remnants (certified >= 48 digits)
    for g in graphs(r):
        b = g["values"]["exp|mu=mt"]["-1"]
        sc = max(abs(Dm(b["re"])), abs(Dm(b["im"])))
        for ch in CHARTS[1:]:
            e = g["values"][ch]["-1"]
            d = max(abs(Dm(e["re"]) - Dm(b["re"])), abs(Dm(e["im"]) - Dm(b["im"])))
            need(d <= Dm("1e-45") * sc and d <= Dm(e["u_abs"]), "eps^-1 not chart invariant: " + g["display_name"])
    need(r["shared_poles_with_withheld"] == [], "withheld shared-pole disclosure")


# ---------------------------------------------------------------- repository guard
NUMTOK = re.compile(rb"[0-9]+(?:\.[0-9]*)?(?:[eE][-+]?[0-9]+)?")


def normtok(s):
    mant, _, ex = s.replace("E", "e").partition("e")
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


def _dec(digits, e):
    return Dm("0." + digits).scaleb(e + 1)


def components(r):
    """{(exponent, 11-digit prefix): [(graph, chart, order, part, value)]} with +-1 neighbours so that carries are never missed"""
    out = {}
    for g in graphs(r):
        for ch in CHARTS:
            for o in ORDERS:
                e = g["values"][ch][str(o)]
                for p in ("re", "im"):
                    v = Dm(e[p])
                    if v == 0:
                        continue
                    n = normtok(e[p].lstrip("-"))
                    q = int(n[0][:11].ljust(11, "0"))
                    for d in (-1, 0, 1):
                        x = q + d
                        key = (n[1] - 1, 99999999999) if x < 10 ** 10 else (n[1] + 1, 10000000000) if x >= 10 ** 11 else (n[1], x)
                        out.setdefault(key, []).append((g["display_name"], ch, o, p, abs(v)))
    return out


def agree(tok_digits, tok_exp, v):
    n = min(len(tok_digits), 60)
    tv = _dec(tok_digits, tok_exp)
    if tv == _rk(v, len(tok_digits)) or tv == v.quantize(Dm(1).scaleb(v.adjusted() - len(tok_digits) + 1), rounding=ROUND_DOWN):
        return len(tok_digits)
    for k in range(n - 1, KMIN - 1, -1):
        if _rk(tv, k) == _rk(v, k):
            return k
    return KMIN if abs(tv - v) <= Dm("1e-12") * v else 0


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
    """allow_files: {display_name: [rel paths]} of the disclosed eps^-1 shared-UV-pole partner files.
    Fails on: any >= 16-digit agreement; any >= 12-digit agreement on eps^0 / eps^+1 or on eps^-8..-2;
    any >= 12-digit eps^-1 agreement outside the disclosed partner files of that graph."""
    if rel.endswith(".gz"):
        b = gzip.decompress(b)
    errs = []
    if is_table(rel):
        try:
            doc = json.loads(b)
        except Exception:
            return ["unreadable table: " + rel]
        hits = []
        keyed(doc, {"%s|%s" % (x[1], x[2]) for x in SPEC["graphs"]}, hits)
        errs += ["value-bearing record under a key of this package in %s" % rel for _ in hits]
        if (b"benchmarks/" + NAME.encode()) in b or any(x[1].encode() in b for x in SPEC["graphs"]):
            return errs
    for m in NUMTOK.finditer(b):
        if m.end() - m.start() < KMIN:
            continue
        n = normtok(m.group().decode("ascii"))
        if not n or len(n[0]) < KMIN:
            continue
        for (g, ch, o, p, v) in comps.get((n[1], int(n[0][:11])), []):
            k = agree(n[0], n[1], v)
            if k < KMIN:
                continue
            if k < 16 and o == -1 and rel in allow_files.get(g, []):
                continue
            errs.append("value of this package (%s %s eps^%d %s) agrees to %d digits in %s%s" %
                        (g, ch, o, p, k, rel, " (FINITE ORDER)" if o >= 0 else ""))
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
    for rel in sorted({f for fs in SPEC["guard_allow_files"].values() for f in fs}):
        p = os.path.join(root, *rel.split("/"))
        if os.path.isfile(p):
            out[rel] = p
    return out


def c_guard(F, ctx):
    r = J(F, "results.json")
    comps = components(r)
    allow = SPEC["guard_allow_files"]
    need(sorted(allow) == sorted(J(F, "results.json")["eps_m1_shared_uv_pole_disclosure"]), "guard allow files do not match the disclosure")
    for n, d in r["eps_m1_shared_uv_pole_disclosure"].items():
        need(sorted(d["files"]) == allow[n], "disclosed partner files differ from the guard pin for " + n)
    g0 = graphs(r)[0]
    v0 = g0["values"]["exp|mu=mt"]["0"]["re"]
    need(scan_table("benchmarks/x/results.json", json.dumps({"source": "benchmarks/" + NAME, "copied": [v0]}).encode(), comps, allow) == [],
         "guard self-test: citing table flagged")
    need(scan_table("benchmarks/x/results.json", json.dumps({"copied": [v0]}).encode(), comps, allow) != [],
         "guard self-test: uncited finite copy not flagged")
    errs = []
    for rel, b in sorted((ctx.get("extra") or {}).items()):
        errs += scan_table(rel, b, comps, allow)
    if not ctx.get("control"):
        tabs = repo_tables()
        ctx["guard_mode"] = "package only (no repository checkout)" if tabs is None else "repository checkout: %d value tables and disclosed partner files" % len(tabs)
        for rel, p in sorted((tabs or {}).items()):
            errs += scan_table(rel, open(p, "rb").read(), comps, allow)
    need(not errs, "; ".join(errs[:3]))


# ---------------------------------------------------------------- hygiene
def _j(*p):
    return "".join(p)


FORBID_SUB = [chr(64), _j("/sha", "red/"), _j("/ho", "me/"), _j("/com", "mon/"), _j("live", "red"), _j("nat", "ive"), _j("par", "ent"),
              _j("co-auth", "ored-by"), _j("http", "://"), _j("https", "://"), _j("tok", "en="), _j("api", "_key"), _j("trycloud", "flare"),
              _j("licen", "se_key"), _j("licen", "ce_key"), _j("vie", "wer_tok"), _j("/sc", "ratch"), _j("/t", "mp/")]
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
          ("zero_flags_and_pole_structure", c_zero), ("chart_transport_mu_scale", c_transport), ("intra_batch_and_eps_m1_invariance", c_pairs),
          ("repository_guard", c_guard), ("hygiene", c_hygiene), ("summary_consistency", c_summary)]


def run_checks(F, extra=None, control=False, verbose=False):
    ctx = {"extra": dict(extra or {}), "control": control}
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
    try:
        m["graph_values_sha256"] = {g["stable_id"] + "|" + g["cell"]: values_digest(g) for g in graphs(r)}
    except Exception:
        pass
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


def nc_value_missing(r):
    del _entry(r)["im"]


def nc_value_corrupt(r):
    _entry(r)["re"] = "1.9x83e-9"


def nc_value_truncated(r):
    e = _entry(r, o="1"); v = Dm(e["re"]); e["re"] = "%.15e" % v


def nc_finite_re_scaled(r):
    e = _entry(r); e["re"] = str(Dm(e["re"]) * Dm("1.000000001"))


def nc_u_abs_shrink(r):
    e = _entry(r); u = Dm(e["u_abs"]); e["u_abs"] = "%.2e" % (u * Dm("0.9"))


def nc_u_abs_shortfall_all(r):
    for g in graphs(r):
        for ch in CHARTS:
            for o in ORDERS:
                e = g["values"][ch][str(o)]
                if Dm(e["u_abs"]) != 0:
                    e["u_abs"] = "%.2e" % (Dm(e["u_abs_hkc_6sf"]) * Dm("0.999"))


def nc_u_abs_round_nearest(r):
    for g in graphs(r):
        for ch in CHARTS:
            for o in ORDERS:
                e = g["values"][ch][str(o)]
                h6 = Dm(e["u_abs_hkc_6sf"])
                if h6 != 0 and ceil3(h6 + Dm(1).scaleb(h6.adjusted() - 5) / 2) != Dm("%.2e" % h6):
                    e["u_abs"] = "%.2e" % h6
                    return


def nc_u_abs_hkc_raised(r):
    """raise the 6-digit hkc print so that the published 3-digit value falls short of the exact bound"""
    for g in graphs(r):
        for ch in CHARTS:
            for o in ORDERS:
                e = g["values"][ch][str(o)]
                if Dm(e["u_abs"]) != 0:
                    e["u_abs_hkc_6sf"] = "%.5e" % (Dm(e["u_abs"]) * Dm("1.0001"))
                    return


def nc_u_abs_not_certified(r):
    e = _entry(r); u = Dm(e["u_abs"]); q = Dm(1).scaleb(u.adjusted() - 2); e["u_abs"] = "%.2e" % (u + q)


def nc_zero_flag(r):
    e = _entry(r); e["numerical_zero"] = not e["numerical_zero"]


def nc_high_pole(r):
    e = graphs(r)[0]["values"]["exp|mu=mt"]["-6"]
    e["re"] = "1.5e-3"; e["numerical_zero"] = False; e["u_rel"] = "%.3e" % (Dm(e["u_abs"]) / Dm("1.5e-3"))


def nc_eps_m2_nonzero(r):
    e = graphs(r)[0]["values"]["exp|mu=mt"]["-2"]
    e["re"] = "1.5e-3"; e["numerical_zero"] = False; e["u_rel"] = "%.3e" % (Dm(e["u_abs"]) / Dm("1.5e-3"))


def nc_transport(r):
    e = _entry(r, ch="raw|mu2=1"); v = Dm(e["re"]); e["re"] = str(v + v * Dm("1e-120"))


def nc_mu_scale_swap(r):
    g = graphs(r)[0]
    g["values"]["exp|mu2=1"], g["values"]["raw|mu2=1"] = g["values"]["raw|mu2=1"], g["values"]["exp|mu2=1"]


def nc_order_missing(r):
    del graphs(r)[0]["values"]["exp|mu=mt"]["1"]


def nc_chart_missing(r):
    del graphs(r)[0]["values"]["raw|mu2=1"]


def nc_chart_added(r):
    graphs(r)[0]["values"]["raw|mu=2mt"] = copy.deepcopy(graphs(r)[0]["values"]["raw|mu=mt"])


def nc_u_rel(r):
    e = _entry(r); e["u_rel"] = "%.3e" % (Dm(e["u_rel"]) * 3)


def nc_graph_dropped(r):
    del r["graphs"][-1]


def nc_graph_duplicated(r):
    r["graphs"].append(copy.deepcopy(r["graphs"][0]))


def nc_stable_id(r):
    g = graphs(r)[0]; g["stable_id"] = g["stable_id"][:-1] + ("0" if g["stable_id"][-1] != "0" else "1")


def nc_census(r):
    graphs(r)[0]["integral_family"] = "M0000000000"


def nc_label_removed(r):
    r["standing_labels"] = r["standing_labels"][:-1]


def nc_label_altered(r):
    r["standing_labels"][3] = r["standing_labels"][3].replace("three-significant-digit", "six-significant-digit")


def nc_label_12key(r):
    k = r["disclosures"]["twelve_key_disagreement_label"]; k["conflicted_symanzik_keys"] = k["conflicted_symanzik_keys"][:11]


def nc_symanzik(r):
    r["disclosures"]["symanzik_master_reuse"]["certification"]["failures"] = 1


def nc_disclosure_missing(r):
    del r["eps_m1_shared_uv_pole_disclosure"]


def nc_disclosure_entry_dropped(r):
    d = r["eps_m1_shared_uv_pole_disclosure"]; del d[sorted(d)[0]]


def nc_disclosure_altered(r):
    d = r["eps_m1_shared_uv_pole_disclosure"]; d[sorted(d)[0]]["max_agreement_digits"] = "11.00"


def nc_disclosure_finite(r):
    d = r["eps_m1_shared_uv_pole_disclosure"]; d[sorted(d)[0]]["orders"] = [-1, 0]


def nc_manifest_disclosure_missing(d):
    del d["eps_m1_shared_uv_pole_disclosure"]


def nc_manifest_labels_missing(d):
    d["standing_labels"] = d["standing_labels"][1:]


def nc_allow_list_nonempty(r):
    r["release_allow_list"] = {graphs(r)[0]["display_name"]: {"-1": ["D1073"]}}


def nc_intra_claimed(r):
    r["intra_batch_shared_poles"] = [["D5437", "D5557"]]


def nc_intra_collision(r):
    graphs(r)[1]["values"] = copy.deepcopy(graphs(r)[0]["values"])


def nc_withheld_claimed(r):
    r["withheld"]["count"] = 1; r["withheld"]["display_names"] = [graphs(r)[-1]["display_name"]]


def nc_partition(r):
    r["certified_partitions"]["withhold"] = [graphs(r)[-1]["display_name"]]


def nc_verdict(r):
    r["verdict"] = r["verdict"].replace("0 withhold", "1 withhold")


def nc_cert_credit(r):
    r["credits"]["independent_cross_model_certification"] = "unnamed reviewer"


def nc_producer_credit(r):
    r["producer_model"] = "unknown producer"


def nc_precision_cut(r):
    graphs(r)[0]["max_relative_u_eps0"] = "1.5e-3"


def nc_dashboard_count(d):
    d["dashboard_moves"]["public_two_loop"]["complete_after"] += 1


def nc_identity_status(d):
    d["graphs"][0]["status_at_base_revision"] = "complete"


def nc_inputs_sha(d):
    k = sorted(d["inputs_sha256"])[0]; v = d["inputs_sha256"][k]; d["inputs_sha256"][k] = ("0" if v[0] != "0" else "1") + v[1:]


def nc_readme_tamper(F):
    F["README.md"] = F["README.md"] + b"\nextra line\n"


def nc_results_sha_mismatch(F):
    F["results.json"] = F["results.json"].replace(b'"verdict"', b'"verdict" ', 1)


def nc_readme_label(F):
    lab = SPEC["standing_labels"][0].encode()
    F["README.md"] = F["README.md"].replace(lab, b"(label removed)"); repin(F)


def nc_readme_disclosure(F):
    F["README.md"] = F["README.md"].replace(b"D5437/D1073", b"D5437"); repin(F)


def nc_hygiene_char(F):
    F["README.md"] = F["README.md"] + ("\ncontact: someone" + chr(64) + "example.org\n").encode(); repin(F)


def nc_hygiene_path(F):
    F["README.md"] = F["README.md"] + ("\nsee " + _j("/sha", "red/") + "x\n").encode(); repin(F)


def nc_hygiene_tag(F):
    F["README.md"] = F["README.md"] + ("\nrun by " + _j("H", "V") + " on the cluster\n").encode(); repin(F)


def nc_hygiene_url(F):
    F["README.md"] = F["README.md"] + ("\nsee " + _j("https", "://") + "x." + _j("trycloud", "flare") + ".com\n").encode(); repin(F)


def nc_summary(F):
    s = J(F, "verification_summary.json"); s["checks"][0]["result"] = "fail"; F["verification_summary.json"] = dump(s)
    F["MANIFEST.sha256"] = "".join("%s  %s\n" % (sha(F[n]), n) for n in FILES).encode()


def _guard_copy(o, part="re", digits=None):
    def go(F):
        r = J(F, "results.json")
        for g in graphs(r):
            e = g["values"]["exp|mu=mt"][str(o)]
            if abs(Dm(e[part])) > Dm(e["u_abs"]):
                v = e[part] if digits is None else ("%." + str(digits - 1) + "e") % Dm(e[part])
                return {"benchmarks/other-package/results.json": json.dumps({"copied": [v]}).encode()}
        raise Fail("control setup")
    return go


def _guard_m1_16_in_partner(F):
    r = J(F, "results.json")
    g = graphs(r)[0]
    f = SPEC["guard_allow_files"][g["display_name"]][0]
    return {f: json.dumps({"copied": ["%.17e" % Dm(g["values"]["exp|mu=mt"]["-1"]["re"])]}).encode()}


def _guard_m1_wrong_partner_file(F):
    r = J(F, "results.json")
    a, b = SPEC["guard_allow_files"]["D5437"], SPEC["guard_allow_files"]["D5557"]
    only = sorted(set(b) - set(a))
    g = [x for x in graphs(r) if x["display_name"] == "D5437"][0]
    return {only[0]: json.dumps({"copied": ["%.13e" % Dm(g["values"]["exp|mu=mt"]["-1"]["re"])]}).encode()}


def _guard_finite_in_partner(F):
    r = J(F, "results.json")
    g = graphs(r)[0]
    f = SPEC["guard_allow_files"][g["display_name"]][0]
    return {f: json.dumps({"copied": ["%.13e" % Dm(g["values"]["exp|mu=mt"]["0"]["im"])]}).encode()}


def _guard_carry(F):
    """a 13-digit print 3e-13 away from the target (its leading digits may differ by a decimal carry) must still be caught"""
    r = J(F, "results.json")
    v = Dm(graphs(r)[0]["values"]["raw|mu2=1"]["1"]["re"])
    return {"benchmarks/other-package/results.json": json.dumps({"copied": ["%.12e" % (v + v * Dm("3e-13"))]}).encode()}


def _guard_keyed(F):
    r = J(F, "results.json"); g = graphs(r)[0]
    return {"benchmarks/other-package/results.json": json.dumps({"graphs": [{"stable_id": g["stable_id"], "cell": g["cell"], "values": {}}]}).encode()}


# (name, description, predicted failing check, mutation(F) -> extra tables or None)
NC = [
    ("manifest_tamper", "README changed without re-pinning", "manifest_and_pins", nc_readme_tamper),
    ("results_sha_mismatch", "results.json changed without re-pinning", "manifest_and_pins", nc_results_sha_mismatch),
    ("input_sha_mismatch", "one pinned input SHA-256 altered", "manifest_and_pins", mut_json("manifest.json", nc_inputs_sha)),
    ("value_digit_flip", "last digit of one eps^0 Re changed (digests re-pinned)", "value_digests", mut_results(nc_value_digit)),
    ("value_missing", "one eps^0 Im removed", "value_format", mut_results(nc_value_missing)),
    ("value_corrupted", "one eps^0 Re replaced by a malformed number", "value_format", mut_results(nc_value_corrupt)),
    ("value_truncated", "one eps^+1 Re truncated to 16 digits", "value_format", mut_results(nc_value_truncated)),
    ("finite_value_scaled", "one eps^0 Re scaled by 1+1e-9 (digests re-pinned)", "chart_transport_mu_scale", mut_results(nc_finite_re_scaled)),
    ("u_abs_shrink", "one u_abs lowered by 10 percent", "u_abs_outward_rounding", mut_results(nc_u_abs_shrink)),
    ("u_abs_shortfall_injection", "every nonzero u_abs set below its hkc 6-digit bound", "u_abs_outward_rounding", mut_results(nc_u_abs_shortfall_all)),
    ("u_abs_round_nearest", "one u_abs printed round-to-nearest instead of the outward ceiling", "u_abs_outward_rounding", mut_results(nc_u_abs_round_nearest)),
    ("u_abs_exact_bound_raised", "one hkc 6-digit bound raised above the published u_abs", "u_abs_outward_rounding", mut_results(nc_u_abs_hkc_raised)),
    ("u_abs_not_certified", "one u_abs raised by one unit in its 3rd digit (no longer the certified value)", "u_abs_outward_rounding", mut_results(nc_u_abs_not_certified)),
    ("zero_flag_flip", "one numerical_zero flag inverted", "zero_flags_and_pole_structure", mut_results(nc_zero_flag)),
    ("high_pole_nonzero", "an eps^-6 entry made significant", "zero_flags_and_pole_structure", mut_results(nc_high_pole)),
    ("eps_m2_nonzero", "an eps^-2 entry made significant", "zero_flags_and_pole_structure", mut_results(nc_eps_m2_nonzero)),
    ("u_rel_wrong", "one u_rel tripled", "zero_flags_and_pole_structure", mut_results(nc_u_rel)),
    ("precision_cut_exceeded", "a graph's eps^0 relative uncertainty set above the 1e-3 cut", "labels_and_disclosures", mut_results(nc_precision_cut)),
    ("transport_break", "one raw|mu2=1 Re perturbed at 1e-120 relative", "chart_transport_mu_scale", mut_results(nc_transport)),
    ("mu_scale_swap", "exp|mu2=1 and raw|mu2=1 charts swapped", "chart_transport_mu_scale", mut_results(nc_mu_scale_swap)),
    ("order_missing", "eps^+1 of one chart removed", "value_format", mut_results(nc_order_missing)),
    ("chart_missing", "one chart of one graph removed", "value_format", mut_results(nc_chart_missing)),
    ("chart_added", "a fifth chart added to one graph", "value_format", mut_results(nc_chart_added)),
    ("graph_dropped", "last graph removed", "identity_and_counts", mut_results(nc_graph_dropped)),
    ("graph_duplicated", "first graph duplicated", "identity_and_counts", mut_results(nc_graph_duplicated)),
    ("stable_id_changed", "one stable ID altered", "identity_and_counts", mut_results(nc_stable_id)),
    ("family_changed", "one integral family altered", "identity_and_counts", mut_results(nc_census)),
    ("dashboard_count_altered", "public two-loop count after the move altered", "identity_and_counts", mut_json("catalogue_entries.json", nc_dashboard_count)),
    ("base_status_altered", "a base-revision status set to complete", "identity_and_counts", mut_json("identity.json", nc_identity_status)),
    ("withheld_claimed", "one graph marked as withheld", "withheld_excluded", mut_results(nc_withheld_claimed)),
    ("partition_altered", "one graph moved to the withhold partition", "withheld_excluded", mut_results(nc_partition)),
    ("verdict_altered", "verdict changed to 1 withhold", "schema", mut_results(nc_verdict)),
    ("certifier_credit_removed", "the independent certifier credit replaced", "schema", mut_results(nc_cert_credit)),
    ("producer_credit_removed", "the producer credit replaced", "schema", mut_results(nc_producer_credit)),
    ("standing_label_removed", "one required standing label removed", "labels_and_disclosures", mut_results(nc_label_removed)),
    ("standing_label_altered", "one required standing label reworded", "labels_and_disclosures", mut_results(nc_label_altered)),
    ("manifest_standing_labels_missing", "one standing label dropped from manifest.json", "labels_and_disclosures", mut_json("manifest.json", nc_manifest_labels_missing)),
    ("readme_label_removed", "one standing label removed from the README", "labels_and_disclosures", nc_readme_label),
    ("readme_disclosure_removed", "the D5437/D1073 eps^-1 partner pair removed from the README", "labels_and_disclosures", nc_readme_disclosure),
    ("disagreement_12key_label", "12-key disagreement label shortened", "labels_and_disclosures", mut_results(nc_label_12key)),
    ("symanzik_provenance_altered", "Symanzik reuse failure count altered", "labels_and_disclosures", mut_results(nc_symanzik)),
    ("eps_m1_disclosure_missing", "eps_m1_shared_uv_pole_disclosure removed from results.json", "labels_and_disclosures", mut_results(nc_disclosure_missing)),
    ("eps_m1_disclosure_missing_manifest", "eps_m1_shared_uv_pole_disclosure removed from manifest.json", "labels_and_disclosures", mut_json("manifest.json", nc_manifest_disclosure_missing)),
    ("eps_m1_disclosure_entry_dropped", "one graph dropped from the eps^-1 disclosure", "labels_and_disclosures", mut_results(nc_disclosure_entry_dropped)),
    ("eps_m1_disclosure_altered", "one disclosed agreement figure altered", "labels_and_disclosures", mut_results(nc_disclosure_altered)),
    ("eps_m1_disclosure_extended_to_finite", "the eps^-1 disclosure extended to eps^0", "labels_and_disclosures", mut_results(nc_disclosure_finite)),
    ("allow_list_not_empty", "a pole partner added to the empty, binding release allow-list", "labels_and_disclosures", mut_results(nc_allow_list_nonempty)),
    ("intra_batch_pole_claimed", "an intra-batch shared pole recorded", "labels_and_disclosures", mut_results(nc_intra_claimed)),
    ("intra_batch_collision", "one graph's values copied onto another (digests re-pinned)", "intra_batch_and_eps_m1_invariance", mut_results(nc_intra_collision)),
    ("guard_uncited_finite_copy", "an uncited table copies an eps^0 Re value", "repository_guard", _guard_copy(0)),
    ("guard_uncited_finite_im_12", "an uncited table prints an eps^+1 Im value to 12 digits", "repository_guard", _guard_copy(1, "im", 12)),
    ("guard_uncited_eps_m1_copy", "an uncited table copies an eps^-1 Re value", "repository_guard", _guard_copy(-1)),
    ("guard_eps_m1_16_digits_in_partner_file", "a disclosed partner file prints the eps^-1 value to 18 digits", "repository_guard", _guard_m1_16_in_partner),
    ("guard_eps_m1_in_other_partner_file", "an eps^-1 value placed in a partner file disclosed only for another graph", "repository_guard", _guard_m1_wrong_partner_file),
    ("guard_finite_in_partner_file", "an eps^0 Im value placed in a disclosed eps^-1 partner file", "repository_guard", _guard_finite_in_partner),
    ("guard_near_value", "a 13-digit print 3e-13 relative away from an eps^+1 value", "repository_guard", _guard_carry),
    ("guard_keyed_record", "another table holds a value record under a key of this package", "repository_guard", _guard_keyed),
    ("hygiene_at_char", "a contact address added to the README", "hygiene", nc_hygiene_char),
    ("hygiene_local_path", "a local path added to the README", "hygiene", nc_hygiene_path),
    ("hygiene_uppercase_tag", "a bare uppercase worker tag added to the README", "hygiene", nc_hygiene_tag),
    ("hygiene_tunnel_url", "a tunnel URL added to the README", "hygiene", nc_hygiene_url),
    ("summary_tamper", "a summary check marked failed", "summary_consistency", nc_summary),
]


def run_control(base, name, desc, pred, fn):
    F = dict(base)
    try:
        extra = fn(F)
    except Fail:
        return False, ["control setup failed"]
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
            print("%-40s %s  [predicted: %s]" % (n, d, p))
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
            print("%-40s %s  predicted=%s caught_by=%s" % (n, "DETECTED" if ok else "NOT DETECTED", p, ",".join(caught)))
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
