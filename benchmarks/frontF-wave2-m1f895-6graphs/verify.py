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
SPEC = json.loads(r"""{"allow_sha256": "bc6703145a9bfb9560459cbd95400424c8b48f449f4ff7fe4fe6ae4a7456ffbd", "base_revision": "ee6c2c8126167b577187bf749d57527c120cdb34", "cells_all": ["gg-two_loop_born-0", "gg-two_loop_born-1", "qqbar-two_loop_born-0", "qqbar-two_loop_born-1"], "census": {"gg-two_loop_born-0/M1f895bd8b0": 6}, "certified_u_abs_sha256": "02bdf80d7749e5228feb10998f470d499f00178963b0d7a6db5681220a5e6582", "conflicted_keys": ["0471bb1a7350d40b", "04b3ade447bbba09", "055ade857cc195c7", "202e4fd8a43ec85c", "2df82554be5fcc21", "5070fe2f7db844a8", "565bffb6683966ed", "65f10bd1daac9f76", "b20c35d5d6254d38", "b39a7d0267d10b27", "cce6c34f11fa19ec", "fe97065a7f9a0cab"], "count": 6, "dashboard_counts": {"after": {"cells": {"gg-two_loop_born-0": [1774, 3313]}, "total_complete": 2706, "total_graphs": 4482}, "before": {"cells": {"gg-two_loop_born-0": [1768, 3313]}, "total_complete": 2700, "total_graphs": 4482}, "cells": {"gg-two_loop_born-0": {"complete_after": 1774, "complete_before": 1768, "new": 6, "total": 3313}}, "dashboard_snapshot_complete": 2700, "pending_moves_of_previous_packages": [], "public_two_loop": {"complete_after": 2706, "complete_before": 2700, "total": 4482}}, "family_census": {"by_family": {"M1f895bd8b0": {"dashboard_n_l0_graphs_of_family": 28, "open_after": 22, "public_after": 6, "public_before_this_package": 0, "this_package": 6}}, "note": "n_l^0 graphs per integral family in the dashboard tables at the base revision; the 2 withheld graphs of this family stay not started"}, "graphs": [["D3385", "1328ec923c577634a18bc3912584cbe9", "gg-two_loop_born-0", "M1f895bd8b0"], ["D3390", "94c7c0345ef0ffe419aebf0f49476d79", "gg-two_loop_born-0", "M1f895bd8b0"], ["D3455", "a46def6014353c721f700592f51388eb", "gg-two_loop_born-0", "M1f895bd8b0"], ["D3480", "4c8cb93cd7a3b33e5b52695fc63c68f7", "gg-two_loop_born-0", "M1f895bd8b0"], ["D3434", "8689dbaae9ad398edbfa1746cdd2158f", "gg-two_loop_born-0", "M1f895bd8b0"], ["D3483", "85a377b3f151f68615f5b02e09f06cb7", "gg-two_loop_born-0", "M1f895bd8b0"]], "guard_allow_files": {"D3385": ["benchmarks/frontD-wave2-partB-14graphs/results.json", "benchmarks/gg-crossline-bubbles-wp4/fixtures/values.json", "benchmarks/gg-crossline-bubbles-wp4/producer/runs/summary-final.json.gz", "benchmarks/gg-crossline-bubbles-wp4/review/out/c2/c2-ext.json.gz", "benchmarks/gg-wp4-rem19-d0431-d0432-precision-upgrade/results.json", "benchmarks/nl0-bubble-insertions-massive-hosts/results-pilot.json"], "D3390": ["benchmarks/frontD-wave2-partB-14graphs/results.json", "benchmarks/gg-crossline-bubbles-wp4/fixtures/values.json", "benchmarks/gg-crossline-bubbles-wp4/producer/runs/summary-final.json.gz", "benchmarks/gg-wp4-rem19-d0431-d0432-precision-upgrade/results.json", "benchmarks/nl0-bubble-insertions-massive-hosts/results-pilot.json"], "D3434": ["benchmarks/frontD-wave2-partB-14graphs/results.json", "benchmarks/gg-crossline-bubbles-wp4/fixtures/values.json", "benchmarks/gg-crossline-bubbles-wp4/producer/runs/summary-final.json.gz", "benchmarks/gg-wp4-rem19-d0431-d0432-precision-upgrade/results.json", "benchmarks/nl0-bubble-insertions-massive-hosts/results-pilot.json"], "D3455": ["benchmarks/frontD-wave2-partB-14graphs/results.json", "benchmarks/gg-crossline-bubbles-wp4/fixtures/values.json", "benchmarks/gg-crossline-bubbles-wp4/producer/runs/summary-final.json.gz", "benchmarks/gg-crossline-bubbles-wp4/review/out/c2/c2-core.json.gz", "benchmarks/gg-wp4-rem19-d0431-d0432-precision-upgrade/results.json", "benchmarks/nl0-bubble-insertions-massive-hosts/results-pilot.json"], "D3480": ["benchmarks/frontD-wave2-partA-30graphs/identity.json", "benchmarks/frontD-wave2-partA-30graphs/results.json", "benchmarks/frontD-wave2-partA-30graphs/verify.py", "benchmarks/gg-crossline-bubbles-wp4/fixtures/values.json", "benchmarks/gg-crossline-bubbles-wp4/producer/runs/summary-final.json.gz", "benchmarks/gg-wp4-rem19-d0431-d0432-precision-upgrade/results.json", "benchmarks/nl0-bubble-insertions-massive-hosts/results-pilot.json"], "D3483": ["benchmarks/frontD-wave2-partA-30graphs/identity.json", "benchmarks/frontD-wave2-partA-30graphs/results.json", "benchmarks/frontD-wave2-partA-30graphs/verify.py", "benchmarks/gg-crossline-bubbles-wp4/fixtures/values.json", "benchmarks/gg-crossline-bubbles-wp4/producer/runs/summary-final.json.gz", "benchmarks/gg-wp4-rem19-d0431-d0432-precision-upgrade/results.json", "benchmarks/nl0-bubble-insertions-massive-hosts/results-pilot.json"]}, "identical_pairs": [], "kind": "shared-pole-allow-list", "leading_order": {"D3385": -2, "D3390": -2, "D3434": -2, "D3455": -2, "D3480": -2, "D3483": -2}, "m_t_den": "17592186044416", "m_t_num": "3048725841497293", "name": "frontF-wave2-m1f895-6graphs", "producer_model": "Gemini 4 Neon", "readme_must_contain": ["Gemini 4 Neon", "Claude Opus 5.5", "D3402", "D3408", "12-key disagreement label", "Intra-batch shared pole", "Shared pole with a withheld graph", "2,700 -> 2,706 / 4,482 (60.4%)", "118,160"], "reviewer_models": ["Claude Opus 5.5"], "shared_pairs": [["D3390", "D3434", ["-2 re"]]], "shared_with_withheld": [{"orders": ["-2 re"], "released_graph": "D3455", "statement": "D3455 shares its real leading eps^-2 double pole with the withheld graph D3408 (different integral chart); named by display label only; no value, u_abs or stable ID of D3408 is printed", "withheld_display_label": "D3408"}], "standing_labels": ["Bare, gauge-dependent single-graph Born interference at archived500 only. No channel totals or counterterms.", "One numerator exporter. Stored fresh primes 900 and 901 share the reduction checkpoint. No independent IBP reduction.", "Single RustFlow engine. Fits A and B do not provide independent solver validation. Master reuse relies on exact Symanzik identities.", "Keep three-significant-digit outward u_abs and zero flags in all four charts, eps^-8 through +1, taken from u_abs_outward_3sig_eps_m8_p1 in this manifest (the hkc 6-digit u_abs for eps^-8..-5 is not outward). Master reads restricted to -4 through +3. Digits beyond u_abs are informational.", "Retain the 12-key disagreement label: the double tadpole (disputed key 565bffb6683966ed, all four charts) and two tadpole x bubble masters (extra keys e2ab7235b69ad90b, 760650b4b8e33bef) are consumed from the clean Front D wave 3 bank; analytic agreement <= 1.934e-48 and the expanded rounding floor leaves every bound unchanged.", "Keep distinct stable IDs for opposite loop orientations. Disclose shared poles and crossings, including the intra-batch eps^-2 pairs D3390/D3434 and D3455/D3408. Only listed real eps^-2 pole partners are allowed, never finite values."], "values_sha256": {"1328ec923c577634a18bc3912584cbe9|gg-two_loop_born-0": "c1583ecc6b42e4dd644640a8317367d821c69b07dd582c9e46b532f642aa8585", "4c8cb93cd7a3b33e5b52695fc63c68f7|gg-two_loop_born-0": "5982e4ad57d0eb77a1cda2b5cc40f941be728154a38d9917d29c4e53d9314d8b", "85a377b3f151f68615f5b02e09f06cb7|gg-two_loop_born-0": "d538af5765ccf46ce5d1d25eb0c5652b190cabc90cd76d4bba7a45834038d49f", "8689dbaae9ad398edbfa1746cdd2158f|gg-two_loop_born-0": "cd891f0f36b88d1e11d3d58439030a68f39084623fc7272e3ee42e4db2172319", "94c7c0345ef0ffe419aebf0f49476d79|gg-two_loop_born-0": "027a30937970423dcd3c0f15ba1845521484cc590ec046ea78fa27208bc675c3", "a46def6014353c721f700592f51388eb|gg-two_loop_born-0": "ff820264bc5f31e1e879793e4a33d0610c7b75d90efb7f0108c7f92585785976"}, "withheld_key_sha256": ["cb4cd6eae1812cac9f4599c6487822d736af7dd9290b1ede2cd0de41905b2878", "b969b22c4eb8c259894c96acade59d5e6c16e48a80de5aaef8b837c894d91a69"], "withheld_names": ["D3402", "D3408"], "withheld_value_digests": ["09e76ce6314dc88267966a2e49c10a8e31f7ca91e6493633623f75154789aaf3", "0a12c619e9857fc49a2a0b71ee56c6bffc51735f1b7768c6efc5f12ec2ac7c67", "11cb12fe1c6d3ec15970ab667557d111d068880510a1d0fe40c8973e329bb33d", "12d0f17f14f67350ae3da0630750ecdc303acd67d004eed67320534f3abf9b15", "16da10898dc96bd4c699191cd16b78155249812aad3074bcc67364dc204638a8", "1d403ca825e7def3c16d4b5a7d7dc4fe085da756d69a39b0d5bd17cda289c7fb", "2193c4c82f7091a1d939212a6444a85c979aaca9a990668d7cf0f5c0e079f091", "2429a199b6c1f5eaa6a81aa428f88f2a0861f2d6e1812782e5ae9fe7d86ff9a3", "2c6e9d894d87609095e3fdd72c0f5c6b4991a1e994fa3878870fb06d8e57266a", "2c840959a775e49ea0af9575adc73b3141d10688943d88f215825f817935c031", "2cec168ab1842bc79bc18c7443eb77a7d568d337ebf961103b87207b45889cd3", "2fd4ce4cb4fbeebbd8f91a8034bacd3dde8620a11af03117ca6b6403415945ce", "3a9f9d6146884ba734366e67485f6ed8007cb18437b69bfa801cfc7a76955b4d", "3bcbbffa10c93daba790f675432f0c6e302c993bc3b3ec75b00b6e337172cfe3", "3e42c2d94ce375e8906974c838baebbb98768ef3a7d40f14ff0072a54509aeea", "3ebcefeafe16dcf72f1a6145864af3a9d422679a44aff70b9d301f02c40d5fe6", "4008725d0722368158479b1d2c445b0b93090fa38583640bbfa64dee540f0fee", "40857d96b3e7057a5bfbf3267c97bd8cc961c6f760b509431829d58ac322a4aa", "47f06cf9befe380330e81e600de7d778d1138829b10e71c19453d129885139aa", "4b7bc78c6dc70601b0cabb7b7c9e4e19207723b02bd33bc043595555d88fbb1b", "4f2c488acace4342658f6c97bf6b1ddf0444adbcd7aa9034bbecaaac0e1c959c", "4f7773e06c6048f04b01210695d12a4d5bbd038b361488e9853c51f548bbdd6a", "5027462cc23b0f102a01683f4809a12a9af885d183149e23cc0ccb26f5f0b9fa", "509f0ae5b28ddf0a9088033f7ca18fe61099a5aa6277b6f7b50dd5db311469f3", "52d6b4f869250bc271a39e4f420983742446ed0a48c0fe172f82f53b3558bfea", "56cec1d88a0a06013e803655588eef89d77517eaed4f4592c923fc5138b601e6", "586ec477676d5d8bfd89b05a46d42253aa6168f89c4a8d5c15aa52c3c315161f", "6d19f7317775a39bcbbaeba471c1e3bfc53446c96d67c46fbfe60593f75d72ca", "7d6442fae3f810465ea30f4d8cba85922babc3effbf91a14b94fd517cd750372", "811db22b8b62083dd76b48252530e50bef99a36b5ebb67558db6070daf2ace5c", "81d03f3858685a3c74248d92137b004089046a161f30b67c23548bb4ef3f426e", "8460515b6811047ff0afeb528ba4b7113a6dd23175c2db94b0e20dad9c0ae7a5", "854ff96972821dcdbf26c2365f8565ff295aa06cec57423cdf95abe45ce94cb3", "93500e485f013c85c39b8d047c034faf6b818bfe58f7c075ab0bf93f80ea5afe", "93b1ec3c5c16deb283626312cbae11429593c185656c4a880281315153fdb631", "945126a4d934a8ef7a07be3fa1dcbf06de0d3b1ec7814df8d04f744847bc9304", "989f8d4a0ad991583b8b5766e0a7e76d4518d9ae5974a7ef7ca9a7aeb8f5d34f", "9cce843d03767a4e94c827c7b869c5100fe3e3d1ff1ad140e20996941b8965a8", "9e852ea3c6caf100a7458f47cc298ff50c77b914b3bfba43b669afe67440aa80", "9f0926cac131b2abec9639dc1ae9697f0a8f9c08a9616101f7f75cdc2be5ddcb", "a4aae150dd3fda29e6f50dfd3d2554d5fa6fd856a3652b8bcfefdbc3a691bb0b", "a8ab6635f20ed4c7317d9d1546328b2501017d79abb4c0489ba12e6c623e9433", "ac45f6790f68ea234fb9703b537745f6661434514a8a820266802093e0b17768", "b649e4be7dccff68b01b534e0cf8d074fe84d8be4753181248505f06a6bfbbdc", "baa6bf7a498bbcc56390e2a4f42dd8dcbf05bc067be94ab6e77db3a4fb66473f", "bd0d78061ed7dea1a2fa21127187fe4c05d45c39f24c5db43cc2e20c155f27a7", "bde815300f4927b4936c85e3c13b4137616637078f7a2295ee6d617bbf5f396f", "c22a0b952eb1deccae86faeb423f1a9f5e862122abfda6cdbc4c8f7a968a2f21", "c8ad25790229ef3604ec0cf0b5d2c4c94ee9aa2ac7b5598831316f7b560714ec", "ce4fb6176e1b53ff60f8f453e7a23c4e0dfac16c0a1e21e4aec8185b0acd0de9", "cef85180c2e61f4992fdca8a832b4910f6aafb2ba680959a761fdd426c548572", "d0ea0e7f605d478e3ff109804ceed5c8e483644272faef64603216f9954f8a2b", "d2898dce8504d15a0b3cf8f17382e7582bbe3af541211f7d421bb96907960abe", "d7ce1d6be01d39c71a3887b4b9b422d2486622692e5e7714e84893460d658a00", "dceb3da4bbe1f75969bf3cacd36be2ef80fbcfe86158d948cbcf228bceb14511", "e78e0794d64cad1bd1bc1a0814f6ea3714aba18c277568d8b3c0315cf5e8c0c0", "ea515ed8ccd3beb061ffbe8f5aafb32657c00f6f4519b594b1bea6cfff9b824c"]}""")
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
    r = J(F, "results.json")
    wh = set(SPEC["withheld_names"])
    need(len(wh) == 2 and len(SPEC["withheld_key_sha256"]) == 2, "withheld pin count")
    need(r["withheld"]["count"] == 2 and r["withheld"]["display_names"] == SPEC["withheld_names"], "withheld list altered")
    need(r["withheld"]["key_sha256"] == SPEC["withheld_key_sha256"], "withheld key digests altered")
    need(r["withheld"]["value_digest_sha256"] == SPEC["withheld_value_digests"] and len(SPEC["withheld_value_digests"]) > 0, "withheld value digests altered")
    # no printed number of 16+ significant digits matches a withheld component (checked by digest only)
    wv = set(SPEC["withheld_value_digests"]) | set(ctx.get("extra_withheld_digests") or ())
    for n in FILES:
        if n == "verify.py":
            continue
        for m in NUMTOK.finditer(F[n]):
            t = normtok(m.group().decode("ascii"))
            if t and len(t[0]) >= 16:
                need(sha(t[0][:16].encode()) not in wv, "a withheld value is printed in " + n)
    hk = set(SPEC["withheld_key_sha256"])
    for n in ("results.json", "identity.json", "catalogue_entries.json"):
        recs = []
        def walk(o):
            if isinstance(o, dict):
                if "display_name" in o or "stable_id" in o:
                    recs.append(o)
                for v in o.values():
                    walk(v)
            elif isinstance(o, list):
                for v in o:
                    walk(v)
        walk(J(F, n))
        for o in recs:
            need(o.get("display_name") not in wh, "withheld graph record in %s: %s" % (n, o.get("display_name")))
            if "stable_id" in o and "cell" in o:
                need(sha((o["stable_id"] + "|" + o["cell"]).encode()) not in hk, "withheld stable key in " + n)
    txt = b"".join(F[n] for n in PINNED if n != "verify.py")
    for sid in re.findall(rb"[0-9a-f]{32}", txt):
        for cell in SPEC["cells_all"]:
            need(sha(sid + b"|" + cell.encode()) not in hk, "withheld stable ID printed")
    for g in graphs(r):
        need(g["display_name"] not in wh, "withheld graph carries values: " + g["display_name"])


def c_labels(F, ctx):
    r = J(F, "results.json")
    need(r["standing_labels"] == SPEC["standing_labels"], "the six required standing labels are not verbatim")
    need(len(SPEC["standing_labels"]) == 6, "six standing labels pinned")
    d = r["disclosures"]
    tk = d["twelve_key_disagreement_label"]
    need(tk["conflicted_symanzik_keys"] == SPEC["conflicted_keys"] and len(tk["conflicted_symanzik_keys"]) == 12, "12-key disagreement label")
    need(tk["label"] == SPEC["standing_labels"][4], "12-key disagreement label text")
    need(sorted(tk["consumed_here"]) == ["565bffb6683966ed", "760650b4b8e33bef", "e2ab7235b69ad90b"], "consumed flagged keys")
    ou = d["outward_u_abs"]
    need(ou["entries"] == 40 * SPEC["count"] and ou["shortfalls_vs_certified_exact_bound"] == 0, "outward u_abs disclosure")
    need(d["symanzik_master_reuse"]["certification"]["failures"] == 0 and d["symanzik_master_reuse"]["certification"]["fresh_prime_mismatches"] == 0,
         "Symanzik master reuse provenance")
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
    need(r["shared_poles_with_withheld"] == SPEC["shared_with_withheld"], "withheld shared-pole disclosure")
    for s in r["shared_poles_with_withheld"]:
        need(sorted(s) == ["orders", "released_graph", "statement", "withheld_display_label"] and s["orders"] == ["-2 re"], "withheld shared-pole record")


def c_allow(F, ctx):
    r = J(F, "results.json")
    al = r["pole_partner_allow_list"]
    need(sha(canon(al)) == SPEC["allow_sha256"], "allow-list digest differs from the pin")
    if SPEC["kind"] == "zero-overlap":
        need(al == {}, "a zero-overlap package carries no allow-list")
        return
    names = [g["display_name"] for g in graphs(r)]
    need(sorted(al) == sorted(names), "allow-list graph set != package graph set")
    whk = set(SPEC["withheld_key_sha256"])
    for n, d in al.items():
        need(set(d) == {"-2", "charts", "parts", "reason"}, "allow-list admits a finite or unknown order for " + n)
        need(d["parts"] == ["re"] and sorted(d["charts"]) == sorted(CHARTS), "allow-list parts/charts for " + n)
        lst = d["-2"]
        need(lst, "empty partner list")
        files = set()
        for p in lst:
            need(re.fullmatch(r"[0-9a-f]{32}", p["id"]) is not None and p["cell"] in SPEC["cells_all"], "partner record " + n)
            need(p["label"] not in SPEC["withheld_names"] and sha((p["id"] + "|" + p["cell"]).encode()) not in whk, "withheld graph listed as a partner")
            need(p["label"] not in names, "in-package graph listed as an external partner")
            files |= set(p["files"])
        need(sorted(files) == SPEC["guard_allow_files"][n], "allow-list partner files differ from the guard pin for " + n)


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
    """allow_files: {display_name: [rel paths]} for certified real pole partners (eps^-2/-1 Re only)"""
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
            if p == "re" and o in (-2, -1) and rel in allow_files.get(g, []):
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


def nc_withheld_injection(r):
    g = copy.deepcopy(graphs(r)[0]); g["display_name"] = SPEC["withheld_names"][-1]; r["graphs"].append(g)


def nc_withheld_rename(r):
    graphs(r)[0]["display_name"] = SPEC["withheld_names"][0]


def nc_withheld_list(r):
    r["withheld"]["display_names"] = r["withheld"]["display_names"][1:]


def nc_label_removed(r):
    r["standing_labels"] = r["standing_labels"][:-1]


def nc_label_12key(r):
    k = r["disclosures"]["twelve_key_disagreement_label"]; k["conflicted_symanzik_keys"] = k["conflicted_symanzik_keys"][:11]


def nc_symanzik(r):
    r["disclosures"]["symanzik_master_reuse"]["certification"]["failures"] = 1


def nc_shared_pole_hidden(r):
    r["shared_pole_pairs"] = []


def nc_withheld_pole_hidden(r):
    r["shared_poles_with_withheld"] = []


def nc_u_abs_not_certified(r):
    e = _entry(r); u = Dm(e["u_abs"]); q = Dm(1).scaleb(u.adjusted() - 2); e["u_abs"] = "%.2e" % (u + q)


def nc_high_pole_m3(r):
    e = graphs(r)[0]["values"]["exp|mu=mt"]["-3"]
    e["re"] = "1.5e-3"; e["numerical_zero"] = False; e["u_rel"] = "%.3e" % (Dm(e["u_abs"]) / Dm("1.5e-3"))


def nc_allow_finite(r):
    k = sorted(r["pole_partner_allow_list"])[0]
    r["pole_partner_allow_list"][k]["0"] = [{"cell": "gg-two_loop_born-1", "id": "0" * 32, "label": "D0001"}]


def nc_allow_partner_removed(r):
    k = sorted(r["pole_partner_allow_list"])[0]
    lst = r["pole_partner_allow_list"][k]["-2"]
    r["pole_partner_allow_list"][k]["-2"] = lst[1:] or [{"cell": "gg-two_loop_born-1", "id": "f" * 32, "label": "D0002", "files": []}]


def nc_allow_withheld_partner(r):
    k = sorted(r["pole_partner_allow_list"])[0]
    p = dict(r["pole_partner_allow_list"][k]["-2"][0]); p["label"] = SPEC["withheld_names"][-1]
    r["pole_partner_allow_list"][k]["-2"].append(p)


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


def _guard_keyed(F):
    r = J(F, "results.json"); g = graphs(r)[0]
    return {"benchmarks/other-package/results.json": json.dumps({"graphs": [{"stable_id": g["stable_id"], "cell": g["cell"], "values": {}}]}).encode()}


def _withheld_value(F):
    r = J(F, "results.json")
    t = normtok(_entry(r)["re"].lstrip("-"))
    F["README.md"] = F["README.md"] + ("\nvalue " + _entry(r)["re"] + "\n").encode(); repin(F)
    return {"__withheld_digests__": [sha(t[0][:16].encode())]}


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
    ("withheld_injected", "a withheld display name added with values", "withheld_excluded", mut_results(nc_withheld_injection)),
    ("withheld_renamed", "a released graph renamed to a withheld display name", "withheld_excluded", mut_results(nc_withheld_rename)),
    ("withheld_list_shortened", "one withheld name dropped from the exclusion list", "withheld_excluded", mut_results(nc_withheld_list)),
    ("withheld_value_printed", "a printed 16-digit value registered as withheld (digest matcher self-test)", "withheld_excluded", _withheld_value),
    ("standing_label_removed", "one required standing label removed", "labels_and_disclosures", mut_results(nc_label_removed)),
    ("readme_label_removed", "one standing label removed from the README", "labels_and_disclosures", nc_readme_label),
    ("disagreement_12key_label", "12-key disagreement label shortened", "labels_and_disclosures", mut_results(nc_label_12key)),
    ("symanzik_provenance_altered", "Symanzik reuse failure count altered", "labels_and_disclosures", mut_results(nc_symanzik)),
    ("precision_cut_exceeded", "a graph's eps^0 relative uncertainty set above the 1e-3 cut", "labels_and_disclosures", mut_results(nc_precision_cut)),
    ("intra_batch_pole_undisclosed", "the D3390/D3434 shared-pole pair dropped from the disclosure", "orientation_and_shared_pole_pairs", mut_results(nc_shared_pole_hidden)),
    ("withheld_pole_undisclosed", "the shared pole with the withheld graph dropped from the disclosure", "orientation_and_shared_pole_pairs", mut_results(nc_withheld_pole_hidden)),
    ("allow_list_finite_order", "a finite eps^0 partner added to the allow-list", "pole_partner_allow_list", mut_results(nc_allow_finite)),
    ("allow_list_partner_removed", "a pole partner removed from the allow-list", "pole_partner_allow_list", mut_results(nc_allow_partner_removed)),
    ("allow_list_withheld_partner", "a withheld graph added as a pole partner", "pole_partner_allow_list", mut_results(nc_allow_withheld_partner)),
    ("dashboard_count_altered", "public two-loop count after the move altered", "identity_and_counts", mut_json("catalogue_entries.json", nc_dashboard_count)),
    ("base_status_altered", "a base-revision status set to complete", "identity_and_counts", mut_json("identity.json", nc_identity_status)),
    ("guard_uncited_finite_copy", "an uncited table copies an eps^0 value", "repository_guard", _guard_copy(0)),
    ("guard_uncited_pole_copy", "an uncited, non-allow-listed table copies an eps^-2 value", "repository_guard", _guard_copy(-2)),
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
