#!/usr/bin/env python3
"""Self-contained verifier for benchmarks/frontF-part3-m4b7-12graphs (Python 3 standard library only, offline).

python3 verify.py                          run every check (exit 0 on success)
python3 verify.py --list-negative-controls list the named negative controls
python3 verify.py --negative-control NAME  apply one control in memory; exit 1 when it is detected (as required), 2 for an unknown name
python3 verify.py --all-negative-controls  run every control; exit 0 only when all are detected
python3 verify.py --write-summary          (maintainers) rewrite verification_summary.json and MANIFEST.sha256
"""
import copy, gzip, hashlib, itertools, json, os, re, sys
from decimal import Decimal as Dm, getcontext, ROUND_HALF_EVEN, ROUND_DOWN

getcontext().prec = 260
HERE = os.path.dirname(os.path.abspath(__file__))
SPEC = json.loads(r"""{"additions_sha256": "4f53cda18c2baa0c0354bb5f9a3ecbe5ed12ab4d8e11ba873c2f11161202b945", "allow_list_note": "binding: the only tolerated repository matches of this package's values are the pole-order (eps^-1 Re) matches listed in guard_allow_list_normalised (graph, order, part, file), which is the certified P4_allow_list reduced to its files; finite orders (eps^0, eps^+1) are never allow-listed", "allow_list_partners": [["D2954", "D2960", "a3fd64fd3e980923620a68232cd20d26"], ["D2954", "D2984", "24d4ddf6eba0400117f38667fbdbd490"], ["D2974", "D2960", "a3fd64fd3e980923620a68232cd20d26"], ["D2974", "D2984", "24d4ddf6eba0400117f38667fbdbd490"], ["D3218", "D3224", "97e9ccb5f174a2417b2e912dff699fe4"], ["D3218", "D3248", "55bebfc26c55cae7d66ae0018d5cba7e"], ["D3238", "D3224", "97e9ccb5f174a2417b2e912dff699fe4"], ["D3238", "D3248", "55bebfc26c55cae7d66ae0018d5cba7e"], ["D5035", "D4882", "7db0bb434906359ae89f6350c1c99ef1"], ["D5035", "D4919", "55b39675f11905bab60aeb8fcb02fe6d"], ["D5035", "D5056", "ccf74759236cd64ed34b75564e325ef9"], ["D5035", "D5074", "468db55561e24bc0f4b1f7ce74758137"], ["D5035", "D5218", "78e4bcb8d2941b24b65ecf7ebfbccc97"], ["D5035", "D5232", "98954d041f46a3eafd6bbb18a61cf245"], ["D5108", "D4899", "fc003e01d63367c6cadb628bcb47385d"], ["D5108", "D4917", "db42906da76b0534a049a4b09ac3c95f"], ["D5108", "D5129", "b1d264bbfc8a671023a95068b7e10197"], ["D5108", "D5146", "8b8bf7506a10a5f47fb6d04ec325bc97"], ["D5108", "D5203", "f035974efda4461661d66172f7da8ac1"], ["D5108", "D5242", "014c865afce02878e8ebe3031206fcfb"], ["D5182", "D4899", "fc003e01d63367c6cadb628bcb47385d"], ["D5182", "D4917", "db42906da76b0534a049a4b09ac3c95f"], ["D5182", "D5129", "b1d264bbfc8a671023a95068b7e10197"], ["D5182", "D5146", "8b8bf7506a10a5f47fb6d04ec325bc97"], ["D5182", "D5203", "f035974efda4461661d66172f7da8ac1"], ["D5182", "D5242", "014c865afce02878e8ebe3031206fcfb"], ["D5186", "D4882", "7db0bb434906359ae89f6350c1c99ef1"], ["D5186", "D4919", "55b39675f11905bab60aeb8fcb02fe6d"], ["D5186", "D5056", "ccf74759236cd64ed34b75564e325ef9"], ["D5186", "D5074", "468db55561e24bc0f4b1f7ce74758137"], ["D5186", "D5218", "78e4bcb8d2941b24b65ecf7ebfbccc97"], ["D5186", "D5232", "98954d041f46a3eafd6bbb18a61cf245"], ["D5344", "D4959", "a680dc0f1e0982c4bb8fc09c8679cb07"], ["D5344", "D4985", "1f9c4564873b2d96f942dd9509383065"], ["D5344", "D5354", "025cf71bff176c38388db99450ca12b7"], ["D5344", "D5356", "7b5af88a84e9e46c55ca4a391fc44b3f"], ["D5344", "D5380", "3d79502a25bbc1fefbe1c164069e9e7d"], ["D5344", "D5385", "b15b107ecf3c72f0011881dd09f7002f"], ["D5368", "D4959", "a680dc0f1e0982c4bb8fc09c8679cb07"], ["D5368", "D4985", "1f9c4564873b2d96f942dd9509383065"], ["D5368", "D5354", "025cf71bff176c38388db99450ca12b7"], ["D5368", "D5356", "7b5af88a84e9e46c55ca4a391fc44b3f"], ["D5368", "D5380", "3d79502a25bbc1fefbe1c164069e9e7d"], ["D5368", "D5385", "b15b107ecf3c72f0011881dd09f7002f"], ["D5465", "D4934", "3e7727f2439731a21caf4a18a643106d"], ["D5465", "D4987", "14b203204ba88f6a3bfc5725ef4fd8cd"], ["D5465", "D5472", "f98f6a99f31febc483d0e1948a0f3def"], ["D5465", "D5477", "aa62a36b2ab550f474cbfd737aded087"], ["D5465", "D5499", "261ed9bbe623607c52cf05620087e4ff"], ["D5465", "D5503", "263bbc5af3ff093afee8343eae7f92f1"], ["D5487", "D4934", "3e7727f2439731a21caf4a18a643106d"], ["D5487", "D4987", "14b203204ba88f6a3bfc5725ef4fd8cd"], ["D5487", "D5472", "f98f6a99f31febc483d0e1948a0f3def"], ["D5487", "D5477", "aa62a36b2ab550f474cbfd737aded087"], ["D5487", "D5499", "261ed9bbe623607c52cf05620087e4ff"], ["D5487", "D5503", "263bbc5af3ff093afee8343eae7f92f1"]], "allow_list_sha256": "923212bca0c82f4a9e56d27430800da7df3f769e4fb84c86b05ab29bf591d205", "base_revision": "d8bb35ae18d5d63f1bed2f5ff765477c35e9e9df", "census": {"gg-two_loop_born-0/M4b7a9e1755": 12}, "certified_u_abs_sha256": "c992ff39fc0e4337673c42523f4c353cc69a6e3f4e8304f39e524fdab026f172", "count": 12, "dashboard_counts": {"after": {"cells": {"gg-two_loop_born-0": [1932, 3313], "qqbar-two_loop_born-0": [443, 639]}, "open": 1577, "total_complete": 2905, "total_graphs": 4482}, "before": {"cells": {"gg-two_loop_born-0": [1920, 3313], "qqbar-two_loop_born-0": [443, 639]}, "open": 1589, "total_complete": 2893, "total_graphs": 4482}, "cells": {"gg-two_loop_born-0": {"complete_after": 1932, "complete_before": 1920, "new": 12, "total": 3313}}, "dashboard_snapshot_complete": 2818, "pending_moves_of_previous_packages": [{"cells": {"gg-two_loop_born-0": 4}, "graphs": 4, "package": "benchmarks/frontF-wave3-mc49b-4graphs"}, {"cells": {"gg-two_loop_born-0": 12}, "graphs": 12, "package": "benchmarks/frontF-wave4-12graphs-m196db-m7eb6"}, {"cells": {"gg-two_loop_born-0": 2}, "graphs": 2, "package": "benchmarks/frontF-m1f895-d3402-d3408-2graphs"}, {"cells": {"qqbar-two_loop_born-0": 2}, "graphs": 2, "package": "benchmarks/frontJE-qqbar-md5b-d403-d417-eps0-2graphs"}, {"cells": {"gg-two_loop_born-0": 4}, "graphs": 4, "package": "benchmarks/frontF-part3-m9eb-4graphs"}, {"cells": {"gg-two_loop_born-0": 26, "qqbar-two_loop_born-0": 10}, "graphs": 36, "package": "benchmarks/symanzik-wave5-36graphs-zero-overlap"}, {"cells": {"gg-two_loop_born-0": 9, "qqbar-two_loop_born-0": 6}, "graphs": 15, "package": "benchmarks/symanzik-wave5-15graphs-shared-pole-incl-d196-d331"}], "public_two_loop": {"complete_after": 2905, "complete_before": 2893, "total": 4482}, "unchanged": {"n_l^1 (gg-two_loop_born-1 + qqbar-two_loop_born-1)": [530, 530]}}, "dispositions": {"D2954": "release_shared_pole_allowlist", "D2974": "release_shared_pole_allowlist", "D3218": "release_shared_pole_allowlist", "D3238": "release_shared_pole_allowlist", "D5035": "release_shared_pole_allowlist", "D5108": "release_shared_pole_allowlist", "D5182": "release_shared_pole_allowlist", "D5186": "release_shared_pole_allowlist", "D5344": "release_shared_pole_allowlist", "D5368": "release_shared_pole_allowlist", "D5465": "release_shared_pole_allowlist", "D5487": "release_shared_pole_allowlist"}, "exact_zero_sha256": "a2ab440920d3554d8fb470ccac5a223bf54a6b59cadba7d6346b9a3a52e532ee", "excluded": [], "family_census": {"gg-two_loop_born-0/M4b7a9e1755": {"dashboard_n_l0_graphs_of_family_in_cell": 24, "open_after": 12, "public_after": 12, "public_before_this_package": 0, "this_package": 12}}, "graphs": [["D2954", "8ba2acd69e6265c5cceb8e90a8d62bcc", "gg-two_loop_born-0", "M4b7a9e1755"], ["D2974", "26c8913d8977f6a791b3fd66aa0690d6", "gg-two_loop_born-0", "M4b7a9e1755"], ["D3218", "7ef6de713852f70b5d96bc1ffd73e172", "gg-two_loop_born-0", "M4b7a9e1755"], ["D3238", "4ddd27bb7a744c6dbc7da26e81893d34", "gg-two_loop_born-0", "M4b7a9e1755"], ["D5035", "2ccb4cdc94d0b5ba17ac2338c81b3bed", "gg-two_loop_born-0", "M4b7a9e1755"], ["D5108", "a39b82b12ca7d15e792ab1ea1b4cde95", "gg-two_loop_born-0", "M4b7a9e1755"], ["D5182", "759d82b6d63a8fa2a74b001a2a9a163d", "gg-two_loop_born-0", "M4b7a9e1755"], ["D5186", "6eb805e1fdad0d7a695b7d9e3bc3b255", "gg-two_loop_born-0", "M4b7a9e1755"], ["D5344", "512298a3cdf910fe162f7301ad1d4b19", "gg-two_loop_born-0", "M4b7a9e1755"], ["D5368", "ba8b153048c37136a58247f8a8f7e09d", "gg-two_loop_born-0", "M4b7a9e1755"], ["D5465", "d695e3b9fd34740a4fcb17079f830069", "gg-two_loop_born-0", "M4b7a9e1755"], ["D5487", "d99576d24907f6ce84ee054c12a8ce75", "gg-two_loop_born-0", "M4b7a9e1755"]], "guard_allow": {"D2954": [[-1, "re", "benchmarks/frontD-wave2-partA-30graphs/results.json"]], "D2974": [[-1, "re", "benchmarks/frontD-wave2-partA-30graphs/results.json"]], "D3218": [[-1, "re", "benchmarks/frontD-wave2-partA-30graphs/results.json"]], "D3238": [[-1, "re", "benchmarks/frontD-wave2-partA-30graphs/results.json"]], "D5035": [[-1, "re", "benchmarks/frontD-wave2-partA-30graphs/identity.json"], [-1, "re", "benchmarks/frontD-wave2-partA-30graphs/results.json"], [-1, "re", "benchmarks/frontD-wave2-partA-30graphs/verify.py"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/fixtures/producer/results/production/archived-mt.json.gz"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/fixtures/producer/results/production/archived-mu1.json.gz"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/fixtures/producer/results/summary.json.gz"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/fixtures/producer/results/variations/archived-mt-quad_m48_m4_64.json.gz"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/fixtures/producer/results/variations/archived-mu1-quad_m48_m4_64.json.gz"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/fixtures/review/results/blinded_predictions.json.gz"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/fixtures/review/results/post_unblind_audit.json.gz"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/results.json"]], "D5108": [[-1, "re", "benchmarks/frontD-wave2-partA-30graphs/identity.json"], [-1, "re", "benchmarks/frontD-wave2-partA-30graphs/results.json"], [-1, "re", "benchmarks/frontD-wave2-partA-30graphs/verify.py"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/fixtures/producer/results/production/archived-mt.json.gz"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/fixtures/producer/results/production/archived-mu1.json.gz"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/fixtures/producer/results/summary.json.gz"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/fixtures/producer/results/variations/archived-mt-quad_m48_m4_64.json.gz"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/fixtures/producer/results/variations/archived-mu1-quad_m48_m4_64.json.gz"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/fixtures/review/results/blinded_predictions.json.gz"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/fixtures/review/results/post_unblind_audit.json.gz"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/results.json"]], "D5182": [[-1, "re", "benchmarks/frontD-wave2-partA-30graphs/identity.json"], [-1, "re", "benchmarks/frontD-wave2-partA-30graphs/results.json"], [-1, "re", "benchmarks/frontD-wave2-partA-30graphs/verify.py"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/fixtures/producer/results/production/archived-mt.json.gz"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/fixtures/producer/results/production/archived-mu1.json.gz"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/fixtures/producer/results/summary.json.gz"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/fixtures/producer/results/variations/archived-mt-quad_m48_m4_64.json.gz"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/fixtures/producer/results/variations/archived-mu1-quad_m48_m4_64.json.gz"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/fixtures/review/results/blinded_predictions.json.gz"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/fixtures/review/results/post_unblind_audit.json.gz"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/results.json"]], "D5186": [[-1, "re", "benchmarks/frontD-wave2-partA-30graphs/identity.json"], [-1, "re", "benchmarks/frontD-wave2-partA-30graphs/results.json"], [-1, "re", "benchmarks/frontD-wave2-partA-30graphs/verify.py"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/fixtures/producer/results/production/archived-mt.json.gz"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/fixtures/producer/results/production/archived-mu1.json.gz"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/fixtures/producer/results/summary.json.gz"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/fixtures/producer/results/variations/archived-mt-quad_m48_m4_64.json.gz"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/fixtures/producer/results/variations/archived-mu1-quad_m48_m4_64.json.gz"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/fixtures/review/results/blinded_predictions.json.gz"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/fixtures/review/results/post_unblind_audit.json.gz"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/results.json"]], "D5344": [[-1, "re", "benchmarks/frontD-wave2-partA-30graphs/identity.json"], [-1, "re", "benchmarks/frontD-wave2-partA-30graphs/results.json"], [-1, "re", "benchmarks/frontD-wave2-partA-30graphs/verify.py"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/fixtures/producer/results/production/archived-mt.json.gz"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/fixtures/producer/results/production/archived-mu1.json.gz"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/fixtures/producer/results/summary.json.gz"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/fixtures/producer/results/variations/archived-mt-quad_m48_m4_64.json.gz"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/fixtures/producer/results/variations/archived-mu1-quad_m48_m4_64.json.gz"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/fixtures/review/results/blinded_predictions.json.gz"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/fixtures/review/results/post_unblind_audit.json.gz"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/results.json"]], "D5368": [[-1, "re", "benchmarks/frontD-wave2-partA-30graphs/identity.json"], [-1, "re", "benchmarks/frontD-wave2-partA-30graphs/results.json"], [-1, "re", "benchmarks/frontD-wave2-partA-30graphs/verify.py"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/fixtures/producer/results/production/archived-mt.json.gz"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/fixtures/producer/results/production/archived-mu1.json.gz"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/fixtures/producer/results/summary.json.gz"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/fixtures/producer/results/variations/archived-mt-quad_m48_m4_64.json.gz"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/fixtures/producer/results/variations/archived-mu1-quad_m48_m4_64.json.gz"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/fixtures/review/results/blinded_predictions.json.gz"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/fixtures/review/results/post_unblind_audit.json.gz"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/results.json"]], "D5465": [[-1, "re", "benchmarks/frontD-wave2-partA-30graphs/identity.json"], [-1, "re", "benchmarks/frontD-wave2-partA-30graphs/results.json"], [-1, "re", "benchmarks/frontD-wave2-partA-30graphs/verify.py"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/fixtures/producer/results/production/archived-mt.json.gz"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/fixtures/producer/results/production/archived-mu1.json.gz"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/fixtures/producer/results/summary.json.gz"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/fixtures/producer/results/variations/archived-mt-quad_m48_m4_64.json.gz"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/fixtures/producer/results/variations/archived-mu1-quad_m48_m4_64.json.gz"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/fixtures/review/results/blinded_predictions.json.gz"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/fixtures/review/results/post_unblind_audit.json.gz"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/results.json"]], "D5487": [[-1, "re", "benchmarks/frontD-wave2-partA-30graphs/identity.json"], [-1, "re", "benchmarks/frontD-wave2-partA-30graphs/results.json"], [-1, "re", "benchmarks/frontD-wave2-partA-30graphs/verify.py"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/fixtures/producer/results/production/archived-mt.json.gz"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/fixtures/producer/results/production/archived-mu1.json.gz"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/fixtures/producer/results/summary.json.gz"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/fixtures/producer/results/variations/archived-mt-quad_m48_m4_64.json.gz"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/fixtures/producer/results/variations/archived-mu1-quad_m48_m4_64.json.gz"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/fixtures/review/results/blinded_predictions.json.gz"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/fixtures/review/results/post_unblind_audit.json.gz"], [-1, "re", "benchmarks/gg-closed-higgs-open-top-abelian-vertex/results.json"]]}, "has_additions": false, "inputs_sha256": {"certification_milestone": "f7cd50a4789ed36cb4342bfb9e99e3db730fd3c705003ee0e5f548540cacfc49", "certification_release_manifest": "6e2b02f7bfdf0240b432b91eeeace81dd55052413d022cc9171a04770c024357", "producer_A_results_authoritative": "009b8db6219145ae064893063225444837c4245d36586ed38d4d49b20823ba61", "producer_B_results_parity_witness": "2c38ecdc76db70300d566ed3ec91978766bc6dd84dafb29beb6a1e2a6326bd43"}, "integral_charts": ["FamId", "FamId", "FamBeam", "FamBeam", "FamId", "FamBeam", "FamBeam", "FamId", "FamBeam", "FamBeam", "FamId", "FamId"], "intra_pairs": [["D2954", "D2974", [-8, -7, -6, -5, -4, -3, -2, -1, 0, 1], "identical_orientation"], ["D3218", "D3238", [-8, -7, -6, -5, -4, -3, -2, -1, 0, 1], "identical_orientation"], ["D5035", "D5186", [-8, -7, -6, -5, -4, -3, -2, -1, 0, 1], "identical_orientation"], ["D5108", "D5182", [-8, -7, -6, -5, -4, -3, -2, -1, 0, 1], "identical_orientation"], ["D5344", "D5368", [-8, -7, -6, -5, -4, -3, -2, -1, 0, 1], "identical_orientation"], ["D5465", "D5487", [-8, -7, -6, -5, -4, -3, -2, -1, 0, 1], "identical_orientation"]], "leading_order": {"D2954": -1, "D2974": -1, "D3218": -1, "D3238": -1, "D5035": -1, "D5108": -1, "D5182": -1, "D5186": -1, "D5344": -1, "D5368": -1, "D5465": -1, "D5487": -1}, "m_t_den": "17592186044416", "m_t_num": "3048725841497293", "name": "frontF-part3-m4b7-12graphs", "orders": [-8, 1], "partitions": {"release_shared_pole_allowlist": ["D2954", "D2974", "D3218", "D3238", "D5035", "D5108", "D5182", "D5186", "D5344", "D5368", "D5465", "D5487"], "release_zero_overlap": [], "withhold": []}, "producer_model": "Claude Opus 5.5", "readme_must_contain": ["Claude Opus 5.5", "GPT 6.3 Astra", "Gemini 4 Neon", "12/12 release_shared_pole_allowlist, 0 withhold", "Allow-list (binding)", "2,893 -> 2,905 / 4,482 (64.8%)", "1,589 -> 1,577", "1,920 -> 1,932 / 3,313"], "reviewer_models": ["Gemini 4 Neon"], "scan_revision": "d8bb35ae18d5d63f1bed2f5ff765477c35e9e9df", "standing_label_count": 8, "standing_labels": ["Triple-model provenance & credits: independently produced by Claude Opus 5.5 (authoritative precision-upgraded clean-bank values, frontF-part3-harvest-v2) and GPT 6.3 Astra (cross-model independent contraction, global-symanzik-wave5; 3-way agreement >= 29.58 digits, max |Delta|/(u_A+u_B) = 1.402e-22), and independently certified in fresh context by Gemini 4 Neon (pure HEPKit + 220-digit Python Decimal, zero Cargo builds, zero standalone solvers).", "Bare, gauge-dependent single-graph full SU(3) Born interference 2 sum_{spins,colours} B^* M_G in GeV^-2 at archived500 only (m_t = binary64(173.3) GeV, unit couplings g_s = y_t = 1, 't Hooft-Veltman D_s = D = 4 - 2 eps, Feynman gauge). No channel totals, counterterms, or other kinematic points; uncertainties exclude upstream binary64 kinematic rounding.", "One numerator exporter (255 words per graph); stored fresh primes 900 and 901 (F016: 18,870 checked, 0 mismatches; F017: 18,870 checked, 0 mismatches; 37,740 total) share the RustRed reduction checkpoint; no independent IBP solver.", "Single pure-HEPKit RustFlow engine (0 banned binary64 bank files consumed; 74/74 master slots verified under exact rational Symanzik (U,F) identities across both producer banks, plus 21/21 compact-sector invariance checks; 24/24 factorizable T1xT1, T1xB, BxB masters verified analytically to <= 4.596e-33). Fits A and B do not constitute independent solver validation; hkc_v2 links Symbolica with transitive rug symbols (zero direct rug calls). No master bank is shipped in the public benchmark package (provenance digests only).", "Published orders eps^-8..+1 in all four charts (eps^-8..-2 are diagnostic numerical zeros; genuine orders eps^-1..+1; Im is numerically zero at all orders). Master reads are restricted to the certified window eps^-4..+3 (R valuation -1; max master order needed at eps^+1 is +2). Worst certified eps^0 u_rel from authoritative Producer A is 2.551e-9 (FamId) and 3.100e-10 (FamBeam), over five orders of magnitude below the 1e-3 cut. Keep strict three-significant-digit outward u_abs and numerical_zero flags across all 480 entries from u_abs_outward_3sig_eps_m8_p1 in this manifest (0/480 shortfalls, 0/480 tightness diffs vs Producer A). Digits beyond u_abs are informational; entries flagged numerical_zero carry no physical precision.", "Six bit-identical intra-batch closed-top-loop orientation pairs (D2954=D2974, D3218=D3238, D5035=D5186, D5108=D5182, D5344=D5368, D5465=D5487; distinct stable IDs, identical exported words, exact overall loop-momentum negation): keep both distinct stable IDs and sum both in totals; never present one partner as an independent verification of the other; orientation equality rests on the single numerator exporter.", "Disclose listed real single-pole partners in P4_allow_list (56 links total, eps^-1 Re only, same exponent and same sign): all 12 graphs share eps^-1 Re (38.57-38.84 digits) with M91e9140ee4 partners in benchmarks/frontD-wave2-partA-30graphs/results.json, and 8 graphs (D5035, D5186, D5108, D5182, D5344, D5368, D5465, D5487) additionally share eps^-1 Re (14.47-15.27 digits) with factorized 1-loop x 1-loop partners in benchmarks/gg-closed-higgs-open-top-abelian-vertex/. All 56 links are proven non-isomorphic with cleanly separated finite orders (eps^0, eps^+1). Only listed eps^-1 Re pole partners are allowed, never finite (eps^0, eps^+1) values.", "Closes 12/12 (100.0%) of coupled-top-loop-higgs-on-loop graphs in integral family M4b7a9e1755 (family census 0 -> 12 / 24 = 50.0% in gg-two_loop_born-0). All 12 stable IDs appear without values in dashboard/ (not_started at a547f750490d) and in two compressed non-value-bearing metadata fixtures."], "transport_tol": "1e-100", "values_sha256": {"26c8913d8977f6a791b3fd66aa0690d6": {"gg-two_loop_born-0": "2118916d310ea84718cb079280b841f6a612c9264b0df4b88103828fd9b423a2"}, "2ccb4cdc94d0b5ba17ac2338c81b3bed": {"gg-two_loop_born-0": "741ebdb7d7f9718d7a2de9c56e192dc359908ec6be90693e0843257210fa0428"}, "4ddd27bb7a744c6dbc7da26e81893d34": {"gg-two_loop_born-0": "504f8f69429b93a042ed4e94de3d0d6d42c6400d9c071561b8357c80e82dfbc1"}, "512298a3cdf910fe162f7301ad1d4b19": {"gg-two_loop_born-0": "9d71595acb0aa1d0bdbdd800b0ecc9b6ff37749060780c7bf19c8c5dbce41b29"}, "6eb805e1fdad0d7a695b7d9e3bc3b255": {"gg-two_loop_born-0": "741ebdb7d7f9718d7a2de9c56e192dc359908ec6be90693e0843257210fa0428"}, "759d82b6d63a8fa2a74b001a2a9a163d": {"gg-two_loop_born-0": "04d53882dae6555c9f64ba15b74afab0d4e082540ef84b8cb00fc082b8d4b9ba"}, "7ef6de713852f70b5d96bc1ffd73e172": {"gg-two_loop_born-0": "504f8f69429b93a042ed4e94de3d0d6d42c6400d9c071561b8357c80e82dfbc1"}, "8ba2acd69e6265c5cceb8e90a8d62bcc": {"gg-two_loop_born-0": "2118916d310ea84718cb079280b841f6a612c9264b0df4b88103828fd9b423a2"}, "a39b82b12ca7d15e792ab1ea1b4cde95": {"gg-two_loop_born-0": "04d53882dae6555c9f64ba15b74afab0d4e082540ef84b8cb00fc082b8d4b9ba"}, "ba8b153048c37136a58247f8a8f7e09d": {"gg-two_loop_born-0": "9d71595acb0aa1d0bdbdd800b0ecc9b6ff37749060780c7bf19c8c5dbce41b29"}, "d695e3b9fd34740a4fcb17079f830069": {"gg-two_loop_born-0": "17c32bb366ccab6d52b46eda9627ebfead4b331a3b0e77a9f0c63cb49b80809c"}, "d99576d24907f6ce84ee054c12a8ce75": {"gg-two_loop_born-0": "17c32bb366ccab6d52b46eda9627ebfead4b331a3b0e77a9f0c63cb49b80809c"}}, "verdict": "12/12 release_shared_pole_allowlist, 0 withhold", "within_u_pairs": [["D2954", "D2974", ["-1 re", "0 re", "1 re"]], ["D3218", "D3238", ["-1 re", "0 re", "1 re"]], ["D5035", "D5186", ["-1 re", "0 re", "1 re"]], ["D5108", "D5182", ["-1 re", "0 re", "1 re"]], ["D5344", "D5368", ["-1 re", "0 re", "1 re"]], ["D5465", "D5487", ["-1 re", "0 re", "1 re"]]]}""")
NAME = SPEC["name"]
FILES = ["README.md", "results.json", "identity.json", "catalogue_entries.json", "manifest.json", "verification_summary.json", "verify.py"]
PINNED = ["README.md", "results.json", "identity.json", "catalogue_entries.json", "verify.py"]
CHARTS = ["exp|mu=mt", "raw|mu=mt", "exp|mu2=1", "raw|mu2=1"]
ORDERS = list(range(SPEC["orders"][0], SPEC["orders"][1] + 1))
ENTRY_KEYS = ["im", "numerical_zero", "re", "route_AB", "u_abs", "u_abs_diagnostic_6sf", "u_rel"]
KMIN = 12
HAS_ALLOW = bool(SPEC["guard_allow"])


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
    need(m["base_revision"] == SPEC["base_revision"] and m["overlap_scan_revision"] == SPEC["scan_revision"], "manifest base / scan revision")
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
    need(r["orders_published"] == SPEC["orders"], "published order range altered")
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
    need(not ({g[0] for g in got} & set(SPEC["excluded"])), "an excluded graph is published in this package")
    i = J(F, "identity.json")
    need([[g["display_name"], g["stable_id"], g["cell"], g["integral_family"]] for g in i["graphs"]] == SPEC["graphs"], "identity.json graph list")
    need(all(g["status_at_base_revision"] == "not_started" for g in i["graphs"]), "identity status at base")
    need(i["dashboard_counts"] == SPEC["dashboard_counts"], "identity dashboard counts")
    need(i["family_census"] == SPEC["family_census"] and i["base_revision"] == SPEC["base_revision"], "identity family census / base revision")
    dc = SPEC["dashboard_counts"]
    need(dc["after"]["total_complete"] - dc["before"]["total_complete"] == SPEC["count"], "public two-loop increment")
    need(dc["before"]["open"] - dc["after"]["open"] == SPEC["count"], "open count decrement")
    need(sum(v["new"] for v in dc["cells"].values()) == SPEC["count"], "cell increments")
    for cell, v in dc["cells"].items():
        need(v["complete_after"] - v["complete_before"] == v["new"] == sum(1 for g in got if g[2] == cell), "cell increment " + cell)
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
    """this package withholds no graph; graphs excluded from it (published elsewhere or certified separately) are named, never valued"""
    r = J(F, "results.json")
    w = r["withheld"]
    need(w["count"] == 0 and w["display_names"] == [] and sorted(w) == ["count", "display_names", "statement"], "withheld record altered")
    need(len(graphs(r)) == SPEC["count"] == len(SPEC["graphs"]), "graph count differs from the certified count")
    need(r["certified_partitions"] == SPEC["partitions"], "certified partitions altered")
    ex = r["excluded_from_this_package"]
    need(ex["display_names"] == SPEC["excluded"] and ex["count"] == len(SPEC["excluded"]), "excluded-graph record altered")
    blob = F["results.json"].decode()
    for D in SPEC["excluded"]:
        need(not any(g["display_name"] == D for g in graphs(r)), "excluded graph %s carries values" % D)


def c_labels(F, ctx):
    r = J(F, "results.json")
    m = J(F, "manifest.json")
    need(r["standing_labels"] == SPEC["standing_labels"], "the required standing labels are not verbatim")
    need(m["standing_labels"] == SPEC["standing_labels"], "manifest standing labels are not verbatim")
    need(len(SPEC["standing_labels"]) == SPEC["standing_label_count"], "standing label count pinned")
    for g in graphs(r):
        need(g["standing_labels"] == "all %d standing_labels of this release apply" % SPEC["standing_label_count"], "per-graph standing-label reference " + g["display_name"])
    names = [g["display_name"] for g in graphs(r)]
    for where, d in (("results.json", r), ("manifest.json", m)):
        need(all(k in d for k in ("P4_allow_list", "P4_allow_list_release_time_additions", "guard_allow_list_normalised")), "allow-list blocks missing from " + where)
        need(sha(canon(d.get("P4_allow_list"))) == SPEC["allow_list_sha256"], "P4_allow_list is not the certified block verbatim in " + where)
        need(sha(canon(d.get("P4_allow_list_release_time_additions"))) == SPEC["additions_sha256"], "release-time allow-list additions altered in " + where)
        need(d.get("guard_allow_list_normalised") == SPEC["guard_allow"], "normalised guard allow-list altered in " + where)
    if HAS_ALLOW:
        need(sorted(r["P4_allow_list"]) == sorted(names), "the certified allow-list must cover every graph of the package")
    for D, lst in SPEC["guard_allow"].items():
        need(D in names, "guard allow-list for a graph outside the package")
        for o, p, f in lst:
            need(o < 0, "allow-list extended to a finite order: %s eps^%d" % (D, o))
    for x in r["P4_allow_list_release_time_additions"] or []:
        need(x["non_isomorphic"] is True and all(int(k.split()[0]) < 0 for k in x["shared_order_parts"]), "release-time addition not proven / not pole-only: " + x["graph"])
        need(Dm(x["eps0_min_sep_over_sum_u"]) > 100, "release-time addition without eps^0 separation: " + x["graph"])
    ib = r["intra_batch_disclosures"]
    need(sorted([x["pair"], x["orders"]] for x in ib) == sorted([p[:2], p[2]] for p in SPEC["intra_pairs"]), "intra-batch disclosures differ from the pin")
    for x in ib:
        need(x["stable_ids_distinct"] is True and x["stable_ids"][0] != x["stable_ids"][1], "intra-batch pair must keep distinct stable IDs: " + "/".join(x["pair"]))
    need(r["release_allow_list_note"] == SPEC["allow_list_note"], "allow-list note altered")
    d = r["disclosures"]
    ou = d["outward_u_abs"]
    need(ou["entries"] == len(ORDERS) * 4 * SPEC["count"] and ou["shortfalls"] == 0 and ou["zero_floor_violations"] == 0, "outward u_abs disclosure")
    readme = F["README.md"].decode()
    for s_ in SPEC["readme_must_contain"]:
        need(s_ in readme, "README lacks required text: " + s_[:40])
    for lab in SPEC["standing_labels"]:
        need(lab in readme, "README lacks a standing label")
    for D, lab, sid in SPEC["allow_list_partners"]:
        need("%s/%s" % (D, lab) in readme and sid in readme, "README lacks the allow-listed partner %s/%s" % (D, lab))
    for D, lst in SPEC["guard_allow"].items():
        for o, p, f in lst:
            need(f in readme, "README lacks an allow-listed partner file of " + D)
    for p_ in SPEC["intra_pairs"]:
        need("/".join(p_[:2]) in readme, "README lacks the intra-batch pair " + "/".join(p_[:2]))
    for g in graphs(r):
        need(g["disposition"] == SPEC["dispositions"][g["display_name"]], "disposition " + g["display_name"])
        need(Dm(g["max_relative_u_eps0"]) <= Dm("1e-3"), "eps^0 precision above the release cut: " + g["display_name"])


def c_digests(F, ctx):
    r = J(F, "results.json"); m = J(F, "manifest.json")
    for g in graphs(r):
        d = values_digest(g)
        need(m["graph_values_sha256"].get(g["stable_id"], {}).get(g["cell"]) == d, "manifest value digest " + g["display_name"])
        need(SPEC["values_sha256"].get(g["stable_id"], {}).get(g["cell"]) == d, "value digest differs from the pin in verify.py: " + g["display_name"])
    need(sum(len(v) for v in m["graph_values_sha256"].values()) == SPEC["count"], "manifest digest count")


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
                for p in ("re", "im", "u_abs", "u_abs_diagnostic_6sf", "route_AB"):
                    _num(e[p])
                need(isinstance(e["numerical_zero"], bool), "zero flag type")
                need(_num(e["u_abs"]) >= 0, "negative u_abs")
                if not e["numerical_zero"]:
                    for p in ("re", "im"):
                        if Dm(e[p]) != 0:
                            need(len(e[p].lstrip("-").replace(".", "").split("e")[0].split("E")[0].lstrip("0")) >= 150,
                                 "value precision lost %s %s %d" % (g["display_name"], ch, o))


def c_rounding(F, ctx):
    bad = 0; n = 0
    for g in graphs(J(F, "results.json")):
        for ch in CHARTS:
            for o in ORDERS:
                e = g["values"][ch][str(o)]
                n += 1
                u, d6 = Dm(e["u_abs"]), Dm(e["u_abs_diagnostic_6sf"])
                if e["u_abs"] == "0":
                    ok = d6 == 0 and Dm(e["re"]) == 0 and Dm(e["im"]) == 0
                else:
                    ok = (u >= d6 and u > 0 and re.fullmatch(r"[1-9]\.[0-9]{2}e-?[0-9]+", e["u_abs"]) is not None)
                bad += not ok
    need(n == len(ORDERS) * 4 * SPEC["count"], "entry count")
    need(bad == 0, "%d u_abs entries are not outward 3-significant-digit bounds at or above the 6-digit diagnostic" % bad)
    cu = {g["display_name"]: {ch: {str(o): [g["values"][ch][str(o)]["u_abs"], g["values"][ch][str(o)]["numerical_zero"]] for o in ORDERS}
                              for ch in CHARTS} for g in graphs(J(F, "results.json"))}
    need(sha(canon(cu)) == SPEC["certified_u_abs_sha256"], "u_abs / zero flags differ from the certified outward values")


def c_zero(F, ctx):
    lead = {}; ez = []
    for g in graphs(J(F, "results.json")):
        lo = None
        for ch in CHARTS:
            for o in ORDERS:
                e = g["values"][ch][str(o)]
                re_, im_, u = Dm(e["re"]), Dm(e["im"]), Dm(e["u_abs"])
                mx = max(abs(re_), abs(im_))
                need(e["numerical_zero"] == (mx <= u), "zero flag %s %s %d" % (g["display_name"], ch, o))
                need(not (mx != 0 and u == 0), "zero-floor violation %s %s %d" % (g["display_name"], ch, o))
                if mx == 0 and u == 0:
                    ez.append("%s %s %d" % (g["display_name"], ch, o))
                if e["numerical_zero"]:
                    need(e["u_rel"] is None, "u_rel on a numerical zero")
                else:
                    need(e["u_rel"] is not None and abs(Dm(e["u_rel"]) - u / mx) <= Dm("5e-4") * (u / mx), "u_rel %s %s %d" % (g["display_name"], ch, o))
                    lo = o if lo is None else min(lo, o)
        lead[g["display_name"]] = lo
        rel = {ch: Dm(g["values"][ch]["0"]["u_abs"]) / max(abs(Dm(g["values"][ch]["0"]["re"])), abs(Dm(g["values"][ch]["0"]["im"]))) for ch in CHARTS}
        need(all(abs(Dm(g["relative_u_eps0"][ch]) - rel[ch]) <= Dm("5e-4") * rel[ch] for ch in CHARTS), "relative_u_eps0 " + g["display_name"])
        need(abs(Dm(g["max_relative_u_eps0"]) - max(rel.values())) <= Dm("5e-4") * max(rel.values()), "max_relative_u_eps0 " + g["display_name"])
        need(g["leading_significant_order"] == lo, "leading_significant_order " + g["display_name"])
    need(lead == SPEC["leading_order"], "genuine pole structure (leading significant order) differs from the pin")
    need(sha(canon(sorted(ez))) == SPEC["exact_zero_sha256"], "exact-zero entries differ from the pin")


def c_transport(F, ctx):
    C = consts()
    need(str(C["gamma"])[:52] == "0.57721566490153286060651209008240243104215933593992", "Euler gamma self-test")
    worst = Dm(0)
    tol = Dm(SPEC["transport_tol"])
    lo = ORDERS[0]
    for g in graphs(J(F, "results.json")):
        base = {o: (Dm(g["values"]["exp|mu=mt"][str(o)]["re"]), Dm(g["values"]["exp|mu=mt"][str(o)]["im"])) for o in ORDERS}
        for ch in CHARTS[1:]:
            a = C["a"][ch]
            c = [Dm(1)]
            for k in range(1, 12):
                c.append(c[-1] * a / k)
            for o in ORDERS:
                e = g["values"][ch][str(o)]
                tre = sum(c[k] * base[o - k][0] for k in range(o - lo + 1))
                tim = sum(c[k] * base[o - k][1] for k in range(o - lo + 1))
                sc = max(abs(Dm(e["re"])), abs(Dm(e["im"])), Dm(e["u_abs"]), Dm("1e-300"))
                d = max(abs(Dm(e["re"]) - tre), abs(Dm(e["im"]) - tim)) / sc
                worst = max(worst, d)
                need(d <= tol, "chart transport %s %s eps^%d: %.3e" % (g["display_name"], ch, o, d))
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
    need(pairs_of(r) == SPEC["within_u_pairs"], "intra-batch values within combined u_abs differ from the disclosed pairs")
    # no 12-digit coincidence between distinct graphs on any chart, order or part, except declared pairs at declared or numerical-zero orders
    seen = {}
    for g in graphs(r):
        for ch in CHARTS:
            for o in ORDERS:
                e = g["values"][ch][str(o)]
                for p in ("re", "im"):
                    v = Dm(e[p])
                    if v == 0:
                        continue
                    k = _rk(abs(v), KMIN)
                    seen.setdefault((k.adjusted(), str(k.scaleb(-k.adjusted()))), set()).add((g["display_name"], o, e["numerical_zero"]))
    allowed = {}
    for a, b, os_, kind in SPEC["intra_pairs"]:
        allowed[tuple(sorted([a, b]))] = set(os_)
    for s in seen.values():
        gs = sorted({x[0] for x in s})
        if len(gs) < 2:
            continue
        for a, b in itertools.combinations(gs, 2):
            decl = allowed.get((a, b))
            need(decl is not None, "12-digit intra-batch collision outside the disclosed pairs: %s/%s" % (a, b))
            for x in s:
                if x[0] in (a, b):
                    need(x[1] in decl or x[2], "12-digit intra-batch collision at an undisclosed order: %s/%s eps^%d" % (a, b, x[1]))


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
    if tok_exp == v.adjusted():
        vd = "".join(str(x) for x in v.as_tuple().digits)
        c = 0
        while c < min(len(tok_digits), len(vd)) and tok_digits[c] == vd[c]:
            c += 1
        if c >= KMIN:
            return c
    return KMIN if abs(tv - v) <= Dm("1e-12") * v else 0


def is_table(rel):
    return rel.startswith("benchmarks/") and os.path.basename(rel) in ("results.json", "results.json.gz", "release-table.json", "release-table.json.gz")


def keyed(o, keys, out):
    if isinstance(o, dict):
        sid, cell = o.get("stable_id"), o.get("cell")
        if isinstance(sid, str) and isinstance(cell, str) and (sid, cell) in keys and any(k in o for k in ("values", "value", "results", "eps_orders", "charts")):
            out.append((sid, cell))
        for v in o.values():
            keyed(v, keys, out)
    elif isinstance(o, list):
        for v in o:
            keyed(v, keys, out)


def _enc(rel, b):
    return gzip.compress(b, mtime=0) if rel.endswith(".gz") else b


def _allow_set(allow):
    return {(g, o, p, f) for g, lst in allow.items() for o, p, f in lst}


def scan_table(rel, b, comps, allow):
    """allow: {display_name: [[order, part, rel path]]}, the normalised binding allow-list.
    Fails on any >= 12-digit agreement, except a pole-order agreement listed for that graph, order, part and file."""
    if rel.endswith(".gz"):
        b = gzip.decompress(b)
    errs = []
    A = _allow_set(allow)
    if is_table(rel):
        try:
            doc = json.loads(b)
        except Exception:
            return ["unreadable table: " + rel]
        hits = []
        keyed(doc, {(x[1], x[2]) for x in SPEC["graphs"]}, hits)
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
            if (g, o, p, rel) in A:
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
    for rel in sorted({f for lst in SPEC["guard_allow"].values() for o, p, f in lst}):
        p = os.path.join(root, *rel.split("/"))
        if os.path.isfile(p):
            out[rel] = p
    return out


def _sig_value(r, D=None, o=None, p=None, ch="exp|mu=mt"):
    for g in graphs(r):
        if D is not None and g["display_name"] != D:
            continue
        for oo in ([o] if o is not None else ORDERS):
            for pp in ([p] if p is not None else ("re", "im")):
                e = g["values"][ch][str(oo)]
                if abs(Dm(e[pp])) > Dm(e["u_abs"]):
                    return g["display_name"], oo, pp, Dm(e[pp])
    raise Fail("control setup: no significant value")


def c_guard(F, ctx):
    r = J(F, "results.json")
    comps = components(r)
    allow = SPEC["guard_allow"]
    v0 = _sig_value(r, o=0)[3]
    need(scan_table("benchmarks/x/results.json", json.dumps({"source": "benchmarks/" + NAME, "copied": ["%.30e" % v0]}).encode(), comps, allow) == [],
         "guard self-test: citing table flagged")
    need(scan_table("benchmarks/x/results.json", json.dumps({"copied": ["%.30e" % v0]}).encode(), comps, allow) != [],
         "guard self-test: uncited finite copy not flagged")
    if HAS_ALLOW:
        D, lst = sorted(allow.items())[0]
        o, p, f0 = lst[0]
        vm = _gv(r, D, "exp|mu=mt", o, p)
        need(scan_table(f0, _enc(f0, json.dumps({"copied": ["%.40e" % vm]}).encode()), comps, allow) == [], "guard self-test: allow-listed pole value flagged")
        need(scan_table("benchmarks/x/results.json", json.dumps({"copied": ["%.40e" % vm]}).encode(), comps, allow) != [], "guard self-test: pole outside the allow-list not flagged")
    errs = []
    for rel, b in sorted((ctx.get("extra") or {}).items()):
        errs += scan_table(rel, b, comps, allow)
    if not ctx.get("control"):
        tabs = repo_tables()
        ctx["guard_mode"] = "package only (no repository checkout)" if tabs is None else "repository checkout: %d value tables and allow-listed partner files" % len(tabs)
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
             re.compile(_j(r"\b(?:op(?:\d+|[A-Z]{2}|\*[A-Z0-9])(?:-v\d+)?|Rev\d+|P\d|[a-z]+", r"-v\d{2})\b")),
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


CHECKS = [("manifest_and_pins", c_manifest), ("schema", c_schema), ("identity_and_counts", c_identity), ("withheld_and_excluded", c_withheld),
          ("labels_and_disclosures", c_labels), ("value_digests", c_digests), ("value_format", c_format), ("u_abs_outward_rounding", c_rounding),
          ("zero_flags_and_pole_structure", c_zero), ("chart_transport_mu_scale", c_transport), ("intra_batch_pairs", c_pairs),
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
        gv = {}
        for g in graphs(r):
            gv.setdefault(g["stable_id"], {})[g["cell"]] = values_digest(g)
        m["graph_values_sha256"] = gv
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
    e = _entry(r); v = Dm(e["re"]); e["re"] = "%.15e" % v


def nc_finite_re_scaled(r):
    e = _entry(r); e["re"] = str(Dm(e["re"]) * Dm("1.000000001"))


def nc_u_abs_shrink(r):
    e = _entry(r); u = Dm(e["u_abs"]); e["u_abs"] = "%.2e" % (u * Dm("0.9"))


def nc_u_abs_below_diag(r):
    for g in graphs(r):
        for ch in CHARTS:
            for o in ORDERS:
                e = g["values"][ch][str(o)]
                if Dm(e["u_abs"]) != 0:
                    e["u_abs"] = "%.2e" % (Dm(e["u_abs_diagnostic_6sf"]) * Dm("0.99"))


def nc_u_abs_four_digits(r):
    e = _entry(r); e["u_abs"] = "%.3e" % Dm(e["u_abs"])


def nc_u_abs_diag_raised(r):
    e = _entry(r); e["u_abs_diagnostic_6sf"] = "%.5e" % (Dm(e["u_abs"]) * Dm("1.001"))


def nc_u_abs_not_certified(r):
    e = _entry(r); u = Dm(e["u_abs"]); q = Dm(1).scaleb(u.adjusted() - 2); e["u_abs"] = "%.2e" % (u + q)


def nc_zero_flag(r):
    e = _entry(r); e["numerical_zero"] = not e["numerical_zero"]


def nc_zero_floor(r):
    for o in ORDERS:
        e = graphs(r)[0]["values"]["exp|mu=mt"][str(o)]
        if Dm(e["u_abs"]) == 0:
            e["re"] = "1.0e-60"; return
    e = graphs(r)[0]["values"]["exp|mu=mt"][str(ORDERS[0])]; e["u_abs"] = "0"


def nc_high_pole(r):
    e = graphs(r)[0]["values"]["exp|mu=mt"][str(ORDERS[0])]
    e["re"] = "1.5e-3"; e["numerical_zero"] = False; e["u_rel"] = "%.3e" % (max(Dm(e["u_abs"]), Dm("1e-30")) / Dm("1.5e-3"))


def nc_below_lead_nonzero(r):
    g = graphs(r)[0]; lo = SPEC["leading_order"][g["display_name"]]
    e = g["values"]["exp|mu=mt"][str(lo - 1)]
    e["re"] = "1.5e-3"; e["numerical_zero"] = False; e["u_rel"] = "%.3e" % (max(Dm(e["u_abs"]), Dm("1e-30")) / Dm("1.5e-3"))


def nc_transport(r):
    e = _entry(r, ch="raw|mu2=1"); v = Dm(e["re"]); e["re"] = str(v + v * Dm("1e-80"))


def nc_mu_scale_swap(r):
    g = graphs(r)[0]
    g["values"]["exp|mu2=1"], g["values"]["raw|mu2=1"] = g["values"]["raw|mu2=1"], g["values"]["exp|mu2=1"]


def nc_order_missing(r):
    del graphs(r)[0]["values"]["exp|mu=mt"][str(ORDERS[-1])]


def nc_order_added(r):
    g = graphs(r)[0]
    for ch in CHARTS:
        g["values"][ch][str(ORDERS[-1] + 1)] = copy.deepcopy(g["values"][ch][str(ORDERS[-1])])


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


def nc_excluded_published(r):
    g = copy.deepcopy(graphs(r)[-1]); g["display_name"] = SPEC["excluded"][0]; r["graphs"].append(g)


def nc_excluded_record(r):
    r["excluded_from_this_package"]["display_names"] = r["excluded_from_this_package"]["display_names"][1:]


def nc_label_removed(r):
    r["standing_labels"] = r["standing_labels"][:-1]


def nc_label_altered(r):
    r["standing_labels"][0] = r["standing_labels"][0] + " (altered)"


def nc_allow_missing(r):
    del r["P4_allow_list"]


def nc_allow_entry_dropped(r):
    d = r["P4_allow_list"]; del d[sorted(d)[0]]


def nc_allow_text_altered(r):
    d = r["P4_allow_list"]; k = sorted(d)[0]; d[k] = {"altered": d[k]}


def nc_guard_allow_finite(r):
    D = sorted(r["guard_allow_list_normalised"])[0]; f = r["guard_allow_list_normalised"][D][0][2]
    r["guard_allow_list_normalised"][D].append([0, "re", f])


def nc_guard_allow_file_added(r):
    D = sorted(r["guard_allow_list_normalised"])[0]
    r["guard_allow_list_normalised"][D].append([-2, "re", "benchmarks/other-package/results.json"])


def nc_addition_unproven(r):
    r["P4_allow_list_release_time_additions"][0]["non_isomorphic"] = False


def nc_addition_finite(r):
    r["P4_allow_list_release_time_additions"][0]["shared_order_parts"].append("0 re")


def nc_addition_dropped(r):
    r["P4_allow_list_release_time_additions"] = r["P4_allow_list_release_time_additions"][1:]


def nc_manifest_allow_missing(d):
    del d["P4_allow_list"]


def nc_manifest_labels_missing(d):
    d["standing_labels"] = d["standing_labels"][1:]


def nc_intra_dropped(r):
    r["intra_batch_disclosures"] = r["intra_batch_disclosures"][1:]


def nc_intra_merged(r):
    r["intra_batch_disclosures"][0]["stable_ids_distinct"] = False


def nc_intra_order_widened(r):
    r["intra_batch_disclosures"][0]["orders"] = r["intra_batch_disclosures"][0]["orders"] + [2]


def nc_intra_collision(r):
    """copy graph 0's values onto the first graph that is not a disclosed partner of it"""
    a = graphs(r)[0]["display_name"]
    paired = {x for p in SPEC["intra_pairs"] for x in p[:2] if a in p[:2]}
    j = next(i for i, g in enumerate(graphs(r)) if i > 0 and g["display_name"] not in paired)
    graphs(r)[j]["values"] = copy.deepcopy(graphs(r)[0]["values"])


def nc_withheld_claimed(r):
    r["withheld"]["count"] = 1; r["withheld"]["display_names"] = [graphs(r)[-1]["display_name"]]


def nc_partition(r):
    r["certified_partitions"]["withhold"] = [graphs(r)[-1]["display_name"]]


def nc_verdict(r):
    r["verdict"] = r["verdict"] + " (altered)"


def nc_cert_credit(r):
    r["credits"]["independent_cross_model_certification"] = "unnamed reviewer"


def nc_producer_credit(r):
    r["producer_model"] = "unknown producer"


def nc_orders_claimed(r):
    r["orders_published"] = [ORDERS[0], ORDERS[-1] + 1]


def nc_precision_cut(r):
    graphs(r)[0]["max_relative_u_eps0"] = "1.5e-3"


def nc_disposition(r):
    g = graphs(r)[0]; g["disposition"] = "release_zero_overlap" if g["disposition"] != "release_zero_overlap" else "release_shared_pole_allowlist"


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


def nc_readme_partner(F):
    D, lab, sid = SPEC["allow_list_partners"][0]
    F["README.md"] = F["README.md"].replace(("%s/%s" % (D, lab)).encode(), D.encode()); repin(F)


def nc_readme_pair(F):
    p = SPEC["intra_pairs"][0]
    F["README.md"] = F["README.md"].replace(("/".join(p[:2])).encode(), p[0].encode()); repin(F)


def nc_readme_counts(F):
    s = SPEC["readme_must_contain"][-1].encode()
    F["README.md"] = F["README.md"].replace(s, b"(count removed)"); repin(F)


def nc_hygiene_char(F):
    F["README.md"] = F["README.md"] + ("\ncontact: someone" + chr(64) + "example.org\n").encode(); repin(F)


def nc_hygiene_path(F):
    F["README.md"] = F["README.md"] + ("\nsee " + _j("/sha", "red/") + "x\n").encode(); repin(F)


def nc_hygiene_tag(F):
    F["README.md"] = F["README.md"] + ("\nrun by " + _j("H", "V") + " on the cluster\n").encode(); repin(F)


def nc_hygiene_worker(F):
    F["README.md"] = F["README.md"] + ("\ncertified by " + _j("o", "p7-v12") + "\n").encode(); repin(F)


def nc_hygiene_url(F):
    F["README.md"] = F["README.md"] + ("\nsee " + _j("https", "://") + "x." + _j("trycloud", "flare") + ".com\n").encode(); repin(F)


def nc_summary(F):
    s = J(F, "verification_summary.json"); s["checks"][0]["result"] = "fail"; F["verification_summary.json"] = dump(s)
    F["MANIFEST.sha256"] = "".join("%s  %s\n" % (sha(F[n]), n) for n in FILES).encode()


def _gv(r, D, ch, o, part):
    g = [x for x in graphs(r) if x["display_name"] == D][0]
    return Dm(g["values"][ch][str(o)][part])


def _guard_copy(o, part, digits):
    def go(F):
        r = J(F, "results.json")
        D, oo, pp, v = _sig_value(r, o=o, p=part)
        return {"benchmarks/other-package/results.json": json.dumps({"copied": [("%." + str(digits - 1) + "e") % v]}).encode()}
    return go


def _guard_pole_uncited(F):
    r = J(F, "results.json")
    D, lst = sorted(SPEC["guard_allow"].items())[0]
    o, p, f = lst[0]
    return {"benchmarks/other-package/results.json": json.dumps({"copied": ["%.20e" % _gv(r, D, "exp|mu=mt", o, p)]}).encode()}


def _guard_pole_other_graph_file(F):
    """a value of graph A at an allowed (order, part), placed in a file that is allow-listed only for another graph"""
    r = J(F, "results.json")
    A = _allow_set(SPEC["guard_allow"])
    for D, lst in sorted(SPEC["guard_allow"].items()):
        for o, p, f in lst:
            for D2, lst2 in sorted(SPEC["guard_allow"].items()):
                for o2, p2, f2 in lst2:
                    if (D, o, p, f2) not in A:
                        return {f2: _enc(f2, json.dumps({"copied": ["%.20e" % _gv(r, D, "exp|mu=mt", o, p)]}).encode())}
    raise Fail("control setup")


def _guard_finite_in_partner(F):
    r = J(F, "results.json")
    D, lst = sorted(SPEC["guard_allow"].items())[0]
    f = lst[0][2]
    D_, o, p, v = _sig_value(r, D=D, o=0)
    return {f: _enc(f, json.dumps({"copied": ["%.13e" % v]}).encode())}


def _guard_wrong_part_in_partner(F):
    """a pole value at an (order, part) that is not allow-listed for that file"""
    r = J(F, "results.json")
    A = _allow_set(SPEC["guard_allow"])
    for D, lst in sorted(SPEC["guard_allow"].items()):
        f = lst[0][2]
        for o in ORDERS:
            if o >= 0:
                continue
            for p in ("re", "im"):
                if (D, o, p, f) in A:
                    continue
                g = [x for x in graphs(r) if x["display_name"] == D][0]
                e = g["values"]["exp|mu=mt"][str(o)]
                if Dm(e[p]) != 0 and len(e[p].lstrip("-").split("e")[0].replace(".", "").lstrip("0")) >= 20:
                    return {f: _enc(f, json.dumps({"copied": ["%.19e" % Dm(e[p])]}).encode())}
    raise Fail("control setup")


def _guard_carry(F):
    """a 13-digit print 3e-13 away from the target (its leading digits may differ by a decimal carry) must still be caught"""
    r = J(F, "results.json")
    v = _sig_value(r, o=ORDERS[-1], ch="raw|mu2=1")[3]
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
    ("value_truncated", "one eps^0 Re truncated to 16 digits", "value_format", mut_results(nc_value_truncated)),
    ("finite_value_scaled", "one eps^0 Re scaled by 1+1e-9 (digests re-pinned)", "chart_transport_mu_scale", mut_results(nc_finite_re_scaled)),
    ("u_abs_shrink", "one u_abs lowered by 10 percent", "u_abs_outward_rounding", mut_results(nc_u_abs_shrink)),
    ("u_abs_below_diagnostic", "every nonzero u_abs set below its 6-digit diagnostic print", "u_abs_outward_rounding", mut_results(nc_u_abs_below_diag)),
    ("u_abs_four_digits", "one u_abs printed with four significant digits", "u_abs_outward_rounding", mut_results(nc_u_abs_four_digits)),
    ("u_abs_diagnostic_raised", "one 6-digit diagnostic raised above the published u_abs", "u_abs_outward_rounding", mut_results(nc_u_abs_diag_raised)),
    ("u_abs_not_certified", "one u_abs raised by one unit in its 3rd digit (no longer the certified value)", "u_abs_outward_rounding", mut_results(nc_u_abs_not_certified)),
    ("zero_flag_flip", "one numerical_zero flag inverted", "zero_flags_and_pole_structure", mut_results(nc_zero_flag)),
    ("zero_floor_violation", "a nonzero value given u_abs = 0", "zero_flags_and_pole_structure", mut_results(nc_zero_floor)),
    ("lowest_order_nonzero", "the lowest published order made significant", "zero_flags_and_pole_structure", mut_results(nc_high_pole)),
    ("below_leading_order_nonzero", "the order below the pinned leading order made significant", "zero_flags_and_pole_structure", mut_results(nc_below_lead_nonzero)),
    ("u_rel_wrong", "one u_rel tripled", "zero_flags_and_pole_structure", mut_results(nc_u_rel)),
    ("precision_cut_exceeded", "a graph's eps^0 relative uncertainty set above the 1e-3 cut", "labels_and_disclosures", mut_results(nc_precision_cut)),
    ("disposition_altered", "a graph's certified disposition changed", "labels_and_disclosures", mut_results(nc_disposition)),
    ("transport_break", "one raw|mu2=1 eps^0 Re perturbed at 1e-80 relative", "chart_transport_mu_scale", mut_results(nc_transport)),
    ("mu_scale_swap", "exp|mu2=1 and raw|mu2=1 charts swapped", "chart_transport_mu_scale", mut_results(nc_mu_scale_swap)),
    ("order_missing", "the highest published order of one chart removed", "value_format", mut_results(nc_order_missing)),
    ("order_added", "an order beyond the published range added", "value_format", mut_results(nc_order_added)),
    ("orders_claim_widened", "the declared published order range widened", "schema", mut_results(nc_orders_claimed)),
    ("chart_missing", "one chart of one graph removed", "value_format", mut_results(nc_chart_missing)),
    ("chart_added", "a fifth chart added to one graph", "value_format", mut_results(nc_chart_added)),
    ("graph_dropped", "last graph removed", "identity_and_counts", mut_results(nc_graph_dropped)),
    ("graph_duplicated", "first graph duplicated", "identity_and_counts", mut_results(nc_graph_duplicated)),
    ("stable_id_changed", "one stable ID altered", "identity_and_counts", mut_results(nc_stable_id)),
    ("family_changed", "one integral family altered", "identity_and_counts", mut_results(nc_census)),
    ("dashboard_count_altered", "public two-loop count after the move altered", "identity_and_counts", mut_json("catalogue_entries.json", nc_dashboard_count)),
    ("base_status_altered", "a base-revision status set to complete", "identity_and_counts", mut_json("identity.json", nc_identity_status)),
    ("withheld_claimed", "one graph marked as withheld", "withheld_and_excluded", mut_results(nc_withheld_claimed)),
    ("partition_altered", "one graph moved to the withhold partition", "withheld_and_excluded", mut_results(nc_partition)),
    ("verdict_altered", "verdict text changed", "schema", mut_results(nc_verdict)),
    ("certifier_credit_removed", "the independent certifier credit replaced", "schema", mut_results(nc_cert_credit)),
    ("producer_credit_removed", "the producer credit replaced", "schema", mut_results(nc_producer_credit)),
    ("standing_label_removed", "one required standing label removed", "labels_and_disclosures", mut_results(nc_label_removed)),
    ("standing_label_altered", "one required standing label reworded", "labels_and_disclosures", mut_results(nc_label_altered)),
    ("manifest_standing_labels_missing", "one standing label dropped from manifest.json", "labels_and_disclosures", mut_json("manifest.json", nc_manifest_labels_missing)),
    ("readme_label_removed", "one standing label removed from the README", "labels_and_disclosures", nc_readme_label),
    ("readme_count_removed", "the dashboard-count statement removed from the README", "labels_and_disclosures", nc_readme_counts),
    ("allow_list_missing_manifest", "P4_allow_list removed from manifest.json", "labels_and_disclosures", mut_json("manifest.json", nc_manifest_allow_missing)),
    ("intra_batch_collision", "one graph's values copied onto another (digests re-pinned)", "intra_batch_pairs", mut_results(nc_intra_collision)),
    ("guard_uncited_finite_copy", "an uncited table copies an eps^0 value to 30 digits", "repository_guard", _guard_copy(0, None, 30)),
    ("guard_uncited_finite_12", "an uncited table prints a significant eps^0 value to 12 digits", "repository_guard", _guard_copy(0, None, 12)),
    ("guard_near_value", "a 13-digit print 3e-13 relative away from the highest-order value", "repository_guard", _guard_carry),
    ("guard_keyed_record", "another table holds a value record under a key of this package", "repository_guard", _guard_keyed),
    ("hygiene_at_char", "a contact address added to the README", "hygiene", nc_hygiene_char),
    ("hygiene_local_path", "a local path added to the README", "hygiene", nc_hygiene_path),
    ("hygiene_uppercase_tag", "a bare uppercase worker tag added to the README", "hygiene", nc_hygiene_tag),
    ("hygiene_worker_tag", "a worker tag added to the README", "hygiene", nc_hygiene_worker),
    ("hygiene_tunnel_url", "a tunnel URL added to the README", "hygiene", nc_hygiene_url),
    ("summary_tamper", "a summary check marked failed", "summary_consistency", nc_summary),
]
if SPEC["excluded"]:
    NC += [("excluded_graph_published", "an excluded graph added with values", "identity_and_counts", mut_results(nc_excluded_published)),
           ("excluded_record_altered", "one name dropped from the excluded-graph record", "withheld_and_excluded", mut_results(nc_excluded_record))]
if HAS_ALLOW:
    NC += [("allow_list_missing", "P4_allow_list removed from results.json", "labels_and_disclosures", mut_results(nc_allow_missing)),
           ("allow_list_entry_dropped", "one graph dropped from the certified P4_allow_list", "labels_and_disclosures", mut_results(nc_allow_entry_dropped)),
           ("allow_list_text_altered", "one certified allow-list entry rewritten", "labels_and_disclosures", mut_results(nc_allow_text_altered)),
           ("guard_allow_extended_to_finite", "the normalised guard allow-list extended to eps^0", "labels_and_disclosures", mut_results(nc_guard_allow_finite)),
           ("guard_allow_file_added", "an extra file added to the normalised guard allow-list", "labels_and_disclosures", mut_results(nc_guard_allow_file_added)),
           ("readme_partner_removed", "one allow-listed graph/partner pair removed from the README", "labels_and_disclosures", nc_readme_partner),
           ("guard_pole_outside_allow_list", "an uncited table prints an allow-listed pole value to 21 digits", "repository_guard", _guard_pole_uncited),
           ("guard_pole_in_other_graph_file", "a pole value placed in a file allow-listed only for another graph or order", "repository_guard", _guard_pole_other_graph_file),
           ("guard_finite_in_partner_file", "an eps^0 value placed in an allow-listed partner file", "repository_guard", _guard_finite_in_partner),
           ("guard_wrong_part_in_partner_file", "a pole value of a non-allow-listed order or part placed in an allow-listed partner file", "repository_guard", _guard_wrong_part_in_partner)]
if SPEC["has_additions"]:
    NC += [("release_addition_unproven", "a release-time allow-list addition marked unproven", "labels_and_disclosures", mut_results(nc_addition_unproven)),
           ("release_addition_finite", "a release-time allow-list addition extended to eps^0", "labels_and_disclosures", mut_results(nc_addition_finite)),
           ("release_addition_dropped", "one release-time allow-list addition dropped", "labels_and_disclosures", mut_results(nc_addition_dropped))]
if SPEC["intra_pairs"]:
    NC += [("intra_batch_pair_dropped", "one intra-batch disclosure dropped", "labels_and_disclosures", mut_results(nc_intra_dropped)),
           ("intra_batch_pair_merged", "one intra-batch pair marked as sharing a stable ID", "labels_and_disclosures", mut_results(nc_intra_merged)),
           ("intra_batch_orders_widened", "one intra-batch disclosure widened to another order", "labels_and_disclosures", mut_results(nc_intra_order_widened)),
           ("readme_pair_removed", "one intra-batch pair removed from the README", "labels_and_disclosures", nc_readme_pair)]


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
                print("not writing: undetected controls", [(x["name"], x["caught_by"]) for x in new if not x["detected"]]); return 1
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
