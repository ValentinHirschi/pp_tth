#!/usr/bin/env python3
"""Self-contained verifier for benchmarks/symanzik-wave5-15graphs-shared-pole-incl-d196-d331 (Python 3 standard library only, offline).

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
SPEC = json.loads(r"""{"additions_sha256": "4f53cda18c2baa0c0354bb5f9a3ecbe5ed12ab4d8e11ba873c2f11161202b945", "allow_list_note": "binding: the only tolerated repository matches of this package's values are the pole-order (eps^<0) matches listed in guard_allow_list_normalised (graph, order, part, file), which is the certified P4_allow_list reduced to exact-exponent matches plus the release-time additions; finite orders (eps^0, eps^+1) are never allow-listed", "allow_list_partners": [["D0733", "D0571", "81291ee9b1cc15b3d421571742022424"], ["D0733", "D0735", "0b9e127d19567a71bc7bf8d3537989f4"], ["D1242", "D0148", "7e0cddf10041a740b2f82d4005debeeb"], ["D1242", "D0744", "b46ede9f2b798ae48816c4bb05192fb5"], ["D1242", "D1233", "9b5a24ceb4fae57411043f408a390b1f"], ["D1242", "D1243", "1ab0b7f40b332118da3f02a0aa7f34cf"], ["D1270", "D0069", "3654cbff8756675009fd48aed2cafdad"], ["D1270", "D0143", "bf154f4859189c8007a731af83d1a51f"], ["D1270", "D0144", "8c964f741f4652786b4d062bd4ed12ff"], ["D1270", "D0329", "7be30c1534485a97b152d60a467d1226"], ["D1270", "D0768", "6c830ba1e8807520fbbb893749f978d9"], ["D1270", "D1259", "4804b6dc8805e57ab4b34042378c6315"], ["D1270", "D1272", "f9d8d9e50c95f0a8082ffeb1d194a5f7"], ["D1272", "D0069", "3654cbff8756675009fd48aed2cafdad"], ["D1272", "D0143", "bf154f4859189c8007a731af83d1a51f"], ["D1272", "D0144", "8c964f741f4652786b4d062bd4ed12ff"], ["D1272", "D0329", "7be30c1534485a97b152d60a467d1226"], ["D1272", "D0768", "6c830ba1e8807520fbbb893749f978d9"], ["D1272", "D1259", "4804b6dc8805e57ab4b34042378c6315"], ["D1272", "D1270", "14818ac759a899a0c97b29349185ae3f"], ["D1285", "D0073", "58776b6308c3dbdcb2dc9f30575e708d"], ["D1285", "D0146", "c90e690592c8378833d3111af91ea157"], ["D1285", "D0336", "756b08840beba805e21bf27a338f89a4"], ["D1285", "D0796", "878c8a8be87d401c19241fd82b7bf3d1"], ["D1285", "D1286", "0408b79e8eaeb00c229cb9fd4d89b683"], ["D1286", "D0073", "58776b6308c3dbdcb2dc9f30575e708d"], ["D1286", "D0146", "c90e690592c8378833d3111af91ea157"], ["D1286", "D0336", "756b08840beba805e21bf27a338f89a4"], ["D1286", "D0796", "878c8a8be87d401c19241fd82b7bf3d1"], ["D1286", "D1285", "751cb8d8e8ecf1c4d8acab2936570247"], ["D1829", "D1831", "542cce1f042f773511b7ebbcbdf3e93a"], ["D196", "D198", "69c6a00a240726773adb8090dcdc52ca"], ["D196", "D377", "9f56aad182bf5eb5bcb61bf8faa90f10"], ["D331", "D101", "cd515a2b764694bf161e389525c7cc96"], ["D331", "D332", "cc1dcf71c70549b60386e3c6e3ad9cf9"], ["D3383", "D3416", "399410554a043130f0dfdab19bbb7d85"], ["D3398", "D3420", "781e1246eff16598173953d0e0eb8ad1"], ["D359", "D022", "2427145fd95520b308e869d489405fa6"], ["D359", "D030", "f2c9c5138e88ebbd8607c4e300e8dc1c"], ["D359", "D043", "d618e83aa5cd231a1b5f4f3437954b51"], ["D359", "D043", "e92aad2763f290924a031643da01c2d1"], ["D359", "D044", "d9e56c9498318744e164080416c66aab"], ["D359", "D072", "b6169f501e1d30d397345312038be3fa"], ["D359", "D081", "a82792e8f37df0454de33a2ea58b11f0"], ["D359", "D348", "0e47c273b3f6a0a4bd650bb19387e74b"], ["D359", "D361", "c98df983c23c1f3ee05f16ad63164149"], ["D361", "D022", "2427145fd95520b308e869d489405fa6"], ["D361", "D030", "f2c9c5138e88ebbd8607c4e300e8dc1c"], ["D361", "D043", "d618e83aa5cd231a1b5f4f3437954b51"], ["D361", "D043", "e92aad2763f290924a031643da01c2d1"], ["D361", "D044", "d9e56c9498318744e164080416c66aab"], ["D361", "D072", "b6169f501e1d30d397345312038be3fa"], ["D361", "D081", "a82792e8f37df0454de33a2ea58b11f0"], ["D361", "D348", "0e47c273b3f6a0a4bd650bb19387e74b"], ["D361", "D359", "5771e1202771064675358ac92e4209d1"], ["D374", "D033", "9c954a91858d921d9d170552e6657018"], ["D374", "D037", "14132c80d37955d9958657d66a615018"], ["D374", "D046", "501b542387e9d0cad60c2c4ffb8dcea1"], ["D374", "D071", "9432d686e045fc2b1d36f31ec12bbe82"], ["D374", "D088", "f64392c8301e7f33396b1368fc4b0846"], ["D374", "D365", "2addccf07a855e108c4777fe733fe48b"], ["D374", "D375", "0b289f35394757c23f841e2efb955bfd"], ["D375", "D033", "9c954a91858d921d9d170552e6657018"], ["D375", "D037", "14132c80d37955d9958657d66a615018"], ["D375", "D046", "501b542387e9d0cad60c2c4ffb8dcea1"], ["D375", "D071", "9432d686e045fc2b1d36f31ec12bbe82"], ["D375", "D088", "f64392c8301e7f33396b1368fc4b0846"], ["D375", "D365", "2addccf07a855e108c4777fe733fe48b"], ["D375", "D374", "79bbd5fc3658c79a622f45129e689801"]], "allow_list_sha256": "e910f986e981202f11c97c01d9b279a7ef551d9e1aab51efd3076bcbe65aa89d", "base_revision": "40f9c45c399b83ad8d125a2cbc1a164881cde405", "census": {"gg-two_loop_born-0/M18f5b86037": 2, "gg-two_loop_born-0/M6df38ffde1": 2, "gg-two_loop_born-0/Md553a7978f": 5, "qqbar-two_loop_born-0/M18f5b86037": 2, "qqbar-two_loop_born-0/M6df38ffde1": 2, "qqbar-two_loop_born-0/Md553a7978f": 2}, "certified_u_abs_sha256": "88c1879fe470210a5b2f8f57610458667b4ad3a1f7a2336c671956811c5377f4", "count": 15, "dashboard_counts": {"after": {"cells": {"gg-two_loop_born-0": [1920, 3313], "qqbar-two_loop_born-0": [443, 639]}, "open": 1589, "total_complete": 2893, "total_graphs": 4482}, "before": {"cells": {"gg-two_loop_born-0": [1911, 3313], "qqbar-two_loop_born-0": [437, 639]}, "open": 1604, "total_complete": 2878, "total_graphs": 4482}, "cells": {"gg-two_loop_born-0": {"complete_after": 1920, "complete_before": 1911, "new": 9, "total": 3313}, "qqbar-two_loop_born-0": {"complete_after": 443, "complete_before": 437, "new": 6, "total": 639}}, "dashboard_snapshot_complete": 2818, "pending_moves_of_previous_packages": [{"cells": {"gg-two_loop_born-0": 4}, "graphs": 4, "package": "benchmarks/frontF-wave3-mc49b-4graphs"}, {"cells": {"gg-two_loop_born-0": 12}, "graphs": 12, "package": "benchmarks/frontF-wave4-12graphs-m196db-m7eb6"}, {"cells": {"gg-two_loop_born-0": 2}, "graphs": 2, "package": "benchmarks/frontF-m1f895-d3402-d3408-2graphs"}, {"cells": {"qqbar-two_loop_born-0": 2}, "graphs": 2, "package": "benchmarks/frontJE-qqbar-md5b-d403-d417-eps0-2graphs"}, {"cells": {"gg-two_loop_born-0": 4}, "graphs": 4, "package": "benchmarks/frontF-part3-m9eb-4graphs"}, {"cells": {"gg-two_loop_born-0": 26, "qqbar-two_loop_born-0": 10}, "graphs": 36, "package": "benchmarks/symanzik-wave5-36graphs-zero-overlap"}], "public_two_loop": {"complete_after": 2893, "complete_before": 2878, "total": 4482}, "unchanged": {"n_l^1 (gg-two_loop_born-1 + qqbar-two_loop_born-1)": [530, 530]}}, "dispositions": {"D0733": "release_shared_pole_allowlist", "D1242": "release_shared_pole_allowlist", "D1270": "release_shared_pole_allowlist", "D1272": "release_shared_pole_allowlist", "D1285": "release_shared_pole_allowlist", "D1286": "release_shared_pole_allowlist", "D1829": "release_shared_pole_allowlist", "D196": "release_shared_pole_allowlist", "D331": "release_shared_pole_allowlist", "D3383": "release_shared_pole_allowlist", "D3398": "release_shared_pole_allowlist", "D359": "release_shared_pole_allowlist", "D361": "release_shared_pole_allowlist", "D374": "release_shared_pole_allowlist", "D375": "release_shared_pole_allowlist"}, "exact_zero_sha256": "aeab84a7656a950cb6ff986ba99362f61ffe434cc541e6527b4fa175322082b2", "excluded": ["D2954", "D2974", "D3218", "D3238", "D5035", "D5108", "D5182", "D5186", "D5344", "D5368", "D5465", "D5487"], "family_census": {"gg-two_loop_born-0/M18f5b86037": {"dashboard_n_l0_graphs_of_family_in_cell": 12, "open_after": 10, "public_after": 2, "public_before_this_package": 0, "this_package": 2}, "gg-two_loop_born-0/M6df38ffde1": {"dashboard_n_l0_graphs_of_family_in_cell": 12, "open_after": 10, "public_after": 2, "public_before_this_package": 0, "this_package": 2}, "gg-two_loop_born-0/Md553a7978f": {"dashboard_n_l0_graphs_of_family_in_cell": 52, "open_after": 28, "public_after": 24, "public_before_this_package": 19, "this_package": 5}, "qqbar-two_loop_born-0/M18f5b86037": {"dashboard_n_l0_graphs_of_family_in_cell": 4, "open_after": 2, "public_after": 2, "public_before_this_package": 0, "this_package": 2}, "qqbar-two_loop_born-0/M6df38ffde1": {"dashboard_n_l0_graphs_of_family_in_cell": 4, "open_after": 2, "public_after": 2, "public_before_this_package": 0, "this_package": 2}, "qqbar-two_loop_born-0/Md553a7978f": {"dashboard_n_l0_graphs_of_family_in_cell": 16, "open_after": 10, "public_after": 6, "public_before_this_package": 4, "this_package": 2}}, "graphs": [["D1270", "14818ac759a899a0c97b29349185ae3f", "gg-two_loop_born-0", "M18f5b86037"], ["D1272", "f9d8d9e50c95f0a8082ffeb1d194a5f7", "gg-two_loop_born-0", "M6df38ffde1"], ["D1285", "751cb8d8e8ecf1c4d8acab2936570247", "gg-two_loop_born-0", "M6df38ffde1"], ["D1286", "0408b79e8eaeb00c229cb9fd4d89b683", "gg-two_loop_born-0", "M18f5b86037"], ["D359", "5771e1202771064675358ac92e4209d1", "qqbar-two_loop_born-0", "M18f5b86037"], ["D361", "c98df983c23c1f3ee05f16ad63164149", "qqbar-two_loop_born-0", "M6df38ffde1"], ["D374", "79bbd5fc3658c79a622f45129e689801", "qqbar-two_loop_born-0", "M6df38ffde1"], ["D375", "0b289f35394757c23f841e2efb955bfd", "qqbar-two_loop_born-0", "M18f5b86037"], ["D0733", "ecb2fb9060a1afc1738154410d63afe0", "gg-two_loop_born-0", "Md553a7978f"], ["D1242", "9cf3a154ef00c7aefde618c6e5110fcd", "gg-two_loop_born-0", "Md553a7978f"], ["D1829", "b02608e3b20cacd768b77e96e247d5c8", "gg-two_loop_born-0", "Md553a7978f"], ["D196", "860b72da9e4a5a3b4a667418207e6ae6", "qqbar-two_loop_born-0", "Md553a7978f"], ["D331", "8a4c7f1971296e9cbf909cac3c2848a7", "qqbar-two_loop_born-0", "Md553a7978f"], ["D3383", "8c217adca388ccc6f6922770aac21b8f", "gg-two_loop_born-0", "Md553a7978f"], ["D3398", "1b9fa166e7fa974457a1f86a233fe6c5", "gg-two_loop_born-0", "Md553a7978f"]], "guard_allow": {"D0733": [[-2, "im", "benchmarks/m0d83a1568c-batchB2-5line-10graphs/results.json"], [-2, "re", "benchmarks/gg-nl0-one-loop-products-stage2/fixtures/values.json.gz"], [-2, "re", "benchmarks/m0d83a1568c-batchB2-5line-10graphs/results.json"], [-1, "im", "benchmarks/m0d83a1568c-batchB2-5line-10graphs/results.json"], [-1, "re", "benchmarks/m0d83a1568c-batchB2-5line-10graphs/results.json"]], "D1242": [[-2, "im", "benchmarks/m0d83a1568c-famheavy-5line-20graphs/results.json"], [-2, "re", "benchmarks/gg-factorized-top-current/fixtures/archived-weights.json.gz"], [-2, "re", "benchmarks/gg-factorized-top-current/fixtures/archived_mu1-weights.json.gz"], [-2, "re", "benchmarks/gg-nl0-one-loop-products-stage2/fixtures/values.json.gz"], [-2, "re", "benchmarks/gg-nl0-one-loop-products-stage3-batchA-A2/fixtures/independent-sample.json.gz"], [-2, "re", "benchmarks/gg-nl0-one-loop-products-stage3-batchA-A2/fixtures/producer-frozen/out/release/batchA-values.json.gz"], [-2, "re", "benchmarks/m0d83a1568c-famheavy-5line-20graphs/results.json"], [-1, "im", "benchmarks/m0d83a1568c-famheavy-5line-20graphs/results.json"], [-1, "re", "benchmarks/m0d83a1568c-famheavy-5line-20graphs/results.json"]], "D1270": [[-2, "re", "benchmarks/bubble-wp3-d0431-d0432-long-total/fixtures/inputs/nl0-evaluations.json.gz"], [-2, "re", "benchmarks/gg-nl0-one-loop-products-stage2/fixtures/values.json.gz"], [-2, "re", "benchmarks/gg-topside6-wp5-top6-precision-upgrade/results.json"], [-2, "re", "benchmarks/m8fe7e9b8b1-batchB3-5line-6graphs/results.json"], [-2, "re", "benchmarks/massless-host-bubble-insertions/results.json"], [-2, "re", "benchmarks/nl0-bubble-insertions-massive-hosts/fixtures/evaluations.json"], [-2, "re", "benchmarks/nl0-bubble-insertions-massive-hosts/results-pilot.json"], [-2, "re", "benchmarks/qqbar-nl0-wp6-pentagon-bubbles/producer/runs/v5/massless-host-results-c4f8872.json.gz"], [-2, "re", "benchmarks/qqbar-topside-three-gluon-six/fixtures/gg-reference-dependence.json"], [-2, "re", "benchmarks/qqbar-topside-three-gluon-six/fixtures/independent-values.json"], [-2, "re", "benchmarks/qqbar-topside-three-gluon-six/fixtures/producer-values.json"], [-2, "re", "benchmarks/qqbar-topside-three-gluon-six/results.json"]], "D1272": [[-2, "re", "benchmarks/bubble-wp3-d0431-d0432-long-total/fixtures/inputs/nl0-evaluations.json.gz"], [-2, "re", "benchmarks/gg-nl0-one-loop-products-stage2/fixtures/values.json.gz"], [-2, "re", "benchmarks/gg-topside6-wp5-top6-precision-upgrade/results.json"], [-2, "re", "benchmarks/m8fe7e9b8b1-batchB3-5line-6graphs/results.json"], [-2, "re", "benchmarks/massless-host-bubble-insertions/results.json"], [-2, "re", "benchmarks/nl0-bubble-insertions-massive-hosts/fixtures/evaluations.json"], [-2, "re", "benchmarks/nl0-bubble-insertions-massive-hosts/results-pilot.json"], [-2, "re", "benchmarks/qqbar-nl0-wp6-pentagon-bubbles/producer/runs/v5/massless-host-results-c4f8872.json.gz"], [-2, "re", "benchmarks/qqbar-topside-three-gluon-six/fixtures/gg-reference-dependence.json"], [-2, "re", "benchmarks/qqbar-topside-three-gluon-six/fixtures/independent-values.json"], [-2, "re", "benchmarks/qqbar-topside-three-gluon-six/fixtures/producer-values.json"], [-2, "re", "benchmarks/qqbar-topside-three-gluon-six/results.json"]], "D1285": [[-2, "re", "benchmarks/bubble-wp3-d0431-d0432-long-total/fixtures/inputs/nl0-evaluations.json.gz"], [-2, "re", "benchmarks/gg-nl0-one-loop-products-stage2/fixtures/values.json.gz"], [-2, "re", "benchmarks/gg-topside6-wp5-top6-precision-upgrade/results.json"], [-2, "re", "benchmarks/massless-host-bubble-insertions/results.json"], [-2, "re", "benchmarks/nl0-bubble-insertions-massive-hosts/fixtures/evaluations.json"], [-2, "re", "benchmarks/nl0-bubble-insertions-massive-hosts/results-pilot.json"], [-2, "re", "benchmarks/qqbar-nl0-wp6-pentagon-bubbles/producer/runs/v5/massless-host-results-c4f8872.json.gz"], [-2, "re", "benchmarks/qqbar-topside-three-gluon-six/fixtures/gg-reference-dependence.json"], [-2, "re", "benchmarks/qqbar-topside-three-gluon-six/fixtures/independent-values.json"], [-2, "re", "benchmarks/qqbar-topside-three-gluon-six/fixtures/producer-values.json"], [-2, "re", "benchmarks/qqbar-topside-three-gluon-six/results.json"]], "D1286": [[-2, "re", "benchmarks/bubble-wp3-d0431-d0432-long-total/fixtures/inputs/nl0-evaluations.json.gz"], [-2, "re", "benchmarks/gg-nl0-one-loop-products-stage2/fixtures/values.json.gz"], [-2, "re", "benchmarks/gg-topside6-wp5-top6-precision-upgrade/results.json"], [-2, "re", "benchmarks/massless-host-bubble-insertions/results.json"], [-2, "re", "benchmarks/nl0-bubble-insertions-massive-hosts/fixtures/evaluations.json"], [-2, "re", "benchmarks/nl0-bubble-insertions-massive-hosts/results-pilot.json"], [-2, "re", "benchmarks/qqbar-nl0-wp6-pentagon-bubbles/producer/runs/v5/massless-host-results-c4f8872.json.gz"], [-2, "re", "benchmarks/qqbar-topside-three-gluon-six/fixtures/gg-reference-dependence.json"], [-2, "re", "benchmarks/qqbar-topside-three-gluon-six/fixtures/independent-values.json"], [-2, "re", "benchmarks/qqbar-topside-three-gluon-six/fixtures/producer-values.json"], [-2, "re", "benchmarks/qqbar-topside-three-gluon-six/results.json"]], "D1829": [[-1, "im", "benchmarks/m0d83a1568c-batchB-5line-9graphs/results.json"], [-1, "re", "benchmarks/m0d83a1568c-batchB-5line-9graphs/results.json"]], "D196": [[-2, "im", "benchmarks/m0d83a1568c-batchB-5line-9graphs/results.json"], [-2, "re", "benchmarks/m0d83a1568c-batchB-5line-9graphs/results.json"], [-2, "re", "benchmarks/m292c53ee32-b46-batchA-bank/fixtures/graphs/qqbar-two_loop_born-0/9f56aad182bf5eb5bcb61bf8faa90f10.json.gz"], [-2, "re", "benchmarks/m292c53ee32-b46-batchA-bank/records/producer-record.json.gz"], [-2, "re", "benchmarks/m292c53ee32-b46-batchA-bank/review/reviewer-values.json.gz"], [-1, "im", "benchmarks/m0d83a1568c-batchB-5line-9graphs/results.json"], [-1, "re", "benchmarks/m0d83a1568c-batchB-5line-9graphs/results.json"]], "D331": [[-2, "im", "benchmarks/m0d83a1568c-famheavy-5line-20graphs/results.json"], [-2, "re", "benchmarks/m0d83a1568c-famheavy-5line-20graphs/results.json"], [-2, "re", "benchmarks/qqbar-light-gluon-polarization14/results.json"], [-1, "im", "benchmarks/m0d83a1568c-famheavy-5line-20graphs/results.json"], [-1, "re", "benchmarks/m0d83a1568c-famheavy-5line-20graphs/results.json"]], "D3383": [[-2, "im", "benchmarks/m0d83a1568c-famheavy-5line-20graphs/results.json"], [-2, "re", "benchmarks/m0d83a1568c-famheavy-5line-20graphs/results.json"], [-1, "im", "benchmarks/m0d83a1568c-famheavy-5line-20graphs/results.json"], [-1, "re", "benchmarks/m0d83a1568c-famheavy-5line-20graphs/results.json"]], "D3398": [[-2, "im", "benchmarks/m0d83a1568c-famheavy-5line-20graphs/results.json"], [-2, "re", "benchmarks/m0d83a1568c-famheavy-5line-20graphs/results.json"], [-1, "im", "benchmarks/m0d83a1568c-famheavy-5line-20graphs/results.json"], [-1, "re", "benchmarks/m0d83a1568c-famheavy-5line-20graphs/results.json"]], "D359": [[-2, "re", "benchmarks/bubble-insertions-massive-boxes-stage1/fixtures/producer-R-public.json"], [-2, "re", "benchmarks/bubble-insertions-massive-boxes-stage1/results.json"], [-2, "re", "benchmarks/bubble-wp3-d0431-d0432-long-total/fixtures/inputs/nl0-evaluations.json.gz"], [-2, "re", "benchmarks/bubble-wp3-d0431-d0432-long-total/fixtures/inputs/released-stage1-results.json.gz"], [-2, "re", "benchmarks/gg-topside6-wp5-top6-precision-upgrade/results.json"], [-2, "re", "benchmarks/m8fe7e9b8b1-batchB1-5line-6graphs/results.json"], [-2, "re", "benchmarks/massless-host-bubble-insertions/results.json"], [-2, "re", "benchmarks/nl0-bubble-insertions-massive-hosts/fixtures/evaluations.json"], [-2, "re", "benchmarks/nl0-bubble-insertions-massive-hosts/results.json"], [-2, "re", "benchmarks/qqbar-nl0-one-loop-products38/fixtures/producer-table.json.gz"], [-2, "re", "benchmarks/qqbar-nl0-one-loop-products38/fixtures/values.json.gz"], [-2, "re", "benchmarks/qqbar-nl0-wp6-pentagon-bubbles/producer/runs/v5/massless-host-results-c4f8872.json.gz"], [-2, "re", "benchmarks/qqbar-topside-three-gluon-six/fixtures/independent-values.json"], [-2, "re", "benchmarks/qqbar-topside-three-gluon-six/fixtures/producer-values.json"], [-2, "re", "benchmarks/qqbar-topside-three-gluon-six/results.json"]], "D361": [[-2, "re", "benchmarks/bubble-insertions-massive-boxes-stage1/fixtures/producer-R-public.json"], [-2, "re", "benchmarks/bubble-insertions-massive-boxes-stage1/results.json"], [-2, "re", "benchmarks/bubble-wp3-d0431-d0432-long-total/fixtures/inputs/nl0-evaluations.json.gz"], [-2, "re", "benchmarks/bubble-wp3-d0431-d0432-long-total/fixtures/inputs/released-stage1-results.json.gz"], [-2, "re", "benchmarks/gg-topside6-wp5-top6-precision-upgrade/results.json"], [-2, "re", "benchmarks/m8fe7e9b8b1-batchB1-5line-6graphs/results.json"], [-2, "re", "benchmarks/massless-host-bubble-insertions/results.json"], [-2, "re", "benchmarks/nl0-bubble-insertions-massive-hosts/fixtures/evaluations.json"], [-2, "re", "benchmarks/nl0-bubble-insertions-massive-hosts/results.json"], [-2, "re", "benchmarks/qqbar-nl0-one-loop-products38/fixtures/producer-table.json.gz"], [-2, "re", "benchmarks/qqbar-nl0-one-loop-products38/fixtures/values.json.gz"], [-2, "re", "benchmarks/qqbar-nl0-wp6-pentagon-bubbles/producer/runs/v5/massless-host-results-c4f8872.json.gz"], [-2, "re", "benchmarks/qqbar-topside-three-gluon-six/fixtures/independent-values.json"], [-2, "re", "benchmarks/qqbar-topside-three-gluon-six/fixtures/producer-values.json"], [-2, "re", "benchmarks/qqbar-topside-three-gluon-six/results.json"]], "D374": [[-2, "re", "benchmarks/bubble-insertions-massive-boxes-stage1/fixtures/producer-R-public.json"], [-2, "re", "benchmarks/bubble-insertions-massive-boxes-stage1/results.json"], [-2, "re", "benchmarks/bubble-wp3-d0431-d0432-long-total/fixtures/inputs/nl0-evaluations.json.gz"], [-2, "re", "benchmarks/bubble-wp3-d0431-d0432-long-total/fixtures/inputs/released-stage1-results.json.gz"], [-2, "re", "benchmarks/gg-topside6-wp5-top6-precision-upgrade/results.json"], [-2, "re", "benchmarks/m8fe7e9b8b1-crossed-5line-famheavy-5graphs/README.md"], [-2, "re", "benchmarks/m8fe7e9b8b1-crossed-5line-famheavy-5graphs/results.json"], [-2, "re", "benchmarks/massless-host-bubble-insertions/results.json"], [-2, "re", "benchmarks/nl0-bubble-insertions-massive-hosts/fixtures/evaluations.json"], [-2, "re", "benchmarks/nl0-bubble-insertions-massive-hosts/results.json"], [-2, "re", "benchmarks/qqbar-nl0-one-loop-products38/fixtures/producer-table.json.gz"], [-2, "re", "benchmarks/qqbar-nl0-one-loop-products38/fixtures/values.json.gz"], [-2, "re", "benchmarks/qqbar-nl0-wp6-pentagon-bubbles/producer/runs/v5/massless-host-results-c4f8872.json.gz"], [-2, "re", "benchmarks/qqbar-topside-three-gluon-six/fixtures/independent-values.json"], [-2, "re", "benchmarks/qqbar-topside-three-gluon-six/fixtures/producer-values.json"], [-2, "re", "benchmarks/qqbar-topside-three-gluon-six/results.json"]], "D375": [[-2, "re", "benchmarks/bubble-insertions-massive-boxes-stage1/fixtures/producer-R-public.json"], [-2, "re", "benchmarks/bubble-insertions-massive-boxes-stage1/results.json"], [-2, "re", "benchmarks/bubble-wp3-d0431-d0432-long-total/fixtures/inputs/nl0-evaluations.json.gz"], [-2, "re", "benchmarks/bubble-wp3-d0431-d0432-long-total/fixtures/inputs/released-stage1-results.json.gz"], [-2, "re", "benchmarks/gg-topside6-wp5-top6-precision-upgrade/results.json"], [-2, "re", "benchmarks/m8fe7e9b8b1-crossed-5line-famheavy-5graphs/README.md"], [-2, "re", "benchmarks/m8fe7e9b8b1-crossed-5line-famheavy-5graphs/results.json"], [-2, "re", "benchmarks/massless-host-bubble-insertions/results.json"], [-2, "re", "benchmarks/nl0-bubble-insertions-massive-hosts/fixtures/evaluations.json"], [-2, "re", "benchmarks/nl0-bubble-insertions-massive-hosts/results.json"], [-2, "re", "benchmarks/qqbar-nl0-one-loop-products38/fixtures/producer-table.json.gz"], [-2, "re", "benchmarks/qqbar-nl0-one-loop-products38/fixtures/values.json.gz"], [-2, "re", "benchmarks/qqbar-nl0-wp6-pentagon-bubbles/producer/runs/v5/massless-host-results-c4f8872.json.gz"], [-2, "re", "benchmarks/qqbar-topside-three-gluon-six/fixtures/independent-values.json"], [-2, "re", "benchmarks/qqbar-topside-three-gluon-six/fixtures/producer-values.json"], [-2, "re", "benchmarks/qqbar-topside-three-gluon-six/results.json"]]}, "has_additions": false, "inputs_sha256": {"certification_milestone": "413ecea8e0d2f4bef826e5e3070f836c37c2e43f69c6eeceb799c993cb65975a", "certification_release_manifest": "a60642e56a3150d1cb980ab751f1e4a84442f224494d338d2f7cf986f9870fa5", "producer_results_overlap_hold": "2c38ecdc76db70300d566ed3ec91978766bc6dd84dafb29beb6a1e2a6326bd43", "producer_results_pole_matches": "b5f8bfb3bfae49b820c8204a0c3b1eab1c37635e0500a4c2a6681f34baa96349"}, "integral_charts": ["FamId", "FamId", "FamHeavy", "FamHeavy", "FamId", "FamId", "FamHeavy", "FamHeavy", "FamHeavy", "FamHeavy", "FamHeavy", "FamHeavy", "FamHeavy", "FamHeavy", "FamHeavy"], "intra_pairs": [["D1270", "D1272", [-2, -1], "intra_batch_shared_pole_verified_distinct"], ["D1285", "D1286", [-2, -1], "intra_batch_shared_pole_verified_distinct"], ["D359", "D361", [-2, -1], "intra_batch_shared_pole_verified_distinct"], ["D374", "D375", [-2, -1], "intra_batch_shared_pole_verified_distinct"]], "leading_order": {"D0733": -2, "D1242": -2, "D1270": -2, "D1272": -2, "D1285": -2, "D1286": -2, "D1829": -1, "D196": -2, "D331": -2, "D3383": -2, "D3398": -2, "D359": -2, "D361": -2, "D374": -2, "D375": -2}, "m_t_den": "17592186044416", "m_t_num": "3048725841497293", "name": "symanzik-wave5-15graphs-shared-pole-incl-d196-d331", "orders": [-8, 1], "partitions": {"release_shared_pole_allowlist": ["D1270", "D1272", "D1285", "D1286", "D359", "D361", "D374", "D375", "D0733", "D1242", "D1829", "D196", "D331", "D3383", "D3398"], "release_zero_overlap": [], "withhold": []}, "producer_model": "GPT 6.3 Astra", "readme_must_contain": ["GPT 6.3 Astra", "Claude Opus 5.5", "15/15 release_shared_pole_allowlist, 0 withhold", "Allow-list (binding)", "2,878 -> 2,893 / 4,482 (64.5%)", "1,604 -> 1,589", "1,911 -> 1,920 / 3,313", "437 -> 443 / 639"], "reviewer_models": ["Claude Opus 5.5"], "scan_revision": "a547f750490d63b2e21df82af1408b047878b777", "standing_label_count": 9, "standing_labels": ["Bare, gauge-dependent single-graph Born interference at archived500 only (4 charts exp|raw x mu=mt|mu2=1, eps^-8..+1). No channel totals or counterterms.", "One numerator exporter. Stored RustRed fresh primes 900 and 901 re-verified twice (Python big-int re-evaluation of ff.json and the pinned hkc_v2 probe), 742,764 residues, 0 mismatches; they share the reduction checkpoint. No independent IBP reduction.", "Single RustFlow engine family. Fits A and B do not provide independent solver validation. Master reuse relies on exact Symanzik (U,F) identities (2170 bank masters, 226 keys incl. 61 new Wave-5 keys, 0 failures); 11 one-loop-product keys match closed forms.", "Keep three-significant-digit outward u_abs and zero flags in all four charts, eps^-8 through +1, from u_abs_outward_3sig_eps_m8_p1 in this manifest. Master reads are restricted to -4 through +3. Digits beyond u_abs are informational.", "Keep distinct stable IDs for the 17 intra-batch closed-top-loop orientation-mirror pairs (identical values) and disclose every intra-batch shared-pole pair listed in intra_batch_pairs. Only the listed pole partners (eps^-2, eps^-1) are allowed, never eps^0 or eps^+1.", "Shared-pole graphs: every eps^-1/eps^-2 partner is a different graph (distinct stable ID, structural discriminator, and our finite parts appear nowhere at fc30cbbc). Shared poles are expected from common sub-divergence / IR structure.", "D196 and D331 (Md553a7978f, qqbar leading-Nc^2): Md553a7978f <=6-line qqbar leading-Nc^2 graph: with D355, D371 (released) and D184, D333 (Wave 4 released) this closes 6/6 Md553a7978f <=6-line and moves qqbar leading-Nc^2 from 194 to 196 / 214 (91.6%) once the release publishes it.", "Empirical uncertainties. Values (re, im) are the GPT 6.3 Astra producer values pinned in input_sha256; the independent 210-digit re-contraction agrees to >= 184.6 digits of scale and the pinned hkc_v2 rerun reproduces them bit for bit.", "Excluded here and certified elsewhere: the 12 Front F graphs M196db5ca9a (8) + M7eb61ca3e7 (4) were certified separately and are published in benchmarks/frontF-wave4-12graphs-m196db-m7eb6; they are not part of this release."], "transport_tol": "1e-100", "values_sha256": {"0408b79e8eaeb00c229cb9fd4d89b683": {"gg-two_loop_born-0": "08d21c5db2a6becaa827334d5fa91772437aa36bf194720669f6cfcaca775878"}, "0b289f35394757c23f841e2efb955bfd": {"qqbar-two_loop_born-0": "b35aba877eefbdee4a1bc5d1112ab7fe437126fb4b0bdf51a4cde50a4a559ac6"}, "14818ac759a899a0c97b29349185ae3f": {"gg-two_loop_born-0": "ec8decb0c52e26e41e70db85f24991ed199b425afec8d18604429e1c5f55e305"}, "1b9fa166e7fa974457a1f86a233fe6c5": {"gg-two_loop_born-0": "3ae71c76dbffc4dc8fb88e10b985709ccf4548d8ee27c2f57c7528cee5aee731"}, "5771e1202771064675358ac92e4209d1": {"qqbar-two_loop_born-0": "ab35da0062def199a7ea53701dc3906f65afbd5212506cce9bd76a254f426588"}, "751cb8d8e8ecf1c4d8acab2936570247": {"gg-two_loop_born-0": "575af4bd0b93f4c53037b5569fba0387b69920b3b73d77d44cbdb9ee6c01714e"}, "79bbd5fc3658c79a622f45129e689801": {"qqbar-two_loop_born-0": "2eb215ec3f9e1817836c0c47ab26746683a4e375bff5d05a36a2dad6b1b77076"}, "860b72da9e4a5a3b4a667418207e6ae6": {"qqbar-two_loop_born-0": "4535ac34e37a3fd452cb9d676d2ecaeb2e855264eb418e2a16c6b70ac5306858"}, "8a4c7f1971296e9cbf909cac3c2848a7": {"qqbar-two_loop_born-0": "c42d0b3c82d33aa7d77c4ca23634e062c05331f69ebf8434bcb7e18f34004362"}, "8c217adca388ccc6f6922770aac21b8f": {"gg-two_loop_born-0": "2775de60d1c5cce5bda8c819d369e3e9aa3060ecc23f3c9678864a368386574b"}, "9cf3a154ef00c7aefde618c6e5110fcd": {"gg-two_loop_born-0": "471abb60b87adadfe6003c696f7f4071b3d6b1ce7270c32478f91af4ab97892f"}, "b02608e3b20cacd768b77e96e247d5c8": {"gg-two_loop_born-0": "a7730e17ee3926ea3fbc6deb0345434ce26d46f66510e90ef480ede29b99b7b5"}, "c98df983c23c1f3ee05f16ad63164149": {"qqbar-two_loop_born-0": "663c0c1f3d0da1ad720f2ef52ad847b99856dfe3be04f8f8227a0e2667b84c8f"}, "ecb2fb9060a1afc1738154410d63afe0": {"gg-two_loop_born-0": "423ee856c0a5f4cba838ace451356780404948fc21f7217d244d53c2e1dc6948"}, "f9d8d9e50c95f0a8082ffeb1d194a5f7": {"gg-two_loop_born-0": "d85229963070ab8c312f1d41944ee81ca8c910b0a4b811097ef61b6f54cfd381"}}, "verdict": "15/15 release_shared_pole_allowlist, 0 withhold", "within_u_pairs": [["D1270", "D1272", ["-1 im", "-1 re", "-2 re"]], ["D1285", "D1286", ["-1 im", "-1 re", "-2 re"]], ["D331", "D3398", ["-1 im"]], ["D359", "D361", ["-1 im", "-1 re", "-2 re"]], ["D374", "D375", ["-1 im", "-1 re", "-2 re"]]]}""")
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
