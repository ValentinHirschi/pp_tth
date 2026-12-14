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
SPEC = json.loads(r"""{"allow_sha256": "44136fa355b3678a1146ad16f7e8649e94fb4fc21fe77e8310c060f61caaff8a", "cells_all": ["gg-two_loop_born-0", "gg-two_loop_born-1", "qqbar-two_loop_born-0", "qqbar-two_loop_born-1"], "census": {"gg-two_loop_born-0/M57ae364f57": 48, "gg-two_loop_born-0/Md553a7978f": 4, "gg-two_loop_born-0/Mdb2f06aa16": 6, "gg-two_loop_born-0/Meac331a29c": 12}, "conflicted_keys": ["0471bb1a7350d40b", "04b3ade447bbba09", "055ade857cc195c7", "202e4fd8a43ec85c", "2df82554be5fcc21", "5070fe2f7db844a8", "565bffb6683966ed", "65f10bd1daac9f76", "b20c35d5d6254d38", "b39a7d0267d10b27", "cce6c34f11fa19ec", "fe97065a7f9a0cab"], "count": 70, "dashboard_counts": {"after": {"cells": {"gg-two_loop_born-0": [1743, 3313], "qqbar-two_loop_born-0": [398, 639]}, "total_complete": 2671, "total_graphs": 4482}, "before": {"cells": {"gg-two_loop_born-0": [1673, 3313], "qqbar-two_loop_born-0": [398, 639]}, "total_complete": 2601, "total_graphs": 4482}, "cells": {"gg-two_loop_born-0": {"complete_after": 1743, "complete_before": 1673, "new": 70, "total": 3313}}, "dashboard_snapshot_complete": 2586, "pending_moves_of_previous_packages": [{"cells": {"gg-two_loop_born-0": 15}, "graphs": 15, "package": "benchmarks/frontC-wave1-15graphs-m5a08-m477"}], "public_two_loop": {"complete_after": 2671, "complete_before": 2601, "total": 4482}}, "extra_by_graph": {"D1374": ["624fa74ac9c54ba9", "d41ee8c6388ff21a"], "D1378": ["624fa74ac9c54ba9", "d41ee8c6388ff21a"], "D1381": ["589463500de6f73b", "aeee06d7c27ec935"], "D1383": ["589463500de6f73b", "aeee06d7c27ec935"], "D1470": [], "D1492": ["e2ab7235b69ad90b"], "D1553": [], "D1575": ["760650b4b8e33bef"], "D2906": ["589463500de6f73b", "aeee06d7c27ec935"], "D2924": [], "D2933": ["589463500de6f73b", "aeee06d7c27ec935"], "D2942": ["624fa74ac9c54ba9", "d41ee8c6388ff21a"], "D2968": ["624fa74ac9c54ba9", "d41ee8c6388ff21a"], "D2991": ["589463500de6f73b", "aeee06d7c27ec935"], "D3000": ["589463500de6f73b", "aeee06d7c27ec935"], "D3030": [], "D3039": [], "D3168": [], "D3170": ["624fa74ac9c54ba9", "d41ee8c6388ff21a"], "D3197": ["624fa74ac9c54ba9", "d41ee8c6388ff21a"], "D3206": ["589463500de6f73b", "aeee06d7c27ec935"], "D3209": ["589463500de6f73b", "aeee06d7c27ec935"], "D3212": ["589463500de6f73b", "aeee06d7c27ec935"], "D3215": ["589463500de6f73b", "aeee06d7c27ec935"], "D3232": ["589463500de6f73b", "aeee06d7c27ec935"], "D3235": ["589463500de6f73b", "aeee06d7c27ec935"], "D3255": ["624fa74ac9c54ba9", "d41ee8c6388ff21a"], "D3264": ["624fa74ac9c54ba9", "d41ee8c6388ff21a"], "D3303": [], "D3678": [], "D3695": [], "D5003": ["624fa74ac9c54ba9", "d41ee8c6388ff21a"], "D5010": ["589463500de6f73b", "aeee06d7c27ec935"], "D5011": [], "D5018": ["589463500de6f73b", "aeee06d7c27ec935"], "D5019": [], "D5022": ["624fa74ac9c54ba9", "d41ee8c6388ff21a"], "D5027": ["624fa74ac9c54ba9", "d41ee8c6388ff21a"], "D5100": ["589463500de6f73b", "aeee06d7c27ec935"], "D5174": ["589463500de6f73b", "aeee06d7c27ec935"], "D5178": ["624fa74ac9c54ba9", "d41ee8c6388ff21a"], "D5264": ["624fa74ac9c54ba9", "d41ee8c6388ff21a"], "D5286": ["589463500de6f73b", "aeee06d7c27ec935"], "D5300": ["624fa74ac9c54ba9", "d41ee8c6388ff21a"], "D5310": ["589463500de6f73b", "aeee06d7c27ec935"], "D5319": ["589463500de6f73b", "aeee06d7c27ec935"], "D5322": ["589463500de6f73b", "aeee06d7c27ec935"], "D5341": ["589463500de6f73b", "aeee06d7c27ec935"], "D5365": ["589463500de6f73b", "aeee06d7c27ec935"], "D5394": [], "D5395": ["760650b4b8e33bef"], "D5415": ["589463500de6f73b", "aeee06d7c27ec935"], "D5429": ["589463500de6f73b", "aeee06d7c27ec935"], "D5433": [], "D5440": ["624fa74ac9c54ba9", "d41ee8c6388ff21a"], "D5441": ["624fa74ac9c54ba9", "d41ee8c6388ff21a"], "D5460": ["e2ab7235b69ad90b"], "D5462": ["624fa74ac9c54ba9", "d41ee8c6388ff21a"], "D5483": [], "D5484": ["624fa74ac9c54ba9", "d41ee8c6388ff21a"], "D5515": [], "D5534": ["624fa74ac9c54ba9", "d41ee8c6388ff21a"], "D5547": ["624fa74ac9c54ba9", "d41ee8c6388ff21a"], "D5552": [], "D5562": [], "D5603": ["1f36cf9559f02351", "760650b4b8e33bef"], "D5605": [], "D5630": ["573e6e1f43dc55fb", "e2ab7235b69ad90b"], "D5634": ["e2ab7235b69ad90b"], "D5666": []}, "extra_keys": ["1f36cf9559f02351", "573e6e1f43dc55fb", "589463500de6f73b", "624fa74ac9c54ba9", "760650b4b8e33bef", "aeee06d7c27ec935", "d41ee8c6388ff21a", "e2ab7235b69ad90b"], "extra_rule": "For the eight extra keys use max(alias,1.12e-16*(1+abs(Re A)+abs(Im A))) before the factor of ten and propagate through the full chart convolution.", "graphs": [["D1374", "96f49c2dc1dbd4b77a1687c712e264fc", "gg-two_loop_born-0", "M57ae364f57"], ["D1378", "8d1807f20feb2c1b94f0b8b3942c2fac", "gg-two_loop_born-0", "M57ae364f57"], ["D1381", "b8d8d7a98d3a14d52ff5a87371036532", "gg-two_loop_born-0", "M57ae364f57"], ["D1383", "9aea64fc11559c27911fa7946bab2ac0", "gg-two_loop_born-0", "M57ae364f57"], ["D1470", "e0eb01f79105945779241a5162552ac4", "gg-two_loop_born-0", "Md553a7978f"], ["D1492", "ae434e0fbf94b9dbba5fe5d01817cab0", "gg-two_loop_born-0", "Md553a7978f"], ["D1553", "d8ee0540510c5437a3d059552ec15dc4", "gg-two_loop_born-0", "Md553a7978f"], ["D1575", "5b33aa09ffc77d3be50c24d3e483fdb0", "gg-two_loop_born-0", "Md553a7978f"], ["D2906", "d730b4fec77083dcead09ff2f71e3515", "gg-two_loop_born-0", "M57ae364f57"], ["D2924", "df5fe77702e7cda48dffe0c3c961c539", "gg-two_loop_born-0", "M57ae364f57"], ["D2933", "3d1b2a8c67228ece48e51779cbfab99f", "gg-two_loop_born-0", "M57ae364f57"], ["D2942", "f1d852dbc54a6f8b58c1227fd9ba4a8a", "gg-two_loop_born-0", "Meac331a29c"], ["D2968", "485a8e96484f5fb3a0d78fd886bb1466", "gg-two_loop_born-0", "Meac331a29c"], ["D2991", "3ab7cc9096b52352cf6fbc1fe376a8bb", "gg-two_loop_born-0", "M57ae364f57"], ["D3000", "2a65894f4549270863d2ed9c1d2a4eb9", "gg-two_loop_born-0", "M57ae364f57"], ["D3030", "1706bf2ebc5b39e0b9f38f8a534efbc9", "gg-two_loop_born-0", "M57ae364f57"], ["D3039", "d4e43d2f41e3bee65d4fcc6040cb834b", "gg-two_loop_born-0", "M57ae364f57"], ["D3168", "73d672ebef46f8a4503d9df8d76293e5", "gg-two_loop_born-0", "M57ae364f57"], ["D3170", "c5da97c0b324699e863a5e7036a807ff", "gg-two_loop_born-0", "M57ae364f57"], ["D3197", "98d3849102209e288391fe023a4068d1", "gg-two_loop_born-0", "M57ae364f57"], ["D3206", "f03fec1c8500c3195e3397a62436b8b8", "gg-two_loop_born-0", "Meac331a29c"], ["D3209", "cd4da67fce396997e7c9bb51f711fc3e", "gg-two_loop_born-0", "M57ae364f57"], ["D3212", "e6b37d5ccd8bf8114ab0012745e85ad4", "gg-two_loop_born-0", "M57ae364f57"], ["D3215", "41de4a9554eee6713edc44b38dc9507c", "gg-two_loop_born-0", "M57ae364f57"], ["D3232", "974a75180910dc31cec90e4242b128bc", "gg-two_loop_born-0", "Meac331a29c"], ["D3235", "8f098373155f00ef9a7dd4578785cfe6", "gg-two_loop_born-0", "M57ae364f57"], ["D3255", "4430fc377cae59ccbb6790df7690f305", "gg-two_loop_born-0", "M57ae364f57"], ["D3264", "eda4d20f3fac11bac8cc62a291df56ab", "gg-two_loop_born-0", "M57ae364f57"], ["D3303", "48ea7b98a28137a0ed978f368ec24a5d", "gg-two_loop_born-0", "M57ae364f57"], ["D3678", "a22e83eb9bd5dc6ea8ce95b6e6a2d50f", "gg-two_loop_born-0", "Mdb2f06aa16"], ["D3695", "12c0d1d208987062df0b3d1afa7d0867", "gg-two_loop_born-0", "Mdb2f06aa16"], ["D5003", "c7b5d4cf96b9d3e6db7d8fff0e7fdd7d", "gg-two_loop_born-0", "Meac331a29c"], ["D5010", "f87330c192a0157a69c8c6086f9768ed", "gg-two_loop_born-0", "Meac331a29c"], ["D5011", "00382759f23c3ab5e9da74093679a8c6", "gg-two_loop_born-0", "M57ae364f57"], ["D5018", "9041c86624d580c8fd7344b09cf66973", "gg-two_loop_born-0", "M57ae364f57"], ["D5019", "9232ba1d9a2224d5af2b498949da9d9e", "gg-two_loop_born-0", "M57ae364f57"], ["D5022", "19f7ebb49ea8b4d83591e7d1c88a68d3", "gg-two_loop_born-0", "M57ae364f57"], ["D5027", "807572eae50077ee484f0756b6f7defd", "gg-two_loop_born-0", "M57ae364f57"], ["D5100", "85cb635b0af2533872233cb0e75b00cf", "gg-two_loop_born-0", "M57ae364f57"], ["D5174", "6ad0dbb3ed6bb5a26244bde2304daf01", "gg-two_loop_born-0", "Meac331a29c"], ["D5178", "b7455072fecff75e17f79f9aa1980c75", "gg-two_loop_born-0", "Meac331a29c"], ["D5264", "c5e4860c3a04e9ca579325025ec2e74d", "gg-two_loop_born-0", "M57ae364f57"], ["D5286", "2712b0bfd1663c2275d4278861c7e44d", "gg-two_loop_born-0", "M57ae364f57"], ["D5300", "f6d822f77a63b2d09354c42cf82fe9b7", "gg-two_loop_born-0", "M57ae364f57"], ["D5310", "8900ae810e7a85708ec8a6d121024f1f", "gg-two_loop_born-0", "M57ae364f57"], ["D5319", "bef6f88e81690fbada9d47730f6e9d11", "gg-two_loop_born-0", "Meac331a29c"], ["D5322", "02fb0022e561b42caf2abe23ec638c5b", "gg-two_loop_born-0", "M57ae364f57"], ["D5341", "eb9ba14951cb507c8a25decbb98d84ef", "gg-two_loop_born-0", "M57ae364f57"], ["D5365", "4aff260c404485a29aadacede7700625", "gg-two_loop_born-0", "Meac331a29c"], ["D5394", "9c0031d1e2cc600bf82564d102eaf914", "gg-two_loop_born-0", "Mdb2f06aa16"], ["D5395", "b4b0876d7a4f5bdb75c18cd46ecbd1fc", "gg-two_loop_born-0", "Mdb2f06aa16"], ["D5415", "d344fb2ba8e1a4e2c34a5e384911f151", "gg-two_loop_born-0", "M57ae364f57"], ["D5429", "10a226ee68e5fdc82587782146e60bb3", "gg-two_loop_born-0", "M57ae364f57"], ["D5433", "e4e347c4473a0a5b4ff99ad1d8421a78", "gg-two_loop_born-0", "M57ae364f57"], ["D5440", "00fff443e111995662ecc2471328e639", "gg-two_loop_born-0", "Meac331a29c"], ["D5441", "72785cd653d1a764787487635ab3acbb", "gg-two_loop_born-0", "M57ae364f57"], ["D5460", "c78d5e88305c0b87ce2db6ddaa6db43c", "gg-two_loop_born-0", "M57ae364f57"], ["D5462", "0c7a12a2e367aeaa169dad4a69c52f65", "gg-two_loop_born-0", "M57ae364f57"], ["D5483", "dacbc9dfc8722adbb62356ee6649021c", "gg-two_loop_born-0", "M57ae364f57"], ["D5484", "6246618cdea4ddca749716df612cddbd", "gg-two_loop_born-0", "Meac331a29c"], ["D5515", "ce24b6cb524d394311be1e2948e7663c", "gg-two_loop_born-0", "Mdb2f06aa16"], ["D5534", "7c836e5378d28b7e117d287c2ff0c325", "gg-two_loop_born-0", "M57ae364f57"], ["D5547", "c2b964e3b017030836c9b2d130c9662b", "gg-two_loop_born-0", "M57ae364f57"], ["D5552", "a1f0993bcfd89f5333a19eb88ac9405c", "gg-two_loop_born-0", "M57ae364f57"], ["D5562", "0ad811b05e5747bc38504bfce023aab3", "gg-two_loop_born-0", "M57ae364f57"], ["D5603", "477a5fa3b8defb3bca93dafadfd46fc4", "gg-two_loop_born-0", "M57ae364f57"], ["D5605", "22b31efb5d65678cc1784405ee8a0433", "gg-two_loop_born-0", "M57ae364f57"], ["D5630", "98d434fff0a4123b4ae5bc0421eff194", "gg-two_loop_born-0", "M57ae364f57"], ["D5634", "386811959cd830613f7a226d6d97e752", "gg-two_loop_born-0", "Mdb2f06aa16"], ["D5666", "a1daf2e704c2c2b239ce49a96536d525", "gg-two_loop_born-0", "M57ae364f57"]], "guard_allow_files": {}, "identical_pairs": [["D1374", "D1378"], ["D1381", "D1383"], ["D2906", "D2933"], ["D2942", "D2968"], ["D2991", "D3000"], ["D3170", "D3197"], ["D3206", "D3232"], ["D3209", "D3212"], ["D3215", "D3235"], ["D3255", "D3264"], ["D5003", "D5178"], ["D5010", "D5174"], ["D5018", "D5100"], ["D5022", "D5027"], ["D5264", "D5300"], ["D5286", "D5310"], ["D5319", "D5365"], ["D5322", "D5341"], ["D5415", "D5429"], ["D5440", "D5484"], ["D5441", "D5462"], ["D5534", "D5547"]], "kind": "zero-overlap", "leading_order": {"D1374": -1, "D1378": -1, "D1381": -1, "D1383": -1, "D1470": -2, "D1492": -2, "D1553": -2, "D1575": -2, "D2906": -1, "D2924": -2, "D2933": -1, "D2942": -2, "D2968": -2, "D2991": -1, "D3000": -1, "D3030": -2, "D3039": -2, "D3168": -2, "D3170": -1, "D3197": -1, "D3206": -2, "D3209": -2, "D3212": -2, "D3215": -2, "D3232": -2, "D3235": -2, "D3255": -1, "D3264": -1, "D3303": -2, "D3678": -2, "D3695": -2, "D5003": -2, "D5010": -2, "D5011": -2, "D5018": -2, "D5019": -2, "D5022": -2, "D5027": -2, "D5100": -2, "D5174": -2, "D5178": -2, "D5264": -2, "D5286": -2, "D5300": -2, "D5310": -2, "D5319": -2, "D5322": -2, "D5341": -2, "D5365": -2, "D5394": -2, "D5395": -2, "D5415": -2, "D5429": -2, "D5433": -2, "D5440": -2, "D5441": -2, "D5460": -2, "D5462": -2, "D5483": -2, "D5484": -2, "D5515": -2, "D5534": -2, "D5547": -2, "D5552": -2, "D5562": -2, "D5603": -2, "D5605": -2, "D5630": -2, "D5634": -2, "D5666": -2}, "m_t_den": "17592186044416", "m_t_num": "3048725841497293", "name": "symanzik-reuse-wave1-70graphs-zero-overlap", "readme_must_contain": ["868,040", "1,432", "12-key disagreement label", "8-key extra rounding floor", "Identical-orientation pairs", "GPT 6.3 Astra", "Claude Opus 5.5"], "shared_pairs": [["D3206", "D3215", ["-2 re"]], ["D3206", "D3235", ["-2 re"]], ["D3215", "D3232", ["-2 re"]], ["D3232", "D3235", ["-2 re"]], ["D5003", "D5264", ["-2 re"]], ["D5003", "D5300", ["-2 re"]], ["D5010", "D5286", ["-2 re"]], ["D5010", "D5310", ["-2 re"]], ["D5011", "D5433", ["-2 re"]], ["D5174", "D5286", ["-2 re"]], ["D5174", "D5310", ["-2 re"]], ["D5178", "D5264", ["-2 re"]], ["D5178", "D5300", ["-2 re"]], ["D5319", "D5415", ["-2 re"]], ["D5319", "D5429", ["-2 re"]], ["D5365", "D5415", ["-2 re"]], ["D5365", "D5429", ["-2 re"]], ["D5440", "D5534", ["-2 re"]], ["D5440", "D5547", ["-2 re"]], ["D5483", "D5552", ["-2 re"]], ["D5484", "D5534", ["-2 re"]], ["D5484", "D5547", ["-2 re"]], ["D5562", "D5605", ["-2 re"]], ["D5562", "D5666", ["-2 re"]], ["D5605", "D5666", ["-2 re"]]], "shared_with_withheld": [{"orders": ["-2 re"], "released": "D5011", "statement": "the released graph's own value is printed; no value, u_abs or stable ID of the withheld graph is printed", "withheld_display_name": "D5362"}, {"orders": ["-2 re"], "released": "D5019", "statement": "the released graph's own value is printed; no value, u_abs or stable ID of the withheld graph is printed", "withheld_display_name": "D5342"}, {"orders": ["-2 re"], "released": "D5433", "statement": "the released graph's own value is printed; no value, u_abs or stable ID of the withheld graph is printed", "withheld_display_name": "D5362"}, {"orders": ["-2 re"], "released": "D5603", "statement": "the released graph's own value is printed; no value, u_abs or stable ID of the withheld graph is printed", "withheld_display_name": "D5604"}, {"orders": ["-2 re"], "released": "D5603", "statement": "the released graph's own value is printed; no value, u_abs or stable ID of the withheld graph is printed", "withheld_display_name": "D5672"}, {"orders": ["-2 re"], "released": "D5630", "statement": "the released graph's own value is printed; no value, u_abs or stable ID of the withheld graph is printed", "withheld_display_name": "D5580"}, {"orders": ["-2 re"], "released": "D5630", "statement": "the released graph's own value is printed; no value, u_abs or stable ID of the withheld graph is printed", "withheld_display_name": "D5656"}], "standing_labels": ["Bare, gauge-dependent single-graph Born interference at archived500 only. No channel totals or counterterms.", "One numerator exporter. Stored fresh primes 900 and 901 share the reduction checkpoint. No independent IBP reduction.", "Single RustFlow engine. Fits A and B do not provide independent solver validation. Master reuse relies on exact Symanzik identities.", "Keep the published three-significant-digit outward u_abs and zero flags in all four charts, eps^-8 through +1. Master reads restricted to -4 through +3. Digits beyond u_abs are informational.", "Retain the 12-key disagreement label and apply the additional rounding floor to the eight named keys on recontraction.", "Keep distinct stable IDs for opposite loop orientations. Disclose shared poles and crossings. Only listed real pole partners are allowed, never finite values."], "symanzik": {"exact_symanzik_UF_remaps": 1664, "fresh_prime_residue_mismatches": 0, "fresh_prime_residues": 868040, "independent_same_key_pairs": 42569, "remap_failures": 0, "scope": "the 124 graphs of the independent certification (99 released in this wave, 25 withheld)", "statement": "Master reuse relies on exact Symanzik (U, F) identities between integral families and charts; every reused master key is matched exactly, and the reduction residues and Laurent witnesses were re-derived exactly by the certification.", "symbolica_QL_equals_P_witnesses": 1432, "witness_failures": 0}, "values_sha256": {"00382759f23c3ab5e9da74093679a8c6|gg-two_loop_born-0": "15043e5592ecb53d6af5f8f5b576e116d77bee356af4492d4795512f20f18cb1", "00fff443e111995662ecc2471328e639|gg-two_loop_born-0": "df32411adc63bc78d48278528ff08eaa5a1b617b6f9df263fba541e96657c08f", "02fb0022e561b42caf2abe23ec638c5b|gg-two_loop_born-0": "9b305094a3a595c57fba6aa616e6aaa21149d542a7149b48beee3a9cdc2a8d85", "0ad811b05e5747bc38504bfce023aab3|gg-two_loop_born-0": "9615b9d5f7759db87a88e7f0bebdbfca6685f8dd76c5940a1fe0875f46f80e9d", "0c7a12a2e367aeaa169dad4a69c52f65|gg-two_loop_born-0": "d4c182029428dac75970b8aba0e8ffd105f4de1fb266d5f0fb90a5430abf6bdd", "10a226ee68e5fdc82587782146e60bb3|gg-two_loop_born-0": "046eecaf2d32da20af3a54d1aa00b8010cdf8e8f891b9a10fbe2d9ccb2d7320f", "12c0d1d208987062df0b3d1afa7d0867|gg-two_loop_born-0": "73fc2cf073dabbde278df8d7cc8759a10249509f4377650e8376cfe315c3d56b", "1706bf2ebc5b39e0b9f38f8a534efbc9|gg-two_loop_born-0": "7f6af0235c321ca69fc00ea20ded348cba727e85db2f640868e2733782dea890", "19f7ebb49ea8b4d83591e7d1c88a68d3|gg-two_loop_born-0": "4badc14c87f7a1b6225ec60a6860f0d51d9bb87764a8381d86fb8380f8640332", "22b31efb5d65678cc1784405ee8a0433|gg-two_loop_born-0": "24e8fe0ec5a607162ee981ac9743cf95f17dff00e34df893ec7c47f4b227ad6d", "2712b0bfd1663c2275d4278861c7e44d|gg-two_loop_born-0": "aa33164c2957cd0570542112e497d06acba827dfca8d957d87257b9c34c35cde", "2a65894f4549270863d2ed9c1d2a4eb9|gg-two_loop_born-0": "0754e5fdc9a8dcf6a949cba9b3b7ededf2f9b495d1eea902c6e5d5db2ea090b5", "386811959cd830613f7a226d6d97e752|gg-two_loop_born-0": "7cc786613544396a3a6a744981dbaadd4751004dc65c83256964a7c4ad887e9c", "3ab7cc9096b52352cf6fbc1fe376a8bb|gg-two_loop_born-0": "0754e5fdc9a8dcf6a949cba9b3b7ededf2f9b495d1eea902c6e5d5db2ea090b5", "3d1b2a8c67228ece48e51779cbfab99f|gg-two_loop_born-0": "54b46b035ed9adc71ad3fd1df373948f7d6fa4f037f0b30ad1a26c0d2650279b", "41de4a9554eee6713edc44b38dc9507c|gg-two_loop_born-0": "1f9e635fcc3eaeb14715eb06cec3991a1ef2f9ce6fc3faf4531bf0cbd5414ba6", "4430fc377cae59ccbb6790df7690f305|gg-two_loop_born-0": "e97d402bfc9fc5a922c67eb8332fff1a0551bf66a5fbac37e50a3778e8ae38bb", "477a5fa3b8defb3bca93dafadfd46fc4|gg-two_loop_born-0": "fbb8c03af25eb18fcc67e80f2660e84cbe9beb248d85021baa706074491fb353", "485a8e96484f5fb3a0d78fd886bb1466|gg-two_loop_born-0": "dcd575f3ef34fd662510013867084794838e71ca17aae52fae3166efe41e79c7", "48ea7b98a28137a0ed978f368ec24a5d|gg-two_loop_born-0": "0d98f858adc56a52679a31cf6e92acf5a54d4ea8abb8766f5cdc66a1e63cbdfc", "4aff260c404485a29aadacede7700625|gg-two_loop_born-0": "e54e874494b0b78c6ba75e731720026b36d27940de3e86c7114087f097461ada", "5b33aa09ffc77d3be50c24d3e483fdb0|gg-two_loop_born-0": "d4c234dc3a73d467692da9f73168dc9d5ac33f544257244f8325406724eda8d4", "6246618cdea4ddca749716df612cddbd|gg-two_loop_born-0": "df32411adc63bc78d48278528ff08eaa5a1b617b6f9df263fba541e96657c08f", "6ad0dbb3ed6bb5a26244bde2304daf01|gg-two_loop_born-0": "ea554d850fec76152cc14e807e3b3c6c9a9822eef9b637380b41a94c04dbd97e", "72785cd653d1a764787487635ab3acbb|gg-two_loop_born-0": "d4c182029428dac75970b8aba0e8ffd105f4de1fb266d5f0fb90a5430abf6bdd", "73d672ebef46f8a4503d9df8d76293e5|gg-two_loop_born-0": "4df0bb5ca351c19a159195bee05aa7e13b4a7a9451277abfe8eb2ffd5128e230", "7c836e5378d28b7e117d287c2ff0c325|gg-two_loop_born-0": "06c6da48422c249423b03a0b65f0ae6a2c87ba72434b7d6c822d8fe6ed87f0c5", "807572eae50077ee484f0756b6f7defd|gg-two_loop_born-0": "4badc14c87f7a1b6225ec60a6860f0d51d9bb87764a8381d86fb8380f8640332", "85cb635b0af2533872233cb0e75b00cf|gg-two_loop_born-0": "acc4d8bad72dd0ad9f07c9596ad3c2ed909c821e55b3cc6af7e67efdc6ec2f9a", "8900ae810e7a85708ec8a6d121024f1f|gg-two_loop_born-0": "aa33164c2957cd0570542112e497d06acba827dfca8d957d87257b9c34c35cde", "8d1807f20feb2c1b94f0b8b3942c2fac|gg-two_loop_born-0": "0714224aa4f1b0d47f4c2d9ed0b9eb24edcddc2bb0ca97fa83d5e055b36081ba", "8f098373155f00ef9a7dd4578785cfe6|gg-two_loop_born-0": "1f9e635fcc3eaeb14715eb06cec3991a1ef2f9ce6fc3faf4531bf0cbd5414ba6", "9041c86624d580c8fd7344b09cf66973|gg-two_loop_born-0": "acc4d8bad72dd0ad9f07c9596ad3c2ed909c821e55b3cc6af7e67efdc6ec2f9a", "9232ba1d9a2224d5af2b498949da9d9e|gg-two_loop_born-0": "79b1756bab658411ea6f3d28fce5a509c8b1a57afa59199198996215b8d23338", "96f49c2dc1dbd4b77a1687c712e264fc|gg-two_loop_born-0": "0714224aa4f1b0d47f4c2d9ed0b9eb24edcddc2bb0ca97fa83d5e055b36081ba", "974a75180910dc31cec90e4242b128bc|gg-two_loop_born-0": "0a130fb23c2fc28bb3f59fa011750bfdf7821008298d252b364ae66f7b3e9f9a", "98d3849102209e288391fe023a4068d1|gg-two_loop_born-0": "09056fe842936ef67397f442e7f0c59519f9c518227ca3aba4aa3ada053e6bbc", "98d434fff0a4123b4ae5bc0421eff194|gg-two_loop_born-0": "b50c0c05bad176ae97c7b58f3ace0c2842b1bad7c15c04d0af0ff77fc5e6751a", "9aea64fc11559c27911fa7946bab2ac0|gg-two_loop_born-0": "30fbc03fb51a263a55d612faff00bc28989e1cec25e4178f59fe3d228b6ca61d", "9c0031d1e2cc600bf82564d102eaf914|gg-two_loop_born-0": "0ecef686e1b409c95083c7516a8f9977245a83ad12a30ae9b507c451a55d0a07", "a1daf2e704c2c2b239ce49a96536d525|gg-two_loop_born-0": "a0b7ec22cffcddbe61d1834f37f0c8ce4697c8231316eed4aa7b9f9c9a795230", "a1f0993bcfd89f5333a19eb88ac9405c|gg-two_loop_born-0": "29f60fd5e5d9baef1824abea739018cdf0adc2deff57af00ec03b4ee701841a4", "a22e83eb9bd5dc6ea8ce95b6e6a2d50f|gg-two_loop_born-0": "0dde1539769dd55c30e78cfe6f01c5ae3aa8c800202c4e47f9df124f0cacb258", "ae434e0fbf94b9dbba5fe5d01817cab0|gg-two_loop_born-0": "967b165bcf3d704bde4cde09f9347ea35dccbcc7a7f74ccb6cc434e4fae8d9c0", "b4b0876d7a4f5bdb75c18cd46ecbd1fc|gg-two_loop_born-0": "e22512ba5c2dc8e15efb64ff19a9f18c72f9694f0bc9e2a712d1a0bb92d9a50e", "b7455072fecff75e17f79f9aa1980c75|gg-two_loop_born-0": "3d8712e0bfb392b1db5b3d9241f712cfc739f2a26ff6ecbaf57d0a44a9c9c0d9", "b8d8d7a98d3a14d52ff5a87371036532|gg-two_loop_born-0": "30fbc03fb51a263a55d612faff00bc28989e1cec25e4178f59fe3d228b6ca61d", "bef6f88e81690fbada9d47730f6e9d11|gg-two_loop_born-0": "e54e874494b0b78c6ba75e731720026b36d27940de3e86c7114087f097461ada", "c2b964e3b017030836c9b2d130c9662b|gg-two_loop_born-0": "06c6da48422c249423b03a0b65f0ae6a2c87ba72434b7d6c822d8fe6ed87f0c5", "c5da97c0b324699e863a5e7036a807ff|gg-two_loop_born-0": "09056fe842936ef67397f442e7f0c59519f9c518227ca3aba4aa3ada053e6bbc", "c5e4860c3a04e9ca579325025ec2e74d|gg-two_loop_born-0": "ab2f0ce9b0c6a5c8122c16b1e67534960b7425fe587ea8fe9217cbee3779e7b9", "c78d5e88305c0b87ce2db6ddaa6db43c|gg-two_loop_born-0": "4c3006c6968c9bb292e61393e5c8f7dd0dd339a74e15959671e01e27bffba7d5", "c7b5d4cf96b9d3e6db7d8fff0e7fdd7d|gg-two_loop_born-0": "3d8712e0bfb392b1db5b3d9241f712cfc739f2a26ff6ecbaf57d0a44a9c9c0d9", "cd4da67fce396997e7c9bb51f711fc3e|gg-two_loop_born-0": "82ee2f19cf03532c0966ec6cfd6eb1c8dc3c25bdddc5cf3c8bf51222474fdcf4", "ce24b6cb524d394311be1e2948e7663c|gg-two_loop_born-0": "9146efb2be9a86dabe6cb5d0e09332ce860f61ef81d4b3002cb4809caa1458c5", "d344fb2ba8e1a4e2c34a5e384911f151|gg-two_loop_born-0": "046eecaf2d32da20af3a54d1aa00b8010cdf8e8f891b9a10fbe2d9ccb2d7320f", "d4e43d2f41e3bee65d4fcc6040cb834b|gg-two_loop_born-0": "47ddf1d94470363a6cedc81947826ce7f04f14ae2ba432f637af3dddddf4de0d", "d730b4fec77083dcead09ff2f71e3515|gg-two_loop_born-0": "54b46b035ed9adc71ad3fd1df373948f7d6fa4f037f0b30ad1a26c0d2650279b", "d8ee0540510c5437a3d059552ec15dc4|gg-two_loop_born-0": "68250a85e8dbe15be4a85e840afb9f1a5ba0ce6db264af0b51f92664bcd8c5be", "dacbc9dfc8722adbb62356ee6649021c|gg-two_loop_born-0": "c0ef7980d97d710d9b9aac7950f89205698fbdc366a20689b0e42d95c4c6a0a2", "df5fe77702e7cda48dffe0c3c961c539|gg-two_loop_born-0": "eed3e68e4f92cc58d44d1cfadbc2a8cbaad51d8e7a0ad14a1cf1ecbaed855219", "e0eb01f79105945779241a5162552ac4|gg-two_loop_born-0": "9270e903b8c4e1afa388c1a4520b6f0375c4b99c751b54f9696f9724c4918905", "e4e347c4473a0a5b4ff99ad1d8421a78|gg-two_loop_born-0": "70c3d6ade73c0ff16288df41ee92ec3661029035364c1b6eea993b15e3cbf446", "e6b37d5ccd8bf8114ab0012745e85ad4|gg-two_loop_born-0": "82ee2f19cf03532c0966ec6cfd6eb1c8dc3c25bdddc5cf3c8bf51222474fdcf4", "eb9ba14951cb507c8a25decbb98d84ef|gg-two_loop_born-0": "9b305094a3a595c57fba6aa616e6aaa21149d542a7149b48beee3a9cdc2a8d85", "eda4d20f3fac11bac8cc62a291df56ab|gg-two_loop_born-0": "e97d402bfc9fc5a922c67eb8332fff1a0551bf66a5fbac37e50a3778e8ae38bb", "f03fec1c8500c3195e3397a62436b8b8|gg-two_loop_born-0": "0a130fb23c2fc28bb3f59fa011750bfdf7821008298d252b364ae66f7b3e9f9a", "f1d852dbc54a6f8b58c1227fd9ba4a8a|gg-two_loop_born-0": "dcd575f3ef34fd662510013867084794838e71ca17aae52fae3166efe41e79c7", "f6d822f77a63b2d09354c42cf82fe9b7|gg-two_loop_born-0": "ab2f0ce9b0c6a5c8122c16b1e67534960b7425fe587ea8fe9217cbee3779e7b9", "f87330c192a0157a69c8c6086f9768ed|gg-two_loop_born-0": "ea554d850fec76152cc14e807e3b3c6c9a9822eef9b637380b41a94c04dbd97e"}, "withheld_key_sha256": ["0b152440c1a9a169cef290572aeea5a9ce0e716ac4d0352a224bd541f621a3d0", "139f079c3ba65dbee79bad3b3617314d2853277e388fed74bef8c7c2b80e5d2d", "178ea36121a843327f2556facdb00ec0565ae38ed74be931061d1e960b02bdd3", "301b43a9a1101e65ddebcd7c5332276095322fdbf56305ba1a13d5b6fd8c61a0", "32d5bf508cb665f391bd28154c28e41eff344652ff3de4eb5ce0b96d600e2261", "4b509f5cd1c0bd535939c594e727bff5d1ed2c34c4290edf83834444b12a299a", "4d42428d6b5a59d6129acf4bb4df22098b9c010e3dc1eb7c281294ba88be2081", "5595ff9ebd77de3437be000c28172befb35417ab421ec0d076c295cd843643ce", "8d84fb42ddd1847473331fb3342d0043917aa14357af0c10de32cbb3d4774c1e", "96b6b594d14950905c7c7d35d972914544991e0512e2d2cb9d2b931b8d32b218", "9784a0ba37167cf8e6695ba533d52c5bd883344e99185a63ca05aec737f05bf5", "a890e73d32bf643dc5081f45d68ca54ad630c671eb874003aa332b1576fa1ddb", "b17da91346da429b03e8fce26162b714ff4e33b10c7c5b3bd6c10579f5511e0c", "bae459ea019dffe92e607c1386a1f4cd47be4db4f15a0497d2c8e1b49a096b24", "bcc47c28c639966a79ffe3e2d5cb8d956f704ba20835333d21356ad801f03623", "c5f670f37da8fc9e8177676625f60f7947e59f82ace8e6eba51180fbef05737e", "cb8722d105f2a922efd584d32543064efd487c31445172c089c03df375ffb0fa", "d63c1fe9c0916a73cd0c9380a7978486a1c6fddd0b5017ac4a2cd1df2ab2c738", "d840d844d852e476bdaf4fda4c3baf592a32697c7a876e1a22c479eecfb14858", "e45d418f410eb707103cb986a4d6ae333c48c6035f3786785534fda3032cbd3b", "e9c8491eda64af8bfece15ee682cca69ecf468ddfd2190a5f6be3cf0a5ac08c4", "ec4223bb780ce34d2dd49f0653b3b25de8150a1c671a76d1aef4e3a3e65ac573", "f17292ca81b2b60e39818ec8d88e98b4297435d703898756279cf065aba560db", "f9d66a63406db176d6ff1cc140441dd0fbc2a960514df2f8de8744d160506124", "fd7f2db6a21f63768256b71b99fbd19f615d7dcc237aed8ab8f454a3583b63f5"], "withheld_names": ["D1435", "D1438", "D1466", "D1478", "D1480", "D1484", "D1518", "D1521", "D1549", "D1561", "D1563", "D1567", "D3018", "D3066", "D3330", "D3427", "D3447", "D3460", "D3467", "D5342", "D5362", "D5580", "D5604", "D5656", "D5672"]}""")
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
    need(r["producer_model"] == "Claude Opus 5.5" and r["reviewer_models"] == ["GPT 6.3 Astra"], "credits")
    need(r["credits"]["independent_cross_model_certification"].startswith("GPT 6.3 Astra"), "certifier credit")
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
    need(len(wh) == 25 and len(SPEC["withheld_key_sha256"]) == 25, "withheld pin count")
    need(r["withheld"]["display_names"] == SPEC["withheld_names"], "withheld list altered")
    need(r["withheld"]["key_sha256"] == SPEC["withheld_key_sha256"], "withheld key digests altered")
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
    d = r["disclosures"]
    need(d["conflicted_symanzik_keys"] == SPEC["conflicted_keys"] and len(d["conflicted_symanzik_keys"]) == 12, "12-key disagreement label")
    need(d["extra_rounding_floor"]["keys"] == SPEC["extra_keys"] and len(SPEC["extra_keys"]) == 8, "8-key extra rounding floor label")
    need(d["extra_rounding_floor"]["rule"] == SPEC["extra_rule"], "extra rounding floor rule text")
    need(d["symanzik_master_reuse"] == SPEC["symanzik"], "Symanzik master reuse provenance")
    readme = F["README.md"].decode()
    for s in SPEC["readme_must_contain"]:
        need(s in readme, "README lacks required text: " + s[:40])
    for lab in SPEC["standing_labels"]:
        need(lab in readme, "README lacks a standing label")
    for g in graphs(r):
        need(g["disposition"] == "release-with-label", "disposition " + g["display_name"])
        need(g["extra_rounding_keys"] == SPEC["extra_by_graph"][g["display_name"]], "extra keys " + g["display_name"])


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
                if o <= -5:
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


def c_allow(F, ctx):
    r = J(F, "results.json")
    al = r["pole_partner_allow_list"]
    need(sha(canon(al)) == SPEC["allow_sha256"], "allow-list digest differs from the pin")
    if SPEC["kind"] == "zero-overlap":
        need(al == {}, "a zero-overlap package carries no allow-list")
        return
    names = [g["display_name"] for g in graphs(r)]
    need(sorted(al) == sorted(names), "allow-list graph set != package graph set")
    for n, d in al.items():
        need(d and set(d) <= {"-2", "-1"}, "allow-list admits a finite or unknown order for " + n)
        for o, lst in d.items():
            need(lst, "empty partner list")
            for p in lst:
                need(sorted(p) == ["cell", "id", "label"] and re.fullmatch(r"[0-9a-f]{32}", p["id"]) is not None, "partner record " + n)
                need(p["cell"] in SPEC["cells_all"], "partner cell")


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
    ctx = {"extra": extra, "control": control}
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
    r["disclosures"]["conflicted_symanzik_keys"] = r["disclosures"]["conflicted_symanzik_keys"][:11]


def nc_label_8key(r):
    r["disclosures"]["extra_rounding_floor"]["keys"] = r["disclosures"]["extra_rounding_floor"]["keys"][:7]


def nc_symanzik(r):
    r["disclosures"]["symanzik_master_reuse"]["fresh_prime_residues"] = 868039


def nc_pair_dedup(r):
    a, b = SPEC["identical_pairs"][0]
    sid = {g["display_name"]: g["stable_id"] for g in graphs(r)}
    for g in graphs(r):
        if g["display_name"] == b:
            g["stable_id"] = sid[a]


def nc_pair_undisclosed(r):
    r["identical_orientation_pairs"] = r["identical_orientation_pairs"][1:]


def nc_shared_pole_hidden(r):
    r["shared_pole_pairs"] = r["shared_pole_pairs"][1:]


def nc_allow_finite(r):
    if SPEC["kind"] == "zero-overlap":
        r["pole_partner_allow_list"] = {graphs(r)[0]["display_name"]: {"0": [{"cell": "gg-two_loop_born-1", "id": "0" * 32, "label": "D0001"}]}}
    else:
        k = sorted(r["pole_partner_allow_list"])[0]
        r["pole_partner_allow_list"][k]["0"] = [{"cell": "gg-two_loop_born-1", "id": "0" * 32, "label": "D0001"}]


def nc_allow_partner_removed(r):
    if SPEC["kind"] == "zero-overlap":
        r["pole_partner_allow_list"] = {"D0000": {}}
    else:
        k = sorted(r["pole_partner_allow_list"])[0]
        o = sorted(r["pole_partner_allow_list"][k])[0]
        r["pole_partner_allow_list"][k][o] = r["pole_partner_allow_list"][k][o][1:] or [{"cell": "gg-two_loop_born-1", "id": "f" * 32, "label": "D0002"}]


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


# (name, description, predicted failing check, mutation(F) -> extra tables or None)
NC = [
    ("manifest_tamper", "README changed without re-pinning", "manifest_and_pins", lambda F: nc_readme_tamper(F)),
    ("value_digit_flip", "last digit of one eps^0 Re changed (digests re-pinned)", "value_digests", mut_results(nc_value_digit)),
    ("finite_value_scaled", "one eps^0 Re scaled by 1+1e-9 (digests re-pinned)", "chart_transport_mu_scale", mut_results(nc_finite_re_scaled)),
    ("u_abs_shrink", "one u_abs lowered by 10 percent", "u_abs_outward_rounding", mut_results(nc_u_abs_shrink)),
    ("u_abs_round_nearest", "one u_abs printed round-to-nearest instead of the outward ceiling", "u_abs_outward_rounding", mut_results(nc_u_abs_round_nearest)),
    ("zero_flag_flip", "one numerical_zero flag inverted", "zero_flags_and_pole_structure", mut_results(nc_zero_flag)),
    ("high_pole_nonzero", "an eps^-6 entry made significant", "zero_flags_and_pole_structure", mut_results(nc_high_pole)),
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
    ("standing_label_removed", "one required standing label removed", "labels_and_disclosures", mut_results(nc_label_removed)),
    ("readme_label_removed", "one standing label removed from the README", "labels_and_disclosures", nc_readme_label),
    ("disagreement_12key_label", "12-key disagreement label shortened", "labels_and_disclosures", mut_results(nc_label_12key)),
    ("rounding_floor_8key_label", "8-key extra rounding floor list shortened", "labels_and_disclosures", mut_results(nc_label_8key)),
    ("symanzik_provenance_altered", "fresh-prime residue count altered", "labels_and_disclosures", mut_results(nc_symanzik)),
    ("orientation_pair_deduplicated", "one identical-orientation pair given a single stable ID", "orientation_and_shared_pole_pairs", mut_results(nc_pair_dedup)),
    ("orientation_pair_undisclosed", "one identical-orientation pair dropped from the disclosure", "orientation_and_shared_pole_pairs", mut_results(nc_pair_undisclosed)),
    ("shared_pole_undisclosed", "one shared-pole pair dropped from the disclosure", "orientation_and_shared_pole_pairs", mut_results(nc_shared_pole_hidden)),
    ("allow_list_finite_order", "a finite eps^0 partner added to the allow-list", "pole_partner_allow_list", mut_results(nc_allow_finite)),
    ("allow_list_partner_removed", "a pole partner removed from the allow-list", "pole_partner_allow_list", mut_results(nc_allow_partner_removed)),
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
        "producer_model": "Claude Opus 5.5",
        "reviewer_models": ["GPT 6.3 Astra"],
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
