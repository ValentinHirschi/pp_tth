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
SPEC = json.loads(r"""{"allow_sha256": "44136fa355b3678a1146ad16f7e8649e94fb4fc21fe77e8310c060f61caaff8a", "cells_all": ["gg-two_loop_born-0", "gg-two_loop_born-1", "qqbar-two_loop_born-0", "qqbar-two_loop_born-1"], "census": {"gg-two_loop_born-0/M1419379e1b": 2, "gg-two_loop_born-0/M57ae364f57": 4, "gg-two_loop_born-0/M9ffb3040ab": 7, "gg-two_loop_born-0/Mdb2f06aa16": 20, "qqbar-two_loop_born-0/M1419379e1b": 2, "qqbar-two_loop_born-0/M57ae364f57": 2, "qqbar-two_loop_born-0/M9ffb3040ab": 1}, "count": 38, "dashboard_counts": {"after": {"cells": {"gg-two_loop_born-0": [1807, 3313], "qqbar-two_loop_born-0": [407, 639]}, "total_complete": 2744, "total_graphs": 4482}, "before": {"cells": {"gg-two_loop_born-0": [1774, 3313], "qqbar-two_loop_born-0": [402, 639]}, "total_complete": 2706, "total_graphs": 4482}, "cells": {"gg-two_loop_born-0": {"complete_after": 1807, "complete_before": 1774, "new": 33, "total": 3313}, "qqbar-two_loop_born-0": {"complete_after": 407, "complete_before": 402, "new": 5, "total": 639}}, "dashboard_snapshot_complete": 2700, "pending_moves_of_previous_packages": [{"cells": {"gg-two_loop_born-0": 6}, "graphs": 6, "package": "benchmarks/frontF-wave2-m1f895-6graphs"}], "public_two_loop": {"complete_after": 2744, "complete_before": 2706, "total": 4482}}, "fourteen": {"consumers_in_package": ["D2749", "D2765", "D2777", "D2778", "D3013", "D3277", "D5054", "D5082", "D5126", "D5154", "D5200", "D5213", "D5228", "D5238", "D673", "D689", "D701", "D702"], "keys": ["657beb389ff5821f", "6ba849893e7d9cd8", "d64830513efc2c83"], "orders_inside_allowance": 20, "own_allowance": "about 1e-13", "statement": "Three consumed 14-verified-digit tadpole x bubble master fits agree with their closed forms to 3.872e-33 (route A), about 20 orders inside their own allowances and not a binary64 signature; every clean 20-digit key and the double tadpole agree to <= 4e-48 (worst 9.526e-74). All bounds are unaffected.", "worst_abs_diff_vs_closed_form": "3.872e-33"}, "graphs": [["D0774", "8ef319b351a6e91a44522820cf73ae7b", "gg-two_loop_born-0", "Mdb2f06aa16"], ["D0800", "c61ce1861cdbe0f6fae582f31db595fb", "gg-two_loop_born-0", "Mdb2f06aa16"], ["D1757", "563e6c2396e7c8b6e99b863c2f36dd0d", "gg-two_loop_born-0", "M9ffb3040ab"], ["D1782", "7f4ddebc3f923968e9a82f9c3a1ac92b", "gg-two_loop_born-0", "M9ffb3040ab"], ["D1855", "4ba0fb79092380d4bcf24fd3e60a0acf", "gg-two_loop_born-0", "M9ffb3040ab"], ["D2749", "1231936bfa13b5662940d736e58231eb", "gg-two_loop_born-0", "M1419379e1b"], ["D2765", "866b1256ebd28ce42ebceef662a9d161", "gg-two_loop_born-0", "M1419379e1b"], ["D2777", "3128bb3c51535b80e950107caa1567f1", "gg-two_loop_born-0", "M57ae364f57"], ["D2778", "e0ca9eb949ebc48e7370bb83d13ee74f", "gg-two_loop_born-0", "M57ae364f57"], ["D2945", "72c5503aa8f2c0a181bdb03b8b61e3a0", "gg-two_loop_born-0", "M57ae364f57"], ["D2948", "0563fcc423698c8be0dab1a97973c61e", "gg-two_loop_born-0", "M57ae364f57"], ["D3013", "7a98657ed9dcf51cca2a0164d0107985", "gg-two_loop_born-0", "Mdb2f06aa16"], ["D3064", "53c0cbe59dde3a7a28dfbd49244ba8c7", "gg-two_loop_born-0", "Mdb2f06aa16"], ["D3277", "a91d8b1026b744c60b08a17807c30e2f", "gg-two_loop_born-0", "Mdb2f06aa16"], ["D3328", "b44a4bacc969230ca695b22c6ebd1c41", "gg-two_loop_born-0", "Mdb2f06aa16"], ["D3680", "f672ac1e3a470aba859123acfd98ab9f", "gg-two_loop_born-0", "M9ffb3040ab"], ["D3689", "36d44b090065049a5eec33aaa62e38a3", "gg-two_loop_born-0", "M9ffb3040ab"], ["D3713", "f5487ba514ce849e4b0f8a8bb4d4888f", "gg-two_loop_born-0", "Mdb2f06aa16"], ["D3715", "0ef6c40018c9782a27d21881cbca5f1f", "gg-two_loop_born-0", "M9ffb3040ab"], ["D3724", "205fd4eed112d90a012d287f745fec23", "gg-two_loop_born-0", "M9ffb3040ab"], ["D3730", "151cdbc642d65492814c31efc8aebbe7", "gg-two_loop_born-0", "Mdb2f06aa16"], ["D5054", "15866e94307df3643445b8419a3f1917", "gg-two_loop_born-0", "Mdb2f06aa16"], ["D5082", "e1c41cd6b5a00b40379bd7981c32655b", "gg-two_loop_born-0", "Mdb2f06aa16"], ["D5126", "be64e3f1790c11ceeb8c2526a2d2e549", "gg-two_loop_born-0", "Mdb2f06aa16"], ["D5154", "023510cfe15188ca26d48ca9fa054681", "gg-two_loop_born-0", "Mdb2f06aa16"], ["D5200", "9e399b7492c444f250d4bdba2eb9356d", "gg-two_loop_born-0", "Mdb2f06aa16"], ["D5213", "525f0de5473d5628bfaeb604f342b90f", "gg-two_loop_born-0", "Mdb2f06aa16"], ["D5228", "e0ae25dbf9c96f3e73ac06e0777158a5", "gg-two_loop_born-0", "Mdb2f06aa16"], ["D5238", "faaed13a6b71c22e08c9c575c0c45639", "gg-two_loop_born-0", "Mdb2f06aa16"], ["D5565", "40525d158448a9420d4ad24f3acfb161", "gg-two_loop_born-0", "Mdb2f06aa16"], ["D5568", "d367ea381f787cc8dd3b1fa290272b6b", "gg-two_loop_born-0", "Mdb2f06aa16"], ["D5573", "a5010c2662bc6928d0867d81c0f80127", "gg-two_loop_born-0", "Mdb2f06aa16"], ["D5576", "fdd3db5becc24fc044d5d57c2e9c53e3", "gg-two_loop_born-0", "Mdb2f06aa16"], ["D389", "9a0388798f414fbff094e473ca127114", "qqbar-two_loop_born-0", "M9ffb3040ab"], ["D673", "b963537f404c66d4defac2ca877f2249", "qqbar-two_loop_born-0", "M1419379e1b"], ["D689", "40498139415194bae20b1c77e1478337", "qqbar-two_loop_born-0", "M1419379e1b"], ["D701", "f53ac48efba748361f938ade93869a5f", "qqbar-two_loop_born-0", "M57ae364f57"], ["D702", "25d3eaedb9f190ac359842131e73136d", "qqbar-two_loop_born-0", "M57ae364f57"]], "guard_allow_files": {}, "identical_pairs": [["D673", "D689"], ["D701", "D702"], ["D2749", "D2765"], ["D2777", "D2778"], ["D2945", "D2948"]], "intra_batch_pairs": [{"kind": "identical_orientation", "pair": ["D2777", "D2778"], "shared_orders": [-2, -1, 0, 1]}, {"kind": "identical_orientation", "pair": ["D2945", "D2948"], "shared_orders": [-2, -1, 0, 1]}, {"kind": "identical_orientation", "pair": ["D2951", "D2971"], "shared_orders": [-2, -1, 0, 1]}, {"kind": "identical_orientation", "pair": ["D701", "D702"], "shared_orders": [-2, -1, 0, 1]}, {"kind": "crossing_pole_only", "pair": ["D1447", "D1538"], "shared_orders": [-2]}, {"kind": "crossing_pole_only", "pair": ["D1455", "D1530"], "shared_orders": [-2]}, {"kind": "crossing_pole_only", "pair": ["D1485", "D1573"], "shared_orders": [-2]}, {"kind": "crossing_pole_only", "pair": ["D1490", "D1568"], "shared_orders": [-2]}, {"kind": "identical_orientation", "pair": ["D1256", "D1268"], "shared_orders": [-2, -1, 0, 1]}, {"kind": "identical_orientation", "pair": ["D1275", "D1284"], "shared_orders": [-2, -1, 0, 1]}, {"kind": "identical_orientation", "pair": ["D345", "D357"], "shared_orders": [-2, -1, 0, 1]}, {"kind": "identical_orientation", "pair": ["D364", "D373"], "shared_orders": [-2, -1, 0, 1]}, {"kind": "identical_orientation", "pair": ["D2749", "D2765"], "shared_orders": [-2, -1, 0, 1]}, {"kind": "identical_orientation", "pair": ["D673", "D689"], "shared_orders": [-2, -1, 0, 1]}], "kind": "zero-overlap", "leading_order": {"D0774": -3, "D0800": -3, "D1757": -1, "D1782": -1, "D1855": -1, "D2749": -2, "D2765": -2, "D2777": -2, "D2778": -2, "D2945": -2, "D2948": -2, "D3013": -2, "D3064": -2, "D3277": -2, "D3328": -2, "D3680": -1, "D3689": -1, "D3713": -2, "D3715": -1, "D3724": -1, "D3730": -2, "D389": -1, "D5054": -3, "D5082": -3, "D5126": -3, "D5154": -3, "D5200": -3, "D5213": -3, "D5228": -3, "D5238": -3, "D5565": -3, "D5568": -3, "D5573": -3, "D5576": -3, "D673": -2, "D689": -2, "D701": -2, "D702": -2}, "m_t_den": "17592186044416", "m_t_num": "3048725841497293", "name": "symanzik-wave4-38graphs-zero-overlap", "parity": {"front_a_reference": {"description": "independent Front A local run of 25 harvested M57ae364f57 / Mdb2f06aa16 graphs (23 released in this wave, 2 withheld; reference file recorded by digest only)", "graphs_compared": 25, "max_pull": "0.0197", "max_pull_exact": "0.01967"}, "front_b_reference": {"description": "independent Front B fast 16-digit run of 8 M9ffb3040ab graphs (all released in this wave)", "graphs_compared": 8, "max_pull": "6.9e-6", "max_pull_exact": "6.906e-6"}, "rule": "pull = |difference| / combined u_abs, every chart and order; all pulls below 1"}, "readme_must_contain": ["GPT 6.3 Astra", "Claude Opus 5.5", "8,560,732", "18,478", "3.872e-33", "Certified intra-batch pairs", "6.9e-6", "0.0197", "zero-overlap"], "shared_pairs": [["D673", "D701", ["-2 re"]], ["D673", "D702", ["-2 re"]], ["D689", "D701", ["-2 re"]], ["D689", "D702", ["-2 re"]], ["D2749", "D2777", ["-2 re"]], ["D2749", "D2778", ["-2 re"]], ["D2765", "D2777", ["-2 re"]], ["D2765", "D2778", ["-2 re"]]], "shared_with_withheld": [], "standing_labels": ["Bare, gauge-dependent single-graph Born interference at archived500 only. No channel totals or counterterms.", "One numerator exporter. Stored fresh primes 900 and 901 share the reduction checkpoint. No independent IBP reduction.", "Single RustFlow engine (bank4). Fits A and B do not provide independent solver validation. Master reuse relies on exact Symanzik (U,F) identities (1757 bank masters, 209 keys, 0 failures).", "Keep three-significant-digit outward u_abs and zero flags in all four charts, eps^-8 through +1, from u_abs_outward_3sig_eps_m8_p1 in this manifest. Do not reuse the hkc 6-digit print. Master reads are restricted to -4 through +3. Digits beyond u_abs are informational.", "Precision-refresh label: the 20 disputed keys were refreshed with two independent 20/22-digit adaptive bank4 runs (18 consumed here). Three consumed 14-digit tadpole x bubble fits agree with closed forms at ~1e-33 (inside their allowances).", "Keep distinct stable IDs for the 10 intra-batch identical-orientation pairs and disclose the 4 intra-batch eps^-2 crossing pairs listed in intra_batch_pairs. Only the listed real pole partners (eps^-3, eps^-2, eps^-1) are allowed, never eps^0 or eps^+1.", "Empirical uncertainties. Values (re, im) come from the producer results files pinned in input_sha256. Independent 210-digit re-contraction agrees to >= 184.4 digits of scale."], "symanzik": {"bank_masters_checked": 1757, "distinct_master_keys": 209, "fresh_prime_mismatches": 0, "fresh_prime_reductions": 498, "fresh_prime_residues": 8560732, "laurent_coefficients_compared_104": 18478, "laurent_mismatches": 0, "min_independent_recontraction_agreement_digits": 184.4, "remap_failures": 0, "scope": "all 109 harvested graphs of the certification (104 released in this wave, 5 withheld)", "statement": "Master reuse relies on exact Symanzik (U, F) identities between integral families and charts (1757 bank masters, 209 keys, 0 failures). The certification re-derived the reduction residues at fresh primes 900 and 901 and the Laurent witnesses exactly, and re-contracted every graph independently at 210 digits.", "symbolica_QL_equals_P_witnesses": 1436, "witness_failures": 0}, "u_abs_rule": "u_abs = ROUND_CEILING to 3 significant digits of u_abs_6sf, the producer's 6-significant-digit outward print (which covers the exact declared uncertainty formula in every entry, worst formula / print = 0.9999995), taken for all eps^-8..eps^+1 and all four charts from the certified outward table; numerical_zero = max(|Re|, |Im|) <= u_abs. The contraction's own hkc 6-digit print is not reused. Digits beyond u_abs are informational.", "u_abs_sha256": "8c83baf4d151af1b227060327e5aa75dbf18d65408bab1466ac639351a6f8bbd", "values_sha256": {"023510cfe15188ca26d48ca9fa054681|gg-two_loop_born-0": "bbc70ea626a2631a56a74dfe88fbec80506368b172d38e650daebde3d03f7cee", "0563fcc423698c8be0dab1a97973c61e|gg-two_loop_born-0": "8c390f0eb0fd5b80afc724cc764dad282832296d280c0daed3d49ca0305644cb", "0ef6c40018c9782a27d21881cbca5f1f|gg-two_loop_born-0": "59c6b1ef0d72a9bdb55adaa113a04246f41079e14ab63d136ef1cbafcda127bf", "1231936bfa13b5662940d736e58231eb|gg-two_loop_born-0": "8f8840084bd80cd6daff3d64f002dc5b64c23f7a9d52561f697f89315aae2a63", "151cdbc642d65492814c31efc8aebbe7|gg-two_loop_born-0": "0c56da1f96e04147cd224b271a81985899ebfb818eafb067683963f94b1b84ca", "15866e94307df3643445b8419a3f1917|gg-two_loop_born-0": "7c3fa315e195ff846eca710999127a998f2dee2ee84ff60fedc3affd3bbd9eeb", "205fd4eed112d90a012d287f745fec23|gg-two_loop_born-0": "bc213a35e4a7bc5c29f68a7631f49ab943021202e246f783a9cbb9426ffb533a", "25d3eaedb9f190ac359842131e73136d|qqbar-two_loop_born-0": "7184aafcadf6dbe84b5f5b170598b5a02b2d081abd6f434a29c3254f27f17098", "3128bb3c51535b80e950107caa1567f1|gg-two_loop_born-0": "509ef02afe057fce63e53e97e92b27f426a7e07d4f36a4f65854bdf573ad04bd", "36d44b090065049a5eec33aaa62e38a3|gg-two_loop_born-0": "c77f390d2b347a4108778de58d42d6ff946c8e5adaacf29a556c0b27e084703c", "40498139415194bae20b1c77e1478337|qqbar-two_loop_born-0": "a7190f57df6f9229d96964b4a074b69119e9af64612238040ead4e4d106dac70", "40525d158448a9420d4ad24f3acfb161|gg-two_loop_born-0": "0a6afb1b630185a9363b90f158985b0337a459b7cde102ebdc6a8a6c069a0576", "4ba0fb79092380d4bcf24fd3e60a0acf|gg-two_loop_born-0": "b258b6287b2b4a7a99e674310b4ae26c6e6985519a949c38f1fed4ef16086bcb", "525f0de5473d5628bfaeb604f342b90f|gg-two_loop_born-0": "c9e365f7b2d70527ebd6403583ddafc67b181a6798675383f1805f7317b5bf90", "53c0cbe59dde3a7a28dfbd49244ba8c7|gg-two_loop_born-0": "fb32beedafb5dae01092fcf0974944b20b3085b1c8cfcea4966a7f3a3631191c", "563e6c2396e7c8b6e99b863c2f36dd0d|gg-two_loop_born-0": "e57723b771c72315b5b1c056fb9e079c8311610cc9cd011c0611deea2130d5df", "72c5503aa8f2c0a181bdb03b8b61e3a0|gg-two_loop_born-0": "8c390f0eb0fd5b80afc724cc764dad282832296d280c0daed3d49ca0305644cb", "7a98657ed9dcf51cca2a0164d0107985|gg-two_loop_born-0": "d22cc1c4bc2440df791305e198735e670e6719be0891d68795d2fc83062202a1", "7f4ddebc3f923968e9a82f9c3a1ac92b|gg-two_loop_born-0": "a7c6084dea2f3da3d1035d73322034456fdcabed2695572ff741163c10396947", "866b1256ebd28ce42ebceef662a9d161|gg-two_loop_born-0": "8f8840084bd80cd6daff3d64f002dc5b64c23f7a9d52561f697f89315aae2a63", "8ef319b351a6e91a44522820cf73ae7b|gg-two_loop_born-0": "c6549b32cedfc3f944b67d3afacefe1e9ee50cae6ad8cf3ebbfc5eab4ebcbf42", "9a0388798f414fbff094e473ca127114|qqbar-two_loop_born-0": "e1b02e34bd066d084231f3998f41acede2b7dc5b0a32ce62f5e51830d5ce3466", "9e399b7492c444f250d4bdba2eb9356d|gg-two_loop_born-0": "8394e7e5de04e43bf28389b43e495a0301c290ad62edbec11ed1fbed08de3280", "a5010c2662bc6928d0867d81c0f80127|gg-two_loop_born-0": "15f019821496c20f37c14da9093446003ad5dd74ddb666115e1f4b0af8ac12cb", "a91d8b1026b744c60b08a17807c30e2f|gg-two_loop_born-0": "5f7a26e14a1e59ed4d812fad19dbf46498f7a188e7e9ecfc828be6c6b6b85a74", "b44a4bacc969230ca695b22c6ebd1c41|gg-two_loop_born-0": "c5c46f7affa86a81d34a87bac16ebd5fb7f9e89f77dc278b25899bc856371c20", "b963537f404c66d4defac2ca877f2249|qqbar-two_loop_born-0": "a7190f57df6f9229d96964b4a074b69119e9af64612238040ead4e4d106dac70", "be64e3f1790c11ceeb8c2526a2d2e549|gg-two_loop_born-0": "f4b7f2075c65ee83bb213e05b68425b895c1786a46b649cb292d985a54be3db4", "c61ce1861cdbe0f6fae582f31db595fb|gg-two_loop_born-0": "f9ba249b869c414ce05280ee45808e4b01a080c8e376a9da85dfe1a7d552c856", "d367ea381f787cc8dd3b1fa290272b6b|gg-two_loop_born-0": "a03bc85ebeda1b452e921496ab8781a1e3c69d91096e229d545f2941da2e327e", "e0ae25dbf9c96f3e73ac06e0777158a5|gg-two_loop_born-0": "e5b33d49f07c1c2651093123df42d89fb57f228880eba2176dcf36107132e338", "e0ca9eb949ebc48e7370bb83d13ee74f|gg-two_loop_born-0": "509ef02afe057fce63e53e97e92b27f426a7e07d4f36a4f65854bdf573ad04bd", "e1c41cd6b5a00b40379bd7981c32655b|gg-two_loop_born-0": "1659b2de810f94687212e4eaff0f8767b76b80933150f6267538ff72ee8e5960", "f53ac48efba748361f938ade93869a5f|qqbar-two_loop_born-0": "7184aafcadf6dbe84b5f5b170598b5a02b2d081abd6f434a29c3254f27f17098", "f5487ba514ce849e4b0f8a8bb4d4888f|gg-two_loop_born-0": "a8558b6bb066b726952ac7695dea82ff367ef9c056793ab49ad3ea100a43a62f", "f672ac1e3a470aba859123acfd98ab9f|gg-two_loop_born-0": "acf004f76081575b7ce6113d16e435bd6f17530d6d0558f54d266daac6bd016c", "faaed13a6b71c22e08c9c575c0c45639|gg-two_loop_born-0": "e0ceb7f7a6f9d8595f732807141629f4e830b29efa720901d718a6b5d3278305", "fdd3db5becc24fc044d5d57c2e9c53e3|gg-two_loop_born-0": "08a200821f6a7bb35365e6e7c7c995468e1a8ba09e2291cc90522a9052eab0e5"}, "withheld_key_sha256": ["178ea36121a843327f2556facdb00ec0565ae38ed74be931061d1e960b02bdd3", "224a0a1f36b3935c244069a6a2275823111cb280dddaf20ebddedbb14126803a", "32d5bf508cb665f391bd28154c28e41eff344652ff3de4eb5ce0b96d600e2261", "7d1a6dbe995cb8f7f5f058777dfb10d1daad92e84716caaee0ff7ea238b48827", "bae459ea019dffe92e607c1386a1f4cd47be4db4f15a0497d2c8e1b49a096b24"], "withheld_names": ["D3330", "D3447", "D3644", "D3655", "D5672"], "withheld_shared_components": [], "withheld_value_sha256": ["01488631ddfe790c1334de5f5319529921173b2cc03cbcd9770b715790bd6393", "0437ad5ee4ab9a468261c9f24581aac581556da6fc5f6f1dcc9597f61bed170a", "0444a956e2d7cb4ce6cd31c38171a7102a588e70c48dd9017aa13f34831edc8a", "044c1dc4c0313852f8d18e84f6c3720e1c7407e5eee115187e1b4bcb6b13f42d", "05091d2d1f359a1093cf68192b51f5a70c8dbdc75b2cf3d92c59291cfb457b32", "05428f5b73cc14a5a186e63fcc7656462860dc7f5d0afceae62b0b174c459de1", "064cc632513a717e994a9534461fd11a78f046b7a8b2a7d7e217a308f56b9314", "07550f495f4bfa0b5ea1d3c2f920cda844f5ccaffec04b5ccb97fd8c281eb113", "077cff1f7774e9fba4aa17fac9262f6ae52e4d64b0c6cd23b129e88f67ded559", "07ad027bae8cc007e9ea595da10113d6a6cc13d05eed8bc73ec85e8d0dc5483b", "090348779ae03d06a9072113131cde232fe8283aa72cc32ca43058bddc84d861", "0a35dc9765627685b17d17be395af65741f60ca54e321838e22b553f9742c526", "0b2bb70db8a32cbd45d51dfe2b32279cc948b096bd440da7db941083b846e596", "0bb423dd591bf0c742fb71985a158550a5eea507765f6591c3c948fe73b37891", "0be734b1f180c01892e5672c4a73b375da75cea0da3677b618a372b585758b62", "0d4f21b04aa7488c2db504b937183d2c74429d51071b415e712c449bf0e9e2d0", "0de319411b5742e104886f3daae52c455475644e8814f8eed5cab0ab01465cbc", "11dc1ea079fd6de92580414fc0917e8632712d6c8c02ab9b621f2291e9058d02", "128cf124752bafa501aa671039d1086fc8abb42ac06ae3511148236cac8b8a66", "16aecf0647bf0765de83ad0f5a40c41167c9f64335e1d53cf90025f5d9ce66e5", "174afa03ee94902e722ecd59b2e1b100a6671f5d1b2528b621713eaf239bea22", "17dcfd8e738ad689e6beefb91247cae91c006d040991c22301067ecc2362565e", "180736451ebfddc3ccf79767da59a3c64c2cf5e650cdfd4d06cc8c2bd4b39e3b", "1839f4b9d427462e94c83c9ececc5c472581d3ba38104d3ee46ab2fab275eacc", "1a653bca74ab8e2721d61a5aaed09eeb7dc171dd80c82f2993156f3ec5b42801", "1a75e16eee8bc1b2fcd0105b78c5b08bcf947551258a48b05b53d9fcb7e2c65f", "1b17200cda1a6225198e576af818a67da45209c800d150d48543d2c245799003", "1b795c3bb132b34c5d07f7f6fdd412b6a2b0aac30f3ca00ce30f8701fce52f5e", "21019f3a02f5385a22002c780a43d934136daf4d47b6d5a1309b580a0d19f4e8", "227af1850049ce65a5185eec66f213bee41f745975086561031698f181a46545", "22c3f8f1bb76ffa2515525f49cc6aaa3021db2a99506c6c63ba77737f9625bd5", "238d475e08d921ccef9fca177e3929ee7ad855c4da80bc9379587b9bdf687961", "25d50274be1041ba6170df3de77ec67fcb22afbeb9768ffecf0e5a37f4e068df", "25f1f82f8680506d187c255fd2f9c09943343acbd62dfd71ef7209d51355a589", "28be428b63d65251d206bfd5f241957a864e6e2e3d1a0825dd40391ad4b12f1d", "2a8d39660c97d78ddcba311bacefc16d07a03c9f723f567c6bf9f903627a27ca", "2ae28075957988b6f41bf9944d105a5486059f5c138bce4b0b7a7ff80b9de3f6", "2b634b09f68f955c56f5426bfc471e5daa3c7aa65ca686f7189fe057873c4d66", "2b82c0abd26ed423f9fe389b7696ab446d6e685a944b4428921ab067c763dcb9", "2d62d170a24b07b505f5996f15b990514af211601f7b3061005603e206b58bf3", "301f360e86cf1baad87277bd5b38f365625b875819efc68b02c0bc8e60bda02f", "3348855863afc2b6f3163550c231d897f2ee44d0507e1e7f2709c1dfd0487708", "33dc80e83a2afcb20f086170b81dca6440409e76c8e45c61c02bcb2a7e45dbb8", "3404f1dcf77471b769f70bb5d83d8810ff60e8d64584c0f3507548e21baaa17a", "34a863c0cd53ef140f6757dd6238f2ac8b222895212d9b5ca5b50eb7f9744df6", "34f7650b267879b08818897ee279f981003e5896874282c2643464c8d22bc453", "3558f87cb4b45ecd137d17cc6d16ca30cdf27be3f86bd71bddb2283f43b1f4e3", "35cc8eda1beaf44afebbacc054e95c12fda42a8e2dd6038878a0bdbe7a3b3801", "368467360e6970ada38c4895cb0c9c9db62865dd37f3cc20f3de3a813f286632", "39c88d2f25ecae97d94e632556def3c88e132eef34263e23de2659f65cf62e92", "3b804cb11cbe7b214578bb3aa0798308f3b7aedf787dedb8ff467c4d0821225f", "3c4b2c22b92e5cfb3e34c8a2556c6a50b38863a95e82d9f27d1d789ad4a85f23", "3cd81aff2a84786f4998bf8ccdf1a57c6885231119e94d20a08dfc24312ee6aa", "3e252050c50bafa988e3c672a8eb2a7eb1404f876aab75b8be2753a9281c13ae", "3f9fdbd0885477d470284abfe50b55e633569828126af3b3c555719d20889d99", "40181b3edf6072dd8be96b28096d1f0cb44d49d890798be1c82afcf37ca4eef7", "41ae80269daed62524dfd5fac5affa733cbf172d39926d5a68cfe0d057550706", "41c9bb81e9a4be30f88233b7c1ac6a8ae171331fb16ab3a3a3e67fae2a653dcc", "459ee17a07443717f65c8b3af5b0cb69b40dc58c3a52016ceae507a08d3b7cb0", "45f16692f16ecd61e735812e32a753954cb53070f639ce54c46555f2b4e5fbf4", "47f4eb1504239bd83f0a50c6ca7ed8edb479cf35f8ed15497b812b782a1dd876", "4ad26ed18298e97ccb08b680093db3ec52d56d8ac065e63179b859af5f6ac1c8", "4ad70915bb7cdbc250ff5da7496047356121eaf0145146be2a0124f2f3c343f9", "4b2c89bb4fe04f1d06ac25afc903c7a14a23509ab84ff3967a4244169f65f44e", "4cca8e669115015503a7c9b5b8bdc72f7e943f925070142f39919e109a663d60", "4d5a3c1b4e27539cb03876e7b8ba6e7f1d8a26f17d2631e0ccf1987f3e37f479", "4d75a57aedc40945b57888b02f7e9b27a213b52355d2b86e7f899b3c5c05a237", "4ddb25d52f2e8fcc0b3f4cae794c27e84c4033ea16fb580db2c94d4de61d5490", "4de695b381f15de3138c7f6bce713a7ce01f471099d47c868ce585d8f7344111", "5026d6011ee3b8d73fbf1c3f6125b15a6437043f079fffd3179f8db83ca4ab63", "5048a240a564baccd16f37935b37c4dd94c1caa0299158e3d6d3b10f8c37ff71", "50a031e813698e3844becbea151b995c1960d667a02191c61893317f452e454a", "513e0ad19e568004b5032143341c0dd19b6e8613946fbc939fe66249a499771b", "51e3afd1ed979a7811208c7b20bb431d3f794c668025f5dd7677947ef365e00b", "525f08c89611edb479a7b010aba1b08775b7e7bb51ed0ab3dbe3d40e43098fbe", "54742514376dd0b35cad1f5c3c28031a1c59d233afe3602f11e0509fd94dbc67", "55bbef47b020d60f5bf82708a535a927c4d2a20a0af30fa4f627a9846c1cb2aa", "5688627607c030f6de8b36ef319d83df9e66ea164e44cfea25cc95604bbcc20e", "5737362067441f87b6e388a434ed78c21c5a53bcbc246d458fbdd69f9195e6a9", "5843cc983a0a819a896b88bbc5b8fc93a44e35c8fc03afcfee3f5a478e115279", "589aaac5ff380f4433912c5d1144ecf077fa1dce17ff3a9bf729bbbeee3eade3", "58eadd538575596ad0d4891556204b5093d94285bb4f5e12fb6fc2de944fab5c", "5902b1ec417bc98599d961a60998ef4f2c177f3ba353f65fdab5a4b02578925d", "5906ef564673fc87b10fab8b150aa5aaf396bd56a4a546d14d6754a54d2aaf1f", "59f4ca375792cf67666d497776a7c3f73e744f48ad3c96f536bca16d9f945b32", "5a91bdc02d72077a293b3a95a9caee12545d5d9da47036809b2a1a742c0dbbc0", "5b1ebb0419260eb7fa2ada6e3a90e217b938849e072186f12fb0c84c9b5388df", "5ce3bafa8d8283b27b3c0c7035e6d9f022c8d83a53ff60a39441dd41ef9798d0", "60217be7c995e2252777e9cf64b4091c4f45755187c65d9311e9c2df46c5b027", "6192ef344b2490d864154b7cdf45eddfecf00bf7c734f4111bfb2f0b2aa71270", "62cc04cc97c22c969aca02382f2805f402bf340aef5b05ed2cf800bc7a38a5ff", "6471f6422c7e749e93f59a078d63a3098cbb52884c3775724720cd691b0e0177", "6488cb13fe2d72a1adc607be95609c2f610686bb3c2d42260834cf10e291cdce", "659fef551aa0e4ef443e12db03ee1a2cae69ea3902d424a0a37ca6a9b7ce71ad", "68a21448556cf107861ea9aa92514afaa4f2d6600bb162b202d83697b558b238", "6a6154f07d8ed7b0119a12ebe854548c10ccdbeed513649a98f08625b147d4f4", "6b55b0d1ff368de84a9fe88d64d7cb0f45afb5f280604ae73ac25e741f510160", "6c5ae954d0f946687c32d4de1c0f4118ebde83ba56eef05beaa6794e33275c87", "6dd6a2394666edce4ce1939916091a807a3e98432cf8f5381f57aa717ac7f540", "6e7d54ed07936dbd3169c797f885523610923bb1a2e6257521c00a6f62f7a3f2", "6ec866ce9d89c56286667d471e91e03c006f3d4ae25ca8a18d6f4fd9eae1345f", "6ecc2fc40edac3c6ea1fdfdd3c4b968672481e8236e780760b65e8bc97e6b777", "6fa8484c4dd360cc26163e0528a5cde9db802012af75558edd64e9329b470a87", "720f3efaba75ae0bcbd20ad91ebef67eba95cc8ad83afdf6cf93bcb59c606a89", "7527d2a0ab2bc07f32292e6e76c1f44629a3c2c9f1cd2bcbf1b585e260ee8fa3", "76d82f32a19943e73be9053895154faa18f5f49673aad3e77e39a87ae52775e5", "77ead0926b9a3fa3a0825b1f499bf405888482fd6a4800c51134ebbe9e937a84", "7a5d3863393b57256aca5ad3b0def2a5820f2cf35712412862e95739ca9af6d9", "7e23c7cb1f8526065ef6aa95059df3c745f77eaa6bdf985c5c506ff022144a87", "7e36b732f5dee7aaca2f2c32f1e65612060366d6932b39ca16835455d2db83ff", "7eb7584f4c344f6f9bf7e12d53c334fbfd8d960f1e2904ce55755abd75443be6", "80938ea4f23a5b92d0455da9bf1a66813d41bbcf216ab9ea2477d8f799b3d50c", "81deb0b8694e88f88f6742edb27b90957a7f071d240e241628fad66303c225dc", "81f603d13c3741a8875b299c36a751b3e655400c63dac8eb47d7b1895559800e", "831798e7ce763631cab6cabb153a23d447ac3b686f2af97fc337e757d629a129", "84099d8f45c73f328c79c72d8c2ef6c9702b48895e397dcb1dba51b7cccd7061", "848d10a6b8ac04428c793eea841e77230b80c9fcc012c7cf4958349051a3d0fa", "869d57a503d9ea6fc21feadf909b9b39a8972e3750ce7698e4866c396cf2ad72", "86fa05f21451864569d3ce04ee1805b83bfb82f2cc33f2c6940bc36f05a663b7", "8768e1ba4618b0f62a5c4c90bbd74328864addfeb1b9be6904660301f3a711bd", "87b4a4726424a79f4f8c8c651afb6fc4ba9be8a6251128af45b436376f479e12", "8834f268f2745863f501de98aae8e4610a70cde4d975903bff2f386e1947aa68", "8a4b6acefe251f780b741330dcadca613225988ef82e895eb385fadcbf67831f", "8a7fe2ba8fc800b627ac17ad018951f9729b1ff761a101c7069794e7a08dc2ba", "8b1d44610f0f7d8836d239c4a6b49509dc00be7cd8a4f685d3a54832b2e23d6e", "8cb3fd7557cd5e68280673918ce98db63c9611bfb582a10fa80b4c4d7177136b", "8cd5478743c89419b43aeeb36fcc41a69592aa1f2d9223ed2090afefb3232655", "8d16ce1799eeb1bad924d1fed4c4b80e0a9b1536382a1e9fa241fc8703df0ad6", "8d414ef4ff137cf1932c33ab0237ab846cd9027f3d9051b3e4b6cf7995425859", "8e23ccde400e89522e9df9007fbf2e0b2b656bd093d1cd27eac74cb453264abd", "8f86521e89220f0be677465642cb318e59927166644fefbabae90f34d0b49972", "937f51feb69896671eaf897bb0b3833b62d2f44aae7a79c12ebc8fef58c67941", "93bec0ad2eed0ea33ee174685d176502ceaca8a98275056a318b8f3135581728", "940282deb68b7666843ffaca113047ed2a8322342763c0e38999acb1af651c2b", "94b131021875d91fba3554fbed4bff7698b87fb85d6ef2e007535682318b4f21", "94d1af260bb7184072847a3cd19ae93c2e58cb420ff6c5cfad8cbc98f0182a8b", "950633cfad8251680a9abf4509ad493d486881d2f432a4ad2aff4b14fa925a90", "956aaba90b668116d61e432ce4c7cc17c6dfc1c53b9c3dbc764c12ce38d7df46", "959936e1761357784e443fdca00fcecf40f9b7a89c448312edea826ed0935fef", "96c12c1a328bf10a943e33344596c82865bdca0227941c550076f262e752a124", "96f5ea9acc1e755779bb590daced5c438dae6a7810a0cddf433ad56efce55d8b", "970e4289f57e86ea8b86124cc5e9ba5b17f2bcf6358a156392e9a6bb4dea0254", "9740e433202701bae1c12e356462b375deb3fb401a80fac91d0ef339141686c5", "977dd120349b300feb5f2d1cf6080ed0a2c90c6775c1a9ad5d9290ec26e1a13c", "97982c2265daec6854ab313cd65da842d32a61f2fa2f4345142e9d004bfc8f34", "97c1a3e0df158bd3d64699e50b733bce6bc5859fc5165e992d4b63856f103a7a", "987dbb0b09393d22b4755e454ecd58518bd96e48b6d2f71e348cde88a290e273", "98913a5930908f4649f40d9b3bace553a357bf328dc294aa57324a5f3c62ed57", "98f333edc570533742ca4eb93d0328d410465ddc518ac5e65b568a1798cc2ebb", "99428a3da83e6c40a210aad7c2a141d4a7a1012a0ef386c0d29cf9c60281829a", "99e513c085726ea5902e3ad894172463848b8f9494b514d7f5915defb711c4b8", "9ad54c04d125ec464aef5221341e6da3f478c809ff2baad509de3ff2ec98105c", "9b014b32454c1c31f935ec2c649e6c01480677f41da492839754d0bf022f4905", "9b1474173232a8cd2478bf1e700a3db498de22a14dfb4bc175feea2c489358e0", "9bf838034d2cd02c9275a7ee8090486b3480ecb8b8640c83071a75ba3ec09d24", "9c4c76acd4e1244605a5ea411367a4ac7c6181e915b1537b30f2b687c69ce8e9", "a0574dd8fe1cc5d00e9cc3279cfbd16ddca0efa6b064c21134f2dc0afe01321b", "a14f218b43e7d9f70c252ceb521176a303b2b8ce0e6c165b32a8e2e5ff3218a5", "a52e9cfb1fed076d738d754415100fb1eea5c78da5b7a386be5ee8d02ed50d12", "a571d51774b8b87b20ea99792fd23b9ee332993db06c1de948251cbd4fe8bc51", "a7c7e9372b97439a786387bfa24bf39f273f795ab8748b01e0243cce931128ad", "aa9e9d73b08b6188c8d4979c12da5b24e49a6c335b5ca66395d0dc49f9123273", "ab0f0484e375c1ceb13fc1077ee0ddd172cb9fad21728a765d12aa87693d45ee", "ab949115d9c075f45a2d6ed12bd9bcc81bab60281242ebf394f5e6a14130cd9f", "ac3149b5dc6400c675293ac0365a9628b7265ae1f5d48c8bb5aa3738ac0d54e1", "ac6473af5dc0a8234cef717cdeb9c8acaad43a68ad96d2419badee605a57428d", "ad70fe528963bed40712b473188f04d1432a7ec5d79393108900890e281b0369", "ae8a44f78e5f2c5215cd49b9b4c94bebff9f47a25647aba914cde59e38a9e11c", "af435ae5ec6ddf5844529c275c8554ae6724535b9e0d2981c623858b7b6f39e2", "af4fcdf498723340b49b6e7f1f248aa42461b83ab747079e6589461a4e95199a", "afdd2bab91026daf5c70c01110ce69bfe5d4f353e63f39fb7d85618071442396", "b0885341edcd53823f305b152547980c3784ac0ad1d4d6ab86754ff1d3b08dce", "b200355a44239c5712d7e1c56392686cd72da8efbb112c4cde6b8e3b364f6391", "b4987754ff5808254f16dfee95512bf1d8e3e23676e5d2085f9281b71a4b10c5", "b5bf654dc9b2533126e10b6a6c88a790101034047e4d6fc3a443e6f992fec74f", "b79bf04203f8df3bc29f92e9d8a175f26116738eaeec4859e1a4c0b402e71ad4", "b9c54c7855121f7a5a5af3419c16b08b1c535ed897e9df12583951dcbace390e", "ba58a6e13d7b5b1b1c609f159b04dcb3f16245e9e854026c41406b0940b70ceb", "baabf738fa34565402028c3e152f3c9eb1a0b4f40774c2d05b85319280e8a247", "bb3c77fa3c8dcf80a9ef07771bc2b8bc5d325d8f869aad5c0fa8c2a84112fc9a", "bd43b0e1a16d388f7b69ac8c9a81c999a12955b559b3aa81209fe648d70c10b2", "c1a90647b05eb6b510a28ec51b0fbff55541135f50de494a591ecd966dcdc598", "c2bb6acb20ce915fb200e5530141f9ee5913e5a71d0c7f854e7b95a32186af34", "c3853dd9a1b84cecac6164a5c0b57f88be4f9e844ce2195bcc6d33aaee709ad7", "c559e8d5dd68dee21f11afd587730bee13ab06fe900feeb02799334fdfcfa776", "c5cd15fb9f1205c562583aebf24335746f8568517553297ce4f73387f7695eef", "c63caf9e2c56426e3575d07886d0f20173073af6deec3a8df4315647e3724391", "c652e910699e1d730934102205ea5128187fef766938cdbb1112eac2ffae3192", "c6a35e2ba5df9e82f686fb4a9d00aab196a5de862c5b31f506f2edb31a18d675", "c729746d5528c708d0e21d8841d43609bc88f0ddc2eb29c27abad80248c897d3", "c746b78cbb106f10d31db32ac330f9052baaf274be04ff43fb76c6e358db4bf0", "c7ac192d8e5d168fd5fd36399a677e729629c4e6b934af13cdca35d6ca9b786b", "c7e258abea5b1eb5b8a00e0d211de33d9a889199e96e2d0d424071d9b6eea8c0", "c89953912c75cb0b6ded00d973b4db32eb6e50f714ec4038e95babec7679a3ae", "c8acd50153deb062b23d26f36b4f805cd099ed5500b28c2939434a1f6b2b6319", "c8bc5ed8b7fcad88d27345aa8e469fa60349ccc3c22d48a2b40d88b5b61a5c46", "c964f63ac7093dd1a8f2e690cbe28fb6a32ccc46671c18620d6fb8819cebd72e", "ca46456976139678d12672adb044aa7e919f716753a7c7f6e806b43f40307da6", "cc268876d6280451541e3bd3d97a6f49b7a007d5b1d53dd18857008d269da7bd", "cc763248f3e77be6e6067b7a557a79031dfba08a2d4bdf1e896e32711d27785d", "cce57b85df1dccb4e9999ed1a4d5dd85c8fe5add63f96576ed17c2d22507b59e", "cd5278dc6b238934fceeac164a2d4e50526dddba11528132c6850ed56d0dfdc0", "cdbccc09c4784ca877e0f618de2399e1367f77049c10c4849081a4bfbf95e64b", "ce9d26f1bf53161a178c0d14fc6e18c07e4d68972fbc7c440bb2feb5e312a9bc", "cfe1eec064f964fd5f7accbc1c9682be9c96fe45a15a4d816c8bdb0042b9810d", "d1f920fa2469358f5e73a83b4683d7fd15be217183be3a295b7e1d9766171aa7", "d23169f2d2f9dbfc539c4b8b3f82885b68426e329f59413c6a3df9387e994d11", "d33d71da5a6497a61ce8bddef1357928ec87591df3117d877c430bc1b9f012dc", "d48c10f60f39fe6972a7b86a23a5ccca05c386ae0a8e7ee447df1fe528aca671", "d85b011c7828f1703888f92c9b1f4a24bce222bdafebcbc88f831cfab35a8e4a", "d8603ea8f85f1d2a3fd15ae759e86ce28ab8b0304b39a00c99ab7eed406a86da", "d8a35fea8192215de82d4065c885b84271761867848d86a6920cf6b93e49c835", "da634ec1bce2acf1bd93b73db48403dc287724d2286dda964bfc55b90613b230", "dc788a675f3297071d3d49cb0117ad5a6511602ba4822d87a78f635303197102", "de1d7371178ebaa51b3822a52ee67e2f356b24acd63bc09b051dfd05416946f0", "de2dfdfb3fe8d177215b2e7ed53e4b43dba742fa987fd5f2e5137b25dfe45571", "de46e617a1929ee5aad997a488e2d5297bf4ba5129c5d464cf6f735cd147b457", "e079605d269caa657ce485888c1685aa75cb0c65db58e5d3c3df278020461239", "e09a282b4f18c30666a1d2e35632986069735b654585fe3ee6b6539aa7e8a367", "e1280e8e18244f5d028ee7f9f1e9efe250c37bdc4cf2625a95e1af5cf137899c", "e3523304c7d75a11e4de60b1a0eb9a2c3cfff23ba0016295fd57aff08ba132a5", "e4b031cee96ffd3da4af0baf81b5c5066ed2d5a5dddaa4a872b6f7fc970d8eaa", "e553762efde45d407e26af39cd5b67bdf3ff0fba4454e411b0ef2014cdaec9d5", "e5834e9a83e5bd328219bbe60be8b7ccb6e62108904e6c4e34c5ee4da11c8d2a", "e5ceb490bc006ca4a1aa1256db285792b5599be8816e61dea8579bdcfc0a6bce", "e67d7a490d6b9626e7658ae633ddd875a69ce1c17b4bcf3d58b4bd9015311167", "e7106f016256327e155f87f31190d984e5501443a186334516cf1b12ca7befda", "ec2d974fb96ec981428df9093625ce772ebb47e500f670308b291910c79e4aa7", "ec62c37833972da49a075ee8883bc543a744d069f0769b1313129e9f10490571", "eca526b79bac4311a0767b40ea7acf1639a5db7c482b992da4d744e95808f360", "ecec7483a9666cabfd912d08aacc9a3cda22dd1027d036f29b8f756e983e995d", "ee91f9a1c102bd67858c059e145b23bceb92f589f3b0f033c9ce2ab0f171a378", "f16be1090990376a59932adc8e0ded49fa8b92db5756b4e902f60f55685fb3b6", "f215e1352d979c0c36aa3a4b8c8c46323aa14458cbb5d66d1c805f398f37dc38", "f2500ea6bfad906e27d5e8155b6379b93c11f6762558b17fb3a120e4318d0d5e", "f252effb1a2c1a32f2ae675059994e1c7d1c0083c75d629d3f23ebdd7b7668ee", "f39e6b929348215c89289fe267f6eeb20227e6232baeb65015e09aa1a89920b4", "f51d6d7befe5c9a2565e52ac7ec8ae77c00600e1f4e746c74e38cf56fdd37890", "f64f61b21207012b750b79c73f68b0ba7a1be1fac3a2a178eabe7bcbfa4431f0", "f65626d3c764ec5f9a683d3bb59a3c014c8fd917f8ed4d7da13153cd8d0d39b3", "f6e712366fc00cd7e683eb3b40e5363aa96b598369196c834404dc286cf9c308", "f7a08ae08bf23f7acc4655dc3c36c0c89ff5383800ccd50f6fbfbc6a8d5b6362", "f7f295775722f7a69da473e80b4019b0fc7e64903391a920f0adc0f3ff93ffab", "fa2faaf386bf3c69309214e27fe018604b91910a6569cf15f219d2b4ad6846c5", "fb649652543b515c3a512fae7de342e7f9711ec9cd0e343b86041f1543d7d351", "fbeaac50a5f17092481cd931341762445e69d9d8fa2d6fe698da914f0103290b", "fd07a9afe46fa8b7ed71b7ec45a4dfbd7c16e3243ae448fcbbb411731a8de33c", "ff707e6a082fd9d99b3c8dd75289248c6cfb6c6ee3523a795e1d7a26f00e0ac5"]}""")
NAME = SPEC["name"]
FILES = ["README.md", "results.json", "identity.json", "catalogue_entries.json", "manifest.json", "verification_summary.json", "verify.py"]
PINNED = ["README.md", "results.json", "identity.json", "catalogue_entries.json", "verify.py"]
CHARTS = ["exp|mu=mt", "raw|mu=mt", "exp|mu2=1", "raw|mu2=1"]
ORDERS = list(range(-8, 2))
ENTRY_KEYS = ["im", "numerical_zero", "re", "route_AB", "u_abs", "u_abs_6sf"]
POLES = {-3, -2, -1}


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
    need(r["producer_model"] == "GPT 6.3 Astra" and r["reviewer_models"] == ["Claude Opus 5.5"], "credits")
    need(r["credits"]["producer"].startswith("GPT 6.3 Astra"), "producer credit")
    need(r["credits"]["independent_cross_model_certification"].startswith("Claude Opus 5.5"), "certifier credit")
    need(r["credits"]["cross_model_parity"] == SPEC["parity"], "cross-model parity record")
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
    need(len(wh) == 5 and len(SPEC["withheld_key_sha256"]) == 5, "withheld pin count")
    need(r["withheld"]["display_names"] == SPEC["withheld_names"], "withheld list altered")
    need(r["withheld"]["key_sha256"] == SPEC["withheld_key_sha256"], "withheld key digests altered")
    hk = set(SPEC["withheld_key_sha256"])
    for n in ("results.json", "identity.json", "catalogue_entries.json"):
        recs = []
        def walk(o):
            if isinstance(o, dict):
                if "display_name" in o or "stable_id" in o or "partner_graph" in o:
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
            if "partner_stable_id" in o:
                need(sha((o["partner_stable_id"] + "|" + o["partner_cell"]).encode()) not in hk, "withheld stable key as a partner in " + n)
    txt = b"".join(F[n] for n in PINNED if n != "verify.py")
    for sid in re.findall(rb"[0-9a-f]{32}", txt):
        for cell in SPEC["cells_all"]:
            need(sha(sid + b"|" + cell.encode()) not in hk, "withheld stable ID printed")
    for g in graphs(r):
        need(g["display_name"] not in wh, "withheld graph carries values: " + g["display_name"])
    vd = set(SPEC["withheld_value_sha256"])
    for g in graphs(r):
        for ch in CHARTS:
            for o in ORDERS:
                e = g["values"][ch][str(o)]
                for p in ("re", "im"):
                    need(sha((ch + "|" + str(o) + "|" + p + "|" + e[p]).encode()) not in vd or [g["display_name"], ch, o, p] in SPEC["withheld_shared_components"],
                         "a value component of a withheld graph is printed: %s %s eps^%d %s" % (g["display_name"], ch, o, p))


def c_labels(F, ctx):
    r = J(F, "results.json")
    need(r["standing_labels"] == SPEC["standing_labels"] and len(SPEC["standing_labels"]) == 7, "the seven required standing labels are not verbatim")
    d = r["disclosures"]
    need(d["intra_batch_pairs"] == SPEC["intra_batch_pairs"], "certified intra-batch pair disclosure altered")
    need(sum(1 for p in d["intra_batch_pairs"] if p["kind"] == "identical_orientation") == 10 and sum(1 for p in d["intra_batch_pairs"] if p["kind"] == "crossing_pole_only") == 4, "10 + 4 intra-batch pairs")
    need(d["fourteen_digit_tadpole_bubble_fits"] == SPEC["fourteen"] and len(SPEC["fourteen"]["keys"]) == 3, "14-digit tadpole x bubble label")
    need(d["symanzik_master_reuse"] == SPEC["symanzik"], "Symanzik master reuse provenance")
    need(d["u_abs_rule"] == SPEC["u_abs_rule"], "u_abs rule text")
    readme = F["README.md"].decode()
    for s_ in SPEC["readme_must_contain"]:
        need(s_ in readme, "README lacks required text: " + s_[:40])
    for lab in SPEC["standing_labels"]:
        need(lab in readme, "README lacks a standing label")
    for g in graphs(r):
        need(g["disposition"] == "release-with-label", "disposition " + g["display_name"])
        need(g["uses_fourteen_digit_fit"] == (g["display_name"] in SPEC["fourteen"]["consumers_in_package"]), "14-digit fit flag " + g["display_name"])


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
                for p in ("re", "im", "u_abs", "u_abs_6sf", "route_AB"):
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
                u, u6 = Dm(e["u_abs"]), Dm(e["u_abs_6sf"])
                if u6 == 0:
                    ok = u == 0
                else:
                    ok = u == ceil3(u6) and u >= u6 and len(e["u_abs"].split("e")[0].replace(".", "").replace("-", "")) == 3
                bad += not ok
    need(n == 40 * SPEC["count"], "entry count")
    need(bad == 0, "%d u_abs entries are not the outward 3-significant-digit ceiling of the 6-digit outward print" % bad)
    need(SPEC["u_abs_sha256"] == sha(canon([[g["display_name"], ch, o, g["values"][ch][str(o)]["u_abs"], g["values"][ch][str(o)]["numerical_zero"]]
                                            for g in graphs(J(F, "results.json")) for ch in CHARTS for o in ORDERS])), "u_abs / zero flags differ from the certified table pinned in verify.py")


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
                if not e["numerical_zero"]:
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
    for x, y in itertools.combinations(sorted(sig, key=lambda s_: int(s_[1:])), 2):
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
    need([p["graphs"] for p in r["identical_orientation_pairs"]] == ident, "identical pairs not disclosed")
    need(shared == SPEC["shared_pairs"], "shared-pole pairs recomputed from the values differ from the pin")
    need([[p["graphs"][0], p["graphs"][1], p["components"]] for p in r["shared_pole_pairs"]] == shared, "shared-pole pairs not disclosed")
    for s_ in shared:
        need(all(int(c.split()[0]) in POLES for c in s_[2]), "shared value beyond the poles: %s/%s" % (s_[0], s_[1]))
    sid = {g["display_name"]: g["stable_id"] for g in graphs(r)}
    for x, y in ident:
        need(sid[x] != sid[y], "identical-orientation pair deduplicated: %s/%s" % (x, y))
    names = set(sid)
    for p in r["disclosures"]["intra_batch_pairs"]:
        if set(p["pair"]) <= names:
            k = sorted(p["pair"], key=lambda s_: int(s_[1:]))
            if p["kind"] == "identical_orientation":
                need(k in ident, "certified identical pair not reproduced: %s/%s" % tuple(k))
            else:
                need(any(s_[:2] == k for s_ in shared), "certified crossing pair not reproduced: %s/%s" % tuple(k))
    need(r["shared_poles_with_withheld"] == SPEC["shared_with_withheld"], "withheld shared-pole disclosure")


def c_allow(F, ctx):
    r = J(F, "results.json")
    al = r["pole_partner_allow_list"]
    need(sha(canon(al)) == SPEC["allow_sha256"], "allow-list digest differs from the pin (certified allow-list)")
    if SPEC["kind"] == "zero-overlap":
        need(al == {}, "a zero-overlap package carries no allow-list")
        return
    names = [g["display_name"] for g in graphs(r)]
    need(sorted(al) == sorted(names), "allow-list graph set != package graph set")
    for n, d in al.items():
        need(d["pole_orders"] and set(d["pole_orders"]) <= POLES, "allow-list admits a finite or unknown order for " + n)
        need(d["partners"], "empty partner list " + n)
        need({p["order"] for p in d["partners"]} == set(d["pole_orders"]), "partner orders != pole orders " + n)
        for p in d["partners"]:
            need(p["order"] in POLES, "allow-list partner at a finite order for " + n)
            need(re.fullmatch(r"[0-9a-f]{32}", p["partner_stable_id"]) is not None, "partner stable ID " + n)
            need(p["partner_cell"] in SPEC["cells_all"], "partner cell " + n)
            need(set(p["parts"]) <= {"re", "im"} and p["parts"], "partner parts " + n)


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
    """allow_files: {display_name: {rel path: [pole orders]}} for certified real pole partners (eps^-3..eps^-1 only)"""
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
            if o in POLES and o in allow_files.get(g, {}).get(rel, []):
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


def _first_entry(r, pred):
    for g in graphs(r):
        for ch in CHARTS:
            for o in ORDERS:
                e = g["values"][ch][str(o)]
                if pred(e, o):
                    return e
    raise Fail("no entry for control")


def nc_u_abs_shrink(r):
    e = _first_entry(r, lambda e, o: Dm(e["u_abs"]) > 0); e["u_abs"] = "%.2e" % (Dm(e["u_abs"]) * Dm("0.9"))


def nc_u_abs_round_nearest(r):
    e = _first_entry(r, lambda e, o: Dm(e["u_abs_6sf"]) != 0 and ceil3(Dm(e["u_abs_6sf"])) != Dm("%.2e" % Dm(e["u_abs_6sf"])))
    e["u_abs"] = "%.2e" % Dm(e["u_abs_6sf"])


def nc_u_abs_6sf_reused(r):
    e = _first_entry(r, lambda e, o: Dm(e["u_abs_6sf"]) != Dm(e["u_abs"]))
    e["u_abs"] = e["u_abs_6sf"]


def nc_u_abs_raised(r):
    """u_abs widened (still outward-looking) and its 6-digit print raised to match: only the pinned certified table catches it"""
    e = _first_entry(r, lambda e, o: Dm(e["u_abs"]) > 0 and not e["numerical_zero"])
    u = Dm(e["u_abs"]) * 2
    e["u_abs"] = "%.2e" % u; e["u_abs_6sf"] = "%.5e" % u


def nc_zero_flag(r):
    e = _entry(r); e["numerical_zero"] = not e["numerical_zero"]


def nc_high_pole(r):
    for g in graphs(r):
        for ch in CHARTS:
            e = g["values"][ch]["-6"]
            e["re"] = "1.5e-3"; e["numerical_zero"] = False
            return


def nc_transport(r):
    e = _entry(r, ch="raw|mu2=1"); v = Dm(e["re"]); e["re"] = str(v + v * Dm("1e-120"))


def nc_mu_scale_swap(r):
    g = graphs(r)[0]
    g["values"]["exp|mu2=1"], g["values"]["raw|mu2=1"] = g["values"]["raw|mu2=1"], g["values"]["exp|mu2=1"]


def nc_order_missing(r):
    del graphs(r)[0]["values"]["exp|mu=mt"]["1"]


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


def nc_withheld_digest(r):
    r["withheld"]["key_sha256"] = r["withheld"]["key_sha256"][1:]


def nc_label_removed(r):
    r["standing_labels"] = r["standing_labels"][:-1]


def nc_intra_pair_dropped(r):
    r["disclosures"]["intra_batch_pairs"] = r["disclosures"]["intra_batch_pairs"][1:]


def nc_fourteen(r):
    r["disclosures"]["fourteen_digit_tadpole_bubble_fits"]["keys"] = r["disclosures"]["fourteen_digit_tadpole_bubble_fits"]["keys"][:2]


def nc_symanzik(r):
    r["disclosures"]["symanzik_master_reuse"]["bank_masters_checked"] += 1


def nc_parity(r):
    r["credits"]["cross_model_parity"]["front_b_reference"]["max_pull"] = "6.9e-9"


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


def nc_withheld_shared_hidden(r):
    if r["shared_poles_with_withheld"]:
        r["shared_poles_with_withheld"] = []
    else:
        r["shared_poles_with_withheld"] = [{"released": graphs(r)[0]["display_name"], "withheld_display_name": SPEC["withheld_names"][0], "components": ["-2 re"]}]


_FAKE = {"order": 0, "partner_graph": "D0001", "partner_stable_id": "0" * 32, "partner_cell": "gg-two_loop_born-1", "parts": ["re"],
         "partner_integral_family": None, "partner_dashboard_status": "complete", "partner_id_source": "control", "files": [], "charts": [],
         "match_k_max": 16, "max_agreement_digits": "20.00", "sign": "same"}


def nc_allow_finite(r):
    al = r["pole_partner_allow_list"]
    if SPEC["kind"] == "zero-overlap":
        r["pole_partner_allow_list"] = {graphs(r)[0]["display_name"]: {"pole_orders": [0], "partners": [dict(_FAKE)]}}
    else:
        k = sorted(al)[0]
        al[k]["pole_orders"] = sorted(al[k]["pole_orders"] + [0]); al[k]["partners"].append(dict(_FAKE))


def nc_allow_plus1(r):
    al = r["pole_partner_allow_list"]
    if SPEC["kind"] == "zero-overlap":
        r["pole_partner_allow_list"] = {graphs(r)[0]["display_name"]: {"pole_orders": [1], "partners": [dict(_FAKE, order=1)]}}
    else:
        k = sorted(al)[-1]
        al[k]["partners"][0]["order"] = 1


def nc_allow_partner_removed(r):
    al = r["pole_partner_allow_list"]
    if SPEC["kind"] == "zero-overlap":
        r["pole_partner_allow_list"] = {"D0000": {"pole_orders": [-2], "partners": []}}
    else:
        k = sorted(al)[0]
        al[k]["partners"] = al[k]["partners"][1:] or [dict(_FAKE, order=-2)]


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


def nc_hygiene_trailer(F):
    F["README.md"] = F["README.md"] + ("\n" + _j("Co-Auth", "ored-By") + ": someone\n").encode(); repin(F)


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
    ("u_abs_6sf_reused", "one u_abs replaced by the 6-digit print", "u_abs_outward_rounding", mut_results(nc_u_abs_6sf_reused)),
    ("u_abs_table_altered", "one u_abs and its 6-digit print doubled consistently", "u_abs_outward_rounding", mut_results(nc_u_abs_raised)),
    ("zero_flag_flip", "one numerical_zero flag inverted", "zero_flags_and_pole_structure", mut_results(nc_zero_flag)),
    ("high_pole_nonzero", "an eps^-6 entry made significant", "zero_flags_and_pole_structure", mut_results(nc_high_pole)),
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
    ("withheld_digest_dropped", "one withheld key digest dropped", "withheld_excluded", mut_results(nc_withheld_digest)),
    ("standing_label_removed", "one required standing label removed", "labels_and_disclosures", mut_results(nc_label_removed)),
    ("readme_label_removed", "one standing label removed from the README", "labels_and_disclosures", nc_readme_label),
    ("intra_batch_pair_dropped", "one certified intra-batch pair dropped from the disclosure", "labels_and_disclosures", mut_results(nc_intra_pair_dropped)),
    ("fourteen_digit_label_shortened", "the 14-digit tadpole x bubble key list shortened", "labels_and_disclosures", mut_results(nc_fourteen)),
    ("symanzik_provenance_altered", "bank master count altered", "labels_and_disclosures", mut_results(nc_symanzik)),
    ("parity_record_altered", "a cross-model parity pull altered", "schema", mut_results(nc_parity)),
    ("orientation_pair_deduplicated", "one identical-orientation pair given a single stable ID", "orientation_and_shared_pole_pairs", mut_results(nc_pair_dedup)),
    ("orientation_pair_undisclosed", "one identical-orientation pair dropped from the disclosure", "orientation_and_shared_pole_pairs", mut_results(nc_pair_undisclosed)),
    ("shared_pole_undisclosed", "one shared-pole pair dropped from the disclosure", "orientation_and_shared_pole_pairs", mut_results(nc_shared_pole_hidden)),
    ("withheld_shared_pole_altered", "the shared-pole-with-withheld disclosure altered", "orientation_and_shared_pole_pairs", mut_results(nc_withheld_shared_hidden)),
    ("allow_list_finite_order", "a finite eps^0 partner added to the allow-list", "pole_partner_allow_list", mut_results(nc_allow_finite)),
    ("allow_list_eps_plus1", "an allow-list partner moved to eps^+1", "pole_partner_allow_list", mut_results(nc_allow_plus1)),
    ("allow_list_partner_removed", "a pole partner removed from the allow-list", "pole_partner_allow_list", mut_results(nc_allow_partner_removed)),
    ("dashboard_count_altered", "public two-loop count after the move altered", "identity_and_counts", mut_json("catalogue_entries.json", nc_dashboard_count)),
    ("base_status_altered", "a base-revision status set to complete", "identity_and_counts", mut_json("identity.json", nc_identity_status)),
    ("guard_uncited_finite_copy", "an uncited table copies an eps^0 value", "repository_guard", _guard_copy(0)),
    ("guard_uncited_pole_copy", "an uncited, non-allow-listed table copies an eps^-2 value", "repository_guard", _guard_copy(-2)),
    ("guard_keyed_record", "another table holds a value record under a key of this package", "repository_guard", _guard_keyed),
    ("hygiene_at_char", "a contact address added to the README", "hygiene", nc_hygiene_char),
    ("hygiene_local_path", "a local path added to the README", "hygiene", nc_hygiene_path),
    ("hygiene_uppercase_tag", "a bare uppercase worker tag added to the README", "hygiene", nc_hygiene_tag),
    ("hygiene_trailer", "a commit trailer line added to the README", "hygiene", nc_hygiene_trailer),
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
        "producer_model": "GPT 6.3 Astra",
        "reviewer_models": ["Claude Opus 5.5"],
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
