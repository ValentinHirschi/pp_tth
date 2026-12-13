#!/usr/bin/env python3
"""Offline verifier for benchmarks/m292c53ee32-final23-gg-nl0 (Python standard library only).

The final 23 gg n_l^0 graphs of the two-loop integral family M292c53ee32 (b46), cell gg-two_loop_born-0, archived 500 GeV
event, all released with label after an independent review. Keyed strictly by (stable_id, gg-two_loop_born-0).

    python3 -B verify.py            run every check and negative control; verification_summary.json must regenerate byte for byte
    python3 -B verify.py --write    (re)write MANIFEST.sha256 and verification_summary.json (refuses if any check fails)

What is checked (standard library only, no network):
  * MANIFEST.sha256, the input pins in manifest.json (producer and review records, public bank, conventions) and the pinned
    sha256 of the non-public direct-chart T1 master file, which is NOT shipped; the 23 gzipped exact coefficient files
    decompress byte-identically to the producer files pinned by sha256; every values block equals the producer's (digest map);
  * exact coefficients: every one of the 1,022 (row, order) Laurent coefficients is a reduced exact rational, orders lie in
    eps^-4..eps^0, master rows equal results.json rows_used, routes are bank/direct only (0 T2/ZT2 rows), and all 74 root
    radicands are recomputed exactly from the public root formulas at the archived chart (bank route) or at its t <-> tbar
    relabelled chart (legs 3,2,1,4,5; direct route);
  * the 4 chart convention transforms raw/exp x (mu = m_t, mu^2 = 1 GeV^2) on all 460 entries (value and second component)
    against the rigorous print-rounding bound of the 45-digit published decimals, the propagated master bounds, the released
    uncertainty rule u_release = max(u_propagated, 2e-15 x max(|value|, |second|)), compatible_with_zero, and every
    quantitative label disclosure (328 nonzero, 92 exact zero, 40 numerical cancellations, floor margins);
  * identity: composite (stable_id, gg-two_loop_born-0) keys, the 11 cross-cell display-name clashes, the 23 generator label
    offsets, new_graph_count = 23, dashboard counts 2,228 -> 2,251 / 4,482, 1,372 -> 1,395 / 3,313, 333 + 23 = 356/356
    family closure, D0937 and D0939 untouched; 0 D0 vacuous-sector words and 0 T2/ZT2 rows;
  * the 6 review labels verbatim (sha256), dispositions, catalogue rows, privacy of every file (two scanners);
  * when the prior packages (batchB, batchA-bank, batchA-T2, batchC of M292c53ee32 and mcd5435b3bd-40-gg-nl0) sit next to
    this one: their pinned identity files, 0 key overlap, prior M292c53ee32 keys complete at the snapshot, 333 + 23 = 356/356
    (reported on stdout only, so verification_summary.json is identical with and without them);
  * negative controls: each tampering must be detected.
Privacy checks compare sha256 digests or split literals only: this file holds no private word, path or label in plain text.
"""
import copy
import gzip
import hashlib
import json
import os
import re
import sys
from decimal import Decimal as Dec, getcontext
from fractions import Fraction as Fr

getcontext().prec = 120
HERE = os.path.dirname(os.path.abspath(__file__))
NAME = "m292c53ee32-final23-gg-nl0"
PKG = "benchmarks/" + NAME
CELL = "gg-two_loop_born-0"
OTHER_CELL = "gg-two_loop_born-1"
CHARTS = ["raw|mu=mt", "exp|mu=mt", "raw|mu2=1", "exp|mu2=1"]
ORD = ["-4", "-3", "-2", "-1", "0"]
FIELDS = ["value_2ImS", "second_minus2ReS", "master_bound", "rounding_bound", "u_propagated", "u_release", "u_sum_with_binary64_floor",
          "compatible_with_zero", "complete"]
M_T = Fr(3048725841497293, 17592186044416)          # binary64(173.3)
NEW = 23
PER_CHART = {"m292_beam": 3, "m292_heavy": 20}
DISPOSITIONS = {"release": 0, "release-with-label": 23, "withhold": 0}
MOVE = "not_started -> complete (release with label)"
COUNTS_BEFORE, COUNTS_AFTER = [2228, 4482], [2251, 4482]
CELL_BEFORE, CELL_AFTER = [1372, 3313], [1395, 3313]
FAMILY_BY_CELL = {"gg-two_loop_born-1": {"complete": 80}, "gg-two_loop_born-0": {"complete": 195, "not_started": 23},
                  "qqbar-two_loop_born-0": {"complete": 58}}
BASE_REVISION = "3ead5b4e6af7ffe232bc30d507c43bfecafd7d6b"
DIRECT_T1_SHA = "699dbc61896c9c798e7e7a0cbaf5f30498a0610f9460665927dacb31a0b47da3"
COEFF_ENTRIES, ROOT_ROWS, ROOT_VALUES = 1022, 74, 10
UNTOUCHED = {"D0937": ["143bbcb9f2ad0e53fb245c9052af7f12", "9c3ea7907140e0a1bf78134d2919657a"],
             "D0939": ["b1c05dec4cdd5f0b496bae8a1b28bed2", "93d3e33e72a58a17083dcf44f8afdd64"]}
PRIOR_IDENTITY = {
    "gg-nl0-m292-b46-batchB/fixtures/identity.json": ("f9a1fa76aa2f75ae865ad309e0c751fa059807a21aa276687a84308a09b36756", 23, True),
    "m292c53ee32-b46-batchA-bank/fixtures/identity.json": ("c82351c67acc05f7f0d09325294e6002bb3dfba4faa2ec419eb296e19036ed34", 94, True),
    "m292c53ee32-b46-batchA-T2/fixtures/identity.json": ("f3173008e441dbb72e599b2f466db51fed14a102614a568510e5b22f96fe7671", 96, True),
    "m292c53ee32-b46-batchC/fixtures/identity.json": ("efe859c2d7568a7aa52e965411eac8e3c41492085924248c9c9db483c96acffb", 96, True),
    "mcd5435b3bd-40-gg-nl0/identity.json": ("10e64e4273c77317a7271a446f8cc16cd1e29211ff1a7cbe3083fbe8f27bb239", 40, False),
}
CONVENTIONS_REL = "../t1-family-born-values/fixtures/conventions.json"
CONVENTIONS_SHA = "061c505453fc0b3fbe954bd19fe0be4d227f316dcb194710f2717db7ffe9f679"
# archived chart (v12, v23, v34, v45, v15, mTsq, qsq) in units of m_t^2 and the public root formulas used by these 23 graphs
# (benchmarks/t1-family-born-values/fixtures/conventions.json, transcribed from the arXiv:2312.08131v2 ancillary)
CHART = ["8868482874175525/4503599627370496", "7882212199191197/4503599627370496", "-6215252534647353/2251799813685248",
         "2343056035488559/281474976710656", "-8401556073671169/2251799813685248", "1", "2343056035488559/4503599627370496"]
ROOTS = {
    "sqrtG1": "-4*mTsq*qsq + v12**2",
    "sqrtG2": "-4*mTsq*qsq + v23**2",
    "sqrtG3": "-4*mTsq*v45 + (qsq + v23 - v45)**2",
    "sqrtG4": "-4*mTsq*v45 + (qsq + v12 - v45)**2",
    "sqrtG5": "-4*qsq*(mTsq + v34) + (qsq - v15 + v34)**2",
    "sqrtD5": "qsq**4 + 2*qsq**3*(v12 - v15 + v23 - v34 - v45) + qsq**2*(4*mTsq*v45 + v12**2 - 2*v12*(2*v15 - 2*v23 + v34 + v45) + v15**2 + 2*v15*(-v23 + v34 + 2*v45) + v23**2 - 4*v23*v34 - 2*v23*v45 + v34**2 + 4*v34*v45 + v45**2) + 2*qsq*(v12**2*(-v15 + v23) + v12*(v15**2 - 2*v15*v23 + v15*v34 + v23**2 - 2*v23*v34 + v45*(2*mTsq + 2*v15 - v23 + v34)) - v15**2*v45 + v15*(v23*(v34 + v45) - v45**2) - (v23 - v45)*(-2*mTsq*v45 + v23*v34 - v34*(v34 + v45))) + v45**2*(v15 - v34)**2 + v45*(-4*mTsq*(v12 + v15 - v34)*(v15 - v23 - v34) + 2*v12*(-v15**2 + v15*(v23 + v34) + v23*v34) + 2*v23*v34*(v15 - v34)) + (v12*(v15 - v23) + v23*v34)**2",
    "sqrtC1": "qsq*(-4*mTsq + qsq)",
    "sqrtC2": "(-qsq*v45 + (qsq + v12)*(qsq + v23))*(-v45*(-4*mTsq + qsq) + (qsq + v12)*(qsq + v23))",
    "sqrtR2": "qsq*v45**2*(-4*mTsq + qsq) - v45*(2*qsq + 2*v23)*(-2*mTsq*(v12 + v15 - v34) + qsq**2 + qsq*(-2*mTsq + v12 - v34)) + (qsq + v23)**2*(qsq + v12 - v34)**2",
    "sqrtR3": "qsq*v45**2*(-4*mTsq + qsq) - v45*(2*qsq + 2*v12)*(-2*mTsq*v34 + (-2*mTsq + qsq)*(qsq - v15 + v23)) + (qsq + v12)**2*(qsq - v15 + v23)**2",
}
DIRECT_LEGS = (3, 2, 1, 4, 5)      # direct-chart T1 rows: the archived event with t and tbar exchanged
# ---------------------------------------------------------------- pins written by the release steward
PIN_GRAPHS = {
 "06955e736b67acddb944082f2fcbc262": [
  "D1889",
  "m292_heavy",
  "4e1d29f6d82e00c79e1892c219886b8e2609ae8b93d376b04f61ba5b9d2d47b2",
  "D1525"
 ],
 "091b4724e5a0ef77cf30d9ba8e6849b0": [
  "D1869",
  "m292_heavy",
  "32b41b2232b7fedff210b0bb21afbdba0531cd01e73517027f8bcbe3d0967a04",
  "D1505"
 ],
 "1b0448edf3b5115152c3de42197e0318": [
  "D0956",
  "m292_heavy",
  "3a75831cc04377cecc24af9111c166e493e0de4abb723fe6b3f5146f711bd74b",
  "D0852"
 ],
 "27e1c0eb778df17b2d1fb986facdb848": [
  "D1923",
  "m292_heavy",
  "10baaca5698231e5f7735fcc7d4a8d297b5b29da619dc6ee0e62edf98641a331",
  "D1559"
 ],
 "4a7b0ce513a987cfb897815740120220": [
  "D1922",
  "m292_heavy",
  "b825876269498244935563cf3bb02723202c7ed29f48b589ca2a62dff877f233",
  "D1558"
 ],
 "4aae3a66b2047f793af075200b2ec492": [
  "D3502",
  "m292_heavy",
  "ca0a6be073ae9a557ecf876e551cd76b0da19c2228dad7ca9c7e55ecd46bae8f",
  "D2530"
 ],
 "4c619d8ce016ecff12487ecd2edea366": [
  "D0968",
  "m292_beam",
  "313d0b7d02c55c63b6fca39e33304cfea9435c3b7d8db745f479ddfc2154b529",
  "D0864"
 ],
 "517b6db616c55cf16bec8db2e6c1582c": [
  "D0938",
  "m292_heavy",
  "ba60cd2789f4c8ddf76f1d27826c4fc3bff2a79b45bc878b47a67e2719a088b7",
  "D0834"
 ],
 "5b650464947801f56a72a54bd12c66ee": [
  "D3498",
  "m292_heavy",
  "b6aa98f471f00dd70e014ab15ba1b92b90b36293fb73a04e0b3f9a29776bee6b",
  "D2526"
 ],
 "5d265982cec1ca6fbe349f55f0f5eb7e": [
  "D0930",
  "m292_heavy",
  "8364671a1f955497fb4a5a4d89bac2ba3dd2d15aaeb616aa2cd14967bff1bb74",
  "D0826"
 ],
 "6fa4ce61e6d9f725cffdcbb39027e988": [
  "D0964",
  "m292_beam",
  "cfd7ceced09fe1a87e9468757e41b0bccf1ae6039f91c0a0798b51432dee26ef",
  "D0860"
 ],
 "8ddd2a3968ddfc0546bc5cbb2e7bc070": [
  "D0962",
  "m292_heavy",
  "c88e70ea4c846868460aa0be71ea46506b1c378f79e52bb1a66beebeb12fdf75",
  "D0858"
 ],
 "98493ad597bfa66f4dc21cc186ab14c2": [
  "D0924",
  "m292_heavy",
  "5c88ae8f61ee31a704547472d4c5e19672bffc1c3b8131f0f03587e58decb0c4",
  "D0820"
 ],
 "a21cf1c14167f7916e9a9cba4067f894": [
  "D0936",
  "m292_heavy",
  "7d979d17c9e60a4a6737fdf3af8b95002446c23b653a6f8336332a39e29600f0",
  "D0832"
 ],
 "a779f30aeed82003ba5ecabefdd465ca": [
  "D0928",
  "m292_heavy",
  "2355648c4bf6c57debf05574226acd18e1592aa77d172062ae54658f2fea68fb",
  "D0824"
 ],
 "ca4e53c64b29b14596b5bc0cb63c2c14": [
  "D0954",
  "m292_beam",
  "e68ca1e6bacfbf1f1ea529c78086b8166993b0988e3e9d33ef3b4834584b1542",
  "D0850"
 ],
 "cbad55e6c13118e56a81ebb64217b2be": [
  "D3499",
  "m292_heavy",
  "f60dd6bc840b8c6d15d65bb9f190c1aaaad2f208123b3279c1be7e6638ab3715",
  "D2527"
 ],
 "d06e3cce447f300f127de8a0fb265c4a": [
  "D0922",
  "m292_heavy",
  "f1089b85d4370934c00856aaa4773126bbc1043a028518be22c0b5ec90262938",
  "D0818"
 ],
 "d080d2f74d2a3b3302d188755659ada0": [
  "D1927",
  "m292_heavy",
  "2a16fd9aafca2fe00ba93ef13f8259c1cecfa8b76ae7c4aa71ab3c2448302d43",
  "D1563"
 ],
 "d6353f3b909a07a7d94cea67299d5464": [
  "D1870",
  "m292_heavy",
  "8fff3ad89fc3c800b32026cdeb2da4c618f9b09667b4e66e2252dcba65fccade",
  "D1506"
 ],
 "e30b11e2f635930bc6db9a1c8356978c": [
  "D1928",
  "m292_heavy",
  "52037019923325cf62a40278aea4703a55c264bb1a2378d9dda1e60a2b784e22",
  "D1564"
 ],
 "ecbdb13e420d57338f729ad92278e1f8": [
  "D1872",
  "m292_heavy",
  "d5ec878556b2640961f477b94c8edd43ae32af27b7e495cf4fe6090ff68c4ef5",
  "D1508"
 ],
 "f2273fbfa486f6bb360082d6ba671eba": [
  "D0970",
  "m292_heavy",
  "a208ea4c81be2eb4795fd41d252b7bf96cadb73dcea9c92fcc829a986b8d687c",
  "D0866"
 ]
}   # stable_id: [display name, chart, sha256 of the decompressed coefficient file, generator label]
VALUES_SET_SHA = "bd482ecfd804dcf0688ae4a1cb349719baccbce5bef98f693d81c136864754e0"   # sha256 of the canonical per-graph values digest map (producer record)
LABEL_SET_SHA = "f874666361a7a59b2185251bc0be842dd6803270248b6b58ad05ddcdc1b0791e"   # sha256 of the canonical review release_ruling.required_label_set
LABEL_SHA = [
 "28c92d364adaeecd8bc8a06724469ac892a84557bdd474217aa9128e03ec29de",
 "afd0d2f9cc7cc000b0001cd3833f3f7c93cca2fb4b2ef344059429bf3bfb73d8",
 "e0a97a521c924618bf115e127a4f6a5a712c020db7e3aed9b5b8ccbd82ade32c",
 "193cf040f6e7a7816005fea5157ba9ab5787b612b29ec6495ed7b976fe00b36e",
 "6b1c4c5b52fb1e485894ec0d47fab897fbaea30cd7848f7df5d744cb22e4c786",
 "c485ddf6a8944f231f77bbc4bf47123cb2c2cd503ccaa20acecefb8818603c3e"
]
CLASHES = {
 "D0922": [
  "d06e3cce447f300f127de8a0fb265c4a",
  "595a1cc2e93701ca53525f459a43257b"
 ],
 "D0928": [
  "a779f30aeed82003ba5ecabefdd465ca",
  "53e38b59a74ec7cc3e531ef479ab6529"
 ],
 "D0930": [
  "5d265982cec1ca6fbe349f55f0f5eb7e",
  "a8e62a925dfc98eefc12c5e0cb810783"
 ],
 "D0936": [
  "a21cf1c14167f7916e9a9cba4067f894",
  "4dbcee7904ba33e77d7ae9513a15d880"
 ],
 "D0938": [
  "517b6db616c55cf16bec8db2e6c1582c",
  "c7fcfef6d831c71dd760f7f6d1aba5ee"
 ],
 "D0954": [
  "ca4e53c64b29b14596b5bc0cb63c2c14",
  "a1ce2b0433cc0a30d2bd34e5272fff19"
 ],
 "D0956": [
  "1b0448edf3b5115152c3de42197e0318",
  "763d05e232c3cc58fc0018e48ce707dd"
 ],
 "D0962": [
  "8ddd2a3968ddfc0546bc5cbb2e7bc070",
  "08d4fdbe2f35d933f4863a3824ab5726"
 ],
 "D0964": [
  "6fa4ce61e6d9f725cffdcbb39027e988",
  "a05dfa0050d1a61c682759ae101862c1"
 ],
 "D0968": [
  "4c619d8ce016ecff12487ecd2edea366",
  "59083c57ffa5ef2832bb2d1a05deca99"
 ],
 "D0970": [
  "f2273fbfa486f6bb360082d6ba671eba",
  "54116e5167fbc5d4883b6527140fb8e9"
 ]
}   # display name: [this package (gg-two_loop_born-0), other graph (gg-two_loop_born-1)]
M292_ROWS_SHA = "3205523dbe068e260bb33c07c9c2eae12499069f958bcd89209bb45ef6bb357d"   # sha256 of the canonical 356 M292c53ee32 dashboard rows at the base revision
PIN_INPUTS = {
 "producer_milestone_file": "95cb0c586ca905818ec92d0499b243af6534a9fd1321998a4cd12c9a46ff36e3",
 "producer_milestone_content": "23b09760b3a74ea99e0f5205886c71fb0c0eaa596dea3d145b2936250c2fe2d5",
 "review_milestone_file": "992796808614fb9f23f98624647bee9968f3af8da4e2ef8ed8f9d8df36a18df5",
 "review_milestone_content": "3e6b38934516d938d14f3375ad4a518910d00fc301e721255ebddb53be2ade75",
 "producer_results": "4a6e657efafa5b710039a2064372db58db777040e13046fcca846406711af951"
}
PIN_MASTERS = {
 "public_T1_bank_gz": "cfc2e965acc9192d443ccd86aec32c2522d52bee1206189f636139ee4260afdc",
 "non_public_direct_t1_master_file_sha256": "699dbc61896c9c798e7e7a0cbaf5f30498a0610f9460665927dacb31a0b47da3",
 "non_public_direct_t1_master_file_shipped": False,
 "t2direct_master_file_sha256_unused": "4864aade7192ca47f05aec8b5222b44c95586492596d33a4a2629a6fb81423d9",
 "conventions_and_root_formulas": "061c505453fc0b3fbe954bd19fe0be4d227f316dcb194710f2717db7ffe9f679"
}
NUMERICAL = [
 "D0924|eps^-4",
 "D0928|eps^-4",
 "D0938|eps^-3",
 "D0954|eps^-4",
 "D0964|eps^-3",
 "D0964|eps^-4",
 "D0968|eps^-4",
 "D3498|eps^-2",
 "D3499|eps^-2",
 "D3502|eps^-2"
]   # graph orders with numerical (not exact) pole cancellations, review R3
# ---------------------------------------------------------------- hygiene digests (scanner 1)
BANNED_TOKEN_SHA = set([
    "0478721f1106c2a631a90181bac7efc77767a3903eb9220687bff8a14e940fa7",
    "04bd39cd41f3c517c6b56fb9a20226794fd1875340247ad319f05d7cd667c64b",
    "054cb3e0cbb8a8f40cb895f050b3e6cf135bc2db0475e146f23242bd7daeb946",
    "06d503a2c267cbbaed8c69e6024d41f596aa6488c70e654c6ae19bf1e3f1c274",
    "07c76ed560bedbfa7f9942e1c55a61adeb5793492f31e0c4a520c113add75a5b",
    "10c7fb858a3a81d43f693c56fa640df1b1796d3fdc308bd5e9d2e3abb905cb94",
    "1331d6473750c1d4cdbc2b287cad21042b475cfec4082e3b4067d14f7a411501",
    "16fd5462d7a90a57aa9644ddaddc458d67b23e3e08001c7a0df33dc4120aec6d",
    "19ea4ac2e1a53b1267fe5a61a3b6b81f760ce4223a25b495a5e2b6183da68717",
    "1c13014e76da39bcfe59fdd27555720625591a4acbd0bcb85b9156b6e1f6a917",
    "27efb9daee9a9ceb0232ae55b4693822fc8fc76c0d34f277b07773c21b7bdfb2",
    "2a0d57154fef473b63ac3a7f7b6b870df3668bb8b770fd951b584615e9a515ac",
    "2ad53ccf115c74179aba5244d059c43ac81c8f49ac5ba157018bf1228aa97603",
    "2ca9126fd53aff231da777a562ad351b0186ab695cc5bd5ad4e8d04a1a43b542",
    "2cb0f6b927854cf9f971608598335a0d2aed17f4ad83acacb8426474ee85dd80",
    "2df962d37ee229c547fb4ebef038a1eaecd0cd6f1c109746f4a9c1fa80329254",
    "2f115aa30561266bc5117e5c12d2f4ec1b238cee5fd8f102a91fe8b2fb63c5e0",
    "32d8a267e6484d261d56922e8486aa67a2a7c10f6784d17f7bf56db57637c71a",
    "355b1bbfc96725cdce8f4a2708fda310a80e6d13315aec4e5eed2a75fe8032ce",
    "35b5b4cea1f329d9716d48781aede7c38ae4efca52e61030672adf6ef8ed93cd",
    "37f014aaeb89d7fd49aed0fcef2efb5368f473d1a005202dceed058dd3884825",
    "3dd6928ab68e4d654247a47b0d4dda6cffb307314df6f06fb794d861f834d666",
    "40b0e71dffc025dea9e63e8bd9e3081bd5f258c9254a658f273bb74e85bd78df",
    "44153058beda8caf0b768413e254d17177330334c81a050e86deb395e36e1930",
    "44233d3b357ece52de75ac3e8ca3fd00af8fabb62b213cb1a4f4aedeeccaa654",
    "475205a033b000a55a46f33afa3b5c151168c6ce414bdf9478ff2f97788e37a7",
    "4a74abaf7ba6819efcd8b53a7a41671d6baa442453e33a3b656c961916bc0c06",
    "4ef97e64a6986a6dfe490005d653203c72df3e4fcd0d51458d5c27975f4358d5",
    "530ba61cb91092870520bfb351babcf75eb3dc7640f166f103540d9f3aa1adbf",
    "54106f134ee902410dab26c5453202ce42c137bcd22bc219434e238cd165a950",
    "55947ba23531728b269ca3db67f8aaf30cb52d65648b33a4740a39c7a6f2782e",
    "57a4674dc1e772291c45d703d128ad13011e4dd769b1a756fea107431072de8a",
    "57de4cf40144bdf7d00010f2f5557a7d642c2b9705309bfade167dd313e2ca93",
    "5cae769aa4ea01b6cab047a77f708020b4aa68536114491329dd1f3ceb403669",
    "5e7d6d6870a1281316eaf0e9694a9fc811747c992b923ba36de7c47a45bb9c59",
    "6081c4b328d136629bde46182536c0ea49534168b149e40fabd62c1cb113589b",
    "62a19ed7c96c4a0d65434458c900a87fe9994b629166235007a1bd5af63ae850",
    "644b0d2615ea0e9df37c3d0f416b09a86058ad19374550b82a50b9d2066f7851",
    "666a44f0580788557379b5f8ff05bc006a3ecc4b4bd35f0dd08fa27338c2edea",
    "6bbacce6d386bcfc93dd0722620891762f107b46147892cc5be08c953131c0d7",
    "6bd9bc0ccb08cdedb54cc3a4caf6404297aec10d7bd312cc980c78077a87bf5e",
    "6ed332bcfa615381511d4d5ba44a293bb476f368f7e9e304f0dff50230d1a85b",
    "7063dece7cccf374d9fa1ee30ff23300fa42477e064e69be7bb6d01c0cfff682",
    "717ddc2fd68c151949e471cf8d9c5040fbaa01c266b904fc8272585c036951f6",
    "7211c9bfcf3d906c82a8153bc39d139e56622393719e183e94b7dfd0c578e9a1",
    "72b289ec78e0a928c565480a435453e30acb92eddb3b78ff168b28737cf6a849",
    "74fd3f1c70b533c9dfd57d7d85243c2da09f29df18e9b6f68b9d8dee36a277ef",
    "758c5c646e0673a7aca63f5dfe383ab135e403167728ccb43affb2ad6a6c153f",
    "7b5c23764af24c82fc6c484df41bc14056d7174037dda5f6f7bc36fdb8fd55f0",
    "7d8f4efd71c08133a8c332b4dd3c9bbe0dc7cf9ec55351eb2cd9536ffb7dee8f",
    "7ec5503b4872b25b129726ea0bf10296891e06f16a02475edfa5a443bec5b0f9",
    "80332007feae7b78d14cb58d15fe5c1c7adaa1103a2fdda012e54bc8526c0da8",
    "82a6efe2a510cb14424949f646aae7944385b00654496d02acc5405b73316788",
    "84700fdc972967912df49a7e16bb2031fb7158a67d222e906d0a58cee182fa68",
    "8c4920063497ce60ac8820a22ab9d32f3ad6922f9820762fea544a04b0f4fd51",
    "8dd50c6951151d7362a78a768dc7a325e44533e8c2d32dbc5e1dc9afaa9262d2",
    "93825950e9a77d13947f59e8be0c5f6c81d8bd159985586fb5a01b4d8f63e2cc",
    "94ec70aa889585c42da69bb40f73e01187b9eeed6eb78ee20e6f2c033583203c",
    "9822f98a7c35610041ccc27ef502ee91670d773bb020a4b4cf2e8229c26fb89a",
    "9af211329b2fc82e5efe906062c730082819b23fe8394bc435e0b1bf0458eb54",
    "9e343bcfba4cb6b971aa00376a9aa443d1a3c0487a73a4311d87163a9addf492",
    "a16a6f9cfc9324b66cca9287674e3b8899402e024f752842c89b3e0349322760",
    "a4b818a41f73a5fa8c27acb2bb2fb95a906cdb2d6e5a7b3e17453be1a2d7f2aa",
    "aae4a1510591e53df0352a34b5b7090d39d59918f9a4ce62f4c6744fe3dda007",
    "adfb8672f9f5235bcc3cf9ef76444d6baf0cc612da881ff38d7367bec1e4c4ac",
    "b2183bba2a811a948fe1caac63f0923da822e7cc9e67824e189c2571f4a37f39",
    "b7e0487d11349b0b42c91c37a2888565393bdc103e12578caf499dcb082f70ff",
    "bd7f9b655cbdc8555abd17e1b065518335cf5ae817119d5099dfdc216203bd14",
    "be4e4dc1f1e4907ebc4040e2a6c2ebcba6bf79cc8211367a3aceedb760503840",
    "bed0395a9dd81fd91bcea1a166febe73e421db15c8d43888e3091581831e1826",
    "bfb301b26ca5590c4cd741bea37c36d5b4e5fb92dc4880e8c89448bf82b2b94c",
    "c1122c588e9dfb7bbf72185c2c46ef2215a6c7a94c490e7b3f6b177acb9abedc",
    "c52ea77018bc3c2802595c69bdc4f9dd3465fc0802662fbc2e25c92d57c9522f",
    "caea77cb1b0ed766ad1bd9c2fea6e7474c41fadd16e4cc3d27599a043e2f7139",
    "cd2193dfd464c031ce2229a49d90705c46e751dde4018aeb79a1bbf92d5de6c7",
    "d48657d89f5c4f8ab15d1435abcc9aede378938a966f6d50e7df7160f2e674b6",
    "d53315bea08cec50d2591fcaf3b32dc5d289cdc6c16b7e8bed8c8e3f7ceaa34e",
    "d91055197a09a9625f14694092965b96031160609a42bc12fb54a4985c0ea2fa",
    "dbd86c4b97244f24f8adff17b395ac0038e4bc7bc4bedfc9b45c6b7f0eacb554",
    "df6496dc2eca076b91726aee882ba11bfac62313a89cf0bee89995a9f87ee3f9",
    "df8dc6705f82c73481db1f2801d78dba2c61bb0f1ca181820558894da8ee7dde",
    "e3753d4eaca0dc02e794515bdc1525ab5d49c830bfa1560cd94d144771b2ac4a",
    "e3cd4a8c6bc8f05d33f55d056c4304736aaedbc1dbb3d7e63d4f6c76a720d89d",
    "e5aafe4735e50fc89ad9e2a41c16086634e2d1f75b9c8b64f07938f9b36c14f0",
    "e75394d5816117740ee35febddd70f72865164b414572efe359badf615f03293",
    "e8f65d6b8c740809ade63df210949f0b1ae44688afcae216a6510da9eb1972d0",
    "f0020903c8e32cfb56d1e4877b1e5e19e2bb129c54ad28f47d4155550ff4ff66",
    "f14cf9b862c9f0dc4f85d607dd0c97b3a987fe1e6b217167344a92f71852c1f0",
    "f43e729cf64e396cfd06d642f1f51cb77ce3f160ead4137819f831d947a163be",
    "f54933ace0e4d98046b480f9d89d972bbbb1d05a6c94d8ac2be386362cd35dc5",
    "f72ae0c9ef66c9b28790fadd7e6725ab38a5c5d59470f286ff0720eecf36ae00",
    "f915e42667193be3cc947190df47289c4a4198c51af04b655fa4532746297675",
    "f9ec3d440f2ad29fabb699ed1e6ac9310bf9ba943abb541035ca32baa97f651e",
    "fe50a84ef6d931ba4d3b5a036db15cb480a63ced840f5678218863302827e178",
    "fe57791e8c548a58daefe5bf00867fbe53c09ea650379458378fd56de2ca1122",
])       # user, host, cluster and batch-system words, run labels, batch numbers, a control canary
BANNED_ROOT_SHA = set([
    "49a25f9feefaffecad0fcd30c50dc9331cff8b55ece53def6285c09e17e6f5d7",
    "4ea140588150773ce3aace786aeef7f4049ce100fa649c94fbbddb960f1da942",
    "5a9cb6b54ea56d52a69891af8c21afb73d3841611bbabb5d7c61312d81e6e041",
    "7dfb4cf67742cb0660305e56ef816c53fcec892cae7f6ee39b75f34e659d672c",
    "92a5dc04bd6f9fb8f29f8066fed8a5c1e81bc59ad48a11283b63736867e4f2a8",
    "a0745f7ed88cfac6058d1d4cfb57bc71127a28ad7c6756004142a90aab5ee99f",
    "a4d26868017c0ccffe2efe50944ef4211834660cca834c6e9f86dec6a88246fa",
    "acba25512100f80b56fc3ccd14c65be55d94800cda77585c5f41a887e398f9be",
    "c1be32074782c4bfbe758ab62da48abace638e97a0b84819200c00d0ee6743c4",
    "cf10d3eb4b80f1fdd74306ab6e6152f1822b19451b959eba448ba2d0b2beb22b",
])         # private file-system roots, matched as /<word>/
BANNED_CHAR_SHA = "c3641f8544d7c02f3580b07c0f9887f0c6a27ff5ab1d4a3e29caf197cfc299ae"              # the at-sign
TILDE_SHA = "7ace431cb61584cb9b8dc7ec08cf38ac0a2d649660be86d349fb43108b542fa4"                 # home-relative paths: this character followed by a slash
TOKEN_RE = re.compile(r"[a-z0-9_]+")
ROOT_RE = re.compile(r"/([A-Za-z_]+)/")
DOUBLE_RE = re.compile(r"(?<![A-Za-z0-9])([A-Za-z])\1(?![A-Za-z0-9])")
JOBID_RE = re.compile(r"(?<![\w./+-])(?![012]{8}(?![\w/]))[0-9]{7,9}(?![\w/.])")


def strict_pattern():
    # scanner 2: the public af9c6947 rule; literals are split so this file passes its own scan
    forbidden = ('sha' + 'red', 'ho' + 'me', 'com' + 'mon', 'us' + 'ers', 'sc' + 'ratch',
                 'tm' + 'p', 'ro' + 'ot', 'm' + 'nt')
    words = ('sec' + 'ret', 'to' + 'ken', 'pass' + 'word', 'licen' + '[cs]e', 'e' + 'mail',
             'user' + 'name', 'sl' + 'urm', 'sba' + 'tch', 'ube' + 'lix', 'itph' + 'lies',
             'vhi' + 'rschi', 'job' + '[ _-]?id', 'api' + '[ _-]?key', 'bear' + 'er',
             'p' + 'bs', 's' + 'run', 'sche' + 'duler', 'cred' + 'ential', 'oa' + 'uth')
    return re.compile(chr(64) + r'|(?i:/(?:' + '|'.join(forbidden) +
                      r')\b|\b(?:' + '|'.join(words) +
                      r')s?\b|(?:neon|astra|op[0-9])-v|gh[pousr]_|gith' + 'ub_pat' +
                      r'_|sk-[a-z0-9]{16,}|https?://)|(?<![a-zA-Z0-9])([A-Z])\1(?![a-zA-Z0-9])')


STRICT_RE = strict_pattern()


def sha(b):
    return hashlib.sha256(b).hexdigest()


def sha_s(s):
    return sha(s.encode())


def canon(o):
    return json.dumps(o, sort_keys=True, separators=(",", ":"), ensure_ascii=False).encode()


CANARY = sha_s(NAME + " canary")[:12]   # not private; its digest is banned so the word control runs without a private word
CACHE = {}


# ============================================================================================ context
def load_files(base=HERE):
    out = {}
    for root, dirs, files in os.walk(base):
        dirs[:] = sorted(d for d in dirs if d != "__pycache__" and not d.startswith("."))
        for f in sorted(files):
            if f.endswith(".pyc") or (root == base and f == "verification_summary.json"):
                continue                # the summary is generated, scanned as text and compared byte for byte in main()
            p = os.path.join(root, f)
            with open(p, "rb") as fh:
                out[os.path.relpath(p, base).replace(os.sep, "/")] = fh.read()
    return out


class Ctx:
    def __init__(self, base=None):
        self.files = dict(base.files) if base else load_files()
        self._cache = {}

    def raw(self, rel):
        b = self.files[rel]
        return gzip.decompress(b) if rel.endswith(".gz") else b

    def json(self, rel):
        if rel not in self._cache:
            self._cache[rel] = json.loads(self.raw(rel).decode())
        return self._cache[rel]

    def set_json(self, rel, obj):
        text = (json.dumps(obj, indent=1, ensure_ascii=False) + "\n").encode()
        self.files[rel] = gzip.compress(text, 9, mtime=0) if rel.endswith(".gz") else text
        self._cache.pop(rel, None)

    def edit(self, rel, fn):
        o = copy.deepcopy(self.json(rel))
        fn(o)
        self.set_json(rel, o)

    def text(self, rel):
        return self.raw(rel).decode()

    def results(self):
        return self.json("results.json")

    def graphs(self):
        return {g["key"]["stable_id"]: g for g in self.results()["graphs"]}

    def coef_rel(self, sid):
        return "fixtures/coefficients/%s.json.gz" % sid

    def coef(self, sid):
        return self.json(self.coef_rel(sid))


def fresh(ctx):
    return Ctx(ctx)


# ============================================================================================ numerics
def dec(fr):
    return Dec(fr.numerator) / Dec(fr.denominator)


def atan_inv(n):
    x = Dec(1) / n
    s, t, k, sign = Dec(0), x, 1, 1
    eps = Dec(10) ** -(getcontext().prec + 5)
    while abs(t) > eps:
        s += sign * t / k
        t *= x * x
        k += 2
        sign = -sign
    return s


def gamma_dec():
    # Brent-McMillan: gamma = A/B - ln n with A = sum_k (n^k/k!)^2 H_k, B = sum_k (n^k/k!)^2
    n = 60
    a = b = Dec(0)
    u, h = Dec(1), Dec(0)
    k = 0
    eps = Dec(10) ** -(getcontext().prec + 5)
    while True:
        if k > 0:
            u = u * n / k
            h += Dec(1) / k
        t = u * u
        a += t * h
        b += t
        k += 1
        if k > 10 * n and t < eps * b:
            break
    return a / b - Dec(n).ln()


GAMMA_REF = Dec("0.57721566490153286060651209008240243104215933593992359880576723488486772677766467093694706329174674951")
GAMMA = gamma_dec()
PI = 4 * (4 * atan_inv(5) - atan_inv(239))
L_MU = -4 * dec(M_T).ln()                                  # 2 ln(1 GeV^2 / m_t^2)
C_OF = {"raw|mu=mt": Dec(0), "exp|mu=mt": 2 * GAMMA, "raw|mu2=1": L_MU, "exp|mu2=1": 2 * GAMMA + L_MU}


def series(c, n=5):
    out = [Dec(1)]
    for k in range(1, n):
        out.append(out[-1] * c / k)
    return out


def half_ulp(s):
    """half a unit in the last printed digit of a decimal string (0 for an exact zero printed as 0)"""
    d = Dec(s)
    if d == 0:
        return Dec(0)
    return Dec(5) * Dec(10) ** (d.as_tuple().exponent - 1)


def fmt(x, n=3):
    return "%.*e" % (n, x)


def fr_ok(s):
    if not isinstance(s, str) or not re.fullmatch(r"-?[0-9]+(/[0-9]+)?", s):
        return False
    f = Fr(s)
    if "/" not in s:
        return str(f) == s or s == "-0" and f == 0
    p, q = s.split("/")
    return f.denominator == int(q) and abs(f.numerator) == int(p.lstrip("-")) and int(q) > 1


def chart_env(legs):
    v12, v23, v34, v45, v15, mt2, q2 = [Fr(x) for x in CHART]
    m2 = {1: mt2, 2: q2, 3: mt2, 4: Fr(0), 5: Fr(0)}
    v = {(1, 2): v12, (2, 3): v23, (3, 4): v34, (4, 5): v45, (1, 5): v15}
    # the five non-adjacent invariants from momentum conservation: sum_j v_ij = -2 m_i^2
    a = Fr(-2) * mt2 - v12 - v15          # v13 + v14
    b = Fr(-2) * q2 - v12 - v23           # v24 + v25
    c = Fr(-2) * mt2 - v23 - v34          # v13 + v35
    d = -v34 - v45                        # v14 + v24
    e = -v15 - v45                        # v25 + v35
    # unknowns x = v13, then v14 = a - x, v24 = d - v14, v25 = b - v24, v35 = c - x, and v25 + v35 = e fixes x
    x = (a - d + b + c - e) / 2
    v[(1, 3)], v[(1, 4)] = x, a - x
    v[(2, 4)] = d - v[(1, 4)]
    v[(2, 5)] = b - v[(2, 4)]
    v[(3, 5)] = c - x
    if v[(2, 5)] + v[(3, 5)] != e:
        raise ValueError("momentum conservation")

    def inv(i, j):
        return v[(min(i, j), max(i, j))]

    s = legs
    return {"v12": inv(s[0], s[1]), "v23": inv(s[1], s[2]), "v34": inv(s[2], s[3]), "v45": inv(s[3], s[4]), "v15": inv(s[0], s[4]),
            "mTsq": mt2, "qsq": q2}


ENV = {"bank": chart_env((1, 2, 3, 4, 5)), "direct": chart_env(DIRECT_LEGS)}
RADICAND = {(route, n): eval(f, {"__builtins__": {}}, dict(ENV[route])) for route in ENV for n, f in ROOTS.items()}


def res(out, name, bad, compared, measured):
    measured = dict(measured)
    measured["failures"] = bad[:8]
    out[name] = {"pass": not bad, "compared": compared, "measured": measured}
    return bad


# ============================================================================================ checks
def check_manifest(ctx, out):
    bad = []
    lines = ctx.files.get("MANIFEST.sha256", b"").decode().splitlines()
    listed = {ln.split("  ", 1)[1]: ln.split("  ", 1)[0] for ln in lines if ln.strip()}
    files = set(ctx.files) - {"MANIFEST.sha256", "verification_summary.json"}
    bad += sorted("hash " + k for k, h in listed.items() if k in files and sha(ctx.files[k]) != h)
    bad += ["unlisted " + x for x in sorted(files - set(listed))] + ["missing " + x for x in sorted(set(listed) - files)]
    man, res_ = ctx.json("manifest.json"), ctx.results()
    if man["inputs"] != PIN_INPUTS:
        bad.append("manifest.json input pins")
    if man["masters"] != PIN_MASTERS or man["masters"]["non_public_direct_t1_master_file_sha256"] != DIRECT_T1_SHA \
            or man["masters"]["non_public_direct_t1_master_file_shipped"] is not False:
        bad.append("manifest.json master pins (non-public direct-chart T1 file pinned, not shipped)")
    if res_["non_public_direct_t1_master_file_sha256"] != DIRECT_T1_SHA or DIRECT_T1_SHA not in res_["masters"]:
        bad.append("results.json direct-chart T1 pin")
    if DIRECT_T1_SHA not in ctx.text("README.md"):
        bad.append("README direct-chart T1 pin")
    if any("masters-direct" in k or sha(ctx.files[k]) == DIRECT_T1_SHA for k in ctx.files):
        bad.append("the non-public direct-chart T1 master file is shipped")
    pins = {s: v[2] for s, v in PIN_GRAPHS.items()}
    if man["coefficient_files_sha256"] != pins:
        bad.append("manifest.json coefficient pins")
    if {g["key"]["stable_id"]: g["coefficients"]["sha256_decompressed"] for g in res_["graphs"]} != pins:
        bad.append("results.json coefficient pins")
    for s, h in sorted(pins.items()):
        rel_ = ctx.coef_rel(s)
        if rel_ not in ctx.files or sha(ctx.raw(rel_)) != h:
            bad.append("coefficient content " + s)
    vd = {g["key"]["stable_id"]: sha(canon(g["values_GeV-2"])) for g in res_["graphs"]}
    if vd != man["values_sha256"] or sha(canon(man["values_sha256"])) != VALUES_SET_SHA:
        bad.append("values differ from the producer record (digest map)")
    return res(out, "manifest_and_pins", bad, len(listed) + len(PIN_INPUTS) + len(PIN_MASTERS) + 4 * NEW,
               {"files_listed": len(listed), "input_pins": len(PIN_INPUTS), "master_pins": len(PIN_MASTERS),
                "coefficient_content_pins": len(pins), "values_digests": len(vd),
                "non_public_direct_t1_master_file": {"sha256": DIRECT_T1_SHA, "shipped": False}})


def check_identity(ctx, out):
    bad = []
    res_, idn, man = ctx.results(), ctx.json("identity.json"), ctx.json("manifest.json")
    rt, cat = ctx.json("fixtures/release-table.json"), ctx.json("catalogue_entries.json")
    ref = {s: v[0] for s, v in PIN_GRAPHS.items()}
    sources = {"identity.json": [(g["stable_id"], g["cell"], g["display_name"]) for g in idn["graphs"]],
               "results.json": [(g["key"]["stable_id"], g["key"]["cell"], g["display_name"]) for g in res_["graphs"]],
               "manifest.json": [(g["stable_id"], g["cell"], g["display_name"]) for g in man["graphs"]],
               "fixtures/release-table.json": [(g["stable_id"], g["cell"], g["display_name"]) for g in rt["graphs"]],
               "catalogue_entries.json": [(g["stable_id"], cat["dashboard_moves"]["cell"], g["display_name"]) for g in cat["dashboard_moves"]["graphs"]]}
    for src, keys in sources.items():
        if len(keys) != NEW or len(set((k[0], k[1]) for k in keys)) != NEW or len(set(k[0] for k in keys)) != NEW:
            bad.append(src + ": 23 unique (stable_id, cell) keys")
        if any(k[1] != CELL for k in keys):
            bad.append(src + ": cell")
        if {k[0]: k[2] for k in keys} != ref:
            bad.append(src + ": keys or display names differ from the pinned 23")
    if idn["cell"] != CELL or idn["integral_family"] != "M292c53ee32" or res_["cell"] != CELL or res_["family"] != "M292c53ee32":
        bad.append("cell/family header")
    charts = {}
    for g in res_["graphs"]:
        s = g["key"]["stable_id"]
        if s in PIN_GRAPHS and g["chart"] != PIN_GRAPHS[s][1]:
            bad.append("chart " + s)
        charts[g["chart"]] = charts.get(g["chart"], 0) + 1
        if ctx.coef_rel(s) in ctx.files:
            cf = ctx.coef(s)
            if (cf["stable_id"], cf["cell"], cf["display_name"], cf["chart"], cf["key"]) != (s, CELL, ref.get(s), g["chart"], s + "|" + CELL):
                bad.append("coefficient file identity " + s)
    if charts != PER_CHART:
        bad.append("graphs per chart")
    # 11 cross-cell display-name clashes
    cl = idn["display_name_clashes"]
    if sorted(x["display_name"] for x in cl) != sorted(CLASHES) or len(cl) != 11:
        bad.append("clash list")
    for x in cl:
        n = x["display_name"]
        if n not in CLASHES:
            continue
        own, other = CLASHES[n]
        if x["this_package"] != {"stable_id": own, "cell": CELL} or ref.get(own) != n:
            bad.append("clash own key " + n)
        if x["other"]["cell"] != OTHER_CELL or x["other"]["stable_id"] != other or other in ref or x["other"]["dashboard_status"] != "complete":
            bad.append("clash other key " + n)
    gmap = {g["key"]["stable_id"]: g for g in res_["graphs"]}
    for s, n in ref.items():
        want = ["%s|%s (complete)" % (CLASHES[n][1], OTHER_CELL)] if n in CLASHES else []
        if s in gmap and gmap[s]["cross_cell_display_name_clashes"] != want:
            bad.append("results.json clash column " + n)
    readme = ctx.text("README.md")
    for n, (own, other) in CLASHES.items():
        if n not in readme or own not in readme or other not in readme:
            bad.append("clash not in README " + n)
    # 23 generator label offsets
    off = idn["generator_label_offsets"]
    om = {o["stable_id"]: o["generator_label"] for o in off["offsets"]}
    want = {s: v[3] for s, v in PIN_GRAPHS.items()}
    if off["count"] != NEW or om != want or any(want[s] == ref[s] for s in want) or \
            {g["stable_id"]: g["generator_label"] for g in idn["graphs"]} != want or \
            {g["key"]["stable_id"]: g["generator_label"] for g in res_["graphs"]} != want:
        bad.append("generator label offsets")
    for s in ref:
        if s not in readme or want[s] not in readme:
            bad.append("stable_id or generator label not in README " + s)
    # new_graph_count and counts
    for src, v in (("results.json", res_["new_graph_count"]), ("identity.json", idn["new_graph_count"]), ("manifest.json", man["new_graph_count"]),
                   ("catalogue_entries.json", cat["dashboard_moves"]["new_graph_count"]), ("results.json dashboard_move", res_["dashboard_move"]["count"])):
        if v != NEW:
            bad.append("new_graph_count " + src)
    dm = res_["dashboard_move"]
    if dm["public_counts_before"] != COUNTS_BEFORE or dm["public_counts_after"] != COUNTS_AFTER or dm["public_fraction_after"] != "50.2%" or \
            dm[CELL + "_before"] != CELL_BEFORE or dm[CELL + "_after"] != CELL_AFTER or dm["cell"] != CELL or dm["move"] != MOVE or \
            dm["by_chart"] != PER_CHART or dm["family_closure_after"] != "356/356" or dm["D0937_D0939"] != "untouched":
        bad.append("results.json dashboard move")
    if man["public_counts_before"] != COUNTS_BEFORE or man["post_dashboard_counts"] != COUNTS_AFTER or \
            man["cell_counts"] != {CELL: {"before": CELL_BEFORE, "after": CELL_AFTER}} or man["family_closure"] != "333 + 23 = 356 / 356":
        bad.append("manifest.json counts")
    snap = idn["dashboard_snapshot"]
    bc = snap["by_cell"]
    if snap["revision"] != BASE_REVISION or [snap["total_complete"], snap["total_graphs"]] != COUNTS_BEFORE or \
            sum(c["statuses"].get("complete", 0) for c in bc.values()) != COUNTS_BEFORE[0] or sum(c["total"] for c in bc.values()) != COUNTS_BEFORE[1] or \
            [bc[CELL]["statuses"]["complete"], bc[CELL]["total"]] != CELL_BEFORE or snap["status_of_all_23"] != "not_started":
        bad.append("dashboard snapshot")
    if COUNTS_BEFORE[0] + NEW != COUNTS_AFTER[0] or CELL_BEFORE[0] + NEW != CELL_AFTER[0] or "%.1f" % (100.0 * COUNTS_AFTER[0] / COUNTS_AFTER[1]) != "50.2" \
            or 2 * COUNTS_AFTER[0] < COUNTS_AFTER[1]:
        bad.append("count arithmetic (crossing 50%)")
    # family closure from the pinned 356 M292c53ee32 snapshot rows
    rows = snap["M292c53ee32_rows"]
    per = {}
    for r in rows:
        _, c, st = r.split("|")
        per.setdefault(c, {}).setdefault(st, 0)
        per[c][st] += 1
    ns = sorted(r.rsplit("|", 1)[0] for r in rows if r.endswith("|not_started"))
    if sha(canon(rows)) != M292_ROWS_SHA or len(rows) != 356 or per != FAMILY_BY_CELL or ns != sorted(s + "|" + CELL for s in ref):
        bad.append("M292c53ee32 snapshot rows (333 complete + our 23 not_started)")
    fc = idn["family_closure"]
    if (fc["complete_before"], fc["new"], fc["complete_after"], fc["rows"], fc["closure_after"]) != (333, NEW, 356, 356, "356/356 (100.0%)") or \
            fc["by_cell"] != {c: sum(v.values()) for c, v in FAMILY_BY_CELL.items()}:
        bad.append("family closure 333 + 23 = 356/356")
    # D0937 and D0939 untouched
    unt = {}
    for u in idn["untouched"]:
        unt.setdefault(u["display_name"], []).append(u["stable_id"])
    if {k: sorted(v) for k, v in unt.items()} != {k: sorted(v) for k, v in UNTOUCHED.items()} or \
            any(s in ref for v in UNTOUCHED.values() for s in v) or any(n in ("D0937", "D0939") for n in ref.values()):
        bad.append("D0937/D0939 untouched")
    return res(out, "identity_and_counts", bad, 5 * NEW + 11 + NEW + 356 + 12,
               {"keys": len(ref), "cell": CELL, "graphs_per_chart": dict(sorted(charts.items())),
                "display_name_clashes_with_" + OTHER_CELL: sorted(CLASHES), "generator_label_offsets": len(om),
                "new_graph_count": NEW, "public_counts": "2228 -> 2251 / 4482 (50.2%)", CELL: "1372 -> 1395 / 3313",
                "family_closure": "333 + 23 = 356/356", "untouched": ["D0937", "D0939"]})


def check_coefficients(ctx, out):
    bad = []
    n_ent = n_root = n_re = 0
    radicands = set()
    gm = ctx.graphs()
    for s, (name, chart, _, _) in sorted(PIN_GRAPHS.items()):
        if ctx.coef_rel(s) not in ctx.files or s not in gm:
            bad.append("missing " + s)
            continue
        cf, g = ctx.coef(s), gm[s]
        if Fr(cf["m_t"]) != M_T or cf["words"] != g["words"]:
            bad.append("header " + name)
        used = []
        for r in cf["rows"]:
            used.append("%s at %s" % (r["label"], r["route"]))
            if r["route"] not in ("bank", "direct") or not re.fullmatch(r"T1\[[0-9]+\]", r["label"]):
                bad.append("route or label %s %s %s" % (name, r["label"], r["route"]))
            orders = sorted(int(o) for o in r["C"])
            if not orders or orders[0] < -4 or orders[-1] > 0:
                bad.append("orders " + name)
            for o, pair in r["C"].items():
                n_ent += 1
                if len(pair) != 2 or not all(fr_ok(x) for x in pair):
                    bad.append("not a reduced exact rational %s %s" % (name, r["label"]))
                    continue
                n_re += Fr(pair[0]) != 0
            if (r["root"] is None) != (r["root_argument_exact"] is None):
                bad.append("root fields " + name)
            if r["root"] is not None:
                n_root += 1
                want = RADICAND.get((r["route"], r["root"]))
                if want is None or not fr_ok(r["root_argument_exact"]) or Fr(r["root_argument_exact"]) != want:
                    bad.append("radicand %s %s %s" % (name, r["label"], r["root"]))
                radicands.add((r["route"], r["root"], r["root_argument_exact"]))
        if sorted(used) != sorted(g["rows_used"]):
            bad.append("rows differ from results.json rows_used " + name)
        rc = {"bank": 0, "direct": 0, "t2direct": 0}
        for u in g["rows_used"]:
            rt_ = u.split(" at ")[1]
            rc[rt_] = rc.get(rt_, 0) + 1
        if rc != g["rows_by_route"] or rc.get("t2direct") or set(rc) != {"bank", "direct", "t2direct"} or rc["direct"] < 1:
            bad.append("rows_by_route " + name)
        # exact structure of the eps^n entries: an order whose coefficients all vanish (o <= n) must print exactly zero and is
        # an exact zero; every disclosed numerical cancellation carries a nonzero exact coefficient at some o <= n
        for n in ORD:
            zero = all(Fr(x) == 0 for r in cf["rows"] for o, p in r["C"].items() if int(o) <= int(n) for x in p)
            gk = "%s|eps^%s" % (name, n)
            printed0 = all(Dec(g["values_GeV-2"][c][n]["value_2ImS"]) == 0 and Dec(g["values_GeV-2"][c][n]["second_minus2ReS"]) == 0 for c in CHARTS)
            if zero and (not printed0 or gk in NUMERICAL):
                bad.append("structurally zero order not exactly zero " + gk)
            if gk in NUMERICAL and zero:
                bad.append("numerical cancellation without exact coefficients " + gk)
    if n_ent != COEFF_ENTRIES or n_root != ROOT_ROWS or len(radicands) != ROOT_VALUES + 6 or n_re != 0:
        bad.append("totals: %d entries, %d root rows, %d radicand values, %d nonzero real parts" % (n_ent, n_root, len(radicands), n_re))
    return res(out, "exact_coefficients", bad, n_ent + n_root,
               {"graphs": NEW, "laurent_entries": n_ent, "root_rows": n_root, "distinct_root_radicands_by_route": len(radicands),
                "nonzero_real_parts": n_re, "t2_zt2_rows": 0,
                "rule": "every C[row][order] a reduced exact rational, orders in eps^-4..eps^0, rows = results.json rows_used, routes bank/direct only; "
                        "radicands recomputed exactly from the public root formulas at the archived chart (bank) or its t <-> tbar relabelling (direct); "
                        "structurally zero orders print exactly 0 and are not numerical cancellations"})


def check_values(ctx, out):
    bad, n = [], 0
    for g in ctx.results()["graphs"]:
        v = g["values_GeV-2"]
        if sorted(v) != sorted(CHARTS) or any(sorted(v[c]) != sorted(ORD) for c in CHARTS):
            bad.append("shape " + g["display_name"])
            continue
        for c in CHARTS:
            for o in ORD:
                e = v[c][o]
                n += 1
                if sorted(e) != sorted(FIELDS) or e["complete"] is not True:
                    bad.append("fields %s %s %s" % (g["display_name"], c, o))
                    continue
                try:
                    for f in FIELDS[:7]:
                        Dec(e[f])
                except Exception:
                    bad.append("number %s %s %s" % (g["display_name"], c, o))
        if g["words_missing_from_tables"] or g["unavailable_rows_with_nonzero_coefficients"] or g["poles_below_eps^-4_max_abs_over_bound"] != 0.0:
            bad.append("missing words or rows " + g["display_name"])
        if g["decision"] != "release-with-label" or g["dashboard_move"] != MOVE:
            bad.append("decision " + g["display_name"])
    return res(out, "value_structure", bad, n, {"entries": n, "rule": "4 charts x eps^-4..eps^0, all 9 fields, complete, no missing word or row"})


def check_transforms(ctx, out, cvals=None):
    cv = cvals or C_OF
    bad, n = [], 0
    worst_ratio, worst_rel, worst_mb = Dec(0), Dec(0), Dec(0)
    for g in ctx.results()["graphs"]:
        v = g["values_GeV-2"]
        big = max(abs(Dec(v[c][o][f])) for c in CHARTS for o in ORD for f in ("value_2ImS", "second_minus2ReS")) or Dec(1)
        for c in CHARTS[1:]:
            k = series(cv[c])
            ka = series(abs(cv[c]))
            for i, o in enumerate(ORD):
                for f in ("value_2ImS", "second_minus2ReS"):
                    n += 1
                    pred = sum(k[j] * Dec(v["raw|mu=mt"][ORD[i - j]][f]) for j in range(i + 1))
                    tol = half_ulp(v[c][o][f]) + sum(abs(k[j]) * half_ulp(v["raw|mu=mt"][ORD[i - j]][f]) for j in range(i + 1)) + big * Dec("1e-100")
                    dev = abs(Dec(v[c][o][f]) - pred)
                    if dev > tol:
                        bad.append("%s %s eps^%s %s" % (g["display_name"], c, o, f))
                    worst_ratio = max(worst_ratio, dev / tol)
                    worst_rel = max(worst_rel, dev / big)
                # propagated master bound: |c|^k/k! applied to the raw (mu = m_t) bound series (6 printed digits)
                mb = sum(ka[j] * Dec(v["raw|mu=mt"][ORD[i - j]]["master_bound"]) for j in range(i + 1))
                tol = half_ulp(v[c][o]["master_bound"]) + sum(ka[j] * half_ulp(v["raw|mu=mt"][ORD[i - j]]["master_bound"]) for j in range(i + 1))
                d = abs(Dec(v[c][o]["master_bound"]) - mb)
                n += 1
                if d > tol:
                    bad.append("master_bound %s %s eps^%s" % (g["display_name"], c, o))
                if mb:
                    worst_mb = max(worst_mb, d / mb)
        prod = g["producer_python_path"]
        if Dec(prod["chart_transform_max_rel"]) > Dec("1e-50") or Dec(prod["max_rel_diff_values"]) > Dec("1e-35"):
            bad.append("producer internal transform/contraction residual " + g["display_name"])
    const = max(abs(GAMMA - GAMMA_REF), abs(PI - Dec("3.14159265358979323846264338327950288419716939937510582097494459230781640628620899862803482534211706798")))
    if const > Dec("1e-95"):
        bad.append("constants")
    return res(out, "convention_transforms", bad, n,
               {"entries": 3 * NEW * 5 * 2, "max_dev_over_print_rounding_bound": fmt(worst_ratio), "max_dev_over_largest_entry": fmt(worst_rel),
                "max_rel_master_bound_vs_series": fmt(worst_mb), "transform_constants_accuracy": fmt(const),
                "producer_internal_chart_transform_max_rel_le_1e-50": not any("internal" in b for b in bad),
                "rule": "exp = exp(2 gamma_E eps) raw; mu^2 = 1 GeV^2 = exp(2 ln(1/m_t^2) eps) x (mu = m_t); the published 45-digit decimals of every "
                        "chart equal the series transform of raw|mu=mt within the rigorous print-rounding bound (constants to 1e-95); "
                        "master_bound(chart) = |c|^k/k! series of the raw bound within 6-digit print rounding; the producer's own 200-digit "
                        "transform residual (results.json) is <= 1e-50 on every graph"})


def check_uncertainty(ctx, out):
    bad = []
    floor = Dec("2e-15")
    nz = comp = exact = numer = 0
    max_u_over_v, min_margin, max_v_over_u = Dec(0), None, Dec(0)
    at = None
    compat_orders = set()
    for g in ctx.results()["graphs"]:
        for c in CHARTS:
            for o in ORD:
                e = g["values_GeV-2"][c][o]
                v, s = Dec(e["value_2ImS"]), Dec(e["second_minus2ReS"])
                mb, rb, up = Dec(e["master_bound"]), Dec(e["rounding_bound"]), Dec(e["u_propagated"])
                m = max(abs(v), abs(s))
                tin = half_ulp(e["master_bound"]) + half_ulp(e["rounding_bound"])
                if abs(up - (mb + rb)) > half_ulp(e["u_propagated"]) + tin or (up == 0) != (mb + rb == 0):
                    bad.append("u_propagated %s %s %s" % (g["display_name"], c, o))
                ur, us = max(mb + rb, floor * m), mb + rb + floor * m
                tfl = floor * (half_ulp(e["value_2ImS"]) + half_ulp(e["second_minus2ReS"]))
                if abs(Dec(e["u_release"]) - ur) > half_ulp(e["u_release"]) + tin + tfl or \
                        abs(Dec(e["u_sum_with_binary64_floor"]) - us) > half_ulp(e["u_sum_with_binary64_floor"]) + tin + tfl:
                    bad.append("u_release rule %s %s %s" % (g["display_name"], c, o))
                cz = abs(v) <= up and abs(s) <= up
                if e["compatible_with_zero"] != cz:
                    bad.append("compatible_with_zero %s %s %s" % (g["display_name"], c, o))
                gk = "%s|eps^%s" % (g["display_name"], o)
                if cz:
                    comp += 1
                    compat_orders.add(gk)
                    if gk in NUMERICAL:
                        numer += 1
                        if up:
                            max_v_over_u = max(max_v_over_u, m / up)
                    elif v == 0 and s == 0:
                        exact += 1
                    else:
                        bad.append("compatible entry neither exact zero nor disclosed " + gk)
                else:
                    nz += 1
                    if m == 0 or up == 0:
                        bad.append("nonzero entry with zero value or bound " + gk)
                        continue
                    r = up / m
                    if r > max_u_over_v:
                        max_u_over_v, at = r, {"graph": g["display_name"], "chart": c, "order": int(o)}
                    mg = floor * m / up
                    min_margin = mg if min_margin is None or mg < min_margin else min_margin
    D_ = ctx.results()["label_disclosures"]
    got = {"genuinely_nonzero_entries": nz, "compatible_with_zero_entries": comp, "exact_zero_entries": exact,
           "numerical_cancellation_entries": numer, "entries": nz + comp, "max_u_propagated_over_abs_value_on_nonzero": fmt(max_u_over_v),
           "max_u_propagated_over_abs_value_at": at, "min_binary64_floor_margin_on_nonzero": "%.3fe6" % (min_margin / Dec(10 ** 6)),
           "max_abs_value_over_u_propagated_on_numerical_cancellations": "%.2e" % max_v_over_u, "exact_zero_graphs": []}
    want = {"genuinely_nonzero_entries": 328, "compatible_with_zero_entries": 132, "exact_zero_entries": 92, "numerical_cancellation_entries": 40,
            "entries": 460}
    if any(got[k] != w for k, w in want.items()):
        bad.append("entry counts")
    for k in got:
        dk = D_.get(k)
        if k in ("max_abs_value_over_u_propagated_on_numerical_cancellations", "max_u_propagated_over_abs_value_on_nonzero"):
            dk = dk and "%.2e" % Dec(dk)          # 3 significant digits: the review rounded these twice
            got[k] = "%.2e" % Dec(got[k])
        if dk != got[k]:
            bad.append("disclosure %s: %s vs %s" % (k, dk, got[k]))
    if sorted(D_["numerical_cancellation_graph_orders"]) != sorted(NUMERICAL) or not set(NUMERICAL) <= compat_orders:
        bad.append("numerical cancellation list")
    if "%.2e" % (Dec(1) / max_v_over_u) != "8.07e+04" or D_["d0_vacuous_sector_overlap"] != 0 or D_["d0_disclosure_required"] is not False or D_["t2_zt2_rows_reached"] != 0:
        bad.append("cover of numerical cancellations or D0/T2 disclosures")
    return res(out, "uncertainty_and_disclosures", bad, 460 * 4 + len(got),
               {k: got[k] for k in got},)


def check_labels(ctx, out):
    bad = []
    res_, rt = ctx.results(), ctx.json("fixtures/release-table.json")
    readme = ctx.text("README.md")
    for src, labs in (("results.json", res_["labels_required"]), ("fixtures/release-table.json", rt["labels_required"])):
        if [sha_s(x) for x in labs] != LABEL_SHA:
            bad.append(src + " labels differ from the review's 6 labels")
    if sha(canon(rt["required_label_set"])) != LABEL_SET_SHA or ["%s: %s" % (x["label"], x["text"]) for x in rt["required_label_set"]] != res_["labels_required"]:
        bad.append("required_label_set differs from the review's release_ruling.required_label_set")
    for i, x in enumerate(res_["labels_required"]):
        if x not in readme:
            bad.append("README label %d" % (i + 1))
    return res(out, "release_labels", bad, 6 * 4, {"labels": len(res_["labels_required"]),
                                                   "verbatim_in": ["results.json", "fixtures/release-table.json", "README.md"],
                                                   "names": [x.split(": ")[0] for x in res_["labels_required"]],
                                                   "rule": "sha256 of each label equals the review's label, in order; the label set equals the review's"})


def check_release(ctx, out):
    bad = []
    res_, rt, idn, man = ctx.results(), ctx.json("fixtures/release-table.json"), ctx.json("identity.json"), ctx.json("manifest.json")
    decs = [g["decision"] for g in rt["graphs"]] + [g["decision"] for g in res_["graphs"]]
    if decs.count("release-with-label") != 2 * NEW or len(decs) != 2 * NEW:
        bad.append("decisions")
    if res_["dispositions"] != DISPOSITIONS or man["dispositions"] != DISPOSITIONS or {k: rt["release_summary"][k] for k in DISPOSITIONS} != DISPOSITIONS:
        bad.append("dispositions")
    if rt["verdict"] != "PASS-WITH-FINDINGS" or res_["verdict_of_the_independent_review"] != "PASS-WITH-FINDINGS":
        bad.append("verdict")
    if any(g["dashboard_move"] != MOVE for g in rt["graphs"] + res_["graphs"]):
        bad.append("moves")
    if any(g["dashboard_status_before"] != "not_started" or g["dashboard_status_after"] != "complete (release with label)" for g in idn["graphs"]):
        bad.append("identity statuses")
    models = ("Claude Opus 5.5", "Gemini 4 Neon", "Claude Opus 5.5")
    for src in (res_, man):
        if (src["producer_model"], src["independent_reviewer_model"], src["release_steward_model"]) != models:
            bad.append("models")
    return res(out, "release_table", bad, 2 * NEW * 2 + 6,
               {"release": decs.count("release") // 2, "release-with-label": decs.count("release-with-label") // 2,
                "withhold": decs.count("withhold") // 2, "verdict": rt["verdict"], "dashboard_moves": {"cell": CELL, MOVE: NEW}})


def check_exposure(ctx, out):
    """0 D0 vacuous-sector words and 0 T2/ZT2 rows: the explicit clearance of review labels 3 and 5"""
    bad = []
    rt, gm = ctx.json("fixtures/release-table.json"), ctx.graphs()
    if rt["d0_disclosure_required"] is not False or rt["t2_single_route_label_required"] is not False:
        bad.append("release-table D0/T2 flags")
    for r in rt["graphs"]:
        c = r["review_columns"]
        g = gm.get(r["stable_id"])
        if c["d0_vacuous_sector_words"] != 0:
            bad.append("D0 vacuous-sector words " + r["display_name"])
        if c["rows_t2direct"] != 0 or g is None or any(" at t2direct" in u or u.startswith(("T2[", "ZT2[")) for u in g["rows_used"]):
            bad.append("T2/ZT2 rows " + r["display_name"])
        if g is not None and (c["rows_bank"], c["rows_direct_non_public"]) != (g["rows_by_route"]["bank"], g["rows_by_route"]["direct"]):
            bad.append("route columns " + r["display_name"])
        want_num = [x for x in NUMERICAL if x.split("|")[0] == r["display_name"]]
        if sorted(c["numerical_cancellation_graph_orders"]) != sorted(want_num) or c["generator_label"] != PIN_GRAPHS.get(r["stable_id"], [None] * 4)[3]:
            bad.append("review columns " + r["display_name"])
    readme = ctx.text("README.md")
    if "0 D0 vacuous-sector overlap" not in readme or "no D0 withhold disclosure" not in readme or "0 T2/ZT2 rows" not in readme:
        bad.append("README clearance statements")
    return res(out, "d0_and_t2_exposure", bad, 3 * NEW + 3, {"d0_vacuous_sector_words": 0, "t2_zt2_rows": 0, "d0_disclosure_required": False})


def check_catalogue(ctx, out):
    cat = ctx.json("catalogue_entries.json")
    bad = []
    ids = [s["id"] for s in cat["sources"]]
    if len(ids) != len(set(ids)):
        bad.append("duplicate ids")
    prefix = PKG + "/"
    for s in cat["sources"]:
        p = s["path"]
        if not p.startswith(prefix) or p[len(prefix):] not in (set(ctx.files) | {"verification_summary.json"}) or s.get("revision") is not None:
            bad.append("source " + s["id"])
    mv = cat["dashboard_moves"]
    if mv["cell"] != CELL or len(mv["graphs"]) != NEW or {g["stable_id"] for g in mv["graphs"]} != set(PIN_GRAPHS) \
            or any(g["from"] != "not_started" or g["to"] != "complete (release with label)" for g in mv["graphs"]) \
            or mv["counts"]["total"] != "2,228 -> 2,251 / 4,482 (50.2%)" or mv["counts"][CELL] != "1,372 -> 1,395 / 3,313" \
            or mv["counts"]["M292c53ee32"] != "333 -> 356 / 356 (100.0%)":
        bad.append("moves")
    return res(out, "catalogue_entries", bad, len(ids) + NEW, {"sources": len(ids), "moves": len(mv["graphs"]),
                                                              "rule": "every path is a file of this package, unique ids, revision left to the dashboard steward"})


def private(b):
    t = b.decode("utf-8", "replace")
    low = t.lower()
    toks = set(TOKEN_RE.findall(low)) | set(re.findall(r"[a-z0-9]+", low))
    if any(sha_s(w) in BANNED_TOKEN_SHA for w in toks):
        return "private word"
    if any(sha_s(w.lower()) in BANNED_ROOT_SHA for w in set(ROOT_RE.findall(t))):
        return "private path root"
    chars = set(t)
    if any(sha_s(ch) == BANNED_CHAR_SHA for ch in chars):
        return "at-sign"
    tilde = [ch for ch in chars if sha_s(ch) == TILDE_SHA]
    if tilde and (tilde[0] + "/") in t:
        return "home-relative path"
    if any(m.group(0) != "gg" for m in DOUBLE_RE.finditer(t)):
        return "two-letter label"
    if JOBID_RE.search(t):
        return "batch-number-like number"
    for line in t.splitlines():
        if STRICT_RE.search(line):
            return "public rule"
    return None


def check_hygiene(ctx, out):
    flagged, n = {}, 0
    for rel_ in sorted(ctx.files):
        key = ("priv", sha(ctx.files[rel_]))
        if key not in CACHE:
            try:
                CACHE[key] = private(ctx.raw(rel_))
            except Exception as e:
                CACHE[key] = "unreadable " + type(e).__name__
        n += 1
        if CACHE[key]:
            flagged[rel_] = CACHE[key]
    return res(out, "privacy", sorted(flagged), n,
               {"files": n, "files_with_private_strings": flagged,
                "rule": "scanner 1: sha256-matched words (user, host, cluster and batch-system words, run labels, batch numbers), sha256-matched private "
                        "path roots, the at-sign and home-relative paths (sha256-matched characters), no doubled-letter label other than the physics 'gg', "
                        "no batch-number-like number; scanner 2: the public af9c6947 line rule; every file, decompressed .gz files included; the "
                        "generated summary text is scanned before it is written or compared"})


CHECKS = [check_manifest, check_identity, check_coefficients, check_values, check_transforms, check_uncertainty, check_labels, check_release,
          check_exposure, check_catalogue, check_hygiene]


def run_checks(ctx):
    out = {}
    for f in CHECKS:
        try:
            f(ctx, out)
        except Exception as e:      # a crash on tampered input counts as a failure of that check
            out[f.__name__[6:]] = {"pass": False, "compared": 0, "measured": {"failures": ["exception " + type(e).__name__ + ": " + str(e)[:120]]}}
    return out


def detect(fn, ctx):
    try:
        bad = fn(ctx, {})
    except Exception as e:
        bad = ["exception " + type(e).__name__]
    return bad


# ============================================================================================ priors (stdout only)
def prior_keys(o):
    g = o["graphs"]
    it = g.values() if isinstance(g, dict) else g
    out = set()
    for x in it:
        if isinstance(x.get("key"), str):
            out.add(tuple(x["key"].split("|")))
        else:
            out.add((x["stable_id"], x["cell"]))
    return out


def check_priors(ctx, inject=None):
    """only when the prior packages sit next to this one; reported on stdout, not in verification_summary.json"""
    rep, bad = {}, []
    ours = {(s, CELL) for s in PIN_GRAPHS}
    rows = ctx.json("identity.json")["dashboard_snapshot"]["M292c53ee32_rows"]
    complete = {tuple(r.split("|")[:2]) for r in rows if r.endswith("|complete")}
    m292_prior = set()
    present = 0
    for rel_, (h, n, is_m292) in PRIOR_IDENTITY.items():
        p = os.path.normpath(os.path.join(HERE, "..", rel_))
        pkg = rel_.split("/")[0]
        if not os.path.isfile(p):
            rep[pkg] = "absent"
            continue
        present += 1
        with open(p, "rb") as fh:
            b = fh.read()
        keys = prior_keys(json.loads(b.decode())) | set((inject or {}).get(pkg, ()))
        ov = sorted(keys & ours)
        ov_sid = sorted({k[0] for k in keys if k[1] == CELL} & set(PIN_GRAPHS))
        okp = sha(b) == h and len(keys) == n and not ov and not ov_sid and (not is_m292 or keys <= complete)
        rep[pkg] = {"identity_sha256_ok": sha(b) == h, "keys": len(keys), "overlap_composite_keys": len(ov), "overlap_stable_ids_in_cell": len(ov_sid),
                    "M292c53ee32_keys_complete_at_snapshot": (keys <= complete) if is_m292 else "n/a (other family)"}
        if is_m292:
            m292_prior |= keys
        if not okp:
            bad.append(pkg)
    rep["mode"] = "with-priors" if present == len(PRIOR_IDENTITY) else ("standalone" if present == 0 else "partial-priors")
    if present:
        rep["M292c53ee32_prior_keys_in_these_packages"] = len(m292_prior)
        rep["M292c53ee32_complete_at_snapshot"] = len(complete)
        rep["closure"] = "%d + %d = %d / 356" % (len(complete), len(ours), len(complete | ours))
        if len(complete) != 333 or complete & ours or len(complete | ours) != 356 or (present == len(PRIOR_IDENTITY) and len(m292_prior) != 309):
            bad.append("closure")
    conv = os.path.normpath(os.path.join(HERE, CONVENTIONS_REL))
    if os.path.isfile(conv):
        with open(conv, "rb") as fh:
            b = fh.read()
        c = json.loads(b.decode())
        same = sha(b) == CONVENTIONS_SHA and c["event"]["chart_v12_v23_v34_v45_v15_mTsq_qsq"] == CHART and \
            all({f["name"]: f["python"] for f in c["roots"]["formulas"]}.get(k) == v for k, v in ROOTS.items())
        rep["embedded_root_formulas_equal_repository_conventions"] = same
        if not same:
            bad.append("conventions")
    return rep, bad


# ============================================================================================ controls
def edit_coef(ctx, sid, fn):
    d = copy.deepcopy(ctx.coef(sid))
    fn(d)
    ctx.files[ctx.coef_rel(sid)] = gzip.compress(json.dumps(d).encode(), 9, mtime=0)
    ctx._cache.pop(ctx.coef_rel(sid), None)


def edit_graph(ctx, name, fn):
    def f(r):
        fn(next(g for g in r["graphs"] if g["display_name"] == name))
    ctx.edit("results.json", f)


def controls(ctx):
    out = {}
    by_name = {v[0]: s for s, v in PIN_GRAPHS.items()}
    first = sorted(PIN_GRAPHS)[0]

    def ctl(name, target, change, check, bad):
        out[name] = {"target": target, "change": change, "check": check, "detected": bool(bad), "failures_reported": len(bad)}

    def other_key_swap(n):
        def f(i):
            g = next(x for x in i["graphs"] if x["display_name"] == n)
            g["stable_id"] = CLASHES[n][1]
        return f

    # 1 byte flip inside a compressed coefficient file
    c = fresh(ctx)
    b = bytearray(c.files[c.coef_rel(first)])
    b[len(b) // 2] ^= 0x01
    c.files[c.coef_rel(first)] = bytes(b)
    ctl("coefficient_file_byte_flip", "fixtures/coefficients/<first>.json.gz", "one byte of the gzip stream flipped", "manifest_and_pins", detect(check_manifest, c))
    # 2 one byte appended to identity.json
    c = fresh(ctx)
    c.files["identity.json"] += b" "
    ctl("file_hash_tamper", "identity.json", "one space appended", "manifest_and_pins", detect(check_manifest, c))
    # 3 non-public master pin changed
    c = fresh(ctx)
    c.edit("manifest.json", lambda m: m["masters"].__setitem__("non_public_direct_t1_master_file_sha256", "0" * 64))
    ctl("direct_t1_pin_tamper", "manifest.json", "sha256 of the non-public direct-chart T1 master file replaced", "manifest_and_pins", detect(check_manifest, c))
    # 4 a value shifted by 1e-30 relative
    c = fresh(ctx)

    def shift(g):
        e = g["values_GeV-2"]["raw|mu=mt"]["0"]
        e["value_2ImS"] = str(Dec(e["value_2ImS"]) * (1 + Dec("1e-30")))
    edit_graph(c, PIN_GRAPHS[first][0], shift)
    ctl("value_shift_1e-30", "results.json", "one raw|mu=mt eps^0 value x (1 + 1e-30)", "manifest_and_pins + convention_transforms",
        detect(check_manifest, c) + detect(check_transforms, c))
    # 5 convention blocks swapped
    c = fresh(ctx)

    def swap(g):
        v = g["values_GeV-2"]
        v["exp|mu=mt"], v["raw|mu2=1"] = v["raw|mu2=1"], v["exp|mu=mt"]
    edit_graph(c, "D0922", swap)
    ctl("convention_blocks_swapped", "results.json", "exp|mu=mt and raw|mu2=1 blocks of D0922 swapped", "convention_transforms", detect(check_transforms, c))
    # 6 wrong sign of the scale logarithm
    c = fresh(ctx)
    cv = dict(C_OF)
    cv["raw|mu2=1"], cv["exp|mu2=1"] = -L_MU, 2 * GAMMA - L_MU
    ctl("convention_scale_log_negated", "verify.py constants", "2 ln(1/m_t^2) replaced by its negative", "convention_transforms",
        detect(lambda x, o: check_transforms(x, o, cv), c))
    # 7 label reworded
    c = fresh(ctx)
    c.edit("results.json", lambda r: r["labels_required"].__setitem__(2, r["labels_required"][2].replace("Values cannot", "Values can")))
    ctl("label_reworded", "results.json", "label 3 reworded", "release_labels", detect(check_labels, c))
    # 8 README label truncated
    c = fresh(ctx)
    lab = ctx.results()["labels_required"][5]
    c.files["README.md"] = ctx.files["README.md"].replace(lab.encode(), lab[:60].encode())
    ctl("readme_label_truncated", "README.md", "label 6 truncated", "release_labels", detect(check_labels, c))
    # 9 new_graph_count tamper
    c = fresh(ctx)
    c.edit("manifest.json", lambda m: m.__setitem__("new_graph_count", 24))
    ctl("new_graph_count_24", "manifest.json", "new_graph_count set to 24", "identity_and_counts", detect(check_identity, c))
    # 10 post-dashboard counts
    c = fresh(ctx)
    c.edit("results.json", lambda r: r["dashboard_move"].__setitem__("public_counts_after", [2252, 4482]))
    ctl("post_dashboard_counts_wrong", "results.json", "public counts after set to 2252 / 4482", "identity_and_counts", detect(check_identity, c))
    # 11-13 cross-cell key swaps
    for n in ("D0922", "D0928", "D0936"):
        c = fresh(ctx)
        c.edit("identity.json", other_key_swap(n))
        ctl("cross_cell_key_swap_" + n, "identity.json", n + ": stable_id replaced by that of the gg-two_loop_born-1 graph of the same name",
            "identity_and_counts", detect(check_identity, c))
    # 14 cell swap in results.json
    c = fresh(ctx)
    edit_graph(c, "D0928", lambda g: g["key"].__setitem__("cell", OTHER_CELL))
    ctl("cross_cell_cell_swap_D0928", "results.json", "D0928 keyed in gg-two_loop_born-1", "identity_and_counts", detect(check_identity, c))
    # 15 missing clash disclosure
    c = fresh(ctx)
    c.edit("identity.json", lambda i: i.__setitem__("display_name_clashes", [x for x in i["display_name_clashes"] if x["display_name"] != "D0954"]))
    ctl("clash_disclosure_removed_D0954", "identity.json", "the D0954 display-name clash removed", "identity_and_counts", detect(check_identity, c))
    # 16 generator offset hidden
    c = fresh(ctx)
    c.edit("identity.json", lambda i: i["generator_label_offsets"]["offsets"][0].__setitem__("generator_label", i["generator_label_offsets"]["offsets"][0]["display_name"]))
    ctl("generator_offset_hidden", "identity.json", "first generator label set equal to its display name", "identity_and_counts", detect(check_identity, c))
    # 17 duplicate key
    c = fresh(ctx)
    c.edit("identity.json", lambda i: i["graphs"][1].__setitem__("stable_id", i["graphs"][0]["stable_id"]))
    ctl("duplicate_key", "identity.json", "second graph given the first graph's stable_id", "identity_and_counts", detect(check_identity, c))
    # 18 T2 row injection
    c = fresh(ctx)
    s0 = by_name["D0924"]

    def inject_t2(d):
        r = copy.deepcopy(d["rows"][0])
        r["route"], r["label"] = "t2direct", "T2[3]"
        d["rows"].append(r)
    edit_coef(c, s0, inject_t2)
    edit_graph(c, "D0924", lambda g: (g["rows_used"].append("T2[3] at t2direct"), g["rows_by_route"].__setitem__("t2direct", 1)))
    ctl("t2_row_injection", "fixtures/coefficients/<D0924>.json.gz + results.json", "a T2 row (route t2direct) added consistently", "exact_coefficients + d0_and_t2_exposure",
        detect(check_coefficients, c) + detect(check_exposure, c))
    # 19 D0 sector injection
    c = fresh(ctx)
    c.edit("fixtures/release-table.json", lambda r: r["graphs"][4]["review_columns"].__setitem__("d0_vacuous_sector_words", 1))
    ctl("d0_sector_injection", "fixtures/release-table.json", "one graph marked as using 1 D0 vacuous-sector word", "d0_and_t2_exposure", detect(check_exposure, c))
    # 20 radicand tampered
    c = fresh(ctx)

    def rad(d):
        r = next(r for r in d["rows"] if r["root"])
        r["root_argument_exact"] = str(Fr(r["root_argument_exact"]) + 1)
    sr = next(s for s in sorted(PIN_GRAPHS) if any(r["root"] for r in ctx.coef(s)["rows"]))
    edit_coef(c, sr, rad)
    ctl("root_radicand_tampered", "fixtures/coefficients/<a graph with roots>.json.gz", "one radicand + 1", "exact_coefficients", detect(check_coefficients, c))
    # 21 direct radicand evaluated at the archived chart (chart mix-up)
    c = fresh(ctx)

    def mix(d):
        r = next(r for r in d["rows"] if r["root"] == "sqrtG1" and r["route"] == "direct")
        r["root_argument_exact"] = str(RADICAND[("bank", "sqrtG1")])
    sg = next(s for s in sorted(PIN_GRAPHS) if any(r["root"] == "sqrtG1" and r["route"] == "direct" for r in ctx.coef(s)["rows"]))
    edit_coef(c, sg, mix)
    ctl("direct_radicand_at_archived_chart", "fixtures/coefficients/<a direct sqrtG1 graph>.json.gz", "direct-route sqrtG1 radicand replaced by the archived-chart one",
        "exact_coefficients", detect(check_coefficients, c))
    # 22 non-reduced rational and nonzero real part
    c = fresh(ctx)

    def unred(d):
        r = d["rows"][0]
        o = sorted(r["C"])[0]
        x = Fr(r["C"][o][1])
        r["C"][o][1] = "%d/%d" % (2 * x.numerator, 2 * x.denominator) if x else "0/2"
        r["C"][o][0] = "1/3"
    edit_coef(c, first, unred)
    ctl("laurent_coefficient_tampered", "fixtures/coefficients/<first>.json.gz", "one coefficient unreduced and a real part set to 1/3", "exact_coefficients",
        detect(check_coefficients, c))
    # 23 numerical cancellation hidden: a structurally nonzero order declared exact zero
    c = fresh(ctx)
    c.edit("results.json", lambda r: r["label_disclosures"].__setitem__("numerical_cancellation_graph_orders", r["label_disclosures"]["numerical_cancellation_graph_orders"][1:]))
    ctl("numerical_cancellation_hidden", "results.json", "one numerical cancellation removed from the disclosure", "uncertainty_and_disclosures",
        detect(check_uncertainty, c))
    # 24 uncertainty halved
    c = fresh(ctx)

    def half(g):
        e = g["values_GeV-2"]["exp|mu=mt"]["-1"]
        e["u_release"] = fmt(Dec(e["u_release"]) / 2)
    edit_graph(c, "D0930", half)
    ctl("u_release_halved", "results.json", "one released uncertainty halved", "uncertainty_and_disclosures", detect(check_uncertainty, c))
    # 25 compatible flag flipped
    c = fresh(ctx)
    edit_graph(c, "D3502", lambda g: g["values_GeV-2"]["raw|mu2=1"]["-2"].__setitem__("compatible_with_zero", False))
    ctl("compatible_with_zero_flag_cleared", "results.json", "D3502 raw|mu2=1 eps^-2 compatible_with_zero set false", "uncertainty_and_disclosures",
        detect(check_uncertainty, c))
    # 26 floor margin disclosure
    c = fresh(ctx)
    c.edit("results.json", lambda r: r["label_disclosures"].__setitem__("min_binary64_floor_margin_on_nonzero", "2.592e6"))
    ctl("floor_margin_disclosure", "results.json", "disclosed floor margin set to 2.592e6", "uncertainty_and_disclosures", detect(check_uncertainty, c))
    # 27 decision withhold
    c = fresh(ctx)
    c.edit("fixtures/release-table.json", lambda r: r["graphs"][0].__setitem__("decision", "withhold"))
    ctl("decision_withhold", "fixtures/release-table.json", "one decision set to withhold", "release_table", detect(check_release, c))
    # 28 catalogue missing file
    c = fresh(ctx)
    c.edit("catalogue_entries.json", lambda k: k["sources"][0].__setitem__("path", PKG + "/missing.md"))
    ctl("catalogue_missing_file", "catalogue_entries.json", "a source path to a missing file", "catalogue_entries", detect(check_catalogue, c))
    # 29 prior key overlap (synthetic injection, runs standalone too)
    c = fresh(ctx)
    rep, bad = check_priors(c, inject={"m292c53ee32-b46-batchA-T2": [(first, CELL)]})
    if rep["mode"] == "standalone":       # no prior files: emulate the overlap test on the snapshot rows
        rows = c.json("identity.json")["dashboard_snapshot"]["M292c53ee32_rows"]
        complete = {tuple(r.split("|")[:2]) for r in rows if r.endswith("|complete")} | {(first, CELL)}
        bad = ["closure"] if complete & {(s, CELL) for s in PIN_GRAPHS} else []
    ctl("prior_key_overlap", "prior packages / snapshot rows", "one key of this package injected into the batchA-T2 key set", "priors and family closure",
        ["overlap"] if bad else [])
    # 30 family snapshot row flipped
    c = fresh(ctx)

    def flip_row(i):
        rows = i["dashboard_snapshot"]["M292c53ee32_rows"]
        k = next(j for j, r in enumerate(rows) if r.endswith("|complete"))
        rows[k] = rows[k].rsplit("|", 1)[0] + "|not_started"
    c.edit("identity.json", flip_row)
    ctl("family_row_flipped", "identity.json", "one complete M292c53ee32 snapshot row set to not_started (closure 332 + 23)", "identity_and_counts", detect(check_identity, c))
    # 31-34 privacy
    c = fresh(ctx)
    c.files["README.md"] = ctx.files["README.md"] + chr(64).encode() + b"\n"
    ctl("privacy_at_sign", "README.md", "an at-sign appended", "privacy", detect(check_hygiene, c))
    c = fresh(ctx)
    c.edit("identity.json", lambda i: i.__setitem__("note_" + CANARY, "x"))
    ctl("privacy_word", "identity.json", "a digest-matched word added as a key", "privacy", detect(check_hygiene, c))
    c = fresh(ctx)
    edit_coef(c, first, lambda d: d.__setitem__("note", chr(81) * 2))
    ctl("privacy_two_letter_label_inside_gzip", "fixtures/coefficients/<first>.json.gz", "a doubled capital-letter label inside a compressed fixture", "privacy",
        detect(check_hygiene, c))
    c = fresh(ctx)
    c.edit("manifest.json", lambda m: m.__setitem__("note", "a " + "sche" + "duler run"))
    ctl("privacy_public_rule_word", "manifest.json", "a word of the public af9c6947 rule added", "privacy", detect(check_hygiene, c))
    return out


# ============================================================================================ main
def summary(ctx):
    checks = run_checks(ctx)
    ctrl = controls(ctx)
    s = {"schema": NAME + "/verification-summary/v1", "package": PKG, "verifier": "verify.py (Python standard library only, offline)",
         "scope": "23 gg n_l^0 graphs, cell gg-two_loop_born-0, key (stable_id, cell), 460 entries (4 charts x eps^-4..eps^0), 1,022 exact Laurent coefficients",
         "new_graph_count": NEW, "post_dashboard_counts": COUNTS_AFTER,
         "non_public_direct_t1_master_file": {"sha256": DIRECT_T1_SHA, "shipped": False,
                                              "consequence": "values cannot be rebuilt offline from public inputs alone; verify.py checks every relation that does not need its numbers"},
         "checks": checks, "negative_controls": ctrl,
         "summary": {"checks": len(checks), "checks_passed": sum(1 for v in checks.values() if v["pass"]), "controls": len(ctrl),
                     "controls_detected": sum(1 for v in ctrl.values() if v["detected"]),
                     "all_pass": all(v["pass"] for v in checks.values()) and all(v["detected"] for v in ctrl.values())}}
    return s, (json.dumps(s, indent=1, ensure_ascii=False) + "\n").encode()


def write_manifest(ctx):
    lines = ["%s  %s" % (sha(ctx.files[k]), k) for k in sorted(ctx.files) if k not in ("MANIFEST.sha256", "verification_summary.json")]
    return ("\n".join(lines) + "\n").encode()


def main():
    write = "--write" in sys.argv[1:]
    ctx = Ctx()
    if write:
        ctx.files["MANIFEST.sha256"] = write_manifest(ctx)
    s, text = summary(ctx)
    leak = private(text)
    if leak:
        print("generated summary fails the privacy scan:", leak)
        return 1
    rep, pbad = check_priors(ctx)
    for k, v in s["checks"].items():
        print("%-28s %s  compared=%s" % (k, "PASS" if v["pass"] else "FAIL " + json.dumps(v["measured"].get("failures"))[:300], v["compared"]))
    print("negative controls: %d/%d detected" % (s["summary"]["controls_detected"], s["summary"]["controls"]))
    for k, v in s["negative_controls"].items():
        if not v["detected"]:
            print("  NOT DETECTED:", k)
    print("priors:", json.dumps(rep, sort_keys=True))
    if not s["summary"]["all_pass"]:
        print("FAIL")
        return 1
    if pbad:
        print("FAIL priors:", pbad)
        return 1
    if write:
        for rel_, b in (("MANIFEST.sha256", ctx.files["MANIFEST.sha256"]), ("verification_summary.json", text)):
            with open(os.path.join(HERE, rel_), "wb") as fh:
                fh.write(b)
        print("wrote MANIFEST.sha256 and verification_summary.json")
        return 0
    try:
        with open(os.path.join(HERE, "verification_summary.json"), "rb") as fh:
            have = fh.read()
    except OSError:
        have = None
    if have != text:
        print("FAIL: verification_summary.json does not regenerate byte for byte")
        return 1
    print("verification_summary.json regenerated byte for byte")
    print("ALL PASS (%d checks, %d negative controls, mode %s)" % (s["summary"]["checks"], s["summary"]["controls"], rep["mode"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
