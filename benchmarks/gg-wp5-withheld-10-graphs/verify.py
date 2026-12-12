#!/usr/bin/env python3
"""Standard-library verifier of the gg WP5 withheld-graph release: 10 two-loop g g -> t tbar H graphs (massless bubble inserted into
a one-loop box host) released with label at the archived event only (sqrt(s) = 500 GeV, m_t = 173.3 GeV):
  Set A (family X4d7f8148ea, hosts D0158, D0162, D0164): 3 light-quark-loop graphs (n_l^1, gg-two_loop_born-1) and 6 ghost-loop and
        gluon-loop graphs (n_l^0, gg-two_loop_born-0);
  Set B (family X9e7ebc6e72, host D0468): the light-quark-loop graph D0468 (n_l^1) only, with the reduced-precision label.
Values and uncertainties are the producers' per-graph entries, unchanged; the release table is the independent review's binding
release_table.rows (release-with-label 10, withhold 8). The 8 other reviewed graphs and every 1 TeV event are withheld: none of their
values, uncertainties, M or host-piece numbers ships. Every graph is keyed by (stable_id, cell).

Run from a checkout or a clean `git archive` of the repository (no network, no third-party module):
    python3 -B verify.py            # all checks and negative controls; results.json must regenerate byte-identically; exit 0 = pass
    python3 -B verify.py --write    # regenerate results.json (release steward only)

Privacy checks compare sha256 digests only: this file holds no private word, path, two-letter label or host name in plain text.

Checks (each recorded in results.json):
  manifest          sha256 of every shipped file against MANIFEST.sha256; no unlisted or missing file
  provenance        pinned input sha256 (review, both producer records), review content sha256, record chain, per-entry sha256
  selection         exactly the 10 released keys and the 8 withheld keys in every fixture; archived event only; 4 + 6 by cell, 9 + 1 by set
  identity          stable ids (32 hex, unique), keys stable_id|cell, cell from the bubble, dashboard rows at the snapshot (not_started),
                    display-name clashes with other graphs in the other cell (other stable ids, complete)
  central_values    every released entry equals the producer record's entry (sha256 of the canonical entry, pinned)
  structure         4 charts x 3 parts x eps^-4..eps^0, finite; U_abs = max u_abs; U_over_M = U_abs / M; M = max |graph coefficient|;
                    max_U_over_M; graph = metric + longitudinal; max U/M <= 1e-3
  chart_transport   mu2=1 exp = exact exp(2 gamma_E eps) transport of mu2=1 raw; mu=mt deviations from the exact (m_t^2)^(2 eps)
                    transport equal the audit's and are <= 1e-6 of the chart part's largest coefficient
  mu_mt_allowance   allowance_supported = max(u_producer, transport deviation) at every mu=mt entry; the raised entries exactly as listed
                    (eps^-4, eps^-3 only); the audit label recomputed
  bubble_relation   on the three complete Set A hosts the ghost-loop and gluon-loop graphs equal (C_A/T_F) c_X/c times the light-quark-loop
                    graph, metric and longitudinal, as exact series in eps
  producer_status   the producers' near-cancellation labels, eps^0 relative uncertainties and status strings recomputed from the values
  release_labels    binding labels verbatim (sha256 pinned per graph), the near-cancellation label of D0468 equal to the producer status,
                    the reduced-precision label equal to the review statistic; steward labels (archived only, mu=mt transport, numerator
                    independence, partners withheld, supplementary run) recomputed; release-wide labels pinned
  review_rows       review PASS 60/60 with sign confirmed and clean longitudinal eps^-3 for every released graph; reviewer U/M (Set A
                    <= 1.4e-5; D0468 in (1e-4, 1e-3)); M and max U/M equal to the released entries; anchors; negative-control bites;
                    release rule recomputed; table counts
  withheld          no withheld key carries a number; no number of any file (decompressed) has a digest in fixtures/withheld-digests
  catalogue         catalogue entries are files of this package, 10 moves, 8 stay; expected dashboard counts 2,038 / 4,482
  privacy           every file (decompressed .gz included): sha256-matched words, private path roots, the at-sign, home-relative paths,
                    doubled-letter labels (other than the physics 'gg'), batch-identifier-like numbers
  readme            every stable id, display name and required statement appears in README.md
Negative controls (in memory; each must make exactly its stated checks fail): see CONTROLS.
"""
import argparse
import copy
import gzip
import hashlib
import json
import math
import re
import sys
from fractions import Fraction as F
from pathlib import Path

HERE = Path(__file__).resolve().parent
PKG = "benchmarks/" + HERE.name + "/"
PIN_INPUTS = {
    "independent review (binding release table)": "d8bdb8f33a421e2e4c944a05fc58d89bd766cbda9e29093fac650ff1a629973b",
    "producer record, set A (X4d7f8148ea, box batch 2)": "1084356ee2ba64b29378367ae0360be40dbeb308c08a079568ebcda8c8a895be",
    "producer record, set B (X9e7ebc6e72, third-order lane)": "20d97d732193da0e19c7653928139b6c010f6856fad43681b563c0562e8728f4",
}
REVIEW_CONTENT_SHA = "bf42365d94307679297f2d5c4069b700e2d0576541909abfb61bce78d1e448d2"
SNAPSHOT = "0c3a188c2b84c4a1242601d75bd35fe90cb878d1"
# (graph, stable_id, cell, host, set, bubble), in release order
RELEASED = [
    ("D0158", "e4095d531a9803611b694e375fd0875a", "gg-two_loop_born-1", "D0158", "A", "light-quark loop"),
    ("D0266", "30d0ad5cf303c1ef18297703d1af4a24", "gg-two_loop_born-0", "D0158", "A", "ghost loop"),
    ("D0548", "312785467c6b98db5fbd7de294544214", "gg-two_loop_born-0", "D0158", "A", "gluon loop"),
    ("D0162", "bdbf8972446b7a2b3d0d7e9a8cc75b28", "gg-two_loop_born-1", "D0162", "A", "light-quark loop"),
    ("D0271", "06102cc44451e151d078a628278fd44e", "gg-two_loop_born-0", "D0162", "A", "ghost loop"),
    ("D0561", "e7056cb68f086a4d5d9a65c4faba1cae", "gg-two_loop_born-0", "D0162", "A", "gluon loop"),
    ("D0164", "d623400919fa96f1b270dd95f31cbb12", "gg-two_loop_born-1", "D0164", "A", "light-quark loop"),
    ("D0272", "6e56be5bf861a3672b220246ffd09d6c", "gg-two_loop_born-0", "D0164", "A", "ghost loop"),
    ("D0562", "d2ae05045e8edc833aded7a6db9d915c", "gg-two_loop_born-0", "D0164", "A", "gluon loop"),
    ("D0468", "2249c739942f42c0b2153f77e36b6a59", "gg-two_loop_born-1", "D0468", "B", "light-quark loop"),
]
WITHHELD = [
    ("D0459", "27701b923d8c374eed939f2666ed4917", "gg-two_loop_born-1", "flagged"),
    ("D0349", "7784963c3ac08410c74a2f4ad6696401", "gg-two_loop_born-0", "flagged"),
    ("D0827", "8bb950a1ee950dde5ad4e5f1ffd5082f", "gg-two_loop_born-0", "flagged"),
    ("D0357", "687b403d2acf3eaaaa5a8b3b68492e03", "gg-two_loop_born-0", "precision"),
    ("D0841", "1824cc50f9200710dd0f3368164d1cd1", "gg-two_loop_born-0", "precision"),
    ("D0496", "ed126a8880eef24a6a41ab2afc4974db", "gg-two_loop_born-1", "flagged"),
    ("D0385", "19a040876f7f40d8d0f69f7982ed456d", "gg-two_loop_born-0", "flagged"),
    ("D0883", "253e9732ae57e35e3b03e64e2c4f4e03", "gg-two_loop_born-0", "flagged"),
]
REL_KEYS = ["%s|%s" % (s, c) for _, s, c, _, _, _ in RELEASED]
WH_KEYS = ["%s|%s" % (s, c) for _, s, c, _ in WITHHELD]
GRAPH = {g: (s, c, h, st, b) for g, s, c, h, st, b in RELEASED}
SET_A_HOSTS = {"D0158": ["D0158", "D0266", "D0548"], "D0162": ["D0162", "D0271", "D0561"], "D0164": ["D0164", "D0272", "D0562"]}
FAMILY = {"A": "X4d7f8148ea", "B": "X9e7ebc6e72"}
CELL = {"light-quark loop": "gg-two_loop_born-1", "ghost loop": "gg-two_loop_born-0", "gluon loop": "gg-two_loop_born-0"}
EV = "archived"
MT = 173.3
EG = 0.5772156649015329
ORD = [-4, -3, -2, -1, 0]
CH = ("mu2=1|exp", "mu2=1|raw", "mu=mt|exp", "mu=mt|raw")
PARTS = ("graph", "longitudinal", "metric")
EXPECTED_COUNTS = {"after": 2038, "of": 4482, "pending": 18, "moves": 10}
CLASHES = {"D0158": "4bb186a0020962e65c75ba6edc214183", "D0162": "bfc190192bb2c222e760e7652c9bc7bb",
           "D0164": "cea22ac0a45451e1b28d44667dc845ec", "D0468": "765d70a8eaa497a22c7fb6061789ead5"}
README_STATEMENTS = [
    "(stable_id, cell)", "gg-two_loop_born-1", "gg-two_loop_born-0", "500 GeV", "173.3", "archived only", "1 TeV", "withheld",
    "release-with-label", "reduced precision", "8.9e-4", "near-cancellation", "Numerator independence not claimed", "mu=mt transport",
    "allowance_supported", "eps^-4", "eps^-3", "X4d7f8148ea", "X9e7ebc6e72", "D0459", "D0349", "D0827", "D0357", "D0841", "D0496",
    "D0385", "D0883", "not_started", "complete (release with label)", "2,038 / 4,482", "+4", "+6", "catalogue_entries.json",
    "python3 -B verify.py", "d8bdb8f3", "1084356e", "20d97d73", "digest", "bubble relation", "route A", "1.4e-5",
]
# binding labels of the review release_table.rows, verbatim (sha256 of the UTF-8 text, in order), per released graph
LABEL_SHA = {
    "D0158": ["42afc6bc873014c168380ce52fde9b988a739ea51f1fe4ddabfb0654af318a83", "2c66f0d2f5330b6217c3e2adbc52274bd3c00b8892a6f1c6e6c64cfc1e5d7e81"],
    "D0266": ["42afc6bc873014c168380ce52fde9b988a739ea51f1fe4ddabfb0654af318a83", "2c66f0d2f5330b6217c3e2adbc52274bd3c00b8892a6f1c6e6c64cfc1e5d7e81"],
    "D0548": ["42afc6bc873014c168380ce52fde9b988a739ea51f1fe4ddabfb0654af318a83", "2c66f0d2f5330b6217c3e2adbc52274bd3c00b8892a6f1c6e6c64cfc1e5d7e81"],
    "D0162": ["42afc6bc873014c168380ce52fde9b988a739ea51f1fe4ddabfb0654af318a83", "2c66f0d2f5330b6217c3e2adbc52274bd3c00b8892a6f1c6e6c64cfc1e5d7e81"],
    "D0271": ["42afc6bc873014c168380ce52fde9b988a739ea51f1fe4ddabfb0654af318a83", "2c66f0d2f5330b6217c3e2adbc52274bd3c00b8892a6f1c6e6c64cfc1e5d7e81"],
    "D0561": ["42afc6bc873014c168380ce52fde9b988a739ea51f1fe4ddabfb0654af318a83", "2c66f0d2f5330b6217c3e2adbc52274bd3c00b8892a6f1c6e6c64cfc1e5d7e81"],
    "D0164": ["42afc6bc873014c168380ce52fde9b988a739ea51f1fe4ddabfb0654af318a83", "2c66f0d2f5330b6217c3e2adbc52274bd3c00b8892a6f1c6e6c64cfc1e5d7e81"],
    "D0272": ["42afc6bc873014c168380ce52fde9b988a739ea51f1fe4ddabfb0654af318a83", "2c66f0d2f5330b6217c3e2adbc52274bd3c00b8892a6f1c6e6c64cfc1e5d7e81"],
    "D0562": ["42afc6bc873014c168380ce52fde9b988a739ea51f1fe4ddabfb0654af318a83", "2c66f0d2f5330b6217c3e2adbc52274bd3c00b8892a6f1c6e6c64cfc1e5d7e81"],
    "D0468": ["42afc6bc873014c168380ce52fde9b988a739ea51f1fe4ddabfb0654af318a83", "8ddb0f368881f0a8d4f90d9183ffb73b11e049e2c06892eb472a981ee02dce08", "c49362314c3f1aedadacb1257c5e029fa27536c289e41531ce53e2f787a3dbd3"],
}
# ---------------------------------------------------------------- hygiene digests
BANNED_TOKEN_SHA = frozenset([
    "00640895490c231d9d848f6fde7e8ce7a87c60472cf08f04fea0dc88c124c0e1",
    "02025a5828b4c16e257a23f10e8015960c50f557e3228778454fd559b6533c59",
    "054cb3e0cbb8a8f40cb895f050b3e6cf135bc2db0475e146f23242bd7daeb946",
    "06d503a2c267cbbaed8c69e6024d41f596aa6488c70e654c6ae19bf1e3f1c274",
    "07c76ed560bedbfa7f9942e1c55a61adeb5793492f31e0c4a520c113add75a5b",
    "10c7fb858a3a81d43f693c56fa640df1b1796d3fdc308bd5e9d2e3abb905cb94",
    "16fd5462d7a90a57aa9644ddaddc458d67b23e3e08001c7a0df33dc4120aec6d",
    "171ed96268c5e29e9c9313259a32f9836076c1b330887b8ab77a250073139a4c",
    "1c13014e76da39bcfe59fdd27555720625591a4acbd0bcb85b9156b6e1f6a917",
    "2ad53ccf115c74179aba5244d059c43ac81c8f49ac5ba157018bf1228aa97603",
    "2b9bbcb8686af76fbb1094211741aa7b981cb5189b2c9558d84d60ef0cbbdd1a",
    "2ca9126fd53aff231da777a562ad351b0186ab695cc5bd5ad4e8d04a1a43b542",
    "2cb0f6b927854cf9f971608598335a0d2aed17f4ad83acacb8426474ee85dd80",
    "2df962d37ee229c547fb4ebef038a1eaecd0cd6f1c109746f4a9c1fa80329254",
    "2f115aa30561266bc5117e5c12d2f4ec1b238cee5fd8f102a91fe8b2fb63c5e0",
    "300982fbe28b43257d56bd8ba0a6f19d5cbd7cb9409b27764ccc75260379a2e7",
    "35b5b4cea1f329d9716d48781aede7c38ae4efca52e61030672adf6ef8ed93cd",
    "3dd6928ab68e4d654247a47b0d4dda6cffb307314df6f06fb794d861f834d666",
    "44233d3b357ece52de75ac3e8ca3fd00af8fabb62b213cb1a4f4aedeeccaa654",
    "475205a033b000a55a46f33afa3b5c151168c6ce414bdf9478ff2f97788e37a7",
    "4869853e2d843fa52e21b9a86e83f556ee26f2ce1942366860fa6aebf869e983",
    "4b5ede9227b5310dcfc0c859a1283d5896eba4be15dc3ad527f510013d6dbcda",
    "530ba61cb91092870520bfb351babcf75eb3dc7640f166f103540d9f3aa1adbf",
    "55947ba23531728b269ca3db67f8aaf30cb52d65648b33a4740a39c7a6f2782e",
    "576ba7c2e4abb7184ca409154dbbbd5306c1a80747fbce4148ea6271fd21e776",
    "57a4674dc1e772291c45d703d128ad13011e4dd769b1a756fea107431072de8a",
    "57de4cf40144bdf7d00010f2f5557a7d642c2b9705309bfade167dd313e2ca93",
    "5cae769aa4ea01b6cab047a77f708020b4aa68536114491329dd1f3ceb403669",
    "5e7d6d6870a1281316eaf0e9694a9fc811747c992b923ba36de7c47a45bb9c59",
    "6081c4b328d136629bde46182536c0ea49534168b149e40fabd62c1cb113589b",
    "62a19ed7c96c4a0d65434458c900a87fe9994b629166235007a1bd5af63ae850",
    "666a44f0580788557379b5f8ff05bc006a3ecc4b4bd35f0dd08fa27338c2edea",
    "6bbacce6d386bcfc93dd0722620891762f107b46147892cc5be08c953131c0d7",
    "6bd9bc0ccb08cdedb54cc3a4caf6404297aec10d7bd312cc980c78077a87bf5e",
    "7063dece7cccf374d9fa1ee30ff23300fa42477e064e69be7bb6d01c0cfff682",
    "717ddc2fd68c151949e471cf8d9c5040fbaa01c266b904fc8272585c036951f6",
    "74fd3f1c70b533c9dfd57d7d85243c2da09f29df18e9b6f68b9d8dee36a277ef",
    "7d8f4efd71c08133a8c332b4dd3c9bbe0dc7cf9ec55351eb2cd9536ffb7dee8f",
    "7ec5503b4872b25b129726ea0bf10296891e06f16a02475edfa5a443bec5b0f9",
    "80332007feae7b78d14cb58d15fe5c1c7adaa1103a2fdda012e54bc8526c0da8",
    "82a6efe2a510cb14424949f646aae7944385b00654496d02acc5405b73316788",
    "880c6286ffa401d1f96fbcc663e7d270007bc32950d929223f4d019cef9b5c87",
    "8c4efe2323df4e806266aa3868f001500bbb4364c26a29005b5b6b381ec75097",
    "8d694534f69537a8e9ebc818e6bf17e4a7c135f1adbb018456f6020ef00d4831",
    "8dd50c6951151d7362a78a768dc7a325e44533e8c2d32dbc5e1dc9afaa9262d2",
    "900362172d2723613236a29e3719e597038a0e71711270dbdf5588f4f4e3896b",
    "94ec70aa889585c42da69bb40f73e01187b9eeed6eb78ee20e6f2c033583203c",
    "9822f98a7c35610041ccc27ef502ee91670d773bb020a4b4cf2e8229c26fb89a",
    "9af211329b2fc82e5efe906062c730082819b23fe8394bc435e0b1bf0458eb54",
    "9e343bcfba4cb6b971aa00376a9aa443d1a3c0487a73a4311d87163a9addf492",
    "a4b818a41f73a5fa8c27acb2bb2fb95a906cdb2d6e5a7b3e17453be1a2d7f2aa",
    "aae4a1510591e53df0352a34b5b7090d39d59918f9a4ce62f4c6744fe3dda007",
    "aaeb4e0cdba6fce3ac108d1148e30dc54f17818d1a8c57f63bc61c4000b4df48",
    "adfb8672f9f5235bcc3cf9ef76444d6baf0cc612da881ff38d7367bec1e4c4ac",
    "b2183bba2a811a948fe1caac63f0923da822e7cc9e67824e189c2571f4a37f39",
    "b7e0487d11349b0b42c91c37a2888565393bdc103e12578caf499dcb082f70ff",
    "bd7f9b655cbdc8555abd17e1b065518335cf5ae817119d5099dfdc216203bd14",
    "bed0395a9dd81fd91bcea1a166febe73e421db15c8d43888e3091581831e1826",
    "bfb301b26ca5590c4cd741bea37c36d5b4e5fb92dc4880e8c89448bf82b2b94c",
    "c04c942b47f4b62bebab29e662a125b07fb159b40a7718c34e022bf5056d0a4e",
    "c1122c588e9dfb7bbf72185c2c46ef2215a6c7a94c490e7b3f6b177acb9abedc",
    "c23c23a7c71feb7e0bd8f3b0d1eb5603df23a831bb6a4ec36a407f571e02df43",
    "c379aa8c5346bc68ad2efa78810782d6c52a2bacc5f47668be8b4d8e664b324e",
    "c3e37b6e435bb85f151565bce003e836db4673248c6772ee010432ffdc4cf2c5",
    "c52ea77018bc3c2802595c69bdc4f9dd3465fc0802662fbc2e25c92d57c9522f",
    "c70eca6b0f88f44d81a41311647e50fda1ac454ec04ffd442b0eb4743a993131",
    "c857d09db23e6822e3600bc06ad8d58f92ed62bc8efd81c753f77048662cb97d",
    "caea77cb1b0ed766ad1bd9c2fea6e7474c41fadd16e4cc3d27599a043e2f7139",
    "cece8a9cecfb6c7e7ee4f3346d5e2544138bfb6e33bec6042a17333a4d3180b0",
    "d0114e64ef85c8f1002341ba206d9b24e1a9157baa8af670081f50ef61f779c3",
    "d48657d89f5c4f8ab15d1435abcc9aede378938a966f6d50e7df7160f2e674b6",
    "d91055197a09a9625f14694092965b96031160609a42bc12fb54a4985c0ea2fa",
    "dbd86c4b97244f24f8adff17b395ac0038e4bc7bc4bedfc9b45c6b7f0eacb554",
    "df6496dc2eca076b91726aee882ba11bfac62313a89cf0bee89995a9f87ee3f9",
    "df8dc6705f82c73481db1f2801d78dba2c61bb0f1ca181820558894da8ee7dde",
    "e3753d4eaca0dc02e794515bdc1525ab5d49c830bfa1560cd94d144771b2ac4a",
    "e3cd4a8c6bc8f05d33f55d056c4304736aaedbc1dbb3d7e63d4f6c76a720d89d",
    "e75394d5816117740ee35febddd70f72865164b414572efe359badf615f03293",
    "e8f65d6b8c740809ade63df210949f0b1ae44688afcae216a6510da9eb1972d0",
    "eddfb28e6b65d16363befda21bc3f221e00872cffe7d18df2d73c0eb7da1c9e5",
    "f0020903c8e32cfb56d1e4877b1e5e19e2bb129c54ad28f47d4155550ff4ff66",
    "f14cf9b862c9f0dc4f85d607dd0c97b3a987fe1e6b217167344a92f71852c1f0",
    "f43e729cf64e396cfd06d642f1f51cb77ce3f160ead4137819f831d947a163be",
    "f54933ace0e4d98046b480f9d89d972bbbb1d05a6c94d8ac2be386362cd35dc5",
    "f5a1971c2ef02a5ab2263f20895b14e7ac1607d21d28805ca8a7ed31ef802364",
    "f72ae0c9ef66c9b28790fadd7e6725ab38a5c5d59470f286ff0720eecf36ae00",
    "f9ec3d440f2ad29fabb699ed1e6ac9310bf9ba943abb541035ca32baa97f651e",
    "fb80fbedb3d94a4d8e6c5650f5c731b7c853398941296deed7a849ae3d1b8f9e",
    "fe50a84ef6d931ba4d3b5a036db15cb480a63ced840f5678218863302827e178",
    "fe57791e8c548a58daefe5bf00867fbe53c09ea650379458378fd56de2ca1122",
])
# user, machine, cluster and scheduler words, run labels, batch identifiers, excluded record digests, a control canary
BANNED_ROOT_SHA = frozenset([
    "00640895490c231d9d848f6fde7e8ce7a87c60472cf08f04fea0dc88c124c0e1",
    "02025a5828b4c16e257a23f10e8015960c50f557e3228778454fd559b6533c59",
    "49a25f9feefaffecad0fcd30c50dc9331cff8b55ece53def6285c09e17e6f5d7",
    "4ea140588150773ce3aace786aeef7f4049ce100fa649c94fbbddb960f1da942",
    "5a9cb6b54ea56d52a69891af8c21afb73d3841611bbabb5d7c61312d81e6e041",
    "92a5dc04bd6f9fb8f29f8066fed8a5c1e81bc59ad48a11283b63736867e4f2a8",
    "a0745f7ed88cfac6058d1d4cfb57bc71127a28ad7c6756004142a90aab5ee99f",
    "a4d26868017c0ccffe2efe50944ef4211834660cca834c6e9f86dec6a88246fa",
    "cf10d3eb4b80f1fdd74306ab6e6152f1822b19451b959eba448ba2d0b2beb22b",
])
# private file-system roots, matched as /<word>/
# the release-wide labels of fixtures/release-table.json (sha256, in order)
WIDE_SHA = [
    "43e1c5c24c2ff1b6ac8aafbca0d883507e7ca2cf3973242f82bb05cd5a4857a0",
    "71bd0449a206f74217f1b8536894307ea00cd9f528272c5421cf26446895e85c",
    "b658c738348806042720aaf0071f5bcd737e08fd6562eb11e11c320b17365518",
    "df616e0e781597fdb01405039c5e7711d9094b480c7ff96bac9b299efd8bbee6",
]
# sha256 of the canonical JSON of the per-entry digest map in fixtures/provenance.json
ENTRY_SET_SHA = "a281cc1356bc14cf2a693cac1f682783bbebbd46ca289699ca869a857cb3aa4c"
# steward labels (recomputed by check_release_labels)
ARCHIVED_ONLY = ("archived only (release steward): the 500 GeV (archived) graph-event is released; the 1 TeV (authors1tev) event is "
                 "withheld (the binding release table covers the archived event only)")
NUMERATOR_PREFIX = ("numerator independence not claimed for D0468 (release steward, from the review's evaluator record): the review "
                    "integrated the producer-exported one-loop host numerators for Set B (evaluator, verbatim: '")
NUMERATOR_SUFFIX = ("'); a bug common to the export numerator and the producer's route A would not be detected (the producer's pySecDec "
                    "route B checks the metric part with the same inputs). The assembly host -> graph (self-energy coefficients, G(eps), "
                    "charts) is the reviewer's own.")
PARTNERS = ("host partners withheld (release steward): the ghost-loop and gluon-loop graphs of host D0468 (D0357 and D0841, "
            "gg-two_loop_born-0) stay withheld (reviewer U/M under the preregistered u rule >= 1e-3); no value of theirs ships and the "
            "bubble relation is checked in this package only on the three complete Set A hosts")
SUPP_PREFIX = ("supplementary run (independent review, made after the first target comparison; informational only, does not change any "
               "release decision): with 4x maxeval on the D0468-host longitudinal piece the reviewer's preregistered-rule U/M for D0468 is ")
SUPP_SUFFIX = ", still above the Set B target 1e-4"
WITHHELD_REASON = {
    "flagged": "producer status flagged (binding rule of the prior review and of the preregistration); audit values only, not shipped",
    "precision": "reviewer U/M under the preregistered u rule >= 1e-3: not confirmed at the required precision (all entries PASS); not shipped",
}

BANNED_CHAR_SHA = "c3641f8544d7c02f3580b07c0f9887f0c6a27ff5ab1d4a3e29caf197cfc299ae"   # the at-sign
TILDE_SHA = "7ace431cb61584cb9b8dc7ec08cf38ac0a2d649660be86d349fb43108b542fa4"         # home-relative paths: this character then a slash
TOKEN_RE = re.compile(r"[a-z0-9_]+")
HEX_RE = re.compile(r"[0-9a-f]{8,}")
ROOT_RE = re.compile(r"/([A-Za-z_]+)/")
DOUBLE_RE = re.compile(r"(?<![A-Za-z0-9])([A-Za-z])\1(?![A-Za-z0-9])")
BATCHNUM_RE = re.compile(r"(?<![\w./+-])(?![012]{8}(?![\w/]))[0-9]{7,9}(?![\w/.])")
NUM_RE = re.compile(r"(?<![0-9A-Za-z_.])-?(?:\d+\.\d+(?:[eE][-+]?\d+)?|\d+[eE][-+]?\d+)(?![0-9A-Za-z_.])")


def sha(b):
    return hashlib.sha256(b).hexdigest()


def sha_s(s):
    return sha(s.encode())


CANARY = sha_s("gg-wp5-withheld-10-canary")[:12]   # not private; its digest is banned so that the privacy controls need no private word


def canon(o):
    return json.dumps(o, sort_keys=True, separators=(",", ":"), ensure_ascii=False).encode()


def private(b):
    t = b.decode("utf-8", "replace")
    low = t.lower()
    toks = set(TOKEN_RE.findall(low)) | set(re.findall(r"[a-z0-9]+", low))
    toks |= {w[:8] for w in toks if HEX_RE.fullmatch(w)}
    if any(sha_s(w) in BANNED_TOKEN_SHA for w in toks):
        return "private word"
    if any(sha_s(w.lower()) in BANNED_ROOT_SHA for w in set(ROOT_RE.findall(t))):
        return "private path root"
    chars = set(t)
    if any(sha_s(ch) == BANNED_CHAR_SHA for ch in chars):
        return "at-sign"
    tl = [ch for ch in chars if sha_s(ch) == TILDE_SHA]
    if tl and (tl[0] + "/") in t:
        return "home-relative path"
    if any(m.group(0) != "gg" for m in DOUBLE_RE.finditer(t)):
        return "doubled-letter label"
    if BATCHNUM_RE.search(t):
        return "batch-identifier-like number"
    return None


# ============================================================================================ context
class Ctx:
    def __init__(self):
        self.files = {}
        for p in sorted(HERE.rglob("*")):
            if p.is_file() and "__pycache__" not in p.parts and p.name != "results.json":
                self.files[str(p.relative_to(HERE))] = p.read_bytes()
        self._j = {}
        self.extra = {}   # in-memory additions (negative controls)
        self.extra_digests = set()

    def raw(self, rel):
        b = self.files[rel]
        return gzip.decompress(b) if rel.endswith(".gz") else b

    def j(self, rel):
        if rel not in self._j:
            self._j[rel] = json.loads(self.raw(rel))
        return self._j[rel]

    def texts(self):
        for rel in sorted(self.files):
            yield rel, self.raw(rel)
        for rel, b in sorted(self.extra.items()):
            yield rel, b

    vals = property(lambda self: self.j("fixtures/release-values.json.gz")["graphs"])

    table = property(lambda self: self.j("fixtures/release-table.json"))

    audit = property(lambda self: self.j("fixtures/mu-mt-transport-audit.json.gz"))

    ident = property(lambda self: self.j("fixtures/identity.json"))

    review = property(lambda self: self.j("fixtures/review-comparison.json"))

    cat = property(lambda self: self.j("fixtures/catalogue_entries.json"))

    prov = property(lambda self: self.j("fixtures/provenance.json"))

    def by_graph(self):
        return {v["graph"]: (k, v) for k, v in self.vals.items()}


def res(out, name, bad, compared, measured):
    measured = dict(measured)
    measured["failures"] = [str(x) for x in bad][:20]
    out[name] = {"pass": not bad, "compared": compared, "measured": measured}


def cx(v):
    return complex(v[0], v[1])


def ser(p):
    return {n: cx(p["value"][str(n)]) for n in ORD}


def transport(s, lam):
    return {n: sum(lam ** k / math.factorial(k) * s.get(n - k, 0) for k in range(0, n + 5)) for n in ORD}


def pmul(a, b):
    out = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for k, y in enumerate(b):
            out[i + k] += x * y
    return out


def pdiv_series(num, den, n=8):
    num = num + [F(0)] * n
    out = []
    for k in range(n):
        out.append((num[k] - sum(out[i] * den[k - i] for i in range(max(0, k - len(den) + 1), k))) / den[0])
    return out


# c(D) = -2(D-2)/(D-1), D = 4 - 2 eps; gluon c_g = (6D-5)/(4(D-1)), c_L = (7D-6)/(4(D-1)); ghost c_g = 1/(4(D-1)), c_L = -(D-2)/(4(D-1))
C_Q = ([F(-4), F(4)], [F(3), F(-2)])
C_X = {"gluon loop": (([F(19), F(-12)], [F(12), F(-8)]), ([F(22), F(-14)], [F(12), F(-8)])),
       "ghost loop": (([F(1)], [F(12), F(-8)]), ([F(-2), F(2)], [F(12), F(-8)]))}
REL = {b: [[float(x) for x in pdiv_series([6 * x for x in pmul(nx, C_Q[1])], pmul(dx, C_Q[0]))] for nx, dx in C_X[b]] for b in C_X}


def mul(s, t):
    return {n: sum(t[k] * s.get(n - k, 0) for k in range(0, n + 5) if k < len(t)) for n in ORD}


# ============================================================================================ checks
def check_manifest(ctx, out):
    bad = []
    lines = [x for x in ctx.files.get("MANIFEST.sha256", b"").decode().splitlines() if x.strip()]
    listed = {}
    for x in lines:
        h, p = x.split("  ", 1)
        listed[p] = h
    files = set(ctx.files) - {"MANIFEST.sha256"}
    for p in sorted(files - set(listed)):
        bad.append("unlisted: " + p)
    for p in sorted(set(listed) - files):
        bad.append("missing: " + p)
    for p in sorted(set(listed) & files):
        if sha(ctx.files[p]) != listed[p]:
            bad.append("sha256 mismatch: " + p)
    res(out, "manifest", bad, len(listed), {"files": len(listed),
        "rule": "every shipped file except MANIFEST.sha256 and results.json (checked by regeneration) is listed with its sha256"})


def check_provenance(ctx, out):
    bad = []
    p = ctx.prov
    if p["inputs_sha256"] != PIN_INPUTS:
        bad.append("pinned inputs")
    if p["review_content_sha256"]["stated"] != REVIEW_CONTENT_SHA or p["review_content_sha256"]["reproduced"] is not True:
        bad.append("review content sha256")
    for f in (ctx.table["binding_table"], ctx.review["record"]):
        if f["file_sha256"] != PIN_INPUTS["independent review (binding release table)"] or f["content_sha256"] != REVIEW_CONTENT_SHA:
            bad.append("review pin in a fixture")
    rc = p["record_chain"]
    if (rc["review pins set A producer record"], rc["review pins set B producer record"]) != \
            (PIN_INPUTS["producer record, set A (X4d7f8148ea, box batch 2)"], PIN_INPUTS["producer record, set B (X9e7ebc6e72, third-order lane)"]):
        bad.append("record chain")
    rp = ctx.review["record"]["producer_records"]
    if (rp["set A (X4d7f8148ea)"], rp["set B (X9e7ebc6e72)"]) != (rc["review pins set A producer record"], rc["review pins set B producer record"]):
        bad.append("review comparison producer pins")
    if p["dashboard_snapshot"] != ctx.ident["dashboard_snapshot"] or p["dashboard_snapshot"]["commit"] != SNAPSHOT:
        bad.append("dashboard snapshot")
    if sorted(p["producer_entry_sha256"]["entries"]) != sorted(REL_KEYS):
        bad.append("entry digests keys")
    if ENTRY_SET_SHA != sha(canon(p["producer_entry_sha256"]["entries"])):
        bad.append("entry digests differ from the pinned set")
    res(out, "provenance", bad, len(PIN_INPUTS) + 6, {"pinned_inputs": len(PIN_INPUTS),
        "rule": "inputs by sha256 only; the review's canonical content sha256; the review pins both producer records; per-entry digests pinned"})


def check_selection(ctx, out):
    bad = []
    t = ctx.table
    if list(ctx.j("fixtures/release-values.json.gz")["released"]) != REL_KEYS or sorted(ctx.vals) != sorted(REL_KEYS):
        bad.append("release values keys")
    if [r["key"] for r in t["released"]] != REL_KEYS or [r["key"] for r in t["withheld"]] != WH_KEYS:
        bad.append("release table keys")
    if any(r["decision"] != "release-with-label" for r in t["released"]) or any(r["decision"] != "withhold" for r in t["withheld"]):
        bad.append("release table decisions")
    if sorted(ctx.audit["graphs"]) != sorted(REL_KEYS) or any(r["key"] not in REL_KEYS for r in ctx.audit["raised_entries"]):
        bad.append("audit keys")
    if [g["key"] for g in ctx.ident["graphs"]] != REL_KEYS or [g["key"] for g in ctx.ident["withheld_graphs"]] != WH_KEYS:
        bad.append("identity keys")
    if sorted(ctx.review["per_graph"]) != sorted(g for g, *_ in RELEASED):
        bad.append("review comparison graphs")
    mv = ctx.cat["dashboard_moves"]
    if ["%s|%s" % (g["stable_id"], g["cell"]) for g in mv["graphs"]] != REL_KEYS or \
            ["%s|%s" % (g["stable_id"], g["cell"]) for g in mv["stay_not_started"]] != WH_KEYS:
        bad.append("catalogue moves")
    for k, v in ctx.vals.items():
        if v["event"] != EV or any(not c.startswith(EV + "|") for c in v["charts"]):
            bad.append(("event", k))
    cells = {}
    sets = {}
    for r in t["released"]:
        cells[r["cell"]] = cells.get(r["cell"], 0) + 1
        sets[r["set"]] = sets.get(r["set"], 0) + 1
    if cells != {"gg-two_loop_born-1": 4, "gg-two_loop_born-0": 6} or sets != {"A": 9, "B": 1}:
        bad.append("counts by cell or set")
    if t["counts"] != {"release": 0, "release-with-label": 10, "withhold": 8, "released_by_cell": {"gg-two_loop_born-1": 4, "gg-two_loop_born-0": 6},
                       "released_by_set": {"A": 9, "B": 1}}:
        bad.append("table counts")
    res(out, "selection", bad, len(REL_KEYS) + len(WH_KEYS), {"released": len(t["released"]), "withheld": len(t["withheld"]),
        "released_by_cell": cells, "released_by_set": sets, "event": EV,
        "rule": "10 released keys (4 gg-two_loop_born-1, 6 gg-two_loop_born-0; Set A 9, Set B 1), archived only, 8 withheld keys, equal in every fixture"})


def check_identity(ctx, out):
    bad = []
    ids = [g["stable_id"] for g in ctx.ident["graphs"]] + [g["stable_id"] for g in ctx.ident["withheld_graphs"]]
    if len(set(ids)) != len(ids) or any(not re.fullmatch(r"[0-9a-f]{32}", s) for s in ids):
        bad.append("stable ids not unique 32-hex")
    clashes = []
    for g in ctx.ident["graphs"]:
        s, c, h, st, b = GRAPH[g["graph"]]
        k, v = ctx.by_graph()[g["graph"]]
        row = g["dashboard_row_at_snapshot"]
        if (g["stable_id"], g["cell"], g["key"], g["host"], g["set"], g["bubble"]) != (s, c, "%s|%s" % (s, c), h, st, b):
            bad.append(("identity row", g["graph"]))
        if (v["graph_id"], CELL[v["bubble"]], v["host"], v["family"], k) != (s, c, h, FAMILY[st], g["key"]) or g["family"] != FAMILY[st]:
            bad.append(("release values identity", g["graph"]))
        if g["display_name"] != "%s [%s]" % (g["graph"], c):
            bad.append(("display name", g["graph"]))
        if (row["graph_id"], row["name"], row["status"], row["group"]) != (s, g["graph"], "not_started", "massless-bubble-insertions"):
            bad.append(("dashboard row", g["graph"]))
        for x in g["same_name_in_other_cell"]:
            clashes.append(g["graph"])
            if x["stable_id"] == s or x["cell"] == c or x["status_at_snapshot"] != "complete" or CLASHES.get(g["graph"]) != x["stable_id"]:
                bad.append(("clash", g["graph"]))
    if sorted(clashes) != sorted(CLASHES) or sorted(x["display_name"] for x in ctx.ident["display_name_clashes"]) != sorted(CLASHES):
        bad.append("display-name clashes")
    for g, (gg_, s, c, why) in zip(ctx.ident["withheld_graphs"], WITHHELD):
        if (g["graph"], g["stable_id"], g["cell"]) != (gg_, s, c) or g["dashboard_row_at_snapshot"]["status"] != "not_started" or \
                g["dashboard_row_at_snapshot"]["graph_id"] != s:
            bad.append(("withheld identity", gg_))
    for r in ctx.table["released"]:
        s, c, h, st, b = GRAPH[r["graph"]]
        if (r["stable_id"], r["cell"], r["host"], r["set"], r["bubble"], r["family"]) != (s, c, h, st, b, FAMILY[st]):
            bad.append(("table identity", r["graph"]))
    res(out, "identity", bad, len(ids) + len(clashes), {"graphs": len(ids), "display_name_clashes": sorted(clashes),
        "rule": "key = stable_id|cell; cell from the bubble (light-quark loop -> gg-two_loop_born-1, ghost and gluon loop -> "
                "gg-two_loop_born-0); dashboard rows not_started at the snapshot; same display name in the other cell = another graph"})


def check_central_values(ctx, out):
    bad = []
    pin = ctx.prov["producer_entry_sha256"]["entries"]
    for k, v in ctx.vals.items():
        if sha(canon({x: y for x, y in v.items() if x != "central_run"})) != pin.get(k):
            bad.append(("entry differs from the producer record", v["graph"]))
    res(out, "central_values", bad, len(ctx.vals), {"entries": len(ctx.vals),
        "rule": "sha256 of each shipped entry (central_run excluded: its directory name is redacted) equals the steward's digest of the pinned record's entry"})


def check_structure(ctx, out):
    bad, worst_sum, worst_um = [], 0.0, 0.0
    for k, v in ctx.vals.items():
        C = v["charts"]
        if sorted(C) != sorted(EV + "|" + c for c in CH):
            bad.append((v["graph"], "charts"))
            continue
        M = 0.0
        ums = []
        for c in CH:
            chart = C[EV + "|" + c]
            if sorted(chart) != sorted(PARTS):
                bad.append((v["graph"], c, "parts"))
                continue
            for p in PARTS:
                e = chart[p]
                if sorted(e["value"]) != sorted(str(n) for n in ORD) or sorted(e["u_abs"]) != sorted(str(n) for n in ORD):
                    bad.append((v["graph"], c, p, "orders"))
                    continue
                if not all(math.isfinite(x) for n in ORD for x in e["value"][str(n)] + [e["u_abs"][str(n)]]):
                    bad.append((v["graph"], c, p, "finite"))
                if e["U_abs"] != max(e["u_abs"].values()):
                    bad.append((v["graph"], c, p, "U_abs"))
                ums.append(e["U_over_M"])
                if abs(e["U_over_M"] - e["U_abs"] / v["M"]) > 1e-15 * e["U_over_M"]:
                    bad.append((v["graph"], c, p, "U_over_M"))
            M = max(M, max(abs(cx(chart["graph"]["value"][str(n)])) for n in ORD))
            s = {p: ser(chart[p]) for p in PARTS}
            r = max(abs(s["graph"][n] - s["metric"][n] - s["longitudinal"][n]) for n in ORD) / v["M"]
            worst_sum = max(worst_sum, r)
            if r > 1e-13:
                bad.append((v["graph"], c, "graph = metric + longitudinal"))
        if M != v["M"] or v["max_U_over_M"] != max(ums) or v["max_U_over_M"] > 1e-3:
            bad.append((v["graph"], "M or max_U_over_M"))
        worst_um = max(worst_um, v["max_U_over_M"])
    res(out, "structure", bad, len(ctx.vals) * 12, {"worst_graph_minus_parts_over_M": worst_sum, "tolerance": 1e-13,
        "largest_max_U_over_M": worst_um, "rule": "4 charts x 3 parts x eps^-4..eps^0 finite; U_abs, U_over_M, M, max_U_over_M consistent; max U/M <= 1e-3"})


def mumt_deviations(v):
    C = v["charts"]
    L2 = 2 * math.log(MT ** 2)
    out = {}
    for c, lam in (("mu=mt|raw", L2), ("mu=mt|exp", L2 + 2 * EG)):
        for p in PARTS:
            t, tg = transport(ser(C[EV + "|mu2=1|raw"][p]), lam), ser(C[EV + "|" + c][p])
            out[EV + "|" + c + "|" + p] = ({str(n): abs(t[n] - tg[n]) for n in ORD}, max(abs(tg[n]) for n in ORD))
    return out


def check_chart_transport(ctx, out):
    bad, worst_exp, worst_mt, at = [], 0.0, 0.0, None
    for k, v in ctx.vals.items():
        C = v["charts"]
        for p in PARTS:
            t, tg = transport(ser(C[EV + "|mu2=1|raw"][p]), 2 * EG), ser(C[EV + "|mu2=1|exp"][p])
            r = max(abs(t[n] - tg[n]) for n in ORD) / max(abs(tg[n]) for n in ORD)
            worst_exp = max(worst_exp, r)
            if r > 1e-11:
                bad.append((v["graph"], "mu2=1|exp", p))
        A = ctx.audit["graphs"].get(k, {})
        for cp, (dev, S) in mumt_deviations(v).items():
            r = max(dev.values()) / S
            if r > worst_mt:
                worst_mt, at = r, [v["graph"], cp]
            if r > 1e-6:
                bad.append((v["graph"], cp, "mu=mt deviation"))
            if cp not in A or A[cp]["transport_deviation"] != dev or A[cp]["max_deviation_over_chart_part_max"] != r:
                bad.append((v["graph"], cp, "audit deviation"))
    res(out, "chart_transport", bad, len(ctx.vals) * 9, {"mu2=1_exp_worst_over_chart_part_max": worst_exp, "tolerance_exp": 1e-11,
        "mu_mt_worst_over_chart_part_max": worst_mt, "at": at, "tolerance_mu_mt": 1e-6, "m_t_GeV": MT})


def transport_label(A, nr):
    mx = max(x["max_deviation_over_chart_part_max"] for x in A.values())
    return ("mu=mt transport [archived]: max deviation from the exact transport %.2g of the chart part's largest coefficient; %s"
            % (mx, "%d eps^-4/eps^-3 entries carry allowance_supported > u_producer" % nr if nr else
               "producer u covers the deviation at every order"))


def audit_label(raised, worst, at, worst_m, n_all):
    return ("mu=mt transport audit (release steward): every released mu=mt entry (archived, m_t = 173.3 GeV) was compared with the "
            "exact (m_t^2)^(2 eps) transport (times exp(2 gamma_E eps) for exp) of the producer's mu2=1 raw chart; the largest "
            "deviation is %.2g of the chart part's largest coefficient (%s %s %s, eps^%d) and %.2g M; the producer u covers the "
            "deviation at every entry of eps^-2..eps^0; at eps^-4 and eps^-3 (coefficients zero up to double-precision rounding) the "
            "deviation exceeds the producer u in %d of %d mu=mt entries (by up to %.2gx, at most %.2g M): those entries carry "
            "allowance_supported = max(u_producer, transport deviation) (fixtures/mu-mt-transport-audit.json.gz); central values unchanged"
            % (worst, at[0], at[1], at[2], at[3], worst_m, len(raised), n_all, max(r["ratio"] for r in raised),
               max(r["deviation_over_M"] for r in raised)))


def transport_audit(ctx):
    """recompute the audit: raised entries, per-graph raised counts, worst deviation, label"""
    raised, nr_by, n = [], {}, 0
    worst, at, worst_m = 0.0, None, 0.0
    for k in REL_KEYS:
        v = ctx.vals[k]
        devs = mumt_deviations(v)
        nr = 0
        for c in ("mu=mt|raw", "mu=mt|exp"):
            for p in PARTS:
                dev, S = devs[EV + "|" + c + "|" + p]
                u = v["charts"][EV + "|" + c][p]["u_abs"]
                for o in ORD:
                    n += 1
                    if dev[str(o)] > u[str(o)]:
                        nr += 1
                        raised.append({"key": k, "graph": v["graph"], "chart": EV + "|" + c, "part": p, "order": o,
                                       "u_producer": u[str(o)], "transport_deviation": dev[str(o)], "allowance_supported": dev[str(o)],
                                       "ratio": dev[str(o)] / u[str(o)], "deviation_over_M": dev[str(o)] / v["M"]})
                r = max(dev.values()) / S
                if r > worst:
                    worst, at = r, [v["graph"], c, p, max(ORD, key=lambda o: dev[str(o)])]
                worst_m = max(worst_m, max(dev.values()) / v["M"])
        nr_by[k] = nr
    return raised, nr_by, n, worst, at, worst_m


def check_mu_mt_allowance(ctx, out):
    bad = []
    raised, nr_by, n, worst, at, worst_m = transport_audit(ctx)
    for k in REL_KEYS:
        v = ctx.vals[k]
        A = ctx.audit["graphs"].get(k, {})
        for cp, (dev, S) in mumt_deviations(v).items():
            c = cp.rsplit("|", 1)[0]
            u = v["charts"][c][cp.rsplit("|", 1)[1]]["u_abs"]
            a = A.get(cp, {})
            if a.get("u_producer") != u or a.get("allowance_supported") != {o: max(u[o], dev[o]) for o in u}:
                bad.append((v["graph"], cp))
    if raised != ctx.audit["raised_entries"] or not raised or {r["order"] for r in raised} != {-4, -3}:
        bad.append("raised entries")
    lab = audit_label(raised, worst, at, worst_m, n) if raised else None
    if ctx.audit["label"] != lab or ctx.audit["counts"] != {"mu_mt_entries": n, "raised": len(raised), "raised_orders": [-4, -3],
                                                            "max_raise_ratio": max(r["ratio"] for r in raised),
                                                            "max_deviation_over_chart_part_max": worst, "at": at,
                                                            "max_deviation_over_M": worst_m}:
        bad.append("audit label or counts")
    res(out, "mu_mt_allowance", bad, n + 2, {"mu_mt_entries": n, "raised": len(raised),
        "max_raise_ratio": max((r["ratio"] for r in raised), default=0), "max_deviation_over_chart_part_max": worst, "at": at,
        "max_deviation_over_M": worst_m, "rule": "allowance_supported = max(u_producer, |exact transport - value|) per mu=mt entry"})


def check_bubble_relation(ctx, out):
    bad, worst, at, n = [], 0.0, None, 0
    bg = ctx.by_graph()
    for h, gs in SET_A_HOSTS.items():
        es = [bg[g][1] for g in gs if g in bg]
        byb = {e["bubble"]: e for e in es}
        if sorted(byb) != ["ghost loop", "gluon loop", "light-quark loop"] or any(e["host"] != h for e in es):
            bad.append((h, "host sharing"))
            continue
        q = byb["light-quark loop"]
        for b in ("ghost loop", "gluon loop"):
            for c in CH:
                for p, co in (("metric", REL[b][0]), ("longitudinal", REL[b][1])):
                    pred = mul(ser(q["charts"][EV + "|" + c][p]), co)
                    tg = ser(byb[b]["charts"][EV + "|" + c][p])
                    S = max(abs(tg[i]) for i in ORD)
                    r = max(abs(pred[i] - tg[i]) for i in ORD) / S
                    n += 1
                    if r > worst:
                        worst, at = r, [byb[b]["graph"], c, p]
                    if r > 1e-11:
                        bad.append((byb[b]["graph"], c, p))
    res(out, "bubble_relation", bad, n, {"worst": worst, "at": at, "tolerance": 1e-11, "host_groups": SET_A_HOSTS,
        "not_checked": "host D0468 (its ghost-loop and gluon-loop partners are withheld)",
        "coefficients": "(C_A/T_F) c_X/c with c = -2(D-2)/(D-1); gluon c_g = (6D-5)/(4(D-1)), c_L = (7D-6)/(4(D-1)); "
                        "ghost c_g = 1/(4(D-1)), c_L = -(D-2)/(4(D-1))"})


def producer_labels(v):
    """the producers' rule: per mu=mt chart and part, R = U/|c0|; labelled when R > 1e-3"""
    out = {}
    for c in (EV + "|mu=mt|exp", EV + "|mu=mt|raw"):
        for p in PARTS:
            e = v["charts"][c][p]
            c0 = abs(cx(e["value"]["0"]))
            R = e["U_abs"] / c0 if c0 > 0 else math.inf
            lab = None
            if R > 1e-3:
                lab = ("mu=mt eps^0 relative uncertainty %.2g is large only because of the near-cancellation (|c0|/M = %.2g, U/M = %.2g)"
                       % (R, c0 / v["M"], e["U_abs"] / v["M"]) if e["U_abs"] / v["M"] <= 1e-3 else
                       "mu=mt eps^0 relative uncertainty %.2g (|c0|/M = %.2g); U/M = %.2g exceeds the status bound" % (R, c0 / v["M"], e["U_abs"] / v["M"]))
            out[(c, p)] = (R, lab)
    return out


def producer_status(v):
    reasons, labels = [], []
    worst = max(e["U_over_M"] for cs in v["charts"].values() for e in cs.values())
    if worst > 1e-3:
        reasons.append("status bound: max U/M = %.2g > 1e-3" % worst)
    for c in (EV + "|mu2=1|exp", EV + "|mu2=1|raw"):
        e = v["charts"][c]["graph"]
        up = max(e["u_abs"][str(n)] for n in (-4, -3, -2, -1))
        mp = max(math.hypot(*e["value"][str(n)]) for n in (-4, -3, -2, -1))
        if up > 1e-3 * mp:
            reasons.append("pole bound in %s: max pole u / max |pole| = %.2g > 1e-3" % (c, up / mp))
    for name, ck in v["pySecDec"].items():
        if not ck["agree"]:
            reasons.append("pySecDec %s disagrees" % name)
    if v["sign_control_pass"] is not True:
        reasons.append("sign control not passed")
    pl = producer_labels(v)
    for c in v["charts"]:
        for p in v["charts"][c]:
            if (c, p) in pl and pl[(c, p)][1]:
                labels.append("%s %s: %s" % (c, p, pl[(c, p)][1]))
    if reasons:
        return "flagged: " + "; ".join(reasons + labels), reasons
    if labels:
        return "ok, labelled near-cancellation: " + "; ".join(labels), reasons
    return "ok", reasons


def check_producer_status(ctx, out):
    bad, nlab = [], 0
    for k, v in ctx.vals.items():
        pl = producer_labels(v)
        for c in v["charts"]:
            for p, e in v["charts"][c].items():
                if (c, p) in pl:
                    R, lab = pl[(c, p)]
                    if abs(e["eps0_relative_uncertainty"] - R) > 1e-15 * R or e.get("label") != lab:
                        bad.append((v["graph"], c, p, "label"))
                    nlab += lab is not None
                elif "label" in e or "eps0_relative_uncertainty" in e:
                    bad.append((v["graph"], c, p, "unexpected label"))
        st, reasons = producer_status(v)
        if st != v["status"] or reasons:
            bad.append((v["graph"], "status"))
    res(out, "producer_status", bad, len(ctx.vals) * 7, {"near_cancellation_labels": nlab,
        "rule": "status recomputed from the values (status bound, pole bound, pySecDec agreement, sign control, mu=mt near-cancellation labels)"})


def steward_labels(ctx, k):
    v = ctx.vals[k]
    A = ctx.audit["graphs"][k]
    _, nr_by, *_ = transport_audit(ctx)
    lab = [ARCHIVED_ONLY, transport_label(A, nr_by[k])]
    if v["graph"] == "D0468":
        sup = ctx.review["supplementary_after_first_comparison"]["comparison"]["D0468|archived"]["U_mine_over_M_prereg_rule"]
        lab += [NUMERATOR_PREFIX + ctx.review["evaluator"]["numerators"] + NUMERATOR_SUFFIX, PARTNERS,
                SUPP_PREFIX + "%.2g" % sup + SUPP_SUFFIX]
    return lab


def check_release_labels(ctx, out):
    bad, n = [], 0
    for r in ctx.table["released"]:
        g = r["graph"]
        n += 1
        if [sha_s(x) for x in r["labels_binding_verbatim"]] != LABEL_SHA[g]:
            bad.append((g, "binding labels"))
        if len(r["labels_steward"]) < 2 or r["transport_label"] != r["labels_steward"][1]:
            bad.append((g, "transport label"))
        if r["labels_steward"] != steward_labels(ctx, r["key"]):
            bad.append((g, "steward labels"))
        v = ctx.vals[r["key"]]
        if r["producer_status_head"] != v["status"].split(":")[0]:
            bad.append((g, "producer status head"))
        if g == "D0468":
            nc = [x for x in r["labels_binding_verbatim"] if x.startswith("producer label (verbatim): ")]
            if nc != ["producer label (verbatim): " + v["status"]] or "near-cancellation" not in v["status"]:
                bad.append((g, "near-cancellation label"))
            u = ctx.review["per_graph"][g]["U_mine_over_M_prereg_rule"]
            rp = [x for x in r["labels_binding_verbatim"] if x.startswith("reduced precision: ")]
            if len(rp) != 1 or ("my U/M = %.2g " % u) not in rp[0] or not 1e-4 < u < 1e-3:
                bad.append((g, "reduced-precision label"))
        elif v["status"] != "ok" or any("near-cancellation" in x for x in r["labels_binding_verbatim"]):
            bad.append((g, "set A status or labels"))
    wide = ctx.table["release_wide_labels"]
    if [sha_s(x) for x in wide] != WIDE_SHA or ctx.audit["label"] not in wide:
        bad.append("release-wide labels")
    res(out, "release_labels", bad, n * 4 + 2, {"rows": n, "binding_labels": sum(len(x) for x in LABEL_SHA.values()),
        "rule": "binding labels verbatim (sha256 pinned); D0468 near-cancellation = producer status; reduced precision = review U/M; "
                "steward labels recomputed; release-wide labels pinned"})


def check_review_rows(ctx, out):
    bad = []
    rv = ctx.review
    for g, s, c, h, st, b in RELEASED:
        x = rv["per_graph"][g]
        k, v = ctx.by_graph()[g]
        if (x["verdict"], x["entries_pass"], x["n_fail"], x["sign_confirmed"], x["long_eps-3_clean"],
                x["understated_entries_all_eps-3_roundoff"]) != ("PASS", "60/60", 0, True, True, True):
            bad.append((g, "review row"))
        u = x["U_mine_over_M_prereg_rule"]
        if (st == "A" and not u <= 1.4e-5) or (st == "B" and not 1e-4 < u < 1e-3) or not u < 1e-3:
            bad.append((g, "reviewer U/M"))
        if x["M_prod"] != v["M"] or x["producer_max_U_over_M"] != v["max_U_over_M"]:
            bad.append((g, "review M or producer U/M"))
        if abs(x["M_mine"] - x["M_prod"]) > 1e-6 * x["M_prod"]:
            bad.append((g, "reviewer M"))
        released = v["status"].startswith("ok") and x["verdict"] == "PASS" and x["sign_confirmed"] and u < 1e-3
        row = next(r for r in ctx.table["released"] if r["graph"] == g)
        if not released or row["decision"] != "release-with-label":
            bad.append((g, "release rule"))
    nc = rv["negative_controls"]
    allg = [g for g, *_ in RELEASED]
    n0 = [g for g, s, c, *_ in RELEASED if c == "gg-two_loop_born-0"]
    n1 = [g for g, s, c, *_ in RELEASED if c == "gg-two_loop_born-1"]
    for name in ("NC1_sign_flip", "NC3_wrong_host", "NC4_long_dropped"):
        if sorted(nc[name]["bites_on_released"]) != sorted(allg) or nc[name]["does_not_bite_on_released"]:
            bad.append(name)
    if sorted(nc["NC2_colour_swap"]["bites_on_released"]) != sorted(n0) or sorted(nc["NC2_colour_swap"]["does_not_bite_on_released"]) != sorted(n1):
        bad.append("NC2_colour_swap")
    ar = rv["anchor_regression"]
    if not (ar["family_A_D0156"] and ar["family_B_D0487"]) or any(y["verdict"] != "PASS" or not y["gate_max_d_over_M_le_1e-5"]
                                                                  for y in ar["per_graph"].values()):
        bad.append("anchor regression")
    if rv["verdict"]["release_table_counts"] != {"release": 0, "release-with-label": 10, "withhold": 8} or \
            (rv["verdict"]["set_A_target_met"], rv["verdict"]["set_B_target_met"]) != (True, False):
        bad.append("review verdict")
    for h in ("D0158", "D0162", "D0164"):
        if rv["route_crosscheck_set_A_longitudinal"][h]["max_d_over_M"] > 1e-5:
            bad.append(("route cross-check", h))
    res(out, "review_rows", bad, len(RELEASED) * 5 + 8, {"graphs": len(RELEASED),
        "largest_reviewer_U_over_M_set_A": max(rv["per_graph"][g]["U_mine_over_M_prereg_rule"] for g, *_ in RELEASED[:9]),
        "reviewer_U_over_M_D0468": rv["per_graph"]["D0468"]["U_mine_over_M_prereg_rule"],
        "rule": "PASS 60/60, sign confirmed, longitudinal eps^-3 clean; reviewer U/M (Set A <= 1.4e-5, D0468 in (1e-4, 1e-3)); "
                "NC1/NC3/NC4 bite on all 10, NC2 on the 6 n_l^0 graphs only; anchors PASS"})


def check_withheld(ctx, out):
    bad = []
    for r in ctx.table["withheld"]:
        if any(isinstance(x, (int, float)) and not isinstance(x, bool) for x in r.values()) or \
                set(r) != {"key", "stable_id", "cell", "graph", "host", "set", "bubble", "decision", "reason"}:
            bad.append(("number or extra field in a withheld row", r["graph"]))
        if r["reason"] != WITHHELD_REASON[[w for w in WITHHELD if w[0] == r["graph"]][0][3]]:
            bad.append(("withheld reason", r["graph"]))
    for g in ctx.ident["withheld_graphs"]:
        if set(g) - {"key", "stable_id", "cell", "graph", "host", "dashboard_row_at_snapshot", "dashboard_move"}:
            bad.append(("withheld identity fields", g["graph"]))
    wg = {w[0] for w in WITHHELD}
    if set(WH_KEYS) & (set(ctx.vals) | set(ctx.audit["graphs"])) or wg & {v["graph"] for v in ctx.vals.values()}:
        bad.append("withheld graph in the release values or the audit")
    if any(c.split("|")[0] != EV for v in ctx.vals.values() for c in v["charts"]) or \
            any(c.split("|")[0] != EV for g in ctx.audit["graphs"].values() for c in g):
        bad.append("a non-archived event in the release values or the audit")
    if wg & set(ctx.review["per_graph"]) or any(k.split("|")[0] in wg for k in ctx.review["supplementary_after_first_comparison"]["comparison"]):
        bad.append("withheld graph in the review comparison")
    dg = ctx.j("fixtures/withheld-digests.json.gz")
    salt = dg["salt"]
    D = set(dg["digests"]) | ctx.extra_digests
    hits, scanned = [], 0
    for name, b in ctx.texts():
        if name == "fixtures/withheld-digests.json.gz":
            continue
        for m in NUM_RE.finditer(b.decode("utf-8", "replace")):
            x = abs(float(m.group(0)))
            if x == 0.0 or not math.isfinite(x):
                continue
            scanned += 1
            if sha((salt + x.hex()).encode()) in D:
                hits.append((name, m.group(0)))
    if len(dg["digests"]) != dg["count"] or dg["count"] != ctx.prov["withheld_value_scan"]["withheld_numbers"]:
        bad.append("digest count")
    res(out, "withheld", bad + hits, len(ctx.table["withheld"]) + scanned, {"withheld_graphs": len(WITHHELD),
        "numbers_scanned": scanned, "withheld_digests": len(dg["digests"]), "digest_hits": [str(x) for x in hits[:20]],
        "rule": "withheld rows carry only identity, decision and the pinned reason category (no number); no number of any file (decompressed) equals a withheld number (salted sha256 digests)"})


def check_catalogue(ctx, out):
    bad = []
    srcs = ctx.cat["sources"]
    ids = [s["id"] for s in srcs]
    if len(set(ids)) != len(ids):
        bad.append("duplicate ids")
    for s in srcs:
        p = s["path"]
        if not p.startswith(PKG) or p[len(PKG):] not in set(ctx.files) | {"results.json"} or not (HERE / p[len(PKG):]).is_file():
            bad.append("not a file of this package: " + p)
        if s.get("revision") is not None:
            bad.append("revision set: " + s["id"])
    for need in ("README.md", "fixtures/release-table.json", "fixtures/release-values.json.gz", "fixtures/mu-mt-transport-audit.json.gz",
                 "results.json", "verify.py"):
        if PKG + need not in {s["path"] for s in srcs}:
            bad.append("missing " + need)
    mv = ctx.cat["dashboard_moves"]
    ex = mv["expected_counts_after_applying"]
    a = ex["complete_graphs_all_cells"]
    if mv["count"] != EXPECTED_COUNTS["moves"] or mv["by_cell"] != {"gg-two_loop_born-1": 4, "gg-two_loop_born-0": 6} or \
            any((g["from"], g["to"]) != ("not_started", "complete (release with label)") for g in mv["graphs"]):
        bad.append("moves")
    if ex["pending_unapplied_release"]["moves"] != EXPECTED_COUNTS["pending"] or \
            (a["after"], a["of"]) != (EXPECTED_COUNTS["after"], EXPECTED_COUNTS["of"]) or \
            a["after"] != a["complete_at_snapshot"] + EXPECTED_COUNTS["pending"] + EXPECTED_COUNTS["moves"] or \
            a["after_pending_wp3_stage2"] != a["complete_at_snapshot"] + EXPECTED_COUNTS["pending"]:
        bad.append("expected counts")
    bc = ex["by_cell"]
    if sum(x["after"] - x["after_pending_wp3_stage2"] for x in bc.values()) != 10 or \
            sum(x["after_pending_wp3_stage2"] - x["complete_at_snapshot"] for x in bc.values()) != 18:
        bad.append("counts by cell")
    fam = {}
    for g in mv["graphs"]:
        f = "%s|%s" % (g["cell"], g["dashboard_family"])
        fam[f] = fam.get(f, 0) + 1
        idg = next(x for x in ctx.ident["graphs"] if x["stable_id"] == g["stable_id"])
        if idg["dashboard_row_at_snapshot"]["family"] != g["dashboard_family"]:
            bad.append(("family", g["display_name"]))
    if {f: x["moves"] for f, x in ex["by_family"].items()} != fam or any(x["after"] != x["complete_at_snapshot"] + x["moves"]
                                                                          for x in ex["by_family"].values()):
        bad.append("counts by family")
    res(out, "catalogue", bad, len(srcs) + len(mv["graphs"]) + 3, {"sources": len(srcs), "moves": len(mv["graphs"]),
        "by_cell": mv["by_cell"], "complete_after": "%d / %d" % (a["after"], a["of"]),
        "by_family_after": {f: "%d / %d" % (x["after"], x["of"]) for f, x in sorted(ex["by_family"].items())},
        "rule": "every path a file of this package, unique ids, revision unset; 10 moves (4 + 6) not_started -> complete (release with "
                "label); 2,010 at the snapshot + 18 pending (WP3 stage 2) + 10 = 2,038 of 4,482"})


def check_privacy(ctx, out):
    flagged = {}
    n = 0
    for rel, b in ctx.texts():
        n += 1
        why = private(b)
        if why:
            flagged[rel] = why
    res(out, "privacy", sorted(flagged), n, {"files": n, "files_with_private_strings": flagged,
        "rule": "every file (decompressed .gz included): sha256-matched words (user, machine, cluster and scheduler words, run labels, "
                "batch identifiers, excluded record digests), sha256-matched private path roots, the at-sign and home-relative paths "
                "(sha256-matched characters), no doubled-letter label other than the physics 'gg', no batch-identifier-like number"})


def check_readme(ctx, out):
    t = ctx.raw("README.md").decode()
    miss = [s for s in README_STATEMENTS if s not in t]
    miss += [s for _, s, *_ in RELEASED + WITHHELD if s not in t]
    miss += ["%s [%s]" % (g, c) for g, s, c, *_ in RELEASED if "%s [%s]" % (g, c) not in t]
    miss += [x for x in ctx.table["labels_for_readme"] if x not in t] if "labels_for_readme" in ctx.table else []
    for r in ctx.table["released"]:
        miss += [x for x in r["labels_binding_verbatim"] if x not in t]
    res(out, "readme", miss, len(README_STATEMENTS) + len(RELEASED) * 2 + len(WITHHELD),
        {"rule": "README.md names every stable id, display name, binding label (verbatim) and required statement"})


CHECKS = [check_manifest, check_provenance, check_selection, check_identity, check_central_values, check_structure,
          check_chart_transport, check_mu_mt_allowance, check_bubble_relation, check_producer_status, check_release_labels,
          check_review_rows, check_withheld, check_catalogue, check_privacy, check_readme]


def run_checks(ctx):
    out = {}
    for f in CHECKS:
        try:
            f(ctx, out)
        except Exception as e:  # a crashing check is a failing check
            name = f.__name__[len("check_"):]
            out[name] = {"pass": False, "compared": 0, "measured": {"failures": ["exception: %s: %s" % (type(e).__name__, e)]}}
    return out


# ============================================================================================ negative controls
def _row(ctx, g):
    return next(r for r in ctx.table["released"] if r["graph"] == g)


def _val(ctx, g):
    return ctx.by_graph()[g][1]


def ctl_release_withheld_row(ctx):
    r = ctx.table["withheld"][3]
    r["decision"] = "release-with-label"


def ctl_ship_withheld_graph(ctx):
    v = copy.deepcopy(_val(ctx, "D0468"))
    v["graph"], v["graph_id"], v["bubble"] = "D0357", WITHHELD[3][1], "ghost loop"
    ctx.vals[WH_KEYS[3]] = v


def ctl_leak_1tev(ctx):
    v = _val(ctx, "D0162")
    v["charts"]["authors1tev|mu2=1|raw"] = copy.deepcopy(v["charts"]["archived|mu2=1|raw"])


def ctl_withheld_number(ctx):
    x = 3.141592653589793e-07
    ctx.extra_digests.add(sha((ctx.j("fixtures/withheld-digests.json.gz")["salt"] + x.hex()).encode()))
    ctx.extra["notes.txt"] = ("a withheld number: %r\n" % x).encode()


def ctl_number_in_withheld_row(ctx):
    ctx.table["withheld"][0]["reason"] += " (max U/M 0.146)"


def ctl_alter_value(ctx):
    v = _val(ctx, "D0271")
    e = v["charts"]["archived|mu2=1|raw"]["metric"]["value"]["0"]
    e[0] *= 1 + 1e-9


def ctl_alter_u(ctx):
    v = _val(ctx, "D0562")
    v["charts"]["archived|mu2=1|exp"]["graph"]["u_abs"]["-2"] *= 1.5


def ctl_lower_allowance(ctx):
    r = ctx.audit["raised_entries"][0]
    a = ctx.audit["graphs"][r["key"]]["%s|%s" % (r["chart"], r["part"])]["allowance_supported"]
    a[str(r["order"])] = r["u_producer"]


def ctl_drop_raised(ctx):
    ctx.audit["raised_entries"].pop()


def ctl_drop_nc_label(ctx):
    r = _row(ctx, "D0468")
    r["labels_binding_verbatim"] = [x for x in r["labels_binding_verbatim"] if not x.startswith("producer label")]


def ctl_drop_reduced_precision(ctx):
    r = _row(ctx, "D0468")
    r["labels_binding_verbatim"] = [x for x in r["labels_binding_verbatim"] if not x.startswith("reduced precision")]


def ctl_drop_archived_only(ctx):
    _row(ctx, "D0548")["labels_steward"].pop(0)


def ctl_drop_numerator(ctx):
    r = _row(ctx, "D0468")
    r["labels_steward"] = [x for x in r["labels_steward"] if not x.startswith("numerator independence")]


def ctl_weaken_transport(ctx):
    r = _row(ctx, "D0164")
    r["labels_steward"][1] = r["transport_label"] = "mu=mt transport [archived]: producer u covers the deviation at every order"


def ctl_reviewer_precision(ctx):
    ctx.review["per_graph"]["D0468"]["U_mine_over_M_prereg_rule"] = 0.0012


def ctl_review_fail(ctx):
    ctx.review["per_graph"]["D0271"]["verdict"] = "FAIL"


def ctl_nc2_bites_light(ctx):
    nc = ctx.review["negative_controls"]["NC2_colour_swap"]
    nc["bites_on_released"].append("D0158")
    nc["does_not_bite_on_released"].remove("D0158")


def ctl_wrong_cell(ctx):
    ctx.ident["graphs"][1]["cell"] = "gg-two_loop_born-1"


def ctl_swap_ids(ctx):
    a, b = ctx.ident["graphs"][0], ctx.ident["graphs"][3]
    a["stable_id"], b["stable_id"] = b["stable_id"], a["stable_id"]


def ctl_drop_clash(ctx):
    ctx.ident["graphs"][9]["same_name_in_other_cell"] = []


def ctl_catalogue_dir(ctx):
    ctx.cat["sources"].append({"id": "x-fixtures", "title": "x", "path": PKG + "fixtures", "revision": None})


def ctl_catalogue_count(ctx):
    ctx.cat["dashboard_moves"]["expected_counts_after_applying"]["complete_graphs_all_cells"]["after"] = 2039


def ctl_manifest(ctx):
    ctx.files["README.md"] = ctx.files["README.md"] + b"\n"


def ctl_readme_missing_id(ctx):
    ctx.files["README.md"] = ctx.files["README.md"].replace(RELEASED[4][1].encode(), b"<id>")


def _priv(rel, add):
    def f(ctx):
        b = ctx.raw(rel) + add.encode()
        ctx.files[rel] = gzip.compress(b, mtime=0) if rel.endswith(".gz") else b
    return f


def _char(digest):
    return next(chr(i) for i in range(32, 127) if sha_s(chr(i)) == digest)


CONTROLS = [  # (name, mutation, checks that must fail, and only these)
    ("release_a_withheld_row", ctl_release_withheld_row, ["selection"]),
    ("ship_a_withheld_graph", ctl_ship_withheld_graph, ["central_values", "chart_transport", "selection", "withheld"]),
    ("leak_a_1tev_chart", ctl_leak_1tev, ["central_values", "selection", "structure", "withheld"]),
    ("withheld_number_in_a_file", ctl_withheld_number, ["withheld"]),
    ("number_in_a_withheld_row", ctl_number_in_withheld_row, ["withheld"]),
    ("alter_one_value", ctl_alter_value, ["bubble_relation", "central_values", "chart_transport", "structure"]),
    ("alter_one_u", ctl_alter_u, ["central_values"]),
    ("lower_one_allowance", ctl_lower_allowance, ["mu_mt_allowance"]),
    ("drop_one_raised_entry", ctl_drop_raised, ["mu_mt_allowance"]),
    ("drop_near_cancellation_label", ctl_drop_nc_label, ["release_labels"]),
    ("drop_reduced_precision_label", ctl_drop_reduced_precision, ["release_labels"]),
    ("drop_archived_only_label", ctl_drop_archived_only, ["release_labels"]),
    ("drop_numerator_disclosure", ctl_drop_numerator, ["release_labels"]),
    ("weaken_transport_label", ctl_weaken_transport, ["release_labels"]),
    ("reviewer_precision_above_gate", ctl_reviewer_precision, ["release_labels", "review_rows"]),
    ("review_verdict_fail", ctl_review_fail, ["review_rows"]),
    ("nc2_bites_on_light_quark_graph", ctl_nc2_bites_light, ["review_rows"]),
    ("wrong_cell", ctl_wrong_cell, ["identity"]),
    ("swap_stable_ids", ctl_swap_ids, ["identity"]),
    ("drop_display_name_clash", ctl_drop_clash, ["identity"]),
    ("directory_in_catalogue", ctl_catalogue_dir, ["catalogue"]),
    ("wrong_dashboard_count", ctl_catalogue_count, ["catalogue"]),
    ("manifest_tamper", ctl_manifest, ["manifest"]),
    ("readme_missing_stable_id", ctl_readme_missing_id, ["manifest", "readme"]),
    ("privacy_at_sign", _priv("fixtures/release-table.json", " x" + _char(BANNED_CHAR_SHA) + "y"), ["manifest", "privacy"]),
    ("privacy_doubled_letter_label", _priv("fixtures/identity.json", " " + "Q" * 2 + " "), ["manifest", "privacy"]),
    ("privacy_word_inside_gzip", _priv("fixtures/release-values.json.gz", " " + CANARY + " "), ["manifest", "privacy"]),
    ("privacy_home_relative_path", _priv("README.md", " " + _char(TILDE_SHA) + "/x "), ["manifest", "privacy"]),
    ("privacy_path_root", _priv("fixtures/catalogue_entries.json", " /" + CANARY + "/x "), ["manifest", "privacy"]),
    ("privacy_batch_number_shape", _priv("README.md", " " + "".join(str(d) for d in (4, 8, 2, 1, 3, 3, 7, 7)) + " "), ["manifest", "privacy"]),
]


def run_controls(base):
    out = {}
    for name, mut, want in CONTROLS:
        ctx = copy.deepcopy(base)
        mut(ctx)
        res_ = run_checks(ctx)
        failed = sorted(k for k, v in res_.items() if not v["pass"])
        out[name] = {"failed_checks": failed, "expected": sorted(want), "pass": failed == sorted(want)}
    return out


def run():
    ctx = Ctx()
    for rel in list(ctx.files):
        if rel.endswith(".json") or rel.endswith(".json.gz"):
            ctx.j(rel)
    checks = run_checks(ctx)
    controls = run_controls(ctx)
    return {"schema": "gg-wp5-withheld-10-graphs/results/1",
            "package": PKG.rstrip("/"),
            "released": [{"graph": g, "stable_id": s, "cell": c, "host": h, "set": st, "event": EV} for g, s, c, h, st, _ in RELEASED],
            "withheld": [{"graph": g, "stable_id": s, "cell": c} for g, s, c, _ in WITHHELD],
            "all_checks_pass": all(v["pass"] for v in checks.values()),
            "all_controls_fail_as_required": all(v["pass"] for v in controls.values()),
            "counts": {"checks": len(checks), "checks_passed": sum(v["pass"] for v in checks.values()),
                       "negative_controls": len(controls), "controls_as_required": sum(v["pass"] for v in controls.values())},
            "checks": checks, "negative_controls": controls}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--write", action="store_true")
    a = ap.parse_args()
    r = run()
    text = json.dumps(r, indent=1, sort_keys=True) + "\n"
    for k, v in r["checks"].items():
        print("%-18s %s  (%s compared)" % (k, "PASS" if v["pass"] else "FAIL", v["compared"]))
    for k, v in r["negative_controls"].items():
        print("control %-34s %s  fails: %s" % (k, "ok" if v["pass"] else "NOT AS REQUIRED", ", ".join(v["failed_checks"])))
    ok = r["all_checks_pass"] and r["all_controls_fail_as_required"]
    if private(text.encode()):
        print("results text fails the privacy rule: " + private(text.encode()))
        ok = False
    if a.write:
        (HERE / "results.json").write_text(text)
        print("wrote results.json sha256 %s" % sha_s(text))
    else:
        same = (HERE / "results.json").is_file() and (HERE / "results.json").read_text() == text
        print("results.json regenerated identically (sha256 %s)" % sha_s(text) if same else "results.json DIFFERS from this run")
        ok = ok and same
    print("ALL PASS" if ok else "FAILURES")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
