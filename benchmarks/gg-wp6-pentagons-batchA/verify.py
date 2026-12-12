#!/usr/bin/env python3
"""Standard-library verifier of gg WP6 pentagons batch A (hosts D0149-D0154, D0480): 21 two-loop graphs released with label (archived 500 GeV only).

21 two-loop g g -> t tbar H graphs (a massless one-loop self-energy, light-quark, ghost or gluon loop, inserted into a one-loop
pentagon host), keyed by (stable_id, cell): 7 light-quark-loop hosts (n_l^1, gg-two_loop_born-1) and their 14 ghost-loop and
gluon-loop partners (n_l^0, gg-two_loop_born-0). All 21 are new graphs, all release-with-label, 0 withheld; archived event only
(one kinematic point, sqrt(s) = 500 GeV, m_t = 173.3 GeV); bare single Feynman-gauge graphs, the longitudinal part is gauge dependent.

Run from a checkout, a `git archive` extraction or a sparse clone (no network, no third-party module, writes nothing):
    python3 -B verify.py                 # all checks + negative controls; exit 0 = PASS
    python3 -B verify.py --json          # same, machine-readable report on stdout
    python3 -B verify.py --scan FILE     # privacy scan of one extra text file (e.g. a commit message); exit 0 = clean

The privacy rule compares sha256 digests only: this file holds no private word, path root, two-letter label or host name in plain text.

Checks:
  manifest          sha256 of every shipped file against MANIFEST.sha256; no unlisted or missing file
  pins              input records (file and canonical-content sha256), producer assembly files, repository base, schema, event
  inventory         exactly the 21 expected (stable_id, cell) keys: 7 gg-two_loop_born-1 + 14 gg-two_loop_born-0, unique keys and
                    stable ids, cell and n_l power from the bubble, 7 host groups, all new graphs, all release-with-label,
                    review decision carried verbatim, 0 withheld, summary counts
  central_values    per-graph sha256 of the shipped charts equals the release steward's digest of the producer entry
  structure         4 charts x 3 parts x eps^-4..eps^0, finite; M_cell = max |value|; U_abs = max u_abs; U_over_M = U_abs / M_cell;
                    per-graph M, max_U_over_M and max_U_over_M_by_chart
  sum_and_zeros     graph = metric + longitudinal (<= 1e-13 of the chart's largest part scale); eps^-4 of every part is zero
  longitudinal_eps3 structural-zero hosts: |longitudinal eps^-3| <= 1e-13 M_cell (every graph, every chart);
                    exact-pole hosts (if any): longitudinal eps^-3 equals -i (8/3)/(16 pi^2)^2 rho_L(0) V_long[eps^-2] from the
                    shipped exact rational V_long[eps^-2] to <= 1e-13 relative, V_long[eps^-2] = C_8[eps^-1] x 1/4
  chart_transport   exact series transport raw <-> exp and mu2=1 <-> mu=mt (both directions), every graph and part, residual
                    <= 1e-13 of max(M_cell source, M_cell target)
  partner_relation  on each host the ghost-loop and gluon-loop metric (longitudinal) parts equal rho_g(eps) (rho_L(eps)) times the
                    light-quark-loop metric (longitudinal) part, graph = rho_g metric + rho_L longitudinal, exact rational series
                    in eps, <= 1e-13 of the partner chart part's largest coefficient
  labels            review labels verbatim (sha256 pinned per graph); the package labels quote each graph's own numbers
  precision         max U/M <= 1e-4 over all 60 entries of every graph; package maximum as quoted; per-graph review rows
                    (60/60, review U/M <= 1e-4, 0 producer-U understatements); summary maxima equal the per-graph rows
  review_summary    verdict, release table, 1,260/1,260 entries, exact reduction, review evidence, review negative controls
  disjoint          no (stable_id, cell) shared with the sibling WP6 pentagon package or any other results.json in benchmarks/
                    (when present)
  privacy           every shipped file: sha256-matched words, private path roots, the at-sign, home-relative paths,
                    doubled-letter labels (other than the physics 'gg'), job/array-identifier-like numbers
  readme            every stable id, display name and required statement appears in README.md
Negative controls (in memory; each must make exactly its stated checks fail): see CONTROLS.
"""
import copy
import hashlib
import json
import math
import re
import sys
from fractions import Fraction as F
from pathlib import Path

CONFIG = json.loads(r"""{
 "banned_root_sha": [
  "00640895490c231d9d848f6fde7e8ce7a87c60472cf08f04fea0dc88c124c0e1",
  "02025a5828b4c16e257a23f10e8015960c50f557e3228778454fd559b6533c59",
  "2267685ed3f6359657ec3e27b316d87c6a278799a36f4001f897a53ea2f81f07",
  "49a25f9feefaffecad0fcd30c50dc9331cff8b55ece53def6285c09e17e6f5d7",
  "4ea140588150773ce3aace786aeef7f4049ce100fa649c94fbbddb960f1da942",
  "5a9cb6b54ea56d52a69891af8c21afb73d3841611bbabb5d7c61312d81e6e041",
  "7dfb4cf67742cb0660305e56ef816c53fcec892cae7f6ee39b75f34e659d672c",
  "92a5dc04bd6f9fb8f29f8066fed8a5c1e81bc59ad48a11283b63736867e4f2a8",
  "a0745f7ed88cfac6058d1d4cfb57bc71127a28ad7c6756004142a90aab5ee99f",
  "a4d26868017c0ccffe2efe50944ef4211834660cca834c6e9f86dec6a88246fa",
  "c86872dc97dd35aabbbd845130a5fcd6262d80a5c0da34e11e6411efd1e837e9",
  "cf10d3eb4b80f1fdd74306ab6e6152f1822b19451b959eba448ba2d0b2beb22b"
 ],
 "banned_token_sha": [
  "00640895490c231d9d848f6fde7e8ce7a87c60472cf08f04fea0dc88c124c0e1",
  "02025a5828b4c16e257a23f10e8015960c50f557e3228778454fd559b6533c59",
  "054cb3e0cbb8a8f40cb895f050b3e6cf135bc2db0475e146f23242bd7daeb946",
  "06d503a2c267cbbaed8c69e6024d41f596aa6488c70e654c6ae19bf1e3f1c274",
  "07c76ed560bedbfa7f9942e1c55a61adeb5793492f31e0c4a520c113add75a5b",
  "0aae8e191a4113f780adbfeb2b554f171c18f32fb7aedebc5db92e1d6146efcf",
  "0d0806ca41b7b94646d05f90bce3c150c2e4d7bee96e8383f416a18cda846b62",
  "0d6be69b264717f2dd33652e212b173104b4a647b7c11ae72e9885f11cd312fb",
  "10c7fb858a3a81d43f693c56fa640df1b1796d3fdc308bd5e9d2e3abb905cb94",
  "16fd5462d7a90a57aa9644ddaddc458d67b23e3e08001c7a0df33dc4120aec6d",
  "171ed96268c5e29e9c9313259a32f9836076c1b330887b8ab77a250073139a4c",
  "1c13014e76da39bcfe59fdd27555720625591a4acbd0bcb85b9156b6e1f6a917",
  "2ad53ccf115c74179aba5244d059c43ac81c8f49ac5ba157018bf1228aa97603",
  "2b9bbcb8686af76fbb1094211741aa7b981cb5189b2c9558d84d60ef0cbbdd1a",
  "2bb80d537b1da3e38bd30361aa855686bde0eacd7162fef6a25fe97bf527a25b",
  "2ca9126fd53aff231da777a562ad351b0186ab695cc5bd5ad4e8d04a1a43b542",
  "2cb0f6b927854cf9f971608598335a0d2aed17f4ad83acacb8426474ee85dd80",
  "2df962d37ee229c547fb4ebef038a1eaecd0cd6f1c109746f4a9c1fa80329254",
  "2f115aa30561266bc5117e5c12d2f4ec1b238cee5fd8f102a91fe8b2fb63c5e0",
  "300982fbe28b43257d56bd8ba0a6f19d5cbd7cb9409b27764ccc75260379a2e7",
  "35b5b4cea1f329d9716d48781aede7c38ae4efca52e61030672adf6ef8ed93cd",
  "374298ce07e00296d99b3db8860b6ec7002c54d1b83796799a2686fd5bb0851b",
  "3c23fe6ed2b9e7f79cf3d6e9c756afba25ed47c5546539933e2d0f32d877cb14",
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
  "5e884898da28047151d0e56f8dc6292773603d0d6aabbdd62a11ef721d1542d8",
  "6081c4b328d136629bde46182536c0ea49534168b149e40fabd62c1cb113589b",
  "62a19ed7c96c4a0d65434458c900a87fe9994b629166235007a1bd5af63ae850",
  "631aada47deaf488bb72eee0873a20472c8f43ff960f2188f66cc41eb3f35428",
  "666a44f0580788557379b5f8ff05bc006a3ecc4b4bd35f0dd08fa27338c2edea",
  "6bbacce6d386bcfc93dd0722620891762f107b46147892cc5be08c953131c0d7",
  "6bd9bc0ccb08cdedb54cc3a4caf6404297aec10d7bd312cc980c78077a87bf5e",
  "6c793695171e793d7d0080ad7700a2bc50256912cef2492c201e8ecc54b24ab5",
  "6e306c515177ca5a1968fe96b4d727833af2214eaf0922dfda29a1d0d063cf34",
  "7063dece7cccf374d9fa1ee30ff23300fa42477e064e69be7bb6d01c0cfff682",
  "717ddc2fd68c151949e471cf8d9c5040fbaa01c266b904fc8272585c036951f6",
  "745ac6e795605e0bb04f34d77c71580ee073f8c511ce6baa6de1ccc330890e69",
  "74fd3f1c70b533c9dfd57d7d85243c2da09f29df18e9b6f68b9d8dee36a277ef",
  "7d8f4efd71c08133a8c332b4dd3c9bbe0dc7cf9ec55351eb2cd9536ffb7dee8f",
  "7ec5503b4872b25b129726ea0bf10296891e06f16a02475edfa5a443bec5b0f9",
  "80332007feae7b78d14cb58d15fe5c1c7adaa1103a2fdda012e54bc8526c0da8",
  "8178ac72b28d77fcb851fcd301583182bd05d9663ed2ec8131e60f057c2795f7",
  "82a6efe2a510cb14424949f646aae7944385b00654496d02acc5405b73316788",
  "82c3b49a39c0766965884041f2b5a6424afb5c2403584f7cd57ab653f8ef7210",
  "880c6286ffa401d1f96fbcc663e7d270007bc32950d929223f4d019cef9b5c87",
  "8c4efe2323df4e806266aa3868f001500bbb4364c26a29005b5b6b381ec75097",
  "8d694534f69537a8e9ebc818e6bf17e4a7c135f1adbb018456f6020ef00d4831",
  "8dd50c6951151d7362a78a768dc7a325e44533e8c2d32dbc5e1dc9afaa9262d2",
  "8ea090b5a2e92ab5af053a3ac6270039589e020bf40148d130b74df2e48d3971",
  "900362172d2723613236a29e3719e597038a0e71711270dbdf5588f4f4e3896b",
  "94ec70aa889585c42da69bb40f73e01187b9eeed6eb78ee20e6f2c033583203c",
  "9822f98a7c35610041ccc27ef502ee91670d773bb020a4b4cf2e8229c26fb89a",
  "9af211329b2fc82e5efe906062c730082819b23fe8394bc435e0b1bf0458eb54",
  "9b22d8cf147f12fdd3340b91e4a4e9acf998f71ac3849563a032bef84ff07c00",
  "9e343bcfba4cb6b971aa00376a9aa443d1a3c0487a73a4311d87163a9addf492",
  "a3d87e27cb9717b22e9d3798580075563373294c1b7d5b41cc0ddfe430c99f92",
  "a4b818a41f73a5fa8c27acb2bb2fb95a906cdb2d6e5a7b3e17453be1a2d7f2aa",
  "a5c299e2fdd21869360a5e52cb764eafc7b94bd0eed0a2080c427684024242e0",
  "aae4a1510591e53df0352a34b5b7090d39d59918f9a4ce62f4c6744fe3dda007",
  "aaeb4e0cdba6fce3ac108d1148e30dc54f17818d1a8c57f63bc61c4000b4df48",
  "adfb8672f9f5235bcc3cf9ef76444d6baf0cc612da881ff38d7367bec1e4c4ac",
  "b2183bba2a811a948fe1caac63f0923da822e7cc9e67824e189c2571f4a37f39",
  "b7992d017cc6d090a7269d11d46126c8c9e3d8420d0689355be1e12644afa7f8",
  "b7e0487d11349b0b42c91c37a2888565393bdc103e12578caf499dcb082f70ff",
  "bb8b915dba9809ffaf32dfeda7f368d7cf82872ec2cb8b6a5294da009618e595",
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
  "cc1d3b0234846714b0aeda6cc34b057b4305bb83dd447fb88f816efeb59a4e96",
  "cece8a9cecfb6c7e7ee4f3346d5e2544138bfb6e33bec6042a17333a4d3180b0",
  "d0114e64ef85c8f1002341ba206d9b24e1a9157baa8af670081f50ef61f779c3",
  "d48657d89f5c4f8ab15d1435abcc9aede378938a966f6d50e7df7160f2e674b6",
  "d91055197a09a9625f14694092965b96031160609a42bc12fb54a4985c0ea2fa",
  "dbd86c4b97244f24f8adff17b395ac0038e4bc7bc4bedfc9b45c6b7f0eacb554",
  "def0b17f603285ef4336f6e3e3dcd43cd18fd789277ab9d6e086b7e567539e25",
  "df6496dc2eca076b91726aee882ba11bfac62313a89cf0bee89995a9f87ee3f9",
  "df8dc6705f82c73481db1f2801d78dba2c61bb0f1ca181820558894da8ee7dde",
  "e265b6f564601a1fe8dc42785cd18a868bd8013eb5899560e79248767a683e6b",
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
  "f60c068f89d37d1b59306dd3521b73b1f4c69365fe5120a8d84f31b7e80cc5fc",
  "f72ae0c9ef66c9b28790fadd7e6725ab38a5c5d59470f286ff0720eecf36ae00",
  "f9ec3d440f2ad29fabb699ed1e6ac9310bf9ba943abb541035ca32baa97f651e",
  "fb80fbedb3d94a4d8e6c5650f5c731b7c853398941296deed7a849ae3d1b8f9e",
  "fe4a32f848f18369eaafc70a2760e6eeec86d4ea6292c01316d1424d3a8d7169",
  "fe50a84ef6d931ba4d3b5a036db15cb480a63ced840f5678218863302827e178",
  "fe57791e8c548a58daefe5bf00867fbe53c09ea650379458378fd56de2ca1122"
 ],
 "controls": [
  {
   "fn": "perturbed_value",
   "must_fail": [
    "central_values",
    "chart_transport",
    "structure",
    "sum_and_zeros"
   ],
   "name": "perturbed value (mu2=1|raw graph eps^0 x (1+1e-6))"
  },
  {
   "fn": "flip_longitudinal",
   "must_fail": [
    "central_values",
    "partner_relation",
    "sum_and_zeros"
   ],
   "name": "flipped longitudinal sign (one light-quark-loop host, all charts)"
  },
  {
   "fn": "swap_ghost_gluon_rho",
   "must_fail": [
    "inventory",
    "partner_relation"
   ],
   "name": "swapped ghost/gluon rho (partner bubbles exchanged)"
  },
  {
   "fn": "tamper_manifest",
   "must_fail": [
    "manifest"
   ],
   "name": "tampered manifest (results.json bytes changed)"
  },
  {
   "fn": "bad_chart_transport",
   "must_fail": [
    "central_values",
    "chart_transport",
    "partner_relation",
    "structure"
   ],
   "name": "bad chart transport (mu=mt|exp eps^0 x (1+1e-8), all parts)"
  },
  {
   "fn": "duplicate_stable_id",
   "must_fail": [
    "inventory",
    "partner_relation"
   ],
   "name": "duplicate stable_id (one graph twice)"
  },
  {
   "fn": "withheld_row",
   "must_fail": [
    "inventory"
   ],
   "name": "withheld row (decision withhold)"
  },
  {
   "fn": "inflate_u",
   "must_fail": [
    "central_values",
    "labels",
    "precision"
   ],
   "name": "inflated U (mu=mt|raw graph U/M 1.5e-4 > 1e-4)"
  },
  {
   "fn": "tampered_label",
   "must_fail": [
    "labels"
   ],
   "name": "tampered package label"
  },
  {
   "fn": "tampered_review_label",
   "must_fail": [
    "labels"
   ],
   "name": "tampered review label"
  },
  {
   "fn": "structural_zero",
   "must_fail": [
    "central_values",
    "chart_transport",
    "longitudinal_eps3",
    "partner_relation"
   ],
   "name": "structural zero broken (longitudinal eps^-3 + 1e-12 M_cell)"
  },
  {
   "fn": "cell_mismatch",
   "must_fail": [
    "central_values",
    "inventory",
    "labels"
   ],
   "name": "cell mismatch (light-quark-loop host in gg-two_loop_born-0)"
  },
  {
   "fn": "review_pull",
   "must_fail": [
    "review_summary"
   ],
   "name": "review max pull 1.5"
  },
  {
   "fn": "review_reduction",
   "must_fail": [
    "review_summary"
   ],
   "name": "review exact-reduction mismatch"
  },
  {
   "fn": "review_evidence",
   "must_fail": [
    "review_summary"
   ],
   "name": "review evidence out of bounds"
  },
  {
   "fn": "sibling_overlap",
   "must_fail": [
    "disjoint"
   ],
   "name": "(stable_id, cell) overlap with another package"
  },
  {
   "fn": "private_word",
   "must_fail": [
    "privacy"
   ],
   "name": "private word (canary)"
  },
  {
   "fn": "private_root",
   "must_fail": [
    "privacy"
   ],
   "name": "private path root (canary)"
  },
  {
   "fn": "at_sign",
   "must_fail": [
    "privacy"
   ],
   "name": "at-sign"
  },
  {
   "fn": "job_number",
   "must_fail": [
    "privacy"
   ],
   "name": "job-identifier-like number"
  },
  {
   "fn": "two_letter_label",
   "must_fail": [
    "privacy"
   ],
   "name": "doubled-letter label"
  },
  {
   "fn": "exact_pole_value",
   "must_fail": [
    "central_values",
    "chart_transport",
    "longitudinal_eps3",
    "partner_relation",
    "sum_and_zeros"
   ],
   "name": "exact longitudinal pole value broken (D0153 family eps^-3 x (1+1e-10))"
  },
  {
   "fn": "exact_pole_V",
   "must_fail": [
    "longitudinal_eps3",
    "pins"
   ],
   "name": "exact V_long[eps^-2] tampered (D0154)"
  }
 ],
 "entry_sha": {
  "01ac29f517fa603fead0a50a705c9760|gg-two_loop_born-0": "a5efd2d6c855befb6475e1be7987f4e1c5bdf870efbfcbc5680ad70e40fe59d7",
  "072351f5a40f93931ffe741b058554a4|gg-two_loop_born-1": "217773c7bede63249edb639515bc66696d5df61438ba7ccdc2d2bab35888d980",
  "1106230febcc12ed3098ae229c0dc1e2|gg-two_loop_born-1": "e259c1ab952d027e7c88e0bf11c9894d761094e75e6c6cefb3fd437a9848d602",
  "1158a08bcd8420490387a72e161c7932|gg-two_loop_born-0": "8723da94d64ff42d465396085429297fa1b6e0658d244081762bbe86fe700743",
  "1ade8bed5af0d3add8148815fb685a82|gg-two_loop_born-1": "933ff9e93d764d03709c8fe340b016d0205ec10335406438f8e5b1d03f571b87",
  "316224072e6287a242f7e930d353bfbb|gg-two_loop_born-1": "86f7f0cdf200b9a22a3347e105147d761762a0e0537be9fb7eb2c3d799a4046e",
  "3b0832375e19634f1c49731648ce7ad0|gg-two_loop_born-0": "004022d39c7992e2c2b75db38d9ec47c0f5931f6ceb500cba049b52d1b754d9e",
  "3e39fd5a269ef3737964e1b15f806298|gg-two_loop_born-0": "3a7d504432dff098730179138a99ac4bc8915b4bf8198c18b82dc0c27a156cc4",
  "4648038ac0c5a786c3e9be28b68a1c43|gg-two_loop_born-0": "c61f76c88ff1635a3c17d22ca7037f04e8dbc0e8945c409292ded19e8bf02230",
  "47a05f4398bc2c2fc88f58cbe536ba00|gg-two_loop_born-0": "6e68625e0fb1f00cac61c37b09623b9553f30000aea0c017356ec734629a794e",
  "4c05a465a508f4673e2af82e12f0f224|gg-two_loop_born-0": "702a0493e11c0cba8d8bdb1b0fe686da367d3f5cb1d923c9fcf2908a8cdfc536",
  "57a22f2eaba829d88d24202e6c37db3d|gg-two_loop_born-0": "7d42eed06e5c78607d13130a2efcac09da39bef3cbaa4be804f65662bbc414ea",
  "8b385f48cc62905df1ef36ca09f7e21a|gg-two_loop_born-1": "78b7c0242a037907c65aea9c170bb967cf01c7dc9b6943bc3353d0ddb119e437",
  "90c39c5a8eb3f93d4cca76ce021a4b56|gg-two_loop_born-0": "3681ad97573b62964e300a9edd7c2a728c737d2acbce7fce792a80da42d385d3",
  "ab17a7b21ae77a03b72ba408aaccf87c|gg-two_loop_born-1": "fb83c6ff9bbea8893c1a7e575b9266f1e25f4fbcc4909c7947e409da68ee8edf",
  "b4c7e861133c509f345aacad9daae29c|gg-two_loop_born-1": "b308b71f66834cb0cc79380bee8ba12daebbd5d8e4c653efeed256a33d5abcb1",
  "b58e6097a1aabb195aab3394dc8098ce|gg-two_loop_born-0": "c88c44196af2883d5bd93980bacc23b93817f6cce542528fe048bb05fec5d6cc",
  "bc710dcc9175d095db53e98f33a17f3e|gg-two_loop_born-0": "381cb5a2d5c80c7cedd84e3de3b7139727f5349b53c6d8cfdce0f5c2d8fa5b1e",
  "d15368aea552c505408eee8aef62baaa|gg-two_loop_born-0": "9fe8b2b22c874711eb3aaccdcbf8131ed41d0cd5c18fc41b7a4872fcbe3ab538",
  "eb248d2860ebaa7d3680e52f6220af5a|gg-two_loop_born-0": "4868f88d8b98ae0b0c7d135de494c90ba038ed78b844f3111c99a3f1d66672c1",
  "eb4a198b385367f31be89fd5f70defa0|gg-two_loop_born-0": "af80a02b738291c4a45fae0b6ad7203e3a797367ae6af489150797eb36d78c5f"
 },
 "evidence_bounds": {
  "X7c_others_sum_over_largest_term_max": [
   0,
   1e-12
  ],
  "longitudinal_pentagon_contribution_over_M_max": [
   0,
   1e-12
  ],
  "pySecDec_D0149_max_pull": [
   0,
   0.97
  ],
  "top_adjacent_long_eps-3_over_M_max": [
   0,
   1e-13
  ]
 },
 "evidence_exact": {
  "numerator_rederived_by_review": false,
  "pySecDec_D0149_orders": [
   -2,
   -1,
   0,
   1
  ],
  "pySecDec_D0149_pass": true,
  "rho_pass": true
 },
 "expected": [
  [
   "D0149",
   "1106230febcc12ed3098ae229c0dc1e2",
   "gg-two_loop_born-1",
   "D0149",
   "light-quark loop"
  ],
  [
   "D0261",
   "01ac29f517fa603fead0a50a705c9760",
   "gg-two_loop_born-0",
   "D0149",
   "ghost loop"
  ],
  [
   "D0535",
   "d15368aea552c505408eee8aef62baaa",
   "gg-two_loop_born-0",
   "D0149",
   "gluon loop"
  ],
  [
   "D0150",
   "8b385f48cc62905df1ef36ca09f7e21a",
   "gg-two_loop_born-1",
   "D0150",
   "light-quark loop"
  ],
  [
   "D0259",
   "eb4a198b385367f31be89fd5f70defa0",
   "gg-two_loop_born-0",
   "D0150",
   "ghost loop"
  ],
  [
   "D0533",
   "47a05f4398bc2c2fc88f58cbe536ba00",
   "gg-two_loop_born-0",
   "D0150",
   "gluon loop"
  ],
  [
   "D0151",
   "ab17a7b21ae77a03b72ba408aaccf87c",
   "gg-two_loop_born-1",
   "D0151",
   "light-quark loop"
  ],
  [
   "D0262",
   "1158a08bcd8420490387a72e161c7932",
   "gg-two_loop_born-0",
   "D0151",
   "ghost loop"
  ],
  [
   "D0536",
   "4c05a465a508f4673e2af82e12f0f224",
   "gg-two_loop_born-0",
   "D0151",
   "gluon loop"
  ],
  [
   "D0152",
   "072351f5a40f93931ffe741b058554a4",
   "gg-two_loop_born-1",
   "D0152",
   "light-quark loop"
  ],
  [
   "D0260",
   "b58e6097a1aabb195aab3394dc8098ce",
   "gg-two_loop_born-0",
   "D0152",
   "ghost loop"
  ],
  [
   "D0534",
   "bc710dcc9175d095db53e98f33a17f3e",
   "gg-two_loop_born-0",
   "D0152",
   "gluon loop"
  ],
  [
   "D0153",
   "b4c7e861133c509f345aacad9daae29c",
   "gg-two_loop_born-1",
   "D0153",
   "light-quark loop"
  ],
  [
   "D0257",
   "eb248d2860ebaa7d3680e52f6220af5a",
   "gg-two_loop_born-0",
   "D0153",
   "ghost loop"
  ],
  [
   "D0531",
   "3b0832375e19634f1c49731648ce7ad0",
   "gg-two_loop_born-0",
   "D0153",
   "gluon loop"
  ],
  [
   "D0154",
   "1ade8bed5af0d3add8148815fb685a82",
   "gg-two_loop_born-1",
   "D0154",
   "light-quark loop"
  ],
  [
   "D0258",
   "3e39fd5a269ef3737964e1b15f806298",
   "gg-two_loop_born-0",
   "D0154",
   "ghost loop"
  ],
  [
   "D0532",
   "90c39c5a8eb3f93d4cca76ce021a4b56",
   "gg-two_loop_born-0",
   "D0154",
   "gluon loop"
  ],
  [
   "D0480",
   "316224072e6287a242f7e930d353bfbb",
   "gg-two_loop_born-1",
   "D0480",
   "light-quark loop"
  ],
  [
   "D0368",
   "57a22f2eaba829d88d24202e6c37db3d",
   "gg-two_loop_born-0",
   "D0480",
   "ghost loop"
  ],
  [
   "D0858",
   "4648038ac0c5a786c3e9be28b68a1c43",
   "gg-two_loop_born-0",
   "D0480",
   "gluon loop"
  ]
 ],
 "extra_labels": {},
 "hosts": [
  "D0149",
  "D0150",
  "D0151",
  "D0152",
  "D0153",
  "D0154",
  "D0480"
 ],
 "inputs": {
  "content_sha256_rules": {
   "independent_review": "sha256 of json.dumps(record without content_sha256, content_sha256_rule, privacy_scan, sort_keys=True, separators=(',', ':'), ensure_ascii=True)",
   "producer_base": "sha256 of json.dumps(record without content_sha256, content_sha256_rule, privacy_scan, indent=1)",
   "producer_tightened": "sha256 of json.dumps(record without content_sha256, content_sha256_rule, privacy_scan, indent=1)"
  },
  "independent_review": {
   "content_sha256": "0741d00c7348078e242a8a0dfe539e3b02751d609fefd69abafa6f87e38df186",
   "file_sha256": "6e4e17ed8f673f2e5bce5d362337ccfa3c37fe27c5700d1a56a94cb40992358b",
   "schema": "milestone/gg-wp6-batchA-7hosts-independent/1",
   "verdict": "PASS-WITH-FINDINGS"
  },
  "pole_audits": {
   "D0153": "7a734bb89f8c3913744418f20973b6c8c0df83e328ae3467ebc5f928fb6fa2ef",
   "D0154": "9cc9475464e161a89f8e56cb93e3938af55bfeca48b2adb1bebc445a634b4d40"
  },
  "producer_assembly_files": {
   "D0149": {
    "record": "tightened",
    "sha256": "baf14aab477c6d0c35316a9f011f8e058279874fc36042c4317021a81c551d01"
   },
   "D0150": {
    "record": "tightened",
    "sha256": "6761f8c4bf024e5c644fb4f0e56ccf3efa17eb2693b3f9be59733ffec3b22fdf"
   },
   "D0151": {
    "record": "tightened",
    "sha256": "4e4e238fa0debbac36f2df96dfa944c5459b828b6657cbe3da5b724ce3466b67"
   },
   "D0152": {
    "record": "tightened",
    "sha256": "ca80bfe1f5f3b16d84ca0f246778f27d13311d19e921852f65153b0d94d73c74"
   },
   "D0153": {
    "record": "tightened",
    "sha256": "64fabfe736298b75610e326a054d066122413bd1efa6a3bae9a8028ad9214d25"
   },
   "D0154": {
    "record": "tightened",
    "sha256": "f486c37c867377d72e774137b202ee7f26b3578e60e9abb5c0b4bed0ae1cd379"
   },
   "D0480": {
    "record": "base",
    "sha256": "a25bced8832922a50777c1cd08dab265e01fe097f40d243a240f3494b0331235"
   }
  },
  "producer_base": {
   "content_sha256": "a92fb4cad7ecb914c0a597d9db75310cc4ed94b53ea8dc2cc829d97eec2d2987",
   "file_sha256": "54c4aa714412c5ca91930b9f337275016eb08db2a4a1ee2af4d9e54954817268",
   "schema": "milestone/gg-wp6-batchA-7hosts/1"
  },
  "producer_tightened": {
   "content_sha256": "8fbe08c9d16655605ae097b981b0e3b3fa25c30095d3fe24721936d9383e5a16",
   "file_sha256": "6ef4b146862fca11edb909096744d218921a4dc5e7482636dde4742d28ec2f5d",
   "schema": "milestone/gg-wp6-batchA-7hosts-tightened/1"
  },
  "repository_base": "8d06f8e589c21fccb3736cc4283f4b6786fff411",
  "schema_note": "record schema strings are given without their project prefix"
 },
 "label_regex": {
  "numerator": null,
  "uncertainty": "^uncertainty: shipped U = producer per-order U = max\\(delta1, delta2, \\|R1 - R2\\|\\), delta = 3 sigma per route \\(max U/M = ([0-9.]+e[+-][0-9]+|[0-9.]+)\\); independent review 60/60 entries agree \\(max pull ([0-9.]+e[+-][0-9]+|[0-9.]+), max \\|rev-prod\\|/M = ([0-9.]+e[+-][0-9]+|[0-9.]+), review max U/M = ([0-9.]+e[+-][0-9]+|[0-9.]+)\\), producer U understated in 0 entries$",
  "x7c": "^longitudinal eps\\^-3 is nonzero and exact \\(X7c3402b1f1\\): .* the shipped value equals the exact analytic value to ([0-9.]+e[+-][0-9]+|[0-9.]+) relative in all 4 charts; eps\\^-4 \\(all parts\\) vanishes$",
  "zero": "^structural zeros: eps\\^-4 \\(all parts\\) and longitudinal eps\\^-3 vanish \\(max \\|long eps\\^-3\\|/M_cell = ([0-9.]+e[+-][0-9]+|[0-9.]+) <= 1e-13, every chart\\); treat as exact zeros$"
 },
 "label_sha": {
  "01ac29f517fa603fead0a50a705c9760|gg-two_loop_born-0": "f67fd6f087f1fd055245c6ea5f78bd41cd034d4bc080e306b020f900e099d0be",
  "072351f5a40f93931ffe741b058554a4|gg-two_loop_born-1": "f5d73465ad18425da75203f28bada0708e91e611b883dd5a5f81ad4911b399a3",
  "1106230febcc12ed3098ae229c0dc1e2|gg-two_loop_born-1": "4331bbee416e7d1b85d1ccbddcb59bd469d8961a30e61331ce29fce51867c1e5",
  "1158a08bcd8420490387a72e161c7932|gg-two_loop_born-0": "2483d26aaf980840c24a6538e9a9f5e26ec8305438f9ad893450325c19b529f8",
  "1ade8bed5af0d3add8148815fb685a82|gg-two_loop_born-1": "cb4a6ca30aeabfbe322b1bc816b472e1b4a484640d352054658e2129ef9a6e10",
  "316224072e6287a242f7e930d353bfbb|gg-two_loop_born-1": "84c367b89b996847e4036959f71d38aaabb50db8704e45ab6aac755d4ee3b7cc",
  "3b0832375e19634f1c49731648ce7ad0|gg-two_loop_born-0": "129a675d1522e9d5c552d93a3e0a6256ebbaa12ac1c2e598dfc802142c95c181",
  "3e39fd5a269ef3737964e1b15f806298|gg-two_loop_born-0": "118b134a4d86fe7caa4995516f19e167dda334e5d43b8f72eca8b2eb21ed1f48",
  "4648038ac0c5a786c3e9be28b68a1c43|gg-two_loop_born-0": "4fec319401b7c4e916487ba87fbf3df769f77741462e20e43b02172a6c72e3ea",
  "47a05f4398bc2c2fc88f58cbe536ba00|gg-two_loop_born-0": "10a7267fd1eec80d05616cad42820e053e9266c386a3f11913a2c2a464aa54c0",
  "4c05a465a508f4673e2af82e12f0f224|gg-two_loop_born-0": "3bc54f19a7a039b5dfbf36cfe41550e6c9ffdb1e51298777b340ba4c8b7cd2b5",
  "57a22f2eaba829d88d24202e6c37db3d|gg-two_loop_born-0": "7f09fd891ae486d5a03fc4c79a30f1fd145a99fb6687b5c406356e51c87e6576",
  "8b385f48cc62905df1ef36ca09f7e21a|gg-two_loop_born-1": "023dde29084e05752b87e9b7f107abec8303bae2335ea92a2de71cc25efc769f",
  "90c39c5a8eb3f93d4cca76ce021a4b56|gg-two_loop_born-0": "52673c2c65e128d75aa31b41a9f5c02c4a4030cf1156caf61db75533ed39354e",
  "ab17a7b21ae77a03b72ba408aaccf87c|gg-two_loop_born-1": "fef1d70c359b5ba6f370973f60bdf6e17b5b85dfe40240e7abe24141dfa3cb3d",
  "b4c7e861133c509f345aacad9daae29c|gg-two_loop_born-1": "72b6ea5f950be13a21b1e0c0f18c605c09da52a4936a2f05a0fe706247ceacb6",
  "b58e6097a1aabb195aab3394dc8098ce|gg-two_loop_born-0": "5738b0509b765ef1318a57df64f02f22dbf0be4dd418f53137f370958323c279",
  "bc710dcc9175d095db53e98f33a17f3e|gg-two_loop_born-0": "237b30734ff05428a9f016bf070ce74a4b496f3f29708552c9ea78b709902e74",
  "d15368aea552c505408eee8aef62baaa|gg-two_loop_born-0": "565f1ba40039ff4bc2c9e711a6d6eab057e006008b64a1e49de02b7e320613dc",
  "eb248d2860ebaa7d3680e52f6220af5a|gg-two_loop_born-0": "952e919b536f0c5423b720afdb71fa6da8f9f39ea690df8c980da627e86320bf",
  "eb4a198b385367f31be89fd5f70defa0|gg-two_loop_born-0": "e6b0fb2986ac4ba41cc24f57980fb97f1b160843a733de33b18b094a9eefda8b"
 },
 "label_unc_review_fields": [
  "max_pull",
  "max_diff_over_M",
  "max_U_rev_over_M"
 ],
 "max_pull_bound": 1.0,
 "n_package_labels": 2,
 "nc_targets": {
  "cell": "D0480",
  "dup": "D0149",
  "evidence_key": "pySecDec_D0149_max_pull",
  "flip": "D0480",
  "inflate": "D0261",
  "label": "D0535",
  "perturb": "D0149",
  "swap": [
   "D0261",
   "D0535"
  ],
  "transport": "D0858",
  "withheld": "D0858",
  "x7c_group": [
   "D0153",
   "D0257",
   "D0531"
  ],
  "x7c_host": "D0154",
  "zero": "D0150"
 },
 "package": "gg-wp6-pentagons-batchA",
 "per_graph_pull": true,
 "per_host_reduction": false,
 "quoted_max_U_over_M": 8.14e-05,
 "quoted_max_U_rev_over_M": 3.9e-05,
 "quoted_max_pull": 0.1,
 "readme_statements": [
  "archived event",
  "500 GeV",
  "bare single Feynman-gauge graph",
  "gauge dependent",
  "release-with-label",
  "(stable_id, cell)",
  "python3 -B verify.py",
  "graph = metric + longitudinal",
  "1,260/1,260",
  "1,260 complex entries",
  "60 entries",
  "0 withheld",
  "+7 `gg-two_loop_born-1`",
  "+14 `gg-two_loop_born-0`",
  "X7c3402b1f1",
  "C_8[eps^-1] x 1/4",
  "290,754/290,754",
  "pySecDec",
  "not** independently re-derive the numerators",
  "D0480"
 ],
 "reduction_checks": 290754,
 "required_host_labels": {
  "D0153": [
   "X7c3402b1f1 physics qualification: nonzero exact longitudinal eps^-3, equal to the UV-pole term of the massless-corner triangle (producer master 8 = reviewer [0,0,1,1,1]); genuine given the exported long_direct numerator"
  ],
  "D0154": [
   "X7c3402b1f1 physics qualification: nonzero exact longitudinal eps^-3, equal to the UV-pole term of the massless-corner triangle (producer master 8 = reviewer [0,0,1,1,1]); genuine given the exported long_direct numerator"
  ],
  "D0480": [
   "D0480 family: tightened vs base producer records differ in metadata keys only (shared fields identical)"
  ]
 },
 "required_labels": [
  "bare single Feynman-gauge graph at one kinematic point (archived, 500 GeV)",
  "longitudinal part gauge dependent",
  "numerator not independently re-derived by the reviewer (exported metric/long_direct numerators taken as given)"
 ],
 "review_decision_verbatim": "release-with-label",
 "review_label_sha": {
  "01ac29f517fa603fead0a50a705c9760|gg-two_loop_born-0": "0d0689d600fadeb121dc9bb69a1e5e8b9827edd4fc057abfbe8adf11ef33ed5a",
  "072351f5a40f93931ffe741b058554a4|gg-two_loop_born-1": "0d0689d600fadeb121dc9bb69a1e5e8b9827edd4fc057abfbe8adf11ef33ed5a",
  "1106230febcc12ed3098ae229c0dc1e2|gg-two_loop_born-1": "0d0689d600fadeb121dc9bb69a1e5e8b9827edd4fc057abfbe8adf11ef33ed5a",
  "1158a08bcd8420490387a72e161c7932|gg-two_loop_born-0": "0d0689d600fadeb121dc9bb69a1e5e8b9827edd4fc057abfbe8adf11ef33ed5a",
  "1ade8bed5af0d3add8148815fb685a82|gg-two_loop_born-1": "d2516830719c872a63e65414c53af0d930f080e9e829e119851ca254f2b50621",
  "316224072e6287a242f7e930d353bfbb|gg-two_loop_born-1": "fc835b44221c5deb5a0e811aa02dbc63635f99ee6f08f41129f5c2c81bde1412",
  "3b0832375e19634f1c49731648ce7ad0|gg-two_loop_born-0": "d2516830719c872a63e65414c53af0d930f080e9e829e119851ca254f2b50621",
  "3e39fd5a269ef3737964e1b15f806298|gg-two_loop_born-0": "d2516830719c872a63e65414c53af0d930f080e9e829e119851ca254f2b50621",
  "4648038ac0c5a786c3e9be28b68a1c43|gg-two_loop_born-0": "fc835b44221c5deb5a0e811aa02dbc63635f99ee6f08f41129f5c2c81bde1412",
  "47a05f4398bc2c2fc88f58cbe536ba00|gg-two_loop_born-0": "0d0689d600fadeb121dc9bb69a1e5e8b9827edd4fc057abfbe8adf11ef33ed5a",
  "4c05a465a508f4673e2af82e12f0f224|gg-two_loop_born-0": "0d0689d600fadeb121dc9bb69a1e5e8b9827edd4fc057abfbe8adf11ef33ed5a",
  "57a22f2eaba829d88d24202e6c37db3d|gg-two_loop_born-0": "fc835b44221c5deb5a0e811aa02dbc63635f99ee6f08f41129f5c2c81bde1412",
  "8b385f48cc62905df1ef36ca09f7e21a|gg-two_loop_born-1": "0d0689d600fadeb121dc9bb69a1e5e8b9827edd4fc057abfbe8adf11ef33ed5a",
  "90c39c5a8eb3f93d4cca76ce021a4b56|gg-two_loop_born-0": "d2516830719c872a63e65414c53af0d930f080e9e829e119851ca254f2b50621",
  "ab17a7b21ae77a03b72ba408aaccf87c|gg-two_loop_born-1": "0d0689d600fadeb121dc9bb69a1e5e8b9827edd4fc057abfbe8adf11ef33ed5a",
  "b4c7e861133c509f345aacad9daae29c|gg-two_loop_born-1": "d2516830719c872a63e65414c53af0d930f080e9e829e119851ca254f2b50621",
  "b58e6097a1aabb195aab3394dc8098ce|gg-two_loop_born-0": "0d0689d600fadeb121dc9bb69a1e5e8b9827edd4fc057abfbe8adf11ef33ed5a",
  "bc710dcc9175d095db53e98f33a17f3e|gg-two_loop_born-0": "0d0689d600fadeb121dc9bb69a1e5e8b9827edd4fc057abfbe8adf11ef33ed5a",
  "d15368aea552c505408eee8aef62baaa|gg-two_loop_born-0": "0d0689d600fadeb121dc9bb69a1e5e8b9827edd4fc057abfbe8adf11ef33ed5a",
  "eb248d2860ebaa7d3680e52f6220af5a|gg-two_loop_born-0": "d2516830719c872a63e65414c53af0d930f080e9e829e119851ca254f2b50621",
  "eb4a198b385367f31be89fd5f70defa0|gg-two_loop_born-0": "0d0689d600fadeb121dc9bb69a1e5e8b9827edd4fc057abfbe8adf11ef33ed5a"
 },
 "review_reason_sha": {
  "01ac29f517fa603fead0a50a705c9760|gg-two_loop_born-0": "cd7956cdad40de18753756dae3cf8075b6f95badb2a7e251f7156a571e41c9ee",
  "072351f5a40f93931ffe741b058554a4|gg-two_loop_born-1": "c3bd2df0a7ed740f35fc552d0cfcb146db787348e1d1c8bfca03f02ed993cf08",
  "1106230febcc12ed3098ae229c0dc1e2|gg-two_loop_born-1": "8ea3101a1eac7ddc90f409a6ded1838d1d8de42892fc286df77505bc7c313799",
  "1158a08bcd8420490387a72e161c7932|gg-two_loop_born-0": "07a7ec91dd60e095ec8a6b072b3ddf8e6b8b3125af3a31e8bbe7e06a6d1f8791",
  "1ade8bed5af0d3add8148815fb685a82|gg-two_loop_born-1": "e930813e3cef6ea0d46ff1d1979903e4d0a417a245bf174f61879c34a73ef9ff",
  "316224072e6287a242f7e930d353bfbb|gg-two_loop_born-1": "f471bcdde6ef56826a104a7c608fd25889da24813818486b021ce1a6bda0f4ea",
  "3b0832375e19634f1c49731648ce7ad0|gg-two_loop_born-0": "fc377976ddd35adf48a01a01cc360bc29a857506dcaebfe2b513717b857b3ae8",
  "3e39fd5a269ef3737964e1b15f806298|gg-two_loop_born-0": "02dd13c09ff7cfabd89203add98f58fea11b3bd6b84ab8b929f9a8e1eb1248b3",
  "4648038ac0c5a786c3e9be28b68a1c43|gg-two_loop_born-0": "28af0038590cd941b23c397e926fbfef19cd1edfba454dbea15a227642391477",
  "47a05f4398bc2c2fc88f58cbe536ba00|gg-two_loop_born-0": "bf355a3e5d15d320a0c1da0447ad80bbc5ba8033c880f8c86808bdb79fb9bfda",
  "4c05a465a508f4673e2af82e12f0f224|gg-two_loop_born-0": "1ef3903d9f5dd0b94d8186ea3b10419248ee541df6966e716b11233d5c63c512",
  "57a22f2eaba829d88d24202e6c37db3d|gg-two_loop_born-0": "786cffd34a2684f0ee37dea7dc805ae0e1456aa165fd43b531d152166ed52e7e",
  "8b385f48cc62905df1ef36ca09f7e21a|gg-two_loop_born-1": "fded1b8cf716ff34c316b9dc0d87e6e3191bc1a834706b3c21a0180080fc9bfd",
  "90c39c5a8eb3f93d4cca76ce021a4b56|gg-two_loop_born-0": "6fdd4ac11eb4c644ee4846eb67d0afe99f6c10ae8adef8496b0be5529bcf1070",
  "ab17a7b21ae77a03b72ba408aaccf87c|gg-two_loop_born-1": "2bb6fd9c9e7c8b02759f7f859e56fa335905b80c8a5afff84a442e8777b8d51f",
  "b4c7e861133c509f345aacad9daae29c|gg-two_loop_born-1": "9073900aaf28a4f93720882128692dc4902e264062897ea571f6e90afc8664f2",
  "b58e6097a1aabb195aab3394dc8098ce|gg-two_loop_born-0": "5cf88f90554c6836db228255baeff2b75ff6d0b77386cc4120eaaae70179297a",
  "bc710dcc9175d095db53e98f33a17f3e|gg-two_loop_born-0": "0090d12bad4eca845bc46dfa12d45fd6e27fc50d3d44fea2626b5ca6f1164ccb",
  "d15368aea552c505408eee8aef62baaa|gg-two_loop_born-0": "7b567c175843ba90d60795cd423de1e9bccff700a3fcfe05875bd2ee1e915464",
  "eb248d2860ebaa7d3680e52f6220af5a|gg-two_loop_born-0": "6d44838626b8c03c3fa5f8009c65e436c8c20b51e5375c627b07f3e2bce84000",
  "eb4a198b385367f31be89fd5f70defa0|gg-two_loop_born-0": "3fd5fca4cf2309b48a053ad517a9cabba5617c891146f576ddd8b84742efc7d3"
 },
 "review_release_table_counts": {
  "release": 0,
  "release-with-label": 21,
  "withhold": 0
 },
 "schema": "gg-wp6-pentagons-batchA/1",
 "sibling": "gg-wp6-pentagons-batchB",
 "x7c_hosts": [
  "D0153",
  "D0154"
 ],
 "x7c_sha": "2bacf09e37f1853650a855fa7e7cef92a68a395e0f7fc3c92f1631738a3d9508"
}""")

HERE = Path(__file__).resolve().parent
EV = "archived"
CH = ("mu2=1|exp", "mu2=1|raw", "mu=mt|exp", "mu=mt|raw")
PARTS = ("graph", "metric", "longitudinal")
ORD = (-4, -3, -2, -1, 0)
MT = 173.3
EG = 0.5772156649015329
TOL_REL = 1e-13
GATE_U_OVER_M = 1e-4
EXPECTED = [tuple(x) for x in CONFIG["expected"]]          # (display name, stable_id, cell, host, bubble)
KEYS = ["%s|%s" % (x[1], x[2]) for x in EXPECTED]
CELL = {"light-quark loop": "gg-two_loop_born-1", "ghost loop": "gg-two_loop_born-0", "gluon loop": "gg-two_loop_born-0"}
NL = {"light-quark loop": "n_l^1", "ghost loop": "n_l^0", "gluon loop": "n_l^0"}
RHO_L0 = {"light-quark loop": F(1), "ghost loop": F(3, 4), "gluon loop": F(-33, 4)}
K_EPS3 = (8.0 / 3.0) / (16 * math.pi ** 2) ** 2   # graph long eps^-3 = -i K rho_L(0) V_long[eps^-2]

# ---------------------------------------------------------------- privacy digests (sha256 of lower-case tokens / path roots)
# user, machine, cluster and scheduler words, run labels, login words, quota-receipt digest prefixes
BANNED_TOKEN_SHA = frozenset(CONFIG["banned_token_sha"])
BANNED_ROOT_SHA = frozenset(CONFIG["banned_root_sha"])
BANNED_CHAR_SHA = "c3641f8544d7c02f3580b07c0f9887f0c6a27ff5ab1d4a3e29caf197cfc299ae"   # the at-sign
TILDE_SHA = "7ace431cb61584cb9b8dc7ec08cf38ac0a2d649660be86d349fb43108b542fa4"         # home-relative paths: this character then a slash
TOKEN_RE = re.compile(r"[a-z0-9_]+")
HEX_RE = re.compile(r"[0-9a-f]{8,}")
ROOT_RE = re.compile(r"/([A-Za-z_]+)/")
DOUBLE_RE = re.compile(r"(?<![A-Za-z0-9])([A-Za-z])\1(?![A-Za-z0-9])")
JOBNUM_RE = re.compile(r"(?<![\w./+-])(?![012]{8}(?![\w/]))[0-9]{7,9}(?![\w/.])")


def sha(b):
    return hashlib.sha256(b).hexdigest()


def sha_s(s):
    return sha(s.encode())


CANARY = "canary" + sha_s(CONFIG["package"] + "-canary")[:10]   # not private; banned below so the privacy controls need no private word
BANNED_TOKEN = BANNED_TOKEN_SHA | {sha_s(CANARY)}
BANNED_ROOT = BANNED_ROOT_SHA | {sha_s(CANARY)}


def canon(o):
    return json.dumps(o, sort_keys=True, separators=(",", ":"), ensure_ascii=False).encode()


def private(b):
    t = b.decode("utf-8", "replace")
    low = t.lower()
    toks = set(TOKEN_RE.findall(low)) | set(re.findall(r"[a-z0-9]+", low))
    toks |= {w[:8] for w in toks if HEX_RE.fullmatch(w)}
    if any(sha_s(w) in BANNED_TOKEN for w in toks):
        return "private word"
    if any(sha_s(w.lower()) in BANNED_ROOT for w in set(ROOT_RE.findall(t))):
        return "private path root"
    chars = set(t)
    if any(sha_s(ch) == BANNED_CHAR_SHA for ch in chars):
        return "at-sign"
    tl = [ch for ch in chars if sha_s(ch) == TILDE_SHA]
    if tl and (tl[0] + "/") in t:
        return "home-relative path"
    if any(m.group(0) != "gg" for m in DOUBLE_RE.finditer(t)):
        return "doubled-letter label"
    if JOBNUM_RE.search(t):
        return "job-identifier-like number"
    return None


# ============================================================================================ context
KEY_RE = re.compile(r"[0-9a-f]{32}\|[A-Za-z0-9_-]+")


def collect_keys(o, out):
    """(stable_id|graph_id, cell) pairs and 'id|cell' keys anywhere in a released results.json"""
    if isinstance(o, dict):
        sid = o.get("stable_id", o.get("graph_id"))
        if isinstance(sid, str) and isinstance(o.get("cell"), str):
            out.add("%s|%s" % (sid, o["cell"]))
        k = o.get("key")
        if isinstance(k, str) and KEY_RE.fullmatch(k):
            out.add(k)
        for v in o.values():
            collect_keys(v, out)
    elif isinstance(o, list):
        for v in o:
            collect_keys(v, out)


class Ctx:
    def __init__(self):
        self.files = {}
        for p in sorted(HERE.rglob("*")):
            if p.is_file() and "__pycache__" not in p.parts:
                self.files[str(p.relative_to(HERE))] = p.read_bytes()
        self.res = json.loads(self.files["results.json"]) if "results.json" in self.files else {}
        self.extra = {}
        self.sibling, self.others = None, {}
        sib = HERE.parent / CONFIG["sibling"] / "results.json"
        if sib.is_file():
            s = set()
            collect_keys(json.loads(sib.read_bytes()), s)
            self.sibling = s
        for p in sorted(HERE.parent.glob("*/results.json")):
            if p.parent.name in (HERE.name, CONFIG["sibling"]):
                continue
            s = set()
            try:
                collect_keys(json.loads(p.read_bytes()), s)
            except ValueError:
                continue
            self.others[p.parent.name] = s

    def graphs(self):
        return self.res.get("graphs", [])

    def by_key(self):
        return {g["key"]: g for g in self.graphs()}


def res(out, name, bad, compared, measured):
    measured = dict(measured)
    measured["failures"] = [str(x) for x in bad][:20]
    out[name] = {"pass": not bad, "compared": compared, "measured": measured}


def cx(v):
    return complex(v[0], v[1])


def ser(p):
    return {n: cx(p["value"][str(n)]) for n in ORD}


def transport(s, lam):
    """exp(lam eps) x s, exact on eps^-4..eps^0"""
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


# D = 4 - 2 eps as polynomials in eps: c(D) = -2(D-2)/(D-1) -> (-4 + 4 eps)/(3 - 2 eps);
# gluon c_g = (6D-5)/(4(D-1)) = (19 - 12 eps)/(12 - 8 eps), c_L = (7D-6)/(4(D-1)) = (22 - 14 eps)/(12 - 8 eps);
# ghost c_g = 1/(4(D-1)) = 1/(12 - 8 eps), c_L = -(D-2)/(4(D-1)) = (-2 + 2 eps)/(12 - 8 eps); C_A/T_F = 6
C_Q = ([F(-4), F(4)], [F(3), F(-2)])
C_X = {"gluon loop": (([F(19), F(-12)], [F(12), F(-8)]), ([F(22), F(-14)], [F(12), F(-8)])),
       "ghost loop": (([F(1)], [F(12), F(-8)]), ([F(-2), F(2)], [F(12), F(-8)]))}
RHO_EXACT = {b: [pdiv_series([6 * x for x in pmul(nx, C_Q[1])], pmul(dx, C_Q[0])) for nx, dx in C_X[b]] for b in C_X}
RHO = {b: [[float(x) for x in r] for r in RHO_EXACT[b]] for b in RHO_EXACT}
assert all(RHO_EXACT[b][1][0] == RHO_L0[b] for b in RHO_EXACT)


def mul(s, t):
    return {n: sum(t[k] * s.get(n - k, 0) for k in range(0, n + 5) if k < len(t)) for n in ORD}


def fmt2(x):
    return float("%.2g" % x)


def same(label_numbers, values):
    """numbers quoted in a label equal the field values rounded to 2 significant digits"""
    return len(label_numbers) == len(values) and all(float(a) == fmt2(b) for a, b in zip(label_numbers, values))


def part(g, c, p):
    return g["charts"][EV + "|" + c][p]


# ============================================================================================ checks
def check_manifest(ctx, out):
    bad = []
    lines = [x for x in ctx.files.get("MANIFEST.sha256", b"").decode().splitlines() if x.strip()]
    listed = {}
    for x in lines:
        h, p = x.split("  ", 1)
        if p in listed:
            bad.append("duplicate line: " + p)
        listed[p] = h
    files = set(ctx.files) - {"MANIFEST.sha256"}
    for p in sorted(files - set(listed)):
        bad.append("unlisted: " + p)
    for p in sorted(set(listed) - files):
        bad.append("missing: " + p)
    for p in sorted(set(listed) & files):
        if sha(ctx.files[p]) != listed[p]:
            bad.append("sha256 mismatch: " + p)
    res(out, "manifest", bad, len(listed), {"files": sorted(listed), "rule": "every shipped file except MANIFEST.sha256 listed with its sha256"})


def check_pins(ctx, out):
    bad = []
    if ctx.res.get("inputs") != CONFIG["inputs"]:
        bad.append("inputs differ from the pinned records")
    if ctx.res.get("schema") != CONFIG["schema"]:
        bad.append("schema")
    ev = ctx.res.get("event", {})
    if ev.get("name") != EV or ev.get("m_t_GeV") != MT or ev.get("sqrt_s_GeV") != 500.0 or "archived event only" not in ev.get("coverage", ""):
        bad.append("event")
    x = ctx.res.get("exact_longitudinal_pole")
    if CONFIG["x7c_hosts"] and sha(canon(x)) != CONFIG["x7c_sha"]:
        bad.append("exact longitudinal pole block differs from the pinned producer and review records")
    if not CONFIG["x7c_hosts"] and x is not None:
        bad.append("unexpected exact longitudinal pole block")
    res(out, "pins", bad, 4, {name: v.get("file_sha256") for name, v in CONFIG["inputs"].items() if isinstance(v, dict) and "file_sha256" in v})


def check_inventory(ctx, out):
    bad = []
    gs = ctx.graphs()
    keys = [g.get("key") for g in gs]
    sids = [g.get("stable_id") for g in gs]
    if len(gs) != 21:
        bad.append("graph count %d != 21" % len(gs))
    if len(set(keys)) != len(keys):
        bad.append("duplicate (stable_id, cell) key")
    if len(set(sids)) != len(sids):
        bad.append("duplicate stable_id")
    if sorted(set(keys)) != sorted(KEYS):
        bad.append("key set differs from the expected 21")
    exp = {"%s|%s" % (s, c): (n, s, c, h, b) for n, s, c, h, b in EXPECTED}
    rv = CONFIG["review_decision_verbatim"]
    for g in gs:
        e = exp.get(g.get("key"))
        if e is None:
            continue
        n = e[0]
        got = (g.get("graph"), g.get("stable_id"), g.get("cell"), g.get("host"), g.get("bubble"))
        if got != e:
            bad.append((n, "identity", got))
        if g.get("key") != "%s|%s" % (g.get("stable_id"), g.get("cell")) or CELL.get(g.get("bubble")) != g.get("cell"):
            bad.append((n, "key or cell from bubble"))
        if g.get("n_l_power") != NL.get(g.get("bubble")) or g.get("event") != EV or not re.fullmatch(r"[0-9a-f]{32}", str(g.get("stable_id"))):
            bad.append((n, "n_l, event or stable_id form"))
        if g.get("decision") != "release-with-label" or g.get("review_decision_verbatim") != rv:
            bad.append((n, "decision %s / review %s" % (g.get("decision"), g.get("review_decision_verbatim"))))
        if g.get("package_role") != "new_graph" or g.get("already_public") is not False:
            bad.append((n, "package_role"))
        L, R = g.get("labels", []), g.get("review_labels_verbatim", [])
        if not R or L[:len(R)] != R:
            bad.append((n, "labels must start with the review labels verbatim"))
    hosts = {}
    for g in gs:
        hosts.setdefault(g.get("host"), []).append(g.get("bubble"))
    if sorted(hosts) != sorted(CONFIG["hosts"]) or any(sorted(v) != ["ghost loop", "gluon loop", "light-quark loop"] for v in hosts.values()):
        bad.append("host groups must be the 7 hosts, each exactly one light-quark, ghost and gluon loop")
    by_cell = {}
    for g in gs:
        by_cell[g.get("cell")] = by_cell.get(g.get("cell"), 0) + 1
    s = ctx.res.get("summary", {})
    withheld = sum(1 for g in gs if g.get("decision") != "release-with-label")
    if (s.get("graphs"), s.get("new_graphs"), s.get("withheld")) != (21, 21, 0) or withheld or \
            s.get("package_decisions") != {"release-with-label": 21, "withhold": 0} or \
            s.get("review_release_table_counts") != CONFIG["review_release_table_counts"] or \
            s.get("new_graphs_by_cell") != {"gg-two_loop_born-1": 7, "gg-two_loop_born-0": 14} or by_cell != s.get("new_graphs_by_cell"):
        bad.append("summary counts")
    res(out, "inventory", bad, len(gs), {"graphs": len(gs), "by_cell": by_cell, "hosts": len(hosts), "withheld": withheld,
        "rule": "key = stable_id|cell; 21 keys exactly, unique; 7 hosts x (light-quark, ghost, gluon); all new, all release-with-label"})


def check_central_values(ctx, out):
    bad = []
    for g in ctx.graphs():
        if sha(canon(g.get("charts"))) != CONFIG["entry_sha"].get(g.get("key")):
            bad.append((g.get("graph"), "charts sha256"))
    res(out, "central_values", bad, len(ctx.graphs()), {"rule": "sha256 of each graph's canonical charts equals the pinned producer-entry digest"})


def check_structure(ctx, out):
    bad = []
    for g in ctx.graphs():
        C = g.get("charts", {})
        if sorted(C) != sorted(EV + "|" + c for c in CH):
            bad.append((g["graph"], "charts"))
            continue
        ok, bychart = True, {}
        for c in CH:
            chart = C[EV + "|" + c]
            if sorted(chart) != sorted(PARTS):
                bad.append((g["graph"], c, "parts"))
                ok = False
                continue
            for p in PARTS:
                e = chart[p]
                if sorted(e) != ["M_cell", "U_abs", "U_over_M", "u_abs", "value"] or sorted(e["value"]) != sorted(str(n) for n in ORD) \
                        or sorted(e["u_abs"]) != sorted(str(n) for n in ORD):
                    bad.append((g["graph"], c, p, "fields or orders"))
                    ok = False
                    continue
                if not all(math.isfinite(x) for n in ORD for x in e["value"][str(n)] + [e["u_abs"][str(n)]]) or min(e["u_abs"].values()) < 0:
                    bad.append((g["graph"], c, p, "finite"))
                    continue
                if e["M_cell"] != max(abs(cx(e["value"][str(n)])) for n in ORD) or not e["M_cell"] > 0:
                    bad.append((g["graph"], c, p, "M_cell"))
                if e["U_abs"] != max(e["u_abs"].values()):
                    bad.append((g["graph"], c, p, "U_abs"))
                if abs(e["U_over_M"] - e["U_abs"] / e["M_cell"]) > 1e-15 * e["U_over_M"]:
                    bad.append((g["graph"], c, p, "U_over_M"))
                bychart[c] = max(bychart.get(c, 0.0), e["U_over_M"])
        if not ok:
            continue
        M = max(abs(cx(C[EV + "|" + c]["graph"]["value"][str(n)])) for c in ("mu2=1|raw", "mu2=1|exp") for n in ORD)
        if M != g.get("M") or g.get("max_U_over_M") != max(bychart.values()) or g.get("max_U_over_M_by_chart") != bychart:
            bad.append((g["graph"], "M, max_U_over_M or max_U_over_M_by_chart"))
    res(out, "structure", bad, len(ctx.graphs()) * 12, {"rule": "4 charts x 3 parts x eps^-4..eps^0 finite; M_cell = max |value|; U_abs = max u_abs; "
        "U_over_M = U_abs/M_cell; M = max |graph| over mu2=1 charts; max_U_over_M (by chart) = max U_over_M"})


def check_sum_and_zeros(ctx, out):
    bad, ws, wz, n = [], 0.0, 0.0, 0
    for g in ctx.graphs():
        for c in CH:
            s = {p: ser(part(g, c, p)) for p in PARTS}
            sc = max(part(g, c, p)["M_cell"] for p in PARTS)
            r = max(abs(s["graph"][k] - s["metric"][k] - s["longitudinal"][k]) for k in ORD) / sc
            z = max(abs(s[p][-4]) for p in PARTS)
            ws, wz, n = max(ws, r), max(wz, z), n + 1
            if r > TOL_REL:
                bad.append((g["graph"], c, "graph != metric + longitudinal", r))
            if z != 0.0:
                bad.append((g["graph"], c, "eps^-4 not zero", z))
    res(out, "sum_and_zeros", bad, n, {"worst_graph_minus_parts_over_scale": ws, "worst_abs_eps_m4": wz, "tolerance": TOL_REL,
        "rule": "graph = metric + longitudinal (scale = max M_cell of the three parts of the chart); eps^-4 coefficient of every part is 0"})


def analytic_eps3(ctx, host, bubble):
    V = ctx.res["exact_longitudinal_pole"]["per_host"][host]["V_long_eps^-2_GeV_exact"]
    vr, vi = float(F(V[0])), float(F(V[1]))
    r = float(RHO_L0[bubble])
    return complex(K_EPS3 * vi * r, -K_EPS3 * vr * r)


def check_longitudinal_eps3(ctx, out):
    bad, wz, wa, nz, na, mins = [], 0.0, 0.0, 0, 0, {}
    xh = set(CONFIG["x7c_hosts"])
    for g in ctx.graphs():
        for c in CH:
            e = part(g, c, "longitudinal")
            v = cx(e["value"]["-3"])
            if g["host"] in xh:
                try:
                    a = analytic_eps3(ctx, g["host"], g["bubble"])
                except (KeyError, TypeError, ValueError, ZeroDivisionError) as ex:
                    bad.append((g["graph"], c, "analytic value unavailable", repr(ex)))
                    continue
                r = abs(v - a) / abs(a)
                wa, na = max(wa, r), na + 1
                mins[g["graph"]] = min(mins.get(g["graph"], 1.0), abs(v) / e["M_cell"])
                if r > TOL_REL:
                    bad.append((g["graph"], c, "longitudinal eps^-3 != exact analytic value", r))
                if abs(v) / e["M_cell"] < 1e-7:
                    bad.append((g["graph"], c, "exact-pole host must have a nonzero longitudinal eps^-3"))
            else:
                z = abs(v) / e["M_cell"]
                wz, nz = max(wz, z), nz + 1
                if z > TOL_REL:
                    bad.append((g["graph"], c, "structural zero", z))
    for g in ctx.graphs():
        le = g.get("longitudinal_eps3", {})
        vs = [cx(part(g, c, "longitudinal")["value"]["-3"]) for c in CH]
        try:
            if g["host"] in xh:
                rec = max(abs(v - analytic_eps3(ctx, g["host"], g["bubble"])) / abs(analytic_eps3(ctx, g["host"], g["bubble"])) for v in vs)
                key = "max_rel_dev_from_analytic"
            else:
                rec = max(abs(v) / part(g, c, "longitudinal")["M_cell"] for v, c in zip(vs, CH))
                key = "max_over_M_cell"
            if abs(le.get(key, -1) - rec) > 1e-12 * max(rec, 1e-300):
                bad.append((g["graph"], "recorded longitudinal eps^-3 number", le.get(key), rec))
        except (KeyError, TypeError, ValueError, ZeroDivisionError) as ex:
            bad.append((g["graph"], "longitudinal eps^-3 record", repr(ex)))
    xp = ctx.res.get("exact_longitudinal_pole")
    if xh:
        for h in sorted(xh):
            try:
                d = xp["per_host"][h]
                V = complex(float(F(d["V_long_eps^-2_GeV_exact"][0])), float(F(d["V_long_eps^-2_GeV_exact"][1])))
                m8 = d["massless_corner_master"]
                c8, t8 = cx(m8["C_eps^-1"]), cx(m8["contribution"])
                if F(m8["J_eps^-1"]) != F(1, 4) or abs(c8 * 0.25 - t8) > 1e-15 * abs(t8):
                    bad.append((h, "master 8 term != C_8[eps^-1] x 1/4"))
                if abs(V - t8) > 1e-12 * d["max_single_master_contribution"]:
                    bad.append((h, "V_long[eps^-2] != C_8[eps^-1] x 1/4 within 1e-12 of the largest master term", abs(V - t8) / d["max_single_master_contribution"]))
                if abs(cx(d["review"]["triangle_00111_term"]) - t8) > 1e-12 * abs(t8) or d["review"]["others_sum_over_largest_term"] > 1e-12:
                    bad.append((h, "review triangle term"))
                if abs(cx(d["review"]["V_long_eps^-2"]) - V) > 1e-15 * abs(V):
                    bad.append((h, "review V_long[eps^-2]"))
            except (KeyError, TypeError, ValueError, ZeroDivisionError) as ex:
                bad.append((h, "exact pole block", repr(ex)))
    res(out, "longitudinal_eps3", bad, nz + na, {"structural_zero_entries": nz, "worst_zero_over_M_cell": wz, "exact_pole_entries": na,
        "worst_rel_dev_from_analytic": wa, "min_nonzero_over_M_cell": mins, "tolerance": TOL_REL,
        "rule": "zero hosts: |long eps^-3| <= 1e-13 M_cell; exact-pole hosts: long eps^-3 = -i (8/3)/(16 pi^2)^2 rho_L(0) V_long[eps^-2] "
                "(rho_L(0) = 1, 3/4, -33/4) <= 1e-13 relative, V_long[eps^-2] = C_8[eps^-1] x 1/4"})


def check_chart_transport(ctx, out):
    bad, worst, at, n = [], 0.0, None, 0
    L2, G2 = 2 * math.log(MT ** 2), 2 * EG
    maps = (("mu2=1|raw", "mu2=1|exp", G2), ("mu2=1|exp", "mu2=1|raw", -G2), ("mu=mt|raw", "mu=mt|exp", G2), ("mu=mt|exp", "mu=mt|raw", -G2),
            ("mu2=1|raw", "mu=mt|raw", L2), ("mu=mt|raw", "mu2=1|raw", -L2), ("mu2=1|exp", "mu=mt|exp", L2), ("mu=mt|exp", "mu2=1|exp", -L2),
            ("mu2=1|raw", "mu=mt|exp", L2 + G2), ("mu=mt|exp", "mu2=1|raw", -(L2 + G2)))
    for g in ctx.graphs():
        for a, b, lam in maps:
            for p in PARTS:
                t, tg = transport(ser(part(g, a, p)), lam), ser(part(g, b, p))
                sc = max(part(g, a, p)["M_cell"], part(g, b, p)["M_cell"])
                r = max(abs(t[k] - tg[k]) for k in ORD) / sc
                n += 1
                if r > worst:
                    worst, at = r, [g["graph"], a + " -> " + b, p]
                if r > TOL_REL:
                    bad.append((g["graph"], a + " -> " + b, p, r))
    res(out, "chart_transport", bad, n, {"worst_over_scale": worst, "at": at, "tolerance": TOL_REL, "m_t_GeV": MT,
        "rule": "exp chart = exp(2 gamma_E eps) x raw; mu=mt chart = (m_t^2)^(2 eps) x mu2=1 chart; both directions; "
                "scale = max(M_cell source, M_cell target)"})


def check_partner_relation(ctx, out):
    bad, worst, at, n = [], 0.0, None, 0
    hosts = {}
    for g in ctx.graphs():
        hosts.setdefault(g.get("host"), []).append(g)
    groups = {}
    for h in sorted(hosts):
        byb = {}
        for g in hosts[h]:
            byb.setdefault(g.get("bubble"), []).append(g)
        groups[h] = sorted(x["graph"] for x in hosts[h])
        if sorted(byb) != ["ghost loop", "gluon loop", "light-quark loop"] or any(len(v) != 1 for v in byb.values()):
            bad.append((h, "host group must be exactly one light-quark, ghost and gluon loop"))
            continue
        q = byb["light-quark loop"][0]
        for b in ("ghost loop", "gluon loop"):
            x = byb[b][0]
            rg, rl = RHO[b]
            for c in CH:
                pm, pl = mul(ser(part(q, c, "metric")), rg), mul(ser(part(q, c, "longitudinal")), rl)
                for p, pred in (("metric", pm), ("longitudinal", pl), ("graph", {k: pm[k] + pl[k] for k in ORD})):
                    tg = ser(part(x, c, p))
                    S = max(abs(tg[k]) for k in ORD)
                    r = max(abs(pred[k] - tg[k]) for k in ORD) / S
                    n += 1
                    if r > worst:
                        worst, at = r, [x["graph"], c, p]
                    if r > TOL_REL:
                        bad.append((x["graph"], c, p, r))
    res(out, "partner_relation", bad, n, {"worst_over_chart_part_max": worst, "at": at, "tolerance": TOL_REL, "host_groups": groups,
        "rho": {b: {"rho_g": [str(v) for v in RHO_EXACT[b][0][:4]], "rho_L": [str(v) for v in RHO_EXACT[b][1][:4]]} for b in RHO_EXACT},
        "coefficients": "rho_X = (C_A/T_F) c_X/c, c = -2(D-2)/(D-1); gluon c_g = (6D-5)/(4(D-1)), c_L = (7D-6)/(4(D-1)); "
                        "ghost c_g = 1/(4(D-1)), c_L = -(D-2)/(4(D-1)); D = 4 - 2 eps"})


NUM_RE = r"([0-9.]+e[+-][0-9]+|[0-9.]+)"


def check_labels(ctx, out):
    bad = []
    L_UNC = re.compile(CONFIG["label_regex"]["uncertainty"])
    L_ZERO = re.compile(CONFIG["label_regex"]["zero"])
    L_X7C = re.compile(CONFIG["label_regex"]["x7c"])
    L_NUM = re.compile(CONFIG["label_regex"]["numerator"]) if CONFIG["label_regex"].get("numerator") else None
    for g in ctx.graphs():
        L = g.get("labels", [])
        if sha(canon(L)) != CONFIG["label_sha"].get(g.get("key")):
            bad.append((g.get("graph"), "labels differ from the pinned labels"))
        if sha(canon(g.get("review_labels_verbatim"))) != CONFIG["review_label_sha"].get(g.get("key")):
            bad.append((g.get("graph"), "review labels not verbatim"))
        if sha(canon(g.get("review_reasons"))) != CONFIG["review_reason_sha"].get(g.get("key")):
            bad.append((g.get("graph"), "review reasons not verbatim"))
        for req in CONFIG["required_labels"]:
            if req not in L:
                bad.append((g.get("graph"), "required label missing: " + req[:60]))
        rv = g.get("review", {})
        u = [m for m in (L_UNC.match(x) for x in L) if m]
        vals = [g.get("max_U_over_M", 0)] + [rv.get(k, 0) for k in CONFIG["label_unc_review_fields"]]
        if len(u) != 1 or not same(u[0].groups(), vals):
            bad.append((g.get("graph"), "uncertainty label vs numbers"))
        le = g.get("longitudinal_eps3", {})
        if g.get("host") in CONFIG["x7c_hosts"]:
            m = [m for m in (L_X7C.match(x) for x in L) if m]
            if le.get("kind") != "exact pole" or len(m) != 1 or not same(m[0].groups(), [le.get("max_rel_dev_from_analytic", 1)]):
                bad.append((g.get("graph"), "exact-pole label"))
            if any(L_ZERO.match(x) for x in L):
                bad.append((g.get("graph"), "exact-pole host carries a structural-zero label"))
        else:
            m = [m for m in (L_ZERO.match(x) for x in L) if m]
            if le.get("kind") != "structural zero" or len(m) != 1 or not same(m[0].groups(), [le.get("max_over_M_cell", 1)]):
                bad.append((g.get("graph"), "structural-zero label"))
        for x in CONFIG["required_host_labels"].get(g.get("host"), []):
            if x not in L:
                bad.append((g.get("graph"), "host-specific review label missing"))
        if L_NUM:
            m = [m for m in (L_NUM.match(x) for x in L) if m]
            if len(m) != 1 or not same(m[0].groups(), [rv.get("numerator_max_rel_residual", 1)]):
                bad.append((g.get("graph"), "numerator label"))
        extra = CONFIG["extra_labels"].get(g.get("host"), [])
        if any(x not in L for x in extra):
            bad.append((g.get("graph"), "host label missing"))
        if len(L) != len(g.get("review_labels_verbatim", [])) + CONFIG["n_package_labels"] + len(extra):
            bad.append((g.get("graph"), "label count"))
    res(out, "labels", bad, len(ctx.graphs()), {"rule": "review labels and reasons verbatim (sha256 pinned); required campaign disclosures present; "
        "package label numbers equal the graph's own fields"})


def check_precision(ctx, out):
    bad = []
    gs = ctx.graphs()
    s = ctx.res.get("summary", {})
    worst, at = 0.0, None
    for g in gs:
        for c in CH:
            for p in PARTS:
                e = part(g, c, p)
                for k in ORD:
                    r = e["u_abs"][str(k)] / e["M_cell"]
                    if r > worst:
                        worst, at = r, [g["graph"], c, p, k]
                    if r > GATE_U_OVER_M:
                        bad.append((g["graph"], c, p, k, "U/M > 1e-4", r))
    mu = max((g["max_U_over_M"] for g in gs), default=1)
    if s.get("max_U_prod_over_M") != mu or float("%.3g" % mu) != CONFIG["quoted_max_U_over_M"] or mu > GATE_U_OVER_M:
        bad.append(("package max U/M", mu, s.get("max_U_prod_over_M"), CONFIG["quoted_max_U_over_M"]))
    for g in gs:
        rv = g.get("review", {})
        if rv.get("entries_agree") != "60/60" or rv.get("max_U_rev_over_M", 1) > GATE_U_OVER_M or rv.get("U_prod_understated", 1) != 0:
            bad.append((g["graph"], "review row"))
        pr = g.get("producer", {})
        if pr.get("entries_agree") != "60/60" or pr.get("max_U_over_M") != g["max_U_over_M"]:
            bad.append((g["graph"], "producer row"))
    rc = s.get("review_comparison", {})
    mur = max((g.get("review", {}).get("max_U_rev_over_M", 1) for g in gs), default=1)
    if rc.get("max_U_rev_over_M") != mur or mur > CONFIG["quoted_max_U_rev_over_M"]:
        bad.append(("review max U/M", mur, rc.get("max_U_rev_over_M")))
    res(out, "precision", bad, len(gs) * 60, {"worst_U_over_M_entry": worst, "at": at, "gate": GATE_U_OVER_M, "max_U_prod_over_M": mu,
        "quoted": CONFIG["quoted_max_U_over_M"], "review_max_U_rev_over_M": mur, "rule": "every entry u_abs / M_cell <= 1e-4; review rows 60/60"})


def check_review_summary(ctx, out):
    bad = []
    s = ctx.res.get("summary", {})
    gs = ctx.graphs()
    if s.get("verdict") != "PASS-WITH-FINDINGS" or s.get("review_release_table_counts") != CONFIG["review_release_table_counts"]:
        bad.append("verdict or release table")
    rc = s.get("review_comparison", {})
    if (rc.get("entries"), rc.get("agree"), rc.get("U_prod_understated")) != (1260, 1260, 0):
        bad.append("1260/1260 entries")
    if rc.get("max_pull", 9) > CONFIG["max_pull_bound"] or float("%.2g" % rc.get("max_pull", 9)) != CONFIG["quoted_max_pull"]:
        bad.append(("max pull", rc.get("max_pull")))
    if CONFIG["per_graph_pull"] and max((g["review"].get("max_pull", 9) for g in gs), default=9) != rc.get("max_pull"):
        bad.append("max pull vs per-graph rows")
    er = s.get("exact_reduction", {})
    if er.get("mismatches") != 0 or er.get("checks") != CONFIG["reduction_checks"]:
        bad.append(("exact reduction", er.get("checks"), er.get("mismatches")))
    if CONFIG["per_host_reduction"]:
        ph = er.get("per_host", {})
        if sorted(ph) != sorted(CONFIG["hosts"]) or sum(v["checks"] for v in ph.values()) != er.get("checks") or \
                any(v["mismatches"] or v["held_out"] != [600, 0, 0] or v["tarasov"] != [360, 0, 0] for v in ph.values()):
            bad.append("per-host reduction, held-out and Tarasov identities")
    nc = s.get("negative_controls_review", {})
    if not nc or not all(nc.values()):
        bad.append("review negative controls")
    ev = s.get("review_evidence", {})
    for k, (lo, hi) in CONFIG["evidence_bounds"].items():
        v = ev.get(k)
        if not isinstance(v, (int, float)) or isinstance(v, bool) or not (lo <= v <= hi):
            bad.append(("review evidence", k, v))
    for k, want in CONFIG["evidence_exact"].items():
        if ev.get(k) != want:
            bad.append(("review evidence", k, ev.get(k)))
    res(out, "review_summary", bad, 6 + len(CONFIG["evidence_bounds"]) + len(CONFIG["evidence_exact"]),
        {"entries": "%s/%s" % (rc.get("agree"), rc.get("entries")), "max_pull": rc.get("max_pull"), "reduction_checks": er.get("checks"),
         "reduction_mismatches": er.get("mismatches"), "evidence": ev})


def check_disjoint(ctx, out):
    bad = []
    mine = {g.get("key") for g in ctx.graphs()}
    sids = {g.get("stable_id") for g in ctx.graphs()}
    if ctx.sibling is not None:
        if mine & ctx.sibling:
            bad.append(("shared with " + CONFIG["sibling"], sorted(mine & ctx.sibling)[:3]))
        if sids & {k.split("|", 1)[0] for k in ctx.sibling}:
            bad.append(("stable_id shared with " + CONFIG["sibling"]))
        if len(ctx.sibling) != 21:
            bad.append(("sibling key count", len(ctx.sibling)))
    for name, ks in sorted(ctx.others.items()):
        if mine & ks:
            bad.append(("shared with benchmarks/" + name, sorted(mine & ks)[:3]))
    res(out, "disjoint", bad, len(ctx.others) + (ctx.sibling is not None), {"sibling_present": ctx.sibling is not None,
        "sibling_keys": len(ctx.sibling or ()), "other_packages_scanned": len(ctx.others),
        "other_keys_scanned": sum(len(v) for v in ctx.others.values()),
        "rule": "no (stable_id, cell) of this package in the sibling WP6 pentagon package or in any other benchmarks/*/results.json present"})


def check_privacy(ctx, out):
    bad = []
    for rel, b in sorted(ctx.files.items()) + sorted(ctx.extra.items()):
        for what, data in (("path", rel.encode()), ("content", b)):
            hit = private(data)
            if hit:
                bad.append((rel, what, hit))
    res(out, "privacy", bad, len(ctx.files) + len(ctx.extra), {"hits": len(bad), "rule": "sha256-matched words and path roots, at-sign, "
        "home-relative paths, doubled-letter labels other than 'gg', job-identifier-like numbers"})


def check_readme(ctx, out):
    bad = []
    t = ctx.files.get("README.md", b"").decode("utf-8", "replace")
    for n, s, c, h, b in EXPECTED:
        if s not in t or n not in t:
            bad.append(("README missing", n))
    for st in CONFIG["readme_statements"]:
        if st not in t:
            bad.append(("README missing statement", st))
    res(out, "readme", bad, len(EXPECTED) + len(CONFIG["readme_statements"]), {})


CHECKS = [check_manifest, check_pins, check_inventory, check_central_values, check_structure, check_sum_and_zeros, check_longitudinal_eps3,
          check_chart_transport, check_partner_relation, check_labels, check_precision, check_review_summary, check_disjoint, check_privacy,
          check_readme]


def run_checks(ctx):
    out = {}
    for f in CHECKS:
        try:
            f(ctx, out)
        except Exception as e:   # a malformed input is a failure of that check, never a crash
            out[f.__name__[6:]] = {"pass": False, "compared": 0, "measured": {"failures": ["exception: %r" % (e,)]}}
    return out


# ============================================================================================ negative controls
T = CONFIG["nc_targets"]


def _g(ctx, name):
    return next(g for g in ctx.graphs() if g["graph"] == name)


def ctl_perturbed_value(ctx):
    v = part(_g(ctx, T["perturb"]), "mu2=1|raw", "graph")["value"]["0"]
    v[0] *= 1 + 1e-6


def ctl_flip_longitudinal(ctx):
    for c in CH:
        e = part(_g(ctx, T["flip"]), c, "longitudinal")
        e["value"] = {k: [-x[0], -x[1]] for k, x in e["value"].items()}


def ctl_swap_ghost_gluon_rho(ctx):
    a, b = _g(ctx, T["swap"][0]), _g(ctx, T["swap"][1])
    a["bubble"], b["bubble"] = b["bubble"], a["bubble"]


def ctl_tamper_manifest(ctx):
    ctx.files["results.json"] = ctx.files["results.json"] + b"\n"


def ctl_bad_chart_transport(ctx):
    for p in PARTS:
        e = part(_g(ctx, T["transport"]), "mu=mt|exp", p)
        e["value"]["0"] = [e["value"]["0"][0] * (1 + 1e-8), e["value"]["0"][1]]


def ctl_duplicate_stable_id(ctx):
    ctx.res["graphs"].append(copy.deepcopy(_g(ctx, T["dup"])))


def ctl_withheld_row(ctx):
    _g(ctx, T["withheld"])["decision"] = "withhold"


def ctl_inflate_u(ctx):
    g = _g(ctx, T["inflate"])
    e = part(g, "mu=mt|raw", "graph")
    e["u_abs"]["0"] = 1.5e-4 * e["M_cell"]
    e["U_abs"] = max(e["u_abs"].values())
    e["U_over_M"] = e["U_abs"] / e["M_cell"]
    g["max_U_over_M_by_chart"]["mu=mt|raw"] = max(part(g, "mu=mt|raw", p)["U_over_M"] for p in PARTS)
    g["max_U_over_M"] = g["producer"]["max_U_over_M"] = max(g["max_U_over_M_by_chart"].values())
    ctx.res["summary"]["max_U_prod_over_M"] = max(x["max_U_over_M"] for x in ctx.graphs())


def ctl_tampered_label(ctx):
    L = _g(ctx, T["label"])["labels"]
    L[-1] = L[-1] + " (edited)"


def ctl_tampered_review_label(ctx):
    g = _g(ctx, T["label"])
    g["review_labels_verbatim"][0] = g["review_labels_verbatim"][0] + " (edited)"
    g["labels"][0] = g["review_labels_verbatim"][0]


def ctl_structural_zero(ctx):
    g = _g(ctx, T["zero"])
    for c in CH:
        for p in ("longitudinal", "graph"):
            e = part(g, c, p)["value"]["-3"]
            e[0] += 1e-12 * part(g, c, "longitudinal")["M_cell"]


def ctl_exact_pole_value(ctx):
    for nm in T["x7c_group"]:
        g = _g(ctx, nm)
        for c in CH:
            for p in ("longitudinal", "graph"):
                e = part(g, c, p)["value"]["-3"]
                e[0] *= 1 + 1e-10
                e[1] *= 1 + 1e-10


def ctl_exact_pole_V(ctx):
    d = ctx.res["exact_longitudinal_pole"]["per_host"][T["x7c_host"]]
    n, m = d["V_long_eps^-2_GeV_exact"][1].split("/")
    d["V_long_eps^-2_GeV_exact"][1] = str(int(n) + int(n) // 10 ** 9) + "/" + m


def ctl_cell_mismatch(ctx):
    g = _g(ctx, T["cell"])
    g["cell"] = "gg-two_loop_born-0"
    g["key"] = g["stable_id"] + "|" + g["cell"]


def ctl_review_pull(ctx):
    ctx.res["summary"]["review_comparison"]["max_pull"] = 1.5


def ctl_review_reduction(ctx):
    ctx.res["summary"]["exact_reduction"]["mismatches"] = 1


def ctl_review_evidence(ctx):
    k = T["evidence_key"]
    ctx.res["summary"]["review_evidence"][k] = CONFIG["evidence_bounds"][k][1] * 10 + 1


def ctl_sibling_overlap(ctx):
    k = ctx.graphs()[0]["key"]
    if ctx.sibling is not None:
        ctx.sibling = set(ctx.sibling) | {k}
    else:
        ctx.others = dict(ctx.others)
        ctx.others["simulated-overlap"] = {k}


def ctl_private_word(ctx):
    ctx.extra["README.md+extra"] = ("see run " + CANARY + " for details").encode()


def ctl_private_root(ctx):
    ctx.extra["README.md+extra"] = ("files under /" + CANARY + "/x").encode()


def ctl_at_sign(ctx):
    ctx.extra["README.md+extra"] = ("contact x" + chr(64) + "example.org").encode()


def ctl_job_number(ctx):
    ctx.extra["README.md+extra"] = ("array task %d finished" % (4821 * 10000 + 3377)).encode()


def ctl_two_letter_label(ctx):
    ctx.extra["README.md+extra"] = ("ran under label " + "q" * 2 + " today").encode()


CTL = {f.__name__[4:]: f for f in [ctl_perturbed_value, ctl_flip_longitudinal, ctl_swap_ghost_gluon_rho, ctl_tamper_manifest,
       ctl_bad_chart_transport, ctl_duplicate_stable_id, ctl_withheld_row, ctl_inflate_u, ctl_tampered_label, ctl_tampered_review_label,
       ctl_structural_zero, ctl_exact_pole_value, ctl_exact_pole_V, ctl_cell_mismatch, ctl_review_pull, ctl_review_reduction,
       ctl_review_evidence, ctl_sibling_overlap, ctl_private_word, ctl_private_root, ctl_at_sign, ctl_job_number, ctl_two_letter_label]}
CONTROLS = [(c["name"], CTL[c["fn"]], set(c["must_fail"])) for c in CONFIG["controls"]]   # (name, mutation, checks that must fail, and only these)


def run_controls(base):
    out = []
    for name, f, must in CONTROLS:
        ctx = copy.deepcopy(base)
        f(ctx)
        r = run_checks(ctx)
        failed = sorted(k for k, v in r.items() if not v["pass"])
        out.append({"control": name, "must_fail": sorted(must), "failed_checks": failed, "ok": set(failed) == must and bool(must)})
    return out


def main():
    args = sys.argv[1:]
    if args[:1] == ["--scan"]:
        hits = {p: private(Path(p).read_bytes()) for p in args[1:]}
        for p, h in hits.items():
            print("%s: %s" % (p, h or "clean"))
        sys.exit(1 if any(hits.values()) else 0)
    base = Ctx()
    checks = run_checks(base)
    controls = run_controls(base)
    ok_c = all(v["pass"] for v in checks.values())
    ok_n = all(c["ok"] for c in controls)
    report = {"package": "benchmarks/" + HERE.name, "all_checks_pass": ok_c, "all_controls_fail_as_required": ok_n,
              "checks": checks, "negative_controls": controls, "verdict": "PASS" if ok_c and ok_n else "FAIL"}
    if "--json" in args:
        print(json.dumps(report, indent=1, sort_keys=True))
    else:
        for k, v in checks.items():
            print("%-17s %s  %s" % (k, "PASS" if v["pass"] else "FAIL", "; ".join(v["measured"].get("failures", [])[:3])))
        for c in controls:
            print("control %-62s %s  failed=%s" % (c["control"][:62], "ok" if c["ok"] else "NOT AS REQUIRED", ",".join(c["failed_checks"])))
        print("checks: %d/%d pass; negative controls: %d/%d fail as required" % (sum(v["pass"] for v in checks.values()), len(checks),
                                                                               sum(c["ok"] for c in controls), len(controls)))
        print("VERDICT:", report["verdict"])
    sys.exit(0 if report["verdict"] == "PASS" else 1)


if __name__ == "__main__":
    main()
