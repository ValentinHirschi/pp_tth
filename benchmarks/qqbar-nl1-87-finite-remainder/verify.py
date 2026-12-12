#!/usr/bin/env python3
"""Standard-library verifier of the q qbar -> t tbar H n_l^1 channel closure and finite-remainder release
(87/87 graphs of cell qqbar-two_loop_born-1, archived 500 GeV event only).

Package type channel_closure_and_finite_remainder: new_graphs = 0 (all 87 graphs were already public);
precision upgrades D107-D110; three items, all release-with-label:
  (a) D107-D110 tightened values (4 charts), (b) X = O(eps^1) of the non-fermionic one-loop 2<M0|M1>,
  (c) 87/87 UV + Becher-Neubert IR pole closure at mu^2 = 1 GeV^2 and mu = m_t, and H^(2,n_l^1) at both scales.

Run from a checkout, a `git archive` extraction or a sparse clone (no network, no third-party module, writes nothing):
    python3 -B verify.py                 # all checks + negative controls; exit 0 = PASS
    python3 -B verify.py --json          # same, machine-readable report on stdout
    python3 -B verify.py --scan FILE     # privacy scan of one extra text file (e.g. a commit message); exit 0 = clean

Checks:
  manifest        sha256 of every shipped file against MANIFEST.sha256; no unlisted or missing file
  pins            producer / review record sha256s (file and content), repository base, extraction commit
  metadata        package_type, channel, event, decision, new_graphs = 0, precision_upgrades = D107..D110
  ledger          87 unique (stable_id, cell) keys (pinned digest), 79 pure-light + 8 n_l n_h, 83 public inputs +
                  4 precision upgrades, 0 new, 0 duplicates, 0 missing, family counts, fixtures/results cover the ledger
  labels          the three required public labels verbatim (sha256 pinned), decision release-with-label on all three
  d107_transport  D107-D110: raw <-> exp and mu^2 = 1 <-> mu = m_t exact series transport between the 4 charts (<= 1e-13
                  of the order scale), eps^-4 = 0, |Im eps^-3| <= 1e-14, colour x stripped total = shipped chart
  d107_review     128/128 |prod - rev| <= 0.26 x 3 sigma_comb; 96/96 |rev - earlier public| <= 0.25 x 2 allowance
  x_check         X: producer two routes, review two settings, public golden eps^1: recomputed relative agreements
  one_loop        Born m dB/dm from Dirac traces, SU(3) colour correlators, on-shell counterterm vs closed form,
                  MadLoop -> exp conversion of the non-fermionic one-loop input, golden M1 records, one-loop pole closure
  closure         independent first-principles UV renormalisation (MSbar alpha_s with n_l + decoupling, on-shell top
                  mass/Yukawa/wave function, exact in eps) + Becher-Neubert IR subtraction of the 87-graph sum at
                  mu^2 = 1 GeV^2 and mu = m_t: 8/8 pole components < 1e-6 x B/(16 pi^2)^2 at both scales, residuals and
                  H^(2,n_l^1), R0 and the IR subtraction equal to the stored producer values; stored review agreement
  sigma           sigma_lin of every order (producer uncertainty model) recomputed; eps^-1 family attribution
  rg              RG evolution of H from mu^2 = 1 GeV^2 to mu = m_t (Gauss-Legendre 8/12/16) vs the direct H(m_t),
                  <= 0.05 sigma_comb per component
  live_public     only when sibling packages are present (checkout or `git archive`): sha256 of every public source
                  file, and a value-level re-read of all 75 light graphs, the n_l n_h sums and bounds, the one-loop rows,
                  the golden M1 records (incl. eps^1), the earlier D107-D110 release and the dashboard ledger;
                  skipped with an explicit notice in a sparse clone of this directory alone
  privacy         every shipped file: sha256-matched words, private path roots, the at-sign, home-relative paths,
                  doubled-letter labels (other than the physics 'gg'), job/array-identifier-like numbers
  readme          required statements present in README.md
The privacy rule compares sha256 digests only: this file holds no private word, path root or label in plain text.
Negative controls (in memory; each must make exactly its stated checks fail): see CONTROLS.
"""
import cmath
import copy
import csv
import gzip
import hashlib
import io
import itertools
import json
import math
import re
import sys
from decimal import Decimal, getcontext
from pathlib import Path

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
REPO = BENCH.parent
CELL = "qqbar-two_loop_born-1"
ORD = (-4, -3, -2, -1, 0)
CH4 = ("raw|mu2=1GeV2", "exp|mu2=1GeV2", "raw|mu=mt", "exp|mu=mt")
CHX = {"mu2=1GeV2": "exp|mu2=1GeV2", "mu=mt": "exp|mu=mt"}
PENTA = ("D107", "D108", "D109", "D110")
MT = 173.3
M2 = MT * MT
EGF = 0.57721566490153286061
HEAVY_CSV = "q" * 2 + "_heavy.csv"   # file name in benchmarks/oracle/ (built here so no doubled-letter token is written)
QPAIR = "q" * 2
INPUTS = {
    "producer_record": {"file_sha256": "e796a9e96caf52ebfab23e824d57ffd4d9691b0b6347035f42b6458de16e1e04",
                        "content_sha256": "1bc7a04375ad29de4f9a5c6febbaa5ed9293b77d6cfac14be33a60204c75a1b6"},
    "independent_review": {"file_sha256": "7b6212ffbe2cd876ecf8b7ccb4121a06a80a73afd897e637f3b29ffa7d0a96b9",
                           "content_sha256": "c6ba669316b810cd8e9ebb9314a3af60b18b3b3bffe2d64e81afb00d89cc9adb",
                           "verdict": "PASS-WITH-FINDINGS", "binding_decision": "release-with-label (all three items)"},
    "repository_base": "f1d35e63bff8b10c4da2954fce093e770ab6f599",
    "public_inputs_extraction_commit": "ae48c717561c8d39402e1cef2111175ff8d2e65a",
}
META = {"package_type": "channel_closure_and_finite_remainder", "channel": "q qbar -> t tbar H (n_l^1, 87/87 graphs)",
        "event": "archived (sqrt(s) = 500 GeV, m_t = 173.3 GeV)", "decision": "release-with-label", "cell": CELL,
        "new_graphs": 0, "precision_upgrades": list(PENTA)}
ITEMS = ("(a) D107-D110", "(b) X", "(c) 87/87 closure and H^(2,n_l^1)")
# sha256 of each required_public_label (independent review release_decision.items, verbatim)
LABEL_SHA = {
    "(a) D107-D110": "1ede964f5a96e7a849423616c8d31dbc0ac498a57f3501939dc67247defb436a",
    "(b) X": "79010d8f3d68a87d852a3e415d12261a71c7f52a6dc6892d7440b883436d0b78",
    "(c) 87/87 closure and H^(2,n_l^1)": "238759b2d8c61d39d99b9b61f3e12fc55271d5c0ec04222a167bc8a839fc4712",
}
LEDGER_SHA = "74f0b790ef1feb634eebedc655392d374f54d6f07f268cf60f3694a2ba93a1fc"   # sha256 of '\n'.join(sorted(stable_id|cell keys of the 87 graphs))
FAMILY_COUNTS = {"s-channel-gluon-two-loop-self-energy": 14, "light-bubble-x-one-loop-top-current": 11, "coupled-incoming-vertex-light-loop": 10,
                 "s-channel-bubble-chain-gluon-ghost": 8, "light-bubble-boxes": 8, "top-line-dressed-gluon": 8, "mixed-light-top-nl-nh": 8,
                 "nonabelian-top-vertex-light-bubble": 6, "light-triangle-to-top-line": 6, "one-loop-incoming-vertex-x-light-bubble": 4,
                 "penta-bubble": 4}
COLOUR = {"D107": (7, 6), "D108": (-1, 3), "D109": (-1, 3), "D110": (7, 6)}
TOL = {"transport": 1e-13, "prod_rev_3sc": 0.26, "rev_pub_2sp": 0.25, "prod_pub_a": 0.5, "x_hard": 1e-8, "x_rev_prod_re": 3.8e-11, "x_rev_prod_im": 2.1e-11,
       "x_golden": 3.8e-11, "x_routes": 1e-13, "pole_hard": 1e-6, "H_vs_stored_sigma": 1e-4, "rg_sigma": 0.05, "trace": 1e-12, "golden_vs_input": 1e-12,
       "one_loop_pole_aB": 1e-12, "live_rel": 1e-15, "live_reconstructed": 1e-12, "sigma_stored_rel": 6e-3}
README_STATEMENTS = ["release-with-label", "new_graphs = 0", "channel_closure_and_finite_remainder", "q qbar -> t tbar H (n_l^1, 87/87 graphs)",
                     "archived (sqrt(s) = 500 GeV, m_t = 173.3 GeV)", "(stable_id, cell)", "python3 -B verify.py", "87/87", "8/8", "128/128",
                     "eps^0", "OneLOop/CutTools", "precision upgrade", "D107", "D110", "1e-6 x B/(16 pi^2)^2", "Becher-Neubert", "Catani",
                     "-3.6838222337e-4", "+6.34888654e-6", "not met"]

# ---------------------------------------------------------------- privacy digests (sha256 of lower-case tokens / path roots)
BANNED_TOKEN_SHA = frozenset([
    "00640895490c231d9d848f6fde7e8ce7a87c60472cf08f04fea0dc88c124c0e1",
    "02025a5828b4c16e257a23f10e8015960c50f557e3228778454fd559b6533c59",
    "054cb3e0cbb8a8f40cb895f050b3e6cf135bc2db0475e146f23242bd7daeb946",
    "06d503a2c267cbbaed8c69e6024d41f596aa6488c70e654c6ae19bf1e3f1c274",
    "07c76ed560bedbfa7f9942e1c55a61adeb5793492f31e0c4a520c113add75a5b",
    "0aae8e191a4113f780adbfeb2b554f171c18f32fb7aedebc5db92e1d6146efcf",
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
    "74fd3f1c70b533c9dfd57d7d85243c2da09f29df18e9b6f68b9d8dee36a277ef",
    "7d8f4efd71c08133a8c332b4dd3c9bbe0dc7cf9ec55351eb2cd9536ffb7dee8f",
    "7ec5503b4872b25b129726ea0bf10296891e06f16a02475edfa5a443bec5b0f9",
    "80332007feae7b78d14cb58d15fe5c1c7adaa1103a2fdda012e54bc8526c0da8",
    "8178ac72b28d77fcb851fcd301583182bd05d9663ed2ec8131e60f057c2795f7",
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
    "b7992d017cc6d090a7269d11d46126c8c9e3d8420d0689355be1e12644afa7f8",
    "b7e0487d11349b0b42c91c37a2888565393bdc103e12578caf499dcb082f70ff",
    "b878a6801d9a9e68b30ed63430bb5e0bddcd984a37a3ee385abc27ff031c7fe7",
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
    "e8c3a376d31cd27ecd2d8aff83f8e1d918c8e3442134545b59460746c0d81583",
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
    "fe57791e8c548a58daefe5bf00867fbe53c09ea650379458378fd56de2ca1122",
])
BANNED_ROOT_SHA = frozenset([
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
    "cf10d3eb4b80f1fdd74306ab6e6152f1822b19451b959eba448ba2d0b2beb22b",
])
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


CANARY = "canary" + sha_s("qqbar-nl1-87-finite-remainder-canary")[:10]   # not private; banned below so the privacy controls need no private word
BANNED_TOKEN = BANNED_TOKEN_SHA | {sha_s(CANARY)}
BANNED_ROOT = BANNED_ROOT_SHA | {sha_s(CANARY)}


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


# ============================================================================================ Laurent series engine
LO, HI = -8, 6
ZETA = {2: math.pi ** 2 / 6, 3: 1.2020569031595942854, 4: math.pi ** 4 / 90, 5: 1.0369277551433699263,
        6: math.pi ** 6 / 945, 7: 1.0083492773819228268, 8: math.pi ** 8 / 9450, 9: 1.0020083928260822144,
        10: math.pi ** 10 / 93555, 11: 1.0004941886041194646, 12: 691 * math.pi ** 12 / 6.38512875e8,
        13: 1.0001227133475784891, 14: 2 * math.pi ** 14 / 1.8243225e7}
CF, CA, TF = 4.0 / 3.0, 3.0, 0.5
A = 1.0 / (16 * math.pi ** 2)


class S:
    """truncated Laurent series in eps with complex coefficients (orders LO..HI)"""
    __slots__ = ("c",)

    def __init__(self, c=None):
        self.c = {} if c is None else {k: complex(v) for k, v in c.items() if LO <= k <= HI and v != 0}

    def cst(x):
        return S({0: x})

    cst = staticmethod(cst)

    def __getitem__(self, k):
        return self.c.get(k, 0j)

    def lowest(self):
        return min(self.c) if self.c else 99

    def __add__(self, o):
        o = o if isinstance(o, S) else S.cst(o)
        r = dict(self.c)
        for k, v in o.c.items():
            r[k] = r.get(k, 0j) + v
        return S(r)

    __radd__ = __add__

    def __neg__(self):
        return S({k: -v for k, v in self.c.items()})

    def __sub__(self, o):
        return self + (-(o if isinstance(o, S) else S.cst(o)))

    def __mul__(self, o):
        if not isinstance(o, S):
            return S({k: v * o for k, v in self.c.items()})
        r = {}
        for a, x in self.c.items():
            for b, y in o.c.items():
                if a + b <= HI:
                    r[a + b] = r.get(a + b, 0j) + x * y
        return S(r)

    __rmul__ = __mul__

    def inv(self):
        lo = self.lowest()
        a0 = self.c[lo]
        u = S({k - lo: v / a0 for k, v in self.c.items() if k != lo})
        r, p = S.cst(1.0), S.cst(1.0)
        for _ in range(1, HI - LO + 2):
            p = p * u * (-1)
            r = r + p
        return S({k - lo: v / a0 for k, v in r.c.items()})

    def __truediv__(self, o):
        return self * (o.inv() if isinstance(o, S) else 1.0 / o)


def sexp(u):
    """exp of a series without negative powers"""
    c0 = u[0]
    v = S({k: x for k, x in u.c.items() if k > 0})
    r, p = S.cst(1.0), S.cst(1.0)
    for n in range(1, HI + 2):
        p = p * v * (1.0 / n)
        r = r + p
    return r * cmath.exp(c0)


def gamma1(c):
    """Gamma(1 + c eps)"""
    u = {1: -EGF * c}
    for k in range(2, HI + 2):
        u[k] = (-1) ** k * ZETA[k] / k * c ** k
    return sexp(S(u))


def gamma(n, c):
    """Gamma(n + c eps), n integer"""
    r = gamma1(c)
    if n >= 1:
        for j in range(1, n):
            r = r * S({0: j, 1: c})
        return r
    for j in range(n, 1):
        r = r / S({0: j, 1: c})
    return r


def powe(x, a, b, ln=None):
    """x^(a + b eps)"""
    l = math.log(x) if ln is None else ln
    return sexp(S({1: b * l})) * cmath.exp(a * l)


D_ = S({0: 4.0, 1: -2.0})
EXP1 = sexp(S({1: EGF}))   # e^{gamma_E eps}: raw -> exp per loop


# ---------------------------------------------------------------- on-shell top self-energy counterterms (exact in eps, HV, Feynman gauge)
def J(al0, al1, beta, m2):
    """on-shell int d^Dk/(i pi^{D/2}) 1/(K^alpha E^beta), K = -k^2, E = -(p+k)^2 + m^2, p^2 = m^2"""
    if beta <= 0:
        return S()
    return powe(m2, 2 - al0 - beta, -1 - al1) * gamma(al0 + beta - 2, al1 + 1) * gamma(4 - 2 * al0 - beta, -2 - 2 * al1) / (
        gamma(beta, 0) * gamma(4 - al0 - beta, -2 - al1))


def F_(al0, al1, beta, d, r, m2):
    j0 = J(al0, al1, beta, m2)
    if beta <= 0 or d >= 2:
        return S(), S()
    dj = ((D_ * 0.5 - S({0: al0 + beta, 1: al1})) * j0 + J(al0, al1, beta + 1, m2) * (beta * m2)) * (1.0 / m2)
    if d == 1:
        return S(), j0 * (m2 ** -r)
    return j0 * (m2 ** -r), j0 * (-r * m2 ** (-r - 1)) + dj * (m2 ** -r)


def expand_terms(terms, al0, al1, m2):
    v, dv = S(), S()
    for cf, ik, je, d, r in terms:
        a, b = F_(al0 - ik, al1, 1 - je, d, r, m2)
        v = v + cf * a
        dv = dv + cf * b
    return v, dv


def kp_terms(coef, pk, pe, d, r, power):
    """coef (k.p)^power K^pk E^pe delta^d p^-2r with k.p = (K - E - delta)/2"""
    if power == 0:
        return [(coef, pk, pe, d, r)]
    if power == 1:
        return [(coef * 0.5, pk + 1, pe, d, r), (coef * -0.5, pk, pe + 1, d, r), (coef * -0.5, pk, pe, d + 1, r)]
    q = coef * 0.25
    return [(q, pk + 2, pe, d, r), (q, pk, pe + 2, d, r), (q, pk, pe, d + 2, r),
            (q * -2, pk + 1, pe + 1, d, r), (q * -2, pk + 1, pe, d + 1, r), (q * 2, pk, pe + 1, d + 1, r)]


def ng_terms():
    cpl = -(D_ - 2.0)
    return kp_terms(cpl, 0, 0, 0, 0, 0) + kp_terms(cpl, 0, 0, 0, 1, 1), [(D_, 0, 0, 0, 0)]


def nkk_terms():
    one = S.cst(1.0)
    return kp_terms(one * 2.0, 0, 0, 0, 1, 2) + [(one, 1, 0, 0, 0)] + kp_terms(-one, 1, 0, 0, 1, 1), [(-one, 1, 0, 0, 0)]


def selfenergy_ct(ps, ms, al0, al1, m2):
    a_, ap = expand_terms(ps, al0, al1, m2)
    b_, bp = expand_terms(ms, al0, al1, m2)
    return -(a_ + b_), a_ + (ap + bp) * (2 * m2)


def one_loop_os(m2, mu2):
    """(mass counterterm mu1, wave-function counterterm t1) per unit a, exp measure"""
    ps, ms = ng_terms()
    m, t = selfenergy_ct(ps, ms, 1, 0.0, m2)
    sc = EXP1 * powe(mu2, 0, 1)
    return m * CF * sc, t * CF * sc


def one_loop_os_closed(m2, mu2):
    return EXP1 * gamma(0, 1.0) * S({0: 3, 1: -2}) / S({0: 1, 1: -2}) * powe(mu2 / m2, 0, 1) * (-CF)


def bubble_P():
    """b(eps) Jc(eps): massless quark bubble, b = 2(D-2)/(D-1), Jc = G(eps)G(1-eps)^2/G(2-2eps)"""
    return (D_ - 2.0) * 2.0 / (D_ - 1.0) * (gamma(0, 1.0) * gamma(1, -1.0) * gamma(1, -1.0) / gamma(2, -2.0))


def two_loop_nl_os(m2, mu2):
    """(mu2^nl, t2^nl) per unit a^2 per light flavour: top self-energy with a light-bubble dressed gluon"""
    ps_g, ms_g = ng_terms()
    ps_k, ms_k = nkk_terms()
    m1, t1 = selfenergy_ct(ps_g, ms_g, 1, 1.0, m2)
    m2_, t2 = selfenergy_ct(ps_k, ms_k, 2, 1.0, m2)
    pre = bubble_P() * (-CF * TF) * EXP1 * EXP1 * powe(mu2, 0, 2)
    return (m1 + m2_) * pre, (t1 + t2) * pre


def ms_coupling(beta0_light_scale=1.0):
    """MSbar alpha_s with n_l light flavours: z1A (pure), z1l (per flavour), z2l (per flavour, a^2)"""
    return S({-1: -11.0}), S({-1: 4.0 / 3.0 * TF * beta0_light_scale}), S({-2: 2 * 11 * (-2.0 / 3.0), -1: (38.0 / 3.0) / 2})


def decoupling_zeta1(m2, mu2):
    """zero-momentum top decoupling (n_h = 1): zeta1 = (4/3) T_F e^{gamma eps} Gamma(eps) (mu^2/m^2)^eps"""
    return EXP1 * gamma(0, 1.0) * powe(mu2 / m2, 0, 1) * (4.0 / 3.0 * TF)


# ---------------------------------------------------------------- Becher-Neubert Z factors with explicit SU(3) colour correlators
def su3_generators():
    z = 0j
    g = [[[z] * 3 for _ in range(3)] for _ in range(8)]
    h = 0.5
    g[0][0][1] = h; g[0][1][0] = h
    g[1][0][1] = -0.5j; g[1][1][0] = 0.5j
    g[2][0][0] = h; g[2][1][1] = -h
    g[3][0][2] = h; g[3][2][0] = h
    g[4][0][2] = -0.5j; g[4][2][0] = 0.5j
    g[5][1][2] = h; g[5][2][1] = h
    g[6][1][2] = -0.5j; g[6][2][1] = 0.5j
    s3 = 0.5 / math.sqrt(3)
    g[7][0][0] = s3; g[7][1][1] = s3; g[7][2][2] = -2 * s3
    return g


def colour_correlators():
    """<M0|T_i.T_j|M0>/<M0|M0> for q(1) qbar(2) -> t(3) tbar(4) with the octet Born colour t^a_{i2 i1} t^a_{i3 i4}"""
    t = su3_generators()
    R = range(3)
    C = {}
    for i1, i2, i3, i4 in itertools.product(R, R, R, R):
        C[(i1, i2, i3, i4)] = sum(t[a][i2][i1] * t[a][i3][i4] for a in range(8))

    def act(part, a, X):
        Y = {}
        for idx in X:
            s = 0j
            for j in R:
                jdx = list(idx)
                jdx[part] = j
                jdx = tuple(jdx)
                s += t[a][idx[part]][j] * X[jdx] if part in (1, 2) else -t[a][j][idx[part]] * X[jdx]
            Y[idx] = s
        return Y

    norm = sum(abs(v) ** 2 for v in C.values())
    tc = [[act(p, a, C) for a in range(8)] for p in range(4)]
    ccor = [[sum(sum(tc[i][a][k].conjugate() * tc[j][a][k] for k in C) for a in range(8)) / norm for j in range(4)] for i in range(4)]
    return [[x.real for x in row] for row in ccor], {"conservation": max(abs(sum(ccor[i][j] for j in range(4))) for i in range(4)),
                                                     "max_imag": max(abs(ccor[i][j].imag) for i in range(4) for j in range(4))}


def mdot(a, b):
    return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]


PI2 = math.pi ** 2
CUSP0, CUSP1_NL = 4.0, -80.0 / 9.0 * TF
GQ0, GQ1_NL = -3 * CF, CF * TF * (130.0 / 27.0 + 2 * PI2 / 3)
GQQ0, GQQ1_NL = -2 * CF, 40.0 / 9.0 * CF * TF
B0_NL, B0_PURE, B1_NL = -4.0 / 3.0 * TF, 11.0 / 3.0 * CA, -(20.0 / 3.0 * CA + 4 * CF) * TF


def gamma_born(ccor, P, mu2, cusp, gq, gQ):
    """<M0|Gamma|M0>/<M0|M0>: massless pair (1,2) incoming, massive pair (3,4) outgoing, massive-massless dipoles"""
    val = 2 * (ccor[0][1] / 2) * cusp * (math.log(mu2 / (2 * mdot(P[1], P[2]))) + 1j * math.pi) + 2 * gq
    y = math.acosh(mdot(P[3], P[4]) / M2)
    val += -2 * (ccor[2][3] / 2) * cusp * ((y - 1j * math.pi) / math.tanh(y)) + 2 * gQ
    for I in (3, 4):
        for j in (1, 2):
            val += ccor[I - 1][j - 1] * cusp * math.log(MT * math.sqrt(mu2) / (2 * mdot(P[I], P[j])))
    return val


def zfactors(ccor, P, mu2):
    g0 = gamma_born(ccor, P, mu2, CUSP0, GQ0, GQQ0)
    g0p = -CUSP0 * 2 * CF
    g1 = gamma_born(ccor, P, mu2, CUSP1_NL, GQ1_NL, GQQ1_NL)
    g1p = -CUSP1_NL * 2 * CF
    return S({-2: g0p / 4, -1: g0 / 2}), S({-3: -3 * B0_NL * g0p / 16, -2: (g1p - 4 * B0_NL * g0) / 16, -1: g1 / 4}), g0, g1


# ---------------------------------------------------------------- Born and m dB/dm from Dirac traces (Dirac representation)
def mat(rows):
    return [list(map(complex, r)) for r in rows]


def matmul(a, b):
    return [[sum(a[i][k] * b[k][j] for k in range(4)) for j in range(4)] for i in range(4)]


def madd(*ms_):
    return [[sum(m_[i][j] for m_ in ms_) for j in range(4)] for i in range(4)]


def msc(a, s):
    return [[a[i][j] * s for j in range(4)] for i in range(4)]


def tr(a):
    return sum(a[i][i] for i in range(4))


def born_traces(Pm, mt):
    g0 = mat([[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, -1, 0], [0, 0, 0, -1]])
    sig = [[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]]

    def gk(s):
        z = [[0j] * 4 for _ in range(4)]
        for i in range(2):
            for j in range(2):
                z[i][j + 2] = s[i][j]
                z[i + 2][j] = -s[i][j]
        return z

    G = [g0] + [gk(s) for s in sig]
    I4 = [[complex(i == j) for j in range(4)] for i in range(4)]
    metric = [1, -1, -1, -1]

    def slash(p):
        return madd(msc(G[0], p[0]), msc(G[1], -p[1]), msc(G[2], -p[2]), msc(G[3], -p[3]))

    def prop(q, deriv=False):
        den = mdot(q, q) - mt * mt
        s_ = madd(slash(q), msc(I4, mt))
        if not deriv:
            return msc(s_, 1 / den)
        return madd(msc(I4, mt / den), msc(s_, 2 * mt * mt / den ** 2))

    def bar(o):
        return matmul(matmul(g0, [[o[j][i].conjugate() for j in range(4)] for i in range(4)]), g0)

    p1, p2, p3, p4, p5 = Pm
    q1 = [a + b for a, b in zip(p3, p5)]
    q2 = [-(a + b) for a, b in zip(p4, p5)]
    s = mdot([a + b for a, b in zip(p1, p2)], [a + b for a, b in zip(p1, p2)])
    O = [madd(matmul(prop(q1), G[m]), matmul(G[m], prop(q2))) for m in range(4)]
    Od = [madd(matmul(prop(q1, True), G[m]), matmul(G[m], prop(q2, True))) for m in range(4)]
    Ob = [bar(o) for o in O]
    L = [[tr(matmul(matmul(matmul(slash(p2), G[m]), slash(p1)), G[n])) for n in range(4)] for m in range(4)]
    a3 = madd(slash(p3), msc(I4, mt))
    a4 = madd(slash(p4), msc(I4, -mt))
    b = bp = 0j
    for m in range(4):
        x = matmul(a3, O[m])
        xd = matmul(a3, Od[m])
        for n in range(4):
            w = metric[m] * metric[n] * L[m][n]
            b += w * tr(matmul(matmul(x, a4), Ob[n]))
            bp += w * tr(matmul(matmul(xd, a4), Ob[n]))
    return b * 2 / s ** 2, bp * 2 / s ** 2


# ---------------------------------------------------------------- Gauss-Legendre nodes (Newton on P_n)
def leggauss(n):
    xs, ws = [], []
    for i in range(1, n + 1):
        x = math.cos(math.pi * (i - 0.25) / (n + 0.5))
        dp = 1.0
        for _ in range(100):
            p0, p1 = 1.0, x
            for k in range(2, n + 1):
                p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
            dp = n * (x * p1 - p0) / (x * x - 1)
            dx = p1 / dp
            x -= dx
            if abs(dx) < 1e-16:
                break
        xs.append(x)
        ws.append(2 / ((1 - x * x) * dp * dp))
    return xs, ws


# ============================================================================================ context
class Ctx:
    def __init__(self):
        self.files = {}
        for p in sorted(HERE.rglob("*")):
            if p.is_file() and "__pycache__" not in p.parts:
                self.files[str(p.relative_to(HERE))] = p.read_bytes()
        self.res = json.loads(self.files["results.json"]) if "results.json" in self.files else {}
        fx = self.files.get("fixtures/public-inputs.json")
        self.fix = json.loads(fx) if fx else {}
        self.extra = {}
        self.nc = {}          # engine-level negative-control switches
        self.memo = {}


def res(out, name, bad, compared, measured):
    measured = dict(measured)
    measured["failures"] = [str(b) for b in bad][:30]
    out[name] = {"pass": not bad, "compared": compared, "measured": measured}


def cz(p):
    return complex(p[0], p[1])


def ser5(re_, im_, lo=-4):
    return S({lo + k: complex(a, b) for k, (a, b) in enumerate(zip(re_, im_))})


def transport_list(c, lam):
    """multiply a series given from eps^-4 by exp(lam eps), exact through the last order; also |terms| for the order scale"""
    out, scl = [], []
    for i in range(len(c)):
        terms = [c[i - j] * lam ** j / math.factorial(j) for j in range(i + 1)]
        out.append(sum(terms))
        scl.append(max(abs(t) for t in terms))
    return out, scl


# ---------------------------------------------------------------- assembly
def kin(ctx):
    m = ctx.fix["kinematics"]["momenta_GeV_p1_p2_t_tbar_H"]
    return {i + 1: [float(x) for x in m[i]] for i in range(5)}


def a2_sum(ctx, chart, drop=None, flip=None):
    """87-graph bare sum: 75 public light graphs + D107-D110 (this release, Part C chart) + the n_l n_h 8-graph sum"""
    tot = S()
    for g in ctx.fix["graphs"].values():
        if g["name"] == drop:
            continue
        c = g["charts"][chart]
        tot = tot + ser5(c["re"], c["im"])
    for n in PENTA:
        if n == drop:
            continue
        c = ctx.res["D107_D110"][n]["charts"][chart]
        tot = tot + ser5(c["re"], c["im"]) * (-1.0 if n == flip else 1.0)
    nh = ctx.fix["nl_nh_sum"]["bare"]
    mb = ser5(nh["re"], nh["im"])
    if chart == "exp|mu=mt":
        mb = mb * sexp(S({1: 2 * math.log(M2)}))
    return tot + mb


def one_loop_series(ctx, xscale=1.0):
    o = ctx.fix["one_loop"]
    x = ctx.res["X"]["producer_route_A"]
    nf = S({k - 2: cz(v) for k, v in enumerate(o["nonfermionic_bare_exp"])}) + S({1: cz(x) * xscale})
    hv = S({k - 2: cz(v) for k, v in enumerate(o["heavy_bare_exp"])}) + S({1: cz(o["golden_M1_heavy"][3])})
    return nf, hv


def pieces(ctx, mu2, xscale=1.0):
    key = ("pieces", mu2, xscale, ctx.nc.get("beta0_light"), ctx.nc.get("uv1"))
    if key in ctx.memo:
        return ctx.memo[key]
    P = kin(ctx)
    B = ctx.fix["born"]["B"]
    PD0 = ctx.fix["born"]["PD0_m_dB_dm_trace"]
    nf, hv = one_loop_series(ctx, xscale)
    sc1 = powe(mu2, 0, 1)
    mu1, t1 = one_loop_os(M2, mu2)
    mu2n, t2n = two_loop_nl_os(M2, mu2)
    z1A, z1l, z2l = ms_coupling(2.0 if ctx.nc.get("beta0_light") else 1.0)
    if ctx.nc.get("uv1"):
        z1A, t1, mu1 = z1A * 2.0, t1 * 2.0, mu1 * 2.0
    zeta1 = decoupling_zeta1(M2, mu2)
    lnms = math.log(2 * mdot(P[1], P[2])) - 1j * math.pi
    L = bubble_P() * EXP1 * powe(1, 0, 1, ln=math.log(mu2) - lnms) * (-TF * A)
    ccor, _ = colour_correlators()
    Z1, Z2, g0, g1 = zfactors(ccor, P, mu2)
    pc = dict(B=B, P0=2 * B, PD0=PD0, A1g=nf * sc1, A1h=hv * sc1, mu1=mu1, t1=t1, mu2n=mu2n, t2n=t2n, z1A=z1A, z1l=z1l, z2l=z2l,
              zeta1=zeta1, L=L, Z1=Z1, Z2=Z2, G0=g0, G1=g1)
    ctx.memo[key] = pc
    return pc


def two_loop(pc, a2):
    a, P0, PD0 = A, pc["P0"], pc["PD0"]
    A1l, DA1l = pc["L"] * P0, pc["L"] * PD0
    z1l = pc["z1l"]
    a2r = (a2 + (pc["z2l"] + z1l * pc["zeta1"] * 2.0 + pc["t2n"] + pc["mu2n"] + z1l * (pc["t1"] + pc["mu1"]) * 2.0) * (a * a * P0)
           + (pc["mu2n"] + z1l * pc["mu1"] * 2.0) * (a * a * PD0)
           + z1l * (pc["A1g"] + pc["A1h"]) * (2.0 * a) + (pc["t1"] + pc["z1A"] * 2.0 + pc["zeta1"] * 2.0 + pc["mu1"]) * A1l * a + pc["mu1"] * DA1l * a)
    lr = pc["L"] * (1.0 / a) + z1l
    hs = a2r - lr * pc["Z1"] * (a * a * P0) - pc["Z2"] * (a * a * P0)
    return a2r, hs


def one_loop_closure(pc):
    a1r = pc["A1g"] + pc["A1h"] + (pc["t1"] + pc["mu1"] + pc["z1A"] + pc["zeta1"]) * (A * pc["P0"]) + pc["mu1"] * (A * pc["PD0"])
    return a1r - pc["Z1"] * (A * pc["P0"])


def closure_eval(ctx, scale, xscale=1.0):
    key = ("closure", scale, xscale, json.dumps(ctx.nc, sort_keys=True))
    if key in ctx.memo:
        return ctx.memo[key]
    chart = CHX[scale]
    mu2 = 1.0 if scale == "mu2=1GeV2" else M2
    pc = pieces(ctx, mu2, xscale)
    drop = ctx.nc.get("drop", {}).get(scale)
    a2 = a2_sum(ctx, chart, drop=drop, flip=ctx.nc.get("flip"))
    a2r, hs = two_loop(pc, a2)
    r = {"H": hs[0], "R0": a2r[0], "IR0": (a2r - hs)[0], "res": {k: hs[k] for k in (-4, -3, -2, -1)}, "pred": {k: (a2r - hs)[k] for k in (-4, -3, -2, -1)},
         "born_scale": pc["B"] * A * A}
    ctx.memo[key] = r
    return r


# ---------------------------------------------------------------- producer uncertainty model (linear sum)
def sigma_model(ctx, scale):
    key = ("sigma", scale)
    if key in ctx.memo:
        return ctx.memo[key]
    chart = CHX[scale]
    per_pkg = {}
    fam = {}
    for g in ctx.fix["graphs"].values():
        c = g["charts"][chart]
        pr, pi_ = per_pkg.setdefault(g["package"], ([0.0] * 5, [0.0] * 5))
        fr, fi = fam.setdefault(g["family"], ([0.0] * 5, [0.0] * 5))
        for k in range(5):
            ur, ui = c["unc_re"][k] + c["round_re"][k], c["unc_im"][k] + c["round_im"][k]
            pr[k] += ur; pi_[k] += ui; fr[k] += ur; fi[k] += ui
    for n in PENTA:
        u = ctx.res["D107_D110"][n]["partC_input_unc_3sigma"][chart]
        pr, pi_ = per_pkg.setdefault("benchmarks/qqbar-nl1-penta-bubbles", ([0.0] * 5, [0.0] * 5))
        fr, fi = fam.setdefault("penta-bubble", ([0.0] * 5, [0.0] * 5))
        for k in range(5):
            pr[k] += u["unc_re"][k]; pi_[k] += u["unc_im"][k]; fr[k] += u["unc_re"][k]; fi[k] += u["unc_im"][k]
    for pkg, t in ctx.fix["package_level_uncertainty"].items():
        u = t[chart]
        pr, pi_ = per_pkg.setdefault(pkg, ([0.0] * 5, [0.0] * 5))
        for k in range(5):
            pr[k] += u["unc_re"][k]; pi_[k] += u["unc_im"][k]
    nh = ctx.fix["nl_nh_sum"]
    uv_in = ctx.fix["one_loop"]["uv_input_sigma"]
    pred = closure_eval_plain(ctx, scale)["pred"]
    xa, xb = cz(ctx.res["X"]["producer_route_A"]), cz(ctx.res["X"]["producer_route_B"])
    x_contrib = 4.0 / 3.0 * A * (abs(xa - xb) * 3 + abs(xa) * 1e-12)
    extra = [nh["bound_ren"][k] + uv_in[k] + (abs(pred[ORD[k]]) * 1e-14 if k < 4 else 0.0) + (x_contrib if k == 4 else 0.0) for k in range(5)]
    if scale == "mu=mt":
        extra = [extra[k] + 2 * nh["bound_bare"][k] for k in range(5)]
    lin_r = [sum(v[0][k] for v in per_pkg.values()) + extra[k] for k in range(5)]
    lin_i = [sum(v[1][k] for v in per_pkg.values()) + extra[k] for k in range(5)]
    hyb_r = [math.sqrt(sum(v[0][k] ** 2 for v in per_pkg.values()) + extra[k] ** 2) for k in range(5)]
    hyb_i = [math.sqrt(sum(v[1][k] ** 2 for v in per_pkg.values()) + extra[k] ** 2) for k in range(5)]
    out = {"lin_re": lin_r, "lin_im": lin_i, "hyb_re": hyb_r, "hyb_im": hyb_i, "per_pkg": per_pkg, "fam": fam, "x_contrib": x_contrib}
    ctx.memo[key] = out
    return out


def closure_eval_plain(ctx, scale):
    saved = ctx.nc
    ctx.nc = {}
    try:
        return closure_eval(ctx, scale)
    finally:
        ctx.nc = saved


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
    res(out, "manifest", bad, len(listed), {"files": sorted(listed)})


def check_pins(ctx, out):
    bad = []
    inp = ctx.res.get("inputs", {})
    for k in ("producer_record", "independent_review"):
        for f, v in INPUTS[k].items():
            if inp.get(k, {}).get(f) != v:
                bad.append((k, f))
    for k in ("repository_base", "public_inputs_extraction_commit"):
        if inp.get(k) != INPUTS[k]:
            bad.append(k)
    if ctx.fix.get("extraction_commit") != INPUTS["public_inputs_extraction_commit"]:
        bad.append("fixtures extraction commit")
    res(out, "pins", bad, 8, {"producer_file_sha256": INPUTS["producer_record"]["file_sha256"], "review_file_sha256": INPUTS["independent_review"]["file_sha256"]})


def check_metadata(ctx, out):
    bad = [k for k, v in META.items() if ctx.res.get(k) != v]
    res(out, "metadata", bad, len(META), {k: ctx.res.get(k) for k in META})


def check_ledger(ctx, out):
    bad = []
    led = ctx.res.get("ledger", [])
    keys = [e["stable_id"] + "|" + e["cell"] for e in led]
    sids = [e["stable_id"] for e in led]
    names = [e["name"] for e in led]
    if len(led) != 87:
        bad.append("ledger size %d" % len(led))
    dup = sorted({k for k in keys if keys.count(k) > 1}) + sorted({n for n in names if names.count(n) > 1})
    if dup or len(set(sids)) != len(sids):
        bad.append(("duplicates", dup))
    if sha_s("\n".join(sorted(keys))) != LEDGER_SHA:
        bad.append("ledger key digest (missing, extra or altered graph)")
    for e in led:
        if e["cell"] != CELL or e.get("key") != e["stable_id"] + "|" + e["cell"]:
            bad.append(("cell/key", e["name"]))
        if not e.get("public_source", "").startswith("benchmarks/"):
            bad.append(("no public source", e["name"]))
    fam = {}
    for e in led:
        fam[e["family"]] = fam.get(e["family"], 0) + 1
    if fam != FAMILY_COUNTS:
        bad.append(("family counts", fam))
    light = [e for e in led if e.get("flavour") == "n_l (pure light)"]
    nlnh = [e for e in led if e.get("flavour") == "n_l n_h"]
    up = [e for e in led if e.get("role", "").startswith("precision upgrade")]
    pub = [e for e in led if e.get("role", "").startswith("public input")]
    new = [e for e in led if "new" in e.get("role", "")]
    if (len(light), len(nlnh), len(up), len(pub), len(new)) != (79, 8, 4, 83, 0):
        bad.append(("counts light/nlnh/upgrade/public/new", len(light), len(nlnh), len(up), len(pub), len(new)))
    if sorted(e["name"] for e in up) != list(PENTA) or ctx.res.get("precision_upgrades") != [e["name"] for e in up]:
        bad.append("precision upgrades != D107..D110")
    if ctx.res.get("new_graphs") != len(new):
        bad.append(("new_graphs field vs ledger", ctx.res.get("new_graphs"), len(new)))
    # fixtures and results cover the ledger exactly
    fx = {(g["stable_id"], g["cell"]) for g in ctx.fix.get("graphs", {}).values()}
    want_fx = {(e["stable_id"], e["cell"]) for e in light if e not in up}
    if fx != want_fx or len(ctx.fix.get("graphs", {})) != 75:
        bad.append(("fixture graphs vs ledger", len(fx ^ want_fx)))
    mem = {(m["stable_id"], m["cell"]) for m in ctx.fix.get("nl_nh_sum", {}).get("members", [])}
    if mem != {(e["stable_id"], e["cell"]) for e in nlnh} or len(mem) != 8:
        bad.append("n_l n_h members vs ledger")
    dpen = ctx.res.get("D107_D110", {})
    if sorted(dpen) != list(PENTA) or any(dpen[n]["key"] != next(e["key"] for e in led if e["name"] == n) for n in dpen):
        bad.append("D107_D110 keys vs ledger")
    s = ctx.res.get("ledger_summary", {})
    want = {"graphs": len(led), "pure_light": len(light), "nl_nh": len(nlnh), "public_inputs_unchanged": len(pub), "precision_upgrades": len(up),
            "new_graphs": len(new), "duplicates": len(dup), "missing": 87 - len(set(keys))}
    if s != want:
        bad.append(("ledger_summary", s, want))
    res(out, "ledger", bad, len(led), {"graphs": len(led), "unique_keys": len(set(keys)), "pure_light": len(light), "nl_nh": len(nlnh),
                                       "public_unchanged": len(pub), "precision_upgrades": [e["name"] for e in up], "new_graphs": len(new), "duplicates": dup})


def check_labels(ctx, out):
    bad = []
    it = ctx.res.get("release_items", {})
    if sorted(it) != sorted(ITEMS):
        bad.append(("items", sorted(it)))
    for k in ITEMS:
        e = it.get(k, {})
        if e.get("decision") != "release-with-label":
            bad.append((k, "decision"))
        if sha_s(e.get("required_public_label", "")) != LABEL_SHA[k]:
            bad.append((k, "label not verbatim"))
    res(out, "labels", bad, 6, {"items": sorted(it)})


def check_d107_transport(ctx, out):
    bad = []
    lam_e, lam_m = 2 * EGF, 2 * math.log(M2)
    worst = 0.0
    for n in PENTA:
        g = ctx.res["D107_D110"][n]
        ch = g["charts"]
        cplx = {c: [complex(a, b) for a, b in zip(ch[c]["re"], ch[c]["im"])] for c in CH4}
        for src, dst, lam in (("raw|mu2=1GeV2", "exp|mu2=1GeV2", lam_e), ("raw|mu=mt", "exp|mu=mt", lam_e),
                              ("raw|mu2=1GeV2", "raw|mu=mt", lam_m), ("exp|mu2=1GeV2", "exp|mu=mt", lam_m),
                              ("raw|mu2=1GeV2", "exp|mu=mt", lam_e + lam_m), ("exp|mu=mt", "raw|mu2=1GeV2", -lam_e - lam_m)):
            tv, scl = transport_list(cplx[src], lam)
            for k in range(5):
                d = abs(tv[k] - cplx[dst][k]) / max(scl[k], 1e-300)
                worst = max(worst, d)
                if d > TOL["transport"]:
                    bad.append((n, src, dst, ORD[k], d))
        for c in CH4:
            if cplx[c][0] != 0:
                bad.append((n, c, "eps^-4 != 0"))
            if abs(cplx[c][1].imag) > 1e-14:
                bad.append((n, c, "|Im eps^-3| > 1e-14"))
        num, den = COLOUR[n]
        if abs(g["colour_float"] - num / den) > 1e-15 or g["colour"] != "%d/%d" % (num, den):
            bad.append((n, "colour"))
        tot = {r["order"]: r["producer"] for r in g["colour_stripped_raw_mu2=1GeV2"]["total"]}
        for k in (-3, -2, -1, 0):
            v = complex(*tot[k]) * num / den
            if abs(v - cplx["raw|mu2=1GeV2"][k + 4]) > 1e-13 * abs(cplx["raw|mu2=1GeV2"][k + 4]):
                bad.append((n, "colour x stripped total", k))
        for c in ("exp|mu2=1GeV2", "exp|mu=mt"):
            u = g["partC_input_unc_3sigma"][c]
            for k in range(5):
                if u["unc_re"][k] < 3 * ch[c]["sigma"][k] * (1 - 1e-12) or u["unc_im"][k] != u["unc_re"][k]:
                    bad.append((n, c, "Part C input uncertainty < 3 sigma", ORD[k]))
    res(out, "d107_transport", bad, 4 * 6 * 5, {"worst_rel_vs_order_scale": worst, "tolerance": TOL["transport"]})


def check_d107_review(ctx, out):
    bad = []
    w_pr, w_rp, w_prodpub, n_pr, n_rp = 0.0, 0.0, 0.0, 0, 0
    for n in PENTA:
        g = ctx.res["D107_D110"][n]
        for c in CH4:
            p, r = g["charts"][c], g["review"][c]
            for k in range(1, 5):
                for comp in ("re", "im"):
                    sc = 3 * math.hypot(p["sigma"][k], r["sigma_rev"][k])
                    x = abs(p[comp][k] - r[comp][k]) / sc
                    n_pr += 1
                    w_pr = max(w_pr, x)
                    if x > TOL["prod_rev_3sc"]:
                        bad.append(("prod vs rev", n, c, ORD[k], comp, x))
        for part in ("metric", "longW", "total"):
            for row in g["colour_stripped_raw_mu2=1GeV2"][part]:
                pub = g["earlier_public_raw_mu2=1GeV2"][str(row["order"])][part]
                for i, comp in enumerate(("re", "im")):
                    x = abs(row["review"][i] - pub[i]) / (2 * pub[2 + i])
                    y = abs(row["producer"][i] - pub[i]) / pub[2 + i]
                    n_rp += 1
                    w_rp, w_prodpub = max(w_rp, x), max(w_prodpub, y)
                    if x > TOL["rev_pub_2sp"] + 1e-12:
                        bad.append(("rev vs earlier public", n, part, row["order"], comp, x))
                    if y > TOL["prod_pub_a"] + 1e-12:
                        bad.append(("prod vs earlier public", n, part, row["order"], comp, y))
    if n_pr != 128 or n_rp != 96:
        bad.append(("entry counts", n_pr, n_rp))
    st = ctx.res.get("D107_D110_summary", {})
    if abs(st.get("review_agreement_vs_producer", {}).get("worst_ratio_stored", -1) / 3 * 3 - w_pr) > 1e-9:
        bad.append(("stored worst prod/rev ratio", w_pr))
    res(out, "d107_review", bad, n_pr + n_rp, {"entries_vs_producer": n_pr, "worst_over_3sigma_comb": w_pr, "entries_vs_earlier_public": n_rp,
                                              "worst_review_over_2allowance": w_rp, "worst_producer_over_allowance": w_prodpub})


def check_x(ctx, out):
    bad = []
    X = ctx.res["X"]
    pa, pb = cz(X["producer_route_A"]), cz(X["producer_route_B"])
    ra, rb = cz(X["review_setting_A"]), cz(X["review_setting_Bprime"])
    gold = cz(X["public_golden_M1_gauge_eps1"])
    if cz(ctx.fix["one_loop"]["golden_M1_gauge"][3]) != gold:
        bad.append("golden eps^1 in results != fixtures")
    m = {"routes_rel": max(abs((pa - pb).real), abs((pa - pb).imag)) / abs(pa),
         "rev_A_vs_prod_re": abs((ra - pa).real) / abs(ra), "rev_A_vs_prod_im": abs((ra - pa).imag) / abs(ra),
         "rev_Bp_vs_prod_re": abs((rb - pa).real) / abs(rb), "rev_Bp_vs_prod_im": abs((rb - pa).imag) / abs(rb),
         "rev_A_vs_golden_re": abs((ra - gold).real) / abs(gold), "rev_A_vs_golden_im": abs((ra - gold).imag) / abs(gold),
         "prod_A_vs_golden_rel": abs(pa - gold) / abs(gold)}
    st = X["stored_agreement"]
    if m["routes_rel"] > TOL["x_routes"]:
        bad.append(("producer routes", m["routes_rel"]))
    if m["rev_A_vs_prod_re"] > TOL["x_rev_prod_re"] or m["rev_A_vs_prod_im"] > TOL["x_rev_prod_im"]:
        bad.append(("review vs producer", m["rev_A_vs_prod_re"], m["rev_A_vs_prod_im"]))
    if max(m["rev_A_vs_golden_re"], m["rev_A_vs_golden_im"], m["prod_A_vs_golden_rel"]) > TOL["x_golden"]:
        bad.append(("vs public golden eps^1", m["rev_A_vs_golden_re"], m["prod_A_vs_golden_rel"]))
    if max(m["rev_Bp_vs_prod_re"], m["rev_Bp_vs_prod_im"], m["prod_A_vs_golden_rel"]) > TOL["x_hard"]:
        bad.append("hard tolerance 1e-8")
    for a, b in (("rev_A_vs_prod_re", "review_A_vs_producer_rel_re"), ("rev_A_vs_prod_im", "review_A_vs_producer_rel_im"),
                 ("rev_A_vs_golden_re", "review_A_vs_golden_rel_re"), ("rev_A_vs_golden_im", "review_A_vs_golden_rel_im")):
        if abs(m[a] - st[b]) > 1e-3 * st[b]:
            bad.append(("stored agreement", b))
    if "stop at eps^0" not in X.get("libraries_reach_eps1", "") or "OneLOop/CutTools" not in X.get("libraries_reach_eps1", ""):
        bad.append("library statement")
    res(out, "x_check", bad, 9, m)


def check_one_loop(ctx, out):
    bad = []
    P = kin(ctx)
    born = ctx.fix["born"]
    b, bp = born_traces([P[i] for i in range(1, 6)], MT)
    pd0 = 2 * born["B"] * (bp.real / b.real)
    m = {"PD0_trace_recomputed": pd0, "PD0_rel_vs_fixture": abs(pd0 / born["PD0_m_dB_dm_trace"] - 1),
         "PD0_rel_vs_review_finite_difference": abs(pd0 / born["PD0_m_dB_dm_finite_difference_review"] - 1), "trace_imag_over_real": abs(bp.imag / bp.real)}
    if m["PD0_rel_vs_fixture"] > TOL["trace"] or m["PD0_rel_vs_review_finite_difference"] > TOL["trace"]:
        bad.append(("PD0", m["PD0_rel_vs_fixture"], m["PD0_rel_vs_review_finite_difference"]))
    ccor, chk = colour_correlators()
    exact = {(0, 1): 1 / 6, (0, 2): -7 / 6, (0, 3): -1 / 3, (1, 2): -1 / 3, (1, 3): -7 / 6, (2, 3): 1 / 6}
    m["colour_dev"] = max(max(abs(ccor[i][j] - v) for (i, j), v in exact.items()), max(abs(ccor[i][i] - 4 / 3) for i in range(4)), chk["conservation"], chk["max_imag"])
    if m["colour_dev"] > 1e-14:
        bad.append(("colour correlators", m["colour_dev"]))
    for mu2 in (1.0, M2):
        mu1, t1 = one_loop_os(M2, mu2)
        cl = one_loop_os_closed(M2, mu2)
        d = max(max(abs((mu1 - cl)[k]), abs((t1 - cl)[k])) / abs(cl[k]) for k in range(-1, 4))
        m["os_ct_vs_closed_form_%g" % mu2] = d
        if d > 1e-12:
            bad.append(("on-shell counterterm vs closed form", mu2, d))
    o = ctx.fix["one_loop"]
    B = born["B"]
    pc = pieces(ctx, 1.0)
    light = [(pc["L"] * (2 * B))[k] for k in (-1, 0)]
    lin = [cz(v) for v in o["light_bare_exp_per_flavour"]]
    m["light_per_flavour_dev"] = max(abs(light[0] - lin[1]) / abs(lin[1]), abs(light[1] - lin[2]) / abs(lin[2]), abs(lin[0]))
    conv = lambda v: [cz(v[0]), cz(v[1]), cz(v[2]) - PI2 / 12 * cz(v[0])]
    fb, hb = conv(o["madloop_full_sum"]["bare"]), conv(o["madloop_heavy_sum"]["bare"])
    nf = [fb[k] - hb[k] - 5 * lin[k] for k in range(3)]
    m["nonfermionic_from_madloop_dev"] = max(abs(nf[k] - cz(o["nonfermionic_bare_exp"][k])) / abs(nf[k]) for k in range(3))
    m["heavy_from_madloop_dev"] = max(abs(hb[k] - cz(o["heavy_bare_exp"][k])) / max(abs(hb[k]), 1e-300) for k in (1, 2))
    m["golden_M1_gauge_vs_input"] = max(abs(cz(o["golden_M1_gauge"][k]) - nf[k]) / abs(nf[k]) for k in range(3))
    m["golden_M1_heavy_vs_input"] = max(abs(cz(o["golden_M1_heavy"][k]) - hb[k]) / abs(hb[k]) for k in (1, 2))
    if m["light_per_flavour_dev"] > 1e-13 or m["nonfermionic_from_madloop_dev"] > 1e-15 or m["heavy_from_madloop_dev"] > 1e-15:
        bad.append(("one-loop input conversion", m["light_per_flavour_dev"], m["nonfermionic_from_madloop_dev"], m["heavy_from_madloop_dev"]))
    if m["golden_M1_gauge_vs_input"] > TOL["golden_vs_input"] or m["golden_M1_heavy_vs_input"] > TOL["golden_vs_input"]:
        bad.append(("golden M1 vs one-loop input", m["golden_M1_gauge_vs_input"], m["golden_M1_heavy_vs_input"]))
    for scale, mu2 in (("mu2=1GeV2", 1.0), ("mu=mt", M2)):
        h1 = one_loop_closure(pieces(ctx, mu2))
        r = max(abs(h1[k]) for k in (-2, -1)) / (A * B)
        m["one_loop_pole_residual_over_aB_" + scale] = r
        if r > TOL["one_loop_pole_aB"]:
            bad.append(("one-loop pole closure", scale, r))
    res(out, "one_loop", bad, 12, m)


def check_closure(ctx, out):
    bad = []
    st = ctx.res["closure"]
    Hs = ctx.res["H2_nl1"]
    m = {}
    for scale in ("mu2=1GeV2", "mu=mt"):
        ev = closure_eval(ctx, scale)
        bs = ev["born_scale"]
        if abs(bs / st["born_scale_B_over_16pi2_sq"] - 1) > 1e-15:
            bad.append(("born scale", scale))
        rows = {(r["order"], r["component"]): r for r in st[scale]["producer_rows"]}
        worst, npass, ok_stored = 0.0, 0, True
        for k in (-4, -3, -2, -1):
            for comp in ("re", "im"):
                v = getattr(ev["res"][k], "real" if comp == "re" else "imag")
                rel = abs(v) / bs
                worst = max(worst, rel)
                npass += rel < TOL["pole_hard"]
                sr = rows[(k, comp)]
                if abs(v - sr["residual"]) > 1e-4 * abs(sr["residual"]) + 1e-15 * abs(sr["prediction"]) + 1e-26:
                    ok_stored = False
                pv = getattr(ev["pred"][k], "real" if comp == "re" else "imag")
                if abs(pv - sr["prediction"]) > 1e-13 * abs(pv) + 1e-26:
                    ok_stored = False
        h = ev["H"]
        sig = Hs[scale]["sigma_comb"]
        hp = complex(*Hs[scale]["producer"])
        dh = [abs((h - hp).real) / sig[0], abs((h - hp).imag) / sig[1]]
        r0p, irp = complex(*st[scale]["producer_uv_renormalised_eps0"]), complex(*st[scale]["producer_ir_subtraction_eps0"])
        dr0 = max(abs((ev["R0"] - r0p).real) / sig[0], abs((ev["R0"] - r0p).imag) / sig[1], abs((ev["IR0"] - irp).real) / sig[0], abs((ev["IR0"] - irp).imag) / sig[1])
        hr = complex(*Hs[scale]["review"])
        drev = [abs((hr - hp).real), abs((hr - hp).imag)]
        drev_s = [drev[0] / sig[0], drev[1] / sig[1]]
        rre = st[scale]["review_rows"]
        rworst = max(r["over_born_scale"] for r in rre)
        m[scale] = {"poles_hard_pass": "%d/8" % npass, "worst_residual_over_born_scale": worst, "H": [h.real, h.imag],
                    "H_minus_stored_producer_over_sigma_comb": dh, "R0_IR_minus_stored_over_sigma_comb": dr0,
                    "residuals_equal_stored_producer": ok_stored, "review_minus_producer_H_abs": drev, "review_minus_producer_H_over_sigma_comb": drev_s,
                    "review_poles_worst_over_born_scale": rworst}
        if npass != 8:
            bad.append((scale, "poles", npass))
        if not ok_stored:
            bad.append((scale, "residuals/prediction differ from the stored producer rows"))
        if abs(worst - st[scale]["producer_worst_over_born_scale"]) > 1e-3 * worst:
            bad.append((scale, "stored worst"))
        if max(dh) > TOL["H_vs_stored_sigma"] or dr0 > TOL["H_vs_stored_sigma"]:
            bad.append((scale, "H / R0 / IR subtraction differ from the stored producer values", dh, dr0))
        if sum(r["over_born_scale"] < TOL["pole_hard"] for r in rre) != 8 or len(rre) != 8:
            bad.append((scale, "review rows hard gate"))
        lim = {"mu2=1GeV2": (1.5e-14, 0.0006), "mu=mt": (3.9e-14, 0.0008)}[scale]
        if max(drev) > lim[0] or max(drev_s) > lim[1] + 5e-5:
            bad.append((scale, "review vs producer H", drev, drev_s))
        if abs(Hs[scale]["abs_diff"][0] - drev[0]) > 1e-20 or abs(Hs[scale]["abs_diff"][1] - drev[1]) > 1e-20:
            bad.append((scale, "stored review-producer difference"))
    res(out, "closure", bad, 2 * (8 + 8 + 6), m)


def check_sigma(ctx, out):
    bad = []
    m = {}
    st = ctx.res["closure"]
    for scale in ("mu2=1GeV2", "mu=mt"):
        sg = sigma_model(ctx, scale)
        rows = {(r["order"], r["component"]): r for r in st[scale]["producer_rows"]}
        dev = 0.0
        for i, k in enumerate((-4, -3, -2, -1)):
            for comp in ("re", "im"):
                v = sg["lin_" + comp][i]
                dev = max(dev, abs(v / rows[(k, comp)]["sigma_lin"] - 1))
        s0 = st[scale]["producer_sigma_eps0"]
        for key, a, b in (("lin", "lin_re", "lin_im"), ("hybrid", "hyb_re", "hyb_im")):
            dev = max(dev, abs(sg[a][4] / s0[key][0] - 1), abs(sg[b][4] / s0[key][1] - 1))
        pk = st[scale]["producer_sigma_eps0_by_package_lin"]
        for p, v in pk.items():
            mine = sg["per_pkg"].get(p, ([0.0] * 5, [0.0] * 5))
            for j in range(2):
                if v[j] > 0:
                    dev = max(dev, abs(mine[j][4] / v[j] - 1))
        if abs(sg["x_contrib"] / st[scale]["producer_sigma_eps0_from_X"] - 1) > TOL["sigma_stored_rel"]:
            bad.append((scale, "sigma from X"))
        share = {f: (v[0][3] / sg["lin_re"][3], v[1][3] / sg["lin_im"][3]) for f, v in sg["fam"].items()}
        dom = max(share, key=lambda f: share[f][0])
        m[scale] = {"max_rel_dev_vs_stored_sigma": dev, "sigma_lin_eps0": [sg["lin_re"][4], sg["lin_im"][4]],
                    "dominant_family_eps^-1": dom, "dominant_share_eps^-1": share[dom]}
        if dev > TOL["sigma_stored_rel"]:
            bad.append((scale, "sigma recompute vs stored", dev))
        if dom != "nonabelian-top-vertex-light-bubble":
            bad.append((scale, "dominant family", dom))
        if scale == "mu2=1GeV2":
            fs = ctx.res["sigma_attribution"]["producer_mu2=1GeV2"]
            for f, v in fs.items():
                if f in share:
                    for j in range(2):
                        if v["share_of_sigma_lin_eps^-1"][j] > 1e-3 and abs(share[f][j] / v["share_of_sigma_lin_eps^-1"][j] - 1) > TOL["sigma_stored_rel"]:
                            bad.append(("family share", f, j))
    res(out, "sigma", bad, 2 * 14, m)


def check_rg(ctx, out):
    bad = []
    h1, hmt = closure_eval(ctx, "mu2=1GeV2")["H"], closure_eval(ctx, "mu=mt")["H"]
    s1, smt = sigma_model(ctx, "mu2=1GeV2"), sigma_model(ctx, "mu=mt")
    sc = [math.hypot(s1["lin_re"][4], smt["lin_re"][4]), math.hypot(s1["lin_im"][4], smt["lin_im"][4])]
    P0 = 2 * ctx.fix["born"]["B"]

    def integrand(lnmu):
        mu2 = math.exp(2 * lnmu)
        pc = pieces(ctx, mu2)
        h1non = one_loop_closure(pc)[0]
        h1nl = ((pc["L"] * (1.0 / A) + pc["z1l"]) * (A * P0))[0]
        return A * (pc["G0"] * h1nl + 4 * B0_NL * h1non + 4 * B0_PURE * h1nl) + A * A * (pc["G1"] + 2 * B1_NL) * P0

    m = {"sigma_comb": sc}
    b = math.log(MT)
    for n in (8, 12, 16):
        xs, ws = leggauss(n)
        dlt = sum(w * integrand(0.5 * b * (x + 1)) for x, w in zip(xs, ws)) * 0.5 * b
        mis = h1 + dlt - hmt
        r = [abs(mis.real) / sc[0], abs(mis.imag) / sc[1]]
        m[str(n)] = {"delta": [dlt.real, dlt.imag], "mismatch": [mis.real, mis.imag], "mismatch_over_sigma_comb": r}
        if max(r) > TOL["rg_sigma"]:
            bad.append((n, r))
    if abs(m["8"]["delta"][0] - m["16"]["delta"][0]) > 1e-15 or abs(m["8"]["delta"][1] - m["16"]["delta"][1]) > 1e-15:
        bad.append("quadrature not converged")
    res(out, "rg", bad, 3, m)


# ---------------------------------------------------------------- live cross-check against sibling public packages
_FILE_CACHE = {}


def rd(rel):
    if rel not in _FILE_CACHE:
        p = REPO / rel
        _FILE_CACHE[rel] = p.read_bytes() if p.is_file() else None
    return _FILE_CACHE[rel]


def rj(rel):
    b = rd(rel)
    if b is None:
        raise FileNotFoundError(rel)
    return json.loads(gzip.decompress(b) if rel.endswith(".gz") else b)


def live_values():
    """central values (exp, mu^2 = 1 and mu = m_t, eps^-4..eps^0) of the 75 public light graphs, keyed by stable_id"""
    out = {}
    z5 = lambda: [0.0] * 5

    pkg = [""]

    def put(sid, name, ch, re_, im_):
        out.setdefault((pkg[0], sid), {"name": name})[ch] = (list(re_), list(im_))

    pkg[0] = "benchmarks/qqbar-bridge-partners"
    d = rj(pkg[0] + "/results.json")
    for gid, g in d["graphs"].items():
        for ch, key in (("exp|mu2=1GeV2", "archived|mu2=1GeV2"), ("exp|mu=mt", "archived|mu=mt")):
            v = d["values"][key]["exp"]["graphs"][gid]
            put(gid, g["native_name_one_flavour"], ch, v["2Re"][:5], v["2Im"][:5])
    pkg[0] = "benchmarks/qqbar-bridge-top-current"
    ev = rj(pkg[0] + "/results.json")["events"]["archived"]
    for gid, g in ev["mu2_1"]["graphs"].items():
        for ch, key in (("exp|mu2=1GeV2", "mu2_1"), ("exp|mu=mt", "mu_mt")):
            v = ev[key]["graphs"][gid]["exp"]
            put(gid, g["name"], ch, [v[i][0] for i in range(5)], [v[i][1] for i in range(5)])
    pkg[0] = "benchmarks/qqbar-light-gluon-polarization14"
    d = rj(pkg[0] + "/results.json")
    cen = rj("benchmarks/qqbar-light-gluon-polarization14/census.json")
    names = sorted(set(k.split(":")[0] for k in d["charts"]["archived|mu2=1|exp"]["fragments"]))
    for name in names:
        for ch, key in (("exp|mu2=1GeV2", "archived|mu2=1|exp"), ("exp|mu=mt", "archived|mu=mt|exp")):
            f = d["charts"][key]["fragments"][name + ":full"]
            put(cen["rows"][name]["id"], name, ch, [float(x) for x in f["two_re_25digits"][:5]], [float(x) for x in f["two_im_25digits"][:5]])
    for name in cen["scaleless_native_proven"]:
        sub = d["charts"]["archived|mu2=1|exp"]["subsets"]["four_gluon_tadpoles_2 (scaleless)"]
        if any(x != 0 for x in sub["two_re"] + sub["two_im"]):
            raise ValueError("scaleless subset not zero")
        for ch in ("exp|mu2=1GeV2", "exp|mu=mt"):
            put(cen["rows"][name]["id"], name, ch, z5(), z5())
    pkg[0] = "benchmarks/qqbar-incoming-nonabelian"
    d = rj(pkg[0] + "/results.json")
    for name, g in d["values"]["archived|mu2=1GeV2"]["exp"]["graphs"].items():
        for ch, key in (("exp|mu2=1GeV2", "archived|mu2=1GeV2"), ("exp|mu=mt", "archived|mu=mt")):
            v = d["values"][key]["exp"]["graphs"][name]
            put(g["id"], name, ch, v["2Re"][:5], v["2Im"][:5])
    pkg[0] = "benchmarks/qqbar-topline-eight-bubble"
    d = rj(pkg[0] + "/results.json")
    cen = rj("benchmarks/qqbar-topline-eight-bubble/census.json")
    for key in d["results"]["archived500"]["exp_mu2=1"]:
        if key == "groups":
            continue
        name = key.split()[0]
        for ch, ck in (("exp|mu2=1GeV2", "exp_mu2=1"), ("exp|mu=mt", "exp_mu=mt")):
            v = d["results"]["archived500"][ck][key]["full_colour_total"]
            put(cen["graphs"][name]["id"], name, ch, [0.0] + [v[str(n)][0] for n in ORD[1:]], [0.0] + [v[str(n)][1] for n in ORD[1:]])
    pkg[0] = "benchmarks/qqbar-topside-three-gluon-six"
    G = rj(pkg[0] + "/results.json")["graphs"][QPAIR]["archived500"]
    for key in G["exp_mu2=1"]:
        name, gid = key.split()
        for ch, ck in (("exp|mu2=1GeV2", "exp_mu2=1"), ("exp|mu=mt", "exp_mu=mt")):
            v = G[ck][key]["total"]
            re_, im_ = [0.0], [0.0]
            for n in ORD[1:]:
                x = v[str(n)]
                re_.append(0.0 if isinstance(x, str) else x[0])
                im_.append(0.0 if isinstance(x, str) else x[1])
            put(gid, name, ch, re_, im_)
    pkg[0] = "benchmarks/qqbar-crossline-dressed-boxes8"
    d = rj(pkg[0] + "/fixtures/values.json")
    cen = rj("benchmarks/qqbar-crossline-dressed-boxes8/fixtures/census.json")
    for name, g in d["results_per_graph"]["archived500"].items():
        for ch, ck in (("exp|mu2=1GeV2", "exp_mu2=1"), ("exp|mu=mt", "exp_mu=mt")):
            v = g["total"][ck]
            put(cen["graphs"][name]["stable_id"], name, ch, [0.0] + [v[str(n)][0] for n in ORD[1:]], [0.0] + [v[str(n)][1] for n in ORD[1:]])
    pkg[0] = "benchmarks/qqbar-nl1-light-triangle"
    for sid, name, chv in light_triangle_live():
        for ch, (re_, im_) in chv.items():
            put(sid, name, ch, re_, im_)
    return out


def light_triangle_live():
    """published Re (exp charts) and Im reconstructed from the shipped master coefficients, masters and roots
    (published value = 2 Im S/[(16 pi^2)^2 m_t], Im 2<M0|M2> = -2 Re S/[(16 pi^2)^2 m_t]); 60-digit Decimal"""
    getcontext().prec = 60
    pi = Decimal("3.14159265358979323846264338327950288419716939937510582097494")
    ge = Decimal("0.57721566490153286060651209008240243104215933593992359880577")
    base = "benchmarks/qqbar-nl1-light-triangle"
    rt = rj(base + "/fixtures/release-table.json")
    mt_b64 = Decimal(3048725841497293) / Decimal(2 ** 44)
    norm = (16 * pi * pi) ** 2 * mt_b64
    lmt = 2 * (mt_b64 * mt_b64).ln()

    def transport(s, lam):
        a, co = Decimal(1), []
        for j in range(5):
            co.append(a)
            a = a * lam / (j + 1)
        return [sum(co[j] * s[i - j] for j in range(i + 1)) for i in range(5)]

    out = []
    for row in rt["graphs"]:
        if row.get("status") != "released":
            continue
        name = row["graph"]
        g = rj(base + "/fixtures/graphs/%s.json.gz" % name)
        masters, roots = g["masters"]["rows"], {k: (Decimal(v[0]), Decimal(v[1])) for k, v in g["roots"].items()}
        Sv = {n: [Decimal(0), Decimal(0)] for n in ORD}
        for r, coeffs in g["master_coefficients"]["raw|mu=m_t"].items():
            rn = g["root_of_row"][r]
            rre, ri = (Decimal(1), Decimal(0)) if rn is None else roots[rn]
            den = rre * rre + ri * ri
            w = masters[r]["weights"]
            for o, (cre, cim) in coeffs.items():
                o, cre, cim = int(o), Decimal(cre), Decimal(cim)
                qre, qim = (cre * rre + cim * ri) / den, (cim * rre - cre * ri) / den
                for n in ORD:
                    k = n - o
                    if 0 <= k < len(w):
                        gre, gim = Decimal(w[k][0]), Decimal(w[k][1])
                        Sv[n][0] += qre * gre - qim * gim
                        Sv[n][1] += qre * gim + qim * gre
        im_raw_mt = [-2 * Sv[n][0] / norm for n in ORD]
        im_exp_mt = transport(im_raw_mt, 2 * ge)
        im_exp_1 = transport(im_exp_mt, -lmt)
        vals = g["values_GeV-2"]
        chv = {}
        for ch, sk, im_ in (("exp|mu2=1GeV2", "mu^2=1GeV^2", im_exp_1), ("exp|mu=mt", "mu=m_t", im_exp_mt)):
            chv[ch] = ([float(vals[sk]["exp"][str(n)]) for n in ORD], [float(x) for x in im_])
        out.append((g["graph"]["stable_id"], name, chv))
    return out


def siblings_present():
    return any((BENCH / d).is_dir() for d in ("qqbar-bridge-partners", "qqbar-nl1-penta-bubbles", "renormalization", "oracle"))


def check_live_public(ctx, out):
    if not siblings_present():
        res(out, "live_public", [], 0, {"skipped": True, "notice": "sibling benchmarks/ packages are absent (sparse clone of this directory alone): "
                                                                   "live cross-check skipped; the shipped fixtures are verified by every other check"})
        return
    bad = []
    m = {"skipped": False}
    fx = ctx.fix
    # 1. byte-level pins of every public source file
    nf = 0
    for p, h in fx["source_files_sha256"]:
        p = p.replace("{HEAVY}", QPAIR + "_heavy")
        b = rd(p)
        nf += 1
        if b is None:
            if p.startswith("dashboard/") and not (REPO / "dashboard").is_dir():
                continue
            bad.append(("missing public file", p))
        elif sha(b) != h:
            bad.append(("public file changed", p))
    m["source_files_pinned"] = nf
    # 2. value-level re-read of the 75 light graphs
    lv = live_values()
    worst = 0.0
    for sid, g in fx["graphs"].items():
        key = (g["package"], sid)
        if key not in lv:
            bad.append(("graph not found in its public package", g["name"]))
            continue
        if lv[key]["name"] != g["name"]:
            bad.append(("name", g["name"], lv[key]["name"]))
        for ch in ("exp|mu2=1GeV2", "exp|mu=mt"):
            c = g["charts"][ch]
            re_, im_ = lv[key][ch]
            scale = max(abs(x) for x in c["re"] + c["im"]) or 1.0
            tol = TOL["live_reconstructed"] if g["im"] == "derived_not_published" else TOL["live_rel"]
            d = max(abs(a - b) for a, b in zip(c["re"] + c["im"], list(re_) + list(im_))) / scale
            worst = max(worst, d)
            if d > tol:
                bad.append(("value", g["name"], ch, d))
    m["graphs_compared"] = len(fx["graphs"])
    # graphs published by two sibling packages: the second publication must agree with the one used here
    dup = {}
    for (pk, sid), v in lv.items():
        if sid in fx["graphs"] and fx["graphs"][sid]["package"] != pk:
            g = fx["graphs"][sid]
            d = 0.0
            for ch in ("exp|mu2=1GeV2", "exp|mu=mt"):
                c = g["charts"][ch]
                scale = max(abs(x) for x in c["re"] + c["im"])
                d = max(d, max(abs(x - y) for x, y in zip(c["re"] + c["im"], list(v[ch][0]) + list(v[ch][1]))) / scale)
            dup[g["name"]] = {"also_published_by": pk, "max_diff_rel_graph_scale": d}
            if d > 1e-12:
                bad.append(("second publication disagrees", g["name"], pk, d))
    m["graphs_published_twice"] = dup
    m["worst_rel_vs_graph_scale"] = worst
    if len([k for k in lv if k[1] in fx["graphs"] and fx["graphs"][k[1]]["package"] == k[0]]) != 75:
        bad.append("not all 75 light graphs re-read")
    # 3. n_l n_h sums and bounds
    pt = [q for q in rj("benchmarks/two-loop-mixed-fermions.json")["points"] if q["point"] == "archived"][0]
    nh = fx["nl_nh_sum"]
    for key, fk in ((QPAIR + "_bare_per_pair", "bare"), (QPAIR + "_uv_ren_per_pair", "ren")):
        v = pt[key]
        if [x["re"] for x in v[:5]] != nh[fk]["re"] or [x["im"] for x in v[:5]] != nh[fk]["im"]:
            bad.append(("n_l n_h sum", fk))
    if pt["scalar_abs_bounds"][QPAIR + "_hv_bare"][:5] != nh["bound_bare"] or pt["scalar_abs_bounds"][QPAIR + "_hv_ren"][:5] != nh["bound_ren"]:
        bad.append("n_l n_h bounds")
    # 4. one-loop: MadLoop rows, golden records (incl. the public eps^1), native-minus-MadLoop spread, kinematics
    o = fx["one_loop"]
    for rel, prefix, chan, fk in (("benchmarks/oracle/full_laurent.csv", "full", True, "madloop_full_sum"), ("benchmarks/oracle/" + HEAVY_CSV, "heavy", False, "madloop_heavy_sum")):
        rows = list(csv.reader(io.StringIO(rd(rel).decode().strip())))
        hd = rows[0]
        row = [dict(zip(hd, r)) for r in rows[1:] if ((r[0] == "qqbar" and r[1] == "archived" and r[2] == "sum") if chan else (r[0] == "archived" and r[1] == "sum"))][0]
        for kind in ("bare", "ren"):
            got = [[float(row["%s_%s_re_eps_%s" % (prefix, kind, x)]), float(row["%s_%s_im_eps_%s" % (prefix, kind, x)])] for x in ("m2", "m1", "0")]
            if got != o[fk][kind]:
                bad.append(("one-loop oracle row", prefix, kind))
    gd = rj("benchmarks/renormalization/" + QPAIR + "bar-gauge-mass-insertion/golden.json")["events"]["archived_500gev"]
    for k in ("M1_gauge", "M1_gauge_abs_error_model", "M1_heavy", "M1_heavy_abs_error_model"):
        if gd[k] != o["golden_" + k]:
            bad.append(("golden", k))
    if gd["M1_gauge"][3] != ctx.res["X"]["public_golden_M1_gauge_eps1"] or gd["M1_gauge_abs_error_model"][3] != ctx.res["X"]["public_golden_abs_err_model"]:
        bad.append("golden eps^1 (X) differs from results.json")
    m["golden_eps1"] = gd["M1_gauge"][3]
    obs = list(csv.DictReader(io.StringIO(rd("benchmarks/" + QPAIR + "bar-native-amf-8192/results/observables_archived.csv").decode())))
    dnf = {str(int(r["order"])): float(r["abs_native_minus_madloop"]) for r in obs if r["helicity"] == "sum" and r["scheme"] == "bare"}
    if dnf != o["native_minus_madloop_bare_sum"]:
        bad.append("native-minus-MadLoop spread")
    ap = rj("benchmarks/" + QPAIR + "bar-bridge-partners/fixtures/archived-point.json")
    if ap["momenta_GeV"] != fx["kinematics"]["momenta_GeV_p1_p2_t_tbar_H"]:
        bad.append("archived kinematics")
    # 5. earlier public D107-D110 release
    pb = rj("benchmarks/" + QPAIR + "bar-nl1-penta-bubbles/fixtures/release-values.json")
    for n in PENTA:
        g = ctx.res["D107_D110"][n]
        if pb["graphs"][n]["stable_id"] != g["stable_id"] or pb["graphs"][n]["orders"] != g["earlier_public_raw_mu2=1GeV2"]:
            bad.append(("earlier public D107-D110", n))
    # 6. dashboard ledger (when the dashboard directory is present)
    dl = rd("dashboard/remaining/" + CELL + "-items.jsonl")
    if dl is not None:
        its = [json.loads(x) for x in dl.decode().splitlines() if x.strip()]
        a = sorted((i["graph_id"], i["name"], i["family"]) for i in its)
        b = sorted((e["stable_id"], e["name"], e["family"]) for e in ctx.res["ledger"])
        if a != b:
            bad.append("dashboard ledger differs")
        m["dashboard_ledger_compared"] = len(its)
    else:
        m["dashboard_ledger_compared"] = "dashboard absent"
    res(out, "live_public", bad, nf + 75 * 2 + 12, m)


def check_privacy(ctx, out):
    bad = []
    for rel, b in sorted(ctx.files.items()) + sorted(ctx.extra.items()):
        for what, data in (("path", rel.encode()), ("content", b)):
            hit = private(data)
            if hit:
                bad.append((rel, what, hit))
    res(out, "privacy", bad, len(ctx.files) + len(ctx.extra), {"hits": len(bad)})


def check_readme(ctx, out):
    t = ctx.files.get("README.md", b"").decode("utf-8", "replace")
    bad = [s for s in README_STATEMENTS if s not in t]
    bad += [("label not verbatim in README", k) for k in ITEMS if ctx.res.get("release_items", {}).get(k, {}).get("required_public_label", "\0") not in t]
    for e in ctx.res.get("ledger", []):
        if e["name"] in PENTA and e["stable_id"] not in t:
            bad.append(("README missing stable id", e["name"]))
    res(out, "readme", bad, len(README_STATEMENTS) + 7, {})


CHECKS = [check_manifest, check_pins, check_metadata, check_ledger, check_labels, check_d107_transport, check_d107_review, check_x,
          check_one_loop, check_closure, check_sigma, check_rg, check_live_public, check_privacy, check_readme]


def run_checks(ctx):
    out = {}
    for f in CHECKS:
        name = f.__name__[6:]
        try:
            f(ctx, out)
        except Exception as e:   # a malformed input is a failure of that check, never a crash
            out[name] = {"pass": False, "compared": 0, "measured": {"failures": ["exception: %r" % (e,)]}}
    return out


# ============================================================================================ negative controls
def _largest_eps_m1(ctx, chart):
    return max(ctx.fix["graphs"].values(), key=lambda g: abs(complex(g["charts"][chart]["re"][3], g["charts"][chart]["im"][3])))["name"]


def nc1_drop_graph(ctx):
    ctx.nc = {"drop": {"mu2=1GeV2": _largest_eps_m1(ctx, "exp|mu2=1GeV2"), "mu=mt": _largest_eps_m1(ctx, "exp|mu=mt")}}


def nc2_flip_d107(ctx):
    ctx.nc = {"flip": "D107"}


def nc3_x_times_1p01(ctx):
    x = ctx.res["X"]["producer_route_A"]
    ctx.res["X"]["producer_route_A"] = [x[0] * 1.01, x[1] * 1.01]


def nc4_beta0_light_doubled(ctx):
    ctx.nc = {"beta0_light": True}


def nc5_one_loop_uv_ct_doubled(ctx):
    ctx.nc = {"uv1": True}


def ctl_tamper_manifest(ctx):
    ctx.files["results.json"] = ctx.files["results.json"] + b"\n"


def ctl_bad_d107_transport(ctx):
    c = ctx.res["D107_D110"]["D107"]["charts"]["exp|mu=mt"]
    c["re"][4] *= 1 + 1e-8


def ctl_altered_label(ctx):
    e = ctx.res["release_items"]["(c) 87/87 closure and H^(2,n_l^1)"]
    e["required_public_label"] = e["required_public_label"].replace("1e-6", "1e-7", 1)


def ctl_new_graphs(ctx):
    ctx.res["new_graphs"] = 1


def ctl_live_public_mismatch(ctx):
    g = next(g for g in ctx.fix["graphs"].values() if g["package"].endswith("top-current"))
    g["charts"]["exp|mu2=1GeV2"]["re"][4] *= 1 + 1e-12   # eps^0 shift far below sigma_lin (invisible to the closure), visible to the live re-read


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


CONTROLS = [  # (name, mutation, checks that must fail, and only these)
    ("NC1 drop the largest eps^-1 public graph (D114 at mu^2 = 1, D014 at mu = m_t)", nc1_drop_graph, {"closure", "rg"}),
    ("NC2 flip the sign of D107", nc2_flip_d107, {"closure", "rg"}),
    ("NC3 X x 1.01 (H shifts loudly, poles and RG invariant)", nc3_x_times_1p01, {"closure", "x_check", "sigma"}),
    ("NC4 light beta_0 (z1l) doubled", nc4_beta0_light_doubled, {"closure", "rg"}),
    ("NC5 one-loop UV counterterm (z1A, t1, mu1) doubled", nc5_one_loop_uv_ct_doubled, {"closure", "one_loop", "rg"}),
    ("tampered manifest (results.json bytes changed)", ctl_tamper_manifest, {"manifest"}),
    ("bad D107 chart transport (exp|mu=mt eps^0 Re x (1+1e-8))", ctl_bad_d107_transport, {"d107_transport", "closure"}),
    ("altered public label (item c)", ctl_altered_label, {"labels", "readme"}),
    ("new_graphs = 1", ctl_new_graphs, {"metadata", "ledger"}),
    ("public input differs from its sibling package (live)", ctl_live_public_mismatch, {"live_public"}),
    ("private word (canary)", ctl_private_word, {"privacy"}),
    ("private path root (canary)", ctl_private_root, {"privacy"}),
    ("at-sign", ctl_at_sign, {"privacy"}),
    ("job-identifier-like number", ctl_job_number, {"privacy"}),
    ("doubled-letter label", ctl_two_letter_label, {"privacy"}),
]


def run_controls(base):
    out = []
    for name, f, must in CONTROLS:
        if f is ctl_live_public_mismatch and not siblings_present():
            out.append({"control": name, "applicable": False, "ok": True, "failed_checks": [], "notice": "siblings absent"})
            continue
        ctx = copy.copy(base)
        ctx.files, ctx.extra = dict(base.files), dict(base.extra)
        ctx.res, ctx.fix = copy.deepcopy(base.res), copy.deepcopy(base.fix)
        ctx.nc, ctx.memo = {}, {k: v for k, v in base.memo.items() if k[0] == "pieces" and f not in (nc3_x_times_1p01,)}
        f(ctx)
        r = run_checks(ctx)
        failed = sorted(k for k, v in r.items() if not v["pass"])
        rec = {"control": name, "applicable": True, "must_fail": sorted(must), "failed_checks": failed, "ok": set(failed) == must}
        if f in (nc1_drop_graph, nc2_flip_d107, nc3_x_times_1p01, nc4_beta0_light_doubled, nc5_one_loop_uv_ct_doubled):
            c = r["closure"]["measured"]
            rec["detail"] = {s: {"poles_hard_pass": c.get(s, {}).get("poles_hard_pass"), "worst_residual_over_born_scale": c.get(s, {}).get("worst_residual_over_born_scale"),
                                 "H_shift_over_sigma_comb": c.get(s, {}).get("H_minus_stored_producer_over_sigma_comb")} for s in ("mu2=1GeV2", "mu=mt")}
            if f is nc1_drop_graph:
                rec["detail"]["dropped"] = ctx.nc["drop"]
                rec["ok"] &= ctx.nc["drop"] == {"mu2=1GeV2": "D114", "mu=mt": "D014"}
            rec["ok"] &= all(rec["detail"][s]["poles_hard_pass"] is not None for s in ("mu2=1GeV2", "mu=mt"))   # the closure ran (no exception)
            if f is nc3_x_times_1p01:   # the poles must stay below the gate and the RG check must stay green
                rec["ok"] &= all(rec["detail"][s]["poles_hard_pass"] == "8/8" for s in ("mu2=1GeV2", "mu=mt")) and r["rg"]["pass"]
            else:
                rec["ok"] &= any(rec["detail"][s]["poles_hard_pass"] != "8/8" for s in ("mu2=1GeV2", "mu=mt"))
        out.append(rec)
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
    live = checks.get("live_public", {}).get("measured", {})
    report = {"package": "benchmarks/" + HERE.name, "all_checks_pass": ok_c, "all_controls_fail_as_required": ok_n,
              "live_sibling_cross_check": "skipped (siblings absent)" if live.get("skipped") else "active",
              "checks": checks, "negative_controls": controls, "verdict": "PASS" if ok_c and ok_n else "FAIL"}
    if "--json" in args:
        print(json.dumps(report, indent=1, sort_keys=True, default=str))
    else:
        for k, v in checks.items():
            print("%-15s %s  %s" % (k, "PASS" if v["pass"] else "FAIL", "; ".join(v["measured"].get("failures", [])[:3])))
        if live.get("skipped"):
            print("NOTICE: " + live["notice"])
        for c in controls:
            print("control %-72s %s  failed=%s" % (c["control"][:72], "ok" if c["ok"] else "NOT AS REQUIRED", ",".join(c["failed_checks"])))
        print("checks: %d/%d pass; negative controls: %d/%d fail as required; live sibling cross-check: %s" % (
            sum(v["pass"] for v in checks.values()), len(checks), sum(c["ok"] for c in controls), len(controls), report["live_sibling_cross_check"]))
        print("VERDICT:", report["verdict"])
    sys.exit(0 if report["verdict"] == "PASS" else 1)


if __name__ == "__main__":
    main()
