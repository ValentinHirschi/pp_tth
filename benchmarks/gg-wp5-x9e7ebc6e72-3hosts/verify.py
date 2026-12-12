#!/usr/bin/env python3
"""Standard-library verifier of the gg WP5 X9e7ebc6e72 three-host release (hosts D0459, D0468, D0496; archived 500 GeV event only).

9 two-loop g g -> t tbar H graphs (massless one-loop self-energy inserted into a one-loop box host), all release-with-label,
keyed by (stable_id, cell):
  8 new graphs        D0459, D0496 (light-quark loop, n_l^1, gg-two_loop_born-1);
                      D0349, D0827, D0357, D0841, D0385, D0883 (ghost and gluon loops, n_l^0, gg-two_loop_born-0);
  1 precision upgrade D0468 (light-quark loop, n_l^1), already public in 184bb9f (benchmarks/gg-wp5-withheld-10-graphs, U/M 8.4e-5),
                      superseded here by U/M 9.0e-9. It is not a new graph.

Run from a checkout, a `git archive` extraction or a sparse clone (no network, no third-party module, writes nothing):
    python3 -B verify.py                 # all checks + negative controls; exit 0 = PASS
    python3 -B verify.py --json          # same, machine-readable report on stdout
    python3 -B verify.py --scan FILE     # privacy scan of one extra text file (e.g. a commit message); exit 0 = clean

The privacy rule compares sha256 digests only: this file holds no private word, path root, two-letter label or host name in plain text.

Checks:
  manifest          sha256 of every shipped file against MANIFEST.sha256; no unlisted or missing file
  pins              input record sha256s (file and canonical content), repository base, superseded package pin
  inventory         exactly the 9 expected (stable_id, cell) keys, unique keys and stable ids, cell from the bubble, hosts,
                    all release-with-label, 0 withheld, 8 new_graph + 1 precision_upgrade (D0468), summary counts
  central_values    per-graph sha256 of the shipped charts equals the release steward's digest of the producer record entry
  structure         4 charts x 3 parts x eps^-4..eps^0, finite; U_abs = max u_abs; U_over_M = U_abs/M; M; max_U_over_M
  sum_and_zeros     graph = metric + longitudinal (<= 1e-13 M); eps^-4 of all parts and longitudinal eps^-3 <= 1e-13 M
  chart_transport   mu2=1|raw -> mu2=1|exp, mu=mt|raw, mu=mt|exp; mu=mt|raw -> mu=mt|exp; mu=mt|exp -> mu2=1|raw (inverse),
                    exact series transport, every graph and part, <= 1e-13 M
  partner_relation  on each host the ghost-loop and gluon-loop metric (longitudinal) parts equal rho_g(eps) (rho_L(eps)) times
                    the light-quark-loop metric (longitudinal) part, and their graph part rho_g metric + rho_L longitudinal,
                    exact rational series in eps, <= 1e-13 of the chart part's largest coefficient
  labels            the review's binding labels verbatim (sha256 pinned per graph); required label content (archived only,
                    structural zeros, uncertainty provenance with the graph's own numbers, D0468 precision upgrade of 184bb9f)
  precision         max U/M <= 8.6e-8; review |rev - prod|/M <= 5.7e-13 per graph and overall; 540/540 target entries;
                    review U/M <= 5.7e-11; D0487 anchor 180/180; summary maxima equal the per-graph rows
  review_summary    verdict, gates, exact reduction (0 mismatches), numerator ratio 0.5 (dev <= 1.2e-12), review negative controls
  d0468_public      D0468 against the released values of benchmarks/gg-wp5-withheld-10-graphs (when present; pinned by that
                    package's MANIFEST): 60/60 within 3 sqrt(u_new^2 + u_pub^2) per entry (u_pub = allowance_supported at mu=mt)
  privacy           every shipped file: sha256-matched words, private path roots, the at-sign, home-relative paths,
                    doubled-letter labels (other than the physics 'gg'), job/array-identifier-like numbers
  readme            every stable id, display name and required statement appears in README.md
Negative controls (in memory; each must make exactly its stated checks fail): see CONTROLS.
"""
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
PUBLIC_DIR = HERE.parent / "gg-wp5-withheld-10-graphs"
PUBLIC_MANIFEST_SHA = "571727a7530ce84d01d01dbddb9d0c3abffe87cc8e4be43a0e596e1003447b4c"
PUBLIC_KEY = "2249c739942f42c0b2153f77e36b6a59|gg-two_loop_born-1"
INPUTS = {
    "producer_record": {"file_sha256": "0e7924319e51f7ea2ae2bf0995867279a3c1e4a647875dc5664d42aab8156ba3",
                        "content_sha256": "aea5712b5e78ddb67a5095ecc15aa8f5ad97d828847140ec8a5b4ed66eb65962",
                        "schema": "wp5-x9e7ebc6e72-3hosts-1loop-ibp/1"},
    "independent_review": {"file_sha256": "366b35fcf59076396b4eedb2a0a58f7d55262defffe3d89e601d28452af5fff3",
                           "content_sha256": "efacf69562b02dc38e815252377b882dac2eac4d19edccf7f04d8bfa6e802e07",
                           "schema": "wp5-x9e7ebc6e72-3hosts-independent/1", "verdict": "PASS-WITH-FINDINGS"},
    "content_sha256_rule": "sha256 of canonical JSON (sort_keys, separators (',', ':'), ensure_ascii False) without content_sha256 and content_sha256_rule",
    "repository_base": "6639367f4c9fc51861020b30c648ff3bc02ffc98",
    "superseded_public_package": {"commit": "184bb9f", "dir": "benchmarks/gg-wp5-withheld-10-graphs", "manifest_sha256": PUBLIC_MANIFEST_SHA},
}
# (display name, stable_id, cell, host, bubble, package_role)
EXPECTED = [
    ("D0459", "27701b923d8c374eed939f2666ed4917", "gg-two_loop_born-1", "D0459", "light-quark loop", "new_graph"),
    ("D0349", "7784963c3ac08410c74a2f4ad6696401", "gg-two_loop_born-0", "D0459", "ghost loop", "new_graph"),
    ("D0827", "8bb950a1ee950dde5ad4e5f1ffd5082f", "gg-two_loop_born-0", "D0459", "gluon loop", "new_graph"),
    ("D0468", "2249c739942f42c0b2153f77e36b6a59", "gg-two_loop_born-1", "D0468", "light-quark loop", "precision_upgrade"),
    ("D0357", "687b403d2acf3eaaaa5a8b3b68492e03", "gg-two_loop_born-0", "D0468", "ghost loop", "new_graph"),
    ("D0841", "1824cc50f9200710dd0f3368164d1cd1", "gg-two_loop_born-0", "D0468", "gluon loop", "new_graph"),
    ("D0496", "ed126a8880eef24a6a41ab2afc4974db", "gg-two_loop_born-1", "D0496", "light-quark loop", "new_graph"),
    ("D0385", "19a040876f7f40d8d0f69f7982ed456d", "gg-two_loop_born-0", "D0496", "ghost loop", "new_graph"),
    ("D0883", "253e9732ae57e35e3b03e64e2c4f4e03", "gg-two_loop_born-0", "D0496", "gluon loop", "new_graph"),
]
KEYS = ["%s|%s" % (s, c) for _, s, c, _, _, _ in EXPECTED]
CELL = {"light-quark loop": "gg-two_loop_born-1", "ghost loop": "gg-two_loop_born-0", "gluon loop": "gg-two_loop_born-0"}
NL = {"light-quark loop": "n_l^1", "ghost loop": "n_l^0", "gluon loop": "n_l^0"}
ROLE_VERBATIM = {"new_graph": "new graph", "precision_upgrade": "optional high-precision upgrade of an already public graph"}
# sha256 of the canonical JSON of each graph's shipped charts (producer record entry restricted to value, u_abs, U_abs, U_over_M)
ENTRY_SHA = {
    "27701b923d8c374eed939f2666ed4917|gg-two_loop_born-1": "ce4226722b69ad637d159dbcbbd07a150ad21f6afb9b991497b337162f4984b3",
    "7784963c3ac08410c74a2f4ad6696401|gg-two_loop_born-0": "d1a640e8b9cb0c79d15a13906e73c5bbfd25b570f8a1f24437e2dfe2c4fda102",
    "8bb950a1ee950dde5ad4e5f1ffd5082f|gg-two_loop_born-0": "ef36613306c0d64c650047fb88af905343ac78872d4dff7bc041a78d1d7741f0",
    "2249c739942f42c0b2153f77e36b6a59|gg-two_loop_born-1": "333fd14479286e829c4427a2a6051e0caf910ac1ef86e39e30359a25cc40302a",
    "687b403d2acf3eaaaa5a8b3b68492e03|gg-two_loop_born-0": "a3eb7f53efe628d2a039190ab8b2122b6fa46634f6604dfdd67f3763da4c3a13",
    "1824cc50f9200710dd0f3368164d1cd1|gg-two_loop_born-0": "534ad0dde9319ec424161d79ce210e1dca36dbc59272e16bb5cb912bc8e3451b",
    "ed126a8880eef24a6a41ab2afc4974db|gg-two_loop_born-1": "8d45d969ae45d584b86b6bc66ce3e658e6cf4e4a2aeb0779c210b0e94cbbbe43",
    "19a040876f7f40d8d0f69f7982ed456d|gg-two_loop_born-0": "97948d6f8683bedfdf462b31c72a344633d01242ecc0f20ac683fd15590b0ae1",
    "253e9732ae57e35e3b03e64e2c4f4e03|gg-two_loop_born-0": "039dcc1219563201b5a7068afb91d8d897c29c57d10adf2f2e6a4a6482252b8c",
}
# sha256 of the canonical JSON of each graph's binding labels (independent review release_table, verbatim)
LABEL_SHA = {
    "27701b923d8c374eed939f2666ed4917|gg-two_loop_born-1": "0b40c427adaefd54e57a6fd732d63b3832f9f8b39dc0d4e4235731778a909d0d",
    "7784963c3ac08410c74a2f4ad6696401|gg-two_loop_born-0": "c2bf4943a10b139576fd7393533ccd1c0b30119917b5ee4bc0c91a73ba3df17c",
    "8bb950a1ee950dde5ad4e5f1ffd5082f|gg-two_loop_born-0": "07442e705570cebc93dfabadcaaedc75b002fe3ec76438dbdb8fd53d13a3547b",
    "2249c739942f42c0b2153f77e36b6a59|gg-two_loop_born-1": "bd5e3c459ab84bff3038113c40dbbeafc79d2dee9a6e80ada6f48638c3e97880",
    "687b403d2acf3eaaaa5a8b3b68492e03|gg-two_loop_born-0": "7f987084840978a5af7ed7da2228990d21b1a49d5a6ea8a536e810cef1c0e35c",
    "1824cc50f9200710dd0f3368164d1cd1|gg-two_loop_born-0": "2618a37fba44e829a199d9a0c8e82560ac588e6669518e7a32b24a80fb1e805d",
    "ed126a8880eef24a6a41ab2afc4974db|gg-two_loop_born-1": "9e1e73c8045ede4bd6a16019b5284fce37d6afb15a4af58adce6a4d80f7ec07a",
    "19a040876f7f40d8d0f69f7982ed456d|gg-two_loop_born-0": "561f6fd6efeffbd5c381907d98d5852324b42ba2dade609104ad5390f0be3ee8",
    "253e9732ae57e35e3b03e64e2c4f4e03|gg-two_loop_born-0": "b2d15c1e4ea7772e41d9a880a312ea5c5ec8e175ad935a384366770d3d02d56f",
}
EV = "archived"
CH = ("mu2=1|exp", "mu2=1|raw", "mu=mt|exp", "mu=mt|raw")
PARTS = ("graph", "metric", "longitudinal")
ORD = (-4, -3, -2, -1, 0)
MT = 173.3
EG = 0.5772156649015329
TOL_REL = 1e-13
MAX_U_OVER_M = 8.6e-8
MAX_REV_PROD = 5.7e-13
MAX_U_REV = 5.7e-11
MAX_ANCHOR = 1.65e-13       # review: 1.628e-13 (quoted as 1.6e-13)
MAX_D0468_D3S = 0.0045      # review: 0.00435 (quoted as 0.004)
MAX_NUM_DEV = 1.2e-12
README_STATEMENTS = [
    "archived only", "1 TeV", "release-with-label", "precision upgrade", "184bb9f", "supersedes", "(stable_id, cell)",
    "8 new graphs", "python3 -B verify.py", "graph = metric + longitudinal", "540/540", "180/180", "60/60",
]

# ---------------------------------------------------------------- privacy digests (sha256 of lower-case tokens / path roots)
# user, machine, cluster and scheduler words, run labels, login words, quota-receipt digest prefixes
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


CANARY = "canary" + sha_s("gg-wp5-x9e7ebc6e72-3hosts-canary")[:10]   # not private; banned below so the privacy controls need no private word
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
class Ctx:
    def __init__(self):
        self.files = {}
        for p in sorted(HERE.rglob("*")):
            if p.is_file() and "__pycache__" not in p.parts:
                self.files[str(p.relative_to(HERE))] = p.read_bytes()
        self.res = json.loads(self.files["results.json"]) if "results.json" in self.files else {}
        self.extra = {}
        self.public = load_public()

    def graphs(self):
        return self.res.get("graphs", [])

    def by_key(self):
        return {g["key"]: g for g in self.graphs()}


def load_public():
    """released D0468 values and mu=mt allowances of benchmarks/gg-wp5-withheld-10-graphs, pinned by its MANIFEST (None if absent)"""
    man = PUBLIC_DIR / "MANIFEST.sha256"
    if not man.is_file():
        return None
    out = {"manifest_ok": sha(man.read_bytes()) == PUBLIC_MANIFEST_SHA, "files_ok": True}
    listed = dict(reversed(x.split("  ", 1)) for x in man.read_text().splitlines() if x.strip())
    data = {}
    for rel in ("fixtures/release-values.json.gz", "fixtures/mu-mt-transport-audit.json.gz"):
        p = PUBLIC_DIR / rel
        if not p.is_file():
            out["files_ok"] = False
            return out
        b = p.read_bytes()
        if listed.get(rel) != sha(b):
            out["files_ok"] = False
        data[rel] = json.loads(gzip.decompress(b))
    out["entry"] = data["fixtures/release-values.json.gz"]["graphs"].get(PUBLIC_KEY)
    out["audit"] = data["fixtures/mu-mt-transport-audit.json.gz"]["graphs"].get(PUBLIC_KEY)
    return out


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
RHO = {b: [[float(x) for x in pdiv_series([6 * x for x in pmul(nx, C_Q[1])], pmul(dx, C_Q[0]))] for nx, dx in C_X[b]] for b in C_X}


def mul(s, t):
    return {n: sum(t[k] * s.get(n - k, 0) for k in range(0, n + 5) if k < len(t)) for n in ORD}


def fmt2(x):
    return float("%.2g" % x)


def same(label_numbers, values):
    """numbers quoted in a label equal the field values rounded to 2 (or 1) significant digits"""
    return len(label_numbers) == len(values) and all(float(a) in (fmt2(b), float("%.1g" % b)) for a, b in zip(label_numbers, values))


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
    if ctx.res.get("inputs") != INPUTS:
        bad.append("inputs differ from the pinned records")
    if ctx.res.get("schema") != "gg-wp5-x9e7ebc6e72-3hosts/1":
        bad.append("schema")
    ev = ctx.res.get("event", {})
    if ev.get("name") != EV or ev.get("m_t_GeV") != MT or ev.get("sqrt_s_GeV") != 500.0 or "1 TeV" not in ev.get("coverage", ""):
        bad.append("event")
    res(out, "pins", bad, 3, {"producer_record_file_sha256": INPUTS["producer_record"]["file_sha256"],
                              "independent_review_file_sha256": INPUTS["independent_review"]["file_sha256"]})


def check_inventory(ctx, out):
    bad = []
    gs = ctx.graphs()
    keys = [g.get("key") for g in gs]
    sids = [g.get("stable_id") for g in gs]
    if len(gs) != 9:
        bad.append("graph count %d != 9" % len(gs))
    if len(set(keys)) != len(keys):
        bad.append("duplicate (stable_id, cell) key")
    if len(set(sids)) != len(sids):
        bad.append("duplicate stable_id")
    if sorted(set(keys)) != sorted(KEYS):
        bad.append("key set differs from the expected 9")
    exp = {"%s|%s" % (s, c): (n, s, c, h, b, r) for n, s, c, h, b, r in EXPECTED}
    for g in gs:
        e = exp.get(g.get("key"))
        if e is None:
            continue
        n, s, c, h, b, r = e
        got = (g.get("graph"), g.get("stable_id"), g.get("cell"), g.get("host"), g.get("bubble"), g.get("package_role"))
        if got != e:
            bad.append((n, "identity", got))
        if g.get("key") != "%s|%s" % (g.get("stable_id"), g.get("cell")) or CELL.get(g.get("bubble")) != g.get("cell"):
            bad.append((n, "key or cell from bubble"))
        if g.get("n_l_power") != NL.get(b) or g.get("event") != EV or len(str(g.get("stable_id"))) != 32:
            bad.append((n, "n_l, event or stable_id form"))
        if g.get("decision") != "release-with-label":
            bad.append((n, "decision " + str(g.get("decision"))))
        if g.get("package_role_review_verbatim") != ROLE_VERBATIM.get(g.get("package_role")):
            bad.append((n, "package_role vs review"))
        if g.get("already_public") != (g.get("package_role") == "precision_upgrade"):
            bad.append((n, "already_public"))
        if (g.get("package_role") == "precision_upgrade") != ("supersedes" in g):
            bad.append((n, "supersedes"))
    roles = [g.get("package_role") for g in gs]
    new = [g for g in gs if g.get("package_role") == "new_graph"]
    by_cell = {}
    for g in new:
        by_cell[g.get("cell")] = by_cell.get(g.get("cell"), 0) + 1
    if roles.count("new_graph") != 8 or roles.count("precision_upgrade") != 1:
        bad.append("roles: %d new_graph, %d precision_upgrade" % (roles.count("new_graph"), roles.count("precision_upgrade")))
    up = [g for g in gs if g.get("package_role") == "precision_upgrade"]
    if [g.get("graph") for g in up] != ["D0468"] or up[0].get("supersedes", {}).get("commit") != "184bb9f":
        bad.append("the precision upgrade must be D0468 superseding 184bb9f")
    s = ctx.res.get("summary", {})
    if (s.get("graphs"), s.get("new_graphs"), s.get("precision_upgrades"), s.get("withheld")) != (len(gs), len(new), len(up), 0) or \
            s.get("release_table_counts") != {"release": 0, "release-with-label": 9, "withhold": 0} or \
            s.get("new_graphs_by_cell") != {"gg-two_loop_born-1": 2, "gg-two_loop_born-0": 6} or by_cell != s.get("new_graphs_by_cell"):
        bad.append("summary counts")
    res(out, "inventory", bad, len(gs), {"graphs": len(gs), "new_graph": roles.count("new_graph"), "precision_upgrade": roles.count("precision_upgrade"),
        "new_by_cell": by_cell, "withheld": 0, "rule": "key = stable_id|cell; 9 keys exactly, unique; all release-with-label"})


def check_central_values(ctx, out):
    bad = []
    for g in ctx.graphs():
        if sha(canon(g.get("charts"))) != ENTRY_SHA.get(g.get("key")):
            bad.append((g.get("graph"), "charts sha256"))
    res(out, "central_values", bad, len(ctx.graphs()), {"rule": "sha256 of each graph's canonical charts equals the pinned producer-record digest"})


def check_structure(ctx, out):
    bad = []
    for g in ctx.graphs():
        C = g.get("charts", {})
        if sorted(C) != sorted(EV + "|" + c for c in CH):
            bad.append((g["graph"], "charts"))
            continue
        ums, ok = [], True
        for c in CH:
            chart = C[EV + "|" + c]
            if sorted(chart) != sorted(PARTS):
                bad.append((g["graph"], c, "parts"))
                ok = False
                continue
            for p in PARTS:
                e = chart[p]
                if sorted(e) != ["U_abs", "U_over_M", "u_abs", "value"] or sorted(e["value"]) != sorted(str(n) for n in ORD) \
                        or sorted(e["u_abs"]) != sorted(str(n) for n in ORD):
                    bad.append((g["graph"], c, p, "fields or orders"))
                    ok = False
                    continue
                if not all(math.isfinite(x) for n in ORD for x in e["value"][str(n)] + [e["u_abs"][str(n)]]) or min(e["u_abs"].values()) < 0:
                    bad.append((g["graph"], c, p, "finite"))
                if e["U_abs"] != max(e["u_abs"].values()):
                    bad.append((g["graph"], c, p, "U_abs"))
                if abs(e["U_over_M"] - e["U_abs"] / g["M"]) > 1e-15 * e["U_over_M"]:
                    bad.append((g["graph"], c, p, "U_over_M"))
                ums.append(e["U_over_M"])
        if not ok:
            continue
        M = max(abs(cx(C[EV + "|" + c]["graph"]["value"][str(n)])) for c in ("mu2=1|raw", "mu2=1|exp") for n in ORD)
        if M != g["M"] or g["max_U_over_M"] != max(ums):
            bad.append((g["graph"], "M or max_U_over_M"))
    res(out, "structure", bad, len(ctx.graphs()) * 12, {"rule": "4 charts x 3 parts x eps^-4..eps^0 finite; U_abs = max u_abs; U_over_M = U_abs/M; "
        "M = max |graph| over mu2=1 charts; max_U_over_M = max U_over_M"})


def check_sum_and_zeros(ctx, out):
    bad, ws, wz, n = [], 0.0, 0.0, 0
    for g in ctx.graphs():
        M = g["M"]
        for c in CH:
            s = {p: ser(g["charts"][EV + "|" + c][p]) for p in PARTS}
            r = max(abs(s["graph"][k] - s["metric"][k] - s["longitudinal"][k]) for k in ORD) / M
            z = max(max(abs(s[p][-4]) for p in PARTS), abs(s["longitudinal"][-3])) / M
            ws, wz, n = max(ws, r), max(wz, z), n + 1
            if r > TOL_REL:
                bad.append((g["graph"], c, "graph != metric + longitudinal", r))
            if z > TOL_REL:
                bad.append((g["graph"], c, "structural zero", z))
    res(out, "sum_and_zeros", bad, n, {"worst_graph_minus_parts_over_M": ws, "worst_structural_zero_over_M": wz, "tolerance_over_M": TOL_REL,
        "rule": "graph = metric + longitudinal; eps^-4 (all parts) and longitudinal eps^-3 vanish"})


def check_chart_transport(ctx, out):
    bad, worst, at, n = [], 0.0, None, 0
    L2, G2 = 2 * math.log(MT ** 2), 2 * EG
    maps = (("mu2=1|raw", "mu2=1|exp", G2), ("mu2=1|raw", "mu=mt|raw", L2), ("mu2=1|raw", "mu=mt|exp", L2 + G2),
            ("mu=mt|raw", "mu=mt|exp", G2), ("mu=mt|exp", "mu2=1|raw", -(L2 + G2)), ("mu2=1|exp", "mu=mt|exp", L2))
    for g in ctx.graphs():
        C = g["charts"]
        for a, b, lam in maps:
            for p in PARTS:
                t, tg = transport(ser(C[EV + "|" + a][p]), lam), ser(C[EV + "|" + b][p])
                r = max(abs(t[k] - tg[k]) for k in ORD) / g["M"]
                n += 1
                if r > worst:
                    worst, at = r, [g["graph"], a + " -> " + b, p]
                if r > TOL_REL:
                    bad.append((g["graph"], a + " -> " + b, p, r))
    res(out, "chart_transport", bad, n, {"worst_over_M": worst, "at": at, "tolerance_over_M": TOL_REL, "m_t_GeV": MT,
        "rule": "exp chart = exp(2 gamma_E eps) x raw; mu=mt chart = (m_t^2)^(2 eps) x mu2=1 chart; both directions"})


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
                qc, xc = q["charts"][EV + "|" + c], x["charts"][EV + "|" + c]
                pm, pl = mul(ser(qc["metric"]), rg), mul(ser(qc["longitudinal"]), rl)
                for p, pred in (("metric", pm), ("longitudinal", pl), ("graph", {k: pm[k] + pl[k] for k in ORD})):
                    tg = ser(xc[p])
                    S = max(abs(tg[k]) for k in ORD)
                    r = max(abs(pred[k] - tg[k]) for k in ORD) / S
                    n += 1
                    if r > worst:
                        worst, at = r, [x["graph"], c, p]
                    if r > TOL_REL:
                        bad.append((x["graph"], c, p, r))
    res(out, "partner_relation", bad, n, {"worst_over_chart_part_max": worst, "at": at, "tolerance": TOL_REL, "host_groups": groups,
        "rho": {b: {"rho_g": RHO[b][0][:4], "rho_L": RHO[b][1][:4]} for b in RHO},
        "coefficients": "rho_X = (C_A/T_F) c_X/c, c = -2(D-2)/(D-1); gluon c_g = (6D-5)/(4(D-1)), c_L = (7D-6)/(4(D-1)); "
                        "ghost c_g = 1/(4(D-1)), c_L = -(D-2)/(4(D-1)); D = 4 - 2 eps"})


ARCH_LABEL = "event: archived only (sqrt(s) = 500 GeV, m_t = 173.3 GeV); the authors1tev (1 TeV) event was not computed"
ZERO_LABEL = ("structural zeros: eps^-4 (all parts) and longitudinal eps^-3 vanish (review |long eps^-3|/M <= 2e-15); treat as exact zeros")
UNC_RE = re.compile(r"^uncertainty: shipped U = producer per-order u_abs \(max U/M = ([0-9.e+-]+)\), conservative: independent pure-Rust review "
                    r"agrees to max \|rev-prod\|/M = ([0-9.e+-]+) \(review max U/M = ([0-9.e+-]+)\)$")
UPG_RE = re.compile(r"^precision upgrade, not a new graph: supersedes the reduced-precision public values released in 184bb9f \(public max U/M = "
                    r"([0-9.e+-]+) -> ([0-9.e+-]+)\); agreement with the released values 60/60 within 3 sqrt\(U_rev\^2 \+ u_pub\^2\), worst "
                    r"d/3sigma = ([0-9.e+-]+)$")


def check_labels(ctx, out):
    bad = []
    for g in ctx.graphs():
        L = g.get("labels", [])
        if sha(canon(L)) != LABEL_SHA.get(g.get("key")):
            bad.append((g.get("graph"), "labels not the review's verbatim labels"))
        if ARCH_LABEL not in L or ZERO_LABEL not in L:
            bad.append((g.get("graph"), "archived-only or structural-zero label missing"))
        if g.get("review", {}).get("long_eps_m3_over_M_rev", 1) > 2e-15:
            bad.append((g.get("graph"), "structural-zero label bound"))
        u = [m for m in (UNC_RE.match(x) for x in L) if m]
        rv = g.get("review", {})
        if len(u) != 1 or not same(u[0].groups(), [g["max_U_over_M"], rv.get("worst_abs_rev_minus_prod_over_M", 0), rv.get("max_U_rev_over_M", 0)]):
            bad.append((g.get("graph"), "uncertainty label vs numbers"))
        up = [m for m in (UPG_RE.match(x) for x in L) if m]
        if g.get("package_role") == "precision_upgrade":
            sp = g.get("supersedes", {})
            if len(up) != 1 or not same(up[0].groups(), [sp.get("public_max_U_over_M", 0), g["max_U_over_M"],
                                                         sp.get("review_vs_public", {}).get("worst_d_over_3sqrt", 0)]):
                bad.append((g.get("graph"), "precision-upgrade label"))
            if len(L) != 4:
                bad.append((g.get("graph"), "label count"))
        elif up or len(L) != 3:
            bad.append((g.get("graph"), "a new graph carries exactly the 3 binding labels and no upgrade label"))
    res(out, "labels", bad, len(ctx.graphs()), {"rule": "binding labels verbatim (sha256 pinned); label numbers equal the graph's own fields"})


def check_precision(ctx, out):
    bad = []
    gs = ctx.graphs()
    s = ctx.res.get("summary", {})
    mu = max((g["max_U_over_M"] for g in gs), default=1)
    mrp = max((g["review"]["worst_abs_rev_minus_prod_over_M"] for g in gs), default=1)
    mur = max((g["review"]["max_U_rev_over_M"] for g in gs), default=1)
    if mu > MAX_U_OVER_M or s.get("max_U_prod_over_M") != mu:
        bad.append(("max U/M", mu, s.get("max_U_prod_over_M")))
    ra = s.get("review_agreement_targets", {})
    if mrp > MAX_REV_PROD or ra.get("worst_abs_rev_minus_prod_over_M") != mrp:
        bad.append(("review |rev-prod|/M", mrp, ra.get("worst_abs_rev_minus_prod_over_M")))
    if mur > MAX_U_REV or ra.get("max_U_rev_over_M") != mur:
        bad.append(("review U/M", mur))
    if (ra.get("entries"), ra.get("pass"), ra.get("producer_U_understated_entries")) != (540, 540, 0) or \
            sum(g["review"]["n_pass"] for g in gs) != 540 or sum(g["review"]["n"] for g in gs) != 540:
        bad.append("540/540 target entries")
    if ra.get("worst_d_over_3sqrt", 9) >= 1 or max((g["review"]["worst_d_over_3sqrt"] for g in gs), default=9) != ra.get("worst_d_over_3sqrt"):
        bad.append("worst d/3sigma")
    for g in gs:
        rv = g["review"]
        if rv["entry_gate"] != "60/60" or (rv["n"], rv["n_pass"]) != (60, 60) or rv["max_U_prod_over_M"] != g["max_U_over_M"] or \
                abs(rv["M_rev"] - g["M"]) > 1e-12 * g["M"]:
            bad.append((g["graph"], "review row"))
        pg = g.get("producer_gates", {})
        if pg.get("route_entries_within_3s1_3s2") != "60/60" or pg.get("gate_1e-4") is not True or pg.get("stretch_1e-6") is not True:
            bad.append((g["graph"], "producer gates"))
    an = s.get("anchor_D0487_host", {})
    if (an.get("entries"), an.get("pass"), an.get("vs_public_gg_wp5_third_order_9hosts")) != (180, 180, "180/180") or \
            an.get("worst_abs_rev_minus_prod_over_M", 1) > MAX_ANCHOR:
        bad.append("D0487 anchor 180/180")
    res(out, "precision", bad, len(gs) + 4, {"max_U_over_M": mu, "bound_U_over_M": MAX_U_OVER_M, "review_worst_abs_rev_minus_prod_over_M": mrp,
        "bound_rev_prod": MAX_REV_PROD, "review_max_U_rev_over_M": mur, "target_entries": "%s/%s" % (ra.get("pass"), ra.get("entries")),
        "anchor_D0487": "%s/%s, worst %s" % (an.get("pass"), an.get("entries"), an.get("worst_abs_rev_minus_prod_over_M"))})


def check_review_summary(ctx, out):
    bad = []
    s = ctx.res.get("summary", {})
    if s.get("verdict") != "PASS-WITH-FINDINGS" or not s.get("review_gates") or not all(s["review_gates"].values()):
        bad.append("verdict or gates")
    r = s.get("reduction_exact", {})
    if r.get("hosts") != ["D0459", "D0468", "D0487", "D0496"] or (r.get("laurent_mismatches"), r.get("map_mismatches"), r.get("pointwise_mismatches")) != (0, 0, 0):
        bad.append("exact reduction")
    nu = s.get("numerator_check", {})
    if nu.get("reference_ratio") != 0.5 or nu.get("max_rel_dev_from_reference", 1) > MAX_NUM_DEV or nu.get("hosts") != ["D0459", "D0468", "D0487", "D0496"]:
        bad.append("numerator check")
    nc = s.get("negative_controls_review", {})
    if len(nc) < 6 or not all(nc.values()):
        bad.append("review negative controls")
    for g in ctx.graphs():
        rv = g["review"]
        if (rv["numerator_host_check"], rv["reduction_exact_mismatches"], rv["negative_controls_host"]) != ("PASS", 0, "all detected (NC1-NC6)"):
            bad.append((g["graph"], "review row checks"))
    d = s.get("D0468_vs_184bb9f", {})
    if (d.get("entries"), d.get("within_3sqrt")) != (60, 60) or d.get("worst_d_over_3sqrt", 1) > MAX_D0468_D3S:
        bad.append("D0468 review vs 184bb9f")
    res(out, "review_summary", bad, 6, {"numerator_ratio": nu.get("reference_ratio"), "numerator_max_rel_dev": nu.get("max_rel_dev_from_reference"),
        "reduction_mismatches": [r.get("laurent_mismatches"), r.get("map_mismatches"), r.get("pointwise_mismatches")],
        "review_D0468_vs_184bb9f": "%s/%s, worst d/3sigma %s" % (d.get("within_3sqrt"), d.get("entries"), d.get("worst_d_over_3sqrt"))})


def check_d0468_public(ctx, out):
    pub = ctx.public
    if pub is None:
        res(out, "d0468_public", [], 0, {"present": False, "note": "benchmarks/gg-wp5-withheld-10-graphs not in this checkout: skipped"})
        return
    bad = []
    if not pub["manifest_ok"] or not pub["files_ok"] or not pub.get("entry") or not pub.get("audit"):
        bad.append("superseded package does not match its pinned MANIFEST")
        res(out, "d0468_public", bad, 0, {"present": True})
        return
    g = ctx.by_key().get(PUBLIC_KEY)
    if g is None:
        res(out, "d0468_public", ["D0468 missing"], 0, {"present": True})
        return
    P, A = pub["entry"], pub["audit"]
    n, ok, worst, at, wd = 0, 0, 0.0, None, 0.0
    for c in CH:
        for p in PARTS:
            for k in ORD:
                vn, vp = cx(g["charts"][EV + "|" + c][p]["value"][str(k)]), cx(P["charts"][EV + "|" + c][p]["value"][str(k)])
                un = g["charts"][EV + "|" + c][p]["u_abs"][str(k)]
                up = A[EV + "|" + c + "|" + p]["allowance_supported"][str(k)] if c.startswith("mu=mt") else P["charts"][EV + "|" + c][p]["u_abs"][str(k)]
                d, sig = abs(vn - vp), 3 * math.sqrt(un ** 2 + up ** 2)
                r = d / sig if sig > 0 else (0.0 if d == 0 else math.inf)
                n += 1
                ok += r <= 1
                wd = max(wd, d / g["M"])
                if r > worst:
                    worst, at = r, [c, p, k]
    if (n, ok) != (60, 60):
        bad.append("%d/%d within 3 sigma" % (ok, n))
    res(out, "d0468_public", bad, n, {"present": True, "within_3sqrt": "%d/%d" % (ok, n), "worst_d_over_3sqrt": worst, "at": at, "worst_d_over_M": wd,
        "public_max_U_over_M": P.get("max_U_over_M"), "new_max_U_over_M": g["max_U_over_M"],
        "rule": "|new - public| <= 3 sqrt(u_new^2 + u_pub^2) per entry; u_pub = allowance_supported on the mu=mt charts"})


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
    for n, s, c, h, b, r in EXPECTED:
        if s not in t or n not in t:
            bad.append(("README missing", n))
    for st in README_STATEMENTS:
        if st not in t:
            bad.append(("README missing statement", st))
    res(out, "readme", bad, len(EXPECTED) + len(README_STATEMENTS), {})


CHECKS = [check_manifest, check_pins, check_inventory, check_central_values, check_structure, check_sum_and_zeros, check_chart_transport,
          check_partner_relation, check_labels, check_precision, check_review_summary, check_d0468_public, check_privacy, check_readme]


def run_checks(ctx):
    out = {}
    for f in CHECKS:
        try:
            f(ctx, out)
        except Exception as e:   # a malformed input is a failure of that check, never a crash
            out[f.__name__[6:]] = {"pass": False, "compared": 0, "measured": {"failures": ["exception: %r" % (e,)]}}
    return out


# ============================================================================================ negative controls
def _g(ctx, name):
    return next(g for g in ctx.graphs() if g["graph"] == name)


def ctl_perturbed_value(ctx):
    v = _g(ctx, "D0459")["charts"][EV + "|mu2=1|raw"]["graph"]["value"]["0"]
    v[0] *= 1 + 1e-6


def ctl_flip_longitudinal(ctx):
    for c in CH:
        e = _g(ctx, "D0496")["charts"][EV + "|" + c]["longitudinal"]
        e["value"] = {k: [-x[0], -x[1]] for k, x in e["value"].items()}


def ctl_swap_ghost_gluon_rho(ctx):
    a, b = _g(ctx, "D0349"), _g(ctx, "D0827")
    a["bubble"], b["bubble"] = b["bubble"], a["bubble"]


def ctl_tamper_manifest(ctx):
    ctx.files["results.json"] = ctx.files["results.json"] + b"\n"


def ctl_bad_chart_transport(ctx):
    for p in PARTS:
        e = _g(ctx, "D0883")["charts"][EV + "|mu=mt|exp"][p]
        e["value"]["0"] = [e["value"]["0"][0] * (1 + 1e-8), e["value"]["0"][1]]


def ctl_duplicate_stable_id(ctx):
    ctx.res["graphs"].append(copy.deepcopy(_g(ctx, "D0459")))


def ctl_withheld_row(ctx):
    _g(ctx, "D0883")["decision"] = "withhold"


def ctl_upgrade_as_new_graph(ctx):
    g = _g(ctx, "D0468")
    g["package_role"], g["package_role_review_verbatim"], g["already_public"] = "new_graph", "new graph", False
    del g["supersedes"]


def ctl_drop_archived_label(ctx):
    _g(ctx, "D0357")["labels"].remove(ARCH_LABEL)


def ctl_upgrade_label_commit(ctx):
    L = _g(ctx, "D0468")["labels"]
    L[3] = L[3].replace("184bb9f", "0c3a188")


def ctl_inflate_u(ctx):
    g = _g(ctx, "D0349")
    e = g["charts"][EV + "|mu2=1|raw"]["graph"]
    e["u_abs"]["0"] = 1e-7 * g["M"]
    e["U_abs"] = max(e["u_abs"].values())
    e["U_over_M"] = e["U_abs"] / g["M"]
    g["max_U_over_M"] = g["review"]["max_U_prod_over_M"] = e["U_over_M"]
    ctx.res["summary"]["max_U_prod_over_M"] = e["U_over_M"]


def ctl_review_disagreement(ctx):
    _g(ctx, "D0385")["review"]["worst_abs_rev_minus_prod_over_M"] = 6e-13
    ctx.res["summary"]["review_agreement_targets"]["worst_abs_rev_minus_prod_over_M"] = 6e-13


def ctl_structural_zero(ctx):
    g = _g(ctx, "D0459")
    for c in CH:
        for p in ("longitudinal", "graph"):
            e = g["charts"][EV + "|" + c][p]["value"]["-3"]
            e[0] += 1e-12 * g["M"]


def ctl_cell_mismatch(ctx):
    g = _g(ctx, "D0496")
    g["cell"] = "gg-two_loop_born-0"
    g["key"] = g["stable_id"] + "|" + g["cell"]


def ctl_d0468_public_mismatch(ctx):
    if ctx.public and ctx.public.get("entry"):
        e = ctx.public["entry"]["charts"][EV + "|mu2=1|raw"]["graph"]["value"]["0"]
        e[0] += 1e-3 * ctx.public["entry"]["M"]   # public U/M is 8.4e-5: 1e-3 M is far outside 3 sigma


def ctl_numerator_ratio(ctx):
    ctx.res["summary"]["numerator_check"]["max_rel_dev_from_reference"] = 1e-9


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
    ("perturbed value (D0459 mu2=1|raw graph eps^0 x (1+1e-6))", ctl_perturbed_value, {"central_values", "structure", "sum_and_zeros", "chart_transport"}),
    ("flipped longitudinal sign (host D0496, all charts)", ctl_flip_longitudinal, {"central_values", "sum_and_zeros", "partner_relation"}),
    ("swapped ghost/gluon rho (D0349 <-> D0827 bubbles)", ctl_swap_ghost_gluon_rho, {"inventory", "partner_relation"}),
    ("tampered manifest (results.json bytes changed)", ctl_tamper_manifest, {"manifest"}),
    ("bad chart transport (D0883 mu=mt|exp eps^0 x (1+1e-8))", ctl_bad_chart_transport, {"central_values", "chart_transport", "partner_relation"}),
    ("duplicate stable_id (D0459 twice)", ctl_duplicate_stable_id, {"inventory", "partner_relation", "precision"}),
    ("withheld row (D0883 decision withhold)", ctl_withheld_row, {"inventory"}),
    ("D0468 relabelled as a new graph", ctl_upgrade_as_new_graph, {"inventory", "labels"}),
    ("archived-only label dropped (D0357)", ctl_drop_archived_label, {"labels"}),
    ("upgrade label names the wrong commit", ctl_upgrade_label_commit, {"labels"}),
    ("inflated U (D0349 U/M 1e-7 > 8.6e-8)", ctl_inflate_u, {"central_values", "labels", "precision"}),
    ("review disagreement 6e-13 > 5.7e-13 (D0385)", ctl_review_disagreement, {"labels", "precision"}),
    ("structural zero broken (D0459 longitudinal eps^-3 + 1e-12 M)", ctl_structural_zero, {"central_values", "sum_and_zeros", "chart_transport", "partner_relation"}),
    ("cell mismatch (D0496 in gg-two_loop_born-0)", ctl_cell_mismatch, {"inventory", "central_values", "labels"}),
    ("D0468 public values shifted by 1e-3 M", ctl_d0468_public_mismatch, {"d0468_public"}),
    ("numerator ratio deviation 1e-9", ctl_numerator_ratio, {"review_summary"}),
    ("private word (canary)", ctl_private_word, {"privacy"}),
    ("private path root (canary)", ctl_private_root, {"privacy"}),
    ("at-sign", ctl_at_sign, {"privacy"}),
    ("job-identifier-like number", ctl_job_number, {"privacy"}),
    ("doubled-letter label", ctl_two_letter_label, {"privacy"}),
]


def run_controls(base):
    out = []
    for name, f, must in CONTROLS:
        ctx = copy.deepcopy(base)
        if f is ctl_d0468_public_mismatch and not (ctx.public and ctx.public.get("entry")):
            out.append({"control": name, "applicable": False, "ok": True, "failed_checks": []})
            continue
        f(ctx)
        r = run_checks(ctx)
        failed = sorted(k for k, v in r.items() if not v["pass"])
        out.append({"control": name, "applicable": True, "must_fail": sorted(must), "failed_checks": failed, "ok": set(failed) == must})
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
