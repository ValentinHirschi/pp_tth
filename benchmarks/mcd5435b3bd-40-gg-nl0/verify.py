#!/usr/bin/env python3
"""Offline verifier for benchmarks/mcd5435b3bd-40-gg-nl0 (Python standard library only).

40 gg n_l^0 graphs of the two-loop integral family Mcd5435b3bd, cell gg-two_loop_born-0, archived 500 GeV event,
all released with label after an independent review. Keyed strictly by (stable_id, cell).

    python3 -B verify.py            run every check and negative control; verification_summary.json must regenerate byte for byte
    python3 -B verify.py --write    (re)write MANIFEST.sha256 and verification_summary.json (refuses if any check fails)

What is checked (standard library only, no network):
  * the 40 shipped exact rational coefficient files (gzipped, byte-identical to the producer files pinned by sha256) and
    the shipped bank (byte-identical copy of the 4 public bank50-amflow files, pinned by sha256);
  * exact Laurent expansion of every rational R_r(eps) (series division over Q) against the dumped Laurent coefficients;
  * exact re-contraction S_n = sum_r (R_r / m_t) x master_r over Q(i) for all 40 graphs, then 4 conventions x 5 orders
    (800 entries) against results.json to <= 1e-35 relative, the 4 convention transforms to <= 1e-50, the linear master
    bound, the published uncertainty rule and every quantitative label disclosure;
  * deleting the eps^3 orders of masters 00201111 and 01011111 from the bank shifts every entry by exactly 0;
  * identity: composite (stable_id, gg-two_loop_born-0) keys, the 3 cross-cell display-name clashes D0853, D0859, D0860,
    new_graph_count = 40, dashboard counts, 16 + 40 = 56/56 family closure;
  * labels verbatim (sha256), dispositions, catalogue rows, MANIFEST.sha256, privacy of every file (two scanners);
  * when the prior packages benchmarks/mcd5435b3bd-amflow-precision-upgrade and benchmarks/mcd5435b3bd-16-gg-nl1 sit next
    to this one: byte-exact bank match and 0 key overlap with the 16 gg-two_loop_born-1 graphs (reported on stdout only,
    so verification_summary.json is identical with and without them);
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

getcontext().prec = 90
HERE = os.path.dirname(os.path.abspath(__file__))
PKG = "benchmarks/mcd5435b3bd-40-gg-nl0"
CELL = "gg-two_loop_born-0"
OTHER_CELL = "gg-two_loop_born-1"
CHARTS = ["fam_id", "fam_beam", "fam_heavy", "fam_beam_heavy"]
CHART_OF = {"FamId": "fam_id", "FamBeam": "fam_beam", "FamHeavy": "fam_heavy", "FamBeamHeavy": "fam_beam_heavy"}
CONVS = ["raw|mu=m_t", "exp|mu=m_t", "raw|mu^2=1GeV^2", "exp|mu^2=1GeV^2"]
ORDERS = [-4, -3, -2, -1, 0]
M_T = Fr(3048725841497293, 17592186044416)          # binary64(173.3)
COMPAT = ["D1879", "D1890", "D1921", "D1932"]
NONZERO_M4 = ["D0817", "D0818", "D0836", "D0853", "D0859", "D0860", "D0878", "D0895"]
CLASHES = {"D0853": ("874c7461518379c8b72110d22ffe9a1d", "6e19b1dd1f84c14d29c63147c47b9530"),
           "D0859": ("078e33a5231d4906152393523a1a7973", "f7df72ad5b5ce5755304e8e4c8ed74d8"),
           "D0860": ("03f1b67272c6b7f876d315c5c630949d", "7cc9374e62b9a9279bb32334b03af3e2")}
EPS3_MASTERS = ("00201111", "01011111")
COUNTS_BEFORE, COUNTS_AFTER = [2188, 4482], [2228, 4482]
CELL_BEFORE, CELL_AFTER = [1332, 3313], [1372, 3313]
NEW = 40
DISPOSITIONS = {"release": 0, "release-with-label": 40, "withhold": 0}
MOVE = "not_started -> complete (release with label)"
PRIOR_BANK = "../mcd5435b3bd-amflow-precision-upgrade/bank50-amflow"
PRIOR_GG1 = "../mcd5435b3bd-16-gg-nl1/identity.json"

# ---------------------------------------------------------------- pinned inputs (sha256 only)
PIN_INPUTS = {
    "producer_milestone_file": "48a7674f5e510be0d2ac7c356c95db0068775f3b711e3f8e01285875845130b0",
    "producer_milestone_content": "2e911a8b22d8a4dc1cdc5f565b51719583cfd50631c9175a2ef3b1f51bf19b64",
    "review_milestone_file": "e0cc5fd9c72c1f2bf71e01e6ec1d1c826c0427685ef059a81c0e6974773e03f9",
    "review_milestone_content": "4f8c5ab1ad16010261d76a9918e3227e758a6c47bd7d2cceaf90b8ee196ac919",
    "producer_results": "a0dcb715d72668f3857eb3ebc42e532edf01ff0a530f8b080508df78f1adeeb2",
}
PIN_BANKS = {
    "fam_id": "26995fd88f871636695b0e65d9777f75fa739ad6029b9dbe649626d3983e2526",
    "fam_beam": "549c07d55a2f5cb9f9d09fe004fcc211a3f8dc5edae138de8ac7d7fbbbdaa090",
    "fam_heavy": "e17a029e43f7db972f95fe7baa22ea542dfc9540775a94ad9fe1799c6c69f6bf",
    "fam_beam_heavy": "61107be04b5b3420887dc23bd016c4a2907d561455cf40fe0c93a14b01694dcf",
}
# stable_id -> (display name in gg-two_loop_born-0, sha256 of the decompressed producer coefficient file)
PIN_GRAPHS = {
    "a527e232c3ba7358f6f16b02ae4f1b99": ("D0178", "b70e8a63690bd9de96e7eac2bd172f453d81dc75bb2bc69a7eb78b873952713b"),
    "3549633e980c4e226add49b0f9fd1abb": ("D0179", "07e0b1ffd887c9d988fb6219aa0936b071c470211c11287202af53907a9b09e2"),
    "90320f90b721a24807234adb24502729": ("D0180", "5313b7c23f1dbcf975b59b67a21108d4b3f101a1ebab0ca0fbc0de65327ab393"),
    "ee994183fdfd0f1267b1bea9ded2154b": ("D0181", "deb0c85b796aa9ee40a65828c1e6755712237b4500c8852b058d254ad4cabc69"),
    "433d6381112be342086ce0f464bcfc13": ("D0187", "573361227303a3ae64d7ae3438e922d7c8913d864426c46c657a20070c77299e"),
    "dfa01326c9c1a7b2f0a69f772deb80e3": ("D0193", "d4d295a0714988359f2c4e21030d80f5c71e4c37cedec74b251fac000eddca19"),
    "6f5130b1148649fe56c8cff8e81b37c3": ("D0201", "065054e9fcf31973ea8fc06b9224a1372b3231981cdaab2e149c11f4a9cfca7d"),
    "c8fd2b5f67a63e2e8697df13fe334ed3": ("D0204", "6863bef3c0b810f96faf01a755bcf3eb2231063238149e68223de389a4e85443"),
    "6fec95580431d15a6dbfaf02733b78cf": ("D0206", "a57dbc8d479f7d7faa53811f8f7ebb356f75516f0957575b095a59012ed17a09"),
    "295bbc04f3804364d672ea37a41191b1": ("D0207", "1d7fb224ce04ff1b8ee34ca2f9a1909bd755c85de269cf394d7eb3e27a9ba0f3"),
    "3e75ed3f7fb02b9afc911d52d7ca580f": ("D0208", "077b1ab105928b01514e1560e03ec0372e4b7061ae351bc84b43e5b92c218363"),
    "073c3de1f26511a41a6b3cf7066ea5f1": ("D0209", "591f55000d44ef57a95520e0c8de5125097e802a305bc7ca9d38676aad5c65a3"),
    "5b89b74ba54ba45c63b8460d2870e651": ("D0215", "c681301bdfd32618858268779492a36a9cf3026dfb0c04a561108e065c538a51"),
    "9a4288b8e25f809cdc35b06f2c6d6c91": ("D0221", "ac3f53a33f04b8341e01d781699f08aa29ad6ea658b314212524249e8aecd788"),
    "7f9a09898ba177b07e371d7af5a77d31": ("D0229", "cd01c5ce8ca85a86ec1f21d1cec7a00d1ab8e4bb04a11b6000076a7444da7550"),
    "5d6ad8200e8456f029121ce81a9d0071": ("D0232", "ffd2286e8d6385d0e9f0e0cefb15a7db5ea8e7f9ba3a633cafc37ff6b1d0c4da"),
    "5c9306a2683208f8bb31ad9d84e3be39": ("D0817", "7c04d744fc4c481a6a0aa0e8497415b3eccdc501e34da43a3b7a4cf50dcc56e5"),
    "02c628b5ca4d4bf27aa676cf5da4bedb": ("D0818", "fb691b2458fbe1970c1d53048ccbfb3758c544cef6c785bb4856fcb9bb9afffe"),
    "fb33f2e64dedeed48aea63b6cfa6a9cd": ("D0836", "7452e2a9633091202062e1ffc65da77bb1cba9efb3a426eec4de09b7bbee63fd"),
    "874c7461518379c8b72110d22ffe9a1d": ("D0853", "d507e6c3eae737ddbe672fda81db22ef1dba28ee52ad2ae5dbb66b1537cc1631"),
    "078e33a5231d4906152393523a1a7973": ("D0859", "237a060b6d9caba2191da79b389132b1896e02933520ba2f195341b2cf709e50"),
    "03f1b67272c6b7f876d315c5c630949d": ("D0860", "b1413d2b0ba6284c0ebd08ed0c20d55acc06d08c4e70b99c9bf04286b93fef2d"),
    "eb4818bfd18c92622b6e45f5b550e0f7": ("D0878", "cb6a2088485a0442d3c444895b59c14220aaea652e5c1b8865c54a3a1f69dfa5"),
    "a29560c99ef9701e737b0b4aa8fe4867": ("D0895", "eba7f2edd528d725b4fcc7ca04baadfde8ff68c26605243de987a5efe82e47a4"),
    "1e86aa48a275a3bdd41efc872dbb0cd6": ("D1864", "47209f13468171a768a3b486a9b24183ca0dfca0ff9cd1700a954fb835d51d03"),
    "d6aff2ded1dfd071a436a78669e1aa76": ("D1865", "809ec3ac3e6792f715e34f9ca8035bcf2d5ac4c0d941506d3d7367e658c3d821"),
    "8c2dce964958527f5d58b96258c9cc60": ("D1866", "b33f6e15ece8c75c2f43149c542cab1dd7be108b7e3f91ab1d5cc4c94359d490"),
    "e35668c0d65b39b3dedf7282315715e0": ("D1867", "442a7dd7085ae65492c7c588407e73814bb0adf2b39bcc5c7e8e6b0f73a64250"),
    "fdabd9ca351a079d6dd85f2107a3dd06": ("D1873", "694038ee7b0dcbb0df29513563ed99baf49795da481b86c4d4c48b920deef283"),
    "59f4df2b7c84c847340cf7221c39cfb0": ("D1879", "68ed5c9653c2b33b998638f7869a47591d129d3789ff23d4d0a84aa9b49b8a85"),
    "50d5dfc06a264ba751242de734aebf70": ("D1887", "341177fed79561d176989873f41d70c5e2d00bae066f5b63721da8cd43622493"),
    "0f405e34780b68e9681f7a4642402312": ("D1890", "56d173118331bae0e518b5f6360410e7e3050e2ca0ea4953a14ad930cad1b1ed"),
    "8a2e55a40713060974b1d6b0cb0a58b2": ("D1906", "b4df7fe3be849748ae685edee17dc5639e3cad27a5983283343093d5f163d0cf"),
    "be1720db4e8e694d2236f0d8a4f99c42": ("D1907", "a43484f37b1fb2e91e00059c74784e4f294b793564e766f6a561d5b480782349"),
    "7f5a10aa98ae723b11d54d2e3e46ec6c": ("D1908", "212c1dfe16901b67204f4e3cec37d3768f49f190220face9b93d3a9de8d8cb67"),
    "7577b544d07324cf1104c7858734843c": ("D1909", "823ccec341100d30c120c93fdb3af45b811e92507384714898e00a2447888013"),
    "2d9215e15e3df8a9642e34829b8c3002": ("D1915", "c982fbd9da3a0317bfdaf2db0aa6e3e08afcf93820b9b6679fb81ff0e1788685"),
    "dd72864e3bf12983f3b77f7eddf8242c": ("D1921", "f5edc2e8b744eb55249a0a3f2623402365a493542a98ff0b394c9d47f580d299"),
    "4e0bbf6e7996932325db2da7a2caed0c": ("D1929", "7b8422a0eea9e4ea0adcafb4120f2b3602c4ed9fe3c05617cbea3475be37f0bf"),
    "fd046c9c47b48105b45ff554f216acae": ("D1932", "082959ffb5de851c86d5e1d9e0ccdf9d69efe09b733ace18a20eb4511cc99504"),
}
# the 5 release labels of the independent review, verbatim (sha256 of the UTF-8 text, in order)
LABEL_SHA = [
    "a8c41fd11aa4d1fc01851c920a1c698f3229fbe06f646e6500914ca4006f3be9",
    "bfe3dac77fb76de12d232dc5ab762715bbb7aba2c06fc1e21fae278a2a49e852",
    "c9977007b78243515c795b937701be5699687732911bff74ed422c7ed5f23487",
    "d9ad57705793e2695ba7b21ab9a0b1b959d08331fa5eab37c6820c80259a28ff",
    "444d7abae619deeba5656c0b522e49ec3c05cbbe61fece10e88e75fd47d8a73a",
]
# systematics measured by the independent review only (they need private 400-bit and threshold-1e-40 runs); pinned here
REVIEWER_ATTESTED = {
    "transport_zero_threshold_1e-25_vs_1e-40_max_relative_shift": "8.563e-24",
    "transport_zero_threshold_worst_entry": {"graph": "D0860", "convention": "exp|mu=m_t", "order": -1},
    "transport_zero_threshold_max_over_u_pre": "0.545",
    "entries_where_threshold_shift_exceeds_u_pre": 0,
    "budgeted_in_u_pre": False,
    "floor_cover_of_threshold_systematic_min": "2.336e+08",
    "floor_cover_of_u_pre_plus_all_systematics_min": "1.6246e+04",
    "spurious_residual_on_exact_zero_eps_m4_at_threshold_1e-40_GeV-2": "1.100e-33",
}
# ---------------------------------------------------------------- hygiene digests (scanner 1)
BANNED_TOKEN_SHA = set([
    "054cb3e0cbb8a8f40cb895f050b3e6cf135bc2db0475e146f23242bd7daeb946",
    "06d503a2c267cbbaed8c69e6024d41f596aa6488c70e654c6ae19bf1e3f1c274",
    "07c76ed560bedbfa7f9942e1c55a61adeb5793492f31e0c4a520c113add75a5b",
    "10c7fb858a3a81d43f693c56fa640df1b1796d3fdc308bd5e9d2e3abb905cb94",
    "16fd5462d7a90a57aa9644ddaddc458d67b23e3e08001c7a0df33dc4120aec6d",
    "2ad53ccf115c74179aba5244d059c43ac81c8f49ac5ba157018bf1228aa97603",
    "2ca9126fd53aff231da777a562ad351b0186ab695cc5bd5ad4e8d04a1a43b542",
    "2cb0f6b927854cf9f971608598335a0d2aed17f4ad83acacb8426474ee85dd80",
    "2df962d37ee229c547fb4ebef038a1eaecd0cd6f1c109746f4a9c1fa80329254",
    "2f115aa30561266bc5117e5c12d2f4ec1b238cee5fd8f102a91fe8b2fb63c5e0",
    "35b5b4cea1f329d9716d48781aede7c38ae4efca52e61030672adf6ef8ed93cd",
    "3dd6928ab68e4d654247a47b0d4dda6cffb307314df6f06fb794d861f834d666",
    "44233d3b357ece52de75ac3e8ca3fd00af8fabb62b213cb1a4f4aedeeccaa654",
    "475205a033b000a55a46f33afa3b5c151168c6ce414bdf9478ff2f97788e37a7",
    "530ba61cb91092870520bfb351babcf75eb3dc7640f166f103540d9f3aa1adbf",
    "55947ba23531728b269ca3db67f8aaf30cb52d65648b33a4740a39c7a6f2782e",
    "57a4674dc1e772291c45d703d128ad13011e4dd769b1a756fea107431072de8a",
    "5cae769aa4ea01b6cab047a77f708020b4aa68536114491329dd1f3ceb403669",
    "5e7d6d6870a1281316eaf0e9694a9fc811747c992b923ba36de7c47a45bb9c59",
    "6081c4b328d136629bde46182536c0ea49534168b149e40fabd62c1cb113589b",
    "62a19ed7c96c4a0d65434458c900a87fe9994b629166235007a1bd5af63ae850",
    "6bbacce6d386bcfc93dd0722620891762f107b46147892cc5be08c953131c0d7",
    "6bd9bc0ccb08cdedb54cc3a4caf6404297aec10d7bd312cc980c78077a87bf5e",
    "7063dece7cccf374d9fa1ee30ff23300fa42477e064e69be7bb6d01c0cfff682",
    "717ddc2fd68c151949e471cf8d9c5040fbaa01c266b904fc8272585c036951f6",
    "74fd3f1c70b533c9dfd57d7d85243c2da09f29df18e9b6f68b9d8dee36a277ef",
    "7d8f4efd71c08133a8c332b4dd3c9bbe0dc7cf9ec55351eb2cd9536ffb7dee8f",
    "7ec5503b4872b25b129726ea0bf10296891e06f16a02475edfa5a443bec5b0f9",
    "80332007feae7b78d14cb58d15fe5c1c7adaa1103a2fdda012e54bc8526c0da8",
    "8dd50c6951151d7362a78a768dc7a325e44533e8c2d32dbc5e1dc9afaa9262d2",
    "94ec70aa889585c42da69bb40f73e01187b9eeed6eb78ee20e6f2c033583203c",
    "9822f98a7c35610041ccc27ef502ee91670d773bb020a4b4cf2e8229c26fb89a",
    "9af211329b2fc82e5efe906062c730082819b23fe8394bc435e0b1bf0458eb54",
    "9e343bcfba4cb6b971aa00376a9aa443d1a3c0487a73a4311d87163a9addf492",
    "a4b818a41f73a5fa8c27acb2bb2fb95a906cdb2d6e5a7b3e17453be1a2d7f2aa",
    "aae4a1510591e53df0352a34b5b7090d39d59918f9a4ce62f4c6744fe3dda007",
    "adfb8672f9f5235bcc3cf9ef76444d6baf0cc612da881ff38d7367bec1e4c4ac",
    "b2183bba2a811a948fe1caac63f0923da822e7cc9e67824e189c2571f4a37f39",
    "b7e0487d11349b0b42c91c37a2888565393bdc103e12578caf499dcb082f70ff",
    "bd7f9b655cbdc8555abd17e1b065518335cf5ae817119d5099dfdc216203bd14",
    "bed0395a9dd81fd91bcea1a166febe73e421db15c8d43888e3091581831e1826",
    "bfb301b26ca5590c4cd741bea37c36d5b4e5fb92dc4880e8c89448bf82b2b94c",
    "c1122c588e9dfb7bbf72185c2c46ef2215a6c7a94c490e7b3f6b177acb9abedc",
    "c52ea77018bc3c2802595c69bdc4f9dd3465fc0802662fbc2e25c92d57c9522f",
    "caea77cb1b0ed766ad1bd9c2fea6e7474c41fadd16e4cc3d27599a043e2f7139",
    "d48657d89f5c4f8ab15d1435abcc9aede378938a966f6d50e7df7160f2e674b6",
    "d91055197a09a9625f14694092965b96031160609a42bc12fb54a4985c0ea2fa",
    "dbd86c4b97244f24f8adff17b395ac0038e4bc7bc4bedfc9b45c6b7f0eacb554",
    "df8dc6705f82c73481db1f2801d78dba2c61bb0f1ca181820558894da8ee7dde",
    "e3753d4eaca0dc02e794515bdc1525ab5d49c830bfa1560cd94d144771b2ac4a",
    "e3cd4a8c6bc8f05d33f55d056c4304736aaedbc1dbb3d7e63d4f6c76a720d89d",
    "e75394d5816117740ee35febddd70f72865164b414572efe359badf615f03293",
    "e8f65d6b8c740809ade63df210949f0b1ae44688afcae216a6510da9eb1972d0",
    "f0020903c8e32cfb56d1e4877b1e5e19e2bb129c54ad28f47d4155550ff4ff66",
    "f14cf9b862c9f0dc4f85d607dd0c97b3a987fe1e6b217167344a92f71852c1f0",
    "f43e729cf64e396cfd06d642f1f51cb77ce3f160ead4137819f831d947a163be",
    "f54933ace0e4d98046b480f9d89d972bbbb1d05a6c94d8ac2be386362cd35dc5",
    "f72ae0c9ef66c9b28790fadd7e6725ab38a5c5d59470f286ff0720eecf36ae00",
    "f9ec3d440f2ad29fabb699ed1e6ac9310bf9ba943abb541035ca32baa97f651e",
    "fe50a84ef6d931ba4d3b5a036db15cb480a63ced840f5678218863302827e178",
    "fe57791e8c548a58daefe5bf00867fbe53c09ea650379458378fd56de2ca1122",
])       # user, host, cluster and batch-system words, run labels, batch numbers, a control canary
BANNED_ROOT_SHA = set([
    "49a25f9feefaffecad0fcd30c50dc9331cff8b55ece53def6285c09e17e6f5d7",
    "4ea140588150773ce3aace786aeef7f4049ce100fa649c94fbbddb960f1da942",
    "5a9cb6b54ea56d52a69891af8c21afb73d3841611bbabb5d7c61312d81e6e041",
    "92a5dc04bd6f9fb8f29f8066fed8a5c1e81bc59ad48a11283b63736867e4f2a8",
    "a4d26868017c0ccffe2efe50944ef4211834660cca834c6e9f86dec6a88246fa",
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


CANARY = sha_s("mcd5435b3bd-canary")[:12]   # not private; its digest is in BANNED_TOKEN_SHA so the word control runs without a private word
CACHE = {}


# ============================================================================================ context
def load_files(base=HERE):
    out = {}
    for root, dirs, files in os.walk(base):
        dirs[:] = sorted(d for d in dirs if d != "__pycache__" and not d.startswith("."))
        for f in sorted(files):
            if f.endswith(".pyc"):
                continue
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

    def set_json(self, rel, obj, compact=False):
        text = (json.dumps(obj, indent=None if compact else 1, ensure_ascii=False) + "\n").encode()
        self.files[rel] = gzip.compress(text, 9, mtime=0) if rel.endswith(".gz") else text
        self._cache.pop(rel, None)

    def text(self, rel):
        return self.raw(rel).decode()

    def results(self):
        return self.json("results.json")

    def graphs(self):
        return {g["key"]["stable_id"]: g for g in self.results()["graphs"]}

    def coef_rel(self, sid):
        return "fixtures/coefficients/%s.json.gz" % sid

    def coef_raw(self, sid):
        return self.raw(self.coef_rel(sid))

    def bank_texts(self):
        return self.json("fixtures/masters-bank.json.gz")["files"]


def fresh(ctx):
    return Ctx(ctx)


# ============================================================================================ constants
def dec(fr):
    return Dec(fr.numerator) / Dec(fr.denominator)


def atan_inv(n):
    x, n2, s, k = Dec(1) / n, n * n, Dec(0), 0
    term = x
    while True:
        t = term / (2 * k + 1)
        if t == 0 or abs(t) < Dec(10) ** -(getcontext().prec + 5):
            break
        s += t if k % 2 == 0 else -t
        term /= n2
        k += 1
    return s


def pi_dec():
    return 16 * atan_inv(5) - 4 * atan_inv(239)


def gamma_dec():
    # Brent-McMillan: gamma = U/V - ln n with exponentially small error e^(-4n)
    n = 60
    a = -Dec(n).ln()
    b = Dec(1)
    u, v = a, b
    k = 1
    eps = Dec(10) ** -(getcontext().prec + 5)
    while True:
        b = b * n * n / (k * k)
        a = (a * n * n / k + b) / k
        u += a
        v += b
        if abs(a) < eps * abs(u) and abs(b) < eps * abs(v):
            break
        k += 1
    return u / v


PI = pi_dec()
GAMMA = gamma_dec()
L_MU = -4 * dec(M_T).ln()                                  # 2 ln(1/m_t^2)
SCALE = Dec(2) / ((16 * PI * PI) ** 2 * dec(M_T))          # 2 / [(16 pi^2)^2 m_t]
CONV_C = {"raw|mu=m_t": Dec(0), "exp|mu=m_t": 2 * GAMMA, "raw|mu^2=1GeV^2": L_MU, "exp|mu^2=1GeV^2": 2 * GAMMA + L_MU}


def rel(a, b):
    a, b = Dec(a), Dec(b)
    if b == 0:
        return Dec(0) if a == 0 else Dec("Infinity")
    return abs(a - b) / abs(b)


def fmt(x, n=4):
    return "%.*e" % (n, float(x))


# ============================================================================================ physics
def series_div(num, den, upto):
    """exact Laurent coefficients {o: Fr} of num(eps)/den(eps) (ascending lists) for orders <= upto"""
    num = [Fr(x) for x in num]
    den = [Fr(x) for x in den]
    while num and num[-1] == 0:
        num.pop()
    if not num:
        return {}
    vn = next(i for i, x in enumerate(num) if x != 0)
    vd = next(i for i, x in enumerate(den) if x != 0)
    nu, de = num[vn:], den[vd:]
    low = vn - vd
    q = []
    for i in range(upto - low + 1):
        s = nu[i] if i < len(nu) else Fr(0)
        for k in range(1, min(i, len(de) - 1) + 1):
            s -= de[k] * q[i - k]
        q.append(s / de[0])
    return {low + i: q[i] for i in range(len(q))}


HI = 3      # highest coefficient order any entry eps^-4..eps^0 can need: -kmin <= 3 for every master of the bank


def coefficients(ctx, sid):
    """parsed coefficient file: rows with the dumped Laurent (exact) and the result of the exact re-expansion"""
    raw = ctx.coef_raw(sid)
    key = ("coef", sha(raw))
    if key not in CACHE:
        d = json.loads(raw.decode())
        rows, bad = [], []
        for r in d["rows"]:
            dumped = {int(x[0]): (Fr(x[1]), Fr(x[2])) for x in r["laurent_R_through_eps^-kmin"]}
            re_ = series_div(r["R_re"]["numerator"], r["R_re"]["denominator"], HI) if r["R_re"]["numerator"] else {}
            im_ = series_div(r["R_im"]["numerator"], r["R_im"]["denominator"], HI) if r["R_im"]["numerator"] else {}
            exp_ = {o: (re_.get(o, Fr(0)), im_.get(o, Fr(0))) for o in set(re_) | set(im_)}
            exp_ = {o: v for o, v in exp_.items() if v != (0, 0)}
            if r["R_re"]["numerator"] and any(Fr(x) != 0 for x in r["R_re"]["numerator"]):
                bad.append("R_re nonzero row %d" % r["row"])
            rows.append({"row": r["row"], "word": r["master_word"], "laurent": exp_, "dumped": dumped})
        CACHE[key] = {"id": d["id"], "graph": d["graph"], "chart": CHART_OF.get(d["chart"], d["chart"]),
                      "all_real_parts_zero": d["all_real_parts_zero"], "rows": rows, "bad": bad}
    return CACHE[key]


def parse_bank_text(text, drop=()):
    key = ("bank", sha_s(text), tuple(drop))
    if key not in CACHE:
        b = json.loads(text)
        out = []
        for m in b["masters"]:
            g = {o["k"]: (Fr(o["re"]), Fr(o["im"])) for o in m["orders"]}
            e = {o["k"]: Fr(repr(o["err"])) for o in m["orders"]}
            for w, k in drop:
                if m["word"] == w:
                    g.pop(k, None)
                    e.pop(k, None)
            out.append({"word": m["word"], "g": g, "err": e, "kmin": min(g), "kmax": max(g)})
        CACHE[key] = {"chart": b["chart"], "masters": out}
    return CACHE[key]


def bank(ctx, chart, drop=()):
    return parse_bank_text(ctx.bank_texts()["Mcd5435b3bd-%s.json" % chart], drop)


def contract(ctx, sid, drop=()):
    """exact S_n (raw, mu = m_t) over Q(i), the linear master bound (Decimal, before the scale factor), diagnostics"""
    cf = coefficients(ctx, sid)
    text = ctx.bank_texts()["Mcd5435b3bd-%s.json" % cf["chart"]]
    key = ("S", sha(ctx.coef_raw(sid)), sha_s(text), tuple(drop))
    if key in CACHE:
        return CACHE[key]
    masters = parse_bank_text(text, drop)["masters"]
    rows = []
    word_bad = []
    for r in cf["rows"]:
        m = masters[r["row"] - 1]
        if m["word"] != r["word"]:
            word_bad.append(r["row"])
        rows.append((m, {o: (c[0] / M_T, c[1] / M_T) for o, c in r["laurent"].items() if c != (0, 0)}, HI))
    nmin = min([-4] + [min(l) + m["kmin"] for m, l, _ in rows if l])
    S = {n: [Fr(0), Fr(0)] for n in range(nmin, 1)}
    Bd = {n: Dec(0) for n in range(nmin, 1)}
    missing, used = 0, {}
    short = 0
    for m, lau, hi in rows:
        if lau and hi < -m["kmin"]:
            short += 1                        # the dumped expansion must reach eps^(-kmin) for S_0
        for o, (cr, ci) in lau.items():
            ca = (dec(cr) ** 2 + dec(ci) ** 2).sqrt()
            for n in range(nmin, 1):
                k = n - o
                if k < m["kmin"]:
                    continue
                if k > m["kmax"] or k not in m["g"]:
                    missing += 1
                    continue
                gr, gi = m["g"][k]
                S[n][0] += cr * gr - ci * gi
                S[n][1] += cr * gi + ci * gr
                Bd[n] += ca * dec(m["err"][k])
                used[m["word"]] = max(used.get(m["word"], -99), k)
    Sd = {n: (dec(S[n][0]), dec(S[n][1])) for n in S}
    out = {"S": S, "Sd": Sd, "B": Bd, "nmin": nmin, "missing": missing, "short": short, "word_bad": word_bad, "used": used}
    CACHE[key] = out
    return out


def exp_coeffs(c, nmax):
    out, t = [], Dec(1)
    for k in range(nmax + 1):
        out.append(t)
        t = t * c / (k + 1)
    return out


def variants(con, cvals=None):
    """value, second component and master bound per convention and order (Decimal, 90 digits)"""
    cvals = cvals or CONV_C
    S, Sd, B, nmin = con["S"], con["Sd"], con["B"], con["nmin"]
    out = {}
    for name in CONVS:
        f = exp_coeffs(cvals[name], -nmin)
        o = {}
        for n in range(nmin, 1):
            vr = sum((Sd[n - j][0] * f[j] for j in range(0, n - nmin + 1)), Dec(0))
            vi = sum((Sd[n - j][1] * f[j] for j in range(0, n - nmin + 1)), Dec(0))
            bnd = sum((B[n - j] * abs(f[j]) for j in range(0, n - nmin + 1)), Dec(0))
            exact0 = all(S[n - j][1] == 0 for j in range(0, n - nmin + 1))
            o[n] = {"re": vr, "im": vi, "value": SCALE * vi, "second": -SCALE * vr, "bound": SCALE * bnd, "exact_zero": exact0}
        out[name] = o
    return out


def compose(series, c, nmin):
    """exp(c eps) x series, series: {n: (re, im)} Decimal"""
    f = exp_coeffs(c, -nmin)
    return {n: (sum((series[n - j][0] * f[j] for j in range(0, n - nmin + 1)), Dec(0)),
                sum((series[n - j][1] * f[j] for j in range(0, n - nmin + 1)), Dec(0))) for n in range(nmin, 1)}


# ============================================================================================ checks
def check_manifest(ctx, out):
    lines = ctx.files["MANIFEST.sha256"].decode().splitlines()
    listed = {ln.split("  ", 1)[1]: ln.split("  ", 1)[0] for ln in lines if ln.strip()}
    files = set(ctx.files) - {"MANIFEST.sha256", "verification_summary.json"}
    mism = sorted(k for k, h in listed.items() if k in files and sha(ctx.files[k]) != h)
    unl, miss = sorted(files - set(listed)), sorted(set(listed) - files)
    man = ctx.json("manifest.json")
    bad = mism + ["unlisted " + x for x in unl] + ["missing " + x for x in miss]
    if man["inputs"] != PIN_INPUTS:
        bad.append("manifest.json input pins")
    if man["masters_bank_sha256_by_chart"] != PIN_BANKS:
        bad.append("manifest.json bank pins")
    mb = ctx.json("fixtures/masters-bank.json.gz")
    if mb["sha256_by_chart"] != PIN_BANKS or sorted(mb["files"]) != sorted("Mcd5435b3bd-%s.json" % c for c in CHARTS):
        bad.append("bank fixture pins")
    for c in CHARTS:
        if sha(mb["files"]["Mcd5435b3bd-%s.json" % c].encode()) != PIN_BANKS[c]:
            bad.append("bank text " + c)
    if man["coefficient_files_sha256"] != {s: v[1] for s, v in PIN_GRAPHS.items()}:
        bad.append("manifest.json coefficient pins")
    res_pins = {g["key"]["stable_id"]: g["coefficients"]["sha256_decompressed"] for g in ctx.results()["graphs"]}
    if res_pins != {s: v[1] for s, v in PIN_GRAPHS.items()}:
        bad.append("results.json coefficient pins")
    cbad = []
    for s, (_, h) in sorted(PIN_GRAPHS.items()):
        rel_ = ctx.coef_rel(s)
        if rel_ not in ctx.files or sha(ctx.coef_raw(s)) != h:
            cbad.append(s)
    bad += ["coefficient content " + s for s in cbad]
    out["manifest_and_pins"] = {"pass": not bad, "compared": len(listed) + len(PIN_INPUTS) + 3 * len(PIN_BANKS) + 3 * len(PIN_GRAPHS),
                                "measured": {"files_listed": len(listed), "input_pins": len(PIN_INPUTS), "bank_pins": len(PIN_BANKS),
                                             "coefficient_content_pins": len(PIN_GRAPHS), "failures": bad}}
    return bad


def check_identity(ctx, out):
    bad = []
    res, idn, man = ctx.results(), ctx.json("identity.json"), ctx.json("manifest.json")
    rt, cat = ctx.json("fixtures/release-table.json"), ctx.json("catalogue_entries.json")
    ref = {s: v[0] for s, v in PIN_GRAPHS.items()}
    sources = {"identity.json": [(g["stable_id"], g["cell"], g["display_name"]) for g in idn["graphs"]],
               "results.json": [(g["key"]["stable_id"], g["key"]["cell"], g["display_name"]) for g in res["graphs"]],
               "manifest.json": [(g["stable_id"], g["cell"], g["display_name"]) for g in man["graphs"]],
               "fixtures/release-table.json": [(g["stable_id"], g["cell"], g["display_name"]) for g in rt["graphs"]],
               "catalogue_entries.json": [(g["stable_id"], cat["dashboard_moves"]["cell"], g["display_name"]) for g in cat["dashboard_moves"]["graphs"]]}
    for src, keys in sources.items():
        if len(keys) != NEW or len(set((k[0], k[1]) for k in keys)) != NEW or len(set(k[0] for k in keys)) != NEW:
            bad.append(src + ": 40 unique (stable_id, cell) keys")
        if any(k[1] != CELL for k in keys):
            bad.append(src + ": cell")
        if {k[0]: k[2] for k in keys} != ref:
            bad.append(src + ": keys or display names differ from the pinned 40")
    if idn["cell"] != CELL or idn["integral_family"] != "Mcd5435b3bd" or res["cell"] != CELL or res["family"] != "Mcd5435b3bd":
        bad.append("cell/family header")
    charts = {}
    meta = {g["stable_id"]: (g["chart"], g["lines"]) for g in idn["graphs"]}
    for src, rows in (("results.json", [(g["key"]["stable_id"], g["chart"], g["lines"]) for g in res["graphs"]]),
                      ("manifest.json", [(g["stable_id"], g["chart"], g["lines"]) for g in man["graphs"]]),
                      ("fixtures/release-table.json", [(g["stable_id"], g["chart"], g["lines"]) for g in rt["graphs"]])):
        if any(meta.get(s) != (c, l) for s, c, l in rows):
            bad.append(src + ": chart/lines")
    for s in ref:
        if ctx.coef_rel(s) not in ctx.files:
            bad.append("coefficient file missing " + s)
            continue
        cf = coefficients(ctx, s)
        if (cf["id"], cf["graph"], cf["chart"]) != (s, ref[s], meta.get(s, (None,))[0]):
            bad.append("coefficient file identity " + s)
        charts.setdefault(cf["chart"], []).append(ref[s])
    if sorted(charts) != sorted(CHARTS) or any(len(v) != 10 for v in charts.values()):
        bad.append("10 graphs per chart")
    # cross-cell display-name clashes
    cl = idn["display_name_clashes"]
    if sorted(x["display_name"] for x in cl) != sorted(CLASHES):
        bad.append("clash list")
    for x in cl:
        n = x["display_name"]
        if n not in CLASHES:
            continue
        own, other = CLASHES[n]
        if x["this_package"] != {"stable_id": own, "cell": CELL} or ref.get(own) != n:
            bad.append("clash own key " + n)
        if len(x["other"]) != 1 or x["other"][0]["cell"] != OTHER_CELL or x["other"][0]["stable_id"] != other or other in ref:
            bad.append("clash other key " + n)
    readme = ctx.text("README.md")
    for n, (own, other) in CLASHES.items():
        if n not in readme or own not in readme or other not in readme:
            bad.append("clash not in README " + n)
    for s in ref:
        if s not in readme:
            bad.append("stable_id not in README " + s)
    # counts and new_graph_count
    for src, v in (("results.json", res["new_graph_count"]), ("identity.json", idn["new_graph_count"]), ("manifest.json", man["new_graph_count"]),
                   ("catalogue_entries.json", cat["dashboard_moves"]["new_graph_count"]), ("results.json dashboard_move", res["dashboard_move"]["count"])):
        if v != NEW:
            bad.append("new_graph_count " + src)
    dm = res["dashboard_move"]
    if dm["public_counts_before"] != COUNTS_BEFORE or dm["public_counts_after"] != COUNTS_AFTER or \
            dm[CELL + "_before"] != CELL_BEFORE or dm[CELL + "_after"] != CELL_AFTER or dm["cell"] != CELL or dm["move"] != MOVE:
        bad.append("results.json dashboard move")
    if man["public_counts_before"] != COUNTS_BEFORE or man["post_dashboard_counts"] != COUNTS_AFTER or \
            man["cell_counts"] != {CELL: {"before": CELL_BEFORE, "after": CELL_AFTER}}:
        bad.append("manifest.json counts")
    snap = idn["dashboard_snapshot"]
    bc = snap["by_cell"]
    if [snap["total_complete"], snap["total_graphs"]] != COUNTS_BEFORE or \
            sum(c["statuses"].get("complete", 0) for c in bc.values()) != COUNTS_BEFORE[0] or sum(c["total"] for c in bc.values()) != COUNTS_BEFORE[1] or \
            [bc[CELL]["statuses"]["complete"], bc[CELL]["total"]] != CELL_BEFORE or bc[CELL]["statuses"].get("not_started", 0) < NEW or \
            snap["status_of_all_40"] != "not_started" or snap["Mcd5435b3bd_graphs_in_cell"] != NEW:
        bad.append("dashboard snapshot")
    if COUNTS_BEFORE[0] + NEW != COUNTS_AFTER[0] or CELL_BEFORE[0] + NEW != CELL_AFTER[0] or "%.1f" % (100.0 * COUNTS_AFTER[0] / COUNTS_AFTER[1]) != "49.7":
        bad.append("count arithmetic")
    fc = idn["family_closure"]
    gg1 = fc[OTHER_CELL]["stable_ids"]
    if len(gg1) != 16 or len(set(gg1)) != 16 or set(gg1) & set(ref) or fc[CELL]["count"] != NEW or fc[OTHER_CELL]["count"] != 16 or \
            fc["graphs_in_family"] != 56 or fc["complete_before"] != 16 or fc["complete_after"] != 16 + NEW or fc["closure_after"] != "56/56 (100.0%)":
        bad.append("family closure 16 + 40 = 56/56")
    out["identity_and_counts"] = {"pass": not bad, "compared": 5 * NEW + 3 * 4 + 16,
                                  "measured": {"keys": len(ref), "cell": CELL, "graphs_per_chart": {c: len(v) for c, v in sorted(charts.items())},
                                               "display_name_clashes_with_" + OTHER_CELL: sorted(CLASHES), "new_graph_count": NEW,
                                               "public_counts": "%d -> %d / %d" % (COUNTS_BEFORE[0], COUNTS_AFTER[0], COUNTS_AFTER[1]),
                                               CELL: "%d -> %d / %d" % (CELL_BEFORE[0], CELL_AFTER[0], CELL_AFTER[1]),
                                               "family_closure": "16 + 40 = 56/56", "failures": bad}}
    return bad


def check_coefficients(ctx, out):
    bad, rows_n, orders_n = [], 0, 0
    for s in sorted(PIN_GRAPHS):
        if ctx.coef_rel(s) not in ctx.files:
            bad.append("missing " + s)
            continue
        cf = coefficients(ctx, s)
        if not cf["all_real_parts_zero"]:
            bad.append("real parts flag " + s)
        bad += ["%s %s" % (PIN_GRAPHS[s][0], b) for b in cf["bad"]]
        masters = bank(ctx, cf["chart"])["masters"]
        for r in cf["rows"]:
            rows_n += 1
            m = masters[r["row"] - 1]
            if m["word"] != r["word"]:
                bad.append("row/word %s row %d" % (PIN_GRAPHS[s][0], r["row"]))
            if -m["kmin"] > HI:
                bad.append("master needs coefficient order above eps^%d" % HI)
            lo = min(list(r["laurent"]) + list(r["dumped"]) + [0])
            for o in range(lo, -m["kmin"] + 1):
                orders_n += 1
                if r["laurent"].get(o, (0, 0)) != r["dumped"].get(o, (0, 0)):
                    bad.append("laurent %s row %d eps^%d" % (PIN_GRAPHS[s][0], r["row"], o))
                    break
            if any(o > -m["kmin"] for o in r["dumped"]):
                bad.append("dumped beyond eps^-kmin %s row %d" % (PIN_GRAPHS[s][0], r["row"]))
    out["exact_coefficients"] = {"pass": not bad, "compared": orders_n,
                                 "measured": {"graphs": len(PIN_GRAPHS), "rows": rows_n, "laurent_orders_rederived_exactly": orders_n,
                                              "rule": "exact series division over Q of every R_r(eps) (contraction input) equals the dumped Laurent coefficients at every order through eps^(-kmin) of its master; R_re = 0; row word = bank word",
                                              "failures": bad[:20]}}
    return bad


def check_values(ctx, out, keep=None):
    """800 entries x (value, second component) against results.json; poles below eps^-4 exactly 0"""
    bad, worst, worst2, n_cmp, n_zero = [], (Dec(0), None), Dec(0), 0, 0
    for s, g in sorted(ctx.graphs().items()):
        if s not in PIN_GRAPHS or ctx.coef_rel(s) not in ctx.files:
            bad.append("unknown or missing graph " + s)
            continue
        con = contract(ctx, s)
        if con["missing"] or con["short"] or con["word_bad"]:
            bad.append("%s: missing master orders %d, short expansions %d, row/word %s" % (g["display_name"], con["missing"], con["short"], con["word_bad"]))
        if any(con["S"][n] != [0, 0] for n in range(con["nmin"], -4)):
            bad.append("%s: pole below eps^-4" % g["display_name"])
        var = variants(con)
        if keep is not None:
            keep[s] = var
        for c in CONVS:
            for n in ORDERS:
                x = g["values"][c][str(n)]
                v, w = Dec(x["value_GeV-2"]), Dec(x["second_component_minus2ReS"])
                mine = var[c][n]
                n_cmp += 1
                if v == 0:
                    n_zero += 1
                    if not mine["exact_zero"]:
                        bad.append("%s %s eps^%d: published 0 but not exactly 0" % (g["display_name"], c, n))
                    continue
                r1 = rel(mine["value"], v)
                r2 = rel(mine["second"], w) if w != 0 else (Dec(0) if all(con["S"][n - j][0] == 0 for j in range(0, n - con["nmin"] + 1)) else Dec("Infinity"))
                if r1 > worst[0]:
                    worst = (r1, (g["display_name"], c, n))
                worst2 = max(worst2, r2)
                if r1 > Dec("1e-35") or r2 > Dec("1e-35"):
                    bad.append("%s %s eps^%d: rel %s / %s" % (g["display_name"], c, n, fmt(r1), fmt(r2)))
    out["central_values"] = {"pass": not bad, "compared": 2 * n_cmp,
                             "measured": {"entries": n_cmp, "exact_zero_entries": n_zero, "tolerance_rel": "1e-35",
                                          "max_rel_value": fmt(worst[0]), "max_rel_value_at": list(worst[1]) if worst[1] else None,
                                          "max_rel_second_component": fmt(worst2),
                                          "rule": "exact contraction over Q(i) of the shipped coefficients with the shipped bank, 90-digit conventions", "failures": bad[:20]}}
    return bad


def check_transforms(ctx, out, keep=None, cvals=None):
    """exp|X = raw|X x exp(2 gamma_E eps), raw|mu^2=1 = raw|mu=m_t x exp(L eps), exp|mu^2=1 = exp|mu=m_t x exp(L eps):
    (a) on the 90-digit recomputed series (<= 1e-50), (b) on the published 40-digit values (<= 1e-35 of the largest order)"""
    bad, wa, wb, n_cmp = [], Dec(0), Dec(0), 0
    pairs = [("raw|mu=m_t", "exp|mu=m_t", 2 * GAMMA), ("raw|mu^2=1GeV^2", "exp|mu^2=1GeV^2", 2 * GAMMA),
             ("raw|mu=m_t", "raw|mu^2=1GeV^2", L_MU), ("exp|mu=m_t", "exp|mu^2=1GeV^2", L_MU)]
    for s, g in sorted(ctx.graphs().items()):
        if s not in PIN_GRAPHS:
            continue
        con = contract(ctx, s)
        var = variants(con, cvals) if (keep is None or s not in keep or cvals is not None) else keep[s]
        nmin = con["nmin"]
        for a, b, c in pairs:
            comp = compose({n: (var[a][n]["re"], var[a][n]["im"]) for n in range(nmin, 1)}, c, nmin)
            scale = max([abs(var[b][n]["re"]) + abs(var[b][n]["im"]) for n in range(nmin, 1)] + [Dec(10) ** -300])
            d = max(abs(var[b][n]["re"] - comp[n][0]) + abs(var[b][n]["im"] - comp[n][1]) for n in range(nmin, 1)) / scale
            wa = max(wa, d)
            n_cmp += 1
            if d > Dec("1e-50"):
                bad.append("%s %s -> %s recomputed: %s" % (g["display_name"], a, b, fmt(d)))
            pv = {n: (Dec(0), Dec(g["values"][a][str(n)]["value_GeV-2"])) for n in ORDERS}
            pv.update({n: (Dec(0), Dec(0)) for n in range(nmin, -4)})
            comp2 = compose(pv, c, nmin)
            top = max(abs(Dec(g["values"][b][str(n)]["value_GeV-2"])) for n in ORDERS) or Dec(1)
            d2 = max(abs(comp2[n][1] - Dec(g["values"][b][str(n)]["value_GeV-2"])) for n in ORDERS) / top
            wb = max(wb, d2)
            n_cmp += 1
            if d2 > Dec("1e-35"):
                bad.append("%s %s -> %s published: %s" % (g["display_name"], a, b, fmt(d2)))
    out["convention_transforms"] = {"pass": not bad, "compared": n_cmp,
                                    "measured": {"max_rel_recomputed": fmt(wa), "tolerance_recomputed": "1e-50",
                                                 "max_rel_published_of_largest_order": fmt(wb), "tolerance_published": "1e-35",
                                                 "transforms": ["exp = raw x exp(2 gamma_E eps)", "mu^2=1GeV^2 = mu=m_t x exp(L eps), L = 2 ln(1/m_t^2)"],
                                                 "failures": bad[:20]}}
    return bad


def check_eps3(ctx, out):
    """delete the eps^3 orders of 00201111 and 01011111 from the bank and re-contract every graph exactly"""
    bad, shifts, maxk = [], 0, {}
    drop = tuple((w, 3) for w in EPS3_MASTERS)
    glob = -99
    for s in sorted(PIN_GRAPHS):
        if ctx.coef_rel(s) not in ctx.files:
            bad.append("missing " + s)
            continue
        base, cut = contract(ctx, s), contract(ctx, s, drop)
        if cut["missing"] or base["missing"]:
            bad.append("%s needs a deleted order" % PIN_GRAPHS[s][0])
        if cut["S"] != base["S"]:
            shifts += 1
            bad.append("%s shifted" % PIN_GRAPHS[s][0])
        for w, k in base["used"].items():
            glob = max(glob, k)
            if w in EPS3_MASTERS:
                maxk[w] = max(maxk.get(w, -99), k)
    if any(k >= 3 for k in maxk.values()) or glob > 2:
        bad.append("an eps^3 master order is needed")
    out["eps3_independence"] = {"pass": not bad, "compared": 2 * len(PIN_GRAPHS),
                                "measured": {"deleted": ["%s eps^3 (all 4 charts)" % w for w in EPS3_MASTERS],
                                             "graphs_shifted": shifts, "max_abs_shift_GeV-2": "0.0" if not shifts else "nonzero",
                                             "max_master_order_needed": {w: maxk.get(w) for w in EPS3_MASTERS},
                                             "global_max_master_order_needed": glob, "failures": bad}}
    out["eps3_independence"]["_glob"] = glob
    return bad


def check_uncertainty(ctx, out, keep=None):
    """master bound rebuilt, published = max(pre-floor, 2.00e-15 |value|), compatible-with-zero flags and every label disclosure"""
    bad = []
    res = ctx.results()
    nz = zero = exc = 0
    comp, nzm4, wb = [], set(), Dec(0)
    worst, maxabs = (0.0, None), (0.0, None)
    floor_dom = 0
    for s, g in sorted(ctx.graphs().items(), key=lambda kv: kv[1]["display_name"]):
        if s not in PIN_GRAPHS:
            continue
        n_ = g["display_name"]
        var = keep[s] if keep and s in keep else variants(contract(ctx, s))
        for c in CONVS:
            for o in ORDERS:
                x = g["values"][c][str(o)]
                v, u, p, mb = float(x["value_GeV-2"]), float(x["uncertainty_pre_floor"]), float(x["published_uncertainty"]), float(x["master_bound"])
                mine = var[c][o]["bound"]
                if mb == 0:
                    if mine != 0:
                        bad.append("%s %s eps^%d bound not 0" % (n_, c, o))
                else:
                    r = rel(mine, x["master_bound"])
                    wb = max(wb, r)
                    if r > Dec("1e-4"):
                        bad.append("%s %s eps^%d master bound rel %s" % (n_, c, o, fmt(r)))
                if abs(u - mb) > 1e-3 * mb:
                    bad.append("%s %s eps^%d pre-floor vs master bound" % (n_, c, o))
                if x["published_uncertainty"] != "%.3e" % max(u, 2.0e-15 * abs(v)):
                    bad.append("%s %s eps^%d published rule" % (n_, c, o))
                if x["compatible_with_zero"] != (abs(v) <= u):
                    bad.append("%s %s eps^%d compatible_with_zero flag" % (n_, c, o))
                if mb > maxabs[0]:
                    maxabs = (mb, {"graph": n_, "convention": c, "order": o})
                if v == 0:
                    zero += 1
                    continue
                if x["compatible_with_zero"]:
                    comp.append((n_, c, o, abs(v), u, p))
                    continue
                nz += 1
                if o == -4:
                    nzm4.add(n_)
                if u / abs(v) > 1e-22:
                    exc += 1
                if u / abs(v) > worst[0]:
                    worst = (u / abs(v), {"graph": n_, "convention": c, "order": o})
                floor_dom += x["published_uncertainty"] == "%.3e" % (2.0e-15 * abs(v))
    measured = {
        "eps_m4": {"graphs_nonzero": len(nzm4), "graphs_exact_zero": NEW - len(nzm4), "exact_zero_entries": zero,
                   "graphs_with_nonzero_eps_m4": sorted(nzm4)},
        "compatible_with_zero_eps_m3": {
            "graphs": sorted(set(x[0] for x in comp)), "entries": len(comp),
            "abs_value_range_GeV-2": ["%.2e" % min(x[3] for x in comp), "%.2e" % max(x[3] for x in comp)] if comp else None,
            "max_abs_value_over_u_pre": "%.4f" % max(x[3] / x[4] for x in comp) if comp else None,
            "u_pre_range_GeV-2": ["%.2e" % min(x[4] for x in comp), "%.2e" % max(x[4] for x in comp)] if comp else None,
            "min_u_pre_over_abs_value": "%.1f" % min(x[4] / x[3] for x in comp) if comp else None},
        "pre_floor_relative_target_1e-22": {"genuinely_nonzero_entries": nz, "exceeding": exc, "exceeding_counting_compatible_with_zero_eps_m3": exc + len(comp),
                                            "worst_relative": "%.3e" % worst[0], "worst_relative_at": worst[1],
                                            "max_abs_master_bound_GeV-2": "%.4e" % maxabs[0], "max_abs_at": maxabs[1]},
        "published_floor": {"relative_floor": "2.00e-15", "floor_dominated_nonzero_entries": floor_dom}}
    if any(x[2] != -3 for x in comp) or any(x[5] != float("%.3e" % x[4]) for x in comp):
        bad.append("compatible-with-zero entries not all eps^-3 with published = u_pre")
    if sorted(set(x[0] for x in comp)) != COMPAT or len(comp) != 16 or sorted(nzm4) != NONZERO_M4:
        bad.append("compatible-with-zero or nonzero eps^-4 graph sets")
    disc = res["label_disclosures"]
    for grp, vals in measured.items():
        for k, v in vals.items():
            if disc.get(grp, {}).get(k) != v:
                bad.append("disclosure %s.%s: shipped %r, measured %r" % (grp, k, disc.get(grp, {}).get(k), v))
    if floor_dom != nz:
        bad.append("floor does not dominate every nonzero entry")
    if disc["reviewer_attested_systematics"] != REVIEWER_ATTESTED:
        bad.append("reviewer-attested systematics differ from the pinned review values")
    e3 = disc["eps3_of_00201111_and_01011111"]
    glob = out.get("eps3_independence", {}).get("_glob")
    if e3["dependence_of_every_entry_GeV-2"] != "0.0" or (glob is not None and e3["max_master_order_needed"] != glob):
        bad.append("eps^3 disclosure")
    out["uncertainty_and_disclosures"] = {"pass": not bad, "compared": 800 * 4 + sum(len(v) for v in measured.values()),
                                          "measured": dict(measured, max_rel_master_bound_vs_published_6_digits=fmt(wb), failures=bad[:20])}
    return bad


def check_labels(ctx, out):
    bad = []
    res, rt = ctx.results(), ctx.json("fixtures/release-table.json")
    readme = ctx.text("README.md")
    for src, labs in (("results.json", res["labels_required"]), ("fixtures/release-table.json", rt["labels_required"])):
        if [sha_s(x) for x in labs] != LABEL_SHA:
            bad.append(src + " labels differ from the review's 5 labels")
    for i, x in enumerate(res["labels_required"]):
        if x not in readme:
            bad.append("README label %d" % (i + 1))
    out["release_labels"] = {"pass": not bad, "compared": 5 * 3,
                             "measured": {"labels": len(res["labels_required"]), "verbatim_in": ["results.json", "fixtures/release-table.json", "README.md"],
                                          "names": [x.split(":")[0] for x in res["labels_required"]],
                                          "rule": "sha256 of each label equals the review's label, in order", "failures": bad}}
    return bad


def check_release(ctx, out):
    bad = []
    res, rt, idn, man = ctx.results(), ctx.json("fixtures/release-table.json"), ctx.json("identity.json"), ctx.json("manifest.json")
    decs = [g["decision"] for g in rt["graphs"]] + [g["decision"] for g in res["graphs"]]
    if decs.count("release-with-label") != 2 * NEW or len(decs) != 2 * NEW:
        bad.append("decisions")
    if res["dispositions"] != DISPOSITIONS or man["dispositions"] != DISPOSITIONS or \
            {k: rt["release_summary"][k] for k in DISPOSITIONS} != DISPOSITIONS:
        bad.append("dispositions")
    if rt["verdict"] != "PASS-WITH-FINDINGS" or res["verdict_of_the_independent_review"] != "PASS-WITH-FINDINGS":
        bad.append("verdict")
    if any(g["dashboard_move"] != MOVE for g in rt["graphs"] + res["graphs"]):
        bad.append("moves")
    if any(g["dashboard_status_before"] != "not_started" or g["dashboard_status_after"] != "complete (release with label)" for g in idn["graphs"]):
        bad.append("identity statuses")
    models = ("Claude Opus 5.5", "Gemini 4 Neon", "Claude Opus 5.5")
    for src in (res, man):
        if (src["producer_model"], src["independent_reviewer_model"], src["release_steward_model"]) != models:
            bad.append("models")
    out["release_table"] = {"pass": not bad, "compared": 2 * NEW * 2 + 6,
                            "measured": {"release": decs.count("release") // 2, "release-with-label": decs.count("release-with-label") // 2,
                                         "withhold": decs.count("withhold") // 2, "verdict": rt["verdict"],
                                         "dashboard_moves": {"cell": CELL, MOVE: NEW}, "failures": bad}}
    return bad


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
            or any(g["from"] != "not_started" or g["to"] != "complete (release with label)" for g in mv["graphs"]):
        bad.append("moves")
    out["catalogue_entries"] = {"pass": not bad, "compared": len(ids) + NEW,
                                "measured": {"sources": len(ids), "moves": len(mv["graphs"]),
                                             "rule": "every path is a file of this package, unique ids, revision left to the dashboard steward", "failures": bad}}
    return bad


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


def check_hygiene(ctx, out, only=None):
    flagged, n = {}, 0
    for rel_ in sorted(ctx.files):
        if only is not None and rel_ not in only:
            continue
        key = ("priv", sha(ctx.files[rel_]))
        if key not in CACHE:
            CACHE[key] = private(ctx.raw(rel_))
        n += 1
        if CACHE[key]:
            flagged[rel_] = CACHE[key]
    out["privacy"] = {"pass": not flagged, "compared": n,
                      "measured": {"files": n, "files_with_private_strings": flagged,
                                   "rule": "scanner 1: sha256-matched words (user, host, cluster and batch-system words, run labels, batch numbers), sha256-matched private "
                                           "path roots, the at-sign and home-relative paths (sha256-matched characters), no doubled-letter label other than the "
                                           "physics 'gg', no batch-number-like number; scanner 2: the public af9c6947 line rule; every file, decompressed .gz files included; "
                                           "the generated summary text is scanned before it is written or compared"}}
    return list(flagged)


def check_priors(ctx):
    """only when the prior packages sit next to this one; reported on stdout, not in verification_summary.json"""
    rep, bad = {}, []
    bdir = os.path.normpath(os.path.join(HERE, PRIOR_BANK))
    if os.path.isdir(bdir):
        mism = []
        for c in CHARTS:
            p = os.path.join(bdir, "Mcd5435b3bd-%s.json" % c)
            with open(p, "rb") as fh:
                b = fh.read()
            if b != ctx.bank_texts()["Mcd5435b3bd-%s.json" % c].encode() or sha(b) != PIN_BANKS[c]:
                mism.append(c)
        rep["bank_byte_exact_vs_" + PRIOR_BANK.split("/")[1]] = {"charts": 4, "mismatches": mism}
        bad += ["bank " + c for c in mism]
    else:
        rep["bank_byte_exact"] = "prior bank package absent (standalone run)"
    ipath = os.path.normpath(os.path.join(HERE, PRIOR_GG1))
    if os.path.isfile(ipath):
        with open(ipath) as fh:
            prior = json.load(fh)
        keys = {(g["stable_id"], g["cell"]) for g in prior["graphs"]}
        ours = {(s, CELL) for s in PIN_GRAPHS}
        gg1 = set(ctx.json("identity.json")["family_closure"][OTHER_CELL]["stable_ids"])
        ov_key = sorted(keys & ours)
        ov_sid = sorted({k[0] for k in keys} & set(PIN_GRAPHS))
        ok = len(keys) == 16 and all(k[1] == OTHER_CELL for k in keys) and {k[0] for k in keys} == gg1 and not ov_key and not ov_sid
        rep["gg-two_loop_born-1_prior_keys"] = {"prior_keys": len(keys), "overlap_composite_keys": len(ov_key), "overlap_stable_ids": len(ov_sid),
                                                "matches_identity_family_closure": {k[0] for k in keys} == gg1,
                                                "family_closure": "%d + %d = %d / 56" % (len(keys), len(ours), len(keys | ours))}
        if not ok or len(keys | ours) != 56:
            bad.append("prior gg-two_loop_born-1 keys")
    else:
        rep["gg-two_loop_born-1_prior_keys"] = "prior n_l^1 package absent (standalone run)"
    return rep, bad


# ============================================================================================ controls
def edit_bank_text(ctx, chart, fn):
    mb = copy.deepcopy(ctx.json("fixtures/masters-bank.json.gz"))
    name = "Mcd5435b3bd-%s.json" % chart
    b = json.loads(mb["files"][name])
    fn(b)
    mb["files"][name] = json.dumps(b, indent=2)
    return mb


def edit_coef(ctx, sid, fn):
    d = json.loads(ctx.coef_raw(sid).decode())
    fn(d)
    ctx.files[ctx.coef_rel(sid)] = gzip.compress(json.dumps(d).encode(), 9, mtime=0)


def controls(ctx, keep):
    res = {}

    def ctl(name, target, change, check, bad):
        res[name] = {"target": target, "change": change, "check": check, "detected": bool(bad),
                     "failures_reported": len(bad) if isinstance(bad, list) else int(bool(bad))}

    by_name = {v[0]: s for s, v in PIN_GRAPHS.items()}
    first = sorted(PIN_GRAPHS)[0]
    fam_id_graph = next(s for s in sorted(PIN_GRAPHS) if coefficients(ctx, s)["chart"] == "fam_id")

    # 1 byte flipped inside a compressed coefficient file
    c = fresh(ctx); b = bytearray(c.files[c.coef_rel(first)]); b[len(b) // 2] ^= 0x01; c.files[c.coef_rel(first)] = bytes(b)
    try:
        bad = check_manifest(c, {})
    except Exception as e:          # a corrupted gzip stream is also a detection
        bad = ["unreadable: " + type(e).__name__]
    ctl("coefficient_file_byte_flip", "fixtures/coefficients/<first>.json.gz", "one byte of the gzip stream flipped", "manifest_and_pins", bad)
    # 2 master value perturbed by 1e-25 relative (values must move beyond 1e-35)
    def pert(b):
        for m in b["masters"]:
            if m["word"] == "00011001":
                for o in m["orders"]:
                    if o["k"] == 0:
                        o["re"] = str(Fr(o["re"]) * (1 + Fr(1, 10 ** 25)))
    c = fresh(ctx); c.set_json("fixtures/masters-bank.json.gz", edit_bank_text(c, "fam_id", pert))
    ctl("master_value_perturbed_1e-25", "fixtures/masters-bank.json.gz", "fam_id master 00011001 eps^0 real part x (1 + 1e-25)", "central_values", check_values(c, {}))
    # 3 sign flip of one Laurent coefficient
    def flip(d):
        r = next(r for r in d["rows"] if r["laurent_R_through_eps^-kmin"])
        x = r["laurent_R_through_eps^-kmin"][0]
        x[2] = x[2][1:] if x[2].startswith("-") else "-" + x[2]
    c = fresh(ctx); edit_coef(c, first, flip)
    ctl("laurent_sign_flip", "fixtures/coefficients/<first>.json.gz", "sign of one dumped Laurent coefficient", "exact_coefficients", check_coefficients(c, {}))
    # 4 rational-function coefficient doubled
    def dbl(d):
        r = next(r for r in d["rows"] if r["R_im"]["numerator"])
        num = r["R_im"]["numerator"]; k = next(i for i, x in enumerate(num) if x != "0"); num[k] = str(Fr(num[k]) * 2)
    c = fresh(ctx); edit_coef(c, first, dbl)
    ctl("rational_numerator_doubled", "fixtures/coefficients/<first>.json.gz", "one numerator coefficient of R_im doubled", "exact_coefficients + central_values",
        check_coefficients(c, {}) and check_values(c, {}))
    # 5 wrong-chart bank
    c = fresh(ctx); mb = copy.deepcopy(c.json("fixtures/masters-bank.json.gz"))
    a, z = "Mcd5435b3bd-fam_id.json", "Mcd5435b3bd-fam_heavy.json"
    mb["files"][a], mb["files"][z] = mb["files"][z], mb["files"][a]
    c.set_json("fixtures/masters-bank.json.gz", mb)
    ctl("chart_bank_swap", "fixtures/masters-bank.json.gz", "fam_id and fam_heavy bank files swapped", "central_values", check_values(c, {}))
    # 6 convention mismatch: raw and exp blocks swapped for one graph
    c = fresh(ctx); r = copy.deepcopy(c.results()); gv = r["graphs"][5]["values"]
    gv["raw|mu=m_t"], gv["exp|mu=m_t"] = gv["exp|mu=m_t"], gv["raw|mu=m_t"]
    c.set_json("results.json", r)
    ctl("convention_blocks_swapped", "results.json", "raw and exp (mu = m_t) blocks of one graph swapped", "convention_transforms", check_transforms(c, {}, keep))
    # 7 convention constant wrong: L with the opposite sign
    wrong = dict(CONV_C); wrong["raw|mu^2=1GeV^2"] = -L_MU; wrong["exp|mu^2=1GeV^2"] = 2 * GAMMA - L_MU
    c = fresh(ctx)
    ctl("convention_scale_log_negated", "verify.py constants", "L = 2 ln(1/m_t^2) replaced by -L in the mu^2 = 1 GeV^2 conventions", "convention_transforms",
        check_transforms(c, {}, keep, cvals=wrong))
    # 8-10 cross-cell key swaps on the clashing names
    for n, (own, other) in sorted(CLASHES.items()):
        c = fresh(ctx); idn = copy.deepcopy(c.json("identity.json"))
        for g in idn["graphs"]:
            if g["stable_id"] == own:
                g["stable_id"] = other
        c.set_json("identity.json", idn)
        ctl("cross_cell_key_swap_" + n, "identity.json", n + ": stable_id replaced by the stable_id of the " + OTHER_CELL + " graph of the same name", "identity_and_counts",
            check_identity(c, {}))
    # 11 cell swap on a clashing name in results.json
    c = fresh(ctx); r = copy.deepcopy(c.results())
    for g in r["graphs"]:
        if g["display_name"] == "D0859":
            g["key"]["cell"] = OTHER_CELL
    c.set_json("results.json", r)
    ctl("cross_cell_cell_swap_D0859", "results.json", "D0859 keyed in " + OTHER_CELL, "identity_and_counts", check_identity(c, {}))
    # 12 wrong new_graph_count
    c = fresh(ctx); m = copy.deepcopy(c.json("manifest.json")); m["new_graph_count"] = 41
    c.set_json("manifest.json", m)
    ctl("new_graph_count_41", "manifest.json", "new_graph_count set to 41", "identity_and_counts", check_identity(c, {}))
    # 13 wrong post-dashboard counts
    c = fresh(ctx); r = copy.deepcopy(c.results()); r["dashboard_move"]["public_counts_after"] = [2229, 4482]
    c.set_json("results.json", r)
    ctl("post_dashboard_counts_wrong", "results.json", "public counts after set to 2229 / 4482", "identity_and_counts", check_identity(c, {}))
    # 14 label tamper
    c = fresh(ctx); r = copy.deepcopy(c.results()); r["labels_required"][2] = r["labels_required"][2].replace("not a confidence interval", "a confidence interval")
    c.set_json("results.json", r)
    ctl("label_reworded", "results.json", "label 3 reworded", "release_labels", check_labels(c, {}))
    # 15 label dropped from the README
    lab = ctx.results()["labels_required"][4]
    c = fresh(ctx); c.files["README.md"] = ctx.files["README.md"].replace(lab.encode(), lab[: len(lab) // 2].encode())
    ctl("readme_label_truncated", "README.md", "label 5 truncated", "release_labels", check_labels(c, {}))
    # 16 00201111 eps^3 tampered in the bank: the pin detects it, and the values do not move (exact independence)
    def t3(b):
        for m in b["masters"]:
            if m["word"] == "00201111":
                for o in m["orders"]:
                    if o["k"] == 3:
                        o["re"] = str(Fr(o["re"]) * 7 + 1)
                        o["im"] = str(Fr(o["im"]) * 7 - 1)
    c = fresh(ctx); c.set_json("fixtures/masters-bank.json.gz", edit_bank_text(c, "fam_id", t3))
    unmoved = not check_values(c, {})
    ctl("bank_00201111_eps3_tampered", "fixtures/masters-bank.json.gz", "fam_id 00201111 eps^3 replaced (x 7 +- 1)", "manifest_and_pins", check_manifest(c, {}))
    res["bank_00201111_eps3_tampered"]["values_unchanged_within_1e-35"] = unmoved
    # 17 dependence on eps^3 injected: R_im of a 00201111 row divided by eps^2
    def inj(d):
        for r in d["rows"]:
            if r["master_word"] == "00201111" and r["R_im"]["numerator"]:
                r["R_im"]["denominator"] = ["0", "0"] + r["R_im"]["denominator"]
                return
    tgt = next(s for s in sorted(PIN_GRAPHS) if any(r["word"] == "00201111" and r["laurent"] for r in coefficients(ctx, s)["rows"]))
    c = fresh(ctx); edit_coef(c, tgt, inj)
    ctl("eps3_dependence_injected", "fixtures/coefficients/<a 00201111 graph>.json.gz", "R_im of a 00201111 row divided by eps^2 (its entries then need the master eps^3 order)", "eps3_independence",
        check_eps3(c, {}))
    # 18 published value changed at 1e-30 relative
    c = fresh(ctx); r = copy.deepcopy(c.results()); x = r["graphs"][0]["values"]["raw|mu=m_t"]["0"]
    x["value_GeV-2"] = str(Dec(x["value_GeV-2"]) * (1 + Dec("1e-30")))
    c.set_json("results.json", r)
    ctl("value_shift_1e-30", "results.json", "one raw eps^0 value x (1 + 1e-30)", "central_values", check_values(c, {}))
    # 19 eps^-4 exact zero replaced by a tiny number
    zg = next(i for i, g in enumerate(ctx.results()["graphs"]) if g["display_name"] not in NONZERO_M4)
    c = fresh(ctx); r = copy.deepcopy(c.results()); r["graphs"][zg]["values"]["exp|mu=m_t"]["-4"]["value_GeV-2"] = "1e-60"
    c.set_json("results.json", r)
    ctl("exact_zero_eps_m4_replaced", "results.json", "an exact-zero eps^-4 value set to 1e-60", "central_values", check_values(c, {}))
    # 20 published uncertainty halved
    c = fresh(ctx); r = copy.deepcopy(c.results()); x = r["graphs"][1]["values"]["raw|mu=m_t"]["-1"]
    x["published_uncertainty"] = "%.3e" % (float(x["published_uncertainty"]) / 2)
    c.set_json("results.json", r)
    ctl("published_uncertainty_halved", "results.json", "one published uncertainty halved", "uncertainty_and_disclosures", check_uncertainty(c, {}, keep))
    # 21 disclosure count edited
    c = fresh(ctx); r = copy.deepcopy(c.results()); r["label_disclosures"]["pre_floor_relative_target_1e-22"]["exceeding"] = 161
    c.set_json("results.json", r)
    ctl("disclosure_162_to_161", "results.json", "disclosed count of entries above 1e-22 set to 161", "uncertainty_and_disclosures", check_uncertainty(c, {}, keep))
    # 22 compatible-with-zero flag cleared
    c = fresh(ctx); r = copy.deepcopy(c.results())
    for g in r["graphs"]:
        if g["display_name"] == "D1890":
            g["values"]["raw|mu=m_t"]["-3"]["compatible_with_zero"] = False
    c.set_json("results.json", r)
    ctl("compatible_with_zero_flag_cleared", "results.json", "D1890 raw eps^-3 compatible_with_zero set false", "uncertainty_and_disclosures", check_uncertainty(c, {}, keep))
    # 23 master error doubled for one master (bound must move)
    def errx(b):
        for m in b["masters"]:
            for o in m["orders"]:
                o["err"] = o["err"] * 2
    c = fresh(ctx); c.set_json("fixtures/masters-bank.json.gz", edit_bank_text(c, "fam_id", errx))
    ctl("master_errors_doubled", "fixtures/masters-bank.json.gz", "every fam_id master error doubled", "uncertainty_and_disclosures", check_uncertainty(c, {}))
    # 24 one graph withheld
    c = fresh(ctx); rt = copy.deepcopy(c.json("fixtures/release-table.json")); rt["graphs"][2]["decision"] = "withhold"
    c.set_json("fixtures/release-table.json", rt)
    ctl("decision_withhold", "fixtures/release-table.json", "one decision set to withhold", "release_table", check_release(c, {}))
    # 25 duplicate key
    c = fresh(ctx); idn = copy.deepcopy(c.json("identity.json")); idn["graphs"][1]["stable_id"] = idn["graphs"][0]["stable_id"]
    c.set_json("identity.json", idn)
    ctl("duplicate_key", "identity.json", "second graph given the first graph's stable_id", "identity_and_counts", check_identity(c, {}))
    # 26 clash removed
    c = fresh(ctx); idn = copy.deepcopy(c.json("identity.json")); idn["display_name_clashes"].pop(1)
    c.set_json("identity.json", idn)
    ctl("clash_removed", "identity.json", "the D0859 display-name clash removed", "identity_and_counts", check_identity(c, {}))
    # 27 a gg-two_loop_born-1 family key smuggled into this package (prior overlap)
    c = fresh(ctx); idn = copy.deepcopy(c.json("identity.json"))
    idn["family_closure"][OTHER_CELL]["stable_ids"][0] = sorted(PIN_GRAPHS)[0]
    c.set_json("identity.json", idn)
    ctl("family_key_overlap", "identity.json", "one of the 16 " + OTHER_CELL + " family keys replaced by a key of this package", "identity_and_counts", check_identity(c, {}))
    # 28 catalogue path to a missing file
    c = fresh(ctx); cat = copy.deepcopy(c.json("catalogue_entries.json")); cat["sources"][0]["path"] += ".missing"
    c.set_json("catalogue_entries.json", cat)
    ctl("catalogue_missing_file", "catalogue_entries.json", "a source path to a missing file", "catalogue_entries", check_catalogue(c, {}))
    # 29 manifest byte appended
    c = fresh(ctx); c.files["identity.json"] = ctx.files["identity.json"] + b" "
    ctl("manifest_byte_appended", "identity.json", "one space appended", "manifest_and_pins", check_manifest(c, {}))
    # 30-33 privacy
    at = next(chr(i) for i in range(32, 127) if sha_s(chr(i)) == BANNED_CHAR_SHA)
    c = fresh(ctx); c.files["README.md"] = ctx.files["README.md"] + ("x" + at + "y\n").encode()
    ctl("privacy_at_sign", "README.md", "an at-sign appended", "privacy", check_hygiene(c, {}, only={"README.md"}))
    c = fresh(ctx); c.files["identity.json"] = ctx.files["identity.json"].replace(b'"key"', ('"key ' + chr(81) * 2 + '"').encode(), 1)
    ctl("privacy_two_letter_label", "identity.json", "a doubled capital-letter label added to a key", "privacy", check_hygiene(c, {}, only={"identity.json"}))
    c = fresh(ctx); edit_coef(c, first, lambda d: d.__setitem__("note", "run by " + CANARY))
    ctl("privacy_word_inside_gzip", "fixtures/coefficients/<first>.json.gz", "a digest-matched word inside a compressed fixture", "privacy",
        check_hygiene(c, {}, only={c.coef_rel(first)}))
    c = fresh(ctx); c.files["manifest.json"] = ctx.files["manifest.json"].replace(b'"schema"', ('"schema ' + "sche" + "duler" + '"').encode(), 1)
    ctl("privacy_public_rule_word", "manifest.json", "a word of the public af9c6947 rule added", "privacy", check_hygiene(c, {}, only={"manifest.json"}))
    del fam_id_graph, by_name
    return res


# ============================================================================================ main
def run():
    ctx = Ctx()
    checks = {}
    check_manifest(ctx, checks)
    check_identity(ctx, checks)
    check_coefficients(ctx, checks)
    keep = {}
    check_values(ctx, checks, keep=keep)
    check_transforms(ctx, checks, keep)
    check_eps3(ctx, checks)
    check_uncertainty(ctx, checks, keep)
    checks["eps3_independence"].pop("_glob", None)
    check_labels(ctx, checks)
    check_release(ctx, checks)
    check_catalogue(ctx, checks)
    check_hygiene(ctx, checks)
    ctl = controls(ctx, keep)
    priors, prior_bad = check_priors(ctx)
    n_pass = sum(1 for v in checks.values() if v["pass"])
    n_det = sum(1 for v in ctl.values() if v["detected"])
    summary = {
        "schema": "mcd5435b3bd-40-gg-nl0/verification-summary/v1",
        "package": PKG,
        "verifier": "verify.py (Python standard library only, offline)",
        "scope": "40 gg n_l^0 graphs, cell %s, key (stable_id, cell), 800 entries (4 conventions x eps^-4..eps^0)" % CELL,
        "new_graph_count": NEW,
        "post_dashboard_counts": COUNTS_AFTER,
        "checks": checks,
        "negative_controls": ctl,
        "summary": {"checks": len(checks), "checks_passed": n_pass, "controls": len(ctl), "controls_detected": n_det,
                    "all_pass": n_pass == len(checks) and n_det == len(ctl)},
    }
    return summary, priors, prior_bad


def write_manifest():
    files = load_files()
    lines = ["%s  %s" % (sha(b), k) for k, b in sorted(files.items()) if k not in ("MANIFEST.sha256", "verification_summary.json")]
    with open(os.path.join(HERE, "MANIFEST.sha256"), "w") as fh:
        fh.write("\n".join(lines) + "\n")


def main():
    write = "--write" in sys.argv[1:]
    if write:
        write_manifest()
    res, priors, prior_bad = run()
    text = json.dumps(res, indent=1) + "\n"
    ok = res["summary"]["all_pass"] and not prior_bad
    if private(text.encode()):
        print("summary text fails the privacy rule:", private(text.encode()))
        ok = False
    for k, v in res["checks"].items():
        print("check   %-30s %s  (%s compared)" % (k, "PASS" if v["pass"] else "FAIL", v["compared"]))
        if not v["pass"]:
            print("        failures:", v["measured"].get("failures") or v["measured"].get("files_with_private_strings"))
    for k, v in res["negative_controls"].items():
        print("control %-40s %s" % (k, "detected" if v["detected"] else "NOT DETECTED"))
    for k, v in priors.items():
        print("prior   %-40s %s" % (k, json.dumps(v)))
    print("priors %s" % ("PASS" if not prior_bad else "FAIL " + ", ".join(prior_bad)))
    print("checks %d/%d, negative controls %d/%d" % (res["summary"]["checks_passed"], res["summary"]["checks"],
                                                     res["summary"]["controls_detected"], res["summary"]["controls"]))
    path = os.path.join(HERE, "verification_summary.json")
    if write:
        if not ok:
            print("not writing verification_summary.json: a check failed")
            return 1
        with open(path, "w") as fh:
            fh.write(text)
        print("wrote verification_summary.json and MANIFEST.sha256")
        return 0
    try:
        with open(path) as fh:
            same = fh.read() == text
    except OSError:
        same = False
    print("verification_summary.json regenerates %s" % ("byte for byte" if same else "DIFFERENTLY"))
    ok = ok and same
    print("VERIFY %s" % ("PASS" if ok else "FAIL"))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
