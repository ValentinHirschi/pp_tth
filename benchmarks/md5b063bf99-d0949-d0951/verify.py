#!/usr/bin/env python3
"""Standard-library verifier of benchmarks/md5b063bf99-d0949-d0951 (errata v2): two gg n_l^1 graphs of the non-planar integral family
Md5b063bf99 (D0949 and D0951, cell gg-two_loop_born-1), release-with-label, archived 500 GeV point only, in the physical
1/((16 pi^2)^2 m_t^2) GeV^-2 normalisation ('t Hooft-Veltman, exp and raw charts).

Run from a checkout, a `git archive` extraction, an extracted tarball or a sparse clone (standard library only, no network,
writes nothing):
    python3 -B verify.py                       # all checks; exit 0 = PASS
    python3 -B verify.py --negative-controls   # all checks, then every negative control must fail loudly
    python3 -B verify.py --json [...]          # machine-readable report
    python3 -B verify.py --scan FILE...        # privacy scan of extra text files (e.g. a commit message)

Checks (common):
  manifest              sha256 of every shipped file against MANIFEST.sha256; no unlisted or missing file
  inventory             exactly the 2 expected (stable_id, cell) keys, release-with-label, 0 withheld, no n_l^0 clash graph
  certified_invariance  sha256 of the canonical JSON of every shipped value table equals the digest of the certified table
                        (zero numerical regeneration: every value, u_total, u_abs_35d, u_abs and bound bit for bit)
  pair_identity         the second graph's tables equal the first graph's exactly
  outward_rounding      u_total > 0 and >= half-ULP of the 46-digit value; u_abs_35d = ceil35(u_total); u_abs (<= 18 digits)
                        and its binary64 >= u_abs_35d
  zero_floor            zero orders shipped as '0'; bound_total >= |computed residual|; bound chain outward-rounded as above
  chart_transport       raw <-> exp and mu=m_t <-> mu^2=1GeV^2, all 12 ordered chart pairs, both components, 120 digits:
                        |transported - shipped| <= u_target + sum |c_k| u_source
  labels                required labels verbatim (sha256 pinned) at top level, in every graph and in README.md
  prose                 no bare two-letter scheme abbreviation ('t Hooft-Veltman is written out); no redundant factor 2 in
                        front of NORM_phys; conventions strings exactly as pinned
  disjoint              no (stable_id, cell) of this package in any sibling benchmarks/*/results.json present
  privacy               sha256-matched private words and path roots, e-mail / at-sign, home paths, doubled-letter labels other
                        than 'gg', job-identifier-like numbers, over every shipped file name and content
  readme                README names both graphs and states the required facts

Checks (errata):
  erratum_exact         v2 = v1 / m_t (exact rational binary64(173.3)) to half-ULP of each 46-digit v2 value; u_total >= u_v1 / m_t
                        + rounding; bound_total >= bound_v1 / m_t; public_value = v1 value; the embedded v1 table is the verbatim
                        v1 table (sha256 pinned)
  erratum_record        superseded v1 results.json and MANIFEST.sha256 sha256 (and README.md, verify.py) recorded in results.json
                        and README.md; version v1 -> v2
Negative controls (--negative-controls): central-value shift, 1-ULP u_abs drop, zero-floor breach, chart corruption, pair
break, manifest tamper, bare scheme abbreviation, dropped label, privacy canary, simulated overlap, missing 1/m_t factor,
superseded-v1 hash tamper, v1 table tamper. Each must make at least its stated checks fail.
"""
import copy
import hashlib
import json
import math
import re
import sys
from decimal import Decimal as Dec, getcontext
from fractions import Fraction
from pathlib import Path

getcontext().prec = 120
HERE = Path(__file__).resolve().parent

CONFIG = json.loads(r"""{
 "package": "md5b063bf99-d0949-d0951",
 "schema": "md5b063bf99-d0949-d0951/2",
 "kind": "errata",
 "files": [
  "README.md",
  "results.json",
  "verify.py"
 ],
 "graphs": [
  {
   "display_name": "D0949",
   "stable_id": "64062692809c7d4f781d9583356b8b08",
   "cell": "gg-two_loop_born-1"
  },
  {
   "display_name": "D0951",
   "stable_id": "bff6d6ea973c3fd55748a9f99fb351d2",
   "cell": "gg-two_loop_born-1"
  }
 ],
 "pair": [
  "D0949",
  "D0951"
 ],
 "conventions": [
  "raw|mu=m_t",
  "exp|mu=m_t",
  "raw|mu^2=1GeV^2",
  "exp|mu^2=1GeV^2"
 ],
 "components": [
  "value_2ImS_GeV-2",
  "second_component_minus2ReS_GeV-2"
 ],
 "main_orders": [
  "-4",
  "-3",
  "-2",
  "-1",
  "0"
 ],
 "nonzero_orders": [
  "-1",
  "0"
 ],
 "zero_orders": [
  "-4",
  "-3",
  "-2"
 ],
 "zero_classes": [
  "CONSISTENT-WITH-ZERO",
  "VERIFIED-ZERO"
 ],
 "clashes": [
  {
   "other_stable_id": "eadfe098933172cbf458b8b4f5928652",
   "other_cell": "gg-two_loop_born-0"
  },
  {
   "other_stable_id": "60fa286ed502d40f2f35abbb2b342db6",
   "other_cell": "gg-two_loop_born-0"
  }
 ],
 "label_sha256": [
  "922388c4afdf17901a52af94db84508c12cc068c7c8ea43670f569801f1914f9",
  "f6e2a8c1f8c8f065021ec0cae101c6f5d21e88caf9586fdd8c399017f1164f17"
 ],
 "readme_statements": [
  "## Erratum (v1 -> v2)",
  "3048725841497293/17592186044416",
  "'t Hooft-Veltman",
  "443/443",
  "530/530",
  "Claude Opus 5.5",
  "GPT 6.3 Astra",
  "Gemini 4 Neon",
  "release-with-label"
 ],
 "forbidden_prose_hex": [
  "3220496d20535f6e2078204e4f524d5f70687973",
  "2d3220526520535f6e2078204e4f524d5f70687973",
  "3220496d20535f6e2078204e4f524d",
  "3220496d20532078204e4f524d5f70687973"
 ],
 "convention_statements": {
  "value_2ImS_GeV-2": "2 Im S_n / [(16 pi^2)^2 m_t^2] in GeV^-2, m_t = binary64(173.3) = 3048725841497293/17592186044416 GeV (v2)",
  "second_component_minus2ReS_GeV-2": "-2 Re S_n / [(16 pi^2)^2 m_t^2] in GeV^-2, m_t = binary64(173.3) = 3048725841497293/17592186044416 GeV (v2; signed; carried for every order and convention)"
 },
 "banned_token_sha": [
  "00640895490c231d9d848f6fde7e8ce7a87c60472cf08f04fea0dc88c124c0e1",
  "02025a5828b4c16e257a23f10e8015960c50f557e3228778454fd559b6533c59",
  "03adbbe5f0b62730c2ac2cb10b199014e4009849d3deb425ebeb04fe9b67e4c1",
  "054cb3e0cbb8a8f40cb895f050b3e6cf135bc2db0475e146f23242bd7daeb946",
  "06d503a2c267cbbaed8c69e6024d41f596aa6488c70e654c6ae19bf1e3f1c274",
  "07c76ed560bedbfa7f9942e1c55a61adeb5793492f31e0c4a520c113add75a5b",
  "0aae8e191a4113f780adbfeb2b554f171c18f32fb7aedebc5db92e1d6146efcf",
  "0d0806ca41b7b94646d05f90bce3c150c2e4d7bee96e8383f416a18cda846b62",
  "0d6be69b264717f2dd33652e212b173104b4a647b7c11ae72e9885f11cd312fb",
  "10c7fb858a3a81d43f693c56fa640df1b1796d3fdc308bd5e9d2e3abb905cb94",
  "12554334de3ee64ddf6621afc189ea53a5253729748433c5024b84101a2a0c3b",
  "164cf1ca8391532e4f239c556c0c19589ae8877cb25ecfaf0b310c6c3713ba1f",
  "16fd5462d7a90a57aa9644ddaddc458d67b23e3e08001c7a0df33dc4120aec6d",
  "171ed96268c5e29e9c9313259a32f9836076c1b330887b8ab77a250073139a4c",
  "1c13014e76da39bcfe59fdd27555720625591a4acbd0bcb85b9156b6e1f6a917",
  "2ad53ccf115c74179aba5244d059c43ac81c8f49ac5ba157018bf1228aa97603",
  "2af2ee1bfa454c1313df8c3b165ffbc0e44549c342dd82de4fffdfb8066d28b9",
  "2b9bbcb8686af76fbb1094211741aa7b981cb5189b2c9558d84d60ef0cbbdd1a",
  "2bb80d537b1da3e38bd30361aa855686bde0eacd7162fef6a25fe97bf527a25b",
  "2ca9126fd53aff231da777a562ad351b0186ab695cc5bd5ad4e8d04a1a43b542",
  "2cb0f6b927854cf9f971608598335a0d2aed17f4ad83acacb8426474ee85dd80",
  "2df962d37ee229c547fb4ebef038a1eaecd0cd6f1c109746f4a9c1fa80329254",
  "2f115aa30561266bc5117e5c12d2f4ec1b238cee5fd8f102a91fe8b2fb63c5e0",
  "300982fbe28b43257d56bd8ba0a6f19d5cbd7cb9409b27764ccc75260379a2e7",
  "35b5b4cea1f329d9716d48781aede7c38ae4efca52e61030672adf6ef8ed93cd",
  "374298ce07e00296d99b3db8860b6ec7002c54d1b83796799a2686fd5bb0851b",
  "392559f8be5d5c9e9a2533dbb3f88de3566ece990c97069e9a11bbaa5d1d39c9",
  "3a70990a0987e4bfc56cd4faf3e9479e3a2d700ee278dccc224376c65d5c11bc",
  "3c23fe6ed2b9e7f79cf3d6e9c756afba25ed47c5546539933e2d0f32d877cb14",
  "3dd6928ab68e4d654247a47b0d4dda6cffb307314df6f06fb794d861f834d666",
  "40b0e71dffc025dea9e63e8bd9e3081bd5f258c9254a658f273bb74e85bd78df",
  "42918bcc531588a6ba0387bc1ddc30176c08c390532074a8685f118bdea05a48",
  "44233d3b357ece52de75ac3e8ca3fd00af8fabb62b213cb1a4f4aedeeccaa654",
  "475205a033b000a55a46f33afa3b5c151168c6ce414bdf9478ff2f97788e37a7",
  "4869853e2d843fa52e21b9a86e83f556ee26f2ce1942366860fa6aebf869e983",
  "4b5ede9227b5310dcfc0c859a1283d5896eba4be15dc3ad527f510013d6dbcda",
  "4ef97e64a6986a6dfe490005d653203c72df3e4fcd0d51458d5c27975f4358d5",
  "5175d72f596bd638bfd0d0512efe71d35ed146b8f3c9c71831334b04015a51c5",
  "530ba61cb91092870520bfb351babcf75eb3dc7640f166f103540d9f3aa1adbf",
  "55947ba23531728b269ca3db67f8aaf30cb52d65648b33a4740a39c7a6f2782e",
  "576ba7c2e4abb7184ca409154dbbbd5306c1a80747fbce4148ea6271fd21e776",
  "57a4674dc1e772291c45d703d128ad13011e4dd769b1a756fea107431072de8a",
  "57de4cf40144bdf7d00010f2f5557a7d642c2b9705309bfade167dd313e2ca93",
  "5ab3eefb404f51f4b55effb1f48aacf7fe7512a616680632bf9c5a8d4a6a9f93",
  "5cae769aa4ea01b6cab047a77f708020b4aa68536114491329dd1f3ceb403669",
  "5e7d6d6870a1281316eaf0e9694a9fc811747c992b923ba36de7c47a45bb9c59",
  "5e884898da28047151d0e56f8dc6292773603d0d6aabbdd62a11ef721d1542d8",
  "60412f64d2de33f2a2ae373072c16bf8d191f72c26c6d616515c97ea618e7072",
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
  "75fdc13815609124c2f76fb4a86ad6b011a6fd5ac723517a7679fd63d43392f7",
  "7d3c6b8d51ac8ec79a2adbf98045944f934c1279a57f689cd5ce997fc223b48e",
  "7d8f4efd71c08133a8c332b4dd3c9bbe0dc7cf9ec55351eb2cd9536ffb7dee8f",
  "7ec5503b4872b25b129726ea0bf10296891e06f16a02475edfa5a443bec5b0f9",
  "7eedf57ebef3cf8f671adecd0ebbc265a88190022736057f8d4a7b94d03e6007",
  "80332007feae7b78d14cb58d15fe5c1c7adaa1103a2fdda012e54bc8526c0da8",
  "8178ac72b28d77fcb851fcd301583182bd05d9663ed2ec8131e60f057c2795f7",
  "82a6efe2a510cb14424949f646aae7944385b00654496d02acc5405b73316788",
  "82c3b49a39c0766965884041f2b5a6424afb5c2403584f7cd57ab653f8ef7210",
  "880c6286ffa401d1f96fbcc663e7d270007bc32950d929223f4d019cef9b5c87",
  "886ad5c2e53f3788f3a61c462bf4e8e12f055adb0ca9f38fbc1354e0275d4c6f",
  "8c4efe2323df4e806266aa3868f001500bbb4364c26a29005b5b6b381ec75097",
  "8d694534f69537a8e9ebc818e6bf17e4a7c135f1adbb018456f6020ef00d4831",
  "8dd50c6951151d7362a78a768dc7a325e44533e8c2d32dbc5e1dc9afaa9262d2",
  "8ea090b5a2e92ab5af053a3ac6270039589e020bf40148d130b74df2e48d3971",
  "900362172d2723613236a29e3719e597038a0e71711270dbdf5588f4f4e3896b",
  "94ec70aa889585c42da69bb40f73e01187b9eeed6eb78ee20e6f2c033583203c",
  "9822f98a7c35610041ccc27ef502ee91670d773bb020a4b4cf2e8229c26fb89a",
  "9af211329b2fc82e5efe906062c730082819b23fe8394bc435e0b1bf0458eb54",
  "9b22d8cf147f12fdd3340b91e4a4e9acf998f71ac3849563a032bef84ff07c00",
  "9c2f7f2c69f91be9c07e433180170d05d81e6c9ef6df77c3bb89ce62078cfd29",
  "9e343bcfba4cb6b971aa00376a9aa443d1a3c0487a73a4311d87163a9addf492",
  "a0377e0fa2627a2d46e1555cb8664dc1f8e7b95b01af3b9b252f56f32ae58bce",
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
  "c0b5b6c8e36b26418b606d25ef62f145bb03b439d103487f3e85c4be34e7013b",
  "c1122c588e9dfb7bbf72185c2c46ef2215a6c7a94c490e7b3f6b177acb9abedc",
  "c23c23a7c71feb7e0bd8f3b0d1eb5603df23a831bb6a4ec36a407f571e02df43",
  "c379aa8c5346bc68ad2efa78810782d6c52a2bacc5f47668be8b4d8e664b324e",
  "c3e37b6e435bb85f151565bce003e836db4673248c6772ee010432ffdc4cf2c5",
  "c52ea77018bc3c2802595c69bdc4f9dd3465fc0802662fbc2e25c92d57c9522f",
  "c70eca6b0f88f44d81a41311647e50fda1ac454ec04ffd442b0eb4743a993131",
  "caea77cb1b0ed766ad1bd9c2fea6e7474c41fadd16e4cc3d27599a043e2f7139",
  "cc1d3b0234846714b0aeda6cc34b057b4305bb83dd447fb88f816efeb59a4e96",
  "cece8a9cecfb6c7e7ee4f3346d5e2544138bfb6e33bec6042a17333a4d3180b0",
  "d0114e64ef85c8f1002341ba206d9b24e1a9157baa8af670081f50ef61f779c3",
  "d48657d89f5c4f8ab15d1435abcc9aede378938a966f6d50e7df7160f2e674b6",
  "d63516bc98983230cc2f6dff6e9c746d0b15e70026f924131114fdef35c11f83",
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
  "ff440b71efa89943fc99d004692505be563006033fe5340c127ec3936be7400a"
 ],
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
 "labels_verbatim_v1": {
  "D0949": [
   "143bab14514186cf08589afabf730a15b62cabd493ce150798b5b084f2102d68",
   "b27e30397643573ab6c37776d4bea6de5b47ca037a0e4d15fff67a1c50d7ca47",
   "2ef72e4ac24942b59039863b71d8e41c6b372ed7d15de94e826b73d42f73dd03",
   "6483eb520e39fb6fdabf4063d68bc9c5293231171bf4c4f6be5b0e2b9dc0bfd2",
   "04ff076ab93affb7c07117256a30574890f849c666afcf66adc78b344ca8bd73",
   "7d3b77babe7c9ca96c1f9322a79eeb7bdd103651f87b80cffef149f3cbf42517",
   "ea9727779e45d4e62af219874cb4e418c68826d6581a05d0fbb1bf33fb94ff2a",
   "20944a756747fcb887300d83e22a04e1302a7ccd6f69bcfa569374d520cad459"
  ],
  "D0951": [
   "143bab14514186cf08589afabf730a15b62cabd493ce150798b5b084f2102d68",
   "b27e30397643573ab6c37776d4bea6de5b47ca037a0e4d15fff67a1c50d7ca47",
   "2ef72e4ac24942b59039863b71d8e41c6b372ed7d15de94e826b73d42f73dd03",
   "6483eb520e39fb6fdabf4063d68bc9c5293231171bf4c4f6be5b0e2b9dc0bfd2",
   "04ff076ab93affb7c07117256a30574890f849c666afcf66adc78b344ca8bd73",
   "7d3b77babe7c9ca96c1f9322a79eeb7bdd103651f87b80cffef149f3cbf42517",
   "ea9727779e45d4e62af219874cb4e418c68826d6581a05d0fbb1bf33fb94ff2a",
   "20944a756747fcb887300d83e22a04e1302a7ccd6f69bcfa569374d520cad459",
   "9405399d8bfc0096a3a9d8c41fb8b1c70ba4ae0968e989cb566455bbe6a9857f"
  ]
 },
 "certified_file_sha256": "e9efe936115e1ef79d915f4337731405f248596f147e4ce391048edbe43c8d15",
 "certified_digests": {
  "per_graph": {
   "values_GeV-2": "1fc38fea1d746669077c7cd34c060ef98f38868ce9282fdc691f4c4ae94021f1"
  }
 },
 "v1": {
  "layout": "order_comp",
  "values_digest": "41312173910855032802c002d297c69110eaa7bfff939375c557eeb9ad9d1fe9",
  "results_json_sha256": "a599f9f7a475374fe387744accf917a92f24f7fd9826108385e2c7933112ab75",
  "MANIFEST_sha256_file_sha256": "7f0a5cf0fc3be8618e02ed3f6e3fd6b84ca6c46c43d3e84cb045d974f8af54ed",
  "MANIFEST_sha256_lines": [
   "0cfb03ad9793e0c97454726f18e352dcace72695e9519687cc0c8a076e5349e3  README.md",
   "a599f9f7a475374fe387744accf917a92f24f7fd9826108385e2c7933112ab75  results.json",
   "369bc54d5f73e438bc04c43aa20e8630cf233fb5d461b0a06bff14b960644ee4  verify.py"
  ],
  "README_md_sha256": "0cfb03ad9793e0c97454726f18e352dcace72695e9519687cc0c8a076e5349e3",
  "verify_py_sha256": "369bc54d5f73e438bc04c43aa20e8630cf233fb5d461b0a06bff14b960644ee4"
 }
}""")

KIND = CONFIG["kind"]                      # "errata" or "new"
CONVS = CONFIG["conventions"]
COMPS = CONFIG["components"]
MAIN_ORDERS = CONFIG["main_orders"]        # science orders shipped in values_GeV-2
NONZERO = CONFIG["nonzero_orders"]
ZERO = CONFIG["zero_orders"]

# ---------------------------------------------------------------- exact constants
M_T = Fraction(3048725841497293, 17592186044416)     # binary64(173.3), exact rational
assert float(M_T) == 173.3
MT = Dec(M_T.numerator) / Dec(M_T.denominator)
PI = Dec("3.14159265358979323846264338327950288419716939937510582097494459230781640628620899862803482534211706798")
GAMMA_E = Dec("0.5772156649015328606065120900824024310421593359399235988057672348848677267776646709369470632917467495")
L_MU = -4 * MT.ln()                                   # L = 2 ln(1 GeV^2 / m_t^2)
SHIFT = {CONVS[0]: Dec(0), CONVS[1]: 2 * GAMMA_E, CONVS[2]: L_MU, CONVS[3]: 2 * GAMMA_E + L_MU}
NORM_PHYS = Dec(2) / ((16 * PI * PI) ** 2 * MT * MT)  # 2 / ((16 pi^2)^2 m_t^2) GeV^-2

# ---------------------------------------------------------------- privacy (sha256 digests only)
BANNED_TOKEN = frozenset(CONFIG["banned_token_sha"])
BANNED_ROOT = frozenset(CONFIG["banned_root_sha"])
AT_SHA = "c3641f8544d7c02f3580b07c0f9887f0c6a27ff5ab1d4a3e29caf197cfc299ae"
TILDE_SHA = "7ace431cb61584cb9b8dc7ec08cf38ac0a2d649660be86d349fb43108b542fa4"
TOKEN_RE = re.compile(r"[a-z0-9_]+")
HEX_RE = re.compile(r"[0-9a-f]{8,}")
ROOT_RE = re.compile(r"/([A-Za-z_]+)/")
DOUBLE_RE = re.compile(r"(?<![A-Za-z0-9])([A-Za-z])\1(?![A-Za-z0-9])")
JOBNUM_RE = re.compile(r"(?<![\w./+-])(?![012]{8}(?![\w/]))[0-9]{7,9}(?![\w/.])")
SCHEME_ABBR = chr(72) + chr(86)                       # the two-letter scheme abbreviation, never written out here
SCHEME_ABBR_RE = re.compile(r"(?<![A-Za-z0-9])" + SCHEME_ABBR + r"(?![A-Za-z0-9])")
FORBIDDEN_PROSE = [bytes.fromhex(h).decode() for h in CONFIG["forbidden_prose_hex"]]   # redundant-2 phrasings, hex-encoded
EMAIL_RE = re.compile(r"[A-Za-z0-9._%+-]+" + chr(64) + r"[A-Za-z0-9.-]+\.[A-Za-z]{2,}")


def sha(b):
    return hashlib.sha256(b).hexdigest()


def sha_s(s):
    return sha(s.encode())


CANARY = "canary" + sha_s(CONFIG["package"] + "/canary")[:10]
BANNED_TOKEN = BANNED_TOKEN | {sha_s(CANARY)}


def private(b):
    t = b.decode("utf-8", "replace")
    low = t.lower()
    toks = set(TOKEN_RE.findall(low)) | set(re.findall(r"[a-z0-9]+", low))
    toks |= {w[:8] for w in toks if HEX_RE.fullmatch(w)}
    if any(sha_s(w) in BANNED_TOKEN for w in toks):
        return "private word"
    if any(sha_s(w.lower()) in BANNED_ROOT for w in set(ROOT_RE.findall(t))):
        return "private path root"
    if EMAIL_RE.search(t) or any(sha_s(ch) == AT_SHA for ch in set(t)):
        return "at-sign / e-mail"
    tl = [ch for ch in set(t) if sha_s(ch) == TILDE_SHA]
    if tl and (tl[0] + "/") in t:
        return "home-relative path"
    if any(m.group(0).lower() != "gg" for m in DOUBLE_RE.finditer(t)):
        return "doubled-letter label"
    if JOBNUM_RE.search(t):
        return "job-identifier-like number"
    return None


def canon(o):
    return json.dumps(o, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode()


def half_ulp(s, digits=46):
    d = Dec(s)
    if d == 0:
        return Dec(0)
    return Dec(5) * Dec(10) ** (d.adjusted() - digits)


def sigdigits(s):
    return len(Dec(s).as_tuple().digits)


def frac(s):
    return Fraction(Dec(s))


# ---------------------------------------------------------------- context
class Ctx:
    def __init__(self):
        self.files = {}
        for p in sorted(HERE.iterdir()):
            if p.is_file() and not p.name.startswith(".") and p.suffix != ".pyc":
                self.files[p.name] = p.read_bytes()
        self.res = json.loads(self.files["results.json"].decode())
        self.extra = {}
        self.siblings = {}
        bench = HERE.parent
        for d in sorted(bench.iterdir()) if bench.is_dir() else []:
            if d == HERE or not d.is_dir():
                continue
            f = d / "results.json"
            if f.is_file():
                try:
                    self.siblings[d.name] = json.loads(f.read_text())
                except Exception:
                    self.siblings[d.name] = None

    def readme(self):
        return self.files.get("README.md", b"").decode("utf-8", "replace")

    def graphs(self):
        return self.res.get("graphs", [])

    def g(self, name):
        for x in self.graphs():
            if x.get("display_name") == name:
                return x
        raise KeyError(name)


def res(out, name, bad, compared, measured):
    m = dict(measured)
    m["failures"] = [repr(b)[:300] for b in bad[:20]]
    m["n_failures"] = len(bad)
    out[name] = {"pass": not bad and compared > 0, "compared": compared, "measured": m}


def all_tables(g):
    """yield (conv, comp, order, entry) over the shipped science orders and, for the new package, the diagnostic orders."""
    for blk in ("values_GeV-2", "diagnostic_orders"):
        tab = g.get(blk)
        if tab is None:
            continue
        for conv in CONVS:
            for comp in COMPS:
                for o, e in tab[conv][comp].items():
                    yield blk, conv, comp, o, e


def is_zero_entry(e):
    return "bound" in e


def unc_of(e):
    return Dec(e["bound"]) if is_zero_entry(e) else Dec(e["u_abs"])


def val_of(e):
    return Dec(e["value"])


def series(g, conv, comp):
    s = {}
    for blk in ("values_GeV-2", "diagnostic_orders"):
        tab = g.get(blk)
        if tab is None:
            continue
        for o, e in tab[conv][comp].items():
            s[int(o)] = e
    return s


def exp_coeffs(d, n):
    c = [Dec(1)]
    for k in range(1, n + 1):
        c.append(c[-1] * d / k)
    return c


# ============================================================================================ checks
def check_manifest(ctx, out):
    bad = []
    man = ctx.files.get("MANIFEST.sha256", b"").decode()
    listed = {}
    for line in man.splitlines():
        if line.strip():
            h, n = line.split(None, 1)
            listed[n.strip()] = h
    shipped = sorted(k for k in ctx.files if k != "MANIFEST.sha256")
    if sorted(listed) != shipped or sorted(listed) != sorted(CONFIG["files"]):
        bad.append(("file set", sorted(listed), shipped))
    for n, h in listed.items():
        if n in ctx.files and sha(ctx.files[n]) != h:
            bad.append(("sha256 mismatch", n))
    res(out, "manifest", bad, len(listed), {"files": len(listed)})


def check_inventory(ctx, out):
    bad = []
    r = ctx.res
    exp = {(x["stable_id"], x["cell"]): x["display_name"] for x in CONFIG["graphs"]}
    got = [(g.get("stable_id"), g.get("cell")) for g in ctx.graphs()]
    if sorted(got) != sorted(exp) or len(set(got)) != len(got):
        bad.append(("keys", got))
    if len({g.get("stable_id") for g in ctx.graphs()}) != len(ctx.graphs()):
        bad.append("duplicate stable_id")
    for g in ctx.graphs():
        k = (g.get("stable_id"), g.get("cell"))
        if exp.get(k) != g.get("display_name"):
            bad.append(("display name", k, g.get("display_name")))
        if g.get("key") != "%s|%s" % k:
            bad.append(("key field", g.get("key")))
        if g.get("decision") != "release-with-label":
            bad.append(("decision", g.get("display_name"), g.get("decision")))
        if g.get("integral_family") != "Md5b063bf99" or g.get("n_l_power") != "n_l^1":
            bad.append(("family / n_l", g.get("display_name")))
    if r.get("release_counts") != {"release": 0, "release-with-label": 2, "withhold": 0}:
        bad.append(("release_counts", r.get("release_counts")))
    for c in CONFIG["clashes"]:
        if any(g.get("stable_id") == c["other_stable_id"] for g in ctx.graphs()):
            bad.append(("gg-two_loop_born-0 clash graph present", c["other_stable_id"]))
        if any(g.get("cell") == c["other_cell"] for g in ctx.graphs()):
            bad.append(("wrong cell", c["other_cell"]))
    if r.get("package") != CONFIG["package"] or r.get("schema") != CONFIG["schema"]:
        bad.append(("package / schema", r.get("package"), r.get("schema")))
    res(out, "inventory", bad, len(exp), {"graphs": len(got)})


def check_certified_invariance(ctx, out):
    bad = []
    pins = CONFIG["certified_digests"]
    n = 0
    for g in ctx.graphs():
        for blk, h in pins["per_graph"].items():
            n += 1
            if sha(canon(g.get(blk))) != h:
                bad.append(("table digest", g.get("display_name"), blk))
    for blk, h in pins.get("top_level", {}).items():
        n += 1
        if sha(canon(ctx.res.get(blk))) != h:
            bad.append(("top-level block digest", blk))
    cert = ctx.res.get("certified_table", {})
    if cert.get("file_sha256") != CONFIG["certified_file_sha256"]:
        bad.append(("certified file sha256", cert.get("file_sha256")))
    res(out, "certified_invariance", bad, n, {"rule": "sha256 of canonical JSON of every shipped value table equals the digest of the certified table"})


def check_pair_identity(ctx, out):
    bad = []
    a, b = CONFIG["pair"]
    n = 0
    try:
        ga, gb = ctx.g(a), ctx.g(b)
        for blk in ("values_GeV-2", "diagnostic_orders"):
            if blk in ga or blk in gb:
                n += 1
                if canon(ga.get(blk)) != canon(gb.get(blk)):
                    bad.append(("tables differ", blk))
    except KeyError as e:
        bad.append(("missing graph", str(e)))
    res(out, "pair_identity", bad, n, {"identity": "%s == %s in every chart, component and order" % (b, a)})


def _chain(e, tot, d35, d18, bad, tag):
    T, A, B = Dec(e[tot]), Dec(e[d35]), Dec(e[d18])
    if not (T > 0):
        bad.append((tag, "non-positive total"))
    if A < T:
        bad.append((tag, "35-digit value below total"))
    if sigdigits(e[d35]) > 35 or A - T >= Dec(10) ** (T.adjusted() - 34):
        bad.append((tag, "35-digit value is not the ceiling of the total"))
    if B < A:
        bad.append((tag, "printed value below 35-digit value"))
    if sigdigits(e[d18]) > 18:
        bad.append((tag, "printed value has more than 18 digits"))
    if Dec(float(e[d18])) < A:
        bad.append((tag, "binary64 of printed value below 35-digit value"))


def check_outward_rounding(ctx, out):
    bad = []
    n = 0
    for g in ctx.graphs():
        for blk, conv, comp, o, e in all_tables(g):
            if is_zero_entry(e):
                continue
            n += 1
            tag = (g.get("display_name"), blk, conv, comp, o)
            try:
                _chain(e, "u_total", "u_abs_35d", "u_abs", bad, tag)
                if Dec(e["u_total"]) < half_ulp(e["value"]):
                    bad.append((tag, "total below half-ULP of the 46-digit value"))
            except Exception as x:
                bad.append((tag, "malformed", repr(x)))
    res(out, "outward_rounding", bad, n, {"rule": "u_total > 0, >= half-ULP; u_abs_35d = ceil35(u_total); u_abs (<= 18 digits) and its binary64 >= u_abs_35d"})


def check_zero_floor(ctx, out):
    bad = []
    n = 0
    for g in ctx.graphs():
        for blk, conv, comp, o, e in all_tables(g):
            if not is_zero_entry(e):
                continue
            n += 1
            tag = (g.get("display_name"), blk, conv, comp, o)
            try:
                if e["value"] != "0":
                    bad.append((tag, "zero order not shipped as 0"))
                if e.get("class") not in CONFIG["zero_classes"]:
                    bad.append((tag, "class", e.get("class")))
                _chain(e, "bound_total", "bound_35d", "bound", bad, tag)
                for rk in ("computed_residual", "computed_residual_divided"):
                    if rk in e and abs(Dec(e[rk])) > Dec(e["bound_total"]):
                        bad.append((tag, "residual exceeds bound"))
                if "residual_le_propagated_u" in e and e["residual_le_propagated_u"] is not True:
                    bad.append((tag, "residual_le_propagated_u false"))
            except Exception as x:
                bad.append((tag, "malformed", repr(x)))
    if set(o for o in ZERO) != set(o for o in MAIN_ORDERS if o not in NONZERO):
        bad.append("order classes")
    res(out, "zero_floor", bad, n, {"rule": "value '0'; bound_total >= |computed residual|; bound_35d = ceil35; printed bound and its binary64 >= bound_35d"})


def check_chart_transport(ctx, out):
    bad = []
    n = 0
    worst = Dec(0)
    for g in ctx.graphs():
        for comp in COMPS:
            ser = {c: series(g, c, comp) for c in CONVS}
            lo = min(min(s) for s in ser.values())
            for ca in CONVS:
                for cb in CONVS:
                    if ca == cb:
                        continue
                    coef = exp_coeffs(SHIFT[cb] - SHIFT[ca], 12)
                    for o in MAIN_ORDERS:
                        t = int(o)
                        pred = Dec(0)
                        tol = unc_of(ser[cb][t])
                        for k in range(0, t - lo + 1):
                            x = ser[ca].get(t - k)
                            if x is None:
                                continue
                            pred += coef[k] * val_of(x)
                            tol += abs(coef[k]) * unc_of(x)
                        d = abs(pred - val_of(ser[cb][t]))
                        n += 1
                        r = d / tol
                        worst = max(worst, r)
                        if d > tol:
                            bad.append((g.get("display_name"), comp, ca, cb, o, "%.3e" % r))
    res(out, "chart_transport", bad, n, {"worst_ratio_|pred-y|/(u_y+sum|c_k|u_x)": "%.3e" % worst,
        "rule": "raw <-> exp and mu=m_t <-> mu^2=1GeV^2, 12 ordered chart pairs, both components, 120-digit decimals"})


def check_labels(ctx, out):
    bad = []
    want = CONFIG["label_sha256"]
    top = ctx.res.get("required_labels_verbatim", [])
    if [sha_s(x) for x in top] != want:
        bad.append("top-level required_labels_verbatim")
    for g in ctx.graphs():
        if [sha_s(x) for x in g.get("required_labels_verbatim", [])] != want:
            bad.append(("graph labels", g.get("display_name")))
        if "labels_verbatim_v1" in CONFIG and [sha_s(x) for x in g.get("labels_verbatim_v1", [])] != CONFIG["labels_verbatim_v1"].get(g.get("display_name")):
            bad.append(("v1 labels", g.get("display_name")))
    t = ctx.readme()
    for x in top:
        if sha_s(x) in want and ("> " + x) not in t:
            bad.append(("README missing label", x[:60]))
    res(out, "labels", bad, len(want) * (1 + len(ctx.graphs())), {"labels": len(want)})


def check_prose(ctx, out):
    bad = []
    texts = {"README.md": ctx.readme(), "results.json": ctx.files.get("results.json", b"").decode("utf-8", "replace")}
    texts["results.json(parsed)"] = json.dumps(ctx.res, ensure_ascii=False)
    for k, t in list(texts.items()) + list({n: b.decode("utf-8", "replace") for n, b in ctx.extra.items()}.items()):
        if SCHEME_ABBR_RE.search(t):
            bad.append((k, "bare scheme abbreviation"))
        for pat in FORBIDDEN_PROSE:
            if pat in t:
                bad.append((k, "redundant factor 2 in front of NORM_phys"))
    for k in ("README.md", "results.json(parsed)"):
        if "'t Hooft-Veltman" not in texts[k]:
            bad.append((k, "scheme not named as 't Hooft-Veltman"))
    conv = ctx.res.get("conventions", {})
    for comp, s in CONFIG["convention_statements"].items():
        if conv.get(comp) != s:
            bad.append(("conventions", comp))
    res(out, "prose", bad, len(texts) + len(CONFIG["convention_statements"]), {})


def check_disjoint(ctx, out):
    bad = []
    mine = {g.get("stable_id"): g.get("cell") for g in ctx.graphs()}
    scanned = 0

    def walk(o, pkg):
        if isinstance(o, dict):
            sid = o.get("stable_id", o.get("graph_id"))
            if sid in mine and o.get("cell") == mine[sid]:
                bad.append(("(stable_id, cell) released in benchmarks/" + pkg, sid))
            k = o.get("key")
            if isinstance(k, str) and k in {"%s|%s" % kv for kv in mine.items()}:
                bad.append(("key released in benchmarks/" + pkg, k))
            for v in o.values():
                walk(v, pkg)
        elif isinstance(o, list):
            for v in o:
                walk(v, pkg)

    for name, d in sorted(ctx.siblings.items()):
        if d is None:
            continue
        scanned += 1
        walk(d, name)
    res(out, "disjoint", bad, max(scanned, 1), {"sibling_packages_scanned": scanned,
        "rule": "no (stable_id, cell) of this package in the results.json of any other benchmarks/* package present (0 scanned when shipped alone)"})


def check_privacy(ctx, out):
    bad = []
    for rel, b in sorted(ctx.files.items()) + sorted(ctx.extra.items()):
        for what, data in (("path", rel.encode()), ("content", b)):
            hit = private(data)
            if hit:
                bad.append((rel, what, hit))
    res(out, "privacy", bad, len(ctx.files) + len(ctx.extra), {"hits": len(bad)})


def check_readme(ctx, out):
    bad = []
    t = ctx.readme()
    for x in CONFIG["graphs"]:
        if x["display_name"] not in t or x["stable_id"] not in t:
            bad.append(("README missing graph", x["display_name"]))
    for st in CONFIG["readme_statements"]:
        if st not in t:
            bad.append(("README missing statement", st[:80]))
    res(out, "readme", bad, len(CONFIG["graphs"]) + len(CONFIG["readme_statements"]), {})


# ---------------------------------------------------------------- errata-only checks
def check_erratum_exact(ctx, out):
    """v2 = v1 / m_t exactly (to half-ULP of the 46-digit v2 value); u_v2 and bounds cover u_v1 / m_t and the rounding."""
    bad = []
    n = 0
    worst = Fraction(0)
    er = ctx.res.get("erratum", {})
    v1 = er.get("superseded_v1_values_GeV-2_verbatim")
    if sha(canon(v1)) != CONFIG["v1"]["values_digest"]:
        bad.append("superseded v1 table is not the verbatim v1 table")
    for g in ctx.graphs():
        for conv in CONVS:
            for comp in COMPS:
                for o in MAIN_ORDERS:
                    n += 1
                    tag = (g.get("display_name"), conv, comp, o)
                    try:
                        e = g["values_GeV-2"][conv][comp][o]
                        val1, u1, kind1 = v1_cell(v1, conv, comp, o)
                        if Dec(e["public_value"]) != Dec(val1):
                            bad.append((tag, "public_value differs from v1"))
                        q = frac(val1) / M_T
                        if is_zero_entry(e):
                            qb = u1 / M_T
                            if frac(e["bound_35d"]) < qb:
                                bad.append((tag, "outward bound below v1 bound / m_t"))
                            if abs(frac(e["bound_total"]) - qb) > frac(half_ulp(e["bound_total"])):
                                bad.append((tag, "bound_total is not v1 bound / m_t"))
                            if "computed_residual_divided" in e:
                                d = abs(frac(e["computed_residual_divided"]) - q)
                                if d > frac(half_ulp(e["computed_residual_divided"])):
                                    bad.append((tag, "residual is not v1 residual / m_t"))
                        else:
                            d = abs(frac(e["value"]) - q)
                            if q != 0:
                                worst = max(worst, d / abs(q))
                            if d > frac(half_ulp(e["value"])):
                                bad.append((tag, "value is not v1 / m_t"))
                            if frac(e["u_total"]) < u1 / M_T + d:
                                bad.append((tag, "u_total below u_v1 / m_t + rounding"))
                    except Exception as x:
                        bad.append((tag, "malformed", repr(x)))
    res(out, "erratum_exact", bad, n, {"max_rel_|v2 - v1/m_t|": "%.3e" % float(worst), "m_t": "3048725841497293/17592186044416"})


def check_erratum_record(ctx, out):
    bad = []
    er = ctx.res.get("erratum", {})
    sv = er.get("superseded_v1", {})
    v = CONFIG["v1"]
    for k in ("results_json_sha256", "MANIFEST_sha256_file_sha256", "README_md_sha256", "verify_py_sha256"):
        if sv.get(k) != v[k]:
            bad.append(("superseded v1", k))
    if sv.get("MANIFEST_sha256_lines") != v["MANIFEST_sha256_lines"]:
        bad.append("superseded v1 manifest lines")
    if er.get("version") != "v1 -> v2" or ctx.res.get("version") != "v2":
        bad.append("version")
    t = ctx.readme()
    if "## Erratum (v1 -> v2)" not in t:
        bad.append("README erratum section")
    for k in ("results_json_sha256", "MANIFEST_sha256_file_sha256"):
        if v[k] not in t:
            bad.append(("README missing superseded sha256", k))
    res(out, "erratum_record", bad, 8, {})


def v1_cell(v1, conv, comp, o):
    """(value string, uncertainty-or-bound Fraction, kind) of the superseded v1 cell, read from its native v1 layout."""
    if CONFIG["v1"]["layout"] == "comp_order":
        e = v1[conv][comp][o]
        if "bound" in e:
            return e["value"], frac(repr(e["bound"])), "bound"
        return e["value"], frac(repr(e["uncertainty"])), "u"
    e = v1[conv][o]
    s = e["value"] if comp == COMPS[0] else e["second_component"]
    if "shipped_as" in e:
        return s, frac(e["shipped_as"].split("+-")[1].strip()), "bound"
    return s, frac(e["shipped_uncertainty_abs"]), "u"


# ---------------------------------------------------------------- new-package-only checks
def check_normalisation(ctx, out):
    bad = []
    n = 0
    conv = ctx.res.get("conventions", {})
    try:
        nv = conv["NORM_phys_value"]
        n += 1
        if abs(Dec(nv) - NORM_PHYS) > half_ulp(nv):
            bad.append(("NORM_phys_value is not 2/((16 pi^2)^2 m_t^2)", nv))
        comps = ctx.res["bare_uncertainty_components"]
        part = {COMPS[0]: "Im", COMPS[1]: "Re"}
        g = ctx.graphs()[0]
        for comp in COMPS:
            ser = series(g, CONVS[0], comp)
            for o, blk in comps.items():
                c = blk[part[comp]]
                n += 1
                tot = Dec(c["total_10x_sum"])
                s = sum(Dec(c[k]) for k in c if k not in ("total_10x_sum", "total_over_route_only", "true_relative_digits"))
                if abs(tot - 10 * s) > tot * Dec("1e-40"):
                    bad.append(("10x rule", comp, o))
                e = ser[int(o)]
                floor = tot * Dec(nv)
                if is_zero_entry(e):
                    if Dec(e["bound_35d"]) < floor + abs(Dec(e["computed_residual"])):
                        bad.append(("bound below 10x bare model x NORM_phys", comp, o))
                elif Dec(e["u_abs_35d"]) < floor:
                    bad.append(("u below 10x bare model x NORM_phys", comp, o))
        for o, want in CONFIG["digits_labels"].items():
            n += 1
            if "%.2f" % comps[o]["Im"]["true_relative_digits"] != want:
                bad.append(("digits label", o))
        n += 1
        if Dec(comps["-1"]["Im"]["total_over_route_only"]) < Dec("1e17"):
            bad.append("model width vs route spread at eps^-1")
        # route consistency: the central (lower) route is the shipped value; |lower - quadlow| <= u
        rmap = CONFIG["route_chart_keys"]
        routes = ctx.res["routes_GeV-2_both"]
        for gg_ in ctx.graphs():
            for cv in CONVS:
                for comp in COMPS:
                    for t, e in series(gg_, cv, comp).items():
                        lo = routes["lower"][rmap[cv]][comp].get(str(t))
                        ql = routes["quadlow"][rmap[cv]][comp].get(str(t))
                        if lo is None:
                            continue
                        n += 1
                        shipped = e.get("computed_residual") if is_zero_entry(e) else e["value"]
                        if shipped != lo:
                            bad.append(("central value is not the lower route", gg_.get("display_name"), cv, comp, t))
                        if abs(Dec(lo) - Dec(ql)) > unc_of(e):
                            bad.append(("route spread exceeds u", cv, comp, t))
    except Exception as x:
        bad.append(("malformed", repr(x)))
    res(out, "normalisation", bad, n, {"NORM_phys": "%.40e" % NORM_PHYS,
        "rule": "NORM_phys exact; u >= 10x bare model x NORM_phys; central = lower route; |lower - quadlow| <= u; digit labels"})


COMMON = [check_manifest, check_inventory, check_certified_invariance, check_pair_identity, check_outward_rounding,
          check_zero_floor, check_chart_transport, check_labels, check_prose, check_disjoint, check_privacy, check_readme]
CHECKS = COMMON + ([check_erratum_exact, check_erratum_record] if KIND == "errata" else [check_normalisation])


def run_checks(ctx):
    out = {}
    for f in CHECKS:
        try:
            f(ctx, out)
        except Exception as e:
            out[f.__name__[6:]] = {"pass": False, "compared": 0, "measured": {"failures": ["exception: %r" % (e,)]}}
    return out


# ============================================================================================ negative controls
def _cell(ctx, name, conv, comp, o):
    return ctx.g(name)["values_GeV-2"][conv][comp][o]


def _shift(s, k):
    d = Dec(s)
    return "%.45e" % (d + k * half_ulp(s) * 2)


A, B = CONFIG["pair"]


def ctl_central_shift(ctx):
    e = _cell(ctx, A, CONVS[0], COMPS[0], "0")
    e["value"] = "%.45e" % (Dec(e["value"]) + 100 * Dec(e["u_abs"]))
    ctx.g(B)["values_GeV-2"] = copy.deepcopy(ctx.g(A)["values_GeV-2"])


def ctl_u_abs_one_ulp(ctx):
    for g in ctx.graphs():
        for o in NONZERO:
            e = g["values_GeV-2"][CONVS[0]][COMPS[0]][o]
            e["u_abs"] = "%.17e" % math.nextafter(float(Dec(e["u_abs_35d"])), 0.0)


def ctl_zero_floor_breach(ctx):
    for g in ctx.graphs():
        e = g["values_GeV-2"][CONVS[0]][COMPS[0]][ZERO[-1]]
        for k in ("bound_total", "bound_35d", "bound"):
            e[k] = "%.17e" % (float(Dec(e[k])) * 1e-12)


def ctl_chart_corruption(ctx):
    for g in ctx.graphs():
        e = g["values_GeV-2"][CONVS[1]][COMPS[1]]["0"]
        e["value"] = "%.45e" % (Dec(e["value"]) + 1000 * Dec(e["u_abs"]))


def ctl_pair_break(ctx):
    e = _cell(ctx, B, CONVS[2], COMPS[1], "-1")
    e["value"] = "%.45e" % (-Dec(e["value"]))


def ctl_manifest_tamper(ctx):
    ctx.files["MANIFEST.sha256"] = ctx.files["MANIFEST.sha256"].replace(b"0", b"1", 1)


def ctl_bare_scheme_abbreviation(ctx):
    ctx.extra["README.md+extra"] = ("scheme: " + SCHEME_ABBR).encode()


def ctl_label_drop(ctx):
    ctx.res["required_labels_verbatim"] = ctx.res["required_labels_verbatim"][:-1]
    for g in ctx.graphs():
        g["required_labels_verbatim"] = g["required_labels_verbatim"][:-1]


def ctl_privacy_canary(ctx):
    ctx.extra["README.md+extra"] = ("note " + CANARY + " and someone" + chr(64) + "example.org").encode()


def ctl_overlap(ctx):
    g = ctx.graphs()[0]
    ctx.siblings["simulated-sibling"] = {"graphs": [{"stable_id": g["stable_id"], "cell": g["cell"]}]}


def ctl_missing_mt_factor(ctx):
    if KIND == "errata":
        for g in ctx.graphs():
            for o in NONZERO:
                e = g["values_GeV-2"][CONVS[0]][COMPS[0]][o]
                e["value"] = "%.45e" % Dec(e["public_value"])
    else:
        ctx.res["conventions"]["NORM_phys_value"] = "%.45e" % (Dec(ctx.res["conventions"]["NORM_phys_value"]) * MT)
        for g in ctx.graphs():
            for blk, conv, comp, o, e in all_tables(g):
                if not is_zero_entry(e):
                    e["value"] = "%.45e" % (Dec(e["value"]) * MT)


def ctl_superseded_v1_hash(ctx):
    sv = ctx.res["erratum"]["superseded_v1"]
    sv["results_json_sha256"] = sv["results_json_sha256"][::-1]


def ctl_v1_table_tamper(ctx):
    v1 = ctx.res["erratum"]["superseded_v1_values_GeV-2_verbatim"]
    e = v1[CONVS[0]][COMPS[0]]["0"] if CONFIG["v1"]["layout"] == "comp_order" else v1[CONVS[0]]["0"]
    e["value"] = "%.45e" % (Dec(e["value"]) * 2)


def ctl_redundant_two(ctx):
    ctx.res["conventions"][COMPS[0]] = FORBIDDEN_PROSE[0] + " (GeV^-2)"


def ctl_d0937_ne_d0939(ctx):
    e = ctx.g(B)["diagnostic_orders"][CONVS[0]][COMPS[0]]["1"]
    e["value"] = _shift(e["value"], 3)


def ctl_digits_label(ctx):
    ctx.res["bare_uncertainty_components"]["0"]["Im"]["true_relative_digits"] += 0.5


CTL_COMMON = [
    (ctl_central_shift, ["certified_invariance", "chart_transport"]),
    (ctl_u_abs_one_ulp, ["certified_invariance", "outward_rounding"]),
    (ctl_zero_floor_breach, ["certified_invariance", "erratum_exact" if KIND == "errata" else "zero_floor"]),
    (ctl_chart_corruption, ["certified_invariance", "chart_transport"]),
    (ctl_pair_break, ["certified_invariance", "pair_identity"]),
    (ctl_manifest_tamper, ["manifest"]),
    (ctl_bare_scheme_abbreviation, ["prose"]),
    (ctl_label_drop, ["labels"]),
    (ctl_privacy_canary, ["privacy"]),
    (ctl_overlap, ["disjoint"]),
]
CTL_ERRATA = [
    (ctl_missing_mt_factor, ["certified_invariance", "erratum_exact"]),
    (ctl_superseded_v1_hash, ["erratum_record"]),
    (ctl_v1_table_tamper, ["erratum_exact"]),
]
CTL_NEW = [
    (ctl_missing_mt_factor, ["certified_invariance", "normalisation"]),
    (ctl_d0937_ne_d0939, ["certified_invariance", "pair_identity"]),
    (ctl_redundant_two, ["prose"]),
    (ctl_digits_label, ["certified_invariance", "normalisation"]),
]
CTL_MUST = CTL_COMMON + (CTL_ERRATA if KIND == "errata" else CTL_NEW)


def run_controls(base):
    out = []
    for fn, must in CTL_MUST:
        ctx = copy.deepcopy(base)
        fn(ctx)
        r = run_checks(ctx)
        failed = sorted(k for k, v in r.items() if not v["pass"])
        out.append({"control": fn.__name__[4:], "must_fail": sorted(must), "failed_checks": failed,
                    "loud": bool(failed) and set(must) <= set(failed)})
    return out


def main():
    args = sys.argv[1:]
    if args[:1] == ["--scan"]:
        hits = {p: private(Path(p).read_bytes()) for p in args[1:]}
        for p, h in hits.items():
            print("%s: %s" % (p, h or "clean"))
        sys.exit(1 if any(hits.values()) or not hits else 0)
    base = Ctx()
    checks = run_checks(base)
    ok_c = all(v["pass"] for v in checks.values())
    controls = run_controls(base) if "--negative-controls" in args else []
    ok_n = all(c["loud"] for c in controls) and (len(controls) == len(CTL_MUST) or "--negative-controls" not in args)
    report = {"package": "benchmarks/" + CONFIG["package"], "all_checks_pass": ok_c, "checks": checks,
              "negative_controls": controls, "negative_controls_loud": sum(c["loud"] for c in controls),
              "negative_controls_run": len(controls), "verdict": "PASS" if ok_c and ok_n else "FAIL"}
    if "--json" in args:
        print(json.dumps(report, indent=1, sort_keys=True))
    else:
        for k, v in checks.items():
            m = v["measured"]
            extra = {x: m[x] for x in m if x.startswith(("worst", "max", "hits", "sibling"))}
            print("%-22s %s  n=%d %s%s" % (k, "PASS" if v["pass"] else "FAIL", v["compared"], "; ".join(m.get("failures", [])[:3]),
                                          (" " + json.dumps(extra)) if extra else ""))
        for c in controls:
            print("negative control %-24s %s  failed=%s" % (c["control"], "LOUD" if c["loud"] else "NOT LOUD", ",".join(c["failed_checks"])))
        print("checks: %d/%d pass; negative controls: %d/%d loud" % (sum(v["pass"] for v in checks.values()), len(checks),
                                                                   sum(c["loud"] for c in controls), len(controls)))
        print("VERDICT:", report["verdict"])
    sys.exit(0 if report["verdict"] == "PASS" else 1)


if __name__ == "__main__":
    main()
