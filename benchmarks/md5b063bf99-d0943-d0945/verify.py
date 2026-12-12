#!/usr/bin/env python3
"""Standard-library verifier of benchmarks/md5b063bf99-d0943-d0945: two gg n_l^1 graphs of the non-planar integral family
Md5b063bf99 (D0943 and D0945, cell gg-two_loop_born-1), both released with label, archived 500 GeV point only.

Run from a checkout, a `git archive` extraction or a sparse clone (no network, no third-party module, writes nothing):
    python3 -B verify.py               # all checks + negative controls; exit 0 = PASS
    python3 -B verify.py --json        # same, machine-readable report on stdout
    python3 -B verify.py --scan FILE   # privacy scan of one extra text file (e.g. a commit message); exit 0 = clean

The privacy rule compares sha256 digests only; this file holds no private word, path root, tag or label in plain text.

Checks:
  manifest       sha256 of every shipped file against MANIFEST.sha256; no unlisted or missing file
  pins           the 3 pinned input records (file and canonical-content sha256), verdict, event, conventions, findings, and the
                 sha256 of each graph's value table; the table also re-hashes, after undoing the one documented field rename, to
                 the canonical digest of the binding release table of the review supplement
  inventory      exactly the 2 expected (stable_id, cell) keys; unique keys and stable ids; cell gg-two_loop_born-1; both
                 release-with-label; 0 withheld; the two gg-two_loop_born-0 graphs with the same display names are absent
  identity       D0945 == D0943 exactly: every value, bound, class, uncertainty and review value, 4 conventions x 2 signed
                 components (value_2ImS, second_component_minus2ReS) x 5 orders
  chart_transport  raw <-> exp and mu=m_t <-> mu^2=1GeV^2 between all 12 ordered convention pairs, both components, in 80-digit
                 decimal arithmetic: eps^-1, eps^0 <= 1e-13 relative; zero orders: transported value inside the target's bound;
                 the eps^-4 bound is convention independent (as the leading order must be)
  zero_orders    eps^-4, eps^-3, eps^-2 VERIFIED-ZERO in both components and all conventions: value exactly 0, shipped as
                 '0 +- bound', 0 < bound <= 2.5e-30 GeV^-2 and <= 1e-22 |eps^0|
  precision      eps^-1, eps^0: uncertainty / |value| <= 1e-20; |value - review_value| / |value| <= 1e-20 and equal to the stated
                 relative difference
  labels         every binding label verbatim (sha256 of each label and of the ordered list pinned per graph)
  review_summary the summarised review numbers (reconstruction, transports, regeneration, identity, Items 1 and 2)
  disjoint       no (stable_id, cell) key and no stable id of this package in any JSON record of another benchmarks/* package
                 directory present (records with stable_id/graph_id and cell, or a key field); plain mentions without a cell
                 (graph-generation inventories) are reported, not counted as releases
  privacy        sha256-matched words, path roots and digest prefixes, at-sign, home-relative paths, doubled-letter labels other
                 than 'gg', job-identifier-like numbers; over every shipped file name and content
  readme         README names both graphs and states the required facts
Negative controls then mutate an in-memory copy; each must make exactly its stated checks fail.
"""
import copy
import gzip
import hashlib
import json
import re
import sys
from decimal import Decimal as Dec, getcontext
from fractions import Fraction
from pathlib import Path

getcontext().prec = 80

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
 "cell": "gg-two_loop_born-1",
 "clashes": [
  {
   "display_name": "D0943",
   "other_graph": "474651553e0512157178075437977864|gg-two_loop_born-0"
  },
  {
   "display_name": "D0945",
   "other_graph": "ec1f0e0f3aed6dc5e766eb5406d638b4|gg-two_loop_born-0"
  }
 ],
 "clashes_shipped": [
  {
   "display_name": "D0943",
   "note": "different graph (n_l^0 cell, planar two-loop pentagons); not part of this package",
   "other_graph": "474651553e0512157178075437977864|gg-two_loop_born-0",
   "this_package": "e718a490bd0577776e247bc5fbbbf000|gg-two_loop_born-1"
  },
  {
   "display_name": "D0945",
   "note": "different graph (n_l^0 cell, one-loop products); not part of this package",
   "other_graph": "ec1f0e0f3aed6dc5e766eb5406d638b4|gg-two_loop_born-0",
   "this_package": "fd4cd0f5e010d5c5172f97a495f6451a|gg-two_loop_born-1"
  }
 ],
 "conventions_sha256": "4a7ce829042f17f4bcb12f6e722e68748b710262bc3ed2e09169fc58a66b7794",
 "expected": {
  "D0943": "e718a490bd0577776e247bc5fbbbf000",
  "D0945": "fd4cd0f5e010d5c5172f97a495f6451a"
 },
 "findings_sha256": "7d3a43de89c02bbef7d5c15d9eddf4b91c44bae147d157c9007888e61769fc4c",
 "inputs": {
  "binding_review_supplement": {
   "content_sha256": "aaac1ab2ee20ef605db137805bf10a487d1016bc07f2ecfdab671d3b8847a46a",
   "content_sha256_rule": "sha256 of json.dumps(record without content_sha256, sort_keys=True, separators=(',', ':'), ensure_ascii=True)",
   "file_sha256": "422d90c2e655158c5e74d9fcda95b45c76406f02e000e00d66421982de1b6a25"
  },
  "first_independent_review": {
   "content_sha256": "e6dc0d50a2d151e26ec0ec28eb30dea411b82c02f3d5f3cb85d2ded21753e2d6",
   "content_sha256_rule": "sha256 of json.dumps(record without content_sha256, sort_keys=True, separators=(',', ':'), ensure_ascii=True)",
   "file_sha256": "98ba550f68b5aa3b7fa17348cfd1e11160cc020e07bfc6bcc1a1129518682e7a"
  },
  "producer_record": {
   "content_sha256": "9af5d7b319bf931e3a75269d75d47d7a06ad075878630c74e5d9a4d870cf5b2f",
   "content_sha256_rule": "sha256 of json.dumps(record without content_sha256, sort_keys=True, separators=(',', ':'), ensure_ascii=True)",
   "file_sha256": "97f2bcf5fcee2e67d54a9be90bf5803891b55aff5a264b78b9865656cea5ff76"
  }
 },
 "integral_family": "Md5b063bf99",
 "labels": {
  "D0943": {
   "each": [
    "a35956e9a148955b982fa45a80144629d70b184a69dd5ec64aaf2db93651cb70",
    "0b556ea23439a2b107237edb49f541f211952c19380effaaa9debd5a1eae3ed7",
    "bf5c4045b606a24a1f7f4e08a3d10db71626646269aae5e7cc0592d3e438f56e",
    "f9302178804376404b7e5c6d041f0f574d2c3d16c705822d013689e7b9a896c9",
    "96970fab6a68f2c54de528312723565772a598ee70ca704e1be260440e2694f2",
    "c66a3dc7ba45104becf7fa5419b3093b8ab0a2f3741b3788c11a088c6090d10b",
    "c6addb2111aacbac4ebb6b33644b351e37d0f246358324990dee88467b863281",
    "3ae163cf682bc53da2e1af5c1ec3d995f65be1bb63dcb1a0733191956f9c2378"
   ],
   "list_sha256": "6b92c0d91149e8e202cac335522dd257566d9d8acaab849b44ac44676ae5541b"
  },
  "D0945": {
   "each": [
    "a35956e9a148955b982fa45a80144629d70b184a69dd5ec64aaf2db93651cb70",
    "0b556ea23439a2b107237edb49f541f211952c19380effaaa9debd5a1eae3ed7",
    "bf5c4045b606a24a1f7f4e08a3d10db71626646269aae5e7cc0592d3e438f56e",
    "f9302178804376404b7e5c6d041f0f574d2c3d16c705822d013689e7b9a896c9",
    "96970fab6a68f2c54de528312723565772a598ee70ca704e1be260440e2694f2",
    "c66a3dc7ba45104becf7fa5419b3093b8ab0a2f3741b3788c11a088c6090d10b",
    "c6addb2111aacbac4ebb6b33644b351e37d0f246358324990dee88467b863281",
    "3ae163cf682bc53da2e1af5c1ec3d995f65be1bb63dcb1a0733191956f9c2378"
   ],
   "list_sha256": "6b92c0d91149e8e202cac335522dd257566d9d8acaab849b44ac44676ae5541b"
  }
 },
 "package": "md5b063bf99-d0943-d0945",
 "readme_statements": [
  "release-with-label",
  "441/443",
  "528/530",
  "gg-two_loop_born-0",
  "474651553e0512157178075437977864",
  "ec1f0e0f3aed6dc5e766eb5406d638b4",
  "VERIFIED-ZERO",
  "PASS-WITH-FINDINGS",
  "PARTIAL-CONFIRM",
  "ADJUDICATED-ZERO-OLD-REF-NOISE",
  "24,624",
  "48/48",
  "7.2e-33",
  "2.2e-27",
  "250",
  "36/36",
  "kappa = 1",
  "3,474",
  "5.3e-23",
  "15/19",
  "4e-6",
  "pt = tb",
  "value_2ImS",
  "second_component_minus2ReS",
  "not gauge invariant",
  "archived event"
 ],
 "release_table_values_sha256": "2053b43e3cf0f5b90761d9f9fe9e83ff760963491a6784674065b2043c152f11",
 "review_summary_sha256": "db4b600ee28ec7166de63a86e0689ef0db5721cb268c6380e56d77ef695a2318",
 "review_verdict": "PASS-WITH-FINDINGS",
 "schema": "md5b063bf99-d0943-d0945/1",
 "values_sha256": "a733b9aa3b31a543b321fce8be26bf0f3525bc7c3d2c0a4f1208dde32031f42d"
}""")

HERE = Path(__file__).resolve().parent
CONVS = ("raw|mu=m_t", "exp|mu=m_t", "raw|mu^2=1GeV^2", "exp|mu^2=1GeV^2")
ORDERS = (-4, -3, -2, -1, 0)
ZERO_ORDERS = (-4, -3, -2)
COMPS = ("value_2ImS_GeV-2", "second_component_minus2ReS_GeV-2")
CELL = "gg-two_loop_born-1"
EXPECTED = CONFIG["expected"]                       # display name -> stable_id
KEYS = {n: "%s|%s" % (s, CELL) for n, s in EXPECTED.items()}
SHIPPED_FIELD = "rel_diff_review_vs_producer"
TABLE_FIELD = "rel_diff_review_vs_" + "M" * 2       # name in the binding table (a doubled-letter tag, so built, not written)
TOL_TRANSPORT = Dec("1e-13")
TOL_PRECISION = Dec("1e-20")
TOL_REVIEW = Dec("1e-20")
BOUND_ABS = Dec("2.5e-30")
BOUND_REL = Dec("1e-22")

# exact constants
M_T = Fraction(3048725841497293, 17592186044416)    # binary64(173.3)
assert float(M_T) == 173.3
MT = Dec(M_T.numerator) / Dec(M_T.denominator)
GAMMA_E = Dec("0.577215664901532860606512090082402431042159335939923598805767")
L_MU = -4 * MT.ln()                                  # L = 2 ln(1 GeV^2 / m_t^2)
SHIFT = {"raw|mu=m_t": Dec(0), "exp|mu=m_t": 2 * GAMMA_E, "raw|mu^2=1GeV^2": L_MU, "exp|mu^2=1GeV^2": 2 * GAMMA_E + L_MU}

# ---------------------------------------------------------------- privacy digests
BANNED_TOKEN = frozenset(CONFIG["banned_token_sha"])
BANNED_ROOT = frozenset(CONFIG["banned_root_sha"])
AT_SHA = "c3641f8544d7c02f3580b07c0f9887f0c6a27ff5ab1d4a3e29caf197cfc299ae"
TILDE_SHA = "7ace431cb61584cb9b8dc7ec08cf38ac0a2d649660be86d349fb43108b542fa4"
TOKEN_RE = re.compile(r"[a-z0-9_]+")
HEX_RE = re.compile(r"[0-9a-f]{8,}")
ROOT_RE = re.compile(r"/([A-Za-z_]+)/")
DOUBLE_RE = re.compile(r"(?<![A-Za-z0-9])([A-Za-z])\1(?![A-Za-z0-9])")
JOBNUM_RE = re.compile(r"(?<![\w./+-])(?![012]{8}(?![\w/]))[0-9]{7,9}(?![\w/.])")


def sha(b):
    return hashlib.sha256(b).hexdigest()


def sha_s(s):
    return sha(s.encode())


CANARY = "canary" + sha_s(CONFIG["package"] + "/canary")[:10]   # a harmless word, banned below so the controls need no private text
CANARY_HEX = sha_s(CANARY + "/hex")[:16]                        # a harmless digest whose 8-hex prefix is banned like a receipt prefix
BANNED_TOKEN = BANNED_TOKEN | {sha_s(CANARY), sha_s(CANARY_HEX[:8])}
BANNED_ROOT = BANNED_ROOT | {sha_s(CANARY)}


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
    if any(sha_s(ch) == AT_SHA for ch in chars):
        return "at-sign"
    tl = [ch for ch in chars if sha_s(ch) == TILDE_SHA]
    if tl and (tl[0] + "/") in t:
        return "home-relative path"
    if any(m.group(0).lower() != "gg" for m in DOUBLE_RE.finditer(t)):
        return "doubled-letter label"
    if JOBNUM_RE.search(t):
        return "job-identifier-like number"
    return None


def canon(o):
    return json.dumps(o, sort_keys=True, separators=(",", ":"), ensure_ascii=False).encode()


def rename_field(tab, a, b):
    tab = copy.deepcopy(tab)
    for conv in tab.values():
        for comp in conv.values():
            for e in comp.values():
                if a in e:
                    e[b] = e.pop(a)
    return tab


# ============================================================================================ context
KEY_RE = re.compile(r"[0-9a-f]{32}\|[A-Za-z0-9_-]+")


def collect_keys(o, out):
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
        self.other_keys = {}          # package dir -> (stable_id|cell) keys of every JSON record in it
        self.other_sid_mentions = {}  # package dir -> files that merely name one of our stable ids (e.g. generation inventories)
        self.other_files = 0
        sids = [s.encode() for s in EXPECTED.values()]
        for d in sorted(HERE.parent.iterdir()):
            if not d.is_dir() or d.name == HERE.name or d.name.startswith("."):
                continue
            keys = set()
            for f in sorted(d.rglob("*")):
                if not f.is_file() or not (f.name.endswith(".json") or f.name.endswith(".json.gz")):
                    continue
                self.other_files += 1
                b = f.read_bytes()
                if f.suffix == ".gz":
                    try:
                        b = gzip.decompress(b)
                    except (OSError, EOFError):
                        continue
                if any(x in b for x in sids):
                    self.other_sid_mentions.setdefault(d.name, []).append(str(f.relative_to(d)))
                try:
                    collect_keys(json.loads(b), keys)
                except ValueError:
                    continue
            self.other_keys[d.name] = keys

    def graphs(self):
        return self.res.get("graphs", [])

    def by_name(self):
        return {g.get("display_name"): g for g in self.graphs()}


def res(out, name, bad, compared, measured):
    measured = dict(measured)
    measured["failures"] = [str(x) for x in bad][:20]
    out[name] = {"pass": not bad, "compared": compared, "measured": measured}


def entry(tab, conv, comp, o):
    return tab[conv][comp][str(o)]


def bound_of(e):
    if e.get("shipped_as") != "0 +- bound":
        raise ValueError("zero order not shipped as '0 +- bound'")
    b = e.get("bound")
    if isinstance(b, bool) or not isinstance(b, (int, float)):
        raise ValueError("bound is not a number")
    return Dec(repr(b))


def series(tab, conv, comp):
    return {n: Dec(entry(tab, conv, comp, n)["value"]) for n in ORDERS}


def transport(s, c):
    """exp(c eps) x s on eps^-4..eps^0, exact series product"""
    e = [Dec(1)]
    for k in range(1, 5):
        e.append(e[-1] * c / k)
    return {n: sum((e[k] * s.get(n - k, Dec(0)) for k in range(0, n + 5)), Dec(0)) for n in ORDERS}


def fmt(x):
    return "%.3e" % float(x)


def eps0_modulus(tab, conv):
    a, b = (Dec(entry(tab, conv, c, 0)["value"]) for c in COMPS)
    return (a * a + b * b).sqrt()


# ============================================================================================ checks
def check_manifest(ctx, out):
    bad = []
    listed = {}
    for x in ctx.files.get("MANIFEST.sha256", b"").decode().splitlines():
        if not x.strip():
            continue
        h, p = x.split("  ", 1)
        if p in listed:
            bad.append("duplicate line: " + p)
        listed[p] = h
    files = set(ctx.files) - {"MANIFEST.sha256"}
    bad += ["unlisted: " + p for p in sorted(files - set(listed))]
    bad += ["missing: " + p for p in sorted(set(listed) - files)]
    bad += ["sha256 mismatch: " + p for p in sorted(set(listed) & files) if sha(ctx.files[p]) != listed[p]]
    res(out, "manifest", bad, len(listed), {"files": sorted(listed), "rule": "every shipped file except MANIFEST.sha256 listed with its sha256"})


def check_pins(ctx, out):
    bad = []
    r = ctx.res
    if r.get("inputs") != CONFIG["inputs"]:
        bad.append("inputs differ from the pinned records")
    for k in ("schema", "package", "integral_family", "cell", "review_verdict"):
        if r.get(k) != CONFIG[k]:
            bad.append((k, r.get(k)))
    ev = r.get("event", {})
    if ev.get("name") != "archived" or ev.get("sqrt_s_GeV") != 500.0 or ev.get("m_t_GeV") != 173.3 or \
            ev.get("m_t_exact") != "binary64(173.3) = 3048725841497293/17592186044416":
        bad.append(("event", ev))
    if sha(canon(r.get("conventions"))) != CONFIG["conventions_sha256"]:
        bad.append("conventions block changed")
    if sha(canon(r.get("findings_carried"))) != CONFIG["findings_sha256"]:
        bad.append("findings block changed")
    n = 0
    for g in ctx.graphs():
        n += 1
        t = g.get("values_GeV-2")
        if sha(canon(t)) != CONFIG["values_sha256"]:
            bad.append(("value table differs from the pinned table", g.get("display_name")))
        try:
            if sha(canon(rename_field(t, SHIPPED_FIELD, TABLE_FIELD))) != CONFIG["release_table_values_sha256"]:
                bad.append(("value table differs from the binding release table", g.get("display_name")))
        except (AttributeError, TypeError):
            bad.append(("malformed value table", g.get("display_name")))
    res(out, "pins", bad, 4 + n, {"values_sha256": CONFIG["values_sha256"],
        "release_table_values_sha256": CONFIG["release_table_values_sha256"],
        "rule": "records pinned by file and canonical-content sha256; each graph's value table hashes to the pinned digest and, "
                "with the one documented field rename undone, to the canonical digest of the D0943 entry of the binding release "
                "table (its D0945 entry repeats it)"})


def check_inventory(ctx, out):
    bad = []
    gs = ctx.graphs()
    keys = [g.get("key") for g in gs]
    sids = [g.get("stable_id") for g in gs]
    if len(gs) != 2:
        bad.append(("graph count", len(gs)))
    if len(set(keys)) != len(keys):
        bad.append("duplicate (stable_id, cell) key")
    if len(set(sids)) != len(sids):
        bad.append("duplicate stable_id")
    if sorted(keys) != sorted(KEYS.values()):
        bad.append(("keys differ from the expected inventory", sorted(k for k in keys if k)))
    for g in gs:
        n = g.get("display_name")
        if g.get("key") != "%s|%s" % (g.get("stable_id"), g.get("cell")):
            bad.append(("key does not match stable_id|cell", n))
        if g.get("cell") != CELL:
            bad.append(("wrong cell", n, g.get("cell")))
        if EXPECTED.get(n) != g.get("stable_id"):
            bad.append(("display name / stable_id pair", n, g.get("stable_id")))
        if g.get("decision") != "release-with-label":
            bad.append(("decision", n, g.get("decision")))
        if g.get("integral_family") != "Md5b063bf99" or g.get("n_l_power") != "n_l^1":
            bad.append(("family / n_l", n))
    clash = {c["other_graph"] for c in CONFIG["clashes"]}
    for g in gs:
        if g.get("key") in clash or g.get("stable_id") in {c.split("|")[0] for c in clash}:
            bad.append(("gg-two_loop_born-0 clash graph present", g.get("display_name")))
    if ctx.res.get("display_name_clashes") != CONFIG["clashes_shipped"]:
        bad.append("display_name_clashes block changed")
    rc = ctx.res.get("release_counts", {})
    dec = [g.get("decision") for g in gs]
    if rc != {"release": 0, "release-with-label": 2, "withhold": 0} or dec.count("release-with-label") != 2:
        bad.append(("release counts", rc, dec))
    res(out, "inventory", bad, len(gs), {"keys": sorted(k for k in keys if k), "duplicates": len(keys) - len(set(keys)),
        "withheld": dec.count("withhold"), "clashes_excluded": sorted(clash)})


def check_identity(ctx, out):
    bad = []
    by = ctx.by_name()
    a, b = by.get("D0943"), by.get("D0945")
    n = 0
    if not a or not b:
        bad.append("D0943 or D0945 missing")
    else:
        ta, tb = a.get("values_GeV-2", {}), b.get("values_GeV-2", {})
        for c in CONVS:
            for comp in COMPS:
                for o in ORDERS:
                    ea, eb = entry(ta, c, comp, o), entry(tb, c, comp, o)
                    n += 1
                    if set(ea) != set(eb):
                        bad.append(("fields differ", c, comp, o))
                        continue
                    for f in ea:
                        if f in ("value", "review_value"):
                            same = Dec(ea[f]) == Dec(eb[f])
                        else:
                            same = ea[f] == eb[f]
                        if not same:
                            bad.append((c, comp, o, f))
        if b.get("identical_to") != a.get("key"):
            bad.append("identical_to does not name D0943")
    res(out, "identity", bad, n, {"rule": "D0945 == D0943 exactly in every field, 4 conventions x 2 signed components x 5 orders",
                                  "entries": n})


def check_chart_transport(ctx, out):
    bad, n, worst, worst_zero = [], 0, Dec(0), Dec(0)
    for g in ctx.graphs():
        tab = g["values_GeV-2"]
        for comp in COMPS:
            b4 = {bound_of(entry(tab, c, comp, -4)) for c in CONVS}
            n += 1
            if len(b4) != 1:
                bad.append((g["display_name"], comp, "eps^-4 bound differs between conventions"))
        for a in CONVS:
            for b in CONVS:
                if a == b:
                    continue
                for comp in COMPS:
                    t = transport(series(tab, a, comp), SHIFT[b] - SHIFT[a])
                    tgt = series(tab, b, comp)
                    for o in ORDERS:
                        n += 1
                        if o >= -1:
                            r = abs(t[o] - tgt[o]) / abs(tgt[o])
                            worst = max(worst, r)
                            if r > TOL_TRANSPORT:
                                bad.append((g["display_name"], a + " -> " + b, comp, o, fmt(r)))
                        else:
                            bd = bound_of(entry(tab, b, comp, o))
                            worst_zero = max(worst_zero, abs(t[o]) / bd)
                            if abs(t[o]) > bd:
                                bad.append((g["display_name"], a + " -> " + b, comp, o, "outside target bound"))
    res(out, "chart_transport", bad, n, {"worst_rel_nonzero_orders": fmt(worst), "tolerance": str(TOL_TRANSPORT),
        "worst_zero_order_over_target_bound": fmt(worst_zero), "m_t": "binary64(173.3)",
        "rule": "exp = exp(2 gamma_E eps) x raw; mu^2=1GeV^2 = exp(L eps) x mu=m_t, L = 2 ln(1 GeV^2/m_t^2); all 12 ordered pairs, "
                "both signed components; eps^-1, eps^0 relative; eps^-4..eps^-2 transported value within the target's bound; "
                "eps^-4 bound equal in all 4 conventions"})


def check_zero_orders(ctx, out):
    bad, n, worst_bound, worst_rel = [], 0, Dec(0), Dec(0)
    for g in ctx.graphs():
        tab = g["values_GeV-2"]
        for c in CONVS:
            e0 = eps0_modulus(tab, c)
            for comp in COMPS:
                for o in ZERO_ORDERS:
                    e = entry(tab, c, comp, o)
                    n += 1
                    if e.get("class") != "VERIFIED-ZERO":
                        bad.append((g["display_name"], c, comp, o, "class", e.get("class")))
                    if "uncertainty" in e or "review_value" in e:
                        bad.append((g["display_name"], c, comp, o, "zero order shipped as a nonzero value"))
                    if e.get("value") != "0" or Dec(e["value"]) != 0:
                        bad.append((g["display_name"], c, comp, o, "value is not exactly 0", e.get("value")))
                    bd = bound_of(e)
                    worst_bound, worst_rel = max(worst_bound, bd), max(worst_rel, bd / e0)
                    if not bd > 0 or bd > BOUND_ABS or bd > BOUND_REL * e0:
                        bad.append((g["display_name"], c, comp, o, "bound", fmt(bd)))
                for o in (-1, 0):
                    e = entry(tab, c, comp, o)
                    if "class" in e or "bound" in e or "shipped_as" in e:
                        bad.append((g["display_name"], c, comp, o, "nonzero order carries a zero class"))
    res(out, "zero_orders", bad, n, {"max_bound_GeV-2": fmt(worst_bound), "max_bound_over_abs_eps0": fmt(worst_rel),
        "rule": "eps^-4..eps^-2 VERIFIED-ZERO, value exactly 0, shipped '0 +- bound'; 0 < bound <= 2.5e-30 GeV^-2 and <= 1e-22 |eps^0| "
                "(|eps^0| = modulus of the two components)"})


def check_precision(ctx, out):
    bad, n, worst, worst_rev = [], 0, Dec(0), Dec(0)
    for g in ctx.graphs():
        tab = g["values_GeV-2"]
        for c in CONVS:
            for comp in COMPS:
                for o in (-1, 0):
                    e = entry(tab, c, comp, o)
                    n += 1
                    v = Dec(e["value"])
                    u = Dec(repr(e["uncertainty"]))
                    r = u / abs(v)
                    worst = max(worst, r)
                    if not u > 0 or r > TOL_PRECISION:
                        bad.append((g["display_name"], c, comp, o, "uncertainty", fmt(r)))
                    d = abs(Dec(e["review_value"]) - v) / abs(v)
                    worst_rev = max(worst_rev, d)
                    stated = Dec(repr(e[SHIPPED_FIELD]))
                    if d > TOL_REVIEW or abs(d - stated) > Dec("1e-6") * stated:
                        bad.append((g["display_name"], c, comp, o, "review agreement", fmt(d), fmt(stated)))
    res(out, "precision", bad, n, {"worst_u_over_abs_value": fmt(worst), "worst_review_rel_diff": fmt(worst_rev),
        "tolerance": str(TOL_PRECISION),
        "rule": "eps^-1, eps^0 of both components: uncertainty / |value| <= 1e-20; |review_value - value| / |value| <= 1e-20 and "
                "equal (to 1e-6 relative) to the stated rel_diff_review_vs_producer"})


def check_labels(ctx, out):
    bad, n = [], 0
    for name, pin in CONFIG["labels"].items():
        g = ctx.by_name().get(name)
        if not g:
            bad.append(("missing graph", name))
            continue
        labs = g.get("labels_verbatim", [])
        n += len(pin["each"])
        if sha(canon(labs)) != pin["list_sha256"]:
            bad.append(("label list digest", name))
        if [sha_s(x) for x in labs] != pin["each"]:
            bad.append(("label digests", name, [i for i, x in enumerate(labs) if i >= len(pin["each"]) or sha_s(x) != pin["each"][i]]))
    res(out, "labels", bad, n, {"rule": "binding labels of the review supplement carried verbatim; sha256 of each label and of the list pinned"})


def check_review_summary(ctx, out):
    bad = []
    rs = ctx.res.get("review_summary", {})
    if sha(canon(rs)) != CONFIG["review_summary_sha256"]:
        bad.append("review summary block changed")
    try:
        p = rs["producer"]
        lr = p["line_DE_reconstruction"]
        if (lr["masters"], lr["probes"], lr["bad_probes"], lr["probe_mismatches"], lr["unreconstructed"]) != (36, 24624, 0, 0, 0):
            bad.append("line DE reconstruction")
        cp = lr["check_probes"]
        if (cp["points"], cp["fresh_primes"], cp["mismatches"]) != (48, 2, 0):
            bad.append("check probes")
        if p["transport"]["precision_bits"] != 512 or Dec(p["transport"]["two_arc_worst_rel_per_order_eps-3..eps2"]) > Dec("1e-25"):
            bad.append("producer transport")
        eb = p["E_boundaries"]
        if eb["count"] != 36 or Dec(eb["second_amf_evaluation_max_rel_through_eps2"]) > Dec("7.2e-33"):
            bad.append("E boundaries")
        f = rs["first_independent_review"]
        ta = f["third_arc_transport"]
        if ta["cells_compared"] != 250 or ta["precision_bits"] != 320 or Dec(ta["max_rel_nonzero_cells"]) > Dec("2.2e-27"):
            bad.append("third-arc transport")
        cr = f["coefficient_regeneration"]
        if (cr["rows_per_point"], cr["mismatches"], cr["kappa"]) != (36, 0, "1"):
            bad.append("coefficient regeneration")
        ni = f["numerator_identity_D0945_D0943"]
        if ni["monomials_compared"] != 3474 or ni["mismatches_after_l_to_minus_l"] != 0 or ni["reduced_rows_identical_per_pivot"] is not True:
            bad.append("numerator identity")
        if Dec(f["contraction"]["max_rel_diff_vs_shipped_eps-1_eps0_all_4_conventions"]) > Dec("5.3e-23"):
            bad.append("contraction agreement")
        i1 = rs["supplement_item1_native124_eps-4"]
        if i1["verdict"] != "ADJUDICATED-ZERO-OLD-REF-NOISE" or i1["negative_control_NC-S1"] != "loud":
            bad.append("Item 1")
        i2 = rs["supplement_item2_T1_bank"]
        if (i2["status"], i2["embeddable_native_masters"], i2["verified"], i2["t14_t24_dependent_verified"], i2["mismatches"],
                i2["unverified_dotted_masters"]) != ("MET", 19, 15, 10, 0, 4) or Dec(i2["max_diff_over_tol"]) > Dec("1e-5"):
            bad.append("Item 2")
    except (KeyError, TypeError, ValueError, ArithmeticError) as e:
        bad.append(("malformed review summary", repr(e)))
    res(out, "review_summary", bad, 12, {})


def check_disjoint(ctx, out):
    bad = []
    mine = {g.get("key") for g in ctx.graphs()}
    my_sids = {g.get("stable_id") for g in ctx.graphs()}
    for name, ks in sorted(ctx.other_keys.items()):
        if mine & ks:
            bad.append(("(stable_id, cell) shared with benchmarks/" + name, sorted(mine & ks)))
        elif my_sids & {k.split("|", 1)[0] for k in ks}:
            bad.append(("stable_id released under another cell in benchmarks/" + name))
    res(out, "disjoint", bad, len(ctx.other_keys), {"packages_scanned": len(ctx.other_keys),
        "keys_scanned": sum(len(v) for v in ctx.other_keys.values()), "package_json_files_scanned": ctx.other_files,
        "plain_stable_id_mentions_without_cell": {k: v[:3] for k, v in sorted(ctx.other_sid_mentions.items())},
        "rule": "no (stable_id, cell) key, and no stable_id under any cell, of this package in any JSON record (stable_id or graph_id "
                "with cell, or a 'key' field) of another benchmarks/* package directory present; plain mentions without a cell "
                "(graph-generation inventories) are listed, not releases; a sparse checkout of this package alone scans nothing"})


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
    t = ctx.files.get("README.md", b"").decode("utf-8", "replace")
    for n, s in EXPECTED.items():
        if n not in t or s not in t:
            bad.append(("README missing graph", n))
    for st in CONFIG["readme_statements"]:
        if st not in t:
            bad.append(("README missing statement", st))
    res(out, "readme", bad, len(EXPECTED) + len(CONFIG["readme_statements"]), {})


CHECKS = [check_manifest, check_pins, check_inventory, check_identity, check_chart_transport, check_zero_orders, check_precision,
          check_labels, check_review_summary, check_disjoint, check_privacy, check_readme]


def run_checks(ctx):
    out = {}
    for f in CHECKS:
        try:
            f(ctx, out)
        except Exception as e:   # malformed input fails that check, never crashes the run
            out[f.__name__[6:]] = {"pass": False, "compared": 0, "measured": {"failures": ["exception: %r" % (e,)]}}
    return out


# ============================================================================================ negative controls
V, SC = COMPS


def _g(ctx, name):
    return next(g for g in ctx.graphs() if g["display_name"] == name)


def _t(ctx, name):
    return _g(ctx, name)["values_GeV-2"]


def _scale(e, f, k):
    e[f] = str(Dec(e[f]) * Dec(k))


def ctl_perturbed_eps0(ctx):
    _scale(_t(ctx, "D0943")["raw|mu=m_t"][V]["0"], "value", "1.000000001")


def ctl_broken_identity(ctx):
    for c in CONVS:   # D0945 alone, consistently in all conventions: transport stays exact, identity must catch it
        for comp in COMPS:
            for o in (-1, 0):
                _scale(_t(ctx, "D0945")[c][comp][str(o)], "value", "1.0000001")


def ctl_flipped_second_component(ctx):
    for c in CONVS:   # sign of -2 Re S flipped in D0945 everywhere (the opposite-i0 signature): only identity and pins see it
        for o in (-1, 0):
            _scale(_t(ctx, "D0945")[c][SC][str(o)], "value", "-1")


def ctl_bad_mu_transport(ctx):
    for name in ("D0943", "D0945"):
        t = _t(ctx, name)
        t["raw|mu^2=1GeV^2"][V]["0"]["value"] = t["raw|mu=m_t"][V]["0"]["value"]


def ctl_bad_raw_exp_transport(ctx):
    for name in ("D0943", "D0945"):
        t = _t(ctx, name)
        t["exp|mu=m_t"][SC]["0"]["value"] = t["raw|mu=m_t"][SC]["0"]["value"]


def ctl_tampered_manifest(ctx):
    ctx.files["README.md"] = ctx.files["README.md"] + b"\n"


def ctl_duplicate_stable_id(ctx):
    g = _g(ctx, "D0945")
    g["stable_id"] = EXPECTED["D0943"]
    g["key"] = KEYS["D0943"]


def ctl_withheld_decision(ctx):
    _g(ctx, "D0945")["decision"] = "withhold"


def ctl_altered_label(ctx):
    labs = _g(ctx, "D0943")["labels_verbatim"]
    i = next(i for i, x in enumerate(labs) if "5.29e-23" in x)
    labs[i] = labs[i].replace("5.29e-23", "5.29e-24")


def ctl_dropped_label(ctx):
    _g(ctx, "D0945")["labels_verbatim"].pop()


def ctl_wrong_born0_cell(ctx):
    ctx.other_keys = {}   # isolate the inventory check from what the checkout happens to contain
    g = _g(ctx, "D0945")
    g["cell"] = "gg-two_loop_born-0"
    g["key"] = g["stable_id"] + "|gg-two_loop_born-0"


def ctl_born0_clash_graph(ctx):
    ctx.other_keys = {}
    g = _g(ctx, "D0943")
    c = next(x for x in CONFIG["clashes"] if x["display_name"] == "D0943")["other_graph"]
    g["stable_id"], g["cell"] = c.split("|")
    g["key"] = c


def ctl_zero_class(ctx):
    _t(ctx, "D0943")["exp|mu=m_t"][V]["-3"]["class"] = "CONSISTENT-WITH-ZERO"


def ctl_zero_residual(ctx):
    _t(ctx, "D0943")["raw|mu=m_t"][SC]["-2"]["value"] = "1.0e-29"


def ctl_oversized_bound(ctx):
    for name in ("D0943", "D0945"):
        _t(ctx, name)["raw|mu^2=1GeV^2"][V]["-2"]["bound"] = 2.454e-29


def ctl_inflated_uncertainty(ctx):
    _t(ctx, "D0943")["raw|mu=m_t"][V]["-1"]["uncertainty"] = 2.045e-24


def ctl_review_disagreement(ctx):
    _t(ctx, "D0943")["exp|mu^2=1GeV^2"][SC]["0"]["review_value"] = "2.90202920342869018107e-5"


def ctl_review_summary(ctx):
    ctx.res["review_summary"]["supplement_item2_T1_bank"]["mismatches"] = 1


def ctl_overlap(ctx):
    ctx.other_keys = dict(ctx.other_keys)
    ctx.other_keys["simulated-overlap"] = {KEYS["D0945"]}


def ctl_private_word(ctx):
    ctx.extra["README.md+extra"] = ("see run " + CANARY + " for details").encode()


def ctl_private_root(ctx):
    ctx.extra["README.md+extra"] = ("files under /" + CANARY + "/x").encode()


def ctl_at_sign(ctx):
    ctx.extra["README.md+extra"] = ("contact x" + chr(64) + "example.org").encode()


def ctl_job_number(ctx):
    ctx.extra["README.md+extra"] = ("task %d finished" % (6183 * 10000 + 4502)).encode()


def ctl_two_letter_label(ctx):
    ctx.extra["README.md+extra"] = ("ran under label " + "w" * 2 + " today").encode()


def ctl_digest_prefix(ctx):
    ctx.extra["README.md+extra"] = ("receipt " + CANARY_HEX + " attached").encode()


def ctl_home_path(ctx):
    ctx.extra["README.md+extra"] = ("see " + chr(126) + "/notes.txt").encode()


CTL_MUST = [
    (ctl_perturbed_eps0, ["pins", "identity", "chart_transport", "precision"]),
    (ctl_broken_identity, ["pins", "identity", "precision"]),
    (ctl_flipped_second_component, ["pins", "identity", "precision"]),
    (ctl_bad_mu_transport, ["pins", "chart_transport", "precision"]),
    (ctl_bad_raw_exp_transport, ["pins", "chart_transport", "precision"]),
    (ctl_tampered_manifest, ["manifest"]),
    (ctl_duplicate_stable_id, ["inventory"]),
    (ctl_withheld_decision, ["inventory"]),
    (ctl_altered_label, ["labels"]),
    (ctl_dropped_label, ["labels"]),
    (ctl_wrong_born0_cell, ["inventory"]),
    (ctl_born0_clash_graph, ["inventory", "identity"]),
    (ctl_zero_class, ["pins", "identity", "zero_orders"]),
    (ctl_zero_residual, ["pins", "identity", "chart_transport", "zero_orders"]),
    (ctl_oversized_bound, ["pins", "zero_orders"]),
    (ctl_inflated_uncertainty, ["pins", "identity", "precision"]),
    (ctl_review_disagreement, ["pins", "identity", "precision"]),
    (ctl_review_summary, ["review_summary"]),
    (ctl_overlap, ["disjoint"]),
    (ctl_private_word, ["privacy"]),
    (ctl_private_root, ["privacy"]),
    (ctl_at_sign, ["privacy"]),
    (ctl_job_number, ["privacy"]),
    (ctl_two_letter_label, ["privacy"]),
    (ctl_digest_prefix, ["privacy"]),
    (ctl_home_path, ["privacy"]),
]


def run_controls(base):
    out = []
    for fn, must in CTL_MUST:
        ctx = copy.deepcopy(base)
        fn(ctx)
        r = run_checks(ctx)
        failed = sorted(k for k, v in r.items() if not v["pass"])
        must = sorted(must)
        out.append({"control": fn.__name__[4:], "must_fail": must, "failed_checks": failed, "ok": failed == must and bool(must)})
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
    controls = run_controls(base)
    ok_c = all(v["pass"] for v in checks.values())
    ok_n = all(c["ok"] for c in controls) and len(controls) == len(CTL_MUST)
    report = {"package": "benchmarks/" + HERE.name, "all_checks_pass": ok_c, "all_controls_fail_as_required": ok_n,
              "checks": checks, "negative_controls": controls, "verdict": "PASS" if ok_c and ok_n else "FAIL"}
    if "--json" in args:
        print(json.dumps(report, indent=1, sort_keys=True))
    else:
        for k, v in checks.items():
            m = v["measured"]
            extra = {x: m[x] for x in m if x.startswith(("worst", "max", "hits", "packages", "keys_scanned"))}
            print("%-16s %s  %s%s" % (k, "PASS" if v["pass"] else "FAIL", "; ".join(m.get("failures", [])[:3]),
                                      (" " + json.dumps(extra)) if extra else ""))
        for c in controls:
            print("control %-28s %s  failed=%s" % (c["control"], "ok" if c["ok"] else "NOT AS REQUIRED", ",".join(c["failed_checks"])))
        print("checks: %d/%d pass; negative controls: %d/%d fail as required" % (sum(v["pass"] for v in checks.values()), len(checks),
                                                                               sum(c["ok"] for c in controls), len(controls)))
        print("VERDICT:", report["verdict"])
    sys.exit(0 if report["verdict"] == "PASS" else 1)


if __name__ == "__main__":
    main()
