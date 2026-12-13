#!/usr/bin/env python3
"""Standard-library verifier for benchmarks/gg-wp4-top5-precision-upgrade/.

15 already-public two-loop g g -> t tbar H WP4 cross-line bubble graphs
(5 gg n_l^1 hosts D0470, D0472, D0463, D0458, D0478 + 10 gg n_l^0 ghost/gluon partners),
covering both archived (500 GeV) and authors1tev (1 TeV) benchmark events (1,800 entries).
0 new graphs (public count stays 2,188/4,482); 9 release, 6 release-with-label, 0 withheld.

Run from a checkout, a git-archive extraction, or a sparse clone (stdlib only, no network, writes nothing):
    PYTHONDONTWRITEBYTECODE=1 python3 -B verify.py
    PYTHONDONTWRITEBYTECODE=1 python3 -B verify.py --json
    PYTHONDONTWRITEBYTECODE=1 python3 -B verify.py --scan FILE...
"""
import copy
import hashlib
import json
import math
import re
import sys
from fractions import Fraction as F
from pathlib import Path

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent

EXPECTED = [
    [
        "D0470",
        "30872083f34c6828beb1fb27902a3c65",
        "gg-two_loop_born-1",
        "D0470",
        "light-quark loop",
        "release"
    ],
    [
        "D0358",
        "7c273f04d77fe9f678e459f202677eef",
        "gg-two_loop_born-0",
        "D0470",
        "ghost loop",
        "release"
    ],
    [
        "D0842",
        "4b99dcfe35492e6c424276b995366485",
        "gg-two_loop_born-0",
        "D0470",
        "gluon loop",
        "release"
    ],
    [
        "D0472",
        "3636b36fbea51e086596992d0a202f91",
        "gg-two_loop_born-1",
        "D0472",
        "light-quark loop",
        "release"
    ],
    [
        "D0356",
        "8b10c37f744caa5e2d57f3c4b3a4d33b",
        "gg-two_loop_born-0",
        "D0472",
        "ghost loop",
        "release"
    ],
    [
        "D0840",
        "063030ad14b4c08cb6487393108eff39",
        "gg-two_loop_born-0",
        "D0472",
        "gluon loop",
        "release"
    ],
    [
        "D0463",
        "02c28aba478f254210b8ed6a7dc07283",
        "gg-two_loop_born-1",
        "D0463",
        "light-quark loop",
        "release-with-label"
    ],
    [
        "D0343",
        "0a7566118625d3c212abca66a4432127",
        "gg-two_loop_born-0",
        "D0463",
        "ghost loop",
        "release-with-label"
    ],
    [
        "D0820",
        "c0da2f36dc8ebfda805fd710ac07da2b",
        "gg-two_loop_born-0",
        "D0463",
        "gluon loop",
        "release-with-label"
    ],
    [
        "D0458",
        "37cb4bf764dd969676f89692e8d1173f",
        "gg-two_loop_born-1",
        "D0458",
        "light-quark loop",
        "release-with-label"
    ],
    [
        "D0348",
        "0e529bc30201383003ad2a1ca155e2e9",
        "gg-two_loop_born-0",
        "D0458",
        "ghost loop",
        "release-with-label"
    ],
    [
        "D0826",
        "f74a452a3f588f260cc15c6009085b97",
        "gg-two_loop_born-0",
        "D0458",
        "gluon loop",
        "release-with-label"
    ],
    [
        "D0478",
        "2919c4ce6b2bc35ea0eceed80e92e9d3",
        "gg-two_loop_born-1",
        "D0478",
        "light-quark loop",
        "release"
    ],
    [
        "D0362",
        "7dee174b158b98f03880c38e7360a029",
        "gg-two_loop_born-0",
        "D0478",
        "ghost loop",
        "release"
    ],
    [
        "D0849",
        "d12a19b335069ff660c81e282d8065c7",
        "gg-two_loop_born-0",
        "D0478",
        "gluon loop",
        "release"
    ]
]

INPUTS = {
    "producer_record": {
        "producer_model": "Gemini 4 Neon",
        "file_sha256": "2684b5d65b7cfad397e7c39d9036ab9445b617be161fe4afd22aae7acb97bc9b",
        "content_sha256": "5caca9651cf414fac07ade70b793d22fb5e591ff9f8a02dc9b17bacc15d5e86e",
        "content_sha256_rule": "sha256 of json.dumps(deliverable without content_sha256 and content_sha256_rule, sort_keys=True, separators=(',', ':'), ensure_ascii=True)"
    },
    "producer_results": {
        "sha256": "bb740051d3d659246a44bcf1ff7c5651997d6a6c66a44ba41d0f1617da03063d"
    },
    "independent_review": {
        "reviewer_model": "Claude Opus 5.5",
        "verdict": "PASS-WITH-FINDINGS",
        "file_sha256": "bc12034efdec8060147eccb0c5f4ec7cf14e05f58afe7f713295442ba3040700",
        "content_sha256": "49334cdc9ac1f8a0b927072a2cf9aa50df48c332b5c5b83c996f3fc1ecf809c3",
        "content_sha256_rule": "sha256 of json.dumps(deliverable without content_sha256, sort_keys=True, separators=(',', ':'), ensure_ascii=True)",
        "blind_hash_v2": "b4d5d73f492dd781493be7844a9df022ab9b1d655e4ee066466e607ff9545e01",
        "own_values_v2_sha256": "b4d5d73f492dd781493be7844a9df022ab9b1d655e4ee066466e607ff9545e01"
    },
    "repository_base": "ec37562e311b95f7e08ac25a3d695138a8f4aaf5",
    "gg_crossline_commit": "a2668428d2fe25a859bc6214556ae2f7342be482",
    "wp5_upgrade_commit": "50829e8cfbefb9c38607fa8bc431919eba27d6e9",
    "prior_public_package": {
        "name": "gg-crossline-bubbles-wp4",
        "dir": "benchmarks/gg-crossline-bubbles-wp4",
        "manifest_sha256": "6dd2cae20e7a847b565ddddb36a7ef7f1e36da499ab4d9d5a49ea1be42112cff",
        "graphs_sha256": "e6152e1c9a560c871726b2c34ab3c618ca8306162ac39bc16a8af8d66dd3d8b8",
        "values_sha256": "eb14f961de1db9f746a86ddabfd3d38ed01fe924403695ef2668d9fdbf01ffd7",
        "pins_sha256": "177f83573fb3728c613c2f7d6956bb749decae7b5616bf676e61ebf3298a0072",
        "route_c_core_nominal": {
            "D0470|archived": {
                "path": "benchmarks/gg-crossline-bubbles-wp4/review/out/core/D0470-archived500-nominal.json",
                "sha256": "7427bd58990b916a27c528f8193e14b8a6704d5c543ae1e4c4e6e4dfaa79d459"
            },
            "D0470|authors1tev": {
                "path": "benchmarks/gg-crossline-bubbles-wp4/review/out/core/D0470-authors1tev-nominal.json",
                "sha256": "9c2318af1fd3480ea39cc03bcdfc0a4daa1e9651fd33965b74ec52a3fb68fedd"
            },
            "D0472|archived": {
                "path": "benchmarks/gg-crossline-bubbles-wp4/review/out/core/D0472-archived500-nominal.json",
                "sha256": "d106468bdee98db9285161971ec9e8888b7628e60014a115267e1c97bab65262"
            },
            "D0472|authors1tev": {
                "path": "benchmarks/gg-crossline-bubbles-wp4/review/out/core/D0472-authors1tev-nominal.json",
                "sha256": "d829fdead02fb1f4a0a779f45e1f59d77014ed22b1bd627fbe5fb59326d4ace1"
            },
            "D0463|archived": {
                "path": "benchmarks/gg-crossline-bubbles-wp4/review/out/core/D0463-archived500-nominal.json",
                "sha256": "b97d7baba5db1a312340796a881e523ead9aa58cfcfbd8e811408ac1aec7f8c4"
            },
            "D0463|authors1tev": {
                "path": "benchmarks/gg-crossline-bubbles-wp4/review/out/core/D0463-authors1tev-nominal.json",
                "sha256": "455aa4684fab3d6f1312f13cad983c4589ce6b7c905c2773ac8696e843fc7e8f"
            },
            "D0458|archived": {
                "path": "benchmarks/gg-crossline-bubbles-wp4/review/out/core/D0458-archived500-nominal.json",
                "sha256": "ce2f16d44cdb9b7dba49df404335640c308b848805c94030ff462d8756f48a40"
            },
            "D0458|authors1tev": {
                "path": "benchmarks/gg-crossline-bubbles-wp4/review/out/core/D0458-authors1tev-nominal.json",
                "sha256": "a87765b9a1a7620d1320a64ea262962c731dee1a104f063efa0372f71e956cad"
            },
            "D0478|archived": {
                "path": "benchmarks/gg-crossline-bubbles-wp4/review/out/core/D0478-archived500-nominal.json",
                "sha256": "287313b2c488bae9db96c811e469e1cead9b11be68a6184f96cd55d09ef74d5c"
            },
            "D0478|authors1tev": {
                "path": "benchmarks/gg-crossline-bubbles-wp4/review/out/core/D0478-authors1tev-nominal.json",
                "sha256": "f22234eb19e8a90d1b2582fd84dfba09e680a71578527b67382f076ef64c7e7b"
            }
        }
    }
}

ENTRY_SHA = {
    "30872083f34c6828beb1fb27902a3c65|gg-two_loop_born-1": "cc9332ece71572a2ccb8665320f98e7e04c38a51162891e47f1c34d5c4935920",
    "7c273f04d77fe9f678e459f202677eef|gg-two_loop_born-0": "6afc05e8b1b0ae94d7383a84ae7b5afed504b028af99fd177f5dc89767c9430a",
    "4b99dcfe35492e6c424276b995366485|gg-two_loop_born-0": "2e9ba99755e7934d8ef09a6454f6a517c1307956605a05f6f9f5045a845b4d60",
    "3636b36fbea51e086596992d0a202f91|gg-two_loop_born-1": "adc555c64d9ddd7ab69810a69fa4cd62050716f9ed6fcd5e8d187e9296194d83",
    "8b10c37f744caa5e2d57f3c4b3a4d33b|gg-two_loop_born-0": "ebbdbcae5e1c00e76c30e8404f13c3adce4b3794f6c6c6b325f0882f09f8d0b5",
    "063030ad14b4c08cb6487393108eff39|gg-two_loop_born-0": "24c5b93efdd8cab06b73ad3de040290478a8a321ed714e84a6aa4a685d73ac95",
    "02c28aba478f254210b8ed6a7dc07283|gg-two_loop_born-1": "26e76848dbef697d8ece7bdd663c743f8c22b11c5a3ad0151d6a46ad1d21eb46",
    "0a7566118625d3c212abca66a4432127|gg-two_loop_born-0": "781f0ca544d2744fb0e7a1bf1000dc5732a043f7ce03ca495c262b6d2cfe2bbe",
    "c0da2f36dc8ebfda805fd710ac07da2b|gg-two_loop_born-0": "28093eba5a5834f22abde1ff1afe6aa7cd3eb0abb2bf2f9082d9c8a8c27ed52d",
    "37cb4bf764dd969676f89692e8d1173f|gg-two_loop_born-1": "50d59f07a6e94b3106b96b419743676032a9aa246501bf89ad0e939a0b8acae2",
    "0e529bc30201383003ad2a1ca155e2e9|gg-two_loop_born-0": "b10849e629927316c83eff4910f25b5d37afcfa135b59a16e1591e1f633cd4e3",
    "f74a452a3f588f260cc15c6009085b97|gg-two_loop_born-0": "c841599077189599f791786cf640cc75ebd8ee45d25b4831fce45bc2cb21c5fe",
    "2919c4ce6b2bc35ea0eceed80e92e9d3|gg-two_loop_born-1": "84ffb2908827efc2ee8127743cca57640f3465fae292871be654aff3f185f033",
    "7dee174b158b98f03880c38e7360a029|gg-two_loop_born-0": "076a13c5ae824fbc9611a3f83766425da345745f9f64b35556c2be41a3df149b",
    "d12a19b335069ff660c81e282d8065c7|gg-two_loop_born-0": "a70358cb00fbf596db2833d635ee4561abc3c20057fa184248f87066393aef3a"
}

LABEL_SHA = {
    "30872083f34c6828beb1fb27902a3c65|gg-two_loop_born-1": "4f53cda18c2baa0c0354bb5f9a3ecbe5ed12ab4d8e11ba873c2f11161202b945",
    "7c273f04d77fe9f678e459f202677eef|gg-two_loop_born-0": "4f53cda18c2baa0c0354bb5f9a3ecbe5ed12ab4d8e11ba873c2f11161202b945",
    "4b99dcfe35492e6c424276b995366485|gg-two_loop_born-0": "4f53cda18c2baa0c0354bb5f9a3ecbe5ed12ab4d8e11ba873c2f11161202b945",
    "3636b36fbea51e086596992d0a202f91|gg-two_loop_born-1": "4f53cda18c2baa0c0354bb5f9a3ecbe5ed12ab4d8e11ba873c2f11161202b945",
    "8b10c37f744caa5e2d57f3c4b3a4d33b|gg-two_loop_born-0": "4f53cda18c2baa0c0354bb5f9a3ecbe5ed12ab4d8e11ba873c2f11161202b945",
    "063030ad14b4c08cb6487393108eff39|gg-two_loop_born-0": "4f53cda18c2baa0c0354bb5f9a3ecbe5ed12ab4d8e11ba873c2f11161202b945",
    "02c28aba478f254210b8ed6a7dc07283|gg-two_loop_born-1": "82737118ee0580b3fd10623f6eba99e290dc1dcdbacf53dfecf142c7aa882794",
    "0a7566118625d3c212abca66a4432127|gg-two_loop_born-0": "82737118ee0580b3fd10623f6eba99e290dc1dcdbacf53dfecf142c7aa882794",
    "c0da2f36dc8ebfda805fd710ac07da2b|gg-two_loop_born-0": "82737118ee0580b3fd10623f6eba99e290dc1dcdbacf53dfecf142c7aa882794",
    "37cb4bf764dd969676f89692e8d1173f|gg-two_loop_born-1": "3469ac8e30a7fd6fe5e0524b7be6a47fddfe6f1eb498652bbe54863ca5f09150",
    "0e529bc30201383003ad2a1ca155e2e9|gg-two_loop_born-0": "3469ac8e30a7fd6fe5e0524b7be6a47fddfe6f1eb498652bbe54863ca5f09150",
    "f74a452a3f588f260cc15c6009085b97|gg-two_loop_born-0": "3469ac8e30a7fd6fe5e0524b7be6a47fddfe6f1eb498652bbe54863ca5f09150",
    "2919c4ce6b2bc35ea0eceed80e92e9d3|gg-two_loop_born-1": "4f53cda18c2baa0c0354bb5f9a3ecbe5ed12ab4d8e11ba873c2f11161202b945",
    "7dee174b158b98f03880c38e7360a029|gg-two_loop_born-0": "4f53cda18c2baa0c0354bb5f9a3ecbe5ed12ab4d8e11ba873c2f11161202b945",
    "d12a19b335069ff660c81e282d8065c7|gg-two_loop_born-0": "4f53cda18c2baa0c0354bb5f9a3ecbe5ed12ab4d8e11ba873c2f11161202b945"
}

EVENTS = ("archived", "authors1tev")
EV_MT = {"archived": 173.3, "authors1tev": 175.00000000000017}
EV_SQRTS = {"archived": 500.0, "authors1tev": 1000.0}
CH = ("mu2=1|raw", "mu2=1|exp", "mu=mt|raw", "mu=mt|exp")
PARTS = ("graph", "metric", "longitudinal")
ORD = (-4, -3, -2, -1, 0)
EG = 0.5772156649015329

HOSTS = ["D0470", "D0472", "D0463", "D0458", "D0478"]
TWO_ROUTE_UPGRADED = ["D0470", "D0463", "D0478"]
RELEASE_GRAPHS = ["D0470", "D0358", "D0842", "D0472", "D0356", "D0840", "D0478", "D0362", "D0849"]
LABEL_D0463 = ["D0463", "D0343", "D0820"]
LABEL_D0458 = ["D0458", "D0348", "D0826"]
CELL = {"light-quark loop": "gg-two_loop_born-1", "ghost loop": "gg-two_loop_born-0", "gluon loop": "gg-two_loop_born-0"}
NL = {"light-quark loop": "n_l^1", "ghost loop": "n_l^0", "gluon loop": "n_l^0"}
KEYS = ["%s|%s" % (s, c) for _, s, c, _, _, _ in EXPECTED]

TOL_SUM = 1e-12
TOL_ZERO = 1e-13
TOL_D0458_PROD = 4.0e-13
TOL_D0458_REV = 9.0e-14
TOL_TRANSPORT = 1e-12
TOL_PARTNER = 1e-12
TOL_ROUTE_C = 1e-12
REV_GATE = 1e-9
U_GATE = 1e-9
U_TARGET = 1e-10

LBL_ZERO = (
    "longitudinal part is a structural zero: published as exactly 0; this release carries "
    "|longitudinal|/M_chart <= 4e-13 (producer) [independent review: <= 9e-14], i.e. f64 round-off, "
    "not ~1e-16 as stated by the producer; graph = metric to that level"
)
LBL_FLOOR = (
    "per-entry u_abs is not a strict bound below ~1e-13*M_chart: independent values differ from these "
    "by up to ~19x (3u_P+3u_S) at |S-P| <= 6e-14*M_chart; use max(u_abs, 1e-13*M_chart) for pulls"
)

README_STATEMENTS = [
    "0 new graphs",
    "2,188/4,482",
    "benchmarks/gg-crossline-bubbles-wp4/",
    "Gemini 4 Neon",
    "Claude Opus 5.5",
    "PASS-WITH-FINDINGS",
    "2.27e-11",
    "3.91e-14",
    "7.07e-11",
    "1,976.2x",
    "248.17x",
    "7,578.7x",
    "962.25x",
    "92.90x",
    "25.92x",
    "24.22x",
    "6.665x",
    "1.18625906664e-7",
    "3.50212610305e-7",
    "1.18625924174e-7",
    "3.50212567929e-7",
    "D0153",
    "D0937",
    "D0939",
    "release-with-label",
    "structural zero",
    "not a strict bound below ~1e-13",
    "Post-hoc quadrature refinement",
    "F1",
    "F2",
    "F3",
    "F5",
    "python3 -B verify.py",
]

# Privacy digests (sha256 of normalized lowercase tokens / path roots; no private words stored in plain text)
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
    "57a46c5383ceadf02805ebaea8bb4baaab7889b97e1bbff7766303adb34b944e",
    "57de4cf40144bdf7d00010f2f5557a7d642c2b9705309bfade167dd313e2ca93",
    "5cae769aa4ea01b6cab047a77f708020b4aa68536114491329dd1f3ceb403669",
    "5e7d6d6870a1281316eaf0e9694a9fc811747c992b923ba36de7c47a45bb9c59",
    "5e884898da28047151d0e56f8dc6292773603d0d6aabbdd62a11ef721d1542d8",
    "6081c4b328d136629bde46182536c0ea49534168b149e40fabd62c1cb113589b",
    "62a19ed7c96c4a0d65434458c900a87fe9994b629166235007a1bd5af63ae850",
    "631aada47deaf488bb72eee0873a20472c8f43ff960f2188f66cc41eb3f35428",
    "666a44f0580788557379b5f8ff05bc006a3ecc4b4bd35f0dd08fa27338c2edea",
    "67278b6ffdab941cdbe72a053af836e8383aa486f65db8c8e676170ffc2cd0a3",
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
    "85f5e10431f69bc2a14046a13aabaefc660103b6de7a84f75c4b96181d03f0b5",
    "8685456c0c4d6b7a4fe7f7b80468f45fb6679b8c2b364861277a80e98ee67bcf",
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
    "cf10d3eb4b80f1fdd74306ab6e6152f1822b19451b959eba448ba2d0b2beb22b"
])
BANNED_CHAR_SHA = "c3641f8544d7c02f3580b07c0f9887f0c6a27ff5ab1d4a3e29caf197cfc299ae"
TILDE_SHA = "7ace431cb61584cb9b8dc7ec08cf38ac0a2d649660be86d349fb43108b542fa4"
TOKEN_RE = re.compile(r"[a-z0-9_]+")
HEX_RE = re.compile(r"[0-9a-f]{8,}")
ROOT_RE = re.compile(r"/([A-Za-z_]+)/")
DOUBLE_RE = re.compile(r"(?<![A-Za-z0-9])([A-Za-z])\1(?![A-Za-z0-9])")
JOBNUM_RE = re.compile(r"(?<![\w./+-])(?![012]{8}(?![\w/]))[0-9]{7,9}(?![\w/.])")
NEON_TAG_RE = re.compile(r"(?<![A-Za-z0-9])neon-v[0-9]+", re.IGNORECASE)


def sha(b):
    return hashlib.sha256(b).hexdigest()


def sha_s(s):
    return sha(s.encode())


CANARY = "canary" + sha_s("gg-wp4-top5-precision-upgrade-canary")[:10]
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
    if NEON_TAG_RE.search(t):
        return "worker tag"
    if JOBNUM_RE.search(t):
        return "job-identifier-like number"
    return None


def cx(v):
    return complex(v[0], v[1])


def ser(p, field="value"):
    return {n: cx(p[field][str(n)]) for n in ORD}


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


C_Q = ([F(-4), F(4)], [F(3), F(-2)])
C_X = {
    "gluon loop": (([F(19), F(-12)], [F(12), F(-8)]), ([F(22), F(-14)], [F(12), F(-8)])),
    "ghost loop": (([F(1)], [F(12), F(-8)]), ([F(-2), F(2)], [F(12), F(-8)])),
}
RHO = {
    b: [[float(x) for x in pdiv_series([6 * x for x in pmul(nx, C_Q[1])], pmul(dx, C_Q[0]))] for nx, dx in C_X[b]]
    for b in C_X
}


def mul(s, t):
    return {n: sum(t[k] * s.get(n - k, 0) for k in range(0, n + 5) if k < len(t)) for n in ORD}


def load_prior_wp4():
    d = BENCH / "gg-crossline-bubbles-wp4"
    man = d / "MANIFEST.sha256"
    if not man.is_file():
        return None
    pin = INPUTS["prior_public_package"]
    e = {
        "manifest_ok": sha(man.read_bytes()) == pin["manifest_sha256"],
        "files_ok": True,
        "graphs": {},
        "values": {},
        "route_c": {},
        "route_c_ok": True,
    }
    for rel, key_sha in (("fixtures/graphs.json", "graphs_sha256"), ("fixtures/values.json", "values_sha256"), ("fixtures/pins.json", "pins_sha256")):
        p = d / rel
        if not p.is_file() or sha(p.read_bytes()) != pin[key_sha]:
            e["files_ok"] = False
    if e["files_ok"]:
        gr = json.loads((d / "fixtures/graphs.json").read_text())
        e["graphs"] = {g["graph"]: g for g in gr["graphs"]}
        e["values"] = json.loads((d / "fixtures/values.json").read_text())["graphs"]
    for he, info in pin["route_c_core_nominal"].items():
        fp = BENCH.parent / info["path"]
        if not fp.is_file():
            e["route_c_ok"] = False
            continue
        b = fp.read_bytes()
        if sha(b) != info["sha256"]:
            e["route_c_ok"] = False
        e["route_c"][he] = json.loads(b)
    return e


class Ctx:
    def __init__(self):
        self.files = {}
        for p in sorted(HERE.rglob("*")):
            if p.is_file() and "__pycache__" not in p.parts:
                self.files[str(p.relative_to(HERE))] = p.read_bytes()
        self.res = json.loads(self.files["results.json"]) if "results.json" in self.files else {}
        self.extra = {}
        self.wp4 = load_prior_wp4()

    def graphs(self):
        return self.res.get("graphs", [])


def res(out, name, bad, compared, measured):
    measured = dict(measured)
    measured["failures"] = [str(x) for x in bad][:20]
    out[name] = {"pass": not bad, "compared": compared, "measured": measured}


# ============================================================================================ 18 checks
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
    size = sum(len(b) for b in ctx.files.values())
    if size > 5 * 1024 * 1024:
        bad.append("package larger than 5 MiB: %d bytes" % size)
    res(out, "manifest", bad, len(listed), {"files": sorted(listed), "bytes": size})


def check_pins(ctx, out):
    bad = []
    if ctx.res.get("inputs") != INPUTS:
        bad.append("inputs differ from pinned records")
    if ctx.res.get("schema") != "gg-wp4-top5-precision-upgrade/1":
        bad.append("schema")
    evs = ctx.res.get("events", {})
    for ev in EVENTS:
        if ev not in evs or evs[ev].get("sqrt_s_GeV") != EV_SQRTS[ev] or evs[ev].get("m_t_GeV") != EV_MT[ev]:
            bad.append("event kinematics: " + ev)
    res(out, "pins", bad, 4, {
        "producer_record_file_sha256": INPUTS["producer_record"]["file_sha256"],
        "independent_review_file_sha256": INPUTS["independent_review"]["file_sha256"],
        "repository_base": INPUTS["repository_base"],
    })


def check_inventory(ctx, out):
    bad = []
    gs = ctx.graphs()
    keys = [g.get("key") for g in gs]
    for what, vals in (("key", keys), ("stable_id", [g.get("stable_id") for g in gs]), ("display name", [g.get("graph") for g in gs])):
        if len(set(vals)) != len(vals):
            bad.append("duplicate " + what)
    if len(gs) != 15 or sorted(set(keys)) != sorted(KEYS):
        bad.append("key set differs from expected 15 (%d rows)" % len(gs))
    exp = {"%s|%s" % (s, c): (n, s, c, h, b, dec) for n, s, c, h, b, dec in EXPECTED}
    hosts = {}
    for g in gs:
        e = exp.get(g.get("key"))
        if e is None:
            bad.append(("unexpected key", g.get("key")))
            continue
        got = (g.get("graph"), g.get("stable_id"), g.get("cell"), g.get("host"), g.get("bubble"), g.get("decision"))
        if got != e:
            bad.append((e[0], "identity/decision", got))
        if g.get("key") != "%s|%s" % (g.get("stable_id"), g.get("cell")) or CELL.get(g.get("bubble")) != g.get("cell"):
            bad.append((e[0], "key or cell"))
        if g.get("n_l_power") != NL.get(g.get("bubble")) or g.get("events") != list(EVENTS) or len(str(g.get("stable_id"))) != 32:
            bad.append((e[0], "n_l/events/stable_id"))
        if (g.get("package_role"), g.get("already_public"), g.get("new_graph")) != ("precision_upgrade", True, False):
            bad.append((e[0], "role/new_graph"))
        if g.get("two_route_upgraded_from_single_route") != (g.get("host") in TWO_ROUTE_UPGRADED):
            bad.append((e[0], "two_route_upgraded_from_single_route"))
        if g.get("prior_public", {}).get("dashboard_status_at_base") != "complete":
            bad.append((e[0], "not complete at base"))
        hosts.setdefault(g.get("host"), []).append(g.get("bubble"))
    if sorted(hosts) != sorted(HOSTS) or any(sorted(v) != ["ghost loop", "gluon loop", "light-quark loop"] for v in hosts.values()):
        bad.append("host groups must be light-quark + ghost + gluon for each of the 5 hosts")
    n1 = sum(g.get("cell") == "gg-two_loop_born-1" for g in gs)
    n0 = sum(g.get("cell") == "gg-two_loop_born-0" for g in gs)
    s = ctx.res.get("summary", {})
    if (n1, n0) != (5, 10) or (s.get("graphs"), s.get("graph_events"), s.get("gg_nl1_hosts"), s.get("gg_nl0_partners"),
                               s.get("new_graphs"), s.get("precision_upgrades"), s.get("withheld")) != (15, 30, 5, 10, 0, 15, 0):
        bad.append("summary counts")
    if s.get("release_table_counts") != {"release": 9, "release-with-label": 6, "withhold": 0}:
        bad.append("release_table_counts")
    if sum(g.get("decision") == "release" for g in gs) != 9 or sum(g.get("decision") == "release-with-label" for g in gs) != 6:
        bad.append("decision counts")
    pc = s.get("public_graph_count", {})
    if (pc.get("complete_before"), pc.get("complete_after"), pc.get("all"), pc.get("dashboard_commit"), pc.get("dashboard_touched")) != (
        2188, 2188, 4482, INPUTS["repository_base"], False
    ):
        bad.append("public_graph_count must stay 2188/4482 with dashboard untouched")
    res(out, "inventory", bad, len(gs), {
        "graphs": len(gs), "gg_nl1_hosts": n1, "gg_nl0_partners": n0, "new_graphs": 0, "withheld": 0,
        "release": 9, "release_with_label": 6, "public_graph_count": "%s/%s" % (pc.get("complete_after"), pc.get("all")),
    })


def check_central_values(ctx, out):
    bad = []
    for g in ctx.graphs():
        if sha(canon(g.get("charts"))) != ENTRY_SHA.get(g.get("key")):
            bad.append((g.get("graph"), "charts sha256 mismatch"))
    res(out, "central_values", bad, len(ctx.graphs()), {"rule": "per-graph canonical charts sha256 matches release steward digest"})


def check_structure(ctx, out):
    bad, n = [], 0
    expected_ck = sorted(ev + "|" + c for ev in EVENTS for c in CH)
    max_uch_all, max_upa_all, max_um21_all = 0.0, 0.0, 0.0
    for g in ctx.graphs():
        C = g.get("charts", {})
        if sorted(C) != expected_ck:
            bad.append((g["graph"], "chart keys"))
            continue
        for ev in EVENTS:
            es = g.get("event_summary", {}).get(ev, {})
            M_mu21 = max(abs(cx(C[ev + "|" + c]["graph"]["value"][str(k)])) for c in ("mu2=1|raw", "mu2=1|exp") for k in ORD)
            if abs(M_mu21 - es.get("M_mu21", -1)) > 1e-15 * M_mu21:
                bad.append((g["graph"], ev, "M_mu21"))
            ev_uch, ev_upa = 0.0, 0.0
            for c in CH:
                chart = C[ev + "|" + c]
                if sorted(chart) != sorted(PARTS):
                    bad.append((g["graph"], ev, c, "parts"))
                    continue
                M_ch_g = max(abs(cx(chart["graph"]["value"][str(k)])) for k in ORD)
                for p in PARTS:
                    e = chart[p]
                    want_fields = ["U_abs", "U_over_M_chart", "U_over_M_mu21", "review_u_abs", "review_value", "route2_value", "u_abs", "value"]
                    if sorted(e) != want_fields or any(sorted(e[f]) != sorted(str(k) for k in ORD) for f in ("value", "route2_value", "review_value", "u_abs", "review_u_abs")):
                        bad.append((g["graph"], ev, c, p, "fields/orders"))
                        continue
                    for k in ORD:
                        n += 1
                        xs = e["value"][str(k)] + e["route2_value"][str(k)] + e["review_value"][str(k)] + [e["u_abs"][str(k)], e["review_u_abs"][str(k)]]
                        if len(e["value"][str(k)]) != 2 or not all(isinstance(x, (int, float)) and math.isfinite(x) for x in xs) or e["u_abs"][str(k)] < 0 or e["review_u_abs"][str(k)] < 0:
                            bad.append((g["graph"], ev, c, p, k, "finite"))
                    if e["U_abs"] != max(e["u_abs"].values()):
                        bad.append((g["graph"], ev, c, p, "U_abs"))
                    if abs(e["U_over_M_chart"] - e["U_abs"] / M_ch_g) > 1e-14 * max(e["U_over_M_chart"], 1e-300):
                        bad.append((g["graph"], ev, c, p, "U_over_M_chart"))
                    if abs(e["U_over_M_mu21"] - e["U_abs"] / M_mu21) > 1e-14 * max(e["U_over_M_mu21"], 1e-300):
                        bad.append((g["graph"], ev, c, p, "U_over_M_mu21"))
                    ev_uch = max(ev_uch, e["U_over_M_chart"])
                    max_um21_all = max(max_um21_all, e["U_over_M_mu21"])
                    M_p = max(abs(cx(e["value"][str(k)])) for k in ORD)
                    if not (g["host"] == "D0458" and p == "longitudinal") and M_p > 0:
                        ev_upa = max(ev_upa, e["U_abs"] / M_p)
                    else:
                        ev_upa = max(ev_upa, e["U_over_M_chart"])
            max_uch_all = max(max_uch_all, ev_uch)
            max_upa_all = max(max_upa_all, ev_upa)
            if abs(ev_uch - es.get("max_U_over_M_chart", -1)) > 1e-14 * max(ev_uch, 1e-300):
                bad.append((g["graph"], ev, "max_U_over_M_chart"))
            if abs(ev_upa - es.get("max_U_over_M_part", -1)) > 1e-12 * max(ev_upa, 1e-300):
                bad.append((g["graph"], ev, "max_U_over_M_part"))
    s = ctx.res.get("summary", {})
    if n != 1800 or s.get("entries") != 1800:
        bad.append("entry count %d != 1800" % n)
    pr = s.get("precision", {})
    if abs(pr.get("max_U_over_M_chart", -1) - max_uch_all) > 1e-14 * max_uch_all:
        bad.append("summary max_U_over_M_chart")
    if abs(pr.get("max_U_over_M_part", -1) - max_upa_all) > 1e-12 * max_upa_all:
        bad.append("summary max_U_over_M_part")
    res(out, "structure", bad, n, {"entries": n, "max_U_over_M_chart": max_uch_all, "max_U_over_M_part": max_upa_all})


def check_sum_and_zeros(ctx, out):
    bad, ws, wz, wd_p, wd_r, n = [], 0.0, 0.0, 0.0, 0.0, 0
    for g in ctx.graphs():
        h = g["host"]
        decl = g.get("structural_zeros", {})
        if (decl.get("eps^-4") != "all parts" or decl.get("eps^-3_all_parts") != (h in ("D0470", "D0472", "D0478"))
                or decl.get("longitudinal_all_orders") != (h == "D0458")):
            bad.append((g["graph"], "structural_zeros declaration"))
        for ev in EVENTS:
            for c in CH:
                ch = g["charts"][ev + "|" + c]
                s = {p: ser(ch[p]) for p in PARTS}
                M_ch = max(abs(s[p][k]) for p in PARTS for k in ORD)
                r = max(abs(s["graph"][k] - s["metric"][k] - s["longitudinal"][k]) for k in ORD) / M_ch
                z4 = max(abs(s[p][-4]) for p in PARTS) / M_ch
                z = z4
                if decl.get("eps^-3_all_parts"):
                    z = max(z, max(abs(s[p][-3]) for p in PARTS) / M_ch)
                elif decl.get("longitudinal_eps^-3"):
                    z = max(z, abs(s["longitudinal"][-3]) / M_ch)
                ws, wz, n = max(ws, r), max(wz, z), n + 1
                if r > TOL_SUM:
                    bad.append((g["graph"], ev, c, "graph != metric + longitudinal", r))
                if z > TOL_ZERO:
                    bad.append((g["graph"], ev, c, "structural zero exceeded", z))
                if h == "D0458":
                    lp = max(abs(s["longitudinal"][k]) for k in ORD) / M_ch
                    sr = ser(ch["longitudinal"], "review_value")
                    lr = max(abs(sr[k]) for k in ORD) / M_ch
                    wd_p, wd_r = max(wd_p, lp), max(wd_r, lr)
                    if lp > TOL_D0458_PROD:
                        bad.append((g["graph"], ev, c, "D0458 producer longitudinal > 4e-13 M_chart", lp))
                    if lr > TOL_D0458_REV:
                        bad.append((g["graph"], ev, c, "D0458 review longitudinal > 9e-14 M_chart", lr))
    res(out, "sum_and_zeros", bad, n, {
        "worst_graph_minus_parts_over_M_chart": ws,
        "worst_eps4_eps3_zero_over_M_chart": wz,
        "worst_D0458_longitudinal_prod_over_M_chart": wd_p,
        "worst_D0458_longitudinal_rev_over_M_chart": wd_r,
    })


def check_chart_transport(ctx, out):
    bad, worst, at, n = [], 0.0, None, 0
    G2 = 2 * EG
    for g in ctx.graphs():
        C = g["charts"]
        for ev in EVENTS:
            L2 = 2 * math.log(EV_MT[ev] ** 2)
            maps = (
                ("mu2=1|raw", "mu2=1|exp", G2), ("mu2=1|raw", "mu=mt|raw", L2),
                ("mu2=1|raw", "mu=mt|exp", L2 + G2), ("mu=mt|raw", "mu=mt|exp", G2),
                ("mu=mt|exp", "mu2=1|raw", -(L2 + G2)), ("mu2=1|exp", "mu=mt|exp", L2),
                ("mu2=1|exp", "mu2=1|raw", -G2), ("mu=mt|raw", "mu2=1|raw", -L2),
            )
            for a, b, lam in maps:
                M_b = max(abs(cx(C[ev + "|" + b][p]["value"][str(k)])) for p in PARTS for k in ORD)
                for p in PARTS:
                    t = transport(ser(C[ev + "|" + a][p]), lam)
                    tg = ser(C[ev + "|" + b][p])
                    r = max(abs(t[k] - tg[k]) for k in ORD) / M_b
                    n += 1
                    if r > worst:
                        worst, at = r, [g["graph"], ev, a + " -> " + b, p]
                    if r > TOL_TRANSPORT:
                        bad.append((g["graph"], ev, a + " -> " + b, p, r))
    res(out, "chart_transport", bad, n, {"worst_over_M_chart": worst, "at": at, "tolerance": TOL_TRANSPORT})


def check_partner_relation(ctx, out):
    bad, worst, at, n = [], 0.0, None, 0
    hosts = {}
    for g in ctx.graphs():
        hosts.setdefault(g.get("host"), []).append(g)
    for h in sorted(hosts):
        byb = {}
        for g in hosts[h]:
            byb.setdefault(g.get("bubble"), []).append(g)
        if sorted(byb) != ["ghost loop", "gluon loop", "light-quark loop"] or any(len(v) != 1 for v in byb.values()):
            bad.append((h, "incomplete host triplet"))
            continue
        q = byb["light-quark loop"][0]
        for b in ("ghost loop", "gluon loop"):
            x = byb[b][0]
            rg, rl = RHO[b]
            for ev in EVENTS:
                for c in CH:
                    ck = ev + "|" + c
                    qc, xc = q["charts"][ck], x["charts"][ck]
                    M_ch = max(abs(cx(xc[p]["value"][str(k)])) for p in PARTS for k in ORD)
                    pm, pl = mul(ser(qc["metric"]), rg), mul(ser(qc["longitudinal"]), rl)
                    for p, pred in (("metric", pm), ("longitudinal", pl), ("graph", {k: pm[k] + pl[k] for k in ORD})):
                        tg = ser(xc[p])
                        r = max(abs(pred[k] - tg[k]) for k in ORD) / M_ch
                        n += 1
                        if r > worst:
                            worst, at = r, [x["graph"], ev, c, p]
                        if r > TOL_PARTNER:
                            bad.append((x["graph"], ev, c, p, r))
    res(out, "partner_relation", bad, n, {"worst_over_M_chart": worst, "at": at, "tolerance": TOL_PARTNER})


def check_two_route_internal(ctx, out):
    bad, worst_rel, n = [], 0.0, 0
    for g in ctx.graphs():
        for ev in EVENTS:
            for c in CH:
                ch = g["charts"][ev + "|" + c]
                M_ch = max(abs(cx(ch[p]["value"][str(k)])) for p in PARTS for k in ORD)
                for p in PARTS:
                    e = ch[p]
                    for k in ORD:
                        n += 1
                        d = abs(cx(e["value"][str(k)]) - cx(e["route2_value"][str(k)]))
                        u = e["u_abs"][str(k)]
                        worst_rel = max(worst_rel, d / M_ch)
                        if d > u * (1.0 + 1e-12) + 1e-300:
                            bad.append((g["graph"], ev, c, p, k, "|R1-R2| > u_abs", d, u))
    res(out, "two_route_internal", bad, n, {"worst_abs_R1_minus_R2_over_M_chart": worst_rel, "entries": n})


def check_prior_public(ctx, out):
    if ctx.wp4 is None:
        res(out, "prior_public", [], 0, {"prior_package_present": False, "note": "skipped: benchmarks/gg-crossline-bubbles-wp4 absent in this standalone extraction"})
        return
    bad, n_p, n_s, w_p, w_s = [], 0, 0, 0.0, 0.0
    if not ctx.wp4["manifest_ok"] or not ctx.wp4["files_ok"]:
        bad.append("benchmarks/gg-crossline-bubbles-wp4 failed its pinned MANIFEST or fixture sha256")
        res(out, "prior_public", bad, 0, {"prior_package_present": True})
        return
    for g in ctx.graphs():
        nm = g["graph"]
        wrow = ctx.wp4["graphs"].get(nm)
        wval = ctx.wp4["values"].get(nm)
        if wrow is None or wval is None:
            bad.append((nm, "missing from benchmarks/gg-crossline-bubbles-wp4"))
            continue
        uq = wrow["u_quoted"]
        if g["prior_public"]["u_quoted"] != uq:
            bad.append((nm, "prior u_quoted mismatch"))
        graph_ws = 0.0
        for ev in EVENTS:
            ev_wp = 0.0
            for c in CH:
                ck = ev + "|" + c
                pub_ch = wval[ev][ck]
                M_g = max(abs(complex(pub_ch["graph"]["two_re"][i], pub_ch["graph"]["two_im"][i])) for i in range(5))
                for p in PARTS:
                    M_p = max(abs(complex(pub_ch[p]["two_re"][i], pub_ch[p]["two_im"][i])) for i in range(5))
                    u_old = uq * (M_p if M_p > 0 else M_g)
                    for idx, o in enumerate(ORD):
                        vpub = complex(pub_ch[p]["two_re"][idx], pub_ch[p]["two_im"][idx])
                        if g["host"] == "D0458" and p == "longitudinal" and vpub != 0.0:
                            bad.append((nm, ev, c, o, "published D0458 longitudinal not 0"))
                        vp = cx(g["charts"][ck][p]["value"][str(o)])
                        vs = cx(g["charts"][ck][p]["review_value"][str(o)])
                        rp = abs(vp - vpub) / u_old
                        rs = abs(vs - vpub) / u_old
                        n_p += 1
                        n_s += 1
                        ev_wp, w_p = max(ev_wp, rp), max(w_p, rp)
                        graph_ws, w_s = max(graph_ws, rs), max(w_s, rs)
                        if rp > 3.0:
                            bad.append((nm, ev, c, p, o, "producer |d|/u_old > 3", rp))
                        if rs > 3.0:
                            bad.append((nm, ev, c, p, o, "review |d|/u_old > 3", rs))
            rec_p = g["event_summary"][ev]["g4_vs_prior_public"]["max_abs_d_over_u_old"]
            if abs(ev_wp - rec_p) > 1e-12 * max(rec_p, 1e-300):
                bad.append((nm, ev, "recorded producer max_abs_d_over_u_old mismatch", ev_wp, rec_p))
        rec_s = g["review"]["published_max_d_over_u_old"]
        if abs(graph_ws - rec_s) > 1e-5 * max(rec_s, 1e-300):
            bad.append((nm, "recorded review published_max_d_over_u_old mismatch", graph_ws, rec_s))
    res(out, "prior_public", bad, n_p, {
        "prior_package_present": True,
        "producer_entries_within_3_u_old": "%d/%d" % (n_p, n_p),
        "producer_max_abs_d_over_u_old": w_p,
        "review_max_abs_d_over_u_old": w_s,
    })


def check_route_c(ctx, out):
    if ctx.wp4 is None:
        res(out, "route_c", [], 0, {"route_c_present": False, "note": "skipped: benchmarks/gg-crossline-bubbles-wp4 absent"})
        return
    bad, wp, ws, n = [], 0.0, 0.0, 0
    if not ctx.wp4["route_c_ok"] or len(ctx.wp4["route_c"]) != 10:
        bad.append("route_C core nominal files failed sha256 pin or missing")
        res(out, "route_c", bad, 0, {"route_c_present": True})
        return
    byname = {g["graph"]: g for g in ctx.graphs()}
    for h in HOSTS:
        g = byname.get(h)
        if g is None:
            bad.append((h, "host missing"))
            continue
        for ev in EVENTS:
            rc = ctx.wp4["route_c"][h + "|" + ev]
            ch = g["charts"][ev + "|mu2=1|raw"]
            M_raw = max(abs(cx(ch["graph"]["value"][str(o)])) for o in ORD)
            rc_m = {o: cx(rc["parts"]["metric"]["full"][str(o)]) for o in ORD}
            rc_l = {o: cx(rc["parts"]["long"]["full"][str(o)]) for o in ORD}
            rc_g = {o: rc_m[o] + rc_l[o] for o in ORD}
            dp_he, ds_he = 0.0, 0.0
            for part, rc_s in (("graph", rc_g), ("metric", rc_m), ("longitudinal", rc_l)):
                for o in ORD:
                    n += 1
                    dp_he = max(dp_he, abs(cx(ch[part]["value"][str(o)]) - rc_s[o]) / M_raw)
                    ds_he = max(ds_he, abs(cx(ch[part]["review_value"][str(o)]) - rc_s[o]) / M_raw)
            wp, ws = max(wp, dp_he), max(ws, ds_he)
            if dp_he > TOL_ROUTE_C:
                bad.append((h, ev, "producer vs route_C > 1e-12", dp_he))
            if ds_he > TOL_ROUTE_C:
                bad.append((h, ev, "review vs route_C > 1e-12", ds_he))
    res(out, "route_c", bad, n, {"route_c_present": True, "producer_max_over_M_raw": wp, "review_max_over_M_raw": ws})


def check_review_agreement(ctx, out):
    bad, worst, n, okn = [], 0.0, 0, 0
    for g in ctx.graphs():
        wg = 0.0
        for ev in EVENTS:
            for c in CH:
                ch = g["charts"][ev + "|" + c]
                M_ch = max(abs(cx(ch[p]["value"][str(k)])) for p in PARTS for k in ORD)
                for p in PARTS:
                    e = ch[p]
                    for k in ORD:
                        d = abs(cx(e["review_value"][str(k)]) - cx(e["value"][str(k)])) / M_ch
                        n += 1
                        okn += d <= REV_GATE
                        wg = max(wg, d)
        worst = max(worst, wg)
        if wg > REV_GATE:
            bad.append((g["graph"], "review disagreement > 1e-9 M_chart", wg))
        rrow = g.get("review", {}).get("independent_max_abs_d_over_M_chart", -1)
        if abs(rrow - wg) > 1e-12:
            bad.append((g["graph"], "recomputed review diff != review row", wg, rrow))
        if g.get("review", {}).get("entries_confirmed_1e-9") != "120/120":
            bad.append((g["graph"], "entries_confirmed_1e-9 != 120/120"))
    ra = ctx.res.get("summary", {}).get("review_agreement", {})
    if (n, okn, ra.get("entries"), ra.get("entries_over_1e-9_M_chart"), ra.get("entries_over_3_u_old"), ra.get("bound_M_chart")) != (1800, 1800, 1800, 0, 0, REV_GATE):
        bad.append("summary review_agreement counts")
    if abs(ra.get("max_abs_S_minus_P_over_M_chart", -1) - worst) > 1e-12:
        bad.append("summary max_abs_S_minus_P_over_M_chart")
    res(out, "review_agreement", bad, n, {"entries_within_1e-9": "%d/%d" % (okn, n), "worst_abs_S_minus_P_over_M_chart": worst, "gate": REV_GATE})


def check_precision(ctx, out):
    bad = []
    pr = ctx.res.get("summary", {}).get("precision", {})
    for g in ctx.graphs():
        for ev in EVENTS:
            es = g["event_summary"][ev]
            if es["max_U_over_M_chart"] > U_TARGET or es["max_U_over_M_part"] > U_TARGET:
                bad.append((g["graph"], ev, "U/M > 1e-10 target"))
            if es["max_U_over_M_chart"] > U_GATE or es["max_U_over_M_part"] > U_GATE:
                bad.append((g["graph"], ev, "U/M > 1e-9 gate"))
    d470 = next((g for g in ctx.graphs() if g["graph"] == "D0470"), None)
    if d470 is None:
        bad.append("D0470 missing")
    else:
        if d470["event_summary"]["archived"]["improvement_factor_vs_prior_u_quoted"] < 2.35e8:
            bad.append("D0470 archived tightening factor < 2.35e8")
        if d470["event_summary"]["authors1tev"]["improvement_factor_vs_prior_u_quoted"] < 2.80e7:
            bad.append("D0470 authors1tev tightening factor < 2.80e7")
    if pr.get("U_over_M_gate_misses") != 0 or pr.get("U_over_M_target_misses") != 0 or pr.get("max_U_over_M_part", 1) > U_TARGET:
        bad.append("summary precision targets")
    ref = ctx.res.get("summary", {}).get("post_hoc_refinement", {})
    if ref.get("n_entries_moved_gt_1e-9_M_chart") != 23 or ref.get("max_move_over_quoted_u", 1) >= 0.4:
        bad.append("post_hoc_refinement disclosure")
    res(out, "precision", bad, len(ctx.graphs()) * 2, {"max_U_over_M_chart": pr.get("max_U_over_M_chart"), "max_U_over_M_part": pr.get("max_U_over_M_part"), "target": U_TARGET})


def check_labels(ctx, out):
    bad = []
    fuf = ctx.res.get("failed_or_unmet_first", {})
    fuf_txt = " ".join(fuf.get("findings_and_disclosures", []))
    for must in ("F2", "F3", "F4", "F1", "F5", "D0458", "D0463", "D0153", "D0937", "D0939"):
        if must not in fuf_txt:
            bad.append("failed_or_unmet_first missing " + must)
    for g in ctx.graphs():
        nm = g["graph"]
        L = g.get("labels", [])
        if sha(canon(L)) != LABEL_SHA.get(g.get("key")):
            bad.append((nm, "labels sha256 mismatch"))
        if g.get("review_labels_verbatim") != L:
            bad.append((nm, "review_labels_verbatim != labels"))
        if nm in RELEASE_GRAPHS:
            if g.get("decision") != "release" or L != []:
                bad.append((nm, "release graph must have decision=release and empty labels"))
        elif nm in LABEL_D0463:
            if g.get("decision") != "release-with-label" or L != [LBL_FLOOR]:
                bad.append((nm, "D0463-family must carry exact F3 uncertainty-floor label"))
        elif nm in LABEL_D0458:
            if g.get("decision") != "release-with-label" or L != [LBL_ZERO, LBL_FLOOR]:
                bad.append((nm, "D0458-family must carry exact F2 structural-zero + F3 uncertainty-floor labels"))
        else:
            bad.append((nm, "unclassified graph"))
    res(out, "labels", bad, len(ctx.graphs()), {"release": 9, "release_with_label": 6, "withhold": 0})


def check_catani_context(ctx, out):
    bad = []
    c = ctx.res.get("summary", {}).get("catani_context", {})
    try:
        m1 = c["scales"]["mu2=1GeV2"]
        mt = c["scales"]["mu=mt"]
        if abs(m1["orders"]["-2"]["u_abs_441_reduction_factor"] - 1976.165207284476) > 0.5:
            bad.append("mu2=1 eps^-2 reduction factor")
        if abs(mt["orders"]["-2"]["u_abs_441_reduction_factor"] - 248.16552397543325) > 0.1:
            bad.append("mu=mt eps^-2 reduction factor")
        if abs(m1["orders"]["-3"]["u_abs_441_reduction_factor"] - 7578.7353838101935) > 1.0:
            bad.append("mu2=1 eps^-3 reduction factor")
        if abs(mt["orders"]["-3"]["u_abs_441_reduction_factor"] - 962.250202445133) > 0.2:
            bad.append("mu=mt eps^-3 reduction factor")
        if not (92.0 < m1["orders"]["-2"]["u_abs_441_after_over_gate"] < 94.0):
            bad.append("mu2=1 eps^-2 u_after/gate")
        if not (25.5 < mt["orders"]["-2"]["u_abs_441_after_over_gate"] < 26.5):
            bad.append("mu=mt eps^-2 u_after/gate")
        if not (24.0 < m1["orders"]["-3"]["u_abs_441_after_over_gate"] < 24.5):
            bad.append("mu2=1 eps^-3 u_after/gate")
        if not (6.5 < mt["orders"]["-3"]["u_abs_441_after_over_gate"] < 6.8):
            bad.append("mu=mt eps^-3 u_after/gate")
        bp1 = m1["blind_D0937_plus_D0939_eps-1_GeV-2"]
        bpt = mt["blind_D0937_plus_D0939_eps-1_GeV-2"]
        if abs(bp1["producer_after"][0] - 1.18625906664e-7) > 1e-16 or abs(bp1["producer_after"][1] - 3.50212610305e-7) > 1e-16:
            bad.append("mu2=1 blind D0937+D0939 prediction")
        if abs(bpt["producer_after"][0] - 1.18625924174e-7) > 1e-16 or abs(bpt["producer_after"][1] - 3.50212567929e-7) > 1e-16:
            bad.append("mu=mt blind D0937+D0939 prediction")
        if m1["top5_u_drivers_after_eps-2"][0]["label"] != "D0153" or mt["top5_u_drivers_after_eps-2"][0]["label"] != "D0153":
            bad.append("top remaining driver must be D0153")
    except (KeyError, TypeError, IndexError) as x:
        bad.append("missing field: %r" % (x,))
    if c.get("certified_by_propagated_uncertainty") is not False or c.get("u_abs_441_still_above_gate") is not True:
        bad.append("overclaim: u_abs_441 still exceeds gate")
    if c.get("dominant_remaining_driver") != "D0153":
        bad.append("dominant_remaining_driver != D0153")
    if c.get("open_graphs_never_imputed") != ["D0937", "D0939"] or (c.get("graphs_in_sum"), c.get("graphs_in_cell")) != (441, 443):
        bad.append("441/443 with D0937, D0939 open")
    if c.get("review_catani_verdict") != "CONFIRM" or c.get("review_worst_rel_vs_producer_u_and_factors", 1) > 1e-10:
        bad.append("review Catani verification")
    res(out, "catani_context", bad, 2, {
        "mu2=1_eps-2_reduction": c.get("scales", {}).get("mu2=1GeV2", {}).get("orders", {}).get("-2", {}).get("u_abs_441_reduction_factor"),
        "mu=mt_eps-2_reduction": c.get("scales", {}).get("mu=mt", {}).get("orders", {}).get("-2", {}).get("u_abs_441_reduction_factor"),
        "dominant_remaining_driver": c.get("dominant_remaining_driver"),
    })


def check_review_summary(ctx, out):
    bad = []
    s = ctx.res.get("summary", {})
    if (s.get("producer_model"), s.get("reviewer_model"), s.get("verdict_review")) != ("Gemini 4 Neon", "Claude Opus 5.5", "PASS-WITH-FINDINGS"):
        bad.append("models or verdict")
    ra = s.get("review_agreement", {})
    if ra.get("masters_total") != 26 or ra.get("masters_producer_pass") != "26/26":
        bad.append("masters 26/26")
    if ra.get("producer_negative_controls_loud") != "4/4" or ra.get("review_negative_controls_loud") != "4/4":
        bad.append("negative controls 4/4")
    if ra.get("own_vs_routeC_max_d_over_M_raw", 1) > 1e-13:
        bad.append("own_vs_routeC_max_d_over_M_raw")
    nc = s.get("review_negative_controls", {})
    if len(nc) != 4 or not all(nc.values()):
        bad.append("review_negative_controls")
    fids = [f.get("id") for f in s.get("findings_verbatim", [])]
    if fids != ["F1", "F2", "F3", "F4", "F5", "F6"]:
        bad.append("findings_verbatim F1..F6")
    res(out, "review_summary", bad, 6, {"producer_model": s.get("producer_model"), "reviewer_model": s.get("reviewer_model"), "verdict": s.get("verdict_review")})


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
    for n, s, c, h, b, dec in EXPECTED:
        if s not in t or n not in t:
            bad.append(("README missing", n))
    for st in README_STATEMENTS:
        if st not in t:
            bad.append(("README missing statement", st))
    res(out, "readme", bad, len(EXPECTED) + len(README_STATEMENTS), {})


CHECKS = [
    check_manifest, check_pins, check_inventory, check_central_values, check_structure,
    check_sum_and_zeros, check_chart_transport, check_partner_relation, check_two_route_internal,
    check_prior_public, check_route_c, check_review_agreement, check_precision, check_labels,
    check_catani_context, check_review_summary, check_privacy, check_readme,
]


def run_checks(ctx):
    out = {}
    for f in CHECKS:
        try:
            f(ctx, out)
        except Exception as e:
            out[f.__name__[6:]] = {"pass": False, "compared": 0, "measured": {"failures": ["exception: %r" % (e,)]}}
    return out


# ============================================================================================ 22 negative controls
def _g(ctx, name):
    return next(g for g in ctx.graphs() if g["graph"] == name)


def _retransport(g, ev, base, target, lam):
    for p in PARTS:
        t = transport(ser(g["charts"][ev + "|" + base][p]), lam)
        g["charts"][ev + "|" + target][p]["value"] = {str(k): [t[k].real, t[k].imag] for k in ORD}


def ctl_corrupted_entry(ctx):
    v = _g(ctx, "D0470")["charts"]["archived|mu2=1|raw"]["graph"]["value"]["-2"]
    v[0] *= 1 + 1e-6


def ctl_wrong_mu_transport(ctx):
    g = _g(ctx, "D0472")
    _retransport(g, "archived", "mu2=1|raw", "mu=mt|raw", math.log(EV_MT["archived"] ** 2))
    _retransport(g, "archived", "mu2=1|raw", "mu=mt|exp", math.log(EV_MT["archived"] ** 2) + 2 * EG)


def ctl_wrong_exp_transport(ctx):
    g = _g(ctx, "D0478")
    _retransport(g, "archived", "mu2=1|raw", "mu2=1|exp", EG)


def ctl_tamper_manifest(ctx):
    ctx.files["results.json"] = ctx.files["results.json"] + b"\n"


def ctl_duplicate_graph(ctx):
    ctx.res["graphs"].append(copy.deepcopy(_g(ctx, "D0472")))


def ctl_withheld_row(ctx):
    _g(ctx, "D0849")["decision"] = "withhold"


def ctl_relabel_new(ctx):
    g = _g(ctx, "D0470")
    g["package_role"], g["already_public"], g["new_graph"] = "new_graph", False, True


def ctl_drop_zero_label(ctx):
    g = _g(ctx, "D0458")
    g["labels"] = [LBL_FLOOR]
    g["review_labels_verbatim"] = [LBL_FLOOR]


def ctl_drop_floor_label_d0463(ctx):
    g = _g(ctx, "D0463")
    g["labels"] = []
    g["review_labels_verbatim"] = []


def ctl_drop_floor_label_d0826(ctx):
    g = _g(ctx, "D0826")
    g["labels"] = [LBL_ZERO]
    g["review_labels_verbatim"] = [LBL_ZERO]


def ctl_spurious_label_release(ctx):
    g = _g(ctx, "D0470")
    g["labels"] = [LBL_FLOOR]
    g["review_labels_verbatim"] = [LBL_FLOOR]


def ctl_inflated_u(ctx):
    g = _g(ctx, "D0472")
    e = g["charts"]["archived|mu2=1|raw"]["graph"]
    M_ch = max(abs(cx(e["value"][str(k)])) for k in ORD)
    M_mu21 = g["event_summary"]["archived"]["M_mu21"]
    e["u_abs"]["0"] = 2e-9 * M_ch
    e["U_abs"] = max(e["u_abs"].values())
    e["U_over_M_chart"] = e["U_abs"] / M_ch
    e["U_over_M_mu21"] = e["U_abs"] / M_mu21
    g["event_summary"]["archived"]["max_U_over_M_chart"] = e["U_over_M_chart"]
    g["event_summary"]["archived"]["max_U_over_M_part"] = e["U_over_M_chart"]
    ctx.res["summary"]["precision"]["max_U_over_M_chart"] = e["U_over_M_chart"]
    ctx.res["summary"]["precision"]["max_U_over_M_part"] = e["U_over_M_chart"]


def ctl_review_disagreement(ctx):
    g = _g(ctx, "D0470")
    ch = g["charts"]["authors1tev|mu=mt|raw"]
    M_ch = max(abs(cx(ch[p]["value"][str(k)])) for p in PARTS for k in ORD)
    ch["graph"]["review_value"]["0"][0] += 2e-9 * M_ch


def ctl_two_route_internal_break(ctx):
    g = _g(ctx, "D0478")
    e = g["charts"]["archived|mu2=1|raw"]["graph"]
    e["route2_value"]["0"][0] += 10.0 * e["u_abs"]["0"]


def ctl_shift_gt_3u_old(ctx):
    g = _g(ctx, "D0463")
    uq = ctx.wp4["graphs"]["D0463"]["u_quoted"]
    pub_ch = ctx.wp4["values"]["D0463"]["archived"]["archived|mu2=1|raw"]
    M_m = max(abs(complex(pub_ch["metric"]["two_re"][i], pub_ch["metric"]["two_im"][i])) for i in range(5))
    shift = 4.0 * uq * M_m
    for c in CH:
        for p in ("graph", "metric"):
            g["charts"]["archived|" + c][p]["value"]["0"][0] += shift


def ctl_prior_wp4_tampered(ctx):
    ctx.wp4["manifest_ok"] = False


def ctl_catani_overclaim(ctx):
    ctx.res["summary"]["catani_context"]["certified_by_propagated_uncertainty"] = True


def ctl_catani_wrong_driver(ctx):
    ctx.res["summary"]["catani_context"]["dominant_remaining_driver"] = "D0470"


def ctl_private_word(ctx):
    ctx.extra["README.md+extra"] = ("see run " + CANARY + " for details").encode()


def ctl_private_root(ctx):
    ctx.extra["README.md+extra"] = ("files under /" + CANARY + "/x").encode()


def ctl_at_sign_and_neon_tag(ctx):
    ctx.extra["README.md+extra"] = ("contact x" + chr(64) + "example.org tag ne" + "on-v1").encode()


def ctl_job_num_and_doubled(ctx):
    ctx.extra["README.md+extra"] = ("array task %d worker " % (4821 * 10000 + 3377) + "q" * 2).encode()


# (name, mutation, base_must_fail, extra_if_wp4_present, extra_if_route_c, needs_wp4)
CONTROLS = [
    ("corrupted entry (D0470 archived mu2=1|raw graph eps^-2)", ctl_corrupted_entry,
     {"central_values", "chart_transport", "review_agreement", "sum_and_zeros", "two_route_internal"},
     {"prior_public"}, {"route_c"}, False),
    ("wrong mu=mt transport (D0472 archived, (m_t)^(2 eps))", ctl_wrong_mu_transport,
     {"central_values", "chart_transport", "partner_relation", "review_agreement", "structure", "two_route_internal"},
     {"prior_public"}, set(), False),
    ("wrong exp transport (D0478 archived, exp(gamma_E eps))", ctl_wrong_exp_transport,
     {"central_values", "chart_transport", "partner_relation", "review_agreement", "structure", "two_route_internal"},
     {"prior_public"}, set(), False),
    ("tampered manifest (results.json bytes changed)", ctl_tamper_manifest, {"manifest"}, set(), set(), False),
    ("duplicate graph (D0472 duplicated)", ctl_duplicate_graph, {"inventory", "partner_relation", "review_agreement", "structure"}, set(), set(), False),
    ("withheld row (D0849 decision withhold)", ctl_withheld_row, {"inventory", "labels"}, set(), set(), False),
    ("D0470 relabelled as new_graph", ctl_relabel_new, {"inventory"}, set(), set(), False),
    ("F2 structural-zero label dropped (D0458)", ctl_drop_zero_label, {"labels"}, set(), set(), False),
    ("F3 uncertainty-floor label dropped (D0463)", ctl_drop_floor_label_d0463, {"labels"}, set(), set(), False),
    ("F3 uncertainty-floor label dropped (D0826)", ctl_drop_floor_label_d0826, {"labels"}, set(), set(), False),
    ("spurious label added to release graph (D0470)", ctl_spurious_label_release, {"labels"}, set(), set(), False),
    ("inflated U above 1e-9 gate (D0472)", ctl_inflated_u, {"central_values", "precision"}, set(), set(), False),
    ("review disagreement 2e-9 M_chart (D0470 authors1tev)", ctl_review_disagreement, {"central_values", "review_agreement"}, {"prior_public"}, set(), False),
    ("internal two-route mismatch |R1-R2| > u_abs (D0478)", ctl_two_route_internal_break, {"central_values", "two_route_internal"}, set(), set(), False),
    ("upgraded value shifted by 4 u_old (D0463 archived eps^0)", ctl_shift_gt_3u_old,
     {"central_values", "partner_relation", "review_agreement", "structure", "two_route_internal"},
     {"prior_public"}, {"route_c"}, True),
    ("prior WP4 package fails MANIFEST pin", ctl_prior_wp4_tampered, set(), {"prior_public"}, set(), True),
    ("Catani overclaim (certified_by_propagated_uncertainty=True)", ctl_catani_overclaim, {"catani_context"}, set(), set(), False),
    ("Catani wrong dominant remaining driver (D0470 vs D0153)", ctl_catani_wrong_driver, {"catani_context"}, set(), set(), False),
    ("privacy canary: banned word", ctl_private_word, {"privacy"}, set(), set(), False),
    ("privacy canary: banned path root", ctl_private_root, {"privacy"}, set(), set(), False),
    ("privacy canary: at-sign and worker tag", ctl_at_sign_and_neon_tag, {"privacy"}, set(), set(), False),
    ("privacy canary: job number and doubled-letter tag", ctl_job_num_and_doubled, {"privacy"}, set(), set(), False),
]


def run_controls(base):
    out = []
    has_wp4 = base.wp4 is not None
    for name, f, base_must, extra_wp4, extra_rc, needs_wp4 in CONTROLS:
        if needs_wp4 and not has_wp4:
            out.append({"control": name, "applicable": False, "ok": True, "failed_checks": []})
            continue
        ctx = copy.deepcopy(base)
        f(ctx)
        r = run_checks(ctx)
        must = set(base_must)
        if has_wp4:
            must |= set(extra_wp4)
            must |= set(extra_rc)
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
    report = {
        "package": "benchmarks/" + HERE.name,
        "all_checks_pass": ok_c,
        "all_controls_fail_as_required": ok_n,
        "checks": checks,
        "negative_controls": controls,
        "verdict": "PASS" if ok_c and ok_n else "FAIL",
    }
    if "--json" in args:
        print(json.dumps(report, indent=1, sort_keys=True))
    else:
        for k, v in checks.items():
            print("%-20s %s  %s" % (k, "PASS" if v["pass"] else "FAIL", "; ".join(v["measured"].get("failures", [])[:3])))
        for c in controls:
            print("control %-58s %s  failed=%s" % (c["control"][:58], "ok" if c["ok"] else "NOT AS REQUIRED", ",".join(c["failed_checks"])))
        print("checks: %d/%d pass; negative controls: %d/%d fail as required (%d applicable)" % (
            sum(v["pass"] for v in checks.values()), len(checks), sum(c["ok"] for c in controls), len(controls),
            sum(c["applicable"] for c in controls)))
        print("VERDICT:", report["verdict"])
    sys.exit(0 if report["verdict"] == "PASS" else 1)


if __name__ == "__main__":
    main()
