#!/usr/bin/env python3
"""Standard-library verifier of the gg WP5 eight-host precision upgrade (archived 500 GeV event only).

24 two-loop g g -> t tbar H graphs (a massless one-loop self-energy inserted into a one-loop box host), all ALREADY PUBLIC and all
release-with-label, keyed by (stable_id, cell):
  8 gg n_l^1 hosts (light-quark loop, gg-two_loop_born-1): D0159, D0156, D0499, D0494, D0490, D0464, D0487, D0157;
  16 gg n_l^0 partners (ghost and gluon loops, gg-two_loop_born-0), two per host.
Every graph is a precision upgrade of values already shipped in one of four public packages; 0 new graphs, 0 withheld.

Run from a checkout, a `git archive` extraction or a sparse clone (no network, no third-party module, writes nothing):
    python3 -B verify.py                 # all checks + negative controls; exit 0 = PASS
    python3 -B verify.py --json          # same, machine-readable report on stdout
    python3 -B verify.py --scan FILE...  # privacy scan of extra text files (e.g. a commit message); exit 0 = clean

The privacy rule compares sha256 digests only: this file holds no private word, path root, two-letter label or host name in plain text.

Checks:
  manifest          sha256 of every shipped file against MANIFEST.sha256; no unlisted or missing file
  pins              input record sha256s (file and canonical content), repository base, numerator-export commit, prior package pins
  inventory         exactly the 24 expected (stable_id, cell) keys, no duplicate key, stable id or display name; 8 gg n_l^1 hosts +
                    16 gg n_l^0 partners (one ghost and one gluon loop per host); all precision_upgrade, already public, 0 new,
                    all release-with-label, 0 withheld; public graph count 2,188/4,482 unchanged
  central_values    per-graph sha256 of the shipped charts (producer values, u_abs, review values) equals the release steward's digest
  structure         4 charts x 3 parts x eps^-4..eps^0 = 1,440 finite [Re, Im] entries; U_abs, U_over_M, M, max_U_over_M consistent
  sum_and_zeros     graph = metric + longitudinal (<= 1e-13 M); eps^-4 (all parts) and the declared longitudinal eps^-3 zeros <= 1e-13 M;
                    the D0159 family's longitudinal eps^-3 is declared and found non-zero
  chart_transport   exact raw <-> exp (exp(2 gamma_E eps)) and mu2=1 <-> mu=mt ((m_t^2)^(2 eps)) series transport, both directions,
                    every graph and part, <= 1e-13 M
  partner_relation  ghost/gluon metric (longitudinal) = rho_g(eps) (rho_L(eps)) x the host's light-quark-loop metric (longitudinal),
                    exact rational series in eps, <= 1e-12 of the chart part's largest coefficient
  prior_public      G5: every graph against its prior public package (pinned by that package's MANIFEST): |new - old| <= 3 u_old per
                    Re/Im component on every non-structural-zero entry; recorded statistics reproduced (skipped if a package is absent)
  review_agreement  independent review values: max |rev - prod|/M <= 1.0e-10 per graph, equal to the review's reported row; 1440/1440
  precision         U/M <= 1e-8 except the labelled D0263 miss; post-hoc refined families (D0490, D0157) exceed 1e-8 at the
                    pre-registered settings and meet it after, central values unchanged; producer and review rows agree
  labels            release-with-label disclosures by rule (sha256 pinned per graph) with the graph's own numbers
  d0487_overlap     D0487 host against the anchor values of the gg-wp5-x9e7ebc6e72-3hosts lane (pinned digest): <= 1e-13 M; that
                    package (when present, MANIFEST pinned) lists the host as its regression anchor and releases none of these graphs
  catani_context    the 441/443 gg n_l^1 eps^-2 residual statement (before/after, all 8 hosts needed, not certified by propagated u,
                    D0937/D0939 open, review Check 2 PARTIAL-CONFIRM) is consistent with the recorded numbers and not overclaimed
  review_summary    verdict, reviewer model, 59/59 masters <= 2.0e-10, 1,440/1,440 entries <= 1.0e-10, second-route note, review controls
  privacy           every shipped file: sha256-matched words and path roots, the at-sign, home-relative paths, doubled-letter labels
                    (other than the physics 'gg'), job/array-identifier-like numbers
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
BENCH = HERE.parent
# (display name, stable_id, cell, host, bubble, prior public package)
EXPECTED = [
    ("D0159", "83887e34207aa68d7196ca7b8bb2b592", "gg-two_loop_born-1", "D0159", "light-quark loop", "gg-wp5-box-batch1-two-ggg"),
    ("D0263", "53bc0c98d14c98232774ab6886f57c60", "gg-two_loop_born-0", "D0159", "ghost loop", "gg-wp5-box-batch1-two-ggg"),
    ("D0545", "e305b40fd60990bdc9d5e69680905a26", "gg-two_loop_born-0", "D0159", "gluon loop", "gg-wp5-box-batch1-two-ggg"),
    ("D0156", "9e6e434858c95c8337c889f35605e620", "gg-two_loop_born-1", "D0156", "light-quark loop", "gg-wp5-box-batch2"),
    ("D0265", "e1d9edf7403ead41428295a9f8144ef6", "gg-two_loop_born-0", "D0156", "ghost loop", "gg-wp5-box-batch2"),
    ("D0547", "7f6502b647e2441de5cefbfde54d31d6", "gg-two_loop_born-0", "D0156", "gluon loop", "gg-wp5-box-batch2"),
    ("D0499", "b756ebbabf81e476c05a515f362469af", "gg-two_loop_born-1", "D0499", "light-quark loop", "gg-wp5-box-batch2"),
    ("D0382", "ae3f3eb897500ec2c21033a7aac116b3", "gg-two_loop_born-0", "D0499", "ghost loop", "gg-wp5-box-batch2"),
    ("D0880", "a1702fe442506b1a3e8e9925ecc535cf", "gg-two_loop_born-0", "D0499", "gluon loop", "gg-wp5-box-batch2"),
    ("D0494", "eea3f44139ef6b4e6347d47113d9e327", "gg-two_loop_born-1", "D0494", "light-quark loop", "gg-wp5-box-batch1-one-ggg"),
    ("D0374", "16ba8e151feebd1a6a2faefe067de62b", "gg-two_loop_born-0", "D0494", "ghost loop", "gg-wp5-box-batch1-one-ggg"),
    ("D0866", "d57dafb0b74c221228c726732b6f0647", "gg-two_loop_born-0", "D0494", "gluon loop", "gg-wp5-box-batch1-one-ggg"),
    ("D0490", "3f562449a7821cc2e08780743e13a113", "gg-two_loop_born-1", "D0490", "light-quark loop", "gg-wp5-third-order-9hosts"),
    ("D0380", "c1643052a238d970394d016c5b0bf70d", "gg-two_loop_born-0", "D0490", "ghost loop", "gg-wp5-third-order-9hosts"),
    ("D0872", "8a7b6f1c42c31976d788cfa7ecfafc3b", "gg-two_loop_born-0", "D0490", "gluon loop", "gg-wp5-third-order-9hosts"),
    ("D0464", "e191a7a934c4b0da78dca4867568a84b", "gg-two_loop_born-1", "D0464", "light-quark loop", "gg-wp5-box-batch1-one-ggg"),
    ("D0344", "e9448300735b5f5a3440865db506a2ff", "gg-two_loop_born-0", "D0464", "ghost loop", "gg-wp5-box-batch1-one-ggg"),
    ("D0821", "755315b9d56aaa72f199b80d3bb3d7d3", "gg-two_loop_born-0", "D0464", "gluon loop", "gg-wp5-box-batch1-one-ggg"),
    ("D0157", "e7857598a5341b91ac7522d93bd344f2", "gg-two_loop_born-1", "D0157", "light-quark loop", "gg-wp5-third-order-9hosts"),
    ("D0268", "e372c061a48b8d5f79d044ec0e744a98", "gg-two_loop_born-0", "D0157", "ghost loop", "gg-wp5-third-order-9hosts"),
    ("D0550", "5dff63653d4c04953995d24a6d3c24da", "gg-two_loop_born-0", "D0157", "gluon loop", "gg-wp5-third-order-9hosts"),
    ("D0487", "34e8873f98b19330990c3b3902596fd9", "gg-two_loop_born-1", "D0487", "light-quark loop", "gg-wp5-third-order-9hosts"),
    ("D0377", "810a4c52e87308e67cc2a0c7727c5a4b", "gg-two_loop_born-0", "D0487", "ghost loop", "gg-wp5-third-order-9hosts"),
    ("D0869", "c62db446534873e457f38a5d9a6f8401", "gg-two_loop_born-0", "D0487", "gluon loop", "gg-wp5-third-order-9hosts"),
]
# input records (sha256 of the file and of its canonical content), repository base, numerator-export commit, prior packages
INPUTS = {
    "producer_record": {
        "file_sha256": "f16ff519c9556133450bc295ae601de55c767e162becfde25df394d22e00be29",
        "content_sha256": "3af138c921a51bb278bf21c45db2bc2adce02b250071732dbe567bfa4fa80996"
    },
    "independent_review": {
        "file_sha256": "692faf81088129cfb178c94c82f2a58869f5f67500066ab7abf9426c04b29421",
        "content_sha256": "dd98bf6b195ab564d8ef40f01df77b8751661de9376feb6cd17510623c21290f",
        "verdict": "PARTIAL-CONFIRM",
        "reviewer_model": "Claude Opus 5.5"
    },
    "content_sha256_rule": "sha256 of json.dumps(deliverable without content_sha256, sort_keys=True, separators=(',', ':'), ensure_ascii=True)",
    "repository_base": "4aa2572e0ff283c685bd05ed2937f8ef328cfb35",
    "numerator_exports_commit": "6912e854e163391b19b2ba67ad1c9b1857cbfeca",
    "prior_public_packages": {
        "gg-wp5-box-batch1-two-ggg": {
            "dir": "benchmarks/gg-wp5-box-batch1-two-ggg",
            "manifest_sha256": "163e24772f2371e90dade33eff4667fae6b13850b83fde83f4a0c9bac29f49db",
            "release_values_sha256": "77d78dc379adac347bd8af6256a83ad1a6a6c26f7013dc45718acb59bbe82085"
        },
        "gg-wp5-box-batch2": {
            "dir": "benchmarks/gg-wp5-box-batch2",
            "manifest_sha256": "1abe041eeb80140a82207c229c10b278ebf272976732251200fc78b7ace46330",
            "release_values_sha256": "00c2edc0efe5481063d5ab5c415a94d9f6ba21fee8a4624ae5106009ecb49474"
        },
        "gg-wp5-box-batch1-one-ggg": {
            "dir": "benchmarks/gg-wp5-box-batch1-one-ggg",
            "manifest_sha256": "537a6c76e12f9d688e8c8539189e543207f59b2194f163d54f98307a6d96fdc9",
            "release_values_sha256": "5f383343561c0688398c359908c65de2fa60d07e26dfc87b16917998b2a05efd"
        },
        "gg-wp5-third-order-9hosts": {
            "dir": "benchmarks/gg-wp5-third-order-9hosts",
            "manifest_sha256": "6fdace98339c940022662f0e39ccd2fc67d95681a75843cb82dc7dae00dce662",
            "release_values_sha256": "53e86f77b154384e80e3de3dac03c9d7599d12c520e37350502d8b42d608e86b"
        }
    }
}
# MANIFEST.sha256 digests of the prior public packages at the base commit
PUB = {
    "gg-wp5-box-batch1-two-ggg": "163e24772f2371e90dade33eff4667fae6b13850b83fde83f4a0c9bac29f49db",
    "gg-wp5-box-batch2": "1abe041eeb80140a82207c229c10b278ebf272976732251200fc78b7ace46330",
    "gg-wp5-box-batch1-one-ggg": "537a6c76e12f9d688e8c8539189e543207f59b2194f163d54f98307a6d96fdc9",
    "gg-wp5-third-order-9hosts": "6fdace98339c940022662f0e39ccd2fc67d95681a75843cb82dc7dae00dce662"
}
# MANIFEST.sha256 digest of benchmarks/gg-wp5-x9e7ebc6e72-3hosts and sha256 of the canonical D0487-host anchor values of that lane
X9_MANIFEST_SHA = "daf921bf6fba735e3cd1b7a3ae7fe66f63752cfb81728c0b7de84b810ed2cd1f"
ANCHOR_SHA = "c12417f76f3b781b4ef399324a4c06e8d6458127e1b6517c66eecda474300557"
# sha256 of the canonical JSON of each graph's shipped charts (producer value, u_abs, U_abs, U_over_M, review_value)
ENTRY_SHA = {
    "83887e34207aa68d7196ca7b8bb2b592|gg-two_loop_born-1": "59558fbf6c0b99ec7b92b0768925cdd968f48ecb6e533d1251e5f71f95a87a62",
    "53bc0c98d14c98232774ab6886f57c60|gg-two_loop_born-0": "0cc0885af16f5c07dc73bec76638e469bb9fdb65e50d30a523e06d6aa217be07",
    "e305b40fd60990bdc9d5e69680905a26|gg-two_loop_born-0": "dae795c28d8ca63cffb547c77ec53b10ac261fce20c7d1036aec2ce66b4fe919",
    "9e6e434858c95c8337c889f35605e620|gg-two_loop_born-1": "e55e706799e4717f1c605730bae79427c5e18d9a3c5cfa90c405b2d314c5a55b",
    "e1d9edf7403ead41428295a9f8144ef6|gg-two_loop_born-0": "c775b873f466d61d12126f4ebefe2a64edbb2781a02c2288a4bd81e34e32a134",
    "7f6502b647e2441de5cefbfde54d31d6|gg-two_loop_born-0": "a1a115b4118ed7cd13107da890f493cbe2fd0cf5a0a71566f53da0baa76e1b43",
    "b756ebbabf81e476c05a515f362469af|gg-two_loop_born-1": "4412bd305390c9fef6b074f313c9928364c127c93f9d184f11c9b5cbace2e641",
    "ae3f3eb897500ec2c21033a7aac116b3|gg-two_loop_born-0": "c957fe782ab6127ee33b648bc1c0d3d84b5437b2ffdd84d05ccffce7ad84dc10",
    "a1702fe442506b1a3e8e9925ecc535cf|gg-two_loop_born-0": "f6fb221d9b538c8e5799a627059876b76f56faed2605f21aadb9385dcd2f1def",
    "eea3f44139ef6b4e6347d47113d9e327|gg-two_loop_born-1": "71e301f6d1d2339ecb2846bd64ab84cbb9f5a4bae10bffa0dd4b89c8bacc92ef",
    "16ba8e151feebd1a6a2faefe067de62b|gg-two_loop_born-0": "38d2799337a4a715dcaf36a5ac8b7e17cbbd3cee35cedd8512c7c80f5490dff1",
    "d57dafb0b74c221228c726732b6f0647|gg-two_loop_born-0": "427ba5873be22eb5bb5b9a571147703b16731f1552f2c465fd1473ef5534fccf",
    "3f562449a7821cc2e08780743e13a113|gg-two_loop_born-1": "e0e20e849088ffcf5d00ac9ea503b057b8738c936c51339f7bc1b5de52467f3e",
    "c1643052a238d970394d016c5b0bf70d|gg-two_loop_born-0": "9f76f38cd5ed2a3f37983c9a102dda42ca3188f40eb0a76c859e3ba85bace7db",
    "8a7b6f1c42c31976d788cfa7ecfafc3b|gg-two_loop_born-0": "f55ddafb0840a4e86b2100a830a01052959981b46498fe7745bb2f99fd41377d",
    "e191a7a934c4b0da78dca4867568a84b|gg-two_loop_born-1": "3759abcf9c774e68e2f217972ff26c25e5eb748ad6dc4f642dafe520663ac6d0",
    "e9448300735b5f5a3440865db506a2ff|gg-two_loop_born-0": "f3c2b02342382980468257044624e920346d07308d3b99264357667c05cd2985",
    "755315b9d56aaa72f199b80d3bb3d7d3|gg-two_loop_born-0": "210672a68a63420053629bc00fc4fadcd68091a50323bdafbf47b219eb3cf2c0",
    "e7857598a5341b91ac7522d93bd344f2|gg-two_loop_born-1": "dfef26747b5006837d44ba5db9c790d299214c26b217eba3facf8771a080d459",
    "e372c061a48b8d5f79d044ec0e744a98|gg-two_loop_born-0": "b9459a82029fbb3cf2d0a529991689c00338dd4d114ebadbbd5660b179f41340",
    "5dff63653d4c04953995d24a6d3c24da|gg-two_loop_born-0": "fc0a5203bf2042d752302508003a3e29db96dd92a9801559c399809c7c2a5695",
    "34e8873f98b19330990c3b3902596fd9|gg-two_loop_born-1": "aa232ef136846576ba1f7be3a0f27befd193f9f1a44f47bbbc516f2b46fb31f9",
    "810a4c52e87308e67cc2a0c7727c5a4b|gg-two_loop_born-0": "647df9ef190f14808015a850710f74fcf9e2b69fd6c725248a999944f539ad44",
    "c62db446534873e457f38a5d9a6f8401|gg-two_loop_born-0": "d2cb81584b027b79b13c2ba23d1c628b8fc4c5180a6b61d50e6abe08a94d562f"
}
# sha256 of the canonical JSON of each graph's disclosure labels
LABEL_SHA = {
    "83887e34207aa68d7196ca7b8bb2b592|gg-two_loop_born-1": "d2bf473c6d0ebc60bd95527bc26937cd2c48d229010ff532a50e088cad9e7396",
    "53bc0c98d14c98232774ab6886f57c60|gg-two_loop_born-0": "06a44ed8b457a32da0c25492e896799baa0f3b33bfb25b9e88b95a7d188043aa",
    "e305b40fd60990bdc9d5e69680905a26|gg-two_loop_born-0": "e0aa808afe2ac6d91940895c9570fd9af8507cd881007d2a08177c00ee1d428c",
    "9e6e434858c95c8337c889f35605e620|gg-two_loop_born-1": "e4f4613c93e3817c0dc3df9e66ac6beee67010535d4d19f89ac2ea6ba0687f15",
    "e1d9edf7403ead41428295a9f8144ef6|gg-two_loop_born-0": "837b9ca90f93824ed369db398ae1bb18e1645f53ce2e454e02b1b346575a612f",
    "7f6502b647e2441de5cefbfde54d31d6|gg-two_loop_born-0": "50a5a8ee77a59a37731890a0bfb2317f03633dd56951f65871713f963ee9613c",
    "b756ebbabf81e476c05a515f362469af|gg-two_loop_born-1": "4212f569d4b03055cc576802fdc5bad41c1c13e041b9ab021d2daef171b5d1b1",
    "ae3f3eb897500ec2c21033a7aac116b3|gg-two_loop_born-0": "c90a4bc94b4dcc799cf4f1f42b31634fbca1a6b81b63e2b789b91a14576251f1",
    "a1702fe442506b1a3e8e9925ecc535cf|gg-two_loop_born-0": "ee4fe64c2bdc0f0f7e1c7c1aec4fd7a3269d6cebaa5bcec3d4b9c1d911c8f248",
    "eea3f44139ef6b4e6347d47113d9e327|gg-two_loop_born-1": "73d5721cac59753cb8f05c184ba84420f92ac7d3f55f12083183b5e3ae2c6ad9",
    "16ba8e151feebd1a6a2faefe067de62b|gg-two_loop_born-0": "3c2cb212c42e354d4be9a74503687aa1edafae1c37db3b9c688e534ca93aa317",
    "d57dafb0b74c221228c726732b6f0647|gg-two_loop_born-0": "dad3192d6c8823fdebc6fb42b16691a1680c66162c1a33db526db09f910ebf09",
    "3f562449a7821cc2e08780743e13a113|gg-two_loop_born-1": "70cb95f2978db7b98b55f0b723a9f7a54b006aa82b2bec057096da4c05a6489c",
    "c1643052a238d970394d016c5b0bf70d|gg-two_loop_born-0": "4dcdc6b74cd98438685a815abeebac99790be1bdc34990ba9bb7a4aa0418e5d9",
    "8a7b6f1c42c31976d788cfa7ecfafc3b|gg-two_loop_born-0": "cc908aa29e9eb8514c18eedbbf769593a9550f31f520f437192459b5637d1a4f",
    "e191a7a934c4b0da78dca4867568a84b|gg-two_loop_born-1": "f123fdca2d80043bb70de146b55d0abd4a2588fc0a5ce55b09fb9819af22d681",
    "e9448300735b5f5a3440865db506a2ff|gg-two_loop_born-0": "5a7db1544f0331b181008f0ba825fd9fbcbea40b8e46ae3bfc8a4c3edb2ec0ed",
    "755315b9d56aaa72f199b80d3bb3d7d3|gg-two_loop_born-0": "acb5e462e3354280779b3212fff3b69fd049cac97e13fe4723ca9bfeeb33646d",
    "e7857598a5341b91ac7522d93bd344f2|gg-two_loop_born-1": "8304f8efec6e3d017691e31548a1490d11aa85c91368112c640d0b309c241e79",
    "e372c061a48b8d5f79d044ec0e744a98|gg-two_loop_born-0": "3d04ec7c10b296546b152065628a3a51f28a903fad64154d17afa4597e68309f",
    "5dff63653d4c04953995d24a6d3c24da|gg-two_loop_born-0": "d4de5130e426815d2140ad4334a260565a98eef74683ec8e3df5c69bcd495e84",
    "34e8873f98b19330990c3b3902596fd9|gg-two_loop_born-1": "25b2c61f0955d0dca632191ec71269c5ff862b3ddc80d320d1cd01bb6518b4b7",
    "810a4c52e87308e67cc2a0c7727c5a4b|gg-two_loop_born-0": "ca49547ae9787eb18353b19ffd01c82ca4ce16fedf71822da89fa8ecce1a4e21",
    "c62db446534873e457f38a5d9a6f8401|gg-two_loop_born-0": "02302b912096d2151f09be211af6070084fdbb092f9d134fb42233d68dc27b7f"
}
EV = "archived"
CH = ("mu2=1|exp", "mu2=1|raw", "mu=mt|exp", "mu=mt|raw")
PARTS = ("graph", "metric", "longitudinal")
ORD = (-4, -3, -2, -1, 0)
MT = 173.3
EG = 0.5772156649015329
TOL_REL = 1e-13
PARTNER_TOL = 1e-12     # mu=mt charts carry (2 log m_t^2)^k / k! transport factors: double-precision floor ~1.3e-13
REV_BOUND = 1.0e-10
MASTER_BOUND = 2.0e-10
U_TARGET = 1e-8
U_MISS = {"D0263": 1.3e-8}
HOSTS = ["D0159", "D0156", "D0499", "D0494", "D0490", "D0464", "D0157", "D0487"]
REFINED_HOSTS = {"D0490", "D0157"}
RERUN_HOST = "D0487"
ZERO_HOST = "D0156"
NONZERO_L3_HOST = "D0159"
CELL = {"light-quark loop": "gg-two_loop_born-1", "ghost loop": "gg-two_loop_born-0", "gluon loop": "gg-two_loop_born-0"}
NL = {"light-quark loop": "n_l^1", "ghost loop": "n_l^0", "gluon loop": "n_l^0"}
KEYS = ["%s|%s" % (s, c) for _, s, c, _, _, _ in EXPECTED]
README_STATEMENTS = [
    "precision upgrade", "0 new graphs", "2,188/4,482", "release-with-label", "(stable_id, cell)", "archived only", "6912e854",
    "Clifford algebra", "(192, 256)", "1.27e-8", "structural zero", "2.3e-20", "gg-wp5-x9e7ebc6e72-3hosts", "ninjars", "oneloopmaster",
    "TIRust", "(1+eps)", "59/59", "1,440/1,440", "PARTIAL-CONFIRM", "D0937", "D0939", "D0470", "all 8", "Claude Opus 5.5",
    "python3 -B verify.py", "graph = metric + longitudinal", "3 u_old",
]

# ---------------------------------------------------------------- privacy digests (sha256 of lower-case tokens / path roots)
# user, machine, cluster and scheduler words (the bare model-family word is allowed: the reviewer model is named; path-like forms stay banned), run labels, login words, quota-receipt digest prefixes
BANNED_TOKEN_SHA = frozenset([
    "8685456c0c4d6b7a4fe7f7b80468f45fb6679b8c2b364861277a80e98ee67bcf",
    "57a46c5383ceadf02805ebaea8bb4baaab7889b97e1bbff7766303adb34b944e",
    "67278b6ffdab941cdbe72a053af836e8383aa486f65db8c8e676170ffc2cd0a3",
    "82a6efe2a510cb14424949f646aae7944385b00654496d02acc5405b73316788",
    "85f5e10431f69bc2a14046a13aabaefc660103b6de7a84f75c4b96181d03f0b5",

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


CANARY = "canary" + sha_s("gg-wp5-8hosts-precision-upgrade-canary")[:10]   # not private; banned below so the privacy controls need no private word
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
        self.x9 = load_x9()

    def graphs(self):
        return self.res.get("graphs", [])


def load_public():
    """prior public archived values, each package pinned by its MANIFEST; {package: None} when absent"""
    out = {}
    for pk, man_sha in PUB.items():
        d = BENCH / pk
        man = d / "MANIFEST.sha256"
        if not man.is_file():
            out[pk] = None
            continue
        e = {"manifest_ok": sha(man.read_bytes()) == man_sha, "files_ok": True, "entries": {}}
        listed = dict(reversed(x.split("  ", 1)) for x in man.read_text().splitlines() if x.strip())
        p = d / "fixtures" / "release-values.json.gz"
        if not p.is_file():
            e["files_ok"] = False
            out[pk] = e
            continue
        b = p.read_bytes()
        if listed.get("fixtures/release-values.json.gz") != sha(b):
            e["files_ok"] = False
        for v in json.loads(gzip.decompress(b))["graph_events"].values():
            if v.get("event") == EV and v.get("bubble") in CELL:
                e["entries"]["%s|%s" % (v["graph_id"], CELL[v["bubble"]])] = v
        out[pk] = e
    return out


def load_x9():
    man = BENCH / "gg-wp5-x9e7ebc6e72-3hosts" / "MANIFEST.sha256"
    if not man.is_file():
        return None
    out = {"manifest_ok": sha(man.read_bytes()) == X9_MANIFEST_SHA}
    listed = dict(reversed(x.split("  ", 1)) for x in man.read_text().splitlines() if x.strip())
    rb = (man.parent / "results.json").read_bytes()
    out["results_ok"] = listed.get("results.json") == sha(rb)
    out["results"] = json.loads(rb)
    return out


def res(out, name, bad, compared, measured):
    measured = dict(measured)
    measured["failures"] = [str(x) for x in bad][:20]
    out[name] = {"pass": not bad, "compared": compared, "measured": measured}


def cx(v):
    return complex(v[0], v[1])


def ser(p, field="value"):
    return {n: cx(p[field][str(n)]) for n in ORD}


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


def f2(x):
    return "%.2g" % x


def zero_entry(g, p, o):
    return o == -4 or (p == "longitudinal" and o == -3 and g.get("structural_zeros", {}).get("longitudinal_eps^-3") is True)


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
    size = sum(len(b) for b in ctx.files.values())
    if size > 5 * 1024 * 1024:
        bad.append("package larger than 5 MiB: %d bytes" % size)
    res(out, "manifest", bad, len(listed), {"files": sorted(listed), "bytes": size, "rule": "every shipped file except MANIFEST.sha256 listed with its sha256; <= 5 MiB"})


def check_pins(ctx, out):
    bad = []
    if ctx.res.get("inputs") != INPUTS:
        bad.append("inputs differ from the pinned records")
    if ctx.res.get("schema") != "gg-wp5-8hosts-precision-upgrade/1":
        bad.append("schema")
    ev = ctx.res.get("event", {})
    if ev.get("name") != EV or ev.get("m_t_GeV") != MT or ev.get("sqrt_s_GeV") != 500.0:
        bad.append("event")
    res(out, "pins", bad, 4, {"producer_record_file_sha256": INPUTS["producer_record"]["file_sha256"],
                              "independent_review_file_sha256": INPUTS["independent_review"]["file_sha256"],
                              "repository_base": INPUTS["repository_base"]})


def check_inventory(ctx, out):
    bad = []
    gs = ctx.graphs()
    keys = [g.get("key") for g in gs]
    for what, vals in (("key", keys), ("stable_id", [g.get("stable_id") for g in gs]), ("display name", [g.get("graph") for g in gs])):
        if len(set(vals)) != len(vals):
            bad.append("duplicate " + what)
    if len(gs) != 24 or sorted(set(keys)) != sorted(KEYS):
        bad.append("key set differs from the expected 24 (%d rows)" % len(gs))
    exp = {"%s|%s" % (s, c): (n, s, c, h, b, pk) for n, s, c, h, b, pk in EXPECTED}
    hosts = {}
    for g in gs:
        e = exp.get(g.get("key"))
        if e is None:
            bad.append(("unexpected key", g.get("key")))
            continue
        got = (g.get("graph"), g.get("stable_id"), g.get("cell"), g.get("host"), g.get("bubble"), g.get("prior_public", {}).get("package"))
        if got != e:
            bad.append((e[0], "identity", got))
        if g.get("key") != "%s|%s" % (g.get("stable_id"), g.get("cell")) or CELL.get(g.get("bubble")) != g.get("cell"):
            bad.append((e[0], "key or cell from bubble"))
        if g.get("n_l_power") != NL.get(g.get("bubble")) or g.get("event") != EV or len(str(g.get("stable_id"))) != 32:
            bad.append((e[0], "n_l, event or stable_id form"))
        if (g.get("package_role"), g.get("already_public"), g.get("new_graph"), g.get("decision")) != ("precision_upgrade", True, False, "release-with-label"):
            bad.append((e[0], "role/decision", g.get("package_role"), g.get("already_public"), g.get("new_graph"), g.get("decision")))
        if g.get("prior_public", {}).get("dashboard_status_at_base") != "complete":
            bad.append((e[0], "not complete at the base"))
        hosts.setdefault(g.get("host"), []).append(g.get("bubble"))
    if sorted(hosts) != sorted(HOSTS) or any(sorted(v) != ["ghost loop", "gluon loop", "light-quark loop"] for v in hosts.values()):
        bad.append("host groups must be one light-quark, ghost and gluon loop for each of the 8 hosts")
    n1 = sum(g.get("cell") == "gg-two_loop_born-1" for g in gs)
    n0 = sum(g.get("cell") == "gg-two_loop_born-0" for g in gs)
    s = ctx.res.get("summary", {})
    if (n1, n0) != (8, 16) or (s.get("graphs"), s.get("gg_nl1_hosts"), s.get("gg_nl0_partners"), s.get("new_graphs"), s.get("precision_upgrades"),
                               s.get("withheld")) != (len(gs), n1, n0, 0, len(gs), 0) or s.get("hosts") != HOSTS:
        bad.append("summary counts")
    if s.get("release_table_counts") != {"release": 0, "release-with-label": 24, "withhold": 0} or \
            sum(g.get("decision") == "release-with-label" for g in gs) != 24:
        bad.append("release table counts")
    pc = s.get("public_graph_count", {})
    if (pc.get("complete_before"), pc.get("complete_after"), pc.get("all"), pc.get("dashboard_commit")) != (2188, 2188, 4482, INPUTS["repository_base"]):
        bad.append("public graph count must stay 2188/4482")
    res(out, "inventory", bad, len(gs), {"graphs": len(gs), "gg_nl1_hosts": n1, "gg_nl0_partners": n0, "new_graphs": 0, "withheld": 0,
        "public_graph_count": "%s/%s" % (pc.get("complete_after"), pc.get("all")), "rule": "key = stable_id|cell; 24 keys exactly, unique"})


def check_central_values(ctx, out):
    bad = []
    for g in ctx.graphs():
        if sha(canon(g.get("charts"))) != ENTRY_SHA.get(g.get("key")):
            bad.append((g.get("graph"), "charts sha256"))
    res(out, "central_values", bad, len(ctx.graphs()), {"rule": "sha256 of each graph's canonical charts equals the release steward's digest"})


def check_structure(ctx, out):
    bad, n = [], 0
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
                if sorted(e) != ["U_abs", "U_over_M", "review_value", "u_abs", "value"] or \
                        any(sorted(e[f]) != sorted(str(k) for k in ORD) for f in ("value", "u_abs", "review_value")):
                    bad.append((g["graph"], c, p, "fields or orders"))
                    ok = False
                    continue
                for k in ORD:
                    n += 1
                    xs = e["value"][str(k)] + e["review_value"][str(k)] + [e["u_abs"][str(k)]]
                    if len(e["value"][str(k)]) != 2 or not all(isinstance(x, float) and math.isfinite(x) for x in xs) or e["u_abs"][str(k)] < 0:
                        bad.append((g["graph"], c, p, k, "finite"))
                if e["U_abs"] != max(e["u_abs"].values()):
                    bad.append((g["graph"], c, p, "U_abs"))
                if abs(e["U_over_M"] - e["U_abs"] / g["M"]) > 1e-15 * e["U_over_M"]:
                    bad.append((g["graph"], c, p, "U_over_M"))
                ums.append(e["U_over_M"])
        if not ok:
            continue
        M = max(abs(cx(C[EV + "|" + c]["graph"]["value"][str(k)])) for c in ("mu2=1|raw", "mu2=1|exp") for k in ORD)
        if M != g["M"] or g["max_U_over_M"] != max(ums):
            bad.append((g["graph"], "M or max_U_over_M"))
    s = ctx.res.get("summary", {})
    if n != 1440 or s.get("entries") != n:
        bad.append("entry count %d (summary %s), expected 1440" % (n, s.get("entries")))
    if s.get("max_U_prod_over_M") != max((g.get("max_U_over_M", 1) for g in ctx.graphs()), default=None):
        bad.append("summary max_U_prod_over_M")
    res(out, "structure", bad, n, {"entries": n, "rule": "4 charts x 3 parts x eps^-4..eps^0 finite [Re, Im]; U_abs = max u_abs; U_over_M = U_abs/M; "
        "M = max |graph| over mu2=1 charts; max_U_over_M = max U_over_M"})


def check_sum_and_zeros(ctx, out):
    bad, ws, wz, n, nz = [], 0.0, 0.0, 0, 0
    for g in ctx.graphs():
        M = g["M"]
        decl = g.get("structural_zeros", {})
        if decl.get("eps^-4") != "all parts" or decl.get("longitudinal_eps^-3") != (g.get("host") != NONZERO_L3_HOST):
            bad.append((g["graph"], "structural-zero declaration"))
        for c in CH:
            s = {p: ser(g["charts"][EV + "|" + c][p]) for p in PARTS}
            r = max(abs(s["graph"][k] - s["metric"][k] - s["longitudinal"][k]) for k in ORD) / M
            z = max(abs(s[p][-4]) for p in PARTS) / M
            l3 = abs(s["longitudinal"][-3]) / M
            if decl.get("longitudinal_eps^-3") is True:
                z = max(z, l3)
            elif l3 <= 1e-10:
                bad.append((g["graph"], c, "declared non-zero longitudinal eps^-3 is ~0", l3))
            else:
                nz += 1
            ws, wz, n = max(ws, r), max(wz, z), n + 1
            if r > TOL_REL:
                bad.append((g["graph"], c, "graph != metric + longitudinal", r))
            if z > TOL_REL:
                bad.append((g["graph"], c, "structural zero", z))
    res(out, "sum_and_zeros", bad, n, {"worst_graph_minus_parts_over_M": ws, "worst_structural_zero_over_M": wz, "tolerance_over_M": TOL_REL,
        "nonzero_longitudinal_eps-3_charts": nz, "rule": "graph = metric + longitudinal; eps^-4 (all parts) and the declared longitudinal eps^-3 vanish"})


def check_chart_transport(ctx, out):
    bad, worst, at, n = [], 0.0, None, 0
    L2, G2 = 2 * math.log(MT ** 2), 2 * EG
    maps = (("mu2=1|raw", "mu2=1|exp", G2), ("mu2=1|raw", "mu=mt|raw", L2), ("mu2=1|raw", "mu=mt|exp", L2 + G2),
            ("mu=mt|raw", "mu=mt|exp", G2), ("mu=mt|exp", "mu2=1|raw", -(L2 + G2)), ("mu2=1|exp", "mu=mt|exp", L2),
            ("mu2=1|exp", "mu2=1|raw", -G2), ("mu=mt|raw", "mu2=1|raw", -L2))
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
    for h in sorted(hosts):
        byb = {}
        for g in hosts[h]:
            byb.setdefault(g.get("bubble"), []).append(g)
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
                    if r > PARTNER_TOL:
                        bad.append((x["graph"], c, p, r))
    res(out, "partner_relation", bad, n, {"worst_over_chart_part_max": worst, "at": at, "tolerance": PARTNER_TOL,
        "rho": {b: {"rho_g": RHO[b][0][:4], "rho_L": RHO[b][1][:4]} for b in RHO},
        "coefficients": "rho_X = (C_A/T_F) c_X/c, c = -2(D-2)/(D-1); gluon c_g = (6D-5)/(4(D-1)), c_L = (7D-6)/(4(D-1)); "
                        "ghost c_g = 1/(4(D-1)), c_L = -(D-2)/(4(D-1)); D = 4 - 2 eps"})


def g5_stats(g, P):
    n = ok = excl = 0
    worst, at = 0.0, None
    for c in CH:
        for p in PARTS:
            for k in ORD:
                d = cx(g["charts"][EV + "|" + c][p]["value"][str(k)]) - cx(P["charts"][EV + "|" + c][p]["value"][str(k)])
                uo = P["charts"][EV + "|" + c][p]["u_abs"][str(k)]
                for dv in (d.real, d.imag):
                    if zero_entry(g, p, k):
                        excl += 1
                        continue
                    n += 1
                    r = abs(dv) / uo if uo > 0 else (0.0 if dv == 0 else math.inf)
                    ok += r <= 3
                    if r > worst:
                        worst, at = r, [c, p, k]
    return n, ok, excl, worst, at


def check_prior_public(ctx, out):
    bad, n_all, ok_all, worst, present = [], 0, 0, 0.0, []
    for g in ctx.graphs():
        pk = g.get("prior_public", {}).get("package")
        pub = ctx.public.get(pk)
        if pub is None:
            continue
        present.append(pk)
        if not pub["manifest_ok"] or not pub["files_ok"]:
            bad.append((pk, "prior package does not match its pinned MANIFEST"))
            continue
        P = pub["entries"].get(g["key"])
        if P is None or P.get("graph") != g["graph"] or P.get("host") != g["host"]:
            bad.append((g["graph"], "not found in its prior package"))
            continue
        n, ok, excl, w, at = g5_stats(g, P)
        n_all, ok_all, worst = n_all + n, ok_all + ok, max(worst, w)
        if ok != n:
            bad.append((g["graph"], "%d/%d components within 3 u_old" % (ok, n), w, at))
        rec = g.get("g5_vs_prior_public", {})
        if (rec.get("compared_components"), rec.get("within_3_u_old"), rec.get("structural_zero_components_excluded")) != (n, ok, excl) or \
                abs(rec.get("max_abs_d_over_u_old", -1) - w) > 1e-12 * max(w, 1e-300) or rec.get("at") != at:
            bad.append((g["graph"], "recorded G5 statistics not reproduced"))
        prior = g.get("prior_public", {})
        if prior.get("status") != P.get("status") or prior.get("public_max_U_over_M") != P.get("max_U_over_M") or prior.get("public_M") != P.get("M"):
            bad.append((g["graph"], "prior status/U/M not as published"))
    absent = sorted(pk for pk, v in ctx.public.items() if v is None)
    res(out, "prior_public", bad, n_all, {"packages_present": sorted(set(present)), "packages_absent": absent,
        "components_within_3_u_old": "%d/%d" % (ok_all, n_all), "max_abs_d_over_u_old": worst,
        "note": "skipped for graphs whose prior package is not in this checkout" if absent else "",
        "rule": "|new - old| <= 3 u_old per Re/Im component, every non-structural-zero entry; prior package pinned by its MANIFEST"})


def check_review_agreement(ctx, out):
    bad, worst, n, okn = [], 0.0, 0, 0
    for g in ctx.graphs():
        w = 0.0
        for c in CH:
            for p in PARTS:
                e = g["charts"][EV + "|" + c][p]
                for k in ORD:
                    d = abs(cx(e["value"][str(k)]) - cx(e["review_value"][str(k)])) / g["M"]
                    n += 1
                    okn += d <= REV_BOUND
                    w = max(w, d)
        worst = max(worst, w)
        rrow = g.get("review", {}).get("max_rel_diff_vs_producer", -1)
        if w > REV_BOUND:
            bad.append((g["graph"], "review disagreement", w))
        if abs(rrow - w) > 1e-6 * w + 1e-300:
            bad.append((g["graph"], "recomputed %.6g != review row %.6g" % (w, rrow)))
        if g.get("review", {}).get("A1_entries_within_tolerance") != "60/60":
            bad.append((g["graph"], "review A1"))
    ra = ctx.res.get("summary", {}).get("review_agreement", {})
    if (ra.get("entries"), ra.get("within_tolerance"), ra.get("bound")) != (n, okn, REV_BOUND) or n != 1440 or ra.get("worst_abs_rev_minus_prod_over_M") != worst \
            or abs(ra.get("review_reported_max_rel_diff_vs_producer_over_M", -1) - worst) > 1e-6 * worst:
        bad.append("summary review agreement")
    res(out, "review_agreement", bad, n, {"entries_within_bound": "%d/%d" % (okn, n), "worst_abs_rev_minus_prod_over_M": worst, "bound_over_M": REV_BOUND})


def check_precision(ctx, out):
    bad = []
    s = ctx.res.get("summary", {})
    for g in ctx.graphs():
        u, u0, h = g["max_U_over_M"], g.get("max_U_over_M_preregistered_settings"), g["host"]
        lim = U_MISS.get(g["graph"], U_TARGET)
        if u > lim:
            bad.append((g["graph"], "U/M %.3g > %.3g" % (u, lim)))
        if (g["graph"] in U_MISS) != (u > U_TARGET):
            bad.append((g["graph"], "U/M target-miss list"))
        rv = g.get("review", {})
        if rv.get("max_U_over_M") != u or rv.get("max_U_over_M_at_preregistered_producer_settings") != u0 or abs(rv.get("M_GeV-2", 0) - g["M"]) > 1e-12 * g["M"]:
            bad.append((g["graph"], "producer and review rows differ"))
        if g.get("central_values_unchanged_by_refinement") is not True:
            bad.append((g["graph"], "central values changed by the refinement"))
        refined = h in REFINED_HOSTS or h == RERUN_HOST
        if refined != g.get("route1_settings", "").startswith("(n 192,256"):
            bad.append((g["graph"], "route-1 settings"))
        if h in REFINED_HOSTS and not (u0 > U_TARGET >= u):
            bad.append((g["graph"], "refined family must miss 1e-8 at the pre-registered settings and meet it after"))
        if not refined and u0 != u:
            bad.append((g["graph"], "unrefined graph: pre-registered U/M must equal the shipped U/M"))
    if s.get("U_over_M_target") != U_TARGET or s.get("U_over_M_target_misses") != sorted(U_MISS):
        bad.append("summary target misses")
    res(out, "precision", bad, len(ctx.graphs()), {"max_U_over_M": max((g["max_U_over_M"] for g in ctx.graphs()), default=None), "target": U_TARGET,
        "misses": sorted(U_MISS), "refined_hosts": sorted(REFINED_HOSTS), "rerun_host": RERUN_HOST})


L_ARCH = ("event: archived only (sqrt(s) = 500 GeV, m_t = 173.3 GeV); the previously public authors1tev (1 TeV) values, where present, "
          "are not changed by this package")
L_NUM = ("numerator source: the exported numerators (public commit 6912e854) are the same inputs as the already-public values; they were "
         "verified against the published packages (G5) and by the review's numerator-perturbation control (NC4), not re-derived from the "
         "Clifford algebra by the review")
UPG_RE = re.compile(r"^precision upgrade of an already public graph, not a new graph: supersedes the archived-event values of benchmarks/(\S+) "
                    r"\(public max U/M = (\S+) -> (\S+)\); (\d+)/(\d+) non-structural-zero components within 3 u_old \(max \|d\|/u_old = (\S+)\), "
                    r"0 shifts > 3 u_old$")
UNC_RE = re.compile(r"^uncertainty: shipped U = producer per-order u_abs = 3 sigma route-1 propagation \+ \|R1 - R2\| \(max U/M = (\S+)\); "
                    r"the independent pure-Rust review reproduces every entry to max \|rev-prod\|/M = (\S+)$")
REF_RE = re.compile(r"^post-hoc uncertainty refinement: U/M <= 1e-8 was reached only after the producer's post-hoc \(192, 256\) route-1 "
                    r"refinement \(pre-registered settings: max U/M = (\S+); refined: (\S+)\); central values unchanged, independently "
                    r"reproduced to <= 1.0e-10 of graph scale by the review's pure-Rust evaluator$")
RER_RE = re.compile(r"^re-run note: route 2 was re-run with the pre-registered settings and route 1 refined at \(192, 256\) so that every "
                    r"D0487 master is computed in this lane \(max U/M = (\S+) -> (\S+)\); central values unchanged$")
OVL_RE = re.compile(r"^overlap: the D0487 host \(D0487, D0377, D0869\) is the regression anchor of benchmarks/gg-wp5-x9e7ebc6e72-3hosts "
                    r"\(not released there\); these central values agree with that lane's anchor values to max \|d\|/M = (\S+) over 60/60 "
                    r"entries \((\d+)/60 bit-identical, the others differ at double-precision round-off\)$")
MISS_RE = re.compile(r"^U/M target miss: max U/M = (\S+), slightly above the 1e-8 target \(host D0159 was not refined\)$")
ZERO_RE = re.compile(r"^structural zero: longitudinal eps\^-3 is a structural zero that appears at floating-point round-off \(\|v\| = (\S+) "
                     r"GeV\^-2, \|v\|/M = (\S+), the same in every chart; flagged by the review's G5' comparison in the mu2=1 exp and raw "
                     r"charts\); treat as 0$")


def check_labels(ctx, out):
    bad = []
    ov = ctx.res.get("summary", {}).get("d0487_overlap", {}).get("comparison", {})
    for g in ctx.graphs():
        L, n, h = g.get("labels", []), g.get("graph"), g.get("host")
        if sha(canon(L)) != LABEL_SHA.get(g.get("key")):
            bad.append((n, "labels differ from the pinned disclosure labels"))
        m = {name: [x for x in (rx.match(t) for t in L) if x] for name, rx in
             (("upg", UPG_RE), ("unc", UNC_RE), ("ref", REF_RE), ("rer", RER_RE), ("ovl", OVL_RE), ("miss", MISS_RE), ("zero", ZERO_RE))}
        want = {"upg": 1, "unc": 1, "ref": int(h in REFINED_HOSTS), "rer": int(h == RERUN_HOST), "ovl": int(h == RERUN_HOST),
                "miss": int(n in U_MISS), "zero": int(h == ZERO_HOST)}
        if L_ARCH not in L or L_NUM not in L:
            bad.append((n, "archived-only or numerator-source label missing"))
        if {k: len(v) for k, v in m.items()} != want or len(L) != 2 + sum(want.values()):
            bad.append((n, "label set", {k: len(v) for k, v in m.items()}))
            continue
        gv = g.get("g5_vs_prior_public", {})
        prior = g.get("prior_public", {})
        a = m["upg"][0].groups()
        if a != (prior.get("package"), f2(prior.get("public_max_U_over_M", 0)), f2(g["max_U_over_M"]), str(gv.get("within_3_u_old")),
                 str(gv.get("compared_components")), f2(gv.get("max_abs_d_over_u_old", 0))) or gv.get("within_3_u_old") != gv.get("compared_components"):
            bad.append((n, "precision-upgrade label numbers"))
        if m["unc"][0].groups() != (f2(g["max_U_over_M"]), f2(g.get("review", {}).get("max_rel_diff_vs_producer", 1))):
            bad.append((n, "uncertainty label numbers"))
        if m["ref"] and m["ref"][0].groups() != (f2(g["max_U_over_M_preregistered_settings"]), f2(g["max_U_over_M"])):
            bad.append((n, "refinement label numbers"))
        if m["rer"] and m["rer"][0].groups() != (f2(g["max_U_over_M_preregistered_settings"]), f2(g["max_U_over_M"])):
            bad.append((n, "re-run label numbers"))
        if m["ovl"] and m["ovl"][0].groups() != (f2(ov.get(n, {}).get("max_abs_d_over_M", 1)), str(ov.get(n, {}).get("bit_identical"))):
            bad.append((n, "overlap label numbers"))
        if m["miss"] and m["miss"][0].groups() != ("%.3g" % g["max_U_over_M"],):
            bad.append((n, "target-miss label numbers"))
        if m["zero"]:
            c = g["charts"][EV + "|mu2=1|exp"]["longitudinal"]["value"]["-3"]
            v = abs(cx(c))
            if m["zero"][0].groups() != (f2(v), f2(v / g["M"])) or v / g["M"] > 1e-15:
                bad.append((n, "structural-zero label numbers"))
        if not g.get("review_labels_verbatim") or not g["review_labels_verbatim"][0].startswith("Numerator exports (public commit 6912e854)"):
            bad.append((n, "review labels verbatim"))
    res(out, "labels", bad, len(ctx.graphs()), {"rule": "disclosure labels by rule (sha256 pinned); label numbers equal the graph's own fields",
        "rules": ctx.res.get("summary", {}).get("labels_by_rule")})


def check_d0487_overlap(ctx, out):
    bad = []
    s = ctx.res.get("summary", {}).get("d0487_overlap", {})
    A = s.get("anchor_values", {})
    if sha(canon(A)) != ANCHOR_SHA or s.get("graphs") != ["D0487", "D0377", "D0869"] or s.get("manifest_sha256") != X9_MANIFEST_SHA:
        bad.append("anchor values or pins differ from the pinned digest")
    byname = {g["graph"]: g for g in ctx.graphs()}
    n, wd = 0, 0.0
    for name in ("D0487", "D0377", "D0869"):
        g = byname.get(name)
        if g is None or g.get("host") != "D0487" or name not in A:
            bad.append((name, "missing"))
            continue
        w, same = 0.0, 0
        for c in CH:
            for p in PARTS:
                for k in ORD:
                    x, y = A[name][EV + "|" + c][p][str(k)], g["charts"][EV + "|" + c][p]["value"][str(k)]
                    n += 1
                    same += x == y
                    w = max(w, abs(cx(x) - cx(y)) / g["M"])
        wd = max(wd, w)
        rec = s.get("comparison", {}).get(name, {})
        if w > s.get("bound_over_M", 0) or s.get("bound_over_M") != TOL_REL or (rec.get("entries"), rec.get("bit_identical"), rec.get("max_abs_d_over_M")) != (60, same, w):
            bad.append((name, "anchor comparison", w, same))
    x9 = ctx.x9
    present = x9 is not None
    if present:
        r = x9["results"]
        an = r.get("summary", {}).get("anchor_D0487_host", {})
        if not x9["manifest_ok"] or not x9["results_ok"]:
            bad.append("gg-wp5-x9e7ebc6e72-3hosts does not match its pinned MANIFEST")
        if r.get("inputs", {}).get("producer_record", {}).get("file_sha256") != s.get("anchor_record_file_sha256"):
            bad.append("anchor record is not the x9e7 package's producer record")
        if an.get("graphs") != ["D0487", "D0377", "D0869"] or "not released" not in an.get("role", ""):
            bad.append("x9e7 package does not list the D0487 host as its regression anchor")
        if {g.get("key") for g in r.get("graphs", [])} & set(KEYS) or {g.get("stable_id") for g in r.get("graphs", [])} & {g["stable_id"] for g in ctx.graphs()}:
            bad.append("a graph of this package is released in the x9e7 package")
    res(out, "d0487_overlap", bad, n, {"entries": n, "worst_abs_d_over_M": wd, "bound_over_M": TOL_REL, "x9e7_package_present": present,
        "rule": "D0487 host vs the pinned x9e7-lane anchor values <= 1e-13 M; the x9e7 package releases none of these graphs"})


def check_catani_context(ctx, out):
    bad = []
    c = ctx.res.get("summary", {}).get("catani_context", {})
    e = c.get("eps-2", {})
    try:
        for sc in ("mu2=1GeV2", "mu=mt"):
            for comp, before_min, after_max in (("Re", 0.85, 0.0078), ("Im", 1.75, 0.0190)):
                r = e[sc][comp]
                if r["|res|/gate_before"] < before_min:
                    bad.append((sc, comp, "before"))
                if r["|res|/gate_after_independent"] > after_max or r["|res|/gate_after_with_producer_values"] > after_max:
                    bad.append((sc, comp, "after"))
                if r["|res|/gate_D0159_only_independent"] < 0.29 or r["|res|/gate_D0159_only_independent"] < 10 * r["|res|/gate_after_independent"]:
                    bad.append((sc, comp, "D0159 alone must leave a residual >> the 8-host one"))
                if r["u_abs_441_after/gate"] < 1e3 or r["u_abs_441_after_routeC_D0470/gate"] <= 1:
                    bad.append((sc, comp, "propagated u must exceed the gate (not certified)"))
            if e[sc]["max_|res|/gate_eps-4_eps-3_after_independent"] > 1e-4:
                bad.append((sc, "eps^-4, eps^-3 after"))
            if c["u_abs_441_D0470_over_gate"][sc] < 0.99 * c["u_abs_441_eps-2_after_over_gate"][sc]:
                bad.append((sc, "D0470 must dominate u_abs_441"))
            bp = c["blind_D0937_plus_D0939_eps-1_GeV-2"][sc]
            if max(abs(a - b) for a, b in zip(bp["independent"], bp["producer"])) > c["gate_GeV-2"]:
                bad.append((sc, "blind prediction producer vs review"))
    except (KeyError, TypeError) as x:
        bad.append("missing field %r" % (x,))
    if c.get("certified_by_propagated_uncertainty") is not False or c.get("all_8_hosts_needed") is not True:
        bad.append("overclaim: certified flag or all-8-hosts flag")
    if c.get("open_graphs_never_imputed") != ["D0937", "D0939"] or (c.get("graphs_in_sum"), c.get("graphs_in_cell")) != (441, 443):
        bad.append("441/443 with D0937, D0939 open")
    if not str(c.get("review_check2", "")).startswith("PARTIAL-CONFIRM") or "D0937 = D0939" not in str(c.get("review_check2", "")):
        bad.append("review Check 2 must be stated as PARTIAL-CONFIRM, awaiting D0937 = D0939")
    if "D0470" not in str(c.get("dominant_uncertainty", "")):
        bad.append("dominant uncertainty")
    res(out, "catani_context", bad, 2, {"eps-2_after_over_gate": {sc: [e.get(sc, {}).get(k, {}).get("|res|/gate_after_independent") for k in ("Re", "Im")]
                                                                 for sc in ("mu2=1GeV2", "mu=mt")},
                                        "u_abs_441_eps-2_after_over_gate": c.get("u_abs_441_eps-2_after_over_gate")})


def check_review_summary(ctx, out):
    bad = []
    s = ctx.res.get("summary", {})
    if (s.get("verdict_review"), s.get("verdict_review_check2"), s.get("reviewer_model")) != ("PARTIAL-CONFIRM", "PARTIAL-CONFIRM", "Claude Opus 5.5") or \
            not str(s.get("verdict_review_check1", "")).startswith("CONFIRM (24/24"):
        bad.append("verdict or reviewer model")
    m = s.get("review_masters", {})
    if (m.get("masters"), m.get("pass")) != (59, 59) or m.get("max_rel_diff_vs_route1", 1) > MASTER_BOUND or m.get("bound") != MASTER_BOUND:
        bad.append("masters 59/59 <= 2.0e-10")
    sr = s.get("second_one_loop_route", {})
    if (sr.get("ninjars"), sr.get("oneloopmaster"), sr.get("TIRust")) != (False, False, False) or "(1+eps)" not in sr.get("reason", "") or \
            sr.get("masters") != "59/59 <= 2.0e-10 vs route 1" or sr.get("assembled_entries") != "1440/1440 <= 1.0e-10 of graph scale" or sr.get("owner_board") != "#256":
        bad.append("second one-loop route note")
    nc = s.get("review_negative_controls", {})
    if len(nc) < 4 or not all(nc.values()):
        bad.append("review negative controls")
    if s.get("review_G5prime_entries_pass") != "1434/1440" or sum(g.get("review", {}).get("G5prime_loud_flags_n", 0) for g in ctx.graphs()) != 6 or \
            any(g.get("review", {}).get("G5prime_loud_flags_n", 0) and g.get("host") != ZERO_HOST for g in ctx.graphs()):
        bad.append("review G5' flags must be exactly the 6 structural-zero components of the D0156 family")
    res(out, "review_summary", bad, 5, {"masters": "%s/%s, max %s" % (m.get("pass"), m.get("masters"), m.get("max_rel_diff_vs_route1")),
                                        "reviewer_model": s.get("reviewer_model")})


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
    for n, s, c, h, b, pk in EXPECTED:
        if s not in t or n not in t:
            bad.append(("README missing", n))
    for st in README_STATEMENTS:
        if st not in t:
            bad.append(("README missing statement", st))
    res(out, "readme", bad, len(EXPECTED) + len(README_STATEMENTS), {})


CHECKS = [check_manifest, check_pins, check_inventory, check_central_values, check_structure, check_sum_and_zeros, check_chart_transport,
          check_partner_relation, check_prior_public, check_review_agreement, check_precision, check_labels, check_d0487_overlap,
          check_catani_context, check_review_summary, check_privacy, check_readme]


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


def _retransport(g, base, target, lam):
    for p in PARTS:
        t = transport(ser(g["charts"][EV + "|" + base][p]), lam)
        g["charts"][EV + "|" + target][p]["value"] = {str(k): [t[k].real, t[k].imag] for k in ORD}


def ctl_corrupted_entry(ctx):
    v = _g(ctx, "D0159")["charts"][EV + "|mu2=1|raw"]["graph"]["value"]["-2"]
    v[0] *= 1 + 1e-6


def ctl_wrong_mu_transport(ctx):
    # mu=mt charts built with (m_t)^(2 eps) instead of (m_t^2)^(2 eps): internally consistent (graph = metric + longitudinal) but wrong convention
    g = _g(ctx, "D0490")
    _retransport(g, "mu2=1|raw", "mu=mt|raw", math.log(MT ** 2))
    _retransport(g, "mu2=1|raw", "mu=mt|exp", math.log(MT ** 2) + 2 * EG)


def ctl_wrong_exp_transport(ctx):
    # exp chart built with exp(gamma_E eps) instead of exp(2 gamma_E eps)
    g = _g(ctx, "D0464")
    _retransport(g, "mu2=1|raw", "mu2=1|exp", EG)


def ctl_tamper_manifest(ctx):
    ctx.files["results.json"] = ctx.files["results.json"] + b"\n"


def ctl_duplicate_graph(ctx):
    ctx.res["graphs"].append(copy.deepcopy(_g(ctx, "D0499")))


def ctl_withheld_row(ctx):
    _g(ctx, "D0880")["decision"] = "withhold"


def ctl_relabel_new(ctx):
    g = _g(ctx, "D0156")
    g["package_role"], g["already_public"], g["new_graph"] = "new_graph", False, True


def ctl_drop_numerator_label(ctx):
    _g(ctx, "D0545")["labels"].remove(L_NUM)


def ctl_drop_refinement_label(ctx):
    L = _g(ctx, "D0380")["labels"]
    L.remove(next(x for x in L if REF_RE.match(x)))


def ctl_drop_miss_label(ctx):
    L = _g(ctx, "D0263")["labels"]
    L.remove(next(x for x in L if MISS_RE.match(x)))


def ctl_drop_zero_label(ctx):
    L = _g(ctx, "D0547")["labels"]
    L.remove(next(x for x in L if ZERO_RE.match(x)))


def ctl_inflated_u(ctx):
    g = _g(ctx, "D0499")
    e = g["charts"][EV + "|mu2=1|raw"]["graph"]
    e["u_abs"]["0"] = 2e-8 * g["M"]
    e["U_abs"] = max(e["u_abs"].values())
    e["U_over_M"] = e["U_abs"] / g["M"]
    g["max_U_over_M"] = g["review"]["max_U_over_M"] = e["U_over_M"]
    ctx.res["summary"]["max_U_prod_over_M"] = max(x["max_U_over_M"] for x in ctx.graphs())


def ctl_review_disagreement(ctx):
    g = _g(ctx, "D0157")
    for c in CH:
        e = g["charts"][EV + "|" + c]["graph"]["review_value"]["0"]
        e[0] += 2e-10 * g["M"]


def ctl_shift_gt_3u_old(ctx):
    # an upgraded value moved by 4 prior-public u_old (graph and metric eps^0, every chart kept transport-consistent)
    g = _g(ctx, "D0494")
    pub = ctx.public.get(g["prior_public"]["package"])
    uo = pub["entries"][g["key"]]["charts"][EV + "|mu2=1|raw"]["metric"]["u_abs"]["0"]
    for c in CH:
        for p in ("graph", "metric"):
            g["charts"][EV + "|" + c][p]["value"]["0"][0] += 4 * uo


def ctl_prior_public_tampered(ctx):
    g = _g(ctx, "D0464")
    pub = ctx.public.get(g["prior_public"]["package"])
    pub["manifest_ok"] = False


def ctl_anchor_tampered(ctx):
    a = ctx.res["summary"]["d0487_overlap"]["anchor_values"]["D0377"][EV + "|mu2=1|raw"]["graph"]["-1"]
    a[1] *= 1 + 1e-9


def ctl_catani_overclaim(ctx):
    ctx.res["summary"]["catani_context"]["certified_by_propagated_uncertainty"] = True


def ctl_catani_d0159_alone(ctx):
    ctx.res["summary"]["catani_context"]["eps-2"]["mu=mt"]["Im"]["|res|/gate_D0159_only_independent"] = 0.0189


def ctl_second_route_claim(ctx):
    ctx.res["summary"]["second_one_loop_route"]["TIRust"] = True


def ctl_private_word(ctx):
    ctx.extra["README.md+extra"] = ("see run " + CANARY + " for details").encode()


def ctl_private_root(ctx):
    ctx.extra["README.md+extra"] = ("files under /" + CANARY + "/x").encode()


def ctl_at_sign(ctx):
    ctx.extra["README.md+extra"] = ("contact x" + chr(64) + "example.org").encode()


def ctl_job_number(ctx):
    ctx.extra["README.md+extra"] = ("array task %d finished" % (4821 * 10000 + 3377)).encode()


def ctl_two_letter_label(ctx):
    ctx.extra["README.md+extra"] = ("reviewed by worker " + "q" * 2 + " today").encode()


CONTROLS = [  # (name, mutation, checks that must fail and only these, needs the prior public packages)
    ("corrupted entry (D0159 mu2=1|raw graph eps^-2 Re x (1+1e-6))", ctl_corrupted_entry, {"central_values", "chart_transport", "prior_public", "review_agreement", "sum_and_zeros"}, False),
    ("wrong mu=mt convention transform (D0490, (m_t)^(2 eps))", ctl_wrong_mu_transport, {"central_values", "chart_transport", "partner_relation", "prior_public", "review_agreement"}, False),
    ("wrong exp convention transform (D0464 mu2=1|exp, exp(gamma_E eps))", ctl_wrong_exp_transport, {"central_values", "chart_transport", "partner_relation", "prior_public", "review_agreement"}, False),
    ("tampered manifest (results.json bytes changed)", ctl_tamper_manifest, {"manifest"}, False),
    ("duplicate graph (D0499 twice)", ctl_duplicate_graph, {"inventory", "partner_relation", "review_agreement", "structure"}, False),
    ("withheld row (D0880 decision withhold)", ctl_withheld_row, {"inventory"}, False),
    ("D0156 relabelled as a new graph", ctl_relabel_new, {"inventory"}, False),
    ("numerator-source label dropped (D0545)", ctl_drop_numerator_label, {"labels"}, False),
    ("refinement label dropped (D0380)", ctl_drop_refinement_label, {"labels"}, False),
    ("U/M target-miss label dropped (D0263)", ctl_drop_miss_label, {"labels"}, False),
    ("structural-zero label dropped (D0547)", ctl_drop_zero_label, {"labels"}, False),
    ("inflated U (D0499 U/M 2e-8 > 1e-8)", ctl_inflated_u, {"central_values", "labels", "precision"}, False),
    ("review disagreement 2e-10 M (D0157 graph eps^0)", ctl_review_disagreement, {"central_values", "review_agreement"}, False),
    ("upgraded value shifted by 4 u_old (D0494 eps^0)", ctl_shift_gt_3u_old, {"central_values", "partner_relation", "prior_public", "review_agreement", "structure"}, True),
    ("prior public package fails its MANIFEST pin", ctl_prior_public_tampered, {"prior_public"}, True),
    ("x9e7 anchor value tampered (D0377)", ctl_anchor_tampered, {"d0487_overlap"}, False),
    ("Catani overclaim (certified by propagated u)", ctl_catani_overclaim, {"catani_context"}, False),
    ("Catani: D0159 alone claimed sufficient", ctl_catani_d0159_alone, {"catani_context"}, False),
    ("second-route overclaim (TIRust reaches (1+eps) powers)", ctl_second_route_claim, {"review_summary"}, False),
    ("private word (canary)", ctl_private_word, {"privacy"}, False),
    ("private path root (canary)", ctl_private_root, {"privacy"}, False),
    ("at-sign", ctl_at_sign, {"privacy"}, False),
    ("job-identifier-like number", ctl_job_number, {"privacy"}, False),
    ("doubled-letter label", ctl_two_letter_label, {"privacy"}, False),
]


def run_controls(base):
    out = []
    for name, f, must, needs_public in CONTROLS:
        ctx = copy.deepcopy(base)
        if needs_public and any(v is None for v in ctx.public.values()):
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
        print("checks: %d/%d pass; negative controls: %d/%d fail as required (%d applicable)" % (
            sum(v["pass"] for v in checks.values()), len(checks), sum(c["ok"] for c in controls), len(controls),
            sum(c["applicable"] for c in controls)))
        print("VERDICT:", report["verdict"])
    sys.exit(0 if report["verdict"] == "PASS" else 1)


if __name__ == "__main__":
    main()
