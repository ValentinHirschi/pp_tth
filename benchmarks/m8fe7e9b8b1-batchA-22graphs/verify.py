#!/usr/bin/env python3
"""Offline verifier for benchmarks/m8fe7e9b8b1-batchA-22graphs (Python 3 standard library only).

usage:
  python3 -B verify.py                 verify the package (exit 0 on success, 1 on any failure)
  python3 -B verify.py --inject MODE   apply one negative control in memory; the run must FAIL (exit 1)
  python3 -B verify.py --inject all    run every negative control; exit 0 only if every one is detected
  python3 -B verify.py --list-injects  list the negative-control modes
  python3 -B verify.py --write-summary write verification_summary.json (release steward only)

Nothing is written except by --write-summary. The package directory may be read-only. When the package
sits inside the repository's benchmarks/ directory, the zero-overlap check also scans every sibling file
(gzip members included); a standalone copy checks the pinned keys and the recorded census instead.
"""
import gzip
import hashlib
import json
import os
import re
import sys
from decimal import Decimal as D, localcontext, getcontext
from pathlib import Path

HERE = Path(os.path.dirname(os.path.abspath(__file__)))
PACKAGE = "benchmarks/m8fe7e9b8b1-batchA-22graphs"
PREFIX = "m8fe7e9b8b1-batchA-22graphs"
SISTER = "m8fe7e9b8b1-batchA-final9-famid"
SCHEMAS = {
    "results.json": PREFIX + "/results/v1",
    "identity.json": PREFIX + "/identity/v1",
    "catalogue_entries.json": PREFIX + "/catalogue-entries/v1",
    "manifest.json": PREFIX + "/manifest/v1",
    "verification_summary.json": PREFIX + "/verification-summary/v1",
}
FILES = ["README.md", "results.json", "identity.json", "catalogue_entries.json", "manifest.json",
         "verify.py", "verification_summary.json"]
PINNED_BY_MANIFEST_JSON = ["README.md", "results.json", "identity.json", "catalogue_entries.json", "verify.py"]
TEXT_FILES = ["README.md", "results.json", "identity.json", "catalogue_entries.json", "manifest.json"]
CHARTS = ["raw|mu=mt", "exp|mu=mt", "raw|mu2=1", "exp|mu2=1"]
# public chart name -> chart label in the producer results file (for the producer-side value digests)
PRODUCER_CHART = {"raw|mu=mt": "raw|mu=mt", "exp|mu=mt": "hv|mu=mt", "raw|mu2=1": "raw|mu=1", "exp|mu2=1": "hv|mu=1"}
SCIENCE = [-4, -3, -2, -1, 0]
VANISHING = [-8, -7, -6, -5]
CELLS = {"gg-two_loop_born-0": 17, "qqbar-two_loop_born-0": 5}
N_GRAPHS = 22
FAMILY = "M8fe7e9b8b1"
PRODUCER = "Claude Opus 5.5"
INITIAL_REVIEWER = "GPT 6.3 Astra"
ADJUDICATOR = "Gemini 4 Neon"
VERDICT = "PASS-WITH-FINDINGS"
INITIAL_VERDICT = "FAIL"
MT_NUM, MT_DEN = 3048725841497293, 17592186044416           # binary64(173.3) GeV, exact
GAMMA_E_50 = "0.57721566490153286060651209008240243104215933593992"
OVERLAP_DIGITS = 25
STANDING_LABELS = [
    "Individual gauge-dependent two-loop n_l^0 graph in Feynman gauge (D_s = D = 4 - 2 eps, 't Hooft-Veltman). No amplitude, cell sum, or family completion claim (covers 22 of 31 FamId <=4-line graphs; 9 FamId and 35 crossed-chart Batch A graphs remain open).",
    "Archived 500 GeV phase-space point only with m_t = binary64(173.3) GeV. Bare, unaveraged signed complex twice Born interference (2 sum_{spins,colours} B^* M_G) in inverse square GeV with unit couplings (g_s = y_t = 1).",
    "Four chart conventions: producer keys raw|mu=mt, hv|mu=mt (exponential e^{eps gamma_E}-per-loop measure at mu=m_t), raw|mu=1 (mu^2 = 1 GeV^2), and hv|mu=1 (exponential measure at mu^2 = 1 GeV^2). Science orders are eps^-4 through eps^0; eps^-8..-5 test vanishing high poles; eps^1 is supplementary.",
    "Empirical absolute allowances include 10x the master aliasing estimate and exclude upstream binary64 kinematic rounding. Printed digits beyond stated u_abs carry no precision claim. Numerical zeros mean consistency with zero within allowance; only D1821 and D1830 vanish algebraically.",
    "End-to-end public calibration verified on both channels: gg (D5541, D2783 vs gg-nl0-two-loop-self-energy-42) and 45-digit qqbar (D387, D390 vs m0d83a1568c-batchA-25graphs, mapped to M8fe7 lines {2,7,6}, agreeing to 45.37d and 45.63d vs scale, < 4.25e-46, and <= 0.102 of combined u_abs). Prior GPT 6.3 Astra independent review D2783 finding explicitly disclosed: D2783 finite real part reaches 14.966876d (raw|mu=mt, pull 0.550) and 14.999081d (exp|mu=mt, pull 0.492; max gluon pull 0.5786 <= 1.0), passing the programme's calibrated binary64 standard (>= 13.5d entrywise, >= 14.0d vs scale, pull <= 1.0); D2783's own published binary64 uncertainty floor sits at 14.69-14.71d.",
    "Numerator exporter cross-checks share one implementation (no independent second numerator code). Modular IBP reduction of A_le4_M8fe7 (30,276 entries) and all 9 tables / 22 graphs (49,888 table terms + 7,656 graph coefficients) is independently verified using an unpruned C++ GF(p) solver that does not reuse the producer's compiled modular IBP engine.",
    "Producer Stage 1 master circle shares 16 interleaved route-A points across routes; independent 704-bit C/MPFR Taylor ODE verification of all 44 closed-cone masters (13 targeted representative masters including cut-sensitive and high-cancellation sectors, max ratio 0.0269 of 10x allowance) and GPT 6.3 Astra's 87-master pass record confirm zero shortfalls.",
    "At 150 decimal digits, 32 components across 7 graphs (D2741, D3053, D3643, D3661, D5046, D5119, D665) differ from the 100-digit prints by more than 0.5 ULP due to cancellation in numerical zeros; exact 100-digit replay reproduces all 1,760 printed strings verbatim, and all 32 components lie at <= 7.344e-40 of u_abs."
]
LABEL_RULE = "Every graph inherits all 8 standing labels plus its per-graph additional_labels. All 22 graphs are cleared for release-with-label using verbatim producer values from the pinned producer results file results_m8fe7_batchA_famid31.json."
SCOPE_NOTE = "Concurrent-release scope note: standing label 1 was written before the remaining 9 FamId graphs with at most 4-line masters (D0784, D0806, D1255, D1281, D2915, D2918, D291, D304, D344) were published separately in benchmarks/m8fe7e9b8b1-batchA-final9-famid (commit 125eaaed). This package covers the other 22 of the 31 FamId graphs with at most 4-line masters; together the two packages make 31 of 31 of these graphs of M8fe7e9b8b1 public. The 35 crossed-chart batch A graphs (FamHeavy 19, FamBeam 11, FamBeamHeavy 5) remain open, and 109 of the 140 n_l^0 graphs of M8fe7e9b8b1 remain open in total."
ADDITIONAL_LABELS = {
    "D1821": [
        "Algebraic zero in exact Q(eps) reduction at archived500 (verified 0/87 masters across all 4 fresh prime slices)."
    ],
    "D1830": [
        "Algebraic zero in exact Q(eps) reduction at archived500 (verified 0/87 masters across all 4 fresh prime slices).",
        "Original Stage 1 exporter C2 was 1.660e-13 (> 1e-13); independent fresh exporter rerun reproduces identical exact numerator requests with C1 = 0 and C2 = 1.0763e-14 <= 1e-13."
    ],
    "D2802": [],
    "D5635": [],
    "D5640": [],
    "D726": [
        "Stable id appears in non-value census/routing listings of qqbar-heavy-bubble-chains (0 published value overlap across benchmarks/)."
    ],
    "D0722": [],
    "D0734": [],
    "D185": [
        "Stable id appears in non-value census/routing listings of qqbar-heavy-bubble-chains (0 published value overlap across benchmarks/)."
    ],
    "D197": [
        "Stable id appears in non-value census/routing listings of qqbar-heavy-bubble-chains (0 published value overlap across benchmarks/)."
    ],
    "D1775": [],
    "D1786": [],
    "D3661": [
        "Contains 4 numerical-zero component(s) exceeding 0.5 ULP between 100-digit print and 150-digit recomputation; all <= 7.344e-40 of stated u_abs and exact under 100-digit replay."
    ],
    "D370": [
        "Stable id appears in non-value census/routing listings of qqbar-heavy-bubble-chains (0 published value overlap across benchmarks/)."
    ],
    "D3053": [
        "Contains 4 numerical-zero component(s) exceeding 0.5 ULP between 100-digit print and 150-digit recomputation; all <= 7.344e-40 of stated u_abs and exact under 100-digit replay."
    ],
    "D3643": [
        "Contains 8 numerical-zero component(s) exceeding 0.5 ULP between 100-digit print and 150-digit recomputation; all <= 7.344e-40 of stated u_abs and exact under 100-digit replay."
    ],
    "D2897": [],
    "D2900": [],
    "D2741": [
        "Contains 4 numerical-zero component(s) exceeding 0.5 ULP between 100-digit print and 150-digit recomputation; all <= 7.344e-40 of stated u_abs and exact under 100-digit replay."
    ],
    "D5046": [
        "Contains 4 numerical-zero component(s) exceeding 0.5 ULP between 100-digit print and 150-digit recomputation; all <= 7.344e-40 of stated u_abs and exact under 100-digit replay."
    ],
    "D5119": [
        "Contains 4 numerical-zero component(s) exceeding 0.5 ULP between 100-digit print and 150-digit recomputation; all <= 7.344e-40 of stated u_abs and exact under 100-digit replay."
    ],
    "D665": [
        "Contains 4 numerical-zero component(s) exceeding 0.5 ULP between 100-digit print and 150-digit recomputation; all <= 7.344e-40 of stated u_abs and exact under 100-digit replay.",
        "Stable id appears in non-value census/routing listings of qqbar-heavy-bubble-chains (0 published value overlap across benchmarks/)."
    ]
}
STABLE_IDS = {
    "D1821": ("afdc671d077932f9c0822b7cfc760e12", "gg-two_loop_born-0"),
    "D1830": ("a6096d4770a41f93d5ebf2da51ab7434", "gg-two_loop_born-0"),
    "D2802": ("5b406c7d5fbff2b5f2efc40f9371811c", "gg-two_loop_born-0"),
    "D5635": ("ceda5475c88a4d631a0f0ad399ea7ffc", "gg-two_loop_born-0"),
    "D5640": ("08c1afb56ee50a6de6363e194f9e8c4a", "gg-two_loop_born-0"),
    "D726": ("55dac56fcc855f0f8a939b534a6c65d2", "qqbar-two_loop_born-0"),
    "D0722": ("881265a91cad18b5cdd979e7d5f11a08", "gg-two_loop_born-0"),
    "D0734": ("7f170aac7bc29e557ba5d7f02e9c9c74", "gg-two_loop_born-0"),
    "D185": ("d4a8b8d41bdc8cb37884903945aa38ce", "qqbar-two_loop_born-0"),
    "D197": ("43eb040d46806fb33597d610ec58ee3a", "qqbar-two_loop_born-0"),
    "D1775": ("69d6a5e46f42aa61b751ae9b3f9325d2", "gg-two_loop_born-0"),
    "D1786": ("7af5d401f19658bb040eb271b6ff71f4", "gg-two_loop_born-0"),
    "D3661": ("821399414838a721bdea02fb29dc17f8", "gg-two_loop_born-0"),
    "D370": ("1a770237fde102ae970480b97a951131", "qqbar-two_loop_born-0"),
    "D3053": ("00be68924160314e9968afc211d38d43", "gg-two_loop_born-0"),
    "D3643": ("80c7e1a152ff2b59340efe8b42f5e100", "gg-two_loop_born-0"),
    "D2897": ("92fe18e5d2db46126bd8f180520ff43f", "gg-two_loop_born-0"),
    "D2900": ("cd061fdad08ffb022634c986ada6de7f", "gg-two_loop_born-0"),
    "D2741": ("e254016a304c10f1e15d29e21b751240", "gg-two_loop_born-0"),
    "D5046": ("36fcfad3610e7f8fc90f9dc9afc97afc", "gg-two_loop_born-0"),
    "D5119": ("2c3f1ea7013ca00754dd8fbbf51c9d34", "gg-two_loop_born-0"),
    "D665": ("a804e0a8862e808365261a149230a586", "qqbar-two_loop_born-0"),
}
TOPS = {"D1821": [4, 197], "D1830": [4, 197], "D2802": [4, 212], "D5635": [4, 212], "D5640": [4, 212], "D726": [4, 212], "D0722": [4, 197], "D0734": [4, 197], "D185": [4, 197], "D197": [4, 197], "D1775": [4, 198], "D1786": [4, 198], "D3661": [5, 213], "D370": [5, 213], "D3053": [5, 214], "D3643": [5, 229], "D2897": [5, 230], "D2900": [5, 230], "D2741": [5, 244], "D5046": [5, 244], "D5119": [5, 244], "D665": [5, 244]}
EXACT_ZERO = ["D1821", "D1830"]
C2 = {
    "D1821": 7.757482565541084e-15,
    "D1830": 1.6601884993388823e-13,
    "D2802": 4.9237936714750764e-15,
    "D5635": 2.786341419835351e-15,
    "D5640": 1.944818975936749e-15,
    "D726": 5.310038065819065e-16,
    "D0722": 9.008844713190067e-14,
    "D0734": 8.255258151427355e-14,
    "D185": 1.3424936766994235e-15,
    "D197": 5.85992575854708e-16,
    "D1775": 1.1988395870736501e-15,
    "D1786": 2.0748226025949674e-15,
    "D3661": 6.474653798274429e-15,
    "D370": 9.83009222002973e-16,
    "D3053": 2.4297301921663616e-15,
    "D3643": 1.1086387978946505e-14,
    "D2897": 2.470750126175501e-15,
    "D2900": 2.086483456318683e-15,
    "D2741": 5.669103658379253e-16,
    "D5046": 2.2898932022478095e-15,
    "D5119": 2.087485610680783e-15,
    "D665": 3.3988524745963596e-16
}
C2_D1830_RERUN = 1.0763327046466774e-14
HALF_ULP = {"D3661": 4, "D3053": 4, "D3643": 8, "D2741": 4, "D5046": 4, "D5119": 4, "D665": 4}
HALF_ULP_BOUND = D("7.344e-40")
CENSUS_ONLY = ["D726", "D185", "D197", "D370", "D665"]
D2783 = {"raw|mu=mt": [14.966876056377057, 0.5502356948987058], "exp|mu=mt": [14.999080889126882, 0.49192425590949673]}
D2783_MAX_PULL = 0.5785538632949742
QQ_CAL = {"D387": [45.372454156268425, "4.241758e-46", 0.10152577123999028], "D390": [45.62919014431139, "2.348604e-46", 0.10169728852412416]}
FINDING_KEYS = [
    "a_prior_review_D2783_scale_threshold_adjudicated",
    "b_qqbar_45_digit_public_calibration_D387_D390",
    "c_exact_algebraic_zeros_and_D1830_exporter_C2",
    "d_numerical_zero_components_beyond_half_ulp_at_150_digits",
    "e_census_listing_mentions_without_values",
    "f_scope_and_concurrent_release",
    "g_independent_verification_masters_reduction_transport_controls"
]
COUNTS = {"before": {"total_complete": 2396, "total_graphs": 4482, "gg-two_loop_born-0": [1508, 3313], "qqbar-two_loop_born-0": [358, 639]}, "after": {"total_complete": 2418, "total_graphs": 4482, "gg-two_loop_born-0": [1525, 3313], "qqbar-two_loop_born-0": [363, 639]}}
PENDING = ["m0d83a1568c-batchB-5line-9graphs", "m0d83a1568c-batchA-crossed19", "m0d83a1568c-batchB2-5line-10graphs", "m8fe7e9b8b1-batchA-final9-famid"]
SISTER_KEYS = [
    [
        "04491bdcfb1acca871455ed0fa73220d",
        "gg-two_loop_born-0"
    ],
    [
        "372776e6b6c34852b244134b376cfda5",
        "qqbar-two_loop_born-0"
    ],
    [
        "43b4574d9b9537f8aedc5ae469a01f77",
        "gg-two_loop_born-0"
    ],
    [
        "602cac75f1603c7e3462496a5a0384cb",
        "gg-two_loop_born-0"
    ],
    [
        "73002dc6d69710b103c1c15b13597d60",
        "qqbar-two_loop_born-0"
    ],
    [
        "9b07fe8b7d14bf6a0a675bb86e13504b",
        "gg-two_loop_born-0"
    ],
    [
        "b027c4082dc5d441acf007f3e38433a4",
        "qqbar-two_loop_born-0"
    ],
    [
        "f7495afe6737a1103a17a142b39b0cc5",
        "gg-two_loop_born-0"
    ],
    [
        "f8a3e59416fb47dcc0170c298e22b31b",
        "gg-two_loop_born-0"
    ]
]
PRODUCER_DIGESTS = {
    "afdc671d077932f9c0822b7cfc760e12|gg-two_loop_born-0": "a043ed88b58b99fda82ef7a7dd0949a9eaf2465b1a560a93083ab4bb365b5952",
    "a6096d4770a41f93d5ebf2da51ab7434|gg-two_loop_born-0": "a043ed88b58b99fda82ef7a7dd0949a9eaf2465b1a560a93083ab4bb365b5952",
    "5b406c7d5fbff2b5f2efc40f9371811c|gg-two_loop_born-0": "bc030067b5fbf19150b6d77893541451a3ea28d303b20cc54f775b7da5230e2e",
    "ceda5475c88a4d631a0f0ad399ea7ffc|gg-two_loop_born-0": "346b740d2c0d2d75e415482b6d6a2b388aa9c725c2d27b04fc841d34e54d5624",
    "08c1afb56ee50a6de6363e194f9e8c4a|gg-two_loop_born-0": "814d4105fb5f250d43b8a5e27640028ef53ccc356de0e3b9b99b52ec589928f8",
    "55dac56fcc855f0f8a939b534a6c65d2|qqbar-two_loop_born-0": "c1ccf4a23da00270c5b3cd6df4ad41dcc3b8c12515e86f0a2f30c2449c356b40",
    "881265a91cad18b5cdd979e7d5f11a08|gg-two_loop_born-0": "d3c47f1ef36ae4fe6cc8ac165378ecfc6744e05afc8a16c4856d3df1e3d46e57",
    "7f170aac7bc29e557ba5d7f02e9c9c74|gg-two_loop_born-0": "f58a49a18b61e5d64ddb4e08a261df6e27ad058cfc603ce96b812bd8ae6c8068",
    "d4a8b8d41bdc8cb37884903945aa38ce|qqbar-two_loop_born-0": "6f4560e540a22cb52364a1c959c4dad64d644bbd3529f590cc1b7dcaac5957cd",
    "43eb040d46806fb33597d610ec58ee3a|qqbar-two_loop_born-0": "5fbbf451891af44fffb26ceb4d9b45a0cb99e8b36a0c40b5832b00a1b1e42334",
    "69d6a5e46f42aa61b751ae9b3f9325d2|gg-two_loop_born-0": "6dcfdc63222a9746a001b13935739e4a6003444557ef4f54ae8fef32a4293639",
    "7af5d401f19658bb040eb271b6ff71f4|gg-two_loop_born-0": "e3fb449ff707357187ae47feadf52209decda20ed998d0b89322c30f495fd841",
    "821399414838a721bdea02fb29dc17f8|gg-two_loop_born-0": "4826eb8277b42f6ef2cfdfc200953cd637535e8e3e389c907a9dd4254df3a74b",
    "1a770237fde102ae970480b97a951131|qqbar-two_loop_born-0": "a2961aba58d47b5c1ceec7e5a6a0af873f5c7516039c6bbb5572afbb25089843",
    "00be68924160314e9968afc211d38d43|gg-two_loop_born-0": "f41237a012824a6161eb1be789cd8915301252f54c9797d623f873a5620e2bdc",
    "80c7e1a152ff2b59340efe8b42f5e100|gg-two_loop_born-0": "cfba3237b5eff2650c020608dbf0b9a09567dfaa83799044bf37aedaa0701056",
    "92fe18e5d2db46126bd8f180520ff43f|gg-two_loop_born-0": "e43c43dcdc50d08c50bf21751c4a8c91563d9b1f3fd68744ce32d0b94c87af1c",
    "cd061fdad08ffb022634c986ada6de7f|gg-two_loop_born-0": "734a9c64ae3d8928bfa909df28d6bf5a063d924e8caaedb707ef889d2611169a",
    "e254016a304c10f1e15d29e21b751240|gg-two_loop_born-0": "fddebb61697c9eec1140d35b385bc1f32bcc7bc418aa859f93d7f1eed8a2158b",
    "36fcfad3610e7f8fc90f9dc9afc97afc|gg-two_loop_born-0": "96901802c9f9bf889bfc2bac86ff005b02afb1b58ab5339063da0ebb8356b2bb",
    "2c3f1ea7013ca00754dd8fbbf51c9d34|gg-two_loop_born-0": "70df76d72d313f397cbe8b3d6e049ab5cfd627f86928574ea22dc11c84da2b09",
    "a804e0a8862e808365261a149230a586|qqbar-two_loop_born-0": "718223f7bb243fcbba484c4a34f973104ec6e6609a7d9f23ddb95ee102658d53"
}
INPUT_PINS = {
    "producer_results": "913d5c19a9b61cf09764d7260478722ba8f53eda1ae88ec4abea3215a529ac9b",
    "producer_milestone_batchA": "f50cb7d19f3b5a7a56596b4b82f1354c7adb4fe87915e0bb1bebd554e45d5869",
    "producer_milestone_stage1": "9fd9d6dae300cf742b06fa2b9387b108a036aeb5a6ee9f263085bf80d668b737",
    "initial_review_milestone": "1d24c194aa772c1259e60105cf30737a9e90ec7d0e0ba59d061a517185f344bd",
    "adjudication_milestone": "06b1376938719020c7a674188276e820d778b6b957f8fc88cd49749296ccf093",
    "adjudication_release": "081ce5d3760eaeaa2bf1df6438062c3d2e9dddefa776273d66d2503093e46397",
    "producer_masters": "7f9489520689c6c1b13592816c998ad3f81b5ee0689cb67e9c1ad4277236586c",
    "reduction_matrix": "a666d466dc7b1cb7dbd63149ac325d2c76c7338d42ebf8672b483133fc472cf7"
}
PREC = 120
HEX32 = re.compile(r"^[0-9a-f]{32}$")
SIG46 = re.compile(r"^-?[1-9]\.[0-9]{45}e[+-]?[0-9]+$")
ZERO46 = re.compile(r"^-?0\.0{45}e[+-]?[0-9]+$")
# public-text hygiene: internal paths, contact data, internal task tags and the bare scheme abbreviation
# (patterns are assembled from pieces so that this file does not contain them literally)
HYGIENE = [re.compile(p) for p in (
    "/" "shared", "/" "home/", "/" "common/", "/" "scratch", "\\x40[A-Za-z0-9-]+\\.", "(?i)co-" "authored",
    "(?i)\\b(?:astra|neon|op[0-9a-z]*)-" "v[0-9]", "\\bM8" "S1\\b", "(?i)libmod" "ibp", "\\bH" "V\\b",
    "(?<![A-Za-z0-9_])(?:P|W|PROD|OUT|ASTRA|M8" "S1)" "/", "(?i)\\bslu" "rm|\\bsba" "tch|\\bjob[_ ]?" "id", "(?i)task" "set")]


class Fail(Exception):
    pass


def sha(b):
    return hashlib.sha256(b).hexdigest()


def canon(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode()


def graph_block(g):
    """The verbatim producer numbers of one graph under the public chart names."""
    return {"values": g["values"], "eps1_beyond_science_orders": g["eps1_beyond_science_orders"],
            "vanishing_orders_m8_to_m5": g["vanishing_orders_m8_to_m5"]}


def producer_block(g):
    """The same numbers re-assembled in the layout and chart labels of the producer results file."""
    vals = {}
    for ch in CHARTS:
        row = dict(g["vanishing_orders_m8_to_m5"][ch])
        row.update(g["values"][ch])
        vals[PRODUCER_CHART[ch]] = row
    e1 = g["eps1_beyond_science_orders"]
    return {"values": vals, "eps1_beyond_orders": None if e1 is None else {PRODUCER_CHART[c]: e1[c] for c in CHARTS}}


def sigdigits(s):
    return s.lstrip("-").split("e")[0].replace(".", "").lstrip("0")


# ---------------------------------------------------------------- constants
def gamma_euler(prec):
    """Brent-McMillan (algorithm B1): gamma = A/B with A_0 = -ln n, error O(exp(-4n))."""
    with localcontext() as c:
        c.prec = prec + 20
        n = int(prec * 2.3026 / 4) + 10
        ln_n = D(n).ln()
        a = -ln_n
        b = D(1)
        A, B = a, b
        k = 1
        while True:
            b = b * n * n / (k * k)
            a = (a * n * n / k + b) / k
            A += a
            B += b
            if b < D(10) ** (-(prec + 15)) * B and k > n:
                break
            k += 1
        return +(A / B)


_CONST = {}


def chart_constants():
    if not _CONST:
        with localcontext() as c:
            c.prec = PREC
            gE = gamma_euler(PREC)
            mt = D(MT_NUM) / D(MT_DEN)
            L = -2 * mt.ln()                             # ln(1/m_t^2)
            _CONST["v"] = ({"raw|mu=mt": -2 * gE, "exp|mu=mt": D(0), "raw|mu2=1": 2 * L - 2 * gE, "exp|mu2=1": 2 * L},
                           gE, L, mt)
    return _CONST["v"]


# ---------------------------------------------------------------- checks
class Ctx:
    def __init__(self, files, write_mode=False, control=False):
        self.files = files
        self.write_mode = write_mode
        self.control = control
        self.j = {}
        self.results = {}

    def json(self, name):
        if name not in self.j:
            if name not in self.files:
                raise Fail("missing file %s" % name)
            try:
                self.j[name] = json.loads(self.files[name].decode("utf-8"))
            except Exception as e:
                raise Fail("%s does not parse: %s" % (name, e))
        return self.j[name]


def all_entries(g):
    """Every printed complex entry: 4 charts x eps^-8..eps^1."""
    for ch in CHARTS:
        for o in VANISHING:
            yield ch, o, g["vanishing_orders_m8_to_m5"][ch][str(o)]
        for o in SCIENCE:
            yield ch, o, g["values"][ch][str(o)]
        yield ch, 1, g["eps1_beyond_science_orders"][ch]


def c_manifest(ctx):
    fails, compared = [], 0
    files = ctx.files
    if "MANIFEST.sha256" in files and not ctx.write_mode:   # rewritten by the steward after --write-summary
        listed = {}
        for line in files["MANIFEST.sha256"].decode("utf-8").splitlines():
            m = re.match(r"^([0-9a-f]{64})  (\S+)$", line)
            if not m:
                fails.append("bad MANIFEST line %r" % line)
                continue
            listed[m.group(2)] = m.group(1)
        expect = sorted(set(FILES))
        if sorted(listed) != expect:
            fails.append("MANIFEST lists %s, expected %s" % (sorted(listed), expect))
        for p, h in listed.items():
            compared += 1
            if p not in files:
                fails.append("MANIFEST names missing file %s" % p)
            elif sha(files[p]) != h:
                fails.append("sha256 mismatch for %s" % p)
    elif not ctx.write_mode:
        fails.append("MANIFEST.sha256 missing")
    man = ctx.json("manifest.json")
    for p in PINNED_BY_MANIFEST_JSON:
        compared += 1
        h = man.get("files_sha256", {}).get(p)
        if p not in files or h != sha(files[p]):
            fails.append("manifest.json files_sha256 mismatch for %s" % p)
    compared += 1
    if man.get("inputs_sha256") != INPUT_PINS:
        fails.append("manifest.json input pins differ from the pinned producer and review inputs")
    return fails, compared, {"manifest_lines": len(FILES), "manifest_json_file_pins": len(PINNED_BY_MANIFEST_JSON),
                             "input_pins": len(INPUT_PINS)}


def c_schema(ctx):
    fails, compared = [], 0
    for name, sch in SCHEMAS.items():
        if ctx.write_mode and name == "verification_summary.json":
            continue
        compared += 1
        if ctx.json(name).get("schema") != sch:
            fails.append("%s schema is %r, expected %r" % (name, ctx.json(name).get("schema"), sch))
    r = ctx.json("results.json")
    need = ["schema", "package", "producer_model", "initial_independent_reviewer_model", "initial_review_verdict",
            "adjudicating_reviewer_model", "verdict", "dispositions", "family", "point", "m_t_GeV_exact", "quantity",
            "normalisation", "conventions", "uncertainty", "standing_labels", "label_rule", "additional_labels_by_graph",
            "concurrent_release_scope_note", "public_text_transformations", "findings", "zero_overlap", "graphs"]
    for k in need:
        compared += 1
        if k not in r:
            fails.append("results.json lacks %s" % k)
    gneed = ["key", "display_name", "integral_family", "integral_chart", "lines", "top_mask", "exact_zero", "disposition",
             "labels", "additional_labels", "values", "eps1_beyond_science_orders", "vanishing_orders_m8_to_m5",
             "exporter_numerator_checks", "independent_review", "dashboard_move"]
    for g in r.get("graphs", []):
        name = g.get("display_name")
        for k in gneed:
            compared += 1
            if k not in g:
                fails.append("graph %s lacks %s" % (name, k))
        for part in ("values", "vanishing_orders_m8_to_m5", "eps1_beyond_science_orders"):
            compared += 1
            if not isinstance(g.get(part), dict) or sorted(g[part]) != sorted(CHARTS):
                fails.append("graph %s %s charts are not the 4 public charts" % (name, part))
        for ch in CHARTS:
            compared += 2
            if sorted(g.get("values", {}).get(ch, {}), key=int) != [str(o) for o in SCIENCE]:
                fails.append("graph %s chart %s science orders are not eps^-4..eps^0" % (name, ch))
            if sorted(g.get("vanishing_orders_m8_to_m5", {}).get(ch, {}), key=int) != [str(o) for o in VANISHING]:
                fails.append("graph %s chart %s vanishing orders are not eps^-8..eps^-5" % (name, ch))
    return fails, compared, {"json_files": len(SCHEMAS) - (1 if ctx.write_mode else 0), "charts": CHARTS,
                             "producer_chart_labels": PRODUCER_CHART,
                             "science_orders": "eps^-4..eps^0", "kept_orders": "eps^-8..eps^1 (eps^1 supplementary, present on all 22)"}


def c_identity(ctx):
    fails, compared = [], 0
    r, idn, cat = ctx.json("results.json"), ctx.json("identity.json"), ctx.json("catalogue_entries.json")
    gs = r["graphs"]
    keys = [(g["key"]["stable_id"], g["key"]["cell"]) for g in gs]
    compared += 1
    if len(gs) != N_GRAPHS:
        fails.append("graph count %d != %d" % (len(gs), N_GRAPHS))
    by_cell = {}
    for g in gs:
        sid, cell = g["key"]["stable_id"], g["key"]["cell"]
        by_cell[cell] = by_cell.get(cell, 0) + 1
        compared += 5
        if not HEX32.match(sid):
            fails.append("stable_id %r is not 32 hex" % sid)
        if STABLE_IDS.get(g["display_name"]) != (sid, cell):
            fails.append("graph %s key (%s, %s) is not the reviewed key" % (g["display_name"], sid, cell))
        if g.get("integral_family") != FAMILY or g.get("integral_chart") != "FamId":
            fails.append("graph %s family/chart %r/%r" % (g["display_name"], g.get("integral_family"), g.get("integral_chart")))
        if TOPS.get(g["display_name"]) != [g.get("lines"), g.get("top_mask")]:
            fails.append("graph %s top lines/mask %r/%r" % (g["display_name"], g.get("lines"), g.get("top_mask")))
        if g.get("exact_zero") is not (g["display_name"] in EXACT_ZERO):
            fails.append("graph %s exact_zero flag %r" % (g["display_name"], g.get("exact_zero")))
    compared += 1
    if by_cell != CELLS:
        fails.append("per-cell counts %s != %s" % (by_cell, CELLS))
    compared += 2
    if len(set(keys)) != len(keys):
        fails.append("duplicate (stable_id, cell) keys: %d" % (len(keys) - len(set(keys))))
    names = [(g["display_name"], g["key"]["cell"]) for g in gs]
    if len(set(names)) != len(names):
        fails.append("duplicate (display_name, cell)")
    ikeys = [(x["stable_id"], x["cell"]) for x in idn.get("graphs", [])]
    mkeys = [(x["stable_id"], x["cell"]) for x in cat.get("dashboard_moves", {}).get("graphs", [])]
    compared += 2
    if sorted(ikeys) != sorted(keys):
        fails.append("identity.json keys differ from results.json")
    if sorted(mkeys) != sorted(keys):
        fails.append("catalogue_entries.json dashboard moves differ from results.json")
    for x in idn.get("graphs", []):
        compared += 1
        if x.get("status_at_base_revision") != "not_started":
            fails.append("%s status at base revision is %r" % (x.get("display_name"), x.get("status_at_base_revision")))
    for x in cat.get("dashboard_moves", {}).get("graphs", []):
        compared += 1
        if x.get("from") != "not_started" or x.get("to") != "complete (release with label)":
            fails.append("bad dashboard move for %s" % x.get("display_name"))
    compared += 1
    if idn.get("dashboard_counts") != COUNTS:
        fails.append("identity.json dashboard_counts %s != %s" % (idn.get("dashboard_counts"), COUNTS))
    b, a = COUNTS["before"], COUNTS["after"]
    compared += 3
    if b["total_complete"] + len(set(keys)) != a["total_complete"]:
        fails.append("total recount %d + %d != %d" % (b["total_complete"], len(set(keys)), a["total_complete"]))
    for cell, n in by_cell.items():
        if cell in b and b[cell][0] + n != a[cell][0]:
            fails.append("cell recount %s" % cell)
    pend = idn.get("pending_moves_of_previous_packages", [])
    compared += 1
    if [p.get("package") for p in pend] != ["benchmarks/" + p for p in PENDING]:
        fails.append("pending packages %s" % [p.get("package") for p in pend])
    for p in pend:
        compared += 1
        if p.get("overlap_with_this_package") != 0:
            fails.append("overlap with pending package %s" % p.get("package"))
    fam = idn.get("family_census", {})
    compared += 1
    if (fam.get("public_before_this_package"), fam.get("this_package"), fam.get("public_after"), fam.get("open_after"),
            fam.get("dashboard_n_l0_graphs_of_family")) != (9, 22, 31, 109, 140):
        fails.append("family census %s" % fam)
    d = r.get("dispositions", {})
    compared += 1
    if d != {"release-with-label": N_GRAPHS, "release": 0, "withhold": 0}:
        fails.append("dispositions %s" % d)
    for g in gs:
        compared += 1
        if g.get("disposition") != "release-with-label":
            fails.append("graph %s disposition %r" % (g["display_name"], g.get("disposition")))
    return fails, compared, {"graphs": len(gs), "per_cell": by_cell, "duplicates": len(keys) - len(set(keys)),
                             "public_two_loop_counts": "%d -> %d / %d (%.1f%%)" % (b["total_complete"], a["total_complete"], a["total_graphs"], 100.0 * a["total_complete"] / a["total_graphs"]),
                             "gg-two_loop_born-0": "%d -> %d / %d" % (b["gg-two_loop_born-0"][0], a["gg-two_loop_born-0"][0], a["gg-two_loop_born-0"][1]),
                             "qqbar-two_loop_born-0": "%d -> %d / %d" % (b["qqbar-two_loop_born-0"][0], a["qqbar-two_loop_born-0"][0], a["qqbar-two_loop_born-0"][1]),
                             "family_M8fe7e9b8b1_public": "9 -> 31 / 140"}


def c_labels(ctx):
    fails, compared = [], 0
    r = ctx.json("results.json")
    readme = ctx.files.get("README.md", b"").decode("utf-8")
    compared += 3
    if r.get("standing_labels") != STANDING_LABELS:
        fails.append("results.json standing_labels differ from the 8 pinned labels")
    if r.get("additional_labels_by_graph") != ADDITIONAL_LABELS:
        fails.append("results.json additional_labels_by_graph differ from the adjudication")
    if r.get("label_rule") != LABEL_RULE:
        fails.append("results.json label rule changed")
    for g in r["graphs"]:
        compared += 2
        if g.get("labels") != STANDING_LABELS:
            fails.append("graph %s does not carry all 8 standing labels" % g.get("display_name"))
        if g.get("additional_labels") != ADDITIONAL_LABELS.get(g.get("display_name")):
            fails.append("graph %s additional labels differ from the adjudication" % g.get("display_name"))
    docs = [("results.json", r), ("README.md", None)]
    if not ctx.write_mode:
        docs.append(("verification_summary.json", ctx.json("verification_summary.json")))
    for name, doc in docs:
        text = readme if doc is None else json.dumps(doc, ensure_ascii=False)
        if doc is not None and name == "verification_summary.json":
            compared += 3
            if doc.get("standing_labels") != STANDING_LABELS:
                fails.append("verification_summary.json standing_labels differ")
            if doc.get("additional_labels_by_graph") != ADDITIONAL_LABELS:
                fails.append("verification_summary.json additional labels differ")
            if doc.get("concurrent_release_scope_note") != SCOPE_NOTE:
                fails.append("verification_summary.json scope note differs")
        for lab in STANDING_LABELS + [LABEL_RULE, SCOPE_NOTE]:
            compared += 1
            if lab not in text:
                fails.append("%s lacks label/rule/scope text %r" % (name, lab[:40]))
        for gname, labs in ADDITIONAL_LABELS.items():
            for lab in labs:
                compared += 1
                if lab not in text:
                    fails.append("%s lacks additional label of %s" % (name, gname))
        for who in (PRODUCER, INITIAL_REVIEWER, ADJUDICATOR, VERDICT):
            compared += 1
            if who not in text:
                fails.append("%s lacks %r" % (name, who))
        if doc is not None:
            compared += 1
            if sorted(doc.get("findings", {})) != sorted(FINDING_KEYS):
                fails.append("%s findings keys %s" % (name, sorted(doc.get("findings", {}))))
    # README: one section per graph carrying its additional labels verbatim
    for gname, labs in ADDITIONAL_LABELS.items():
        m = re.search(r"^#### %s\b(.*?)(?=^#### |^## |\Z)" % re.escape(gname), readme, re.S | re.M)
        compared += 1 + len(labs)
        if not m:
            fails.append("README.md lacks the label section of %s" % gname)
            continue
        for lab in labs:
            if lab not in m.group(1):
                fails.append("README.md section %s lacks additional label %r" % (gname, lab[:50]))
        if not labs and "none beyond the 8 standing labels" not in m.group(1):
            fails.append("README.md section %s does not state that it has no additional label" % gname)
    for k in FINDING_KEYS:
        compared += 1
        if ("(%s)" % k[0]) not in readme:
            fails.append("README.md lacks finding (%s)" % k[0])
    compared += 5
    if (r.get("producer_model"), r.get("initial_independent_reviewer_model"), r.get("adjudicating_reviewer_model"),
            r.get("verdict"), r.get("initial_review_verdict")) != (PRODUCER, INITIAL_REVIEWER, ADJUDICATOR, VERDICT, INITIAL_VERDICT):
        fails.append("results.json credits or verdicts changed")
    return fails, compared, {"standing_labels": len(STANDING_LABELS),
                             "additional_labels": sum(len(v) for v in ADDITIONAL_LABELS.values()),
                             "graphs_with_additional_labels": sum(1 for v in ADDITIONAL_LABELS.values() if v),
                             "producer": PRODUCER, "initial_independent_reviewer": INITIAL_REVIEWER,
                             "initial_review_verdict": INITIAL_VERDICT, "adjudicating_reviewer": ADJUDICATOR,
                             "verdict": VERDICT, "findings": len(FINDING_KEYS)}


def c_findings(ctx):
    fails, compared = [], 0
    r = ctx.json("results.json")
    f = r.get("findings", {})
    names = {g["display_name"]: g for g in r["graphs"]}
    # (a) prior review D2783 finding
    a = f.get(FINDING_KEYS[0], {})
    rows = {x.get("chart"): x for x in a.get("D2783_finite_real_details", [])}
    compared += 6
    if sorted(rows) != ["exp|mu=mt", "raw|mu=mt"]:
        fails.append("finding (a) D2783 rows %s" % sorted(rows))
    else:
        for ch, (dg, pull) in D2783.items():
            x = rows[ch]
            if abs(x["digits_vs_scale"] - dg) > 5e-7 or abs(x["pull"] - pull) > 5e-4 or not (x["pull"] <= 1.0):
                fails.append("finding (a) D2783 %s digits/pull %r/%r" % (ch, x["digits_vs_scale"], x["pull"]))
            if not (14.69 <= x["published_delta_digits_vs_scale"] <= 14.71):
                fails.append("finding (a) D2783 %s published floor %r outside 14.69-14.71" % (ch, x["published_delta_digits_vs_scale"]))
    if not (a.get("max_gluon_public_pull") == D2783_MAX_PULL and D2783_MAX_PULL <= 1.0):
        fails.append("finding (a) max gluon pull %r" % a.get("max_gluon_public_pull"))
    if a.get("calibrated_binary64_standard") != {"entrywise_digits_min": 13.5, "scale_digits_min": 14.0, "pull_max": 1.0}:
        fails.append("finding (a) binary64 standard changed")
    if a.get("initial_review", {}).get("verdict") != INITIAL_VERDICT or a.get("adjudication", {}).get("verdict") != VERDICT:
        fails.append("finding (a) does not disclose the initial FAIL and the adjudicated verdict")
    # (b) qqbar 45-digit calibration
    b = f.get(FINDING_KEYS[1], {})
    compared += 4
    for k, (dg, sd, ratio) in QQ_CAL.items():
        x = b.get("calibrators", {}).get(k, {})
        if (x.get("scale_digits"), x.get("max_scaled_discrepancy"), x.get("max_diff_over_combined_u")) != (dg, sd, ratio) \
                or not (dg > 45 and ratio < 1) or x.get("verify_mismatches_4slices") != 0:
            fails.append("finding (b) calibrator %s %r" % (k, x))
    if b.get("m0d83a1568c_to_M8fe7e9b8b1_lines") != {"4": 2, "6": 7, "7": 6}:
        fails.append("finding (b) line map changed")
    if b.get("source_package") != "benchmarks/m0d83a1568c-batchA-25graphs":
        fails.append("finding (b) source package changed")
    # (c) exact zeros and D1830 exporter
    c = f.get(FINDING_KEYS[2], {})
    compared += 5
    if c.get("exact_zero_graphs") != EXACT_ZERO:
        fails.append("finding (c) exact zeros %r" % c.get("exact_zero_graphs"))
    if c.get("D1830_original_C2") != C2["D1830"] or c.get("D1830_fresh_rerun_C2") != C2_D1830_RERUN \
            or c.get("D1830_fresh_rerun_C1_failures") != 0 or not (C2_D1830_RERUN <= 1e-13 < C2["D1830"]):
        fails.append("finding (c) D1830 exporter values changed")
    if c.get("C2_max_scaled_error_by_graph") != C2:
        fails.append("finding (c) C2 values differ from the producer's exact values")
    if c.get("second_independent_numerator_code") is not False:
        fails.append("finding (c) must state that no second numerator code exists")
    for g in r["graphs"]:
        compared += 2
        ex = g.get("exporter_numerator_checks", {})
        if ex.get("C2_max_scaled_error") != C2.get(g["display_name"]) or ex.get("C1_mismatches") != 0:
            fails.append("graph %s exporter checks differ" % g["display_name"])
        ok = ex.get("C2_max_scaled_error", 1) <= 1e-13 or (
            g["display_name"] == "D1830" and ex.get("independent_fresh_rerun", {}).get("C2_worst_scaled_error") == C2_D1830_RERUN)
        if not ok:
            fails.append("graph %s C2 above 1e-13 without the fresh-rerun record" % g["display_name"])
    for gname in EXACT_ZERO:
        g = names.get(gname)
        compared += 1
        if g is None or any(sigdigits(e["re"]) or sigdigits(e["im"]) for _, _, e in all_entries(g)):
            fails.append("exact-zero graph %s carries a nonzero component" % gname)
    # (d) half-ULP components at 150 digits
    dd = f.get(FINDING_KEYS[3], {})
    compared += 4
    if dd.get("per_graph") != HALF_ULP or dd.get("components") != 32 or dd.get("graphs") != 7:
        fails.append("finding (d) per-graph counts %r" % dd.get("per_graph"))
    if not (D(repr(dd.get("max_fraction_of_allowance", 1))) <= HALF_ULP_BOUND):
        fails.append("finding (d) maximum fraction above 7.344e-40")
    if (dd.get("replay_100_digit_strings"), dd.get("replay_100_digit_mismatches"), dd.get("shortfalls")) != (1760, 0, 0):
        fails.append("finding (d) replay or shortfall counts changed")
    if dd.get("decimal_digits") != 150:
        fails.append("finding (d) precision changed")
    for g in r["graphs"]:
        compared += 1
        n = g.get("independent_review", {}).get("components_beyond_half_ulp_at_150_digits")
        if n != HALF_ULP.get(g["display_name"], 0):
            fails.append("graph %s carries %r half-ULP components" % (g["display_name"], n))
    # (e) census mentions
    e = f.get(FINDING_KEYS[4], {})
    compared += 2
    if e.get("qqbar_graphs_in_census_listings") != CENSUS_ONLY:
        fails.append("finding (e) census graphs %r" % e.get("qqbar_graphs_in_census_listings"))
    if e.get("published_value_overlap") != 0:
        fails.append("finding (e) value overlap not 0")
    for g in r["graphs"]:
        compared += 1
        if g.get("independent_review", {}).get("census_listing_mention_without_values") is not (g["display_name"] in CENSUS_ONLY):
            fails.append("graph %s census flag" % g["display_name"])
    # (f) scope
    s = f.get(FINDING_KEYS[5], {})
    compared += 2
    if (s.get("covers_graphs"), s.get("famid_le4_line_graphs"), s.get("published_separately"), s.get("together_public"),
            s.get("crossed_chart_graphs_open"), s.get("family_graphs_open_after"), s.get("family_graphs")) != (22, 31, 9, 31, 35, 109, 140):
        fails.append("finding (f) scope numbers changed")
    if s.get("sister_package") != "benchmarks/" + SISTER or s.get("note") != SCOPE_NOTE:
        fails.append("finding (f) sister package or scope note changed")
    # (g) independent verification
    gg = f.get(FINDING_KEYS[6], {})
    compared += 3
    if (gg.get("transport_checks"), gg.get("transport_violations"), gg.get("table_terms_checked"), gg.get("table_mismatches"),
            gg.get("graph_coefficients_checked"), gg.get("graph_coefficient_mismatches"), gg.get("matrix_comparisons"),
            gg.get("matrix_mismatches")) != (2640, 0, 49888, 0, 7656, 0, 30276, 0):
        fails.append("finding (g) verification counts changed")
    if gg.get("negative_controls", {}).get("count") != 4 or gg.get("negative_controls", {}).get("all_loud") is not True:
        fails.append("finding (g) negative controls not 4/4 loud")
    if gg.get("ode_masters", {}).get("shortfalls") != 0 or gg.get("ode_masters", {}).get("closed_cone_masters_verified") != 44:
        fails.append("finding (g) ODE master verification changed")
    return fails, compared, {"D2783_digits_vs_scale": {k: v[0] for k, v in D2783.items()}, "D2783_max_gluon_pull": D2783_MAX_PULL,
                             "qqbar_calibrators": {k: v[0] for k, v in QQ_CAL.items()}, "exact_zero_graphs": EXACT_ZERO,
                             "D1830_C2_original_rerun": [C2["D1830"], C2_D1830_RERUN],
                             "half_ulp_components": sum(HALF_ULP.values()), "half_ulp_graphs": len(HALF_ULP),
                             "census_only_qqbar": CENSUS_ONLY}


def c_digests(ctx):
    fails, compared = [], 0
    man = ctx.json("manifest.json")
    pub, prod = man.get("graph_values_sha256", {}), man.get("producer_block_sha256", {})
    seen = set()
    for g in ctx.json("results.json")["graphs"]:
        k = g["key"]["stable_id"] + "|" + g["key"]["cell"]
        seen.add(k)
        compared += 2
        if pub.get(k) != sha(canon(graph_block(g))):
            fails.append("values digest mismatch for %s" % g["display_name"])
        if prod.get(k) != sha(canon(producer_block(g))):
            fails.append("producer-layout digest mismatch for %s" % g["display_name"])
    compared += 1
    if set(pub) != seen or set(prod) != seen:
        fails.append("manifest.json digests name other keys than results.json")
    compared += 1
    if prod != PRODUCER_DIGESTS:
        fails.append("producer-layout digests differ from the digests pinned from the producer results file")
    return fails, compared, {"graph_digests": len(pub), "producer_layout_digests": len(prod),
                             "rule": "graph_values_sha256: sha256 of compact sorted ASCII JSON of {values, eps1_beyond_science_orders, vanishing_orders_m8_to_m5}; producer_block_sha256: the same numbers re-assembled as {values (eps^-8..eps^0), eps1_beyond_orders} under the producer's chart labels, equal graph by graph to the digests pinned in this verifier from the producer results file"}


def c_format(ctx):
    fails, compared, zeros, n = [], 0, 0, 0
    for g in ctx.json("results.json")["graphs"]:
        for ch, o, e in all_entries(g):
            n += 1
            for key in ("re", "im"):
                compared += 1
                s = e.get(key)
                if isinstance(s, str) and ZERO46.match(s):
                    zeros += 1
                    continue
                if not isinstance(s, str) or not SIG46.match(s):
                    fails.append("%s %s eps^%d %s is not a 46-digit decimal: %r" % (g["display_name"], ch, o, key, s))
            for key in ("u_abs_35d", "u_abs", "u_rel", "numerical_zero", "parts"):
                compared += 1
                if key not in e:
                    fails.append("%s %s eps^%d lacks %s" % (g["display_name"], ch, o, key))
    return fails, compared, {"entries": n, "exact_zero_components": zeros,
                             "rule": "re, im with 46 significant digits (exact zeros print as 0.000...e-N); u_abs_35d, u_abs, u_rel, numerical_zero, parts present"}


def c_unc(ctx):
    fails, compared, n = [], 0, 0
    worst_rel = D(0)
    with localcontext() as c:
        c.prec = PREC
        for g in ctx.json("results.json")["graphs"]:
            exact = g["display_name"] in EXACT_ZERO
            for ch, o, e in all_entries(g):
                n += 1
                tag = "%s %s eps^%d" % (g["display_name"], ch, o)
                u35, up = D(e["u_abs_35d"]), e["u_abs"]
                compared += 3
                if exact:
                    if not (u35 == 0 and D(up) == 0 and D(e["re"]) == 0 and D(e["im"]) == 0 and e["numerical_zero"] is True):
                        fails.append("%s algebraic zero is not printed as an exact zero with zero allowance" % tag)
                    continue
                if not (D(up) >= D.from_float(float(up)) >= u35 > 0):
                    fails.append("%s printed u_abs %s not an outward rounding of %s" % (tag, up, e["u_abs_35d"]))
                parts = sum((D(p) for p in e["parts"].values()), D(0))
                if parts > u35 * D("1.0005"):
                    fails.append("%s parts sum %s exceeds u_abs_35d %s beyond print rounding" % (tag, parts, u35))
                z = (D(e["re"]) ** 2 + D(e["im"]) ** 2).sqrt()
                if e["numerical_zero"]:
                    if e["u_rel"] is not None:
                        fails.append("%s numerical zero carries u_rel" % tag)
                else:
                    q = u35 / z
                    rel = abs(D(e["u_rel"]) - q) / q
                    worst_rel = max(worst_rel, rel)
                    if rel > D("5e-4"):
                        fails.append("%s u_rel %s inconsistent with u_abs_35d/|z| = %.3e" % (tag, e["u_rel"], q))
    return fails, compared, {"entries": n, "rule": "Decimal(u_abs) >= Decimal.from_float(float(u_abs)) >= Decimal(u_abs_35d) > 0; sum of printed parts <= u_abs_35d within 4-digit print rounding; u_rel = u_abs_35d/|z| within print rounding; the algebraic zeros D1821 and D1830 print exact zeros with zero allowance",
                             "worst_u_rel_print_deviation": format(worst_rel, ".3e")}


def c_zero(ctx):
    fails, compared, zeros = [], 0, 0
    with localcontext() as c:
        c.prec = PREC
        for g in ctx.json("results.json")["graphs"]:
            for ch, o, e in all_entries(g):
                z2 = D(e["re"]) ** 2 + D(e["im"]) ** 2
                u = D(e["u_abs_35d"])
                compared += 1
                if e["numerical_zero"] != (z2 <= u * u):
                    fails.append("%s %s eps^%d numerical_zero=%s but |z|^2 %s u^2" % (
                        g["display_name"], ch, o, e["numerical_zero"], "<=" if z2 <= u * u else ">"))
                if e["numerical_zero"]:
                    zeros += 1
                    compared += 1
                    if not (D(e["u_abs"]) ** 2 >= z2):
                        fails.append("%s %s eps^%d printed u_abs below |z| on a numerical zero" % (g["display_name"], ch, o))
    return fails, compared, {"numerical_zeros": zeros, "rule": "numerical_zero <=> re^2 + im^2 <= u_abs_35d^2 (exact Decimal); on zeros u_abs^2 >= re^2 + im^2"}


def c_vanish(ctx):
    fails, compared = [], 0
    worst = D(0)
    with localcontext() as c:
        c.prec = PREC
        for g in ctx.json("results.json")["graphs"]:
            exact = g["display_name"] in EXACT_ZERO
            for ch in CHARTS:
                for o in VANISHING:
                    e = g["vanishing_orders_m8_to_m5"][ch][str(o)]
                    compared += 1
                    z = (D(e["re"]) ** 2 + D(e["im"]) ** 2).sqrt()
                    u = D(e["u_abs_35d"])
                    if not ((u > 0 or (exact and z == 0)) and z <= u and e["numerical_zero"] is True):
                        fails.append("%s %s eps^%d |value| %.3e exceeds u_abs_35d %s" % (g["display_name"], ch, o, z, e["u_abs_35d"]))
                    worst = max(worst, z)
    return fails, compared, {"entries": N_GRAPHS * 4 * 4, "max_abs": format(worst, ".3e"),
                             "rule": "|value| <= u_abs_35d and numerical_zero for eps^-8..eps^-5 in all 4 charts"}


def c_const(ctx):
    fails = []
    F, gE, L, mt = chart_constants()
    with localcontext() as c:
        c.prec = PREC
        if abs(gE - D(GAMMA_E_50)) > D("1e-49"):
            fails.append("gamma_E computed %s disagrees with the 50-digit reference" % str(gE)[:60])
        if D.from_float(173.3) != mt:
            fails.append("binary64(173.3) != %d/%d" % (MT_NUM, MT_DEN))
        if ctx.json("results.json").get("m_t_GeV_exact") != "%d/%d" % (MT_NUM, MT_DEN):
            fails.append("results.json m_t_GeV_exact changed")
    return fails, 3, {"gamma_E_digits_checked": 50, "L": "ln(1/m_t^2) = " + format(L, ".30e"),
                      "m_t": "%d/%d = binary64(173.3)" % (MT_NUM, MT_DEN), "decimal_precision": PREC}


def c_transport(ctx):
    fails, compared, identities = [], 0, 0
    F, gE, L, mt = chart_constants()
    worst = D(0)
    graphs_checked = 0
    with localcontext() as c:
        c.prec = PREC
        for g in ctx.json("results.json")["graphs"]:
            graphs_checked += 1
            known = {}
            for ch in CHARTS:
                known[ch] = {o: g["vanishing_orders_m8_to_m5"][ch][str(o)] for o in VANISHING}
                known[ch].update({o: g["values"][ch][str(o)] for o in SCIENCE})
                known[ch][1] = g["eps1_beyond_science_orders"][ch]
            targets = VANISHING + SCIENCE + [1]
            for a in CHARTS:
                for b in CHARTS:
                    if a == b:
                        continue
                    dc = F[b] - F[a]
                    gk = [D(1)]
                    for k in range(1, 12):
                        gk.append(gk[-1] * dc / k)
                    for n in targets:
                        tgt = known[b][n]
                        identities += 1
                        for comp in ("re", "im"):
                            t = D(0)
                            tol = D(tgt["u_abs_35d"])
                            for j in range(-8, n + 1):
                                k = n - j
                                t += gk[k] * D(known[a][j][comp])
                                tol += abs(gk[k]) * D(known[a][j]["u_abs_35d"])
                            dev = abs(t - D(tgt[comp]))
                            compared += 1
                            if dev > tol:
                                fails.append("%s %s -> %s eps^%d %s: |transported - published| = %.3e > %.3e" % (
                                    g["display_name"], a, b, n, comp, dev, tol))
                            if tol:
                                worst = max(worst, dev / tol)
    return fails, compared, {"graphs": graphs_checked, "ordered_chart_pairs": 12, "complex_identities": identities,
                             "target_orders": "eps^-8..eps^1",
                             "worst_deviation_over_allowance": format(worst, ".3e"),
                             "rule": "series of exp((c_b - c_a) eps) times chart a equals chart b order by order (lower triangular); c(raw|mu=mt) = -2 gamma_E, c(exp|mu=mt) = 0, c(raw|mu2=1) = 2L - 2 gamma_E, c(exp|mu2=1) = 2L, L = ln(1/m_t^2); allowance = u(b) + sum_k |g_k| u(a); 120-digit Decimal; algebraic zeros must transport exactly"}


_TREE = {}


def tree_scan(results):
    """Scan the sibling benchmark packages once per process (in-tree only)."""
    root = Path(os.path.dirname(str(HERE)))
    if "v" in _TREE:
        return _TREE["v"]
    if not (root / SISTER).is_dir() or not (root / SISTER / "catalogue_entries.json").is_file():
        _TREE["v"] = None
        return None
    prefixes = {}
    for g in results["graphs"]:
        for _, _, e in all_entries(g):
            if e["numerical_zero"]:
                continue
            for comp in ("re", "im"):
                m = sigdigits(e[comp])
                if len(m) >= 15:
                    prefixes[m[:15]] = (g["display_name"], m)
    keys = {(g["key"]["stable_id"], g["key"]["cell"]) for g in results["graphs"]}
    run = re.compile(rb"[0-9.]{16,}")
    files = hits = maxc = coll = near = unreadable = 0
    own = HERE.resolve()
    for dirpath, dirnames, filenames in os.walk(str(root)):
        dirnames.sort()
        rp = str(Path(dirpath).resolve())
        if rp == str(own) or rp.startswith(str(own) + os.sep):
            dirnames[:] = []
            continue
        for fn in sorted(filenames):
            p = Path(dirpath) / fn
            try:
                b = p.read_bytes()
            except OSError:
                unreadable += 1
                continue
            files += 1
            if fn.endswith(".gz"):
                try:
                    b = gzip.decompress(b)
                except Exception:
                    unreadable += 1
                    continue
            if fn == "catalogue_entries.json":
                try:
                    mv = json.loads(b.decode("utf-8")).get("dashboard_moves", {}).get("graphs", [])
                    coll += sum(1 for x in mv if isinstance(x, dict) and (x.get("stable_id"), x.get("cell")) in keys)
                except Exception:
                    pass
            for m in run.finditer(b):
                t = m.group(0).replace(b".", b"").lstrip(b"0").decode()
                if len(t) < 15 or t[:15] not in prefixes:
                    continue
                ours = prefixes[t[:15]][1]
                c = 0
                while c < min(len(t), len(ours)) and t[c] == ours[c]:
                    c += 1
                maxc = max(maxc, c)
                if c >= OVERLAP_DIGITS:
                    hits += 1
                else:
                    near += 1
    _TREE["v"] = {"files_scanned": files, "unreadable": unreadable, "value_overlaps_25_digits": hits,
                  "max_common_significant_digits": maxc, "near_coincidences_15_to_24_digits": near,
                  "dashboard_key_collisions": coll}
    return _TREE["v"]


def c_overlap(ctx):
    fails, compared = [], 0
    r = ctx.json("results.json")
    keys = {(g["key"]["stable_id"], g["key"]["cell"]) for g in r["graphs"]}
    compared += 1
    if keys & {tuple(k) for k in SISTER_KEYS}:
        fails.append("a graph of this package is also released by benchmarks/%s" % SISTER)
    # no two graphs of this package share a printed non-zero value (25 significant digits)
    seen, dup = {}, 0
    for g in r["graphs"]:
        for _, _, e in all_entries(g):
            if e["numerical_zero"]:
                continue
            for comp in ("re", "im"):
                m = sigdigits(e[comp])[:OVERLAP_DIGITS]
                if len(m) == OVERLAP_DIGITS:
                    if seen.setdefault(m, g["display_name"]) != g["display_name"]:
                        dup += 1
    compared += 1
    if dup:
        fails.append("%d printed non-zero values are shared between graphs of this package" % dup)
    z = r.get("zero_overlap", {})
    compared += 4
    if z.get("value_overlaps_25_digits") != 0 or z.get("dashboard_key_collisions") != 0:
        fails.append("recorded overlap census is not zero")
    if not (isinstance(z.get("max_common_significant_digits_anywhere"), int) and z["max_common_significant_digits_anywhere"] < OVERLAP_DIGITS):
        fails.append("recorded maximum common digits not below %d" % OVERLAP_DIGITS)
    if z.get("files_scanned", 0) < 3900:
        fails.append("recorded overlap census covers too few files")
    if z.get("internal_duplicate_values_between_graphs") != 0:
        fails.append("recorded internal duplicates not zero")
    measured = {"sister_package_keys_disjoint": not (keys & {tuple(k) for k in SISTER_KEYS}), "internal_duplicates": dup,
                "recorded_census": {k: z.get(k) for k in ("files_scanned", "value_overlaps_25_digits", "max_common_significant_digits_anywhere", "dashboard_key_collisions")}}
    if not ctx.control:
        t = tree_scan(r)
        if t is None:
            measured["tree_scan"] = "not available (standalone copy); pinned keys and recorded census checked"
        else:
            measured["tree_scan"] = t
            compared += 3
            if t["value_overlaps_25_digits"] or t["dashboard_key_collisions"]:
                fails.append("in-tree scan: %d value overlaps, %d key collisions" % (t["value_overlaps_25_digits"], t["dashboard_key_collisions"]))
            if t["unreadable"]:
                fails.append("in-tree scan: %d unreadable files" % t["unreadable"])
            if t["max_common_significant_digits"] >= OVERLAP_DIGITS:
                fails.append("in-tree scan: a sibling number agrees in %d digits" % t["max_common_significant_digits"])
    return fails, compared, measured


def c_hygiene(ctx):
    fails, compared = [], 0
    for name in TEXT_FILES + ([] if ctx.write_mode else ["verification_summary.json"]):
        t = ctx.files.get(name, b"").decode("utf-8")
        for p in HYGIENE:
            compared += 1
            m = p.search(t)
            if m:
                fails.append("%s contains internal or private text near %r" % (name, t[max(0, m.start() - 20):m.end() + 20]))
    return fails, compared, {"files": len(TEXT_FILES) + (0 if ctx.write_mode else 1), "patterns": len(HYGIENE)}


def c_summary(ctx):
    if ctx.write_mode or ctx.control:
        return [], 0, {"skipped": "write mode or negative control"}
    s = ctx.json("verification_summary.json")
    fails, compared = [], 0
    for name, res in ctx.results.items():
        if name in ("manifest_and_pins", "schema", "labels_credits_findings", "zero_overlap", "public_text_hygiene", "summary_consistency"):
            continue
        compared += 1
        if s.get("checks", {}).get(name) != res:
            fails.append("verification_summary.json check %s differs from this run" % name)
    compared += 1
    if [(n["mode"], n["detected"]) for n in s.get("negative_controls", [])] != [(m, True) for m in INJECTS]:
        fails.append("verification_summary.json negative controls differ from the %d modes of this verifier" % len(INJECTS))
    return fails, compared, {"compared_checks": compared}


CHECKS = [
    ("manifest_and_pins", c_manifest),
    ("schema", c_schema),
    ("identity_and_counts", c_identity),
    ("labels_credits_findings", c_labels),
    ("findings_content", c_findings),
    ("values_verbatim_digests", c_digests),
    ("value_format", c_format),
    ("outward_rounded_uncertainty", c_unc),
    ("zero_floor", c_zero),
    ("vanishing_orders_m8_to_m5", c_vanish),
    ("constants", c_const),
    ("chart_transport", c_transport),
    ("zero_overlap", c_overlap),
    ("public_text_hygiene", c_hygiene),
    ("summary_consistency", c_summary),
]


def run_checks(files, write_mode=False, control=False):
    ctx = Ctx(files, write_mode, control)
    failed = []
    for name, fn in CHECKS:
        try:
            fails, compared, measured = fn(ctx)
        except Fail as e:
            fails, compared, measured = [str(e)], 0, {}
        except (KeyError, TypeError, ValueError, AttributeError, IndexError, ArithmeticError) as e:
            fails, compared, measured = ["%s: %r" % (type(e).__name__, e)], 0, {}
        ctx.results[name] = {"pass": not fails, "compared": compared, "measured": measured}
        if fails:
            failed.append((name, fails))
    return ctx.results, failed


# ---------------------------------------------------------------- negative controls
def load_files():
    out = {}
    for p in FILES + ["MANIFEST.sha256"]:
        f = HERE / p
        if f.exists():
            out[p] = f.read_bytes()
    return out


def dump(obj):
    return (json.dumps(obj, indent=1, ensure_ascii=False) + "\n").encode("utf-8")


def resign(files, values=True):
    """Re-pin after a mutation so that only the semantic check under test can catch it."""
    man = json.loads(files["manifest.json"])
    if values:
        r = json.loads(files["results.json"])
        man["graph_values_sha256"] = {g["key"]["stable_id"] + "|" + g["key"]["cell"]: sha(canon(graph_block(g)))
                                      for g in r["graphs"]}
    man["files_sha256"] = {p: sha(files[p]) for p in PINNED_BY_MANIFEST_JSON}
    files["manifest.json"] = dump(man)
    if "MANIFEST.sha256" in files:
        files["MANIFEST.sha256"] = "".join("%s  %s\n" % (sha(files[p]), p) for p in sorted(FILES)).encode()


def edit_results(files, fn, values=True):
    r = json.loads(files["results.json"])
    fn(r)
    files["results.json"] = dump(r)
    resign(files, values)


def edit_readme(files, old, new, after=None):
    t = files["README.md"].decode("utf-8")
    i = t.index(after) if after else 0
    if old not in t[i:]:
        raise KeyError(old[:40])
    t = t[:i] + t[i:].replace(old, new, 1)
    files["README.md"] = t.encode("utf-8")
    resign(files)


def graph(r, name):
    for g in r["graphs"]:
        if g["display_name"] == name:
            return g
    raise KeyError(name)


def first_zero(r):
    for g in r["graphs"]:
        if g["display_name"] in EXACT_ZERO:
            continue
        for ch in CHARTS:
            for o in SCIENCE:
                if g["values"][ch][str(o)]["numerical_zero"]:
                    return g["values"][ch][str(o)]


def bump_last_digit(s):
    mant, ex = s.split("e")
    last = int(mant[-1])
    return mant[:-1] + str((last + 1) % 10 if last != 9 else 8) + "e" + ex


def minus_one_ulp(s):
    mant, ex = s.split("e")
    digits = mant.replace(".", "")
    v = int(digits) - 1
    nd = len(digits)
    t = str(v).rjust(nd, "0")
    return t[0] + "." + t[1:] + "e" + ex


def shift(e, comp, k):
    e[comp] = format(D(e[comp]) + k * D(e["u_abs_35d"]), ".45e")


def inj_manifest(files):
    files["README.md"] = files["README.md"] + b"\n"


def inj_value(files):
    edit_results(files, lambda r: graph(r, "D2802")["values"]["raw|mu=mt"]["0"].__setitem__(
        "re", bump_last_digit(graph(r, "D2802")["values"]["raw|mu=mt"]["0"]["re"])), values=False)


def inj_value_resigned(files):
    edit_results(files, lambda r: graph(r, "D665")["values"]["exp|mu=mt"]["-1"].__setitem__(
        "im", bump_last_digit(graph(r, "D665")["values"]["exp|mu=mt"]["-1"]["im"])))


def inj_u_minus_1ulp(files):
    def f(r):
        e = graph(r, "D2802")["values"]["raw|mu=mt"]["-4"]
        e["u_abs"] = minus_one_ulp(e["u_abs"])
    edit_results(files, f)


def inj_zero_floor(files):
    def f(r):
        e = first_zero(r)
        e["re"] = format(D(e["u_abs_35d"]) * 2, ".45e")
    edit_results(files, f)


def inj_zero_flag(files):
    edit_results(files, lambda r: first_zero(r).__setitem__("numerical_zero", False))


def inj_zero_flag_set(files):
    def f(r):
        e = graph(r, "D3661")["values"]["exp|mu=mt"]["0"]
        e["numerical_zero"] = True
        e["u_rel"] = None
    edit_results(files, f)


def inj_exact_zero_broken(files):
    def f(r):
        e = graph(r, "D1821")["values"]["raw|mu=mt"]["0"]
        e["re"] = "1.000000000000000000000000000000000000000000000e-40"
    edit_results(files, f)


def inj_transport(files):
    edit_results(files, lambda r: shift(graph(r, "D5119")["values"]["exp|mu2=1"]["0"], "im", 50))


def inj_transport_eps1(files):
    edit_results(files, lambda r: shift(graph(r, "D0722")["eps1_beyond_science_orders"]["raw|mu2=1"], "re", 50))


def inj_transport_qqbar(files):
    edit_results(files, lambda r: shift(graph(r, "D370")["values"]["raw|mu=mt"]["-1"], "re", 50))


def inj_missing_graph(files):
    edit_results(files, lambda r: r["graphs"].pop())


def inj_duplicate_graph(files):
    edit_results(files, lambda r: r["graphs"].__setitem__(-1, json.loads(json.dumps(r["graphs"][2]))))


def inj_cell_swap(files):
    def f(r):
        for g in r["graphs"]:
            if g["key"]["cell"].startswith("qqbar"):
                g["key"]["cell"] = "gg-two_loop_born-0"
                return
    edit_results(files, f)


def inj_sister_overlap(files):
    def f(r):
        g = graph(r, "D2900")
        g["key"]["stable_id"], g["key"]["cell"] = SISTER_KEYS[0][0], SISTER_KEYS[0][1]
    edit_results(files, f)


def inj_internal_duplicate_value(files):
    def f(r):
        src = graph(r, "D2802")["values"]["raw|mu=mt"]["0"]
        graph(r, "D5640")["values"]["raw|mu=mt"]["0"]["re"] = src["re"]
    edit_results(files, f)


def inj_overlap_census(files):
    edit_results(files, lambda r: r["zero_overlap"].__setitem__("value_overlaps_25_digits", 1))


def inj_missing_label(files):
    edit_results(files, lambda r: r.__setitem__("standing_labels", r["standing_labels"][:-1]))


def inj_graph_label(files):
    def f(r):
        r["graphs"][7]["labels"] = r["graphs"][7]["labels"][1:]
    edit_results(files, f)


def inj_additional_dropped(files):
    edit_results(files, lambda r: graph(r, "D1830").__setitem__("additional_labels", graph(r, "D1830")["additional_labels"][:1]))


def inj_additional_altered(files):
    def f(r):
        g = graph(r, "D3643")
        g["additional_labels"][0] = g["additional_labels"][0].replace("7.344e-40", "7.344e-41")
    edit_results(files, f)


def inj_readme_label(files):
    edit_readme(files, STANDING_LABELS[4], "(label removed)")


def inj_readme_additional(files):
    edit_readme(files, ADDITIONAL_LABELS["D665"][1], "(label removed)", after="#### D665")


def inj_readme_scope(files):
    files["README.md"] = files["README.md"].replace(SCOPE_NOTE.encode("utf-8"), b"(scope note removed)")
    resign(files)


def inj_credit(files):
    t = files["README.md"].replace(ADJUDICATOR.encode(), b"another reviewer")
    files["README.md"] = t
    resign(files)


def inj_initial_credit(files):
    edit_results(files, lambda r: r.__setitem__("initial_independent_reviewer_model", "unknown"))


def inj_producer_credit(files):
    edit_results(files, lambda r: r.__setitem__("producer_model", "unknown"))


def inj_initial_verdict(files):
    edit_results(files, lambda r: r.__setitem__("initial_review_verdict", "PASS"))


def inj_verdict(files):
    edit_results(files, lambda r: r.__setitem__("verdict", "PASS"))


def inj_eps_m5(files):
    def f(r):
        e = graph(r, "D0734")["vanishing_orders_m8_to_m5"]["raw|mu=mt"]["-5"]
        e["re"] = format(D(e["u_abs_35d"]) * 3, ".45e")
    edit_results(files, f)


def inj_science_order_missing(files):
    edit_results(files, lambda r: graph(r, "D185")["values"]["exp|mu=mt"].pop("-4"))


def inj_eps1_dropped(files):
    edit_results(files, lambda r: graph(r, "D197").__setitem__("eps1_beyond_science_orders", None))


def inj_schema(files):
    edit_results(files, lambda r: r.__setitem__("schema", PREFIX + "/results/v0"))


def inj_finding(files):
    edit_results(files, lambda r: r["findings"].pop(FINDING_KEYS[3]))


def inj_d2783(files):
    def f(r):
        r["findings"][FINDING_KEYS[0]]["D2783_finite_real_details"][0]["pull"] = 1.2
    edit_results(files, f)


def inj_qqbar_cal(files):
    edit_results(files, lambda r: r["findings"][FINDING_KEYS[1]]["calibrators"].pop("D390"))


def inj_c2_rerun(files):
    def f(r):
        graph(r, "D1830")["exporter_numerator_checks"].pop("independent_fresh_rerun")
        r["findings"][FINDING_KEYS[2]]["D1830_fresh_rerun_C2"] = None
    edit_results(files, f)


def inj_c2_changed(files):
    edit_results(files, lambda r: graph(r, "D0722")["exporter_numerator_checks"].__setitem__("C2_max_scaled_error", 9.0e-14))


def inj_half_ulp(files):
    edit_results(files, lambda r: graph(r, "D3643")["independent_review"].__setitem__("components_beyond_half_ulp_at_150_digits", 4))


def inj_census(files):
    edit_results(files, lambda r: r["findings"][FINDING_KEYS[4]]["qqbar_graphs_in_census_listings"].pop())


def inj_scope(files):
    edit_results(files, lambda r: r["findings"][FINDING_KEYS[5]].__setitem__("crossed_chart_graphs_open", 0))


def inj_counts(files):
    idn = json.loads(files["identity.json"])
    idn["dashboard_counts"]["after"]["total_complete"] = 2419
    files["identity.json"] = dump(idn)
    resign(files)


def inj_hygiene_tag(files):
    edit_readme(files, "GPT 6.3 Astra", "GPT 6.3 Astra (astra" "-v36)")


def inj_hygiene_path(files):
    edit_results(files, lambda r: r.__setitem__("point", r["point"] + " (see /" "shared/x)"))


def inj_input_pin(files):
    man = json.loads(files["manifest.json"])
    k = sorted(man["inputs_sha256"])[0]
    man["inputs_sha256"][k] = "0" * 64
    files["manifest.json"] = dump(man)
    if "MANIFEST.sha256" in files:
        files["MANIFEST.sha256"] = "".join("%s  %s\n" % (sha(files[p]), p) for p in sorted(FILES)).encode()


INJECTS = {
    "manifest_tamper": (inj_manifest, "README.md changed without re-pinning"),
    "value_tamper": (inj_value, "last digit of one Re changed, MANIFEST re-pinned, value digests not"),
    "value_tamper_resigned": (inj_value_resigned, "last digit of one D665 Im changed and every digest re-pinned (producer digests pinned in the verifier)"),
    "u_abs_minus_1ulp": (inj_u_minus_1ulp, "printed u_abs of D2802 raw|mu=mt eps^-4 lowered by one unit in the last place"),
    "zero_floor_breach": (inj_zero_floor, "numerical zero moved to twice its allowance"),
    "zero_flag_flip": (inj_zero_flag, "numerical_zero flag cleared on a numerical zero"),
    "zero_flag_set": (inj_zero_flag_set, "numerical_zero flag set on the nonzero D3661 exp|mu=mt eps^0 entry"),
    "exact_zero_broken": (inj_exact_zero_broken, "algebraic zero D1821 given a nonzero eps^0 component"),
    "chart_transport_break": (inj_transport, "D5119 exp|mu2=1 eps^0 Im shifted by 50 u_abs, all digests re-pinned"),
    "eps1_transport_break": (inj_transport_eps1, "D0722 raw|mu2=1 eps^1 Re shifted by 50 u_abs"),
    "qqbar_transport_break": (inj_transport_qqbar, "D370 raw|mu=mt eps^-1 Re shifted by 50 u_abs"),
    "missing_graph": (inj_missing_graph, "last graph removed"),
    "duplicate_graph": (inj_duplicate_graph, "last graph replaced by a copy of the third"),
    "cell_count_swap": (inj_cell_swap, "one qqbar graph relabelled as gg (18 + 4)"),
    "sister_package_overlap": (inj_sister_overlap, "D2900 rekeyed to a graph released by the final-nine package"),
    "internal_duplicate_value": (inj_internal_duplicate_value, "D5640 raw|mu=mt eps^0 Re replaced by the D2802 value"),
    "overlap_census_altered": (inj_overlap_census, "recorded overlap census set to one overlap"),
    "missing_standing_label": (inj_missing_label, "eighth standing label removed from results.json"),
    "graph_label_dropped": (inj_graph_label, "one graph drops its first standing label"),
    "additional_label_dropped": (inj_additional_dropped, "D1830 drops its exporter C2 label"),
    "additional_label_altered": (inj_additional_altered, "D3643 half-ULP label bound changed to 7.344e-41"),
    "readme_label_missing": (inj_readme_label, "fifth standing label removed from README.md"),
    "readme_additional_label_missing": (inj_readme_additional, "census label removed from the README section of D665"),
    "readme_scope_note_missing": (inj_readme_scope, "concurrent-release scope note removed from README.md"),
    "adjudicator_credit_missing": (inj_credit, "adjudicating reviewer credit removed from README.md"),
    "initial_reviewer_credit_changed": (inj_initial_credit, "initial reviewer credit changed in results.json"),
    "producer_credit_changed": (inj_producer_credit, "producer credit changed in results.json"),
    "initial_verdict_hidden": (inj_initial_verdict, "initial review verdict FAIL replaced by PASS"),
    "verdict_changed": (inj_verdict, "adjudicated verdict changed to PASS in results.json"),
    "eps_m5_breach": (inj_eps_m5, "eps^-5 Re of D0734 set to three times its allowance"),
    "science_order_missing": (inj_science_order_missing, "eps^-4 removed from one chart of D185"),
    "eps1_dropped": (inj_eps1_dropped, "D197 supplementary eps^1 set to null"),
    "bad_schema": (inj_schema, "results.json schema version changed"),
    "finding_dropped": (inj_finding, "finding (d) removed from results.json"),
    "d2783_pull_altered": (inj_d2783, "D2783 raw|mu=mt pull raised to 1.2 in finding (a)"),
    "qqbar_calibrator_dropped": (inj_qqbar_cal, "calibrator D390 removed from finding (b)"),
    "d1830_rerun_hidden": (inj_c2_rerun, "D1830 fresh exporter rerun record removed"),
    "c2_value_changed": (inj_c2_changed, "D0722 exporter C2 value rounded to 9.0e-14"),
    "half_ulp_count_changed": (inj_half_ulp, "D3643 half-ULP component count changed from 8 to 4"),
    "census_graph_dropped": (inj_census, "one qqbar census-listing graph removed from finding (e)"),
    "scope_altered": (inj_scope, "finding (f) claims no crossed-chart graph remains open"),
    "recount_altered": (inj_counts, "identity.json post-release total changed to 2,419"),
    "internal_tag_leak": (inj_hygiene_tag, "internal reviewer task tag inserted into README.md"),
    "local_path_leak": (inj_hygiene_path, "local filesystem path inserted into results.json"),
    "input_pin_altered": (inj_input_pin, "one input pin in manifest.json zeroed, MANIFEST re-pinned"),
}


def run_control(mode, base, write_mode=False):
    files = dict(base)
    INJECTS[mode][0](files)
    _, failed = run_checks(files, write_mode=write_mode, control=True)
    return failed


def controls(base, write_mode=False):
    out = []
    for mode in INJECTS:
        failed = run_control(mode, base, write_mode)
        out.append({"mode": mode, "mutation": INJECTS[mode][1], "detected": bool(failed),
                    "caught_by": [n for n, _ in failed]})
    return out


def summary(results, ncs):
    r = json.loads(load_files()["results.json"])
    return {
        "schema": SCHEMAS["verification_summary.json"],
        "package": PACKAGE,
        "verifier": "verify.py (Python 3 standard library only, offline, writes nothing unless --write-summary)",
        "scope": "22 n_l^0 graphs (17 gg-two_loop_born-0 + 5 qqbar-two_loop_born-0) of family M8fe7e9b8b1, chart FamId, batch A tops with at most 4-line masters, archived 500 GeV point, key (stable_id, cell), 4 charts x eps^-4..eps^0 (440 science entries) + eps^-8..eps^-5 (352) + eps^1 (88, supplementary)",
        "producer_model": PRODUCER,
        "initial_independent_reviewer_model": INITIAL_REVIEWER,
        "initial_review_verdict": INITIAL_VERDICT,
        "adjudicating_reviewer_model": ADJUDICATOR,
        "verdict": VERDICT,
        "dispositions": {"release-with-label": N_GRAPHS, "release": 0, "withhold": 0},
        "post_dashboard_counts": [COUNTS["after"]["total_complete"], COUNTS["after"]["total_graphs"]],
        "standing_labels": STANDING_LABELS,
        "label_rule": LABEL_RULE,
        "additional_labels_by_graph": ADDITIONAL_LABELS,
        "concurrent_release_scope_note": SCOPE_NOTE,
        "findings": r["findings"],
        "checks": results,
        "negative_controls": ncs,
    }


def main(argv):
    if "--list-injects" in argv:
        for k, (_, d) in INJECTS.items():
            print("%-34s %s" % (k, d))
        return 0
    getcontext().prec = PREC
    base = load_files()
    if "--inject" in argv:
        i = argv.index("--inject")
        mode = argv[i + 1] if i + 1 < len(argv) else ""
        if mode == "all":
            bad = 0
            for nc in controls(base):
                ok = nc["detected"]
                bad += not ok
                print("INJECT %-34s %s  caught by: %s" % (nc["mode"], "DETECTED (FAIL as required)" if ok else "NOT DETECTED",
                                                          ", ".join(nc["caught_by"]) or "-"))
            print("ALL %d NEGATIVE CONTROLS DETECTED" % len(INJECTS) if not bad else "%d NEGATIVE CONTROLS NOT DETECTED" % bad)
            return 0 if not bad else 1
        if mode not in INJECTS:
            print("unknown inject mode %r; use --list-injects" % mode, file=sys.stderr)
            return 2
        failed = run_control(mode, base)
        for name, fails in failed:
            for f in fails[:3]:
                print("FAIL [%s] %s" % (name, f))
        if failed:
            print("VERIFICATION FAILED under --inject %s (%s): %d check(s) failed -- negative control detected" % (
                mode, INJECTS[mode][1], len(failed)))
            return 1
        print("INJECT %s NOT DETECTED: verification passed on tampered data" % mode)
        return 0
    write = "--write-summary" in argv
    results, failed = run_checks(base, write_mode=write)
    ncs = controls(base, write)
    undetected = [n["mode"] for n in ncs if not n["detected"]]
    for name, res in results.items():
        print("%-28s %s  compared=%d" % (name, "PASS" if res["pass"] else "FAIL", res["compared"]))
    ts = results.get("zero_overlap", {}).get("measured", {}).get("tree_scan")
    if ts is not None:
        print("zero_overlap tree scan: %s" % (json.dumps(ts, sort_keys=True) if isinstance(ts, dict) else ts))
    for name, fails in failed:
        for f in fails[:10]:
            print("FAIL [%s] %s" % (name, f))
    print("negative controls: %d/%d detected" % (len(ncs) - len(undetected), len(ncs)))
    if failed or undetected:
        print("VERIFICATION FAILED")
        return 1
    if write:
        (HERE / "verification_summary.json").write_bytes(dump(summary(results, ncs)))
        print("wrote verification_summary.json")
        return 0
    print("ALL CHECKS PASSED: 22 graphs (17 gg + 5 qqbar), 8 standing labels + per-graph additional labels, %d negative controls detected" % len(ncs))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
