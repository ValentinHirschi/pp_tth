#!/usr/bin/env python3
"""Offline verifier for benchmarks/m8fe7e9b8b1-batchA-crossed17 (Python 3 standard library only).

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
PACKAGE = "benchmarks/m8fe7e9b8b1-batchA-crossed17"
PREFIX = "m8fe7e9b8b1-batchA-crossed17"
# the two FamId packages of batch A; their presence marks an in-tree run
FAMID_PACKAGES = ["m8fe7e9b8b1-batchA-22graphs", "m8fe7e9b8b1-batchA-final9-famid"]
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
CELLS = {"gg-two_loop_born-0": 13, "qqbar-two_loop_born-0": 4}
N_GRAPHS = 17
CHART = "FamHeavy"
PERM = [0, 1, 3, 2]
FAMILY = "M8fe7e9b8b1"
PRODUCER = "Claude Opus 5.5"
REVIEWER = "Gemini 4 Neon"
VERDICT = "PASS-WITH-FINDINGS"
BANKS = ["FamHeavy", "FamBeam", "FamBeamHeavy"]
MT_NUM, MT_DEN = 3048725841497293, 17592186044416           # binary64(173.3) GeV, exact
GAMMA_E_50 = "0.57721566490153286060651209008240243104215933593992"
OVERLAP_DIGITS = 25
STANDING_LABELS = [
    "Individual gauge-dependent two-loop n_l^0 graph in Feynman gauge (D_s = D = 4 - 2 eps, 't Hooft-Veltman) evaluated in the FamHeavy crossed chart (perm [0,1,3,2], swapping p3 <-> p4). No amplitude, cell sum, chart completion, or Batch A completion claim (certifies 17 of 35 crossed Batch A graphs: 17/19 FamHeavy; 2 FamHeavy top-238, 11 FamBeam, and 5 FamBeamHeavy graphs remain unharvested; total Batch A coverage with FamId 31 is 48/66).",
    "Archived 500 GeV phase-space point only with m_t = binary64(173.3) GeV. Bare, unaveraged signed complex twice Born interference (2 sum_{spins,colours} B^* M_G) in inverse square GeV with unit couplings (g_s = y_t = 1).",
    "Four chart conventions: raw|mu=mt, hv|mu=mt (exponential e^{eps gamma_E}-per-loop measure at mu=m_t), raw|mu=1 (mu^2 = 1 GeV^2), and hv|mu=1 (exponential measure at mu^2 = 1 GeV^2). Science orders are eps^-4..eps^0; eps^-8..-5 test vanishing high poles; eps^1 is supplementary.",
    "Empirical absolute allowances u_abs include 10x the master aliasing estimate and exclude upstream binary64 kinematic rounding. Printed digits beyond stated u_abs carry no precision claim. Numerical zeros indicate consistency with zero within u_abs; none of the 17 harvested FamHeavy graphs is an algebraic zero.",
    "All 3 crossed <=4-line master banks (FamHeavy, FamBeam, FamBeamHeavy; 87 masters per chart) in the pinned producer master bank masters_m8fe7_le4_crossed_hp.json are independently certified with 0 mismatches across 90,828 A_le4 entries recomputed by an independent solver that does not reuse the producer's compiled modular IBP engine and 0 shortfalls (even at 1x allowance) across 66 chart-masters verified by 704-bit C/MPFR Taylor ODE + 448-bit C/MPFR Frobenius extraction. Producer's FamBeam 47.9d (4/60 crossing-invariant masters: i = 31, 63, 68, 69) is definitively proven to be N=20 r=1/1024 Fourier aliasing (jumping to 70.15-70.76d vs the Stage 1 FamId bank at N=18, r=1/32768) and sits inside <= 0.0316 of combined uncertainty.",
    "Single-implementation numerator disclosure: fresh independent exporter spot checks (D5521, D5493, D706, D659) reproduce identical exact rational numerator requests with C1 = 0 and max C2 = 9.891e-15 <= 1e-13, but execute the repository's single numerator exporter codebase (no independent second numerator implementation exists). All 6 FamHeavy reduction tables (36,244 terms) and all 17 graph linear combinations (5,916 coefficients) are independently verified with 0 mismatches by a clean-room unpruned C++17 GF(p) solver that does not reuse the producer's compiled modular IBP engine.",
    "At 150 decimal digits, 18 numerical-zero components across 9 graphs (D3653, D1274, D363, D3654, D3025, D2735, D5374, D5493, D659) exceed 0.5 ULP relative to producer 100-digit prints due to deep cancellation in numerical zeros; all 18 lie at <= 8.453e-49 of stated u_abs, and exact 100-digit replay reproduces all 896 nonzero printed strings verbatim (0 mismatches) and all 464 zero strings as exact decimal 0.",
    "Zero published value overlaps across 3,933 files scanned in benchmarks/ (1,139 .gz opened); stable IDs appear only in non-value census/routing/membership fixtures (gg-factorized-top-current, gg-single-heavy-open-current, qqbar-heavy-bubble-chains)."
]
LABEL_RULE = "Every graph inherits all 8 standing labels plus its per-graph additional_labels. All 17 harvested FamHeavy graphs are cleared for release-with-label using verbatim producer values from the pinned producer results file results_m8fe7_batchA_crossed35.json, and all 3 crossed <=4-line master banks in the pinned producer master bank masters_m8fe7_le4_crossed_hp.json are certified-with-label."
SCOPE_NOTE = "Scope note: this package publishes the 17 harvested FamHeavy graphs only. The other 18 crossed-chart batch A graphs of M8fe7e9b8b1 (FamHeavy top-238 D2992 and D3032; FamBeam D1848, D1859, D0790, D0810, D297, D308, D3317, D3161, D3164, D3179, D3182; FamBeamHeavy D3289, D3252, D3292, D3256, D3296) remain open and are in active production. With the 31 FamId graphs of benchmarks/m8fe7e9b8b1-batchA-22graphs and benchmarks/m8fe7e9b8b1-batchA-final9-famid, 48 of the 66 batch A graphs are public; 48 of the 140 n_l^0 graphs of M8fe7e9b8b1 are public and 92 remain open."
ADDITIONAL_LABELS = {
    "D2782": [
        "Stable id appears only in non-value route/membership fixtures of gg-factorized-top-current and gg-single-heavy-open-current (0 published value overlap across benchmarks/)."
    ],
    "D5401": [
        "Stable id appears only in non-value route/membership fixtures of gg-factorized-top-current and gg-single-heavy-open-current (0 published value overlap across benchmarks/)."
    ],
    "D5521": [
        "Fresh independent exporter rerun verified identical exact numerator requests (63 words), C1 = 0, C2 = 9.891e-15 <= 1e-13.",
        "Stable id appears only in non-value route/membership fixtures of gg-factorized-top-current and gg-single-heavy-open-current (0 published value overlap across benchmarks/)."
    ],
    "D706": [
        "Fresh independent exporter rerun verified identical exact numerator requests (63 words), C1 = 0, C2 = 2.943e-15 <= 1e-13.",
        "Stable id appears in non-value census/routing listings of qqbar-heavy-bubble-chains (0 published value overlap across benchmarks/)."
    ],
    "D1265": [
        "Stable id appears only in non-value route/membership fixtures of gg-factorized-top-current and gg-single-heavy-open-current (0 published value overlap across benchmarks/)."
    ],
    "D354": [
        "Stable id appears in non-value census/routing listings of qqbar-heavy-bubble-chains (0 published value overlap across benchmarks/)."
    ],
    "D3653": [
        "Contains 2 numerical-zero component(s) exceeding 0.5 ULP between 100-digit print and 150-digit recomputation; all <= 8.453e-49 of stated u_abs and exact under 100-digit replay.",
        "Stable id appears only in non-value route/membership fixtures of gg-factorized-top-current and gg-single-heavy-open-current (0 published value overlap across benchmarks/)."
    ],
    "D1274": [
        "Directly tested under true -i0 upper-half-plane 704-bit C/MPFR ODE branch flip (NC1 caught loudly: max_rel_shift=14.937203, max_diff/u_abs=5.054e+45).",
        "Contains 2 numerical-zero component(s) exceeding 0.5 ULP between 100-digit print and 150-digit recomputation; all <= 8.453e-49 of stated u_abs and exact under 100-digit replay.",
        "Stable id appears only in non-value route/membership fixtures of gg-factorized-top-current and gg-single-heavy-open-current (0 published value overlap across benchmarks/)."
    ],
    "D363": [
        "Directly tested under true -i0 upper-half-plane 704-bit C/MPFR ODE branch flip (NC1 caught loudly: max_rel_shift=9.360873, max_diff/u_abs=7.285e+45).",
        "Contains 1 numerical-zero component(s) exceeding 0.5 ULP between 100-digit print and 150-digit recomputation; all <= 8.453e-49 of stated u_abs and exact under 100-digit replay.",
        "Stable id appears in non-value census/routing listings of qqbar-heavy-bubble-chains (0 published value overlap across benchmarks/)."
    ],
    "D3654": [
        "Directly tested under true -i0 upper-half-plane 704-bit C/MPFR ODE branch flip (NC1 caught loudly: max_rel_shift=24.908791, max_diff/u_abs=2.203e+46).",
        "Contains 6 numerical-zero component(s) exceeding 0.5 ULP between 100-digit print and 150-digit recomputation; all <= 8.453e-49 of stated u_abs and exact under 100-digit replay.",
        "Stable id appears only in non-value route/membership fixtures of gg-factorized-top-current and gg-single-heavy-open-current (0 published value overlap across benchmarks/)."
    ],
    "D2988": [
        "Purely real within u_abs across all science orders (Im = 0 within allowance; NC1 branch-flip discrimination verified on cut-sensitive h229 graphs D1274, D363, D3654).",
        "Stable id appears only in non-value route/membership fixtures of gg-factorized-top-current and gg-single-heavy-open-current (0 published value overlap across benchmarks/)."
    ],
    "D3028": [
        "Purely real within u_abs across all science orders (Im = 0 within allowance; NC1 branch-flip discrimination verified on cut-sensitive h229 graphs D1274, D363, D3654).",
        "Stable id appears only in non-value route/membership fixtures of gg-factorized-top-current and gg-single-heavy-open-current (0 published value overlap across benchmarks/)."
    ],
    "D3025": [
        "Contains 1 numerical-zero component(s) exceeding 0.5 ULP between 100-digit print and 150-digit recomputation; all <= 8.453e-49 of stated u_abs and exact under 100-digit replay.",
        "Stable id appears only in non-value route/membership fixtures of gg-factorized-top-current and gg-single-heavy-open-current (0 published value overlap across benchmarks/)."
    ],
    "D2735": [
        "Contains 2 numerical-zero component(s) exceeding 0.5 ULP between 100-digit print and 150-digit recomputation; all <= 8.453e-49 of stated u_abs and exact under 100-digit replay.",
        "Stable id appears only in non-value route/membership fixtures of gg-factorized-top-current and gg-single-heavy-open-current (0 published value overlap across benchmarks/)."
    ],
    "D5374": [
        "Contains 2 numerical-zero component(s) exceeding 0.5 ULP between 100-digit print and 150-digit recomputation; all <= 8.453e-49 of stated u_abs and exact under 100-digit replay.",
        "Stable id appears only in non-value route/membership fixtures of gg-factorized-top-current and gg-single-heavy-open-current (0 published value overlap across benchmarks/)."
    ],
    "D5493": [
        "Fresh independent exporter rerun verified identical exact numerator requests (263 words), C1 = 0, C2 = 2.243e-15 <= 1e-13.",
        "Contains 1 numerical-zero component(s) exceeding 0.5 ULP between 100-digit print and 150-digit recomputation; all <= 8.453e-49 of stated u_abs and exact under 100-digit replay.",
        "Stable id appears only in non-value route/membership fixtures of gg-factorized-top-current and gg-single-heavy-open-current (0 published value overlap across benchmarks/)."
    ],
    "D659": [
        "Fresh independent exporter rerun verified identical exact numerator requests (263 words), C1 = 0, C2 = 8.578e-16 <= 1e-13.",
        "Contains 1 numerical-zero component(s) exceeding 0.5 ULP between 100-digit print and 150-digit recomputation; all <= 8.453e-49 of stated u_abs and exact under 100-digit replay.",
        "Stable id appears in non-value census/routing listings of qqbar-heavy-bubble-chains (0 published value overlap across benchmarks/)."
    ]
}
STABLE_IDS = {
    "D2782": ("f1f3925e1229c6f74287e65b15cea62a", "gg-two_loop_born-0"),
    "D5401": ("1be31f3189dc9ee3987fccfd9535ab18", "gg-two_loop_born-0"),
    "D5521": ("6e2327d31efc5ad9bcfdca7927f02f3a", "gg-two_loop_born-0"),
    "D706": ("df81138ff4887f81d0604e01aecad028", "qqbar-two_loop_born-0"),
    "D1265": ("26e7042efd035b1c47b67d75eac32a17", "gg-two_loop_born-0"),
    "D354": ("48150c150a428766dc513532e21fa1dd", "qqbar-two_loop_born-0"),
    "D3653": ("756e301b96f4b235afc45efa456dfc20", "gg-two_loop_born-0"),
    "D1274": ("e299e8b5e064c5402bc9dce62d37254f", "gg-two_loop_born-0"),
    "D363": ("f23f2225692afe8a433f57b163abd7b5", "qqbar-two_loop_born-0"),
    "D3654": ("f5c0b06f2ef9642d4416f8d92dbf42ac", "gg-two_loop_born-0"),
    "D2988": ("e8684caa3f396ee0a21c6ad358fd4c0d", "gg-two_loop_born-0"),
    "D3028": ("c0ed4906f40eb59e99b727ca8bc8a7bf", "gg-two_loop_born-0"),
    "D3025": ("fe75820a3dbd62f4c88fd264fae36459", "gg-two_loop_born-0"),
    "D2735": ("9e2336ee0de6cefb18eef67f9f079752", "gg-two_loop_born-0"),
    "D5374": ("1a4ae7df2c770bc5d9e6dae91ab633ae", "gg-two_loop_born-0"),
    "D5493": ("0d5fcfe929e8095171c49ce8385f3bca", "gg-two_loop_born-0"),
    "D659": ("66d232f8c21ced6d12091e965db696fc", "qqbar-two_loop_born-0"),
}
TOPS = {"D2782": [4, 212], "D5401": [4, 212], "D5521": [4, 212], "D706": [4, 212], "D1265": [5, 213], "D354": [5, 213], "D3653": [5, 213], "D1274": [5, 229], "D363": [5, 229], "D3654": [5, 229], "D2988": [5, 230], "D3028": [5, 230], "D3025": [5, 214], "D2735": [5, 244], "D5374": [5, 244], "D5493": [5, 244], "D659": [5, 244]}
PURELY_REAL = ["D2988", "D3028"]
C2 = {
    "D2782": 2.6659609085358657e-15,
    "D5401": 3.238779295171442e-15,
    "D5521": 9.891082079993648e-15,
    "D706": 2.942515259624162e-15,
    "D1265": 1.2555949151844525e-15,
    "D354": 5.398691718934538e-16,
    "D3653": 4.222009761761741e-15,
    "D1274": 1.7573391061655002e-15,
    "D363": 6.182328845196196e-16,
    "D3654": 7.923573275149244e-15,
    "D2988": 1.411363038877932e-15,
    "D3028": 2.4587022113765097e-15,
    "D3025": 1.9458841296770423e-15,
    "D2735": 3.4043337581923365e-16,
    "D5374": 1.459663204195937e-15,
    "D5493": 2.243144381356968e-15,
    "D659": 8.577518927441411e-16
}
C2_RERUN = {
    "D5521": 9.891082079993648e-15,
    "D5493": 2.243144381356968e-15,
    "D706": 2.942515259624162e-15,
    "D659": 8.577518927441411e-16
}
HALF_ULP = {"D3653": 2, "D1274": 2, "D363": 1, "D3654": 6, "D3025": 1, "D2735": 2, "D5374": 2, "D5493": 1, "D659": 1}
HALF_ULP_BOUND = D("8.453e-49")
CENSUS = ["D2782", "D5401", "D5521", "D706", "D1265", "D354", "D3653", "D1274", "D363", "D3654", "D2988", "D3028", "D3025", "D2735", "D5374", "D5493", "D659"]
CROSSED_OPEN = {"FamHeavy": ["D2992", "D3032"], "FamBeam": ["D1848", "D1859", "D0790", "D0810", "D297", "D308", "D3317", "D3161", "D3164", "D3179", "D3182"], "FamBeamHeavy": ["D3289", "D3252", "D3292", "D3256", "D3296"]}
FAMBEAM_RESOLVED = {"68": 70.153, "31": 70.472, "63": 70.5, "69": 70.762}
NC1_SHIFTS = {"D1274": 14.937203, "D363": 9.360873, "D3654": 24.908791}
PARTNERS = {
    "D363": [
        "D370",
        "1a770237fde102ae970480b97a951131",
        "benchmarks/m8fe7e9b8b1-batchA-22graphs"
    ],
    "D1274": [
        "D1281",
        "f8a3e59416fb47dcc0170c298e22b31b",
        "benchmarks/m8fe7e9b8b1-batchA-final9-famid"
    ],
    "D1265": [
        "D1255",
        "43b4574d9b9537f8aedc5ae469a01f77",
        "benchmarks/m8fe7e9b8b1-batchA-final9-famid"
    ],
    "D354": [
        "D344",
        "372776e6b6c34852b244134b376cfda5",
        "benchmarks/m8fe7e9b8b1-batchA-final9-famid"
    ]
}
COINCIDENCE_FILES = {
    "benchmarks/m8fe7e9b8b1-batchA-22graphs/results.json": [
        "D363"
    ],
    "benchmarks/m8fe7e9b8b1-batchA-final9-famid/results.json": [
        "D1265",
        "D1274",
        "D354"
    ]
}
FINDING_KEYS = [
    "a_crossed_chart_and_partial_batchA_scope",
    "b_crossed_master_banks_certified_and_FamBeam_aliasing_resolved",
    "c_reduction_tables_and_single_implementation_exporter",
    "d_150_digit_audit_transport_and_half_ulp_numerical_zeros",
    "e_purely_real_graphs_and_negative_controls",
    "f_census_listings_and_crossing_partner_identities",
    "g_review_parameter_refinements_and_process"
]
COUNTS = {"before": {"total_complete": 2420, "total_graphs": 4482, "gg-two_loop_born-0": [1526, 3313], "qqbar-two_loop_born-0": [364, 639]}, "after": {"total_complete": 2437, "total_graphs": 4482, "gg-two_loop_born-0": [1539, 3313], "qqbar-two_loop_born-0": [368, 639]}}
FAMID_KEYS = [
    [
        "00be68924160314e9968afc211d38d43",
        "gg-two_loop_born-0"
    ],
    [
        "04491bdcfb1acca871455ed0fa73220d",
        "gg-two_loop_born-0"
    ],
    [
        "08c1afb56ee50a6de6363e194f9e8c4a",
        "gg-two_loop_born-0"
    ],
    [
        "1a770237fde102ae970480b97a951131",
        "qqbar-two_loop_born-0"
    ],
    [
        "2c3f1ea7013ca00754dd8fbbf51c9d34",
        "gg-two_loop_born-0"
    ],
    [
        "36fcfad3610e7f8fc90f9dc9afc97afc",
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
        "43eb040d46806fb33597d610ec58ee3a",
        "qqbar-two_loop_born-0"
    ],
    [
        "55dac56fcc855f0f8a939b534a6c65d2",
        "qqbar-two_loop_born-0"
    ],
    [
        "5b406c7d5fbff2b5f2efc40f9371811c",
        "gg-two_loop_born-0"
    ],
    [
        "602cac75f1603c7e3462496a5a0384cb",
        "gg-two_loop_born-0"
    ],
    [
        "69d6a5e46f42aa61b751ae9b3f9325d2",
        "gg-two_loop_born-0"
    ],
    [
        "73002dc6d69710b103c1c15b13597d60",
        "qqbar-two_loop_born-0"
    ],
    [
        "7af5d401f19658bb040eb271b6ff71f4",
        "gg-two_loop_born-0"
    ],
    [
        "7f170aac7bc29e557ba5d7f02e9c9c74",
        "gg-two_loop_born-0"
    ],
    [
        "80c7e1a152ff2b59340efe8b42f5e100",
        "gg-two_loop_born-0"
    ],
    [
        "821399414838a721bdea02fb29dc17f8",
        "gg-two_loop_born-0"
    ],
    [
        "881265a91cad18b5cdd979e7d5f11a08",
        "gg-two_loop_born-0"
    ],
    [
        "92fe18e5d2db46126bd8f180520ff43f",
        "gg-two_loop_born-0"
    ],
    [
        "9b07fe8b7d14bf6a0a675bb86e13504b",
        "gg-two_loop_born-0"
    ],
    [
        "a6096d4770a41f93d5ebf2da51ab7434",
        "gg-two_loop_born-0"
    ],
    [
        "a804e0a8862e808365261a149230a586",
        "qqbar-two_loop_born-0"
    ],
    [
        "afdc671d077932f9c0822b7cfc760e12",
        "gg-two_loop_born-0"
    ],
    [
        "b027c4082dc5d441acf007f3e38433a4",
        "qqbar-two_loop_born-0"
    ],
    [
        "cd061fdad08ffb022634c986ada6de7f",
        "gg-two_loop_born-0"
    ],
    [
        "ceda5475c88a4d631a0f0ad399ea7ffc",
        "gg-two_loop_born-0"
    ],
    [
        "d4a8b8d41bdc8cb37884903945aa38ce",
        "qqbar-two_loop_born-0"
    ],
    [
        "e254016a304c10f1e15d29e21b751240",
        "gg-two_loop_born-0"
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
    "f1f3925e1229c6f74287e65b15cea62a|gg-two_loop_born-0": "2f92b1f5753091525ef417b303fc5b55b8750051a3a421e4c938f83d28eb0c39",
    "1be31f3189dc9ee3987fccfd9535ab18|gg-two_loop_born-0": "7568553c5239d8ae013b7d3bd96a0524775175d639f928bf9428a4363990352f",
    "6e2327d31efc5ad9bcfdca7927f02f3a|gg-two_loop_born-0": "0538d9c91c330c8cb65be8591c07e82ed5eb97c5bbbeca84ee894750bba79ef0",
    "df81138ff4887f81d0604e01aecad028|qqbar-two_loop_born-0": "6cd1985737e421088a6acdee9cd02a3bde9a3255ced531a78e951757acb6ee36",
    "26e7042efd035b1c47b67d75eac32a17|gg-two_loop_born-0": "bbe17ca05152c114cbb8c2d88b8da893a8df523347963be3fefb02b943190e40",
    "48150c150a428766dc513532e21fa1dd|qqbar-two_loop_born-0": "da26e58b2fc27f349432813d3e3d0875f1a9069d98fdca568e8622305e6dc49f",
    "756e301b96f4b235afc45efa456dfc20|gg-two_loop_born-0": "e754390ade5bc044f25f66bcfd3fd1f10e6e0d6a37dccd48eccce22d2bf99a2d",
    "e299e8b5e064c5402bc9dce62d37254f|gg-two_loop_born-0": "e350c82efab3b6dfe6dfdd533db3f406318e84b53c3044b9db60883eee600aa7",
    "f23f2225692afe8a433f57b163abd7b5|qqbar-two_loop_born-0": "feaba084b0db796a7ef7bf71df85fadebffe1f520c2ce71251e3cdfab5d62e7a",
    "f5c0b06f2ef9642d4416f8d92dbf42ac|gg-two_loop_born-0": "f83d23c5b86819f90971b3d719a2d9573d2977dac5557a47e82c513e3da7f35c",
    "e8684caa3f396ee0a21c6ad358fd4c0d|gg-two_loop_born-0": "948099e8bcb96b144f5b4654a2bf131eb5bd47d604c861d67a4049bd5f367714",
    "c0ed4906f40eb59e99b727ca8bc8a7bf|gg-two_loop_born-0": "0ba88d0ab3818dea766db95564c400649b9c506f21ed469515728b3ad1f4c123",
    "fe75820a3dbd62f4c88fd264fae36459|gg-two_loop_born-0": "9a9e026e25afcc49ebff892ba28dbf0fa5b6634e0558edf5566599ddf2524714",
    "9e2336ee0de6cefb18eef67f9f079752|gg-two_loop_born-0": "b1351d3ba3bbc5b3ff2f167b20ec4d5e43e5814547e3e530c68fe7be78508ec0",
    "1a4ae7df2c770bc5d9e6dae91ab633ae|gg-two_loop_born-0": "29aab0ddabddae9093fbf6d3eb3361945b86e0b8252b8d5c37897d6270660bb4",
    "0d5fcfe929e8095171c49ce8385f3bca|gg-two_loop_born-0": "be3cdb2f36c09d6c22239b39a9e318a3ddcbee0df5fab1664bdf6bf280353916",
    "66d232f8c21ced6d12091e965db696fc|qqbar-two_loop_born-0": "9e46eaeafd6e3b6fb18a13ab4e6284b88f4390311cb84eb92030721b0d6bfff7"
}
INPUT_PINS = {
    "producer_results": "ce58f0699721e59baa5057b5b365d421b31744d474cb1393c6fc683f99e03f70",
    "producer_masters_crossed": "ec9f1289b3dff671e7aef61fee378a9d0c1a1eb31f359501e06908ca2fca5853",
    "producer_milestone": "6c3c7d4ae9a7fca72a5050cb57ba3bd5d4a33ea0433d3d1c375b84e55fb52ef0",
    "review_milestone": "91a96c2b4602d8ea9852b5e0b4bc03ccd23b028840e9ab97579c810ce5dbc18b",
    "review_release": "0428b2b287e0e1effba49f4b68a58c0330f8ccffe62ba1e5389db489c209191d"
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
    "(?<![A-Za-z0-9_])(?:P|W|PROD|OUT|ASTRA|C3" "5|M8" "S1)" "/", "\\bC3" "5\\b", "\\bM8" "A1\\b", "(?i)\\bslu" "rm|\\bsba" "tch|\\bjob[_ ]?" "id", "(?i)task" "set")]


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
    need = ["schema", "package", "producer_model", "reviewer_model", "verdict", "dispositions", "master_bank_certification", "crossing", "family", "point", "m_t_GeV_exact", "quantity",
            "normalisation", "conventions", "uncertainty", "standing_labels", "label_rule", "additional_labels_by_graph",
            "scope_note", "public_text_transformations", "findings", "zero_overlap", "graphs"]
    for k in need:
        compared += 1
        if k not in r:
            fails.append("results.json lacks %s" % k)
    gneed = ["key", "display_name", "integral_family", "integral_chart", "lines", "top_mask", "exact_zero", "disposition",
             "labels", "additional_labels", "crossing", "purely_real_within_u", "values", "eps1_beyond_science_orders", "vanishing_orders_m8_to_m5",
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
                             "science_orders": "eps^-4..eps^0", "kept_orders": "eps^-8..eps^1 (eps^1 supplementary, present on all 17)"}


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
        compared += 1
        if g.get("crossing", {}).get("external_leg_perm") != PERM:
            fails.append("graph %s crossing perm %r" % (g["display_name"], g.get("crossing")))
        if g.get("integral_family") != FAMILY or g.get("integral_chart") != CHART:
            fails.append("graph %s family/chart %r/%r" % (g["display_name"], g.get("integral_family"), g.get("integral_chart")))
        if TOPS.get(g["display_name"]) != [g.get("lines"), g.get("top_mask")]:
            fails.append("graph %s top lines/mask %r/%r" % (g["display_name"], g.get("lines"), g.get("top_mask")))
        if g.get("exact_zero") is not False:
            fails.append("graph %s exact_zero flag %r" % (g["display_name"], g.get("exact_zero")))
        compared += 1
        if g.get("purely_real_within_u") is not (g["display_name"] in PURELY_REAL):
            fails.append("graph %s purely_real flag %r" % (g["display_name"], g.get("purely_real_within_u")))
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
    if pend != []:
        fails.append("pending packages %s (none expected at base revision)" % [p.get("package") for p in pend])
    compared += 1
    if (b["total_complete"], a["total_complete"], a["total_graphs"]) != (2420, 2437, 4482):
        fails.append("public two-loop recount %d -> %d / %d" % (b["total_complete"], a["total_complete"], a["total_graphs"]))
    fam = idn.get("family_census", {})
    compared += 1
    if (fam.get("public_before_this_package"), fam.get("this_package"), fam.get("public_after"), fam.get("open_after"),
            fam.get("dashboard_n_l0_graphs_of_family")) != (31, 17, 48, 92, 140):
        fails.append("family census %s" % fam)
    d = r.get("dispositions", {})
    compared += 1
    if d != {"release-with-label": N_GRAPHS, "release": 0, "withhold": 0}:
        fails.append("dispositions %s" % d)
    compared += 2
    if r.get("master_bank_certification") != {k: "certified-with-label" for k in BANKS}:
        fails.append("master bank certification %s" % r.get("master_bank_certification"))
    if r.get("crossing", {}).get("external_leg_perm") != PERM or r.get("crossing", {}).get("integral_chart") != CHART:
        fails.append("results.json crossing %s" % r.get("crossing"))
    for g in gs:
        compared += 1
        if g.get("disposition") != "release-with-label":
            fails.append("graph %s disposition %r" % (g["display_name"], g.get("disposition")))
    return fails, compared, {"graphs": len(gs), "per_cell": by_cell, "duplicates": len(keys) - len(set(keys)),
                             "public_two_loop_counts": "%d -> %d / %d (%.1f%%)" % (b["total_complete"], a["total_complete"], a["total_graphs"], 100.0 * a["total_complete"] / a["total_graphs"]),
                             "gg-two_loop_born-0": "%d -> %d / %d" % (b["gg-two_loop_born-0"][0], a["gg-two_loop_born-0"][0], a["gg-two_loop_born-0"][1]),
                             "qqbar-two_loop_born-0": "%d -> %d / %d" % (b["qqbar-two_loop_born-0"][0], a["qqbar-two_loop_born-0"][0], a["qqbar-two_loop_born-0"][1]),
                             "family_M8fe7e9b8b1_public": "31 -> 48 / 140 (92 open)"}


def c_labels(ctx):
    fails, compared = [], 0
    r = ctx.json("results.json")
    readme = ctx.files.get("README.md", b"").decode("utf-8")
    compared += 3
    if r.get("standing_labels") != STANDING_LABELS:
        fails.append("results.json standing_labels differ from the 8 pinned labels")
    if r.get("additional_labels_by_graph") != ADDITIONAL_LABELS:
        fails.append("results.json additional_labels_by_graph differ from the certification")
    if r.get("label_rule") != LABEL_RULE:
        fails.append("results.json label rule changed")
    for g in r["graphs"]:
        compared += 2
        if g.get("labels") != STANDING_LABELS:
            fails.append("graph %s does not carry all 8 standing labels" % g.get("display_name"))
        if g.get("additional_labels") != ADDITIONAL_LABELS.get(g.get("display_name")):
            fails.append("graph %s additional labels differ from the certification" % g.get("display_name"))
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
            if doc.get("scope_note") != SCOPE_NOTE:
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
        for who in (PRODUCER, REVIEWER, VERDICT, "certified-with-label"):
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
        if not labs:
            fails.append("README.md section %s: every graph carries additional labels" % gname)
    for k in FINDING_KEYS:
        compared += 1
        if ("(%s)" % k[0]) not in readme:
            fails.append("README.md lacks finding (%s)" % k[0])
    compared += 3
    if (r.get("producer_model"), r.get("reviewer_model"), r.get("verdict")) != (PRODUCER, REVIEWER, VERDICT):
        fails.append("results.json credits or verdict changed")
    return fails, compared, {"standing_labels": len(STANDING_LABELS),
                             "additional_labels": sum(len(v) for v in ADDITIONAL_LABELS.values()),
                             "graphs_with_additional_labels": sum(1 for v in ADDITIONAL_LABELS.values() if v),
                             "producer": PRODUCER, "reviewer": REVIEWER, "verdict": VERDICT,
                             "master_banks_certified_with_label": BANKS, "findings": len(FINDING_KEYS)}


def c_findings(ctx):
    fails, compared = [], 0
    r = ctx.json("results.json")
    f = r.get("findings", {})
    # (a) crossed chart and partial batch A scope
    a = f.get(FINDING_KEYS[0], {})
    compared += 4
    if (a.get("integral_chart"), a.get("external_leg_perm"), a.get("swap")) != (CHART, PERM, "p3 <-> p4"):
        fails.append("finding (a) crossing changed")
    if (a.get("covers_graphs"), a.get("famheavy_graphs"), a.get("crossed_chart_graphs"), a.get("batchA_graphs"),
            a.get("famid_graphs_public_before"), a.get("batchA_public_after"), a.get("crossed_open_count"),
            a.get("family_graphs"), a.get("family_public_after"), a.get("family_graphs_open_after")) != (17, 19, 35, 66, 31, 48, 18, 140, 48, 92):
        fails.append("finding (a) scope numbers changed")
    if a.get("crossed_open") != CROSSED_OPEN or sum(len(v) for v in CROSSED_OPEN.values()) != 18:
        fails.append("finding (a) open crossed graphs changed")
    if a.get("note") != SCOPE_NOTE:
        fails.append("finding (a) scope note changed")
    open_names = {n for v in CROSSED_OPEN.values() for n in v}
    compared += 1
    if open_names & set(STABLE_IDS):
        fails.append("finding (a) an open graph is also released here")
    # (b) crossed master banks
    b = f.get(FINDING_KEYS[1], {})
    compared += 6
    banks = b.get("banks", {})
    if sorted(banks) != sorted(BANKS) or any(v.get("disposition") != "certified-with-label" or v.get("masters") != 87 for v in banks.values()):
        fails.append("finding (b) bank dispositions changed")
    if [banks.get(k, {}).get("external_leg_perm") for k in BANKS] != [[0, 1, 3, 2], [1, 0, 2, 3], [1, 0, 3, 2]]:
        fails.append("finding (b) bank perms changed")
    if (b.get("independent_matrix_entries"), b.get("independent_matrix_mismatches"), b.get("ode_runs_704bit"),
            b.get("chart_masters_verified"), b.get("shortfalls_10x"), b.get("shortfalls_1x")) != (90828, 0, 137, 66, 0, 0):
        fails.append("finding (b) bank verification counts changed")
    if sum(v.get("A_le4_independent_solver", {}).get("comparisons", 0) for v in banks.values()) != 90828 or \
            any(v.get("A_le4_independent_solver", {}).get("mismatches") != 0 for v in banks.values()):
        fails.append("finding (b) per-bank matrix comparisons do not add up to 90,828 with 0 mismatches")
    if [banks.get(k, {}).get("ode_704bit", {}).get("distinct_masters_verified") for k in BANKS] != [29, 20, 17] or \
            any(v.get("ode_704bit", {}).get("shortfalls_1x") != 0 for v in banks.values()):
        fails.append("finding (b) per-bank ODE verification changed")
    fr = b.get("fambeam_47p9d_resolution", {})
    res = fr.get("independent_N18_r32768_digits_vs_stage1_FamId", {})
    if res != FAMBEAM_RESOLVED or not (70.15 <= min(res.values()) and max(res.values()) <= 70.77) or \
            sorted(fr.get("affected_masters", [])) != [31, 63, 68, 69] or not (fr.get("producer_max_diff_over_u_comb", 1) <= 0.0317):
        fails.append("finding (b) FamBeam 47.9-digit resolution changed")
    # (c) reduction tables and exporter
    c = f.get(FINDING_KEYS[2], {})
    compared += 5
    if (c.get("tables"), c.get("table_terms_checked"), c.get("table_mismatches"), c.get("graph_coefficients_checked"),
            c.get("graph_coefficient_mismatches")) != (6, 36244, 0, 5916, 0):
        fails.append("finding (c) table verification counts changed")
    pt = c.get("per_table", {})
    if sum(v.get("table_terms_checked", 0) for v in pt.values()) != 36244 or \
            sum(v.get("graph_coefficients_checked", 0) for v in pt.values()) != 5916 or \
            sorted(n for v in pt.values() for n in v.get("graphs", [])) != sorted(STABLE_IDS):
        fails.append("finding (c) per-table counts do not add up")
    rr = c.get("fresh_exporter_reruns", {})
    if {k: v.get("C2_worst_scaled_error") for k, v in rr.items()} != C2_RERUN or \
            any(v.get("C1_graph_failures") != 0 or v.get("requests_identical_to_producer") is not True for v in rr.values()) or \
            not (max(C2_RERUN.values()) <= 1e-13) or c.get("fresh_rerun_max_C2") != max(C2_RERUN.values()):
        fails.append("finding (c) fresh exporter reruns changed")
    if c.get("C2_max_scaled_error_by_graph") != C2:
        fails.append("finding (c) C2 values differ from the producer's exact values")
    if c.get("second_independent_numerator_code") is not False:
        fails.append("finding (c) must state that no second numerator code exists")
    for g in r["graphs"]:
        compared += 2
        ex = g.get("exporter_numerator_checks", {})
        if ex.get("C2_max_scaled_error") != C2.get(g["display_name"]) or ex.get("C1_mismatches") != 0 or not (ex.get("C2_max_scaled_error", 1) <= 1e-13):
            fails.append("graph %s exporter checks differ" % g["display_name"])
        rerun = ex.get("independent_fresh_rerun")
        if (rerun is None) != (g["display_name"] not in C2_RERUN) or \
                (rerun is not None and rerun.get("C2_worst_scaled_error") != C2_RERUN[g["display_name"]]):
            fails.append("graph %s fresh-rerun record differs" % g["display_name"])
    # (d) 150-digit audit and half-ULP components
    dd = f.get(FINDING_KEYS[3], {})
    compared += 5
    if dd.get("per_graph") != HALF_ULP or dd.get("half_ulp_components") != 18 or dd.get("half_ulp_graphs") != 9 or sum(HALF_ULP.values()) != 18:
        fails.append("finding (d) per-graph counts %r" % dd.get("per_graph"))
    if not (D(repr(dd.get("max_fraction_of_allowance", 1))) <= HALF_ULP_BOUND):
        fails.append("finding (d) maximum fraction above 8.453e-49")
    if (dd.get("replay_100_digit_strings"), dd.get("replay_100_digit_mismatches"), dd.get("replay_nonzero_strings"),
            dd.get("replay_zero_strings"), dd.get("shortfalls"), dd.get("violations")) != (1360, 0, 896, 464, 0, 0):
        fails.append("finding (d) replay, shortfall or violation counts changed")
    if (dd.get("rows_total"), dd.get("requested_rows"), dd.get("supplementary_eps1_rows"), dd.get("transport_checks"),
            dd.get("transport_violations"), dd.get("decimal_digits")) != (680, 612, 68, 2040, 0, 150):
        fails.append("finding (d) audit or transport counts changed")
    if not (dd.get("worst_transport", 1) < 1 and dd.get("worst_complex_error_over_allowance", 1) < 1):
        fails.append("finding (d) worst ratios not below the allowance")
    for g in r["graphs"]:
        compared += 1
        n = g.get("independent_review", {}).get("components_beyond_half_ulp_at_150_digits")
        if n != HALF_ULP.get(g["display_name"], 0):
            fails.append("graph %s carries %r half-ULP components" % (g["display_name"], n))
    # (e) purely real graphs and negative controls
    e = f.get(FINDING_KEYS[4], {})
    nc = e.get("negative_controls", {})
    compared += 4
    if e.get("purely_real_within_u") != PURELY_REAL:
        fails.append("finding (e) purely real graphs %r" % e.get("purely_real_within_u"))
    if nc.get("count") != 5 or nc.get("all_loud") is not True:
        fails.append("finding (e) negative controls not 5/5 loud")
    sh = {k: v.get("max_rel_shift") for k, v in nc.get("NC1_true_minus_i0_branch_flip", {}).get("graphs", {}).items()}
    if sh != NC1_SHIFTS or sorted(sh) != ["D1274", "D363", "D3654"] or not (min(sh.values()) > 9 and max(sh.values()) < 25):
        fails.append("finding (e) true -i0 branch flip record changed")
    if nc.get("NC4_u_abs_minus_one_unit", {}).get("strict_35d_flagged") != 680:
        fails.append("finding (e) NC4 count changed")
    with localcontext() as cx:
        cx.prec = PREC
        for g in r["graphs"]:
            if g["display_name"] not in PURELY_REAL:
                continue
            for ch in CHARTS:
                for o in SCIENCE:
                    en = g["values"][ch][str(o)]
                    compared += 1
                    if abs(D(en["im"])) > D(en["u_abs_35d"]):
                        fails.append("purely real graph %s %s eps^%d has |Im| above u_abs" % (g["display_name"], ch, o))
    # (f) census listings and crossing-partner identities
    ff = f.get(FINDING_KEYS[5], {})
    compared += 4
    if ff.get("census_graphs") != CENSUS or sorted(CENSUS) != sorted(STABLE_IDS):
        fails.append("finding (f) census graphs %r" % ff.get("census_graphs"))
    if ff.get("published_value_overlap") != 0:
        fails.append("finding (f) value overlap not 0")
    pr = {x.get("graph"): [x.get("famid_partner"), x.get("famid_partner_stable_id"), x.get("famid_partner_package")] for x in ff.get("crossing_partner_identities", [])}
    if pr != PARTNERS or ff.get("component_identities") != 16:
        fails.append("finding (f) crossing-partner identities changed")
    if any(x.get("order") != -2 or x.get("component") != "re" or x.get("im_equal") is not False for x in ff.get("crossing_partner_identities", [])):
        fails.append("finding (f) partner identity is not restricted to Re eps^-2")
    for g in r["graphs"]:
        compared += 1
        if g.get("independent_review", {}).get("census_listing_mention_without_values") is not (g["display_name"] in CENSUS):
            fails.append("graph %s census flag" % g["display_name"])
    # (g) process
    pg = f.get(FINDING_KEYS[6], {})
    compared += 2
    rc = pg.get("review_cpu_s", {})
    if (rc.get("metered"), rc.get("cap"), rc.get("over_cap")) != (2526.03, 2520.0, 8.53):
        fails.append("finding (g) review CPU disclosure changed")
    if (pg.get("remote_submissions"), pg.get("cost_chf")) != (0, "0.00"):
        fails.append("finding (g) remote/cost disclosure changed")
    return fails, compared, {"crossing": {"chart": CHART, "perm": PERM}, "crossed_open": sum(len(v) for v in CROSSED_OPEN.values()),
                             "fambeam_resolved_digits": FAMBEAM_RESOLVED, "fresh_exporter_reruns": C2_RERUN,
                             "half_ulp_components": sum(HALF_ULP.values()), "half_ulp_graphs": len(HALF_ULP),
                             "purely_real": PURELY_REAL, "nc1_shifts": NC1_SHIFTS, "census_graphs": len(CENSUS),
                             "crossing_partner_identities": PARTNERS}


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
            exact = False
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
    return fails, compared, {"entries": n, "rule": "Decimal(u_abs) >= Decimal.from_float(float(u_abs)) >= Decimal(u_abs_35d) > 0; sum of printed parts <= u_abs_35d within 4-digit print rounding; u_rel = u_abs_35d/|z| within print rounding; none of the 17 graphs is an algebraic zero",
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
            exact = False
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
                             "rule": "series of exp((c_b - c_a) eps) times chart a equals chart b order by order (lower triangular); c(raw|mu=mt) = -2 gamma_E, c(exp|mu=mt) = 0, c(raw|mu2=1) = 2L - 2 gamma_E, c(exp|mu2=1) = 2L, L = ln(1/m_t^2); allowance = u(b) + sum_k |g_k| u(a); 120-digit Decimal"}


_TREE = {}


def tree_scan(results):
    """Scan the sibling benchmark packages once per process (in-tree only)."""
    root = Path(os.path.dirname(str(HERE)))
    if "v" in _TREE:
        return _TREE["v"]
    if not all((root / p / "catalogue_entries.json").is_file() for p in FAMID_PACKAGES):
        _TREE["v"] = None
        return None
    prefixes = {}
    for g in results["graphs"]:
        for ch, o, e in all_entries(g):
            if e["numerical_zero"]:
                continue
            for comp in ("re", "im"):
                m = sigdigits(e[comp])
                if len(m) >= 15:
                    prefixes.setdefault(m[:15], []).append((g["display_name"], ch, o, comp, m))
    keys = {(g["key"]["stable_id"], g["key"]["cell"]) for g in results["graphs"]}
    run = re.compile(rb"[0-9.]{16,}")
    files = maxc = coll = near = unreadable = comp_hits = 0
    hit_sets = {}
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
            rel = os.path.relpath(str(p), os.path.dirname(str(root))).replace(os.sep, "/")
            for m in run.finditer(b):
                t = m.group(0).replace(b".", b"").lstrip(b"0").decode()
                if len(t) < 15 or t[:15] not in prefixes:
                    continue
                best, bl = 0, []
                for x in prefixes[t[:15]]:
                    ours = x[4]
                    c = 0
                    while c < min(len(t), len(ours)) and t[c] == ours[c]:
                        c += 1
                    if c > best:
                        best, bl = c, [x]
                    elif c == best:
                        bl.append(x)
                if best >= OVERLAP_DIGITS:
                    comp_hits += 1
                    hs = hit_sets.setdefault(rel, set())
                    for x in bl:
                        hs.add(x[:4])
                else:
                    maxc = max(maxc, best)
                    near += 1
    entry_overlaps = sum(1 for hs in hit_sets.values() for (gn, ch, o, c) in hs if c == "re" and (gn, ch, o, "im") in hs)
    unexpected = sorted("%s:%s:%s:%s:%s" % (rel, gn, ch, o, c) for rel, hs in hit_sets.items() for (gn, ch, o, c) in hs
                        if not (gn in COINCIDENCE_FILES.get(rel, []) and o == -2 and c == "re"))
    _TREE["v"] = {"files_scanned": files, "unreadable": unreadable, "value_overlaps_25_digits": entry_overlaps,
                  "component_coincidences_25_digits": comp_hits,
                  "coincidence_files": {k: sorted({x[0] for x in v}) for k, v in sorted(hit_sets.items())},
                  "unexpected_coincidences": unexpected,
                  "max_common_significant_digits_outside_coincidences": maxc, "near_coincidences_15_to_24_digits": near,
                  "dashboard_key_collisions": coll}
    return _TREE["v"]


def c_overlap(ctx):
    fails, compared = [], 0
    r = ctx.json("results.json")
    keys = {(g["key"]["stable_id"], g["key"]["cell"]) for g in r["graphs"]}
    compared += 1
    if keys & {tuple(k) for k in FAMID_KEYS}:
        fails.append("a graph of this package is also released by a FamId package")
    compared += 1
    if {p[1] for p in PARTNERS.values()} & {k[0] for k in keys}:
        fails.append("a crossing partner is a graph of this package")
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
    compared += 6
    if z.get("value_overlaps_25_digits") != 0 or z.get("dashboard_key_collisions") != 0:
        fails.append("recorded overlap census is not zero")
    if not (isinstance(z.get("max_common_significant_digits_outside_coincidences"), int) and z["max_common_significant_digits_outside_coincidences"] < OVERLAP_DIGITS):
        fails.append("recorded maximum common digits not below %d" % OVERLAP_DIGITS)
    if z.get("files_scanned", 0) < 3900:
        fails.append("recorded overlap census covers too few files")
    if z.get("internal_duplicate_values_between_graphs") != 0:
        fails.append("recorded internal duplicates not zero")
    cc = z.get("component_coincidences_25_digits", {})
    if cc.get("count") != 16 or {k: sorted({x[0] for x in v}) for k, v in cc.get("components", {}).items()} != COINCIDENCE_FILES or \
            any(x[2] != "-2" or x[3] != "re" for v in cc.get("components", {}).values() for x in v):
        fails.append("recorded component coincidences are not the 16 pinned crossing-partner identities")
    if {x.get("graph"): [x.get("famid_partner"), x.get("famid_partner_stable_id"), x.get("famid_partner_package")] for x in z.get("crossing_partner_identities", [])} != PARTNERS:
        fails.append("recorded crossing-partner identities changed")
    measured = {"famid_package_keys_disjoint": not (keys & {tuple(k) for k in FAMID_KEYS}), "internal_duplicates": dup,
                "recorded_census": {k: z.get(k) for k in ("files_scanned", "value_overlaps_25_digits", "max_common_significant_digits_outside_coincidences", "dashboard_key_collisions")},
                "pinned_crossing_partner_identities": len(PARTNERS)}
    if not ctx.control:
        t = tree_scan(r)
        if t is None:
            measured["tree_scan"] = "not available (standalone copy); pinned keys, recorded census and partner identities checked"
        else:
            measured["tree_scan"] = t
            compared += 4
            if t["value_overlaps_25_digits"] or t["dashboard_key_collisions"]:
                fails.append("in-tree scan: %d value overlaps, %d key collisions" % (t["value_overlaps_25_digits"], t["dashboard_key_collisions"]))
            if t["unreadable"]:
                fails.append("in-tree scan: %d unreadable files" % t["unreadable"])
            if t["max_common_significant_digits_outside_coincidences"] >= OVERLAP_DIGITS:
                fails.append("in-tree scan: a sibling number agrees in %d digits" % t["max_common_significant_digits_outside_coincidences"])
            if t["unexpected_coincidences"] or t["coincidence_files"] != COINCIDENCE_FILES or t["component_coincidences_25_digits"] != 16:
                fails.append("in-tree scan: component coincidences beyond the 16 pinned crossing-partner identities: %s" % t["unexpected_coincidences"][:5])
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
    edit_results(files, lambda r: graph(r, "D2782")["values"]["raw|mu=mt"]["0"].__setitem__(
        "re", bump_last_digit(graph(r, "D2782")["values"]["raw|mu=mt"]["0"]["re"])), values=False)


def inj_value_resigned(files):
    edit_results(files, lambda r: graph(r, "D659")["values"]["exp|mu=mt"]["-1"].__setitem__(
        "im", bump_last_digit(graph(r, "D659")["values"]["exp|mu=mt"]["-1"]["im"])))


def inj_u_minus_1ulp(files):
    def f(r):
        e = graph(r, "D2782")["values"]["raw|mu=mt"]["-1"]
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
        e = graph(r, "D2782")["values"]["exp|mu=mt"]["0"]
        e["numerical_zero"] = True
        e["u_rel"] = None
    edit_results(files, f)


def inj_purely_real_broken(files):
    def f(r):
        e = graph(r, "D2988")["values"]["exp|mu=mt"]["0"]
        e["im"] = format(D(e["u_abs_35d"]) * 40, ".45e")
    edit_results(files, f)


def inj_transport(files):
    edit_results(files, lambda r: shift(graph(r, "D5493")["values"]["exp|mu2=1"]["0"], "im", 50))


def inj_transport_eps1(files):
    edit_results(files, lambda r: shift(graph(r, "D3654")["eps1_beyond_science_orders"]["raw|mu2=1"], "re", 50))


def inj_transport_qqbar(files):
    edit_results(files, lambda r: shift(graph(r, "D706")["values"]["raw|mu=mt"]["-1"], "re", 50))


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


def inj_famid_overlap(files):
    def f(r):
        g = graph(r, "D2735")
        g["key"]["stable_id"], g["key"]["cell"] = FAMID_KEYS[0][0], FAMID_KEYS[0][1]
    edit_results(files, f)


def inj_internal_duplicate_value(files):
    def f(r):
        src = graph(r, "D2782")["values"]["raw|mu=mt"]["0"]
        graph(r, "D5374")["values"]["raw|mu=mt"]["0"]["re"] = src["re"]
    edit_results(files, f)


def inj_overlap_census(files):
    edit_results(files, lambda r: r["zero_overlap"].__setitem__("value_overlaps_25_digits", 1))


def inj_coincidence_census(files):
    edit_results(files, lambda r: r["zero_overlap"]["component_coincidences_25_digits"].__setitem__("count", 15))


def inj_partner_dropped(files):
    def f(r):
        r["findings"][FINDING_KEYS[5]]["crossing_partner_identities"].pop()
        r["zero_overlap"]["crossing_partner_identities"].pop()
    edit_results(files, f)


def inj_missing_label(files):
    edit_results(files, lambda r: r.__setitem__("standing_labels", r["standing_labels"][:-1]))


def inj_graph_label(files):
    def f(r):
        r["graphs"][7]["labels"] = r["graphs"][7]["labels"][1:]
    edit_results(files, f)


def inj_additional_dropped(files):
    edit_results(files, lambda r: graph(r, "D5521").__setitem__("additional_labels", graph(r, "D5521")["additional_labels"][1:]))


def inj_additional_altered(files):
    def f(r):
        g = graph(r, "D3654")
        g["additional_labels"][1] = g["additional_labels"][1].replace("8.453e-49", "8.453e-50")
    edit_results(files, f)


def inj_readme_label(files):
    edit_readme(files, STANDING_LABELS[4], "(label removed)")


def inj_readme_additional(files):
    edit_readme(files, ADDITIONAL_LABELS["D659"][2], "(label removed)", after="#### D659")


def inj_readme_scope(files):
    files["README.md"] = files["README.md"].replace(SCOPE_NOTE.encode("utf-8"), b"(scope note removed)")
    resign(files)


def inj_credit(files):
    t = files["README.md"].replace(REVIEWER.encode(), b"another reviewer")
    files["README.md"] = t
    resign(files)


def inj_reviewer_credit(files):
    edit_results(files, lambda r: r.__setitem__("reviewer_model", "unknown"))


def inj_producer_credit(files):
    edit_results(files, lambda r: r.__setitem__("producer_model", "unknown"))


def inj_verdict(files):
    edit_results(files, lambda r: r.__setitem__("verdict", "PASS"))


def inj_bank_dropped(files):
    edit_results(files, lambda r: r["master_bank_certification"].pop("FamBeam"))


def inj_crossing_perm(files):
    edit_results(files, lambda r: r["crossing"].__setitem__("external_leg_perm", [0, 1, 2, 3]))


def inj_graph_chart(files):
    edit_results(files, lambda r: graph(r, "D1265").__setitem__("integral_chart", "FamId"))


def inj_eps_m5(files):
    def f(r):
        e = graph(r, "D1265")["vanishing_orders_m8_to_m5"]["raw|mu=mt"]["-5"]
        e["re"] = format(D(e["u_abs_35d"]) * 3, ".45e")
    edit_results(files, f)


def inj_science_order_missing(files):
    edit_results(files, lambda r: graph(r, "D354")["values"]["exp|mu=mt"].pop("-4"))


def inj_eps1_dropped(files):
    edit_results(files, lambda r: graph(r, "D363").__setitem__("eps1_beyond_science_orders", None))


def inj_schema(files):
    edit_results(files, lambda r: r.__setitem__("schema", PREFIX + "/results/v0"))


def inj_finding(files):
    edit_results(files, lambda r: r["findings"].pop(FINDING_KEYS[3]))


def inj_fambeam(files):
    def f(r):
        r["findings"][FINDING_KEYS[1]]["fambeam_47p9d_resolution"]["independent_N18_r32768_digits_vs_stage1_FamId"]["68"] = 47.876
    edit_results(files, f)


def inj_matrix_count(files):
    edit_results(files, lambda r: r["findings"][FINDING_KEYS[1]].__setitem__("independent_matrix_mismatches", 1))


def inj_table_count(files):
    edit_results(files, lambda r: r["findings"][FINDING_KEYS[2]].__setitem__("table_terms_checked", 36243))


def inj_rerun_hidden(files):
    edit_results(files, lambda r: graph(r, "D5521")["exporter_numerator_checks"].pop("independent_fresh_rerun"))


def inj_c2_changed(files):
    edit_results(files, lambda r: graph(r, "D2782")["exporter_numerator_checks"].__setitem__("C2_max_scaled_error", 2.67e-15))


def inj_half_ulp(files):
    edit_results(files, lambda r: graph(r, "D3654")["independent_review"].__setitem__("components_beyond_half_ulp_at_150_digits", 4))


def inj_transport_audit(files):
    edit_results(files, lambda r: r["findings"][FINDING_KEYS[3]].__setitem__("transport_checks", 2039))


def inj_purely_real_flag(files):
    edit_results(files, lambda r: graph(r, "D3028").__setitem__("purely_real_within_u", False))


def inj_nc1(files):
    def f(r):
        r["findings"][FINDING_KEYS[4]]["negative_controls"]["NC1_true_minus_i0_branch_flip"]["graphs"].pop("D363")
    edit_results(files, f)


def inj_census(files):
    edit_results(files, lambda r: r["findings"][FINDING_KEYS[5]]["census_graphs"].pop())


def inj_scope(files):
    edit_results(files, lambda r: r["findings"][FINDING_KEYS[0]].__setitem__("crossed_open_count", 0))


def inj_process(files):
    edit_results(files, lambda r: r["findings"][FINDING_KEYS[6]]["review_cpu_s"].__setitem__("over_cap", 0.0))


def inj_counts(files):
    idn = json.loads(files["identity.json"])
    idn["dashboard_counts"]["after"]["total_complete"] = 2438
    files["identity.json"] = dump(idn)
    resign(files)


def inj_hygiene_tag(files):
    edit_readme(files, "(Gemini 4 Neon):", "(Gemini 4 Neon, neon" "-v41):")


def inj_hygiene_alias(files):
    edit_readme(files, "## Zero overlap", "## Zero overlap (see C3" "5/out)")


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
    "value_tamper": (inj_value, "last digit of one D2782 Re changed, MANIFEST re-pinned, value digests not"),
    "value_tamper_resigned": (inj_value_resigned, "last digit of one D659 Im changed and every digest re-pinned (producer digests pinned in the verifier)"),
    "u_abs_minus_1ulp": (inj_u_minus_1ulp, "printed u_abs of D2782 raw|mu=mt eps^-1 lowered by one unit in the last place"),
    "zero_floor_breach": (inj_zero_floor, "numerical zero moved to twice its allowance"),
    "zero_flag_flip": (inj_zero_flag, "numerical_zero flag cleared on a numerical zero"),
    "zero_flag_set": (inj_zero_flag_set, "numerical_zero flag set on the nonzero D2782 exp|mu=mt eps^0 entry"),
    "purely_real_broken": (inj_purely_real_broken, "D2988 exp|mu=mt eps^0 Im set to 40 u_abs, all digests re-pinned"),
    "chart_transport_break": (inj_transport, "D5493 exp|mu2=1 eps^0 Im shifted by 50 u_abs, all digests re-pinned"),
    "eps1_transport_break": (inj_transport_eps1, "D3654 raw|mu2=1 eps^1 Re shifted by 50 u_abs"),
    "qqbar_transport_break": (inj_transport_qqbar, "D706 raw|mu=mt eps^-1 Re shifted by 50 u_abs"),
    "missing_graph": (inj_missing_graph, "last graph removed"),
    "duplicate_graph": (inj_duplicate_graph, "last graph replaced by a copy of the third"),
    "cell_count_swap": (inj_cell_swap, "one qqbar graph relabelled as gg (14 + 3)"),
    "famid_package_overlap": (inj_famid_overlap, "D2735 rekeyed to a graph released by a FamId package"),
    "internal_duplicate_value": (inj_internal_duplicate_value, "D5374 raw|mu=mt eps^0 Re replaced by the D2782 value"),
    "overlap_census_altered": (inj_overlap_census, "recorded overlap census set to one overlap"),
    "coincidence_census_altered": (inj_coincidence_census, "recorded component coincidence count changed from 16 to 15"),
    "partner_identity_dropped": (inj_partner_dropped, "one crossing-partner identity removed from the findings and the census"),
    "missing_standing_label": (inj_missing_label, "eighth standing label removed from results.json"),
    "graph_label_dropped": (inj_graph_label, "one graph drops its first standing label"),
    "additional_label_dropped": (inj_additional_dropped, "D5521 drops its fresh exporter rerun label"),
    "additional_label_altered": (inj_additional_altered, "D3654 half-ULP label bound changed to 8.453e-50"),
    "readme_label_missing": (inj_readme_label, "fifth standing label removed from README.md"),
    "readme_additional_label_missing": (inj_readme_additional, "census label removed from the README section of D659"),
    "readme_scope_note_missing": (inj_readme_scope, "scope note removed from README.md"),
    "reviewer_credit_missing": (inj_credit, "reviewer credit removed from README.md"),
    "reviewer_credit_changed": (inj_reviewer_credit, "reviewer credit changed in results.json"),
    "producer_credit_changed": (inj_producer_credit, "producer credit changed in results.json"),
    "verdict_changed": (inj_verdict, "verdict changed to PASS in results.json"),
    "bank_certification_dropped": (inj_bank_dropped, "FamBeam bank certification removed"),
    "crossing_perm_changed": (inj_crossing_perm, "crossing perm changed to the identity"),
    "graph_chart_changed": (inj_graph_chart, "D1265 integral chart changed to FamId"),
    "eps_m5_breach": (inj_eps_m5, "eps^-5 Re of D1265 set to three times its allowance"),
    "science_order_missing": (inj_science_order_missing, "eps^-4 removed from one chart of D354"),
    "eps1_dropped": (inj_eps1_dropped, "D363 supplementary eps^1 set to null"),
    "bad_schema": (inj_schema, "results.json schema version changed"),
    "finding_dropped": (inj_finding, "finding (d) removed from results.json"),
    "fambeam_resolution_altered": (inj_fambeam, "FamBeam master 68 resolved digits set back to 47.876"),
    "matrix_mismatch_altered": (inj_matrix_count, "finding (b) matrix mismatches set to 1"),
    "table_count_altered": (inj_table_count, "finding (c) table terms changed to 36,243"),
    "rerun_record_hidden": (inj_rerun_hidden, "D5521 fresh exporter rerun record removed"),
    "c2_value_changed": (inj_c2_changed, "D2782 exporter C2 value rounded to 2.67e-15"),
    "half_ulp_count_changed": (inj_half_ulp, "D3654 half-ULP component count changed from 6 to 4"),
    "transport_audit_altered": (inj_transport_audit, "finding (d) transport checks changed to 2,039"),
    "purely_real_flag_cleared": (inj_purely_real_flag, "D3028 purely_real flag cleared"),
    "nc1_record_dropped": (inj_nc1, "D363 removed from the true -i0 branch-flip record"),
    "census_graph_dropped": (inj_census, "one census-listing graph removed from finding (f)"),
    "scope_altered": (inj_scope, "finding (a) claims no crossed-chart graph remains open"),
    "process_disclosure_altered": (inj_process, "finding (g) CPU overrun hidden"),
    "recount_altered": (inj_counts, "identity.json post-release total changed to 2,438"),
    "internal_tag_leak": (inj_hygiene_tag, "internal reviewer task tag inserted into README.md"),
    "internal_alias_leak": (inj_hygiene_alias, "internal producer directory alias inserted into README.md"),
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
        "scope": "17 n_l^0 graphs (13 gg-two_loop_born-0 + 4 qqbar-two_loop_born-0) of family M8fe7e9b8b1, crossed chart FamHeavy (perm [0,1,3,2], p3 <-> p4), batch A tops with at most 4-line masters, archived 500 GeV point, key (stable_id, cell), 4 charts x eps^-4..eps^0 (340 science entries) + eps^-8..eps^-5 (272) + eps^1 (68, supplementary)",
        "producer_model": PRODUCER,
        "reviewer_model": REVIEWER,
        "verdict": VERDICT,
        "master_bank_certification": {k: "certified-with-label" for k in BANKS},
        "dispositions": {"release-with-label": N_GRAPHS, "release": 0, "withhold": 0},
        "post_dashboard_counts": [COUNTS["after"]["total_complete"], COUNTS["after"]["total_graphs"]],
        "standing_labels": STANDING_LABELS,
        "label_rule": LABEL_RULE,
        "additional_labels_by_graph": ADDITIONAL_LABELS,
        "scope_note": SCOPE_NOTE,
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
    print("ALL CHECKS PASSED: 17 graphs (13 gg + 4 qqbar, FamHeavy), 8 standing labels + per-graph additional labels, %d negative controls detected" % len(ncs))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
