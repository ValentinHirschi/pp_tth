#!/usr/bin/env python3
"""Offline verifier for benchmarks/m0d83a1568c-batchC2-6line-2graphs (Python 3 standard library only).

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
PACKAGE = "benchmarks/m0d83a1568c-batchC2-6line-2graphs"
PREFIX = "m0d83a1568c-batchC2-6line-2graphs"
SENTINEL = "m0d83a1568c-batchC1-6line-2graphs"
SCHEMAS = {
    "results.json": "m0d83a1568c-batchC2-6line-2graphs/results/v1",
    "identity.json": "m0d83a1568c-batchC2-6line-2graphs/identity/v1",
    "catalogue_entries.json": "m0d83a1568c-batchC2-6line-2graphs/catalogue-entries/v1",
    "manifest.json": "m0d83a1568c-batchC2-6line-2graphs/manifest/v1",
    "verification_summary.json": "m0d83a1568c-batchC2-6line-2graphs/verification-summary/v1"
}
FILES = [
    "README.md",
    "results.json",
    "identity.json",
    "catalogue_entries.json",
    "manifest.json",
    "verification_summary.json",
    "verify.py"
]
PINNED_BY_MANIFEST_JSON = [
    "README.md",
    "results.json",
    "identity.json",
    "catalogue_entries.json",
    "verify.py"
]
TEXT_FILES = [
    "README.md",
    "results.json",
    "identity.json",
    "catalogue_entries.json",
    "manifest.json"
]
CHARTS = [
    "raw|mu=mt",
    "exp|mu=mt",
    "raw|mu2=1",
    "exp|mu2=1"
]
PRODUCER_CHART = {
    "raw|mu=mt": "raw|mu=mt",
    "exp|mu=mt": "exp|mu=mt",
    "raw|mu2=1": "raw|mu2=1",
    "exp|mu2=1": "exp|mu2=1"
}
SCIENCE = [
    -4,
    -3,
    -2,
    -1,
    0
]
VANISHING = [
    -8,
    -7,
    -6,
    -5
]
CELLS = {
    "gg-two_loop_born-0": 1,
    "qqbar-two_loop_born-0": 1
}
N_GRAPHS = 2
FAMILY = "M0d83a1568c"
PRODUCER = "Claude Opus 5.5"
REVIEWER = "GPT 6.3 Astra"
VERDICT = "PASS-WITH-FINDINGS"
MT_NUM = 3048725841497293
MT_DEN = 17592186044416
GAMMA_E_50 = "0.57721566490153286060651209008240243104215933593992"
OVERLAP_DIGITS = 25
MIN_FILES = 3894
PREC = 120
STANDING_LABELS = [
    "No certification of unused high-order master tails.",
    "Archived 500 GeV point only. Gauge-dependent individual graph in Feynman gauge. No amplitude completion claim.",
    "Bare signed complex unaveraged Born interference in GeV^-2 with unit couplings and factor two included. Fixed t Hooft-Veltman scheme. Raw and exponential measures at top mass and one GeV.",
    "Empirical allowances include tenfold alias estimates and exclude upstream binary64 kinematic rounding. Numerical zeros are consistent with zero within allowance.",
    "Single numerator implementation. No independent second exporter.",
    "Science orders -4 through 0. Order +1 is supplementary. Digits beyond the allowance are informational."
]
LABEL_RULE = "Every graph inherits all 6 standing labels plus its per-graph additional_labels. Both graphs are cleared for release-with-label (GPT 6.3 Astra, PASS-WITH-FINDINGS, 2 of 2) using verbatim producer values from the pinned producer results file results_batchC2_6line.json."
SCOPE_NOTE = "Scope note: with benchmarks/m0d83a1568c-batchB-5line-9graphs (9), benchmarks/m0d83a1568c-batchB2-5line-10graphs (10) and benchmarks/m0d83a1568c-batchC1-6line-2graphs (2), D1314 closes all 22 FamId graphs of M0d83a1568c batch B (22 of 22 = 100.0%). D386 is the first published graph with the 6-line top 249; the other 4 FamId graphs needing block 249, the 3 needing block 219, the 2 needing block 250, the 3 FamId graphs with the 7-line top mask 251 and the crossed-chart graphs remain open; after this package 81 of the 164 n_l^0 graphs of M0d83a1568c on the dashboard are public and 83 remain open."
REVIEW_UNMET = [
    "No unmet science gate. Eight imaginary components differ by over half a printed ULP between 100 and 160 digits. Seven exceed half a ULP comparing serialized values with 160 digits. All fit u_abs.",
    "Master 102 is uniquely determined within the physical region expansion. Its first free hard and soft solves are square 7 by 7 at gauge orders 7 and 4. The broader recursion is constrained. Full rank follows from the exact indicial determinant. Direct tensor and soft symmetry checks agree within 4e-189 scaled. No mixed region survives the scaleless massless subintegral.",
    "Unused +4 diagnostics for 104 and 105 exceed the extrapolated allowance in both fits. These masters enter D386 only through +2. The stand-alone closure also has two unused +15 excesses against the batch C1 master bank (benchmarks/m0d83a1568c-batchC1-6line-2graphs). No tail certification.",
    "Single exporter implementation. Shared family and seed generation, pole planning and scalar Frobenius routines. Independent sparse elimination, Taylor kernel, numerator boundary calculation and contraction.",
    "The producer changed the sensitivity rule after its original boundary perturbation threshold failed. Independent controls below test the equations directly."
]
ADDITIONAL_LABELS = {
    "D1314": [
        "Seven-line graph using six-line sectors 183 and 231. Completes Batch B at 22 of 22.",
        "2 imaginary 100 versus 160 digit differences above half a printed ULP, maximum 5.6494 ULP. 2 serialized differences above half a ULP."
    ],
    "D386": [
        "Six-line top 249. Master 102 enters the differential system only. The graph has no direct 102 coefficient. Its finite term is insensitive to a chart swap within allowance, so the chart control uses +1.",
        "6 imaginary 100 versus 160 digit differences above half a printed ULP, maximum 14.9216 ULP. 5 serialized differences above half a ULP."
    ]
}
FINDING_KEYS = [
    "a_graph_tops_and_master_blocks",
    "b_print_digits_vs_160_digit_recomputation",
    "c_master_102_boundary",
    "d_shared_bank_and_unused_master_tails",
    "e_single_implementation_numerator_exporter",
    "f_independent_cross_model_verification",
    "g_scope_batchB_closure_block249_and_open_targets"
]
MASTER_102_ASSESSMENT = "Master 102 is uniquely determined within the physical region expansion. Its first free hard and soft solves are square 7 by 7 at gauge orders 7 and 4. The broader recursion is constrained. Full rank follows from the exact indicial determinant. Direct tensor and soft symmetry checks agree within 4e-189 scaled. No mixed region survives the scaleless massless subintegral."
STABLE_IDS = {
    "D1314": [
        "f8b31209ce0943154c5e94d31599e8b2",
        "gg-two_loop_born-0"
    ],
    "D386": [
        "d6e802d3d3dabef00c0bf079f1a9dcdb",
        "qqbar-two_loop_born-0"
    ]
}
TOPS = {
    "D1314": [
        7,
        247
    ],
    "D386": [
        6,
        249
    ]
}
BLOCKS = {
    "D1314": [
        151,
        167,
        179,
        181,
        182,
        183,
        199,
        227,
        229,
        230,
        231
    ],
    "D386": [
        121,
        185,
        217,
        248,
        249
    ]
}
LARGEST_BLOCK_LINES = {
    "D1314": 6,
    "D386": 6
}
NEW_MASTERS = {
    "57": [
        26,
        51
    ],
    "121": [
        94,
        95
    ],
    "169": [
        36
    ],
    "185": [
        96,
        97,
        98,
        99,
        100,
        101,
        102
    ],
    "233": [
        103
    ],
    "249": [
        104,
        105,
        106,
        107
    ]
}
PRECISION_ROWS = [
    [
        "D1314",
        "exp|mu=mt",
        -3,
        "im",
        5.649,
        1.1367e-53
    ],
    [
        "D1314",
        "raw|mu=mt",
        -3,
        "im",
        5.649,
        8.9673e-54
    ],
    [
        "D386",
        "exp|mu=mt",
        -3,
        "im",
        0.628,
        1.7453e-51
    ],
    [
        "D386",
        "exp|mu=mt",
        -2,
        "im",
        1.532,
        1.0353e-51
    ],
    [
        "D386",
        "exp|mu=mt",
        -1,
        "im",
        14.922,
        2.4828e-51
    ],
    [
        "D386",
        "raw|mu=mt",
        -3,
        "im",
        0.628,
        1.3512e-51
    ],
    [
        "D386",
        "raw|mu=mt",
        -2,
        "im",
        0.807,
        4.117e-52
    ],
    [
        "D386",
        "raw|mu=mt",
        -1,
        "im",
        1.627,
        2.0442e-51
    ]
]
SERIALIZED_ROWS = [
    [
        "D1314",
        "exp|mu=mt",
        -3,
        "im",
        6.124,
        1.2323e-53
    ],
    [
        "D1314",
        "raw|mu=mt",
        -3,
        "im",
        5.236,
        8.3113e-54
    ],
    [
        "D386",
        "exp|mu=mt",
        -2,
        "im",
        1.25,
        8.447e-52
    ],
    [
        "D386",
        "exp|mu=mt",
        -1,
        "im",
        15.25,
        2.5375e-51
    ],
    [
        "D386",
        "raw|mu=mt",
        -2,
        "im",
        0.546,
        2.7867e-52
    ],
    [
        "D386",
        "raw|mu=mt",
        -1,
        "im",
        2.014,
        2.5304e-51
    ],
    [
        "D386",
        "raw|mu2=1",
        -2,
        "im",
        0.589,
        9.988e-52
    ]
]
SHARED_BANK = {
    "merged_checks": 3520,
    "standalone_checks": 1600,
    "standalone_excesses": 2,
    "standalone_masters": [
        76,
        78
    ],
    "plus_four_masters": [
        104,
        105
    ]
}
EXPORTER = {
    "D1314": {
        "modular_feynman_rule_check_failures": 0,
        "binary64_check_worst_scaled_error": "3.388e-14",
        "exporter_negative_controls_detected": "8/8",
        "review_modular_replay_graph_mismatches": 0,
        "review_modular_replay_family_mismatches": 0,
        "born_ward_amplitudes_checked": 128,
        "born_ward_nonzero": 0
    },
    "D386": {
        "modular_feynman_rule_check_failures": 0,
        "binary64_check_worst_scaled_error": "3.606e-16",
        "exporter_negative_controls_detected": "8/8",
        "review_modular_replay_graph_mismatches": 0,
        "review_modular_replay_family_mismatches": 0,
        "born_ward_amplitudes_checked": 128,
        "born_ward_nonzero": 0
    }
}
INDEPENDENT = {
    "ibp_coefficient_checks": [
        180,
        0
    ],
    "exact_lcm_divisions": [
        436,
        0
    ],
    "differential_matrix_checks": [
        114,
        0
    ],
    "ode_master_comparisons": [
        272,
        0
    ],
    "ode_leave_one_out_fit_checks": [
        1020,
        0
    ],
    "contraction_chart_order_rows": [
        80,
        0
    ],
    "contraction_transport_checks": [
        240,
        0
    ],
    "negative_control_types": [
        6,
        0
    ]
}
OPEN_FAMID = [
    "D0707",
    "D0811",
    "D1479",
    "D170",
    "D1754",
    "D1811",
    "D1861",
    "D309",
    "D3687"
]
COUNTS = {
    "before": {
        "total_complete": 2437,
        "total_graphs": 4482,
        "gg-two_loop_born-0": [
            1539,
            3313
        ],
        "qqbar-two_loop_born-0": [
            368,
            639
        ]
    },
    "after": {
        "total_complete": 2439,
        "total_graphs": 4482,
        "gg-two_loop_born-0": [
            1540,
            3313
        ],
        "qqbar-two_loop_born-0": [
            369,
            639
        ]
    }
}
FAMILY_CENSUS = {
    "dashboard_n_l0_graphs_of_family": 164,
    "per_cell": {
        "gg-two_loop_born-0": {
            "graphs": 126,
            "public_after": 64,
            "open_after": 62
        },
        "qqbar-two_loop_born-0": {
            "graphs": 38,
            "public_after": 17,
            "open_after": 21
        }
    },
    "public_before_this_package": 79,
    "this_package": 2,
    "public_after": 81,
    "open_after": 83
}
PENDING = [
    "m8fe7e9b8b1-batchA-crossed17"
]
MENTION_FILES = [
    "benchmarks/gg-factorized-top-current/fixtures/native-five.json.gz",
    "benchmarks/m0d83a1568c-batchB-5line-9graphs/identity.json",
    "benchmarks/m0d83a1568c-batchB-5line-9graphs/results.json",
    "benchmarks/m0d83a1568c-batchB2-5line-10graphs/identity.json",
    "benchmarks/m0d83a1568c-batchB2-5line-10graphs/results.json",
    "benchmarks/m0d83a1568c-batchC1-6line-2graphs/identity.json",
    "benchmarks/m0d83a1568c-batchC1-6line-2graphs/results.json"
]
PRODUCER_DIGESTS = {
    "f8b31209ce0943154c5e94d31599e8b2|gg-two_loop_born-0": "15e6772774028d668aa6cb32e5bc11c071f21eedbd45fbb1cdf15abfa1991092",
    "d6e802d3d3dabef00c0bf079f1a9dcdb|qqbar-two_loop_born-0": "9de90493759a3eb5167c9de2469698971621559d99d82d632805d09208ca1ab3"
}
INPUT_PINS = {
    "producer_results": "70fd2570297c9632ea5b37785e7440d86e874a31df0a02c58b23418bc2fe0b61",
    "producer_milestone": "0f21513322c8e9d2241098105de4e400a92e0574ccdafe9f75d76f84927b3a68",
    "producer_masters": "0e7ec506fdeff7a6500d166bb8e787c9e41932e9c2605be5fae6f0d7fb3cf712",
    "review_milestone": "98e468ec642d8232aba72daad1c988556251b6774c163a1864a92dddb50f4d41",
    "review_release": "90b0b04276d6de95d3b845c79820126d64027c73754da99ecc2d2c3c18f2b0cf"
}
INPUT_CONTENT_PINS = {
    "producer_results": "1733cb3cab09674b3dd1c457eb23733604feaf7819f51647fa514cc184bbd32d",
    "producer_milestone": "d1c1ec814972ffe89355c588d8c22a642893a37f47e5c1c0669856c1f91be4f8",
    "review_milestone": "497faad25277dc1ddcb7b2c85daf8ee2ed4e9ba777c5234421fade9ef11d5c60",
    "review_release": "89879e4e01e5996285d8b638455d4ccc245e306febd8f8f42f51cd636016189d"
}
SUMMARY_SCOPE = "2 n_l^0 graphs (1 gg-two_loop_born-0 + 1 qqbar-two_loop_born-0) of family M0d83a1568c, chart FamId, batch C2 (7-line top on 6-line blocks 183/231; 6-line top 249), archived 500 GeV point, key (stable_id, cell), 4 charts x eps^-4..eps^0 (40 science entries) + eps^1 (8, supplementary) + eps^-8..eps^-5 (32 bounded entries)"

HEX32 = re.compile(r"^[0-9a-f]{32}$")
SIG46 = re.compile(r"^-?[1-9]\.[0-9]{45}e[+-]?[0-9]+$")
ZERO46 = re.compile(r"^-?0\.0{45}e[+-]?[0-9]+$")
# public-text hygiene: internal paths, contact data, internal task tags, internal directory aliases and the bare
# scheme abbreviation (patterns are assembled from pieces so that this file does not contain them literally)
HYGIENE = [re.compile(p) for p in (
    "/" "shared", "/" "home/", "/" "common/", "/" "scratch", "/" "tmp/", "\\x40[A-Za-z0-9-]+\\.", "(?i)co-" "authored",
    "(?i)\\b(?:astra|neon|op[0-9a-z]*)-" "v[0-9]", "(?i)libmod" "ibp", "\\bH" "V\\b",
    "(?<![A-Za-z0-9_])(?:P|W|PROD|OUT|ASTRA|C" "1|M" "5|B" "B1|B" "B2|S" "6|ST1)" "/", "\\bM" "5\\b",
    "(?<!batch )\\bC[12]\\b", "\\bS(?:183|249)\\b", "\\bNC[0-9]\\b", "\\bG[0-5]\\b",
    "(?i)\\bslu" "rm|\\bsba" "tch|\\bjob[_ ]?" "id", "(?i)task" "set", "(?i)ulim" "it")]


class Fail(Exception):
    pass


def sha(b):
    return hashlib.sha256(b).hexdigest()


def canon(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode()


def graph_block(g):
    """The verbatim producer numbers of one graph (the producer file uses the same chart names and layout)."""
    return {"values": g["values"], "eps1_beyond_science_orders": g["eps1_beyond_science_orders"],
            "vanishing_orders_m8_to_m5": g["vanishing_orders_m8_to_m5"]}


def sigdigits(s):
    return s.lstrip("-").split("e")[0].replace(".", "").lstrip("0")


def popcount(n):
    return bin(n).count("1")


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


def entries(g):
    """Every printed complex entry: 4 charts x eps^-4..eps^0 plus the supplementary eps^1."""
    for ch in CHARTS:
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
    compared += 2
    if man.get("inputs_sha256") != INPUT_PINS:
        fails.append("manifest.json input pins differ from the pinned producer and review inputs")
    if man.get("inputs_content_sha256") != INPUT_CONTENT_PINS:
        fails.append("manifest.json input content pins differ")
    return fails, compared, {"manifest_lines": len(FILES), "manifest_json_file_pins": len(PINNED_BY_MANIFEST_JSON),
                             "input_pins": len(INPUT_PINS), "input_content_pins": len(INPUT_CONTENT_PINS)}


def c_schema(ctx):
    fails, compared = [], 0
    for name, sch in SCHEMAS.items():
        if ctx.write_mode and name == "verification_summary.json":
            continue
        compared += 1
        if ctx.json(name).get("schema") != sch:
            fails.append("%s schema is %r, expected %r" % (name, ctx.json(name).get("schema"), sch))
    r = ctx.json("results.json")
    need = ["schema", "package", "producer_model", "independent_reviewer_model", "release_steward_model", "verdict",
            "dispositions", "family", "point", "m_t_GeV_exact", "quantity", "normalisation", "conventions",
            "chart_names", "producer_chart_labels", "orders", "uncertainty", "standing_labels", "label_rule",
            "additional_labels_by_graph", "review_failed_or_unmet_first", "concurrent_release_scope_note",
            "findings", "producer_disclosures", "open_famid_targets", "existing_benchmark_mentions", "zero_overlap",
            "dashboard_move", "graphs"]
    for k in need:
        compared += 1
        if k not in r:
            fails.append("results.json lacks %s" % k)
    gneed = ["key", "display_name", "integral_family", "integral_chart", "lines", "top_mask", "needed_master_blocks",
             "largest_master_block_lines", "words", "disposition", "labels", "additional_labels", "values",
             "eps1_beyond_science_orders", "vanishing_orders_m8_to_m5", "exporter_numerator_checks",
             "independent_review", "dashboard_move"]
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
                             "science_orders": "eps^-4..eps^0", "kept_orders": "eps^-8..eps^-5 (|value| and u_abs, as serialized by the producer), eps^-4..eps^0, eps^1 (supplementary)"}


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
        sid, cell, name = g["key"]["stable_id"], g["key"]["cell"], g["display_name"]
        by_cell[cell] = by_cell.get(cell, 0) + 1
        compared += 7
        if not HEX32.match(sid):
            fails.append("stable_id %r is not 32 hex" % sid)
        if STABLE_IDS.get(name) != [sid, cell]:
            fails.append("graph %s key (%s, %s) is not the reviewed key" % (name, sid, cell))
        if g.get("integral_family") != FAMILY or g.get("integral_chart") != "FamId":
            fails.append("graph %s family/chart %r/%r" % (name, g.get("integral_family"), g.get("integral_chart")))
        if TOPS.get(name) != [g.get("lines"), g.get("top_mask")]:
            fails.append("graph %s top lines/mask %r/%r" % (name, g.get("lines"), g.get("top_mask")))
        if not isinstance(g.get("top_mask"), int) or popcount(g["top_mask"]) != g.get("lines"):
            fails.append("graph %s top mask %r does not have %r lines" % (name, g.get("top_mask"), g.get("lines")))
        blocks = g.get("needed_master_blocks")
        if blocks != BLOCKS.get(name):
            fails.append("graph %s master blocks %r differ from the producer's" % (name, blocks))
        elif max(popcount(b) for b in blocks) != g.get("largest_master_block_lines") or \
                g.get("largest_master_block_lines") != LARGEST_BLOCK_LINES.get(name):
            fails.append("graph %s largest master block lines %r inconsistent" % (name, g.get("largest_master_block_lines")))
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
    compared += 2
    if cat.get("dashboard_moves", {}).get("applies_after") != ["benchmarks/" + p for p in PENDING]:
        fails.append("catalogue_entries.json applies_after differs from the pending packages")
    if idn.get("family_census") != FAMILY_CENSUS or r.get("family_census") != FAMILY_CENSUS:
        fails.append("family census %s" % idn.get("family_census"))
    # open targets of the family census: none of them is released here
    open_t = r.get("open_famid_targets", {})
    okeys = {(x["stable_id"], x["cell"]) for x in open_t.get("graphs", [])}
    compared += 2
    if sorted(x["display_name"] for x in open_t.get("graphs", [])) != sorted(OPEN_FAMID):
        fails.append("open FamId targets %s" % sorted(x["display_name"] for x in open_t.get("graphs", [])))
    if okeys & set(keys):
        fails.append("an open FamId target is also released by this package")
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
                             "family_%s_public" % FAMILY: "%d -> %d / %d (%d open)" % (FAMILY_CENSUS["public_before_this_package"], FAMILY_CENSUS["public_after"], FAMILY_CENSUS["dashboard_n_l0_graphs_of_family"], FAMILY_CENSUS["open_after"]),
                             "open_famid_targets_not_released": len(OPEN_FAMID)}


def c_labels(ctx):
    fails, compared = [], 0
    r = ctx.json("results.json")
    readme = ctx.files.get("README.md", b"").decode("utf-8")
    compared += 4
    if r.get("standing_labels") != STANDING_LABELS:
        fails.append("results.json standing_labels differ from the 6 pinned labels")
    if r.get("additional_labels_by_graph") != ADDITIONAL_LABELS:
        fails.append("results.json additional_labels_by_graph differ from the review")
    if r.get("label_rule") != LABEL_RULE:
        fails.append("results.json label rule changed")
    if r.get("review_failed_or_unmet_first") != REVIEW_UNMET:
        fails.append("results.json review_failed_or_unmet_first differs from the review")
    for g in r["graphs"]:
        compared += 2
        if g.get("labels") != STANDING_LABELS:
            fails.append("graph %s does not carry all 6 standing labels" % g.get("display_name"))
        if g.get("additional_labels") != ADDITIONAL_LABELS.get(g.get("display_name")):
            fails.append("graph %s additional labels differ from the review" % g.get("display_name"))
    docs = [("results.json", r), ("README.md", None)]
    if not ctx.write_mode:
        docs.append(("verification_summary.json", ctx.json("verification_summary.json")))
    for name, doc in docs:
        text = readme if doc is None else json.dumps(doc, ensure_ascii=False)
        if doc is not None and name == "verification_summary.json":
            compared += 4
            if doc.get("standing_labels") != STANDING_LABELS:
                fails.append("verification_summary.json standing_labels differ")
            if doc.get("additional_labels_by_graph") != ADDITIONAL_LABELS:
                fails.append("verification_summary.json additional labels differ")
            if doc.get("concurrent_release_scope_note") != SCOPE_NOTE:
                fails.append("verification_summary.json scope note differs")
            if doc.get("review_failed_or_unmet_first") != REVIEW_UNMET:
                fails.append("verification_summary.json review_failed_or_unmet_first differs")
        for lab in STANDING_LABELS + [LABEL_RULE, SCOPE_NOTE] + REVIEW_UNMET:
            compared += 1
            if lab not in text:
                fails.append("%s lacks label/rule/scope/review text %r" % (name, lab[:40]))
        for gname, labs in ADDITIONAL_LABELS.items():
            for lab in labs:
                compared += 1
                if lab not in text:
                    fails.append("%s lacks additional label of %s" % (name, gname))
        for who in (PRODUCER, REVIEWER, VERDICT):
            compared += 1
            if who not in text:
                fails.append("%s lacks %r" % (name, who))
        if doc is not None:
            compared += 1
            if sorted(doc.get("findings", {})) != sorted(FINDING_KEYS):
                fails.append("%s findings keys %s" % (name, sorted(doc.get("findings", {}))))
    for gname, labs in ADDITIONAL_LABELS.items():
        m = re.search(r"^#### %s\b(.*?)(?=^#### |^## |\Z)" % re.escape(gname), readme, re.S | re.M)
        compared += 1 + len(labs)
        if not m:
            fails.append("README.md lacks the label section of %s" % gname)
            continue
        for lab in labs:
            if lab not in m.group(1):
                fails.append("README.md section %s lacks additional label %r" % (gname, lab[:50]))
    for k in FINDING_KEYS:
        compared += 1
        if ("(%s)" % k[0]) not in readme:
            fails.append("README.md lacks finding (%s)" % k[0])
    compared += 4
    if (r.get("producer_model"), r.get("independent_reviewer_model"), r.get("release_steward_model"), r.get("verdict")) != \
            (PRODUCER, REVIEWER, PRODUCER, VERDICT):
        fails.append("results.json credits or verdict changed")
    return fails, compared, {"standing_labels": len(STANDING_LABELS),
                             "additional_labels": sum(len(v) for v in ADDITIONAL_LABELS.values()),
                             "review_failed_or_unmet_first_items": len(REVIEW_UNMET),
                             "producer": PRODUCER, "independent_reviewer": REVIEWER,
                             "verdict": VERDICT, "findings": len(FINDING_KEYS)}


def _row_ulp_fraction(value, ref, printed, u_abs):
    """|value - ref| in units of the last printed (46-digit) place of `printed`, and as a fraction of u_abs."""
    diff = abs(D(value) - D(ref))
    ex = int(printed.split("e")[1])
    return diff / D(10) ** (ex - 45), diff / D(u_abs)


def c_findings(ctx):
    """Content of the review findings: master blocks, the rounding rows (100 vs 160 digits and serialized vs 160 digits),
    the master-102 boundary, the shared-bank tail diagnostics, the exporter checks, the independent counts and the scope."""
    fails, compared = [], 0
    r = ctx.json("results.json")
    f = r.get("findings", {})
    names = {g["display_name"]: g for g in r["graphs"]}
    # (a) tops and master blocks
    a = f.get(FINDING_KEYS[0], {})
    compared += 4
    if a.get("new_master_indices_by_sector") != NEW_MASTERS:
        fails.append("finding (a) new master indices %s" % a.get("new_master_indices_by_sector"))
    if a.get("per_graph") != {n: {"top_lines": TOPS[n][0], "top_mask": TOPS[n][1], "largest_master_block_lines": LARGEST_BLOCK_LINES[n],
                                  "needed_master_blocks": BLOCKS[n]} for n in TOPS}:
        fails.append("finding (a) per-graph tops and blocks changed")
    if a.get("first_block_249_graph") != "D386" or 249 not in BLOCKS["D386"] or TOPS["D386"] != [6, 249]:
        fails.append("finding (a) does not name D386 as the first block-249 graph")
    if a.get("batchB_famid_closing_graph") != "D1314":
        fails.append("finding (a) does not name D1314 as the batch B closing graph")
    # (b) rounding rows
    b = f.get(FINDING_KEYS[1], {})
    with localcontext() as c:
        c.prec = PREC
        for key, pins, ref in (("rows_100_vs_160_digits", PRECISION_ROWS, "value_160_digits"),
                               ("rows_serialized_vs_160_digits", SERIALIZED_ROWS, "recomputed_160_digits")):
            rows = b.get(key, [])
            compared += 1
            if [[x.get("graph"), x.get("chart"), x.get("order"), x.get("component"), x.get("ulp"), x.get("fraction_of_u_abs")] for x in rows] != pins:
                fails.append("finding (b) %s differ from the review rows" % key)
                continue
            for x, pin in zip(rows, pins):
                g = names.get(x["graph"])
                compared += 1
                if g is None:
                    fails.append("finding (b) graph %s not in package" % x["graph"])
                    continue
                e = g["values"][x["chart"]][str(x["order"])]
                if x.get("printed") != e[x["component"]]:
                    fails.append("finding (b) printed %s differs from the published %s" % (x.get("printed"), x["component"]))
                if key == "rows_100_vs_160_digits":
                    compared += 2
                    if format(D(x["value_100_digits"]), ".45e") != e[x["component"]]:
                        fails.append("finding (b) published %s is not the 46-digit rounding of the 100-digit value" % x["printed"])
                    ul, fr = _row_ulp_fraction(x["value_100_digits"], x[ref], x["printed"], e["u_abs"])
                else:
                    if x.get(ref) is None:
                        compared += 1
                        if not 0 < pin[5] < 1:
                            fails.append("finding (b) pinned fraction out of range")
                        continue
                    compared += 1
                    ul, fr = _row_ulp_fraction(x["printed"], x[ref], x["printed"], e["u_abs"])
                compared += 3
                if abs(ul - D(repr(pin[4]))) > D("6e-4") * D(repr(pin[4])) + D("5e-4"):
                    fails.append("finding (b) %s %s eps^%d ULP %s != recomputed %.6f" % (x["graph"], x["chart"], x["order"], pin[4], ul))
                if abs(fr - D(repr(pin[5]))) > D("1e-3") * D(repr(pin[5])):
                    fails.append("finding (b) %s %s eps^%d fraction %s != recomputed %.4e" % (x["graph"], x["chart"], x["order"], pin[5], fr))
                if not fr < (D("1.24e-53") if x["graph"] == "D1314" else D("3e-51")):
                    fails.append("finding (b) %s %s fraction %.3e above its bound" % (x["graph"], x["chart"], fr))
    compared += 3
    if b.get("component_shortfalls") != 0 or b.get("modulus_shortfalls") != 0:
        fails.append("finding (b) records a shortfall")
    if [sum(1 for x in PRECISION_ROWS if x[0] == n) for n in ("D1314", "D386")] != [2, 6] or \
            [sum(1 for x in SERIALIZED_ROWS if x[0] == n) for n in ("D1314", "D386")] != [2, 5]:
        fails.append("finding (b) row counts per graph changed")
    if max(x[4] for x in PRECISION_ROWS if x[0] == "D386") != 14.922 or max(x[4] for x in SERIALIZED_ROWS if x[0] == "D1314") != 6.124:
        fails.append("finding (b) maximum ULPs changed")
    # (c) master 102 boundary
    m = f.get(FINDING_KEYS[2], {})
    rg = m.get("regions", {})
    h, s = rg.get("hard_gauge_order_7", {}), rg.get("soft_gauge_order_4", {})
    compared += 5
    if m.get("review_assessment") != MASTER_102_ASSESSMENT or MASTER_102_ASSESSMENT not in m.get("statement", ""):
        fails.append("finding (c) master-102 assessment differs from the review")
    if (h.get("k"), h.get("shape"), s.get("k"), s.get("shape")) != (7, [7, 7], 4, [7, 7]) or \
            h.get("free") != list(range(96, 103)) or s.get("free") != list(range(96, 103)):
        fails.append("finding (c) master-102 systems are not the square 7 x 7 hard/soft systems at gauge orders 7 and 4")
    if not (isinstance(h.get("max_direct_scaled_error"), float) and isinstance(s.get("max_direct_scaled_error"), float)
            and max(h["max_direct_scaled_error"], s["max_direct_scaled_error"]) == m.get("max_direct_scaled_error") < 4e-189):
        fails.append("finding (c) direct large-mass agreement not below 4e-189 scaled")
    if m.get("uniquely_determined") is not True or m.get("hidden_free_parameter") is not False:
        fails.append("finding (c) uniqueness claim changed")
    if not (min(h.get("min_singular_value_ratio", 0), s.get("min_singular_value_ratio", 0)) > 0.1):
        fails.append("finding (c) singular-value ratio too small")
    # (d) shared bank and unused tails
    t = f.get(FINDING_KEYS[3], {})
    mg, sa = t.get("merged_vs_batchC1_bank", {}), t.get("standalone_block249_closure_vs_batchC1_bank", {})
    compared += 4
    if (mg.get("checks"), mg.get("shortfalls")) != (SHARED_BANK["merged_checks"], 0):
        fails.append("finding (d) merged bank comparison changed")
    if (sa.get("checks"), sa.get("shortfalls"), sa.get("order"), sa.get("masters"), sa.get("through_plus_four_shortfalls")) != \
            (SHARED_BANK["standalone_checks"], SHARED_BANK["standalone_excesses"], 15, SHARED_BANK["standalone_masters"], 0):
        fails.append("finding (d) stand-alone closure tail diagnostic changed")
    if [x.get("master") for x in t.get("unused_plus_four_excesses", [])] != SHARED_BANK["plus_four_masters"] or \
            t.get("highest_order_used_by_masters_104_105") != 2:
        fails.append("finding (d) unused +4 excesses changed")
    if t.get("certification") != "No certification of unused high-order master tails.":
        fails.append("finding (d) certification statement changed")
    # (e) single-implementation exporter
    ex = f.get(FINDING_KEYS[4], {}).get("per_graph", {})
    for n, pin in EXPORTER.items():
        compared += 2
        if ex.get(n) != pin:
            fails.append("finding (e) exporter record of %s changed" % n)
        if names.get(n, {}).get("exporter_numerator_checks") != pin:
            fails.append("graph %s exporter checks differ from finding (e)" % n)
    # (f) independent verification
    iv = f.get(FINDING_KEYS[5], {})
    compared += 2
    if {k: iv.get(k, {}).get("count") for k in INDEPENDENT} != {k: v[0] for k, v in INDEPENDENT.items()} or \
            {k: iv.get(k, {}).get("failures") for k in INDEPENDENT} != {k: v[1] for k, v in INDEPENDENT.items()}:
        fails.append("finding (f) independent verification counts changed")
    if sum(g.get("independent_review", {}).get("ibp_coefficient_checks", 0) for g in r["graphs"]) != INDEPENDENT["ibp_coefficient_checks"][0]:
        fails.append("per-graph IBP coefficient checks do not add up to finding (f)")
    # (g) scope
    s = f.get(FINDING_KEYS[6], {})
    compared += 3
    if s.get("batchB_famid_closure") != "22 of 22" or s.get("batchB_famid_open") != []:
        fails.append("finding (g) batch B closure changed")
    if sorted(s.get("open_famid_targets", [])) != sorted(OPEN_FAMID):
        fails.append("finding (g) open targets changed")
    if s.get("block249_published") != ["D386"] or len(s.get("block249_open", [])) != 4:
        fails.append("finding (g) block-249 census changed")
    return fails, compared, {"new_master_indices": sum(len(v) for v in NEW_MASTERS.values()),
                             "rounding_rows_100_vs_160": len(PRECISION_ROWS), "rounding_rows_serialized_vs_160": len(SERIALIZED_ROWS),
                             "max_rounding_fraction_of_u_abs": max(x[5] for x in PRECISION_ROWS + SERIALIZED_ROWS),
                             "master_102_direct_agreement_scaled": m.get("max_direct_scaled_error"),
                             "independent_counts": {k: v[0] for k, v in INDEPENDENT.items()}}


def c_digests(ctx):
    fails, compared = [], 0
    man = ctx.json("manifest.json")
    pub = man.get("graph_values_sha256", {})
    seen = set()
    for g in ctx.json("results.json")["graphs"]:
        k = g["key"]["stable_id"] + "|" + g["key"]["cell"]
        seen.add(k)
        d = sha(canon(graph_block(g)))
        compared += 2
        if pub.get(k) != d:
            fails.append("values digest mismatch for %s" % g["display_name"])
        if PRODUCER_DIGESTS.get(k) != d:
            fails.append("values of %s differ from the producer results file (digest pinned in this verifier)" % g["display_name"])
    compared += 1
    if set(pub) != seen or set(PRODUCER_DIGESTS) != seen:
        fails.append("manifest.json digests name other keys than results.json")
    return fails, compared, {"graph_digests": len(pub),
                             "rule": "sha256 of compact sorted ASCII JSON of {values, eps1_beyond_science_orders, vanishing_orders_m8_to_m5}; equal graph by graph to the digest of the same block in the producer results file, pinned in this verifier"}


def c_format(ctx):
    fails, compared, zeros, n = [], 0, 0, 0
    for g in ctx.json("results.json")["graphs"]:
        for ch, o, e in entries(g):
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
            for ch, o, e in entries(g):
                n += 1
                tag = "%s %s eps^%d" % (g["display_name"], ch, o)
                u35, up = D(e["u_abs_35d"]), e["u_abs"]
                compared += 3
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
    return fails, compared, {"entries": n, "rule": "Decimal(u_abs) >= Decimal.from_float(float(u_abs)) >= Decimal(u_abs_35d) > 0; sum of printed parts <= u_abs_35d within 4-digit print rounding; u_rel = u_abs_35d/|z| within print rounding",
                             "worst_u_rel_print_deviation": format(worst_rel, ".3e")}


def c_zero(ctx):
    fails, compared, zeros = [], 0, 0
    with localcontext() as c:
        c.prec = PREC
        for g in ctx.json("results.json")["graphs"]:
            for ch, o, e in entries(g):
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
    for g in ctx.json("results.json")["graphs"]:
        for ch in CHARTS:
            for o in VANISHING:
                e = g["vanishing_orders_m8_to_m5"][ch][str(o)]
                compared += 1
                a, u = D(e["abs"]), D(e["u_abs"])
                if not (u > 0 and a <= u):
                    fails.append("%s %s eps^%d |value| %s exceeds u_abs %s" % (g["display_name"], ch, o, e["abs"], e["u_abs"]))
                worst = max(worst, a)
    return fails, compared, {"entries": N_GRAPHS * 4 * 4, "max_abs": format(worst, ".3e"),
                             "rule": "|value| <= u_abs for eps^-8..eps^-5 in all 4 charts (the producer serializes only |value| and u_abs at these orders)"}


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
    with localcontext() as c:
        c.prec = PREC
        for g in ctx.json("results.json")["graphs"]:
            known = {}
            for ch in CHARTS:
                known[ch] = {o: g["values"][ch][str(o)] for o in SCIENCE}
                known[ch][1] = g["eps1_beyond_science_orders"][ch]
            for a in CHARTS:
                for b in CHARTS:
                    if a == b:
                        continue
                    dc = F[b] - F[a]
                    gk = [D(1)]
                    for k in range(1, 12):
                        gk.append(gk[-1] * dc / k)
                    for n in SCIENCE + [1]:
                        tgt = known[b][n]
                        identities += 1
                        for comp in ("re", "im"):
                            t = D(0)
                            tol = D(tgt["u_abs_35d"])
                            for k in range(0, n + 9):
                                j = n - k
                                if j >= -4:
                                    t += gk[k] * D(known[a][j][comp])
                                    tol += abs(gk[k]) * D(known[a][j]["u_abs_35d"])
                                else:
                                    v = g["vanishing_orders_m8_to_m5"][a][str(j)]
                                    tol += abs(gk[k]) * (D(v["abs"]) * D("1.0005") + D(v["u_abs"]))
                            dev = abs(t - D(tgt[comp]))
                            compared += 1
                            if dev > tol:
                                fails.append("%s %s -> %s eps^%d %s: |transported - published| = %.3e > %.3e" % (
                                    g["display_name"], a, b, n, comp, dev, tol))
                            if tol:
                                worst = max(worst, dev / tol)
    return fails, compared, {"graphs": N_GRAPHS, "ordered_chart_pairs": 12, "complex_identities": identities,
                             "target_orders": "eps^-4..eps^1",
                             "worst_deviation_over_allowance": format(worst, ".3e"),
                             "rule": "series of exp((c_b - c_a) eps) times chart a equals chart b order by order; c(raw|mu=mt) = -2 gamma_E, c(exp|mu=mt) = 0, c(raw|mu2=1) = 2L - 2 gamma_E, c(exp|mu2=1) = 2L, L = ln(1/m_t^2); allowance = u(b) + sum_k |g_k| u(a) + sum over eps^-8..eps^-5 of |g_k| (|value| + u); 120-digit Decimal"}


_TREE = {}


def tree_scan(results):
    """Scan the sibling benchmark files once per process (in-tree only)."""
    root = Path(os.path.dirname(str(HERE)))
    if "v" in _TREE:
        return _TREE["v"]
    if not (root / SENTINEL / "catalogue_entries.json").is_file():
        _TREE["v"] = None
        return None
    prefixes = {}
    for g in results["graphs"]:
        for _, _, e in entries(g):
            if e["numerical_zero"]:
                continue
            for comp in ("re", "im"):
                m = sigdigits(e[comp])
                if len(m) >= 15:
                    prefixes[m[:15]] = (g["display_name"], m)
    keys = {(g["key"]["stable_id"], g["key"]["cell"]) for g in results["graphs"]}
    sids = sorted({k[0] for k in keys})
    run = re.compile(rb"[0-9.]{16,}")
    files = hits = maxc = coll = near = unreadable = 0
    mention_files = []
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
            if any(s.encode() in b for s in sids):
                mention_files.append(os.path.relpath(str(p), str(os.path.dirname(str(root)))).replace(os.sep, "/"))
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
                  "dashboard_key_collisions": coll, "stable_id_mention_files": sorted(mention_files)}
    return _TREE["v"]


def c_overlap(ctx):
    fails, compared = [], 0
    r = ctx.json("results.json")
    keys = {(g["key"]["stable_id"], g["key"]["cell"]) for g in r["graphs"]}
    seen, dup = {}, 0
    for g in r["graphs"]:
        for _, _, e in entries(g):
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
    compared += 5
    if z.get("value_overlaps_25_digits") != 0 or z.get("dashboard_key_collisions") != 0:
        fails.append("recorded overlap census is not zero")
    if not (isinstance(z.get("max_common_significant_digits_anywhere"), int) and z["max_common_significant_digits_anywhere"] < OVERLAP_DIGITS):
        fails.append("recorded maximum common digits not below %d" % OVERLAP_DIGITS)
    if z.get("files_scanned", 0) < MIN_FILES:
        fails.append("recorded overlap census covers too few files")
    if z.get("internal_duplicate_values_between_graphs") != 0:
        fails.append("recorded internal duplicates not zero")
    if z.get("stable_id_mention_files") != MENTION_FILES:
        fails.append("recorded stable-id mention files differ")
    measured = {"internal_duplicates": dup,
                "recorded_census": {k: z.get(k) for k in ("files_scanned", "value_overlaps_25_digits", "max_common_significant_digits_anywhere", "dashboard_key_collisions")}}
    if not ctx.control:
        t = tree_scan(r)
        if t is None:
            measured["tree_scan"] = "not available (standalone copy); recorded census checked"
        else:
            measured["tree_scan"] = {k: v for k, v in t.items() if k != "stable_id_mention_files"}
            compared += 4
            if t["value_overlaps_25_digits"] or t["dashboard_key_collisions"]:
                fails.append("in-tree scan: %d value overlaps, %d key collisions" % (t["value_overlaps_25_digits"], t["dashboard_key_collisions"]))
            if t["unreadable"]:
                fails.append("in-tree scan: %d unreadable files" % t["unreadable"])
            if t["max_common_significant_digits"] >= OVERLAP_DIGITS:
                fails.append("in-tree scan: a sibling number agrees in %d digits" % t["max_common_significant_digits"])
            # sibling files may name the stable ids only as open (not_started) listings, never with values
            extra = [p for p in t["stable_id_mention_files"] if p not in MENTION_FILES]
            if extra:
                fails.append("in-tree scan: stable ids also appear in %s" % extra)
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


def edit_json(files, name, fn, values=True):
    d = json.loads(files[name])
    fn(d)
    files[name] = dump(d)
    resign(files, values)


def edit_results(files, fn, values=True):
    edit_json(files, "results.json", fn, values)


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
    edit_results(files, lambda r: graph(r, "D1314")["values"]["raw|mu=mt"]["0"].__setitem__(
        "re", bump_last_digit(graph(r, "D1314")["values"]["raw|mu=mt"]["0"]["re"])), values=False)


def inj_value_resigned(files):
    edit_results(files, lambda r: graph(r, "D386")["values"]["exp|mu=mt"]["-1"].__setitem__(
        "re", bump_last_digit(graph(r, "D386")["values"]["exp|mu=mt"]["-1"]["re"])))


def inj_u_minus_1ulp(files):
    def f(r):
        e = graph(r, "D1314")["values"]["raw|mu=mt"]["0"]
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
        e = graph(r, "D386")["values"]["exp|mu=mt"]["0"]
        e["numerical_zero"] = True
        e["u_rel"] = None
    edit_results(files, f)


def inj_transport(files):
    edit_results(files, lambda r: shift(graph(r, "D1314")["values"]["exp|mu2=1"]["0"], "im", 50))


def inj_transport_qqbar(files):
    edit_results(files, lambda r: shift(graph(r, "D386")["values"]["raw|mu=mt"]["-1"], "re", 50))


def inj_transport_eps1(files):
    edit_results(files, lambda r: shift(graph(r, "D386")["eps1_beyond_science_orders"]["raw|mu2=1"], "re", 50))


def inj_missing_graph(files):
    edit_results(files, lambda r: r["graphs"].pop())


def inj_duplicate_graph(files):
    edit_results(files, lambda r: r["graphs"].__setitem__(-1, json.loads(json.dumps(r["graphs"][0]))))


def inj_cell_swap(files):
    def f(r):
        for g in r["graphs"]:
            if g["key"]["cell"].startswith("qqbar"):
                g["key"]["cell"] = "gg-two_loop_born-0"
                return
    edit_results(files, f)


def inj_open_target_released(files):
    def f(r):
        r["open_famid_targets"]["graphs"].append({"stable_id": graph(r, "D386")["key"]["stable_id"],
                                                   "cell": "qqbar-two_loop_born-0", "display_name": "D386"})
    edit_results(files, f)


def inj_internal_duplicate_value(files):
    def f(r):
        graph(r, "D386")["values"]["raw|mu=mt"]["0"]["re"] = graph(r, "D1314")["values"]["raw|mu=mt"]["0"]["re"]
    edit_results(files, f)


def inj_overlap_census(files):
    edit_results(files, lambda r: r["zero_overlap"].__setitem__("value_overlaps_25_digits", 1))


def inj_mention_files(files):
    edit_results(files, lambda r: r["zero_overlap"]["stable_id_mention_files"].pop())


def inj_missing_label(files):
    edit_results(files, lambda r: r["standing_labels"].pop())


def inj_graph_label(files):
    edit_results(files, lambda r: graph(r, "D1314")["labels"].pop(0))


def inj_additional_dropped(files):
    def f(r):
        graph(r, "D386")["additional_labels"].pop()
        r["additional_labels_by_graph"]["D386"].pop()
    edit_results(files, f)


def inj_additional_altered(files):
    def f(r):
        for lst in (graph(r, "D1314")["additional_labels"], r["additional_labels_by_graph"]["D1314"]):
            lst[0] = lst[0].replace("22 of 22", "21 of 22", 1)
    edit_results(files, f)


def inj_readme_label(files):
    edit_readme(files, STANDING_LABELS[4], "Independent numerator exporter.")


def inj_readme_additional(files):
    edit_readme(files, ADDITIONAL_LABELS["D386"][0], "Six-line top 249.", after="#### D386")


def inj_readme_scope(files):
    edit_readme(files, SCOPE_NOTE, "All block-249 graphs are released.")


def inj_review_unmet(files):
    edit_results(files, lambda r: r["review_failed_or_unmet_first"].pop())


def inj_credit(files):
    t = files["README.md"].decode("utf-8").replace(REVIEWER, "an independent reviewer")
    files["README.md"] = t.encode("utf-8")
    resign(files)


def inj_producer_credit(files):
    edit_results(files, lambda r: r.__setitem__("producer_model", "unknown"))


def inj_verdict(files):
    edit_results(files, lambda r: r.__setitem__("verdict", "PASS"))


def inj_eps_m5(files):
    def f(r):
        v = graph(r, "D386")["vanishing_orders_m8_to_m5"]["raw|mu=mt"]["-5"]
        v["abs"] = format(D(v["u_abs"]) * 3, ".3e")
    edit_results(files, f)


def inj_science_order_missing(files):
    edit_results(files, lambda r: graph(r, "D1314")["values"]["exp|mu=mt"].pop("-4"))


def inj_eps1_dropped(files):
    edit_results(files, lambda r: graph(r, "D386").__setitem__("eps1_beyond_science_orders", None))


def inj_schema(files):
    edit_results(files, lambda r: r.__setitem__("schema", r["schema"].replace("/v1", "/v0")))


def inj_finding(files):
    edit_results(files, lambda r: r["findings"].pop(FINDING_KEYS[2]))


def inj_precision_row_dropped(files):
    edit_results(files, lambda r: r["findings"][FINDING_KEYS[1]]["rows_100_vs_160_digits"].pop())


def inj_serialized_row_dropped(files):
    edit_results(files, lambda r: r["findings"][FINDING_KEYS[1]]["rows_serialized_vs_160_digits"].pop(0))


def inj_precision_ref_moved(files):
    def f(r):
        x = [y for y in r["findings"][FINDING_KEYS[1]]["rows_100_vs_160_digits"] if y["graph"] == "D386" and y["order"] == -1][0]
        x["value_160_digits"] = format(D(x["value_160_digits"]) + D("2e-102"), ".64e")
    edit_results(files, f)


def inj_serialized_ref_moved(files):
    def f(r):
        x = r["findings"][FINDING_KEYS[1]]["rows_serialized_vs_160_digits"][0]
        x["recomputed_160_digits"] = format(D(x["recomputed_160_digits"]) + D("1e-101"), ".64e")
    edit_results(files, f)


def inj_master102_shape(files):
    def f(r):
        x = r["findings"][FINDING_KEYS[2]]["regions"]["soft_gauge_order_4"]
        x["shape"] = [8, 7]
    edit_results(files, f)


def inj_master102_free(files):
    edit_results(files, lambda r: r["findings"][FINDING_KEYS[2]].__setitem__("hidden_free_parameter", True))


def inj_master102_agreement(files):
    def f(r):
        m = r["findings"][FINDING_KEYS[2]]
        m["regions"]["soft_gauge_order_4"]["max_direct_scaled_error"] = 3.9e-150
        m["max_direct_scaled_error"] = 3.9e-150
    edit_results(files, f)


def inj_tail_count(files):
    edit_results(files, lambda r: r["findings"][FINDING_KEYS[3]]["standalone_block249_closure_vs_batchC1_bank"].__setitem__("shortfalls", 1))


def inj_plus_four(files):
    edit_results(files, lambda r: r["findings"][FINDING_KEYS[3]]["unused_plus_four_excesses"].pop())


def inj_independent_count(files):
    edit_results(files, lambda r: r["findings"][FINDING_KEYS[5]]["ibp_coefficient_checks"].__setitem__("count", 179))


def inj_ode_count(files):
    edit_results(files, lambda r: r["findings"][FINDING_KEYS[5]]["ode_master_comparisons"].__setitem__("failures", 1))


def inj_binary64_changed(files):
    def f(r):
        graph(r, "D1314")["exporter_numerator_checks"]["binary64_check_worst_scaled_error"] = "9.000e-15"
        r["findings"][FINDING_KEYS[4]]["per_graph"]["D1314"]["binary64_check_worst_scaled_error"] = "9.000e-15"
    edit_results(files, f)


def inj_top_lines(files):
    edit_results(files, lambda r: graph(r, "D1314").__setitem__("lines", 6))


def inj_six_line_block(files):
    def f(r):
        g = graph(r, "D386")
        g["needed_master_blocks"] = [b for b in g["needed_master_blocks"] if b != 249]
    edit_results(files, f)


def inj_first_block249(files):
    edit_results(files, lambda r: r["findings"][FINDING_KEYS[0]].__setitem__("first_block_249_graph", "D1314"))


def inj_closure(files):
    def f(r):
        r["findings"][FINDING_KEYS[6]]["batchB_famid_closure"] = "21 of 22"
        r["findings"][FINDING_KEYS[6]]["batchB_famid_open"] = ["D1314"]
    edit_results(files, f)


def inj_counts(files):
    def f(d):
        d["dashboard_counts"]["after"]["total_complete"] += 1
    edit_json(files, "identity.json", f)


def inj_family_census(files):
    def f(d):
        d["family_census"]["open_after"] -= 1
    edit_json(files, "identity.json", f)


def inj_hygiene_tag(files):
    t = files["README.md"].decode("utf-8") + "\nReviewed under task astra" "-v40.\n"
    files["README.md"] = t.encode("utf-8")
    resign(files)


def inj_hygiene_alias(files):
    t = files["README.md"].decode("utf-8") + "\nCompared with the C" "1 bank.\n"
    files["README.md"] = t.encode("utf-8")
    resign(files)


def inj_hygiene_path(files):
    edit_results(files, lambda r: r.__setitem__("point", r["point"] + " (see /" "shared/x/run)"))


def inj_input_pin(files):
    man = json.loads(files["manifest.json"])
    k = sorted(man["inputs_sha256"])[0]
    man["inputs_sha256"][k] = "0" * 64
    files["manifest.json"] = dump(man)
    if "MANIFEST.sha256" in files:
        files["MANIFEST.sha256"] = "".join("%s  %s\n" % (sha(files[p]), p) for p in sorted(FILES)).encode()


INJECTS = {
    "manifest_tamper": (inj_manifest, "README.md changed without re-pinning"),
    "value_tamper": (inj_value, "last digit of one D1314 Re changed, MANIFEST re-pinned, value digests not"),
    "value_tamper_resigned": (inj_value_resigned, "last digit of one D386 Re changed and every digest re-pinned (producer digests pinned in the verifier)"),
    "u_abs_minus_1ulp": (inj_u_minus_1ulp, "printed u_abs of D1314 raw|mu=mt eps^0 lowered by one unit in the last place"),
    "zero_floor_breach": (inj_zero_floor, "numerical zero moved to twice its allowance"),
    "zero_flag_flip": (inj_zero_flag, "numerical_zero flag cleared on a numerical zero"),
    "zero_flag_set": (inj_zero_flag_set, "numerical_zero flag set on the nonzero D386 exp|mu=mt eps^0 entry"),
    "chart_transport_break": (inj_transport, "D1314 exp|mu2=1 eps^0 Im shifted by 50 u_abs, all digests re-pinned"),
    "qqbar_transport_break": (inj_transport_qqbar, "D386 raw|mu=mt eps^-1 Re shifted by 50 u_abs"),
    "eps1_transport_break": (inj_transport_eps1, "D386 raw|mu2=1 eps^1 Re shifted by 50 u_abs"),
    "missing_graph": (inj_missing_graph, "last graph removed"),
    "duplicate_graph": (inj_duplicate_graph, "last graph replaced by a copy of the first"),
    "cell_count_swap": (inj_cell_swap, "the qqbar graph relabelled as gg (2 + 0)"),
    "open_target_released": (inj_open_target_released, "D386 listed among the open FamId targets"),
    "internal_duplicate_value": (inj_internal_duplicate_value, "D386 raw|mu=mt eps^0 Re replaced by the D1314 value"),
    "overlap_census_altered": (inj_overlap_census, "recorded overlap census set to one overlap"),
    "mention_files_altered": (inj_mention_files, "one recorded stable-id mention file removed"),
    "missing_standing_label": (inj_missing_label, "sixth standing label removed from results.json"),
    "graph_label_dropped": (inj_graph_label, "D1314 drops its first standing label"),
    "additional_label_dropped": (inj_additional_dropped, "D386 drops its rounding label"),
    "additional_label_altered": (inj_additional_altered, "D1314 closure label changed from 22 of 22 to 21 of 22"),
    "readme_label_missing": (inj_readme_label, "fifth standing label removed from README.md"),
    "readme_additional_label_missing": (inj_readme_additional, "block-249 label removed from the README section of D386"),
    "readme_scope_note_missing": (inj_readme_scope, "concurrent-release scope note removed from README.md"),
    "review_unmet_item_dropped": (inj_review_unmet, "last review failed_or_unmet_first item removed from results.json"),
    "reviewer_credit_missing": (inj_credit, "independent reviewer credit removed from README.md"),
    "producer_credit_changed": (inj_producer_credit, "producer credit changed in results.json"),
    "verdict_changed": (inj_verdict, "verdict changed to PASS in results.json"),
    "eps_m5_breach": (inj_eps_m5, "eps^-5 |value| of D386 set to three times its allowance"),
    "science_order_missing": (inj_science_order_missing, "eps^-4 removed from one chart of D1314"),
    "eps1_dropped": (inj_eps1_dropped, "D386 supplementary eps^1 set to null"),
    "bad_schema": (inj_schema, "results.json schema version changed"),
    "finding_dropped": (inj_finding, "finding (c) master-102 boundary removed from results.json"),
    "precision_row_dropped": (inj_precision_row_dropped, "one 100-vs-160-digit rounding row removed from finding (b)"),
    "serialized_row_dropped": (inj_serialized_row_dropped, "one serialized-vs-160-digit rounding row removed from finding (b)"),
    "precision_reference_moved": (inj_precision_ref_moved, "D386 exp|mu=mt eps^-1 160-digit reference moved by 2 ULPs"),
    "serialized_reference_moved": (inj_serialized_ref_moved, "D1314 exp|mu=mt eps^-3 160-digit reference moved beyond 1.24e-53 of u_abs"),
    "master102_shape_altered": (inj_master102_shape, "master-102 soft system made non-square (8 x 7)"),
    "master102_free_parameter": (inj_master102_free, "master-102 finding claims a hidden free parameter"),
    "master102_agreement_altered": (inj_master102_agreement, "master-102 direct agreement weakened to 3.9e-150 scaled"),
    "tail_count_altered": (inj_tail_count, "stand-alone closure +15 excess count changed from 2 to 1"),
    "plus_four_excess_dropped": (inj_plus_four, "unused +4 excess of master 105 removed from finding (d)"),
    "independent_count_altered": (inj_independent_count, "independent IBP coefficient checks changed from 180 to 179"),
    "ode_failures_altered": (inj_ode_count, "independent ODE comparisons given one failure"),
    "binary64_value_changed": (inj_binary64_changed, "D1314 exporter binary64 check changed to 9.000e-15"),
    "top_lines_altered": (inj_top_lines, "D1314 top given 6 lines"),
    "block249_dropped": (inj_six_line_block, "six-line block 249 removed from D386"),
    "first_block249_graph_altered": (inj_first_block249, "D1314 named as the first block-249 graph"),
    "batchB_closure_altered": (inj_closure, "finding (g) claims 21 of 22 batch B graphs closed"),
    "recount_altered": (inj_counts, "identity.json post-release total changed to 2,440"),
    "family_census_altered": (inj_family_census, "identity.json family open count changed to 82"),
    "internal_tag_leak": (inj_hygiene_tag, "internal reviewer task tag inserted into README.md"),
    "internal_alias_leak": (inj_hygiene_alias, "internal bank alias inserted into README.md"),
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
        "scope": SUMMARY_SCOPE,
        "producer_model": PRODUCER,
        "independent_reviewer_model": REVIEWER,
        "verdict": VERDICT,
        "dispositions": {"release-with-label": N_GRAPHS, "release": 0, "withhold": 0},
        "post_dashboard_counts": [COUNTS["after"]["total_complete"], COUNTS["after"]["total_graphs"]],
        "review_failed_or_unmet_first": REVIEW_UNMET,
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
    print("ALL CHECKS PASSED: %d graphs (1 gg + 1 qqbar), 6 standing labels + per-graph additional labels, %d negative controls detected" % (N_GRAPHS, len(ncs)))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
