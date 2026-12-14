#!/usr/bin/env python3
"""Offline verifier for benchmarks/m8fe7e9b8b1-batchA-crossed-final18 (Python 3 standard library only;
an optional mpmath cross-check runs when mpmath happens to be importable and is skipped otherwise).

usage:
  python3 -B verify.py                 verify the package (exit 0 on success, 1 on any failure)
  python3 -B verify.py --inject MODE   apply one negative control in memory; the run must FAIL (exit 1)
  python3 -B verify.py --inject all    run every negative control; exit 0 only if every one is detected
  python3 -B verify.py --list-injects  list the negative-control modes
  python3 -B verify.py --write-summary write verification_summary.json (release steward only)

Nothing is written except by --write-summary. The package directory may be read-only. When the package
sits inside the repository's benchmarks/ directory, the cross-ID overlap guard also scans every sibling
file (gzip members included) and compares the 4 allow-listed p1 <-> p2 crossing pairs entry by entry with
the published FamId package; a standalone copy checks the pinned keys and the recorded census instead.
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
PACKAGE = "benchmarks/m8fe7e9b8b1-batchA-crossed-final18"
PREFIX = "m8fe7e9b8b1-batchA-crossed-final18"
# the two FamId packages of batch A; their presence marks an in-tree run
FAMID_PACKAGES = ["m8fe7e9b8b1-batchA-22graphs", "m8fe7e9b8b1-batchA-final9-famid"]
FAMID_FILE = "benchmarks/m8fe7e9b8b1-batchA-final9-famid/results.json"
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
# public chart name -> chart label of the producer results file (needed only for the producer-layout value digests)
PRODUCER_CHART = {"raw|mu=mt": "raw|mu=mt", "exp|mu=mt": "hv|mu=mt", "raw|mu2=1": "raw|mu=1", "exp|mu2=1": "hv|mu=1"}
SCIENCE = [-4, -3, -2, -1, 0]
VANISHING = [-8, -7, -6, -5]
CELLS = {"gg-two_loop_born-0": 16, "qqbar-two_loop_born-0": 2}
N_GRAPHS = 18
FAMILY = "M8fe7e9b8b1"
PRODUCER = "Claude Opus 5.5"
REVIEWER = "GPT 6.3 Astra"
VERDICT = "PASS-WITH-FINDINGS"
BANKS = ["FamHeavy", "FamBeam", "FamBeamHeavy"]
PERMS = {"FamHeavy": [[0, 1, 3, 2], "p3 <-> p4"], "FamBeam": [[1, 0, 2, 3], "p1 <-> p2"], "FamBeamHeavy": [[1, 0, 3, 2], "p1 <-> p2 and p3 <-> p4"]}
MT_NUM, MT_DEN = 3048725841497293, 17592186044416           # binary64(173.3) GeV, exact
GAMMA_E_50 = "0.57721566490153286060651209008240243104215933593992"
NEAR_MAX = 16          # an agreement in more than 16 significant digits is a match
FULL = 25              # a full component match (all prints carry 46 significant digits)
PREC = 120
HEX32 = re.compile(r"^[0-9a-f]{32}$")
SIG46 = re.compile(r"^-?[1-9]\.[0-9]{45}e[+-]?[0-9]+$")
ZERO46 = re.compile(r"^-?0\.0{45}e[+-]?[0-9]+$")
# public-text hygiene: internal paths, contact data, internal task tags, internal aliases and the bare scheme abbreviation
# (patterns are assembled from pieces so that this file does not contain them literally)
HYGIENE = [re.compile(p) for p in (
    "/" "shared", "/" "home/", "/" "common/", "/" "scratch", "/" "tmp/", "\\x40[A-Za-z0-9-]+\\.", "(?i)co-" "authored",
    "(?i)\\b(?:astra|neon|op[0-9a-z]*)-" "v[0-9]", "\\bop" "HH\\b", "\\bM8" "S1\\b", "(?i)libmod" "ibp", "\\bH" "V\\b",
    "(?<![A-Za-z0-9_])(?:P|W|PROD|OUT|ASTRA|A4" "1|F1" "0|F1" "8|C3" "5|M8" "S1)" "/", "\\bC3" "5\\b", "\\bM8" "A1\\b",
    "\\bF1" "8\\b", "\\bF1" "0\\b", "\\bA4" "1\\b", "(?i)\\bslu" "rm|\\bsba" "tch|\\bjob[_ ]?" "id", "(?i)task" "set",
    "(?i)live" "red", "(?i)\\bnat" "ive\\b", "(?i)\\bpar" "ent\\b", "(?i)ubel" "ix", "(?i)itph" "lies")]

STANDING_LABELS = ['Individual bare, unaveraged signed complex twice Born interference in GeV^-2 with unit couplings, binary64 mt = 173.3 GeV. No amplitude or cell '
 'sum claim.',
 'Science orders -4 through 0. Orders -8 through -5 test high poles. Order +1 is supplementary. The source hv chart denotes the exponential loop '
 'measure. mu=1 denotes mu squared of 1 GeV squared.',
 'Empirical u_abs includes ten times the alias estimate and excludes upstream binary64 kinematic rounding. Numerical zeros are consistent with zero '
 'within uncertainty.',
 'Single numerator exporter. Independent modular solves start from exported words. Two field evaluations provide probabilistic evidence.',
 'Certified crossed bank retained including the known FamBeam Fourier alias limitation. The four earlier 47.9-digit cases are inactive here.']
STANDING_NOTES = ['Seven numerical-zero components shift by more than 0.5 printed ULP when recomputed at higher precision: the real eps^-4 coefficients of D2992 '
 '(exp|mu=mt), D3032 (exp|mu=mt and raw|mu=mt), D3296 (exp|mu=mt and raw|mu=mt) and D3179 (exp|mu=mt and raw|mu=mt). All 7 are numerical zeros lying '
 'strictly inside u_abs (at most 1.718e-49 of the allowance).',
 'D3289 colour-pivot note: 7/7 applicable exporter negative controls are detected; the first colour pivot does not carry D3289 (its density x 9/8 '
 'variant changes 0 words), and perturbing carrying pivot 1 is detected. The same 7 of 8 attempted controls (7/7 applicable) hold for D3252, D3256, '
 'D3292 and D3296.',
 'FamBeam 47.9-digit standing note: the certified crossed FamBeam bank is retained with its known Fourier alias limitation; the 4 earlier 47.9-digit '
 'FamBeam cases (crossing-invariant masters i = 31, 63, 68 and 69) are inactive for the 11 FamBeam graphs here (none of these masters is active).',
 'Single numerator exporter standing label: the 18 exports share one numerator implementation; the independent modular solves start from the '
 'exported words, and two field evaluations provide probabilistic evidence.']
LABEL_RULE = ('Every graph inherits all 5 standing labels plus its per-graph additional_labels, taken from the certification release record as amended by the '
 'overlap addendum (which adds the 4 crossing-symmetry labels of D297, D308, D0790 and D0810). All 18 graphs are authorized 18/18 release-with-label '
 '(0 plain release, 0 withheld) using verbatim producer values from the pinned producer results file results_m8fe7_batchA_crossed_all18.json; the 3 '
 'crossed master banks (FamHeavy, FamBeam, FamBeamHeavy) in the pinned producer master bank masters_m8fe7_le4_crossed_hp.json remain '
 'certified-with-label (bank hash identical to the earlier certification).')
SCOPE_NOTE = ('Scope note: this package publishes the final 18 crossed-chart batch A graphs of M8fe7e9b8b1 (FamHeavy top-238 D2992 and D3032; FamBeam D1848, '
 'D1859, D0790, D0810, D297, D308, D3317, D3161, D3164, D3179, D3182; FamBeamHeavy D3289, D3252, D3292, D3256, D3296). With the 31 FamId graphs of '
 'benchmarks/m8fe7e9b8b1-batchA-22graphs and benchmarks/m8fe7e9b8b1-batchA-final9-famid and the 17 FamHeavy graphs of '
 'benchmarks/m8fe7e9b8b1-batchA-crossed17, all 66 of the 66 batch A graphs (tops with at most 4-line masters) are public (100.0%); 66 of the 140 '
 'n_l^0 graphs of M8fe7e9b8b1 are public and the other 74 (masters with 5 or more lines) remain open.')
ADDITIONAL_LABELS = {'D1848': ['Imaginary part consistent with zero at all tested orders.',
           'Substitution of either other crossed bank is indistinguishable within allowance.'],
 'D1859': ['Imaginary part consistent with zero at all tested orders.',
           'Substitution of either other crossed bank is indistinguishable within allowance.'],
 'D0790': ['Substitution of either other crossed bank is indistinguishable within allowance.',
           'D0790 and D0784 are distinct gg beam partners. Re(epsilon^-3) and Im(epsilon^-2) match in all four charts. Complex orders -2 through +1 '
           'differ.'],
 'D0810': ['Substitution of either other crossed bank is indistinguishable within allowance.',
           'D0810 and D0806 are distinct gg beam partners. Re(epsilon^-3) and Im(epsilon^-2) match in all four charts. Complex orders -2 through +1 '
           'differ.'],
 'D297': ['Substitution of either other crossed bank is indistinguishable within allowance.',
          'D297 = D291 exactly at archived500 in Q(epsilon) times beam-invariant masters. Distinct qqbar beam partners. Retain both graph identities '
          'and their own numerical uncertainties.'],
 'D308': ['Substitution of either other crossed bank is indistinguishable within allowance.',
          'D308 = D304 exactly at archived500 in Q(epsilon) times beam-invariant masters. Distinct qqbar beam partners. Retain both graph identities '
          'and their own numerical uncertainties.'],
 'D3317': [],
 'D3289': ['7/7 applicable controls detected. The first colour pivot does not carry this graph. Perturbing carrying pivot 1 is detected.'],
 'D2992': ['Imaginary part consistent with zero at all tested orders.',
           'Higher precision shifts a numerical zero by over half a printed ULP. See component audit.'],
 'D3032': ['Imaginary part consistent with zero at all tested orders.',
           'Higher precision shifts a numerical zero by over half a printed ULP. See component audit.'],
 'D3252': ['Imaginary part consistent with zero at all tested orders.',
           '7/7 applicable controls detected. The first colour pivot does not carry this graph. Perturbing carrying pivot 1 is detected.'],
 'D3256': ['Imaginary part consistent with zero at all tested orders.',
           '7/7 applicable controls detected. The first colour pivot does not carry this graph. Perturbing carrying pivot 1 is detected.'],
 'D3292': ['Imaginary part consistent with zero at all tested orders.',
           '7/7 applicable controls detected. The first colour pivot does not carry this graph. Perturbing carrying pivot 1 is detected.'],
 'D3296': ['Imaginary part consistent with zero at all tested orders.',
           'Higher precision shifts a numerical zero by over half a printed ULP. See component audit.',
           '7/7 applicable controls detected. The first colour pivot does not carry this graph. Perturbing carrying pivot 1 is detected.'],
 'D3161': ['Imaginary part consistent with zero at all tested orders.'],
 'D3164': ['Imaginary part consistent with zero at all tested orders.'],
 'D3179': ['Imaginary part consistent with zero at all tested orders.',
           'Higher precision shifts a numerical zero by over half a printed ULP. See component audit.'],
 'D3182': ['Imaginary part consistent with zero at all tested orders.']}
SYMMETRY_LABELS = {'D297': 'D297 = D291 exactly at archived500 in Q(epsilon) times beam-invariant masters. Distinct qqbar beam partners. Retain both graph identities '
         'and their own numerical uncertainties.',
 'D308': 'D308 = D304 exactly at archived500 in Q(epsilon) times beam-invariant masters. Distinct qqbar beam partners. Retain both graph identities '
         'and their own numerical uncertainties.',
 'D0790': 'D0790 and D0784 are distinct gg beam partners. Re(epsilon^-3) and Im(epsilon^-2) match in all four charts. Complex orders -2 through +1 '
          'differ.',
 'D0810': 'D0810 and D0806 are distinct gg beam partners. Re(epsilon^-3) and Im(epsilon^-2) match in all four charts. Complex orders -2 through +1 '
          'differ.'}
REVIEW_FAILED = ['All required numerical and algebraic tests passed. The 8 graph records carried over from the earlier production run differ literally in two '
 'provenance aliases only.',
 'The 18 exports share one numerator implementation. Five FamBeamHeavy graphs detect 7 of 8 attempted controls, all 7 applicable.',
 'Seven real epsilon^-4 components in four graphs differ by over half a printed ULP at higher precision. All are numerical zeros within allowance.']
ADDENDUM_FAILED = ['The literal zero cross-ID overlap gate failed. Amend R1 to zero previously published graph identities and 24 explained complex matches. No '
 'unexplained matches above 16 digits or crossing defect found.',
 'Precision 100 and 160 refer to arithmetic on stored master banks. The banks do not supply 100 or 160 accurate physical digits.']
REVIEW_RECORDS = [['certification release record', 'PASS-WITH-FINDINGS', '18 release-with-label, 0 plain release, 0 withhold'],
 ['overlap addendum (amends the certification release record)', 'PASS-WITH-FINDINGS', 'amended authorization 18/18 release-with-label, 0 withheld']]
CATALOGUE_OVERLAP = {'graph_id_overlap': 0,
 'disjoint_batchA_census': 66,
 'explained_full_complex_matches': 24,
 'explained_component_matches': 72,
 'unexplained_matches_above_16_digits': 0,
 'max_common_significant_digits_outside_explained': 16,
 'match_threshold_significant_digits': 17,
 'allow_listed_pairs': {'D297': 'D291', 'D308': 'D304', 'D0790': 'D0784', 'D0810': 'D0806'},
 'partner_file': 'benchmarks/m8fe7e9b8b1-batchA-final9-famid/results.json'}
STABLE_IDS = {'D1848': ['01111a923b13276d02a696b8f9876ec6', 'gg-two_loop_born-0'],
 'D1859': ['9fed3bfa50710ed704a6383f36778048', 'gg-two_loop_born-0'],
 'D0790': ['45aa743b5782685a45c566619cff6c3f', 'gg-two_loop_born-0'],
 'D0810': ['abec0646d9a642364ec9eaf8be99544f', 'gg-two_loop_born-0'],
 'D297': ['5a4b9d2cbe8661791e209b40f7741544', 'qqbar-two_loop_born-0'],
 'D308': ['b4c45f839c57b04940fd917ef26f8b00', 'qqbar-two_loop_born-0'],
 'D3317': ['9c90691038567708b7a89fada721c165', 'gg-two_loop_born-0'],
 'D3289': ['0e846c14b2df063635611eb65587afbb', 'gg-two_loop_born-0'],
 'D2992': ['1885e48acefeafa65d0b17626e1d9343', 'gg-two_loop_born-0'],
 'D3032': ['6a55206008a13f349e8c1896884b7dbd', 'gg-two_loop_born-0'],
 'D3252': ['e968f71272622422a9b3614780a2b4af', 'gg-two_loop_born-0'],
 'D3256': ['24d8005359eb4de00dddc4365d123f3d', 'gg-two_loop_born-0'],
 'D3292': ['b80ee385b29b9fc00edc4110cfa30bd9', 'gg-two_loop_born-0'],
 'D3296': ['dc9830cee3a3c13ea674da7f9aed896f', 'gg-two_loop_born-0'],
 'D3161': ['c469b468d54ae5243cf508aff489d7a9', 'gg-two_loop_born-0'],
 'D3164': ['171deac72e964e9cccd1e3888f58f361', 'gg-two_loop_born-0'],
 'D3179': ['24358ba8869e043aa8d9531da1943e57', 'gg-two_loop_born-0'],
 'D3182': ['8091510675166ecad8791ff42cb79177', 'gg-two_loop_born-0']}
CHART_OF = {'D2992': 'FamHeavy',
 'D3032': 'FamHeavy',
 'D1848': 'FamBeam',
 'D1859': 'FamBeam',
 'D0790': 'FamBeam',
 'D0810': 'FamBeam',
 'D297': 'FamBeam',
 'D308': 'FamBeam',
 'D3317': 'FamBeam',
 'D3161': 'FamBeam',
 'D3164': 'FamBeam',
 'D3179': 'FamBeam',
 'D3182': 'FamBeam',
 'D3289': 'FamBeamHeavy',
 'D3252': 'FamBeamHeavy',
 'D3292': 'FamBeamHeavy',
 'D3256': 'FamBeamHeavy',
 'D3296': 'FamBeamHeavy'}
CHART_GRAPHS = {'FamHeavy': ['D2992', 'D3032'],
 'FamBeam': ['D1848', 'D1859', 'D0790', 'D0810', 'D297', 'D308', 'D3317', 'D3161', 'D3164', 'D3179', 'D3182'],
 'FamBeamHeavy': ['D3289', 'D3252', 'D3292', 'D3256', 'D3296']}
TOPS = {'D1848': [4, 198],
 'D1859': [4, 198],
 'D0790': [5, 199],
 'D0810': [5, 199],
 'D297': [5, 199],
 'D308': [5, 199],
 'D3317': [5, 214],
 'D3289': [5, 214],
 'D2992': [6, 238],
 'D3032': [6, 238],
 'D3252': [5, 230],
 'D3256': [6, 238],
 'D3292': [5, 230],
 'D3296': [6, 238],
 'D3161': [5, 230],
 'D3164': [5, 230],
 'D3179': [6, 238],
 'D3182': [6, 238]}
PURELY_REAL = ['D1848', 'D1859', 'D2992', 'D3032', 'D3252', 'D3256', 'D3292', 'D3296', 'D3161', 'D3164', 'D3179', 'D3182']
INVARIANT = ['D1848', 'D1859', 'D0790', 'D0810', 'D297', 'D308']
C2 = {'D1848': 2.5958972984749464e-16,
 'D1859': 4.553497597742503e-16,
 'D0790': 1.6727933725411834e-15,
 'D0810': 1.7948308822458356e-15,
 'D297': 1.6803449675628441e-15,
 'D308': 3.1611795705811565e-15,
 'D3317': 1.6012259168122233e-15,
 'D3289': 2.535468212250232e-15,
 'D2992': 2.9640484425416822e-15,
 'D3032': 2.9012439246811332e-15,
 'D3252': 1.750242759511677e-15,
 'D3256': 3.702927783711959e-15,
 'D3292': 2.0710752738140736e-15,
 'D3296': 2.2910739198751987e-15,
 'D3161': 9.73209995277622e-15,
 'D3164': 2.544074745272003e-14,
 'D3179': 3.0674287098494574e-14,
 'D3182': 1.0080144725290719e-14}
EXPORTER_CONTROLS = {'D1848': [8, 8, 8],
 'D1859': [8, 8, 8],
 'D0790': [8, 8, 8],
 'D0810': [8, 8, 8],
 'D297': [8, 8, 8],
 'D308': [8, 8, 8],
 'D3317': [8, 8, 8],
 'D3289': [7, 7, 8],
 'D2992': [8, 8, 8],
 'D3032': [8, 8, 8],
 'D3252': [7, 7, 8],
 'D3256': [7, 7, 8],
 'D3292': [7, 7, 8],
 'D3296': [7, 7, 8],
 'D3161': [8, 8, 8],
 'D3164': [8, 8, 8],
 'D3179': [8, 8, 8],
 'D3182': [8, 8, 8]}
EXPORTER_TOTALS = {'C1_samples': 54,
 'C1_errors': 0,
 'C2_samples': 36,
 'max_C2': 3.0674287098494574e-14,
 'controls_attempted': 144,
 'controls_applicable': 139,
 'controls_detected': 139}
COLOUR_PIVOT = ['D3289', 'D3252', 'D3256', 'D3292', 'D3296']
HALF_ULP_LIST = [['D2992', 'exp|mu=mt', -4, 're', 1.7385613015578238e-50],
 ['D3032', 'exp|mu=mt', -4, 're', 7.747171088835929e-50],
 ['D3032', 'raw|mu=mt', -4, 're', 5.19608208065874e-50],
 ['D3296', 'exp|mu=mt', -4, 're', 4.1733434843306516e-50],
 ['D3296', 'raw|mu=mt', -4, 're', 3.5496727334422787e-50],
 ['D3179', 'exp|mu=mt', -4, 're', 1.71720207925997e-49],
 ['D3179', 'raw|mu=mt', -4, 're', 1.5333920367902392e-49]]
HALF_ULP_BOUND = '1.718e-49'
FINDING_KEYS = ['a_crossed_charts_and_batchA_closure',
 'b_crossed_master_banks_recertified',
 'c_reduction_tables_and_single_implementation_exporter',
 'd_high_precision_audit_transport_and_half_ulp_numerical_zeros',
 'e_purely_real_graphs_wrong_bank_and_negative_controls',
 'f_cross_id_overlap_audit_and_p1_p2_crossing_symmetries',
 'g_review_process_and_resources']
SCOPE_KEYS = ['covers_graphs',
 'batchA_graphs',
 'batchA_public_before',
 'batchA_public_after',
 'batchA_open_after',
 'family_graphs',
 'family_public_before',
 'family_public_after',
 'family_open_after']
SCOPE_NUMBERS = [18, 66, 48, 66, 0, 140, 48, 66, 74]
INVENTORY_CENSUS = {'files': 3957,
 'gzip': 1139,
 'unique_graphs': 66,
 'duplicates': 0,
 'census_matches': 66,
 'chart_counts': {'FamId': 31, 'FamHeavy': 19, 'FamBeam': 11, 'FamBeamHeavy': 5},
 'partition': [31, 17, 8, 10],
 'famid_sources': [22, 9],
 'carried_over_records_numerically_identical': 8,
 'published_value_overlaps_field': 'assigned 0 without a cross-ID digit scan; superseded by the overlap addendum (finding f)'}
BANK_KEYS = ['bank_hash_matches_prior_certification',
 'master_coefficients_equal_per_chart',
 'active_chart_masters',
 'active_ODE',
 'analytic_only',
 'completed_ODE_runs',
 'direct_checks',
 'directed_matches',
 'shortfalls']
BANK_NUMBERS = [True, 2610, 65, 63, 2, 280, 2590, 289, 0]
BANK_PER_CHART = {'FamHeavy': {'active_masters': 13,
              'crossing_invariant_masters': 3,
              'route_checks': 130,
              'route_bad': 0,
              'crossing_checks': 21,
              'crossing_bad': 0,
              'analytic_checks': 30,
              'analytic_bad': 0},
 'FamBeam': {'active_masters': 28,
             'crossing_invariant_masters': 16,
             'route_checks': 280,
             'route_bad': 0,
             'crossing_checks': 112,
             'crossing_bad': 0,
             'analytic_checks': 70,
             'analytic_bad': 0},
 'FamBeamHeavy': {'active_masters': 24,
                  'crossing_invariant_masters': 11,
                  'route_checks': 240,
                  'route_bad': 0,
                  'crossing_checks': 77,
                  'crossing_bad': 0,
                  'analytic_checks': 50,
                  'analytic_bad': 0}}
TABLE_KEYS = ['tables', 'primes', 'prime_overlap', 'words', 'table_terms_checked', 'graph_coefficients_checked', 'mismatches']
TABLE_NUMBERS = [['FB-h198', 'FB-h199', 'FB-h214', 'FB-h238r0', 'FBH-h214', 'FBH-h238', 'FH-h238'], 2, 0, 6300, 23662, 3132, 0]
AUDIT_KEYS = ['decimal_digits',
 'complex_rows',
 'science_rows',
 'high_poles',
 'supplementary',
 'zeros',
 'transport_tests',
 'component_shortfalls',
 'modulus_shortfalls',
 'propagated_bound_shortfalls',
 'outward_rounding_errors',
 'zero_floor_violations',
 'high_pole_violations',
 'transport_violations',
 'replay_decimal_components',
 'replay_mismatches']
AUDIT_NUMBERS = [[100, 150, 170], 720, 360, 288, 72, 384, 2160, 0, 0, 0, 0, 0, 0, 0, 1440, 0]
CONTROL_KEYS = ['wrong_bank_graphs_detected',
 'unit_entry_tampers_detected',
 'allowance_divided_by_ten_detected',
 'normalization_times_173_3_detected',
 'true_minus_i0_coefficients_rejecting_physical_sign',
 'true_minus_i0_coefficients']
CONTROL_NUMBERS = [12, 14, 18, 18, 26, 60]
OVERLAP_KEYS = ['graph_id_overlap',
 'disjoint_batchA_census',
 'explained_full_complex_matches',
 'explained_component_matches',
 'unexplained_matches_above_16_digits',
 'max_common_significant_digits_outside_explained']
OVERLAP_NUMBERS = [0, 66, 24, 72, 0, 16]
PROCESS_KEYS = ['review_cpu_s_metered', 'review_cpu_s_cap', 'addendum_cpu_s_measured', 'addendum_cpu_s_cap', 'remote_runs', 'cost_chf']
PROCESS_NUMBERS = [1495.36, 2520, 191.39, 1200, 0, '0.00']
ALLOW = {'D297': ['D291', 'b027c4082dc5d441acf007f3e38433a4', 'qqbar-two_loop_born-0'],
 'D308': ['D304', '73002dc6d69710b103c1c15b13597d60', 'qqbar-two_loop_born-0'],
 'D0790': ['D0784', '602cac75f1603c7e3462496a5a0384cb', 'gg-two_loop_born-0'],
 'D0810': ['D0806', '9b07fe8b7d14bf6a0a675bb86e13504b', 'gg-two_loop_born-0']}
PAIR_COMPONENTS = {'D297': [['exp|mu2=1', '-1', 'im'],
          ['exp|mu2=1', '-1', 're'],
          ['exp|mu2=1', '-2', 're'],
          ['exp|mu2=1', '0', 'im'],
          ['exp|mu2=1', '0', 're'],
          ['exp|mu2=1', '1', 'im'],
          ['exp|mu2=1', '1', 're'],
          ['exp|mu=mt', '-1', 'im'],
          ['exp|mu=mt', '-1', 're'],
          ['exp|mu=mt', '-2', 're'],
          ['exp|mu=mt', '0', 'im'],
          ['exp|mu=mt', '0', 're'],
          ['exp|mu=mt', '1', 'im'],
          ['exp|mu=mt', '1', 're'],
          ['raw|mu2=1', '-1', 'im'],
          ['raw|mu2=1', '-1', 're'],
          ['raw|mu2=1', '-2', 're'],
          ['raw|mu2=1', '0', 'im'],
          ['raw|mu2=1', '0', 're'],
          ['raw|mu2=1', '1', 'im'],
          ['raw|mu2=1', '1', 're'],
          ['raw|mu=mt', '-1', 'im'],
          ['raw|mu=mt', '-1', 're'],
          ['raw|mu=mt', '-2', 're'],
          ['raw|mu=mt', '0', 'im'],
          ['raw|mu=mt', '0', 're'],
          ['raw|mu=mt', '1', 'im'],
          ['raw|mu=mt', '1', 're']],
 'D308': [['exp|mu2=1', '-1', 'im'],
          ['exp|mu2=1', '-1', 're'],
          ['exp|mu2=1', '-2', 're'],
          ['exp|mu2=1', '0', 'im'],
          ['exp|mu2=1', '0', 're'],
          ['exp|mu2=1', '1', 'im'],
          ['exp|mu2=1', '1', 're'],
          ['exp|mu=mt', '-1', 'im'],
          ['exp|mu=mt', '-1', 're'],
          ['exp|mu=mt', '-2', 're'],
          ['exp|mu=mt', '0', 'im'],
          ['exp|mu=mt', '0', 're'],
          ['exp|mu=mt', '1', 'im'],
          ['exp|mu=mt', '1', 're'],
          ['raw|mu2=1', '-1', 'im'],
          ['raw|mu2=1', '-1', 're'],
          ['raw|mu2=1', '-2', 're'],
          ['raw|mu2=1', '0', 'im'],
          ['raw|mu2=1', '0', 're'],
          ['raw|mu2=1', '1', 'im'],
          ['raw|mu2=1', '1', 're'],
          ['raw|mu=mt', '-1', 'im'],
          ['raw|mu=mt', '-1', 're'],
          ['raw|mu=mt', '-2', 're'],
          ['raw|mu=mt', '0', 'im'],
          ['raw|mu=mt', '0', 're'],
          ['raw|mu=mt', '1', 'im'],
          ['raw|mu=mt', '1', 're']],
 'D0790': [['exp|mu2=1', '-2', 'im'],
           ['exp|mu2=1', '-3', 're'],
           ['exp|mu=mt', '-2', 'im'],
           ['exp|mu=mt', '-3', 're'],
           ['raw|mu2=1', '-2', 'im'],
           ['raw|mu2=1', '-3', 're'],
           ['raw|mu=mt', '-2', 'im'],
           ['raw|mu=mt', '-3', 're']],
 'D0810': [['exp|mu2=1', '-2', 'im'],
           ['exp|mu2=1', '-3', 're'],
           ['exp|mu=mt', '-2', 'im'],
           ['exp|mu=mt', '-3', 're'],
           ['raw|mu2=1', '-2', 'im'],
           ['raw|mu2=1', '-3', 're'],
           ['raw|mu=mt', '-2', 'im'],
           ['raw|mu=mt', '-3', 're']]}
EXPLAINED = [['D0790', 'exp|mu2=1', '-2', 'im'],
 ['D0790', 'exp|mu2=1', '-3', 're'],
 ['D0790', 'exp|mu=mt', '-2', 'im'],
 ['D0790', 'exp|mu=mt', '-3', 're'],
 ['D0790', 'raw|mu2=1', '-2', 'im'],
 ['D0790', 'raw|mu2=1', '-3', 're'],
 ['D0790', 'raw|mu=mt', '-2', 'im'],
 ['D0790', 'raw|mu=mt', '-3', 're'],
 ['D0810', 'exp|mu2=1', '-2', 'im'],
 ['D0810', 'exp|mu2=1', '-3', 're'],
 ['D0810', 'exp|mu=mt', '-2', 'im'],
 ['D0810', 'exp|mu=mt', '-3', 're'],
 ['D0810', 'raw|mu2=1', '-2', 'im'],
 ['D0810', 'raw|mu2=1', '-3', 're'],
 ['D0810', 'raw|mu=mt', '-2', 'im'],
 ['D0810', 'raw|mu=mt', '-3', 're'],
 ['D297', 'exp|mu2=1', '-1', 'im'],
 ['D297', 'exp|mu2=1', '-1', 're'],
 ['D297', 'exp|mu2=1', '-2', 're'],
 ['D297', 'exp|mu2=1', '0', 'im'],
 ['D297', 'exp|mu2=1', '0', 're'],
 ['D297', 'exp|mu2=1', '1', 'im'],
 ['D297', 'exp|mu2=1', '1', 're'],
 ['D297', 'exp|mu=mt', '-1', 'im'],
 ['D297', 'exp|mu=mt', '-1', 're'],
 ['D297', 'exp|mu=mt', '-2', 're'],
 ['D297', 'exp|mu=mt', '0', 'im'],
 ['D297', 'exp|mu=mt', '0', 're'],
 ['D297', 'exp|mu=mt', '1', 'im'],
 ['D297', 'exp|mu=mt', '1', 're'],
 ['D297', 'raw|mu2=1', '-1', 'im'],
 ['D297', 'raw|mu2=1', '-1', 're'],
 ['D297', 'raw|mu2=1', '-2', 're'],
 ['D297', 'raw|mu2=1', '0', 'im'],
 ['D297', 'raw|mu2=1', '0', 're'],
 ['D297', 'raw|mu2=1', '1', 'im'],
 ['D297', 'raw|mu2=1', '1', 're'],
 ['D297', 'raw|mu=mt', '-1', 'im'],
 ['D297', 'raw|mu=mt', '-1', 're'],
 ['D297', 'raw|mu=mt', '-2', 're'],
 ['D297', 'raw|mu=mt', '0', 'im'],
 ['D297', 'raw|mu=mt', '0', 're'],
 ['D297', 'raw|mu=mt', '1', 'im'],
 ['D297', 'raw|mu=mt', '1', 're'],
 ['D308', 'exp|mu2=1', '-1', 'im'],
 ['D308', 'exp|mu2=1', '-1', 're'],
 ['D308', 'exp|mu2=1', '-2', 're'],
 ['D308', 'exp|mu2=1', '0', 'im'],
 ['D308', 'exp|mu2=1', '0', 're'],
 ['D308', 'exp|mu2=1', '1', 'im'],
 ['D308', 'exp|mu2=1', '1', 're'],
 ['D308', 'exp|mu=mt', '-1', 'im'],
 ['D308', 'exp|mu=mt', '-1', 're'],
 ['D308', 'exp|mu=mt', '-2', 're'],
 ['D308', 'exp|mu=mt', '0', 'im'],
 ['D308', 'exp|mu=mt', '0', 're'],
 ['D308', 'exp|mu=mt', '1', 'im'],
 ['D308', 'exp|mu=mt', '1', 're'],
 ['D308', 'raw|mu2=1', '-1', 'im'],
 ['D308', 'raw|mu2=1', '-1', 're'],
 ['D308', 'raw|mu2=1', '-2', 're'],
 ['D308', 'raw|mu2=1', '0', 'im'],
 ['D308', 'raw|mu2=1', '0', 're'],
 ['D308', 'raw|mu2=1', '1', 'im'],
 ['D308', 'raw|mu2=1', '1', 're'],
 ['D308', 'raw|mu=mt', '-1', 'im'],
 ['D308', 'raw|mu=mt', '-1', 're'],
 ['D308', 'raw|mu=mt', '-2', 're'],
 ['D308', 'raw|mu=mt', '0', 'im'],
 ['D308', 'raw|mu=mt', '0', 're'],
 ['D308', 'raw|mu=mt', '1', 'im'],
 ['D308', 'raw|mu=mt', '1', 're']]
PREVIOUS_KEYS = [['00be68924160314e9968afc211d38d43', 'gg-two_loop_born-0'],
 ['04491bdcfb1acca871455ed0fa73220d', 'gg-two_loop_born-0'],
 ['08c1afb56ee50a6de6363e194f9e8c4a', 'gg-two_loop_born-0'],
 ['0d5fcfe929e8095171c49ce8385f3bca', 'gg-two_loop_born-0'],
 ['1a4ae7df2c770bc5d9e6dae91ab633ae', 'gg-two_loop_born-0'],
 ['1a770237fde102ae970480b97a951131', 'qqbar-two_loop_born-0'],
 ['1be31f3189dc9ee3987fccfd9535ab18', 'gg-two_loop_born-0'],
 ['26e7042efd035b1c47b67d75eac32a17', 'gg-two_loop_born-0'],
 ['2c3f1ea7013ca00754dd8fbbf51c9d34', 'gg-two_loop_born-0'],
 ['36fcfad3610e7f8fc90f9dc9afc97afc', 'gg-two_loop_born-0'],
 ['372776e6b6c34852b244134b376cfda5', 'qqbar-two_loop_born-0'],
 ['43b4574d9b9537f8aedc5ae469a01f77', 'gg-two_loop_born-0'],
 ['43eb040d46806fb33597d610ec58ee3a', 'qqbar-two_loop_born-0'],
 ['48150c150a428766dc513532e21fa1dd', 'qqbar-two_loop_born-0'],
 ['55dac56fcc855f0f8a939b534a6c65d2', 'qqbar-two_loop_born-0'],
 ['5b406c7d5fbff2b5f2efc40f9371811c', 'gg-two_loop_born-0'],
 ['602cac75f1603c7e3462496a5a0384cb', 'gg-two_loop_born-0'],
 ['66d232f8c21ced6d12091e965db696fc', 'qqbar-two_loop_born-0'],
 ['69d6a5e46f42aa61b751ae9b3f9325d2', 'gg-two_loop_born-0'],
 ['6e2327d31efc5ad9bcfdca7927f02f3a', 'gg-two_loop_born-0'],
 ['73002dc6d69710b103c1c15b13597d60', 'qqbar-two_loop_born-0'],
 ['756e301b96f4b235afc45efa456dfc20', 'gg-two_loop_born-0'],
 ['7af5d401f19658bb040eb271b6ff71f4', 'gg-two_loop_born-0'],
 ['7f170aac7bc29e557ba5d7f02e9c9c74', 'gg-two_loop_born-0'],
 ['80c7e1a152ff2b59340efe8b42f5e100', 'gg-two_loop_born-0'],
 ['821399414838a721bdea02fb29dc17f8', 'gg-two_loop_born-0'],
 ['881265a91cad18b5cdd979e7d5f11a08', 'gg-two_loop_born-0'],
 ['92fe18e5d2db46126bd8f180520ff43f', 'gg-two_loop_born-0'],
 ['9b07fe8b7d14bf6a0a675bb86e13504b', 'gg-two_loop_born-0'],
 ['9e2336ee0de6cefb18eef67f9f079752', 'gg-two_loop_born-0'],
 ['a6096d4770a41f93d5ebf2da51ab7434', 'gg-two_loop_born-0'],
 ['a804e0a8862e808365261a149230a586', 'qqbar-two_loop_born-0'],
 ['afdc671d077932f9c0822b7cfc760e12', 'gg-two_loop_born-0'],
 ['b027c4082dc5d441acf007f3e38433a4', 'qqbar-two_loop_born-0'],
 ['c0ed4906f40eb59e99b727ca8bc8a7bf', 'gg-two_loop_born-0'],
 ['cd061fdad08ffb022634c986ada6de7f', 'gg-two_loop_born-0'],
 ['ceda5475c88a4d631a0f0ad399ea7ffc', 'gg-two_loop_born-0'],
 ['d4a8b8d41bdc8cb37884903945aa38ce', 'qqbar-two_loop_born-0'],
 ['df81138ff4887f81d0604e01aecad028', 'qqbar-two_loop_born-0'],
 ['e254016a304c10f1e15d29e21b751240', 'gg-two_loop_born-0'],
 ['e299e8b5e064c5402bc9dce62d37254f', 'gg-two_loop_born-0'],
 ['e8684caa3f396ee0a21c6ad358fd4c0d', 'gg-two_loop_born-0'],
 ['f1f3925e1229c6f74287e65b15cea62a', 'gg-two_loop_born-0'],
 ['f23f2225692afe8a433f57b163abd7b5', 'qqbar-two_loop_born-0'],
 ['f5c0b06f2ef9642d4416f8d92dbf42ac', 'gg-two_loop_born-0'],
 ['f7495afe6737a1103a17a142b39b0cc5', 'gg-two_loop_born-0'],
 ['f8a3e59416fb47dcc0170c298e22b31b', 'gg-two_loop_born-0'],
 ['fe75820a3dbd62f4c88fd264fae36459', 'gg-two_loop_born-0']]
PENDING = [['benchmarks/m8fe7e9b8b1-batchA-crossed17', 17, 0], ['benchmarks/m0d83a1568c-batchC2-6line-2graphs', 2, 0]]
COUNTS = {'before': {'total_complete': 2439, 'total_graphs': 4482, 'gg-two_loop_born-0': [1540, 3313], 'qqbar-two_loop_born-0': [369, 639]},
 'after': {'total_complete': 2457, 'total_graphs': 4482, 'gg-two_loop_born-0': [1556, 3313], 'qqbar-two_loop_born-0': [371, 639]}}
PRODUCER_DIGESTS = {'01111a923b13276d02a696b8f9876ec6|gg-two_loop_born-0': '5e96d46769d996ccbd01c24041df1f693724816798f50accd58d8325a726855d',
 '9fed3bfa50710ed704a6383f36778048|gg-two_loop_born-0': '96a12e9ee287513bda11d9a60c031b93e21fe85e6d0628083ec36722db423145',
 '45aa743b5782685a45c566619cff6c3f|gg-two_loop_born-0': '1c578c9f822d825e19fd10668ef2b15ed6a4cc9a1cd2786520a21103bb579efc',
 'abec0646d9a642364ec9eaf8be99544f|gg-two_loop_born-0': 'b9e39f47f64c53e82351978d5a5c8480749b9780f2216fe43c3ab149d8173a45',
 '5a4b9d2cbe8661791e209b40f7741544|qqbar-two_loop_born-0': 'a693a94069cade4543ff64492faa448391f347a8908c34651db5f7813f71dede',
 'b4c45f839c57b04940fd917ef26f8b00|qqbar-two_loop_born-0': '8e075230a3c0ecbdd3f06c277030e4c104ca4549d6d8d069d66809da2ea5a5b5',
 '9c90691038567708b7a89fada721c165|gg-two_loop_born-0': 'abe28f30ce83a0819ed0d1b00b01385d0057d8ccdeb4cc39c0bd276f021fc195',
 '0e846c14b2df063635611eb65587afbb|gg-two_loop_born-0': '149f49f1b0d3fd43731422e07273f0e32866d53e965d46b3de79109eb5808203',
 '1885e48acefeafa65d0b17626e1d9343|gg-two_loop_born-0': '728c95624effd0fe63277a08d737b966080088533796f499393288574d77577a',
 '6a55206008a13f349e8c1896884b7dbd|gg-two_loop_born-0': '6c6e5961d212bcecbdfe85f70e2349ec10eaa63a9f3a7f6c3ff845baa4e4c207',
 'e968f71272622422a9b3614780a2b4af|gg-two_loop_born-0': '96abf04bbefb51d2249c1208dfe10bcd813f8b2ba5c85c221d9a02a184590180',
 '24d8005359eb4de00dddc4365d123f3d|gg-two_loop_born-0': '99fd23480f1e0ca5a70a21042602f08f14fa4a2599100ffb48a8c27c43c50bf8',
 'b80ee385b29b9fc00edc4110cfa30bd9|gg-two_loop_born-0': '90a29ae163a438ff4044f7ab30a8f0f5974d59dcc7737dac3f46f64ecafa64a6',
 'dc9830cee3a3c13ea674da7f9aed896f|gg-two_loop_born-0': 'ed8b98bcd8054f83b09e4a2fe06cef81f75e20b336e7377455c66e334bc294f5',
 'c469b468d54ae5243cf508aff489d7a9|gg-two_loop_born-0': '04e079dd1d596d27a5d509e4f6ea317e7784de046639dd5f66b9e886a2e0a79f',
 '171deac72e964e9cccd1e3888f58f361|gg-two_loop_born-0': '2d373a8e3d6ec7f6c8fb022fbe25ec5de2eebcb6f72d36a44cde73139eca53df',
 '24358ba8869e043aa8d9531da1943e57|gg-two_loop_born-0': 'c04975d59ec36fc69550d6a1012a9038e1b9599830e53a3e8229346ff978b9d4',
 '8091510675166ecad8791ff42cb79177|gg-two_loop_born-0': 'a0e5b11d161af618e7f347b1ff0ab00c110b39628a52b08339e86710e6f16839'}
INPUT_PINS = {'producer_results': '0d64bbe76bd3132c914b680032a8dfe4153cfe69b9ae983a8f385367effe9a76',
 'producer_milestone': 'cb9a4c2d5c283488235281221af207e559f326934224ba7504dbfd3a8b66ead4',
 'producer_masters_crossed': 'ec9f1289b3dff671e7aef61fee378a9d0c1a1eb31f359501e06908ca2fca5853',
 'review_milestone': '1d7dfd6b4af6e74131546df935bf5e00784cc4f9d39b51f46718bcb948f60e14',
 'review_release': 'a8259245e667f92c3a61addf0fdfbf81f1e7a99993827a5dce70f001d86e791c',
 'addendum_release': 'f95caf296504ef79df275639b4f77256b6b34af4e1e2678f4de579a9ffbfce39',
 'addendum_milestone': 'f588395f8796a7d6aef6c22b4e9e3f17b2a480d25ae4af80c44174f7f561303c',
 'overlap_blocker': 'cf675ee8fd815caec63060b5ff4c78acfb527e76581d0d6ae20e6125c2199922'}
INPUT_CONTENT_PINS = {'producer_results': 'e9c69323a840b01f31da3d638b2146eef493f684060af879d3d1f364ef40b82d',
 'producer_milestone': '275175902823aeaba06b55a72ef9eff13cf807c987695a11ceb92238673f371a',
 'producer_masters_crossed': 'b27df1fbabb5f2de4146b97419092c866a96ed32ccbcff0f2418394e32d553ed',
 'review_milestone': '13169bf476faa2d4114ba4c353f0b9480be0cf0a7c3416cf32b7efc09dd2de5e',
 'review_release': '857d0eee7c503a668ff5413016a702c83463e8cca8a055382845658c493fe2d4',
 'addendum_release': '959714ae9eb1fceae72b2700215b09f75b68bba7cfe32fb1bcd2ad57ee95cd7e',
 'addendum_milestone': 'f6d900d99b9c62a2e7517cecea52cb00ff77f8c8ee2556f39a8eb8b3d30f343f'}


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


def lcp(a, b):
    k, n = 0, min(len(a), len(b))
    while k < n and a[k] == b[k]:
        k += 1
    return k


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
    def __init__(self, files, write_mode=False, control=False, extra=None):
        self.files = files
        self.write_mode = write_mode
        self.control = control
        self.extra = extra or {}          # virtual sibling files (negative controls of the overlap guard)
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
    compared += 2
    if man.get("inputs_sha256") != INPUT_PINS:
        fails.append("manifest.json input pins differ from the pinned producer and review inputs")
    if man.get("inputs_content_sha256") != INPUT_CONTENT_PINS:
        fails.append("manifest.json input content pins differ")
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
    need = ["schema", "package", "producer_model", "reviewer_model", "release_steward_model", "verdict", "review_records",
            "review_failed_or_unmet_first", "addendum_failed_or_unmet_first", "dispositions", "master_bank_certification",
            "crossing", "family", "point", "m_t_GeV_exact", "quantity", "normalisation", "conventions", "uncertainty",
            "standing_labels", "label_rule", "additional_labels_by_graph", "symmetry_labels", "scope_note",
            "public_text_transformations", "findings", "zero_overlap", "graphs"]
    for k in need:
        compared += 1
        if k not in r:
            fails.append("results.json lacks %s" % k)
    gneed = ["key", "display_name", "integral_family", "integral_chart", "lines", "top_mask", "exact_zero", "disposition",
             "labels", "additional_labels", "crossing", "purely_real_within_u", "chart_swap_insensitive_within_u",
             "values", "eps1_beyond_science_orders", "vanishing_orders_m8_to_m5",
             "exporter_numerator_checks", "independent_review", "dashboard_move", "crossing_symmetry_partner"]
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
                             "science_orders": "eps^-4..eps^0", "kept_orders": "eps^-8..eps^1 (eps^1 supplementary, present on all 18)"}


def c_identity(ctx):
    fails, compared = [], 0
    r, idn, cat = ctx.json("results.json"), ctx.json("identity.json"), ctx.json("catalogue_entries.json")
    gs = r["graphs"]
    keys = [(g["key"]["stable_id"], g["key"]["cell"]) for g in gs]
    compared += 1
    if len(gs) != N_GRAPHS:
        fails.append("graph count %d != %d" % (len(gs), N_GRAPHS))
    by_cell, by_chart = {}, {}
    for g in gs:
        sid, cell, n = g["key"]["stable_id"], g["key"]["cell"], g["display_name"]
        by_cell[cell] = by_cell.get(cell, 0) + 1
        by_chart.setdefault(g.get("integral_chart"), []).append(n)
        compared += 7
        if not HEX32.match(sid):
            fails.append("stable_id %r is not 32 hex" % sid)
        if STABLE_IDS.get(n) != [sid, cell]:
            fails.append("graph %s key (%s, %s) is not the reviewed key" % (n, sid, cell))
        ch = CHART_OF.get(n)
        if g.get("integral_family") != FAMILY or g.get("integral_chart") != ch:
            fails.append("graph %s family/chart %r/%r" % (n, g.get("integral_family"), g.get("integral_chart")))
        if ch and [g.get("crossing", {}).get("external_leg_perm"), g.get("crossing", {}).get("swap")] != PERMS[ch]:
            fails.append("graph %s crossing %r" % (n, g.get("crossing")))
        if TOPS.get(n) != [g.get("lines"), g.get("top_mask")]:
            fails.append("graph %s top lines/mask %r/%r" % (n, g.get("lines"), g.get("top_mask")))
        if g.get("exact_zero") is not False:
            fails.append("graph %s exact_zero flag %r" % (n, g.get("exact_zero")))
        if g.get("purely_real_within_u") is not (n in PURELY_REAL) or g.get("chart_swap_insensitive_within_u") is not (n in INVARIANT):
            fails.append("graph %s purely_real / chart-swap flags %r / %r" % (n, g.get("purely_real_within_u"), g.get("chart_swap_insensitive_within_u")))
    compared += 2
    if by_cell != CELLS:
        fails.append("per-cell counts %s != %s" % (by_cell, CELLS))
    if {k: sorted(v) for k, v in by_chart.items()} != {k: sorted(v) for k, v in CHART_GRAPHS.items()}:
        fails.append("per-chart graphs %s" % {k: len(v) for k, v in by_chart.items()})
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
    if (b["total_complete"], a["total_complete"], a["total_graphs"]) != (2439, 2457, 4482):
        fails.append("public two-loop recount %d -> %d / %d" % (b["total_complete"], a["total_complete"], a["total_graphs"]))
    pend = idn.get("pending_moves_of_previous_packages", [])
    compared += 1
    if [[p.get("package"), p.get("graphs"), p.get("overlap_with_this_package")] for p in pend] != PENDING:
        fails.append("pending packages %s" % [p.get("package") for p in pend])
    compared += 1
    if sum(p.get("graphs", 0) for p in pend) + idn.get("dashboard_snapshot_total_complete", -1) != b["total_complete"]:
        fails.append("snapshot + pending moves != recount baseline")
    fam = idn.get("family_census", {})
    compared += 2
    if (fam.get("public_before_this_package"), fam.get("this_package"), fam.get("public_after"), fam.get("open_after"),
            fam.get("dashboard_n_l0_graphs_of_family")) != (48, 18, 66, 74, 140):
        fails.append("family census %s" % {k: fam.get(k) for k in ("public_before_this_package", "this_package", "public_after", "open_after")})
    ba = fam.get("batchA", {})
    if (ba.get("graphs"), ba.get("public_after"), ba.get("open_after")) != (66, 66, 0) or \
            {k: (v.get("public"), v.get("total")) for k, v in ba.get("closure_by_chart", {}).items()} != \
            {"FamId": (31, 31), "FamHeavy": (19, 19), "FamBeam": (11, 11), "FamBeamHeavy": (5, 5)}:
        fails.append("batch A closure %s" % ba)
    d = r.get("dispositions", {})
    compared += 1
    if d != {"release-with-label": N_GRAPHS, "release": 0, "withhold": 0}:
        fails.append("dispositions %s" % d)
    compared += 2
    if r.get("master_bank_certification") != {k: "certified-with-label" for k in BANKS}:
        fails.append("master bank certification %s" % r.get("master_bank_certification"))
    if {k: [v.get("external_leg_perm"), v.get("swap")] for k, v in r.get("crossing", {}).get("charts", {}).items()} != PERMS:
        fails.append("results.json crossing %s" % r.get("crossing"))
    for g in gs:
        compared += 1
        if g.get("disposition") != "release-with-label":
            fails.append("graph %s disposition %r" % (g["display_name"], g.get("disposition")))
    return fails, compared, {"graphs": len(gs), "per_cell": by_cell, "per_chart": {k: len(v) for k, v in sorted(by_chart.items())},
                             "duplicates": len(keys) - len(set(keys)),
                             "public_two_loop_counts": "%d -> %d / %d (%.1f%% -> %.1f%%)" % (b["total_complete"], a["total_complete"], a["total_graphs"], 100.0 * b["total_complete"] / b["total_graphs"], 100.0 * a["total_complete"] / a["total_graphs"]),
                             "gg-two_loop_born-0": "%d -> %d / %d" % (b["gg-two_loop_born-0"][0], a["gg-two_loop_born-0"][0], a["gg-two_loop_born-0"][1]),
                             "qqbar-two_loop_born-0": "%d -> %d / %d" % (b["qqbar-two_loop_born-0"][0], a["qqbar-two_loop_born-0"][0], a["qqbar-two_loop_born-0"][1]),
                             "family_M8fe7e9b8b1_public": "48 -> 66 / 140 (74 open)", "batchA": "66 / 66 = 100.0%"}


def c_labels(ctx):
    fails, compared = [], 0
    r = ctx.json("results.json")
    readme = ctx.files.get("README.md", b"").decode("utf-8")
    compared += 6
    if r.get("standing_labels") != STANDING_LABELS:
        fails.append("results.json standing_labels differ from the 5 pinned labels")
    if r.get("additional_labels_by_graph") != ADDITIONAL_LABELS:
        fails.append("results.json additional_labels_by_graph differ from the certification and its addendum")
    if r.get("symmetry_labels") != SYMMETRY_LABELS:
        fails.append("results.json symmetry_labels differ from the addendum")
    if r.get("label_rule") != LABEL_RULE:
        fails.append("results.json label rule changed")
    if r.get("review_failed_or_unmet_first") != REVIEW_FAILED or r.get("addendum_failed_or_unmet_first") != ADDENDUM_FAILED:
        fails.append("results.json review failed_or_unmet_first lists changed")
    if [[x.get("record"), x.get("verdict"), x.get("authorization")] for x in r.get("review_records", [])] != REVIEW_RECORDS:
        fails.append("results.json review records changed")
    for n, lab in SYMMETRY_LABELS.items():
        compared += 1
        if lab not in ADDITIONAL_LABELS.get(n, []):
            fails.append("symmetry label of %s is not among its additional labels" % n)
    for g in r["graphs"]:
        compared += 2
        if g.get("labels") != STANDING_LABELS:
            fails.append("graph %s does not carry all 5 standing labels" % g.get("display_name"))
        if g.get("additional_labels") != ADDITIONAL_LABELS.get(g.get("display_name")):
            fails.append("graph %s additional labels differ from the certification" % g.get("display_name"))
    docs = [("results.json", r), ("README.md", None)]
    if not ctx.write_mode:
        docs.append(("verification_summary.json", ctx.json("verification_summary.json")))
    docs.append(("catalogue_entries.json", ctx.json("catalogue_entries.json")))
    for name, doc in docs:
        text = readme if doc is None else json.dumps(doc, ensure_ascii=False)
        if name == "verification_summary.json":
            compared += 4
            if doc.get("standing_labels") != STANDING_LABELS:
                fails.append("verification_summary.json standing_labels differ")
            if doc.get("additional_labels_by_graph") != ADDITIONAL_LABELS:
                fails.append("verification_summary.json additional labels differ")
            if doc.get("symmetry_labels") != SYMMETRY_LABELS:
                fails.append("verification_summary.json symmetry labels differ")
            if doc.get("scope_note") != SCOPE_NOTE:
                fails.append("verification_summary.json scope note differs")
        if name == "catalogue_entries.json":
            compared += 3
            lab = doc.get("labels", {})
            if lab.get("standing_labels") != STANDING_LABELS or lab.get("additional_labels_by_graph") != ADDITIONAL_LABELS or \
                    lab.get("symmetry_labels") != SYMMETRY_LABELS:
                fails.append("catalogue_entries.json labels differ")
            if lab.get("cross_id_overlap") != CATALOGUE_OVERLAP:
                fails.append("catalogue_entries.json cross-ID overlap record differs")
            if lab.get("standing_notes") != STANDING_NOTES:
                fails.append("catalogue_entries.json standing notes differ")
            continue
        for lab in STANDING_LABELS + [LABEL_RULE, SCOPE_NOTE] + STANDING_NOTES + REVIEW_FAILED + ADDENDUM_FAILED:
            compared += 1
            if lab not in text:
                fails.append("%s lacks label/rule/scope/note text %r" % (name, lab[:40]))
        for gname, labs in ADDITIONAL_LABELS.items():
            for lab in labs:
                compared += 1
                if lab not in text:
                    fails.append("%s lacks additional label of %s" % (name, gname))
        for who in (PRODUCER, REVIEWER, VERDICT, "certified-with-label", "18/18 release-with-label"):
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
    for k in FINDING_KEYS:
        compared += 1
        if ("(%s)" % k[0]) not in readme:
            fails.append("README.md lacks finding (%s)" % k[0])
    compared += 3
    if (r.get("producer_model"), r.get("reviewer_model"), r.get("verdict")) != (PRODUCER, REVIEWER, VERDICT):
        fails.append("results.json credits or verdict changed")
    return fails, compared, {"standing_labels": len(STANDING_LABELS), "standing_notes": len(STANDING_NOTES),
                             "additional_labels": sum(len(v) for v in ADDITIONAL_LABELS.values()),
                             "graphs_with_additional_labels": sum(1 for v in ADDITIONAL_LABELS.values() if v),
                             "symmetry_labels": sorted(SYMMETRY_LABELS),
                             "producer": PRODUCER, "reviewer": REVIEWER, "verdict": VERDICT,
                             "master_banks_certified_with_label": BANKS, "findings": len(FINDING_KEYS)}


def c_findings(ctx):
    fails, compared = [], 0
    r = ctx.json("results.json")
    f = r.get("findings", {})
    gb = {g["display_name"]: g for g in r["graphs"]}
    # (a) crossed charts and batch A closure
    a = f.get(FINDING_KEYS[0], {})
    compared += 3
    if {k: [v.get("external_leg_perm"), v.get("swap"), v.get("graphs")] for k, v in a.get("charts", {}).items()} != \
            {k: PERMS[k] + [CHART_GRAPHS[k]] for k in BANKS}:
        fails.append("finding (a) charts, perms or graph lists changed")
    if [a.get(k) for k in SCOPE_KEYS] != SCOPE_NUMBERS:
        fails.append("finding (a) scope numbers changed")
    if a.get("inventory_census") != INVENTORY_CENSUS:
        fails.append("finding (a) inventory census changed")
    # (b) crossed master banks
    b = f.get(FINDING_KEYS[1], {})
    compared += 3
    if [b.get(k) for k in BANK_KEYS] != BANK_NUMBERS:
        fails.append("finding (b) master-bank recertification numbers changed")
    if b.get("per_chart") != BANK_PER_CHART:
        fails.append("finding (b) per-chart bank checks changed")
    if b.get("earlier_47p9_digit_cases_active") != 0 or b.get("fambeam_alias_limitation_retained") is not True:
        fails.append("finding (b) FamBeam alias standing note changed")
    # (c) reduction tables and exporter
    c = f.get(FINDING_KEYS[2], {})
    compared += 5
    if [c.get(k) for k in TABLE_KEYS] != TABLE_NUMBERS:
        fails.append("finding (c) table verification numbers changed")
    if c.get("exporter") != EXPORTER_TOTALS:
        fails.append("finding (c) exporter totals changed")
    if c.get("C2_max_scaled_error_by_graph") != C2:
        fails.append("finding (c) C2 values differ from the producer's exact values")
    if c.get("single_numerator_implementation") is not True or c.get("colour_pivot_limited_graphs") != COLOUR_PIVOT:
        fails.append("finding (c) single exporter / colour-pivot disclosure changed")
    if sum(v[2] for v in EXPORTER_CONTROLS.values()) != EXPORTER_TOTALS["controls_attempted"] or \
            sum(v[1] for v in EXPORTER_CONTROLS.values()) != EXPORTER_TOTALS["controls_applicable"]:
        fails.append("finding (c) per-graph exporter controls do not add up")
    for g in r["graphs"]:
        compared += 2
        n = g["display_name"]
        ex = g.get("exporter_numerator_checks", {})
        if ex.get("C2_max_scaled_error") != C2.get(n) or ex.get("C1_mismatches") != 0 or not (ex.get("C2_max_scaled_error", 1) <= 1e-13):
            fails.append("graph %s exporter checks differ" % n)
        if [ex.get("negative_controls_detected"), ex.get("negative_controls_applicable"), ex.get("negative_controls_attempted")] != EXPORTER_CONTROLS.get(n):
            fails.append("graph %s exporter negative controls differ" % n)
    # (d) high-precision audit and half-ULP components
    dd = f.get(FINDING_KEYS[3], {})
    compared += 3
    if [dd.get(k) for k in AUDIT_KEYS] != AUDIT_NUMBERS:
        fails.append("finding (d) audit numbers changed")
    if dd.get("components_beyond_half_ulp") != HALF_ULP_LIST or len(HALF_ULP_LIST) != 7 or \
            sorted({x[0] for x in HALF_ULP_LIST}) != ["D2992", "D3032", "D3179", "D3296"]:
        fails.append("finding (d) half-ULP components changed")
    if not (max(D(repr(x[4])) for x in HALF_ULP_LIST) <= D(HALF_ULP_BOUND) < 1):
        fails.append("finding (d) half-ULP bound exceeded")
    with localcontext() as cx:
        cx.prec = PREC
        for gname, ch, o, comp, ratio in HALF_ULP_LIST:
            compared += 1
            e = gb[gname]["values"][ch][str(o)]
            if not (e["numerical_zero"] is True and comp == "re" and o == -4 and abs(D(e[comp])) <= D(e["u_abs_35d"])):
                fails.append("half-ULP component %s %s eps^%d %s is not a numerical zero inside u_abs" % (gname, ch, o, comp))
    for g in r["graphs"]:
        compared += 1
        got = [[x.get("chart"), x.get("order"), x.get("component"), x.get("error_over_allowance")] for x in g.get("independent_review", {}).get("components_beyond_half_ulp", [])]
        want = [[x[1], x[2], x[3], x[4]] for x in HALF_ULP_LIST if x[0] == g["display_name"]]
        if got != want:
            fails.append("graph %s carries half-ULP components %r" % (g["display_name"], got))
    # (e) purely real graphs, wrong-bank detection and negative controls
    e = f.get(FINDING_KEYS[4], {})
    compared += 2
    if e.get("purely_real_within_u") != PURELY_REAL or e.get("chart_swap_insensitive_within_u") != INVARIANT:
        fails.append("finding (e) purely real / chart-swap insensitive graphs changed")
    if [e.get(k) for k in CONTROL_KEYS] != CONTROL_NUMBERS:
        fails.append("finding (e) negative-control counts changed")
    with localcontext() as cx:
        cx.prec = PREC
        for n in PURELY_REAL:
            for ch, o, en in all_entries(gb[n]):
                compared += 1
                if abs(D(en["im"])) > D(en["u_abs_35d"]):
                    fails.append("purely real graph %s %s eps^%d has |Im| above u_abs" % (n, ch, o))
    # (f) cross-ID overlap audit and p1 <-> p2 crossing symmetries
    ff = f.get(FINDING_KEYS[5], {})
    compared += 4
    if [ff.get(k) for k in OVERLAP_KEYS] != OVERLAP_NUMBERS:
        fails.append("finding (f) overlap numbers changed")
    if {x.get("graph"): [x.get("partner"), x.get("partner_stable_id"), x.get("cell")] for x in ff.get("crossing_pairs", [])} != ALLOW:
        fails.append("finding (f) allow-listed crossing pairs changed")
    if {x.get("graph"): sorted(x.get("components", [])) for x in ff.get("crossing_pairs", [])} != PAIR_COMPONENTS:
        fails.append("finding (f) identical components of the crossing pairs changed")
    if ff.get("symmetry_labels") != SYMMETRY_LABELS:
        fails.append("finding (f) symmetry labels changed")
    for g in r["graphs"]:
        compared += 1
        n = g["display_name"]
        p = g.get("crossing_symmetry_partner")
        want = None if n not in ALLOW else {"display_name": ALLOW[n][0], "stable_id": ALLOW[n][1], "cell": ALLOW[n][2],
                                            "package": "benchmarks/m8fe7e9b8b1-batchA-final9-famid", "label": SYMMETRY_LABELS[n]}
        if p != want:
            fails.append("graph %s crossing-symmetry partner record %r" % (n, p))
    # (g) process
    pg = f.get(FINDING_KEYS[6], {})
    compared += 1
    if [pg.get(k) for k in PROCESS_KEYS] != PROCESS_NUMBERS:
        fails.append("finding (g) process disclosure changed")
    return fails, compared, {"charts": {k: len(v) for k, v in CHART_GRAPHS.items()}, "half_ulp_components": len(HALF_ULP_LIST),
                             "half_ulp_bound": HALF_ULP_BOUND, "purely_real": len(PURELY_REAL), "chart_swap_insensitive": len(INVARIANT),
                             "colour_pivot_limited": COLOUR_PIVOT, "allow_listed_pairs": ALLOW}


def c_digests(ctx):
    fails, compared = [], 0
    man = ctx.json("manifest.json")
    pub, prod = man.get("graph_values_sha256", {}), man.get("producer_block_sha256", {})
    seen = set()
    for g in ctx.json("results.json")["graphs"]:
        k = g["key"]["stable_id"] + "|" + g["key"]["cell"]
        seen.add(k)
        compared += 3
        if pub.get(k) != sha(canon(graph_block(g))):
            fails.append("values digest mismatch for %s" % g["display_name"])
        if prod.get(k) != sha(canon(producer_block(g))):
            fails.append("producer-layout digest mismatch for %s" % g["display_name"])
        if PRODUCER_DIGESTS.get(k) != sha(canon(producer_block(g))):
            fails.append("values of %s differ from the producer results file (pinned digest)" % g["display_name"])
    compared += 1
    if set(pub) != seen or set(prod) != seen:
        fails.append("manifest.json digests name other keys than results.json")
    compared += 1
    if prod != PRODUCER_DIGESTS:
        fails.append("producer-layout digests differ from the digests pinned from the producer results file")
    return fails, compared, {"graph_digests": len(pub), "producer_layout_digests": len(prod),
                             "rule": "graph_values_sha256: sha256 of compact sorted ASCII JSON of {values, eps1_beyond_science_orders, vanishing_orders_m8_to_m5}; producer_block_sha256: the same numbers re-assembled as {values (eps^-8..eps^0), eps1_beyond_orders} under the producer's chart labels, equal graph by graph to the digests pinned in this verifier from the producer results file (exact agreement of every printed string)"}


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
            for ch, o, e in all_entries(g):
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
    return fails, compared, {"entries": n, "rule": "Decimal(u_abs) >= Decimal.from_float(float(u_abs)) >= Decimal(u_abs_35d) > 0; sum of printed parts <= u_abs_35d within 4-digit print rounding; u_rel = u_abs_35d/|z| within print rounding; none of the 18 graphs is an algebraic zero",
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
            for ch in CHARTS:
                for o in VANISHING:
                    e = g["vanishing_orders_m8_to_m5"][ch][str(o)]
                    compared += 1
                    z = (D(e["re"]) ** 2 + D(e["im"]) ** 2).sqrt()
                    u = D(e["u_abs_35d"])
                    if not (u > 0 and z <= u and e["numerical_zero"] is True):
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


def c_mpmath(ctx):
    """Optional: independent mpmath recomputation of gamma_E, L and one chart-transport factor (skipped without mpmath)."""
    try:
        import mpmath
    except Exception:
        return [], 0, {"mpmath": "not importable; optional cross-check skipped (the standard-library checks are authoritative)"}
    fails = []
    F, gE, L, mt = chart_constants()
    mpmath.mp.dps = 110
    g2 = mpmath.euler
    L2 = -2 * mpmath.log(mpmath.mpf(MT_NUM) / MT_DEN)
    with localcontext() as c:
        c.prec = PREC
        if abs(D(mpmath.nstr(g2, 105)) - gE) > D("1e-100"):
            fails.append("mpmath gamma_E disagrees with the Brent-McMillan value")
        if abs(D(mpmath.nstr(L2, 105)) - L) > D("1e-100"):
            fails.append("mpmath L disagrees with the Decimal value")
        x = mpmath.exp(2 * L2 * mpmath.mpf("0.001"))
        y = sum((2 * L) ** k * D("0.001") ** k / D(mpmath.nstr(mpmath.factorial(k), 30)) for k in range(0, 40))
        if abs(D(mpmath.nstr(x, 100)) - y) > D("1e-95"):
            fails.append("mpmath transport factor disagrees")
    return fails, 3, {"mpmath": "version %s; gamma_E, L = ln(1/m_t^2) and exp(2 L eps) at eps = 1/1000 agree to 1e-95" % mpmath.__version__}


# ---------------------------------------------------------------- cross-ID overlap guard
_TREE = {}


def our_components(results):
    out = []
    for g in results["graphs"]:
        for ch, o, e in all_entries(g):
            if e["numerical_zero"]:
                continue
            for comp in ("re", "im"):
                m = sigdigits(e[comp])
                if len(m) >= 15:
                    out.append((g["display_name"], ch, str(o), comp, m))
    return out


def scan_bytes(rel, b, prefixes, blobs):
    """Return (explained [(graph, chart, order, comp, digits)], unexplained [...], max digits outside matches, near count)."""
    run = re.compile(rb"[0-9.]{16,}")
    explained, unexplained, maxc, near = [], [], 0, 0
    for m in run.finditer(b):
        raw = m.group(0).decode()
        t = raw.replace(".", "").lstrip("0")
        if len(t) < 15 or t[:15] not in prefixes:
            continue
        best, bl = 0, []
        for x in prefixes[t[:15]]:
            c = lcp(t, x[4])
            if c > best:
                best, bl = c, [x]
            elif c == best:
                bl.append(x)
        if best > NEAR_MAX:
            if rel == FAMID_FILE and all(x[0] in ALLOW and raw in blobs.get(x[0], "") for x in bl):
                explained += [(x[0], x[1], x[2], x[3], best) for x in bl]
            else:
                unexplained += ["%s:%s:%s:%s:%s:%d digits" % (rel, x[0], x[1], x[2], x[3], best) for x in bl]
        else:
            maxc = max(maxc, best)
            near += 1
    return explained, unexplained, maxc, near


def partner_blobs(famid_bytes):
    try:
        fg = {g["display_name"]: g for g in json.loads(famid_bytes.decode("utf-8")).get("graphs", [])}
    except Exception:
        return {}, {}
    blobs = {n: json.dumps(fg[p[0]]) for n, p in ALLOW.items() if p[0] in fg and
             [fg[p[0]].get("key", {}).get("stable_id"), fg[p[0]].get("key", {}).get("cell")] == [p[1], p[2]]}
    return blobs, fg


def tree_files():
    """Sibling files of benchmarks/ (in-tree only): {rel: bytes}; None for a standalone copy."""
    root = Path(os.path.dirname(str(HERE)))
    if not all((root / p / "catalogue_entries.json").is_file() for p in FAMID_PACKAGES):
        return None
    out, unreadable = {}, 0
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
                out[os.path.relpath(str(p), os.path.dirname(str(root))).replace(os.sep, "/")] = p.read_bytes()
            except OSError:
                unreadable += 1
    return out, unreadable


def overlap_scan(results, files, keys, famid_bytes):
    """Scan {rel: bytes}; return the census."""
    prefixes = {}
    for x in our_components(results):
        prefixes.setdefault(x[4][:15], []).append(x)
    blobs, fg = partner_blobs(famid_bytes)
    explained, unexplained, maxc, near, coll, gz_bad, n = [], [], 0, 0, 0, 0, 0
    for rel in sorted(files):
        b = files[rel]
        n += 1
        if rel.endswith(".gz"):
            try:
                b = gzip.decompress(b)
            except Exception:
                gz_bad += 1
                continue
        if rel.endswith("catalogue_entries.json"):
            try:
                mv = json.loads(b.decode("utf-8")).get("dashboard_moves", {}).get("graphs", [])
                coll += sum(1 for x in mv if isinstance(x, dict) and (x.get("stable_id"), x.get("cell")) in keys)
            except Exception:
                pass
        e, u, m, k = scan_bytes(rel, b, prefixes, blobs)
        explained += e
        unexplained += u
        maxc = max(maxc, m)
        near += k
    full = sorted({x[:4] for x in explained if x[4] >= FULL})
    fullset = set(full)
    cplx = sorted({x[:3] for x in full if x[3] == "re" and (x[0], x[1], x[2], "im") in fullset})
    # structured comparison of the allow-listed pairs with their published partners
    pairs = {}
    gb = {g["display_name"]: g for g in results["graphs"]}
    for n_, (pn, pid, pc) in ALLOW.items():
        q = fg.get(pn)
        if q is None or [q.get("key", {}).get("stable_id"), q.get("key", {}).get("cell")] != [pid, pc]:
            pairs[n_] = None
            continue
        comps = []
        for ch, o, en in all_entries(gb[n_]):
            fo = q["eps1_beyond_science_orders"][ch] if o == 1 else (q["values"][ch].get(str(o)) or q["vanishing_orders_m8_to_m5"][ch][str(o)])
            comps += [[ch, str(o), c] for c in ("re", "im") if en[c] == fo[c] and not en["numerical_zero"]]
        pairs[n_] = sorted(comps)
    return {"files_scanned": n, "gzip_unreadable": gz_bad, "explained_full_complex_matches": len(cplx),
            "explained_component_matches": len(full), "explained_components": [list(x) for x in full],
            "unexplained_matches_above_16_digits": len(unexplained), "unexplained": unexplained[:20],
            "max_common_significant_digits_outside_explained": maxc, "near_coincidences_15_to_16_digits": near,
            "dashboard_key_collisions": coll, "pair_components": pairs}


def c_overlap(ctx):
    fails, compared = [], 0
    r = ctx.json("results.json")
    keys = {(g["key"]["stable_id"], g["key"]["cell"]) for g in r["graphs"]}
    compared += 2
    if keys & {tuple(k) for k in PREVIOUS_KEYS}:
        fails.append("graph-ID overlap: a graph of this package is already published (FamId or crossed17 package)")
    if {p[1] for p in ALLOW.values()} & {k[0] for k in keys}:
        fails.append("an allow-listed crossing partner is a graph of this package")
    # internal: no two graphs of this package share more than 16 significant digits in a non-zero component
    comps = sorted(our_components(r), key=lambda x: x[4])
    internal = 0
    for i in range(len(comps)):
        j = i + 1
        while j < len(comps) and lcp(comps[i][4], comps[j][4]) > NEAR_MAX:
            if comps[i][0] != comps[j][0]:
                internal += 1
            j += 1
    compared += 1
    if internal:
        fails.append("%d non-zero components are shared (> 16 digits) between graphs of this package" % internal)
    z = r.get("zero_overlap", {})
    compared += 8
    if [z.get(k) for k in OVERLAP_KEYS] != OVERLAP_NUMBERS:
        fails.append("recorded overlap census %s differs from the pinned census" % [z.get(k) for k in OVERLAP_KEYS])
    if sorted(map(tuple, z.get("explained_components", []))) != sorted(map(tuple, EXPLAINED)):
        fails.append("recorded explained components differ from the 72 pinned crossing-pair components")
    if z.get("files_scanned", 0) < 3900 or z.get("gzip_unreadable") != 0:
        fails.append("recorded overlap census covers too few files")
    if z.get("dashboard_key_collisions") != 0 or z.get("internal_matches_above_16_digits_between_graphs") != 0:
        fails.append("recorded key collisions or internal matches not zero")
    if {x.get("graph"): [x.get("partner"), x.get("partner_stable_id"), x.get("cell")] for x in z.get("crossing_pairs", [])} != ALLOW:
        fails.append("recorded allow-list of crossing pairs changed")
    if {x.get("graph"): sorted(x.get("components", [])) for x in z.get("crossing_pairs", [])} != PAIR_COMPONENTS:
        fails.append("recorded crossing-pair components changed")
    if z.get("match_threshold_significant_digits") != NEAR_MAX + 1:
        fails.append("recorded match threshold changed")
    if sorted(EXPLAINED) != sorted([g] + c for g, cs in PAIR_COMPONENTS.items() for c in cs):
        fails.append("pinned explained components are not the union of the pinned pair components")
    measured = {"previously_published_keys_disjoint": not (keys & {tuple(k) for k in PREVIOUS_KEYS}),
                "previously_published_keys": len(PREVIOUS_KEYS), "internal_matches_above_16_digits": internal,
                "recorded_census": {k: z.get(k) for k in OVERLAP_KEYS}, "allow_listed_pairs": sorted(ALLOW)}
    if "v" not in _TREE:
        _TREE["v"] = tree_files()
    tf = _TREE["v"]
    if ctx.extra:
        # negative controls of the guard: scan the injected virtual sibling files (the real tree is scanned once per process)
        files = dict(ctx.extra)
        if FAMID_FILE not in files and tf is not None and FAMID_FILE in tf[0]:
            blob_src = tf[0][FAMID_FILE]
        else:
            blob_src = files.get(FAMID_FILE, b"")
        tree = overlap_scan(r, files, keys, blob_src)
    elif tf is None:
        measured["tree_scan"] = "not available (standalone copy); pinned keys, recorded census and crossing-pair components checked"
        return fails, compared, measured
    elif ctx.control:
        measured["tree_scan"] = "in-tree scan run once per process outside negative controls"
        return fails, compared, measured
    else:
        if tf[1]:
            fails.append("in-tree scan: %d unreadable files" % tf[1])
        if "base" not in _TREE:
            _TREE["base"] = overlap_scan(r, tf[0], keys, tf[0].get(FAMID_FILE, b""))
        tree = _TREE["base"]
    measured["tree_scan"] = {k: v for k, v in tree.items() if k not in ("explained_components", "pair_components")}
    compared += 6
    if tree["unexplained_matches_above_16_digits"]:
        fails.append("cross-ID guard: %d unexplained matches above 16 digits, e.g. %s" % (tree["unexplained_matches_above_16_digits"], tree["unexplained"][:3]))
    if tree["dashboard_key_collisions"] or tree["gzip_unreadable"]:
        fails.append("cross-ID guard: %d key collisions, %d unreadable gzip members" % (tree["dashboard_key_collisions"], tree["gzip_unreadable"]))
    if tree["max_common_significant_digits_outside_explained"] > NEAR_MAX:
        fails.append("cross-ID guard: a sibling number agrees in %d digits" % tree["max_common_significant_digits_outside_explained"])
    if not ctx.extra:
        if (tree["explained_full_complex_matches"], tree["explained_component_matches"]) != (24, 72) or \
                sorted(map(tuple, tree["explained_components"])) != sorted(map(tuple, EXPLAINED)):
            fails.append("cross-ID guard: explained matches %d complex / %d components are not the 24 / 72 pinned crossing-pair matches" % (
                tree["explained_full_complex_matches"], tree["explained_component_matches"]))
        if tree["pair_components"] != PAIR_COMPONENTS:
            fails.append("cross-ID guard: entry-by-entry comparison with the published crossing partners differs from the pinned identical components")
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
        if name in ("manifest_and_pins", "schema", "labels_credits_findings", "cross_id_overlap_guard", "public_text_hygiene",
                    "optional_mpmath_crosscheck", "summary_consistency"):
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
    ("optional_mpmath_crosscheck", c_mpmath),
    ("cross_id_overlap_guard", c_overlap),
    ("public_text_hygiene", c_hygiene),
    ("summary_consistency", c_summary),
]


def run_checks(files, write_mode=False, control=False, extra=None):
    ctx = Ctx(files, write_mode, control, extra)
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


def base_results(files):
    return json.loads(files["results.json"])


def inj_manifest(files):
    files["README.md"] = files["README.md"] + b"\n"


def inj_value(files):
    edit_results(files, lambda r: graph(r, "D3161")["values"]["raw|mu=mt"]["0"].__setitem__(
        "re", bump_last_digit(graph(r, "D3161")["values"]["raw|mu=mt"]["0"]["re"])), values=False)


def inj_value_resigned(files):
    edit_results(files, lambda r: graph(r, "D297")["values"]["exp|mu=mt"]["-1"].__setitem__(
        "im", bump_last_digit(graph(r, "D297")["values"]["exp|mu=mt"]["-1"]["im"])))


def inj_u_minus_1ulp(files):
    def f(r):
        e = graph(r, "D3317")["values"]["raw|mu=mt"]["-1"]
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
        e = graph(r, "D3317")["values"]["exp|mu=mt"]["0"]
        e["numerical_zero"] = True
        e["u_rel"] = None
    edit_results(files, f)


def inj_purely_real_broken(files):
    def f(r):
        e = graph(r, "D3161")["values"]["exp|mu=mt"]["0"]
        e["im"] = format(D(e["u_abs_35d"]) * 40, ".45e")
    edit_results(files, f)


def inj_transport(files):
    edit_results(files, lambda r: shift(graph(r, "D3289")["values"]["exp|mu2=1"]["0"], "im", 50))


def inj_transport_eps1(files):
    edit_results(files, lambda r: shift(graph(r, "D0790")["eps1_beyond_science_orders"]["raw|mu2=1"], "re", 50))


def inj_transport_qqbar(files):
    edit_results(files, lambda r: shift(graph(r, "D308")["values"]["raw|mu=mt"]["-1"], "re", 50))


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


def inj_graph_id_overlap(files):
    def f(r):
        g = graph(r, "D3164")
        g["key"]["stable_id"], g["key"]["cell"] = PREVIOUS_KEYS[0][0], PREVIOUS_KEYS[0][1]
    edit_results(files, f)


def inj_partner_as_graph(files):
    def f(r):
        g = graph(r, "D297")
        g["key"]["stable_id"] = ALLOW["D297"][1]
    edit_results(files, f)


def inj_internal_duplicate_value(files):
    def f(r):
        src = graph(r, "D3317")["values"]["raw|mu=mt"]["0"]
        graph(r, "D3182")["values"]["raw|mu=mt"]["0"]["re"] = src["re"]
    edit_results(files, f)


def _copy_value(name, ch, o, comp):
    """A non-zero printed component of graph name (the requested one, else the first non-zero science component)."""
    def f(files):
        g = graph(base_results(files), name)
        e = g["values"][ch][o]
        if not e["numerical_zero"] and not ZERO46.match(e[comp]):
            return e[comp]
        for c2 in CHARTS:
            for o2 in SCIENCE:
                e = g["values"][c2][str(o2)]
                for k in ("re", "im"):
                    if not e["numerical_zero"] and not ZERO46.match(e[k]) and len(sigdigits(e[k])) >= 20:
                        return e[k]
        raise KeyError(name)
    return f


def inj_cross_id_copy(files):
    """An un-allow-listed cross-ID copy: a D3161 value printed by another (virtual) published package."""
    v = _copy_value("D3161", "exp|mu=mt", "-2", "re")(files)
    return {"benchmarks/zz-injected-other-package/results.json": json.dumps(
        {"graphs": [{"display_name": "D9999", "values": {"exp|mu=mt": {"-2": {"re": v, "im": "0"}}}}]}).encode()}


def inj_cross_id_copy_gz(files):
    """The same copy hidden in a gzip member of a fixture."""
    v = _copy_value("D3289", "raw|mu2=1", "-1", "im")(files)
    return {"benchmarks/zz-injected-other-package/fixtures/values.json.gz": gzip.compress(("[\"%s\"]" % v).encode())}


def inj_cross_id_copy_famid_other_graph(files):
    """A D297 value printed in the FamId results file under a graph that is NOT its allow-listed crossing partner."""
    v = _copy_value("D297", "exp|mu=mt", "0", "re")(files)
    fam = {"graphs": [{"display_name": "D370", "key": {"stable_id": "1a770237fde102ae970480b97a951131", "cell": "qqbar-two_loop_born-0"},
                       "values": {"exp|mu=mt": {"0": {"re": v, "im": "0"}}}}]}
    return {FAMID_FILE: json.dumps(fam).encode()}


def inj_cross_id_copy_unlisted_graph_in_famid(files):
    """A value of a graph without any allow-listed partner (D3317) printed in the FamId results file."""
    v = _copy_value("D3317", "raw|mu=mt", "-3", "re")(files)
    return {FAMID_FILE + ".bak.json": ("{\"x\": \"%s\"}" % v).encode()}


def inj_cross_id_near_17(files):
    """A sibling number agreeing with a D2992 component in exactly 17 significant digits."""
    v = _copy_value("D2992", "exp|mu=mt", "-2", "re")(files)
    mant, ex = v.lstrip("-").split("e")
    digits = mant.replace(".", "")
    alt = digits[:17] + ("1" if digits[17] != "1" else "2") + digits[18:]
    return {"benchmarks/zz-injected-near/results.json": ("[\"%s.%se%s\"]" % (alt[0], alt[1:], ex)).encode()}


def inj_allow_list_extended(files):
    def f(r):
        x = dict(r["zero_overlap"]["crossing_pairs"][0])
        x.update({"graph": "D3161", "partner": "D1255", "partner_stable_id": "43b4574d9b9537f8aedc5ae469a01f77", "cell": "gg-two_loop_born-0"})
        r["zero_overlap"]["crossing_pairs"].append(x)
        r["findings"][FINDING_KEYS[5]]["crossing_pairs"].append(x)
    edit_results(files, f)


def inj_explained_count(files):
    edit_results(files, lambda r: r["zero_overlap"].__setitem__("explained_component_matches", 71))


def inj_unexplained_census(files):
    edit_results(files, lambda r: r["zero_overlap"].__setitem__("unexplained_matches_above_16_digits", 1))


def inj_near_max(files):
    edit_results(files, lambda r: r["zero_overlap"].__setitem__("max_common_significant_digits_outside_explained", 17))


def inj_graph_id_census(files):
    edit_results(files, lambda r: r["zero_overlap"].__setitem__("graph_id_overlap", 1))


def inj_pair_component_dropped(files):
    def f(r):
        r["zero_overlap"]["crossing_pairs"][2]["components"].pop()
        r["findings"][FINDING_KEYS[5]]["crossing_pairs"][2]["components"].pop()
    edit_results(files, f)


def inj_partner_record(files):
    edit_results(files, lambda r: graph(r, "D308")["crossing_symmetry_partner"].__setitem__("display_name", "D291"))


def inj_symmetry_label_dropped(files):
    def f(r):
        r["symmetry_labels"].pop("D0810")
    edit_results(files, f)


def inj_symmetry_label_altered(files):
    def f(r):
        g = graph(r, "D297")
        g["additional_labels"][-1] = g["additional_labels"][-1].replace("D297 = D291 exactly", "D297 = D291 approximately")
    edit_results(files, f)


def inj_readme_symmetry(files):
    edit_readme(files, SYMMETRY_LABELS["D308"], "(label removed)", after="#### D308")


def inj_missing_label(files):
    edit_results(files, lambda r: r.__setitem__("standing_labels", r["standing_labels"][:-1]))


def inj_graph_label(files):
    def f(r):
        r["graphs"][7]["labels"] = r["graphs"][7]["labels"][1:]
    edit_results(files, f)


def inj_additional_dropped(files):
    edit_results(files, lambda r: graph(r, "D3289").__setitem__("additional_labels", []))


def inj_additional_altered(files):
    def f(r):
        g = graph(r, "D3296")
        g["additional_labels"][2] = g["additional_labels"][2].replace("7/7", "8/8")
    edit_results(files, f)


def inj_readme_label(files):
    edit_readme(files, STANDING_LABELS[4], "(label removed)")


def inj_readme_note(files):
    edit_readme(files, STANDING_NOTES[0], "(note removed)")


def inj_readme_additional(files):
    edit_readme(files, ADDITIONAL_LABELS["D3179"][1], "(label removed)", after="#### D3179")


def inj_readme_scope(files):
    files["README.md"] = files["README.md"].replace(SCOPE_NOTE.encode("utf-8"), b"(scope note removed)")
    resign(files)


def inj_catalogue_labels(files):
    c = json.loads(files["catalogue_entries.json"])
    c["labels"]["symmetry_labels"].pop("D297")
    files["catalogue_entries.json"] = dump(c)
    resign(files)


def inj_catalogue_overlap(files):
    c = json.loads(files["catalogue_entries.json"])
    c["labels"]["cross_id_overlap"]["unexplained_matches_above_16_digits"] = 2
    files["catalogue_entries.json"] = dump(c)
    resign(files)


def inj_review_failed(files):
    edit_results(files, lambda r: r["addendum_failed_or_unmet_first"].pop(0))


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
    edit_results(files, lambda r: r["crossing"]["charts"]["FamBeam"].__setitem__("external_leg_perm", [0, 1, 2, 3]))


def inj_graph_chart(files):
    edit_results(files, lambda r: graph(r, "D3252").__setitem__("integral_chart", "FamBeam"))


def inj_graph_perm(files):
    edit_results(files, lambda r: graph(r, "D2992")["crossing"].__setitem__("external_leg_perm", [1, 0, 2, 3]))


def inj_eps_m5(files):
    def f(r):
        e = graph(r, "D1848")["vanishing_orders_m8_to_m5"]["raw|mu=mt"]["-5"]
        e["re"] = format(D(e["u_abs_35d"]) * 3, ".45e")
    edit_results(files, f)


def inj_science_order_missing(files):
    edit_results(files, lambda r: graph(r, "D1859")["values"]["exp|mu=mt"].pop("-4"))


def inj_eps1_dropped(files):
    edit_results(files, lambda r: graph(r, "D0810").__setitem__("eps1_beyond_science_orders", None))


def inj_schema(files):
    edit_results(files, lambda r: r.__setitem__("schema", PREFIX + "/results/v0"))


def inj_finding(files):
    edit_results(files, lambda r: r["findings"].pop(FINDING_KEYS[3]))


def inj_bank_numbers(files):
    edit_results(files, lambda r: r["findings"][FINDING_KEYS[1]].__setitem__("shortfalls", 1))


def inj_fambeam_note(files):
    edit_results(files, lambda r: r["findings"][FINDING_KEYS[1]].__setitem__("earlier_47p9_digit_cases_active", 4))


def inj_table_count(files):
    edit_results(files, lambda r: r["findings"][FINDING_KEYS[2]].__setitem__("table_terms_checked", 23661))


def inj_exporter_controls(files):
    edit_results(files, lambda r: graph(r, "D3252")["exporter_numerator_checks"].__setitem__("negative_controls_applicable", 8))


def inj_c2_changed(files):
    edit_results(files, lambda r: graph(r, "D1848")["exporter_numerator_checks"].__setitem__("C2_max_scaled_error", 2.6e-16))


def inj_half_ulp(files):
    edit_results(files, lambda r: graph(r, "D3179")["independent_review"]["components_beyond_half_ulp"].pop())


def inj_half_ulp_finding(files):
    edit_results(files, lambda r: r["findings"][FINDING_KEYS[3]]["components_beyond_half_ulp"].pop())


def inj_transport_audit(files):
    edit_results(files, lambda r: r["findings"][FINDING_KEYS[3]].__setitem__("transport_tests", 2159))


def inj_purely_real_flag(files):
    edit_results(files, lambda r: graph(r, "D3182").__setitem__("purely_real_within_u", False))


def inj_control_count(files):
    edit_results(files, lambda r: r["findings"][FINDING_KEYS[4]].__setitem__("wrong_bank_graphs_detected", 18))


def inj_scope(files):
    edit_results(files, lambda r: r["findings"][FINDING_KEYS[0]].__setitem__("batchA_open_after", 1))


def inj_process(files):
    edit_results(files, lambda r: r["findings"][FINDING_KEYS[6]].__setitem__("remote_runs", 1))


def inj_counts(files):
    idn = json.loads(files["identity.json"])
    idn["dashboard_counts"]["after"]["total_complete"] = 2458
    files["identity.json"] = dump(idn)
    resign(files)


def inj_pending(files):
    idn = json.loads(files["identity.json"])
    idn["pending_moves_of_previous_packages"].pop()
    files["identity.json"] = dump(idn)
    resign(files)


def inj_hygiene_tag(files):
    edit_readme(files, "(GPT 6.3 Astra)", "(GPT 6.3 Astra, astra" "-v41)")


def inj_hygiene_alias(files):
    edit_readme(files, "## Cross-ID overlap audit", "## Cross-ID overlap audit (see F1" "8/out)")


def inj_hygiene_path(files):
    edit_results(files, lambda r: r.__setitem__("point", r["point"] + " (see /" "shared/x)"))


def inj_hygiene_scheme(files):
    edit_results(files, lambda r: r.__setitem__("quantity", r["quantity"] + " (H" "V)"))


def inj_input_pin(files):
    man = json.loads(files["manifest.json"])
    k = sorted(man["inputs_sha256"])[0]
    man["inputs_sha256"][k] = "0" * 64
    files["manifest.json"] = dump(man)
    if "MANIFEST.sha256" in files:
        files["MANIFEST.sha256"] = "".join("%s  %s\n" % (sha(files[p]), p) for p in sorted(FILES)).encode()


INJECTS = {
    "manifest_tamper": (inj_manifest, "README.md changed without re-pinning"),
    "value_tamper": (inj_value, "last digit of one D3161 Re changed, MANIFEST re-pinned, value digests not"),
    "value_tamper_resigned": (inj_value_resigned, "last digit of one D297 Im changed and every digest re-pinned (producer digests pinned in the verifier)"),
    "u_abs_minus_1ulp": (inj_u_minus_1ulp, "printed u_abs of D3317 raw|mu=mt eps^-1 lowered by one unit in the last place"),
    "zero_floor_breach": (inj_zero_floor, "numerical zero moved to twice its allowance"),
    "zero_flag_flip": (inj_zero_flag, "numerical_zero flag cleared on a numerical zero"),
    "zero_flag_set": (inj_zero_flag_set, "numerical_zero flag set on the nonzero D3317 exp|mu=mt eps^0 entry"),
    "purely_real_broken": (inj_purely_real_broken, "D3161 exp|mu=mt eps^0 Im set to 40 u_abs, all digests re-pinned"),
    "chart_transport_break": (inj_transport, "D3289 exp|mu2=1 eps^0 Im shifted by 50 u_abs, all digests re-pinned"),
    "eps1_transport_break": (inj_transport_eps1, "D0790 raw|mu2=1 eps^1 Re shifted by 50 u_abs"),
    "qqbar_transport_break": (inj_transport_qqbar, "D308 raw|mu=mt eps^-1 Re shifted by 50 u_abs"),
    "missing_graph": (inj_missing_graph, "last graph removed"),
    "duplicate_graph": (inj_duplicate_graph, "last graph replaced by a copy of the third"),
    "cell_count_swap": (inj_cell_swap, "one qqbar graph relabelled as gg (17 + 1)"),
    "graph_id_overlap": (inj_graph_id_overlap, "D3164 rekeyed to a graph already published by a FamId package"),
    "partner_rekeyed_into_package": (inj_partner_as_graph, "D297 rekeyed to the stable_id of its published partner D291"),
    "internal_duplicate_value": (inj_internal_duplicate_value, "D3182 raw|mu=mt eps^0 Re replaced by the D3317 value"),
    "cross_id_copy_unlisted": (inj_cross_id_copy, "un-allow-listed cross-ID copy: a D3161 value printed by another (virtual) package"),
    "cross_id_copy_unlisted_gzip": (inj_cross_id_copy_gz, "un-allow-listed cross-ID copy of a D3289 value hidden in a gzip fixture"),
    "cross_id_copy_wrong_partner": (inj_cross_id_copy_famid_other_graph, "a D297 value printed in the FamId results file under D370, not under its partner D291"),
    "cross_id_copy_next_to_famid": (inj_cross_id_copy_unlisted_graph_in_famid, "a D3317 value (no allow-listed partner) printed next to the FamId results file"),
    "cross_id_near_match_17_digits": (inj_cross_id_near_17, "a sibling number agreeing with a D2992 component in 17 significant digits"),
    "allow_list_extended": (inj_allow_list_extended, "a fifth crossing pair (D3161 <-> D1255) added to the recorded allow-list"),
    "explained_count_altered": (inj_explained_count, "recorded explained component matches changed from 72 to 71"),
    "unexplained_census_altered": (inj_unexplained_census, "recorded unexplained matches set to 1"),
    "near_threshold_altered": (inj_near_max, "recorded maximum outside the explained matches set to 17 digits"),
    "graph_id_census_altered": (inj_graph_id_census, "recorded graph-ID overlap set to 1"),
    "pair_component_dropped": (inj_pair_component_dropped, "one identical component of D0790 <-> D0784 removed from the record"),
    "partner_record_altered": (inj_partner_record, "D308 partner record names D291 instead of D304"),
    "symmetry_label_dropped": (inj_symmetry_label_dropped, "D0810 symmetry label removed from symmetry_labels"),
    "symmetry_label_altered": (inj_symmetry_label_altered, "D297 symmetry label weakened from exactly to approximately"),
    "readme_symmetry_label_missing": (inj_readme_symmetry, "D308 symmetry label removed from its README section"),
    "missing_standing_label": (inj_missing_label, "fifth standing label removed from results.json"),
    "graph_label_dropped": (inj_graph_label, "one graph drops its first standing label"),
    "additional_label_dropped": (inj_additional_dropped, "D3289 drops its colour-pivot label"),
    "additional_label_altered": (inj_additional_altered, "D3296 colour-pivot label changed from 7/7 to 8/8"),
    "readme_label_missing": (inj_readme_label, "fifth standing label removed from README.md"),
    "readme_standing_note_missing": (inj_readme_note, "first standing note removed from README.md"),
    "readme_additional_label_missing": (inj_readme_additional, "half-ULP label removed from the README section of D3179"),
    "readme_scope_note_missing": (inj_readme_scope, "scope note removed from README.md"),
    "catalogue_labels_altered": (inj_catalogue_labels, "D297 symmetry label removed from catalogue_entries.json"),
    "catalogue_overlap_altered": (inj_catalogue_overlap, "catalogue_entries.json overlap record claims 2 unexplained matches"),
    "review_failed_list_altered": (inj_review_failed, "first addendum failed_or_unmet_first item removed"),
    "reviewer_credit_missing": (inj_credit, "reviewer credit removed from README.md"),
    "reviewer_credit_changed": (inj_reviewer_credit, "reviewer credit changed in results.json"),
    "producer_credit_changed": (inj_producer_credit, "producer credit changed in results.json"),
    "verdict_changed": (inj_verdict, "verdict changed to PASS in results.json"),
    "bank_certification_dropped": (inj_bank_dropped, "FamBeam bank certification removed"),
    "crossing_perm_changed": (inj_crossing_perm, "FamBeam crossing perm changed to the identity"),
    "graph_chart_changed": (inj_graph_chart, "D3252 integral chart changed from FamBeamHeavy to FamBeam"),
    "graph_perm_changed": (inj_graph_perm, "D2992 crossing perm changed to the FamBeam perm"),
    "eps_m5_breach": (inj_eps_m5, "eps^-5 Re of D1848 set to three times its allowance"),
    "science_order_missing": (inj_science_order_missing, "eps^-4 removed from one chart of D1859"),
    "eps1_dropped": (inj_eps1_dropped, "D0810 supplementary eps^1 set to null"),
    "bad_schema": (inj_schema, "results.json schema version changed"),
    "finding_dropped": (inj_finding, "finding (d) removed from results.json"),
    "bank_shortfall_altered": (inj_bank_numbers, "finding (b) shortfalls set to 1"),
    "fambeam_note_altered": (inj_fambeam_note, "finding (b) claims the 4 earlier 47.9-digit cases are active"),
    "table_count_altered": (inj_table_count, "finding (c) table terms changed to 23,661"),
    "exporter_controls_altered": (inj_exporter_controls, "D3252 exporter controls claimed 8 applicable"),
    "c2_value_changed": (inj_c2_changed, "D1848 exporter C2 value rounded to 2.6e-16"),
    "half_ulp_component_dropped": (inj_half_ulp, "one D3179 half-ULP component removed"),
    "half_ulp_finding_altered": (inj_half_ulp_finding, "one half-ULP component removed from finding (d)"),
    "transport_audit_altered": (inj_transport_audit, "finding (d) transport tests changed to 2,159"),
    "purely_real_flag_cleared": (inj_purely_real_flag, "D3182 purely_real flag cleared"),
    "control_count_altered": (inj_control_count, "finding (e) wrong-bank detections changed to 18"),
    "scope_altered": (inj_scope, "finding (a) claims one batch A graph remains open"),
    "process_disclosure_altered": (inj_process, "finding (g) claims a remote run"),
    "recount_altered": (inj_counts, "identity.json post-release total changed to 2,458"),
    "pending_move_dropped": (inj_pending, "one pending package removed from identity.json"),
    "internal_tag_leak": (inj_hygiene_tag, "internal reviewer task tag inserted into README.md"),
    "internal_alias_leak": (inj_hygiene_alias, "internal producer directory alias inserted into README.md"),
    "local_path_leak": (inj_hygiene_path, "local filesystem path inserted into results.json"),
    "bare_scheme_tag_leak": (inj_hygiene_scheme, "bare upper-case scheme abbreviation inserted into results.json"),
    "input_pin_altered": (inj_input_pin, "one input pin in manifest.json zeroed, MANIFEST re-pinned"),
}


def run_control(mode, base, write_mode=False):
    files = dict(base)
    extra = INJECTS[mode][0](files)
    _, failed = run_checks(files, write_mode=write_mode, control=True, extra=extra if isinstance(extra, dict) else None)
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
        "verifier": "verify.py (Python 3 standard library only, offline, writes nothing unless --write-summary; optional mpmath cross-check)",
        "scope": "18 n_l^0 graphs (16 gg-two_loop_born-0 + 2 qqbar-two_loop_born-0) of family M8fe7e9b8b1 in the 3 crossed charts FamHeavy (2), FamBeam (11) and FamBeamHeavy (5), batch A tops with at most 4-line masters, archived 500 GeV point, key (stable_id, cell), 4 charts x eps^-4..eps^0 (360 science entries) + eps^-8..eps^-5 (288) + eps^1 (72, supplementary); closes batch A 66 / 66",
        "producer_model": PRODUCER,
        "reviewer_model": REVIEWER,
        "verdict": VERDICT,
        "authorization": "18/18 release-with-label (certification release record as amended by the overlap addendum), 0 withheld",
        "master_bank_certification": {k: "certified-with-label" for k in BANKS},
        "dispositions": {"release-with-label": N_GRAPHS, "release": 0, "withhold": 0},
        "post_dashboard_counts": [COUNTS["after"]["total_complete"], COUNTS["after"]["total_graphs"]],
        "standing_labels": STANDING_LABELS,
        "standing_notes": STANDING_NOTES,
        "label_rule": LABEL_RULE,
        "additional_labels_by_graph": ADDITIONAL_LABELS,
        "symmetry_labels": SYMMETRY_LABELS,
        "review_failed_or_unmet_first": REVIEW_FAILED,
        "addendum_failed_or_unmet_first": ADDENDUM_FAILED,
        "scope_note": SCOPE_NOTE,
        "cross_id_overlap": CATALOGUE_OVERLAP,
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
        print("%-30s %s  compared=%d" % (name, "PASS" if res["pass"] else "FAIL", res["compared"]))
    ts = results.get("cross_id_overlap_guard", {}).get("measured", {}).get("tree_scan")
    if ts is not None:
        print("cross-ID tree scan: %s" % (json.dumps(ts, sort_keys=True) if isinstance(ts, dict) else ts))
    print("mpmath: %s" % results.get("optional_mpmath_crosscheck", {}).get("measured", {}).get("mpmath"))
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
    print("ALL CHECKS PASSED: 18 graphs (16 gg + 2 qqbar; FamHeavy 2, FamBeam 11, FamBeamHeavy 5), 5 standing labels + standing notes + per-graph and symmetry labels, cross-ID guard (4 allow-listed p1 <-> p2 pairs), %d negative controls detected" % len(ncs))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
