#!/usr/bin/env python3
"""Offline verifier for benchmarks/m0d83a1568c-famheavy-5line-20graphs (Python 3 standard library only;
an optional mpmath cross-check runs when mpmath happens to be importable and is skipped otherwise).

usage:
  python3 -B verify.py                 verify the package (exit 0 on success, 1 on any failure)
  python3 -B verify.py --inject MODE   apply one negative control in memory; the run must FAIL (exit 1)
  python3 -B verify.py --inject all    run every negative control; exit 0 only if every one is detected
  python3 -B verify.py --list-injects  list the negative-control modes
  python3 -B verify.py --write-summary write verification_summary.json (release steward only)

Nothing is written except by --write-summary. The package directory may be read-only. When the package
sits inside the repository's benchmarks/ directory, the overlap guard also scans every other file under
benchmarks/ and dashboard/ (gzip members included): no signed match above 16 significant digits may occur,
and the only unsigned matches allowed are the 16 recorded occurrences of the published D376 eps^-1 value
(opposite sign, different Laurent order from D189 Re(eps^-2)). A standalone copy checks the pinned keys,
the coincidence record and the recorded census instead.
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
PACKAGE = "benchmarks/m0d83a1568c-famheavy-5line-20graphs"
PREFIX = "m0d83a1568c-famheavy-5line-20graphs"
TREE_DIRS = ["benchmarks", "dashboard"]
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
SCIENCE = [-4, -3, -2, -1, 0]
VANISHING = [-8, -7, -6, -5]
CELLS = {"gg-two_loop_born-0": 15, "qqbar-two_loop_born-0": 5}
ORDER = ["D189", "D388", "D332", "D329", "D584", "D0726", "D1756", "D1825", "D1243", "D3416", "D3420", "D1240", "D3641",
         "D3672", "D3675", "D2972", "D3283", "D1365", "D1453", "D1460"]
N_GRAPHS = 20
FAMILY = "M0d83a1568c"
CHART = "FamHeavy"
PRODUCER = "Claude Opus 5.5"
REVIEWER = "GPT 6.3 Astra"
VERDICT = "PASS-WITH-FINDINGS"
MT_NUM, MT_DEN = 3048725841497293, 17592186044416           # binary64(173.3) GeV, exact
GAMMA_E_50 = "0.57721566490153286060651209008240243104215933593992"
NEAR_MAX = 16          # an agreement in more than 16 significant digits is a match
PREC = 120
HEX32 = re.compile(r"^[0-9a-f]{32}$")
HEX64 = re.compile(r"^[0-9a-f]{64}$")
SIG46 = re.compile(r"^-?[1-9]\.[0-9]{45}e[+-]?[0-9]+$")
ZERO46 = re.compile(r"^-?0\.0{45}e[+-]?[0-9]+$")
# public-text hygiene: internal paths, contact data, internal task tags, internal aliases and the bare scheme abbreviation
# (patterns are assembled from pieces so that this file does not contain them literally)
HYGIENE = [re.compile(p) for p in (
    "/" "shared", "/" "home/", "/" "common/", "/" "scratch", "/" "tmp/", "\\x40[A-Za-z0-9-]+\\.", "(?i)co-" "authored",
    "(?i)\\b(?:astra|neon|op[0-9a-z]*)-" "v[0-9]", "\\bop" "HH\\b", "(?i)libmod" "ibp", "\\bH" "V\\b", "\\bV" "1\\b", "\\bC" "19\\b", "\\bD2" "V2\\b",
    "(?<![A-Za-z0-9_])(?:P|W|PROD|OUT|V" "1|ASTRA)" "/", "(?i)porce" "lain", "(?i)release-" "worktrees",
    "(?i)\\bslu" "rm|\\bsba" "tch|\\bjob[_ ]?" "id", "(?i)task" "set", "(?i)https?:" "//", "(?i)\\bcores?\\s+" "\\d",
    "(?i)live" "red", "(?i)\\bnat" "ive\\b", "(?i)\\bpar" "ent\\b", "(?i)ubel" "ix", "(?i)itph" "lies", "\\bhv" "\\|")]

STANDING_LABELS = ['archived500 only',
 'upstream binary64 kinematic rounding excluded',
 'epsilon one beyond science orders',
 '17 earlier reductions reused by producer and independently checked here',
 'producer used 62-bit primes and shared construction engine',
 'producer exporter admission used estimates with live CPU guard',
 'serialization required for stored coefficients',
 'numerical zero components may differ by more than half a printed unit',
 'Single numerator exporter. No independent second numerator export.',
 '188 numerical-zero components exceed 0.5 printed ULP and remain covered by absolute uncertainties.',
 'Stored .99e coefficients require the 1e-99 serialization allowance. The unserialized N=40 alias estimate does not cover decimal rounding. 270 '
 'strict exceedances, zero with serialization.']
BANK_LABELS = ['Stored .99e coefficients require the 1e-99 serialization allowance. The unserialized N=40 alias estimate does not cover decimal rounding. 270 '
 'strict exceedances, zero with serialization.']
STANDING_NOTES = ['Pin reconciliation: the original independent certification record withheld the bank and all 20 graphs because the bank digest supplied with the '
 'review request (85b7ff63f587d0e190453e7b69158d26333c8f969a7756f58a40ccd81a6d655d) differed in 2 hex positions from the observed file and the '
 "producer's pin (85b7ff63f587d0e190453e7b76158d26333c8f969a7756f58a40ccd81a6d655d). The pin-reconciliation addendum (PASS-WITH-FINDINGS) re-checked "
 'all five file hashes, rejected the mistyped digest and a 1-hex-digit variant as SHA-256 mismatches, and supersedes the withholding only for these '
 'exact pins; the prior scientific gates are incorporated by reference and not rerun.',
 "Single numerator exporter standing label: all 20 numerator exports come from the repository's single numerator exporter implementation (17 "
 "first-run exports reused byte for byte, 3 v2 exports); the reviewer's independent algebra starts from these exported words. No independent second "
 'numerator export exists.',
 'Exporter controls: 8 graphs (D3420, D3672, D3675, D2972, D3283, D1365, D1453, D1460) detect 7 of 8 built-in exporter controls; in every case the '
 'single undetected control is the colour-pivot-0 density scaling, a structural null because colour pivot 0 carries 0 words (the table is unchanged '
 'when scaled). All non-vacuous controls, including those on the first word-carrying (active) colour pivot, are detected on all 20 graphs; the other '
 '12 graphs detect 8 of 8.',
 "Numerical-zero ULP note: 188 numerical-zero components (in 144 numerical-zero complex entries) differ from the reviewer's 160-digit recomputation "
 'by more than 0.5 printed ULP (per graph: D189 16, D388 16, D332 16, D329 8, D584 0, D0726 16, D1756 16, D1825 20, D1243 16, D3416 16, D3420 16, '
 'D1240 8, D3641 8, D3672 8, D3675 8, D2972 0, D3283 0, D1365 0, D1453 0, D1460 0); all are covered by their absolute uncertainties (maximum '
 '|component| / u_abs 3.016e-06) and 0 non-zero components miss by more than 0.5 ULP.',
 'Serialization allowance (.99e): the stored master coefficients of the N = 40 bank are serialized with a 1e-99 relative allowance. Against the '
 'unserialized N = 40 alias estimate alone 270 coefficients exceed (worst ratio 1.258e+14 at master 18, eps^1); with the serialization allowance the '
 'worst master ratio is 0.411 (master 4, eps^1) and 0 coefficients exceed. The first-run (N = 20) comparison peaks at 0.704 and the batch A '
 'crossed-19 bank comparison at 0.7035 over 480 checks (0 exceedances).',
 'D189/D376 magnitude coincidence (non-match): the D189 Re(eps^-2) coefficient 6.587952753544642802211449521850413529771491275e-7 (identical in all '
 '4 charts, since eps^-2 is its leading non-vanishing order) agrees in all 45 printed significant digits in magnitude with the published eps^-1 '
 'value -6.58795275354464280221144952185041352977149127e-7 of D376 (qqbar-two_loop_born-0, family M292c53ee32, '
 'benchmarks/m292c53ee32-b46-batchA-bank), whose eps^-2 coefficient is exactly zero. The signs are opposite and the Laurent orders differ (eps^-2 vs '
 'eps^-1), so no published coefficient is equal to a coefficient of this package and no crossing claim is made: 16 printed occurrences x 4 charts = '
 '64 unsigned component pairs, 0 signed matches. Reviewer explanation: Four charts times 16 printed occurrences. D189 at order minus two is '
 'positive. D376 at order minus one is negative and has exactly zero double pole. Crossing by external permutation preserves epsilon powers and '
 'cannot map these leading terms. No equal signed coefficient or crossing claim. Four-digit floor magnitudes cannot establish 16 significant digits.',
 'Producer precision item: the producer recorded the independent confirmation of the N = 40 aliasing level as unmet pending cross-model '
 'certification; the independent certification then rechecked all 1680 stored route-A entries with its own fixed-point Taylor solver (no producer '
 'flow imports) and certified the bank with the serialization label.',
 'Reuse: 17 graphs reuse the first-run reductions and fresh-prime verifications byte for byte (independently re-checked by the reviewer); D1365, '
 'D1453 and D1460 were exported, reduced and verified in the v2 run. The 17 reused graphs supersede their first-run (N = 20) values, which were '
 'never published.',
 'Supplementary eps^1 is available for all 20 graphs in all 4 charts (eps1_beyond_science_orders); eps^-8..eps^-5 are kept as |value| and u_abs '
 '(vanishing_orders_m8_to_m5) and vanish within u_abs.',
 'Metadata references: the 20 stable ids appear without values in 95 places under benchmarks/ (15 topology routes in a gzip routing fixture of '
 'benchmarks/gg-factorized-top-current and 80 inventory or deferred-status records in the identity and results files of '
 "benchmarks/m0d83a1568c-batchB-5line-9graphs and benchmarks/m0d83a1568c-batchB2-5line-10graphs) and in the dashboard's own status tables (40, "
 'not_started); 0 published value-bearing records exist for them.',
 'Chart labels: the producer results file already uses the public chart names raw|mu=mt, exp|mu=mt, raw|mu2=1 and exp|mu2=1; the numbers and their '
 'layout are copied verbatim.']
LABEL_RULE = ('Every graph inherits all 11 standing labels of the pin-reconciliation addendum plus its per-graph additional_labels (D189: opposite sign at a '
 'different pole order from D376; D3420, D3672, D3675, D2972, D3283, D1365, D1453, D1460: 7 of 8 exporter controls); the master bank carries the '
 'serialization label. All 20 graphs are released with label; none is withheld.')
AUTHORIZATION = ('AUTHORIZED for public benchmark release by the pin-reconciliation addendum of the independent certification (GPT 6.3 Astra, PASS-WITH-FINDINGS): '
 '20 release-with-label (5 qqbar + 15 gg), 0 plain release, 0 withheld; the 84-master FamHeavy N = 40 bank is release-with-label. Addendum '
 'amendment: Supersedes prior withholding only for these exact pins. Prior scientific gates incorporated by reference, not rerun. Global labels '
 'apply to all releases.')
SCOPE_NOTE = ('Scope note: this package publishes all 20 FamHeavy 5-line targets of M0d83a1568c (qqbar D189, D388, D332, D329, D584 in qqbar-two_loop_born-0; gg '
 'D0726, D1756, D1825, D1243, D3416, D3420, D1240, D3641, D3672, D3675, D2972, D3283, D1365, D1453, D1460 in gg-two_loop_born-0): 20 / 20 = 100.0% '
 "of the FamHeavy 5-line targets. 17 graphs reuse the producer's first-run reductions byte for byte and 3 (D1365, D1453, D1460) were exported, "
 'reduced and verified in the v2 run; all 20 are contracted on the v2 N = 40 bank. 101 of the 164 n_l^0 graphs of M0d83a1568c are public after this '
 'package and 63 remain open.')
COINCIDENCE_NOTE = ('D189/D376 magnitude coincidence (non-match): the D189 Re(eps^-2) coefficient 6.587952753544642802211449521850413529771491275e-7 (identical in all '
 '4 charts, since eps^-2 is its leading non-vanishing order) agrees in all 45 printed significant digits in magnitude with the published eps^-1 '
 'value -6.58795275354464280221144952185041352977149127e-7 of D376 (qqbar-two_loop_born-0, family M292c53ee32, '
 'benchmarks/m292c53ee32-b46-batchA-bank), whose eps^-2 coefficient is exactly zero. The signs are opposite and the Laurent orders differ (eps^-2 vs '
 'eps^-1), so no published coefficient is equal to a coefficient of this package and no crossing claim is made: 16 printed occurrences x 4 charts = '
 '64 unsigned component pairs, 0 signed matches. Reviewer explanation: Four charts times 16 printed occurrences. D189 at order minus two is '
 'positive. D376 at order minus one is negative and has exactly zero double pole. Crossing by external permutation preserves epsilon powers and '
 'cannot map these leading terms. No equal signed coefficient or crossing claim. Four-digit floor magnitudes cannot establish 16 significant digits.')
COINCIDENCE = {'candidate': {'graph': 'D189',
               'stable_id': 'c7b77b66b50c59357e0ee7e826ed9ba0',
               'cell': 'qqbar-two_loop_born-0',
               'order': -2,
               'component': 're',
               'charts': ['raw|mu=mt', 'exp|mu=mt', 'raw|mu2=1', 'exp|mu2=1'],
               'printed': '6.587952753544642802211449521850413529771491275e-7'},
 'published': {'graph': 'D376',
               'stable_id': '929635f35ba0665dd667e7adb71fe07c',
               'cell': 'qqbar-two_loop_born-0',
               'integral_family': 'M292c53ee32',
               'package': 'benchmarks/m292c53ee32-b46-batchA-bank',
               'order': -1,
               'order_minus_2': 'exactly zero',
               'printed': ['-6.58795275354464280221144952185041352977149127e-7', '-6.5879527535446428022114495218504135297714912747902e-7'],
               'files': {'benchmarks/m292c53ee32-b46-batchA-bank/fixtures/graphs/qqbar-two_loop_born-0/929635f35ba0665dd667e7adb71fe07c.json.gz': 8,
                         'benchmarks/m292c53ee32-b46-batchA-bank/records/producer-record.json.gz': 4,
                         'benchmarks/m292c53ee32-b46-batchA-bank/review/reviewer-values.json.gz': 4}},
 'sign_relation': 'opposite',
 'laurent_order_relation': 'different (eps^-2 vs eps^-1)',
 'common_significant_digits': 45,
 'occurrences': 16,
 'component_pairs': 64,
 'signed_matches': 0,
 'classification': 'magnitude coincidence of opposite sign at a different Laurent order (non-match); no equal signed coefficient and no crossing '
                   'claim',
 'reviewer_explanation': 'Four charts times 16 printed occurrences. D189 at order minus two is positive. D376 at order minus one is negative and has '
                         'exactly zero double pole. Crossing by external permutation preserves epsilon powers and cannot map these leading terms. No '
                         'equal signed coefficient or crossing claim. Four-digit floor magnitudes cannot establish 16 significant digits.'}
ADDITIONAL_LABELS = {'D189': ['opposite sign at a different pole order from D376'],
 'D388': [],
 'D332': [],
 'D329': [],
 'D584': [],
 'D0726': [],
 'D1756': [],
 'D1825': [],
 'D1243': [],
 'D3416': [],
 'D3420': ['7 of 8 exporter controls detected. Colour pivot 0 carries no words.'],
 'D1240': [],
 'D3641': [],
 'D3672': ['7 of 8 exporter controls detected. Colour pivot 0 carries no words.'],
 'D3675': ['7 of 8 exporter controls detected. Colour pivot 0 carries no words.'],
 'D2972': ['7 of 8 exporter controls detected. Colour pivot 0 carries no words.'],
 'D3283': ['7 of 8 exporter controls detected. Colour pivot 0 carries no words.'],
 'D1365': ['7 of 8 exporter controls detected. Colour pivot 0 carries no words.'],
 'D1453': ['7 of 8 exporter controls detected. Colour pivot 0 carries no words.'],
 'D1460': ['7 of 8 exporter controls detected. Colour pivot 0 carries no words.']}
FAILED_LISTS = {'addendum_failed_or_unmet_first': [],
 'review_failed_or_unmet_first': ['Supplied bank digest differs from both the observed file and the pinned milestone. No release against that pin.',
                                  'Literal identifier absence fails. All 95 references are metadata only. No published values for these '
                                  'identifiers.'],
 'producer_failed_or_unmet_first': ['none unmet: G1 (140/140 flows, >= 80 d on all 24 crossed 5-line masters, 0 shortfalls against the batch A '
                                    'crossed-19 bank), G2 (3/3 exported, reduced, verified), G3 (20/20 contracted, 0 shortfalls), G4 (4/4 controls '
                                    'fire)',
                                    'NOTE (v2 vs v1, question answered): no first-run N = 20 master exceeds its full first-run allowance (10 alias + '
                                    'AB + 1e-60 serialization; max ratio 0.704 over 672 checks). The 10 alias + AB part alone is exceeded at 2 '
                                    'coefficients of master 18 (3-line, mask 224, eps^0 and eps^2; ratios 1.247, 1.675) - the same master and orders '
                                    'found in the block-250 v2 reference run; no 5-line master is affected (max ratio to the first-run u 2.28e-01)',
                                    'NOTE (G4/NC2 exporter built-in controls): 7/8 detected for D1365, D1453, D1460 (new) and D2972, D3283, D3420, '
                                    'D3672, D3675 (first-run exports); in every case the single undetected control is the colour-pivot-0 density '
                                    'scaling, vacuous because pivot 0 carries 0 words; no control was skipped; all non-vacuous controls detected',
                                    'UNMET (independent precision check): the ~1e-84..1e-107 aliasing of the N = 40 bank is supported by producer '
                                    'diagnostics only (N = 20 odd vs even vs N = 40, calibration, synthetic 640-bit DFT test); the only external '
                                    'reference (the batch A crossed-19 bank) uses the same N = 20 odd circle and cannot confirm beyond ~1e-60; '
                                    'cross-model certification is pending',
                                    'DEVIATION (admission): per-graph exporter caps of 2,000 CPU-s (x3 in parallel) exceed the 5,600 CPU-s hard cap '
                                    'if reserved, so steps were admitted on preregistered estimates + live CPU, with the hard cap enforced by a '
                                    'live-CPU guard (never triggered; no refusals)',
                                    'NOTE (reuse): reductions and fresh-prime verifications of the 17 first-run graphs are reused byte for byte from '
                                    'the first (N = 20) run (not recomputed); only their contraction against the v2 bank is new',
                                    'NOTE (primes): the task says 64-bit; the verification primes are 62-bit primes (fit 64-bit words), as in the '
                                    'first run',
                                    'NOTE (verifier independence): the fresh-prime verifier runs the same compiled modular IBP engine as the '
                                    'construction, unpruned, at primes and eps points disjoint from construction',
                                    "NOTE (cores): the producer's pinned CPU cores were shared with unrelated processes (wall times inflated; CPU "
                                    'accounting is per process)',
                                    'EXCLUSION: uncertainties exclude upstream binary64 rounding of the archived500 kinematics (m_t = '
                                    'binary64(173.3))'],
 'producer_results_failed_or_unmet_first': ['none']}
TOP_FAILED_KEYS = ['addendum_failed_or_unmet_first', 'review_failed_or_unmet_first', 'producer_failed_or_unmet_first']
REVIEW_RECORDS = [['independent certification release record',
  'withhold bank and all 20 dependent graphs pending pin reconciliation',
  'withhold of the bank and all 20 graphs, solely because of the mistyped bank digest; scientific checks recorded in full'],
 ['pin-reconciliation addendum (amends the release record)',
  'PASS-WITH-FINDINGS',
  '20 release-with-label, 0 plain release, 0 withheld; bank release-with-label; 11 standing labels']]
CATALOGUE_OVERLAP = {'files_scanned': 6191,
 'graph_id_overlap': 0,
 'previously_published_family_keys': 67,
 'signed_matches_above_16_digits': 0,
 'unsigned_matches_above_16_digits': 64,
 'unsigned_explained_by_D189_D376_coincidence': 64,
 'unexplained_matches_above_16_digits': 0,
 'max_common_significant_digits_elsewhere': 15,
 'match_threshold_significant_digits': 17,
 'published_value_bearing_records': 0,
 'scope': 'every git-tracked file of the repository at base revision 1cdc0f1e, gzip members decompressed'}
STABLE_IDS = {'D189': ['c7b77b66b50c59357e0ee7e826ed9ba0', 'qqbar-two_loop_born-0'],
 'D388': ['91398352d25699888fa9fdd1b8544ea7', 'qqbar-two_loop_born-0'],
 'D332': ['cc1dcf71c70549b60386e3c6e3ad9cf9', 'qqbar-two_loop_born-0'],
 'D329': ['898bb8326641d44083a93d12b1d7608b', 'qqbar-two_loop_born-0'],
 'D584': ['1b9d6769b546d2de95d80c63809db21d', 'qqbar-two_loop_born-0'],
 'D0726': ['f4becd0a161c51372d46de9e9b293f4a', 'gg-two_loop_born-0'],
 'D1756': ['e494447df9544c9df1a098d5fa6cac8a', 'gg-two_loop_born-0'],
 'D1825': ['472563274fcda24f9d0be352c1ddb55c', 'gg-two_loop_born-0'],
 'D1243': ['1ab0b7f40b332118da3f02a0aa7f34cf', 'gg-two_loop_born-0'],
 'D3416': ['399410554a043130f0dfdab19bbb7d85', 'gg-two_loop_born-0'],
 'D3420': ['781e1246eff16598173953d0e0eb8ad1', 'gg-two_loop_born-0'],
 'D1240': ['7473f2d4e30d2ee66d725ce6b0dd5705', 'gg-two_loop_born-0'],
 'D3641': ['9065dde92d88a57b106a6cea7348fcc6', 'gg-two_loop_born-0'],
 'D3672': ['ef5ff0dc5ec3cee11ca4cd78a8a4a274', 'gg-two_loop_born-0'],
 'D3675': ['0e425adbef95652d248dd61c2ff6876c', 'gg-two_loop_born-0'],
 'D2972': ['36b2e03ecd0881c472e96e593eec906d', 'gg-two_loop_born-0'],
 'D3283': ['24d4f76800c7c7e0f63196a088769a21', 'gg-two_loop_born-0'],
 'D1365': ['802baeb4d3bf2b45ff24dd60df9ec0ea', 'gg-two_loop_born-0'],
 'D1453': ['0c4681a5f155b0814da30348cb1ba13a', 'gg-two_loop_born-0'],
 'D1460': ['0609c2b96584f6b19c539e14d9a91dc2', 'gg-two_loop_born-0']}
TOPS = {'D189': [6, 221, [217], 'S217'],
 'D388': [5, 217, [217], 'S217'],
 'D332': [6, 252, [248], 'S248'],
 'D329': [6, 245, [181, 229], 'S229'],
 'D584': [6, 215, [151, 199], 'S199'],
 'D0726': [6, 221, [217], 'S217'],
 'D1756': [5, 217, [217], 'S217'],
 'D1825': [6, 221, [217], 'S217'],
 'D1243': [6, 252, [248], 'S248'],
 'D3416': [6, 252, [248], 'S248'],
 'D3420': [6, 252, [248], 'S248'],
 'D1240': [6, 245, [181, 229], 'S229'],
 'D3641': [6, 245, [181, 229], 'S229'],
 'D3672': [5, 218, [218], 'S218'],
 'D3675': [5, 218, [218], 'S218'],
 'D2972': [6, 246, [182, 230], 'S230'],
 'D3283': [6, 243, [179, 227], 'S227'],
 'D1365': [6, 215, [151, 199], 'S199'],
 'D1453': [6, 222, [218], 'S218'],
 'D1460': [6, 222, [218], 'S218']}
SEVEN8 = ['D3420', 'D3672', 'D3675', 'D2972', 'D3283', 'D1365', 'D1453', 'D1460']
ULP_BY_GRAPH = {'D189': 16,
 'D388': 16,
 'D332': 16,
 'D329': 8,
 'D584': 0,
 'D0726': 16,
 'D1756': 16,
 'D1825': 20,
 'D1243': 16,
 'D3416': 16,
 'D3420': 16,
 'D1240': 8,
 'D3641': 8,
 'D3672': 8,
 'D3675': 8,
 'D2972': 0,
 'D3283': 0,
 'D1365': 0,
 'D1453': 0,
 'D1460': 0}
EXPORTER = {'D189': {'source': 'first-run export reused byte for byte', 'builtin_controls': '8/8 detected', 'undetected_controls_note': 'none'},
 'D388': {'source': 'first-run export reused byte for byte', 'builtin_controls': '8/8 detected', 'undetected_controls_note': 'none'},
 'D332': {'source': 'first-run export reused byte for byte', 'builtin_controls': '8/8 detected', 'undetected_controls_note': 'none'},
 'D329': {'source': 'first-run export reused byte for byte', 'builtin_controls': '8/8 detected', 'undetected_controls_note': 'none'},
 'D584': {'source': 'first-run export reused byte for byte', 'builtin_controls': '8/8 detected', 'undetected_controls_note': 'none'},
 'D0726': {'source': 'first-run export reused byte for byte', 'builtin_controls': '8/8 detected', 'undetected_controls_note': 'none'},
 'D1756': {'source': 'first-run export reused byte for byte', 'builtin_controls': '8/8 detected', 'undetected_controls_note': 'none'},
 'D1825': {'source': 'first-run export reused byte for byte', 'builtin_controls': '8/8 detected', 'undetected_controls_note': 'none'},
 'D1243': {'source': 'first-run export reused byte for byte', 'builtin_controls': '8/8 detected', 'undetected_controls_note': 'none'},
 'D3416': {'source': 'first-run export reused byte for byte', 'builtin_controls': '8/8 detected', 'undetected_controls_note': 'none'},
 'D3420': {'source': 'first-run export reused byte for byte',
           'builtin_controls': '7/8 detected',
           'undetected_controls_note': 'the single undetected control is the colour-pivot-0 density scaling, vacuous because pivot 0 carries 0 '
                                       'words'},
 'D1240': {'source': 'first-run export reused byte for byte', 'builtin_controls': '8/8 detected', 'undetected_controls_note': 'none'},
 'D3641': {'source': 'first-run export reused byte for byte', 'builtin_controls': '8/8 detected', 'undetected_controls_note': 'none'},
 'D3672': {'source': 'first-run export reused byte for byte',
           'builtin_controls': '7/8 detected',
           'undetected_controls_note': 'the single undetected control is the colour-pivot-0 density scaling, vacuous because pivot 0 carries 0 '
                                       'words'},
 'D3675': {'source': 'first-run export reused byte for byte',
           'builtin_controls': '7/8 detected',
           'undetected_controls_note': 'the single undetected control is the colour-pivot-0 density scaling, vacuous because pivot 0 carries 0 '
                                       'words'},
 'D2972': {'source': 'first-run export reused byte for byte',
           'builtin_controls': '7/8 detected',
           'undetected_controls_note': 'the single undetected control is the colour-pivot-0 density scaling, vacuous because pivot 0 carries 0 '
                                       'words'},
 'D3283': {'source': 'first-run export reused byte for byte',
           'builtin_controls': '7/8 detected',
           'undetected_controls_note': 'the single undetected control is the colour-pivot-0 density scaling, vacuous because pivot 0 carries 0 '
                                       'words'},
 'D1365': {'source': "exported in the producer's v2 run",
           'exporter_complete': True,
           'C1_graph_failures': 0,
           'C2_worst_scaled_error': 3.705045653838066e-15,
           'born_ward_nonzero': 0,
           'builtin_controls': '7/8 detected',
           'undetected_controls': [4],
           'undetected_vacuous': [4],
           'undetected_non_vacuous': [],
           'first_carrying_pivot': 1,
           'pivot0_words': 0,
           'threads': 1},
 'D1453': {'source': "exported in the producer's v2 run",
           'exporter_complete': True,
           'C1_graph_failures': 0,
           'C2_worst_scaled_error': 4.09446741880956e-15,
           'born_ward_nonzero': 0,
           'builtin_controls': '7/8 detected',
           'undetected_controls': [4],
           'undetected_vacuous': [4],
           'undetected_non_vacuous': [],
           'first_carrying_pivot': 1,
           'pivot0_words': 0,
           'threads': 1},
 'D1460': {'source': "exported in the producer's v2 run",
           'exporter_complete': True,
           'C1_graph_failures': 0,
           'C2_worst_scaled_error': 3.0946122942458774e-15,
           'born_ward_nonzero': 0,
           'builtin_controls': '7/8 detected',
           'undetected_controls': [4],
           'undetected_vacuous': [4],
           'undetected_non_vacuous': [],
           'first_carrying_pivot': 1,
           'pivot0_words': 0,
           'threads': 1}}
FINDING_KEYS = ['a_inventory_scope_and_closure',
 'b_master_bank_n40_and_serialization_allowance',
 'c_independent_algebra_and_exporter',
 'd_160_digit_audit_and_numerical_zeros',
 'e_negative_controls',
 'f_pin_reconciliation',
 'g_repository_overlap_audit',
 'h_review_process_and_resources']
F_PIN = {'a': [20, 20, 20, 164, 81, 101, 63, 17], 'b': [84, 40, 270, 0, '0.411'], 'd': [188, 0, 144], 'g': [0, 64, 0, 0, 0, 0]}
REVIEW_MASTER = {'all': {'strict': ['125767057257884.5955036397180740209595200072696551825138', 18, 1],
         'total': ['0.4113444167577130345370855882959382134016214845251075758', 4, 1],
         'spread': ['3.151728596902121193863515377215361740530833360199631735e-106', 79, 3],
         'v1_total': ['0.7035033399389655948907747781208716633564560990689652203', 18, 0],
         'v1_strict': ['1.675378138253629306230662419263792005578060351991127353', 18, 2]},
 'five': {'strict': ['2333136.353978281093128648794075354504606934217245046499', 74, -1],
          'total': ['0.3802123710576007116612652396963188376351266926201951488', 66, -1],
          'spread': ['3.151728596902121193863515377215361740530833360199631735e-106', 79, 3],
          'v1_total': ['0.2283040097629340356408802597974038380612610660598678244', 70, 2],
          'v1_strict': ['0.2283040299364489581409592305995812392006190876885740274', 70, 2]},
 'sub': {'strict': ['125767057257884.5955036397180740209595200072696551825138', 18, 1],
         'total': ['0.4113444167577130345370855882959382134016214845251075758', 4, 1],
         'spread': ['2.184331204268410077226561921158735824640911064913270729e-106', 20, 3],
         'v1_total': ['0.7035033399389655948907747781208716633564560990689652203', 18, 0],
         'v1_strict': ['1.675378138253629306230662419263792005578060351991127353', 18, 2]},
 'master18': {'strict': ['125767057257884.5955036397180740209595200072696551825138', 18, 1],
              'total': ['0.28339498795548795257704439255491035552893455192175068', 18, -1],
              'spread': ['3.531593121176302700369556535248127788488891727908874706e-113', 18, 2],
              'v1_total': ['0.7035033399389655948907747781208716633564560990689652203', 18, 0],
              'v1_strict': ['1.675378138253629306230662419263792005578060351991127353', 18, 2]},
 'strict_exceeded': 270,
 'total_exceeded': 0,
 'analytic18': ['5.388865676625166247607471633856912777125035062041466007e-118', 18, 2],
 'root_error': '1.175680717432885413281216904714664945634377072907024641e-187',
 'grid_vs_stored': ['0.4439291506932031400383333789599075828210109495794155904', 25, 13],
 'unrounded_grid_vs_extrapolation': ['0.00179343498295718149972049465109926343913159856157080147', 80, -3],
 'batch_A_crossed19_bank': ['0.7035033399389655948907747781208716633562142151166115286', 18, 0],
 'batch_A_crossed19_bank_checks': 480}
REVIEW_GRAPHS = {'stored_component': ['0.09862271532954250170706352239441777775358880697597555433', 'D1453', 'exp|mu=mt', -2],
 'stored_mod': ['0.09862271532954250170706352239441777775358880697597555433', 'D1453', 'exp|mu=mt', -2],
 'ref_component': ['0.09862271532954250170706352239441777775358880697597560877', 'D1453', 'exp|mu=mt', -2],
 'ref_mod': ['0.09862271532954250170706352239441777775358880697597560877', 'D1453', 'exp|mu=mt', -2],
 'prior': ['0.100883977900552486187845303867403314917127069510049678', 'D2972', 'exp|mu=mt', -5],
 'prior_count': 680,
 'transport': '0.093902802228500209084896707278741746395586031754912388',
 'floor_max': ['0.000003011154614407515271151269743364825179958747811314965573', 'D2972', 'exp|mu=mt', -5],
 'ulp_gt_half': 188,
 'zero_complex': 144,
 'zero_components': 188,
 'max_zero_ratio': '0.000003015846856524974717183380513018986627426467890476190476'}
REVIEW_CONTROLS = {'master65': '2.037213586439576540271896031999416338141812573400733765',
 'sign': 'A00 sign residual -4',
 'flipped_word_min': 21,
 'scale_min': '51939424798022554498240712334256211345327733.02568040996'}
REVIEW_ALGEBRA = {'union_rows': 89,
 'bank_rows': 84,
 'empty_derivative': 2,
 'monic_rows': 88,
 'exact_products': 674,
 'blocks': 11,
 'primes': [10273756198321568347, 10273756198321689701],
 'matrix_checks': 178,
 'graph_checks': 40,
 'residuals': 0}
REQUESTED_BANK_SHA256 = '85b7ff63f587d0e190453e7b69158d26333c8f969a7756f58a40ccd81a6d655d'
OVERLAP_KEYS = ['signed_matches_above_16_digits',
 'unsigned_matches_above_16_digits',
 'unsigned_explained_by_D189_D376_coincidence',
 'unexplained_matches_above_16_digits',
 'graph_id_overlap',
 'dashboard_key_collisions',
 'published_value_bearing_records',
 'internal_matches_above_16_digits_between_graphs',
 'gzip_unreadable',
 'max_common_significant_digits_elsewhere',
 'files_scanned',
 'previously_published_family_keys']
OVERLAP_NUMBERS = [0, 64, 64, 0, 0, 0, 0, 0, 0, 15, 6191, 67]
METADATA_REFS = {'benchmarks': 95,
 'dashboard': 40,
 'total': 135,
 'note': '95 non-value references under benchmarks/ (15 topology routes in a gzip routing fixture and 80 inventory or deferred-status records in the '
         'identity and results files of benchmarks/m0d83a1568c-batchB-5line-9graphs and benchmarks/m0d83a1568c-batchB2-5line-10graphs), matching the '
         "reviewer's census of 95; 40 in the dashboard's own status tables (not_started); none carries a value",
 'by_file': {'benchmarks/gg-factorized-top-current (gzip routing fixture)': {'occurrences': 15, 'graphs': 15},
             'benchmarks/m0d83a1568c-batchB-5line-9graphs/identity.json': {'occurrences': 20, 'graphs': 20},
             'benchmarks/m0d83a1568c-batchB-5line-9graphs/results.json': {'occurrences': 20, 'graphs': 20},
             'benchmarks/m0d83a1568c-batchB2-5line-10graphs/identity.json': {'occurrences': 20, 'graphs': 20},
             'benchmarks/m0d83a1568c-batchB2-5line-10graphs/results.json': {'occurrences': 20, 'graphs': 20},
             'dashboard/data.json': {'occurrences': 20, 'graphs': 20},
             'dashboard/remaining/gg-two_loop_born-0-items.jsonl': {'occurrences': 15, 'graphs': 15},
             'dashboard/remaining/qqbar-two_loop_born-0-items.jsonl': {'occurrences': 5, 'graphs': 5}}}
PREVIOUS_KEYS = [['02fa1e9019f881c3edea91f0c96cf260', 'gg-two_loop_born-0'],
 ['05b613e00128cdebe1c68af8e8b851b2', 'qqbar-two_loop_born-0'],
 ['08898525e66cedbe7cef99fb63a257e3', 'gg-two_loop_born-0'],
 ['0b9e127d19567a71bc7bf8d3537989f4', 'gg-two_loop_born-0'],
 ['1023156366dd52ee3e6a731f244e206f', 'gg-two_loop_born-0'],
 ['10e79797ec710ae92cb7589a0fbe08e6', 'gg-two_loop_born-0'],
 ['1315c0aa70e98475483c3fce976a0b7a', 'gg-two_loop_born-0'],
 ['155205fe81f63c288fa467fb9d06841d', 'gg-two_loop_born-0'],
 ['1be01b146c208a3639ce47598bc5beb7', 'gg-two_loop_born-0'],
 ['1cf8e009baf8af1272c1e6a7e40fe557', 'gg-two_loop_born-0'],
 ['1e645e0c017514600d67f5274aeb6513', 'qqbar-two_loop_born-0'],
 ['2b5a1ccdf862a406dcfb29fcb745b097', 'gg-two_loop_born-0'],
 ['2be3944c87e567618ee2ac1c9a630450', 'gg-two_loop_born-0'],
 ['312481a2460fa2775e11d5b0fe2ab782', 'gg-two_loop_born-0'],
 ['37d27cf100913b44aa154ed4f9f98c01', 'gg-two_loop_born-0'],
 ['423b31dc4f67e9692569efd7c3546874', 'gg-two_loop_born-0'],
 ['461ce333ecb8c7e12e1b5933f6f206ce', 'gg-two_loop_born-0'],
 ['5020abe6291f7082e8a65042fd757fa7', 'gg-two_loop_born-0'],
 ['5022102f1eb379dd785138a6b571553a', 'gg-two_loop_born-0'],
 ['50c954aa5cb47a60a80a62690cee1791', 'gg-two_loop_born-0'],
 ['542cce1f042f773511b7ebbcbdf3e93a', 'gg-two_loop_born-0'],
 ['57cc2472a7d8b191ce95a656b769727e', 'gg-two_loop_born-0'],
 ['5afea0a20e59ef937e9a32d33d7d6d8c', 'gg-two_loop_born-0'],
 ['5ce3f1695b215f313e0c8a8c7817fe7e', 'gg-two_loop_born-0'],
 ['61d035c931e186d90c72eaff688f028c', 'qqbar-two_loop_born-0'],
 ['69c6a00a240726773adb8090dcdc52ca', 'qqbar-two_loop_born-0'],
 ['6b993d7cb8fae5856800c20a163a39ec', 'qqbar-two_loop_born-0'],
 ['6c6de1b3a907abc67f1cd2f510e6512d', 'qqbar-two_loop_born-0'],
 ['7058278f67002d0e8077a22d54825bf3', 'gg-two_loop_born-0'],
 ['7ae7c0aab6c9a17214693186b471e7fd', 'qqbar-two_loop_born-0'],
 ['7d6b361fc8655ae889c7541a7f4b846f', 'qqbar-two_loop_born-0'],
 ['7f6346e185837905dbb8e199d80fab52', 'gg-two_loop_born-0'],
 ['80f6ba1dfa07e78a748bdd9716971605', 'qqbar-two_loop_born-0'],
 ['8441857642218a3346b3e204d79844d8', 'gg-two_loop_born-0'],
 ['85d95b1b00515678aa448a07352aebc3', 'qqbar-two_loop_born-0'],
 ['87fb1813731ac12438ced2fd703b8d75', 'gg-two_loop_born-0'],
 ['8d23611c20ceeb53e777918bb37d8e38', 'gg-two_loop_born-0'],
 ['90c1f527881d1dc6fb52153957a1267d', 'qqbar-two_loop_born-0'],
 ['923f2c7ef584c5d72092ded540b350d2', 'gg-two_loop_born-0'],
 ['92c196adc50d2f486e79b53fc1867527', 'qqbar-two_loop_born-0'],
 ['9a68c0570032aba5c12dd2aef571d5de', 'gg-two_loop_born-0'],
 ['9db4b0682d5dd3914436e68430021c58', 'qqbar-two_loop_born-0'],
 ['9dfe9f41c263aec46075d6d8ecdbe459', 'gg-two_loop_born-0'],
 ['9e550e58336b379b6c5c964b2b081d26', 'gg-two_loop_born-0'],
 ['9ef4f27c44433e6adc7fc13bd50c3ae3', 'gg-two_loop_born-0'],
 ['9f827433428707c1fe874ffcb863135c', 'gg-two_loop_born-0'],
 ['b513e513f4a1016cbb1b734a4359823d', 'gg-two_loop_born-0'],
 ['ba15217874cb113234f4bf6b8f6a67ad', 'gg-two_loop_born-0'],
 ['bccdde9babd8b54bc488aec32876bd6e', 'gg-two_loop_born-0'],
 ['c527759be5fe337695e567eff45f3acf', 'gg-two_loop_born-0'],
 ['c69454d0a26d665f9005cff2fa1d19be', 'gg-two_loop_born-0'],
 ['c6e79b46db4c52beae249fb79f33f861', 'gg-two_loop_born-0'],
 ['cad7a9253cc0a5f44125e664da8050a1', 'gg-two_loop_born-0'],
 ['cb1e7d16641a7f0e6551d246b98b76d5', 'gg-two_loop_born-0'],
 ['d3bacfd2c638662775bec36e725cc07c', 'gg-two_loop_born-0'],
 ['d6e802d3d3dabef00c0bf079f1a9dcdb', 'qqbar-two_loop_born-0'],
 ['d98db7fc670b60c346f991cdb4805586', 'qqbar-two_loop_born-0'],
 ['dc57c742145ca2ffe15d3816166a94a0', 'gg-two_loop_born-0'],
 ['dc61950ca418592110950546b22fa584', 'gg-two_loop_born-0'],
 ['e579e9823b113f9e57de264ee4f48c0d', 'gg-two_loop_born-0'],
 ['e85103eed76bd4b1b50cca6d6229b77c', 'qqbar-two_loop_born-0'],
 ['ea8e8a8f3654e773490f16fb4f62b064', 'gg-two_loop_born-0'],
 ['ec00ff185762c7473dc1492c0b506740', 'gg-two_loop_born-0'],
 ['f0317f07dd5d6384f4bffef489c18b4b', 'qqbar-two_loop_born-0'],
 ['f41eb120f6f970294975ccd39f04fffe', 'gg-two_loop_born-0'],
 ['f8b31209ce0943154c5e94d31599e8b2', 'gg-two_loop_born-0'],
 ['fcd56cbff054b2ad760484b04762a4a6', 'gg-two_loop_born-0']]
PREVIOUS_PACKAGES = ['m0d83a1568c-batchA-25graphs',
 'm0d83a1568c-batchA-crossed19',
 'm0d83a1568c-batchB-5line-9graphs',
 'm0d83a1568c-batchB2-5line-10graphs',
 'm0d83a1568c-batchC1-6line-2graphs',
 'm0d83a1568c-batchC2-6line-2graphs']
PENDING = [['benchmarks/m8fe7e9b8b1-batchA-crossed17', 17, 0],
 ['benchmarks/m0d83a1568c-batchC2-6line-2graphs', 2, 0],
 ['benchmarks/m8fe7e9b8b1-batchA-crossed-final18', 18, 0],
 ['benchmarks/m8fe7e9b8b1-batchB2-5line-3graphs', 3, 0],
 ['benchmarks/m8fe7e9b8b1-batchB1-5line-6graphs', 6, 0]]
COUNTS = {'before': {'total_complete': 2466, 'total_graphs': 4482, 'gg-two_loop_born-0': [1560, 3313], 'qqbar-two_loop_born-0': [376, 639]},
 'after': {'total_complete': 2486, 'total_graphs': 4482, 'gg-two_loop_born-0': [1575, 3313], 'qqbar-two_loop_born-0': [381, 639]}}
FAMILY_CENSUS = {'dashboard_n_l0_graphs_of_family': 164,
 'per_cell': {'gg-two_loop_born-0': {'graphs': 126, 'public_before': 64, 'public_after': 79, 'open_after': 47},
              'qqbar-two_loop_born-0': {'graphs': 38, 'public_before': 17, 'public_after': 22, 'open_after': 16}},
 'public_before_this_package': 81,
 'this_package': 20,
 'public_after': 101,
 'open_after': 63,
 'previously_published_by_m0d83a1568c_packages': 67,
 'earlier_public_from_benchmarks/gg-nl0-two-loop-self-energy-42': 14,
 'famheavy_5line': {'targets': 20,
                    'this_package': ['D189',
                                     'D388',
                                     'D332',
                                     'D329',
                                     'D584',
                                     'D0726',
                                     'D1756',
                                     'D1825',
                                     'D1243',
                                     'D3416',
                                     'D3420',
                                     'D1240',
                                     'D3641',
                                     'D3672',
                                     'D3675',
                                     'D2972',
                                     'D3283',
                                     'D1365',
                                     'D1453',
                                     'D1460'],
                    'public_before': 0,
                    'public_after': 20,
                    'open_after': 0,
                    'percent': '100.0%',
                    'qqbar': {'targets': 5, 'public_after': 5, 'graphs': ['D189', 'D388', 'D332', 'D329', 'D584']},
                    'gg': {'targets': 15,
                           'public_after': 15,
                           'graphs': ['D0726',
                                      'D1756',
                                      'D1825',
                                      'D1243',
                                      'D3416',
                                      'D3420',
                                      'D1240',
                                      'D3641',
                                      'D3672',
                                      'D3675',
                                      'D2972',
                                      'D3283',
                                      'D1365',
                                      'D1453',
                                      'D1460']}},
 'note': 'the 20 FamHeavy 5-line targets of M0d83a1568c (qqbar D189, D388, D332, D329, D584; gg D0726, D1756, D1825, D1243, D3416, D3420, D1240, '
         'D3641, D3672, D3675, D2972, D3283, D1365, D1453, D1460) are all released by this package: 20 / 20 = 100.0%; 101 of the 164 n_l^0 graphs of '
         'M0d83a1568c are public after it and 63 remain open'}
PRODUCER_DIGESTS = {'c7b77b66b50c59357e0ee7e826ed9ba0|qqbar-two_loop_born-0': '82ae43ce0267188736454397a9ab5d2fe969fa7da772c137c6f0b25c910355fc',
 '91398352d25699888fa9fdd1b8544ea7|qqbar-two_loop_born-0': '899dfe44577b9a552e95769c3f3ed79e261a55668b4b187aeb1aba8f20e35a9c',
 'cc1dcf71c70549b60386e3c6e3ad9cf9|qqbar-two_loop_born-0': '200bce483e11e7aa14b182f18865255d867a051e135db4cff846005add38bc8e',
 '898bb8326641d44083a93d12b1d7608b|qqbar-two_loop_born-0': '1bd204c57fa84e6155ba20b9268cc30cc59de2666c53257aeb091c18df2e35cf',
 '1b9d6769b546d2de95d80c63809db21d|qqbar-two_loop_born-0': '784ec017864cf34bf0e14e37936677bdd64b1d3e4c3a850a86322949d4323278',
 'f4becd0a161c51372d46de9e9b293f4a|gg-two_loop_born-0': 'd84d13cd6551e9a7d2d64c91e04687abdda7a3fa14533a8edb36bf71f530ef1d',
 'e494447df9544c9df1a098d5fa6cac8a|gg-two_loop_born-0': 'c434a94ff5d1d50bcd0544e2dea0e7f7788158aed06a58a808bad1b9c1385df4',
 '472563274fcda24f9d0be352c1ddb55c|gg-two_loop_born-0': 'd78a32b6fe5eecc0368f6a11ec8646cc6349487c23ed403e2ed3fa84bd0df65e',
 '1ab0b7f40b332118da3f02a0aa7f34cf|gg-two_loop_born-0': '0d22674061c35be08fe71e7155c08a4af3d2bcfd9ec4d40716e84930fdc240ab',
 '399410554a043130f0dfdab19bbb7d85|gg-two_loop_born-0': '407d4e3e4caf1dc4aafc95090cc23df36daaeeab28d6f0d7536ff8cf73cd1727',
 '781e1246eff16598173953d0e0eb8ad1|gg-two_loop_born-0': '1c9a88146b849957187ad1004e573e5e02fc53fcd85aaad3fc9be35ff073d8a3',
 '7473f2d4e30d2ee66d725ce6b0dd5705|gg-two_loop_born-0': '8ae7d81a887891bf70b5140442ee0971bb66070e17334038ba0d25b62e013813',
 '9065dde92d88a57b106a6cea7348fcc6|gg-two_loop_born-0': 'c74f67e02c999863bf7bfa1a9a1172e94c4dbe8eb790302c2eae9ad9bf26883d',
 'ef5ff0dc5ec3cee11ca4cd78a8a4a274|gg-two_loop_born-0': '4469b957498a41424f73e2476ca4ad8ce476d8b0f803feb45021128e8660fbdc',
 '0e425adbef95652d248dd61c2ff6876c|gg-two_loop_born-0': 'f5936917ea48d1b84c8860f83f23119790ff5cd61d3f1e8e2685fa9af5b3139d',
 '36b2e03ecd0881c472e96e593eec906d|gg-two_loop_born-0': 'f8739a34c359a40cf408f0c81d4d837007a7025d6955a0cb3434cb21db039099',
 '24d4f76800c7c7e0f63196a088769a21|gg-two_loop_born-0': '59f40e5b95a6360a50b870b52bfad9047a284f86df850a58bd25cac5ae549e6b',
 '802baeb4d3bf2b45ff24dd60df9ec0ea|gg-two_loop_born-0': 'a25271f99931bea6394e3745875f10c2f88f0ade6e09f2546bc4e559577aa030',
 '0c4681a5f155b0814da30348cb1ba13a|gg-two_loop_born-0': '5cffd3e2b35d58d0663a584724d61cd29a1aa3f81a1eb2592982210a33d593a7',
 '0609c2b96584f6b19c539e14d9a91dc2|gg-two_loop_born-0': 'ce1dc8217d7680f8a3e7b348773acf1559fb5a3a28ee96625ae8be28e1153980'}
PRODUCER_RECORD_DIGESTS = {'c7b77b66b50c59357e0ee7e826ed9ba0|qqbar-two_loop_born-0': '5f4e94180405e12a98e427316ce53b35cb0ce00715a3f7b0eb9182e417ab7b3d',
 '91398352d25699888fa9fdd1b8544ea7|qqbar-two_loop_born-0': '8d35c742485b1f17d8f5292e7277aade8d2104d8835b59b2b699a08bb5c19cfd',
 'cc1dcf71c70549b60386e3c6e3ad9cf9|qqbar-two_loop_born-0': '0433da7380ef1c12d56018480dc50b8ba3c5ded4e40259da7e0f1c3d62d685e0',
 '898bb8326641d44083a93d12b1d7608b|qqbar-two_loop_born-0': 'f1b324233393460b36848934a41c5b3fb5abe33ef5292dddc8a0d36ef68fab16',
 '1b9d6769b546d2de95d80c63809db21d|qqbar-two_loop_born-0': 'e53da7ef142317c29f01261df326229a851fe6c4167450fa8edb4a5787e9a1e5',
 'f4becd0a161c51372d46de9e9b293f4a|gg-two_loop_born-0': 'a820b8f8631475166d6e7019d028ed1ce67fd7758c614631b10167084fd10d2e',
 'e494447df9544c9df1a098d5fa6cac8a|gg-two_loop_born-0': 'cc011efba9d8c5dd820a8b94cd1e93e9cfad1bef7d117dee12e449ae186d65bf',
 '472563274fcda24f9d0be352c1ddb55c|gg-two_loop_born-0': 'c1d06fcfd4eab4d61beecbb84f8d0f1176615c01a6707c27b9dcc6b3d7fe27f7',
 '1ab0b7f40b332118da3f02a0aa7f34cf|gg-two_loop_born-0': '021eaa8e1841d2a62a275e749f3f6642b8a439adba50631a669ea4b940958f7a',
 '399410554a043130f0dfdab19bbb7d85|gg-two_loop_born-0': '50d87886507df35973ad21d02e6941f03ca657b96662e6edcb90681f642c149e',
 '781e1246eff16598173953d0e0eb8ad1|gg-two_loop_born-0': '4715568a92984a1fd36a5513ae25d3de2a56b5aa1363191f345b25e7b846f16c',
 '7473f2d4e30d2ee66d725ce6b0dd5705|gg-two_loop_born-0': '0f1c93b163edb426684e9f780907b8d6f238f3383120ab155b13a748b600f2a7',
 '9065dde92d88a57b106a6cea7348fcc6|gg-two_loop_born-0': '7a3d7ae13cd74ac023ab685d74763df3da117564a6a8f07f2b9e74dbfbea8d18',
 'ef5ff0dc5ec3cee11ca4cd78a8a4a274|gg-two_loop_born-0': '530f522be3e98e278f35c0143f54c106e25a34e82eaabf07744340edf7018ee5',
 '0e425adbef95652d248dd61c2ff6876c|gg-two_loop_born-0': '84a2bb4dc98733cf2cb4ef792d4ee4b5130df088e80792121fef0b588a2571f1',
 '36b2e03ecd0881c472e96e593eec906d|gg-two_loop_born-0': '6b4187161e5840f1facfa58b0241d541c0888300398aa8344e37aff243fbf42d',
 '24d4f76800c7c7e0f63196a088769a21|gg-two_loop_born-0': 'f9f58995c9a932a54f569e7c96fd059bdb8724aa0e65641404e84d3f860449e2',
 '802baeb4d3bf2b45ff24dd60df9ec0ea|gg-two_loop_born-0': '7fa194257879926726cf892ee27cd178dd01303910c2a1d1a4efec24052a9956',
 '0c4681a5f155b0814da30348cb1ba13a|gg-two_loop_born-0': '5b298aac18fcdeaa04128db692ba7a7cd3b8b73ac59064ddb8c271d3433fbc6a',
 '0609c2b96584f6b19c539e14d9a91dc2|gg-two_loop_born-0': '47ed07a889f495b9b12faabb96fc7b8f611693889cca94cd0c71b615cee40dc2'}
INPUT_PINS = {'producer_results': '649771fd94936c7976e2a561883a39b2d5a91bc37b19200c4bca638855507637',
 'producer_masters': '85b7ff63f587d0e190453e7b76158d26333c8f969a7756f58a40ccd81a6d655d',
 'producer_milestone': '998c7865e2dd9d128116764b1bfb7aa36e094629286ab58e88fe1ea3a0136136',
 'review_release': 'c8275592c0da1b89398bd47fc6dfdf83dc60ace09335d2232fde8e23b8d7ebd4',
 'review_milestone': 'acba895bafdd0dc409e8ac0c213d86b9305d74057decd249896c6c00ba096ca5',
 'review_addendum': '54dece5afbdfd9b464f74ae32da625c0335d91260ee86726004cbd548df61703',
 'addendum_milestone': '26aab5b586e9ac355cfaf70f0cd55f685c0cdb9a1f02e7a9337360d882c3f06e'}
INPUT_CONTENT_PINS = {'producer_results': 'aaf17c97c4727f1c7ea4aaa4e4f5dd1b80065f6e60f4a7ce674888118f5ad4d8',
 'producer_masters': '2f5b691187388969cf0a96745a51f437157511284ea88d361b451c1c30d83c5e',
 'producer_milestone': '486ce534c678bd321b5a7634d1bcf3c0fb936eaf47c27b918f6f3697dfa5e01d',
 'review_release': '47033c16e7e0546d4d1d0ce326cbcb94ad00ceb7c62e16b05e8da9b2aaf4e960',
 'review_milestone': 'd55266d19b5a6c25a85cf71995b7d79f6cb16e6578317e0b26f1f0386bca8b00',
 'review_addendum': 'd6aa05b57840519c314de9b881489e970aad3f547f3e32801fb4bc5657b8058a',
 'addendum_milestone': '40222089f273db02fa66c37736aef74178d520a2fb8e43754553e8326c380e34'}


class Fail(Exception):
    pass


def sha(b):
    return hashlib.sha256(b).hexdigest()


def canon(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode()


def graph_block(g):
    """The verbatim producer numbers of one graph (the producer uses the same chart names and layout)."""
    return {"values": g["values"], "eps1_beyond_science_orders": g["eps1_beyond_science_orders"],
            "vanishing_orders_m8_to_m5": g["vanishing_orders_m8_to_m5"]}


def producer_record(g):
    """The complete producer graph record, re-assembled from the published fields."""
    return {"stable_id": g["key"]["stable_id"], "cell": g["key"]["cell"], "display_name": g["display_name"],
            "integral_chart": g["integral_chart"], "lines": g["lines"], "top_mask": g["top_mask"],
            "needed_5line_masks": g["needed_5line_masks"], "flow_system": g["flow_system"], "words": g["words"],
            "reduction_job": g["reduction_job"], "values": g["values"], "eps1_beyond_science_orders": g["eps1_beyond_science_orders"],
            "vanishing_orders_m8_to_m5": g["vanishing_orders_m8_to_m5"], "checks": g["producer_checks"]}


def sigdigits(s):
    return s.lstrip("-").split("e")[0].replace(".", "").lstrip("0")


def lcp(a, b):
    k, n = 0, min(len(a), len(b))
    while k < n and a[k] == b[k]:
        k += 1
    return k


def popcount(n):
    return bin(n).count("1")


# ---------------------------------------------------------------- constants
def gamma_euler(prec):
    """Brent-McMillan (algorithm B1): gamma = A/B with A_0 = -ln n, error O(exp(-4n))."""
    with localcontext() as c:
        c.prec = prec + 20
        n = int(prec * 2.3026 / 4) + 10
        a = -D(n).ln()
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
            _CONST["v"] = ({"raw|mu=mt": -2 * gE, "exp|mu=mt": D(0), "raw|mu2=1": 2 * L - 2 * gE, "exp|mu2=1": 2 * L}, gE, L, mt)
    return _CONST["v"]


# ---------------------------------------------------------------- checks
class Ctx:
    def __init__(self, files, write_mode=False, control=False, extra=None):
        self.files = files
        self.write_mode = write_mode
        self.control = control
        self.extra = extra or {}          # virtual repository files (negative controls of the overlap guard)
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
    if "MANIFEST.sha256" in files and not ctx.write_mode:
        listed = {}
        for line in files["MANIFEST.sha256"].decode("utf-8").splitlines():
            m = re.match(r"^([0-9a-f]{64})  (\S+)$", line)
            if not m:
                fails.append("bad MANIFEST line %r" % line)
                continue
            listed[m.group(2)] = m.group(1)
        if sorted(listed) != sorted(FILES):
            fails.append("MANIFEST lists %s, expected %s" % (sorted(listed), sorted(FILES)))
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
        if p not in files or man.get("files_sha256", {}).get(p) != sha(files[p]):
            fails.append("manifest.json files_sha256 mismatch for %s" % p)
    compared += 4
    if man.get("inputs_sha256") != INPUT_PINS or len(INPUT_PINS) != 7 or not all(HEX64.match(v) for v in INPUT_PINS.values()):
        fails.append("manifest.json input pins differ from the 7 pinned producer and review inputs")
    if man.get("inputs_content_sha256") != INPUT_CONTENT_PINS:
        fails.append("manifest.json input content pins differ")
    if (man.get("producer_model"), man.get("reviewer_model"), man.get("base_revision")) != (PRODUCER, REVIEWER, "1cdc0f1e8477cc25c2f7c2f21e794e07e6a7748c"):
        fails.append("manifest.json credits or base revision changed")
    if INPUT_PINS.get("producer_masters") == REQUESTED_BANK_SHA256 or sum(a != b for a, b in zip(INPUT_PINS.get("producer_masters", ""), REQUESTED_BANK_SHA256)) != 2:
        fails.append("bank pin is not the reconciled digest (2 hex positions from the mistyped request)")
    return fails, compared, {"manifest_lines": len(FILES), "manifest_json_file_pins": len(PINNED_BY_MANIFEST_JSON),
                             "input_pins": len(INPUT_PINS), "input_content_pins": sum(1 for v in INPUT_CONTENT_PINS.values() if v)}


def c_schema(ctx):
    fails, compared = [], 0
    for name, sch in SCHEMAS.items():
        if ctx.write_mode and name == "verification_summary.json":
            continue
        compared += 1
        if ctx.json(name).get("schema") != sch:
            fails.append("%s schema is %r, expected %r" % (name, ctx.json(name).get("schema"), sch))
    r = ctx.json("results.json")
    need = ["schema", "package", "failed_or_unmet_first", "producer_model", "reviewer_model", "release_steward_model", "verdict", "verdict_note",
            "release_authorization", "review_records", "addendum_failed_or_unmet_first", "review_failed_or_unmet_first", "producer_failed_or_unmet_first",
            "producer_results_failed_or_unmet_first", "dispositions", "master_bank_certification", "master_bank_certification_record", "scope", "family",
            "cells", "family_census", "key", "point", "m_t_GeV_exact", "quantity", "normalisation", "conventions", "chart_names", "producer_chart_labels",
            "orders", "units", "uncertainty", "standing_labels", "standing_notes", "label_rule", "additional_labels_by_graph", "bank_labels", "scope_note",
            "d189_d376_magnitude_coincidence", "public_text_transformations", "findings", "producer_disclosures", "zero_overlap",
            "d189_d376_coincidence_record", "dashboard_move", "producer_summary", "graphs"]
    for k in need:
        compared += 1
        if k not in r:
            fails.append("results.json lacks %s" % k)
    gneed = ["key", "display_name", "channel", "integral_family", "integral_chart", "inventory_family", "lines", "top_mask", "needed_5line_masks",
             "flow_system", "words", "reduction_job", "reduction_source", "disposition", "labels", "additional_labels", "independent_review",
             "exporter_numerator_checks", "reduction", "dashboard_move", "values", "eps1_beyond_science_orders", "vanishing_orders_m8_to_m5", "producer_checks"]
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
    return fails, compared, {"json_files": len(SCHEMAS) - (1 if ctx.write_mode else 0), "charts": CHARTS, "science_orders": "eps^-4..eps^0",
                             "kept_orders": "eps^-8..eps^-5 (|value| and u_abs), eps^-4..eps^0, eps^1 (supplementary, all 20 graphs)"}


def c_identity(ctx):
    fails, compared = [], 0
    r, idn, cat = ctx.json("results.json"), ctx.json("identity.json"), ctx.json("catalogue_entries.json")
    gs = r["graphs"]
    keys = [(g["key"]["stable_id"], g["key"]["cell"]) for g in gs]
    compared += 2
    if len(gs) != N_GRAPHS:
        fails.append("graph count %d != %d" % (len(gs), N_GRAPHS))
    if [g["display_name"] for g in gs] != ORDER:
        fails.append("graph order/names %s differ from the reviewed list" % [g["display_name"] for g in gs])
    by_cell = {}
    for g in gs:
        sid, cell, name = g["key"]["stable_id"], g["key"]["cell"], g["display_name"]
        by_cell[cell] = by_cell.get(cell, 0) + 1
        compared += 7
        if not HEX32.match(sid):
            fails.append("stable_id %r is not 32 hex" % sid)
        if STABLE_IDS.get(name) != [sid, cell]:
            fails.append("graph %s key (%s, %s) is not the reviewed key" % (name, sid, cell))
        if g.get("integral_family") != FAMILY or g.get("integral_chart") != CHART:
            fails.append("graph %s family/chart %r/%r" % (name, g.get("integral_family"), g.get("integral_chart")))
        if TOPS.get(name) != [g.get("lines"), g.get("top_mask"), g.get("needed_5line_masks"), g.get("flow_system")]:
            fails.append("graph %s top lines/mask/5-line masks/flow system changed" % name)
        if not isinstance(g.get("top_mask"), int) or popcount(g["top_mask"]) != g.get("lines"):
            fails.append("graph %s top mask %r does not have %r lines" % (name, g.get("top_mask"), g.get("lines")))
        if not all(isinstance(m, int) and popcount(m) == 5 and (m & g["top_mask"]) == m for m in g.get("needed_5line_masks", [None])):
            fails.append("graph %s 5-line masks %r are not 5-line sub-sectors of the top" % (name, g.get("needed_5line_masks")))
        if g.get("channel") != cell.split("-")[0]:
            fails.append("graph %s channel %r" % (name, g.get("channel")))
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
    compared += 3
    if idn.get("dashboard_counts") != COUNTS:
        fails.append("identity.json dashboard_counts %s != %s" % (idn.get("dashboard_counts"), COUNTS))
    b, a = COUNTS["before"], COUNTS["after"]
    if (b["total_complete"], a["total_complete"], a["total_graphs"]) != (2466, 2486, 4482) or "%.1f%%" % (100.0 * a["total_complete"] / a["total_graphs"]) != "55.5%":
        fails.append("pinned recount is not 2,466 -> 2,486 / 4,482 = 55.5%")
    if b["total_complete"] + len(set(keys)) != a["total_complete"]:
        fails.append("total recount %d + %d != %d" % (b["total_complete"], len(set(keys)), a["total_complete"]))
    for cell, n in by_cell.items():
        compared += 1
        if b[cell][0] + n != a[cell][0]:
            fails.append("cell recount %s" % cell)
    pend = idn.get("pending_moves_of_previous_packages", [])
    compared += 3
    if [[p.get("package"), p.get("graphs"), p.get("overlap_with_this_package")] for p in pend] != PENDING:
        fails.append("pending packages %s" % [p.get("package") for p in pend])
    if sum(p[1] for p in PENDING) + idn.get("dashboard_snapshot_total_complete", 0) != b["total_complete"]:
        fails.append("dashboard snapshot + pending moves != pre-release count")
    if cat.get("dashboard_moves", {}).get("applies_after") != [p[0] for p in PENDING]:
        fails.append("catalogue_entries.json applies_after differs from the pending packages")
    compared += 2
    if idn.get("family_census") != FAMILY_CENSUS or r.get("family_census") != FAMILY_CENSUS:
        fails.append("family census changed")
    fh = FAMILY_CENSUS["famheavy_5line"]
    if (FAMILY_CENSUS["public_before_this_package"] + N_GRAPHS, FAMILY_CENSUS["public_after"], FAMILY_CENSUS["open_after"], fh["public_after"], fh["targets"]) != (101, 101, 63, 20, 20) or \
            sorted(fh["qqbar"]["graphs"] + fh["gg"]["graphs"]) != sorted(ORDER):
        fails.append("family census arithmetic or FamHeavy 5-line closure changed")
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
                             "family_M0d83a1568c_public": "81 -> 101 / 164 (63 open)", "famheavy_5line": "20 / 20 = 100.0%"}


def c_labels(ctx):
    fails, compared = [], 0
    r = ctx.json("results.json")
    readme = ctx.files.get("README.md", b"").decode("utf-8")
    cat = ctx.json("catalogue_entries.json")
    compared += 12
    if len(STANDING_LABELS) != 11 or r.get("standing_labels") != STANDING_LABELS:
        fails.append("results.json standing_labels differ from the 11 pinned labels")
    if r.get("bank_labels") != BANK_LABELS or BANK_LABELS != [STANDING_LABELS[10]]:
        fails.append("results.json bank labels differ")
    if r.get("standing_notes") != STANDING_NOTES:
        fails.append("results.json standing notes differ")
    if r.get("additional_labels_by_graph") != ADDITIONAL_LABELS:
        fails.append("results.json additional_labels_by_graph differ from the addendum")
    if r.get("label_rule") != LABEL_RULE or r.get("release_authorization") != AUTHORIZATION or r.get("scope_note") != SCOPE_NOTE:
        fails.append("results.json rule, authorization or scope note changed")
    if r.get("d189_d376_magnitude_coincidence") != COINCIDENCE_NOTE:
        fails.append("results.json D189/D376 note changed")
    for k, v in FAILED_LISTS.items():
        if r.get(k) != v:
            fails.append("results.json %s differs from the pinned record" % k)
    if r.get("failed_or_unmet_first") != [x for k in TOP_FAILED_KEYS for x in FAILED_LISTS[k]]:
        fails.append("results.json failed_or_unmet_first is not addendum + review + producer items")
    if [[x.get("record"), x.get("verdict"), x.get("authorization")] for x in r.get("review_records", [])] != REVIEW_RECORDS:
        fails.append("results.json review records changed")
    if (r.get("producer_model"), r.get("reviewer_model"), r.get("release_steward_model"), r.get("verdict")) != (PRODUCER, REVIEWER, PRODUCER, VERDICT):
        fails.append("results.json credits or verdict changed")
    if r.get("master_bank_certification_record", {}).get("labels") != BANK_LABELS or r.get("master_bank_certification_record", {}).get("disposition") != "release-with-label":
        fails.append("results.json bank certification changed")
    if sorted(r.get("findings", {})) != sorted(FINDING_KEYS):
        fails.append("results.json findings keys %s" % sorted(r.get("findings", {})))
    for g in r["graphs"]:
        compared += 2
        if g.get("labels") != STANDING_LABELS:
            fails.append("graph %s does not carry all 11 standing labels" % g.get("display_name"))
        if g.get("additional_labels") != ADDITIONAL_LABELS.get(g.get("display_name")):
            fails.append("graph %s additional labels differ from the addendum" % g.get("display_name"))
    # catalogue labels
    lab = cat.get("labels", {})
    compared += 6
    if lab.get("standing_labels") != STANDING_LABELS or lab.get("standing_notes") != STANDING_NOTES or lab.get("bank_labels") != BANK_LABELS:
        fails.append("catalogue_entries.json standing labels, notes or bank labels differ")
    if lab.get("additional_labels_by_graph") != ADDITIONAL_LABELS or lab.get("label_rule") != LABEL_RULE:
        fails.append("catalogue_entries.json per-graph labels or rule differ")
    if any(lab.get(k) != v for k, v in FAILED_LISTS.items()):
        fails.append("catalogue_entries.json failed_or_unmet_first lists differ")
    if lab.get("cross_id_overlap") != CATALOGUE_OVERLAP:
        fails.append("catalogue_entries.json overlap record differs")
    if lab.get("d189_d376_magnitude_coincidence") != COINCIDENCE_NOTE:
        fails.append("catalogue_entries.json D189/D376 note differs")
    if len(cat.get("sources", [])) != 6:
        fails.append("catalogue_entries.json sources")
    docs = [("results.json", json.dumps(r, ensure_ascii=False)), ("README.md", readme), ("catalogue_entries.json", json.dumps(cat, ensure_ascii=False))]
    if not ctx.write_mode:
        s = ctx.json("verification_summary.json")
        docs.append(("verification_summary.json", json.dumps(s, ensure_ascii=False)))
        compared += 6
        if s.get("standing_labels") != STANDING_LABELS or s.get("bank_labels") != BANK_LABELS:
            fails.append("verification_summary.json standing or bank labels differ")
        if s.get("additional_labels_by_graph") != ADDITIONAL_LABELS:
            fails.append("verification_summary.json additional labels differ")
        if s.get("standing_notes") != STANDING_NOTES or s.get("scope_note") != SCOPE_NOTE:
            fails.append("verification_summary.json standing notes or scope note differ")
        if any(s.get(k) != v for k, v in FAILED_LISTS.items()):
            fails.append("verification_summary.json failed_or_unmet_first lists differ")
        if s.get("failed_or_unmet_first") != [x for k in TOP_FAILED_KEYS for x in FAILED_LISTS[k]]:
            fails.append("verification_summary.json failed_or_unmet_first differs")
        if s.get("d189_d376_magnitude_coincidence") != COINCIDENCE_NOTE:
            fails.append("verification_summary.json D189/D376 note differs")
    texts = STANDING_LABELS + STANDING_NOTES + [LABEL_RULE, AUTHORIZATION, SCOPE_NOTE, COINCIDENCE_NOTE] + [x for v in FAILED_LISTS.values() for x in v]
    for name, text in docs:
        for t in texts:
            compared += 1
            if t not in text:
                fails.append("%s lacks pinned text %r" % (name, t[:50]))
        for gname, labs in ADDITIONAL_LABELS.items():
            for t in labs:
                compared += 1
                if t not in text:
                    fails.append("%s lacks additional label of %s" % (name, gname))
        for who in (PRODUCER, REVIEWER, VERDICT):
            compared += 1
            if who not in text:
                fails.append("%s lacks %r" % (name, who))
    # README: section order (failed_or_unmet_first first) and per-graph sections
    compared += 2
    i_failed, i_q = readme.find("## failed_or_unmet_first"), readme.find("## Quantity and charts")
    if not (0 < i_failed < i_q) or readme.find("\n## ") != i_failed - 1:
        fails.append("README.md does not open with the failed_or_unmet_first section")
    if any(x not in readme[i_failed:i_q] for v in FAILED_LISTS.values() for x in v):
        fails.append("README.md failed_or_unmet_first section lacks an item")
    for gname, labs in ADDITIONAL_LABELS.items():
        m = re.search(r"^#### %s\b(.*?)(?=^#### |^## |\Z)" % re.escape(gname), readme, re.S | re.M)
        compared += 1 + len(labs)
        if not m:
            fails.append("README.md lacks the label section of %s" % gname)
            continue
        for t in labs:
            if t not in m.group(1):
                fails.append("README.md section %s lacks additional label %r" % (gname, t[:50]))
    for k in FINDING_KEYS:
        compared += 1
        if ("(%s)" % k[0]) not in readme:
            fails.append("README.md lacks finding (%s)" % k[0])
    return fails, compared, {"standing_labels": len(STANDING_LABELS), "bank_labels": len(BANK_LABELS), "standing_notes": len(STANDING_NOTES),
                             "additional_labels": sum(len(v) for v in ADDITIONAL_LABELS.values()),
                             "failed_or_unmet_first_items": {k: len(v) for k, v in FAILED_LISTS.items()},
                             "producer": PRODUCER, "reviewer": REVIEWER, "verdict": VERDICT, "findings": len(FINDING_KEYS)}


def c_findings(ctx):
    fails, compared = [], 0
    r = ctx.json("results.json")
    f = r.get("findings", {})
    gb = {g["display_name"]: g for g in r["graphs"]}
    a, b, c, d, e, p, g7, h = (f.get(k, {}) for k in FINDING_KEYS)
    compared += 8
    if [a.get(k) for k in ("covers_graphs", "famheavy_5line_targets", "famheavy_5line_public_after", "family_graphs", "family_public_before", "family_public_after", "family_open_after", "reused_first_run_reductions")] != F_PIN["a"] \
            or a.get("qqbar", []) + a.get("gg", []) != ORDER or a.get("new_in_v2_run") != ["D1365", "D1453", "D1460"]:
        fails.append("finding (a) inventory changed")
    if [b.get(k) for k in ("masters", "N", "strict_exceeded", "total_exceeded", "worst_master_ratio_with_serialization")] != F_PIN["b"] or b.get("review_master_comparison") != REVIEW_MASTER \
            or b.get("bank_labels") != BANK_LABELS or "%.3f" % float(REVIEW_MASTER["all"]["total"][0]) != F_PIN["b"][4] or not float(REVIEW_MASTER["all"]["total"][0]) < 1:
        fails.append("finding (b) bank certification or serialization allowance changed")
    if c.get("algebra") != REVIEW_ALGEBRA or REVIEW_ALGEBRA.get("residuals") != 0 or c.get("seven_of_eight_exporter_controls") != SEVEN8 or \
            sorted(c.get("eight_of_eight_exporter_controls", []) + SEVEN8) != sorted(ORDER) or c.get("single_numerator_implementation") is not True or \
            c.get("all_non_vacuous_controls_detected") is not True or c.get("exporter_by_graph") != EXPORTER:
        fails.append("finding (c) algebra or exporter record changed")
    if [d.get(k) for k in ("numerical_zero_components_over_half_ulp", "nonzero_components_over_half_ulp", "numerical_zero_complex_entries")] != F_PIN["d"] or \
            d.get("components_over_half_ulp_by_graph") != ULP_BY_GRAPH or sum(ULP_BY_GRAPH.values()) != 188 or d.get("review_aggregate") != REVIEW_GRAPHS or \
            REVIEW_GRAPHS.get("ulp_gt_half") != 188 or REVIEW_GRAPHS.get("zero_components") != 188:
        fails.append("finding (d) numerical-zero ULP record changed")
    if e.get("review_controls") != REVIEW_CONTROLS or e.get("producer_controls", {}).get("all_fire") is not True or len(e.get("addendum_controls", [])) != 2 or \
            not float(REVIEW_CONTROLS["master65"]) > 1 or not all(x.get("error") == "SHA-256 MISMATCH" for x in e.get("addendum_controls", [])):
        fails.append("finding (e) negative controls changed")
    if p.get("requested_bank_sha256") != REQUESTED_BANK_SHA256 or p.get("observed_bank_sha256") != INPUT_PINS.get("producer_masters") or p.get("hex_differences") != 2 or \
            sum(x != y for x, y in zip(p.get("requested_bank_sha256", ""), p.get("observed_bank_sha256", ""))) != 2 or p.get("addendum_failed_or_unmet_first") != []:
        fails.append("finding (f) pin reconciliation changed")
    if [g7.get(k) for k in ("signed_matches_above_16_digits", "unsigned_matches_above_16_digits", "unexplained_matches_above_16_digits", "graph_id_overlap", "dashboard_key_collisions", "published_value_bearing_records")] != F_PIN["g"] \
            or g7.get("coincidence") != COINCIDENCE:
        fails.append("finding (g) overlap audit changed")
    if h.get("remote_runs") != 0 or h.get("cost_chf") != "0.00":
        fails.append("finding (h) resources changed")
    # per-graph records against the findings
    for n in ORDER:
        g = gb.get(n, {})
        ir = g.get("independent_review", {})
        compared += 4
        if ir.get("numerical_zero_components_over_half_ulp_160d") != ULP_BY_GRAPH[n] or ir.get("reviewer_checks", {}).get("ulp_gt_half") != ULP_BY_GRAPH[n] or ir.get("nonzero_components_over_half_ulp_160d") != 0:
            fails.append("graph %s ULP counts differ from finding (d)" % n)
        if g.get("exporter_numerator_checks") != EXPORTER[n]:
            fails.append("graph %s exporter record differs from finding (c)" % n)
        want = "7/8 detected" if n in SEVEN8 else "8/8 detected"
        if EXPORTER[n].get("builtin_controls") != want:
            fails.append("graph %s exporter controls %r, expected %r" % (n, EXPORTER[n].get("builtin_controls"), want))
        rc = ir.get("reviewer_checks", {})
        for key in ("stored_component", "ref_component", "floor_max"):
            if not (isinstance(rc.get(key), list) and float(rc[key][0]) < 1):
                fails.append("graph %s reviewer ratio %s not below 1" % (n, key))
        if not float(rc.get("transport", "9")) < 1:
            fails.append("graph %s reviewer transport ratio not below 1" % n)
    compared += 1
    seven = [n for n in ORDER if any("7 of 8 exporter controls" in s for s in ADDITIONAL_LABELS[n])]
    if sorted(seven) != sorted(SEVEN8) or len(SEVEN8) != 8:
        fails.append("7/8 exporter labels %s differ from the 8 recorded graphs" % seven)
    for n in ("D1365", "D1453", "D1460"):
        x = EXPORTER[n]
        compared += 1
        if not (x.get("C1_graph_failures") == 0 and x.get("C2_worst_scaled_error", 1) < 1e-13 and x.get("undetected_non_vacuous") == [] and x.get("pivot0_words") == 0
                and x.get("first_carrying_pivot", 0) >= 1 and x.get("exporter_complete") is True):
            fails.append("v2 export of %s does not pass C1/C2 or has a non-vacuous undetected control" % n)
    return fails, compared, {"seven_of_eight": SEVEN8, "numerical_zero_components_over_half_ulp": sum(ULP_BY_GRAPH.values()),
                             "worst_master_ratio_with_serialization": F_PIN["b"][4], "strict_exceedances_without_serialization": F_PIN["b"][2]}


def c_digests(ctx):
    fails, compared = [], 0
    man = ctx.json("manifest.json")
    pub, rec = man.get("graph_values_sha256", {}), man.get("producer_record_sha256", {})
    seen = set()
    for g in ctx.json("results.json")["graphs"]:
        k = g["key"]["stable_id"] + "|" + g["key"]["cell"]
        seen.add(k)
        dv, dr = sha(canon(graph_block(g))), sha(canon(producer_record(g)))
        compared += 4
        if pub.get(k) != dv:
            fails.append("values digest mismatch for %s" % g["display_name"])
        if PRODUCER_DIGESTS.get(k) != dv:
            fails.append("values of %s differ from the producer results file (pinned digest)" % g["display_name"])
        if rec.get(k) != dr:
            fails.append("producer-record digest mismatch for %s" % g["display_name"])
        if PRODUCER_RECORD_DIGESTS.get(k) != dr:
            fails.append("re-assembled producer record of %s differs from the producer results file (pinned digest)" % g["display_name"])
    compared += 1
    if set(pub) != seen or set(PRODUCER_DIGESTS) != seen or set(rec) != seen or set(PRODUCER_RECORD_DIGESTS) != seen:
        fails.append("manifest.json digests name other keys than results.json")
    return fails, compared, {"graph_digests": len(pub), "producer_record_digests": len(rec),
                             "rule": "sha256 of compact sorted ASCII JSON of {values, eps1_beyond_science_orders, vanishing_orders_m8_to_m5} and of the complete producer graph record re-assembled from results.json; both equal to digests pinned from the producer results file"}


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
                    fails.append("%s %s eps^%d numerical_zero=%s but |z|^2 %s u^2" % (g["display_name"], ch, o, e["numerical_zero"], "<=" if z2 <= u * u else ">"))
                if e["numerical_zero"]:
                    zeros += 1
                    compared += 1
                    if not (D(e["u_abs"]) ** 2 >= z2):
                        fails.append("%s %s eps^%d printed u_abs below |z| on a numerical zero" % (g["display_name"], ch, o))
    return fails, compared, {"numerical_zero_entries": zeros, "rule": "numerical_zero <=> re^2 + im^2 <= u_abs_35d^2 (exact Decimal); on zeros u_abs^2 >= re^2 + im^2"}


def c_vanish(ctx):
    fails, compared = [], 0
    worst = D(0)
    for g in ctx.json("results.json")["graphs"]:
        for ch in CHARTS:
            for o in VANISHING:
                e = g["vanishing_orders_m8_to_m5"][ch][str(o)]
                compared += 1
                a, u = D(e["abs"]), D(e["u_abs"])
                if not (u > 0 and a >= 0 and a <= u):
                    fails.append("%s %s eps^%d |value| %s exceeds u_abs %s" % (g["display_name"], ch, o, e["abs"], e["u_abs"]))
                worst = max(worst, a)
    return fails, compared, {"entries": N_GRAPHS * 4 * 4, "max_abs": format(worst, ".3e"),
                             "rule": "0 <= |value| <= u_abs for eps^-8..eps^-5 in all 4 charts (the producer serializes |value| and u_abs at these orders)"}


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
            van = g["vanishing_orders_m8_to_m5"]
            for a in CHARTS:
                for b in CHARTS:
                    if a == b:
                        continue
                    dc = F[b] - F[a]
                    gk = [D(1)]
                    for k in range(1, 12):
                        gk.append(gk[-1] * dc / k)
                    # eps^-8..eps^-5: only |value| and u_abs are printed; the transported bound must cover the target
                    for n in VANISHING:
                        identities += 1
                        compared += 1
                        bound = sum((abs(gk[k]) * (D(van[a][str(n - k)]["abs"]) + D(van[a][str(n - k)]["u_abs"])) for k in range(0, n + 9)), D(0))
                        if D(van[b][str(n)]["abs"]) > bound + D(van[b][str(n)]["u_abs"]):
                            fails.append("%s %s -> %s eps^%d: |target| %s exceeds the transported bound" % (g["display_name"], a, b, n, van[b][str(n)]["abs"]))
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
                                    v = van[a][str(j)]
                                    tol += abs(gk[k]) * (D(v["abs"]) * D("1.0005") + D(v["u_abs"]))
                            dev = abs(t - D(tgt[comp]))
                            compared += 1
                            if dev > tol:
                                fails.append("%s %s -> %s eps^%d %s: |transported - published| = %.3e > %.3e" % (g["display_name"], a, b, n, comp, dev, tol))
                            if tol:
                                worst = max(worst, dev / tol)
    return fails, compared, {"graphs": N_GRAPHS, "ordered_chart_pairs": 12, "complex_identities": identities, "target_orders": "eps^-8..eps^1",
                             "worst_deviation_over_allowance": format(worst, ".3e"),
                             "rule": "series of exp((c_b - c_a) eps) times chart a equals chart b order by order; c(raw|mu=mt) = -2 gamma_E, c(exp|mu=mt) = 0, c(raw|mu2=1) = 2L - 2 gamma_E, c(exp|mu2=1) = 2L, L = ln(1/m_t^2); allowance = u(b) + sum_k |g_k| u(a) + sum over eps^-8..eps^-5 of |g_k| (|value| + u); at eps^-8..eps^-5 the target |value| must lie within the transported bound; 120-digit Decimal"}


def c_coincidence(ctx):
    """D189 Re(eps^-2) vs the published D376 eps^-1 value: opposite sign, different Laurent order, 45 common digits."""
    fails, compared = [], 0
    r = ctx.json("results.json")
    g = {x["display_name"]: x for x in r["graphs"]}.get("D189")
    co = r.get("d189_d376_coincidence_record")
    compared += 8
    if co != COINCIDENCE:
        fails.append("coincidence record changed")
    if g is None:
        return fails + ["D189 missing"], compared, {}
    cand = COINCIDENCE["candidate"]["printed"]
    vals = [g["values"][ch]["-2"]["re"] for ch in CHARTS]
    if vals != [cand] * 4:
        fails.append("D189 Re(eps^-2) is not the recorded value in all 4 charts")
    if not all(g["values"][ch][o]["numerical_zero"] for ch in CHARTS for o in ("-4", "-3")):
        fails.append("D189 eps^-4/eps^-3 are not numerical zeros (eps^-2 must be the leading order)")
    if cand.startswith("-") or not all(p.startswith("-") for p in COINCIDENCE["published"]["printed"]):
        fails.append("signs are not opposite")
    if COINCIDENCE["candidate"]["order"] == COINCIDENCE["published"]["order"] or COINCIDENCE["published"]["order_minus_2"] != "exactly zero":
        fails.append("Laurent orders are not different")
    common = [lcp(sigdigits(cand), sigdigits(p)) for p in COINCIDENCE["published"]["printed"]]
    if common != [45, 45] or COINCIDENCE["common_significant_digits"] != 45:
        fails.append("common digits %s != 45" % common)
    if sum(COINCIDENCE["published"]["files"].values()) != COINCIDENCE["occurrences"] or COINCIDENCE["occurrences"] * 4 != COINCIDENCE["component_pairs"] or COINCIDENCE["signed_matches"] != 0:
        fails.append("occurrence arithmetic changed")
    if "D376" not in ADDITIONAL_LABELS["D189"][0] or COINCIDENCE["published"]["stable_id"] in [v[0] for v in STABLE_IDS.values()]:
        fails.append("D189 label or D376 key inconsistent")
    return fails, compared, {"common_significant_digits": 45, "sign_relation": "opposite", "orders": "D189 eps^-2 vs D376 eps^-1 (D376 eps^-2 = 0)",
                             "occurrences": COINCIDENCE["occurrences"], "component_pairs": COINCIDENCE["component_pairs"]}


def c_mpmath(ctx):
    """Optional: independent mpmath recomputation of gamma_E, L and one chart-transport factor (skipped without mpmath)."""
    try:
        import mpmath
    except Exception:
        return [], 0, {"mpmath": "not importable; optional cross-check skipped (the standard-library checks are authoritative)"}
    fails = []
    F, gE, L, mt = chart_constants()
    mpmath.mp.dps = 110
    with localcontext() as c:
        c.prec = PREC
        if abs(D(mpmath.nstr(mpmath.euler, 105)) - gE) > D("1e-100"):
            fails.append("mpmath gamma_E disagrees with the Brent-McMillan value")
        L2 = -2 * mpmath.log(mpmath.mpf(MT_NUM) / MT_DEN)
        if abs(D(mpmath.nstr(L2, 105)) - L) > D("1e-100"):
            fails.append("mpmath L disagrees with the Decimal value")
        x = mpmath.exp(2 * L2 * mpmath.mpf("0.001"))
        y = sum((2 * L) ** k * D("0.001") ** k / D(mpmath.nstr(mpmath.factorial(k), 30)) for k in range(0, 40))
        if abs(D(mpmath.nstr(x, 100)) - y) > D("1e-95"):
            fails.append("mpmath transport factor disagrees")
    return fails, 3, {"mpmath": "version %s; gamma_E, L = ln(1/m_t^2) and exp(2 L eps) at eps = 1/1000 agree to 1e-95" % mpmath.__version__}


# ---------------------------------------------------------------- overlap guard
_TREE = {}


def our_components(results, include_zeros=True):
    out = []
    for g in results["graphs"]:
        for ch, o, e in entries(g):
            if e["numerical_zero"] and not include_zeros:
                continue
            for comp in ("re", "im"):
                m = sigdigits(e[comp])
                if len(m) >= 15:
                    out.append((g["display_name"], ch, str(o), comp, m, e[comp].startswith("-")))
    return out


def public_path(rel):
    """Public display name of a repository file (file names carrying internal tags are shown by their package directory)."""
    if any(p.search(rel) for p in HYGIENE):
        parts = rel.split("/")
        return "/".join(parts[:2]) + " (%srouting fixture)" % ("gzip " if rel.endswith(".gz") else "")
    return rel


def scan_bytes(rel, b, prefixes):
    """Return (signed matches, unexplained unsigned matches, explained D376 occurrences, max digits below threshold, near count)."""
    run = re.compile(rb"-?[0-9.]{16,}")
    signed, unsigned, explained, maxc, near = [], [], 0, 0, 0
    files = COINCIDENCE["published"]["files"]
    for m in run.finditer(b):
        raw = m.group(0).decode()
        neg = raw.startswith("-")
        t = raw.lstrip("-").replace(".", "").lstrip("0")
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
            same = [x for x in bl if x[5] == neg]
            opp = [x for x in bl if x[5] != neg]
            signed += ["%s:%s:%s:eps^%s:%s:%d digits" % (rel, x[0], x[1], x[2], x[3], best) for x in same]
            if opp:
                if (rel in files and best == 45 and len(opp) == 4 and not same and neg
                        and all(x[0] == "D189" and x[2] == "-2" and x[3] == "re" for x in opp)):
                    explained += 1
                else:
                    unsigned += ["%s:%s:%s:eps^%s:%s:%d digits (opposite sign)" % (rel, x[0], x[1], x[2], x[3], best) for x in opp]
        else:
            maxc = max(maxc, best)
            near += 1
    return signed, unsigned, explained, maxc, near


def tree_files():
    """Files of benchmarks/ and dashboard/ other than this package (in-tree only): ({rel: bytes}, unreadable); None for a standalone copy."""
    bench = Path(os.path.dirname(str(HERE)))
    root = Path(os.path.dirname(str(bench)))
    if bench.name != "benchmarks" or not all((bench / p / "catalogue_entries.json").is_file() for p in PREVIOUS_PACKAGES):
        return None
    out, unreadable = {}, 0
    own = HERE.resolve()
    for top in TREE_DIRS:
        for dirpath, dirnames, filenames in os.walk(str(root / top)):
            dirnames.sort()
            rp = str(Path(dirpath).resolve())
            if rp == str(own) or rp.startswith(str(own) + os.sep):
                dirnames[:] = []
                continue
            for fn in sorted(filenames):
                p = Path(dirpath) / fn
                try:
                    out[os.path.relpath(str(p), str(root)).replace(os.sep, "/")] = p.read_bytes()
                except OSError:
                    unreadable += 1
    return out, unreadable


def overlap_scan(results, files, keys):
    prefixes = {}
    for x in our_components(results):
        prefixes.setdefault(x[4][:15], []).append(x)
    sids = sorted({k[0] for k in keys})
    signed, unsigned, maxc, near, coll, gz_bad, n = [], [], 0, 0, 0, 0, 0
    explained = {}
    mentions = {}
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
        k = sum(b.count(s.encode()) for s in sids)
        if k:
            mentions[public_path(rel)] = k
        s, u, ex, m, nr = scan_bytes(rel, b, prefixes)
        signed += s
        unsigned += u
        if ex:
            explained[rel] = ex
        maxc = max(maxc, m)
        near += nr
    over = [f for f, c in explained.items() if c > COINCIDENCE["published"]["files"].get(f, 0)]
    return {"files_scanned": n, "gzip_unreadable": gz_bad, "signed_matches_above_16_digits": len(signed), "signed": signed[:20],
            "unexplained_unsigned_matches_above_16_digits": len(unsigned), "unsigned": unsigned[:20],
            "explained_D376_occurrences": sum(explained.values()), "explained_by_file": explained, "explained_over_recorded": over,
            "max_common_significant_digits_elsewhere": maxc, "near_coincidences_15_to_16_digits": near, "dashboard_key_collisions": coll,
            "stable_id_mentions": mentions}


def c_overlap(ctx):
    fails, compared = [], 0
    r = ctx.json("results.json")
    keys = {(g["key"]["stable_id"], g["key"]["cell"]) for g in r["graphs"]}
    prev = {tuple(k) for k in PREVIOUS_KEYS}
    compared += 2
    if keys & prev or len(prev) != 67 or len(PREVIOUS_PACKAGES) != 6:
        fails.append("graph-ID overlap: a graph of this package is already published by an M0d83a1568c package")
    if COINCIDENCE["published"]["stable_id"] in {k[0] for k in keys}:
        fails.append("D376 key is a key of this package")
    comps = sorted(our_components(r, include_zeros=False), key=lambda x: x[4])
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
    rec = [z.get(k) for k in OVERLAP_KEYS]
    compared += 4
    if rec != OVERLAP_NUMBERS:
        fails.append("recorded overlap census %s differs from the pinned census" % rec)
    if z.get("files_scanned", 0) < 6000 or z.get("files_scanned") != CATALOGUE_OVERLAP["files_scanned"]:
        fails.append("recorded overlap census covers too few files")
    if z.get("match_threshold_significant_digits") != NEAR_MAX + 1:
        fails.append("recorded match threshold changed")
    if z.get("stable_id_metadata_references") != METADATA_REFS or METADATA_REFS["benchmarks"] != 95 or \
            sum(v["occurrences"] for f, v in METADATA_REFS["by_file"].items() if f.startswith("benchmarks/")) != 95:
        fails.append("recorded metadata references are not the 95 non-value references under benchmarks/")
    measured = {"previously_published_keys_disjoint": not (keys & prev), "previously_published_keys": len(prev),
                "internal_matches_above_16_digits": internal, "recorded_census": dict(zip(OVERLAP_KEYS, rec))}
    if "v" not in _TREE:
        _TREE["v"] = tree_files()
    tf = _TREE["v"]
    in_tree = False
    if ctx.extra:
        tree = overlap_scan(r, dict(ctx.extra), keys)
    elif tf is None:
        measured["tree_scan"] = "not available (standalone copy); pinned keys, coincidence record and recorded census checked"
        return fails, compared, measured
    elif ctx.control:
        measured["tree_scan"] = "in-tree scan run once per process outside negative controls"
        return fails, compared, measured
    else:
        if tf[1]:
            fails.append("in-tree scan: %d unreadable files" % tf[1])
        if "base" not in _TREE:
            _TREE["base"] = overlap_scan(r, tf[0], keys)
        tree = _TREE["base"]
        in_tree = True
    measured["tree_scan"] = {k: v for k, v in tree.items() if k != "stable_id_mentions"}
    compared += 6
    if tree["signed_matches_above_16_digits"]:
        fails.append("overlap guard: %d signed matches above 16 digits, e.g. %s" % (tree["signed_matches_above_16_digits"], tree["signed"][:3]))
    if tree["unexplained_unsigned_matches_above_16_digits"]:
        fails.append("overlap guard: %d unexplained unsigned matches, e.g. %s" % (tree["unexplained_unsigned_matches_above_16_digits"], tree["unsigned"][:3]))
    if tree["explained_over_recorded"] or (in_tree and tree["explained_by_file"] != COINCIDENCE["published"]["files"]):
        fails.append("overlap guard: D376 occurrences %s differ from the 16 recorded ones" % tree["explained_by_file"])
    if tree["dashboard_key_collisions"] or tree["gzip_unreadable"]:
        fails.append("overlap guard: %d key collisions, %d unreadable gzip members" % (tree["dashboard_key_collisions"], tree["gzip_unreadable"]))
    if tree["max_common_significant_digits_elsewhere"] > NEAR_MAX:
        fails.append("overlap guard: a number agrees in %d digits" % tree["max_common_significant_digits_elsewhere"])
    # stable ids may appear without values only in the recorded benchmark files (exact counts) and in dashboard tables
    bad = [f for f, c in tree["stable_id_mentions"].items()
           if not f.startswith("dashboard/") and METADATA_REFS["by_file"].get(f, {}).get("occurrences") != c]
    if bad or (in_tree and any(f.startswith("benchmarks/") and f not in tree["stable_id_mentions"] for f in METADATA_REFS["by_file"])):
        fails.append("overlap guard: stable ids appear in unrecorded or changed benchmark files %s" % bad[:5])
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
        if name in ("manifest_and_pins", "schema", "labels_credits_disclosures", "overlap_guard", "public_text_hygiene",
                    "optional_mpmath_crosscheck", "summary_consistency"):
            continue
        compared += 1
        if s.get("checks", {}).get(name) != res:
            fails.append("verification_summary.json check %s differs from this run" % name)
    compared += 2
    if [(n["mode"], n["detected"]) for n in s.get("negative_controls", [])] != [(m, True) for m in INJECTS]:
        fails.append("verification_summary.json negative controls differ from the %d modes of this verifier" % len(INJECTS))
    if s.get("findings") != ctx.json("results.json").get("findings"):
        fails.append("verification_summary.json findings differ from results.json")
    return fails, compared, {"compared_checks": compared}


CHECKS = [
    ("manifest_and_pins", c_manifest),
    ("schema", c_schema),
    ("identity_and_counts", c_identity),
    ("labels_credits_disclosures", c_labels),
    ("findings_content", c_findings),
    ("values_verbatim_digests", c_digests),
    ("value_format", c_format),
    ("outward_rounded_uncertainty", c_unc),
    ("zero_floor", c_zero),
    ("vanishing_orders_m8_to_m5", c_vanish),
    ("constants", c_const),
    ("chart_transport", c_transport),
    ("d189_d376_coincidence", c_coincidence),
    ("optional_mpmath_crosscheck", c_mpmath),
    ("overlap_guard", c_overlap),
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
        man["graph_values_sha256"] = {g["key"]["stable_id"] + "|" + g["key"]["cell"]: sha(canon(graph_block(g))) for g in r["graphs"]}
        man["producer_record_sha256"] = {g["key"]["stable_id"] + "|" + g["key"]["cell"]: sha(canon(producer_record(g))) for g in r["graphs"]}
    man["files_sha256"] = {p: sha(files[p]) for p in PINNED_BY_MANIFEST_JSON}
    files["manifest.json"] = dump(man)
    if "MANIFEST.sha256" in files:
        files["MANIFEST.sha256"] = "".join("%s  %s\n" % (sha(files[p]), p) for p in sorted(FILES) if p in files).encode()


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


def first_zero(r, name=None):
    for g in r["graphs"]:
        if name and g["display_name"] != name:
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
    t = str(int(digits) - 1).rjust(len(digits), "0")
    return t[0] + "." + t[1:] + "e" + ex


def shift(e, comp, k):
    e[comp] = format(D(e[comp]) + k * D(e["u_abs_35d"]), ".45e")


def value(files, name, ch="exp|mu=mt", o="0", comp="re"):
    r = json.loads(files["results.json"])
    g = graph(r, name)
    return (g["eps1_beyond_science_orders"][ch] if o == "1" else g["values"][ch][o])[comp]


def vfile(path, text):
    return {path: text.encode() if isinstance(text, str) else text}


INJECTS = {}


def inject(mode, desc):
    def deco(fn):
        INJECTS[mode] = (fn, desc)
        return fn
    return deco


# -- pins and manifest
def _nc001(files):
    files["README.md"] = files["README.md"] + b"\n"


inject("manifest_tamper", "README.md changed without re-pinning")(_nc001)


def _nc002(files):
    man = json.loads(files["manifest.json"])
    man["files_sha256"]["results.json"] = "0" * 64
    files["manifest.json"] = dump(man)
    files["MANIFEST.sha256"] = "".join("%s  %s\n" % (sha(files[p]), p) for p in sorted(FILES) if p in files).encode()


inject("manifest_file_pin_tamper", "manifest.json files_sha256 of results.json zeroed, MANIFEST re-pinned")(_nc002)


def _nc003(files):
    edit_json(files, "manifest.json", lambda m: m["inputs_sha256"].__setitem__("producer_results", "0" * 64), values=False)


inject("input_pin_altered", "producer results input pin zeroed in manifest.json, MANIFEST re-pinned")(_nc003)


def _nc004(files):
    edit_json(files, "manifest.json", lambda m: m["inputs_sha256"].pop("review_addendum"), values=False)


inject("addendum_pin_dropped", "pin-reconciliation addendum pin removed from manifest.json")(_nc004)


def _nc005(files):
    edit_json(files, "manifest.json", lambda m: m["inputs_sha256"].__setitem__("producer_masters", REQUESTED_BANK_SHA256), values=False)


inject("bank_pin_mistyped", "bank pin replaced by the mistyped digest of the review request")(_nc005)


def _nc006(files):
    edit_json(files, "manifest.json", lambda m: m["inputs_content_sha256"].__setitem__("producer_results", "1" * 64), values=False)


inject("content_pin_altered", "content pin of the producer results changed")(_nc006)


def _nc007(files):
    edit_json(files, "manifest.json", lambda m: m.__setitem__("base_revision", "b0e0ebdd4ea32fd6b702f61cc02f987c85d6f5c9"), values=False)


inject("base_revision_altered", "manifest.json base revision changed")(_nc007)


# -- values and digests
def _nc008(files):
    edit_results(files, lambda r: graph(r, "D189")["values"]["raw|mu=mt"]["0"].__setitem__("re", bump_last_digit(graph(r, "D189")["values"]["raw|mu=mt"]["0"]["re"])), values=False)


inject("value_tamper", "last digit of one D189 Re changed, MANIFEST re-pinned, value digests not")(_nc008)


def _nc009(files):
    edit_results(files, lambda r: graph(r, "D388")["values"]["exp|mu=mt"]["-1"].__setitem__("re", bump_last_digit(graph(r, "D388")["values"]["exp|mu=mt"]["-1"]["re"])))


inject("value_tamper_resigned", "last digit of one D388 Re changed and every digest re-pinned (producer digests pinned in the verifier)")(_nc009)


def _nc010(files):
    edit_results(files, lambda r: graph(r, "D1460")["values"]["raw|mu2=1"]["0"].__setitem__("im", bump_last_digit(graph(r, "D1460")["values"]["raw|mu2=1"]["0"]["im"])))


inject("value_tamper_resigned_gg", "last digit of one D1460 Im changed, digests re-pinned")(_nc010)


def _nc011(files):
    edit_results(files, lambda r: graph(r, "D0726")["eps1_beyond_science_orders"]["exp|mu2=1"].__setitem__("re", bump_last_digit(graph(r, "D0726")["eps1_beyond_science_orders"]["exp|mu2=1"]["re"])))


inject("eps1_value_tamper", "last digit of D0726 eps^1 Re changed, digests re-pinned")(_nc011)


def _nc012(files):
    def f(r):
        v = graph(r, "D3283")["vanishing_orders_m8_to_m5"]["exp|mu=mt"]["-6"]
        v["abs"] = format(D(v["u_abs"]) / 3, ".3e")
    edit_results(files, f)


inject("vanishing_value_tamper", "D3283 eps^-6 |value| changed (still within u_abs), digests re-pinned")(_nc012)


def _nc013(files):
    edit_results(files, lambda r: graph(r, "D3641")["producer_checks"].__setitem__("transport_worst_ratio", "1.000e-2"))


inject("producer_checks_altered", "D3641 producer check transport_worst_ratio changed (producer-record digest)")(_nc013)


def _nc014(files):
    edit_results(files, lambda r: graph(r, "D1243").__setitem__("reduction_job", "D1244"))


inject("reduction_job_altered", "D1243 reduction_job renamed (producer-record digest)")(_nc014)


def _nc015(files):
    edit_results(files, lambda r: graph(r, "D1825").__setitem__("words", graph(r, "D1825")["words"] + 1))


inject("words_altered", "D1825 word count changed")(_nc015)


def _nc016(files):
    edit_json(files, "manifest.json", lambda m: m["graph_values_sha256"].pop(sorted(m["graph_values_sha256"])[0]), values=False)


inject("value_digest_dropped", "one graph value digest removed from manifest.json")(_nc016)


def _nc017(files):
    edit_results(files, lambda r: graph(r, "D189")["values"]["raw|mu=mt"]["0"].__setitem__("u_abs", minus_one_ulp(graph(r, "D189")["values"]["raw|mu=mt"]["0"]["u_abs"])))


inject("u_abs_minus_1ulp", "printed u_abs of D189 raw|mu=mt eps^0 lowered by one unit in the last place")(_nc017)


def _nc018(files):
    def f(r):
        e = graph(r, "D3420")["values"]["exp|mu=mt"]["-1"]
        e["u_abs_35d"] = format(D(e["u_abs"]) * 2, ".34e")
    edit_results(files, f)


inject("u_abs_35d_raised", "u_abs_35d of D3420 exp|mu=mt eps^-1 raised above its printed u_abs")(_nc018)


def _nc019(files):
    def f(r):
        e = graph(r, "D332")["values"]["exp|mu=mt"]["0"]
        e["parts"]["half_ulp"] = format(D(e["u_abs_35d"]) * 2, ".3e")
    edit_results(files, f)


inject("allowance_parts_inflated", "one allowance part of D332 inflated beyond u_abs_35d")(_nc019)


def _nc020(files):
    def f(r):
        e = graph(r, "D584")["values"]["raw|mu2=1"]["-1"]
        e["u_rel"] = format(D(e["u_rel"]) * D("1.1"), ".3e")
    edit_results(files, f)


inject("u_rel_altered", "u_rel of D584 raw|mu2=1 eps^-1 changed by 10%")(_nc020)


def _nc021(files):
    edit_results(files, lambda r: first_zero(r).__setitem__("u_rel", "1.000e-45"))


inject("u_rel_on_zero", "u_rel set on a numerical zero")(_nc021)


def _nc022(files):
    def f(r):
        e = graph(r, "D1756")["values"]["exp|mu=mt"]["0"]
        e["re"] = format(D(e["re"]), ".29e")
    edit_results(files, f)


inject("format_short", "D1756 Re printed with 30 digits")(_nc022)


def _nc023(files):
    edit_results(files, lambda r: graph(r, "D3675")["values"]["raw|mu=mt"]["-2"].pop("parts"))


inject("parts_missing", "parts removed from one D3675 entry")(_nc023)


def _nc024(files):
    def f(r):
        e = first_zero(r)
        e["re"] = format(D(e["u_abs_35d"]) * 2, ".45e")
    edit_results(files, f)


inject("zero_floor_breach", "numerical zero moved to twice its allowance")(_nc024)


def _nc025(files):
    def f(r):
        e = first_zero(r, "D3675")
        e["im"] = format(D(e["u_abs_35d"]) * D("1.5"), ".45e")
    edit_results(files, f)


inject("zero_floor_breach_gg", "D3675 numerical zero moved to 1.5 times its allowance")(_nc025)


def _nc026(files):
    edit_results(files, lambda r: first_zero(r).__setitem__("numerical_zero", False))


inject("zero_flag_flip", "numerical_zero flag cleared on a numerical zero")(_nc026)


def _nc027(files):
    def f(r):
        e = graph(r, "D329")["values"]["exp|mu=mt"]["0"]
        e["numerical_zero"] = True
        e["u_rel"] = None
    edit_results(files, f)


inject("zero_flag_set", "numerical_zero flag set on the nonzero D329 exp|mu=mt eps^0 entry")(_nc027)


def _nc028(files):
    def f(r):
        v = graph(r, "D388")["vanishing_orders_m8_to_m5"]["raw|mu=mt"]["-5"]
        v["abs"] = format(D(v["u_abs"]) * 3, ".3e")
    edit_results(files, f)


inject("eps_m5_breach", "D388 eps^-5 |value| set to three times its allowance")(_nc028)


def _nc029(files):
    edit_results(files, lambda r: graph(r, "D1240")["vanishing_orders_m8_to_m5"]["exp|mu2=1"]["-8"].__setitem__("abs", "-1.000e-90"))


inject("eps_m8_negative", "D1240 eps^-8 |value| made negative")(_nc029)


def _nc030(files):
    edit_results(files, lambda r: shift(graph(r, "D189")["values"]["exp|mu2=1"]["0"], "im", 50))


inject("chart_transport_break", "D189 exp|mu2=1 eps^0 Im shifted by 50 u_abs, all digests re-pinned")(_nc030)


def _nc031(files):
    edit_results(files, lambda r: shift(graph(r, "D2972")["values"]["raw|mu=mt"]["-1"], "re", 50))


inject("gg_transport_break", "D2972 raw|mu=mt eps^-1 Re shifted by 50 u_abs")(_nc031)


def _nc032(files):
    edit_results(files, lambda r: shift(graph(r, "D3416")["eps1_beyond_science_orders"]["raw|mu2=1"], "re", 50))


inject("eps1_transport_break", "D3416 raw|mu2=1 eps^1 Re shifted by 50 u_abs")(_nc032)


def _nc033(files):
    edit_results(files, lambda r: shift(graph(r, "D1365")["values"]["exp|mu=mt"]["-2"], "re", 50))


inject("leading_pole_transport_break", "D1365 exp|mu=mt eps^-2 Re shifted by 50 u_abs")(_nc033)


def _nc034(files):
    def f(r):
        v = graph(r, "D0726")["vanishing_orders_m8_to_m5"]["raw|mu2=1"]["-6"]
        v["abs"] = format(D(v["u_abs"]) * 1000, ".3e")
    edit_results(files, f)


inject("vanishing_transport_break", "D0726 raw|mu2=1 eps^-6 |value| raised far beyond the transported bound and its own u_abs")(_nc034)


def _nc035(files):
    edit_results(files, lambda r: graph(r, "D3672")["values"]["exp|mu=mt"].pop("-4"))


inject("science_order_missing", "eps^-4 removed from one chart of D3672")(_nc035)


def _nc036(files):
    edit_results(files, lambda r: graph(r, "D1460").__setitem__("eps1_beyond_science_orders", None))


inject("eps1_dropped", "D1460 supplementary eps^1 set to null")(_nc036)


def _nc037(files):
    edit_results(files, lambda r: graph(r, "D189")["values"].__setitem__("exp|mu=1", graph(r, "D189")["values"].pop("exp|mu2=1")))


inject("chart_renamed", "D189 chart exp|mu2=1 renamed to the producer-internal style")(_nc037)


def _nc038(files):
    edit_results(files, lambda r: r.__setitem__("m_t_GeV_exact", "1733/10"))


inject("mt_altered", "results.json m_t_GeV_exact changed")(_nc038)


# -- identity and counts
def _nc039(files):
    edit_results(files, lambda r: r["graphs"].pop())


inject("missing_graph", "last graph removed")(_nc039)


def _nc040(files):
    edit_results(files, lambda r: r["graphs"].__setitem__(-1, json.loads(json.dumps(r["graphs"][0]))))


inject("duplicate_graph", "last graph replaced by a copy of the first")(_nc040)


def _nc041(files):
    edit_results(files, lambda r: graph(r, "D189")["key"].__setitem__("cell", "gg-two_loop_born-0"))


inject("cell_count_swap", "the first qqbar graph relabelled as gg")(_nc041)


def _nc042(files):
    edit_results(files, lambda r: graph(r, "D3641")["key"].__setitem__("stable_id", "0" * 32))


inject("stable_id_altered", "D3641 stable id changed")(_nc042)


def _nc043(files):
    edit_results(files, lambda r: graph(r, "D388").__setitem__("lines", 6))


inject("top_lines_altered", "D388 top given 6 lines")(_nc043)


def _nc044(files):
    edit_results(files, lambda r: graph(r, "D329").__setitem__("needed_5line_masks", [181, 165]))


inject("five_line_mask_altered", "D329 5-line mask replaced by a 4-line mask")(_nc044)


def _nc045(files):
    edit_results(files, lambda r: graph(r, "D584").__setitem__("integral_chart", "FamId"))


inject("chart_altered", "D584 integral chart renamed to FamId")(_nc045)


def _nc046(files):
    edit_results(files, lambda r: graph(r, "D1825").__setitem__("disposition", "withhold"))


inject("disposition_withhold", "D1825 disposition changed to withhold")(_nc046)


def _nc047(files):
    edit_results(files, lambda r: r.__setitem__("dispositions", {"release-with-label": 19, "release": 1, "withhold": 0}))


inject("dispositions_altered", "results.json dispositions claim one plain release")(_nc047)


def _nc048(files):
    edit_json(files, "identity.json", lambda d: d["dashboard_counts"]["after"].__setitem__("total_complete", 2487))


inject("recount_altered", "identity.json post-release total changed to 2,487")(_nc048)


def _nc049(files):
    edit_json(files, "identity.json", lambda d: d["pending_moves_of_previous_packages"].pop())


inject("pending_package_dropped", "batch B1 pending move removed from identity.json")(_nc049)


def _nc050(files):
    edit_json(files, "identity.json", lambda d: d["family_census"].__setitem__("open_after", 62))


inject("family_census_altered", "identity.json family open count changed to 62")(_nc050)


def _nc051(files):
    def f(d):
        [x for x in d["graphs"] if x["display_name"] == "D1756"][0]["status_at_base_revision"] = "complete"
    edit_json(files, "identity.json", f)


inject("status_not_open", "identity.json lists D1756 as complete at the base revision")(_nc051)


def _nc052(files):
    def f(d):
        [x for x in d["dashboard_moves"]["graphs"] if x["display_name"] == "D3283"][0]["to"] = "partial"
    edit_json(files, "catalogue_entries.json", f)


inject("dashboard_move_altered", "catalogue move of D3283 targets partial")(_nc052)


def _nc053(files):
    edit_json(files, "catalogue_entries.json", lambda d: d["dashboard_moves"]["graphs"].pop())


inject("catalogue_move_missing", "one catalogue dashboard move removed")(_nc053)


# -- labels, credits and disclosures
def _nc054(files):
    edit_results(files, lambda r: r["standing_labels"].pop())


inject("missing_standing_label", "eleventh standing label removed from results.json")(_nc054)


def _nc055(files):
    edit_results(files, lambda r: r["standing_labels"].__setitem__(8, "Two independent numerator exporters."))


inject("standing_label_altered", "single-exporter standing label weakened in results.json")(_nc055)


def _nc056(files):
    edit_results(files, lambda r: graph(r, "D1365")["labels"].pop(0))


inject("graph_label_dropped", "D1365 drops its first standing label")(_nc056)


def _nc057(files):
    def f(r):
        graph(r, "D3420")["additional_labels"].pop()
        r["additional_labels_by_graph"]["D3420"].pop()
    edit_results(files, f)


inject("additional_label_dropped", "D3420 drops its 7/8 exporter label")(_nc057)


def _nc058(files):
    def f(r):
        for lst in (graph(r, "D189")["additional_labels"], r["additional_labels_by_graph"]["D189"]):
            lst[0] = "same sign at the same pole order as D376"
    edit_results(files, f)


inject("d189_label_altered", "D189 label changed to claim the same sign")(_nc058)


def _nc059(files):
    edit_results(files, lambda r: r.__setitem__("bank_labels", []))


inject("bank_label_dropped", "bank serialization label removed")(_nc059)


def _nc060(files):
    edit_results(files, lambda r: r["standing_notes"].pop(3))


inject("standing_note_dropped", "ULP standing note removed from results.json")(_nc060)


def _nc061(files):
    edit_readme(files, STANDING_LABELS[8], "Independent numerator exporter.")


inject("readme_label_missing", "single-exporter standing label removed from README.md")(_nc061)


def _nc062(files):
    t = files["README.md"].decode("utf-8").replace(BANK_LABELS[0], "No serialization allowance needed.")
    files["README.md"] = t.encode("utf-8")
    resign(files)


inject("readme_bank_label_missing", "serialization label text altered in README.md")(_nc062)


def _nc063(files):
    t = files["README.md"].decode("utf-8").replace(COINCIDENCE_NOTE, "No coincidences.")
    files["README.md"] = t.encode("utf-8")
    resign(files)


inject("readme_note_missing", "D189/D376 note removed from README.md")(_nc063)


def _nc064(files):
    edit_readme(files, ADDITIONAL_LABELS["D1460"][0], "All controls detected.", after="#### D1460")


inject("readme_additional_label_missing", "7/8 exporter label removed from the README section of D1460")(_nc064)


def _nc065(files):
    edit_readme(files, SCOPE_NOTE, "Some FamHeavy graphs are released.")


inject("readme_scope_missing", "scope note removed from README.md")(_nc065)


def _nc066(files):
    edit_readme(files, FAILED_LISTS["review_failed_or_unmet_first"][0], "-")


inject("readme_review_failed_missing", "first review failed_or_unmet_first item removed from README.md")(_nc066)


def _nc067(files):
    edit_readme(files, FAILED_LISTS["producer_failed_or_unmet_first"][3], "-")


inject("readme_producer_failed_missing", "producer UNMET item removed from README.md")(_nc067)


def _nc068(files):
    t = files["README.md"].decode("utf-8")
    i, j = t.index("## failed_or_unmet_first"), t.index("## Quantity and charts")
    k = t.index("## Standing labels")
    t = t[:i] + t[j:k] + t[i:j] + t[k:]
    files["README.md"] = t.encode("utf-8")
    resign(files)


inject("readme_failed_section_moved", "failed_or_unmet_first section moved after the charts section")(_nc068)


def _nc069(files):
    edit_json(files, "catalogue_entries.json", lambda d: d["labels"]["standing_labels"].pop())


inject("catalogue_labels_altered", "catalogue standing labels truncated")(_nc069)


def _nc070(files):
    edit_json(files, "catalogue_entries.json", lambda d: d["labels"]["producer_failed_or_unmet_first"].pop())


inject("catalogue_failed_altered", "catalogue producer failed_or_unmet_first truncated")(_nc070)


def _nc071(files):
    edit_json(files, "catalogue_entries.json", lambda d: d["labels"]["cross_id_overlap"].__setitem__("signed_matches_above_16_digits", 1))


inject("catalogue_overlap_altered", "catalogue overlap record claims one signed match")(_nc071)


def _nc072(files):
    edit_results(files, lambda r: r["review_failed_or_unmet_first"].pop())


inject("review_failed_dropped", "review failed_or_unmet_first item removed from results.json")(_nc072)


def _nc073(files):
    edit_results(files, lambda r: r["producer_failed_or_unmet_first"].pop())


inject("producer_failed_dropped", "producer failed_or_unmet_first item removed from results.json")(_nc073)


def _nc074(files):
    edit_results(files, lambda r: r.__setitem__("producer_results_failed_or_unmet_first", []))


inject("producer_results_failed_dropped", "producer results failed_or_unmet_first emptied")(_nc074)


def _nc075(files):
    edit_results(files, lambda r: r["addendum_failed_or_unmet_first"].append("withhold"))


inject("addendum_failed_added", "addendum failed_or_unmet_first given an item")(_nc075)


def _nc076(files):
    edit_results(files, lambda r: r["failed_or_unmet_first"].reverse())


inject("top_failed_reordered", "top-level failed_or_unmet_first reversed")(_nc076)


def _nc077(files):
    t = files["README.md"].decode("utf-8").replace(REVIEWER, "an independent reviewer")
    files["README.md"] = t.encode("utf-8")
    resign(files)


inject("reviewer_credit_missing", "independent reviewer credit removed from README.md")(_nc077)


def _nc078(files):
    edit_results(files, lambda r: r.__setitem__("reviewer_model", "GPT 6.3"))


inject("reviewer_credit_changed", "reviewer model changed in results.json")(_nc078)


def _nc079(files):
    edit_results(files, lambda r: r.__setitem__("producer_model", "unknown"))


inject("producer_credit_changed", "producer credit changed in results.json")(_nc079)


def _nc080(files):
    edit_results(files, lambda r: r.__setitem__("verdict", "PASS"))


inject("verdict_changed", "verdict changed to PASS in results.json")(_nc080)


def _nc081(files):
    edit_results(files, lambda r: r.__setitem__("release_authorization", "AUTHORIZED"))


inject("authorization_altered", "release authorization text changed")(_nc081)


def _nc082(files):
    edit_results(files, lambda r: r.__setitem__("schema", r["schema"].replace("/v1", "/v0")))


inject("bad_schema", "results.json schema version changed")(_nc082)


# -- findings
def _nc083(files):
    edit_results(files, lambda r: r["findings"].pop(FINDING_KEYS[5]))


inject("finding_dropped", "finding (f) pin reconciliation removed")(_nc083)


def _nc084(files):
    edit_results(files, lambda r: r["findings"][FINDING_KEYS[1]].__setitem__("worst_master_ratio_with_serialization", "1.411"))


inject("serialization_ratio_altered", "worst master ratio with serialization changed to 1.411")(_nc084)


def _nc085(files):
    edit_results(files, lambda r: r["findings"][FINDING_KEYS[1]].__setitem__("strict_exceeded", 0))


inject("strict_exceedances_altered", "strict exceedance count changed from 270 to 0")(_nc085)


def _nc086(files):
    edit_results(files, lambda r: graph(r, "D1825")["independent_review"].__setitem__("numerical_zero_components_over_half_ulp_160d", 19))


inject("ulp_count_altered", "numerical-zero ULP count of D1825 changed from 20 to 19")(_nc086)


def _nc087(files):
    edit_results(files, lambda r: r["findings"][FINDING_KEYS[3]].__setitem__("nonzero_components_over_half_ulp", 1))


inject("nonzero_ulp_miss", "finding (d) claims one nonzero ULP miss")(_nc087)


def _nc088(files):
    edit_results(files, lambda r: r["findings"][FINDING_KEYS[2]]["seven_of_eight_exporter_controls"].append("D1240"))


inject("seven8_list_altered", "D1240 added to the 7/8 exporter list")(_nc088)


def _nc089(files):
    def f(r):
        graph(r, "D1453")["exporter_numerator_checks"]["C2_worst_scaled_error"] = 2e-13
        r["findings"][FINDING_KEYS[2]]["exporter_by_graph"]["D1453"]["C2_worst_scaled_error"] = 2e-13
    edit_results(files, f)


inject("exporter_record_altered", "D1453 exporter C2 changed to 2e-13")(_nc089)


def _nc090(files):
    def f(r):
        graph(r, "D2972")["exporter_numerator_checks"]["builtin_controls"] = "8/8 detected"
        r["findings"][FINDING_KEYS[2]]["exporter_by_graph"]["D2972"]["builtin_controls"] = "8/8 detected"
    edit_results(files, f)


inject("exporter_controls_altered", "D2972 exporter controls claimed 8/8")(_nc090)


def _nc091(files):
    edit_results(files, lambda r: r["findings"][FINDING_KEYS[2]]["algebra"].__setitem__("residuals", 1))


inject("algebra_residual", "finding (c) algebra given one residual")(_nc091)


def _nc092(files):
    edit_results(files, lambda r: graph(r, "D388")["independent_review"]["reviewer_checks"]["stored_component"].__setitem__(0, "1.2"))


inject("reviewer_ratio_breach", "D388 reviewer stored-component ratio raised to 1.2")(_nc092)


def _nc093(files):
    edit_results(files, lambda r: r["findings"][FINDING_KEYS[5]].__setitem__("hex_differences", 0))


inject("pin_reconciliation_altered", "finding (f) hex differences changed to 0")(_nc093)


def _nc094(files):
    edit_results(files, lambda r: r["findings"][FINDING_KEYS[4]]["addendum_controls"].pop())


inject("negative_controls_altered", "finding (e) addendum controls truncated")(_nc094)


def _nc095(files):
    edit_results(files, lambda r: r["findings"][FINDING_KEYS[0]].__setitem__("famheavy_5line_public_after", 19))


inject("inventory_altered", "finding (a) closure changed to 19 of 20")(_nc095)


def _nc096(files):
    edit_results(files, lambda r: r["findings"][FINDING_KEYS[7]].__setitem__("remote_runs", 1))


inject("resources_altered", "finding (h) claims one remote run")(_nc096)


# -- D189/D376 coincidence
def _nc097(files):
    def f(r):
        r["d189_d376_coincidence_record"]["published"]["printed"] = [p.lstrip("-") for p in r["d189_d376_coincidence_record"]["published"]["printed"]]
    edit_results(files, f)


inject("coincidence_sign_same", "coincidence record: published value printed with the same sign")(_nc097)


def _nc098(files):
    edit_results(files, lambda r: r["d189_d376_coincidence_record"]["published"].__setitem__("order", -2))


inject("coincidence_order_same", "coincidence record: published order set to eps^-2")(_nc098)


def _nc099(files):
    edit_results(files, lambda r: graph(r, "D189")["values"]["raw|mu2=1"]["-2"].__setitem__("re", bump_last_digit(graph(r, "D189")["values"]["raw|mu2=1"]["-2"]["re"])))


inject("d189_leading_pole_altered", "D189 Re(eps^-2) differs between charts")(_nc099)


# -- overlap guard (virtual repository files)
def _nc100(files):
    edit_results(files, lambda r: graph(r, "D189")["key"].__setitem__("stable_id", PREVIOUS_KEYS[0][0]) or graph(r, "D189")["key"].__setitem__("cell", PREVIOUS_KEYS[0][1]))


inject("graph_id_overlap", "D189 key made one of the previously published M0d83a1568c keys")(_nc100)


def _nc101(files):
    edit_results(files, lambda r: graph(r, "D388")["values"]["raw|mu=mt"]["0"].__setitem__("re", graph(r, "D189")["values"]["raw|mu=mt"]["0"]["re"]))


inject("internal_duplicate_value", "D388 raw|mu=mt eps^0 Re replaced by the D189 value")(_nc101)


def _nc102(files):
    edit_results(files, lambda r: r["zero_overlap"].__setitem__("signed_matches_above_16_digits", 1))


inject("overlap_census_altered", "recorded overlap census claims one signed match")(_nc102)


def _nc103(files):
    edit_results(files, lambda r: r["zero_overlap"].__setitem__("files_scanned", 3973))


inject("files_scanned_altered", "recorded overlap census covers 3,973 files")(_nc103)


def _nc104(files):
    edit_results(files, lambda r: r["zero_overlap"]["stable_id_metadata_references"].__setitem__("benchmarks", 94))


inject("metadata_refs_altered", "recorded metadata references changed to 94")(_nc104)


def _nc105(files):
    return vfile("benchmarks/zz-injected-other-package/results.json", json.dumps({"graphs": [{"display_name": "D9999", "values": {"exp|mu=mt": {"-1": {"re": value(files, "D332", "exp|mu=mt", "-1", "re")}}}}]}))


inject("cross_id_copy", "signed copy of a D332 value in a virtual benchmark file")(_nc105)


def _nc106(files):
    return vfile("benchmarks/zz-injected-other-package/fixtures/values.json.gz", gzip.compress(("[\"%s\"]" % value(files, "D1460", "raw|mu2=1", "-1", "im")).encode()))


inject("cross_id_copy_gzip", "signed copy of a D1460 value in a virtual gzip member")(_nc106)


def _nc107(files):
    return vfile("dashboard/zz-injected.json", "{\"x\": \"%s\"}" % value(files, "D0726", "raw|mu=mt", "0", "im"))


inject("cross_id_copy_dashboard", "signed copy of a D0726 value in a virtual dashboard file")(_nc107)


def _nc108(files):
    v = value(files, "D3416", "exp|mu=mt", "0", "re")
    return vfile("benchmarks/zz-injected-sign/results.json", "[\"%s\"]" % (v[1:] if v.startswith("-") else "-" + v))


inject("cross_id_copy_negated", "opposite-sign copy of a D3416 value outside the coincidence record")(_nc108)


def _nc109(files):
    v = value(files, "D1243", "raw|mu=mt", "-1", "re")
    sign = "-" if v.startswith("-") else ""
    mant, ex = v.lstrip("-").split("e")
    dg = mant.replace(".", "")[:17]
    return vfile("benchmarks/zz-injected-short/results.json", "[\"%s%s.%s000000e%s\"]" % (sign, dg[0], dg[1:], ex))


inject("cross_id_copy_17_digit_print", "17-significant-digit zero-padded print of a D1243 component")(_nc109)


def _nc110(files):
    return vfile("benchmarks/zz-injected-eps1/data.txt", value(files, "D1756", "exp|mu=mt", "1", "re"))


inject("cross_id_copy_eps1", "signed copy of a D1756 eps^1 value")(_nc110)


def _nc111(files):
    v = value(files, "D3675", "exp|mu=mt", "-1", "im")
    sign = "-" if v.startswith("-") else ""
    dg = v.lstrip("-").split("e")[0].replace(".", "")
    alt = dg[:17] + ("1" if dg[17] != "1" else "2") + dg[18:]
    return vfile("benchmarks/zz-injected-near/results.json", "[\"%s%s.%se%s\"]" % (sign, alt[0], alt[1:], v.split("e")[1]))


inject("cross_id_near_match_17_digits", "a number agreeing with a D3675 component in exactly 17 digits")(_nc111)


def _nc112(files):
    f = sorted(COINCIDENCE["published"]["files"])[0]
    return vfile(f, "[\"%s\"]" % COINCIDENCE["candidate"]["printed"])


inject("d189_signed_copy", "same-sign copy of D189 Re(eps^-2) in a D376 file (a real signed match)")(_nc112)


def _nc113(files):
    return vfile("benchmarks/zz-injected-unlisted/results.json", "[\"%s\"]" % COINCIDENCE["published"]["printed"][0])


inject("d376_value_elsewhere", "the D376 value printed in an unrecorded file")(_nc113)


def _nc114(files):
    f = "benchmarks/m292c53ee32-b46-batchA-bank/records/producer-record.json.gz"
    return vfile(f, gzip.compress(("[%s]" % ", ".join(["\"%s\"" % COINCIDENCE["published"]["printed"][0]] * 5)).encode()))


inject("d376_extra_occurrence", "a 17th copy of the D376 value in a recorded file")(_nc114)


def _nc115(files):
    v = value(files, "D189", "exp|mu=mt", "-1", "re")
    f = sorted(COINCIDENCE["published"]["files"])[0]
    return vfile(f, "[\"%s\"]" % (v[1:] if v.startswith("-") else "-" + v))


inject("d376_other_component", "the D376 file prints another D189 component (opposite sign)")(_nc115)


def _nc116(files):
    k = STABLE_IDS["D189"]
    return vfile("benchmarks/zz-injected-moves/catalogue_entries.json", json.dumps({"dashboard_moves": {"graphs": [{"stable_id": k[0], "cell": k[1]}]}}))


inject("key_collision", "a virtual catalogue moves the D189 key")(_nc116)


def _nc117(files):
    return vfile("benchmarks/zz-injected-ids/identity.json", json.dumps({"graphs": [{"stable_id": STABLE_IDS["D3641"][0]}]}))


inject("stable_id_value_file", "a new benchmark file names the D3641 stable id")(_nc117)


def _nc118(files):
    return vfile("benchmarks/zz-injected-bad/fixture.json.gz", b"not gzip")


inject("gzip_unreadable", "an unreadable gzip member in the tree")(_nc118)


# -- hygiene
def _nc119(files):
    files["README.md"] = files["README.md"] + ("\nCo-" "Authored-By: someone\n").encode()
    resign(files)


inject("coauthor_trailer_leak", "co-author trailer inserted into README.md")(_nc119)


def _nc120(files):
    files["README.md"] = files["README.md"] + ("\nReviewed under task astra" "-v12.\n").encode()
    resign(files)


inject("internal_run_tag_leak", "internal reviewer task tag inserted into README.md")(_nc120)


def _nc121(files):
    edit_results(files, lambda r: r.__setitem__("point", r["point"] + " (as in V" "1)"))


inject("internal_alias_leak", "internal first-run alias inserted into results.json")(_nc121)


def _nc122(files):
    edit_results(files, lambda r: r.__setitem__("point", r["point"] + " (see /" "home/x/run)"))


inject("local_path_leak", "local filesystem path inserted into results.json")(_nc122)


def _nc123(files):
    edit_json(files, "identity.json", lambda d: d.__setitem__("key", d["key"] + " (H" "V)"))


inject("scheme_abbreviation_leak", "bare upper-case scheme abbreviation inserted into identity.json")(_nc123)


def _nc124(files):
    edit_json(files, "catalogue_entries.json", lambda d: d.__setitem__("note", d["note"] + " https:" "//example.org"))


inject("url_leak", "URL inserted into catalogue_entries.json")(_nc124)


# ---------------------------------------------------------------- driver
def run_control(mode, base, write_mode=False):
    files = dict(base)
    extra = INJECTS[mode][0](files)
    _, failed = run_checks(files, write_mode=write_mode, control=True, extra=extra if isinstance(extra, dict) else None)
    return failed


def controls(base, write_mode=False):
    out = []
    for mode in INJECTS:
        failed = run_control(mode, base, write_mode)
        out.append({"mode": mode, "mutation": INJECTS[mode][1], "detected": bool(failed), "caught_by": [n for n, _ in failed]})
    return out


def summary(results, ncs):
    r = json.loads(load_files()["results.json"])
    return {
        "schema": SCHEMAS["verification_summary.json"],
        "package": PACKAGE,
        "failed_or_unmet_first": [x for k in TOP_FAILED_KEYS for x in FAILED_LISTS[k]],
        **FAILED_LISTS,
        "verifier": "verify.py (Python 3 standard library only, offline, writes nothing unless --write-summary; optional mpmath cross-check)",
        "scope": "20 n_l^0 graphs (5 qqbar-two_loop_born-0: D189, D388, D332, D329, D584; 15 gg-two_loop_born-0: D0726, D1756, D1825, D1243, D3416, D3420, D1240, D3641, D3672, D3675, D2972, D3283, D1365, D1453, D1460) of family M0d83a1568c in the FamHeavy chart on 5-line masters, archived 500 GeV point, key (stable_id, cell), 4 charts x eps^-4..eps^0 (400 science entries) + eps^-8..eps^-5 (320) + eps^1 (80, supplementary)",
        "producer_model": PRODUCER,
        "reviewer_model": REVIEWER,
        "verdict": VERDICT,
        "dispositions": {"release-with-label": N_GRAPHS, "release": 0, "withhold": 0},
        "post_dashboard_counts": [COUNTS["after"]["total_complete"], COUNTS["after"]["total_graphs"]],
        "standing_labels": STANDING_LABELS,
        "bank_labels": BANK_LABELS,
        "standing_notes": STANDING_NOTES,
        "label_rule": LABEL_RULE,
        "release_authorization": AUTHORIZATION,
        "additional_labels_by_graph": ADDITIONAL_LABELS,
        "scope_note": SCOPE_NOTE,
        "d189_d376_magnitude_coincidence": COINCIDENCE_NOTE,
        "findings": r["findings"],
        "checks": results,
        "negative_controls": ncs,
    }


def main(argv):
    if "--list-injects" in argv:
        for k, (_, d) in INJECTS.items():
            print("%-36s %s" % (k, d))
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
                print("INJECT %-36s %s  caught by: %s" % (nc["mode"], "DETECTED (FAIL as required)" if ok else "NOT DETECTED", ", ".join(nc["caught_by"]) or "-"))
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
            print("VERIFICATION FAILED under --inject %s (%s): %d check(s) failed -- negative control detected" % (mode, INJECTS[mode][1], len(failed)))
            return 1
        print("INJECT %s NOT DETECTED: verification passed on tampered data" % mode)
        return 0
    write = "--write-summary" in argv
    results, failed = run_checks(base, write_mode=write)
    ncs = controls(base, write)
    undetected = [n["mode"] for n in ncs if not n["detected"]]
    for name, res in results.items():
        print("%-30s %s  compared=%d" % (name, "PASS" if res["pass"] else "FAIL", res["compared"]))
    ts = results.get("overlap_guard", {}).get("measured", {}).get("tree_scan")
    if ts is not None:
        print("overlap tree scan: %s" % (json.dumps(ts, sort_keys=True) if isinstance(ts, dict) else ts))
    print("mpmath: %s" % results.get("optional_mpmath_crosscheck", {}).get("measured", {}).get("mpmath"))
    for name, fails in failed:
        for f in fails[:10]:
            print("FAIL [%s] %s" % (name, f))
    print("negative controls: %d/%d detected" % (len(ncs) - len(undetected), len(ncs)))
    if undetected:
        print("undetected: %s" % undetected)
    if failed or undetected:
        print("VERIFICATION FAILED")
        return 1
    if write:
        (HERE / "verification_summary.json").write_bytes(dump(summary(results, ncs)))
        print("wrote verification_summary.json")
        return 0
    print("ALL CHECKS PASSED: 20 graphs (5 qqbar + 15 gg; FamHeavy on 5-line masters), 11 standing labels + bank label + standing notes + per-graph labels + failed_or_unmet_first lists, D189/D376 coincidence (0 signed matches), overlap guard, %d negative controls detected" % len(ncs))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
