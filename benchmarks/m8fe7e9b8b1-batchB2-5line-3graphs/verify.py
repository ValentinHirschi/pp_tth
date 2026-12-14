#!/usr/bin/env python3
"""Offline verifier for benchmarks/m8fe7e9b8b1-batchB2-5line-3graphs (Python 3 standard library only;
an optional mpmath cross-check runs when mpmath happens to be importable and is skipped otherwise).

usage:
  python3 -B verify.py                 verify the package (exit 0 on success, 1 on any failure)
  python3 -B verify.py --inject MODE   apply one negative control in memory; the run must FAIL (exit 1)
  python3 -B verify.py --inject all    run every negative control; exit 0 only if every one is detected
  python3 -B verify.py --list-injects  list the negative-control modes
  python3 -B verify.py --write-summary write verification_summary.json (release steward only)

Nothing is written except by --write-summary. The package directory may be read-only. When the package
sits inside the repository's benchmarks/ directory, the overlap guard also scans every other file under
benchmarks/ and dashboard/ (gzip members included) with no allow-list; a standalone copy checks the pinned
keys and the recorded census instead.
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
PACKAGE = "benchmarks/m8fe7e9b8b1-batchB2-5line-3graphs"
PREFIX = "m8fe7e9b8b1-batchB2-5line-3graphs"
# published M8fe7e9b8b1 packages; their presence marks an in-tree run
FAMILY_PACKAGES = ["m8fe7e9b8b1-batchA-22graphs", "m8fe7e9b8b1-batchA-final9-famid", "m8fe7e9b8b1-batchA-crossed17", "m8fe7e9b8b1-batchA-crossed-final18"]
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
# public chart name -> chart label of the producer results file (needed only for the producer-layout value digests)
PRODUCER_CHART = {"raw|mu=mt": "raw|mu=mt", "exp|mu=mt": "hv|mu=mt", "raw|mu2=1": "raw|mu=1", "exp|mu2=1": "hv|mu=1"}
SCIENCE = [-4, -3, -2, -1, 0]
VANISHING = [-8, -7, -6, -5]
CELLS = {"gg-two_loop_born-0": 1, "qqbar-two_loop_born-0": 2}
ORDER = ["D607", "D321", "D3647"]
N_GRAPHS = 3
FAMILY = "M8fe7e9b8b1"
CHART = "FamId"
PRODUCER = "Claude Opus 5.5"
REVIEWER = "Gemini 4 Neon"
VERDICT = "PASS-WITH-FINDINGS"
BANK = {"FamId 5-line bank (110 masters) and exact row-LCM": "certified-with-label"}
MT_NUM, MT_DEN = 3048725841497293, 17592186044416           # binary64(173.3) GeV, exact
GAMMA_E_50 = "0.57721566490153286060651209008240243104215933593992"
NEAR_MAX = 16          # an agreement in more than 16 significant digits is a match
PREC = 120
HEX32 = re.compile(r"^[0-9a-f]{32}$")
SIG46 = re.compile(r"^-?[1-9]\.[0-9]{45}e[+-]?[0-9]+$")
ZERO46 = re.compile(r"^-?0\.0{45}e[+-]?[0-9]+$")
# public-text hygiene: internal paths, contact data, internal task tags, internal aliases and the bare scheme abbreviation
# (patterns are assembled from pieces so that this file does not contain them literally)
HYGIENE = [re.compile(p) for p in (
    "/" "shared", "/" "home/", "/" "common/", "/" "scratch", "/" "tmp/", "\\x40[A-Za-z0-9-]+\\.", "(?i)co-" "authored",
    "(?i)\\b(?:astra|neon|op[0-9a-z]*)-" "v[0-9]", "\\bop" "HH\\b", "\\bM8" "S1\\b", "\\bM8" "B5\\b", "(?i)libmod" "ibp", "\\bH" "V\\b",
    "(?<![A-Za-z0-9_])(?:P|W|PROD|OUT|B1|B2|BB2|M8" "B5|ASTRA)" "/", "(?i)porce" "lain", "(?i)release-" "worktrees",
    "(?i)\\bslu" "rm|\\bsba" "tch|\\bjob[_ ]?" "id", "(?i)task" "set", "(?i)https?:" "//",
    "(?i)live" "red", "(?i)\\bnat" "ive\\b", "(?i)\\bpar" "ent\\b", "(?i)ubel" "ix", "(?i)itph" "lies", "(?i)\\bM8" "B5\\b")]

STANDING_LABELS = ["Individual gauge-dependent two-loop n_l^0 5-line-master Feynman graph in Feynman gauge (D_s = D = 4 - 2 eps, 't Hooft-Veltman) evaluated in the "
 'FamId chart. No amplitude or full-cell sum claim. Together with certified Batch B1 qqbar graphs (D348, D570, D667), Batch B2 qqbar graphs (D607, '
 'D321) close 5/5 = 100.0% of M8fe7e9b8b1 FamId 5-line qqbar; overall FamId 5-line closure is 9/15 = 60.0% (6 open gg graphs D1232, D1259, D1351, '
 'D1402, D2898, D3633 remain out of scope).',
 'Archived 500 GeV phase-space point only with m_t = binary64(173.3) GeV. Bare, unaveraged signed complex twice Born interference (2 '
 'sum_{spins,colours} B^* M_G) in inverse square GeV with unit couplings (g_s = y_t = 1).',
 'Four chart conventions: raw|mu=mt, exp|mu=mt (exponential e^{eps gamma_E}-per-loop measure at mu=m_t), raw|mu2=1 (mu^2 = 1 GeV^2), and exp|mu2=1. '
 'Science orders are eps^-4..eps^0; eps^-8..-5 verify vanishing high poles; eps^1 is supplementary (available and verified for D607 and D321; '
 'explicitly null/unavailable for D3647 because batch A <=4-line masters [1, 3, 4, 28] end at eps^2 while R_r(eps) has pole order 2).',
 'Empirical absolute allowances u_abs include 10x the master aliasing estimate plus |route A - B| (N=40 vs N=20 circle), master serialization, '
 'half-ULP of 46-digit prints, and |Decimal - mpmath|, and exclude upstream binary64 kinematic rounding. Printed digits beyond stated u_abs carry no '
 'precision claim. None of the 3 graphs is an algebraic zero.',
 'All 110 masters in the pinned master bank masters_m8fe7_5line_all_hp.json (99 certified B1 masters verbatim in all coefficients/exponents + 11 '
 'newly solved 5-line masters across B211 [i=87,91,99,100,101] and B241 [i=89,93,108,109,110,111]) and the pinned exact row-LCM file rowlcm_gp.json '
 'are independently certified: 24 unpruned clean-room A5 slices (1,068 comparisons, 0 mismatches), exact algebraic PARI/GP 2.17.3 + pure-Python '
 'Q(eps)[eta] rowlcm divisibility and minimality (115 rows / 1,175 entries, 0 failures), and clean-room 704-bit C/MPFR Taylor ODE verification '
 '(N=16, r=2^-25, 100.49-101.62d agreement on nonzero orders across all 11 new masters, 0 shortfalls against unpadded 10x allowances [max ratio '
 '0.343], dual-contour N1 vs N2 >= 158.97d, start-radius R128 vs R64 >= 158.97d, eta=0 symmetry self-checks 143.42d [87 vs 91] and 146.58d [89 vs '
 '93], and true -i0 branch flips verified up to rel_shift 1.982).',
 'Single-implementation numerator exporter disclosure: all 3 producer exporter summaries/logs pass (C1=0, C2<=1.118e-14<=1e-13, 8/8 controls), the '
 'reused B1 D607 export is verified bit-for-bit identical across all 3 files, and a fresh independent single-graph exporter spot rerun of D321 '
 "reproduced all 844 exact rational numerator requests bit-for-bit (C1=0, C2=8.868e-16, 8/8 controls), but executes the repository's single "
 'numerator exporter binary (no independent second numerator codebase exists). All 3 reduction tables verified by a clean-room clean-room C++17 '
 'unpruned GF(p) solver (10 unpruned slices: 4 D607, 4 D3647, 2 diagonal D321 covering both fresh 62-bit primes and both fresh eps points; 0 '
 'mismatches).',
 'At 160 decimal digits (Decimal + mpmath, max diff 2.101e-161), 24 deep numerical-zero components across D321 (8: eps^-3,-2 Re) and D3647 (16: '
 'eps^-4,-3,-2 Re + purely-real eps^-2 Im; 0 on D607) exceed 0.5 ULP relative to producer 100-digit prints; all 24 satisfy |component|/u_abs <= '
 '3.170e-27 and |diff|/u_abs <= 1.449e-46, 0 genuinely nonzero components exceed 0.5 ULP (max nonzero ULP diff 0.4978), and exact 100-digit replay '
 'reproduces all nonzero printed strings verbatim (0 mismatches).',
 'Zero published same-ID value overlaps and zero >=20 significant-digit cross-ID numeric complex-value matches across 3,973 files scanned in '
 'benchmarks/ (3,965 initial incl. 1,139 .gz archives + 8 files in concurrent Batch-A commit 6fed9841f73c, '
 'benchmarks/m8fe7e9b8b1-batchA-crossed-final18); stable IDs appear only in 5 non-value census/routing entries (D607/D321 in '
 'qqbar-heavy-bubble-chains; D3647 in gg-factorized-top-current). Supplemental ~16-digit pole-only consistency checks surfaced no full-graph match '
 '(D321 eps^-1 single pole matches D041 [qqbar-two_loop_born-1] to 4.17e-17..2.11e-16 binary64 kinematic sensitivity while eps^0 differs completely; '
 'D607 eps^-3 matches published qqbar bridge/bubble leading eps^-3 poles up to sign to ~4.3e-16).',
 'Minor producer metadata hygiene note (zero impact on physics/values): the pinned producer results file results_m8fe7_batchB2_5line.json records '
 "masters.path pointing at the batch B1 bank file name masters_m8fe7_5line_hp.json while masters.sha256='53f097de...' unambiguously pins the pinned "
 "master bank masters_m8fe7_5line_all_hp.json; the 12 B1-new masters inside masters_m8fe7_5line_all_hp.json update only the 'source' provenance "
 "string from the batch B1 run-local flow tag to a 'B1 flows' tag while all numeric fields match B1 verbatim."]
STANDING_NOTES = ['Batch B1 note: the standing and per-graph labels refer to the certified batch B1 graphs D348, D570 and D667 (qqbar) when they state the 5/5 = '
 '100.0% FamId 5-line qqbar closure and the 9/15 = 60.0% FamId 5-line closure; those closure figures describe independent certification. The batch '
 'B1 graphs are not part of this repository release and are not counted in the dashboard move; this package is the first M8fe7e9b8b1 package on '
 '5-line masters in the repository.',
 'Supplementary eps^1 is explicitly null for D3647 (eps1_beyond_science_orders = null, with eps1_note): its reduction coefficients have pole order 2 '
 'on the batch A <=4-line masters 1, 3, 4 and 28, which would need master order eps^3 while the bank ends at eps^2. The science orders eps^-4..eps^0 '
 'and the vanishing orders eps^-8..eps^-5 are complete; D607 and D321 carry eps^1 in all 4 charts.',
 'Deep numerical-zero ULP note: 24 numerical-zero components (D321: 8, the real eps^-3 and eps^-2 coefficients in all 4 charts; D3647: 16, the real '
 'eps^-4, eps^-3 and eps^-2 coefficients and the imaginary eps^-2 coefficient in all 4 charts; D607: 0) shift by more than 0.5 printed ULP between '
 'the 160-digit recomputation and the 100-digit producer prints. All 24 are numerical zeros with |component| / u_abs <= 3.170e-27 and |difference| / '
 'u_abs <= 1.449e-46; 0 nonzero components shift by more than 0.5 ULP (maximum 0.4978 ULP), and the exact 100-digit replay reproduces every nonzero '
 'printed string.',
 "Single numerator exporter standing label: the 3 exports come from the repository's single numerator exporter implementation; the fresh spot rerun "
 'of D321 and the bit-for-bit check of the reused D607 export repeat that implementation, and the clean-room modular IBP solves start from the '
 'exported words. No independent second numerator codebase exists.',
 'Producer metadata note: the producer results file records a master-bank path that names the batch B1 bank file while its SHA-256 pins the '
 '110-master bank used here; the 12 batch B1 masters carried into that bank differ from batch B1 only in a source provenance tag. No value is '
 'affected.',
 "Chart labels: the producer's lower-case exponential-measure chart keys are renamed to exp|mu=mt and exp|mu2=1, and raw|mu=1 to raw|mu2=1 (see "
 'producer_chart_labels in results.json); the numbers are copied verbatim.']
LABEL_RULE = ('Every graph inherits all 9 standing labels plus its per-graph additional_labels. All 3 harvested Batch B2 5-line FamId graphs (D607, D321, D3647) '
 'are cleared for release-with-label using verbatim producer values from the pinned producer results file results_m8fe7_batchB2_5line.json, and the '
 '110-master bank the pinned master bank masters_m8fe7_5line_all_hp.json (incl. 11 new B211/B241 masters) + the pinned exact row-LCM file '
 'rowlcm_gp.json are certified-with-label.')
AUTHORIZATION = ('AUTHORIZED for public benchmark release under disposition release-with-label for all 3 harvested Batch B2 5-line FamId graphs '
 '(qqbar-two_loop_born-0: D607, D321 [closing 5/5 = 100.0% of M8fe7e9b8b1 FamId 5-line qqbar!] + gg-two_loop_born-0: D3647) AND certified-with-label '
 'for the 110-master bank the pinned master bank masters_m8fe7_5line_all_hp.json (99 certified B1 + 11 newly solved 5-line masters across B211/B241) '
 'and exact rowlcm the pinned exact row-LCM file rowlcm_gp.json; 0 plain release, 3 release-with-label, 0 withhold.')
SCOPE_NOTE = ('Scope note: this package publishes the first 3 graphs of M8fe7e9b8b1 on 5-line masters (FamId chart): qqbar D607 and D321 (qqbar-two_loop_born-0) '
 'and gg D3647 (gg-two_loop_born-0). With the 66 batch A graphs already public (tops with at most 4-line masters), 69 of the 140 n_l^0 graphs of '
 'M8fe7e9b8b1 are public after this package and 71 remain open. Of the 15 FamId 5-line targets, 9 are independently certified (the 3 graphs here and '
 'the 6 batch B1 graphs D348, D570, D667, D2743, D5070, D5143, which are not part of this repository release) and 6 gg graphs are not harvested '
 '(D1232, D1259, D1351, D1402, D2898, D3633); 3 of 15 are public after this package.')
ADDITIONAL_LABELS = {'D607': ['Closes 4th of 5 M8fe7e9b8b1 FamId 5-line qqbar graphs (together with D321 and certified B1 graphs D348, D570, D667 -> 5/5 = 100.0% qqbar '
          '5-line FamId closure).',
          'Uses 4 newly certified B211 5-line masters (i=87, 91, 99, 100), independently verified at 704-bit C/MPFR (100.86-101.62d vs bank, 0 '
          'shortfalls at unpadded 10x, dual-contour 166.09d, eta=0 symmetry 87==91 to 143.42d, true -i0 flip 0.551 on i=100).',
          'Reused B1 D607 export verified bit-for-bit identical across summary.json, graphs.json, and family_qqbar-two_loop_born-0_fam_id.json '
          '(C1=0, C2=7.582e-16 <= 1e-13, 8/8 controls). Verified by 4 unpruned clean-room GF(p) IBP slices (740,921 rows, 0 mismatches).',
          'Supplementary eps^1 order available and verified across all 4 charts at 160 digits; 0 components exceed 0.5 ULP (even among numerical '
          'zeros).',
          'Stable ID appears only in non-value census/routing entries of qqbar-heavy-bubble-chains (results.json:/census_all_156[101] and '
          'fixtures/routes-single-heavy.json.gz:/routes[101]); 0 same-ID value overlap and 0 >=20-digit cross-ID numeric overlap across '
          'benchmarks/.'],
 'D321': ['Closes 5/5 = 100.0% of M8fe7e9b8b1 FamId 5-line qqbar graphs (together with D607 and certified B1 graphs D348, D570, D667).',
          'Uses 5 newly certified B241 5-line masters (i=89, 93, 108, 109, 110), independently verified at 704-bit C/MPFR (100.49-101.40d vs bank, 0 '
          'shortfalls at unpadded 10x, dual-contour 158.97d, eta=0 symmetry 89==93 to 146.58d, true -i0 flip up to 1.982 on i=108).',
          'Fresh independent single-graph exporter spot rerun reproduced all 844 exact rational numerator requests bit-for-bit (C1=0, C2=8.868e-16 '
          '<= 1e-13, 8/8 controls). Verified by 2 diagonal unpruned clean-room GF(p) IBP slices (p0,e0 and p1,e1 covering both fresh disjoint 62-bit '
          'primes and both fresh eps points; 887,475 rows each, 0 mismatches).',
          'Supplementary eps^1 order available and verified across all 4 charts at 160 digits. Contains 8 deep numerical-zero components exceeding '
          '0.5 ULP (eps^-3,-2 Re across 4 charts; all |comp|/u_abs <= 3.067e-33, max |diff|/u_abs <= 1.449e-46, 0 nonzero > 0.5 ULP, exact under '
          '100-digit replay).',
          'Stable ID appears only in non-value census/routing entries of qqbar-heavy-bubble-chains (results.json:/census_all_156[35] and '
          'fixtures/routes-single-heavy.json.gz:/routes[35]); 0 same-ID value overlap and 0 >=20-digit cross-ID numeric overlap across benchmarks/ '
          '(leading eps^-1 pole matches D041 [qqbar-two_loop_born-1] at ~16 digits due to shared UV/IR counterterm while eps^0 is distinct).'],
 'D3647': ['Uses certified Batch B1 sector-205 bnd8x overlapping class-b masters (i=96, 98), verified verbatim in the pinned master bank '
           'masters_m8fe7_5line_all_hp.json vs the batch B1 master bank masters_m8fe7_5line_hp.json (only the source provenance tag updated to name '
           'batch B1).',
           'Verified by 4 unpruned clean-room GF(p) IBP slices (276,517 rows each, 0 mismatches). Producer exporter audit passed cleanly (C1=0, '
           'C2=1.118e-14 <= 1e-13, 8/8 controls, all 3 colour pivots active).',
           'Supplementary eps^1 order explicitly null/unavailable (independently confirmed: batch A <=4-line masters 1, 3, 4, 28 have R_min_ord=-2 '
           'requiring master eps^3 beyond the batch A eps^2 bank; science orders eps^-4..0 unaffected).',
           'Contains 16 deep numerical-zero components exceeding 0.5 ULP (eps^-4,-3,-2 Re and purely-real eps^-2 Im across 4 charts; all '
           '|comp|/u_abs <= 3.170e-27, max |diff|/u_abs <= 1.379e-49, 0 nonzero > 0.5 ULP, exact under 100-digit replay).',
           'Stable ID appears only in a non-value gzip routing fixture of benchmarks/gg-factorized-top-current (/routes[3647]); 0 same-ID value '
           'overlap and 0 >=20-digit cross-ID numeric overlap across benchmarks/.']}
REVIEW_FAILED = ['FINDING 1 (standing limitation, non-blocking): Single-implementation numerator exporter — fresh independent single-graph spot rerun on D321 '
 'reproduced all 844 exact rational numerator requests bit-for-bit (C1=0, C2=8.868e-16<=1e-13, 8/8 controls), and reused B1 D607 export matches '
 'bit-for-bit across all 3 files, but no independent second numerator codebase exists.',
 'FINDING 2 (standing scope, non-blocking): Supplementary eps^1 order is explicitly null/unavailable on D3647 (independently confirmed: batch A '
 '<=4-line masters [1, 3, 4, 28] have R_min_ord=-2 requiring eps^3 beyond the batch A eps^2 bank; science orders eps^-4..0 unaffected). D607 and '
 'D321 both have eps^1 verified at 160 digits.',
 'FINDING 3 (standing ULP note, non-blocking): 24 deep numerical-zero components exceed 0.5 ULP between 160-digit recomputation and producer '
 '100-digit prints (D321: 8 on eps^-3,-2 Re; D3647: 16 on eps^-4,-3,-2 Re and purely-real eps^-2 Im; D607: 0); all 24 satisfy |comp|/u_abs <= '
 '3.170e-27 and |diff|/u_abs <= 1.449e-46, 0 nonzero components exceed 0.5 ULP (max 0.4978 ULP), and exact 100-digit replay reproduces all nonzero '
 'strings verbatim.',
 'FINDING 4 (minor producer metadata hygiene, zero physics impact): the pinned producer results file results_m8fe7_batchB2_5line.json records '
 "masters.path pointing at the batch B1 bank file name masters_m8fe7_5line_hp.json although masters.sha256='53f097deb4...' correctly pins the pinned "
 "master bank masters_m8fe7_5line_all_hp.json; inside masters_m8fe7_5line_all_hp.json, the 12 B1-new masters update only the 'source' provenance tag "
 "from the batch B1 run-local flow tag to a 'B1 flows' tag while all numeric values and exponents match B1 verbatim.",
 'FINDING 5 (scope boundary, non-blocking): Batch B2 closes 5/5 = 100.0% of M8fe7e9b8b1 FamId 5-line qqbar (D607, D321 + B1 D348, D570, D667) and '
 '9/15 = 60.0% of all FamId 5-line targets; 6 unharvested gg graphs (D1232, D1259, D1351, D1402, D2898, D3633) and block B242 remain out of scope.',
 'REVIEWER EXECUTION NOTE 1 (budget discipline, hard cap respected): Total CPU remained strictly under the 2,520 CPU-s hard cap (2472.77 CPU-s '
 'metered / 2486.72 CPU-s conservative including 13.95 CPU-s of R2a forkserver C++ children), crossing the 2,220 CPU-s soft-stop buffer (300s '
 'target) to complete the mandatory D321 exporter spot rerun (180.32 CPU-s) and a second fresh-prime/second-eps D321 unpruned IBP slice. '
 'Consequently D321 IBP verification ran 2 diagonal unpruned slices [(p0,e0) and (p1,e1), covering both fresh disjoint 62-bit primes and both fresh '
 'eps points; 887,475 rows each, 0 mismatches] rather than 4 full-grid slices (10 total unpruned IBP slices across the 3 graphs vs 12 preregistered; '
 '0 mismatches across all 10).',
 'REVIEWER EXECUTION NOTE 2 (concurrent external commit on P, zero local edits): While this review ran, an unrelated concurrent campaign release '
 'advanced the repository HEAD by 1 commit (29685ebc5d6fae42fb48fdfa6c9c86a5d4a0fc98 -> 6fed9841f73c4ff76290f7fe1f75cb775a1049fc, adding only '
 'benchmarks/m8fe7e9b8b1-batchA-crossed-final18, 8 files). All 12 pinned read-only SHA-256s and the repository working-tree status remained 100% '
 'identical before and after (zero edits or git writes in the repository). A follow-up R1 delta scan over all 8 added files confirmed 0 stable-id, 0 '
 'display-name, 0 >=20-digit, and 0 >=12-digit numeric overlaps.']
PRODUCER_FAILED = ['UNMET (scope): batch B2 harvested 3 of 9 remaining FamId 5-line graphs (qqbar 2 of 2: D321, D607; gg 1 of 7: D3647); M8fe7e9b8b1 FamId 5-line '
 'closure 9 / 15 = 60.0% (not 100%). Open: D1232, D1259, D1351, D1402, D2898, D3633',
 'UNMET (G1): block B242 [118, 182, 242] (42 masters; gg D2898) not flowed (production stop)',
 'FAILED (G2, budget): exp-D1351 killed by its 1200 CPU-s cap (signal 9) in the exporter control phase: 1200 CPU-s without a deliverable',
 'DEVIATION 1 (G2): exp-D1351 (gg, block B227 solved; cap 1200 CPU-s, preregistered <= 1200 for gg graphs other than D321/D3647/D1259) was killed by '
 'its own ulimit (signal 9) at 1200.03 CPU-s in the exporter control phase (reconstruction with 21 primes and C1 per-graph 0 failures had completed '
 'at 964 s; the exporter writes summary.json with C2 and the 8 controls only at the end). 1200 CPU-s spent without a deliverable; D1351 not '
 'harvested (no C2/control gate). The exporter has no checkpoint; the 1813-site gg exports cost ~45 CPU-s per prime (D321, a 1813-site qqbar graph, '
 'took 181 CPU-s), so the cap was set from the wrong analogue.',
 'DEVIATION 2 (G2): exp-D1259 (cap 1600 per the brief) was refused by the run.sh admission rule (used 5251.7 + running caps 1600 + 1600 > 8000); '
 'after the D1351 kill the remaining production budget (~1100 CPU-s) is below the measured D1259 export cost (B1 partial run: ~40 CPU-s per prime, '
 '~22 primes + controls, est. 1100-1200 CPU-s), so D1259 was not run. D3647 (same block B205) was therefore reduced alone (red-D3647, 133 CPU-s) '
 'instead of jointly with D1259.',
 'DEVIATION 3 (G1/G2): Production stopped at 6800 CPU-s (G0+G1+G2; 6900 total): block B242 (tops 118,182,242; 42 masters; D2898) not flowed (est. >= '
 '1300 CPU-s from B241: 26 CPU-s per flow x 60) and no export started for D1402 (B211 solved), D1232, D3633 (B241 solved) or D2898; each needs an '
 'export (est. 600-1250 CPU-s) + reduction (130-780) + verification (70-370) that does not fit the remaining ~1100 CPU-s.',
 'DEVIATION 4 (G2): Preregistered order D607, D321, D1351, D3647/D1259: exports of D321, D1351 and D3647 were started together at t0 on separate '
 'cores (D607 needed none); D3647 finished first and was harvested before D1351, whose export then failed (deviation 1).',
 'results: eps^1 supplementary order unavailable for: D3647 (needed master order beyond the bank)']
PRODUCER_RESULTS_FAILED = ['harvest: 3 of 9 FamId 5-line targets (2 qqbar + 1 gg); not yet harvested: D1232, D1259, D1351, D1402, D2898, D3633',
 'eps^1 supplementary order unavailable for: D3647 (needed master order beyond the bank)']
REVIEW_RECORDS = [['independent certification release record',
  'PASS-WITH-FINDINGS',
  '3 release-with-label, 0 plain release, 0 withhold; 110-master bank and exact row-LCM certified-with-label']]
CATALOGUE_OVERLAP = {'graph_id_overlap': 0,
 'previously_published_family_keys': 66,
 'unexplained_matches_above_16_digits': 0,
 'max_common_significant_digits_elsewhere': 16,
 'match_threshold_significant_digits': 17,
 'files_scanned': 6175,
 'scope': 'every tracked file of the repository at the base revision, gzip members decompressed'}
STABLE_IDS = {'D607': ['4c492169975ca00ebd335f95c86be13d', 'qqbar-two_loop_born-0'],
 'D321': ['d98dd3ca77c7691ee10d085503ca8da1', 'qqbar-two_loop_born-0'],
 'D3647': ['8385d479df8481c7e979e0a2d5b568e6', 'gg-two_loop_born-0']}
TOPS = {'D607': [6, 215, [87, 151, 211], 'B211'], 'D321': [6, 245, [117, 181, 241], 'B241'], 'D3647': [6, 237, [205], 'B205']}
C2 = {'D607': 7.581940441823831e-16, 'D321': 8.86752965961595e-16, 'D3647': 1.1175948746867621e-14}
EXPORTER_CONTROLS = {'D607': [8, 8], 'D321': [8, 8], 'D3647': [8, 8]}
EXPORTER = {'single_numerator_implementation': True,
 'controls_detected': 24,
 'controls_attempted': 24,
 'C1_mismatches': 0,
 'max_C2': 1.1175948746867621e-14,
 'spot_rerun_graph': 'D321',
 'spot_rerun_requests': 844,
 'spot_rerun_bit_identical': True,
 'reused_D607_export_files_bit_identical': 3,
 'colour_pivots_active': {'D607': 1, 'D321': 1, 'D3647': 3}}
DEEP_BY_GRAPH = {'D607': 0, 'D321': 8, 'D3647': 16}
DEEP_ENTRIES = {'D321': [[-3, 're'], [-2, 're']], 'D3647': [[-4, 're'], [-3, 're'], [-2, 're'], [-2, 'im']]}
DEEP_BOUND = '3.170e-27'
EPS1_NULL = ['D3647']
EPS1_NOTE = 'eps^1 unavailable: a needed master order is beyond the bank (batch A masters to eps^2); science orders unaffected'
FINDING_KEYS = ['a_inventory_shared_bank_and_closure',
 'b_master_bank_rowlcm_and_704bit_ode',
 'c_clean_room_ibp_and_exporter_audit',
 'd_160_digit_audit_and_deep_numerical_zeros',
 'e_negative_controls',
 'f_repository_overlap_audit',
 'g_review_process_and_resources']
SCOPE_KEYS = ['covers_graphs',
 'famid_5line_targets',
 'famid_5line_certified',
 'famid_5line_public_after',
 'qqbar_famid_5line_certified',
 'family_graphs',
 'family_public_before',
 'family_public_after',
 'family_open_after']
SCOPE_NUMBERS = [3, 15, 9, 3, 5, 140, 66, 69, 71]
SHARED_KEYS = ['b1_masters',
 'b2_masters',
 'shared_count',
 'new_count',
 'coeff_and_exps_verbatim_matches',
 'exact_full_dict_matches',
 'source_tag_only_relabel_count']
SHARED_NUMBERS = [99, 110, 99, 11, 99, 87, 12]
BANK_KEYS = ['total_masters',
 'new_5line_masters',
 'A5_slices',
 'A5_comparisons',
 'A5_mismatches',
 'rowlcm_rows',
 'rowlcm_entries',
 'rowlcm_failures',
 'ode_precision_bits',
 'ode_shortfalls_unpadded_10x',
 'ode_min_digits_nonzero_m4_to_2']
BANK_NUMBERS = [110, 11, 24, 1068, 0, 115, 1175, 0, 704, 0, 100.49]
BLOCKS = {'B211': {'five_line_masks': [87, 151, 211],
          'system_masters': 33,
          'new_masters': [87, 91, 99, 100, 101],
          'A5_slices': 12,
          'A5_mismatches': 0,
          'min_digits_nonzero_m4_to_2': 100.53,
          'worst_ratio_unpadded_10x': 0.2981,
          'dual_contour_min_digits': 166.09,
          'start_radius_min_digits': 166.09,
          'shortfalls_10x': 0},
 'B241': {'five_line_masks': [117, 181, 241],
          'system_masters': 52,
          'new_masters': [89, 93, 108, 109, 110, 111],
          'A5_slices': 12,
          'A5_mismatches': 0,
          'min_digits_nonzero_m4_to_2': 100.49,
          'worst_ratio_unpadded_10x': 0.3428,
          'dual_contour_min_digits': 158.97,
          'start_radius_min_digits': 158.97,
          'shortfalls_10x': 0}}
TABLE_KEYS = ['ibp_slices', 'ibp_slices_per_graph', 'ibp_mismatches', 'ibp_unreduced_nonmasters', 'ibp_fresh_primes', 'ibp_eps_points']
TABLE_NUMBERS = [10, {'D607': 4, 'D321': 2, 'D3647': 4}, 0, 0, 2, 2]
AUDIT_KEYS = ['precision_digits',
 'graphs_checked',
 'u_abs_shortfalls',
 'zero_floor_violations',
 'transport_violations',
 'high_pole_m8_to_m5_violations',
 'max_dec_vs_mp_160d',
 'components_gt_half_ulp_160d_total',
 'components_gt_half_ulp_160d_nonzero',
 'replay_100d_nonzero_mismatches']
AUDIT_NUMBERS = [160, 3, 0, 0, 0, 0, '2.101e-161', 24, 0, 0]
CONTROL_KEYS = ['reviewer_controls',
 'reviewer_controls_fired',
 'ibp_tamper_slices_caught',
 'ibp_tamper_slices',
 'lowered_u_abs_graphs',
 'wrong_norm_173_3_graphs',
 'dropped_5line_master_graphs',
 'producer_controls_fired']
CONTROL_NUMBERS = [5, 5, 10, 10, 3, 3, 3, 4]
OVERLAP_KEYS = ['graph_id_overlap',
 'unexplained_matches_above_16_digits',
 'max_common_significant_digits_elsewhere',
 'internal_matches_above_16_digits_between_graphs',
 'dashboard_key_collisions',
 'gzip_unreadable']
OVERLAP_NUMBERS = [0, 0, 16, 0, 0, 0]
PROCESS_KEYS = ['review_cpu_s_metered', 'review_cpu_s_conservative', 'review_cpu_s_cap', 'producer_cpu_s', 'producer_cpu_s_cap', 'remote_runs', 'cost_chf']
PROCESS_NUMBERS = [2472.77, 2486.72, 2520.0, 6900.82, 8640, 0, '0.00']
PREVIOUS_KEYS = [['00be68924160314e9968afc211d38d43', 'gg-two_loop_born-0'],
 ['01111a923b13276d02a696b8f9876ec6', 'gg-two_loop_born-0'],
 ['04491bdcfb1acca871455ed0fa73220d', 'gg-two_loop_born-0'],
 ['08c1afb56ee50a6de6363e194f9e8c4a', 'gg-two_loop_born-0'],
 ['0d5fcfe929e8095171c49ce8385f3bca', 'gg-two_loop_born-0'],
 ['0e846c14b2df063635611eb65587afbb', 'gg-two_loop_born-0'],
 ['171deac72e964e9cccd1e3888f58f361', 'gg-two_loop_born-0'],
 ['1885e48acefeafa65d0b17626e1d9343', 'gg-two_loop_born-0'],
 ['1a4ae7df2c770bc5d9e6dae91ab633ae', 'gg-two_loop_born-0'],
 ['1a770237fde102ae970480b97a951131', 'qqbar-two_loop_born-0'],
 ['1be31f3189dc9ee3987fccfd9535ab18', 'gg-two_loop_born-0'],
 ['24358ba8869e043aa8d9531da1943e57', 'gg-two_loop_born-0'],
 ['24d8005359eb4de00dddc4365d123f3d', 'gg-two_loop_born-0'],
 ['26e7042efd035b1c47b67d75eac32a17', 'gg-two_loop_born-0'],
 ['2c3f1ea7013ca00754dd8fbbf51c9d34', 'gg-two_loop_born-0'],
 ['36fcfad3610e7f8fc90f9dc9afc97afc', 'gg-two_loop_born-0'],
 ['372776e6b6c34852b244134b376cfda5', 'qqbar-two_loop_born-0'],
 ['43b4574d9b9537f8aedc5ae469a01f77', 'gg-two_loop_born-0'],
 ['43eb040d46806fb33597d610ec58ee3a', 'qqbar-two_loop_born-0'],
 ['45aa743b5782685a45c566619cff6c3f', 'gg-two_loop_born-0'],
 ['48150c150a428766dc513532e21fa1dd', 'qqbar-two_loop_born-0'],
 ['55dac56fcc855f0f8a939b534a6c65d2', 'qqbar-two_loop_born-0'],
 ['5a4b9d2cbe8661791e209b40f7741544', 'qqbar-two_loop_born-0'],
 ['5b406c7d5fbff2b5f2efc40f9371811c', 'gg-two_loop_born-0'],
 ['602cac75f1603c7e3462496a5a0384cb', 'gg-two_loop_born-0'],
 ['66d232f8c21ced6d12091e965db696fc', 'qqbar-two_loop_born-0'],
 ['69d6a5e46f42aa61b751ae9b3f9325d2', 'gg-two_loop_born-0'],
 ['6a55206008a13f349e8c1896884b7dbd', 'gg-two_loop_born-0'],
 ['6e2327d31efc5ad9bcfdca7927f02f3a', 'gg-two_loop_born-0'],
 ['73002dc6d69710b103c1c15b13597d60', 'qqbar-two_loop_born-0'],
 ['756e301b96f4b235afc45efa456dfc20', 'gg-two_loop_born-0'],
 ['7af5d401f19658bb040eb271b6ff71f4', 'gg-two_loop_born-0'],
 ['7f170aac7bc29e557ba5d7f02e9c9c74', 'gg-two_loop_born-0'],
 ['8091510675166ecad8791ff42cb79177', 'gg-two_loop_born-0'],
 ['80c7e1a152ff2b59340efe8b42f5e100', 'gg-two_loop_born-0'],
 ['821399414838a721bdea02fb29dc17f8', 'gg-two_loop_born-0'],
 ['881265a91cad18b5cdd979e7d5f11a08', 'gg-two_loop_born-0'],
 ['92fe18e5d2db46126bd8f180520ff43f', 'gg-two_loop_born-0'],
 ['9b07fe8b7d14bf6a0a675bb86e13504b', 'gg-two_loop_born-0'],
 ['9c90691038567708b7a89fada721c165', 'gg-two_loop_born-0'],
 ['9e2336ee0de6cefb18eef67f9f079752', 'gg-two_loop_born-0'],
 ['9fed3bfa50710ed704a6383f36778048', 'gg-two_loop_born-0'],
 ['a6096d4770a41f93d5ebf2da51ab7434', 'gg-two_loop_born-0'],
 ['a804e0a8862e808365261a149230a586', 'qqbar-two_loop_born-0'],
 ['abec0646d9a642364ec9eaf8be99544f', 'gg-two_loop_born-0'],
 ['afdc671d077932f9c0822b7cfc760e12', 'gg-two_loop_born-0'],
 ['b027c4082dc5d441acf007f3e38433a4', 'qqbar-two_loop_born-0'],
 ['b4c45f839c57b04940fd917ef26f8b00', 'qqbar-two_loop_born-0'],
 ['b80ee385b29b9fc00edc4110cfa30bd9', 'gg-two_loop_born-0'],
 ['c0ed4906f40eb59e99b727ca8bc8a7bf', 'gg-two_loop_born-0'],
 ['c469b468d54ae5243cf508aff489d7a9', 'gg-two_loop_born-0'],
 ['cd061fdad08ffb022634c986ada6de7f', 'gg-two_loop_born-0'],
 ['ceda5475c88a4d631a0f0ad399ea7ffc', 'gg-two_loop_born-0'],
 ['d4a8b8d41bdc8cb37884903945aa38ce', 'qqbar-two_loop_born-0'],
 ['dc9830cee3a3c13ea674da7f9aed896f', 'gg-two_loop_born-0'],
 ['df81138ff4887f81d0604e01aecad028', 'qqbar-two_loop_born-0'],
 ['e254016a304c10f1e15d29e21b751240', 'gg-two_loop_born-0'],
 ['e299e8b5e064c5402bc9dce62d37254f', 'gg-two_loop_born-0'],
 ['e8684caa3f396ee0a21c6ad358fd4c0d', 'gg-two_loop_born-0'],
 ['e968f71272622422a9b3614780a2b4af', 'gg-two_loop_born-0'],
 ['f1f3925e1229c6f74287e65b15cea62a', 'gg-two_loop_born-0'],
 ['f23f2225692afe8a433f57b163abd7b5', 'qqbar-two_loop_born-0'],
 ['f5c0b06f2ef9642d4416f8d92dbf42ac', 'gg-two_loop_born-0'],
 ['f7495afe6737a1103a17a142b39b0cc5', 'gg-two_loop_born-0'],
 ['f8a3e59416fb47dcc0170c298e22b31b', 'gg-two_loop_born-0'],
 ['fe75820a3dbd62f4c88fd264fae36459', 'gg-two_loop_born-0']]
PENDING = [['benchmarks/m8fe7e9b8b1-batchA-crossed17', 17, 0],
 ['benchmarks/m0d83a1568c-batchC2-6line-2graphs', 2, 0],
 ['benchmarks/m8fe7e9b8b1-batchA-crossed-final18', 18, 0]]
COUNTS = {'before': {'total_complete': 2457, 'total_graphs': 4482, 'gg-two_loop_born-0': [1556, 3313], 'qqbar-two_loop_born-0': [371, 639]},
 'after': {'total_complete': 2460, 'total_graphs': 4482, 'gg-two_loop_born-0': [1557, 3313], 'qqbar-two_loop_born-0': [373, 639]}}
PRODUCER_DIGESTS = {'4c492169975ca00ebd335f95c86be13d|qqbar-two_loop_born-0': 'be0ec6f9e4fa1184fa14ef16cf49674f14bc967d053073d6514cc7061ac27784',
 'd98dd3ca77c7691ee10d085503ca8da1|qqbar-two_loop_born-0': '520b87f89595df43e0c778c64ca38e1ba759daae0b7f4755eabb8581ad815d46',
 '8385d479df8481c7e979e0a2d5b568e6|gg-two_loop_born-0': '45035778cd2b36f279fd9f4dfef6943575dbf9b9772ed7f3f05ff8018fd36492'}
INPUT_PINS = {'producer_results': '0ad5191889f6e6d2acdb699c17fafec455715f18a257ddc3054d8e61479d046b',
 'producer_masters': '53f097deb4dd74fe9f13ca59f6139396d94789564a2887c2512aa044aa0d311b',
 'producer_milestone': '532a75de094b30ba273689dd341cccba790e3d0667896608505a9f7af0b82cec',
 'review_release': 'ae84740863c852ae198be56d2fe4f36d1344eea2cd189a66e6629b64b7d44cae',
 'review_milestone': 'c1bf5f9639b37da92ea860904c23f36ac9a0072f1fbada55265a7444ff9d51bd'}
INPUT_CONTENT_PINS = {'producer_results': '70d6cf521fe9bac610b76c72976d74fa40760409c1ecbd6c64b3329e28e2d24e',
 'producer_masters': None,
 'producer_milestone': '56da500533adaf8bde89cc64bcd92360496e67a64d9df8e4da9dcd061747b2c7',
 'review_release': 'd423fc9e565d7c53c7f221cf60cb30babde05736e047d693034e26396e97bfef',
 'review_milestone': 'b1d3777436dc329faf64199670eb870edd7a0c1dc782c264bb0b1e400dc37498'}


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
    return {"values": vals, "eps1_supplementary": None if e1 is None else {PRODUCER_CHART[c]: e1[c] for c in CHARTS}}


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


def all_entries(g):
    """Every printed complex entry: 4 charts x eps^-8..eps^0, plus eps^1 where available."""
    for ch in CHARTS:
        for o in VANISHING:
            yield ch, o, g["vanishing_orders_m8_to_m5"][ch][str(o)]
        for o in SCIENCE:
            yield ch, o, g["values"][ch][str(o)]
        if g["eps1_beyond_science_orders"] is not None:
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
    need = ["schema", "package", "failed_or_unmet_first", "producer_model", "reviewer_model", "release_steward_model", "verdict",
            "release_authorization", "review_records", "review_failed_or_unmet_first", "producer_failed_or_unmet_first",
            "producer_results_failed_or_unmet_first", "dispositions", "master_bank_certification", "family", "point", "m_t_GeV_exact",
            "quantity", "normalisation", "conventions", "uncertainty", "standing_labels", "standing_notes", "label_rule",
            "additional_labels_by_graph", "scope_note", "public_text_transformations", "findings", "producer_disclosures",
            "zero_overlap", "graphs"]
    for k in need:
        compared += 1
        if k not in r:
            fails.append("results.json lacks %s" % k)
    gneed = ["key", "display_name", "integral_family", "integral_chart", "lines", "top_mask", "five_line_masks", "block", "exact_zero",
             "disposition", "labels", "additional_labels", "values", "eps1_beyond_science_orders", "eps1_note", "eps1_status",
             "vanishing_orders_m8_to_m5", "exporter_numerator_checks", "independent_review", "dashboard_move"]
    for g in r.get("graphs", []):
        name = g.get("display_name")
        for k in gneed:
            compared += 1
            if k not in g:
                fails.append("graph %s lacks %s" % (name, k))
        for part in ("values", "vanishing_orders_m8_to_m5"):
            compared += 1
            if not isinstance(g.get(part), dict) or sorted(g[part]) != sorted(CHARTS):
                fails.append("graph %s %s charts are not the 4 public charts" % (name, part))
        e1 = g.get("eps1_beyond_science_orders")
        compared += 1
        if name in EPS1_NULL:
            if e1 is not None or g.get("eps1_note") != EPS1_NOTE or g.get("eps1_status") != "unavailable (explicitly null)":
                fails.append("graph %s eps^1 must be explicitly null with its note" % name)
        elif not isinstance(e1, dict) or sorted(e1) != sorted(CHARTS) or g.get("eps1_note") is not None or g.get("eps1_status") != "available (supplementary)":
            fails.append("graph %s eps^1 must be present in the 4 public charts" % name)
        for ch in CHARTS:
            compared += 2
            if sorted(g.get("values", {}).get(ch, {}), key=int) != [str(o) for o in SCIENCE]:
                fails.append("graph %s chart %s science orders are not eps^-4..eps^0" % (name, ch))
            if sorted(g.get("vanishing_orders_m8_to_m5", {}).get(ch, {}), key=int) != [str(o) for o in VANISHING]:
                fails.append("graph %s chart %s vanishing orders are not eps^-8..eps^-5" % (name, ch))
    return fails, compared, {"json_files": len(SCHEMAS) - (1 if ctx.write_mode else 0), "charts": CHARTS,
                             "science_orders": "eps^-4..eps^0",
                             "kept_orders": "eps^-8..eps^1 (eps^1 supplementary on D607 and D321, explicitly null on D3647)"}


def c_identity(ctx):
    fails, compared = [], 0
    r, idn, cat = ctx.json("results.json"), ctx.json("identity.json"), ctx.json("catalogue_entries.json")
    gs = r["graphs"]
    keys = [(g["key"]["stable_id"], g["key"]["cell"]) for g in gs]
    compared += 2
    if len(gs) != N_GRAPHS:
        fails.append("graph count %d != %d" % (len(gs), N_GRAPHS))
    if [g.get("display_name") for g in gs] != ORDER:
        fails.append("graphs are not %s" % ORDER)
    by_cell = {}
    for g in gs:
        sid, cell, n = g["key"]["stable_id"], g["key"]["cell"], g["display_name"]
        by_cell[cell] = by_cell.get(cell, 0) + 1
        compared += 5
        if not HEX32.match(sid):
            fails.append("stable_id %r is not 32 hex" % sid)
        if STABLE_IDS.get(n) != [sid, cell]:
            fails.append("graph %s key (%s, %s) is not the reviewed key" % (n, sid, cell))
        if g.get("integral_family") != FAMILY or g.get("integral_chart") != CHART:
            fails.append("graph %s family/chart %r/%r" % (n, g.get("integral_family"), g.get("integral_chart")))
        if TOPS.get(n) != [g.get("lines"), g.get("top_mask"), g.get("five_line_masks"), g.get("block")]:
            fails.append("graph %s top lines/mask/5-line masks/block %r" % (n, [g.get("lines"), g.get("top_mask"), g.get("five_line_masks"), g.get("block")]))
        if g.get("exact_zero") is not False:
            fails.append("graph %s exact_zero flag %r" % (n, g.get("exact_zero")))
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
    if (b["total_complete"], a["total_complete"], a["total_graphs"]) != (2457, 2460, 4482):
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
            fam.get("dashboard_n_l0_graphs_of_family")) != (66, 3, 69, 71, 140):
        fails.append("family census %s" % {k: fam.get(k) for k in ("public_before_this_package", "this_package", "public_after", "open_after")})
    f5 = fam.get("famid_5line", {})
    if (f5.get("targets"), f5.get("public_after"), f5.get("open_after"), f5.get("this_package")) != (15, 3, 12, ORDER):
        fails.append("FamId 5-line census %s" % f5)
    d = r.get("dispositions", {})
    compared += 1
    if d != {"release-with-label": N_GRAPHS, "release": 0, "withhold": 0}:
        fails.append("dispositions %s" % d)
    compared += 1
    if r.get("master_bank_certification") != BANK:
        fails.append("master bank certification %s" % r.get("master_bank_certification"))
    for g in gs:
        compared += 1
        if g.get("disposition") != "release-with-label":
            fails.append("graph %s disposition %r" % (g["display_name"], g.get("disposition")))
    return fails, compared, {"graphs": len(gs), "per_cell": by_cell, "duplicates": len(keys) - len(set(keys)),
                             "public_two_loop_counts": "%d -> %d / %d (%.1f%% -> %.1f%%)" % (b["total_complete"], a["total_complete"], a["total_graphs"], 100.0 * b["total_complete"] / b["total_graphs"], 100.0 * a["total_complete"] / a["total_graphs"]),
                             "gg-two_loop_born-0": "%d -> %d / %d" % (b["gg-two_loop_born-0"][0], a["gg-two_loop_born-0"][0], a["gg-two_loop_born-0"][1]),
                             "qqbar-two_loop_born-0": "%d -> %d / %d" % (b["qqbar-two_loop_born-0"][0], a["qqbar-two_loop_born-0"][0], a["qqbar-two_loop_born-0"][1]),
                             "family_M8fe7e9b8b1_public": "66 -> 69 / 140 (71 open)", "famid_5line_public": "3 / 15"}


ALL_FAILED = None


def c_labels(ctx):
    fails, compared = [], 0
    r = ctx.json("results.json")
    readme = ctx.files.get("README.md", b"").decode("utf-8")
    failed_lists = {"review_failed_or_unmet_first": REVIEW_FAILED, "producer_failed_or_unmet_first": PRODUCER_FAILED,
                    "producer_results_failed_or_unmet_first": PRODUCER_RESULTS_FAILED}
    compared += 8
    if r.get("standing_labels") != STANDING_LABELS:
        fails.append("results.json standing_labels differ from the 9 pinned labels")
    if r.get("standing_notes") != STANDING_NOTES:
        fails.append("results.json standing notes differ")
    if r.get("additional_labels_by_graph") != ADDITIONAL_LABELS:
        fails.append("results.json additional_labels_by_graph differ from the certification")
    if r.get("label_rule") != LABEL_RULE or r.get("release_authorization") != AUTHORIZATION:
        fails.append("results.json label rule or authorization changed")
    for k, v in failed_lists.items():
        if r.get(k) != v:
            fails.append("results.json %s changed" % k)
    if r.get("failed_or_unmet_first") != REVIEW_FAILED + PRODUCER_FAILED:
        fails.append("results.json failed_or_unmet_first changed")
    if [[x.get("record"), x.get("verdict"), x.get("authorization")] for x in r.get("review_records", [])] != REVIEW_RECORDS:
        fails.append("results.json review records changed")
    for g in r["graphs"]:
        compared += 2
        if g.get("labels") != STANDING_LABELS:
            fails.append("graph %s does not carry all 9 standing labels" % g.get("display_name"))
        if g.get("additional_labels") != ADDITIONAL_LABELS.get(g.get("display_name")):
            fails.append("graph %s additional labels differ from the certification" % g.get("display_name"))
    docs = [("results.json", r), ("README.md", None)]
    if not ctx.write_mode:
        docs.append(("verification_summary.json", ctx.json("verification_summary.json")))
    docs.append(("catalogue_entries.json", ctx.json("catalogue_entries.json")))
    texts = STANDING_LABELS + [LABEL_RULE, AUTHORIZATION, SCOPE_NOTE] + STANDING_NOTES + REVIEW_FAILED + PRODUCER_FAILED + PRODUCER_RESULTS_FAILED
    for name, doc in docs:
        text = readme if doc is None else json.dumps(doc, ensure_ascii=False)
        if name == "verification_summary.json":
            compared += 5
            if doc.get("standing_labels") != STANDING_LABELS or doc.get("standing_notes") != STANDING_NOTES:
                fails.append("verification_summary.json standing labels or notes differ")
            if doc.get("additional_labels_by_graph") != ADDITIONAL_LABELS:
                fails.append("verification_summary.json additional labels differ")
            if doc.get("scope_note") != SCOPE_NOTE:
                fails.append("verification_summary.json scope note differs")
            for k, v in failed_lists.items():
                if doc.get(k) != v:
                    fails.append("verification_summary.json %s differs" % k)
        if name == "catalogue_entries.json":
            compared += 5
            lab = doc.get("labels", {})
            if lab.get("standing_labels") != STANDING_LABELS or lab.get("additional_labels_by_graph") != ADDITIONAL_LABELS or \
                    lab.get("label_rule") != LABEL_RULE:
                fails.append("catalogue_entries.json labels differ")
            if lab.get("cross_id_overlap") != CATALOGUE_OVERLAP:
                fails.append("catalogue_entries.json overlap record differs")
            if lab.get("standing_notes") != STANDING_NOTES:
                fails.append("catalogue_entries.json standing notes differ")
            for k, v in failed_lists.items():
                if lab.get(k) != v:
                    fails.append("catalogue_entries.json %s differs" % k)
            continue
        for lab in texts:
            compared += 1
            if lab not in text:
                fails.append("%s lacks label/rule/scope/note/disclosure text %r" % (name, lab[:40]))
        for gname, labs in ADDITIONAL_LABELS.items():
            for lab in labs:
                compared += 1
                if lab not in text:
                    fails.append("%s lacks additional label of %s" % (name, gname))
        for who in (PRODUCER, REVIEWER, VERDICT, "certified-with-label", "release-with-label"):
            compared += 1
            if who not in text:
                fails.append("%s lacks %r" % (name, who))
        if doc is not None:
            compared += 1
            if sorted(doc.get("findings", {})) != sorted(FINDING_KEYS):
                fails.append("%s findings keys %s" % (name, sorted(doc.get("findings", {}))))
    # README: one section per graph carrying its additional labels verbatim; failed_or_unmet_first section first
    for gname, labs in ADDITIONAL_LABELS.items():
        m = re.search(r"^#### %s\b(.*?)(?=^#### |^## |\Z)" % re.escape(gname), readme, re.S | re.M)
        compared += 1 + len(labs)
        if not m:
            fails.append("README.md lacks the label section of %s" % gname)
            continue
        for lab in labs:
            if lab not in m.group(1):
                fails.append("README.md section %s lacks additional label %r" % (gname, lab[:50]))
    compared += 1
    heads = re.findall(r"^## (.+)$", readme, re.M)
    if not heads or heads[0] != "failed_or_unmet_first":
        fails.append("README.md does not open with the failed_or_unmet_first section")
    for k in FINDING_KEYS:
        compared += 1
        if ("(%s)" % k[0]) not in readme:
            fails.append("README.md lacks finding (%s)" % k[0])
    compared += 3
    if (r.get("producer_model"), r.get("reviewer_model"), r.get("verdict")) != (PRODUCER, REVIEWER, VERDICT):
        fails.append("results.json credits or verdict changed")
    return fails, compared, {"standing_labels": len(STANDING_LABELS), "standing_notes": len(STANDING_NOTES),
                             "additional_labels": sum(len(v) for v in ADDITIONAL_LABELS.values()),
                             "failed_or_unmet_first": {k: len(v) for k, v in failed_lists.items()},
                             "producer": PRODUCER, "reviewer": REVIEWER, "verdict": VERDICT, "findings": len(FINDING_KEYS)}


def c_findings(ctx):
    fails, compared = [], 0
    r = ctx.json("results.json")
    f = r.get("findings", {})
    gb = {g["display_name"]: g for g in r["graphs"]}
    a = f.get(FINDING_KEYS[0], {})
    compared += 2
    if [a.get(k) for k in SCOPE_KEYS] != SCOPE_NUMBERS:
        fails.append("finding (a) scope numbers changed")
    if [a.get("shared_bank", {}).get(k) for k in SHARED_KEYS] != SHARED_NUMBERS:
        fails.append("finding (a) shared-bank numbers changed")
    b = f.get(FINDING_KEYS[1], {})
    compared += 2
    if [b.get(k) for k in BANK_KEYS] != BANK_NUMBERS:
        fails.append("finding (b) master-bank certification numbers changed")
    if b.get("blocks") != BLOCKS or b.get("disposition") != "certified-with-label":
        fails.append("finding (b) per-block certification changed")
    c = f.get(FINDING_KEYS[2], {})
    compared += 4
    if [c.get(k) for k in TABLE_KEYS] != TABLE_NUMBERS:
        fails.append("finding (c) clean-room IBP numbers changed")
    if c.get("exporter") != EXPORTER or c.get("exporter", {}).get("single_numerator_implementation") is not True:
        fails.append("finding (c) exporter audit or single-implementation disclosure changed")
    if c.get("C2_max_scaled_error_by_graph") != C2:
        fails.append("finding (c) C2 values differ from the producer's exact values")
    if c.get("exporter_controls_by_graph") != EXPORTER_CONTROLS:
        fails.append("finding (c) per-graph exporter controls changed")
    for g in r["graphs"]:
        compared += 3
        n = g["display_name"]
        ex = g.get("exporter_numerator_checks", {})
        if ex.get("C2_max_scaled_error") != C2.get(n) or ex.get("C1_mismatches") != 0 or not (ex.get("C2_max_scaled_error", 1) <= 1e-13):
            fails.append("graph %s exporter checks differ" % n)
        if [ex.get("negative_controls_detected"), ex.get("negative_controls_attempted")] != EXPORTER_CONTROLS.get(n):
            fails.append("graph %s exporter negative controls differ" % n)
        ir = g.get("independent_review", {})
        if [ir.get("ibp_unpruned_slices_verified"), ir.get("ibp_mismatches")] != [TABLE_NUMBERS[1].get(n), 0]:
            fails.append("graph %s clean-room IBP record differs" % n)
    dd = f.get(FINDING_KEYS[3], {})
    compared += 4
    if [dd.get(k) for k in AUDIT_KEYS] != AUDIT_NUMBERS:
        fails.append("finding (d) audit numbers changed")
    if dd.get("components_beyond_half_ulp_by_graph") != DEEP_BY_GRAPH or sum(DEEP_BY_GRAPH.values()) != 24:
        fails.append("finding (d) deep numerical-zero counts changed")
    if dd.get("deep_numerical_zero_entries") != DEEP_ENTRIES:
        fails.append("finding (d) deep numerical-zero entries changed")
    if sorted(dd.get("eps1_unavailable", {})) != EPS1_NULL:
        fails.append("finding (d) eps^1 unavailability changed")
    with localcontext() as cx:
        cx.prec = PREC
        for n, lst in DEEP_ENTRIES.items():
            for o, comp in lst:
                for ch in CHARTS:
                    compared += 1
                    e = gb[n]["values"][ch][str(o)]
                    if not (e["numerical_zero"] is True and abs(D(e[comp])) <= D(e["u_abs_35d"]) * D(DEEP_BOUND)):
                        fails.append("deep numerical-zero component %s %s eps^%d %s is not a numerical zero within %s u_abs" % (n, ch, o, comp, DEEP_BOUND))
    for g in r["graphs"]:
        compared += 2
        ir = g.get("independent_review", {})
        n = g["display_name"]
        if [ir.get("components_beyond_half_ulp_160d_numerical_zero"), ir.get("components_beyond_half_ulp_160d_nonzero")] != [DEEP_BY_GRAPH.get(n), 0]:
            fails.append("graph %s half-ULP component counts %r" % (n, [ir.get("components_beyond_half_ulp_160d_numerical_zero"), ir.get("components_beyond_half_ulp_160d_nonzero")]))
        if ir.get("eps1_available") is (n in EPS1_NULL) or ir.get("u_abs_shortfalls") != 0 or ir.get("replay_100d_nonzero_mismatches") != 0:
            fails.append("graph %s independent audit record changed" % n)
    e = f.get(FINDING_KEYS[4], {})
    compared += 1
    if [e.get(k) for k in CONTROL_KEYS] != CONTROL_NUMBERS:
        fails.append("finding (e) negative-control counts changed")
    ff = f.get(FINDING_KEYS[5], {})
    compared += 1
    if [ff.get(k) for k in OVERLAP_KEYS] != OVERLAP_NUMBERS:
        fails.append("finding (f) overlap numbers changed")
    pg = f.get(FINDING_KEYS[6], {})
    compared += 1
    if [pg.get(k) for k in PROCESS_KEYS] != PROCESS_NUMBERS:
        fails.append("finding (g) process disclosure changed")
    return fails, compared, {"deep_numerical_zero_components": sum(DEEP_BY_GRAPH.values()), "deep_bound": DEEP_BOUND,
                             "eps1_null": EPS1_NULL, "ibp_slices": TABLE_NUMBERS[0], "exporter_controls": "24/24"}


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
    compared += 2
    if set(pub) != seen or set(prod) != seen:
        fails.append("manifest.json digests name other keys than results.json")
    if prod != PRODUCER_DIGESTS:
        fails.append("producer-layout digests differ from the digests pinned from the producer results file")
    return fails, compared, {"graph_digests": len(pub), "producer_layout_digests": len(prod),
                             "rule": "graph_values_sha256: sha256 of compact sorted ASCII JSON of {values, eps1_beyond_science_orders, vanishing_orders_m8_to_m5}; producer_block_sha256: the same numbers re-assembled as {values (eps^-8..eps^0), eps1_supplementary} under the producer's chart labels, equal graph by graph to the digests pinned in this verifier from the producer results file (exact agreement of every printed string)"}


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
    return fails, compared, {"entries": n, "rule": "Decimal(u_abs) >= Decimal.from_float(float(u_abs)) >= Decimal(u_abs_35d) > 0; sum of printed parts <= u_abs_35d within 4-digit print rounding; u_rel = u_abs_35d/|z| within print rounding; none of the 3 graphs is an algebraic zero",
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
            has1 = g["eps1_beyond_science_orders"] is not None
            for ch in CHARTS:
                known[ch] = {o: g["vanishing_orders_m8_to_m5"][ch][str(o)] for o in VANISHING}
                known[ch].update({o: g["values"][ch][str(o)] for o in SCIENCE})
                if has1:
                    known[ch][1] = g["eps1_beyond_science_orders"][ch]
            targets = VANISHING + SCIENCE + ([1] if has1 else [])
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
                             "target_orders": "eps^-8..eps^1 where available (eps^-8..eps^0 for D3647)",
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


# ---------------------------------------------------------------- overlap guard (no allow-list)
_TREE = {}


def our_components(results, include_zeros=True):
    out = []
    for g in results["graphs"]:
        for ch, o, e in all_entries(g):
            if e["numerical_zero"] and not include_zeros:
                continue
            for comp in ("re", "im"):
                m = sigdigits(e[comp])
                if len(m) >= 15:
                    out.append((g["display_name"], ch, str(o), comp, m))
    return out


def scan_bytes(rel, b, prefixes):
    """Return (matches [...], max digits below the threshold, near count)."""
    run = re.compile(rb"[0-9.]{16,}")
    matches, maxc, near = [], 0, 0
    for m in run.finditer(b):
        t = m.group(0).decode().replace(".", "").lstrip("0")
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
            matches += ["%s:%s:%s:eps^%s:%s:%d digits" % (rel, x[0], x[1], x[2], x[3], best) for x in bl]
        else:
            maxc = max(maxc, best)
            near += 1
    return matches, maxc, near


def tree_files():
    """Files of benchmarks/ and dashboard/ other than this package (in-tree only): {rel: bytes}; None for a standalone copy."""
    bench = Path(os.path.dirname(str(HERE)))
    root = Path(os.path.dirname(str(bench)))
    if bench.name != "benchmarks" or not all((bench / p / "catalogue_entries.json").is_file() for p in FAMILY_PACKAGES):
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
    matches, maxc, near, coll, gz_bad, n = [], 0, 0, 0, 0, 0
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
        u, m, k = scan_bytes(rel, b, prefixes)
        matches += u
        maxc = max(maxc, m)
        near += k
    return {"files_scanned": n, "gzip_unreadable": gz_bad, "matches_above_16_digits": len(matches), "matches": matches[:20],
            "max_common_significant_digits_elsewhere": maxc, "near_coincidences_15_to_16_digits": near, "dashboard_key_collisions": coll}


def c_overlap(ctx):
    fails, compared = [], 0
    r = ctx.json("results.json")
    keys = {(g["key"]["stable_id"], g["key"]["cell"]) for g in r["graphs"]}
    compared += 1
    if keys & {tuple(k) for k in PREVIOUS_KEYS}:
        fails.append("graph-ID overlap: a graph of this package is already published by an M8fe7e9b8b1 package")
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
    compared += 4
    rec = [z.get(k) for k in ("graph_id_overlap", "unexplained_matches_above_16_digits", "max_common_significant_digits_elsewhere",
                              "internal_matches_above_16_digits_between_graphs", "dashboard_key_collisions", "gzip_unreadable")]
    if rec != OVERLAP_NUMBERS:
        fails.append("recorded overlap census %s differs from the pinned census" % rec)
    if z.get("files_scanned", 0) < 6000 or z.get("files_scanned") != CATALOGUE_OVERLAP["files_scanned"]:
        fails.append("recorded overlap census covers too few files")
    if z.get("previously_published_family_keys") != len(PREVIOUS_KEYS) or len(PREVIOUS_KEYS) != 66:
        fails.append("recorded previously published family keys changed")
    if z.get("match_threshold_significant_digits") != NEAR_MAX + 1:
        fails.append("recorded match threshold changed")
    measured = {"previously_published_keys_disjoint": not (keys & {tuple(k) for k in PREVIOUS_KEYS}),
                "previously_published_keys": len(PREVIOUS_KEYS), "internal_matches_above_16_digits": internal,
                "recorded_census": dict(zip(OVERLAP_KEYS, rec))}
    if "v" not in _TREE:
        _TREE["v"] = tree_files()
    tf = _TREE["v"]
    if ctx.extra:
        tree = overlap_scan(r, dict(ctx.extra), keys)
    elif tf is None:
        measured["tree_scan"] = "not available (standalone copy); pinned keys and recorded census checked"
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
    measured["tree_scan"] = dict(tree)
    compared += 3
    if tree["matches_above_16_digits"]:
        fails.append("overlap guard: %d matches above 16 digits, e.g. %s" % (tree["matches_above_16_digits"], tree["matches"][:3]))
    if tree["dashboard_key_collisions"] or tree["gzip_unreadable"]:
        fails.append("overlap guard: %d key collisions, %d unreadable gzip members" % (tree["dashboard_key_collisions"], tree["gzip_unreadable"]))
    if tree["max_common_significant_digits_elsewhere"] > NEAR_MAX:
        fails.append("overlap guard: a number agrees in %d digits" % tree["max_common_significant_digits_elsewhere"])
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
    compared += 1
    if [(n["mode"], n["detected"]) for n in s.get("negative_controls", [])] != [(m, True) for m in INJECTS]:
        fails.append("verification_summary.json negative controls differ from the %d modes of this verifier" % len(INJECTS))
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


def edit_json(files, name, fn):
    d = json.loads(files[name])
    fn(d)
    files[name] = dump(d)
    resign(files)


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


def nonzero_value(files, name, ch="exp|mu=mt", o="0", comp="re"):
    g = graph(json.loads(files["results.json"]), name)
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


def inj_manifest(files):
    files["README.md"] = files["README.md"] + b"\n"


def inj_value(files):
    edit_results(files, lambda r: graph(r, "D607")["values"]["raw|mu=mt"]["0"].__setitem__(
        "re", bump_last_digit(graph(r, "D607")["values"]["raw|mu=mt"]["0"]["re"])), values=False)


def inj_value_resigned(files):
    edit_results(files, lambda r: graph(r, "D321")["values"]["exp|mu=mt"]["-1"].__setitem__(
        "im", bump_last_digit(graph(r, "D321")["values"]["exp|mu=mt"]["-1"]["im"])))


def inj_value_resigned_gg(files):
    edit_results(files, lambda r: graph(r, "D3647")["values"]["exp|mu2=1"]["0"].__setitem__(
        "re", bump_last_digit(graph(r, "D3647")["values"]["exp|mu2=1"]["0"]["re"])))


def inj_u_minus_1ulp(files):
    def f(r):
        e = graph(r, "D3647")["values"]["raw|mu=mt"]["-1"]
        e["u_abs"] = minus_one_ulp(e["u_abs"])
    edit_results(files, f)


def inj_parts_inflated(files):
    def f(r):
        e = graph(r, "D607")["values"]["raw|mu2=1"]["0"]
        e["parts"]["route_AB"] = format(D(e["u_abs_35d"]) * 2, ".3e")
    edit_results(files, f)


def inj_u_rel(files):
    edit_results(files, lambda r: graph(r, "D321")["values"]["raw|mu=mt"]["0"].__setitem__("u_rel", "9.999e-40"))


def inj_zero_floor(files):
    def f(r):
        e = first_zero(r)
        e["re"] = format(D(e["u_abs_35d"]) * 2, ".45e")
    edit_results(files, f)


def inj_zero_flag(files):
    edit_results(files, lambda r: first_zero(r).__setitem__("numerical_zero", False))


def inj_zero_flag_set(files):
    def f(r):
        e = graph(r, "D607")["values"]["exp|mu=mt"]["0"]
        e["numerical_zero"] = True
        e["u_rel"] = None
    edit_results(files, f)


def inj_deep_zero_bound(files):
    def f(r):
        e = graph(r, "D321")["values"]["exp|mu2=1"]["-2"]
        e["re"] = format(D(e["u_abs_35d"]) / 2, ".45e")
    edit_results(files, f)


def inj_deep_zero_gg(files):
    def f(r):
        e = graph(r, "D3647")["values"]["raw|mu=mt"]["-2"]
        e["im"] = format(D(e["u_abs_35d"]) / 3, ".45e")
    edit_results(files, f)


def inj_transport(files):
    edit_results(files, lambda r: shift(graph(r, "D607")["values"]["exp|mu2=1"]["0"], "im", 50))


def inj_transport_eps1(files):
    edit_results(files, lambda r: shift(graph(r, "D321")["eps1_beyond_science_orders"]["raw|mu2=1"], "re", 50))


def inj_transport_gg(files):
    edit_results(files, lambda r: shift(graph(r, "D3647")["values"]["raw|mu=mt"]["-1"], "re", 50))


def inj_missing_graph(files):
    edit_results(files, lambda r: r["graphs"].pop())


def inj_duplicate_graph(files):
    edit_results(files, lambda r: r["graphs"].__setitem__(-1, json.loads(json.dumps(r["graphs"][0]))))


def inj_cell_swap(files):
    edit_results(files, lambda r: graph(r, "D321")["key"].__setitem__("cell", "gg-two_loop_born-0"))


def inj_graph_id_overlap(files):
    def f(r):
        g = graph(r, "D3647")
        g["key"]["stable_id"], g["key"]["cell"] = PREVIOUS_KEYS[0][0], PREVIOUS_KEYS[0][1]
    edit_results(files, f)


def inj_internal_duplicate_value(files):
    def f(r):
        src = graph(r, "D607")["values"]["raw|mu=mt"]["0"]
        graph(r, "D321")["values"]["raw|mu=mt"]["0"]["re"] = src["re"]
    edit_results(files, f)


def inj_cross_id_copy(files):
    v = nonzero_value(files, "D607", "exp|mu=mt", "-2", "re")
    return {"benchmarks/zz-injected-other-package/results.json": json.dumps(
        {"graphs": [{"display_name": "D9999", "values": {"exp|mu=mt": {"-2": {"re": v, "im": "0"}}}}]}).encode()}


def inj_cross_id_copy_gz(files):
    v = nonzero_value(files, "D3647", "raw|mu2=1", "-1", "im")
    return {"benchmarks/zz-injected-other-package/fixtures/values.json.gz": gzip.compress(("[\"%s\"]" % v).encode())}


def inj_cross_id_copy_dashboard(files):
    v = nonzero_value(files, "D321", "raw|mu=mt", "0", "im")
    return {"dashboard/zz-injected.json": ("{\"x\": \"%s\"}" % v).encode()}


def inj_cross_id_copy_negated(files):
    v = nonzero_value(files, "D3647", "exp|mu=mt", "0", "re")
    neg = v[1:] if v.startswith("-") else "-" + v
    return {"benchmarks/zz-injected-sign/results.json": ("[\"%s\"]" % neg).encode()}


def inj_cross_id_copy_short(files):
    """A 17-significant-digit (binary64-style, zero padded) print of a D607 component."""
    v = nonzero_value(files, "D607", "raw|mu=mt", "-1", "re")
    mant, ex = v.lstrip("-").split("e")
    digits = mant.replace(".", "")[:17]
    return {"benchmarks/zz-injected-short/results.json": ("[\"%s.%s000000e%s\"]" % (digits[0], digits[1:], ex)).encode()}


def inj_cross_id_eps1(files):
    r = json.loads(files["results.json"])
    v = graph(r, "D321")["eps1_beyond_science_orders"]["exp|mu=mt"]["re"]
    return {"benchmarks/zz-injected-eps1/data.txt": v.encode()}


def inj_cross_id_near_17(files):
    v = nonzero_value(files, "D321", "exp|mu=mt", "-1", "im")
    mant, ex = v.lstrip("-").split("e")
    digits = mant.replace(".", "")
    alt = digits[:17] + ("1" if digits[17] != "1" else "2") + digits[18:]
    return {"benchmarks/zz-injected-near/results.json": ("[\"%s.%se%s\"]" % (alt[0], alt[1:], ex)).encode()}


def inj_key_collision(files):
    k = STABLE_IDS["D607"]
    return {"benchmarks/zz-injected-moves/catalogue_entries.json": json.dumps({"dashboard_moves": {"graphs": [{"stable_id": k[0], "cell": k[1]}]}}).encode()}


def inj_unexplained_census(files):
    edit_results(files, lambda r: r["zero_overlap"].__setitem__("unexplained_matches_above_16_digits", 1))


def inj_near_max(files):
    edit_results(files, lambda r: r["zero_overlap"].__setitem__("max_common_significant_digits_elsewhere", 17))


def inj_graph_id_census(files):
    edit_results(files, lambda r: r["zero_overlap"].__setitem__("graph_id_overlap", 1))


def inj_files_scanned(files):
    edit_results(files, lambda r: r["zero_overlap"].__setitem__("files_scanned", 3960))


def inj_missing_label(files):
    edit_results(files, lambda r: r.__setitem__("standing_labels", r["standing_labels"][:-1]))


def inj_standing_label_altered(files):
    edit_results(files, lambda r: r["standing_labels"].__setitem__(6, r["standing_labels"][6].replace("24 deep", "20 deep")))


def inj_graph_label(files):
    def f(r):
        r["graphs"][1]["labels"] = r["graphs"][1]["labels"][1:]
    edit_results(files, f)


def inj_additional_dropped(files):
    edit_results(files, lambda r: graph(r, "D3647").__setitem__("additional_labels", graph(r, "D3647")["additional_labels"][:-1]))


def inj_additional_altered(files):
    def f(r):
        g = graph(r, "D3647")
        g["additional_labels"][2] = g["additional_labels"][2].replace("null/unavailable", "available")
    edit_results(files, f)


def inj_readme_label(files):
    edit_readme(files, STANDING_LABELS[5], "(label removed)")


def inj_readme_note(files):
    edit_readme(files, STANDING_NOTES[2], "(note removed)")


def inj_readme_additional(files):
    edit_readme(files, ADDITIONAL_LABELS["D321"][3], "(label removed)", after="#### D321")


def inj_readme_scope(files):
    files["README.md"] = files["README.md"].replace(SCOPE_NOTE.encode("utf-8"), b"(scope note removed)")
    resign(files)


def inj_readme_review_failed(files):
    edit_readme(files, REVIEW_FAILED[1], "(item removed)")


def inj_readme_producer_failed(files):
    edit_readme(files, PRODUCER_FAILED[0], "(item removed)")


def inj_readme_failed_section_moved(files):
    t = files["README.md"].decode("utf-8")
    t = t.replace("## failed_or_unmet_first\n", "### failed_or_unmet_first\n", 1)
    files["README.md"] = t.encode("utf-8")
    resign(files)


def inj_catalogue_labels(files):
    edit_json(files, "catalogue_entries.json", lambda c: c["labels"]["additional_labels_by_graph"]["D607"].pop())


def inj_catalogue_failed(files):
    edit_json(files, "catalogue_entries.json", lambda c: c["labels"].pop("producer_failed_or_unmet_first"))


def inj_catalogue_overlap(files):
    edit_json(files, "catalogue_entries.json", lambda c: c["labels"]["cross_id_overlap"].__setitem__("unexplained_matches_above_16_digits", 2))


def inj_review_failed(files):
    edit_results(files, lambda r: r["review_failed_or_unmet_first"].pop(0))


def inj_producer_failed(files):
    edit_results(files, lambda r: r["producer_failed_or_unmet_first"].pop())


def inj_producer_results_failed(files):
    edit_results(files, lambda r: r["producer_results_failed_or_unmet_first"].pop())


def inj_top_failed(files):
    edit_results(files, lambda r: r["failed_or_unmet_first"].pop(2))


def inj_credit(files):
    files["README.md"] = files["README.md"].replace(REVIEWER.encode(), b"another reviewer")
    resign(files)


def inj_reviewer_credit(files):
    edit_results(files, lambda r: r.__setitem__("reviewer_model", "unknown"))


def inj_producer_credit(files):
    edit_results(files, lambda r: r.__setitem__("producer_model", "unknown"))


def inj_verdict(files):
    edit_results(files, lambda r: r.__setitem__("verdict", "PASS"))


def inj_authorization(files):
    edit_results(files, lambda r: r.__setitem__("release_authorization", r["release_authorization"].replace("0 withhold", "1 withhold")))


def inj_rule(files):
    edit_results(files, lambda r: r.__setitem__("label_rule", r["label_rule"].replace("all 9", "all 8")))


def inj_bank_dropped(files):
    edit_results(files, lambda r: r.__setitem__("master_bank_certification", {}))


def inj_disposition(files):
    edit_results(files, lambda r: graph(r, "D321").__setitem__("disposition", "release"))


def inj_graph_chart(files):
    edit_results(files, lambda r: graph(r, "D607").__setitem__("integral_chart", "FamHeavy"))


def inj_graph_top(files):
    edit_results(files, lambda r: graph(r, "D321")["five_line_masks"].pop())


def inj_eps_m5(files):
    def f(r):
        e = graph(r, "D3647")["vanishing_orders_m8_to_m5"]["raw|mu=mt"]["-5"]
        e["re"] = format(D(e["u_abs_35d"]) * 3, ".45e")
    edit_results(files, f)


def inj_science_order_missing(files):
    edit_results(files, lambda r: graph(r, "D321")["values"]["exp|mu=mt"].pop("-4"))


def inj_eps1_fabricated(files):
    edit_results(files, lambda r: graph(r, "D3647").__setitem__("eps1_beyond_science_orders", json.loads(json.dumps(graph(r, "D321")["eps1_beyond_science_orders"]))))


def inj_eps1_dropped(files):
    edit_results(files, lambda r: graph(r, "D607").__setitem__("eps1_beyond_science_orders", None))


def inj_eps1_note(files):
    edit_results(files, lambda r: graph(r, "D3647").__setitem__("eps1_note", None))


def inj_schema(files):
    edit_results(files, lambda r: r.__setitem__("schema", PREFIX + "/results/v0"))


def inj_finding(files):
    edit_results(files, lambda r: r["findings"].pop(FINDING_KEYS[3]))


def inj_bank_numbers(files):
    edit_results(files, lambda r: r["findings"][FINDING_KEYS[1]].__setitem__("ode_shortfalls_unpadded_10x", 1))


def inj_shared_bank(files):
    edit_results(files, lambda r: r["findings"][FINDING_KEYS[0]]["shared_bank"].__setitem__("coeff_and_exps_verbatim_matches", 98))


def inj_ibp_slices(files):
    edit_results(files, lambda r: r["findings"][FINDING_KEYS[2]]["ibp_slices_per_graph"].__setitem__("D321", 4))


def inj_single_exporter(files):
    edit_results(files, lambda r: r["findings"][FINDING_KEYS[2]]["exporter"].__setitem__("single_numerator_implementation", False))


def inj_exporter_controls(files):
    edit_results(files, lambda r: graph(r, "D3647")["exporter_numerator_checks"].__setitem__("negative_controls_detected", 7))


def inj_c2_changed(files):
    edit_results(files, lambda r: graph(r, "D3647")["exporter_numerator_checks"].__setitem__("C2_max_scaled_error", 1.1e-14))


def inj_deep_count(files):
    edit_results(files, lambda r: graph(r, "D321")["independent_review"].__setitem__("components_beyond_half_ulp_160d_numerical_zero", 0))


def inj_deep_finding(files):
    edit_results(files, lambda r: r["findings"][FINDING_KEYS[3]]["components_beyond_half_ulp_by_graph"].__setitem__("D3647", 12))


def inj_audit_numbers(files):
    edit_results(files, lambda r: r["findings"][FINDING_KEYS[3]].__setitem__("components_gt_half_ulp_160d_nonzero", 1))


def inj_control_count(files):
    edit_results(files, lambda r: r["findings"][FINDING_KEYS[4]].__setitem__("reviewer_controls_fired", 4))


def inj_overlap_finding(files):
    edit_results(files, lambda r: r["findings"][FINDING_KEYS[5]].__setitem__("max_common_significant_digits_elsewhere", 18))


def inj_scope(files):
    edit_results(files, lambda r: r["findings"][FINDING_KEYS[0]].__setitem__("famid_5line_public_after", 9))


def inj_process(files):
    edit_results(files, lambda r: r["findings"][FINDING_KEYS[6]].__setitem__("remote_runs", 1))


def inj_counts(files):
    edit_json(files, "identity.json", lambda d: d["dashboard_counts"]["after"].__setitem__("total_complete", 2466))


def inj_pending(files):
    edit_json(files, "identity.json", lambda d: d["pending_moves_of_previous_packages"].pop())


def inj_family_census(files):
    edit_json(files, "identity.json", lambda d: d["family_census"].__setitem__("public_after", 75))


def inj_dashboard_move(files):
    edit_json(files, "catalogue_entries.json", lambda c: c["dashboard_moves"]["graphs"][0].__setitem__("to", "complete"))


def inj_hygiene_tag(files):
    edit_readme(files, "Independent reviewer: **Gemini 4 Neon**", "Independent reviewer: **Gemini 4 Neon** (neon" "-v43)")


def inj_hygiene_alias(files):
    edit_readme(files, "## Overlap audit", "## Overlap audit (see B" "2/out)")


def inj_hygiene_path(files):
    edit_results(files, lambda r: r.__setitem__("point", r["point"] + " (see /" "home/x)"))


def inj_hygiene_scheme(files):
    edit_results(files, lambda r: r.__setitem__("quantity", r["quantity"] + " (H" "V)"))


def inj_hygiene_release_dir(files):
    edit_results(files, lambda r: r.__setitem__("orders", r["orders"] + " (see release-" "worktrees)"))


def inj_hygiene_coauthor(files):
    edit_readme(files, "## Verification", "Co-" "Authored-By: someone\n\n## Verification")


def inj_input_pin(files):
    man = json.loads(files["manifest.json"])
    k = sorted(man["inputs_sha256"])[0]
    man["inputs_sha256"][k] = "0" * 64
    files["manifest.json"] = dump(man)
    if "MANIFEST.sha256" in files:
        files["MANIFEST.sha256"] = "".join("%s  %s\n" % (sha(files[p]), p) for p in sorted(FILES)).encode()


INJECTS = {
    "manifest_tamper": (inj_manifest, "README.md changed without re-pinning"),
    "value_tamper": (inj_value, "last digit of one D607 Re changed, MANIFEST re-pinned, value digests not"),
    "value_tamper_resigned": (inj_value_resigned, "last digit of one D321 Im changed and every digest re-pinned (producer digests pinned in the verifier)"),
    "value_tamper_resigned_gg": (inj_value_resigned_gg, "last digit of one D3647 Re changed and every digest re-pinned"),
    "u_abs_minus_1ulp": (inj_u_minus_1ulp, "printed u_abs of D3647 raw|mu=mt eps^-1 lowered by one unit in the last place"),
    "allowance_parts_inflated": (inj_parts_inflated, "one allowance part of D607 set to twice u_abs_35d"),
    "u_rel_altered": (inj_u_rel, "u_rel of D321 raw|mu=mt eps^0 replaced"),
    "zero_floor_breach": (inj_zero_floor, "numerical zero moved to twice its allowance"),
    "zero_flag_flip": (inj_zero_flag, "numerical_zero flag cleared on a numerical zero"),
    "zero_flag_set": (inj_zero_flag_set, "numerical_zero flag set on the nonzero D607 exp|mu=mt eps^0 entry"),
    "deep_zero_bound_breach": (inj_deep_zero_bound, "disclosed deep numerical zero D321 exp|mu2=1 eps^-2 Re set to half its allowance"),
    "deep_zero_bound_breach_gg": (inj_deep_zero_gg, "disclosed deep numerical zero D3647 raw|mu=mt eps^-2 Im set to a third of its allowance"),
    "chart_transport_break": (inj_transport, "D607 exp|mu2=1 eps^0 Im shifted by 50 u_abs, all digests re-pinned"),
    "eps1_transport_break": (inj_transport_eps1, "D321 raw|mu2=1 eps^1 Re shifted by 50 u_abs"),
    "gg_transport_break": (inj_transport_gg, "D3647 raw|mu=mt eps^-1 Re shifted by 50 u_abs"),
    "missing_graph": (inj_missing_graph, "last graph removed"),
    "duplicate_graph": (inj_duplicate_graph, "last graph replaced by a copy of the first"),
    "cell_count_swap": (inj_cell_swap, "D321 relabelled as gg"),
    "graph_id_overlap": (inj_graph_id_overlap, "D3647 rekeyed to a graph already published by an M8fe7e9b8b1 package"),
    "internal_duplicate_value": (inj_internal_duplicate_value, "D321 raw|mu=mt eps^0 Re replaced by the D607 value"),
    "cross_id_copy": (inj_cross_id_copy, "a D607 value printed by another (virtual) package"),
    "cross_id_copy_gzip": (inj_cross_id_copy_gz, "a D3647 value hidden in a gzip fixture"),
    "cross_id_copy_dashboard": (inj_cross_id_copy_dashboard, "a D321 value printed in a (virtual) dashboard file"),
    "cross_id_copy_negated": (inj_cross_id_copy_negated, "a D3647 value printed with the opposite sign by another package"),
    "cross_id_copy_17_digit_print": (inj_cross_id_copy_short, "a zero-padded 17-significant-digit print of a D607 value"),
    "cross_id_copy_eps1": (inj_cross_id_eps1, "a D321 supplementary eps^1 value printed in a plain-text file"),
    "cross_id_near_match_17_digits": (inj_cross_id_near_17, "a number agreeing with a D321 component in 17 significant digits"),
    "dashboard_key_collision": (inj_key_collision, "another package's dashboard moves name the key of D607"),
    "unexplained_census_altered": (inj_unexplained_census, "recorded matches above 16 digits set to 1"),
    "near_threshold_altered": (inj_near_max, "recorded maximum agreement set to 17 digits"),
    "graph_id_census_altered": (inj_graph_id_census, "recorded graph-ID overlap set to 1"),
    "files_scanned_altered": (inj_files_scanned, "recorded scan reduced to the benchmarks/ directory"),
    "missing_standing_label": (inj_missing_label, "ninth standing label removed from results.json"),
    "standing_label_altered": (inj_standing_label_altered, "deep numerical-zero standing label changed from 24 to 20"),
    "graph_label_dropped": (inj_graph_label, "D321 drops its first standing label"),
    "additional_label_dropped": (inj_additional_dropped, "D3647 drops its overlap label"),
    "additional_label_altered": (inj_additional_altered, "D3647 eps^1 label changed from null/unavailable to available"),
    "readme_label_missing": (inj_readme_label, "single numerator exporter standing label removed from README.md"),
    "readme_standing_note_missing": (inj_readme_note, "deep numerical-zero standing note removed from README.md"),
    "readme_additional_label_missing": (inj_readme_additional, "deep numerical-zero label removed from the README section of D321"),
    "readme_scope_note_missing": (inj_readme_scope, "scope note removed from README.md"),
    "readme_review_failed_missing": (inj_readme_review_failed, "eps^1 finding removed from the README failed_or_unmet_first list"),
    "readme_producer_failed_missing": (inj_readme_producer_failed, "first producer failed_or_unmet_first item removed from README.md"),
    "readme_failed_section_demoted": (inj_readme_failed_section_moved, "README failed_or_unmet_first section no longer the first section"),
    "catalogue_labels_altered": (inj_catalogue_labels, "one D607 label removed from catalogue_entries.json"),
    "catalogue_failed_list_dropped": (inj_catalogue_failed, "producer failed_or_unmet_first removed from catalogue_entries.json"),
    "catalogue_overlap_altered": (inj_catalogue_overlap, "catalogue_entries.json overlap record claims 2 matches"),
    "review_failed_list_altered": (inj_review_failed, "first review failed_or_unmet_first item removed"),
    "producer_failed_list_altered": (inj_producer_failed, "last producer failed_or_unmet_first item removed"),
    "producer_results_failed_altered": (inj_producer_results_failed, "eps^1 item removed from the producer results failed_or_unmet_first"),
    "top_failed_list_altered": (inj_top_failed, "one item removed from the top-level failed_or_unmet_first"),
    "reviewer_credit_missing": (inj_credit, "reviewer credit removed from README.md"),
    "reviewer_credit_changed": (inj_reviewer_credit, "reviewer credit changed in results.json"),
    "producer_credit_changed": (inj_producer_credit, "producer credit changed in results.json"),
    "verdict_changed": (inj_verdict, "verdict changed to PASS in results.json"),
    "authorization_altered": (inj_authorization, "authorization claims a withheld graph"),
    "label_rule_altered": (inj_rule, "label rule claims 8 standing labels"),
    "bank_certification_dropped": (inj_bank_dropped, "master bank certification removed"),
    "disposition_altered": (inj_disposition, "D321 disposition changed to plain release"),
    "graph_chart_changed": (inj_graph_chart, "D607 integral chart changed from FamId to FamHeavy"),
    "graph_top_changed": (inj_graph_top, "one 5-line mask of D321 removed"),
    "eps_m5_breach": (inj_eps_m5, "eps^-5 Re of D3647 set to three times its allowance"),
    "science_order_missing": (inj_science_order_missing, "eps^-4 removed from one chart of D321"),
    "eps1_fabricated": (inj_eps1_fabricated, "D3647 given a supplementary eps^1 (copied from D321) although it is unavailable"),
    "eps1_dropped": (inj_eps1_dropped, "D607 supplementary eps^1 set to null"),
    "eps1_note_dropped": (inj_eps1_note, "D3647 eps1_note removed"),
    "bad_schema": (inj_schema, "results.json schema version changed"),
    "finding_dropped": (inj_finding, "finding (d) removed from results.json"),
    "bank_shortfall_altered": (inj_bank_numbers, "finding (b) ODE shortfalls set to 1"),
    "shared_bank_altered": (inj_shared_bank, "finding (a) verbatim shared masters set to 98"),
    "ibp_slices_altered": (inj_ibp_slices, "finding (c) claims 4 IBP slices for D321"),
    "single_exporter_disclosure_altered": (inj_single_exporter, "finding (c) single-implementation disclosure cleared"),
    "exporter_controls_altered": (inj_exporter_controls, "D3647 exporter controls claimed 7 detected"),
    "c2_value_changed": (inj_c2_changed, "D3647 exporter C2 value rounded to 1.1e-14"),
    "deep_zero_count_altered": (inj_deep_count, "D321 deep numerical-zero count set to 0"),
    "deep_zero_finding_altered": (inj_deep_finding, "finding (d) D3647 deep numerical-zero count set to 12"),
    "audit_numbers_altered": (inj_audit_numbers, "finding (d) claims a nonzero component beyond half a ULP"),
    "control_count_altered": (inj_control_count, "finding (e) claims 4 reviewer controls fired"),
    "overlap_finding_altered": (inj_overlap_finding, "finding (f) maximum agreement set to 18 digits"),
    "scope_altered": (inj_scope, "finding (a) claims 9 FamId 5-line graphs public"),
    "process_disclosure_altered": (inj_process, "finding (g) claims a remote run"),
    "recount_altered": (inj_counts, "identity.json post-release total changed to 2,466"),
    "pending_move_dropped": (inj_pending, "one pending package removed from identity.json"),
    "family_census_altered": (inj_family_census, "identity.json family public count changed to 75"),
    "dashboard_move_altered": (inj_dashboard_move, "catalogue dashboard move target changed"),
    "internal_tag_leak": (inj_hygiene_tag, "internal reviewer task tag inserted into README.md"),
    "internal_alias_leak": (inj_hygiene_alias, "internal producer directory alias inserted into README.md"),
    "local_path_leak": (inj_hygiene_path, "local filesystem path inserted into results.json"),
    "bare_scheme_tag_leak": (inj_hygiene_scheme, "bare upper-case scheme abbreviation inserted into results.json"),
    "staging_directory_leak": (inj_hygiene_release_dir, "internal staging directory name inserted into results.json"),
    "coauthor_trailer_leak": (inj_hygiene_coauthor, "co-author trailer inserted into README.md"),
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
        "failed_or_unmet_first": REVIEW_FAILED + PRODUCER_FAILED,
        "verifier": "verify.py (Python 3 standard library only, offline, writes nothing unless --write-summary; optional mpmath cross-check)",
        "scope": "3 n_l^0 graphs (2 qqbar-two_loop_born-0: D607, D321; 1 gg-two_loop_born-0: D3647) of family M8fe7e9b8b1 in the FamId chart on 5-line masters, archived 500 GeV point, key (stable_id, cell), 4 charts x eps^-4..eps^0 (60 science entries) + eps^-8..eps^-5 (48) + eps^1 (8, supplementary; null for D3647)",
        "producer_model": PRODUCER,
        "reviewer_model": REVIEWER,
        "verdict": VERDICT,
        "authorization": AUTHORIZATION,
        "master_bank_certification": BANK,
        "dispositions": {"release-with-label": N_GRAPHS, "release": 0, "withhold": 0},
        "post_dashboard_counts": [COUNTS["after"]["total_complete"], COUNTS["after"]["total_graphs"]],
        "standing_labels": STANDING_LABELS,
        "standing_notes": STANDING_NOTES,
        "label_rule": LABEL_RULE,
        "additional_labels_by_graph": ADDITIONAL_LABELS,
        "review_failed_or_unmet_first": REVIEW_FAILED,
        "producer_failed_or_unmet_first": PRODUCER_FAILED,
        "producer_results_failed_or_unmet_first": PRODUCER_RESULTS_FAILED,
        "scope_note": SCOPE_NOTE,
        "cross_id_overlap": CATALOGUE_OVERLAP,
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
                print("INJECT %-36s %s  caught by: %s" % (nc["mode"], "DETECTED (FAIL as required)" if ok else "NOT DETECTED",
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
    print("ALL CHECKS PASSED: 3 graphs (2 qqbar + 1 gg; FamId on 5-line masters), 9 standing labels + standing notes + per-graph labels + 3 failed_or_unmet_first lists, overlap guard (no allow-list), %d negative controls detected" % len(ncs))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
