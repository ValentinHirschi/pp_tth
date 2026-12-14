#!/usr/bin/env python3
"""Offline verifier for benchmarks/m8fe7e9b8b1-batchB1-5line-6graphs (Python 3 standard library only;
an optional mpmath cross-check runs when mpmath happens to be importable and is skipped otherwise).

usage:
  python3 -B verify.py                 verify the package (exit 0 on success, 1 on any failure)
  python3 -B verify.py --inject MODE   apply one negative control in memory; the run must FAIL (exit 1)
  python3 -B verify.py --inject all    run every negative control; exit 0 only if every one is detected
  python3 -B verify.py --list-injects  list the negative-control modes
  python3 -B verify.py --write-summary write verification_summary.json (release steward only)

Nothing is written except by --write-summary. The package directory may be read-only. When the package
sits inside the repository's benchmarks/ directory, the overlap guard also scans every other file under
benchmarks/ and dashboard/ (gzip members included); only the 4 reviewed allow-list entries (D2743 Re(eps^-2)
vs the published D0369/D0370 Re(eps^-2), an exact UV double-pole identity) may match above 16 digits. A
standalone copy checks the pinned keys, the allow-list and the recorded census instead.
"""
import gzip
import hashlib
import json
import os
import re
import sys
from fractions import Fraction
from decimal import Decimal as D, localcontext, getcontext
from pathlib import Path

HERE = Path(os.path.dirname(os.path.abspath(__file__)))
PACKAGE = "benchmarks/m8fe7e9b8b1-batchB1-5line-6graphs"
PREFIX = "m8fe7e9b8b1-batchB1-5line-6graphs"
# published M8fe7e9b8b1 packages; their presence marks an in-tree run
FAMILY_PACKAGES = ["m8fe7e9b8b1-batchA-22graphs", "m8fe7e9b8b1-batchA-final9-famid", "m8fe7e9b8b1-batchA-crossed17", "m8fe7e9b8b1-batchA-crossed-final18",
                   "m8fe7e9b8b1-batchB2-5line-3graphs"]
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
CELLS = {"gg-two_loop_born-0": 3, "qqbar-two_loop_born-0": 3}
ORDER = ["D348", "D570", "D667", "D2743", "D5070", "D5143"]
N_GRAPHS = 6
FAMILY = "M8fe7e9b8b1"
CHART = "FamId"
PRODUCER = "Claude Opus 5.5"
REVIEWER = "Gemini 4 Neon"
VERDICT = "PASS-WITH-FINDINGS"
BANK = {"FamId 5-line bank (99 masters)": "certified-with-label", "bnd8x sector-205 boundary wrapper": "MATHEMATICALLY_VERIFIED_EXACT"}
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
 'FamId chart. No amplitude, cell sum, or Batch B completion claim (certifies 6 of 15 open FamId 5-line targets: 3/5 qqbar [D348, D570, D667] + 3/10 '
 'gg [D2743, D5070, D5143]; 9 unharvested targets remain out of scope).',
 'Archived 500 GeV phase-space point only with m_t = binary64(173.3) GeV. Bare, unaveraged signed complex twice Born interference (2 '
 'sum_{spins,colours} B^* M_G) in inverse square GeV with unit couplings (g_s = y_t = 1).',
 'Four chart conventions: raw|mu=mt, exp|mu=mt (exponential e^{eps gamma_E}-per-loop measure at mu=m_t), raw|mu2=1 (mu^2 = 1 GeV^2), and exp|mu2=1. '
 'Science orders are eps^-4..eps^0; eps^-8..-5 verify vanishing high poles; eps^1 is supplementary (available for D570 only; explicitly '
 'null/unavailable for D2743, D348, D5070, D5143, D667 because batch A <=4-line masters end at eps^2 while R_r(eps) has pole order >= 2).',
 'Empirical absolute allowances u_abs include 10x the master aliasing estimate plus |route A - B| (N=40 vs N=20 circle), master serialization '
 '(1e-60), half-ULP of 46-digit prints, and |Decimal - mpmath|, and exclude upstream binary64 kinematic rounding. Printed digits beyond stated u_abs '
 'carry no precision claim. None of the 6 graphs is an algebraic zero.',
 'All 99 masters in the pinned master bank masters_m8fe7_5line_hp.json (87 batch A <=4-line verbatim + 12 new across B220, B205r, B227r: 1 3-line '
 'massive sunset i=95 + 11 5-line masters) are independently certified: 20 unpruned clean-room A5 slices (6,256 comparisons, 0 mismatches), exact '
 'algebraic PARI/GP 2.17.3 + pure-Python Q(eps)[eta] rowlcm divisibility and minimality (115 rows / 1,175 entries, 0 failures), first-principles '
 'mathematical proof of bnd8x in sector 205 (160.35-160.88d direct k=4 match), and clean-room 704-bit C/MPFR ODE verification (96.45-120.06d '
 'agreement across all 12 new masters; dual-contour N1 vs N2 >= 181.64d; true -i0 branch flips verified on B220 and B205).',
 "Master i=106 (sector 227) decay-line aliasing-estimator note: on exact-zero components at ~1e-120 (eps^-4, eps^-3, Im eps^-2), producer's N=40 "
 'decay-line 1x estimate (1.0e-121..1.17e-121) is slightly tighter than the actual N=40 residual in A_40 (1.12e-120 = 9.56x at eps^-4 [inside 10x]; '
 '1.15e-120 = 11.48x at Im eps^-2 = 1.15x of 10x); all nonzero orders agree to 100.82-103.64d (<= 0.022 of 1x) and propagated graph allowances '
 '(|A-B| = 1.41e-60, D570 u_abs ~ 1e-45) are unaffected by > 60 orders of magnitude.',
 'Single-implementation numerator exporter disclosure: fresh independent single-graph exporter reruns on D667 (qqbar) and D5143 (gg) reproduced '
 "bit-for-bit identical exact rational numerator requests with C1 = 0 and C2 <= 2.330e-14 <= 1e-13, but execute the repository's single numerator "
 'exporter binary (no independent second numerator codebase exists). All 4 reduction tables / 6 graphs (16 unpruned clean-room C++17 GF(p) slices, '
 '672 master-coefficient comparisons) verified with 0 mismatches.',
 'At 160 decimal digits, 60 deep numerical-zero components across 5 graphs (D2743, D348, D5070, D5143, D667: 12 each = 8 on numerical_zero=true '
 'eps^-4/-3 Re + 4 on purely-real eps^-2 Im; 0 on D570) exceed 0.5 ULP relative to producer 100-digit prints; all 60 satisfy |component|/u_abs <= '
 '1.297e-28 and |diff|/u_abs <= 6.267e-51, 0 genuinely nonzero components exceed 0.5 ULP, and exact 100-digit replay reproduces all nonzero printed '
 'strings verbatim (0 mismatches).',
 'Amended cross-ID and graph-ID overlap disclosure (supersedes prior standing label 9): 0 previously published graph-ID overlaps across 66 '
 'previously published M8fe7e9b8b1 stable IDs (0 dashboard catalogue collisions; all 6 Batch B1 graphs have status not_started in '
 'dashboard/data.json), 0 internal cross-graph matches >= 17 digits among the 6 Batch B1 graphs, and exactly 4 algebraically proven, allow-listed '
 'cross-ID >= 17-digit value matches (D2743 Re(eps^-2) vs opposite-sign published D0369 and D0370 Re(eps^-2) in '
 'benchmarks/gg-nl1-443-finite-remainder/results.json, exp|mu2=1 and exp|mu=mt; 17th digit is zero-padding of a 16-digit binary64 print) across '
 '3,973 live (3,960 git-tracked) files in benchmarks/ (1,139 .gz archives expanded, 0 unreadable); 0 unexplained matches > 16 digits anywhere (max '
 'common significant digits elsewhere = 16; stable IDs appear only in non-value census/routing fixtures).']
STANDING_NOTES = ['Batch B2 note: the review records list D607, D321 and D3647 among the targets not harvested by batch B1; these 3 graphs were since released in '
 'benchmarks/m8fe7e9b8b1-batchB2-5line-3graphs (on a 110-master bank that carries the 99 batch B1 masters verbatim). Together the two packages cover '
 '5 / 5 = 100.0% of the FamId 5-line qqbar targets (D348, D570, D667, D607, D321) and 9 / 15 of the FamId 5-line targets (gg D2743, D5070, D5143, '
 'D3647 of 10); 0 graph-ID overlap between the two packages.',
 'Amended labels: the overlap addendum of the independent certification supersedes standing label 9 and the routing-fixture label of D2743 of the '
 'original certification release record, and amends the rule and the authorization (4-entry allow-list); the superseded texts are recorded in '
 'results.json under superseded_labels and are not in force.',
 'UV double-pole identity (allow-listed cross-ID match): D2743 (gg-two_loop_born-0, n_l^0) and the published n_l^1 graphs D0369 and D0370 '
 '(gg-two_loop_born-1, benchmarks/gg-nl1-443-finite-remainder) share the s-channel Born host T_s^(tbar). Their leading poles are fixed by single '
 'nested logarithmic UV subdivergences: Re(eps^-2)(D2743) = (1/2) xi (3+xi) C_F (C_F - C_A/2) I_s/(16 pi^2)^2 = -(4/9) I_s/(16 pi^2)^2 and '
 'Re(eps^-2)(D0369) = Re(eps^-2)(D0370) = (2/3) xi C_F T_F I_s/(16 pi^2)^2 = +(4/9) I_s/(16 pi^2)^2, so Re(eps^-2)(D2743) / Re(eps^-2)(D0369, D0370) '
 '= -3(3+xi)/(4 N_c) = -1 at N_c = 3, xi = 1 (T_F = 1/2), identically in all 4 charts because eps^-2 is the leading nonzero pole. The two are '
 'distinct physical graphs (n_l^0 with 6 massive-top/gluon loop propagators vs n_l^1 with 4 massless loop propagators) whose eps^-1 and eps^0 '
 'coefficients differ sharply (exp|mu=mt Re ratios 0.0627 at eps^-1 and 0.2769 at eps^0). The published D0369/D0370 value '
 '1.057585767849859000000000000000000e-8 is a 16-digit binary64 print zero-padded to 34 digits; it agrees with '
 '-1.057585767849859059887921268858567840839699812e-8 of D2743 in 17 characters (16 meaningful digits plus one padding zero). Exactly these 4 '
 'entries of benchmarks/gg-nl1-443-finite-remainder/results.json (D0369 and D0370, charts exp|mu2=1 and exp|mu=mt) form the reviewed allow-list; 0 '
 'other matches above 16 digits exist anywhere in the tracked repository.',
 'Supplementary eps^1 is unavailable (eps1_beyond_science_orders = null, with eps1_note) for 5 of the 6 graphs (D348, D667, D2743, D5070, D5143): '
 'their reduction coefficients need the batch A <=4-line masters 1, 3, 4 and 28 at eps^3 while the bank ends at eps^2. D570 carries eps^1 in all 4 '
 'charts. The science orders eps^-4..eps^0 and the vanishing orders eps^-8..eps^-5 are complete for all 6 graphs.',
 'Deep numerical-zero ULP note: 60 components (12 each on D348, D667, D2743, D5070 and D5143: the real eps^-4 and eps^-3 coefficients and the '
 'imaginary eps^-2 coefficient in all 4 charts; 0 on D570) shift by more than 0.5 printed ULP between the 160-digit recomputation and the 100-digit '
 'producer prints. All 60 satisfy |component| / u_abs <= 1.297e-28 and |difference| / u_abs <= 6.267e-51; 0 genuinely nonzero components shift by '
 'more than 0.5 ULP, and the exact 100-digit replay reproduces every nonzero printed string.',
 'D5143 exporter controls: 7/8 raw = 7/7 applicable + 1 vacuous control. The undetected control scales colour pivot 0, which carries 0 words for '
 'D5143 (its first carrying pivot is 1), so that control cannot change the table; all 7 applicable controls fire, C1 = 0 and C2 = 2.330e-14 <= 1e-13 '
 'in the producer run and in a fresh rerun.',
 "Master i=106 alias-estimator note: on the exact-zero components of master i=106 (sector 227, ~1e-120) the producer's decay-line 1x alias estimate "
 'is slightly tighter than the actual N=40 residual (9.56x at eps^-4, 11.48x at Im eps^-2); all nonzero orders agree to 100.82-103.64 digits and the '
 'D570 allowances (u_abs ~ 1e-45) are unaffected by more than 60 orders of magnitude.',
 "Single numerator exporter standing label: the 6 exports come from the repository's single numerator exporter implementation; the fresh reruns of "
 'D667 and D5143 repeat that implementation, and the clean-room modular IBP solves start from the exported words. No independent second numerator '
 'codebase exists.',
 'Prior release attempt: the first release run of this package stopped before commit on the repository-wide cross-ID value scan (4 matches of '
 'exactly 17 characters, no allow-list); nothing was committed or pushed. The independent overlap addendum proved the UV double-pole identity and '
 'authorized the 4-entry allow-list; this package is the re-run against base revision b0e0ebdd with that allow-list.',
 "Chart labels: the producer's lower-case exponential-measure chart keys are renamed to exp|mu=mt and exp|mu2=1, and raw|mu=1 to raw|mu2=1 (see "
 'producer_chart_labels in results.json); the numbers are copied verbatim.']
LABEL_RULE = ('Every graph inherits all 9 amended standing labels plus its per-graph additional_labels. The release scanner is authorized to adopt the 4-entry '
 'allow_list above for D2743 Re(eps^-2) against published D0369/D0370 Re(eps^-2) in benchmarks/gg-nl1-443-finite-remainder/results.json and proceed '
 'with release-with-label for all 6 graphs using verbatim producer values from the pinned producer results file results_m8fe7_batchB_5line.json.')
AUTHORIZATION = ('AUTHORIZED (AMENDED) for public benchmark release of benchmarks/m8fe7e9b8b1-batchB1-5line-6graphs under disposition release-with-label for all 6 '
 'graphs (3 qqbar-two_loop_born-0: D348, D570, D667 + 3 gg-two_loop_born-0: D2743, D5070, D5143) with the 4-entry cross-ID allow-list for D2743 '
 'Re(eps^-2) vs D0369/D0370 and amended standing + D2743 per-graph labels; 0 plain_release, 6 release-with-label, 0 withhold.')
SCOPE_NOTE = ('Scope note: this package publishes the 6 batch B1 graphs of M8fe7e9b8b1 on 5-line masters (FamId chart): qqbar D348, D570 and D667 '
 '(qqbar-two_loop_born-0) and gg D2743, D5070 and D5143 (gg-two_loop_born-0). Together with the already published '
 'benchmarks/m8fe7e9b8b1-batchB2-5line-3graphs (qqbar D607 and D321, gg D3647) this closes 5 / 5 = 100.0% of the FamId 5-line qqbar targets and 9 / '
 '15 of the FamId 5-line targets in the repository; the 6 gg targets D1232, D1259, D1351, D1402, D2898 and D3633 were not harvested by the producer. '
 'With the 66 batch A graphs and the 3 batch B2 graphs already public, 75 of the 140 n_l^0 graphs of M8fe7e9b8b1 are public after this package and '
 '65 remain open.')
UV_NOTE = ('UV double-pole identity (allow-listed cross-ID match): D2743 (gg-two_loop_born-0, n_l^0) and the published n_l^1 graphs D0369 and D0370 '
 '(gg-two_loop_born-1, benchmarks/gg-nl1-443-finite-remainder) share the s-channel Born host T_s^(tbar). Their leading poles are fixed by single '
 'nested logarithmic UV subdivergences: Re(eps^-2)(D2743) = (1/2) xi (3+xi) C_F (C_F - C_A/2) I_s/(16 pi^2)^2 = -(4/9) I_s/(16 pi^2)^2 and '
 'Re(eps^-2)(D0369) = Re(eps^-2)(D0370) = (2/3) xi C_F T_F I_s/(16 pi^2)^2 = +(4/9) I_s/(16 pi^2)^2, so Re(eps^-2)(D2743) / Re(eps^-2)(D0369, D0370) '
 '= -3(3+xi)/(4 N_c) = -1 at N_c = 3, xi = 1 (T_F = 1/2), identically in all 4 charts because eps^-2 is the leading nonzero pole. The two are '
 'distinct physical graphs (n_l^0 with 6 massive-top/gluon loop propagators vs n_l^1 with 4 massless loop propagators) whose eps^-1 and eps^0 '
 'coefficients differ sharply (exp|mu=mt Re ratios 0.0627 at eps^-1 and 0.2769 at eps^0). The published D0369/D0370 value '
 '1.057585767849859000000000000000000e-8 is a 16-digit binary64 print zero-padded to 34 digits; it agrees with '
 '-1.057585767849859059887921268858567840839699812e-8 of D2743 in 17 characters (16 meaningful digits plus one padding zero). Exactly these 4 '
 'entries of benchmarks/gg-nl1-443-finite-remainder/results.json (D0369 and D0370, charts exp|mu2=1 and exp|mu=mt) form the reviewed allow-list; 0 '
 'other matches above 16 digits exist anywhere in the tracked repository.')
ADDITIONAL_LABELS = {'D348': ['Uses sector-205 bnd8x overlapping class-b masters (i=96, 98), independently proven exact from first principles and verified at 704-bit '
          'C/MPFR (97.29-109.25d vs bank, 0 shortfalls at 10x, dual-contour 182.15d, true -i0 flip max_rel=1.925).',
          'Supplementary eps^1 order explicitly null/unavailable (batch A <=4-line masters 1, 3, 4, 28 require eps^3 beyond the eps^2 Stage-1 bank; '
          'science orders eps^-4..0 unaffected).',
          'Contains 12 deep numerical-zero components exceeding 0.5 ULP between 160-digit recomputation and 100-digit prints (8 on eps^-4/-3 Re + 4 '
          'on purely-real eps^-2 Im); all |comp|/u_abs <= 1.297e-28, max |diff|/u_abs <= 6.267e-51, 0 nonzero components > 0.5 ULP, exact under '
          '100-digit replay.',
          'Zero stable-id mentions anywhere in benchmarks/ (0 published value overlap; D348 display-name mentions in 2 files belong to different '
          'stable IDs).'],
 'D570': ['Supplementary eps^1 order available and verified across all 4 charts at 160 digits (0 components > 0.5 ULP). Uses sector-227 master i=106 '
          '(see standing i=106 exact-zero 1e-120 alias-estimator note; D570 u_abs ~ 1e-45 unaffected by > 70 orders of magnitude).',
          'Stable id appears only in non-value census/routing entries of qqbar-heavy-bubble-chains (results.json:/census_all_156 and '
          'fixtures/routes-single-heavy.json.gz:/routes); 0 published value overlap across benchmarks/.'],
 'D667': ['Supplementary eps^1 order explicitly null/unavailable (batch A <=4-line masters 1, 3, 4, 28 require eps^3 beyond the eps^2 Stage-1 bank; '
          'science orders eps^-4..0 unaffected).',
          'Contains 12 deep numerical-zero components exceeding 0.5 ULP between 160-digit recomputation and 100-digit prints (8 on eps^-4/-3 Re + 4 '
          'on purely-real eps^-2 Im); all |comp|/u_abs <= 1.297e-28, max |diff|/u_abs <= 6.267e-51, 0 nonzero components > 0.5 ULP, exact under '
          '100-digit replay.',
          'Fresh independent single-graph exporter rerun verified bit-for-bit identical exact rational numerator requests (263 words), C1 = 0, C2 = '
          '1.387e-15 <= 1e-13, 8/8 negative controls detected.',
          'Zero stable-id mentions anywhere in benchmarks/ (0 published value overlap; D348 display-name mentions in 2 files belong to different '
          'stable IDs).'],
 'D2743': ['Supplementary eps^1 order explicitly null/unavailable (batch A <=4-line masters 1, 3, 4, 28 require eps^3 beyond the eps^2 Stage-1 bank; '
           'science orders eps^-4..0 unaffected).',
           'Contains 12 deep numerical-zero components exceeding 0.5 ULP between 160-digit recomputation and 100-digit prints (8 on eps^-4/-3 Re + 4 '
           'on purely-real eps^-2 Im); all |comp|/u_abs <= 1.297e-28, max |diff|/u_abs <= 6.267e-51, 0 nonzero components > 0.5 ULP, exact under '
           '100-digit replay.',
           'Stable id appears only in non-value routing fixture benchmarks/gg-factorized-top-current (gzip routing fixture, /routes) (0 published '
           'graph-ID overlap; 4 allow-listed cross-ID >= 17-digit pole matches with D0369/D0370 below, 0 unexplained matches > 16 digits).',
           'Exact opposite-sign eps^-2 UV pole relation with published n_l^1 graphs D0369 (182c6267ddc86c0dcb308b42c364d744) and D0370 '
           '(0ad6dcfd70d5fae32b74ec984f41185a) (gg-two_loop_born-1): D2743 (n_l^0, 2-loop crossed t tbar H vertex on s-channel Born host T_s^(tbar)) '
           'and D0369/D0370 (n_l^1, 2-loop massless-quark vacuum polarization with 1-loop quark self-energy insertion on one quark leg, on the same '
           's-channel Born host T_s^(tbar)) are both IR-finite and have single nested logarithmic UV subdivergences yielding Re(eps^-2)(D2743) = '
           '(1/2)*xi*(3+xi)*C_F*(C_F - C_A/2)*I_s/(16 pi^2)^2 = -(4/9)*I_s/(16 pi^2)^2 and Re(eps^-2)(D0369) = Re(eps^-2)(D0370) = '
           '+(2/3)*xi*C_F*T_F*I_s/(16 pi^2)^2 = +(4/9)*I_s/(16 pi^2)^2 in SU(3) (N_c=3, T_F=1/2) Feynman gauge (xi=1), so Re(eps^-2)(D2743) = '
           '-Re(eps^-2)(D0369) = -Re(eps^-2)(D0370) = -1.057585767849859059887921268858567840839699812e-8 GeV^-2 identically across all 4 charts '
           '(the 17th matching digit in benchmarks/gg-nl1-443-finite-remainder/results.json is zero-padding of a 16-digit binary64 print). D2743 and '
           'D0369/D0370 are completely distinct physical Feynman graphs (n_l^0 vs n_l^1; 6 massive-top/gluon loop propagators vs 4 massless loop '
           'propagators) and differ sharply in both Re and Im at eps^-1 and eps^0 in all charts.'],
 'D5070': ['Supplementary eps^1 order explicitly null/unavailable (batch A <=4-line masters 1, 3, 4, 28 require eps^3 beyond the eps^2 Stage-1 bank; '
           'science orders eps^-4..0 unaffected).',
           'Contains 12 deep numerical-zero components exceeding 0.5 ULP between 160-digit recomputation and 100-digit prints (8 on eps^-4/-3 Re + 4 '
           'on purely-real eps^-2 Im); all |comp|/u_abs <= 1.297e-28, max |diff|/u_abs <= 6.267e-51, 0 nonzero components > 0.5 ULP, exact under '
           '100-digit replay.',
           'Stable id appears only in non-value routing fixture benchmarks/gg-factorized-top-current (gzip routing fixture, /routes) (0 published '
           'value overlap across benchmarks/).'],
 'D5143': ['Supplementary eps^1 order explicitly null/unavailable (batch A <=4-line masters 1, 3, 4, 28 require eps^3 beyond the eps^2 Stage-1 bank; '
           'science orders eps^-4..0 unaffected).',
           'Contains 12 deep numerical-zero components exceeding 0.5 ULP between 160-digit recomputation and 100-digit prints (8 on eps^-4/-3 Re + 4 '
           'on purely-real eps^-2 Im); all |comp|/u_abs <= 1.297e-28, max |diff|/u_abs <= 6.267e-51, 0 nonzero components > 0.5 ULP, exact under '
           '100-digit replay.',
           'Exporter built-in controls 7/8 raw = 7/7 applicable detected + 1 vacuous colour-pivot-0 control (colour_pivot_reports confirms pivot 0 '
           'carries 0 words / table_changes_when_scaled == false, first carrying pivot 1 carries 263 words with all 3 pivot-1 controls firing); '
           're-confirmed verbatim by fresh independent single-graph exporter rerun (C1 = 0, C2 = 2.330e-14 <= 1e-13, bit-for-bit identical 263 '
           'requests).',
           'Stable id appears only in non-value routing fixture benchmarks/gg-factorized-top-current (gzip routing fixture, /routes) (0 published '
           'value overlap across benchmarks/).']}
SUPERSEDED = {'note': 'superseded by the overlap addendum of the independent certification (kept for the record; not in force)',
 'standing_label_9_of_original_release_record': 'Zero published value overlaps across 3,957 files scanned in benchmarks/ (1,139 .gz archives '
                                                'opened); stable IDs appear only in non-value census/routing fixtures (D2743/D5070/D5143 in '
                                                'gg-factorized-top-current (gzip routing fixture); D570 in qqbar-heavy-bubble-chains/results.json '
                                                'and fixtures/routes-single-heavy.json.gz).',
 'D2743_additional_label_of_original_release_record': 'Stable id appears only in non-value routing fixture benchmarks/gg-factorized-top-current '
                                                      '(gzip routing fixture, /routes) (0 published value overlap across benchmarks/).',
 'original_label_rule': 'Every graph inherits all 9 standing labels plus its per-graph additional_labels. All 6 harvested 5-line FamId graphs are '
                        'cleared for release-with-label using verbatim producer values from the pinned producer results file '
                        'results_m8fe7_batchB_5line.json, and the 99-master bank the pinned master bank masters_m8fe7_5line_hp.json is '
                        'certified-with-label.',
 'original_release_authorization': 'AUTHORIZED for public benchmark release under disposition release-with-label for all 6 harvested 5-line FamId '
                                   'graphs (3 qqbar-two_loop_born-0: D348, D570, D667 + 3 gg-two_loop_born-0: D2743, D5070, D5143) AND '
                                   'certified-with-label for the 99-master bank the pinned master bank masters_m8fe7_5line_hp.json (87 batch A '
                                   '<=4-line + 12 new across B220, B205r, B227r); 0 plain release, 6 release-with-label, 0 withhold.'}
FAILED_LISTS = {'addendum_failed_or_unmet_first': ['Pre-commit literal zero cross-ID value overlap gate (threshold >= 17 significant digits, empty allow-list) '
                                    'failed on 4 entries in benchmarks/gg-nl1-443-finite-remainder/results.json (D0369 and D0370 Re(eps^-2) in '
                                    'exp|mu2=1 and exp|mu=mt matching -Re(eps^-2) of D2743 in 17 characters = 16 binary64 digits + 1 zero-padding '
                                    'digit). Prior review R1 (m8fe7e9b8b1-batchB1-6graphs-independent-neon) verified graph-ID disjointness (0/66) '
                                    'and set published_value_overlaps = 0 without a repo-wide cross-ID digit-run value scan; this addendum '
                                    'supersedes that standing label with 0 previously published graph-ID overlaps, 4 algebraically proven '
                                    'allow-listed pole matches on D2743, and 0 unexplained matches > 16 digits across all 3,973 live (3,960 '
                                    'git-tracked) files in benchmarks/ (1,139 .gz archives expanded, 0 unreadable).',
                                    'The exact ratio Re(eps^-2)(D2743) / Re(eps^-2)(D0369, D0370) = -3*(3+xi)/(4*N_c) = -1 is specific to SU(3) QCD '
                                    '(N_c=3, T_F=1/2) and Feynman gauge (xi=1) at order eps^-2 only (proven to break loudly under N_c != 3, C_A=0, '
                                    'xi != 1, fermion-loop sign flip, wrong Born host, wrong polarization reference gauge, or top-mass shift). D2743 '
                                    '(n_l^0, 6 massive-top/gluon loop propagators) and D0369/D0370 (n_l^1, 4 massless loop propagators) are '
                                    'completely distinct physical Feynman graphs that differ sharply at eps^-1 and eps^0 in all 4 charts.',
                                    'Non-blocking prior Batch B1 certification findings remain in force under disposition release-with-label for all '
                                    '6 graphs (0 plain_release, 6 release-with-label, 0 withhold): eps^1 supplementary order unavailable/null for '
                                    '5/6 graphs (available for D570 only); single numerator exporter implementation; master i=106 exact-zero 1e-120 '
                                    'alias-estimator note (no impact on D570); D5143 7/7 applicable + 1 vacuous colour-pivot-0 control; 60 deep '
                                    'numerical-zero components exceeding 0.5 ULP at 160d (all |comp|/u_abs <= 1.297e-28, 0 nonzero > 0.5 ULP); '
                                    'partial Batch B1 scope (6 of 15 open FamId 5-line targets).'],
 'review_failed_or_unmet_first': ['No scientific certification gate R1-R5 failed; all five gates PASS with zero algebraic matrix mismatches (6,256 '
                                  'comparisons), zero exact Q(eps)[eta] rowlcm failures (115 rows / 1,175 entries), zero unpruned clean-room IBP '
                                  'mismatches (672 comparisons across all 4 tables / 6 graphs), zero graph u_abs/zero-floor/transport/high-pole '
                                  'violations at 160 decimal digits, and 6/6 independent loud negative controls caught. Verdict is '
                                  'PASS-WITH-FINDINGS; all 6 harvested 5-line FamId graphs (D348, D570, D667, D2743, D5070, D5143) are authorized '
                                  'for release-with-label and the 99-master bank (87 batch A + 12 new) is certified-with-label subject to the '
                                  'disclosures below.',
                                  'Critical bnd8x sector-205 audit (PASS — proven mathematically exact): the 3x3 sector-205 indicial matrix B0(eps) '
                                  'at y=1/eta=0 has exact eigenvalues {2*eps, 2*eps, 1+2*eps} (all class a), proving ((sigma_b+k)*I - B0) is '
                                  'invertible for every integer k and the class-b series has zero free constants (3-way overdetermined at k=3). '
                                  'Fixing k=3 via bnd8x satisfies the overdetermined DE to 7.33e-149 (160d) and -651.0 log2 (704-bit C/MPFR), '
                                  'whereas omitting region_bq on i=96 produces an O(1) residual (1.0) and a 1.49e+13 relative shift at eta=0. At '
                                  'k=4, independent first-principles expansion-by-regions (subleading region b + leading region bq, where bq '
                                  'supplies 73.3% of i=97 and 50.0% of i=98) matches the DE recursion to 160.88d (i=97) and 160.35d (i=98). '
                                  'Deviation 3 (flowbnd.py log2 stop) independently confirmed by 8 Rs vs 16 Rs invariance to 189.67d.',
                                  'Subtle master-bank decay-line alias-estimator finding on i=106 (sector 227, exact-zero components at ~1e-120): '
                                  "producer's N=40 decay-line 1x alias estimate (1.175e-121 at eps^-4, 1.000e-121 at eps^-2) slightly underestimates "
                                  'the actual N=40 aliasing noise visible in A_40 itself (|A_40(-4)| = 1.123e-120 = 9.56x of 1x [inside 10x at '
                                  '0.956]; |Im(A_40(-2))| = 1.148e-120 = 11.48x of 1x = 1.15x of 10x). Comparing our N=16 r=2^-25 circle (r^16 = '
                                  '3.873e-121, own aliasing ~1e-120) against producer 10x alone yields |our - prod| = 2.102e-120 (119.68d, 1.79x of '
                                  'producer 10x, inside combined aliasing and 1.49e-60 of producer |A-B|=1.406e-60). All nonzero orders of i=106 '
                                  'agree to 100.82-103.64d (<= 0.022 of 1x), and D570 graph u_abs (~1e-45) is unaffected by > 70 orders of '
                                  'magnitude.',
                                  'D5143 exporter built-in controls (7/8 raw = 7/7 applicable + 1 vacuous): audited in both producer logs and a '
                                  'fresh independent single-graph exporter rerun (C1=0, C2=2.330e-14 <= 1e-13, bit-for-bit identical 263 requests). '
                                  'colour_pivot_reports confirms pivot 0 carries 0 words (table_changes_when_scaled == false) while carrying pivot 1 '
                                  'carries 263 words and all 3 pivot-1 controls fire loudly; not a numerator defect.',
                                  'Single-implementation numerator exporter disclosure: fresh independent single-graph exporter spot checks on D667 '
                                  '(qqbar, C1=0, C2=1.387e-15, 8/8 controls) and D5143 (gg, C1=0, C2=2.330e-14, 7/7 applicable controls) reproduced '
                                  "identical exact rational numerator requests verbatim, but execute the repository's single numerator exporter "
                                  'codebase (no second independent numerator implementation exists).',
                                  'eps^1 supplementary order unavailable (explicitly null) for 5 of 6 graphs (D2743, D348, D5070, D5143, D667; '
                                  'available and verified for D570): independently confirmed blocked by batch A <=4-line masters (1, 3, 4, 28) '
                                  'needing eps^3 beyond the Stage-1 eps^2 cutoff; science orders eps^-4..0 unaffected.',
                                  '160-digit ULP audit finding: 60 components across 5 graphs (12 each on D2743, D348, D5070, D5143, D667; 0 on '
                                  'D570: 40 on numerical_zero=true eps^-4/-3 Re + 20 on purely-real eps^-2 Im) exceed 0.5 ULP between 160-digit '
                                  'recomputation and producer 100-digit prints due to deep cancellation in numerical zeros; all 60 satisfy '
                                  '|component|/u_abs <= 1.297e-28 and |diff|/u_abs <= 6.267e-51, 0 genuinely nonzero components exceed 0.5 ULP, and '
                                  'exact 100-digit replay reproduces all nonzero printed strings verbatim (0 mismatches).',
                                  'Partial Batch B1 scope: certifies 6 of 15 open FamId 5-line targets (3/5 qqbar + 3/10 gg); 9 unharvested targets '
                                  '(D1232, D1259, D1351, D1402, D2898, D321, D3633, D3647, D607) remain out of scope.',
                                  'Minor R2b preregistration parameter refinement: after the smoke benchmark measured 9.5-30.5 CPU-s per 704-bit '
                                  'C/MPFR ODE evaluation, the full circle used uniform N=16 at r=2^-25 (aliasing 110.8-120.4d, 10^10-10^20x tighter '
                                  'than the 101-digit bank print, 0 negative-order wrap-around for eps^-4..10) with 2 N2 dual-contour points per '
                                  'block at r=2^-25 plus 1 N2 point per block at r=2^-20 in smoke (3 dual-contour points per block, N1 vs N2 >= '
                                  '181.64d). This kept total CPU cleanly under 2,050 CPU-s (metered 2,036.86s, est. total 2,041.86s <= 2,520s cap, '
                                  'leaving > 475 CPU-s buffer).',
                                  'External read-only repository advance observed: the repository HEAD fast-forwarded externally from '
                                  '648b8806826a4aac9c220fd5646fd6993ffddbad to 29685ebc5d6fae42fb48fdfa6c9c86a5d4a0fc98 via two unrelated benchmark '
                                  'releases (m8fe7e9b8b1-batchA-crossed17 and m0d83a1568c-batchC2-6line-2graphs; 16 added files scanned with 0 '
                                  'stable-id overlap with our 6 Batch B1 graphs). This review made zero edits to the repository; its working-tree '
                                  'status was unchanged, and all 10 pinned files remained bit-for-bit unchanged.'],
 'producer_failed_or_unmet_first': ['UNMET (scope): 6 of 15 open FamId 5-line graphs harvested (3 of 5 qqbar: D348, D570, D667; 3 of 10 gg: D2743, '
                                    'D5070, D5143). Not harvested: D1232, D1259, D1351, D1402, D2898, D321, D3633, D3647, D607',
                                    "UNMET (G1): blocks not flowed (production stop 8000 CPU-s): B211 [87, 151, 211] (33 masters; qqbar ['D607'], gg "
                                    "['D1402']); B241 [117, 181, 241] (52 masters; qqbar ['D321'], gg ['D1232', 'D3633']); B242 [118, 182, 242] (42 "
                                    "masters; qqbar [], gg ['D2898'])",
                                    'DEVIATION 1 (G1): N = 20 Cauchy aliasing (decay-line bound and measured: 47.9 d on block B220) is below the '
                                    'G1-d 50 d gate for shared <= 4-line masters vs the batch A N = 32 bank. Route A is additionally flowed at the '
                                    '20 interleaved points eps = r exp(i pi 2k/20) (uniform 40-point circle, r = 1/1024, 640 bits). G1-b (A vs B >= '
                                    '150 d) stays on the preregistered N = 20 circle; the bank and G1-c/G1-d use route A on 40 points. Cost +50% per '
                                    'block.',
                                    'DEVIATION 2 (G1): The batch A boundary routine bnd8.leading raises on masters where the class-b regions b (l '
                                    'soft) and bq (k-l soft) both contribute (sector 205 only: contains lines 0,2,6,7). bnd8x.py wraps bnd8 '
                                    '(read-only): equal leading powers -> coefficients summed; different powers -> lower power fixed, higher power '
                                    'from the DE recursion (block solve must stay determined, residual recorded). All other masters unchanged. The '
                                    'first B205 production attempt (40 flows) failed at the boundary for every point (38.46 CPU-s, ledger '
                                    'flows-B205).',
                                    'DEVIATION 3 (G1): Boundary series stop test (batch A flow.py NumSys.boundary, same in C1) used binary64 '
                                    'ymag**(k-kmin), which underflows near k~160 for |y0|=1/113 and cut the eta=infinity series while terms were '
                                    '~8^-161; diagnosed on B205 (boundary series inconsistent at 1e-147.5 at 8 Rs, 1e-171 at 16 Rs, unchanged at '
                                    '768/896 bits; route A vs B 135.1 d). flowbnd.py applies the batch A source with the stop test in log2 space (4 '
                                    'asserted line replacements). B205 re-flowed (60 flows); B220 kept after a boundary replay old vs new code at '
                                    'all its 60 start points.',
                                    'DEVIATION 4 (G2): red-D607 (cap 400) stopped deliberately after ~5 primes: measured 10.6 CPU-s per prime with '
                                    '~30 primes needed would exceed its ulimit and produce no output; relaunched as red-D607b with cap 900 (the '
                                    'stopped step is in the ledger).',
                                    'DEVIATION 5 (G2): exp-D3647 (gg, cap 400) stopped deliberately at ~12 of ~18 primes: measured 18.6 CPU-s per '
                                    'prime plus the control phase projects ~455 CPU-s > cap (no partial output would be written). D3647 not '
                                    'harvested in this run; its master block B205 is solved.',
                                    'DEVIATION 6 (G1/G2): Budget triage: red-D607b stopped at prime 6 (D607 reduction ~10 CPU-s/prime, est. >450 '
                                    'CPU-s total) and block B211 [87,151,211] not flowed (est. ~700 CPU-s, cf. B227r 690). D607 contraction would '
                                    'need both (~1300 CPU-s for one graph); the remaining production budget goes to the B205 group (D348 qqbar + '
                                    'D1259 gg: reduction + verification only, block already solved).',
                                    'DEVIATION 7 (G2): ver-D570 (cap 200) and exp-D1259 (cap 400) reached their ulimit CPU caps without output '
                                    '(ledger exit field records the wrapper, not the kill). ver-D570 relaunched once as ver-D570b with cap 550 '
                                    '(unpruned S=4 system, 740846 rows). D1259 not re-exported (remaining production budget); the B205 group (D348, '
                                    'D1259) is not reduced.',
                                    'DEVIATION 8 (G2): Supersedes the last clause of deviation 7: with 825 production CPU-s left, D348 (qqbar, block '
                                    'B205) was reduced alone (red-D348 115 CPU-s, R=1 S=3) and verified (ver-D348 69 CPU-s, 0 mismatches) and '
                                    'harvested; D1259 (gg, B205) remains unexported. NC3 rerun as nc3-D667b with orders restricted to eps^-8..0 so '
                                    'the abort is caused by the dropped master (first run aborted on the eps^1 order).',
                                    'results: eps^1 supplementary order unavailable for: D2743, D348, D5070, D5143, D667 (needed master order beyond '
                                    'the bank)',
                                    "results: exporter gates: C2 > 1e-13 []; controls not 8/8 ['D5143']",
                                    'exporter built-in controls not 8/8 for D5143 (7/8)',
                                    'UNMET (G2 exporter controls, D5143): 7/8 negative controls detected. The undetected control is "wrong colour '
                                    'factor (first colour-pivot density x 9/8)"; the exporter scales pivot 0, but D5143 colour_pivot_reports shows '
                                    'pivot 0 carries no words (table_changes_when_scaled false, 0 words) and the first carrying pivot is 1 (263 '
                                    'words). The control is therefore vacuous for this graph, not a sign of a C1 defect (C1 0/3 + family 0/4 '
                                    'mismatches, C2 within 1e-13, fresh-prime verification 0 mismatches). D5143 values are published, flagged with '
                                    'exporter_controls_not_8_of_8.'],
 'producer_results_failed_or_unmet_first': ['harvest: 6 of 15 FamId 5-line targets (3 qqbar + 3 gg); not yet harvested: D1232, D1259, D1351, D1402, '
                                            'D2898, D321, D3633, D3647, D607',
                                            'eps^1 supplementary order unavailable for: D2743, D348, D5070, D5143, D667 (needed master order beyond '
                                            'the bank)',
                                            "exporter gates: C2 > 1e-13 []; controls not 8/8 ['D5143']"],
 'prior_release_attempt_failed_or_unmet_first': ['HARD STOP before commit: the repo-wide cross-ID value scan found 4 unexplained matches above 16 '
                                                 'significant digits (exactly 17); release NOT committed, NOT pushed, the repository untouched.',
                                                 'D2743 (gg-two_loop_born-0, 5481901913d3fda1b040fcf92c353a5c) Re(eps^-2) = '
                                                 '-1.057585767849859059887921268858567840839699812e-8 (identical in all 4 charts) agrees in 17 '
                                                 'characters with +1.057585767849859000000000000000000e-8 printed in '
                                                 'benchmarks/gg-nl1-443-finite-remainder/results.json at ledger.graphs[94] (D0369, '
                                                 '182c6267ddc86c0dcb308b42c364d744, gg-two_loop_born-1) and ledger.graphs[95] (D0370, '
                                                 '0ad6dcfd70d5fae32b74ec984f41185a, gg-two_loop_born-1), charts exp|mu2=1 and exp|mu=mt, order index '
                                                 '2 (eps^-2), Re.',
                                                 'Nature: the 17th matching digit is a zero-padding artifact of a 16-significant-digit binary64 '
                                                 'value, i.e. a FULL-PRECISION match of that published value with OPPOSITE SIGN. The same magnitude '
                                                 'appears at binary64 precision (16 matching digits, below threshold) in '
                                                 'benchmarks/gg-light-massless72/fixtures/values.json.gz (eps^-2 of D0369/D0370, all 4 charts) and '
                                                 'as +/-1.0575857678498592e-08 in '
                                                 'benchmarks/gg-factorized-top-current/fixtures/archived_mu1-weights.json.gz. Plausibly a genuine '
                                                 'shared IR-pole quantity (eps^-2 of D2743 = -eps^-2 of the massless light-subgraph graphs '
                                                 'D0369/D0370), but this is a scientific explanation that requires an independent review addendum '
                                                 '(as was done for the final18 crossing pairs) before an allow-list can be adopted.',
                                                 'No graph-ID overlap (0 of 66 previously published M8fe7e9b8b1 keys, 0 dashboard key collisions), 0 '
                                                 'internal matches between the 6 graphs, 0 unreadable gzip; maximum agreement elsewhere 16 digits.']}
TOP_FAILED_KEYS = ['addendum_failed_or_unmet_first', 'review_failed_or_unmet_first', 'producer_failed_or_unmet_first']
REVIEW_RECORDS = [['independent certification release record',
  'PASS-WITH-FINDINGS',
  '6 release-with-label, 0 plain release, 0 withhold; 99-master bank certified-with-label; bnd8x sector-205 boundary MATHEMATICALLY_VERIFIED_EXACT'],
 ['independent overlap addendum (amends the release record)',
  'PASS-WITH-FINDINGS',
  'AMENDED: 6 release-with-label, 0 plain release, 0 withhold, with the 4-entry cross-ID allow-list for D2743 Re(eps^-2) vs D0369/D0370']]
CATALOGUE_OVERLAP = {'graph_id_overlap': 0,
 'graph_id_overlap_with_batchB2_package': 0,
 'previously_published_family_keys': 69,
 'allow_list_entries': 4,
 'allow_listed_matches_above_16_digits': 4,
 'unexplained_matches_above_16_digits': 0,
 'max_common_significant_digits_elsewhere': 16,
 'match_threshold_significant_digits': 17,
 'files_scanned': 6183,
 'scope': 'every tracked file of the repository at the base revision, gzip members decompressed; allow-list of 4 reviewed entries (D2743 Re(eps^-2) '
          'vs D0369/D0370 in benchmarks/gg-nl1-443-finite-remainder/results.json)'}
MBC = {'disposition': 'certified-with-label',
 'total_masters': 99,
 'batch_A_le4_masters': 87,
 'new_masters': 12,
 'new_masters_3line': 1,
 'new_masters_5line': 11,
 'blocks_certified': ['B220', 'B205r', 'B227r'],
 'batch_A_verbatim_mismatches': 0,
 'analytic_i95_min_digits_m4_to_0': 102.33,
 'R2a_clean_room_A5_slices': 20,
 'R2a_A5_comparisons': 6256,
 'R2a_A5_mismatches': 0,
 'R2a_rowlcm_exact_gp_failures': 0,
 'R2b_704bit_MPFR_ODE_min_digits_all_12_new_m4_to_0': 96.45,
 'R2b_dual_contour_N1_vs_N2_min_digits': 181.64,
 'R2b_shortfalls_against_propagated_allowance': 0,
 'R2b_i106_exact_zero_alias_estimator_note': 'On exact-zero components of i=106 at ~1e-120, producer N=40 decay-line 1x alias estimate '
                                             '(1.0e-121..1.17e-121) is slightly tighter than actual N=40 residual in A_40 (9.56x at eps^-4, inside '
                                             '10x; 11.48x at Im eps^-2 = 1.15x of 10x); zero impact on D570 (propagated |A-B|=1.41e-60, graph '
                                             'u_abs~1e-45).'}
BND = {'verdict': 'MATHEMATICALLY_VERIFIED_EXACT',
 'scope': 'the bnd8x.py class-b region overlap wrapper for sector 205 (masters i=96, 97, 98; lines {0,2,3,6,7}) plus Deviation 3 log2 '
          'boundary-series stopping test (flowbnd.py).',
 'indicial_theorem': {'fuchsian_gauge_shifts_g': {'96': 0, '97': 0, '98': 0},
                      'sector_205_B0_eigenvalues_in_eps': ['2*eps', '2*eps', '1 + 2*eps'],
                      'max_err_from_exact_int_eps': 1.7790750528492286e-161,
                      'consequence': 'All three indicial eigenvalues of the 3x3 sector-205 block belong to class a (eps-coefficient +2). Hence '
                                     '((sigma_b + k)*I - B0(eps)) is invertible for every integer k at generic eps, so the class-b Frobenius series '
                                     'has ZERO free homogeneous constants, is uniquely determined by lower subsectors, and is 3-way overdetermined '
                                     'at k=3.'},
 'equal_power_k3_check_i96': {'rule': 'k_b == k_bq == 3 -> sum leading coefficients c_b(3) + c_bq(3)',
                              'overdetermined_160d_rel_residual': '7.33185e-149',
                              'overdetermined_704bit_C_MPFR_res_log2': -651.0,
                              'tamper_omit_region_bq_160d_rel_residual': '1.0',
                              'tamper_omit_region_bq_704bit_res_log2': 0.0,
                              'tamper_omit_region_bq_eta0_rel_shift': 14921840000000.0},
 'unequal_power_k4_direct_expansion_check': {'rule': 'k_b=3 < k_bq=4 for i=97 and i=98 -> fix k=3 from region b, recover k=4 from non-resonant DE '
                                                     'recursion',
                                             'i97_frob_vs_direct_b_sub_plus_bq_lead_digits': 160.88,
                                             'i97_region_bq_fraction_of_k4': '0.733341',
                                             'i98_frob_vs_direct_b_sub_plus_bq_lead_digits': 160.35,
                                             'i98_region_bq_fraction_of_k4': '0.5'},
 'deviation3_log2_stop_audit': {'B205_8Rs_vs_16Rs_704bit_MPFR_min_digits': 189.67,
                                'B205_new_masters_8Rs_vs_16Rs_digits': {'95': 201.91, '96': 189.67, '97': 195.72, '98': 194.07},
                                'conclusion': 'Clean-room 704-bit MPFR exponent stopping test eliminates binary64 underflow completely and confirms '
                                              'start-radius invariance across 8 Rs vs 16 Rs to 189.67 digits.'},
 'end_to_end_704bit_ODE_B205_vs_bank': {'dual_contour_N1_vs_N2_min_digits': 182.15,
                                        'i96_min_digits_m4_to_0': 100.96,
                                        'i97_min_digits_m4_to_0': 101.19,
                                        'i98_min_digits_m4_to_0': 97.29,
                                        'shortfalls_10x': 0}}
ALLOW_LIST = [{'file': 'benchmarks/gg-nl1-443-finite-remainder/results.json',
  'json_path': 'ledger.graphs[94].v.exp|mu2=1[2][0]',
  'published_graph': 'D0369',
  'published_stable_id': '182c6267ddc86c0dcb308b42c364d744',
  'published_cell': 'gg-two_loop_born-1',
  'published_chart': 'exp|mu2=1',
  'published_order': -2,
  'published_component': 'Re',
  'published_string': '1.057585767849859000000000000000000e-8',
  'candidate_graph': 'D2743',
  'candidate_stable_id': '5481901913d3fda1b040fcf92c353a5c',
  'candidate_cell': 'gg-two_loop_born-0',
  'candidate_charts': ['raw|mu=mt', 'exp|mu=mt', 'raw|mu2=1', 'exp|mu2=1'],
  'candidate_order': -2,
  'candidate_component': 'Re',
  'candidate_string': '-1.057585767849859059887921268858567840839699812e-8',
  'sign_relation': 'opposite',
  'exact_theoretical_ratio': '-1 (from -3*(3+xi)/(4*N_c) at N_c=3, xi=1, T_F=1/2)',
  'common_significant_characters': 17,
  'meaningful_common_digits': 16,
  'zero_padding_note': "Published value is a 16-significant-digit binary64 print zero-padded to 34 digits; digit 17 matches '0' in D2743 by "
                       'zero-padding coincidence.',
  'justification': 'Proven exact UV double-pole identity on shared s-channel Born host T_s^(tbar): D2743 carries -(4/9)*I_s/(16 pi^2)^2 and D0369 '
                   'carries +(4/9)*I_s/(16 pi^2)^2; distinct physical graphs (n_l^0 vs n_l^1) differing sharply at eps^-1 and eps^0.'},
 {'file': 'benchmarks/gg-nl1-443-finite-remainder/results.json',
  'json_path': 'ledger.graphs[94].v.exp|mu=mt[2][0]',
  'published_graph': 'D0369',
  'published_stable_id': '182c6267ddc86c0dcb308b42c364d744',
  'published_cell': 'gg-two_loop_born-1',
  'published_chart': 'exp|mu=mt',
  'published_order': -2,
  'published_component': 'Re',
  'published_string': '1.057585767849859000000000000000000e-8',
  'candidate_graph': 'D2743',
  'candidate_stable_id': '5481901913d3fda1b040fcf92c353a5c',
  'candidate_cell': 'gg-two_loop_born-0',
  'candidate_charts': ['raw|mu=mt', 'exp|mu=mt', 'raw|mu2=1', 'exp|mu2=1'],
  'candidate_order': -2,
  'candidate_component': 'Re',
  'candidate_string': '-1.057585767849859059887921268858567840839699812e-8',
  'sign_relation': 'opposite',
  'exact_theoretical_ratio': '-1 (from -3*(3+xi)/(4*N_c) at N_c=3, xi=1, T_F=1/2)',
  'common_significant_characters': 17,
  'meaningful_common_digits': 16,
  'zero_padding_note': "Published value is a 16-significant-digit binary64 print zero-padded to 34 digits; digit 17 matches '0' in D2743 by "
                       'zero-padding coincidence.',
  'justification': 'Proven exact UV double-pole identity on shared s-channel Born host T_s^(tbar): D2743 carries -(4/9)*I_s/(16 pi^2)^2 and D0369 '
                   'carries +(4/9)*I_s/(16 pi^2)^2; distinct physical graphs (n_l^0 vs n_l^1) differing sharply at eps^-1 and eps^0.'},
 {'file': 'benchmarks/gg-nl1-443-finite-remainder/results.json',
  'json_path': 'ledger.graphs[95].v.exp|mu2=1[2][0]',
  'published_graph': 'D0370',
  'published_stable_id': '0ad6dcfd70d5fae32b74ec984f41185a',
  'published_cell': 'gg-two_loop_born-1',
  'published_chart': 'exp|mu2=1',
  'published_order': -2,
  'published_component': 'Re',
  'published_string': '1.057585767849859000000000000000000e-8',
  'candidate_graph': 'D2743',
  'candidate_stable_id': '5481901913d3fda1b040fcf92c353a5c',
  'candidate_cell': 'gg-two_loop_born-0',
  'candidate_charts': ['raw|mu=mt', 'exp|mu=mt', 'raw|mu2=1', 'exp|mu2=1'],
  'candidate_order': -2,
  'candidate_component': 'Re',
  'candidate_string': '-1.057585767849859059887921268858567840839699812e-8',
  'sign_relation': 'opposite',
  'exact_theoretical_ratio': '-1 (from -3*(3+xi)/(4*N_c) at N_c=3, xi=1, T_F=1/2)',
  'common_significant_characters': 17,
  'meaningful_common_digits': 16,
  'zero_padding_note': "Published value is a 16-significant-digit binary64 print zero-padded to 34 digits; digit 17 matches '0' in D2743 by "
                       'zero-padding coincidence.',
  'justification': 'Proven exact UV double-pole identity on shared s-channel Born host T_s^(tbar): D0370 is the charge-conjugate (reversed '
                   "light-quark loop orientation) twin of D0369, carrying +(4/9)*I_s/(16 pi^2)^2 vs D2743's -(4/9)*I_s/(16 pi^2)^2; distinct "
                   'physical graphs (n_l^0 vs n_l^1) differing sharply at eps^-1 and eps^0.'},
 {'file': 'benchmarks/gg-nl1-443-finite-remainder/results.json',
  'json_path': 'ledger.graphs[95].v.exp|mu=mt[2][0]',
  'published_graph': 'D0370',
  'published_stable_id': '0ad6dcfd70d5fae32b74ec984f41185a',
  'published_cell': 'gg-two_loop_born-1',
  'published_chart': 'exp|mu=mt',
  'published_order': -2,
  'published_component': 'Re',
  'published_string': '1.057585767849859000000000000000000e-8',
  'candidate_graph': 'D2743',
  'candidate_stable_id': '5481901913d3fda1b040fcf92c353a5c',
  'candidate_cell': 'gg-two_loop_born-0',
  'candidate_charts': ['raw|mu=mt', 'exp|mu=mt', 'raw|mu2=1', 'exp|mu2=1'],
  'candidate_order': -2,
  'candidate_component': 'Re',
  'candidate_string': '-1.057585767849859059887921268858567840839699812e-8',
  'sign_relation': 'opposite',
  'exact_theoretical_ratio': '-1 (from -3*(3+xi)/(4*N_c) at N_c=3, xi=1, T_F=1/2)',
  'common_significant_characters': 17,
  'meaningful_common_digits': 16,
  'zero_padding_note': "Published value is a 16-significant-digit binary64 print zero-padded to 34 digits; digit 17 matches '0' in D2743 by "
                       'zero-padding coincidence.',
  'justification': 'Proven exact UV double-pole identity on shared s-channel Born host T_s^(tbar): D0370 is the charge-conjugate (reversed '
                   "light-quark loop orientation) twin of D0369, carrying +(4/9)*I_s/(16 pi^2)^2 vs D2743's -(4/9)*I_s/(16 pi^2)^2; distinct "
                   'physical graphs (n_l^0 vs n_l^1) differing sharply at eps^-1 and eps^0.'}]
STABLE_IDS = {'D348': ['0e47c273b3f6a0a4bd650bb19387e74b', 'qqbar-two_loop_born-0'],
 'D570': ['c5e095d0ee566078078b9b9144cc965b', 'qqbar-two_loop_born-0'],
 'D667': ['b3ec3e0421c5442b1d935fcf18a465f2', 'qqbar-two_loop_born-0'],
 'D2743': ['5481901913d3fda1b040fcf92c353a5c', 'gg-two_loop_born-0'],
 'D5070': ['3ec52c4d31d0719d3310417e007e79ea', 'gg-two_loop_born-0'],
 'D5143': ['6a8682bc75e11e950af1bb261f179c3a', 'gg-two_loop_born-0']}
TOPS = {'D348': [6, 237, [205], 'B205r'],
 'D570': [6, 231, [103, 167, 227], 'B227r'],
 'D667': [6, 252, [220], 'B220'],
 'D2743': [6, 252, [220], 'B220'],
 'D5070': [6, 252, [220], 'B220'],
 'D5143': [6, 252, [220], 'B220']}
C2 = {'D348': 2.7408305935029793e-15,
 'D570': 4.811041449240146e-16,
 'D667': 1.3867653354313205e-15,
 'D2743': 1.0455875287624259e-15,
 'D5070': 2.270266209614158e-15,
 'D5143': 2.329796616930297e-14}
EXPORTER_CONTROLS = {'D348': [8, 8], 'D570': [8, 8], 'D667': [8, 8], 'D2743': [8, 8], 'D5070': [8, 8], 'D5143': [7, 8]}
APPLICABLE = {'D348': [8, 8, 0], 'D570': [8, 8, 0], 'D667': [8, 8, 0], 'D2743': [8, 8, 0], 'D5070': [8, 8, 0], 'D5143': [7, 7, 1]}
EXPORTER = {'single_numerator_implementation': True,
 'C1_mismatches': 0,
 'max_C2': 2.329796616930297e-14,
 'applicable_controls_detected': 47,
 'applicable_controls': 47,
 'vacuous_controls': 1,
 'fresh_rerun_graphs': ['D5143', 'D667'],
 'fresh_rerun_words': {'D5143': 263, 'D667': 263},
 'fresh_rerun_bit_identical': True,
 'D5143_first_carrying_colour_pivot': 1}
DEEP_BY_GRAPH = {'D348': 12, 'D570': 0, 'D667': 12, 'D2743': 12, 'D5070': 12, 'D5143': 12}
DEEP_ENTRIES = {'D348': [[-4, 're'], [-3, 're'], [-2, 'im']],
 'D667': [[-4, 're'], [-3, 're'], [-2, 'im']],
 'D2743': [[-4, 're'], [-3, 're'], [-2, 'im']],
 'D5070': [[-4, 're'], [-3, 're'], [-2, 'im']],
 'D5143': [[-4, 're'], [-3, 're'], [-2, 'im']]}
DEEP_BOUND = '1.297e-28'
EPS1_NULL = ['D348', 'D667', 'D2743', 'D5070', 'D5143']
EPS1_NOTE = {'D348': 'eps^1 unavailable: a needed master order is beyond the bank (batch A masters to eps^2); science orders unaffected',
 'D667': 'eps^1 unavailable: a needed master order is beyond the bank (batch A masters to eps^2); science orders unaffected',
 'D2743': 'eps^1 unavailable: a needed master order is beyond the bank (batch A masters to eps^2); science orders unaffected',
 'D5070': 'eps^1 unavailable: a needed master order is beyond the bank (batch A masters to eps^2); science orders unaffected',
 'D5143': 'eps^1 unavailable: a needed master order is beyond the bank (batch A masters to eps^2); science orders unaffected'}
FINDING_KEYS = ['a_inventory_scope_and_closure',
 'b_master_bank_rowlcm_bnd8x_and_704bit_ode',
 'c_clean_room_ibp_and_exporter_audit',
 'd_160_digit_audit_and_deep_numerical_zeros',
 'e_negative_controls',
 'f_uv_double_pole_identity_and_allow_list',
 'g_repository_overlap_audit',
 'h_review_process_and_resources']
SCOPE_KEYS = ['covers_graphs',
 'famid_5line_targets',
 'famid_5line_public_before',
 'famid_5line_public_after',
 'qqbar_famid_5line_targets',
 'qqbar_famid_5line_public_after',
 'family_graphs',
 'family_public_before',
 'family_public_after',
 'family_open_after']
SCOPE_NUMBERS = [6, 15, 3, 9, 5, 5, 140, 69, 75, 65]
BANK_KEYS = ['total_masters',
 'batch_A_masters_verbatim',
 'new_masters',
 'new_5line_masters',
 'A5_slices',
 'A5_comparisons',
 'A5_mismatches',
 'rowlcm_rows',
 'rowlcm_entries',
 'rowlcm_failures',
 'ode_precision_bits',
 'ode_shortfalls_against_propagated_allowance',
 'ode_min_digits_new_masters_m4_to_0',
 'dual_contour_min_digits',
 'analytic_i95_min_digits_m4_to_0']
BANK_NUMBERS = [99, 87, 12, 11, 20, 6256, 0, 115, 1175, 0, 704, 0, 96.45, 181.64, 102.33]
BLOCKS = {'B205': {'tops': [205], 'total_masters_in_block': 19, 'new_masters': [95, 96, 97, 98], 'worst_frobenius_residual_log2': -651.0},
 'B220': {'tops': [220], 'total_masters_in_block': 24, 'new_masters': [95, 102, 103, 104], 'worst_frobenius_residual_log2': -648.0},
 'B227': {'tops': [103, 167, 227], 'total_masters_in_block': 31, 'new_masters': [88, 92, 105, 106, 107], 'worst_frobenius_residual_log2': -626.0}}
BND_KEYS = ['verdict',
 'sector_205_B0_eigenvalues_in_eps',
 'k3_overdetermined_160d_rel_residual',
 'k4_i97_digits',
 'k4_i98_digits',
 'stop_test_8Rs_vs_16Rs_min_digits',
 'end_to_end_dual_contour_min_digits',
 'end_to_end_shortfalls_10x']
BND_NUMBERS = ['MATHEMATICALLY_VERIFIED_EXACT', ['2*eps', '2*eps', '1 + 2*eps'], '7.33185e-149', 160.88, 160.35, 189.67, 182.15, 0]
TABLE_KEYS = ['ibp_slices', 'ibp_slices_per_graph', 'ibp_coefficient_comparisons', 'ibp_mismatches', 'ibp_tables', 'ibp_eps_points']
TABLE_NUMBERS = [16, {'D348': 4, 'D570': 4, 'D667': 4, 'D2743': 4, 'D5070': 4, 'D5143': 4}, 672, 0, 4, 2]
AUDIT_KEYS = ['precision_digits',
 'entries_checked',
 'u_abs_shortfalls',
 'zero_floor_violations',
 'transport_violations',
 'high_pole_m8_to_m5_violations',
 'max_dec_vs_mp_160d',
 'components_gt_half_ulp_160d_total',
 'components_gt_half_ulp_160d_nonzero',
 'replay_100d_nonzero_mismatches']
AUDIT_NUMBERS = [160, 220, 0, 0, 0, 0, '1.068e-162', 60, 0, 0]
CONTROL_KEYS = ['reviewer_controls',
 'reviewer_controls_fired',
 'ibp_tamper_checks_caught',
 'ibp_tamper_checks',
 'lowered_u_abs_graphs',
 'wrong_norm_173_3_graphs',
 'dropped_5line_master_graphs',
 'bnd8x_tamper_controls_fired',
 'true_minus_i0_controls_fired',
 'producer_controls_fired',
 'uv_identity_controls_fired']
CONTROL_NUMBERS = [6, 6, 24, 24, 6, 6, 6, 2, 4, 4, 7]
UV_KEYS = ['allow_list_entries',
 'allow_listed_matches_above_16_digits',
 'coefficient_D2743',
 'coefficient_D0369_D0370',
 'ratio_general',
 'ratio_SU3_feynman',
 'N_c',
 'xi',
 'T_F',
 'D2743_re_eps_m2',
 'published_D0369_D0370_re_eps_m2',
 'common_significant_characters',
 'meaningful_common_digits',
 'reviewer_identity_controls']
UV_NUMBERS = [4,
 4,
 '-4/9',
 '+4/9',
 '-3*(3+xi)/(4*N_c)',
 '-1',
 3,
 1,
 '1/2',
 '-1.057585767849859059887921268858567840839699812e-8',
 '1.057585767849859000000000000000000e-8',
 17,
 16,
 7]
SUBLEADING = {'exp|mu=mt': {'eps_m2': {'D2743_re': '-1.057585767849859059887921268858567840839699812e-8',
                          'D2743_im': '5.101173045396839539693891417177275144977752209e-101',
                          'D0369_D0370_re': '1.057585767849859e-8',
                          'D0369_D0370_im': '5.065568830908367e-25',
                          'ratio_re_D2743_over_D0369': '-1.0',
                          'ratio_im_D2743_over_D0369': None},
               'eps_m1': {'D2743_re': '-1.579763450724182172533729730429251056286074114e-10',
                          'D2743_im': '9.758311248614755938421498834986656645548553966e-9',
                          'D0369_D0370_re': '-2.520603457262113e-9',
                          'D0369_D0370_im': '6.645007357636477e-8',
                          'ratio_re_D2743_over_D0369': '0.06267401745295255',
                          'ratio_im_D2743_over_D0369': '0.1468517749254326'},
               'eps_0': {'D2743_re': '-4.496060027355812156343366647989868382621380612e-8',
                         'D2743_im': '-6.459837514831675478637151311932758410688689400e-8',
                         'D0369_D0370_re': '-1.624001307112704e-7',
                         'D0369_D0370_im': '-1.583741860789536e-8',
                         'ratio_re_D2743_over_D0369': '0.2768507640766197',
                         'ratio_im_D2743_over_D0369': '4.078844965057172'}},
 'exp|mu2=1': {'eps_m2': {'D2743_re': '-1.057585767849859059887921268858567840839699812e-8',
                          'D2743_im': '-1.336808987917864903481166917018819681229280626e-100',
                          'D0369_D0370_re': '1.057585767849859e-8',
                          'D0369_D0370_im': '5.065568830908367e-25',
                          'ratio_re_D2743_over_D0369': '-1.0',
                          'ratio_im_D2743_over_D0369': None},
               'eps_m1': {'D2743_re': '2.179172325899025587290302782280567153692726152e-7',
                          'D2743_im': '9.758311248614755938421498834986656645548553966e-9',
                          'D0369_D0370_re': '-2.205958123922371e-7',
                          'D0369_D0370_im': '6.645007357636476e-8',
                          'ratio_re_D2743_over_D0369': '-0.9878575219842713',
                          'ratio_im_D2743_over_D0369': '0.1468517749254326'},
               'eps_0': {'D2743_re': '-2.290069070277938008931862969811051798120533228e-6',
                         'D2743_im': '-2.658156975713137544399245011772195180975937534e-7',
                         'D0369_D0370_re': '2.137940914068647e-6',
                         'D0369_D0370_im': '-1.386044367248249e-6',
                         'ratio_re_D2743_over_D0369': '-1.071156389406375',
                         'ratio_im_D2743_over_D0369': '0.191780078511516'}}}
OVERLAP_KEYS = ['graph_id_overlap',
 'graph_id_overlap_with_batchB2_package',
 'allow_listed_matches_above_16_digits',
 'unexplained_matches_above_16_digits',
 'max_common_significant_digits_elsewhere',
 'internal_matches_above_16_digits_between_graphs',
 'dashboard_key_collisions',
 'gzip_unreadable']
OVERLAP_NUMBERS = [0, 0, 4, 0, 16, 0, 0, 0]
PROCESS_KEYS = ['review_cpu_s_metered',
 'review_cpu_s_estimated',
 'review_cpu_s_cap',
 'addendum_cpu_s_metered',
 'addendum_cpu_s_estimated',
 'addendum_cpu_s_cap',
 'producer_cpu_s',
 'producer_cpu_s_cap',
 'remote_runs',
 'cost_chf']
PROCESS_NUMBERS = [2036.86, 2041.86, 2520.0, 39.2, 41.2, 900.0, 7471.73, 8640, 0, '0.00']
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
 ['4c492169975ca00ebd335f95c86be13d', 'qqbar-two_loop_born-0'],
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
 ['8385d479df8481c7e979e0a2d5b568e6', 'gg-two_loop_born-0'],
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
 ['d98dd3ca77c7691ee10d085503ca8da1', 'qqbar-two_loop_born-0'],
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
BATCH_B2_KEYS = [['4c492169975ca00ebd335f95c86be13d', 'qqbar-two_loop_born-0'],
 ['8385d479df8481c7e979e0a2d5b568e6', 'gg-two_loop_born-0'],
 ['d98dd3ca77c7691ee10d085503ca8da1', 'qqbar-two_loop_born-0']]
PENDING = [['benchmarks/m8fe7e9b8b1-batchA-crossed17', 17, 0],
 ['benchmarks/m0d83a1568c-batchC2-6line-2graphs', 2, 0],
 ['benchmarks/m8fe7e9b8b1-batchA-crossed-final18', 18, 0],
 ['benchmarks/m8fe7e9b8b1-batchB2-5line-3graphs', 3, 0]]
COUNTS = {'before': {'total_complete': 2460, 'total_graphs': 4482, 'gg-two_loop_born-0': [1557, 3313], 'qqbar-two_loop_born-0': [373, 639]},
 'after': {'total_complete': 2466, 'total_graphs': 4482, 'gg-two_loop_born-0': [1560, 3313], 'qqbar-two_loop_born-0': [376, 639]}}
PRODUCER_DIGESTS = {'0e47c273b3f6a0a4bd650bb19387e74b|qqbar-two_loop_born-0': 'fef85a3bedcc358d5bab3b13d2df9ad90835576969ccad8810cef06542500a13',
 'c5e095d0ee566078078b9b9144cc965b|qqbar-two_loop_born-0': '1e28a4d20ca26a720615399122e0e64ff9a727d96b8abca18838ed3ccd8cded6',
 'b3ec3e0421c5442b1d935fcf18a465f2|qqbar-two_loop_born-0': '0798952cd23fc48d1d625b50dcb0eb459acd35229bfc7c785e7d13870060de8e',
 '5481901913d3fda1b040fcf92c353a5c|gg-two_loop_born-0': 'ddfa527e42ea6c70ca71125dd96bd04e19a605e77f2f5f6b3ae2e46296990636',
 '3ec52c4d31d0719d3310417e007e79ea|gg-two_loop_born-0': '1d59dc523e5bfd7ef7adf09ab48ea7c0f2b3f23098c4c81959eb21424c75171c',
 '6a8682bc75e11e950af1bb261f179c3a|gg-two_loop_born-0': 'ca2a2911373d32e05a9f037b587ebe887d4db39635fff84700b50b5bb071431e'}
INPUT_PINS = {'producer_results': 'bac909e3a714a0e29b7ea201d9312546ab29fc3a4ff598da3a5239a96e9ac3e1',
 'producer_masters': '23e502111b84200a3db7361888544413108528612a8382cf2be1d77324edfbaa',
 'producer_milestone': '25b1d9387c77a7ac0277d1a7db9248b49fc09147ff4f3c2270f6ad9237ab5033',
 'review_release': 'e04e6b597c8d89dfd0648a78af3b15b6c6a8a86bde7f0748eb3d2cdcfba7102d',
 'review_milestone': '5f4fc5f4fee427bcbad71d36ee109d195ad1c9b8f23ebb77a78cbd970e9b326b',
 'overlap_blocker': '13f7d141874c234b2f9b87e94c24094a0e20bd9d29328f7816dc9b4e4e857ec0',
 'review_addendum': 'b10b3712bcc6a04c657b56a8ba349643f6c419568824ab3de2612ac4aed5cadd',
 'addendum_milestone': '720f1d6595ef572aff8e5645374b11f4f0d335ab2db910bfc4be6d02c4796a66'}
INPUT_CONTENT_PINS = {'producer_results': 'e5ccac1177b5b43c23bfac8454421ef7758c97b1592b3d04a2bc28f3548a2339',
 'producer_masters': None,
 'producer_milestone': 'ec2124cd9ea3ddb6b67edcb0487a922e6c06fbd624a2de0b25f7e52ca39512c6',
 'review_release': '2dc49e458a91914b04ae90413f63d8862b4f530ba217a608e41b4b42dc59d841',
 'review_milestone': '8b07b845ea4609811372ae41e8bc87df1244ff1fb6c2c6e4b31a88d0218d240e',
 'overlap_blocker': '05b670006dbf0bef90beb6dfc0005a05e93955f99c7297476268e82046c0ccd9',
 'review_addendum': '62a6d1068c21ccb4c165608d5fab3d1dd51b6823fdb18ec8c034e53dd1359b5c',
 'addendum_milestone': '6e1ae9e49e78f232c298b56f322a3b75cb8c3a1e89d6217ec88131ef10141bc1'}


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
            "producer_results_failed_or_unmet_first", "addendum_failed_or_unmet_first", "prior_release_attempt_failed_or_unmet_first",
            "dispositions", "master_bank_certification", "master_bank_certification_record", "bnd8x_boundary_assessment",
            "allow_list", "superseded_labels", "uv_double_pole_identity", "family", "point", "m_t_GeV_exact",
            "quantity", "normalisation", "conventions", "uncertainty", "standing_labels", "standing_notes", "label_rule",
            "additional_labels_by_graph", "scope_note", "public_text_transformations", "findings", "producer_disclosures",
            "zero_overlap", "graphs"]
    for k in need:
        compared += 1
        if k not in r:
            fails.append("results.json lacks %s" % k)
    gneed = ["key", "display_name", "integral_family", "integral_chart", "lines", "top_mask", "five_line_masks", "block", "exact_zero",
             "allow_listed_cross_id_matches",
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
            if e1 is not None or g.get("eps1_note") != EPS1_NOTE.get(name) or g.get("eps1_status") != "unavailable (explicitly null)":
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
                             "kept_orders": "eps^-8..eps^1 (eps^1 supplementary on D570, explicitly null on D348, D667, D2743, D5070, D5143)"}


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
    if (b["total_complete"], a["total_complete"], a["total_graphs"]) != (2460, 2466, 4482):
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
            fam.get("dashboard_n_l0_graphs_of_family")) != (69, 6, 75, 65, 140):
        fails.append("family census %s" % {k: fam.get(k) for k in ("public_before_this_package", "this_package", "public_after", "open_after")})
    f5 = fam.get("famid_5line", {})
    if (f5.get("targets"), f5.get("public_before"), f5.get("public_after"), f5.get("open_after"), f5.get("this_package")) != (15, 3, 9, 6, ORDER) or \
            f5.get("qqbar", {}).get("public_after") != 5 or f5.get("qqbar", {}).get("targets") != 5:
        fails.append("FamId 5-line census %s" % f5)
    d = r.get("dispositions", {})
    compared += 1
    if d != {"release-with-label": N_GRAPHS, "release": 0, "withhold": 0}:
        fails.append("dispositions %s" % d)
    compared += 1
    if r.get("master_bank_certification") != BANK:
        fails.append("master bank certification %s" % r.get("master_bank_certification"))
    for g in gs:
        compared += 2
        if g.get("allow_listed_cross_id_matches") != (4 if g["display_name"] == "D2743" else 0):
            fails.append("graph %s allow-listed match count %r" % (g["display_name"], g.get("allow_listed_cross_id_matches")))
        if g.get("disposition") != "release-with-label":
            fails.append("graph %s disposition %r" % (g["display_name"], g.get("disposition")))
    return fails, compared, {"graphs": len(gs), "per_cell": by_cell, "duplicates": len(keys) - len(set(keys)),
                             "public_two_loop_counts": "%d -> %d / %d (%.1f%% -> %.1f%%)" % (b["total_complete"], a["total_complete"], a["total_graphs"], 100.0 * b["total_complete"] / b["total_graphs"], 100.0 * a["total_complete"] / a["total_graphs"]),
                             "gg-two_loop_born-0": "%d -> %d / %d" % (b["gg-two_loop_born-0"][0], a["gg-two_loop_born-0"][0], a["gg-two_loop_born-0"][1]),
                             "qqbar-two_loop_born-0": "%d -> %d / %d" % (b["qqbar-two_loop_born-0"][0], a["qqbar-two_loop_born-0"][0], a["qqbar-two_loop_born-0"][1]),
                             "family_M8fe7e9b8b1_public": "69 -> 75 / 140 (65 open)", "famid_5line_public": "3 -> 9 / 15 (qqbar 5 / 5 = 100.0%)"}


ALL_FAILED = None


def c_labels(ctx):
    fails, compared = [], 0
    r = ctx.json("results.json")
    readme = ctx.files.get("README.md", b"").decode("utf-8")
    failed_lists = FAILED_LISTS
    top = []
    for k in TOP_FAILED_KEYS:
        top += FAILED_LISTS[k]
    compared += 12
    if r.get("standing_labels") != STANDING_LABELS:
        fails.append("results.json standing_labels differ from the 9 pinned (amended) labels")
    if r.get("standing_notes") != STANDING_NOTES:
        fails.append("results.json standing notes differ")
    if r.get("additional_labels_by_graph") != ADDITIONAL_LABELS:
        fails.append("results.json additional_labels_by_graph differ from the certification")
    if r.get("label_rule") != LABEL_RULE or r.get("release_authorization") != AUTHORIZATION:
        fails.append("results.json label rule or authorization changed")
    if r.get("superseded_labels") != SUPERSEDED:
        fails.append("results.json superseded labels changed")
    if r.get("uv_double_pole_identity") != UV_NOTE:
        fails.append("results.json UV double-pole identity statement changed")
    if r.get("master_bank_certification_record") != MBC or r.get("bnd8x_boundary_assessment") != BND:
        fails.append("results.json master-bank or bnd8x certification record changed")
    if r.get("allow_list") != ALLOW_LIST or len(ALLOW_LIST) != 4:
        fails.append("results.json allow-list differs from the 4 reviewed entries")
    for k, v in failed_lists.items():
        if r.get(k) != v:
            fails.append("results.json %s changed" % k)
    if r.get("failed_or_unmet_first") != top:
        fails.append("results.json failed_or_unmet_first changed")
    if [[x.get("record"), x.get("verdict"), x.get("authorization")] for x in r.get("review_records", [])] != REVIEW_RECORDS:
        fails.append("results.json review records changed")
    compared += 2
    if SUPERSEDED["standing_label_9_of_original_release_record"] in STANDING_LABELS:
        fails.append("superseded standing label 9 is in force")
    if SUPERSEDED["D2743_additional_label_of_original_release_record"] in ADDITIONAL_LABELS.get("D2743", []):
        fails.append("superseded D2743 label is in force")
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
    texts = STANDING_LABELS + [LABEL_RULE, AUTHORIZATION, SCOPE_NOTE, UV_NOTE] + STANDING_NOTES
    for v in FAILED_LISTS.values():
        texts = texts + v
    for name, doc in docs:
        text = readme if doc is None else json.dumps(doc, ensure_ascii=False)
        if name == "verification_summary.json":
            compared += 7
            if doc.get("standing_labels") != STANDING_LABELS or doc.get("standing_notes") != STANDING_NOTES:
                fails.append("verification_summary.json standing labels or notes differ")
            if doc.get("additional_labels_by_graph") != ADDITIONAL_LABELS:
                fails.append("verification_summary.json additional labels differ")
            if doc.get("scope_note") != SCOPE_NOTE or doc.get("uv_double_pole_identity") != UV_NOTE:
                fails.append("verification_summary.json scope note or UV identity differs")
            if doc.get("allow_list") != ALLOW_LIST:
                fails.append("verification_summary.json allow-list differs")
            if doc.get("master_bank_certification_record") != MBC or doc.get("bnd8x_boundary_assessment") != BND:
                fails.append("verification_summary.json master-bank or bnd8x record differs")
            for k, v in failed_lists.items():
                if doc.get(k) != v:
                    fails.append("verification_summary.json %s differs" % k)
        if name == "catalogue_entries.json":
            compared += 8
            lab = doc.get("labels", {})
            if lab.get("standing_labels") != STANDING_LABELS or lab.get("additional_labels_by_graph") != ADDITIONAL_LABELS or \
                    lab.get("label_rule") != LABEL_RULE:
                fails.append("catalogue_entries.json labels differ")
            if lab.get("cross_id_overlap") != CATALOGUE_OVERLAP:
                fails.append("catalogue_entries.json overlap record differs")
            if lab.get("standing_notes") != STANDING_NOTES:
                fails.append("catalogue_entries.json standing notes differ")
            if lab.get("allow_list") != ALLOW_LIST or lab.get("uv_double_pole_identity") != UV_NOTE:
                fails.append("catalogue_entries.json allow-list or UV identity differs")
            if lab.get("master_bank_certification") != MBC or lab.get("bnd8x_boundary_assessment") != BND:
                fails.append("catalogue_entries.json master-bank or bnd8x record differs")
            for k, v in failed_lists.items():
                if lab.get(k) != v:
                    fails.append("catalogue_entries.json %s differs" % k)
            continue
        def has(t):
            return t in text or (doc is not None and json.dumps(t, ensure_ascii=False)[1:-1] in text)
        for lab in texts:
            compared += 1
            if not has(lab):
                fails.append("%s lacks label/rule/scope/note/disclosure text %r" % (name, lab[:40]))
        for gname, labs in ADDITIONAL_LABELS.items():
            for lab in labs:
                compared += 1
                if not has(lab):
                    fails.append("%s lacks additional label of %s" % (name, gname))
        for who in (PRODUCER, REVIEWER, VERDICT, "certified-with-label", "release-with-label", "MATHEMATICALLY_VERIFIED_EXACT"):
            compared += 1
            if who not in text:
                fails.append("%s lacks %r" % (name, who))
        if doc is not None:
            compared += 1
            if sorted(doc.get("findings", {})) != sorted(FINDING_KEYS):
                fails.append("%s findings keys %s" % (name, sorted(doc.get("findings", {}))))
    # README: one section per graph carrying its additional labels verbatim; failed_or_unmet_first section first; allow-list table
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
    for x in ALLOW_LIST:
        compared += 1
        if ("| `%s` | `%s` | %s " % (x["file"], x["json_path"].replace("|", "\\|"), x["published_graph"])) not in readme:
            fails.append("README.md lacks allow-list row %s" % x["json_path"])
    for k in FINDING_KEYS:
        compared += 1
        if ("(%s)" % k[0]) not in readme:
            fails.append("README.md lacks finding (%s)" % k[0])
    compared += 3
    if (r.get("producer_model"), r.get("reviewer_model"), r.get("verdict")) != (PRODUCER, REVIEWER, VERDICT):
        fails.append("results.json credits or verdict changed")
    return fails, compared, {"standing_labels": len(STANDING_LABELS), "standing_notes": len(STANDING_NOTES),
                             "additional_labels": sum(len(v) for v in ADDITIONAL_LABELS.values()),
                             "failed_or_unmet_first": {k: len(v) for k, v in failed_lists.items()}, "allow_list_entries": len(ALLOW_LIST),
                             "producer": PRODUCER, "reviewer": REVIEWER, "verdict": VERDICT, "findings": len(FINDING_KEYS)}


def c_findings(ctx):
    fails, compared = [], 0
    r = ctx.json("results.json")
    f = r.get("findings", {})
    gb = {g["display_name"]: g for g in r["graphs"]}
    a = f.get(FINDING_KEYS[0], {})
    compared += 1
    if [a.get(k) for k in SCOPE_KEYS] != SCOPE_NUMBERS:
        fails.append("finding (a) scope numbers changed")
    b = f.get(FINDING_KEYS[1], {})
    compared += 3
    if [b.get(k) for k in BANK_KEYS] != BANK_NUMBERS:
        fails.append("finding (b) master-bank certification numbers changed")
    if b.get("blocks") != BLOCKS or b.get("disposition") != "certified-with-label":
        fails.append("finding (b) per-block certification changed")
    if b.get("bnd8x_boundary_assessment") != dict(zip(BND_KEYS, BND_NUMBERS)) or BND.get("verdict") != "MATHEMATICALLY_VERIFIED_EXACT" or \
            b.get("i106_exact_zero_alias_estimator_note") != MBC.get("R2b_i106_exact_zero_alias_estimator_note"):
        fails.append("finding (b) bnd8x assessment or i=106 note changed")
    c = f.get(FINDING_KEYS[2], {})
    compared += 5
    if [c.get(k) for k in TABLE_KEYS] != TABLE_NUMBERS:
        fails.append("finding (c) clean-room IBP numbers changed")
    if c.get("exporter") != EXPORTER or c.get("exporter", {}).get("single_numerator_implementation") is not True:
        fails.append("finding (c) exporter audit or single-implementation disclosure changed")
    if c.get("C2_max_scaled_error_by_graph") != C2:
        fails.append("finding (c) C2 values differ from the producer's exact values")
    if c.get("exporter_controls_by_graph") != EXPORTER_CONTROLS:
        fails.append("finding (c) per-graph exporter controls changed")
    if c.get("applicable_controls_by_graph") != APPLICABLE or APPLICABLE.get("D5143") != [7, 7, 1]:
        fails.append("finding (c) applicable/vacuous exporter controls changed")
    for g in r["graphs"]:
        compared += 3
        n = g["display_name"]
        ex = g.get("exporter_numerator_checks", {})
        if ex.get("C2_max_scaled_error") != C2.get(n) or ex.get("C1_mismatches") != 0 or not (ex.get("C2_max_scaled_error", 1) <= 1e-13):
            fails.append("graph %s exporter checks differ" % n)
        if [ex.get("negative_controls_detected"), ex.get("negative_controls_attempted")] != EXPORTER_CONTROLS.get(n):
            fails.append("graph %s exporter negative controls differ" % n)
        ir = g.get("independent_review", {})
        if [ir.get("exporter_controls_applicable"), ir.get("exporter_vacuous_controls")] != ["%d/%d" % (APPLICABLE[n][0], APPLICABLE[n][1]), APPLICABLE[n][2]]:
            fails.append("graph %s independent exporter-control record differs" % n)
    dd = f.get(FINDING_KEYS[3], {})
    compared += 4
    if [dd.get(k) for k in AUDIT_KEYS] != AUDIT_NUMBERS:
        fails.append("finding (d) audit numbers changed")
    if dd.get("components_beyond_half_ulp_by_graph") != DEEP_BY_GRAPH or sum(DEEP_BY_GRAPH.values()) != 60:
        fails.append("finding (d) deep numerical-zero counts changed")
    if dd.get("deep_numerical_zero_entries") != DEEP_ENTRIES:
        fails.append("finding (d) deep numerical-zero entries changed")
    if sorted(dd.get("eps1_unavailable", {})) != sorted(EPS1_NULL) or len(EPS1_NULL) != 5:
        fails.append("finding (d) eps^1 unavailability changed")
    with localcontext() as cx:
        cx.prec = PREC
        for n, lst in DEEP_ENTRIES.items():
            for o, comp in lst:
                for ch in CHARTS:
                    compared += 1
                    e = gb[n]["values"][ch][str(o)]
                    if not ((e["numerical_zero"] is (o in (-4, -3))) and abs(D(e[comp])) <= D(e["u_abs_35d"]) * D(DEEP_BOUND)):
                        fails.append("deep numerical-zero component %s %s eps^%d %s is not within %s u_abs" % (n, ch, o, comp, DEEP_BOUND))
    for g in r["graphs"]:
        compared += 2
        ir = g.get("independent_review", {})
        n = g["display_name"]
        if [ir.get("components_beyond_half_ulp_160d_numerical_zero"), ir.get("components_beyond_half_ulp_160d_nonzero")] != [DEEP_BY_GRAPH.get(n), 0]:
            fails.append("graph %s half-ULP component counts %r" % (n, [ir.get("components_beyond_half_ulp_160d_numerical_zero"), ir.get("components_beyond_half_ulp_160d_nonzero")]))
        if ir.get("eps1_available") is (n in EPS1_NULL) or ir.get("u_shortfalls") != 0 or ir.get("replay_100d_nonzero_mismatches") != 0:
            fails.append("graph %s independent audit record changed" % n)
    e = f.get(FINDING_KEYS[4], {})
    compared += 1
    if [e.get(k) for k in CONTROL_KEYS] != CONTROL_NUMBERS:
        fails.append("finding (e) negative-control counts changed")
    uv = f.get(FINDING_KEYS[5], {})
    compared += 3
    if [uv.get(k) for k in UV_KEYS] != UV_NUMBERS:
        fails.append("finding (f) UV double-pole identity numbers changed")
    if uv.get("allow_list") != ALLOW_LIST or uv.get("statement") != UV_NOTE:
        fails.append("finding (f) allow-list or statement changed")
    compared += 1
    if uv.get("subleading_order_distinction") != SUBLEADING:
        fails.append("finding (f) subleading-order record differs from the reviewed record")
    if uv.get("proof_verdict") != "PROVEN_EXACT_ALGEBRAIC_AND_PHYSICAL_UV_POLE_IDENTITY" or \
            not all(x.get("breaks_identity_loudly") is True for x in uv.get("identity_negative_controls", [])) or len(uv.get("identity_negative_controls", [])) != 7:
        fails.append("finding (f) proof verdict or identity controls changed")
    ff = f.get(FINDING_KEYS[6], {})
    compared += 1
    if [ff.get(k) for k in OVERLAP_KEYS] != OVERLAP_NUMBERS:
        fails.append("finding (g) overlap numbers changed")
    pg = f.get(FINDING_KEYS[7], {})
    compared += 1
    if [pg.get(k) for k in PROCESS_KEYS] != PROCESS_NUMBERS:
        fails.append("finding (h) process disclosure changed")
    return fails, compared, {"deep_numerical_zero_components": sum(DEEP_BY_GRAPH.values()), "deep_bound": DEEP_BOUND,
                             "eps1_null": EPS1_NULL, "ibp_slices": TABLE_NUMBERS[0], "exporter_controls": "47/47 applicable + 1 vacuous (D5143)"}


def c_uv_identity(ctx):
    """Exact UV double-pole identity of D2743 with the published D0369/D0370 (allow-list justification)."""
    fails, compared = [], 0
    CF, CA, TF, NC, XI = Fraction(4, 3), Fraction(3), Fraction(1, 2), Fraction(3), Fraction(1)
    c2743 = Fraction(1, 2) * XI * (3 + XI) * CF * (CF - CA / 2)
    c0369 = Fraction(2, 3) * XI * CF * TF
    compared += 3
    if (c2743, c0369) != (Fraction(-4, 9), Fraction(4, 9)):
        fails.append("colour/gauge coefficients %s, %s" % (c2743, c0369))
    if c2743 / c0369 != -3 * (3 + XI) / (4 * NC) or c2743 / c0369 != -1:
        fails.append("ratio -3(3+xi)/(4 N_c) is not -1 at N_c = 3, xi = 1")
    # the identity is specific: N_c = 4 or xi = 2 break it
    if Fraction(-3) * (3 + 2) / (4 * NC) == -1 or Fraction(-3) * (3 + XI) / (4 * 4) == -1:
        fails.append("identity controls do not break the ratio")
    r = ctx.json("results.json")
    g = [x for x in r["graphs"] if x["display_name"] == "D2743"]
    if len(g) != 1:
        return fails + ["D2743 missing"], compared, {}
    g = g[0]
    cand = ALLOW_LIST[0]["candidate_string"]
    pub = ALLOW_LIST[0]["published_string"]
    with localcontext() as cx:
        cx.prec = PREC
        for ch in CHARTS:
            compared += 3
            v = g["values"][ch]
            if v["-2"]["re"] != cand:
                fails.append("D2743 %s Re(eps^-2) differs from the allow-listed value" % ch)
            if not (v["-4"]["numerical_zero"] and v["-3"]["numerical_zero"]):
                fails.append("D2743 %s eps^-2 is not the leading nonzero pole" % ch)
            ratio = D(v["-2"]["re"]) / D(pub)
            if abs(ratio + 1) > D("1e-15"):
                fails.append("D2743 %s Re(eps^-2) / published D0369 = %s, not -1 within the binary64 print" % (ch, ratio))
        for x in ALLOW_LIST:
            compared += 2
            if x["candidate_string"] != cand or x["published_string"] != pub or x["candidate_graph"] != "D2743" or x["sign_relation"] != "opposite":
                fails.append("allow-list entry %s inconsistent" % x["json_path"])
            if lcp(sigdigits(x["published_string"]), sigdigits(cand)) != 17 or len(sigdigits(x["published_string"]).rstrip("0")) != 16:
                fails.append("allow-list entry %s is not a 16-digit binary64 print agreeing in 17 characters" % x["json_path"])
        # subleading orders differ sharply from the published graphs (recorded in finding f)
        sub = r.get("findings", {}).get(FINDING_KEYS[5], {}).get("subleading_order_distinction", {})
        for ch in ("exp|mu=mt", "exp|mu2=1"):
            compared += 2
            s = sub.get(ch, {})
            if s.get("eps_m2", {}).get("D2743_re") != cand or s.get("eps_m2", {}).get("ratio_re_D2743_over_D0369") != "-1.0":
                fails.append("subleading record %s eps^-2 changed" % ch)
            dev = max(abs(D(s[o]["D2743_" + c]) / D(s[o]["D0369_D0370_" + c]) + 1) for o in ("eps_m1", "eps_0") for c in ("re", "im"))
            if dev < D("0.05"):
                fails.append("D2743 and D0369 do not differ at eps^-1/eps^0 in %s" % ch)
            if s["eps_m1"]["D2743_re"] != g["values"][ch]["-1"]["re"] or s["eps_0"]["D2743_im"] != g["values"][ch]["0"]["im"]:
                fails.append("subleading record %s does not match the D2743 values" % ch)
    return fails, compared, {"coefficients": "D2743 -4/9, D0369/D0370 +4/9 (x I_s/(16 pi^2)^2)", "ratio": "-3(3+xi)/(4 N_c) = -1 at N_c = 3, xi = 1",
                             "charts": 4, "allow_list_entries": len(ALLOW_LIST)}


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
    return fails, compared, {"entries": n, "rule": "Decimal(u_abs) >= Decimal.from_float(float(u_abs)) >= Decimal(u_abs_35d) > 0; sum of printed parts <= u_abs_35d within 4-digit print rounding; u_rel = u_abs_35d/|z| within print rounding; none of the 6 graphs is an algebraic zero",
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
                             "target_orders": "eps^-8..eps^1 where available (eps^-8..eps^0 for D348, D667, D2743, D5070, D5143)",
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


# ---------------------------------------------------------------- overlap guard (exact 4-entry allow-list)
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


def allow_listed(rel, digits, best, bl):
    """A match is explained only by the reviewed allow-list: the allow-listed file, the exact published digits,
    17 common characters, and the 4 chart copies of D2743 Re(eps^-2) as the only closest components."""
    files = {x["file"] for x in ALLOW_LIST}
    pub = {sigdigits(x["published_string"]) for x in ALLOW_LIST}
    return (len(ALLOW_LIST) == 4 and rel in files and digits in pub and best == 17 and len(bl) == 4
            and all(x[0] == "D2743" and x[2] == "-2" and x[3] == "re" for x in bl))


def scan_bytes(rel, b, prefixes):
    """Return (unexplained matches [...], allow-listed matches [...], max digits below the threshold, near count)."""
    run = re.compile(rb"[0-9.]{16,}")
    matches, allowed, maxc, near = [], [], 0, 0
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
            if allow_listed(rel, t, best, bl):
                allowed.append("%s:D2743:eps^-2:re:%d digits" % (rel, best))
            else:
                matches += ["%s:%s:%s:eps^%s:%s:%d digits" % (rel, x[0], x[1], x[2], x[3], best) for x in bl]
        else:
            maxc = max(maxc, best)
            near += 1
    return matches, allowed, maxc, near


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


def json_path_value(doc, path):
    m = re.match(r"^ledger\.graphs\[(\d+)\]\.v\.([^\[]+)\[(\d+)\]\[(\d+)\]$", path)
    if not m:
        raise KeyError(path)
    g = doc["ledger"]["graphs"][int(m.group(1))]
    return g, g["v"][m.group(2)][int(m.group(3))][int(m.group(4))]


def overlap_scan(results, files, keys):
    prefixes = {}
    for x in our_components(results):
        prefixes.setdefault(x[4][:15], []).append(x)
    matches, allowed, maxc, near, coll, gz_bad, n = [], [], 0, 0, 0, 0, 0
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
        u, al, m, k = scan_bytes(rel, b, prefixes)
        matches += u
        allowed += al
        maxc = max(maxc, m)
        near += k
    # the allow-listed occurrences must sit exactly at the reviewed JSON paths
    path_fails = []
    for x in ALLOW_LIST:
        if x["file"] in files:
            try:
                g, v = json_path_value(json.loads(files[x["file"]].decode("utf-8")), x["json_path"])
                if v != x["published_string"] or g.get("name") != x["published_graph"] or g.get("stable_id") != x["published_stable_id"] or g.get("cell") != x["published_cell"]:
                    path_fails.append(x["json_path"])
            except Exception:
                path_fails.append(x["json_path"])
    return {"files_scanned": n, "gzip_unreadable": gz_bad, "matches_above_16_digits": len(matches) + len(allowed),
            "allow_listed_matches_above_16_digits": len(allowed), "unexplained_matches_above_16_digits": len(matches), "matches": matches[:20],
            "allow_list_path_mismatches": path_fails,
            "max_common_significant_digits_elsewhere": maxc, "near_coincidences_15_to_16_digits": near, "dashboard_key_collisions": coll}


def c_overlap(ctx):
    fails, compared = [], 0
    r = ctx.json("results.json")
    keys = {(g["key"]["stable_id"], g["key"]["cell"]) for g in r["graphs"]}
    compared += 3
    if keys & {tuple(k) for k in PREVIOUS_KEYS}:
        fails.append("graph-ID overlap: a graph of this package is already published by an M8fe7e9b8b1 package")
    if keys & {tuple(k) for k in BATCH_B2_KEYS} or not {tuple(k) for k in BATCH_B2_KEYS} <= {tuple(k) for k in PREVIOUS_KEYS} or len(BATCH_B2_KEYS) != 3:
        fails.append("graph-ID overlap with benchmarks/m8fe7e9b8b1-batchB2-5line-3graphs")
    if len(ALLOW_LIST) != 4 or r.get("allow_list") != ALLOW_LIST or len({(x["file"], x["json_path"]) for x in ALLOW_LIST}) != 4:
        fails.append("allow-list is not the exact 4 reviewed entries")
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
    compared += 5
    rec = [z.get(k) for k in OVERLAP_KEYS]
    if rec != OVERLAP_NUMBERS:
        fails.append("recorded overlap census %s differs from the pinned census" % rec)
    if z.get("files_scanned", 0) < 6000 or z.get("files_scanned") != CATALOGUE_OVERLAP["files_scanned"]:
        fails.append("recorded overlap census covers too few files")
    if z.get("previously_published_family_keys") != len(PREVIOUS_KEYS) or len(PREVIOUS_KEYS) != 69:
        fails.append("recorded previously published family keys changed")
    if z.get("match_threshold_significant_digits") != NEAR_MAX + 1:
        fails.append("recorded match threshold changed")
    if z.get("allow_list_entries") != 4:
        fails.append("recorded allow-list size changed")
    measured = {"previously_published_keys_disjoint": not (keys & {tuple(k) for k in PREVIOUS_KEYS}),
                "previously_published_keys": len(PREVIOUS_KEYS), "batch_B2_keys_disjoint": not (keys & {tuple(k) for k in BATCH_B2_KEYS}),
                "allow_list_entries": len(ALLOW_LIST), "internal_matches_above_16_digits": internal,
                "recorded_census": dict(zip(OVERLAP_KEYS, rec))}
    if "v" not in _TREE:
        _TREE["v"] = tree_files()
    tf = _TREE["v"]
    in_tree = False
    if ctx.extra:
        tree = overlap_scan(r, dict(ctx.extra), keys)
    elif tf is None:
        measured["tree_scan"] = "not available (standalone copy); pinned keys, allow-list and recorded census checked"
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
    measured["tree_scan"] = dict(tree)
    compared += 5
    if tree["unexplained_matches_above_16_digits"]:
        fails.append("overlap guard: %d unexplained matches above 16 digits, e.g. %s" % (tree["unexplained_matches_above_16_digits"], tree["matches"][:3]))
    if tree["allow_listed_matches_above_16_digits"] > 4 or (in_tree and tree["allow_listed_matches_above_16_digits"] != 4):
        fails.append("overlap guard: %d allow-listed matches (exactly 4 expected in the repository)" % tree["allow_listed_matches_above_16_digits"])
    if tree["allow_list_path_mismatches"] or (in_tree and not all(x["file"] in tf[0] for x in ALLOW_LIST)):
        fails.append("overlap guard: allow-listed values are not at the reviewed JSON paths: %s" % tree["allow_list_path_mismatches"])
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
    ("uv_double_pole_identity", c_uv_identity),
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
        files["MANIFEST.sha256"] = "".join("%s  %s\n" % (sha(files[p]), p) for p in sorted(FILES) if p in files).encode()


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


def bump(name, ch, o, comp, values=True):
    def f(r):
        e = graph(r, name)["values"][ch][o]
        e[comp] = bump_last_digit(e[comp])
    return f


def inj_value(files):
    edit_results(files, bump("D348", "raw|mu=mt", "0", "re"), values=False)


def inj_value_resigned(files):
    edit_results(files, bump("D570", "exp|mu=mt", "-1", "im"))


def inj_value_resigned_gg(files):
    edit_results(files, bump("D5070", "exp|mu2=1", "0", "re"))


def inj_value_resigned_d2743(files):
    edit_results(files, bump("D2743", "raw|mu2=1", "-1", "re"))


def inj_u_minus_1ulp(files):
    def f(r):
        e = graph(r, "D5143")["values"]["raw|mu=mt"]["-1"]
        e["u_abs"] = minus_one_ulp(e["u_abs"])
    edit_results(files, f)


def inj_parts_inflated(files):
    def f(r):
        e = graph(r, "D348")["values"]["raw|mu2=1"]["0"]
        e["parts"][sorted(e["parts"])[0]] = format(D(e["u_abs_35d"]) * 2, ".3e")
    edit_results(files, f)


def inj_u_rel(files):
    edit_results(files, lambda r: graph(r, "D667")["values"]["raw|mu=mt"]["0"].__setitem__("u_rel", "9.999e-40"))


def inj_zero_floor(files):
    def f(r):
        e = first_zero(r)
        e["re"] = format(D(e["u_abs_35d"]) * 2, ".45e")
    edit_results(files, f)


def inj_zero_flag(files):
    edit_results(files, lambda r: first_zero(r).__setitem__("numerical_zero", False))


def inj_zero_flag_set(files):
    def f(r):
        e = graph(r, "D348")["values"]["exp|mu=mt"]["0"]
        e["numerical_zero"] = True
        e["u_rel"] = None
    edit_results(files, f)


def inj_deep_zero_bound(files):
    def f(r):
        e = graph(r, "D667")["values"]["exp|mu2=1"]["-3"]
        e["re"] = format(D(e["u_abs_35d"]) / 2, ".45e")
    edit_results(files, f)


def inj_deep_zero_gg(files):
    def f(r):
        e = graph(r, "D2743")["values"]["raw|mu=mt"]["-2"]
        e["im"] = format(D(e["u_abs_35d"]) / 3, ".45e")
    edit_results(files, f)


def inj_transport(files):
    edit_results(files, lambda r: shift(graph(r, "D348")["values"]["exp|mu2=1"]["0"], "im", 50))


def inj_transport_eps1(files):
    edit_results(files, lambda r: shift(graph(r, "D570")["eps1_beyond_science_orders"]["raw|mu2=1"], "re", 50))


def inj_transport_gg(files):
    edit_results(files, lambda r: shift(graph(r, "D5143")["values"]["raw|mu=mt"]["-1"], "re", 50))


def inj_missing_graph(files):
    edit_results(files, lambda r: r["graphs"].pop())


def inj_duplicate_graph(files):
    edit_results(files, lambda r: r["graphs"].__setitem__(-1, json.loads(json.dumps(r["graphs"][0]))))


def inj_cell_swap(files):
    edit_results(files, lambda r: graph(r, "D570")["key"].__setitem__("cell", "gg-two_loop_born-0"))


def inj_graph_id_overlap(files):
    def f(r):
        g = graph(r, "D2743")
        g["key"]["stable_id"], g["key"]["cell"] = PREVIOUS_KEYS[0][0], PREVIOUS_KEYS[0][1]
    edit_results(files, f)


def inj_graph_id_overlap_b2(files):
    def f(r):
        g = graph(r, "D348")
        g["key"]["stable_id"], g["key"]["cell"] = BATCH_B2_KEYS[0][0], BATCH_B2_KEYS[0][1]
    edit_results(files, f)


def inj_internal_duplicate_value(files):
    def f(r):
        src = graph(r, "D348")["values"]["raw|mu=mt"]["0"]
        graph(r, "D667")["values"]["raw|mu=mt"]["0"]["re"] = src["re"]
    edit_results(files, f)


def inj_cross_id_copy(files):
    v = nonzero_value(files, "D348", "exp|mu=mt", "-2", "re")
    return {"benchmarks/zz-injected-other-package/results.json": json.dumps(
        {"graphs": [{"display_name": "D9999", "values": {"exp|mu=mt": {"-2": {"re": v, "im": "0"}}}}]}).encode()}


def inj_cross_id_copy_gz(files):
    v = nonzero_value(files, "D5143", "raw|mu2=1", "-1", "im")
    return {"benchmarks/zz-injected-other-package/fixtures/values.json.gz": gzip.compress(("[\"%s\"]" % v).encode())}


def inj_cross_id_copy_dashboard(files):
    v = nonzero_value(files, "D667", "raw|mu=mt", "0", "im")
    return {"dashboard/zz-injected.json": ("{\"x\": \"%s\"}" % v).encode()}


def inj_cross_id_copy_negated(files):
    v = nonzero_value(files, "D5070", "exp|mu=mt", "0", "re")
    neg = v[1:] if v.startswith("-") else "-" + v
    return {"benchmarks/zz-injected-sign/results.json": ("[\"%s\"]" % neg).encode()}


def inj_cross_id_copy_short(files):
    """A 17-significant-digit (binary64-style, zero padded) print of a D348 component."""
    v = nonzero_value(files, "D348", "raw|mu=mt", "-1", "re")
    mant, ex = v.lstrip("-").split("e")
    digits = mant.replace(".", "")[:17]
    return {"benchmarks/zz-injected-short/results.json": ("[\"%s.%s000000e%s\"]" % (digits[0], digits[1:], ex)).encode()}


def inj_cross_id_eps1(files):
    r = json.loads(files["results.json"])
    v = graph(r, "D570")["eps1_beyond_science_orders"]["exp|mu=mt"]["re"]
    return {"benchmarks/zz-injected-eps1/data.txt": v.encode()}


def inj_cross_id_near_17(files):
    v = nonzero_value(files, "D667", "exp|mu=mt", "-1", "im")
    mant, ex = v.lstrip("-").split("e")
    digits = mant.replace(".", "")
    alt = digits[:17] + ("1" if digits[17] != "1" else "2") + digits[18:]
    return {"benchmarks/zz-injected-near/results.json": ("[\"%s.%se%s\"]" % (alt[0], alt[1:], ex)).encode()}


def inj_allow_value_elsewhere(files):
    """The allow-listed published value printed by an un-allow-listed (virtual) file: a cross-ID copy outside the allow-list."""
    return {"benchmarks/zz-injected-unlisted/results.json": ("[\"%s\"]" % ALLOW_LIST[0]["published_string"]).encode()}


def inj_allow_file_other_component(files):
    """The allow-listed file prints another D2743 component (eps^-1): not covered by the allow-list."""
    v = nonzero_value(files, "D2743", "exp|mu=mt", "-1", "im")
    return {ALLOW_LIST[0]["file"]: ("[\"%s\"]" % v).encode()}


def inj_allow_file_near_17(files):
    """A 17-digit near match of D2743 Re(eps^-2) in the allow-listed file that is not the reviewed zero-padded print."""
    v = ALLOW_LIST[0]["candidate_string"]
    mant, ex = v.lstrip("-").split("e")
    digits = mant.replace(".", "")
    alt = digits[:17] + ("1" if digits[17] != "1" else "2") + "7" * 10
    return {ALLOW_LIST[0]["file"]: ("[\"%s.%se%s\"]" % (alt[0], alt[1:], ex)).encode()}


def inj_allow_file_fifth_copy(files):
    """The allow-listed file holds a fifth copy of the published value (only 4 entries are reviewed)."""
    return {ALLOW_LIST[0]["file"]: ("[%s]" % ", ".join(["\"%s\"" % ALLOW_LIST[0]["published_string"]] * 5)).encode()}


def inj_allow_path_moved(files):
    """The allow-listed file exists but the published value is no longer at the reviewed JSON paths."""
    doc = {"ledger": {"graphs": [{"name": "D9999", "v": {}}]}, "x": [ALLOW_LIST[0]["published_string"]]}
    return {ALLOW_LIST[0]["file"]: json.dumps(doc).encode()}


def inj_key_collision(files):
    k = STABLE_IDS["D348"]
    return {"benchmarks/zz-injected-moves/catalogue_entries.json": json.dumps({"dashboard_moves": {"graphs": [{"stable_id": k[0], "cell": k[1]}]}}).encode()}


def inj_unexplained_census(files):
    edit_results(files, lambda r: r["zero_overlap"].__setitem__("unexplained_matches_above_16_digits", 1))


def inj_allowed_census(files):
    edit_results(files, lambda r: r["zero_overlap"].__setitem__("allow_listed_matches_above_16_digits", 5))


def inj_b2_census(files):
    edit_results(files, lambda r: r["zero_overlap"].__setitem__("graph_id_overlap_with_batchB2_package", 1))


def inj_near_max(files):
    edit_results(files, lambda r: r["zero_overlap"].__setitem__("max_common_significant_digits_elsewhere", 17))


def inj_graph_id_census(files):
    edit_results(files, lambda r: r["zero_overlap"].__setitem__("graph_id_overlap", 1))


def inj_files_scanned(files):
    edit_results(files, lambda r: r["zero_overlap"].__setitem__("files_scanned", 3960))


def inj_allow_list_extended(files):
    def f(r):
        x = json.loads(json.dumps(r["allow_list"][0]))
        x["json_path"] = "ledger.graphs[96].v.exp|mu=mt[2][0]"
        r["allow_list"].append(x)
    edit_results(files, f)


def inj_allow_list_altered(files):
    edit_results(files, lambda r: r["allow_list"][1].__setitem__("file", "benchmarks/gg-light-massless72/results.json"))


def inj_catalogue_allow_list(files):
    edit_json(files, "catalogue_entries.json", lambda c: c["labels"]["allow_list"].pop())


def inj_uv_sign_flip(files):
    def f(r):
        e = graph(r, "D2743")["values"]["exp|mu2=1"]["-2"]
        e["re"] = e["re"].lstrip("-")
    edit_results(files, f)


def inj_uv_note(files):
    edit_results(files, lambda r: r.__setitem__("uv_double_pole_identity", r["uv_double_pole_identity"].replace("= -1 at N_c = 3", "= -4/9 at N_c = 3")))


def inj_uv_finding(files):
    edit_results(files, lambda r: r["findings"][FINDING_KEYS[5]].__setitem__("ratio_SU3_feynman", "-4/9"))


def inj_uv_subleading(files):
    edit_results(files, lambda r: r["findings"][FINDING_KEYS[5]]["subleading_order_distinction"]["exp|mu=mt"]["eps_m1"].__setitem__(
        "D0369_D0370_re", r["findings"][FINDING_KEYS[5]]["subleading_order_distinction"]["exp|mu=mt"]["eps_m1"]["D2743_re"].lstrip("-")))


def inj_readme_uv(files):
    files["README.md"] = files["README.md"].replace(UV_NOTE.encode("utf-8"), b"(UV identity removed)")
    resign(files)


def inj_readme_allow_row(files):
    x = ALLOW_LIST[2]
    edit_readme(files, "| `%s` | `%s` |" % (x["file"], x["json_path"].replace("|", "\\|")), "| `%s` | `moved` |" % x["file"])


def inj_missing_label(files):
    edit_results(files, lambda r: r.__setitem__("standing_labels", r["standing_labels"][:-1]))


def inj_standing_label_altered(files):
    edit_results(files, lambda r: r["standing_labels"].__setitem__(7, r["standing_labels"][7].replace("60 deep", "24 deep")))


def inj_superseded_label(files):
    def f(r):
        r["standing_labels"][8] = r["superseded_labels"]["standing_label_9_of_original_release_record"]
        for g in r["graphs"]:
            g["labels"] = r["standing_labels"]
    edit_results(files, f)


def inj_superseded_d2743(files):
    edit_results(files, lambda r: graph(r, "D2743")["additional_labels"].__setitem__(
        2, r["superseded_labels"]["D2743_additional_label_of_original_release_record"]))


def inj_graph_label(files):
    def f(r):
        r["graphs"][1]["labels"] = r["graphs"][1]["labels"][1:]
    edit_results(files, f)


def inj_additional_dropped(files):
    edit_results(files, lambda r: graph(r, "D2743").__setitem__("additional_labels", graph(r, "D2743")["additional_labels"][:-1]))


def inj_additional_altered(files):
    def f(r):
        g = graph(r, "D348")
        g["additional_labels"][1] = g["additional_labels"][1].replace("null/unavailable", "available")
    edit_results(files, f)


def inj_readme_label(files):
    edit_readme(files, STANDING_LABELS[6], "(label removed)")


def inj_readme_note(files):
    edit_readme(files, STANDING_NOTES[4], "(note removed)")


def inj_readme_additional(files):
    edit_readme(files, ADDITIONAL_LABELS["D667"][1], "(label removed)", after="#### D667")


def inj_readme_scope(files):
    files["README.md"] = files["README.md"].replace(SCOPE_NOTE.encode("utf-8"), b"(scope note removed)")
    resign(files)


def inj_readme_review_failed(files):
    edit_readme(files, FAILED_LISTS["review_failed_or_unmet_first"][5], "(item removed)")


def inj_readme_addendum_failed(files):
    edit_readme(files, FAILED_LISTS["addendum_failed_or_unmet_first"][1], "(item removed)")


def inj_readme_producer_failed(files):
    edit_readme(files, FAILED_LISTS["producer_failed_or_unmet_first"][13], "(item removed)")


def inj_readme_failed_section_moved(files):
    t = files["README.md"].decode("utf-8")
    t = t.replace("## failed_or_unmet_first\n", "### failed_or_unmet_first\n", 1)
    files["README.md"] = t.encode("utf-8")
    resign(files)


def inj_catalogue_labels(files):
    edit_json(files, "catalogue_entries.json", lambda c: c["labels"]["additional_labels_by_graph"]["D348"].pop())


def inj_catalogue_failed(files):
    edit_json(files, "catalogue_entries.json", lambda c: c["labels"].pop("addendum_failed_or_unmet_first"))


def inj_catalogue_overlap(files):
    edit_json(files, "catalogue_entries.json", lambda c: c["labels"]["cross_id_overlap"].__setitem__("unexplained_matches_above_16_digits", 2))


def inj_catalogue_bnd(files):
    edit_json(files, "catalogue_entries.json", lambda c: c["labels"]["bnd8x_boundary_assessment"].__setitem__("verdict", "PLAUSIBLE"))


def inj_review_failed(files):
    edit_results(files, lambda r: r["review_failed_or_unmet_first"].pop(0))


def inj_addendum_failed(files):
    edit_results(files, lambda r: r["addendum_failed_or_unmet_first"].pop(0))


def inj_prior_attempt_failed(files):
    edit_results(files, lambda r: r["prior_release_attempt_failed_or_unmet_first"].pop(0))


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


def inj_mbc_record(files):
    edit_results(files, lambda r: r["master_bank_certification_record"].__setitem__("R2a_A5_mismatches", 1))


def inj_bnd_record(files):
    edit_results(files, lambda r: r["bnd8x_boundary_assessment"].__setitem__("verdict", "PLAUSIBLE"))


def inj_disposition(files):
    edit_results(files, lambda r: graph(r, "D570").__setitem__("disposition", "release"))


def inj_graph_chart(files):
    edit_results(files, lambda r: graph(r, "D348").__setitem__("integral_chart", "FamHeavy"))


def inj_graph_top(files):
    edit_results(files, lambda r: graph(r, "D570")["five_line_masks"].pop())


def inj_graph_allow_count(files):
    edit_results(files, lambda r: graph(r, "D5070").__setitem__("allow_listed_cross_id_matches", 4))


def inj_eps_m5(files):
    def f(r):
        e = graph(r, "D2743")["vanishing_orders_m8_to_m5"]["raw|mu=mt"]["-5"]
        e["re"] = format(D(e["u_abs_35d"]) * 3, ".45e")
    edit_results(files, f)


def inj_science_order_missing(files):
    edit_results(files, lambda r: graph(r, "D667")["values"]["exp|mu=mt"].pop("-4"))


def inj_eps1_fabricated(files):
    edit_results(files, lambda r: graph(r, "D2743").__setitem__("eps1_beyond_science_orders", json.loads(json.dumps(graph(r, "D570")["eps1_beyond_science_orders"]))))


def inj_eps1_dropped(files):
    edit_results(files, lambda r: graph(r, "D570").__setitem__("eps1_beyond_science_orders", None))


def inj_eps1_note(files):
    edit_results(files, lambda r: graph(r, "D5143").__setitem__("eps1_note", None))


def inj_schema(files):
    edit_results(files, lambda r: r.__setitem__("schema", PREFIX + "/results/v0"))


def inj_finding(files):
    edit_results(files, lambda r: r["findings"].pop(FINDING_KEYS[3]))


def inj_finding_uv_dropped(files):
    edit_results(files, lambda r: r["findings"].pop(FINDING_KEYS[5]))


def inj_bank_numbers(files):
    edit_results(files, lambda r: r["findings"][FINDING_KEYS[1]].__setitem__("ode_shortfalls_against_propagated_allowance", 1))


def inj_bnd_finding(files):
    edit_results(files, lambda r: r["findings"][FINDING_KEYS[1]]["bnd8x_boundary_assessment"].__setitem__("k4_i98_digits", 60.35))


def inj_ibp_slices(files):
    edit_results(files, lambda r: r["findings"][FINDING_KEYS[2]]["ibp_slices_per_graph"].__setitem__("D570", 2))


def inj_single_exporter(files):
    edit_results(files, lambda r: r["findings"][FINDING_KEYS[2]]["exporter"].__setitem__("single_numerator_implementation", False))


def inj_exporter_controls(files):
    edit_results(files, lambda r: graph(r, "D5143")["exporter_numerator_checks"].__setitem__("negative_controls_detected", 8))


def inj_vacuous_control(files):
    edit_results(files, lambda r: graph(r, "D5143")["independent_review"].__setitem__("exporter_vacuous_controls", 0))


def inj_c2_changed(files):
    edit_results(files, lambda r: graph(r, "D5143")["exporter_numerator_checks"].__setitem__("C2_max_scaled_error", 2.3e-14))


def inj_deep_count(files):
    edit_results(files, lambda r: graph(r, "D667")["independent_review"].__setitem__("components_beyond_half_ulp_160d_numerical_zero", 0))


def inj_deep_finding(files):
    edit_results(files, lambda r: r["findings"][FINDING_KEYS[3]]["components_beyond_half_ulp_by_graph"].__setitem__("D5143", 0))


def inj_audit_numbers(files):
    edit_results(files, lambda r: r["findings"][FINDING_KEYS[3]].__setitem__("components_gt_half_ulp_160d_nonzero", 1))


def inj_control_count(files):
    edit_results(files, lambda r: r["findings"][FINDING_KEYS[4]].__setitem__("reviewer_controls_fired", 5))


def inj_overlap_finding(files):
    edit_results(files, lambda r: r["findings"][FINDING_KEYS[6]].__setitem__("max_common_significant_digits_elsewhere", 18))


def inj_overlap_finding_allowed(files):
    edit_results(files, lambda r: r["findings"][FINDING_KEYS[6]].__setitem__("allow_listed_matches_above_16_digits", 0))


def inj_scope(files):
    edit_results(files, lambda r: r["findings"][FINDING_KEYS[0]].__setitem__("famid_5line_public_after", 6))


def inj_qqbar_closure(files):
    edit_results(files, lambda r: r["findings"][FINDING_KEYS[0]].__setitem__("qqbar_famid_5line_public_after", 3))


def inj_process(files):
    edit_results(files, lambda r: r["findings"][FINDING_KEYS[7]].__setitem__("remote_runs", 1))


def inj_counts(files):
    edit_json(files, "identity.json", lambda d: d["dashboard_counts"]["after"].__setitem__("total_complete", 2463))


def inj_pending(files):
    edit_json(files, "identity.json", lambda d: d["pending_moves_of_previous_packages"].pop())


def inj_family_census(files):
    edit_json(files, "identity.json", lambda d: d["family_census"].__setitem__("public_after", 72))


def inj_dashboard_move(files):
    edit_json(files, "catalogue_entries.json", lambda c: c["dashboard_moves"]["graphs"][0].__setitem__("to", "complete"))


def inj_hygiene_tag(files):
    edit_readme(files, "Independent reviewer: **Gemini 4 Neon**", "Independent reviewer: **Gemini 4 Neon** (neon" "-v43)")


def inj_hygiene_alias(files):
    edit_readme(files, "## Overlap audit", "## Overlap audit (see B" "1/out)")


def inj_hygiene_path(files):
    edit_results(files, lambda r: r.__setitem__("point", r["point"] + " (see /" "home/x)"))


def inj_hygiene_scheme(files):
    edit_results(files, lambda r: r.__setitem__("quantity", r["quantity"] + " (H" "V)"))


def inj_hygiene_release_dir(files):
    edit_results(files, lambda r: r.__setitem__("orders", r["orders"] + " (see release-" "worktrees)"))


def inj_hygiene_coauthor(files):
    edit_readme(files, "## Verification", "Co-" "Authored-By: someone\n\n## Verification")


def inj_hygiene_internal_tag(files):
    edit_results(files, lambda r: r.__setitem__("scope", r["scope"] + " (nat" "ive run)"))


def inj_input_pin(files):
    man = json.loads(files["manifest.json"])
    k = sorted(man["inputs_sha256"])[0]
    man["inputs_sha256"][k] = "0" * 64
    files["manifest.json"] = dump(man)
    if "MANIFEST.sha256" in files:
        files["MANIFEST.sha256"] = "".join("%s  %s\n" % (sha(files[p]), p) for p in sorted(FILES) if p in files).encode()


def inj_addendum_pin(files):
    man = json.loads(files["manifest.json"])
    man["inputs_sha256"].pop("review_addendum")
    files["manifest.json"] = dump(man)
    if "MANIFEST.sha256" in files:
        files["MANIFEST.sha256"] = "".join("%s  %s\n" % (sha(files[p]), p) for p in sorted(FILES) if p in files).encode()


INJECTS = {
    "manifest_tamper": (inj_manifest, "README.md changed without re-pinning"),
    "value_tamper": (inj_value, "last digit of one D348 Re changed, MANIFEST re-pinned, value digests not"),
    "value_tamper_resigned": (inj_value_resigned, "last digit of one D570 Im changed and every digest re-pinned (producer digests pinned in the verifier)"),
    "value_tamper_resigned_gg": (inj_value_resigned_gg, "last digit of one D5070 Re changed and every digest re-pinned"),
    "value_tamper_resigned_d2743": (inj_value_resigned_d2743, "last digit of one D2743 Re changed and every digest re-pinned"),
    "u_abs_minus_1ulp": (inj_u_minus_1ulp, "printed u_abs of D5143 raw|mu=mt eps^-1 lowered by one unit in the last place"),
    "allowance_parts_inflated": (inj_parts_inflated, "one allowance part of D348 set to twice u_abs_35d"),
    "u_rel_altered": (inj_u_rel, "u_rel of D667 raw|mu=mt eps^0 replaced"),
    "zero_floor_breach": (inj_zero_floor, "numerical zero moved to twice its allowance"),
    "zero_flag_flip": (inj_zero_flag, "numerical_zero flag cleared on a numerical zero"),
    "zero_flag_set": (inj_zero_flag_set, "numerical_zero flag set on the nonzero D348 exp|mu=mt eps^0 entry"),
    "deep_zero_bound_breach": (inj_deep_zero_bound, "disclosed deep numerical zero D667 exp|mu2=1 eps^-3 Re set to half its allowance"),
    "deep_zero_bound_breach_gg": (inj_deep_zero_gg, "disclosed deep numerical-zero component D2743 raw|mu=mt eps^-2 Im set to a third of its allowance"),
    "chart_transport_break": (inj_transport, "D348 exp|mu2=1 eps^0 Im shifted by 50 u_abs, all digests re-pinned"),
    "eps1_transport_break": (inj_transport_eps1, "D570 raw|mu2=1 eps^1 Re shifted by 50 u_abs"),
    "gg_transport_break": (inj_transport_gg, "D5143 raw|mu=mt eps^-1 Re shifted by 50 u_abs"),
    "missing_graph": (inj_missing_graph, "last graph removed"),
    "duplicate_graph": (inj_duplicate_graph, "last graph replaced by a copy of the first"),
    "cell_count_swap": (inj_cell_swap, "D570 relabelled as gg"),
    "graph_id_overlap": (inj_graph_id_overlap, "D2743 rekeyed to a graph already published by an M8fe7e9b8b1 package"),
    "graph_id_overlap_batchB2": (inj_graph_id_overlap_b2, "D348 rekeyed to a graph of benchmarks/m8fe7e9b8b1-batchB2-5line-3graphs"),
    "internal_duplicate_value": (inj_internal_duplicate_value, "D667 raw|mu=mt eps^0 Re replaced by the D348 value"),
    "cross_id_copy": (inj_cross_id_copy, "a D348 value printed by another (virtual) package"),
    "cross_id_copy_gzip": (inj_cross_id_copy_gz, "a D5143 value hidden in a gzip fixture"),
    "cross_id_copy_dashboard": (inj_cross_id_copy_dashboard, "a D667 value printed in a (virtual) dashboard file"),
    "cross_id_copy_negated": (inj_cross_id_copy_negated, "a D5070 value printed with the opposite sign by another package"),
    "cross_id_copy_17_digit_print": (inj_cross_id_copy_short, "a zero-padded 17-significant-digit print of a D348 value"),
    "cross_id_copy_eps1": (inj_cross_id_eps1, "a D570 supplementary eps^1 value printed in a plain-text file"),
    "cross_id_near_match_17_digits": (inj_cross_id_near_17, "a number agreeing with a D667 component in 17 significant digits"),
    "unlisted_copy_of_allow_listed_value": (inj_allow_value_elsewhere, "the allow-listed D0369/D0370 value printed by an un-allow-listed (virtual) file"),
    "allow_file_other_d2743_component": (inj_allow_file_other_component, "the allow-listed file prints a D2743 eps^-1 component not covered by the allow-list"),
    "allow_file_17_digit_near_match": (inj_allow_file_near_17, "a 17-digit near match of D2743 Re(eps^-2) in the allow-listed file that is not the reviewed print"),
    "allow_file_fifth_copy": (inj_allow_file_fifth_copy, "a fifth copy of the allow-listed value (only 4 reviewed entries)"),
    "allow_value_off_reviewed_path": (inj_allow_path_moved, "the allow-listed value is no longer at the reviewed JSON paths"),
    "dashboard_key_collision": (inj_key_collision, "another package's dashboard moves name the key of D348"),
    "unexplained_census_altered": (inj_unexplained_census, "recorded unexplained matches above 16 digits set to 1"),
    "allow_listed_census_altered": (inj_allowed_census, "recorded allow-listed matches set to 5"),
    "batchB2_overlap_census_altered": (inj_b2_census, "recorded graph-ID overlap with batch B2 set to 1"),
    "near_threshold_altered": (inj_near_max, "recorded maximum agreement set to 17 digits"),
    "graph_id_census_altered": (inj_graph_id_census, "recorded graph-ID overlap set to 1"),
    "files_scanned_altered": (inj_files_scanned, "recorded scan reduced to the benchmarks/ directory"),
    "allow_list_extended": (inj_allow_list_extended, "a fifth allow-list entry added to results.json"),
    "allow_list_altered": (inj_allow_list_altered, "the file of one allow-list entry changed in results.json"),
    "catalogue_allow_list_altered": (inj_catalogue_allow_list, "one allow-list entry removed from catalogue_entries.json"),
    "uv_identity_sign_flip": (inj_uv_sign_flip, "D2743 exp|mu2=1 Re(eps^-2) sign flipped, digests re-pinned"),
    "uv_identity_note_altered": (inj_uv_note, "UV identity statement claims a ratio of -4/9"),
    "uv_identity_finding_altered": (inj_uv_finding, "finding (f) SU(3) Feynman-gauge ratio set to -4/9"),
    "uv_subleading_record_altered": (inj_uv_subleading, "finding (f) claims D0369 eps^-1 equals minus D2743 eps^-1"),
    "readme_uv_identity_missing": (inj_readme_uv, "UV identity statement removed from README.md"),
    "readme_allow_list_row_altered": (inj_readme_allow_row, "one allow-list row of the README table altered"),
    "missing_standing_label": (inj_missing_label, "ninth standing label removed from results.json"),
    "standing_label_altered": (inj_standing_label_altered, "deep numerical-zero standing label changed from 60 to 24"),
    "superseded_standing_label_reinstated": (inj_superseded_label, "superseded original standing label 9 put back in force"),
    "superseded_d2743_label_reinstated": (inj_superseded_d2743, "superseded original D2743 routing label put back in force"),
    "graph_label_dropped": (inj_graph_label, "D570 drops its first standing label"),
    "additional_label_dropped": (inj_additional_dropped, "D2743 drops its UV-identity label"),
    "additional_label_altered": (inj_additional_altered, "D348 eps^1 label changed from null/unavailable to available"),
    "readme_label_missing": (inj_readme_label, "single numerator exporter standing label removed from README.md"),
    "readme_standing_note_missing": (inj_readme_note, "deep numerical-zero standing note removed from README.md"),
    "readme_additional_label_missing": (inj_readme_additional, "one label removed from the README section of D667"),
    "readme_scope_note_missing": (inj_readme_scope, "scope note removed from README.md"),
    "readme_review_failed_missing": (inj_readme_review_failed, "eps^1 item removed from the README review failed_or_unmet_first list"),
    "readme_addendum_failed_missing": (inj_readme_addendum_failed, "ratio item removed from the README addendum failed_or_unmet_first list"),
    "readme_producer_failed_missing": (inj_readme_producer_failed, "D5143 exporter item removed from the README producer list"),
    "readme_failed_section_demoted": (inj_readme_failed_section_moved, "README failed_or_unmet_first section no longer the first section"),
    "catalogue_labels_altered": (inj_catalogue_labels, "one D348 label removed from catalogue_entries.json"),
    "catalogue_failed_list_dropped": (inj_catalogue_failed, "addendum failed_or_unmet_first removed from catalogue_entries.json"),
    "catalogue_overlap_altered": (inj_catalogue_overlap, "catalogue_entries.json overlap record claims 2 unexplained matches"),
    "catalogue_bnd8x_altered": (inj_catalogue_bnd, "catalogue_entries.json bnd8x verdict changed"),
    "review_failed_list_altered": (inj_review_failed, "first review failed_or_unmet_first item removed"),
    "addendum_failed_list_altered": (inj_addendum_failed, "first addendum failed_or_unmet_first item removed"),
    "prior_attempt_failed_list_altered": (inj_prior_attempt_failed, "first item of the prior release attempt record removed"),
    "producer_failed_list_altered": (inj_producer_failed, "last producer failed_or_unmet_first item removed"),
    "producer_results_failed_altered": (inj_producer_results_failed, "exporter item removed from the producer results failed_or_unmet_first"),
    "top_failed_list_altered": (inj_top_failed, "one item removed from the top-level failed_or_unmet_first"),
    "reviewer_credit_missing": (inj_credit, "reviewer credit removed from README.md"),
    "reviewer_credit_changed": (inj_reviewer_credit, "reviewer credit changed in results.json"),
    "producer_credit_changed": (inj_producer_credit, "producer credit changed in results.json"),
    "verdict_changed": (inj_verdict, "verdict changed to PASS in results.json"),
    "authorization_altered": (inj_authorization, "authorization claims a withheld graph"),
    "label_rule_altered": (inj_rule, "label rule claims 8 standing labels"),
    "bank_certification_dropped": (inj_bank_dropped, "master bank certification removed"),
    "bank_certification_record_altered": (inj_mbc_record, "master bank certification record claims an A5 mismatch"),
    "bnd8x_assessment_altered": (inj_bnd_record, "bnd8x boundary assessment verdict changed"),
    "disposition_altered": (inj_disposition, "D570 disposition changed to plain release"),
    "graph_chart_changed": (inj_graph_chart, "D348 integral chart changed from FamId to FamHeavy"),
    "graph_top_changed": (inj_graph_top, "one 5-line mask of D570 removed"),
    "graph_allow_count_altered": (inj_graph_allow_count, "D5070 claims 4 allow-listed matches"),
    "eps_m5_breach": (inj_eps_m5, "eps^-5 Re of D2743 set to three times its allowance"),
    "science_order_missing": (inj_science_order_missing, "eps^-4 removed from one chart of D667"),
    "eps1_fabricated": (inj_eps1_fabricated, "D2743 given a supplementary eps^1 (copied from D570) although it is unavailable"),
    "eps1_dropped": (inj_eps1_dropped, "D570 supplementary eps^1 set to null"),
    "eps1_note_dropped": (inj_eps1_note, "D5143 eps1_note removed"),
    "bad_schema": (inj_schema, "results.json schema version changed"),
    "finding_dropped": (inj_finding, "finding (d) removed from results.json"),
    "uv_finding_dropped": (inj_finding_uv_dropped, "finding (f) removed from results.json"),
    "bank_shortfall_altered": (inj_bank_numbers, "finding (b) ODE shortfalls set to 1"),
    "bnd8x_finding_altered": (inj_bnd_finding, "finding (b) bnd8x k=4 digits of i=98 changed"),
    "ibp_slices_altered": (inj_ibp_slices, "finding (c) claims 2 IBP slices for D570"),
    "single_exporter_disclosure_altered": (inj_single_exporter, "finding (c) single-implementation disclosure cleared"),
    "exporter_controls_altered": (inj_exporter_controls, "D5143 exporter controls claimed 8 detected"),
    "vacuous_control_hidden": (inj_vacuous_control, "D5143 vacuous colour-pivot-0 control hidden"),
    "c2_value_changed": (inj_c2_changed, "D5143 exporter C2 value rounded to 2.3e-14"),
    "deep_zero_count_altered": (inj_deep_count, "D667 deep numerical-zero count set to 0"),
    "deep_zero_finding_altered": (inj_deep_finding, "finding (d) D5143 deep numerical-zero count set to 0"),
    "audit_numbers_altered": (inj_audit_numbers, "finding (d) claims a nonzero component beyond half a ULP"),
    "control_count_altered": (inj_control_count, "finding (e) claims 5 reviewer controls fired"),
    "overlap_finding_altered": (inj_overlap_finding, "finding (g) maximum agreement set to 18 digits"),
    "overlap_finding_allowed_altered": (inj_overlap_finding_allowed, "finding (g) hides the 4 allow-listed matches"),
    "scope_altered": (inj_scope, "finding (a) claims 6 FamId 5-line graphs public"),
    "qqbar_closure_altered": (inj_qqbar_closure, "finding (a) claims 3 of 5 FamId 5-line qqbar graphs public"),
    "process_disclosure_altered": (inj_process, "finding (h) claims a remote run"),
    "recount_altered": (inj_counts, "identity.json post-release total changed to 2,463"),
    "pending_move_dropped": (inj_pending, "the batch B2 pending package removed from identity.json"),
    "family_census_altered": (inj_family_census, "identity.json family public count changed to 72"),
    "dashboard_move_altered": (inj_dashboard_move, "catalogue dashboard move target changed"),
    "internal_tag_leak": (inj_hygiene_tag, "internal reviewer task tag inserted into README.md"),
    "internal_alias_leak": (inj_hygiene_alias, "internal producer directory alias inserted into README.md"),
    "local_path_leak": (inj_hygiene_path, "local filesystem path inserted into results.json"),
    "bare_scheme_tag_leak": (inj_hygiene_scheme, "bare upper-case scheme abbreviation inserted into results.json"),
    "staging_directory_leak": (inj_hygiene_release_dir, "internal staging directory name inserted into results.json"),
    "coauthor_trailer_leak": (inj_hygiene_coauthor, "co-author trailer inserted into README.md"),
    "internal_run_tag_leak": (inj_hygiene_internal_tag, "internal run tag word inserted into results.json"),
    "input_pin_altered": (inj_input_pin, "one input pin in manifest.json zeroed, MANIFEST re-pinned"),
    "addendum_pin_dropped": (inj_addendum_pin, "the overlap-addendum input pin removed from manifest.json, MANIFEST re-pinned"),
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
        "failed_or_unmet_first": [x for k in TOP_FAILED_KEYS for x in FAILED_LISTS[k]],
        "verifier": "verify.py (Python 3 standard library only, offline, writes nothing unless --write-summary; optional mpmath cross-check)",
        "scope": "6 n_l^0 graphs (3 qqbar-two_loop_born-0: D348, D570, D667; 3 gg-two_loop_born-0: D2743, D5070, D5143) of family M8fe7e9b8b1 in the FamId chart on 5-line masters, archived 500 GeV point, key (stable_id, cell), 4 charts x eps^-4..eps^0 (120 science entries) + eps^-8..eps^-5 (96) + eps^1 (4, supplementary; D570 only)",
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
        "superseded_labels": SUPERSEDED,
        **FAILED_LISTS,
        "scope_note": SCOPE_NOTE,
        "uv_double_pole_identity": UV_NOTE,
        "allow_list": ALLOW_LIST,
        "master_bank_certification_record": MBC,
        "bnd8x_boundary_assessment": BND,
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
    print("ALL CHECKS PASSED: 6 graphs (3 qqbar + 3 gg; FamId on 5-line masters), 9 amended standing labels + standing notes + per-graph labels + 5 failed_or_unmet_first lists, UV double-pole identity, overlap guard (exact 4-entry allow-list), %d negative controls detected" % len(ncs))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
