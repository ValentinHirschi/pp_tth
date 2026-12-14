#!/usr/bin/env python3
"""Offline verifier of benchmarks/m0d83a1568c-6line-5graphs (Python 3 standard library; optional mpmath cross-check).

usage:
  python3 verify.py                  package checks (and, inside a repository checkout, the repository guard); exit 0 if all pass
  python3 verify.py --inject all     run every registered negative control; exit 0 only if each one is detected with its predicted diagnostic
  python3 verify.py --inject MODE    run one negative control; exit 1 when it is detected with its predicted diagnostic
  python3 verify.py --list           list the negative-control modes and their predicted diagnostics
  python3 verify.py --write-summary  run checks and controls, then write verification_summary.json (release steward)
An unknown mode exits 2.

Split design. The package check validates the pinned files, identity, labels, values, uncertainties, poles, chart transport
and the pinned overlap-exception registry (identity.json /overlap_exceptions) on its own, with no repository access.
Inside a repository checkout (benchmarks/<package> next to dashboard/) the repository guard additionally (a) reads the
value-bearing benchmark result tables (results.json and release-table.json under benchmarks/, gzip members decompressed)
and fails on a graph record carrying numerical values under a (stable_id, cell) key of this package, or on a value of this
package printed to more than 16 significant digits in a table that cites neither this package nor the graph's stable id;
and (b) re-reads the raw bytes of every file named by the exception registry, checks its SHA-256, every recorded literal at
its recorded byte offset of the decoded member, and that the recorded occurrences are exactly all agreements above 16
significant digits with this package's printed components in those files (no surplus, no unused record). Stable-id
mentions in metadata are counted for information only, and a built-in self-test confirms that later citations of this
package keep the guard green.
"""
import copy, decimal, fractions, gzip, hashlib, json, math, os, re, sys
from decimal import Decimal as Dm

NAME = json.loads('"m0d83a1568c-6line-5graphs"')
BASE = json.loads('"dd3d56de638143f3f4c1a95f3af07cf2b172a5e7"')
BASE_TREE = json.loads('"f0b09a39df5cf4f11e8aa32692985295028647698dfeb845bd5115c1e8480394"')
ORDER = json.loads('["D170", "D309", "D3687", "D1754", "D1861"]')
KEYS = json.loads('["d599980655123d8b80c77ef26af6f206|qqbar-two_loop_born-0", "251dd25f9c5204b56a0020f8f29fe140|qqbar-two_loop_born-0", "7fa4f5f2b2f7ba439782fe0bf7b8fd0a|gg-two_loop_born-0", "c17c8285216c14399db6a787c0658df2|gg-two_loop_born-0", "dd1f603f936f66f5f2db5baf6b72388a|gg-two_loop_born-0"]')
TARGETS = json.loads('{"D170": {"integral_family": "M0d83a1568c", "integral_chart": "FamId", "lines": 7, "top_mask": 253, "master_block": "Block 249 (6-line; 56 masters used with lower-line masters of the earlier certified banks)", "colour_support": "leading N_c^2 support; full SU(3) graph value", "colour_inventory": {"part": "re", "CA2": "1/4", "CFCA": "0", "N_basis": {"N0": "0", "N1": "0", "N2": "1/4", "Nm1": "0", "Nm2": "0"}, "SU3": "9/4"}, "certification": "certification_c3_c4_neon", "eps1_status": "withheld: eps^+1 needs master 2 at order +4, beyond the certified master range eps^-4..eps^+3 (diagnostic producer values not shipped)", "isolated_leading_coefficient": "withheld"}, "D309": {"integral_family": "M0d83a1568c", "integral_chart": "FamId", "lines": 7, "top_mask": 223, "master_block": "Block 219 v2 (basis 155; 32 masters, sector 219)", "colour_support": "full three-colour QCD with a leading planar term; full SU(3) graph value", "colour_inventory": {"part": "im", "CA2": "1/4", "CFCA": "-1", "N_basis": {"N0": "1/2", "N1": "0", "N2": "-1/4", "Nm1": "0", "Nm2": "0"}, "SU3": "-7/4"}, "certification": "certification_c5_astra", "eps1_status": "withheld: eps^+1 needs master 2 at order +4, beyond the certified master range eps^-4..eps^+3 (diagnostic producer values not shipped)", "isolated_leading_coefficient": "withheld"}, "D3687": {"integral_family": "M0d83a1568c", "integral_chart": "FamId", "lines": 6, "top_mask": 250, "master_block": "Block 250 v3 (S250; 51 masters)", "colour_support": "gg support full, gauge, gauge_N1, gauge_N3; full SU(3) graph value", "colour_inventory": {"support": ["full", "gauge", "gauge_N1", "gauge_N3"]}, "certification": "certification_d3687_neon", "eps1_status": "released (supplementary; master orders through eps^+3 certified)", "isolated_leading_coefficient": "not applicable (no leading-colour claim)"}, "D1754": {"integral_family": "M0d83a1568c", "integral_chart": "FamId", "lines": 6, "top_mask": 249, "master_block": "Block 249 (6-line; 40 masters used)", "colour_support": "gg support full, gauge, gauge_N3; full SU(3) graph value", "colour_inventory": {"support": ["full", "gauge", "gauge_N3"]}, "certification": "certification_c3_c4_neon", "eps1_status": "withheld: eps^+1 needs master 2 at order +4, beyond the certified master range eps^-4..eps^+3 (diagnostic producer values not shipped)", "isolated_leading_coefficient": "not applicable (no leading-colour claim)"}, "D1861": {"integral_family": "M0d83a1568c", "integral_chart": "FamId", "lines": 6, "top_mask": 219, "master_block": "Block 219 v2 (basis 155; 23 masters used)", "colour_support": "gg support full, gauge, gauge_N1, gauge_N3; full SU(3) graph value", "colour_inventory": {"support": ["full", "gauge", "gauge_N1", "gauge_N3"]}, "certification": "certification_c5_astra", "eps1_status": "withheld: eps^+1 needs master 2 at order +4, beyond the certified master range eps^-4..eps^+3 (diagnostic producer values not shipped)", "isolated_leading_coefficient": "not applicable (no leading-colour claim)"}}')
CERT_ORDERS = json.loads('{"D170": [-4, 0], "D309": [-4, 0], "D3687": [-4, 1], "D1754": [-4, 0], "D1861": [-4, 0]}')
EPS1 = json.loads('["D3687"]')
ZERO_ORDERS = json.loads('{"D170": ["-4", "-3", "-2"], "D309": [], "D3687": ["-4", "-3", "-2", "-1"], "D1754": ["-4", "-3", "-2", "-1"], "D1861": ["-4", "-3", "-2"]}')
STANDING = json.loads('["archived500 only: a single archived 500 GeV event (m_t = binary64(173.3) GeV); no other phase-space point. Uncertainties exclude upstream binary64 kinematic rounding.", "Full SU(3) bare unaveraged complex Born interference 2 sum_{spins,colours} B^* M_G of each individual graph, in GeV^-2, with unit couplings (g_s = y_t = 1), four-dimensional external states in the \'t Hooft-Veltman scheme (D_s = D = 4 - 2 eps) and Feynman gauge; gauge dependent; no cell or amplitude completion; isolated leading-colour coefficients withheld (D170 and D309 are full SU(3) values, not leading-colour projections).", "Historical producer provenance: all 5 graphs were computed by the earlier (pre-HEPKit-pivot) producer pipeline (numerator exporter, modular IBP reduction, differential-equation master banks and high-precision contraction); this is non-HEPKit provenance and no HEPKit-based end-to-end claim is made for these values.", "Graph orders: science orders eps^-4..eps^0 for all 5 graphs; supplementary eps^+1 for D3687 only (its masters are certified through eps^+3); eps^+1 withheld for D170, D309, D1754 and D1861 (needs master 2 at eps^+4, beyond the certified master range); eps^-8..eps^-5 printed as diagnostic numerical zeros.", "Master banks not shipped (provenance digests only); masters_batchC4_hp.json is withheld as a bank. Release covers graph values only.", "Use the printed absolute uncertainties u_abs; entries flagged numerical_zero (|value| <= u_abs) are zero within u_abs and their residual digits carry no physical precision.", "Clean-room numerator checks (GPT 6.3 Astra) compare sampled folded integrands at archived500 for D = 4, 5, 6, 7; no polynomial identity is claimed. Status per graph is given exactly: first-shot agreement (D3687) or corrected pass (D170, D309, D1754, D1861)."]')
LABEL_PHRASES = json.loads('[[0, "archived500 only"], [0, "binary64 kinematic rounding"], [1, "Full SU(3) bare unaveraged complex Born interference"], [1, "in GeV^-2"], [1, "unit couplings"], [1, "four-dimensional external states in the \'t Hooft-Veltman scheme"], [1, "Feynman gauge; gauge dependent; no cell or amplitude completion"], [1, "isolated leading-colour coefficients withheld"], [2, "pre-HEPKit-pivot"], [2, "no HEPKit-based end-to-end claim"], [3, "supplementary eps^+1 for D3687 only"], [3, "eps^+1 withheld"], [4, "not shipped"], [4, "masters_batchC4_hp.json is withheld"], [5, "numerical_zero"], [6, "no polynomial identity"], [6, "first-shot agreement (D3687)"]]')
ADD = json.loads('{"D170": ["Seven loop lines, top mask 253, reduced on the 6-line Block 249 basis (56 masters) with lower-line masters of the earlier certified banks; values from the Batch C4 results only.", "Withheld master bank: masters_batchC4_hp.json is withheld as a bank (its 6 appended Block 219 masters are uncertified); D170 uses none of them.", "q qbar colour: leading N_c^2 support (normalized inventory: C_A^2 1/4, N^2 coefficient 1/4, SU(3) 9/4); the value is the full SU(3) graph and the isolated leading-colour coefficient is withheld.", "Certification (Gemini 4 Neon): PASS-WITH-FINDINGS, release-with-label; clean-room numerator: corrected pass only (frozen sign failed 0/32)."], "D309": ["Seven loop lines, top mask 223, reduced on the 6-line sector 219 of the Block 219 v2 basis (basis 155; 32 masters); values from the Batch C5 results, orders eps^-4..eps^0 only.", "Colour: full three-colour QCD with a leading planar term (normalized inventory, imaginary part: C_A^2 1/4, C_F C_A -1, N^2 -1/4, N^0 1/2, SU(3) -7/4); no isolated leading-colour projection is certified and the isolated coefficient is withheld.", "Shared real leading pole: Re eps^-4 of D309 equals Re eps^-4 of the published graphs D237 and D260 in all 4 charts (the chart factors have constant term one); the C5 certification proves it is 7/24 times the normalized heavy-emission Born at this point (exact contraction with the leading rational reduction, 20 master poles, 78 checks); the next poles differ. Recorded as a reciprocal overlap exception (identity.json /overlap_exceptions).", "Certification (GPT 6.3 Astra): qualified individual release, release-with-label; clean-room numerator: corrected pass (initial sign failed at four exact trials)."], "D3687": ["Six loop lines, top mask 250, reduced on the Block 250 v3 bank (51 masters, certified uniformly eps^-4..eps^+2 below 1e-100 and through supplementary eps^+3); supplementary eps^+1 released.", "Single numerator exporter (no second exporter); clean-room numerator Wave 2: first-shot agreement (16 exact, 32 modular, D = 4..7).", "gg colour support (independent inventory): full, gauge, gauge_N1, gauge_N3; full SU(3) graph value, no leading-colour claim.", "Certification (Gemini 4 Neon): PASS, release-with-label."], "D1754": ["Six loop lines, top mask 249, reduced on the 6-line Block 249 basis (40 masters); values from the Batch C4 results only.", "Single numerator exporter; clean-room numerator Wave 2: corrected before the full run (a floating zero); the C3-C4 certification predates Wave 2.", "gg colour support (independent inventory): full, gauge, gauge_N3; full SU(3) graph value, no leading-colour claim.", "Certification (Gemini 4 Neon): PASS-WITH-FINDINGS, release-with-label."], "D1861": ["Six loop lines, top mask 219, reduced on the Block 219 v2 basis (23 masters used); values from the Batch C5 results, orders eps^-4..eps^0 only.", "Single numerator exporter with summary checks; clean-room numerator Wave 3: corrected pass (first-shot exponent failed).", "gg colour support (independent inventory): full, gauge, gauge_N1, gauge_N3; full SU(3) graph value, no leading-colour claim.", "Certification (GPT 6.3 Astra): qualified individual release, release-with-label."]}')
GRAPH_PHRASES = json.loads('{"D170": ["mask 253", "Block 249", "masters_batchC4_hp.json", "isolated leading-colour coefficient is withheld", "corrected pass only"], "D309": ["mask 223", "Block 219 v2", "7/24", "D237 and D260", "next poles differ", "isolated coefficient is withheld", "initial sign failed at four exact trials"], "D3687": ["Block 250 v3", "supplementary eps^+3", "first-shot agreement", "Single numerator exporter"], "D1754": ["Block 249", "corrected before the full run"], "D1861": ["Block 219 v2", "corrected pass (first-shot exponent failed)", "Single numerator exporter"]}')
NUMERATOR = json.loads('{"D3687": {"check": "Wave 2 (GPT 6.3 Astra)", "status": "first-shot agreement", "exact_matches": 16, "modular_matches": 32, "dimensions": [4, 5, 6, 7], "scope": "sampled folded integrands at archived500; no polynomial identity", "note": "frozen signs, points, routes and normalizations; no correction for D3687"}, "D1754": {"check": "Wave 2 (GPT 6.3 Astra)", "status": "corrected before the full run", "exact_matches": 16, "modular_matches": 32, "dimensions": [4, 5, 6, 7], "scope": "sampled folded integrands at archived500; no polynomial identity", "note": "the first diagnostic exposed a floating zero in D1754, corrected before the full run (frozen signs, points, routes and normalizations unchanged); the C3-C4 certification predates Wave 2 and found no second numerator reconstruction for D1754 at its time; single exporter label kept"}, "D170": {"check": "Wave 1 (GPT 6.3 Astra)", "status": "corrected pass (frozen sign failed)", "exact_matches": 32, "modular_matches": 64, "dimensions": [4, 5, 6, 7], "frozen_sign": {"exact": "0/32", "modular": "0/64"}, "scope": "sampled integrands at archived500; no polynomial identity", "note": "after unblinding, counting propagator and two-loop measure phases gives -1 and resolves the difference: 32/32 exact rational and 64/64 modular"}, "D309": {"check": "within the C5 certification (GPT 6.3 Astra)", "status": "corrected pass (initial sign failed at four exact trials)", "exact_matches": 32, "modular_matches": 64, "holdout_exact": 16, "holdout_modular": 32, "dimensions": [4, 5, 6, 7], "scope": "sampled integrands at one archived external point; no rational identity at all eps", "note": "the corrected phase rule passed fresh holdouts"}, "D1861": {"check": "Wave 3 (GPT 6.3 Astra)", "status": "corrected pass (first-shot exponent failed)", "exact_matches": 16, "modular_matches": 32, "dimensions": [4, 5, 6, 7], "scope": "sampled folded integrands at archived500; no polynomial identity", "note": "the frozen exponent used plus triples; converting to the commutator basis requires division by i per triple, which reverses D1861; no fitted factors; single exporter label kept"}}')
UNMET = json.loads('["Full SU(3) graph values, not isolated leading-colour coefficients: D170 (leading N_c^2 support) and D309 (full three-colour QCD with a leading planar term) are released only as full SU(3) bare Born interferences, and their isolated leading-colour coefficients are withheld; the gg graphs D3687, D1754 and D1861 carry no leading-colour claim.", "Historical producer provenance: the values come from the earlier (pre-HEPKit-pivot) producer pipeline; no HEPKit-based end-to-end claim is made.", "Clean-room numerator checks are sampled integrand comparisons at archived500, not polynomial identities. Only D3687 agreed first-shot (Wave 2). D1754 was corrected before the full run (a floating zero); D170 (frozen sign 0/32), D1861 (first-shot exponent) and D309 (initial sign failed at four exact trials) pass only after phase corrections. D3687, D1754 and D1861 keep the single-exporter label.", "Orders: D3687 eps^-4..eps^0 plus supplementary eps^+1; D170, D309, D1754 and D1861 eps^-4..eps^0 only, because eps^+1 needs master 2 at order +4, beyond the certified master range -4..+3 (withheld).", "Master banks not shipped (provenance digests only); masters_batchC4_hp.json is withheld as a bank by the C3-C4 certification (its 6 appended Block 219 masters are uncertified; D170 and D1754 use none of them).", "The C5 certification is a qualified release and the literal C3 carry-forward of the combined producer file fails (D1754 differs from the original C3 file in four imaginary numerical-zero components). This package takes D170 and D1754 from the Batch C4 results and D309 and D1861 from the Batch C5 results; no C3 identity is claimed.", "Repository overlap: D309\'s real leading pole Re eps^-4 agrees exactly with the published graphs D237 and D260 (4 charts, 32 occurrences in 4 files of one earlier package: 128 signed matches above 16 significant digits). The C5 certification proves it is 7/24 of the normalized heavy-emission Born; it is recorded as a reciprocal overlap exception (128 forward and 128 inverse records). No other match above 16 significant digits exists in the repository (0 unsigned, 0 unexplained).", "Single archived500 event only; uncertainties exclude upstream binary64 kinematic rounding. The certifications ran at earlier repository heads; this release\'s own full overlap scan ran at dd3d56de.", "Producer deviations and incidents (D0811 not harvested, preregistered gates missed as written, an affinity re-pin incident, an unmetered probe) are disclosed below as a release-steward summary; none changes a released value."]')
CERT_FAILED = json.loads('{"certification_d3687_neon": ["NONE FAILED OR UNMET among required audit gates R1-R5. All 8 pinned SHA-256s unchanged, the serving checkout\'s working-tree status (64 lines) unchanged, exact row-LCM verified (51/51 monic, 601/601 divisions, 51/51 minimality), zero value-bearing or cross-ID benchmark overlap, uniform < 1e-100 independent ODE precision across all 51 masters (-4..+2, worst two-radius spread 2.711e-107 at [133, +2]), 0/357 strict master exceedances (max ratio 1.360e-3 at [81, -3]), Master 18 analytic 2F1 verified (max error 7.684e-120, 5.989e-7 x allowance), 0/152 unpruned C++17 GF(p) IBP mismatches across 4 fresh slices, 0/40 D3687 v3 contraction exceedances (max ratio 0.06786), 0/64 printed-ULP misses at 160 digits (fixing v2\'s 28/64 numerical-zero ULP misses), 0/120 transport violations, and 5/5 loud negative controls detected.", "NOTE (standing scope): release-with-label (not plain release) applies to both D3687 and masters_S250_v3_hp.json due to standing labels (single numerator exporter, archived500 only, empirical uncertainties excluding binary64 kinematic rounding, Feynman-gauge bare unaveraged Born interference without amplitude completion, uncertified +4..+15 master tails).", "NOTE (supplementary +3 reference spread): On the 3 tightest 2/3-line masters (10, 15, 18) at supplementary order +3, the 640-bit r2 = 2^-35 circle incurs r^-3 roundoff up to 4.59e-111 while the r1 = 2^-33 circle resolves them to <= 6.30e-117 (0/408 exceedances across all 51 masters through +3, max ratio 1.360e-3) and exact analytic 2F1 verifies Master 18 at +3 to 2.370e-120 (2.660e-7 x allowance). On 132 and 133 at +3, two-radius spread is 1.028e-96 and 1.090e-96 (<= 8.27e-5 x their allowances), completely resolving the prior v2 ambiguity.", "NOTE (shared C1 bank serialization): Across the 288 shared C1 comparisons (-4..+3), 0/288 exceed total combined allowance (max ratio 0.703503 at [18, 0]); the 2 strict-only exceedances (up to 1.67538 at [18, +2]) arise solely from C1\'s .60e serialization floor, not from v3.", "NOTE (the repository HEAD steward activity): Unrelated repository steward fast-forwarded the repository HEAD from b0e0ebdd4ea3 to b0e0ebdd4ea3 (already included in the full R1b scan of 3,981 files / 875.8 MB; 0 files, 0 hits) and HEAD after audit is ac012795cc58 (2 further commits, 16 new benchmark files, 0 hits)."], "certification_c3_c4_neon": ["Withheld bank: masters_batchC4_hp.json must be withheld as a bank because its 6 appended Block 219 (S219v2) masters (indices 108 through 113, masks 91, 155, 219) are uncertified and sector 155 has an eta=0 basis degeneracy under repair elsewhere. Neither D170 nor D1754 depends on any S219v2 master: all 56 masters used by D170 and all 40 masters used by D1754 come strictly from the earlier-certified Block 249 plus <=5-line bank masters_batchC2_hp.json and are 100 percent bit-exact in C4.", "Corrected pass caveat on D170 numerator (the clean-room numerator check): Clean-room Feynman-rule reconstruction of D170 in IND_NUM matched 32 of 32 exact rational and 64 of 64 modular integrand evaluations across D=4,5,6,7 (96 of 96 and 192 of 192 across the three-graph suite) only after post-unblinding propagator and two-loop measure phase accounting (-1); its initial frozen-sign verdict was FAIL (0 of 32 rational, 0 of 64 modular). Verification covers sampled integrands at archived500 only (no polynomial identity, physical mass conversion and integration excluded).", "Single exporter disclosure on D1754: D1754 retains the standing single-exporter label; exporter summaries were audited (C1 zero mismatches, C2 9.02e-16, Born Ward 0 of 128 nonzero with 64 physical nonzero, 8 of 8 exporter negative controls detected), but no independent second Feynman-rule numerator reconstruction exists for D1754.", "C3 (100-digit) versus C4 (160-digit) rounding on D1754: Four deeply cancelled numerical-zero imaginary entries in results_batchC3_6line.json (magnitudes 5.25e-60 to 2.41e-58) differ from our 190-digit reference by 3.64 to 43.41 printed ULP (within 1.73e-51 of u_abs). All four are resolved in results_batchC3_C4_6line.json (max 0.4855 ULP, zero printed ULP misses across both D170 and D1754).", "Unused master tail certification limit: Unused high-order master tails remain uncertified. the earlier Block 249 certification documented unused +4 excesses on Block 249 masters 104 and 105; we verified that 104 and 105 enter D170 and D1754 only through +1 for science orders (-4..0) and +2 for supplementary +1 (all 11 S249 masters stay strictly inside the the earlier Block 249 certification ODE-certified -4..+3 window). Master 2 (system L, mask 25) is the sole master entering at +4 for supplementary +1 (bit-exact across routes, 52-digit alias floor, zero shortfalls through +4 in the earlier Block 249 certification).", "NC3 detector sensitivity nuance: Perturbing any Block 249 six-line master used by D170 (104, 105, or 106) by 2x its own master allowance fires loudly on the master-bank comparison (ratio 2.0 > 1.0) and on the 160-digit printed contraction comparator (6.14e+42 ULP on 104, 5.30e+46 ULP on 106), while remaining 0.029 to 0.030 of D170\'s conservative total graph u_abs (dominated by lower-line alias bounds). Scaling a perturbation on 104 or 106 to 2x graph allowance triggers the graph u_abs guard at 2.00 > 1.0.", "Solver method note on D170: D1754 (69,660 rows) passed 4 of 4 slices under full unbounded syzygy cascade. On D170 (1,290,768 rows), our initial unoptimized solver with unbounded syzygy cascade was stopped after 683.0 CPU-s (honestly recorded in the reviewer\'s ledger); all 4 of 4 D170 slices then passed with zero residual and zero basis pivots using our clean-room Montgomery solver over all 1,290,768 unpruned raw equations with boundary-preserving cascade (every pivot is an exact linear combination of raw unpruned equations, so zero residual deterministically proves exact reduction membership in the full unpruned row space).", "No unmet science gate for D170 or D1754: Both graphs pass R1 through R4 and are disposed release-with-label under results_batchC3_C4_6line.json."], "certification_c5_astra": ["D1754 differs from the original C3 in four imaginary components compatible with zero, four floor bounds and uncertainty breakdowns. Literal C3 identity fails. Both carried numerical tables match C4 exactly. Withhold the combined file as a bitwise C3 reproduction.", "D309 has seven loop-dependent lines in mask 223. It uses six-line sector 219. The evaluated colour is full three-colour QCD, with a leading planar term. No isolated leading-colour projection is certified.", "D309 initial sign failed at four exact trials. Relative to Born, three extra quark-gluon vertices, three extra fermion and gluon propagators each and two loop measures give i^3 i^3 (-i)^3 i^2 = i. The adjacent-generator commutator supplies the second i. The corrected rule passed fresh holdouts.", "Inherited master 18 exceeds strict allowances at orders 0 and 2. Both fit with stored 61-digit serialization. Master 18 is outside the 32-equation system. Its inherited precision cannot distinguish a 352-bit calculation from higher precision by the printed digits alone.", "D1861 retains a single numerator exporter. The D309 numerator check samples integrands at one archived external point. Modular reduction tests do not prove rational identities at all epsilon.", "Only orders -4 through 0 are released for graphs. Each order +1 requires master 2 at +4. Master tails above +3 are withheld."]}')
NUM_FAILED = json.loads('{"numerator_wave1_astra": ["Frozen D170 sign fails all samples. After unblinding, counting propagator and two-loop measure phases gives minus one and resolves the difference. This is a corrected pass only.", "Full conventional dimensional regularization matches only at dimension four. The archived projection has four-dimensional external states.", "Only colour-folded words are stored. Each graph has a single active pivot. Zero pivots are inferred from colour algebra and summary metadata.", "The ledger meters numerical jobs. Discovery, shell overhead and reporting were not metered. Exact whole-run CPU is unavailable."], "numerator_wave2_astra": ["The archive has only archived500 and colour-folded words. The second point tests independent arithmetic only. Separate archived pivot polynomials are unavailable.", "D605, D660 and D2898 have six distinct denominators despite their five-line labels in the brief. D3687 has mask 250.", "The first diagnostic exposed reversed current and bridge order in D660 and a floating zero in D1754. Corrected before the full run. Frozen signs, points, routes and normalizations unchanged.", "Pointwise leading tensors differ. Equality holds for the metric-contracted primitive trace.", "The initial timer lookup failed before input inspection. A reserve covers setup and ledger finalization."], "numerator_wave3_astra": ["First-shot requirement failed. At loop 0 in dimensions 4 and 5 only D1232, D1259 and D3633 matched initially. The frozen exponent used plus triples. Converting real f to the commutator basis i f requires division by i per triple. This reverses D1861, D0707 and D1811. The corrected exponent gives 8 for Wave 2 D2898 and 6 for D3687 before closed-loop signs. D1351 and D1402 also needed incoming edge 12 at vertex 6 with positive sign since it flows from 5 to 6. No fitted factors. Original protocol and first diagnostics preserved.", "Only folded words at archived500 are available. At the second point only the independent arithmetic can be cross-checked. Individual pivot values lack separate archived polynomials."], "numerator_check_c5_astra": ["D309 initial sign failed at four exact trials. Relative to Born, three extra quark-gluon vertices, three extra fermion and gluon propagators each and two loop measures give i^3 i^3 (-i)^3 i^2 = i. The adjacent-generator commutator supplies the second i. The corrected rule passed fresh holdouts.", "D1861 retains a single numerator exporter. The D309 numerator check samples integrands at one archived external point. Modular reduction tests do not prove rational identities at all epsilon."]}')
PRODUCER_FAILED = json.loads('{"producer_run_record_block250_v3": ["UNMET (side study, not used by D3687): the diagnostic flow of the mask-251 block did not reach eta = 0 within its 450 CPU-s cap (stopped cleanly at route-A node 40 of 89); its cost to eta = 0 is an extrapolation, not a measurement.", "UNMET (side study): the mask-251 eta -> infinity boundary has no class-b region, so no class-b residual exists; classes a and c reach 2^-591.73 and 2^-585.45 at one eps point only (other eps points and route B not probed).", "NOTE (Master 18): the v3 bank differs from the analytic value by at most 7.68377e-120 over orders -4..+2, at most 5.98948e-7 of its allowance; it is not bit-identical to the analytic 40-node sum.", "NOTE (review reference): 0 / 357 master entries exceed the v3 allowance (max ratio 1.360e-03); the reference\'s own two-radius spread reaches 4.8e-97 (masters 132/133 at +2), so it confirms v3 only to that level.", "NOTE (D3687 u_abs): 160-digit Decimal and mpmath contraction, but the 46-significant-digit print is kept, so u_abs at eps^0 and eps^+1 is dominated by the half-ULP of the print (max u_rel 2.810e-45); vanishing orders -6 and -5 carry residuals 2.4e-106 and 2.6e-104, inside u_abs.", "NOTE: 4 combined shortfalls remain against the earlier v1 bank (its known N = 20 aliasing deficit, masters 134/135 at eps^0 and eps^2); 0 shortfalls against the 6-line Batch C1 bank (288 checks).", "NOTE (single implementation): flows, reduction, exporter words and contraction code are unchanged copies of the earlier Block 250 runs; the reduction-tamper control acts at contraction level (the earlier fresh-prime verification covers the identical reduction)."], "producer_run_record_c4": ["UNMET: the three Block 219 graphs (D309, D1861, D0811) were not harvested in Batch C4: the first Block 219 union basis was degenerate at eta = 0 in sector 155. D309 and D1861 were harvested later on the repaired Block 219 v2 basis (Batch C5, released here); D0811 remains open.", "UNMET (cost, producer error): two Block 219 reduction attempts spent 762.9 CPU-s and at most 909 CPU-s before failing or being stopped; an over-broad process match also stopped the metering wrapper of the second, so its ledger line is a wall-clock upper bound.", "UNMET (D0811): its export was stopped at 571.7 CPU-s and was not checkpointed.", "NOTE: D170 closed and harvested on Block 249 (89 construction primes, 56 masters, eps degree 11), verified at fresh primes: 4 inline and 8 pruned-fresh checks, 0 mismatches.", "UNMET (preregistered gates as written): the synthetic 640-bit transform gate (150 digits) reached 77.0 digits over orders -4..35 because the gate ignored the inherent r^-(n+4) amplification (science orders -4..0 >= 171.4 digits); 26 shared masters agree with N = 40 to only 47.3-59.5 digits (< 60), every difference inside the earlier bank\'s allowance, and the merged bank keeps the earlier records.", "DEVIATIONS: an opt-in basis-rotation reduction mode ran only for D1861 and failed loudly, exposing the degeneracy; D170 used the unchanged path. Master 18 is checked analytically on the merged bank (|A - analytic| <= 4.42485e-60, at most 0.704 of its allowance with the serialization term). D1754 was re-verified at 4 fresh primes x 2 fresh eps (8 checks, 0 mismatches). A first fresh-prime selection aborted on its own freshness assertion and was rerun.", "INCIDENT (producer error, process hygiene): a CPU-affinity re-pin of this batch\'s idle metering wrappers also matched 16 idle wrapper processes of other runs of the same account; they were restored to the default mask about one minute later. Compute processes were always pinned.", "NOTE: no harvested Batch C4 graph uses the new Block 219 masters, so the branch-flip control fires at master level only.", "EXCLUSION: uncertainties exclude upstream binary64 kinematic rounding of the archived500 point; unmetered inspection and hashing work is estimated below 30 CPU-s."], "producer_run_record_c5": ["UNMET: the D0811 export hit its 2000 CPU-s cap before its summary and controls; D0811 was not reduced or contracted (harvest 2 of 3: D309, D1861).", "DEVIATION (basis check): at eta = 0 the derivative-closed selection has 23 masters, so the preregistered criterion was replaced by: the eta = 0 selection is a subset of the v2 basis, the sector-155 pair is identical at eta = 0 and eta = 5, and the bases are equal at eta = 5 (all true; the old basis fails the subset test).", "INCIDENT: one unpinned, unmetered read-only sizing probe (about 35 CPU-s) is not in the ledger.", "LIMIT: eps^+1 is not certified for any contracted graph of the batch (needs master order +4; certified range -4..+3).", "NOTE: one negative control\'s first run crashed on its tampered schedule (the control fired) and was rerun to record the rejection."]}')
PROVENANCE = json.loads('"Historical producer provenance: all 5 graphs were computed by the earlier (pre-HEPKit-pivot) producer pipeline (numerator exporter, modular IBP reduction, differential-equation master banks and high-precision contraction); this is non-HEPKit provenance and no HEPKit-based end-to-end claim is made for these values."')
CREDITS = json.loads('{"producer": "Claude Opus 5.5", "release_packaging": "Claude Opus 5.5", "independent_cross_model_certification": "Gemini 4 Neon (Block 250 v3 and D3687; D170 and D1754), GPT 6.3 Astra (Block 219 v2, D309 and D1861, shared-leading-pole proof)", "clean_room_numerator_checks": "GPT 6.3 Astra (Waves 1-3 and the check within the C5 certification)", "colour_inventories": "GPT 6.3 Astra"}')
CERTS = json.loads('{"certification_d3687_neon": {"reviewer": "Gemini 4 Neon", "verdict": "PASS", "graphs": ["D3687"], "scope": "Block 250 v3 (51 masters) and D3687", "disposition": "release-with-label"}, "certification_c3_c4_neon": {"reviewer": "Gemini 4 Neon", "verdict": "PASS-WITH-FINDINGS", "graphs": ["D170", "D1754"], "scope": "Batch C4 values of D170 and D1754 on Block 249; the Batch C4 master bank withheld", "disposition": "release-with-label (both graphs)"}, "certification_c5_astra": {"reviewer": "GPT 6.3 Astra", "verdict": "Qualified individual releases. Literal C3 carry-forward fails.", "graphs": ["D309", "D1861"], "scope": "Batch C5 values of D309 and D1861 on Block 219 v2, orders eps^-4..eps^0; shared real leading pole of D309 proved", "disposition": "release-with-label (qualified individual releases)"}}')
INPUT_PINS = json.loads('{"producer_results_block250_v3": "eb640d4c5bf3510c51c7dce87181b6c7cee3257e8372e4e01950c33eac0b1263", "producer_results_c4": "6c3af3f25766671418fee144444f12a9611660f1e51288713b75f6c555d336f4", "producer_results_c5": "810d1fc024039f9fe1f817f478dfa22e82c0c9e4b266c4df6eb98389d22355bd", "masters_S250_v3_hp": "d56522a9d39decf3a956fce7da2f70d7239fad63d4f963a7cabab4ebe2254ed9", "masters_batchC4_hp": "c0c8e16702a7392bc72a7af15f26a7566930689f741f06b977f5b49051f8433e", "masters_S219_v2_basis155_hp": "69686390abae4fd1129fa068cbfd0f5310091eecee1a58fed1cc2e4f95c4edf0", "masters_batchC5_hp": "d13f400df797f5bc83f940a6b8b640adb96a5cb8a5b2560e93bf5f512493a679", "certification_d3687_neon": "f0041435ea2fdfbf30b94dda5671088bacb30ef36e5784d27551507b790ef70c", "certification_c3_c4_neon": "188eea798aa310049f4718d4d3e399b22307505cc20fc4905b75fae57357c7c8", "certification_c5_astra": "971e5cc73f873102fc11d859bffcacab61ccdbd8ac126c4929a158702237a4c0", "numerator_wave1_astra": "be31bec52f1d98c3d5cc67435c9ecca65f4cbc122a6d3ac7214edfc1dad55bb0", "numerator_wave2_astra": "68ecb81494a71c505ad4890df3b9bd29997723636a8f74242fa2ec1d972f93a3", "numerator_wave3_astra": "a801f7765c5f54bb3972807789ae6301eb2f85cf88f22bead5d027ef8da69d28", "producer_run_record_block250_v3": "86e99ce00c4529c981ffc3306dacce4f9f6129bd566bcf349c95583ea3dca9b0", "producer_run_record_c4": "a1ef57eff550241c1b67a5e5ddffa3c32a9a20de50a08f21d48b36c7a1f9f767", "producer_run_record_c5": "381ab7450ea05f534913d06cbd126e9d81d07f5149745b74a922985a5d96633e", "colour_inventory_qqbar": "742997254034c220da8818dd05a4f7419980983fb429f3ae7d9894afe3e27603", "colour_inventory_gg": "7ca631463c1a23c8dfa46369d7fb3a0c6c2697e92a7c4ef97f4c935a871c55b0"}')
INPUT_CONTENT_PINS = json.loads('{"producer_results_block250_v3": "371a3db979d78d1684e96b680f2b5d0ccaea59025440fbf746c815a5ba56b297", "producer_results_c4": "f9cde5e077216018eeeb511261380e300f61f4efa17eb3deba33345ea97d9554", "producer_results_c5": "e9427e8bcd1d1cde012d0e72a1d637427630043a44662c23f68016536decc6b6", "certification_d3687_neon": "3dc08599d5c86b15cb96733388ef8a3b83681cf00d65287a4d32676b8979d116", "certification_c3_c4_neon": "9a685c83cdb5c4e6f55a99b19fe9a66f8ba4a740274caad396705a0c038be1c2", "certification_c5_astra": "14a5483977b6538f9252b3ee0bf76bd7fe8fa12ca692432054894687f5814e33", "numerator_wave1_astra": "bd1253f64bd2b11a5a0194c36dbed8a8e9c0a5e97012d02dd7e674b4bf990c4a", "numerator_wave2_astra": "b20a6a6f721b96681b519674bd322ade397a379781546abc770f8ca7a768495b", "numerator_wave3_astra": "9bb1c7fb99eeec769dd4f7265f0649cf6c4339db4955734e30bdbfd4ce431b03", "producer_run_record_block250_v3": "5f18109a6de6d58597da3006fda62ad6fa59a56f5465529a42a861f594d7b811", "producer_run_record_c4": "7c57799db2c5699494c41b191551ffb98a74d6c82aa3aa61e64dfad494717e70", "producer_run_record_c5": "311662e67e682e9c86a11a2cbe3d57ee2ff06b1aa50b5e4d98fe5d04c4d250b5", "colour_inventory_gg": "7ec244a687f8b9d8bce7ff2f83bce9cc161c02a7ee6934302adabce41d233464"}')
VALUE_DIGESTS = json.loads('{"d599980655123d8b80c77ef26af6f206|qqbar-two_loop_born-0": "ecf8ef24403cd77a15bb239b884063394286c062e64b996958712cb87877d698", "251dd25f9c5204b56a0020f8f29fe140|qqbar-two_loop_born-0": "52b2908997e88baea281790c417f760a89d8bc900637c32f225212d6ffb2b967", "7fa4f5f2b2f7ba439782fe0bf7b8fd0a|gg-two_loop_born-0": "51532d53bc54f98b560b9e80af08d9579970bc640a62aa6f7f69775f5f920e3a", "c17c8285216c14399db6a787c0658df2|gg-two_loop_born-0": "ace9ecf2024273e99120119552e0b2b59aa6cbe7765d387c7ffaf501782e9ba5", "dd1f603f936f66f5f2db5baf6b72388a|gg-two_loop_born-0": "76fbb45ff73f4f1d711738a64156e759b085c946376a50906feaadd387138ffc"}')
RECORD_DIGESTS = json.loads('{"d599980655123d8b80c77ef26af6f206|qqbar-two_loop_born-0": "e5e5c0fba8742940a3521bcc2646aa3682098af4d993a643bbc6b63a57c6eb1e", "251dd25f9c5204b56a0020f8f29fe140|qqbar-two_loop_born-0": "00988605255221fb37089ece29b9043e673bf3f58d682e8c25687d2128d54633", "7fa4f5f2b2f7ba439782fe0bf7b8fd0a|gg-two_loop_born-0": "6540484fdee8d46998893019209b8509ca17c86cd86d0e8a269f0f0a126affee", "c17c8285216c14399db6a787c0658df2|gg-two_loop_born-0": "154ab70d186488b8449c0f2fa92aa5550a88537fe865e7663a7bcef09bb90631", "dd1f603f936f66f5f2db5baf6b72388a|gg-two_loop_born-0": "348dd007c511efb475cd1be135b32e4f79399ac14a0d45a5b398d955141b25a9"}')
EXC_SHA = json.loads('"c8343708307356fcac7f4fe02158fb9067a43e8978c6b0b43686bbdecd1b6303"')
PROOF_SHA = json.loads('"9aba3d1ba38d25e0a368007fb8b25441a81f92776a0648034b5d93943dea0f87"')
EXC_GRAPH = json.loads('"D309"')
EXC_FIELD = json.loads('"Re eps^-4 (shared real leading pole, both directions)"')
EXC_REASON = json.loads('"proved shared real leading pole: (7/24) x normalized heavy-emission Born x K at archived500 (C5 certification); the next poles differ"')
EXC_DST_KEYS = json.loads('{"D237": {"stable_id": "97861c40d5271c26e5c1594de7a7372d", "cell": "qqbar-two_loop_born-0"}, "D260": {"stable_id": "2e89dfaaf6918d76ac1aeaa1ddb4ca2d", "cell": "qqbar-two_loop_born-0"}}')
EXC_DST_FILES = json.loads('{"benchmarks/m292c53ee32-b46-batchC/fixtures/graphs/qqbar-two_loop_born-0/2e89dfaaf6918d76ac1aeaa1ddb4ca2d.json.gz": "27e9637fd3cfb5e64ff52e14842ed27264286610ca75c07e081d1165ef9eed4d", "benchmarks/m292c53ee32-b46-batchC/fixtures/graphs/qqbar-two_loop_born-0/97861c40d5271c26e5c1594de7a7372d.json.gz": "4678af416ad7a726ab53218f1bbf047b74df566b49541bd175e93a09923b45b2", "benchmarks/m292c53ee32-b46-batchC/records/producer-record.json.gz": "7ac477ba22eea89701d6ad7c7313dd8696e9d4f9d24ca509ef2fc834b8e77405", "benchmarks/m292c53ee32-b46-batchC/review/reviewer-values.json.gz": "6d58379a5e156f2e63b83da7c7d05646a14ae3dbe40720d3649318d8058b836c"}')
EXC_COUNTS = json.loads('{"forward": 128, "inverse": 128, "occurrences": 32}')
LEAD_PROOF_BORN = json.loads('"409745123717052337610157562524031178832156684873081652546963462341773890682880/36751010761379135768910832476431751149739266970116123006126756523233731960873"')
COUNTS = json.loads('{"before": {"dashboard_complete": 2513, "pending_moves": 8, "total_complete": 2521, "total_graphs": 4482, "gg-two_loop_born-0": [1603, 3313], "qqbar-two_loop_born-0": [388, 639]}, "after": {"total_complete": 2526, "total_graphs": 4482, "gg-two_loop_born-0": [1606, 3313], "qqbar-two_loop_born-0": [390, 639]}}')
PENDING = json.loads('[{"package": "benchmarks/meac331a29c-le6-leading-nc-8graphs", "graphs": 8, "cells": {"qqbar-two_loop_born-0": 2, "gg-two_loop_born-0": 6}, "note": "published at the base revision; its 8 dashboard moves (not_started -> complete) are not yet applied to the dashboard tables and are counted here first"}]')
FAMILY = json.loads('{"integral_family": "M0d83a1568c", "dashboard_n_l0_graphs_of_family": 164, "public_before_this_package": 117, "this_package": 5, "public_after": 122, "open_after": 42, "per_cell_graphs": {"gg-two_loop_born-0": 126, "qqbar-two_loop_born-0": 38}, "note": "n_l^0 graphs of M0d83a1568c in the dashboard tables (gg and q qbar); 117 complete at the base revision, 122 public after this package, 42 open"}')
LEADING = json.loads('{"supported": 214, "public_before": 188, "public_after": 190, "definition": "q qbar n_l^0 graphs whose independent colour inventory has a non-zero N^2 coefficient (leading N_c^2 support); the released numbers stay full SU(3) graph values", "note": "186 complete in the dashboard tables plus D656 and D669 of the preceding package = 188 before; D170 and D309 bring 190 / 214"}')
OVERLAP_RECORD = json.loads('{"base_revision": "dd3d56de638143f3f4c1a95f3af07cf2b172a5e7", "files_scanned": 6231, "gzip_files": 1682, "signed_matches_above_16_digits": 128, "unsigned_matches_above_16_digits": 0, "unexplained_matches_above_16_digits": 0, "graph_id_overlap": 0, "dashboard_key_collisions": 0, "value_bearing_duplicate_keys": 0, "positive_controls": "4/4", "exception_records": {"forward": 128, "inverse": 128}}')
BANK_SHA256 = json.loads('{"masters_S250_v3_hp": "d56522a9d39decf3a956fce7da2f70d7239fad63d4f963a7cabab4ebe2254ed9", "masters_batchC4_hp": "c0c8e16702a7392bc72a7af15f26a7566930689f741f06b977f5b49051f8433e", "masters_S219_v2_basis155_hp": "69686390abae4fd1129fa068cbfd0f5310091eecee1a58fed1cc2e4f95c4edf0", "masters_batchC5_hp": "d13f400df797f5bc83f940a6b8b640adb96a5cb8a5b2560e93bf5f512493a679"}')
BANK_ORDERS = json.loads('{"masters_S250_v3_hp": [-4, 2], "masters_batchC4_hp": null, "masters_S219_v2_basis155_hp": [-4, 3], "masters_batchC5_hp": [-4, 3]}')
VERDICT = json.loads('"5/5 release-with-label"')
AUTH = json.loads('"AUTHORIZED for public benchmark release by three independent cross-model certifications: Gemini 4 Neon for Block 250 v3 and D3687 (PASS), Gemini 4 Neon for D170 and D1754 (PASS-WITH-FINDINGS) and GPT 6.3 Astra for D309 and D1861 (qualified individual releases, orders eps^-4..eps^0, with the proved shared real leading pole of D309), all 5 graphs release-with-label, and by the clean-room numerator checks of GPT 6.3 Astra cited with their exact first-shot or corrected status. Graph-only release: no master bank is shipped."')

HERE = os.path.dirname(os.path.abspath(__file__))
FILES = ["README.md", "results.json", "identity.json", "catalogue_entries.json", "manifest.json", "verify.py", "verification_summary.json"]
PINNED5 = ["README.md", "results.json", "identity.json", "catalogue_entries.json", "verify.py"]
MEMBERS = PINNED5 + ["verification_summary.json"]
CHARTS = ["raw|mu=mt", "exp|mu=mt", "raw|mu2=1", "exp|mu2=1"]
SCI = ["-4", "-3", "-2", "-1", "0"]
VAN = ["-8", "-7", "-6", "-5"]
PARTS = ["10x_alias", "route_AB", "master_AB", "master_ser", "half_ulp", "dec_vs_mp"]
ENTRY_KEYS = ["re", "im", "u_abs_35d", "u_abs", "u_rel", "numerical_zero", "parts"]
MT = fractions.Fraction(3048725841497293, 17592186044416)
ADAPTER = "results.json /graphs/i/key/{stable_id,cell} -> /graphs/i/values/{chart}/{order}/{re,im}; charts raw|mu=mt exp|mu=mt raw|mu2=1 exp|mu2=1 (mu2=1 normalized to mu=1); orders -4..0; optional /graphs/i/eps1_beyond_science_orders/{chart}/{re,im} only for graphs with certified supplementary scope; /graphs/i/vanishing_orders_m8_to_m5/{chart}/{order}/{abs,u_abs}"
decimal.getcontext().prec = 120


def sha(b): return hashlib.sha256(b).hexdigest()
def canon(o): return json.dumps(o, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode()
def dump(o): return (json.dumps(o, indent=1, ensure_ascii=False) + "\n").encode("utf-8")
def sig(s): return s.lstrip("-").split("e")[0].split("E")[0].replace(".", "").lstrip("0")
def key(g): return g["key"]["stable_id"] + "|" + g["key"]["cell"]
def vdig(g): return sha(canon({"values": g["values"], "eps1_beyond_science_orders": g["eps1_beyond_science_orders"], "vanishing_orders_m8_to_m5": g["vanishing_orders_m8_to_m5"]}))
def nchart(c): return c.replace("mu2=1", "mu=1")


def pi_dec():
    c = decimal.getcontext(); c.prec += 6
    lasts, t, s, n, na, d, da = 0, Dm(3), Dm(3), 1, 0, 0, 24
    while s != lasts:
        lasts = s; n, na = n + na, na + 8; d, da = d + da, da + 32; t = (t * n) / d; s += t
    c.prec -= 6; return +s


def gamma_dec():
    """Euler's constant by the Brent-McMillan formula (error ~ exp(-4n))."""
    c = decimal.getcontext(); c.prec += 10
    n = 80; ln_n = Dm(n).ln()
    a = -ln_n; b = Dm(1); u = a; v = b; k = 1
    while True:
        b = b * n * n / (k * k); a = (a * n * n / k + b) / k
        u += a; v += b; k += 1
        if k > 4 * n and abs(a) < Dm(10) ** -(c.prec) and b < Dm(10) ** -(c.prec) * v:
            break
    r = u / v; c.prec -= 10; return +r


PI = pi_dec(); GAMMA = gamma_dec()
MT_D = Dm(MT.numerator) / Dm(MT.denominator)
L_D = -(MT_D * MT_D).ln()
K_D = 2 / ((16 * PI * PI) ** 2 * MT_D * MT_D)
A_CHART = {"raw|mu=mt": -2 * GAMMA, "exp|mu=mt": Dm(0), "raw|mu2=1": 2 * L_D - 2 * GAMMA, "exp|mu2=1": 2 * L_D}


class Ctx:
    def __init__(self, files, extra=None, control=False):
        self.files = files; self.extra = extra or {}; self.control = control; self._j = {}

    def json(self, name):
        if name not in self._j:
            self._j[name] = json.loads(self.files[name].decode("utf-8"))
        return self._j[name]


def has_eps1(n): return n in EPS1


def entries(g):
    """every printed (chart, order, entry) with re/im: science orders and, where released, eps^+1."""
    for ch in CHARTS:
        for o in SCI:
            yield ch, o, g["values"][ch][o]
        if g["eps1_beyond_science_orders"] is not None:
            yield ch, "1", g["eps1_beyond_science_orders"][ch]


def gr(r, n): return [g for g in r["graphs"] if g["display_name"] == n][0]


# ------------------------------------------------------------------ package checks
def c_manifest(x):
    f = []
    lines = [l for l in x.files["MANIFEST.sha256"].decode().splitlines() if l.strip()]
    got = {}
    for l in lines:
        h, _, n = l.partition("  ")
        if n in got: f.append("MANIFEST.sha256 duplicate path " + n)
        got[n] = h
    if sorted(got) != sorted(FILES): f.append("MANIFEST.sha256 lists %s" % sorted(got))
    for n in FILES:
        if got.get(n) != sha(x.files[n]): f.append("MANIFEST digest mismatch: " + n)
    m = x.json("manifest.json")
    for n in PINNED5:
        if m.get("files_sha256", {}).get(n) != sha(x.files[n]): f.append("manifest files_sha256 mismatch: " + n)
    sm = m.get("split_manifest", {})
    if sorted(sm) != ["adapter_sha256", "base_commit", "base_tree_sha256", "control_names", "members"]: f.append("split manifest keys")
    mem = sm.get("members", [])
    if [e.get("path") for e in mem] != MEMBERS or any(sorted(e) != ["mode", "path", "sha256"] or e.get("mode") != "100644" for e in mem): f.append("split manifest member list")
    for e in mem:
        if e.get("path") in x.files and e.get("sha256") != sha(x.files[e["path"]]): f.append("split manifest member digest mismatch: %s" % e.get("path"))
    if sm.get("base_commit") != BASE or sm.get("base_tree_sha256") != BASE_TREE: f.append("split manifest base commit/tree")
    if sm.get("adapter_sha256") != sha(ADAPTER.encode()): f.append("split manifest adapter digest")
    if sm.get("control_names") != [c[0] for c in NC]: f.append("split manifest control names")
    if m.get("inputs_sha256") != INPUT_PINS: f.append("input pins differ")
    if m.get("inputs_content_sha256") != INPUT_CONTENT_PINS: f.append("input content pins differ")
    for k, v in BANK_SHA256.items():
        if m.get("inputs_sha256", {}).get(k) != v: f.append("master bank provenance pin %s differs" % k)
    if m.get("base_revision") != BASE: f.append("base revision differs")
    if m.get("graph_values_sha256") != VALUE_DIGESTS: f.append("graph value digests differ from the verifier's pins")
    if m.get("producer_record_sha256") != RECORD_DIGESTS: f.append("producer record digests differ")
    if m.get("exception_registry_sha256") != EXC_SHA: f.append("exception registry pin differs in manifest.json")
    if m.get("schema") != NAME + "/manifest/v1": f.append("manifest schema")
    return f


def c_schema(x):
    f = []
    r = x.json("results.json")
    for n, s_ in (("results.json", "results"), ("identity.json", "identity"), ("catalogue_entries.json", "catalogue-entries")):
        if x.json(n).get("schema") != "%s/%s/v1" % (NAME, s_): f.append("schema " + n)
    need = ["key", "display_name", "channel", "integral_family", "integral_chart", "lines", "top_mask", "master_block", "colour_support", "colour_inventory",
            "disposition", "isolated_leading_coefficient", "certified_graph_orders", "certification", "labels", "additional_labels", "clean_room_numerator",
            "values", "eps1_beyond_science_orders", "eps1_status", "vanishing_orders_m8_to_m5", "producer_checks"]
    for g in r.get("graphs", []):
        n = g.get("display_name")
        for k in need:
            if k not in g: f.append("%s lacks %s" % (n, k))
        try:
            if not isinstance(g["values"], dict) or list(g["values"]) != CHARTS: f.append("%s values chart names" % n)
            if list(g["vanishing_orders_m8_to_m5"]) != CHARTS: f.append("%s vanishing chart names" % n)
            for ch in CHARTS:
                if list(g["values"][ch]) != SCI: f.append("%s %s science orders" % (n, ch))
                for o in SCI:
                    if list(g["values"][ch][o]) != ENTRY_KEYS: f.append("%s %s eps^%s entry fields" % (n, ch, o))
                if list(g["vanishing_orders_m8_to_m5"][ch]) != VAN or any(list(v) != ["abs", "u_abs"] for v in g["vanishing_orders_m8_to_m5"][ch].values()):
                    f.append("%s %s vanishing orders" % (n, ch))
            if has_eps1(n):
                if not isinstance(g["eps1_beyond_science_orders"], dict) or list(g["eps1_beyond_science_orders"]) != CHARTS or any(list(g["eps1_beyond_science_orders"][c]) != ENTRY_KEYS for c in CHARTS):
                    f.append("%s eps^1 supplementary block" % n)
            elif g["eps1_beyond_science_orders"] is not None:
                f.append("%s carries eps^1 values outside its certified scope" % n)
            if g["certified_graph_orders"] != CERT_ORDERS[n]: f.append("%s certified graph orders" % n)
        except Exception as e:
            f.append("%s structure: %r" % (n, e))
    return f


def c_identity(x):
    f = []
    r, idt, cat = x.json("results.json"), x.json("identity.json"), x.json("catalogue_entries.json")
    gs = r["graphs"]
    if [g["display_name"] for g in gs] != ORDER: f.append("graph list differs from the 5 targets")
    ks = [key(g) for g in gs]
    if len(set(ks)) != len(ks) or len(ks) != 5: f.append("keys not 5 unique")
    if ks != KEYS: f.append("keys differ from pinned keys")
    cells = {}
    for g in gs:
        n = g["display_name"]; t = TARGETS.get(n, {})
        cells[g["key"]["cell"]] = cells.get(g["key"]["cell"], 0) + 1
        if g["channel"] != g["key"]["cell"].split("-")[0]: f.append("channel of " + n)
        for k in ("integral_family", "integral_chart", "lines", "top_mask", "master_block", "colour_support", "colour_inventory", "certification", "eps1_status", "isolated_leading_coefficient"):
            if g.get(k) != t.get(k): f.append("%s of %s" % (k, n))
        if g["disposition"] != "release-with-label": f.append("disposition of " + n)
    if cells != {"qqbar-two_loop_born-0": 2, "gg-two_loop_born-0": 3} or r.get("cells") != cells: f.append("cell counts %s" % cells)
    d = r.get("dispositions", {})
    if any(d.get(n) != "release-with-label" for n in ORDER) or sorted(k for k in d if k not in ORDER) != sorted(BANK_SHA256) or any(not str(d[k]).startswith("not shipped") for k in BANK_SHA256):
        f.append("dispositions")
    mb = r.get("master_banks", {})
    if sorted(mb) != sorted(BANK_SHA256) or any(mb[k].get("sha256") != v or mb[k].get("shipped") is not False for k, v in BANK_SHA256.items()) or {k: mb[k].get("certified_orders") for k in mb} != BANK_ORDERS:
        f.append("master bank dispositions")
    ig = idt.get("graphs", [])
    if [(i["stable_id"] + "|" + i["cell"], i["display_name"]) for i in ig] != [(key(g), g["display_name"]) for g in gs]: f.append("identity graphs differ")
    for i, g in zip(ig, gs):
        if i.get("status_at_base_revision") != "not_started": f.append("status of " + i["display_name"])
        if (i["lines"], i["top_mask"], i["integral_chart"], i["integral_family"]) != (g["lines"], g["top_mask"], g["integral_chart"], g["integral_family"]):
            f.append("identity topology of " + i["display_name"])
    if idt.get("new_graph_count") != 5 or idt.get("base_revision") != BASE: f.append("identity count/base")
    if idt.get("dashboard_counts") != COUNTS: f.append("dashboard counts differ")
    b, a = COUNTS["before"], COUNTS["after"]
    if (b["dashboard_complete"], b["pending_moves"], b["total_complete"], a["total_complete"], a["total_graphs"]) != (2513, 8, 2521, 2526, 4482): f.append("public two-loop recount")
    if a["gg-two_loop_born-0"][0] - b["gg-two_loop_born-0"][0] != 3 or a["qqbar-two_loop_born-0"][0] - b["qqbar-two_loop_born-0"][0] != 2: f.append("per-cell move")
    if (b["gg-two_loop_born-0"], a["gg-two_loop_born-0"], b["qqbar-two_loop_born-0"], a["qqbar-two_loop_born-0"]) != ([1603, 3313], [1606, 3313], [388, 639], [390, 639]): f.append("per-cell counts")
    if idt.get("pending_moves_of_previous_packages") != PENDING: f.append("pending moves of previous packages")
    if idt.get("dashboard_snapshot_total_complete") != 2513: f.append("dashboard snapshot baseline")
    fc = idt.get("family_census", {})
    if fc != FAMILY or r.get("family_census") != fc: f.append("family census")
    if (fc.get("dashboard_n_l0_graphs_of_family"), fc.get("public_before_this_package"), fc.get("this_package"), fc.get("public_after"), fc.get("open_after")) != (164, 117, 5, 122, 42):
        f.append("family census counts")
    lc = idt.get("qqbar_leading_colour_census", {})
    if lc != LEADING or r.get("qqbar_leading_colour_census") != lc or (lc.get("supported"), lc.get("public_before"), lc.get("public_after")) != (214, 188, 190): f.append("q qbar leading N_c^2 census")
    if idt.get("previously_published_keys", {}).get("graphs") != 0: f.append("previously published keys")
    mv = cat.get("dashboard_moves", {})
    if [m["stable_id"] + "|" + m["cell"] for m in mv.get("graphs", [])] != ks: f.append("catalogue moves differ")
    if any(m.get("to") != "complete (release with label)" or m.get("from") != "not_started" for m in mv.get("graphs", [])): f.append("catalogue move target")
    if mv.get("applies_after") != [p["package"] for p in PENDING] or mv.get("new_graph_count") != 5 or mv.get("integral_family") != "M0d83a1568c": f.append("catalogue applies_after")
    if mv.get("public_two_loop") != {"complete_before": 2521, "complete_after": 2526, "total": 4482}: f.append("catalogue public count")
    fm = mv.get("family_M0d83a1568c", {})
    if (fm.get("public_before"), fm.get("public_after"), fm.get("total")) != (117, 122, 164): f.append("catalogue family count")
    if mv.get("qqbar_leading_colour") != {"public_before": 188, "public_after": 190, "supported": 214}: f.append("catalogue leading-colour count")
    dm = r.get("dashboard_move", {})
    if (dm.get("public_two_loop"), dm.get("family_M0d83a1568c"), dm.get("qqbar_leading_N_c^2")) != ("2,521 -> 2,526 / 4,482 (56.2% -> 56.4%)", "117 -> 122 / 164 public (42 open)", "188 -> 190 / 214 public"):
        f.append("results dashboard move")
    if round(100 * 2526 / 4482, 1) != 56.4 or round(100 * 2521 / 4482, 1) != 56.2: f.append("percentages")
    return f


def c_labels(x):
    f = []
    r, idt, cat = x.json("results.json"), x.json("identity.json"), x.json("catalogue_entries.json")
    rd = x.files["README.md"].decode("utf-8")
    if r.get("standing_labels") != STANDING: f.append("standing labels differ")
    if r.get("additional_labels_by_graph") != ADD: f.append("additional labels differ")
    for g in r["graphs"]:
        if g.get("labels") != STANDING: f.append("standing labels of " + g["display_name"])
        if g.get("additional_labels") != ADD.get(g["display_name"]): f.append("additional labels of " + g["display_name"])
        if g.get("clean_room_numerator") != NUMERATOR.get(g["display_name"]): f.append("clean-room numerator record of " + g["display_name"])
    if r.get("failed_or_unmet_first") != UNMET: f.append("results failed_or_unmet_first")
    if r.get("certification_failed_or_unmet_first") != CERT_FAILED: f.append("certification failed_or_unmet_first lists")
    if r.get("numerator_check_failed_or_unmet_first") != NUM_FAILED: f.append("numerator-check failed_or_unmet_first lists")
    if r.get("producer_disclosures") != PRODUCER_FAILED: f.append("producer disclosures")
    if r.get("producer_provenance") != PROVENANCE: f.append("producer provenance statement")
    if list(r)[:3] != ["schema", "package", "failed_or_unmet_first"]: f.append("results: failed_or_unmet_first not first")
    if idt.get("failed_or_unmet_first") != UNMET or cat.get("failed_or_unmet_first") != UNMET: f.append("identity/catalogue failed_or_unmet_first")
    for s_ in STANDING + [a_ for v in ADD.values() for a_ in v] + UNMET + [s for v in CERT_FAILED.values() for s in v] + [s for v in NUM_FAILED.values() for s in v] + [s for v in PRODUCER_FAILED.values() for s in v] + [PROVENANCE]:
        if s_ not in rd: f.append("README lacks: " + s_[:60])
    heads = [l for l in rd.splitlines() if l.startswith("## ")]
    if not heads or heads[0] != "## failed_or_unmet_first": f.append("README: failed_or_unmet_first is not the first section")
    for m_ in ("Claude Opus 5.5", "GPT 6.3 Astra", "Gemini 4 Neon"):
        if m_ not in rd: f.append("README credit " + m_)
    if (r.get("producer_model"), r.get("reviewer_models"), r.get("release_steward_model")) != ("Claude Opus 5.5", ["Gemini 4 Neon", "GPT 6.3 Astra"], "Claude Opus 5.5"): f.append("model credits")
    if r.get("credits") != CREDITS: f.append("credits")
    if r.get("verdict") != VERDICT or r.get("release_authorization") != AUTH: f.append("verdict/authorization")
    lb = cat.get("labels", {})
    if lb.get("verdict") != VERDICT or lb.get("release_authorization") != AUTH or lb.get("standing_labels") != STANDING or lb.get("additional_labels_by_graph") != ADD or lb.get("credits") != CREDITS:
        f.append("catalogue labels")
    for i, t in LABEL_PHRASES:
        if t not in STANDING[i] or t not in rd: f.append("label %d lost: %s" % (i, t))
    for n, ps in GRAPH_PHRASES.items():
        txt = " ".join(ADD[n])
        for p in ps:
            if p not in txt: f.append("additional label of %s lost: %s" % (n, p))
    for n in ORDER:
        st = NUMERATOR[n]["status"]
        if (n == "D3687") != (st == "first-shot agreement") or (n != "D3687" and not st.startswith("corrected")): f.append("numerator status of " + n)
    return f


def c_findings(x):
    f = []
    F = x.json("results.json").get("findings", {})
    want = ["a_inventory_scope", "b_certifications", "c_master_banks", "d_clean_room_numerators", "e_shared_leading_pole", "f_repository_overlap_audit", "g_resources"]
    if list(F) != want: return ["findings keys %s" % list(F)]
    a, b, c, d, e, g, h = (F[k] for k in want)
    if (a["targets"], a["released"], a["withheld"], a["family_public_before"], a["family_public_after"], a["family_graphs"], a["qqbar_leading_public_after"], a["qqbar_leading_supported"]) != (5, 5, 0, 117, 122, 164, 190, 214):
        f.append("finding (a)")
    if {k: v["verdict"] for k, v in b.items()} != {k: v["verdict"] for k, v in CERTS.items()} or {k: v["graphs"] for k, v in b.items()} != {k: v["graphs"] for k, v in CERTS.items()}: f.append("finding (b)")
    if {k: v.get("certified_orders") for k, v in c.items()} != BANK_ORDERS or any(v.get("shipped") is not False for v in c.values()): f.append("finding (c)")
    if sorted(d) != sorted(ORDER) or any(d[n] != NUMERATOR[n] for n in ORDER): f.append("finding (d)")
    if (e.get("graph"), e.get("counterparts"), e.get("ratio"), e.get("order"), e.get("component"), e.get("charts"), e.get("occurrences"), e.get("files"), e.get("records")) != (
            "D309", ["D237", "D260"], "7/24", -4, "re", 4, 32, 4, {"forward": 128, "inverse": 128}):
        f.append("finding (e)")
    if (g["files_scanned"], g["gzip_files"], g["signed_matches_above_16_digits"], g["unsigned_matches_above_16_digits"], g["unexplained_matches_above_16_digits"], g["key_collisions"], g["value_bearing_duplicate_keys"], g["positive_controls"]) != (
            OVERLAP_RECORD["files_scanned"], OVERLAP_RECORD["gzip_files"], 128, 0, 0, 0, 0, "4/4"):
        f.append("finding (f)")
    if h["remote_submissions"] != 0 or h["cost_chf"] != "0.00": f.append("finding (g)")
    return f


def c_digests(x):
    f = []
    m = x.json("manifest.json")
    for g in x.json("results.json")["graphs"]:
        k = key(g); h = vdig(g)
        if h != VALUE_DIGESTS.get(k): f.append("value digest of %s differs from the producer pin" % g["display_name"])
        if h != m.get("graph_values_sha256", {}).get(k): f.append("value digest of %s differs from manifest" % g["display_name"])
    return f


RE46 = re.compile(r"^-?[1-9]\.[0-9]{45}e[+-][0-9]+$")
RE35 = re.compile(r"^[1-9]\.[0-9]{34}e[+-][0-9]+$")
RE3 = re.compile(r"^[1-9]\.[0-9]{2}e[+-][0-9]+$")
RE4 = re.compile(r"^[1-9]\.[0-9]{3}e[+-][0-9]+$")
RE4Z = re.compile(r"^[0-9]\.[0-9]{3}e[+-][0-9]+$")


def c_format(x):
    f = []
    for g in x.json("results.json")["graphs"]:
        n = g["display_name"]
        try:
            for ch, o, e in entries(g):
                for c in ("re", "im"):
                    if not RE46.match(str(e.get(c))): f.append("%s %s %s %s format" % (n, ch, o, c))
                if not RE3.match(str(e.get("u_abs"))): f.append("%s %s %s u_abs format" % (n, ch, o))
                if not RE35.match(str(e.get("u_abs_35d"))): f.append("%s %s %s u_abs_35d format" % (n, ch, o))
                if not (e.get("u_rel") is None or RE4.match(str(e.get("u_rel")))): f.append("%s %s %s u_rel format" % (n, ch, o))
                if list(e.get("parts", {})) != PARTS or not all(RE4Z.match(str(v)) for v in e.get("parts", {}).values()): f.append("%s %s %s parts" % (n, ch, o))
            for ch in CHARTS:
                for o in VAN:
                    v = g["vanishing_orders_m8_to_m5"][ch][o]
                    if not RE4Z.match(str(v.get("abs"))) or not RE3.match(str(v.get("u_abs"))): f.append("%s %s eps^%s vanishing format" % (n, ch, o))
        except Exception as ex:
            f.append("%s format: %r" % (n, ex))
    return f


def c_unc(x):
    f = []
    for g in x.json("results.json")["graphs"]:
        n = g["display_name"]
        for ch, o, e in entries(g):
            try:
                ua, u35 = Dm(e["u_abs"]), Dm(e["u_abs_35d"])
                if not (ua >= Dm.from_float(float(e["u_abs"])) >= u35): f.append("%s %s %s printed u_abs below u_abs_35d" % (n, ch, o))
                ps = [Dm(v) for v in e["parts"].values()]
                if max(ps) > u35 * Dm("1.001") or sum(ps) > u35 * Dm("1.002") or u35 > sum(ps) * Dm("1.002") + u35 * Dm("1e-90"): f.append("%s %s %s allowance parts inconsistent with u_abs_35d" % (n, ch, o))
                z = (Dm(e["re"]) ** 2 + Dm(e["im"]) ** 2).sqrt()
                hu = max(Dm(5) * Dm(10) ** (int(e[c].split("e")[1]) - 46) for c in ("re", "im"))
                if u35 < hu: f.append("%s %s %s u_abs_35d below the half-ULP of the 46-digit print" % (n, ch, o))
                if e["numerical_zero"]:
                    if e["u_rel"] is not None: f.append("%s %s %s u_rel on a zero" % (n, ch, o))
                else:
                    q = Dm(e["u_rel"]) / (u35 / z)
                    if not (Dm("0.999") <= q <= Dm("1.001")): f.append("%s %s %s u_rel inconsistent (%s)" % (n, ch, o, q))
            except Exception as ex:
                f.append("%s %s %s: %r" % (n, ch, o, ex))
    return f


def c_zero(x):
    f = []
    for g in x.json("results.json")["graphs"]:
        n = g["display_name"]
        try:
            for ch, o, e in entries(g):
                z2 = Dm(e["re"]) ** 2 + Dm(e["im"]) ** 2; u2 = Dm(e["u_abs_35d"]) ** 2
                if bool(e["numerical_zero"]) != (z2 <= u2): f.append("%s %s %s zero flag vs floor" % (n, ch, o))
                if bool(e["numerical_zero"]) != (o in ZERO_ORDERS[n]): f.append("%s %s eps^%s zero pattern differs from the certified pattern" % (n, ch, o))
            for ch in CHARTS:
                for o in VAN:
                    v = g["vanishing_orders_m8_to_m5"][ch][o]
                    if Dm(v["abs"]) > Dm(v["u_abs"]): f.append("%s %s eps^%s is not a numerical zero" % (n, ch, o))
        except Exception as ex:
            f.append("%s zero: %r" % (n, ex))
    return f


def c_const(x):
    f = []
    r = x.json("results.json")
    if r.get("m_t_GeV_exact") != "3048725841497293/17592186044416" or fractions.Fraction(173.3) != MT: f.append("m_t")
    if r.get("conventions") != {"raw|mu=mt": "S e^{-2 gamma_E eps}", "exp|mu=mt": "S", "raw|mu2=1": "S e^{(2L - 2 gamma_E) eps}", "exp|mu2=1": "S e^{2 L eps}", "L": "ln(1/m_t^2)"}:
        f.append("chart conventions")
    if abs(GAMMA - Dm("0.57721566490153286060651209008240243104215933593992359880576723488486772677766467")) > Dm("1e-78"): f.append("gamma_E")
    if abs(PI - Dm("3.14159265358979323846264338327950288419716939937510582097494459230781640628620899")) > Dm("1e-78"): f.append("pi")
    if abs(float(L_D) - math.log(1 / float(MT) ** 2)) > 1e-12: f.append("L")
    return f


def transport(g, ch, comp, top):
    """orders -4..top of chart ch from exp|mu=mt: {order: (value, tolerance)}; eps^-8..eps^-5 enter through abs + u_abs."""
    a = A_CHART[ch]; S = dict(g["values"]["exp|mu=mt"])
    if top >= 1: S["1"] = g["eps1_beyond_science_orders"]["exp|mu=mt"]
    V = g["vanishing_orders_m8_to_m5"]["exp|mu=mt"]
    out = {}
    for n in range(-4, top + 1):
        val = Dm(0); tol = Dm(0)
        for j in range(-8, n + 1):
            cf = a ** (n - j) / math.factorial(n - j)
            if j < -4:
                tol += (Dm(V[str(j)]["abs"]) + Dm(V[str(j)]["u_abs"])) * abs(cf)
            else:
                val += Dm(S[str(j)][comp]) * cf; tol += Dm(S[str(j)]["u_abs"]) * abs(cf)
        out[n] = (val, tol)
    return out


def c_transport(x):
    f = []
    for g in x.json("results.json")["graphs"]:
        try:
            top = 1 if g["eps1_beyond_science_orders"] is not None else 0
            for ch in CHARTS:
                if ch == "exp|mu=mt": continue
                T = dict(g["values"][ch])
                if top: T["1"] = g["eps1_beyond_science_orders"][ch]
                for comp in ("re", "im"):
                    for n, (val, tol) in transport(g, ch, comp, top).items():
                        e = T[str(n)]
                        if abs(Dm(e[comp]) - val) > tol + Dm(e["u_abs"]): f.append("%s %s eps^%d %s breaks the exact chart transport" % (g["display_name"], ch, n, comp))
        except Exception as ex:
            f.append("%s transport: %r" % (g.get("display_name"), ex))
    return f


def c_mpmath(x):
    if x.control:
        return []
    try:
        import mpmath
    except Exception:
        print("mpmath: not available (optional cross-check skipped)")
        return []
    mpmath.mp.dps = 80
    f = []
    if abs(mpmath.mpf(str(GAMMA)) - mpmath.euler) > mpmath.mpf("1e-75"): f.append("mpmath gamma_E")
    if abs(mpmath.mpf(str(PI)) - mpmath.pi) > mpmath.mpf("1e-75"): f.append("mpmath pi")
    mt = mpmath.mpf(MT.numerator) / MT.denominator
    if abs(mpmath.mpf(str(L_D)) - mpmath.log(1 / mt ** 2)) > mpmath.mpf("1e-75"): f.append("mpmath L")
    k = 0
    for g in x.json("results.json")["graphs"]:
        S = dict(g["values"]["exp|mu=mt"]); top = 0
        if g["eps1_beyond_science_orders"] is not None: S["1"] = g["eps1_beyond_science_orders"]["exp|mu=mt"]; top = 1
        V = g["vanishing_orders_m8_to_m5"]["exp|mu=mt"]
        for ch in ("raw|mu=mt", "exp|mu2=1", "raw|mu2=1"):
            a = {"raw|mu=mt": -2 * mpmath.euler, "exp|mu2=1": 2 * mpmath.log(1 / mt ** 2), "raw|mu2=1": 2 * mpmath.log(1 / mt ** 2) - 2 * mpmath.euler}[ch]
            T = dict(g["values"][ch])
            if top: T["1"] = g["eps1_beyond_science_orders"][ch]
            for nn in range(-2, top + 1):
                for comp in ("re", "im"):
                    v = sum(mpmath.mpf(S[str(j)][comp]) * a ** (nn - j) / mpmath.factorial(nn - j) for j in range(-4, nn + 1))
                    tol = sum(mpmath.mpf(S[str(j)]["u_abs"]) * abs(a) ** (nn - j) / mpmath.factorial(nn - j) for j in range(-4, nn + 1))
                    tol += sum((mpmath.mpf(V[str(j)]["abs"]) + mpmath.mpf(V[str(j)]["u_abs"])) * abs(a) ** (nn - j) / mpmath.factorial(nn - j) for j in range(-8, -4))
                    k += 1
                    if abs(v - mpmath.mpf(T[str(nn)][comp])) > tol + mpmath.mpf(T[str(nn)]["u_abs"]): f.append("mpmath transport %s %s %d %s" % (g["display_name"], ch, nn, comp))
        for ch in CHARTS:
            if g["display_name"] == EXC_GRAPH:
                pred = mpmath.mpf(7) / 24 * mpmath.mpf(fractions.Fraction(LEAD_PROOF_BORN).numerator) / fractions.Fraction(LEAD_PROOF_BORN).denominator * 2 / ((16 * mpmath.pi ** 2) ** 2 * mt ** 2)
                k += 1
                if abs(pred - mpmath.mpf(g["values"][ch]["-4"]["re"])) > mpmath.mpf(g["values"][ch]["-4"]["u_abs"]): f.append("mpmath leading-pole prediction %s" % ch)
    print("mpmath: available %s; gamma_E, pi, L, %d transports and leading-pole predictions cross-checked at 80 digits: %s" % (mpmath.__version__, k, "ok" if not f else "FAIL"))
    return f


# ------------------------------------------------------------------ overlap-exception registry (D309 shared real leading pole)
def ptr_get(o, p):
    for t in p.lstrip("/").split("/"):
        t = t.replace("~1", "/").replace("~0", "~")
        o = o[int(t)] if isinstance(o, list) else o[t]
    return o


def reverse(z):
    q = dict(z)
    for k in ("sha", "key", "location", "literal_sha"):
        q["src_" + k], q["dst_" + k] = z["dst_" + k], z["src_" + k]
    return q


def common_digits(a, b):
    ta, tb = sig(a), sig(b); c = 0
    while c < min(len(ta), len(tb)) and ta[c] == tb[c]: c += 1
    return c


_XCACHE = {}
_SCACHE = {}


def c_exceptions(x):
    """the pinned registry of reciprocal overlap exceptions: structure, pairing, multiplicity, literals and the recomputed proof."""
    f = []
    r = x.json("results.json"); reg_ = x.json("identity.json").get("overlap_exceptions", {})
    rs = sha(x.files["results.json"])
    recs = reg_.get("records", [])
    proof = reg_.get("proof", {})
    if sha(canon(recs)) != EXC_SHA: f.append("registry differs from the verifier's pinned exception registry digest")
    if sha(canon(proof)) != PROOF_SHA: f.append("proof slice differs from its pinned digest")
    REQ = ["src_sha", "dst_sha", "field", "chart", "order", "sign", "analytic_reason", "src_key", "dst_key", "component", "src_location", "dst_location", "src_literal_sha", "dst_literal_sha", "proof_sha"]
    fwd = [z for z in recs if z.get("src_sha") == rs]
    inv = [z for z in recs if z.get("dst_sha") == rs]
    if len(fwd) + len(inv) != len(recs): f.append("stale exception records: %d record(s) reference neither side of this results.json" % (len(recs) - len(fwd) - len(inv)))
    seen = set()
    for z in recs:
        if sorted(z) != sorted(REQ): f.append("exception record fields"); break
        s_ = json.dumps(z, sort_keys=True)
        if s_ in seen: f.append("duplicate exception record (extra occurrence)")
        seen.add(s_)
    fwdset = {json.dumps(z, sort_keys=True) for z in fwd}; invset = {json.dumps(z, sort_keys=True) for z in inv}
    for z in fwd:
        if json.dumps(reverse(z), sort_keys=True) not in invset: f.append("inverse record missing for %s" % z.get("dst_location")); break
    for z in inv:
        if json.dumps(reverse(z), sort_keys=True) not in fwdset: f.append("forward record missing for an inverse record (surplus inverse)"); break
    g309 = gr(r, EXC_GRAPH); gi = [g["display_name"] for g in r["graphs"]].index(EXC_GRAPH)
    dsts = {}
    for z in fwd:
        try:
            if (z["field"], z["analytic_reason"], z["proof_sha"]) != (EXC_FIELD, EXC_REASON, PROOF_SHA): f.append("exception field/reason/proof digest changed")
            if (z["order"], z["sign"], z["component"]) != (-4, "+", "re"): f.append("exception record outside the proved real leading pole (order %s sign %s %s): finite or sign change" % (z["order"], z["sign"], z["component"]))
            if z["src_key"] != g309["key"]: f.append("exception source key is not " + EXC_GRAPH)
            if z["dst_key"] not in [v for v in EXC_DST_KEYS.values()]: f.append("exception destination key outside D237/D260")
            if z["dst_sha"] not in EXC_DST_FILES.values(): f.append("exception destination file digest changed (stale record)")
            m = re.fullmatch(r"/graphs/(\d+)/values/([^/]+)/(-?\d+)/(re|im)", z["src_location"])
            if not m or int(m.group(1)) != gi or nchart(m.group(2)) != z["chart"] or m.group(3) != str(z["order"]) or m.group(4) != z["component"]: f.append("exception source pointer/chart mismatch: " + z["src_location"])
            else:
                lit = ptr_get(r, z["src_location"])
                if sha(lit.encode()) != z["src_literal_sha"]: f.append("exception source literal digest mismatch at " + z["src_location"])
            dl = z["dst_location"].split("#member-byte=")[0]
            if EXC_DST_FILES.get(dl) != z["dst_sha"]: f.append("exception destination file/location mismatch: " + dl)
            dsts.setdefault(z["dst_location"], []).append(z["chart"])
        except Exception as ex:
            f.append("exception record unreadable %r" % ex)
    if len(fwd) != EXC_COUNTS["forward"] or len(inv) != EXC_COUNTS["inverse"]: f.append("exception multiplicity %d forward / %d inverse (expected %d / %d)" % (len(fwd), len(inv), EXC_COUNTS["forward"], EXC_COUNTS["inverse"]))
    if len(dsts) != EXC_COUNTS["occurrences"] or any(sorted(v) != sorted(nchart(c) for c in CHARTS) for v in dsts.values()): f.append("exception occurrences x charts not exact")
    # recompute the proof: (7/24) x normalized Born x K reproduces the shared real leading pole of every chart within u_abs
    try:
        if (proof.get("ratio"), proof.get("graph"), proof.get("counterparts"), proof.get("order"), proof.get("component"), len(proof.get("master_poles", {})), proof.get("checks")) != ("7/24", EXC_GRAPH, ["D237", "D260"], -4, "real", 20, 78):
            f.append("proof slice content")
        born = fractions.Fraction(proof["born"]); ratio = fractions.Fraction(proof["ratio"])
        pred = Dm(ratio.numerator) / Dm(ratio.denominator) * Dm(born.numerator) / Dm(born.denominator) * K_D
        for ch in CHARTS:
            e = g309["values"][ch]["-4"]
            if abs(pred - Dm(e["re"])) > Dm(e["u_abs"]): f.append("recomputed leading-pole proof does not reproduce %s %s Re eps^-4" % (EXC_GRAPH, ch))
            if common_digits(format(pred, ".45e"), e["re"]) <= 16: f.append("recomputed leading pole agrees with %s %s in 16 or fewer digits" % (EXC_GRAPH, ch))
        # adjacent distinct finite value: the next pole is not part of the proved relation
        for ch in CHARTS:
            if abs(Dm(g309["values"][ch]["-3"]["re"]) - pred) <= Dm(g309["values"][ch]["-3"]["u_abs"]): f.append("adjacent order coincides with the leading-pole prediction")
    except Exception as ex:
        f.append("proof recomputation failed %r" % ex)
    # repository side (immutable bytes of the exception files), when available
    srcs = {}
    for rel in EXC_DST_FILES:
        if rel in x.extra: srcs[rel] = x.extra[rel]
        elif ROOT is not None and os.path.isfile(os.path.join(ROOT, rel)): srcs[rel] = open(os.path.join(ROOT, rel), "rb").read()
        elif ROOT is not None: f.append("exception file missing from the checkout: " + rel)
    if srcs:
        comps = components(r); cdig = sha(canon(sorted(comps.items())))
        for rel, raw in srcs.items():
            if sha(raw) != EXC_DST_FILES[rel]: f.append("exception file changed (stale record): " + rel); continue
            ck = (rel, sha(raw), cdig)
            if ck not in _XCACHE:
                try:
                    b = read_member(rel, raw)
                except Exception:
                    _XCACHE[ck] = None
                else:
                    found = {}
                    for m in RUN.finditer(b):
                        t = sig(m.group(0).decode())
                        if len(t) < 15 or t[:15] not in comps: continue
                        lit = DLIT.match(b, m.start()).group(0).decode()
                        for cmp_ in comps[t[:15]]:
                            if common_digits(lit, cmp_[7]) > 16:
                                found.setdefault(rel + "#member-byte=%d" % m.start(), []).append((cmp_, lit, lit.startswith("-") == cmp_[5]))
                    _XCACHE[ck] = (b, found)
            if _XCACHE[ck] is None:
                f.append("exception file unreadable: " + rel); continue
            b, found = _XCACHE[ck]
            recd = {loc: [z for z in fwd if z["dst_location"] == loc] for loc in dsts if loc.startswith(rel + "#")}
            for loc, hits in found.items():
                zs = recd.get(loc, [])
                for cmp_, lit, same in hits:
                    ok = [z for z in zs if z["chart"] == nchart(cmp_[1]) and str(z["order"]) == cmp_[2] and z["component"] == cmp_[3] and z["dst_literal_sha"] == sha(lit.encode()) and same]
                    if not ok: f.append("unexplained agreement above 16 digits: %s %s eps^%s %s at %s" % (cmp_[0], cmp_[1], cmp_[2], cmp_[3], loc))
            for loc, zs in recd.items():
                if loc not in found: f.append("unused exception record at %s" % loc)
                for z in zs:
                    m = DLIT.match(b, int(loc.split("=")[1]))
                    if not m or sha(m.group(0)) != z["dst_literal_sha"]: f.append("destination literal changed at " + loc)
    return f


# ------------------------------------------------------------------ repository guard (value-bearing tables only)
RUN = re.compile(rb"-?[0-9.]{16,}")
DLIT = re.compile(rb"-?[0-9.]+(?:[eE][+-]?[0-9]+)?")
VAL = re.compile(r"[0-9]\.[0-9]{14,}")
TABLES = ("results.json", "release-table.json", "results.json.gz", "release-table.json.gz")
ROOT = None
_hd = os.path.dirname(HERE)
if os.path.basename(_hd) == "benchmarks" and os.path.basename(HERE) == NAME and os.path.isdir(os.path.join(os.path.dirname(_hd), "dashboard")):
    ROOT = os.path.dirname(_hd)
TREE = None


def components(results):
    out = {}
    for g in results["graphs"]:
        for ch, o, e in entries(g):
            for c in ("re", "im"):
                m = sig(str(e[c]))
                if len(m) >= 15:
                    out.setdefault(m[:15], []).append((g["display_name"], ch, o, c, m, str(e[c]).startswith("-"), g["key"]["stable_id"], str(e[c])))
    return out


def read_member(rel, b):
    if rel.endswith(".gz"):
        return gzip.decompress(b)
    return b


def is_table(rel):
    return rel.startswith("benchmarks/") and rel.split("/")[-1] in TABLES


def strip_ids(o):
    if isinstance(o, dict):
        return {k: strip_ids(v) for k, v in o.items() if k not in ("stable_id", "cell", "key")}
    if isinstance(o, list):
        return [strip_ids(v) for v in o]
    return o


def keyed_records(o, keys, out):
    """graph records of a table under a key of this package: (key, value_bearing)."""
    if isinstance(o, dict):
        k = o.get("key") if isinstance(o.get("key"), dict) else o
        sid, cell = k.get("stable_id"), k.get("cell")
        if isinstance(sid, str) and isinstance(cell, str) and sid + "|" + cell in keys:
            out.append((sid + "|" + cell, bool(VAL.search(json.dumps(strip_ids(o))))))
        for v in o.values(): keyed_records(v, keys, out)
    elif isinstance(o, list):
        for v in o: keyed_records(v, keys, out)


def scan_table(rel, b, comps, keys, sids):
    """failures and census of one value-bearing table (already decompressed)."""
    f, info = [], {"cites": False, "dups": 0, "copies": 0, "tolerated": 0}
    txt = b.decode("utf-8", "replace")
    cites_pkg = ("benchmarks/" + NAME) in txt
    try:
        recs = []; keyed_records(json.loads(txt), keys, recs)
    except Exception:
        recs = []
    for k, vb in recs:
        if vb:
            info["dups"] += 1; f.append("value-bearing duplicate of %s in %s" % (k, rel))
    for m in RUN.finditer(b):
        raw = m.group(0).decode(); t = raw.lstrip("-").replace(".", "").lstrip("0")
        if len(t) < 15 or t[:15] not in comps:
            continue
        best, bl = 0, []
        for cmp_ in comps[t[:15]]:
            c = 0; mm = cmp_[4]
            while c < min(len(t), len(mm)) and t[c] == mm[c]: c += 1
            if c > best: best, bl = c, [cmp_]
            elif c == best: bl.append(cmp_)
        if best <= 16:
            continue
        for cmp_ in bl:
            if cites_pkg or cmp_[6] in txt:
                info["tolerated"] += 1; info["cites"] = True
            else:
                info["copies"] += 1
                f.append("%s copy of %s %s eps^%s %s in %s (%d digits) without a citation of this package" % ("signed" if raw.startswith("-") == cmp_[5] else "unsigned", cmp_[0], cmp_[1], cmp_[2], cmp_[3], rel, best))
    return f, info


def tree_files():
    out = []
    for dp, dn, fn in os.walk(os.path.join(ROOT, "benchmarks")):
        dn.sort()
        rel_dp = os.path.relpath(dp, ROOT).replace(os.sep, "/")
        if rel_dp == "benchmarks/" + NAME or rel_dp.startswith("benchmarks/" + NAME + "/"):
            continue
        for n in sorted(fn):
            out.append(rel_dp + "/" + n)
    return out


def build_tree():
    T = {"files": 0, "tables": {}, "mentions": 0, "gzip_bad": []}
    sids = [k.split("|")[0] for k in KEYS]
    for rel in tree_files():
        p = os.path.join(ROOT, rel)
        if os.path.islink(p) or not os.path.isfile(p):
            continue
        T["files"] += 1
        if is_table(rel):
            b = open(p, "rb").read()
            try:
                T["tables"][rel] = read_member(rel, b)
            except Exception:
                T["gzip_bad"].append(rel)
        elif not rel.endswith(".gz"):
            b = open(p, "rb").read()
            T["mentions"] += sum(b.count(s.encode()) for s in sids)
    return T


def overlap_scan(results, extra):
    """returns (failures, census)."""
    global TREE
    f = []
    comps = components(results)
    keys = set(KEYS); sids = [k.split("|")[0] for k in KEYS]
    if ROOT is not None and TREE is None:
        TREE = build_tree()
    tables, mentions, gzip_bad = {}, 0, []
    if TREE is not None:
        tables = dict(TREE["tables"]); mentions = TREE["mentions"]; gzip_bad = list(TREE["gzip_bad"])
    for rel, b in extra.items():
        if rel in EXC_DST_FILES:
            continue
        if not is_table(rel):
            mentions += sum(b.count(s.encode()) for s in sids); continue
        try:
            tables[rel] = read_member(rel, b)
        except Exception:
            gzip_bad.append(rel)
    if gzip_bad: f.append("unreadable value-table gzip members: %s" % gzip_bad[:3])
    dups = copies = tolerated = citing = 0
    cdig = sha(canon(sorted(comps.items())))
    tree_rels = set(TREE["tables"]) if TREE is not None else set()
    for rel in sorted(tables):
        if rel in tree_rels and rel not in extra:
            ck = (rel, cdig)
            if ck not in _SCACHE: _SCACHE[ck] = scan_table(rel, tables[rel], comps, keys, sids)
            ff, info = _SCACHE[ck]
        else:
            ff, info = scan_table(rel, tables[rel], comps, keys, sids)
        f += ff; dups += info["dups"]; copies += info["copies"]; tolerated += info["tolerated"]; citing += info["cites"]
    census = {"tree": TREE is not None, "benchmark_files": TREE["files"] if TREE else 0, "value_tables": len(tables), "duplicate_keys": dups,
              "uncited_value_copies": copies, "cited_value_matches_tolerated": tolerated, "citing_tables": citing, "metadata_references_informational": mentions}
    return f, census


def future_citations(results):
    """synthetic later-package files that cite this package: metadata, allow-lists, catalogues, dashboard rows (must not trip the guard)."""
    g0 = gr(results, EXC_GRAPH); g1 = results["graphs"][-1]
    v0 = g0["values"]["exp|mu=mt"]["-4"]["re"]; v1 = g1["values"]["raw|mu=mt"]["0"]["im"]
    meta = {"provenance": [{"stable_id": g["key"]["stable_id"], "cell": g["key"]["cell"], "display_name": g["display_name"], "source": "benchmarks/" + NAME} for g in results["graphs"]]}
    allow = {"graphs": [], "allow_list": [{"candidate": "Dx", "published": g0["display_name"], "published_stable_id": g0["key"]["stable_id"], "published_file": "benchmarks/" + NAME + "/results.json",
                                           "published_values": {"exp|mu=mt": v0}}]}
    recount = {"moves": [{"stable_id": g["key"]["stable_id"], "cell": g["key"]["cell"], "from": "not_started", "to": "complete"} for g in results["graphs"]], "source": "benchmarks/" + NAME}
    coincide = {"graphs": [{"key": {"stable_id": "f" * 32, "cell": g1["key"]["cell"]}, "values": {"raw|mu=mt": {"0": {"im": v1}}}}], "note": "value agrees with " + g1["key"]["stable_id"]}
    return {"benchmarks/zz-later/README.md": ("cites " + " ".join(g["key"]["stable_id"] for g in results["graphs"]) + " " + v0).encode(),
            "benchmarks/zz-later/identity.json": dump(meta), "benchmarks/zz-later/catalogue_entries.json": dump({"dashboard_moves": {"graphs": meta["provenance"]}}),
            "benchmarks/zz-later/results.json": dump(allow), "benchmarks/zz-recount/results.json": dump(recount), "benchmarks/zz-other/release-table.json.gz": gzip.compress(dump(coincide)),
            "dashboard/data.json": dump(recount)}


def c_overlap(x):
    f = []
    r = x.json("results.json")
    zo = r.get("zero_overlap", {})
    for k, v in OVERLAP_RECORD.items():
        if zo.get(k) != v: f.append("recorded overlap census %s differs" % k)
    iz = x.json("identity.json").get("zero_overlap", {})
    if (iz.get("unsigned_matches_above_16_digits"), iz.get("unexplained_matches_above_16_digits"), iz.get("value_bearing_duplicate_keys"), iz.get("graph_id_overlap"), iz.get("signed_matches_above_16_digits")) != (0, 0, 0, 0, 128):
        f.append("identity overlap record")
    try:
        ff, census = overlap_scan(r, x.extra)
    except Exception as ex:
        ff, census = ["overlap scan error %r" % ex], {}
    f += ff
    if not x.control:
        try:
            tf, tc = overlap_scan(r, future_citations(r))
        except Exception as ex:
            tf, tc = ["tolerance self-test error %r" % ex], {}
        if tf: f.append("later citations of this package would trip the guard: %s" % tf[:2])
        if tc.get("cited_value_matches_tolerated", 0) < 2: f.append("tolerance self-test did not exercise cited matches")
        census["future_citation_self_test"] = "pass" if not tf else "FAIL"
        census["exception_files_checked"] = (ROOT is not None)
        print("overlap tree scan: %s" % json.dumps(census, sort_keys=True))
    return f


def _p(*parts): return "".join(parts)


HYG = [re.compile(p) for p in (
    _p("/", "shared"), _p("/", "home/"), _p("/", "common/"), _p("/", "scratch"), _p("/", "tmp/"), "\\x40", _p("(?i)co-", "authored"),
    _p("(?i)\\b(?:as", "tra|ne", "on|o", "p[0-9a-z]*)-v[0-9]"), _p("(?i)\\bopH", "H\\b"), _p("\\bH", "H\\b"), _p("(?i)lib", "modibp"), _p("\\bH", "V\\b"), _p("(?i)\\bh", "v\\b"),
    _p("\\bV", "1\\b"), _p("\\bP3", "_V1\\b"), _p("\\bP2", "_V1\\b"), _p("\\bM", "9\\b"), _p("\\bM", "5\\b"), _p("(?i)\\b[a-z]{2}-(?:wor", "ker|ag", "ent)\\b"), _p("(?i)lute", "am"), _p("(?i)\\.l", "u\\b"),
    _p("(?i)g1", "_\\w+"), _p("(?i)set", "prec"), _p("(?<![A-Za-z0-9_])(?:P|W|PROD|OU", "T|AS", "TRA|Q_", "INV|G_", "INV|P3_", "V", "1|P2_", "V", "1|M", "9|M", "5|C[0-9]|D[0-9]|D3", "V3|C2_", "REV|IND_", "NUM)/"),
    _p("(?i)porce", "lain"), _p("(?i)release-", "worktrees"), _p("(?i)\\bsl", "urm|\\bsba", "tch|\\bjob[_ ]?i", "d"), _p("(?i)task", "set"), _p("(?i)ht", "tps?://"),
    _p("(?i)\\bcores?\\s+", "\\d"), _p("(?i)live", "red"), _p("(?i)\\bnat", "ive\\b"), _p("(?i)\\bpar", "ent\\b"), _p("(?i)ube", "lix"), _p("(?i)itph", "lies"),
    _p("(?i)\\bwork", "er\\b"), _p("(?i)\\bclus", "ter\\b"), _p("(?i)\\bsched", "uler\\b"), _p("(?i)msg", "board"), _p("(?i)vhir", "schi"), _p("(?i)gm", "ail"),
    _p("\\brun", "\\.sh\\b"), _p("(?i)\\bsess", "ion\\b"), _p("(?i)\\bthr", "ead\\b"), _p("(?i)\\bsub-?", "agent\\b"), _p("(?i)\\bt", "3\\b"), _p("(?i)\\bP", "ID\\b"),
    _p("(?i)ledger_", "reconcile"), _p("(?i)contract_", "eac"), _p("(?i)\\bpre", "reg\\b"), _p("(?i)\\bpg", "rep\\b"), _p("(?i)\\bsig", "term\\b"), _p("(?i)\\bnore", "ply\\b"))]
MODEL = re.compile(r"\b(?:Claude|GPT|Gemini|Opus|Sonnet|Haiku|Llama|Mistral)\b[ -]?[0-9][0-9.]*(?: [A-Z][a-z]+)?")
ALLOWED_MODELS = {"Claude Opus 5.5", "GPT 6.3 Astra", "Gemini 4 Neon"}


def c_hygiene(x):
    f = []
    for n in FILES + ["MANIFEST.sha256"]:
        t = x.files[n].decode("utf-8", "replace")
        for p in HYG:
            m = p.search(t)
            if m: f.append("%s: forbidden text %r" % (n, t[max(0, m.start() - 20):m.end() + 20]))
        if "\x40" in t: f.append("%s: at sign" % n)
        for m in re.finditer(r"\b(?:Claude Opus|GPT|Gemini) [0-9][0-9.]*(?: [A-Z][a-z]+)?", t):
            if m.group(0) not in ALLOWED_MODELS: f.append("%s: uncredited model name %r" % (n, m.group(0)))
    return f


def c_summary(x):
    f = []
    try:
        s = x.json("verification_summary.json")
    except Exception as ex:
        return ["summary unreadable %r" % ex]
    if s.get("schema") != NAME + "/verification-summary/v1": f.append("summary schema")
    if [c["name"] for c in s.get("checks", [])] != [c[0] for c in CHECKS] or any(c.get("result") != "pass" for c in s.get("checks", [])): f.append("summary checks")
    if [(n["mode"], n["mutation"], n["predicted"]) for n in s.get("negative_controls", [])] != [(m, d, p) for m, d, p, _ in NC] or not all(n.get("detected") for n in s.get("negative_controls", [])):
        f.append("summary negative controls")
    if s.get("negative_controls_detected") != [len(NC), len(NC)]: f.append("summary control count")
    for n in PINNED5:
        if s.get("files_sha256", {}).get(n) != sha(x.files[n]): f.append("summary digest of " + n)
    if "manifest.json" in s.get("files_sha256", {}): f.append("summary carries a manifest digest (self-reference)")
    if s.get("failed_or_unmet_first") != UNMET: f.append("summary failed_or_unmet_first")
    return f


CHECKS = [("manifest_and_pins", c_manifest), ("schema", c_schema), ("identity_and_counts", c_identity), ("labels_credits_disclosures", c_labels),
          ("findings_content", c_findings), ("values_verbatim_digests", c_digests), ("value_format", c_format), ("uncertainty_consistency", c_unc),
          ("zero_floor_and_poles", c_zero), ("constants", c_const), ("chart_transport", c_transport), ("optional_mpmath_crosscheck", c_mpmath),
          ("overlap_exception_registry", c_exceptions), ("repository_guard", c_overlap), ("public_text_hygiene", c_hygiene), ("summary_consistency", c_summary)]


def run_checks(files, extra=None, control=False, verbose=False):
    x = Ctx(files, extra, control)
    res = []
    for name, fn in CHECKS:
        try:
            fl = fn(x)
        except Exception as ex:
            fl = ["exception %r" % ex]
        res.append((name, fl))
        if verbose:
            print("%-32s %s %s" % (name, " PASS " if not fl else " FAIL ", "" if not fl else "; ".join(fl[:3])))
    return res


def load_files():
    out = {}
    for n in FILES + ["MANIFEST.sha256"]:
        p = os.path.join(HERE, n)
        out[n] = open(p, "rb").read() if os.path.isfile(p) else b"{}"
    return out


# ------------------------------------------------------------------ negative controls
def refresh_registry(files):
    """incidental digest refresh: the registry's results.json side follows the mutated results.json (literal digests do not)."""
    idt = json.loads(files["identity.json"]); old = idt["overlap_exceptions"]["results_sha256"]; new = sha(files["results.json"])
    if old != new:
        for z in idt["overlap_exceptions"]["records"]:
            if z["src_sha"] == old: z["src_sha"] = new
            if z["dst_sha"] == old: z["dst_sha"] = new
        idt["overlap_exceptions"]["results_sha256"] = new
        files["identity.json"] = dump(idt)
        return sha(canon(idt["overlap_exceptions"]["records"]))
    return None


def resign(files, registry_pin=None):
    newpin = refresh_registry(files)
    m = json.loads(files["manifest.json"])
    if newpin is not None or registry_pin is not None:
        m["exception_registry_sha256"] = registry_pin or newpin
        globals()["_EXC_OVERRIDE"] = registry_pin or newpin
    m["files_sha256"] = {n: sha(files[n]) for n in PINNED5}
    for e in m["split_manifest"]["members"]:
        e["sha256"] = sha(files[e["path"]])
    files["manifest.json"] = dump(m)
    files["MANIFEST.sha256"] = "".join("%s  %s\n" % (sha(files[n]), n) for n in sorted(FILES)).encode()


def resign_values(files):
    r = json.loads(files["results.json"]); m = json.loads(files["manifest.json"])
    m["graph_values_sha256"] = {key(g): vdig(g) for g in r["graphs"]}
    files["manifest.json"] = dump(m); resign(files)


def edit(files, name, fn, values=False):
    o = json.loads(files[name]); fn(o); files[name] = dump(o)
    if values: resign_values(files)
    else: resign(files)


def edit_registry(files, fn):
    """mutate the exception registry and re-pin it as an incidental digest, so that only the semantic check can object."""
    idt = json.loads(files["identity.json"]); fn(idt["overlap_exceptions"]); files["identity.json"] = dump(idt)
    resign(files, registry_pin=sha(canon(idt["overlap_exceptions"]["records"])))


def edit_text(files, old, new, name="README.md"):
    t = files[name].decode("utf-8")
    if old not in t: raise RuntimeError("control anchor missing: " + old[:40])
    files[name] = t.replace(old, new, 1).encode("utf-8"); resign(files)


def bump(s):
    m, e = s.split("e"); d = m[-1]
    return m[:-1] + ("0" if d == "9" else str(int(d) + 1)) + "e" + e


def shift(e, comp, k):
    e[comp] = format(Dm(e[comp]) + k * Dm(e["u_abs"]), ".45e")


def vrun(rel, data): return {rel: data}


def comp_value(files, n, ch="exp|mu=mt", o="0", c="re"):
    g = gr(json.loads(files["results.json"]), n)
    return (g["eps1_beyond_science_orders"][ch] if o == "1" else g["values"][ch][o])[c]


def neg(v): return v[1:] if v.startswith("-") else "-" + v
def trunc17(v): return ("-" if v.startswith("-") else "") + v.lstrip("-").split("e")[0][:18] + "e" + v.split("e")[1]
def gkey(F, n): return dict(gr(json.loads(F["results.json"]), n)["key"])
def fwd_recs(reg_): return [z for z in reg_["records"] if z["src_sha"] == reg_["results_sha256"]]


def first_dst(F):
    idt = json.loads(F["identity.json"]); z = fwd_recs(idt["overlap_exceptions"])[0]
    return z["dst_location"].split("#member-byte=")[0]


NC = []


def reg(mode, desc, predicted, fn): NC.append((mode, desc, predicted, fn))


def _mf(F, fn):
    m = json.loads(F["manifest.json"]); fn(m); F["manifest.json"] = dump(m)
    F["MANIFEST.sha256"] = "".join("%s  %s\n" % (sha(F[n]), n) for n in sorted(FILES)).encode()


def _pair(reg_, fn):
    """mutate forward record 0 and its inverse consistently."""
    z = fwd_recs(reg_)[0]; zi = [y for y in reg_["records"] if y == reverse(z)][0]
    fn(z); zi.clear(); zi.update(reverse(z))


def _app(F, name, s):
    F[name] = F[name] + s.encode(); resign(F)


# package pins
reg("manifest_tamper", "README.md changed without re-pinning", "manifest_and_pins:MANIFEST digest mismatch: README.md", lambda F: F.__setitem__("README.md", F["README.md"] + b"\nextra\n"))
reg("manifest_file_pin_tamper", "manifest.json files_sha256 of results.json zeroed, MANIFEST re-pinned", "manifest_and_pins:manifest files_sha256 mismatch: results.json",
    lambda F: _mf(F, lambda m: m["files_sha256"].__setitem__("results.json", "0" * 64)))
reg("split_member_tamper", "split-manifest member digest of identity.json zeroed, MANIFEST re-pinned", "manifest_and_pins:split manifest member digest mismatch: identity.json",
    lambda F: _mf(F, lambda m: [e for e in m["split_manifest"]["members"] if e["path"] == "identity.json"][0].__setitem__("sha256", "0" * 64)))
reg("split_member_dropped", "frozen summary dropped from the split-manifest members", "manifest_and_pins:split manifest member list", lambda F: _mf(F, lambda m: m["split_manifest"]["members"].pop()))
reg("control_names_altered", "one expected control name removed from the split manifest", "manifest_and_pins:split manifest control names", lambda F: _mf(F, lambda m: m["split_manifest"]["control_names"].pop()))
reg("base_tree_altered", "base tree digest changed in the split manifest", "manifest_and_pins:split manifest base commit/tree", lambda F: _mf(F, lambda m: m["split_manifest"].__setitem__("base_tree_sha256", "5" * 64)))
reg("adapter_altered", "schema adapter digest changed", "manifest_and_pins:split manifest adapter digest", lambda F: _mf(F, lambda m: m["split_manifest"].__setitem__("adapter_sha256", "6" * 64)))
reg("input_pin_altered", "D3687 producer results pin zeroed in manifest.json", "manifest_and_pins:input pins differ", lambda F: edit(F, "manifest.json", lambda m: m["inputs_sha256"].__setitem__("producer_results_block250_v3", "0" * 64)))
reg("bank_pin_altered", "Block 250 v3 master bank provenance pin changed", "manifest_and_pins:master bank provenance pin", lambda F: edit(F, "manifest.json", lambda m: m["inputs_sha256"].__setitem__("masters_S250_v3_hp", "1" * 64)))
reg("cert_pin_dropped", "C3-C4 certification pin removed", "manifest_and_pins:input pins differ", lambda F: edit(F, "manifest.json", lambda m: m["inputs_sha256"].pop("certification_c3_c4_neon")))
reg("content_pin_altered", "content pin of the C5 certification changed", "manifest_and_pins:input content pins differ", lambda F: edit(F, "manifest.json", lambda m: m["inputs_content_sha256"].__setitem__("certification_c5_astra", "2" * 64)))
reg("base_revision_altered", "manifest.json base revision changed", "manifest_and_pins:base revision differs", lambda F: edit(F, "manifest.json", lambda m: m.__setitem__("base_revision", "0" * 40)))
reg("record_digest_altered", "one producer record digest changed", "manifest_and_pins:producer record digests differ",
    lambda F: edit(F, "manifest.json", lambda m: m["producer_record_sha256"].__setitem__(sorted(m["producer_record_sha256"])[0], "3" * 64)))
reg("registry_pin_altered", "exception registry pin changed in manifest.json", "manifest_and_pins:exception registry pin", lambda F: edit(F, "manifest.json", lambda m: m.__setitem__("exception_registry_sha256", "4" * 64)))
# values
reg("value_tamper", "last digit of D1754 exp|mu=mt eps^0 Re changed, MANIFEST re-pinned, value digests not", "values_verbatim_digests:differs from the producer pin",
    lambda F: edit(F, "results.json", lambda r: gr(r, "D1754")["values"]["exp|mu=mt"]["0"].__setitem__("re", bump(gr(r, "D1754")["values"]["exp|mu=mt"]["0"]["re"]))))
reg("value_tamper_resigned", "last digit of D170 raw|mu2=1 eps^-1 Im changed, every package digest re-pinned", "values_verbatim_digests:differs from the producer pin",
    lambda F: edit(F, "results.json", lambda r: gr(r, "D170")["values"]["raw|mu2=1"]["-1"].__setitem__("im", bump(gr(r, "D170")["values"]["raw|mu2=1"]["-1"]["im"])), True))
reg("eps1_value_tamper", "last digit of D3687 eps^1 Re changed, digests re-pinned", "values_verbatim_digests:differs from the producer pin",
    lambda F: edit(F, "results.json", lambda r: gr(r, "D3687")["eps1_beyond_science_orders"]["exp|mu2=1"].__setitem__("re", bump(gr(r, "D3687")["eps1_beyond_science_orders"]["exp|mu2=1"]["re"])), True))
reg("vanishing_value_tamper", "D1861 eps^-6 abs raised to ten times its allowance, digests re-pinned", "zero_floor_and_poles:is not a numerical zero",
    lambda F: edit(F, "results.json", lambda r: (lambda v: v.__setitem__("abs", format(10 * Dm(v["u_abs"]), ".3e")))(gr(r, "D1861")["vanishing_orders_m8_to_m5"]["raw|mu=mt"]["-6"]), True))
reg("value_digest_dropped", "one graph value digest removed from manifest.json", "manifest_and_pins:graph value digests differ",
    lambda F: edit(F, "manifest.json", lambda m: m["graph_values_sha256"].pop(sorted(m["graph_values_sha256"])[0])))
reg("u_abs_below_35d", "printed u_abs of D170 raw|mu=mt eps^0 lowered below u_abs_35d", "uncertainty_consistency:printed u_abs below u_abs_35d",
    lambda F: edit(F, "results.json", lambda r: (lambda e: e.__setitem__("u_abs", format(Dm(e["u_abs_35d"]) * Dm("0.9"), ".2e")))(gr(r, "D170")["values"]["raw|mu=mt"]["0"]), True))
reg("u35_below_half_ulp", "u_abs_35d of D3687 exp|mu=mt eps^0 lowered below the half-ULP of the print", "uncertainty_consistency:half-ULP",
    lambda F: edit(F, "results.json", lambda r: (lambda e: e.__setitem__("u_abs_35d", "1." + "0" * 34 + "e-60"))(gr(r, "D3687")["values"]["exp|mu=mt"]["0"]), True))
reg("allowance_part_inflated", "one allowance part of D1861 inflated beyond u_abs_35d", "uncertainty_consistency:allowance parts inconsistent",
    lambda F: edit(F, "results.json", lambda r: gr(r, "D1861")["values"]["exp|mu=mt"]["0"]["parts"].__setitem__("route_AB", format(Dm(gr(r, "D1861")["values"]["exp|mu=mt"]["0"]["u_abs_35d"]) * 3, ".3e")), True))
reg("u_rel_altered", "u_rel of D309 raw|mu2=1 eps^-1 changed by 10%", "uncertainty_consistency:u_rel inconsistent",
    lambda F: edit(F, "results.json", lambda r: gr(r, "D309")["values"]["raw|mu2=1"]["-1"].__setitem__("u_rel", format(Dm(gr(r, "D309")["values"]["raw|mu2=1"]["-1"]["u_rel"]) * Dm("1.1"), ".3e")), True))
reg("u_rel_on_zero", "u_rel set on the numerical zero D1754 exp|mu=mt eps^-4", "uncertainty_consistency:u_rel on a zero",
    lambda F: edit(F, "results.json", lambda r: gr(r, "D1754")["values"]["exp|mu=mt"]["-4"].__setitem__("u_rel", "1.000e-3"), True))
reg("format_short", "D3687 eps^0 Re printed with 30 digits", "value_format:format",
    lambda F: edit(F, "results.json", lambda r: gr(r, "D3687")["values"]["exp|mu=mt"]["0"].__setitem__("re", format(Dm(gr(r, "D3687")["values"]["exp|mu=mt"]["0"]["re"]), ".29e")), True))
reg("parts_missing", "parts removed from one D1861 entry", "value_format:parts", lambda F: edit(F, "results.json", lambda r: gr(r, "D1861")["values"]["raw|mu=mt"]["-2"].__setitem__("parts", {}), True))
reg("zero_floor_breach", "the D170 eps^-3 numerical zero moved to twice its allowance", "zero_floor_and_poles:zero flag vs floor",
    lambda F: edit(F, "results.json", lambda r: (lambda e: e.__setitem__("re", format(2 * Dm(e["u_abs_35d"]), ".45e")))(gr(r, "D170")["values"]["exp|mu=mt"]["-3"]), True))
reg("zero_flag_flip", "numerical_zero flag cleared on D1754 raw|mu=mt eps^-4", "zero_floor_and_poles:zero flag vs floor",
    lambda F: edit(F, "results.json", lambda r: gr(r, "D1754")["values"]["raw|mu=mt"]["-4"].__setitem__("numerical_zero", False), True))
reg("zero_flag_set", "numerical_zero flag set on the nonzero D309 exp|mu=mt eps^0 entry", "zero_floor_and_poles:zero pattern differs",
    lambda F: edit(F, "results.json", lambda r: gr(r, "D309")["values"]["exp|mu=mt"]["0"].__setitem__("numerical_zero", True), True))
reg("eps_m5_breach", "D3687 eps^-5 abs set to three times its allowance", "zero_floor_and_poles:is not a numerical zero",
    lambda F: edit(F, "results.json", lambda r: (lambda v: v.__setitem__("abs", format(3 * Dm(v["u_abs"]), ".3e")))(gr(r, "D3687")["vanishing_orders_m8_to_m5"]["exp|mu=mt"]["-5"]), True))
reg("chart_transport_break", "D170 exp|mu2=1 eps^0 Im shifted by 50 u_abs, all digests re-pinned", "chart_transport:breaks the exact chart transport",
    lambda F: edit(F, "results.json", lambda r: shift(gr(r, "D170")["values"]["exp|mu2=1"]["0"], "im", 50), True))
reg("pole_transport_break", "D1861 raw|mu=mt eps^-1 Re shifted by 50 u_abs", "chart_transport:breaks the exact chart transport",
    lambda F: edit(F, "results.json", lambda r: shift(gr(r, "D1861")["values"]["raw|mu=mt"]["-1"], "re", 50), True))
reg("eps1_transport_break", "D3687 raw|mu2=1 eps^1 Re shifted by 50 u_abs", "chart_transport:breaks the exact chart transport",
    lambda F: edit(F, "results.json", lambda r: shift(gr(r, "D3687")["eps1_beyond_science_orders"]["raw|mu2=1"], "re", 50), True))
reg("science_order_missing", "eps^-4 removed from one chart of D1754", "schema:science orders", lambda F: edit(F, "results.json", lambda r: gr(r, "D1754")["values"]["raw|mu=mt"].pop("-4"), True))
reg("eps1_dropped", "D3687 supplementary eps^1 set to null", "schema:eps^1 supplementary block", lambda F: edit(F, "results.json", lambda r: gr(r, "D3687").__setitem__("eps1_beyond_science_orders", None), True))
reg("eps1_uncertified_added", "D309 given an eps^1 block (needs master order +4, outside the certified range)", "schema:outside its certified scope",
    lambda F: edit(F, "results.json", lambda r: gr(r, "D309").__setitem__("eps1_beyond_science_orders", copy.deepcopy(gr(r, "D3687")["eps1_beyond_science_orders"])), True))
reg("chart_renamed", "D1754 chart exp|mu2=1 renamed to a producer-internal style", "schema:values chart names",
    lambda F: edit(F, "results.json", lambda r: gr(r, "D1754")["values"].__setitem__("exp|mu=1", gr(r, "D1754")["values"].pop("exp|mu2=1")), True))
reg("certified_orders_widened", "D309 certified graph orders widened to eps^+1", "schema:certified graph orders", lambda F: edit(F, "results.json", lambda r: gr(r, "D309").__setitem__("certified_graph_orders", [-4, 1])))
reg("mt_altered", "results.json m_t_GeV_exact changed", "constants:m_t", lambda F: edit(F, "results.json", lambda r: r.__setitem__("m_t_GeV_exact", "1733/10")))
reg("conventions_altered", "exp|mu2=1 chart convention changed", "constants:chart conventions", lambda F: edit(F, "results.json", lambda r: r["conventions"].__setitem__("exp|mu2=1", "S e^{L eps}")))
# identity and counts
reg("missing_graph", "last graph removed", "identity_and_counts:graph list differs", lambda F: edit(F, "results.json", lambda r: r["graphs"].pop(), True))
reg("duplicate_graph", "last graph replaced by a copy of the first", "identity_and_counts:keys not 5 unique", lambda F: edit(F, "results.json", lambda r: r["graphs"].__setitem__(-1, copy.deepcopy(r["graphs"][0])), True))
reg("cell_swap", "D170 relabelled as gg", "identity_and_counts:keys differ from pinned keys", lambda F: edit(F, "results.json", lambda r: gr(r, "D170")["key"].__setitem__("cell", "gg-two_loop_born-0"), True))
reg("stable_id_altered", "D1861 stable id changed", "identity_and_counts:keys differ from pinned keys", lambda F: edit(F, "results.json", lambda r: gr(r, "D1861")["key"].__setitem__("stable_id", "0" * 32), True))
reg("top_mask_altered", "D309 top mask changed to 219", "identity_and_counts:top_mask of D309", lambda F: edit(F, "results.json", lambda r: gr(r, "D309").__setitem__("top_mask", 219)))
reg("lines_altered", "D170 given 6 lines", "identity_and_counts:lines of D170", lambda F: edit(F, "results.json", lambda r: gr(r, "D170").__setitem__("lines", 6)))
reg("identity_lines_altered", "D1861 top given 7 lines in identity.json", "identity_and_counts:identity topology of D1861",
    lambda F: edit(F, "identity.json", lambda r: [g for g in r["graphs"] if g["display_name"] == "D1861"][0].__setitem__("lines", 7)))
reg("master_block_altered", "D3687 master block relabelled as the uncertified v2 bank", "identity_and_counts:master_block of D3687",
    lambda F: edit(F, "results.json", lambda r: gr(r, "D3687").__setitem__("master_block", gr(r, "D3687")["master_block"].replace("v3", "v2"))))
reg("colour_support_altered", "D170 colour support relabelled as an isolated leading coefficient", "identity_and_counts:colour_support of D170",
    lambda F: edit(F, "results.json", lambda r: gr(r, "D170").__setitem__("colour_support", "isolated leading N_c^2 coefficient")))
reg("isolated_coefficient_released", "D309 isolated leading-colour coefficient marked released", "identity_and_counts:isolated_leading_coefficient of D309",
    lambda F: edit(F, "results.json", lambda r: gr(r, "D309").__setitem__("isolated_leading_coefficient", "released")))
reg("certification_swapped", "D1861 attributed to the Block 250 certification", "identity_and_counts:certification of D1861",
    lambda F: edit(F, "results.json", lambda r: gr(r, "D1861").__setitem__("certification", gr(r, "D3687")["certification"])))
reg("eps1_status_altered", "D170 eps^1 status claims certification", "identity_and_counts:eps1_status of D170", lambda F: edit(F, "results.json", lambda r: gr(r, "D170").__setitem__("eps1_status", "certified")))
reg("disposition_withhold", "D1754 disposition changed to withhold", "identity_and_counts:disposition of D1754", lambda F: edit(F, "results.json", lambda r: gr(r, "D1754").__setitem__("disposition", "withhold")))
reg("bank_shipped", "a master bank marked shipped", "identity_and_counts:master bank dispositions", lambda F: edit(F, "results.json", lambda r: r["master_banks"]["masters_S250_v3_hp"].__setitem__("shipped", True)))
reg("bank_range_widened", "Block 250 v3 bank range widened to eps^+8", "identity_and_counts:master bank dispositions", lambda F: edit(F, "results.json", lambda r: r["master_banks"]["masters_S250_v3_hp"].__setitem__("certified_orders", [-4, 8])))
reg("withheld_bank_released", "the withheld C4 bank disposition changed to released", "identity_and_counts:dispositions",
    lambda F: edit(F, "results.json", lambda r: r["dispositions"].__setitem__("masters_batchC4_hp", "released")))
reg("recount_altered", "identity.json post-release total changed to 2,525", "identity_and_counts:dashboard counts differ", lambda F: edit(F, "identity.json", lambda r: r["dashboard_counts"]["after"].__setitem__("total_complete", 2525)))
reg("qqbar_count_altered", "identity.json qqbar after-count changed to 389", "identity_and_counts:dashboard counts differ", lambda F: edit(F, "identity.json", lambda r: r["dashboard_counts"]["after"].__setitem__("qqbar-two_loop_born-0", [389, 639])))
reg("pending_dropped", "pending moves of the preceding package dropped from identity.json", "identity_and_counts:pending moves of previous packages",
    lambda F: edit(F, "identity.json", lambda r: r.__setitem__("pending_moves_of_previous_packages", [])))
reg("family_census_altered", "identity.json family open count changed to 41", "identity_and_counts:family census", lambda F: edit(F, "identity.json", lambda r: r["family_census"].__setitem__("open_after", 41)))
reg("leading_census_altered", "q qbar leading N_c^2 public count changed to 189", "identity_and_counts:q qbar leading N_c^2 census",
    lambda F: edit(F, "identity.json", lambda r: r["qqbar_leading_colour_census"].__setitem__("public_after", 189)))
reg("status_not_open", "identity.json lists D1861 as complete at the base revision", "identity_and_counts:status of D1861", lambda F: edit(F, "identity.json", lambda r: r["graphs"][-1].__setitem__("status_at_base_revision", "complete")))
reg("catalogue_move_missing", "one catalogue dashboard move removed", "identity_and_counts:catalogue moves differ", lambda F: edit(F, "catalogue_entries.json", lambda r: r["dashboard_moves"]["graphs"].pop()))
reg("catalogue_move_target", "catalogue move of D1754 targets partial", "identity_and_counts:catalogue move target", lambda F: edit(F, "catalogue_entries.json", lambda r: r["dashboard_moves"]["graphs"][3].__setitem__("to", "partial")))
reg("catalogue_count_altered", "catalogue public count claims 2,527", "identity_and_counts:catalogue public count", lambda F: edit(F, "catalogue_entries.json", lambda r: r["dashboard_moves"]["public_two_loop"].__setitem__("complete_after", 2527)))
reg("catalogue_applies_after_dropped", "catalogue no longer applies after the pending package", "identity_and_counts:catalogue applies_after",
    lambda F: edit(F, "catalogue_entries.json", lambda r: r["dashboard_moves"].__setitem__("applies_after", [])))
# labels, credits, disclosures
reg("standing_label_dropped", "last standing label removed from results.json", "labels_credits_disclosures:standing labels differ", lambda F: edit(F, "results.json", lambda r: r["standing_labels"].pop()))
reg("su3_label_weakened", "isolated-coefficient withholding removed from the SU(3) label", "labels_credits_disclosures:standing labels differ",
    lambda F: edit(F, "results.json", lambda r: r["standing_labels"].__setitem__(1, r["standing_labels"][1].replace("isolated leading-colour coefficients withheld", "usable"))))
reg("provenance_claim_upgraded", "producer provenance rewritten as a HEPKit computation", "labels_credits_disclosures:producer provenance statement",
    lambda F: edit(F, "results.json", lambda r: r.__setitem__("producer_provenance", "Computed end to end with HEPKit.")))
reg("graph_label_dropped", "D3687 drops its first standing label", "labels_credits_disclosures:standing labels of D3687", lambda F: edit(F, "results.json", lambda r: gr(r, "D3687")["labels"].pop(0)))
reg("pole_label_dropped", "D309 drops its shared-leading-pole label", "labels_credits_disclosures:additional labels of D309",
    lambda F: edit(F, "results.json", lambda r: gr(r, "D309")["additional_labels"].__setitem__(slice(None), [s for s in gr(r, "D309")["additional_labels"] if "7/24" not in s])))
reg("withheld_bank_label_dropped", "D170 drops its withheld-bank label", "labels_credits_disclosures:additional labels of D170",
    lambda F: edit(F, "results.json", lambda r: gr(r, "D170")["additional_labels"].__setitem__(slice(None), [s for s in gr(r, "D170")["additional_labels"] if "masters_batchC4_hp.json" not in s])))
reg("numerator_status_upgraded", "D1861 corrected numerator pass relabelled as a first-shot agreement", "labels_credits_disclosures:clean-room numerator record of D1861",
    lambda F: edit(F, "results.json", lambda r: gr(r, "D1861")["clean_room_numerator"].__setitem__("status", "first-shot agreement")))
reg("readme_label_missing", "a standing label removed from README.md", "labels_credits_disclosures:README lacks", lambda F: edit_text(F, STANDING[3], "label removed"))
reg("readme_failed_section_moved", "failed_or_unmet_first section moved after the credits section", "labels_credits_disclosures:failed_or_unmet_first is not the first section",
    lambda F: (F.__setitem__("README.md", F["README.md"].decode().replace("## failed_or_unmet_first", "## failed_section", 1).replace("## Credits and authorization", "## Credits and authorization\n\n## failed_or_unmet_first", 1).encode()), resign(F)))
reg("readme_unmet_missing", "the release steward's first caveat removed from README.md", "labels_credits_disclosures:README lacks", lambda F: edit_text(F, UNMET[0], "none"))
reg("readme_cert_failed_missing", "first item of the C5 certification failed_or_unmet_first removed from README.md", "labels_credits_disclosures:README lacks",
    lambda F: edit_text(F, CERT_FAILED["certification_c5_astra"][0], "-"))
reg("readme_credit_missing", "Gemini 4 Neon credit removed from README.md", "labels_credits_disclosures:README credit Gemini 4 Neon",
    lambda F: (F.__setitem__("README.md", F["README.md"].replace(b"Gemini 4 Neon", b"a reviewer")), resign(F)))
reg("reviewer_credit_changed", "reviewer models changed in results.json", "labels_credits_disclosures:model credits", lambda F: edit(F, "results.json", lambda r: r.__setitem__("reviewer_models", ["GPT 6.3 Astra"])))
reg("producer_credit_changed", "producer credit changed in results.json", "labels_credits_disclosures:credits", lambda F: edit(F, "results.json", lambda r: r["credits"].__setitem__("producer", "GPT 6.3 Astra")))
reg("verdict_changed", "verdict changed to plain release", "labels_credits_disclosures:verdict/authorization", lambda F: edit(F, "results.json", lambda r: r.__setitem__("verdict", "5/5 release")))
reg("authorization_altered", "release authorization drops the graph-only clause", "labels_credits_disclosures:verdict/authorization",
    lambda F: edit(F, "results.json", lambda r: r.__setitem__("release_authorization", r["release_authorization"].split(" Graph-only")[0])))
reg("top_failed_reordered", "top-level failed_or_unmet_first reversed", "labels_credits_disclosures:results failed_or_unmet_first", lambda F: edit(F, "results.json", lambda r: r["failed_or_unmet_first"].reverse()))
reg("failed_not_first", "results.json failed_or_unmet_first moved to the end", "labels_credits_disclosures:not first", lambda F: edit(F, "results.json", lambda r: r.__setitem__("failed_or_unmet_first", r.pop("failed_or_unmet_first"))))
reg("catalogue_failed_altered", "catalogue failed_or_unmet_first truncated", "labels_credits_disclosures:identity/catalogue failed_or_unmet_first", lambda F: edit(F, "catalogue_entries.json", lambda r: r["failed_or_unmet_first"].pop()))
reg("cert_failed_dropped", "C3-C4 certification failed_or_unmet_first item removed", "labels_credits_disclosures:certification failed_or_unmet_first lists",
    lambda F: edit(F, "results.json", lambda r: r["certification_failed_or_unmet_first"]["certification_c3_c4_neon"].pop()))
reg("numerator_failed_dropped", "Wave 3 numerator-check failed_or_unmet_first item removed", "labels_credits_disclosures:numerator-check failed_or_unmet_first",
    lambda F: edit(F, "results.json", lambda r: r["numerator_check_failed_or_unmet_first"]["numerator_wave3_astra"].pop(0)))
reg("producer_disclosure_dropped", "a producer disclosure removed", "labels_credits_disclosures:producer disclosures", lambda F: edit(F, "results.json", lambda r: r["producer_disclosures"]["producer_run_record_c4"].pop()))
reg("bad_schema", "results.json schema version changed", "schema:schema results.json", lambda F: edit(F, "results.json", lambda r: r.__setitem__("schema", NAME + "/results/v2")))
# findings
reg("finding_dropped", "finding (e) removed", "findings_content:findings keys", lambda F: edit(F, "results.json", lambda r: r["findings"].pop("e_shared_leading_pole")))
reg("finding_cert_altered", "finding (b) upgrades the C3-C4 verdict", "findings_content:finding (b)", lambda F: edit(F, "results.json", lambda r: r["findings"]["b_certifications"]["certification_c3_c4_neon"].__setitem__("verdict", "PASS")))
reg("finding_bank_altered", "finding (c) widens the Block 219 v2 bank range", "findings_content:finding (c)", lambda F: edit(F, "results.json", lambda r: r["findings"]["c_master_banks"]["masters_S219_v2_basis155_hp"].__setitem__("certified_orders", [-4, 5])))
reg("finding_numerator_altered", "finding (d) D170 numerator status upgraded", "findings_content:finding (d)", lambda F: edit(F, "results.json", lambda r: r["findings"]["d_clean_room_numerators"]["D170"].__setitem__("status", "first-shot agreement")))
reg("finding_pole_ratio_altered", "finding (e) ratio changed", "findings_content:finding (e)", lambda F: edit(F, "results.json", lambda r: r["findings"]["e_shared_leading_pole"].__setitem__("ratio", "7/23")))
reg("overlap_census_altered", "recorded overlap census claims one unsigned match", "repository_guard:recorded overlap census", lambda F: edit(F, "results.json", lambda r: r["zero_overlap"].__setitem__("unsigned_matches_above_16_digits", 1)))
reg("overlap_files_altered", "recorded overlap census file count changed", "repository_guard:recorded overlap census files_scanned", lambda F: edit(F, "results.json", lambda r: r["zero_overlap"].__setitem__("files_scanned", 6000)))
reg("identity_overlap_altered", "identity overlap record claims a duplicate key", "repository_guard:identity overlap record", lambda F: edit(F, "identity.json", lambda r: r["zero_overlap"].__setitem__("value_bearing_duplicate_keys", 1)))
# overlap-exception registry (re-pinned as an incidental digest; only the semantic check may object)
reg("exc_forward_dropped", "one forward exception record removed", "overlap_exception_registry:forward record missing",
    lambda F: edit_registry(F, lambda R: R["records"].remove(fwd_recs(R)[0])))
reg("exc_inverse_dropped", "one inverse exception record removed", "overlap_exception_registry:inverse record missing",
    lambda F: edit_registry(F, lambda R: R["records"].remove(reverse(fwd_recs(R)[0]))))
reg("exc_sign_flipped", "a forward record and its inverse claim an opposite-sign relation", "overlap_exception_registry:outside the proved real leading pole",
    lambda F: edit_registry(F, lambda R: _pair(R, lambda z: z.__setitem__("sign", "-"))))
reg("exc_finite_order", "a forward record and its inverse moved to the finite order", "overlap_exception_registry:outside the proved real leading pole",
    lambda F: edit_registry(F, lambda R: _pair(R, lambda z: (z.__setitem__("order", 0), z.__setitem__("src_location", z["src_location"].replace("/-4/", "/0/"))))))
reg("exc_chart_changed", "a forward record and its inverse name a different chart", "overlap_exception_registry:source pointer/chart mismatch",
    lambda F: edit_registry(F, lambda R: _pair(R, lambda z: z.__setitem__("chart", "exp|mu=1" if z["chart"] != "exp|mu=1" else "raw|mu=1"))))
reg("exc_src_literal_changed", "source literal digest changed in a forward record and its inverse", "overlap_exception_registry:source literal digest mismatch",
    lambda F: edit_registry(F, lambda R: _pair(R, lambda z: z.__setitem__("src_literal_sha", "7" * 64))))
reg("exc_dst_sha_changed", "destination file digest changed in a forward record and its inverse", "overlap_exception_registry:destination file digest changed",
    lambda F: edit_registry(F, lambda R: _pair(R, lambda z: z.__setitem__("dst_sha", "8" * 64))))
reg("exc_dst_key_changed", "destination key moved to a graph of this package", "overlap_exception_registry:destination key outside",
    lambda F: edit_registry(F, lambda R: _pair(R, lambda z: z.__setitem__("dst_key", dict(z["src_key"], stable_id="7fa4f5f2b2f7ba439782fe0bf7b8fd0a")))))
reg("exc_field_changed", "relation field renamed in a forward record and its inverse", "overlap_exception_registry:field/reason/proof digest changed",
    lambda F: edit_registry(F, lambda R: _pair(R, lambda z: z.__setitem__("field", "re to finite part"))))
reg("exc_duplicate_record", "a forward exception record duplicated (extra occurrence)", "overlap_exception_registry:duplicate exception record",
    lambda F: edit_registry(F, lambda R: R["records"].append(copy.deepcopy(fwd_recs(R)[0]))))
reg("exc_stale_record", "a record bound to neither side of this results.json", "overlap_exception_registry:stale exception records",
    lambda F: edit_registry(F, lambda R: R["records"].append(dict(copy.deepcopy(fwd_recs(R)[0]), src_sha="9" * 64))))
reg("exc_proof_ratio_altered", "proof ratio changed to 7/23", "overlap_exception_registry:does not reproduce",
    lambda F: (lambda idt: (idt["overlap_exceptions"]["proof"].__setitem__("ratio", "7/23"), F.__setitem__("identity.json", dump(idt)), resign(F)))(json.loads(F["identity.json"])))
reg("exc_proof_born_altered", "normalized Born of the proof doubled", "overlap_exception_registry:does not reproduce",
    lambda F: (lambda idt: (idt["overlap_exceptions"]["proof"].__setitem__("born", str(2 * fractions.Fraction(idt["overlap_exceptions"]["proof"]["born"]))), F.__setitem__("identity.json", dump(idt)), resign(F)))(json.loads(F["identity.json"])))
reg("exc_value_moved", "D309 raw|mu=mt Re eps^-4 shifted by 50 u_abs, every digest re-pinned", "overlap_exception_registry:source literal digest mismatch",
    lambda F: edit(F, "results.json", lambda r: shift(gr(r, "D309")["values"]["raw|mu=mt"]["-4"], "re", 50), True))
reg("exc_dst_file_changed", "an exception file presented with changed bytes (stale record)", "overlap_exception_registry:exception file changed",
    lambda F: vrun(first_dst(F), gzip.compress(b"[]")))
reg("exc_uncited_pole_copy", "uncited signed copy of the D309 leading pole in a later results.json", "repository_guard:signed copy of D309",
    lambda F: vrun("benchmarks/zz-virtual/results.json", ('{"v": "%s"}' % comp_value(F, "D309", "exp|mu=mt", "-4")).encode()))
reg("exc_unsigned_pole_copy", "uncited opposite-sign copy of the D309 leading pole in a gzip release table", "repository_guard:unsigned copy of D309",
    lambda F: vrun("benchmarks/zz-virtual/release-table.json.gz", gzip.compress(('[%s]' % neg(comp_value(F, "D309", "raw|mu2=1", "-4"))).encode())))
# repository guard
reg("dup_key_results", "a later results.json carries a valued graph record under the D1754 key", "repository_guard:value-bearing duplicate",
    lambda F: vrun("benchmarks/zz-virtual/results.json", dump({"graphs": [{"key": gkey(F, "D1754"), "values": {"exp|mu=mt": {"0": {"re": "1.234567890123456789e-6"}}}}]})))
reg("dup_key_release_table_gzip", "a later gzip release-table.json carries a valued flat record under the D170 key", "repository_guard:value-bearing duplicate",
    lambda F: vrun("benchmarks/zz-virtual/release-table.json.gz", gzip.compress(dump([dict(gkey(F, "D170"), re="2.718281828459045235360287e-6")]))))
reg("uncited_signed_copy", "uncited signed copy of a D3687 value in a later results.json", "repository_guard:signed copy of D3687",
    lambda F: vrun("benchmarks/zz-virtual/results.json", ('{"v": "%s"}' % comp_value(F, "D3687")).encode()))
reg("uncited_unsigned_copy", "uncited opposite-sign copy of a D1861 value", "repository_guard:unsigned copy of D1861",
    lambda F: vrun("benchmarks/zz-virtual/results.json", ('{"v": "%s"}' % neg(comp_value(F, "D1861", "raw|mu=mt", "-1", "im"))).encode()))
reg("uncited_copy_gzip", "uncited copy of a D170 value in a gzip release table", "repository_guard:copy of D170",
    lambda F: vrun("benchmarks/zz-virtual/release-table.json.gz", gzip.compress(('[%s]' % comp_value(F, "D170", "exp|mu2=1", "0", "im")).encode())))
reg("uncited_17_digit_print", "17-significant-digit truncated print of a D1754 component in a later results.json", "repository_guard:copy of D1754",
    lambda F: vrun("benchmarks/zz-virtual/results.json", ('{"v": %s}' % trunc17(comp_value(F, "D1754", "raw|mu=mt", "0"))).encode()))
reg("uncited_eps1_copy", "uncited copy of a D3687 eps^1 value", "repository_guard:copy of D3687 raw|mu=mt eps^1",
    lambda F: vrun("benchmarks/zz-virtual/results.json", ('{"v": "%s"}' % comp_value(F, "D3687", "raw|mu=mt", "1")).encode()))
reg("value_table_gzip_unreadable", "an unreadable gzip value table in the tree", "repository_guard:unreadable value-table gzip", lambda F: vrun("benchmarks/zz-virtual/results.json.gz", b"not gzip"))
# public-text hygiene
reg("coauthor_trailer_leak", "co-author trailer inserted into README.md", "public_text_hygiene:README.md: forbidden text", lambda F: _app(F, "README.md", _p("\nCo-", "Authored-By: x\n")))
reg("at_sign_leak", "an at sign inserted into README.md", "public_text_hygiene:README.md: at sign", lambda F: _app(F, "README.md", "\ncontact a" "\x40" "b\n"))
reg("local_path_leak", "local filesystem path inserted into results.json", "public_text_hygiene:results.json: forbidden text", lambda F: edit(F, "results.json", lambda r: r.__setitem__("note", _p("/", "home/", "x/y"))))
reg("internal_alias_leak", "internal run alias inserted into results.json", "public_text_hygiene:results.json: forbidden text", lambda F: edit(F, "results.json", lambda r: r.__setitem__("note", _p("P2", "_V1 census"))))
reg("workspace_path_leak", "workspace-relative path inserted into identity.json", "public_text_hygiene:identity.json: forbidden text", lambda F: edit(F, "identity.json", lambda r: r.__setitem__("note", _p("C", "4/out/red/D170.json"))))
reg("scheme_abbreviation_leak", "bare upper-case scheme abbreviation inserted into identity.json", "public_text_hygiene:identity.json: forbidden text", lambda F: edit(F, "identity.json", lambda r: r.__setitem__("note", _p("H", "V external states"))))
reg("tool_version_leak", "reviewer tool version tag inserted into catalogue_entries.json", "public_text_hygiene:catalogue_entries.json: forbidden text", lambda F: edit(F, "catalogue_entries.json", lambda r: r.__setitem__("note", _p("ne", "on-v45 contraction"))))
reg("url_leak", "URL inserted into catalogue_entries.json", "public_text_hygiene:catalogue_entries.json: forbidden text", lambda F: edit(F, "catalogue_entries.json", lambda r: r.__setitem__("note", _p("ht", "tps://example.org"))))
reg("forbidden_word_leak", "forbidden internal word inserted into README.md", "public_text_hygiene:README.md: forbidden text", lambda F: _app(F, "README.md", _p("\nnat", "ive run\n")))
reg("parent_word_leak", "forbidden internal word inserted into results.json", "public_text_hygiene:results.json: forbidden text", lambda F: edit(F, "results.json", lambda r: r.__setitem__("note", _p("par", "ent slot"))))
reg("live_tag_leak", "internal live tag inserted into README.md", "public_text_hygiene:README.md: forbidden text", lambda F: _app(F, "README.md", _p("\nlive", "Red\n")))
reg("two_letter_tag_leak", "two-letter process tag inserted into README.md", "public_text_hygiene:README.md: forbidden text", lambda F: _app(F, "README.md", _p("\nkk-", "wor", "ker\n")))
reg("affinity_leak", "process affinity detail inserted into README.md", "public_text_hygiene:README.md: forbidden text", lambda F: _app(F, "README.md", _p("\ncores ", "344-351\n")))
reg("verifier_at_sign", "an at sign inserted into verify.py", "public_text_hygiene:verify.py", lambda F: _app(F, "verify.py", "\n# " "\x40" "x\n"))
reg("uncredited_model_leak", "an uncredited model name inserted into README.md", "public_text_hygiene:uncredited model name", lambda F: _app(F, "README.md", _p("\nalso checked by GPT ", "5 Turbo\n")))
# frozen summary
reg("summary_altered", "verification summary drops one negative control", "summary_consistency:summary negative controls",
    lambda F: (lambda s: (s["negative_controls"].pop(), F.__setitem__("verification_summary.json", dump(s)), resign(F)))(json.loads(F["verification_summary.json"])))
reg("summary_manifest_selfref", "verification summary given a manifest digest (self-reference)", "summary_consistency:self-reference",
    lambda F: (lambda s: (s["files_sha256"].__setitem__("manifest.json", sha(F["manifest.json"])), F.__setitem__("verification_summary.json", dump(s)), resign(F)))(json.loads(F["verification_summary.json"])))



def run_control(base, mode, desc, predicted, fn):
    F = dict(base)
    globals()["_EXC_OVERRIDE"] = None
    try:
        extra = fn(F)
    except Exception as ex:
        globals()["_EXC_OVERRIDE"] = None
        return False, ["control setup failed %r" % ex], False
    extra = extra if isinstance(extra, dict) else {}
    saved = globals()["EXC_SHA"]
    if globals().get("_EXC_OVERRIDE"):
        globals()["EXC_SHA"] = globals()["_EXC_OVERRIDE"]
    try:
        res = run_checks(F, extra, control=True)
    finally:
        globals()["EXC_SHA"] = saved; globals()["_EXC_OVERRIDE"] = None
    caught = [n for n, fl in res if fl]
    chk, _, sub = predicted.partition(":")
    hit = any(n == chk and any(sub.strip() in s for s in fl) for n, fl in res)
    return bool(caught) and hit, caught, hit


def prebuild(base):
    """read the checkout once, with the unmutated package values, before any control runs."""
    if ROOT is not None:
        try:
            overlap_scan(json.loads(base["results.json"]), {})
        except Exception:
            pass


def summary(base, ncs):
    return {"schema": NAME + "/verification-summary/v1", "package": "benchmarks/" + NAME, "failed_or_unmet_first": UNMET,
            "verifier": "verify.py (Python 3 standard library only, offline, writes nothing unless --write-summary; optional mpmath cross-check)",
            "producer_model": "Claude Opus 5.5", "reviewer_models": ["Gemini 4 Neon", "GPT 6.3 Astra"], "verdict": VERDICT,
            "repository_guard": "value-bearing benchmark result tables only (results.json, release-table.json, gzip forms) plus the immutable bytes of the files named by the pinned overlap-exception registry; metadata citations informational",
            "checks": [{"name": n, "result": "pass"} for n, _ in CHECKS], "negative_controls_detected": [sum(1 for n in ncs if n["detected"]), len(ncs)], "negative_controls": ncs,
            "files_sha256": {n: sha(base[n]) for n in PINNED5}}


_EXC_OVERRIDE = None


def main(argv):
    base = load_files()
    if "--list" in argv:
        for m, d, p, _ in NC: print(m, "-", d, "| predicted:", p)
        return 0
    if "--inject" in argv:
        i = argv.index("--inject"); mode = argv[i + 1] if i + 1 < len(argv) else ""
        modes = [c for c in NC if mode == "all" or c[0] == mode]
        if not modes:
            print("unknown negative-control mode: %r" % mode); return 2
        prebuild(base)
        det = 0
        for m, d, p, fn in modes:
            ok, caught, hit = run_control(base, m, d, p, fn)
            det += ok
            print("INJECT %-36s %s  predicted=%s  caught_by=%s  (%s)" % (m, "DETECTED (FAIL as required)" if ok else "NOT DETECTED", p, ",".join(caught), d))
        print("negative controls detected: %d / %d" % (det, len(modes)))
        if mode == "all":
            return 0 if det == len(modes) else 1
        return 1 if det == len(modes) else 0
    write = "--write-summary" in argv
    prebuild(base)
    if write:
        base["verification_summary.json"] = dump(summary(base, [{"mode": m, "mutation": d, "predicted": p, "detected": True, "caught_by": []} for m, d, p, _ in NC]))
        mf = json.loads(base["manifest.json"])
        for e in mf["split_manifest"]["members"]:
            e["sha256"] = sha(base[e["path"]])
        base["manifest.json"] = dump(mf)
        base["MANIFEST.sha256"] = "".join("%s  %s\n" % (sha(base[n]), n) for n in sorted(FILES)).encode()
    res = run_checks(base, verbose=True)
    failed = [n for n, fl in res if fl]
    print("checks passed: %d / %d" % (len(res) - len(failed), len(res)))
    if write:
        if failed:
            print("not writing: checks failed"); return 1
        for rnd in range(3):
            ncs = []
            for m, d, p, fn in NC:
                ok, caught, hit = run_control(base, m, d, p, fn)
                ncs.append({"mode": m, "mutation": d, "predicted": p, "detected": ok, "caught_by": caught})
            if not all(n["detected"] for n in ncs):
                print("not writing: undetected controls", [n["mode"] for n in ncs if not n["detected"]]); return 1
            s = dump(summary(base, ncs))
            if s == base["verification_summary.json"]:
                break
            base["verification_summary.json"] = s
            mf = json.loads(base["manifest.json"])
            for e in mf["split_manifest"]["members"]:
                e["sha256"] = sha(base[e["path"]])
            base["manifest.json"] = dump(mf)
            base["MANIFEST.sha256"] = "".join("%s  %s\n" % (sha(base[n]), n) for n in sorted(FILES)).encode()
            res = run_checks(base)
            if any(fl for _, fl in res):
                print("not writing: checks failed after summary refresh", [n for n, fl in res if fl]); return 1
        else:
            print("not writing: summary did not converge"); return 1
        open(os.path.join(HERE, "verification_summary.json"), "wb").write(base["verification_summary.json"])
        open(os.path.join(HERE, "manifest.json"), "wb").write(base["manifest.json"])
        print("wrote verification_summary.json and manifest.json (%d checks, %d / %d controls detected with predicted diagnostics)" % (len(res), len(ncs), len(ncs)))
        return 0
    return 0 if not failed else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
