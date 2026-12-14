#!/usr/bin/env python3
"""Offline verifier of benchmarks/m0d83a1568c-famid-le6-close-d1479-d0811 (Python 3 standard library only; writes nothing unless --write-summary).

usage:
  python3 verify.py                  package checks (and, inside a repository checkout, the repository guard); exit 0 if all pass
  python3 verify.py --inject all     run every registered negative control; exit 0 only if each one is detected with its predicted diagnostic
  python3 verify.py --inject MODE    run one negative control; exit 1 when it is detected with its predicted diagnostic
  python3 verify.py --list           list the negative-control modes and their predicted diagnostics
  python3 verify.py --write-summary  run checks and controls, then write verification_summary.json and MANIFEST.sha256 (release steward)
An unknown mode exits 2.

The package checks validate the pinned files, schema, identity and counts, labels and disclosures, findings, the verbatim value
digests, the value format, the uncertainty flags, the zero floors and high poles, the constants, the exact chart transport
(gamma_E by Brent-McMillan and ln(1/m_t^2) in decimal arithmetic), the published u_abs rounding rule, the pinned overlap
registry, public-text hygiene and the summary, with no repository access. Inside a repository checkout (benchmarks/<package>
next to dashboard/) the repository guard additionally reads the value-bearing benchmark result tables (results.json and
release-table.json under benchmarks/, gzip members decompressed) and fails on a graph record carrying values under a
(stable_id, cell) key of this package, or on a value of this package printed to more than 16 significant digits in a table
that cites neither this package nor the graph's stable id. A built-in self-test confirms that later citations of this package
keep the guard green.
"""
import copy, gzip, hashlib, json, os, re, sys
from decimal import Decimal as Dm, getcontext, localcontext, ROUND_CEILING, ROUND_HALF_EVEN
from fractions import Fraction

SPEC = json.loads('{"name": "m0d83a1568c-famid-le6-close-d1479-d0811", "base": "059a3f16c35d8896c07b3dfd4afaaa7195a6cde8", "order": ["D1479", "D0811"], "keys": ["bd7e30ac1189d68b4cf28fb9b058617c|gg-two_loop_born-0", "9901889ae7603fa653c8ad4a821150b3|gg-two_loop_born-0"], "targets": {"D1479": {"channel": "gg", "integral_family": "M0d83a1568c", "integral_chart": "FamId", "lines": 7, "top_mask": 254, "master_block": "Block 250 v3 (38 masters, 6 lines) plus 9 Batch C1 subsector masters (<= 5 lines); 47 nonzero master coefficients, all in the certified banks", "colour_support": "gg support full, gauge, gauge_N1, gauge_N3; full SU(3) graph value", "colour_inventory": {"support": ["full", "gauge", "gauge_N1", "gauge_N3"]}, "inventory_family": "planar-two-loop-boxes", "census_group": "G3:250", "certification": "certification_fast_neon", "isolated_leading_coefficient": "not applicable (no leading-colour claim)"}, "D0811": {"channel": "gg", "integral_family": "M0d83a1568c", "integral_chart": "FamId", "lines": 7, "top_mask": 223, "master_block": "Block 219 v2 (Batch C5 bank); 32 nonzero master coefficients, 32 / 32 in the certified bank", "colour_support": "gg support full, gauge, gauge_N3; full SU(3) graph value", "colour_inventory": {"support": ["full", "gauge", "gauge_N3"]}, "inventory_family": "planar-two-loop-boxes", "census_group": "G3:219", "certification": "certification_fast_neon", "isolated_leading_coefficient": "not applicable (no leading-colour claim)"}}, "cert_orders": {"D1479": [-4, 1], "D0811": [-4, 0]}, "eps1": ["D1479"], "eps1_status": {"D1479": "released (supplementary): minimal R_r(eps) valuation -2, so eps^+1 needs master orders only through eps^+3 (certified)", "D0811": "omitted: R_r(eps) valuation -3 on [1,0,0,1,1,0,0,0,0,0,0], so eps^+1 needs master order +4, beyond the certified master range eps^-4..eps^+3 (verified genuine by the certification)"}, "standing": ["archived500 only: a single archived 500 GeV event (m_t = binary64(173.3) GeV); no other phase-space point. Uncertainties are empirical allowances that exclude upstream binary64 kinematic rounding.", "Full SU(3) bare unaveraged signed doubled Born interference 2 sum_{spins,colours} B^* M_G of each individual graph, in GeV^-2, with unit couplings (g_s = y_t = 1), four-dimensional external states in the \'t Hooft-Veltman scheme (D_s = D = 4 - 2 eps) and Feynman gauge; gauge dependent; no cell or amplitude completion; no leading-colour claim.", "single numerator exporter (no independent clean-room numerator check): D1479 and D0811 are not covered by the clean-room numerator Waves 1-3; their numerators come from one exporter only.", "Graph orders: D1479 eps^-4..eps^0 (primary science) plus supplementary eps^+1 (minimal R_r(eps) valuation -2); D0811 eps^-4..eps^0 only, eps^+1 genuinely omitted (R_r(eps) valuation -3 on [1,0,0,1,1,0,0,0,0,0,0] requires master order +4 > +3); eps^-8..eps^-5 printed as diagnostic numerical zeros.", "Certified master orders eps^-4..eps^+3 only; unused master tails above eps^+3 are uncertified. Master banks not shipped (provenance digests only). Release covers graph values only.", "HEPKit-only provenance: RustRed af92d53d exact reductions, licensed Symbolica (394f6e16) exact truncated Laurent quotients with exact witnesses, and a 640-bit Symbolica contraction against the certified master banks; no bespoke solver and no standalone rug code in production.", "Fast-track certification scope (Gemini 4 Neon): exact Laurent quotients and witnesses, an independent 250-digit contraction and all 148,068 (D1479) and 166,840 (D0811) stored fresh-prime residues verified independently; upstream RustRed and RustFlow audited by SHA-256 and provenance without re-running.", "Use the printed absolute uncertainties u_abs (the producer\'s 6-significant-digit rounding, within 2.3e-6 relative of the certification\'s recomputation); entries flagged numerical_zero (max(|Re|, |Im|) <= u_abs) are zero within u_abs and their residual digits carry no physical precision."], "label_phrases": [[0, "archived500 only"], [0, "binary64 kinematic rounding"], [1, "Feynman gauge"], [1, "in GeV^-2"], [1, "no leading-colour claim"], [2, "single numerator exporter (no independent clean-room numerator check)"], [3, "eps^+1 genuinely omitted"], [3, "+4 > +3"], [4, "eps^-4..eps^+3 only"], [4, "not shipped"], [5, "no standalone rug code"], [6, "148,068"], [6, "166,840"], [6, "without re-running"], [7, "numerical_zero"]], "additional": {"D1479": ["Seven loop lines, top mask 254 (census group G3:250); reduces onto the certified 6-line Block 250 v3 masters (38) plus 9 Batch C1 subsector masters (<= 5 lines): 47 nonzero master coefficients, 0 outside the certified banks (844 exporter words, 81 RustRed masters).", "eps^+1 released as a supplementary order: the minimal R_r(eps) valuation is -2, so eps^-4..eps^+1 need master orders only through eps^+3 (certified).", "gg colour support (independent inventory): full, gauge, gauge_N1, gauge_N3; full SU(3) graph value, no leading-colour claim.", "Certification (Gemini 4 Neon, fast-track HEPKit-only): PASS-WITH-FINDINGS, release-with-label; single numerator exporter (no independent clean-room numerator check).", "Closes Block 250 of M0d83a1568c (2 / 2 = 100.0%, with D3687) and, together with D0811, completes every M0d83a1568c FamId graph of the Batch C census on <= 6-line master blocks (13 / 13)."], "D0811": ["Seven loop lines, top mask 223 (census group G3:219); reduces onto the certified Block 219 v2 masters of the Batch C5 bank: 32 nonzero master coefficients, 32 / 32 in the bank, 0 outside (886 exporter words, 86 RustRed masters).", "eps^+1 genuinely omitted: the exact R_r(eps) valuation is -3 on the master [1,0,0,1,1,0,0,0,0,0,0] (exact leading rational coefficient nonzero), so eps^+1 would need master order +4 > +3; producer and certification both reject that order by a loud guard.", "gg colour support (independent inventory): full, gauge, gauge_N3; full SU(3) graph value, no leading-colour claim.", "Certification (Gemini 4 Neon, fast-track HEPKit-only): PASS-WITH-FINDINGS, release-with-label; single numerator exporter (no independent clean-room numerator check).", "Producer disclosure: on 2 numerical-zero entries (Im eps^-3, two charts) the parity with the 185-digit historical reference is 2.68e-150 x u_abs (preregistered 1e-150 x u_abs; absolute 2.7e-201); the certification\'s 250-digit contraction finds 0 violations.", "Closes Block 219 of M0d83a1568c (3 / 3 = 100.0%, with D309 and D1861) and, together with D1479, completes every M0d83a1568c FamId graph of the Batch C census on <= 6-line master blocks (13 / 13)."]}, "graph_phrases": {"D1479": ["mask 254", "Block 250", "eps^+1 released", "valuation is -2", "single numerator exporter", "13 / 13"], "D0811": ["mask 223", "Block 219", "eps^+1 genuinely omitted", "valuation is -3", "single numerator exporter", "2.68e-150", "13 / 13"]}, "cert_labels": {"D1479": ["single numerator exporter (wave1_exact_numerators; NOT in Wave 3 a801f776 or any clean-room numerator milestone)", "certified through eps^+1 (-4..0 primary, +1 supplementary; max R pole order 2)", "7-line graph top (mask 254) reducing onto certified 6-line Block 250 v3 (38 masters) + C1 <=5-line subsectors (9 masters)", "single-point archived500, m_t = binary64(173.3) GeV, bare unaveraged signed doubled Born interference in GeV^-2", "pure-HEPKit reduction and contraction (RustRed af92d53d + licensed Symbolica 394f6e16); fast-track independent certification", "closes 2/2 = 100.0% of M0d83a1568c Block 250 and completes 100% of M0d83a1568c FamId <= 6-line (with D0811)"], "D0811": ["single numerator exporter (wave1_exact_numerators; NOT in Wave 3 a801f776 or any clean-room numerator milestone)", "eps^+1 omitted (verified genuine: exact R(eps) pole order 3 requires master order +4 beyond certified [-4, +3])", "7-line graph top (mask 223) reducing onto certified 6-line Block 219 v2 (32/32 masters in C5 bank)", "single-point archived500, m_t = binary64(173.3) GeV, bare unaveraged signed doubled Born interference in GeV^-2", "pure-HEPKit reduction and contraction (RustRed af92d53d + licensed Symbolica 394f6e16); fast-track independent certification", "closes 3/3 = 100.0% of M0d83a1568c Block 219 and completes 100% of M0d83a1568c FamId <= 6-line (with D1479)"]}, "numerator": {"D1479": {"check": "none", "status": "single numerator exporter (no independent clean-room numerator check)", "coverage": "not covered by the clean-room numerator Waves 1-3 (Wave 3 certifies D0707, D1232, D1259, D1351, D1402, D1811, D1861, D3633)", "exporter_numerators_sha256": "edb41dd8cd4d1b3037a86c9d6cb488d6833f37e1f2ff7690b3032ed029fdfe48"}, "D0811": {"check": "none", "status": "single numerator exporter (no independent clean-room numerator check)", "coverage": "not covered by the clean-room numerator Waves 1-3 (Wave 3 certifies D0707, D1232, D1259, D1351, D1402, D1811, D1861, D3633)", "exporter_numerators_sha256": "7ab5982ce677eb8c17f3167a6b6c579f2f55970b9d516d7250db70492859761b"}}, "unmet": ["Single numerator exporter: neither D1479 nor D0811 has an independent clean-room numerator check. Neither graph is covered by the clean-room numerator Waves 1-3 (Wave 3 certifies eight other graphs: D0707, D1232, D1259, D1351, D1402, D1811, D1861, D3633); the certification corrected a dispatch statement that placed them in Wave 3. Both graphs carry the label \'single numerator exporter (no independent clean-room numerator check)\'.", "D0811 eps^+1 is genuinely omitted, not released: its exact R_r(eps) valuation is -3 on the master [1,0,0,1,1,0,0,0,0,0,0] (exact leading rational coefficient nonzero), so eps^+1 would need master order +4 > +3, beyond the certified master range eps^-4..eps^+3. D0811 is released for eps^-4..eps^0 only; D1479 (valuation -2) for the primary science orders eps^-4..eps^0 plus the supplementary eps^+1.", "Scope: a single kinematic point archived500 (m_t = binary64(173.3) GeV); Feynman-gauge bare unaveraged signed doubled Born interference in GeV^-2; certified master orders eps^-4..eps^+3 only, unused master tails above eps^+3 uncertified; the empirical allowances exclude upstream binary64 kinematic rounding.", "Fast-track certification scope: the certification independently verified the exact Laurent quotients and witnesses (Python Fraction and licensed Symbolica), a 250-digit contraction and all 148,068 (D1479) and 166,840 (D0811) stored fresh-prime residues; the upstream RustRed reductions and RustFlow master banks were audited by SHA-256 and provenance only, without re-running RustRed selection or RustFlow transport.", "Carried producer disclosure: on 2 D0811 numerical-zero entries (Im eps^-3 in two charts) the parity with the 185-digit historical reference is 2.68e-150 x u_abs, above the preregistered 1e-150 x u_abs (absolute 2.7e-201, the 640-bit floor); the certification\'s independent 250-digit contraction confirms 0 violations. No released value is affected.", "Printed u_abs is the producer\'s 6-significant-digit rounding of its allowance (copied verbatim, no outward adjustment); the certification\'s independent recomputation agrees within a ratio of 0.99999773 to 1.0000032 (D1479) and 0.99999808 to 1.0000037 (D0811), so a printed u_abs may lie up to 2.3e-6 relative below the recomputed allowance.", "Master banks not shipped (provenance digests only): the Block 250 v3 bank (38 masters) plus 9 Batch C1 subsector masters for D1479, and the Block 219 v2 masters of the Batch C5 bank (32 nonzero) for D0811. The Batch C1 bank certification is PASS-WITH-FINDINGS and the Batch C5 bank certification is a qualified individual release (its literal C3 carry-forward fails).", "The certification is PASS-WITH-FINDINGS; it also discloses harness reruns and a CPU-accounting caveat (metered 345.81 CPU-s, honest upper bound 920.12 CPU-s, below its 1,800 CPU-s cap). Producer deviations (post-preregistration compile and print-precision changes of the contraction binary, a literal transport-threshold miss on the D3687 control only, unrelated batch items) are disclosed below; none changes a released value.", "The D1479 and D0811 stable ids already appear without values in open-target listings of two earlier M0d83a1568c packages (Batch C1, Batch C2), in one topology-route fixture of benchmarks/gg-factorized-top-current and in the dashboard tables (status not_started); none is value-bearing. This release\'s full overlap scan at 059a3f16 found 0 signed and 0 unsigned matches at 16 or more significant digits (0 hits even at 12 digits)."], "cert_failed": {"certification_fast_neon": ["CRITICAL PROVENANCE CORRECTION (clean-room numerators): Contrary to the dispatch brief\'s statement that D1479 and D0811 numerators are certified in Wave 3 (a801f776...), the clean-room numerator Wave 3 milestone (a801f776...) certifies 8 OTHER graphs (D0707, D1232, D1259, D1351, D1402, D1811, D1861, D3633). Neither D1479 (edb41dd8...) nor D0811 (7ab5982c...) appears in Waves 1-3 or any other clean-room numerator certification milestone. Both graphs retain single-exporter numerator provenance (wave1_exact_numerators) and MUST carry the explicit \'single numerator exporter (no independent clean-room numerator check)\' label on release-with-label.", "LIMIT (D0811 eps^+1 omitted, verified genuine): D0811 has exact R_r(eps) valuation -3 on 1 master(s) ([1, 0, 0, 1, 1, 0, 0, 0, 0, 0, 0]; exact leading rational coefficient verified nonzero in Python Fraction and licensed Symbolica 3.0.3), so eps^+1 genuinely requires master order +4 beyond the certified master bank range [-4, +3] and is rightly omitted (-4..0 only). D1479 has exact R_r(eps) valuation -2 and is certified through eps^+1 (-4..+1; primary science range -4..0 plus supplementary +1).", "SCOPE (banks, single phase-space point & master tail): D1479 uses 38 nonzero masters from certified S250v3 (d56522a9..., Gemini 4 Neon certification PASS) plus 9 subsector masters (systems C, L, H229, S183) from certified C1 (masters_batchC_hp.json, 0c4fbb85..., GPT 6.3 Astra certification PASS-WITH-FINDINGS); D0811 uses 32/32 nonzero masters from certified C5 (masters_batchC5_hp.json, d13f400d..., GPT 6.3 Astra certification: Qualified individual releases). Certification applies strictly to single point archived500 (m_t = binary64(173.3) GeV), Feynman-gauge bare unaveraged signed doubled Born interference in GeV^-2, certified master orders [-4, +3] only; empirical allowances exclude binary64 kinematic rounding and unused master tails > +3 remain uncertified.", "FAST-TRACK SCOPE (no re-run of RustRed selection or RustFlow ODEs): Under the fast-track zero-cold-compile mandate (0 Cargo builds), this review independently verified exact Fraction + licensed Symbolica 3.0.3 Laurent quotients/witnesses, independent 250-digit mpmath contraction/ULP/outward-uncertainty/transport, all 148,068 (D1479) and 166,840 (D0811) stored fresh-prime residues (+ 282 and 192 licensed Symbolica 3.0.3 Zp polynomial evaluations covering 47/47 and 32/32 nonzero masters), full repo-wide value overlap scan at e224c0f3, and 4/4 loud negative controls. Upstream RustRed af92d53d ff/points reductions and certified master banks were audited by SHA-256 and provenance without re-running RustRed selection or RustFlow ODE transport.", "CARRIED PRODUCER DISCLOSURES (the producer milestone, 7951cb38...): Producer\'s literal prereg threshold miss on 2 D0811 numerical-zero entries (2.68e-150 x u_abs vs 1e-150 x u_abs against 185-digit rrc reference; absolute 2.7e-201 at 640-bit floor) and D3687 control numerical-zero chart-transport floor (7.0e-110 on zero orders -4..-1) confirmed to have zero scientific impact; independent 250-digit contraction confirms 0 ULP, 0 zero-floor, 0 outward-uncertainty, and 0 chart-transport violations on D1479 and D0811.", "NOTE (repository HEAD moved externally, zero writes by review): the repository HEAD advanced externally from ba8ad904 to e224c0f3 (benchmarks: add m0d83a1568c-block249-close-d0707-d1811, closing Block 249 5/5) while the serving checkout\'s working-tree status remained strictly unchanged (64 lines, sha256 83aff241...); full G2 overlap scan ran against e224c0f3 (6,247 tracked files, 2.63 GB, 0 overlaps).", "OPERATIONAL DISCLOSURES (harness iterations & forkserver CPU accounting): Three early G1 runs exited on Python harness issues (int_max_str_digits, Symbolica coefficient_list shape, GCD-reduced polynomial degree assertion), followed by two re-runs to fix the factor-of-i convention and module-level mp.mp.dps=250 initialization before bank parsing. First G2 overlap scan ran with Python 3.14 forkserver empty worker globals (immediately caught via id_files=0) and was re-run with an explicit Pool initializer + in-worker positive injection control (id_files=7, 0 value-bearing). Because RUSAGE_CHILDREN excludes forkserver grandchildren, both metered CPU (345.8089 s) and the honest wall*6 upper bound (920.12 s, still well below the 1,800 CPU-s hard cap) are disclosed."]}, "num_failed": {}, "producer_disclosures": {"producer_results_wave2": ["UNMET (prereg G1 b, literal): D0811 parity with the 185-digit rrc reference on numerical-zero entries is |diff| = 2.68e-150 x u_abs (2 entries, order -3 im on two charts), above the preregistered 1e-150 x u_abs; absolute diff 2.7e-201 = 6e-199 of the graph\'s largest value (640-bit floor). Nonzero entries agree to all 185 digits (relative diff 0). Post-hoc normalisation noted, threshold not changed", "UNMET (prereg G1 c, literal, control only): D3687 chart-transport recomputation (exp|mu2=1, raw charts from exp|mu=mt) differs by up to 7.0e-110 relative to max(|value|, u_abs) on numerical-zero orders -4..-1 (absolute ~1e-201, i.e. the 640-bit floor relative to the order 0/1 values); D1479 (5.3e-185) and D0811 (4.1e-152) pass. Zero-floor violations: 0 on all three graphs", "LIMIT: D0811 certified through eps^0 only (series valuation -3 with masters certified on -4..+3); Wave-1 rrc\'s D0811 eps^+1 used master order +4 and is withdrawn here", "LIMIT (precision): certified uncertainty is set by the bank allowances (u_rel orders -4..0 up to the values listed per graph), not by the 640-bit arithmetic"], "producer_milestone_wave2_summary": ["DEVIATION (code, from the producer milestone): the HEPKit contraction binary received two compile fixes after the preregistration hash (trait import; exact zero test) and then a print-precision change (60 -> 185 significant digits, plus a lower-exponent guard in the decimal renderer) so that the 1e-150 parity criterion is testable; the final source and binary digests are pinned in the producer results.", "NOTE (parity reference, from the producer milestone): the 1e-150 parity was tested against a print-only copy of the Wave-1 contraction (one changed line: 185 printed digits) run on the Wave-1 series; it is a historical reference only, never a producer; no standalone rug code is used in production.", "UNRELATED BATCH ITEMS (release-steward summary): the same producer milestone records out-of-memory failures of three 7-line q qbar and M0d83a1568c selections, a single submitted cluster pilot and three held submissions, and a cluster sizing deviation; they concern other graphs and do not touch D1479 or D0811.", "NOTE (cost, from the producer milestone): its CHF figures are estimates without an invoice-level figure; this release made 0 remote runs and spent 0.00 CHF."]}, "provenance": "Producer provenance (Claude Opus 5.5): HEPKit only. RustRed af92d53d exact Q(d) reductions (Wave 1, re-verified at two fresh 62-bit primes: 148,068 and 166,840 residues, 0 mismatches) -> licensed Symbolica 394f6e16 exact truncated Laurent quotients with exact witnesses (47 / 47 and 32 / 32 nonzero masters, 0 mismatches) -> 640-bit Symbolica Float/Complex contraction against the certified master banks, master orders read only on eps^-4..eps^+3. No bespoke C, FLINT, MPFR, libmodibp, PARI/GP or standalone rug physics code in production; the Wave-1 contraction appears only as a historical parity reference. Independent fast-track HEPKit-only certification: Gemini 4 Neon.", "credits": {"producer": "Claude Opus 5.5", "release_packaging": "Claude Opus 5.5", "independent_cross_model_certification": "Gemini 4 Neon (fast-track HEPKit-only review of D1479 and D0811)", "clean_room_numerator_checks": "none for D1479 and D0811 (single numerator exporter); Wave 3 scope by GPT 6.3 Astra cited for coverage only", "colour_inventories": "GPT 6.3 Astra"}, "reviewer_models": ["Gemini 4 Neon"], "verdict": "2/2 release-with-label", "auth": "AUTHORIZED for public benchmark release by the fast-track independent HEPKit-only cross-model certification of Gemini 4 Neon (PASS-WITH-FINDINGS; D1479 and D0811 release-with-label, D1479 orders eps^-4..eps^0 plus supplementary eps^+1, D0811 orders eps^-4..eps^0 with eps^+1 genuinely omitted), with the mandatory label single numerator exporter (no independent clean-room numerator check) on both graphs. Graph-only release: no master bank is shipped.", "transformations": ["certification and producer texts that name workspace aliases or worker tags are restated with them written out: the clean-room numerator Wave 3 milestone (for its workspace path), Gemini 4 Neon certification and GPT 6.3 Astra certification (for the certifying agents\' version tags), the producer milestone (for its file name), the repository HEAD and the serving checkout\'s working-tree status (for the serving checkout\'s alias); no other change", "the producer milestone carries workspace scripts, cluster job names and unrelated batch items; its items that concern D1479 and D0811 are given verbatim from the producer results, the rest as a release-steward summary. The complete milestone and results are pinned by SHA-256 and content digest in manifest.json", "per-graph producer file locations are omitted (the complete producer graph records are pinned by digest in manifest.json)"], "dispositions": {"D1479": "release-with-label", "D0811": "release-with-label", "masters_S250_v3_hp": "not shipped (provenance digest only)", "masters_batchC_hp": "not shipped (provenance digest only)", "masters_batchC5_hp": "not shipped (provenance digest only)"}, "master_banks": {"masters_S250_v3_hp": {"file": "masters_S250_v3_hp.json", "sha256": "d56522a9d39decf3a956fce7da2f70d7239fad63d4f963a7cabab4ebe2254ed9", "shipped": false, "certified_orders": [-4, 3], "used_by": ["D1479"], "certification": "Gemini 4 Neon, PASS", "note": "Block 250 v3 bank (6-line); 38 nonzero D1479 master coefficients in it; tails beyond eps^+3 uncertified"}, "masters_batchC_hp": {"file": "masters_batchC_hp.json", "sha256": "0c4fbb8512f0451670414cb9d53c4f9274decdc73ff48130ee7d1af9991d43e2", "shipped": false, "certified_orders": [-4, 3], "used_by": ["D1479"], "certification": "GPT 6.3 Astra, PASS-WITH-FINDINGS", "note": "Batch C1 bank; 9 D1479 subsector masters (systems C, L, H229, S183) in it"}, "masters_batchC5_hp": {"file": "masters_batchC5_hp.json", "sha256": "d13f400df797f5bc83f940a6b8b640adb96a5cb8a5b2560e93bf5f512493a679", "shipped": false, "certified_orders": [-4, 3], "used_by": ["D0811"], "certification": "GPT 6.3 Astra, qualified individual releases (literal C3 carry-forward fails)", "note": "Batch C5 bank with the Block 219 v2 masters; 32 / 32 nonzero D0811 master coefficients in it"}}, "label_rule": "Every graph carries all standing labels plus its additional_labels and the certification\'s own labels. Both graphs are released with label; none is withheld.", "extra_results": {"u_abs_rounding": {"rule": "verbatim producer u_abs (6 significant digits, producer rounding); no outward adjustment at release", "certification_recomputation_ratio_range": {"D1479": ["0.99999773", "1.0000032"], "D0811": ["0.99999808", "1.0000037"]}}, "scope_note": "2 bare single-graph two-loop n_l^0 Born interferences of M0d83a1568c at the archived 500 GeV event: gg D1479 (7 lines, mask 254, Block 250) and D0811 (7 lines, mask 223, Block 219), the last two FamId graphs of the Batch C census on <= 6-line master blocks. Public two-loop count 2,528 -> 2,530 / 4,482 (56.4%)."}, "inputs_sha256": {"producer_results_wave2": "7f6582b5e53f6a25eb6b61b696480aaff04975ce6a2d3453748acc5239633636", "producer_milestone_wave2": "7951cb389e3bf556ac855770c21bbb626f327ad143101d200ee2cdb02876a3c5", "certification_fast_neon": "fb21049d7f866b60fa71a670d12ab7e62283e5ad37b4668454d9d8ec4dc9be29", "masters_S250_v3_hp": "d56522a9d39decf3a956fce7da2f70d7239fad63d4f963a7cabab4ebe2254ed9", "masters_batchC_hp": "0c4fbb8512f0451670414cb9d53c4f9274decdc73ff48130ee7d1af9991d43e2", "masters_batchC5_hp": "d13f400df797f5bc83f940a6b8b640adb96a5cb8a5b2560e93bf5f512493a679", "exporter_numerators_d1479": "edb41dd8cd4d1b3037a86c9d6cb488d6833f37e1f2ff7690b3032ed029fdfe48", "exporter_numerators_d0811": "7ab5982ce677eb8c17f3167a6b6c579f2f55970b9d516d7250db70492859761b", "numerator_wave3_astra": "a801f7765c5f54bb3972807789ae6301eb2f85cf88f22bead5d027ef8da69d28", "colour_inventory_gg": "7ca631463c1a23c8dfa46369d7fb3a0c6c2697e92a7c4ef97f4c935a871c55b0", "batchC_census": "85f221d04daffd5dfee85b9c74e7331954d33b3e2c9ce7d068473fc9611cc755"}, "inputs_content_sha256": {"producer_results_wave2": "fe9f99d498c6a9100b3107f1c5e06ca1e367fc1af245832377fac68c2f458f18", "producer_milestone_wave2": "bdacd7e4002b8a3a76f62587eac475fdcd4e148bcc1dfb78383d940e2d3bb599", "certification_fast_neon": "ad4fbf489c4b7d7196e6f02a49e17f828717a4209e040b36ee3a3a4b37371f63", "numerator_wave3_astra": "9bb1c7fb99eeec769dd4f7265f0649cf6c4339db4955734e30bdbfd4ce431b03", "colour_inventory_gg": "7ec244a687f8b9d8bce7ff2f83bce9cc161c02a7ee6934302adabce41d233464"}, "value_digests": {"bd7e30ac1189d68b4cf28fb9b058617c|gg-two_loop_born-0": "1d2fab905f99bfc57b8d9dc64f07432993973245dfaf686d076af65876c4a2fe", "9901889ae7603fa653c8ad4a821150b3|gg-two_loop_born-0": "5101c44aa7c7ab3a3a4d1698707ef3b651962f2a54e8c40552babbe0eba0a105"}, "record_digests": {"bd7e30ac1189d68b4cf28fb9b058617c|gg-two_loop_born-0": "202afb270ab252e4d932152d982278b1da89d047237e66ceb51bd85c087a7c8a", "9901889ae7603fa653c8ad4a821150b3|gg-two_loop_born-0": "0f015e0f6619d93c4961d5c5a371213a4ad3e98d85addbe47f6e2df2da723b49"}, "counts": {"before": {"dashboard_complete": 2528, "pending_moves": 0, "total_complete": 2528, "total_graphs": 4482, "cells": {"gg-two_loop_born-0": [1608, 3313], "qqbar-two_loop_born-0": [390, 639]}}, "after": {"total_complete": 2530, "total_graphs": 4482, "cells": {"gg-two_loop_born-0": [1610, 3313], "qqbar-two_loop_born-0": [390, 639]}}}, "family_census": {"integral_family": "M0d83a1568c", "dashboard_n_l0_graphs_of_family": 164, "public_before_this_package": 124, "this_package": 2, "public_after": 126, "open_after": 38, "per_cell_graphs": {"gg-two_loop_born-0": 126, "qqbar-two_loop_born-0": 38}, "note": "n_l^0 graphs of M0d83a1568c in the dashboard tables at the base revision (gg 98 and q qbar 26 complete = 124); 126 public after this package, 38 open"}, "closures": {"block_closures": {"Block 250": {"census_group": "G3:250", "graphs_total": 2, "published_before": 1, "this_package": 1, "closed_after": "2 / 2 = 100.0%", "graphs": [{"display_name": "D3687", "stable_id": "7fa4f5f2b2f7ba439782fe0bf7b8fd0a", "cell": "gg-two_loop_born-0", "published_in": "benchmarks/m0d83a1568c-6line-5graphs"}, {"display_name": "D1479", "stable_id": "bd7e30ac1189d68b4cf28fb9b058617c", "cell": "gg-two_loop_born-0", "published_in": "benchmarks/m0d83a1568c-famid-le6-close-d1479-d0811"}]}, "Block 219": {"census_group": "G3:219", "graphs_total": 3, "published_before": 2, "this_package": 1, "closed_after": "3 / 3 = 100.0%", "graphs": [{"display_name": "D309", "stable_id": "251dd25f9c5204b56a0020f8f29fe140", "cell": "qqbar-two_loop_born-0", "published_in": "benchmarks/m0d83a1568c-6line-5graphs"}, {"display_name": "D1861", "stable_id": "dd1f603f936f66f5f2db5baf6b72388a", "cell": "gg-two_loop_born-0", "published_in": "benchmarks/m0d83a1568c-6line-5graphs"}, {"display_name": "D0811", "stable_id": "9901889ae7603fa653c8ad4a821150b3", "cell": "gg-two_loop_born-0", "published_in": "benchmarks/m0d83a1568c-famid-le6-close-d1479-d0811"}]}}, "famid_le6_closure": {"census": "Batch C census of the open M0d83a1568c FamId graphs whose needed master sectors are all <= 4-line, one of the 5-line A5 blocks or one of the 6-line blocks 123, 187, 219, 249, 250 (FamId chart only, after the earlier FamId lots)", "census_sha256": "85f221d04daffd5dfee85b9c74e7331954d33b3e2c9ce7d068473fc9611cc755", "targets": 13, "published_before": 11, "this_package": 2, "closed_after": "13 / 13 = 100.0%", "statement": "With all <= 5-line FamId lots published earlier and the 13 Batch C targets public after this package, every M0d83a1568c FamId graph of the census on <= 6-line master blocks is public; the certification records famid_le6_line_closure 100.0%. The 3 FamId graphs outside the census blocks (D0761, D1839, D279) need larger masters and stay open.", "uncovered_open_famid_graphs": ["D0761", "D1839", "D279"]}}, "dashboard_move": {"graphs": 2, "from": "not_started", "to": "complete (release with label)", "applies_after": [], "public_two_loop": "2,528 -> 2,530 / 4,482 (56.4% -> 56.4%)", "gg-two_loop_born-0": "1,608 -> 1,610 / 3,313", "family_M0d83a1568c": "124 -> 126 / 164 public (38 open)", "block_250": "1 -> 2 / 2 public (100.0%)", "block_219": "2 -> 3 / 3 public (100.0%)", "famid_le6_census": "11 -> 13 / 13 public (100.0%)", "baseline": "dashboard tables at the base revision (2,528 complete, no pending package moves)"}, "findings": {"a_inventory_scope": {"statement": "2 open gg n_l^0 graphs of M0d83a1568c are released with label (D1479, D0811); 0 withheld. M0d83a1568c 124 -> 126 / 164 public (38 open); Block 250 (2 / 2) and Block 219 (3 / 3) closed; the Batch C FamId census on <= 6-line master blocks is complete (13 / 13).", "targets": 2, "released": 2, "withheld": 0, "family_public_before": 124, "family_public_after": 126, "family_graphs": 164, "family_open_after": 38}, "b_certification": {"certification_fast_neon": {"reviewer": "Gemini 4 Neon", "verdict": "PASS-WITH-FINDINGS", "graphs": ["D1479", "D0811"], "disposition": "release-with-label (both graphs)", "scope": "fast-track HEPKit-only review: exact Fraction and licensed Symbolica Laurent quotients and witnesses, 250-digit contraction, all stored fresh-prime residues, repository-wide overlap scan, loud negative controls; upstream RustRed and RustFlow audited by SHA-256 and provenance", "failed_or_unmet_first_items": 7, "gates": {"G1_independent_exact_and_250digit_contraction": "PASS", "G2_fresh_prime_overlap_and_negative_controls": "PASS"}, "fresh_prime_residues": {"D1479": [148068, 0], "D0811": [166840, 0]}, "loud_negative_controls_all_fire": true, "content_sha256": "ad4fbf489c4b7d7196e6f02a49e17f828717a4209e040b36ee3a3a4b37371f63"}}, "c_master_banks": {"masters_S250_v3_hp": {"file": "masters_S250_v3_hp.json", "sha256": "d56522a9d39decf3a956fce7da2f70d7239fad63d4f963a7cabab4ebe2254ed9", "shipped": false, "certified_orders": [-4, 3], "used_by": ["D1479"], "certification": "Gemini 4 Neon, PASS", "note": "Block 250 v3 bank (6-line); 38 nonzero D1479 master coefficients in it; tails beyond eps^+3 uncertified"}, "masters_batchC_hp": {"file": "masters_batchC_hp.json", "sha256": "0c4fbb8512f0451670414cb9d53c4f9274decdc73ff48130ee7d1af9991d43e2", "shipped": false, "certified_orders": [-4, 3], "used_by": ["D1479"], "certification": "GPT 6.3 Astra, PASS-WITH-FINDINGS", "note": "Batch C1 bank; 9 D1479 subsector masters (systems C, L, H229, S183) in it"}, "masters_batchC5_hp": {"file": "masters_batchC5_hp.json", "sha256": "d13f400df797f5bc83f940a6b8b640adb96a5cb8a5b2560e93bf5f512493a679", "shipped": false, "certified_orders": [-4, 3], "used_by": ["D0811"], "certification": "GPT 6.3 Astra, qualified individual releases (literal C3 carry-forward fails)", "note": "Batch C5 bank with the Block 219 v2 masters; 32 / 32 nonzero D0811 master coefficients in it"}}, "d_clean_room_numerators": {"D1479": {"check": "none", "status": "single numerator exporter (no independent clean-room numerator check)", "coverage": "not covered by the clean-room numerator Waves 1-3 (Wave 3 certifies D0707, D1232, D1259, D1351, D1402, D1811, D1861, D3633)", "exporter_numerators_sha256": "edb41dd8cd4d1b3037a86c9d6cb488d6833f37e1f2ff7690b3032ed029fdfe48"}, "D0811": {"check": "none", "status": "single numerator exporter (no independent clean-room numerator check)", "coverage": "not covered by the clean-room numerator Waves 1-3 (Wave 3 certifies D0707, D1232, D1259, D1351, D1402, D1811, D1861, D3633)", "exporter_numerators_sha256": "7ab5982ce677eb8c17f3167a6b6c579f2f55970b9d516d7250db70492859761b"}}, "e_closures": {"block_250": "2 / 2 = 100.0%", "block_219": "3 / 3 = 100.0%", "famid_le6_census": "13 / 13 = 100.0%"}, "f_repository_overlap_audit": {"base_revision": "059a3f16c35d8896c07b3dfd4afaaa7195a6cde8", "files_scanned": 6247, "plain_files": 4556, "gzip_files": 1682, "xz_files": 9, "read_errors": 0, "bytes_scanned_decompressed": 2627379346, "components_scanned": 128, "signed_matches_ge16_digits": 0, "unsigned_matches_ge16_digits": 0, "unexplained_matches_ge16_digits": 0, "hits_at_12_digits": 0, "positive_controls": "real control (published D3687 exp|mu=mt eps^0 Re) found 5 times in 2 files; in-worker injections (signed and unsigned, plain, gzip, xz) fire in 8 / 8 workers", "stable_id_metadata_mentions": 14, "value_bearing_stable_id_mentions": 0, "graph_id_overlap": 0, "dashboard_key_collisions": 0, "exception_records": 0}, "g_resources": {"remote_submissions": 0, "cost_chf": "0.00", "release_cores": "8 pinned cores", "release_cpu_cap_s": 3600}}, "overlap_record": {"base_revision": "059a3f16c35d8896c07b3dfd4afaaa7195a6cde8", "files_scanned": 6247, "plain_files": 4556, "gzip_files": 1682, "xz_files": 9, "read_errors": 0, "bytes_scanned_decompressed": 2627379346, "components_scanned": 128, "signed_matches_ge16_digits": 0, "unsigned_matches_ge16_digits": 0, "unexplained_matches_ge16_digits": 0, "hits_at_12_digits": 0, "positive_controls": "real control (published D3687 exp|mu=mt eps^0 Re) found 5 times in 2 files; in-worker injections (signed and unsigned, plain, gzip, xz) fire in 8 / 8 workers", "stable_id_metadata_mentions": 14, "value_bearing_stable_id_mentions": 0, "graph_id_overlap": 0, "dashboard_key_collisions": 0, "exception_records": 0}, "exception_records": [], "exception_sha": "4f53cda18c2baa0c0354bb5f9a3ecbe5ed12ab4d8e11ba873c2f11161202b945", "coincidences": [], "results_keys": ["schema", "package", "failed_or_unmet_first", "producer_model", "reviewer_models", "release_steward_model", "credits", "verdict", "release_authorization", "producer_provenance", "certification_failed_or_unmet_first", "numerator_check_failed_or_unmet_first", "producer_disclosures", "public_text_transformations", "dispositions", "master_banks", "scope_note", "family", "integral_chart", "cells", "family_census", "block_closures", "famid_le6_closure", "key", "point", "m_t_GeV_exact", "quantity", "normalisation", "conventions", "orders", "units", "uncertainty", "u_abs_rounding", "standing_labels", "additional_labels_by_graph", "label_rule", "findings", "zero_overlap", "dashboard_move", "graphs"], "identity_keys": ["schema", "failed_or_unmet_first", "key", "integral_family", "integral_chart", "base_revision", "new_graph_count", "family_census", "block_closures", "famid_le6_closure", "dashboard_snapshot_by_cell", "dashboard_snapshot_total_complete", "pending_moves_of_previous_packages", "dashboard_counts", "previously_published_keys", "zero_overlap", "graphs", "overlap_exceptions", "explained_coincidences_below_16_digits"], "catalogue_keys": ["schema", "failed_or_unmet_first", "note", "sources", "disclosed_labels", "labels", "dashboard_moves"], "manifest_keys": ["schema", "producer_model", "reviewer_models", "release_steward_model", "base_revision", "inputs_sha256", "inputs_content_sha256", "inputs_roles", "inputs_note", "graph_values_sha256", "producer_record_sha256", "producer_record_note", "exception_registry_sha256", "files_sha256"], "graph_keys": ["key", "display_name", "channel", "integral_family", "integral_chart", "lines", "top_mask", "master_block", "colour_support", "colour_inventory", "inventory_family", "census_group", "disposition", "isolated_leading_coefficient", "certified_graph_orders", "certification", "labels", "additional_labels", "certification_labels", "clean_room_numerator", "dashboard_move", "values", "eps1_beyond_science_orders", "eps1_status", "vanishing_orders_m8_to_m5", "producer_checks"], "entry_keys": ["re", "im", "u_abs", "route_AB", "numerical_zero", "u_rel"], "value_fields": ["values", "eps1_beyond_science_orders", "vanishing_orders_m8_to_m5"], "science_orders": [-4, 0], "vanishing": true, "high_pole_orders": [], "u_abs_digits": 6, "min_value_digits": 185, "transport_rel_tol": "1e-140", "rounding": {"mode": "verbatim", "record": {"rule": "verbatim producer u_abs (6 significant digits, producer rounding); no outward adjustment at release", "certification_recomputation_ratio_range": {"D1479": ["0.99999773", "1.0000032"], "D0811": ["0.99999808", "1.0000037"]}}}, "zero_pattern": {"D1479": [["raw|mu=mt", -4, false], ["raw|mu=mt", -3, false], ["raw|mu=mt", -2, false], ["raw|mu=mt", -1, false], ["raw|mu=mt", 0, false], ["exp|mu=mt", -4, false], ["exp|mu=mt", -3, false], ["exp|mu=mt", -2, false], ["exp|mu=mt", -1, false], ["exp|mu=mt", 0, false], ["raw|mu2=1", -4, false], ["raw|mu2=1", -3, false], ["raw|mu2=1", -2, false], ["raw|mu2=1", -1, false], ["raw|mu2=1", 0, false], ["exp|mu2=1", -4, false], ["exp|mu2=1", -3, false], ["exp|mu2=1", -2, false], ["exp|mu2=1", -1, false], ["exp|mu2=1", 0, false]], "D0811": [["raw|mu=mt", -4, false], ["raw|mu=mt", -3, false], ["raw|mu=mt", -2, false], ["raw|mu=mt", -1, false], ["raw|mu=mt", 0, false], ["exp|mu=mt", -4, false], ["exp|mu=mt", -3, false], ["exp|mu=mt", -2, false], ["exp|mu=mt", -1, false], ["exp|mu=mt", 0, false], ["raw|mu2=1", -4, false], ["raw|mu2=1", -3, false], ["raw|mu2=1", -2, false], ["raw|mu2=1", -1, false], ["raw|mu2=1", 0, false], ["exp|mu2=1", -4, false], ["exp|mu2=1", -3, false], ["exp|mu2=1", -2, false], ["exp|mu2=1", -1, false], ["exp|mu2=1", 0, false]]}, "conventions": {"raw|mu=mt": "S e^{-2 gamma_E eps}", "exp|mu=mt": "S", "raw|mu2=1": "S e^{(2L - 2 gamma_E) eps}", "exp|mu2=1": "S e^{2 L eps}", "L": "ln(1/m_t^2)"}, "normalisation": "X = K (Im S, -Re S), K = 2/((16 pi^2)^2 m_t^2), S = sum_r R_r M_r in exp|mu=mt master units (e^{eps gamma_E} d^Dk/(i pi^{D/2}) per loop, m_t = 1)", "quantity": "signed Re and Im of 2 sum_{spins,colours} B^* M_G in GeV^-2, unaveraged, bare, \'t Hooft-Veltman (D_s = D = 4 - 2 eps), Feynman gauge, g_s = y_t = 1; gg: physical polarisation sums as in the exporter (calibrated against the public opposite-beam-reference values)", "point": "archived 500 GeV event, m_t = binary64(173.3) GeV", "uncertainty": "u_abs = K sum_k |f_k| sum_r |rho| (10 x alias + |A - B| + (|re| + |im|) 10^-(digits-1)) + |route A - route B| (bank allowances); values printed to 185 significant digits and u_abs to 6 significant digits (producer rounding), route_AB = |route A - route B|; numerical_zero: max(|re|, |im|) <= u_abs; u_rel = u_abs / max(|re|, |im|)", "orders": "science orders eps^-4..eps^0 in values; eps^+1 in eps1_beyond_science_orders for D1479 only (supplementary), null for D0811 (genuinely omitted); eps^-8..eps^-5 in vanishing_orders_m8_to_m5 as diagnostic numerical zeros"}')
NAME = SPEC["name"]
HERE = os.path.dirname(os.path.abspath(__file__))
FILES = ["README.md", "results.json", "identity.json", "catalogue_entries.json", "manifest.json", "verify.py", "verification_summary.json"]
PINNED = ["README.md", "results.json", "identity.json", "catalogue_entries.json", "verify.py"]
CHARTS = ["raw|mu=mt", "exp|mu=mt", "raw|mu2=1", "exp|mu2=1"]
getcontext().prec = 260


def sha(b): return hashlib.sha256(b).hexdigest()
def canon(o): return json.dumps(o, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode()
def dump(o): return (json.dumps(o, indent=1, ensure_ascii=False) + "\n").encode("utf-8")
def key(g): return g["key"]["stable_id"] + "|" + g["key"]["cell"]
def vdig(g): return sha(canon({k: g.get(k) for k in SPEC["value_fields"]}))
def J(F, n): return json.loads(F[n])


class Fail(Exception):
    pass


def need(cond, msg):
    if not cond:
        raise Fail(msg)


# ---------------------------------------------------------------- constants in decimal arithmetic
def gamma_e(prec):
    """Euler-Mascheroni constant by the Brent-McMillan algorithm (error ~ pi e^(-4n))"""
    with localcontext() as c:
        c.prec = prec + 20
        n = int(prec * 0.5757) + 10
        A = -Dm(n).ln(); B = Dm(1); U = A; V = B; k = 1; n2 = Dm(n * n)
        eps = Dm(10) ** (-(prec + 15))
        while True:
            B = B * n2 / (k * k); A = (A * n2 / k + B) / k
            U += A; V += B; k += 1
            if k > 3 * n and abs(A) < eps * abs(U) and B < eps * V:
                break
        return +(U / V)


MT = Fraction(3048725841497293, 17592186044416)
GAMMA = gamma_e(250)
LOGINV = (Dm(MT.denominator) * Dm(MT.denominator) / (Dm(MT.numerator) * Dm(MT.numerator))).ln()
SHIFT = {"raw|mu=mt": -2 * GAMMA, "exp|mu=mt": Dm(0), "raw|mu2=1": 2 * LOGINV - 2 * GAMMA, "exp|mu2=1": 2 * LOGINV}


def q3(d, mode):
    e = d.adjusted()
    return d.scaleb(-e).quantize(Dm("0.01"), rounding=mode).scaleb(e)


def sigdigits(s):
    m = s.lstrip("+-").replace("E", "e").split("e")[0]
    return len(m.replace(".", "").lstrip("0"))


def half_ulp(s):
    d = Dm(s)
    if d == 0:
        return Dm(0)
    return Dm(5).scaleb(d.adjusted() - sigdigits(s))


# ---------------------------------------------------------------- iteration helpers
def graphs(r): return r["graphs"]
def gby(r, n): return [g for g in r["graphs"] if g["display_name"] == n][0]


def all_entries(g):
    out = []
    for c in CHARTS:
        for o, e in g["values"][c].items():
            out.append((c, int(o), e, "values"))
        if g.get("eps1_beyond_science_orders"):
            out.append((c, 1, g["eps1_beyond_science_orders"][c], "eps1"))
        if g.get("vanishing_orders_m8_to_m5"):
            for o, e in g["vanishing_orders_m8_to_m5"][c].items():
                out.append((c, int(o), e, "vanishing"))
    return out


def chart_series(g, c):
    s = {}
    for chn, o, e, where in all_entries(g):
        if chn == c:
            s[o] = e
    return s


# ---------------------------------------------------------------- checks
def c_manifest(F, ctx):
    lines = F["MANIFEST.sha256"].decode().splitlines()
    pins = {}
    for ln in lines:
        h, _, n = ln.partition("  ")
        pins[n] = h
    need(sorted(pins) == sorted(FILES), "MANIFEST file list mismatch")
    for n in FILES:
        need(pins[n] == sha(F[n]), "MANIFEST digest mismatch: " + n)
    m = J(F, "manifest.json")
    for n in PINNED:
        need(m["files_sha256"].get(n) == sha(F[n]), "manifest files_sha256 mismatch: " + n)
    need(m["inputs_sha256"] == SPEC["inputs_sha256"], "manifest input pin mismatch")
    need(m["inputs_content_sha256"] == SPEC["inputs_content_sha256"], "manifest input content pin mismatch")
    need(m["base_revision"] == SPEC["base"], "manifest base revision mismatch")
    need(m["graph_values_sha256"] == SPEC["value_digests"], "manifest graph value digests mismatch")
    need(m["producer_record_sha256"] == SPEC["record_digests"], "manifest producer record digests mismatch")


def c_schema(F, ctx):
    r = J(F, "results.json"); i = J(F, "identity.json"); c = J(F, "catalogue_entries.json"); m = J(F, "manifest.json")
    for doc, kind, req in ((r, "results", SPEC["results_keys"]), (i, "identity", SPEC["identity_keys"]),
                           (c, "catalogue-entries", SPEC["catalogue_keys"]), (m, "manifest", SPEC["manifest_keys"])):
        need(doc.get("schema") == NAME + "/" + kind + "/v1", "schema string mismatch: " + kind)
        need(list(doc.keys()) == req, "key set or key order mismatch: " + kind)
        need(next(iter(doc)) == "schema" and list(doc.keys())[1] in ("package", "failed_or_unmet_first", "producer_model"), "first keys mismatch: " + kind)
    need(r["package"] == "benchmarks/" + NAME, "package path mismatch")
    for g in graphs(r):
        need(list(g.keys()) == SPEC["graph_keys"], "graph record keys mismatch: " + g["display_name"])
        need(sorted(g["values"].keys()) == sorted(CHARTS), "chart set mismatch: " + g["display_name"])
        for chn in CHARTS:
            for o, e in g["values"][chn].items():
                need(list(e.keys()) == SPEC["entry_keys"], "entry keys mismatch: %s %s %s" % (g["display_name"], chn, o))


def c_identity(F, ctx):
    r = J(F, "results.json"); i = J(F, "identity.json"); c = J(F, "catalogue_entries.json")
    need([g["display_name"] for g in graphs(r)] == SPEC["order"], "graph order mismatch")
    need([key(g) for g in graphs(r)] == SPEC["keys"], "graph key mismatch")
    for g in graphs(r):
        t = SPEC["targets"][g["display_name"]]
        for k, v in t.items():
            need(g.get(k) == v, "graph field mismatch: %s %s" % (g["display_name"], k))
        need(g["disposition"] == "release-with-label", "disposition mismatch: " + g["display_name"])
        need(g["certified_graph_orders"] == SPEC["cert_orders"][g["display_name"]], "certified orders mismatch: " + g["display_name"])
    ig = [(x["display_name"], x["stable_id"] + "|" + x["cell"]) for x in i["graphs"]]
    need(ig == list(zip(SPEC["order"], SPEC["keys"])), "identity graph list mismatch")
    for x in i["graphs"]:
        need(x["status_at_base_revision"] == "not_started", "identity status mismatch: " + x["display_name"])
    need(i["base_revision"] == SPEC["base"], "identity base revision mismatch")
    need(i["new_graph_count"] == len(SPEC["order"]), "new graph count mismatch")
    cnt = SPEC["counts"]
    need(i["dashboard_counts"] == cnt, "dashboard counts mismatch")
    b, a = cnt["before"], cnt["after"]
    need(a["total_complete"] == b["total_complete"] + len(SPEC["order"]), "count arithmetic mismatch: total")
    cells = {}
    for k in SPEC["keys"]:
        cells[k.split("|")[1]] = cells.get(k.split("|")[1], 0) + 1
    for cell, (cb, tot) in b["cells"].items():
        need(a["cells"][cell] == [cb + cells.get(cell, 0), tot], "count arithmetic mismatch: " + cell)
    snap = i["dashboard_snapshot_by_cell"]
    need(sum(v["complete"] for v in snap.values()) == b["dashboard_complete"] == i["dashboard_snapshot_total_complete"], "dashboard snapshot sum mismatch")
    need(b["total_complete"] == b["dashboard_complete"] + b["pending_moves"] == b["dashboard_complete"] + sum(x["graphs"] for x in i["pending_moves_of_previous_packages"]),
         "pending move arithmetic mismatch")
    need(sum(v["total"] for v in snap.values()) == b["total_graphs"] == a["total_graphs"], "dashboard snapshot total mismatch")
    fam = SPEC["family_census"]
    need(r["family_census"] == fam == i["family_census"], "family census mismatch")
    need(fam["public_after"] == fam["public_before_this_package"] + fam["this_package"], "family census arithmetic mismatch")
    need(fam["open_after"] == fam["dashboard_n_l0_graphs_of_family"] - fam["public_after"], "family census open mismatch")
    for k, v in SPEC["closures"].items():
        need(r.get(k) == v and i.get(k) == v, "closure record mismatch: " + k)
    dm = c["dashboard_moves"]
    need([(x["stable_id"] + "|" + x["cell"], x["display_name"], x["from"], x["to"]) for x in dm["graphs"]] ==
         [(k, n, "not_started", "complete (release with label)") for k, n in zip(SPEC["keys"], SPEC["order"])], "dashboard move list mismatch")
    need(dm["public_two_loop"] == {"complete_before": b["total_complete"], "complete_after": a["total_complete"], "total": a["total_graphs"]},
         "dashboard move totals mismatch")
    need(r["dashboard_move"] == SPEC["dashboard_move"], "results dashboard move mismatch")
    need(r["cells"] == cells, "cells count mismatch")


def c_labels(F, ctx):
    r = J(F, "results.json"); i = J(F, "identity.json"); c = J(F, "catalogue_entries.json"); s = J(F, "verification_summary.json")
    rd = F["README.md"].decode("utf-8")
    U = SPEC["unmet"]
    need(r["failed_or_unmet_first"] == U, "failed_or_unmet_first mismatch: results")
    need(i["failed_or_unmet_first"] == U, "failed_or_unmet_first mismatch: identity")
    need(c["failed_or_unmet_first"] == U, "failed_or_unmet_first mismatch: catalogue")
    need(s["failed_or_unmet_first"] == U, "failed_or_unmet_first mismatch: summary")
    p0 = rd.find("\n## failed_or_unmet_first\n")
    need(0 <= p0 < rd.find("\n## Credits"), "README failed_or_unmet_first is not first")
    for u in U:
        need(("- " + u) in rd, "README misses failed_or_unmet_first item: " + u[:40])
    need(r["standing_labels"] == SPEC["standing"] == c["disclosed_labels"] == c["labels"]["standing_labels"], "standing labels mismatch")
    for k, (idx, ph) in enumerate(SPEC["label_phrases"]):
        need(ph in SPEC["standing"][idx], "standing label phrase missing: " + ph)
    for n, lab in enumerate(SPEC["standing"]):
        need(("%d. %s" % (n + 1, lab)) in rd, "README misses standing label %d" % (n + 1))
    need(r["additional_labels_by_graph"] == SPEC["additional"] == c["labels"]["additional_labels_by_graph"], "additional labels mismatch")
    for g in graphs(r):
        n = g["display_name"]
        need(g["labels"] == SPEC["standing"], "graph standing labels mismatch: " + n)
        need(g["additional_labels"] == SPEC["additional"][n], "graph additional labels mismatch: " + n)
        need(g["certification_labels"] == SPEC["cert_labels"][n], "certification labels mismatch: " + n)
        need(g["clean_room_numerator"] == SPEC["numerator"][n], "clean-room numerator record mismatch: " + n)
        for ph in SPEC["graph_phrases"][n]:
            need(any(ph in a for a in g["additional_labels"]), "graph label phrase missing: %s %s" % (n, ph))
        for a in g["additional_labels"]:
            need(a in rd, "README misses additional label: %s %s" % (n, a[:40]))
        for a in g["certification_labels"]:
            need(a in rd, "README misses certification label: %s %s" % (n, a[:40]))
    need(r["certification_failed_or_unmet_first"] == SPEC["cert_failed"], "certification failed_or_unmet_first mismatch")
    for lst in SPEC["cert_failed"].values():
        for u in lst:
            need(("- " + u) in rd, "README misses certification item: " + u[:40])
    need(r["numerator_check_failed_or_unmet_first"] == SPEC["num_failed"], "numerator check failed_or_unmet_first mismatch")
    for lst in SPEC["num_failed"].values():
        for u in lst:
            need(("- " + u) in rd, "README misses numerator check item: " + u[:40])
    need(r["producer_disclosures"] == SPEC["producer_disclosures"], "producer disclosures mismatch")
    for lst in SPEC["producer_disclosures"].values():
        for u in lst:
            need(("- " + u) in rd, "README misses producer disclosure: " + u[:40])
    need(r["producer_provenance"] == SPEC["provenance"], "producer provenance mismatch")
    need(r["credits"] == SPEC["credits"] == c["labels"]["credits"], "credits mismatch")
    for model in ("Claude Opus 5.5", "Gemini 4 Neon"):
        need(model in rd, "README misses model credit: " + model)
    need(r["producer_model"] == "Claude Opus 5.5" and r["release_steward_model"] == "Claude Opus 5.5", "model fields mismatch")
    need(r["reviewer_models"] == SPEC["reviewer_models"], "reviewer models mismatch")
    need(r["verdict"] == SPEC["verdict"] == c["labels"]["verdict"] == s["verdict"], "verdict mismatch")
    need(r["release_authorization"] == SPEC["auth"] and SPEC["auth"] in rd, "release authorization mismatch")
    need(r["public_text_transformations"] == SPEC["transformations"], "public-text transformations mismatch")
    for t in SPEC["transformations"]:
        need(t in rd, "README misses public-text transformation: " + t[:40])
    need(r["dispositions"] == SPEC["dispositions"], "dispositions mismatch")
    need(r["master_banks"] == SPEC["master_banks"], "master bank record mismatch")
    for b in SPEC["master_banks"].values():
        need(b["shipped"] is False, "master bank marked shipped")
    need(r["label_rule"] == SPEC["label_rule"] and SPEC["label_rule"] in rd, "label rule mismatch")
    for k, v in SPEC.get("extra_results", {}).items():
        need(r.get(k) == v, "results record mismatch: " + k)


def c_findings(F, ctx):
    r = J(F, "results.json")
    f = r["findings"]
    a = f["a_inventory_scope"]
    need(a["targets"] == a["released"] == len(SPEC["order"]) and a["withheld"] == 0, "findings inventory mismatch")
    fam = SPEC["family_census"]
    need(a["family_public_before"] == fam["public_before_this_package"] and a["family_public_after"] == fam["public_after"], "findings family mismatch")
    need(f == SPEC["findings"], "findings record mismatch")
    need(r["zero_overlap"] == SPEC["overlap_record"] == J(F, "identity.json")["zero_overlap"], "zero-overlap record mismatch")
    need(SPEC["overlap_record"]["signed_matches_ge16_digits"] == 0 and SPEC["overlap_record"]["unsigned_matches_ge16_digits"] == 0,
         "overlap record reports matches")


def c_digests(F, ctx):
    r = J(F, "results.json")
    for g in graphs(r):
        need(vdig(g) == SPEC["value_digests"][key(g)], "value digest mismatch: " + g["display_name"])


def c_format(F, ctx):
    r = J(F, "results.json")
    num = re.compile(r"^-?(?:0|[1-9]\d*)(?:\.\d+)?(?:[eE][-+]?\d+)?$")
    for g in graphs(r):
        n = g["display_name"]
        lo, hi = SPEC["science_orders"]
        for chn in CHARTS:
            need(sorted(int(o) for o in g["values"][chn]) == list(range(lo, hi + 1)), "science orders mismatch: %s %s" % (n, chn))
            need(list(g["values"][chn].keys()) == [str(o) for o in range(lo, hi + 1)], "science order sequence mismatch: %s %s" % (n, chn))
        if n in SPEC["eps1"]:
            need(isinstance(g["eps1_beyond_science_orders"], dict) and sorted(g["eps1_beyond_science_orders"]) == sorted(CHARTS),
                 "eps^+1 missing: " + n)
        else:
            need(g["eps1_beyond_science_orders"] is None, "eps^+1 printed for an omitted graph: " + n)
        need(g["eps1_status"] == SPEC["eps1_status"][n], "eps^+1 status mismatch: " + n)
        if SPEC["vanishing"]:
            for chn in CHARTS:
                need(list(g["vanishing_orders_m8_to_m5"][chn].keys()) == ["-8", "-7", "-6", "-5"], "vanishing orders mismatch: %s %s" % (n, chn))
        else:
            need(g["vanishing_orders_m8_to_m5"] is None, "vanishing orders printed: " + n)
        for chn, o, e, where in all_entries(g):
            for p in ("re", "im", "u_abs"):
                need(isinstance(e[p], str) and num.match(e[p]) is not None, "non-numeric %s: %s %s %d" % (p, n, chn, o))
            need(Dm(e["u_abs"]) >= 0, "negative u_abs: %s %s %d" % (n, chn, o))
            if Dm(e["u_abs"]) != 0:
                need(sigdigits(e["u_abs"]) == SPEC["u_abs_digits"], "u_abs digits mismatch: %s %s %d" % (n, chn, o))
            for p in ("re", "im"):
                if Dm(e[p]) != 0:
                    need(sigdigits(e[p]) >= SPEC["min_value_digits"], "value digits below %d: %s %s %d %s" % (SPEC["min_value_digits"], n, chn, o, p))


def c_unc(F, ctx):
    r = J(F, "results.json")
    for g in graphs(r):
        n = g["display_name"]
        for chn, o, e, where in all_entries(g):
            re_, im_, u = Dm(e["re"]), Dm(e["im"]), Dm(e["u_abs"])
            mx = max(abs(re_), abs(im_))
            z = mx <= u
            need(e["numerical_zero"] is z, "numerical_zero flag mismatch: %s %s %d" % (n, chn, o))
            if z:
                need(e["u_rel"] is None, "u_rel printed for a numerical zero: %s %s %d" % (n, chn, o))
            else:
                ur = Dm(e["u_rel"])
                with localcontext() as cx:
                    cx.prec = 50
                    exact = u / mx
                need(abs(ur - exact) <= Dm("0.0051") * exact, "u_rel mismatch: %s %s %d" % (n, chn, o))
        for (chn, o, z) in SPEC["zero_pattern"][n]:
            ent = chart_series(g, chn)[o]
            need(ent["numerical_zero"] is z, "numerical-zero pattern mismatch: %s %s %d" % (n, chn, o))


def c_zero(F, ctx):
    r = J(F, "results.json")
    for g in graphs(r):
        n = g["display_name"]
        for chn, o, e, where in all_entries(g):
            if where == "vanishing" or o in SPEC["high_pole_orders"]:
                need(e["numerical_zero"] is True, "high pole not a numerical zero: %s %s %d" % (n, chn, o))
                need(max(abs(Dm(e["re"])), abs(Dm(e["im"]))) <= Dm(e["u_abs"]), "high pole above u_abs: %s %s %d" % (n, chn, o))


def c_const(F, ctx):
    r = J(F, "results.json")
    need(Fraction(173.3) == MT, "m_t is not binary64(173.3)")
    need(r["m_t_GeV_exact"] == "%d/%d" % (MT.numerator, MT.denominator), "m_t exact string mismatch")
    need(r["conventions"] == SPEC["conventions"], "chart conventions mismatch")
    need(r["normalisation"] == SPEC["normalisation"] and r["quantity"] == SPEC["quantity"], "quantity or normalisation mismatch")
    need(r["point"] == SPEC["point"] and r["units"] == "GeV^-2", "point or units mismatch")
    need(str(GAMMA)[:62] == "0.577215664901532860606512090082402431042159335939923598805767", "gamma_E self-test failed")
    need(r["uncertainty"] == SPEC["uncertainty"] and r["orders"] == SPEC["orders"], "uncertainty or orders text mismatch")


def transport(series, shift, n):
    """value at order n of S e^{shift eps} from the exp|mu=mt series S"""
    v = [Dm(0), Dm(0)]; scale = Dm(0); f = Dm(1); k = 0
    while (n - k) in series:
        if k:
            f = f * shift / k
        e = series[n - k]
        v[0] += f * Dm(e["re"]); v[1] += f * Dm(e["im"])
        scale += abs(f) * (max(abs(Dm(e["re"])), abs(Dm(e["im"]))) + Dm(e["u_abs"]))
        k += 1
    return v, scale


def c_transport(F, ctx):
    r = J(F, "results.json")
    tol = Dm(SPEC["transport_rel_tol"])
    for g in graphs(r):
        n = g["display_name"]
        base = chart_series(g, "exp|mu=mt")
        lowest = min(base)
        for chn in CHARTS:
            if chn == "exp|mu=mt":
                continue
            tgt = chart_series(g, chn)
            for o, e in tgt.items():
                sub = {k: v for k, v in base.items() if k <= o}
                need(lowest == min(tgt), "chart lowest order mismatch: %s %s" % (n, chn))
                v, scale = transport(sub, SHIFT[chn], o)
                for p, val in (("re", v[0]), ("im", v[1])):
                    d = abs(val - Dm(e[p]))
                    need(d <= tol * (scale + abs(Dm(e[p]))), "chart transport violation: %s %s %d %s" % (n, chn, o, p))


def c_rounding(F, ctx):
    r = J(F, "results.json")
    rule = SPEC["rounding"]
    if rule["mode"] == "verbatim":
        for g in graphs(r):
            for chn, o, e, where in all_entries(g):
                need(set(e.keys()) == set(SPEC["entry_keys"]), "entry keys mismatch (verbatim rule)")
        need(r["u_abs_rounding"] == rule["record"], "u_abs rounding record mismatch")
        return
    need(r["u_abs_rounding"] == rule["record"], "u_abs rounding record mismatch")
    for g in graphs(r):
        n = g["display_name"]
        short = 0; mx = Dm(0)
        for chn, o, e, where in all_entries(g):
            ex = Dm(e["u_abs_exact_45d"]); pub = Dm(e["u_abs"]); prod = Dm(e["u_abs_producer"])
            need(sigdigits(e["u_abs_exact_45d"]) >= 40, "exact u_abs digits too few: %s %s %d" % (n, chn, o))
            need(pub == q3(ex, ROUND_CEILING), "published u_abs is not the outward ceiling of the exact u_abs: %s %s %d" % (n, chn, o))
            need(pub >= ex, "published u_abs below the exact propagated u_abs: %s %s %d" % (n, chn, o))
            need(prod == q3(ex, ROUND_HALF_EVEN), "producer u_abs is not the round-to-nearest of the exact u_abs: %s %s %d" % (n, chn, o))
            if prod < ex:
                short += 1; mx = max(mx, (ex - prod) / ex)
            hu = max(half_ulp(e["re"]), half_ulp(e["im"]))
            need(Dm(e["half_ulp_print"]) == q3(hu, ROUND_CEILING), "half-ULP print bound mismatch: %s %s %d" % (n, chn, o))
        exp = rule["producer_shortfalls"][n]
        need(short == exp["entries"], "producer shortfall count mismatch: %s" % n)
        need(abs(float(mx) - exp["max_rel"]) < 5e-7, "producer max shortfall mismatch: %s" % n)


def c_exceptions(F, ctx):
    i = J(F, "identity.json")
    oe = i["overlap_exceptions"]
    need(oe["records"] == SPEC["exception_records"], "overlap exception records mismatch")
    need(sha(canon(oe["records"])) == SPEC["exception_sha"], "overlap exception registry digest mismatch")
    need(oe["results_sha256"] == sha(F["results.json"]), "overlap registry results pin mismatch")
    co = i["explained_coincidences_below_16_digits"]
    need(co == SPEC["coincidences"], "explained coincidence registry mismatch")
    r = J(F, "results.json")
    for x in co:
        g = gby(r, x["graph"])
        for tag in x["tags"]:
            chn, o, p = tag.split("|")[1:]
            v = Dm(g["values"][chn][o][p]); w = Dm(x["other_value"])
            with localcontext() as cx:
                cx.prec = 40
                dig = float(-((abs(v - w) / abs(w)).log10()))
            need(abs(dig - x["digits"]) < 0.01, "coincidence digits mismatch: " + tag)
            need(dig < 16, "coincidence reaches 16 digits: " + tag)
        need(x["other_orders_distinct"] is True, "coincidence other orders not distinct: " + x["graph"])


# ---------------------------------------------------------------- repository guard
NUMTOK = re.compile(rb"[-+]?\d[\d.]{15,}(?:[eE][-+]?\d{1,4})?")


def normtok(t):
    neg = t.startswith("-"); t = t.lstrip("+-")
    m, _, ex = t.replace("E", "e").partition("e")
    if m.count(".") > 1:
        return None
    ip, _, fp = m.partition(".")
    d = ip + fp; st = d.lstrip("0")
    if not st:
        return None
    return neg, st, len(ip) - 1 - (len(d) - len(st)) + int(ex or 0)


def components(r):
    out = {}
    for g in graphs(r):
        for chn, o, e, where in all_entries(g):
            for p in ("re", "im"):
                if Dm(e[p]) != 0 and sigdigits(e[p]) >= 17:
                    n = normtok(e[p])
                    out.setdefault((n[2], n[1][:17]), []).append("%s|%s|%d|%s" % (g["display_name"], chn, o, p))
    return out


def is_table(rel):
    b = os.path.basename(rel)
    return rel.startswith("benchmarks/") and b in ("results.json", "results.json.gz", "release-table.json", "release-table.json.gz")


def keyed_records(o, keys, out):
    if isinstance(o, dict):
        k = o.get("key"); sid = o.get("stable_id"); cell = o.get("cell")
        if isinstance(k, dict):
            sid = sid or k.get("stable_id"); cell = cell or k.get("cell")
        if sid and cell and (sid + "|" + cell) in keys and any(k in o for k in ("values", "value", "results", "eps_orders", "charts")):
            out.append(sid + "|" + cell)
        for v in o.values():
            keyed_records(v, keys, out)
    elif isinstance(o, list):
        for v in o:
            keyed_records(v, keys, out)


def scan_table(rel, b, comps, keys, sids):
    errs = []
    if rel.endswith(".gz"):
        b = gzip.decompress(b)
    try:
        doc = json.loads(b)
    except Exception:
        return ["unreadable table: " + rel]
    hits = []
    keyed_records(doc, set(keys), hits)
    for h in hits:
        errs.append("value-bearing record under a key of this package: %s in %s" % (h, rel))
    cites = (b"benchmarks/" + NAME.encode()) in b or any(s.encode() in b for s in sids)
    if not cites:
        for m in NUMTOK.finditer(b):
            n = normtok(m.group().decode("ascii"))
            if n and len(n[1]) >= 17 and (n[2], n[1][:17]) in comps:
                errs.append("value of this package printed to more than 16 digits in an uncited table: %s (%s)" % (rel, comps[(n[2], n[1][:17])][0]))
                break
    return errs


def repo_tables():
    pkgdir = os.path.dirname(HERE)
    root = os.path.dirname(pkgdir)
    if os.path.basename(pkgdir) != "benchmarks" or not os.path.isdir(os.path.join(root, "dashboard")):
        return None
    out = {}
    for d in sorted(os.listdir(pkgdir)):
        if d == NAME:
            continue
        full = os.path.join(pkgdir, d)
        for dp, dn, fn in os.walk(full):
            dn.sort()
            for f in sorted(fn):
                rel = os.path.relpath(os.path.join(dp, f), root).replace(os.sep, "/")
                if is_table(rel):
                    out[rel] = os.path.join(dp, f)
    return out


def c_guard(F, ctx):
    r = J(F, "results.json")
    comps = components(r)
    sids = [k.split("|")[0] for k in SPEC["keys"]]
    errs = []
    # self-test: a later table citing this package with its values keeps the guard green; an uncited copy is caught
    any_val = [e for g in graphs(r) for chn, o, e, w in all_entries(g) if Dm(e["re"]) != 0 and sigdigits(e["re"]) >= 17][0]["re"]
    cite = json.dumps({"source": "benchmarks/" + NAME, "copied": [any_val]}).encode()
    need(scan_table("benchmarks/x/results.json", cite, comps, SPEC["keys"], sids) == [], "guard self-test: citing table flagged")
    unc = json.dumps({"copied": [any_val]}).encode()
    need(scan_table("benchmarks/x/results.json", unc, comps, SPEC["keys"], sids) != [], "guard self-test: uncited copy not flagged")
    for rel, b in sorted((ctx.get("extra") or {}).items()):
        errs += scan_table(rel, b, comps, SPEC["keys"], sids)
    if not ctx.get("control"):
        tabs = repo_tables()
        ctx["guard_mode"] = "package only (no repository checkout)" if tabs is None else "repository checkout: %d value tables" % len(tabs)
        for rel, p in sorted((tabs or {}).items()):
            errs += scan_table(rel, open(p, "rb").read(), comps, SPEC["keys"], sids)
    need(not errs, "; ".join(errs[:3]))


# ---------------------------------------------------------------- hygiene
def _j(*p): return "".join(p)


FORBID_SUB = [chr(64), _j("/sha", "red/"), _j("/ho", "me/"), _j("live", "red"), _j("nat", "ive"), _j("par", "ent"),
              _j("co-auth", "ored-by"), _j("http", "://"), _j("https", "://"), _j("tok", "en="), _j("api", "_key")]
FORBID_CASE = [_j("H", "V")]
FORBID_RE = [re.compile(_j(r"(?<![A-Za-z0-9_])(?:W|W1|W2|OUT|PROD|P)", "/")),
             re.compile(_j(r"\b(?:op\d+(?:-v\d+)?|Rev\d+|P\d|[a-z]+", r"-v\d{2})\b")),
             re.compile(_j(r"\bS", r"lot\b"))]


def c_hygiene(F, ctx):
    for n in FILES:
        if n == "MANIFEST.sha256":
            continue
        t = F[n].decode("utf-8")
        tl = t.lower()
        for s in FORBID_SUB:
            need(s.lower() not in tl, "forbidden text in %s (%s)" % (n, s[:3] + "..."))
        for s in FORBID_CASE:
            need(s not in t, "forbidden uppercase tag in " + n)
        for rx in FORBID_RE:
            m = rx.search(t)
            need(m is None, "workspace alias or worker tag in %s (%s)" % (n, m.group()[:2] + "..." if m else ""))


def c_summary(F, ctx):
    s = J(F, "verification_summary.json")
    need(s["schema"] == NAME + "/verification-summary/v1", "summary schema mismatch")
    need([c["name"] for c in s["checks"]] == [n for n, _ in CHECKS], "summary check list mismatch")
    need(all(c["result"] == "pass" for c in s["checks"]), "summary records a failing check")
    need([x["mode"] for x in s["negative_controls"]] == [m for m, _, _, _ in NC], "summary control list mismatch")
    need(all(x["detected"] for x in s["negative_controls"]), "summary records an undetected control")
    need(s["negative_controls_detected"] == [len(NC), len(NC)], "summary control count mismatch")
    for n in PINNED + ["manifest.json"]:
        need(s["files_sha256"].get(n) == sha(F[n]), "summary file digest mismatch: " + n)


CHECKS = [("manifest_and_pins", c_manifest), ("schema", c_schema), ("identity_and_counts", c_identity),
          ("labels_and_disclosures", c_labels), ("findings", c_findings), ("value_digests", c_digests),
          ("value_format", c_format), ("uncertainty_flags", c_unc), ("zero_floors_and_high_poles", c_zero),
          ("constants", c_const), ("chart_transport", c_transport), ("u_abs_rounding", c_rounding),
          ("overlap_registry", c_exceptions), ("repository_guard", c_guard), ("hygiene", c_hygiene),
          ("summary_consistency", c_summary)]


def run_checks(F, extra=None, control=False, verbose=False):
    ctx = {"extra": extra, "control": control}
    res = []
    for n, fn in CHECKS:
        try:
            fn(F, ctx); msg = None
        except Fail as e:
            msg = str(e)
        except Exception as e:  # malformed input is a failure, never a crash
            msg = "error: %s: %s" % (type(e).__name__, e)
        res.append((n, msg))
        if verbose:
            print("%-28s %s" % (n, "pass" if msg is None else "FAIL: " + msg))
    if verbose and "guard_mode" in ctx:
        print("repository guard mode:", ctx["guard_mode"])
    return res


def load_files():
    F = {}
    for n in FILES + ["MANIFEST.sha256"]:
        F[n] = open(os.path.join(HERE, n), "rb").read()
    return F


# ---------------------------------------------------------------- negative controls
def repin(F):
    m = json.loads(F["manifest.json"])
    for n in PINNED:
        m["files_sha256"][n] = sha(F[n])
    F["manifest.json"] = dump(m)
    F["MANIFEST.sha256"] = "".join("%s  %s\n" % (sha(F[n]), n) for n in FILES).encode()
    return F


def ed(F, name, fn, pin=True):
    d = json.loads(F[name]); fn(d); F[name] = dump(d)
    if name == "results.json":
        i = json.loads(F["identity.json"]); i["overlap_exceptions"]["results_sha256"] = sha(F["results.json"]); F["identity.json"] = dump(i)
    return repin(F) if pin else F


def ed_text(F, name, old, new, pin=True):
    t = F[name].decode("utf-8")
    assert old in t, (name, old)
    F[name] = t.replace(old, new, 1).encode("utf-8")
    return repin(F) if pin else F


def resign_values(F):
    r = json.loads(F["results.json"])
    for g in graphs(r):
        SPEC["value_digests"][key(g)] = vdig(g)
    m = json.loads(F["manifest.json"]); m["graph_values_sha256"] = dict(SPEC["value_digests"]); F["manifest.json"] = dump(m)
    return repin(F)


def bump(s, k=1):
    """change the k-th last mantissa digit of a decimal string"""
    neg = s.startswith("-"); t = s.lstrip("-")
    m, sep, ex = t.replace("E", "e").partition("e")
    idx = [i for i, ch in enumerate(m) if ch.isdigit()][-k]
    m = m[:idx] + str((int(m[idx]) + 5) % 10) + m[idx + 1:]
    return ("-" if neg else "") + m + (sep + ex if sep else "")


def first_nonzero(r, n=None, where=("values",)):
    for g in graphs(r):
        if n and g["display_name"] != n:
            continue
        for chn, o, e, w in all_entries(g):
            if w in where and not e["numerical_zero"]:
                return g, chn, o, e
    raise AssertionError("no nonzero entry")


NC = []


def reg(mode, desc, predicted, fn, extra=None):
    NC.append((mode, desc, predicted, (fn, extra)))


G0 = SPEC["order"][0]; G1 = SPEC["order"][-1]


def _val_edit(F, how):
    def f(r):
        g, chn, o, e = first_nonzero(r)
        how(g, chn, o, e)
    return ed(F, "results.json", f)


reg("manifest_tamper", "README.md changed without re-pinning", "manifest_and_pins:MANIFEST digest mismatch: README.md",
    lambda F: ed_text(F, "README.md", "## Credits", "## Credits ", pin=False))
reg("manifest_file_pin_tamper", "manifest files_sha256 of results.json zeroed, MANIFEST re-pinned", "manifest_and_pins:manifest files_sha256 mismatch: results.json",
    lambda F: (lambda m: (m["files_sha256"].__setitem__("results.json", "0" * 64), F.__setitem__("manifest.json", dump(m)),
                          F.__setitem__("MANIFEST.sha256", "".join("%s  %s\n" % (sha(F[n]), n) for n in FILES).encode()), F)[-1])(json.loads(F["manifest.json"])))
reg("input_pin_tamper", "one producer input pin changed in manifest.json, re-pinned", "manifest_and_pins:manifest input pin mismatch",
    lambda F: (lambda m: (m["inputs_sha256"].__setitem__(list(m["inputs_sha256"])[0], "f" * 64), F.__setitem__("manifest.json", dump(m)),
                          F.__setitem__("MANIFEST.sha256", "".join("%s  %s\n" % (sha(F[n]), n) for n in FILES).encode()), F)[-1])(json.loads(F["manifest.json"])))
reg("base_revision_tamper", "identity base revision changed, re-pinned", "identity_and_counts:identity base revision mismatch",
    lambda F: ed(F, "identity.json", lambda d: d.__setitem__("base_revision", "0" * 40)))
reg("value_digit_flip", "last digit of a nonzero science Re changed, re-pinned", "value_digests:value digest mismatch",
    lambda F: _val_edit(F, lambda g, chn, o, e: e.__setitem__("re", bump(e["re"]))))
reg("value_digit_flip_mid", "16th significant digit of a nonzero science Im changed, re-pinned", "value_digests:value digest mismatch",
    lambda F: _val_edit(F, lambda g, chn, o, e: e.__setitem__("im", bump(e["im"], sigdigits(e["im"]) - 15))))
reg("value_sign_flip", "sign of a nonzero science Re flipped, re-pinned", "value_digests:value digest mismatch",
    lambda F: _val_edit(F, lambda g, chn, o, e: e.__setitem__("re", e["re"][1:] if e["re"].startswith("-") else "-" + e["re"])))
reg("schema_string_tamper", "results schema string changed, re-pinned", "schema:schema string mismatch: results",
    lambda F: ed(F, "results.json", lambda d: d.__setitem__("schema", NAME + "/results/v2")))
reg("schema_key_drop", "results.json loses its standing_labels key, re-pinned", "schema:key set or key order mismatch: results",
    lambda F: ed(F, "results.json", lambda d: d.pop("standing_labels")))
reg("entry_key_drop", "one value entry loses u_rel, re-pinned", "schema:entry keys mismatch",
    lambda F: _val_edit(F, lambda g, chn, o, e: e.pop("u_rel")))
reg("graph_order_swap", "graph records reordered, re-pinned", "identity_and_counts:graph order mismatch",
    lambda F: ed(F, "results.json", lambda d: d["graphs"].reverse()))
reg("stable_id_tamper", "stable id of the first graph changed, re-pinned", "identity_and_counts:graph key mismatch",
    lambda F: ed(F, "results.json", lambda d: d["graphs"][0]["key"].__setitem__("stable_id", "0" * 32)))
reg("cell_tamper", "cell of the last graph changed, re-pinned", "identity_and_counts:graph key mismatch",
    lambda F: ed(F, "results.json", lambda d: d["graphs"][-1]["key"].__setitem__("cell", "gg-two_loop_born-1")))
reg("mask_tamper", "top mask of the first graph changed, re-pinned", "identity_and_counts:graph field mismatch: %s top_mask" % G0,
    lambda F: ed(F, "results.json", lambda d: d["graphs"][0].__setitem__("top_mask", 255)))
reg("chart_tamper", "integral chart of the last graph changed, re-pinned", "identity_and_counts:graph field mismatch: %s integral_chart" % G1,
    lambda F: ed(F, "results.json", lambda d: d["graphs"][-1].__setitem__("integral_chart", "FamBeam")))
reg("disposition_tamper", "first graph marked release, re-pinned", "identity_and_counts:disposition mismatch: " + G0,
    lambda F: ed(F, "results.json", lambda d: d["graphs"][0].__setitem__("disposition", "release")))
reg("count_after_tamper", "dashboard after-count off by one, re-pinned", "identity_and_counts:dashboard counts mismatch",
    lambda F: ed(F, "identity.json", lambda d: d["dashboard_counts"]["after"].__setitem__("total_complete", d["dashboard_counts"]["after"]["total_complete"] + 1)))
reg("snapshot_tamper", "dashboard snapshot of one cell off by one, re-pinned", "identity_and_counts:dashboard snapshot sum mismatch",
    lambda F: ed(F, "identity.json", lambda d: d["dashboard_snapshot_by_cell"][list(d["dashboard_snapshot_by_cell"])[0]].__setitem__("complete", -1)))
reg("family_census_tamper", "family public_after off by one in results, re-pinned", "identity_and_counts:family census mismatch",
    lambda F: ed(F, "results.json", lambda d: d["family_census"].__setitem__("public_after", d["family_census"]["public_after"] + 1)))
reg("closure_tamper", "closure record edited in identity, re-pinned", "identity_and_counts:closure record mismatch",
    lambda F: ed(F, "identity.json", lambda d: d[list(SPEC["closures"])[0]].__setitem__("note", "edited")))
reg("dashboard_move_tamper", "catalogue dashboard move target changed, re-pinned", "identity_and_counts:dashboard move list mismatch",
    lambda F: ed(F, "catalogue_entries.json", lambda d: d["dashboard_moves"]["graphs"][0].__setitem__("to", "complete")))
reg("unmet_drop_results", "first failed_or_unmet_first item dropped from results, re-pinned", "labels_and_disclosures:failed_or_unmet_first mismatch: results",
    lambda F: ed(F, "results.json", lambda d: d["failed_or_unmet_first"].pop(0)))
reg("unmet_drop_catalogue", "last failed_or_unmet_first item dropped from the catalogue, re-pinned", "labels_and_disclosures:failed_or_unmet_first mismatch: catalogue",
    lambda F: ed(F, "catalogue_entries.json", lambda d: d["failed_or_unmet_first"].pop()))
reg("readme_unmet_missing", "one failed_or_unmet_first item removed from README, re-pinned", "labels_and_disclosures:README misses failed_or_unmet_first item",
    lambda F: ed_text(F, "README.md", "- " + SPEC["unmet"][1], "- (removed)"))
reg("readme_order", "failed_or_unmet_first section moved after the credits, re-pinned", "labels_and_disclosures:README failed_or_unmet_first is not first",
    lambda F: ed_text(F, "README.md", "\n## failed_or_unmet_first\n", "\n## failed_or_unmet_first_moved\n"))
reg("standing_label_drop", "one standing label dropped from a graph record, re-pinned", "labels_and_disclosures:graph standing labels mismatch",
    lambda F: ed(F, "results.json", lambda d: d["graphs"][0]["labels"].pop(2)))
reg("standing_label_edit", "standing label text edited in results and catalogue, re-pinned", "labels_and_disclosures:standing labels mismatch",
    lambda F: ed(F, "results.json", lambda d: d["standing_labels"].__setitem__(0, d["standing_labels"][0] + " (edited)")))
reg("additional_label_drop", "one additional label dropped from the last graph, re-pinned", "labels_and_disclosures:graph additional labels mismatch: " + G1,
    lambda F: ed(F, "results.json", lambda d: d["graphs"][-1]["additional_labels"].pop(0)))
reg("cert_label_drop", "one certification label dropped from the first graph, re-pinned", "labels_and_disclosures:certification labels mismatch: " + G0,
    lambda F: ed(F, "results.json", lambda d: d["graphs"][0]["certification_labels"].pop(0)))
reg("numerator_record_tamper", "clean-room numerator status of the first graph changed, re-pinned", "labels_and_disclosures:clean-room numerator record mismatch: " + G0,
    lambda F: ed(F, "results.json", lambda d: d["graphs"][0]["clean_room_numerator"].__setitem__("status", "pass")))
reg("cert_failed_edit", "a certification failed_or_unmet_first item edited, re-pinned", "labels_and_disclosures:certification failed_or_unmet_first mismatch",
    lambda F: ed(F, "results.json", lambda d: (lambda L: L.__setitem__(0, L[0] + " x"))(list(d["certification_failed_or_unmet_first"].values())[0])))
reg("producer_disclosure_drop", "one producer disclosure dropped, re-pinned", "labels_and_disclosures:producer disclosures mismatch",
    lambda F: ed(F, "results.json", lambda d: list(d["producer_disclosures"].values())[0].pop()))
reg("credits_tamper", "producer credit changed, re-pinned", "labels_and_disclosures:credits mismatch",
    lambda F: ed(F, "results.json", lambda d: d["credits"].__setitem__("producer", "unknown")))
reg("verdict_tamper", "verdict changed in results, re-pinned", "labels_and_disclosures:verdict mismatch",
    lambda F: ed(F, "results.json", lambda d: d.__setitem__("verdict", "release")))
reg("bank_shipped", "master bank marked shipped, re-pinned", "labels_and_disclosures:master bank record mismatch",
    lambda F: ed(F, "results.json", lambda d: list(d["master_banks"].values())[0].__setitem__("shipped", True)))
reg("findings_tamper", "findings withheld count changed, re-pinned", "findings:findings inventory mismatch",
    lambda F: ed(F, "results.json", lambda d: d["findings"]["a_inventory_scope"].__setitem__("withheld", 1)))
reg("overlap_record_tamper", "zero-overlap record reports one signed match, re-pinned", "findings:zero-overlap record mismatch",
    lambda F: ed(F, "results.json", lambda d: d["zero_overlap"].__setitem__("signed_matches_ge16_digits", 1)))
reg("value_digest_pin_tamper", "manifest graph value digest of the first graph zeroed, re-pinned", "manifest_and_pins:manifest graph value digests mismatch",
    lambda F: (lambda m: (m["graph_values_sha256"].__setitem__(SPEC["keys"][0], "0" * 64), F.__setitem__("manifest.json", dump(m)),
                          F.__setitem__("MANIFEST.sha256", "".join("%s  %s\n" % (sha(F[n]), n) for n in FILES).encode()), F)[-1])(json.loads(F["manifest.json"])))
reg("order_missing", "science order eps^-2 dropped from one chart, value digests re-signed", "value_format:science orders mismatch",
    lambda F: resign_values(ed(F, "results.json", lambda d: d["graphs"][0]["values"]["raw|mu2=1"].pop("-2"))))
reg("non_numeric_value", "a value replaced by text, value digests re-signed", "value_format:non-numeric re",
    lambda F: resign_values(_val_edit(F, lambda g, chn, o, e: e.__setitem__("re", "n/a"))))
reg("value_truncated", "a nonzero value truncated to 12 digits, value digests re-signed", "value_format:value digits below",
    lambda F: resign_values(_val_edit(F, lambda g, chn, o, e: e.__setitem__("re", ("-" if e["re"].startswith("-") else "") + "%.11e" % abs(float(e["re"]))))))
reg("zero_flag_flip", "numerical_zero flag of a nonzero entry flipped, value digests re-signed", "uncertainty_flags:numerical_zero flag mismatch",
    lambda F: resign_values(_val_edit(F, lambda g, chn, o, e: e.__setitem__("numerical_zero", True))))
reg("u_rel_tamper", "u_rel of a nonzero entry multiplied by 3, value digests re-signed", "uncertainty_flags:u_rel mismatch",
    lambda F: resign_values(_val_edit(F, lambda g, chn, o, e: e.__setitem__("u_rel", "%.3e" % (3 * float(e["u_rel"]))))))
reg("transport_break", "raw|mu2=1 eps^0 Re of the last graph shifted in its 30th digit, value digests re-signed", "chart_transport:chart transport violation: %s raw|mu2=1 0 re" % G1,
    lambda F: resign_values(ed(F, "results.json", lambda d: d["graphs"][-1]["values"]["raw|mu2=1"]["0"].__setitem__("re", bump(d["graphs"][-1]["values"]["raw|mu2=1"]["0"]["re"], sigdigits(d["graphs"][-1]["values"]["raw|mu2=1"]["0"]["re"]) - 29)))))
reg("m_t_tamper", "m_t exact string changed, re-pinned", "constants:m_t exact string mismatch",
    lambda F: ed(F, "results.json", lambda d: d.__setitem__("m_t_GeV_exact", "1733/10")))
reg("conventions_tamper", "exp|mu2=1 convention changed, re-pinned", "constants:chart conventions mismatch",
    lambda F: ed(F, "results.json", lambda d: d["conventions"].__setitem__("exp|mu2=1", "S e^{L eps}")))
reg("exception_injected", "one overlap exception record injected into identity.json, re-pinned", "overlap_registry:overlap exception records mismatch",
    lambda F: ed(F, "identity.json", lambda d: d["overlap_exceptions"]["records"].append({"file": "x", "tag": "y"})))
reg("registry_results_pin", "overlap registry results pin zeroed, re-pinned", "overlap_registry:overlap registry results pin mismatch",
    lambda F: repin((lambda i: (i["overlap_exceptions"].__setitem__("results_sha256", "0" * 64), F.__setitem__("identity.json", dump(i)), F)[-1])(json.loads(F["identity.json"]))))
reg("guard_value_bearing_key", "virtual later table carries values under a key of this package", "repository_guard:value-bearing record under a key of this package",
    lambda F: F, extra=lambda F: {"benchmarks/zz-later/results.json": json.dumps({"graphs": [{"key": {"stable_id": SPEC["keys"][0].split("|")[0], "cell": SPEC["keys"][0].split("|")[1]}, "values": {"x": 1}}]}).encode()})
reg("guard_uncited_copy", "virtual later table prints a value of this package to 17+ digits without citation", "repository_guard:value of this package printed to more than 16 digits in an uncited table",
    lambda F: F, extra=lambda F: {"benchmarks/zz-later/results.json.gz": gzip.compress(json.dumps({"v": [first_nonzero(json.loads(F["results.json"]))[3]["re"]]}).encode())})
reg("hygiene_at", "an at-sign added to README, re-pinned", "hygiene:forbidden text in README.md",
    lambda F: ed_text(F, "README.md", "## Credits", "## Credits\n\ncontact " + chr(64) + "x"))
reg("hygiene_path", "a private absolute path added to results, re-pinned", "hygiene:forbidden text in results.json",
    lambda F: ed(F, "results.json", lambda d: d.__setitem__("scope_note", d["scope_note"] + " " + _j("/ho", "me/") + "x")))
reg("hygiene_trailer", "a co-author trailer added to the catalogue, re-pinned", "hygiene:forbidden text in catalogue_entries.json",
    lambda F: ed(F, "catalogue_entries.json", lambda d: d.__setitem__("note", d["note"] + " " + _j("Co-Auth", "ored-By") + ": x")))
reg("hygiene_alias", "a workspace alias added to README, re-pinned", "hygiene:workspace alias or worker tag in README.md",
    lambda F: ed_text(F, "README.md", "## Credits", "## Credits\n\nsee " + _j("PR", "OD/") + "bin"))
reg("hygiene_tag", "a worker tag added to identity, re-pinned", "hygiene:workspace alias or worker tag in identity.json",
    lambda F: ed(F, "identity.json", lambda d: d.__setitem__("key", d["key"] + " " + _j("op", "4-v24"))))
reg("hygiene_word", "a forbidden word added to README, re-pinned", "hygiene:forbidden text in README.md",
    lambda F: ed_text(F, "README.md", "## Credits", "## Credits\n\n" + _j("trans", "par", "ent")))
reg("summary_check_tamper", "summary check list truncated, re-pinned", "summary_consistency:summary check list mismatch",
    lambda F: (lambda s: (s["checks"].pop(), F.__setitem__("verification_summary.json", dump(s)), repin(F))[-1])(json.loads(F["verification_summary.json"])))
reg("summary_digest_tamper", "summary results digest zeroed, re-pinned", "summary_consistency:summary file digest mismatch: results.json",
    lambda F: (lambda s: (s["files_sha256"].__setitem__("results.json", "0" * 64), F.__setitem__("verification_summary.json", dump(s)), repin(F))[-1])(json.loads(F["verification_summary.json"])))

def register_specific():
    if SPEC["eps1"] != SPEC["order"]:
        omitted = [n for n in SPEC["order"] if n not in SPEC["eps1"]][0]
        reg("eps1_for_omitted", "eps^+1 printed for %s, value digests re-signed" % omitted, "value_format:eps^+1 printed for an omitted graph: " + omitted,
            lambda F: resign_values(ed(F, "results.json", lambda d: gby(d, omitted).__setitem__("eps1_beyond_science_orders", {c: gby(d, omitted)["values"][c]["0"] for c in CHARTS}))))
    if SPEC["eps1"]:
        g1 = SPEC["eps1"][0]
        reg("eps1_dropped", "eps^+1 removed from %s, value digests re-signed" % g1, "value_format:eps^+1 missing: " + g1,
            lambda F: resign_values(ed(F, "results.json", lambda d: gby(d, g1).__setitem__("eps1_beyond_science_orders", None))))
    if SPEC["vanishing"]:
        reg("vanishing_nonzero", "eps^-6 Re of the first graph raised above u_abs, value digests re-signed", "zero_floors_and_high_poles:high pole",
            lambda F: resign_values(ed(F, "results.json", lambda d: (lambda e: (e.__setitem__("re", "1.0e-40"), e.__setitem__("numerical_zero", True)))(d["graphs"][0]["vanishing_orders_m8_to_m5"]["exp|mu=mt"]["-6"]))))
    else:
        reg("high_pole_nonzero", "eps^-4 Re of the first graph raised above u_abs, value digests re-signed", "zero_floors_and_high_poles:high pole",
            lambda F: resign_values(ed(F, "results.json", lambda d: (lambda e: (e.__setitem__("re", "1.0e-60"), e.__setitem__("numerical_zero", True)))(d["graphs"][0]["values"]["exp|mu=mt"]["-4"]))))
    if SPEC["rounding"]["mode"] == "outward_ceiling":
        reg("u_abs_round_to_nearest", "published u_abs replaced by the producer's round-to-nearest value everywhere, value digests re-signed",
            "u_abs_rounding:published u_abs is not the outward ceiling",
            lambda F: resign_values(ed(F, "results.json", lambda d: [e.__setitem__("u_abs", e["u_abs_producer"]) for g in d["graphs"] for c, o, e, w in all_entries(g)])))
        reg("u_abs_over_ceiling", "one published u_abs raised by one unit in the third digit, value digests re-signed", "u_abs_rounding:published u_abs is not the outward ceiling",
            lambda F: resign_values(_val_edit(F, lambda g, chn, o, e: e.__setitem__("u_abs", "%.2E" % (Dm(e["u_abs"]) + Dm(1).scaleb(Dm(e["u_abs"]).adjusted() - 2))))))
        reg("u_abs_exact_tamper", "one exact u_abs lowered by 1%, value digests re-signed", "u_abs_rounding:",
            lambda F: resign_values(_val_edit(F, lambda g, chn, o, e: e.__setitem__("u_abs_exact_45d", "%.44E" % (Dm(e["u_abs_exact_45d"]) * Dm("0.99"))))))
        reg("producer_rounding_tamper", "one producer u_abs replaced by its ceiling, value digests re-signed", "u_abs_rounding:producer u_abs is not the round-to-nearest",
            lambda F: resign_values(ed(F, "results.json", lambda d: [e.__setitem__("u_abs_producer", e["u_abs"]) for g in d["graphs"][:1] for c, o, e, w in all_entries(g) if e["u_abs"] != e["u_abs_producer"]][:1] and None)))
        reg("half_ulp_tamper", "one half-ULP print bound changed, value digests re-signed", "u_abs_rounding:half-ULP print bound mismatch",
            lambda F: resign_values(_val_edit(F, lambda g, chn, o, e: e.__setitem__("half_ulp_print", "%.2E" % (Dm(e["half_ulp_print"]) * 10)))))
    if SPEC["coincidences"]:
        reg("coincidence_digits_tamper", "explained-coincidence digit count edited in identity, re-pinned", "overlap_registry:explained coincidence registry mismatch",
            lambda F: ed(F, "identity.json", lambda d: d["explained_coincidences_below_16_digits"][0].__setitem__("digits", 16.2)))
        reg("coincidence_value_shift", "explained-coincidence eps^-2 Re of %s moved to agree beyond 16 digits, value digests re-signed" % SPEC["coincidences"][0]["graph"],
            "overlap_registry:coincidence",
            lambda F: resign_values(ed(F, "results.json", lambda d: [gby(d, SPEC["coincidences"][0]["graph"])["values"][t.split("|")[1]][t.split("|")[2]].__setitem__("re", "%.40E" % Dm(SPEC["coincidences"][0]["other_value"])) for t in SPEC["coincidences"][0]["tags"]])))


register_specific()


def run_control(base, mode, desc, predicted, fnx):
    fn, extra = fnx
    saved = copy.deepcopy(SPEC["value_digests"])
    try:
        F = fn(dict(base))
        ex = extra(F) if extra else None
        res = run_checks(F, extra=ex, control=True)
    finally:
        SPEC["value_digests"].clear(); SPEC["value_digests"].update(saved)
    fails = ["%s:%s" % (n, m) for n, m in res if m]
    ok = any(f.startswith(predicted) for f in fails)
    return ok, [n for n, m in res if m], fails


def summary(base, ncs, res):
    return {
        "schema": NAME + "/verification-summary/v1",
        "package": "benchmarks/" + NAME,
        "failed_or_unmet_first": SPEC["unmet"],
        "verifier": "verify.py (Python 3 standard library only, offline, writes nothing unless --write-summary)",
        "producer_model": "Claude Opus 5.5",
        "reviewer_models": SPEC["reviewer_models"],
        "verdict": SPEC["verdict"],
        "repository_guard": "value-bearing benchmark result tables only (results.json, release-table.json, gzip forms); metadata citations are information only; built-in self-test",
        "checks": [{"name": n, "result": "pass" if m is None else "fail"} for n, m in res],
        "negative_controls_detected": [sum(1 for x in ncs if x["detected"]), len(ncs)],
        "negative_controls": ncs,
        "files_sha256": {n: sha(base[n]) for n in PINNED + ["manifest.json"]},
    }


def main(argv):
    base = load_files() if "--write-summary" not in argv else None
    if "--list" in argv:
        for m, d, p, _ in NC:
            print(m, "-", d, "| predicted:", p)
        return 0
    if "--write-summary" in argv:
        base = {}
        for n in FILES:
            if n != "verification_summary.json":
                base[n] = open(os.path.join(HERE, n), "rb").read()
        res = [(n, None) for n, _ in CHECKS]
        ncs = [{"mode": m, "mutation": d, "predicted": p, "detected": True, "caught_by": []} for m, d, p, _ in NC]
        for rnd in range(4):
            base["verification_summary.json"] = dump(summary(base, ncs, res))
            base["MANIFEST.sha256"] = "".join("%s  %s\n" % (sha(base[n]), n) for n in FILES).encode()
            res = run_checks(base)
            if any(m for _, m in res):
                print("not writing: checks failed", [(n, m) for n, m in res if m]); return 1
            new = []
            for m, d, p, fnx in NC:
                ok, caught, fails = run_control(base, m, d, p, fnx)
                new.append({"mode": m, "mutation": d, "predicted": p, "detected": ok, "caught_by": caught})
            if not all(x["detected"] for x in new):
                print("not writing: undetected controls", [x["mode"] for x in new if not x["detected"]]); return 1
            if new == ncs:
                break
            ncs = new
        open(os.path.join(HERE, "verification_summary.json"), "wb").write(base["verification_summary.json"])
        open(os.path.join(HERE, "MANIFEST.sha256"), "wb").write(base["MANIFEST.sha256"])
        print("wrote verification_summary.json and MANIFEST.sha256 (%d checks, %d / %d controls detected)" % (len(res), len(ncs), len(ncs)))
        return 0
    if "--inject" in argv:
        i = argv.index("--inject"); mode = argv[i + 1] if i + 1 < len(argv) else ""
        modes = [c for c in NC if mode == "all" or c[0] == mode]
        if not modes:
            print("unknown negative-control mode: %r" % mode); return 2
        det = 0
        for m, d, p, fnx in modes:
            ok, caught, fails = run_control(base, m, d, p, fnx)
            det += ok
            print("INJECT %-28s %s  predicted=%s  caught_by=%s" % (m, "DETECTED (FAIL as required)" if ok else "NOT DETECTED", p, ",".join(caught)))
        print("negative controls detected: %d / %d" % (det, len(modes)))
        if mode == "all":
            return 0 if det == len(modes) else 1
        return 1 if det == len(modes) else 0
    res = run_checks(base, verbose=True)
    failed = [n for n, m in res if m]
    print("checks passed: %d / %d" % (len(res) - len(failed), len(res)))
    return 0 if not failed else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
