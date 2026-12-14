#!/usr/bin/env python3
"""Offline verifier of benchmarks/md553a7978f-le6-first2-qqbar-d355-d371 (Python 3 standard library only; writes nothing unless --write-summary).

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

SPEC = json.loads('{"name": "md553a7978f-le6-first2-qqbar-d355-d371", "base": "defa9fbd515b19994588172f6747cac3493dbced", "order": ["D355", "D371"], "keys": ["91004b9e3b72e4668729b088ee96d5cd|qqbar-two_loop_born-0", "9e71d372bd575962015beba2684e1c69|qqbar-two_loop_born-0"], "targets": {"D355": {"channel": "qqbar", "integral_family": "Md553a7978f", "integral_chart": "FamId", "lines": 5, "top_mask": 188, "master_block": "sector 188 of the FamId chart: 8 nonzero master coefficients, all in the certified 8-master RustFlow bank (eps^-4..eps^+1)", "colour_support": "q qbar colour C_F C_A (leading N_c^2 support); full SU(3) graph value", "colour_inventory": {"colour": "C_F C_A", "N_basis_im": {"N2": "-1/4", "N0": "1/4"}, "SU3_im": "-2"}, "inventory_family": "gauge-top-line", "census_group": "Md553a7978f q qbar leading-N_c^2 batch (sector 188)", "certification": "certification_fast_neon", "isolated_leading_coefficient": "withheld (full SU(3) graph value only)"}, "D371": {"channel": "qqbar", "integral_family": "Md553a7978f", "integral_chart": "FamHeavy", "lines": 5, "top_mask": 188, "master_block": "sector 188 of the FamHeavy chart: 8 nonzero master coefficients, all in the certified 8-master RustFlow bank (eps^-4..eps^+1)", "colour_support": "q qbar colour C_F C_A (leading N_c^2 support); full SU(3) graph value", "colour_inventory": {"colour": "C_F C_A", "N_basis_im": {"N2": "1/4", "N0": "-1/4"}, "SU3_im": "2"}, "inventory_family": "gauge-top-line", "census_group": "Md553a7978f q qbar leading-N_c^2 batch (sector 188)", "certification": "certification_fast_neon", "isolated_leading_coefficient": "withheld (full SU(3) graph value only)"}}, "cert_orders": {"D355": [-4, 0], "D371": [-4, 0]}, "eps1": [], "eps1_status": {"D355": "not computed: eps^+1 would need master order +2, beyond the bank\'s certified ceiling eps^+1", "D371": "not computed: eps^+1 would need master order +2, beyond the bank\'s certified ceiling eps^+1"}, "standing": ["archived500 only: a single archived 500 GeV event (m_t = binary64(173.3) GeV); no other phase-space point. Uncertainties are empirical allowances (10 x the RustFlow two-profile comparison error, propagated linearly) that exclude upstream binary64 kinematic rounding.", "Full SU(3) bare unaveraged signed doubled Born interference 2 sum_{spins,colours} B^* M_G of each individual graph, in GeV^-2, with unit couplings (g_s = y_t = 1), four-dimensional external states in the \'t Hooft-Veltman scheme (D_s = D = 4 - 2 eps) and Feynman gauge; gauge dependent; no cell or amplitude completion; q qbar leading-N_c^2 graphs released as full SU(3) graph values (colour C_F C_A), isolated leading-colour coefficients withheld.", "Graph orders: eps^-4..eps^0 in 4 charts; eps^-4 and eps^-3 printed as numerical zeros (true leading pole eps^-2); eps^+1 not computed (it would need master order +2 beyond the bank\'s certified ceiling eps^+1); eps^-8..eps^-5 not printed.", "u_abs outward ceiling: every published u_abs is the exact propagated u_abs (pinned exact Laurent weights x certified master-bank comparison errors, the producer\'s rule) rounded up (ROUND_CEILING) to 3 significant digits, so u_abs >= the exact propagated u_abs on 20/20 entries of each graph; u_abs_exact_45d and the producer\'s round-to-nearest u_abs_producer are printed alongside; central values identical to the certified producer values.", "Printed values carry 50 significant digits: use u_abs + half_ulp_print as the uncertainty of the printed number; entries flagged numerical_zero (max(|Re|, |Im|) <= u_abs) are zero within u_abs and their residual digits carry no physical precision; Im eps^-2 is a numerical-zero component of both graphs.", "Clean-room numerator certification (GPT 6.3 Astra, licensed Symbolica): PASS-WITH-FINDINGS; global gamma-sandwich fix across 10 graphs (40/40 exact D = 4..7 and 80/80 modular matches after the fix); D355 non-blind (pre-freeze schema inspection), D371 blind; strict first-shot gate unmet.", "Calibration and exact proof: public graph calibration passed on D1266 / D1282 (15.07 / 15.00 minimum digits, limited by the public delta); D351 / D368 skipped because stock RustFlow stops on their line-0 masters (Taylor step budget max_steps); plus the certification\'s independent 250-digit exact analytic Gauss 2F1 proof of all 8 masters per chart (master-bank contraction agreement 112.54 / 110.25 minimum digits for D355 / D371, published 50-digit values 49.34 / 49.61 digits, 0 ULP violations).", "Explained physics coincidence below 16 significant digits: the published one-loop-product graphs D352 and D367 share the exact UV 1/eps^2 double pole with D355 (14.41 digits) and D371 (15.48 digits); their eps^-1 and eps^0 are completely distinct.", "HEPKit-only provenance: RustRed exact reductions (fresh-prime probes 6,216 / 6,216 per bank, 0 mismatches), licensed Symbolica exact Laurent weights with exact witnesses, RustFlow master banks (8 sector-188 masters per chart, certified eps^-4..eps^+1) and a licensed Symbolica 1400-bit contraction; no bespoke solver; master bank not shipped (provenance digest only)."], "label_phrases": [[0, "archived500 only"], [0, "binary64 kinematic rounding"], [1, "Feynman gauge"], [1, "in GeV^-2"], [1, "isolated leading-colour coefficients withheld"], [2, "eps^-4..eps^0"], [2, "eps^+1 not computed"], [3, "ROUND_CEILING"], [3, "20/20"], [3, "central values identical"], [4, "half_ulp_print"], [4, "numerical_zero"], [5, "PASS-WITH-FINDINGS"], [5, "40/40 exact"], [5, "80/80 modular"], [5, "D355 non-blind"], [5, "D371 blind"], [6, "15.07 / 15.00"], [6, "max_steps"], [6, "112.54 / 110.25"], [7, "D352 and D367"], [7, "14.41"], [7, "15.48"], [8, "no bespoke solver"], [8, "not shipped"]], "additional": {"D355": ["Five loop lines, top mask 188 (FamId chart); a q qbar leading-N_c^2 graph of Md553a7978f (gauge-top-line); reduces onto the 8 sector-188 masters of the FamId bank (66 exporter words, 14 RustRed masters, 8 nonzero coefficients; exact Laurent witnesses pass).", "Colour (independent q qbar inventory): C_F C_A, imaginary colour weight with N basis N^2 coefficient -1/4 and N^0 coefficient +1/4 (SU(3) value -2); leading N_c^2 support; full SU(3) graph value, isolated leading-colour coefficient withheld.", "Orders eps^-4..eps^0; eps^-4 and eps^-3 are numerical zeros (true leading pole eps^-2) and Im eps^-2 is a numerical-zero component within u_abs.", "u_abs: outward ceiling of the exact propagated u_abs (12 / 20 entries were below it in the producer\'s round-to-nearest print, max 0.217%).", "Clean-room numerator (GPT 6.3 Astra): PASS-WITH-FINDINGS; non-blind (pre-freeze schema inspection); strict first-shot unmet; corrected polynomials match exactly at D = 4..7 and modulo 1000000007 / 1000000009 (66 requests).", "UV double pole shared with the published one-loop-product graph D352 at 14.41 digits (below 16; eps^-1 and eps^0 distinct).", "Certification (Gemini 4 Neon, fast-track HEPKit-only): PASS-WITH-FINDINGS, release-with-label; q qbar leading N_c^2 support 190 -> 191 / 214."], "D371": ["Five loop lines, top mask 188 (FamHeavy chart); a q qbar leading-N_c^2 graph of Md553a7978f (gauge-top-line); reduces onto the 8 sector-188 masters of the FamHeavy bank (66 exporter words, 14 RustRed masters, 8 nonzero coefficients; exact Laurent witnesses pass).", "Colour (independent q qbar inventory): C_F C_A, imaginary colour weight with N basis N^2 coefficient +1/4 and N^0 coefficient -1/4 (SU(3) value +2); leading N_c^2 support; full SU(3) graph value, isolated leading-colour coefficient withheld.", "Orders eps^-4..eps^0; eps^-4 and eps^-3 are numerical zeros (true leading pole eps^-2) and Im eps^-2 is a numerical-zero component within u_abs.", "u_abs: outward ceiling of the exact propagated u_abs (8 / 20 entries were below it in the producer\'s round-to-nearest print, max 0.300%).", "Clean-room numerator (GPT 6.3 Astra): PASS-WITH-FINDINGS; blind; strict first-shot unmet; corrected polynomials match exactly at D = 4..7 and modulo 1000000007 / 1000000009 (66 requests).", "UV double pole shared with the published one-loop-product graph D367 at 15.48 digits (below 16; eps^-1 and eps^0 distinct).", "Certification (Gemini 4 Neon, fast-track HEPKit-only): PASS-WITH-FINDINGS, release-with-label; q qbar leading N_c^2 support 191 -> 192 / 214."]}, "graph_phrases": {"D355": ["mask 188", "FamId chart", "C_F C_A", "12 / 20", "0.217%", "non-blind", "D352 at 14.41 digits"], "D371": ["mask 188", "FamHeavy chart", "C_F C_A", "8 / 20", "0.300%", "blind", "D367 at 15.48 digits"]}, "cert_labels": {"D355": ["archived500 kinematic point only (no second independent amplitude kinematic point evaluated)", "D351/D368 >=44-digit public graph-level calibration unmet (RustFlow blocked on line-0 masters); public graph calibration passed on D1266/D1282 (gg, mask 188, same 8-master banks) at 15.07/15.00 min digits (public delta ~2e-15)", "High-precision (>108-digit) master certification rests on RustFlow two-profile u_abs (10x allowance, max u_abs 2.15e-80 / 4.98e-80), 109.34/109.39-digit T5/T6 independent-route cross-check, and this review\'s independent 250-digit closed-form analytic hypergeometric verification of all 8 sector-188 masters (min 110.49 digits FamId-5a, min 108.10 digits FamHeavy-5a)", "Producer u_abs formatted to 3 sig figs via round-to-nearest (max 0.22%/0.30% below exact propagated u_abs on D355/D371); physically harmless since actual RF error is <= 1.75e-28 / 1.51e-26 of u_abs", "Producer JSON content_sha256 follows two-key exclusion (dropping content_sha256 and content_sha256_rule), matching its declared rule but differing from canonical single-key exclusion", "Clean-room numerator cert (GPT 6.3 Astra c47e3196): PASS-WITH-FINDINGS; D355 lost blind eligibility via pre-freeze schema inspection, strict first-shot unmet, corrected polynomials matched byte-for-byte on identical input hashes (exact D=4..7 + mod 1000000007/1000000009, 0 residuals)"], "D371": ["archived500 kinematic point only (no second independent amplitude kinematic point evaluated)", "D351/D368 >=44-digit public graph-level calibration unmet (RustFlow blocked on line-0 masters); public graph calibration passed on D1266/D1282 (gg, mask 188, same 8-master banks) at 15.07/15.00 min digits (public delta ~2e-15)", "High-precision (>108-digit) master certification rests on RustFlow two-profile u_abs (10x allowance, max u_abs 2.15e-80 / 4.98e-80), 109.34/109.39-digit T5/T6 independent-route cross-check, and this review\'s independent 250-digit closed-form analytic hypergeometric verification of all 8 sector-188 masters (min 110.49 digits FamId-5a, min 108.10 digits FamHeavy-5a)", "Producer u_abs formatted to 3 sig figs via round-to-nearest (max 0.22%/0.30% below exact propagated u_abs on D355/D371); physically harmless since actual RF error is <= 1.75e-28 / 1.51e-26 of u_abs", "Producer JSON content_sha256 follows two-key exclusion (dropping content_sha256 and content_sha256_rule), matching its declared rule but differing from canonical single-key exclusion", "Clean-room numerator cert (GPT 6.3 Astra c47e3196): PASS-WITH-FINDINGS; D371 remained blind, strict first-shot unmet (global gamma-sandwich fix), corrected polynomials matched byte-for-byte on identical input hashes (exact D=4..7 + mod 1000000007/1000000009, 0 residuals)"]}, "numerator": {"D355": {"check": "clean-room Symbolica numerator certification (GPT 6.3 Astra)", "status": "PASS-WITH-FINDINGS (corrected; strict first-shot gate unmet)", "blind": false, "first_shot": "miss", "exact_dimensions": [4, 5, 6, 7], "modular": {"1000000007": [4, 5, 6, 7], "1000000009": [4, 5, 6, 7]}, "requests": 66, "fresh_rational_event": "internal trace and crossing tests only (no second export)", "note": "lost blind eligibility via a pre-freeze schema inspection", "inputs_byte_identical_to_producer": {"graphs_json_sha256": "956dad65e60c94a80104559edb9ad792cc981908306e28885fbcada43d591f13", "family_json_sha256": "6491c56bd131a91859fbd89cbb975656ee67d2f0d3485c7dafa155952845a43a", "byte_for_byte_match": true}}, "D371": {"check": "clean-room Symbolica numerator certification (GPT 6.3 Astra)", "status": "PASS-WITH-FINDINGS (corrected; strict first-shot gate unmet)", "blind": true, "first_shot": "miss", "exact_dimensions": [4, 5, 6, 7], "modular": {"1000000007": [4, 5, 6, 7], "1000000009": [4, 5, 6, 7]}, "requests": 66, "fresh_rational_event": "internal trace and crossing tests only (no second export)", "note": "remained blind", "inputs_byte_identical_to_producer": {"graphs_json_sha256": "a5ab3d581049cd9484e9d6a337d0b967ccfa69470f533f00d52b275755dc4513", "family_json_sha256": "1738d50ceb52fc0279feb223a14cd62e818e61033d23f524ebbf4f8a9f44b5d6", "byte_for_byte_match": true}}}, "unmet": ["Published u_abs is adjusted at release by outward ceiling rounding. The producer formatted u_abs by round-to-nearest to 3 significant digits, which left the printed u_abs below the exact propagated u_abs on 12/20 chart x order entries of D355 (max 0.217%) and 8/20 of D371 (max 0.300%). This package recomputes the exact propagated u_abs from the pinned producer exact Laurent weights and the certified master-bank comparison errors (the producer\'s own propagation rule, licensed Symbolica at 1400 bits) and publishes it rounded up (ROUND_CEILING) to 3 significant digits, so the published u_abs is >= the exact propagated u_abs on 20/20 entries of each graph; every central value is identical to the certified producer value. The recomputation reproduces the certification\'s 12 / 8 shortfall counts, its maximal shortfalls and its 8 quoted exact u_abs samples; verify.py checks the ceiling, the bound and the producer\'s round-to-nearest relation entry by entry.", "Printed central values carry 50 significant digits (as certified); their half-ULP print rounding (up to 5e-56 absolute on the eps^0 entries) exceeds u_abs on nonzero components, so the printed numbers are exact to 50 significant digits, not to u_abs; u_abs bounds the unrounded contraction. Each entry carries its half-ULP print bound half_ulp_print; use u_abs + half_ulp_print as the uncertainty of the printed number.", "Clean-room numerator certification (GPT 6.3 Astra) is PASS-WITH-FINDINGS: the strict first-shot gate was unmet (a gamma-sandwich ordering bug in the check\'s own recurrence, fixed globally across all 10 graphs; 40/40 exact D = 4..7 and 80/80 modular matches after the fix, 0 unexplained mismatches); D355 lost blind eligibility through a pre-freeze schema inspection, D371 remained blind.", "Public graph calibration was reached only on D1266 / D1282 (gg, mask 188, same 8-master banks) at 15.07 / 15.00 minimum digits, limited by the public delta (~2e-15); the >= 44-digit calibration on D351 / D368 was skipped because stock RustFlow stops on their line-0 masters (no convergence, then the Taylor step budget max_steps). The high-precision master claim rests on RustFlow\'s two-profile comparison, a 109-digit independent-route cross-check and the certification\'s independent 250-digit exact analytic Gauss 2F1 proof of all 8 masters per chart (master-bank contraction against the exact analytic masters: 112.54 / 110.25 minimum digits for D355 / D371; 0 ULP violations).", "Explained physics coincidence below 16 digits: the published one-loop-product graphs D352 and D367 (benchmarks/qqbar-nl0-one-loop-products-stage2) share the exact UV 1/eps^2 double pole with D355 (14.41 digits) and D371 (15.48 digits), while their eps^-1 and eps^0 are completely distinct; this independently corroborates sign, colour, normalisation and chart. The release\'s full overlap scan finds 0 matches at 16 or more significant digits anywhere in the repository (all 112 hits at 12 digits are these eps^-2 coincidences).", "Scope: single archived500 event; orders eps^-4..eps^0 only (eps^+1 not computed: it would need master order +2 beyond the bank\'s certified ceiling eps^+1; eps^-8..eps^-5 not printed); bare unaveraged signed doubled Born interference in GeV^-2; full SU(3) graph values (colour C_F C_A), isolated leading-colour coefficients withheld.", "Master bank not shipped (provenance digest only): the 8 sector-188 masters per chart (FamId, FamHeavy), certified eps^-4..eps^+1 at archived500. The producer JSON artifacts compute content_sha256 by a two-key exclusion (content_sha256 and content_sha256_rule), matching their declared rule but not the canonical single-key rule; this release pins their file digests and their declared-rule content digests.", "Producer harvest 2/6: the Md553a7978f q qbar leading-N_c^2 graphs D184, D196, D333 and D331 stay open; the producer\'s deviations (RustFlow failures on line-0 and 6-line masters, a stopped 6-line bank, an earlier measure label corrected) are disclosed below; none changes a released value.", "The D355 and D371 stable ids appear before this package only without values in the dashboard tables (status not_started); the full overlap scan ran at the package-1 commit (the base revision of this package)."], "cert_failed": {"certification_fast_neon": ["Producer outward-uncertainty formatting shortfall (minor, physically non-blocking): the producer\'s contraction script formats u_abs using Symbolica round-to-nearest to_decimal(3) instead of outward ceiling rounding, giving pub_u_abs < exact_propagated_u_abs on 12/20 chart x order entries of D355 (max relative shortfall 0.217%, e.g. 8.22E-88 vs 8.22366E-88 at raw|mu=mt eps^0), 8/20 of D371 (max 0.300%, e.g. 1.41E-102 vs 1.41424E-102 at raw|mu2=1 eps^-3), 9/20 of D1266 (0.141%), and 5/20 of D1282 (0.144%). Non-blocking because exact 250-digit analytic verification of all 8 masters proves true RF error is <= 1.75e-28 * u_abs (FamId-5a) and <= 1.51e-26 * u_abs (FamHeavy-5a), and published 50-digit values agree with exact analytic to 49.34+/49.61+ digits (0 ULP violations > 0.5 ULP).", "Producer canonical content_sha256 rule divergence (non-blocking metadata finding): all four producer JSON artifacts (milestone, prereg, results, masters) match their own declared two-key exclusion rule (excluding both content_sha256 and content_sha256_rule) with 0 privacy hits, but do NOT match the canonical single-key exclusion rule (excluding only content_sha256, as used by Astra c47e3196 and this review).", "Standing clean-room numerator caveat (md553-le6-10graphs-symbolica-numerator-cert-astra.json, c47e3196): PASS-WITH-FINDINGS. Strict first-shot gate was unmet (gamma-sandwich ordering bug fixed globally across all 10 graphs; 40/40 exact D=4..7 and 80/80 modular matches after fix, 0 unexplained mismatches), and D355 lost blind eligibility via pre-freeze schema inspection (D371 remained blind). Input files consumed by the producer run match Astra\'s certified pins byte-for-byte.", "Standing calibration and scope caveats: D351/D368 >=44-digit public graph calibration was not reached by the producer run (line-0 masters failed in RustFlow); public calibration passed on D1266/D1282 (gg, mask 188) at 15.07/15.00 min digits (limited by public delta ~2e-15; all 32/32 components within combined allowance, all nonzero components within public delta alone). Archived500 kinematic point only. Remaining 4/6 Md553a7978f qqbar leading-Nc^2 graphs (D184, D196, D333, D331) stay open.", "Overlap scan 12-sig-fig explained physics coincidences (0 unexplained hits at 12 or 16 sig figs): two tracked one-loop-product graphs in the repository (benchmarks/qqbar-nl0-one-loop-products-stage2/fixtures/graphs/D352.json and D367.json) share the exact UV 1/eps^2 double pole with D355 (14.41 digits, within D352 uncertainty) and D371 (15.48 digits, within D367 uncertainty), while their eps^-1 and eps^0 orders are completely distinct; 0 overlaps at >=16 sig figs across all 6,247 tracked files (plain + .gz + .xz). This independently corroborates D355/D371 sign, colour, normalisation K, and chart assignment directly in the qqbar channel.", "Environment version note: licensed Python Symbolica wheel metadata in the host archive is symbolica-3.0.3.dist-info while symbolica.__version__ reports \'3.0.2\' (is_licensed() == True)."]}, "num_failed": {"numerator_cert_astra": ["D355 lost blind eligibility. A schema inspection displayed part of its first coefficient rows before the freeze. The other nine coefficient arrays remained sealed. No blind ten-graph certification.", "First predictions missed all ten archived polynomials at every requested dimension. The gamma sandwich recurrence put the contracted gamma before the remaining word. Moving it to the end restores the Clifford identity. No graph-specific fitted corrections.", "Default display truncated the initial serialization. The full manifest was regenerated with lossless round trips before comparison, with identical prediction code.", "The initial repository probe preceded ledger creation. Resource totals cover subsequent metered batches through evidence preparation, excluding final sealing and verification."]}, "producer_disclosures": {"producer_milestone_md553": ["qqbar harvest 2/6 (D355 FamId, D371 FamHeavy closed, pure HEPKit). D184, D196 (mask 189), D333, D331 (mask 252) OPEN", "D351/D368 graph-level calibration (>= 44 digits) NOT reached: these graphs need the 6 line-0 masters of the 5-line banks (e.g. [1,0,2,0,1,0,0,1], [1,0,1,0,0,1,0,1]). RF on all 14 masters (rf-FamId-5, guard 24) did not converge in 4 refinement attempts and stopped with InsufficientPrecision minimum_bits 756 (1610 CPU-s lost; solve_integrals has no sample cache); with guard 220 (rf-FamId-5g) it stopped after 31 CPU-s with Taylor continuation step budget exhausted (max_steps is not a driver option)", "The calibration that did pass (D1266/D1282, gg, mask 188, same 8-master banks as D355/D371) is limited by the public delta (~2e-15 relative): 15.07 / 15.00 min digits, all components within allowance. The >= 48-digit master claim rests on RF\'s two-profile comparison (max u_abs 2.2e-80 / 5.0e-80 with a 10x allowance) and a 109-digit independent-route cross-check, NOT on a >= 44-digit public graph calibration", "Priority 2 (D184/D196) not attempted: D184 needs 16 line-0 masters (the failing class). Priority 3: rf-FamId-6b (29 masters of sector 252, all D333 needs, last 2) stalled in RF\'s single-threaded symbolic-eps eta-family reduction (no Prepared event, 2.6 GiB) and was stopped by the agent at 902 CPU-s. FamHeavy-6 RustRed reduction not run (budget)", "Stretch D1820/D1829 not run (6/6 not reached). D1820 exact weights exist (shares all D184 words)", "Deviations from PREREG (the producer\'s deviation log): guard_digits 220 retry; bank split to the 8 sector-188 masters; RR chain stopped before FamHeavy-6; 252 bank stopped at 902 CPU-s. RF requested digits 16 as preregistered", "PREV milestone label \'RF measure = exp|mu=mt master units\' is wrong: the G0 analytic tadpole shows RF\'s own measure is RAW (117+ digits; exp hypothesis 0.24 digits)", "the repository HEAD moved during the run (dd3d56de -> e224c0f3, another party); the serving checkout\'s working-tree status unchanged (64 lines / 83aff241)"]}, "provenance": "Producer provenance (Claude Opus 5.5): HEPKit only. Stage 1: RustRed exact reductions of the 5-line FamId and FamHeavy request sets (66 words per graph, 14 masters; fresh-prime probes 6,216 / 6,216 per bank, 0 mismatches) and licensed Symbolica exact Laurent weights with exact witnesses (8 nonzero masters per graph). Stage 2: RustFlow (8e5cb6c) evaluation of the 8 sector-188 masters per chart at archived500 (two-profile comparison, allowance 10 x the comparison error, certified eps^-4..eps^+1) and a licensed Symbolica 1400-bit contraction with a loud certified-ceiling guard. No bespoke C, FLINT, MPFR, libmodibp, PARI/GP or standalone rug physics code. The release recomputes only the exact propagated u_abs (same inputs, same rule, licensed Symbolica) to publish it with outward ceiling rounding. Independent fast-track HEPKit-only certification: Gemini 4 Neon; clean-room numerators: GPT 6.3 Astra.", "credits": {"producer": "Claude Opus 5.5", "release_packaging": "Claude Opus 5.5 (including the outward-ceiling u_abs recomputation)", "independent_cross_model_certification": "Gemini 4 Neon (fast-track HEPKit-only review of D355 and D371, with the 250-digit exact analytic master proof)", "clean_room_numerator_checks": "GPT 6.3 Astra (clean-room Symbolica numerator certification of 10 Md553a7978f graphs)", "colour_inventories": "GPT 6.3 Astra"}, "reviewer_models": ["Gemini 4 Neon", "GPT 6.3 Astra"], "verdict": "2/2 release-with-label", "auth": "AUTHORIZED for public benchmark release by the fast-track independent HEPKit-only cross-model certification of Gemini 4 Neon (CERTIFIED: release-with-label for both D355 (FamId) and D371 (FamHeavy), orders eps^-4..eps^0) with the mandatory outward-ceiling u_abs formatting at release, and by the clean-room numerator certification of GPT 6.3 Astra cited with its exact status (PASS-WITH-FINDINGS; D355 non-blind, D371 blind). Graph-only release: no master bank is shipped.", "transformations": ["certification texts that name workspace aliases or worker tags are restated with them written out: the producer\'s contraction script (for its workspace path), the producer JSON artifacts and the producer run (for the producer\'s run tag), GPT 6.3 Astra (for the bare reviewer name), the repository (for the serving checkout\'s alias); no other change", "producer milestone texts are restated with the producer\'s deviation log (for its file path), the RF measure / RF\'s own measure (for the RF solver\'s internal-measure term), the repository HEAD and the serving checkout\'s working-tree status (for the serving checkout\'s alias); no other change", "the producer results repeat three of the producer milestone items and are pinned by SHA-256 and content digest in manifest.json; per-graph producer file locations are omitted (the complete producer graph records are pinned by digest)"], "dispositions": {"D355": "release-with-label", "D371": "release-with-label", "masters_md553a7978f_le6_rustflow": "not shipped (provenance digest only)"}, "master_banks": {"masters_md553a7978f_le6_rustflow": {"file": "masters_md553a7978f_le6_rustflow.json", "sha256": "dc68ab50eab018ff9d52e056f109cc469137decbce5e312559f76849002efd6c", "shipped": false, "certified_orders": [-4, 1], "used_by": ["D355", "D371"], "certification": "Gemini 4 Neon: 250-digit exact analytic proof of all 8 masters per chart (min 110.49 / 108.10 digits)", "note": "8 sector-188 masters per chart (FamId-5a, FamHeavy-5a), RustFlow two-profile allowance 10 x comparison error (max u_abs 2.153e-80 / 4.98e-80); the 6 line-0 masters of the 5-line banks were not evaluated"}}, "label_rule": "Every graph carries all standing labels plus its additional_labels and the certification\'s own labels. Both graphs are released with label; none is withheld.", "extra_results": {"u_abs_rounding": {"rule": "published u_abs = ROUND_CEILING to 3 significant digits of the exact propagated u_abs (u_abs_exact_45d); central values identical to the certified producer values", "producer_rule": "round-to-nearest to 3 significant digits (Symbolica to_decimal(3)); printed as u_abs_producer", "exact_u_abs_source": "pinned producer exact Laurent weights x certified RustFlow comparison errors, producer propagation rule, licensed Symbolica 1400-bit (release recomputation, inputs pinned in manifest.json)", "producer_shortfalls": {"D355": {"entries": 12, "max_rel": 0.00217141}, "D371": {"entries": 8, "max_rel": 0.002997262}}, "release_shortfalls": {"D355": 0, "D371": 0}, "cross_checks": "reproduces the certification\'s 12 / 8 shortfall counts, its maximal shortfalls 0.2171% / 0.2997% and its 8 quoted exact u_abs samples to 1e-9 relative; the producer u_abs equals round-to-nearest of the exact u_abs on 40 / 40 entries; the recomputed central values equal the producer\'s 50-digit values on 80 / 80 components"}, "scope_note": "2 bare single-graph two-loop n_l^0 Born interferences of Md553a7978f at the archived 500 GeV event: q qbar D355 (FamId) and D371 (FamHeavy), 5 lines, mask 188, leading N_c^2 support, the first public Md553a7978f q qbar graphs. Public two-loop count 2,530 -> 2,532 / 4,482 (56.5%) after the pending moves of the preceding package."}, "inputs_sha256": {"producer_results_md553": "9fa0a8d386748f7d9372feabe862a2526c96422763f8543c362d79be67c2b879", "producer_milestone_md553": "2c13cf03895487ca790d3c4552e05e2eeb5de5257f8d037d25ec5666941521fc", "certification_fast_neon": "2491a651f9d02fc31a12b291eddae52ca9355edeaa1ac795766ac8867750de00", "numerator_cert_astra": "c47e31966a9b516032a7cc8c73e51dc20b4f12690edf00f5e89edd5d8268982d", "producer_exact_weights_d355": "e5c1c077f5ed590dce494f450445a15642ff39f270267c4f5430c204994291a9", "producer_exact_weights_d371": "91dd53b667aa29f6eadef94eb30459580b0c2d1b292ddbb4350119065b035d02", "rustflow_bank_output_famid": "99fb154695d0b641c1fbad1960746f37c19a5813da69b344ed93a7f8b842b6b2", "rustflow_bank_output_famheavy": "9fcd6fef51bdac329ee27900a9b3b1be024e7a55b2f27acc4a1d8e578dc8d7b0", "masters_md553a7978f_le6_rustflow": "dc68ab50eab018ff9d52e056f109cc469137decbce5e312559f76849002efd6c", "colour_inventory_qqbar": "742997254034c220da8818dd05a4f7419980983fb429f3ae7d9894afe3e27603", "release_exact_u_abs": "1e877d6610028c63abc5e2113378f8209d49ff4e01e4a13dc101910fe5a009fc", "release_exact_u_abs_script": "e7b76cc4f7b9f01d1509beeb871d9dcea706bdf49abf903a12b3b1b3aee36739"}, "inputs_content_sha256": {"producer_results_md553": "4240e44f493e47bc2f69ec7d405ce54d1dc6906ed37acaa36943b7edd2ae078b", "producer_milestone_md553": "65e27c7b731ef7bbb97445c8367b0e971218bb632b7e2df3c8809bcbb2b83aa7", "masters_md553a7978f_le6_rustflow": "fa3aba11b30e266c6f085dbe715e953ce5910c955181efcdd0002d58f587652a", "certification_fast_neon": "be6754cf9ef0973b4641ee252561901f3dc972277e252cc41e6384d760672559", "numerator_cert_astra": "ef3efe012197412a1b63f3f3eb514dbc968e2eef1d3b66a7c2366fce54b9d509"}, "value_digests": {"91004b9e3b72e4668729b088ee96d5cd|qqbar-two_loop_born-0": "60f92ef8af431a1864b06443a0348b847e8e3f61d0a532e9a0a7dab675d183e4", "9e71d372bd575962015beba2684e1c69|qqbar-two_loop_born-0": "e4ea731fe143a7db17f45af7d2581234e4299809634f7535af0c2dcab6247a41"}, "record_digests": {"91004b9e3b72e4668729b088ee96d5cd|qqbar-two_loop_born-0": "804ea1571f3f1f38ec3209b6a6b1de2e987158d4c8442cc80e6a777fc640ce91", "9e71d372bd575962015beba2684e1c69|qqbar-two_loop_born-0": "2eb46056c363c1141b4847bb6085de7cfd4cbb89f369aae958f20f9c464df83a"}, "counts": {"before": {"dashboard_complete": 2528, "pending_moves": 2, "total_complete": 2530, "total_graphs": 4482, "cells": {"gg-two_loop_born-0": [1610, 3313], "qqbar-two_loop_born-0": [390, 639]}}, "after": {"total_complete": 2532, "total_graphs": 4482, "cells": {"gg-two_loop_born-0": [1610, 3313], "qqbar-two_loop_born-0": [392, 639]}}}, "family_census": {"integral_family": "Md553a7978f", "dashboard_n_l0_graphs_of_family": 68, "public_before_this_package": 6, "this_package": 2, "public_after": 8, "open_after": 60, "per_cell_graphs": {"gg-two_loop_born-0": 52, "qqbar-two_loop_born-0": 16}, "note": "n_l^0 graphs of Md553a7978f in the dashboard tables (gg 6 complete, q qbar 0 complete at the base revision); D355 and D371 are the first public q qbar graphs of the family"}, "closures": {"qqbar_leading_colour_census": {"supported": 214, "public_before": 190, "this_package": 2, "public_after": 192, "definition": "q qbar n_l^0 graphs whose independent colour inventory has a non-zero N^2 coefficient (leading N_c^2 support); the released numbers stay full SU(3) graph values", "note": "190 public before (the count recorded by benchmarks/m0d83a1568c-6line-5graphs; the later releases are gg only); D355 and D371 bring 192 / 214"}, "md553a7978f_qqbar_leading_nc2_batch": {"targets": 6, "released_here": ["D355", "D371"], "open": ["D184", "D196", "D333", "D331"], "note": "the producer batch\'s 6 Md553a7978f q qbar leading-N_c^2 graphs on 5- and 6-line tops (masks 188, 189, 252); 2 / 6 released here"}}, "dashboard_move": {"graphs": 2, "from": "not_started", "to": "complete (release with label)", "applies_after": ["benchmarks/m0d83a1568c-famid-le6-close-d1479-d0811"], "public_two_loop": "2,530 -> 2,532 / 4,482 (56.4% -> 56.5%)", "qqbar-two_loop_born-0": "390 -> 392 / 639", "family_Md553a7978f": "6 -> 8 / 68 public (60 open; q qbar 0 -> 2 / 16)", "qqbar_leading_N_c^2": "190 -> 192 / 214 public", "baseline": "dashboard tables at the base revision (2,528 complete) plus the 2 pending moves of the preceding package = 2,530"}, "findings": {"a_inventory_scope": {"statement": "2 open q qbar n_l^0 leading-N_c^2 graphs of Md553a7978f are released with label (D355 FamId, D371 FamHeavy); 0 withheld; the first public Md553a7978f q qbar graphs. Md553a7978f 6 -> 8 / 68 public (60 open); q qbar leading N_c^2 support 190 -> 192 / 214.", "targets": 2, "released": 2, "withheld": 0, "family_public_before": 6, "family_public_after": 8, "family_graphs": 68, "family_open_after": 60}, "b_certification": {"certification_fast_neon": {"reviewer": "Gemini 4 Neon", "verdict": "CERTIFIED: release-with-label for BOTH D355 (FamId) and D371 (FamHeavy), advancing qqbar leading-Nc^2 from 190 -> 192 / 214 (first published Md553a7978f graphs on origin/main)", "graphs": ["D355", "D371"], "disposition": "release-with-label (both graphs)", "gates": {"G0_pins_and_provenance": true, "G1_independent_verification": true, "G2_overlap_scan": true, "G2_negative_controls_all_4_fire": true}, "failed_or_unmet_first_items": 6, "content_sha256": "be6754cf9ef0973b4641ee252561901f3dc972277e252cc41e6384d760672559"}, "numerator_cert_astra": {"reviewer": "GPT 6.3 Astra", "verdict": "PASS-WITH-FINDINGS for corrected numerical and polynomial checks. Strict first-shot gate unmet.", "exact_matches": 40, "modular_matches": 80, "unexplained_mismatches": 0, "content_sha256": "ef3efe012197412a1b63f3f3eb514dbc968e2eef1d3b66a7c2366fce54b9d509"}}, "c_master_bank": {"masters_md553a7978f_le6_rustflow": {"file": "masters_md553a7978f_le6_rustflow.json", "sha256": "dc68ab50eab018ff9d52e056f109cc469137decbce5e312559f76849002efd6c", "shipped": false, "certified_orders": [-4, 1], "used_by": ["D355", "D371"], "certification": "Gemini 4 Neon: 250-digit exact analytic proof of all 8 masters per chart (min 110.49 / 108.10 digits)", "note": "8 sector-188 masters per chart (FamId-5a, FamHeavy-5a), RustFlow two-profile allowance 10 x comparison error (max u_abs 2.153e-80 / 4.98e-80); the 6 line-0 masters of the 5-line banks were not evaluated"}}, "d_clean_room_numerators": {"D355": {"check": "clean-room Symbolica numerator certification (GPT 6.3 Astra)", "status": "PASS-WITH-FINDINGS (corrected; strict first-shot gate unmet)", "blind": false, "first_shot": "miss", "exact_dimensions": [4, 5, 6, 7], "modular": {"1000000007": [4, 5, 6, 7], "1000000009": [4, 5, 6, 7]}, "requests": 66, "fresh_rational_event": "internal trace and crossing tests only (no second export)", "note": "lost blind eligibility via a pre-freeze schema inspection", "inputs_byte_identical_to_producer": {"graphs_json_sha256": "956dad65e60c94a80104559edb9ad792cc981908306e28885fbcada43d591f13", "family_json_sha256": "6491c56bd131a91859fbd89cbb975656ee67d2f0d3485c7dafa155952845a43a", "byte_for_byte_match": true}}, "D371": {"check": "clean-room Symbolica numerator certification (GPT 6.3 Astra)", "status": "PASS-WITH-FINDINGS (corrected; strict first-shot gate unmet)", "blind": true, "first_shot": "miss", "exact_dimensions": [4, 5, 6, 7], "modular": {"1000000007": [4, 5, 6, 7], "1000000009": [4, 5, 6, 7]}, "requests": 66, "fresh_rational_event": "internal trace and crossing tests only (no second export)", "note": "remained blind", "inputs_byte_identical_to_producer": {"graphs_json_sha256": "a5ab3d581049cd9484e9d6a337d0b967ccfa69470f533f00d52b275755dc4513", "family_json_sha256": "1738d50ceb52fc0279feb223a14cd62e818e61033d23f524ebbf4f8a9f44b5d6", "byte_for_byte_match": true}}}, "e_u_abs_outward_ceiling": {"producer_shortfalls": {"D355": {"entries": 12, "max_rel": 0.00217141}, "D371": {"entries": 8, "max_rel": 0.002997262}}, "release_shortfalls": {"D355": 0, "D371": 0}, "entries_per_graph": 20}, "f_repository_overlap_audit": {"base_revision": "defa9fbd515b19994588172f6747cac3493dbced", "files_scanned": 6255, "plain_files": 4564, "gzip_files": 1682, "xz_files": 9, "read_errors": 0, "bytes_scanned_decompressed": 2627635658, "components_scanned": 80, "signed_matches_ge16_digits": 0, "unsigned_matches_ge16_digits": 0, "unexplained_matches_ge16_digits": 0, "hits_at_12_digits": 112, "unexplained_hits_at_12_digits": 0, "explained_hits_at_12_digits": {"D355 eps^-2 Re vs D352": 56, "D371 eps^-2 Re vs D367": 56}, "positive_controls": "real controls (published D1266 raw|mu=mt eps^0 Re; package-1 D1479 exp|mu=mt eps^0 Re) found 5 times in 5 files; in-worker injections (signed and unsigned, plain, gzip, xz) fire in 8 / 8 workers", "stable_id_metadata_mentions": 4, "value_bearing_stable_id_mentions": 0, "graph_id_overlap": 0, "dashboard_key_collisions": 0, "exception_records": 0}, "g_resources": {"remote_submissions": 0, "cost_chf": "0.00", "release_cores": "8 pinned cores", "release_cpu_cap_s": 3600}}, "overlap_record": {"base_revision": "defa9fbd515b19994588172f6747cac3493dbced", "files_scanned": 6255, "plain_files": 4564, "gzip_files": 1682, "xz_files": 9, "read_errors": 0, "bytes_scanned_decompressed": 2627635658, "components_scanned": 80, "signed_matches_ge16_digits": 0, "unsigned_matches_ge16_digits": 0, "unexplained_matches_ge16_digits": 0, "hits_at_12_digits": 112, "unexplained_hits_at_12_digits": 0, "explained_hits_at_12_digits": {"D355 eps^-2 Re vs D352": 56, "D371 eps^-2 Re vs D367": 56}, "positive_controls": "real controls (published D1266 raw|mu=mt eps^0 Re; package-1 D1479 exp|mu=mt eps^0 Re) found 5 times in 5 files; in-worker injections (signed and unsigned, plain, gzip, xz) fire in 8 / 8 workers", "stable_id_metadata_mentions": 4, "value_bearing_stable_id_mentions": 0, "graph_id_overlap": 0, "dashboard_key_collisions": 0, "exception_records": 0}, "exception_records": [], "exception_sha": "4f53cda18c2baa0c0354bb5f9a3ecbe5ed12ab4d8e11ba873c2f11161202b945", "coincidences": [{"graph": "D355", "tags": ["D355|raw|mu=mt|-2|re", "D355|exp|mu=mt|-2|re", "D355|raw|mu2=1|-2|re", "D355|exp|mu2=1|-2|re"], "other_graph": "D352", "other_stable_id": "dfb782fb97fa129e7d5bf65d8e91ec29", "other_file": "benchmarks/qqbar-nl0-one-loop-products-stage2/fixtures/graphs/D352.json", "other_value": "1.0469415956183454e-06", "other_value_role": "published central value (route C), raw|mu=mt eps^-2 Re; identical in all four charts", "digits": 14.41, "hits_at_12_digits_in_scan": 56, "other_orders_distinct": true, "explanation": "distinct one-loop-product graph sharing the exact UV 1/eps^2 double pole; eps^-1 and eps^0 completely distinct (no hit at 12 digits); below 16 significant digits, so no overlap exception"}, {"graph": "D371", "tags": ["D371|raw|mu=mt|-2|re", "D371|exp|mu=mt|-2|re", "D371|raw|mu2=1|-2|re", "D371|exp|mu2=1|-2|re"], "other_graph": "D367", "other_stable_id": "9f8916655f30e600af3aee83c96be0f3", "other_file": "benchmarks/qqbar-nl0-one-loop-products-stage2/fixtures/graphs/D367.json", "other_value": "8.738115774108692e-07", "other_value_role": "published central value (route C), raw|mu=mt eps^-2 Re; identical in all four charts", "digits": 15.48, "hits_at_12_digits_in_scan": 56, "other_orders_distinct": true, "explanation": "distinct one-loop-product graph sharing the exact UV 1/eps^2 double pole; eps^-1 and eps^0 completely distinct (no hit at 12 digits); below 16 significant digits, so no overlap exception"}], "results_keys": ["schema", "package", "failed_or_unmet_first", "producer_model", "reviewer_models", "release_steward_model", "credits", "verdict", "release_authorization", "producer_provenance", "certification_failed_or_unmet_first", "numerator_check_failed_or_unmet_first", "producer_disclosures", "public_text_transformations", "dispositions", "master_banks", "scope_note", "family", "integral_charts", "cells", "family_census", "qqbar_leading_colour_census", "md553a7978f_qqbar_leading_nc2_batch", "key", "point", "m_t_GeV_exact", "quantity", "normalisation", "conventions", "orders", "units", "uncertainty", "u_abs_rounding", "standing_labels", "additional_labels_by_graph", "label_rule", "findings", "zero_overlap", "dashboard_move", "graphs"], "identity_keys": ["schema", "failed_or_unmet_first", "key", "integral_family", "integral_charts", "base_revision", "new_graph_count", "family_census", "qqbar_leading_colour_census", "md553a7978f_qqbar_leading_nc2_batch", "dashboard_snapshot_by_cell", "dashboard_snapshot_total_complete", "pending_moves_of_previous_packages", "dashboard_counts", "previously_published_keys", "zero_overlap", "graphs", "overlap_exceptions", "explained_coincidences_below_16_digits"], "catalogue_keys": ["schema", "failed_or_unmet_first", "note", "sources", "disclosed_labels", "labels", "dashboard_moves"], "manifest_keys": ["schema", "producer_model", "reviewer_models", "release_steward_model", "base_revision", "inputs_sha256", "inputs_content_sha256", "inputs_roles", "inputs_note", "graph_values_sha256", "producer_record_sha256", "producer_record_note", "exception_registry_sha256", "files_sha256"], "graph_keys": ["key", "display_name", "channel", "integral_family", "integral_chart", "lines", "top_mask", "master_block", "colour_support", "colour_inventory", "inventory_family", "census_group", "disposition", "isolated_leading_coefficient", "certified_graph_orders", "certification", "labels", "additional_labels", "certification_labels", "clean_room_numerator", "dashboard_move", "values", "eps1_beyond_science_orders", "eps1_status", "vanishing_orders_m8_to_m5", "producer_checks"], "entry_keys": ["re", "im", "u_abs", "u_abs_exact_45d", "u_abs_producer", "half_ulp_print", "numerical_zero", "u_rel"], "value_fields": ["values", "eps1_beyond_science_orders", "vanishing_orders_m8_to_m5"], "science_orders": [-4, 0], "vanishing": false, "high_pole_orders": [-4, -3], "u_abs_digits": 3, "min_value_digits": 50, "transport_rel_tol": "1e-46", "rounding": {"mode": "outward_ceiling", "record": {"rule": "published u_abs = ROUND_CEILING to 3 significant digits of the exact propagated u_abs (u_abs_exact_45d); central values identical to the certified producer values", "producer_rule": "round-to-nearest to 3 significant digits (Symbolica to_decimal(3)); printed as u_abs_producer", "exact_u_abs_source": "pinned producer exact Laurent weights x certified RustFlow comparison errors, producer propagation rule, licensed Symbolica 1400-bit (release recomputation, inputs pinned in manifest.json)", "producer_shortfalls": {"D355": {"entries": 12, "max_rel": 0.00217141}, "D371": {"entries": 8, "max_rel": 0.002997262}}, "release_shortfalls": {"D355": 0, "D371": 0}, "cross_checks": "reproduces the certification\'s 12 / 8 shortfall counts, its maximal shortfalls 0.2171% / 0.2997% and its 8 quoted exact u_abs samples to 1e-9 relative; the producer u_abs equals round-to-nearest of the exact u_abs on 40 / 40 entries; the recomputed central values equal the producer\'s 50-digit values on 80 / 80 components"}, "producer_shortfalls": {"D355": {"entries": 12, "max_rel": 0.00217141}, "D371": {"entries": 8, "max_rel": 0.002997262}}}, "zero_pattern": {"D355": [["raw|mu=mt", -4, true], ["raw|mu=mt", -3, true], ["raw|mu=mt", -2, false], ["raw|mu=mt", -1, false], ["raw|mu=mt", 0, false], ["exp|mu=mt", -4, true], ["exp|mu=mt", -3, true], ["exp|mu=mt", -2, false], ["exp|mu=mt", -1, false], ["exp|mu=mt", 0, false], ["raw|mu2=1", -4, true], ["raw|mu2=1", -3, true], ["raw|mu2=1", -2, false], ["raw|mu2=1", -1, false], ["raw|mu2=1", 0, false], ["exp|mu2=1", -4, true], ["exp|mu2=1", -3, true], ["exp|mu2=1", -2, false], ["exp|mu2=1", -1, false], ["exp|mu2=1", 0, false]], "D371": [["raw|mu=mt", -4, true], ["raw|mu=mt", -3, true], ["raw|mu=mt", -2, false], ["raw|mu=mt", -1, false], ["raw|mu=mt", 0, false], ["exp|mu=mt", -4, true], ["exp|mu=mt", -3, true], ["exp|mu=mt", -2, false], ["exp|mu=mt", -1, false], ["exp|mu=mt", 0, false], ["raw|mu2=1", -4, true], ["raw|mu2=1", -3, true], ["raw|mu2=1", -2, false], ["raw|mu2=1", -1, false], ["raw|mu2=1", 0, false], ["exp|mu2=1", -4, true], ["exp|mu2=1", -3, true], ["exp|mu2=1", -2, false], ["exp|mu2=1", -1, false], ["exp|mu2=1", 0, false]]}, "conventions": {"raw|mu=mt": "S e^{-2 gamma_E eps}", "exp|mu=mt": "S", "raw|mu2=1": "S e^{(2L - 2 gamma_E) eps}", "exp|mu2=1": "S e^{2 L eps}", "L": "ln(1/m_t^2)"}, "normalisation": "X = K V, K = 2/((16 pi^2)^2 m_t^2), V = sum_r P_r M_r with the exact Laurent weights P_r and the RustFlow masters M_r in the raw measure (d^Dk/(i pi^{D/2}) per loop, m_t = 1, mu = m_t); exp|mu=mt = raw|mu=mt e^{2 gamma_E eps}, so S = exp|mu=mt below", "quantity": "signed Re and Im of 2 sum_{spins,colours} B^* M_G in GeV^-2, unaveraged, bare, \'t Hooft-Veltman (D_s = D = 4 - 2 eps), Feynman gauge, g_s = y_t = 1; q qbar external states as in the exporter", "point": "archived 500 GeV event, m_t = binary64(173.3) GeV", "uncertainty": "u_abs_exact = |K| sum_k |f_k| sum_r sum_j |P_rj| 10 E_r(n - k - j) with E_r the certified RustFlow comparison errors and f_k the chart factors; published u_abs = ROUND_CEILING(u_abs_exact, 3 significant digits); u_abs_producer = round-to-nearest(u_abs_exact, 3 digits); half_ulp_print = ROUND_CEILING(half-ULP of the 50-digit Re or Im, whichever is larger, 3 digits); numerical_zero: max(|re|, |im|) <= u_abs; u_rel = u_abs / max(|re|, |im|)", "orders": "science orders eps^-4..eps^0 in values; eps^+1 not computed (null); eps^-8..eps^-5 not printed (null)"}')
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


def ptag(t):
    s = t.split("|")
    return s[1] + "|" + s[2], s[3], s[4]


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
            chn, o, p = ptag(tag)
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
            lambda F: resign_values(ed(F, "results.json", lambda d: [gby(d, SPEC["coincidences"][0]["graph"])["values"][ptag(t)[0]][ptag(t)[1]].__setitem__("re", "%.40E" % Dm(SPEC["coincidences"][0]["other_value"])) for t in SPEC["coincidences"][0]["tags"]])))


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
