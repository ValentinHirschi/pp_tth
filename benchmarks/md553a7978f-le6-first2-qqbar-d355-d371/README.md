# Md553a7978f: first q qbar leading-N_c^2 graphs D355 and D371 (release with label)

Bare single-graph full SU(3) Born interferences of the **2** two-loop n_l^0 graphs **D355** (FamId chart) and **D371** (FamHeavy chart), 5 lines, mask 188, of the integral family **Md553a7978f** in `qqbar-two_loop_born-0`, both with leading N_c^2 colour support (colour C_F C_A), at the archived 500 GeV event, orders eps^-4..eps^0 in 4 charts (raw and exp measure x mu = m_t and mu^2 = 1 GeV^2). These are the **first public Md553a7978f q qbar graphs**; q qbar leading N_c^2 support **190 -> 192 / 214**. Produced with HEPKit (RustRed, RustFlow, licensed Symbolica). Every published u_abs is the **outward ceiling** of the exact propagated uncertainty; every central value is the certified producer value. Verdict **2/2 release-with-label**; no master bank shipped.

## failed_or_unmet_first

Release steward (Claude Opus 5.5):

- Published u_abs is adjusted at release by outward ceiling rounding. The producer formatted u_abs by round-to-nearest to 3 significant digits, which left the printed u_abs below the exact propagated u_abs on 12/20 chart x order entries of D355 (max 0.217%) and 8/20 of D371 (max 0.300%). This package recomputes the exact propagated u_abs from the pinned producer exact Laurent weights and the certified master-bank comparison errors (the producer's own propagation rule, licensed Symbolica at 1400 bits) and publishes it rounded up (ROUND_CEILING) to 3 significant digits, so the published u_abs is >= the exact propagated u_abs on 20/20 entries of each graph; every central value is identical to the certified producer value. The recomputation reproduces the certification's 12 / 8 shortfall counts, its maximal shortfalls and its 8 quoted exact u_abs samples; verify.py checks the ceiling, the bound and the producer's round-to-nearest relation entry by entry.
- Printed central values carry 50 significant digits (as certified); their half-ULP print rounding (up to 5e-56 absolute on the eps^0 entries) exceeds u_abs on nonzero components, so the printed numbers are exact to 50 significant digits, not to u_abs; u_abs bounds the unrounded contraction. Each entry carries its half-ULP print bound half_ulp_print; use u_abs + half_ulp_print as the uncertainty of the printed number.
- Clean-room numerator certification (GPT 6.3 Astra) is PASS-WITH-FINDINGS: the strict first-shot gate was unmet (a gamma-sandwich ordering bug in the check's own recurrence, fixed globally across all 10 graphs; 40/40 exact D = 4..7 and 80/80 modular matches after the fix, 0 unexplained mismatches); D355 lost blind eligibility through a pre-freeze schema inspection, D371 remained blind.
- Public graph calibration was reached only on D1266 / D1282 (gg, mask 188, same 8-master banks) at 15.07 / 15.00 minimum digits, limited by the public delta (~2e-15); the >= 44-digit calibration on D351 / D368 was skipped because stock RustFlow stops on their line-0 masters (no convergence, then the Taylor step budget max_steps). The high-precision master claim rests on RustFlow's two-profile comparison, a 109-digit independent-route cross-check and the certification's independent 250-digit exact analytic Gauss 2F1 proof of all 8 masters per chart (master-bank contraction against the exact analytic masters: 112.54 / 110.25 minimum digits for D355 / D371; 0 ULP violations).
- Explained physics coincidence below 16 digits: the published one-loop-product graphs D352 and D367 (benchmarks/qqbar-nl0-one-loop-products-stage2) share the exact UV 1/eps^2 double pole with D355 (14.41 digits) and D371 (15.48 digits), while their eps^-1 and eps^0 are completely distinct; this independently corroborates sign, colour, normalisation and chart. The release's full overlap scan finds 0 matches at 16 or more significant digits anywhere in the repository (all 112 hits at 12 digits are these eps^-2 coincidences).
- Scope: single archived500 event; orders eps^-4..eps^0 only (eps^+1 not computed: it would need master order +2 beyond the bank's certified ceiling eps^+1; eps^-8..eps^-5 not printed); bare unaveraged signed doubled Born interference in GeV^-2; full SU(3) graph values (colour C_F C_A), isolated leading-colour coefficients withheld.
- Master bank not shipped (provenance digest only): the 8 sector-188 masters per chart (FamId, FamHeavy), certified eps^-4..eps^+1 at archived500. The producer JSON artifacts compute content_sha256 by a two-key exclusion (content_sha256 and content_sha256_rule), matching their declared rule but not the canonical single-key rule; this release pins their file digests and their declared-rule content digests.
- Producer harvest 2/6: the Md553a7978f q qbar leading-N_c^2 graphs D184, D196, D333 and D331 stay open; the producer's deviations (RustFlow failures on line-0 and 6-line masters, a stopped 6-line bank, an earlier measure label corrected) are disclosed below; none changes a released value.
- The D355 and D371 stable ids appear before this package only without values in the dashboard tables (status not_started); the full overlap scan ran at the package-1 commit (the base revision of this package).

Fast-track independent HEPKit-only certification of D355 and D371 (Gemini 4 Neon, PASS-WITH-FINDINGS), verbatim except the public-text transformations below:

- Producer outward-uncertainty formatting shortfall (minor, physically non-blocking): the producer's contraction script formats u_abs using Symbolica round-to-nearest to_decimal(3) instead of outward ceiling rounding, giving pub_u_abs < exact_propagated_u_abs on 12/20 chart x order entries of D355 (max relative shortfall 0.217%, e.g. 8.22E-88 vs 8.22366E-88 at raw|mu=mt eps^0), 8/20 of D371 (max 0.300%, e.g. 1.41E-102 vs 1.41424E-102 at raw|mu2=1 eps^-3), 9/20 of D1266 (0.141%), and 5/20 of D1282 (0.144%). Non-blocking because exact 250-digit analytic verification of all 8 masters proves true RF error is <= 1.75e-28 * u_abs (FamId-5a) and <= 1.51e-26 * u_abs (FamHeavy-5a), and published 50-digit values agree with exact analytic to 49.34+/49.61+ digits (0 ULP violations > 0.5 ULP).
- Producer canonical content_sha256 rule divergence (non-blocking metadata finding): all four producer JSON artifacts (milestone, prereg, results, masters) match their own declared two-key exclusion rule (excluding both content_sha256 and content_sha256_rule) with 0 privacy hits, but do NOT match the canonical single-key exclusion rule (excluding only content_sha256, as used by Astra c47e3196 and this review).
- Standing clean-room numerator caveat (md553-le6-10graphs-symbolica-numerator-cert-astra.json, c47e3196): PASS-WITH-FINDINGS. Strict first-shot gate was unmet (gamma-sandwich ordering bug fixed globally across all 10 graphs; 40/40 exact D=4..7 and 80/80 modular matches after fix, 0 unexplained mismatches), and D355 lost blind eligibility via pre-freeze schema inspection (D371 remained blind). Input files consumed by the producer run match Astra's certified pins byte-for-byte.
- Standing calibration and scope caveats: D351/D368 >=44-digit public graph calibration was not reached by the producer run (line-0 masters failed in RustFlow); public calibration passed on D1266/D1282 (gg, mask 188) at 15.07/15.00 min digits (limited by public delta ~2e-15; all 32/32 components within combined allowance, all nonzero components within public delta alone). Archived500 kinematic point only. Remaining 4/6 Md553a7978f qqbar leading-Nc^2 graphs (D184, D196, D333, D331) stay open.
- Overlap scan 12-sig-fig explained physics coincidences (0 unexplained hits at 12 or 16 sig figs): two tracked one-loop-product graphs in the repository (benchmarks/qqbar-nl0-one-loop-products-stage2/fixtures/graphs/D352.json and D367.json) share the exact UV 1/eps^2 double pole with D355 (14.41 digits, within D352 uncertainty) and D371 (15.48 digits, within D367 uncertainty), while their eps^-1 and eps^0 orders are completely distinct; 0 overlaps at >=16 sig figs across all 6,247 tracked files (plain + .gz + .xz). This independently corroborates D355/D371 sign, colour, normalisation K, and chart assignment directly in the qqbar channel.
- Environment version note: licensed Python Symbolica wheel metadata in the host archive is symbolica-3.0.3.dist-info while symbolica.__version__ reports '3.0.2' (is_licensed() == True).

Clean-room Symbolica numerator certification of 10 Md553a7978f graphs (GPT 6.3 Astra, PASS-WITH-FINDINGS), verbatim:

- D355 lost blind eligibility. A schema inspection displayed part of its first coefficient rows before the freeze. The other nine coefficient arrays remained sealed. No blind ten-graph certification.
- First predictions missed all ten archived polynomials at every requested dimension. The gamma sandwich recurrence put the contracted gamma before the remaining word. Moving it to the end restores the Clifford identity. No graph-specific fitted corrections.
- Default display truncated the initial serialization. The full manifest was regenerated with lossless round trips before comparison, with identical prediction code.
- The initial repository probe preceded ledger creation. Resource totals cover subsequent metered batches through evidence preparation, excluding final sealing and verification.

Producer milestone (Claude Opus 5.5), failed_or_unmet_first verbatim except the public-text transformations below:

- qqbar harvest 2/6 (D355 FamId, D371 FamHeavy closed, pure HEPKit). D184, D196 (mask 189), D333, D331 (mask 252) OPEN
- D351/D368 graph-level calibration (>= 44 digits) NOT reached: these graphs need the 6 line-0 masters of the 5-line banks (e.g. [1,0,2,0,1,0,0,1], [1,0,1,0,0,1,0,1]). RF on all 14 masters (rf-FamId-5, guard 24) did not converge in 4 refinement attempts and stopped with InsufficientPrecision minimum_bits 756 (1610 CPU-s lost; solve_integrals has no sample cache); with guard 220 (rf-FamId-5g) it stopped after 31 CPU-s with Taylor continuation step budget exhausted (max_steps is not a driver option)
- The calibration that did pass (D1266/D1282, gg, mask 188, same 8-master banks as D355/D371) is limited by the public delta (~2e-15 relative): 15.07 / 15.00 min digits, all components within allowance. The >= 48-digit master claim rests on RF's two-profile comparison (max u_abs 2.2e-80 / 5.0e-80 with a 10x allowance) and a 109-digit independent-route cross-check, NOT on a >= 44-digit public graph calibration
- Priority 2 (D184/D196) not attempted: D184 needs 16 line-0 masters (the failing class). Priority 3: rf-FamId-6b (29 masters of sector 252, all D333 needs, last 2) stalled in RF's single-threaded symbolic-eps eta-family reduction (no Prepared event, 2.6 GiB) and was stopped by the agent at 902 CPU-s. FamHeavy-6 RustRed reduction not run (budget)
- Stretch D1820/D1829 not run (6/6 not reached). D1820 exact weights exist (shares all D184 words)
- Deviations from PREREG (the producer's deviation log): guard_digits 220 retry; bank split to the 8 sector-188 masters; RR chain stopped before FamHeavy-6; 252 bank stopped at 902 CPU-s. RF requested digits 16 as preregistered
- PREV milestone label 'RF measure = exp|mu=mt master units' is wrong: the G0 analytic tadpole shows RF's own measure is RAW (117+ digits; exp hypothesis 0.24 digits)
- the repository HEAD moved during the run (dd3d56de -> e224c0f3, another party); the serving checkout's working-tree status unchanged (64 lines / 83aff241)

## Credits and authorization

- Producer and release packaging (including the outward-ceiling u_abs recomputation): **Claude Opus 5.5**.
- Fast-track independent HEPKit-only cross-model certification: **Gemini 4 Neon** (CERTIFIED release-with-label; fresh-prime checks, 250-digit exact analytic proof of all 8 masters per chart, independent contraction and ULP / outward-u_abs / transport audit, public calibration, repository-wide overlap scan, 4 loud negative controls).
- Clean-room Symbolica numerator certification and colour inventory: **GPT 6.3 Astra** (PASS-WITH-FINDINGS).
- AUTHORIZED for public benchmark release by the fast-track independent HEPKit-only cross-model certification of Gemini 4 Neon (CERTIFIED: release-with-label for both D355 (FamId) and D371 (FamHeavy), orders eps^-4..eps^0) with the mandatory outward-ceiling u_abs formatting at release, and by the clean-room numerator certification of GPT 6.3 Astra cited with its exact status (PASS-WITH-FINDINGS; D355 non-blind, D371 blind). Graph-only release: no master bank is shipped.

## Producer provenance

Producer provenance (Claude Opus 5.5): HEPKit only. Stage 1: RustRed exact reductions of the 5-line FamId and FamHeavy request sets (66 words per graph, 14 masters; fresh-prime probes 6,216 / 6,216 per bank, 0 mismatches) and licensed Symbolica exact Laurent weights with exact witnesses (8 nonzero masters per graph). Stage 2: RustFlow (8e5cb6c) evaluation of the 8 sector-188 masters per chart at archived500 (two-profile comparison, allowance 10 x the comparison error, certified eps^-4..eps^+1) and a licensed Symbolica 1400-bit contraction with a loud certified-ceiling guard. No bespoke C, FLINT, MPFR, libmodibp, PARI/GP or standalone rug physics code. The release recomputes only the exact propagated u_abs (same inputs, same rule, licensed Symbolica) to publish it with outward ceiling rounding. Independent fast-track HEPKit-only certification: Gemini 4 Neon; clean-room numerators: GPT 6.3 Astra.

## Dashboard move

To be applied by the dashboard steward from `catalogue_entries.json`, after the 2 pending moves of `benchmarks/m0d83a1568c-famid-le6-close-d1479-d0811`; not by this commit: **2 x `not_started -> complete (release with label)`**.

- `qqbar-two_loop_born-0`: **390 -> 392 / 639** (+2)
- public two-loop coverage: **2,530 -> 2,532 / 4,482 (56.5%)** (dashboard tables 2,528 + 2 pending), 0 duplicates, 0 key collisions
- family Md553a7978f (n_l^0): **6 -> 8 / 68** public, **60 open**; q qbar **0 -> 2 / 16**
- q qbar leading N_c^2 support: **190 -> 192 / 214** public
- both graphs are `not_started` at base revision `defa9fbd`; key: the composite **(stable_id, cell)**

## Disclosed labels

1. archived500 only: a single archived 500 GeV event (m_t = binary64(173.3) GeV); no other phase-space point. Uncertainties are empirical allowances (10 x the RustFlow two-profile comparison error, propagated linearly) that exclude upstream binary64 kinematic rounding.
2. Full SU(3) bare unaveraged signed doubled Born interference 2 sum_{spins,colours} B^* M_G of each individual graph, in GeV^-2, with unit couplings (g_s = y_t = 1), four-dimensional external states in the 't Hooft-Veltman scheme (D_s = D = 4 - 2 eps) and Feynman gauge; gauge dependent; no cell or amplitude completion; q qbar leading-N_c^2 graphs released as full SU(3) graph values (colour C_F C_A), isolated leading-colour coefficients withheld.
3. Graph orders: eps^-4..eps^0 in 4 charts; eps^-4 and eps^-3 printed as numerical zeros (true leading pole eps^-2); eps^+1 not computed (it would need master order +2 beyond the bank's certified ceiling eps^+1); eps^-8..eps^-5 not printed.
4. u_abs outward ceiling: every published u_abs is the exact propagated u_abs (pinned exact Laurent weights x certified master-bank comparison errors, the producer's rule) rounded up (ROUND_CEILING) to 3 significant digits, so u_abs >= the exact propagated u_abs on 20/20 entries of each graph; u_abs_exact_45d and the producer's round-to-nearest u_abs_producer are printed alongside; central values identical to the certified producer values.
5. Printed values carry 50 significant digits: use u_abs + half_ulp_print as the uncertainty of the printed number; entries flagged numerical_zero (max(|Re|, |Im|) <= u_abs) are zero within u_abs and their residual digits carry no physical precision; Im eps^-2 is a numerical-zero component of both graphs.
6. Clean-room numerator certification (GPT 6.3 Astra, licensed Symbolica): PASS-WITH-FINDINGS; global gamma-sandwich fix across 10 graphs (40/40 exact D = 4..7 and 80/80 modular matches after the fix); D355 non-blind (pre-freeze schema inspection), D371 blind; strict first-shot gate unmet.
7. Calibration and exact proof: public graph calibration passed on D1266 / D1282 (15.07 / 15.00 minimum digits, limited by the public delta); D351 / D368 skipped because stock RustFlow stops on their line-0 masters (Taylor step budget max_steps); plus the certification's independent 250-digit exact analytic Gauss 2F1 proof of all 8 masters per chart (master-bank contraction agreement 112.54 / 110.25 minimum digits for D355 / D371, published 50-digit values 49.34 / 49.61 digits, 0 ULP violations).
8. Explained physics coincidence below 16 significant digits: the published one-loop-product graphs D352 and D367 share the exact UV 1/eps^2 double pole with D355 (14.41 digits) and D371 (15.48 digits); their eps^-1 and eps^0 are completely distinct.
9. HEPKit-only provenance: RustRed exact reductions (fresh-prime probes 6,216 / 6,216 per bank, 0 mismatches), licensed Symbolica exact Laurent weights with exact witnesses, RustFlow master banks (8 sector-188 masters per chart, certified eps^-4..eps^+1) and a licensed Symbolica 1400-bit contraction; no bespoke solver; master bank not shipped (provenance digest only).

Rule: Every graph carries all standing labels plus its additional_labels and the certification's own labels. Both graphs are released with label; none is withheld.

Certification labels (Gemini 4 Neon, required standing labels):

- D355: archived500 kinematic point only (no second independent amplitude kinematic point evaluated); D351/D368 >=44-digit public graph-level calibration unmet (RustFlow blocked on line-0 masters); public graph calibration passed on D1266/D1282 (gg, mask 188, same 8-master banks) at 15.07/15.00 min digits (public delta ~2e-15); High-precision (>108-digit) master certification rests on RustFlow two-profile u_abs (10x allowance, max u_abs 2.15e-80 / 4.98e-80), 109.34/109.39-digit T5/T6 independent-route cross-check, and this review's independent 250-digit closed-form analytic hypergeometric verification of all 8 sector-188 masters (min 110.49 digits FamId-5a, min 108.10 digits FamHeavy-5a); Producer u_abs formatted to 3 sig figs via round-to-nearest (max 0.22%/0.30% below exact propagated u_abs on D355/D371); physically harmless since actual RF error is <= 1.75e-28 / 1.51e-26 of u_abs; Producer JSON content_sha256 follows two-key exclusion (dropping content_sha256 and content_sha256_rule), matching its declared rule but differing from canonical single-key exclusion; Clean-room numerator cert (GPT 6.3 Astra c47e3196): PASS-WITH-FINDINGS; D355 lost blind eligibility via pre-freeze schema inspection, strict first-shot unmet, corrected polynomials matched byte-for-byte on identical input hashes (exact D=4..7 + mod 1000000007/1000000009, 0 residuals)
- D371: archived500 kinematic point only (no second independent amplitude kinematic point evaluated); D351/D368 >=44-digit public graph-level calibration unmet (RustFlow blocked on line-0 masters); public graph calibration passed on D1266/D1282 (gg, mask 188, same 8-master banks) at 15.07/15.00 min digits (public delta ~2e-15); High-precision (>108-digit) master certification rests on RustFlow two-profile u_abs (10x allowance, max u_abs 2.15e-80 / 4.98e-80), 109.34/109.39-digit T5/T6 independent-route cross-check, and this review's independent 250-digit closed-form analytic hypergeometric verification of all 8 sector-188 masters (min 110.49 digits FamId-5a, min 108.10 digits FamHeavy-5a); Producer u_abs formatted to 3 sig figs via round-to-nearest (max 0.22%/0.30% below exact propagated u_abs on D355/D371); physically harmless since actual RF error is <= 1.75e-28 / 1.51e-26 of u_abs; Producer JSON content_sha256 follows two-key exclusion (dropping content_sha256 and content_sha256_rule), matching its declared rule but differing from canonical single-key exclusion; Clean-room numerator cert (GPT 6.3 Astra c47e3196): PASS-WITH-FINDINGS; D371 remained blind, strict first-shot unmet (global gamma-sandwich fix), corrected polynomials matched byte-for-byte on identical input hashes (exact D=4..7 + mod 1000000007/1000000009, 0 residuals)

## Quantity and charts

signed Re and Im of 2 sum_{spins,colours} B^* M_G in GeV^-2, unaveraged, bare, 't Hooft-Veltman (D_s = D = 4 - 2 eps), Feynman gauge, g_s = y_t = 1; q qbar external states as in the exporter

X = K V, K = 2/((16 pi^2)^2 m_t^2), V = sum_r P_r M_r with the exact Laurent weights P_r and the RustFlow masters M_r in the raw measure (d^Dk/(i pi^{D/2}) per loop, m_t = 1, mu = m_t); exp|mu=mt = raw|mu=mt e^{2 gamma_E eps}, so S = exp|mu=mt below. m_t = binary64(173.3) = 3048725841497293/17592186044416 GeV; L = ln(1/m_t^2):

| chart | relation |
|---|---|
| `raw\|mu=mt` | S e^{-2 gamma_E eps} |
| `exp\|mu=mt` | S |
| `raw\|mu2=1` | S e^{(2L - 2 gamma_E) eps} |
| `exp\|mu2=1` | S e^{2 L eps} |

Each entry gives `re`, `im` (50 significant digits, verbatim from the certified producer results), `u_abs` (outward ceiling, 3 significant digits), `u_abs_exact_45d`, `u_abs_producer` (the producer's round-to-nearest print), `half_ulp_print`, `numerical_zero` and `u_rel`. `manifest.json` pins a SHA-256 digest of every graph's numbers and of every complete producer graph record.

Uncertainty: u_abs_exact = |K| sum_k |f_k| sum_r sum_j |P_rj| 10 E_r(n - k - j) with E_r the certified RustFlow comparison errors and f_k the chart factors; published u_abs = ROUND_CEILING(u_abs_exact, 3 significant digits); u_abs_producer = round-to-nearest(u_abs_exact, 3 digits); half_ulp_print = ROUND_CEILING(half-ULP of the 50-digit Re or Im, whichever is larger, 3 digits); numerical_zero: max(|re|, |im|) <= u_abs; u_rel = u_abs / max(|re|, |im|)

## u_abs rounding

The producer printed u_abs by round-to-nearest to 3 significant digits, which fell below the exact propagated u_abs on 12 / 20 entries of D355 (max 0.217%) and 8 / 20 of D371 (max 0.300%), as found by the certification. At release the exact propagated u_abs is recomputed from the same pinned inputs (exact Laurent weights, certified RustFlow comparison errors) with the producer's own rule in licensed Symbolica and published with ROUND_CEILING to 3 significant digits: 0 / 20 shortfalls on each graph. The central values are untouched (the recomputation reproduces them at 50 digits on 80 / 80 components). `verify.py` re-derives, entry by entry, that u_abs = ceil3(u_abs_exact_45d) >= u_abs_exact_45d and that u_abs_producer = round-to-nearest(u_abs_exact_45d), and recounts the producer shortfalls (12 and 8, maxima 0.2171% and 0.2997%).

## Graphs

| graph | cell | lines / mask | chart | master bank | certification | clean-room numerator | orders | Re eps^0 (`exp\|mu=mt`) |
|---|---|---|---|---|---|---|---|---|
| D355 | `qqbar-two_loop_born-0` | 5 / 188 | FamId | 8 sector-188 masters (RustFlow, eps^-4..eps^+1) | Gemini 4 Neon: release-with-label | GPT 6.3 Astra: PASS-WITH-FINDINGS (non-blind) | eps^-4..eps^0 | `-2.314086355528542907432864377358443823367709114e-6` (46 digits) |
| D371 | `qqbar-two_loop_born-0` | 5 / 188 | FamHeavy | 8 sector-188 masters (RustFlow, eps^-4..eps^+1) | Gemini 4 Neon: release-with-label | GPT 6.3 Astra: PASS-WITH-FINDINGS (blind) | eps^-4..eps^0 | `-2.464610606986116249691289227082836347853571559e-6` (46 digits) |

### Additional labels per graph

#### D355

- Five loop lines, top mask 188 (FamId chart); a q qbar leading-N_c^2 graph of Md553a7978f (gauge-top-line); reduces onto the 8 sector-188 masters of the FamId bank (66 exporter words, 14 RustRed masters, 8 nonzero coefficients; exact Laurent witnesses pass).
- Colour (independent q qbar inventory): C_F C_A, imaginary colour weight with N basis N^2 coefficient -1/4 and N^0 coefficient +1/4 (SU(3) value -2); leading N_c^2 support; full SU(3) graph value, isolated leading-colour coefficient withheld.
- Orders eps^-4..eps^0; eps^-4 and eps^-3 are numerical zeros (true leading pole eps^-2) and Im eps^-2 is a numerical-zero component within u_abs.
- u_abs: outward ceiling of the exact propagated u_abs (12 / 20 entries were below it in the producer's round-to-nearest print, max 0.217%).
- Clean-room numerator (GPT 6.3 Astra): PASS-WITH-FINDINGS; non-blind (pre-freeze schema inspection); strict first-shot unmet; corrected polynomials match exactly at D = 4..7 and modulo 1000000007 / 1000000009 (66 requests).
- UV double pole shared with the published one-loop-product graph D352 at 14.41 digits (below 16; eps^-1 and eps^0 distinct).
- Certification (Gemini 4 Neon, fast-track HEPKit-only): PASS-WITH-FINDINGS, release-with-label; q qbar leading N_c^2 support 190 -> 191 / 214.

#### D371

- Five loop lines, top mask 188 (FamHeavy chart); a q qbar leading-N_c^2 graph of Md553a7978f (gauge-top-line); reduces onto the 8 sector-188 masters of the FamHeavy bank (66 exporter words, 14 RustRed masters, 8 nonzero coefficients; exact Laurent witnesses pass).
- Colour (independent q qbar inventory): C_F C_A, imaginary colour weight with N basis N^2 coefficient +1/4 and N^0 coefficient -1/4 (SU(3) value +2); leading N_c^2 support; full SU(3) graph value, isolated leading-colour coefficient withheld.
- Orders eps^-4..eps^0; eps^-4 and eps^-3 are numerical zeros (true leading pole eps^-2) and Im eps^-2 is a numerical-zero component within u_abs.
- u_abs: outward ceiling of the exact propagated u_abs (8 / 20 entries were below it in the producer's round-to-nearest print, max 0.300%).
- Clean-room numerator (GPT 6.3 Astra): PASS-WITH-FINDINGS; blind; strict first-shot unmet; corrected polynomials match exactly at D = 4..7 and modulo 1000000007 / 1000000009 (66 requests).
- UV double pole shared with the published one-loop-product graph D367 at 15.48 digits (below 16; eps^-1 and eps^0 distinct).
- Certification (Gemini 4 Neon, fast-track HEPKit-only): PASS-WITH-FINDINGS, release-with-label; q qbar leading N_c^2 support 191 -> 192 / 214.

## Findings

- (a) Inventory: 2/2 targets released with label (q qbar 2); 0 withheld; first public Md553a7978f q qbar graphs.
- (b) Certification: Gemini 4 Neon CERTIFIED release-with-label (gates G0, G1, G2 PASS; 4 / 4 negative controls fire); clean-room numerators GPT 6.3 Astra PASS-WITH-FINDINGS.
- (c) Master bank (not shipped): 8 sector-188 masters per chart, certified eps^-4..eps^+1, proven against exact analytic Gauss 2F1 forms at 250 digits.
- (d) u_abs: outward ceiling at release, 0 / 20 shortfalls per graph (producer print: 12 / 20 and 8 / 20).
- (e) Explained coincidences below 16 digits: D355 / D352 (14.41) and D371 / D367 (15.48) at eps^-2 only.
- (f) Repository overlap audit: see below.
- (g) Resources: 0 remote runs; 0.00 CHF; release work on 8 pinned cores within a 3,600 CPU-s cap.

## Overlap audit

Full scan of every tracked file at the base revision `defa9fbd` (the package-1 commit; 6255 files: 4564 plain, 1682 gzip, 9 xz; 0 unreadable; 2,627,635,658 bytes decompressed): every printed Re and Im component of the 2 graphs (eps^-4..eps^0, 4 charts; 80 components) against every number token with 12 or more significant digits. **0 signed and 0 unsigned matches at 16 or more significant digits.** All 112 hits at 12 digits are the explained UV double-pole coincidences (D355 eps^-2 Re vs D352: 56; D371 eps^-2 Re vs D367: 56; registry `explained_coincidences_below_16_digits` in `identity.json`, re-derived by `verify.py`); real controls (published D1266 raw|mu=mt eps^0 Re; package-1 D1479 exp|mu=mt eps^0 Re) found 5 times in 5 files; in-worker injections (signed and unsigned, plain, gzip, xz) fire in 8 / 8 workers. The overlap-exception registry is empty. The two stable ids appear only without values in the dashboard tables.

## Public-text transformations

- certification texts that name workspace aliases or worker tags are restated with them written out: the producer's contraction script (for its workspace path), the producer JSON artifacts and the producer run (for the producer's run tag), GPT 6.3 Astra (for the bare reviewer name), the repository (for the serving checkout's alias); no other change
- producer milestone texts are restated with the producer's deviation log (for its file path), the RF measure / RF's own measure (for the RF solver's internal-measure term), the repository HEAD and the serving checkout's working-tree status (for the serving checkout's alias); no other change
- the producer results repeat three of the producer milestone items and are pinned by SHA-256 and content digest in manifest.json; per-graph producer file locations are omitted (the complete producer graph records are pinned by digest)

## Verification

`python3 verify.py` (Python 3 standard library, offline; writes nothing) checks the pins and manifest, schema, identity and counts, labels and disclosures, findings, verbatim value digests, value format, uncertainty flags, the numerical-zero high poles, constants, the exact chart transport, the outward-ceiling u_abs rule entry by entry, the overlap registry and the explained coincidences, the repository guard, public-text hygiene and the summary. `python3 verify.py --inject all` runs every registered negative control and exits 0 only if each one is detected with its predicted diagnostic; `--inject MODE` runs one control and exits 1 when it is detected; an unknown mode exits 2.

Repository guard: inside a checkout, `verify.py` reads the value-bearing benchmark result tables (`results.json`, `release-table.json` and their gzip forms under `benchmarks/`). It fails on a graph record that carries values under one of the 2 (stable_id, cell) keys and on a value of this package printed to more than 16 significant digits in a table that cites neither this package nor the graph's stable id. A built-in self-test confirms that later citations of this package keep the verifier green.

## Files

- `README.md` (this file), `results.json`, `identity.json`, `catalogue_entries.json`, `manifest.json`, `verify.py`, `verification_summary.json`, `MANIFEST.sha256`.
