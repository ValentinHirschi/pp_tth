# M0d83a1568c FamId <= 6-line closure: gg D1479 and D0811 (release with label)

Bare single-graph full SU(3) Born interferences of the **2** two-loop n_l^0 graphs **D1479** (7 lines, mask 254, Block 250) and **D0811** (7 lines, mask 223, Block 219) of the integral family **M0d83a1568c** (FamId chart) in `gg-two_loop_born-0`, at the archived 500 GeV event, science orders eps^-4..eps^0 in 4 charts (raw and exp measure x mu = m_t and mu^2 = 1 GeV^2), supplementary eps^+1 for D1479 only (genuinely omitted for D0811), eps^-8..eps^-5 as diagnostic zeros. Produced end to end with HEPKit (RustRed, RustFlow master banks, licensed Symbolica). This closes **Block 250 (2 / 2)**, **Block 219 (3 / 3)** and the **Batch C FamId census on <= 6-line master blocks (13 / 13 = 100.0%)**. Verdict **2/2 release-with-label**; single numerator exporter on both graphs; no master bank shipped.

## failed_or_unmet_first

Release steward (Claude Opus 5.5):

- Single numerator exporter: neither D1479 nor D0811 has an independent clean-room numerator check. Neither graph is covered by the clean-room numerator Waves 1-3 (Wave 3 certifies eight other graphs: D0707, D1232, D1259, D1351, D1402, D1811, D1861, D3633); the certification corrected a dispatch statement that placed them in Wave 3. Both graphs carry the label 'single numerator exporter (no independent clean-room numerator check)'.
- D0811 eps^+1 is genuinely omitted, not released: its exact R_r(eps) valuation is -3 on the master [1,0,0,1,1,0,0,0,0,0,0] (exact leading rational coefficient nonzero), so eps^+1 would need master order +4 > +3, beyond the certified master range eps^-4..eps^+3. D0811 is released for eps^-4..eps^0 only; D1479 (valuation -2) for the primary science orders eps^-4..eps^0 plus the supplementary eps^+1.
- Scope: a single kinematic point archived500 (m_t = binary64(173.3) GeV); Feynman-gauge bare unaveraged signed doubled Born interference in GeV^-2; certified master orders eps^-4..eps^+3 only, unused master tails above eps^+3 uncertified; the empirical allowances exclude upstream binary64 kinematic rounding.
- Fast-track certification scope: the certification independently verified the exact Laurent quotients and witnesses (Python Fraction and licensed Symbolica), a 250-digit contraction and all 148,068 (D1479) and 166,840 (D0811) stored fresh-prime residues; the upstream RustRed reductions and RustFlow master banks were audited by SHA-256 and provenance only, without re-running RustRed selection or RustFlow transport.
- Carried producer disclosure: on 2 D0811 numerical-zero entries (Im eps^-3 in two charts) the parity with the 185-digit historical reference is 2.68e-150 x u_abs, above the preregistered 1e-150 x u_abs (absolute 2.7e-201, the 640-bit floor); the certification's independent 250-digit contraction confirms 0 violations. No released value is affected.
- Printed u_abs is the producer's 6-significant-digit rounding of its allowance (copied verbatim, no outward adjustment); the certification's independent recomputation agrees within a ratio of 0.99999773 to 1.0000032 (D1479) and 0.99999808 to 1.0000037 (D0811), so a printed u_abs may lie up to 2.3e-6 relative below the recomputed allowance.
- Master banks not shipped (provenance digests only): the Block 250 v3 bank (38 masters) plus 9 Batch C1 subsector masters for D1479, and the Block 219 v2 masters of the Batch C5 bank (32 nonzero) for D0811. The Batch C1 bank certification is PASS-WITH-FINDINGS and the Batch C5 bank certification is a qualified individual release (its literal C3 carry-forward fails).
- The certification is PASS-WITH-FINDINGS; it also discloses harness reruns and a CPU-accounting caveat (metered 345.81 CPU-s, honest upper bound 920.12 CPU-s, below its 1,800 CPU-s cap). Producer deviations (post-preregistration compile and print-precision changes of the contraction binary, a literal transport-threshold miss on the D3687 control only, unrelated batch items) are disclosed below; none changes a released value.
- The D1479 and D0811 stable ids already appear without values in open-target listings of two earlier M0d83a1568c packages (Batch C1, Batch C2), in one topology-route fixture of benchmarks/gg-factorized-top-current and in the dashboard tables (status not_started); none is value-bearing. This release's full overlap scan at 059a3f16 found 0 signed and 0 unsigned matches at 16 or more significant digits (0 hits even at 12 digits).

Fast-track independent HEPKit-only certification of D1479 and D0811 (Gemini 4 Neon, PASS-WITH-FINDINGS), verbatim except the public-text transformations below:

- CRITICAL PROVENANCE CORRECTION (clean-room numerators): Contrary to the dispatch brief's statement that D1479 and D0811 numerators are certified in Wave 3 (a801f776...), the clean-room numerator Wave 3 milestone (a801f776...) certifies 8 OTHER graphs (D0707, D1232, D1259, D1351, D1402, D1811, D1861, D3633). Neither D1479 (edb41dd8...) nor D0811 (7ab5982c...) appears in Waves 1-3 or any other clean-room numerator certification milestone. Both graphs retain single-exporter numerator provenance (wave1_exact_numerators) and MUST carry the explicit 'single numerator exporter (no independent clean-room numerator check)' label on release-with-label.
- LIMIT (D0811 eps^+1 omitted, verified genuine): D0811 has exact R_r(eps) valuation -3 on 1 master(s) ([1, 0, 0, 1, 1, 0, 0, 0, 0, 0, 0]; exact leading rational coefficient verified nonzero in Python Fraction and licensed Symbolica 3.0.3), so eps^+1 genuinely requires master order +4 beyond the certified master bank range [-4, +3] and is rightly omitted (-4..0 only). D1479 has exact R_r(eps) valuation -2 and is certified through eps^+1 (-4..+1; primary science range -4..0 plus supplementary +1).
- SCOPE (banks, single phase-space point & master tail): D1479 uses 38 nonzero masters from certified S250v3 (d56522a9..., Gemini 4 Neon certification PASS) plus 9 subsector masters (systems C, L, H229, S183) from certified C1 (masters_batchC_hp.json, 0c4fbb85..., GPT 6.3 Astra certification PASS-WITH-FINDINGS); D0811 uses 32/32 nonzero masters from certified C5 (masters_batchC5_hp.json, d13f400d..., GPT 6.3 Astra certification: Qualified individual releases). Certification applies strictly to single point archived500 (m_t = binary64(173.3) GeV), Feynman-gauge bare unaveraged signed doubled Born interference in GeV^-2, certified master orders [-4, +3] only; empirical allowances exclude binary64 kinematic rounding and unused master tails > +3 remain uncertified.
- FAST-TRACK SCOPE (no re-run of RustRed selection or RustFlow ODEs): Under the fast-track zero-cold-compile mandate (0 Cargo builds), this review independently verified exact Fraction + licensed Symbolica 3.0.3 Laurent quotients/witnesses, independent 250-digit mpmath contraction/ULP/outward-uncertainty/transport, all 148,068 (D1479) and 166,840 (D0811) stored fresh-prime residues (+ 282 and 192 licensed Symbolica 3.0.3 Zp polynomial evaluations covering 47/47 and 32/32 nonzero masters), full repo-wide value overlap scan at e224c0f3, and 4/4 loud negative controls. Upstream RustRed af92d53d ff/points reductions and certified master banks were audited by SHA-256 and provenance without re-running RustRed selection or RustFlow ODE transport.
- CARRIED PRODUCER DISCLOSURES (the producer milestone, 7951cb38...): Producer's literal prereg threshold miss on 2 D0811 numerical-zero entries (2.68e-150 x u_abs vs 1e-150 x u_abs against 185-digit rrc reference; absolute 2.7e-201 at 640-bit floor) and D3687 control numerical-zero chart-transport floor (7.0e-110 on zero orders -4..-1) confirmed to have zero scientific impact; independent 250-digit contraction confirms 0 ULP, 0 zero-floor, 0 outward-uncertainty, and 0 chart-transport violations on D1479 and D0811.
- NOTE (repository HEAD moved externally, zero writes by review): the repository HEAD advanced externally from ba8ad904 to e224c0f3 (benchmarks: add m0d83a1568c-block249-close-d0707-d1811, closing Block 249 5/5) while the serving checkout's working-tree status remained strictly unchanged (64 lines, sha256 83aff241...); full G2 overlap scan ran against e224c0f3 (6,247 tracked files, 2.63 GB, 0 overlaps).
- OPERATIONAL DISCLOSURES (harness iterations & forkserver CPU accounting): Three early G1 runs exited on Python harness issues (int_max_str_digits, Symbolica coefficient_list shape, GCD-reduced polynomial degree assertion), followed by two re-runs to fix the factor-of-i convention and module-level mp.mp.dps=250 initialization before bank parsing. First G2 overlap scan ran with Python 3.14 forkserver empty worker globals (immediately caught via id_files=0) and was re-run with an explicit Pool initializer + in-worker positive injection control (id_files=7, 0 value-bearing). Because RUSAGE_CHILDREN excludes forkserver grandchildren, both metered CPU (345.8089 s) and the honest wall*6 upper bound (920.12 s, still well below the 1,800 CPU-s hard cap) are disclosed.

Producer results (Claude Opus 5.5), failed_or_unmet_first verbatim:

- UNMET (prereg G1 b, literal): D0811 parity with the 185-digit rrc reference on numerical-zero entries is |diff| = 2.68e-150 x u_abs (2 entries, order -3 im on two charts), above the preregistered 1e-150 x u_abs; absolute diff 2.7e-201 = 6e-199 of the graph's largest value (640-bit floor). Nonzero entries agree to all 185 digits (relative diff 0). Post-hoc normalisation noted, threshold not changed
- UNMET (prereg G1 c, literal, control only): D3687 chart-transport recomputation (exp|mu2=1, raw charts from exp|mu=mt) differs by up to 7.0e-110 relative to max(|value|, u_abs) on numerical-zero orders -4..-1 (absolute ~1e-201, i.e. the 640-bit floor relative to the order 0/1 values); D1479 (5.3e-185) and D0811 (4.1e-152) pass. Zero-floor violations: 0 on all three graphs
- LIMIT: D0811 certified through eps^0 only (series valuation -3 with masters certified on -4..+3); Wave-1 rrc's D0811 eps^+1 used master order +4 and is withdrawn here
- LIMIT (precision): certified uncertainty is set by the bank allowances (u_rel orders -4..0 up to the values listed per graph), not by the 640-bit arithmetic

Producer milestone, items not repeated above (release-steward summary; the complete milestone is pinned by digest):

- DEVIATION (code, from the producer milestone): the HEPKit contraction binary received two compile fixes after the preregistration hash (trait import; exact zero test) and then a print-precision change (60 -> 185 significant digits, plus a lower-exponent guard in the decimal renderer) so that the 1e-150 parity criterion is testable; the final source and binary digests are pinned in the producer results.
- NOTE (parity reference, from the producer milestone): the 1e-150 parity was tested against a print-only copy of the Wave-1 contraction (one changed line: 185 printed digits) run on the Wave-1 series; it is a historical reference only, never a producer; no standalone rug code is used in production.
- UNRELATED BATCH ITEMS (release-steward summary): the same producer milestone records out-of-memory failures of three 7-line q qbar and M0d83a1568c selections, a single submitted cluster pilot and three held submissions, and a cluster sizing deviation; they concern other graphs and do not touch D1479 or D0811.
- NOTE (cost, from the producer milestone): its CHF figures are estimates without an invoice-level figure; this release made 0 remote runs and spent 0.00 CHF.

## Credits and authorization

- Producer and release packaging: **Claude Opus 5.5**.
- Fast-track independent HEPKit-only cross-model certification: **Gemini 4 Neon** (PASS-WITH-FINDINGS; exact Laurent quotients and witnesses, 250-digit contraction, 148,068 and 166,840 fresh-prime residues with 0 mismatches, repository-wide overlap scan, loud negative controls).
- Independent colour inventory: **GPT 6.3 Astra**; its clean-room numerator Wave 3 does not cover D1479 or D0811 (single numerator exporter).
- AUTHORIZED for public benchmark release by the fast-track independent HEPKit-only cross-model certification of Gemini 4 Neon (PASS-WITH-FINDINGS; D1479 and D0811 release-with-label, D1479 orders eps^-4..eps^0 plus supplementary eps^+1, D0811 orders eps^-4..eps^0 with eps^+1 genuinely omitted), with the mandatory label single numerator exporter (no independent clean-room numerator check) on both graphs. Graph-only release: no master bank is shipped.

## Producer provenance

Producer provenance (Claude Opus 5.5): HEPKit only. RustRed af92d53d exact Q(d) reductions (Wave 1, re-verified at two fresh 62-bit primes: 148,068 and 166,840 residues, 0 mismatches) -> licensed Symbolica 394f6e16 exact truncated Laurent quotients with exact witnesses (47 / 47 and 32 / 32 nonzero masters, 0 mismatches) -> 640-bit Symbolica Float/Complex contraction against the certified master banks, master orders read only on eps^-4..eps^+3. No bespoke C, FLINT, MPFR, libmodibp, PARI/GP or standalone rug physics code in production; the Wave-1 contraction appears only as a historical parity reference. Independent fast-track HEPKit-only certification: Gemini 4 Neon.

## Dashboard move

To be applied by the dashboard steward from `catalogue_entries.json`; not by this commit: **2 x `not_started -> complete (release with label)`**.

- `gg-two_loop_born-0`: **1,608 -> 1,610 / 3,313** (+2)
- public two-loop coverage: **2,528 -> 2,530 / 4,482 (56.4%)** (dashboard tables at the base revision, no pending package moves), 0 duplicates, 0 key collisions
- family M0d83a1568c (n_l^0): **124 -> 126 / 164** public, **38 open**
- Block 250 (census group G3:250: D3687, D1479): **1 -> 2 / 2 = 100.0%**; Block 219 (G3:219: D309, D1861, D0811): **2 -> 3 / 3 = 100.0%**
- Batch C FamId census on <= 6-line master blocks: **11 -> 13 / 13 = 100.0%** (the 3 FamId graphs outside the census blocks, D0761, D1839 and D279, stay open)
- both graphs are `not_started` at base revision `059a3f16`; key: the composite **(stable_id, cell)**

## Disclosed labels

1. archived500 only: a single archived 500 GeV event (m_t = binary64(173.3) GeV); no other phase-space point. Uncertainties are empirical allowances that exclude upstream binary64 kinematic rounding.
2. Full SU(3) bare unaveraged signed doubled Born interference 2 sum_{spins,colours} B^* M_G of each individual graph, in GeV^-2, with unit couplings (g_s = y_t = 1), four-dimensional external states in the 't Hooft-Veltman scheme (D_s = D = 4 - 2 eps) and Feynman gauge; gauge dependent; no cell or amplitude completion; no leading-colour claim.
3. single numerator exporter (no independent clean-room numerator check): D1479 and D0811 are not covered by the clean-room numerator Waves 1-3; their numerators come from one exporter only.
4. Graph orders: D1479 eps^-4..eps^0 (primary science) plus supplementary eps^+1 (minimal R_r(eps) valuation -2); D0811 eps^-4..eps^0 only, eps^+1 genuinely omitted (R_r(eps) valuation -3 on [1,0,0,1,1,0,0,0,0,0,0] requires master order +4 > +3); eps^-8..eps^-5 printed as diagnostic numerical zeros.
5. Certified master orders eps^-4..eps^+3 only; unused master tails above eps^+3 are uncertified. Master banks not shipped (provenance digests only). Release covers graph values only.
6. HEPKit-only provenance: RustRed af92d53d exact reductions, licensed Symbolica (394f6e16) exact truncated Laurent quotients with exact witnesses, and a 640-bit Symbolica contraction against the certified master banks; no bespoke solver and no standalone rug code in production.
7. Fast-track certification scope (Gemini 4 Neon): exact Laurent quotients and witnesses, an independent 250-digit contraction and all 148,068 (D1479) and 166,840 (D0811) stored fresh-prime residues verified independently; upstream RustRed and RustFlow audited by SHA-256 and provenance without re-running.
8. Use the printed absolute uncertainties u_abs (the producer's 6-significant-digit rounding, within 2.3e-6 relative of the certification's recomputation); entries flagged numerical_zero (max(|Re|, |Im|) <= u_abs) are zero within u_abs and their residual digits carry no physical precision.

Rule: Every graph carries all standing labels plus its additional_labels and the certification's own labels. Both graphs are released with label; none is withheld.

Certification labels (Gemini 4 Neon):

- D1479: single numerator exporter (wave1_exact_numerators; NOT in Wave 3 a801f776 or any clean-room numerator milestone); certified through eps^+1 (-4..0 primary, +1 supplementary; max R pole order 2); 7-line graph top (mask 254) reducing onto certified 6-line Block 250 v3 (38 masters) + C1 <=5-line subsectors (9 masters); single-point archived500, m_t = binary64(173.3) GeV, bare unaveraged signed doubled Born interference in GeV^-2; pure-HEPKit reduction and contraction (RustRed af92d53d + licensed Symbolica 394f6e16); fast-track independent certification; closes 2/2 = 100.0% of M0d83a1568c Block 250 and completes 100% of M0d83a1568c FamId <= 6-line (with D0811)
- D0811: single numerator exporter (wave1_exact_numerators; NOT in Wave 3 a801f776 or any clean-room numerator milestone); eps^+1 omitted (verified genuine: exact R(eps) pole order 3 requires master order +4 beyond certified [-4, +3]); 7-line graph top (mask 223) reducing onto certified 6-line Block 219 v2 (32/32 masters in C5 bank); single-point archived500, m_t = binary64(173.3) GeV, bare unaveraged signed doubled Born interference in GeV^-2; pure-HEPKit reduction and contraction (RustRed af92d53d + licensed Symbolica 394f6e16); fast-track independent certification; closes 3/3 = 100.0% of M0d83a1568c Block 219 and completes 100% of M0d83a1568c FamId <= 6-line (with D1479)

## Quantity and charts

signed Re and Im of 2 sum_{spins,colours} B^* M_G in GeV^-2, unaveraged, bare, 't Hooft-Veltman (D_s = D = 4 - 2 eps), Feynman gauge, g_s = y_t = 1; gg: physical polarisation sums as in the exporter (calibrated against the public opposite-beam-reference values)

X = K (Im S, -Re S), K = 2/((16 pi^2)^2 m_t^2), S = sum_r R_r M_r in exp|mu=mt master units (e^{eps gamma_E} d^Dk/(i pi^{D/2}) per loop, m_t = 1). m_t = binary64(173.3) = 3048725841497293/17592186044416 GeV; L = ln(1/m_t^2):

| chart | relation |
|---|---|
| `raw\|mu=mt` | S e^{-2 gamma_E eps} |
| `exp\|mu=mt` | S |
| `raw\|mu2=1` | S e^{(2L - 2 gamma_E) eps} |
| `exp\|mu2=1` | S e^{2 L eps} |

Each entry gives `re`, `im` (185 significant digits), `u_abs` (6 significant digits), `route_AB`, `numerical_zero` and `u_rel`, copied verbatim from the producer results; the vanishing orders eps^-8..eps^-5 carry the same fields. `manifest.json` pins a SHA-256 digest of every graph's numbers and of every complete producer graph record.

Uncertainty: u_abs = K sum_k |f_k| sum_r |rho| (10 x alias + |A - B| + (|re| + |im|) 10^-(digits-1)) + |route A - route B| (bank allowances); values printed to 185 significant digits and u_abs to 6 significant digits (producer rounding), route_AB = |route A - route B|; numerical_zero: max(|re|, |im|) <= u_abs; u_rel = u_abs / max(|re|, |im|)

## u_abs rounding

The printed u_abs is the producer's 6-significant-digit rounding, copied verbatim (no outward adjustment in this package). The certification's independent 250-digit recomputation of the allowance agrees within a ratio of 0.99999773 to 1.0000032 (D1479) and 0.99999808 to 1.0000037 (D0811); a strict bound is obtained by multiplying u_abs by 1.00001.

## Graphs

| graph | cell | lines / mask | chart | master bank | certification | clean-room numerator | orders | Re eps^0 (`exp\|mu=mt`) |
|---|---|---|---|---|---|---|---|---|
| D1479 | `gg-two_loop_born-0` | 7 / 254 | FamId | Block 250 v3 (38 masters, 6 lines) plus 9 Batch C1 subsector masters (<= 5 lines); 47 nonzero master coefficients, all in the certified banks | Gemini 4 Neon: PASS-WITH-FINDINGS | single numerator exporter | eps^-4..eps^+1 | `7.051012533655846077121535338326239702476984787e-6` (46 digits) |
| D0811 | `gg-two_loop_born-0` | 7 / 223 | FamId | Block 219 v2 (Batch C5 bank); 32 nonzero master coefficients, 32 / 32 in the certified bank | Gemini 4 Neon: PASS-WITH-FINDINGS | single numerator exporter | eps^-4..eps^0 | `-1.684510268771756289049384362332535480986134210e-5` (46 digits) |

### Additional labels per graph

#### D1479

- Seven loop lines, top mask 254 (census group G3:250); reduces onto the certified 6-line Block 250 v3 masters (38) plus 9 Batch C1 subsector masters (<= 5 lines): 47 nonzero master coefficients, 0 outside the certified banks (844 exporter words, 81 RustRed masters).
- eps^+1 released as a supplementary order: the minimal R_r(eps) valuation is -2, so eps^-4..eps^+1 need master orders only through eps^+3 (certified).
- gg colour support (independent inventory): full, gauge, gauge_N1, gauge_N3; full SU(3) graph value, no leading-colour claim.
- Certification (Gemini 4 Neon, fast-track HEPKit-only): PASS-WITH-FINDINGS, release-with-label; single numerator exporter (no independent clean-room numerator check).
- Closes Block 250 of M0d83a1568c (2 / 2 = 100.0%, with D3687) and, together with D0811, completes every M0d83a1568c FamId graph of the Batch C census on <= 6-line master blocks (13 / 13).

#### D0811

- Seven loop lines, top mask 223 (census group G3:219); reduces onto the certified Block 219 v2 masters of the Batch C5 bank: 32 nonzero master coefficients, 32 / 32 in the bank, 0 outside (886 exporter words, 86 RustRed masters).
- eps^+1 genuinely omitted: the exact R_r(eps) valuation is -3 on the master [1,0,0,1,1,0,0,0,0,0,0] (exact leading rational coefficient nonzero), so eps^+1 would need master order +4 > +3; producer and certification both reject that order by a loud guard.
- gg colour support (independent inventory): full, gauge, gauge_N3; full SU(3) graph value, no leading-colour claim.
- Certification (Gemini 4 Neon, fast-track HEPKit-only): PASS-WITH-FINDINGS, release-with-label; single numerator exporter (no independent clean-room numerator check).
- Producer disclosure: on 2 numerical-zero entries (Im eps^-3, two charts) the parity with the 185-digit historical reference is 2.68e-150 x u_abs (preregistered 1e-150 x u_abs; absolute 2.7e-201); the certification's 250-digit contraction finds 0 violations.
- Closes Block 219 of M0d83a1568c (3 / 3 = 100.0%, with D309 and D1861) and, together with D1479, completes every M0d83a1568c FamId graph of the Batch C census on <= 6-line master blocks (13 / 13).

## Findings

- (a) Inventory: 2/2 targets released with label (gg 2); 0 withheld.
- (b) Certification: Gemini 4 Neon PASS-WITH-FINDINGS (fast-track HEPKit-only; gates G1 and G2 PASS; D1479 and D0811 release-with-label).
- (c) Master banks (not shipped): Block 250 v3 and Batch C1 (D1479), Batch C5 Block 219 v2 (D0811), certified eps^-4..eps^+3; 0 masters outside the certified banks.
- (d) Clean-room numerators: none (single numerator exporter on both graphs; not covered by Waves 1-3).
- (e) Closures: Block 250 2 / 2, Block 219 3 / 3, Batch C FamId census on <= 6-line master blocks 13 / 13.
- (f) Repository overlap audit: see below.
- (g) Resources: 0 remote runs; 0.00 CHF; release work on 8 pinned cores within a 3,600 CPU-s cap.

## Overlap audit

Full scan of every tracked file at the base revision `059a3f16` (6247 files: 4556 plain, 1682 gzip, 9 xz; 0 unreadable; 2,627,379,346 bytes decompressed): every printed nonzero Re and Im component of the 2 graphs (science orders, D1479's eps^+1 and the printed vanishing orders, 4 charts; 128 components) against every number token with 12 or more significant digits. **0 signed and 0 unsigned matches at 16 or more significant digits**, and 0 hits even at 12 digits; real control (published D3687 exp|mu=mt eps^0 Re) found 5 times in 2 files; in-worker injections (signed and unsigned, plain, gzip, xz) fire in 8 / 8 workers. The overlap-exception registry in `identity.json` is empty. The two stable ids appear only without values (14 file mentions: open-target listings of the Batch C1 and Batch C2 packages, one topology-route fixture of benchmarks/gg-factorized-top-current and the dashboard tables).

## Public-text transformations

- certification and producer texts that name workspace aliases or worker tags are restated with them written out: the clean-room numerator Wave 3 milestone (for its workspace path), Gemini 4 Neon certification and GPT 6.3 Astra certification (for the certifying agents' version tags), the producer milestone (for its file name), the repository HEAD and the serving checkout's working-tree status (for the serving checkout's alias); no other change
- the producer milestone carries workspace scripts, cluster job names and unrelated batch items; its items that concern D1479 and D0811 are given verbatim from the producer results, the rest as a release-steward summary. The complete milestone and results are pinned by SHA-256 and content digest in manifest.json
- per-graph producer file locations are omitted (the complete producer graph records are pinned by digest in manifest.json)

## Verification

`python3 verify.py` (Python 3 standard library, offline; writes nothing) checks the pins and manifest, schema, identity and counts, labels and disclosures, findings, verbatim value digests, value format, uncertainty flags, zero floors and high poles, constants, the exact chart transport, the u_abs rounding record, the (empty) overlap registry, the repository guard, public-text hygiene and the summary. `python3 verify.py --inject all` runs every registered negative control and exits 0 only if each one is detected with its predicted diagnostic; `--inject MODE` runs one control and exits 1 when it is detected; an unknown mode exits 2.

Repository guard: inside a checkout, `verify.py` reads the value-bearing benchmark result tables (`results.json`, `release-table.json` and their gzip forms under `benchmarks/`). It fails on a graph record that carries values under one of the 2 (stable_id, cell) keys and on a value of this package printed to more than 16 significant digits in a table that cites neither this package nor the graph's stable id. A built-in self-test confirms that later citations of this package keep the verifier green.

## Files

- `README.md` (this file), `results.json`, `identity.json`, `catalogue_entries.json`, `manifest.json`, `verify.py`, `verification_summary.json`, `MANIFEST.sha256`.
