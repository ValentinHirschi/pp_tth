# M8fe7e9b8b1 batch A crossed FamHeavy: 17 n_l^0 two-loop graphs, gg 13 and qqbar 4 (release with label)

Bare single-graph Born interferences of **17** two-loop n_l^0 graphs of the integral family **M8fe7e9b8b1** in the crossed chart **FamHeavy** (FamId propagators with external legs permuted by perm [0,1,3,2], p3 <-> p4): **13** in `gg-two_loop_born-0` and **4** in `qqbar-two_loop_born-0`, at the archived 500 GeV event, orders eps^-4..eps^0 in 4 charts (raw and exp measure x mu = m_t and mu^2 = 1 GeV^2), with eps^-8..eps^-5 and supplementary eps^1. This is part 1 of the crossed batch A (17 of 35 crossed graphs; FamHeavy 17 of 19). With the 31 FamId graphs of `benchmarks/m8fe7e9b8b1-batchA-22graphs` and `benchmarks/m8fe7e9b8b1-batchA-final9-famid`, **48 of 66** batch A graphs are public. All 17 graphs are **released with label** after an independent cross-model certification (verdict **PASS-WITH-FINDINGS**: 17 release-with-label, 0 plain release, 0 withhold), which also certified all **3** crossed master banks with at most 4-line masters (FamHeavy, FamBeam, FamBeamHeavy) **certified-with-label**.

- Producer: **Claude Opus 5.5** (crossed master banks, exporter numerators, modular IBP reduction of 6 FamHeavy reduction tables, high-precision contraction).
- Independent reviewer: **Gemini 4 Neon**, verdict **PASS-WITH-FINDINGS** (all 5 gates pass): 90,828 / 90,828 independent C++17 GF(p) matrix entries of the 3 crossed banks with 0 mismatches, 137 independent 704-bit C/MPFR ODE runs (66 chart-masters) with 0 shortfalls even at 1x the allowance, all 6 tables (36,244 terms) and 17 graph combinations (5,916 coefficients) with 0 mismatches, a 150-digit audit with 2,040 transport checks and 0 violations, and 5 of 5 loud negative controls. Release steward: Claude Opus 5.5.
- **new_graph_count = 17**: every graph is `not_started` on the dashboard at base revision `581fd680` (dashboard v55); 0 key collisions, 0 published value overlaps with any file in `benchmarks/` (see Zero overlap for 16 disclosed crossing-partner component identities).
- Dashboard move (to be applied by the dashboard steward from `catalogue_entries.json`; not by this commit): **17 x `not_started -> complete (release with label)`**
  - `gg-two_loop_born-0`: **1,526 -> 1,539 / 3,313** (+13)
  - `qqbar-two_loop_born-0`: **364 -> 368 / 639** (+4; 271 open)
  - public two-loop coverage: **2,420 -> 2,437 / 4,482 (54.0% -> 54.4%)**, 0 duplicates, 0 key collisions
  - family M8fe7e9b8b1 (n_l^0): **48 / 140** graphs public after this package (31 before; gg 36 / 98, qqbar 12 / 42), **92 open**
- **Scope**: Scope note: this package publishes the 17 harvested FamHeavy graphs only. The other 18 crossed-chart batch A graphs of M8fe7e9b8b1 (FamHeavy top-238 D2992 and D3032; FamBeam D1848, D1859, D0790, D0810, D297, D308, D3317, D3161, D3164, D3179, D3182; FamBeamHeavy D3289, D3252, D3292, D3256, D3296) remain open and are in active production. With the 31 FamId graphs of benchmarks/m8fe7e9b8b1-batchA-22graphs and benchmarks/m8fe7e9b8b1-batchA-final9-famid, 48 of the 66 batch A graphs are public; 48 of the 140 n_l^0 graphs of M8fe7e9b8b1 are public and 92 remain open.
- Key: the composite **(stable_id, cell)**. Display names are per cell.

## Quantity and charts

Signed Re and Im of 2 sum_{spins,colours} B^* M_G in GeV^-2: unaveraged, bare, 't Hooft-Veltman scheme (D_s = D = 4 - 2 eps), Feynman gauge, g_s = y_t = 1; gg with physical polarisation sums. m_t = binary64(173.3) = 3048725841497293/17592186044416 GeV. S = sum_r R_r M_r with the FamHeavy (crossed) masters M_r. With S the exp|mu=mt Laurent series and L = ln(1/m_t^2):

| chart | producer key | relation |
|---|---|---|
| `raw\|mu=mt` | `raw\|mu=mt` | S e^{-2 gamma_E eps} |
| `exp\|mu=mt` | `hv\|mu=mt` | S |
| `raw\|mu2=1` | `raw\|mu=1` | S e^{(2L - 2 gamma_E) eps} |
| `exp\|mu2=1` | `hv\|mu=1` | S e^{2 L eps} |

`raw` is the plain loop measure d^Dk/(i pi^{D/2}) per loop, `exp` the exponential measure e^{eps gamma_E} d^Dk/(i pi^{D/2}) per loop; the producer and the review labels call the exponential measure `hv` (lower case; a chart name, not a scheme) and write `mu=1` for mu^2 = 1 GeV^2. Each entry gives `re`, `im` (46 significant digits), `u_abs_35d` (35-digit ceiling of the allowance), `u_abs` (printed outward rounding), `u_rel`, `numerical_zero` and the allowance `parts`. eps^-8..eps^-5 are kept as full entries in `vanishing_orders_m8_to_m5` and vanish within `u_abs`. eps^1 is kept as `eps1_beyond_science_orders` (supplementary, informational). All numbers are copied verbatim from the producer's results; only the chart labels are renamed to the public names used by `benchmarks/m8fe7e9b8b1-batchA-22graphs`. `manifest.json` pins a SHA-256 digest of every graph's numbers, both in this layout and re-assembled in the producer's layout.

Allowance: u_abs_35d = ceil35(10 x alias bound + |route A - route B| + propagated master |A - B| + master serialization + half unit of the printed Re and Im + |Decimal - mpmath| + 1e-95 relative). On numerical zeros (re^2 + im^2 <= u^2), u_abs_35d^2 >= re^2 + im^2. The printed u_abs satisfies Decimal(u_abs) >= Decimal.from_float(float(u_abs)) >= Decimal(u_abs_35d). The allowance excludes upstream binary64 kinematic rounding. None of the 17 graphs is an algebraic zero.

## Standing labels (from the certification release record; all 8 apply to every graph)

1. Individual gauge-dependent two-loop n_l^0 graph in Feynman gauge (D_s = D = 4 - 2 eps, 't Hooft-Veltman) evaluated in the FamHeavy crossed chart (perm [0,1,3,2], swapping p3 <-> p4). No amplitude, cell sum, chart completion, or Batch A completion claim (certifies 17 of 35 crossed Batch A graphs: 17/19 FamHeavy; 2 FamHeavy top-238, 11 FamBeam, and 5 FamBeamHeavy graphs remain unharvested; total Batch A coverage with FamId 31 is 48/66).
2. Archived 500 GeV phase-space point only with m_t = binary64(173.3) GeV. Bare, unaveraged signed complex twice Born interference (2 sum_{spins,colours} B^* M_G) in inverse square GeV with unit couplings (g_s = y_t = 1).
3. Four chart conventions: raw|mu=mt, hv|mu=mt (exponential e^{eps gamma_E}-per-loop measure at mu=m_t), raw|mu=1 (mu^2 = 1 GeV^2), and hv|mu=1 (exponential measure at mu^2 = 1 GeV^2). Science orders are eps^-4..eps^0; eps^-8..-5 test vanishing high poles; eps^1 is supplementary.
4. Empirical absolute allowances u_abs include 10x the master aliasing estimate and exclude upstream binary64 kinematic rounding. Printed digits beyond stated u_abs carry no precision claim. Numerical zeros indicate consistency with zero within u_abs; none of the 17 harvested FamHeavy graphs is an algebraic zero.
5. All 3 crossed <=4-line master banks (FamHeavy, FamBeam, FamBeamHeavy; 87 masters per chart) in the pinned producer master bank masters_m8fe7_le4_crossed_hp.json are independently certified with 0 mismatches across 90,828 A_le4 entries recomputed by an independent solver that does not reuse the producer's compiled modular IBP engine and 0 shortfalls (even at 1x allowance) across 66 chart-masters verified by 704-bit C/MPFR Taylor ODE + 448-bit C/MPFR Frobenius extraction. Producer's FamBeam 47.9d (4/60 crossing-invariant masters: i = 31, 63, 68, 69) is definitively proven to be N=20 r=1/1024 Fourier aliasing (jumping to 70.15-70.76d vs the Stage 1 FamId bank at N=18, r=1/32768) and sits inside <= 0.0316 of combined uncertainty.
6. Single-implementation numerator disclosure: fresh independent exporter spot checks (D5521, D5493, D706, D659) reproduce identical exact rational numerator requests with C1 = 0 and max C2 = 9.891e-15 <= 1e-13, but execute the repository's single numerator exporter codebase (no independent second numerator implementation exists). All 6 FamHeavy reduction tables (36,244 terms) and all 17 graph linear combinations (5,916 coefficients) are independently verified with 0 mismatches by a clean-room unpruned C++17 GF(p) solver that does not reuse the producer's compiled modular IBP engine.
7. At 150 decimal digits, 18 numerical-zero components across 9 graphs (D3653, D1274, D363, D3654, D3025, D2735, D5374, D5493, D659) exceed 0.5 ULP relative to producer 100-digit prints due to deep cancellation in numerical zeros; all 18 lie at <= 8.453e-49 of stated u_abs, and exact 100-digit replay reproduces all 896 nonzero printed strings verbatim (0 mismatches) and all 464 zero strings as exact decimal 0.
8. Zero published value overlaps across 3,933 files scanned in benchmarks/ (1,139 .gz opened); stable IDs appear only in non-value census/routing/membership fixtures (gg-factorized-top-current, gg-single-heavy-open-current, qqbar-heavy-bubble-chains).

Rule: Every graph inherits all 8 standing labels plus its per-graph additional_labels. All 17 harvested FamHeavy graphs are cleared for release-with-label using verbatim producer values from the pinned producer results file results_m8fe7_batchA_crossed35.json, and all 3 crossed <=4-line master banks in the pinned producer master bank masters_m8fe7_le4_crossed_hp.json are certified-with-label.

Scope note: this package publishes the 17 harvested FamHeavy graphs only. The other 18 crossed-chart batch A graphs of M8fe7e9b8b1 (FamHeavy top-238 D2992 and D3032; FamBeam D1848, D1859, D0790, D0810, D297, D308, D3317, D3161, D3164, D3179, D3182; FamBeamHeavy D3289, D3252, D3292, D3256, D3296) remain open and are in active production. With the 31 FamId graphs of benchmarks/m8fe7e9b8b1-batchA-22graphs and benchmarks/m8fe7e9b8b1-batchA-final9-famid, 48 of the 66 batch A graphs are public; 48 of the 140 n_l^0 graphs of M8fe7e9b8b1 are public and 92 remain open.

Public-text transformations (internal identifiers replaced by public descriptions; no technical content changed):

- internal producer output alias of the master bank (in standing label 5) -> "in the pinned producer master bank masters_m8fe7_le4_crossed_hp.json"
- internal producer output alias of the results file (in the rule) -> "using verbatim producer values from the pinned producer results file results_m8fe7_batchA_crossed35.json"
- internal library name of the producer's compiled modular IBP engine (in standing label 5) -> "across 90,828 A_le4 entries recomputed by an independent solver that does not reuse the producer's compiled modular IBP engine"
- internal stage alias of the Stage 1 FamId bank (in standing label 5) -> "vs the Stage 1 FamId bank at N=18"
- internal library name of the producer's compiled modular IBP engine (in standing label 6) -> "by a clean-room unpruned C++17 GF(p) solver that does not reuse the producer's compiled modular IBP engine"
- internal repository alias (in standing label 8) -> "across 3,933 files scanned in benchmarks/"
- internal repository alias (in the census additional labels) -> "across benchmarks/)"

## Additional labels per graph (from the certification release record)

#### D2782

`f1f3925e1229c6f74287e65b15cea62a`, `gg-two_loop_born-0`, chart FamHeavy, top lines 4, top mask 212 (reduction table h212), disposition release-with-label. Additional labels:

- Stable id appears only in non-value route/membership fixtures of gg-factorized-top-current and gg-single-heavy-open-current (0 published value overlap across benchmarks/).

#### D5401

`1be31f3189dc9ee3987fccfd9535ab18`, `gg-two_loop_born-0`, chart FamHeavy, top lines 4, top mask 212 (reduction table h212), disposition release-with-label. Additional labels:

- Stable id appears only in non-value route/membership fixtures of gg-factorized-top-current and gg-single-heavy-open-current (0 published value overlap across benchmarks/).

#### D5521

`6e2327d31efc5ad9bcfdca7927f02f3a`, `gg-two_loop_born-0`, chart FamHeavy, top lines 4, top mask 212 (reduction table h212), disposition release-with-label. Additional labels:

- Fresh independent exporter rerun verified identical exact numerator requests (63 words), C1 = 0, C2 = 9.891e-15 <= 1e-13.
- Stable id appears only in non-value route/membership fixtures of gg-factorized-top-current and gg-single-heavy-open-current (0 published value overlap across benchmarks/).

#### D706

`df81138ff4887f81d0604e01aecad028`, `qqbar-two_loop_born-0`, chart FamHeavy, top lines 4, top mask 212 (reduction table h212), disposition release-with-label. Additional labels:

- Fresh independent exporter rerun verified identical exact numerator requests (63 words), C1 = 0, C2 = 2.943e-15 <= 1e-13.
- Stable id appears in non-value census/routing listings of qqbar-heavy-bubble-chains (0 published value overlap across benchmarks/).

#### D1265

`26e7042efd035b1c47b67d75eac32a17`, `gg-two_loop_born-0`, chart FamHeavy, top lines 5, top mask 213 (reduction table h213), disposition release-with-label. Additional labels:

- Stable id appears only in non-value route/membership fixtures of gg-factorized-top-current and gg-single-heavy-open-current (0 published value overlap across benchmarks/).

#### D354

`48150c150a428766dc513532e21fa1dd`, `qqbar-two_loop_born-0`, chart FamHeavy, top lines 5, top mask 213 (reduction table h213), disposition release-with-label. Additional labels:

- Stable id appears in non-value census/routing listings of qqbar-heavy-bubble-chains (0 published value overlap across benchmarks/).

#### D3653

`756e301b96f4b235afc45efa456dfc20`, `gg-two_loop_born-0`, chart FamHeavy, top lines 5, top mask 213 (reduction table h213), disposition release-with-label. Additional labels:

- Contains 2 numerical-zero component(s) exceeding 0.5 ULP between 100-digit print and 150-digit recomputation; all <= 8.453e-49 of stated u_abs and exact under 100-digit replay.
- Stable id appears only in non-value route/membership fixtures of gg-factorized-top-current and gg-single-heavy-open-current (0 published value overlap across benchmarks/).

#### D1274

`e299e8b5e064c5402bc9dce62d37254f`, `gg-two_loop_born-0`, chart FamHeavy, top lines 5, top mask 229 (reduction table h229), disposition release-with-label. Additional labels:

- Directly tested under true -i0 upper-half-plane 704-bit C/MPFR ODE branch flip (NC1 caught loudly: max_rel_shift=14.937203, max_diff/u_abs=5.054e+45).
- Contains 2 numerical-zero component(s) exceeding 0.5 ULP between 100-digit print and 150-digit recomputation; all <= 8.453e-49 of stated u_abs and exact under 100-digit replay.
- Stable id appears only in non-value route/membership fixtures of gg-factorized-top-current and gg-single-heavy-open-current (0 published value overlap across benchmarks/).

#### D363

`f23f2225692afe8a433f57b163abd7b5`, `qqbar-two_loop_born-0`, chart FamHeavy, top lines 5, top mask 229 (reduction table h229), disposition release-with-label. Additional labels:

- Directly tested under true -i0 upper-half-plane 704-bit C/MPFR ODE branch flip (NC1 caught loudly: max_rel_shift=9.360873, max_diff/u_abs=7.285e+45).
- Contains 1 numerical-zero component(s) exceeding 0.5 ULP between 100-digit print and 150-digit recomputation; all <= 8.453e-49 of stated u_abs and exact under 100-digit replay.
- Stable id appears in non-value census/routing listings of qqbar-heavy-bubble-chains (0 published value overlap across benchmarks/).

#### D3654

`f5c0b06f2ef9642d4416f8d92dbf42ac`, `gg-two_loop_born-0`, chart FamHeavy, top lines 5, top mask 229 (reduction table h229), disposition release-with-label. Additional labels:

- Directly tested under true -i0 upper-half-plane 704-bit C/MPFR ODE branch flip (NC1 caught loudly: max_rel_shift=24.908791, max_diff/u_abs=2.203e+46).
- Contains 6 numerical-zero component(s) exceeding 0.5 ULP between 100-digit print and 150-digit recomputation; all <= 8.453e-49 of stated u_abs and exact under 100-digit replay.
- Stable id appears only in non-value route/membership fixtures of gg-factorized-top-current and gg-single-heavy-open-current (0 published value overlap across benchmarks/).

#### D2988

`e8684caa3f396ee0a21c6ad358fd4c0d`, `gg-two_loop_born-0`, chart FamHeavy, top lines 5, top mask 230 (reduction table h230), disposition release-with-label. Additional labels:

- Purely real within u_abs across all science orders (Im = 0 within allowance; NC1 branch-flip discrimination verified on cut-sensitive h229 graphs D1274, D363, D3654).
- Stable id appears only in non-value route/membership fixtures of gg-factorized-top-current and gg-single-heavy-open-current (0 published value overlap across benchmarks/).

#### D3028

`c0ed4906f40eb59e99b727ca8bc8a7bf`, `gg-two_loop_born-0`, chart FamHeavy, top lines 5, top mask 230 (reduction table h230), disposition release-with-label. Additional labels:

- Purely real within u_abs across all science orders (Im = 0 within allowance; NC1 branch-flip discrimination verified on cut-sensitive h229 graphs D1274, D363, D3654).
- Stable id appears only in non-value route/membership fixtures of gg-factorized-top-current and gg-single-heavy-open-current (0 published value overlap across benchmarks/).

#### D3025

`fe75820a3dbd62f4c88fd264fae36459`, `gg-two_loop_born-0`, chart FamHeavy, top lines 5, top mask 214 (reduction table h214), disposition release-with-label. Additional labels:

- Contains 1 numerical-zero component(s) exceeding 0.5 ULP between 100-digit print and 150-digit recomputation; all <= 8.453e-49 of stated u_abs and exact under 100-digit replay.
- Stable id appears only in non-value route/membership fixtures of gg-factorized-top-current and gg-single-heavy-open-current (0 published value overlap across benchmarks/).

#### D2735

`9e2336ee0de6cefb18eef67f9f079752`, `gg-two_loop_born-0`, chart FamHeavy, top lines 5, top mask 244 (reduction table h244), disposition release-with-label. Additional labels:

- Contains 2 numerical-zero component(s) exceeding 0.5 ULP between 100-digit print and 150-digit recomputation; all <= 8.453e-49 of stated u_abs and exact under 100-digit replay.
- Stable id appears only in non-value route/membership fixtures of gg-factorized-top-current and gg-single-heavy-open-current (0 published value overlap across benchmarks/).

#### D5374

`1a4ae7df2c770bc5d9e6dae91ab633ae`, `gg-two_loop_born-0`, chart FamHeavy, top lines 5, top mask 244 (reduction table h244), disposition release-with-label. Additional labels:

- Contains 2 numerical-zero component(s) exceeding 0.5 ULP between 100-digit print and 150-digit recomputation; all <= 8.453e-49 of stated u_abs and exact under 100-digit replay.
- Stable id appears only in non-value route/membership fixtures of gg-factorized-top-current and gg-single-heavy-open-current (0 published value overlap across benchmarks/).

#### D5493

`0d5fcfe929e8095171c49ce8385f3bca`, `gg-two_loop_born-0`, chart FamHeavy, top lines 5, top mask 244 (reduction table h244), disposition release-with-label. Additional labels:

- Fresh independent exporter rerun verified identical exact numerator requests (263 words), C1 = 0, C2 = 2.243e-15 <= 1e-13.
- Contains 1 numerical-zero component(s) exceeding 0.5 ULP between 100-digit print and 150-digit recomputation; all <= 8.453e-49 of stated u_abs and exact under 100-digit replay.
- Stable id appears only in non-value route/membership fixtures of gg-factorized-top-current and gg-single-heavy-open-current (0 published value overlap across benchmarks/).

#### D659

`66d232f8c21ced6d12091e965db696fc`, `qqbar-two_loop_born-0`, chart FamHeavy, top lines 5, top mask 244 (reduction table h244), disposition release-with-label. Additional labels:

- Fresh independent exporter rerun verified identical exact numerator requests (263 words), C1 = 0, C2 = 8.578e-16 <= 1e-13.
- Contains 1 numerical-zero component(s) exceeding 0.5 ULP between 100-digit print and 150-digit recomputation; all <= 8.453e-49 of stated u_abs and exact under 100-digit replay.
- Stable id appears in non-value census/routing listings of qqbar-heavy-bubble-chains (0 published value overlap across benchmarks/).

## Findings of the independent certification (disclosed; none blocks release with label)

- (a) **Crossed chart and partial batch A scope.** FamHeavy = FamId with external legs permuted by **perm [0,1,3,2]** (**p3 <-> p4**). **17 of 35** crossed batch A graphs (**FamHeavy 17 of 19**); with the 31 FamId graphs **48 / 66** batch A graphs are public. Open, in active production: FamHeavy top-238 **D2992, D3032**; **11 FamBeam** (D1848, D1859, D0790, D0810, D297, D308, D3317, D3161, D3164, D3179, D3182); **5 FamBeamHeavy** (D3289, D3252, D3292, D3256, D3296). M8fe7e9b8b1: **48 / 140** public, **92** open.
- (b) **All 3 crossed master banks certified-with-label.** FamHeavy, FamBeam and FamBeamHeavy (87 masters each; perms [0,1,3,2], [1,0,2,3], [1,0,3,2]; Gram matrices exact): **90,828 / 90,828** independent C++17 GF(p) matrix entries (unpruned, fresh 62-bit primes, not reusing the producer's compiled modular IBP engine), **0 mismatches**; **137** independent 704-bit C/MPFR Taylor ODE runs with 448-bit Frobenius extraction verifying **66** chart-masters (29 + 20 + 17), **0 shortfalls even at 1x** the allowance (max 0.0725 of 1x). The producer's FamBeam floor of **47.9** digits (4 of 60 crossing-invariant masters, i = 31, 63, 68, 69) is resolved to **70.15-70.76** digits at N = 18, **r = 1/32768**: pure Fourier aliasing of the N = 20, r = 1/1024 circle (producer differences <= 0.0316 of the combined uncertainty). A true -i0 flow on cone 81 flips the cut-sensitive masters and confirms the physical +i0 branch.
- (c) **Reduction tables and single-implementation exporter.** All **6** FamHeavy tables (**36,244** terms) and all **17** graph combinations (**5,916** coefficients) re-derived by a clean-room unpruned C++17 GF(p) solver (1,079,460 rows per slice, 4 fresh-prime slices): **0 mismatches**. Fresh exporter reruns **4 / 4** (D5521, D5493, D706, D659): identical requests, **C1 = 0**, **max C2 = 9.891e-15**. The numerator exporter is a **single implementation** (standing label 6). All 17 graphs: C1 = 0, C2 <= 9.891e-15.
- (d) **150-digit audit and numerical zeros beyond half a printed unit.** **680** rows (612 requested + 68 eps^1) and 272 high-pole rows, 408 numerical zeros, **0** shortfalls and violations; **2,040 transport checks, 0 violations** (worst 0.0838). **18** numerical-zero components on **9** graphs (D3653 2, D1274 2, D363 1, D3654 6, D3025 1, D2735 2, D5374 2, D5493 1, D659 1) exceed 0.5 ULP versus the 100-digit prints, all at **<= 8.453e-49 x u_abs**; the 100-digit replay reproduces 896 nonzero strings verbatim and 464 zero strings as exact 0.
- (e) **Purely real graphs and negative controls.** **D2988** and **D3028** are purely real within u_abs. Negative controls **5 / 5** loud, including a genuine **-i0** upper-half-plane 704-bit ODE flip on cone 81 caught on the top-229 graphs **D1274** (14.94x), **D363** (9.36x) and **D3654** (24.91x), a wrong crossing map (17 / 17 caught), a tampered IBP coefficient (4 / 4 slices), u_abs minus one unit (680 / 680) and a dropped master.
- (f) **Census listings and crossing-partner identities.** The 13 gg stable_ids appear without values in route and membership fixtures of `benchmarks/gg-factorized-top-current` and `benchmarks/gg-single-heavy-open-current`; the 4 qqbar stable_ids appear without values in census and routing listings of `benchmarks/qqbar-heavy-bubble-chains`. **0** published value overlaps. **16** component identities: Re of eps^-2 of D363, D1274, D1265, D354 equals Re of eps^-2 of their p3 <-> p4 crossing partners D370, D1281, D1255, D344 (different graphs, already public) in all 4 charts; Im and all other orders differ (see Zero overlap).
- (g) **Review parameter refinements and process.** ODE circles N = 16-18 at r = 1/32768 with 448-bit Frobenius extraction (tighter than the producer's circle); review CPU 2,526.03 CPU-s metered against a 2,520 CPU-s cap (+8.53, +0.34%%, from two failed intermediate attempts); producer 6,480.7 CPU-s within its 7,920 CPU-s cap; local only, 0.00 CHF.

Certification summary (Gemini 4 Neon):

- No certification gate R1-R5 failed; all five pass with 0 algebraic mismatches, 0 allowance shortfalls (even at 1x the master allowance), 0 transport and zero-floor violations and 5 of 5 loud negative controls. Verdict PASS-WITH-FINDINGS: all 3 crossed master banks with at most 4-line masters certified-with-label and all 17 harvested FamHeavy graphs authorized for release-with-label (0 plain release, 0 withhold).
- Producer FamBeam 47.9-digit floor (4 of 60 crossing-invariant masters: i = 31, 63, 68, 69) confirmed and resolved: all 4 differences sit at <= 0.0316 of the combined uncertainty, and an independent 704-bit ODE at N = 18, r = 1/32768 raises them to 70.15-70.76 digits against the Stage 1 FamId bank; the floor is pure N = 20, r = 1/1024 Fourier aliasing.
- Single-implementation numerator exporter: fresh reruns of D5521, D5493, D706 and D659 reproduce identical exact numerator requests (C1 = 0, max C2 = 9.891e-15 <= 1e-13) with the repository's single exporter; no second numerator code exists.
- 150-digit half-unit finding: 18 numerical-zero components on 9 graphs exceed half a printed unit; all at <= 8.4527e-49 of u_abs; the 100-digit replay reproduces 896 nonzero strings verbatim and 464 zero strings as exact 0.
- Partial scope: 17 of the 35 crossed batch A graphs (FamHeavy 17 of 19; 48 of 66 batch A with the 31 FamId graphs); D2992, D3032, 11 FamBeam and 5 FamBeamHeavy graphs are out of scope. D2988 and D3028 are purely real within u_abs; the true -i0 branch flip was verified on the cut-sensitive top-229 graphs D1274, D363, D3654.
- Review parameter refinement (N = 16-18 at r = 1/32768, 448-bit Frobenius extraction, 66 chart-masters verified) and a CPU overrun of +8.53 CPU-s (+0.34%) were disclosed by the reviewer.
- The repository advanced by unrelated releases during the review (0 overlap with the 17 graphs); all pinned inputs were unchanged before and after.

Producer disclosures:

- Batch A target 66 of 66 was not met by the producer run: 48 of 66 (31 FamId + 17 crossed). The crossed run harvested 17 of 35; by the preregistered CPU stop rule FamHeavy top-238 (D2992, D3032) was not started, and the 11 FamBeam and 5 FamBeamHeavy graphs were not started (chart order). No crossed chart is complete (FamHeavy 17 of 19).
- Master bank: the FamBeam crossing-invariant masters agreed with the Stage 1 FamId bank to 47.9 digits (< 50) on 4 of 60 compared masters; every difference is within the stated uncertainty and equals the crossed master's own decay-line aliasing digits to within 0.7 digits (alias-limited at N = 20). Resolved by the review (finding b).
- The master flows used N = 20 eps points per route (not 32); the aliasing floor is 47.9 digits in the crossed-release convention (41.2-41.3 digits in the Stage 1 convention), above the preregistered 45 digits.
- The producer's branch control NC1 was a Schwarz-reflection proxy (conjugated masters), not a fresh -i0 flow, and is non-discriminating for D2988 and D3028 (Im = 0 within u_abs). The review ran a genuine -i0 flow (finding e).
- Producer verification: >= 2 fresh primes x 2 fresh eps points per graph on the full unpruned seed system for all 6 reductions (h212, h213, h229, h230, h214, h244): 0 mismatches.
- Process: per-gate CPU caps of the producer run were reallocated (G1 4,300 -> 2,900, G2 3,150 -> 4,550 CPU-s) and the stop rule was applied for top-238; the producer total was 6,480.7 CPU-s. None of this changes any published number.
- Chart naming: the producer keys raw|mu=mt, raw|mu=1, hv|mu=mt and hv|mu=1 are the conventions raw|mu=mt, raw|mu2=1, exp|mu=mt and exp|mu2=1 of this package (hv = e^{eps gamma_E}-per-loop normalised; mu=1 means mu^2 = 1 GeV^2); the numbers are copied verbatim, only the chart labels are renamed.
- Uncertainties exclude upstream binary64 rounding of the archived kinematics.

## Zero overlap

Every Re and Im component of every non-zero entry (544 components) was compared with every number in every file of `benchmarks/` (3936 files, 1139 gzip members decompressed). **0** published value overlaps (no complex entry of the 17 graphs has both Re and Im printed in any other file), **0** dashboard key collisions, **0** shared values between graphs of this package, **0** keys shared with the two FamId packages.

Disclosed crossing-partner identities (16 components, 4 numbers x 4 charts): the real part of the leading non-vanishing pole eps^-2 is shared with the p3 <-> p4 crossing partner, a different graph (different stable_id, tops 213 and 229 exchanged); the imaginary part and all other orders differ.

| graph | cell | top | crossing partner (already public) | partner top | package | shared component |
|---|---|---|---|---|---|---|
| D363 | qqbar-two_loop_born-0 | 229 | D370 (`1a770237fde102ae970480b97a951131`) | 213 | `benchmarks/m8fe7e9b8b1-batchA-22graphs` | Re eps^-2, 4 charts: `-6.699161352812501735694781721038343462990295770e-8` |
| D1274 | gg-two_loop_born-0 | 229 | D1281 (`f8a3e59416fb47dcc0170c298e22b31b`) | 213 | `benchmarks/m8fe7e9b8b1-batchA-final9-famid` | Re eps^-2, 4 charts: `-2.677013974869955745341300711798249847125490148e-8` |
| D1265 | gg-two_loop_born-0 | 213 | D1255 (`43b4574d9b9537f8aedc5ae469a01f77`) | 229 | `benchmarks/m8fe7e9b8b1-batchA-final9-famid` | Re eps^-2, 4 charts: `-2.884540689741158548766992437965037896512214399e-8` |
| D354 | qqbar-two_loop_born-0 | 213 | D344 (`372776e6b6c34852b244134b376cfda5`) | 229 | `benchmarks/m8fe7e9b8b1-batchA-final9-famid` | Re eps^-2, 4 charts: `-7.319947503938492002457166135389348366412768083e-8` |

Outside these identities the closest agreement anywhere is 17 significant digits: 396 numbers in 14 files (pole coefficients of other graphs) agree with a component of 11 of the 17 graphs in 15 to 17 digits and then differ; none of those files mentions any of the 17 stable_ids. `verify.py` repeats this scan when the package sits in the repository tree and requires the coincidences to be exactly the 16 pinned ones.

## Graphs

| display name | cell | stable_id | integral chart | top lines | top mask | reduction table | words | nonzero master coefficients | C2 worst | purely real | components beyond half unit (150 digits) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| D2782 | gg-two_loop_born-0 | `f1f3925e1229c6f74287e65b15cea62a` | FamHeavy | 4 | 212 | h212 | 63 | 8 | 2.6659609085358657e-15 | no | 0 |
| D5401 | gg-two_loop_born-0 | `1be31f3189dc9ee3987fccfd9535ab18` | FamHeavy | 4 | 212 | h212 | 63 | 8 | 3.238779295171442e-15 | no | 0 |
| D5521 | gg-two_loop_born-0 | `6e2327d31efc5ad9bcfdca7927f02f3a` | FamHeavy | 4 | 212 | h212 | 63 | 8 | 9.891082079993648e-15 | no | 0 |
| D706 | qqbar-two_loop_born-0 | `df81138ff4887f81d0604e01aecad028` | FamHeavy | 4 | 212 | h212 | 63 | 8 | 2.942515259624162e-15 | no | 0 |
| D1265 | gg-two_loop_born-0 | `26e7042efd035b1c47b67d75eac32a17` | FamHeavy | 5 | 213 | h213 | 256 | 16 | 1.2555949151844525e-15 | no | 0 |
| D354 | qqbar-two_loop_born-0 | `48150c150a428766dc513532e21fa1dd` | FamHeavy | 5 | 213 | h213 | 295 | 16 | 5.398691718934538e-16 | no | 0 |
| D3653 | gg-two_loop_born-0 | `756e301b96f4b235afc45efa456dfc20` | FamHeavy | 5 | 213 | h213 | 290 | 16 | 4.222009761761741e-15 | no | 2 |
| D1274 | gg-two_loop_born-0 | `e299e8b5e064c5402bc9dce62d37254f` | FamHeavy | 5 | 229 | h229 | 260 | 15 | 1.7573391061655002e-15 | no | 2 |
| D363 | qqbar-two_loop_born-0 | `f23f2225692afe8a433f57b163abd7b5` | FamHeavy | 5 | 229 | h229 | 294 | 15 | 6.182328845196196e-16 | no | 1 |
| D3654 | gg-two_loop_born-0 | `f5c0b06f2ef9642d4416f8d92dbf42ac` | FamHeavy | 5 | 229 | h229 | 290 | 15 | 7.923573275149244e-15 | no | 6 |
| D2988 | gg-two_loop_born-0 | `e8684caa3f396ee0a21c6ad358fd4c0d` | FamHeavy | 5 | 230 | h230 | 294 | 8 | 1.411363038877932e-15 | yes | 0 |
| D3028 | gg-two_loop_born-0 | `c0ed4906f40eb59e99b727ca8bc8a7bf` | FamHeavy | 5 | 230 | h230 | 294 | 8 | 2.4587022113765097e-15 | yes | 0 |
| D3025 | gg-two_loop_born-0 | `fe75820a3dbd62f4c88fd264fae36459` | FamHeavy | 5 | 214 | h214 | 295 | 12 | 1.9458841296770423e-15 | no | 1 |
| D2735 | gg-two_loop_born-0 | `9e2336ee0de6cefb18eef67f9f079752` | FamHeavy | 5 | 244 | h244 | 263 | 18 | 3.4043337581923365e-16 | no | 2 |
| D5374 | gg-two_loop_born-0 | `1a4ae7df2c770bc5d9e6dae91ab633ae` | FamHeavy | 5 | 244 | h244 | 263 | 18 | 1.459663204195937e-15 | no | 2 |
| D5493 | gg-two_loop_born-0 | `0d5fcfe929e8095171c49ce8385f3bca` | FamHeavy | 5 | 244 | h244 | 263 | 18 | 2.243144381356968e-15 | no | 1 |
| D659 | qqbar-two_loop_born-0 | `66d232f8c21ced6d12091e965db696fc` | FamHeavy | 5 | 244 | h244 | 263 | 18 | 8.577518927441411e-16 | no | 1 |

## Verification

    python3 -B verify.py
    python3 -B verify.py --inject all
    python3 -B verify.py --list-injects

`verify.py` uses the Python 3 standard library only, runs offline and writes nothing (it works from a read-only copy). It checks: the MANIFEST and all pins; schema; 17 = 13 gg + 4 qqbar graphs with 0 duplicate keys and the reviewed keys, tops, chart and crossing; dispositions, the master-bank certifications, the credits and the verdict, all 8 standing labels, the rule, the scope note and every graph's additional labels in `results.json`, `verification_summary.json` and this README; findings (a)-(g) with their content (scope numbers and open graphs, bank counts and the FamBeam resolution, table and coefficient counts, exact C2 values and the 4 reruns, 150-digit audit counts and the 18 half-unit components with their bound, purely real graphs and negative controls, census graphs and crossing-partner identities, process numbers); the per-graph value digests in both layouts against digests pinned from the producer results file; 46-digit formatting; outward-rounded `u_abs`, allowance composition and `u_rel`; the zero floor and every `numerical_zero` flag; eps^-8..eps^-5 within allowance; gamma_E (Brent-McMillan) and m_t; exact Decimal chart transport (120 digits) for all 12 ordered chart pairs at every order eps^-8..eps^1 for all 17 graphs (2,040 complex identities); zero overlap (FamId-package keys, internal duplicates, the recorded census and partner identities, and an in-tree scan of all sibling files when available); public-text hygiene; and consistency with `verification_summary.json`. Every run also replays 55 negative controls in memory; each must fail. `--inject MODE` applies one of them and exits 1 with the failing checks; `--inject all` exits 0 only if every control is detected; an unknown mode exits 2.

The high-precision master values are not shipped (pinned in `manifest.json`), so central values are not re-contracted here; everything that does not need them is checked.
