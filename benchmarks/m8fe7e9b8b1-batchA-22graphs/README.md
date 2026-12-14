# M8fe7e9b8b1 batch A FamId: 22 n_l^0 two-loop graphs, gg 17 and qqbar 5 (release with label)

Bare single-graph Born interferences of **22** two-loop n_l^0 graphs of the integral family **M8fe7e9b8b1** (chart FamId): **17** in `gg-two_loop_born-0` and **5** in `qqbar-two_loop_born-0`, at the archived 500 GeV event, orders eps^-4..eps^0 in 4 charts (raw and exp measure x mu = m_t and mu^2 = 1 GeV^2), with eps^-8..eps^-5 and supplementary eps^1. They are the batch A tops with at most 4-line masters that were not in the earlier package `benchmarks/m8fe7e9b8b1-batchA-final9-famid`; together the two packages make **31 of 31** FamId graphs with at most 4-line masters of M8fe7e9b8b1 public. All 22 graphs are **released with label** after a three-model review (final verdict **PASS-WITH-FINDINGS**: 22 release-with-label, 0 plain release, 0 withhold).

- Producer: **Claude Opus 5.5** (exporter numerators, modular IBP reduction of 9 reduction tables, high-precision contraction with the 87-master bank of Stage 1).
- Initial independent review: **GPT 6.3 Astra**, verdict **FAIL** (withhold all 22) on one calibration gate only: D2783 reached 14.967 and 14.999 digits vs scale against an unrounded 15.0-digit threshold. The review stated that this is a threshold failure without evidence of a wrong normalization or an uncovered published discrepancy; its reduction, master, audit and control gates passed.
- Independent third-model adjudication and certification: **Gemini 4 Neon**, verdict **PASS-WITH-FINDINGS** (all 5 gates pass; 22 release-with-label): it reproduced the D2783 measurement exactly, showed that the threshold was not calibrated against D2783's own published binary64 floor (14.69-14.71 digits), established a new 45-digit qqbar public calibration (D387, D390) and re-verified matrix, tables, masters, audit and transport independently. Release steward: Claude Opus 5.5.
- **new_graph_count = 22**: every graph is `not_started` on the dashboard at base revision `125eaaed` and in none of the four pending packages before it; 0 key collisions, 0 value overlaps with any file in `benchmarks/` (see Zero overlap).
- Dashboard move (to be applied by the dashboard steward from `catalogue_entries.json`, after the pending moves of `benchmarks/m0d83a1568c-batchB-5line-9graphs`, `benchmarks/m0d83a1568c-batchA-crossed19`, `benchmarks/m0d83a1568c-batchB2-5line-10graphs` and `benchmarks/m8fe7e9b8b1-batchA-final9-famid`; not by this commit): **22 x `not_started -> complete (release with label)`**
  - `gg-two_loop_born-0`: **1,508 -> 1,525 / 3,313** (+17)
  - `qqbar-two_loop_born-0`: **358 -> 363 / 639** (+5; 276 open)
  - public two-loop coverage: **2,396 -> 2,418 / 4,482 (53.5% -> 54.0%)**, 0 duplicates, 0 key collisions
  - family M8fe7e9b8b1 (n_l^0): **31 / 140** graphs public after this package (9 before; gg 23 / 98, qqbar 8 / 42), **109 open**
- **Scope**: Concurrent-release scope note: standing label 1 was written before the remaining 9 FamId graphs with at most 4-line masters (D0784, D0806, D1255, D1281, D2915, D2918, D291, D304, D344) were published separately in benchmarks/m8fe7e9b8b1-batchA-final9-famid (commit 125eaaed). This package covers the other 22 of the 31 FamId graphs with at most 4-line masters; together the two packages make 31 of 31 of these graphs of M8fe7e9b8b1 public. The 35 crossed-chart batch A graphs (FamHeavy 19, FamBeam 11, FamBeamHeavy 5) remain open, and 109 of the 140 n_l^0 graphs of M8fe7e9b8b1 remain open in total.
- Key: the composite **(stable_id, cell)**. Display names are per cell.

## Quantity and charts

Signed Re and Im of 2 sum_{spins,colours} B^* M_G in GeV^-2: unaveraged, bare, 't Hooft-Veltman scheme (D_s = D = 4 - 2 eps), Feynman gauge, g_s = y_t = 1; gg with physical polarisation sums. m_t = binary64(173.3) = 3048725841497293/17592186044416 GeV. With S the exp|mu=mt Laurent series and L = ln(1/m_t^2):

| chart | producer key | relation |
|---|---|---|
| `raw\|mu=mt` | `raw\|mu=mt` | S e^{-2 gamma_E eps} |
| `exp\|mu=mt` | `hv\|mu=mt` | S |
| `raw\|mu2=1` | `raw\|mu=1` | S e^{(2L - 2 gamma_E) eps} |
| `exp\|mu2=1` | `hv\|mu=1` | S e^{2 L eps} |

`raw` is the plain loop measure d^Dk/(i pi^{D/2}) per loop, `exp` the exponential measure e^{eps gamma_E} d^Dk/(i pi^{D/2}) per loop; the producer and the review labels call the exponential measure `hv` (lower case; a chart name, not a scheme) and write `mu=1` for mu^2 = 1 GeV^2. Each entry gives `re`, `im` (46 significant digits), `u_abs_35d` (35-digit ceiling of the allowance), `u_abs` (printed outward rounding), `u_rel`, `numerical_zero` and the allowance `parts`. eps^-8..eps^-5 are kept as full entries in `vanishing_orders_m8_to_m5` and vanish within `u_abs`. eps^1 is kept as `eps1_beyond_science_orders` (supplementary, informational). All numbers are copied verbatim from the producer's results; only the chart labels are renamed to the public names used by `benchmarks/m8fe7e9b8b1-batchA-final9-famid`. `manifest.json` pins a SHA-256 digest of every graph's numbers, both in this layout and re-assembled in the producer's layout.

Allowance: u_abs_35d = ceil35(10 x alias bound + |route A - route B| + propagated master |A - B| + master serialization + half unit of the printed Re and Im + |Decimal - mpmath| + 1e-95 relative). On numerical zeros (re^2 + im^2 <= u^2), u_abs_35d^2 >= re^2 + im^2. The printed u_abs satisfies Decimal(u_abs) >= Decimal.from_float(float(u_abs)) >= Decimal(u_abs_35d). The allowance excludes upstream binary64 kinematic rounding. D1821 and D1830 are algebraic zeros: every entry is an exact zero with zero allowance.

## Standing labels (from the adjudication release record; all 8 apply to every graph)

1. Individual gauge-dependent two-loop n_l^0 graph in Feynman gauge (D_s = D = 4 - 2 eps, 't Hooft-Veltman). No amplitude, cell sum, or family completion claim (covers 22 of 31 FamId <=4-line graphs; 9 FamId and 35 crossed-chart Batch A graphs remain open).
2. Archived 500 GeV phase-space point only with m_t = binary64(173.3) GeV. Bare, unaveraged signed complex twice Born interference (2 sum_{spins,colours} B^* M_G) in inverse square GeV with unit couplings (g_s = y_t = 1).
3. Four chart conventions: producer keys raw|mu=mt, hv|mu=mt (exponential e^{eps gamma_E}-per-loop measure at mu=m_t), raw|mu=1 (mu^2 = 1 GeV^2), and hv|mu=1 (exponential measure at mu^2 = 1 GeV^2). Science orders are eps^-4 through eps^0; eps^-8..-5 test vanishing high poles; eps^1 is supplementary.
4. Empirical absolute allowances include 10x the master aliasing estimate and exclude upstream binary64 kinematic rounding. Printed digits beyond stated u_abs carry no precision claim. Numerical zeros mean consistency with zero within allowance; only D1821 and D1830 vanish algebraically.
5. End-to-end public calibration verified on both channels: gg (D5541, D2783 vs gg-nl0-two-loop-self-energy-42) and 45-digit qqbar (D387, D390 vs m0d83a1568c-batchA-25graphs, mapped to M8fe7 lines {2,7,6}, agreeing to 45.37d and 45.63d vs scale, < 4.25e-46, and <= 0.102 of combined u_abs). Prior GPT 6.3 Astra independent review D2783 finding explicitly disclosed: D2783 finite real part reaches 14.966876d (raw|mu=mt, pull 0.550) and 14.999081d (exp|mu=mt, pull 0.492; max gluon pull 0.5786 <= 1.0), passing the programme's calibrated binary64 standard (>= 13.5d entrywise, >= 14.0d vs scale, pull <= 1.0); D2783's own published binary64 uncertainty floor sits at 14.69-14.71d.
6. Numerator exporter cross-checks share one implementation (no independent second numerator code). Modular IBP reduction of A_le4_M8fe7 (30,276 entries) and all 9 tables / 22 graphs (49,888 table terms + 7,656 graph coefficients) is independently verified using an unpruned C++ GF(p) solver that does not reuse the producer's compiled modular IBP engine.
7. Producer Stage 1 master circle shares 16 interleaved route-A points across routes; independent 704-bit C/MPFR Taylor ODE verification of all 44 closed-cone masters (13 targeted representative masters including cut-sensitive and high-cancellation sectors, max ratio 0.0269 of 10x allowance) and GPT 6.3 Astra's 87-master pass record confirm zero shortfalls.
8. At 150 decimal digits, 32 components across 7 graphs (D2741, D3053, D3643, D3661, D5046, D5119, D665) differ from the 100-digit prints by more than 0.5 ULP due to cancellation in numerical zeros; exact 100-digit replay reproduces all 1,760 printed strings verbatim, and all 32 components lie at <= 7.344e-40 of u_abs.

Rule: Every graph inherits all 8 standing labels plus its per-graph additional_labels. All 22 graphs are cleared for release-with-label using verbatim producer values from the pinned producer results file results_m8fe7_batchA_famid31.json.

Concurrent-release scope note: standing label 1 was written before the remaining 9 FamId graphs with at most 4-line masters (D0784, D0806, D1255, D1281, D2915, D2918, D291, D304, D344) were published separately in benchmarks/m8fe7e9b8b1-batchA-final9-famid (commit 125eaaed). This package covers the other 22 of the 31 FamId graphs with at most 4-line masters; together the two packages make 31 of 31 of these graphs of M8fe7e9b8b1 public. The 35 crossed-chart batch A graphs (FamHeavy 19, FamBeam 11, FamBeamHeavy 5) remain open, and 109 of the 140 n_l^0 graphs of M8fe7e9b8b1 remain open in total.

Public-text transformations (internal identifiers replaced by public descriptions; no technical content changed):

- internal reviewer task tag of the initial review (in standing label 5) -> "Prior GPT 6.3 Astra independent review D2783 finding"
- internal stage tag of the producer's first run (in standing label 7) -> "Producer Stage 1 master circle"
- internal stage tag of the producer's first run (in the D1830 additional label) -> "Original Stage 1 exporter"
- unqualified reviewer name (in standing label 7) -> "and GPT 6.3 Astra's 87-master pass record"
- internal library name of the producer's compiled modular IBP engine (in standing label 6) -> "is independently verified using an unpruned C++ GF(p) solver that does not reuse the producer's compiled modular IBP engine."
- internal repository alias (in the census additional labels) -> "across benchmarks/)"
- internal producer output path (in the rule) -> "using verbatim producer values from the pinned producer results file results_m8fe7_batchA_famid31.json."

## Additional labels per graph (from the adjudication release record)

#### D1821

`afdc671d077932f9c0822b7cfc760e12`, `gg-two_loop_born-0`, top lines 4, top mask 197, disposition release-with-label. Additional labels:

- Algebraic zero in exact Q(eps) reduction at archived500 (verified 0/87 masters across all 4 fresh prime slices).

#### D1830

`a6096d4770a41f93d5ebf2da51ab7434`, `gg-two_loop_born-0`, top lines 4, top mask 197, disposition release-with-label. Additional labels:

- Algebraic zero in exact Q(eps) reduction at archived500 (verified 0/87 masters across all 4 fresh prime slices).
- Original Stage 1 exporter C2 was 1.660e-13 (> 1e-13); independent fresh exporter rerun reproduces identical exact numerator requests with C1 = 0 and C2 = 1.0763e-14 <= 1e-13.

#### D2802

`5b406c7d5fbff2b5f2efc40f9371811c`, `gg-two_loop_born-0`, top lines 4, top mask 212, disposition release-with-label. Additional labels:

- none beyond the 8 standing labels.

#### D5635

`ceda5475c88a4d631a0f0ad399ea7ffc`, `gg-two_loop_born-0`, top lines 4, top mask 212, disposition release-with-label. Additional labels:

- none beyond the 8 standing labels.

#### D5640

`08c1afb56ee50a6de6363e194f9e8c4a`, `gg-two_loop_born-0`, top lines 4, top mask 212, disposition release-with-label. Additional labels:

- none beyond the 8 standing labels.

#### D726

`55dac56fcc855f0f8a939b534a6c65d2`, `qqbar-two_loop_born-0`, top lines 4, top mask 212, disposition release-with-label. Additional labels:

- Stable id appears in non-value census/routing listings of qqbar-heavy-bubble-chains (0 published value overlap across benchmarks/).

#### D0722

`881265a91cad18b5cdd979e7d5f11a08`, `gg-two_loop_born-0`, top lines 4, top mask 197, disposition release-with-label. Additional labels:

- none beyond the 8 standing labels.

#### D0734

`7f170aac7bc29e557ba5d7f02e9c9c74`, `gg-two_loop_born-0`, top lines 4, top mask 197, disposition release-with-label. Additional labels:

- none beyond the 8 standing labels.

#### D185

`d4a8b8d41bdc8cb37884903945aa38ce`, `qqbar-two_loop_born-0`, top lines 4, top mask 197, disposition release-with-label. Additional labels:

- Stable id appears in non-value census/routing listings of qqbar-heavy-bubble-chains (0 published value overlap across benchmarks/).

#### D197

`43eb040d46806fb33597d610ec58ee3a`, `qqbar-two_loop_born-0`, top lines 4, top mask 197, disposition release-with-label. Additional labels:

- Stable id appears in non-value census/routing listings of qqbar-heavy-bubble-chains (0 published value overlap across benchmarks/).

#### D1775

`69d6a5e46f42aa61b751ae9b3f9325d2`, `gg-two_loop_born-0`, top lines 4, top mask 198, disposition release-with-label. Additional labels:

- none beyond the 8 standing labels.

#### D1786

`7af5d401f19658bb040eb271b6ff71f4`, `gg-two_loop_born-0`, top lines 4, top mask 198, disposition release-with-label. Additional labels:

- none beyond the 8 standing labels.

#### D3661

`821399414838a721bdea02fb29dc17f8`, `gg-two_loop_born-0`, top lines 5, top mask 213, disposition release-with-label. Additional labels:

- Contains 4 numerical-zero component(s) exceeding 0.5 ULP between 100-digit print and 150-digit recomputation; all <= 7.344e-40 of stated u_abs and exact under 100-digit replay.

#### D370

`1a770237fde102ae970480b97a951131`, `qqbar-two_loop_born-0`, top lines 5, top mask 213, disposition release-with-label. Additional labels:

- Stable id appears in non-value census/routing listings of qqbar-heavy-bubble-chains (0 published value overlap across benchmarks/).

#### D3053

`00be68924160314e9968afc211d38d43`, `gg-two_loop_born-0`, top lines 5, top mask 214, disposition release-with-label. Additional labels:

- Contains 4 numerical-zero component(s) exceeding 0.5 ULP between 100-digit print and 150-digit recomputation; all <= 7.344e-40 of stated u_abs and exact under 100-digit replay.

#### D3643

`80c7e1a152ff2b59340efe8b42f5e100`, `gg-two_loop_born-0`, top lines 5, top mask 229, disposition release-with-label. Additional labels:

- Contains 8 numerical-zero component(s) exceeding 0.5 ULP between 100-digit print and 150-digit recomputation; all <= 7.344e-40 of stated u_abs and exact under 100-digit replay.

#### D2897

`92fe18e5d2db46126bd8f180520ff43f`, `gg-two_loop_born-0`, top lines 5, top mask 230, disposition release-with-label. Additional labels:

- none beyond the 8 standing labels.

#### D2900

`cd061fdad08ffb022634c986ada6de7f`, `gg-two_loop_born-0`, top lines 5, top mask 230, disposition release-with-label. Additional labels:

- none beyond the 8 standing labels.

#### D2741

`e254016a304c10f1e15d29e21b751240`, `gg-two_loop_born-0`, top lines 5, top mask 244, disposition release-with-label. Additional labels:

- Contains 4 numerical-zero component(s) exceeding 0.5 ULP between 100-digit print and 150-digit recomputation; all <= 7.344e-40 of stated u_abs and exact under 100-digit replay.

#### D5046

`36fcfad3610e7f8fc90f9dc9afc97afc`, `gg-two_loop_born-0`, top lines 5, top mask 244, disposition release-with-label. Additional labels:

- Contains 4 numerical-zero component(s) exceeding 0.5 ULP between 100-digit print and 150-digit recomputation; all <= 7.344e-40 of stated u_abs and exact under 100-digit replay.

#### D5119

`2c3f1ea7013ca00754dd8fbbf51c9d34`, `gg-two_loop_born-0`, top lines 5, top mask 244, disposition release-with-label. Additional labels:

- Contains 4 numerical-zero component(s) exceeding 0.5 ULP between 100-digit print and 150-digit recomputation; all <= 7.344e-40 of stated u_abs and exact under 100-digit replay.

#### D665

`a804e0a8862e808365261a149230a586`, `qqbar-two_loop_born-0`, top lines 5, top mask 244, disposition release-with-label. Additional labels:

- Contains 4 numerical-zero component(s) exceeding 0.5 ULP between 100-digit print and 150-digit recomputation; all <= 7.344e-40 of stated u_abs and exact under 100-digit replay.
- Stable id appears in non-value census/routing listings of qqbar-heavy-bubble-chains (0 published value overlap across benchmarks/).

## Findings of the three-model review (disclosed; none blocks release with label)

- (a) **Prior GPT 6.3 Astra D2783 finding, adjudicated.** The initial review returned **FAIL** (withhold all 22) because the finite real part of the gg calibrator D2783 reached **14.966876** digits vs scale in `raw|mu=mt` (absolute difference 1.663752483392223371e-21, published uncertainty 3.0237087466644772e-21, **pull = 0.550**) and **14.999081** digits in `exp|mu=mt` (1.930725609041991671e-21, 3.9248432778992766e-21, **pull = 0.492**) against an unrounded 15.0-digit threshold; the maximum gluon public pull is **0.5786 <= 1.0** and D5541 reaches 15.43 digits vs scale (pull 0.300). D2783's own published binary64 uncertainty floor sits at **14.69-14.71** digits vs scale, so the 15.0-digit threshold (a one-decimal rounding of 14.967 in the Stage 1 record) was not calibrated. Under the programme's calibrated binary64 standard (**>= 13.5 digits entrywise, >= 14.0 digits vs scale, pull <= 1.0**) D2783 (13.56 digits entrywise) and D5541 pass. Gemini 4 Neon reproduced the measurement exactly and authorized release with label.
- (b) **New end-to-end 45-digit qqbar public calibration.** D387 and D390 of `benchmarks/m0d83a1568c-batchA-25graphs` map into M8fe7e9b8b1 lines **{2,7,6}** (GL(2,Z) plus shift X = [0,-1,0,0,1,0], Y = [-1,0,0,0,0,0]); freshly exported, independently reduced (0 mismatches on 4 fresh prime slices) and contracted at 150 digits, they agree with the published values to **45.372** digits vs scale (D387, max scaled discrepancy **4.242e-46**, **diff/u_comb = 0.1015**) and **45.629** digits (D390, **2.349e-46**, **diff/u_comb = 0.1017**). 33 shared masters agree with the M0d83a1568c bank to at least 53.67 digits.
- (c) **Exact algebraic zeros and the D1830 exporter check.** **D1821** and **D1830** vanish algebraically (0 of 87 master coefficients on all 4 fresh prime slices). D1830's original **Stage 1** exporter cross-check had **C2 = 1.660e-13** (> 1e-13); an independent fresh rerun reproduced all 290 exact numerator requests with **C1 = 0** and **C2 = 1.0763e-14 <= 1e-13**. The other 21 graphs have C2 <= 9.008844713190067e-14 (D0722), C1 = 0. The numerator exporter is a **single implementation** (standing label 6).
- (d) **Numerical-zero components beyond half a printed unit.** At 150 digits, **32** components across **7** graphs (D2741, D3053, D3643, D3661, D5046, D5119, D665; per graph D3661 4, D3053 4, D3643 8, D2741 4, D5046 4, D5119 4, D665 4) differ from the 100-digit prints by more than 0.5 ULP, from cancellation in numerical zeros. The 100-digit replay reproduces **1,760 / 1,760** printed strings verbatim, and every one of the 32 lies at **<= 7.344e-40 x u_abs** (largest 7.3435794781319536e-40), **0** shortfalls.
- (e) **Census listings without values.** The **5** qqbar stable_ids (D726, D185, D197, D370, D665) appear in non-value census and routing listings of `benchmarks/qqbar-heavy-bubble-chains`; the 17 gg stable_ids appear only in graph-definition and membership fixtures of `benchmarks/gg-factorized-top-current` and `benchmarks/gg-single-heavy-open-current`; all 22 are listed without values in `benchmarks/m8fe7e9b8b1-batchA-final9-famid`. Published value overlap: **0**.
- (f) **Scope and concurrent release.** 22 of the 31 FamId graphs with at most 4-line masters; the remaining 9 are in `benchmarks/m8fe7e9b8b1-batchA-final9-famid` (`125eaaed`), so together **31 / 31**; the **35** crossed-chart batch A graphs remain open (**109 / 140** graphs of M8fe7e9b8b1 open after this package).
- (g) **Independent verification.** Reduction matrix A_le4 (30,276 comparisons) and all 9 tables (49,888 table terms, 7,656 graph coefficients) re-derived with an unpruned C++ GF(p) solver that does not reuse the producer's compiled modular IBP engine, with fresh 62-bit primes: **0 mismatches**. Independent 704-bit C/MPFR Taylor ODE: all 44 closed-cone masters (13 targeted) with 0 shortfalls (max 0.0269 of 10x the allowance); the initial review's 87-master pass had 0 shortfalls. 150-digit audit: 792 + 88 + 352 rows, 552 numerical zeros, 0 shortfalls, 0 outward-rounding, zero-floor or high-pole violations, **2,640 transport checks, 0 violations** (worst 0.0831). Negative controls **4 of 4** loud in both reviews.

Initial review summary (GPT 6.3 Astra):

- R1 fails the strict unrounded scale threshold. D2783 finite real part on both routes reaches 14.9668760564 digits in raw|mu=mt and 14.9990808891 in exp|mu=mt. Both round to 15.0 at one decimal. Published uncertainties cover both residuals.
- No direct quark match was an outdated premise. Two public quark graphs now map to this family. Both were checked in addition to the requested quark controls.
- D1830 original C2 exceeds 1e-13. Fresh export reproduces the rational requests and passes at 1.07633e-14. The numerator implementation is shared.
- 32 components on seven graphs exceed half a printed unit. All lie within their allowances. No shortfalls or zero-floor violations.
- Withhold all 22 under the common calibration gate. This is a threshold failure without evidence of a wrong normalization or an uncovered published discrepancy.

Adjudication summary (Gemini 4 Neon):

- No adjudication gate R1-R5 failed; all five pass under the programme's calibrated thresholds.
- The initial review's R1 FAIL on D2783 was reproduced exactly (14.9668760564 digits in raw|mu=mt, pull 0.5502; 14.9990808891 digits in exp|mu=mt, pull 0.4919; max gluon public pull 0.5786 <= 1.0). D2783's own published binary64 uncertainty floor is 14.69-14.71 digits, so an unrounded 15.0-digit scale threshold was uncalibrated; under the consistent binary64 standard (>= 13.5 digits entrywise, >= 14.0 digits vs scale, pull <= 1.0) D2783 and D5541 pass.
- New end-to-end 45-digit qqbar calibration: D387 (45.372 digits, 4.242e-46, 0.1015 of the combined allowance) and D390 (45.629 digits, 2.349e-46, 0.1017) map into M8fe7e9b8b1 lines {2,7,6}.
- D1830's original Stage 1 exporter C2 = 1.660e-13 exceeded 1e-13; an independent fresh export reproduces all 290 exact numerator requests with C1 = 0 and C2 = 1.0763e-14. D1830 is an algebraic zero. The numerator exporter remains single-implementation.
- 32 components across 7 graphs exceed half a printed unit between the 100-digit prints and a 150-digit recomputation; the 100-digit replay reproduces all 1,760 printed strings, and every component lies at <= 7.344e-40 of its u_abs (0 shortfalls).
- Parameter refinement of the independent ODE circle (N = 24 at r = 1/16384 in two closed-cone batches) after one cancelled multi-threaded attempt; all 44 closed-cone masters and all 13 targeted masters verified with 0 shortfalls.
- Scope: only the 22 FamId graphs with at most 4-line masters at the archived point; five qqbar stable_ids appear in non-value census and routing files of qqbar-heavy-bubble-chains (0 published value overlaps).
- During the adjudication the repository advanced by one unrelated release (benchmarks/m0d83a1568c-batchB2-5line-10graphs, 0 overlap with the 22 graphs); all pinned inputs were unchanged before and after.

Producer disclosures:

- The producer run harvested 22 of the 31 FamId graphs with at most 4-line masters (17 gg + 5 qqbar; 16 new and 6 from Stage 1). The other 9 (D0784, D0806, D1255, D1281, D291, D2915, D2918, D304, D344) were not harvested in that run because of exporter cost; they were computed in a later run and are published in benchmarks/m8fe7e9b8b1-batchA-final9-famid.
- Exporter C2: D1830 (Stage 1 export, reused read-only) has C2 = 1.66e-13 > 1e-13; it is an algebraic zero (all reduction coefficients vanish). The other 21 graphs have C2 <= 9.01e-14; C1 = 0 mismatches on all 22 (finding c).
- Stage 1 qqbar calibration was unmet at the time: no public qqbar-two_loop_born-0 graph had been mapped into the M8fe7e9b8b1 propagator set; gg calibration (D5541, D2783) was met. The qqbar calibration was established later by the reviews through D387 and D390 (finding b).
- Stage 1 master circle: the preregistered N = 16 circle alone had a worst measured aliasing of 31.6 digits; 16 interleaved route-A points were added to form a uniform 32-point circle (final aliasing floor 68.7 digits). The interleaved half has no route-B duplicate (standing label 7).
- Verification depth is the required minimum: 2 fresh verification primes x 2 fresh eps points (23/3001, -37/5003) per reduction job, full unpruned seed system, 0 mismatches on all 9 jobs (22 graphs, including the 6 Stage 1 reductions).
- Reduction of R_r(eps): groups 214 (D3053) and 230 (D2897, D2900) used exact rational assembly; D370 (group 213b) used direct modular reconstruction; both methods are fresh-prime verified (0 mismatches).
- Producer negative control NC4: on D5541 the i0 conjugation changes values only at 1.7e-144 because its masters are real at this point, so that one variant has no discriminating power; scale 173.3 and scale 2 fail loudly on both calibrators and the i0 conjugation fails on D2783.
- Chart naming: the producer keys raw|mu=mt, raw|mu=1, hv|mu=mt and hv|mu=1 are the conventions raw|mu=mt, raw|mu2=1, exp|mu=mt and exp|mu2=1 of this package (hv = e^{eps gamma_E}-per-loop normalised; mu=1 means mu^2 = 1 GeV^2); the numbers are copied verbatim, only the chart labels are renamed.
- Process: per-gate CPU caps of the producer run were reallocated and some sub-caps were exceeded (disclosed in the producer record); D1775's exact numerators were reused read-only from Stage 1. None of this changes any published number.
- Uncertainties exclude upstream binary64 rounding of the archived kinematics.

## Zero overlap

Every Re and Im component of every non-zero entry (532 values) was compared with every number in every file of `benchmarks/` (3920 files, 1139 gzip members decompressed): **0** value overlaps (agreement in 25 or more significant digits), **0** dashboard key collisions, **0** shared values between graphs of this package, **0** keys shared with `benchmarks/m8fe7e9b8b1-batchA-final9-famid`. The closest agreement anywhere is 17 significant digits: 350 numbers in 21 files (pole coefficients of other graphs with other stable_ids, mostly related n_l^0 and n_l^1 graphs) agree with a component of 13 of the 22 graphs in 15 to 17 digits and then differ; none of those files mentions any of the 22 stable_ids. `verify.py` repeats this scan when the package sits in the repository tree.

## Graphs

| display name | cell | stable_id | integral chart | top lines | top mask | words | nonzero master coefficients | C2 worst | exact zero | components beyond half unit (150 digits) |
|---|---|---|---|---|---|---|---|---|---|---|
| D1821 | gg-two_loop_born-0 | `afdc671d077932f9c0822b7cfc760e12` | FamId | 4 | 197 | 290 | 0 | 7.757482565541084e-15 | yes | 0 |
| D1830 | gg-two_loop_born-0 | `a6096d4770a41f93d5ebf2da51ab7434` | FamId | 4 | 197 | 290 | 0 | 1.6601884993388823e-13 | yes | 0 |
| D2802 | gg-two_loop_born-0 | `5b406c7d5fbff2b5f2efc40f9371811c` | FamId | 4 | 212 | 63 | 8 | 4.9237936714750764e-15 | no | 0 |
| D5635 | gg-two_loop_born-0 | `ceda5475c88a4d631a0f0ad399ea7ffc` | FamId | 4 | 212 | 63 | 8 | 2.786341419835351e-15 | no | 0 |
| D5640 | gg-two_loop_born-0 | `08c1afb56ee50a6de6363e194f9e8c4a` | FamId | 4 | 212 | 63 | 8 | 1.944818975936749e-15 | no | 0 |
| D726 | qqbar-two_loop_born-0 | `55dac56fcc855f0f8a939b534a6c65d2` | FamId | 4 | 212 | 63 | 8 | 5.310038065819065e-16 | no | 0 |
| D0722 | gg-two_loop_born-0 | `881265a91cad18b5cdd979e7d5f11a08` | FamId | 4 | 197 | 187 | 5 | 9.008844713190067e-14 | no | 0 |
| D0734 | gg-two_loop_born-0 | `7f170aac7bc29e557ba5d7f02e9c9c74` | FamId | 4 | 197 | 187 | 5 | 8.255258151427355e-14 | no | 0 |
| D185 | qqbar-two_loop_born-0 | `d4a8b8d41bdc8cb37884903945aa38ce` | FamId | 4 | 197 | 237 | 5 | 1.3424936766994235e-15 | no | 0 |
| D197 | qqbar-two_loop_born-0 | `43eb040d46806fb33597d610ec58ee3a` | FamId | 4 | 197 | 237 | 5 | 5.85992575854708e-16 | no | 0 |
| D1775 | gg-two_loop_born-0 | `69d6a5e46f42aa61b751ae9b3f9325d2` | FamId | 4 | 198 | 290 | 1 | 1.1988395870736501e-15 | no | 0 |
| D1786 | gg-two_loop_born-0 | `7af5d401f19658bb040eb271b6ff71f4` | FamId | 4 | 198 | 290 | 1 | 2.0748226025949674e-15 | no | 0 |
| D3661 | gg-two_loop_born-0 | `821399414838a721bdea02fb29dc17f8` | FamId | 5 | 213 | 290 | 16 | 6.474653798274429e-15 | no | 4 |
| D370 | qqbar-two_loop_born-0 | `1a770237fde102ae970480b97a951131` | FamId | 5 | 213 | 295 | 16 | 9.83009222002973e-16 | no | 0 |
| D3053 | gg-two_loop_born-0 | `00be68924160314e9968afc211d38d43` | FamId | 5 | 214 | 295 | 12 | 2.4297301921663616e-15 | no | 4 |
| D3643 | gg-two_loop_born-0 | `80c7e1a152ff2b59340efe8b42f5e100` | FamId | 5 | 229 | 290 | 15 | 1.1086387978946505e-14 | no | 8 |
| D2897 | gg-two_loop_born-0 | `92fe18e5d2db46126bd8f180520ff43f` | FamId | 5 | 230 | 294 | 8 | 2.470750126175501e-15 | no | 0 |
| D2900 | gg-two_loop_born-0 | `cd061fdad08ffb022634c986ada6de7f` | FamId | 5 | 230 | 294 | 8 | 2.086483456318683e-15 | no | 0 |
| D2741 | gg-two_loop_born-0 | `e254016a304c10f1e15d29e21b751240` | FamId | 5 | 244 | 263 | 18 | 5.669103658379253e-16 | no | 4 |
| D5046 | gg-two_loop_born-0 | `36fcfad3610e7f8fc90f9dc9afc97afc` | FamId | 5 | 244 | 263 | 18 | 2.2898932022478095e-15 | no | 4 |
| D5119 | gg-two_loop_born-0 | `2c3f1ea7013ca00754dd8fbbf51c9d34` | FamId | 5 | 244 | 263 | 18 | 2.087485610680783e-15 | no | 4 |
| D665 | qqbar-two_loop_born-0 | `a804e0a8862e808365261a149230a586` | FamId | 5 | 244 | 263 | 18 | 3.3988524745963596e-16 | no | 4 |

## Verification

    python3 -B verify.py
    python3 -B verify.py --inject all
    python3 -B verify.py --list-injects

`verify.py` uses the Python 3 standard library only, runs offline and writes nothing (it works from a read-only copy). It checks: the MANIFEST and all pins; schema; 22 = 17 gg + 5 qqbar graphs with 0 duplicate keys and the reviewed keys, tops and exact-zero flags; dispositions, the three model credits, both verdicts, all 8 standing labels, the rule, the scope note and every graph's additional labels in `results.json`, `verification_summary.json` and this README; findings (a)-(g) with their content (D2783 digits and pulls, D387/D390 at more than 45 digits, the algebraic zeros, D1830 C2 original and rerun, exact C2 values, the 32 half-unit components and their bound, census graphs, scope numbers, verification counts); the per-graph value digests in both layouts against digests pinned from the producer results file; 46-digit formatting; outward-rounded `u_abs`, allowance composition and `u_rel`; the zero floor and every `numerical_zero` flag; eps^-8..eps^-5 within allowance; gamma_E (Brent-McMillan) and m_t; exact Decimal chart transport (120 digits) for all 12 ordered chart pairs at every order eps^-8..eps^1 for all 22 graphs (2,640 complex identities); zero overlap (sister-package keys, internal duplicates, the recorded census, and an in-tree scan of all sibling files when available); public-text hygiene; and consistency with `verification_summary.json`. Every run also replays 45 negative controls in memory; each must fail. `--inject MODE` applies one of them and exits 1 with the failing checks; `--inject all` exits 0 only if every control is detected.

The high-precision master values are not shipped (pinned in `manifest.json`), so central values are not re-contracted here; everything that does not need them is checked.
