# M8fe7e9b8b1 batch A crossed final 18: FamHeavy 2, FamBeam 11, FamBeamHeavy 5 n_l^0 two-loop graphs, gg 16 and qqbar 2 (release with label)

Bare single-graph Born interferences of the final **18** two-loop n_l^0 batch A graphs of the integral family **M8fe7e9b8b1**, in the 3 crossed charts **FamHeavy** (perm [0,1,3,2], p3 <-> p4: 2 graphs), **FamBeam** (perm [1,0,2,3], p1 <-> p2: 11 graphs) and **FamBeamHeavy** (perm [1,0,3,2], p1 <-> p2 and p3 <-> p4: 5 graphs): **16** in `gg-two_loop_born-0` and **2** in `qqbar-two_loop_born-0`, at the archived 500 GeV event, orders eps^-4..eps^0 in 4 charts (raw and exp measure x mu = m_t and mu^2 = 1 GeV^2), with eps^-8..eps^-5 and supplementary eps^1. With the 31 FamId graphs of `benchmarks/m8fe7e9b8b1-batchA-22graphs` and `benchmarks/m8fe7e9b8b1-batchA-final9-famid` and the 17 FamHeavy graphs of `benchmarks/m8fe7e9b8b1-batchA-crossed17`, this package closes batch A: **66 / 66 = 100.0%** of the M8fe7e9b8b1 graphs on tops with at most 4-line masters, in all 4 integral charts (FamId 31/31, FamHeavy 19/19, FamBeam 11/11, FamBeamHeavy 5/5). All 18 graphs are **released with label**: verdict **PASS-WITH-FINDINGS** of the independent certification, amended by its overlap addendum (**PASS-WITH-FINDINGS**, amended authorization **18/18 release-with-label**, 0 withheld); the 3 crossed master banks remain **certified-with-label**.

- Producer: **Claude Opus 5.5** (exporter numerators, modular IBP reduction of 7 crossed reduction tables, high-precision contraction on the certified crossed master bank).
- Independent reviewer (GPT 6.3 Astra): certification record (PASS-WITH-FINDINGS; 18 release-with-label, 0 withhold) and overlap addendum with an algebraic proof of the p1 <-> p2 crossing symmetries (PASS-WITH-FINDINGS; amended authorization 18/18 release-with-label, 0 withheld). Release steward: Claude Opus 5.5.
- **new_graph_count = 18**: every graph is `not_started` on the dashboard at base revision `29685ebc`; **0 graph-ID overlap** with any published benchmark, 0 key collisions; the cross-ID value audit finds only the **24 / 72** explained matches of the 4 proven crossing pairs and **0 unexplained** matches above 16 digits (see Cross-ID overlap audit).
- Dashboard move (to be applied by the dashboard steward from `catalogue_entries.json`, after the pending moves of `benchmarks/m8fe7e9b8b1-batchA-crossed17` (17) and `benchmarks/m0d83a1568c-batchC2-6line-2graphs` (2); not by this commit): **18 x `not_started -> complete (release with label)`**
  - `gg-two_loop_born-0`: **1,540 -> 1,556 / 3,313** (+16)
  - `qqbar-two_loop_born-0`: **369 -> 371 / 639** (+2)
  - public two-loop coverage: **2,439 -> 2,457 / 4,482 (54.4% -> 54.8%)**, 0 duplicates, 0 key collisions
  - family M8fe7e9b8b1 (n_l^0): **66 / 140** public after this package (48 before; gg 52 / 98, qqbar 14 / 42), **74 open** (masters with 5 or more lines); batch A **66 / 66**
- Key: the composite **(stable_id, cell)**. Display names are per cell.

## Quantity and charts

Signed Re and Im of 2 sum_{spins,colours} B^* M_G in GeV^-2: unaveraged, bare, 't Hooft-Veltman scheme (D_s = D = 4 - 2 eps), Feynman gauge, g_s = y_t = 1; gg with physical polarisation sums. m_t = binary64(173.3) = 3048725841497293/17592186044416 GeV. S = sum_r R_r M_r with the masters M_r of the graph's crossed chart. With S the exp|mu=mt Laurent series and L = ln(1/m_t^2):

| chart | relation |
|---|---|
| `raw\|mu=mt` | S e^{-2 gamma_E eps} |
| `exp\|mu=mt` | S |
| `raw\|mu2=1` | S e^{(2L - 2 gamma_E) eps} |
| `exp\|mu2=1` | S e^{2 L eps} |

`raw` is the plain loop measure d^Dk/(i pi^{D/2}) per loop, `exp` the exponential measure e^{eps gamma_E} d^Dk/(i pi^{D/2}) per loop; `mu2=1` means mu^2 = 1 GeV^2. The producer's chart keys are recorded for provenance only in `results.json` (`producer_chart_labels`). Each entry gives `re`, `im` (46 significant digits), `u_abs_35d`, `u_abs` (printed outward rounding), `u_rel`, `numerical_zero` and the allowance `parts`. eps^-8..eps^-5 are kept in `vanishing_orders_m8_to_m5` and vanish within `u_abs`; eps^1 is kept as `eps1_beyond_science_orders` (supplementary). All numbers are copied verbatim from the producer's results; `manifest.json` pins a SHA-256 digest of every graph's numbers in this layout and re-assembled in the producer's layout.

Allowance: u_abs_35d = ceil35(10 x alias bound + |route A - route B| + propagated master |A - B| + master serialization + half unit of the printed Re and Im + |Decimal - mpmath| + 1e-95 relative). On numerical zeros (re^2 + im^2 <= u^2), u_abs_35d^2 >= re^2 + im^2. The allowance excludes upstream binary64 kinematic rounding. None of the 18 graphs is an algebraic zero.

## Standing labels (from the certification release record; identical in the overlap addendum; all 5 apply to every graph)

1. Individual bare, unaveraged signed complex twice Born interference in GeV^-2 with unit couplings, binary64 mt = 173.3 GeV. No amplitude or cell sum claim.
2. Science orders -4 through 0. Orders -8 through -5 test high poles. Order +1 is supplementary. The source hv chart denotes the exponential loop measure. mu=1 denotes mu squared of 1 GeV squared.
3. Empirical u_abs includes ten times the alias estimate and excludes upstream binary64 kinematic rounding. Numerical zeros are consistent with zero within uncertainty.
4. Single numerator exporter. Independent modular solves start from exported words. Two field evaluations provide probabilistic evidence.
5. Certified crossed bank retained including the known FamBeam Fourier alias limitation. The four earlier 47.9-digit cases are inactive here.

Rule: Every graph inherits all 5 standing labels plus its per-graph additional_labels, taken from the certification release record as amended by the overlap addendum (which adds the 4 crossing-symmetry labels of D297, D308, D0790 and D0810). All 18 graphs are authorized 18/18 release-with-label (0 plain release, 0 withheld) using verbatim producer values from the pinned producer results file results_m8fe7_batchA_crossed_all18.json; the 3 crossed master banks (FamHeavy, FamBeam, FamBeamHeavy) in the pinned producer master bank masters_m8fe7_le4_crossed_hp.json remain certified-with-label (bank hash identical to the earlier certification).

Scope note: this package publishes the final 18 crossed-chart batch A graphs of M8fe7e9b8b1 (FamHeavy top-238 D2992 and D3032; FamBeam D1848, D1859, D0790, D0810, D297, D308, D3317, D3161, D3164, D3179, D3182; FamBeamHeavy D3289, D3252, D3292, D3256, D3296). With the 31 FamId graphs of benchmarks/m8fe7e9b8b1-batchA-22graphs and benchmarks/m8fe7e9b8b1-batchA-final9-famid and the 17 FamHeavy graphs of benchmarks/m8fe7e9b8b1-batchA-crossed17, all 66 of the 66 batch A graphs (tops with at most 4-line masters) are public (100.0%); 66 of the 140 n_l^0 graphs of M8fe7e9b8b1 are public and the other 74 (masters with 5 or more lines) remain open.

## Standing notes

- Seven numerical-zero components shift by more than 0.5 printed ULP when recomputed at higher precision: the real eps^-4 coefficients of D2992 (exp|mu=mt), D3032 (exp|mu=mt and raw|mu=mt), D3296 (exp|mu=mt and raw|mu=mt) and D3179 (exp|mu=mt and raw|mu=mt). All 7 are numerical zeros lying strictly inside u_abs (at most 1.718e-49 of the allowance).
- D3289 colour-pivot note: 7/7 applicable exporter negative controls are detected; the first colour pivot does not carry D3289 (its density x 9/8 variant changes 0 words), and perturbing carrying pivot 1 is detected. The same 7 of 8 attempted controls (7/7 applicable) hold for D3252, D3256, D3292 and D3296.
- FamBeam 47.9-digit standing note: the certified crossed FamBeam bank is retained with its known Fourier alias limitation; the 4 earlier 47.9-digit FamBeam cases (crossing-invariant masters i = 31, 63, 68 and 69) are inactive for the 11 FamBeam graphs here (none of these masters is active).
- Single numerator exporter standing label: the 18 exports share one numerator implementation; the independent modular solves start from the exported words, and two field evaluations provide probabilistic evidence.

## Review records

| record | verdict | authorization |
|---|---|---|
| certification release record | PASS-WITH-FINDINGS | 18 release-with-label, 0 plain release, 0 withhold |
| overlap addendum (amends the certification release record) | PASS-WITH-FINDINGS | amended authorization 18/18 release-with-label, 0 withheld |

Certification failed_or_unmet_first (verbatim apart from the public-text transformation below):

- All required numerical and algebraic tests passed. The 8 graph records carried over from the earlier production run differ literally in two provenance aliases only.
- The 18 exports share one numerator implementation. Five FamBeamHeavy graphs detect 7 of 8 attempted controls, all 7 applicable.
- Seven real epsilon^-4 components in four graphs differ by over half a printed ULP at higher precision. All are numerical zeros within allowance.

Overlap addendum failed_or_unmet_first (verbatim):

- The literal zero cross-ID overlap gate failed. Amend R1 to zero previously published graph identities and 24 explained complex matches. No unexplained matches above 16 digits or crossing defect found.
- Precision 100 and 160 refer to arithmetic on stored master banks. The banks do not supply 100 or 160 accurate physical digits.

Public-text transformation: the internal alias of the earlier 8-graph production run (first certification item and the addendum's prior findings) is replaced by "The 8 graph records carried over from the earlier production run differ literally in two provenance aliases only."; no technical content changed.

## Crossing symmetries p1 <-> p2 (proven at archived500)

The overlap addendum proves, exactly at the archived 500 GeV point in Q(eps) x beam-invariant masters, the following physical p1 <-> p2 crossing relations between distinct graphs of this package and graphs already published in `benchmarks/m8fe7e9b8b1-batchA-final9-famid` (FamId chart). Both graph identities and their own independent uncertainties are retained.

| graph (this package) | cell | partner (published) | partner stable_id | relation | identical components (46 digits, 4 charts) |
|---|---|---|---|---|---|
| D297 | `qqbar-two_loop_born-0` | D291 | `b027c4082dc5d441acf007f3e38433a4` | D297 = D291 exactly (distinct qqbar beam partners) | 28 (12 complex entries) |
| D308 | `qqbar-two_loop_born-0` | D304 | `73002dc6d69710b103c1c15b13597d60` | D308 = D304 exactly (distinct qqbar beam partners) | 28 (12 complex entries) |
| D0790 | `gg-two_loop_born-0` | D0784 | `602cac75f1603c7e3462496a5a0384cb` | distinct gg beam partners; Re(eps^-3), Im(eps^-2) match; orders -2..+1 differ | 8 (0 complex entries) |
| D0810 | `gg-two_loop_born-0` | D0806 | `9b07fe8b7d14bf6a0a675bb86e13504b` | distinct gg beam partners; Re(eps^-3), Im(eps^-2) match; orders -2..+1 differ | 8 (0 complex entries) |

For the qqbar pairs the printed Re and Im of eps^-1, eps^0 and eps^1 and the Re of eps^-2 coincide in all 46 digits in all 4 charts (the coefficients of the beam-dependent masters vanish identically in the difference); the other entries agree within the combined u_abs. For the gg pairs only Re(eps^-3) and Im(eps^-2) coincide: the residue difference multiplies a master combination without double pole or imaginary simple pole.

## Additional labels per graph (certification release record, amended by the overlap addendum)

#### D1848

`01111a923b13276d02a696b8f9876ec6`, `gg-two_loop_born-0`, chart FamBeam (perm [1,0,2,3], p1 <-> p2), top lines 4, top mask 198 (reduction table FB-h198), disposition release-with-label. Additional labels:

- Imaginary part consistent with zero at all tested orders.
- Substitution of either other crossed bank is indistinguishable within allowance.

#### D1859

`9fed3bfa50710ed704a6383f36778048`, `gg-two_loop_born-0`, chart FamBeam (perm [1,0,2,3], p1 <-> p2), top lines 4, top mask 198 (reduction table FB-h198), disposition release-with-label. Additional labels:

- Imaginary part consistent with zero at all tested orders.
- Substitution of either other crossed bank is indistinguishable within allowance.

#### D0790

`45aa743b5782685a45c566619cff6c3f`, `gg-two_loop_born-0`, chart FamBeam (perm [1,0,2,3], p1 <-> p2), top lines 5, top mask 199 (reduction table FB-h199), disposition release-with-label. Additional labels:

- Substitution of either other crossed bank is indistinguishable within allowance.
- D0790 and D0784 are distinct gg beam partners. Re(epsilon^-3) and Im(epsilon^-2) match in all four charts. Complex orders -2 through +1 differ.

#### D0810

`abec0646d9a642364ec9eaf8be99544f`, `gg-two_loop_born-0`, chart FamBeam (perm [1,0,2,3], p1 <-> p2), top lines 5, top mask 199 (reduction table FB-h199), disposition release-with-label. Additional labels:

- Substitution of either other crossed bank is indistinguishable within allowance.
- D0810 and D0806 are distinct gg beam partners. Re(epsilon^-3) and Im(epsilon^-2) match in all four charts. Complex orders -2 through +1 differ.

#### D297

`5a4b9d2cbe8661791e209b40f7741544`, `qqbar-two_loop_born-0`, chart FamBeam (perm [1,0,2,3], p1 <-> p2), top lines 5, top mask 199 (reduction table FB-h199), disposition release-with-label. Additional labels:

- Substitution of either other crossed bank is indistinguishable within allowance.
- D297 = D291 exactly at archived500 in Q(epsilon) times beam-invariant masters. Distinct qqbar beam partners. Retain both graph identities and their own numerical uncertainties.

#### D308

`b4c45f839c57b04940fd917ef26f8b00`, `qqbar-two_loop_born-0`, chart FamBeam (perm [1,0,2,3], p1 <-> p2), top lines 5, top mask 199 (reduction table FB-h199), disposition release-with-label. Additional labels:

- Substitution of either other crossed bank is indistinguishable within allowance.
- D308 = D304 exactly at archived500 in Q(epsilon) times beam-invariant masters. Distinct qqbar beam partners. Retain both graph identities and their own numerical uncertainties.

#### D3317

`9c90691038567708b7a89fada721c165`, `gg-two_loop_born-0`, chart FamBeam (perm [1,0,2,3], p1 <-> p2), top lines 5, top mask 214 (reduction table FB-h214), disposition release-with-label. No additional labels (the 5 standing labels apply).


#### D3289

`0e846c14b2df063635611eb65587afbb`, `gg-two_loop_born-0`, chart FamBeamHeavy (perm [1,0,3,2], p1 <-> p2 and p3 <-> p4), top lines 5, top mask 214 (reduction table FBH-h214), disposition release-with-label. Additional labels:

- 7/7 applicable controls detected. The first colour pivot does not carry this graph. Perturbing carrying pivot 1 is detected.

#### D2992

`1885e48acefeafa65d0b17626e1d9343`, `gg-two_loop_born-0`, chart FamHeavy (perm [0,1,3,2], p3 <-> p4), top lines 6, top mask 238 (reduction table FH-h238), disposition release-with-label. Additional labels:

- Imaginary part consistent with zero at all tested orders.
- Higher precision shifts a numerical zero by over half a printed ULP. See component audit.

#### D3032

`6a55206008a13f349e8c1896884b7dbd`, `gg-two_loop_born-0`, chart FamHeavy (perm [0,1,3,2], p3 <-> p4), top lines 6, top mask 238 (reduction table FH-h238), disposition release-with-label. Additional labels:

- Imaginary part consistent with zero at all tested orders.
- Higher precision shifts a numerical zero by over half a printed ULP. See component audit.

#### D3252

`e968f71272622422a9b3614780a2b4af`, `gg-two_loop_born-0`, chart FamBeamHeavy (perm [1,0,3,2], p1 <-> p2 and p3 <-> p4), top lines 5, top mask 230 (reduction table FBH-h238), disposition release-with-label. Additional labels:

- Imaginary part consistent with zero at all tested orders.
- 7/7 applicable controls detected. The first colour pivot does not carry this graph. Perturbing carrying pivot 1 is detected.

#### D3256

`24d8005359eb4de00dddc4365d123f3d`, `gg-two_loop_born-0`, chart FamBeamHeavy (perm [1,0,3,2], p1 <-> p2 and p3 <-> p4), top lines 6, top mask 238 (reduction table FBH-h238), disposition release-with-label. Additional labels:

- Imaginary part consistent with zero at all tested orders.
- 7/7 applicable controls detected. The first colour pivot does not carry this graph. Perturbing carrying pivot 1 is detected.

#### D3292

`b80ee385b29b9fc00edc4110cfa30bd9`, `gg-two_loop_born-0`, chart FamBeamHeavy (perm [1,0,3,2], p1 <-> p2 and p3 <-> p4), top lines 5, top mask 230 (reduction table FBH-h238), disposition release-with-label. Additional labels:

- Imaginary part consistent with zero at all tested orders.
- 7/7 applicable controls detected. The first colour pivot does not carry this graph. Perturbing carrying pivot 1 is detected.

#### D3296

`dc9830cee3a3c13ea674da7f9aed896f`, `gg-two_loop_born-0`, chart FamBeamHeavy (perm [1,0,3,2], p1 <-> p2 and p3 <-> p4), top lines 6, top mask 238 (reduction table FBH-h238), disposition release-with-label. Additional labels:

- Imaginary part consistent with zero at all tested orders.
- Higher precision shifts a numerical zero by over half a printed ULP. See component audit.
- 7/7 applicable controls detected. The first colour pivot does not carry this graph. Perturbing carrying pivot 1 is detected.

#### D3161

`c469b468d54ae5243cf508aff489d7a9`, `gg-two_loop_born-0`, chart FamBeam (perm [1,0,2,3], p1 <-> p2), top lines 5, top mask 230 (reduction table FB-h238r0), disposition release-with-label. Additional labels:

- Imaginary part consistent with zero at all tested orders.

#### D3164

`171deac72e964e9cccd1e3888f58f361`, `gg-two_loop_born-0`, chart FamBeam (perm [1,0,2,3], p1 <-> p2), top lines 5, top mask 230 (reduction table FB-h238r0), disposition release-with-label. Additional labels:

- Imaginary part consistent with zero at all tested orders.

#### D3179

`24358ba8869e043aa8d9531da1943e57`, `gg-two_loop_born-0`, chart FamBeam (perm [1,0,2,3], p1 <-> p2), top lines 6, top mask 238 (reduction table FB-h238r0), disposition release-with-label. Additional labels:

- Imaginary part consistent with zero at all tested orders.
- Higher precision shifts a numerical zero by over half a printed ULP. See component audit.

#### D3182

`8091510675166ecad8791ff42cb79177`, `gg-two_loop_born-0`, chart FamBeam (perm [1,0,2,3], p1 <-> p2), top lines 6, top mask 238 (reduction table FB-h238r0), disposition release-with-label. Additional labels:

- Imaginary part consistent with zero at all tested orders.

## Findings of the independent certification and its addendum (disclosed; none blocks release with label)

- (a) The 18 graphs are evaluated in the 3 crossed charts of M8fe7e9b8b1 (the FamId propagator set with permuted external legs): FamHeavy perm [0,1,3,2] (p3 <-> p4; 2 graphs, top 238), FamBeam perm [1,0,2,3] (p1 <-> p2; 11 graphs) and FamBeamHeavy perm [1,0,3,2] (p1 <-> p2 and p3 <-> p4; 5 graphs). With the 31 FamId and 17 FamHeavy graphs already public they close batch A: 66 / 66 (FamId 31/31, FamHeavy 19/19, FamBeam 11/11, FamBeamHeavy 5/5). M8fe7e9b8b1: 66 / 140 public after this package, 74 open (5-or-more-line masters).
- (b) The pinned crossed master bank is byte-identical to the earlier certification (all 3 banks certified-with-label). Fresh 704-bit MPFR Taylor runs (radius 1/65536, 20 nodes) over 65 active chart-masters (63 by ODE, 2 analytic): 280 completed ODE runs, 2,590 direct checks, 289 directed matches and 0 shortfalls; 2,610 master coefficients equal per chart. The FamBeam Fourier alias limitation is retained; the 4 earlier 47.9-digit FamBeam cases are inactive here.
- (c) All 7 reduction tables (FH-h238, FB-h198, FB-h199, FB-h214, FB-h238r0, FBH-h214, FBH-h238) were re-derived by an independent sparse Laporta solver (all twelve operators, R = 1, S = 4, no row pruning, not the producer's compiled modular IBP engine) in two fresh 61-bit prime fields: 23,662 table terms and 3,132 graph coefficients, 0 mismatches. Exporter: C1 54 samples / 0 errors, C2 36 samples with max 3.067e-14; 139 of 144 attempted exporter negative controls are applicable and all 139 are detected (colour-pivot limitation on the 5 FamBeamHeavy graphs). The numerator exporter is a single implementation.
- (d) Exact rational series division and Decimal contraction of both routes at 100, 150 and 170 digits: 720 complex rows (360 science, 288 high-pole, 72 supplementary), 384 numerical zeros, 2,160 transport tests, 0 component, modulus or propagated-bound shortfalls, 0 outward-rounding, zero-floor, high-pole or transport violations; the 100-digit replay reproduces all 1,440 decimal components. 7 real eps^-4 numerical-zero components on 4 graphs shift by more than half a printed ULP; all lie strictly inside u_abs.
- (e) 12 graphs are purely real within u_abs at every tested order and 6 FamBeam graphs are insensitive to the crossed-bank swap within u_abs (only crossing-invariant masters contribute). Substituting a wrong crossed bank is detected on 12 graphs; 14 unit-entry tampers, 18 allowance / 10 and 18 normalisation x 173.3 controls are detected.
- (f) Cross-ID overlap audit (amends the certification's literal zero-overlap gate): 0 graph-ID overlap with any published benchmark (disjoint 66-ID batch A census); 24 explained full-complex matches and 72 explained component matches, all against benchmarks/m8fe7e9b8b1-batchA-final9-famid/results.json and all from the 4 proven p1 <-> p2 crossing-partner pairs D297/D291, D308/D304 (exact qqbar symmetry: Re and Im of eps^-1, eps^0, eps^1 and Re eps^-2 identical in all 46 digits in all 4 charts) and D0790/D0784, D0810/D0806 (Re eps^-3 and Im eps^-2 identical in all 4 charts, orders -2..+1 differ); 0 unexplained matches above 16 digits anywhere in benchmarks/ (maximum outside the 4 allow-listed pairs: 16 digits). Both graph identities and their own uncertainties are retained.
- (g) Review CPU 1,495.36 CPU-s metered (including failed trials) against a 2,520 CPU-s cap; addendum 191.39 CPU-s measured (plus a 150 CPU-s unmetered provision) against a 1,200 CPU-s cap; local only, 0 remote runs, 0.00 CHF. The repository advanced by unrelated releases during the review; the scans were repeated on the updated tree with identical hits.

Producer disclosures:

- Exporter negative controls are 7 of 8 (not 8 of 8) on D3289, D3252, D3256, D3292 and D3296: the first colour-pivot density x 9/8 variant is a no-op for these graphs (colour pivot 0 carries no word of the graph; 0 words changed); all 7 applicable variants are detected.
- The contraction-level wrong-crossing-chart control is non-discriminating for D0790, D0810, D1848, D1859, D297 and D308 (only crossing-invariant masters contribute; 0 changes required and observed); the x 173.3 normalisation control is caught on all 18 graphs.
- The graph-level sign control is non-discriminating for the 12 graphs whose imaginary part vanishes within u_abs (D1848, D1859, D2992, D3032, D3161, D3164, D3179, D3182, D3252, D3256, D3292, D3296); the genuine single-eps -i0 versus +i0 flow is detected (cut-sensitive master shifted by 6.4e3, cut-free master by 4.8e-179).
- Control NC3 literal (printed u_abs minus one binary64 ULP) flags 291 of 648 components because printed u_abs carries upward slack; the strict variant (largest binary64 below u_abs_35d) flags 648 of 648.
- Process: two R = 2 verification runs (FBH-h238, FB-h238) were stopped at their step caps and redone at R = 1 (258 CPU-s); one preregistration attempt failed on a repository revision assertion (61.6 CPU-s); control NC2 ran on 1 slice and not on FBH-h238. None of this changes a published number.
- The 8 graph records carried over from the earlier 8-graph production run (D1848, D1859, D0790, D0810, D297, D308, D3317, D3289) were recomputed and agree numerically (0 reproduction mismatches); they differ literally only in two provenance aliases.
- Chart labels: the producer's lower-case exponential-measure chart keys are renamed to exp|mu=mt and exp|mu2=1, and raw|mu=1 to raw|mu2=1 (see producer_chart_labels); the numbers are copied verbatim.
- Uncertainties exclude upstream binary64 rounding of the archived kinematics.

## Cross-ID overlap audit

Every Re and Im component of every non-zero entry (672 components) was compared with every number in every file of `benchmarks/` (3,952 files, 1,139 gzip members decompressed); an agreement in more than 16 significant digits counts as a match. **0** graph-ID overlap (disjoint 66-ID batch A census; none of the 18 keys is published elsewhere), **0** dashboard key collisions, **0** shared values (> 16 digits) between graphs of this package. All matches lie in `benchmarks/m8fe7e9b8b1-batchA-final9-famid/results.json` and come from the 4 allow-listed crossing pairs: **24** explained full-complex matches and **72** explained component matches (D297 and D308: 28 components each, 12 of them full complex entries; D0790 and D0810: 8 components each). **0** unexplained matches above 16 digits anywhere in the repository; the maximum agreement outside the allow-listed pairs is **16** digits (105 numbers in 14 files agree in 15 or 16 digits with a component and then differ).

Stable IDs of the 18 graphs appear without values only in routing, membership and census listings: `benchmarks/gg-factorized-top-current (gzip fixture)`, `benchmarks/gg-single-heavy-open-current/fixtures/membership.json.gz`, `benchmarks/qqbar-heavy-bubble-chains/fixtures/routes-single-heavy.json.gz`, `benchmarks/qqbar-heavy-bubble-chains/results.json`. The certification record's literal published_value_overlaps = 0 field had been assigned from a stable-ID census without a cross-ID digit scan; the overlap addendum supersedes it with the audit above. `verify.py` repeats the scan when the package sits in the repository tree, compares the 4 pairs entry by entry with their published partners, and fails on any match outside the allow-list.

## Graphs

| display name | cell | stable_id | integral chart | top lines | top mask | reduction table | words | nonzero master coefficients | C2 worst | exporter controls (detected/applicable/attempted) | purely real | components beyond half unit |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| D1848 | gg-two_loop_born-0 | `01111a923b13276d02a696b8f9876ec6` | FamBeam | 4 | 198 | FB-h198 | 290 | 1 | 2.5958972984749464e-16 | 8/8/8 | yes | 0 |
| D1859 | gg-two_loop_born-0 | `9fed3bfa50710ed704a6383f36778048` | FamBeam | 4 | 198 | FB-h198 | 290 | 1 | 4.553497597742503e-16 | 8/8/8 | yes | 0 |
| D0790 | gg-two_loop_born-0 | `45aa743b5782685a45c566619cff6c3f` | FamBeam | 5 | 199 | FB-h199 | 832 | 5 | 1.6727933725411834e-15 | 8/8/8 | no | 0 |
| D0810 | gg-two_loop_born-0 | `abec0646d9a642364ec9eaf8be99544f` | FamBeam | 5 | 199 | FB-h199 | 832 | 5 | 1.7948308822458356e-15 | 8/8/8 | no | 0 |
| D297 | qqbar-two_loop_born-0 | `5a4b9d2cbe8661791e209b40f7741544` | FamBeam | 5 | 199 | FB-h199 | 263 | 5 | 1.6803449675628441e-15 | 8/8/8 | no | 0 |
| D308 | qqbar-two_loop_born-0 | `b4c45f839c57b04940fd917ef26f8b00` | FamBeam | 5 | 199 | FB-h199 | 263 | 5 | 3.1611795705811565e-15 | 8/8/8 | no | 0 |
| D3317 | gg-two_loop_born-0 | `9c90691038567708b7a89fada721c165` | FamBeam | 5 | 214 | FB-h214 | 295 | 12 | 1.6012259168122233e-15 | 8/8/8 | no | 0 |
| D3289 | gg-two_loop_born-0 | `0e846c14b2df063635611eb65587afbb` | FamBeamHeavy | 5 | 214 | FBH-h214 | 295 | 12 | 2.535468212250232e-15 | 7/7/8 | no | 0 |
| D2992 | gg-two_loop_born-0 | `1885e48acefeafa65d0b17626e1d9343` | FamHeavy | 6 | 238 | FH-h238 | 294 | 13 | 2.9640484425416822e-15 | 8/8/8 | yes | 1 |
| D3032 | gg-two_loop_born-0 | `6a55206008a13f349e8c1896884b7dbd` | FamHeavy | 6 | 238 | FH-h238 | 294 | 13 | 2.9012439246811332e-15 | 8/8/8 | yes | 2 |
| D3252 | gg-two_loop_born-0 | `e968f71272622422a9b3614780a2b4af` | FamBeamHeavy | 5 | 230 | FBH-h238 | 294 | 8 | 1.750242759511677e-15 | 7/7/8 | yes | 0 |
| D3256 | gg-two_loop_born-0 | `24d8005359eb4de00dddc4365d123f3d` | FamBeamHeavy | 6 | 238 | FBH-h238 | 294 | 13 | 3.702927783711959e-15 | 7/7/8 | yes | 0 |
| D3292 | gg-two_loop_born-0 | `b80ee385b29b9fc00edc4110cfa30bd9` | FamBeamHeavy | 5 | 230 | FBH-h238 | 294 | 8 | 2.0710752738140736e-15 | 7/7/8 | yes | 0 |
| D3296 | gg-two_loop_born-0 | `dc9830cee3a3c13ea674da7f9aed896f` | FamBeamHeavy | 6 | 238 | FBH-h238 | 294 | 13 | 2.2910739198751987e-15 | 7/7/8 | yes | 2 |
| D3161 | gg-two_loop_born-0 | `c469b468d54ae5243cf508aff489d7a9` | FamBeam | 5 | 230 | FB-h238r0 | 294 | 8 | 9.73209995277622e-15 | 8/8/8 | yes | 0 |
| D3164 | gg-two_loop_born-0 | `171deac72e964e9cccd1e3888f58f361` | FamBeam | 5 | 230 | FB-h238r0 | 294 | 8 | 2.544074745272003e-14 | 8/8/8 | yes | 0 |
| D3179 | gg-two_loop_born-0 | `24358ba8869e043aa8d9531da1943e57` | FamBeam | 6 | 238 | FB-h238r0 | 294 | 13 | 3.0674287098494574e-14 | 8/8/8 | yes | 2 |
| D3182 | gg-two_loop_born-0 | `8091510675166ecad8791ff42cb79177` | FamBeam | 6 | 238 | FB-h238r0 | 294 | 13 | 1.0080144725290719e-14 | 8/8/8 | yes | 0 |

## Verification

    python3 -B verify.py
    python3 -B verify.py --inject all
    python3 -B verify.py --list-injects

`verify.py` uses the Python 3 standard library only (an optional mpmath cross-check of gamma_E, L and the transport factor runs if mpmath is importable and is skipped otherwise), runs offline and writes nothing (it works from a read-only copy). It checks: the MANIFEST and all pins; schema; 18 = 16 gg + 2 qqbar graphs with 0 duplicate keys and the reviewed keys, tops, charts and crossing perms; dispositions, credits and verdict, all 5 standing labels, the standing notes, the rule, the scope note, both failed_or_unmet_first lists, every graph's additional labels and the 4 crossing-symmetry labels in `results.json`, `verification_summary.json`, `catalogue_entries.json` and this README; findings (a)-(g) with their content; the per-graph value digests in both layouts against digests pinned from the producer results file (exact agreement of every printed string); 46-digit formatting; outward-rounded `u_abs`, allowance composition and `u_rel`; the zero floor and every `numerical_zero` flag; eps^-8..eps^-5 within allowance; gamma_E (Brent-McMillan) and m_t; exact Decimal chart transport (120 digits) for all 12 ordered chart pairs at every order eps^-8..eps^1 for all 18 graphs (2,160 complex identities); the cross-ID overlap guard (0 graph-ID overlap with the 48 previously published batch A keys, the recorded census, and, in the repository tree, a scan of all sibling files that allows only the pinned 72 matches of D297<->D291, D308<->D304, D0790<->D0784 and D0810<->D0806 and requires an entry-by-entry match with those partners); public-text hygiene; and consistency with `verification_summary.json`. Every run also replays all negative controls in memory (including un-allow-listed cross-ID copies in virtual sibling files); each must fail. `--inject MODE` applies one of them and exits 1; `--inject all` exits 0 only if every control is detected; an unknown mode exits 2.

The high-precision master values are not shipped (pinned in `manifest.json`), so central values are not re-contracted here; everything that does not need them is checked.
