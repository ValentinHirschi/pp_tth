# M8fe7e9b8b1 batch B3: the last 6 FamId 5-line n_l^0 two-loop gg graphs (release with label; FamId 5-line 15 / 15)

Bare single-graph Born interferences of **6** two-loop n_l^0 graphs of the integral family **M8fe7e9b8b1** in the **FamId** chart, whose reductions need **5-line masters**: **D1232**, **D1259**, **D1351**, **D1402**, **D2898** and **D3633** in `gg-two_loop_born-0`, at the archived 500 GeV event, orders eps^-4..eps^0 in 4 charts (raw and exp measure x mu = m_t and mu^2 = 1 GeV^2), with eps^-8..eps^-5 and supplementary eps^1 (5 of 6 graphs). With the published batch B1 and batch B2 packages this closes **15 / 15 = 100.0% of the FamId 5-line targets** of M8fe7e9b8b1 (qqbar 5, gg 10). Verdict **6/6 release-with-label**; the producer's master bank is **not shipped** (provenance digest only).

## failed_or_unmet_first

Release steward (Claude Opus 5.5):

- Overlap: one published value matches above 16 significant digits, inside the single authorized digest-scoped entry: the D0141 raw|mu=mt eps^-1 real value printed in benchmarks/massless-bubble-insertions-final12-gg8-qqbar4/results.json agrees with the D1232 eps^-1 real value in 17 significant digits. Because the D1232 eps^-1 real coefficient is chart-invariant (eps^-4..eps^-2 are numerical zeros), the same printed D1232 value stands in all 4 charts, so the textual scan reports 4 component pairs for this one published occurrence; the D0141 exp|mu=mt value agrees in 16 digits (below the textual threshold, within the certified scope). The allow-list is keyed to the exact D0141 mu=m_t printed strings and the pinned file digest; it is not widened in any other way.
- Master bank not shipped (provenance digest only). B242 certified eps^-4..eps^+10 (eps^+11..eps^+15 absent and withheld); the complete 116-master bank only to eps^+2 in common; the onefold B242 alias estimate alone is not a bound (16 fixed-floor excesses at eps^+5..eps^+10, up to 46.84x), and master 115 keeps 4 vanishing-pole residuals up to 2.1406x the rounded onefold estimate (all within the tenfold allowance; no graph uses master 115).
- D1259 has no supplementary eps^+1 (masters 1, 3, 4 and 28 would need order +3); eps^+1 of the other 5 graphs is supplementary only.
- Single numerator exporter (7/8 built-in controls on D1351, D1402 and D2898 with a zero-word pivot-0 no-op). The clean-room reconstructions cover all 6 graphs but only at archived500 with folded words (sampled, no polynomial identity); wave 3 failed its first shot and passed after the corrected triple-gluon phase convention and, for D1351 and D1402, the edge-12 orientation fix (no fitted factors). Within this package the first shot at loop 0 (D = 4, 5) matched D1232, D1259 and D3633 only; the phase correction itself reverses graphs outside this package.
- The independent certification and both clean-room records were produced at earlier base revisions (ac012795 and 35fd973f); this release's own full overlap scan at 0794b1a2 covers the packages published since. The in-package verifier's tree scan covers benchmarks/ and dashboard/; the full scan of every tracked file (6,215 files, 1,682 gzip members) was run by the release steward before the commit.

Independent certification release record (GPT 6.3 Astra), verbatim:

- No candidate coefficients at +11 through +15. The extraction stores -4 through +10 only. Withhold higher orders. The 116-master intersection ends at +2.
- The onefold alias estimate alone is not a bound. With route error added, 83 of 90 central entries exceed it. Adding the prior fixed 1e-100 floor leaves 16 excesses at +5 through +10, maximum 46.84204343844974896593. All resolved coefficients pass with the actual printed half-unit allowances.
- Seven vanishing poles exceed the onefold estimate including serialization. Rounding of the logged estimates covers three. Master 115 has four remaining ratios up to 2.1405971886673863. Certify these poles only as zeros with residuals covered by the tenfold alias allowance. No graph uses 115.
- The secondary 20-point series exceeds its onefold estimate plus serialization in 30 of 90 entries, maximum 2.467942047441243. It is a diagnostic, not a second central series. All pass at tenfold.
- D1259 supplementary +1 omitted. Masters 1, 3, 4 and 28 would require +3.
- The numerator exporter has a single implementation. Its recorded controls passed 7/8 on D1351, D1402 and D2898. The missed pivot-0 rescaling changed zero words. The seven effective controls all fired, including the three explicit carrying-pivot tests.
- Two same-sign cross-identity real pole matches with D0141 are explained by the common fermion bubble ultraviolet residue. No whole-graph overlap.
- The process-pool timing wrapper omitted fork-server descendants. Conservative charges for every such solver are included in the ledger. CPU totals are budget charges, not exact process accounting.

Clean-room numerator check, wave 2 (GPT 6.3 Astra; covers D2898 and seven graphs outside this package), verbatim:

- The archive has only archived500 and colour-folded words. The second point tests independent arithmetic only. Separate archived pivot polynomials are unavailable.
- D605, D660 and D2898 have six distinct denominators despite their five-line labels in the brief. D3687 has mask 250.
- The first diagnostic exposed reversed current and bridge order in D660 and a floating zero in D1754. Corrected before the full run. Frozen signs, points, routes and normalizations unchanged.
- Pointwise leading tensors differ. Equality holds for the metric-contracted primitive trace.
- The initial timer lookup failed before input inspection. A reserve covers setup and ledger finalization.

Clean-room numerator check, wave 3 (GPT 6.3 Astra; covers D1232, D1259, D1351, D1402, D3633 and three graphs outside this package), verbatim:

- First-shot requirement failed. At loop 0 in dimensions 4 and 5 only D1232, D1259 and D3633 matched initially. The frozen exponent used plus triples. Converting real f to the commutator basis i f requires division by i per triple. This reverses D1861, D0707 and D1811. The corrected exponent gives 8 for Wave 2 D2898 and 6 for D3687 before closed-loop signs. D1351 and D1402 also needed incoming edge 12 at vertex 6 with positive sign since it flows from 5 to 6. No fitted factors. Original protocol and first diagnostics preserved.
- Only folded words at archived500 are available. At the second point only the independent arithmetic can be cross-checked. Individual pivot values lack separate archived polynomials.

Producer run record (Claude Opus 5.5), with the public-text transformations below:

- DEVIATION 1 (G0): G0 precision check run twice (both in the ledger, before the preregistration): the first run (first run) failed two of its own pass criteria that were set wrongly, not because of contamination: (c) an absolute bound 2^-500 on the worst order, which the order-10 coefficient cannot meet at 640 bits because the r = 1/1024 circle amplifies it by 2^100 (observed 2^-450, vs 2^-236 for the 352-bit-truncated control); (d) A-vs-B digits taken relative to each order's own (sometimes near-zero) component instead of the master scale used by the B3 gate G1-b (gave 61.1). Rerun with criteria (c) every order >= 200 bits below the 352-bit control and worst <= 2^-400, (d) master-scale digits (176.2 = B3 summary); all four parts pass. Recorded before any production step.
- DEVIATION 2 (G4): the first collection of negative controls (exit 1) was refused by the producer's own privacy scan: an exporter-gate record of D1402, written in a dry run before the preregistration, still carried an internal control name. The D1402 exporter gate was rerun (same gate result) and the collection rerun; the first run-record attempt (exit 1) failed only because the negative-control record did not yet exist.
- DEVIATION 3 (resources): the unmetered process watchdog used 208.1 CPU-s over about 74 min (polling the process table every 5 s); it is added to the total. The D2898 reduction finished in one step (760.9 CPU-s < 1600 cap), so the preregistered resume was not needed.
- results: eps^1 supplementary order unavailable for: D1259 (needed master order beyond the bank)
- results: exporter gates: C2 > 1e-13 []; controls not 8/8 ['D1351', 'D1402', 'D2898']
- G4: exporter built-in controls 7/8 for D1402: undetected ['wrong colour factor (first colour-pivot density x 9/8)']; pivot 0 changes [0] words (first carrying pivot 1) -> documented no-op, 7/7 applicable detected
- G4: exporter built-in controls 7/8 for D2898: undetected ['wrong colour factor (first colour-pivot density x 9/8)']; pivot 0 changes [0] words (first carrying pivot 1) -> documented no-op, 7/7 applicable detected

Producer results file:

- eps^1 supplementary order unavailable for: D1259 (needed master order beyond the bank)
- exporter gates: C2 > 1e-13 []; controls not 8/8 ['D1351', 'D1402', 'D2898']

## Credits and authorization

- Producer: **Claude Opus 5.5** (numerator exports, modular IBP reductions with fresh-prime verification, the B242 differential-equation solution and the 116-master bank, high-precision contraction). Release packaging: **Claude Opus 5.5**.
- Independent cross-model certification: **GPT 6.3 Astra** (exact row-LCM checks, independent 704-bit transport of the B242 masters, independent 64-bit modular elimination, 190-digit contraction, exact chart transport, negative controls, repository census), and the **clean-room Feynman-rule numerator verification of all 6 graphs** (wave 2: D2898; wave 3: D1232, D1259, D1351, D1402, D3633).
- AUTHORIZED for public benchmark release by the independent cross-model certification (GPT 6.3 Astra: pass-with-findings, all 6 graphs release-with-label, B242 and the complete 116-master bank certified with label for their stated ranges) with one digest-scoped real eps^-1 allow-list entry (D1232 vs published D0141, mu=m_t charts only), and supported by GPT 6.3 Astra's clean-room Feynman-rule numerator verification of all 6 graphs. Graph-only release: the producer's master bank is pinned for provenance and not shipped.

## Dashboard move

To be applied by the dashboard steward from `catalogue_entries.json`, after the pending moves of `benchmarks/m8fe7e9b8b1-batchA-crossed17` (17), `benchmarks/m0d83a1568c-batchC2-6line-2graphs` (2), `benchmarks/m8fe7e9b8b1-batchA-crossed-final18` (18), `benchmarks/m8fe7e9b8b1-batchB2-5line-3graphs` (3), `benchmarks/m8fe7e9b8b1-batchB1-5line-6graphs` (6), `benchmarks/m0d83a1568c-famheavy-5line-20graphs` (20), `benchmarks/m8fe7e9b8b1-crossed-5line-famheavy-5graphs` (5), `benchmarks/m0d83a1568c-fambeam-5line-16graphs` (16); not by this commit: **6 x `not_started -> complete (release with label)`**

- `gg-two_loop_born-0`: **1,591 -> 1,597 / 3,313** (+6)
- public two-loop coverage: **2,507 -> 2,513 / 4,482 (55.9% -> 56.1%)**, 0 duplicates, 0 key collisions
- family M8fe7e9b8b1 (n_l^0): **86 / 140** public after this package (80 before), **54 open**
- FamId 5-line targets: **15 / 15 = 100.0%** = batch B1 (qqbar D348, D570, D667; gg D2743, D5070, D5143) + batch B2 (qqbar D607, D321; gg D3647) + this package (gg D1232, D1259, D1351, D1402, D2898, D3633): qqbar 5 / 5, gg 10 / 10
- new_graph_count = 6: every graph is `not_started` at base revision `0794b1a2`; 0 graph-ID overlap with the 80 published M8fe7e9b8b1 keys or any pending dashboard move
- Key: the composite **(stable_id, cell)**. Display names are per cell.

## Disclosed labels

1. archived500 only.
2. Individual gauge-dependent gluon-channel bare diagrams in Feynman gauge, unit couplings, unaveraged signed complex twice Born interference in inverse square GeV. No amplitude sum. Single numerator implementation.
3. Use printed absolute uncertainties including the graph tenfold alias convention. Input kinematic uncertainty excluded. Deep cancellation digits carry no accuracy claim. Supplementary +1 excluded from science orders.
4. For B242 use A with ten times the alias estimate plus route error and complex serialization radius. Interpret the listed vanishing poles as zero. No independent guarantee for a onefold envelope.
5. Master bank NOT SHIPPED (provenance digest only): the producer's 116-master bank masters_m8fe7_5line_complete_hp.json (SHA-256 b49c0c720456aef57999eb3579edae7fc53b0f1d798287dc7209154bca2f250e) is pinned for provenance and is not part of this package. Certified ranges (independent certification): the 6 new B242 masters (indices 90, 94, 112, 113, 114, 115) eps^-4..eps^+10, orders eps^+11..eps^+15 absent from the extraction and withheld; the complete 116-master bank common range eps^-4..eps^+2 (87 lower-line masters eps^-4..eps^+2, 29 five-line masters eps^-4..eps^+10; 110 inherited masters carried forward for their reviewed orders only). The unused B242 master 115 has 4 analytically vanishing pole residuals at up to 2.1406x the rounded logged onefold estimate; all pass the tenfold alias allowance, and 0 graphs of this package use master 115.
6. Supplementary eps^+1 (not a science order): given for 5 of the 6 graphs (D1232, D1351, D1402, D2898, D3633) and omitted for D1259, whose eps^+1 would need order +3 of masters 1, 3, 4 and 28; eps^+1 is excluded from the science orders eps^-4..eps^0.
7. Single numerator exporter with clean-room verification: the 6 numerators come from the repository's single numerator exporter and the reduction starts from its exported words. Exporter built-in controls: 8/8 on D1232, D1259 and D3633; 7/8 on D1351, D1402 and D2898, where the undetected control is the first colour-pivot density rescaling, a confirmed zero-word no-op on pivot 0 (7/7 effective controls fired, including the carrying-pivot tests). Separately, GPT 6.3 Astra's clean-room Feynman-rule numerator reconstructions (wave 2: D2898; wave 3: D1232, D1259, D1351, D1402, D3633) independently verified all 6/6 graphs at archived500 across D = 4..7: 16/16 exact and 32/32 modular matches each. Wave 3 records a failed first shot that was fixed without fitted factors: the corrected triple-gluon phase convention (division by i per triple vertex for the commutator basis i f) and, for D1351 and D1402, the orientation of incoming edge 12 at vertex 6. The exact SU(3) colour projection confirms the null pivot 0 of D1351, D1402 (active pivots 1, 2) and D2898 (active pivot 1). Sampled folded numerators only; no polynomial identity is claimed.
8. Bare Feynman-gauge individual diagrams, unit couplings (g_s = y_t = 1), unaveraged signed complex twice Born interference in GeV^-2; tenfold alias convention in the printed allowances; input kinematic uncertainty excluded; 0 of 176 nonzero printed components exceed 0.5 ULP in the independent 190-digit contraction.
9. One digest-scoped real eps^-1 exception is allow-listed: D1232 vs the published D0141 (stable id ec79cb24f749d692fcdeb122a6cf3c69, file benchmarks/massless-bubble-insertions-final12-gg8-qqbar4/results.json, digest 9ad75d97189b0d4cd35aacc8b1b312357041868f9e109b5455b226a79c2766b4), order -1, real part, the two mu=m_t conventions of D0141 only, same sign, exact printed values only. It is the mass-independent ultraviolet residue (1/6 times the same spin and colour prefactor) of the transverse fermion-bubble vacuum polarization; finite parts differ by more than 1e12 host uncertainties.
10. 11 metadata-only stable-id references exist under benchmarks/ (two gzip routing and membership fixtures; 0 value-bearing records).

Rule: Every graph carries all 10 standing labels plus its additional_labels. All 6 graphs are released with label; none is withheld.

Scope note: with this package all 15 FamId 5-line targets of M8fe7e9b8b1 are public (batch B1: qqbar 3 + gg 3; batch B2: qqbar 2 + gg 1; this package: gg 6): 15 / 15 = 100.0%. 86 of the 140 n_l^0 graphs of M8fe7e9b8b1 are public after this package and 54 remain open. Public two-loop count: 2,507 -> 2,513 / 4,482 (55.9% -> 56.1%). Graph values only: the master bank is not shipped.

## Ultraviolet simple-pole allow-list (one digest-scoped entry)

The repository-wide value audit finds exactly one published value that agrees with a value of this package in more than 16 significant digits. It is allow-listed by exact printed values and the published file digest only; the allow-list is not widened in any other way.

| this package | published | file (SHA-256) | order | component | published charts | D1232 value (all 4 charts) | published values | common significant digits | component pairs |
|---|---|---|---|---|---|---|---|---|---|
| D1232 (FamId, `af9d4f600ba687fcbfbddfdb9bd96b6b`) | D0141 (`ec79cb24f749d692fcdeb122a6cf3c69`, `gg-two_loop_born-1`) | `benchmarks/massless-bubble-insertions-final12-gg8-qqbar4/results.json` (`9ad75d97189b0d4cd35aacc8b1b312357041868f9e109b5455b226a79c2766b4`) | eps^-1 | real | `raw\|mu=mt`, `exp\|mu=mt` | `-7.476693864135824096297956189674699113502694817e-8` | `-7.47669386413582400790617325114e-8`, `-7.47669386413582410271066059077e-8` | 17, 16 | 4 (1 published occurrence x 4 identical D1232 charts) |

Proof. The graph vertex bijection between D1232 (n_l^0, closed top-quark loop) and the published D0141 (gg-two_loop_born-1, closed light-quark loop) preserves the external attachments, the directed fermion edges, the gluons and the weight; only the closed quark changes from light to top. The difference sits in the transverse vacuum-polarization subgraph, whose Feynman-parameter integral is Gamma(eps) times the integral over x of x(1-x)[m^2 - x(1-x)q^2 - i0]^(-eps). Its ultraviolet residue is the mass-independent integral of x(1-x), i.e. 1/6, times the same spin and colour prefactor in both graphs. The remaining box is finite, so the full simple pole is the same for m = m_t and m = 0, while the top mass enters only the logarithmic finite part. Hence the real eps^-1 coefficients agree; the finite (eps^0) terms differ by more than 1e12 host uncertainties.

Independent certification (GPT 6.3 Astra), verbatim: scope "archived500 full colour total, real simple pole, both mu=mt conventions only, same sign"; reason: The graph vertex bijection preserves external attachments, directed fermion edges, gluons and weight. The closed quark changes from light to top. In the transverse vacuum polarization the parameter integral has Gamma(eps) times the integral of x(1-x)[mass squared - x(1-x)q squared - i0]^(-eps). Its residue is the mass-independent integral 1/6 times the same spin and colour prefactor. The remaining box is finite. The mass enters the logarithmic finite part. All four complex poles agree within 0.00478 host uncertainties and finite terms differ by more than 1e12 host uncertainties.

Recomputed here from the published host record and this package (complex distance over the host u_abs):

| chart | eps^-1 pole pull | eps^0 finite difference / host u_abs |
|---|---|---|
| `raw\|mu=mt` | 0.004777 | 3.2713e+13 |
| `exp\|mu=mt` | 0.002806 | 2.0218e+13 |
| `raw\|mu2=1` | 0.000140 | 1.0567e+12 |
| `exp\|mu2=1` | 0.000156 | 1.1775e+12 |

`verify.py` enforces this scope: a tree match above 16 digits is accepted only for (D1232, order -1, real part) against the exact printed D0141 raw|mu=mt or exp|mu=mt eps^-1 real value in `benchmarks/massless-bubble-insertions-final12-gg8-qqbar4/results.json`, which must sit at the D0141 mu=m_t record of the published file, same sign, at most 4 component pairs (exactly 4 in the repository at the base revision); in a repository checkout it also checks the published file digest and recomputes the pole pulls (< 0.005) and the finite-part separations (> 1e12).

## Quantity and charts

Signed Re and Im of 2 sum_{spins,colours} B^* M_G in GeV^-2: unaveraged, bare, 't Hooft-Veltman scheme (D_s = D = 4 - 2 eps), Feynman gauge, g_s = y_t = 1; gg with physical polarisation sums. m_t = binary64(173.3) = 3048725841497293/17592186044416 GeV. X = K (Im S, -Re S), K = 2/((16 pi^2)^2 m_t^2), S = sum_r R_r M_r in exp|mu=mt master units (e^{eps gamma_E} d^Dk/(i pi^{D/2}) per loop, m_t = 1). With S the exp|mu=mt Laurent series and L = ln(1/m_t^2):

| chart | relation |
|---|---|
| `raw\|mu=mt` | S e^{-2 gamma_E eps} |
| `exp\|mu=mt` | S |
| `raw\|mu2=1` | S e^{(2L - 2 gamma_E) eps} |
| `exp\|mu2=1` | S e^{2 L eps} |

Each entry gives `re`, `im` (46 significant digits), `u_abs_35d`, `u_abs` (printed outward rounding), `u_rel`, `numerical_zero` and the allowance `parts`. All numbers are copied verbatim from the producer's results (chart keys renamed only); `manifest.json` pins a SHA-256 digest of every graph's numbers and of every complete producer graph record.

Allowance: u_abs_35d = ceil35(10 x aliasing bound + |route A - B| + propagated master |A - B| + master serialization + half-ULP(Re) + half-ULP(Im) of the 46-digit prints + |Decimal - mpmath| + 1e-95 rel); numerical zeros: u_abs_35d^2 >= re^2 + im^2; printed u_abs: Decimal(printed) >= binary64(printed) >= u_abs_35d

## Graphs

| graph | cell | top lines | top mask | 5-line masks | words | masters | B242 masters | exporter controls | clean-room numerator | eps^1 | Re eps^0 (`exp\|mu=mt`) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| D1232 | `gg-two_loop_born-0` | 6 | 245 | [117, 181, 241] | 748 | 40 | - | 8/8 | wave 3 16/16 + 32/32 | yes | `-1.121261774550180653651713480205462830232673984e-6` |
| D1259 | `gg-two_loop_born-0` | 6 | 237 | [205] | 264 | 25 | - | 8/8 | wave 3 16/16 + 32/32 | omitted | `1.091958170466178096354031758639250638028967124e-7` |
| D1351 | `gg-two_loop_born-0` | 6 | 231 | [103, 167, 227] | 885 | 23 | - | 7/8 | wave 3 16/16 + 32/32 | yes | `3.645056007724514297001512023252116306321299941e-6` |
| D1402 | `gg-two_loop_born-0` | 6 | 215 | [87, 151, 211] | 885 | 24 | - | 7/8 | wave 3 16/16 + 32/32 | yes | `2.311690374572449800053428023845404614142428151e-6` |
| D2898 | `gg-two_loop_born-0` | 6 | 246 | [118, 182, 242] | 844 | 33 | [90, 94, 112, 113, 114] | 7/8 | wave 2 16/16 + 32/32 | yes | `-1.072096198261573863408278801977458310940308648e-7` |
| D3633 | `gg-two_loop_born-0` | 6 | 245 | [117, 181, 241] | 295 | 40 | - | 8/8 | wave 3 16/16 + 32/32 | yes | `-1.106418877500060697358735907279628058858885978e-9` |

### Additional labels per graph

#### D1232

- UV simple-pole exception: Re(eps^-1) = -7.476693864135824096297956189674699113502694817e-8 (identical in all 4 charts) agrees with the published D0141 mu=m_t values -7.47669386413582400790617325114e-8 (raw|mu=mt, 17 significant digits) and -7.47669386413582410271066059077e-8 (exp|mu=mt, 16 significant digits); complex pole pulls over the host u_abs: raw|mu=mt 0.004777, exp|mu=mt 0.002806, raw|mu2=1 0.000140, exp|mu2=1 0.000156. Finite parts differ (>= 1.0567e+12 host u_abs).
- Clean-room Feynman-rule numerator verification (wave 3, GPT 6.3 Astra): 16/16 exact and 32/32 modular matches across D = 4..7 at archived500.

#### D1259

- Supplementary eps^+1 omitted: masters 1, 3, 4 and 28 would require order +3 (science orders eps^-4..eps^0 need at most order +2).
- Clean-room Feynman-rule numerator verification (wave 3, GPT 6.3 Astra): 16/16 exact and 32/32 modular matches across D = 4..7 at archived500.

#### D1351

- Structural null colour pivot 0: exporter built-in controls 7/8 (the first colour-pivot density rescaling changes 0 exported words); 7/7 effective controls detected; exact SU(3) projection: active pivots [1, 2].
- Clean-room wave 3 needed the orientation of incoming edge 12 at vertex 6 (flowing from 5 to 6, positive sign) besides the corrected triple-gluon phase; no fitted factors.
- Clean-room Feynman-rule numerator verification (wave 3, GPT 6.3 Astra): 16/16 exact and 32/32 modular matches across D = 4..7 at archived500.

#### D1402

- Structural null colour pivot 0: exporter built-in controls 7/8 (the first colour-pivot density rescaling changes 0 exported words); 7/7 effective controls detected; exact SU(3) projection: active pivots [1, 2].
- Clean-room wave 3 needed the orientation of incoming edge 12 at vertex 6 (flowing from 5 to 6, positive sign) besides the corrected triple-gluon phase; no fitted factors.
- Clean-room Feynman-rule numerator verification (wave 3, GPT 6.3 Astra): 16/16 exact and 32/32 modular matches across D = 4..7 at archived500.

#### D2898

- Structural null colour pivot 0: exporter built-in controls 7/8 (the first colour-pivot density rescaling changes 0 exported words); 7/7 effective controls detected; exact SU(3) projection: active pivots [1].
- Uses the B242 masters 90, 94, 112, 113 and 114 (certified eps^-4..eps^+10 with the tenfold alias allowance; the listed vanishing poles are zeros); does not use master 115.
- Clean-room Feynman-rule numerator verification (wave 2, GPT 6.3 Astra): 16/16 exact and 32/32 modular matches across D = 4..7 at archived500.

#### D3633

- Clean-room Feynman-rule numerator verification (wave 3, GPT 6.3 Astra): 16/16 exact and 32/32 modular matches across D = 4..7 at archived500.

## Findings

- (a) Inventory: 6/6 targets released with label (gg 6, FamId); 0 withheld; FamId 5-line closure 15 / 15 = 100.0% with the published batch B1 and B2 packages.
- (b) Master bank (not shipped): B242 certified eps^-4..eps^+10 (eps^+11..eps^+15 withheld), complete 116-master bank common eps^-4..eps^+2; master 115 residual ratios up to 2.1406 (tenfold allowance; unused).
- (c) Independent algebra: Independent unsigned 64-bit Montgomery elimination with overflow correction. All seed rows, quadratic exporter words and 12 differentiated operators. Two paired rational slices give modular evidence, not a symbolic identity proof. Reverse duplicate symmetry rows collapsed. 370 comparisons, 0 mismatches; exact row-LCM checks on 115 rows (1175 entries), 624 matrix comparisons, 0 mismatches. Exporter: null colour pivot 0 on D1351, D1402, D2898 (7/7 effective controls); clean-room numerators 16/16 exact + 32/32 modular on all 6.
- (d) Independent contraction: 190-digit complex and 185-digit Decimal with exact rational expansion. Array order is candidate A then independent values. Fresh B242 and supplemental B205/B227 solves, plus new transforms of prior independent B211/B241 samples. No candidate master needed in the independent contraction. Orders lists give the highest master order for science, add one for supplementary. 236 entries, 176 nonzero components, 0 beyond 0.5 ULP, 96 high poles, 708 chart checks, 0 failures.
- (e) Ultraviolet simple-pole allow-list: one entry, proved above.
- (f) Negative controls: producer NC1..NC4 fire; certification row, branch, reduction and scale controls; clean-room waves 2 and 3 (76 of 76 and 656 of 656 trials detected).
- (g) Repository overlap audit: see below.
- (h) Resources: certification 5261.43 CPU-s charged; producer 2252.71 CPU-s; clean-room waves 17.376548 and 45.809258 CPU-s; 0 remote runs; 0.00 CHF.

## Overlap audit

Full scan of every tracked file at the base revision `0794b1a2` (6,215 files, 1682 gzip members, 0 unreadable; includes `benchmarks/m0d83a1568c-fambeam-5line-16graphs` and `benchmarks/m8fe7e9b8b1-crossed-5line-famheavy-5graphs`): 280 component values of the 6 graphs; **4 signed component pairs above 16 digits, all from one published occurrence on the allow-listed entry**, **0 unexplained**, **0 unsigned**, maximum common significant digits elsewhere 16; 0 graph-ID overlap, 0 key collisions, 0 value-bearing records; 11 metadata-only stable-id references under benchmarks/ and 12 in the dashboard status tables. Equal non-zero components between graphs of this package above 16 digits: 0.

## Public-text transformations

- producer-internal chart keys of the exponential-measure charts and of the mu^2 = 1 GeV^2 raw chart -> exp|mu=mt, exp|mu2=1 and raw|mu2=1 (same conventions; the repository's public chart names)
- the batch A stage label of the producer -> 'batch A'; workspace-relative paths, internal file names and step names in the producer's disclosures -> plain descriptions of the same steps
- exporter-check fields carrying workspace paths (export directory, process note, export origin) are omitted from the per-graph exporter record
- a routing fixture whose file name carries an internal tag -> its package directory (gzip routing fixture)

## Verification

`python3 verify.py` (Python 3 standard library, offline; writes nothing) checks the pins, schema, identity and counts, labels and disclosures, verbatim value digests, value format, outward-rounded uncertainties, zero floors, vanishing orders, constants, exact chart transport, the allow-list entry, the overlap guard (tree scan of benchmarks/ and dashboard/ when run inside the repository), public-text hygiene and the summary. `python3 verify.py --inject all` runs every registered negative control and exits 0 only if each one is detected; `--inject MODE` runs one control and exits 1 when it is detected; an unknown mode exits 2. With mpmath importable, an extra cross-check recomputes the constants and a set of chart transports.

## Files

- `README.md` (this file), `results.json`, `identity.json`, `catalogue_entries.json`, `manifest.json`, `verify.py`, `verification_summary.json`, `MANIFEST.sha256`.
