# M8fe7e9b8b1 crossed FamHeavy 5-line n_l^0 graphs (qqbar 3, gg 2; release with label, master bank withheld)

Five individual, gauge-dependent, bare n_l^0 two-loop graphs of integral family M8fe7e9b8b1 in the crossed FamHeavy chart, reduced to masters with at most five lines, evaluated at the archived 500 GeV phase-space point. Producer and release packaging: Claude Opus 5.5. Independent cross-model certification: GPT 6.3 Astra, verdict **RELEASE FIVE GRAPHS WITH LABELS / WITHHOLD FULL MASTER BANK**.

## failed_or_unmet_first

### review

- Withhold the complete 105-master bank for -4 through +3. Masters 12 and 24 fail at -4 and -3 even after H241 calibration and serialization.
- The original 50-digit M8C clause fails on five system comparisons involving four distinct indices. All fit the M8C allowances.
- H241 measured/model 11.95818884 exceeds 10. This diagnostic became report-only after the run. The numeric threshold was absent from preregistration.
- D5500 detects 7/8 exporter controls. Pivot 0 changes zero words. Pivot 1 changes 263 words and its carrying-colour controls fire.

### producer

- UNMET (G3 scope): 5 of 25 crossed 5-line graphs harvested (3 of 9 qqbar, 2 of 16 gg); not harvested: qqbar D591, D592, D603, D587, D578, D598; gg D2736, D3626, D3656, D1276, D2989, D3162, D3253, D1225, D1359, D1387, D1393, D1372, D1398, D1368 (production stop 8,800 CPU-s: see remaining_graphs)
- G3 results: exporter gates: C2 > 1e-13 []; controls not 8/8 ['D5500']
- G4: exporter built-in controls 7/8 (not 8/8) for D5500: undetected ['wrong colour factor (first colour-pivot density x 9/8)']; pivot 0 changes 0 words (first carrying pivot 1) -> no-op, 7/7 applicable detected
- UNMET (G1 scope): FamBeam and FamBeamHeavy crossed A5 blocks were not built (budget went first to the FamHeavy qqbar systems in the preregistered order). Systems B211, B227, B242, X211, X227, X242 and their graphs remain open.
- UNMET: D592 (qqbar) skipped under the preregistered admission rule (H227 flows plus red/ver projected about 1,440 CPU-s, which did not fit). Its reduction was stopped and is in the ledger.
- UNMET: D591 (qqbar) reduction paused at 25 of about 60 primes to give D314 (earlier in the qqbar order) the budget. Resuming it (about 600 CPU-s for red and ver) does not fit under the 8,800 production stop. Its exporter and checkpoint are kept.
- DEVIATION: the vs_M8C clause 'digits >= 50' was infeasible (the M8C bank's own alias minimum is 47.9 d). The gate actually applied was ratio to the M8C allowance <= 1 and digits >= M8C own alias digits - 1. The count below 50 is still reported per system.
- DEVIATION: the alias20 calibration gate (ratio <= 10) was not preregistered and is now report-only. Each system's 40-point alias bounds are inflated by log10(max(1, ratio)): 0.93 / 0.26 / 1.08 / 0.34 d for H220 / H205 / H241 / H211. Before this change H241 (ratio 11.96) failed that gate.
- LEDGER REPAIRS: red-D592 and red-D591 were stopped by signal and their time records were lost. Ledger cpu_s were entered manually as upper bounds (37.0 and 680.0). Three steps were admitted while the meter was crashed on the malformed red-D592 line; all would have passed admission. The producer's run wrapper now refuses to admit a step unless the meter returns OK.
- NOTES: D5500 exporter has 7/8 controls (the documented pivot-0 no-op). D314 has 1 benchmark census listing mention (name only, not value-bearing; 0 value overlaps). Pre-prereg pilot block FamHeavy 87 (calibration) is the only work done before the prereg. The mpmath import location was pinned in the producer's flow script to avoid a slow package-store search.

### producer results

- harvest: 5 of 25 crossed 5-line targets (3 qqbar + 2 gg); not harvested: D1225, D1276, D1359, D1368, D1372, D1387, D1393, D1398, D2736, D2989, D3162, D3253, D3626, D3656, D578, D587, D591, D592, D598, D603
- exporter gates: C2 > 1e-13 []; controls not 8/8 ['D5500']

### release steward

- Release steward overlap note (non-matches, disclosed): the full pre-commit scan of all 6,199 tracked files at ac012795 (1,682 gzip members, 0 unreadable) found 0 signed and 0 unsigned matches above 16 significant digits, 0 graph-ID overlap, 0 key collisions and 0 value-bearing records (14 stable-id metadata references: 4 under benchmarks/, 10 in dashboard tables). The largest agreement elsewhere is 16 significant digits (204 digit runs in 17 files): leading-pole coefficients (Re eps^-2 of D660, D365, D5381, D5500; Re and Im eps^-1 of D314) agree with binary64-printed values of other benchmarks in at most 16 digits, below the 17-digit match threshold.
- Release steward scope note: the in-package verifier's in-tree overlap guard scans benchmarks/ and dashboard/ rather than every tracked file; the certification scan ran at base revision 1cdc0f1e (3,997 files) with a delta scan of the fast-forward to ac012795; the full scan of every tracked file at ac012795 above was run by the release steward before the commit.
- Release steward wording note: the requested disclosed-label figure '<= 0.0562x' for the 17 new 5-line masters is published as 'maximum ratio 0.0562x' because the recorded maximum serialization ratio is 0.056218 (just above 0.0562, far below 1); every other quoted figure (852.66x, 372.86x, <= 1.43e-67, 0.089929x, 11.958x) is a rounding or bound that holds as stated.
- Release steward bank note: the withheld 105-master bank digest is verified for provenance only (unchanged before and after the release); no master values are shipped, and the package certifies graph values only.

## Disclosed labels

1. Complete 105-master bank WITHHELD: the producer's complete 105-master bank (masters_m8fe7_crossed_5line_hp.json, SHA-256 65d820621a35de07c3a91a47bfa5c81a2f3b2799ce3751021bf0a9f1f7ce1b03) is not shipped and is not certified for reuse; its digest is pinned for provenance only. Masters 12 and 24 have analytically vanishing orders eps^-4 and eps^-3 whose stored residuals exceed the widened allowances by 852.66x and 372.86x (maximum graph impact <= 1.43e-67 of any graph allowance even without cancellations). All 17 new 5-line masters pass eps^-4..eps^+3 with serialization (maximum ratio 0.0562x); the common verified range across all 105 masters is eps^-2..eps^+3; unrestricted reuse above eps^+3 remains withheld.
2. Single numerator exporter: the 5 numerators come from the repository's single numerator exporter, and the independent reduction starts from its exported words (no second numerator implementation). D5500 detects 7/8 exporter controls (the structural null colour pivot-0 control changes 0 words; all 7/7 applicable controls fire). 0/136 nonzero components exceed 0.5 ULP at 160 digits; worst graph modulus ratio 0.089929x; 0 zero-floor violations; 0 allow-list entries (0 cross-ID overlaps across 3,997 files in the certification scan).
3. H241 calibration and M8C note: the post-preregistration H241 alias widening (measured/model 11.958x) is insufficient for the analytically vanishing eps^-4 and eps^-3 poles of masters 12 and 24 (zero 352-bit reset contamination detected); 5 comparisons against M8C (the certified crossed <=4-line master banks of batch A) miss the original 50-digit criterion while satisfying the M8C allowances.

## Quantity and charts

- Quantity: signed Re and Im of 2 sum_{spins,colours} B^* M_G in GeV^-2, unaveraged, bare, 't Hooft-Veltman (D_s = D = 4 - 2 eps), Feynman gauge, g_s = y_t = 1 (as batch A)
- Normalisation: X = K (Im S, -Re S), K = 2/((16 pi^2)^2 m_t^2), S = sum_r R_r M_r in exp|mu=mt master units (e^{eps gamma_E} d^Dk/(i pi^{D/2}) per loop, m_t = 1)
- Point: archived500 (archived 500 GeV phase-space point), m_t = binary64(173.3) GeV (exact: 3048725841497293/17592186044416 GeV)
- Charts: raw|mu=mt, exp|mu=mt, raw|mu2=1, exp|mu2=1. c(raw|mu=mt) = -2 gamma_E, c(exp|mu=mt) = 0, c(raw|mu2=1) = 2L - 2 gamma_E, c(exp|mu2=1) = 2L with L = ln(1/m_t^2); chart b = exp((c_b - c_a) eps) x chart a
- Orders: eps^-8..eps^-5 (vanishing checks), eps^-4..eps^0 (science), eps^1 supplementary (eps1_supplementary, all 5 graphs)
- Uncertainty: u_abs_35d = ceil35(10 x aliasing bound + |route A - B| + propagated master |A - B| + master serialization + half-ULP(Re) + half-ULP(Im) of the 46-digit prints + |Decimal - mpmath| + 1e-95 rel); numerical zeros: u_abs_35d^2 >= re^2 + im^2; printed u_abs: Decimal(printed) >= binary64(printed) >= u_abs_35d
- Key: (stable_id, cell); display names are not unique across cells

## Graphs

| graph | cell | stable_id | top mask | 5-line masks | system | words | nonzero master coefficients | exporter controls |
|---|---|---|---|---|---|---|---|---|
| D660 | qqbar-two_loop_born-0 | 96f445836b6a19913a9909ccc0bd9704 | 252 | 220 | H220 | 263 | 30 | 8/8 |
| D314 | qqbar-two_loop_born-0 | 469a75779ffb735c669c6d44fddb89f7 | 245 | 117, 181, 241 | H241 | 844 | 40 | 8/8 |
| D365 | qqbar-two_loop_born-0 | 2addccf07a855e108c4777fe733fe48b | 237 | 205 | H205 | 294 | 25 | 8/8 |
| D5381 | gg-two_loop_born-0 | 40c8e1b02b8f640dcdec18289ea38bce | 252 | 220 | H220 | 263 | 30 | 8/8 |
| D5500 | gg-two_loop_born-0 | 9610a24a3ac2b8d9e5a3255dd7f7ad1a | 252 | 220 | H220 | 263 | 30 | 7/8 |

#### D660

qqbar-two_loop_born-0, FamHeavy, inventory family gauge-top-line, top mask 252, 5-line masks [220], system H220; masters 12/24 in the reduction: [12, 24].

exp|mu=mt (Re, Im, u_abs):

- eps^-2: -2.891831112667058568871966868301964786730970107e-8, -1.337519525857254407997245116192079616663978233e-66 (u_abs 5.52e-53)
- eps^-1: 1.077062559873987475627752925881326592996132821e-9, 3.239083796584295019091420288448401413682411077e-8 (u_abs 1.05e-52)
- eps^0: -1.158274909144091635474555229627469173462458033e-7, -1.660767314839209997652314154816049779098878259e-7 (u_abs 1.48e-51)
- eps^1 (supplementary): 2.337167099880625976994818025506683817616108177e-6, -9.698532986277109258583153188255741853437281226e-7 (u_abs 1.02e-50)

#### D314

qqbar-two_loop_born-0, FamHeavy, inventory family single-heavy-top-side-and-cross-line, top mask 245, 5-line masks [117, 181, 241], system H241; masters 12/24 in the reduction: [12, 24].

exp|mu=mt (Re, Im, u_abs):

- eps^-2: 2.670505150573312693232121405751146497375908901e-106, 5.334694377965312039433297578097042846359756865e-114 (u_abs 8.25e-60)
- eps^-1: -1.872945840027559341904244091483175502390557760e-7, 8.987971828346663164684288400159011914071983629e-7 (u_abs 1.02e-51)
- eps^0: -2.818119571498323051550390022004328285057120331e-6, 3.171638478232846745080132551768444050971955486e-7 (u_abs 5.52e-51)
- eps^1 (supplementary): -2.761347999230321314517317536003091110490467793e-6, -1.345389785847502396923092177626702378957901375e-6 (u_abs 1.02e-50)

#### D365

qqbar-two_loop_born-0, FamHeavy, inventory family gauge-top-line, top mask 237, 5-line masks [205], system H205; masters 12/24 in the reduction: none.

exp|mu=mt (Re, Im, u_abs):

- eps^-2: -2.233053784270833911898260573679447820996765257e-8, -1.098921059414270005588996625341467948393743775e-65 (u_abs 5.02e-53)
- eps^-1: -5.161870724576370990090040614719741989652327254e-8, -3.933993717876105519194682719564655253528935241e-8 (u_abs 1.01e-52)
- eps^0: 2.617844227960809694533274679284882139488386103e-7, -4.413201664437056573989256797023685644180187304e-7 (u_abs 1.02e-51)
- eps^1 (supplementary): 2.612342026628605775673861941494110581036304884e-6, -1.803361160164461927184576535009363148821675765e-7 (u_abs 5.52e-51)

#### D5381

gg-two_loop_born-0, FamHeavy, inventory family two-loop-vertex-top-line, top mask 252, 5-line masks [220], system H220; masters 12/24 in the reduction: [12, 24].

exp|mu=mt (Re, Im, u_abs):

- eps^-2: -2.179848196497243533099220515629772366396713893e-8, 5.341008440446749798214284292583913100748080902e-107 (u_abs 5.33e-53)
- eps^-1: 1.098914833228581894672814994781531384749931431e-9, 2.195131027578026550739829478348896363428551484e-8 (u_abs 8.62e-53)
- eps^0: -8.976451854660923513407246504370339796411122859e-8, -1.241599921058388261623227699614903901841796439e-7 (u_abs 8.49e-52)
- eps^1 (supplementary): 1.703131451779628737011314201645729427520987815e-6, -6.980180043346372945327569537490858298871748673e-7 (u_abs 8.35e-51)

#### D5500

gg-two_loop_born-0, FamHeavy, inventory family two-loop-vertex-top-line, top mask 252, 5-line masks [220], system H220; masters 12/24 in the reduction: [12, 24].

exp|mu=mt (Re, Im, u_abs):

- eps^-2: -4.615117242232744107700502021027273053535352084e-8, 1.068201541964252509790943862380430723842546531e-106 (u_abs 5.91e-53)
- eps^-1: 1.351837981359921242321878557582952134706890533e-9, 5.484501735868954038530668182737767725654867162e-8 (u_abs 1.44e-52)
- eps^0: -1.817121991044712042191604769193388301610611503e-7, -2.663588100586257471161452036968418265598936644e-7 (u_abs 1.85e-51)
- eps^1 (supplementary): 3.804877395277246614461202134555505380763798481e-6, -1.590072337683428512796054429590343542168354989e-6 (u_abs 1.81e-50)

Additional labels:

- 7/8 controls, 7/7 applicable. First carrying colour pivot 1.

## Standing labels

1. Individual gauge-dependent bare n_l^0 two-loop graphs in Feynman gauge at archived500 only. Six propagators with at most five-line masters. No amplitude, gauge-invariant sum or full campaign claim.
2. Signed complex twice Born interference summed over spin and colour, unaveraged, unit couplings, inverse square GeV, D_s = D = 4 - 2 eps, binary64 top mass 173.3 GeV.
3. raw and exponential conventions at mu=mt and mu squared=1 GeV squared. The producer's lower-case exponential-measure chart tag is published as exp (exp|mu=mt, exp|mu2=1), and raw|mu=1 as raw|mu2=1. Orders -4 through 0 are primary, -8 through -5 are zero checks, +1 is supplementary.
4. Empirical absolute uncertainties exclude upstream kinematic rounding. Numerical-zero components have no significant printed-digit guarantee. No graph is an algebraic zero.
5. Single numerator exporter. Independent verification begins at the exported rational words. No second numerator implementation.
6. Graph-only authorization covers the five pinned values and their full stated allowances. The bank is withheld as a unit. The four failing coefficients contribute at most 1.43e-67 of any graph allowance even without cancellations.
7. Post-preregistration H241 alias widening and M8C 50-digit exception must accompany release. D5500 carries the 7/8 pivot-0 exception.

Label rule: Every graph carries the 7 standing labels of the certification and the bank label; D5500 carries its additional exporter-control label; the 3 disclosed labels apply to the whole package and are carried verbatim in README.md, results.json, identity.json, manifest.json and catalogue_entries.json.

Release authorization: Independent cross-model certification (GPT 6.3 Astra): RELEASE FIVE GRAPHS WITH LABELS / WITHHOLD FULL MASTER BANK. Graph-only authorization: the five pinned graph values (D660, D314, D365, D5381, D5500) with their full stated allowances are released with labels; the producer's complete 105-master bank is withheld as a unit.

## Master bank (withheld)

- Master bank withheld: the producer's complete 105-master bank is withheld as a unit (not shipped, not certified for reuse); the 5 graph values are released with their full stated allowances, which cover the 4 failing coefficients of masters 12 and 24 (impact <= 1.43e-67 of any graph allowance); unrestricted reuse above eps^+3 remains withheld.
- Verified common orders across all 105 masters: eps^-2..eps^+3; the remaining 103 masters and the 17 new 5-line masters: eps^-4..eps^+3. Above eps^+3: Uncertified. No unrestricted reuse. DFT replay at higher orders is not independent accuracy evidence.
- Proof that the eps^-4 and eps^-3 coefficients of masters 12 and 24 vanish: Shifting k by l for line 6, or using k directly for line 7, factors both 12 and 24 into a unit-mass tadpole times an equal-mass bubble of momentum squared mH^2. Their product is exp(2 gamma_E e) Gamma(1+e)^2 2F1(1,e;3/2;mH^2/4) / ((1-e)e^2). The numerator is analytic at zero. Both higher poles vanish exactly. The stored A magnitudes 3.55446427e-120 and 9.15263040e-121 exceed the respective widened limits. Do not silently zero or widen the pinned bank.
- The pinned producer bank digest is recorded in manifest.json (inputs_sha256.producer_masters) for provenance only; no master values are shipped, and unrestricted reuse above eps^+3 remains withheld.

## Standing notes

- Chart labels: the producer's lower-case exponential-measure chart keys are renamed to exp|mu=mt and exp|mu2=1, and raw|mu=1 to raw|mu2=1; the numbers are copied verbatim (the verifier re-keys them to the producer chart names and checks the producer digest).
- Orders: eps^-4..eps^0 are the science orders; eps^-8..eps^-5 are vanishing checks (all numerical zeros, as are eps^-4 and eps^-3); eps^1 is supplementary and available in all 4 charts for all 5 graphs. The leading nonzero order is eps^-2 for D660, D365, D5381 and D5500 and eps^-1 for D314.
- Masters 12 and 24 in the reductions: D314 (H241) uses both at R leading order 0 and D660, D5381, D5500 (H220) at R leading order -1; D365 (H205) uses neither. Their 4 failing stored coefficients contribute at most 1.43e-67 of any graph allowance even without cancellations.
- Shared H220 host: D660 (qqbar), D5381 and D5500 (gg) share the 6-line top mask 252 and the 5-line mask 220 with 263 exported words each; their values differ (0 internal matches above 16 digits between graphs of this package).
- Credits: producer and release packaging Claude Opus 5.5; independent cross-model certification GPT 6.3 Astra.

Scope note: this package publishes 5 crossed FamHeavy n_l^0 graphs of M8fe7e9b8b1 on 5-line masters: qqbar D660, D314 and D365 (qqbar-two_loop_born-0) and gg D5381 and D5500 (gg-two_loop_born-0), 5 of the 25 open crossed 5-line targets of the producer census (FamHeavy 5 / 15; the FamBeam and FamBeamHeavy blocks were not built). 80 of the 140 n_l^0 graphs of M8fe7e9b8b1 are public after this package and 60 remain open. Public two-loop count: 2,486 -> 2,491 / 4,482 (55.6%). Graph values only: the complete 105-master bank is withheld.

## Findings

- (a) this package publishes 5 crossed FamHeavy n_l^0 graphs of M8fe7e9b8b1 on 5-line masters: qqbar D660, D314 and D365 (qqbar-two_loop_born-0) and gg D5381 and D5500 (gg-two_loop_born-0), 5 of the 25 open crossed 5-line targets of the producer census (FamHeavy 5 / 15; the FamBeam and FamBeamHeavy blocks were not built). 80 of the 140 n_l^0 graphs of M8fe7e9b8b1 are public after this package and 60 remain open. Public two-loop count: 2,486 -> 2,491 / 4,482 (55.6%). Graph values only: the complete 105-master bank is withheld.
- (b) Complete 105-master bank WITHHELD: the producer's complete 105-master bank (masters_m8fe7_crossed_5line_hp.json, SHA-256 65d820621a35de07c3a91a47bfa5c81a2f3b2799ce3751021bf0a9f1f7ce1b03) is not shipped and is not certified for reuse; its digest is pinned for provenance only. Masters 12 and 24 have analytically vanishing orders eps^-4 and eps^-3 whose stored residuals exceed the widened allowances by 852.66x and 372.86x (maximum graph impact <= 1.43e-67 of any graph allowance even without cancellations). All 17 new 5-line masters pass eps^-4..eps^+3 with serialization (maximum ratio 0.0562x); the common verified range across all 105 masters is eps^-2..eps^+3; unrestricted reuse above eps^+3 remains withheld. H241 calibration and M8C note: the post-preregistration H241 alias widening (measured/model 11.958x) is insufficient for the analytically vanishing eps^-4 and eps^-3 poles of masters 12 and 24 (zero 352-bit reset contamination detected); 5 comparisons against M8C (the certified crossed <=4-line master banks of batch A) miss the original 50-digit criterion while satisfying the M8C allowances.
- (c) Independent exact algebra (clean-room unpruned C++ sparse elimination at two full 64-bit primes): 906 A5 comparisons and 10 graph slices, 0 mismatches; 1,927 words. Exporter: C1 0 mismatches and C2 <= 3.29e-14 on all 5 exports; D5500 detects 7/8 built-in controls (pivot 0 changes zero words; pivot 1 changes 263 words and its carrying-colour controls fire, 7/7 applicable); all other graphs 8/8. Single numerator exporter.
- (d) Independent 160-digit contraction: 0 / 136 nonzero components exceed 0.5 printed ULP (maximum 0.4995); 100 numerical-zero components (stored) exceed 0.5 ULP within their absolute uncertainties; 0 zero-floor failures; worst component, modulus, tight and transport ratios 0.0899, 0.089929, 0.0900 and 0.0561 of the allowances.
- (e) Certification negative controls fire: doubled master 96 at eps^-3 (ratio 1.94), flipped log(-s12) on master 94 (relative shift 2.80), flipped numerator (nonzero residuals in all 10 slices), half-scale exponent (ratio 2.46e44). Producer controls NC1-NC4 (Feynman -i0 flip, perturbed coefficient, dropped master 101, u_abs minus one printed ULP) all fire.
- (f) Certification overlap scan: 3,997 files (1,139 gzip members), 0 same-ID value records, 0 cross-ID matches, empty allow-list. Release steward full scan at ac012795: 6,199 tracked files, 0 signed and 0 unsigned matches above 16 digits, maximum 16 digits elsewhere, 0 key collisions, 14 metadata-only stable-id references.
- (g) Local runs only, 0 remote runs, 0.00 CHF. Producer 8,560.2 CPU-s (hard cap 9,600); certification 2,486.36 CPU-s (hard cap 3,600).

## Overlap audit

- Rule: every Re and Im component with at least 15 significant digits of every printed entry (eps^-8..eps^1, 4 charts, numerical zeros included) of the 5 graphs is compared with every digit run of 16 or more characters [0-9.] (sign kept, dots removed, leading zeros stripped) whose first 15 significant digits agree; an agreement in more than 16 significant digits is a match (signed: same sign; unsigned: opposite sign); the allow-list is empty, so every match would block the release
- Release steward scan at ac012795cc58c83cf4c6a89b0a62b4d76f71c81b: 6,199 tracked files (1,682 gzip members), 0 signed and 0 unsigned matches above 16 digits, maximum 16 digits elsewhere, 0 graph-ID overlap with the 75 previously published M8fe7e9b8b1 keys, 0 key collisions, 0 value-bearing records; allow-list empty.
- Near coincidences: all are agreements of the leading nonzero pole coefficients (Re eps^-2 of D660, D365, D5381, D5500; Re and Im eps^-1 of D314) with binary64-printed values of other benchmarks in at most 16 significant digits; none reaches the 17-digit match threshold.
- Metadata references: the 5 stable ids occur 14 times without values: 4 under benchmarks/ (a gzip routing fixture of graph topologies naming D5381 and D5500, a qqbar routing fixture and a census listing naming D314) and 10 in the dashboard tables (status not_started); 0 value-bearing records.
- Certification scan: Candidate D314 in routes and census only. Two raw_BM2 records named D314 use 983bf3b4472a0fe93adba95cc5fc3b7c, a different stable ID. D365 name collisions also have a different ID. Candidate D5381 and D5500 occur only in a gzip routing fixture (graph topology, no values). No D660 record.

## Identity and dashboard move

- Public two-loop count (dry run, dashboard/ unchanged): 2,486 -> 2,491 / 4,482 (55.6%); gg-two_loop_born-0 1575 -> 1577 / 3313; qqbar-two_loop_born-0 381 -> 384 / 639.
- Dashboard snapshot 2,420 complete plus the pending moves of benchmarks/m8fe7e9b8b1-batchA-crossed17 (17), benchmarks/m0d83a1568c-batchC2-6line-2graphs (2), benchmarks/m8fe7e9b8b1-batchA-crossed-final18 (18), benchmarks/m8fe7e9b8b1-batchB2-5line-3graphs (3), benchmarks/m8fe7e9b8b1-batchB1-5line-6graphs (6), benchmarks/m0d83a1568c-famheavy-5line-20graphs (20).
- Family M8fe7e9b8b1: 75 of the 140 n_l^0 graphs of M8fe7e9b8b1 were public before this package (batch A 66, batch B2 3, batch B1 6); this package adds the 5 crossed FamHeavy graphs on 5-line masters (qqbar D660, D314, D365; gg D5381, D5500); 80 are public after it and 60 remain open.
- Crossed 5-line census: the producer census lists 25 open crossed 5-line graphs of M8fe7e9b8b1 (FamHeavy 15, FamBeam 5, FamBeamHeavy 5; qqbar 9, gg 16); 5 FamHeavy graphs were harvested and are released here (5 / 25; FamHeavy 5 / 15: qqbar 3 / 5, gg 2 / 10); the FamBeam and FamBeamHeavy A5 blocks were not built and 20 targets remain open.

## Credits

- Producer and release packaging: Claude Opus 5.5.
- Independent cross-model certification: GPT 6.3 Astra.

## Verification

`python3 -B verify.py` (Python 3 standard library only; optional mpmath cross-check) re-checks the file pins, labels, the certification figures quoted by the disclosed labels, value digests against the producer file, the 46-digit format, outward-rounded uncertainties, zero floors, vanishing orders, the 12 chart transports at 120 digits and the overlap guard, and runs every negative control (`--inject all`). See verification_summary.json.
