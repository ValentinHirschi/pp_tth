# M0d83a1568c FamBeam and FamBeamHeavy on 5-line masters: all 16 n_l^0 two-loop targets, qqbar 2 and gg 14 (release with label)

Bare single-graph Born interferences of **16** two-loop n_l^0 graphs of the integral family **M0d83a1568c** in the **FamBeam** and **FamBeamHeavy** charts, whose reductions need **5-line masters**: **D605** and **D588** in `qqbar-two_loop_born-0` and **D3720**, **D3728**, **D3707**, **D3710**, **D1400**, **D1369**, **D1552**, **D1536**, **D1566**, **D1543**, **D2944**, **D3273**, **D3019** and **D3236** in `gg-two_loop_born-0`, at the archived 500 GeV event, orders eps^-4..eps^0 in 4 charts (raw and exp measure x mu = m_t and mu^2 = 1 GeV^2), with eps^-8..eps^-5 and auxiliary eps^1. This closes **16 / 16 = 100.0% of the FamBeam and FamBeamHeavy 5-line targets**. Verdict **16/16 release-with-label**; the producer's master file is **withheld above eps^+3** and not shipped.

## failed_or_unmet_first

Release steward (Claude Opus 5.5):

- The release request's headline '102 / 102 (100.0%) M0d83a1568c <= 5-line graphs' is not reproduced here: the dashboard tables carry no per-graph master line count. This package states only what the repository shows: 99 graphs in the M0d83a1568c batches that need at most 5-line masters (batch A 25 + 19, batch B 9 + 10, FamHeavy 20, this package 16) are all public, and 47 of the 164 family graphs remain open.
- Master file withheld above eps^+3 (independent certification): three extended comparisons at eps^+14/+15 exceed the combined allowance by up to 1.3051x; the file is not shipped; no graph contraction needs an order above eps^+3.
- Two signed real eps^-1 matches above 16 digits with published values are allow-listed, scoped to exact digests: D3710 vs D3685 and D3720 vs D3675, 16 component pairs (4 printed occurrences x 4 charts) each. Both are primitive ultraviolet simple-pole residues proved equal from exact rational traces; finite parts differ. For D3720 the finite imaginary parts differ as strings but are both compatible with zero, so a physical imaginary separation is unproved.
- Single numerator exporter for 13 of the 16 graphs; only D3720, D3710 and D605 have a clean-room Feynman-rule numerator verification. The addendum proof starts from exported words and is supported by modular checks and stored master sums, not by an exact symbolic master evaluation.
- The in-package verifier's tree scan covers benchmarks/ and dashboard/; the full scan of every tracked file at the base revision (6,207 files, 1,682 gzip members) was run by the release steward before the commit.

Independent certification release record (GPT 6.3 Astra), verbatim apart from the public-text transformations below:

- Withhold unrestricted certification through +15. Three extended shared comparisons exceed the combined allowance. FamBeam index 57 at +14 reaches 1.19425026549 and both index 18 entries at +15 reach 1.305102281. The analytic equal-mass bubble times tadpole confirms the latter shortfall on the batch A crossed-19 bank side. The producer claimed comparisons only through +3.
- Independent extraction at +13 to +15 loses precision when subtracting lower poles amplified by 2^384. The 142 excesses in this diagnostic cannot establish producer defects. Full-grid reconstruction uses producer samples and cannot replace independent integration. No graph uses these orders.
- Ledger covers measured compute jobs, including failed probes. Shell inspection, orchestration and report writing were outside the job timer. The first hash step used centisecond resolution. An exact all-process accounting is unavailable.

Ultraviolet simple-pole addendum (GPT 6.3 Astra), verbatim:

- Finite imaginary strings differ, but both are compatible with zero. A physical imaginary separation is unproved.
- Withhold masters_m0d83_crossed_5line_v2_hp.json above +3. Order +1 for graphs is auxiliary.
- The proof starts at exported words. Modular checks and stored master sums support the reductions, without an independent numerator generator or exact symbolic master evaluation.
- Two timer setup failures preceded measurement. A conservative overhead reserve is separate from measured CPU.

Clean-room numerator check, wave 2 (GPT 6.3 Astra; reference record covering D3720, D3710, D605 and five graphs outside this package), verbatim:

- The archive has only archived500 and colour-folded words. The second point tests independent arithmetic only. Separate archived pivot polynomials are unavailable.
- D605, D660 and D2898 have six distinct denominators despite their five-line labels in the brief. D3687 has mask 250.
- The first diagnostic exposed reversed current and bridge order in D660 and a floating zero in D1754. Corrected before the full run. Frozen signs, points, routes and normalizations unchanged.
- Pointwise leading tensors differ. Equality holds for the metric-contracted primitive trace.
- The initial timer lookup failed before input inspection. A reserve covers setup and ledger finalization.

Producer run record (Claude Opus 5.5), with the public-text transformations below:

- none unmet in scope: 16 / 16 graphs harvested (2 qqbar + 14 gg), all exporter_complete = true, N = 40 aliasing >= 86.0 digits on every crossed 5-line master in all 8 systems, 0 exporter cap kills, all gates and negative controls pass
- BUG CAUGHT AND FIXED BEFORE USE (Laurent extraction): the first run of the producer's FamBeam Laurent-extraction script had the same import-order defect that an earlier independent audit found in the block-250 v2 reference run (working precision set to 640 bits before importing the flow module, which resets it to 352 bits); its output was overwritten and never used for the bank or the contraction. Fixed: precision set after all imports and asserted to be 640 bits inside the Cauchy step; analytic check: union master 0/1 (massive tadpole^2) vs (e^{eps gamma_E} Gamma(-1 + eps))^2 agrees to 1e-118.2 on the unrounded N = 40 coefficients, eps^-2..15, both charts
- FAILED STEPS (no effect on deliverables, CPU counted): two Laurent re-runs (exit 1: the new analytic check evaluated Gamma at its pole; 3.14 CPU-s) and one boundary-branch-flip control flow (exit 1: wrong command-line form; 0.45 CPU-s, re-run). A further Laurent re-run used a check that started its running maximum at 0.0 (reported 0.0 falsely) and was re-run with the final files. One Laurent admission was refused by the gate cap and re-run after the logged cap change
- DEVIATIONS (logged): gate caps changed twice (G1 1000 -> 1300 -> 1500, G2 6200 -> 2500, G3 4000 -> 3600 -> 6000, G4 400 -> 600; hard cap 11,600 / production stop 10,800 unchanged). exporter_complete rule clarified: the exporter control "wrong colour factor (first colour-pivot density x 9/8)" is a structural null when the exporter report shows colour pivot 0 changes 0 words (gg graphs with first carrying pivot 1: D3720, D3728 in the first run; D1400, D1552, D1566, D2944, D3273 in the v2 run); the carrying-pivot x 9/8 control is required and is detected for all 16
- NOTE (precision budget): the per-graph u_rel at eps^0 is essentially unchanged from the first run to v2 (max 1.4e-43 over science orders) because it is dominated by the <= 4-line masters inherited unchanged from the batch A crossed-19 bank (N = 20) and the 46-digit printing half-ULP, not by the crossed 5-line masters that the N = 40 upgrade improved
- NOTE (first-run deficit check): the measured N = 20 aliasing |c20 - c40| exceeds the first-run allowance 10 alias + AB only for the 3-line master 18 (mask 224) at eps^0 and eps^2 (max 1.862, both charts, same finding as the block-250 v2 reference run) and stays within the first-run allowance including its 1e-60 serialization term (max 0.707); no crossed 5-line master exceeded its first-run allowance; v2 - first-run Laurent: 0 coefficients outside the first-run own allowance (424 checks per chart); v2 vs first-run graph values: 0 shortfalls in 288 checks
- NOTE (reuse): the 6 v2 re-exports produced word-for-word identical requests to the first run (0 word / coefficient / metadata discrepancies), so the first-run reductions (fresh-prime verified in the first run) are reused unchanged; the exported graph files differ only in timing fields. The 6 graphs already exporter_complete in the first run (D605, D588, D3720, D3728, D3707, D3710) were not re-exported; their status is read from the first-run logs
- NOTE (verifier independence): reductions and fresh-prime verification share the compiled modular IBP engine (as in the first run); flows, contraction and exporter are single implementations. The unmetered budget monitor never fired and was stopped at the end
- EXCLUSION: uncertainties exclude upstream binary64 rounding of the archived500 kinematics; small unmetered work (inspection, hashing, exporter checks, word comparisons, the run record) is outside the producer's ledger, estimated < 15 CPU-s

Producer results file:

- none

## Credits and authorization

- Producer: **Claude Opus 5.5** (numerator exports, modular IBP reductions, N = 40 differential-equation solution of the eight FamBeam and FamBeamHeavy systems, high-precision contraction). Release packaging: **Claude Opus 5.5**.
- Independent cross-model certification: **GPT 6.3 Astra** (independent fixed-point Taylor solver of both unions, independent sparse modular elimination at fresh 64-bit primes, 160-digit contraction, exact chart transport, negative controls, repository census), the **D3720/D3675 ultraviolet simple-pole addendum**, and the **clean-room Feynman-rule numerator verification** of D3720, D3710 and D605.
- AUTHORIZED for public benchmark release by the independent cross-model certification (GPT 6.3 Astra: release all 16 graphs with labels, withhold the unrestricted master file) and its D3720/D3675 ultraviolet simple-pole addendum (GPT 6.3 Astra: 16/16 release-with-label, prior labels preserved), with two digest-scoped real eps^-1 allow-list entries (D3710 vs D3685, D3720 vs D3675). Graph-only release: the producer's master file is withheld above eps^+3 and not shipped.

## Dashboard move

To be applied by the dashboard steward from `catalogue_entries.json`, after the pending moves of `benchmarks/m8fe7e9b8b1-batchA-crossed17` (17), `benchmarks/m0d83a1568c-batchC2-6line-2graphs` (2), `benchmarks/m8fe7e9b8b1-batchA-crossed-final18` (18), `benchmarks/m8fe7e9b8b1-batchB2-5line-3graphs` (3), `benchmarks/m8fe7e9b8b1-batchB1-5line-6graphs` (6), `benchmarks/m0d83a1568c-famheavy-5line-20graphs` (20), `benchmarks/m8fe7e9b8b1-crossed-5line-famheavy-5graphs` (5); not by this commit: **16 x `not_started -> complete (release with label)`**

- `gg-two_loop_born-0`: **1,577 -> 1,591 / 3,313** (+14)
- `qqbar-two_loop_born-0`: **384 -> 386 / 639** (+2)
- public two-loop coverage: **2,491 -> 2,507 / 4,482 (55.6% -> 55.9%)**, 0 duplicates, 0 key collisions
- family M0d83a1568c (n_l^0): **117 / 164** public after this package (101 before), **47 open**; FamBeam and FamBeamHeavy 5-line targets: **16 / 16 = 100.0%**
- every graph of the M0d83a1568c batches whose reductions need at most 5-line masters is public after this package (99 graphs: batch A 25 + 19, batch B 9 + 10, FamHeavy 20, this package 16)
- new_graph_count = 16: every graph is `not_started` at base revision `35fd973f`; 0 graph-ID overlap with the 87 published M0d83a1568c keys or any pending dashboard move
- Key: the composite **(stable_id, cell)**. Display names are per cell.

## Disclosed labels

1. archived500 only
2. Single numerator exporter. Independent reduction starts from its words.
3. Apply per-row serialization of 1e-60 for rows inherited from the batch A crossed-19 bank and 1e-99 for v2 rows, times the sum of absolute components.
4. Upstream binary64 kinematic rounding is excluded. Order +1 is auxiliary.
5. Master file WITHHELD above eps^+3: the producer's master file masters_m0d83_crossed_5line_v2_hp.json (SHA-256 7ef1ec19ba9c8e8cc0ab684c6d9a69eaba84f28befcd1dee840aac9ee09e8752) is not shipped and is withheld from unrestricted reuse above eps^+3. The independent two-radius certification covers all eight FamBeam and FamBeamHeavy systems from eps^-4 through eps^+3; three extended comparisons at eps^+14 and eps^+15 exceed the combined allowance (FamBeam index 57 at +14: 1.1943x; index 18 at +15 in both charts: 1.3051x). No graph contraction of this package needs an order above eps^+3; the digest is pinned for provenance only.
6. Single numerator exporter: the 16 numerators come from the repository's single numerator exporter and the independent reduction starts from its exported words. Clean-room Feynman-rule numerator verification (GPT 6.3 Astra) of D3720, D3710 and D605 from raw Feynman rules: 16/16 exact and 32/32 modular matches each across D = 4..7; for D3720 the exact SU(3) colour projection finds only pivot 1 active, confirming its structural null colour pivot 0. The other 13 graphs carry the single-exporter label without a second implementation.
7. 7 graphs (D3720, D3728, D1400, D1552, D1566, D2944, D3273) have a structural null colour pivot 0 (pivot 0 changes 0 exported words, so the first-pivot density control is vacuous); the carrying-pivot control is detected on all 16 graphs.
8. 3 numerical-zero components of D3728 exceed 0.5 printed ULP at 160 digits and stay within 0.0121 of their u_abs; 0 nonzero components miss.
9. 78 metadata-only stable-id references exist under benchmarks/ (0 value-bearing records).
10. Two digest-scoped real eps^-1 ultraviolet simple-pole exceptions are allow-listed: D3710 vs published D3685 and D3720 vs published D3675 (order -1, real part, all 4 charts, exact values only); all finite parts differ.

Rule: Every graph carries all 10 standing labels plus its additional_labels. All 16 graphs are released with label; none is withheld.

Scope note: this package publishes all 16 FamBeam and FamBeamHeavy 5-line targets of M0d83a1568c: 16 / 16 = 100.0%. With it every graph of the M0d83a1568c batches whose reductions need at most 5-line masters (99 graphs) is public. 117 of the 164 n_l^0 graphs of M0d83a1568c are public after this package and 47 remain open. Public two-loop count: 2,491 -> 2,507 / 4,482 (55.6% -> 55.9%). Graph values only: the master file is withheld above eps^+3.

## Ultraviolet simple-pole allow-list (two digest-scoped entries)

The repository-wide value audit finds exactly two kinds of signed agreement above 16 significant digits with published values, each confined to one order, one component and one published file. Both are allow-listed by exact value and digest only; the allow-list is not widened in any other way.

| entry | this package | published | file | order | component | charts | value | component pairs (printed occurrences x 4 charts) |
|---|---|---|---|---|---|---|---|---|
| 1 | D3710 (FamBeamHeavy, `9c3172f68881475dc6cecaf0fe283aec`) | D3685 (FamId, `bccdde9babd8b54bc488aec32876bd6e`) | `benchmarks/m0d83a1568c-batchB-5line-9graphs/results.json` | eps^-1 | real | 4 | `-2.919392384736114629600897258648732419377968047e-7` | 16 (4 x 4) |
| 2 | D3720 (FamBeam, `57c6de94dc3eb3bb66c9a397f6a870ee`) | D3675 (FamHeavy, `0e425adbef95652d248dd61c2ff6876c`) | `benchmarks/m0d83a1568c-famheavy-5line-20graphs/results.json` | eps^-1 | real | 4 | `-4.816658663050844519462881623617162532326465173e-7` | 16 (4 x 4) |

Proof (both entries). The physical normalisation is X = K (Im S, -Re S) with K = 2/((16 pi^2)^2 m_t^2). Both graphs of each pair have a logarithmically divergent overall ultraviolet region whose simple-pole residue is fixed by the metric-contracted primitive angular trace T of the exported numerator: Res(S/i) = -T/2, hence Re X(eps^-1) = -K T/2. Higher poles vanish, so all four exponential chart transports have constant one at this order and preserve the equality. The exact rational traces and the recomputed residues are:

- **D3710 vs D3685**: T = `10483602641222568360383970576315935661966567762963362761621630689754244189680630685359397478307320987127566736953963302042585648497085110786264214643616514048/47949214747408418461397497440670113721722661456712890432754741671099832211667432372476940262675303653359465700063930292652333093684190594562733455224478475`; -K T/2 = `-2.919392384736114629600897258648732419377968046633167258187276e-7` (recomputed here to 60 digits; printed value `-2.919392384736114629600897258648732419377968047e-7`).
- **D3720 vs D3675**: T = `35984120285505865198183749674231160817705786292928030042695195987656137858229765450888126547314416145024199647514730313065412966571821783887540825369123749888/99753567779428461654460174982497224098628895542791563594071293617435918658168806094011119079543033028083065534604903495195374844484409968602450887543118125`; -K T/2 = `-4.816658663050844519462881623617162532326465173038945471810544e-7` (recomputed here to 60 digits; printed value `-4.816658663050844519462881623617162532326465173e-7`).

Entry 1 (D3710 vs D3685; independent certification): Put q=k-l. Expand all exported words exactly at every epsilon power. Each numerator is at most linear separately in l and q. The three hard one-loop directions have negative superficial degree. Soft massless lines with an adjacent on-shell massive line are integrable. The overall logarithmic term has denominator (l^2)^2 (q^2)^2 (l+q)^2. Rotational averaging replaces (l.a)(q.b) by (l.q)(a.b)/4. Both traces coincide rationally. In Euclidean variables the l vector bubble gives -q times Gamma(1+e) Beta(1-e,1-e) times (q^2)^(-1-e). The remaining radial ultraviolet integral has residue 1/2. Wick signs cancel between five denominators and the quadratic numerator. Multiplying minus half the trace by the physical normalization reproduces both signed residues. Higher poles vanish so all four transports preserve this equality.

Entry 2 (D3720 vs D3675; ultraviolet simple-pole addendum): For both graphs take the componentwise maximum of the 56 index vectors. Positive lines 2,4,5,7,8 give mask 218. Build each numerator as the sum of C_a/i times the product of rho_j raised to max_j minus a_j. Substitute k=l+q and the exact archived Gram matrix. All 11 forms map under p1 exchange p2 and t exchange tbar. The fixed Gram matrix is not invariant. The two constant coefficients differ. At every epsilon power the separate degrees in l and q are at most one. Holding q or l fixed leaves three hard quadratic denominators and degree at most one. Holding k fixed leaves four and degree at most two. All proper ultraviolet degrees are negative. A soft q has q squared and one linear massive denominator. The massless chain carrying the lightlike beam has three collinear denominators for two loop measures of combined transverse scaling degree eight. The massive lines introduce no collinear divergence. The soft endpoints are integrable. Only the mixed quadratic at epsilon zero contributes. Replace (l.a)(q.b) by (l.q)(a.b)/4. The rational coefficient of l.q is identical in both expansions. The hard denominator is (l^2)^2 (q^2)^2 (l+q)^2. Wick signs cancel. Combining the two l denominators with weight 2x and shifting l by (1-x)q gives the vector integral -q Gamma(1+e) Beta(1-e,1-e) (q^2)^(-1-e) in normalized Euclidean measure. With a lower radial cutoff the remaining integral over s=q^2 is proportional to integral ds s^(-1-2e), residue 1/2. Thus Res(S/i)=-trace/2. Multiply by 2/(16 pi^2 binary64(173.3))^2. Only the stripped residue is rational. All four exponential transports have constant one and no higher poles to mix. For each of eight rational functions per graph divide numerator by denominator in ascending powers over the rationals through +5. Convolve exactly with stored decimal master coefficients starting at -4. Orders -5 through -2 vanish within 1e-80 and the unnormalized real residue agrees with -trace/2 within 1e-80. The normalized sums through +1 agree within published bounds. Modular integration by parts checks use the chart-specific scalar product order. An initial check using reversed beam slots for D3675 failed and was corrected from lines 9 and 10.

The 56 exported words of D3720 and D3675 give the same exact rational trace; the clean-room numerator check reproduces the same angular trace at D = 4..7 from raw Feynman rules ("D3720 and D3675 give the same angular trace at both points in every dimension. Contract the quadratic l term at k zero with the metric and divide by -2D for the stripped convention. The two slash factors carry l and k-l up to signs and reversal. The four-dimensional archived trace agrees with the earlier residue calculation. Lower terms and uncontracted leading values differ in 32 of 32 samples."). Addendum comparison: 48 components over 4 charts; finite real parts differ by 3.6754411301469953e-7 (3.6681e43 times the combined bounds); finite imaginary parts are below 1.31e-184 apart and both compatible with zero. Addendum negative controls: a one-sided beam swap changes the exact trace, dropping the first word fails the degree test, moving the permission to order zero rejects all 16 pole pairs, and word sign flips are detected (335, 335, 331, 331).

Finite parts (Re eps^0) of each pair, all 4 charts:

| entry | chart | this package | published |
|---|---|---|---|
| 1 | `raw\|mu=mt` | `-3.241798393562293951078992388543073526986332482e-6` | `-3.484297062604877155606884411377713955155647431e-6` |
| 1 | `exp\|mu=mt` | `-3.578822196855079558788834890642192607488806604e-6` | `-3.821320865897662763316726913476833035658121553e-6` |
| 1 | `raw\|mu2=1` | `2.778016959653438091763295403542978765322692524e-6` | `2.535518290610854887235403380708338337153377575e-6` |
| 1 | `exp\|mu2=1` | `2.440993156360652484053452901443859684820218402e-6` | `2.198494487318069279525560878609219256650903453e-6` |
| 2 | `raw\|mu=mt` | `-5.615285154255884975910447049108484055128480536e-6` | `-5.982829267270584493019974189064180050166494826e-6` |
| 2 | `exp\|mu=mt` | `-6.171335320815209285536025856651834806323262686e-6` | `-6.538879433829908802645552996607530801361276975e-6` |
| 2 | `raw\|mu2=1` | `4.316711627894365073670653989759921185712709750e-6` | `3.949167514879665556561126849804225190674695460e-6` |
| 2 | `exp\|mu2=1` | `3.760661461335040764045075182216570434517927600e-6` | `3.393117348320341246935548042260874439479913310e-6` |

`verify.py` enforces this scope: a tree match above 16 digits is accepted only for (D3710, order -1, real, the exact 46-digit value) in `benchmarks/m0d83a1568c-batchB-5line-9graphs/results.json`, where it must be the D3685 entry, and (D3720, order -1, real, the exact 46-digit value) in `benchmarks/m0d83a1568c-famheavy-5line-20graphs/results.json`, where it must be the D3675 entry, at most 16 component pairs each (exactly 16 in the repository at the base revision); it also recomputes both residues from the exact traces.

## Quantity and charts

Signed Re and Im of 2 sum_{spins,colours} B^* M_G in GeV^-2: unaveraged, bare, 't Hooft-Veltman scheme (D_s = D = 4 - 2 eps), Feynman gauge, g_s = y_t = 1; gg with physical polarisation sums. m_t = binary64(173.3) = 3048725841497293/17592186044416 GeV. X = K (Im S, -Re S), K = 2/((16 pi^2)^2 m_t^2), S = sum_r R_r M_r in exp|mu=mt master units (e^{eps gamma_E} d^Dk/(i pi^{D/2}) per loop, m_t = 1). With S the exp|mu=mt Laurent series and L = ln(1/m_t^2):

| chart | relation |
|---|---|
| `raw\|mu=mt` | S e^{-2 gamma_E eps} |
| `exp\|mu=mt` | S |
| `raw\|mu2=1` | S e^{(2L - 2 gamma_E) eps} |
| `exp\|mu2=1` | S e^{2 L eps} |

Each entry gives `re`, `im` (46 significant digits), `u_abs_35d`, `u_abs` (printed outward rounding), `u_rel`, `numerical_zero` and the allowance `parts`. All numbers are copied verbatim from the producer's results; `manifest.json` pins a SHA-256 digest of every graph's numbers and of every complete producer graph record.

Allowance: u_abs_35d = ceil35(10 x aliasing bound + |route A - route B| + propagated master |A - B| + per-row master serialization (1e-60 rows inherited from the batch A crossed-19 bank, 1e-99 v2 rows) + half-ULP of the 46-digit Re and Im + |Decimal - mpmath| + 1e-95 rel); on numerical zeros (re^2 + im^2 <= u^2) u_abs_35d^2 >= re^2 + im^2 exactly; printed u_abs satisfies Decimal(printed) >= Decimal.from_float(float(printed)) >= Decimal(u_abs_35d); excludes upstream binary64 kinematic rounding

## Graphs

| graph | cell | chart | top lines | top mask | 5-line blocks | words | export | exporter controls | Re eps^0 (`exp\|mu=mt`) | additional labels |
|---|---|---|---|---|---|---|---|---|---|---|
| D605 | `qqbar-two_loop_born-0` | FamBeam | 6 | 215 | [151, 199] | 95 | first run | 8 / 8 detected (+0 structural null) | `-1.922580407486714993867321909185449399821629534e-6` | 1 |
| D588 | `qqbar-two_loop_born-0` | FamBeamHeavy | 6 | 215 | [151, 199] | 95 | first run | 8 / 8 detected (+0 structural null) | `-8.043756797900838930591107877551660464267386052e-6` | 0 |
| D3720 | `gg-two_loop_born-0` | FamBeam | 5 | 218 | [218] | 56 | first run | 7 / 7 detected (+1 structural null) | `-6.171335320815209285536025856651834806323262686e-6` | 3 |
| D3728 | `gg-two_loop_born-0` | FamBeam | 5 | 218 | [218] | 56 | first run | 7 / 7 detected (+1 structural null) | `4.740886408463744646169961429883747065190059948e-6` | 2 |
| D3707 | `gg-two_loop_born-0` | FamBeamHeavy | 5 | 218 | [218] | 56 | first run | 8 / 8 detected (+0 structural null) | `2.959286265931532137089983546353892685588631080e-6` | 0 |
| D3710 | `gg-two_loop_born-0` | FamBeamHeavy | 5 | 218 | [218] | 56 | first run | 8 / 8 detected (+0 structural null) | `-3.578822196855079558788834890642192607488806604e-6` | 2 |
| D1400 | `gg-two_loop_born-0` | FamBeam | 6 | 215 | [151, 199] | 276 | v2 run | 7 / 7 detected (+1 structural null) | `2.110079539426810115281848925777733127693635992e-5` | 1 |
| D1369 | `gg-two_loop_born-0` | FamBeamHeavy | 6 | 215 | [151, 199] | 276 | v2 run | 8 / 8 detected (+0 structural null) | `1.687818489945182016836801010540654188924106417e-5` | 0 |
| D1552 | `gg-two_loop_born-0` | FamBeam | 6 | 222 | [218] | 295 | v2 run | 7 / 7 detected (+1 structural null) | `-2.663779790814190315842996862282007639496696811e-6` | 2 |
| D1536 | `gg-two_loop_born-0` | FamBeamHeavy | 6 | 222 | [218] | 295 | v2 run | 8 / 8 detected (+0 structural null) | `3.804995323443389460128903642009012651015732965e-6` | 0 |
| D1566 | `gg-two_loop_born-0` | FamBeam | 6 | 222 | [218] | 295 | v2 run | 7 / 7 detected (+1 structural null) | `5.860777556917989819745328658903883522979462918e-6` | 1 |
| D1543 | `gg-two_loop_born-0` | FamBeamHeavy | 6 | 222 | [218] | 295 | v2 run | 8 / 8 detected (+0 structural null) | `-1.231580048526533235378804277077315448765758872e-6` | 0 |
| D2944 | `gg-two_loop_born-0` | FamBeam | 6 | 243 | [179, 227] | 213 | v2 run | 7 / 7 detected (+1 structural null) | `8.978947731575353576415579072556705246341730399e-6` | 1 |
| D3273 | `gg-two_loop_born-0` | FamBeam | 6 | 246 | [182, 230] | 213 | v2 run | 7 / 7 detected (+1 structural null) | `1.693567250601653861876974534735574939470580888e-5` | 1 |
| D3019 | `gg-two_loop_born-0` | FamBeamHeavy | 6 | 243 | [179, 227] | 213 | v2 run | 8 / 8 detected (+0 structural null) | `8.670115810759054398115010021466147718981889469e-6` | 0 |
| D3236 | `gg-two_loop_born-0` | FamBeamHeavy | 6 | 246 | [182, 230] | 213 | v2 run | 8 / 8 detected (+0 structural null) | `9.307513641618295688287275410191467665605742170e-6` | 0 |

### Additional labels per graph

#### D605

- Clean-room Feynman-rule numerator verification: 16/16 exact and 32/32 modular matches across D = 4..7.

#### D588

- (none beyond the 10 standing labels)

#### D3720

- Structural null colour pivot 0: 7/7 applicable exporter controls detected (+1 structural null); the carrying pivot is detected.
- UV simple-pole exception 2: Re(eps^-1) = -4.816658663050844519462881623617162532326465173e-7 in all 4 charts equals the published D3675 value (exact 56-word primitive trace match). Finite real parts differ by 3.6754e-7 (3.6681e43 times the combined bounds); finite imaginary parts are both compatible with zero.
- Clean-room Feynman-rule numerator verification: 16/16 exact and 32/32 modular matches across D = 4..7.

#### D3728

- Structural null colour pivot 0: 7/7 applicable exporter controls detected (+1 structural null); the carrying pivot is detected.
- 3 numerical-zero components (exp|mu=mt eps^-3 and eps^-2, raw|mu=mt eps^-2) exceed 0.5 printed ULP; worst 0.0121 of u_abs.

#### D3707

- (none beyond the 10 standing labels)

#### D3710

- UV simple-pole exception 1: Re(eps^-1) = -2.919392384736114629600897258648732419377968047e-7 in all 4 charts equals the published D3685 value. Equal primitive ultraviolet residue only under simultaneous beam and heavy exchange. Finite terms differ.
- Clean-room Feynman-rule numerator verification: 16/16 exact and 32/32 modular matches across D = 4..7.

#### D1400

- Structural null colour pivot 0: 7/7 applicable exporter controls detected (+1 structural null); the carrying pivot is detected.

#### D1369

- (none beyond the 10 standing labels)

#### D1552

- Structural null colour pivot 0: 7/7 applicable exporter controls detected (+1 structural null); the carrying pivot is detected.
- 4-digit floor note: two padded comparisons against the four-digit D1552 absolute floor 1.194e-61 carry insufficient significant digits for an overlap test.

#### D1536

- (none beyond the 10 standing labels)

#### D1566

- Structural null colour pivot 0: 7/7 applicable exporter controls detected (+1 structural null); the carrying pivot is detected.

#### D1543

- (none beyond the 10 standing labels)

#### D2944

- Structural null colour pivot 0: 7/7 applicable exporter controls detected (+1 structural null); the carrying pivot is detected.

#### D3273

- Structural null colour pivot 0: 7/7 applicable exporter controls detected (+1 structural null); the carrying pivot is detected.

#### D3019

- (none beyond the 10 standing labels)

#### D3236

- (none beyond the 10 standing labels)

## Findings

- (a) Inventory: 16/16 targets released with label (FamBeam 8, FamBeamHeavy 8; qqbar 2, gg 14); 0 withheld.
- (b) Master file: certified for all 8 systems from eps^-4 through eps^+3 (0 total exceedances); withheld above eps^+3 (extended comparisons: FamBeam index 57 at +14 1.1943x; index 18 at +15 1.3051x in both charts; 142 higher-order diagnostic excesses are subtraction artefacts and cannot establish producer defects). Prior independent reviewer fixed-point Taylor integrator adapted to the two unions. Hard and two soft boundary regions, lower contour and monodromy projection. No producer flow imports. Eight shifted nodes per radius at 2^-47 and 2^-49 with 832 and 864 fractional bits. Richardson extrapolation through +3. Supplemental 16 nodes at 2^-24 and 896 bits for higher orders.
- (c) Independent algebra: Directly permuted propagators with existing symbolic operator and seed helpers. Independent sparse modular elimination tests derivative and numerator identities modulo the generated relations. At zero deformation the basis has dependencies. This checks integral equality without asserting coefficient uniqueness. 32 graph checks, 0 mismatches. Exporter: 7 structural null colour pivot-0 graphs (D3720, D3728, D1400, D1552, D1566, D2944, D3273); carrying pivot detected on all 16.
- (d) 160-digit audit: Exact rational expansion and 160-decimal-digit contraction of both banks. Complex centre zero for the four low orders where only magnitudes were printed. Exact binomial transport identity through degree nine. 640 entries, 256 zero-floor checks, 1920 directed transports; 3 numerical-zero components of D3728 beyond 0.5 ULP (worst 0.0121 of u_abs), 0 nonzero misses.
- (e) Ultraviolet simple-pole allow-list: two entries, proved above.
- (f) Negative controls: producer 4/4 fire plus exporter built-in controls (8/8, or 7/7 + 1 structural null); certification controls on master, branch, node, word and scale; addendum 4 controls; clean-room 5 control families (76 of 76 trials detected).
- (g) Repository overlap audit: see below.
- (h) Resources: certification 3736.93 CPU-s in 109 measured steps; addendum 80.24148 CPU-s; producer 7705.89 CPU-s; 0 remote runs; 0.00 CHF.

## Overlap audit

Full scan of every tracked file at the base revision `35fd973f` (6,207 files, 1682 gzip members, 0 unreadable; includes `benchmarks/m0d83a1568c-famheavy-5line-20graphs` and `benchmarks/m8fe7e9b8b1-crossed-5line-famheavy-5graphs`): 768 component values of the 16 graphs; **32 signed matches above 16 digits, all 32 on the two allow-listed entries (16 + 16)**, **0 unexplained**, **0 unsigned**, maximum common significant digits elsewhere 0; 0 graph-ID overlap, 0 key collisions, 0 value-bearing records; 78 metadata-only stable-id references under benchmarks/ and 32 in the dashboard status tables. Equal non-zero components between graphs of this package above 16 digits: 0.

## Public-text transformations

- internal aliases of the producer's first (N = 20) run, of the batch A crossed-19 bank and of the block-250 v2 reference run -> 'first run', 'the batch A crossed-19 bank', 'the block-250 v2 reference run'
- internal script, module and step names, an internal precision call and workspace-relative paths in the producer's disclosures -> plain descriptions of the same steps
- internal name of the producer's compiled modular IBP library -> 'compiled modular IBP engine'
- producer-internal system tags of the eight flow systems -> 'FamBeam' / 'FamBeamHeavy' with their top masks
- a routing fixture whose file name carries an internal tag -> its package directory (gzip routing fixture)

## Verification

`python3 verify.py` (Python 3 standard library, offline; writes nothing) checks the pins, schema, identity and counts, labels and disclosures, verbatim value digests, value format, outward-rounded uncertainties, zero floors, vanishing orders, constants, exact chart transport, the two allow-list entries (recomputed from the exact traces), the overlap guard (tree scan of benchmarks/ and dashboard/ when run inside the repository), public-text hygiene and the summary. `python3 verify.py --inject all` runs every registered negative control and exits 0 only if each one is detected; `--inject MODE` runs one control and exits 1 when it is detected; an unknown mode exits 2. With mpmath importable, an extra cross-check recomputes the constants and both residues.

## Files

- `README.md` (this file), `results.json`, `identity.json`, `catalogue_entries.json`, `manifest.json`, `verify.py`, `verification_summary.json`, `MANIFEST.sha256`.
