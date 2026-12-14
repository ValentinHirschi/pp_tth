# M0d83a1568c: 5 six- and seven-line n_l^0 two-loop graphs (release with label)

Bare single-graph full SU(3) Born interferences of **5** two-loop n_l^0 graphs of the integral family **M0d83a1568c** (FamId chart): **D170** (7 lines, mask 253) and **D309** (7 lines, mask 223) in `qqbar-two_loop_born-0`, and **D3687** (mask 250), **D1754** (mask 249), **D1861** (mask 219) in `gg-two_loop_born-0`, at the archived 500 GeV event, science orders eps^-4..eps^0 in 4 charts (raw and exp measure x mu = m_t and mu^2 = 1 GeV^2), supplementary eps^+1 for D3687 only, eps^-8..eps^-5 as diagnostic zeros. Verdict **5/5 release-with-label**; isolated leading-colour coefficients withheld; no master bank shipped.

## failed_or_unmet_first

Release steward (Claude Opus 5.5):

- Full SU(3) graph values, not isolated leading-colour coefficients: D170 (leading N_c^2 support) and D309 (full three-colour QCD with a leading planar term) are released only as full SU(3) bare Born interferences, and their isolated leading-colour coefficients are withheld; the gg graphs D3687, D1754 and D1861 carry no leading-colour claim.
- Historical producer provenance: the values come from the earlier (pre-HEPKit-pivot) producer pipeline; no HEPKit-based end-to-end claim is made.
- Clean-room numerator checks are sampled integrand comparisons at archived500, not polynomial identities. Only D3687 agreed first-shot (Wave 2). D1754 was corrected before the full run (a floating zero); D170 (frozen sign 0/32), D1861 (first-shot exponent) and D309 (initial sign failed at four exact trials) pass only after phase corrections. D3687, D1754 and D1861 keep the single-exporter label.
- Orders: D3687 eps^-4..eps^0 plus supplementary eps^+1; D170, D309, D1754 and D1861 eps^-4..eps^0 only, because eps^+1 needs master 2 at order +4, beyond the certified master range -4..+3 (withheld).
- Master banks not shipped (provenance digests only); masters_batchC4_hp.json is withheld as a bank by the C3-C4 certification (its 6 appended Block 219 masters are uncertified; D170 and D1754 use none of them).
- The C5 certification is a qualified release and the literal C3 carry-forward of the combined producer file fails (D1754 differs from the original C3 file in four imaginary numerical-zero components). This package takes D170 and D1754 from the Batch C4 results and D309 and D1861 from the Batch C5 results; no C3 identity is claimed.
- Repository overlap: D309's real leading pole Re eps^-4 agrees exactly with the published graphs D237 and D260 (4 charts, 32 occurrences in 4 files of one earlier package: 128 signed matches above 16 significant digits). The C5 certification proves it is 7/24 of the normalized heavy-emission Born; it is recorded as a reciprocal overlap exception (128 forward and 128 inverse records). No other match above 16 significant digits exists in the repository (0 unsigned, 0 unexplained).
- Single archived500 event only; uncertainties exclude upstream binary64 kinematic rounding. The certifications ran at earlier repository heads; this release's own full overlap scan ran at dd3d56de.
- Producer deviations and incidents (D0811 not harvested, preregistered gates missed as written, an affinity re-pin incident, an unmetered probe) are disclosed below as a release-steward summary; none changes a released value.

Certification of Block 250 v3 and D3687 (Gemini 4 Neon), verbatim except the public-text transformations below:

- NONE FAILED OR UNMET among required audit gates R1-R5. All 8 pinned SHA-256s unchanged, the serving checkout's working-tree status (64 lines) unchanged, exact row-LCM verified (51/51 monic, 601/601 divisions, 51/51 minimality), zero value-bearing or cross-ID benchmark overlap, uniform < 1e-100 independent ODE precision across all 51 masters (-4..+2, worst two-radius spread 2.711e-107 at [133, +2]), 0/357 strict master exceedances (max ratio 1.360e-3 at [81, -3]), Master 18 analytic 2F1 verified (max error 7.684e-120, 5.989e-7 x allowance), 0/152 unpruned C++17 GF(p) IBP mismatches across 4 fresh slices, 0/40 D3687 v3 contraction exceedances (max ratio 0.06786), 0/64 printed-ULP misses at 160 digits (fixing v2's 28/64 numerical-zero ULP misses), 0/120 transport violations, and 5/5 loud negative controls detected.
- NOTE (standing scope): release-with-label (not plain release) applies to both D3687 and masters_S250_v3_hp.json due to standing labels (single numerator exporter, archived500 only, empirical uncertainties excluding binary64 kinematic rounding, Feynman-gauge bare unaveraged Born interference without amplitude completion, uncertified +4..+15 master tails).
- NOTE (supplementary +3 reference spread): On the 3 tightest 2/3-line masters (10, 15, 18) at supplementary order +3, the 640-bit r2 = 2^-35 circle incurs r^-3 roundoff up to 4.59e-111 while the r1 = 2^-33 circle resolves them to <= 6.30e-117 (0/408 exceedances across all 51 masters through +3, max ratio 1.360e-3) and exact analytic 2F1 verifies Master 18 at +3 to 2.370e-120 (2.660e-7 x allowance). On 132 and 133 at +3, two-radius spread is 1.028e-96 and 1.090e-96 (<= 8.27e-5 x their allowances), completely resolving the prior v2 ambiguity.
- NOTE (shared C1 bank serialization): Across the 288 shared C1 comparisons (-4..+3), 0/288 exceed total combined allowance (max ratio 0.703503 at [18, 0]); the 2 strict-only exceedances (up to 1.67538 at [18, +2]) arise solely from C1's .60e serialization floor, not from v3.
- NOTE (the repository HEAD steward activity): Unrelated repository steward fast-forwarded the repository HEAD from b0e0ebdd4ea3 to b0e0ebdd4ea3 (already included in the full R1b scan of 3,981 files / 875.8 MB; 0 files, 0 hits) and HEAD after audit is ac012795cc58 (2 further commits, 16 new benchmark files, 0 hits).

Certification of D170 and D1754 (Gemini 4 Neon), verbatim except the public-text transformations below:

- Withheld bank: masters_batchC4_hp.json must be withheld as a bank because its 6 appended Block 219 (S219v2) masters (indices 108 through 113, masks 91, 155, 219) are uncertified and sector 155 has an eta=0 basis degeneracy under repair elsewhere. Neither D170 nor D1754 depends on any S219v2 master: all 56 masters used by D170 and all 40 masters used by D1754 come strictly from the earlier-certified Block 249 plus <=5-line bank masters_batchC2_hp.json and are 100 percent bit-exact in C4.
- Corrected pass caveat on D170 numerator (the clean-room numerator check): Clean-room Feynman-rule reconstruction of D170 in IND_NUM matched 32 of 32 exact rational and 64 of 64 modular integrand evaluations across D=4,5,6,7 (96 of 96 and 192 of 192 across the three-graph suite) only after post-unblinding propagator and two-loop measure phase accounting (-1); its initial frozen-sign verdict was FAIL (0 of 32 rational, 0 of 64 modular). Verification covers sampled integrands at archived500 only (no polynomial identity, physical mass conversion and integration excluded).
- Single exporter disclosure on D1754: D1754 retains the standing single-exporter label; exporter summaries were audited (C1 zero mismatches, C2 9.02e-16, Born Ward 0 of 128 nonzero with 64 physical nonzero, 8 of 8 exporter negative controls detected), but no independent second Feynman-rule numerator reconstruction exists for D1754.
- C3 (100-digit) versus C4 (160-digit) rounding on D1754: Four deeply cancelled numerical-zero imaginary entries in results_batchC3_6line.json (magnitudes 5.25e-60 to 2.41e-58) differ from our 190-digit reference by 3.64 to 43.41 printed ULP (within 1.73e-51 of u_abs). All four are resolved in results_batchC3_C4_6line.json (max 0.4855 ULP, zero printed ULP misses across both D170 and D1754).
- Unused master tail certification limit: Unused high-order master tails remain uncertified. the earlier Block 249 certification documented unused +4 excesses on Block 249 masters 104 and 105; we verified that 104 and 105 enter D170 and D1754 only through +1 for science orders (-4..0) and +2 for supplementary +1 (all 11 S249 masters stay strictly inside the the earlier Block 249 certification ODE-certified -4..+3 window). Master 2 (system L, mask 25) is the sole master entering at +4 for supplementary +1 (bit-exact across routes, 52-digit alias floor, zero shortfalls through +4 in the earlier Block 249 certification).
- NC3 detector sensitivity nuance: Perturbing any Block 249 six-line master used by D170 (104, 105, or 106) by 2x its own master allowance fires loudly on the master-bank comparison (ratio 2.0 > 1.0) and on the 160-digit printed contraction comparator (6.14e+42 ULP on 104, 5.30e+46 ULP on 106), while remaining 0.029 to 0.030 of D170's conservative total graph u_abs (dominated by lower-line alias bounds). Scaling a perturbation on 104 or 106 to 2x graph allowance triggers the graph u_abs guard at 2.00 > 1.0.
- Solver method note on D170: D1754 (69,660 rows) passed 4 of 4 slices under full unbounded syzygy cascade. On D170 (1,290,768 rows), our initial unoptimized solver with unbounded syzygy cascade was stopped after 683.0 CPU-s (honestly recorded in the reviewer's ledger); all 4 of 4 D170 slices then passed with zero residual and zero basis pivots using our clean-room Montgomery solver over all 1,290,768 unpruned raw equations with boundary-preserving cascade (every pivot is an exact linear combination of raw unpruned equations, so zero residual deterministically proves exact reduction membership in the full unpruned row space).
- No unmet science gate for D170 or D1754: Both graphs pass R1 through R4 and are disposed release-with-label under results_batchC3_C4_6line.json.

Certification of Block 219 v2, D309 and D1861 (GPT 6.3 Astra), verbatim except the public-text transformations below:

- D1754 differs from the original C3 in four imaginary components compatible with zero, four floor bounds and uncertainty breakdowns. Literal C3 identity fails. Both carried numerical tables match C4 exactly. Withhold the combined file as a bitwise C3 reproduction.
- D309 has seven loop-dependent lines in mask 223. It uses six-line sector 219. The evaluated colour is full three-colour QCD, with a leading planar term. No isolated leading-colour projection is certified.
- D309 initial sign failed at four exact trials. Relative to Born, three extra quark-gluon vertices, three extra fermion and gluon propagators each and two loop measures give i^3 i^3 (-i)^3 i^2 = i. The adjacent-generator commutator supplies the second i. The corrected rule passed fresh holdouts.
- Inherited master 18 exceeds strict allowances at orders 0 and 2. Both fit with stored 61-digit serialization. Master 18 is outside the 32-equation system. Its inherited precision cannot distinguish a 352-bit calculation from higher precision by the printed digits alone.
- D1861 retains a single numerator exporter. The D309 numerator check samples integrands at one archived external point. Modular reduction tests do not prove rational identities at all epsilon.
- Only orders -4 through 0 are released for graphs. Each order +1 requires master 2 at +4. Master tails above +3 are withheld.

Clean-room numerator check Wave 1 (D170) (GPT 6.3 Astra):

- Frozen D170 sign fails all samples. After unblinding, counting propagator and two-loop measure phases gives minus one and resolves the difference. This is a corrected pass only.
- Full conventional dimensional regularization matches only at dimension four. The archived projection has four-dimensional external states.
- Only colour-folded words are stored. Each graph has a single active pivot. Zero pivots are inferred from colour algebra and summary metadata.
- The ledger meters numerical jobs. Discovery, shell overhead and reporting were not metered. Exact whole-run CPU is unavailable.

Clean-room numerator check Wave 2 (D3687, D1754) (GPT 6.3 Astra):

- The archive has only archived500 and colour-folded words. The second point tests independent arithmetic only. Separate archived pivot polynomials are unavailable.
- D605, D660 and D2898 have six distinct denominators despite their five-line labels in the brief. D3687 has mask 250.
- The first diagnostic exposed reversed current and bridge order in D660 and a floating zero in D1754. Corrected before the full run. Frozen signs, points, routes and normalizations unchanged.
- Pointwise leading tensors differ. Equality holds for the metric-contracted primitive trace.
- The initial timer lookup failed before input inspection. A reserve covers setup and ledger finalization.

Clean-room numerator check Wave 3 (D1861) (GPT 6.3 Astra):

- First-shot requirement failed. At loop 0 in dimensions 4 and 5 only D1232, D1259 and D3633 matched initially. The frozen exponent used plus triples. Converting real f to the commutator basis i f requires division by i per triple. This reverses D1861, D0707 and D1811. The corrected exponent gives 8 for Wave 2 D2898 and 6 for D3687 before closed-loop signs. D1351 and D1402 also needed incoming edge 12 at vertex 6 with positive sign since it flows from 5 to 6. No fitted factors. Original protocol and first diagnostics preserved.
- Only folded words at archived500 are available. At the second point only the independent arithmetic can be cross-checked. Individual pivot values lack separate archived polynomials.

Clean-room numerator check within the C5 certification (D309; items 3 and 5 of that list) (GPT 6.3 Astra):

- D309 initial sign failed at four exact trials. Relative to Born, three extra quark-gluon vertices, three extra fermion and gluon propagators each and two loop measures give i^3 i^3 (-i)^3 i^2 = i. The adjacent-generator commutator supplies the second i. The corrected rule passed fresh holdouts.
- D1861 retains a single numerator exporter. The D309 numerator check samples integrands at one archived external point. Modular reduction tests do not prove rational identities at all epsilon.

Producer run record, Block 250 v3 (Claude Opus 5.5; release-steward summary):

- UNMET (side study, not used by D3687): the diagnostic flow of the mask-251 block did not reach eta = 0 within its 450 CPU-s cap (stopped cleanly at route-A node 40 of 89); its cost to eta = 0 is an extrapolation, not a measurement.
- UNMET (side study): the mask-251 eta -> infinity boundary has no class-b region, so no class-b residual exists; classes a and c reach 2^-591.73 and 2^-585.45 at one eps point only (other eps points and route B not probed).
- NOTE (Master 18): the v3 bank differs from the analytic value by at most 7.68377e-120 over orders -4..+2, at most 5.98948e-7 of its allowance; it is not bit-identical to the analytic 40-node sum.
- NOTE (review reference): 0 / 357 master entries exceed the v3 allowance (max ratio 1.360e-03); the reference's own two-radius spread reaches 4.8e-97 (masters 132/133 at +2), so it confirms v3 only to that level.
- NOTE (D3687 u_abs): 160-digit Decimal and mpmath contraction, but the 46-significant-digit print is kept, so u_abs at eps^0 and eps^+1 is dominated by the half-ULP of the print (max u_rel 2.810e-45); vanishing orders -6 and -5 carry residuals 2.4e-106 and 2.6e-104, inside u_abs.
- NOTE: 4 combined shortfalls remain against the earlier v1 bank (its known N = 20 aliasing deficit, masters 134/135 at eps^0 and eps^2); 0 shortfalls against the 6-line Batch C1 bank (288 checks).
- NOTE (single implementation): flows, reduction, exporter words and contraction code are unchanged copies of the earlier Block 250 runs; the reduction-tamper control acts at contraction level (the earlier fresh-prime verification covers the identical reduction).

Producer run record, Batch C4 (Claude Opus 5.5; release-steward summary):

- UNMET: the three Block 219 graphs (D309, D1861, D0811) were not harvested in Batch C4: the first Block 219 union basis was degenerate at eta = 0 in sector 155. D309 and D1861 were harvested later on the repaired Block 219 v2 basis (Batch C5, released here); D0811 remains open.
- UNMET (cost, producer error): two Block 219 reduction attempts spent 762.9 CPU-s and at most 909 CPU-s before failing or being stopped; an over-broad process match also stopped the metering wrapper of the second, so its ledger line is a wall-clock upper bound.
- UNMET (D0811): its export was stopped at 571.7 CPU-s and was not checkpointed.
- NOTE: D170 closed and harvested on Block 249 (89 construction primes, 56 masters, eps degree 11), verified at fresh primes: 4 inline and 8 pruned-fresh checks, 0 mismatches.
- UNMET (preregistered gates as written): the synthetic 640-bit transform gate (150 digits) reached 77.0 digits over orders -4..35 because the gate ignored the inherent r^-(n+4) amplification (science orders -4..0 >= 171.4 digits); 26 shared masters agree with N = 40 to only 47.3-59.5 digits (< 60), every difference inside the earlier bank's allowance, and the merged bank keeps the earlier records.
- DEVIATIONS: an opt-in basis-rotation reduction mode ran only for D1861 and failed loudly, exposing the degeneracy; D170 used the unchanged path. Master 18 is checked analytically on the merged bank (|A - analytic| <= 4.42485e-60, at most 0.704 of its allowance with the serialization term). D1754 was re-verified at 4 fresh primes x 2 fresh eps (8 checks, 0 mismatches). A first fresh-prime selection aborted on its own freshness assertion and was rerun.
- INCIDENT (producer error, process hygiene): a CPU-affinity re-pin of this batch's idle metering wrappers also matched 16 idle wrapper processes of other runs of the same account; they were restored to the default mask about one minute later. Compute processes were always pinned.
- NOTE: no harvested Batch C4 graph uses the new Block 219 masters, so the branch-flip control fires at master level only.
- EXCLUSION: uncertainties exclude upstream binary64 kinematic rounding of the archived500 point; unmetered inspection and hashing work is estimated below 30 CPU-s.

Producer run record, Batch C5 (Block 219 v2) (Claude Opus 5.5; release-steward summary):

- UNMET: the D0811 export hit its 2000 CPU-s cap before its summary and controls; D0811 was not reduced or contracted (harvest 2 of 3: D309, D1861).
- DEVIATION (basis check): at eta = 0 the derivative-closed selection has 23 masters, so the preregistered criterion was replaced by: the eta = 0 selection is a subset of the v2 basis, the sector-155 pair is identical at eta = 0 and eta = 5, and the bases are equal at eta = 5 (all true; the old basis fails the subset test).
- INCIDENT: one unpinned, unmetered read-only sizing probe (about 35 CPU-s) is not in the ledger.
- LIMIT: eps^+1 is not certified for any contracted graph of the batch (needs master order +4; certified range -4..+3).
- NOTE: one negative control's first run crashed on its tampered schedule (the control fired) and was rerun to record the rejection.

## Credits and authorization

- Producer and release packaging: **Claude Opus 5.5**.
- Independent cross-model certifications: **Gemini 4 Neon** (Block 250 v3 and D3687; D170 and D1754) and **GPT 6.3 Astra** (Block 219 v2, D309 and D1861, with the proof of the shared real leading pole).
- Clean-room numerator checks and colour inventories: **GPT 6.3 Astra**.
- AUTHORIZED for public benchmark release by three independent cross-model certifications: Gemini 4 Neon for Block 250 v3 and D3687 (PASS), Gemini 4 Neon for D170 and D1754 (PASS-WITH-FINDINGS) and GPT 6.3 Astra for D309 and D1861 (qualified individual releases, orders eps^-4..eps^0, with the proved shared real leading pole of D309), all 5 graphs release-with-label, and by the clean-room numerator checks of GPT 6.3 Astra cited with their exact first-shot or corrected status. Graph-only release: no master bank is shipped.

## Producer provenance

See disclosed label 3 (historical pre-HEPKit-pivot producer pipeline; no HEPKit-based end-to-end claim).

## Dashboard move

To be applied by the dashboard steward from `catalogue_entries.json`, after the 8 pending moves of `benchmarks/meac331a29c-le6-leading-nc-8graphs`; not by this commit: **5 x `not_started -> complete (release with label)`**.

- `qqbar-two_loop_born-0`: **388 -> 390 / 639** (+2)
- `gg-two_loop_born-0`: **1,603 -> 1,606 / 3,313** (+3)
- public two-loop coverage: **2,521 -> 2,526 / 4,482 (56.2% -> 56.4%)** (dashboard tables 2,513 + 8 pending), 0 duplicates, 0 key collisions
- family M0d83a1568c (n_l^0): **117 -> 122 / 164** public, **42 open**
- q qbar graphs with leading N_c^2 support: **188 -> 190 / 214** public
- every graph is `not_started` at base revision `dd3d56de`; key: the composite **(stable_id, cell)**

## Disclosed labels

1. archived500 only: a single archived 500 GeV event (m_t = binary64(173.3) GeV); no other phase-space point. Uncertainties exclude upstream binary64 kinematic rounding.
2. Full SU(3) bare unaveraged complex Born interference 2 sum_{spins,colours} B^* M_G of each individual graph, in GeV^-2, with unit couplings (g_s = y_t = 1), four-dimensional external states in the 't Hooft-Veltman scheme (D_s = D = 4 - 2 eps) and Feynman gauge; gauge dependent; no cell or amplitude completion; isolated leading-colour coefficients withheld (D170 and D309 are full SU(3) values, not leading-colour projections).
3. Historical producer provenance: all 5 graphs were computed by the earlier (pre-HEPKit-pivot) producer pipeline (numerator exporter, modular IBP reduction, differential-equation master banks and high-precision contraction); this is non-HEPKit provenance and no HEPKit-based end-to-end claim is made for these values.
4. Graph orders: science orders eps^-4..eps^0 for all 5 graphs; supplementary eps^+1 for D3687 only (its masters are certified through eps^+3); eps^+1 withheld for D170, D309, D1754 and D1861 (needs master 2 at eps^+4, beyond the certified master range); eps^-8..eps^-5 printed as diagnostic numerical zeros.
5. Master banks not shipped (provenance digests only); masters_batchC4_hp.json is withheld as a bank. Release covers graph values only.
6. Use the printed absolute uncertainties u_abs; entries flagged numerical_zero (|value| <= u_abs) are zero within u_abs and their residual digits carry no physical precision.
7. Clean-room numerator checks (GPT 6.3 Astra) compare sampled folded integrands at archived500 for D = 4, 5, 6, 7; no polynomial identity is claimed. Status per graph is given exactly: first-shot agreement (D3687) or corrected pass (D170, D309, D1754, D1861).

Rule: Every graph carries all standing labels plus its additional_labels. All 5 graphs are released with label; none is withheld.

5 bare single-graph two-loop n_l^0 Born interferences of M0d83a1568c at the archived 500 GeV event: q qbar D170 (7 lines, mask 253) and D309 (7 lines, mask 223); gg D3687 (mask 250), D1754 (mask 249) and D1861 (mask 219). Public two-loop count 2,521 -> 2,526 / 4,482 (56.2% -> 56.4%) after the pending moves of the preceding package.

Certification standing labels for D3687 (Gemini 4 Neon):

- Archived500 kinematic point only (m_t = binary64(173.3) GeV). Empirical uncertainties exclude upstream binary64 kinematic rounding; digits printed beyond stated allowances are informational.
- Individual gauge-dependent graph D3687 (gg-two_loop_born-0, stable_id 7fa4f5f2b2f7ba439782fe0bf7b8fd0a) in Feynman gauge: bare signed unaveraged complex Born interference 2 sum_{spins,colours} B^* M_G in GeV^-2, unit couplings g_s = y_t = 1, 't Hooft-Veltman scheme (D_s = D = 4 - 2 eps), physical gluon polarisation sums; no amplitude completion.
- Four charts (raw|mu=mt, exp|mu=mt, raw|mu2=1, exp|mu2=1). Science orders -4 through 0; supplementary +1. Vanishing orders -8 through -5 and numerical-zero orders -4 through -1 denote values consistent with zero within u_abs.
- Single numerator exporter implementation (the producer's D3687 numerator export); no independent second numerator exporter.
- Master bank masters_S250_v3_hp.json certified uniformly through orders -4..+2 across all 51 masters (< 1e-100 independent two-radius reference spread, 0/357 strict exceedances) and through supplementary +3 (0/408 on r1 = 2^-33); unused higher-order tails (+4..+15) are not certified. Route B transports the D1 odd-grid route difference (B = c40 + (c20B - c20A)).
- Published D3687 schema retains 46 significant digits so science/supplementary u_abs at orders 0 and +1 is dominated by the 46-digit half-ULP (max u_rel 2.810e-45), whereas full-precision independent contraction agrees with stored v3 contraction to <= 1.344e-93 relative.

## Quantity and charts

signed Re and Im of 2 sum_{spins,colours} B^* M_G in GeV^-2, unaveraged, bare, 't Hooft-Veltman (D_s = D = 4 - 2 eps), Feynman gauge, g_s = y_t = 1; gg: physical polarisation sums as in the exporter (calibrated against the public opposite-beam-reference values).

X = K (Im S, -Re S), K = 2/((16 pi^2)^2 m_t^2), S = sum_r R_r M_r in exp|mu=mt master units (e^{eps gamma_E} d^Dk/(i pi^{D/2}) per loop, m_t = 1). m_t = binary64(173.3) = 3048725841497293/17592186044416 GeV; L = ln(1/m_t^2):

| chart | relation |
|---|---|
| `raw\|mu=mt` | S e^{-2 gamma_E eps} |
| `exp\|mu=mt` | S |
| `raw\|mu2=1` | S e^{(2L - 2 gamma_E) eps} |
| `exp\|mu2=1` | S e^{2 L eps} |

Each entry gives `re`, `im` (46 significant digits), `u_abs_35d`, `u_abs`, `u_rel`, `numerical_zero` and the allowance `parts`. All numbers are copied verbatim from the producer results; `manifest.json` pins a SHA-256 digest of every graph's numbers and of every complete producer graph record.

Allowance: u_abs_35d = ceil35(10 x aliasing bound + |route A - route B| + propagated master |A - B| + master serialization + half-ULP of the 46-digit Re and Im + |Decimal - mpmath| + 1e-95 rel); on numerical zeros (re^2 + im^2 <= u^2) u_abs_35d^2 >= re^2 + im^2 exactly; printed u_abs satisfies Decimal(printed) >= Decimal.from_float(float(printed)) >= Decimal(u_abs_35d); excludes upstream binary64 kinematic rounding.

## Graphs

| graph | cell | lines / mask | master block | certification | clean-room numerator | orders | Re eps^0 (`exp\|mu=mt`) |
|---|---|---|---|---|---|---|---|
| D170 | `qqbar-two_loop_born-0` | 7 / 253 | Block 249 (6-line; 56 masters used with lower-line masters of the earlier certified banks) | Gemini 4 Neon: PASS-WITH-FINDINGS | corrected pass (frozen sign failed) | eps^-4..eps^0 | `1.118836051094139656960383517437603636456022349e-5` |
| D309 | `qqbar-two_loop_born-0` | 7 / 223 | Block 219 v2 (basis 155; 32 masters, sector 219) | GPT 6.3 Astra: Qualified individual releases. Literal C3 carry-forward fails. | corrected pass (initial sign failed at four exact trials) | eps^-4..eps^0 | `5.033067756960029375397664473070183406048495640e-7` |
| D3687 | `gg-two_loop_born-0` | 6 / 250 | Block 250 v3 (S250; 51 masters) | Gemini 4 Neon: PASS | first-shot agreement | eps^-4..eps^+1 | `1.819034001399493867690465325424712090513271815e-6` |
| D1754 | `gg-two_loop_born-0` | 6 / 249 | Block 249 (6-line; 40 masters used) | Gemini 4 Neon: PASS-WITH-FINDINGS | corrected before the full run | eps^-4..eps^0 | `9.950442186456947576673503264035701758527626189e-7` |
| D1861 | `gg-two_loop_born-0` | 6 / 219 | Block 219 v2 (basis 155; 23 masters used) | GPT 6.3 Astra: Qualified individual releases. Literal C3 carry-forward fails. | corrected pass (first-shot exponent failed) | eps^-4..eps^0 | `-1.811908478233648220031060978331068808258607534e-6` |

### Additional labels per graph

#### D170

- Seven loop lines, top mask 253, reduced on the 6-line Block 249 basis (56 masters) with lower-line masters of the earlier certified banks; values from the Batch C4 results only.
- Withheld master bank: masters_batchC4_hp.json is withheld as a bank (its 6 appended Block 219 masters are uncertified); D170 uses none of them.
- q qbar colour: leading N_c^2 support (normalized inventory: C_A^2 1/4, N^2 coefficient 1/4, SU(3) 9/4); the value is the full SU(3) graph and the isolated leading-colour coefficient is withheld.
- Certification (Gemini 4 Neon): PASS-WITH-FINDINGS, release-with-label; clean-room numerator: corrected pass only (frozen sign failed 0/32).

#### D309

- Seven loop lines, top mask 223, reduced on the 6-line sector 219 of the Block 219 v2 basis (basis 155; 32 masters); values from the Batch C5 results, orders eps^-4..eps^0 only.
- Colour: full three-colour QCD with a leading planar term (normalized inventory, imaginary part: C_A^2 1/4, C_F C_A -1, N^2 -1/4, N^0 1/2, SU(3) -7/4); no isolated leading-colour projection is certified and the isolated coefficient is withheld.
- Shared real leading pole: Re eps^-4 of D309 equals Re eps^-4 of the published graphs D237 and D260 in all 4 charts (the chart factors have constant term one); the C5 certification proves it is 7/24 times the normalized heavy-emission Born at this point (exact contraction with the leading rational reduction, 20 master poles, 78 checks); the next poles differ. Recorded as a reciprocal overlap exception (identity.json /overlap_exceptions).
- Certification (GPT 6.3 Astra): qualified individual release, release-with-label; clean-room numerator: corrected pass (initial sign failed at four exact trials).

#### D3687

- Six loop lines, top mask 250, reduced on the Block 250 v3 bank (51 masters, certified uniformly eps^-4..eps^+2 below 1e-100 and through supplementary eps^+3); supplementary eps^+1 released.
- Single numerator exporter (no second exporter); clean-room numerator Wave 2: first-shot agreement (16 exact, 32 modular, D = 4..7).
- gg colour support (independent inventory): full, gauge, gauge_N1, gauge_N3; full SU(3) graph value, no leading-colour claim.
- Certification (Gemini 4 Neon): PASS, release-with-label.

#### D1754

- Six loop lines, top mask 249, reduced on the 6-line Block 249 basis (40 masters); values from the Batch C4 results only.
- Single numerator exporter; clean-room numerator Wave 2: corrected before the full run (a floating zero); the C3-C4 certification predates Wave 2.
- gg colour support (independent inventory): full, gauge, gauge_N3; full SU(3) graph value, no leading-colour claim.
- Certification (Gemini 4 Neon): PASS-WITH-FINDINGS, release-with-label.

#### D1861

- Six loop lines, top mask 219, reduced on the Block 219 v2 basis (23 masters used); values from the Batch C5 results, orders eps^-4..eps^0 only.
- Single numerator exporter with summary checks; clean-room numerator Wave 3: corrected pass (first-shot exponent failed).
- gg colour support (independent inventory): full, gauge, gauge_N1, gauge_N3; full SU(3) graph value, no leading-colour claim.
- Certification (GPT 6.3 Astra): qualified individual release, release-with-label.

## Findings

- (a) Inventory: 5/5 targets released with label (q qbar 2, gg 3); 0 withheld.
- (b) Certifications: Gemini 4 Neon PASS (D3687), Gemini 4 Neon PASS-WITH-FINDINGS (D170, D1754), GPT 6.3 Astra qualified individual releases (D309, D1861).
- (c) Master banks (not shipped): Block 250 v3 certified eps^-4..eps^+2 (supplementary +3); Block 219 v2 and the Batch C5 bank eps^-4..eps^+3; the Batch C4 bank withheld.
- (d) Clean-room numerators: D3687 first-shot agreement; D1754 corrected before the full run; D170, D309 and D1861 corrected passes.
- (e) Shared real leading pole of D309 with D237 and D260: 7/24 of the normalized heavy-emission Born (proof in the C5 certification; slice and digest in identity.json).
- (f) Repository overlap audit: see below.
- (g) Resources: 0 remote runs; 0.00 CHF.

## Overlap audit

Full scan of every tracked file at the base revision `dd3d56de` (6231 files, 1682 gzip members, 0 unreadable): every printed Re and Im component of the 5 graphs (science orders and D3687's eps^+1, 4 charts) against every digit run of 16 or more characters. **128 signed and 0 unsigned matches above 16 significant digits, all of them D309 Re eps^-4** (one value, identical in the 4 charts) at 32 occurrences of the published Re eps^-4 of D237 and D260 in 4 files of one earlier package; positive controls 4/4; 0 graph-ID overlap, 0 key collisions, 0 value-bearing duplicate keys. These are the proved shared real leading pole and are recorded in `identity.json` as 128 forward and 128 inverse exception records (raw-file digests, keys, pointers and byte offsets, literal digests and the proof digest).

## Public-text transformations

- certification texts that name review workspace aliases are restated with the aliases written out: the serving checkout's working-tree status (64 lines) unchanged; the repository HEAD; (the producer's D3687 numerator export); masters_batchC4_hp.json, masters_batchC2_hp.json, results_batchC3_6line.json and results_batchC3_C4_6line.json without workspace directories; the clean-room numerator check (for the alias of the Wave 1 check); the earlier Block 249 certification (for its alias); the reviewer's ledger (for the ledger alias); one numerator-check item says whole-run instead of the original compound word for the whole working period. No other change
- the three producer run records carry workspace scripts, process-matching commands, process ids, CPU sets, tool names and internal step names; their failed_or_unmet_first lists are given as a release-steward summary of the same items (producer_disclosures). The complete records are pinned by SHA-256 and content digest in manifest.json
- per-graph producer file locations and reduction job names are omitted (the complete producer graph records are pinned by digest in manifest.json)

## Verification

`python3 verify.py` (Python 3 standard library, offline; writes nothing) checks the pins and split manifest, schema, identity and counts, labels and disclosures, findings, verbatim value digests, value format, uncertainty consistency, zero floors and high poles, constants, the exact chart transport, the overlap-exception registry (pairing, multiplicity, literals, recomputed proof), the repository guard, public-text hygiene and the summary. `python3 verify.py --inject all` runs every registered negative control and exits 0 only if each one is detected with its predicted diagnostic; `--inject MODE` runs one control and exits 1 when it is detected; an unknown mode exits 2. With mpmath importable, an extra cross-check recomputes the constants, the chart transports and the leading-pole prediction.

Repository guard: inside a checkout, `verify.py` reads the value-bearing benchmark result tables (`results.json`, `release-table.json` and their gzip forms under `benchmarks/`) and the raw bytes of the 4 files named by the exception registry. It fails on a graph record that carries numerical values under one of the 5 (stable_id, cell) keys, on a value of this package printed to more than 16 significant digits in a table that cites neither this package nor the graph's stable id, and on any exception file whose digest, recorded literals or set of agreements differ from the registry. Stable-id mentions in metadata are counted for information only; a built-in self-test confirms that later citations of this package keep the verifier green.

## Files

- `README.md` (this file), `results.json`, `identity.json`, `catalogue_entries.json`, `manifest.json`, `verify.py`, `verification_summary.json`, `MANIFEST.sha256`.
