# M0d83a1568c Block 249 closure: gg D0707 and D1811 (release with label)

Bare single-graph full SU(3) Born interferences of the **2** two-loop n_l^0 graphs **D0707** and **D1811** (7 lines, mask 253) of the integral family **M0d83a1568c** (FamId chart) in `gg-two_loop_born-0`, at the archived 500 GeV event, science orders eps^-4..eps^0 in 4 charts (raw and exp measure x mu = m_t and mu^2 = 1 GeV^2), eps^+1 for D1811 only (genuinely omitted for D0707), eps^-8..eps^-5 as diagnostic zeros. With D386, D1754 and D170 published earlier, this closes **Block 249: 5 / 5 = 100.0%**. Verdict **2/2 release-with-label**; no master bank shipped.

## failed_or_unmet_first

Release steward (Claude Opus 5.5):

- D0707 eps^+1 is omitted, not released: its exact R(eps) pole order 3 on master 2 needs master order +4, beyond the certified master range eps^-4..eps^+3 (verified genuine by the HEPKit review). D0707 is released for eps^-4..eps^0 only; D1811 for eps^-4..eps^+1.
- Clean-room numerator check Wave 3 is a sampled folded-integrand comparison at archived500, not a polynomial identity, and both graphs pass only after the phase correction (the first-shot exponent failed); individual colour pivots lack separate archived polynomials. Both graphs keep the single-exporter label.
- Producer provenance: the values come from the earlier (pre-HEPKit-pivot) producer pipeline; the certification re-checked them with HEPKit tools only, but no HEPKit-based end-to-end production claim is made.
- The certification is PASS-WITH-FINDINGS: its metered CPU (10,772.55 CPU-s) exceeded its 3,600 CPU-s cap because of cold release builds of the HEPKit crates (7,896.14 CPU-s); its runtime verification used 2,876.41 CPU-s, of which 1,713.31 CPU-s were failed or cancelled first attempts. One RustFlow Frobenius check at eta = 0 stopped at a resource limit; the remaining master-bank checks passed.
- Master bank not shipped (provenance digest only); only master orders eps^-4..eps^+3 are certified, at the single archived500 point.
- Producer deviations and incidents (D0811 deferred, unmetered pre-ledger inspection, a deadlocked and two failed preflight steps that wasted CPU, moved gate placement) are disclosed below as a release-steward summary; none changes a released value.
- Single archived500 event only; uncertainties exclude upstream binary64 kinematic rounding. The certification ran at earlier repository heads (its overlap scan at dd3d56de); this release's own full overlap scan ran at ba8ad904 and found no agreement above 16 significant digits.
- The D0707 and D1811 stable ids already appear, without values, in open-target listings of two earlier M0d83a1568c packages, in one topology-route fixture and in the dashboard tables (status not_started); none is value-bearing.

HEPKit-only certification of D0707 and D1811 (Gemini 4 Neon), verbatim except the public-text transformations below:

- BUDGET OVERRUN (COLD CARGO/RUSTC BUILD ONLY): Total metered CPU 10772.55 CPU-s exceeded the 3,600 CPU-s hard cap purely due to cold --release compilation of HEPKit crates in the review workspace (RustRed af92d53d 16 arities + RustFlow 8e5cb6c + Symbolica: 7896.14 CPU-s, peak RSS 18301100 KiB) because the serving checkout is read-only. Actual HEPKit runtime verification compute was 2876.41 CPU-s total (1163.10 CPU-s passing runs + 1713.31 CPU-s failed/cancelled first attempts), well below the 3,600 CPU-s cap.
- LIMIT (D0707 eps^+1 omitted, verified genuine): D0707 has exact R(eps) pole order 3 on 3-line master 2 (mask 25, system L, exact leading rational coefficient verified nonzero), so eps^+1 genuinely requires master order +4 beyond the certified C2 master range [-4, +3] and is rightly omitted. D1811 has max R pole order 2 and is certified through eps^+1.
- SCOPE (Wave 3 clean-room numerator certification a801f776...): D0707 and D1811 numerator JSONs match Wave 3 byte-for-byte (16/16 exact and 32/32 modular matches each), which is a corrected-phase pass on sampled folded integrands at archived500 only (no polynomial identity claimed; individual colour pivots lack separate archived polynomials).
- SCOPE (single phase-space point & master tail): Certification applies strictly to single point archived500 (m_t = binary64(173.3) GeV) and certified master orders [-4, +3] only; unused master tails beyond +3 and other kinematic points remain uncertified.
- AUDITED PRODUCER INCIDENTS (0 scientific impact): Producer's 10 disclosed incidents/deviations verified — 3 failed preflight reruns wasted 614.35 CPU-s (internal V sub-cap raised 700 -> 1100; dispatch caps unchanged), the producer's ledger differs from deliverables_sha256 solely by +0.33 CPU-s from post-milestone milestone2 + final-sha entries (all 14/14 science/diagnostic deliverables match byte-for-byte), and D0707/D1811 stable_ids occur in 5 tracked files under benchmarks/ plus 2 open-target dashboard/ files (status: not_started); 0/14 value-bearing, 0 numeric overlaps >= 16 digits across all 6,231 tracked files (2.63 GB decompressed) of the repository).
- NOTE (repository HEAD moved by other release lanes, zero writes by the review): the repository HEAD advanced during the review a1db282a -> 3567e02b (07:22Z, dashboard recount) -> dd3d56de (08:05Z, unrelated Meac331a29c release); R3 overlap scan ran at 08:31Z against dd3d56de (all 6,231 tracked files, 0 overlaps); the serving checkout's working-tree status remained strictly unchanged (64 lines, sha256 83aff241...); 7/7 pinned inputs unchanged.
- UPSTREAM FEATURE-GATE WORKAROUND (RustFlow 8e5cb6c): Building symbolica-amflow 8e5cb6c with only the default flow feature hits an upstream compile error in dispersive/cli.rs (spectral::gluing gated on 'automatic'); built unmodified pinned rev 8e5cb6c with the default flow feature plus 'automatic' and 'runtime-arity-selection' and RUSTRED_RUNTIME_ARITIES=1.
- NOTE (RustFlow Check 1E frobenius(eta=0)): returned status=error (resource limit: Frobenius expansion exceeds 200000 series terms or the 32 GiB allocation estimate (46781295360 bytes)); full 57-master S249 transport, round-trip, exact tadpole, and patch_kernel vs CompiledSystem checks all passed.

Clean-room numerator check Wave 3 (GPT 6.3 Astra):

- First-shot requirement failed. At loop 0 in dimensions 4 and 5 only D1232, D1259 and D3633 matched initially. The frozen exponent used plus triples. Converting real f to the commutator basis i f requires division by i per triple. This reverses D1861, D0707 and D1811. The corrected exponent gives 8 for Wave 2 D2898 and 6 for D3687 before closed-loop signs. D1351 and D1402 also needed incoming edge 12 at vertex 6 with positive sign since it flows from 5 to 6. No fitted factors. Original protocol and first diagnostics preserved.
- Only folded words at archived500 are available. At the second point only the independent arithmetic can be cross-checked. Individual pivot values lack separate archived polynomials.

Producer run record, Block 249 shared-right-hand-side batch (Claude Opus 5.5; release-steward summary):

- DEFERRED: the final Block 219 v2 graph D0811 was not started: the cumulative cost after production (5506.9 CPU-s) exceeded its 4800 CPU-s eligibility bound (about 4893 CPU-s even without the CPU lost to the preflight incidents below); 0 CPU-s spent on D0811.
- LIMIT: D0707 eps^+1 omitted (needs master order +4, beyond the certified master range -4..+3).
- FLAG (preflight): the D0707 and D1811 stable ids occur in 5 earlier benchmark files (open-target listings of two earlier M0d83a1568c packages and one topology-route fixture); none is value-bearing; 0 signed and 0 unsigned numeric matches above 16 digits.
- INCIDENT (metering): read-only input inspections and the workspace setup ran before the ledger existed, unpinned and unmetered (estimated at most 8 CPU-s, no upstream writes); a handful of later file writes and listings without computation (each below 0.1 CPU-s) also ran outside the metered wrapper.
- DEVIATION (gate placement): the numeric round trip and the bit-exact re-solve at the benchmark prime ran inside the first production step instead of the preparation gate (its 150 CPU-s cap was used by the prime freshness scan); both passed before any checkpoint was accepted and every production process repeated the round trip.
- DEVIATION (prime freshness): the scan of the earlier repository history was omitted for the preparation cap; the freshness scan covered the milestone records, the earlier M0d83a1568c workspaces and the repository tree at HEAD (400/400 candidates fresh).
- INCIDENT (producer error, wasted CPU): the first preflight step deadlocked (all object requests written before reading) and was stopped by the tool wall limit; it is charged at its 300 CPU-s cap. Two reruns then failed at the final write (155 and 159 CPU-s) on a privacy-scan hit of the producer's own rule wording and an unapplied patch; the internal verification sub-cap was raised from 700 to 1100 CPU-s, the dispatch caps were unchanged.
- NOTE: the repository HEAD moved during the batch (two release commits of other lanes, none under this batch's paths); the serving checkout's working-tree status (64 lines) was unchanged and the batch made no repository writes.
- LIMIT: the separate-right-hand-side cost was not re-measured in production; the reference is the earlier 3-prime benchmark (D0707 43.43 and D1811 18.97 CPU-s per prime).

## Credits and authorization

- Producer and release packaging: **Claude Opus 5.5**.
- Independent HEPKit-only cross-model certification: **Gemini 4 Neon** (RustRed fresh-prime IBP audit with 448 coefficient checks and 0 mismatches, Block 249 differential equation 57/57 rows, RustFlow master-bank audit, 768-bit contraction, repository-wide overlap scan, loud negative controls).
- Clean-room numerator check Wave 3 and colour inventory: **GPT 6.3 Astra**.
- AUTHORIZED for public benchmark release by the independent HEPKit-only cross-model certification of Gemini 4 Neon (PASS-WITH-FINDINGS; D0707 and D1811 release-with-label, D0707 orders eps^-4..eps^0 with eps^+1 genuinely omitted, D1811 orders eps^-4..eps^+1) and by the clean-room numerator check Wave 3 of GPT 6.3 Astra cited with its exact corrected status. Graph-only release: no master bank is shipped.

## Producer provenance

See disclosed label 3 (earlier pre-HEPKit-pivot producer pipeline, HEPKit-only certification; no HEPKit-based end-to-end production claim).

## Dashboard move

To be applied by the dashboard steward from `catalogue_entries.json`, after the 13 pending moves of `benchmarks/meac331a29c-le6-leading-nc-8graphs` (8) and `benchmarks/m0d83a1568c-6line-5graphs` (5); not by this commit: **2 x `not_started -> complete (release with label)`**.

- `gg-two_loop_born-0`: **1,606 -> 1,608 / 3,313** (+2)
- public two-loop coverage: **2,526 -> 2,528 / 4,482 (56.4%)** (dashboard tables 2,513 + 13 pending), 0 duplicates, 0 key collisions
- family M0d83a1568c (n_l^0): **122 -> 124 / 164** public, **40 open**
- Block 249 (census group G3:249: D386, D1754, D170, D0707, D1811): **3 -> 5 / 5 = 100.0%** public
- both graphs are `not_started` at base revision `ba8ad904`; key: the composite **(stable_id, cell)**

## Disclosed labels

1. archived500 only: a single archived 500 GeV event (m_t = binary64(173.3) GeV); no other phase-space point. Uncertainties exclude upstream binary64 kinematic rounding.
2. Full SU(3) bare unaveraged complex Born interference 2 sum_{spins,colours} B^* M_G of each individual graph, in GeV^-2, with unit couplings (g_s = y_t = 1), four-dimensional external states in the 't Hooft-Veltman scheme (D_s = D = 4 - 2 eps) and Feynman gauge; gauge dependent; no cell or amplitude completion; no leading-colour claim.
3. Producer provenance: both graphs were computed by the earlier (pre-HEPKit-pivot) producer pipeline (numerator exporter, modular IBP reduction with shared right-hand sides for D0707 and D1811, the certified Batch C2 differential-equation master bank and high-precision contraction); this is non-HEPKit provenance. The independent certification re-checked the reduction, the master bank and the contraction with HEPKit tools only (RustRed, RustFlow, Symbolica; no producer script imported); no HEPKit-based end-to-end production claim is made.
4. Graph orders: science orders eps^-4..eps^0 for both graphs; eps^+1 released for D1811 only (maximal R(eps) pole order 2); eps^+1 genuinely omitted for D0707 (R(eps) pole order 3 on master 2 needs master order +4 > +3, beyond the certified master range); eps^-8..eps^-5 printed as diagnostic numerical zeros.
5. Master bank not shipped (provenance digest only). Release covers graph values only.
6. Use the printed absolute uncertainties u_abs; entries flagged numerical_zero (|value| <= u_abs) are zero within u_abs and their residual digits carry no physical precision.
7. Clean-room numerator check (GPT 6.3 Astra, Wave 3) compares sampled folded integrands at archived500 for D = 4, 5, 6, 7; no polynomial identity is claimed. Status for both graphs: corrected pass (the first-shot exponent failed).

Rule: Every graph carries all standing labels plus its additional_labels and the certification's own labels. Both graphs are released with label; none is withheld.

2 bare single-graph two-loop n_l^0 Born interferences of M0d83a1568c at the archived 500 GeV event: gg D0707 and D1811 (7 lines, mask 253), the last two graphs of Block 249. Public two-loop count 2,526 -> 2,528 / 4,482 (56.4%) after the pending moves of the two preceding packages.

Certification labels (Gemini 4 Neon):

- D0707: eps^+1 omitted (R pole order 3 on master 2 requires +4 beyond certified [-4,+3]); Wave 3 clean-room numerator certification a801f776 (corrected-phase sampled folded integrands at archived500); single-point archived500, m_t = binary64(173.3) GeV; closes 5/5 = 100.0% of M0d83a1568c Block 249
- D1811: certified through eps^+1 (-4..+1); Wave 3 clean-room numerator certification a801f776 (corrected-phase sampled folded integrands at archived500); single-point archived500, m_t = binary64(173.3) GeV; closes 5/5 = 100.0% of M0d83a1568c Block 249

## Quantity and charts

signed Re and Im of 2 sum_{spins,colours} B^* M_G in GeV^-2, unaveraged, bare, 't Hooft-Veltman (D_s = D = 4 - 2 eps), Feynman gauge, g_s = y_t = 1; gg: physical polarisation sums as in the exporter (calibrated against the public opposite-beam-reference values).

X = K (Im S, -Re S), K = 2/((16 pi^2)^2 m_t^2), S = sum_r R_r M_r in exp|mu=mt master units (e^{eps gamma_E} d^Dk/(i pi^{D/2}) per loop, m_t = 1). m_t = binary64(173.3) = 3048725841497293/17592186044416 GeV; L = ln(1/m_t^2):

| chart | relation |
|---|---|
| `raw\|mu=mt` | S e^{-2 gamma_E eps} |
| `exp\|mu=mt` | S |
| `raw\|mu2=1` | S e^{(2L - 2 gamma_E) eps} |
| `exp\|mu2=1` | S e^{2 L eps} |

Each entry gives `re`, `im` (46 significant digits), `u_abs_35d`, `u_abs`, `u_rel`, `numerical_zero` and the allowance `parts`; the vanishing orders eps^-8..eps^-5 carry the same fields. All numbers are copied verbatim from the producer results; `manifest.json` pins a SHA-256 digest of every graph's numbers and of every complete producer graph record.

Allowance: u_abs_35d = ceil35(10 x aliasing bound + |route A - route B| + propagated master |A - B| + master serialization + half-ULP of the 46-digit Re and Im + |Decimal - mpmath| + 1e-150 rel); numerical zeros: u_abs_35d^2 >= re^2 + im^2 exactly; printed u_abs >= u_abs_35d after binary64 round trip.

## Graphs

| graph | cell | lines / mask | master block | certification | clean-room numerator | orders | Re eps^0 (`exp\|mu=mt`) |
|---|---|---|---|---|---|---|---|
| D0707 | `gg-two_loop_born-0` | 7 / 253 | Block 249 closure (56 nonzero masters, all in the certified Batch C2 bank; shared right-hand sides with D1811) | Gemini 4 Neon: PASS-WITH-FINDINGS | corrected pass (first-shot exponent failed) | eps^-4..eps^0 | `4.455332388163350322343077906067903716810870908e-6` |
| D1811 | `gg-two_loop_born-0` | 7 / 253 | Block 249 closure (56 nonzero masters, all in the certified Batch C2 bank; shared right-hand sides with D0707) | Gemini 4 Neon: PASS-WITH-FINDINGS | corrected pass (first-shot exponent failed) | eps^-4..eps^+1 | `7.610049296497304851502600482958599014108045511e-8` |

### Additional labels per graph

#### D0707

- Seven loop lines, top mask 253, reduced together with D1811 (shared right-hand sides) onto the Block 249 closure masters (56 nonzero master coefficients, all in the certified Batch C2 bank); values from the Block 249 batch results only.
- eps^+1 omitted (verified genuine): the exact R(eps) pole order is 3 on master 2 (three lines, exact leading rational coefficient nonzero), so eps^+1 would need master order +4 beyond the certified range eps^-4..eps^+3; the HEPKit review rejects that order by a loud guard.
- gg colour support (independent inventory): full, gauge, gauge_N3; full SU(3) graph value, no leading-colour claim.
- Certification (Gemini 4 Neon, HEPKit only): PASS-WITH-FINDINGS, release-with-label; clean-room numerator Wave 3: corrected pass (first-shot exponent failed).
- Closes Block 249 of M0d83a1568c (5 / 5 = 100.0%) together with D1811.

#### D1811

- Seven loop lines, top mask 253, reduced together with D0707 (shared right-hand sides) onto the Block 249 closure masters (56 nonzero master coefficients, all in the certified Batch C2 bank); values from the Block 249 batch results only.
- eps^+1 released: the maximal R(eps) pole order is 2, so orders eps^-4..eps^+1 need master orders only through eps^+3 (certified).
- gg colour support (independent inventory): full, gauge, gauge_N3; full SU(3) graph value, no leading-colour claim.
- Certification (Gemini 4 Neon, HEPKit only): PASS-WITH-FINDINGS, release-with-label; clean-room numerator Wave 3: corrected pass (first-shot exponent failed).
- Closes Block 249 of M0d83a1568c (5 / 5 = 100.0%) together with D0707.

## Findings

- (a) Inventory: 2/2 targets released with label (gg 2); 0 withheld.
- (b) Certification: Gemini 4 Neon PASS-WITH-FINDINGS (HEPKit only; gates R0-R4 PASS; D0707 and D1811 release-with-label).
- (c) Master bank (not shipped): Batch C2 Block 249 closure bank certified eps^-4..eps^+3; both graphs use 56 nonzero masters, all in it.
- (d) Clean-room numerators: D0707 and D1811 corrected passes (Wave 3).
- (e) Block 249 closure: D386, D1754, D170 published earlier; D0707 and D1811 here: 5 / 5 = 100.0%.
- (f) Repository overlap audit: see below.
- (g) Resources: 0 remote runs; 0.00 CHF.

## Overlap audit

Full scan of every tracked file at the base revision `ba8ad904` (6239 files, 1682 gzip members, 0 unreadable): every printed Re and Im component of the 2 graphs (science orders, D1811's eps^+1 and the printed vanishing orders, 4 charts; 128 components) against every digit run of 16 or more characters. **0 signed and 0 unsigned matches above 16 significant digits**; positive controls 4/4; 0 graph-ID overlap, 0 key collisions, 0 value-bearing duplicate keys. The overlap-exception registry in `identity.json` is empty. The two stable ids appear only without values (open-target listings, one topology-route fixture, the dashboard tables).

## Public-text transformations

- certification texts that name review workspace aliases are restated with the aliases written out: the review workspace (for its alias), the read-only serving checkout (for its alias), the serving checkout's benchmark tree (benchmarks/), the serving checkout's working-tree status (64 lines) unchanged, the reviewer's ledger, the toolkit's default feature (for the upstream feature name of the pinned flow crate); no other change
- the producer run record carries workspace scripts, process wrappers, CPU sets and internal step names; its failed_or_unmet_first list is given as a release-steward summary of the same items (producer_disclosures). The complete record is pinned by SHA-256 and content digest in manifest.json
- per-graph producer file locations and reduction job names are omitted (the complete producer graph records are pinned by digest in manifest.json)

## Verification

`python3 verify.py` (Python 3 standard library, offline; writes nothing) checks the pins and split manifest, schema, identity and counts, labels and disclosures, findings, verbatim value digests, value format, uncertainty consistency, zero floors and high poles, constants, the exact chart transport, the (empty) overlap-exception registry, the repository guard, public-text hygiene and the summary. `python3 verify.py --inject all` runs every registered negative control and exits 0 only if each one is detected with its predicted diagnostic; `--inject MODE` runs one control and exits 1 when it is detected; an unknown mode exits 2. With mpmath importable, an extra cross-check recomputes the constants and the chart transports.

Repository guard: inside a checkout, `verify.py` reads the value-bearing benchmark result tables (`results.json`, `release-table.json` and their gzip forms under `benchmarks/`). It fails on a graph record that carries numerical values under one of the 2 (stable_id, cell) keys and on a value of this package printed to more than 16 significant digits in a table that cites neither this package nor the graph's stable id. Stable-id mentions in metadata are counted for information only; a built-in value-table-only self-test confirms that later citations of this package keep the verifier green.

## Files

- `README.md` (this file), `results.json`, `identity.json`, `catalogue_entries.json`, `manifest.json`, `verify.py`, `verification_summary.json`, `MANIFEST.sha256`.
