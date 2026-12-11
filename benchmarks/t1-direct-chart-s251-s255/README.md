# T1 direct chart, s251 + s255: nine single-graph Born interferences

**GAUGE-DEPENDENT SUBSET.** Every value here is one bare Feynman-gauge two-loop graph (not gauge invariant) at one
phase-space point (the archived 500 GeV event). Only gauge-invariant sums are physical. Use these values as
benchmarks of single graphs, never as an amplitude.

Nine graphs of the T1 planar penta-box family (arXiv:2312.08131) whose reduction needs the **direct** chart, the
continuation of `benchmarks/t1-direct-chart-s253`: the seven s251 graphs (union tables of sectors 251, 247, 223, 191,
127) and the two s255 graphs D143 and D432, which also need the sector-182 rows 64/65 through the rotation
Q = M T^-1 (below). Values eps^-4..eps^0, raw and exp(2 gamma_E eps) measures, mu = m_t and mu^2 = 1 GeV^2, with
uncertainties. Decision for all 9: **release with label**, after an independent review (Claude Opus 5.5, fresh
context, independent account) and two coordinator rulings (D0067; D143/D432), all labelled below.

| graph | stable id | cell | class | group | master rows | words reaching rows 64/65 | native-five global name |
|---|---|---|---|---|---|---|---|
| D0067 | `36b7d1a447bf3a6b8f36906f18a17790` | gg-two_loop_born-0 | planar-two-loop-boxes | s251 | 31 | 0 |  |
| D0068 | `39c1c05d75809d8bceb4cc94c6b99c44` | gg-two_loop_born-0 | planar-two-loop-boxes | s251 | 31 | 0 |  |
| D0568 | `879eacb5423c5bc582f8af026e4729c2` | gg-two_loop_born-0 | planar-two-loop-boxes | s251 | 31 | 0 |  |
| D0947 | `484133521377e4d3f533e4ddd88c22f8` | gg-two_loop_born-1 | light-box-both-beams-top-line | s251 | 31 | 0 | D3773 |
| D0948 | `f83bd048829d2a651285f64a4f993b2e` | gg-two_loop_born-1 | light-box-both-beams-top-line | s251 | 31 | 0 | D3774 |
| D157 | `bcfddf21bca24bb24a360b9a4d786781` | qqbar-two_loop_born-0 | gauge-cross-line-planar | s251 | 31 | 0 |  |
| D460 | `dcbe3c3ec98e645c437f596fafb2aa47` | qqbar-two_loop_born-0 | gauge-cross-line-planar | s251 | 31 | 0 |  |
| D143 | `f6b48e38ca248044f075524690b9c4a3` | qqbar-two_loop_born-0 | gauge-cross-line-planar | s255 | 111 | 89 |  |
| D432 | `7d334e272192523ef99be5d1a4252679` | qqbar-two_loop_born-0 | gauge-cross-line-planar | s255 | 111 | 88 |  |

**Always identify these graphs by stable id and cell.** In particular, **this D0948 is not the released D0948**: the
D0948 of `benchmarks/t1-family-born-values` is the gg n_l^0 planar box `dc340366a145b147e5e95215e2055a0e`
(gg-two_loop_born-0, dashboard status complete); the D0948 here is the gg n_l^1 light-quark box
`f83bd048829d2a651285f64a4f993b2e` (gg-two_loop_born-1), D3774 in the native-five global numbering (D0947 here is
D3773). Display names are cell-scoped; the stable ids collide with no released T1 graph (the verifier scans both
released T1 packages). Nothing of the released D0948 is changed.

## Released values (raw, mu = m_t, GeV^-2, shown to 13 digits; all series at 40 digits in `fixtures/graphs/*.json.gz`)

| graph | eps^-4 | eps^-3 | eps^-2 | eps^-1 | eps^0 |
|---|---|---|---|---|---|
| D0067 | 6.172280558208e-41 ± 1.1e-34 | -1.667426211174e-38 ± 4.8e-33 | -4.252827209426e-37 ± 8.2e-32 | 4.702704849977e-10 ± 8.3e-31 | -2.577802810527e-9 ± 6.3e-30 |
| D0068 | 8.480490415885e-41 ± 3.1e-35 | 1.276508056346e-39 ± 9.7e-34 | 1.932899534054e-38 ± 1.6e-32 | 4.702704849977e-10 ± 2.0e-31 | -2.649754679186e-9 ± 1.9e-30 |
| D0568 | 3.293002988506e-7 ± 5.4e-33 | -1.303242607839e-6 ± 9.2e-31 | -5.312484928271e-7 ± 2.2e-29 | 3.146975411620e-5 ± 3.1e-28 | -5.432028550239e-5 ± 3.2e-27 |
| D0947 | 2.612168832665e-41 ± 5.8e-35 | -7.557526702611e-40 ± 5.0e-33 | -4.453339242627e-38 ± 1.2e-31 | -6.201786695690e-10 ± 1.7e-30 | 4.329767641763e-8 ± 1.6e-29 |
| D0948 | 4.044261995630e-40 ± 4.5e-34 | -2.502040897902e-39 ± 3.6e-32 | -3.867683832797e-37 ± 8.7e-31 | -9.354351692964e-9 ± 1.2e-29 | 1.883544075051e-7 ± 1.1e-28 |
| D157 | -1.164452564491e-39 ± 3.2e-34 | 9.924683485648e-9 ± 9.4e-32 | 1.042796138786e-7 ± 2.3e-30 | -7.056277410647e-7 ± 2.7e-29 | -3.222636147734e-6 ± 2.3e-28 |
| D460 | -2.205485219033e-9 ± 1.6e-35 | 1.137876642207e-8 ± 3.6e-33 | -5.898635594033e-8 ± 8.7e-32 | 3.723155848807e-7 ± 1.1e-30 | -1.178616330708e-7 ± 9.7e-30 |
| D143 | 1.161976159930e-39 ± 6.6e-35 | 2.076905015815e-8 ± 3.7e-31 | 5.925041387239e-8 ± 1.6e-29 | 2.026666854157e-6 ± 4.0e-28 | -2.838701143195e-6 ± 7.2e-27 |
| D432 | -4.615344479589e-9 ± 7.3e-36 | 1.772701672887e-8 ± 4.0e-33 | -1.761954669389e-8 ± 1.7e-31 | -4.338810309154e-8 ± 4.3e-30 | 8.690686945474e-7 ± 7.8e-29 |

The values and uncertainties are the producer's prints at **40 significant digits**, unchanged. Uncertainty = master
bound (the transport's abs_error propagated through the exact coefficients) + rounding bound (2^-200 x L1). At every
entry half a unit in the last printed place of the value is below the producer's u, so the print-precision release
rule of `benchmarks/t1-direct-chart-s253` does not apply here (the verifier checks this). Leading pole order (the
reviewer's A_poles, mu = m_t raw; lower orders zero within u): eps^-4 for D0568, D460, D432; eps^-3 for D157, D143; eps^-1 for D0067, D0068, D0947, D0948.

## Rows 64/65 (D143, D432)

The reduction tables reduce onto the producer's stage-1 stand-ins g'_64, g'_65 (paper sector 182, mixed roots). With
T = [[sqrtN1, sqrtC1 sqrtN2], [sqrtN2, sqrtC1 sqrtN1]], M = [[2, 3], [3, 2]] and **Q = M T^-1**, g'_i = sum_m Q_im g_m
with the canonical masters g_64, g_65 (the roots sit inside Q; no root division). The verifier builds Q from the T1
root formulas at the direct chart and compares it with the reviewer's own Q (60 digits); the reviewer audited the
producer's pure-Rust port (t1dc_assemble3), built Q independently (agreement <= 2.4e-30 with the producer's reference
form), assembled independently, and checked the same rotation on the released bank-chart graphs D144/D429 (agreement
to the released fixtures' 17 printed digits). Four rotation controls (identity, transpose, inverse, drop) and the
wrong sheet of sqrtN1 each break D143 and D432 and leave the s251 graphs unchanged.

## Labels (the reviewer's release table verbatim, account labels replaced by role names; the coordinator's rulings)

- **D0067** (`36b7d1a447bf3a6b8f36906f18a17790`, release-with-label; the literal pre-registered rule says: withhold):
  - bare Feynman-gauge single graph (not gauge invariant); only gauge-invariant sums are physical
  - master integrals not re-derived by the reviewer (common mode: masters-direct.json, s0-via-s1 primary)
  - reduction tables verified by fresh-prime modular IBP closure (independent rules lane, 3 disjoint primes x 2 eps, 0/1136808 cells mismatched), not by an independent exact reconstruction
  - N2 (D=6) Feynman-rule check met only on the 8-point replicate (spread 2.2e-11 D6, 1.2e-10 D4); the seed-1 miss (2.9e-9 at a point with condition number 6e7, deviation <= 1.25 x cond x 2^-53 at all points) is attributed to binary64 conditioning (post-hoc attribution, not pre-registered)
  - eps^-1 coefficient equals that of D0068 to 6e-27 relative (route-independent master-level cancellation; see D0067_D0068)
  - numerators: the producer exact-direct-prod.json; verified by own Feynman rules (D=4 and D=6) up to a graph-independent |kappa|
  - *(coordinator)* coordinator ruling (post hoc, recorded as such): the pre-registered N2 rule literally says withhold; the coordinator approved release-with-label with this explicit post-hoc disclosure: the seed-1 D=6 spread 2.9e-9 (threshold 1e-9) occurred at a single point with condition number 6e7, inside 1.25 x cond x 2^-53 binary64 rounding; the 8-point replicate seed passed at 2.2e-11 (D=6) and 1.2e-10 (D=4); the values agree with the reviewer's independent assembly 20/20 to 4e-40 of the series maximum
- **D0068** (`39c1c05d75809d8bceb4cc94c6b99c44`, release-with-label; the literal pre-registered rule says: release-with-label):
  - bare Feynman-gauge single graph (not gauge invariant); only gauge-invariant sums are physical
  - master integrals not re-derived by the reviewer (common mode: masters-direct.json, s0-via-s1 primary)
  - reduction tables verified by fresh-prime modular IBP closure (independent rules lane, 3 disjoint primes x 2 eps, 0/1136808 cells mismatched), not by an independent exact reconstruction
  - eps^-1 coefficient equals that of D0067 to 6e-27 relative (route-independent master-level cancellation; see D0067_D0068)
  - numerators: the producer exact-direct-prod.json; verified by own Feynman rules (D=4 and D=6) up to a graph-independent |kappa|
- **D0568** (`879eacb5423c5bc582f8af026e4729c2`, release-with-label; the literal pre-registered rule says: release-with-label):
  - bare Feynman-gauge single graph (not gauge invariant); only gauge-invariant sums are physical
  - master integrals not re-derived by the reviewer (common mode: masters-direct.json, s0-via-s1 primary)
  - reduction tables verified by fresh-prime modular IBP closure (independent rules lane, 3 disjoint primes x 2 eps, 0/1136808 cells mismatched), not by an independent exact reconstruction
  - numerators: the producer exact-direct-prod.json; verified by own Feynman rules (D=4 and D=6) up to a graph-independent |kappa|
- **D0947** (`484133521377e4d3f533e4ddd88c22f8`, release-with-label; the literal pre-registered rule says: release-with-label):
  - bare Feynman-gauge single graph (not gauge invariant); only gauge-invariant sums are physical
  - master integrals not re-derived by the reviewer (common mode: masters-direct.json, s0-via-s1 primary)
  - reduction tables verified by fresh-prime modular IBP closure (independent rules lane, 3 disjoint primes x 2 eps, 0/1136808 cells mismatched), not by an independent exact reconstruction
  - numerators: the producer exact-direct-prod.json; verified by own Feynman rules (D=4 and D=6) up to a graph-independent |kappa|
- **D0948** (`f83bd048829d2a651285f64a4f993b2e`, release-with-label; the literal pre-registered rule says: release-with-label):
  - bare Feynman-gauge single graph (not gauge invariant); only gauge-invariant sums are physical
  - master integrals not re-derived by the reviewer (common mode: masters-direct.json, s0-via-s1 primary)
  - reduction tables verified by fresh-prime modular IBP closure (independent rules lane, 3 disjoint primes x 2 eps, 0/1136808 cells mismatched), not by an independent exact reconstruction
  - display-name clash: released D0948 is a different graph (stable id dc340366a145b147e5e95215e2055a0e, cell gg-two_loop_born-0); always identify this graph by stable id f83bd048829d2a651285f64a4f993b2e + cell gg-two_loop_born-1 (native-five global name D3774)
  - numerators: the producer exact-direct-prod.json; verified by own Feynman rules (D=4 and D=6) up to a graph-independent |kappa|
- **D157** (`bcfddf21bca24bb24a360b9a4d786781`, release-with-label; the literal pre-registered rule says: release-with-label):
  - bare Feynman-gauge single graph (not gauge invariant); only gauge-invariant sums are physical
  - master integrals not re-derived by the reviewer (common mode: masters-direct.json, s0-via-s1 primary)
  - reduction tables verified by fresh-prime modular IBP closure (independent rules lane, 3 disjoint primes x 2 eps, 0/1136808 cells mismatched), not by an independent exact reconstruction
  - numerators: the producer exact-direct-prod.json; verified by own Feynman rules (D=4 and D=6) up to a graph-independent |kappa|
- **D460** (`dcbe3c3ec98e645c437f596fafb2aa47`, release-with-label; the literal pre-registered rule says: release-with-label):
  - bare Feynman-gauge single graph (not gauge invariant); only gauge-invariant sums are physical
  - master integrals not re-derived by the reviewer (common mode: masters-direct.json, s0-via-s1 primary)
  - reduction tables verified by fresh-prime modular IBP closure (independent rules lane, 3 disjoint primes x 2 eps, 0/1136808 cells mismatched), not by an independent exact reconstruction
  - numerators: the producer exact-direct-prod.json; verified by own Feynman rules (D=4 and D=6) up to a graph-independent |kappa|
- **D143** (`f6b48e38ca248044f075524690b9c4a3`, release-with-label; the literal pre-registered rule says: release-with-label):
  - bare Feynman-gauge single graph (not gauge invariant); only gauge-invariant sums are physical
  - master integrals not re-derived by the reviewer (common mode: masters-direct.json, s0-via-s1 primary)
  - reduction tables verified by fresh-prime modular IBP closure (independent rules lane, 3 disjoint primes x 2 eps, 0/1136808 cells mismatched), not by an independent exact reconstruction
  - K6 ruled COARSE-FIT ARTIFACT: exact (the numerator producer) numerators verified by Feynman rules to 6.5e-13; the stage-1 fitted numerators deviate by 4.4e-09 (median) and must not be used
  - rows 64/65 via Q = M T^-1 (pure-Rust port verified by source audit + independent Q to <= 2.4e-30 + independent assembly)
  - N3 fresh-prime numerator reconstruction not done (UNMET; Feynman-rule N1/N2 carry the numerator verdict)
  - *(coordinator)* coordinator ruling: the producer's pre-registered K6 (exact numerators / 173.3 vs the stage-1 fitted numerators, per word <= 1e-8) is UNMET; the coordinator ruled it definitively a coarse-fit artifact (the reviewer's Feynman rules side with the exact numerators) and approved release-with-label
- **D432** (`7d334e272192523ef99be5d1a4252679`, release-with-label; the literal pre-registered rule says: release-with-label):
  - bare Feynman-gauge single graph (not gauge invariant); only gauge-invariant sums are physical
  - master integrals not re-derived by the reviewer (common mode: masters-direct.json, s0-via-s1 primary)
  - reduction tables verified by fresh-prime modular IBP closure (independent rules lane, 3 disjoint primes x 2 eps, 0/1136808 cells mismatched), not by an independent exact reconstruction
  - K6 ruled COARSE-FIT ARTIFACT: exact (the numerator producer) numerators verified by Feynman rules to 9.7e-13; the stage-1 fitted numerators deviate by 7.1e-09 (median) and must not be used
  - rows 64/65 via Q = M T^-1 (pure-Rust port verified by source audit + independent Q to <= 2.4e-30 + independent assembly)
  - N3 fresh-prime numerator reconstruction not done (UNMET; Feynman-rule N1/N2 carry the numerator verdict)
  - *(coordinator)* coordinator ruling: the producer's pre-registered K6 (exact numerators / 173.3 vs the stage-1 fitted numerators, per word <= 1e-8) is UNMET; the coordinator ruled it definitively a coarse-fit artifact (the reviewer's Feynman rules side with the exact numerators) and approved release-with-label

Package labels: bare Feynman-gauge single graphs at one phase-space point (archived 500 GeV); GAUGE-DEPENDENT SUBSET; master integrals: the producer's direct-chart transport (s0 via s1 primary, s4 cross-check), not re-derived by the reviewer; reduction tables: verified by a fresh-prime modular IBP closure (0/1136808 cells mismatched), not by an independent exact reconstruction; values: the producer's 40-digit prints and uncertainties, unchanged.

## Disclosures (carried unchanged)

- **D0067: release by a post-hoc coordinator ruling.** The pre-registered N2 rule (D = 6 Feynman-rule numerator
  check, spread <= 1e-9) literally says withhold: seed 1 gave 2.9e-9, at a single point with condition number 6e7,
  inside 1.25 x cond x 2^-53 binary64 rounding. The 8-point replicate seed passed (2.2e-11 at D = 6, 1.2e-10 at D = 4)
  and the values agree with the reviewer's independent assembly 20/20 (to 4e-40 of the series maximum). The
  attribution is post hoc, not pre-registered; the release decision is the coordinator's and is labelled.
- **D143, D432: K6 unmet, ruled a coarse-fit artifact.** The producer's pre-registered K6 (exact numerators / 173.3
  against the stage-1 fitted numerators, per word <= 1e-8) is UNMET (max D143 2.7e-7, D432 6.1e-8). The reviewer's
  Feynman rules (D = 4 and D = 6) confirm the exact numerators of the numerator producer to 6.5e-13 / 9.7e-13 and
  resolve the fitted ones as off by 4.4e-9 / 7.1e-9 (median); the coordinator ruled K6 definitively a coarse-fit
  artifact. The fitted numerators are not used.
- **N3 not done (D143, D432).** The reviewer did not run a fresh-prime numerator reconstruction (no verification-only
  driver without running the producers' code); the numerator verdict rests on the Feynman-rule checks N1/N2. The
  numerator producer did confirm each reconstruction on its own fresh verification prime.
- **Reduction tables verified modularly, not rebuilt.** The reviewer's own exact table (T2/T3) for the 1662 union
  words was stopped (projected 3.3 CPU-h); replaced by one fresh-prime IBP-closure check of the merged table (3
  disjoint primes x 2 eps, **0/1136808** cells mismatched, controls fail). The reviewer's assembly therefore uses the
  producer's tables, not its own.
- **Masters not re-derived** by the reviewer (common mode: the producer's direct-chart transport, s0 via s1 primary,
  s4 cross-check). The 31 rows also used by `benchmarks/t1-direct-chart-s253` are identical there.
- **D0067 / D0068 eps^-1.** The eps^-1 coefficients agree to 6e-27 relative in both master routes (formally a
  coincidence within uncertainty under the pre-registered rule; the reviewer's reading: a physical master-level
  identity of the single poles, not proven exact). The eps^0 coefficients differ (by 0.6 % to 3.5 % across the four series); the verifier checks both.
- **N1 partner rule (design gap).** The pre-registered |kappa| partner script picks released graphs with the opposite
  Higgs position (ratio 1.0965 = the tree-propagator ratio); the reviewer compared post hoc with same-position partners
  (D0570, D457).
- **Released D144/D429 fixtures** print 17 digits, so the strict cross-check rule failed 4/20 there; with half a unit of
  the last printed digit added, 20/20 agree (a check of the rotation, not a change to those releases).
- **Reviewer's audit note.** The producer's sqrtN1-sheet control flips sqrtN1 only inside T, not in sqrtN2 (not a
  consistent sheet change; it still fails as required, no effect on primary values). This verifier's sheet control
  flips sqrtN1 consistently (sqrtN2 follows through its formula).
- **Producer pipeline items** (records): the K2 pipeline check against 17-digit prints passes only under the post-hoc
  Amendments 1 and 2; the exact-numerator cost was far above plan; a process incident (two table lanes killed at a
  2 h task limit and rerun identically); for s255, a corrected first K1/K2 checker run, R_c listed-not-counted
  graphs, a vacuous V5 and first runs without the CPU wrapper. None is a value label.

## How the verifier checks it

    python3 -B -I verify.py

Standard library only (about a minute). It rebuilds every master coefficient C_r[o] (Gaussian rationals) from the
shipped exact numerators (P_w = coefficient / binary64(173.3)) and exact reduction rows (1479 words, first
table holding a word wins, symmetry rows folded, K = R den_r eps^-a_r, rows 64/65 kept) and requires exact equality with
the shipped coefficients **and with the reviewer's own exact coefficients**. It derives the direct chart from the
public native kinematics (`benchmarks/oracle/native_planar/events.json`), evaluates the T1 roots there, builds Q = M T^-1
(against the reviewer's Q), contracts with the 111 shipped direct-chart master rows at 100 digits and recomputes every
value and uncertainty; all agree with the producer's 40-digit prints within half a unit in the last printed place.
Then: released = prints unchanged and every released interval covers the rebuild; the reviewer's independent values;
the D0067/D0068 eps^-1 coincidence; master rows shared with the sector-253 package; labels and the coordinator's
rulings; stable ids, cells and the D0948 clash; the catalogue entry (files only); hygiene and this README; then
negative controls, each of which must make a stated check fail. `results.json` holds the record of a run and must
regenerate identically.

## Files

- `fixtures/graphs/<G>.json.gz`: identity, exact numerators, exact master coefficients, root of each row, statistics,
  the producer's values, the released values (identical), decision and labels.
- `fixtures/reduction-rows.json.gz`: the words used (table, exact cells) and their basis rows; nonzero sectors.
- `fixtures/masters-direct-rows.json.gz`: all 111 direct-chart master rows (weights 0..4, abs_error), route metadata.
- `fixtures/conventions.json`, `fixtures/release-table.json`, `fixtures/identity.json`, `fixtures/provenance.json`.
- `review/`: the reviewer's assembly (exact coefficients, values), rotation check, D0067/D0068 analysis, id check,
  K6 statistics, table closure, numerator checks, value comparisons.
- `records/`: the producer records (s251, s255) and the s255 pre-registration, the numerator record, the review
  record and its pre-registration (whole records, redacted).
- `MANIFEST.sha256`, `results.json`, `catalogue-entry.json`, `verify.py`.

Provenance: the producer records (sha256 `720a1618…`, `3843aebf…`), the numerator record (`b992796c…`), the review
record (`de17e66b…`) and both pre-registrations are pinned in `fixtures/provenance.json` with every producer input
(tables in order per group, numerator files, master transport, basis). Redaction: private paths, worker-directory
names, quota-receipt names and account labels (replaced by the role names producer, numerator producer, reviewer) are
replaced as listed there; nothing else in the records is changed.
