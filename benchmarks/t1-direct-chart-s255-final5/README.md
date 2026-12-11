# T1 direct chart, sector 255: the final five graphs of M50201ed2d8

**GAUGE-DEPENDENT SUBSET.** Every value here is one bare Feynman-gauge two-loop graph (not gauge invariant) at one
phase-space point (the archived 500 GeV event). Only gauge-invariant sums are physical. Use these values as
benchmarks of single graphs, never as an amplitude.

The last five graphs of the published T1 planar penta-box family (arXiv:2312.08131v2), integral family
**M50201ed2d8**: the gg n_l^0 graphs D0055, D0056, D0540 and the gg n_l^1 graphs D0935, D0936, all in sector 255 at the
**direct** chart, all reaching the sector-182 rows 64/65 through the rotation **Q = M T^-1**. Values eps^-4..eps^0, raw
and exp(2 gamma_E eps) measures, mu = m_t and mu^2 = 1 GeV^2, with uncertainties. Decision for all 5: **release with
label**, after an independent review (Claude Opus 5.5, fresh context, independent account; verdict
**PASS-WITH-FINDINGS**, 16/16 blocking checks pass).

**Closure: with this package, M50201ed2d8 (T1) is 131 / 131 complete (100%), 0 open**, once the five dashboard moves
below are applied (dashboard at `e3591b69`: 126 complete, 3 not_started, 2 partial; the 5 open graphs are exactly these).

| graph | stable id | cell | class | family | words used | words reaching rows 64/65 | dashboard move |
|---|---|---|---|---|---|---|---|
| D0055 | `54ead8ff7622a19d8567576e1ee341a2` | gg-two_loop_born-0 | planar-two-loop-pentagons | M50201ed2d8 | 842 | 110 | not_started -> complete (release with label) |
| D0056 | `8cb12033448680bd7cf4a765b22086e6` | gg-two_loop_born-0 | planar-two-loop-pentagons | M50201ed2d8 | 842 | 110 | not_started -> complete (release with label) |
| D0540 | `f75b8dfad5b482c72626f3a2fc731054` | gg-two_loop_born-0 | planar-two-loop-pentagons | M50201ed2d8 | 1955 | 182 | not_started -> complete (release with label) |
| D0935 | `e26bb2660b441d25e5fef862ae66dfea` | gg-two_loop_born-1 | light-box-both-beams-top-line | M50201ed2d8 | 1311 | 149 | partial -> complete (release with label) |
| D0936 | `4dbcee7904ba33e77d7ae9513a15d880` | gg-two_loop_born-1 | light-box-both-beams-top-line | M50201ed2d8 | 1311 | 149 | partial -> complete (release with label) |

**Always identify these graphs by stable id and cell (the release key is `(stable_id, cell)`).** Two display names
clash with other graphs:

- **D0935** here is `e26bb2660b441d25e5fef862ae66dfea` (gg-two_loop_born-1). The released D0935 of
  `benchmarks/gg-nl0-m292-b46-batchB` is a different graph: `1cd50842a6a065774a58b77dc272b95e` (gg-two_loop_born-0,
  family M292c53ee32, complete). Nothing of it is changed.
- **D0936** here is `4dbcee7904ba33e77d7ae9513a15d880` (gg-two_loop_born-1). A different D0936,
  `a21cf1c14167f7916e9a9cba4067f894` (gg-two_loop_born-0, family M292c53ee32, not released), is on the dashboard.
  Nothing of it is changed.

## Released values (raw, mu = m_t, GeV^-2, shown to 13 digits; all 4 blocks at 40 digits in `fixtures/graphs/*.json`)

| graph | eps^-4 | eps^-3 | eps^-2 | eps^-1 | eps^0 |
|---|---|---|---|---|---|
| D0055 | 2.308209857676e-41 ± 1.1e-34 | 1.885126477865e-38 ± 5.4e-33 | 4.890129345312e-37 ± 1.8e-31 | 9.071042767551e-11 ± 4.1e-30 | 1.511386923647e-8 ± 1.0e-28 |
| D0056 | 7.202656448633e-41 ± 3.7e-35 | 1.910350141426e-40 ± 3.2e-33 | -1.781665666740e-37 ± 1.5e-31 | 9.071042767551e-11 ± 4.0e-30 | 1.491156777064e-8 ± 1.0e-28 |
| D0540 | -2.951222332808e-7 ± 6.9e-33 | 1.747429204052e-6 ± 5.2e-30 | -1.039536510105e-5 ± 2.1e-28 | -1.405167755762e-5 ± 5.8e-27 | 1.110862270713e-5 ± 1.1e-25 |
| D0935 | -4.166481177152e-41 ± 8.0e-35 | 2.265011228699e-38 ± 1.9e-32 | 5.001318476503e-37 ± 7.4e-31 | 4.580415439376e-10 ± 2.3e-29 | -3.300056425372e-8 ± 4.2e-28 |
| D0936 | 1.121306475669e-40 ± 5.0e-34 | 1.606364091563e-37 ± 1.3e-31 | 3.440864005543e-36 ± 4.9e-30 | 4.831697423741e-9 ± 1.5e-28 | -2.349936228422e-7 ± 2.8e-27 |

The values and uncertainties are the producer's prints at **40 significant digits**, unchanged. Uncertainty = master
bound (the transport's abs_error propagated through the exact coefficients) + rounding bound (2^-200 x L1). At every
entry half a unit in the last printed place of the value is below u (the verifier checks this).

**Poles.** D0055, D0056, D0935 and D0936: eps^-4..eps^-2 are **zero within uncertainty** (|v|/u <= 3.6e-6 and
|v| <= 5.7e-27 |eps^-1| in all four blocks): residual cancellation, treat as 0 +- u; the leading pole is eps^-1.
D0540: **genuine poles** eps^-4..eps^-2 (|v|/u >= 4.98e22 in raw mu = m_t, the reviewer's block, which the label
rounds to 5e22; >= 3.99e22 in all four blocks).

## Rows 64/65 and the rebuild

The producer's exact master coefficients A_r[o] (Gaussian rationals, rows 1..111, orders eps^-4..eps^0) are shipped
byte-identical (gzipped) in `fixtures/coefficients/<G>.json.gz` and pinned by sha256. Value:
S[n] = sum_r sum_o A_r[o] g_r[n-o] / root_r, value = 2 Im S / [(16 pi^2)^2 m_t], m_t = binary64(173.3) GeV. Rows 64/65
(paper sector 182, mixed roots) are the producer's stage-1 stand-ins g'_i: with T = [[sqrtN1, sqrtC1 sqrtN2],
[sqrtN2, sqrtC1 sqrtN1]], M = [[2, 3], [3, 2]] and **Q = M T^-1**, g'_i = sum_m Q_im g_m with the canonical masters
g_64, g_65 (no root division). The master rows g_r (111 rows x weights 0..4, abs_error) are
`fixtures/masters-direct-rows.json.gz`, byte-identical to the fixture of `benchmarks/t1-direct-chart-s251-s255`
(the producer's transport file `699dbc61…` holds identical rows). The verifier derives the direct chart from the
archived native kinematics, evaluates the T1 roots there, builds Q (agreement 4.9e-60 with the producer's 60-digit
Q_used, as the reviewer found), contracts at 120 digits and reproduces every one of the 100 values and 100
uncertainties within **half a unit in the last printed place** (worst 0.487 / 0.490 units).

## Labels (the reviewer's release table verbatim, from the authoritative corrected review record)

- **D0055** (`54ead8ff7622a19d8567576e1ee341a2`, gg-two_loop_born-0; release-with-label; the literal pre-registered rule says: release-with-label):
  - bare Feynman-gauge single graph (not gauge invariant); only gauge-invariant sums are physical
  - archived 500 GeV event only (direct chart); no other phase-space point
  - master integrals not re-derived by the reviewer (common mode: masters-direct.json, s0-via-s1 primary; s4 cross-route within 4.5e-6 of the combined uncertainty)
  - reduction tables: the pilot / prod-direct / s254 tables shared with the released D143/D432 (verified there by fresh-prime modular IBP closure); the sector-255 rank-5 rows from TOP5R5, verified by fresh-prime modular V4 (3 disjoint primes x 2 eps, 0/3420 cells mismatched) and identical to the independent TOP5 table on all 5 words; not an independent exact reconstruction
  - rows 64/65 via Q = M T^-1 (independent 90-digit Q, agreement 4.9e-60 with the producer print; independent exact assembly identical to the producer coefficients)
  - numerators: exact-direct-s255.json, exact reconstruction confirmed on a fresh verification prime by the numerator producer; NOT checked by independent Feynman rules (unlike D143/D432)
  - eps^-4..eps^-2 are zero within uncertainty (|v|/u <= 4e-6, |v| <= 6e-27 |eps^-1|): residual cancellation, treat as 0 +- u
- **D0056** (`8cb12033448680bd7cf4a765b22086e6`, gg-two_loop_born-0; release-with-label; the literal pre-registered rule says: release-with-label):
  - bare Feynman-gauge single graph (not gauge invariant); only gauge-invariant sums are physical
  - archived 500 GeV event only (direct chart); no other phase-space point
  - master integrals not re-derived by the reviewer (common mode: masters-direct.json, s0-via-s1 primary; s4 cross-route within 4.5e-6 of the combined uncertainty)
  - reduction tables: the pilot / prod-direct / s254 tables shared with the released D143/D432 (verified there by fresh-prime modular IBP closure); the sector-255 rank-5 rows from TOP5R5, verified by fresh-prime modular V4 (3 disjoint primes x 2 eps, 0/3420 cells mismatched) and identical to the independent TOP5 table on all 5 words; not an independent exact reconstruction
  - rows 64/65 via Q = M T^-1 (independent 90-digit Q, agreement 4.9e-60 with the producer print; independent exact assembly identical to the producer coefficients)
  - numerators: exact-direct-s255.json, exact reconstruction confirmed on a fresh verification prime by the numerator producer; NOT checked by independent Feynman rules (unlike D143/D432)
  - eps^-4..eps^-2 are zero within uncertainty (|v|/u <= 4e-6, |v| <= 6e-27 |eps^-1|): residual cancellation, treat as 0 +- u
- **D0540** (`f75b8dfad5b482c72626f3a2fc731054`, gg-two_loop_born-0; release-with-label; the literal pre-registered rule says: release-with-label):
  - bare Feynman-gauge single graph (not gauge invariant); only gauge-invariant sums are physical
  - archived 500 GeV event only (direct chart); no other phase-space point
  - master integrals not re-derived by the reviewer (common mode: masters-direct.json, s0-via-s1 primary; s4 cross-route within 4.5e-6 of the combined uncertainty)
  - reduction tables: the pilot / prod-direct / s254 tables shared with the released D143/D432 (verified there by fresh-prime modular IBP closure); the sector-255 rank-5 rows from TOP5R5, verified by fresh-prime modular V4 (3 disjoint primes x 2 eps, 0/3420 cells mismatched) and identical to the independent TOP5 table on all 5 words; not an independent exact reconstruction
  - rows 64/65 via Q = M T^-1 (independent 90-digit Q, agreement 4.9e-60 with the producer print; independent exact assembly identical to the producer coefficients)
  - numerators: exact-direct-s255.json, exact reconstruction confirmed on a fresh verification prime by the numerator producer; NOT checked by independent Feynman rules (unlike D143/D432)
  - genuine poles eps^-4..eps^-2 (|v|/u >= 5e22)
- **D0935** (`e26bb2660b441d25e5fef862ae66dfea`, gg-two_loop_born-1; release-with-label; the literal pre-registered rule says: release-with-label):
  - bare Feynman-gauge single graph (not gauge invariant); only gauge-invariant sums are physical
  - archived 500 GeV event only (direct chart); no other phase-space point
  - master integrals not re-derived by the reviewer (common mode: masters-direct.json, s0-via-s1 primary; s4 cross-route within 4.5e-6 of the combined uncertainty)
  - reduction tables: the pilot / prod-direct / s254 tables shared with the released D143/D432 (verified there by fresh-prime modular IBP closure); the sector-255 rank-5 rows from TOP5R5, verified by fresh-prime modular V4 (3 disjoint primes x 2 eps, 0/3420 cells mismatched) and identical to the independent TOP5 table on all 5 words; not an independent exact reconstruction
  - rows 64/65 via Q = M T^-1 (independent 90-digit Q, agreement 4.9e-60 with the producer print; independent exact assembly identical to the producer coefficients)
  - numerators: exact-direct-s255.json, exact reconstruction confirmed on a fresh verification prime by the numerator producer; NOT checked by independent Feynman rules (unlike D143/D432)
  - eps^-4..eps^-2 are zero within uncertainty (|v|/u <= 4e-6, |v| <= 6e-27 |eps^-1|): residual cancellation, treat as 0 +- u
  - display-name clash: released D0935 (benchmarks/gg-nl0-m292-b46-batchB) is a different graph (stable id 1cd50842a6a065774a58b77dc272b95e, cell gg-two_loop_born-0, family M292c53ee32); always identify this graph by stable id e26bb2660b441d25e5fef862ae66dfea + cell gg-two_loop_born-1
- **D0936** (`4dbcee7904ba33e77d7ae9513a15d880`, gg-two_loop_born-1; release-with-label; the literal pre-registered rule says: release-with-label):
  - bare Feynman-gauge single graph (not gauge invariant); only gauge-invariant sums are physical
  - archived 500 GeV event only (direct chart); no other phase-space point
  - master integrals not re-derived by the reviewer (common mode: masters-direct.json, s0-via-s1 primary; s4 cross-route within 4.5e-6 of the combined uncertainty)
  - reduction tables: the pilot / prod-direct / s254 tables shared with the released D143/D432 (verified there by fresh-prime modular IBP closure); the sector-255 rank-5 rows from TOP5R5, verified by fresh-prime modular V4 (3 disjoint primes x 2 eps, 0/3420 cells mismatched) and identical to the independent TOP5 table on all 5 words; not an independent exact reconstruction
  - rows 64/65 via Q = M T^-1 (independent 90-digit Q, agreement 4.9e-60 with the producer print; independent exact assembly identical to the producer coefficients)
  - numerators: exact-direct-s255.json, exact reconstruction confirmed on a fresh verification prime by the numerator producer; NOT checked by independent Feynman rules (unlike D143/D432)
  - eps^-4..eps^-2 are zero within uncertainty (|v|/u <= 4e-6, |v| <= 6e-27 |eps^-1|): residual cancellation, treat as 0 +- u
  - display-name clash: a different D0936 exists in cell gg-two_loop_born-0 (stable id a21cf1c14167f7916e9a9cba4067f894, family M292c53ee32, not released); always identify this graph by stable id 4dbcee7904ba33e77d7ae9513a15d880 + cell gg-two_loop_born-1

Package labels: bare Feynman-gauge single graphs at one phase-space point (archived 500 GeV); GAUGE-DEPENDENT SUBSET;
master integrals: the producer's direct-chart transport (s0 via s1 primary, s4 cross-check), not re-derived by the
reviewer; reduction tables: verified modularly (fresh primes), not by an independent exact reconstruction;
numerators: fresh-prime verified by the numerator producer, not Feynman-rule checked; values: the producer's 40-digit
prints and uncertainties, unchanged.

## Review record: the corrected file is authoritative

The verdict is that of the **corrected** independent review record (sha256 `5acef9fd3e4e571639039abb3976deb527d11319c6cc9b1b2f28562a5b3dd8a1`,
content_sha256 `860d336c…`): **PASS-WITH-FINDINGS**, 16/16 blocking checks pass, all 5 graphs release-with-label. A
first record (sha256 `03c46f5bb0ace697524b39d8e875659cf2fc98a72fc3b1e982ba82e515ea35c7`, verdict FAIL on N1) is
**superseded**: a reviewer record-script normalisation bug made the composite N1 flag also require the anc-basis
det T to match the producer's det of the spec-form T, a different object by construction. The pre-registered N1
quantities pass (max |dQ| 4.9e-60 <= 1e-55; det of the spec form 2.6e-59). No threshold was changed; only the
composite expression was corrected. The superseded file is not shipped and is pinned in `fixtures/provenance.json`
only so that it cannot be mistaken for the verdict.

Reviewer findings and notes (carried in `records/review-record-corrected.redacted.json`): the display-name clashes of
D0935/D0936 were not flagged by the producer (now labels); no independent Feynman-rule check of these numerators
exists (label); the reviewer's first N1 comparison used its own 46-digit serialisation of Q (recomputed at 90 digits:
4.9e-60); one producer pin names a build-cache binary by description (hash matches); one producer disclosure (a
scratch `rm -f` guard on a non-existent file) is not verifiable from the run directory.

## How the verifier checks it

    python3 -B -I verify.py

Standard library only (a few seconds). Checks: manifest (and the pinned sha256 of every gunzipped coefficient file);
records (producer values `fff811af…`, producer pre-registration `39cdc8a6…`, authoritative corrected review
`5acef9fd…`, superseded `03c46f5b…` not authoritative, master transport `699dbc61…`); direct chart; rotation (Q and
det T against the producer's prints); exact coefficients (rows 1..111, orders, roots, rows 64/65 reached); values
(100 values + 100 uncertainties rebuilt within half a unit of the 40th digit); release (prints unchanged, 40
significant digits, half-ulp below u, intervals cover the rebuild); relations on the prints (raw/exp and mu = m_t /
mu^2 = 1 GeV^2, values and uncertainties, within the propagated half-ulp rounding); poles (zero within uncertainty vs
genuine, matched to the labels); labels (verbatim: sha256 of each original label list; the six standard labels, the
pole notes, the clash labels); identity (stable id + cell everywhere, clashes unambiguous); closure (131 / 131 of
M50201ed2d8); catalogue (files only); hygiene (private words matched only through sha256 digests plus generic
patterns); this README. Then 22 negative controls (mutated exact coefficient, omitted / dropped / transposed Q
rotation, wrong root branch, wrong sheet of sqrtN1, perturbed master row, no exp(2 gamma_E eps), one-loop mu factor,
swapped stable ids, corrupted coefficient file, changed released value, shrunk uncertainty, broken exp relation,
dropped clash label, swapped pole labels, collapsed clash cell, superseded review as verdict, closure miscount,
directory in the catalogue, private strings in a record, README without the closure), each of which must make its
stated check fail. `results.json` is the record of a run and must regenerate identically.

## Files

- `fixtures/coefficients/<G>.json.gz`: the producer's exact master coefficients (byte-identical after gunzip).
- `fixtures/graphs/<G>.json`: identity, decision, labels, statistics, the producer's values and the released values (identical).
- `fixtures/masters-direct-rows.json.gz`: the 111 direct-chart master rows (weights 0..4, abs_error).
- `fixtures/conventions.json` (event, native kinematics, chart, roots, assembly, rotation and uncertainty rules),
  `fixtures/release-table.json`, `fixtures/identity.json` (moves, clashes, closure), `fixtures/provenance.json` (pins,
  Q prints, redaction rule).
- `records/`: the producer values record and pre-registration, and the authoritative corrected review record, each
  whole and redacted.
- `MANIFEST.sha256`, `results.json`, `catalogue-entry.json`, `verify.py`.

Redaction: account labels are replaced by role names (producer, reviewer, release steward, another account), private
directories and campaign paths by placeholders, scheduler job ids by `<job id>`, and quota receipts are pinned by
sha256 only; nothing else in the records is changed (rule in `fixtures/provenance.json`).
