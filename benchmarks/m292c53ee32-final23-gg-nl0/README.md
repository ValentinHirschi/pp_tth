# M292c53ee32 (b46): the final 23 gg n_l^0 graphs of gg-two_loop_born-0 (release with label)

Bare single-graph Born interferences of the **final 23** gg n_l^0 two-loop graphs of the integral family **M292c53ee32** (b46), cell `gg-two_loop_born-0`, at the archived 500 GeV event, orders eps^-4..eps^0 in 4 charts (raw/exp x mu = m_t, mu^2 = 1 GeV^2). All 23 graphs are **released with label** after an independent cross-model review (verdict PASS-WITH-FINDINGS: 0 release, 23 release-with-label, 0 withhold).

- **new_graph_count = 23**: every graph is `not_started` in `gg-two_loop_born-0` on the dashboard at the base revision `3ead5b4e` (dashboard v45) and none is public elsewhere.
- Dashboard move (to be applied by the dashboard steward, not by this commit): **23 x `not_started -> complete (release with label)`** in cell `gg-two_loop_born-0` (m292_beam: 3, m292_heavy: 20).
  - `gg-two_loop_born-0`: **1,372 -> 1,395 / 3,313**
  - public two-loop coverage: **2,228 -> 2,251 / 4,482 (50.2%)**, crossing the 50% halfway mark
  - family M292c53ee32: **333 + 23 = 356 / 356 (100.0%) closed** (80 `gg-two_loop_born-1` + 218 `gg-two_loop_born-0` + 58 `qqbar-two_loop_born-0`); D0937 and D0939 are untouched.
- Key: the composite **(stable_id, gg-two_loop_born-0)**. Display names are not unique across cells and differ from the generator's internal labels (see Identity).
- Masters: public T1 bank rows (`benchmarks/oracle/native_planar/bank-archived.json.gz`) and direct-chart T1 rows from the **non-public** direct-chart T1 master file `direct_t1_ref/masters-direct.json`, sha256 `699dbc61896c9c798e7e7a0cbaf5f30498a0610f9460665927dacb31a0b47da3`. That file is **not shipped** (same policy as `benchmarks/m292c53ee32-b46-batchA-T2/`); its sha256 is pinned here, in `manifest.json` and in `verification_summary.json`. 0 T2/ZT2 rows are used.

Producer: Claude Opus 5.5. Independent reviewer: Gemini 4 Neon. Release steward: Claude Opus 5.5.

## Release labels (verbatim from the review, all 6 apply to every graph)

- 1 GAUGE-DEPENDENT: Bare Feynman-gauge single two-loop graph (not gauge invariant; polarisation-reference dependent; single-graph benchmark only, never an amplitude subtotal).

- 2 SINGLE POINT AND BINARY64 FLOOR: Evaluated only at the archived 500 GeV phase-space point with exact binary64 top mass m_t = binary64(173.3) = 3048725841497293/17592186044416 GeV. Released uncertainty is u_release = max(u_propagated, 2e-15 * max(|value|, |second|)), covering linear propagated master bounds by >= 2.591e6x on all 328 genuinely nonzero entries (max u_propagated / |val| = 7.720e-22) and covering all 40 numerical compatible-with-zero pole cancellations by >= 8.07e4x (max |val| / u_propagated = 1.24e-5).

- 3 NON-PUBLIC DIRECT-CHART T1 MASTERS (ZERO T2/ZT2 ROWS): All 23 graphs read T1 master rows from the non-public direct-chart T1 master file (direct_t1_ref/masters-direct.json, sha256 699dbc61896c9c798e7e7a0cbaf5f30498a0610f9460665927dacb31a0b47da3; internal two-route s0-via-s1 vs s4 max scaled diff 4.395e-28, verified with 22 exact aliases in m292c53ee32-b46-batchA-T2-independent.json), alongside public T1 bank rows (P/benchmarks/oracle/native_planar/bank-archived.json.gz, sha256 cfc2e965...). Zero T2/ZT2 single-route rows are reached (even at individual-word rules-table level). Values cannot be rebuilt from public inputs alone.

- 4 IDENTITY (CROSS-CELL DISPLAY-NAME CLASHES AND GENERATOR OFFSETS): Identify every graph strictly by composite key (stable_id, gg-two_loop_born-0), never by display name. Eleven of the 23 display names (D0922, D0928, D0930, D0936, D0938, D0954, D0956, D0962, D0964, D0968, D0970) also name distinct already-complete graphs in gg-two_loop_born-1 (all 11 strictly disjoint in stable_id and cell), and all 23/23 graphs have generator internal names distinct from dashboard display names.

- 5 NUMERATOR AND REDUCTION VERIFICATION DEPTH (ZERO D0 OVERLAP): Exact rational numerators independently verified against unpatched P F_p(i) network evaluations (2 fresh 61-bit 11-mod-12 primes x 5 points x 4 spin dimensions = 320 checks, 0 mismatches, Born Ward 0 nonzero, colour pivot 0 inert and pivot 1 carrying) and C2 binary64 helicity cross-checks (32 samples, worst 2.878e-13) on an 8-graph representative sample spanning both charts and all 4 word-count topologies (307, 56, 21, 6 words), plus 23/23 stage-1 support, family-sum, fresh-prime sparse R_r(eps) assembly, exact rational Laurent re-expansion (1,022/1,022 exact), and 220-digit contraction (worst rel diff 4.488e-45). All reduction rules cells come from the byte-exact 100%-Laporta-verified batchA-T2 supplement tables (3,526 heavy + 3,827 beam targets, 0 mismatches) with zero overlap with any D0 vacuous sector (no D0 disclosure required), reinforced by 132 target words (36,432 cells, 0 mismatches, 5/5 non-vacuous controls) live Laporta-verified at 2 fresh 61-bit primes x 3 fresh rational eps.

- 6 PRODUCER CPU BUDGET OVERRUN DISCLOSURE: Producer local compute used 11,522.2 CPU-s (3.201 CPU-h, 0.00 CHF) against its preregistered 10,800 CPU-s (3.00 CPU-h) cap (+6.7%, driven by the 23-graph exact-numerator CRT reconstruction); non-blocking for numerical accuracy and transparently disclosed.

## Disclosures behind the labels

Recomputed by `verify.py` from the shipped data unless marked as attested by the independent review:

- 0 exact-zero graphs. Of the 460 entries, **328** are genuinely nonzero, **92** are exact zeros and **40** are compatible-with-zero numerical cancellations (10 graph orders x 4 charts: D0924|eps^-4, D0928|eps^-4, D0938|eps^-3, D0954|eps^-4, D0964|eps^-3, D0964|eps^-4, D0968|eps^-4, D3498|eps^-2, D3499|eps^-2, D3502|eps^-2).
- Nonzero entries: max u_propagated / |value| = 7.720e-22 (D0968, raw|mu=mt, eps^-2); the binary64 floor 2e-15 x max(|value|, |second|) covers u_propagated by >= 2.591e6x on every one of them, so u_release is floor-dominated there.
- Numerical cancellations: max |value| / u_propagated = 1.24e-5 (D3502, raw|mu2=1, eps^-2); there u_release = u_propagated, covering the residual by >= 8.07e4x. D0964 eps^-4 prints exactly 0 at 45 digits but carries nonzero exact coefficients, so it is counted as numerical, as in the review; every order whose exact coefficients all vanish prints exactly 0 (checked by `verify.py`).
- The producer master_bound for exp|mu2=1 uses |2 gamma_E - 4 ln m_t|^k/k!; the separate-factor product exp(|-4 ln m_t| eps) exp(2 gamma_E eps) is at most 1.254x larger, still >= 2.06e6x below the 2e-15 floor (attested by the review).
- **Explicit D0 clearance: 0 D0 vacuous-sector overlap, no D0 withhold disclosure needed.** None of the 23 graphs uses a word of the exact-zero sector 01111111000, of 01111100000 or 11111000000, or any of the 4 dotted eps-independent words of 10110111000 (attested by the review; max_dots = 0).
- **0 T2/ZT2 rows** at word and graph level: every row is `T1[n] at bank` or `T1[n] at direct` (checked in every shipped coefficient file).
- Producer CPU: 11,522.2 CPU-s against a preregistered 10,800 CPU-s cap (+6.7%, local, 0.00 CHF), see label 6.

## What `verify.py` can and cannot check

The direct-chart T1 master values are not public, so the central values cannot be re-contracted offline. `verify.py` (standard library only) checks everything else: the MANIFEST and all pins; that the 23 coefficient files decompress byte-identically to the pinned producer files and that every values block equals the producer record; the 1,022 exact Laurent coefficients (reduced rationals, orders eps^-4..eps^0, 0 nonzero real parts, rows equal to `rows_used`); all 74 root radicands, recomputed exactly from the public root formulas of `benchmarks/t1-family-born-values/fixtures/conventions.json` at the archived chart (bank rows) or at the same event with t and tbar exchanged (legs 3,2,1,4,5; direct rows); the 4 chart transforms on all 460 entries within the print-rounding bound of the 45-digit decimals; the propagated master bounds, the released uncertainty rule and compatible_with_zero; identity, counts, labels, dispositions, catalogue and privacy; 34 negative controls. With the prior M292c53ee32 packages and `benchmarks/mcd5435b3bd-40-gg-nl0/` next to it, it also checks their pinned identity files, 0 key overlap and 333 + 23 = 356/356.

    python3 -B verify.py

## Identity

Every graph is keyed by **(stable_id, gg-two_loop_born-0)**. Eleven display names of this package also name *different*, already complete graphs of `gg-two_loop_born-1`; the stable_ids and cells are disjoint:

| display name | this package (gg-two_loop_born-0) | other graph (gg-two_loop_born-1, complete) | other family |
|---|---|---|---|
| D0922 | `d06e3cce447f300f127de8a0fb265c4a` | `595a1cc2e93701ca53525f459a43257b` | massless-two-loop-light-subgraph |
| D0928 | `a779f30aeed82003ba5ecabefdd465ca` | `53e38b59a74ec7cc3e531ef479ab6529` | massless-two-loop-light-subgraph |
| D0930 | `5d265982cec1ca6fbe349f55f0f5eb7e` | `a8e62a925dfc98eefc12c5e0cb810783` | massless-two-loop-light-subgraph |
| D0936 | `a21cf1c14167f7916e9a9cba4067f894` | `4dbcee7904ba33e77d7ae9513a15d880` | light-box-both-beams-top-line |
| D0938 | `517b6db616c55cf16bec8db2e6c1582c` | `c7fcfef6d831c71dd760f7f6d1aba5ee` | light-box-both-beams-top-line |
| D0954 | `ca4e53c64b29b14596b5bc0cb63c2c14` | `a1ce2b0433cc0a30d2bd34e5272fff19` | factorised-light-triangle |
| D0956 | `1b0448edf3b5115152c3de42197e0318` | `763d05e232c3cc58fc0018e48ce707dd` | factorised-light-triangle |
| D0962 | `8ddd2a3968ddfc0546bc5cbb2e7bc070` | `08d4fdbe2f35d933f4863a3824ab5726` | nlnh-closed-top-and-light-loop |
| D0964 | `6fa4ce61e6d9f725cffdcbb39027e988` | `a05dfa0050d1a61c682759ae101862c1` | factorised-light-triangle |
| D0968 | `4c619d8ce016ecff12487ecd2edea366` | `59083c57ffa5ef2832bb2d1a05deca99` | factorised-light-triangle |
| D0970 | `f2273fbfa486f6bb360082d6ba671eba` | `54116e5167fbc5d4883b6527140fb8e9` | nlnh-closed-top-and-light-loop |

All 23 graphs carry generator-internal labels that differ from their dashboard display names (column `generator label` below, e.g. D0922 is generated as D0818 and D3498 as D2526). Never identify a graph by either name alone. D0937 and D0939 (complete M292c53ee32 rows in `gg-two_loop_born-0`, partial Md5b063bf99 rows in `gg-two_loop_born-1`) are not touched by this release.

## The 23 graphs

| # | display name | generator label | stable_id (cell gg-two_loop_born-0) | chart | words | rows bank / direct | raw, mu = m_t, eps^0 (2 Im S) GeV^-2 | u_release |
|---|---|---|---|---|---|---|---|---|
| 1 | D0922 | D0818 | `d06e3cce447f300f127de8a0fb265c4a` | m292_heavy | 56 | 1 / 18 | -1.250755738960259e-5 | 2.502e-20 |
| 2 | D0924 | D0820 | `98493ad597bfa66f4dc21cc186ab14c2` | m292_heavy | 307 | 12 / 26 | -6.917148103442647e-6 | 3.230e-20 |
| 3 | D0928 | D0824 | `a779f30aeed82003ba5ecabefdd465ca` | m292_heavy | 307 | 5 / 7 | -1.446873851311442e-5 | 2.894e-20 |
| 4 | D0930 | D0826 | `5d265982cec1ca6fbe349f55f0f5eb7e` | m292_heavy | 56 | 1 / 5 | 1.564962741438094e-5 | 3.130e-20 |
| 5 | D0936 | D0832 | `a21cf1c14167f7916e9a9cba4067f894` | m292_heavy | 56 | 1 / 5 | 1.354048987617334e-5 | 2.708e-20 |
| 6 | D0938 | D0834 | `517b6db616c55cf16bec8db2e6c1582c` | m292_heavy | 307 | 5 / 7 | -1.043930497980116e-5 | 3.404e-20 |
| 7 | D0954 | D0850 | `ca4e53c64b29b14596b5bc0cb63c2c14` | m292_beam | 307 | 12 / 26 | -6.125786581996090e-6 | 3.458e-20 |
| 8 | D0956 | D0852 | `1b0448edf3b5115152c3de42197e0318` | m292_heavy | 56 | 1 / 18 | -1.258121801468661e-5 | 2.516e-20 |
| 9 | D0962 | D0858 | `8ddd2a3968ddfc0546bc5cbb2e7bc070` | m292_heavy | 56 | 1 / 5 | 1.612474997791810e-5 | 3.225e-20 |
| 10 | D0964 | D0860 | `6fa4ce61e6d9f725cffdcbb39027e988` | m292_beam | 307 | 5 / 7 | -1.289927673586735e-5 | 3.204e-20 |
| 11 | D0968 | D0864 | `4c619d8ce016ecff12487ecd2edea366` | m292_beam | 307 | 5 / 7 | -1.234074136009341e-5 | 2.468e-20 |
| 12 | D0970 | D0866 | `f2273fbfa486f6bb360082d6ba671eba` | m292_heavy | 56 | 1 / 5 | 1.301417193096314e-5 | 2.603e-20 |
| 13 | D1869 | D1505 | `091b4724e5a0ef77cf30d9ba8e6849b0` | m292_heavy | 21 | 0 / 2 | -6.714485961571153e-6 | 1.343e-20 |
| 14 | D1870 | D1506 | `d6353f3b909a07a7d94cea67299d5464` | m292_heavy | 21 | 0 / 9 | -6.657210093507287e-6 | 1.331e-20 |
| 15 | D1872 | D1508 | `ecbdb13e420d57338f729ad92278e1f8` | m292_heavy | 21 | 0 / 2 | 5.640966068352618e-6 | 1.128e-20 |
| 16 | D1889 | D1525 | `06955e736b67acddb944082f2fcbc262` | m292_heavy | 21 | 0 / 3 | -1.694582356527696e-6 | 3.389e-21 |
| 17 | D1922 | D1558 | `4a7b0ce513a987cfb897815740120220` | m292_heavy | 21 | 0 / 2 | 6.438605294539261e-6 | 1.288e-20 |
| 18 | D1923 | D1559 | `27e1c0eb778df17b2d1fb986facdb848` | m292_heavy | 21 | 0 / 9 | -5.090952933938272e-6 | 1.018e-20 |
| 19 | D1927 | D1563 | `d080d2f74d2a3b3302d188755659ada0` | m292_heavy | 21 | 0 / 3 | -1.702372387382024e-6 | 4.150e-21 |
| 20 | D1928 | D1564 | `e30b11e2f635930bc6db9a1c8356978c` | m292_heavy | 21 | 0 / 2 | -5.029402836381081e-6 | 1.006e-20 |
| 21 | D3498 | D2526 | `5b650464947801f56a72a54bd12c66ee` | m292_heavy | 6 | 0 / 6 | 1.988304581134307e-6 | 3.977e-21 |
| 22 | D3499 | D2527 | `cbad55e6c13118e56a81ebb64217b2be` | m292_heavy | 6 | 1 / 5 | -1.283681802126777e-6 | 4.513e-21 |
| 23 | D3502 | D2530 | `4aae3a66b2047f793af075200b2ec492` | m292_heavy | 6 | 1 / 5 | -4.198590917442583e-7 | 4.740e-21 |

## Files

- `results.json`: values (verbatim producer record), uncertainties, labels, disclosures, dispositions, dashboard move.
- `identity.json`: keys, dashboard snapshot at `3ead5b4e` (all 356 M292c53ee32 rows), 11 clashes, 23 generator offsets, family closure, D0937/D0939.
- `manifest.json`: models, base revision, input pins (producer and review records, producer results), master pins (public bank, non-public direct-chart file `699dbc61896c9c798e7e7a0cbaf5f30498a0610f9460665927dacb31a0b47da3`, not shipped), coefficient and values digests, counts.
- `catalogue_entries.json`: source rows and the 23 status moves for the dashboard steward.
- `fixtures/coefficients/<stable_id>.json.gz`: the 23 exact rational coefficient files (gzip of the byte-identical producer files).
- `fixtures/release-table.json`: per-graph decision and review columns, and the review's label set.
- `verify.py`, `verification_summary.json` (regenerated byte for byte by `verify.py`), `MANIFEST.sha256`.

Conventions: value = 2 Im S x scale, second = -2 Re S x scale, scale = 1/((16 pi^2)^2 m_t), GeV^-2; raw measure d^Dk/(i pi^(D/2)) per loop, D = 4 - 2 eps; exp = whole series times exp(2 gamma_E eps); mu^2 = 1 GeV^2 = series times exp(2 ln(1 GeV^2/m_t^2) eps); m_t = binary64(173.3) GeV.
