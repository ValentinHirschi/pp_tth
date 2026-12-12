# M292c53ee32 (b46), batch A, T2 subset: 96 single-graph Born interferences in three cells, all released with label

**GAUGE-DEPENDENT SUBSET.** Every value is one bare Feynman-gauge two-loop graph (not gauge invariant), at one phase-space point: the **archived 500 GeV** event (m_t = 173.3 GeV). There are no two-loop master values at the 1 TeV event yet, so no 1 TeV value is given. Use these values as single-graph benchmarks, never as an amplitude.

**Identify every graph by (stable_id, cell), never by display name.** There are **20 cross-cell display-name clashes**: 20 of the 96 display names also name a different, already complete graph in another cell (listed below). For 44 graphs the generator's internal label differs from the dashboard display name. Every fixture, table row, reviewer value and dashboard move of this package is keyed by `stable_id|cell`.

| cell | graphs | per chart | dashboard move |
|---|---|---|---|
| gg-two_loop_born-1 (gg n_l^1) | 28 | m292_heavy 14, m292_beam 14 | 28 `not_started -> complete (release with label)` |
| gg-two_loop_born-0 (gg n_l^0) | 56 | m292_heavy 28, m292_beam 28 | 56 `not_started -> complete (release with label)` |
| qqbar-two_loop_born-0 (qqbar n_l^0) | 12 | m292_heavy 6, m292_beam 6 | 12 `not_started -> complete (release with label)` |

Decision, binding: the independent **supplement** review (fresh context, not the producer and not the base reviewer; record sha256 c98ae779…, content sha256 b18b0d18…), verdict **PASS-WITH-FINDINGS: 0 release, 96 release-with-label, 0 withhold** of 96 (28/28 gg n_l^1, 68/68 n_l^0). The base independent review (record sha256 eb3edeed…) had returned FAIL (0 release, 14 release-with-label, 82 withhold) only because the Laporta check of the rules tables (P1) was incomplete; it found no value error. The supplement closed P1: every target of both rules tables is Laporta-verified at fresh primes with 0 mismatches (m292_heavy 3526/3526, m292_beam 3827/3827). Producer record: sha256 4d5379a1….

Masters. Each graph is contracted with three kinds of master rows (the route is written `label at route`):

- `T1[n] at bank`: rows of the PUBLIC master bank `benchmarks/oracle/native_planar/bank-archived.json.gz` (all 96 graphs);
- `T1[n] at direct`: T1 rows from the direct-chart T1 master file (sha256 699dbc61…), **not publicly released** (82 graphs);
- `T2[n] at t2direct`, `ZT2[n] at t2direct`: rows from this batch's direct-chart transport file masters-t2direct.json (sha256 4864aade…), a single master route (its internal s0-via-s1 vs s4 agreement and 22 exact aliases checked), not publicly released (all 96 graphs).

So the values cannot be rebuilt from public inputs alone; `verify.py` checks what can be checked offline (see below), and the base reviewer's own contraction is shipped for comparison.

## Labels

Every graph's labels are in `fixtures/release-table.json` (`labels.standing`, `labels.review`, `labels.steward`).

### The six standing labels (all 96 graphs, verbatim from the binding review's `public_release_labels`)

- `bare Feynman-gauge single graph (not gauge invariant)`
- `T2/ZT2 master rows from a single master route (direct-chart transport file)`
- `T1 master rows from the direct-chart master file (not publicly released)`
- `numerator: word by word at a fresh prime (5 graphs) or 2 random rational rho points at 320 bit (91 graphs)`
- `all rules-table cells Laporta-verified at fresh primes, 0 mismatches`
- `identify by (stable_id, cell); never by display name`

The numerator check depth: word by word at a fresh prime for 5 graphs (D0398 [gg-two_loop_born-1] (`79184a1242c504bfb0eedb3fd727f914`), D0982 [gg-two_loop_born-1] (`dab0bc9e2bf2e5c614956daec7f3357f`), D0984 [gg-two_loop_born-1] (`b0b9f57dbe1f075e907d5eb977e37c87`), D1020 [gg-two_loop_born-1] (`b99eb07968f106e6db46fd1913f6d9e3`), D1021 [gg-two_loop_born-1] (`bb152079de2b3082218c4e15bc158ef7`)); the other 91 at 2 random rational rho points at 320 bit (and by the producer at its own primes).

### D0 disclosure (14 graphs, release steward, from the supplement review's finding D0)

These 14 graphs use rules-table words of the exact-zero sector `01111111000`. The supplement review's Laporta run classifies every word of that sector as an exact zero in both charts, as the rules table has it (0 mismatches), and its supplementary controls (nonzero injection +1 into a zero cell; cross-word nonzero-table injection of 5 words) were all caught. But the preregistered value controls are structurally vacuous on all-zero dumps, so under the preregistration's **strict-literal** vacuous-control clause these 14 graphs **would be withheld**: the strict-literal reading is **82 release-with-label, 14 withhold** of 96. The binding verdict is release-with-label for all 96; these 14 carry this label, verbatim:

> D0 disclosure (release steward, from the supplement review's D0 finding): this graph uses rules-table words of the exact-zero sector 01111111000 (15 graph-used words per chart). The supplement review's Laporta run independently classifies every word of sector 01111111000 as an exact zero (zero-sector integral) in both charts, as the rules table has it (no terms; 0 mismatches). On these all-zero dumps the preregistered value controls are structurally vacuous; the supplementary controls chosen after seeing the data were all caught (nonzero injection: a +1 perturbed zero cell, 1 mismatch per chart; cross-word nonzero-table injection of 5 words from other sectors, 2, 2, 6, 3, 1 mismatches per chart). Under the preregistration's strict-literal vacuous-control clause these words count as unverified and this graph would be withheld (strict-literal reading: 82 release-with-label, 14 withhold of 96); the binding verdict (PASS-WITH-FINDINGS) is release-with-label.

| graph (display name [cell]) | stable id | chart | base review | strict-literal reading |
|---|---|---|---|---|
| D0098 [gg-two_loop_born-0] | `55486e678a8fddb7b27f55d2eadba8d0` | m292_heavy | withhold | withhold |
| D0100 [gg-two_loop_born-0] | `f1f3d250850e82632153bbf25a0fb72c` | m292_heavy | withhold | withhold |
| D0117 [gg-two_loop_born-0] | `0aa3a6ba443c65d3ac77a6526addcbc4` | m292_beam | withhold | withhold |
| D0119 [gg-two_loop_born-0] | `5688f0954400443b4c21167113f46760` | m292_beam | withhold | withhold |
| D0397 [gg-two_loop_born-1] | `c06f2651d599ffdfd8f31da42a0da168` | m292_beam | withhold | withhold |
| D0398 [gg-two_loop_born-1] | `79184a1242c504bfb0eedb3fd727f914` | m292_beam | withhold | withhold |
| D0411 [gg-two_loop_born-1] | `e5dd38ef3130c471103e95619919f2a2` | m292_heavy | withhold | withhold |
| D0412 [gg-two_loop_born-1] | `14abbbefe833170bdb887165bd2cba00` | m292_heavy | withhold | withhold |
| D0538 [gg-two_loop_born-0] | `72c5d60c796c917f8901e88bc83161cc` | m292_beam | withhold | withhold |
| D0539 [gg-two_loop_born-0] | `8476e0a45a8a523f8d9604b04c6d6894` | m292_heavy | withhold | withhold |
| D238 [qqbar-two_loop_born-0] | `2c1e5862b809dd2a08100cd4bb985489` | m292_beam | withhold | withhold |
| D239 [qqbar-two_loop_born-0] | `5ecf1af6a0f9088c65faf22040c2a217` | m292_heavy | withhold | withhold |
| D426 [qqbar-two_loop_born-0] | `f88b77d98831f1b09ce1f33a8e282837` | m292_heavy | withhold | withhold |
| D431 [qqbar-two_loop_born-0] | `8d4e900363417670b21ae4fd0072168f` | m292_beam | withhold | withhold |

The review's D0 finding also names 5 more structurally vacuous dumps (P3-01111100000 in both charts, P3-11111000000-m292_beam: all-zero; P3-10110111000 in both charts: eps-independent cells, degree 0 in eps verified, the other 4 controls caught); per the review their words are used by no graph.

### Per-graph review labels

`labels.review` holds the binding review's own per-graph labels verbatim (route suffix written ` at `): the gauge label; the exact list of T2/ZT2 rows read only from masters-t2direct.json (single master route); for the 82 graphs that use them, the exact list of T1 rows from the non-public direct-chart T1 master file; the numerator check depth; and that every rules-table cell the graph uses is Laporta-verified with 0 mismatches.

## The 20 cross-cell display-name clashes

Each released graph below shares its display name with another graph, in another cell, that is already `complete` and is not touched by this package.

| display name | released here (stable_id, cell) | other graph (stable_id, cell) | other family |
|---|---|---|---|
| D0397 [gg-two_loop_born-1] vs D0397 [gg-two_loop_born-0] | (`c06f2651d599ffdfd8f31da42a0da168`, gg-two_loop_born-1) | (`4b4812b3eee8a1eb80ab6171fc7f0256`, gg-two_loop_born-0) | two-loop-vertex-top-line |
| D0398 [gg-two_loop_born-1] vs D0398 [gg-two_loop_born-0] | (`79184a1242c504bfb0eedb3fd727f914`, gg-two_loop_born-1) | (`5ddeb4b6b86da215e0566e370403043c`, gg-two_loop_born-0) | two-loop-vertex-top-line |
| D0403 [gg-two_loop_born-1] vs D0403 [gg-two_loop_born-0] | (`fd72e2241aba690f9397eb5c37333b80`, gg-two_loop_born-1) | (`7eda21a9ee11167334dfb08efe615aee`, gg-two_loop_born-0) | scaleless |
| D0404 [gg-two_loop_born-1] vs D0404 [gg-two_loop_born-0] | (`0995fe13c65245011cd63f24590b874e`, gg-two_loop_born-1) | (`c5a9d2d9f6719555a731f74566c2c1e8`, gg-two_loop_born-0) | scaleless |
| D0405 [gg-two_loop_born-1] vs D0405 [gg-two_loop_born-0] | (`77cccb9e99a4b5fdace7081f5f590e76`, gg-two_loop_born-1) | (`0cd7f0302f366435ed6c5d5ad5184134`, gg-two_loop_born-0) | scaleless |
| D0406 [gg-two_loop_born-1] vs D0406 [gg-two_loop_born-0] | (`93d20ccff5ef115ddf462be774862d82`, gg-two_loop_born-1) | (`d1a2cf193a48050f3c3d28b80ca028c2`, gg-two_loop_born-0) | scaleless |
| D0981 [gg-two_loop_born-1] vs D0981 [gg-two_loop_born-0] | (`5e3c21fa377e9c2ef300b1b7b72fb3a7`, gg-two_loop_born-1) | (`7173f1e1801b6505f9dc5f38631c61ec`, gg-two_loop_born-0) | scaleless |
| D0982 [gg-two_loop_born-1] vs D0982 [gg-two_loop_born-0] | (`dab0bc9e2bf2e5c614956daec7f3357f`, gg-two_loop_born-1) | (`aa62f908f3a2b69f588d817fecba10fa`, gg-two_loop_born-0) | scaleless |
| D0984 [gg-two_loop_born-1] vs D0984 [gg-two_loop_born-0] | (`b0b9f57dbe1f075e907d5eb977e37c87`, gg-two_loop_born-1) | (`b9b99fb34eeb280d6281d1740f4f81d8`, gg-two_loop_born-0) | scaleless |
| D0120 [gg-two_loop_born-0] vs D0120 [gg-two_loop_born-1] | (`b2d3f89696a2fc61bac49797bc686662`, gg-two_loop_born-0) | (`ea66bc4c561e4e51094a6b0d4c1c4e18`, gg-two_loop_born-1) | massless-light-triangle-or-box-with-gluon-self-coupling |
| D0122 [gg-two_loop_born-0] vs D0122 [gg-two_loop_born-1] | (`82264d3ba800107dbfbee8814a9c007e`, gg-two_loop_born-0) | (`0df4687627c32b41463c42afadc84644`, gg-two_loop_born-1) | massless-light-triangle-or-box-with-gluon-self-coupling |
| D0125 [gg-two_loop_born-0] vs D0125 [gg-two_loop_born-1] | (`a0d0b3c510d3823172c0f73b5d5b9732`, gg-two_loop_born-0) | (`6dbe159487ef32662a9dbbb56c34481f`, gg-two_loop_born-1) | massless-light-triangle-or-box-with-gluon-self-coupling |
| D0127 [gg-two_loop_born-0] vs D0127 [gg-two_loop_born-1] | (`e6ed90754709ffb9c1e05a3bbedebf0e`, gg-two_loop_born-0) | (`586b2dcb75a87492267a72ca2536efaf`, gg-two_loop_born-1) | massless-light-triangle-or-box-with-gluon-self-coupling |
| D0854 [gg-two_loop_born-0] vs D0854 [gg-two_loop_born-1] | (`58fb800407e00c9ef76cc1524f040d93`, gg-two_loop_born-0) | (`b34095a734ea831f43200365608a34da`, gg-two_loop_born-1) | massless-light-bubble-in-gluon-loop |
| D0926 [gg-two_loop_born-0] vs D0926 [gg-two_loop_born-1] | (`2bfaf6a16ff7fa6905f6b9a62f6a27e8`, gg-two_loop_born-0) | (`43e62a4bc7d7d53e13d802f6ab809cab`, gg-two_loop_born-1) | massless-two-loop-light-subgraph |
| D0932 [gg-two_loop_born-0] vs D0932 [gg-two_loop_born-1] | (`61174e046728eea77a5961d64458b43e`, gg-two_loop_born-0) | (`9e34118f67dc742e3747cbc8ab168ff7`, gg-two_loop_born-1) | massless-two-loop-light-subgraph |
| D0940 [gg-two_loop_born-0] vs D0940 [gg-two_loop_born-1] | (`47791f2318a6e233e234c0b5306ec5ca`, gg-two_loop_born-0) | (`3ad7f165573015c917fa94c494825cbe`, gg-two_loop_born-1) | light-box-both-beams-top-line |
| D0958 [gg-two_loop_born-0] vs D0958 [gg-two_loop_born-1] | (`2e59d1f9fbbe9129ff22dd513b4d3318`, gg-two_loop_born-0) | (`83566ac9876d0752416a084f8a4cc97b`, gg-two_loop_born-1) | factorised-light-triangle |
| D0966 [gg-two_loop_born-0] vs D0966 [gg-two_loop_born-1] | (`ad8757cbf4ed85175357e935c15a8d5e`, gg-two_loop_born-0) | (`5c3698f2089adc0fe833149cda0e7c0e`, gg-two_loop_born-1) | nlnh-closed-top-and-light-loop |
| D0972 [gg-two_loop_born-0] vs D0972 [gg-two_loop_born-1] | (`6533448fafa56ff3e25f81e5dc364eba`, gg-two_loop_born-0) | (`0292ecf5f17ab4c6aac922d3fb9da84f`, gg-two_loop_born-1) | factorised-light-triangle |

No display name repeats within a cell. The 44 generator-name notes (not blocking; the stable_id matches in every case) are in `fixtures/identity.json` (`generator_name_notes`).

## Graphs

Value column: raw, mu = m_t, eps^0, first component (2 Im S scaled), GeV^-2; u its uncertainty. Rows: master rows used per route.

| graph (display name [cell]) | stable id | chart | rows bank / direct / t2direct | raw eps^0 (2 Im S) | u(eps^0) | notes |
|---|---|---|---|---|---|---|
| D0397 [gg-two_loop_born-1] | `c06f2651d599ffdfd8f31da42a0da168` | m292_beam | 12 / 26 / 8 | 3.6471925466457524e-06 | 1.061e-27 | **D0 disclosure**, name clash |
| D0398 [gg-two_loop_born-1] | `79184a1242c504bfb0eedb3fd727f914` | m292_beam | 12 / 26 / 8 | 1.0420550133273578e-06 | 3.032e-28 | **D0 disclosure**, name clash, numerator word by word |
| D0403 [gg-two_loop_born-1] | `fd72e2241aba690f9397eb5c37333b80` | m292_beam | 5 / 7 / 2 | -4.9088785606624406e-06 | 1.110e-29 | name clash |
| D0404 [gg-two_loop_born-1] | `0995fe13c65245011cd63f24590b874e` | m292_beam | 5 / 7 / 2 | -1.4025367316178401e-06 | 3.172e-30 | name clash |
| D0405 [gg-two_loop_born-1] | `77cccb9e99a4b5fdace7081f5f590e76` | m292_beam | 5 / 7 / 2 | -3.6025317732152012e-06 | 3.531e-29 | name clash |
| D0406 [gg-two_loop_born-1] | `93d20ccff5ef115ddf462be774862d82` | m292_beam | 5 / 7 / 2 | -1.0292947923472003e-06 | 1.009e-29 | name clash |
| D0411 [gg-two_loop_born-1] | `e5dd38ef3130c471103e95619919f2a2` | m292_heavy | 12 / 26 / 8 | 9.9472623914718741e-07 | 2.540e-28 | **D0 disclosure** |
| D0412 [gg-two_loop_born-1] | `14abbbefe833170bdb887165bd2cba00` | m292_heavy | 12 / 26 / 8 | 3.4815418370151560e-06 | 8.888e-28 | **D0 disclosure** |
| D0413 [gg-two_loop_born-1] | `6d4b3b15c4feb145e402535b4c3463a6` | m292_heavy | 5 / 7 / 2 | -1.2506861773325353e-06 | 3.772e-30 |  |
| D0414 [gg-two_loop_born-1] | `e834aa0ee0c3948512ec8acab31532d2` | m292_heavy | 5 / 7 / 2 | -4.3774016206638733e-06 | 1.320e-29 |  |
| D0419 [gg-two_loop_born-1] | `0bdde422ec0eeadf1a0dce6292d82890` | m292_heavy | 5 / 7 / 2 | -1.1582746255667848e-06 | 7.254e-30 |  |
| D0420 [gg-two_loop_born-1] | `10b5e8dbe0f33e4970937e5ed2b01cae` | m292_heavy | 5 / 7 / 2 | -4.0539611894837475e-06 | 2.539e-29 |  |
| D0981 [gg-two_loop_born-1] | `5e3c21fa377e9c2ef300b1b7b72fb3a7` | m292_heavy | 1 / 2 / 1 | 2.0935217515146654e-07 | 3.909e-32 | name clash |
| D0982 [gg-two_loop_born-1] | `dab0bc9e2bf2e5c614956daec7f3357f` | m292_heavy | 5 / 11 / 4 | 1.1131769000202391e-07 | 7.582e-31 | name clash, numerator word by word |
| D0984 [gg-two_loop_born-1] | `b0b9f57dbe1f075e907d5eb977e37c87` | m292_heavy | 1 / 2 / 1 | -1.8529987467488681e-07 | 1.936e-32 | name clash, numerator word by word |
| D0987 [gg-two_loop_born-1] | `d2dca556d9195d367d3db3d461f9e7bf` | m292_heavy | 1 / 2 / 1 | 7.3273261303013291e-07 | 1.368e-31 |  |
| D0988 [gg-two_loop_born-1] | `22c82945011b92eef3d8bc67e0161997` | m292_heavy | 5 / 11 / 4 | 3.8961191500708370e-07 | 2.654e-30 |  |
| D0990 [gg-two_loop_born-1] | `d51a5b2bd2064f6637998bdabd90d1ff` | m292_heavy | 1 / 2 / 1 | -6.4854956136210385e-07 | 6.776e-32 |  |
| D1001 [gg-two_loop_born-1] | `9427fa51f5f309065639654bdc4a2d0f` | m292_heavy | 2 / 3 / 1 | 2.5531190998901628e-07 | 7.836e-33 |  |
| D1003 [gg-two_loop_born-1] | `1abb89cf63c431b2f1d87239e752250f` | m292_heavy | 2 / 3 / 1 | 8.9359168496155701e-07 | 2.742e-32 |  |
| D1020 [gg-two_loop_born-1] | `b99eb07968f106e6db46fd1913f6d9e3` | m292_beam | 1 / 2 / 1 | -8.6676952258701732e-07 | 5.386e-32 | numerator word by word |
| D1021 [gg-two_loop_born-1] | `bb152079de2b3082218c4e15bc158ef7` | m292_beam | 5 / 11 / 4 | 2.1157724241554234e-07 | 4.970e-30 | numerator word by word |
| D1022 [gg-two_loop_born-1] | `f63da6ca65adf396ee894b3c9cfe02c3` | m292_beam | 1 / 2 / 1 | -2.4764843502486207e-07 | 1.539e-32 |  |
| D1023 [gg-two_loop_born-1] | `910fa6ab76185c66e021b5310d854d7f` | m292_beam | 2 / 3 / 1 | 3.0361879161326183e-07 | 1.332e-32 |  |
| D1024 [gg-two_loop_born-1] | `a894a6817c1ff5329539bccf0ce94057` | m292_beam | 5 / 11 / 4 | 6.0450640690154949e-08 | 1.420e-30 |  |
| D1025 [gg-two_loop_born-1] | `fb071898d92cd37eac94e4c4878d4f33` | m292_beam | 2 / 3 / 1 | 1.0626657706464165e-06 | 4.664e-32 |  |
| D1026 [gg-two_loop_born-1] | `cead084798089a74fd856c2426f8e89d` | m292_beam | 1 / 2 / 1 | 6.8884431172174935e-07 | 8.412e-32 |  |
| D1028 [gg-two_loop_born-1] | `4b06bc04937732e4e58b1ecc719ce77d` | m292_beam | 1 / 2 / 1 | 1.9681266049192840e-07 | 2.403e-32 |  |
| D0098 [gg-two_loop_born-0] | `55486e678a8fddb7b27f55d2eadba8d0` | m292_heavy | 12 / 26 / 8 | -9.2630065984351679e-07 | 1.179e-28 | **D0 disclosure** |
| D0100 [gg-two_loop_born-0] | `f1f3d250850e82632153bbf25a0fb72c` | m292_heavy | 12 / 26 / 8 | -4.4491023576772164e-07 | 1.180e-28 | **D0 disclosure** |
| D0103 [gg-two_loop_born-0] | `7548bb4fd602b3c5bf60709c6307604e` | m292_heavy | 5 / 7 / 2 | 1.9615728379635430e-07 | 1.574e-30 |  |
| D0105 [gg-two_loop_born-0] | `754125e2c9ef9edd8cfec5f9088018ca` | m292_heavy | 5 / 7 / 2 | 7.9731713291130408e-07 | 1.773e-30 |  |
| D0106 [gg-two_loop_born-0] | `75937bb49a627c752a1066e22cc3d37e` | m292_heavy | 5 / 7 / 2 | 3.4696959868478152e-07 | 3.200e-30 |  |
| D0108 [gg-two_loop_born-0] | `038a1383058b0b41c5bb43b078cca2da` | m292_heavy | 5 / 7 / 2 | 4.3090902656394029e-07 | 3.233e-30 |  |
| D0117 [gg-two_loop_born-0] | `0aa3a6ba443c65d3ac77a6526addcbc4` | m292_beam | 12 / 26 / 8 | -9.0674207815828558e-07 | 1.431e-28 | **D0 disclosure** |
| D0119 [gg-two_loop_born-0] | `5688f0954400443b4c21167113f46760` | m292_beam | 12 / 26 / 8 | -5.0834482395483180e-07 | 1.421e-28 | **D0 disclosure** |
| D0120 [gg-two_loop_born-0] | `b2d3f89696a2fc61bac49797bc686662` | m292_beam | 5 / 7 / 2 | 4.1822144337714035e-07 | 1.375e-30 | name clash |
| D0122 [gg-two_loop_born-0] | `82264d3ba800107dbfbee8814a9c007e` | m292_beam | 5 / 7 / 2 | 4.9198875917686111e-07 | 1.404e-30 | name clash |
| D0125 [gg-two_loop_born-0] | `a0d0b3c510d3823172c0f73b5d5b9732` | m292_beam | 5 / 7 / 2 | 1.9827827796608599e-07 | 4.337e-30 | name clash |
| D0127 [gg-two_loop_born-0] | `e6ed90754709ffb9c1e05a3bbedebf0e` | m292_beam | 5 / 7 / 2 | 6.3000459004330925e-07 | 5.311e-30 | name clash |
| D0183 [gg-two_loop_born-0] | `c76f7fc41bbd0550e9c7f353b00b9001` | m292_heavy | 1 / 2 / 1 | 9.3829631238517343e-08 | 1.019e-32 | generator name differs |
| D0184 [gg-two_loop_born-0] | `38cfc677025b59b0c0f19bb92902cad9` | m292_heavy | 5 / 11 / 4 | 3.0994142414591647e-07 | 7.528e-31 | generator name differs |
| D0186 [gg-two_loop_born-0] | `84c75a7c543ce518703b3d4facf87fd9` | m292_heavy | 1 / 2 / 1 | 4.7525820982448919e-10 | 2.338e-33 | generator name differs |
| D0189 [gg-two_loop_born-0] | `399c4228d2b13a00d14c1878b090af51` | m292_heavy | 1 / 2 / 1 | -2.9210528137704594e-07 | 5.430e-32 | generator name differs |
| D0190 [gg-two_loop_born-0] | `803c9cb0b969a0e058991dc05b7194a9` | m292_heavy | 5 / 11 / 4 | -2.5059731300566197e-07 | 1.178e-30 | generator name differs |
| D0192 [gg-two_loop_born-0] | `6945cded0676bd0869e0f90f4cb3e369` | m292_heavy | 1 / 2 / 1 | 2.0169840805063423e-07 | 3.823e-32 | generator name differs |
| D0203 [gg-two_loop_born-0] | `5f70a7d2ccd11d00ba321410513666b1` | m292_heavy | 2 / 3 / 1 | -9.1072347665765737e-08 | 8.616e-33 | generator name differs |
| D0205 [gg-two_loop_born-0] | `3561c82b87603d2c3de0603a6ade6fb1` | m292_heavy | 2 / 3 / 1 | -1.0801679365307642e-07 | 7.815e-33 | generator name differs |
| D0222 [gg-two_loop_born-0] | `7c8a6976756f24d8028d6bcde7b5ce25` | m292_beam | 1 / 2 / 1 | 3.9582312656828658e-08 | 8.518e-34 | generator name differs |
| D0223 [gg-two_loop_born-0] | `072c5d22c31c60543a734665b2059171` | m292_beam | 5 / 11 / 4 | 2.9746541047338337e-07 | 1.031e-30 | generator name differs |
| D0224 [gg-two_loop_born-0] | `2d1b45d187ba1f1844db847302cc0d65` | m292_beam | 1 / 2 / 1 | 2.1529808885809634e-07 | 3.740e-32 | generator name differs |
| D0225 [gg-two_loop_born-0] | `b93e182617a78710cf20ed576dadb119` | m292_beam | 2 / 3 / 1 | -1.3444307378228467e-07 | 9.611e-33 | generator name differs |
| D0226 [gg-two_loop_born-0] | `df09943b515e9a9486114012831f75b1` | m292_beam | 5 / 11 / 4 | -1.9262498683332631e-07 | 9.125e-31 | generator name differs |
| D0227 [gg-two_loop_born-0] | `3322ce2991f3e150997331dbe0025e65` | m292_beam | 2 / 3 / 1 | -1.4970147648404977e-07 | 1.420e-32 | generator name differs |
| D0228 [gg-two_loop_born-0] | `c06a7057365d551642207c9981e0fc97` | m292_beam | 1 / 2 / 1 | 4.9469927409793195e-08 | 6.187e-33 | generator name differs |
| D0230 [gg-two_loop_born-0] | `598012cb797431561376e33ff18457d7` | m292_beam | 1 / 2 / 1 | -2.1409734687002431e-07 | 3.703e-32 | generator name differs |
| D0538 [gg-two_loop_born-0] | `72c5d60c796c917f8901e88bc83161cc` | m292_beam | 12 / 26 / 8 | 3.6144647065718625e-05 | 3.213e-26 | **D0 disclosure**, generator name differs |
| D0539 [gg-two_loop_born-0] | `8476e0a45a8a523f8d9604b04c6d6894` | m292_heavy | 12 / 26 / 8 | 3.7504410611024191e-05 | 2.808e-26 | **D0 disclosure**, generator name differs |
| D0551 [gg-two_loop_born-0] | `5f50c8484edec76f84b74b4ae2121e14` | m292_beam | 5 / 7 / 2 | -1.6628930774862479e-05 | 4.701e-28 | generator name differs |
| D0555 [gg-two_loop_born-0] | `1ca4c9c863a6f277ed70034539a70b74` | m292_heavy | 5 / 7 / 2 | -1.9568615335287078e-05 | 6.408e-28 | generator name differs |
| D0566 [gg-two_loop_born-0] | `8836358b80826d1d519a7e28a1773bfa` | m292_beam | 5 / 7 / 2 | -1.9759924384665321e-05 | 1.974e-27 | generator name differs |
| D0567 [gg-two_loop_born-0] | `9f30a3620db45eddbbed5557e9cb9d02` | m292_heavy | 5 / 7 / 2 | -1.5994505446438711e-05 | 1.013e-27 | generator name differs |
| D0832 [gg-two_loop_born-0] | `976c142f631ca28204c60af614821d43` | m292_heavy | 1 / 2 / 1 | 1.5243874036325789e-05 | 3.092e-30 | generator name differs |
| D0833 [gg-two_loop_born-0] | `764a8f5c1b1f9b1ae6a6c6031c65bb0b` | m292_heavy | 5 / 11 / 4 | 6.1227258196864080e-06 | 1.798e-28 | generator name differs |
| D0835 [gg-two_loop_born-0] | `fe4d75c6fb2b89f291810b1b5ebfbab3` | m292_heavy | 1 / 2 / 1 | -1.3398216428406929e-05 | 1.143e-30 | generator name differs |
| D0854 [gg-two_loop_born-0] | `58fb800407e00c9ef76cc1524f040d93` | m292_heavy | 2 / 3 / 1 | 5.5878315124117953e-06 | 7.405e-31 | name clash, generator name differs |
| D0885 [gg-two_loop_born-0] | `4a487697625b50ee29084ec2e0c3d2ab` | m292_beam | 1 / 2 / 1 | -1.4802257677409800e-05 | 7.536e-31 | generator name differs |
| D0886 [gg-two_loop_born-0] | `72d3710f7a02581e3a3c815e8b7cac67` | m292_beam | 2 / 3 / 1 | 7.5634783290419215e-06 | 1.207e-30 | generator name differs |
| D0887 [gg-two_loop_born-0] | `30e69415e14f406af6c06d53078f117f` | m292_beam | 5 / 11 / 4 | 6.5710708102882388e-06 | 2.544e-28 | generator name differs |
| D0894 [gg-two_loop_born-0] | `c34172bc46e231fc3ef5ccea78f5b8c5` | m292_beam | 1 / 2 / 1 | 1.0723277584392611e-05 | 1.862e-30 | generator name differs |
| D0926 [gg-two_loop_born-0] | `2bfaf6a16ff7fa6905f6b9a62f6a27e8` | m292_beam | 11 / 0 / 8 | -2.5634853367605264e-05 | 5.156e-27 | name clash, generator name differs |
| D0932 [gg-two_loop_born-0] | `61174e046728eea77a5961d64458b43e` | m292_beam | 4 / 0 / 2 | 2.3368172081770644e-05 | 4.139e-29 | name clash, generator name differs |
| D0940 [gg-two_loop_born-0] | `47791f2318a6e233e234c0b5306ec5ca` | m292_beam | 4 / 0 / 2 | 2.0939138912745433e-05 | 1.431e-28 | name clash, generator name differs |
| D0958 [gg-two_loop_born-0] | `2e59d1f9fbbe9129ff22dd513b4d3318` | m292_heavy | 11 / 0 / 8 | -2.4208231097260099e-05 | 4.302e-27 | name clash, generator name differs |
| D0966 [gg-two_loop_born-0] | `ad8757cbf4ed85175357e935c15a8d5e` | m292_heavy | 4 / 0 / 2 | 2.5657947333229120e-05 | 5.539e-29 | name clash, generator name differs |
| D0972 [gg-two_loop_born-0] | `6533448fafa56ff3e25f81e5dc364eba` | m292_heavy | 4 / 0 / 2 | 1.8932486524444329e-05 | 9.557e-29 | name clash, generator name differs |
| D1875 [gg-two_loop_born-0] | `9aa165d4569e5df1185310f34e87021a` | m292_heavy | 1 / 0 / 1 | -6.5702205565347173e-06 | 6.052e-31 | generator name differs |
| D1876 [gg-two_loop_born-0] | `bc201cf01a21b5d1e3e53dd6dcb9e3d6` | m292_heavy | 5 / 0 / 4 | 2.9731803965904161e-07 | 1.303e-29 | generator name differs |
| D1878 [gg-two_loop_born-0] | `14b9d966f4376ebd7e01b0fb09c058e2` | m292_heavy | 1 / 0 / 1 | 4.6734194762034462e-06 | 4.165e-31 | generator name differs |
| D1891 [gg-two_loop_born-0] | `c727b096d421a7192166d6f9859a1cee` | m292_heavy | 2 / 0 / 1 | -4.0832149099812240e-06 | 1.365e-31 | generator name differs |
| D1924 [gg-two_loop_born-0] | `815342b5bca08db16da9082e78e9d312` | m292_beam | 1 / 0 / 1 | 4.5399765193663475e-06 | 3.442e-31 | generator name differs |
| D1925 [gg-two_loop_born-0] | `65a766f0930399b7626c98fa6428bf08` | m292_beam | 2 / 0 / 1 | -6.9267281989161594e-06 | 2.433e-31 | generator name differs |
| D1926 [gg-two_loop_born-0] | `a448d0ab3bf5350d7c9db9a7863fe51a` | m292_beam | 5 / 0 / 4 | -3.3163698448577105e-07 | 3.175e-29 | generator name differs |
| D1930 [gg-two_loop_born-0] | `a8a428c61d0dcdbd504c680e8fbf99ee` | m292_beam | 1 / 0 / 1 | -4.4858309136356509e-06 | 3.419e-31 | generator name differs |
| D238 [qqbar-two_loop_born-0] | `2c1e5862b809dd2a08100cd4bb985489` | m292_beam | 12 / 26 / 8 | 1.9714651752032283e-06 | 9.626e-29 | **D0 disclosure** |
| D239 [qqbar-two_loop_born-0] | `5ecf1af6a0f9088c65faf22040c2a217` | m292_heavy | 12 / 26 / 8 | 4.1006589323021859e-06 | 8.642e-29 | **D0 disclosure** |
| D247 [qqbar-two_loop_born-0] | `c2ed35ff2d09dd9cfa385af716ccaf53` | m292_beam | 5 / 7 / 2 | 4.0847302606668717e-06 | 5.076e-30 |  |
| D250 [qqbar-two_loop_born-0] | `2774d34ca716e25ec336d4cce9bbe4fd` | m292_heavy | 5 / 7 / 2 | 3.3300858035363548e-06 | 5.074e-30 |  |
| D258 [qqbar-two_loop_born-0] | `ffbcc0f1f72c0d3823680db513ca7cd7` | m292_beam | 5 / 7 / 2 | 3.6685715416080497e-06 | 1.353e-29 |  |
| D259 [qqbar-two_loop_born-0] | `b808129f2038b9ba921de5cc655957d5` | m292_heavy | 5 / 7 / 2 | 4.4859015105107950e-06 | 1.280e-29 |  |
| D426 [qqbar-two_loop_born-0] | `f88b77d98831f1b09ce1f33a8e282837` | m292_heavy | 10 / 26 / 8 | 8.1996846910984868e-11 | 8.519e-29 | **D0 disclosure** |
| D431 [qqbar-two_loop_born-0] | `8d4e900363417670b21ae4fd0072168f` | m292_beam | 10 / 26 / 8 | -6.1907697182957992e-08 | 9.744e-29 | **D0 disclosure** |
| D441 [qqbar-two_loop_born-0] | `13fd4a90bb36f2da3b15ac74576ae16d` | m292_heavy | 5 / 7 / 2 | -2.1053932599372126e-07 | 4.308e-30 |  |
| D442 [qqbar-two_loop_born-0] | `0fb7d6bd940a1238631d79784bb2a64b` | m292_beam | 5 / 7 / 2 | -3.6714105806796282e-07 | 2.840e-30 |  |
| D454 [qqbar-two_loop_born-0] | `eb1c4729087048debd2d00879dfac6f5` | m292_heavy | 5 / 7 / 2 | -3.7021504034496316e-07 | 6.351e-30 |  |
| D459 [qqbar-two_loop_born-0] | `857db4b8360b229ebe59345ff003592d` | m292_beam | 5 / 7 / 2 | -1.6845385309658696e-07 | 1.525e-29 |  |

## Values

`fixtures/release-values.json.gz` holds the producer's per-graph values, **numbers unchanged** (per-graph sha256 digests of the producer record's entries in `fixtures/provenance.json`). Per graph: 4 variants (raw|mu=m_t, exp|mu=m_t, raw|mu^2=1GeV^2, exp|mu^2=1GeV^2) x orders eps^-4..eps^0, each `[value, second, uncertainty, complete, compatible_with_zero]` with value = 2 Im S scale (release "2Re"), second = -2 Re S scale (release "2Im"), scale = 1/((16 pi^2)^2 m_t), GeV^-2; uncertainty = master bound + rounding bound; compatible_with_zero = (|value| <= u and |second| <= u). exp measure: x exp(2 gamma_E eps); mu^2 = 1 GeV^2: x exp(-4 ln(m_t) eps), m_t = binary64(173.3). Also per graph: words, master rows used, the producer's controls (poles below eps^-4 vanish, Rust vs Python agreement, exact sign flip of the negated run).

## Independent reviews

- **Base review** (fresh-context independent reviewer, dispatch v17, claude-opus-5-5; never ran producer code): integrity and identity 96/96; numerators of all 96 at 2 random rational rho points at 320 bit (worst relative 4.3e-40) and word by word at a fresh prime for D0398 [gg-two_loop_born-1]; its own contraction of all 96 graphs (own Python, exact rational table series, 120 digits) agrees with the producer within the combined uncertainty, worst **4.297e-18** of it (shipped in `review/reviewer-values.json.gz`); 5 negative controls caught on all 96. Its P1 coverage was partial (8-line words and the full word sets of 14 graphs), hence FAIL.
- **Supplement review, binding** (fresh-context independent reviewer, supplement dispatch v18, claude-opus-5-5): Laporta at 2 fresh primes x 3 rational eps for every remaining target, one session per sector batch, 0 mismatches, P1 closed (3526 and 3827 targets); numerators of 4 more gg n_l^1 graphs word by word at a fresh prime (7506 entries, 0 mismatches, controls caught).
- Findings disclosed by the reviews (verbatim in `records/review-summary.json`, `failed_or_unmet_first`): D0 (above); N1 numerator coverage; N2 standing labels; D4 execution note; F5 timing-wrapper fix; base U1, U2, D1-D3, F1-F7 (P1 gap, numerator coverage, threshold adjustments, a vacuous swap control replaced, tooling, privacy of producer files, naming, master files, reuse of earlier reviewer binaries).

## For the dashboard

The dashboard snapshot is ae48c71 (`dashboard/` is unchanged up to the release base 184bb9f): **2,010 / 4,482** complete graphs. Two releases are not yet recounted: 0c3a188 (WP3 stage 2, **+18**) and 184bb9f (WP5, **+10**), giving 2,038. Applying this package's **+96** moves (all `not_started -> complete (release with label)`, listed in `fixtures/catalogue_entries.json`) gives **2,134 / 4,482**.

| cell | snapshot | + pending | + this package | of |
|---|---|---|---|---|
| gg-two_loop_born-0 | 1224 | 1242 | 1298 | 3313 |
| gg-two_loop_born-1 | 383 | 393 | 421 | 443 |
| qqbar-two_loop_born-0 | 316 | 316 | 328 | 639 |
| qqbar-two_loop_born-1 | 87 | 87 | 87 | 87 |

- gg-two_loop_born-1 (gg n_l^1): **421 / 443 = 95.0%** after this release.
- Integral family b46 M292c53ee32: 237 / 356 at the snapshot, **333 / 356** after (no pending move touches it).
- `catalogue-entry.json` holds the source rows (files only; `revision` is left to the dashboard steward). Nothing in `dashboard/` is changed by this release.

## Files

- `fixtures/release-values.json.gz`: the producer's values (unchanged), master rows used, producer controls.
- `review/reviewer-values.json.gz`: the base reviewer's own values (60 significant digits), for comparison.
- `fixtures/release-table.json`: per (stable_id, cell) the decision, verdicts (binding, base, strict-literal reading), labels, per-graph review checks, master rows, sectors not verified by the base review, dashboard move.
- `fixtures/identity.json`: per (stable_id, cell) the display name, chart, dashboard row at the snapshot, generator label, clashes; the dashboard snapshot extract (items sha256, counts, the 356 M292c53ee32 rows); the resolution of the review's strict-literal list.
- `fixtures/catalogue_entries.json`: the 96 moves and the expected counts; `catalogue-entry.json`: catalogue source rows.
- `fixtures/provenance.json`: input sha256s, value digests, redaction rule. `records/`: steward extracts of the producer record and of both review records (the records themselves cite private directories and are not shipped).

## verify.py

`python3 -B verify.py` (standard library only; reads this package, the public bank and the identity and catalogue files of the other b46 and pending releases, all pinned by sha256) runs 18 checks: manifest, pins, values_unchanged, value_structure, variant_relations (the four variants related exactly within u), reviewer_agreement, identity, display_name_clashes, overlap (zero overlap with batchA-bank, batchB, batchC and the pending releases), labels, d0_disclosure, laporta_p1, release_table, dashboard_moves, catalogue, public_inputs, privacy (sha256-matched banned words and path roots, no banned literal in verify.py itself), readme. It then runs negative controls, each of which must make exactly its stated checks fail. Measured values are in `results.json`; the run regenerates it byte-identically.

**Redaction rule:** the at-sign of the master-row route is written ` at `; an account tag in a producer count key is renamed; private directories, remote-execution details, job names and account tags are not shipped; producer texts are replaced by steward summaries.
