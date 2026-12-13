# Final 17 one-loop-products graphs: gg 9 and qqbar 8 (release with label)

Bare single-graph Born interferences of the **last 17 graphs** of the group `one-loop-products` (reducible two-loop graphs: products of two one-loop subgraphs joined by tree propagators or sharing one vertex), at two phase-space points (`archived500`, `authors1tev`), in 4 charts per gluon reference (mu = m_t or mu^2 = 1 GeV^2, raw or exp measure), orders eps^-4..eps^0 plus a separately labelled supplemental eps^1. Scheme: **'t Hooft-Veltman scheme**, D = 4 - 2 eps, Feynman gauge with ghosts, four-dimensional external tree gluons, bare (no counterterm).

- **gg** (cell `gg-two_loop_born-0`), 9 graphs: D1370, D1395, D1399, D1318, D1311, D1366, D1297, D1301 (new) and D3310 (partial -> complete). Closes gg one-loop-products at **297/297 = 100.0%**.
- **qqbar** (cell `qqbar-two_loop_born-0`), 8 graphs: D554, D561, D540, D544, D589, D604, D585, D600 (new). Closes qqbar one-loop-products at **129/129 = 100.0%**.
- Dispositions: **0 release, 17 release-with-label, 0 withheld** (16 new graphs + D3310 completed). Calibration controls D3120 (gg) and D652 (qqbar) are shipped for cross-checks and are not counted.

Credits: producer **Claude Opus 5.5** (numerical tables and the v2 allowance re-serialisation); independent cross-model reviewer **GPT 6.3 Astra** (fresh recomputation of every entry, v1 and v2 reviews; verdict: numerical pass, conditional release with corrected labels); release steward **Claude Opus 5.5** (this package).

## Dashboard move (applied by the next dashboard recount, not by this commit)

- `gg-two_loop_born-0`: 8 x `not_started -> complete` and D3310 `partial -> complete` (release with label): 1,437 -> 1,446 / 3,313.
- `qqbar-two_loop_born-0`: 8 x `not_started -> complete` (release with label): 328 -> 336 / 639.
- group `one-loop-products`: gg 288 + 9 = **297/297**, qqbar 121 + 8 = **129/129**; 409 -> 426 / 426 (100.0%).
- public two-loop coverage: **2,293 -> 2,310 / 4,482** (51.2% -> 51.5%); partial graphs 4 -> 3.

## Required release labels (verbatim from the independent v2 review)

1. Use 't Hooft-Veltman with four-dimensional external tree gluons, gg sum B*G without averaging or doubling, qqbar 2 sum B*G including external fermion ordering sign.
2. Keep events, reference choices, scales and measures distinct. Units GeV^-2. Use exact 1 TeV masses gg 3078632557772803/17592186044416 and qqbar 175.00000000000017 GeV.
3. Science orders eps^-4 through eps^0. Report eps^1 separately as supplemental.
4. V2 replaces V1 allowances only. Both component and modulus covered. Relative allowances use the block component maximum including eps^1.
5. D3310 completes partial coverage. At 1e-10 of block maximum, D3310 has 3 exceedances and D3120 has 10. Legacy allowances cover 80/80 and 96/96 respectively.

## Legacy-comparison disclosure (corrected, R4)

D3310 and D3120 differ from the published historical batch B2 values by more than 1e-10 of the block maximum in 3 and 10 entries respectively (independent comparison); the legacy allowances cover D3310 80/80 and D3120 96/96 compared entries (every compared entry lies inside the published legacy uncertainties), consistent with legacy precision. Central values here are unchanged.

The independent v2 review (R4) found that both V2 tables gave one shared count, 80/80, after naming two graphs; that count applies to D3310 only, while D3120 has 96/96. This package corrects that single metadata string in both channel tables. Nothing else changed: `verify.py` rebuilds both certified V2 tables byte for byte from `results.json`, so every central value (`value_30d`), `u_abs_35d`, `u_abs`, `rel_u`, `block_max_abs`, `leading_order` and `science_order` is identical to the certified tables.

## Conventions

- Quantity: signed [Re, Im] of the Born interference per eps order, in GeV^-2, g_s = |g_Htt| = 1. gg: sum over helicities and colours of B^* G, no averaging, no doubling (the convention of the published gg one-loop-products packages). qqbar: 2 sum over helicities and colours of B^* G with the published external-fermion-ordering sign.
- Events: `archived500` (500 GeV, m_t = 1733/10 GeV); `authors1tev` (1 TeV; m_t = 3078632557772803/17592186044416 GeV for gg and 175.00000000000017 GeV for qqbar, exactly as in the event fixtures of the prior packages).
- Measures, per loop: raw = (mu^2)^eps d^Dk/(i pi^(D/2)); exp = raw x exp(gamma_E eps). Charts: `mu|meas` (qqbar) or `mu|reference|meas` (gg), mu in (`mt`, `1`), gluon reference `helicity` or `helicity_ref_top` (gg only). Two-loop chart transport: exp = raw x exp(2 gamma_E eps); mu^2 = 1 equals mu = m_t times exp(-4 ln(m_t) eps).
- Allowance (v2): U = sqrt(2) a + h + t (two-route bound a, serialisation half-ULPs h of both printed components, storage half-ULP t), covering both max(|dRe|, |dIm|) and sqrt(dRe^2 + dIm^2); structural sub-leading orders satisfy u^2 >= Re^2 + Im^2 exactly. `u_abs_35d` is U rounded upward to 35 digits; `u_abs` is the binary64 printed so that Decimal(printed) >= exact binary64 >= `u_abs_35d`; `rel_u` covers `u_abs_35d` over the block component maximum (orders eps^-4..eps^1).
- Identify graphs only by `(stable_id, cell)`; display names are metadata. Bare single graphs: no gauge-invariant sum over graphs is formed or claimed.

## Files

- `results.json`: header, credits, dispositions, dashboard move, the 5 required labels, the corrected disclosure, legacy-comparison summary, provenance digests, and `channels.gg` / `channels.qqbar` with the certified tables (`schema`, `model`, `conventions`, `entries`) plus their pinned digests.
- `verify.py`: standard-library offline verifier with negative controls. `MANIFEST.sha256`.
- Provenance: certified gg table sha256 `eeb12b08adbae1cbbb63110a6888d5b2700018e79670c29b33a1c2d333054d12` (entries `968bc6cc54b471c3d75ef511c9e279f752ab15226b8299c7d815adf9fd7fcd62`), certified qqbar table `1a6e485a4df187fb9127865f4475fa83ab10c62a5f658e09a14dcc91deca42ff` (entries `f9e75c93b507ed30bfca06f01fe19be0fd407fdbb3c01feaa7fb945cdbe933f1`); producer v2 record `ec7f186ff520a3b37f2a2a5ca979cc7c4d8308a454cccdd13fd2eb1214840f32`, independent v2 review `13cdcedf9e6333151a50c25093acfd67c763e3c7af6ffb29c6822d80718a28c0`, independent v1 review `1d5ba9541cb14903173258cb9a9d10915397f29e3336f252f16b24155c261196` (content digests).

## What `verify.py` checks

    python3 -B verify.py                      # inside the repository: prior packages are auto-detected
    python3 -B verify.py --standalone         # package files only
    python3 -B verify.py --with-priors DIR    # DIR contains benchmarks/<prior packages>
    python3 -B verify.py --negative-controls  # tamper controls, each must exit nonzero

MANIFEST; the 17 targets and 2 calibration controls (keys, cells, blocks, orders, dispositions); byte-for-byte rebuild of both certified V2 tables; 30-digit central values, science-order flags and block maxima; Decimal(printed `u_abs`) >= Decimal.from_float(`u_abs`) >= Decimal(`u_abs_35d`) and `rel_u` for all 1,248 target + 144 calibration entries; the exact squared zero floor of the 240 structural sub-leading entries; exact raw -> exp and mu = m_t -> mu^2 = 1 transport of 2,784 components with summed propagated allowances (gamma_E from its own series); the 5 labels and the corrected disclosure in `results.json` and this file; the dashboard arithmetic; privacy. With the prior packages (`benchmarks/gg-nl0-one-loop-products-stage3-batchB2/`, `benchmarks/qqbar-nl0-one-loop-products-stage2/`, and the event fixtures of `benchmarks/gg-nl0-one-loop-products-stage2/` and `benchmarks/qqbar-nl0-one-loop-products38/`) it re-derives the legacy comparison (D3310 80 compared, 3 above 1e-10 of the block maximum, 0 outside the legacy allowances; D3120 96 / 10 / 0; D652 24 / 0 above 1e-10), the top masses and, inside the repository, the 17 dashboard rows. Negative controls: MANIFEST tamper, central-value shift, 1-ULP `u_abs` drop, chart-scale corruption, missing graph, bare scheme abbreviation, missing label, stale disclosure, zero-floor breach, injected local path, and (with priors) gg tables scaled by 2.

## The 17 graphs and the 2 calibration controls

Value column: `archived500`, chart `mt|helicity|raw` (gg) or `mt|raw` (qqbar), eps^0, Re (GeV^-2), shown as its binary64 projection (the 30-digit string is in `results.json`); `u_abs` of that entry.

| # | channel | name | stable_id | cell | change | status | value | u_abs |
|---|---|---|---|---|---|---|---|---|
| 1 | gg | D1370 | `1b287a1ce0ccd329a4b7d81911a874fa` | gg-two_loop_born-0 | new | release-with-label | -1.033828675050847e-05 | 5.525e-35 |
| 2 | gg | D1395 | `1e4909db7486b11dd8d76445a4b6df0a` | gg-two_loop_born-0 | new | release-with-label | -8.586645660972233e-06 | 1.030e-35 |
| 3 | gg | D1399 | `4d0772431ba6c7f379d7469750d53ebc` | gg-two_loop_born-0 | new | release-with-label | -1.074190930815183e-05 | 5.532e-35 |
| 4 | gg | D1318 | `52fb27964edde6559b9e529a905fd7b2` | gg-two_loop_born-0 | new | release-with-label | -5.442765087754988e-06 | 1.677e-35 |
| 5 | gg | D1311 | `8c53761f3fe0b6af91c204843e003c24` | gg-two_loop_born-0 | new | release-with-label | -3.292348224577050e-06 | 1.421e-35 |
| 6 | gg | D1366 | `8ef7a242f149ddabce4ac15048eb3088` | gg-two_loop_born-0 | new | release-with-label | -1.167309648149218e-05 | 5.557e-35 |
| 7 | gg | D1297 | `c1b2e4ec4a5b41f9870bb9b3cadbc14a` | gg-two_loop_born-0 | new | release-with-label | -4.753888632075997e-06 | 2.200e-35 |
| 8 | gg | D1301 | `efcc63b4e566a84f7b2ec45b27bf9308` | gg-two_loop_born-0 | new | release-with-label | -3.582035771615306e-06 | 1.632e-35 |
| 9 | gg | D3310 | `fb99198eae0b1c1c950854131f16ca85` | gg-two_loop_born-0 | partial to complete | release-with-label | 1.091568310600746e-06 | 5.823e-36 |
| cal | gg | D3120 | `80d868abb9edea4023020d19f0dfe2b9` | gg-two_loop_born-0 | calibration control | not counted | -5.416625303471829e-07 | 1.478e-35 |
| 10 | qqbar | D554 | `0f3d81c2411efa00994db24c1ff20593` | qqbar-two_loop_born-0 | new | release-with-label | 1.209577892522822e-05 | 6.023e-35 |
| 11 | qqbar | D561 | `2a4a2b357d46d3b68dd6ccf0bab17d91` | qqbar-two_loop_born-0 | new | release-with-label | 2.800909582841578e-06 | 1.149e-35 |
| 12 | qqbar | D540 | `2b7feaef06a6abd0cd5b6e78d729493b` | qqbar-two_loop_born-0 | new | release-with-label | 2.393711089589587e-06 | 1.084e-35 |
| 13 | qqbar | D544 | `57bb96a13768556a1a4af6dfeea02239` | qqbar-two_loop_born-0 | new | release-with-label | 8.721726888424326e-06 | 1.285e-35 |
| 14 | qqbar | D589 | `70917d1202b1437e1cfe63601d720635` | qqbar-two_loop_born-0 | new | release-with-label | 3.931989143345601e-06 | 1.014e-35 |
| 15 | qqbar | D604 | `aaf784699937f7609b30d7863522901f` | qqbar-two_loop_born-0 | new | release-with-label | 1.276588460636672e-06 | 1.003e-35 |
| 16 | qqbar | D585 | `ebccf184331d27fc93a2d5ce7d77bfa3` | qqbar-two_loop_born-0 | new | release-with-label | 1.652057262134489e-06 | 1.004e-35 |
| 17 | qqbar | D600 | `fa4a0d8112c4f79e59ac497f4080a6d5` | qqbar-two_loop_born-0 | new | release-with-label | 5.169694423042766e-06 | 1.014e-35 |
| cal | qqbar | D652 | `8d8605118930fa7b589a1886333e0c8e` | qqbar-two_loop_born-0 | calibration control | not counted | 4.115423514874429e-06 | 7.034e-36 |
