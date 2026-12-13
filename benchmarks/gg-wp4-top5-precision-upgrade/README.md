# gg WP4 top-5 cross-line hosts: precision upgrade of 15 already-public graphs (500 GeV & 1 TeV)

Two-loop g g -> t tbar H graphs of the WP4 cross-line bubble class: a massless one-loop self-energy (light-quark, ghost, or gluon loop) inserted on a gluon propagator crossing between top-line and external-gluon lines. Five hosts, **D0470, D0472, D0463, D0458, D0478**, each with its three bubble flavours: **15 graphs (`9` `release`, `6` `release-with-label`, `0` `withhold`)**, covering **both** `archived` (`sqrt(s) = 500 GeV`, `m_t = 173.3 GeV`) and `authors1tev` (`sqrt(s) = 1000 GeV`, `m_t = 175.0 GeV`) benchmark events (`1,800` total entries).

- **Zero new graph count:** All **15** graphs (**5** `gg n_l^1` hosts in `gg-two_loop_born-1` + **10** `gg n_l^0` ghost/gluon partners in `gg-two_loop_born-0`) are already public and `complete` at base commit `ec37562e311b95f7e08ac25a3d695138a8f4aaf5` inside `benchmarks/gg-crossline-bubbles-wp4/`. This release adds **0 new graphs** and leaves the public graph count unchanged at **2,188/4,482**. Nothing in `dashboard/` is changed by this package.
- **Strict precision & two-route upgrade:** Every entry (`1,800/1,800`) achieves `U/M_part <= 7.07e-11` (`max U/M_chart = 5.11e-11`, beating both the `1e-9` gate and `1e-10` stretch target with `0` misses). Hosts **D0470**, **D0478**, and **D0463** (and their 6 ghost/gluon partners) are upgraded from prior `single-route` production to certified **two-route** evaluation. In particular, **D0470** tightens **`2.36e8x`** (`archived`: `1.30e-3 -> 5.51e-12`) and **`2.81e7x`** (`authors1tev`: `1.30e-3 -> 4.63e-11`), matching independent `route_C` to `2.12e-14` (`archived`) and `5.10e-14` (`authors1tev`) of `M_raw` (independent review vs `route_C`: `<= 3.91e-14` across all 10 light-quark host-events).
- **Cross-model verification:** Produced by **Gemini 4 Neon** (`ALL-PASS`, G1-G5 & NC1-NC4) and independently cross-model reviewed from scratch by **Claude Opus 5.5** (`PASS-WITH-FINDINGS`, `0` withheld): `max |S - P|/M_chart = 2.27e-11`, `0/1,800` over `1e-9`, `0/1,800` over `3 u_old` vs `benchmarks/gg-crossline-bubbles-wp4/` (worst `0.122 u_old`), `|S - route_C|/M_raw <= 3.91e-14`, `26/26` masters confirmed, `4/4` negative controls loud.

Every graph is keyed by **`(stable_id, cell)`**. `stable_id` is the dashboard `graph_id`. Match by `(stable_id, cell)`, never by display name alone.

## Failed or unmet first (disclosures & open items)

- **Gates / negative controls / targets failed:** None (`0` gates failed, `0` negative controls failed, `0` target misses, `0` graphs withheld).
- **F2 — D0458-family structural zero (`D0458, D0348, D0826`, `release-with-label`):** The longitudinal part is a structural zero; its previously published value is `0`. Producer numerical residues reach up to `3.95e-13 * M_chart` (`D0348`), `2.20e-13 * M_chart` (`D0458`), and `2.61e-13 * M_chart` (`D0826`), while independent reviewer residues reach up to `8.79e-14 * M_chart` (`D0348`), `4.90e-14 * M_chart` (`D0458`), and `5.87e-14 * M_chart` (`D0826`) — explicitly correcting the producer milestone's `~1e-16 * M_chart` statement. `graph = metric` to that round-off level.
- **F3 — Uncertainty floor (`D0463, D0343, D0820` and `D0458, D0348, D0826`, `release-with-label`):** `214/1,800` entries have `|S - P| > 3*u_P + 3*u_S`, all with `|S - P| < 5e-13 * M_chart` (`<= 6.0e-14 * M_chart` on the `D0463` family, plus `D0458`-family structural-zero longitudinal residues). Below `~1e-13 * M_chart`, per-entry `u_abs` is not a strict bound; use `max(u_abs, 1e-13 * M_chart)` for pulls. No impact on the `1e-9` gate.
- **F4 — Post-hoc quadrature refinement disclosure:** Initial pre-registered quadrature settings (Route 1 `n=128,256`; Route 2 `h=0.05,0.035`) passed all 1,800 published-consistency and chart-transport checks, but gave `U/M` up to `1.89e-6` (`D0478 authors1tev`) and `2.55e-7` (`D0470 authors1tev`). Raising quadrature to Route 1 `n=384,512` (`n=512,640` on `D0470/D0478 authors1tev`) and Route 2 `h=0.030,0.020` brought `1,800/1,800` entries `<= 7.07e-11`. Refinement moved `23/1,800` entries by `> 1e-9 * M_chart` (max `3.23e-9 * M_chart`, max move/quoted_u `0.384`); independent review confirms the refined values (`<= 2.27e-11 * M_chart`) and not the initial ones (up to `3.25e-9 * M_chart`).
- **F1 & F5 — Independent reviewer process disclosures:**
  - *F1:* Reviewer v1 assembly had a series-truncation bug (unpadded 2-term rational factors) discovered at v1 blind comparison and fixed by zero-padding only; the v2 blind hash was written after v1 comparison was seen. Producer-independent anchors confirm v2 (`route_C` max `3.91e-14 * M_raw` on all 10 light-quark host-events and `0/1,800 > 3 u_old` against published WP4 values).
  - *F5:* Reviewer `Im F <= 0` check had `0` material violations (`Im F > 1e-12 * max|Y|`) over `8,316,536` nodes (`823` raw positive-sign f64 round-off nodes at `|Im F| <= 2e-65 * max|Y|` at simplex vertices).
- **Catani propagated uncertainty still above gate:** After this upgrade, `u_abs_441` at `eps^-2` remains `92.90x` gate (`mu^2 = 1`) and `25.92x` gate (`mu = m_t`), now led by `D0153` (`60.7%` / `52.5%`). The `eps^-4..-2` residuals pass the gate, but are not yet certified by propagated `u_abs_441`.
- **Open graphs:** `D0937 = D0939` remain open (never imputed).

## Graphs

| display name [cell] | stable_id | host | loop | route status | prior `u_quoted` | shipped `max U/M_chart` (500 GeV / 1 TeV) | max `U/M_part` | max `|d|/u_old` vs WP4 | review `max |S-P|/M_chart` | decision | labels |
|---|---|---|---|---|---|---|---|---|---|---|---|
| D0470 [gg-two_loop_born-1] | `30872083f34c6828beb1fb27902a3c65` | D0470 | light-quark loop | single -> two-route | 1.30e-03 | 5.51e-12 / 4.63e-11 | 4.63e-11 | 4.16e-07 | 2.27e-11 | `release` | none (`release`) |
| D0358 [gg-two_loop_born-0] | `7c273f04d77fe9f678e459f202677eef` | D0470 | ghost loop | single -> two-route | 1.30e-03 | 3.02e-12 / 1.45e-11 | 1.99e-11 | 4.16e-07 | 8.92e-12 | `release` | none (`release`) |
| D0842 [gg-two_loop_born-0] | `4b99dcfe35492e6c424276b995366485` | D0470 | gluon loop | single -> two-route | 1.27e-03 | 6.01e-12 / 4.74e-11 | 4.74e-11 | 4.14e-07 | 1.77e-11 | `release` | none (`release`) |
| D0472 [gg-two_loop_born-1] | `3636b36fbea51e086596992d0a202f91` | D0472 | light-quark loop | two-route | 2.57e-07 | 1.71e-12 / 3.07e-11 | 7.07e-11 | 1.67e-04 | 1.50e-12 | `release` | none (`release`) |
| D0356 [gg-two_loop_born-0] | `8b10c37f744caa5e2d57f3c4b3a4d33b` | D0472 | ghost loop | two-route | 3.92e-07 | 2.89e-12 / 5.11e-11 | 5.88e-11 | 1.43e-04 | 1.71e-12 | `release` | none (`release`) |
| D0840 [gg-two_loop_born-0] | `063030ad14b4c08cb6487393108eff39` | D0472 | gluon loop | two-route | 2.85e-07 | 1.62e-12 / 2.93e-11 | 6.60e-11 | 1.66e-04 | 1.43e-12 | `release` | none (`release`) |
| D0463 [gg-two_loop_born-1] | `02c28aba478f254210b8ed6a7dc07283` | D0463 | light-quark loop | single -> two-route | 8.48e-09 | 1.00e-12 / 2.63e-12 | 2.63e-12 | 1.21e-01 | 4.59e-14 | `release-with-label` | uncertainty floor (F3) |
| D0343 [gg-two_loop_born-0] | `0a7566118625d3c212abca66a4432127` | D0463 | ghost loop | single -> two-route | 3.68e-09 | 4.94e-13 / 6.64e-13 | 1.21e-12 | 1.22e-01 | 5.81e-14 | `release-with-label` | uncertainty floor (F3) |
| D0820 [gg-two_loop_born-0] | `c0da2f36dc8ebfda805fd710ac07da2b` | D0463 | gluon loop | single -> two-route | 1.07e-08 | 1.06e-12 / 3.38e-12 | 3.38e-12 | 1.21e-01 | 5.97e-14 | `release-with-label` | uncertainty floor (F3) |
| D0458 [gg-two_loop_born-1] | `37cb4bf764dd969676f89692e8d1173f` | D0458 | light-quark loop | two-route | 6.08e-09 | 1.68e-12 / 2.33e-12 | 2.33e-12 | 1.21e-01 | 1.11e-12 | `release-with-label` | structural zero (F2) + uncertainty floor (F3) |
| D0348 [gg-two_loop_born-0] | `0e529bc30201383003ad2a1ca155e2e9` | D0458 | ghost loop | two-route | 5.65e-09 | 1.66e-12 / 2.13e-12 | 2.13e-12 | 1.21e-01 | 1.66e-12 | `release-with-label` | structural zero (F2) + uncertainty floor (F3) |
| D0826 [gg-two_loop_born-0] | `f74a452a3f588f260cc15c6009085b97` | D0458 | gluon loop | two-route | 5.89e-09 | 1.66e-12 / 2.17e-12 | 2.17e-12 | 1.21e-01 | 1.20e-12 | `release-with-label` | structural zero (F2) + uncertainty floor (F3) |
| D0478 [gg-two_loop_born-1] | `2919c4ce6b2bc35ea0eceed80e92e9d3` | D0478 | light-quark loop | single -> two-route | 1.21e-08 | 4.29e-12 / 1.12e-11 | 1.12e-11 | 5.85e-03 | 3.69e-12 | `release` | none (`release`) |
| D0362 [gg-two_loop_born-0] | `7dee174b158b98f03880c38e7360a029` | D0478 | ghost loop | single -> two-route | 1.21e-08 | 2.17e-12 / 4.03e-12 | 6.95e-12 | 5.85e-03 | 2.66e-12 | `release` | none (`release`) |
| D0849 [gg-two_loop_born-0] | `d12a19b335069ff660c81e282d8065c7` | D0478 | gluon loop | single -> two-route | 1.59e-08 | 4.64e-12 / 1.43e-11 | 1.43e-11 | 4.30e-03 | 4.03e-12 | `release` | none (`release`) |

## Release classifications and verbatim reviewer labels

All reviewer release decisions from **Claude Opus 5.5** are honored verbatim in `results.json` (`labels` and `review_labels_verbatim`, SHA-256 pinned by `verify.py`):

- **`release` (`9` graphs, no extra labels):** `D0470, D0358, D0842, D0472, D0356, D0840, D0478, D0362, D0849`.
- **`release-with-label` (`6` graphs):**
  - **`D0458` family (`D0458, D0348, D0826`)** — carries BOTH:
    1. *Structural-zero label (F2):* `"longitudinal part is a structural zero: published as exactly 0; this release carries |longitudinal|/M_chart <= 4e-13 (producer) [independent review: <= 9e-14], i.e. f64 round-off, not ~1e-16 as stated by the producer; graph = metric to that level"`
    2. *Uncertainty-floor label (F3):* `"per-entry u_abs is not a strict bound below ~1e-13*M_chart: independent values differ from these by up to ~19x (3u_P+3u_S) at |S-P| <= 6e-14*M_chart; use max(u_abs, 1e-13*M_chart) for pulls"`
  - **`D0463` family (`D0463, D0343, D0820`)** — carries the *Uncertainty-floor label (F3)* verbatim above.
- **`withhold`:** `0`.

## Exact 441-graph Catani impact (`gg n_l^1`, archived 500 GeV)

Substituting these 5 upgraded `gg n_l^1` hosts on top of `origin/main` (base `ec37562e311b95f7e08ac25a3d695138a8f4aaf5`, which already includes `benchmarks/gg-wp5-8hosts-precision-upgrade/` at `50829e8cfbefb9c38607fa8bc431919eba27d6e9`) into the 441/443 `gg n_l^1` sum (`D0937` and `D0939` open, never imputed; gate `1.1008e-13 GeV^-2`):

| scale | order | `u_abs_441 / gate` before | `u_abs_441 / gate` after | reduction factor | `|res_441| / gate` after (Re / Im) |
|---|---|---|---|---|---|
| `mu^2 = 1 GeV^2` | `eps^-4` | `183,512x` | `16.02x` | `11,452x` | `1.69e-7 / 3.47e-7` |
| `mu^2 = 1 GeV^2` | `eps^-3` | `183,520x` | `24.22x` | `7,578.7x` | `2.19e-6 / 1.93e-5` |
| `mu^2 = 1 GeV^2` | `eps^-2` | `183,589x` | `92.90x` | `1,976.2x` | `0.00775 / 0.01846` |
| `mu = m_t` | `eps^-4` | `6,410x` | `3.433x` | `1,867.4x` | `1.45e-8 / 6.76e-7` |
| `mu = m_t` | `eps^-3` | `6,413x` | `6.665x` | `962.25x` | `3.80e-6 / 1.59e-5` |
| `mu = m_t` | `eps^-2` | `6,433x` | `25.92x` | `248.17x` | `0.00768 / 0.01886` |

- **Updated blind `D0937 + D0939` `eps^-1` prediction (`-residual_441`, `exp` chart):**
  - `mu^2 = 1 GeV^2`: `(+1.18625906664e-7, +3.50212610305e-7) ± 1.377e-10 GeV^-2` (`u_abs_441` reduced `147.70x`, `184,747x -> 1,250.8x` gate).
  - `mu = m_t`: `(+1.18625924174e-7, +3.50212567929e-7) ± 5.255e-11 GeV^-2` (`u_abs_441` reduced `14.42x`, `6,884x -> 477.3x` gate).
- **Remaining uncertainty:** `u_abs_441` remains above gate (`92.90x` at `mu^2 = 1`, `25.92x` at `mu = m_t` for `eps^-2`), now dominated by **D0153** (`60.7%` at `mu^2 = 1`, `52.5%` at `mu = m_t`). Independent review reproduces all Catani uncertainties and reduction factors to `<= 6.44e-12` relative.

## Values (`results.json`) and method

`results.json` is self-contained. Each of the 15 graph objects stores all 8 charts (`archived` and `authors1tev` x `mu2=1|raw`, `mu2=1|exp`, `mu=mt|raw`, `mu=mt|exp`) x 3 parts (`graph`, `metric`, `longitudinal`; `graph = metric + longitudinal`) x 5 Laurent orders (`eps^-4..eps^0`), with producer Route 1 `value`, independent Route 2 `route2_value`, per-order `u_abs = delta1(3*sigma1) + |R1 - R2|`, `U_abs`, `U_over_M_chart`, `U_over_M_mu21`, and independent cross-model reviewer `review_value` and `review_u_abs` (`1,800` entries total).

- **Producer (`Gemini 4 Neon`):** Exact 3-propagator 1-loop IBP reduction in `D = 6 - 2 eps` over finite fields with rational reconstruction and exact IBP-closure checks (`0/8,400` Q-check mismatches, `0/52,800` D-shift mismatches, `0/780` closure failures), mapped onto 26 unit-power `D = 6 - 2 eps` masters evaluated by two independent pure-Rust routes (Route 1: projective contour deformation; Route 2: stick-breaking iterated SD cube for triangles and cancellation-free real-axis tanh-sinh for bubbles; `max |R1 - R2|/|R| = 1.14e-14`), plus exact ghost/gluon bubble-ratio series `rho_g(eps)`, `rho_L(eps)`.
- **Independent review (`Claude Opus 5.5`):** Fresh-context end-to-end verification from `gg_crossline` (`a2668428`) + own D-dim Clifford evaluator, own exact BigRational Laporta reduction + Thiele reconstruction, own projective-deformation nested tanh-sinh / real-axis bubble / on-shell closed-form master evaluators, and own pure-Rust assembly; zero producer code executed.

## Verify

```
PYTHONDONTWRITEBYTECODE=1 python3 -B verify.py
```

Standard library only, no network, writes nothing. Runs **18 checks** (manifest, input pins, 15-graph inventory & zero new count, per-graph value digests, structure of 1,800 finite entries, `graph = metric + longitudinal` & structural zeros including F2, exact `raw <-> exp` and `mu2=1 <-> mu=mt` chart transport for both events, exact ghost/gluon partner relations, internal two-route consistency, G4 vs prior `benchmarks/gg-crossline-bubbles-wp4` when present, `route_C` core nominal comparison when present, independent review agreement `<= 1e-9`, precision targets & D0470 tightening, verbatim reviewer labels & `failed_or_unmet_first`, exact 441-graph Catani impact & non-overclaim flags, review summary, SHA-256 digest privacy scan, and README completeness) plus **22 in-memory negative controls** that must each fail their exact stated checks. Exit status `0` means `PASS`.

## Inputs (pinned by sha256)

- Producer milestone (`Gemini 4 Neon`): file `2684b5d65b7cfad397e7c39d9036ab9445b617be161fe4afd22aae7acb97bc9b`, canonical content `5caca9651cf414fac07ade70b793d22fb5e591ff9f8a02dc9b17bacc15d5e86e`
- Producer results: file `bb740051d3d659246a44bcf1ff7c5651997d6a6c66a44ba41d0f1617da03063d`
- Independent cross-model review (`Claude Opus 5.5`): file `bc12034efdec8060147eccb0c5f4ec7cf14e05f58afe7f713295442ba3040700`, canonical content `49334cdc9ac1f8a0b927072a2cf9aa50df48c332b5c5b83c996f3fc1ecf809c3`, `own-values-v2` `b4d5d73f492dd781493be7844a9df022ab9b1d655e4ee066466e607ff9545e01`
- Prior public package at `ec37562e311b95f7e08ac25a3d695138a8f4aaf5`: `benchmarks/gg-crossline-bubbles-wp4` `MANIFEST.sha256` `6dd2cae20e7a847b565ddddb36a7ef7f1e36da499ab4d9d5a49ea1be42112cff`
