# g g n_l⁰ one-loop products stage 3, batches A and A2 (84 + 24)

Per-graph values of 108 two-loop graphs of g g → t t̄ H with no light-quark loop (n_l⁰). Each graph's two loops sit on the open top line, one after the other, so the graph is built from two one-loop factors. Batch A has 84 graphs without a box factor; batch A2 has 24 graphs with one box factor (T31–T38, T53–T56). Both events are those of the stage-2 package: the archived 500 GeV point (m_t = 173.3 GeV) and the 1 TeV point (m_t = 175 GeV).

**Batch A3 (16 graphs) is withheld; this package holds no A3 value, neither the producer's nor the reviewer's.** Batch B (78 graphs) is not part of this release.

```bash
python3 -B -I benchmarks/gg-nl0-one-loop-products-stage3-batchA-A2/verify.py     # 14 checks, 9 negative controls, a few seconds
```

It needs Python 3.8+ and nothing else. It reads this directory and one public file of the repository (the stage-2 events, pinned by sha256). Exit code 0 means every check passed, every negative control failed as required, and `results.json` was regenerated identically.

## Read this first

1. **Building blocks, not physics.** Each value is f_G = Σ over the 16 helicities and the SU(3) colours (summed, not averaged) of B* M_G, in GeV⁻², for one bare two-loop graph G: 't Hooft–Veltman, D = 4 − 2ε, Feynman gauge with ghosts, g_s = |g_Htt| = 1, no renormalisation, no IR subtraction. A single graph is not gauge invariant. Orders ε⁻⁴…ε¹; μ² = m_t² (`mt`) and 1 GeV² (`1`); polarisation references opposite beam (`helicity`) and top momentum (`helicity_ref_top`); measure `raw` = (i/16π²)(μ²)^ε dᴰk/(iπ^(D/2)) per loop, `exp` = exp(2γ_E ε) × raw. The 1 TeV point uses m_t = 175 GeV, not 173.3.
2. **Central values are the producer's route A** (the public engine route at production quadrature). They are read unchanged from the producer's two release values files, which ship byte-exact (gzip) in `fixtures/producer-frozen/out/release/`. Their sha256 equal the ones cited by the producer's batch-A and batch-A2 records, and the verifier checks this.
3. **u is a route-agreement uncertainty, not a rigorous bound.** Batch A: u = max(2 a_A, ε_ind × max|f_G|), with a_A route A's internal allowance and ε_ind the largest relative route-A/route-B difference of the graph and event. Batch A2: u = max(|A − B|, a_A, a_B). u is a complex modulus per value. |A − B| ≤ u holds by construction, so u cannot fail against route B.
4. **Labels.** 56 of the 108 graphs carry labels (status `release with label`, dashboard `complete-with-label`):
   - **two-route-only at eps^0, eps^1** (40 batch-A graphs): at graph orders ε⁰, ε¹ the value rests on the producer's routes A and B only, and both use the producer's numerator and assembly. The NinjaRS library check (D1) covers graph orders ≤ ε⁻¹.
   - **producer criterion D3 missed its threshold at 1 TeV** (D2721, D2766; factor T44): the shared q q̄ block check missed at 1 TeV, ε⁰ (1.1×) and ε¹ (1.9×). The residual is the producer's route-A quadrature at 1 TeV and is inside u; criterion C passes.
   - **u inflated by route-B box non-convergence** (14 A2 graph/event pairs, exactly those with max|A − B| / max|f_G| > 1e-9, up to 9.7 × 10⁻³). Route B's box integrals did not converge; route A agrees with the NinjaRS box factors to ≤ 2 × 10⁻⁹ at factor ε⁰, and the producer's route-B scalar boxes miss the oneloopmaster library exactly where its tensor boxes missed NinjaRS. The producer's u is kept: the tighter u the review discussed was **not adopted**.
5. **Independence.** Routes A, B, P, B-sub and the NinjaRS check D1 all share the producer's numerator and assembly, so none of them can see an error common to those, such as an overall sign. The reviewer's own route is independent (own numerators, colour, Born and assembly). Its pre-registered sample, 10 A graphs and 7 A2 graphs at both events, ships in `fixtures/independent-sample.json.gz` as a supplementary check, with the post-comparison change log. Every sampled entry agrees with the released value within T = max(3u, 3e_mine, 10⁻¹² G); the largest difference is 1.8 × 10⁻¹⁰ G (A) and 3.7 × 10⁻⁹ G (A2), G being the block maximum. **Only these 17 graphs are checked in sign**; for the other 91, no check here could see an overall sign. The review addendum (below) adds 11 more graphs with independent values.

## Withheld: batch A3

D2903, D2907, D2999, D3005, D3020, D3040, D3045, D3059, D3167, D3171, D3263, D3269, D3284, D3304, D3309, D3323 (16 graphs with a factor T19–T22, the [gtg] three-gluon vertex on an external gluon between two massless loop gluons).

The review found that 8 of the 16 have the wrong overall sign in the producer's values: the reviewer's value is minus the producer's at every order, block and component, with magnitudes agreeing to ≤ 3 × 10⁻⁹. The flip follows the orientation of the [gtg] vertex in the producer's route. No A or A2 factor has a [gtg] vertex, and every sampled A and A2 graph agrees in sign. All 16 stay withheld until the producer locates the cause and re-releases them; they stay `not_started` on the dashboard.

**Update (2026-12-11):** the producer located the cause (a private factor-reuse key blind to the [gtg] leg parity; the public `routes.py` is unaffected) and re-issued the 16 graphs. They are released, after an independent review, in [`../gg-nl0-one-loop-products-stage3-batchA3v2`](../gg-nl0-one-loop-products-stage3-batchA3v2/README.md). This package is unchanged and still holds no A3 value.

## Independent review

By **Claude Opus 5.5 (independent account), fresh context** (record sha256 fa52e8ce…, written 2026-12-11T03:13:57Z). Pre-registered (PREREG.md, sample and grids pinned in `fixtures/independent-sample.json.gz`), with seed and grids fixed before the comparison.

| Item | Verdict |
| --- | --- |
| C1 inventory | PASS: A 84, A2 24, A3 16, B 78, disjoint |
| C2 own values | PASS for A (10 graphs) and A2 (7 graphs); FAIL for A3 (sign, above) |
| C3 u honest | PASS for A and A2 (every sampled entry within u + e_mine) |
| C4 producer controls | PASS with limitation F4: no control tests an overall sign |
| C5 limits | PASS with finding F2 (files changed after the records) |
| C6 relations | PASS: exp = exp(2γ_E ε) × raw, μ scaling, Born calibration |

Release table (binding): A 42 release, 42 release with label; A2 10 release, 14 release with label; A3 16 withheld.

## Review addendum (2026-12-11)

[`review/addendum-20261211/`](review/addendum-20261211/index.json) publishes two later records by the same reviewer (items 1 and 2) and, added later the same day, a record by a second reviewer (item 3). For items 1 and 2 the reviewer line is **Claude Opus 5.5 (independent account)**, and both records state that they were **not written in a fresh context**: the session also wrote the stage-3 review. A3 stays withheld, and the addendum holds no A3 value from any source.

**1. Factor coverage of 30 released graphs** (record sha256 183d121f…). Thirty A and A2 graphs each contain one one-loop factor (T18, T24–T26, T31, T33, T35–T38, T54) that had no independent value. The reviewer pre-registered a selection rule before computing anything: one graph per factor, so 11 graphs; prefer a graph whose other factor already has an own-engine value; break ties on the lowest id. It then computed those 11 graphs with its own engine at both events.
- `factor-coverage/SELECTION.redacted.md`: the selection rule. The original's sha256 is 21548ae5…, the hash the record cites; the shipped copy has the account name and private directories redacted.
- `factor-coverage/selection.json`: the selection file, byte-exact (sha256 1d360730…).
- `factor-coverage/values/<event>/<graph>.json`: the reviewer's own values of the 11 chosen graphs (D4926, D4929, D4931, D4953, D4954, D4976, D4982, D5083, D5158, D5171, D5233), byte-exact, with e_mine.
- `factor-coverage/extract.json`: the record's whole body, with the per-graph coverage table for the 30 graphs, redacted.

All 11 pass the stage-3 rule at both events (T = max(3u, 3e_mine, 10⁻¹² G)), and the verifier recomputes the comparison from the shipped files. All 30 graphs are factor-covered. **T05**, the other factor of D5439, D5443 and D5511, is covered by D3269 (T05 × T21). D3269 is in the stage-3 review's pre-registered A3 sample (seed 20261214) and passes C2 at both events. The coverage record itself says T05 rests on the coordinator's brief and is not verified there. D3269 is an A3 graph and stays withheld.

**2. Sign audit of every public graph with a [gtg]-type ggg vertex** (record sha256 4580b8e2…; `sign-audit/extract.json`). Of the 124 graphs in scope, 109 agree in sign, **0 are flipped** and 15 are not checked, with a reason per graph in the per-graph public table. The extract also carries the 6 exact zeros and the 36 graphs outside the definition. Localisation: the public `routes.py` is orientation-invariant, because the ggg Lorentz vertex and f^abc take their legs in the same order, so V·f does not change under a permutation of the legs. The A3 flip came from the producer's private factor-reuse key. That key sorted the ggg attachments, so the factor of the first graph per key was reused with the colour of the current graph, giving −1 when the [gtg] leg parities differ. This rule predicts the 16 A3 outcomes 16/16. No per-graph A3 entry is shipped.

**3. Sign audit of the 15 graphs not checked in item 2** (record sha256 218bb6c5…; `sign-audit-15/extract.json`). Reviewer: **Claude Opus 5.5, fresh context, independent account**, a different reviewer from items 1 and 2. Its own route (light one-loop subgraph × bridge gluon × open-top current with the [gtg] vertex; overall sign fixed by its own Born Ward identity) recomputed the 15 graphs item 2 could not check: the 9 gg n_l⁰ stage-2 graphs D0092–D0097, D0543, D0557, D0571 and the 6 q q̄ n_l⁰ graphs D145, D152, D159, D241, D251, D261. **All 15 agree in sign, 0 are flipped.** With item 2, **all 124 public one-loop-product graphs are now independently sign-checked**: 109 in record 4580b8e2 and 15 in record 218bb6c5, 0 flipped.
- Magnitudes, with the reviewer's pre-registered n = 72 remedy pair: the 6 q q̄ graphs agree **within the released u** (max d/u 0.00068–0.88).
- The 9 gg stage-2 graphs agree to ≤ 9.3e-9 of the series scale (about 1e-8 relative). That is the reviewer's precision, and it is **13–73×** the released u: the magnitude is confirmed at the reviewer's precision, **not at u**. The sign verdict does not depend on this (σ = 1 within 4.8e-6 in every series; a flip gives −1).
- The record also discloses a colour bug in the reviewer's own code, found by its relabelling control and fixed before any comparison, and a pre-registered diagnostic graph (D034) that its route cannot handle; neither touches the 15.
- **No value changes.** The extract keeps the whole record.

**Extract and redaction rules.** Each extract states its rule and the full record's sha256. The coverage and sign-audit-15 extracts keep the whole record body. The first sign-audit extract keeps a fixed field selection. In all three, every string passes through a fixed redaction: private paths and worker directories become placeholders, and account labels become roles ("the producer", "the reviewer"). The verifier's `review_addendum` check compares every addendum file with the sha256 in `index.json`, and the negative controls `alter_one_addendum_byte` and `flip_one_sign_audit_15_result` must fail it.

## Flags

- **D3 at 1 TeV**: D2721 and D2766 (label above).
- **Route P, T21 at 1 TeV**: the producer's route P missed its scalar calibration for the collinear factor T21 at 1 TeV (2.9 × 10⁻¹⁰). T21 is an A3 factor and route P serves A3 only, so this is **A3-only** and touches no released graph.
- **Lock breach, corrected**: the batch-A record self-reported taking the Symbolica lock in one 7.7 s diagnostic library call. Its supplement corrected this: the wrapper takes the lock only when no licence is configured, and one was, so the lock was not taken. The breach that stands is that a Symbolica-linked program ran before the required present/absent check. That run's values were set aside and support nothing; every later library call was gated by the present/absent check. The review confirms this from file evidence.
- Also disclosed in `fixtures/disclosures.json`: route A's B2 self-energy calibration miss (8.1 × 10⁻¹⁰ against 10⁻¹⁰), the A2 controls that could not fail where u is inflated, the A0/B0 ε¹ library check not done, and the scope of controls N1 and N6.

## Provenance (review finding F2)

The producer changed 8 of the 187 files cited by its four records after writing them (2026-12-11, 02:32–02:59Z, during later batch-B work): `logs/EVENTS.log`, `logs/costs.jsonl`, `out/L/summary-archived-L.json`, `src/a3_prep.py`, `src/make_batch.py`, `src/olm_call.py`, `src/rb3_run.py`, `srcA/ra3_run.py`. The two release values files are unchanged. The producer will write an erratum; this release does not wait for it.

- **Frozen copies** ship only for cited files whose current sha256 equals every citation: 77 files in `fixtures/producer-frozen/` (gzip; the verifier checks each decompressed file against the cited sha256). These include both release values files. Of the other unchanged files, 93 contain A3 data or names and 9 contain private paths; byte-exact copies of those are kept privately by the release steward, not shipped.
- **Re-issued hash list**: `fixtures/disclosures.json` → `provenance_F2.files` lists, for every one of the 187 cited files, the sha256 each record cites, the current sha256 and the frozen-copy status.
- **Reviewer statement** (quoted there): the cited files changed after the records; the release values files are unchanged; no build script reads the set-aside breach run, central values never use the library results, and no released value depends on the breach run. The changed files are code, logs and the archived-event library summary (support for check D1, never central).

## Graphs

Stable ids, cells and labels are in `fixtures/release-table.json`. All 108 graphs are g g n_l⁰ (cell `gg-two_loop_born-0`) and were `not_started` on the dashboard before this release.

| Graph | Batch | Factors | Status | Labels | Own-route sample |
| --- | --- | --- | --- | --- | --- |
| D1229 | A | T03 × T40 | release | — |  |
| D1233 | A | T39 × T04 | release | — | yes |
| D1263 | A | T01 × T40 | release | — |  |
| D1278 | A | T39 × T02 | release | — |  |
| D2707 | A | T43 × T04 | release | — |  |
| D2721 | A | T03 × T44 | release with label | D3 missed at 1 TeV (T44) |  |
| D2728 | A | T03 × T01 | release | — |  |
| D2739 | A | T02 × T04 | release | — |  |
| D2766 | A | T01 × T44 | release with label | D3 missed at 1 TeV (T44) |  |
| D2781 | A | T01 × T01 | release | — |  |
| D2785 | A | T43 × T02 | release | — | yes |
| D2801 | A | T02 × T02 | release | — |  |
| D4942 | A | T15 × T04 | release with label | two-route-only at ε⁰, ε¹ |  |
| D4947 | A | T15 × T14 | release with label | two-route-only at ε⁰, ε¹ |  |
| D4967 | A | T13 × T04 | release with label | two-route-only at ε⁰, ε¹ |  |
| D4972 | A | T13 × T16 | release | — | yes |
| D4992 | A | T03 × T14 | release | — | yes |
| D4998 | A | T03 × T16 | release with label | two-route-only at ε⁰, ε¹ |  |
| D5028 | A | T05 × T14 | release with label | two-route-only at ε⁰, ε¹ |  |
| D5030 | A | T02 × T04 | release | — |  |
| D5083 | A | T24 × T04 | release with label | two-route-only at ε⁰, ε¹ |  |
| D5095 | A | T17 × T14 | release with label | two-route-only at ε⁰, ε¹ |  |
| D5101 | A | T07 × T16 | release with label | two-route-only at ε⁰, ε¹ |  |
| D5103 | A | T02 × T04 | release | — |  |
| D5158 | A | T26 × T04 | release with label | two-route-only at ε⁰, ε¹ |  |
| D5171 | A | T18 × T16 | release with label | two-route-only at ε⁰, ε¹ |  |
| D5175 | A | T07 × T16 | release with label | two-route-only at ε⁰, ε¹ |  |
| D5177 | A | T05 × T14 | release with label | two-route-only at ε⁰, ε¹ |  |
| D5233 | A | T25 × T14 | release with label | two-route-only at ε⁰, ε¹ |  |
| D5245 | A | T23 × T16 | release with label | two-route-only at ε⁰, ε¹ |  |
| D5252 | A | T06 × T04 | release | — | yes |
| D5265 | A | T01 × T14 | release | — | yes |
| D5275 | A | T08 × T04 | release | — |  |
| D5287 | A | T01 × T16 | release with label | two-route-only at ε⁰, ε¹ |  |
| D5299 | A | T08 × T14 | release with label | two-route-only at ε⁰, ε¹ |  |
| D5311 | A | T06 × T16 | release with label | two-route-only at ε⁰, ε¹ |  |
| D5320 | A | T13 × T06 | release with label | two-route-only at ε⁰, ε¹ |  |
| D5323 | A | T03 × T01 | release | — |  |
| D5351 | A | T03 × T23 | release | — | yes |
| D5363 | A | T18 × T07 | release with label | two-route-only at ε⁰, ε¹ |  |
| D5376 | A | T13 × T18 | release with label | two-route-only at ε⁰, ε¹ |  |
| D5391 | A | T23 × T07 | release with label | two-route-only at ε⁰, ε¹ |  |
| D5392 | A | T07 × T07 | release | — |  |
| D5393 | A | T06 × T06 | release | — | yes |
| D5398 | A | T07 × T07 | release | — |  |
| D5399 | A | T01 × T01 | release | — |  |
| D5414 | A | T13 × T07 | release with label | two-route-only at ε⁰, ε¹ |  |
| D5416 | A | T01 × T23 | release with label | two-route-only at ε⁰, ε¹ |  |
| D5428 | A | T03 × T07 | release | — |  |
| D5430 | A | T01 × T07 | release | — |  |
| D5431 | A | T06 × T07 | release | — |  |
| D5432 | A | T06 × T18 | release with label | two-route-only at ε⁰, ε¹ |  |
| D5438 | A | T15 × T08 | release with label | two-route-only at ε⁰, ε¹ |  |
| D5442 | A | T03 × T01 | release | — |  |
| D5471 | A | T03 × T25 | release with label | two-route-only at ε⁰, ε¹ |  |
| D5482 | A | T17 × T05 | release with label | two-route-only at ε⁰, ε¹ |  |
| D5498 | A | T15 × T17 | release | — | yes |
| D5511 | A | T25 × T05 | release with label | two-route-only at ε⁰, ε¹ |  |
| D5512 | A | T08 × T08 | release | — |  |
| D5513 | A | T05 × T05 | release | — |  |
| D5518 | A | T05 × T05 | release | — |  |
| D5519 | A | T01 × T01 | release | — |  |
| D5535 | A | T15 × T05 | release with label | two-route-only at ε⁰, ε¹ |  |
| D5537 | A | T01 × T25 | release with label | two-route-only at ε⁰, ε¹ |  |
| D5546 | A | T03 × T05 | release | — |  |
| D5549 | A | T08 × T05 | release | — |  |
| D5550 | A | T01 × T05 | release | — |  |
| D5551 | A | T08 × T17 | release with label | two-route-only at ε⁰, ε¹ |  |
| D5558 | A | T15 × T08 | release with label | two-route-only at ε⁰, ε¹ |  |
| D5561 | A | T13 × T06 | release | — | yes |
| D5592 | A | T13 × T26 | release with label | two-route-only at ε⁰, ε¹ |  |
| D5602 | A | T24 × T02 | release with label | two-route-only at ε⁰, ε¹ |  |
| D5618 | A | T15 × T24 | release with label | two-route-only at ε⁰, ε¹ |  |
| D5631 | A | T26 × T02 | release with label | two-route-only at ε⁰, ε¹ |  |
| D5632 | A | T08 × T08 | release | — |  |
| D5633 | A | T02 × T02 | release | — |  |
| D5638 | A | T02 × T02 | release | — |  |
| D5639 | A | T06 × T06 | release | — |  |
| D5655 | A | T15 × T02 | release with label | two-route-only at ε⁰, ε¹ |  |
| D5657 | A | T06 × T26 | release with label | two-route-only at ε⁰, ε¹ |  |
| D5667 | A | T13 × T02 | release with label | two-route-only at ε⁰, ε¹ |  |
| D5669 | A | T08 × T02 | release | — |  |
| D5670 | A | T06 × T02 | release | — |  |
| D5671 | A | T08 × T24 | release with label | two-route-only at ε⁰, ε¹ |  |
| D4925 | A2 | T15 × T34 | release | — |  |
| D4926 | A2 | T36 × T14 | release with label | archived: u inflated by route-B box non-convergence (1.45e-06) |  |
| D4929 | A2 | T15 × T33 | release with label | 1TeV: u inflated by route-B box non-convergence (1.13e-04) |  |
| D4931 | A2 | T54 × T04 | release with label | archived: u inflated by route-B box non-convergence (1.17e-07) |  |
| D4950 | A2 | T32 × T16 | release with label | 1TeV: u inflated by route-B box non-convergence (2.34e-03) | yes |
| D4953 | A2 | T13 × T38 | release | — |  |
| D4954 | A2 | T13 × T37 | release | — |  |
| D4957 | A2 | T53 × T04 | release with label | 1TeV: u inflated by route-B box non-convergence (1.18e-04) | yes |
| D4976 | A2 | T31 × T16 | release | — |  |
| D4978 | A2 | T03 × T56 | release with label | 1TeV: u inflated by route-B box non-convergence (1.16e-03) | yes |
| D4981 | A2 | T03 × T55 | release with label | archived: u inflated by route-B box non-convergence (7.78e-03) | yes |
| D4982 | A2 | T35 × T14 | release | — |  |
| D5026 | A2 | T08 × T34 | release | — | yes |
| D5029 | A2 | T08 × T33 | release with label | 1TeV: u inflated by route-B box non-convergence (4.97e-05) |  |
| D5102 | A2 | T06 × T38 | release | — |  |
| D5104 | A2 | T06 × T37 | release | — |  |
| D5176 | A2 | T01 × T56 | release with label | 1TeV: u inflated by route-B box non-convergence (3.61e-04) |  |
| D5179 | A2 | T01 × T55 | release with label | archived: u inflated by route-B box non-convergence (9.72e-03) | yes |
| D5318 | A2 | T32 × T07 | release with label | 1TeV: u inflated by route-B box non-convergence (1.46e-03) | yes |
| D5321 | A2 | T31 × T07 | release | — |  |
| D5439 | A2 | T36 × T05 | release with label | archived: u inflated by route-B box non-convergence (6.06e-08) |  |
| D5443 | A2 | T35 × T05 | release | — |  |
| D5560 | A2 | T54 × T02 | release with label | archived: u inflated by route-B box non-convergence (1.11e-07) |  |
| D5563 | A2 | T53 × T02 | release with label | 1TeV: u inflated by route-B box non-convergence (2.14e-04) |  |

## Files

| File | Content |
| --- | --- |
| `fixtures/producer-frozen/out/release/batchA-values.json.gz` | the producer's batch-A release values file, byte-exact: per graph and event, 8 blocks × ε⁻⁴…ε¹, value, u, a_A, a_B, abs_A_minus_B, ε_ind, max|f_G|, support per factor |
| `fixtures/producer-frozen/out/release/batchA2-values.json.gz` | the same for batch A2 |
| `fixtures/producer-frozen/...` | the other frozen producer files (code, route outputs, comparisons), byte-exact |
| `fixtures/release-table.json` | 108 graphs: stable id, cell, batch, factors, status, labels, dashboard status; the 16 withheld A3 names |
| `fixtures/independent-sample.json.gz` | the reviewer's own values for its 17 sampled A/A2 graphs (supplementary check), pre-registration hashes, post-comparison change log |
| `fixtures/disclosures.json` | independence statement, flags, F2 hash list, protocol hashes |
| `fixtures/review.json` | extract of the independent review: findings, verdicts, release-table counts, must-ship list |
| `costs.json` | producer and review costs (CPU-h, from rusage) |
| `catalogue-entry.json` | source rows for the dashboard steward |
| `verify.py`, `results.json` | standard-library verifier and its regenerated output |
| `review/addendum-20261211/` | review addendum: factor coverage of 30 graphs (selection rule and file, 11 graphs' independent values, extract), the [gtg] sign audit (extract) and the sign audit of its 15 unchecked graphs (extract); `index.json` lists every file's sha256 |
| `MANIFEST.sha256` | sha256 of every package file except `results.json` |
