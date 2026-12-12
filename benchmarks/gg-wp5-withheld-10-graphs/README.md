# gg WP5 withheld graphs: 10 released with label (archived 500 GeV only)

Two-loop g g -> t tbar H graphs with a massless one-loop self-energy (bubble) inserted into a one-loop box host. 18 archived graphs that earlier WP5 releases had withheld were reviewed again by an independent review. Its binding release table (release 0, release-with-label 10, withhold 8) releases **10 graphs with label, at the archived event only**:

- **Set A**, family X4d7f8148ea (two-ggg class), hosts D0158, D0162, D0164, from the box batch-2 producer record (sha256 1084356e…): 9 graphs, 3 light-quark loops (n_l^1, `gg-two_loop_born-1`) and 6 ghost and gluon loops (n_l^0, `gg-two_loop_born-0`). Reviewer U/M <= 1.4e-5 under the preregistered u rule.
- **Set B**, family X9e7ebc6e72 (one-ggg class), host D0468, from the third-order producer record (sha256 20d97d73…): 1 graph, the light-quark loop D0468 (n_l^1). It carries the **reduced precision** label (reviewer U/M = 8.9e-4) and the producer's near-cancellation labels.

Every graph is keyed by **(stable_id, cell)**. `stable_id` is the dashboard graph_id, which equals the producer's and the reviewer's graph_id. Display names such as D0158 are not unique across cells: 4 of the released names also label other graphs in `gg-two_loop_born-0` (see "Display-name clashes"). Match by stable id and cell, never by name.

Event: `archived` = sqrt(s) = 500 GeV, m_t = 173.3 GeV. **Archived only** (every released graph carries the archived only label): no 1 TeV (authors1tev) graph-event is released. The binding release table covers the archived event only.

Binding review: `release_table.rows` of the independent review record, file sha256 d8bdb8f33a421e2e4c944a05fc58d89bd766cbda9e29093fac650ff1a629973b (canonical content sha256 bf42365d…, reproduced). The reviewer was a fresh-context review sub-agent with a new evaluator of its own. It used no producer code, producer kernel or prior-review code. Verdict: PARTIAL-CONFIRM. The Set A target was met. The Set B target (max U/M <= 1e-4) was **not** met.

## Released graphs

| display name [cell] | stable_id | set | host | loop | decision | producer max U/M | reviewer U/M (prereg rule) | dashboard move |
|---|---|---|---|---|---|---|---|---|
| D0158 [gg-two_loop_born-1] | `e4095d531a9803611b694e375fd0875a` | A | D0158 | light-quark loop | release-with-label | 9.0e-09 | 2.5e-06 | +1 `gg-two_loop_born-1` |
| D0266 [gg-two_loop_born-0] | `30d0ad5cf303c1ef18297703d1af4a24` | A | D0158 | ghost loop | release-with-label | 9.7e-09 | 3.4e-06 | +1 `gg-two_loop_born-0` |
| D0548 [gg-two_loop_born-0] | `312785467c6b98db5fbd7de294544214` | A | D0158 | gluon loop | release-with-label | 9.2e-09 | 2.6e-06 | +1 `gg-two_loop_born-0` |
| D0162 [gg-two_loop_born-1] | `bdbf8972446b7a2b3d0d7e9a8cc75b28` | A | D0162 | light-quark loop | release-with-label | 1.2e-08 | 7.7e-06 | +1 `gg-two_loop_born-1` |
| D0271 [gg-two_loop_born-0] | `06102cc44451e151d078a628278fd44e` | A | D0162 | ghost loop | release-with-label | 1.4e-08 | 1.39e-05 | +1 `gg-two_loop_born-0` |
| D0561 [gg-two_loop_born-0] | `e7056cb68f086a4d5d9a65c4faba1cae` | A | D0162 | gluon loop | release-with-label | 1.2e-08 | 8.7e-06 | +1 `gg-two_loop_born-0` |
| D0164 [gg-two_loop_born-1] | `d623400919fa96f1b270dd95f31cbb12` | A | D0164 | light-quark loop | release-with-label | 1.1e-08 | 2.4e-06 | +1 `gg-two_loop_born-1` |
| D0272 [gg-two_loop_born-0] | `6e56be5bf861a3672b220246ffd09d6c` | A | D0164 | ghost loop | release-with-label | 1.2e-08 | 3.4e-06 | +1 `gg-two_loop_born-0` |
| D0562 [gg-two_loop_born-0] | `d2ae05045e8edc833aded7a6db9d915c` | A | D0164 | gluon loop | release-with-label | 1.1e-08 | 2.6e-06 | +1 `gg-two_loop_born-0` |
| D0468 [gg-two_loop_born-1] | `2249c739942f42c0b2153f77e36b6a59` | B | D0468 | light-quark loop | release-with-label (reduced precision) | 8.4e-05 | 8.9e-4 | +1 `gg-two_loop_born-1` |

- **4** graphs in `gg-two_loop_born-1` (n_l^1: D0158, D0162, D0164, D0468) and **6** in `gg-two_loop_born-0` (n_l^0: D0266, D0548, D0271, D0561, D0272, D0562).
- For every one of the 10 graphs the review found all 60/60 entries PASS (4 charts x 3 parts x eps^-4..eps^0), signs confirmed, and a longitudinal eps^-3 that vanishes to round-off. Its anchor gate passed (D0156 for family A, D0487 for family B).
- The review's negative controls NC1 (sign flip), NC3 (wrong host) and NC4 (longitudinal dropped) bite on all 10. NC2 (ghost/gluon colour swap) bites on the 6 n_l^0 graphs. It cannot bite on the 4 light-quark-loop graphs, by construction.

## Values

`fixtures/release-values.json.gz` holds the producers' per-graph entries for the archived event, **numbers unchanged**. Only the directory name inside the D0468 `central_run` string is redacted. `fixtures/provenance.json` pins the sha256 of each canonical entry. Each entry holds:

- values for 4 charts (mu2=1|exp, mu2=1|raw, mu=mt|exp, mu=mt|raw) x 3 parts (graph, metric, longitudinal) x eps^-4..eps^0, each as [Re, Im];
- `u_abs` per order: the producer's absolute uncertainty;
- `U_abs`, `U_over_M`, `M` and `max_U_over_M`;
- near-cancellation labels, the route label, status, sign control, host-piece u and the pySecDec comparison. D0468 also has leading-pole checks.

The central value is route A. The route label is `metric two-route, longitudinal single-route (route A)` for all 10: the metric part is cross-checked by pySecDec, and the longitudinal part is route A only for the producer. The producer's u rule is rho_class 7.66 x e_res for Set A and rho_fam 254.5 x e_res for D0468.

**bubble relation**: on the three complete Set A hosts the ghost-loop and gluon-loop graphs equal (C_A/T_F) c_X/c times the light-quark-loop graph, metric and longitudinal parts, as exact series in eps. `verify.py` checks this to 1e-11. It is not checked on host D0468, because its partners are withheld.

## mu=mt transport audit and allowance_supported

This audit follows `benchmarks/gg-wp5-third-order-9hosts`. For all 300 released mu=mt entries (10 graphs x 2 charts x 3 parts x 5 orders), the release steward compared the producer's value with the exact (m_t^2)^(2 eps) transport of its mu2=1 raw chart, times exp(2 gamma_E eps) for exp, with m_t = 173.3 GeV:

- The largest deviation is 7.0e-08 of the chart part's largest coefficient (D0468 mu=mt|exp longitudinal, eps^0), or 1.0e-09 M. For Set A it is at most 8.6e-12.
- At eps^-2..eps^0 the producer u covers the deviation at every entry.
- At eps^-4 and eps^-3 the coefficients vanish up to double-precision rounding. There the deviation exceeds the producer u at 24 entries (hosts D0164: D0164, D0272, D0562; by up to 2x, at most 1e-15 M). Those entries carry `allowance_supported = max(u_producer, transport deviation)`. Every other mu=mt entry has `allowance_supported = u_abs`.
- Central values are unchanged. **Use `allowance_supported` from `fixtures/mu-mt-transport-audit.json.gz` as the uncertainty of the mu=mt charts.** Every raised entry is listed there.

## Labels

The binding labels are shipped **verbatim** (`fixtures/release-table.json`, field `labels_binding_verbatim`; the redaction rule found nothing to replace in them):

All 10 graphs:

> metric two-route, longitudinal single-route (route A) (independently confirmed by this review)

The 9 Set A graphs:

> u-audit note: the preregistered understatement test fires only on structurally-zero longitudinal eps^-3 entries where both values are double-precision round-off (|Delta| <= 4e-14 M); no understatement at any non-zero coefficient

D0468 only (near-cancellation and reduced precision):

> producer label (verbatim): ok, labelled near-cancellation: archived|mu=mt|exp graph: mu=mt eps^0 relative uncertainty 0.0041 is large only because of the near-cancellation (|c0|/M = 0.021, U/M = 8.4e-05); archived|mu=mt|exp longitudinal: mu=mt eps^0 relative uncertainty 0.0052 is large only because of the near-cancellation (|c0|/M = 0.014, U/M = 7.4e-05); archived|mu=mt|exp metric: mu=mt eps^0 relative uncertainty 0.0012 is large only because of the near-cancellation (|c0|/M = 0.0088, U/M = 1.1e-05); archived|mu=mt|raw graph: mu=mt eps^0 relative uncertainty 0.0051 is large only because of the near-cancellation (|c0|/M = 0.016, U/M = 8.2e-05); archived|mu=mt|raw longitudinal: mu=mt eps^0 relative uncertainty 0.005 is large only because of the near-cancellation (|c0|/M = 0.014, U/M = 7.2e-05); archived|mu=mt|raw metric: mu=mt eps^0 relative uncertainty 0.0013 is large only because of the near-cancellation (|c0|/M = 0.0081, U/M = 1e-05)

> reduced precision: independent confirmation with my U/M = 0.00089 (1e-4 < U/M < 1e-3, preregistered u rule)

That is, D0468 is confirmed at reduced precision: reviewer U/M = 8.9e-4 under the preregistered u rule, between 1e-4 and 1e-3. Its producer U/M is 8.4e-05.

The release steward added these labels (field `labels_steward`):

1. **Archived only**, on all 10: the 1 TeV event is withheld.
2. **mu=mt transport**, on all 10: the graph's largest transport deviation, and the number of raised eps^-4/eps^-3 entries.
3. **Numerator independence not claimed** for D0468. The review integrated the producer-exported one-loop host numerators for Set B. Its evaluator record says, verbatim: "Set A: prior-review v10 numerator fits (primary), producer export numerators (cross-check, see route_crosscheck). Set B and the third-order anchor: producer export numerators." A bug common to the export numerator and the producer's route A would therefore not be detected. The assembly host -> graph is the reviewer's own. For Set A the reviewer's primary numerators are the prior review's own fits. The review cross-checked the Set A longitudinal route against the producer export: max |Delta|/M 1.0e-07 (D0158), 3.7e-06 (D0162), 5.0e-08 (D0164).
4. **Host partners withheld**, on D0468: its ghost-loop and gluon-loop partners D0357 and D0841 stay withheld, and no value of theirs ships. They are related to D0468 by the exact bubble relation. That relation is not a release of them: the review did not confirm them at the required precision.
5. **Supplementary run**, on D0468. After its first target comparison, the review reran the D0468-host longitudinal piece with 4x maxeval. With that run the reviewer's U/M for D0468 is 2.0e-4, still above the Set B target 1e-4. This run is informational only and changes no decision.

Release-wide labels (`release_wide_labels`): the review's lambda deviation and its NC2/NC3 note (both verbatim), the unmet Set B target, and the mu=mt transport audit.

## What is withheld

8 graphs stay withheld and stay `not_started`. **No value, u, M or host-piece number of theirs ships, and no 1 TeV number of any graph ships:**

| display name [cell] | stable_id | host | reason |
|---|---|---|---|
| D0459 [gg-two_loop_born-1] | `27701b923d8c374eed939f2666ed4917` | D0459 | producer status flagged (binding) |
| D0349 [gg-two_loop_born-0] | `7784963c3ac08410c74a2f4ad6696401` | D0459 | producer status flagged (binding) |
| D0827 [gg-two_loop_born-0] | `8bb950a1ee950dde5ad4e5f1ffd5082f` | D0459 | producer status flagged (binding) |
| D0357 [gg-two_loop_born-0] | `687b403d2acf3eaaaa5a8b3b68492e03` | D0468 | reviewer U/M >= 1e-3 (not confirmed at the required precision; all entries PASS) |
| D0841 [gg-two_loop_born-0] | `1824cc50f9200710dd0f3368164d1cd1` | D0468 | reviewer U/M >= 1e-3 (not confirmed at the required precision; all entries PASS) |
| D0496 [gg-two_loop_born-1] | `ed126a8880eef24a6a41ab2afc4974db` | D0496 | producer status flagged (binding) |
| D0385 [gg-two_loop_born-0] | `19a040876f7f40d8d0f69f7982ed456d` | D0496 | producer status flagged (binding) |
| D0883 [gg-two_loop_born-0] | `253e9732ae57e35e3b03e64e2c4f4e03` | D0496 | producer status flagged (binding) |

The 1 TeV events of all 18 reviewed graphs are withheld as well. This includes the review's optional 1 TeV check of host D0162, which is not part of its release table.

The withheld rows in the release table carry only the reason category, without any number. `fixtures/withheld-digests.json.gz` holds 5471 salted sha256 digests of the withheld numbers. These come from the producers' withheld per-graph entries and host-event sections, and from the review's statistics, strings and 1 TeV comparison for them. Numbers that also belong to the released entries are excluded (24: shared host-level numbers of host D0468, thresholds and rounded statistics that the review states for released graphs). `verify.py` checks every number of every file, `.gz` included, against these digests.

## Display-name clashes

These other graphs, with other stable ids, carry the same display names in `gg-two_loop_born-0`. They are already `complete`, and this package does not touch them: D0158 -> `4bb186a0020962e65c75ba6edc214183`, D0162 -> `bfc190192bb2c222e760e7652c9bc7bb`, D0164 -> `cea22ac0a45451e1b28d44667dc845ec`, D0468 -> `765d70a8eaa497a22c7fb6061789ead5`. The full map is in `fixtures/identity.json`.

## For the dashboard

The snapshot is commit 0c3a188 (`dashboard/remaining/*-items.jsonl` sha256 in `fixtures/identity.json`). All 10 rows are `not_started` there, in group massless-bubble-insertions. `fixtures/catalogue_entries.json` lists the moves and the source rows, which are files only, with `revision` left to the dashboard steward. Nothing in `dashboard/` is changed by this release.

- Moves: **+4 `gg-two_loop_born-1`** (D0158, D0162, D0164, D0468; family light-dressed-gluon-with-top-line-nonabelian, 66 -> 70 of 86) and **+6 `gg-two_loop_born-0`** (D0266, D0548, D0271, D0561, D0272, D0562; family planar-two-loop-boxes, 123 -> 129 of 558). Each is `not_started -> complete (release with label)`, archived (500 GeV) only.
- The 8 withheld rows stay `not_started`.
- Expected after the dashboard recount: the snapshot has 2,010 complete graphs. The WP3 stage-2 release at 0c3a188 adds 18 moves that are not yet recounted (gg-two_loop_born-1 +6, gg-two_loop_born-0 +12, other families), giving 2,028. This release then gives **2,038 / 4,482** complete graphs. By cell: `gg-two_loop_born-1` 383 -> 389 -> 393 of 443, and `gg-two_loop_born-0` 1,224 -> 1,236 -> 1,242 of 3,313.

## Inputs (pinned by sha256)

- independent review: d8bdb8f33a421e2e4c944a05fc58d89bd766cbda9e29093fac650ff1a629973b
- producer record, Set A (box batch 2): 1084356ee2ba64b29378367ae0360be40dbeb308c08a079568ebcda8c8a895be
- producer record, Set B (third-order lane): 20d97d732193da0e19c7653928139b6c010f6856fad43681b563c0562e8728f4. Its stated content_sha256 does not reproduce (a documented integer-key defect), so it is pinned by file sha256.

The records themselves, the review's preregistration, code, run files, logs and quota receipts are not shipped. Only the released per-graph entries and the review's rows and statistics for the 10 released graphs are copied (`fixtures/review-comparison.json`). In `route_crosscheck_set_A_longitudinal`, two per-order keys of the review are renamed, because the privacy rule rejects their doubled-letter abbreviation; the numbers are unchanged.

## Verify

```
python3 -B verify.py
```

Standard library only, no network. It checks the manifest, the pins, the selection, the identity, the central values, the structure, the chart transport, the mu=mt allowance, the bubble relation, the producer status, every label, the review rows, the withheld digest scan, the catalogue, privacy (sha256 digests only, `.gz` decompressed) and this README. It then runs 30 negative controls, each of which must fail exactly its stated checks. `results.json` must regenerate byte-identically.
