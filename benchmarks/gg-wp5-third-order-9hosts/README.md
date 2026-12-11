# gg WP5 third-order lane: 27 graphs released with label on 9 hosts (36 graph-events)

Two-loop g g -> t tbar H graphs with a massless one-loop self-energy (bubble) inserted into a one-loop box host whose endpoint singularities need third-order subtraction. Each host carries three graphs: the light-quark loop (n_l^1, cell `gg-two_loop_born-1`) and the ghost loop and gluon loop (n_l^0, cell `gg-two_loop_born-0`). 12 hosts (36 graphs, 72 graph-events) were produced and independently reviewed; this package releases **36 graph-events of 27 graphs on 9 hosts**, with labels, and withholds the other 36.

Every graph is keyed by **(stable_id, cell)** and every graph-event by **(stable_id, cell, event)**; `stable_id` is the dashboard `graph_id` (equal to the producer's and the reviewer's). Graph names such as D0155 are display names only: 18 of these names also label different graphs (other stable ids) in the other cell.

Events: `archived` = sqrt(s) = 500 GeV, m_t = 173.3 GeV; `authors1tev` = sqrt(s) = 1 TeV, m_t = 175 GeV.

## What is released

| host | family | released events | graphs (display name [cell], stable_id) |
|---|---|---|---|
| D0163 | Xf4a1339106 | 500 GeV and 1 TeV | D0274 [gg-two_loop_born-0], `33fefae8bf57b8978da6ecbd0f1507e0`<br>D0564 [gg-two_loop_born-0], `f684863522ebeae5d09d61a900885892`<br>D0163 [gg-two_loop_born-1], `5b6fe7d3f7737961fcf5cddc36b8beaa` |
| D0490 | X3e34784514 | 500 GeV and 1 TeV | D0380 [gg-two_loop_born-0], `c1643052a238d970394d016c5b0bf70d`<br>D0872 [gg-two_loop_born-0], `8a7b6f1c42c31976d788cfa7ecfafc3b`<br>D0490 [gg-two_loop_born-1], `3f562449a7821cc2e08780743e13a113` |
| D0502 | X3e34784514 | 500 GeV and 1 TeV | D0391 [gg-two_loop_born-0], `201949d35aee7f54b32fe15fb189ac5d`<br>D0892 [gg-two_loop_born-0], `4cc6ea36a211fc121a89f055747f6c2b`<br>D0502 [gg-two_loop_born-1], `6b69f179aadc837e2ee36f78c171dcc3` |
| D0155 | Xf4a1339106 | 500 GeV only (archived only; 1 TeV withheld) | D0267 [gg-two_loop_born-0], `7d86471f34c061ad8b604d06d661cfb6`<br>D0549 [gg-two_loop_born-0], `341b46b312a288cb1b5e87eddd7cfc30`<br>D0155 [gg-two_loop_born-1], `90a4c752976ac613e37d6e5c14519048` |
| D0157 | Xf4a1339106 | 500 GeV only (archived only; 1 TeV withheld) | D0268 [gg-two_loop_born-0], `e372c061a48b8d5f79d044ec0e744a98`<br>D0550 [gg-two_loop_born-0], `5dff63653d4c04953995d24a6d3c24da`<br>D0157 [gg-two_loop_born-1], `e7857598a5341b91ac7522d93bd344f2` |
| D0161 | Xf4a1339106 | 500 GeV only (archived only; 1 TeV withheld) | D0273 [gg-two_loop_born-0], `1c65ecb2cb246cdd608fe8d51b46ef0e`<br>D0563 [gg-two_loop_born-0], `ac22480316915f33142d571a2e84eab8`<br>D0161 [gg-two_loop_born-1], `40bf46a12db68fbb1f92c44009ef11d0` |
| D0462 | X3e34784514 | 500 GeV only (archived only; 1 TeV withheld) | D0352 [gg-two_loop_born-0], `931126b1ac3805a246df749528f4dc3b`<br>D0830 [gg-two_loop_born-0], `8dd5b804c8cb9768e8c85a818dd28531`<br>D0462 [gg-two_loop_born-1], `e69139045c8a9698d1f8a1a408e462b9` |
| D0474 | X3e34784514 | 500 GeV only (archived only; 1 TeV withheld) | D0363 [gg-two_loop_born-0], `959fb69622b4b75e89e09542b0794c2b`<br>D0850 [gg-two_loop_born-0], `49de2b7440a0346c596c37686b2f9791`<br>D0474 [gg-two_loop_born-1], `c88b346063e9e85c2b07c99de051b699` |
| D0487 | X9e7ebc6e72 | 500 GeV only (archived only; 1 TeV withheld) | D0377 [gg-two_loop_born-0], `810a4c52e87308e67cc2a0c7727c5a4b`<br>D0869 [gg-two_loop_born-0], `c62db446534873e457f38a5d9a6f8401`<br>D0487 [gg-two_loop_born-1], `34e8873f98b19330990c3b3902596fd9` |

- 27 archived graph-events (9 hosts) + 9 authors1tev graph-events (hosts D0163, D0490, D0502) = 36 released with label, of 27 graphs: 9 in `gg-two_loop_born-1` (12 graph-events) and 18 in `gg-two_loop_born-0` (24 graph-events).
- Values are the producer's per-graph entries, numbers unchanged: 4 charts (mu2=1|exp, mu2=1|raw, mu=mt|exp, mu=mt|raw) x 3 parts (graph, metric, longitudinal) x eps^-4..eps^0 as [Re, Im], with `u_abs` per order (the producer's absolute uncertainty), `U_abs`, `M` and `U_over_M` (every released graph-event has max U/M <= 1e-3). File: `fixtures/release-values.json.gz` (producer record sha256 20d97d732193da0e19c7653928139b6c010f6856fad43681b563c0562e8728f4).

## mu=mt transport audit and allowance_supported

The review found that the producer's mu=mt charts are not the exact (m_t^2)^(2 eps) transport of its mu2=1 raw chart at full double precision (relative deviation up to 8.7e-7 at eps^0 on unflagged hosts) and had not compared this with the producer u entry by entry. The release steward did that for all 1080 released mu=mt entries:

- largest deviation: 8.4e-07 of the chart part's largest coefficient (D0377 archived mu=mt|exp graph, eps^0), 1.5e-08 M;
- at eps^-2..eps^0 the producer u covers the deviation at every entry;
- at eps^-4 and eps^-3, where the coefficients vanish up to double-precision rounding, the deviation exceeds the producer u at 56 entries (by up to 3x, all <= 1e-14 M). Those entries carry `allowance_supported = max(u_producer, transport deviation)`; every other mu=mt entry has `allowance_supported = u_abs`. Central values are unchanged. Use `allowance_supported` from `fixtures/mu-mt-transport-audit.json.gz` as the uncertainty of the mu=mt charts; every raised entry is listed there.

## Labels (verbatim from the binding review)

The reviewer (Claude Opus 5.5, fresh context, review sub-agent; no producer binary, build, package or value-producing code used) wrote the binding release table (`release_table.rows` of the review record, sha256 5fb9f6e031ebced2591f9942c7fcaf6709501f4a578baec173795d6f320464f8). Every released row ships its labels verbatim (only the redaction rule applied):

- near-cancellation labels of the producer's entry (mu=mt eps^0 relative uncertainty large only because |c0| << M);
- the route label: `metric two-route, longitudinal single-route (route A)` (the longitudinal piece independently confirmed only by the review) or `single-route (route A)` for the Xf4a1339106 hosts at 1 TeV (values independently confirmed only by the review);
- the review's u-resolution label where applicable and its review-scope label.

Added by the release steward: the **archived only** label on the 18 graph-events of the 6 hosts whose 1 TeV event is withheld (D0155, D0157, D0161, D0462, D0474, D0487), quoting the withhold reason; a per-graph-event mu=mt transport label; and five release-wide labels:

1. **Numerator independence not claimed** (review disclosure, verbatim): the review integrated the producer-exported one-loop host definitions; a bug common to the export numerator and route A would not be detected, since the producer's own pySecDec route B shares the same inputs. The assembly host -> graph is the reviewer's own.
2. **Post-hoc precision gate** (review, disclosed): producer-ok graph-events whose reviewer max U/M exceeds 1e-3 are withheld although every comparison PASSes; this is why D0468 [archived] (with D0357, D0841) and the 1 TeV events of D0487 and D0157 (with their ghost and gluon partners) stay withheld. Every released graph-event has reviewer U/M <= 1e-3.
3. **kernel validation** (producer): the pre-registered pySecDec cross-check of the third-order long_direct piece was not obtained (CPU cap); the longitudinal piece is single-route for the producer.
4. The review's chart-transport finding, verbatim.
5. The mu=mt transport audit above.

All labels are in `fixtures/release-table.json.gz` (rows keyed by stable_id|cell|event) and, per graph and event, in `fixtures/graphs.json.gz`.

## What is withheld

36 graph-events are withheld; none of their values, u, M or host-piece numbers ships:

- hosts D0459, D0468, D0496 (9 graphs): both events withheld (producer-flagged, or D0468 [archived] by the review's precision gate); these graphs stay `not_started`;
- the 1 TeV event of the 6 archived-only hosts (18 graph-events): producer-flagged (1 TeV long_direct not converged) or, for D0487 and D0157, the review's precision gate.

In every record copy the withheld graph-events' charts, M, host-piece u, pySecDec and leading-pole numbers and the withheld host-events' host-level numbers (the producer's pySecDec, grid/lambda and leading-pole sections; the reviewer's host-piece comparison) are masked (null); 5 withheld host-piece numbers quoted inside sentences read `<withheld>`. Status strings, reasons and dimensionless ratios (U/M, Delta/s) are kept: they say why. `fixtures/withheld-digests.json.gz` holds 9030 salted sha256 digests of the withheld numbers so that `verify.py` can scan every number of every file offline.

## Records and redaction

`fixtures/records/` holds the producer record (sha256 20d97d732193da0e19c7653928139b6c010f6856fad43681b563c0562e8728f4), the producer pre-registration, the review record (sha256 5fb9f6e031ebced2591f9942c7fcaf6709501f4a578baec173795d6f320464f8) and the review pre-registration, masked as above and passed through the redaction rule (private paths, directory names, quota-receipt names and account labels replaced by placeholders and role names). Quota receipts stay internal and are pinned by sha256 only. The producer record's stated content_sha256 does not reproduce from the file (a documented integer-key defect of the pySecDec per_order_d keys, see the review's integrity section); the record is pinned by its file sha256. Code, run files and logs are not shipped (see `fixtures/provenance.json.gz`, not_shipped).

## For the dashboard

All 36 dashboard rows are `not_started` at the parent commit. Moves (by stable_id and cell):

| display name [cell] | stable_id | move |
|---|---|---|
| D0267 [gg-two_loop_born-0] | `7d86471f34c061ad8b604d06d661cfb6` | not_started -> complete (release with label); archived (500 GeV) only, the 1 TeV event is withheld |
| D0268 [gg-two_loop_born-0] | `e372c061a48b8d5f79d044ec0e744a98` | not_started -> complete (release with label); archived (500 GeV) only, the 1 TeV event is withheld |
| D0273 [gg-two_loop_born-0] | `1c65ecb2cb246cdd608fe8d51b46ef0e` | not_started -> complete (release with label); archived (500 GeV) only, the 1 TeV event is withheld |
| D0274 [gg-two_loop_born-0] | `33fefae8bf57b8978da6ecbd0f1507e0` | not_started -> complete (release with label) |
| D0352 [gg-two_loop_born-0] | `931126b1ac3805a246df749528f4dc3b` | not_started -> complete (release with label); archived (500 GeV) only, the 1 TeV event is withheld |
| D0363 [gg-two_loop_born-0] | `959fb69622b4b75e89e09542b0794c2b` | not_started -> complete (release with label); archived (500 GeV) only, the 1 TeV event is withheld |
| D0377 [gg-two_loop_born-0] | `810a4c52e87308e67cc2a0c7727c5a4b` | not_started -> complete (release with label); archived (500 GeV) only, the 1 TeV event is withheld |
| D0380 [gg-two_loop_born-0] | `c1643052a238d970394d016c5b0bf70d` | not_started -> complete (release with label) |
| D0391 [gg-two_loop_born-0] | `201949d35aee7f54b32fe15fb189ac5d` | not_started -> complete (release with label) |
| D0549 [gg-two_loop_born-0] | `341b46b312a288cb1b5e87eddd7cfc30` | not_started -> complete (release with label); archived (500 GeV) only, the 1 TeV event is withheld |
| D0550 [gg-two_loop_born-0] | `5dff63653d4c04953995d24a6d3c24da` | not_started -> complete (release with label); archived (500 GeV) only, the 1 TeV event is withheld |
| D0563 [gg-two_loop_born-0] | `ac22480316915f33142d571a2e84eab8` | not_started -> complete (release with label); archived (500 GeV) only, the 1 TeV event is withheld |
| D0564 [gg-two_loop_born-0] | `f684863522ebeae5d09d61a900885892` | not_started -> complete (release with label) |
| D0830 [gg-two_loop_born-0] | `8dd5b804c8cb9768e8c85a818dd28531` | not_started -> complete (release with label); archived (500 GeV) only, the 1 TeV event is withheld |
| D0850 [gg-two_loop_born-0] | `49de2b7440a0346c596c37686b2f9791` | not_started -> complete (release with label); archived (500 GeV) only, the 1 TeV event is withheld |
| D0869 [gg-two_loop_born-0] | `c62db446534873e457f38a5d9a6f8401` | not_started -> complete (release with label); archived (500 GeV) only, the 1 TeV event is withheld |
| D0872 [gg-two_loop_born-0] | `8a7b6f1c42c31976d788cfa7ecfafc3b` | not_started -> complete (release with label) |
| D0892 [gg-two_loop_born-0] | `4cc6ea36a211fc121a89f055747f6c2b` | not_started -> complete (release with label) |
| D0155 [gg-two_loop_born-1] | `90a4c752976ac613e37d6e5c14519048` | not_started -> complete (release with label); archived (500 GeV) only, the 1 TeV event is withheld |
| D0157 [gg-two_loop_born-1] | `e7857598a5341b91ac7522d93bd344f2` | not_started -> complete (release with label); archived (500 GeV) only, the 1 TeV event is withheld |
| D0161 [gg-two_loop_born-1] | `40bf46a12db68fbb1f92c44009ef11d0` | not_started -> complete (release with label); archived (500 GeV) only, the 1 TeV event is withheld |
| D0163 [gg-two_loop_born-1] | `5b6fe7d3f7737961fcf5cddc36b8beaa` | not_started -> complete (release with label) |
| D0462 [gg-two_loop_born-1] | `e69139045c8a9698d1f8a1a408e462b9` | not_started -> complete (release with label); archived (500 GeV) only, the 1 TeV event is withheld |
| D0474 [gg-two_loop_born-1] | `c88b346063e9e85c2b07c99de051b699` | not_started -> complete (release with label); archived (500 GeV) only, the 1 TeV event is withheld |
| D0487 [gg-two_loop_born-1] | `34e8873f98b19330990c3b3902596fd9` | not_started -> complete (release with label); archived (500 GeV) only, the 1 TeV event is withheld |
| D0490 [gg-two_loop_born-1] | `3f562449a7821cc2e08780743e13a113` | not_started -> complete (release with label) |
| D0502 [gg-two_loop_born-1] | `6b69f179aadc837e2ee36f78c171dcc3` | not_started -> complete (release with label) |
| D0349 [gg-two_loop_born-0] | `7784963c3ac08410c74a2f4ad6696401` | stays not_started (both events withheld) |
| D0357 [gg-two_loop_born-0] | `687b403d2acf3eaaaa5a8b3b68492e03` | stays not_started (both events withheld) |
| D0385 [gg-two_loop_born-0] | `19a040876f7f40d8d0f69f7982ed456d` | stays not_started (both events withheld) |
| D0827 [gg-two_loop_born-0] | `8bb950a1ee950dde5ad4e5f1ffd5082f` | stays not_started (both events withheld) |
| D0841 [gg-two_loop_born-0] | `1824cc50f9200710dd0f3368164d1cd1` | stays not_started (both events withheld) |
| D0883 [gg-two_loop_born-0] | `253e9732ae57e35e3b03e64e2c4f4e03` | stays not_started (both events withheld) |
| D0459 [gg-two_loop_born-1] | `27701b923d8c374eed939f2666ed4917` | stays not_started (both events withheld) |
| D0468 [gg-two_loop_born-1] | `2249c739942f42c0b2153f77e36b6a59` | stays not_started (both events withheld) |
| D0496 [gg-two_loop_born-1] | `ed126a8880eef24a6a41ab2afc4974db` | stays not_started (both events withheld) |

27 rows move `not_started -> complete (release with label)` (9 `gg-two_loop_born-1`, 18 `gg-two_loop_born-0`); 18 of them are archived (500 GeV) only. 9 rows stay `not_started`. `catalogue-entry.json` lists the source rows for the dashboard steward (files only; revision = the release commit, recorded in the release receipt).

## Verify

```
python3 -B -I verify.py
```

Standard library only, no network. It checks the manifest, record pins, the selection and the release rule, ids and cells, the central values against the record copy, structure, chart transport, the mu=mt allowance, the bubble relation between the three graphs of a host, the producer's status rule, every label, the review rows, the withheld masking and digest scan, the catalogue, privacy hygiene and this README, and runs 20 negative controls that must each fail exactly their stated checks. `results.json` must regenerate byte-identically.
