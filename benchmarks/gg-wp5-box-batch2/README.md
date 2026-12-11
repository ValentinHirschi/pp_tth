# gg WP5 box insertions, batch 2 (9 graphs, 15 graph-events)

## Read this first

- **What.** 9 two-loop g g → t t̄ H graphs from WP5 v5 batch 2. Each one is a one-loop box host with a light-quark, ghost or gluon loop dressing a massless gluon line of that host.
  - Hosts D0492 and D0499 belong to family X46cee4b052 (one three-gluon vertex in the host). Host D0156 belongs to family X4d7f8148ea (two three-gluon vertices in the host).
  - Each host has its light-quark-loop graph (named after the host) and the ghost-loop and gluon-loop partners from the bubble relation.
- **Cells.** Every graph is keyed by **(stable_id, cell)**. The stable id is the dashboard graph_id, which equals the producer's and the reviewer's graph_id.
  - 3 light-quark-loop graphs (n_l^1) belong to gg-two_loop_born-1, and 6 ghost-loop and gluon-loop graphs (n_l^0) to gg-two_loop_born-0. All 9 are in the dashboard group massless-bubble-insertions and were `not_started` at the parent commit a3d604bd.
  - D0492, D0499, D0382 and D0156 also name a *different* graph in the other cell. Match by stable id and cell, never by name.
- **Release.** 15 graph-events: 6 **release** and 9 **release with label**. 21 graph-events of the reviewed batch stay withheld (below).
  - **Hosts D0492 and D0499, both events (500 GeV and 1 TeV), 12 graph-events.** D0492, D0372 and D0863 are plain releases at both events. D0499, D0382 and D0880 carry near-cancellation labels at both events.
  - **Host D0156, archived only (500 GeV), 3 graph-events.** D0156, D0265 and D0547 are released with label. Their 1 TeV events are withheld: not computed by this review.
  - The release table is the independent review's binding table (`release_table`, sha256 855f9e91…: release 6, release-with-label 9, withhold 21). Its labels ship verbatim.
- **Values.** `fixtures/release-values.json.gz` holds the producer's per-graph entries of the producer record (sha256 1084356e…), **copied unchanged**.
  - Each entry covers 4 charts (μ² = 1 raw and exp, μ = m_t raw and exp) × 3 parts (graph, metric, longitudinal) × ε⁻⁴…ε⁰, as [Re, Im].
  - Events: `archived` is √s = 500 GeV with m_t = 173.3 GeV; `authors1tev` is √s = 1 TeV with m_t = 175 GeV.
  - The central value is route A (the producer's gg_crossline integrator). Every metric part is two-route (route A and pySecDec) except host D0492 at 1 TeV; every longitudinal part is route A only.
- **Uncertainty.** `u_abs` per order is the producer's absolute uncertainty, unchanged: rho_class × e_res, with rho_class = 6.82 for the one-ggg class (hosts D0492, D0499) and 7.66 for the two-ggg class (host D0156); no lambda_alt run.
  - `U_abs` is the per-chart maximum and `M` the largest graph coefficient over the four charts. Every released graph-event has max U/M ≤ 1e-3; the largest is 1.0e-04 (D0382 at 500 GeV).
- **Review.** The independent reviewer was Claude Opus 5.5, fresh context, independent account. Its verdict: **PARTIALLY CONFIRMED**.
  - It recomputed every released graph-event at full-graph level by its own route: its own Rust host numerators, pySecDec metric integrals and a pattern-sum pySecDec longitudinal.
  - All 900 entries of the 15 released graph-events PASS under its pre-registered rule. Signs are confirmed: the flipped hypothesis fails on 43 or 44 entries of every graph-event.
  - All its negative controls bite: flipped three-gluon vertex, p1 ↔ p2 swap, ghost and gluon relations exchanged, longitudinal dropped, wrong-host identity.
- **Check.** `python3 -B -I verify.py`, standard library only, from a checkout or a clean `git archive`.

## Graphs

| graph | stable id | cell | loop | host | released | decision | dashboard move |
|---|---|---|---|---|---|---|---|
| D0492 | `97caed2736b03a7c043d5ca6c2eba7ed` | gg-two_loop_born-1 | light-quark loop | D0492 | 500 GeV + 1 TeV | release | not_started -> complete |
| D0372 | `291e7477f963e5a8ad4537dacd326871` | gg-two_loop_born-0 | ghost loop | D0492 | 500 GeV + 1 TeV | release | not_started -> complete |
| D0863 | `92c671c53082b740fcd304a65547730d` | gg-two_loop_born-0 | gluon loop | D0492 | 500 GeV + 1 TeV | release | not_started -> complete |
| D0499 | `b756ebbabf81e476c05a515f362469af` | gg-two_loop_born-1 | light-quark loop | D0499 | 500 GeV + 1 TeV | release with label | not_started -> complete (release with label) |
| D0382 | `ae3f3eb897500ec2c21033a7aac116b3` | gg-two_loop_born-0 | ghost loop | D0499 | 500 GeV + 1 TeV | release with label | not_started -> complete (release with label) |
| D0880 | `a1702fe442506b1a3e8e9925ecc535cf` | gg-two_loop_born-0 | gluon loop | D0499 | 500 GeV + 1 TeV | release with label | not_started -> complete (release with label) |
| D0156 | `9e6e434858c95c8337c889f35605e620` | gg-two_loop_born-1 | light-quark loop | D0156 | 500 GeV (archived only) | release with label | not_started -> complete (release with label); archived (500 GeV) only, the 1 TeV event is withheld (not computed by this review) |
| D0265 | `e1d9edf7403ead41428295a9f8144ef6` | gg-two_loop_born-0 | ghost loop | D0156 | 500 GeV (archived only) | release with label | not_started -> complete (release with label); archived (500 GeV) only, the 1 TeV event is withheld (not computed by this review) |
| D0547 | `7f6502b647e2441de5cefbfde54d31d6` | gg-two_loop_born-0 | gluon loop | D0156 | 500 GeV (archived only) | release with label | not_started -> complete (release with label); archived (500 GeV) only, the 1 TeV event is withheld (not computed by this review) |

Other graphs with the same display name: D0492 → `83faae8a…` in gg-two_loop_born-0, D0499 → `bc531e9f…` in gg-two_loop_born-0, D0382 → `612173df…` in gg-two_loop_born-1, D0156 → `11315cb4…` in gg-two_loop_born-0. All four are other graphs and are already `complete`; this package does not touch them.

## Labels

Every released graph-event carries the binding table's `public_labels_verbatim` (`fixtures/release-table.json.gz`, field `labels`; `fixtures/graphs.json`, `labels_by_event`). No redaction was needed in them.

- **Route label, all 15 graph-events.** The producer's `route_label`, followed by " (independently confirmed by this review)":
  - `metric two-route, longitudinal single-route (route A) (independently confirmed by this review)`: 12 graph-events (every 500 GeV event, and host D0499 at 1 TeV).
  - `single-route (route A) (independently confirmed by this review)`: 3 graph-events (host D0492 at 1 TeV).
- **Near-cancellation, 33 labels on 9 graph-events.** Each label names one μ = m_t chart and part whose ε⁰ coefficient nearly cancels. There the relative uncertainty u/|c0| exceeds 1e-3, while U/M stays ≤ 1e-3. The format is the producer's, for example:

  > archived|mu=mt|exp graph: mu=mt eps^0 relative uncertainty 0.011 is large only because of the near-cancellation (|c0|/M = 0.0043, U/M = 4.9e-05)

  - `verify.py` (checks `producer_status` and `release_labels`) regenerates every one from the released values with the producer's rule.
  - A graph-event is "release with label" exactly when it has at least one near-cancellation label; otherwise "release".

| graph | event | decision | near-cancellation labels | max Delta/s | max Delta/u_producer | max U/M |
|---|---|---|---|---|---|---|
| D0492 | 500 GeV | release | 0 | 0.665 | 97 | 4.1e-08 |
| D0492 | 1 TeV | release | 0 | 0.649 | 5.99 | 2.7e-08 |
| D0372 | 500 GeV | release | 0 | 0.665 | 97 | 4.2e-08 |
| D0372 | 1 TeV | release | 0 | 0.649 | 5.99 | 2.4e-08 |
| D0863 | 500 GeV | release | 0 | 0.669 | 95.9 | 4.4e-08 |
| D0863 | 1 TeV | release | 0 | 0.649 | 6.16 | 2.9e-08 |
| D0499 | 500 GeV | release with label | 4 | 0.374 | 8.82 | 4.9e-05 |
| D0499 | 1 TeV | release with label | 4 | 0.356 | 114 | 2.8e-05 |
| D0382 | 500 GeV | release with label | 4 | 0.374 | 17.8 | 1.0e-04 |
| D0382 | 1 TeV | release with label | 4 | 0.356 | 121 | 6.6e-05 |
| D0880 | 500 GeV | release with label | 4 | 0.373 | 9.4 | 6.0e-05 |
| D0880 | 1 TeV | release with label | 4 | 0.356 | 117 | 3.6e-05 |
| D0156 | 500 GeV | release with label | 2 | 1.34e+03 (floor) | 1.33e+06 | 1.8e-05 |
| D0265 | 500 GeV | release with label | 4 | 1.34e+03 (floor) | 1.33e+06 | 4.0e-05 |
| D0547 | 500 GeV | release with label | 3 | 1.35e+03 (floor) | 1.42e+06 | 2.2e-05 |

## Caveats (shipped in `fixtures/graphs.json`, `caveats_by_event`)

- **Host D0156 at 500 GeV passes through the reviewer's floor.** The reviewer's PASS rule is Delta ≤ max(3 s, 1e-7 M_mine). On host D0156 the largest Delta/s (about 1.3e+03) sits at ε⁻³ of the longitudinal part, whose exact value is 0. There the reviewer's pattern-sum longitudinal leaves a residue of about 1.6e-8 of the longitudinal maximum, which its pySecDec error does not cover. That residue is below the floor, so the entries PASS.
  - The reviewer's u-audit reading ("u_prod understated" only if the entry also fails the PASS tolerance) was decided after seeing D0156 at 500 GeV, and is disclosed. Under the literal rule, 6 entries per graph-event would count, and the reviewer attributes them to its own u.
  - The same longitudinal route **failed** on the sibling X4d7f8148ea hosts D0158, D0162 and D0164 at 500 GeV (route UNMET). Those 9 graph-events are withheld, and the review states this is not evidence against the producer.
  - Both review notes ship verbatim as caveats of D0156, D0265 and D0547.
- **Host D0156: archived only.** The 1 TeV events of D0156, D0265 and D0547 are withheld: not computed by this review.
- **Host D0499 at 1 TeV: chart transport.** The review found the producer's 1 TeV charts of host D0499 consistent with exact exp(l ε) transport only to 3.8e-8 to 4.8e-8 of the chart maximum, against its pre-registered 1e-9. The inconsistency is ≤ 0.16 of the producer's own u_abs at every order, and the review states it changes no release decision. Measured against M (the graph-event's largest graph coefficient), every released chart is within 1e-9 M (`chart_transport`). The note ships verbatim as a caveat.
- **Precision.** The reviewer's u is larger than the producer's for most metric entries, so the producer's metric u is mostly not testable below the reviewer's u. For route-A longitudinal entries the producer's u is conservative. No released entry has the producer's u understated.

## Withheld: 21 graph-events (no value ships)

- **9 at 500 GeV: review FAIL, route UNMET.** Hosts D0158 (D0158, D0266, D0548), D0162 (D0162, D0271, D0561) and D0164 (D0164, D0272, D0562). The failing entries are in the longitudinal part, where the reviewer's own longitudinal route is in doubt. The metric parts PASS.
- **6 at 1 TeV: producer flagged.** Hosts D0158 and D0164. The status bound fails (max U/M up to 29), and they are withheld by rule.
- **6 at 1 TeV: not computed by this review.** Hosts D0156 (D0156, D0265, D0547) and D0162 (D0162, D0271, D0561).

Their decisions, the review's verdict and sign, the reasons and the producer's status strings ship in `fixtures/release-table.json.gz` (`withheld`, each `value_shipped: false`). Their values, uncertainties, M, host-piece numbers, the reviewer's values and every review statistic do not ship:

- **Masking.** The two records ship as masked and redacted copies (`fixtures/records`). Every per-graph entry of the producer record outside the 15 released graph-events has `charts`, `M`, `max_U_over_M`, `host_piece_u` and `pySecDec` null. This also covers batch-1 graph-events, which shipped in earlier packages or are withheld there, and the 12 hosts route A cannot integrate.
  - Every host-level pySecDec comparison outside the 5 released host-events is null.
  - In the review copy, every number of a withheld graph-event is null: its comparison summary, metric-only comparison, near-cancellation audit, structural checks and release-table statistics.
  - Any other number equal to a withheld number is null too.
- **Reviewer comparison.** `fixtures/review/compare-released.json.gz` is the reviewer's `compare.json`, filtered to the 15 released graph-events.
- **Digest scan.** `fixtures/withheld-digests.json.gz` lists salted sha256 digests of the 10056 nonzero withheld numbers. These are the producer's values (|Re|, |Im|, moduli), u_abs, U_abs, U/M, M, host-piece and pySecDec numbers, plus the reviewer's comparison entries, statistics, assembled values and raw pySecDec integrals of the withheld host-events.
  - `verify.py` digests every number in every package file and requires that none matches.
  - Three round parameters (1.0, 1e-05, 1e-307) are not digested, because they are settings, not values.
  - Before release, the steward also scanned the package against the withheld numbers themselves: 0 exact matches, and 0 within 1e-7 relative.

## Limits stated by the producer and the reviewer (unchanged)

- **One K per class.** K = 32, from the gate host; production hosts are not K-checked individually (pre-registered).
- **lambda_alt not run.** Production u = rho_class × e_res, with rho_class from the gate host.
- **Longitudinal routes.** The producer's longitudinal parts are single-route (route A). At 1 TeV the producer's route label for host D0492 is single-route (route A): both parts are route A only. The independent review is their second route; its 1 TeV metric pySecDec integrations succeeded where the producer reports QMC aborts.
- **Reviewer route (disclosed).** Direct rank-5 pySecDec longitudinal packages could not be generated in budget. The reviewer instead integrated the longitudinal part as a pattern sum with exact propagator cancellation. Its fit-representation term of u_mine was widened after the first comparison (disclosed; it adds a support-truncation bound).
- **Convention anchor.** The global factor (+1) was inferred from host D0464 (metric part, 500 GeV) against released batch-1 values. The sign test confirms it on every released graph-event.

## What ships

- `fixtures/release-values.json.gz`: the 15 released per-graph entries of the producer record, unchanged.
- `fixtures/release-table.json.gz`:
  - the 15 released rows: stable id, cell, decision, labels, and the binding row of the review's table;
  - the 21 withheld rows (decision, verdict, sign, reasons, producer status; no value).
- `fixtures/graphs.json`: the 9 graphs with stable id, cell, the dashboard row at the parent commit, same-name rows in the other cell, released and withheld events, decisions, labels and caveats by event, and the dashboard move.
- `fixtures/records/`: masked and redacted copies of the producer record and the independent review record.
- `fixtures/review/`: the reviewer's comparison (filtered), its comparison code and its pre-registration (redacted).
- `fixtures/producer/`: the 14 files the producer record cites (`files_sha256`). They are byte-exact where clean, otherwise redacted. 11 of them also ship in `benchmarks/gg-wp5-box-batch1-two-ggg`.
- `fixtures/provenance.json.gz`: for every copy, its original sha256, the record that cites it and how it ships; the reviewer's file list with sha256; and the files not shipped, with the reason.
- `fixtures/withheld-digests.json.gz`: the digest list above.
- `catalogue-entry.json`: source rows for the dashboard catalogue. It lists files only (README, release table, graphs, results, verifier).

**Redaction rule.** It applies to every string, key names included.

- Private paths become `<private path>`. The reviewer's working directory becomes `<review directory>` and its crate name `<review crate>`. Quota-receipt names become `<quota receipt>` (pinned by sha256 only), and the user name becomes `<user>`.
- The reviewer's account label becomes "reviewer", and any other account label "another account". The at-sign becomes " at ".
- The producer record's build path of the gg_crossline binary is replaced by `<private path>`; its sha256 stays.
- The review's literal privacy-scan pattern is replaced by a description.
- Redacted text files carry a header naming the original's sha256.

## verify.py

`python3 -B -I verify.py` runs the checks below. It then runs 15 negative controls; each must make exactly its stated checks fail. Finally it compares the run with `results.json`.

- **manifest, pins:** file hashes, and the hashes the records cite.
- **selection, ids_cells:** the 15 / 21 split and the 6 / 9 decisions; one stable id per graph; (stable_id, cell) by loop (3 + 6); the dashboard row and move.
- **central_values, producer_not_reviewer:** the released entries equal the producer record bit for bit, and no released value is the reviewer's.
- **structure:** U_abs, M, U/M and max U/M recomputed; graph = metric + longitudinal to 1e-14 M.
- **chart_transport:** the four charts are exact exp(l ε) transports of one another, within 1e-9 M (else within 0.2 u_abs).
- **bubble_relation:** host sharing. The ghost and gluon loops of each host equal (C_A/T_F) c_X/c × the host's light-quark loop, to 1e-12.
- **producer_status:** labels and status strings recomputed with the producer's rule; no released graph-event is flagged.
- **release_labels:** the exact labels and decisions of the binding table, the archived-only flag and its caveat.
- **review_comparison:** all 900 reviewer entries, verdicts, counts, max Delta/s, the sign test and the u audit, recomputed from the shipped comparison.
- **withheld:** masking, plus the digest scan.
- **catalogue, hygiene, readme.** The hygiene check matches names and path roots by sha256, so `verify.py` spells none of them.

Measured values are in `results.json`.
