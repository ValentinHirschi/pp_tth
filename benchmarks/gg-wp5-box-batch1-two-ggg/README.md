# gg WP5 box insertions, batch 1: hosts with two three-gluon vertices (12 graphs, 18 graph-events)

## Read this first

- **What.** 12 two-loop g g → t t̄ H graphs from WP5 v5 batch 1. Each one is a one-loop box host with two three-gluon vertices in the loop (class two-ggg, host family X4a2ee4496e). A light-quark, ghost or gluon loop dresses a massless gluon line of that host.
  - The 12 graphs come from 4 hosts (D0159, D0160, D0165, D0166). Each host has its light-quark-loop graph (named after the host) and the ghost-loop and gluon-loop partners from the bubble relation.
  - This package completes batch 1's release. The 24 one-ggg graph-events of the same batch shipped earlier in `benchmarks/gg-wp5-box-batch1-one-ggg`.
- **Cells.**
  - 4 light-quark-loop graphs (n_l^1) belong to gg-two_loop_born-1, and 8 ghost-loop and gluon-loop graphs (n_l^0) to gg-two_loop_born-0. All 12 are in the dashboard group massless-bubble-insertions.
  - At the parent commit every one of the 12 was `not_started`. Stable ids (the dashboard graph_id) and cells are in `fixtures/graphs.json` and in the table below.
  - 4 display names also occur in the *other* cell with a different graph_id (D0159, D0160, D0165, D0166). Match by stable id, never by name.
- **Release.** 18 graph-events are released with label. 42 graph-events of the batch stay withheld (below).
  - **Both events (500 GeV and 1 TeV), 6 graphs, 12 graph-events.** Hosts D0159 and D0165, 3 graphs each.
  - **Archived only (500 GeV), 6 graphs.** Hosts D0160 and D0166, 3 graphs each. Their 1 TeV events are not converged in the producer's run and are withheld.
  - The release table is the reviewer's binding table of **supplement 3** (sha256 a32183f2…): `release_table_new18`, identical to its 18 rows of `unified_release_table` (release 42, withhold 42 over the batch).
- **Values.** `fixtures/release-values.json.gz` holds the producer's per-graph entries of the producer record (sha256 79ece557…), **copied unchanged**.
  - Each entry covers 4 charts (μ² = 1 raw and exp, μ = m_t raw and exp) × 3 parts (graph, metric, longitudinal) × ε⁻⁴…ε⁰, as [Re, Im].
  - Events: `archived` is √s = 500 GeV with m_t = 173.3 GeV; `authors1tev` is √s = 1 TeV with m_t = 175 GeV.
  - The central value is route A (the producer's gg_crossline integrator).
- **Uncertainty.** `u_abs` per order is the producer's absolute uncertainty, unchanged.
  - It is u = max(e_res, e_lambda) on the gate host D0159 at 500 GeV, and rho_class × e_res elsewhere, with rho_class = 7.66 for this class (no lambda_alt run).
  - `U_abs` is the per-chart maximum and `M` the largest graph coefficient over the four charts. Every released graph-event has max U/M ≤ 1e-3; the largest is 0.00053.
- **Review.** The independent reviewer was Claude Opus 5.5, fresh context, independent account.
  - In supplement 3 it recomputed all 18 graph-events at full-graph level by its own diagrammatic route (pySecDec): metric and longitudinal parts and the graph, in every chart and order.
  - All 1080 entries PASS; the largest Delta/s is 2.59.
  - Signs are confirmed: the flipped hypothesis fails on every graph-event. The producer's own sign control had failed on hosts D0159, D0165 and D0166 (labelled).
  - All 42 controls bite: flipped and mixed three-gluon vertex, wrong host, wrong bubble relation.
- **u resolution (applies to every released graph-event).** The reviewer's precision is ~1e-6 M, so the producer's u is neither refuted nor confirmed below that level. Delta/u_producer reaches 5.53e+03, dominated by the reviewer's error.
- **Integration precision.** The reviewer's longitudinal QMC integral for host **D0159 at 500 GeV** reached only max err/max|J| = 1.3e-04, against 1.5e-06 to 6.6e-06 for the other host-events. Its check of D0159, D0263 and D0545 at 500 GeV is correspondingly weaker, though still within the pre-registered rule. See "Labels".
- **Check.** `python3 -B -I verify.py`, standard library only, from a checkout or a clean `git archive`.

## Graphs

| graph | stable id | cell | loop | host | released | producer route | dashboard move |
|---|---|---|---|---|---|---|---|
| D0159 | `83887e34207aa68d7196ca7b8bb2b592` | gg-two_loop_born-1 | light-quark loop | D0159 | 500 GeV + 1 TeV | 500 GeV: two-route; 1 TeV: route A only (pySecDec metric aborted at 1 TeV) | not_started -> complete (release with label) |
| D0263 | `53bc0c98d14c98232774ab6886f57c60` | gg-two_loop_born-0 | ghost loop | D0159 | 500 GeV + 1 TeV | 500 GeV: two-route; 1 TeV: route A only (pySecDec metric aborted at 1 TeV) | not_started -> complete (release with label) |
| D0545 | `e305b40fd60990bdc9d5e69680905a26` | gg-two_loop_born-0 | gluon loop | D0159 | 500 GeV + 1 TeV | 500 GeV: two-route; 1 TeV: route A only (pySecDec metric aborted at 1 TeV) | not_started -> complete (release with label) |
| D0160 | `2f558d968a164bd3756dd218700ae668` | gg-two_loop_born-1 | light-quark loop | D0160 | 500 GeV (archived only) | 500 GeV: metric two-route, longitudinal route A | not_started -> complete (release with label); archived (500 GeV) only, the 1 TeV event is withheld (not converged) |
| D0264 | `34c9d1c62e8a38c13ef99e1834b0bb4e` | gg-two_loop_born-0 | ghost loop | D0160 | 500 GeV (archived only) | 500 GeV: metric two-route, longitudinal route A | not_started -> complete (release with label); archived (500 GeV) only, the 1 TeV event is withheld (not converged) |
| D0546 | `ee78544ecc18bce3be0850c6679463cc` | gg-two_loop_born-0 | gluon loop | D0160 | 500 GeV (archived only) | 500 GeV: metric two-route, longitudinal route A | not_started -> complete (release with label); archived (500 GeV) only, the 1 TeV event is withheld (not converged) |
| D0165 | `14f2ed9500b35dbdd8877177afa9f5ca` | gg-two_loop_born-1 | light-quark loop | D0165 | 500 GeV + 1 TeV | 500 GeV: metric two-route, longitudinal route A; 1 TeV: route A only (pySecDec metric aborted at 1 TeV) | not_started -> complete (release with label) |
| D0269 | `ca598f69ec757f4b3fbfa3ad29645268` | gg-two_loop_born-0 | ghost loop | D0165 | 500 GeV + 1 TeV | 500 GeV: metric two-route, longitudinal route A; 1 TeV: route A only (pySecDec metric aborted at 1 TeV) | not_started -> complete (release with label) |
| D0559 | `7daf00e768b97eed93da84258ab6a57e` | gg-two_loop_born-0 | gluon loop | D0165 | 500 GeV + 1 TeV | 500 GeV: metric two-route, longitudinal route A; 1 TeV: route A only (pySecDec metric aborted at 1 TeV) | not_started -> complete (release with label) |
| D0166 | `ba1c82716875b57b61d3dc2b47018df0` | gg-two_loop_born-1 | light-quark loop | D0166 | 500 GeV (archived only) | 500 GeV: metric two-route, longitudinal route A | not_started -> complete (release with label); archived (500 GeV) only, the 1 TeV event is withheld (not converged) |
| D0270 | `59001093329d6cd19b4082fe5db3f766` | gg-two_loop_born-0 | ghost loop | D0166 | 500 GeV (archived only) | 500 GeV: metric two-route, longitudinal route A | not_started -> complete (release with label); archived (500 GeV) only, the 1 TeV event is withheld (not converged) |
| D0560 | `3dd43c84bfae160b1aa83cc8b73feb74` | gg-two_loop_born-0 | gluon loop | D0166 | 500 GeV (archived only) | 500 GeV: metric two-route, longitudinal route A | not_started -> complete (release with label); archived (500 GeV) only, the 1 TeV event is withheld (not converged) |

## Labels

Every released graph-event carries the binding table's labels verbatim (`fixtures/release-table.json.gz`, field `labels`). The redaction rule replaces the producer's account label with "producer"; nothing else in the labels changes. Every released graph-event also carries a per-host-event integration-precision label (`precision_label`) and the two release-wide labels (`release_wide_labels`). `fixtures/graphs.json` lists them all by event (`labels_by_event`).

- **Route labels.** These come from the producer's `route_label`:
  - `two-route`, 3 graph-events:

    > producer route: two-route (metric and longitudinal cross-checked by producer); values independently confirmed by this review

  - `metric two-route, longitudinal single-route (route A)`, 9 graph-events:

    > producer route: metric two-route, longitudinal single-route (route A); longitudinal piece independently confirmed only by this review

  - `single-route (route A)`, 6 graph-events:

    > producer route: single-route (route A; producer pySecDec metric QMC aborted at authors1tev, addendum r3); metric and longitudinal pieces independently confirmed only by this review

- **sign control, 15 graph-events** (hosts D0159 and D0165 at both events, D0166 at 500 GeV). The producer's sign control failed; the reviewer confirmed the overall sign:

  > producer sign control (npts=24 perm) failed; overall sign independently confirmed by this review (sign confirmed, flipped hypothesis rejected)

- **archived only, 6 graph-events** (hosts D0160 and D0166, at 500 GeV):

  > archived only: authors1tev withheld (not converged)

- **near-cancellation, 12 labels on 3 graph-events** (host D0159 at 500 GeV).
  - Each label names one μ = m_t chart and part whose ε⁰ coefficient nearly cancels. There the relative uncertainty u/|c0| exceeds 1e-3, while U/M stays ≤ 1e-3.
  - The format is the producer's, for example:

  > near-cancellation [archived|mu=mt|exp graph]: mu=mt eps^0 relative uncertainty 0.011 is large only because of the near-cancellation (|c0|/M = 0.017, U/M = 0.00019)

  - `verify.py` (check `producer_status`) regenerates every one of them from the released values with the producer's rule.

- **integration precision, per host-event.** The reviewer's achieved max err/max|J| of its longitudinal integral (supplement 3, `psd_integrations`). For host D0159 at 500 GeV:

  > integration precision (independent review) [host D0159, archived]: the reviewer's longitudinal integral reached max err/max|J| = 1.3e-04 (coarser than the 1.5e-06 to 6.6e-06 of the other two-ggg host-events: a correspondingly weaker, but still pre-registered, check; the review's PASS holds under its pre-registered rule)

- **u resolution, all 18 graph-events.** The review's own statement, verbatim after redaction:

  > u resolution (independent review): producer u not confirmable below ~1e-6 M (my integration errors are coarser); no u understated; Delta/u_producer up to 5.53e+03 (my error dominated).

  - The reviewer's rule: an entry PASSes when |Delta| ≤ max(3 s, 1e-7 M_mine), with s = hypot(u_producer, u_mine), u_mine = 3 err_mine + 1e-12 |mine|, and M_mine = max |mine| over the orders of that chart and part.
  - No entry shows the producer's u understated, but the reviewer cannot test it below ~1e-6 M.
- **integration precision, all 18 graph-events.** The review's statement, verbatim after redaction:

  > integration precision (independent review): QMC integrations were wall-limited (budget-adaptive, <= 300 s, 4 threads) on cores shared with other load; achieved max err/max|J| per integral: D0159_archived_long 1.3e-04, D0159_archived_long_ggg_flip 1.3e-04, D0159_authors1tev_long 6.6e-06, D0160_archived_long 2.3e-06, D0165_archived_long 1.8e-06, D0165_authors1tev_long 2.5e-06, D0166_archived_long 1.5e-06. Integrals with coarser precision (e.g. D0159 archived, first in priority with the shortest wall limit) give a correspondingly weaker (but still pre-registered) check.

Per graph-event labels:

| graph | event | labels | reviewer precision | max Delta/s | max Delta/u_producer |
|---|---|---|---|---|---|
| D0159 | 500 GeV | near-cancellation ×4; sign control; route: two-route; u resolution | 1.3e-04 (coarse) | 2.24 | 12.2 |
| D0159 | 1 TeV | sign control; route: route A only (pySecDec metric aborted at 1 TeV); u resolution | 6.6e-06 | 0.452 | 4.51 |
| D0160 | 500 GeV | route: metric two-route, longitudinal route A; archived only; u resolution | 2.3e-06 | 1.41 | 135 |
| D0165 | 500 GeV | sign control; route: metric two-route, longitudinal route A; u resolution | 1.8e-06 | 0.877 | 603 |
| D0165 | 1 TeV | sign control; route: route A only (pySecDec metric aborted at 1 TeV); u resolution | 2.5e-06 | 2.59 | 591 |
| D0166 | 500 GeV | sign control; route: metric two-route, longitudinal route A; archived only; u resolution | 1.5e-06 | 0.27 | 5.53e+03 |
| D0263 | 500 GeV | near-cancellation ×4; sign control; route: two-route; u resolution | 1.3e-04 (coarse) | 2.21 | 9.15 |
| D0263 | 1 TeV | sign control; route: route A only (pySecDec metric aborted at 1 TeV); u resolution | 6.6e-06 | 0.452 | 7.64 |
| D0264 | 500 GeV | route: metric two-route, longitudinal route A; archived only; u resolution | 2.3e-06 | 1.41 | 144 |
| D0269 | 500 GeV | sign control; route: metric two-route, longitudinal route A; u resolution | 1.8e-06 | 0.859 | 579 |
| D0269 | 1 TeV | sign control; route: route A only (pySecDec metric aborted at 1 TeV); u resolution | 2.5e-06 | 2.59 | 621 |
| D0270 | 500 GeV | sign control; route: metric two-route, longitudinal route A; archived only; u resolution | 1.5e-06 | 0.27 | 232 |
| D0545 | 500 GeV | near-cancellation ×4; sign control; route: two-route; u resolution | 1.3e-04 (coarse) | 2.23 | 11 |
| D0545 | 1 TeV | sign control; route: route A only (pySecDec metric aborted at 1 TeV); u resolution | 6.6e-06 | 0.458 | 5.27 |
| D0546 | 500 GeV | route: metric two-route, longitudinal route A; archived only; u resolution | 2.3e-06 | 1.48 | 139 |
| D0559 | 500 GeV | sign control; route: metric two-route, longitudinal route A; u resolution | 1.8e-06 | 0.871 | 594 |
| D0559 | 1 TeV | sign control; route: route A only (pySecDec metric aborted at 1 TeV); u resolution | 2.5e-06 | 2.59 | 601 |
| D0560 | 500 GeV | sign control; route: metric two-route, longitudinal route A; archived only; u resolution | 1.5e-06 | 0.265 | 2.31e+03 |

## Withheld: 42 graph-events (no value ships)

- **18 unconverged 1 TeV graph-events.** Hosts D0160 and D0166 of this package, and hosts D0464, D0466, D0471 and D0477 of the one-ggg package.
  - The producer's route-A long_direct piece is not converged at 1 TeV (max U/M far above 1e-3; for D0160 and D0166, 2.26e+03 and 898), and the pole bounds fail.
- **24 not-computed graph-events, family X3e34784514.** Hosts D0462, D0474, D0490 and D0502 at both events.
  - Route A cannot integrate them: its endpoint subtraction is second order, and these hosts need third order.

Their verdicts, reasons and status strings ship in `fixtures/release-table.json.gz` (`withheld`). Their values, uncertainties, M, host-piece numbers and the reviewer's values for them do not ship:

- **Masking.** The six records ship as masked and redacted copies (`fixtures/records`). Every withheld per-graph entry has `charts`, `M`, `host_piece_u` and `pySecDec` null.
  - So are the producer's host-level pySecDec comparisons of withheld host-events and the addendum's 1 TeV host-piece numbers of withheld hosts.
  - Any other number equal to a withheld number would be null too (none was found).
  - Ratios (U/M, Delta/s) and status strings of withheld graph-events are kept: they state why each graph-event is withheld.
  - The 24 one-ggg graph-events keep their producer entries in the record copies: they are already released (in `benchmarks/gg-wp5-box-batch1-one-ggg`). None of them is a release value of this package.
- **Reviewer files.** These ship only for the 7 released host-events (D0159 and D0165 at both events, D0160 and D0166 at 500 GeV).
- **Digest scan.** `fixtures/withheld-digests.json.gz` lists salted sha256 digests of the 4257 nonzero withheld numbers.
  - `verify.py` digests every number in every package file and requires that none matches.
  - Before release, the steward also scanned the package against the withheld numbers themselves: 0 exact matches, and 0 within 1e-7 relative.

## Limits stated by the producer and the reviewer (unchanged)

- **One K per class.** K = 32 for the whole class, taken from the gate host D0159; production hosts are not K-checked individually (pre-registered).
- **lambda_alt not run.** Production u = rho_class × e_res, with rho_class from the gate host.
- **Longitudinal routes.** The producer's longitudinal parts are single-route (route A), except the gate host D0159 at 500 GeV, which is two-route. At 1 TeV the producer's pySecDec metric QMC aborted (addendum r3), so both parts are route A only. The independent review is their second route.
- **Producer sign control.** The producer's sign control (npts = 24, permuted) failed on hosts D0159, D0165 and D0166 and passed on D0160. The reviewer confirmed the overall sign of all 18 graph-events (flipped hypothesis rejected), and each affected row carries the sign-control label.
- **Reviewer route and deviation.** Value-producing Python (numpy numerator fits and a pySecDec driver), independent of the producer's code.
  - Pre-registered deviation (`fixtures/review/prereg/DEVIATION-supplement3.redacted.md`): sectors 7 and 9 of the longitudinal package were regenerated at FORM optimisation level 1. The optimisation level changes only the form of the generated code, not the integrand.
  - The mixed-momentum three-gluon-vertex control was not integrated for the longitudinal part (its numerator is outside the package's fitted support). It bites at numerator level and at graph level through the metric integral.
  - Supplement 2 had stopped without a result (FORM WorkSpace overflow); supplement 3 completed the 18 graph-events.

## What ships

- `fixtures/release-values.json.gz`: the 18 released per-graph entries of the producer record, unchanged.
- `fixtures/release-table.json.gz`:
  - the 18 released rows of the binding table, verbatim after redaction (`binding_row`, `labels`), plus the precision label, the release-wide labels and the review's max Delta/u_producer;
  - the 42 withheld rows (verdict, reason and status; no value), and the 24 rows released elsewhere.
- `fixtures/graphs.json`: the 12 graphs with stable id, cell, the dashboard row at the parent commit, same-name rows in the other cell, released and withheld events, labels by event and the dashboard move.
- `fixtures/records/`: masked and redacted copies of the producer record, addendum r3, the independent review and its supplements 1, 2 and 3.
- `fixtures/producer/`: the 12 files the producer record cites (`files_sha256`): code, pre-registration and gate files. They are byte-exact where clean, otherwise redacted (paths).
- `fixtures/review/`: the review's pinned code, its pre-registration and deviation, the supplement-3 comparison (`out/cmp/compare-supp`), the reviewer's assembled values (`out/mine-supp`), fits and pySecDec results of the released host-events.
- `fixtures/provenance.json.gz`: for every copy, its original sha256, the record that cites it, and how it ships; the files not shipped, and why.
- `fixtures/withheld-digests.json.gz`: the digest list above.
- `catalogue-entry.json`: source rows for the dashboard catalogue. It lists files only (README, release table, graphs, results, verifier).

**Redaction rule.** It applies to every string, key names included. Private paths become `<private path>`, the reviewer's working directory `<review directory>`, quota-receipt names `<quota receipt>`, the user and host names `<user>` and `<host>`. The producer's account label becomes "producer", the reviewer's "reviewer", and any other account label "another account". Redacted text files carry a header naming the original's sha256.

## verify.py

`python3 -B -I verify.py` runs the checks below. It then runs 15 negative controls; each must make exactly its stated checks fail. Finally it compares the run with `results.json`.

- **manifest, pins:** file hashes, and the hashes the records cite.
- **selection, ids_cells:** the 18 / 42 split (and the 24 released elsewhere); one stable id per graph; cells by loop (4 + 8); the dashboard move.
- **central_values, producer_not_reviewer:** the released entries equal the producer record bit for bit, and no released value is the reviewer's.
- **structure:** U_abs, M, U/M and max U/M recomputed; graph = metric + longitudinal to 1e-14 M.
- **chart_transport:** the four charts are exact exp(l ε) transports of one another, to 1e-9 M (measured worst: about 1.3e-10 M, far below u).
- **bubble_relation:** host sharing. The ghost and gluon loops of each host equal (C_A/T_F) c_X/c × the host's light-quark loop, to 1e-12.
- **producer_status:** labels and status strings recomputed with the producer's rule; the only flag is the failed sign control.
- **release_labels:** exact labels, the precision label from the review's `psd_integrations`, and the release-wide labels.
- **review_comparison:** all 1080 reviewer entries, the table's statistics, the sign audit, the u audit and all 42 controls recomputed from the shipped reviewer values.
- **withheld:** masking, plus the digest scan.
- **catalogue, hygiene, readme.**

Measured values are in `results.json`.
