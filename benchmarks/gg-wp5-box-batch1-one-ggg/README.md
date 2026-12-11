# gg WP5 box insertions, batch 1: hosts with one three-gluon vertex (18 graphs, 24 graph-events)

## Read this first

- **What.** 18 two-loop g g → t t̄ H graphs from WP5 v5 batch 1. Each one is a one-loop box host with one three-gluon vertex in the loop (class one-ggg). A light-quark, ghost or gluon loop dresses a massless gluon line of that host.
  - The 18 graphs come from 6 hosts, each with its light-quark-loop graph and the ghost-loop and gluon-loop partners from the bubble relation.
  - The host families are X46cee4b052 (hosts D0464, D0471) and X4c509f1973 (hosts D0466, D0477, D0494, D0505).
- **Cells.**
  - 6 light-quark-loop graphs (n_l^1) belong to gg-two_loop_born-1, and 12 ghost-loop and gluon-loop graphs (n_l^0) to gg-two_loop_born-0. All 18 are in the dashboard group massless-bubble-insertions.
  - At the parent commit every one of the 18 was `not_started`. Stable ids (the dashboard graph_id) and cells are in `fixtures/graphs.json` and in the table below.
  - 10 display names also occur in the *other* cell with a different graph_id. Match by stable id, never by name.
- **Release.** 24 graph-events are released with label and 60 graph-events of the same batch are withheld.
  - **Archived only (500 GeV), 12 graphs.** Hosts D0464, D0466, D0471 and D0477, 3 graphs each. Their 1 TeV events are not converged in the producer's run and are withheld.
  - **Both events (500 GeV and 1 TeV), 6 graphs, 12 graph-events.** Hosts D0494 and D0505, 3 graphs each.
  - The release table is the reviewer's **binding unified table** in the independent review supplement (sha256 f0a53a08…). It supersedes the base review's table, whose label strings were truncated at 400 characters.
- **Values.** `fixtures/release-values.json.gz` holds the producer's per-graph entries of the producer record (sha256 79ece557…), **copied unchanged**.
  - Each entry covers 4 charts (μ² = 1 raw and exp, μ = m_t raw and exp) × 3 parts (graph, metric, longitudinal) × ε⁻⁴…ε⁰, as [Re, Im].
  - Events: `archived` is √s = 500 GeV with m_t = 173.3 GeV; `authors1tev` is √s = 1 TeV with m_t = 175 GeV.
  - The central value is route A (the producer's gg_crossline integrator).
- **Uncertainty.** `u_abs` per order is the producer's absolute uncertainty, unchanged.
  - It is built as u = max(e_res, e_lambda) on the gate host and as rho_class × |G80 − G64| on production hosts, with rho_class = 6.8 for this class.
  - `U_abs` is the per-chart maximum and `M` the largest graph coefficient over the four charts. Every released graph-event has max U/M ≤ 1e-3; the largest is 0.00041.
- **Review.** The independent reviewer was Claude Opus 5.5, fresh context, independent account. It recomputed all 24 released graph-events by its own diagrammatic route (pySecDec), in every chart, part and order.
  - All 1440 entries PASS; the largest Delta/s is 2.07.
  - Signs are confirmed: the flipped hypothesis fails on every graph-event.
  - The near-cancellation labels are confirmed independently.
- **u resolution (applies to every released graph-event).** The reviewer's precision is ~1e-6 M, so the producer's u is neither refuted nor confirmed below that level. Delta/u_producer reaches 2.77e+03, dominated by the reviewer's error. See "Labels".
- **Check.** `python3 -B -I verify.py`, standard library only, from a checkout or a clean `git archive`.

## Graphs

| graph | stable id | cell | loop | host | family | released | producer route |
|---|---|---|---|---|---|---|---|
| D0344 | `e9448300735b5f5a3440865db506a2ff` | gg-two_loop_born-0 | ghost loop | D0464 | X46cee4b052 | 500 GeV (archived only) | metric two-route, longitudinal route A |
| D0821 | `755315b9d56aaa72f199b80d3bb3d7d3` | gg-two_loop_born-0 | gluon loop | D0464 | X46cee4b052 | 500 GeV (archived only) | metric two-route, longitudinal route A |
| D0464 | `e191a7a934c4b0da78dca4867568a84b` | gg-two_loop_born-1 | light-quark loop | D0464 | X46cee4b052 | 500 GeV (archived only) | metric two-route, longitudinal route A |
| D0346 | `63b409e9c0dab714c2e3200624757f41` | gg-two_loop_born-0 | ghost loop | D0466 | X4c509f1973 | 500 GeV (archived only) | two-route |
| D0824 | `b170de53b67b792cd591dd8d19618c55` | gg-two_loop_born-0 | gluon loop | D0466 | X4c509f1973 | 500 GeV (archived only) | two-route |
| D0466 | `5c012e92824408943567052b5df8450d` | gg-two_loop_born-1 | light-quark loop | D0466 | X4c509f1973 | 500 GeV (archived only) | two-route |
| D0354 | `c95fdb865a5ae50c861b1609a1be4461` | gg-two_loop_born-0 | ghost loop | D0471 | X46cee4b052 | 500 GeV (archived only) | metric two-route, longitudinal route A |
| D0838 | `36f06b0857d176e41e49982aad9322b5` | gg-two_loop_born-0 | gluon loop | D0471 | X46cee4b052 | 500 GeV (archived only) | metric two-route, longitudinal route A |
| D0471 | `c1ad002f1bc4368ccd10a33885d9936d` | gg-two_loop_born-1 | light-quark loop | D0471 | X46cee4b052 | 500 GeV (archived only) | metric two-route, longitudinal route A |
| D0360 | `94b6f4c8a4c4e00872ac61ea39c0b421` | gg-two_loop_born-0 | ghost loop | D0477 | X4c509f1973 | 500 GeV (archived only) | metric two-route, longitudinal route A |
| D0847 | `82ecffc216c0e8c0312873b1c517b4e5` | gg-two_loop_born-0 | gluon loop | D0477 | X4c509f1973 | 500 GeV (archived only) | metric two-route, longitudinal route A |
| D0477 | `8d041971662e3188af49e51eb475fa5d` | gg-two_loop_born-1 | light-quark loop | D0477 | X4c509f1973 | 500 GeV (archived only) | metric two-route, longitudinal route A |
| D0374 | `16ba8e151feebd1a6a2faefe067de62b` | gg-two_loop_born-0 | ghost loop | D0494 | X4c509f1973 | 500 GeV + 1 TeV | metric two-route, longitudinal route A |
| D0866 | `d57dafb0b74c221228c726732b6f0647` | gg-two_loop_born-0 | gluon loop | D0494 | X4c509f1973 | 500 GeV + 1 TeV | metric two-route, longitudinal route A |
| D0494 | `eea3f44139ef6b4e6347d47113d9e327` | gg-two_loop_born-1 | light-quark loop | D0494 | X4c509f1973 | 500 GeV + 1 TeV | metric two-route, longitudinal route A |
| D0388 | `92528a5cb9eb8ab65cc6f8c19ff9b3db` | gg-two_loop_born-0 | ghost loop | D0505 | X4c509f1973 | 500 GeV + 1 TeV | metric two-route, longitudinal route A |
| D0889 | `b70a01f3db8f478efb4a3843174d3c77` | gg-two_loop_born-0 | gluon loop | D0505 | X4c509f1973 | 500 GeV + 1 TeV | metric two-route, longitudinal route A |
| D0505 | `083f9e6c1782f4ca643aed3fd13aecd7` | gg-two_loop_born-1 | light-quark loop | D0505 | X4c509f1973 | 500 GeV + 1 TeV | metric two-route, longitudinal route A |

Display names that also occur in the other cell with a different graph_id: D0374, D0388, D0464, D0466, D0471, D0477, D0494, D0505, D0838, D0847.

## Labels

Every released graph-event carries the binding table's labels verbatim (`fixtures/release-table.json.gz`, field `labels`). The redaction rule replaces the producer's account label with "producer"; nothing else in the labels changes. Every released graph-event also carries the release-wide u-resolution label.

- **Route labels.** These come from the producer's `route_label`:
  - `two-route`, 3 graph-events:

    > producer route: two-route (metric and longitudinal cross-checked by producer); values independently confirmed by this review

  - `metric two-route, longitudinal single-route (route A)`, 21 graph-events:

    > producer route: metric two-route, longitudinal single-route (route A); longitudinal piece independently confirmed only by this review

- **archived only, 12 graph-events** (hosts D0464, D0466, D0471, D0477, at 500 GeV):

  > archived only: authors1tev withheld (not converged)

- **near-cancellation, 46 labels on 9 graph-events** (D0464 host at 500 GeV; D0494 host at both events).
  - Each label names one μ = m_t chart and part whose ε⁰ coefficient nearly cancels. There the relative uncertainty u/|c0| exceeds 1e-3, while U/M stays ≤ 1e-3.
  - The format is the producer's, for example:

  > near-cancellation [archived|mu=mt|exp graph]: mu=mt eps^0 relative uncertainty 0.0053 is large only because of the near-cancellation (|c0|/M = 0.037, U/M = 0.0002)

  - `verify.py` (check `producer_status`) regenerates every one of them from the released values with the producer's rule.

- **u resolution, all 24 graph-events.** This is the review's own statement, verbatim after redaction:

  > u resolution (independent review): producer u not confirmable below ~1e-6 M: my integration errors are coarser than producer quoted u; no u understated, but Delta/u_producer reaches 2.77e+03 (my error dominated).

  - The reviewer's rule: an entry PASSes when |Delta| ≤ max(3 s, 1e-7 M_mine), with s = hypot(u_producer, u_mine), u_mine = 3 err_mine + 1e-12 |mine|, and M_mine = max |mine| over the orders of that chart and part.
  - No entry shows the producer's u understated, but the reviewer cannot test it below ~1e-6 M.

Per graph-event labels:

| graph | event | labels (count) | max Delta/s | max Delta/u_producer |
|---|---|---|---|---|
| D0344 | 500 GeV | near-cancellation ×5; route: metric two-route, longitudinal route A; archived only; u resolution | 0.298 | 3.39 |
| D0346 | 500 GeV | route: two-route; archived only; u resolution | 2.07 | 2.77e+03 |
| D0354 | 500 GeV | route: metric two-route, longitudinal route A; archived only; u resolution | 0.395 | 85.3 |
| D0360 | 500 GeV | route: metric two-route, longitudinal route A; archived only; u resolution | 1.82 | 187 |
| D0374 | 500 GeV | near-cancellation ×4; route: metric two-route, longitudinal route A; u resolution | 0.439 | 841 |
| D0374 | 1 TeV | near-cancellation ×6; route: metric two-route, longitudinal route A; u resolution | 0.978 | 268 |
| D0388 | 500 GeV | route: metric two-route, longitudinal route A; u resolution | 0.805 | 237 |
| D0388 | 1 TeV | route: metric two-route, longitudinal route A; u resolution | 0.564 | 1.49e+03 |
| D0464 | 500 GeV | near-cancellation ×5; route: metric two-route, longitudinal route A; archived only; u resolution | 0.298 | 0.689 |
| D0466 | 500 GeV | route: two-route; archived only; u resolution | 2.07 | 1.25e+03 |
| D0471 | 500 GeV | route: metric two-route, longitudinal route A; archived only; u resolution | 0.396 | 84.7 |
| D0477 | 500 GeV | route: metric two-route, longitudinal route A; archived only; u resolution | 1.65 | 235 |
| D0494 | 500 GeV | near-cancellation ×4; route: metric two-route, longitudinal route A; u resolution | 0.439 | 195 |
| D0494 | 1 TeV | near-cancellation ×6; route: metric two-route, longitudinal route A; u resolution | 0.605 | 252 |
| D0505 | 500 GeV | route: metric two-route, longitudinal route A; u resolution | 0.807 | 230 |
| D0505 | 1 TeV | route: metric two-route, longitudinal route A; u resolution | 0.564 | 1.62e+03 |
| D0821 | 500 GeV | near-cancellation ×6; route: metric two-route, longitudinal route A; archived only; u resolution | 0.298 | 0.689 |
| D0824 | 500 GeV | route: two-route; archived only; u resolution | 2.07 | 1.3e+03 |
| D0838 | 500 GeV | route: metric two-route, longitudinal route A; archived only; u resolution | 0.395 | 84.8 |
| D0847 | 500 GeV | route: metric two-route, longitudinal route A; archived only; u resolution | 1.13 | 228 |
| D0866 | 500 GeV | near-cancellation ×4; route: metric two-route, longitudinal route A; u resolution | 0.444 | 188 |
| D0866 | 1 TeV | near-cancellation ×6; route: metric two-route, longitudinal route A; u resolution | 0.626 | 257 |
| D0889 | 500 GeV | route: metric two-route, longitudinal route A; u resolution | 0.807 | 233 |
| D0889 | 1 TeV | route: metric two-route, longitudinal route A; u resolution | 0.564 | 1.58e+03 |

## Withheld: 60 graph-events (no value ships)

- **18 two-ggg graph-events, family X4a2ee4496e.** Hosts D0159, D0160, D0165 and D0166 at 500 GeV, plus D0159 and D0165 at 1 TeV.
  - The reviewer verified their metric piece and confirmed the sign. Its longitudinal package did not finish within the authorisation (a FORM WorkSpace overflow in 2 of 10 sectors).
  - Under the pre-registered rule they stay withheld; a further supplement review is pending.
- **18 unconverged 1 TeV graph-events.** These are hosts D0464, D0466, D0471 and D0477 (whose 500 GeV events ship) and D0160 and D0166.
  - The producer's route-A long_direct piece is not converged at 1 TeV: max U/M ranges from 2.8 to 2.7e3, and the pole bounds fail.
- **24 not-computed graph-events, family X3e34784514.** Hosts D0462, D0474, D0490 and D0502 at both events.
  - Route A cannot integrate them: its endpoint subtraction is second order, and these hosts need third order.

Their verdicts, reasons and status strings ship in `fixtures/release-table.json.gz` (`withheld`). Their values, uncertainties, M, host-piece numbers and the reviewer's values for them do not ship:

- **Masking.** The four records ship as masked and redacted copies (`fixtures/records`). Every withheld per-graph entry has `charts`, `M`, `host_piece_u` and `pySecDec` null.
  - So are the producer's host-level pySecDec comparisons of withheld host-events and the addendum's 1 TeV host-piece numbers of withheld hosts.
  - Any other number equal to a withheld number is null too (for example the D0159 gate pieces in the producer's gate files).
  - Ratios (U/M, Delta/s) and status strings of withheld graph-events are kept: they state why each graph-event is withheld.
- **Reviewer files.** These ship only for the released host-events. The comparison file is filtered to the 24 released graph-events.
- **Digest scan.** `fixtures/withheld-digests.json.gz` lists salted sha256 digests of the 10370 nonzero withheld numbers.
  - `verify.py` digests every number in every package file and requires that none matches.
  - Before release, the steward also scanned the package against the withheld numbers themselves: 0 exact matches, and 0 within 1e-7 relative.

## Limits stated by the producer and the reviewer (unchanged)

- **One K per class.** The K check failed for both classes at K = 16, so K = 32 is used for the whole class. The K is taken from the gate host, and production hosts are not K-checked individually (pre-registered).
- **lambda_alt not run.** The lambda_alt runs (optional item 4) were not done. Production u = rho_class × |G80 − G64|, with rho_class from the gate host.
- **Longitudinal routes.** The longitudinal parts are single-route (route A) in production, except D0466 at 500 GeV, which is two-route. The independent review is their second route.
- **pySecDec metric aborts at 1 TeV.** Addendum r3 corrects the record: the pySecDec metric QMC aborted at 1 TeV for five hosts (D0159, D0160, D0165, D0166, D0471). None of these ships at 1 TeV.
- **Producer sign control.** It passes for all six released hosts (deviation ≤ 1.4e-11 against the 0.05 criterion).
- **Reviewer route.** The reviewer used value-producing Python (numpy numerator fits and a pySecDec driver), independent of the producer's code.
  - Its longitudinal packages use the fitted monomial support (34 monomials in these classes). Dropped coefficients are below 1e-9 × max, as asserted.
  - The control NC1b (flipped three-gluon vertex) was judged on the metric part only.
- **Supplement correction.** The base review's release-table labels were truncated at 400 characters and used one generic route label. The supplement's unified table replaces them with exact labels; the release verdicts of all 84 rows are unchanged.

## What ships

- `fixtures/release-values.json.gz`: the 24 released per-graph entries of the producer record, unchanged.
- `fixtures/release-table.json.gz`:
  - the 24 released rows of the binding table, verbatim after redaction (`binding_row`, `labels`), plus the release-wide label and the review's max Delta/u_producer;
  - the 60 withheld rows (verdict, reason and status; no value).
- `fixtures/graphs.json`: the 18 graphs with stable id, cell, the dashboard row at the parent commit, same-name rows in the other cell, released and withheld events, and the labels by event.
- `fixtures/records/`: masked and redacted copies of the producer record, addendum r3, the independent review and its supplement.
- `fixtures/producer/`: the 12 files the producer record cites (`files_sha256`): code, pre-registration and gate files. They are byte-exact where clean; otherwise redacted (paths) or masked (D0159 gate numbers).
- `fixtures/review/`: the review's pinned code, its pre-registration, the comparison (filtered), and the reviewer's assembled values, fits and pySecDec results of the released host-events.
- `fixtures/provenance.json.gz`: for every copy, its original sha256, the record that cites it, and how it ships; the files not shipped, and why.
- `fixtures/withheld-digests.json.gz`: the digest list above.

**Redaction rule.** It applies to every string, key names included. Private paths become `<private path>`, the reviewer's working directory `<review directory>`, quota-receipt names `<quota receipt>`, the user and host names `<user>` and `<host>`. The producer's account label becomes "producer", the reviewer's "reviewer", and any other account label "another account". Redacted text files carry a header naming the original's sha256.

## verify.py

`python3 -B -I verify.py` runs the checks below. It then runs 12 negative controls; each must make exactly its stated checks fail. Finally it compares the run with `results.json`.

- **manifest, pins:** file hashes, and the hashes the records cite.
- **selection, ids_cells:** the 24 / 60 split; one stable id per graph; cells by loop (6 + 12).
- **central_values, producer_not_reviewer:** the released entries equal the producer record bit for bit, and no released value is the reviewer's.
- **structure:** U_abs, M, U/M and max U/M recomputed; graph = metric + longitudinal to 1e-14 M.
- **chart_transport:** the four charts are exact exp(l ε) transports of one another, to 1e-9.
- **bubble_relation:** the ghost and gluon loops equal (C_A/T_F) c_X/c × the light-quark loop, to 1e-12.
- **producer_status:** labels and status strings recomputed with the producer's rule.
- **release_labels:** exact labels.
- **review_comparison:** all 1440 reviewer entries and the table's statistics recomputed from the shipped reviewer values; ggg_mixed control recomputed.
- **withheld:** masking, plus the digest scan.
- **hygiene, readme.**

Measured values are in `results.json`.
