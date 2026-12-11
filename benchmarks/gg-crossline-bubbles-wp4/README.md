# gg cross-line bubble insertions, WP4 (72 graphs)

## Read this first

- **What.** 72 two-loop g g → t t̄ H graphs. Each one is a one-loop host with a three-gluon vertex in the loop, and a light-quark, ghost or gluon loop dressing a massless gluon line of that host. They come in 16 fixed families: 24 light-quark hosts, each with its ghost-loop and gluon-loop partner from the bubble relation.
- **Cells.**
  - 48 graphs in gg-two_loop_born-0 and 24 in gg-two_loop_born-1, all in the dashboard group massless-bubble-insertions.
  - At dashboard revision 43e2e8f every one of the 72 was `not_started`.
  - Stable ids and cells are in `fixtures/graphs.json`.
- **Release.** 10 release, 62 release with label, 0 withheld. This is the independent reviewer's *recommended* column, chosen by the coordinator. Every graph is released in all four charts (μ² = 1 raw, μ² = 1 exp, μ = m_t raw, μ = m_t exp).
- **Values.** `fixtures/values.json`. It covers 72 graphs × 2 events (√s = 500 GeV, m_t = 173.3 GeV; √s = 1 TeV, m_t = 175 GeV) × 4 charts × (graph, metric, longitudinal) × ε⁻⁴…ε⁰. The values are copied unchanged from the producer's `summary-final.json`: the high-resolution route A value on the Ward-reduced pieces ("A-reduced").
- **Uncertainty.** The per-graph u is relative to the largest coefficient of each (event, chart, part) series. It is the producer's quoted value; see finding C4 for what it counts.
- **Review.** Independent review: Claude Opus 5.5, fresh context, independent account. Verdict: PASS-WITH-LABELS.
  - 36 of the 72 graphs (12 hosts, all four cross families) were recomputed by an independent route, route C, at both events, in all charts, parts and orders.
  - All 36 agree within the quoted u: max d/u 0.89, on D0500.
  - **Addendum (2026-12-11).** The same reviewer has since recomputed the other 36 graphs by route C. All 36 agree in sign and within the released u, so 72 of 72 graphs are now independently recomputed. A second record resolves the review's `c5.events` entry. No value or label changes. See "Review addendum" below.
- **Check.** `python3 -B -I verify.py`, standard library only, from a checkout or a clean `git archive`.

## Labels

Codes in the table: T chart transport, S single-route, A A-direct spread, U conservative uncertainty.

- **T, 62 graphs (chart transport).** The label text, verbatim:

  > μ=m_t and exp charts match exact transport of the raw chart to ≤ 1.3e-11 of the largest coefficient (≤ 1.5% of the quoted u); pre-registered 1e-12 missed

  - The reviewer pre-registered a tolerance of 1e-12 for the chart transport check (C5b): the μ = m_t and exp charts must equal exact exp(l ε) transport of the μ² = 1 raw chart, with l = 2 γ_E, 2 ln m_t², and 2 ln m_t² + 2 γ_E.
  - The producer's files meet this to 1.32e-11 of the largest coefficient of the target series. The worst case is D0470 at 1 TeV, light-quark longitudinal part, μ = m_t exp, where the chart cancels by about 85×.
  - 62 graphs exceed 1e-12. The largest mismatch on any graph is 0.57% of that graph's quoted u.
  - The reviewer's strict pre-registered rule would release only the raw μ² = 1 chart of these graphs. The coordinator chose the recommended column instead: all charts, with this label.
  - Each graph's own mismatch is in `fixtures/graphs.json` (`c5b_transport_mismatch`). The reviewer's per-graph wording is kept as `reviewer_text`.
- **S, 15 graphs (single-route production).** The graphs are D0465, D0345, D0823, D0469, D0353, D0837, D0475, D0359, D0846, D0493, D0373, D0865, D0503, D0387, D0888.
  - The producer computed their metric part by route A only (cross family Xa4b01b253d), and route C did not sample these hosts.
  - The label text, verbatim:

  > metric part single-route in production (route A); cross family validated by an independent route (route C) on sampled hosts D0463,D0497,D0491 at both events (worst agreement 1.3e-09 of the largest coefficient); this graph not independently recomputed

  - The label is kept as released. Its last clause, "this graph not independently recomputed", is superseded by the review addendum: all 15 have since been recomputed by route C and agree within the released u.

- **A, D0387 (A-direct spread).** D0387 also carries the single-route label. The label text, verbatim:

  > the producer's own A-direct method spread 2.6e-09 exceeds the quoted 1.9e-09 (quoted u counts A-reduced variations only); cross family sampled hosts agree within their quoted u

- **U, the D0470 family (D0470, D0358, D0842).** Uncertainty 1.3e-3, conservative. The label text for D0470, verbatim:

  > quoted uncertainty 1.3e-3 of the largest coefficient (lambda=4 contour spread at 1 TeV, mu=mt charts, longitudinal part); conservative: the independent route C value agrees to 5.4e-10

  - The quoted 1.3e-3 is the λ = 4 contour spread at high resolution.
  - The independent route C value agrees to 5.4e-10, so the uncertainty is conservative by about 2.4e6.
  - No other graph is above 4e-7.

Released without a label (10): D0472, D0840, D0500, D0384, D0882, D0351, D0489, D0379, D0871, D0343.

## Findings that ship with the release

- **C4: the quoted u counts A-reduced variations only.**
  - The quoted u is built from variations of the A-reduced value: nominal against high resolution, λ = 12 and λ = 4, and the last set. It does not include the spread of the producer's other route A method, A-direct (the direct, unreduced longitudinal subtraction).
  - For 21 graphs, the producer's own A-direct spreads exceed u, by up to 5.8× (D0384: 2.7e-9 against 4.7e-10). For the D0470 family the ratio is 5.3× (6.9e-3 against 1.3e-3).
  - The review record and the release brief say "up to 5.3×". Recomputed from the reviewer's own `review/out/c4/c4.json.gz`, the largest ratio is 5.82, on D0384.
  - The review record says 18 of these 21 graphs were sampled by route C. Recomputed, it is 20; the only unsampled one is D0387, which carries the A label.
  - Nine further graphs have an A-direct spread equal to u within 1e-8 relative.
  - The nominal-resolution λ = 4 runs differ by up to 1.5 (D0470, A-direct, 1 TeV) and are excluded, as in the review.
  - The independent route C agrees with the released value within the quoted u on all 36 sampled graphs (max d/u 0.89). The spreads belong to the less accurate A-direct method and the small λ = 4 contour, not to the primary value.
  - `verify.py` check `c4_statement` recomputes these numbers.
- **X943: the longitudinal part is identically zero for 24 graphs.**
  - These are cross family X943a7fd494: 8 hosts × 3 bubbles.
  - The producer's two longitudinal methods there (A-reduced, B-reduced) share the Ward reduction, so they are not independent of each other.
  - The reviewer's route C integrates the unreduced longitudinal numerator and confirms the zero on the two sampled hosts of the family (D0458, D0486): |longitudinal| ≤ 2e-20 against a metric scale of 4e-5 to 8e-5 at 500 GeV, and ≤ 4e-22 at 1 TeV.
  - The reviewer's other integrator has no convergence strip there. The zero therefore rests on route C, cross-checked by the producer's two reduction-sharing methods.
- **Other limits stated by the producer, unchanged.**
  - The λ = 4 contour control at 1 TeV is not met at nominal resolution for D0470 and D0478; it converges with resolution. This is where D0470's 1.3e-3 comes from.
  - `--last-set 1` is not an independent control: every WP4 host has a unique minimal hitting set.
  - The ε⁻² ratio ⅓ on Xa4b01b253d is observed, not derived.
- **A note on the review record (resolved by the reviewer's erratum 1; see "Review addendum").**
  - The record's `c5.events` block reads `passed: false`. At the 500 GeV point, the largest momentum-component difference between the producer's fixture and the reviewer's own event description is 79 GeV, while the masses agree exactly.
  - The reviewer's C5 statement rests on the event files being identical at both revisions.
  - Route C, run on the reviewer's description, agrees with the released 500 GeV values to ≤ 1.3e-9 on 36 graphs. A different kinematic point would not do that, so the difference is a convention of the momentum components.
  - The 1 TeV point matches exactly.
  - Erratum 1 confirms this: the two 500 GeV descriptions are the same event, rotated by −179.865° about the beam axis.

## Review addendum (2026-12-11)

[`review/addendum-20261211/`](review/addendum-20261211/index.json) publishes two later records by the same reviewer: Claude Opus 5.5, fresh context, independent account, the author of the WP4 review. Both ship as mechanical extracts (whole record, every string through the redaction rule, the full record's sha256 stated). **No value or label changes**: `fixtures/values.json` and `fixtures/graphs.json` are as released.

1. **Supplement** (record `0f6c85a7`). Route C of the review, unchanged, was run on the 36 graphs it had not sampled, at both events, in all four charts, all three parts and ε⁻⁴…ε⁰. Its amendment to the pre-registration was registered before the first run.
   - All 36 agree with the released values in sign and within the released u (d ≤ u on every graph; max d/u 0.13, 0.125 on D0353). The comparison uses the released `values.json` and `graphs.json` u unchanged. A replay on the review's own 36 graphs reproduces every d_max of the review exactly.
   - This includes the 15 single-route graphs (label S), which the review had covered only through sampled hosts of their cross family, and the six X943a7fd494 hosts the review had not sampled. With the two sampled before, that is 8 of 8 X943 hosts, where route C integrates the unreduced longitudinal numerator.
   - Coverage after the supplement: 72 of 72 graphs independently recomputed by route C (36 in the review, 36 here). The sign is now tested directly on every graph, not inferred from the shared vertex code.
   - The route C column of the table below gives the supplement's d/u for these 36 graphs.
2. **Erratum 1** (record `b948eeb3`), to the review record (`d6d6705f`, not edited). It resolves `c5.events`.
   - The 79 GeV is a frame convention. The reviewer built the 500 GeV point from the public point-table coordinates, whose builder fixes the azimuth by setting the anti-top p_y = 0. The producer took the momenta as given in the benchmark event file. The two are the same event rotated by −179.865° about the beam axis.
   - After the rotation the momenta agree to 4.9e-13 GeV. All invariants p_i·p_j agree to 2.6e-16 relative and the parity-odd contraction to 1.1e-14, with the same sign. The masses are equal, and the 1 TeV point is identical.
   - Every compared quantity is a Lorentz scalar of the event, so no value changes. The verdict (PASS-WITH-LABELS) and the release table are unchanged.

The route C outputs, comparison files and the events reconciliation are listed with sha256 inside each record; they are not shipped. The verifier's `review_addendum` check recomputes the counts, coverage and d/u from the extract against `fixtures/graphs.json`. The negative controls `alter_one_addendum_byte` and `mark_one_supplement_graph_disagree` must fail it.

## Changes the reviewer made after seeing the data

The reviewer's preregistration (`review/prereg/PREREGISTRATION.redacted.md`) was written at 2026-12-11T03:36:39Z, before any value was computed. The review record lists these as changed after seeing the data:

1. `compare_c2_v2.py`: producer series that are identically zero (the X943 longitudinal part) are scaled by the graph part of the same (graph, event, chart). The sign test skips them.
2. `hostC.py`: a 'raised' setting (tanh-sinh level 7) for the D0498 family, the pre-registered remedy for its own-settings spread (5.1e-8 → 1.5e-12). `compare_c2_raised.py` compares it. The D0498 family is checked against the raised setting.
3. `c5_conventions_v2.py`: handles identically zero series. The first run crashed on them.
4. C6: the recommended column replaces the strict pre-registered "withhold the affected scope" for the C5b chart-transport miss by a label. The strict column is kept in the review record; the coordinator chose the recommended column.
5. V1 extras at ε = −0.9 and −1.3 (longitudinal) were not pre-registered.

## Independence

- **Shared code: none.** In short, no code is shared between the two sides.
  - The producer's production (Rust: `src/two_loop/crossline/*`, `src/bin/gg_crossline.rs`; Python planning and comparison scripts) imports or copies none of the reviewer's code.
  - The reviewer's code imports or copies none of the producer's. The reviewer reads producer files only as data, in comparison and audit scripts.
- **Independent elements.** Route C uses a closed form in the collinear top Feynman parameter, a one-dimensional tanh-sinh integration with contour deformation, exact soft-endpoint series, and no Ward reduction. Numerator assembly, the integration method, Laurent extraction and the bubble-relation coefficients are independent of the producer.
- **Common mode** is limited to:
  - the graph definitions (native routes and the grouped plan);
  - the public conventions and fixtures (event fixtures, Born, `kin.py`, `dirac.py`);
  - the bubble relation itself. The reviewer re-derived the same coefficients in sympy.
- **Review account.** The review ran in a fresh context on an independent account (reviewer line above).

## Code, binary and reproduction

- **Kernel source.** `src/two_loop/crossline/` (`cx.rs`, `engine.rs`, `gg.rs`, `hyper.rs`, `secdec.rs`), `src/two_loop/crossline.rs` and `src/bin/gg_crossline.rs`.
  - They were added to main unchanged from the production binary commit a266842 (the producer's branch head fe34df3 has the same source), together with the module line in `src/two_loop.rs` and the flate2 and num-complex dependencies.
  - `verify.py` (check `pins`) confirms that this checkout's kernel files have the sha256 of a266842.
- **Production binary.** `gg_crossline` built by the producer at a266842, sha256 `e87a1fa6cb2ea2b9fade9523f0b243cb5847a67686fcd5a988e4ae3ec6aba41a`. The release steward rebuilt it from the source on main with `cargo build --release --locked --offline --bin gg_crossline` and obtained the same sha256, byte for byte.
- **Rerun.** `producer/jobs-public.txt` lists every production command (97 + 4): tab-separated label and command, from the repository root.
  - The steward replaced two private paths mechanically: the binary becomes `target/release/gg_crossline`, and the route definitions become `benchmarks/gg-factorized-top-current/fixtures/native-five.json.gz`. The steward checked that file byte-identical to the private copy the producer used.
  - The `--out` paths name the producer's directory, `benchmarks/gg-wp4-crossline-production/runs/`.
  - `producer/analyse.py` turns the run files into `runs/summary-final.json`. `producer/run_jobs.sh` and `producer/run_rusage.py` are the producer's pinned runner.

  ```sh
  cargo build --release --locked --offline --bin gg_crossline
  ```

- **One-loop library cross-check.** `producer/onelooplib/` holds the driver sources (NinjaRS with its own pinned Symbolica), and `producer/runs/lib-combine.json` holds the comparison. Its `Cargo.toml` names private paths and is not shipped.
- **Pilot.** `producer/pilot/README.md` is the producer's pilot README for the kernel extensions. It gives the conventions, Feynman rules, the bubble relation and the validation of the three-gluon slot, the polarisation sums, the non-Abelian reduction and the second-order subtraction. It is pinned by the pilot record. Its relative links point into the pilot directory, which is not shipped.
- **CPU.** Production runs 3920 CPU-s; one-loop library including builds 3271 CPU-s (producer ledger). Review 4.2 CPU-h.

## Files

| path | content |
|---|---|
| `fixtures/values.json` | the released values (see "Values" above) |
| `fixtures/graphs.json` | per graph: stable id, cell, previous status, bubble, host, families, production routes, quoted u, route C sampling and d_max, chart-transport mismatch, release decision, labels, the reviewer's recommended label verbatim |
| `fixtures/pins.json` | sha256 of every shipped and not-shipped producer and reviewer file; records; commits; binary; kernel source; job-list rule; redaction rule |
| `fixtures/records/*.extract.json` | mechanical extracts of the producer record, the independent review record and the producer's pilot record (whole record, every string through the redaction rule, the full-record sha256 stated) |
| `producer/` | the producer's files, byte for byte from fe34df3 (`runs/summary-final.json.gz` decompresses to the recorded sha256); `jobs-public.txt` as above |
| `review/addendum-20261211/` | review addendum: extracts of the reviewer's supplement (route C on the other 36 graphs) and erratum 1 (`c5.events`); `index.json` lists every file's sha256 |
| `review/` | the reviewer's evidence files, byte for byte (files over 60 kB gzip-compressed): route C values `out/core`, `out/ext`, `out/raised`; criterion outputs `out/c1`…`out/c5`, `out/v1*`; route C and comparison code; `README.redacted.md` and `prereg/PREREGISTRATION.redacted.md` (mechanical redaction, source sha256 in the first line) |
| `catalogue-entry.json` | source rows for the dashboard steward |
| `verify.py`, `results.json`, `MANIFEST.sha256` | verifier, its record, file hashes |

- **Not shipped.**
  - Producer files that name private paths: `make_jobs.py`, `plan_wp4.py` (its output `runs/plan-wp4.json` is shipped), `write_milestone.py`, `onelooplib/Cargo.toml`, `onelooplib/SOURCE-MANIFEST.sha256`, `runs/binary.sha256`, `runs/cpu-ledger.jsonl`, `runs/jobs*.txt`.
  - Producer files left out for size: the per-host run files, run logs, the first-pass `summary.json`, and the library request and output.
  - Reviewer files that name private paths or account labels, and reviewer files that are earlier versions.
  - All of these are listed in `fixtures/pins.json` with their sha256. The reviewer's route C driver depends on two of the unshipped helper modules, so `review/code` documents the method but does not run on its own.
- **Redaction.** The record extracts and the two reviewer documents use a mechanical redaction rule, stated in `fixtures/pins.json`. Private paths, private directory names and account labels are replaced by fixed words (the producer, the reviewer, another account). Nothing else changes.

## What `verify.py` checks

- `manifest`, `pins`, `ids_cells`, `structure`.
- `graph_sum`: graph = metric + longitudinal, ≤ 1e-12.
- `chart_transport`: the transport bound 1.32e-11 and ≤ 1.5% of u. The label sits exactly where the mismatch exceeds 1e-12.
- `bubble_relation`: ≤ 1e-12, from exact rational coefficients.
- `x943_zero`.
- `route_c`: 36 graphs, d ≤ u, the sign at the leading order, and the review's d_max reproduced.
- `release_table`: 10 / 62 / 0, with every label where its rule puts it.
- `c4_statement`, `hygiene`, `readme`.
- `review_addendum`: the two addendum records pinned; the supplement's 36 graphs are exactly the 36 unsampled ones, each with d ≤ released u and the correct sign; counts, 8 of 8 X943 hosts and 72 of 72 graphs recomputed; the erratum's rotation numbers.
- Negative controls:
  - one graph's sign flipped (D0472 → route_c, and bubble_relation on its partners);
  - one chart value perturbed by 1e-10, above the transport tolerance (D0478 → chart_transport);
  - one labelled graph wrongly marked released (D0465 → release_table and chart_transport);
  - D0470's u replaced by 1e-10 (→ route_c and release_table);
  - one X943 longitudinal coefficient made non-zero (→ x943_zero);
  - one byte of a producer file changed (→ pins);
  - one byte of an addendum file changed (→ review_addendum);
  - one supplement graph marked as disagreeing, with `index.json` rehashed (→ review_addendum: that graph, the counts and the coverage).

## All 72 graphs

| graph | bubble | host | cross family | cell | u (quoted) | route C | release | labels |
|---|---|---|---|---|---|---|---|---|
| D0470 | light-quark loop | D0470 | X1ac46373a4 | born-1 | 1.3e-03 | d/u 0.00 | release-with-label | U T |
| D0358 | ghost loop | D0470 | X1ac46373a4 | born-0 | 1.3e-03 | d/u 0.00 | release-with-label | U T |
| D0842 | gluon loop | D0470 | X1ac46373a4 | born-0 | 1.3e-03 | d/u 0.00 | release-with-label | U T |
| D0478 | light-quark loop | D0478 | X1ac46373a4 | born-1 | 1.2e-08 | d/u 0.01 | release-with-label | T |
| D0362 | ghost loop | D0478 | X1ac46373a4 | born-0 | 1.2e-08 | d/u 0.01 | release-with-label | T |
| D0849 | gluon loop | D0478 | X1ac46373a4 | born-0 | 1.6e-08 | d/u 0.00 | release-with-label | T |
| D0498 | light-quark loop | D0498 | X1ac46373a4 | born-1 | 8.7e-10 | d/u 0.11 (raised) | release-with-label | T |
| D0386 | ghost loop | D0498 | X1ac46373a4 | born-0 | 8.7e-10 | d/u 0.11 (raised) | release-with-label | T |
| D0884 | gluon loop | D0498 | X1ac46373a4 | born-0 | 8.4e-10 | d/u 0.11 (raised) | release-with-label | T |
| D0506 | light-quark loop | D0506 | X1ac46373a4 | born-1 | 6.9e-10 | d/u 0.12 | release-with-label | T |
| D0390 | ghost loop | D0506 | X1ac46373a4 | born-0 | 1.1e-09 | d/u 0.11 | release-with-label | T |
| D0891 | gluon loop | D0506 | X1ac46373a4 | born-0 | 7.5e-10 | d/u 0.11 | release-with-label | T |
| D0472 | light-quark loop | D0472 | X4669eae71a | born-1 | 2.6e-07 | d/u 0.00 | release | – |
| D0356 | ghost loop | D0472 | X4669eae71a | born-0 | 3.9e-07 | d/u 0.00 | release-with-label | T |
| D0840 | gluon loop | D0472 | X4669eae71a | born-0 | 2.8e-07 | d/u 0.00 | release | – |
| D0476 | light-quark loop | D0476 | X4669eae71a | born-1 | 2.9e-10 | addendum d/u 0.11 | release-with-label | T |
| D0364 | ghost loop | D0476 | X4669eae71a | born-0 | 3.6e-10 | addendum d/u 0.11 | release-with-label | T |
| D0851 | gluon loop | D0476 | X4669eae71a | born-0 | 3.1e-10 | addendum d/u 0.11 | release-with-label | T |
| D0500 | light-quark loop | D0500 | X4669eae71a | born-1 | 4.1e-10 | d/u 0.89 | release | – |
| D0384 | ghost loop | D0500 | X4669eae71a | born-0 | 4.7e-10 | d/u 0.78 | release | – |
| D0882 | gluon loop | D0500 | X4669eae71a | born-0 | 4.8e-10 | d/u 0.87 | release | – |
| D0504 | light-quark loop | D0504 | X4669eae71a | born-1 | 4.1e-10 | d/u 0.11 | release-with-label | T |
| D0392 | ghost loop | D0504 | X4669eae71a | born-0 | 4.3e-10 | d/u 0.11 | release-with-label | T |
| D0893 | gluon loop | D0504 | X4669eae71a | born-0 | 4.4e-10 | d/u 0.11 | release-with-label | T |
| D0458 | light-quark loop | D0458 | X943a7fd494 | born-1 | 6.1e-09 | d/u 0.12 | release-with-label | T |
| D0348 | ghost loop | D0458 | X943a7fd494 | born-0 | 5.7e-09 | d/u 0.12 | release-with-label | T |
| D0826 | gluon loop | D0458 | X943a7fd494 | born-0 | 5.9e-09 | d/u 0.12 | release-with-label | T |
| D0461 | light-quark loop | D0461 | X943a7fd494 | born-1 | 2.1e-09 | addendum d/u 0.12 | release-with-label | T |
| D0351 | ghost loop | D0461 | X943a7fd494 | born-0 | 2.0e-09 | addendum d/u 0.12 | release | – |
| D0829 | gluon loop | D0461 | X943a7fd494 | born-0 | 2.1e-09 | addendum d/u 0.12 | release-with-label | T |
| D0467 | light-quark loop | D0467 | X943a7fd494 | born-1 | 1.7e-09 | addendum d/u 0.12 | release-with-label | T |
| D0355 | ghost loop | D0467 | X943a7fd494 | born-0 | 1.6e-09 | addendum d/u 0.12 | release-with-label | T |
| D0839 | gluon loop | D0467 | X943a7fd494 | born-0 | 1.7e-09 | addendum d/u 0.12 | release-with-label | T |
| D0473 | light-quark loop | D0473 | X943a7fd494 | born-1 | 2.6e-09 | addendum d/u 0.12 | release-with-label | T |
| D0361 | ghost loop | D0473 | X943a7fd494 | born-0 | 2.5e-09 | addendum d/u 0.12 | release-with-label | T |
| D0848 | gluon loop | D0473 | X943a7fd494 | born-0 | 2.5e-09 | addendum d/u 0.12 | release-with-label | T |
| D0486 | light-quark loop | D0486 | X943a7fd494 | born-1 | 2.3e-09 | d/u 0.12 | release-with-label | T |
| D0376 | ghost loop | D0486 | X943a7fd494 | born-0 | 2.2e-09 | d/u 0.12 | release-with-label | T |
| D0868 | gluon loop | D0486 | X943a7fd494 | born-0 | 2.2e-09 | d/u 0.12 | release-with-label | T |
| D0489 | light-quark loop | D0489 | X943a7fd494 | born-1 | 1.4e-09 | addendum d/u 0.12 | release | – |
| D0379 | ghost loop | D0489 | X943a7fd494 | born-0 | 1.3e-09 | addendum d/u 0.12 | release | – |
| D0871 | gluon loop | D0489 | X943a7fd494 | born-0 | 1.3e-09 | addendum d/u 0.12 | release | – |
| D0495 | light-quark loop | D0495 | X943a7fd494 | born-1 | 2.6e-09 | addendum d/u 0.12 | release-with-label | T |
| D0383 | ghost loop | D0495 | X943a7fd494 | born-0 | 2.6e-09 | addendum d/u 0.12 | release-with-label | T |
| D0881 | gluon loop | D0495 | X943a7fd494 | born-0 | 2.6e-09 | addendum d/u 0.12 | release-with-label | T |
| D0501 | light-quark loop | D0501 | X943a7fd494 | born-1 | 2.6e-09 | addendum d/u 0.12 | release-with-label | T |
| D0389 | ghost loop | D0501 | X943a7fd494 | born-0 | 2.5e-09 | addendum d/u 0.12 | release-with-label | T |
| D0890 | gluon loop | D0501 | X943a7fd494 | born-0 | 2.5e-09 | addendum d/u 0.12 | release-with-label | T |
| D0463 | light-quark loop | D0463 | Xa4b01b253d | born-1 | 8.5e-09 | d/u 0.12 | release-with-label | T |
| D0343 | ghost loop | D0463 | Xa4b01b253d | born-0 | 3.7e-09 | d/u 0.12 | release | – |
| D0820 | gluon loop | D0463 | Xa4b01b253d | born-0 | 1.1e-08 | d/u 0.12 | release-with-label | T |
| D0465 | light-quark loop | D0465 | Xa4b01b253d | born-1 | 1.9e-09 | addendum d/u 0.12 | release-with-label | S T |
| D0345 | ghost loop | D0465 | Xa4b01b253d | born-0 | 1.4e-09 | addendum d/u 0.12 | release-with-label | S T |
| D0823 | gluon loop | D0465 | Xa4b01b253d | born-0 | 2.0e-09 | addendum d/u 0.12 | release-with-label | S T |
| D0469 | light-quark loop | D0469 | Xa4b01b253d | born-1 | 1.6e-09 | addendum d/u 0.12 | release-with-label | S T |
| D0353 | ghost loop | D0469 | Xa4b01b253d | born-0 | 1.2e-09 | addendum d/u 0.13 | release-with-label | S T |
| D0837 | gluon loop | D0469 | Xa4b01b253d | born-0 | 1.6e-09 | addendum d/u 0.12 | release-with-label | S T |
| D0475 | light-quark loop | D0475 | Xa4b01b253d | born-1 | 2.5e-09 | addendum d/u 0.12 | release-with-label | S T |
| D0359 | ghost loop | D0475 | Xa4b01b253d | born-0 | 1.7e-09 | addendum d/u 0.12 | release-with-label | S T |
| D0846 | gluon loop | D0475 | Xa4b01b253d | born-0 | 2.6e-09 | addendum d/u 0.12 | release-with-label | S T |
| D0491 | light-quark loop | D0491 | Xa4b01b253d | born-1 | 2.2e-09 | d/u 0.12 | release-with-label | T |
| D0371 | ghost loop | D0491 | Xa4b01b253d | born-0 | 1.6e-09 | d/u 0.12 | release-with-label | T |
| D0862 | gluon loop | D0491 | Xa4b01b253d | born-0 | 2.3e-09 | d/u 0.12 | release-with-label | T |
| D0493 | light-quark loop | D0493 | Xa4b01b253d | born-1 | 1.2e-09 | addendum d/u 0.12 | release-with-label | S T |
| D0373 | ghost loop | D0493 | Xa4b01b253d | born-0 | 9.5e-10 | addendum d/u 0.12 | release-with-label | S T |
| D0865 | gluon loop | D0493 | Xa4b01b253d | born-0 | 1.2e-09 | addendum d/u 0.12 | release-with-label | S T |
| D0497 | light-quark loop | D0497 | Xa4b01b253d | born-1 | 3.3e-09 | d/u 0.12 | release-with-label | T |
| D0381 | ghost loop | D0497 | Xa4b01b253d | born-0 | 2.2e-09 | d/u 0.12 | release-with-label | T |
| D0879 | gluon loop | D0497 | Xa4b01b253d | born-0 | 3.6e-09 | d/u 0.12 | release-with-label | T |
| D0503 | light-quark loop | D0503 | Xa4b01b253d | born-1 | 2.8e-09 | addendum d/u 0.12 | release-with-label | S T |
| D0387 | ghost loop | D0503 | Xa4b01b253d | born-0 | 1.9e-09 | addendum d/u 0.12 | release-with-label | S A T |
| D0888 | gluon loop | D0503 | Xa4b01b253d | born-0 | 3.0e-09 | addendum d/u 0.12 | release-with-label | S T |
