# Longitudinal and total parts of D0431 [gg-two_loop_born-1] and D0432 [gg-two_loop_born-1]

## Read this first

- **What.** The longitudinal (`long`) and total (`total`) parts of two two-loop g g → t t̄ H graphs in the cell gg-two_loop_born-1 (light-quark loop dressing a gluon line of a massive box host):
  - **D0431 [gg-two_loop_born-1]**, stable id `46292b812a3fce8b5a9b3c601f152f4e` (dashboard graph_id), cell `gg-two_loop_born-1`, light-quark loop.
  - **D0432 [gg-two_loop_born-1]**, stable id `f10370996c99ce337ad58cb5a0a86c46` (dashboard graph_id), cell `gg-two_loop_born-1`, light-quark loop.
  - Their metric part is already public in `benchmarks/bubble-insertions-massive-boxes-stage1` (results.json sha256 dd303af5…). It is **not** re-released here; a byte-exact copy ships only so that `metric + long == total` and the total allowance can be checked.
- **Identity (RL4).** Everything is keyed by (stable_id, cell). Never match by display name:
  - D0431 [gg-two_loop_born-1] (`46292b812a3fce8b5a9b3c601f152f4e`) is a different graph from **D0431 [gg-two_loop_born-0]** (`cb62521210c4013f408cfc81d8663dfc`, five-point pentagon ghost partner). That graph is NOT touched by this release and stays `not_started`.
  - D0432 [gg-two_loop_born-1] (`f10370996c99ce337ad58cb5a0a86c46`) is a different graph from **D0432 [gg-two_loop_born-0]** (`4966ea2df41cc0c1479e37bc041e7e76`, five-point pentagon ghost partner). That graph is NOT touched by this release and stays `not_started`.
  - So D0431 [gg-two_loop_born-0] and D0431 [gg-two_loop_born-1] are different graphs, as are D0432 [gg-two_loop_born-0] and D0432 [gg-two_loop_born-1].
- **n_l^0 partners NOT included.** The ghost-loop and gluon-loop partners follow from an exact relation once the metric and long parts are public, but that relation step needs its own release. They are NOT included and stay `not_started`:
  - of D0431 [gg-two_loop_born-1]: D0319 [gg-two_loop_born-0] (`01c1e1ea70f7af2d4067b565e56f1418`, ghost loop), D0703 [gg-two_loop_born-0] (`57ccf34158ca719df0a82f0d95a0d600`, gluon loop).
  - of D0432 [gg-two_loop_born-1]: D0320 [gg-two_loop_born-0] (`636b5add67c138bd5834ca55ef6fef60`, ghost loop), D0704 [gg-two_loop_born-0] (`0137a0e92db403ed5bf89548322655a8`, gluon loop).
- **Values (RL1/RL2 central values).** `fixtures/release-values.json.gz` holds the producer's route-A values (producer values file sha256 ec3ac897…), **copied unchanged**, bit for bit: 2 graphs × 2 events × 4 charts × 4 colour components (c_AB, c_BA, c_d, full) × 3 parts (metric, long, total) × ε⁻³…ε¹, as `re`, `im`.
  - Events: `archived500` is √s = 500 GeV with m_t = 173.3 GeV; `authors1tev` is √s = 1 TeV with m_t = 175 GeV.
  - Charts: μ² = 1 and μ = m_t, raw and exp (`raw_mu2=1`, `raw_mu=mt`, `exp_mu2=1`, `exp_mu=mt`); they are exp(l ε) transports of one another.
  - `metric + long == total` holds exactly (0 ulp) in every entry, and the producer metric equals the released stage-1 metric bit for bit.
- **Allowance (RL1/RL2).** Each long and total entry carries `allowance_supported`, which is exactly the reviewer's `A_supported` (supported-allowance table sha256 868bf5d2…, pre-registered rule including the criterion-4 transport of the raw-chart allowances).
  - The total allowance carries the released metric uncertainty: A_total ≥ |Δ metric released| + A_long, then transported. The producer's ~1e-12 floor is never shipped as the allowance.
  - The producer's internal allowance (kept as `allowance_internal_producer`) understated A_supported on 438 of 480 non-zero long/total entries (worst factor 4.09e+06; review items U1 and U2). The values themselves agree: the observed differences are tiny.
- **c_d (RL3).** All 80 c_d entries of metric, long and total (and of the released metric) are exact zeros with allowance 0.
- **Review.** The independent review (record sha256 5157282b…) was done by Claude Opus 5.5, fresh context, independent account (a single-model review sub-agent). Verdict for both graphs: `release-after-allowance-fix`.
  - Its own blind evaluation (exact Ward reduction to a closed two-point form, std-only Rust) agrees with the producer on all 320 long entries and, as released metric + reviewer long, with the producer total on all 320 total entries.
  - Ward identity: V^L(D0431 [gg-two_loop_born-1]) = −V^L(D0449) = −V^L(D0450)/8 and V^L(D0432 [gg-two_loop_born-1]) = −V^L(D0443) = −V^L(D0444)/8 (the partners are the gg-two_loop_born-1 vertex and self-energy graphs of the public nl0 package), against the public nl0 partner rows at both events and BUB54 at 500 GeV in all charts. PASS for the shipped producer values and for the reviewer's.
  - All four of the reviewer's negative controls (flipped sign, wrong vertex, mismatched chart, wrong colour) fire.
- **Privacy (RL5).** No file of the producer's `logs/` directory ships (199 files at build time; never opened). Account labels are replaced by role names (producer, reviewer); worker directories and quota-receipt names are redacted.
- **Check.** `python3 -B -I verify.py`, standard library only, from a checkout or a clean `git archive`.

## Graphs and dashboard

| graph | stable id | cell | bubble | dashboard at parent | move |
|---|---|---|---|---|---|
| D0431 [gg-two_loop_born-1] | `46292b812a3fce8b5a9b3c601f152f4e` | gg-two_loop_born-1 | light-quark loop | `partial` | `partial -> complete (release with label)` |
| D0432 [gg-two_loop_born-1] | `f10370996c99ce337ad58cb5a0a86c46` | gg-two_loop_born-1 | light-quark loop | `partial` | `partial -> complete (release with label)` |

Not part of this release (all `not_started` at the parent commit, unchanged):

| graph | stable id | cell | why |
|---|---|---|---|
| D0431 [gg-two_loop_born-0] | `cb62521210c4013f408cfc81d8663dfc` | gg-two_loop_born-0 | different graph with the same display name; NOT touched |
| D0432 [gg-two_loop_born-0] | `4966ea2df41cc0c1479e37bc041e7e76` | gg-two_loop_born-0 | different graph with the same display name; NOT touched |
| D0319 [gg-two_loop_born-0] | `01c1e1ea70f7af2d4067b565e56f1418` | gg-two_loop_born-0 | n_l^0 partner (ghost loop) of D0431 [gg-two_loop_born-1]; NOT included, pending its own exact-relation release |
| D0703 [gg-two_loop_born-0] | `57ccf34158ca719df0a82f0d95a0d600` | gg-two_loop_born-0 | n_l^0 partner (gluon loop) of D0431 [gg-two_loop_born-1]; NOT included, pending its own exact-relation release |
| D0320 [gg-two_loop_born-0] | `636b5add67c138bd5834ca55ef6fef60` | gg-two_loop_born-0 | n_l^0 partner (ghost loop) of D0432 [gg-two_loop_born-1]; NOT included, pending its own exact-relation release |
| D0704 [gg-two_loop_born-0] | `0137a0e92db403ed5bf89548322655a8` | gg-two_loop_born-0 | n_l^0 partner (gluon loop) of D0432 [gg-two_loop_born-1]; NOT included, pending its own exact-relation release |

## Labels

Each of the two graphs carries these labels (`fixtures/graphs.json`):

- longitudinal and total: producer route A, confirmed by an independent blind reviewer evaluation (Ward-reduced closed two-point form) and by the Ward identity against public partners at both events; metric part as released (route A plus independent blind reviewer evaluation)
- allowance (release condition RL1/RL2): allowance_supported of every longitudinal and total entry is the reviewer's supported allowance (pre-registered rule incl. criterion-4 transport; the total carries the released metric uncertainty); the producer's internal allowance understated it on 438 of 480 non-zero entries (worst factor 4.09e+06)
- independence (review U7): my direct evaluation uses the exact Ward reduction (Dirac equation at both dressed-gluon ends) to a closed two-point form; therefore my direct value and the Ward identity share that algebraic identity. Numerics, Born/colour code and integral representation are my own (std-only Rust) and independent of the producer route A box integration and of the public BUB54/nl0 codes; agreement with the producer direct box (<= 2.2e-13 S at eps^0) tests both the identity and the producer integrator.
- gauge-dependent building block: a single Feynman-gauge light-quark-loop graph, no physical meaning on its own

## Files

- `fixtures/release-values.json.gz`: keyed `"<stable_id>|<cell>"`; per graph `values[event][chart][component][part][order]`.
  - long and total: `re`, `im`, `allowance_supported` (= A_supported), `allowance_internal_producer`.
  - metric: `re`, `im`, `allowance_internal_producer`, `allowance_released_stage1` ([ΔRe, ΔIm] as released).
- `fixtures/graphs.json`: identity, dashboard rows at the parent commit, the dashboard move, labels, the same-name gg-two_loop_born-0 graphs and the partners not included.
- `fixtures/inputs/`: the producer values file, and byte-exact copies of the public origin/main inputs (released stage-1 results.json, nl0 evaluations, BUB54 values, both event points) so that every check runs in a sparse checkout.
- `fixtures/records/`: the independent review record and the producer milestone (both redacted), and the stage-1 release receipt.
- `fixtures/review/`: the reviewer's frozen blind values, its supported-allowance table and evidence summaries, its pre-registration and code (redacted where needed).
- `fixtures/provenance.json.gz`: the sha256 of every original, what was not shipped and why, the redaction rule.
- `catalogue-entry.json`: source rows for dashboard/catalogue.json. Every path is a file of this package; `revision` is left to the dashboard steward.

**Redaction rule.** Private paths become `<private path>`, the producer's and the reviewer's working directories `<producer directory>` and `<review directory>`, quota-receipt names `<quota receipt>`. The reviewer's account label becomes "reviewer" or "independent account", any other account label "another account". Redacted JSON files are wrappers naming the original's sha256; redacted text files carry a header with it.

## verify.py

`python3 -B -I verify.py` runs the checks below, then 12 negative controls (each must make exactly its stated checks fail), and compares the run with `results.json`.

- **manifest, pins:** file hashes; every copy against its original's sha256 and the review record's own pins.
- **identity_RL4:** (stable_id, cell) keys everywhere, no bare display name, the same-name born-0 graphs and the partners named as not included.
- **central_values, metric_released, sum_exact (0 ulp):** producer values unchanged; producer metric = released stage-1 metric bitwise; metric + long == total.
- **cd_zeros_RL3:** exact c_d zeros.
- **allowance_RL1_RL2:** A_supported recomputed from the shipped inputs with the pre-registered rule equals the table on all 640 entries; shipped allowance_supported ≥ A_supported (1 − 1e-9); the total carries the released metric allowance.
- **transport_crit4:** criterion-4 transport of the raw-chart allowances to the other three charts.
- **chart_transport:** the values of the four charts are exp(l ε) transports of one another.
- **review_comparison, ward:** the reviewer's blind values against the shipped long and total; the Ward identity against the public partners.
- **catalogue, hygiene_RL5, readme.**

Measured values are in `results.json`.
