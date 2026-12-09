# One-loop square |M1|² at ε¹, archived 500 GeV event (`eps1_500gev`)

This package gives the first positive coefficient S[1] of the one-loop square, at the archived 500 GeV event of release [`500gev-positive`](../../ONE_LOOP_SQUARED.md). Here

S[n] = Σ_{i+j=n} ⟨M1_i|M1_j⟩,

summed over colour and the 16 HV helicities, with no average. Both channels (q q̄, gg) and both schemes (bare, renormalized) are given, with the full n_l split.

It is **not** the Born–two-loop interference 2Re⟨M0|M2⟩ and not a complete double virtual. It is not a CDR result and adds no finite-amplitude coverage: M1 through ε² is the released one, and only the ε³ coefficient of M1 (needed for S[1]) is new. Everything in `500gev-positive` is unchanged:

- its S[n ≤ 0] and n_l² values,
- its `release_squared.py --check` with ε¹ still `incomplete`,
- the historical 1 TeV / 500 GeV modes of `replay_squared.py`.

```sh
python -B one_loop_squared/eps1_500gev/release_eps1.py            # S[1] table (≈ 10 s, NumPy only)
python -B one_loop_squared/eps1_500gev/release_eps1.py --check    # replay + all checks, exit 1 on failure, 2 on refusal
python -B one_loop_squared/eps1_500gev/release_eps1.py --out F.json   # full report: pairs, helicities, controls, timings
python -B one_loop_squared/eps1_500gev/release_eps1.py --fresh    # + re-integrate two masters from scratch (≈ 5 min)
python -B -m unittest discover -s one_loop_squared/eps1_500gev -p 'test_release_eps1.py' -v
```

The signed results are in [`results_eps1.json`](results_eps1.json). `--check` recomputes them from the fixtures and compares.

## Result

Conventions:

- **Units:** GeV⁻², with the couplings stripped (g_s = 1, y_t/√2 = 1).
- **Loop normalization:** 1/(16π²) and S_ε = (4π)^ε e^(−εγ_E) per loop. Multiply by (16π²)² for the coefficient of (α_s/4π)².
- **Regularization and scale:** HV, μ² = 1 GeV².
- **Masses:** m_t = 173.3 GeV (on-shell), m_H = 125 GeV.
- **Top scheme:** in the renormalized scheme the top is decoupled from α_s. The counterterms are those of `pp_tth::renormalization` (`TopCoupling::Decoupled`), extended by one order. The bare scheme has no counterterms.
- **Flavours:** n_l = 5. The total is **nl0 + 5·nl1 + 25·nl2**, where nl0 = |A|², nl1 = 2Re⟨A|L⟩ and nl2 = |L|² per unit n_l, with A = M1 − 5L.
- **Averaging:** divide by 36 (q q̄) or 256 (gg) for the initial-state average.

± is an **estimated** linear worst-case error, not a rigorous bound (see [Uncertainty](#uncertainty)).

| Channel | Scheme | S[1] total (n_l = 5) | ± (estimated) | n_l⁰ | n_l¹ | n_l² |
|---|---|---:|---:|---:|---:|---:|
| q q̄ | renormalized | −4.6680276571e−02 | 2.9e−09 | −5.8130930989e−02 | +2.4801319902e−03 | −3.8000221309e−05 |
| q q̄ | bare | −1.0172567349e−01 | 4.0e−09 | −1.2159208991e−01 | +4.2088989737e−03 | −4.7123137963e−05 |
| gg | renormalized | −2.9024082930e−01 | 3.9e−07 | −2.8691074845e−01 | −6.6228069641e−04 | −7.4709474615e−07 |
| gg | bare | −4.5015043987e−01 | 4.5e−07 | −4.4932751532e−01 | −1.6279150965e−04 | −3.5868027120e−07 |

The n_l² column equals the value already published in `500gev-positive` (`nl2/1`), to 1e−12 of its scale.

### Pair decomposition

Each entry counts both orderings, (i, 1−i) and (1−i, i), so it carries the factor 2. The three entries sum to S[1].

M₋₂ = rB holds to 6e−17, so 2Re⟨M₋₂|M₃⟩ = r Re V₃, with V₃ = 2Σ⟨B|M₃⟩. This is the only pair that needs M1 at ε³.

| Channel | Scheme | 2Re⟨M₋₂\|M₃⟩ = r Re V₃ | 2Re⟨M₋₁\|M₂⟩ | 2Re⟨M₀\|M₁⟩ |
|---|---|---:|---:|---:|
| q q̄ | renormalized | −3.123027e−03 | −1.211943e−02 | −3.143782e−02 |
| q q̄ | bare | −4.549011e−03 | −3.036486e−02 | −6.681180e−02 |
| gg | renormalized | −9.396473e−03 | −7.594210e−02 | −2.049023e−01 |
| gg | bare | −1.569415e−02 | −1.276566e−01 | −3.067997e−01 |

### Variants

- **Central: `independent_positive`.** The masters are assembled as follows:
  - ε⁻²…ε⁰ come from OneLOop, as released.
  - For all 69 distinct 3–5-line masters, ε¹, ε² and ε³ come from this campaign's direct physical-sheet Feynman-parameter integrations.
  - Tadpoles and bubbles use the exact table at ε¹…ε³ and this campaign's own quadrature at ε⁴.
  - The weights are native IBP weights at depth 5.
- **Cross-check: `hybrid`.** It takes the released transported ε¹ and ε² with the same ε³ cells. It differs from the central value by:
  - gg: −6.4e−10 (bare) and −8.0e−10 (renormalized);
  - q q̄: +4.3e−12 and +2.7e−12.

  Its own estimated error is 3.0e−5 / 2.7e−5 (gg) and 7.4e−7 / 5.6e−7 (q q̄). That error is dominated by the conditional transport error at ε². The two variants share the OneLOop orders, the weights and the ε³ cells, so this comparison tests ε¹ and ε² only.

## Uncertainty

**Kind: estimated (empirical), not rigorous.** The error is

δS[1] = Σ_cells (|∂S/∂Re I| + |∂S/∂Im I|) · δI.

It is a linear worst-case sum with no correlations. The cell errors δI are:

| Cells | δI | Nature |
|---|---|---|
| 3–5-line masters, ε¹ ε² ε³ | 5 × \|primary − secondary\| | Empirical spread of two representations (below) |
| Tadpole/bubble ε⁴ | 1e−10 · max(1, \|I\|) | Own tanh-sinh quadrature. It agrees with the exact table to 1e−11 at ε³ (an estimate). |
| ε⁻²…ε⁰ | OneLOop error column | As released |
| Tadpole/bubble ε¹…ε³ | Exact-table error | As released |

The two representations of each master are:

| Master type | Primary | Secondary |
|---|---|---|
| Triangles | λ = 2 | λ = 4 |
| Boxes | Direct 3D | Dimension recurrence: triangle pinches + D = 6 − 2ε box |
| Pentagons | Recurrence with direct box pinches + λ = 2 D6 pentagon | Box recurrences + λ = 4 D6 pentagon |

**Calibration.** The factor 5 was chosen after comparing the primary values with independent lower-order references:

- OneLOop binary128 at ε⁻²…ε⁰;
- the released transport at ε¹ and ε².

The largest realized/allowed ratios are 0.20, 0.21, 0.69, 0.83 and 0.49 at ε⁻²…ε². A factor of 2 fails, at 2.04. **No independent reference exists at ε³.** The cubic transport from the published boundary was refused at 2 digits. The ε³ error therefore rests on the agreement of the two representations, with the factor calibrated at lower orders.

**Common integrals and evaluator.** Both representations use the same evaluator, the public `physical_box_pentagon/secdec1l.py` with its Laurent window extended to ε³ (`P_HI = 3`). They also share the value-free master definitions and the binary64 chart. They share some sub-integrals too:

- The box secondaries (dimension recurrence) use the triangle **primaries** as their pinches, so a triangle error enters both representations of a box.
- Each pentagon representation uses its own box values (primary: direct boxes; secondary: box recurrences). Two non-bank box pinches enter only as direct integrals, at λ = 2 (primary) and λ = 4 (secondary).

A common-mode error of the evaluator, its sector decomposition or its contour would not appear in the spread. The lower-order calibration tests the same evaluator against independent codes at ε⁻²…ε², but not at ε³.

**Error budget by master order** (renormalized; bare is similar):

| | ε¹ cells | ε² cells | ε³ cells | ε⁴ cells | ε⁻²…ε⁰ |
|---|---:|---:|---:|---:|---:|
| gg | 3.2e−07 | 6.1e−08 | 6.7e−09 | 3.1e−15 | 4.2e−13 |
| q q̄ | 2.4e−09 | 3.7e−10 | 6.7e−11 | 9.4e−16 | 9.4e−15 |

The new ε³ cells are not the dominant uncertainty. The largest single contributions are the ε¹ cells of gg columns 71 and 44 (1.4e−7 and 1.3e−7) and q q̄ columns 26 and 32 (1.1e−9 each).

**Numerical error vs chart shift.** The numbers above are numerical errors at a fixed chart, the binary64 chart `BankPoint::from_point`. The binary64 and exact-decimal charts differ by ≤ 3.55e−16 relative per coordinate. Moving from one chart to the other is a shift of the evaluation point, not an integration error, and it is **not in the budget** (as in `500gev-positive`). At lower orders this shift produced master differences of ≤ 4.1e−15 (scaled). It has not been evaluated at ε³.

## Per-helicity sensitivity

`results_eps1.json → results/<channel/scheme>/helicity` gives, for each of the 16 helicities:

- the signed S_h[1];
- its own linear error, computed with the same cell errors;
- the error by master order;
- the three master cells with the largest |∂S_h/∂I| · δI.

The helicities sum to S[1] (checked to 1e−12). The q q̄ helicities with equal quark helicities vanish exactly, with zero error.

**Wrong-sheet test against matching errors.** Conjugating every ε³ cell (the wrong +i0 sheet) leaves the spin sum unchanged to ≤ 7e−16. The spin-summed square is blind to Im I⁽³⁾, as it was at ε². At helicity level the shift is measured against **that helicity's own error**, not the spin-summed one:

| | min \|shift\| / δS_h | max \|shift\| / δS_h |
|---|---:|---:|
| gg (16 helicities), bare / renormalized | 10.5 / 12.3 | 5,745 / 6,693 |
| q q̄ (8 nonvanishing), bare / renormalized | 2,374 / 3,335 | 57,045 / 83,583 |

Every nonvanishing helicity resolves the ε³ sheet by more than 10 of its own errors. The campaign's ratio against the spin-summed error (56–4,350) is superseded by this matching comparison.

## Scope of the ε³ tests: independent vs shared

| Test | What is independent | What is shared with the central value | Result |
|---|---|---|---|
| Two representations per master (primary vs secondary) | Integration route: deformation λ, direct vs dimension recurrence, D6 integrals | Evaluator code, definitions, chart, triangle and non-bank pinches | Secondary ε³ everywhere moves S[1] by ≤ 1.2e−3 σ |
| Lower-order calibration (OneLOop ε⁻²…ε⁰, transport ε¹ ε²) | Reference codes and methods | The evaluator being calibrated; **does not reach ε³** | max ratio 0.83 at factor 5 |
| Tadpole/bubble ε⁴ | Own 1D tanh-sinh quadrature, separate from secdec1l | Definitions | Exact table reproduced to 1e−11 at ε¹…ε³; dropping ε⁴ is refused by the column demand, and if forced shifts S[1] by 26–1,350 σ |
| Wrong sheet, per helicity | — (internal sensitivity) | Everything | ≥ 10.5 δS_h at every nonvanishing helicity |
| Wrong parent / index (swap ε³ of gg 70↔71, gg 41↔44, q q̄ 31↔32; +10⁻³ on gg 70, q q̄ 31) | — (internal sensitivity) | Everything | 40–9,640 σ, zero in the other channel |
| μ law (bare S[1] at μ = m_t vs Σ(2L)ᵏ/k! S[1−k]) | Independent of the master values | Weights, projector | 5e−12 relative |
| Decomposition S[1] = known(M₋₁…M₂) + r Re V₃ | Algebraic | Everything | residual ≤ 1.1e−16 |
| Same-event fresh integrations (`--fresh`) | New processes from scratch | Same evaluator, settings and definitions | see [Costs](#costs-and-replay-scopes) |

There is **no fully independent ε³ value** (another code or an analytic result) for any 3–5-line master.

## Shared inputs

The following inputs are shared with the release and are not re-derived here:

- the native IBP weights and numerators (`pp_tth` 806e96a; `src/` is unchanged at this commit);
- the OneLOop ε⁻²…ε⁰ bank;
- the released tadpole/bubble ε¹…ε³ table;
- the colour Grams;
- the UV counterterm formula;
- the evaluator source.

## Checks run by `--check`

- **Integrity.** Every fixture and every tracked public input is pinned by SHA-256 in `fixtures/manifest.json`. The decompressed weights and all 167 integration records are pinned to their original private bytes.
- **Record identity.** `records_check.py` requires each integration record to integrate the integral it is filed under. A mismatch is refused (exit 2). The check uses the record's own content, not the driver hash (see [Provenance note](#provenance-note-driver-edit-during-the-run)):
  - the stored masses and invariants canonicalize to the master key in the label;
  - D0, N and the recurrence vector (b, B) match the definitions;
  - P_HI = 3, and the evaluator and definitions hashes are the expected ones.

  All 167 records pass.
- **Intermediates.** The definitions, tadpole/bubble table and two-representation master table are recomputed from the raw integration records. They must equal the frozen ones.
- **Hybrid reproduction.** The hybrid variant uses the released masters through ε² and must reproduce:
  - every released M1 cell at ε⁻²…ε² to 1e−12 of the amplitude scale (largest 4.5e−13), and the light loop to 1e−11 (largest 1.2e−13);
  - the spurious ε⁻³ term as 0;
  - all 86 complete released S[n ≤ 0] and n_l² pins to 1e−12 of their scale.
- **Central variant.** It must reproduce:
  - M1 at ε⁻²…ε⁰;
  - the released S[n ≤ 0] within the released error. Its ε¹ and ε² masters differ by design.
- **Physics checks.**
  - The flavour closure nl0 + 5nl1 + 25nl2 = total holds.
  - The decomposition identity holds.
  - Im S[1] = 0.
  - M₋₂ = rB.
  - The pairs sum to S[1], and 2Re⟨M₋₂|M₃⟩ = r Re V₃.
  - The helicities sum to S[1].
  - Every nonvanishing value has a positive finite error.
  - The 16 controls and the μ law are within their bounds.
- **Frozen campaign.** S[1], the pairs and the helicities must equal the frozen campaign values to 1e−13, and the errors to 1e−9.
- **Signed results.** Equality (1e−12) with the tracked `results_eps1.json`.

The tests corrupt copies of the inputs and require a refusal (exit 2) or a failure (exit 1):

| Corruption | Outcome |
|---|---|
| A flipped byte (hash) | Refused (exit 2) |
| A missing tadpole/bubble ε⁴ cell | Refused (exit 2) |
| The sign of ε³ in one box integration, with its hash recomputed | Fails (exit 1) |
| A pentagon record refiled under another master's key (wrong parent) | Refused (exit 2) |
| Light-quark weights × 1.01 (flavour) | Fails (exit 1) |
| A square at μ² = m_t² (scale) | Fails (exit 1) |
| Exchanged bare/renormalized results (scheme) | Fails (exit 1) |
| Sign, flavour, scheme, scale and top-scheme tags, or zero, missing, shrunk or NaN errors in the results document | Fails (exit 1) |

## Costs and replay scopes

The campaign ran on the shared login node itphlies (384 cores, load 342–532, nice 10, single-threaded workers). The kinds of work are kept separate below.

| Scope | Measured | How it was measured |
|---|---|---|
| **Cached contraction** (this replay: masters from the stored integrations, stored weights, 18 assemblies, controls) | campaign 7.8 s; public replay ≈ 10 s wall | Wall clock of the replay script on this host |
| **Same-event fresh spot check**: two masters (gg 20 triangle, gg 38 box) re-integrated from scratch (`--fresh`) | campaign: ≈ 5 min (stated, not logged) | Per-record wall/CPU in the report. It does not change the published values. |
| **Complete fresh integration** of all masters at this event: 167 integrations, 1.43e10 integrand evaluations | **30,147 CPU-s summed** over individual processes | Sum of per-process CPU time recorded in each integration record |
| Same, end-to-end wall | **1,861 s** (10:52:02 → 11:23:03 UTC), ≤ 46 concurrent workers | **Reconstructed** from the job start/end log `logs/pids.txt` (`fixtures/campaign_timing.json`). The private campaign README states 36; the log shows 46 overlapping workers from three job lists. |
| Individual integration wall times | triangles 2–26 s; boxes direct 111–1,132 s; non-bank box pinches 481–774 s; D6 boxes 10–48 s; D6 pentagons 39–622 s | Per-record wall times |
| Superseded integrations | 12 low-budget λ = 2 D6 pentagon runs (tag `a`) | Counted in the 167 and in the CPU sum. They are replaced by tags `c` and `d` and not used by `collect.py`. |
| **Native weights**: exporter cold build | **1,413 s** wall (`cargo build --release`, campaign crate, -j6) | Build log. A warm rebuild took 16 s. |
| Full weights export (both channels, depth 5) | **29 s** wall, of which gg reduction 23.7 s and q q̄ 1.4 s | Export log |
| Light-subset export (30 gg / 10 q q̄ graphs) | **≈ 4 s** | **Reconstructed** from output-file timestamps; no wall time was logged |
| **New kinematic point** | **not measured** | Estimate: lower-order inputs (a new OneLOop bank or transport at ε⁻²…ε²) plus ≈ 8 CPU-h of integrations |

The measurements of this public package (clean build, regenerated weights, fresh spot checks, clean-archive replay) are recorded in its release milestone. They are kept separate from the campaign figures above.

## Regeneration

1. **Weights.** `one_loop_squared/eps1_500gev/regen_weights.sh OUT_DIR` builds `examples/one_loop_squared_eps1_weights.rs` (a regular cargo example of this crate, with the same 429-package lock graph as the campaign exporter) and runs it through `benchmarks/with-symbolica` with one thread. It compares all four weight files with the fixtures, key by key except the measured `seconds`.
2. **Integrations.**
   - Run `EPS1_WORKDIR=W python -B defs.py`.
   - Run `launch.sh jobs-N.txt P` for N = 1…4; the campaign used P = 24, 10, 12, 2. That is about 8.4 CPU-h; use few workers on a shared host.
   - Run `python -B collect.py --safety 5`.
3. **Fixtures.** `archive_eps1.py CAMPAIGN_DIR` (maintainer) rebuilds the fixtures from the private campaign directory after checking all 18 frozen pins.

The Python modules are the campaign scripts with only their path roots changed (`paths.py`). The private-source SHA-256 values are in `fixtures/origin.json`.

### Provenance note: driver edit during the run

The campaign driver `eval3.py` was edited at 10:54:51 UTC, 2 min 49 s after the first job list started. Its frozen version is the one shipped here. Each record stores sha256(eval3.py) as read **when the record was written**, so:

- the 3 records written before the edit carry the old hash (2975b99d…);
- the 24 other records whose processes started before the edit carry the new hash, but ran the pre-edit code;
- the pre-edit source was not preserved.

The evaluator, `secdec1l.py`, has a single hash across all records and is unchanged. Each record also stores its integration settings. `records_check.py` verifies from the record contents that every record integrates the integral it is filed under. The `--fresh` spot checks re-integrate with the shipped driver.

## Not claimed

- No complete two-loop interference and no full double virtual: 2Re⟨M0|M2⟩ is not part of this package.
- No CDR, FDH or IR-subtracted value; HV only.
- No new finite-amplitude coverage: M1 through ε² is the released one.
- No other event, energy or scale besides the μ = m_t control.
- No rigorous error bound.
- No independent ε³ reference.
- Correlations and the chart offset are not in the budget.

## Files

| Path | Role |
|---|---|
| `release_eps1.py` | Entry point: materialize, replay, checks, signed results, `--fresh` |
| `results_eps1.json` | Signed results with tags, error scope, pairs, per-helicity values and sensitivities, controls |
| `defs.py`, `elementary.py`, `eval3.py`, `collect.py`, `square.py`, `assemble_square.py`, `controls.py`, `summarize.py` | Campaign pipeline, path roots changed only |
| `helicity.py` | Per-helicity errors, largest cells, wrong-sheet test against matching errors (new) |
| `records_check.py` | Record identity check, independent of the driver hash (new) |
| `paths.py` | Repository root and work directory (`EPS1_WORKDIR`) |
| `regen_weights.sh` | Native weights build, export and comparison |
| `launch.sh`, `jobs-1..4.txt` | Integration job lists as run |
| `archive_eps1.py` | Maintainer: campaign → fixtures |
| `test_release_eps1.py` | Replay, corruption/refusal and clean `git archive` tests |
| `fixtures/weights_*_L5.json.gz` | Native depth-5 weights (both channels) |
| `fixtures/weights_*_L5_subset.json.gz` | Closed-light-quark subset |
| `fixtures/light_graphs.json` | Subset definition (= `light_loop_graphs` of the full export) |
| `fixtures/raw_integrations.json.gz` | 167 integration records, original bytes and SHA-256 |
| `fixtures/{definitions,elementary,masters_eps3,controls,campaign_summary}.json` | Frozen intermediates and results |
| `fixtures/campaign_timing.json` | Job log and build/export log lines |
| `fixtures/origin.json`, `fixtures/manifest.json` | Frozen pins, private-source hashes, file manifest |
| `../../examples/one_loop_squared_eps1_weights.rs` | Native weight exporter |

## Review

The independent physics review of this result is `post-maintenance-20261209T0909Z/milestones/one-loop-square-500-positive-review.json` (private).
