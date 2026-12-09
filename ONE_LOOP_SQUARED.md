# One-loop squared |M⁽¹⁾|² for q q̄, gg → t t̄ H

This is the component `one_loop_squared`: the sum over colours and the 16 helicities of ⟨M⁽¹⁾|M⁽¹⁾⟩, with no initial-state average.

It is **not** the Born–two-loop interference 2 Re⟨M⁽⁰⁾|M⁽²⁾⟩. That quantity is labelled `born_two_loop_interference`, `full_gluon_poles` or `two_loop_light_poles` elsewhere in pp_tth and is not computed here. The double virtual is (α_s/4π)² [2 Re⟨M0|M2⟩ + |M1|²], so add each term exactly once.

The replay starts from small archived complex colour/helicity amplitudes. It needs no Rust build, Symbolica or permit. The native exporter is a regular cargo example.

## Current release: `500gev-positive` (start here)

```sh
python -B one_loop_squared/release_squared.py            # finite tables for both events
python -B one_loop_squared/release_squared.py --check    # 178 pinned entries + demand proof, exit 1 on any difference
python -B one_loop_squared/release_squared.py --out F.json   # full report: every order, helicity, control
python -B -m unittest discover -s one_loop_squared -p 'test_release_squared.py' -v
```

This release completes the archived 500 GeV event. M⁽¹⁾ is now known through ε² in both channels, so |M1|² is complete through ε⁰ for every n_l power and both schemes. The authors' 1 TeV event is unchanged and is replayed from the historical fixtures. Everything below [Files](#files) describes the historical release. Its fixtures, `squared_expected.json` and `squared_manifest.json`, keep their bytes because other components pin them by SHA-256 (`light_squared_double_virtual/fixtures/manifest.json`), and `replay_squared.py --check` still passes.

The replay needs Python 3 and NumPy only, and reads only tracked files. A replay from `git archive HEAD` with the release files overlaid passes `--check` without `checks/`.

### Physical all-flavour |M1|², archived 500 GeV, ε⁰

Units are native GeV⁻², with μ² = 1 GeV², m_t = 173.3 GeV, HV, summed over spin and colour with no average, and total = nl0 + 5 nl1 + 25 nl2. ± is the **conditional modelled** error described in [Uncertainty](#uncertainty-500gev-positive). It is not a certified bound.

| Channel | Scheme | total (n_l = 5) | n_l⁰ | n_l¹ (= 2Re⟨A\|L⟩) | n_l² (= \|L\|²) |
|---|---|---:|---:|---:|---:|
| q q̄ | renormalized | 8.2016502808e-03 ± 2.4e-08 | 9.9594371355e-03 ± 2.4e-08 | −3.6896212251e-04 ± 2.4e-16 | 3.4809503171e-06 ± 2.5e-20 |
| q q̄ | bare | 1.8061136399e-02 ± 2.4e-08 | 2.1458460590e-02 ± 2.4e-08 | −7.1179040462e-04 ± 7.4e-13 | 6.4651133057e-06 ± 5.0e-20 |
| gg | renormalized | 5.8161412239e-02 ± 1.0e-06 | 5.7014437915e-02 ± 1.0e-06 | 2.2881121413e-04 ± 3.1e-11 | 1.1673016420e-07 ± 4.7e-21 |
| gg | bare | 8.9793047878e-02 ± 1.0e-06 | 8.9674028561e-02 ± 1.0e-06 | 2.3701530202e-05 ± 1.8e-15 | 2.0466661556e-08 ± 1.5e-22 |

The total poles are:

| Channel | Scheme | ε⁻⁴ | ε⁻³ | ε⁻² | ε⁻¹ |
|---|---|---:|---:|---:|---:|
| q q̄ | renormalized | 4.430730700e-07 | −8.815931138e-06 | 1.217284234e-04 | −1.134565612e-03 ± 2.5e-12 |
| q q̄ | bare | 4.430730700e-07 | −1.538180035e-05 | 2.471494441e-04 | −2.491929586e-03 ± 2.5e-12 |
| gg | renormalized | 3.962935833e-06 | −8.553094184e-05 | 1.070635081e-03 | −9.138034566e-03 ± 1.1e-10 |
| gg | bare | 3.962935833e-06 | −1.129849860e-04 | 1.570001695e-03 | −1.395128642e-02 ± 1.1e-10 |

- **Conversions.** Native × (16π²)² is the coefficient of (α_s/4π)² with the Born couplings stripped. For q q̄ renormalized that gives 204.522. Divide by 36 (q q̄) or 256 (gg) for the initial-state average.
- **ε¹.** |M1|² at ε¹ needs M1 at ε³. The transported 3-, 4- and 5-line masters are not available at ε³ (see [Limits](#limits-500gev-positive)), so this release reports ε¹ as `incomplete`, with a null value. The ε¹ coefficient is provided separately by the follow-on package [`eps1_500gev`](#follow-on-ε¹-of-the-archived-500-gev-event-eps1_500gev), which integrates those masters directly through ε³.
- **Scheme.** Bare and renormalized HV only, at μ² = 1 GeV². The μ = m_t projection is used only as a scale control.

### Per-n_l² double virtual (a separate quantity)

`per_nl2_double_virtual` gives **only the coefficient of n_l²** of (α_s/4π)²[2Re⟨M0|M2⟩ + |M1|²]:

- The 2Re⟨M0|M2⟩ piece is `light_squared_double_virtual/fixtures/summary.json`. It is read only if it matches that component's manifest, and skipped with a status message when the directory is absent.
- The |M1|² piece is this release's nl2.

At 500 GeV, HV, the finite per-n_l² sums are:

| Channel | Scheme | Finite sum |
|---|---|---:|
| q q̄ | renormalized | 9.349611971e-06 |
| q q̄ | bare | 1.830210094e-05 |
| gg | renormalized | 9.475859022e-08 |
| gg | bare | −1.940319177e-07 |

The nl2 of this release equals the |M1|² recorded in `light_squared_double_virtual` to 5.7e-16.

These numbers are **not** the full double virtual. 2Re⟨M0|M2⟩ at n_l⁰ and n_l¹ is not provided here. Never add the per-n_l² sum to the all-flavour |M1|² total, because that counts |L|² twice.

### Which master orders the finite term needs (proved)

Column j enters M1 at ε^n through I_j at ε^(n−v_j), where v_j is the lowest ε power with a nonzero IBP weight (`required_master_orders`). M1 through ε² therefore needs I_j through ε^(2−v_j). `demand_proof` re-derives v_j from four sources and requires all of them to agree:

1. **Rust demand at 500 GeV.** The historical fixture `squared_amplitudes_500gev.json` lists every 3-, 4- and 5-line column (22 q q̄, 69 gg) with `required_through: 2` and missing orders [1, 2].
2. **Rust weight valuations stored at the archived point.** These are in `benchmarks/one-loop-graph-projections.json`:
   - q q̄ (`qq_master_weight_valuations`): v = −1 exactly for columns 0–7 and 10, and all other columns start at ε⁰.
   - gg (`initial_binary64_gg_master_matrix`): v = −1 for columns 0–7 and 12.
3. **Exact Q(ε) reduction (`one_loop_squared/demand_exact.py`, ported from the independent depth audit).** It reduces all 385 q q̄ and 3049 gg unique targets.
   - No 3-, 4- or 5-line column has a negative power, which is an upper bound on the demand.
   - The negative powers sit in exactly the columns listed in source 2.
4. **gg 1 TeV Rust demand.** `benchmarks/full-virtual-buccioni.json` has `required_master_orders` with the same columns.

Result:

| Channel | Need ε³ (tadpoles/bubbles) | Need only ε² (bubbles) | 3/4/5-line, all need exactly ε² |
|---|---|---|---|
| q q̄ | 0–7, 10 | 8, 9 | 9 + 11 + 2 = 22 columns (11–32) |
| gg | 0–7, 12 | 8–11 | 23 + 34 + 12 = 69 columns (13–81) |

Every needed cell is supplied:

- ε⁻²…ε⁰ come from OneLOop.
- Tadpole and bubble ε¹…ε³ come from the exact Feynman-parameter table.
- 3–5-line ε¹ and ε² come from the transport.

The tests remove single cells: each ε² of a 3–5-line column, and each ε³ of an ε³ column. Every removal drops M1 to ε¹. Removing ε³ of the ε²-only bubbles leaves M1 at ε².

### Sources, chart and provenance

- **Hybrid amplitudes (primary).** These are the same exports as `checks/native-campaign/pp-loop-squared-500gev-20261208`, compacted by `archive_positive.py`:
  - OneLOop 3.6 binary128 for ε⁻²…ε⁰ of every master;
  - the exact elementary table for tadpole and bubble ε¹…ε³;
  - the native `master_bank mass-ray` transport for ε¹ and ε² of the 3–5-line masters.
- **Corrected provenance.** The exporter's `diagnostics.master_source` said "transport ε¹..3 for 3–5-line masters". That is wrong. The fixture stores the corrected statement and quotes the exported one in `master_source_as_exported`.
- **Transport-only amplitudes (control).** Every coefficient comes from the transport, except the tadpole and bubble ε³ cells.
- **Boundary.** The prior 1 TeV point serves as the external boundary: Buccioni, Kreer, Liu and Tancredi's published one_loop_amflow finite-ε AMF results (8 regulators), refit through ε² inside the transport.
  - These are the same published files, by `original_sha256`, as the conditioned masters of the 1 TeV release.
  - There is one straight six-coordinate ray to 500 GeV.
- **Path certification.** `certify_varying_mass_real` checked 54 (q q̄) and 102 (gg) Landau, Cayley and Gram surfaces, with 1 subdivision and no waypoints. The run used 30 accepted charts at 107 bits.
  - An independent two-leg route (1 TeV → √490 → 500 GeV) agrees to ≤ 9.3e-5 of the combined allowance.
  - The transported masters, certificates, two-leg comparison, ε³ refusals and costs are archived in `squared_transport_500gev.json.gz`.
- **Mixed charts.** Two charts are in play:
  - The IBP weights, the transport and the D061 record use the **binary64** chart `BankPoint::from_point`, with h = fl((125/173.3)²) = 2343056035488559/2⁵².
  - OneLOop ran on the **exact-decimal** chart of the printed momenta.
  - They differ by ≤ 3.55e-16 relative per coordinate. Neither error budget contains this offset (see [Controls](#controls-500gev-positive)).
- **Build.** The campaign binaries were built from a shared working tree with other workers' uncommitted edits (git head 183e71e). Native regeneration from a clean checkout is therefore **not** claimed. The replay is.

### Uncertainty (500gev-positive)

`modelled_abs_error` is the tracked `replay_squared` model: colour scalar errors, projection roundoff, numerator roundoff, and the light-source error plus 16 ulp. The ε⁻⁴ term uses the colour errors of M₋₂ only. It is a linear worst-case sum, **conditional** on the sources' own uncertainty models:

- the OneLOop error column;
- the exact-table error;
- the transported error, which is the eight-sample boundary-fit uncertainty (input roundoff + twice the largest leave-one-out change) propagated by the native kernel.

The roundoff components are binary64 estimates, not proofs.

- **Dominant term.** At the finite total, `scalar_sources` dominates (q q̄ 2.4e-8, gg 1.0e-6). It comes from the transported ε² masters. Numerator roundoff is 8e-15 to 3e-12, projection roundoff ≤ 2e-16 and the light source ≤ 2e-16.
- **Enforced.** All 14 exact pole identities hold inside the modelled error (largest ratio 0.075, gg renormalized nl2 ε⁻²). Every nonzero complete entry has a nonzero error. Every entry containing L has a nonzero light error.
- **Superseded model.** This model supersedes the campaign script's model, which `controls.uncertainty_model_regression` rebuilds. That model:
  - set every n_l² error to 0, including at a nonzero gg ε⁻² residual;
  - made the finite n_l¹ errors 5.4× (q q̄ renormalized) and 11.9× (gg bare) too small;
  - in the transport-only variant, violated the nl1 ε⁻³ identity by 12.9× and the ε⁻⁴ identity by 9.3×.
- **Still valid.** The campaign's total errors (±2.4e-8 q q̄, ±1.0e-6 gg) remain valid as conditional estimates.
- **Not in the budget:**
  - the decimal/binary64 chart offset;
  - correlations;
  - systematics of the published AMF measurements beyond their printed digits;
  - the unavailable ε³ of the 3–5-line masters, which only affects ε¹.

### Controls (500gev-positive)

Each limit is stated next to its control.

| Control | Result | What it does not test |
|---|---|---|
| Transport vs OneLOop, every master, ε⁻²…ε⁰. Subtracted in 60-digit decimals, against the **combined** error (OneLOop + transport). | ≤ 4.1e-15 scaled; up to 4.5× the combined error at ε⁻¹. The excess is the chart offset; rounding to binary64 first gives the same ratios. | Positive orders |
| Transport vs exact Feynman-parameter tadpoles/bubbles, ε¹ and ε² | ≤ 2.3e-15 scaled; ≤ 0.58 (ε¹) and 7e-5 (ε²) of the combined error | Triangles and up |
| Independent Feynman-parameter anchors (`anchor_squared.py`): Euclidean triangles q q̄ 17, 18 and gg 21, 24, 32, plus the timelike (0, 0, s; m_t³) triangle gg 31 on the +i0 sheet, ε⁰…ε² | All within transport error + quadrature error, worst 0.26 of the allowance; ε⁰ agrees with OneLOop to 1e-14 | Boxes and pentagons (none is Euclidean here); 17 of 23 gg triangles |
| Anchor mutations: col 31 ε² × (1 + 1e-6), conjugated col 31 ε¹ or ε², q q̄ col 17 ε¹ + 1e-12, swapped ε¹/ε² | All caught | |
| Direct physical-sheet ε¹/ε² parameter integrals for four boxes and five pentagons at 500 GeV (nine gg master columns, six identical q q̄ definitions) | ε² differences from transport 3.41e−10 to 2.21e−7. The checked directions account for 98.02% of the gg and 98.99% of the q q̄ modelled box/pentagon ε² contribution to the finite square. | Remaining box/pentagon directions, ε³ and other 500 GeV kinematic points |
| Independent Cheng–Wu/hypergeometric box integrals with real Gauss–Legendre quadrature, gg 41, 44 and 45 | At 500 GeV, ε² differs from native transport by 8.32e−13 to 1.10e−11. At 1 TeV gg 44 agrees with the conditioned published boundary to 8.64e−13. | Other box geometries and the dimension-shifted pentagon integral |
| D061 native AMF record, gg column 72, same binary64 chart, 12 digits, ε⁻²…ε¹ | ε¹ differs by 2.8e-17, 4e-8 of the transport error | D061 stops at ε¹ |
| MadLoop: 2Re⟨M₋₂\|M_k⟩ = r Re V_k, k ≤ 0, μ = 1 GeV | 2.4e-13 (q q̄), 2.7e-11 (gg) | ε¹, ε² of M1 |
| Quadratic light coefficient: q q̄ L vs closed form ε⁻¹…ε²; \|L\|² spin sum; gg L vs MadLoop | 3.5e-16; 3.9e-16; 1.0e-12 of the Born | nl0, nl1 |
| Historical OneLOop release (`squared_expected.json`, 62 complete archived entries) | Reproduced exactly; its 8 incomplete totals equal known_part + the new terms to 1.9e-16 | |
| Hybrid vs transport-only \|M1\|² | ≤ 1.3e-15 absolute, ≤ 1.5e-3 of the combined error | |
| μ law: bare M1(1 GeV) vs (1/m_t²)^ε M1(m_t), ε⁻²…ε² | ≤ 5.5e-16 | Internal (same projector) |
| Signed all-colour, all-helicity convolution with explicit SU(3) indices vs Gram, both schemes, ε⁻⁴…ε⁰; DFT finite regulator; positivity at real ε | ≤ 5.5e-16 with signs agreeing (coefficients of both signs); 1e-9; min 0.37 / 0.20 | |
| Phase and missing-order mutations: conjugated M1 at ε¹ or ε², one helicity dropped, no conjugation, truncated M1 or L | All caught or reported `incomplete` | |

No published or independent |M1|² exists at this point. All |M1|² values here are new.

### Limits (500gev-positive)

- **ε³ of the 3–5-line masters.** It is not available to 2 digits from the published boundary. The ε³ fit uncertainty is 6.6e-3, and the native kernel propagates it to 0.19 (q q̄) and 0.26 (gg), so the run refused it. As a result |M1|² at ε¹ is incomplete in this release. The follow-on [`eps1_500gev`](one_loop_squared/eps1_500gev/README.md) obtains ε³ by direct integration instead. Its errors are estimated, and an independent review checked its ε³ masters (see that package).
- **Independent positive-order checks.** Direct physical-sheet integrations now test ε¹ and ε² for nine 500 GeV box/pentagon masters. Together the corresponding columns cover 98.02% (gg) and 98.99% (q q̄) of the modelled ε² contribution from 46 and 13 measured box/pentagon directions. Replacing the selected ε¹ and ε² coefficients simultaneously would shift the renormalized finite totals by +1.19e−9 and +2.68e−12 GeV⁻². The selected fractions of the entire renormalized finite-error model are 97.55% and 98.75%. The published finite-square uncertainties still apply. D061 supplies an additional gg 72 check through ε¹, with its post-freeze integration refinement reported separately. [Frozen coefficients, sensitivity denominators and replay](one_loop_squared/physical_box_pentagon/README.md)
- **Events and schemes.** The release covers one event per energy. There is no CDR, FDH or IR-subtracted (hard) |M1|², and no q g channel.

### Release files (all new except `replay_squared.py`)

| Path | Role |
|---|---|
| `one_loop_squared/release_squared.py` | Entry point: replay, demand proof, controls, separation, costs |
| `one_loop_squared/anchor_squared.py` | Independent Feynman-parameter anchors (NumPy tanh-sinh / Gauss-Legendre) |
| `one_loop_squared/demand_exact.py` | Exact Q(ε) valuation of every column (≈ 45 s) |
| `one_loop_squared/archive_positive.py` | Maintainer: compacts the campaign outputs into the fixtures below (deterministic, `gzip -n` bytes) |
| `one_loop_squared/test_release_squared.py` | 32 tests; `SQUARED_SKIP_SLOW=1` skips the exact reduction and the clean-archive replay |
| `one_loop_squared/fixtures/squared_amplitudes_500gev_positive.json` | Hybrid M1 through ε², light loop through ε² |
| `one_loop_squared/fixtures/squared_controls_500gev_positive.json.gz` | Transport-only amplitudes and the μ = m_t projection |
| `one_loop_squared/fixtures/squared_transport_500gev.json.gz` | Transported masters, certificates, two-leg route, ε³ refusals, measured costs |
| `one_loop_squared/fixtures/squared_demand_500gev.json` | Per-column demand and its four sources |
| `one_loop_squared/fixtures/squared_expected_500gev_positive.json` | 178 pinned entries |
| `one_loop_squared/fixtures/squared_release_manifest.json` | SHA-256 of the release files, pins of the historical fixtures, provenance |
| `one_loop_squared/replay_squared.py` (changed) | `--write-manifest` lists only the historical fixtures; `l_error` accepts any number of light orders. The historical output is unchanged. |

### Costs

Measured on the shared login node, one thread unless noted.

| Step | Cost |
|---|---|
| `release_squared.py` (replay, anchors, controls) | 2–4 s |
| Tests: fast (`SQUARED_SKIP_SLOW=1`) / full | ≈ 7 s / 104 s (wall, NumPy threads) |
| Exact Q(ε) demand recomputation | 47 s |
| Clean `git archive HEAD` replay | 2.4 s extract + overlay; `--check` 3.8 s; historical `--check` 1.4 s |
| `archive_positive.py` (includes the exact reduction) | 48 s |
| Campaign (not repeated here) | Symbolica permit: 3183 s queued, 93.1 s held. Transports: q q̄ 1.6 s, gg 15.2 s cold; 0.8 / 1.7 s warm. Refused ε³ attempts: 0.7 / 6.6 s. √490 legs and two-leg checks: 3.6 + 2.3 / 12.3 + 9.4 s. Exporter: 38.9 s. Builds: master_bank 210 s, exporter dependencies 8 min. |

No native, transport or Symbolica work was repeated for this release.

## Follow-on: ε¹ of the archived 500 GeV event (`eps1_500gev`)

```sh
python -B one_loop_squared/eps1_500gev/release_eps1.py --check
```

[`one_loop_squared/eps1_500gev`](one_loop_squared/eps1_500gev/README.md) gives S[1], the ε¹ coefficient of |M1|² at the same event with the same conventions. It has both channels and both schemes with the n_l split, the pair decomposition, signed per-helicity values with their own errors, and the scope of every ε³ test. M1 at ε³ comes from native depth-5 IBP weights and direct physical-sheet integrations of all 69 distinct 3–5-line masters. ± is an **estimated** (empirical two-representation) error, not a rigorous bound. An independent physics review [verified the values](one_loop_squared/eps1_500gev/README.md#review): every value was reconstructed to ≤ 1.1e−15, and the ε³ masters were checked with code independent of the campaign evaluator. The review passed the errors and reproducibility with qualifications, which that README documents. A later independent refinement completed the checks: all 82 gg and 33 q q̄ columns. It found three shared gg boxes (gg 60, 49, 54) whose ε³ error the factor 5 undercovers, by up to 2.2×. Their effect on S[1] is ≤ 1e−13, and they are qualified separately. The published values and errors are unchanged. An independent 80-digit study of the n_l² cells then showed that the gg n_l² values carried binary64 cancellation from the light-subset weights: 8.3e−20 / 1.0e−19, which is 9,370× / 3,653× their printed master-only error and inside the documented ≈ 1e−12 roundoff exclusion. These cells now use the exact analytic light loop (C_gg(D)·B₀·J). They agree with the study to 4.2e−22 / 1.6e−21, and every n_l² cell carries an explicit roundoff allowance. This is a [targeted precision improvement](one_loop_squared/eps1_500gev/README.md#light-loop-precision-n_l²), not an invalidation: totals and their errors are unchanged, and `500gev-positive` needs no erratum.

| Channel | Scheme | S[1] total (n_l = 5) | ± (estimated) |
|---|---|---:|---:|
| q q̄ | renormalized | −4.6680276571e−02 | 2.9e−09 |
| q q̄ | bare | −1.0172567349e−01 | 4.0e−09 |
| gg | renormalized | −2.9024082930e−01 | 3.9e−07 |
| gg | bare | −4.5015043987e−01 | 4.5e−07 |

The tables, pins and `--check` of `500gev-positive` above are unchanged and still report ε¹ as `incomplete`.

## Follow-on: ε¹ of the authors' 1 TeV event (`eps1_1tev`)

```sh
python -B one_loop_squared/eps1_1tev/release_eps1_1tev.py --check
```

[`one_loop_squared/eps1_1tev`](one_loop_squared/eps1_1tev/README.md) gives S[1] at the authors' 1 TeV event with the conventions of `eps1_500gev` and the scale of the released 1 TeV fixture (μ² = 30625 GeV²). It has both channels, bare and top-decoupled renormalized schemes kept separate, the signed n_l split, pairs and per-helicity values. M1 at ε³ comes from native depth-5 IBP weights and 155 direct physical-sheet integrations of all 69 distinct 3–5-line masters, frozen by the producer and shipped as raw records. ± is an **EMPIRICAL** two-representation error, not a rigorous bound. An independent signed review confirmed the values and required four revisions (contraction roundoff from `abs_term_sum`, the exact gg light loop, a master-level per-helicity sheet test and triangle undercoverage at ε¹–ε³). All four are incorporated and regression-tested; see that README.

| Channel | Scheme | S[1] total (n_l = 5) | ± (empirical) |
|---|---|---:|---:|
| q q̄ | renormalized | −1.1140384808e−05 | 2.9e−10 |
| q q̄ | bare | −1.0791837579e−05 | 3.9e−10 |
| gg | renormalized | −8.4393342575e−06 | 6.1e−09 |
| gg | bare | +1.1539811931e−06 | 7.0e−09 |

The released 1 TeV fixtures and their replay are unchanged. The released gg renormalized nl2 ε⁰ value stands (the exact light loop agrees within 0.02σ), so no erratum is issued.

# Historical release (500 GeV through ε⁻², 1 TeV complete)

The sections below describe the original release. Its 500 GeV numbers stop at ε⁻² by construction and are superseded by the section above. Its 1 TeV numbers are current.

## Files

All new files have square-named paths.

| Path | Role |
|---|---|
| `examples/one_loop_squared.rs` | Cargo example that exports the complex colour-resolved amplitudes M⁽¹⁾, the Born colour vectors and the per-flavour light loop L. Paths are relative to `CARGO_MANIFEST_DIR` and inputs are recorded with SHA-256. |
| `one_loop_squared/fixtures/squared_amplitudes_500gev.json` | Archived 500 GeV event: amplitudes through ε⁰, light loop through ε². |
| `one_loop_squared/fixtures/squared_amplitudes_1tev.json` | Authors' 1 TeV event: amplitudes and light loop through ε². |
| `one_loop_squared/fixtures/squared_masters_{qqbar,gg}_1tev.json.gz` | Exporter input: Buccioni et al. AMFlow masters, conditioned through ε³ (`gzip -n`). |
| `one_loop_squared/fixtures/squared_manifest.json` | SHA-256 of every fixture, plus provenance (generator, hashes, timings, regeneration). |
| `one_loop_squared/fixtures/squared_expected.json` | 160 pinned spin sums used by `--check` and the tests. |
| `one_loop_squared/squared_provenance.json` | Source of the manifest's provenance block. |
| `one_loop_squared/archive_squared.py` | Deterministic compaction of a raw export into the fixtures. |
| `one_loop_squared/replay_squared.py` | Forms the squares, error bounds and checks. |
| `one_loop_squared/test_squared.py` | 28 tests, including exact pole identities and mutation tests. |
| `one_loop_squared/export_squared.sh` | Native regeneration and byte comparison. |

## Replay

```sh
python -B one_loop_squared/replay_squared.py                # verify hashes, print the finite totals
python -B one_loop_squared/replay_squared.py --out FILE.json
python -B one_loop_squared/replay_squared.py --check        # compare with squared_expected.json
python -B -m unittest discover -s one_loop_squared -p 'test_squared.py' -v
```

The replay refuses to run on fixtures whose SHA-256 differs from the manifest. It uses only NumPy and the tracked validation tables `benchmarks/oracle/{full_laurent,gg_light,gg_light_ren}.csv` and `benchmarks/full-virtual-buccioni.json`. It takes about 1 s and the tests about 5 s.

## Native regeneration

Each step has a separate boundary.

```sh
# 1. Build. No Symbolica permit is needed, and the exported Cargo build-dir is left as it is.
cargo build --release --locked --offline --example one_loop_squared
# 2-4. Unpack and verify the masters, export inside the permit, archive, compare byte-for-byte.
one_loop_squared/export_squared.sh OUT_DIR --no-build      # exit 3 if a fixture differs
```

Step 2 runs the exporter by itself:

```sh
RAYON_NUM_THREADS=1 flock "/tmp/pp-tth-symbolica-$UID.lock" \
  target/release/examples/one_loop_squared OUT_DIR [--masters DIR] [--light-cache DIR]
```

`--masters` defaults to `OUT_DIR/masters`, where `export_squared.sh` unpacks the archived masters. `--light-cache` defaults to `OUT_DIR/light-boundary-cache`. An empty cache solves the 22-digit massless-bubble boundary afresh.

`export_squared.sh OUT_DIR --archive-only` repeats steps 3 and 4 on an existing export. Keep `OUT_DIR` outside `target/`, and do not set `CARGO_BUILD_BUILD_DIR` or `--build-dir`. `CARGO_TARGET_DIR` is honoured.

## Conventions

- **Channels.**
  - `qqbar` is q q̄ → t t̄ H for one massless initial-state flavour, with the quark first. It is identical for every light flavour at this order, and there is no b-quark Yukawa.
  - `gg` is gg → t t̄ H.
  - q g and q̄ g have no one-loop virtual |M1|².
- **Couplings and normalization.**
  - Native units use g_s = 1, a unit Higgs–top vertex coupling (y_t/√2 = 1) and 1/(16π²) per loop. S_ε = (4π)^ε e^{−εγ_E} is extracted per loop. Values are in GeV⁻², summed over spins and colours.
  - Native × (16π²)² is the coefficient of (α_s/4π)² with the Born couplings stripped. The replay reports it as `alpha_s_over_4pi_squared_coefficient`.
  - Divide by 36 (q q̄) or 256 (gg) for the initial-state average.
- **Scheme.**
  - HV with four-dimensional external helicities.
  - `renormalized`: MS-bar α_s⁽⁵⁾(μ) with the top decoupled at zero momentum. The top mass, Yukawa coupling and external top residue are on shell. IR poles are **not** subtracted.
  - `bare`: unrenormalized amplitudes.
- **Events.**
  - Archived 500 GeV: μ = 1 GeV, m_t = 173.3 GeV, m_H = 125 GeV.
  - Authors' 1 TeV: μ = m_t = 175 GeV.
- **Colour.**
  - q q̄: basis [T^a_ji T^a_kl, δ_ji δ_kl], Gram diag(2, 9).
  - gg: basis [(T^aT^b)_kl, (T^bT^a)_kl, δ^ab δ_kl], Gram [[16/3, −2/3, 4], [−2/3, 16/3, 4], [4, 4, 24]].
  - Both Grams are checked against an explicit SU(3) sum.
- **Conjugation.** The complex Laurent coefficients are on the +i0 sheet and are conjugated coefficientwise with real ε: |M|²ₙ = Σ_{i+j=n} M_i† G M_j.
- **Flavour.** M1 = A + n_l L with n_l = 5.
  - A holds every n_l-independent graph, including one closed massive top (n_h = 1).
  - In `renormalized`, L includes the n_l part of −β₀, a pure (4/3)T_F/(16π²ε) Born counterterm.
  - The outputs are `nl0` = |A|², `nl1` = 2 Re⟨A|L⟩ (with the factor 2 included) and `nl2` = |L|², so that `total` = nl0 + 5 nl1 + 25 nl2.

## Scalar sources

Both sources are independent of the native AMF transport of the full channel.

- **Archived 500 GeV point.** OneLOop binary128 ordered scalars from ε⁻² to ε⁰ (`benchmarks/oracle/ordered_scalar_bank.csv`, errors in `ordered_scalar_errors.csv`). Tadpoles and bubbles add Feynman-parameter ε¹ to ε³ terms (`ordered_elementary_positive.csv`). Triangles, boxes and pentagons stop at ε⁰, so M⁽¹⁾ is complete only through ε⁰.
  - q q̄ lacks 9 triangles, 11 boxes and 2 pentagons.
  - gg lacks 23 triangles, 34 boxes and 12 pentagons.
- **Authors' 1 TeV point.** Buccioni, Kreer, Liu and Tancredi (arXiv:2312.10015) AMFlow masters, conditioned through ε³, with the elementary positive orders overlaid. M⁽¹⁾ is complete through ε².
- **Light loop L.** `LightQuarkCalculator`: the massless bubble by RustFlow DE transport (22-digit boundary, 16+4-digit transport, series order 80), projected in binary64.

## Coverage

These are the highest complete ε powers. The 500 GeV point stops early because M⁽¹⁾ is known only through ε⁰ there.

| Event | Channel | Scheme | total | n_l⁰ | n_l¹ | n_l² |
|---|---|---|---:|---:|---:|---:|
| 1 TeV | q q̄, gg | bare, renormalized | **ε⁰** | **ε⁰** | **ε⁰** | ≥ ε⁰ |
| 500 GeV | q q̄ | bare | ε⁻² | ε⁻² | ε⁻¹ | ε¹ |
| 500 GeV | q q̄ | renormalized | ε⁻² | ε⁻² | **ε⁰** | ε² |
| 500 GeV | gg | bare | ε⁻² | ε⁻² | **ε⁰** | ε² |
| 500 GeV | gg | renormalized | ε⁻² | ε⁻² | ε⁻¹ | ε¹ |

The 500 GeV finite term is **explicitly incomplete**. Its ε⁻¹ and ε⁰ entries have `"status": "incomplete"`, with `value` and `modelled_abs_error` set to null, never 0.

The total entries carry a `partial` block. Its `known_part` excludes r Re V_{n+2}, where V_k = 2⟨B|M1_k⟩ is colour-summed and r = −Σ C_i/(16π²). At ε⁰ it also excludes the colour-resolved M1 at ε¹.

Orders of the light pieces below the structural leading power are exact zeros by power counting. The entries are checked to vanish numerically below 4e-144 relative.

## Results

All values are native GeV⁻², spin and colour summed. ± is the **modelled** error `modelled_abs_error` described in [Error scope](#error-scope). It is not a global or certified bound. Entries without ± have a modelled error below 1e-6 relative.

### Authors' 1 TeV event, μ = m_t = 175 GeV

| Channel | Scheme | Piece | ε⁻⁴ | ε⁻³ | ε⁻² | ε⁻¹ | ε⁰ |
|---|---|---|---:|---:|---:|---:|---:|
| q q̄ | renormalized | total | 2.439522460e-08 | −1.058124686e-07 | 5.618464568e-07 | −1.838387967e-06 | 5.474294246e-06 ± 2.5e-09 |
| q q̄ | renormalized | n_l⁰ | 2.439522460e-08 | −1.058124686e-07 | 6.728003259e-07 | −1.776767766e-06 | 5.007487488e-06 ± 2.5e-09 |
| q q̄ | renormalized | n_l¹ | 0 | 0 | −2.219077383e-08 | −1.232404029e-08 | −7.111561023e-09 |
| q q̄ | renormalized | n_l² | 0 | 0 | 0 | 0 | 2.009458253e-08 |
| q q̄ | bare | total | 2.439522460e-08 | −4.045909260e-07 | 1.897463405e-06 | −3.106798069e-06 | 1.213531732e-05 ± 2.5e-09 |
| gg | renormalized | total | 2.351233383e-07 | −8.544735114e-07 | 1.567306957e-06 | −3.891928451e-06 ± 4.5e-12 | 1.796556224e-05 ± 4.0e-08 |
| gg | renormalized | n_l⁰ | 2.351233383e-07 | −5.932253577e-07 | 1.105166607e-06 | −3.891167571e-06 ± 4.5e-12 | 1.886927904e-05 ± 4.0e-08 |
| gg | renormalized | n_l¹ | 0 | −5.224963074e-08 | 7.791428373e-08 | 6.514687992e-09 ± 7.0e-15 | −1.860498573e-07 ± 1.2e-11 |
| gg | renormalized | n_l² | 0 | 0 | 2.902757263e-09 | −1.333372788e-09 | 1.061299586e-09 |
| gg | bare | total | 2.351233383e-07 | −2.007536828e-06 | 4.474440083e-06 | −2.132955580e-06 ± 4.6e-12 | 1.965962056e-05 ± 4.0e-08 |

### Archived 500 GeV event, μ = 1 GeV

| Channel | Scheme | Piece | ε⁻⁴ | ε⁻³ | ε⁻² | ε⁻¹ | ε⁰ |
|---|---|---|---:|---:|---:|---:|---:|
| q q̄ | renormalized | total | 4.430730700e-07 | −8.815931138e-06 | 1.217284234e-04 | incomplete | incomplete |
| q q̄ | renormalized | n_l¹ | 0 | 0 | −2.384297931e-06 | 3.441429808e-05 | −3.689621225e-04 |
| q q̄ | renormalized | n_l² | 0 | 0 | 0 | 0 | 3.480950317e-06 |
| q q̄ | bare | n_l² | 0 | 0 | 2.769206688e-08 | −5.960744827e-07 | 6.465113306e-06 |
| gg | renormalized | total | 3.962935833e-06 | −8.553094184e-05 | 1.070635081e-03 | incomplete | incomplete |
| gg | renormalized | n_l² | 0 | 0 | 4.892513374e-08 | −1.098578699e-08 | 1.167301642e-07 |
| gg | bare | n_l¹ | 0 | 0 | 9.887208293e-08 | −2.227335524e-06 | 2.370153020e-05 |

`--out` reports every scheme, piece and helicity. The incomplete ε⁻¹ total equals `known_part` + r Re V₁:

- q q̄ renormalized: −7.913141e-04 + (−1.688686e-02) Re V₁.
- gg renormalized: −7.245152e-03 + (−3.799544e-02) Re V₁.

## Error scope

`modelled_abs_error` is the linear sum of the modelled components below, with no covariance assumption. It is **conditional** on the scalar sources' own uncertainty models and on rounding estimates. It is not a global or certified bound, and not a standard deviation. Each complete entry carries the sum and its `error_breakdown`.

**Modelled, conditional on the source's uncertainty model:**

- `scalar_sources`: the source uncertainty of each event's scalars, propagated per colour component through the IBP weights.
  - 500 GeV: the OneLOop scalar errors and the elementary positive orders.
  - 1 TeV: the conditioned **scalar fit uncertainty**. This is the input decimal roundoff through the fit matrix plus twice the largest leave-one-out change, as stated inside each masters file.
  - A term with exactly one universal double-pole factor M₋₂ = r B uses the signed spin-summed interference error of its other factor, once.
  - The ε⁻⁴ term |M₋₂|² uses only the colour-component errors of M₋₂. Earlier versions also added a spin-summed V₋₂ term here, which counted the leading uncertainty twice.
  - At 1 TeV this term is > 99.99 % of every finite total and n_l⁰ error. It comes from the ε² masters, whose relative fit uncertainty is 1.1e-6 at ε² and 6.6e-3 at ε³.

**Modelled, rounding diagnostics (estimates, not proofs):**

- `projection_roundoff`: the projector roundoff estimate reported by the exporter.
- `numerator_roundoff`: the exporter's `colour_numerator_roundoff_sensitivity` per colour component and the spin-summed `numerator_roundoff_sensitivity`.
  - It dominates at the pole orders.
  - It is required: without it, the ε⁻⁴ residual of the exact identity |M1|²₋₄ = r² Σ Born exceeded the earlier error by 266× (q q̄) and 475× (gg) at 1 TeV. The nl1 ε⁻³ identity was exceeded too.
  - It dominates the small 1 TeV n_l¹ finite errors for q q̄ renormalized and gg bare.
- `light_source`: the error reported by the **light-sector numerical source** times the exact prefactor, plus a binary64 allowance of 16 ulp per entry.
  - The reported error is the massless-bubble DE transport compared against a refinement: `master_ratio_abs_error` for q q̄ and `master_weight_abs_error` for gg.
  - It enters nl0, nl1 and nl2. Every nonzero complete entry, including every light square, has a nonzero modelled error, and the tests enforce this.
  - The q q̄ light loop is checked independently against its closed form to 5.9e-16 relative.
  - The gg light loop is checked against MadLoop at 500 GeV, to 1.2e-14 (bare) and 1.0e-12 (renormalized) relative to the Born.

**Checked against exact identities.** `exact_pole_identities` compares the modelled error with residuals of identities known in closed form:

- |M1|²₋₄ = nl0₋₄ = r² Σ Born.
- nl1₋₃ = 2 r c Σ Born, where c = −(2/3)/(16π²) for bare q q̄ and c = +(2/3)/(16π²) for renormalized gg. It is exactly 0 where L starts at ε⁰.
- nl2₋₂ = c² Σ Born.

Every residual lies within the modelled error. The largest ratios are 3.5e-3 for the q q̄ ε⁻⁴ and nl1 identities and 7.5e-2 for the gg renormalized nl2 identity.

**Unmeasured:**

- **Reported zero light errors.** The light source wrote `0.0` for the gg weight error at ε⁻², at both events. The fixture stores it as `null` (`reported_zero_error_policy`), and it is **not** a certified zero. `light_error_unestimated_orders_used` is empty for every scheme, because that order lies below the structural leading power of L.
- Errors of the scalar sources beyond their own stated models (the OneLOop error column, the fit leave-one-out model), and of the light transport beyond its refinement comparison.
- Correlations between components or orders.
- Structural zeros by power counting (M below ε⁻², L below its leading power). These are checked numerically but not bounded.
- Truncation: incomplete orders are not estimated.

## Benchmarked versus new

- **New here.** Every |M1|² value in this document, at both events and in both schemes, and its n_l split. No published or earlier pp_tth value of |M1|² exists to compare with.
- **Benchmarked inputs.**
  - The one-loop amplitudes' pole and Born-interference parts agree with independent MadLoop runs at 500 GeV (the MadLoop anchor).
  - The q q̄ light loop agrees with its closed form at both events.
  - The gg light loop agrees with MadLoop at 500 GeV.
  - The 1 TeV masters are Buccioni et al.'s published AMFlow values, conditioned in pp_tth.
- **Reproduced, not independent.**
  - The gg 1 TeV amplitudes are bitwise equal to `benchmarks/full-virtual-buccioni.json`, which uses the same conditioned masters.
  - These fixtures reproduce the earlier scratch campaign's |M1|² bitwise on all 142 orders it computed.
  - The scratch README's 500 GeV q q̄ n_l² ε⁰ value 3.480950317e-06 is the renormalized scheme. The bare value is 6.465113306e-06.
  - Archived q q̄ n_l² is complete through ε¹ (bare) and ε² (renormalized). The scratch coverage table listed ε² for both, which is wrong for bare.

## Checks

Thresholds are enforced by `test_squared.py`.

| Check | Result |
|---|---|
| Fixture SHA-256 vs manifest; a one-digit edit is rejected | pass |
| Raw export → `archive_squared.py` → fixtures is byte-identical, for both the original scratch export and a fresh native `cargo` regeneration with a freshly solved light boundary | pass (both) |
| Explicit SU(3) colour sum vs Gram constants | 4.4e-16 |
| Finite regulator: DFT of ε⁴\|M(ε)\|² from explicit colour tensors vs convolution | < 1e-9 relative |
| Positivity of ε⁴\|M_trunc(ε)\|² at real ε = ±0.1, ±0.2, ±0.4 | > 0 |
| Universal double pole M₋₂ = r B per colour component | ≤ 3.6e-13 (q q̄), ≤ 1.6e-11 (gg) |
| \|M1\|²₋₄ = r² Σ Born, which is positive and unlike 2Re⟨M0\|M2⟩ | residual ≤ modelled error (`exact_pole_identities`) |
| nl1₋₃ = 2 r c Σ Born and nl2₋₂ = c² Σ Born | residual ≤ modelled error |
| Every nonzero complete entry has a nonzero modelled error | pass |
| MadLoop anchor at 500 GeV: 2Re⟨M₋₂\|M_k⟩ = r Re V_k^MadLoop for k = −2…0 | 2.4e-13 (q q̄), 2.7e-11 (gg) |
| q q̄ light loop vs closed form, ε⁻¹ to ε² | 5.9e-16 |
| q q̄ \|L\|² spin sum vs closed form | 6.4e-16 |
| gg light loop: no singlet component, and L₁ = −L₂ (Furry) | exactly 0 |
| Light counterterm equals (4/3)T_F/(16π²ε) B | exactly 0 |
| Flavour closure: total vs nl0 + 5 nl1 + 25 nl2 | 4.4e-16 |
| **Flavour reconstruction:** \|A + nL\|² at n = 0, 1, 2, solved for the quadratic, vs nl0, nl1, nl2, and its n = 5 prediction vs \|M1\|² computed directly | 3.2e-16; 5.6e-15 |
| Hermiticity, Im/\|z\| | 3.2e-15 |
| gg 1 TeV \|M1\|² from `benchmarks/full-virtual-buccioni.json`. This uses the same conditioned masters, so it checks reproducibility, not an independent source. | bitwise equal |
| **Mutations.** Each must be caught: a scaled q q̄ light entry (closed form), a scaled gg light entry (MadLoop and Furry), a perturbed double pole, a sign slip in Im M1 at ε² (only the pinned 1 TeV q q̄ renormalized orders move), swapped bare/renormalized light loops (counterterm) | all caught |

The n_l split itself cannot be tested from M alone. It relies on the exporter's n_l = 5, which the tests assert, and on L being verified independently.

## Provenance and timing

The manifest's provenance block records:

- the archived fixtures' generator: the rustc-built predecessor of the example, with its source, binary and linked rlib hashes and the raw export hashes;
- the hashes of every input and validation table;
- the native regeneration with the cargo example: the revision built, a hash of the uncommitted source diff, binary and raw-export hashes, timings and the byte comparison. Wall-clock diagnostics are excluded from the fixtures, so they are deterministic.

| Step | Time |
|---|---|
| Original export: wait for the Symbolica permit | 46 min |
| Original export inside the permit, one thread | 334 s |
| — fresh light-quark boundary (22 digits) | 195 s |
| — gg 500 GeV projection (three depth probes) | 99 s |
| — gg 1 TeV projection | 25 s |
| — q q̄ projections | 8 s |
| `cargo build --release --example one_loop_squared` (pp_tth library rebuilt) | 90 s |
| Native regeneration: wait for the Symbolica permit | 38.6 min |
| Native regeneration inside the permit, one thread | 323 s |
| — fresh light-quark boundary (22 digits) | 196 s |
| — gg 500 GeV projection | 90 s |
| — gg 1 TeV projection | 25 s |
| — q q̄ projections | 7 s |
| Replay | ≈ 1 s |
| Tests (28) | ≈ 5 s |
