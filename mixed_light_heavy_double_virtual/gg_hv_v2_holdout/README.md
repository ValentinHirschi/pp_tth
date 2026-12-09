# HV heavy ε² numerator holdout of V₂ in the gluon mixed cross

This directory releases the missing numerical **numerator diagnostic** for the ε² term of V = 2⟨B|M₁,h⟩, the HV Born–heavy one-loop projection in gg → t t̄ H. It is not a new two-loop coefficient. It makes no claim about the native integrand, the masters or any other scalar data. In the five-flavour UV scheme, c V₂ enters the released ε¹ mixed cross as X_UV[1] = X_bare[1] + c V₂ with c = 1/(24π²). The HV release ([`2e1eae1`](../README.md)) and the CDR release ([`40f257e`](../gg_cdr_cross/README.md)) both said their UV radii were *conditional on an unmeasured ε² heavy-numerator holdout*. This package measures that holdout. Both releases are pinned and left unchanged. [Product](fixtures/v2-holdout.json) · [Evidence](fixtures/evidence.json) + [colour amplitudes](fixtures/evidence-colour.json)

**Units.** V₂ is in GeV⁻² with 16 helicities and the unaveraged SU(3) colour sum, g_s = 1 and y_t/√2 = 1. The cross is per unit n_l n_h. Each complex number is written [Re (physical), Im (orientation diagnostic)].

**What was varied.** The fitted HV heavy one-loop numerators of all 26 closed-top graphs were refitted six ways and propagated through the native projection, colour contraction and scale transport:

| Variant | Training sites | Spin dimensions D (fit; intended check) |
|---|---|---|
| `shift_a` | physical nodes +0.37, μ² nodes +0.29 | 5, 6 (7) |
| `shift_b_scale075` | nodes ×0.75 − 0.41, μ² +0.53 | 5, 6 (7) |
| `scale05_shift013` | nodes ×0.5 + 0.13, μ² +0.11 (worse-conditioned chart) | 5, 6 (7) |
| `dims78_native_nodes` | native integer nodes | 7, 8 (5) |
| `dims79_shift_a` | as `shift_a` | 7, 9 (6) |
| `dims68_shift_c` | nodes ×1.25 − 0.23, μ² +0.71 | 6, 8 (7) |

Each refit shares either no loop momentum or no spin dimension with the native fit (native: integer nodes, D = 5, 6). Three controls (`sample_ulp_seed1..3`) perturb every native training sample by ±1 ulp. Kinematics, Born, colour basis, masters and contraction are the native ones (archived 500 GeV transported solution; published AMF boundary at 1 TeV). [Variant specs](source/specs/)

## Result

δ is the change in c V₂ of a refit relative to native, kept **signed and complex**. The same six refits are used in every row. δ splits exactly into cells δ_{g,h,k}: graph g, helicity h and colour structure k of (TᵃTᵇ, TᵇTᵃ, δᵃᵇ1), with δ_{g,h,k} = c · 2 Σᵢ conj(Bₕ,ᵢ) Gᵢₖ Δa_{g,h,k}. The cells close on the per-helicity shifts to 4.5e−16 of the largest c V₂ per helicity. Four kinds of measure answer different questions:

- **Coherent** max_v |δ(v)|: the measured shift of the published quantity, all correlations kept.
- **Componentwise** max_v |Re δ| and max_v |Im δ| taken separately; the two may come from different variants.
- **Variant-outer** max_v Σ_cells |δ_cell(v)|: one refit at a time, no cancellation between its cells (g, gh or ghk).
- **Variant-inner** Σ_cells max_v |δ_cell(v)|: each cell takes its worst refit independently. This is the most conservative of the four.

The ordering coherent ≤ outer g ≤ outer gh ≤ outer ghk, outer ≤ inner and inner g ≤ gh ≤ ghk is gated on every row.

| Event, scale | Published X_UV[1] radius | Native c V₂ | Coherent | Componentwise Re, Im | Outer gh | Inner gh | Outer ghk | Inner ghk |
|---|---:|---|---:|---|---:|---:|---:|---:|
| 500 GeV, μ² = 1 GeV² (primary) | HV 1.508e−14 · CDR 1.540e−14 | +9.8073e−6 + 2.2269e−8 i | **8.61e−20** | 8.61e−20 (`dims79`), 1.66e−20 (`shift_b`) | **5.94e−19** | 7.94e−19 | 9.57e−19 | 1.23e−18 |
| 500 GeV, μ = m_t (auxiliary) | none | +1.4025e−7 − 1.4241e−8 i | 6.23e−22 | 5.72e−22, 5.20e−22 | 1.20e−20 | 1.57e−20 | 1.96e−20 | 2.46e−20 |
| 1 TeV, μ = m_t (primary) | HV 2.199e−12 · CDR 2.199e−12 | +2.9891e−8 + 4.8177e−10 i | **3.51e−21** | 3.48e−21 (`scale05`), 1.76e−21 (`dims79`) | **1.93e−20** | 2.12e−20 | 2.12e−20 | 2.32e−20 |
| 1 TeV, μ² = 1 GeV² (auxiliary) | none | +1.5323e−6 + 3.7083e−7 i | 1.41e−19 | 6.43e−20, 1.31e−19 | 1.10e−18 | 1.21e−18 | 1.28e−18 | 1.40e−18 |

The archived 500 GeV event has m_t = 173.3 GeV, and the 1 TeV event has m_t = 175 GeV. Every value is in GeV⁻². The largest coherent shift of any row is 1.41e−19 (`scale05_shift013`, 1 TeV, μ² = 1). The largest all-colour envelope (inner ghk) of any row is 1.40e−18, in the same row. The graph-only measures (outer g, inner g) are in the product.

**Ratios at the primary scales against the published radii:**

| Ratio of measured shift to | Measure | 500 GeV, μ² = 1 | 1 TeV, μ = m_t |
|---|---|---:|---:|
| HV X_UV[1] radius (1.508e−14 · 2.199e−12) | coherent | **5.7e−6** | **1.6e−9** |
| | componentwise modulus | 5.8e−6 | 1.8e−9 |
| | outer gh | **3.9e−5** | **8.8e−9** |
| | inner gh | 5.3e−5 | 9.6e−9 |
| | inner ghk | 8.1e−5 | 1.05e−8 |
| CDR X_UV[1] radius (1.540e−14 · 2.199e−12) | coherent | 5.6e−6 | 1.6e−9 |
| | outer gh | 3.9e−5 | 8.8e−9 |
| | inner ghk | 8.0e−5 | 1.05e−8 |
| c V₂ part of the HV UV radius (4.13e−15 · 6.07e−15) | coherent | 2.1e−5 | 5.8e−7 |
| | outer gh | 1.4e−4 | 3.2e−6 |
| | inner ghk | 3.0e−4 | 3.8e−6 |

**Signed shifts δ(c V₂) in GeV⁻², all four rows:**

| Variant | 500 GeV, μ² = 1 | 500 GeV, μ = m_t | 1 TeV, μ = m_t | 1 TeV, μ² = 1 |
|---|---|---|---|---|
| `shift_a` | +2.014e−20 − 6.408e−21 i | +2.861e−22 − 1.395e−22 i | +2.968e−22 − 3.043e−22 i | −2.311e−20 + 3.536e−20 i |
| `shift_b_scale075` | +2.197e−20 − 1.661e−20 i | −4.863e−22 + 5.364e−24 i | −1.430e−23 + 1.450e−22 i | −1.419e−20 − 5.721e−21 i |
| `scale05_shift013` | +4.394e−20 + 1.674e−21 i | +2.575e−22 + 1.073e−23 i | +3.483e−21 − 4.482e−22 i | −5.264e−20 + 1.309e−19 i |
| `dims78_native_nodes` | −5.493e−21 + 3.218e−21 i | −5.721e−23 − 1.520e−22 i | +7.867e−23 + 5.308e−23 i | −3.639e−20 + 2.369e−20 i |
| `dims79_shift_a` | −8.605e−20 − 2.989e−21 i | −5.721e−22 − 2.324e−22 i | +1.616e−21 − 1.759e−21 i | −6.431e−20 + 7.438e−20 i |
| `dims68_shift_c` | −1.282e−20 − 3.962e−21 i | −3.433e−22 − 5.203e−22 i | +5.221e−22 + 1.212e−22 i | −1.762e−20 + 1.716e−20 i |
| one-ulp noise, coherent max | 1.70e−20 | 5.38e−22 | 6.60e−22 | 3.05e−20 |

The product also stores, per variant:
- the refitted c V₂ in full;
- the shift at every Laurent order and per parent class;
- the absolute sums over graphs, over graphs and helicities, and over graphs, helicities and colours.

The refit shifts are 1.2–5.3 times the one-ulp training noise. Relative to c V₂ they are at most 1.2e−13, which is binary64 fitting roundoff and not a model error.

## What the result constrains

- **Constrained:** the numerator-fit part of the **c V₂ term** of X_UV[1]. This covers every sampling choice the native fit makes: node positions, chart conditioning and the pair of spin dimensions. The published c V₂ radius (4.13e−15 at 500 GeV, 6.07e−15 at 1 TeV) has three parts:
  - c × scalar, from the masters: 2.43e−15 and 1.6e−17;
  - c × one-ulp numerator roundoff: 1.70e−15 and 6.05e−15;
  - projection roundoff.

  The measured refit shift, by any of the measures, is far inside the one-ulp part alone.
- **Not constrained:**
  - the lower-order **numerator holdout model** in X_bare[1] (1.049e−14 at 500 GeV, 2.187e−12 at 1 TeV). It comes from the heavy–light contraction, which is not part of V, and it is 70% and 99.4% of the HV UV radius.
  - the scalar (master) errors, which are held fixed by design.
  - the CDR−HV evanescent shifts, with their own UV radius of 3.2e−16 and 4.5e−19.
  - any error common to the native Feynman rules, network contraction, kinematics, Born or colour basis (**shared-integrand limit**). Every refit samples the same native numerator function, so a common error cancels in δ. The checker injects +1e−13 GeV⁻² into V₂ of the native fit and every refit; every coherent refit statistic stays unchanged to the last bit.

**Public independent anchor (40f257e).** The CDR producer steps 2 and 3 tracked in `40f257e` ([non-box classes](../gg_cdr_cross/fixtures/producer/step2_nonbox_20graphs.json), [box, N = 160](../gg_cdr_cross/fixtures/producer/step3_box_6graphs.json)) compute the HV class projections by a separate quadrature. The checker compares them with the native class sums and the total. They agree to the following difference in c V₂ (all classes are in the product):

| Row | Total difference in c V₂ (GeV⁻²) | Fraction of the c × native V₂ radius | Detects a 1e−13 injection |
|---|---:|---:|---|
| 500 GeV, μ² = 1 | 3.4e−18 | 8.2e−4 | yes |
| 500 GeV, μ = m_t | 5.6e−17 | 2.3e−2 | yes |
| 1 TeV, μ = m_t | 1.3e−22 | 2.1e−8 | yes |
| 1 TeV, μ² = 1 | 9.9e−20 | 4.7e−7 | no |

The gate is 5% of that radius. The box class dominates the difference at 500 GeV. The anchor limits a common-mode error only to its own precision, which at 500 GeV is about 40 to 90 000 times coarser than the coherent refit shifts. The private six-box anchor that the producer and the reviewer used is not shipped and not used here.

## Consequence for the uncertainties

**Primary UV rows (HV and CDR, 5F UV).** The ε² numerator holdout is now measured. Adding the variant-outer gh shift to the published HV radii would raise them by a relative 3.9e−5 at 500 GeV (1.50811e−14 → 1.50817e−14) and by 8.8e−9 at 1 TeV. Even the most conservative all-colour variant-inner envelope raises them by only 8.1e−5 and 1.05e−8. The CDR figures are 8.0e−5 and 1.05e−8. Neither printed radius changes at three significant digits. The **measured primary HV and CDR UV radii are kept as released** (HV 1.51e−14 and 2.20e−12, CDR 1.54e−14 and 2.20e−12).

The qualifier "conditional on an unmeasured ε² heavy-numerator holdout" is resolved empirically for these two events, with these caveats:

- **finite sample:** six refits and three one-ulp seeds are a finite ensemble, so the numbers are measured spreads, not a statistical bound;
- **shared integrand:** every refit shares the native integrand and contraction, and the public anchor sees a common error only to its own precision;
- **masters:** they are held fixed.

At 1 TeV the earlier worst case was a 332× one-ulp extrapolation, c × 332 × 1.44e−12 ≈ 2.0e−12 GeV⁻², comparable to the radius. That case is not realised: the measured coherent shift is 3.5e−21. The other qualifications of the parent releases still hold. These include the HV holdout model that dominates the radii, the physical blind spot of the real W₀ and c, and the scope exclusions.

**Bare = minimal hard (HV and CDR).** c V₂ does not enter X_bare[1] = X_hard[1], so those radii (1.10e−14 and 2.19e−12) are insensitive to V₂. This diagnostic says nothing about them, and they stay as released.

**CDR shift itself versus inherited HV part.** The CDR UV radius is the inherited HV radius plus the radius of the CDR shift W₀ ΔC₁ + c ΔV₂. That shift comes from separate routes with extra-axis polarizations, which are not varied here. Its own radius (3.2e−16 and 4.5e−19) stays as released. Only the inherited HV c V₂ part is covered, with the ratios in the table.

**Auxiliary scales (500 GeV at μ = m_t, 1 TeV at μ² = 1).** No X_UV[1] radius was published at these scales, in either HV or CDR. This package does not create one, because X_bare[1] has no radius there. Two things can legitimately be quoted:

- the measured ε² refit shift of c V₂ (table above): at 500 GeV, 6.2e−22 coherent, 1.2e−20 outer gh and 2.5e−20 inner ghk; at 1 TeV, 1.41e−19, 1.10e−18 and 1.40e−18;
- its ratio to c times the native V₂ radius released at the same scale (2.47e−15 and 2.12e−13 in [`inputs.json`](../../benchmarks/renormalization/gg-heavy-mass-insertion/inputs.json)): at 500 GeV, 2.5e−7 coherent, 4.9e−6 outer gh and 1.0e−5 inner ghk; at 1 TeV, 6.6e−7, 5.2e−6 and 6.6e−6.

This covers only the numerator-refit part of the c V₂ term. It is not a complete auxiliary-scale uncertainty.

## Independent review and its resolution

The signed independent review (verdict **PASS_WITH_MINOR_QUALIFICATIONS**, receipt SHA-256 `b1e2716f…`, not in Git) raised five minor points. Each is resolved against the code and data shipped here, as recorded in the product under `review_resolution`:

- **F1. The 1 TeV cross difference.** The difference of 2.08e−23 GeV⁻² between c V₂ here and the released HV cross is not a summation-order effect. `inputs.json` has m_t² = 30625.00000000006, while the cross is evaluated at μ² = 30625. The exact shift ℓ = ln(30625/30625.00000000006) = −1.89e−15, summed as in [positive_cross.py](../positive_cross.py), reproduces the released V₂, c V₂ and radius **bit for bit**. All three are gated.
- **F2. The raw ε-coefficient ratio is meaningless.** On the 20 closed-H graphs the native D = 5 and D = 6 evaluations agree bitwise, so the driver's `rel_epsilon` divides by `f64::MIN_POSITIVE`. The raw field stays in the evidence unchanged and is not used. The checker gates that scale_ε = 0 on exactly those 20 graphs. It then normalises per graph by the graph's own four-dimensional scale: max |ε coefficient| / scale_at_four ≤ 1.1e−13 at 500 GeV and ≤ 3.1e−10 at 1 TeV (one-ulp seed 3; 8.0e−11 for `dims68`, the review's figure). This is the same order as the change of the D = 4 coefficient itself (≤ 4.8e−10), so it is fit roundoff.
- **F3. The built-in Cartesian check.** The patched driver's built-in Cartesian check uses 2·hi − lo, which evaluates at D = 2 D_b − D_a: 9, 11 and 10 for `dims78`, `dims79` and `dims68` instead of 5, 6 and 7. It stays small (≤ 2.2e−14) only because the HV closed-top numerators do not depend on D. The product reports, per variant, the dimension actually evaluated, whether it is a holdout, and the raw error. That check is **not used** in any conclusion. The built-in scaled holdout (≤ 7.4e−14) and the off-training points evaluate at the correct D. The checker and a unit test interpolate a synthetic affine N(D) with nonzero slope at the true abscissa. The 2·hi − lo formula misses N(dims[2]) for exactly the three non-native D pairs.
- **F4. The envelope and maximum order.** Variant-outer and variant-inner sums over g, gh and ghk are now separate, named measures, with the coherent signed refits kept. Inner gh is 1.34, 1.31, 1.10 and 1.10 times outer gh on the four rows, as the review found.
- **F5. The singlet colour component.** The δᵃᵇ1 component is nonzero only per individual box (≤ 6.6e−4) and open-H (≤ 5.1e−4) graph. It is exactly zero in the other five classes. It cancels (Furry) in every class sum (≤ 2.2e−17) and in the 26-graph total (≤ 2.3e−17), and its share of V₂ is ≤ 4.9e−16. It therefore does not enter the physical V₂. It does contribute to the per-graph ghk envelopes, through unpaired graphs.

## Directions, scale transport and checks

The [checker](holdout_check.py) uses the standard library only. It rebuilds every number from the evidence and the pinned public files, and applies 2328 gates.

- **Native gate.** The native all-graph V (five orders), its radius at both scales and the 16 per-helicity values at μ = m_t equal `inputs.json` bitwise at both events. The three driver processes give the same per-graph data (SHA-256 of the canonical block). Per-class sums of the per-graph projections reproduce the released class projections to 4.4e−15 or better. c V₂ equals the released HV cross bitwise at 500 GeV, and at 1 TeV after the exact ℓ shift (F1). Summing the graphs in generation order instead of class order leaves V₂ bitwise unchanged.
- **Colour and helicity.** The checker builds the colour Gram of (TᵃTᵇ, TᵇTᵃ, δᵃᵇ1) from explicit Gell-Mann matrices and gates it against the exact (16/3, −2/3, 4; −2/3, 16/3, 4; 4, 4, 24). With it, every per-graph, per-helicity V₂ is rebuilt from the stored ordered colour amplitudes and the Born amplitudes, to 7.8e−15 relative. The same Gram reproduces the Born spin-colour sum.
  - No helicity has a vanishing Born, so all 16 enter.
  - The singlet behaves as described under F5.
- **Spin dimension.** Removing the fitted spin-dimension (ε) coefficient changes V₂ by at most 2.1e−15 relative. In these one-loop graphs D enters only through μ², so only the four-dimensional/μ² direction enters, and every refit varies it.
- **Scale transport.** The law is V_k(μ²=1) = Σ_j L^j/j! V_{k−j}(μ=m_t), with L = −ln m_t² (−10.31 at 500 GeV, −10.33 at 1 TeV).
  - It holds for every variant, all-graph and per graph, to 8.7e−19, against a tolerance of 10⁻³ of the released V₂ radius.
  - Four wrong transports are refused: a flipped log sign, ln m_t instead of ln m_t², V₁ used as V₂, and the μ = m_t value quoted at μ² = 1.
  - At μ² = 1 the refit shift is mostly lower-order refit changes amplified by the logs (L²/2 ≈ 53, L³/6 ≈ −183). At 500 GeV the largest term is the ε⁻¹ binary64 residual of the all-graph pole cancellation times L³/6. The five transported terms are stored per variant, and their sum is gated.
- **Fit self-consistency.** Every refit uses the native monomial targets, and the built-in scaled D-holdouts are ≤ 7.4e−14. The spin-dimension coefficient is covered under F2 and the Cartesian check under F3.
- **Off-training numerator points.** Fresh points (520 per event, D = 5…9, random extra-dimensional directions) were evaluated by direct network contraction, a different route from the sampled fit. Their worst scaled errors are 1.1e−14 at 500 GeV and 1.5e−12 at 1 TeV (Compton R2). The public six-parent ε ≤ 1 holdouts are 5.2e−15 and 7.4e−14.
- **Corruption controls.** Twenty-three corruptions are each refused by at least one gate:
  - one-ulp changes to the native V₂ (Re, Im) and its radius;
  - swapped scale labels; ε¹ used as ε²; a flipped log sign;
  - an omitted graph or helicity; a flipped helicity sign; a graph moved to another class;
  - a refit replaced by native; an edited refit configuration;
  - the singlet colour component dropped; a singlet on a closed triangle; an unconjugated Born; an SU(2) Gram;
  - one refit colour amplitude off by 1e−9;
  - disagreeing processes; a spin-dimension leak; a wrong top mass;
  - a doubled published HV or CDR radius;
  - a common V₂ offset in every fit. No refit gate sees this one; the public-anchor gate and the native bitwise gates refuse it.

  The unit tests use hand-built shifts to separate the measures: cancelling helicities, graphs and colours; Re and Im maxima from different variants; variant-inner above variant-outer. They also cover F1, F3 (a synthetic non-constant N(D)), F5, the anchor and common-mode blindness.

## Reproduction, costs and pins

From the repository root, with Python ≥ 3.11 (OUT is any new directory):

```sh
mixed_light_heavy_double_virtual/gg_hv_v2_holdout/regenerate.sh OUT                        # checker, manifest, tests (~20 s)
mixed_light_heavy_double_virtual/gg_hv_v2_holdout/regenerate.sh OUT --replay PATH/v2_holdout  # + public inputs, 3 runs, comparison (~5 min)
mixed_light_heavy_double_virtual/gg_hv_v2_holdout/regenerate.sh OUT --rebuild                 # + patch and build from da81c79 (~1 h cold)
python -B mixed_light_heavy_double_virtual/gg_hv_v2_holdout/verify_archive.py               # clean git-archive check with mutations
```

**Source.** The driver is [source/v2_holdout.rs](source/v2_holdout.rs), an example built against `da81c79` after [source/patch_source.py](source/patch_source.py). The patch adds a sampling-variant hook to `src/contraction/polynomial.rs`, and its default reproduces the native fit bit for bit. Both files are the producer's files byte for byte, so they keep the producer's "private diagnostic" labels and the F3 Cartesian formula. The fix lives in the checker's reading of that field, not in the pinned source.

**Inputs.** `prepare_native.py` regenerates the inputs from the authors' immutable [published measurements](https://github.com/Philipp-Alexander-Kreer/TTH/tree/13118efec74c5bfc81fba7c3df6194fea185f748/one_loop_amflow) and the tracked 500 GeV transport archive. They are bitwise equal to the producer's. The runs need the native Symbolica setup (`benchmarks/with-symbolica`).

**Evidence.** [extract_evidence.py](extract_evidence.py) filters the 9 MB of driver output into two plain-JSON files:
- [evidence.json](fixtures/evidence.json), 1.9 MB;
- [evidence-colour.json](fixtures/evidence-colour.json), 1.4 MB: the ordered colour amplitudes of every refit and one-ulp control.

They keep every number the checker uses. They drop the loop momenta of the off-training points and store repeated native projections once, by digest. No build tree, log, binary or raw run output is released.

**Costs.** [replay-times.json](fixtures/replay-times.json) records each item separately:

- **producer cold build:** 1 h 0 min 36 s, 4.35 GB peak RSS;
- **producer raw runs:** 33 s native, 208 s refits, 138 s controls, single-threaded, ≤ 74 MB RSS;
- **independent review:** 6.16 s;
- **this release's replay:** 28 s, 163 s and 119 s. Inputs were regenerated from public sources and the pinned producer binary (SHA-256 `9ad6d6b9…`) was re-run without rebuilding. The output is identical to the evidence in every non-timing field.
- **release checks:** 7.6 s for the checker (including 23 corruption rebuilds) and 9.5 s for the tests.

**Pins.** The [manifest](fixtures/manifest.json) pins:

- the producer receipt digest (`1d555e70…`, not in Git);
- the producer head `016a91a` and the source commit `da81c79`;
- the patched-file digests, the binary digest and the raw run-output digests;
- the HV and CDR releases (`2e1eae1`, `40f257e`);
- every upstream input (including the two 40f257e producer anchors), source and fixture.
