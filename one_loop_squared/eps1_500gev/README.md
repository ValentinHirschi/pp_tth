# One-loop square |M1|² at ε¹, archived 500 GeV event (`eps1_500gev`)

This package gives the first positive coefficient S[1] of the one-loop square, at the archived 500 GeV event of release [`500gev-positive`](../../ONE_LOOP_SQUARED.md). Here

S[n] = Σ_{i+j=n} ⟨M1_i|M1_j⟩,

summed over colour and the 16 HV helicities, with no average. Both channels (q q̄, gg) and both schemes (bare, renormalized) are given, with the full n_l split.

An independent physics review checked the result. It found the numerical values **VERIFIED**, the modelled errors **PASS WITH QUALIFICATIONS** and the reproducibility **PASS WITH PROVENANCE QUALIFICATIONS**. Its qualifications and how each was resolved are under [Review](#review).

A later independent [refinement](#independent-refinement-after-the-review) checked the remaining gg masters. After it, all 82 gg columns and all 33 q q̄ columns have independent ε³ checks, and 64 of the 69 distinct 3–5-line masters are in the tight tier. It found three shared gg boxes whose ε³ error the factor-5 model undercovers. Those cells are qualified separately, and the published values and errors are unchanged.

A later [light precision update](#light-loop-precision-n_l²) changed how the light-only n_l² cells are computed. The gg light loop is now the exact analytic projection C_gg(D)·B₀·J, as the q q̄ loop already was. The n_l² errors are an explicit numerical allowance, checked against an independent 80-digit study. gg n_l² moves by −8.29e−20 (bare) and −1.01e−19 (renormalized). This is a **targeted precision improvement, not an invalidation**: totals, pairs, helicity values and all total errors are unchanged.

It is **not** the Born–two-loop interference 2Re⟨M0|M2⟩ and not a complete double virtual. It is not a CDR result and adds no finite-amplitude coverage: M1 through ε² is the released one, and only the ε³ coefficient of M1 (needed for S[1]) is new. Everything in `500gev-positive` is unchanged:

- its S[n ≤ 0] and n_l² values,
- its `release_squared.py --check` with ε¹ still `incomplete`,
- the historical 1 TeV / 500 GeV modes of `replay_squared.py`.

```sh
python -B one_loop_squared/eps1_500gev/release_eps1.py            # S[1] table (≈ 15 s, NumPy only)
python -B one_loop_squared/eps1_500gev/release_eps1.py --check    # replay + all checks, exit 1 on failure, 2 on refusal
python -B one_loop_squared/eps1_500gev/release_eps1.py --out F.json   # full report: pairs, helicities, controls, timings
python -B one_loop_squared/eps1_500gev/release_eps1.py --fresh    # + re-integrate two masters from scratch (≈ 15 min on a loaded host)
python -B -m unittest discover -s one_loop_squared/eps1_500gev -p 'test_release_eps1.py' -v
python -B one_loop_squared/eps1_500gev/light_reference.py --print   # n_l² in 60-digit decimal, standard library only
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

Every ± is an **estimated** linear worst-case error, not a rigorous bound (see [Uncertainty](#uncertainty)).

| Channel | Scheme | S[1] total (n_l = 5) | ± total | n_l⁰ | n_l¹ | n_l² |
|---|---|---:|---:|---:|---:|---:|
| q q̄ | renormalized | −4.6680276571e−02 | 2.9e−09 | −5.8130930989e−02 ± 2.9e−09 | +2.4801319902e−03 ± 2.8e−11 | −3.8000221309e−05 ± 1.4e−19 |
| q q̄ | bare | −1.0172567349e−01 | 4.0e−09 | −1.2159208991e−01 ± 4.2e−09 | +4.2088989737e−03 ± 5.5e−11 | −4.7123137963e−05 ± 1.9e−19 |
| gg | renormalized | −2.9024082930e−01 | 3.9e−07 | −2.8691074845e−01 ± 3.8e−07 | −6.6228069641e−04 ± 1.4e−09 | −7.4709474615e−07 ± 1.2e−20 |
| gg | bare | −4.5015043987e−01 | 4.5e−07 | −4.4932751532e−01 ± 4.5e−07 | −1.6279150965e−04 ± 1.6e−11 | −3.5868027120e−07 ± 1.4e−21 |

**Flavour errors.** Each flavour error has two parts, listed in `flavour_error_components`:

- **Master cells (scalar-only).** The exact derivatives of that piece with respect to every master cell, with the same cell errors.
- **Light-loop evaluation and storage.** A 16-ulp binary64 allowance on every entry of the analytic light loop, propagated linearly.

The flavour errors are **not additive**: use the total's own error for the total.

- Both light loops are analytic and have **zero master sensitivity**. The q q̄ loop is the bubble ratio times the Born. The gg loop is C_gg(D)·B₀·J (since the light precision update). Their n_l² error is therefore the allowance alone, measured at 0.009–0.31 of it against 80 digits ([below](#light-loop-precision-n_l²)).
- n_l⁰ and n_l¹ change only in the last digits. The allowance adds ≤ 4.7e−17 to their errors, and dropping the old light-subset derivatives changes the master part by ≤ 2.7e−20.
- The n_l² values equal the published `500gev-positive` values (`nl2/1`) within its modelled errors. They also equal the public [`light_squared_double_virtual`](../../light_squared_double_virtual/README.md) S[1] to ≤ 1 ulp.
- The historical (11897a9) flavour error bars still agree with the review's independent reconstruction.

### Pair decomposition

Each entry counts both orderings, (i, 1−i) and (1−i, i), so it carries the factor 2. The three entries sum to S[1].

M₋₂ = rB holds to 6e−17, so 2Re⟨M₋₂|M₃⟩ = r Re V₃, with V₃ = 2Σ⟨B|M₃⟩. This is the only pair that needs M1 at ε³.

| Channel | Scheme | 2Re⟨M₋₂\|M₃⟩ = r Re V₃ | 2Re⟨M₋₁\|M₂⟩ | 2Re⟨M₀\|M₁⟩ |
|---|---|---:|---:|---:|
| q q̄ | renormalized | −3.123027e−03 | −1.211943e−02 | −3.143782e−02 |
| q q̄ | bare | −4.549011e−03 | −3.036486e−02 | −6.681180e−02 |
| gg | renormalized | −9.396473e−03 | −7.594210e−02 | −2.049023e−01 |
| gg | bare | −1.569415e−02 | −1.276566e−01 | −3.067997e−01 |

The review reconstructed all of these from scratch to ≤ 1.1e−15: the 4 totals, 12 flavour pieces, 12 pairs, V₃ and all 64 signed helicity values.

### Variants

- **Central: `independent_positive`.** The masters are assembled as follows:
  - ε⁻²…ε⁰ come from OneLOop, as released.
  - For all 69 distinct 3–5-line masters, ε¹, ε² and ε³ come from this campaign's direct physical-sheet Feynman-parameter integrations.
  - Tadpoles and bubbles use the exact table at ε¹…ε³ and the frozen campaign quadrature at ε⁴.
  - The weights are native IBP weights at depth 5.
- **Cross-check: `hybrid`.** It takes the released transported ε¹ and ε² with the same ε³ cells. It differs from the central value by:
  - gg: −6.4e−10 (bare) and −8.0e−10 (renormalized);
  - q q̄: +4.3e−12 and +2.7e−12.

  Its own estimated error is 3.0e−5 / 2.7e−5 (gg) and 7.4e−7 / 5.6e−7 (q q̄). That error is dominated by the conditional transport error at ε². The two variants share the OneLOop orders, the weights and the ε³ cells, so this comparison tests ε¹ and ε² only.

## Uncertainty

**Kind: estimated (empirical), not rigorous.** The published error is

δS[1] = Σ_cells (|∂S/∂Re I| + |∂S/∂Im I|) · δI.

It is a linear worst-case sum with the cells treated as uncorrelated. The cell errors δI are:

| Cells | δI | Nature |
|---|---|---|
| 3–5-line masters, ε¹ ε² ε³ | 5 × \|primary − secondary\| | Empirical spread of two representations (below) |
| Tadpole/bubble ε⁴ | 1e−10 · max(1, \|I\|) | The frozen table's actual error is ≤ 8.42e−11 ([below](#tadpolebubble-endpoint-correction)) |
| ε⁻²…ε⁰ | OneLOop error column | As released |
| Tadpole/bubble ε¹…ε³ | Exact-table error | As released |

The two representations of each master are:

| Master type | Primary | Secondary |
|---|---|---|
| Triangles | λ = 2 | λ = 4 |
| Boxes | Direct 3D | Dimension recurrence: triangle pinches + D = 6 − 2ε box |
| Pentagons | Recurrence with direct box pinches + λ = 2 D6 pentagon | Box recurrences + λ = 4 D6 pentagon |

### The factor 5 is empirical, and its margin at ε³ is thin

The factor was chosen after comparing the primary values with independent lower-order references: OneLOop at ε⁻²…ε⁰ and the released transport at ε¹ and ε². The largest realized/allowed ratios are 0.20, 0.21, 0.69, 0.83 and 0.49 at ε⁻²…ε². A factor of 2 fails, at 2.04.

The review evaluated all 23 triangles at ε³ with independent code that shares nothing with `secdec1l` (Cheng–Wu analytic + contour + Gauss–Legendre). In the worst case the ratio |primary − independent| / σ₅ grows with the order:

| ε⁰ | ε¹ | ε² | ε³ |
|---:|---:|---:|---:|
| 0.487 | 0.754 | 0.850 | **0.973** |

The worst columns are gg 20 / q q̄ 16; gg 17 / q q̄ 14 reach 0.936. 20 of the 23 triangles exceed the raw two-representation spread at ε³. This is a common-mode bias of the shared evaluator (its double-exponential cutoff), which the spread cannot see. At the review, **factor 5 still covered every checked master**, with less than 3% margin on the worst triangle. This triangle result stands as historical.

The [refinement](#independent-refinement-after-the-review) later resolved the 21 shared boxes gg 49–69 to 1e−13…1e−10. **It found three genuine ε³ exceedances of factor 5:**

| Box | \|primary − independent\| / σ₅ | Multiple of the raw spread |
|---|---:|---:|
| gg 60 | 2.218 | 11.1× |
| gg 49 | 1.777 | 8.9× |
| gg 54 | 1.168 | 5.8× |

Both representations are biased in the same direction (cos +0.988…+0.996). This is the same common-mode evaluator bias. Their component errors are qualified [below](#component-error-qualification-gg-49-54-60). The effect on S[1] is ≤ 1e−13.

### Common integrals and evaluator

Both representations use the same evaluator, the public `physical_box_pentagon/secdec1l.py` with its Laurent window extended to ε³ (`P_HI = 3`). They also share the value-free master definitions and the binary64 chart. Some sub-integrals are shared too:

- The box secondaries (dimension recurrence) use the triangle **primaries** as their pinches, so a triangle error enters both representations of a box.
- Each pentagon representation uses its own box values (primary: direct boxes; secondary: box recurrences). Two non-bank box pinches enter only as direct integrals, at λ = 2 (primary) and λ = 4 (secondary).

### gg 77, the D6 pentagon spread

The λ = 2 D6 integral of gg 77 (tag `c`, record `51f4e68ea285a065-d6-c`) is not converged internally: its `err_sum` is 0.289, against 0.029 for tag `d`. Its spread to tag `d` sets the gg 77 ε³ error, σ₅ = 7.1e−5. That cell carries **36%** of the gg ε³ master error and is the largest correlated raw-record driver. The review's coarse D = 8 check confirms gg 77 to < 3e−3 but does not tighten σ₅.

The refinement determined this D6 integral independently to 1.5e−9 at ε². At ε³, the full gg 77 primary is off by 1.46e−5 (0.21 σ₅) and the secondary by 5.9e−7. So σ₅ covers it. gg 77 accounts for about 97% of the coherent replacement shift (below).

### Correlations (diagnostic, from the review)

Shared integrals enter several masters with opposite signs. The main case is the gg 44 box pinch, which enters gg 44, 71 and 75. Its contributions cancel coherently:

| Channel | Cancellation factor (by ε order) |
|---|---|
| gg | 1,984–29,231 |
| q q̄ | 81–91 |

Propagating errors per raw integration record instead of per master cell gives the following, compared with the published error:

| | Published (uncorrelated) | Correlated raw-record L1 | Ratio |
|---|---:|---:|---:|
| gg renormalized / bare | 3.9e−07 / 4.5e−07 | 4.4e−08 / 4.8e−08 | 8.9× / 9.4× |
| q q̄ renormalized / bare | 2.9e−09 / 4.0e−09 | 3.5e−11 / 4.9e−11 | 80.5× / 80.4× |

The **published error stays the conservative uncorrelated sum**. The correlated values are a diagnostic, listed per channel in `results_eps1.json → error_diagnostics_from_review`.

### Error budget by master order

Renormalized; bare is similar.

| | ε¹ cells | ε² cells | ε³ cells | ε⁴ cells | ε⁻²…ε⁰ |
|---|---:|---:|---:|---:|---:|
| gg | 3.2e−07 | 6.1e−08 | 6.7e−09 | 3.1e−15 | 4.2e−13 |
| q q̄ | 2.4e−09 | 3.7e−10 | 6.7e−11 | 9.4e−16 | 9.4e−15 |

The new ε³ cells are not the dominant uncertainty. The largest single contributions are ε¹ cells:

- gg columns 71 and 44: 1.4e−7 and 1.3e−7;
- q q̄ columns 26 and 32: 1.1e−9 each.

### Not in the budget

- **Chart offset.** The numbers above are numerical errors at a fixed chart, the binary64 chart `BankPoint::from_point`. The binary64 and exact-decimal charts differ by ≤ 3.55e−16 relative per coordinate. Moving from one to the other is a shift of the evaluation point, not an integration error. It is not evaluated at ε³.
- **Roundoff.** Projection and numerator roundoff of the full-weight contraction (total, n_l⁰, n_l¹), ≈ 1e−12 relative, as in `500gev-positive`. The n_l² cells use no IBP weights. They carry the explicit light allowance instead.
- **Correlations.** See the diagnostic above.

### Tadpole/bubble endpoint correction

The campaign's `elementary.py` computed 1 − x = ½(1 − tanh y). In binary64 this underflows to 0 for y > 18.7, which drops the x → 1 endpoint of the log^n integrals. The review found this. The resulting errors are:

| | ε³ | ε⁴ | ε⁵ |
|---|---:|---:|---:|
| Frozen table vs independent values | 9.5e−12 | 8.42e−11 | 5.2e−10 |
| Corrected evaluator vs the review's independent values | 1.3e−14 | 1.4e−14 | 1.2e−14 |

ε⁵ is not used. The frozen ε⁴ error, up to 8.42e−11 (gg 2 / q q̄ 2), is above the table's stated model of 3.8e−11. The review notes that on gg 2, 3, 8 and 12 it also reaches the 1e−10 level. Measured per cell as a complex modulus against the review's independent values, it stays below the cell error 1e−10 · max(1, |I|) used in the budget: at most 0.84 of it, on gg 2 and q q̄ 2. Its effect on S[1] is ≤ 4.4e−16 (below).

The corrected evaluator (the default) computes x and 1 − x separately from exponentials.

**The published S[1] keeps the frozen inputs.** `--legacy-endpoint` reproduces the frozen table byte for byte. The corrected table moves S[1] by −1.5e−16 / −1.7e−16 (q q̄ bare / renormalized) and +2.8e−16 (gg). The review bounds this shift at ≤ 4.4e−16. `--check` requires the shift to stay ≤ 1e−14, and requires agreement with the review's values to 5e−14.

## Per-helicity sensitivity

`results_eps1.json → results/<channel/scheme>/helicity` gives, for each of the 16 helicities:

- the signed S_h[1];
- its own linear error δS_h, computed with the same cell errors;
- the error by master order;
- the three master cells with the largest |∂S_h/∂I| · δI.

The helicities sum to S[1] (checked to 1e−12). The q q̄ helicities with equal quark helicities vanish exactly, with zero error.

**Wrong-sheet test against matching errors.** Conjugating every ε³ cell (the wrong +i0 sheet) leaves the spin sum unchanged to ≤ 7e−16. The spin-summed square is blind to Im I⁽³⁾, as it was at ε². At helicity level the shift is divided by **that helicity's own error**:

| | \|shift\| / δS_h (all cells) | \|shift\| / δS_h^(ε³ cells) |
|---|---:|---:|
| gg bare (16) | 10.5 – 5,745 | 759 – 304,056 |
| gg renormalized (16) | 12.3 – 6,693 | 759 – 304,056 |
| q q̄ bare (8 nonvanishing) | 2,374 – 57,045 | 142,452 – 3,458,031 |
| q q̄ renormalized (8 nonvanishing) | 3,335 – 83,583 | 142,452 – 3,458,031 |

The campaign summary divided single-helicity shifts by the spin-summed error (56–4,350). That comparison is replaced by this one, which agrees with the review.

## Light-loop precision (n_l²)

This update is grounded in an independent 80-digit study of the n_l² cells (`fixtures/light_precision_digest.json`; study SHA-256 5e170dee…, pinned at 11897a9). The study verified all five of its evidence files and the 14 public inputs it pins. It found that the 11897a9 gg n_l² cells were degraded by binary64 cancellation in the light-subset weights. The error was 2.3e−13 / 1.4e−13 relative, which is 9,370× / 3,653× the master-only error printed next to them. **This was inside the documented ≈ 1e−12 projection-roundoff exclusion.** It is therefore a targeted precision improvement, not an invalidation of the 500 GeV result. `500gev-positive` was verified accurate and needs no erratum.

### What changed, at the source

`assemble_square.light_series` now evaluates the gg light loop analytically:

L_gg(ε) = LOOP·T_F·C_gg(D)·B₀(s; 0, 0)·J_h·(1, −1, 0), with C_gg(D) = 2(D−4)/[(D−2)(D−1)] = C_bub(D)·ε/(2(1−ε)²).

- **Colour basis:** (TᵃTᵇ, TᵇTᵃ, δ). The (1, −1, 0) vector is the commutator [Tᵃ, Tᵇ].
- **Profile:** the same bubble ratio r(ε) (`replay_squared.massless_bubble_ratio`) as q q̄, times ε/(2(1−ε)²).
- **Current:** J_h is the released light-quark current of `squared_amplitudes_500gev_positive.json` (`light_error_scale`), at the pinned kinematics, HV helicities, μ² = 1 GeV² and the S_ε normalization. The profile reproduces the released light amplitudes at every order to ≤ 3.5e−16 relative.
- **Convention (mode A):** M1 from the full native weights is held fixed and A = M1 − 5L. Then total = n_l⁰ + 5·n_l¹ + 25·n_l² holds identically. Only the n_l split moves; every total and its error is unchanged.
- **Historical route:** `--light-route subset` reproduces the 11897a9 contraction bit for bit (`results/<key>/light_precision/before_11897a9`). The light-subset weight fixtures are unchanged.

### Before, after and 80 digits

S[1] n_l² (GeV⁻²). All differences are taken at unrounded magnitude, using the exact binary value minus the 80-digit decimal.

| | 11897a9 (before) | Now (after) | 80-digit study (binary64 chart) | After − 80 digits | Allowance | Before − 80 digits |
|---|---:|---:|---:|---:|---:|---:|
| gg bare | −3.5868027120258334e−07 | −3.5868027120266625e−07 | −3.58680271202666668e−07 | +4.20e−22 | 1.35e−21 | +8.33e−20 |
| gg renormalized | −7.470947461538794e−07 | −7.470947461539806e−07 | −7.47094746153982220e−07 | +1.57e−21 | 1.24e−20 | +1.03e−19 |
| q q̄ bare | −4.712313796308856e−05 | unchanged | −4.71231379630885591e−05 | −1.63e−21 | 1.88e−19 | −1.63e−21 |
| q q̄ renormalized | −3.800022130894729e−05 | unchanged | −3.80002213089472954e−05 | +3.58e−21 | 1.40e−19 | +3.58e−21 |

- **Changes from 11897a9.**
  - gg bare: n_l² −8.290334971251465e−20; n_l⁰ −5.551115123125783e−17 and n_l¹ −1.4148838350935833e−17 (1 ulp each).
  - gg renormalized: n_l² −1.0122043719688889e−19; n_l⁰ +1.1102230246251565e−16 and n_l¹ −1.0950441942103595e−17.
  - Totals: 0.0 everywhere. q q̄: 0.0 everywhere.
  - The hybrid variant moves the same way (`hybrid_change`).
- **Errors.** The n_l² error was a master-only 8.9e−24 / 2.8e−23 (gg) and 0 (q q̄). It is now master 0 plus the allowance. The measured after − 80-digit difference is 0.31 / 0.13 (gg) and 0.009 / 0.026 (q q̄) of that allowance.
- **Where the residual comes from.** The 60-digit decimal reference `light_reference.py` uses the same binary64 inputs. Relative to it:
  - Binary64 evaluation error (after − reference): +1.24e−22 / +2.68e−22 (gg), +4.41e−21 / +8.44e−21 (q q̄).
  - Input storage of J_h and B_h (reference − 80 digits): +2.96e−22 / +1.30e−21 (gg), −6.04e−21 / −4.86e−21 (q q̄).
- **Chart (not budgeted).** The exact-decimal on-shell event minus the binary64 chart shifts n_l² by +9.0e−23 / +1.26e−22 (gg) and +1.18e−20 / +9.5e−21 (q q̄). This is a shift of the evaluation point, as for every other number here.
- **Adjacent references.**
  - The public `light_squared_double_virtual` S[1] (`gg_light.rs`) is equal for gg bare and q q̄ bare. It differs by 1 ulp for gg renormalized (−1.06e−22) and q q̄ renormalized (+6.8e−21).
  - The `500gev-positive` `nl2/1` cells differ by 1.6e−22 / 3.2e−22 (gg) and 2.0e−20 (q q̄), within their modelled errors of 2.7e−21 / 2.5e−20 / 3.8e−19 / 2.8e−19.
- **Mode B (A of 11897a9 held fixed, total recomputed).** In one summation order the total shifts by −5.55e−17 (gg bare) and 0.0 (gg renormalized), as the study found. Against the published total, which uses another summation order, the shift is −1.67e−16 and −5.55e−17. Both are ≤ 3 ulp of the total and ≤ 3.7e−10 of its error, so they are negligible.

The study quotes q q̄ differences of 8.5e−22 / 5.4e−21 and gg differences of 8.3328e−20 / 1.02820e−19. It subtracts the shortest decimal repr of the binary64 value; this README subtracts the exact binary value. The two differ by < ½ ulp.

### The historical subset route (diagnostic)

11897a9 contracted the 30-graph binary64 light-subset weights (`weights_gg_L5_subset.json.gz`) with the bubble master. In binary64 the projection cancels after the graphs are combined:

- **Spurious rows.** Analytically, the triangle vertex part cancels the vacuum-polarization bubble for every D, and only C_gg(D) = O(ε) times the commutator current survives. The weights at p = −1 and 0 should therefore vanish. Instead, terms of size abs_term_sum ≈ 1.9e4 and 6.2e4 cancel only to 3.4e−15 and 7.5e−14 (factors 5.6e18 and 8.2e17), and these spurious weights multiply the bubble's pole and finite part.
- **Symmetry leakage.** The same cancellation leaves Furry-theorem violation |w₀ + w₁| ≤ 1.7e−14, colour-singlet leakage |w₂| ≤ 2.6e−15 and nonzero entries in the 8 opposite-gluon-helicity states. All of these are identically zero in the analytic route (`light_precision.subset_row_audit`, checked against the study to 1e−9).

The exact additive decomposition of the old error, recomputed by `light_precision.py` and checked against the study to 4 ulp:

| | Spurious p = −1 | Spurious p = 0 | p = 1…5 weight roundoff | Analytic route's binary64 residual | Total (before − 80 digits) |
|---|---:|---:|---:|---:|---:|
| gg bare | −3.46e−20 | +1.41e−19 | −2.36e−20 | +4.2e−22 | +8.33e−20 |
| gg renormalized | −3.53e−20 | +1.77e−19 | −3.98e−20 | +1.6e−21 | +1.03e−19 |

How well each error scope described this:

| Error scope | gg bare | gg renormalized | Covers the actual error? |
|---|---:|---:|---|
| Published master-only (OneLOop error on B₀⁽⁰⁾ only) | 8.89e−24 | 2.81e−23 | No: **9,369× / 3,652×** too small |
| Post-cancellation u·\|w\| (study) | 9.5e−23 | 5.0e−22 | No: 879× / 206× |
| Pre-cancellation u·abs_term_sum (this package's definition) | 8.2e−17 | 2.1e−16 | Yes, at 0.0010 / 0.00049 |
| Pre-cancellation u·abs_term_sum (study: modulus / RMS) | 4.4e−17 / 8.4e−18 | 8.3e−17 / 1.3e−17 | Yes |

The pre-cancellation radius has its own limitation. abs_term_sum sums only the final accumulation and misses upstream IBP and numerator cancellation. For the p = 1…5 rows alone, the actual gg bare error is 1.74× the study's u·abs_term_sum. These radii are binary64 estimates, not bounds.

### Helicity versus spin-sum sensitivity, and controls

`light_precision.py` runs these controls, and `--check` compares each with the study:

| Control | Result | Study |
|---|---|---|
| Wrong bubble sheet (+i0), spin-summed n_l² | 0 within the allowance (all four) | 0.0 |
| Wrong sheet, gg bare n_l² per helicity | ≤ 6.6e−24 (blind: L factorizes) | 0.0 |
| Wrong sheet, gg renormalized n_l² per helicity | up to **3.464e−8** (h ↔ −h) | 3.464e−8 |
| Wrong sheet, n_l¹ spin sum (A fixed) | gg 1.420e−5 (8.7e5 / 1.0e4 σ), q q̄ 4.611e−4 (8.4e6 / 1.6e7 σ) | same |
| Orientation p_y → −p_y (a reflection: h → −h) | spin sum invariant; gg renormalized per helicity up to 3.464e−8 | 3.464e−8 |
| Light UV counterterm sign flipped | renormalized n_l² moves by 104.0% (gg) and 48.0% (q q̄); bare 0 | 1.0398 / 0.4802 |
| T_F = 1 instead of ½ | n_l² × 4 | × 4 |
| n_l = 4 weights instead of 5 (16 vs 25 on n_l²) | total shift 3.2e−6 / 6.7e−6 (gg: 7.1 / 17 σ), 4.2e−4 / 3.4e−4 (q q̄) | same |
| Scale μ = m_t, bare n_l² | gg 6.334427098531857e−08, q q̄ −6.91609241568317e−08; RG law to 6e−16 / 1.5e−13 | 6.334427098531858e−08, −6.916092415683172e−08 |

**Helicity sensitivity is not spin-sum sensitivity.** Bare n_l² is blind to the sheet both spin-summed and per helicity. Renormalized gg n_l² is blind only in the spin sum (the summed Born–light overlap is real), but it resolves the sheet per helicity. n_l¹ = 2Re⟨A|L⟩ resolves the sheet even in the spin sum. The per-helicity n_l² values (before, after, 80-digit, decimal reference, sheet and orientation shifts) are in `results/gg/*/light_precision/per_helicity_nl2`. Every one agrees with the study within the allowance.

### Review decisions

| Study finding | Decision |
|---|---|
| O1: gg n_l² printed with master-only errors 9e−24 / 3e−23, next to values off by 8.3e−20 / 1.0e−19 | **Corrected at the source** (the study's option 2): analytic gg loop, explicit allowance. The old cells and errors are kept as `before_11897a9` and in `historical_subset_route`. |
| O2: post-projection cancellation in the subset weights | The subset no longer enters any published value. Its decomposition is published and checked. The fixture is unchanged. |
| O3: q q̄ n_l² printed as ± 0 | Master part stays exactly 0. The 16-ulp allowance (1.9e−19 / 1.4e−19) is added. |
| Option 1 (qualification only) | Not taken alone. The values are corrected, and the qualification is kept in `error_scope` and here. |
| No erratum for `500gev-positive`, S[n ≤ 0], totals, n_l⁰, n_l¹ | Agreed: nothing there changes beyond 1 ulp, and `500gev-positive` is untouched. |

The study's internal radius is < 1e−75. It shares only the public inputs pinned at 11897a9 and no code. Its scripts stay private; their SHA-256 values are in the digest. The independent reference shipped here is `light_reference.py`: a standard-library decimal evaluation of the same formula from the same binary64 inputs, with its own π, ζ_k, series algebra and colour Grams.

## Coverage of the independent checks

At ε³ the review used independent code that does not use `secdec1l`. The first two rows are the state at the review. The refinement row is the state after it.

| | Columns checked | Tiers | ε³ value checked | ε³ error checked | Tight + medium (value / error) |
|---|---|---|---:|---:|---:|
| **gg** | **76 / 82** | 13 exact (1–2-line), 36 tight, 12 medium, 15 macro, **6 unchecked** | 96.98% | 99.34% | 59.9% / 31.4% |
| **q q̄** | **33 / 33** | 11 exact, 18 tight, 4 macro | 100% | 100% | 76.5% / 52.1% |
| **gg after the refinement** | **82 / 82** | 13 exact, **64 tight**, 0 medium, 5 macro, **0 unchecked** | 100% | 100% | 69.1% / 68.1% |

After the refinement, only the D6 parts of the five top pentagons gg 70, 71, 72, 74 and 75 remain at macro level.

- **Tight (precision level).** The independent precision resolves σ₅. This tier includes all 23 triangles and the 12 Cheng–Wu boxes gg 36–47.
- **Medium / macro (coarse).** These use finite-ε Cauchy-circle quadrature with self-convergence of 2e−6…5e−3 (9 near-threshold boxes, the 6 checked pentagons gg 70, 71, 72, 74, 75, 77). They confirm the value, sign and sheet and rule out an O(1e−3) bias, but they do not tighten σ₅.
  In a coarse check the σ₅ ratio is not meaningful. Examples: gg 54 differs by 2.7e−9 (8.0 σ₅) against an independent self-convergence of 4.2e−8; gg 68 differs by 1.0e−5 (4.8e4 σ₅) against 1.7e−5. All coarse box differences are within the independent self-convergence. For the pentagons gg 72, 74 and 77, the difference to the primary is 1.05–1.19× the independent self-convergence, all ≤ 2.5e−3. These checks therefore confirm the value and sheet at that level only.
- **Unchecked at the review.** These are now checked by the refinement. Six minor gg pentagons: gg 73, 76, 78, 79, 80, 81. Together their ε³ error sensitivity is **4.42e−11**: 0.66% of the gg ε³ error and 0.011% of the gg S[1] error.
- **Per order.**
  - ε⁻²…ε²: every 3–5-line master is compared with OneLOop and the released transport (the calibration above).
  - ε³: as in the table.
  - ε⁴: 13/13 gg and 11/11 q q̄ 1–2-line columns are checked exactly.
- **Simultaneous replacement.** Replacing all 35 tightly verified masters (with pentagon pinch propagation) and the exact ε⁴ cells at once shifts S[1] by −2.3e−11 (gg renormalized, −6e−5 σ) and +2.7e−12 (q q̄ renormalized, +1e−3 σ).

## Scope of the ε³ tests: independent vs shared

| Test | What is independent | What is shared with the central value | Result |
|---|---|---|---|
| **Review, zero-secdec1l (tight)** | Code, method (Cheng–Wu, dimension shift, Gauss–Legendre, Cauchy DFT) | Definitions, chart | ≤ 0.973 σ₅ on every triangle; ≤ 0.22 σ₅ on gg 36–47 |
| **Review, zero-secdec1l (medium / macro)** | Code, method | Definitions, chart | Value, sign and sheet confirmed; coarser than σ₅ |
| Two representations per master | Integration route: deformation λ, direct vs dimension recurrence, D6 integrals | Evaluator code, definitions, chart, triangle and non-bank pinches | Secondary ε³ everywhere moves S[1] by ≤ 1.2e−3 σ |
| Lower-order calibration (OneLOop ε⁻²…ε⁰, transport ε¹ ε²) | Reference codes | The evaluator being calibrated; does not reach ε³ | max ratio 0.83 at factor 5 |
| Tadpole/bubble ε⁴ | Own 1D quadrature; review: exact closed form + Gauss–Legendre | Definitions | Corrected values agree with the review to 1.4e−14 |
| Wrong sheet, per helicity | — (internal sensitivity) | Everything | ≥ 10.5 δS_h at every nonvanishing helicity |
| Wrong parent / index (swap ε³ of gg 70↔71, gg 41↔44, q q̄ 31↔32; +10⁻³ on gg 70, q q̄ 31) | — (internal sensitivity) | Everything | 40–9,640 σ; zero in the other channel |
| μ law (bare S[1] at μ = m_t vs Σ(2L)ᵏ/k! S[1−k]) | Independent of the master values | Weights, projector | 5e−12 relative |
| Decomposition S[1] = known(M₋₁…M₂) + r Re V₃ | Algebraic | Everything | residual ≤ 1.1e−16 |
| **Refinement, zero-secdec1l** (pre-frozen before comparison) | Code, method (recursive dimension shift to D = 14/16, exact rational recurrences, polynomial deformation, Gauss–Legendre) | Definitions, chart, weights, OneLOop; the review's triangle pinches | 7 target pentagons at 0.20–0.30 σ₅; 18 of 21 shared boxes ≤ 0.535 σ₅; gg 60, 49, 54 at 2.218, 1.777, 1.168 σ₅ (qualified) |
| Same-event fresh integrations (`--fresh`, and 3 pre-edit records) | New processes from scratch | Same evaluator, settings and definitions | Bit-identical to the stored records |

## Shared inputs

The following inputs are shared with the release and are not re-derived here:

- the native IBP weights and numerators (`pp_tth` 806e96a; `src/` is unchanged at this commit);
- the OneLOop ε⁻²…ε⁰ bank;
- the released tadpole/bubble ε¹…ε³ table;
- the colour Grams;
- the UV counterterm formula.

The review checked them for internal consistency:

- exact μ scaling with the renormalization-group law;
- the spurious ε⁻³ term vanishing;
- the light-subset closed form;
- the colour Gram Fierz identities;
- reproduction of the release fixtures.

## Checks run by `--check`

- **Integrity.** Every fixture and every tracked public input is pinned by SHA-256 in `fixtures/manifest.json`. The decompressed weights and all 167 integration records are pinned to their original private bytes.
- **Record identity.** `records_check.py` requires each integration record to integrate the integral it is filed under. A mismatch is refused (exit 2). The check uses the record's own content, not the driver hash:
  - the stored masses and invariants canonicalize to the master key in the label;
  - D0, N and the recurrence vector (b, B) match the definitions;
  - P_HI = 3, and the evaluator and definitions hashes are the expected ones.

  All 167 records pass.
- **Intermediates.**
  - The definitions and the two-representation master table are recomputed from the raw records and must equal the frozen ones.
  - The legacy tadpole/bubble table must equal the frozen one.
  - The corrected table must agree with the review to 5e−14 and with the frozen one within the documented endpoint error.
- **Hybrid reproduction.** The hybrid variant uses the released masters through ε² and must reproduce:
  - every released M1 cell at ε⁻²…ε² to 1e−12 of the amplitude scale (largest 4.5e−13), and the light loop to 1e−11 (largest 1.2e−13);
  - the spurious ε⁻³ term as 0;
  - all 86 complete released S[n ≤ 0] and n_l² pins to 1e−12 of their scale.
- **Central variant.** It must reproduce:
  - M1 at ε⁻²…ε⁰;
  - the released S[n ≤ 0] within the released error. Its ε¹ and ε² masters differ by design.
- **Physics checks.**
  - The flavour closure holds.
  - The decomposition identity holds.
  - Im S[1] = 0.
  - M₋₂ = rB.
  - The pairs sum to S[1], and 2Re⟨M₋₂|M₃⟩ = r Re V₃.
  - The helicities sum to S[1].
  - Every nonvanishing value has a positive finite error.
  - Every nonvanishing helicity resolves the sheet.
  - The 16 controls and the μ law are within their bounds.
- **Frozen campaign.** S[1], the pairs and the helicities must equal the frozen campaign values to 1e−13, and the errors to 1e−9.
- **Review.** The values must agree with the review's independent reconstruction to 4e−15. The errors, flavour error bars and per-helicity wrong-sheet ranges must agree with the review's. The corrected tadpole/bubble shift must stay ≤ 1e−14.
- **Refinement.** The refinement milestone is pinned (0bb44312…). `qualify_components.py` does the following:
  - recomputes every gg 49–69 ε³ residual from the frozen primaries and the pre-frozen independent values;
  - requires that exactly gg 49, 54 and 60 exceed σ₅, with the ratios equal to the refinement's to 1e−6;
  - requires the qualified errors to add ≤ 1e−12 and the three-cell substitution to shift S[1] by ≤ 1e−12.

  The coherent replacement must be consistent with the published value, and the two central values must agree to 8 significant digits.
- **Light precision.** The light-precision digest is pinned (ad6fd648…; study 5e170dee…), or the run is refused (exit 2). `light_reference.py` and `light_precision.py` then require:
  - the analytic gg profile to reproduce the released light amplitudes (≤ 3.5e−16);
  - `--light-route subset` to reproduce the 11897a9 cells bit for bit, totals unchanged, flavour closure;
  - every n_l² cell (spin-summed and per helicity) within its allowance of the 80-digit study, and the 60-digit decimal reference within the allowance of both;
  - the subset row audit, additive decomposition, master-only and radius ratios, Mode B shift, sheet, orientation, UV-sign, T_F, n_l = 4 and μ = m_t controls equal to the study's (1e−9, or a few ulp for differences);
  - in the signed results: positive error components that add up, master n_l² error 0, allowance ≤ 1e−13 of |n_l²| and |n_l² − 80 digits| ≤ allowance.
- **Signed results.** Equality (1e−12) with the tracked `results_eps1.json`.

The tests corrupt copies of the inputs and require a refusal (exit 2) or a failure (exit 1):

| Corruption | Outcome |
|---|---|
| A flipped byte (hash) | Refused (exit 2) |
| A missing tadpole/bubble ε⁴ cell | Refused (exit 2) |
| A pentagon record refiled under another master's key (wrong parent) | Refused (exit 2) |
| The sign of ε³ in one box integration, with its hash recomputed | Fails (exit 1) |
| Light-subset weights × 1.01 (flavour; now caught by the historical-route and subset-decomposition checks) | Fails (exit 1) |
| A square at μ² = m_t² (scale) | Fails (exit 1) |
| Exchanged bare/renormalized results (scheme) | Fails (exit 1) |
| Sign, flavour, scheme, scale and top-scheme tags, or zero, missing, shrunk or NaN errors in the results document | Fails (exit 1) |
| The 11897a9 gg n_l² cell restored in the results document, or its light allowance shrunk | Fails (exit 1, "80-digit" / allowance) |
| A flipped byte in the light-precision digest (pin) | Refused (exit 2) |
| One 80-digit study value in the digest moved by 3e−20 (manifest check off) | Fails (exit 1, "80-digit") |

## Costs and replay scopes

The campaign ran on the shared login node itphlies (384 cores, load 342–532, nice 10, single-threaded workers). The kinds of work are kept separate below.

| Scope | Measured | How it was measured |
|---|---|---|
| **Cached contraction**: masters from the stored integrations, stored weights, 18 assemblies, controls | campaign 7.8 s; review sandbox 11.8 s; this package 15.9 s (13.7 s before the light precision update) | Wall clock of each replay. The review sandbox ran defs, elementary, collect `--safety 5`, controls and summarize from the frozen campaign, with no integration and no native code, and found 0 ULP S[1] difference. This package's replay also runs records_check, helicity and the corrected-table variant, and now `light_reference.py` (1.3–1.8 s), `light_precision.py` (≈ 1 s, including two subset-route assemblies) and the second flavour-error route in `helicity.py` (+0.8 s). |
| **Same-event fresh spot check**: gg 20 triangle and gg 38 box re-integrated from scratch (`--fresh`) | Clean `git archive` of 825db5d: triangle 11.3 s wall / 7.8 CPU-s, box 835 s wall / 751 CPU-s, total 848 s | Per-record wall/CPU on a host at load ≈ 520. Both are bit-identical to the stored records. It was repeated from a clean `git archive` of a78eda7, which uses the start-time driver hash: triangle 6.4 s, box 782 s wall / 757 CPU-s, again bit-identical. This does not change the published values. |
| Pre-edit records re-integrated (gg 1658263a…, 3a59fc01…, 618b04cc…) | 765–791 s wall / 732–760 CPU-s each, 3 workers | Bit-identical (Laurent coefficients and evaluation counts) to the stored records stamped with the pre-edit driver hash |
| **Complete fresh integration** at this event | **167 runs, 30,147.1 CPU-s**, 1.43e10 integrand evaluations; of these **155 runs (29,442.6 CPU-s) enter the result** and 12 superseded λ = 2 D6 pentagon runs (tag `a`, 704.5 CPU-s) do not | Sum of per-process CPU time recorded in each integration record |
| Same, end-to-end wall | **1,861 s** (10:52:02 → 11:23:03 UTC), ≤ 46 concurrent workers | **Reconstructed** from the job start/end log `logs/pids.txt` (`fixtures/campaign_timing.json`, 1 s resolution). The private campaign README states 36 workers. |
| Individual integration wall times | triangles 2–26 s; boxes direct 111–1,132 s; non-bank box pinches 481–774 s; D6 boxes 10–48 s; D6 pentagons 39–622 s | Per-record wall times |
| **Native weights**: exporter cold build | campaign **1,413 s** wall (private crate, -j6); this package's clean `git archive` build of the example 2,088 s wall (-j4, load ≈ 560) | Build logs. A warm rebuild took 16 s. |
| Full weights export (both channels, depth 5) | campaign **29 s** (gg reduction 23.7 s, q q̄ 1.4 s); this package's clean regeneration 35.6 s | Export logs. The regenerated files equal all four fixtures in every key except `seconds`. |
| Light-subset export (30 gg / 10 q q̄ graphs) | campaign **≈ 4 s**; regeneration 4.4 s | The campaign figure is **reconstructed** from output-file timestamps (no wall time was logged); the regeneration figure is logged. |
| **New kinematic point** | **not measured** | Estimate: lower-order inputs (a new OneLOop bank or transport at ε⁻²…ε²) plus ≈ 8 CPU-h of integrations |

## Regeneration

1. **Weights.** `one_loop_squared/eps1_500gev/regen_weights.sh OUT_DIR` builds `examples/one_loop_squared_eps1_weights.rs` (a regular cargo example of this crate, with the same 429-package lock graph as the campaign exporter) and runs it through `benchmarks/with-symbolica` with one thread. It compares all four weight files with the fixtures, key by key except the measured `seconds`.
2. **Integrations.**
   - Run `EPS1_WORKDIR=W python -B defs.py`.
   - Run `launch.sh jobs-N.txt P` for N = 1…4; the campaign used P = 24, 10, 12, 2. That is about 8.4 CPU-h; use few workers on a shared host.
   - Run `python -B collect.py --safety 5`.
3. **Fixtures.**
   - `archive_eps1.py CAMPAIGN_DIR` rebuilds the campaign fixtures after checking all 18 frozen pins.
   - `digest_review.py REVIEW_MILESTONE REVIEW_DIR` copies the review milestone (verbatim) and its tables after checking all of its evidence pins.

The Python modules are the campaign scripts with only their path roots changed (`paths.py`), plus the corrections listed under [Review](#review). The private-source SHA-256 values are in `fixtures/origin.json`.

### Provenance note: driver edit during the run

The campaign driver `eval3.py` was edited in place at 10:54:51.51 UTC, 2 min 49 s after the first job list started. The pre-edit source (2975b99d…) was **not archived**.

The campaign driver hashed itself when each record was **written**. As a result, of the 167 production processes:

- **27 started before the edit.** All are direct λ = 2 boxes (tag `a`).
- 3 of them finished before the edit and carry the old hash.
- 24 finished afterwards and carry the post-edit hash (d0ffad86…), although they ran the pre-edit code.

Evidence that the 27 records are sound:

- The kernel and definitions were preserved: one evaluator hash (02a26f60…, the public `secdec1l.py`, unchanged since 10:48:48 UTC) and one definitions hash across all records.
- `records_check.py` verifies every record's integral identity, and the review verified it independently for all 170 records (including the 3 smoke records).
- All 27 agree with OneLOop (≤ 2.4e−9) and the transport (≤ 1.6e−8).
- **27/27** are checked at ε³ by the review's independent code: 11 tight, 9 medium, 7 macro, including all 8 pre-edit q q̄ boxes.
- Four of them are reproduced **bit for bit** by the shipped driver: the 3 records with the old hash and the gg 38 box.

The shipped `eval3.py` now records the driver hash at process start. If the file changes while the process runs, it also stores the write-time hash. Historical records are kept unchanged.

## Not claimed

- No complete two-loop interference and no full double virtual: 2Re⟨M0|M2⟩ is not part of this package.
- No CDR, FDH or IR-subtracted value; HV only.
- No new finite-amplitude coverage: M1 through ε² is the released one.
- No other event, energy or scale besides the μ = m_t control. The authors' 1 TeV event is a separate study.
- No rigorous error bound.
- The empirical factor 5 does not cover every cell. Its ε³ margin is < 3% on the worst triangle, and it undercovers the shared boxes gg 60, 49 and 54 (2.218, 1.777, 1.168 σ₅). Those three are qualified separately.
- No eight-digit guarantee. The native and substituted central values agree through 8 significant digits, but the published conservative error supports 6–7.
- The B2 coherent radius of 8.9e−10 applies to the independently substituted inputs. It is not the error of the published values.
- The D6 parts of the five top gg pentagons are checked only at macro level and do not tighten σ₅.
- The chart offset, correlations and ≈ 1e−12 projection/numerator roundoff are not in the budget.
- The n_l² light allowance (16 ulp per entry of L) is a binary64 estimate, not a certified bound. It is 3–110× the measured difference from the 80-digit study.
- No change to `500gev-positive`, S[n ≤ 0], the totals or their errors. The light update moves only the n_l split, by ≤ 1.1e−16 (n_l⁰), 1.4e−17 (n_l¹) and 1.0e−19 (n_l²).
- The 80-digit study's code is private. Only its digest and the portable decimal reference `light_reference.py` ship here.

## Files

| Path | Role |
|---|---|
| `release_eps1.py` | Entry point: materialize, replay, checks, signed results, `--fresh` |
| `results_eps1.json` | Signed results with tags, error scope, flavour errors, pairs, per-helicity values and sensitivities, review digest, costs and provenance, controls |
| `defs.py`, `elementary.py`, `eval3.py`, `collect.py`, `square.py`, `assemble_square.py`, `controls.py`, `summarize.py` | Campaign pipeline, with path roots changed and the review corrections |
| `helicity.py` | Per-helicity errors, largest cells, wrong-sheet test against matching errors, separate flavour errors (new; master-only of the exact route, and the historical subset route) |
| `light_reference.py` | Portable 60-digit decimal reference of the n_l² cells (standard library only; `--print`) (new) |
| `light_precision.py` | Light precision update: before/after, allowance, 80-digit comparison, historical subset diagnostic, controls (new) |
| `records_check.py` | Record identity check, independent of the driver hash (new) |
| `qualify_components.py` | Component-error qualification of gg 49–69 at ε³ from the refinement (new) |
| `paths.py` | Repository root and work directory (`EPS1_WORKDIR`) |
| `regen_weights.sh` | Native weights build, export and comparison |
| `launch.sh`, `jobs-1..4.txt` | Integration job lists as run |
| `archive_eps1.py`, `digest_review.py` | Maintainer: campaign → fixtures; review, refinement and light study → fixtures (`--refinement`, `--light-precision`) |
| `test_release_eps1.py` | Replay, corruption/refusal and clean `git archive` tests |
| `fixtures/weights_*_L5.json.gz` | Native depth-5 weights (both channels) |
| `fixtures/weights_*_L5_subset.json.gz` | Closed-light-quark subset |
| `fixtures/light_graphs.json` | Subset definition (= `light_loop_graphs` of the full export) |
| `fixtures/raw_integrations.json.gz` | 167 integration records, original bytes and SHA-256 |
| `fixtures/{definitions,elementary,masters_eps3,controls,campaign_summary}.json` | Frozen intermediates and results |
| `fixtures/campaign_timing.json` | Job log and build/export log lines |
| `fixtures/review_milestone.json`, `fixtures/review_tables.json` | Independent review: verbatim milestone (SHA-256 0c1c322e…), independent tadpole/bubble values, correlation tables |
| `fixtures/refinement_milestone.json`, `fixtures/refinement_boxes.json` | Independent refinement: verbatim milestone (SHA-256 0bb44312…), pre-frozen ε³ values of gg 49–69 and the ultrafine re-verification of gg 49, 54, 60 |
| `fixtures/light_precision_digest.json` | Independent 80-digit light study: sanitized digest of its milestone (SHA-256 5e170dee…) and evidence |
| `fixtures/origin.json`, `fixtures/manifest.json` | Frozen pins, private-source hashes, file manifest |
| `../../examples/one_loop_squared_eps1_weights.rs` | Native weight exporter |

## Review

The review is an independent physics review, delivered on 2026-12-09 (`fixtures/review_milestone.json`). It reconstructed every value from scratch and evaluated the masters with code that shares nothing with `secdec1l`. It used 155 s wall and 136 CPU-s, single-threaded.

The 500 GeV evidence is the review's: the zero-secdec1l triangles, boxes, pentagons and exact tadpoles/bubbles; the coverage tiers; the correlation analysis; and the driver audit.

Verdicts:

| Area | Verdict |
|---|---|
| Numerical values | **VERIFIED**: all four totals, 12 flavour pieces, 12 pairs, V₃ and 64 helicity values to ≤ 1.1e−15; lower orders to ≤ 5.4e−16 |
| Modelled errors | **PASS WITH QUALIFICATIONS**: conservative for the spin sums (8.9–9.4× gg, ≈ 80× q q̄ against correlated propagation); six qualifications |
| Reproducibility | **PASS WITH PROVENANCE QUALIFICATIONS**: 0 ULP replay; driver edit mid-run |

How each material objection was resolved:

| Review objection | Resolution |
|---|---|
| Mid-run `eval3.py` edit; 24 records stamped with the post-edit hash at write time; pre-edit source not archived | **Documented** above (27 / 3 / 24, kernel and definitions preserved, 27/27 independently checked). **Fixed**: `eval3.py` hashes at process start and records a differing write-time hash. **Added**: `records_check.py` in `--check`, and 4 pre-edit records reproduced bit for bit. |
| Safety factor 5 has < 3% margin at ε³ (gg 20 / q q̄ 16 at 0.973 σ₅); 20/23 triangles exceed the raw spread | **Kept empirical**, not raised or relabelled. The margin and the common-mode cause are stated in [Uncertainty](#the-factor-5-is-empirical-and-its-margin-at-ε³-is-thin) and in `error_scope.calibration`. |
| Wrong-sheet shift divided by the spin-summed σ | **Fixed**: the per-helicity shift is divided by that helicity's own error, for all cells and for ε³ cells only, matching the review's ranges (checked). |
| gg 77 D6 integral unconverged (err_sum 0.289, 36% of gg ε³ error); gg 44 shared-pinch correlations make the errors 8.9× / 80× conservative | **Published**: `gg77_pentagon_d6`, the correlated raw-record diagnostic and the cancellation factors, next to the unchanged conservative errors. |
| `elementary.py` tanh endpoint underflow (8.42e−11 at ε⁴); separate flavour error bars; nondeterministic `summary.json` key order; 155 used vs 167 run records | **Fixed**: the corrected endpoint is the default, agrees with the review to 1.4e−14, and the frozen inputs are kept, with an S[1] shift ≤ 2.8e−16 (review bound 4.4e−16). **Added**: flavour error bars (equal to the review's). **Fixed**: `summarize.py` sorts the timing keys. **Documented**: costs as 167 runs / 30,147.1 CPU-s vs 155 used / 29,442.6 CPU-s. |

**Reviewed limits.**

- Six minor gg pentagons were unchecked at ε³ (4.42e−11). They are now checked by the refinement at 0.20–0.30 σ₅.
- The medium/macro checks are coarser than σ₅. After the refinement, only the D6 parts of gg 70, 71, 72, 74 and 75 remain at macro level.
- There is no fresh kinematic point.
- The chart offset is unbudgeted.
- The native weights and the OneLOop orders are shared upstream inputs.

The release does not wait for the authors' 1 TeV study.

## Independent refinement (after the review)

This is a follow-up delivered on 2026-12-09 (`fixtures/refinement_milestone.json`, SHA-256 0bb44312…). It used independent code with no `secdec1l`, no double-exponential cutoff and no sector decomposition. The method is a recursive dimension shift to D = 14 (boxes) or 16 (pentagons), with exact rational Cayley–Menger recurrences, an exact polynomial contour deformation and plain Gauss–Legendre quadrature. It integrated:

- the D6 parts of the seven gg pentagons 77, 73, 76, 78, 79, 80 and 81;
- the 21 shared boxes gg 49–69.

The run took 61 s wall and 60 CPU-s, single-threaded. No production integration was rerun and no new review was commissioned. **The published values and errors are unchanged.** The native campaign result with its original conservative error remains the public standard. Everything below is in `results_eps1.json → refinement`.

### Component-error qualification (gg 49, 54, 60)

The archived five-spread model undercovers three shared boxes at ε³. For each of them, the qualified cell error is the independent residual plus its radius. The radius is the sum of:

- |ultrafine − pre-frozen|;
- the triangle-pinch self difference;
- |C − B| of the D6 part.

| Box | σ₅ (published) | Residual \|primary − independent\| | Residual / σ₅ | Radius | Qualified error |
|---|---:|---:|---:|---:|---:|
| gg 49 | 2.09e−10 | 3.71e−10 | 1.777 | 7.2e−13 | 3.71e−10 |
| gg 54 | 3.38e−10 | 3.95e−10 | 1.168 | 5.6e−13 | 3.96e−10 |
| gg 60 | 9.12e−11 | 2.02e−10 | 2.218 | 9.7e−13 | 2.03e−10 |

The other 18 boxes reach at most 0.535 σ₅.

Effect on S[1]:

- **Errors.** Propagating the qualified errors adds **4.1e−14** to the gg S[1] errors (bare and renormalized), all of it in n_l⁰. The published errors are 3.9e−7 and 4.5e−7.
- **Values.** Substituting the three independent values shifts S[1] by **+8.7e−14**.

`--check` reproduces this from the tracked fixtures with `qualify_components.py`.

### Coherent replacement (gg)

The refinement replaced the following inputs simultaneously, propagating the boxes into all 12 pentagons:

- the exact ε⁴ cells;
- the 23 triangles and all 34 boxes;
- the seven pentagon D6 parts.

| | Published | With independent inputs | Shift | Shift / published error |
|---|---:|---:|---:|---:|
| gg renormalized | −0.290240829302 | −0.290240830599 | −1.297e−9 | −0.0033 |
| gg bare | −0.450150439870 | −0.450150441016 | −1.145e−9 | −0.0025 |

gg 77 accounts for about 97% of the shift. The six minor pentagons together contribute −6.4e−12 (renormalized) and −9.5e−13 (bare). n_l² does not change.

The two central values agree through eight significant digits: −0.29024083 and −0.45015044. **This is an observed agreement, not an eight-digit guarantee.** The published conservative error supports 6–7 digits.

**Conditional coherent radius (B2).** After substitution, the correlated raw-record L1 radius is 8.865e−10 (gg renormalized) and 9.960e−10 (gg bare). It applies to the independently substituted gg inputs only. It is not the error of the published native values and does not replace it.

### Disclosures

- **Shared inputs.** The refinement shares the following with the central value:
  - the native IBP weights and numerators;
  - OneLOop ε⁻²…ε⁰;
  - the archived binary64 chart and the master definitions;
  - the review's independent triangle pinches.
- **Precision varies between masters.** The independent ε³ precision is:
  - pentagons: 1.4e−8…3.5e−8;
  - the blind pre-frozen error model of the boxes: 1.3e−9…6.4e−8, which does not resolve σ₅ for gg 49, 54 and 60;
  - the ultrafine re-verification of those three: ≤ 1e−12.
- **Partial pre-exposure.**
  - **Before pre-freezing:** the refinement had read the review milestone (candidate values, errors and the residual tables of the target pentagons). It had also run one geometry/pinch inspection that printed candidate ε³ values and σ₅ of the seven pentagons.
  - **Blind runs:** the production scripts never opened `masters_eps3.json` or the raw records. Their outputs were hash-frozen before the comparison.
  - **After unblinding:** the ultrafine re-verification of gg 49, 54 and 60 was run after the comparison.
- **Remaining limits.**
  - No new kinematic point was evaluated, and the chart offset is still unbudgeted.
  - The D6 parts of the five top pentagons, and the two non-bank boxes, were not re-integrated. They are now the leading coherent residual drivers.

Reproduction:

- **Public:** `release_eps1.py --check`, which runs the component qualification above.
- **Private evidence:** the step scripts listed in the milestone under `reproducible_commands`.
