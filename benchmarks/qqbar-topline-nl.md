# q q̄ → t t̄ H at two loops: the C_F T_F n_l top-line class

At the archived 500 GeV and 750 GeV events, this release gives the signed real and imaginary parts of 2⟨B|M₂⟩ for the gauge-invariant **C_F T_F n_l top-line class**. A massless-quark bubble dresses a gluon with both ends on the open top line. The class contains the C_F part of eight graphs, their two-loop on-shell top counterterms and the light-flavour MS-bar coupling counterterm. Two independent numerical integrations cover every graph. The tables give the bare coefficient, the UV-renormalised Laurent series and the finite hard coefficient at μ = m_t and 1 GeV. Each class coefficient has a separate empirical uncertainty for its real and imaginary parts.

- Class values, uncertainty budgets, per-graph fragments, pole tests and timings. [Release data](qqbar-topline-nl.json)
- The driver, two numerical integration engines and analytic checks. [Source](qqbar_topline_nl/)
- Eight graph records frozen from the native inventory. [Graph records](qqbar-topline-nl-graphs.jsonl)
- Independent numerical review and tests for each publication correction. [Review receipt](qqbar_topline_nl/REVIEW.md)

## Results

Class totals, signed real and imaginary parts in GeV⁻², with the per-component uncertainty δ (defined under Precision). Only these class sums are gauge invariant.

| event | quantity | Re | δ Re | Im | δ Im |
|---|---|---:|---:|---:|---:|
| 500 GeV (archive_index 0) | bare ε⁰ (raw, μ² = 1 GeV²) | -4.7894689425e-06 | 7.7e-11 | +1.4971316180e-04 | 2.1e-10 |
| 500 GeV (archive_index 0) | hard ε⁰ (minimal Becher–Neubert), μ = m_t | -2.8828426539e-05 | 2.8e-10 | +2.1124772608e-05 | 2.3e-10 |
| 500 GeV (archive_index 0) | hard ε⁰ (minimal Becher–Neubert), μ = 1 GeV | +3.4634017561e-05 | 1.4e-11 | +5.2556729906e-05 | 6.7e-11 |
| 750 GeV (archive_index 3) | bare ε⁰ (raw, μ² = 1 GeV²) | -1.1740053876e-05 | 6.2e-11 | +1.6285325130e-05 | 1.4e-10 |
| 750 GeV (archive_index 3) | hard ε⁰ (minimal Becher–Neubert), μ = m_t | -1.0067888776e-07 | 1.8e-12 | +9.7042913555e-08 | 8.1e-11 |
| 750 GeV (archive_index 3) | hard ε⁰ (minimal Becher–Neubert), μ = 1 GeV | +2.4039170958e-07 | 2.8e-11 | +6.3180931487e-06 | 5.6e-11 |

The largest absolute difference between the two routes across these six finite entries is 1.80×10⁻¹¹ GeV⁻² at 500 GeV and 8.88×10⁻¹³ GeV⁻² at 750 GeV. The deformation variant of the radial box D132 sets the empirical uncertainties. The JSON records the independent projective central values in `class_projective` and the signed real and imaginary differences from the radial central values in `deviations.route_P_minus_R`.

The negative powers in the UV-renormalised series are infrared poles **before** Becher–Neubert subtraction. The subtracted hard coefficient is finite. Its ε⁰ value equals the UV-renormalised ε⁰ in this colour and topology projection under the conditions described below.

### 500 GeV (archive_index 0), √s = 500.0 GeV, Born ⟨B|B⟩ = 1.5537364205145282e-03 GeV⁻²

| quantity | order | Re | δ Re | Im | δ Im |
|---|---|---:|---:|---:|---:|
| bare (raw, μ² = 1 GeV²) | ε^-3 | +1.2296217275e-22 | 2.4e-21 | +2.3614275760e-23 | 9.1e-22 |
| bare (raw, μ² = 1 GeV²) | ε^-2 | -5.3304954319e-07 | 9.4e-16 | +1.2344286668e-06 | 8.9e-16 |
| bare (raw, μ² = 1 GeV²) | ε^-1 | +3.4038241998e-06 | 2.9e-11 | -1.9258135672e-05 | 2.9e-11 |
| bare (raw, μ² = 1 GeV²) | ε^0 | -4.7894689425e-06 | 7.7e-11 | +1.4971316180e-04 | 2.1e-10 |
| UV-renormalised, μ = m_t | ε^-3 | +8.4658476466e-22 | 5.6e-21 | +1.2983910082e-23 | 2.5e-21 |
| UV-renormalised, μ = m_t | ε^-2 | +3.0825940905e-09 | 9.4e-16 | -1.2344286668e-06 | 8.9e-16 |
| UV-renormalised, μ = m_t | ε^-1 | -5.1376568175e-09 | 1.6e-15 | +2.0573811114e-06 | 1.5e-15 |
| UV-renormalised, μ = m_t | ε^0 | -2.8828426539e-05 | 2.8e-10 | +2.1124772608e-05 | 2.3e-10 |
| UV-renormalised, μ = 1 GeV | ε^-3 | +1.6201306007e-22 | 2.7e-21 | -3.8875093221e-24 | 9.5e-22 |
| UV-renormalised, μ = 1 GeV | ε^-2 | +3.0825940905e-09 | 9.4e-16 | -1.2344286668e-06 | 8.9e-16 |
| UV-renormalised, μ = 1 GeV | ε^-1 | -5.1376568176e-09 | 1.6e-15 | +2.0573811114e-06 | 1.5e-15 |
| UV-renormalised, μ = 1 GeV | ε^0 | +3.4634017561e-05 | 1.4e-11 | +5.2556729906e-05 | 6.7e-11 |

| Becher–Neubert relative deviation | route | ε⁻³ / pred(ε⁻²) | ε⁻² | ε⁻¹ | one-loop ε⁻¹ |
|---|---|---:|---:|---:|---:|
| μ = m_t | radial R | 6.9e-16 | 3.1e-14 | 1.2e-13 | 2.7e-14 |
| μ = m_t | projective P | 4.9e-15 | 1.0e-09 | 1.0e-09 | 1.0e-09 |
| μ = 1 GeV | radial R | 1.3e-16 | 2.7e-14 | 1.4e-13 | 2.6e-14 |
| μ = 1 GeV | projective P | 2.2e-15 | 1.0e-09 | 1.0e-09 | 1.0e-09 |

Per graph, bare two-loop ε⁰ (raw). These are g_{μν}-dressed fragments and are **not gauge invariant**. The C_F part is in the class; the −C_A/2 remainder is not.

| native | chain | full colour | C_F part (in class) | \|P − R\| | −C_A/2 remainder (not in class) |
|---|---|---|---|---:|---|
| D144 | SE_A | C_F | -1.3728507305e-05 +4.3951013908e-06 i | 5.2e-19 | — |
| D156 | SE_B | C_F | -1.1572225731e-05 +3.8350337555e-06 i | 4.4e-19 | — |
| D130 | VH_A | C_F | -2.4474354916e-05 -2.2678134847e-06 i | 3.6e-18 | — |
| D128 | VH_B | C_F | -2.2200820004e-05 -1.7355532833e-06 i | 3.3e-18 | — |
| D151 | Vg_A | C_F − C_A/2 | -1.2009804424e-05 +1.0114633496e-05 i | 1.1e-18 | +1.3511029977e-05 -1.1378962683e-05 i |
| D160 | Vg_B | C_F − C_A/2 | -1.0684235200e-05 +8.7400848864e-06 i | 9.0e-19 | +1.2019764600e-05 -9.8325954972e-06 i |
| D132 | BOX_A | C_F − C_A/2 | +4.6471803107e-05 +6.4768511931e-05 i | 1.3e-11 | -5.2280778495e-05 -7.2864575922e-05 i |
| D131 | BOX_B | C_F − C_A/2 | +4.3408675529e-05 +6.1863163105e-05 i | 9.3e-12 | -4.8834759971e-05 -6.9596058493e-05 i |

### 750 GeV (archive_index 3), √s = 750.0 GeV, Born ⟨B|B⟩ = 2.5294031656640146e-04 GeV⁻²

| quantity | order | Re | δ Re | Im | δ Im |
|---|---|---:|---:|---:|---:|
| bare (raw, μ² = 1 GeV²) | ε^-3 | +1.2120568827e-25 | 1.8e-22 | +9.9213508862e-25 | 1.1e-22 |
| bare (raw, μ² = 1 GeV²) | ε^-2 | -8.1294698636e-08 | 1.8e-15 | +6.2928332659e-08 | 4.7e-15 |
| bare (raw, μ² = 1 GeV²) | ε^-1 | +1.3664320170e-06 | 2.6e-12 | -1.4297179508e-06 | 1.3e-11 |
| bare (raw, μ² = 1 GeV²) | ε^0 | -1.1740053876e-05 | 6.2e-11 | +1.6285325130e-05 | 1.4e-10 |
| UV-renormalised, μ = m_t | ε^-3 | -1.8381285325e-23 | 4.9e-22 | +5.8637058342e-25 | 3.5e-22 |
| UV-renormalised, μ = m_t | ε^-2 | +1.1482737781e-08 | 1.8e-15 | -6.2928332659e-08 | 4.7e-15 |
| UV-renormalised, μ = m_t | ε^-1 | -1.9137896302e-08 | 2.9e-15 | +1.0488055443e-07 | 7.9e-15 |
| UV-renormalised, μ = m_t | ε^0 | -1.0067888776e-07 | 1.8e-12 | +9.7042913555e-08 | 8.1e-11 |
| UV-renormalised, μ = 1 GeV | ε^-3 | +1.0201984633e-24 | 1.8e-22 | -4.8369830058e-25 | 1.2e-22 |
| UV-renormalised, μ = 1 GeV | ε^-2 | +1.1482737781e-08 | 1.8e-15 | -6.2928332659e-08 | 4.7e-15 |
| UV-renormalised, μ = 1 GeV | ε^-1 | -1.9137896302e-08 | 2.9e-15 | +1.0488055443e-07 | 7.9e-15 |
| UV-renormalised, μ = 1 GeV | ε^0 | +2.4039170958e-07 | 2.8e-11 | +6.3180931487e-06 | 5.6e-11 |

| Becher–Neubert relative deviation | route | ε⁻³ / pred(ε⁻²) | ε⁻² | ε⁻¹ | one-loop ε⁻¹ |
|---|---|---:|---:|---:|---:|
| μ = m_t | radial R | 2.9e-16 | 3.3e-14 | 5.0e-13 | 3.5e-14 |
| μ = m_t | projective P | 8.9e-15 | 7.9e-08 | 7.9e-08 | 7.9e-08 |
| μ = 1 GeV | radial R | 1.8e-17 | 3.6e-14 | 5.0e-13 | 3.5e-14 |
| μ = 1 GeV | projective P | 3.3e-15 | 7.9e-08 | 7.9e-08 | 7.9e-08 |

Per graph, bare two-loop ε⁰ (raw). These are g_{μν}-dressed fragments and are **not gauge invariant**. The C_F part is in the class; the −C_A/2 remainder is not.

| native | chain | full colour | C_F part (in class) | \|P − R\| | −C_A/2 remainder (not in class) |
|---|---|---|---|---:|---|
| D144 | SE_A | C_F | -7.5841864813e-07 +2.8184055152e-07 i | 2.9e-20 | — |
| D156 | SE_B | C_F | -5.9895539271e-07 +2.2480736077e-07 i | 2.2e-20 | — |
| D130 | VH_A | C_F | -3.8721167391e-06 +2.8825215367e-07 i | 6.2e-19 | — |
| D128 | VH_B | C_F | -3.3890087752e-06 +3.3764043653e-07 i | 5.5e-19 | — |
| D151 | Vg_A | C_F − C_A/2 | -2.3623859748e-06 +1.5917465502e-06 i | 1.9e-19 | +2.6576842216e-06 -1.7907148689e-06 i |
| D160 | Vg_B | C_F − C_A/2 | -1.9749269816e-06 +1.2876752633e-06 i | 1.5e-19 | +2.2217928543e-06 -1.4486346712e-06 i |
| D132 | BOX_A | C_F − C_A/2 | +6.9945590509e-07 +6.4103320717e-06 i | 9.7e-13 | -7.8688789322e-07 -7.2116235806e-06 i |
| D131 | BOX_B | C_F − C_A/2 | +5.1630273012e-07 +5.8630307425e-06 i | 8.3e-14 | -5.8084057139e-07 -6.5959095853e-06 i |


## Class definition

**Graphs.** The native graph map is recomputed on every run from the frozen records. The match uses routed top-line momenta, compared up to a global sign. The g\*tt vertex and box graphs have full colour C_F − C_A/2. Only their C_F part belongs to this class.

| Native | Graph id | Chain | Diagram | Full colour |
|---|---|---|---|---|
| D144 | ff3ff5e96c91ce73289846f6cf22159a | SE_A | internal top self energy, H on the top side | C_F |
| D156 | 0274f0565d6a30a1086e011c1f3dfb0c | SE_B | internal top self energy, H on the antitop side | C_F |
| D130 | 3f8ba536985535b540cbd9b7e5851cf0 | VH_A | Htt vertex | C_F |
| D128 | e1e3dca2c30420d9f3c884d7a4910d4c | VH_B | Htt vertex | C_F |
| D151 | 77b16d954add33751750ce26f7ac97a8 | Vg_A | g\*tt vertex | C_F − C_A/2 |
| D160 | 230232a849c523e30fe372716f8bf2de | Vg_B | g\*tt vertex | C_F − C_A/2 |
| D132 | b50f3a92d5ec52c3d8c8490254d4aa32 | BOX_A | t…H…g\*…t̄ box | C_F − C_A/2 |
| D131 | 161c8e6c6008e05bc85b554c3924e05a | BOX_B | t…g\*…H…t̄ box | C_F − C_A/2 |

**Gauge invariance.** Only the class sum is gauge invariant. The dressed gluon keeps only its g_{μν} part. The k_μk_ν part cancels in the Abelian sum over the four insertions on each Born line (tested below), and its on-shell δm and Z₂ vanish identically. Per-graph numbers are therefore g_{μν}-dressed fragments, not physical quantities.

**The −C_A/2 remainder.** For D131, D132, D151 and D160 the remainder is reported per graph in the JSON as `minus_CA_over_2_remainder_bare_two_loop`, equal to −(C_A/2)/C_F = −9/8 times the C_F fragment. It is **not** part of this class. It is not gauge invariant on its own: a gauge-invariant −C_A/2 sum also needs the three-gluon graphs. The k_μk_ν part of the dressed gluon, however, already cancels pairwise within these four graphs, D151 with D132 and D160 with D131 (Ward identity per Born ordering, dimensional regularisation). The full-colour values with these longitudinal pieces are in [`qqbar-topline-eight-bubble`](qqbar-topline-eight-bubble/README.md). The JSON values above are unchanged.

**Counterterms.** The class includes:

- the two-loop n_l on-shell Z_m, for the internal mass and for the Yukawa coupling (y ∝ m);
- the two-loop n_l on-shell Z₂;
- the MS-bar coupling counterterm (4/3) T_F n_l/ε, multiplying the renormalised one-loop top-line class including its O(ε) terms.

The n_l coefficient is the same whether the top quark is decoupled from α_s or active.

**Normalisation.** B is the native tree amplitude. Each loop entry reports both components of 2∑ B* M₂, summed over external spins and colours without initial-state averaging, in GeV⁻². Its real part enters the Born interference in the rate. The quoted Born reference is ∑|B|². The net factor multiplying a colour-stripped graph projection includes a factor of two from the interference and a separate Born colour sum of two. The tabulation includes C_F = 4/3, T_F = 1/2, n_l = 1 and (16π²)⁻² with g_s = |y_t| = 1. Multiplying by the chosen number of degenerate light flavours restores n_l. The HV external spinors and s-channel index are four dimensional. Both archived events have m_t = 173.3 GeV and m_H = 125 GeV. Both Born projections agree with the archived native spin sums within 2×10⁻¹⁵ relative. [Native Born checks](native-amplitude-validation.json)

**Bare, UV-renormalised and hard coefficients.** The bare series uses d^Dk/(iπ^{D/2}) per loop at μ² = 1 GeV². The UV-renormalised series includes e^{εγ_E}(μ²)^ε per loop and the counterterms listed above. Write M_ren = Z H in the minimal Becher–Neubert IR scheme. At two loops H₂ = M₂,ren − Z₁H₁ − Z₂B. In this projection Z₁H₁ has no term with the light bubble on the top-line gluon. Z₂ consists of poles, and the four-dimensional HV Born B is independent of ε. Consequently Z₂B removes the predicted infrared poles and contributes zero at ε⁰. The finite hard coefficient therefore equals the ε⁰ entry of the UV-renormalised series. A different subtraction scheme or an ε-dependent Born requires its own finite conversion. [Becher and Neubert, Eqs. (14)–(18)](https://arxiv.org/pdf/0904.1021)

The UV coupling counterterm (4/3)T_F n_l/ε multiplies the renormalised one-loop top-line amplitude. Its ε¹ coefficient enters the two-loop ε⁰ quoted here. In the full quark channel the separate one-loop light bubble on the s-channel gluon also has positive ε powers. Its product with the simple pole of Z₁ contributes a finite IR subtraction in that separate topology.

## Precision

**Uncertainty model.** Every reported component has its own uncertainty, given separately for Re and Im, per event:

  δ = max(|P − R|, max_v |R_v − R|, max_t |P_t − P|) + |CT_P − CT_R| + |norm_P − norm_R|

- **R** is the central value: the producer's radial engine, refined.
- **P** is the independent engine. It has its own kinematics, Clifford algebra, numerator sampling, Cheng–Wu sectors, endpoint subtraction, tanh–sinh quadrature and deformation.
- **R_v** are radial variants:
  - another quadrature order: vertices q = 20, boxes q = 7, self energies 600 nodes;
  - deformation λ = 4 → 2;
  - another ε circle: (K, ρ) = (24, 0.07) → (32, 0.05);
  - a shallower breakpoint ladder: 10⁻¹⁰ for vertices, 10⁻⁸ for boxes.
- **P_t** are independent-route variants: deformation strength, grid step, ε circle and the saturating deformation.
- **CT** compares the on-shell Z_m and Z₂ from the producer's Γ/B closed form with the independent momentum-space reduction.
- **norm** compares the Born and m ∂_m Born projections from the two codes.

The full budget per component is in `events.*.deviations`.

For the six finite results, the following entries show signed differences and the largest absolute component shifts under each route’s own variations (Re / Im, GeV⁻²). They diagnose the two quadratures inside the combined class budget.

| event | quantity | signed P − R | radial variant envelope | projective variant envelope |
|---|---|---:|---:|---:|
| 500 GeV | bare | +1.79e-11 / -1.24e-11 | 7.66e-11 / 2.14e-10 | 3.18e-11 / 2.22e-11 |
| 500 GeV | μ = m_t | -1.05e-11 / -4.92e-12 | 2.83e-10 / 2.29e-10 | 1.67e-11 / 3.92e-12 |
| 500 GeV | μ = 1 GeV | +6.95e-12 / -6.40e-12 | 1.42e-11 / 6.73e-11 | 1.21e-11 / 1.09e-11 |
| 750 GeV | bare | +8.87e-13 / +5.35e-13 | 6.22e-11 / 1.38e-10 | 1.66e-13 / 1.18e-13 |
| 750 GeV | μ = m_t | -6.22e-15 / +8.77e-13 | 1.76e-12 / 8.10e-11 | 2.87e-13 / 1.17e-12 |
| 750 GeV | μ = 1 GeV | +4.44e-13 / +2.39e-13 | 2.84e-11 / 5.59e-11 | 8.13e-14 / 1.18e-13 |

The tables show absolute deviations in GeV⁻² for Re / Im. A radial variant is compared with R and a projective variant with P. The producer-settings row is a historical diagnostic. The reported δ is an empirical error estimate on R and carries no statistical confidence level. Eleven significant digits identify the displayed central values for replay. Across the twelve finite components, −log₁₀(δ/|component|) ranges from **3.1 to 6.4 digits**. The smaller P − R differences alone give 5.0 to 7.5 digits. At 750 GeV and μ = m_t the imaginary component has the lowest accuracy, about 3.1 digits.

**500 GeV (archive_index 0)**

| source | bare ε⁰ | μ = m_t ε⁰ | μ = 1 GeV ε⁰ |
|---|---|---|---|
| route_P_minus_R | 1.8e-11 / 1.2e-11 | 1.0e-11 / 4.9e-12 | 7.0e-12 / 6.4e-12 |
| counterterm_P_minus_R | 0.0e+00 / 0.0e+00 | 0.0e+00 / 0.0e+00 | 0.0e+00 / 0.0e+00 |
| normalisation_P_minus_R | 0.0e+00 / 0.0e+00 | 1.9e-17 / 0.0e+00 | 1.1e-16 / 0.0e+00 |
| R_order | 6.2e-13 / 2.3e-12 | 7.2e-13 / 1.9e-12 | 3.5e-13 / 1.4e-12 |
| R_deform | 7.7e-11 / 2.1e-10 | 2.8e-10 / 2.3e-10 | 1.4e-11 / 6.7e-11 |
| R_cycle | 3.4e-20 / 1.4e-19 | 2.8e-19 / 6.8e-20 | 4.7e-20 / 1.4e-20 |
| R_ladder | 7.2e-14 / 2.3e-14 | 1.7e-14 / 8.1e-14 | 1.7e-14 / 8.1e-14 |
| P_cycle | 1.3e-17 / 2.4e-18 | 4.6e-17 / 4.6e-19 | 1.4e-17 / 2.6e-18 |
| P_deform | 3.2e-11 / 1.4e-11 | 1.7e-11 / 3.9e-12 | 1.2e-11 / 6.3e-12 |
| P_deform_saturating | 1.2e-13 / 1.8e-14 | 6.6e-14 / 2.4e-14 | 4.3e-14 / 5.6e-17 |
| P_order | 1.6e-11 / 2.2e-11 | 3.6e-12 / 2.7e-12 | 8.0e-12 / 1.1e-11 |
| producer_settings_minus_release | 1.8e-11 / 5.7e-11 | 1.0e-12 / 1.9e-11 | 2.4e-11 / 6.3e-11 |

**750 GeV (archive_index 3)**

| source | bare ε⁰ | μ = m_t ε⁰ | μ = 1 GeV ε⁰ |
|---|---|---|---|
| route_P_minus_R | 8.9e-13 / 5.3e-13 | 6.2e-15 / 8.8e-13 | 4.4e-13 / 2.4e-13 |
| counterterm_P_minus_R | 0.0e+00 / 0.0e+00 | 0.0e+00 / 0.0e+00 | 0.0e+00 / 0.0e+00 |
| normalisation_P_minus_R | 0.0e+00 / 0.0e+00 | 3.3e-18 / 0.0e+00 | 2.0e-17 / 0.0e+00 |
| R_order | 6.7e-13 / 3.8e-13 | 2.4e-13 / 3.0e-13 | 3.2e-13 / 1.2e-13 |
| R_deform | 6.2e-11 / 1.4e-10 | 1.8e-12 / 8.1e-11 | 2.8e-11 / 5.6e-11 |
| R_cycle | 1.0e-20 / 1.4e-20 | 3.1e-21 / 9.1e-22 | 6.0e-21 / 1.7e-21 |
| R_ladder | 3.6e-14 / 4.9e-14 | 4.2e-15 / 1.2e-14 | 4.2e-15 / 1.2e-14 |
| P_cycle | 1.4e-20 / 1.1e-19 | 9.6e-19 / 1.1e-19 | 2.6e-20 / 1.4e-19 |
| P_deform | 1.7e-13 / 1.2e-13 | 2.9e-13 / 1.2e-12 | 8.1e-14 / 1.2e-13 |
| P_deform_saturating | 3.5e-14 / 7.3e-15 | 1.9e-16 / 6.9e-17 | 1.5e-14 / 3.3e-15 |
| P_order | 8.1e-14 / 4.0e-14 | 4.5e-14 / 1.3e-14 | 3.5e-14 / 2.2e-14 |
| producer_settings_minus_release | 3.5e-12 / 9.0e-12 | 4.0e-12 / 3.9e-12 | 4.2e-12 / 1.0e-11 |


### Refinement of the producer's dressed vertices

The independent test had found that the producer's two-loop vertices differed from it by 1.2×10⁻⁶ (VH) and 4–5×10⁻⁷ (Vg) relative at ε⁰. Per ε-point, the difference at 750 GeV reached 1.2×10⁻⁴ (Vg_B). The cause is the producer's composite Gauss–Legendre ladder:

- its breakpoints stop at 10⁻⁴ and 1 − 10⁻⁴;
- the dressed integrands carry y^{cε} endpoint factors;
- so q-refinement converges only algebraically.

Per ε-point relative difference to the independent engine, two-loop Vg_B at 750 GeV:

| ladder | q = 6 | q = 8 | q = 12 | q = 16 | q = 24 |
|---|---|---|---|---|---|
| producer (to 10⁻⁴) | 1.2e-4 | 7.8e-5 | 4.6e-5 | 3.1e-5 | — |
| 10⁻ᵏ, k ≤ 8 | — | 3.7e-7 | 8.4e-8 | — | — |
| 10⁻ᵏ, k ≤ 12 (release) | — | 2.9e-7 | 1.1e-9 | 3.7e-11 | 4.8e-11 |

The residual 4–5×10⁻¹¹ is double-precision loss in 1 − r near r = 1. The two-loop VH, Vg_A and VH_B vertices behave in the same way, and so does λ = 2 instead of 4. The one-variable self-energy rule also changes, from 200 nodes with power 2 to 400 nodes with power 3. That removes a 5×10⁻⁹ error, after which three routes agree:

- radial engine and mpmath one-parameter quadrature: 3×10⁻¹⁴;
- independent engine and mpmath: 1.6×10⁻¹³.

The detailed convergence probes are part of the producer’s private campaign evidence. The public fixture carries the central integrals, settings and class-level changes under the prescribed variations.

**Boxes.** The breakpoint ladder of the 3-d radial box grid costs (number of intervals)³. The release therefore uses depth 5 for the box ladder, and the variants use depth 8 and q = 7. At one loop the radial and independent boxes differ by 3×10⁻⁷ per ε-point. That plateau is insensitive to ladder depth (5, 6, 8), to q (6, 7), to λ (2, 4) and to the soft-triangle rule. Smaller λ is worse: 6.5×10⁻⁶ at λ = 1.

The analytic eikonal pole tests the raw box integral at gluon powers 1 and 1+ε, before multiplication by the bubble. It uses v₋₁ = N(0)/c₁ · (−1/(2(1+ν))) · I_eik with the constant numerator from each route’s own code. Those numerators agree to 10⁻¹⁵. The table gives relative differences at ε⁻¹ for each raw box.

| event | box | loop | radial − analytic (rel.) | independent − analytic (rel.) |
|---|---|---|---:|---:|
| 500 GeV (archive_index 0) | BOX_A | one | 2.5e-14 | 2.1e-09 |
| 500 GeV (archive_index 0) | BOX_A | two | 2.5e-14 | 2.1e-09 |
| 500 GeV (archive_index 0) | BOX_B | one | 2.5e-14 | 2.4e-09 |
| 500 GeV (archive_index 0) | BOX_B | two | 2.5e-14 | 2.4e-09 |
| 750 GeV (archive_index 3) | BOX_A | one | 3.0e-14 | 7.5e-08 |
| 750 GeV (archive_index 3) | BOX_A | two | 3.0e-14 | 7.5e-08 |
| 750 GeV (archive_index 3) | BOX_B | one | 3.0e-14 | 1.0e-07 |
| 750 GeV (archive_index 3) | BOX_B | two | 3.0e-14 | 1.0e-07 |

The radial box is therefore the more accurate route at the poles.

**What dominates δ.** Changing the radial deformation from λ = 4 to 2 on D132 gives the largest finite class variation. Every cell below compares the complex **dressed** bare two-loop ε⁰ of a box with its radial central value, using |difference|/|central|. The bubble has an ε⁻¹ pole, so the ε¹ coefficient of the raw box integral contributes to the dressed ε⁰. The fixture records these diagnostics under `events.*.dressed_box_finite_relative_deviations`.

| event | dressed box | radial λ = 2 | radial q = 7 | radial ladder depth 8 | radial ε-circle variation | projective − radial |
|---|---|---:|---:|---:|---:|---:|
| 500 GeV | D132 (BOX_A) | 2.84e-06 | 2.32e-08 | 6.12e-10 | 8.50e-16 | 1.58e-07 |
| 500 GeV | D131 (BOX_B) | 1.28e-08 | 9.81e-09 | 9.31e-10 | 6.01e-16 | 1.23e-07 |
| 750 GeV | D132 (BOX_A) | 2.35e-05 | 1.21e-07 | 5.57e-09 | 7.90e-16 | 1.50e-07 |
| 750 GeV | D131 (BOX_B) | 2.57e-08 | 1.96e-08 | 4.21e-09 | 8.66e-16 | 1.40e-08 |

The λ = 2 BOX_A run passes the contour sign audit and enters δ. Across the twelve real and imaginary finite components in the results table, δ is 2.05 to 283.22 times the absolute P − R difference.

**Two-route agreement after the refinement.**

- Self energies and vertices: 3.5×10⁻¹⁴ to 1.6×10⁻¹³ relative per graph at ε⁰.
- Boxes: 1.4×10⁻⁸ to 1.6×10⁻⁷ relative per graph at ε⁰.

### ε-circle aliasing

The two-loop graphs have a singularity at ε = +1/4, from the soft Γ(−4ε) structure. Once the m_t^{−4ε} scale factor is removed, their Laurent coefficients therefore grow like 4ⁿ. A circle of K points and radius ρ aliases at about (4ρ)^K. The conversion to μ = m_t multiplies by e^{+20.6ε} and so amplifies this residue by about e⁵.

The producer's circle (16, 0.1) gives:

- class poles at μ = m_t that miss Becher–Neubert by up to 4×10⁻⁵ (first full run `full-20261208T223328Z`);
- μ = m_t finite parts that depend on the assembly order at the level of 2×10⁻¹¹ (500 GeV) and 3×10⁻¹² (750 GeV) GeV⁻².

The release circles are (24, 0.07) for the central value and (32, 0.05) for the variant. The central radial ε⁻² and ε⁻¹ poles agree with the analytic dipole within 5.01×10⁻¹³ relative at both scales. The independent projective calculation reaches 1.05×10⁻⁹ at 500 GeV and 7.92×10⁻⁸ at 750 GeV, consistent with its measured box pole residuals above.

Rescaling the integrand by (m²)^{(1+ν)ε} before the circle was tested. It is worse, because it amplifies the ε = 1/4 residue (`raw_laurent` docstring).

### Comparison with the earlier numbers

Producer: `checks/native-campaign/qqbar-double-virtual-topline`. Earlier independent test: `checks/native-campaign/qqbar-topline-nl-independent-test`. The signed component differences are in GeV⁻². Brackets give the producer’s quoted uncertainty.

| event | quantity | release Re ± | release Im ± | producer − release (Re/Im) [producer claim] | earlier independent − release (Re/Im) |
|---|---|---|---|---|---|
| archive_index_0 | bare eps^0 | -4.7894689425e-06 ± 7.7e-11 | +1.4971316180e-04 ± 2.1e-10 | 1.8e-11 / 5.7e-11 [2.5e-11 / 2.6e-10] | 1.8e-11 / -1.2e-11 |
| archive_index_0 | finite mu=m_t | -2.8828426539e-05 ± 2.8e-10 | +2.1124772608e-05 ± 2.3e-10 | 2.1e-11 / 1.9e-11 [2.9e-10 / 8.9e-11] | -1.0e-11 / -4.9e-12 |
| archive_index_0 | finite mu=1 GeV | +3.4634017561e-05 ± 1.4e-11 | +5.2556729906e-05 ± 6.7e-11 | 2.4e-11 / 6.3e-11 [1.2e-11 / 1.2e-10] | 7.0e-12 / -6.4e-12 |
| archive_index_3 | bare eps^0 | -1.1740053876e-05 ± 6.2e-11 | +1.6285325130e-05 ± 1.4e-10 | 3.5e-12 / 9.0e-12 [4.4e-13 / 2.6e-12] | 8.9e-13 / 5.3e-13 |
| archive_index_3 | finite mu=m_t | -1.0067888776e-07 ± 1.8e-12 | +9.7042913555e-08 ± 8.1e-11 | 1.3e-12 / 3.5e-12 [8.5e-13 / 1.5e-12] | -6.2e-15 / 8.8e-13 |
| archive_index_3 | finite mu=1 GeV | +2.4039170958e-07 ± 2.8e-11 | +6.3180931487e-06 ± 5.6e-11 | 4.2e-12 / 1.0e-11 [1.1e-12 / 3.3e-12] | 4.4e-13 / 2.4e-13 |

**The earlier figures.**

- At 500 GeV the producer's quoted uncertainties hold, except finite μ = 1 GeV Re, where the deviation is 2× the claim.
- At 750 GeV they are too small (producer − release over claim, Re / Im):
  - bare: 8× / 3.5×;
  - μ = m_t: 1.5× / 2.3×;
  - μ = 1 GeV: 3.8× / 3.0×.
- At 500 GeV, μ = 1 GeV Re, the producer also lies 1.7 δ from the release. Its two-loop vertices had a 10⁻⁶-level error, and its circle aliased (see above), so δ describes the release value, not the producer's.
- Re-run at the producer's settings, the vendored engine reproduces the producer's published bare values to 10⁻¹⁶. Its μ = m_t finite parts differ from the published ones by 2×10⁻¹¹ (500 GeV) and 3×10⁻¹² (750 GeV). That difference is the circle aliasing, seen through two assembly orders (point-wise versus Laurent-space).
- The earlier independent values agree with the release within δ at both events.


## Tests

**Becher–Neubert poles.** For massive emitters with Γ' = 0:

  Z^{(2)}_{n_l} = (T_F n_l/3)Γ₀/ε² + Γ₁^{n_l}/(4ε), with Γ₀ = 4C_F(β coth β − 1) and Γ₁^{n_l} = −(80/9)T_F n_l C_F(β coth β − 1).

Here β = arccosh(−p_t·p_t̄/m² − i0) on the physical sheet. The ε⁻³ coefficient vanishes. The per-event tables compare the complex pole coefficients on both routes to the dipole prediction. This tests the IR poles of the UV-renormalised class. [Becher and Neubert, Eqs. (14)–(18)](https://arxiv.org/pdf/0904.1021)

**On-shell Z_m and Z₂.** Equations (39)–(44) of Melnikov and van Ritbergen give the two-loop T_R N_L terms in the bare coupling. [Primary paper](https://arxiv.org/pdf/hep-ph/0005131)

- d₃⁽²⁾ = 1/(8ε²) + 7/(16ε) + 45/32 + π²/12 (Z_m);
- f₃⁽²⁾ = 1/(8ε²) + 9/(16ε) + 59/32 + π²/12 (Z₂).

They are written in the bare coupling a₀ = (α_s⁰/π)Γ(1+ε)m^{−2ε}(4π)^ε. Converting to MS-bar a = α_s(μ)/(4π) at μ = m uses a₀ = 4aZ_α e^{εγ_E}Γ(1+ε) with Z_α ∋ (4/3)T_F n_l a/ε, together with the one-loop bracket −3/(4ε) − 1/(1−2ε). The result, per C_F T_F a²:

- **Z_m^OS = −2/ε² + 5/(3ε) + 71/6 + 4π²/3**
- **Z₂^OS = −2/ε² + 11/(3ε) + 113/6 + 4π²/3**

The executable `mvr_oracle` tests the ε⁻², ε⁻¹ and ε⁰ coefficients of these two on-shell counterterms at μ = m_t after the coupling conversion. The radial closed form and independent momentum-space reduction are checked separately. Changing the gluon power to one or flipping the bubble sign alters Z_m. The finite eight-graph class is cross-checked by the two numerical routes. The published counterterm formulas and the dipole poles supply no external numerical finite value for this class.

**Ward identity with counterterms.** The identity −ik̸ = S⁻¹(p) − S⁻¹(p−k) telescopes the four insertions on each Born line (self energy, two vertices, box) into B(0) − X(k). B(0) is a constant and X(k) is linear in k. Contracted with k_μk_ν times any gluon factor, both pieces are scaleless or odd.

- **Gluon powers.** This holds for power 2+ε (bubble) and 2 (its MS-bar counterterm).
- **Integrand test.** The identity is tested at random complex D-dimensional k (d = 4, 6, 8), both events, both lines. The longitudinal on-shell δm and Z₂, which are the counterterm side of the identity, vanish identically at 40 digits for both powers.
- **Negative controls.** The test must fail, and does, when the self-energy graph is dropped or when the vertex and box graphs carry full colour C_F − C_A/2. Numbers below.

| event | telescoped residual | symmetrised | SE identity | drop SE graph (must fail) | full colour (must fail) |
|---|---:|---:|---:|---:|---:|
| 500 GeV | 1.2e-14 | 1.4e-14 | 7.5e-16 | 12% | 39% |
| 750 GeV | 3.5e-15 | 4.4e-15 | 1.9e-15 | 9% | 40% |

Longitudinal on-shell δm and Z₂, gluon powers 2+ε and 2: max |value| = 3.7e-40.

**Deliberate failures.** Each control below must be detected by `--check`, and is, at both events. The detection channels are the Becher–Neubert poles (BN) and the fixture pull, i.e. the deviation from the release value in units of δ.

| control | what is changed | detected by |
|---|---|---|
| dropped graph (each of the eight, by native id) | one graph removed from the class | BN (≥ 2.8%) and pull (≥ 1.7×10⁶) |
| heavy convention | decoupled-heavy factor e^{γε}Γ(1+ε)(μ²/m²)^ε applied to the light coupling counterterm | BN at μ = 1 GeV (relative miss 12); pull ≥ 1.6×10⁸. BN is blind at μ = m_t |
| front convention, wrong at O(ε) | MS front factor (μ²)^ε, without e^{εγ_E} | fixture pull ≥ 4.7×10⁴. BN is blind: this is a rescaling of μ, and this class has μ-independent poles |
| front convention, O(ε²) | (μ²)^ε/Γ(1+ε) per loop instead of e^{εγ_E}(μ²)^ε | not a failure mode. The finite shift cancels exactly by the RG relation below; measured ≤ 4×10⁻²⁰ GeV⁻² |
| physical cut (pole side) | Becher–Neubert with the wrong Coulomb sheet, arccosh(−w + i0) | BN (≈ 200%) |
| physical cut (integrals) | contour deformation flipped, λ → −λ, on the six vertex and self-energy graphs | sign audit (≥ 2×10⁶ points) and pull ≥ 4×10⁴. BN is blind |

Measured, from the release analysis (`events.*.negative_controls`) and the timed `--check`:

| control | 500 GeV | 750 GeV |
|---|---|---|
| drop_SE_A(D144) | bn_max_rel_dev 0.063, max_pull 8.3e+07 | bn_max_rel_dev 0.059, max_pull 2.1e+06 |
| drop_SE_B(D156) | bn_max_rel_dev 0.052, max_pull 6.9e+07 | bn_max_rel_dev 0.046, max_pull 1.7e+06 |
| drop_VH_A(D130) | bn_max_rel_dev 0.094, max_pull 1.2e+08 | bn_max_rel_dev 0.3, max_pull 1.1e+07 |
| drop_VH_B(D128) | bn_max_rel_dev 0.086, max_pull 1.1e+08 | bn_max_rel_dev 0.26, max_pull 9.6e+06 |
| drop_Vg_A(D151) | bn_max_rel_dev 0.03, max_pull 4e+07 | bn_max_rel_dev 0.098, max_pull 3.6e+06 |
| drop_Vg_B(D160) | bn_max_rel_dev 0.028, max_pull 3.7e+07 | bn_max_rel_dev 0.086, max_pull 3.1e+06 |
| drop_BOX_A(D132) | bn_max_rel_dev 0.52, max_pull 7.2e+08 | bn_max_rel_dev 0.58, max_pull 8.9e+06 |
| drop_BOX_B(D131) | bn_max_rel_dev 0.48, max_pull 6.6e+08 | bn_max_rel_dev 0.51, max_pull 7.8e+06 |
| heavy_decoupling_factor_on_light_ct | bn_rel_dev_mu1 12, bn_rel_dev_mumt 1.2e-13, max_pull 1.7e+10 | bn_rel_dev_mu1 12, bn_rel_dev_mumt 5e-13, max_pull 1.6e+08 |
| front_gamma_prefactor_identity | bn_rel_dev 1.4e-13, max_abs_finite_shift 3.8e-20, max_pull 1.1e-06 | bn_rel_dev 5e-13, max_abs_finite_shift 4.4e-21, max_pull 1.7e-09 |
| front_ms_without_eulergamma | bn_rel_dev 1.4e-13, max_pull 2.5e+05 | bn_rel_dev 5e-13, max_pull 4.7e+04 |
| wrong_cut_bn_sheet | bn_max_rel_dev 2 | bn_max_rel_dev 2 |
| flipped deformation (from `--check`) | sign-audit points 2 037 382, pull 2.0e+06, BN ε⁻¹ 1.9e-13 | sign-audit points 2 138 766, pull 4.4e+04, BN ε⁻¹ 5.3e-13 |

Here "pull" is max |value − release| / δ over all reported components and "BN" is the largest relative miss of the Becher–Neubert poles.
The poles are μ independent in this massive dipole projection, with Γ′ = 0. Dropping e^{εγ_E} rescales μ and changes the finite coefficient. The heavy-decoupling factor on the light coupling counterterm starts at 1 + O(ε²) at μ = m_t, so this error also evades the pole test there. At μ = 1 GeV its logarithm shifts the simple pole.
Replacing e^{εγ_E} by 1/Γ(1+ε) gives a ratio 1 − ζ₂ε²/2 + O(ε³) per loop. The RG relation M^{ren}_{2,−2} = ½(4/3)T_F a M^{ren}_{1,−1} cancels this finite shift in the class. The measured residual is below 4×10⁻²⁰ GeV⁻².

**Other tests.**

- Colour: an explicit SU(3) contraction gives 4/3 for a gluon on one side of the g\* vertex and −1/6 for one spanning it (producer `colour_check`).
- Dirac traces: interpolation in D from d = 4, 6, 8 is checked on held-out d = 10 to ≤ 3×10⁻¹⁵ (both codes).
- Contour sign audit: zero bad points in every release integral.


## Replay

From the repository or extracted source-archive root, use Python 3 with NumPy and mpmath.

```sh
python3 -B benchmarks/qqbar_topline_nl/tl_release.py --check
python3 -B benchmarks/qqbar_topline_nl/tl_release.py report
python3 -B benchmarks/qqbar_topline_nl/tl_release.py --full --out DIR -j 64
python3 -B benchmarks/qqbar_topline_nl/tl_release.py analyse DIR --out analysed.json
```

**Scope of the quick replay.** At both events R recomputes the six self-energy and vertex graphs around the complete central ε circle for gluon powers 1 and 1+ε. R recomputes both dressed boxes at the first circle point and uses frozen radial box Laurent coefficients for the class reassembly. P recomputes sector 1 at that circle point for each of the eight dressed graphs. The finely resolved projective box sectors 5 and 7 are covered by `--full`. The replay verifies the input and source digests, graph identities and colours, signed P − R differences, both component budgets, Born normalisation, counterterms, radial class poles, Ward identities and the deliberate failures above. The `--full` command evaluates all integrals and variations on both routes.

**Dependencies and inputs.** The two engines use NumPy for Clifford traces and quadrature and mpmath for the high-precision analytic ingredients. They reconstruct momenta and numerator chains separately and share the class convention, final Laurent assembly and event chart. The native inventory supplies the graph identities and routing. The numerical runs load the frozen graph records and the point-table coordinates. RustRed, Symbolica, GammaLoop, MadLoop, pySecDec and AMFlow have no runtime role in either integration. Git is optional in a source archive. In a checkout it also compares the point table to its HEAD blob. The replay runs entirely from the package, the point table and the specified Python dependencies. [Native graphs](qqbar-topline-nl-graphs.jsonl) · [Point table](../reduction/fixtures/point-table-campaign.json)

The environment helper tries importable mpmath, then `MPMATH_PATH` as a site-packages directory, then compatible Nix store entries. It defaults BLAS to one thread, honours explicit thread settings and disables bytecode writes. Parallel runs use local processes. `--full --resume --out DIR` resumes the same run from its integration journal. `publish analysed.json` replaces the release fixture with that analysis and records its SHA-256.

**Measured timings.** The original runs used Python 3.14.10, NumPy 2.5.4 and mpmath 1.4.1 on the shared 384-logical-CPU itphlies host. The task totals below sum elapsed integration time inside each worker using `time.perf_counter()`. They exclude numerator setup, can overlap between workers, and include time a worker waited to run. The campaign did not measure aggregate process CPU time.

| step | wall | summed integration task time | coverage |
|---|---:|---:|---|
| producer’s original `--check` | 119 s | — | radial samples and controls |
| release `--check` with projective samples and component budgets | 417.6 s | — | 116 checks passed in a clean source archive, before the two chart-admission controls |
| `--full`, 80 local workers | 8,066.2 s total (8,016.6 s pool) | 150,543 s R + 160,874 s P | both archived events, 192 radial tasks and 736 projective sectors, including variations |
| producer’s analysis of the saved raw values | 47.9 s | — | both events and all variations |
| reviewed release reanalysis of the same raw values | 38.0 s | — | both routes, dressed box diagnostics and fixture provenance |
| rational-mass `--point`, 16 local workers | 7,432.9 s total (7,431.3 s pool) | 39,220 s R | central + order at a third chart, concurrent with the full run |

R accounted for 14,380 summed task-seconds on the two central archived points, and P for 46,585. Boxes accounted for over 99% of the aggregate task time in each route. The fixture records totals by setting and the integration, analysis and worker timings separately.

**Provenance.** The full integration ran from an export of the tracked point table and the new source package. The eight selected JSON lines match byte for byte in the original 56-line quark inventory (SHA-256 `eedd4e4e28fd0e3fef0d6c6982cd46d9178ce459fd1b8be3667169d93d290a6f`). The D144 graph object also matches the public source-graph fixture. [Public native graph records](../reduction/fixtures/two-loop-nf-source-graphs.jsonl)

The released fixture was reassembled from all 928 saved integration tasks of run `final-20261209T000839Z`. The raw radial file has SHA-256 `4ed755a988ebb93ad041e2b35ccba2cac2a90e4af4b4fe8b39c8b7e94ea8dbf0`, the projective file `c4bc9b604ab7db6f1a3359538855697d033b72abc8b717c5f2fe164c366bebff`. The run’s original driver and numerical engines are identified by `sources.raw_data.integration_source_sha256`. The released driver and input hashes are in `sources.sha256`. The public fixture includes the data needed for the quick replay. A full regeneration produces the two raw files and their task journal locally. [Release fixture](qqbar-topline-nl.json)

The original radial source `topline.py` has SHA-256 `63d4cdf1242bc30e5f50a402fa7e3547d706f913b99356a1b02b838dc1e949fc`. The pre-release independent projective engine `indep_engine.py` has SHA-256 `7c5557a3c764355ca7038bda5bf6d4336882c943e05b9cd2839fe49c76c26e9e`. All 24 entries in its source and results manifest were verified (manifest SHA-256 `dbd59438626b6f7e0e87119fcaeb1d95d4197bc7a9d7755649664574e4a56f06`).

## Reach: rational mass, five invariants

The input chart accepts six rationals, h = m_H²/m_t² and the five invariants s, t₁₃, t₁₄, t₂₃ and t₂₄ in units of m_t², plus a rational top mass. For a regular physical point, all outgoing energies and the two-dimensional transverse Gram determinant must be positive. The driver checks those conditions with rational arithmetic before constructing numerical four-momenta and checks p_H²/m_t² against h to 10⁻¹¹. The demonstrated point uses **h = 12/23**, m_t = 1733/10 GeV and the five invariants from archive event 0. This gives m_H ≈ 125.177 GeV. It shares the mass ratio with Agarwal et al. Their published finite amplitudes refer to different phase-space points and colour combinations. [Agarwal et al., Appendix A.6](https://arxiv.org/html/2402.03301v3)

```sh
python3 -B benchmarks/qqbar_topline_nl/tl_release.py --point --mt 1733/10 -j 16 \
  --chart '12/23,2343056035488559/281474976710656,-3963452720962105/2251799813685248,-2978458279212177/2251799813685248,-4671626480743829/2251799813685248,-6149756259985921/2251799813685248' \
  --out reach.json
```

| quantity | Re | Im | order-variant shift (Re / Im) |
|---|---:|---:|---|
| bare ε⁰ (raw, μ² = 1 GeV²) | -5.4877125585e-06 | +1.4919619309e-04 | 6.4e-13 / 2.2e-12 |
| hard ε⁰ (minimal Becher–Neubert), μ = m_t | -2.8430212653e-05 | +2.0770263002e-05 | 6.9e-13 / 2.0e-12 |
| hard ε⁰ (minimal Becher–Neubert), μ = 1 GeV | +3.4366073703e-05 | +5.2418626026e-05 | 3.6e-13 / 1.4e-12 |

Born ⟨B|B⟩ = 1.5533424388214402e-03 GeV⁻². Becher–Neubert ε⁻²/ε⁻¹ deviations: 3.1e-14 / 1.3e-13 at μ = m_t and 2.7e-14 / 1.4e-13 at μ = 1 GeV.
At this chart the central R integration took **9,694 summed task-seconds** (2.69 task-hours), with 29,526 more for the order variant. The full `--point` command took **39,220 summed task-seconds** (10.89 task-hours) and 2 h 3 min 53 s elapsed on 16 workers. The run timed the central integrals inside that combined job. A standalone central wall time and a new-point two-route budget remain unmeasured. The component shifts in this table compare only the two radial orders. Threshold neighbourhoods and a phase-space scan remain untested. The original point output has SHA-256 `d7f11426fa4a376a0e4ab4bef92a7f8a04e614bb03b8104aeedfc31059e0b41f`.

Both radial settings use λ = 4. Their order difference leaves the deformation sensitivity unmeasured, which matters for D132 at the archived events. The current point command records the number of bad contour-sign samples for each setting and rejects a run with any violations. The original full run at h = 12/23 did not save these counters in its point output.

## Remaining contributions

The four −C_A/2 fragments need their three-gluon partners for a gauge-invariant non-Abelian sum. Other contributions to the full quark-annihilation amplitude include incoming and mixed-line corrections, light triangles, exchange boxes and pentagons. The one-loop square is a separate observable. This release supplies one gauge-invariant class at two archived events and one additional radial mass-ratio example.
