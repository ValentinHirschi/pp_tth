# n_l^1 double virtual at the archived 500 GeV event (q q̄ → t t̄ H and g g → t t̄ H)

Combined linear n_l^1 double virtual: the two-loop Born interference plus the one-loop square, at **one event only** (√s = 500 GeV, m_t = 173.3 GeV, m_H = 125 GeV), for **each channel separately** and at **both scales** μ² = 1 GeV² and μ = m_t.

- decision: **release-with-label**
- producer: **Claude Opus 5.5**; independent holdout review: **Gemini 4 Neon** (own reconstruction from the public inputs, frozen before comparison: PASS-WITH-FINDINGS, three findings resolved below); release and findings resolution: **Claude Opus 5.5**
- independent agreement: all **52** headline entries agree with the frozen holdout to ≤ 2.34e-17 GeV⁻² (hard coefficient to ≤ 1.01e-5 of its uncertainty)

```sh
python3 -B verify.py          # rebuild, all checks, all negative tests, compare with results.json; exit 0 = PASS
python3 -B verify.py --quick  # without the negative tests
python3 -B verify.py --json   # machine-readable report
```

Needs Python 3 and NumPy. Run it from a checkout or a `git archive` of the repository, single-threaded (`OMP_NUM_THREADS=1`). It reads 21 public files in place, each pinned by SHA-256 in `source/pins.json`, and writes nothing.

## Not met, failed or disclosed (read first)

- q qbar pole TARGET not met (inherited): |residual| < 1e-7 x B/(16 pi^2)^2 is missed at eps^-1 (5.95e-7 at mu^2 = 1 GeV^2, 6.44e-7 at mu = m_t); the hard gate 1e-6 is met. The double-virtual pole residuals are those of the released two-loop closure (the one-loop-square part adds < 2e-19 GeV^-2).
- gg eps^-1 linear-model exceedance (inherited): at mu^2 = 1 GeV^2 the eps^-1 pole residual is 1.422e-4 x gate_B, below the 1.5e-4 gate but 1.83 x the linear sum u_lin(eps^-1) of the public per-graph uncertainties.
- Uncertainties are linear envelopes, not standard deviations: q qbar sigma_lin is a linear sum of heterogeneous public tolerances, bounds and modelled errors (not a 1-sigma); gg budgets are linear sums dominated by the 31-graph D0955 subtotal stability diagnostic (booked once, 0.4275 x gate_B) and, in budget A, the binary64 one-loop coefficient floor; the cross-term error is a modelled, conditional estimate. None is Gaussian and none is upgraded here.
- gg budget B (legacy one-loop M1(eps^1) packet) is 109.20 x gate_B (1.20e-11 GeV^-2), about 227 x (mu^2 = 1 GeV^2) and 254 x (mu = m_t) budget A with the floor; both are shown side by side and the headline u_linear of gg is budget A with the binary64 floor.
- gg colour direction orthogonal to the Born is Born-blind: it carries 4.0% (mu^2 = 1 GeV^2) and 29.8% (mu = m_t) of the gg cross term 2Re<H1c|H1l> and is tested only by in-repository one-loop routes (OneLOop hybrid, transport variant, direct mu = m_t variant), not by an independent external colour-resolved generator (none could be run without a build).
- Catani-scheme hard double virtual not provided (minimal Becher-Neubert only); the released Catani H^(2) must not be combined with the minimal Becher-Neubert cross term.
- Laurent eps^1 and higher of the double virtual not provided.
- One event only (archived 500 GeV); no other phase-space point, no general-point evaluation, no cross section, no n_l^0 double virtual.
- Producer source shipped with documented wording substitutions (see source_provenance); its numerics and frozen headline are unchanged.

## Quantity and conventions

- **Event.** archived 500 GeV event; momenta one_loop_squared/fixtures/squared_amplitudes_500gev_positive.json kinematics (identical in the q qbar and gg two-loop packages; checked); ordering q or g (p1, +z), qbar or g (p2, -z), t (p3), tbar (p4), H (p5).
- **Flavour.** coefficient of n_l^1 per light flavour, with n_h = 1 included (closed-top-loop graphs in the one-loop A, the n_l n_h graphs in the two-loop sums); the physical n_l = 5 contribution is 5 x this coefficient, applied once by the user, never inside this package.
- **Units.** GeV^-2; (16 pi^2)^-2 included; multiply by (16 pi^2)^2 for the coefficient of (alpha_s/4pi)^2.
- **Couplings.** g_s = 1 and a unit Higgs–top vertex, |g_Htt| = 1, i.e. y_t/sqrt(2) = 1 in Standard Model Yukawa notation (L ⊃ −(y_t/√2) H t̄ t with m_t = y_t v/√2, so the Feynman-rule vertex is −i y_t/√2 = −i m_t/v). Physical values: multiply by (4π α_s)⁴ (m_t/v)².
- **The 'g_s = y_t = 1' shorthand.** The input packages' labels write 'g_s = y_t = 1'. That shorthand names the same unit Higgs–top vertex: it does **not** mean y_t = 1 with a vertex 1/√2. See FINDING 1 below; no factor is changed anywhere.
- **Spin and colour.** summed over all external helicities and colours, unaveraged (divide by 36 for q qbar, 256 for g g for the initial-state average).
- **Scheme.** 't Hooft-Veltman with four-dimensional external polarisations (Born independent of eps); exp measure S_eps = (4 pi)^eps exp(-eps gamma_E) per loop.
- **UV.** MS-bar alpha_s^(5)(mu) with zero-momentum top decoupling; on-shell top mass, Yukawa and wave function. **IR.** minimal Becher-Neubert (pure-pole Z) only.
- **Hard coefficient.** h_nl1 = 2Re<H0|H2>_nl1 + 2Re<H1_const|H1_light>: the released two-loop finite remainder plus the matched one-loop cross term, counted exactly once; H1 = eps^0 of (M1_ren - Z1 M0) = M1_ren[eps^0], full colour vectors with the Gram metric, 16 helicities.
- **Laurent.** separately bare and UV-renormalized D_k = Re 2<M0|M2>_nl1,k + [|M1|^2]_nl1,k for k = -4..0, where [|M1|^2]_nl1 is the actual un-subtracted one-loop square (sum over i + j = k of 2Re<A_i|L_j>).
- **Never.** the UV-renormalized |M1|^2_nl1 at eps^0 is not a hard quantity and is never added to H2 (listed under not_to_add). q qbar and g g are separate; they are never added.

## Headline: minimal Becher–Neubert hard coefficient h_nl1 (GeV⁻²)

| channel | scale | 2Re⟨H0\|H2⟩_nl1 | 2Re⟨H1c\|H1l⟩ | **h_nl1** | u_linear |
|---|---|---:|---:|---:|---:|
| q q̄ | μ² = 1 GeV² | -3.683822233698e-4 | -2.270932377702e-4 | **-5.954754611400e-4** | 1.53e-11 |
| q q̄ | μ = m_t | +6.348886535437e-6 | -2.897834341359e-6 | **+3.451052194077e-6** | 3.67e-11 |
| gg | μ² = 1 GeV² | -1.057088154710e-4 | +6.395232226149e-6 | **-9.931358324488e-5** | 5.37e-14 |
| gg | μ = m_t | -8.986818646943e-6 | -5.559310268449e-7 | **-9.542749673788e-6** | 4.92e-14 |

u_linear is q q̄ σ_lin (not a 1-sigma) and gg **Budget A** with the binary64 floor; gg **Budget B** is in the next table. The cross-term part of u_linear is modelled and conditional.

## gg uncertainty: Budget A and Budget B side by side

gate_B = 1.100816e-13 GeV⁻² (10⁻⁶ × B_gg/(16π²)²). Budget A uses the upgraded 58-digit M1(ε¹) packet; Budget B the legacy one-loop packet. Both are recomputed here by the released gg engine at both scales.

| quantity | scale | central, Budget A | u, Budget A (with binary64 floor) | central, Budget B | u, Budget B (legacy) |
|---|---|---:|---:|---:|---:|
| H^(2) two-loop remainder 2Re⟨H0\|H2⟩ | μ² = 1 GeV² | -1.057088154710e-4 | 5.3018e-14 (0.4816215 × gate_B) | -1.057088154710e-4 | 1.2021e-11 (109.1975 × gate_B) |
| H^(2) two-loop remainder 2Re⟨H0\|H2⟩ | μ = m_t | -8.986818646943e-6 | 4.7322e-14 (0.4298820 × gate_B) | -8.986818646943e-6 | 1.2020e-11 (109.1960 × gate_B) |
| DV hard h_nl1 (H^(2) + cross) | μ² = 1 GeV² | -9.931358324488e-5 | 5.3688e-14 | -9.931358324488e-5 | 1.2021e-11 |
| DV hard h_nl1 (H^(2) + cross) | μ = m_t | -9.542749673788e-6 | 4.9218e-14 | -9.542749673788e-6 | 1.2022e-11 |
| DV renormalized ε⁰ (incl. un-subtracted square) | μ² = 1 GeV² | +3.449271720478e-4 | 3.1440e-11 | +3.449271720478e-4 | 4.3407e-11 |
| DV renormalized ε⁰ (incl. un-subtracted square) | μ = m_t | -6.284917321936e-6 | 3.1458e-11 | -6.284917321936e-6 | 4.3431e-11 |
| DV bare ε⁰ (no M1(ε¹) packet enters: A = B) | μ² = 1 GeV² | -4.220499484000e-4 | 4.8840e-14 | same | same |
| DV bare ε⁰ (no M1(ε¹) packet enters: A = B) | μ = m_t | -3.335347618461e-5 | 4.9517e-14 | same | same |

In gate_B units the H^(2) budgets are: Budget A baseline 0.4277 / 0.4276; Budget A with the binary64 floor 0.4816 / 0.4299 (4.816215e-1 / 4.298820e-1); Budget B 109.20 / 109.20 (109.1975 / 109.1960), of which 99.61% is the legacy M1(ε¹) master error. The H^(2) budgets (two-loop remainder alone) and the double-virtual budgets (H^(2) plus the modelled cross-term error, or plus the one-loop-square error for the Laurent sums) are different quantities and are listed separately. All are linear envelopes, not Gaussian standard deviations. The ε⁻¹ pole residual at μ² = 1 GeV² (1.422e-4 × gate_B) exceeds the linear sum u_lin(ε⁻¹) by 1.83×.

## q q̄ uncertainty

A single budget: the released σ_lin of Re H^(2), a linear sum of heterogeneous public tolerances, bounds and modelled errors (not a 1-sigma), plus the modelled cross-term error. The q q̄ pole target 1e-7 × B/(16π²)² is not met at ε⁻¹ (5.95e-7 / 6.44e-7); the hard gate 1e-6 is met.

## Laurent sums ε⁻⁴…ε⁰ (GeV⁻²): two-loop interference, actual un-subtracted one-loop square, sum

| channel, scale | scheme | order | 2Re⟨M0\|M2⟩_nl1 | [\|M1\|²]_nl1 | sum D_k | u_linear |
|---|---|---|---:|---:|---:|---:|
| q q̄, μ² = 1 GeV² | bare | ε^-4 | -1.4476005506e-22 | -2.1982681220e-151 | -1.4476005506e-22 | 3.92e-18 |
| q q̄, μ² = 1 GeV² | bare | ε^-3 | +2.7692066878e-7 | +2.2153653502e-7 | +4.9845720380e-7 | 1.19e-17 |
| q q̄, μ² = 1 GeV² | bare | ε^-2 | -8.9047742121e-6 | -6.5066686869e-6 | -1.5411442899e-5 | 3.18e-12 |
| q q̄, μ² = 1 GeV² | bare | ε^-1 | +1.2582421265e-4 | +8.6098863379e-5 | +2.1192307603e-4 | 7.76e-12 |
| q q̄, μ² = 1 GeV² | bare | ε^0 | -1.0995812854e-3 | -7.1179040462e-4 | -1.8113716900e-3 | 1.60e-11 |
| q q̄, μ² = 1 GeV² | renormalized | ε^-4 | -1.4476005506e-22 | -2.1982681220e-151 | -1.4476005506e-22 | 3.92e-18 |
| q q̄, μ² = 1 GeV² | renormalized | ε^-3 | -1.6615240126e-7 | +2.1865213806e-150 | -1.6615240126e-7 | 1.18e-17 |
| q q̄, μ² = 1 GeV² | renormalized | ε^-2 | -1.1899996492e-6 | -2.3842979309e-6 | -3.5742975801e-6 | 3.18e-12 |
| q q̄, μ² = 1 GeV² | renormalized | ε^-1 | +3.5259688570e-5 | +3.4414298085e-5 | +6.9673986655e-5 | 7.76e-12 |
| q q̄, μ² = 1 GeV² | renormalized | ε^0 | -5.3700309861e-4 | -3.6896212251e-4 | -9.0596522112e-4 | 1.53e-11 |
| q q̄, μ = m_t | bare | ε^-4 | +1.3850302522e-22 | -2.1982681220e-151 | +1.3850302522e-22 | 2.44e-19 |
| q q̄, μ = m_t | bare | ε^-3 | +2.7692066878e-7 | +2.2153653502e-7 | +4.9845720380e-7 | 8.22e-18 |
| q q̄, μ = m_t | bare | ε^-2 | -3.1946432196e-6 | -1.9385638930e-6 | -5.1332071126e-6 | 3.18e-12 |
| q q̄, μ = m_t | bare | ε^-1 | +1.0786333950e-6 | -9.7189321381e-7 | +1.0674018115e-7 | 8.95e-12 |
| q q̄, μ = m_t | bare | ε^0 | +6.4697475503e-6 | +4.0140165786e-6 | +1.0483764129e-5 | 3.74e-11 |
| q q̄, μ = m_t | renormalized | ε^-4 | +1.3850302522e-22 | -2.1982681220e-151 | +1.3850302522e-22 | 2.44e-19 |
| q q̄, μ = m_t | renormalized | ε^-3 | -1.6615240126e-7 | -7.9903691334e-152 | -1.6615240126e-7 | 8.12e-18 |
| q q̄, μ = m_t | renormalized | ε^-2 | -4.7973450643e-8 | -1.0024553392e-7 | -1.4821898457e-7 | 3.18e-12 |
| q q̄, μ = m_t | renormalized | ε^-1 | +5.9847841169e-7 | -2.1502890681e-6 | -1.5518106564e-6 | 8.95e-12 |
| q q̄, μ = m_t | renormalized | ε^0 | +5.7901259578e-6 | -2.3318329771e-6 | +3.4582929808e-6 | 3.67e-11 |
| gg, μ² = 1 GeV² | bare | ε^-4 | -2.4323930431e-23 | +0.0000000000e+0 | -2.4323930431e-23 | 6.67e-24 |
| gg, μ² = 1 GeV² | bare | ε^-3 | +2.2016310185e-7 | -9.8109031106e-152 | +2.2016310185e-7 | 6.57e-18 |
| gg, μ² = 1 GeV² | bare | ε^-2 | -5.8111330799e-6 | +9.8872082926e-8 | -5.7122609969e-6 | 1.25e-17 |
| gg, μ² = 1 GeV² | bare | ε^-1 | +6.4369594538e-5 | -2.2273355241e-6 | +6.2142259014e-5 | 1.52e-16 |
| gg, μ² = 1 GeV² | bare | ε^0 | -4.4575147860e-4 | +2.3701530202e-5 | -4.2204994840e-4 | 4.88e-14 |
| gg, μ² = 1 GeV² | renormalized | ε^-4 | -2.4323930431e-23 | +0.0000000000e+0 | -2.4323930431e-23 | 6.67e-24 |
| gg, μ² = 1 GeV² | renormalized | ε^-3 | -1.5411417129e-6 | -8.8065240738e-7 | -2.4217941203e-6 | 1.72e-17 |
| gg, μ² = 1 GeV² | renormalized | ε^-2 | +1.3179825846e-5 | +9.1130587275e-6 | +2.2292884574e-5 | 1.75e-16 |
| gg, μ² = 1 GeV² | renormalized | ε^-1 | -6.8598518119e-5 | -6.1238256033e-5 | -1.2983677415e-4 | 1.38e-15 |
| gg, μ² = 1 GeV² | renormalized | ε^0 | +1.1611595792e-4 | +2.2881121413e-4 | +3.4492717205e-4 | 3.14e-11 |
| gg, μ = m_t | bare | ε^-4 | +2.9533320978e-24 | +0.0000000000e+0 | +2.9533320978e-24 | 6.67e-24 |
| gg, μ = m_t | bare | ε^-3 | +2.2016310185e-7 | -9.8109031106e-152 | +2.2016310185e-7 | 7.39e-20 |
| gg, μ = m_t | bare | ε^-2 | -1.2713486109e-6 | +9.8872082926e-8 | -1.1724765280e-6 | 5.96e-18 |
| gg, μ = m_t | bare | ε^-1 | -8.6511344395e-6 | -1.8858360459e-7 | -8.8397180441e-6 | 1.70e-16 |
| gg, μ = m_t | bare | ε^0 | -3.2146763255e-5 | -1.2067129292e-6 | -3.3353476185e-5 | 4.95e-14 |
| gg, μ = m_t | renormalized | ε^-4 | +2.9533320978e-24 | +0.0000000000e+0 | +2.9533320978e-24 | 6.67e-24 |
| gg, μ = m_t | renormalized | ε^-3 | -1.5411417129e-6 | -8.8065240738e-7 | -2.4217941203e-6 | 1.07e-17 |
| gg, μ = m_t | renormalized | ε^-2 | -4.3952756080e-7 | +3.3489789568e-8 | -4.0603777123e-7 | 2.78e-16 |
| gg, μ = m_t | renormalized | ε^-1 | +3.7837205974e-6 | +3.5776752351e-6 | +7.3613958324e-6 | 3.64e-15 |
| gg, μ = m_t | renormalized | ε^0 | -7.6535067237e-6 | +1.3685894017e-6 | -6.2849173219e-6 | 3.15e-11 |

The ε⁻⁴ sums are zero within the released two-loop residuals; values like 1e-151 are binary64 zeros. Gg renormalized ε⁰ uses Budget A (Budget B in the table above).

**Not to add** (listed so they are never mistaken for hard quantities, GeV⁻²):

| channel, scale | UV-renormalized [\|M1\|²]_nl1 at ε⁰ | minus hard cross term | IR subtraction ε⁰ of the two-loop |
|---|---:|---:|---:|
| q q̄, μ² = 1 GeV² | -3.6896212251e-4 | -1.4186888474e-4 | -1.6862087524e-4 |
| q q̄, μ = m_t | -2.3318329771e-6 | +5.6600136430e-7 | -5.5876057760e-7 |
| gg, μ² = 1 GeV² | +2.2881121413e-4 | +2.2241598190e-4 | +2.2182477339e-4 |
| gg, μ = m_t | +1.3685894017e-6 | +1.9245204286e-6 | +1.3333119233e-6 |

## FINDING 1: normalization, verified numerically

An explicit Dirac-matrix tree computation (4×4 gamma matrices, spin sums by traces, explicit SU(3) colour sums, gg with physical transverse polarisations and the triple-gluon graph) at the event momenta gives:

| channel | Born with \|g_Htt\| = 1 | Born used by the assembly | rel. deviation | Born with a literal y_t = 1 (vertex 1/√2) | ratio |
|---|---:|---:|---:|---:|---:|
| q q̄ | +1.553736420514527e-3 | +1.553736420514527e-3 | -3.33e-16 | +7.768682102572632e-4 | 0.500000000000000 |
| gg | +2.745073616646905e-3 | +2.745073616646903e-3 | 4.44e-16 | +1.372536808323452e-3 | 0.500000000000000 |

The gg amplitude satisfies the Ward identity (ε₁ → p₁) to 3.26e-15 relative. So the package is normalized to |g_Htt| = 1 (y_t/sqrt(2) = 1), matching the public statements of `ONE_LOOP_SQUARED.md` and of the one-loop fixture; reading 'y_t = 1' literally would wrongly halve every value.

## FINDING 3: anatomy of the cross term 2Re⟨H1c|H1l⟩

**q q̄.** L_ren = P_ren M0 is pure octet, so the cross term equals Re P · Re X + Im P · Im X with X = 2⟨M0|A_ren⟩ at ε⁰:

| scale | P_ren | X = 2⟨M0\|A_ren⟩ | Re×Re | Im×Im | cross | Im×Im share |
|---|---|---|---:|---:|---:|---:|
| μ² = 1 GeV² | +4.543643e-02 -1.326291e-02 i | -5.233443e-03 -8.064365e-04 i | -2.377889e-4 | +1.069570e-5 | -2.270932e-4 | -4.7% |
| μ = m_t | +1.910331e-03 -1.326291e-02 i | -4.082625e-04 +1.596872e-04 i | -7.799166e-7 | -2.117918e-6 | -2.897834e-6 | 73.1% |

At μ = m_t the imaginary parts supply 73.1% of the q q̄ cross term: a real-only Born-projected oracle would miss it. Both parts agree with the complex independent holdout.

**gg.** Per helicity A_ren,0 = α M0 + A_⊥ (Gram metric). A colour-summed Born-projected check constrains only α:

| scale | Born-parallel part | Born-orthogonal part | orthogonal share of cross | orthogonal share of \|A\|² |
|---|---:|---:|---:|---:|
| μ² = 1 GeV² | +6.649022e-6 | -2.537898e-7 | -4.0% | 13.4% |
| μ = m_t | -3.903199e-7 | -1.656111e-7 | 29.8% | 78.6% |

The orthogonal (Born-blind) direction is tested only by in-repository one-loop routes; no independent external colour-resolved gg generator was run. This is not claimed as independently verified.

## Independent holdout

`holdout/independent_values.json` holds the 52 frozen independent values (Gemini 4 Neon; frozen-record SHA-256 in the file). Entries: 4 blocks × (h_nl1, 2Re⟨H0|H2⟩, 2Re⟨H1c|H1l⟩, 5 renormalized and 5 bare Laurent orders). Max |difference| 2.337e-17 GeV⁻², max |hard difference| / u_linear 1.010e-5. The holdout also supplies the gg Budget B values and the q q̄ Re×Re / Im×Im parts used above.

## Exactly once

- hard = released H^(2) (contains no <H1|H1> term) + the eps^0 x eps^0 cross term, once
- the q qbar n_l n_h subset of the cross term reproduces mixed_light_heavy_double_virtual (-1.590116099988e-6 GeV^-2): that package is contained and must not be added
- no factor 5 inside the package; n_l = 5 is applied once by the user
- minimal Becher-Neubert H^(2) with the minimal Becher-Neubert cross term only; no Catani mixing
- the un-subtracted renormalized square is reported only inside the Laurent sums, never added to the hard coefficient

## Required labels of the input releases (pinned)

- gg release labels: SHA-256 of the sorted-JSON label set = `12dd9a364bd1fee5b982117adff6dfaf8a8d1dfe2a1fff1740025b2b00dfe02b` (equal to the release's own pin; 14 labels in 3 groups).
- q q̄ release labels: SHA-256 of the 'Required public labels (verbatim)' section text = `a71c7bf54a28afeb432b8238947e72b0e141b1b26965b473c7b0fe3c4dd21694` (3 labels).
- Quoted verbatim (exact text, also in `results.json` `required_labels.quoted_exact_text`):

> archived500 kinematic point only; gg n_l^1 channel only (not an all-flavour or complete double-virtual result); MUST display explicit H^(2,gg,n_l^1) uncertainty budget split: 0.42770 x gate_B (exp|mu^2=1) / 0.42760 x gate_B (exp|mu=m_t) (0.428 x gate_B < 0.43 x gate_B) from the complete 443-graph two-loop amplitude (dominated by the 31-graph D0955 subtotal stability diagnostic booked once at 0.4275 x gate_B) vs 108.77 x gate_B (1.197355e-11 / 1.197340e-11 GeV^-2, 99.61% of total) from legacy public one-loop M^(1)(eps^1) master_abs_error[eps^1] = 2.836144581433942e-9, total u_lin = 109.20 x gate_B (1.202063e-11 / 1.202047e-11 GeV^-2). Pre-packaging hygiene fixes required: (1) repair string-slice truncation dropping 'e-11' in G4_M1_eps1_audit.reconstruction.*.harness_value, (2) format exact-zero strings as '0' instead of '0.000...e+40', (3) refresh orders eps^-4 and eps^-3 from 83494de0 so u_lin(eps^-3, mu^2=1) drops from 12.54 x gate_B to 5.96e-5 x gate_B.

> H^(2,gg,n_l^1) uncertainty, (A) certified 58-digit one-loop M1(eps^1) packet: baseline master + packet rounding 0.42770 x gate_B (exp|mu^2=1) / 0.427604 x gate_B (exp|mu=m_t) (one-loop master part < 1e-35 x gate_B); including the binary64 one-loop coefficient roundoff (5.94e-14 GeV^-2 at mu = m_t, transported from the published rounded absolute errors) 0.4816 / 0.4299 x gate_B, both < 0.50 x gate_B. Binary64 one-loop weights: no claim of high-precision numerator weights.

> H^(2,gg,n_l^1) uncertainty, (B) legacy benchmarks/renormalization/gg-heavy-mass-insertion/inputs.json packet (unchanged on disk): 109.20 x gate_B total = 0.428 x gate_B two-loop + 108.77 x gate_B (99.61%) from master_abs_error[eps^1] = 2.836144581433942e-9.

> **(c) 87/87 closure and H^(2,n_l^1)** (release-with-label): Independent first-principles UV (MSbar alpha_s with n_l light flavours + decoupling, on-shell top mass/Yukawa/wave function) and Becher-Neubert IR closure: all 8 pole components (eps^-4..eps^-1, Re/Im) below 1e-6 x B/(16 pi^2)^2 at mu^2 = 1 GeV^2 and mu = m_t (worst 6.3e-7 at eps^-1; the 1e-7 target is not met at eps^-1, limited by the 83 public inputs and within 0.005 sigma_lin). H reproduced to <= 4e-14 absolute (<= 0.002 sigma_comb) at both scales; RG evolution from mu^2 = 1 GeV^2 to mu = m_t matches the direct result within 0.02 sigma. sigma_lin is a linear sum of heterogeneous public tolerances and bounds (dominated by the topside-six tolerance), not a 1-sigma uncertainty.

The gg budget-split label above is met by the Budget A / Budget B table; the q q̄ labels hold unchanged for the two-loop part.

## Inherited shortcomings

- q qbar: D107-D110 own-precision stretch 1e-8 not met; X stretch 1e-11 not met; two public conventions inferred and confirmed by the pole closure; producer and review share the 83 public inputs (see the q qbar release).
- gg: the certified two-loop budget books the larger pre-erratum uncertainties of D0943/D0945/D0949/D0951; binary64 one-loop coefficient weights (no claim of high-precision numerator weights); gg two-loop bare and renormalized values store only 2Re<M0|M2>.
- one loop: shared binary64 IBP weights between the OneLOop and in-repository transport routes; library outputs stop at eps^0 for triangles, boxes and pentagons, so eps^1 and eps^2 come from mass-ray transport.
- 't Hooft-Veltman external states only (no CDR for the full n_l^1 term).

## Timing

- wall and CPU seconds of the table arithmetic of this build (rebuild of the assembly from stored public outputs, budgets, Born, checks) at the one stored event; recorded per run in timing_s_table_arithmetic_this_build and not compared on replay.
- Measured at packaging (CPU s): producer engine rebuild and 41 checks 1.01, finding1 dirac born 0.01, finding2 gg budgets released engine 0.30, finding3 cross anatomy 0.06.
- these are not timings for evaluating the double virtual at a new phase-space point; no general evaluation timing is claimed.
- Historical input solves, not repeated: qqbar two loop release: producer 3.57 CPU h, review 1.82 CPU h (the q qbar release's cpu_hours); gg two loop release: 443 graphs from 24 earlier public packages (costs recorded in those packages); one loop vectors: one_loop_squared campaign: transports 1.6 s / 15.2 s, exporter 38.9 s, builds 210 s + 8 min (ONE_LOOP_SQUARED.md Costs).

## Reach and what is not claimed

- no n_l^0 double-virtual count or value
- no general phase-space point
- no physical cross section; channels never added
- no new graphs: the 530 / 530 n_l^1 two-loop graphs are those of the two input releases

## Provenance

- `source/nl1dv.py` is the producer assembly. Substitutions: the scheme abbreviation written as two capital letters became 'tHV' (3 places: two comments and one output string); the one-step directory attribute after .resolve() became .parents[0] (identical path). Producer source SHA-256 `9254731b8dceeb4d1398625ef3cc615882cf9a94d79e69f6c8b56d0cfa3fbf3f`.
- verify.py loads source/nl1dv.py and points its pinned-file root at the repository root; nothing else in the producer module is changed at run time.
- Not shipped: the producer's own tests (equivalent tests run in verify.py: frozen headline, pins, exactly once, channels, 8 producer negative controls); the producer's 21 pinned copies of public files: verify.py reads them in place from the repository and checks every SHA-256 against source/pins.json; producer meta and checkpoint records (their values are identical to the frozen headline).
- Public inputs: q q̄ release 8d06f8e5, gg release ebfed050; all input trees are identical at the producer base 671ab890 and the release base 6d9abe0c.

## Files

| file | role |
|---|---|
| `verify.py` | portable verifier and release layer (rebuild, checks, negative tests) |
| `results.json` | public machine output: headline, budgets A and B, findings, Laurent detail, holdout comparison, labels, checks |
| `release_meta.json` | conventions, unmet items, scope, provenance (merged into results.json) |
| `source/nl1dv.py` | producer assembly |
| `source/results.json` | frozen producer headline |
| `source/pins.json` | SHA-256 and git blobs of the 21 public inputs |
| `holdout/independent_values.json` | frozen independent values |
| `MANIFEST.sha256` | hashes of the files above |
