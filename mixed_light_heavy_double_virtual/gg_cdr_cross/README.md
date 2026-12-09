# CDR gluon one-loop mixed cross at ε¹

This directory releases the **CDR** coefficient [ε¹] X with **X = 2⟨M₁,l|M₁,h⟩** for gg → t t̄ H, per unit n_l n_h. M₁,l is the one-loop amplitude with a closed massless-quark loop and M₁,h the one with a closed top loop. The light amplitude is conjugated. It extends the parent package's HV table (release `2e1eae1`) by the exact contributions of the 2−2ε gluon polarization states. The full gluon two-loop D_lh at ε¹ and the full CDR one-loop square |M₁|² are **not** part of this result. [Parent package](../README.md) · [Product](fixtures/gg-cdr-positive-cross.json)

**Units and normalization.** Values are in GeV⁻² and include two explicit factors 1/(16π²), with g_s = 1 and y_t/√2 = 1. Multiply by (16π²)² for the α_s/(4π) coefficient. They sum external spins and colours without averaging; the gg average is 1/256. All columns are **per unit n_l n_h**. The physical flavour point (n_l, n_h) = (5, 1) multiplies the cross by **5** (`physical_2Re_times_5` in the product). Re X enters the physical square. Im X records the orientation: 2⟨H|L⟩ = (2⟨L|H⟩)\*, with conjugation coefficientwise at real ε on the +i0 sheet. Both orientations are stored.

## Result

With c = (4/3)T_F/(16π²) = 1/(24π²) and W₀ = −c/2 = −1/(48π²):

- bare = minimal hard: **X_CDR[1] = X_HV[1] + W₀ ΔC₁**
- 5F UV: **X_CDR,UV[1](μ) = X_HV,UV[1](μ) + W₀ ΔC₁ + c ΔV₂(μ)**

Here ΔC₁ is the ε¹ CDR−HV projection of the heavy amplitude onto the light colour-commutator current J_c [Tᵃ,Tᵇ], and ΔV_k is the ε^k CDR−HV part of V = 2⟨B|M₁,h⟩. In 5F decoupling M₁,h is finite with equal bare, UV and hard values, and Z₁[h] = 0. The light amplitude is W(ε,μ) J_c [Tᵃ,Tᵇ] for every external state, so only the n = −2ε equal-axis states contribute to ΔC₁. ΔV collects the single-axis states (multiplicity ∝ n), the equal-axis states (n) and the ordered unequal-axis pairs (n(n−1) = 2ε + 4ε²). The unequal-axis pairs contribute only in the two Compton classes. ΔC₁ needs M₁,h through ε⁰ on the extra axes; ΔV₂ needs it through ε¹, together with the ε² unequal-pair spin term times the ε⁰ loop.

| Event | μ² (GeV²) | Scheme | Re X_CDR[1] | Im X_CDR[1] (2⟨L\|H⟩) | ×5 physical Re | CDR−HV shift (Re, Im) | Conditional δ |
|---|---|---|---:|---:|---:|---|---:|
| 500 GeV | 1 (primary) | bare = minimal hard | +5.44026846e−7 | +2.05562232e−8 | +2.72013423e−6 | +2.22072e−8, −4.63762e−9 | 1.10e−14 |
| 500 GeV | 1 (primary) | 5F UV | +1.58718706e−5 | +5.02051903e−8 | +7.93593530e−5 | +5.54273e−6, +2.74247e−9 | 1.54e−14 |
| 500 GeV | m_t² (aux) | bare = minimal hard | +1.55267888e−8 | +1.00404317e−7 | +7.76339440e−8 | +2.22072e−8, −4.63762e−9 | — |
| 500 GeV | m_t² (aux) | 5F UV | +5.27260923e−7 | +9.05893568e−8 | +2.63630462e−6 | +3.93687e−7, −2.11640e−10 | — |
| 1 TeV | m_t² (primary) | bare = minimal hard | −1.54431842e−8 | +1.89786040e−8 | −7.72159209e−8 | +6.24343e−10, +1.82517e−9 | 2.19e−12 |
| 1 TeV | m_t² (primary) | 5F UV | +6.23298788e−8 | +2.44930712e−8 | +3.11649394e−7 | +4.85060e−8, +6.85787e−9 | 2.20e−12 |
| 1 TeV | 1 (aux) | bare = minimal hard | +1.02483693e−7 | +1.57378212e−7 | +5.12418464e−7 | +6.24343e−10, +1.82517e−9 | — |
| 1 TeV | 1 (aux) | 5F UV | +2.34923339e−6 | +6.57717877e−7 | +1.17461670e−5 | +7.15108e−7, +1.31338e−7 | — |

The archived 500 GeV event has m_t = 173.3 GeV. The 1 TeV event uses the authors' kinematics with m_t = 175 GeV. The primary rows add the shift to the released HV values unchanged. The auxiliary rows use the exact scale law at fixed momenta, with ℓ = ln(μ'²/μ²): X_bare[1](μ') = X_bare[1](μ) + 2ℓ X_bare[0](μ), V₂(μ') = V₂(μ) + ℓV₁(μ) + ℓ²V₀(μ)/2, and X_UV[1] = X_bare[1] + cV₂. ΔC₁ and ΔV₁ are scale independent, and ΔV₂(μ') − ΔV₂(μ) = ℓ ΔV₁. The isolated cross is unchanged by CDR through ε⁰, because every extra spin multiplicity is O(ε). The HV numbers and the CDR mixed double virtual through ε⁰ in the parent package are untouched.

| Event | ΔC₁ | ΔV₁ | ΔV₂(μ²=1) | ΔV₂(μ=m_t) |
|---|---|---|---|---|
| 500 GeV | −1.05204733e−5 + 2.19703240e−6 i | −1.18297857e−4 − 6.78699447e−8 i | +1.30764915e−3 + 1.74812737e−6 i | +8.79925236e−5 + 1.04838495e−6 i |
| 1 TeV | −2.95776904e−7 − 8.64658956e−7 i | −1.52860470e−5 − 2.85449359e−6 i | +1.69240072e−4 + 3.06777938e−5 i | +1.13417499e−5 + 1.19209687e−6 i |

Class-by-class values, the Compton colour split (symmetric {Tᵃ,Tᵇ} and commutator [Tᵃ,Tᵇ]) and the box sector split are in the product.

## Uncertainty and qualifications

Each δ is the radius of a disc in the complex plane, with sources added in absolute value. The CDR−HV shift contributes 5.9e−18 (bare) and 3.2e−16 (UV) GeV⁻² at 500 GeV, and 8.4e−22 and 4.5e−19 at 1 TeV. Its sources are the box quadrature (N=200 vs 160 and a contour change), the triangle-S quadrature, the spread between the Clifford and Weyl routes for ΔC₁, and the spread between native pre-IBP and route-one ΔV₂. The checker recomputes every sum from the archived components. The rest of δ is the released HV radius. That radius is dominated by the parent's lower-order numerator holdout model: 1.05e−14 of 1.10e−14 at 500 GeV and 2.19e−12 of 2.19e−12 at 1 TeV.

- **Conditional HV ε² numerator holdout.** The HV radii omit the ε² heavy-numerator holdout, which has never been measured. At 1 TeV the lower-order holdout reached 332 one-ulp responses; a similar ratio at this order could make the error comparable to the quoted UV radius. A separate diagnostic (`milestones/gg-hv-heavy-v2-numerator-holdout.json`) was not available at release. Integrate it when it lands. The isolated shifts do not depend on it.
- **Auxiliary scale.** Only three things were measured there: the box N200/N160 and contour spreads, and the native pre-IBP spread. Their c-weighted values are 1.4e−17 and 1.0e−15 GeV⁻² at 500 GeV (μ=m_t) and 5.6e−22 and 7.5e−19 at 1 TeV (μ²=1). No HV radius exists at the auxiliary scale, so no CDR radius is quoted there.
- **Physical blind spot.** W₀ and c are real. A heavy-sheet error confined to the shifts therefore leaves the physical real part unchanged, and only the oriented imaginary part detects it.

## Independent evidence

The shifts share only event kinematics with the HV chain: no native masters, reductions or spinors. The checks are listed with their shared inputs.

- **Route 1, integer-D Clifford.** Explicit D = 4…9 Clifford matrices with Tr 1 = 4, axial-gauge gluon states, Gell-Mann colour sums and Feynman-parameter integrals for the 20 non-box graphs. The six boxes use the analytic-ξ form. The D = 7, 8, 9 holdouts agree to 1.9e−15 or better. [routes/step2](routes/step2_clifford_20graphs.py) · [routes/step3](routes/step3_box_6graphs.py)
- **Weyl route to ΔC₁.** Four-dimensional chiral spinors with the analytic extra-axis contraction (−2 for an odd number of gluon vertices between the contracted slots, 0 for an even number). It agrees with route 1 per class to 2.2e−14 at 500 GeV and 2.1e−14 at 1 TeV. It shares the loop-factor integrators and the n = −2ε convention with route 1. [routes/step5](routes/step5_assemble_and_verify.py)
- **Native pre-IBP route to ΔV.** Native numerator polynomials for all 26 graphs, exported before scalar reduction, are integrated independently. They agree per class with ΔV₁ and with ΔV₂ at both scales to 5.2e−9 at 500 GeV and 7.5e−11 at 1 TeV. The archived quadrature is N=128. The route shares kinematics and the Python quadrature helpers with route 1. [routes/step4](routes/step4_native_preibp_crosscheck.py)
- **Anchors against released HV and earlier CDR data** ([cdr_cross.py](cdr_cross.py)):
  - W₀ Σ₂₆ C_HV[0] reproduces the released X_HV[0] to 2.2e−10 and 8.1e−14 relative.
  - W₀ C_HV[1] + W₁\* C_HV[0] reproduces X_HV[1] to 1.2e−10 and 8.3e−14. The unconjugated light factor misses by 31% and 235%.
  - Σ V_HV reproduces the released native Born–heavy projection through ε² to 8.6e−12.
  - ΔV₁ reproduces the earlier native evanescent value in `../fixtures/cdr.json` to 7.7e−14 and 1.6e−12. This last check covers only the 26-graph sum.
- **Rebuild in this release.** The standard-library checker rebuilds every non-box piece from the archived spin polynomials. It splits them into the 4D part, the n-linear sectors and the n(n−1) sector. The loop factors come from the four-dimensional projections; the two triangle-S factors come from a 2×2 solve. The rebuild reproduces route 1 to 3.5e−14 at both scales and both orders. The same loop factor reproduces the Born and light projections. The light self-overlap obeys 2⟨J_c|J_c⟩ ∝ 1 − ε exactly, the four-dimensional count Σ|e₁·e₂|² = 2 against one equal extra axis times n. The two-scale law holds in every route by construction, so it checks only scale bookkeeping.
- **Structural zeros.**
  - The census is 26 graphs in seven classes: open-H 6, Compton R1 4, Compton R2 4, triangle R1 2, triangle R2 2, triangle S 2, box 6. It matches both the upstream graph reports and the native export.
  - All J_c and non-Compton ε² terms vanish (≤ 6.9e−16 relative), as do the symmetric-colour J_c overlaps.
  - The box unequal-axis sector and the one-extra-axis box ΔC₁ are exactly 0.
  - The exact SU(3) metric gives [Tᵃ,Tᵇ]·{Tᵃ,Tᵇ} = 0 and ‖[Tᵃ,Tᵇ]‖² = 12.
  - The state count (2+n)² = 4 + 4n + n + n(n−1) holds.
- **Light-factor tensor structure, not a Ward test.** [light_tensor.py](light_tensor.py) uses its own D = 6 and D = 7 Clifford algebras. It evaluates the full vector T^ρ(e₁,e₂) of the massless triangle numerator in every index (q⁰ and q² parts, three Feynman points, both fermion flows) and of the three-gluon vertex.
  - Orthogonal 4D, one-extra-axis and unequal-extra-axis pairs give exactly 0.
  - Every equal-axis pair, 4D or extra, gives the identical vector in span(p₁,p₂).
  - Reversed flow gives exactly the negative, so only [Tᵃ,Tᵇ] survives.
  - A non-axial state paired with an extra axis gives a large nonzero result, which shows the zero tests are sensitive.

  The all-D statement follows from covariance of tensors built from g, p₁, p₂. [Tensor report](fixtures/light-tensor.json)

**Numerical corruption controls.** Nineteen corruptions are each applied to the physics inputs, and every one is refused by at least one anchor. The anchors are the HV normalization and orientation, ΔV₁ against cdr.json, native pre-IBP, the Weyl route, the scale law, the published-minus-anchored shift and the HV UV identity. In each refusal the worst failing anchor exceeds its tolerance by at least 5e7.

| Group | Corruptions |
|---|---|
| Signs and normalization | W₀ sign, c sign, missing interference factor 2 |
| Multiplicities | n = +2ε; n² instead of n(n−1); unequal-axis pairs omitted |
| Orientation and sheet | unconjugated light factor; heavy sheet flipped everywhere or only in the shifts; opposite orientation published |
| Missing pieces | box, open-H or Compton-R1 class dropped; symmetric colour dropped from ΔV; symmetric projection used for ΔC₁; ε¹×ε¹ second-order term dropped; HV published as CDR |
| Depth and scale | ΔV₁ used for ΔV₂; scale labels swapped |

The unconjugated light factor leaves the published shift unchanged, because only the real W₀ enters it. The HV orientation anchor refuses it. [Controls with changes and failing gates](fixtures/gg-cdr-positive-cross.json)

## Reproduction and timings

From the repository root, with Python ≥ 3.11 and the standard library:

```sh
mixed_light_heavy_double_virtual/gg_cdr_cross/regenerate.sh /tmp/gg-cdr-cross            # assembler, tensor check, tests, CLI refusals, manifest
mixed_light_heavy_double_virtual/gg_cdr_cross/regenerate.sh /tmp/gg-cdr-cross --routes   # also replays the four NumPy routes
```

The `--routes` replay requires NumPy and runs each route as one process with one BLAS/OpenMP thread. Every non-timing field must match the archived route outputs. The product rebuilt from the replayed outputs must then be byte-identical. [Measured timings](fixtures/replay-times.json)

The timings are kept separate by stage. The native pre-IBP export was measured once by the producer and is not replayed here: 12.9 s and 11.1 s wall per event through the Symbolica-enabled build, with a pre-built binary. The producer's own four-step Python replay took 76.7 s, with a largest child peak RSS of 30 808 KiB in step 5. The release replay times measured in a clean `git archive` are in `replay-times.json`.

The [manifest](fixtures/manifest.json) pins the producer handoff digest, the public pin `e75807f`, the HV release, the upstream inputs, all sources and the fixtures.
