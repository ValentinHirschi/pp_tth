# Subintegrating a closed light-quark loop on an exchanged gluon

The native qq̄ graph D108 and gg graph D1032 each have five separately attached external particles, eight internal propagator factors and seven distinct denominators. The loop momenta can be changed by a unit-determinant integer transformation to the light-quark momentum `l` and the exchanged-gluon momentum `q`. The closed light loop has denominators `l²` and `(l−q)²`. Two gluon edges carry the same `q²`. Four other one-loop lines retain their labelled shifts and masses. The qq̄ graph has two massive top lines, and the gg graph has four. The raw HEPKit edge data and both orientations are preserved in [the graph fixture](two-loop-bubble-graphs.json).

| Channel | Modern HEPKit graph | Light-quark edges | Two gluon edges | Four outer spectators |
|---|---|---|---|---|
| qq̄ | D108, `5fc4953de640d93c3a63d5e6da35d5b3` | 9, 10 | 8, 11 | 5, 6, 7, 12 |
| gg | D1032, `fa4a7007a40e8c954e717b493305bcea` | 11, 12 | 9, 10 | 5, 6, 7, 8 |

The coupled single-light-trace inventories contain 36 such routed insertions among 56 qq̄ graphs and 166 among 332 gg graphs. Four qq̄ and twenty gg graphs satisfy the five-distinct-outer-denominator, five-attachment, zero-bridge selection. These are graph counts under the recorded generator filters. They include lower-topology insertions whose remaining scalar integral can be scaleless. The reported numerical target is one explicitly routed pentagon in each channel.

## D-dimensional tensor

With the coupling stripped, raw measure `dᴰl/(i π^(D/2))`, `D=4−2ε` and `T_F=1/2`, the two gluon propagators surrounding the vacuum polarization give

```text
B(q²) = Γ(ε) Γ(1−ε)² / Γ(2−2ε) × (−q²−i0)^(−ε)
c(D)  = −2(D−2)/(D−1)
Dμν   = T_F n_l c(D) B(q²) [gμν/q² − qμ qν/(q²)²].
```

The sign includes the fermion loop. Each scalar function is evaluated with the complex phase `exp(+iπε)` for timelike `q²`. The two effective indices are `1+ε` and `2+ε`. The example independently integrates the Feynman-parameter Dirac trace with integrand `−8 Γ(ε) x(1−x)[−q²x(1−x)−i0]^(−ε)`. Checks use five massless flavours and one allowed massive top species. At the first archived production event both spacelike and timelike outer momenta are tested against the original native propagators and the residual tensor contracted with two independent four-vectors. The timelike sample has nonzero extra-dimensional components.

## Full two-loop quadrature

The scalar metric target is `1/[l²(l−q)² q² ∏Pᵢ]`. Its rank-two companion has an additional numerator `(q·v)(q·w)` and an additional inverse `q²`. The direct reference constructs the first and second Symanzik polynomials from the two- and three-row minors of the full seven-denominator matrix. It integrates all six projective parameters and obtains the rank-two moment from the inverse of the full two-loop Gaussian. The subintegrated calculation analytically removes two parameters and integrates the remaining four. Both use an off-shell Euclidean deformation of the labelled external momenta with physical mass assignments, sampled at `ε=1/4` and `1/8`. The choice makes both integrations convergent.

One comparison holds the outer quadrature fixed to isolate the inner integration. A second direct calculation reverses the four spectator labels and changes the integration order to produce a different grid. The recorded runtimes compare the two single-threaded Rust integrators at the same outer order. They depend on their respective quadrature rules. The output records the matched-grid differences, the independent-grid differences and the change under outer-order refinement. The remaining soft corners of the massless qq̄ tails dominate that channel's uncertainty. See [the numerical results](two-loop-bubble-insertion.json) and the [full polynomial reference](../examples/two_loop_bubble_insertion/quadrature.rs).

| Channel | ε | Metric scalar | Longitudinal moment | Independent-grid relative differences, metric / longitudinal | Matched-order direct / reduced wall time |
|---|---:|---:|---:|---:|---:|
| qq̄ | 1/4 | 0.96020 | 0.01312 | 1.53 × 10⁻⁵ / 4.81 × 10⁻⁴ | 0.807 s / 0.00777 s |
| qq̄ | 1/8 | 1.18180 | 0.02221 | 4.71 × 10⁻⁸ / 1.04 × 10⁻⁴ | 0.820 s / 0.00784 s |
| gg | 1/4 | 0.29897944 | −0.00697247 | 1.18 × 10⁻⁸ / 1.24 × 10⁻⁷ | 0.813 s / 0.00776 s |
| gg | 1/8 | 0.35827224 | −0.00735733 | 5.23 × 10⁻⁹ / 1.26 × 10⁻⁷ | 0.852 s / 0.00817 s |

## A physical six-denominator master

Pinching the distinct `X=q²` line of D108 removes both duplicated gluon factors. With `K=q+p1` and `L=−l`, the remaining denominators of the published penta-bubble T2 are exactly D108 edges 12, 7, 5, 6, 10 and 9. This section uses the raw scalar integral `I111111` and the authors' canonical normalization `I18=(1−2ε) ε³ (mH²+v12) v15 I111111`. Their two loop measures, propagators and physical benchmark points are specified in Eqs. (3.4), (3.5) and section 6. [Febres Cordero et al.](https://arxiv.org/pdf/2312.08131)

Define `S=−v15=2p2·pt`, `U=−v34=2p1·ptbar`, `Δ=mH²+v12=(pt+pH)²−mt²` and `s=v45=(p1+p2)²`, with the physical positive-energy momenta. At the massless soft corner `K=−p2`, the fourth denominator tends to `Δ` and the inner bubble has timelike virtuality `s`. Freezing this spectator leaves a triangle with Feynman polynomial `z(mt²z+S y)`. The substitutions `r=y+z` and `u=z/r` give independent endpoint factors `r^(−1−2ε)` and `u^(−1−ε)`. The triangle's leading term is `−1/(2 S ε²)`.

After subtracting that triangle divided by `Δ`, the remaining simple collinear pole at `K+p2=x p2` has coefficient `[log(Δ/U)−iπ]/(S Δ)`. The timelike bubble supplies a second contribution to the absorptive part. Expanding the gamma functions in the raw measure fixes the following two canonical coefficients.

```text
I18[0] = 1/2
I18[1] = log[U sqrt(mt²)/(S Δ sqrt(s))] − γ_E + 3πi/2 .
```

The native formula evaluates the real and imaginary parts at the published AMFlow point s0 and all four independently tabulated physical points s1–s4. Their quoted values and measured differences are recorded in [the numerical results](two-loop-bubble-insertion.json). A change of convention by `exp(2γ_E ε)` shifts the real weight-one coefficient by `+γ_E`. The finite part of the full seven-denominator on-shell pentagon requires further outer integration.

## Replay

Run the example from the project root with `cargo run --release --locked --example two_loop_bubble_insertion`. To select the graph witnesses from freshly generated inventories, pass `-- --inventory QQ.jsonl GG.jsonl` to the same command. The input also accepts the full native family exports `QQ.json GG.json`. Inventory counts reflect the selected input.
