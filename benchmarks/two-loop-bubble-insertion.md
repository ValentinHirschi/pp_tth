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

The native formula evaluates the real and imaginary parts at the published AMFlow point s0 and all four independently tabulated physical points s1–s4. Their quoted values and measured differences are recorded in [the numerical results](two-loop-bubble-insertion.json). A change of convention by `exp(2γ_E ε)` shifts the real weight-one coefficient by `+γ_E`.

## A signed finite scalar with all seven lines present

The two native qq̄ graphs D108 and D109 dress different gluons of the same five-line outer graph. Its propagators coincide individually with the published one-loop T0 slots. In T0 order, the native edge lists are `[7,5,6,(8,11),12]` for D108 and `[(8,11),6,5,7,12]` for D109. The internal quark pair 9,10 remains active in both graphs. The example checks all shifts, masses, graph IDs and the doubled slot at fixed external labels. [Graph fixture](two-loop-bubble-graphs.json)

For the numerator `μq²=−q_perp²`, the Gaussian integration over the transverse components of the outer loop yields `−ε` times the same scalar in `6−2ε` dimensions. The massless inner bubble has residue `+1` at its UV pole. Consequently, the full raw two-loop finite coefficient is exactly `−I₅^(6)`; all five outer lines have unit powers in this limit. The paper defines `Mu11=q_perp²`, giving the independent relation `−I₅^(6)=−I18,T0[ε³]/sqrt(Δ5)`. The physical root is `+i sqrt(|Δ5|)`. Couplings, colour and the vacuum-polarization trace multiply this scalar separately. [T0 definitions in Appendix C](https://arxiv.org/pdf/2312.08131)

For the direct physical integral, fix the two massive Schwinger parameters to `t,1−t`, and call massless T0 parameters 1,4,5 `a,b,c`. In this gauge the graph polynomials are

```text
U = 1+a+b+c
F = M − A a − B b − s a b + C c
M = mt² − mH² t(1−t)
A = (mH²+v12)(1−t)     B = (mH²+v23)t
C = −v15 t − v34(1−t)   s = v45 .
```

The projective density for `−I₅^(6)` is `1/[U(F−i0)²]`. Two parameters integrate exactly. With `X=M−Bb`, `H=A+sb`, `K=1+b`, and `L(x,y)=[log(x−i0)−log(y−i0)]/(x−y)`, the remaining integrand is `[L(X,−HK)−L(X,CK)]/(H+C)`. The quadrature splits at the physical zero of `X` and both possible zeros of `M`. Interchanging `a,b` gives a different grid on the same integral.

At s2 both native graphs give **−0.004802904858 − 0.004769674165 i**. The direct order-128 calculation takes 1.4–3.5 ms per point on this machine. At s0–s4, both parameter orders agree with the external T0 weight-three benchmark within 2.82 × 10⁻¹¹ relative complex norm. An independent transport of all 18 T0 masters from s0 to s2 reproduced the published weight-three value of I18 within 2.13 × 10⁻²⁸. With the test tensor `μq²gμν`, the light-quark trace and its five-flavour colour factor multiply the raw result by `T_F n_l (D−1)c(D) → −10`. This gives **+0.04802904858 + 0.04769674165 i** per insertion for this specified contraction. [Physical integral benchmark](two-loop-qq-pentagon-finite.json)

The ordinary scalar with numerator one also admits a physical check at `ε=−1/3` (`D=14/3`). Its effective dressed line has index `2/3`, and the projective power of `U` vanishes. The native code integrates the resulting `(F−i0)^(−7/3)` in two orders, using the elementary antiderivatives or an Euler beta integral. At s2 the resulting raw values are **−0.021983300385 − 0.020482537323 i** for D108 and **−0.030904708172 − 0.029043581541 i** for D109. The two methods agree within 3.2 × 10⁻¹² across all ten graph–point combinations. [Native causal integration](../src/two_loop/bubble_insertion/physical_pentagon.rs)

## The ordinary scalar through its finite Laurent coefficient

At general `−1/3 < ε < 0` the projective density is proportional to `b^ε U^(1+3ε) (F−i0)^(−3−2ε)`, with the dressed propagator labelled `b` in each placement. Integrating the sum and ratio of the other two massless parameters leaves the following two-dimensional integral. Each complex power and Gauss function uses the lower boundary value indicated in the formula.

```text
G(ε) = Γ(ε) Γ(1−ε)² / Γ(2−2ε)
w(x,y) = (y−i0)^(−2−2ε) ₂F₁(2+2ε,−ε;1−ε;1−(x−i0)/(y−i0))
I(ε) = −G(ε) Γ(3+2ε) / [Γ(1+ε)(2+2ε)(−ε)]
       × ∫₀¹ dt ∫₀^∞ db (bK)^ε [w(X/K,−H)−w(X/K,C)]/(H+C).
```

The endpoint at small `|ε|` controls the numerical error. For example, splitting only at the physical threshold gave D108 `−4.05877−1.01747i` at ε=−0.025 with order 192 and `−4.08433−1.01236i` with order 256. Those values differ by 0.62%. The calculation therefore also partitions at each crossover of monomials of `F` and `U`, integrates across separated scales logarithmically and resolves the two sides of each cut separately. Seven lower-boundary Gauss-function values have independent 70-decimal reference controls. [Fractional-index integration](../src/two_loop/bubble_insertion/physical_pentagon/fractional.rs)

The three soft triangles and the two residual beam-collinear regions give the triple and double poles analytically. For D108, with `S=−v15`, `U=−v34`, `Δa=mH²+v12`, `Δb=mH²+v23`, the triple pole is `[−1/(8UΔb)+1/(2SU)−1/(2SΔa)]/s`. D109 interchanges `S,U` and `Δa,Δb`. The double pole includes the timelike phases of the soft triangles and the two collinear logarithms. After removing these poles from `ε³I(ε)`, the value and slope of `(ε³ I−R₋₃−ε R₋₂)/ε²` at zero give the single pole and finite part. Both polynomials and rational functions are fitted over several negative-ε windows. [Analytic pole coefficients](../src/two_loop/bubble_insertion/physical_pentagon.rs)

| Graph at s2 | Triple pole | Double pole | Finite ordinary scalar, numerical estimate |
|---|---:|---:|---:|
| D108 | +6.22346 × 10⁻⁵ | −7.40919 × 10⁻⁵ − 5.40401 × 10⁻⁴ i | **−0.010228 − 0.009895 i** |
| D109 | +4.28293 × 10⁻⁵ | +4.64810 × 10⁻⁶ − 7.02971 × 10⁻⁴ i | **−0.012002 − 0.013431 i** |

Each order-256 calculation used 39,911,424 quadrature nodes across 29 regulator values from −0.21 to −0.032, taking 7.93 s for D108 and 8.97 s for D109. At ε=−0.032 the order-216 and order-256 raw results differed by at most 2.45 × 10⁻⁷ in relative complex norm. Degree 5–7 polynomial fits on both of those grids over four windows ending at −0.05 or −0.06, together with twelve rational fits, give an empirical spread of **±2 × 10⁻⁵ per component** around the quoted finite estimates. Including the deliberately coarser degree-four fits raises the maximum deviation to 1.17 × 10⁻⁴. The highest-degree rational fit on the widest window supplies the central values. [Regulator samples, refinements and held-out fits](two-loop-qq-pentagon-laurent.json) · [Independent rational extrapolation](fit-two-loop-qq-pentagon.py)

These are the seven-denominator, unit-numerator integrals with two raw loop measures and reference scale μ²=1 in the published s2 units. The independent published T0 comparison applies specifically to the finite extra-dimensional moment above. A helicity amplitude also requires contraction with the remaining graph numerator and assembly across graphs.

## Replay

Run `cargo run --release --locked --example two_loop_bubble_insertion` for the graph and direct two-loop tests. To select witnesses from freshly generated inventories, pass `-- --inventory QQ.jsonl GG.jsonl`. The input also accepts the full native family exports `QQ.json GG.json`. Inventory counts reflect the selected input.

Run `cargo run --release --locked --example two_loop_qq_pentagon_finite` for the T0 moment and the ε=−1/3 checks. Run `cargo run --release --locked --example two_loop_qq_pentagon_laurent` for the general-ε samples and Laurent fits. The latter writes JSON to standard output. Run `python -B benchmarks/fit-two-loop-qq-pentagon.py` for the rational fits to the recorded samples, optionally passing a replacement JSON path.
