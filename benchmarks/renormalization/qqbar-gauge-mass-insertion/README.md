# Quark-channel gauge mass insertion and two-loop UV additions

At the archived 500 GeV event, the bare HV interference `2⟨B|D M¹_gauge⟩` at ε² is **−0.08445030 + 0.17156448i GeV⁻²**, with a modeled absolute uncertainty of **1.79×10⁻⁶ GeV⁻²**. The bare central amplitude and its internal-top-mass insertion are available from ε⁻² through ε² at both 500 GeV and 1 TeV. The following finite counterterm additions include every term of the pure-gauge and unit-heavy-flavour monomials. Obtaining the corresponding renormalized two-loop interference also requires a bare two-loop amplitude. The input and total fields for that amplitude are null in this benchmark. [Signed coefficients, errors and provenance](golden.json)

| Event | Finite gauge UV addition, GeV⁻² | Conditional absolute error | Finite unit-`n_h` UV addition, GeV⁻² | Conditional absolute error |
|---|---:|---:|---:|---:|
| 500 GeV | −0.0162213828962 + 0.000996041554394i | 3.803×10⁻¹¹ | 0.00129118577108 + 0.000323520136884i | 1.481×10⁻¹² |
| 1 TeV | −0.0000165810152805 − 0.000000994020414070i | 3.653×10⁻¹² | 0.000000712558342419 + 0.000000427507418984i | 1.468×10⁻¹³ |

## Mass convention and projection

Write the internal top mass as `M=m(1+δ)`. The insertion `D=m∂/∂M|M=m` extracts the linear term in δ in the integrand, with external momenta, external spinors at the on-shell mass m, unit Htt and QCD couplings, μ and helicity phases fixed. Varying the external on-shell event as m changes would also differentiate the external states. For a loop denominator `Δᵢ(M)=(k+rᵢ)²−M²+i0`, the insertion in `Δᵢ(M)^(−aᵢ)` is `+2aᵢm² Δᵢ(m)^(−aᵢ−1)`. A tree top propagator contributes `+2m²/(q²−m²)` times its central graph. The numerator derivative uses Lagrange weights at fixed denominators. The comparison acts on the full integrand before integration. [Native mass insertion](../../../src/contraction/polynomial/mass_insertion.rs)

The signed HV interference sums the 16 four-dimensional helicities and SU(3) colours without averaging. The Born state has only an octet component of squared colour norm two, giving `4 Σₕ Bₕ* Xₕ,octet`. The real part enters the physical interference. The dimensionless one-loop integral uses `dᴰk/(iπᴰ⁄²)`, D=4−2ε and the prefactor `−(e^γ μ²/m²)^ε/(16π² m)`. UV terms use `1/(16π²)` per loop with on-shell top mass, Yukawa and residue and the top-decoupled strong coupling. The gauge two-loop pole and finite entries here refer to this HV counterterm addition. CDR would require the evanescent external-spin terms. [UV operator](../../../src/renormalization/two_loop.rs)

| ε power | Bare `2⟨B\|D M¹_gauge⟩` at 500 GeV, GeV⁻² | At 1 TeV, GeV⁻² |
|---|---:|---:|
| −2 | −5.46307938×10⁻⁵ | −1.32486944×10⁻⁶ |
| −1 | 1.54673275×10⁻³ + 1.57694878×10⁻⁴ i | 2.09762430×10⁻⁵ + 1.10412875×10⁻⁶ i |
| 0 | −1.35036935×10⁻² + 5.30688390×10⁻³ i | −3.01166596×10⁻⁵ + 2.41837686×10⁻⁶ i |
| +1 | 4.78421664×10⁻² − 4.64342841×10⁻² i | 5.61193476×10⁻⁵ − 1.24583476×10⁻⁶ i |
| +2 | −8.44502971×10⁻² + 1.71564476×10⁻¹ i | −6.92173370×10⁻⁵ − 5.03506155×10⁻⁶ i |

In ascending ε order the derivative’s modeled absolute uncertainties in GeV⁻² are `[3.192e−17, 9.010e−16, 2.122e−14, 1.883e−10, 1.791e−6]` at 500 GeV and `[2.042e−17, 2.978e−16, 2.474e−15, 1.396e−11, 1.335e−7]` at 1 TeV. These set the useful precision of the central values in the table.

## Scalar orders and physical points

Both bare `M¹_gauge` and `D M¹_gauge` must reach **ε¹ at both events** for the finite gauge UV addition. Their counterterms start at ε⁻¹. Dropping either ε¹ input preserves the known UV poles and makes the finite value unavailable. The 500 GeV central coefficient at ε² is −0.113478651146 − 0.009611991285i GeV⁻² with a modeled absolute uncertainty of 1.67×10⁻⁶. Every previously available bare coefficient and every gauge and heavy UV coefficient agrees bit for bit with the December 8 receipt. [Master demands and individual terms](native-report.json.gz)

At 500 GeV, m=173.3 GeV and μ=1 GeV. The native mass-ray transport supplies all 33 ordered quark-channel masters through ε². Across all 1,184 exact rational target rows, the minimum Laurent valuation by local master line count is −1, −1, 0, 0, 0 for one through five lines, respectively. Only elementary tadpoles and bubbles can need ε³. Eleven elementary columns have checked ε³ coefficients. The combined gauge central and derivative each use nine, at zero-based columns 0–7 and 10. The native report records the canonical sector hash, first reduced weight power and highest scalar order for each column and operator part. It separately checks the highest order for pre-cancellation numerator sensitivity. The combined central and derivative require the same nine elementary columns under both tests. The transported lower orders are retained. [Tracked elementary coefficients](../../oracle/ordered_elementary_positive.csv) · [Transported 500 GeV bank](../../../one_loop_squared/fixtures/squared_transport_500gev.json.gz)

At 1 TeV, the event and both IBP calculations use the fixture's binary64 mass 175.00000000000017 GeV and μ=175 GeV. Scalar coefficients through ε³ come from a fit to the authors’ finite-ε measurements at their exact rational ancillary point. The largest absolute displacement between the six dimensionless reduction coordinates and that anchor is 5.94×10⁻¹⁵. Its amplitude effect has no separate estimate. At 500 GeV the reduction and archived transport chart rationals coincide. [Author boundary inputs](https://github.com/Philipp-Alexander-Kreer/TTH/tree/13118efec74c5bfc81fba7c3df6194fea185f748/one_loop_amflow)

## Independent checks

- The graph census gives 25 gauge, ten closed light-quark and four closed top-quark graphs. The 16 signed octet helicities reconstruct the Born interference. The light contribution agrees with the analytic massless bubble. The independent heavy amplitude uses five Feynman-parameter masters through ε². The replay subtracts it and the five light flavours from the tracked positive-order full helicity fixtures. For 500 GeV the resulting central gauge ε² differs from the direct result by 3.35×10⁻¹⁶ GeV⁻². [1 TeV fixture](../../../one_loop_squared/fixtures/squared_amplitudes_1tev.json) · [500 GeV positive-order fixture](../../../one_loop_squared/fixtures/squared_amplitudes_500gev_positive.json)
- For each of 25 gauge and four heavy graphs, direct full-integrand mass variations at three fresh loop momenta in both D=5 and D=7 check the signed numerator, tree and dotted reconstruction. The largest scaled derivative deviations are 3.60×10⁻¹¹ at 1 TeV and 3.79×10⁻¹² at 500 GeV. The 500 GeV step adapts to a dimensionless top denominator of 0.02679236. The fixed larger step in the earlier run gave 1.20×10⁻⁵. This comparison shares graph and spinor code with the target generator. Ordinary D7 numerator holdouts apply to central graphs. The constructed derivative targets have zero ordinary numerator holdout sites, and the report records their measured residual and tolerance result as null. [Native results and per-graph checks](native-report.json.gz)
- A separate Python Dirac trace predicts `B`, `DB`, `D²B` and the leading soft pole of each gauge insertion component. It checks both one-loop IR poles, the heavy tree and numerator-plus-dotted simple poles, and every counterterm of the gauge, unit-heavy and unit-light UV additions. The leading gauge tree pole equals `−(7/6)ℓ·2⟨B|D_den B⟩` with `ℓ=1/(16π²)`. The numerator and dotted predictions include soft attachments to the heavy lines. The three insertion components agree within 5.8×10⁻¹⁴ relative at the two events and their total agrees within 6.2×10⁻¹⁴. At positive orders the gauge derivative is checked by the signed-integrand, independent reduction and spin-projection routes. [Independent trace and counterterm calculation](oracles.py)
- Independent mass variation of the closed top loop integrates Feynman parameters at λm on the same side of the top-pair threshold. At 500 GeV the absolute differences at ε⁰, ε¹ and ε² are 2.19×10⁻¹³, 1.14×10⁻¹² and 2.97×10⁻¹² GeV⁻², against stencil differences of 6.16×10⁻⁹, 3.38×10⁻⁸ and 9.29×10⁻⁸. At 1 TeV the ε² difference is 7.82×10⁻¹⁶ against 6.03×10⁻¹¹. The central fixed-event heavy scalar coefficients use binary64 contour quadrature, beginning with 96 Gauss–Legendre nodes and doubling until every scalar changes by less than `3×10⁻¹²(1+|value|)`. Each propagated central heavy error, actual order and nested scalar difference is in the report. [Closed-top method](../../../examples/native_campaign_mass_second_derivative.rs) · [Parameter integrals](../../../examples/support/closed_top_integrals.rs)
- RustRed reconstructs all 544 undotted and 640 dotted targets in 19 families with independent verification primes and pivots. All 129 local masters are undotted unit corners. The native recurrence maps each local master onto the shared ordered basis and compares every pushed-forward row exactly in ℚ(ε). The final scalar contraction and Born projection are shared. The fast replay checks the complete signed manifest and row hashes, verifies three rational triangle/bubble identities coefficient by coefficient, and checks two dotted-box coefficients at ε=0. [Signed tables](signed-tables.json.gz) · [Exact reduction checks](reduction_checks.py)
- Ten negative controls cover the total derivative sign, varying the Yukawa, both individual denominator signs, the factor two in the mass-squared derivative, moving the scale, removing ε¹, including the heavy loop in the gauge coefficient, mixing CDR Born inputs with HV, and perturbing an actual RustRed bubble row. Flipping the derivative changes the finite gauge UV addition by 80.53% at 500 GeV and 24.82% at 1 TeV. An additional eight corruption tests at each event exercise central-vs-derivative error handling, heavy totals and linearity, helicities, pole floors, exact full-row coverage, master depth and the aggregate heavy uncertainty. [Acceptance replay](replay.py) · [Mutation checks](mutation_checks.py)

## Uncertainty and timing

Each native interference reports three components per Laurent order. These propagate the supplied scalar-master comparisons, estimate roundoff in the 106-bit scalar projection and its final binary64 colour amplitude, and measure the response to a relative perturbation of one binary64 machine epsilon in individual graph/target contributions. The last quantity is a conditioning estimate. The derivative’s measured full-integrand residual stays separate. A coverage gap in the ordinary numerator holdout does not supply a numerical error bound. The UV budgets sum the absolute responses to each one-loop input order while holding the Born projections and counterterm formulas fixed. They cover two inputs for gauge and three for unit heavy. Forming the scale coefficients, multiplying by the binary64 Born waves and summing the final 16 helicities receive no separate roundoff allowance. The independent λ-stencil differences are control measurements outside this native budget. Systematic errors in shared graph rules, shared reduction conventions, scalar boundary modeling and the 1 TeV point displacement have no quantified bound here.

The final single-thread native calculation took 47.07 s with fresh tables, including 23.88 s for 1 TeV and 22.31 s for 500 GeV. The freshly reconstructed RustRed tables took 20.49 s and 19.88 s, respectively, after compilation. The original full run took 59.37 s after RustRed table generation. The 500 GeV and 1 TeV original table builds took 20.00 and 20.99 s. The previous 500 GeV transport file records 0.383 s for transport after 0.850 s for boundary and kernel preparation. The calculation here reuses that transport. The upstream AMFlow solve time is unavailable. The released native report records its own graph, reduction, projection and total wall times. A full replay also writes command wall times including Cargo startup and any build wait. [Native timings](native-report.json.gz) · [Transport provenance](../../../one_loop_squared/fixtures/squared_transport_500gev.json.gz)

## Replay

From the repository root, verify the released numbers, input checksums, held-out prime evidence, exact rational rows, counterterms and independent controls using the Python standard library.

```sh
python -B benchmarks/renormalization/qqbar-gauge-mass-insertion/replay.py
python -B benchmarks/renormalization/qqbar-gauge-mass-insertion/mutation_checks.py
```

For a fresh native calculation with a configured Symbolica license, the runner downloads the three pinned public AMFlow inputs, verifies their hashes, extracts the archived 500 GeV solution, and regenerates the Born inputs, signed manifests, both RustRed tables and the native projection. It prints the new output directory.

```sh
python -B benchmarks/renormalization/qqbar-gauge-mass-insertion/native.py
```

With locally cached Cargo dependencies and the three verified public input files in a directory, use `--offline --published-boundary /path/to/one_loop_amflow`. Adding `--bundled-tables` reuses the released RustRed rows and still checks every row against the native recurrence. Recheck a saved native result and its complete fresh tables with the following command. [Native driver](native.py)

```sh
python -B benchmarks/renormalization/qqbar-gauge-mass-insertion/replay.py \
    --report "$run_dir/native-report.json" --tables "$run_dir"
```
