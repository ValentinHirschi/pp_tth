# Factorized single-light top current in gluon fusion

A closed massless-quark bubble or either orientation of a massless-quark triangle can dress the incoming gluon vertex in `gg → tt̄H`. Each of these three light vertices attaches to eleven one-loop open-top diagrams. The 33 directed products include 31 new graph IDs and two top self-energies already in the published 70-graph single-light selection. The result below is the bare interference from these selected graphs at fixed physical events. Independent rotated-beam MadLoop and COLLIER calculations verify the signed 31 and 33 through finite order. The 101-graph union at 500 GeV passes its two-scale, two-measure stable-ID check. [Independent physics and residuals](INDEPENDENT_CHECKS.md)

## Replay

From a clean checkout, Python's standard library suffices to verify every original and regenerated graph, both coefficient conventions, the native flavour orbits, the overlap with the prior 70, and the independent controls. A graph lookup prints the native route label, all five physical-flavour IDs, coefficients by order and available convergence estimates. Full per-order diagnostics and wall/CPU timings are in the [machine-readable summary](summary.json).

```sh
python -B -I benchmarks/gg-factorized-top-current/verify.py --controls
python -B -I benchmarks/gg-factorized-top-current/verify.py --json
python -B -I benchmarks/gg-factorized-top-current/verify.py --graph df274c88bb7219f81d1146c4211f3143
```

The replay contracts each graph's complex Born and numerator weights with its physical kernel. A second pass adds weights with identical tensor rank, extra-dimensional power, Laurent order and monomial before contracting the kernel. A third assembly computes the three light tensors and eleven top tensors separately and combines the Cartesian product. All 33 signed contributions in both measures and all 33 complex raw interferences are compared per directed ID at every order from ε⁻⁴ through ε¹. These assemblies share scalar integrals. MadLoop and the analytic shared pair provide independent checks with the scopes below. The 20 corruption tests include graph swaps which preserve a kernel subtotal, a changed physical threshold, a conjugated Feynman boundary, a wrong fermion-loop sign and double counting a shared ID.

## Observable and events

The coefficients have units GeV⁻² and give $2\operatorname{Re}\sum_{h,c} B^*M$ for one massless-quark flavour. They sum all 16 external helicities and explicit SU(3) colours without incoming averages. External states are four-dimensional and internal algebra uses the 't Hooft–Veltman prescription with $D=4-2\epsilon$ in Feynman gauge. The Born amplitude and all projections use $g_s=|g_{Htt}|=1$ and $iM=\sum\mathrm{diagrams}$. Each loop supplies $(i/16\pi^2)(\mu^2)^\epsilon\,d^Dk/(i\pi^{D/2})$. The exponential convention multiplies the entire two-loop raw Laurent series by $\exp(2\gamma_E\epsilon)$. Both conventions are bare.

Propagators are $1/(k^2-m^2+i0)$. The resulting Feynman-parameter quadratic has $Q-i0$ and the timelike light factor uses $\log(-s-i0)=\log s-i\pi$. Physical gluon polarizations use the opposite beam as reference unless explicitly varied. All 33 native graph weights are `InternalFermionLoopSign(-1)*ExternalFermionOrderingSign(1)/AutG(1)`. The generator derives vertex phases, closed-trace signs, colour tensors and normalizations from the routed graph and Feynman rules. Its coefficient calculation does not fit any class sign, factor or normalization to an external result.

There are three phase-space points and four event/scale configurations. The archived event has $m_t=173.3$ GeV and $m_H=125$ GeV and is evaluated at both $\mu^2=m_t^2$ and $\mu^2=1$ GeV². At the 640 and 700 GeV events, the tuple $(s,2p_1\cdot p_t,2p_2\cdot p_t,2p_1\cdot p_{\bar t},2p_2\cdot p_{\bar t})$ is respectively $(409600,100000,160000,150000,110000)$ and $(490000,130000,170000,160000,140000)$ in GeV². The respective $(m_t,m_H)$ are $(172,126)$ and $(170,125)$ in GeV. Both use $\mu=m_t$. The four-momenta, shell constraints, Born sums and exact rational inputs are recorded. The values tabulate fixed points in this five-invariant chart. [640 GeV point](fixtures/le4-point.json) · [700 GeV point](fixtures/q5zr-point.json)

## Signed coefficients

The central 31-graph results are printed below with guard digits for replay. The measured accuracy is given in the following section. Their ε⁻⁴ and ε⁻³ coefficients are numerical zero, with absolute values below $2.1\times10^{-22}$ at all four configurations.

| √s, scale | Raw ε⁻² | Raw ε⁻¹ | Raw ε⁰ | Exponential ε⁰ |
| --- | ---: | ---: | ---: | ---: |
| 500 GeV, μ = mₜ | +1.133647457e−7 | −2.542734175e−7 | −1.177741732e−6 | −1.395741671e−6 |
| 500 GeV, μ² = 1 GeV² | +1.133647457e−7 | −2.591865446e−6 | +2.816608768e−5 | +2.524949827e−5 |
| 640 GeV, μ = mₜ | +1.768154442e−8 | −9.426231798e−8 | −2.109939523e−7 | −3.080311249e−7 |
| 700 GeV, μ = mₜ | +7.068175275e−9 | −5.414435554e−8 | −8.441308861e−8 | −1.422091090e−7 |

Adding the two shared bubble–self-energy graphs to the 31 cancels ε⁻² separately for each of the eleven top-current diagrams after summing the three matched light structures. At 500 GeV and μ = mₜ their combined raw double pole is −1.1336474568195693e−7 and their raw finite term is +1.174757696993627e−6. The full 33 have a raw double-pole residual of −2.70e−21. The subtracted 31 depend on the external reference vector.

| √s, scale | 33 raw ε⁻¹ | 33 raw ε⁰ | 33 exponential ε⁰ | 101 raw ε⁰ | 101 exponential ε⁰ |
| --- | ---: | ---: | ---: | ---: | ---: |
| 500 GeV, μ = mₜ | −2.103305278e−7 | −2.984035270e−9 | −2.457961862e−7 | +1.126628853e−5 | +9.073411012e−6 |
| 500 GeV, μ² = 1 GeV² | −2.103305278e−7 | +4.334051805e−6 | +4.091239654e−6 | −2.335019443e−4 | −1.998607860e−4 |
| 640 GeV, μ = mₜ | −7.735823902e−8 | −1.299348479e−8 | −1.022982595e−7 | — | — |
| 700 GeV, μ = mₜ | −4.814182318e−8 | −4.112991312e−9 | −5.968942026e−8 | — | — |

The 101 combine 70 previous unique directed IDs and the 31 new IDs. Each 500 GeV column uses the same momenta, scale, external reference and convention on both sides. At μ = mₜ the 101 raw poles at ε⁻³, ε⁻², ε⁻¹ are +7.415406219e−8, −7.836189470e−7 and −1.463684361e−6. The ε⁻³ coefficient comes from the prior 70. The previous data support a 101-graph comparison through ε⁰ at the two 500 GeV scales. The complete 31- and 33-graph ε¹ coefficients have **no independent external verification**. Some individual simpler diagrams have separate positive-order controls. [Previous 70-graph data](../two-loop-gg-short-light-union.json.gz) · [Previous checker](../check-two-loop-gg-short-light-union.py)

## Numerical accuracy

The raw finite diagnostics below are absolute shifts in GeV⁻² except in the two relative columns. The central calculation uses N44 for box quadrature, N64 for triangles and faces, and N80 for bubbles. Its respective bubble, triangle and box contour deformations are 1, 8 and 8. The first variation changes only the box order to N34. The second changes all three contour parameters to 4 at N34. Their absolute differences are added **after** summing the 31 signed contributions. The archived per-graph estimator takes the larger of these components. The N52/λ6 calculation changes the box order and sets all three contour deformations to 6. It is a separately run refinement of the same integration method.

| √s, scale | N44 to N34 | Contour at N34 | Sum of absolute shifts | Relative to 31 finite | N52/λ6 vs central | Relative to 33 finite, shared 2 fixed |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 500 GeV, μ = mₜ | 1.59e−15 | 2.85e−14 | 3.01e−14 | 2.55e−8 | 1.71e−15 | 1.01e−5 |
| 500 GeV, μ² = 1 GeV² | 1.59e−15 | 2.85e−14 | 3.01e−14 | 1.07e−9 | 1.71e−15 | 6.94e−9 |
| 640 GeV, μ = mₜ | 1.05e−13 | 2.27e−13 | 3.32e−13 | 1.57e−6 | 2.51e−14 | 2.55e−5 |
| 700 GeV, μ = mₜ | 3.04e−14 | 1.69e−13 | 2.00e−13 | 2.37e−6 | 4.97e−14 | 4.85e−5 |

The original rational-event estimates contained only the box-order difference. The contour runs give larger shifts at both events. At the second 500 GeV scale the variations are transported coherently by $\exp[2\epsilon\log(\mu'^2/\mu^2)]$ before taking absolute differences. The central values at that scale also have a direct calculation for every ID. The shifts relative to the exponential finite 31 are respectively 2.16e−8, 1.19e−9, 1.08e−6 and 1.40e−6. For the stored 31-term raw finite sum, binary64 summation alone has rounding scales of 2.88e−20, 6.67e−19, 1.07e−20 and 6.88e−21 GeV⁻².

At 500 GeV and μ = mₜ the ratio $(|31|+|2|)/|33|$ is 788.4 for the raw finite coefficients. Holding the prior 70 fixed, the measured variation of the 31 changes the raw finite 101 by 2.67e−9 relative at μ = mₜ and 1.29e−10 at μ² = 1 GeV². In the exponential convention the respective relative shifts are 3.32e−9 and 1.51e−10. No global integration-error bound is available for the 101. An earlier independent 50-digit external-state, exact-D reduction and contour comparison gives maximum relative differences of 1.6e−15 for the short-graph set at 500 GeV and 8.6e−15 at its rational event. A 22-graph ghost/pure-gluon calibration gave 7.88e−15 through ε⁰. Six soft boxes compared against a second eikonal subtraction gave 2.29e−6. The last two historical diagnostics normalize each difference to the largest retained coefficient of that graph. [Per-order diagnostics](summary.json) · [Archived projections and error provenance](fixtures/production.json.gz) · [Refinements](fixtures/refinements.json.gz)

## Independent checks and gauge scope

- **Open top current.** MadLoop 3.7.0 generates `d d~ → t t~ H` with `set(loop_pdgs)==set([6,21])`. The generated subprocess has 2 Born, 11 CutTools loop, 6 R2 and 32 UV diagrams. Both bare projectors zero UV couplings and retain `R2_GQQ`, `R2_QQQ`, `R2_QQT` and `R2_TTH`. The historical metadata counted calls in the Born file and omitted `R2_QQQ` from its name list. The [generator](madloop_control.py) reads the loop calls, all 11 loop IDs and the four generated R2 coupling names. Its independent check covers the eleven one-loop open-top diagrams through finite order. With the original z-axis beam this subprocess probes the transverse top-current components. The full gg comparison below recovers the required longitudinal component from separately generated x- and y-beam quark projections.
- **Seven physical events.** MadLoop supplies real and imaginary projectors for 16 helicities plus the inclusive sum at each event, 238 projected records. Five events reproduce 170 projections from the archived MadLoop independently generated control. The two rational production events extend it to their actual masses and momenta. The native projection uses $\Gamma(1-\epsilon)$ times its raw one-loop series transported to μR = 1 GeV. For the inclusive finite 2Re/2Im, the absolute differences divided by the respective MadLoop component are 3.69e−9/5.19e−10 at 500 GeV, 4.06e−8/2.18e−7 at 640 and 7.07e−8/4.45e−7 at 700. A second standalone generation adds both x- and y-beam orientations at each of the three production events. Its 306 z/x/y helicity projectors at those events match the external review’s independently compiled program exactly. At the 1.2 TeV stress point the archived N34 finite residuals were 4.25e−7/2.58e−6, and the N44 test gives 1.68e−7/1.79e−6. [Independent projections](fixtures/madloop.json.gz)
- **Shared self-energy and quadrature.** The two common IDs also have a separate analytic massless vacuum polarization contracted with a massive one-loop self-energy in terms of a tadpole and a Gauss hypergeometric $B_0$. The physical arguments are $(-s-i0)^{-\epsilon}$ and $Q^2/m_t^2+i0$. Three configurations have prior short-graph projections, and an independently evaluated analytic pair now covers all four. For the archived infrared-finite box, direct $Q^{-2}$ quadrature checks every one of the 20 degree-three moments against the simplex IBP reduction. The largest individual relative difference is 8.34e−13 in the constant moment and 8.12e−12 across five Taylor orders. Recontracting the three physical graphs changes their finite signed projection by at most 8.45e−19 GeV⁻². [Shared analytic calculation](shared_analytic.py) · [Direct box calculation](direct_box.py)
- **Fixed-sign Ward identity.** Let $J_1$ insert $S(Q)\,\mathbf1\,S(Q)$ into the two tree diagrams. With $d(\epsilon)=m_t(D-1)\Gamma(\epsilon)(\mu^2/m_t^2)^\epsilon/[16\pi^2(D-3)]$, the stated native convention predicts $q\cdot J_{\rm bare}=-i C_Fd\,q\cdot J_1$. The on-shell mass counterterm has $\delta m_{\rm OS}=-C_Fd$, so its insertion $+i C_Fd$ cancels the bare contraction. This diagnostic fixes the sign analytically. The original Ward script selected the smaller of both signs. At 500 GeV and μ = mₜ the fixed-sign residuals at ε⁻¹, ε⁰ and ε¹ are 6.18e−14, 5.16e−7 and 2.58e−6 divided by the largest single colour-dressed top diagram at the same order. Reversing the insertion gives 3.36, 0.818 and 1.19. The native check also applies the route-dependent non-Abelian colour signs which were omitted in the older separate Cₐ diagnostic. The counterterm enters only this diagnostic. [Ward implementation](physical_current.py)
- **Reference vectors.** At 500 GeV and μ = mₜ changing the gluon reference from the opposite beam to the top momentum shifts the 31 raw finite signed projection by +2.640337213e−8 GeV⁻², or 2.241864% of its opposite-beam signed magnitude. The archived 1.800183% uses the complex $\sum B^*M$ difference divided by the opposite-beam complex magnitude. The two shared graphs shift the signed finite by −2.640337213e−8 GeV⁻². The 33 shift by +5.1153e−21 GeV⁻², or 1.7142e−12 of the small signed 33 finite. The complex shift of the 33 is 3.6788e−15 of $\max(|\sum_{31} B^*M|,|\sum_2 B^*M|)$ and 7.0349e−15 of $|\sum_{33} B^*M|$. These are fixed-event, two-reference checks of the matched 33. At 640 and 700 GeV, the top-minus-beam signed shifts of the 31 are +9.44824e−8 and +3.97696e−8 GeV⁻², respectively 44.7797% and 47.1131% of the opposite-beam magnitudes. Both the sign and denominator are explicit in the machine record. The 101 have a fixed opposite-beam reference. [Both finite comparisons and their per-order denominators](summary.json)

## Graph identity

The native flavour-orbit checker tests the oriented routing, propagators, masses, vertices, weights and symmetry factors for every flavour assignment. The initial one-light, no-closed-top/no-ghost census contains 381 directed representatives. The sixteen-byte native IDs select the 33 = 11 bubble + 22 triangle contributions and identify the two shared representatives across generator namespaces.

| Native ID | One-flavour label | Full five-flavour down label |
| --- | --- | --- |
| `95b3acea69a4d6edaabfbe274766e614` | D0439 | D2024 |
| `9d73d589e5637b3bc5c2351dac9f701e` | D0447 | D2032 |

The 31 add 155 labelled massless-flavour assignments to the prior 350. The full 33 represent 165 assignments, with ten already in the prior 70. The unique union therefore represents 505 assignments. Joining the 101 directed IDs to the trace registry gives 12 graphs with a closed ghost trace and 89 without one. Each contains one closed light-quark trace. The 70 itself combines 28 ghost/pure-gluon graphs and 52 short light graphs sharing ten IDs. Four of those ten are scaleless, two are opposite-beam-reference polarization zeros and four are nonzero. The two reference zeros are D0310 and D0312 in the short-graph namespace. D0311 and D0313 are further reference zeros in the 52. The checker retains the physical distinction between a vanishing external projection and a scaleless integral.

The six previously selected light boxes are D0934–D0939 in their own one-flavour generation and D3760–D3765 for the down flavour in the full generation. The older campaign's D0935–D0940 display-label scan omitted `f8fce767abf4d63bd9fe92c28543fa48` and included `3ad7f165573015c917fa94c494825cbe`. The [registry check](validation.py) verifies the six actual stable IDs, every one of their flavour assignments and their disjointness from the 33. The same check covers the separate charge-conjugate box pair, mixed-heavy parents, the two-light orbits and the prior ghost/pure-gluon selection. [Native flavour orbits](../two-loop-gg-flavour-orbits.json.gz) · [Eight-line registry](../two-loop-eight-line-classification.json)

## Regenerate

Numerical generation uses NumPy, SymPy and mpmath. Run from the repository root with fresh output paths. `generate.py` reads only the published physics inputs in this checkout. The optional archive extractor reproduces the compact historic fixture from the original `checks` directories recorded by filename and SHA-256. The standard replay and fresh integration use the checked-in data directly.

```sh
p=benchmarks/gg-factorized-top-current
python -B "$p/inventory.py"
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B "$p/generate.py" --point archived --out /tmp/fresh-top-500.json.gz
python -B -I "$p/verify.py" --regenerated archived /tmp/fresh-top-500.json.gz --controls
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B "$p/physical_current.py" --point archived --kernels /tmp/fresh-top-500.json.gz --out /tmp/fresh-top-grid.json.gz
python -B "$p/shared_analytic.py" --out /tmp/fresh-top-shared.json.gz
python -B "$p/direct_box.py" /tmp/fresh-top-500.json.gz /tmp/fresh-top-direct-box.json.gz
python -B "$p/madloop_control.py" /path/to/MG5_aMC_v3_7_0/bin/mg5_aMC /tmp/fresh-madloop-top --jobs 1
```

`--scope new` evaluates the reduced 31 and `--scope shared` evaluates the two common graphs. `--mu2 1` selects the other 500 GeV scale. The same-event, same-quadrature `--reuse-kernels` option checks the dimensionful propagator matrices before reuse. `--point le4` and `--point q5zr` select the two supplied rational points. A beam-centre-of-mass event file from `make_point.py` can also be passed to `--point`. The `--N` and `--lam` options reproduce the order and contour variations. The `--box-u-max` option varies the tanh-sinh interior range with the triangle and face grids fixed. Its default is the archived value of 3. [Originally archived production extractor](archive.py) · [Additional convergence fixtures](refinements.py)

The archived 500 GeV 31-graph production took 2186.3 s wall and 1943.0 s CPU, including 2026.6/1793.8 s for eleven physical massive kernel sets. The numerator fits took 7.3 s and the second, weights-first assembly took 81.8 s wall. The earlier graph selection and overlap scan took a separate 266 s wall. Recomputing the kernels at the second scale took the original run 3001.2 s wall end to end. The original 640 and 700 GeV production runs took 1459.1 and 1590.1 s.

The portable generator starts from the archived native routes and recomputes tensors, states, graph weights and integrals. Its full 33-graph preparation at 500 GeV took 883.0 s wall and 845.6 s CPU, including 702.3/684.3 s for the eleven physical kernels (two bubbles, six triangles, three boxes). At 640 and 700 GeV the top and antitop energies coincide, which leaves six distinct massive kernel sets (one bubble, three triangles, two boxes). Full preparation took 237.9 s and 293.6 s respectively. Changing scale at 500 GeV with the dimensionful kernels already prepared took 188.8 s. These are run-specific timings. The approximately two-second standard-library replay reuses prepared tensors and kernels. The external MadLoop generation, compilation and seven-event evaluation took 13.5 s for its one-loop subprocess. Its separate run with six additional beam orientations took 17.6 s. A second clean Git export regenerated every scientific field, including every 33-graph weight, both measures and all eleven kernel sets, bit-for-bit at 500 GeV in 372.5 s wall / 335.0 s CPU. Of that, kernel evaluation occupied 197.0 / 173.1 s. After adding the adjustable box-interior range, another clean export reproduced the entire numerical record with the same SHA-256 in 618.3 s wall / 603.9 s CPU. Its kernel evaluation occupied 460.6 / 449.4 s. [Clean-export receipt](fixtures/clean-export-integration.json)

## Independent box-moment check

At the archived 500 GeV event, three native light structures share an infrared-finite box with two massive and two massless propagators. The standalone checker reconstructs its dimensionful Feynman quadratic from each route and the physical four-momenta. It compares direct integration of $Q^{-2-\epsilon}$ with an integration-by-parts reduction to $Q^{-1-\epsilon}$ and its four triangle faces. Both routes use the Feynman $Q-i0$ boundary. The fixture contains every complex coefficient through Taylor order four for all 20 simplex monomials of degree three. The maximum individual relative difference is 8.34e−13 at order zero and 8.12e−12 over the five orders. Its denominator is the absolute value of the corresponding reduced moment. This check concerns a single scalar integral family.

```sh
p=benchmarks/gg-factorized-top-current
python -B -I "$p/box_moments.py" --controls
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B -I "$p/box_moments.py" --regenerate /tmp/fresh-native-box-moments.json.gz
```

The first command uses the Python standard library. The second derives both quadratures from the archived native propagators and requires NumPy, SymPy and mpmath. The four corruption checks change a physical threshold, remove a moment, exchange moments while preserving their sum and reverse one calculation’s complex boundary. [Scalar moment data](fixtures/box-moments.json.gz)
