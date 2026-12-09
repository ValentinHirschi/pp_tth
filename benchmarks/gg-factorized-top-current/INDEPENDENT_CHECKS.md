# Independent finite-order checks

The 31-graph result was checked with two different one-loop programs and an analytic subtraction calculated independently of the original 31- and 70-graph campaigns. All results here use the same bare per-flavour HV convention as the [central result](README.md). Each signed difference is independent result minus the N44 native integral, in GeV⁻².

| √s, μ = mₜ | Rotated MadLoop 31 finite 2Re | Difference in 2Re | Difference in 2Im | 31 finite 2Re grid + contour variation | 31 finite 2Im grid + contour variation |
| --- | ---: | ---: | ---: | ---: | ---: |
| 500 GeV | −1.177741724239e−6 | +8.02505e−15 | −2.98259e−16 | 3.00882e−14 | 4.70545e−14 |
| 640 GeV | −2.109939244575e−7 | +2.78823e−14 | +3.27848e−14 | 3.31838e−13 | 9.73647e−14 |
| 700 GeV | −8.441306153362e−8 | +2.70731e−14 | −3.50577e−14 | 1.99660e−13 | 3.21826e−13 |

At the other 500 GeV scale, μ² = 1 GeV², the rotated MadLoop 31 finite 2Re is +2.816608768947e−5, with differences of +8.02569e−15 and −2.97559e−16 in 2Re and 2Im. The respective observed 31 variations are 3.00887e−14 and 4.70564e−14. Both raw and exponential measurements, all measured pole residuals and the conditional shifts in the 101 with the prior 70 fixed are in the [numerical summary](summary.json).

## What the rotated quark beams measure

For a massless quark and antiquark on the z axis, their vector current couples to the x and y components of the top current. With opposite-beam reference polarizations the gg light current couples to its z component. The original seven-event MadLoop comparison checks the first two components. To measure the third, the independent calculation reorients only the quark beams to x or y, keeping the final-state momenta, masses and total incoming four-momentum fixed. Both orientations probe the same longitudinal gg component.

The standalone MadLoop 3.7.0 source uses its real and imaginary projectors through ε⁰. The two nonzero incoming-helicity choices give a two-by-two complex linear system for each outgoing top-helicity pair. An independent Dirac-representation tree fixes the relative phases using the helicity-specific Born interference. The raw amplitude at μ is the MadLoop coefficient at μR = 1 GeV times $(\mu^2)^\epsilon/\Gamma(1-\epsilon)$. The x/y determinations of the finite longitudinal current differ by 8.21e−12, 3.28e−13 and 2.88e−13 at 500, 640 and 700 GeV, divided by the largest longitudinal helicity component. Including all seven z-beam event points and the six rotated configurations gives 442 projected records. The three z/x/y production events give 306 projectors which match the separately generated external-review logs. The imaginary projector detects reversing the top-loop Feynman branch even when a real quark projection is unchanged. [MadLoop amplitudes by helicity](fixtures/madloop-xyz.json.gz) · [Projection and reconstruction](rotated_oracle.py)

Writing $P$ for the light bubble and $W$ for the sum of all three light factors, $W$ is regular at ε = 0. Thus the positive-order top-current coefficient cancels from the finite sum of each complete triplet. The x/y longitudinal amplitudes times $W$ give the 33. The calculation then subtracts the pair of bubble–top-self-energy graphs, obtained independently from 50-digit integrals of a deformed one-dimensional Feynman parameter and a Dirac/SU(3) Born projection. Its evaluation reads no precomputed native graph contribution. The separate hypergeometric calculation and earlier short-graph data check this pair. Before combining into the 101, the original 70 are checked against their signed graph-level source data. The 101 at fixed old70 is therefore a different comparison from an external calculation of all previous graphs. [Independent overlap and light form factor](review_dirac.py) · [Original external comparison data](fixtures/review-primary.json.gz)

## COLLIER and the soft boxes

A separately compiled COLLIER 1.2.9 tensor library evaluates the two massive bubbles, six triangle topologies and three boxes. Independent momentum-space D-dimensional numerator algebra supplies the tensor coefficients and the HV rational terms. All eleven top-current triplets have complex ε⁻¹ and ε⁰ projections at each physical event. The two self-energy triplets at 700 GeV, absent as individual rows in the first review JSON, are included here. Per-triplet native-ID membership and all eleven differences can be replayed. The external reconstruction through finite order applies to the summed 31 and 33. An individual soft-box graph's positive-order top tensor also enters its finite bubble or triangle contribution. [Tensor reduction](collier_currents.py) · [Eleven complex triplets](fixtures/collier-triplets.json.gz)

The same independently reduced top tensors also determine each graph’s complex ε⁻² and ε⁻¹ coefficient. Tracing the two oriented light triangles separately gives the two colour projections proportional to $f^{abc}\mp i d^{abc}$, whose symmetric-colour terms cancel in a complete triplet. Over all 33 directed IDs and four configurations, the largest absolute differences in $\sum B^*M$ are 2.53e−20 and 2.23e−14 GeV⁻² at the double and single pole. Swapping the triangle orientations within a triplet changes the individual coefficients while preserving their sum. The verifier checks both. [Directed graph reconstruction](collier_oracle.py)

| √s | Two soft triplets, Δ2Re / Δ2Im | Remaining nine triplets, Δ2Re / Δ2Im | COLLIER − rotated MadLoop, 33 finite 2Re |
| --- | --- | --- | ---: |
| 500 GeV | +8.025e−15 / −2.986e−16 | −2.39e−18 / −3.06e−18 | −2.37e−18 |
| 640 GeV | +2.788e−14 / +3.278e−14 | −1.79e−20 / −2.11e−20 | −5.85e−21 |
| 700 GeV | +2.707e−14 / −3.506e−14 | −9.97e−21 / +1.46e−20 | −6.14e−21 |

The six graphs are the two triplets `ta~G~H~atb` (D0427, D0952, D0956) and `ta~H~G~atb` (D0428, D0953, D0957), in the one-flavour graph namespace. At 500 GeV they use two physically different soft box kernels. The symmetric top energies at the two rational points make those six graphs share one soft kernel at each event, correlating their errors. With its independent subtraction, COLLIER changes the 31 finite signed real by +8.02268e−15 at 500 GeV. Holding the old 70 fixed changes the 101 raw finite from +1.126628852676e−5 to +1.126628853478e−5. This is an observed change with a specific old70 input. A full numerical uncertainty for all 101 is unavailable. The six individual soft graphs also have an archived eikonal subtraction check. Its largest difference is 2.29e−6 through ε⁰ and 1.51e−5 at ε¹, using each graph’s largest pole or finite complex magnitude as the denominator in both cases. The positive-order term of the entire 31 and 33 still lacks an independent external determination.

At 700 GeV the older N44−N34 real-only estimate of 3.04e−14 misses the 3.51e−14 imaginary residual. The new separate 2Re and 2Im estimators include their own N34 contour shifts. The N52/λ6 grid differs from N44/production by only 7.43e−16 in the imaginary 31 finite at this point, about 47 times smaller than the independently observed discrepancy. The two runs change deformation as well as order. They remain supplementary controls. The production tanh-sinh range of 3 gives $h=3/N$ and a lower endpoint about 2.14e−14. Changing the range at fixed N also changes the spacing. At 700 GeV, holding N44 and the production contour fixed while increasing the box-interior range from 3 to 3.6 changes $h$ from 0.06818 to 0.08182. For the two soft triplets, the finite COLLIER difference $(2\mathrm{Re},2\mathrm{Im})$ changes from (+2.7073e−14, −3.5058e−14) to (+7.0872e−14, +3.4811e−14) GeV⁻². The optional `--box-u-max` parameter reproduces this check. [Fixed-order range variation](fixtures/q5zr-box-range.json.gz)

## External and internal gauge dependence

For physical transverse external gluons the summed three-light-vertex tensor contains the transverse vector

$$
J_c^\mu=\left[\epsilon_1\!\cdot\!\epsilon_2
-\frac{2(\epsilon_1\!\cdot p_2)(\epsilon_2\!\cdot p_1)}{s}\right](p_1-p_2)^\mu.
$$

This expression vanishes when either physical polarization is replaced by its momentum. The code also makes these substitutions directly in the native tensor, before summing the bubble and both triangle orientations. It evaluates all eleven triplets, both gluon legs, both physical reference choices and all external helicities and colours. Over four configurations the largest finite norm of the residual divided by its own bubble norm is 2.36e−14. For an unphysical time-like companion polarization the finite ratio is one. For the infrared-finite non-Abelian box, the bubble double-pole norm is itself numerical zero. Comparing each pole with its own roundoff-sized denominator can produce ratios above one. Dividing the largest double-pole residual by the largest same-order bubble gives at most 7.00e−15 over the actual events. The retained data give every numerator, denominator and individual ratio. The former rest-frame $q\cdot L$ test divided by a quantity proportional to its own time component. The corrected Euclidean denominator $\lVert q\rVert\lVert L\rVert$ gives at most 1.62e−16 over the retained three light currents and four configurations. [All hard Ward and reference data](fixtures/external-ward.json.gz)

Taking top-momentum reference minus opposite-beam reference, the signed finite 31 changes by +2.64034e−8, −5.34624e−7, +9.44824e−8 and +3.97696e−8 GeV⁻² in the order 500/μ=mₜ, 500/μ²=1, 640 and 700 GeV. The relative signed magnitudes are 2.24186%, 1.89811%, 44.7797% and 47.1131%. With the complex opposite-beam magnitude as denominator the relative shifts are 1.80018%, 1.96174%, 26.2847% and 20.7763%. The unpaired light-triangle times top-self-energy contribution gives this change, and the two shared light bubbles supply the opposite change. The actual largest relative physical-reference shift for any complete finite triplet at these points is 6.37e−14. A linear-polarization basis change in the same transverse plane is a separate control.

The calculation fixes the internal-gluon gauge to Feynman gauge. In a general covariant gauge the independent UV calculation gives $\Delta_\xi J_{\rm top}^\mu=(\xi-1)(C_F+C_A/4)J_0^\mu/(16\pi^2\epsilon)$ at its simple pole. The SU(3) coefficient is $25/12$. The colour-dressed, fixed-sign massive Ward check probes a different identity. The freshly compiled COLLIER finite residual divided by the largest individual top diagram is 3.07e−9 at 500 GeV, 2.24e−11 at 640 and 5.92e−12 at 700. The original independent executable reproduces these numbers. The native N44 residuals at the same points are 5.16e−7, 1.41e−6 and 1.91e−6. The scientific scope is the selected Feynman-gauge contribution with physical external gluons.

## Recompute the independent controls

Start with the [numerical generation requirements](README.md#regenerate). The following commands use distinct fresh output paths. COLLIER 1.2.9 must supply its Fortran module and shared library. The module and library locations are supplied by the user's installation.

```sh
p=benchmarks/gg-factorized-top-current
python -B "$p/madloop_control.py" /path/to/MG5_aMC_v3_7_0/bin/mg5_aMC /tmp/fresh-madloop-xyz --jobs 1
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B "$p/rotated_oracle.py" /tmp/fresh-madloop-xyz/topcurrent-madloop.json /tmp/fresh-gg-rotated.json.gz
gfortran -fPIC -shared -O2 -J /tmp -I "$COLLIER_INCLUDE" "$p/collier_wrap.f90" -L "$COLLIER_LIB" -Wl,-rpath,"$COLLIER_LIB" -lcollier -o /tmp/libtopcurrent_collier.so
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B "$p/collier_oracle.py" /tmp/libtopcurrent_collier.so /tmp/fresh-gg-triplets.json.gz
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B "$p/ward_external.py" /tmp/fresh-gg-external-ward.json.gz
```

The standard-library verifier reads the public controls, recomputes their joins and scale/measure changes, and compares the independent reconstruction with the native graphwise values. Twenty corruption tests include reversing the longitudinal imaginary phase while keeping the z-beam data fixed, removing the independent two-graph subtraction, exchanging two COLLIER triplets while preserving the 33-graph sum and swapping triangle orientations inside one triplet. [Full verifier](verify.py) · [Compact external review receipts](fixtures/review-primary.json.gz)
