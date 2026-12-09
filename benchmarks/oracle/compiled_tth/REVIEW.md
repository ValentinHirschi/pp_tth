# Independent audit of the compiled master comparison

The independent numerical review passed the compiled values, kinematics, raw measure and two-row projection. A separate 80-decimal calculation read the published formulas and original run records with its own symbolic parser, rational arithmetic and Laurent convolution. The reviewer also made fresh compiled calls for archived double/32, fresh double/32 and archived double-double/32. All 211 complex function values in each call reproduced the frozen first-call values at the recorded precision. The archived double process took 3.786 s on a heavily contended host during the audit, illustrating the spread possible for an individual timing. The permanent public script below reproduces the additional controls from this review. [Original vector and basis hashes](manifest.json) · [Additional arithmetic](review_controls.py) · [Numerical review controls](review-controls.json)

```bash
u=benchmarks/oracle/compiled_tth
uv run --no-project --with mpmath==1.4.1 python -B -I "$u/replay.py" --check
uv run --no-project --with mpmath==1.4.1 python -B -I "$u/review_controls.py" --check
```

## Coverage and independent inputs

| Comparison | Family labels / coefficients | Distinct masters / coefficients | Exact-zero / nonzero distinct coefficients |
| --- | ---: | ---: | ---: |
| Full compiled T1, T2, ZT2 solution | 149 / 745 | 127 / 635 | 189 / 446 |
| 500 GeV local T1 and T2 vs each native boundary | 74 / 370 | 63 / 315 | 83 / 232 |
| Fixed-mass paper1 T1 vs each native boundary | 38 / 190 | 38 / 190 | 48 / 142 |
| Alternate top routing at either native endpoint | 3 / 15 | 3 / 15 | 1 / 14 |
| Compiled ZT2 at paired Z exchange vs native T2 at 500 GeV | 19 / 95 | 19 / 95 | 20 / 75 |

The 745 full labels include 215 exact zeros and 530 nonzero coefficients. The 370 native-checked 500 GeV labels include 96 zeros and 274 nonzero coefficients. Eleven T2 labels are precisely T1[4,9,10,1,22,23,24,25,26,53,54] in the stated T2 order. All eleven sit in the original D0409 T1 closure. Eleven crossed ZT2 labels also coincide with T1 up to a sign, including ZT2[3] = −T1[2]. The public control compares the substitution expressions algebraically through all five weights and counts a raw coefficient as identically zero only when every coefficient through that order vanishes before scale convolution. T1[98,108,110] have zero coefficients throughout weights zero to four. [Every signed alias and weight count](review-controls.json)

The direct 500 GeV native comparison covers 55/111 T1 and 19/19 T2 labels. The 56 other T1 labels include all seven- and eight-line rows 87–111. Direct native ZT2 transports at the archived physical event are absent from these banks. The paired crossing checks ZT2 at exchanged invariants against transported T2 at the original point. At paper1 only T1 has a native comparison, and no native transport was used for the fresh chart. The one-loop T0 family has 18 rows and 90 rules outside this calculation. The full compiled table at each point is available from `comparison.py --run EVENT.PRECISION.WORKERS`. [Native fixture identities](manifest.json) · [Earlier planar integral definitions](https://arxiv.org/abs/2312.08131v2)

The s4 static function values, earlier 740 numerical coefficients, later-only ZT2[19], two native boundary snapshots and the official library’s own 70-digit AMFlow boundary have distinct roles. The earlier s4 scalar data also form the initial values of the local s4 route. The 2026 library supplies independent numerical propagation from its own published constants at the physical point of equation 64. Its 211 pentagon functions and their canonical substitutions are common to the compiled calculation and the 2026 comparisons. [Review of boundary provenance](README.md) · [Published implementation](https://arxiv.org/html/2611.12661v1#S5)

## Physical controls and numerical precision

The independent review resolved all 14 signs and homogeneity degrees and all seven causal weight-one logarithms. Under the double exchange, roots G1/G2, G3/G4 and R2/R3 interchange; the signed N2 root changes sign and the other seven root slots retain their signs. The full parity residual is at most 1.05 × 10⁻²⁹ in double-double. The independently evaluated analytic massive subtopology supplies a second check at every one of the 21 recorded calls. In the raw convention it is

\[
T1[1]=(m_t^2)^{-2\epsilon}
\frac{\Gamma(1+\epsilon)\Gamma(1+2\epsilon)\Gamma(1-\epsilon)^2\Gamma(1-4\epsilon)}{\Gamma(1-2\epsilon)\Gamma(1-3\epsilon)}.
\]

The maximum scaled discrepancy through weight four is 1.53 × 10⁻¹⁴ in double, 6.95 × 10⁻³⁰ in double-double and 2.84 × 10⁻⁶⁴ in quad-double. The independent massless sunset in the main replay also checks the absorptive sign. Precision changes track integration, public constants, cancellation in the basis/scale map and the transported reference precision at the selected endpoints. [Per-run Gamma, parity and nonzero relative comparisons](review-controls.json) · [Massless and weight-one checks](results.json)

The headline scaled error divides by `max(1,|reference|)`. Restricting to nonvanishing coefficients and dividing by `|reference|` raises the 2024-s4 double maximum from 6.53 × 10⁻¹³ to 5.50 × 10⁻¹². For archived double-double or quad-double against native s4 it raises 1.00 × 10⁻²⁵ to 5.74 × 10⁻²⁵. At the archived point the double→double-double difference grows from 1.56 × 10⁻¹³ on the 211 functions to 2.75 × 10⁻¹¹ on the 745 mapped coefficients. The release keeps the error estimate recorded by each native transport. [Both error measures](review-controls.json) · [Transport estimates and realized differences](results.json)

## Signed two-row observable

Both the original and the independently checked contraction use the same fixed event, rational IBP/Born weights, colour and helicity projection. The two substituted master rows T1[78,79] and their roots √C2 and √Δ5 are Z-even. Thus the signed check measures the physical top-only routing, but cannot discriminate the paired top/beam exchange. For the comparisons below the reported shifts are new minus correctly routed double-double, in GeV⁻². Both the same-precision and original quad-double baselines are emitted. [Signed changes](review-controls.json) · [Underlying weights and amplitudes](../../../reduction/sector247_feed/README.md)

| Fixed-weight mutation | D0496 raw finite shift, GeV⁻² | D0937+D0939 raw finite shift per light flavour, GeV⁻² |
| --- | ---: | ---: |
| Swap top and antitop only | +9.9983e−4 | −2.5669e−6 |
| Flip √C2 in row 78 | −4.8223e−2 | −2.4676e−3 |
| Flip √Δ5 in row 79 | +7.0328e−4 | +2.7484e−5 |
| Conjugate canonical masters | +7.0328e−4 | +2.7484e−5 |
| Paired Z exchange | −1.0143e−31 | +1.4433e−33 |

The last row against the original quad-double base gives −2.2253 × 10⁻³² and −6.4342 × 10⁻³⁴ GeV⁻². This accounts for the smaller figures in the independent review. The physical roots, top-only chart, flipped-prescription master test and deliberately omitted Euler/scale factors provide complementary sensitivities. The physical central values and their earlier native errors are unchanged. [Signed central contractions](results.json)

## Numerical integration state and timing

The timed producer runs used the original build with statistics disabled. `full_0` monitors only the 211 functions. `event_to_all_masters` includes the checked registry, a fresh subprocess, output parsing and all 745 substitutions. `event_to_signed_subtotal` additionally reads and contracts the two previously determined weights. Acquiring compilers, generating native source banks or an amplitude, and integrating the 180 s unit-top stress point are outside those per-event times. `time_event.py` was refined after the first round. The early and updated stage records are labelled in the supplement and should be interpreted with their respective timer boundaries. [Original frozen timings](timings.json) · [Instrumented and visit-order measurements](timing-supplement.json)

With the current timer boundaries, fresh 32-worker processes measured 0.25406/0.45450 s through all archived masters / through the signed subtotal in double, and 6.16922/6.33408 s in double-double. Paper1 and the fresh rational point took 0.19195 and 0.27819 s through the masters in double. The original measurements remain in the primary timing table. The current records include the enclosing exact-chart time once, then record it separately in the child metadata for attribution. [Corrected stage records](timing-supplement.json)

The retained weight-three/four integrator state can change the effective quadrature tolerance on the next input. For `archived → fresh`, the fresh double F[4,83] differs from its separate-process value by 5.8370 × 10⁻¹⁴; in double-double F[4,103] differs by 1.2274 × 10⁻²⁹. For `archived → paper1 → fresh → archived` all four emitted vectors match the cited separate-process records at both precisions. The upstream state is keyed by the length of a retained L1-measure vector and the numerical break-point count. The phase-space path itself also caches the most recent endpoint pair. [Visit-order source](sequence.py) · [Tagged integration code](https://gitlab.com/pentagon-functions/PentagonFunctions-cpp/-/blob/f7c3dca2fd4b1e697a3f73edf863f7cc5f71e8c6/src/ChangePrecision.h#L183) · [Tagged path cache](https://gitlab.com/pentagon-functions/PentagonFunctions-cpp/-/blob/f7c3dca2fd4b1e697a3f73edf863f7cc5f71e8c6/src/ttH_Nf_set/PhaseSpacePath.cpp#L158)

The official v5.0.1 statistics-enabled build counted 0 whole-function rescues among the 188 weight-three/four evaluations on each of s4, archived, paper1 and fresh in double (0/752). A separate archived double-double evaluation had 0/188. All 211 emitted values matched the original first calls. These dedicated controls used one worker because upstream counter fields are ordinary integers. The higher-precision internal dlogs and roots in this build remain enabled. In the authors’ 60,000-point sample, 0.3% of points triggered a whole-function rescue and 0.6% used a geometric path with two segments. [State and counter measurements](timing-supplement.json) · [Published sample](https://arxiv.org/html/2611.12661v1#S5.SS2)

The geometric probe invokes the official `PhaseSpacePath` constructor before evaluating any master functions. All eight completed inputs used one geometric straight segment. For the direct `mt²=1` stress input, the geometric constructor itself timed out after 20 s. An exact determinant calculation proves Δ5 stays strictly negative along that straight line. Thus the 180 s full-vector timeout cannot be attributed uniquely to function quadrature or a high-precision rescue. The dimensionful event, the half-scale control and their analytic return to top-mass units all completed. [Geometric probe](path_probe.cpp) · [Exact Bernstein certificates](review-controls.json)

To repeat the counter measurements and the geometric stress probe, use a **new** build directory. The third build argument enables the official counters. These jobs are separate from the speed measurements in the primary build. [Build source](build.sh) · [Counter reader](statistics.py)

```bash
u=benchmarks/oracle/compiled_tth
work=$(mktemp -d)
bash "$u/build.sh" "$work/stats" 16 true
uv run --no-project --with mpmath==1.4.1 python -B -I "$u/statistics.py" "$work/stats/evaluate"
uv run --no-project --with mpmath==1.4.1 python -B -I "$u/statistics.py" "$work/stats/evaluate" --precision dd --points archived
uv run --no-project --with mpmath==1.4.1 python -B -I "$u/statistics.py" "$work/stats/evaluate" --paths-only --points archived paper1 fresh archived_unit_top --path-timeout 20
```
