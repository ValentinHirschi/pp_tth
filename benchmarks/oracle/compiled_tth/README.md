# Compiled planar ttH masters at physical points

PentagonFunctions++ **v5.0.1**, built with `ttH_Nf_set`, evaluates all 211 complex functions at the archived 500 GeV Born point, fixed-mass paper1 and a new rational point at 500.774 GeV. The authors’ five substitution tables give weights 0–4 for all 111 T1, 19 T2 and 19 crossed ZT2 rows. These 149 labelled rows represent 127 independent two-loop masters. At 500 GeV, 370 labelled coefficients cover 63 distinct native-checked masters, or 315 coefficients including 232 nonzero values. The largest scaled difference against the two existing native transports at 500 GeV is **1.0015 × 10⁻²⁵ from s4** and **2.6529 × 10⁻²⁸ from s0** in quad-double. The comparison concerns planar scalar master integrals. The signed observable below uses two of them. [Official v5.0.1 source](https://gitlab.com/pentagon-functions/PentagonFunctions-cpp/-/tree/f7c3dca2fd4b1e697a3f73edf863f7cc5f71e8c6) · [Devoto, Kraus and Page](https://arxiv.org/html/2611.12661v1) · [Frozen comparison](results.json) · [Independent review and coverage](REVIEW.md)

## Reproduce the comparison

At the repository root, the following commands verify the original 21 numerical snapshots and their input hashes, recompute every comparison and export all complex coefficients for one point. Python 3.10+ and `mpmath` are sufficient. The frozen replay used Python 3.14.8 and mpmath 1.4.1. The arithmetic commands use an environment selected by `uv`. [Manifest and exact chart inputs](manifest.json) · [Replay source](replay.py)

```bash
u=benchmarks/oracle/compiled_tth
uv run --no-project --with mpmath==1.4.1 python -B -I "$u/replay.py" --check
uv run --no-project --with mpmath==1.4.1 python -B -I "$u/comparison.py" --run archived.qd.32 > /tmp/tth-500-masters.json
uv run --no-project --with mpmath==1.4.1 python -B -I "$u/review_controls.py" --check
python -B -I "$u/points.py"
```

For fresh integration, provide Git, curl, tar, a C++17 toolchain, Make, pkg-config, Meson and Ninja. Some build environments also require Autoconf and Automake. `build.sh` creates a new directory, installs QD there and compiles the official implementation with all three working precisions. The wrapper pins the release commit, its Li2++ dependency and the QD archive digest. The independent build check started in an empty directory. [Build instructions in source](build.sh) · [Dependency versions and hashes](manifest.json)

```bash
u=benchmarks/oracle/compiled_tth
work=$(mktemp -d)
bash "$u/build.sh" "$work/official" 16
exe=$work/official/evaluate
python -B -I "$u/regenerate.py" "$exe" archived --precision dd --workers 32 > "$work/archived.json"
python -B -I "$u/regenerate.py" "$exe" custom --workers 8 \
    --native '1562500/3003289,167/20,-7/4,-4/3,-21/10,-11/4' > "$work/fresh.json"
uv run --no-project --with mpmath==1.4.1 python -B -I "$u/comparison.py" --input "$work/fresh.json" > "$work/fresh-masters.json"
uv run --no-project --with mpmath==1.4.1 python -B -I "$u/time_event.py" "$exe" archived --workers 32
uv run --no-project --with mpmath==1.4.1 python -B -I "$u/sequence.py" "$exe" --workers 32
```

`--native` accepts rational `h,s,t13,t14,t23,t24` in top-mass units. `--scale` controls the positive common factor on all seven library inputs. `--profile` measures each function weight after the full-vector run. `--repeats` rebuilds the vector at the same point in one process. `sequence.py` changes point in the same process and worker pool. Use `--order archived fresh` to measure the adjacent-point order in the persistence control. To re-extract the compact rules from the authors’ two unchanged arXiv archives, run `uv run --no-project --with mpmath==1.4.1 python -B -I "$u/archive.py" "$work/arxiv" "$work/rules.json.gz" --download` and compare the output to `public-basis.json.gz`. [Official function packet](compiled-values.json.gz) · [Compact substitution tables](public-basis.json.gz)

## Published inputs and independent calculations

The 2026 implementation starts at its own physical point `(100000,100000,−150000,570000,−170000,29584,15625)` in GeV². The authors used AMFlow there to determine their boundary values to 70 digits. The compiled functions follow their physical paths. The tagged implementation uses IEEE binary64 for `dp`, QD `dd_real` for `dd` (about 31 decimal digits) and `qd_real` for `qd` (about 62). Its higher-precision internal operations and automatic precision rescue are enabled. The 211 functions comprise 7, 16, 69 and 119 at weights 1–4. The separate one-loop T0 family has 18 masters and 90 rules, outside this two-loop calculation. The public weight-two index range 1–18 omits 1 and 4. Weight zero enters through the canonical basis substitutions. [Boundary, numerical implementation and ancillary definitions](https://arxiv.org/html/2611.12661v1#S5)

At the published s4 point `(73781,74098,−82315,307009,−76978,29929,15625)` the double full vector agrees with the authors’ static `funcs.m` to 4.48 × 10⁻¹⁶. Those static numbers come from the same library. Independently comparing the reconstructed masters to the earlier 2024 s4 table gives 6.53 × 10⁻¹³ in double and 6.90 × 10⁻²⁸ in double-double across 740 coefficients. The five ZT2[19] entries occur only in the later 2026 numerical archive and agree to 6.06 × 10⁻¹⁴ and 6.41 × 10⁻³⁰ respectively. Double-double moves away from the printed double `funcs.m` by up to 1.44 × 10⁻¹³. [Earlier ancillary data](https://arxiv.org/abs/2312.08131v2) · [Existing static-table check](../two_loop/README.md) · [Per-member source hashes](public-basis.json.gz)

Our **existing** native canonical-equation transports start at the 2024 `family/benchmarks/s4.m` and `family/boundaries.m` (s0). The latter’s coordinates are `(562/11,89/11,−36/13,305/3,−52/21,9/56,360/197)`. Its Higgs ratio exceeds the compiled code’s published physical domain. We compared the two previously transported endpoint values, including the s0 solution reached with its threshold detour. Local s4 shares the earlier authors’ s4 benchmark. All three boundary inputs above are external. The present calculation supplies a separate executable evaluation and measure/crossing checks at the physical endpoints. [Two native sources](../../two-loop-D0409-independent-sources.json) · [T2 transport](../../two-loop-D0409-T2-matched-masters.json) · [Fixed-mass paper1 transport](../../two-loop-D0937-fixed-mass-paper1-T1.json)

## Kinematics, normalization and sheets

The library uses all-incoming momenta in the order top, Higgs, antitop, beam, beam and arguments `(v12,v23,v34,v45,v15,mt²,q²)` with `vij=2 pi·pj`. For the existing graph routing the native outgoing top and antitop exchange places. The beams keep their order. In top-mass units the resulting first five coordinates are `(s+t13+t23−h−2, s+t14+t24−h−2, t13−1, s, t24−1)`. The exact conversion checks all mass shells, conservation, energy signs, threshold, all ten three-line Gram minors and all five four-line minors. All physical inputs used in the comparison are strictly interior, with `0<q²<4mt²`. Both the Python chart and our C++ entry point enforce the published mass limit. The tagged library’s internal diagnostic tests `5 mt² < q²` while its diagnostic text prints the published limit. Our direct `q²/mt²=9/2` negative control exited before integration. [Tagged source guard](https://gitlab.com/pentagon-functions/PentagonFunctions-cpp/-/blob/f7c3dca2fd4b1e697a3f73edf863f7cc5f71e8c6/src/ttH_Nf_set/ttH_Kin.cpp#L1500) · [Kinematic conventions and physical range](https://arxiv.org/html/2611.12661v1#S2) · [Exact conversion](points.py)

The archived 500 GeV chart preserves its original binary64 ratio `h=2343056035488559/4503599627370496` and `s=16h`, giving √s=499.99999999999996 GeV with the stated decimal top mass. Fixed-mass paper1 has `h=1562500/3003289=(125/173.3)²`, `s=778/21` and √s=1054.820870 GeV. The fresh rational chart uses this same exact mass ratio and `s=167/20`. The archived ratio differs from the fixed-mass value by −8.3504470 × 10⁻¹⁷. Every event uses its actual `h`, including the new point. Physical input multiplies **all seven** top-mass-unit coordinates by `λ=(1733/10)²` with numeric values in GeV². At published s4, its original GeV² chart is passed directly and `λ=1`. [Exact values and Gram witnesses](manifest.json)

The official pure masters include the two-loop factor `(exp(γE) μ²)^(2ε)` and the numerical substitution uses `μ²=1`. We compare raw canonical coefficients with per-loop measure `dᴰl/(iπ^(D/2))`. Relative to the dimensionful input, the top-mass-unit raw vector requires multiplication by `exp[(2 log λ−2γE) ε]`, with the full triangular convolution through weight four. The resulting canonical coefficients are dimensionless in the chosen chart. Repeating the integration after halving all seven arguments and transferring the scale back changes the 745 coefficients by at most 4.80 × 10⁻²⁷ in double-double. Directly feeding `mt²=1` to the official solver at this 500 GeV shape produced no complete double vector in 180 seconds. [Published measure and Feynman prescription](https://arxiv.org/html/2611.12661v1#S3.SS1) · [Scale comparison and timeout](timings.json)

All propagators use `+i0`. The independent checks substitute the 14 analytic signed roots, the seven weight-one logarithms on this sheet and the massless sunset with `log(−v45−i0)=log(v45)−iπ`. The square root of Δ5 is positive imaginary at these points. The signed nested root is fixed by `sqrtC1 q² (v12−v23)(2q²+v12+v23−2v45)/sqrtN1`. The published transformation Z exchanges both the top pair and the two beams. It reverses that nested root and preserves the principal square root of Δ5. The 95 T2 weights map to ZT2 and the 95 ZT2 weights map back to T2 with a maximum 3.31 × 10⁻²⁸ double-double difference. At 500 GeV, compiled ZT2 at Z confirms the original T2 native transports to 1.01 × 10⁻²⁵ from s4 and 2.59 × 10⁻²⁸ from s0. The top-only alternate routing also has 15 existing T1 weight checks at each endpoint. Switching top routing or conjugating the Feynman sheet gives a maximum scaled discrepancy of 2. Omitting the Euler factor or the two-loop scale shift gives 9.75 or 1890. [Physical roots and Z crossing](https://arxiv.org/html/2611.12661v1#S4.SS3) · [Analytic and mutation results](results.json)

## How much agrees

Differences use `|compiled−reference|/max(1,|reference|)` per complex coefficient. They are absolute near zero. At 500 GeV the two 38-row native T1 closures overlap in 21 rows, giving 55 T1 and 19 T2 family labels, or 370 coefficients per boundary. Eleven T2 labels repeat exact lower T1 masters already in the D0409 closure. The distinct overlap is **55 T1 plus 8 T2-only = 63 masters and 315 coefficients** (83 zero, 232 nonzero). The 370 labelled comparisons have 96 zero and 274 nonzero entries. The 56 uncovered T1 rows at 500 GeV include every seven- and eight-line row T1[87–111]. At paper1 the native comparison covers 38 T1 rows and 190 coefficients per boundary (48 zero, 142 nonzero). The archived and paper1 complementary top-only charts each have three native T1 rows. T2 has 19 direct native rows at 500 GeV and none at paper1 or the new chart. Direct native ZT2 endpoint coverage is zero across these events. The fresh point has analytic controls and precision comparisons on all 745 substituted coefficients. The absence of an archived native transport there is recorded explicitly. [D0409 closure](../../two-loop-D0409-matched-masters.json) · [D0937 closure](../../two-loop-D0937-planar-daughters.json) · [Complete comparisons](results.json)

| Event and comparison | Double | Double-double | Quad-double |
| --- | ---: | ---: | ---: |
| 500 GeV vs s4 transport | 2.752e−11 | 1.001e−25 | 1.0015e−25 |
| 500 GeV vs s0 transport | 2.752e−11 | 3.267e−27 | 2.653e−28 |
| Fixed-mass paper1 vs s4 transport | 3.777e−12 | 7.575e−27 | 7.581e−27 |
| Fixed-mass paper1 vs s0 transport | 3.777e−12 | 8.990e−28 | 5.047e−29 |

On nonzero source coefficients, the pure relative difference `|compiled−reference|/|reference|` reaches 5.50 × 10⁻¹² at s4 in double (T1[65], weight three, |reference|=0.0261). The 500 GeV comparison with native s4 reaches 5.74 × 10⁻²⁵ in double-double and quad-double (T2[19], weight three, |reference|=0.0774). The function-to-master map increases the double difference at 500 GeV from 1.56 × 10⁻¹³ to 2.75 × 10⁻¹¹. The two-loop scale convolution includes cancellations with `log λ≈10.31`. [Per-run pure relative errors](review-controls.json)

At 500 GeV T2[19] weight four retains the ≈10⁻²⁵ s4 difference when the compiled working precision increases from double-double to quad-double. The largest change across the 745 compiled masters is 3.36 × 10⁻²⁷ there, 1.26 × 10⁻²⁷ at paper1 and 2.07 × 10⁻²⁷ at the fresh point. Among the 370 labelled 500 GeV comparisons, all 320 nonzero native error estimates per boundary cover the quad-double comparison and the other 50 entries agree exactly at the recorded precision. In double-double, 20 s0 entries differ by more than their native error estimates. These statistics measure the selected numerical implementations, printed data and source uncertainties at these points. The original transport estimates remain in their own ledgers. [Weight-by-weight discrepancies and denominators](results.json)

The table shows the dimensionless raw **weight-four** coefficients from quad-double, rounded for display. Weights zero through four appear as complex pairs in `six_selected_T1_rows`. The 500 GeV native tables cover all six rows. The fixed-mass paper1 native table covers 78–81. Rows 85–86 there and all six fresh-point rows have the compiled precision and physical controls. [All selected weights at the three events](results.json)

| T1 row | Archived 500 GeV | Fixed-mass paper1 |
| ---: | ---: | ---: |
| 78 | 11.00047983 + 8.47658122 i | −26.19863121 + 9.33224536 i |
| 79 | 0.17809424 − 0.04500991 i | 0.81487133 + 0.90831473 i |
| 80 | −4.41156168 + 14.53241686 i | −75.16104312 + 58.41121877 i |
| 81 | 0.44889673 − 0.20193698 i | 2.13074168 + 0.88992341 i |
| 85 | −11.85799984 + 38.39749002 i | −16.77299349 + 18.28850662 i |
| 86 | 0.44858841 − 0.21048923 i | 2.19119074 + 1.32229675 i |

## Signed two-row Born check at 500 GeV

The existing seven-line mask-247 reduction supplies its native-215 daughter weights for T1[78,79]. We take the same fixed rational real and imaginary Born weights and divide by physical √C2 and √Δ5, respectively. The native phase `−i/[(16π²)² mt]` and the factor of two in the bare unaveraged Born interference give `2 Im(sum)/[(16π²)² mt]`. We use `g_s=|g_Htt|=1` and `μ=mt=173.3 GeV`. The comparison covers raw Laurent powers −4 through zero, and separately the finite term after multiplication by `exp(2γE ε)`. [Original projection conventions and remaining sectors](../../../reduction/sector247_feed/README.md) · [Independent contraction of the pinned weights](born.py)

| Published colour/flavour channel | Raw finite, GeV⁻² | Exponential finite, GeV⁻² | Absolute raw finite difference vs s4, GeV⁻² |
| --- | ---: | ---: | ---: |
| D0496, `n_l0` | +0.023759741202955254 | +0.030395688725967084 | 5.94e−31 |
| D0937+D0939, per light flavour `n_l1` | +0.001220050280882273 | +0.001227649770790073 | 2.40e−32 |

Changing the sign of √Δ5 in the row-79 weight shifts the two raw finite projections by +7.0328 × 10⁻⁴ and +2.7484 × 10⁻⁵ GeV⁻² respectively. A top-only label swap shifts D0496 by +9.9983 × 10⁻⁴ GeV⁻². The paired Z exchange leaves both rows and both roots even. Its D0496 raw drift is −1.01 × 10⁻³¹ GeV⁻² against the same double-double base or −2.23 × 10⁻³² GeV⁻² against the original quad-double base. The two-row Born check therefore cannot distinguish paired Z orientations. The original native s4 propagation estimates for these same two finite subtotals were 3.50 × 10⁻²⁶ and 1.15 × 10⁻²⁷ GeV⁻² respectively. The observed differences measure replacing the scalar input at fixed numerator, colour and helicity weights. Other daughters of the seven-line parent and the scattering amplitude remain open. [Signed totals, direct and induced parts](results.json)

## Measured cost

The host was an AMD EPYC 9754 with 384 logical CPUs available to the job. The empty-directory checkout, pinned dependencies, 16-worker compilation and driver link took **131.79 s wall**. The separate primary build measured 2.84 s for Meson setup, 91.23 s for the 205 library build actions (1214.55 user and 70.39 system CPU seconds) and 3.96 s for the driver. The host toolchain and OS page cache were already available. Measurements used a shared host with ordinary scheduling. [Host, compiler, stage CPU and wall receipts](timings.json)

| 500 GeV working precision and pool workers | First full 211-function call, s | Next full call, same point, s | Weights 1 / 2 / 3 / 4 in a later pass, s |
| --- | ---: | ---: | --- |
| Double, 1 | 0.93429 | 1.11733 | 0.000117 / 0.000149 / 0.21663 / 0.87303 |
| Double, 8 | 0.15496 | 0.18556 | 0.000208 / 0.000221 / 0.04671 / 0.16167 |
| Double, 32 | 0.06391 | 0.08327 | 0.000116 / 0.000109 / 0.02141 / 0.06685 |
| Double-double, 32 | 5.79158 | 5.74262 | 0.000117 / 0.001021 / 1.89233 / 4.62820 |
| Quad-double, 32 | 86.88256 | — | — |

At paper1, first-call costs were 0.07878 s in double/8, 2.90093 s in double-double/32 and 40.70858 s in quad-double/32. At the new rational point the corresponding times were 0.12341, 5.90526 and 98.69473 s. At published s4 the double/8 and double-double/32 calls took 0.18232 and 9.10469 s. [Per-event run matrix](timings.json)

Each first-call clock starts after creating the chart, 211 evaluator objects and thread pool. At double/32 those stages took 0.000053, 0.04143 and 0.00193 s. At double-double/32 they took 0.000099, 0.36699 and 0.00231 s. The full profiled double-double process took 18.44994 s for two full calls, four subsequent weight groups, output and shutdown. Quad-double’s single-call process took 87.23666 s. The largest same-point repeat difference in the 8-worker double run was 8.35 × 10⁻¹⁴ on the scaled function comparison. [Initial, repeat, per-weight and subprocess timings](timings.json)

A second measurement used one initialized process and one 32-worker pool. In the order **500 GeV → paper1 → fresh rational point → 500 GeV revisit**, full calls took **0.07405, 0.03584, 0.08261, 0.06627 s** in double and **5.87005, 2.91660, 5.72127, 5.77451 s** in double-double. Each point’s emitted function vector agreed with its standalone first-call counterpart at the recorded precision. These give first visits to distinct kinematics and a return to a previously visited point. The exact match at emitted precision depends on that visit order. With 500 GeV followed immediately by the fresh point, the fresh double vector moves by 5.837 × 10⁻¹⁴ and the double-double vector by 1.227 × 10⁻²⁹. In v5.0.1 each evaluator retains quadrature `l1_measures`. Their length relative to the numerical break-point list determines whether their stored values modify integration tolerances on the next evaluation. [Order-control receipt](timing-supplement.json) · [Tagged integrator implementation](https://gitlab.com/pentagon-functions/PentagonFunctions-cpp/-/blob/f7c3dca2fd4b1e697a3f73edf863f7cc5f71e8c6/src/ChangePrecision.h#L183) [Persistent process receipt](timings.json)

| New-process event, 32 workers | Full vector, s | Checked event through all 745 masters, s | Through signed subtotal, s |
| --- | ---: | ---: | ---: |
| 500 GeV, double | 0.07059 | 0.23281 | 0.40036 |
| 500 GeV, double-double | 5.59597 | 6.06546 | 6.23166 |
| Fixed-mass paper1, double | 0.03336 | 0.19207 | — |
| Fresh rational point, double, first run | 0.07666 | 0.24011 | — |

The event clock starts in imported Python, builds and validates the exact event registry, reads the substitution packet, launches the fresh evaluator, parses its output and maps the 745 masters at 75 decimal digits. The signed column includes reading and contracting the existing Born weights. At double/32 archived kinematics, exact registry conversion took 0.01343 s, rules loading 0.00122 s, the process and result parsing 0.13572 s, canonical substitution 0.08244 s and signed projection 0.16755 s. Separate pre-existing native transport comparisons took a further 0.05433 s. A second fresh-point run gave 0.08504 s for its full vector and 0.31523 s through its master table. Interpreter startup, compilation, the original native transport and original numerator computations lie outside this event clock. In the four early stage records the nested `all_python_event_checks` timer measures only selection of an already validated chart. The external registry timer includes full validation. The early fresh-point process read the native bank after its master output even though it had no native comparison. The final instrumentation reports registry validation in both nested and enclosing fields and skips that unused bank load. The two timer fields overlap and should never be added. [Full timing definitions and receipts](timings.json)

The authors’ Table 2 used an Intel Core i9-14900K with 32 threads over 60,000 physical 13.6 TeV hadronic phase-space samples. In seconds, their median/mean/maximum for the full functions were 0.415/0.483/38.827 in double and 35.403/42.554/2319.508 in quadruple (QD double-double). Their distribution includes boosted tails and top/Higgs mass variations, with precision rescue triggered at 0.3% of sample points. Our 32-worker figures give a few physical fixed-event measurements on the shared EPYC host. The original fresh-process scalar timings consumed about 0.61–1.22 child CPU s in double, 68–153 in double-double (including s4), and 881–1806 in quad-double, depending on point. Counters in the original timed build were disabled. The serial instrumented reruns counted zero whole-function rescues among 752 susceptible function calls across the four double points and zero among 188 at the 500 GeV double-double point. All eight completed geometric path probes used one straight segment. [Counter and corrected timing receipt](timing-supplement.json) [Published Table 2 and sample definition](https://arxiv.org/html/2611.12661v1#S5.SS2)
