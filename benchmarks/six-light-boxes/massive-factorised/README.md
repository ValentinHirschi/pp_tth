# Six light boxes with massive factorised integrals at 500 GeV

The 309 additional direct integrals contribute **+0.000269146429485 GeV⁻²** to the raw finite Born interference of D0934–D0939. Including the 63 previously released sector-151 integrals gives **−0.015150983682975 GeV⁻²** on 2,049 distinct integrals, or **−0.020920081745230 GeV⁻²** after multiplying the Laurent series by exp(2γ_E ε). These are bare `gg → tt̄H` subtotals per light flavour at the archived event P. They sum the 16 external helicities and SU(3) colours in the ’t Hooft–Veltman scheme, with unit couplings, no initial-state average, μ = mₜ = 173.3 GeV and m_H = 125 GeV. The loop measure is dᴰk/(iπᴰᐟ²) and the native two-loop phase and normalization are −i/[(16π²)²mₜ] in 2 Re Σₕ Bₕ† G Mₕ. [Event, graph weights and units](result.json)

| Direct selection | ε⁻⁴ | ε⁻³ | ε⁻² | ε⁻¹ | Raw ε⁰ | Finite with exp(2γ_E ε) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 309 additional keys | 0 | +5.80787280e−5 | −6.85489546e−5 | −3.06766771e−4 | +0.000269146429485 | −0.000115780151123 |
| 1,677 earlier + 309 = 1,986 | 0 | +5.49626351e−20 | −3.19187816e−4 | −4.69285759e−3 | −0.015206797482772 | −0.020837071979501 |
| 1,740 earlier + 309 = **2,049** (s4) | 0 | +5.49626351e−20 | −3.79227641e−4 | −4.77845443e−3 | **−0.015150983682975** | **−0.020920081745230** |

All entries are in GeV⁻². The ε⁻³ pole of the 309 keys nearly cancels the earlier −5.80787280e−5 GeV⁻² term. The signed numerical residual is +5.50e−20 GeV⁻² at both selections and both sector-151 boundaries. Relative to the earlier pole on each of the four active planar graphs, the largest residual is 2.03e−15 (D0938). The archived 63 sector-151 keys contribute zero at this order. An analytic cancellation has yet to be established. The ε⁻² and ε⁻¹ poles persist. [Full signed tables, both boundaries and per-graph ratios](summary.json)

## Graphs and overlap

| Planar graph | New keys | New raw ε⁻³ | New raw ε⁰ | New finite with exponential | Keys in 2,049 selection |
| --- | ---: | ---: | ---: | ---: | ---: |
| D0934 | 309 | −2.71923664e−5 | +2.25671742e−4 | +3.81341542e−4 | 1,654 |
| D0938 | 309 | −2.24861768e−6 | +1.9558156e−5 | +3.5001957e−5 | 1,654 |
| D0935 | 309 | +1.03075877e−5 | −2.43573826e−7 | −6.45391307e−5 | 1,456 |
| D0936 | 309 | +7.72121244e−5 | +2.41601056e−5 | −4.67584519e−4 | 1,456 |

D0937 and D0939 each retain their 1,483 graph–integral pairs with sector 151 and acquire zero terms on the 309 new keys. D0496 has zero new terms and remains a separate zero-light control with 1,553 pairs. The new keys are shared by exactly four light graphs, yielding 1,236 graph–integral pairs. The complete direct selection has 9,186 light graph–integral pairs and 2,049 canonical `(chart, word)` keys. The fixed-event census includes 1,672 certified scaleless keys. Relative to the 1,986 selection it omits 10,735 non-scaleless direct keys, including the 63 in the sector-151 extension. The 2,049 selection leaves 10,672, comprising 2,687 `D0934/id`, 1,308 `D0934/beam` and 6,677 `D0937/id` requests. Higher-sector weights induced by IBP also remain outside these direct subtotals. The full six-graph result and the physical single-light virtual coefficient remain open. [Earlier six-box selection](../README.md) · [Sector-151 scope](../SECTOR151.md)

The replay joins the 1,677 original keys, the 63 additional `D0937/id` sector-151 keys and the 309 `D0934/id` keys. Their pairwise intersections are empty. It preserves the already counted sector-151 corner among the original keys. At s4 the sector-151 block adds +0.000055813799797 GeV⁻² raw across four light graphs. Its nonplanar share of −0.000104070303315 GeV⁻² and the separate D0496 contribution of +0.000696543191076 GeV⁻² match the earlier sector-151 assembly. Only the 309-key contribution is new over the 1,740-key selection. The s4 minus s0 difference propagated to all 2,049 keys is +1.95e−31 GeV⁻² raw finite and +2.20e−31 GeV⁻² after the exponential. This tests the two boundaries used for the same 63 previously released scalar integrals. [Per-boundary contractions](summary.json)

## Massive factors and numerical checks

| Denominators | Masks (keys per mask) | One-loop factors | New raw ε⁰ (GeV⁻²) |
| --- | --- | --- | ---: |
| 5 | 107, 171, 233, 234 (22 each) | massive triangle × massless s-bubble | −0.000454260341275 |
| 6 | 111, 175, 237, 238 (39 each), 235 (29) | massive triangle × null-leg triangle, or massive box × s-bubble | +0.001726994812792 |
| 7 | 239 (36) | massive box × null-leg triangle | −0.001003588042033 |

There are 88 five-line, 185 six-line and 36 seven-line requests. At P, (p₁+p₂−p₄)² = (p_H+p₃)² = 3.270466 mₜ² and (p₁+p₂−p₃)² = (p_H+p₄)² = 3.489462 mₜ². Four distinct massive triangles and one box with squared masses (0,0,1,1) occur in top-mass units. The massive factors pass soft and collinear kinematic checks at P. This permits expansion of the massive scalar parameter integrals in log(Δ−i0). Tensor prefactors can have UV poles. The companion massless null-leg triangle has IR poles and the massless s-bubble has a UV pole. Products of the two factors therefore require a Laurent expansion.

The production calculation performs rotational tensor averages over the two loop momenta and extracts Laurent coefficients on a 64-node regulator circle. It evaluates the massive logarithmic moments by binary64 tensor-product tanh-sinh quadrature on a deformed simplex. The production half-grid and deformation scale τ max|A| are (80, 2.4) for triangles and (60, 9.6) for the box. The contour guard samples Im Δ/|Δ| at all nodes, at the endpoint and three intermediate deformation fractions, with tolerance 1e−12. The alternative rule uses (60, 1.2) and (45, 4.8) respectively. The largest kernel difference is 2.13e−8, scaled to the largest retained complex coefficient of the same word. The 309-key raw and exponential finite values change by 1.28e−11 and 1.47e−11 GeV⁻². These are observed quadrature sensitivities. A rigorous integration error and a common numerator-fit bias remain unmeasured. All 199 keys with maximum direct-weight magnitude below 1e−9 of the largest retained weight are included. [Rule details and production checks](production-report.json.gz)

- The independent OneLOop 3.6 quad-precision scalar finite coefficients agree with the massive-factor quadrature to 6.48e−13 relative or better for all five geometries. The comparison covers their complex scalar ε⁰ values. Conjugation, rotated line masses and a 1e−6 relative shift of the nonzero squared masses are resolved. Reversing the contour sign fails the sampled guard on every geometry. The eight triangle masks share four geometries.
- A fresh loop-aware selection verifies 96 massive-line propagator cancellations through ε⁰, comprising 72 triangle-to-bubble and 24 box-to-triangle identities. The worst scaled discrepancy is 4.04e−11. The 108-row historical receipt includes 12 companion-loop cancellations in masks 111, 175, 238 and 239, where L² has the same shift and mass as K². The fresh check uses the loop momentum as part of the line identity. Ten loop-frame swaps with ISP numerators and ten truncation checks (log powers 6 versus 4) are internal algebra checks. The spin-summed ε⁰ changes by only 2.91e−12 relative under global kernel conjugation. The largest single-helicity relative changes in raw ε⁰ are 15.06 (D0934), 8.33 (D0938), 25.7 (D0935) and 11.7 (D0936). For D0938 the exponential finite coefficient changes by up to 49.45. [Scalar comparisons and individual identities](physics-checks.json.gz)
- The portable regenerator rebuilds all 309 tensor numerators from the pinned native routing, contracts using separate angular-average code and expands Gamma functions directly in ε. With the production quadrature it reproduces all five complex Laurent orders to 4.09e−40 on each kernel’s coefficient scale. It uses the same binary64 moment rule, so this comparison tests the tensor algebra and regulator expansion. For D0935 and D0936 the crossed source vs mapped route differs by 3.24e−14 and 8.42e−16 relative on raw ε⁰. The alternative native fits differ by 2.01e−9 and 2.92e−11. Substituting the beam-swapped event’s coarser-grid kernels changes all 88 five-line keys and shifts their raw ε⁰ by 22.2%. [Reproduction and timing receipt](reproduction.json)

An independent native-routing evaluator integrated all 309 tensor kernels using threshold-split, root-centred triangles and a separate semicircle contour for the box. Its largest observed complex coefficient discrepancies are 3.22e−12 across 244 triangle-based kernels, 7.45e−11 on 29 mask-235 box kernels and 5.79e−10 on 36 mask-239 box kernels. The normalization is the larger of one and the largest absolute independent Laurent coefficient of the word. Independent minus published is −1.40e−13 GeV⁻² for the raw finite 309-key increment and −1.42e−13 GeV⁻² with the exponential. Changing the independent grid and contour moves those two quantities by 2.42e−12 and 2.48e−12 GeV⁻² in magnitude. These fixed-event comparisons provide empirical checks. The full direct and IBP-induced contributions remain open. [Independent methods, all-order kernels and helicity checks](independent/README.md)

### Direct calculation of the third pole

The third pole of a factorised kernel requires a double IR pole from the massless null-leg triangle and a simple UV pole from the other loop. If the triangle polynomial is Δ = −s xₐxᵦ, its double-pole coefficient is 1/s when the loop radial power is zero and the numerator contains neither xₐ nor xᵦ. Otherwise that double-pole coefficient vanishes. For the other loop, let n be its line count, j the power of the squared loop momentum after tensor averaging, and λ = j + 2 − n. For λ ≥ 0 its UV residue is (j+1)!/λ! times the simplex integral of xᵅ Δ^λ. The negative powers λ < 0 occurring on these IR-finite massive geometries have zero UV residue. Expanding Δ^λ and using the Dirichlet monomial integral makes the calculation rational at the stored chart. The angular averages enter at D = 4 because the target is the highest possible pole of the product.

This gives a nonzero ε⁻³ coefficient for 149 of the 309 new kernels and 144 of the earlier 187 factorised kernels. All 496 support decisions agree with the archived values. For the new block the largest discrepancy is 3.19e−16 in units of the largest retained Laurent coefficient of the same word, or 3.93e−14 relative to an individual nonzero third pole. For the earlier 187 the corresponding maximum on the coefficient scale is 4.16e−35. These comparisons use the exact rational residues, independent of the contour, logarithmic moments and regulator sampling.

Contracting those 496 rational residues with the stored fitted Born weights leaves **−4.30933e−23 GeV⁻²**. The remaining 1,490 keys supply +1.15e−62 GeV⁻² from their pinned kernels. The 63 sector-151 keys have zero third pole with both boundaries. The signed production table above uses the numerical kernels as released and retains **+5.49626e−20 GeV⁻²**. Both evaluations reach a small nonzero residual on these particular fitted inputs. The exact pre-normalization complex numbers for each graph are archived. [Rational third-pole calculation](leading_pole.py) · [All graph residues and precision scales](leading-pole.json)

```sh
uv run --no-project --with mpmath python -B -I benchmarks/six-light-boxes/massive-factorised/leading_pole.py
```

## Reproduction

From the repository root, Python 3.10 or newer suffices for the signed replay. It verifies input digests and exact rational contractions of the stored complex numerical data, first separately for each graph and then by collecting graph weights per integral. It checks both boundaries, all Laurent orders, the sector-151 overlap, the 199 small-weight keys and five corrupted-input controls. The exact comparison precedes the floating-point conversion of the physical normalization. The fixture contains the projected fixed-event weights and kernels. The production report lists input SHA-256 values for the original 11 native mapping and projection routes. Fresh fitting of those native amplitudes is an upstream calculation.

```sh
python -B -I benchmarks/six-light-boxes/massive-factorised/replay.py --controls
```

To regenerate all kernels using the native routing in this repository, install NumPy and mpmath or use the following commands. `--output` accepts a fresh JSON path for the complex coefficients. The program independently assembles the tensor and Laurent algebra, using the pinned numerical chart and the prescribed massive integration rule. By default it compares the five massive scalar finite values with the archived OneLOop results.

```sh
script=benchmarks/six-light-boxes/massive-factorised/regenerate.py
OPENBLAS_NUM_THREADS=1 uv run --no-project --with numpy --with mpmath python -B -I "$script" --rule production
OPENBLAS_NUM_THREADS=1 uv run --no-project --with numpy --with mpmath python -B -I "$script" --rule alternative
```

To repeat the external scalar evaluation, compile the included driver with the quad-precision OneLOop 3.6 `avh_olo.f90`. The source SHA-256 is `f3cd1a8a24a6ed0eeafad13dfb76db4d92b76a650557bffe1ece66f19ed0075f`. The optional argument reruns OneLOop on the invariants and squared masses reconstructed from the native routing and checks the finite values and poles.

```sh
src=$(realpath benchmarks/six-light-boxes/massive-factorised/olo_driver.f90)
build=$(mktemp -d)
(cd "$build" && gfortran -O1 -c "$ONELOOP_36_SOURCE" -o olo.o && gfortran -O1 "$src" olo.o -o olo_driver)
OPENBLAS_NUM_THREADS=1 uv run --no-project --with numpy --with mpmath python -B -I "$script" --oneloop-driver "$build/olo_driver"
```

The original producer’s first run and the recovered complete run read the same stage-1 cache. Their compressed weight/kernel fixtures and their scientific result files are byte-identical. The full reports agree after excluding 49 timing fields and peak RSS. Their logs, PID records and outer timestamps are execution metadata. The originally interrupted second attempt produced a partial log and zero output artifacts. [Hashes, reproducibility record and measurements](reproduction.json)

## Measured costs at P

| Single-thread stage | Original (s) | Recovered (s) |
| --- | ---: | ---: |
| Load existing projected-weight cache | 31.75 | 32.00 |
| Canonicalise the weights | 17.81 | 16.48 |
| Build all 309 production kernels at P | 156.25 | 152.80 |
| All 309 kernels with the alternative rule | 85.75 | 82.68 |
| Exact graph-separate contractions (including line-count groups) | 0.324 | 0.330 |
| Exact merged 309-key contraction | 0.059 | 0.058 |
| Wrong-event control, 88 kernels | 10.23 | 10.52 |
| Cached campaign, internal timer before output writing | 316.41 | 307.82 |

The original cold stage mapped and projected archived native numerators in 343.9 s, or 368.8 s including 24.9 s writing the cache. Both production runs reused this same cache. The first production kernel pass spent 55.2 s and 62.9 s on the two box masks, including 52.6 s and 56.6 s preparing their moments. One independent-check sweep took 317.3 s. The portable kernel rebuild including the five scalar OneLOop calls took 84 s with the production rule and 40 s with the alternative. The portable replay with corrupted-input controls and both 2,049-key boundaries took 10.4 s. These times apply at P on the campaign host. The regenerator rebuilds point-specific numerical moments and checks the contour. A second physical event needs its own native weights, chart and validation. Costs for new numerator fits, symbolic kinematics, a second physical event, remaining IBPs and the full two-loop coefficient are unmeasured here. [Stage measurements](reproduction.json)
