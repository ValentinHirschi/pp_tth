# Precision, independent controls and measured cost

## Uncertainty on the signed finite sum

All entries below are conditional absolute envelopes in GeV⁻² for the spin- and colour-summed interference plus one-loop square. The projection retains its complex phase while propagating each scalar or numerator variation, so the bounds also cover the real physical sum. The machine-readable results give separate interference and square bounds in both schemes. [Complete error ledger](fixtures/results.json)

| Gluon sum, uncertainty source | 500 GeV bare | 500 GeV UV | 1 TeV bare | 1 TeV UV |
|---|---:|---:|---:|---:|
| Scalar bank, signed repeated uses combined | 1.248e−17 | 6.169e−19 | 1.552e−18 | 2.831e−19 |
| Scalar bank, separate absolute bound for every use | 1.250e−17 | 2.451e−17 | 1.557e−18 | 2.827e−18 |
| Native projection roundoff | 4.339e−21 | 1.686e−21 | 3.098e−22 | 2.977e−22 |
| One binary64 epsilon per graph/target before cancellation | 8.704e−16 | 2.511e−16 | 4.829e−14 | 4.319e−14 |
| Measured numerator holdout model | 1.958e−14 | 5.574e−15 | 1.601e−11 | 1.431e−11 |
| Joint four-source model | 2.046e−14 | 5.826e−15 | 1.605e−11 | 1.436e−11 |

The joint UV estimates are 3.03e−8 and 3.10e−5 of the central gluon sums at 500 GeV and 1 TeV. The displayed extra central digits support signed reproducibility checks.

The scalar bank supplies one complex absolute error per Laurent coefficient and master. Within each parent, the native reduction propagates those errors into 16 helicities and three colours. The portable checker combines the linear weights of the *same* parent coefficient across the vacuum insertions, proper s vertex and UV counterterm before taking its magnitude. This preserves, for example, the exact ε¹ box cancellation from `P_K[-1]+z[-1]=0`. Different parent/helicity radii are added in absolute value. The separate-uses row discards cancellation between uses. It illustrates the dependence on correlations and is excluded from the joint row.

Projection roundoff covers the 106-bit sum and conversion to binary64. The one-epsilon row propagates each absolute graph/target contribution before cancellation. The holdout row scales this same sensitivity by the larger of the measured Cartesian and target residuals for each class, in units of one binary64 epsilon. Every contributing graph had held-out samples. This model assumes that the observed residual represents the unsampled numerator error. The joint row adds the four component radii before calculating the Hermitian square, including quadratic and cross terms. The estimates use deterministic perturbations with no assumed sampling distribution.

The Hgg* transfer normalization in production comes from an independent one-loop parameter integral. The fitted diagnostic uses `F=Σq t_q* a_q / Σq |t_q|²`, with `a_q=(A_ab−A_ba)/2`. Its exact componentwise sensitivity is `δF ≤ Σq |t_q| δa_q / Σq |t_q|²`. Multiplying by the modulus of the proper vertex for each helicity, then summing with the Born weight, gives its finite interference envelope. The scalar-bank envelopes for the fitted R₁ and R₂ checks are 7.37e−20 and 5.13e−21 GeV⁻² at 500 GeV, and 1.02e−19 and 5.76e−21 GeV⁻² at 1 TeV. These radii refer only to the fitted comparison. The native central proper vertex has zero dependence on that fit. [Fit sensitivities and signed source-by-source bounds](reconstruct.py)

The older production fixture reported 4.148e−17 and 6.360e−18 GeV⁻² for the **bare interference** alone. Adding its separate UV and square bounds gives 7.725e−17 and 1.038e−17 GeV⁻². That historical calculation used a heuristic transfer-fit bound. The table above and the direct transfer integral supersede those estimates. The original signed results, their hash and their changes against this release are preserved. The manifest lists the three original Rust example digests separately from the current release sources. The current examples regenerate the portable schema with the corrected normalization and diagnostics. [Historical and reviewed numerical receipt](fixtures/verification.json)

In qqbar the five heavy scalar series are separately perturbed at their supplied radii. Their projection onto the vacuum insertion and the metric/momentum triangle currents gives a finite-sum envelope of 1.141e−18 bare and 1.151e−19 UV at 500 GeV, and 3.864e−19 bare and 1.581e−19 UV at 1 TeV. The products include the quadratic perturbation and the same `P+z` cancellation. These quark radii cover the supplied scalar quadrature variation. [Propagated quark components](fixtures/results.json)

## Thresholds, gauge checks and independent scope

Two production quadratures use 360×360 nodes with contour scale 1.0 and 280×280 with scale 0.7. The quoted scales are divided by the largest dimensionless invariant in the deformation. At 500 GeV the pair lies at `K²/m_t²=4.08454`, just above the two-top threshold. The alternate-minus-production **complex** gg UV sum is −1.60354e−19−4.54676e−18 i GeV⁻² at 500 GeV and −2.11758e−22−5.29396e−23 i GeV⁻² at 1 TeV. These are observed numerical differences and are reported separately from the propagated source models. The finite quark independent checks, massive open-current quadrature comparison and production/variation diagnostics accompany the amplitudes. The analytic massive proper-vertex check reaches the finite order relevant to the two-loop result. Its ε¹ coefficient has quadrature and longitudinal tests.

The independent review reduced the D-dimensional massive triangle to A₀, B₀ and C₀ without the native two-dimensional integration. The finite discrepancy for R₁/R₂ was 9.67e−15–3.50e−14 relative on the reviewed currents. Contracting each of the three legs against its momentum gave residuals below 9.8e−14. An independent shift of a physical polarization leaves its tested open-H and R₁ subcurrents invariant. These checks and the public all-helicity longitudinal tests cover the stated subcurrents and gauge. A general off-shell or all-graph longitudinal identity is outside this fixed-event physical calculation. The public independent code and the separate review use the same Weyl-current library and underlying analytic identities. [Independent tensor reduction](vertex_pv.py) · [Fresh spinor reconstruction](independent.py) · [Reviewed numerical Ward and polarization tests](fixtures/verification.json)

The coarse native smoke grids use 64/48 nodes. The final binary evaluated both events in 16.13 seconds in this mode. At 500 GeV the largest finite transfer-component difference between the 64- and 360-node results was 3.31e−5 for R₁ and 4.94e−5 for R₂ relative. The measured real UV interference shift was +3.93e−12 GeV⁻². Separately, the review’s 80-node contour test at scale 0.6 differed by 1.12e−4 for R₂. Near threshold the coarse-grid error can therefore reach order 1e−4. The release requires the two production grids. [Production, variation and smoke evidence](fixtures/verification.json)

For the six bare gg boxes, the integral-only cross-check replaces all 14 ordered scalar columns using the authors’ eight finite-regulator AMF measurements at 1 TeV and a mass-ray transport from that same boundary to 500 GeV. Both packets use raw `d^D k/(iπ^(D/2))`, dimensionless masses and invariants, `D=4−2ε` and the +i0 sheet. Each key checks the four massive propagators for box columns 67–69, all six corner intervals, and each master’s position in the frozen ordering. All six coordinates including `m_H²/m_t²` agree with the event momenta within 1.3e−15 on `max(1,|coordinate|)`. The calculation restores `−exp[ε(γ_E+ln(μ²/m_t²))]/(16π²m_t)` before dressing the Born-projected parent. The 1 TeV coefficient extraction uses the finite-regulator data and, for some columns, separately known lower orders. The two event comparisons share the published AMF boundary. [Published AMF source](https://github.com/Philipp-Alexander-Kreer/TTH/tree/13118efec74c5bfc81fba7c3df6194fea185f748/one_loop_amflow) · [1 TeV extraction](../one_loop_squared/fixtures/squared_masters_gg_1tev.json.gz) · [500 GeV transport](../one_loop_squared/fixtures/squared_transport_500gev.json.gz)

| Signed effect on the complex bare six-box finite interference, GeV⁻² | 500 GeV | 1 TeV |
|---|---:|---:|
| Replace just the three scalar boxes at ε¹ | −1.916e−21−2.300e−21 i | +1.088e−22−2.741e−22 i |
| Replace all 14 master columns through ε¹ | +5.940e−22+1.176e−21 i | −3.925e−22+1.664e−23 i |
| Sum of propagated absolute errors of both scalar sources for those 14 columns | 6.501e−19 | 7.596e−19 |

This tests the scalar inputs consumed by the projected six-box parent at ε¹. Both sides use the same native six-box numerator, reduction and spin/colour weights. The independent finite MadLoop box projection supplies the additional external amplitude check used for the UV result, where the positive-order box input cancels. The spin-summed **bare** gg result therefore has 38/44 graphs reproduced with independent currents and six more with independent scalar sources under a shared reduction. [Signed master replacements by column](fixtures/box_masters.json) · [Portable replay](box_masters.py)

## Measured execution

A clean Git archive ran the frozen census, signed sewing, independent currents and six-box scalar replacement in 1.90 seconds under Python 3.14.10. These four checks also passed on Python 3.11.15, 3.12.13 and 3.13.13. The exact native option compares every native field other than its timing objects.

The historical single-threaded native binary evaluated both events and both grids in 159.16, 191.83 and 195.00 seconds in three production runs on itphlies. The historical clean replay including a quark census, classification, the numerical binary and checks took 194.28 seconds with already compiled binaries. The 44–47 seconds seen per point in the original fixture covered its 360-node vertex only. The original log did not time its second vertex grid separately. [Audited historical timings](fixtures/verification.json)

With the final six-box reduction weights exported, a warm native run took 123.34 seconds for both channels, both events, both grids, the independent mixed-sector library cross-check and the separate three-point CDR comparison. Native parent construction took 0.47 seconds once for the two points. The CDR comparison took a further 0.10 seconds within the above total. All times below are wall seconds on one numerical thread, with frozen scalar inputs.

| Native stage in that run | 500 GeV | 1 TeV |
|---|---:|---:|
| Quark massive scalars | 0.021 | 0.004 |
| Quark contraction and assembly | 0.054 | 0.051 |
| Gluon open-line preparation | 0.077 | 0.076 |
| Gluon one-loop parent projections | 3.665 | 2.898 |
| Gluon proper vertices, 360-node grid | 33.933 | 34.125 |
| Gluon proper vertices, 280-node grid | 20.598 | 20.841 |
| Gluon sewing, 360-node and 280-node grids | 0.102 + 0.027 | 0.099 + 0.028 |
| Gluon mixed-sector library comparison | 2.958 | 3.066 |
| Complete gluon calculation including remaining operations | 61.418 | 61.188 |

The native numerator projection, scalar lookup and finite sewing run at the two supplied phase-space points. Fresh generation of the 82-master bank, public AMF samples and earlier scalar transport lies outside every timing here. A separately measured contour calculation of 48 positive-order massive triangles and boxes across six events took 38.99 seconds, including 0.73 seconds for the eight 1 TeV cells. [Separate scalar integration cost](../benchmarks/closed-higgs-three-gluon.md#physical-1-tev-anchor) The calculation gives no measured runtime for arbitrary kinematics, for deriving a symbolic function of all invariants, or for the full zero-light-flavour amplitude.

## End-to-end clean archive replay

The release compiled from an archive with a fresh binary directory using the locked, locally cached Cargo dependencies. The archive contained the public source and fixtures. It had no Git metadata or private campaign. The project launcher supplied the local Symbolica licence at runtime. Cargo used four build jobs and the physical calculation ran on one numerical thread. The final native output reproduced every frozen field after removing only timing objects.

| Measured stage | Wall seconds |
|---|---:|
| Locked release compilation, four build jobs | 1470.81 |
| Quark directed generation (647 → 6) | 0.75 |
| Gluon directed generation (5,678 → 44) | 6.22 |
| Compare complete selected routes | 0.10 |
| Native two-event physics with both grids | 131.67 |
| Independent sewing and literature tables | 0.31 |
| Independent spinors and tensors | 1.81 |
| Independent six-box scalar replacement | 0.20 |
| **Complete cold build and replay** | **1611.86** |

Within this cold-build replay, the two native points took 63.29 s gg and 0.067 s qqbar at 500 GeV, and 67.71 s gg and 0.055 s qqbar at 1 TeV. Compilation and one-time graph construction are outside those point times. A separate six-job cold build of the preceding release source took 1,045.28 seconds and 1,187.76 seconds end-to-end. It produced the same deterministic earlier physics fields. [Full command and point timings](fixtures/verification.json)
