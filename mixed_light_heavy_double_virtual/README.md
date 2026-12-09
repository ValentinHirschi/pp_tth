# Mixed light–heavy double virtual for q q̄, gg → t t̄ H

The coefficient of `n_l n_h` in the NNLO double virtual is **D_lh = 2 Re⟨B|M₂,lh⟩ + 2 Re⟨L|H⟩**. Here L and H are the one-loop amplitudes per closed light and massive top flavour. The first summand comes from the released two-loop amplitudes. The second contracts the one-loop colour vectors across 16 physical helicities. The tables give each finite summand, its signed sum and a conditional absolute uncertainty. The machine-readable results cover ε⁻⁴ through ε⁰. [HV values and individual helicities](fixtures/results.json) · [CDR spin sums](fixtures/cdr.json)

The archived 500 GeV event has m_t = 173.3 GeV and μ² = 1 GeV². The 1 TeV event uses the authors’ kinematics with μ = m_t = 175 GeV. The coefficients have units GeV⁻² and include two powers of 1/(16π²), unit g_s and unit Higgs–top vertex y_t/√2. Multiply by (16π²)² to quote the coefficient in the α_s/(4π) expansion with the common Born coupling removed. All displayed values sum external spins and colours without averaging. The physical-state initial averages for SU(3) are 1/36 (q q̄) and 1/256 (gg). The flavour multiplier of D_lh for five light species and one top is 5.

## HV finite coefficients

| Event | Channel | Scheme | Born × two loop | One-loop cross | Signed sum | Conditional δ sum |
|---|---|---|---|---|---|---|
| 500 GeV | q q̄ | bare | 1.871157158e-05 | 9.285479712e-06 | 2.799705129e-05 | 6.42e-19 |
| 500 GeV | q q̄ | 5F UV = hard | -3.039620047e-06 | -1.590116100e-06 | -4.629736147e-06 | 1.90e-19 |
| 500 GeV | gg | bare | 3.266649880e-06 | -2.563033836e-08 | 3.241019541e-06 | 6.92e-16 |
| 500 GeV | gg | 5F UV | -2.284108467e-07 | -1.877924451e-06 | -2.106335297e-06 | 8.72e-15 |
| 500 GeV | gg | minimal hard | 1.623883266e-06 | -2.563033836e-08 | 1.598252927e-06 | 6.88e-16 |
| 1 TeV | q q̄ | bare | -5.602011912e-08 | 2.575110245e-09 | -5.344500887e-08 | 5.32e-20 |
| 1 TeV | q q̄ | 5F UV = hard | -3.431250893e-08 | 1.342891534e-08 | -2.088359359e-08 | 2.81e-20 |
| 1 TeV | gg | bare | 2.989362350e-08 | -5.708217027e-09 | 2.418540647e-08 | 4.36e-13 |
| 1 TeV | gg | 5F UV | 5.201615621e-09 | -1.793373203e-08 | -1.273211641e-08 | 2.13e-12 |
| 1 TeV | gg | minimal hard | 1.742713062e-08 | -5.708217027e-09 | 1.171891360e-08 | 4.36e-13 |

Use the real part of each oriented complex product. The machine-readable imaginary part of 2⟨L|H⟩ is a phase-sensitive diagnostic. Adding the opposite orientation in the physical square cancels it. Conjugation is coefficientwise at real ε on the +i0 sheet. The quark colour basis (octet, singlet) has metric diag(2,9). In the gluon basis (TᵃTᵇ,TᵇTᵃ,δᵃᵇ1) the metric rows are (16/3,−2/3,4), (−2/3,16/3,4) and (4,4,24).

## UV renormalization, minimal IR subtraction and scale

The UV amplitudes use α_s⁽⁵⁾(μ) in MS with the top decoupled, and on-shell top mass, Yukawa and external residues. Write c=(4/3)T_F/(16π²), T_F=1/2. The MS light counterterm adds cB/ε. The quark heavy counterterm adds z_h B with z_h=(c/ε)(μ²/m_t²)^ε exp(γ_E ε)Γ(1+ε). The gluon heavy one-loop amplitude is finite and has equal bare and UV values. The minimal Becher–Neubert Z operator has Z₁[l]=0 in q q̄, Z₁[l]=c/ε in gg, and Z₁[h]=Z₂[lh]=0. Hence H₂[lh]=M₂,UV[lh]−Z₁[l]M₁,h and H₁[l]=M₁,l,UV−Z₁[l]B. [Native two-loop scheme](../TWO_LOOP_LIGHT_FLAVOUR.md) · [One-loop light weights and spin sums](../src/two_loop/double_polarization/light_squared_double_virtual.rs)

For q q̄ the UV and hard terms agree. Its bare double pole is 6c²ΣB, split as 4c²ΣB in the two-loop term and 2c²ΣB in the square cross. The hard poles vanish in both channels. For gg the UV sum has a simple pole 2c V₀ with V = 2⟨B|M₁,h⟩. Each summand contributes c V₀. All ε⁻⁴ and ε⁻³ entries vanish. The stored quark UV and hard pole residuals reflect the precision of the archived inputs.

At fixed momenta let ℓ=ln(μ'²/μ²). Bare two-loop products acquire exp(2εℓ). In gg the finite hard and UV sums have slopes −c Re V₀ and +c Re V₀, respectively. The finite bare/hard square cross is scale independent. At 500 GeV both native two-loop scales are available. At μ=m_t the bare, UV and hard totals are −1.910875566e−7, −2.770177529e−7 and −2.310646173e−7 GeV⁻². The one-loop parts at that scale use exact Laurent rescaling. In q q̄ the UV/hard finite slope is −3c Re V₀ with V the UV heavy projection. The quark scale check re-evaluates the polarization factors at a second scale and rescales the original bare heavy current. Independent quark two-loop samples at the second scales remain unavailable. [Scale inputs and signed checks](fixtures/checks.json)

## CDR finite coefficients

| Event | Channel | Scheme | Born × two loop | One-loop cross | Signed sum | Conditional δ sum |
|---|---|---|---|---|---|---|
| 500 GeV | q q̄ | bare | 2.077611252e-05 | 1.031775018e-05 | 3.109386271e-05 | 6.71e-19 |
| 500 GeV | q q̄ | 5F UV = hard | -3.039620047e-06 | -1.590116100e-06 | -4.629736147e-06 | 1.90e-19 |
| 500 GeV | gg | bare | 3.754545600e-06 | -2.563033836e-08 | 3.728915261e-06 | 6.92e-16 |
| 500 GeV | gg | 5F UV | -7.278307997e-07 | -2.377344404e-06 | -3.105175203e-06 | 8.73e-15 |
| 500 GeV | gg | minimal hard | 1.623883266e-06 | -2.563033836e-08 | 1.598252927e-06 | 6.88e-16 |
| 1 TeV | q q̄ | bare | -4.739526885e-08 | 6.887535378e-09 | -4.050773347e-08 | 6.68e-20 |
| 1 TeV | q q̄ | 5F UV = hard | -3.431250893e-08 | 1.342891534e-08 | -2.088359359e-08 | 2.81e-20 |
| 1 TeV | gg | bare | 9.139181373e-08 | -5.708217027e-09 | 8.568359670e-08 | 4.36e-13 |
| 1 TeV | gg | 5F UV | -5.933173321e-08 | -8.246708086e-08 | -1.417988141e-07 | 2.13e-12 |
| 1 TeV | gg | minimal hard | 1.742713062e-08 | -5.708217027e-09 | 1.171891360e-08 | 4.36e-13 |

**Quark channel.** With L=P_l(s)B, the CDR heavy Born projection adds ε(e₀w₀+e₁w₁) for the Born and metric-triangle currents. The momentum-triangle overlap vanishes along an extra-dimensional axis. A direct Dirac trace at the event momenta gives (e₀,e₁)=(−3.14250119416e−3,−3.13742277950e−4) at 500 GeV and (−2.22029152572e−4,−2.79247271582e−5) at 1 TeV. These values predict the bare CDR cross and recover the independently supplied bare/UV CDR two-loop projections. Fitting e₀,e₁ back from two bare two-loop coefficients is retained as a consistency check. Reproducing those same two fitted constraints supplies no independent test. The separate n_l² CDR projection checks e₀. [Direct trace and gluon projection](cdr.py) · [Native quark spin basis](../src/two_loop/double_polarization/uncertainty.rs)

**Gluon channel.** For every physical or extra-dimensional state, L_bare=L_hard=W J_c with regular W, and M₁,h is finite. Extra spin multiplicities are O(ε), so the bare and minimal hard crosses through ε⁰ have zero poles and a common HV/CDR finite limit. The known two-loop hard interference is also finite for every external state. The UV cross adds (c/ε) V and therefore needs the finite shift c ΔV₁. The measured ΔV₁ sums the open-H heavy, symmetric closed-H and 20-parent closed-H commutator projections. It is −1.18297856774e−4−6.78699446584e−8i at 500 GeV and −1.52860469684e−5−2.85449359382e−6i at 1 TeV. Dropping the symmetric class changes each result. The separate historical open-H bare and symmetric-Compton UV CDR−HV projections recover their respective components. A further open-H check uses the external finite MadLoop heavy/light Born ratio multiplying the light extra-spin projection. The bare or hard ε¹ cross needs the unmeasured evanescent ⟨J_c|M₁,h⟩. [Historical symmetric Compton projection](../benchmarks/two-loop-closed-higgs-compton.json) · [Three-class native construction](../examples/two_loop_mixed_gg.rs) · [Commutator measurement and two-scale test](../benchmarks/renormalization/closed-higgs-commutator-cdr.json) · [CDR and HV Born–heavy overlaps](../benchmarks/two-loop-complete-mixed-gg.json)

The native gluon CDR two-loop inputs are at μ=m_t. At 500 GeV the μ²=1 GeV² table transports their bare, UV and hard finite parts with the displayed scale laws. A separate calculation starts from the native μ²=1 HV table and adds the scale-independent CDR−HV shift. At 1 TeV the table reads the native CDR two-loop values at the requested scale. In both cases the CDR one-loop cross is reconstructed from the stated spin identities.

## Homogeneous quadratic flavour contribution

For two independent closed-flavour counts the degree-two part is n_l² D_ll + n_l n_h D_lh + n_h² D_hh. At (n_l,n_h)=(5,1) its weights are 25, 5 and 1. The existing full one-loop square at (5,1) already includes all three quadratic square terms. Adding this degree-two double virtual to that full square would count those square terms twice. The degree-zero and single-closed-loop coefficients remain outside this sum. This table uses HV external states. D_hh has equal UV and minimal-hard values since its IR subtraction vanishes. [All powers, weights and finite error components](fixtures/monomials.json)

| Event | Channel | Scheme | D_ll | D_lh | D_hh | 25 D_ll + 5 D_lh + D_hh | Conditional δ sum |
|---|---|---|---|---|---|---|---|
| 500 GeV | q q̄ | bare | 1.830210094e-05 | 2.799705129e-05 | 1.023386804e-05 | 6.077716479e-04 | 4.65e-18 |
| 500 GeV | q q̄ | 5F UV = hard | 9.349611971e-06 | -4.629736147e-06 | 6.943570476e-07 | 2.112859756e-04 | 1.15e-18 |
| 500 GeV | gg | bare | -1.940319177e-07 | 3.241019541e-06 | 3.874138126e-06 | 1.522843789e-05 | 2.39e-14 |
| 500 GeV | gg | 5F UV | 9.475859022e-08 | -2.106335297e-06 | 1.925264696e-07 | -7.970185262e-06 | 4.94e-14 |
| 500 GeV | gg | minimal hard | -9.776841507e-08 | 1.598252927e-06 | 1.925264696e-07 | 5.739580729e-06 | 9.27e-15 |
| 1 TeV | q q̄ | bare | -2.168336612e-08 | -5.344500887e-08 | -7.620208055e-09 | -8.169294054e-07 | 6.53e-19 |
| 1 TeV | q q̄ | 5F UV = hard | 9.094358533e-11 | -2.088359359e-08 | 3.166897517e-09 | -9.897748082e-08 | 2.99e-19 |
| 1 TeV | gg | bare | -8.825123717e-10 | 2.418540647e-08 | 4.747495476e-07 | 5.736137706e-07 | 1.82e-11 |
| 1 TeV | gg | 5F UV | -1.605445990e-09 | -1.273211641e-08 | 4.625240326e-07 | 3.587273008e-07 | 2.50e-11 |
| 1 TeV | gg | minimal hard | -1.123490244e-09 | 1.171891360e-08 | 4.625240326e-07 | 4.930313444e-07 | 1.65e-11 |

## Source precision and covariance

- The quark heavy input supplies complex changes of its three current weights under variations of each massive scalar cell. Each repeated use of a cell is combined over helicities, currents and Laurent orders before its magnitude is taken. Gluon propagation contracts the complex light vector with the colour metric before applying each ordered parent radius. Sources include the scalar bank, projection roundoff, one-ulp numerator variation and the parent holdout sensitivity model. The fixed-event difference between the two gluon heavy modules is an additional measured contribution. Their shared heavy scalar data limit the independence of that comparison. The light-scalar term, the light–heavy variation product and a binary64 contraction sensitivity are recorded separately. [Sourcewise cross-term responses](errors.py) · [Heavy input models](../double_heavy_double_virtual/verification.md)
- The two-loop quantities carry the native scalar error model at the quoted order and a separate binary64 storage allowance of one ulp per nonzero component. The sum also accounts for rounding its signed central value. At the 500 GeV gluon alternate scale the bare finite model adds 2|ℓ| times its simple-pole radius and the hard model adds |ℓ| times the UV simple-pole radius. The CDR UV cross includes the observed commutator numerator sensitivity and the scalar envelopes on the CDR−HV Born-interference shift. No statistical covariance matrix accompanies these inputs. Summand errors, and the three flavour errors weighted 25/5/1, are added in absolute value to allow arbitrary correlation. The earlier heavy square constrains the component along H alone. Its norm error cannot determine the response along L. [HV source models](fixtures/results.json) · [CDR source models](fixtures/cdr.json)
- These conditional envelopes cover the supplied variations. Numerator holdouts model further errors, and central inter-module agreement uses some common inputs. Unmeasured open-current integration systematics, numerator effects absent from the native two-loop or evanescent budgets, and common biases have no independent numerical upper bound here. Digits beyond the displayed envelopes identify the replayed central values. At 1 TeV the gluon UV and hard HV totals have conditional absolute sensitivities 2.13e−12 and 4.36e−13 GeV⁻², respectively.

## Highest supported orders

The complete two-channel mixed result and the HV three-monomial table end at ε⁰, the highest order in the gluon two-loop source. At the two quark events the inputs support the full bare/UV/hard mixed sum through ε¹ and the UV/hard one-loop cross through ε² after analytic pole cancellation.

The isolated HV **gluon one-loop cross** is tabulated through ε¹ at both events. The table gives the coefficient of X=2⟨L|H⟩ per unit n_l n_h in GeV⁻². Re X enters the physical square. Im X records the orientation, with the light amplitude conjugated. Each δ is a conditional radius for the complex coefficient.

| Event | Scheme | Re X[1] | Im X[1] | δ |
|---|---|---:|---:|---:|
| 500 GeV, μ²=1 GeV² | bare = minimal hard | +5.21819621e−7 | +2.51938466e−8 | 1.10e−14 |
| 500 GeV, μ²=1 GeV² | 5F UV | +1.03291400e−5 | +4.74627164e−8 | 1.51e−14 |
| 1 TeV, μ=m_t | bare = minimal hard | −1.60675272e−8 | +1.71534317e−8 | 2.19e−12 |
| 1 TeV, μ=m_t | 5F UV | +1.38238891e−8 | +1.76352045e−8 | 2.20e−12 |

The finite bare light and heavy amplitudes give X_bare[1] = 2⟨L₀|H₁⟩ + 2⟨L₁|H₀⟩. Minimal IR subtraction removes the light UV counterterm c B/ε and leaves the same cross. In the 5F UV scheme X_UV[1] = X_bare[1] + c V₂, where V₂=[ε²] 2⟨B|H⟩ and c=1/(24π²). The undisplaced heavy projection in the mass-insertion release supplies V₂ directly at each event scale. Its separate native helicity vectors through ε² reproduce both parts of X[1] from four real squared norms to within 2.00e−18 GeV⁻². Their Born projections reproduce the native helicity and spin sums through ε². Summing the seven undisplaced graph classes reproduces the five native coefficients to within 1.61e−20 GeV⁻². Transport between the two directly evaluated scales leaves at most 8.7e−19 GeV⁻². These checks share the upstream scalar measurements. [Signed coefficients, sourcewise errors and residuals](fixtures/gg-positive-cross.json) · [Portable calculation](positive_cross.py) · [Native heavy source and controls](../benchmarks/renormalization/gg-heavy-mass-insertion/README.md)

For X_bare[1] the error model propagates the light and heavy input variations described above, including the measured holdout sensitivity of the six heavy parents. The additional native V₂ radius combines scalar, projection-roundoff and one-ulp numerator responses. Its contributions |c|δV₂ are 4.13e−15 and 6.07e−15 GeV⁻² at 500 GeV and 1 TeV. The UV budget adds the two radii and arithmetic allowances in absolute value, allowing the shared heavy inputs to be correlated. The native V₂ export supplies its combined error, with no separate integration or holdout radius at this order. [Input-error construction](../benchmarks/renormalization/gg-heavy-mass-insertion/README.md) · [Gluon error propagation](errors.py)

A blind reconstruction used an analytic light loop, an explicit Gell-Mann colour sum and the native heavy helicities. Its six signed complex ε¹ coefficients agree within 2.00e−18 GeV⁻² of the table. A separate calculation from the momenta reproduced the ε² Born projection of the 20 non-box graphs to 2.17e−11 relative at 500 GeV and 2.65e−14 at 1 TeV. For the six boxes, two mutually independent direct integrations now reproduce the class through ε², both the central value and the mass derivative. Their V₂,box agrees with native to 2.5e−14 at 500 GeV (μ²=1 GeV²) and 6.1e−14 at 1 TeV, so c|ΔV₂,box| ≤ 1.6e−19 GeV⁻². These boxes have |V₂,box|/|V₂| of 1.415 (500 GeV) and 0.694 (1 TeV) at μ=m_t. At the 500 GeV release scale μ²=1 GeV² the share is 0.402. At 1 TeV the lower-order numerator holdout sensitivity reached 332 times the one-ulp response. If a similar ratio applied to a numerator-dominated V₂ error, its contribution could be comparable to the quoted 2.20e−12 GeV⁻² UV radius. For the box share, 69% of |V₂| there, the direct check bounds the difference by 1.3e−21 GeV⁻². The quoted radii are unchanged, and the order-two holdout itself still has no separate measurement. The X_bare[1] box share assumes a light factor L = W J_c and has no native counterpart. Its two direct evaluations agree to 7e−20 GeV⁻² at 1 TeV but only to 1.6e−13 GeV⁻² at 500 GeV, which is above the bare radius. [Six-box class check](../benchmarks/renormalization/gg-heavy-six-boxes-check/README.md) [Blind reconstruction and error comparisons](fixtures/gg-positive-review.json) · [Independent class currents](../benchmarks/renormalization/gg-heavy-mass-insertion/independent_currents.py)

Both ordered HV vectors reach ε², which also supplies the central inputs for the bare/hard cross at that order. The native ε² heavy error is exported for its Born projection only. An ε² UV cross would additionally require the ε³ Born–heavy projection. For a CDR cross at ε¹, the bare/hard term needs the evanescent commutator–heavy overlap and the UV term also needs [ε²](V_CDR−V_HV). The HV native vectors carry four-dimensional external spins. [CDR coverage](fixtures/cdr.json)

## Independent checks and literature coverage

- Four real squared norms with relative coefficients ±1 and ±i recover both parts of the oriented cross in an orthogonal SU(3) basis. This route reads the double-heavy helicities directly. It checks 960 oriented coefficients, all 180 unit-monomial entries, the 60 physical 25/5/1 entries and 120 entries at two alternative flavour points. It uses separate raw light and heavy two-loop projections for D_ll and D_hh. A 12-point flavour interpolation, a finite-regulator fit and explicit Gell-Mann index sums supply further controls. [Orthogonal-colour replay](audit.py) · [Residuals and counts](fixtures/audit.json)
- In q q̄ an exact light polarization times the Born–heavy projection recovered from the separate two-loop UV map agrees with the primary complex cross to 2.5e−13 c²ΣB. External MadLoop gives the quark UV/hard finite check at 500 GeV. In gg the external MadLoop antisymmetric colour projection tests the bare/hard finite cross at both events. Every gluon row is joined by its signed helicity tuple. The largest of these complex MadLoop differences is 4.5e−11 c²ΣB. [Numerical checks](fixtures/checks.json) · [MadLoop quark input](../benchmarks/oracle/qq_heavy.csv) · [MadLoop gluon input](../benchmarks/oracle/two_loop_gg/closed_higgs_colours.csv)
- The earlier **two-loop Born interference** has quark CDR benchmarks at three Agarwal et al. points. The largest of 12 nonzero bare/UV comparisons is 1.12 times the stated numerical uncertainty. In gg the Chen et al. real UV simple pole agrees at their first point within 0.502 of a rounding interval. These references use different events and cover the interference component. Neither supplies a numerical benchmark for the one-loop mixed square cross or its signed sum. [Agarwal et al., Tables 1–2](https://arxiv.org/html/2402.03301v3#S3) · [Chen et al., two-loop IR singularities](https://arxiv.org/abs/2202.02913) · [Native benchmark conversions](../TWO_LOOP_LIGHT_FLAVOUR.md)

A separately written review reconstructed quark currents, massive form factors and the CDR spin corrections with explicit Clifford matrices in D=4,6,8. The two quark evanescent constants agree within 4.9e−16 relative. Its largest complex bare CDR total differences over the five Laurent orders were 1.50e−17 GeV⁻² at 500 GeV and 6.52e−22 GeV⁻² at 1 TeV. These are observed differences with a separate numerical integration; the sourcewise envelopes above describe the production inputs. In gg, integer-dimensional D=4,5,6 spin sums with physical D=4 MadLoop checks reproduce the full heavy extra-spin projection to 8.02e−16 and 2.18e−15 relative. The separate 20-parent commutator measurement is a common input. The review confirmed all 25/5/1 sums. [Independent methods, residuals and evidence digests](fixtures/independent-review.json)

## Inputs and reproduction

The manifest pins the paths, SHA-256 digests and Git blobs of all upstream files at commit `2182f8bb61ff6820ab17510b7750af131def6161`. The heavy events and sums are consumed directly. A separate identity digest covers 448 complex heavy cells by event, channel, four helicities, field, ordered colour and Laurent order. The same identities match the historical producer input. [Input and output manifest](fixtures/manifest.json) · [Immutable double-heavy source](https://github.com/ValentinHirschi/pp_tth/tree/2182f8bb61ff6820ab17510b7750af131def6161/double_heavy_double_virtual)

From the repository root, run the portable Python standard-library check with a separate output directory.

```sh
mixed_light_heavy_double_virtual/regenerate.sh /tmp/mixed-light-heavy-replay
```

It assembles the two signed summands, reconstructs CDR, evaluates the flavour polynomial and isolated positive-order gluon cross, runs the physics and regression controls, and compares six regenerated artifacts byte for byte. The manifest verifies the archived inputs, sources and reference products. The program reads fixed one- and two-loop data.

The original five-product finite release took 4.063 s wall (3.621 s user, 0.310 s system) in a clean Git archive. Separate invocations measured 0.246 s for mixed assembly with the error ledger, 0.231 s for the physics/CDR checks, 0.090 s for the three monomials, 0.335 s for the independent orthogonal-colour replay and 2.684 s for its 19 tests. With the one-loop vectors already in memory, the three-scheme central cross took 0.79–1.49 ms per event and channel. All five deterministic products reproduced byte for byte on CPython 3.11, 3.12, 3.13 and 3.14.

The isolated ε¹ cross, its error ledger and native four-norm and scale checks took 0.125 s wall (0.095 s user, 0.028 s system) for both events together. The six-product clean-archive replay took 3.596 s wall (3.308 s user, 0.243 s system) with 23 regression tests. All six products reproduced byte for byte on CPython 3.11 through 3.14. [Measured replay timings](fixtures/replay-times.json)

The historical light one-loop export took 324–334 s per regeneration plus any permit wait. With scalar inputs available the native gluon mixed two-loop projection took 2.75–2.89 s per event after 0.611 s setup. The double-heavy source release records separate native/compile and per-event timings. The portable timing here includes none of those upstream costs. No arbitrary new-event end-to-end timing is measured for this package. [Portable stage timings](fixtures/replay-times.json) · [Light one-loop exporter](../ONE_LOOP_SQUARED.md) · [Native two-loop timings](../TWO_LOOP_LIGHT_FLAVOUR.md) · [Heavy native timings](../double_heavy_double_virtual/verification.md)
