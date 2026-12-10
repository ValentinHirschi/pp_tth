# g g → t t̄ H at two loops, n_l¹: 26 three-point graphs with a light-quark bubble on a gluon

Values for 26 two-loop graphs of g g → t t̄ H. In each graph, a closed light-quark loop (a bubble, n_l¹, per light flavour) sits on the gluon of a one-loop three-point subgraph that is attached to the top line. The values are the bare interference with the full gg Born, 2 Σ B* M_G. They are given per graph at the archived 500 GeV event, for ε⁻³…ε¹, in 4 charts (raw or exp measure, μ² = 1 GeV² or μ = m_t), split into the metric part, the longitudinal part and their total.

**This is a gauge-dependent and polarisation-reference-dependent subset of one channel.** Values are released **per graph only**. No class sum or other sum of these values is physical, and none is presented as physical here. The 26 are not bundled with the `gg-light-massless72` package, and they are not bundled with the four three-gluon twin graphs D0143, D0144, D0146 and D0147, which were not computed here. See [Read this first](#read-this-first).

The full per-graph table is [`fixtures/values.json.gz`](fixtures/values.json.gz); every entry is [Re, Im, dRe, dIm]. The script [`verify.py`](verify.py) uses only the Python standard library. It re-assembles the table from the shipped per-job Laurent tables and runs 13 checks and 4 negative controls; its record is [`results.json`](results.json). The tests in [`tests/run_tests.py`](tests/run_tests.py) need numpy and mpmath. They rerun the shipped integrator on all 26 graphs and run the integrator controls.

## Read this first

1. **Scope: 26 triangles, no boxes.** The producer's stage 1 + 2 has 28 graphs: these 26 three-point graphs and the two box graphs D0431 and D0432. The two box graphs D0431 and D0432 are not released, and this package contains no number for them. Their longitudinal parts are fixed by an exact Ward–Takahashi identity, box^L = −Vg^L, with the partners D0432 ↔ D0443 and D0431 ↔ D0449, and their metric parts will follow after an independent evaluation.
2. **Per graph, with labels.** Every number carries its reference, measure, scale and scheme (see [Conventions](#observable-and-conventions); the same labels are in `values.json.gz`).
   - The 26 are a Feynman-gauge subset. Every value depends on the gauge and on the gluon polarisation reference.
   - Changing the reference from the opposite beam to the top momentum changes the ε⁰ total of every graph, by 3.6 × 10⁻⁴ to 48 % (check C8). The top-reference totals are shipped next to the beam-reference ones.
   - The class sums in the producer's record are bookkeeping only. They are not given here.
3. **Not bundled.**
   - `gg-light-massless72`: separate methods and a separate review.
   - The 4 three-gluon twins (D0143, D0144, D0146, D0147) and the 24 collinear graphs of the same 54-graph census: not computed here.
   - The scientifically valuable test is reference independence of the complete n_l¹ gg set. It needs all of these together and is not done here.
4. **Two uncertainty levels.**
   - The entries' `d` is the producer's internal method variation, about 10⁻¹³ relative. It is supported by the producer's own checks only.
   - The **independently verified** levels are about 5 × 10⁻¹¹ for the metric parts, 4 × 10⁻⁸ for the longitudinal parts and 2 × 10⁻⁷ for the totals at ε¹.
   - See [Uncertainty](#uncertainty).
5. **Corrections to the producer's record.** The private producer handoff is not edited. Its statements that the independent review found wrong are corrected here: see [Corrections (F1–F3)](#corrections-to-the-producers-record-f1f3).
6. **One kinematic point.** Only the archived 500 GeV event.

## Observable and conventions

These are the same as for the public gg packages; the independent review used the same conventions ([`review/independent-review.json`](review/independent-review.json), `conventions_of_every_number`).

- **Observable.** 2 Σ_{h,c} B* M_G, complex: Re is the signed "2Re" interference coefficient and Im its imaginary companion.
  - Units: GeV⁻².
  - Per light flavour (n_l = 1, T_F = 1/2).
  - Summed over the 16 helicity configurations and the explicit SU(3) colours, with no averaging.
- **Scheme, gauge, couplings.** HV: D = 4 − 2ε, Tr 1 = 4, four-dimensional external states. Feynman gauge. g_s = |g_Htt| = 1. Bare: no counterterms, LSZ factors or IR subtraction.
- **Reference.** `metric`, `long` and `total` use the opposite-beam gluon polarisation reference (public `kin.py` basis `helicity`). `total_ref_top` uses the top-momentum reference ε → ε − (ε·p₃)/(p_i·p₃) p_i (central values only). `shift_ref_top_minus_beam` is their difference.
- **Measure and scale (charts).**
  - `raw`: (μ²)^ε/(16π²) d^Dk/(iπ^{D/2}) per loop.
  - `exp`: `raw` × e^{2γ_E ε}.
  - μ² = 1 GeV² (`*_mu2=1`) or μ = m_t (`*_mu=mt`).
  - The μ and exp charts are exact transports of the raw μ² = 1 Laurent series.
- **Event.** The archived 500 GeV gg point of `benchmarks/two-loop-complete-mixed-gg.json`, with m_t = 173.3 GeV and m_H = 125 GeV.
- **Components.**
  - `metric`: the g^{μν} part of the dressed gluon propagator.
  - `long`: the k^μ k^ν part.
  - `total = metric + long`.
- **Orders.** ε⁻³…ε¹ (ε⁻⁴ vanishes; ε⁻³ is an analytic zero, given at its noise level with `d` ≥ |c|).

## The 26 graphs

| class | graphs | integrator geometry | Ward partner (longitudinal) |
|---|---|---|---|
| stage 1, VH | D0433, D0434 | one top off shell | D0444, D0450 (n_g = 0) |
| stage 1, Vg | D0443, D0449 | one top off shell | D0444, D0450 (n_g = 1) |
| stage 2, Abelian beam vertex | D1042, D1049, D1057, D1059, D1064, D1074, D1086, D1091 | one top off shell | D1078, D1065, D1071, D1082, D1066, D1077, D1089, D1095 (n_g = 1) |
| stage 2, Abelian beam vertex | D1073, D1085, D1096, D1097 | both tops off shell | none |
| stage 2, Higgs vertex, t channel | D1044, D1051, D1070, D1080 | one top off shell | D1090, D1094, D1072, D1083 (n_g = 0) |
| stage 2, Higgs vertex, t channel | D1067, D1084 | both tops off shell | none |
| stage 2, four-gluon vertex | D0845, D0846, D0847, D0848 | top + massless gluon | none |

The census of the 54 graphs, the native ids and the 14 public calibration self energies are in [`fixtures/census.json`](fixtures/census.json). None of the 26 is in the public 101-graph union (check `census`). The Ward partners are public self-energy graphs, and their longitudinal parts are computed here in closed form ([`fixtures/ward-pairs.json`](fixtures/ward-pairs.json)).

**Ward-pair colour factor.** The pair relation is X^L + (−1/8)^{n_g} SE^L = 0, where n_g is the number of gluon vertices spanned between the two loop tops. For one spanned vertex, T^b T^a T^b = (C_F − C_A/2) T^a, so c_X/c_SE = −1/(2 N C_F) = −1/8 exactly. **(−1/8)^{n_g} is exact for n_g = 0 or 1 only. These are the only values that occur here** (6 pairs with n_g = 0, 10 with n_g = 1). It would not be exact for n_g = 2 (T^b T^a T^c T^b = −T^a T^c/6 + δ^{ac}/4).

### ε⁰ at μ = m_t, raw measure, opposite-beam reference (central values; `d` and all other orders and charts in `values.json.gz`)

| graph | class | geometry | metric ε⁰ (2Re, 2Im) | long ε⁰ (2Re, 2Im) | total ε⁰ (2Re, 2Im) | total, top ref. ε⁰ (2Re) |
|---|---|---|---|---|---|---|
| D0433 | VH | one-off-shell-x0 | -8.669905e-07, 1.567847e-07 | -2.707428e-07, -8.653871e-08 | -1.137733e-06, 7.024604e-08 | -1.112841e-06 |
| D0434 | VH | one-off-shell-x0 | -7.737300e-07, 1.134631e-07 | -2.409484e-07, -9.388551e-08 | -1.014678e-06, 1.957759e-08 | -9.920996e-07 |
| D0443 | Vg | one-off-shell-x0 | -1.240141e-07, -5.002660e-08 | 3.384285e-08, 1.081734e-08 | -9.017123e-08, -3.920926e-08 | -8.824021e-08 |
| D0449 | Vg | one-off-shell-x0 | -1.026103e-07, -4.690503e-08 | 3.011855e-08, 1.173569e-08 | -7.249178e-08, -3.516935e-08 | -7.088426e-08 |
| D1042 | abelian-beam-vertex | one-off-shell-x0 | 9.714963e-08, 1.662215e-21 | -3.485465e-08, 8.996978e-22 | 6.229498e-08, 2.561913e-21 | 6.117345e-08 |
| D1049 | abelian-beam-vertex | one-off-shell-x0 | 5.298179e-08, 8.454140e-22 | -1.581993e-08, 4.490431e-22 | 3.716186e-08, 1.294457e-21 | 3.465768e-08 |
| D1057 | abelian-beam-vertex | one-off-shell-x0 | -7.138950e-08, -1.805795e-21 | 1.461183e-08, -9.797140e-22 | -5.677767e-08, -2.785509e-21 | -5.628324e-08 |
| D1059 | abelian-beam-vertex | one-off-shell-x0 | -9.606868e-08, -2.423645e-21 | 2.335306e-08, -1.229911e-21 | -7.271562e-08, -3.653556e-21 | -7.239209e-08 |
| D1064 | abelian-beam-vertex | one-off-shell-x0 | -6.371941e-08, -9.730894e-22 | 1.402572e-08, -5.452467e-22 | -4.969369e-08, -1.518336e-21 | -4.962574e-08 |
| D1073 | abelian-beam-vertex | all-off-shell | 2.997261e-08, -5.573231e-09 | 1.535818e-10, -4.580237e-09 | 3.012619e-08, -1.015347e-08 | 2.828063e-08 |
| D1074 | abelian-beam-vertex | one-off-shell-x0 | -1.107219e-07, -1.685842e-21 | 2.329444e-08, -9.437227e-22 | -8.742746e-08, -2.629564e-21 | -8.717205e-08 |
| D1085 | abelian-beam-vertex | all-off-shell | 5.770760e-08, -2.101071e-08 | 4.456098e-09, -1.408330e-08 | 6.216370e-08, -3.509401e-08 | 6.116926e-08 |
| D1086 | abelian-beam-vertex | one-off-shell-x0 | 7.244406e-08, 6.867205e-22 | -2.296252e-08, 4.462973e-22 | 4.948154e-08, 1.133018e-21 | 5.066504e-08 |
| D1091 | abelian-beam-vertex | one-off-shell-x0 | 6.394001e-08, 6.933554e-22 | -2.005497e-08, 3.934290e-22 | 4.388505e-08, 1.086784e-21 | 4.519216e-08 |
| D1096 | abelian-beam-vertex | all-off-shell | 4.468676e-08, -8.860259e-09 | 3.749736e-09, -7.498245e-09 | 4.843650e-08, -1.635850e-08 | 4.912656e-08 |
| D1097 | abelian-beam-vertex | all-off-shell | 3.464335e-08, -1.320019e-08 | 4.332401e-09, -5.706128e-09 | 3.897575e-08, -1.890632e-08 | 4.025377e-08 |
| D1044 | higgs-vertex-t-channel | one-off-shell-x0 | -2.066445e-06, 3.395881e-07 | -6.102141e-07, -2.276451e-07 | -2.676659e-06, 1.119431e-07 | -2.695899e-06 |
| D1051 | higgs-vertex-t-channel | one-off-shell-x0 | -2.207938e-06, 2.702481e-07 | -7.363436e-07, -3.017434e-07 | -2.944282e-06, -3.149530e-08 | -2.975614e-06 |
| D1067 | higgs-vertex-t-channel | all-off-shell | 5.998271e-07, -1.159999e-21 | -1.624917e-07, -5.274182e-23 | 4.373354e-07, -1.212741e-21 | 4.375630e-07 |
| D1070 | higgs-vertex-t-channel | one-off-shell-x0 | -1.610986e-06, 2.660782e-07 | -5.267551e-07, -1.753377e-07 | -2.137741e-06, 9.074049e-08 | -2.136127e-06 |
| D1080 | higgs-vertex-t-channel | one-off-shell-x0 | -3.593176e-06, 6.934033e-07 | -1.081166e-06, -3.335386e-07 | -4.674342e-06, 3.598647e-07 | -4.701878e-06 |
| D1084 | higgs-vertex-t-channel | all-off-shell | 9.472804e-07, -1.913477e-21 | -2.519089e-07, 7.488363e-23 | 6.953715e-07, -1.838593e-21 | 6.980994e-07 |
| D0845 | four-gluon-vertex | four-gluon | -3.940235e-08, -3.601329e-08 | -1.227478e-09, 4.468149e-09 | -4.062983e-08, -3.154515e-08 | -3.459346e-08 |
| D0846 | four-gluon-vertex | four-gluon | -5.602451e-08, -3.840220e-08 | 4.373186e-09, -1.600208e-08 | -5.165132e-08, -5.440429e-08 | -4.213597e-08 |
| D0847 | four-gluon-vertex | four-gluon | 2.689364e-08, 2.285029e-08 | -1.227478e-09, 4.468149e-09 | 2.566616e-08, 2.731843e-08 | 1.062637e-08 |
| D0848 | four-gluon-vertex | four-gluon | 2.511268e-08, 3.637839e-08 | -5.636449e-09, -1.642596e-08 | 1.947623e-08, 1.995243e-08 | 5.980716e-09 |

## How the values are obtained

- **Numerators.** The numerators come from the public routes (`gg-factorized-top-current/fixtures/native-one.json.gz`) and the public `qqbar-topline-eight-bubble` Dirac and integration modules, which are imported unchanged.
  - They form projected tables: the 16-helicity, colour-summed interference with the Born, as polynomials in D and Feynman parameters, for the metric and longitudinal parts of the dressed gluon.
  - For the four-gluon graphs, [`code/fourgluon.py`](code/fourgluon.py) adds the four-gluon vertex.
- **Bubble.** The light-quark bubble makes the gluon power 1 + ε (metric) or 2 + ε (longitudinal). The remaining one-loop three-point integral is done in Feynman parameters, at fixed complex ε on a Cauchy circle (K24: 24 nodes, radius 0.07). The Laurent coefficients ε⁻⁴…ε² follow from the circle.
- **Integrator: [`code/integ_x0.py`](code/integ_x0.py), for every triangle.**
  - The dressed-line parameter x₀ and the Cheng–Wu variable t give U = 1 + x₀ and F = Q(t) + x₀ S(t), where Q is quadratic and S = Σ x_i L'_i is linear.
  - The t interval is split at the exact zeros of Q and of S, with Duffy corners.
  - t is not deformed. Instead x₀ is rotated by exp(−i sign(S) φ) with φ = 0.3, so **Im F ≤ 0 holds literally at every point**.
  - Three geometry kinds occur: one top off shell, both tops off shell, and top + massless gluon (four-gluon graphs).
  - [`code/compute.py`](code/compute.py) holds the per-graph jobs and the geometry selection.
- **Central value and `d`.** The central value is the grid t4 (384 × 384 points). `d` is the producer's internal method variation:
  - the grid ladder t2/t3/t4 (ratio rule r < 0.8, otherwise 4 max(d₁, d₂), with the graph flagged in `ladder_flags`);
  - a second rotation angle φ = 0.6 at t4;
  - a second circle K32 at t3;
  - the contributions are combined as max(ladder, contour) + extraction, per Re and Im, and added linearly for totals and transports.
- **Self energies** (the 14 calibration and Ward-partner graphs). A closed-form ₂F₁ on the circle is the central value. A quintic one-dimensional ladder and the second circle give the delta.
- **Assembly.** [`verify.py`](verify.py) re-assembles every released number from [`fixtures/runs.json.gz`](fixtures/runs.json.gz), the per-job Laurent tables of the producer's runs. The result equals [`fixtures/values.json.gz`](fixtures/values.json.gz) bit for bit: 8,320 numbers.

## Checks, and who did them

### Independent review: the release gate

The independent review was done by **Claude Opus 5.5, fresh context, separate account, single-model review acting as release gate**. Its full record is shipped unchanged: [`review/independent-review.json`](review/independent-review.json) (sha256 `4e03655a…352e`; its body hash is in its `signature` block). Also shipped are its pre-registration [`review/preregistration.md`](review/preregistration.md) (sha256 `aebc3cdb…a71d`) and its incident log [`review/incidents.txt`](review/incidents.txt), with process ids redacted.

- **Method.** The reviewer wrote their own Feynman rules from the native edge lists and used explicit Clifford matrices in d_s = 4, 6, 8 and explicit SU(3) matrices, including the four-gluon vertex. They derived the bubble independently. They integrated in nested Feynman parameters, with the dressed-line parameter in closed form and a one-dimensional real-line integration split at the zeros, and took the Laurent coefficients from 20 Chebyshev ε nodes. This is a different integral representation from the producer's.
- **Blind values.** 8 graphs cover every sub-class: D1042 and D1085 (Abelian, one and both tops off shell), D1044 and D1067 (Higgs vertex, one and both off shell), D0845 and D0848 (four-gluon), D0443 (Vg) and D0433 (VH).
  - Their metric and longitudinal parts were computed and frozen with a hash before any producer value was opened. The frozen file is [`fixtures/review-predictions-frozen.json`](fixtures/review-predictions-frozen.json), sha256 `db494e66…2605`.
  - **960 numbers compared, 960 AGREE** under the pre-registered tolerances. `verify.py` re-runs this comparison against the released table.
- **Verdict.** "Release after listed fixes": fixes F1–F5 and gates G1–G5. The metric parts of the boxes are not independently validated (G3), so they are withheld here.
- **Deviations from the reviewer's own pre-registration** are quoted from the record's `unmet_or_failed_first`:
  - Calibration on the public quark-channel VH/Vg numbers was replaced by two public dressed top self energies (D0444, D1065, reproduced to ≤ 4 × 10⁻¹²).
  - d_s = 4, 6, 8 was used instead of 4…10. The numerator degree in d_s is ≤ 2 and the fit residuals are 10⁻¹⁴.
  - The reviewer's delta uses per-order relative floors that were fixed before unblinding.
  - The reviewer's evaluation of the box metric parts did not finish: one ε node took more than 16 minutes, and the run was stopped by its process id.
- **Conduct notes** are quoted from the record:
  - A `pkill -f` with a name pattern was issued by mistake. It matched no process; the reviewer's own test was then stopped by process id.
  - A third short timing process briefly exceeded the two-worker limit and was stopped by process id.
  - Short bookkeeping scripts ran next to the workers.
  - One duplicate run occurred, with identical output.
  - The review made no licensed native runs, no Cargo builds, no cluster jobs, no pushes or posts and no edits to the producer's files.

### Producer

The producer ran these checks on their own numbers:

| check | what it compares | result |
|---|---|---|
| C1 | 14 public self energies (closed form) vs the public 2Re | worst 2.9 × 10⁻¹³ |
| C3 | the integer-power control (below) vs COLLIER, all 26 triangles | worst ε⁰ 1.7 × 10⁻¹³, ε⁻¹ 1.0 × 10⁻¹² |
| C5 | the 16 Ward pairs | 88 values, worst 1.6 × 10⁻¹³ |
| C6 | Laurent zeros | ≤ 1.5 × 10⁻¹⁶ |
| C7 | causal side | literal Im F ≤ 0 on every integ_x0 run; see F3 |
| C8 | reference shift | every graph moves |
| C10 | the public point map vs integ_x0 on the 16 one-off-shell triangles (dressed) | worst ε⁰ 4.6 × 10⁻¹⁴ |
| V4 | a tree-level gg → gg Ward check of the four-gluon vertex | 4.8 × 10⁻¹⁵ |

### This package: `verify.py` (standard library only)

`python3 -B verify.py` takes well under a second and about 20 MB. It checks:

| check | what | result |
|---|---|---|
| `pins` | sha256 of every fixture and of the 4 public inputs (`fixtures/pins.json`) | 13 equal |
| `census` | 2 VH + 2 Vg + 12 Abelian + 6 Higgs-vertex + 4 four-gluon; disjoint from the public union; no number for D0431, D0432 | pass |
| `assembly` | the released table = assembly of the per-job Laurent tables | 8,320 numbers, worst 0 |
| `C1_calibration` | 14 public self energies, μ = m_t, raw and exp, ε⁻²…ε⁰ | 84 values, worst 2.9 × 10⁻¹³ (≤ 10⁻⁹) |
| `C3_integer_power` | gluon power 1, integ_x0 at t3 and t4 vs COLLIER | 104 values, worst ε⁰ 1.7 × 10⁻¹³ (≤ 10⁻⁷), ε⁻¹ 1.0 × 10⁻¹² (≤ 10⁻⁹) |
| `C5_ward_pairs` | X^L + (−1/8)^{n_g} SE^L = 0, ε⁻²…ε¹, Re and Im | 88 values (46 with n_g = 1), worst 1.6 × 10⁻¹³ |
| `C5_ward_pairs_top_ref` | the same in the top-momentum reference | 88 values, worst 1.6 × 10⁻¹³ |
| `C6_laurent_zeros` | \|c₋₄\|, \|c₋₃\| ≤ 10⁻⁹ \|c₋₂\| of the total (\|c₋₁\| where c₋₂ = 0: four-gluon) | 40 graphs, worst 8.2 × 10⁻¹⁷ |
| `C7_causal_side` | max Im F/\|F\| over every integ_x0 run entering a released number | 286 runs, max 0 |
| `C8_reference_shift` | the top reference moves every graph at ε⁰ | 3.6 × 10⁻⁴ … 0.48 |
| `review_agreement` | the review's frozen blind values vs the released table, the review's own rule | 960/960 AGREE |
| `F4_d12_identity` | see [F4](#f4-the-d12--m_t-replacement-is-now-a-momentum-identity) | fires on D0846, D0848 only |
| `F5_integrator_control` | see [F5](#f5-integrator-integer-power-control-and-the-libraries) | pass |

**Negative controls.** Each control mutates one input and must make a named check fail for the stated reason. All 4 do:

| control | breaks | observed |
|---|---|---|
| `drop_ward_colour_factor` | C5 | all **46** n_g = 1 values fail (X^L/SE^L = +1/8, not −1); none of the 42 n_g = 0 values does |
| `swap_polarisation_reference` | review agreement | the top-reference totals disagree with the review's opposite-beam values for **all 8** sampled graphs (180 values) |
| `flip_i0` | C5 | the self energies' closed form on the anti-causal sheet (i0 → −i0): 24 **Im** parts fail in the 8 pairs whose self energy is above threshold; Re parts cannot see the sheet |
| `perturb_one_value_1e-9` | C5 | D0443 long, raw, ε⁰, Re × (1 + 10⁻⁹): exactly that value fails (D0443 + D0444) |

### This package: `tests/run_tests.py` (numpy, mpmath)

Running `tests/run_tests.py` with numpy 2.5.5, mpmath 1.3.0 and Python 3.14 (single thread, about 3 minutes) gives:

- **Rerun.** The metric and longitudinal parts of **all 26** triangles at grid t3, with the shipped code, equal the producer's run records **bit for bit** (worst relative difference 0, including D0846 and D0848 under the new F4 rule).
- **Geometry.** The geometry kinds and breakpoints equal those of the released runs. The F4 before/after comparison is described below. Im F ≤ 0 holds on the t3 point set of every graph.
- **Integrator control.** See F5.

## Corrections to the producer's record (F1–F3)

The producer's private handoff is not edited. The corrected statements are these.

### F1: the ~10⁻⁸ integer-power offset is not due to the public point map

The producer's record says that the ~1e-8 offset of the integer-power control against COLLIER came from the public point map (`qqbar-topline-eight-bubble/integ.py`). **That is wrong.**

- The public fixed-rotation algorithm agrees with COLLIER to **1.2 × 10⁻¹⁴** on D0433.
- The offset (1.4474916685 × 10⁻⁸ on D0433) comes only from the producer's private `phi_mode='auto'` variant. That variant chooses the rotation side after the (t, u) deformation has moved the zero of F, and puts **11,239** points on the anti-causal side.

The review reproduced both numbers, and `fixtures/integrator-control.json` reproduces the first with the shipped code. The `auto` variant is in no public code path, and it never entered a released number: every triangle uses integ_x0.

### F2: which longitudinal parts have no Ward partner, and what anchors them

The longitudinal parts **without** a Ward partner are:

- D1067 and D1084 (Higgs vertex);
- D1073, D1085, D1096 and D1097 (Abelian beam vertex, both tops off shell);
- D0845, D0846, D0847 and D0848 (four-gluon).

The longitudinal parts of D1044, D1051, D1070 and D1080 **are** paired (C5, n_g = 0). The producer's record had this list wrong.

- **Independent anchors.** The independent review anchors the unpaired longitudinal parts of **D1067, D1085, D0845 and D0848**, at ≤ 4.3 × 10⁻⁸ at ε⁰.
- **Method validation only.**
  - The longitudinal part of **D0449** has no independent anchor. It is checked only by the producer's own Ward pair D0449 + D0450, which `verify.py` re-runs.
  - The unpaired longitudinal parts of **D1073, D1084, D1096, D1097, D0846 and D0847** have neither a Ward partner nor an independent value.
  - These seven longitudinal parts rest on validation of the method on graphs of the same geometry kind: the same integrator, and independently verified graphs of the same kind.

### F3: the amended C7 criterion is superseded and is not a passed control

After seeing data, the producer amended C7 to "Im Q ≤ 0 at y = 0, and no zero of F swept by the y rotation". That wording admits regions with Im F > 0, which is exactly the failure mode of F5. It is **superseded and not listed as a passed control**.

Every released triangle is integrated with integ_x0, which meets the **literal** criterion Im F ≤ 0 at every point. `C7_causal_side` tests that criterion over all 286 runs that enter a released number; the largest Im F/|F| is 0.

## F4: the d12 = m_t² replacement is now a momentum identity

integ_x0 needs d12 = (r₁ − r₂)² of the two non-dressed lines.

- **Before:** the producer snapped d12 onto m_t² whenever the two agreed to 10⁻¹² relative.
- **Now:** `integ_x0.stable_quad` sets d12 = m_t² only when the integer momentum coefficients prove the identity. That is, when r₁ − r₂ = ±p₃ (top) or ±p₄ (antitop), the on-shell external momenta.

The before/after comparison over all 26 triangles (`fixtures/geometry.json`, check `F4_d12_identity`):

| graph | r₁ − r₂ | d12 from the event | old rule (10⁻¹²) | new rule (identity) | d12 used |
|---|---|---|---|---|---|
| D0846 | p₄ (antitop) | 30032.89000000003 (8.5 × 10⁻¹⁶ off) | fires | fires | 30032.890000000003 = float(173.3)² |
| D0848 | p₃ (top) | 30032.890000000025 (7.3 × 10⁻¹⁶ off) | fires | fires | 30032.890000000003 |
| other 24 | — | — | does not fire | does not fire | unchanged |

Both rules fire on the same two graphs and use the identical d12, so the Q(t) coefficients are **bit-for-bit identical** for all 26 graphs. The rerun of all 26 at t3 with the new rule equals the released runs bit for bit, so **no released number changes**.

## F5: integrator, integer-power control and the libraries

**Shipped code.** The package ships:

- `code/integ_x0.py`;
- the geometry selection in `code/compute.py`;
- `code/integ_ext.py`, kept only for the negative control below. It contains the fixed rotation of the public algorithm generalised to two non-zero L′_i.

The producer's `phi_mode='auto'` is not in any shipped file.

**The integer-power control (C3).** Set the gluon power to exactly 1 (no bubble) and keep D = 4 − 2ε. Then the projected metric table of a graph is an ordinary one-loop three-point tensor integral, and COLLIER can compute it.

- The recipe is [`code/check_c3.py`](code/check_c3.py) with [`code/collier/cll_coefs.f90`](code/collier/cll_coefs.f90) and [`code/collier/collier_wrap.f90`](code/collier/collier_wrap.f90).
- To run it:
  1. Build the wrapper with gfortran against COLLIER 1.2.x (GPL-3, for example the copy in MG5_aMC HEPTools) into `code/collier/libcllcoefs.so`.
  2. Run `python3 -B code/compute.py int:NAME RUNDIR` for each graph.
  3. Run `python3 -B code/check_c3.py RUNDIR c3.json`.
- The COLLIER values (V₋₁, V₀, raw measure, μ² = 1) are stored in [`fixtures/integer-power-control.json`](fixtures/integer-power-control.json). `verify.py` compares the producer's integrals at t3 and t4 with them.
- Thresholds: ε⁰ ≤ 10⁻⁷, ε⁻¹ ≤ 10⁻⁹. Where COLLIER's pole is zero (the four-gluon graphs), ε⁻¹ is compared relative to |V₀|.

**Documented negative control: why the protocol's fixed-rotation integrator is wrong on D1073.**

- D1073 has both loop tops off shell, with L′ = m_t² − r² = −6.8 × 10⁴ and +1.1 × 10⁵ GeV². So S = Σ x_i L′_i **changes sign inside the simplex**: S < 0 on 73 % of the deformed points.
- The fixed ray x₀ → x₀ e^{iφ} then puts F on the anti-causal side (max Im F/|F| = +0.30).
- A pointwise choice of the rotation side does not repair this either: the (t, u) deformation is driven by dQ, not dF.
- integ_x0 does not deform t. It rotates x₀ by exp(−i sign(S) φ) on intervals split at the exact zeros of S.

Integer-power control at grid t3 against COLLIER, ε⁰ (`fixtures/integrator-control.json`, check `F5_integrator_control`):

| method | D1073 (both off shell) | D0433 (one off shell) |
|---|---|---|
| integ_x0 (shipped, used for every released number) | **9.96 × 10⁻¹⁶** (ε⁻¹ 1.05 × 10⁻¹⁵): passes 10⁻¹⁵ | 1.24 × 10⁻¹⁴ |
| fixed rotation (the public algorithm, `integ_ext.oneloop2`) | **2.55 × 10⁻³**: fails | 1.24 × 10⁻¹⁴: passes (F1) |
| pointwise rotation (`auto`, not shipped; review record [`fixtures/review-integrator-reproduction.json`](fixtures/review-integrator-reproduction.json)) | **2.52 × 10⁻³**: fails | 1.45 × 10⁻⁸ (11,239 flipped points) |

The D1073 integ_x0 value is at the binary64 floor.

- With numpy 2.5.5 (the environment of the producer and the review), the shipped code reproduces the recorded 9.956637594152795 × 10⁻¹⁶ bit for bit.
- With numpy 2.5.2 the same code gives 1.02 × 10⁻¹⁵ (a different summation order), 2 % above the 10⁻¹⁵ bound. That run differs from the recorded run by 1.3 × 10⁻¹⁵ relative.
- The 10⁻¹⁵ bound is therefore met in the reference environment only. In any environment, the control separates the methods by twelve orders of magnitude.

**Which one-loop libraries can reproduce this control.** The control is a massive three-point tensor integral, rank ≤ 4, through ε⁰, in HV. This summary comes from the project's evaluation of the three Rust libraries (NinjaRS 41e2123, TIRust e4f03f1, oneloopmaster ffdf9b1). None of them was run for this package, and nothing new was built.

| library | can it reproduce the control? | why |
|---|---|---|
| **COLLIER 1.2.9** (used) | yes | tensor coefficients through ε⁰ with its own masters: the only master-independent reference |
| **TIRust** (crate `iregi-rust`) | yes, through ε⁰ | Cartesian tensor integrals N ≤ 6, rank ≤ 6, with UV and IR poles separated; the HV μ² terms come from `dimension_shift`; on-shell legs must be given as supplied invariants, not coordinates. Its masters come from oneloopmaster, so it checks the reduction but not the masters. |
| **NinjaRS** | yes in principle, through ε⁰ | integrand reduction (any N, rank ≤ N + 2); the HV rational terms must come from `MuTensorNumerator`, because `--r2` is FDH only; its binary64 fast engine refuses lanes with spacelike cut planes, which the t-channel graphs may need. Its masters come from oneloopmaster. |
| **oneloopmaster** | no | scalar A0, B0, C0, D0 through ε⁰ (A0 and B0 through ε¹) and bubble tensors only, so no rank > 0 triangles; its README calls it "not publication-ready" |

No library goes beyond ε⁰ for a triangle. The three Rust libraries link Symbolica, which has its own licence terms. The released numbers, `verify.py` and the tests need none of them.

## Uncertainty

Two levels, both to be quoted:

1. **Producer internal.** The entries' `dRe` and `dIm` are the internal method variation (grid ladder, second rotation angle, second circle), about **10⁻¹³ relative** (10⁻¹⁴ to 10⁻¹²). This level is supported by the producer's own checks only: C1 2.9 × 10⁻¹³, C3 1.7 × 10⁻¹³ and C5 1.6 × 10⁻¹³. It is not an independent error.
2. **Independently verified (the review, 8 graphs).** At raw μ² = 1, the worst relative differences between the review's blind values and the released ones (re-computed by `verify.py`) are:

| component | ε⁻¹ | ε⁰ | ε¹ |
|---|---|---|---|
| metric | 3.5 × 10⁻¹¹ | 1.9 × 10⁻¹¹ | 4.1 × 10⁻¹⁰ |
| long | 3.7 × 10⁻⁸ | 1.6 × 10⁻⁸ | 8.9 × 10⁻⁷ (of a component) |
| total | 3.4 × 10⁻⁹ | 2.0 × 10⁻⁹ | 1.8 × 10⁻⁷ |

That is about **5 × 10⁻¹¹** for the metric parts, **4 × 10⁻⁸** for the longitudinal parts and **2 × 10⁻⁷** for the totals at ε¹. These are limited by the review's own resolution, not by the released values.

The review found no factor-2 error in `d`: the factor 2 of 2 B* M is in the prefactor before any delta is formed, the deltas add linearly, and the transports use Σ|a_k| δ. The μ and exp charts are exact transports. ε¹ is anchored only by the review's 8 graphs.

## Checks changed after seeing results

These are the producer's changes, with the review's judgement (record `post_hoc_changes`). No threshold was moved.

- **C5 colour factor.** The relation was first evaluated as X^L + SE^L = 0, and 46 values failed, all in the n_g = 1 pairs. It was then re-evaluated with (−1/8)^{n_g} from the colour algebra. The review: "legitimate correction, not fitted", derived independently. The 40 components set aside (below 10⁻¹² of the modulus) are Im parts of real-valued pairs (|value| ≤ 6 × 10⁻²⁰), that is, analytic zeros.
- **C3, ε⁻¹.** The comparison is normalised to |V₀| where COLLIER's pole is zero (the four-gluon graphs). Legitimate.
- **V4.** One trial was skipped because its Ward violation was itself at round-off. Legitimate.
- **d12 snap.** Legitimate (exact on-shell kinematics). It is now an identity rule: F4.
- **C7 wording.** Not acceptable as a control and superseded: F3.
- **Integrator switch to integ_x0.** Accepted, but the stated reason was wrong: F1.

This package's own definitions:

- `C6` follows the producer's definition (on the total, normalised to |c₋₁| where c₋₂ vanishes). A first draft of `verify.py` normalised each component to its own c₋₂, which is meaningless for the four-gluon graphs whose c₋₂ vanishes. That draft was replaced before release.
- The review-agreement summary reports ε⁻¹…ε¹ only, because ε⁻² of the four-gluon graphs is an analytic zero.

## Cost

Producer, single-thread workers (wall seconds for the jobs behind the released numbers; from the producer's `costs_measured`):

- 26 triangle jobs: 1,509 s.
- 26 top-reference triangle jobs: 738 s.
- 26 integer-power jobs: 267 s.
- 2 × 14 self-energy jobs: 68 s.
- Total: about 2,580 s, with a peak RSS of 210 MB.
- Not counted: the producer's box jobs (700 s, withheld graphs), its 3 negative-control jobs (25 s) and superseded runs.

This package:

- `verify.py`: 0.1 s and 19 MB.
- `tests/run_tests.py`: about 3 minutes in one thread.

Details are in [`costs.json`](costs.json).

## Reproduce

From a checkout of the repository (no private path, no licensed component, no network):

```sh
cd benchmarks/gg-light-bubble-three-point26
python3 -B verify.py                         # standard library; prints VERIFY: PASS and compares with results.json
OMP_NUM_THREADS=1 uv run --no-project --with numpy==2.5.5 --with mpmath --with sympy \
    python -B tests/run_tests.py             # numpy: rerun of all 26 at t3, geometry/F4, integrator control
# full production job of one graph (all grids, both contours, both circles; minutes per graph):
OMP_NUM_THREADS=1 uv run --no-project --with numpy==2.5.5 --with mpmath --with sympy \
    python -B code/compute.py tri:D1073 out/   # also tric:NAME:helicity_ref_top, int:NAME, se:NAME
```

- Each job's `rec` block is the corresponding entry of `fixtures/runs.json.gz`: `tri`, `tric_ref_top`, `int`, or `se` and `se_ref_top`.
- The code imports the public modules of `benchmarks/qqbar-topline-eight-bubble` and `benchmarks/gg-factorized-top-current` by relative path. These inputs are pinned in `fixtures/pins.json`.
- The COLLIER recipe for C3 is under [F5](#f5-integrator-integer-power-control-and-the-libraries).

## Gate-by-gate status

| gate | status |
|---|---|
| F1 | corrected statement above; the public fixed rotation reproduced at 1.24 × 10⁻¹⁴ on D0433 |
| F2 | corrected list; review anchors for D1067, D1085, D0845, D0848; method-only status of D0449 and the six unpaired parts stated |
| F3 | amended C7 superseded, not a control; the literal Im F ≤ 0 holds on all 286 runs |
| F4 | identity rule in `integ_x0.stable_quad`; fires on D0846 and D0848 only; Q(t) and every released number unchanged |
| F5 | integ_x0 and the geometry code shipped with tests; no `auto`; negative control (fixed rotation and auto fail, integ_x0 passes 10⁻¹⁵ in the reference environment); COLLIER recipe; library table |
| G2 | per graph, labelled; no physical sums; not bundled |
| G3 | the boxes are withheld (no number), as stated in [Read this first](#read-this-first) |
| G4 | both uncertainty levels |
| G5 | rerun recipe without private paths or licensed components; verifier run from a clean archive of the release commit (release receipt); 4 negative controls fail for the stated reason |

## Not established

- **The box graphs D0431 and D0432**: not released (G3).
- **No independent value** for the longitudinal part of D0449, for the unpaired longitudinal parts of D1073, D1084, D1096, D1097, D0846 and D0847, or for any part of the 18 graphs outside the review's sample. These rest on the producer's checks and on validation of the method on graphs of the same geometry kind (F2).
- **ε¹**: anchored only by the review's 8 graphs. The μ and exp charts are exact transports.
- **Gauge and reference independence**: not testable on this subset. It needs the complete n_l¹ gg set (the 24 collinear graphs, the 4 twins, these 26, the boxes and the massless 72).
- **Four-gluon colour at loop level**: confirmed by the review for D0845 and D0848 only. D0846 and D0847 rest on the tree-level V4 check and on C3.
- **Other kinematic points**: none; only the archived 500 GeV event.
