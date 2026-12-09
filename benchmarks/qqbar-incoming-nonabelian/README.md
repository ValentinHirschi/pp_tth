# Coupled non-Abelian light-flavour correction to the incoming q q̄ → g* vertex

This is a self-contained benchmark of the bare two-loop **eight-graph** correction to q q̄ → t t̄ H at order C_A T_F n_l. A light-quark loop couples to the incoming q q̄ g* vertex through the non-Abelian three-gluon vertex. Every number in this directory is recomputed from pinned public inputs of this repository. `verify.py` checks all of them, and `run.sh` regenerates them from scratch.

## Scope

| Role | Graphs | Notes |
|---|---|---|
| **Release** (the eight) | light-quark triangle, both orientations: D096, D097 (H next to t), D104, D105 (H next to t̄); dressed three-gluon vertex: D032, D034 (H next to t), D037, D039 (H next to t̄) | 40 flavour-blind five-flavour copies, so the five-flavour value is exactly 5 × one flavour |
| Calibration | D030/D035 (g g g vertex × light bubble), D094/D102 (Abelian vertex × light bubble) | released 12-partner graphs, compared with their published values |
| Control | D098/D106 (Abelian dressed exchange, (C_F − C_A/2) T_F) | the published historic series in `../two-loop-incoming-quark-vertex.json` |

The calibration and control graphs are evaluated by the same code but are never added into the release. `verify.py` rejects any file in which they appear in a release group.

- **Graph selection.** `census.py` selects the eight from the native inventories `../qqbar-bridge-partners/fixtures/qqbar-native-{one,five}.json.gz` by connectivity and colour. They are a subset of directed topologies: the light loop couples to the incoming vertex, and nothing sits on the top side.
- **Not claimed.** The eight are not claimed to be gauge invariant, no gauge-independence test was run, and nothing here is a physical channel total. There is no 31-graph subtotal, no counterterm is included in the released values, and there is no one-loop-squared entry.

**Colour.**
- Each triangle graph's colour has a symmetric d^{abc} part (+5/24 per orientation) and an antisymmetric f^{abc} part (−3/8 for D096 and D104, +3/8 for D097 and D105, relative to the tree T^a).
- The exact factors are −1/6 = 5/24 − 3/8 (D096, D104) and +7/12 = 5/24 + 3/8 (D097, D105).
- The two orientations have opposite colour-stripped kinematics (Furry: K(D097) = −K(D096), exact). The pair therefore sees C₉₆ − C₉₇ = −3/4 = 2 × (−3/8): the symmetric d^{abc} part cancels and the antisymmetric f^{abc} part survives doubled.
- The dressed graphs carry ∓3i/4: D032 and D037 are −3i/4, D034 and D039 are +3i/4.
- All factors are exact Gaussian rationals (`colour.py`, an sl(3) basis computation). The producer's binary64 −1/6 was 3 ulp off.
- C_A T_F n_l colour also enters graphs outside the eight: the named controls D098/D106, D094/D102 and D030/D035.

**Observable.**
- The observable is 2⟨B|M₂⟩ summed (not averaged) over helicities and colours, per light flavour, in GeV⁻². It is computed in the HV scheme, D = 4 − 2ε, Feynman gauge, with g_s = |y_t| = 1, one massive top and massless light quarks.
- The archived 500 GeV fixture uses m_t = 173.3 GeV. The authors’ 1 TeV fixture uses m_t = 175 GeV.
- Scales: μ = m_t and μ² = 1 GeV².
- Measures, per loop:
  - **raw** = (μ²)^ε/(16π²)
  - **exp** = raw × e^{γ_E ε}, so e^{2γ_E ε} overall
- Orders ε⁻⁴ … ε¹ are given for every graph, for the class and the groups `light_triangle` and `dressed_ggg`, and for the two Born contributions `born_H_next_to_t` and `born_H_next_to_tbar`. The ε⁻⁴ and ε⁻³ coefficients are zero.

## Values (class, one light flavour)

All values are in `results.json` under `values[event|scale][raw|exp]`.

Each entry holds:
- `graphs`, with the native ID of every graph;
- `groups`;
- `delta`, the uncertainty per order and per part (2Re and 2Im);
- the Born factorisation check, the cancellation ratio, and the five-flavour class.

| event, scale | measure | order | 2Re | 2Im | δ (each) |
|---|---|---:|---:|---:|---:|
| archived, μ=m_t | raw | ε^-2 | +1.557678761861e-07 | +1.669560039484e-26 | 6.0e-20 |
| archived, μ=m_t | raw | ε^-1 | +9.933142131684e-08 | +9.787184309832e-07 | 6.0e-20 |
| archived, μ=m_t | raw | ε^0 | -3.634921369470e-06 | +6.241177269593e-07 | 6.0e-20 |
| archived, μ=m_t | raw | ε^1 | +3.635471559749e-07 | -9.959466229596e-06 | 1.6e-19 |
| archived, μ=m_t | exp | ε^-2 | +1.557678761861e-07 | +1.669560039484e-26 | 6.3e-20 |
| archived, μ=m_t | exp | ε^-1 | +2.791547377630e-07 | +9.787184309832e-07 | 6.3e-20 |
| archived, μ=m_t | exp | ε^0 | -3.416453229501e-06 | +1.753980946742e-06 | 6.3e-20 |
| archived, μ=m_t | exp | ε^1 | -3.726587774715e-06 | -8.586790422454e-06 | 1.5e-19 |
| archived, μ²=1 GeV² | raw | ε^-2 | +1.557678761861e-07 | +1.669560039484e-26 | 5.5e-19 |
| archived, μ²=1 GeV² | raw | ε^-1 | -3.112617261929e-06 | +9.787184309832e-07 | 5.5e-19 |
| archived, μ²=1 GeV² | raw | ε^0 | +2.743220147052e-05 | -1.955715104702e-05 | 5.5e-19 |
| archived, μ²=1 GeV² | raw | ε^1 | -1.311806211338e-04 | +1.852410235349e-04 | 3.7e-18 |
| archived, μ²=1 GeV² | exp | ε^-2 | +1.557678761861e-07 | +1.669560039484e-26 | 4.9e-19 |
| archived, μ²=1 GeV² | exp | ε^-1 | -2.932793945483e-06 | +9.787184309832e-07 | 4.9e-19 |
| archived, μ²=1 GeV² | exp | ε^0 | +2.394269542083e-05 | -1.842728782724e-05 | 4.9e-19 |
| archived, μ²=1 GeV² | exp | ε^1 | -1.015461969185e-04 | +1.633158103942e-04 | 3.1e-18 |
| authors1tev, μ=m_t | raw | ε^-2 | +8.576446147942e-09 | +2.427562566308e-45 | 3.5e-21 |
| authors1tev, μ=m_t | raw | ε^-1 | -1.797496926890e-08 | +5.388740042456e-08 | 3.5e-21 |
| authors1tev, μ=m_t | raw | ε^0 | -1.830430116068e-07 | -1.129400628074e-07 | 3.5e-21 |
| authors1tev, μ=m_t | raw | ε^1 | +5.583323540918e-07 | -4.409633952519e-07 | 1.2e-20 |
| authors1tev, μ=m_t | exp | ε^-2 | +8.576446147942e-09 | +2.316813592599e-45 | 3.3e-21 |
| authors1tev, μ=m_t | exp | ε^-1 | -8.074051137351e-09 | +5.388740042456e-08 | 3.3e-21 |
| authors1tev, μ=m_t | exp | ε^0 | -1.980789142407e-07 | -5.073075947562e-08 | 3.3e-21 |
| authors1tev, μ=m_t | exp | ε^1 | +3.372432191396e-07 | -5.354367577610e-07 | 1.0e-20 |
| authors1tev, μ²=1 GeV² | raw | ε^-2 | +8.576446147942e-09 | +8.392887350592e-45 | 3.9e-20 |
| authors1tev, μ²=1 GeV² | raw | ε^-1 | -1.951570043529e-07 | +5.388740042456e-08 | 3.9e-20 |
| authors1tev, μ²=1 GeV² | raw | ε^0 | +2.018519044306e-06 | -1.226207622343e-06 | 3.9e-20 |
| authors1tev, μ²=1 GeV² | raw | ε^1 | -1.209957165872e-05 | +1.339185896731e-05 | 3.0e-19 |
| authors1tev, μ²=1 GeV² | exp | ε^-2 | +8.576446147942e-09 | +7.860512963191e-45 | 3.5e-20 |
| authors1tev, μ²=1 GeV² | exp | ε^-1 | -1.852560862214e-07 | +5.388740042456e-08 | 3.5e-20 |
| authors1tev, μ²=1 GeV² | exp | ε^0 | +1.798938649293e-06 | -1.163998319012e-06 | 3.5e-20 |
| authors1tev, μ²=1 GeV² | exp | ε^1 | -9.897174866987e-06 | +1.201219465561e-05 | 2.5e-19 |

**Uncertainty.** Each part (2Re, 2Im) at each order n gets

  δ_n = f · max(B, |c_n|),

where c_n is the complex coefficient and B = max_{m=−3..0} |c_m| is taken over the same block (event, scale, measure, graph or group).
- f = 1.1 × max(e_cf, e_nat, η), and the binding input is e_nat:

| Input | Symbol | Value |
|---|---|---:|
| Calibration graphs vs released closed form, raw, ε⁻⁴…ε¹ | e_cf | 6.2e-16 |
| Calibration graphs vs released native values, ε⁻⁴…ε⁰ | e_nat | 1.49e-14 |
| Born overlaps in two independent Dirac bases, plus half an ulp | η | 4.6e-16 |

- **Why the cancellation does not inflate δ.** The graphs cancel by up to a factor 63 within the class, at ε¹. That cancellation does not amplify errors:
  - Graph values and group sums are formed in 40-digit mpmath from exact coefficients.
  - The only binary64 inputs are the two Born overlaps. Each is a common factor of every graph on its Born diagram, and the class kinematic factor is the same for both diagrams.
- **No integration error.** Every master is a Gamma-function closed form. Laurent coefficients come from two contour radii, which agree to 3e-33.

## The five review items

### 1. QMC rows, deterministic masters and MB anchors (`masters_det.py`, `mb.py`, `anchors.py`)

**The 13 producer QMC rows.** `masters_det.py` computes exact Symanzik polynomials for the producer's 13 (graph:master) QMC rows. The rows reduce as follows:
- **13 distinct ordered propagator lists** (no two rows share a list);
- **8 bitwise-distinct QMC output vectors**;
- **4 distinct ordered parametric integrands**, meaning U and F are identical polynomials in the same parameter order:

| Integrand | Rows |
|---|---|
| Sunset | D096, D097 rows 0,1,1,1 and 1,0,1,0,1; D032; D034 |
| Bubble product | D096, D097 1,1,0,1,1; D030; D094 |
| Triangle-family glass | D096, D097 0,0,1,1,1,1 |
| D098 glass | D098 |

- **3 Feynman functions:** sunset, bubble product, and glass = bubble × two-on-shell-leg triangle. D098's integrand is the same glass function in another parameter order.

Why the counts differ:
- The producer used one seeded lattice per parameter count, so rows that share an ordered integrand are the same estimate.
- Their outputs differ, by up to 1e-5, only through floating-point evaluation of U and F along different momentum routings. They are not independent evidence.
- The reviewer counted 6 distinct integrals by grouping outputs that agree numerically. The exact polynomials merge further, to 4.

**Deterministic masters.** In place of QMC, each of the 3 functions is evaluated loop by loop by tanh-sinh quadrature of one-dimensional Feynman-parameter integrals. These integrals are regularised by substitution, and continued by endpoint subtraction where an exponent is ≤ 0. The quadrature runs at D = 3.4, 3.7, 3.85, 23/5 and 26/5 and is compared with the closed forms. The maximum relative difference is **4.9e-31**.

**Korobov map and the D < 11/3 condition.** The producer's map is φ(u) = u³(10 − 15u + 6u²), with φ′ = 30u²(1−u)².
- Near a face, 1 − φ(1−w) = 10w³ + O(w⁴) and φ′(1−w) = 30w² + O(w³). An integrand behaving as t^α therefore becomes (1−v)^{3α+2}.
- The QMC variance is finite iff 2(3α+2) > −1, that is α > −5/6.
- For the bubble product at the face where the parameters of one bubble vanish together:
  - U ~ t, F ~ t, and the stick-breaking Jacobian ~ t;
  - so U^{4−3D/2} F^{D−4} J ~ t^{1−D/2}, giving α = 1 − D/2.
- The variance is therefore finite iff D < 11/3.
- `masters_det.py` measures the face exponents of every ordered integrand numerically. For the bubble product it finds α = 1 − D/2: −0.7, −0.85 and −0.925 at D = 3.4, 3.7 and 3.85, with finite variance only at D = 3.4.
- Of the four integrands, only the bubble product fails, at D = 3.7 and 3.85. Its QMC errors there are not precision evidence, and neither are replicated rows.

**MB anchors (`mb.py`).** These are independent finite two-fold Mellin–Barnes representations of the six-line light-triangle top sector, for the scalar and the k₁·p₁ ISP numerator.
- **Representation.** An off-shell inner triangle is inserted into an outer triangle with two on-shell legs. For the ISP, k₁·p₁ = −x₂(E_l − E_g1)/2 + x₃/2 + (E_l − E_g1)/2 gives five terms.
- **Quadrature.** Straight contours with every Gamma argument at real part ≥ 0.05. Trapezoid rule at h = 0.02 and 0.0125 with |Im z| ≤ 10. Log Γ is computed by reflection, recurrence and Stirling.
- **Limitation.** At D = 26/5, four of the five ISP terms have no straight contour. That anchor would need residues and is reported as not evaluated. The anchors are therefore:
  - D = 26/5 scalar;
  - D = 23/5 scalar;
  - D = 23/5 k₁·p₁.
- **Agreement with IBP.** `anchors.py` reduces the same integrals by exact IBP on the native D096 family. The relative differences are:

| Anchor | MB vs IBP |
|---|---:|
| D = 26/5 scalar | 1.1e-13 |
| D = 23/5 scalar | 6.5e-14 |
| D = 23/5 k₁·p₁ | 5.9e-14 |

- **Error floor.** The step differences (7e-14) and these residuals sit at the binary64 floor of the summed log-Gamma phases. The trapezoid error, ~exp(−2πd/h) with d ≥ 0.13, is far below it.

**Exposure statement for the anchors:** saw producer milestone, code did not use producer numerical inputs; froze predictions before opening results.json. Concretely:
- `mb.py` takes no input file.
- It stores the sha256 of its prediction payload.
- `anchors.py` refuses to run unless that hash matches. It is the first step that computes a reduction.

### 2. Subtracted poles, ζ₂ and measure (`poles.py`, exact)

`poles.py` expands everything as exact Laurent series over Q[γ_E, ζ₂, ζ₃, ζ₅, …], with no floating point at any stage:
- the eight graphs' Gamma-function masters, times their exact rational IBP coefficients;
- the two forest counterterms: the light-triangle UV counterterm × the one-loop g g g vertex, and the bubble UV counterterm in the dressed propagator.

Every Gamma form is checked numerically against the evaluators (≤ 8e-30).

**Normalisation.** c_G = m² (−s − i0)^{−2ε} K_G, with K evaluated at s = −1 and μ = 1, raw measure.
- a is the sum of K over D096, D097, D032 and D034. The t̄ Born copies D104, D105, D037 and D039 are identical (`verify.py` checks this).
- b is the sum of the two counterterms. With L = ln(−s/μ²), b carries one power of (−s)^{−ε} instead of two.

Exact results:
- a₋₄ = a₋₃ = b₋₄ = b₋₃ = 0.
- The simple-pole log, −2a₋₂ − b₋₂, is 0. Locality removes all kinematic logs at the class level only: each sub-family on its own leaves a ln(−s)/ε remainder of ±4.
- a₋₂ = +5/4 and b₋₂ = −5/2.
- **The forest-subtracted class has ε⁻² = −5/4 and ε⁻¹ = 4ζ₂ − 1/24 = 2π²/3 − 1/24.** Per C_A T_F n_l, these are −5/6 and 4π²/9 − 1/36.
- **ζ₂ comes only from the light-triangle pair and its counterterm:**
  - triangle pair + counterterm: ε⁻¹ residual −61/6 + 4ζ₂ + 4γ_E;
  - dressed pair + counterterm: 81/8 − 4γ_E.
  - The γ_E terms cancel together with the L terms.
- These are statements about the forest-subtracted eight-graph class. They are neither a pure UV counterterm nor the published bare result. The bare class alone (raw) has ε⁻² = +5/4 and ε⁻¹ = 23/24 + 4ζ₂ − (5/2)γ_E.

**Measure argument.** The kinematic-log cancellation and the measure question are separate.
- A per-loop factor 1 + n₁ε + … multiplies a by its square and b by its first power. It shifts the simple pole by n₁(2a₋₂ + b₋₂) = n₁(5/2 − 5/2) = 0, using a₋₃ = b₋₃ = 0.
- Raw, per-loop e^{γ_E ε} and per-loop 1/Γ(1+ε) therefore give **identical** subtracted poles (exact).
- A common e^{2γ_E ε} applied after adding the counterterm shifts the simple pole by 2γ_E(a₋₂ + b₋₂) = −(5/2)γ_E.
- The simple-pole conversion between the two conventions is therefore 2γ_E a₋₂ + γ_E b₋₂ (per loop) against 2γ_E(a₋₂ + b₋₂) (common).
- All four conventions are written out in `poles.json` under `measure_conventions`.

### 3. The historic D098+D106 series

- `../two-loop-incoming-quark-vertex.json` (the second row of the table in `TWO_LOOP_LIGHT_FLAVOUR.md`) is **bare in the e^{2γ_E ε} measure**. This package's D098+D106 reproduces it at ε⁻³…ε¹ to 5.6e-16 in the exp measure, while the raw measure differs by 21%.
- The doc now states the measure and links here. The numeric fixtures are untouched.
- The labels D093/D101 in the first row of that doc are correct. In `../two-loop-current-graphs.json` they are the radiative-vertex graphs with a gluon exchanged inside the closed light loop, colour (C_F − C_A/2) T_F. The reviewer's remark that they come from another inventory does not hold.

### 4. Colour wording

See **Colour** above.
- The d^{abc} parts cancel between orientations, and the f^{abc} part survives doubled.
- The eight are a directed-topology subset.
- C_A T_F n_l colour also enters the named controls.
- No gauge-independence, channel-total, 31-graph or one-loop-square claim is made.

### 5. Exact factors, hashes and a cold route that analyses its own output

- **Exact factors.** Colour factors and prefactors are exact. The prefactors are i^{k−1} × sign × C, which come out real: −3/4, 3/4, 1/6, −7/12 and 1/12.
- **Integrand hashes.** `coeffs.json` records two per graph:
  - an integrand hash with exact colour;
  - the producer-compatible hash, which matches the producer for all 14 graphs.
- **Cold route.** `verify.py --cold DIR` re-derives `coeffs.json` and `route2-polys.json`, then runs census, analysis, poles and masters on **the regenerated files**.
- **Determinism.** Timings live in `*.timings.json` sidecars, so data files are deterministic and byte-comparable.
- **Inventory pins.** The gz inventories are pinned twice: the compressed bytes and the decoded payload. The producer manifest's gz hashes are of the decoded payloads.
- **History and identity.** `provenance.json` records the driver history and which files are byte- or numerically identical to the producer's. See also [Provenance](#provenance).

## Controls

**Physical controls** (all pass):
- Furry cancellation of the d-part: 4e-39.
- Graph route vs sewing route for the dressed graphs: < 1e-30.
- Hand-derived integrands vs the symbolic numerators: ≤ 1.0e-13 (binary64).
- Class-level locality: < 1e-30.
- Born factorisation of the class: < 1e-30.
- Calibration graphs vs the released values (see Uncertainty).
- Historic D098+D106 series, exp measure.

**Negative controls**, each detected by locality or by a finite shift:
- a missing orientation;
- swapped orientation colours;
- a flipped counterterm sign;
- a missing dressed side;
- the wrong i0 sheet;
- a d^{abc}-only colour.

**Corruption tests.** `verify.py --self-test` rejects 17 corruptions of:
- graph IDs (in values and census) and colour (value, d/f split);
- prefactors, routes and Born routes;
- measure, scale, five-flavour copies, values, a single graph value and δ;
- a control placed in the class, the pole verdicts, and the MB anchors.

## Provenance

Sources:
- Producer milestone `qqbar-coupled-incoming-nonabelian.json`, sha256 f70b0cce…
- Review `…-review.json`, sha256 bd2de4b9…
- The producer run directory, read only.

| Producer file | Package file | Identity |
|---|---|---|
| algebra.py, ibp.py | same | byte-identical |
| compute.py (b82d…), graphs.py | same | exact colour (only change) |
| coeffs-final.json, coeffs-replay.json | coeffs.json | exact master coefficients and producer-compatible integrand hashes identical for all 14 graphs; bytes differ (exact colour, timings in sidecar) |
| route2-polys.json | route2-polys.json | polynomials identical; bytes differ only by `fit_seconds` |
| numerator-check.json | numerator-check.json | numerically identical (last bits of D096/D104 move with exact colour) |
| results.json, census.json, masters-check.json, reduction-qmc.json | — | superseded by regenerated files |

**Driver history.**
- The producer's coeffs-final.json triangle coefficients came from an earlier compute.py (f75a…). The producer then shipped b82d…, and its replay reproduced them exactly.
- This package regenerated all 14 graphs with its own compute.py, and the result is identical to both producer files.
- The producer's stale check_masters.py hash does not apply here, because `masters_det.py` replaces check_masters.py.

## Costs

Timings are single-threaded, on a shared host under load (sidecar files):

| Step | Cost |
|---|---|
| Cold: exact IBP + Thiele reconstruction, 14 graphs (algebraic) | 582 s wall on 2 workers (largest graph D096: 212 s CPU) |
| Cold: route-2 sewing fit (algebraic) | 60 s |
| Cold: hand-derived integrand check | 7 s |
| Cold: MB anchors, 3 complete + 1 reported incomplete (numerical) | 394 s |
| Cold: IBP reduction anchors (algebraic) | 13 s |
| Exact pole proof, poles.py (algebraic) | 26 s |
| Deterministic masters + Korobov exponents (numerical) | 1 s |
| Census from the native inventories | 0.2 s |
| Setup: load exact coefficients | 0.03 s |
| Invariant-independent reusable factor: 40-digit Laurent series of all 14 graphs (numerical) | 6.4 s (0.20–1.06 s per graph) |
| Fresh kinematics per event: Born overlaps + 2 scales × 2 measures | archived 48 ms; authors1tev 48 ms |
| New-scale transform, 8 graphs incl. Born | 8.4 ms |
| Warm replay: full analysis | 18 s (analyse.py 18 s wall) |

The cold replay is the sum of the cold rows plus the warm analysis, about 18 min here.

## Replay

```sh
export PYTHONPATH=/path/to/mpmath   # numpy + mpmath for warm/cold; quick mode is standard library only
python3 -B verify.py                 # quick: pins, IDs, routes, exact factors, values, deltas, poles, anchors
python3 -B verify.py --self-test     # + 17 corruptions rejected
python3 -B verify.py --warm DIR      # + census/analyse/poles/masters_det from the shipped coefficients, byte-compared
python3 -B verify.py --cold DIR      # + derive (2 workers), route-2 fit, numerators, MB, anchors, then warm on DIR
bash run.sh DIR                      # the cold replay with a report in DIR/verify-report.json
```
