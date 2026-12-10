# q q̄ → t t̄ H, n_l¹ cross-line dressed boxes: the eight graphs D113, D114, D115, D116, D119, D120, D121, D122

Package QQ-NL1-CROSS8, quark channel, cell n_l¹. Eight two-loop graphs, each at two events, in four charts (raw and exp measure, μ² = 1 GeV² and μ = mₜ), for the metric, longitudinal and total parts, ε⁻³ … ε¹. **GAUGE-DEPENDENT SUBSET:** single Feynman-gauge graphs; no sum over them is a physical quantity.

## Read this first

1. **What the graphs are.** Take the crossed light–top box: two gluons run between the open light-quark line and the open top line, in crossed order. Put a massless light-quark bubble on one of the two gluons. That gives eight graphs. Each one is evaluated as colour × prefactor × b′(ε) × Box_ν(ε), where the dressed gluon carries the power 1 + ε (metric part, g_μν) or 2 + ε (longitudinal part, k_μk_ν). The census is [below](#the-eight-graphs).
2. **Conventions.** The observable is 2 Σ_{spins, colours} B* M_graph in GeV⁻², signed Re and Im, unaveraged and **per light flavour** (multiply by n_l). Further: g_s = |y_t| = 1; bare, with no counterterm; **HV** scheme; **Feynman gauge**; exact SU(3) colour included. Details are in [Conventions](#conventions).
3. **Single graphs and the eight-graph sum are gauge dependent, and the sum is not a channel total.** The abelian Ward identity also needs the dressed-gluon insertions outside this set. These are the Higgs-between-gluons pentagons D107–D110 and the n_l vertex and self-energy graphs on the external top legs. The non-abelian remainder needs the n_l¹ graphs with a three-gluon vertex, plus the counterterms. The signed eight-graph sum is published only as a bookkeeping aid, under the same label. Nothing physical is built from this subset: no cross-section, no K-factor, no channel total.
4. **Uncertainty per graph, and how it was set.** Every coefficient carries an allowance a = [aRe, aIm]. It is an estimate, not a bound. It starts from the producer's internal allowance, |colour| × max(spread of the n64, K32 and λ5 variants around n80, 3 |n80 − n64|). It was then raised by the rule of the six-graph review (R1–R3): for D114 and D119 to 2 |P − R|; for D115, D116, D121 and D122 to |P − R| + a_R; for ε⁻³ of the six to 2 |P − A|, with A the exact analytic soft pole; on the analytically zero longitudinal entries to 2 |value|. Here P is the producer value, R the reviewer's value and a_R the reviewer's allowance. D113 and D120 keep the producer's allowance, which the pair review confirmed. The other charts get their allowances by transport with absolute values. Relative to the largest coefficient of its order, the largest allowance is 1.0e-8 to 5.7e-6, depending on graph and event ([table](#uncertainty)). **No central value was changed.**
5. **What is not established.** These are the review's items:
   - neither review ran a MadLoop or integer-power control of its own for the six (the producer's MadLoop and oneloopmaster controls were not rerun);
   - **two events only**, quark channel only;
   - for the four **type-C** graphs D115, D116, D121 and D122, independent confirmation at ε⁻² … ε¹ reaches only the reviewer's **split-route accuracy**. The differences are ≤ 6.9e-8 of the order scale, and the published allowance goes up to 7.3e-7 of the order scale. Below that the values rest on the producer's route A, with route L as a second route that is **not** independent;
   - the producer's four failed checks stay failed (item 7);
   - the package is a gauge-dependent subset (item 3).
6. **Charge-conjugation pairing.** C (p₁ ↔ p₂, p₃ ↔ p₄, fermion flow reversed) maps the set onto itself in four pairs: **D113/D120** and **D114/D119** (type A, Ward case middle), **D115/D122** and **D116/D121** (type C, Ward case end ↔ start). Partners have the same colour. A graph at the C-image of an event equals its partner at the event. The verifier checks this on the producer's conjugated-event runs, which agree to 5.6e-12. A single graph is **not** C-symmetric at a fixed event: nothing relates D113(E) to D120(E). The eight-graph sum is C-even as a set.
7. **The producer's failed checks stay FAILED.** The producer reports 178 checks passed and 4 failed. The four failures concern check routes, not the published route A:

   | check | status | what failed |
   |---|---|---|
   | `L2_D114_authors1tev` | FAILED | route L at n 80 vs route A, 2.8e-6 (threshold 1e-6): route L not converged in n |
   | `L2_D115_authors1tev` | FAILED | route L at n 80 vs route A, 1.7e-5: route L not converged in n |
   | `L2_D116_archived500` | FAILED | route L at n 80 vs route A, 3.1e-6: route L not converged in n |
   | `RBL_D114_authors1tev` | FAILED | direct unreduced longitudinal integrand vs the Ward-reduced route W, 6.4e-6: direct integrand under-resolved at n 96 |

   The six-graph review found that none of them touches a published value. The pilot's `CC_cross_grid_authors1tev_int` also stays failed: it is the n 64 grid error, and the pair review confirmed that diagnosis.
8. **Reviews.** Both reviews are by Claude Opus 5.5, fresh context, separate account, single-model review acting as release gate.
   - The pair D113/D120 was reviewed in `qqbar-crossline-dressed-boxes-pilot-independent.json` (SHA-256 `b9895a5740fcda89c60f82a864265846c73f72dab1875bce42b664b5f0d1b1e8`).
   - The six new routes were reviewed in `qqbar-crossline-dressed-boxes-six-independent.json` (SHA-256 `5c42fe5fb1ef99ffb6bfabf54b1672907c7123313110ad0d03284d89d409aa6b`). Verdict: "release after listed fixes (R1-R5)". There was no value failure; every failure was an allowance set slightly too small.
   - This reference replaces the producer's statement that the six had no independent Laurent-level check (R4). Every failed, unmet and not-established item of both reviews is in [`review/RECORD.md`](review/RECORD.md). That includes the reviewer's own correction: its criterion that the longitudinal ε⁻² vanishes for all six was wrong for the four type-C graphs.

## Conventions

- **Theory.** q q̄ → t t̄ H at two loops, the n_l¹ light-bubble insertion, bare, 't Hooft–Veltman (HV), D = 4 − 2ε, Feynman gauge, g_s = |y_t| = 1. The exact SU(3) colour with T_F = 1/2 is included: T_F/16 (d·d − f·f) = −1/3 for the four opposite-order graphs (D113, D116, D120, D121) and T_F/16 (d·d + f·f) = 7/6 for the four same-order graphs (D114, D115, D119, D122).
- **Observable.** 2 Σ_{spins, colours} B* M_graph, GeV⁻², per light flavour, helicities and colours summed exactly. B is the tree amplitude.
- **Dressed gluon.** i b(ε) [g/(−l²)^{1+ε} + l l/(−l²)^{2+ε}], b = c(D) G(ε)/(16π²), c = −2(D − 2)/(D − 1), G = Γ(ε) Γ(1 − ε)²/Γ(2 − 2ε), with the closed light-loop sign included. The `metric` part is the g term, the `long` part is the l l term, and `total` is their sum.
- **Charts.** `raw_mu2=1`: (μ²)^ε/(16π²) d^Dk/(iπ^{D/2}) per loop at μ² = 1 GeV². `raw_mu=mt`: the same at μ = mₜ of the event. `exp_*`: raw × exp(γ_E ε) per loop. The three derived charts are exact transports of the raw μ² = 1 series, multiplied by exp(2ε (ln μ² + γ_E [exp])) and summed over the full series from ε⁻³.
- **Events.** `archived500`: √s = 500 GeV, mₜ = 173.3 GeV, m_H = 125 GeV (`benchmarks/qqbar-bridge-partners/fixtures/archived-point.json`). `authors1tev`: √s = 1 TeV, mₜ = 175 GeV, m_H = 125 GeV (`.../authors1tev-point.json`).
- **Format.** `fixtures/values.json`, `results_per_graph[event][graph][part][chart][order] = [Re, Im, aRe, aIm]`, orders ε⁻³ … ε¹. The leading pole is ε⁻³: route A's ε⁻⁴ is below 2e-11 of its ε⁻³ in every metric run.

## The eight graphs

From the public one-flavour inventory `benchmarks/qqbar-bridge-partners/fixtures/qqbar-native-one.json.gz` (SHA-256 `430f08aa…`; all eight stable ids are present). In the light line, `G` is the dressed gluon and `g` the undressed one.

| graph | stable id | light line q → q̄ | top line t → t̄ | colour | soft type | Ward case (long) | C partner | shares one-loop box with |
|---|---|---|---|---|---|---|---|---|
| D113 | `8610e30e182b55f8ed8f05a5162604ab` | g G | H G g | −1/3 | A | middle | D120 | D116 |
| D114 | `251e2bf9346589b29b707169096d6701` | G g | H G g | 7/6 | A | middle | D119 | D115 |
| D115 | `989c7a7e6b33f3c889b86f241d3dee13` | g G | H g G | 7/6 | C | end | D122 | D114 |
| D116 | `961b5651e6daebd678e330b99b75dbf5` | G g | H g G | −1/3 | C | end | D121 | D113 |
| D119 | `24f674765cfae34027514723ac2c0d93` | g G | g G H | 7/6 | A | middle | D114 | D122 |
| D120 | `be40f0e0a8ccd56a9ed0163aa0c4b611` | G g | g G H | −1/3 | A | middle | D113 | D121 |
| D121 | `d4b1d06260d1755039d2ee72b389b7bb` | g G | G g H | −1/3 | C | start | D116 | D120 |
| D122 | `0de6c018fc47d6ae389c2dc6a7a33e45` | G g | G g H | 7/6 | C | start | D115 | D119 |

- **Type A** (D113, D114, D119, D120): the soft undressed gluon gives ε⁻³. The longitudinal part starts at ε⁻¹.
- **Type C** (D115, D116, D121, D122): the soft dressed gluon (weight 1/8) gives ε⁻³. The longitudinal part is a massless bubble times the 1/ε prefactor and has a genuine ε⁻² pole.
- The longitudinal ε⁻³ vanishes for all eight graphs.

## Values

One line per graph: the total (metric + longitudinal) Re part at every order, raw measure, μ² = 1 GeV², in GeV⁻². All parts, charts, Im parts and allowances are in [`fixtures/values.json`](fixtures/values.json).

*GAUGE-DEPENDENT SUBSET: single Feynman-gauge graphs; the last line is the signed eight-graph sum, not a channel total. 500 GeV (`archived500`), total, Re, raw μ² = 1.*

| graph | colour | soft | ε⁻³ | ε⁻² | ε⁻¹ | ε⁰ ± a | ε¹ ± a |
|---|---|---|---|---|---|---|---|
| D113 | −1/3 | A | 1.4459155563e-08 | -3.4598953804e-07 | 4.1592583649e-06 | -3.3790027255e-05 ± 2.5e-13 | 2.0890862439e-04 ± 6.7e-13 |
| D114 | 7/6 | A | 5.0607044472e-08 | -1.2791668589e-06 | 1.6196843356e-05 | -1.3717047619e-04 ± 1.3e-13 | 8.7195449632e-04 ± 2.1e-12 |
| D115 | 7/6 | C | 1.2651761119e-08 | -3.8844765276e-07 | 6.6968147843e-06 | -7.6675939523e-05 ± 1.0e-12 | 6.2596440418e-04 ± 9.4e-12 |
| D116 | −1/3 | C | 3.6147888909e-09 | -9.2570653091e-08 | 1.4473026437e-06 | -1.6137602629e-05 ± 5.1e-13 | 1.3237771008e-04 ± 4.1e-12 |
| D119 | 7/6 | A | 4.6315189600e-08 | -1.1269716866e-06 | 1.3747855666e-05 | -1.1296386978e-04 ± 1.5e-13 | 7.0379249995e-04 ± 2.3e-12 |
| D120 | −1/3 | A | 1.3232911314e-08 | -3.2611328375e-07 | 4.0343301490e-06 | -3.3584302249e-05 ± 4.0e-14 | 2.1147634354e-04 ± 6.2e-13 |
| D121 | −1/3 | C | 3.3082278286e-09 | -9.2518933990e-08 | 1.5286091537e-06 | -1.7405523538e-05 ± 7.4e-14 | 1.4338255091e-04 ± 7.7e-13 |
| D122 | 7/6 | C | 1.1578797400e-08 | -3.0995949670e-07 | 4.9443427568e-06 | -5.5307034116e-05 ± 7.6e-13 | 4.5256494929e-04 ± 7.0e-12 |
| sum (GAUGE-DEPENDENT SUBSET) | | | 1.5576787619e-07 | -3.9617381038e-06 | 5.2755356875e-05 | -4.8303477528e-04 ± 2.9e-12 | 3.3504215787e-03 ± 2.7e-11 |

*GAUGE-DEPENDENT SUBSET: single Feynman-gauge graphs; the last line is the signed eight-graph sum, not a channel total. 1 TeV (`authors1tev`), total, Re, raw μ² = 1.*

| graph | colour | soft | ε⁻³ | ε⁻² | ε⁻¹ | ε⁰ ± a | ε¹ ± a |
|---|---|---|---|---|---|---|---|
| D113 | −1/3 | A | 6.9195822064e-10 | -1.7076933957e-08 | 2.0461198750e-07 | -1.6262380648e-06 ± 8.3e-15 | 9.8863053638e-06 ± 1.1e-13 |
| D114 | 7/6 | A | 2.4218537724e-09 | -7.0370554009e-08 | 1.0001039450e-06 | -9.3915486445e-06 ± 1.6e-12 | 6.6039469490e-05 ± 2.6e-12 |
| D115 | 7/6 | C | 6.0546344309e-10 | -1.9960536126e-08 | 3.4749108983e-07 | -4.1677568928e-06 ± 9.0e-12 | 3.7189103925e-05 ± 3.8e-11 |
| D116 | −1/3 | C | 1.7298955516e-10 | -3.4663521653e-09 | 3.6473832146e-08 | -3.0689801106e-07 ± 9.8e-14 | 2.4077707222e-06 ± 6.7e-13 |
| D119 | 7/6 | A | 2.9146016086e-09 | -8.3313544670e-08 | 1.1650838222e-06 | -1.0738304563e-05 ± 4.6e-14 | 7.3812378587e-05 ± 6.5e-14 |
| D120 | −1/3 | A | 8.3274331673e-10 | -2.3472468970e-08 | 3.2577794197e-07 | -3.0022279226e-06 ± 3.1e-14 | 2.0802344250e-05 ± 2.8e-13 |
| D121 | −1/3 | C | 2.0818582919e-10 | -6.4231218767e-09 | 1.0850393141e-07 | -1.2883011294e-06 ± 8.1e-14 | 1.1479811399e-05 ± 6.7e-13 |
| D122 | 7/6 | C | 7.2865040217e-10 | -2.3527374928e-08 | 3.9270557502e-07 | -4.4819262340e-06 ± 7.0e-14 | 3.8237151986e-05 ± 5.9e-13 |
| sum (GAUGE-DEPENDENT SUBSET) | | | 8.5764461479e-09 | -2.4761088670e-07 | 3.5807521251e-06 | -3.5003201462e-05 ± 1.1e-11 | 2.5985433572e-04 ± 4.3e-11 |

The central values are the producer's route A (λ 8, quintic map, K 24, ρ 0.1, n 80), unchanged and bit-identical to the producer's table. Each is colour × the stored n80 Laurent coefficient, which `verify.py` recomputes. The signed sum's allowances are the linear sum of the published per-graph allowances.

## Uncertainty

The release rule is applied per raw μ² = 1 component, in this order (the review's `pubunc.py` uses the same order):

| components | published allowance | source |
|---|---|---|
| longitudinal ε⁻³ of all eight; longitudinal ε⁻² of D113, D114, D119, D120 (analytically zero) | max(a_P, 2 \|P\|) | R1; the review asks for ≥ \|P\|, and the factor 2 keeps the bound after transport |
| ε⁻³ of metric and total, the six | max(a_P, 2 \|P − A\|), A = exact analytic soft pole | R3 |
| D114, D119, other components | max(a_P, 2 \|P − R\|) | R3; the reviewer's closed route resolves every difference |
| D115, D116, D121, D122, other components | max(a_P, \|P − R\| + a_R) | R3; limited by the reviewer's split route |
| D113, D120, other components | a_P (producer, with the G1 floor) | confirmed by the pair review |
| raw_mu=mt, exp_mu2=1, exp_mu=mt | max(producer chart allowance, Σ_j \|(2ℓ)^j/j!\| a_raw[n − j]) | transport with absolute values |

200 of the 480 raw components were raised. The six-graph review's tick-off test is its own `compare6.py` (shipped in [`review/six/src/`](review/six/src/compare6.py)), run on `fixtures/values.json`:
- C1 FAIL goes from 14 to 0; there is no value failure;
- UNRESOLVED goes from 66 to 26. All 26 are ε⁻³ entries of type-C graphs, which the exact analytic pole settles in the producer's favour;
- C2 FAIL stays 0;
- C4 "FAIL" goes from 20 to 8. The remaining 8 are the reviewer's own criterion error (longitudinal ε⁻² of the type-C graphs, see [`review/RECORD.md`](review/RECORD.md)).

*GAUGE-DEPENDENT SUBSET: largest allowance relative to the order scale (the largest |Re|, |Im| of metric, long, total at that order), raw μ² = 1, analytically zero entries excluded; producer → published.*

| graph | 500 GeV | 1 TeV |
|---|---|---|
| D113 | 2.9e-08 → 2.9e-08 | 7.1e-08 → 7.1e-08 |
| D114 | 1.0e-08 → 1.0e-08 | 8.1e-07 → 8.1e-07 |
| D115 | 3.0e-09 → 3.1e-07 | 5.7e-06 → 5.7e-06 |
| D116 | 1.9e-07 → 7.3e-07 | 7.1e-08 → 6.2e-07 |
| D119 | 1.4e-08 → 1.4e-08 | 1.5e-08 → 1.5e-08 |
| D120 | 1.2e-08 → 1.2e-08 | 8.5e-08 → 8.5e-08 |
| D121 | 2.3e-09 → 3.1e-07 | 1.6e-08 → 2.5e-07 |
| D122 | 3.3e-09 → 4.9e-08 | 8.0e-09 → 1.3e-07 |

The weakest box topology is {D114, D115} at 1 TeV, which is also where route L converges most slowly. The allowances are estimates from internal convergence and from the difference to an independent route. They are not bounds. The per-component provenance (producer allowance, rule, rule value, published allowance) is in [`fixtures/allowance-provenance.json`](fixtures/allowance-provenance.json).

## Checks (`verify.py`)

`verify.py` uses only the Python standard library and no network. It reads the package and three pinned public files. Each check writes its measured numbers to [`results.json`](results.json); the verifier regenerates that file and compares it byte for byte. It runs in about 0.3 s.

*GAUGE-DEPENDENT SUBSET: checks of single graphs and of the signed sum.*

| check | what it does | measured |
|---|---|---|
| `pins` | SHA-256 of every fixture, review copy, producer file and public input; `MANIFEST.sha256` complete | 36 pinned files, no mismatch |
| `census_colour` | stable ids present in the public inventory; colour recomputed from the census with SU(3) invariants (d·d = 40/3, f·f = 24); partners are the C images (light and top lines reversed) with equal colour and soft type; Ward cases middle ↔ middle, end ↔ start; type-C set | 8 of 8 ids; −1/3 and 7/6 exactly; no issue |
| `central_values_unchanged` | every published central value is bit-identical to the producer's table (960 entries, plus the sum); no allowance is below the producer's | 0 changed, 0 lowered |
| `recompute_from_route_a` | published raw value = colour × route-A n80 Laurent coefficient; producer allowance = \|colour\| × max(variant spread, 3 \|n80 − n64\|); total = metric + long | deviation 0.0 (values and allowances); route-A ε⁻⁴/ε⁻³ ≤ 2e-11 |
| `transport` | the three derived charts against the exact transform exp(2εℓ) × raw over the full series from ε⁻³, for all eight graphs and the sum; derived allowances ≥ the transport of the raw allowances with absolute values | deviation 0.0 of the sum of terms |
| `charge_conjugation` | route A, n80: X at the C-image event vs its partner at the event, metric, long and integer-power box, for the four pairs and both events | ≤ 5.6e-12 of the largest coefficient (threshold 1e-8) |
| `soft_poles` | ε⁻³ of metric and total against the reviewers' analytic soft pole and the producer's own pole prediction × colour; difference covered by the published allowance; longitudinal ε⁻³ numerically zero | ≤ 1.8e-10 relative (threshold 1e-9), worst D113 at 1 TeV |
| `analytic_zeros_R1` | longitudinal ε⁻³ (all eight) and ε⁻² (D113, D114, D119, D120) within their allowance in all four charts | 192 of 192; \|value\| ≤ 1.7e-11 of the order scale |
| `allowance_rules_R2_R3` | every raw allowance = max(producer, rule), with the rule recomputed from the reviewers' frozen values and analytic poles; provenance file consistent; R2 entries of D119 at 1 TeV | 480 of 480; 200 raised |
| `review_comparison` | published values vs the reviewers' frozen values under the published allowances: six graphs, raw μ² = 1 (360 components, as `compare6.py`); D113/D120, all 480 entries of the pair review | six: 334 PASS, 26 UNRESOLVED, 0 FAIL; pair: 460 PASS, 20 UNRESOLVED, 0 FAIL; no value failure |
| `eight_graph_sum` | signed sum = Σ of the per-graph values; allowances = Σ of the per-graph allowances; label present | ≤ 2.1e-16 |
| `labels_R5` | label on all 16 per-graph tables, the sum and every value table of this README; no physics quantity in the values file | present everywhere |
| `disclosures_R4` | six-graph review reference and SHA-256 in the README, `review/RECORD.md` and the producer excerpt; the four failed producer checks are `passed: false` and shown as FAILED; every review item quoted in `review/RECORD.md`; credit line | 32 review items present |
| `readme` | the statements required here are present | present |

### Negative controls

Each control corrupts the data in memory and must make the named check fail, for the stated reason.

*GAUGE-DEPENDENT SUBSET: negative controls on single graphs.*

| control | check that must fail | result |
|---|---|---|
| conjugated i0: every coefficient of D121 complex-conjugated | `review_comparison` | fails for D121 only: 22 components beyond the combined allowance, 22 value failures |
| colour factors swapped between the two colour classes in the values (−1/3 graphs × −7/2, 7/6 graphs × −2/7) | `soft_poles` | fails for all eight graphs, up to 4.5 relative |
| colour factors swapped between the two colour classes in the colour fixture | `recompute_from_route_a` | fails for all eight graphs, deviation 6.25 |
| dropped leading pole: ε⁻³ of D122 set to zero in every chart | `transport` | fails for D122 only, deviation 0.71 of the sum of terms |
| swapped pair of graphs: D115 ↔ D122 (a C-pair) | `review_comparison` | fails for D115 and D122 only, 100 value failures |
| swapped pair of graphs: D114 ↔ D119 (a C-pair) | `review_comparison` | fails for D114 and D119 only, 96 value failures |
| conjugated i0 in the producer's conjugated-event run of D115 (500 GeV, metric) | `charge_conjugation` | fails for D115/D122, 500 GeV, metric only, deviation 1.41 |
| R1 reverted (producer allowances on the analytic zeros) | `analytic_zeros_R1` | fails on 70 longitudinal zero entries |
| R2 reverted (D119 1 TeV metric and total, ε⁻³ and ε¹ Re) | `review_comparison` | fails for D119 only, 2 components |
| label removed from the D116 1 TeV table | `labels_R5` | fails for that table only |

## The producer's record

The producer record (`qqbar-crossline-dressed-boxes-eight.json`, SHA-256 `b2651f42d412a1011a0eb92b5c80070d4942c6ca56bc1b68936411a817af8e3a`) is excerpted in [`fixtures/producer-record-excerpt.json`](fixtures/producer-record-excerpt.json). The excerpt holds the status, failed and unmet items, every check (178 passed, 4 failed), the negative controls, method, costs, the changes made after seeing results, and the not-established list. Its values are in [`fixtures/producer-table.json.gz`](fixtures/producer-table.json.gz) as handed over.

- **Routes.** Route A (published) is a sector decomposition with contour deformation and an ε circle. Route L expands every ε-dependent factor analytically at each quadrature point. It shares U/F, decomposition, subtraction and deformation with route A, so it is a second route but **not** an independent one. Route B is unsubtracted, with another decomposition, and works at the function level. RB-long checks the Ward-reduced longitudinal part against the direct integrand.
- **Producer checks that pass.** Pole predictions P3/P2, longitudinal pole structure, MadLoop per diagram, shared one-loop boxes, charge conjugation, route B, the oneloopmaster scalar boxes, and the pair reviewer's route for D113/D120.
- **The four failed checks** are listed in [Read this first](#read-this-first), item 7: `L2_D114_authors1tev` FAILED, `L2_D115_authors1tev` FAILED, `L2_D116_archived500` FAILED, `RBL_D114_authors1tev` FAILED. The diagnosis is that route L converges slowly in n; Aitken extrapolation agrees with route A to ≤ 1.4e-7. The direct longitudinal integrand converges to route W at n 128 and 160. Both diagnostics were added after the result, and the checks stay failed.
- **The producer's negative control N2 did not fail.** For type-C graphs the soft-subtracted (B, C) collinear integral vanishes, so the control cannot discriminate. The substitute N2b, added after the result, fails as required.
- **Changes after seeing results.** These are disclosed in `changes_after_seeing_results`:
  - n 96 added to route L;
  - the allowance floor max(internal, 3 |n64 − n80|) (pair review gate G1);
  - the oneloopmaster check;
  - the portable colour check;
  - N2b;
  - the RB-long diagnostic.
- **R4.** Wherever the producer record said that the six new routes lack an independent Laurent-level check, the excerpt now refers to `qqbar-crossline-dressed-boxes-six-independent.json` (SHA-256 `5c42fe5fb1ef99ffb6bfabf54b1672907c7123313110ad0d03284d89d409aa6b`). Each replacement is listed with the SHA-256 of the replaced text (`steward_amendments_R4`).

## External tools

- **No external one-loop library is used by this package**, and none is needed to rerun its values.
- The producer's **MadLoop** control (MG5_aMC 3.7.0 loop filter, one box diagram per shared one-loop box, no R2) and its **oneloopmaster** control (scalar integer-power boxes, Python adapter, Symbolica-based) test only the integer-power box, not the 1 + ε power. Their outcomes are in the producer excerpt (checks `M_*`, `OLM_*`).
- Both need MadGraph with a Fortran toolchain, or a licensed engine. They are described here and not required by the verifier. Neither review reran them.

## Reproduce

```
python3 -B -I verify.py                                   # from this directory; standard library only, no network
PY='uv run --offline --no-project --with numpy --with mpmath --with sympy python -B' \
  bash producer/rerun-values.sh /path/to/workdir         # route A, 32 central jobs (optional; numpy, mpmath)
python3 -B producer/compare-rerun.py /path/to/workdir     # rerun vs the pinned Laurent coefficients
python3 -B review/six/src/compare6.py fixtures/values.json /path/to/outdir   # the reviewer's comparison (optional)
```

- `verify.py` works in a checkout or in a `git archive` of the repository; it locates the repository root relative to itself.
- The release steward reran one route-A job from the shipped producer source (D119, 500 GeV, metric, n80, 88 CPU-s). Its Laurent coefficients are bit-identical to the pinned ones. See [`producer/README.md`](producer/README.md).

## Files

| file | content |
|---|---|
| `fixtures/values.json` | the published values: 2 events × 8 graphs × 3 parts × 4 charts × ε⁻³ … ε¹ × [Re, Im, aRe, aIm], each table labelled; the signed eight-graph sum, labelled |
| `fixtures/allowance-provenance.json` | per raw component: producer allowance, release rule, rule value, published allowance |
| `fixtures/producer-table.json.gz` | the producer's per-graph tables and sum, as handed over |
| `fixtures/route-a-laurent.json.gz` | the producer's route-A Laurent coefficients (colour stripped) of every run behind a published value or the C check, each with its pinned source hash |
| `fixtures/census.json` | ids, lines, colour, soft type, Ward case, C partner, shared box |
| `fixtures/analytic-poles.json` | the reviewers' analytic ε⁻³ and the producer's pole predictions |
| `fixtures/producer-record-excerpt.json` | the producer record without its tables and private file lists, with the R4 amendment |
| `fixtures/pins.json` | SHA-256 pins of fixtures, review copies, producer files and public inputs (public commit `930caa5`, byte-identical at release) |
| `producer/` | the producer's source for route A (verbatim), the steward's rerun and compare scripts, and what was left out |
| `review/RECORD.md` | credit line, verdicts, R1–R5 and how they were met, every failed, unmet and not-established item of both reviews |
| `review/six/`, `review/pair/` | the review records and reviewer files, byte-identical copies |
| `verify.py`, `results.json` | the verifier and its output |
| `catalogue-entry.json` | rows for the dashboard catalogue |
| `MANIFEST.sha256` | SHA-256 of every file |

## Not established

- **Gauge invariance.** No sum over these graphs is gauge invariant or physical. The pairing statement for the longitudinal remainder is structural (colour, Ward identity), not computed.
- **Reviewer-side integer-power control.** No MadLoop or integer-power control from the reviewer side for the six graphs.
- **Coverage.** Two events only; quark channel only; gluon channel not started.
- **Type-C accuracy.** For D115, D116, D121 and D122, independent confirmation only to the reviewer's split-route accuracy (≤ 6.9e-8 of the order scale).
- **What the integer-power controls test.** The controls (MadLoop, oneloopmaster) do not test the 1 + ε power.
- **Failed checks.** The four failed producer checks (route L convergence; direct longitudinal integrand) are diagnosed but not fixed.
- **Kernel accuracy depends on the topology.** The producer kernel reproduces the public box D132 only to 1.6e-7 … 5.2e-6 at n 64.
