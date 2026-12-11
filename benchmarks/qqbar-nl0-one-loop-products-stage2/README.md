# q q̄ → t t̄ H, n_l⁰ two-loop graphs that are products of two one-loop subgraphs: stage 2 (28 graphs)

Cell `qqbar-two_loop_born-0`, group `one-loop-products` (106 graphs). This package releases **28 more graphs** from their true leading pole through ε⁰. It follows the first stage, [`../qqbar-nl0-one-loop-products38/`](../qqbar-nl0-one-loop-products38/) (38 graphs and the poles of D462/D463), and [`../qqbar-nl0-one-loop-products-uv32/`](../qqbar-nl0-one-loop-products-uv32/) (32 graphs). The kinematics are those of the first stage, `../qqbar-nl0-one-loop-products38/fixtures/events.json`, pinned by hash.

## Read this first

1. **What a value is.** Each value is one Feynman-gauge graph, 2 Σ_{h,c} B* G, at two events, two scales and two measures, as [2Re, 2Im] in GeV⁻² per order. Single graphs are gauge dependent. **There is no sum over graphs.**
2. **Released: 28 graphs, through ε⁰.**
   - **8 without a label:** D337, D705, D725, D118, D122, D202, D205, D462.
   - **20 with the label from the review's release table:** D206, D382, D339, D614, D616, D209, D212, D383, D384, D318, D322, D352, D367, D631, D645, D652, D663, D690, D709, D463 (table [below](#the-28-graphs-and-their-labels)).
3. **Inventory.** The producer's stage-2 record and its D206/D382 supplement are read together. The stage-2 record still lists D206 and D382 as "not reached". The supplement computes them with the same code, conventions and checks, so they are claimed here.
   - item 1 (4): D337, D339, D614, D616;
   - item 2 (10): D118, D122, D202, D205, D209, D212, D383, D384, and from the supplement D206, D382;
   - item 3 (12): D318, D322, D352, D367, D631, D645, D652, D663, D690, D705, D709, D725;
   - D462/D463 (2), now through ε⁰ (the first stage published their poles only).
4. **Not started: item 5 (8 graphs).** D540, D544, D554, D561, D585, D589, D600 and D604 (light–top crossed boxes with an off-shell top leg × a top-line UV block). They carry no value. This package and its review do not cover them.
5. **Central value and uncertainty.** The rule is mechanical and `verify.py` re-derives every central value and every uncertainty from the shipped route values. See [Central value and uncertainty](#central-value-and-uncertainty).
6. **Review.** The independent review is by **Claude Opus 5.5, independent account** (fresh context, separate account, single-model review acting as release gate). Verdict: PASS-WITH-FIXES. It recomputed **9 of the 28 graphs** with its own code at both events and in all four configurations. The other **19 rest on the two producer routes** plus the review's checks of siblings that share their blocks. Its record is in [`review/`](review/), and everything it did not meet or did not check is in [`review/RECORD.md`](review/RECORD.md).

## Conventions

- **Theory.** q q̄ → t t̄ H, bare, 't Hooft–Veltman scheme (HV), D = 4 − 2ε, Feynman gauge with ghosts, the Feynman rules of the public qqbar packages (Peskin & Schroeder conventions), g_s = |g_Htt| = 1, exact SU(3) colour of each graph.
- **Observable.** 2 Σ_{h,c} B* G per graph in GeV⁻²; B is the tree amplitude, G the graph. Every order is published as [2Re, 2Im].
- **Measures,** per loop: raw = (μ²)^ε d^Dl/(iπ^{D/2})/(16π²); exp = raw × exp(γ_E ε), i.e. exp(2γ_E ε) for the two loops.
- **Scales.** μ = mₜ (`mu_mt`) and μ² = 1 GeV² (`mu2_1`).
- **Events.**
  - `archived`: 500 GeV, mₜ = 173.3 GeV, m_H = 125 GeV.
  - `authors`: 1 TeV, **mₜ = 175 GeV**, m_H = 125 GeV.
- **Orders.** From the true leading order of each graph through ε⁰:
  - ε⁻³: D462, D463;
  - ε⁻²: D118, D122, D202, D205 and the 12 item-3 graphs;
  - ε⁻¹: D337, D339, D614, D616, D206, D209, D212, D382, D383, D384.

## Central value and uncertainty

Per graph, event, scale, measure and order, one central value [2Re, 2Im] and one absolute uncertainty u that applies to 2Re and to 2Im.

- **Central value.**
  - Route A for items 1 and 2 (including D206/D382); route C for item 3.
  - D462/D463: the producer's central value (route B).
- **Uncertainty.** u = max(|route difference|, the central route's own grid check).
  - |route difference| = |A − B| for items 1 and 2, and |C − B| for item 3, as complex moduli per order.
  - **Item 3 grid check.** Route C's own grid check is |M320 − M160| per order of the graph at μ = mₜ, raw. For the other three configurations it is carried over with the coefficients |L|^k/k! of exp(Lε), where L = 2 ln(1/mₜ²) for μ² = 1 and +2γ_E for exp. It is the larger term in 53 of the 288 item-3 entries.
  - **Items 1 and 2: no graph-level grid check of route A exists, so u = |A − B|.**
    - Route A of item 1 is Passarino–Veltman with oneloopmaster masters and the public T_H fixture.
    - Route A of item 2 is closed-form bubbles and a Passarino–Veltman light current.
    - The only numerically integrated input of route A is the route-C top "m" current of D206, D209, D212, D382, D383 and D384. Its own check (M100 vs M80 for `tm~H~mtb`, M320 vs M160 otherwise) is recorded at current level only. It is shipped for information in each of those fixtures (`top_current_route_C_own_check_current_level`).
    - For D206/D382 the review's release table fixes u = |A − B|. It also shows that this is conservative for route A: the review's own value agrees with route A to 1.1e-9 G at 1 TeV and 3.6e-8 G at 500 GeV, while route B is off by up to 2.5e-6 G at 1 TeV.
  - **D462/D463: the producer's stated uncertainty,** uncertainty_abs = max(|A − B|, route B's own precision propagated from the soft-box word precision). The producer formed |A − B| before rounding to binary64. `verify.py` checks it against the shipped route values to 1e-6 relative.
- These are estimates from two routes and grid studies, not bounds.

**Size of u relative to the largest coefficient of the block (500 GeV / 1 TeV, μ = mₜ, raw):**

| graphs | u / max |
|---|---|
| D118, D122, D202, D205 | ≤ 4e-14 |
| D337, D339, D614, D616 | ≤ 8.4e-12 |
| D209, D212, D383, D384 | ≤ 2.5e-10 / ≤ 6.3e-9 |
| item 3 | ≤ 9.3e-10 / ≤ 1.7e-9 |
| D206, D382 | ≤ 1.6e-7 / ≤ 1.8e-6 |
| D462, D463 | ≤ 8.1e-7 / ≤ 3.1e-5 |

**ε⁰ of D462 and D463 at 1 TeV** is accepted by the review. D462 was confirmed by the reviewer at both energies, and the identical machinery gives D463.

## The 28 graphs and their labels

Status "release" means released without a label. The one number per graph identifies it: 2Re of ε⁰ at 500 GeV, μ = mₜ, raw.

| graph | stable id | item | leading order | central | ε⁰ 2Re [GeV⁻²] | u | release and label (review's release table) |
|---|---|---|---|---|---|---|---|
| D337 | 3cf161d8789d2a3df201ea694758b1d6 | 1 | ε⁻¹ | A | -1.3717845280e-06 | 1.4e-17 | release |
| D339 | 64895a60be11e505a53da6dd9955c8b2 | 1 | ε⁻¹ | A | -1.3717845280e-06 | 1.4e-17 | two-route (worst 9.0e-12); not recomputed by the reviewer (sibling D337 was) |
| D614 | 178386cb9eb0ec922819ade872e6856b | 1 | ε⁻¹ | A | 7.4093607431e-07 | 3.1e-19 | as D339 |
| D616 | 699fc8ddc9198d4e4046379fd425e9e3 | 1 | ε⁻¹ | A | 7.4093607431e-07 | 1.8e-18 | as D339 |
| D118 | 5edc8f217f509442eed3eb0d487947e9 | 2 | ε⁻² | A | 3.2440877209e-05 | 1.3e-18 | release |
| D122 | c064749ad2fc2de4eac21c5f97d5d243 | 2 | ε⁻² | A | 2.9689648831e-05 | 1.2e-18 | release |
| D202 | 10d5b6f22c38b3b3ed6787541e6434d4 | 2 | ε⁻² | A | -2.1627251473e-05 | 4.5e-19 | release |
| D205 | 7f37c91f105f7b4d310408a0d06ea95e | 2 | ε⁻² | A | -1.9793099220e-05 | 4.1e-19 | release |
| D209 | 928ba71a2a6dff1c75f5a2305d0ed80d | 2 | ε⁻¹ | A | -1.0588902073e-05 | 4.1e-15 | two-route (worst A-B 7.1e-9); not recomputed by the reviewer (D202/D205/D206 sharing the light m current, bubble and 4g vertex were); D383/D384 had the (m,m) colour table corrected after data (caught by the explicit-SU(3) check) |
| D212 | 597546fa69fa1f78d72a41f8d3b77ba1 | 2 | ε⁻¹ | A | -9.2783919607e-06 | 3.7e-15 | as D209 |
| D383 | 9adf085effa1a60564ae2cfbea61cfbc | 2 | ε⁻¹ | A | 6.9001395198e-06 | 2.6e-15 | as D209 |
| D384 | 50d346eacea9191956c82b7d5bc4d198 | 2 | ε⁻¹ | A | 6.2166941424e-06 | 2.5e-15 | as D209 |
| D206 | fecc97e7d7cb1b0e669efb8601c6669f | 2 (suppl.) | ε⁻¹ | A | -1.9019719345e-05 | 3.0e-12 | central = route A; uncertainty = \|A - B\| per order (conservative: reviewer value agrees with A to 1.1e-9 G at 1 TeV and 3.6e-8 G at 500 GeV; route B is off by up to 2.5e-6 G at 1 TeV) |
| D382 | 08be0aa225a76fb72c3f9d19725be7ae | 2 (suppl.) | ε⁻¹ | A | 1.2508320526e-05 | 1.9e-12 | as D206 (same tm~H~mtb current, route C); not recomputed by the reviewer |
| D705 | dbefe2004db3b489e056436c78b6a970 | 3 | ε⁻² | C | -3.5229789577e-06 | 2.9e-16 | release |
| D725 | 3ef23d24888014f5d59ccaec67b31adc | 3 | ε⁻² | C | -2.9380055192e-06 | 1.0e-16 | release |
| D318 | dbbb2b72b74fc89a7451382a016460dd | 3 | ε⁻² | C | 8.2905383372e-06 | 1.8e-15 | route C independent, route B anchored to the stage-1 words it reproduces (not independent of the anchor); not recomputed by the reviewer (D705/D725, SIG35/SIG45 blocks, were) |
| D322 | 1df1c8d98dbe761ea20cab6e31cf551d | 3 | ε⁻² | C | 6.9838883150e-06 | 4.7e-16 | as D318 |
| D352 | dfb782fb97fa129e7d5bf65d8e91ec29 | 3 | ε⁻² | C | 1.8781258900e-07 | 1.4e-15 | as D318 |
| D367 | 9f8916655f30e600af3aee83c96be0f3 | 3 | ε⁻² | C | -4.4972364750e-07 | 6.9e-17 | as D318 |
| D631 | 9f9a7f0589d54aa31560fa35dd44b7ee | 3 | ε⁻² | C | 5.1269869655e-07 | 3.4e-16 | as D318 |
| D645 | 65ebda6e9b113bb1990e8bd3c5af77f4 | 3 | ε⁻² | C | 6.0152475354e-07 | 7.9e-16 | as D318 |
| D652 | 8d8605118930fa7b589a1886333e0c8e | 3 | ε⁻² | C | 4.1154235149e-06 | 4.5e-16 | as D318 |
| D663 | 287cce951eeb4bbbacc4a3b881be77fa | 3 | ε⁻² | C | 3.0347264237e-06 | 2.7e-16 | as D318 |
| D690 | 27e2562e24811e7d753246ee9f2d39c0 | 3 | ε⁻² | C | 1.4490869979e-06 | 5.3e-16 | as D318 |
| D709 | 8e26ad8a60c0b3f15b2f34395ddb884c | 3 | ε⁻² | C | 1.1164065727e-06 | 2.1e-16 | as D318 |
| D462 | fa12d919fd5a982fdc71cc46b9a8f3fe | D462/D463 | ε⁻³ | B | 1.1952742309e-06 | 1.1e-12 | release |
| D463 | ae6185b0a24541eb76d42e2f7ea25332 | D462/D463 | ε⁻³ | B | 1.0530672967e-06 | 1.4e-12 | central route B with uncertainty_abs (eps^0 at 1 TeV included); not recomputed by the reviewer; the identical machinery for D462 was confirmed at both energies at <= 0.06 of the stated uncertainty |

"as D339", "as D209", "as D318" mean the identical label text. Each fixture carries the full label.

**The 19 graphs that rest on the producer's two routes** plus the review's checks of siblings that share their blocks (the review did not recompute them):
- D339, D614, D616 (sibling D337);
- D209, D212, D383, D384 (D202, D205, D206 share the light "m" current, the bubble and the four-gluon vertex);
- D382 (same `tm~H~mtb` current as D206);
- D318, D322, D352, D367, D631, D645, D652, D663, D690, D709 (D705, D725 share the SIG35/SIG45 blocks; the other blocks HT, HB, AT, AB, NT, NB are checked only by the producer's two routes and its anchors to the stage-1 words);
- D463 (the identical machinery for D462).

## Routes

| graphs | route A | route B | route C |
|---|---|---|---|
| item 1: T_H × on-shell top vertex at K | Passarino–Veltman + oneloopmaster masters + public double-heavy T_H fixture (central) | ε circle for the vertex current and the open T_H tensor, both loop orientations (N240, check N160) | — |
| item 2: figure-eight graphs at the four-gluon vertex | analytic (3/2)B0 bubble tensors, Passarino–Veltman light "m" current, top "m" currents from route C (`mcurC.py` + `xint.py`), hand-derived SU(3) channel weights (central) | ε-circle bubbles, Dirichlet light "m" current with explicit γ matrices, top "m" currents from `mcur.py` (ε circle), explicit SU(3) four-gluon tensor | — |
| item 3: products of two matrix-valued top-line blocks | — | `blocks3b.py` (ε circle), N320, check N240 | `blocks3c.py` + `xint.py`: own D-dimensional Clifford algebra, Feynman-rule walker and Feynman-parameter integrator, M320, check M160 (central) |
| D462/D463: Vq1-A × soft box | closed-form F_A × native-engine soft-box words (stage 1) | closed-form F_A × the independent soft-box current (central) | — |

The four-gluon vertex is tested by a Ward identity on tree g g → g g with explicit SU(3) colours: production residual 6.5e-17, Σ|M|² equal to the textbook value to 2e-16.

## Route independence (as the review's finding C3 states it)

- **The shared D462/D463 light-vertex factor.** The factor F_A is common to routes A and B (closed form). Its independence comes only from the review: the reviewer's F agrees, and ε⁻³ of D462 matches to 1e-15 relative.
- **`xint.py` is shared.** D206/D382 route A takes its top current from route C (`mcurC.py` + `xint.py`), and `xint.py` is also item 3's route C. One integrator underlies the independent route of both items. The top "m" currents of route A for D209, D212, D383 and D384 come from the same route-C code.
- **Item 3 route B is anchored, route C is independent.** Route B is anchored to the stage-1 words produced by the same ε-circle engine family (stated by the producer). Route C shares no code with that engine.
- **D118/D122: two evaluations, not two routes.** Their values exist in two producer files (`fig8-D118-D122.json` and `fig8t-tensor-coupled.json`), differing by ≤ 1.4e-15 G. That is two evaluations, not two routes. This package builds D118/D122 only from `fig8-D118-D122.json`, which the stage-2 record quotes. Their routes A and B inside that file agree to 4.3e-14.
- **Three distinct Ward controls, not four.** The four-gluon Ward test has the negative controls opposite sign (0.089), twice (0.0445), colour channels permuted (0.0236) and dropped (0.0445). "Twice" and "dropped" give identical residuals because the residual is linear in the V4 term. These are three distinct Ward controls, not four.

## Repinned producer files (review finding C5)

Three files that the stage-2 record pinned were rewritten in place afterwards, and the old versions no longer exist. This package pins the current files. The independent review (finding C5) re-verified every value the stage-2 record quotes from them as bit-identical in the current files.

| file | pinned by the stage-2 record | current, pinned here |
|---|---|---|
| soft-box current record (`soft-box-current-independent.json`) | 43122c17 | 5580f73a… |
| `fig8t-tensor-coupled.json` (item-2 values, D206/D382) | 4a8c765a… | 919fc851… |
| `m-currents-compare.json` | 6a3d308b… | 1959ed81… |

The full hashes are in [`fixtures/pins.json`](fixtures/pins.json). The other producer value files (item 1, D118/D122, item 3, D462/D463, soft-box values) still have the hashes the record gives.

## Independent values (the nine reviewer-checked graphs)

The reviewer's own values are shipped in the fixtures of D337, D118, D122, D202, D205, D705, D725, D206 and D462 (`independent_values`), with the reviewer's error estimate e per entry. `verify.py` checks every entry against the published central value with the review's pre-registered rule, |mine − central| ≤ T = max(3u, 3e, 1e-13 G), where u is the published uncertainty.

| graph | entries | worst \|mine − central\| / T | worst / (u + e) | worst / G |
|---|---|---|---|---|
| D337 | 32 | 0.42 | **1.20** | 8.6e-10 |
| D118 | 48 | 0.014 | 0.043 | 1.6e-15 |
| D122 | 48 | 0.014 | 0.040 | 1.5e-15 |
| D202 | 48 | 0.012 | 0.042 | 1.2e-15 |
| D205 | 48 | 0.016 | 0.047 | 1.6e-15 |
| D705 | 48 | 0.007 | 0.054 | 1.7e-14 |
| D725 | 48 | 0.044 | 0.13 | 1.7e-14 |
| D206 | 32 | 0.30 | 0.56 | 3.6e-8 |
| D462 | 64 | 0.030 | 0.049 | 1.6e-6 |

**Disclosure (D337).** At 500 GeV, ε⁰, 2Im the reviewer's value differs from the central value by 1.2e-10 of the block maximum, 1.2 × (u + e). Routes A and B agree there to about 1e-17 GeV⁻², and the reviewer's own grid error is 2.3e-16 GeV⁻². The difference is within the pre-registered tolerance (0.42 T) and consistent with the reviewer's own error, but larger than u alone. For D337 at 500 GeV ε⁰, treat u as an estimate at the 1e-10 G level.

D462/D463 ε⁻³ … ε⁻¹ here also agree with the poles published by the first stage within both uncertainties (worst 0.50 of u + u_first stage; the first stage had route A central at 500 GeV).

## Checks (`verify.py`)

`verify.py` uses only the Python standard library (no numpy needed) and no network. It reads this package and two public files of the first stage, pinned by hash. Its output is [`results.json`](results.json), which it regenerates and compares byte for byte.

| check | what it does |
|---|---|
| `manifest_and_pins` | SHA-256 of every package file; the public kinematics and first-stage values; each graph's producer source file against the current pins; the three repinned files |
| `schema` | the 28 graphs, stable ids, central and second route, 8 unlabelled, 20 with the review's label verbatim, all 8 blocks per graph (2 events × 2 scales × 2 measures) |
| `central_and_uncertainty` | re-derives all 608 central values and uncertainties from the shipped route values with the rule above; for D462/D463, the producer's uncertainty = max(\|A − B\|, route-B precision), with \|A − B\| recomputed |
| `leading_order` | each graph starts at its true leading order and runs through ε⁰ in every block and route; the leading coefficient is resolved (> 10 u) |
| `raw_exp_and_mu_relations` | exp = exp(2γ_E ε) × raw and μ² = 1 = exp(2 ln(1/mₜ²) ε) × (μ = mₜ), within u of both sides (worst 2.8e-3 of the allowance) |
| `independent_values` | the nine reviewer-checked graphs within the pre-registered tolerance (table above) |
| `poles_vs_first_stage` | D462/D463 ε⁻³ … ε⁻¹ against the first-stage package |
| `route_numbers_in_labels` | the worst route differences quoted in the labels (9.0e-12, 7.1e-9) are those of the shipped values |
| `scope` | 28 = 8 + 20; item 5 listed as not started and absent from every value file; D206/D382 from the supplement |
| `hygiene` | no private path, account label or e-mail address |
| `readme` | the statements required here are present |

### Mutation tests

Each mutation changes the data in memory and must make the named check fail.

| mutation | check that must fail |
|---|---|
| one central value changed by 1e-9 relative (D705) | `central_and_uncertainty` |
| D206 1 TeV uncertainties halved | `central_and_uncertainty` |
| route B used as central for D206 | `central_and_uncertainty` |
| leading pole dropped (D118) | `leading_order` |
| exp measure with exp(γ_E ε) instead of exp(2γ_E ε) | `raw_exp_and_mu_relations` |
| D462 independent value moved by 10 (u + e) | `independent_values` |
| item 3 grid check dropped | `central_and_uncertainty` |
| stale `fig8t-tensor-coupled.json` pin (4a8c765a) on D202 | `manifest_and_pins` |
| an item-5 graph dropped from "not started" | `scope` |

## Reproduce

```
python3 -B verify.py                         # from this directory; standard library only
```

It works in a checkout or in a `git archive` of the repository; it locates the repository root relative to itself.

## Files

| file | content |
|---|---|
| `fixtures/graphs/Dxxx.json` | one per graph: stable id, item, structure, release status and label, source file and hash, central and second route, leading order, the published `values` (per event, scale, measure, order: [2Re, 2Im], uncertainty_abs, route difference, grid check), the producer's route values `routes`, item 3 route C grid-check series, D462/D463 producer uncertainty, the route-C top-current check (item 2), the reviewer's independent values (nine graphs) |
| `fixtures/release-table.json` | the 28 graphs, labels, the rule, item 5 not started |
| `fixtures/pins.json` | current producer-file hashes, the three repinned files, private record hashes, public pins |
| `review/independent-review.json` | the review record, sanitised (account labels and private directory names removed) |
| `review/RECORD.md` | credit line, verdict, fixes and how they are met, every unmet or unchecked item |
| `results.json` | verifier output |
| `catalogue-entry.json` | rows for the dashboard catalogue |
| `MANIFEST.sha256` | SHA-256 of every file |

## Not established

- item 5 (D540, D544, D554, D561, D585, D589, D600, D604): not started;
- per-graph recomputation of the 19 graphs listed above;
- a graph-level grid check of route A for items 1 and 2;
- any sum over graphs.
