# q q̄ → t t̄ H, n_l⁰ two-loop graphs that are products of two one-loop subgraphs: first stage (38 graphs, poles of D462 and D463)

Cell `qqbar-two_loop_born-0`, group `one-loop-products` (106 graphs). This package releases **38 graphs** from their true leading pole through ε⁰, and **D462 and D463 as poles only** (ε⁻³ … ε⁻¹). The other graphs of the group carry no value here.

## Read this first

1. **What a value is.** Each value is one Feynman-gauge graph, 2 Σ_{h,c} B* G, at two events, two scales and two measures. Single graphs are gauge dependent. The gluon and ghost bubbles, the incoming non-Abelian vertex and the non-Abelian top words are gauge-dependent pieces. **There is no sum over graphs** in this package, and no sum over graphs of this subset would be meaningful.
2. **Released: 38 graphs, complete through ε⁰.** These are 16 s-channel chains, 12 T_H × light-factor graphs, 4 graphs with the finite non-Abelian box and 6 graphs with a soft box.
3. **D462 and D463: poles only, not complete.** Only ε⁻³, ε⁻² and ε⁻¹ are published. ε⁰ needs the soft-box words at ε², and only the native engine has those. ε⁰ follows once a second route for the soft-box words at ε² agrees with native within a stated uncertainty at both events (review condition R4). No ε⁰ number of D462 or D463 appears anywhere in this package, and the stored soft-box word series stop at ε¹ so that none can be formed from them.
4. **Withheld: 32 graphs that wait for a correction.** These are D037, D040, D067, D069, D076, D078, D084, D086, D107, D111, D152, D159, D162, D164, D177, D179, D191, D193, D251, D261, D269, D270, D286, D287, D301, D302, D470, D477, D489, D503, D515 and D523. They carry no value, no uncertainty, and appear in no sum. Each is a bubble, Vq1-NA or Vq1-A factor times one of the 8 UV-divergent open-top words: `ta~H~a-Gtb`, `tH-n~ntb`, `tn~n-Htb`, `tG-a~a-Htb`, `ta~G~a-Htb`, `tH-a~a-Gtb`, `tH-a~G~atb`, `tG-a~H~atb`. The producer's `src/products.py` sets the leading order as if every non-soft word started at ε⁰. The 8 UV-divergent words start at ε⁻¹. The leading pole of these graphs is therefore dropped, and their exp-measure values are wrong at every reported order (up to 13 % relative). Both producer routes share that code, so their agreement could not show it. The 32 graphs follow after the correction (R1 and R2 of the review) and a second review.
5. **Not reached: 34 graphs.** The producer has no value for them; the reasons are in the table [below](#the-34-graphs-not-reached). The review and the coordinator speak of **36 graphs** the producer did not reach. That count includes D462 and D463, which lack ε⁰. By status the 106 graphs split as 38 + 2 + 32 + 34.
6. **Central route and uncertainty per class.** The values are from the review's table `D_uncertainty_and_central_route`. u is one absolute number per block (event, scale, measure). It applies to every published coefficient of that block, to 2Re and to 2Im. It equals the relative uncertainty below times the largest |coefficient| of the published series of the block.

   | class | central value | relative uncertainty |
   |---|---|---|
   | chains (16) | closed forms (route A) | 1e-11 |
   | T_H × light (12) | route A (public double-heavy T_H); route B (ε circle) agrees | 1e-10 |
   | X × finite non-Abelian box (4) | route A (native) | 5e-8 at 500 GeV, 5e-7 at 1 TeV |
   | X × soft box (6) | **500 GeV: route A; 1 TeV: route B** | 1.2e-7 at 500 GeV, 1e-8 at 1 TeV |
   | D462, D463, ε⁻³ … ε⁻¹ | as the soft box | 1.3e-7 at 500 GeV, 1e-8 at 1 TeV |

   - **Why route B at 1 TeV (R5).** The public `qqbar-bridge-soft-box-check` shows the native soft box off COLLIER at 1 TeV by 8.8e-6 at ε⁰ and 1.17e-4 at ε¹. The independent soft-box integrator (route B) matches COLLIER to 7e-15 at ε⁰. Route A differs from route B by up to 1.8e-5 of the largest coefficient at 1 TeV (D065). This is the native quadrature error, so route B is the central value there. At 500 GeV route A stays central.
   - **Steward's change to two numbers of the review's table.** The review gives 1.1e-7 for the soft boxes at 500 GeV. The measured |A − B| of these graphs is up to 1.1007e-7 (D268), so the review's value rounds the largest difference down. This package uses 1.2e-7, which covers it. The review does not quote D462 and D463 separately, and their measured |A − B| at 500 GeV is 1.2016e-7 (D463), so they carry 1.3e-7. Both changes only enlarge an uncertainty.
   - These uncertainties are estimates from the difference of two routes and from resolution studies. They are not bounds.
7. **Corrections to the producer's handoff (review condition R3).**
   - (a) For D462 and D463, **ε⁻¹ has two routes**: route B is present at ε⁻¹, and only ε⁰ is single-route. The handoff said ε⁻¹ was single-route.
   - (b) **Libraries.** NinjaRS and TIRust do give the HV rational terms when the **μ² numerator is supplied explicitly** (NinjaRS `MuTensorNumerator`; TIRust μ² integrals through `dimension_shift`). Only the **automatic R2** of NinjaRS (`--r2`) is **FDH**. The handoff said "HV not implemented". See [One-loop libraries](#one-loop-libraries).
8. **Review and its disclosures.** The independent review is by Claude Opus 5.5, fresh context, separate account, single-model review acting as release gate. Its record is in [`review/`](review/). What it did not meet or did not check is restated in [`review/RECORD.md`](review/RECORD.md). In short:
   - its own 1e-12 criterion for the chains was missed (agreement 2-4e-12, method good to 9e-12);
   - ε⁰ of D241 was not tested by the reviewer's own route;
   - the reviewer's route for the finite parts of the soft-box graphs shares public native data with route A;
   - no library was run by the reviewer.

## Conventions

- **Theory.** q q̄ → t t̄ H, bare, 't Hooft–Veltman scheme (HV), D = 4 − 2ε, Feynman gauge with ghosts, the Feynman rules of the public qqbar packages, g_s = |g_Htt| = 1. The exact SU(3) colour of each graph is included.
- **Observable.** 2 Σ_{h,c} B* G per graph, in GeV⁻². B is the tree amplitude and G the graph. Every order is published as [2Re, 2Im]; 2Re is the requested quantity.
- **Measures.** raw = (μ²)^ε d^Dl/(iπ^{D/2})/(16π²) per loop; exp = raw × exp(2γ_E ε).
- **Scales.** μ = mₜ (`mu_mt`) and μ² = 1 GeV² (`mu2_1`).
- **Events.**
  - `archived`: 500 GeV, mₜ = 173.3 GeV, m_H = 125 GeV (the public archived point).
  - `authors`: 1 TeV, **mₜ = 175 GeV**, m_H = 125 GeV (`benchmarks/qqbar-bridge-top-current/fixtures/authors-point.json`).
- **Orders.** The released graphs run from their true leading pole through ε⁰; D462 and D463 run through ε⁻¹.
- **Uncertainty.** u as in item 6 of [Read this first](#read-this-first).

## The 38 released graphs and the poles of D462, D463

The table shows one number per graph, to identify it. All values are in [`fixtures/values.json.gz`](fixtures/values.json.gz). Each graph has 4 blocks (2 events × 2 scales), each with raw and exp, the central route, the orders and u.

- **Light factors.** Bg and Bgh are the gluon and ghost bubbles. Vq1-A is the Abelian incoming vertex and Vq1-NA the one with a g g g vertex. The argument is s, or K² = (p₃ + p₄)².
- **Heavy side.** A T1 top word (open top current), T_H (closed-top Higgs triangle H g* g*, one orientation), or the Born for the chains.
- **Leading order.** The sum of the leading orders read from the stored factor and heavy-side coefficients (check 1 below).

| graph | class | light factor(s) | heavy side | leading order | central route 500 GeV / 1 TeV | highest published order: 2Re at 500 GeV, μ = mₜ, raw [GeV⁻²] | u of that block |
|---|---|---|---|---|---|---|---|
| D003 | chains | Bgh × Bgh | Born, H next to t | ε^-2 | A / A | ε^0: -6.8880430489e-08 | 6.89e-19 |
| D007 | chains | Bgh × Bgh | Born, H next to t̄ | ε^-2 | A / A | ε^0: -6.3038856173e-08 | 6.31e-19 |
| D023 | chains | Bgh × Bg | Born, H next to t | ε^-2 | A / A | ε^0: -1.3058278403e-06 | 1.35e-17 |
| D024 | chains | Bg × Bgh | Born, H next to t | ε^-2 | A / A | ε^0: -1.3058278403e-06 | 1.35e-17 |
| D026 | chains | Bgh × Bg | Born, H next to t̄ | ε^-2 | A / A | ε^0: -1.1950838986e-06 | 1.23e-17 |
| D027 | chains | Bg × Bgh | Born, H next to t̄ | ε^-2 | A / A | ε^0: -1.1950838986e-06 | 1.23e-17 |
| D030 | chains | Vq1-NA × Bgh | Born, H next to t | ε^-2 | A / A | ε^0: 4.1231580326e-07 | 4.27e-18 |
| D033 | chains | Vq1-NA × Bgh | Born, H next to t̄ | ε^-2 | A / A | ε^0: 3.7734834749e-07 | 3.91e-18 |
| D047 | chains | Vq1-A × Bgh | Born, H next to t | ε^-3 | A / A | ε^0: 1.0813474936e-07 | 1.35e-18 |
| D051 | chains | Vq1-A × Bgh | Born, H next to t̄ | ε^-3 | A / A | ε^0: 9.8964115989e-08 | 1.24e-18 |
| D091 | chains | Bg × Bg | Born, H next to t | ε^-2 | A / A | ε^0: -2.4170026723e-05 | 2.71e-16 |
| D094 | chains | Bg × Bg | Born, H next to t̄ | ε^-2 | A / A | ε^0: -2.2120228162e-05 | 2.48e-16 |
| D097 | chains | Vq1-NA × Bg | Born, H next to t | ε^-2 | A / A | ε^0: 7.6213996275e-06 | 8.59e-17 |
| D101 | chains | Vq1-NA × Bg | Born, H next to t̄ | ε^-2 | A / A | ε^0: 6.9750480876e-06 | 7.86e-17 |
| D125 | chains | Vq1-A × Bg | Born, H next to t | ε^-3 | A / A | ε^0: 3.0653805538e-06 | 3.24e-17 |
| D133 | chains | Vq1-A × Bg | Born, H next to t̄ | ε^-3 | A / A | ε^0: 2.8054134168e-06 | 2.96e-17 |
| D074 | T_H x light | Bgh(s) | `T_H` | ε^-1 | A / A | ε^0: -1.7149939293e-07 | 2.01e-17 |
| D075 | T_H x light | Bgh(s) | `T_H` | ε^-1 | A / A | ε^0: -1.7149939293e-07 | 2.01e-17 |
| D080 | T_H x light | Bgh(K²) | `T_H` | ε^-1 | A / A | ε^0: -1.8718848864e-07 | 2.05e-17 |
| D082 | T_H x light | Bgh(K²) | `T_H` | ε^-1 | A / A | ε^0: -1.8718848864e-07 | 2.05e-17 |
| D175 | T_H x light | Bg(s) | `T_H` | ε^-1 | A / A | ε^0: -2.9940499060e-06 | 3.80e-16 |
| D176 | T_H x light | Bg(s) | `T_H` | ε^-1 | A / A | ε^0: -2.9940499060e-06 | 3.80e-16 |
| D181 | T_H x light | Bg(K²) | `T_H` | ε^-1 | A / A | ε^0: -3.2921427245e-06 | 3.82e-16 |
| D183 | T_H x light | Bg(K²) | `T_H` | ε^-1 | A / A | ε^0: -3.2921427245e-06 | 3.82e-16 |
| D284 | T_H x light | Vq1-NA(s) | `T_H` | ε^-1 | A / A | ε^0: 9.4085017103e-07 | 1.20e-16 |
| D285 | T_H x light | Vq1-NA(s) | `T_H` | ε^-1 | A / A | ε^0: 9.4085017103e-07 | 1.20e-16 |
| D487 | T_H x light | Vq1-A(s) | `T_H` | ε^-2 | A / A | ε^0: 4.7041185815e-07 | 5.81e-17 |
| D488 | T_H x light | Vq1-A(s) | `T_H` | ε^-2 | A / A | ε^0: 4.7041185815e-07 | 5.81e-17 |
| D034 | X x finite non-Abelian box | Bgh(s) | `tn~H~ntb` | ε^-1 | A / A | ε^0: 1.6080673188e-06 | 8.14e-14 |
| D103 | X x finite non-Abelian box | Bg(s) | `tn~H~ntb` | ε^-1 | A / A | ε^0: 2.9761793457e-05 | 1.55e-12 |
| D145 | X x finite non-Abelian box | Vq1-NA(s) | `tn~H~ntb` | ε^-1 | A / A | ε^0: -9.3845753793e-06 | 4.89e-13 |
| D241 | X x finite non-Abelian box | Vq1-A(s) | `tn~H~ntb` | ε^-2 | A / A | ε^0: -2.4454538839e-06 | 1.99e-13 |
| D065 | X x soft box | Bgh(s) | `ta~G~H~atb` | ε^-2 | A / B | ε^0: -6.9753692186e-07 | 1.28e-13 |
| D066 | X x soft box | Bgh(s) | `ta~H~G~atb` | ε^-2 | A / B | ε^0: -8.3261522462e-07 | 1.42e-13 |
| D160 | X x soft box | Bg(s) | `ta~G~H~atb` | ε^-2 | A / B | ε^0: -9.1083038360e-06 | 2.26e-12 |
| D161 | X x soft box | Bg(s) | `ta~H~G~atb` | ε^-2 | A / B | ε^0: -1.1274201509e-05 | 2.49e-12 |
| D267 | X x soft box | Vq1-NA(s) | `ta~G~H~atb` | ε^-2 | A / B | ε^0: 2.8035889714e-06 | 7.12e-13 |
| D268 | X x soft box | Vq1-NA(s) | `ta~H~G~atb` | ε^-2 | A / B | ε^0: 3.4805287616e-06 | 7.84e-13 |
| D462 | X x soft box (poles only) | Vq1-A(s) | `ta~G~H~atb` | ε^-3 | A / B | ε^-1: -4.0181512670e-07 | 1.55e-13 |
| D463 | X x soft box (poles only) | Vq1-A(s) | `ta~H~G~atb` | ε^-3 | A / B | ε^-1: -5.3083143325e-07 | 1.70e-13 |

## How the values were obtained

Per graph, V = 2 F(ε) × M(ε) (a Laurent product). For the chains, V = 2 F₁(ε) F₂(ε) × ⟨B|B_k⟩.

**F, the light factors.** These are closed forms in D dimensions, all scalar because the q^μq^ν parts of every bubble vanish against the conserved massless quark current:
- gluon bubble: π_gl = C_A (6D − 5)/(4(D − 1)) B0;
- ghost bubble: π_gh = C_A/(4(D − 1)) B0;
- Abelian vertex: F_A = (C_F − C_A/2)(−2 sC0 − (3 + 2ε) B0);
- non-Abelian vertex: F_NA = −(C_A/2) B0.

[`producer/factor_series.py`](producer/factor_series.py) (mpmath) writes their Laurent series with the producer's own code. `verify.py` re-derives every coefficient from Γ-function and ζ-value expansions with the standard library.

**M, the heavy side.** It includes the native colour factor.

| object | route A | route B |
|---|---|---|
| soft-box words `ta~G~H~atb`, `ta~H~G~atb` | public native engine (stored N44 kernels), exported by the producer through ε³; stored here through ε¹ only | 500 GeV: public radial-circle values (`qqbar-bridge-top-current` external controls); 1 TeV: public independent soft-box integrator (`qqbar-bridge-soft-box-check`); through ε¹ |
| finite non-Abelian box `tn~H~ntb` | public native engine | ε⁰, ε¹ from the public `review_exact_deps_cube` (independent of native); ε² from the producer's ε circle (N = 200) |
| T_H | public `double_heavy_double_virtual` fixture (one orientation, raw measure, transported in μ) | producer's first-principles ε circle (N = 720) |
| Born overlaps ⟨B\|B_k⟩ (chains) | explicit Dirac traces (public `qqbar-bridge-partners` `analytic.born_overlaps`) | — the chains' route B is the public native light-bubble sibling × the ratio F_X/F_q |

**New numbers.**
- the 14 factors that are not public; of these, only the K² bubbles enter the released graphs;
- the T1 words at ε²;
- T_H at ε².

Everything else is public: the T1 words through ε¹ and T_H through ε², from public packages at commit `ee0e42e` (byte-identical today).

**Inventory corrections (confirmed by the review).**
- (i) The 11 Vq1-NA × T1 graphs need the open top current only through ε¹, because F_NA has only a single pole.
- (ii) Both gluons of T_H are off shell: s and K² = 4.08 mₜ² > 0.
- (iii) The family table lists 15 top-line and 11 cross-line graphs, while the family text says 12 and 8. The extra 3 + 3 are the figure-eight graphs with a four-gluon vertex: D206, D209, D212 and D382, D383, D384.

## Classification of the 106 graphs

[`fixtures/classification.json`](fixtures/classification.json) lists every graph:
- stable id, inventory family and topology (96 with two disjoint cycles, 10 figure-eight);
- its two factors, out of 30 distinct factors (14 of them new), each with a description and its word;
- the producer's status and the release status here;
- for the 34 graphs not reached, the reason.

By inventory family the 106 graphs are 60 gauge-reducible products, 16 closed-Higgs factorised, 15 top-line, 11 cross-line planar, 2 incoming vertex and 2 s-channel self-energy graphs.

### The 34 graphs not reached

| graphs | what is missing |
|---|---|
| D318, D322, D352, D367, D631, D645, D652, D663, D690, D705, D709, D725 | Both factors are public T1 words, but they are joined by a top propagator, so the product is a Dirac-matrix product along the top line, not a scalar product. |
| D540, D544, D554, D561, D585, D589, D600, D604 | Light–top boxes on the cross line (IR double pole) with open top Dirac indices; not public, no route in hand. |
| D206, D209, D212, D382, D383, D384 | Massive open-top loops ending on the four-gluon vertex, tensor-coupled to the other loop. |
| D118, D122 | Two tensor bubbles joined at the four-gluon vertex; the Feynman-rule normalisation needs an independent check. |
| D202, D205 | Massless quark vertex loop closing on the four-gluon vertex (IR double pole), tensor-coupled to the bubble. |
| D337, D339 | T_H × on-shell t t̄ g*(K) non-Abelian vertex (F1, F2 structures, not a scalar factor). |
| D614, D616 | T_H × on-shell Abelian massive vertex at K² (soft pole). |

D462 and D463 (soft-box words at ε²) complete the producer's list of 36.

## Checks (`verify.py`)

`verify.py` uses only the Python standard library and no network. It reads the package and eight pinned public files. All checks pass. Each check reports its measured numbers into [`results.json`](results.json), which the verifier regenerates and compares byte for byte.

| check | what it does | measured |
|---|---|---|
| `pins` | SHA-256 of 6 fixtures, 8 public files and the factor script | 15 files, no mismatch |
| `events` | momenta, mₜ, m_H equal to the public points; s and K² from the momenta | equal; the double-heavy fixture's momenta agree to 2.6e-15 |
| `factor_series` | every stored factor coefficient (5 factors × 2 arguments × 2 events × 2 scales, ε⁻² … ε⁵) against the stdlib closed-form expansion | ≤ 5.4e-15 relative |
| `heavy_series_public_inputs` | the public-input parts of the heavy series are rebuilt from the public files: T_H route A from the double-heavy fixture; soft-box and box route B; route A words via 2 Π_q M = the public light-bubble graphs through ε⁰ | 2.5e-15; exact; exact; 2.4e-13 |
| `recompute` | every published value and every stored producer value (both routes) is recomputed from the stored factor and heavy series | ≤ 2.6e-16 (published), ≤ 5.8e-16 (producer route B) |
| `leading_pole_and_exp` | the published series starts at the true leading order = Σ leading orders read from the stored coefficients, not from any declared field; exp = exp(2γ_E ε) × raw over the full series | 40/40 graphs, 160 blocks; exp ≤ 2e-16; largest numerical zero below a leading order 4.3e-16 of its series |
| `words` | heavy side of each graph from the classification; none uses one of the 8 UV-divergent words | none |
| `route_agreement` | second route against the central one, ≤ the class uncertainty (relative to the block maximum) | chains 1.5e-14; T_H 5.7e-11; box 4.8e-8 / 4.8e-7; soft box 1.1e-7 (500 GeV), and A vs B at 1 TeV 1.8e-5 (B central, see item 6) |
| `poles_vs_collier` | pole orders that need the word only through ε⁰, against factor × the public COLLIER word (μ = mₜ) | box 2.2e-11; soft box 2.2e-8 (500 GeV, route A) and 3.9e-15 (1 TeV, route B) |
| `internal_precision` | ε-circle resolution, the two T_H orientations, T_H route A vs B | T_H ≤ 1.3e-11; box ε² N200 vs N140 ≤ 4.8e-6 of the word (enters D241 ε⁰ only through F_A's double pole) |
| `scope` | 106 = 38 + 2 + 32 + 34; classes 16/12/4/6; no ε⁰ of D462/D463 anywhere; soft-box series stop at ε¹; no withheld id in a value file | as stated |
| `readme` | the statements and names required here are present | present |

### The steward's own checks (not covered by the review)

1. **True leading pole and the exp measure, for all 38 graphs and the poles of D462 and D463.** The leading order of each graph is read from the stored factor and word coefficients themselves. A coefficient counts as zero below 1e-11 of its series' largest; the largest such zero found is 4.3e-16. The published series starts there in all 160 blocks, and exp = exp(2γ_E ε) × raw over the full series to ≤ 2e-16.
2. **D080, D082, D181, D183, D284, D285, D487, D488**, which are not in the review's sample. The recomputation from the stored series agrees with the producer's table at every order: ≤ 4.6e-17 at the poles and ≤ 2.0e-16 at ε⁰, relative to the block maximum (`results.json` → `recompute`).
3. **Words.** None of the 38 graphs, and neither D462 nor D463, uses a UV-divergent word:
   - the 16 chains have no word;
   - the 12 T_H graphs use T_H;
   - D034, D103, D145 and D241 use `tn~H~ntb`;
   - D065, D160, D267 and D462 use `ta~G~H~atb`;
   - D066, D161, D268 and D463 use `ta~H~G~atb`.

### Mutation tests

Each mutation changes the data in memory and must make the named check fail for the stated reason.

| mutation | check that must fail | result |
|---|---|---|
| dropped leading pole (the R1 defect: series from one order above the true pole, exp shifted from there) | `leading_pole_and_exp` | fails for all 40 graphs |
| exp ≠ exp(2γ_E ε) × raw (exp(γ_E ε) used) | `leading_pole_and_exp` | fails, deviation 0.44 of the block maximum |
| colour sign flip (every heavy series and Born overlap) | `recompute` | fails for all 40 graphs, deviation 2.0 |
| factor finite part changed by 1e-6 | `factor_series` | fails, 8.9e-7 |
| soft boxes swapped | `recompute` | fails for exactly the 8 soft-box graphs (D065, D066, D160, D161, D267, D268, D462, D463), deviation 0.19 |

## One-loop libraries

The usage note on the three Rust one-loop libraries is the source for this section.

- **NinjaRS** (`41e2123`) does tensor integrals and full amplitudes by integrand reduction. Its μ² numerators (`MuTensorNumerator`) give the HV rational terms when the μ² numerator is supplied explicitly. Its automatic R2 (`--r2`) is FDH, not HV. It does not go beyond ε⁰.
- **TIRust** (`e4f03f1`) does Cartesian tensor integrals with UV and IR poles separated. Its μ² integrals through `dimension_shift` give the HV rational terms when the μ² numerator is supplied explicitly. On-shell legs must be passed as supplied invariants. It does not go beyond ε⁰.
- **oneloopmaster** (`ffdf9b1`) gives scalar A0, B0, C0 and D0 through ε⁰, and A0 and B0 through ε¹. The producer used it for the massless masters B0 and C0 of every light factor, which agree with the closed forms to 2.3e-16 and 3.0e-16.
- **What none of them gives.** No triangle or box beyond ε⁰. TIRust and NinjaRS take their scalar masters from oneloopmaster, so they check a reduction but not the masters.
- **Who ran what.** No library was run by the reviewer or by the release steward. Nothing new was built for this release. No released value depends on a library: the ε¹ and ε² heavy-side orders come from the ε circle, the native engine and the public integrators.

## Cost

Producer, single-threaded, on a heavily loaded host:

| task | time |
|---|---|
| native route A currents | about 10 s per event |
| ε-circle numerator fits | 9–45 s per word, 12 s for T_H |
| ε-circle integration of the finite box | about 330 s (N = 100), about 820 s (N = 140), about 1,700 s (N = 200) per event |
| T_H, UV words and bubbles | under 105 s each per event |
| oneloopmaster release build | 6 min 47 s at 4 jobs (producer, for the masters) |

`verify.py` runs in a few seconds on one core.

## Reproduce

```
python3 -B verify.py                         # from this directory; standard library only
python3 -B producer/factor_series.py         # optional, needs mpmath: rewrites fixtures/factor-series.json
```

`verify.py` works in a checkout or in a `git archive` of the repository. It locates the repository root relative to itself.

## Files

| file | content |
|---|---|
| `fixtures/values.json.gz` | the published values: 40 graphs × 4 blocks × raw/exp, orders, [2Re, 2Im], central route, u |
| `fixtures/factor-series.json` | Laurent series ε⁻² … ε⁵ of q, Bg, Bgh, Vq1-A, Vq1-NA at s and K², both events and scales |
| `fixtures/heavy-series.json` | heavy-side series M, route A and route B (soft boxes through ε¹, box and T_H through ε²); lower-resolution and other-orientation series for the precision checks; provenance |
| `fixtures/producer-table.json.gz` | the producer's route A and route B values of the 40 graphs, as handed over (ε⁰ of D462/D463 removed) |
| `fixtures/classification.json` | the 106 graphs, 30 factors, release status and reasons |
| `fixtures/events.json` | both events and the Born overlaps |
| `fixtures/pins.json` | SHA-256 pins |
| `producer/factor_series.py` | generator of the factor series (the producer's closed forms, verbatim) |
| `review/independent-review.json` | the independent review record, sanitised copy (the private file-hash list and directory names removed) |
| `review/RECORD.md` | credit line, verdict, conditions, and every unmet or unchecked item of the review |
| `results.json` | verifier output |
| `catalogue-entry.json` | rows for the dashboard catalogue |
| `MANIFEST.sha256` | SHA-256 of every file |

## Not established

- the 32 graphs waiting for R1 (no value here);
- ε⁰ of D462 and D463;
- the 34 graphs not reached;
- a colour census of the product graphs recomputed graph by graph (the review verified colour at value level for its 14 sampled graphs; the producer's census check covers all 56 X × heavy graphs);
- ε⁰ of D241 by a third route (route A native and route B deps cube plus ε circle agree to 4.8e-7 at 1 TeV);
- any sum over graphs.
