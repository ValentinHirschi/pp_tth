# q q̄ → t t̄ H, n_l⁰ one-loop products: the 32 graphs with a UV-divergent top word (corrected)

Cell `qqbar-two_loop_born-0`, group `one-loop-products` (106 graphs). This package releases **32 graphs**, each from its true leading pole through ε⁰. Each graph is a light factor (gluon bubble, ghost bubble, or incoming quark vertex) times one of the 8 UV-divergent open-top words.

This package is the **follow-up** announced in item 4 of the sibling package [`benchmarks/qqbar-nl0-one-loop-products38`](../qqbar-nl0-one-loop-products38/README.md). That README withholds these 32 graphs until a correction and a second review. Both have now happened. The sibling package is unchanged; other packages pin its files by hash. Its other statements stay as they are, except the order list corrected in item 6 below.

## Read this first

1. **What a value is.** Each value is one Feynman-gauge graph, 2 Σ_{h,c} B* G, at two events, two scales and two measures. Single graphs are gauge dependent. The gluon and ghost bubbles, the non-Abelian incoming vertex and the non-Abelian top words are gauge-dependent pieces. **There is no sum over graphs** in this package, and no sum over graphs of this subset would be meaningful.
2. **Released: 32 graphs, complete through ε⁰.** The graphs are D037, D040, D067, D069, D076, D078, D084, D086 (Bgh), D107, D111, D162, D164, D177, D179, D191, D193 (Bg), D152, D159, D269, D270, D286, D287, D301, D302 (Vq1-NA) and D251, D261, D470, D477, D489, D503, D515, D523 (Vq1-A).
   - Every light factor appears with every one of the 8 words exactly once.
   - The leading pole is ε⁻³ for the Vq1-A factor and ε⁻² for Bg, Bgh and Vq1-NA.
3. **History: what was wrong, and what changed.**
   - **The defect.** The first producer table of these 32 graphs took the leading order of a graph from a fixed table: lead = LEAD[factor] − 1 for a soft-box word, and LEAD[factor] for every other word. That table treated the 8 UV-divergent words as if they started at ε⁰. They start at ε⁻¹.
   - **The consequence.** The leading pole of all 32 graphs was dropped, so every series began one order too high. The exp-measure values were wrong at every reported order, because exp(2γ_E ε) × raw was formed without the leading term.
     - The sibling package quotes "up to 13 %" from the first review's sample of five graphs.
     - Over all 32 graphs, the error reaches 44 % of the block's largest coefficient (D269, 500 GeV, μ = mₜ, route B).
   - **Why the producer did not see it.** Both producer routes shared that order window and the shift, so their agreement could not reveal it.
   - **How it was caught.** It was **caught in review before anything was published**. The first independent review's blind values for D076, D159, D302, D477 and D503 had a leading order one below the producer's, and their exp values differed by 2–13 %. The 32 graphs were withheld from the sibling package. No value of the first table was ever published.
   - **The fix.** The corrected `products.py` reads the leading order from the series themselves, lead = lead(F) + lead(M), for every event and scale. lead(F) comes from the factor series and lead(M) from the route-A word series. Route B must agree, and the expected table is asserted, not used. The corrected code is in [`producer/products.py`](producer/products.py); its docstring describes the change. The producer also added [`producer/leadcheck.py`](producer/leadcheck.py), a check that does not share the order window.
   - **What did not change.** Raw values at the previously reported orders are **bitwise unchanged**, in routes A and B, for all 32 graphs and all 4 raw blocks. Only the leading pole was added and the exp values were recomputed. `verify.py` shows this from the superseded first table (check `history`).
4. **Central route and uncertainty.** Route A is central: the closed-form light factor times the public native word. The relative uncertainty is **1e-9** for all 32 graphs, from the second review's table (`D_uncertainty_and_central_route`).
   - u is one absolute number per block (event, scale, measure). It applies to every published coefficient of that block, to 2Re and to 2Im. It equals 1e-9 times the largest |coefficient| of the published series of the block, rounded up.
   - Route B (the producer's first-principles ε circle, N = 720) agrees with route A to 1.35e-10 of the block maximum at worst (D251, 500 GeV, μ = mₜ, raw).
   - These uncertainties are estimates from the difference of two routes and from resolution studies. They are not bounds.
5. **How precisely the word `tH-n~ntb` was confirmed independently.** This concerns D037, D107, D152 and D251.
   - The second reviewer's own route confirms D037, D107 and D152 to about **1.2e-6**, and D251 at ε⁰ to about **2.3e-5**. Leading order, colour and sign are confirmed exactly.
   - The limit comes from the reviewer's engine. For this word its results change by 1e-6 (ε¹) to 5e-5 (ε²) under changes of grid and parameter order, and this spread does not shrink with refinement. D251 needs the word at ε², because Vq1-A starts at ε⁻².
   - The 1e-9 uncertainty of these 4 graphs therefore rests on the producer's two routes. Route A is the native engine, which equals the public word to 1e-14 through ε¹. Route B is the first-principles ε circle, which agrees with native to ≤ 2e-10 from ε⁻¹ to ε². The first reviewer's and COLLIER's checks of the word through ε⁰ also support it.
   - The 28 graphs with the other 7 words are confirmed independently to ≤ 6.2e-10 at every order.
6. **Correction to the text about D462 and D463.** The sibling package's item 7(a), and the producer's corrected handoff, say that route B for D462 and D463 is present at ε⁻¹ (the handoff says "at ε⁻² and ε⁻¹"). Route B is present at **ε⁻³ through ε⁻¹**, in all 4 blocks and both measures (check `route_B_orders_D462_D463`, on the sibling package's producer table). The conclusion does not change: D462 and D463 have two routes through ε⁻¹, and ε⁰ is single-route and is not released.
7. **The leading-order check on the 16 chain graphs.** The producer's `leadcheck.py` covers the 56 factor × heavy-side graphs. It cannot read the chain table, whose graphs are two light factors times a Born overlap. Its three tests do apply to chains, and `verify.py` runs them on the **16 chain graphs** of the sibling package (check `chains_leadcheck`):
   - the reported orders equal lead(F₁) + lead(F₂) … ε⁰, with the leads read from the stored factor series;
   - raw route A equals 2 F₁ F₂ ⟨B|B_k⟩ rebuilt from the true leading pole;
   - exp = exp(2γ_E ε) × the full raw series.

   All 16 pass: leads ε⁻³ for D047, D051, D125 and D133, and ε⁻² for the other 12. The raw deviation is ≤ 2.2e-16 and the exp deviation ≤ 2.6e-16. The release steward also ran the same test on the producer's own chain table (ε⁻⁴ … ε¹), with the same leads and a deviation ≤ 1.6e-16. The chains were not affected by the defect.
8. **What the correction review only partly met.** The full list is in [`review/RECORD.md`](review/RECORD.md). In short:
   - **Corruption controls** were run on **one graph per factor class** (D078, D177, D159 and D489), not on all 32. On those four, a dropped leading pole, a sign flip, a word swapped with its mirror word and a 1e-6 factor finite-part error were each flagged at about 160 to 7e8 times the threshold. A 1e-6 factor error would not have been seen by the reviewer's comparison on the 4 `tH-n~ntb` graphs, whose threshold there is 1.5e-5 to 5.9e-4. In this package the factor series are checked against their closed forms to 1e-13 for every graph, so such an error is caught here (mutation `factor_finite_part_1e-6`).
   - **Colour signs.** Magnitudes, colour orderings, word and light-factor identification match the graph records for all 32. The sign was fixed from the graph record only for the **6 graphs without f^abc** (D470, D477, D489, D503, D515, D523). For the other **26**, the sign depends on the vertex orientation convention of f^abc and was fixed by the **value comparison**. The reviewer's own values agree at every order, so a sign flip would have shown up as a deviation of 2.
   - **Independence of the reviewer's second route.** The reviewer's cross-check through the public series (route P: F/Π_q × the public Bq × T1 graph) is **not independent of route A**, because the public word equals the producer's native word to 1e-14 through ε¹. Independence rests on the reviewer's own words (route M) in the first reviewer's D-dimensional engine.
9. **Reviews.** Both reviews are by Claude Opus 5.5, fresh context, separate account, single-model review acting as release gate. The first review found the defect; the second reviewed the correction and gave the verdict "release". Byte-identical copies of both records are in [`review/`](review/). [`review/RECORD.md`](review/RECORD.md) restates their conditions and every unmet or unchecked item.

## Conventions

- **Theory.** q q̄ → t t̄ H, bare, 't Hooft–Veltman scheme (HV), D = 4 − 2ε, Feynman gauge with ghosts, the Feynman rules of the public qqbar packages, g_s = |g_Htt| = 1. The exact SU(3) colour of each graph is included.
- **Observable.** 2 Σ_{h,c} B* G per graph, in GeV⁻². B is the tree amplitude and G the graph. Every order is published as [2Re, 2Im]; 2Re is the requested quantity.
- **Measures.** raw = (μ²)^ε d^Dl/(iπ^{D/2})/(16π²) per loop; exp = raw × exp(2γ_E ε).
- **Scales.** μ = mₜ (`mu_mt`) and μ² = 1 GeV² (`mu2_1`).
- **Events.** As in the sibling package (`fixtures/events.json` is a byte-identical copy):
  - `archived`: 500 GeV, mₜ = 173.3 GeV, m_H = 125 GeV;
  - `authors`: 1 TeV, **mₜ = 175 GeV**, m_H = 125 GeV.
- **Orders.** From the true leading pole through ε⁰.
- **Uncertainty.** u as in item 4 of [Read this first](#read-this-first).

## The 32 graphs

The table shows one number per graph, to identify it. All values are in [`fixtures/values.json.gz`](fixtures/values.json.gz). Each graph has 4 blocks (2 events × 2 scales), each with raw and exp, the central route, the orders and u.

- **Light factors.** All at the argument s. Bg and Bgh are the gluon and ghost bubbles. Vq1-A is the Abelian incoming vertex and Vq1-NA the one with a g g g vertex.
- **Words.** The 8 UV-divergent open-top words (T1 words). Each starts at ε⁻¹. Mirror pairs, with H on the other side of the top line: `tH-n~ntb` ↔ `tn~n-Htb`, `ta~H~a-Gtb` ↔ `tG-a~H~atb`, `tH-a~G~atb` ↔ `ta~G~a-Htb`, `tH-a~a-Gtb` ↔ `tG-a~a-Htb`.
- **Leading order.** The sum of the leading orders read from the stored factor and word coefficients (check `leading_pole_and_exp`).
- **f^abc.** The number of f^abc in the graph's colour (from the second review's colour census). 0 means the colour sign is fixed from the graph record.

| graph | light factor | word | leading order | f^abc | ε⁰: 2Re at 500 GeV, μ = mₜ, raw [GeV⁻²] | u of that block |
|---|---|---|---|---|---|---|
| D037 | Bgh(s) | `tH-n~ntb` | ε^-2 | 3 | -3.3406943307e-07 | 5.38e-16 |
| D040 | Bgh(s) | `tn~n-Htb` | ε^-2 | 3 | -3.4061097713e-07 | 4.89e-16 |
| D067 | Bgh(s) | `ta~H~a-Gtb` | ε^-2 | 2 | 1.4952684642e-07 | 2.25e-16 |
| D069 | Bgh(s) | `tG-a~H~atb` | ε^-2 | 2 | 9.7636048856e-08 | 2.13e-16 |
| D076 | Bgh(s) | `tH-a~G~atb` | ε^-2 | 2 | 1.2540705814e-07 | 1.65e-16 |
| D078 | Bgh(s) | `tH-a~a-Gtb` | ε^-2 | 2 | -5.5892432989e-07 | 6.03e-16 |
| D084 | Bgh(s) | `ta~G~a-Htb` | ε^-2 | 2 | 1.0572424735e-07 | 1.41e-16 |
| D086 | Bgh(s) | `tG-a~a-Htb` | ε^-2 | 2 | -4.8056661715e-07 | 5.13e-16 |
| D107 | Bg(s) | `tH-n~ntb` | ε^-2 | 3 | -7.5022482279e-06 | 8.77e-15 |
| D111 | Bg(s) | `tn~n-Htb` | ε^-2 | 3 | -7.4487655813e-06 | 8.2e-15 |
| D162 | Bg(s) | `ta~H~a-Gtb` | ε^-2 | 2 | 2.9717202362e-06 | 5.78e-15 |
| D164 | Bg(s) | `tG-a~H~atb` | ε^-2 | 2 | 1.9496682184e-06 | 4.77e-15 |
| D177 | Bg(s) | `tH-a~G~atb` | ε^-2 | 2 | 2.1177196770e-06 | 3.18e-15 |
| D179 | Bg(s) | `tH-a~a-Gtb` | ε^-2 | 2 | -1.1059057176e-05 | 1.11e-14 |
| D191 | Bg(s) | `ta~G~a-Htb` | ε^-2 | 2 | 1.7817072250e-06 | 2.73e-15 |
| D193 | Bg(s) | `tG-a~a-Htb` | ε^-2 | 2 | -9.4766157147e-06 | 9.5e-15 |
| D152 | Vq1-NA(s) | `tH-n~ntb` | ε^-2 | 2 | 2.3893929316e-06 | 2.76e-15 |
| D159 | Vq1-NA(s) | `tn~n-Htb` | ε^-2 | 2 | 2.3693848681e-06 | 2.59e-15 |
| D269 | Vq1-NA(s) | `ta~H~a-Gtb` | ε^-2 | 1 | -9.4073112991e-07 | 1.87e-15 |
| D270 | Vq1-NA(s) | `tG-a~H~atb` | ε^-2 | 1 | -6.1734405650e-07 | 1.55e-15 |
| D286 | Vq1-NA(s) | `tH-a~G~atb` | ε^-2 | 1 | -6.6410420630e-07 | 1.01e-15 |
| D287 | Vq1-NA(s) | `tH-a~a-Gtb` | ε^-2 | 1 | 3.5000442820e-06 | 3.51e-15 |
| D301 | Vq1-NA(s) | `ta~G~a-Htb` | ε^-2 | 1 | -5.5866099256e-07 | 8.63e-16 |
| D302 | Vq1-NA(s) | `tG-a~a-Htb` | ε^-2 | 1 | 2.9986830325e-06 | 3.01e-15 |
| D251 | Vq1-A(s) | `tH-n~ntb` | ε^-3 | 1 | -1.8221301709e-07 | 4.79e-16 |
| D261 | Vq1-A(s) | `tn~n-Htb` | ε^-3 | 1 | -2.7505211640e-08 | 4.65e-16 |
| D470 | Vq1-A(s) | `ta~H~a-Gtb` | ε^-3 | 0 | 5.8953089045e-07 | 2.04e-15 |
| D477 | Vq1-A(s) | `tG-a~H~atb` | ε^-3 | 0 | 5.3405032145e-07 | 1.77e-15 |
| D489 | Vq1-A(s) | `tH-a~G~atb` | ε^-3 | 0 | -3.9863314530e-07 | 4.16e-16 |
| D503 | Vq1-A(s) | `tH-a~a-Gtb` | ε^-3 | 0 | 7.5906314881e-08 | 7.11e-16 |
| D515 | Vq1-A(s) | `ta~G~a-Htb` | ε^-3 | 0 | -3.5397803701e-07 | 3.64e-16 |
| D523 | Vq1-A(s) | `tG-a~a-Htb` | ε^-3 | 0 | 1.1414015156e-07 | 6.13e-16 |

## How the values were obtained

Per graph, V = 2 F(ε) × M(ε) (a Laurent product), as in the sibling package.

**F, the light factors.** These are closed forms in D dimensions (the sibling package lists them). [`fixtures/factor-series.json`](fixtures/factor-series.json) is a byte-identical copy of the sibling package's stored series. `verify.py` re-derives every coefficient that is used here from Γ-function and ζ-value expansions with the standard library.

**M, the words.** M = Σ_{h,c} B* M1, undoubled, with the native colour factor, raw measure. [`fixtures/word-series.json`](fixtures/word-series.json) stores both routes, ε⁻² … ε³:

| route | what it is | checked against |
|---|---|---|
| A (central) | public native engine (stored N44 kernels), exported by the producer per word | 2 Π_q M equals the public light-bubble graph of `qqbar-bridge-top-current` (D045, D048, D127, D129, D143, D148, D155, D158) through ε⁰ to 7.9e-15 |
| B | the producer's first-principles ε circle, N = 720 | native to ≤ 4.9e-10 of the word maximum from ε⁻¹ to ε²; N = 480 is stored as the resolution check |

The poles that need the word only through ε⁰ (ε⁻³ and ε⁻² for Vq1-A; ε⁻² and ε⁻¹ otherwise) also agree with the factor times the public COLLIER word to ≤ 1.1e-12.

## Checks (`verify.py`)

`verify.py` uses only the Python standard library and no network. It reads the package and nine pinned public files (four public inputs and five files of the sibling package). All checks pass. Each check reports its measured numbers into [`results.json`](results.json), which the verifier regenerates and compares byte for byte.

| check | what it does | measured |
|---|---|---|
| `pins` | SHA-256 of 8 fixtures, 9 public files, 3 producer files (hashes from the producer's handoff) and the 2 review copies (hashes from the coordinator); events and factor series byte-identical to the sibling package | 22 files, no mismatch |
| `events` | momenta, mₜ, m_H equal to the public points; s from the momenta | equal |
| `factor_series` | every stored coefficient of q, Bg, Bgh, Vq1-A, Vq1-NA at s (2 events × 2 scales, ε⁻² … ε⁵) against the stdlib closed-form expansion | ≤ 5.4e-15 relative |
| `words_vs_public_light_graphs` | route-A words: 2 Π_q M against the public light-bubble graphs through ε⁰ | ≤ 7.9e-15 |
| `recompute` | every published value and every stored producer value (routes A and B) recomputed from the stored factor and word series, all 32 graphs, 256 blocks | ≤ 3.1e-16 (published and route A), ≤ 4.0e-16 (route B) |
| `leading_pole_and_exp` | the published series starts at the true leading order = lead(F) + lead(M) read from the stored coefficients of both routes, not from any declared field; exp = exp(2γ_E ε) × raw over the full series, published and producer route B | 32/32 graphs, 128 blocks; leads (F, M, graph) = (−2, −1, −3) for Vq1-A and (−1, −1, −2) otherwise; exp ≤ 2.2e-16; largest numerical zero below a leading order 4.0e-16 of its series |
| `words` | factor and word of each graph: this package, the sibling package's classification and the producer table agree; every factor × word once; the mirror map is an involution | agree |
| `route_agreement` | route B, stored and recomputed from the stored ε-circle words, against route A, ≤ 1e-9 of the block maximum | ≤ 1.35e-10 (D251, 500 GeV, μ = mₜ, raw) |
| `reviewer_values` | the second reviewer's own values for all 32 graphs and the first reviewer's blind predictions for D076, D159, D302, D477, D503 against the published values | 28 graphs ≤ 6.2e-10 (allowed 1e-9); `tH-n~ntb` graphs D037 1.2e-6, D107 1.0e-6, D152 1.0e-6, D251 2.25e-5, within the reviewer's frozen criterion (worst 0.073 of it); first reviewer ≤ 1.44e-10 (allowed 1e-9) |
| `poles_vs_collier` | the poles that need the word only through ε⁰, against factor × the public COLLIER word (μ = mₜ) | ≤ 1.13e-12 (allowed 1e-9) |
| `internal_precision` | words, ε⁻¹ … ε²: native vs ε circle N = 720, and N = 720 vs N = 480; graphs with route B at N = 480 | native vs N720 ≤ 4.9e-10; N720 vs N480 ≤ 4.4e-9 (at ε², which enters only Vq1-A at ε⁰); graphs with N480 ≤ 8.1e-10 |
| `history` | the superseded first table ([`fixtures/stage1-superseded.json.gz`](fixtures/stage1-superseded.json.gz)): it starts one order above the true leading pole; its raw values are bitwise unchanged; its exp values equal exp(2γ_E ε) × the raw series without its leading pole | 32/32 one order short; raw bitwise equal (routes A and B); exp reproduced to 2.6e-16; its exp error up to 44 % of the block maximum |
| `chains_leadcheck` | item 7: the leading-order check on the 16 chain graphs of the sibling package | 16/16 pass |
| `route_B_orders_D462_D463` | item 6: route B orders of D462 and D463 in the sibling package's producer table | ε⁻³, ε⁻², ε⁻¹ in all 4 blocks |
| `scope` | 32 graphs, equal to the sibling package's withheld list and to the second review's release list; 4 classes of 8; complete from the leading pole through ε⁰ in every block; u ≥ 1e-9 of the block maximum | as stated |
| `readme` | the statements and names required here are present | present |

### The steward's own checks

1. **Recomputation against the producer table, all 32 graphs, every order.** The recomputation from the stored series agrees with the producer's table, by order and relative to the block maximum:
   - route A: ε⁻³ 0, ε⁻² 7.5e-17, ε⁻¹ 2.3e-16, ε⁰ 3.1e-16;
   - route B: ε⁻³ 2.9e-17, ε⁻² 8.6e-17, ε⁻¹ 2.0e-16, ε⁰ 4.0e-16.

   See `results.json` → `recompute`.
2. **Leading orders.** They are read from the stored coefficients of both routes. A coefficient counts as zero below 1e-11 of its series' largest; the largest such zero found is 4.0e-16. Every graph starts at ε⁻³ (Vq1-A) or ε⁻² (the others), in all 128 blocks and in both routes.
3. **Measure identity.** exp = exp(2γ_E ε) × raw over the full series to ≤ 2.2e-16, for the published values and for the producer's route B.
4. **Inputs.** Every input was checked by hash before use:
   - the producer's corrected table and code, against the handoff's file list;
   - the word series, against the first reviewer's start-hash list of the producer's files (unchanged through both reviews);
   - the reviewers' values, against the review records' file lists.

### Mutation tests

Each mutation changes the data in memory and must make the named check fail for the stated reason.

| mutation | check that must fail | result |
|---|---|---|
| dropped leading pole (the defect of the first table: series from one order above the true pole, exp shifted from there) | `leading_pole_and_exp` | fails for all 32 graphs |
| exp ≠ exp(2γ_E ε) × raw (exp(γ_E ε) used) | `leading_pole_and_exp` | fails, deviation 0.64 of the block maximum |
| colour sign flip (every stored word series, both routes) | `recompute` | fails for all 32 graphs, deviation 2.0 |
| factor finite part changed by 1e-6 | `factor_series` | fails, 8.9e-7 |
| word swapped with its mirror word (`tH-n~ntb` ↔ `tn~n-Htb`) | `recompute` | fails for exactly the 8 graphs with these words (D037, D040, D107, D111, D152, D159, D251, D261), deviation 0.35 |

## Reproduce

```
python3 -B verify.py                         # from this directory; standard library only
```

`verify.py` works in a checkout or in a `git archive` of the repository. It locates the repository root relative to itself. The producer files in [`producer/`](producer/) need mpmath and the producer's private inputs; they are included so that the fix can be read, not to be run here.

## Files

| file | content |
|---|---|
| `fixtures/values.json.gz` | the published values: 32 graphs × 4 blocks × raw/exp, orders, [2Re, 2Im], central route, u |
| `fixtures/word-series.json` | the 8 words, route A (native) and route B (ε circle N = 720, and N = 480), ε⁻² … ε³, 2 events × 2 scales; mirror map; public light graph of each word; hashes of the producer files they come from |
| `fixtures/factor-series.json` | Laurent series ε⁻² … ε⁵ of the light factors (byte-identical to the sibling package) |
| `fixtures/producer-table.json.gz` | the producer's corrected route A and route B values of the 32 graphs, verbatim |
| `fixtures/stage1-superseded.json.gz` | the superseded first table of the 32 graphs: **not values**, kept only for the `history` check |
| `fixtures/review-values.json.gz` | the second reviewer's own values and stated errors (all 32), and the first reviewer's blind predictions (5 graphs) |
| `fixtures/classification.json` | the 32 graphs: ids, factor and word, mirror word, colour facts and how the sign was fixed |
| `fixtures/events.json` | both events and the Born overlaps (byte-identical to the sibling package) |
| `fixtures/pins.json` | SHA-256 pins |
| `producer/products.py` | the producer's corrected product code (verbatim; the fix is in its docstring and `series_lead`) |
| `producer/leadcheck.py` | the producer's leading-order check that does not share the order window (verbatim) |
| `producer/chains.py` | the factor closed forms both scripts import (verbatim, unchanged by the fix) |
| `review/stage1-independent-review.json` | the first independent review record, byte-identical copy |
| `review/fix32-independent-review.json` | the second independent review record (of the correction), byte-identical copy |
| `review/RECORD.md` | credit line, verdicts, conditions, and every unmet or unchecked item of both reviews |
| `results.json` | verifier output |
| `catalogue-entry.json` | rows for the dashboard catalogue |
| `MANIFEST.sha256` | SHA-256 of every file |

## Not established

- the word `tH-n~ntb` at ε¹ and ε² by a route independent of the producer beyond 2e-6 and 5e-5 (item 5);
- corruption controls by the reviewer on graphs other than D078, D177, D159 and D489 (item 8; this package's mutation tests cover all 32 at the level of the stored series);
- the colour sign of the 26 graphs with f^abc from the graph records (item 8; fixed at value level);
- the other graphs of the group: D462 and D463 at ε⁰, and the 34 graphs not reached (see the sibling package);
- any sum over graphs.
