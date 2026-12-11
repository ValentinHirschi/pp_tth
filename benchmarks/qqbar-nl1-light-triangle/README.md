# q q̄ n_l¹ light-triangle graphs: two-loop Born-interference values, per graph

This package publishes per-graph values of the bare two-loop × Born interference for the **six light-triangle-to-top-line graphs** of the q q̄ → t t̄ H cell with one closed light-quark loop (cell `qqbar-two_loop_born-1`). All six are members of the planar integral family T1 ([arXiv:2312.08131v2](https://arxiv.org/abs/2312.08131v2)) at the bank chart.

**Label of every graph:**

> 500 GeV archived event only, eps^-4..eps^0; exact Born-projected numerators; uncertainty is the master error bound; reduction tables from the T1 grouped campaign (checked at fresh primes); not gauge invariant

**D111 and D112 add:** rows-64/65 rotation reproduced independently (two checks)

```bash
python3 -B -I benchmarks/qqbar-nl1-light-triangle/verify.py            # 15 checks and 21 negative controls, about 20 s
python3 -B -I benchmarks/qqbar-nl1-light-triangle/verify.py --output /path/outside/receipt.json
```

Run it from a checkout or from a clean `git archive`. It needs Python 3.8+ and nothing else: no network, numpy, mpmath or Rust. It reads this directory, three public files of the repository and the public T1 reduction rows of [`../t1-family-born-values`](../t1-family-born-values/), all pinned in [`provenance.json`](provenance.json). Exit code 0 means every check passed and every negative control failed as required.

## Released graphs

| Graph | Stable id | Words (exact, nonzero) | Through rows 64/65 | value ε⁰ (raw, μ = m_t), GeV⁻² | master bound ε⁰ | compatible with zero |
| --- | --- | ---: | ---: | ---: | ---: | --- |
| D111 | e4b350e0fcd8d98cd4a6c4ad242b98c3 | 524 | 83 | 2.7862926040391738e-6 | 1.2e-28 | ε⁻⁴, ε⁻³, ε⁻² |
| D112 | ccafbe7c9e18dedeb86f17acb1ed93d5 | 524 | 83 | 7.9608360115404967e-7 | 3.5e-29 | ε⁻⁴, ε⁻³, ε⁻² |
| D117 | a10c5ff829016442f9502d2d4ab34d51 | 272 | 0 | −2.0248663671693037e-7 | 5.9e-31 | ε⁻⁴, ε⁻³ |
| D118 | 6a6fa2669e2e523414004540b8898b1b | 272 | 0 | −7.0870322850925628e-7 | 2.1e-30 | ε⁻⁴, ε⁻³ |
| D123 | 3dec48897c188aba855943396c3f5921 | 272 | 0 | −6.8817020251516381e-7 | 1.6e-29 | ε⁻⁴, ε⁻³ |
| D124 | d6e6b5b4abb2ea7cb0cb1546a6a4f0c3 | 272 | 0 | −1.9662005786147537e-7 | 4.6e-30 | ε⁻⁴, ε⁻³ |

"Compatible with zero" means |value| ≤ master bound (raw, μ = m_t). The verifier recomputes it and requires the label to match. At these orders |ε⁻³| ≤ 9 × 10⁻³⁸ GeV⁻² against bounds of 2 × 10⁻³⁴ to 6 × 10⁻³³, and for D111/D112 |ε⁻²| ≤ 6 × 10⁻³⁷ against bounds of at least 7 × 10⁻³².

All four variants (raw and exp measure, μ = m_t and μ² = 1 GeV²) are in each graph file. Each graph is a bare individual Feynman-gauge graph and is **not gauge invariant**. The six graphs are only part of the cell, so their sum is not gauge invariant either.

## What one graph file holds

`fixtures/graphs/<graph>.json.gz`:

- `graph`: display name, stable id, cell, channel, n_l power, family T1, the chart, and the T1 denominator powers.
- `label`: the label above, the numerator source (`exact`), the uncertainty type (master error bound, no fit-noise term), the scope, "not gauge invariant", the orders compatible with zero, and the review's label.
- `numerators`: the **exact Born-projected numerator coefficient of every word** at ε⁰, ε¹ and ε², as Gaussian rationals, verbatim from the deedc58 exact-numerator tool at the bank chart. All exactly nonzero words are included: 524 for D111/D112 and 272 for the others. The coefficient used is P_w = (deedc58 coefficient) / binary64(173.3), with binary64(173.3) = 3048725841497293/2⁴⁴, divided exactly.
- `master_coefficients`: the coefficient vector C_r[o] per T1 row and ε order (raw, μ = m_t), with 40 significant digits. The value at order n is

  value_n = 2 Im S_n / [(16 pi^2)^2 m_t], S_n = Σ_r Σ_o C_r[o] g_r[n−o] / root_r,

  with g_r[k] the weight-k coefficient of canonical T1 master r and root_r its square root, or 1.
- `word_level_abs_sum`: Σ |P_w K_{w,r}| per row and order, used only as a tolerance scale.
- `root_of_row`, `roots`, `masters`: the root of each row and its value at the event, and the weights 0…4 with absolute errors of each row, copied from the public bank [`benchmarks/oracle/native_planar/bank-archived.json.gz`](../oracle/native_planar/bank-archived.json.gz).
- `values_GeV-2`: the producer's values, verbatim, per scale: `raw`, `raw_bound`, `exp` and `exp_bound`.
- `rows_64_65_rotation` (D111, D112): see below.
- `source_record`, `review`: the producer record by name and SHA-256, and the review decision.

## How the verifier recomputes

1. **Coefficients, exactly.** It rebuilds C_r[o] = Σ_w Σ_j P_w[j] [ε^{o−j}] K_{w,r}(ε) in exact Gaussian-rational arithmetic from the numerators and the reduction rows.
   - Words in zero sectors (48 for D111/D112, 30 for the others) contribute nothing.
   - Symmetry rows 1000+ fold onto their canonical row.
   - The stand-in rows 64/65 are rotated with Q (below), at 60 digits.
   - The result must equal the shipped vector to 10⁻³⁸ of the word-level sum. The worst case is 9 × 10⁻⁴² of it.
2. **Roots.** It evaluates the 14 T1 roots from the published formulas at the bank chart, which it rebuilds exactly from the native event of [`events.json`](../oracle/native_planar/events.json).
3. **Values and bounds.** It recomputes all 120 values and 120 master bounds from the coefficients, the bank masters and those roots, to 10⁻¹⁵ relative.
4. **Labels and release table.** It checks the labels and the release table.

**Reduction rows.** The 750 distinct words of the six graphs fall into two groups:

- **86 in zero sectors.**
- **664 in nonzero sectors**, all covered by six completed tables of the T1 grouped-reduction campaign (b187-sym, b57-all, job-bank-S191-A, job-bank-S251-A, job-bank-S253-A, s2-bank-S191-B).
  - **547** of these words are already public in [`../t1-family-born-values/fixtures/reduction-rows.json.gz`](../t1-family-born-values/fixtures/reduction-rows.json.gz). They are **referenced** in [`fixtures/reduction-rows.json.gz`](fixtures/reduction-rows.json.gz) by the SHA-256 of their canonical JSON, and the verifier checks each one. The 50 basis rows and the nonzero-sector list are referenced the same way.
  - The other **117** words ship in full.

The tables are exact over ℚ(ε) at the bank chart. Each of the six passed a fresh-prime check-mode rerun: 3 primes, exit 0, from 216 cells (b57-all) to 269376 cells (job-bank-S251-A) compared. The results are pinned in `provenance.json`. Five of the tables also supply the T1 package. The sixth, s2-bank-S191-B, supplies 7 sector-191 words, all shipped here. Across the campaign's 48 bank tables, the 647 words that appear in more than one table are identical. The referenced file is pinned at commit f0f9d29. If it later changes elsewhere, the per-word hashes still decide.

**Negative controls** (each must make a check fail):

- a root sign flipped;
- m_t = 173 in the normalisation;
- the coefficients shifted by one ε order;
- a one-loop μ rule;
- the exp(2γ_E ε) factor dropped;
- a fixture byte changed;
- the numerators not divided by binary64(173.3);
- two masters swapped;
- a private path;
- the non-principal root branch;
- **the wrong chart**: the roots evaluated at the public `crossed_family_chart` of events.json, which breaks the values and, through Q, the D111 coefficients;
- the symmetry fold dropped;
- the numerators shifted by one ε order;
- **the rows-64/65 rotation dropped** (D111 and D112);
- the rotation transposed;
- a referenced T1 reduction row altered;
- D107 marked released;
- the D111 zero-compatibility changed;
- the D112 rotation statement removed.

## Rows 64/65 and D111, D112

83 words of D111 and of D112 reach T1 rows 64 and 65 (sector 182), whose canonical masters mix square roots. The reduction tables reduce onto stand-ins with sqrtC1, sqrtN1 and sqrtN2 replaced by 1, 2 and 3:

- the stand-ins are g′ = M (X, Y), with M = [[2, 3], [3, 2]];
- the canonical rows are g = T (X, Y), with T = [[sqrtN1, sqrtC1 sqrtN2], [sqrtN2, sqrtC1 sqrtN1]] from the published T1 basis, at principal roots.

Hence **Q = M T^-1**. A table coefficient on stand-in row r contributes K′_r Q_rm to canonical row m, with no root division. This is the same rule as for D0944 in the T1 package.

The verifier computes Q from the published roots and checks it against the producer's Q and both reviewers' Q (agreement 7 × 10⁻⁴¹, 8 × 10⁻⁴⁶ and 9 × 10⁻²⁶; the last Q was printed with 25 digits). Dropping the rotation changes ε⁰ (raw, μ = m_t) by +0.2096 relative for both graphs. The verifier recomputes this number and requires it to equal the rotation review's.

**Two independent checks** reproduce the rotation, both by Claude Opus 5.5, independent account:

1. `t1-rows-64-65-rotation-independent.json`, a separate rotation check (SHA-256 0e98f2e2f2755dc47d919bc5008789a1cecff5e046597c83b1515feeeeda7cbd). It uses its own rotation code, its own exact numerators and its own assembly. Its verdicts: structure PASS, Q AGREE with the T1 campaign's rotation bank to 4.7 × 10⁻³¹, branches CONSISTENT. Its D111 and D112 values agree with the producer's at ε⁰ to all printed digits.
2. The independent review of this release, criterion P6 rotation addendum. The stand-in rows equal M (X, Y) exactly at the chart (4/4 rationals). The review builds its own Q from the public definitions and does its own contraction: D111 (from its own numerators) and D112 both get 20/20 PASS.

**Stated limitations:**

- The rows-64/65 master values are defined at the chart by the transport endpoint rotation with principal roots. No master value for rows 64/65 independent of the repository transport was computed.
- The reduction onto the stand-ins is the T1 campaign's table, on the same footing as every row. The defining words of rows 64/65 are not table targets, so no table-level closure test was possible.

### Note (2026-12-11): the T1 basis against the published DE

Documentation only; no value in this package changes. It concerns D111 and D112, whose words reach rows 64/65.

- **The reduction-implied DE matches the published DE in full.** The T1 differential equation implied by the reduction equals the published DE of arXiv:2312.08131 in all 12,321 entries (111 × 111), rows/columns 64/65 included, at two ε values and two primes. This is shown by the pre-registered, independent follow-up anchor `t1-basis-published-de-anchor-rows-64-65.json` (SHA-256 121c6269…).
  - The first anchor, `t1-basis-published-de-anchor.json` (SHA-256 7df627b0…), had matched everything outside rows/columns 64/65 and reported 70 differing entries inside them.
  - Those 70 came from mixing the published canonical equation with the auxiliary one. The reduction tables were never at fault.
- **The master values in rows 64/65 are the transport's endpoint rotation with principal roots.** That rotation step was independently reproduced (`t1-rows-64-65-rotation-independent.json`, SHA-256 0e98f2e2…). The stand-in rotation described above is unchanged.
- **The transport reproduces the authors' 30-digit benchmarks** for all 111 T1 masters, orders ε⁰–ε⁴, at three published points. This comparison was independently reviewed (`external-validation-stage1-independent.json`, SHA-256 971e0690…).

## Numerators

The exact numerators come from the deedc58 exact-numerator tool (17 primes plus a stability and a verification prime). For these graphs the tool's default chart is the direct one, so the bank chart was forced. The change is one hunk in the example's `run` command, which calls the library's existing `prepare_jobs_in(.., Some(Chart::Bank))`; the library is unchanged.

The reviewer rebuilt the tool from an unmodified deedc58 archive with its own example. It reproduced the D111 and D117 numerators exactly: 524/524 and 272/272 words identical over 3 ε orders.

With the earlier fitted binary64 numerators, the bank chart had **119 (graph, word) incidences of 59 distinct words** without a table, in sectors 59, 61, 63, 155, 157, 159 and 191. **All 59 distinct words are exactly zero in the exact numerators.** They were fit noise, with maximum relative magnitude 2.2 × 10⁻¹². Every exact word is in the fitted support.

## Conventions

The conventions are those of [`../t1-family-born-values`](../t1-family-born-values/README.md) and are listed in [`fixtures/conventions.json`](fixtures/conventions.json):

- **Event.** The archived 500 GeV event with m_t = binary64(173.3) GeV and m_H = 125 GeV.
- **Quantity.** 2 Im S / [(16 pi^2)^2 m_t] in GeV⁻². Helicities and colours are summed with the native Born vector and the q q̄ colour Gram.
- **Scheme and gauge.** 't Hooft–Veltman, Feynman gauge.
- **Couplings.** Unit couplings and one light flavour.
- **Measures.** raw and exp(2γ_E ε).
- **Scales.** (μ²/m_t²)^{2ε}.
- **Roots.** Principal roots of `anc/roots.m`.

**Uncertainty: master error bound only.** The numerators are exact, so there is no fit-noise term. The raw bound is scale × Σ |C_r[o]| abs_error_r[n−o] / |root_r|. It is carried to μ² = 1 GeV² by exp(|L| ε), L = 2 ln(1 GeV²/m_t²), and then to the exp measure by exp(2γ_E ε). For exp at μ² = 1 GeV² that is exp((|L| + 2γ_E) ε), which is larger than exp(|L + 2γ_E| ε) and so conservative (review finding 7). The bound is rigorous given the bank's error model.

## Independent review

The independent review was by **Claude Opus 5.5, independent account**, with no shared context with the producer. The overall verdict is **PASS-WITH-FIXES**: release all six graphs with labels, and withhold D107–D110.

| Criterion | Verdict |
| --- | --- |
| P4 numerators | PASS: D111 and D117 reproduced exactly from an unmodified deedc58 archive with its own chart forcing; exact / binary64(173.3) agrees with the fitted numerators to 3 × 10⁻⁷ of each word's scale |
| P5 word coverage | PASS-WITH-FIXES: 750 distinct words, 0 uncovered, 0 term differences between providers; the "119 uncovered words" wording is fixed above |
| P6 values | PASS: its own exact-fraction contraction with public rows, roots and masters gives 120/120 PASS; worst 2.7 × 10⁻⁵ of the pre-registered tolerance |
| P7 penta-bubble membership | PASS: its own exhaustive search confirms D107–D110 are not T1, T2 or ZT2 members with physical denominators |

**Limits stated by the review:**

- Of D112, D118, D123 and D124, no table was re-derived from the reviewer's own exact run; only D111 and D117 were.
- P6 for D118, D123 and D124 used the producer's numerators. Wherever the reviewer recomputed them, they are exactly equal to its own.
- The reduction tables are the T1 campaign's (V4/V5) and were not re-derived by the review.
- The producer evaluated with the T1 campaign's contraction code. The review's P6 contraction and this verifier are separate implementations.

## Not released, and open

- **D107, D108, D109 and D110** (penta-bubble graphs) are open and not evaluated. Their stable ids are e5f45ebef02eda123878b2865f85a8e5, 5fc4953de640d93c3a63d5e6da35d5b3, e5b7ba44f2f025620a19cae1719f3aed and 78dbb31fe6c47400a8590f0c3b1b6547.
  - They are not members of T1, T2 or ZT2 with physical denominators.
  - They embed in the 11-line T1 propagator set only with an **auxiliary rho** as a denominator (rho9 for D107 and D110, rho10/rho11 for D108 and D109), which lies outside the published master sectors.
  - No request words exist in any published family. Closure needs the extended family T2 with rho7 → (k−p1)², or the dressed-gluon kernel route.
- **Archived 750 GeV and 1 TeV** are not evaluated. No public T1 masters or reduction tables exist at those points.
- **Not established for any graph here:** gauge invariance, and a public value of the same graph.

## Files

| File | Content |
| --- | --- |
| `fixtures/graphs/*.json.gz` | 6 per-graph fixtures: exact numerators, coefficients, masters, roots, values, labels (gzip, deterministic) |
| `fixtures/reduction-rows.json.gz` | 117 shipped words with their exact reduction rows; 547 words, 50 basis rows and the nonzero sectors referenced by hash |
| `fixtures/conventions.json` | event, normalisation, measures, scales, numerator and uncertainty rules, root formulas |
| `fixtures/release-table.json` | the six released graphs, D107–D110 open, word coverage |
| `verify.py` | offline verifier (standard library) |
| `provenance.json` | SHA-256 of every package file, the public inputs, the referenced T1 file and the non-public sources |

## Provenance

[`provenance.json`](provenance.json) pins by SHA-256:

- every package file, the three public inputs, and the referenced T1 reduction-rows file at f0f9d29;
- the producer record, the independent review record and the rotation review record;
- the producer's exact-numerator outputs and scripts, the deedc58 tool binary and its one-hunk change;
- the six reduction tables.

The non-public sources are named by role, not by location. The verifier checks the package and public pins; the others document the chain.
