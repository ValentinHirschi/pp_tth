# T1-family two-loop Born-interference values, per graph

This package publishes per-graph values of the bare two-loop × Born interference for **108 graphs** of the planar integral family T1 ([arXiv:2312.08131v2](https://arxiv.org/abs/2312.08131v2)) at the archived 500 GeV event. The values are given at ε⁻⁴…ε⁰, in the raw and exp measures, at μ = m_t and at μ² = 1 GeV². All values use the **exact** Born-projected numerators released at deedc58, divided by binary64(173.3).

Each graph ships:

- its exact numerators, word by word;
- its master-coefficient vector;
- the T1 master values and roots it uses;
- its values with uncertainties.

The exact reduction rows of every word used ship as well. A standard-library verifier works in exact Gaussian-rational arithmetic. It rebuilds every master coefficient from numerators × reduction rows and proves the exact zeros. It then recomputes every value, master bound, rounding bound and quoted uncertainty.

The uncertainty is the master bound plus an arithmetic rounding bound. It is rigorous given the bank's error model, and there is no fit-noise term. No value here has been checked against an independent public value of the same graph. No value is gauge invariant.

```bash
python3 -B -I benchmarks/t1-family-born-values/verify.py            # 19 checks and 31 negative controls, a few minutes
python3 -B -I benchmarks/t1-family-born-values/verify.py --output /path/outside/receipt.json
python3 -B -I benchmarks/t1-family-born-values/verify.py --graphs D0952,D0944,D0130   # quick partial run, exit code 2
```

Run it from a checkout or from a clean `git archive`. It needs Python 3.8+ and nothing else: no network, numpy, mpmath or Rust. It reads this directory and three public files of the repository, pinned in [`provenance.json`](provenance.json). Exit code 0 means every check passed and every negative control failed as required.

## What changed in this update

This update adds the five graphs that 6157e2b held for new reduction tables: **D0054, D0058, D0542** (gg n_l⁰) and **D0934, D0938** (gg n_l¹). The package now holds **108 graphs**, and no graph of the T1 family is withheld any more. Every released graph has an exact value and the 103 earlier fixtures are unchanged byte for byte.

- **Basis.** The producer's batch 3 lists the five only as withheld for rows 64/65. They are evaluated with three new tables from the parametric-IBP rules lane, which supply 23 rank-5 words in sectors 255, 127 and 223. Two independent checks have since cleared both points, and the release coordinator released the five on that basis:
  - **tables:** `t1-uncovered-words-23-independent.json` (SHA-256 f9a3711d…) checked rl-bank-S127, rl-bank-S223 and rl-bank-S255 against the reviewer's own Laporta reduction (see [The five graphs held for new tables](#the-five-graphs-held-for-new-tables));
  - **values:** the batch-3 rotation and assembly check `t1-rows-64-65-rotation-independent-batch3.json` (SHA-256 d9a677f7…) cleared all five, reading the numerators as data.
- **Values.** They come from the values file that the batch-3 record cites, `values-bank-exact-ff.json` (SHA-256 12174dc9…), with the record's uncertainty rule. The release steward's export, using the values code that the record cites and the three tables, reproduces that file's values exactly.
- **Reduction rows.** The original rows file and the batch-2 supplement are unchanged. A second supplement, [`fixtures/reduction-rows-ff5.json.gz`](fixtures/reduction-rows-ff5.json.gz), adds 244 words, with no new basis rows. 23 of these words come from the rules-lane tables and the rest from earlier tables.
- **New label:** D0542 carries "real eps^-4 pole".

## Earlier update (6157e2b): exact numerators, batches 2 and 3

That update superseded the fitted-numerator package of commit f0f9d29 (32 graphs).

- **Exact values replace the fitted ones for the 32 public graphs.** This is a **supersession, not an erratum**: each of the 640 fitted values (20 per graph) lies within its stated uncertainty of the exact value.
  - The largest ratio |fitted − exact| / fitted uncertainty is 0.99999, at ε⁻⁴ of D012–D015. There the exact value is 0, and the fitted noise value was inside only because the review addendum had raised that uncertainty to |value|.
  - The next largest is 1.3 × 10⁻³ (D098).
  - [`fixtures/supersession.json`](fixtures/supersession.json) lists all 640 entries: fitted value, fitted uncertainty, exact value, exact uncertainty and ratio, with the SHA-256 of each fitted fixture at f0f9d29.
- **71 graphs are added:**
  - 53 graphs frozen for the first time by the producer's batch-2 record;
  - D0837, which f0f9d29 withheld. It is now proven exactly zero in the stage-2 embedding.
  - the 10 graphs the producer withheld only for the rows-64/65 rotation. These are released after an independent rotation check (see [Rows 64/65](#rows-6465)).
  - the 7 graphs frozen by the producer's batch 3 after its exact-numerator rerun of the chart-independence check V3: D0948, D002, D006, D009, D010, D011 and D019 (see [V3](#v3-chart-independence)).
- **V3 passed (run level).** The batch-3 independent review reproduced V3 with its own numerators in both charts. The batch-2 label "V3 chart independence not yet passed" is replaced on every graph by "V3 passed (run level)" plus the graph's V3 reach group.
- **ε⁻⁴ of D012, D013, D014 and D015 is exactly 0.** Every coefficient C_r[o ≤ −4] vanishes in exact arithmetic. This replaces 7.49 × 10⁻²⁰ ± 7.490 × 10⁻²⁰ and the like, and the raised-uncertainty note of f0f9d29 is gone.
- **Six graphs are exactly zero:** D0130, D0131, D0609, D0612, D0837 and D0838 (see [Exact zeros](#exact-zeros-poles-and-zero-compatible-orders)).
- **Reduction rows.** The original rows file is unchanged byte for byte, because the n_l¹ light-triangle package references it by hash. The new rows are in a supplement:
  - the 251 words used by 28 newly frozen graphs (no new basis rows);
  - the 350 words and 33 basis rows of the 10 rotation-check graphs.

## Scope

| Cell (channel, n_l power) | T1 graphs (bank chart) | Released here | Graphs |
| --- | ---: | ---: | --- |
| gg, n_l⁰ | 39 | 39 | D0003, D0008, D0017, D0022, D0028, D0029, D0031, D0032, D0054, D0058, D0061, D0062, D0066, D0070, D0088, D0089, D0090, D0091, D0110, D0111, D0112, D0113, D0114, D0115, D0130, D0131, D0506, D0514, D0522, D0526, D0530, D0542, D0554, D0570, D0609, D0612, D0944, D0948, D0952 |
| gg, n_l¹ | 32 | 32 | D0120, D0121, D0122, D0123, D0124, D0125, D0126, D0127, D0367, D0371, D0385, D0386, D0388, D0389, D0391, D0392, D0393, D0394, D0395, D0396, D0837, D0838, D0909, D0914, D0923, D0928, D0934, D0938, D0941, D0942, D0946, D0950 |
| qq̄, n_l⁰ | 33 | 33 | D002, D006, D008, D009, D010, D011, D012, D013, D014, D015, D016, D017, D018, D019, D020, D021, D090, D093, D098, D102, D106, D110, D114, D144, D150, D158, D215, D226, D396, D410, D429, D446, D457 |
| qq̄, n_l¹ | 6 | 4 | D117, D118, D123, D124 |
| **Total** | **110** | **108** | |

Display names repeat across cells; the stable id in each graph file and in the release table is the key. D0391 and D0392 belong to gg n_l¹ (cell `gg-two_loop_born-1`). D117, D118, D123 and D124 are also released with exact numerators in [`benchmarks/qqbar-nl1-light-triangle`](../qqbar-nl1-light-triangle/README.md), and the values there are identical.

[`fixtures/release-table.json`](fixtures/release-table.json) lists, for each released graph:

- its stable id, cell, labels and decision;
- whether it was public before;
- its exact-zero status and ε⁻⁴ class;
- the orders compatible with zero;
- its ε⁰ value and uncertainty.

It also lists the 2 graphs not released here because they are released in another package (D111, D112).

## Labels

Every released graph carries:

- **"bare Feynman-gauge single graph (not gauge invariant)"**;
- **"V3 passed (run level)"**;
- one **V3 reach** label (see [V3](#v3-chart-independence)):
  - "V3 reach: chart-dependent masters fully cross-checked by V3" (group A, 11 graphs);
  - "V3 reach: no chart-dependent master rows; V3 cross-checks numerators and tables only" (group B, 56 graphs);
  - "V3 reach: chart-dependent master rows not exercised by V3; these masters rest on the published-DE anchor (121c6269) and the transport benchmarks" (group C, 26 graphs here; D111 and D112 of the group are released in the n_l¹ package);
  - for the 10 rows-64/65 graphs of batch 2: "V3 reach: not classified by the V3 review (never frozen by the producer's gate, only withheld for rows 64/65, since cleared); chart-dependent rows 64/65 rest on the rotation check (33e0ea85) and the published-DE anchor (121c6269)";
  - for the five graphs held for new tables: "V3 reach: not classified by the V3 review (never frozen by the producer's gate, only withheld for rows 64/65 and tables, since cleared); chart-dependent rows 64/65 rest on the rotation check (d9a677f7) and the published-DE anchor (121c6269)".

Further labels:

- **Batch-3 graphs** carry the batch-3 review's label: "V3 chart independence directly exercised (chart-sensitive master rows)" on D0948 and D019; "4 bank-chart embeddings, all give identical values (own numerators); master rows used (4, 29) have chart-independent values" on D002, D006, D009, D010 and D011.

- **"real eps^-4 pole"**: D0506, D0514, D0554, D0570, D396, D410, D446, D457, D429 and D0542. For these, |value| > uncertainty at ε⁻⁴. Every other graph's ε⁻⁴ is zero within the rounding bound, or exactly zero.
- **"exactly zero at this chart and point (all contracted coefficients vanish in exact arithmetic)"**: D0130, D0131, D0609, D0612, D0837 and D0838.
- **Embedding labels** on D0120 and D0122 (variant 2; all four embeddings give identical values) and on D0837 and D0838 (variant 2, the stage-2 membership embedding; the library default embedding has one word without a table). See [Embeddings](#embeddings).
- **Rows-64/65 rotation:**
  - D0944 carries "rows-64/65 rotated stand-ins; rotation independently checked (0e98f2e2)".
  - D0110, D0111, D0522, D0391, D0392, D016, D017, D106, D144 and D429 carry "rows-64/65 rotation independently reproduced with own assembly (33e0ea85); post-hoc parser fix in the check, disclosed; numerators, tables and master bank are shared inputs".
  - D0054, D0058, D0542, D0934 and D0938 carry "rows-64/65 rotation independently reproduced with own assembly (d9a677f7); producer's eps^0 values seen before the check's pre-registration, disclosed; numerators, tables and master bank are shared inputs".
- **The five graphs held for new tables** also carry:
  - "tables S127, S223, S255 from the parametric-IBP rules lane, independently checked against own Laporta";
  - "numerators read as data by the assembly check; independent numerator regeneration in progress".

Each graph file also keeps the deciding independent review's labels verbatim (account names replaced by roles) under `review.labels_verbatim`.

## Exact zeros, poles and zero-compatible orders

**Exactly zero graphs.** For D0130, D0131, D0609, D0612, D0837 and D0838, every Laurent coefficient C_r[o] (o ≤ 0) of Σ_w P_w K_w vanishes in exact rational arithmetic. Since the masters are independent, the graph is exactly 0 at this chart and point, and its values are given as 0 ± 0. The producer proved this with its exact-zero checker; the independent review reproduced it with its own numerators. The verifier repeats the proof from the shipped numerators and reduction rows. It also requires that no other released graph is exactly zero.

D0837 was withheld in f0f9d29 because the review's exact check was inconclusive in the repository's default embedding. That embedding has one word, [1,0,0,1,1,1,−3,1,0,0,0], with no table. In the stage-2 embedding (variant 2) every word has a table and the graph is exactly zero. The review got the same result in variants 2 and 3.

**ε⁻⁴.** Where every C_r[o ≤ −4] vanishes exactly, the shipped ε⁻⁴ value must lie within its uncertainty (it is a rounding-level number from the 60-digit evaluation). For D012–D015 it is given as exactly 0, and the verifier requires that.

**Zero-compatible orders.** An order is compatible with zero when |value| ≤ master bound + rounding bound (raw, μ = m_t). Each graph lists these orders (`label.orders_compatible_with_zero_mu=m_t`) and the verifier recomputes them. Typical cases:

- ε⁻³ is compatible with zero for 75 of the 97 nonzero graphs;
- ε⁻² also for 19 graphs.

## V3 chart independence

V3 compares each graph's values in the bank chart with an independent evaluation in a second ("direct") chart, at the protocol threshold of 10⁻¹⁰ relative per Laurent order. With fitted numerators it failed for seven graphs. The producer reran it with exact numerators (record `t1-family-grouped-values-stage2-batch3.json`, SHA-256 da504aa8…) and froze those seven graphs and D0944, D111 and D112.

The batch-3 review (`t1-family-grouped-values-stage2-batch3-independent.json`, SHA-256 1196b7c9…, Claude Opus 5.5, independent account) verdict is **PASS**:

- it rebuilt the numerators in both charts for every embedding, assembled them itself and took the direct-chart tables, basis and masters as data;
- all 7 graphs pass for every bank × direct embedding pair, the largest relative difference being 2.0 × 10⁻²⁸;
- its negative controls fail as required;
- all 10 frozen graphs agree with its own assembly, 20/20 entries each.

So V3 has **passed at run level**, and review finding F3 of batch 2 is lifted. What V3 reaches differs by graph. The review sorts the 95 frozen graphs into three groups by the master rows they use, and every released graph carries its group's label (lists in [`fixtures/release-table.json`](fixtures/release-table.json), `decisions.V3.reach_groups`):

| Group | Graphs | What V3 covers |
| --- | ---: | --- |
| A | 11: D0112, D0526, D0113, D0393, D0394, D018, D110, D117, D118, D0948, D019 | chart-dependent masters fully cross-checked |
| B | 56 | no chart-dependent master rows; V3 cross-checks numerators and tables only |
| C | 28: D0061, D0062, D0066, D0070, D0114, D0115, D020, D021, D0395, D0396, D0530, D0554, D0570, D0941, D0942, D0944, D0946, D0950, D0952, D111, D112, D114, D123, D124, D150, D158, D446, D457 | chart-dependent rows not exercised; they rest on the published-DE anchor (121c6269…) and the transport benchmarks |

The 10 rows-64/65 graphs of batch 2 are not in the review's groups; see [Rows 64/65](#rows-6465).

Caveats from the batch-3 review:

- **G1.** V3 is master-sensitive for only 2 of its 7 graphs: only D019 and D0948 test chart-dependent master values (11 rows: 9, 10, 14, 15, 22, 30, 31, 32, 33, 56, 67). This is exactly the protocol minimum of two graphs. D002, D006, D009, D010 and D011 use only rows 4 and 29, whose values do not depend on the chart, so for them V3 tests numerators and tables across charts.
- **G3.** Three direct-chart tables used by V3 have no V4 (fresh-prime) receipt. A wrong direct table would make V3 fail, not pass; this is a bookkeeping gap only.
- **G5.** The direct V3 values were produced from `values.before-extra-tables.py.txt` (the byte-exact copy of the batch-2 values code, 8cfa82dd…), as the V3 pre-registration pinned, not from the later working file `values.py`.
- **G6.** D009, D010 and D011 have 4 bank-chart embeddings each by the reviewer's enumeration; the producer used one. All give identical values.

**Graphs already public.** The batch-3 review confirms D0944 (own numerators, 20/20 entries within tolerance, worst 2.4 × 10⁻⁵ of it), D111 (2.5 × 10⁻⁵) and D112 (6.4 × 10⁻⁶). Their values are unchanged apart from the supersession of fitted by exact values; D111 and D112 stay in the n_l¹ light-triangle package.

## Rows 64/65

Sixteen released graphs reach T1 rows 64 and 65 (sector 182), whose canonical masters mix square roots. They are D0944; D0110, D0111, D0522, D0391, D0392, D016, D017, D106, D144 and D429; and D0054, D0058, D0542, D0934 and D0938. The reduction tables reduce onto stand-ins with sqrtC1, sqrtN1 and sqrtN2 replaced by 1, 2 and 3:

- stand-ins g′ = M (X, Y), M = [[2, 3], [3, 2]];
- canonical g = T (X, Y), T = [[sqrtN1, sqrtC1 sqrtN2], [sqrtN2, sqrtC1 sqrtN1]], with X = ε³/2 (1/z3 − 1/z2) and Y = ε³/2 (1/z2 + 1/z3)/q² from the published T1 basis, at principal roots.

Hence g′ = Q g with **Q = M T^-1**. A table coefficient K′_r on stand-in row r contributes K′_r Q_rm to canonical row m, with no root division on rows 64/65. The verifier computes Q from the 14 published roots at the event, applies it while rebuilding the coefficients, and checks it against:

- the producer's Q (6.9 × 10⁻⁴¹ relative);
- each independent reviewer's Q (better than 10⁻⁴⁵).

Negative controls that drop or transpose the rotation must fail.

**D0944** stays released (review finding F1: the producer's batch 2 withheld it although the rotation review `t1-rows-64-65-rotation-independent.json`, SHA-256 0e98f2e2…, had already cleared it). That review, by Claude Opus 5.5, independent account, with its own code:

- reproduced the rotation from the published T1 basis;
- agreed with the producer's Q to 4.7 × 10⁻³¹;
- passed the tables at a fresh prime;
- agreed on the exact-numerator values within 1.2 × 10⁻⁵ of the uncertainty.

Dropping the rotation changes ε⁰ (raw, μ = m_t) by +43.53 relative. The verifier recomputes this number from the exact numerators and gets the review's value.

**The ten graphs of batch 2** are released by the release coordinator after the separate check `t1-rows-64-65-rotation-independent-batch2.json` (SHA-256 33e0ea85…), also by Claude Opus 5.5, independent account:

- It pre-registered its plan. It then built its own Q = M T^-1 from its own parsers of the published basis and roots, its own assembly and its own zero-sector handling.
- All 10 graphs clear, with all 20 entries per graph agreeing. The largest deviation is 0.089 of the tolerance (D0522).
- Both negative controls (wrong sheet, swapped rows) fail for every graph.
- Its Q matches the producer's rotation bank to 4.9 × 10⁻³¹.

**G2 (batch-3 review).** These ten graphs were never formally frozen by the producer's gate. Batch 2 withheld them only for the rows-64/65 rotation, which this check has since cleared; the batch-3 record still lists them as not closed, which is out of date. They are released on that basis and were not part of the V3 groups. Their rows 64/65 rest on this rotation check (33e0ea85…) and the published-DE anchor (121c6269…), and the label says so.

Two caveats are part of the label:

- **Post-hoc parser fix, disclosed.** The check's first full assembly disagreed with the producer, for example D0110 S at ε⁰ (−17.0, 89.4) against (0.117, −0.310). The reviewer's parser of exact Gaussian-rational coefficients mis-split pure-imaginary strings. The parser was fixed, with the pre-fix copy kept and self-tests added, and all assemblies were rerun. The pre-registration, tolerances and comparison did not change. The producer's D0110 values had been seen during format inspection before the first run.
- **Shared inputs.** The check read the producer's exact numerators as data, so an error common to them would not be caught. The 48 reduction tables and the public master bank are shared too. The independence is in the assembly, the zero-sector handling and the rotation.

**The five graphs held for new tables** are released by the release coordinator after the third check `t1-rows-64-65-rotation-independent-batch3.json` (SHA-256 d9a677f7…), also by Claude Opus 5.5, independent account. It uses the method, tolerances and code of the batch-2 check, with the parser fix already in, and changes only the inputs:

- All 5 graphs clear, with all 20 entries per graph agreeing. The largest deviation is 0.086 of the tolerance (D0934).
- Both negative controls fail for every graph.
- Its Q matches the producer's rotation bank to 4.9 × 10⁻³¹.

The label carries two caveats:

- **Seen before pre-registration, disclosed.** The producer's ε⁰ raw (μ = m_t) values of the five graphs were printed while the reviewer was locating inputs, shortly before the pre-registration was written.
- **Shared inputs.** As in the batch-2 check, the numerators are read as data from the producer's raw exact outputs, and independent regeneration of them is in progress. The reduction tables (51, including the three rules-lane tables) and the master bank are shared. This check does not check the tables; the tables check below does.

Each of the 16 graph files names its check record, verdicts, reviewer Q and the reviewer's ε⁰ value, which the verifier compares with the released value.

**Limitation (from the D0944 rotation review).** The rows-64/65 master values are defined at the chart by the transport endpoint rotation with principal roots. No master value for rows 64/65 independent of the repository transport has been computed. The checks clear the rotation step only.

### Note (2026-12-11): the T1 basis against the published DE

Documentation only. It concerns the graphs whose words reach rows 64/65.

- **The reduction-implied DE matches the published DE in full.** The T1 differential equation implied by the reduction equals the published DE of arXiv:2312.08131 in all 12,321 entries (111 × 111), rows/columns 64/65 included, at two ε values and two primes. This is shown by the pre-registered, independent follow-up anchor `t1-basis-published-de-anchor-rows-64-65.json` (SHA-256 121c6269…).
  - The first anchor, `t1-basis-published-de-anchor.json` (SHA-256 7df627b0…), had matched everything outside rows/columns 64/65 and reported 70 differing entries inside them.
  - Those 70 came from mixing the published canonical equation with the auxiliary one. The reduction tables were never at fault.
- **The master values in rows 64/65 are the transport's endpoint rotation with principal roots.** That rotation step was independently reproduced (`t1-rows-64-65-rotation-independent.json`, SHA-256 0e98f2e2…). The stand-in rotation described above is unchanged.
- **The transport reproduces the authors' 30-digit benchmarks** for all 111 T1 masters, orders ε⁰–ε⁴, at three published points. This comparison was independently reviewed (`external-validation-stage1-independent.json`, SHA-256 971e0690…).

## Embeddings

Six graphs have four bank-chart embeddings in the 11-line T1 propagator set: D002, D006, D0120, D0122, D0837 and D0838. [`fixtures/embeddings.json`](fixtures/embeddings.json) gives, per variant:

- the producer's `native_in_t1` map and edge list;
- the T1 denominator powers;
- the number of exact words;
- how many nonzero words fall outside the fitted (stage-2) support.

The chosen variant is the one whose exact words lie inside that support: variant 1 for D002 and D006, variant 2 for the other four. D009, D010 and D011 also have four bank-chart embeddings each (batch-3 review, G6); the producer used one, and the reviewer found all four identical. Their graph files record this.

**All table-covered embeddings give identical values.** The independent review (criterion C6) found exact identity of the contracted coefficients. Two variants reproduce the fitted support in each graph. Variants 0 and 1 of D0837 and D0838 cannot be evaluated, because their word [1,0,0,1,1,1,−3,1,0,0,0] has no table. For D002 and D006 the batch-3 review again found all four embeddings identical, with its own numerators. Every other graph has one embedding.

## What one graph file holds

`fixtures/graphs/<graph>.json.gz` (schema `graph/v2`):

- `graph`: display name, stable id, cell, channel, n_l power, family T1, chart (bank chart of the e951f88 release bank), T1 denominator powers, embedding.
- `label`: the labels above, numerator source `exact`, uncertainty type, scope, gauge, no public value of this graph (V2), exact-zero status, ε⁻⁴ class, zero-compatible orders.
- `decision`, `review`: who released the graph and on what basis; the review's labels and basis verbatim.
- `numerators.words`: every exactly nonzero Born-projected request word. Each has its eleven T1 propagator exponents, the exact P at ε⁰, ε¹ and ε² as rationals `p/q` (real, imaginary), and its relative magnitude, which is informative only. P_w[j] is the deedc58 coefficient of ε^j divided by binary64(173.3). The SHA-256 of the producer's request file is given.
- `master_coefficients.raw|mu=m_t`: the producer's 60-digit coefficients C_r[o] with 40 significant digits. The value at order n is

  value_n = 2 Im S_n / [(16 pi^2)^2 m_t], S_n = Σ_r Σ_o C_r[o] g_r[n−o] / root_r,

  with g_r[k] the weight-k coefficient of canonical T1 master r (k = 0…4) and root_r its square root, or 1. The exp measure and μ² = 1 GeV² follow by exp(c ε), c = 2γ_E, 2 ln(1 GeV²/m_t²) or their sum.
- `word_level_abs_sum`: per row and order, Σ |P_w K_{w,r}|, and the word-level L1 per order (the input of the rounding bound).
- `root_of_row`, `roots`, `masters`: the root of each row and its value at the event; the weights 0…4 and absolute errors of every T1 row used, copied from the public bank [`benchmarks/oracle/native_planar/bank-archived.json.gz`](../oracle/native_planar/bank-archived.json.gz).
- `values_GeV-2`: the producer's values, verbatim. For each scale and measure they give the value, the uncertainty and its components `master_bound_*` and `rounding_bound_raw`.
- `source_record`: the producer's record by name and SHA-256.
  - For the 85 graphs batch 2 froze, the values are its `frozen_graphs` entries.
  - For the 7 batch-3 graphs and D0944, they are the batch-3 record's `frozen_graphs` entries; these equal the batch-2 values file.
  - For the 10 rotation-check graphs, the values come from the values file that the batch-2 record pins by hash. The record's own uncertainty rule is applied, and the verifier reproduces it.
  - For the five graphs held for new tables, the values come from the values file that the batch-3 record cites (`values-bank-exact-ff.json`, 12174dc9…), with the same rule.
- `rows_64_65_rotation` (16 graphs): the rotation definition, the producer's Q, the words through the stand-in rows, and the independent check.
- `tables_check` (the five graphs held for new tables): the tables check record, its verdict and the graph's 23 rules-lane words by table.

The verifier forms C_r[o] = Σ_w Σ_j P_w[j] [ε^{o−j}] K_{w,r}(ε), with K_{w,r} = R_{w,r}(ε) den_r(ε) ε^{−a_r} from the reduction rows. Symmetry rows 1000+ are folded onto their canonical row, and the stand-in rows 64/65 are rotated. The result must equal the shipped vector and word-level sums.

**Reduction rows.**

- [`fixtures/reduction-rows.json.gz`](fixtures/reduction-rows.json.gz) is unchanged from f0f9d29: 2148 words and 81 basis rows.
- [`fixtures/reduction-rows-batch2.json.gz`](fixtures/reduction-rows-batch2.json.gz) adds 601 words and 33 basis rows. It names the original file by SHA-256 and lists the 15 original words that the exact numerators no longer use (fitted-noise words). It is unchanged since 6157e2b.
- [`fixtures/reduction-rows-ff5.json.gz`](fixtures/reduction-rows-ff5.json.gz) adds the 244 words of the five graphs held for new tables, with no new basis rows. It names both files above by SHA-256 and the three rules-lane tables by their table SHA-256. The three files are disjoint.

Each word carries the completed reduction table it came from and its exact terms: a T1 row and a rational function of ε. The tables are exact over ℚ(ε) at the bank chart and come from the producer's grouped T1 reduction. Every table that supplies a released word passed a fresh-prime check-mode rerun (V4, per table), and words shared between tables are identical (V5). The exception is the three rules-lane tables of the five graphs, which are covered by their own independent check (see the next section). The independent review found the public tables identical to the producer's (2148/2148 words). This package does not recheck the tables.

## The five graphs held for new tables

D0054, D0058, D0542, D0934 and D0938 need 23 rank-5 words in sectors 255, 127 and 223, and no table of the producer's grouped reduction completes them. The tables rl-bank-S127, rl-bank-S223 and rl-bank-S255 come from a separate parametric-IBP rules lane. The independent check `t1-uncovered-words-23-independent.json` (SHA-256 f9a3711d…, by Claude Opus 5.5, independent account) cleared all three:

| Table | Words used by the five | Independent Laporta comparison | Further |
| --- | ---: | --- | --- |
| rl-bank-S127 | 9 | 1520 cells, 0 mismatches (two primes) | the lane's own Laporta table rederived, 380/380 identical |
| rl-bank-S223 | 9 | 1520 cells, 0 mismatches (two primes) | the lane's own Laporta table rederived, 380/380 identical |
| rl-bank-S255 | 5 | 2280 cells, 0 mismatches (two primes) | |

Each of the five graphs uses all 23 words: 9 from S127, 9 from S223 and 5 from S255. The three tables are byte-identical to those of the producer's batch 3. Every other word of the five comes from one of the 48 earlier tables, which the same reviewer's earlier independent IBP closure covered. The check also confirmed the producer's word counts.

Two caveats from the check are part of this release:

- **Partial independence.** The Laporta check **shares the family compiler** and the IBP equation generator with the rules lane. The elimination is independent (Laporta pivots with a reference elimination, not the lane's sector rules).
- **The 48 earlier tables have no stored per-table hashes** in the earlier closure record. Their modification times predate that closure, and their current hashes are listed in the check and pinned in [`provenance.json`](provenance.json).

The check covers neither the rows-64/65 rotation nor the graph assembly; the batch-3 rotation and assembly check does (see [Rows 64/65](#rows-6465)). Neither check regenerates the numerators. Both read the producer's exact numerators as data, and independent regeneration is in progress; the label says so.

**Values file.** The producer's run receipt for `values-bank-exact-ff.json` lists no environment override. Yet the file names the three rules-lane tables, which the cited values code adds only through its extra-tables setting. The release steward reran the cited values code (51ee1726…) with the three tables added through that setting, and every value of the five graphs agreed with the file exactly.

## Conventions

- **Event.** The archived 500 GeV gg/qq̄ → t t̄ H event of the e951f88 bank, with m_t = binary64(173.3) GeV = 3048725841497293/2⁴⁴ GeV and m_H = 125 GeV. The native coordinates (h, s, t13, t14, t23, t24) are exact rationals in units of m_t², taken from [`events.json`](../oracle/native_planar/events.json) key `archived`. The verifier rebuilds the T1 chart (v12, v23, v34, v45, v15, m_T², q²) from them exactly.
- **Quantity.** The bare Born interference of one graph is 2 Im S / [(16 pi^2)^2 m_t] in GeV⁻². S is the dimensionless complex Born-projected series.
  - Helicities (16) and colours are summed with the native Born vector and colour Gram matrix, with no initial-state average.
  - Couplings are unit (g_s = y_t = 1).
  - The scheme is 't Hooft–Veltman with numerators at ε⁰, ε¹ and ε², in Feynman gauge.
  - The polarisation vectors are the HEPKit/HELAS vectors of the native generator, with the opposite beam as reference. Values depend on that choice graph by graph.
- **Measures.** `raw`: dᴰk/(iπ^{D/2}) per loop, D = 4 − 2ε, no e^{εγ_E}. `exp`: the whole Laurent series times exp(2γ_E ε).
- **Scales.** `mu=m_t`: μ² = m_t² (integrals at m_t² = μ² = 1). `mu^2=1GeV^2`: the series times (μ²/m_t²)^{2ε} = exp(2ε ln(1 GeV²/m_t²)), one factor (μ²/m_t²)^ε per loop.
- **Roots.** The 14 roots of `anc/roots.m` of arXiv:2312.08131v2, transcribed to Python syntax in [`fixtures/conventions.json`](fixtures/conventions.json).
  - All are principal square roots, so a negative real radicand gives +i√(−x).
  - sqrtN1 is nested over sqrtR4, and sqrtN2 is an expression in sqrtC1 and sqrtN1.
  - The verifier checks the root of each row against the public T1 basis rows in [`reduction/sector247_common_native84/paper-tables.json`](../../reduction/sector247_common_native84/paper-tables.json).
- **Numerators.** The exact deedc58 numerators are in top-mass units. They are divided by binary64(173.3) exactly, and exactly zero words are dropped.

## Uncertainties

The quoted uncertainty is `float(master_bound) + rounding_bound`, printed with four significant digits; it is 0 for exactly zero graphs.

- **Master bound**: scale × Σ |C_r[o]| abs_error_r[n−o] / |root_r|. It is rigorous given the bank's error model.
  - It is carried to μ² = 1 GeV² by exp(|L| ε), L = 2 ln(1 GeV²/m_t²), and to the exp measure by exp(2γ_E ε). This is conservative.
- **Rounding bound**: 10⁻⁵⁵ × the word-level L1 per order. This bounds the arithmetic rounding of the producer's 60-digit evaluation.
  - It is carried to the other variants by n′_N = Σ_k |c_k| n_{N−k}, in binary64.
- **Size**: between 10⁻⁶¹ and 7 × 10⁻²⁶ GeV⁻² for the nonzero entries, far below the fit-noise ESTIMATE of the fitted package, which is gone.

The verifier recomputes:

- the master bounds from the shipped coefficients and the public bank;
- the word-level L1 from the shipped word sums;
- every quoted uncertainty, string for string.

## Independent reviews

The batch-3 review is described under [V3](#v3-chart-independence). Its per-graph release table marks D0948, D002, D006, D009, D010, D011, D019, D0944, D111 and D112 "release-with-label".

The batch-2 review was by **Claude Opus 5.5, independent account** (record `t1-family-grouped-values-stage2-batch2-independent.json`, SHA-256 70597f16…). It shared no context with the producer. Its verdict is **PASS-WITH-FINDINGS**: every value check passed, and the findings concern the record's text, provenance and freeze gate. Its per-graph release table marks all 85 frozen graphs "release with label".

| Item | Verdict |
| --- | --- |
| C1 inventory and gate | PASS with findings F1 (D0944 stays released) and F3 (V3 not yet passed; lifted by the batch-3 review). |
| C2 exact zeros | PASS: the 6 graphs have every C_r[o] exactly zero, from the reviewer's own numerators. |
| C3 values | PASS. Own exact numerators for 18 graphs are identical to the producer's, rational for rational. All 85 graphs, assembled by the reviewer from the producer's numerators: 20/20 entries each within tolerance, worst 3.7 × 10⁻⁵ of it. |
| C4 ε⁻⁴ and uncertainty model | PASS: D012–D015 ε⁻⁴ exactly 0; 9 pole graphs including D429; the reviewer's master bound agrees with the record's to 4.7 × 10⁻⁵ relative. |
| C5 public values | PASS, no erratum needed: 0 of the 620/640 compared public values outside their stated uncertainty. |
| C6 V4 and embeddings | PASS: every table supplying a word of a frozen graph passed V4; all table-covered embeddings give identical values. |

Findings:

- **F1**: D0944 stays released. D111 and D112 are eligible, and they are released with exact numerators in the n_l¹ light-triangle package.
- **F2**: code provenance (below).
- **F3**: V3 had not passed; lifted by the batch-3 review.
- **F4**: V2 is not available, and 23 words above τ in five graphs have no table.
- **F5**: embeddings.
- **F6**: the reviewer's deviations from its own pre-registration, which are listed in its record.

## Code provenance of the batch-2 record

Three of the producer's code files were **edited after the record**, so their working copies no longer match the record's hashes (review finding F2):

- the freeze rule (`freeze2.py`);
- the contraction and values code (`values.py`);
- the exact request converter (`exact_requests.py`).

The record's data and output files all match it. This package pins the producer's values, data and request files by the record's hashes. It does not present the current working files as the code that produced batch 2.

The producer keeps **byte-exact copies** of the record versions of the three files. Their SHA-256 values equal the record's:

- d944f9c8… (freeze rule);
- 8cfa82dd… (values);
- 2a2bc39e… (converter).

The release steward's export, which reproduces every released value of the producer exactly (103/103 graphs of that update, all 20 entries), ran with the record version of the values code. As stated under G5, the producer's direct-chart V3 values of batch 3 were also produced from `values.before-extra-tables.py.txt`. [`provenance.json`](provenance.json) lists, for every file of the record, its record hash, whether the working copy still matches, and the hash of the byte-exact copy.

## Not released, and why

- Every T1 graph of the four cells is now released here or in the n_l¹ package. D0054, D0058, D0542, D0934 and D0938, held in 6157e2b for new tables, are released in this update (see [The five graphs held for new tables](#the-five-graphs-held-for-new-tables)).
- **D111 and D112** (qq̄ n_l¹) are released with exact numerators in [`benchmarks/qqbar-nl1-light-triangle`](../qqbar-nl1-light-triangle/README.md). Batch 3 froze them with the same values, and the batch-3 review confirms them.
- **Not established for any graph:**
  - a public value of the same graph (V2);
  - gauge invariance (graphs are individual and Feynman gauge);
  - an independent derivation of the gauge and polarisation conventions (taken from the source statements);
  - a V3 test of chart-dependent master values beyond D019 and D0948 (G1).

## Files

| File | Content |
| --- | --- |
| `fixtures/graphs/*.json.gz` | 108 per-graph fixtures with exact numerators, coefficients, masters, roots, values and labels (gzip, deterministic) |
| `fixtures/reduction-rows.json.gz` | exact reduction rows of 2148 words, 81 basis rows, nonzero sectors (unchanged since f0f9d29) |
| `fixtures/reduction-rows-batch2.json.gz` | the 601 further words and 33 basis rows the exact numerators need |
| `fixtures/reduction-rows-ff5.json.gz` | the 244 words of the five graphs held for new tables (23 from the rules-lane tables) |
| `fixtures/supersession.json` | fitted (f0f9d29) against exact values of the 32 previously public graphs |
| `fixtures/embeddings.json` | the four embeddings of D002, D006, D0120, D0122, D0837, D0838 and the chosen variants; the single embedding of each of the five graphs held for new tables |
| `fixtures/conventions.json` | event, normalisation, measures, scales, uncertainty rule, root formulas |
| `fixtures/release-table.json` | released and not-released graphs with labels, decisions and reasons |
| `verify.py` | offline verifier (standard library) |
| `provenance.json` | SHA-256 of every package file, the public inputs and the non-public sources |

## Provenance

[`provenance.json`](provenance.json) pins by SHA-256:

- every package file and the three public repository inputs;
- the producer's batch-2 and batch-3 records, and the earlier fitted records they supersede;
- the batch-2 and batch-3 independent reviews, the earlier review and its addendum;
- the three rows-64/65 rotation checks and the tables check of the three rules-lane tables;
- the values file of the five graphs held for new tables, and the values code that the batch-3 record cites;
- the producer's batch-2 code and data files (record hash, and the byte-exact copy where the working file changed);
- every exact request file;
- the exact-numerator tool (deedc58 plus two example programs, with the regeneration command);
- the embedding files and the exact-zero check;
- every reduction table that supplies a word of a released graph;
- the arXiv ancillary `roots.m`.

The non-public sources are named by role, not by location. The verifier checks the package and public pins; the others document the chain.
