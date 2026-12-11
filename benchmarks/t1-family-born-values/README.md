# T1-family two-loop Born-interference values, per graph

This package publishes per-graph values of the bare two-loop × Born interference for **32 graphs** of the planar integral family T1 ([arXiv:2312.08131v2](https://arxiv.org/abs/2312.08131v2)) at the archived 500 GeV event. Each graph ships four things: its Born-projected request words, its master-coefficient vectors, the T1 master values it uses with the roots, and the values with uncertainties at ε⁻⁴…ε⁰, raw and exp measure, μ = m_t and μ² = 1 GeV². The exact reduction rows of every word used ship as well. A standard-library verifier rebuilds the master coefficients from words × reduction rows, then recomputes every value from the coefficients and masters.

The values come from the stage-2 grouped T1 reduction with **fitted** binary64 numerators. Their uncertainty adds a master bound and a numerator fit-noise **ESTIMATE**, so it is **not a bound**. No value here has been checked against an independent public value of the same graph. No value is gauge invariant.

```bash
python3 -B -I benchmarks/t1-family-born-values/verify.py            # 15 checks and 20 negative controls, about 50 s
python3 -B -I benchmarks/t1-family-born-values/verify.py --output /path/outside/receipt.json
```

Run it from a checkout or from a clean `git archive`. It needs Python 3.8+ and nothing else: no network, numpy, mpmath or Rust. It reads this directory and three public files of the repository, pinned in [`provenance.json`](provenance.json). Exit code 0 means every check passed and every negative control failed as required.

## Scope

| Cell (channel, n_l power) | T1 graphs (bank chart) | Released here | Graphs |
| --- | ---: | ---: | --- |
| gg, n_l⁰ | 39 | 11 | D0061, D0066, D0070, D0130, D0131, D0554, D0570, D0609, D0612, D0944, D0952 |
| gg, n_l¹ | 32 | 5 | D0838, D0941, D0942, D0946, D0950 |
| qq̄, n_l⁰ | 33 | 16 | D008, D012, D013, D014, D015, D021, D098, D102, D150, D158, D215, D226, D396, D410, D446, D457 |
| qq̄, n_l¹ | 6 | 0 | — |
| **Total** | **110** | **32** | |

The producer froze 33 graphs: 26 in its final record and 7 more in a batch record (D0066, D0070, D0570, D0946, D0950, D158, D457). The independent review and its addendum mark all 33 except D0944 "release with label". **D0944** is released after the independent rotation check (see [Rows 64/65 and D0944](#rows-6465-and-d0944)); its release-table row says "released after independent rotation check (t1-rows-64-65-rotation-independent)" and names the release coordinator. One graph is withheld: **D0837**, by the release coordinator (see below). [`fixtures/release-table.json`](fixtures/release-table.json) lists all 33 with status, reason, the review row and, for released graphs, the value at ε⁰ and any notes.

**Compatible with zero.** Five released graphs have |value| ≤ uncertainty at every order from ε⁻³ to ε⁰: **D0130, D0131, D0609, D0612 and D0838**. Their label says so (`label.zero_compatible`), and their quoted numbers are numerator-fit noise around zero. The verifier recomputes the rule for every released graph and requires exactly these five. D0837 would also pass the rule, but it is withheld because the label is not established.

**ε⁻⁴ of D012, D013, D014 and D015.** For these four qq̄ graphs the exact ε⁻⁴ coefficient is 0 (review addendum). The fitted values are 3 × 10⁻²⁰ to 3 × 10⁻¹⁹ GeV⁻², which is fit noise, but the stated uncertainty was 2 × 10⁷ to 1 × 10⁸ times smaller. This package applies the review's minimal fix. At ε⁻⁴, for raw and exp at both scales, the uncertainty is max(stated, |value|), rounded up to four significant digits. No value is changed. Each graph file records the stated and released numbers under `uncertainty_adjustments`. The release table notes "eps^-4 uncertainty raised per review addendum finding 1". The verifier checks that the stated number follows the uncertainty rule and that the released one is the maximum.

## What one graph file holds

`fixtures/graphs/<graph>.json.gz`:

- `graph`: display name, stable id, cell, channel, n_l power, family T1 and the chart (the bank chart of the e951f88 release bank).
- `label`: numerator source (`fitted`), uncertainty type (master bound + fit-noise ESTIMATE, not a bound), `zero_compatible` with its rule and its value in all four variants, "bare individual Feynman-gauge graph; not gauge invariant", no public value of this graph (V2), and the review's label verbatim.
- `master_coefficients.by_variant`: for each of `raw|mu=m_t`, `exp|mu=m_t`, `raw|mu^2=1GeV^2` and `exp|mu^2=1GeV^2`, the complex Laurent coefficients C_r[o] per T1 row r and ε order o, with 40 significant digits. The value at order n is

  value_n = 2 Im S_n / [(16 pi^2)^2 m_t], S_n = Σ_r Σ_o C_r[o] g_r[n−o] / root_r,

  with g_r[k] the weight-k coefficient of canonical T1 master r (k = 0…4) and root_r its square root, or 1. `raw|mu=m_t` is the primary vector. Each other vector is the primary series times exp(c ε), with c = 2γ_E, 2 ln(1 GeV²/m_t²), or their sum.
- `word_level_abs_sum`: per row and order, Σ |P_w K_{w,r}| over request words and table terms. This is the input of the fit-noise ESTIMATE.
- `request_words`: the graph's Born-projected request words above 10⁻¹³ at the bank chart. Each has its eleven propagator exponents, the fitted P at ε⁰, ε¹ and ε² (binary64 complex), and its relative magnitude. Words in zero sectors contribute nothing. The verifier forms C_r[o] = Σ_w Σ_j P_w[j] [ε^{o−j}] K_{w,r}(ε) with K_{w,r} = R_{w,r}(ε) den_r(ε) ε^{−a_r} from [`fixtures/reduction-rows.json.gz`](fixtures/reduction-rows.json.gz). Symmetry rows 1000+ are folded onto their canonical row, the stand-in rows 64/65 are rotated (below), and the result must equal the shipped primary vector and word-level sums.
- `root_of_row`, `roots`: the root of each row used and its value at the event.
- `masters`: the weights 0…4 and absolute errors of every T1 row used, copied from the public bank [`benchmarks/oracle/native_planar/bank-archived.json.gz`](../oracle/native_planar/bank-archived.json.gz). That bank transports the published 2024 AMFlow s0 boundary natively via s1 and checks it with the s4 route; see its [README](../oracle/native_planar/README.md).
- `values_GeV-2`: the producer's values, verbatim. For each scale and measure they give the value, the uncertainty and its two components, `master_bound_*` and `fit_noise_ESTIMATE_*`. The only exception is the ε⁻⁴ uncertainty of D012–D015 above, which is listed in `uncertainty_adjustments`.
- `source_record`: the producer record the values come from, by name and SHA-256.
- `rows_64_65_rotation` (D0944 only): the rotation definition, the producer's Q, the independent reviewer's Q, and the pinned review record with its verdicts and stated limitation.

[`fixtures/conventions.json`](fixtures/conventions.json) holds the shared conventions and the 14 root formulas. [`fixtures/reduction-rows.json.gz`](fixtures/reduction-rows.json.gz) holds, for each of the 2148 words the released graphs use, the completed reduction table it came from and its exact terms. Each term is a T1 row with a rational function of ε. The file also holds the normalisation (ε power, denominator, symmetry identification) of the 81 basis rows those terms reach, and the 125 nonzero sectors. These tables are exact over ℚ(ε) at the bank chart and come from the producer's grouped T1 reduction. Each word's table passed a fresh-prime check-mode rerun (V4), and words shared between tables are identical (V5). This package does not recheck them.

## Conventions

- **Event.** The archived 500 GeV gg/qq̄ → t t̄ H event of the e951f88 bank, with m_t = binary64(173.3) GeV = 3048725841497293/2⁴⁴ GeV and m_H = 125 GeV. The native coordinates (h, s, t13, t14, t23, t24) are exact rationals in units of m_t². They are taken from [`events.json`](../oracle/native_planar/events.json) key `archived`. The verifier rebuilds the T1 chart (v12, v23, v34, v45, v15, m_T², q²) from them exactly. It also checks s/h = 16 and h = (125/m_t)² to binary64 rounding.
- **Quantity.** The bare Born interference of one graph is 2 Im S / [(16 pi^2)^2 m_t] in GeV⁻². S is the dimensionless complex Born-projected series. Helicities (16) and colours are summed with the native Born vector and colour Gram matrix, with no initial-state average. Couplings are unit (g_s = y_t = 1). The scheme is 't Hooft–Veltman with numerators at ε⁰, ε¹ and ε², in Feynman gauge. The polarisation vectors are the HEPKit/HELAS vectors of the native generator, with the opposite beam as reference. Values depend on that choice graph by graph.
- **Measures.** `raw`: dᴰk/(iπ^{D/2}) per loop, D = 4 − 2ε, no e^{εγ_E}. `exp`: the whole Laurent series times exp(2γ_E ε).
- **Scales.** `mu=m_t`: μ² = m_t² (integrals at m_t² = μ² = 1). `mu^2=1GeV^2`: the series times (μ²/m_t²)^{2ε} = exp(2ε ln(1 GeV²/m_t²)), one factor (μ²/m_t²)^ε per loop.
- **Roots.** The 14 roots of `anc/roots.m` of arXiv:2312.08131v2, transcribed to Python syntax in `conventions.json`. All are principal square roots, so a negative real radicand gives +i√(−x). sqrtN1 is nested over sqrtR4, and sqrtN2 is an expression in sqrtC1 and sqrtN1. The verifier checks the root of each row against the public T1 basis rows in [`reduction/sector247_common_native84/paper-tables.json`](../../reduction/sector247_common_native84/paper-tables.json).
- **Numerators.** The fitted request coefficients are in units with m_t = 1. The exact numerators released at deedc58 equal 173.3 × these coefficients and must be divided by binary64(173.3) before use here. They are **not** used in this package.

## Rows 64/65 and D0944

D0944 (gg, n_l⁰, stable id 1653c4133c2130415bceb71ad2a70800) is the only released graph whose words reach T1 rows 64 and 65 (sector 182), whose canonical masters mix square roots. The reduction tables reduce onto stand-ins with sqrtC1, sqrtN1 and sqrtN2 replaced by 1, 2 and 3:

- stand-ins g′ = M (X, Y), M = [[2, 3], [3, 2]];
- canonical g = T (X, Y), T = [[sqrtN1, sqrtC1 sqrtN2], [sqrtN2, sqrtC1 sqrtN1]], with X = ε³/2 (1/z3 − 1/z2) and Y = ε³/2 (1/z2 + 1/z3)/q² from the published T1 basis, at principal roots.

Hence g′ = Q g with **Q = M T^-1**. A table coefficient K′_r on stand-in row r contributes K′_r Q_rm to canonical row m, with no root division on rows 64/65. The verifier computes Q from the 14 published roots at the event, applies it while rebuilding the coefficients from words × reduction rows, and checks it against the producer's Q and the independent reviewer's Q (agreement better than 10⁻³⁵ relative).

**Independent rotation check.** D0944 was withheld from the first release because the review had not reproduced this rotation. It is released after a separate independent check, the record `t1-rows-64-65-rotation-independent.json` (SHA-256 0e98f2e2f2755dc47d919bc5008789a1cecff5e046597c83b1515feeeeda7cbd), also by Claude Opus 5.5, independent account, with its own code; the producer's rotation code was not run. Its verdicts:

- structure PASS: the rotation follows exactly from the published T1 basis;
- the reviewer's Q agrees with the producer's rotation bank to 4.7 × 10⁻³¹;
- the reduction tables pass at a fresh prime with 0 mismatches;
- D0944 values AGREE with the producer in all 80 entries: from the fitted numerators within 9.6 × 10⁻²² of the uncertainty, and from the exact numerators within 1.2 × 10⁻⁵ of it.

Dropping the rotation (stand-in coefficients left on rows 64/65) changes ε⁰ (raw, μ = m_t) by +43.53 relative, a factor of about 44. The verifier recomputes this number and requires it to equal the record's, and one negative control drops the rotation and must fail. (The first package quoted 62×, from control n6 of the first review record; the number above is the rotation review's, and it is the one the verifier reproduces.)

**Limitation, stated by the review.** The rows-64/65 master values are defined at the chart by the transport endpoint rotation with principal roots. The reviewer re-implemented that formula and got the same roots, and the s0 and s4 master routes agree, but no master value for rows 64/65 independent of the repository transport was computed. The review clears the rotation step only. The release decision is the release coordinator's.

### Note (2026-12-11): the T1 basis against the published DE

Documentation only; no value in this package changes. It concerns D0944, whose words reach rows 64/65.

- **The reduction-implied DE matches the published DE in full.** The T1 differential equation implied by the reduction equals the published DE of arXiv:2312.08131 in all 12,321 entries (111 × 111), rows/columns 64/65 included, at two ε values and two primes. This is shown by the pre-registered, independent follow-up anchor `t1-basis-published-de-anchor-rows-64-65.json` (SHA-256 121c6269…).
  - The first anchor, `t1-basis-published-de-anchor.json` (SHA-256 7df627b0…), had matched everything outside rows/columns 64/65 and reported 70 differing entries inside them.
  - Those 70 came from mixing the published canonical equation with the auxiliary one. The reduction tables were never at fault.
- **The master values in rows 64/65 are the transport's endpoint rotation with principal roots.** That rotation step was independently reproduced (`t1-rows-64-65-rotation-independent.json`, SHA-256 0e98f2e2…). The stand-in rotation described above is unchanged.
- **The transport reproduces the authors' 30-digit benchmarks** for all 111 T1 masters, orders ε⁰–ε⁴, at three published points. This comparison was independently reviewed (`external-validation-stage1-independent.json`, SHA-256 971e0690…).

## Uncertainties and what is estimated

The quoted uncertainty is `float(master_bound) + fit_noise`, printed with four significant digits. The exception is the ε⁻⁴ entries of D012–D015, which are raised to |value| (see Scope).

- **Master bound**: scale × Σ |C_r[o]| abs_error_r[n−o] / |root_r|. It is rigorous given the bank's error model. It is tiny: 5 × 10⁻⁴⁷ to 2 × 10⁻²⁶ GeV⁻² across all released entries.
- **Fit-noise ESTIMATE**: 10⁻¹⁰ × the word-level L1 sum, with three significant digits. It is carried to the exp measure and to μ² = 1 GeV² by n′_N = Σ_k |c_k| n_{N−k}. It estimates the noise of the binary64 numerator fit. **It is not a bound.** It dominates almost every uncertainty here. At ε⁰ it reaches 1–6 % for D0952, D0950, D0942, D0946, D0941 and D0061. The review recomputed seven released graphs from the exact numerators. The fitted values agree within this uncertainty in all 80 entries per graph, with the worst difference at 4.8 × 10⁻⁴ of the uncertainty. On six non-released graphs the difference was at most 1.2 × 10⁻³ of the estimate. The estimate is therefore conservative where tested, but it is not a proof for the other graphs.

## Independent review

The independent review was by **Claude Opus 5.5, independent account**. It shared no context with the producer. It has a first record and an addendum. Its verdicts:

| Item | Verdict |
| --- | --- |
| T1 independent values | **MET** (addendum). Seven frozen graphs were recomputed from the exact numerators released at deedc58, divided by binary64(173.3), with masters from both the s0 bank and the independent s4 route. They are D0061, D0066, D0070, D0952 (gg n_l⁰), D0942 (gg n_l¹), D021 and D457 (qq̄ n_l⁰). All 80 entries per graph agree with the fitted values within the stated uncertainty, the worst at 4.8 × 10⁻⁴ of it. D012–D015 agree except at ε⁻⁴ (see Scope). D0837 is inconclusive. Of the 33 frozen graphs, the review's own assembly reproduces 32 from the producer's numerators. The reduction tables of nine graphs were compared at a fresh prime: 38136 entries, 0 mismatches. |
| T2 freeze rule | PASS with fixes. The freeze gate is a post-hoc conjunction of pre-registered checks, stricter on completeness. V4 is counted per word, not per table; V5 identity justifies that deviation. The addendum confirms the batch freeze. |
| T3 conventions | PASS. It reproduces the released sector-220 benchmark to 1.2 × 10⁻¹⁶ and the published scale rule on a released benchmark. |
| T4 V3 failure | PASS. The seven chart-compared graphs are correctly kept out. |
| T6 public package | FAIL before this package. This package is the fix: per-graph inputs by hash, an offline verifier and labels. |

No released value uses the exact numerators. The released values are the producer's fitted values, with the labels above.

## Not released, and why

- **D0837** (gg, n_l¹) is withheld by the release coordinator. The review's exact-numerator check of this graph is inconclusive. The repository's embedding of the graph differs from the stage-2 one. One exact word in a nonzero sector, [1,0,0,1,1,1,−3,1,0,0,0], has no producer table and is nonzero in the independent reduction. So the "compatible with zero" label is not established. It should be closed in the stage-2 embedding, for example by an exact re-assembly.
- **77 further graphs** are not closed (producer batch record):
  - 64 are INCOMPLETE. Request words below τ = 10⁻⁸ have no completed table; 58 of them also wait for a V4 fresh-prime rerun.
  - 7 failed V3 chart independence at the protocol threshold of 10⁻¹⁰ relative: qq̄ D002, D006, D009, D010, D011, D019 and gg D0948. The differences are attributed to fitted-numerator noise, but that is not shown.
  - 5 are not evaluated (D0054, D0058, D0542, D0934, D0938). They need rank-5 words in sectors 255, 127 and 223; the rank-5 top sector did not fit in 160 GB.
  - 1 waits for a V4 rerun (D144).
- **Not established for any graph:**
  - a public value of the same graph (V2);
  - gauge invariance (graphs are individual and Feynman gauge);
  - an independent derivation of the gauge and polarisation conventions (taken from the source statements);
  - a bound on the fit noise.

## Exact numerators (pending)

The exact Born-projected numerators are public since deedc58. The review recommends re-evaluating these graphs with them, divided by binary64(173.3). That would remove the fit-noise words and the ESTIMATE, leaving the master bound. A producer batch with exact numerators is expected and will come as a separate update. This package is built so that such values replace the fitted ones per graph. The label then switches to `exact` and the uncertainty to the master bound. The verifier code does not change.

## Files

| File | Content |
| --- | --- |
| `fixtures/graphs/*.json.gz` | 32 per-graph fixtures with request words, coefficients, masters, roots, values and labels (gzip, deterministic) |
| `fixtures/reduction-rows.json.gz` | exact reduction rows of the 2148 words used, basis-row normalisation, nonzero sectors |
| `fixtures/conventions.json` | event, normalisation, measures, scales, uncertainty rule, root formulas |
| `fixtures/release-table.json` | released and withheld graphs with reasons, notes and review rows |
| `verify.py` | offline verifier (standard library) |
| `provenance.json` | SHA-256 of every package file, the public inputs and the non-public sources |

## Provenance

[`provenance.json`](provenance.json) pins by SHA-256:

- every package file and the three public repository inputs;
- the producer's value records (final and batch 1), the independent review record and its addendum, the independent rows-64/65 rotation review record, and the exact-numerator release receipt;
- the producer's code and intermediate files, every reduction table that supplies a word of a released graph, and every released graph's request file;
- the arXiv ancillary `roots.m`.

The non-public sources are named by role, not by location. The verifier checks the package and public pins; the others document the chain.
