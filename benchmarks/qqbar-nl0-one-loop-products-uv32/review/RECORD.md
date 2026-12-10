# Review record

**Reviewers.** Both reviews are by Claude Opus 5.5, fresh context, separate account, single-model review acting as release gate. They are two separate review runs: the first reviewed the producer's first table, the second reviewed the correction.

**Records.** Both are byte-identical copies of the private originals. The only sanitising was for privacy, and none was needed: a privacy scan of both found no account name, user name, e-mail, host name, absolute path, token or licence value.

| file | original sha256 | written (UTC) | reviewed | verdict |
|---|---|---|---|---|
| [`stage1-independent-review.json`](stage1-independent-review.json) | `2970c3a595fb32e5019687e861d80ed1458103c7d57b307373ff4b489bca1dde` | 2026-12-10 09:54 | the producer's first handoff (sha256 `81b7af5608512c220998b0e729ddcda60c2f669161e3f43f08c108a4caf15e4d`), 70 two-route graphs | "release after listed fixes" |
| [`fix32-independent-review.json`](fix32-independent-review.json) | `def12bc1e2904c7744a1a8075e94f93aa135e231162c2441aedbdcc22359e783` | 2026-12-10 10:45 | the producer's correction handoff (sha256 `f9c40b429030df996a8d2082cdb174aacabe7ce7d73797a6b07698455565692d`), the 32 graphs | "release" |

The first record released 38 graphs and the poles of D462 and D463, which are now in `benchmarks/qqbar-nl0-one-loop-products38`. It withheld these 32 graphs under its conditions R1 and R2. The sibling package's `review/RECORD.md` restates that record's unmet and unchecked items in full. Only the items that concern these 32 graphs are repeated here.

## How the conditions are met

| id | from | condition | here |
|---|---|---|---|
| R1 | first review | set the leading order from the series, lead = lead(F_X) + lead(M), with lead(M) = −1 for the 8 UV-divergent words; recompute and republish the 32 graphs. Tick-off: exp = exp(2γ_E ε) × raw over the full series; leads ε⁻³ (Vq1-A) and ε⁻² (others); D076, D159, D302, D477, D503 match the blind predictions to ≤ 1e-9 | done by the producer (`producer/products.py`); confirmed by the second review (checks 3, 4 and its consistency check, 1.44e-10). Here, `leading_pole_and_exp` and `reviewer_values` check all three on the stored data |
| R2 | first review | a producer check that does not share the order window with the values; it must fail on the first table and pass after R1 | `producer/leadcheck.py`: fails on the first table for exactly the 32 and passes 56/56 on the corrected one (confirmed by the second review, check 5). Here, `leading_pole_and_exp` is that check and its mutation `dropped_leading_pole` fails as required |
| R3 | first review | text corrections (D462/D463 orders; libraries) | done in the sibling package; its order list is completed here under N1 |
| R4, R5 | first review | D462/D463 ε⁰; route B central for the 1 TeV soft boxes | concern the sibling package, not these 32 graphs |
| N1 | second review, non-blocking | route B for D462/D463 is present at ε⁻³, ε⁻², ε⁻¹ | README item 6; check `route_B_orders_D462_D463` |
| N2 | second review, non-blocking | a note that the reviewer's independent check of `tH-n~ntb` at ε¹/ε² is at the 2e-6/5e-5 level and that its ε² rests on native plus ε circle | README item 5 |
| N3 | second review, optional | run leadcheck, or an equivalent, on the chains too | README item 7; check `chains_leadcheck`: 16/16 pass |

## Disclosures of the second review: what it did not meet or did not check

Everything in the record's `checks_failed_or_unmet_first` and `not_checked`, restated.

### Failed, unmet or partly met

1. **Independent precision for the word `tH-n~ntb` (D037, D107, D152, D251): PARTIAL.** The reviewer calls this a limitation of its own route, not a producer defect.
   - The reviewer's word agrees with the producer's routes A and B to 1.5e-12 (ε⁻¹), 5.3e-8 (ε⁰), 2.3e-6 (ε¹) and 5.2e-5 (ε²).
   - Its engine scatters by 1e-6 (ε¹) to 5e-5 (ε²) of the word maximum over grid size (K 240 … 720), contour parameter (λ 2 … 32) and the order of Feynman parameters, and the scatter does not shrink with K.
   - At graph level the four graphs are confirmed independently to about 1.2e-6 (D037, D107, D152) and 2.3e-5 (D251, at ε⁰), and exactly in leading order, colour and sign.
   - The 1e-9 release uncertainty rests on the producer's two routes: native, and the first-principles ε circle. The producer's internal figures are native vs ε circle (N720) ≤ 2e-10 from ε⁻¹ to ε², circle N720 vs N480 ≤ 6.2e-10, and native = public word to 1e-14 through ε¹. The first reviewer's and COLLIER's word checks through ε⁰ also support it.
2. **Independence of the reviewer's second route: NOTE.** Route P (F/Π_q × the public Bq × T1 graph) is not independent of producer route A for the words: the public word equals the producer's native M1 to 1e-14 through ε¹. Independence rests on the reviewer's own words (route M). Route M agrees with route A to ≤ 1.7e-9 at ε² for 7 words and to 5e-5 for `tH-n~ntb`.
3. **Corruption controls, factor finite-part error for the `tH-n~ntb` graphs: UNMET for 4 graphs.**
   - The controls were run on one graph per factor class: D078, D177, D159 and D489, all 8 blocks, not on all 32.
   - On those four, a 1e-6 relative factor finite-part error is detected at 160 to 2100 times the threshold.
   - It would not be detected on D037, D107, D152 and D251, where the reviewer's threshold is 1.5e-5 to 5.9e-4.
   - Here, `factor_series` checks every stored factor coefficient against its closed form to 1e-13, so such an error is caught for every graph (mutation `factor_finite_part_1e-6`).
4. **Colour signs of the f-containing graphs from the records: PARTIAL.**
   - Magnitudes, T orderings, word and light-factor identification match the graph records for all 32.
   - The sign is fixed from the record only for the 6 f-free graphs (D470, D477, D489, D503, D515, D523), with an exact match.
   - For the 26 graphs with f^abc, the sign depends on the vertex orientation convention. It is fixed at value level: the reviewer's comparison C1 passes at every order, so a sign flip would have failed with r = 2.
5. **Scope of leadcheck: PASS with limitations.**
   - `leadcheck.py` does not read the order window of `products.py`, but it re-implements the same lead rule (1e-10 of the largest coefficient at orders ≤ 1) and uses the same factor code (`chains.py`) and the same route-A word inputs.
   - It does not cover the 16 chain graphs. The equivalent check is run here, 16/16 pass.
   - Route-B values are checked only for their leading order and the exp identity, not against a rebuilt series. Here, `recompute` rebuilds route B from the stored ε-circle words to ≤ 4.0e-16.
6. **Text correction R3(a): NIT.** The text said route B is present "at eps^-2 and eps^-1" for D462/D463; it is present at ε⁻³, ε⁻² and ε⁻¹ in all 4 blocks. The conclusion is correct: two routes through ε⁻¹, and ε⁰ single-route. Corrected here (N1).
7. **The reviewer's own deviations and mistakes** (all before unblinding):
   - **Error estimate.** CRITERIA.md said the word error is the spread over grid variations (K, λ, parameter order). The "gluon parameter first" order does not converge for the vertex-type words (1e-4 … 5e-2 at K360, 500 GeV; the first reviewer saw the same), and λ = 2 converges more slowly in K. The error was therefore fixed as the K convergence, max |W(K480, λ8) − W(K240 | K360, λ8)|, plus |mine − public| for word orders ≤ 1. The λ = 2 and parameter-order runs are reported as diagnostics only.
   - **Error estimate for `tH-n~ntb`.** For this word the K sequence at λ = 8 looks converged (2e-9 at ε²), but the value is 2–4e-6 (max-normalised) off the public word at ε¹ and depends on λ and on the parameter order. For this word only, the error was taken as the maximum deviation of the central run from all 11 runs, plus |mine − public| for ε⁻¹ … ε¹. Its ε² is known to the reviewer only to about 5e-5 of the word maximum.
   - **A leading-order mistake.** The reviewer's own leading-order routine took round-off coefficients (1e-50) of the Cauchy factor series as the leading order. It was fixed with a 1e-20 relative threshold before any comparison.
   - **An import-order mistake.** The corruption script imported the first reviewer's module of the same name, which failed at its first file open (nothing was read or written). The import order was fixed.

### Not checked by the second review

- ε¹ and ε² of the word `tH-n~ntb` beyond 2e-6 / 5e-5 by its own route;
- the 24 non-UV graphs of the producer table and the 16 chains, beyond the leadcheck synthetic tables (the chains are checked here, item N3);
- D462/D463 ε⁰ (R4) and the producer's soft-box second route;
- the producer's pole comparison against COLLIER beyond its presence (here, `poles_vs_collier` checks the poles of the 32 against the public COLLIER words, ≤ 1.13e-12);
- corruption controls on graphs other than D078, D177, D159, D489;
- any library run or build; provenance of the public inputs (taken as hashed by the first reviewer);
- the 36 graphs not reached.

### What the second review passed

In short (the record has the numbers):
- its own values for all 32 graphs × 8 blocks, from the leading pole through ε⁰, against both producer routes: 1664/1664 within its frozen criteria;
- leading orders read from the stored series;
- the measure identity over the full series (≤ 2.2e-16);
- leadcheck, including synthetic dropped-pole tables;
- the scope of the code change: raw values at the first table's orders bitwise equal, and all 6,008 producer files of the first reviewer's start list unchanged;
- colour magnitudes and assignments;
- the 8 words at ε²;
- consistency with the first reviewer's blind predictions (≤ 1.44e-10).

## The first review's items about these 32 graphs

- **Blind values of D076, D159, D302, D477 and D503 (exp measure): FAIL**, which is how the defect was found.
  - Worst relative deviations from the first table: 0.021 (D076), 0.130 (D159), 0.096 (D302), 0.079 (D477), 0.100 (D503).
  - The reviewer's leading order was one below the producer's for each. The raw values agreed (3.8e-13 to 1.0e-10).
  - The producer's exp values equalled the reviewer's series with the leading order removed and then shifted by exp(2γ_E ε).
  - Cause: `lead = LEAD[X] + (−1 if soft else 0)`. Both producer routes share the factor, the order window and the shift, so their agreement could not see it.
- **Colour census for all 56 product graphs: PARTIAL** in the first review (value level for its 14 sampled graphs). For these 32 it is now covered by the second review's colour check (item 4 above).

## Notes by the release steward

- **Inputs used.** The release steward used:
  - 5 of the producer's corrected files (`products.json`, `products.py`, `leadcheck.py`, `chains.py`, `MANIFEST.json`), each checked against the correction handoff's file list;
  - 35 files of the producer's first stage: the first table, the native word export of both events, and the ε-circle word files at N = 720 and N = 480. Each is on the first reviewer's start-hash list with an identical hash; the second review confirmed that list unchanged at its end;
  - the producer's chain table, checked the same way, for the steward's own run of the chain check;
  - the reviewers' values (`predictions.json`, `colour.json` of the second review; `predict1.json`, `predict2.json` of the first), each checked against its review's file list.

  No other producer file was read.
- **Size of the first table's exp error.** The sibling package quotes "up to 13 %" from the first review's five-graph sample. Over all 32 graphs, the first table's exp values deviate from the corrected ones by up to 44 % of the block's largest coefficient (D269, 500 GeV, μ = mₜ, route B), and by up to 61 % of the same order's coefficient. The first table was never published.
- **The uncertainty of 1e-9** is the second review's value for all 32. The measured |A − B| is ≤ 1.35e-10, so no change was needed.
