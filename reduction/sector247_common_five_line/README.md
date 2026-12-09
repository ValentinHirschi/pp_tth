# Common native-247 five-line projections at the 500 GeV Born point

This release gives the coefficients of the fixed native mask-247 row on all **sixteen five-line T1 masters below the 247 image**: T1[39–46], T1[53,54] and T1[68–73]. They come in eight pairs, each computed as **one combined class**. The mother-basis remainder and the second daughter source are grouped by label before the five-line reduction. Each value is a *partial lower projection* of one row of the 247 reduction at one fixed event. None of them is a physical parent total. [Projections](projections.json) · [Exact coefficients](coefficients.json.gz) · [Provenance and receipts](provenance.json)

| Native → T1 sector, rows | Mother + second source | n_l¹ raw | n_l¹ exp | n_l⁰ raw | n_l⁰ exp |
|---|---|---:|---:|---:|---:|
| 244 → 214, T1[72,73] | 245 + 246 | −2.023464558833e−4 | +1.027892348062e−4 | +3.784302736158e−2 | +5.463992686733e−2 |
| 117 → 211, T1[68,69] | 245 + 119 | +9.016459206866e−4 | −5.597828288987e−4 | +3.245190010966e−2 | +3.260539660496e−2 |
| 229 → 151, T1[53,54] | 245 + 231 | −7.531959696897e−3 | −6.164759211148e−3 | −1.244290354268e−1 | −1.118332842350e−1 |
| 181 → 213, T1[70,71] | 245 + 183 | +4.912787725973e−4 | +6.226513775424e−4 | −2.389413346913e−2 | −2.781211736773e−2 |
| 213 → 87, T1[39,40] | 245 + 215 | +7.258319780087e−4 | +9.854173623252e−5 | +2.673299361330e−4 | +1.013127796671e−2 |
| 87 → 91, T1[41,42] | 215 + 119 | −6.814864638485e−4 | −7.244338746825e−4 | −3.868160912121e−2 | −4.013735541641e−2 |
| 151 → 93, T1[43,44] | 215 + 183 | +2.876668217231e−4 | +7.091964335427e−4 | +9.855277057050e−3 | +1.490190772277e−2 |
| 214 → 94, T1[45,46] | 215 + 246 | −2.535631988710e−4 | −1.029593601292e−4 | +6.177098789737e−3 | −3.676727872832e−3 |

Units are GeV⁻². The table shows the finite raw Born interference of the total source (all 297 weighted native-247 words) at boundary s4. The exp columns multiply the Laurent series by $e^{2\gamma_E\epsilon}$. n_l¹ is D0937+D0939 per light flavour and n_l⁰ is D0496. The observable is the bare, unaveraged $2\operatorname{Re}\sum_h B_h^\dagger G M_h$ with $g_s=|g_{Htt}|=1$ and $m_t=\mu=173.3$ GeV. Each loop has the raw measure $d^Dk/(i\pi^{D/2})$ with $D=4-2\epsilon$, and the native phase is $-i/[(16\pi^2)^2m_t]$. The projection file gives both boundaries (s4 from the [primary transport](../../benchmarks/two-loop-D0409-matched-masters.json), s0 from the [independent boundary](../../benchmarks/two-loop-D0409-independent-sources.json)). It also gives every raw order from the lowest pole to ε⁰, both rows separately, propagated transport bounds, and the induced and direct classes.

| Native | n_l¹ induced | n_l¹ direct | n_l⁰ induced | n_l⁰ direct |
|---:|---:|---:|---:|---:|
| 244 | −4.947149396e−4 | +2.923684837e−4 | +3.667591272e−2 | +1.167114637e−3 |
| 117 | +6.248568405e−4 | +2.767890802e−4 | +3.381781545e−2 | −1.365915341e−3 |
| 229 | −8.461979170e−3 | +9.300194736e−4 | −9.822337484e−2 | −2.620566059e−2 |
| 181 | +5.589023576e−4 | −6.762358500e−5 | −1.546395982e−2 | −8.430173650e−3 |
| 213 | −2.668612182e−4 | +9.926931963e−4 | +1.173057464e−2 | −1.146324470e−2 |
| 87 | −9.232511565e−4 | +2.417646927e−4 | −3.323705686e−2 | −5.444552257e−3 |
| 151 | −7.835581759e−5 | +3.660226393e−4 | +2.115209626e−2 | −1.129681921e−2 |
| 214 | −9.410352308e−5 | −1.594596758e−4 | +2.145189829e−2 | −1.527479950e−2 |

Induced means the 222 eight-line upper-row tails. Direct means the 75 native-direct words. Direct = total − induced is formed exactly on the coefficients before contraction. The sixteen rows are distinct T1 directions, so they can be summed. The sum is −6.262932322484e−3 / −6.018756492735e−3 (n_l¹ raw / exp) and −1.004101447629e−1 / −7.118097573021e−2 (n_l⁰). It remains a partial projection.

## Mapping and conditions

The native line map is the one released with the [247 feed](../sector247_feed/README.md): $k=L+p_1$, $l=-K$, then the outgoing $t\leftrightarrow\bar t$ exchange, with unit Jacobian. Native D1, D2, D3, D5, D6, D7 and D8 go to T1 ρ1, ρ4, ρ5, ρ7, ρ8, ρ2 and ρ3; D4 is irreducible. The replay recomputes every T1 sector from the native mask with this map. It checks the result against the literal `Topology` vector of both basis.m rows. The second row of each pair carries exactly one $1/z_5$, which is the dot on native D3. [Readable mapping](projections.json) · [Literal basis rows and radicands](paper-tables.json)

| Native | Lines | T1 ρ | T1 sector | UNIT row | DOT3 row |
|---:|---|---|---:|---|---|
| 244 | D3 D5 D6 D7 D8 | 2 3 5 7 8 | 214 | 72: ε⁴(qsq−v15+v23+v34) | 73: ε³(qsq+v23)v34/z5 |
| 117 | D1 D3 D5 D6 D7 | 1 2 5 7 8 | 211 | 68: ε⁴(−qsq+v15−v23+v45) | 69: ε³v15v45/z5 |
| 229 | D1 D3 D6 D7 D8 | 1 2 3 5 8 | 151 | 53: (1−2ε)ε³√G1 | 54: ε³√C2/z5 |
| 181 | D1 D3 D5 D6 D8 | 1 3 5 7 8 | 213 | 70: ε⁴(v34+v45) | 71: ε³v34v45/z5 |
| 213 | D1 D3 D5 D7 D8 | 1 2 3 5 7 | 87 | 39: (1−2ε)ε³√G1 | 40: ε³(qsq+v12)v15/z5 |
| 87 | D1 D2 D3 D5 D7 | 1 2 4 5 7 | 91 | 41: (1−2ε)ε³√G3 | 42: ε³v15v45/z5 |
| 151 | D1 D2 D3 D5 D8 | 1 3 4 5 7 | 93 | 43: (1−2ε)ε³√G4 | 44: ε³v34v45/z5 |
| 214 | D2 D3 D5 D7 D8 | 2 3 4 5 7 | 94 | 45: (1−2ε)ε³√G2 | 46: ε³(qsq+v23)v34/z5 |

The coefficients are unique only under these conditions, as stated by the [independent review](provenance.json):

* **Fixed mother bases.** The native-245 mother uses (UNIT, MU), where MU is the native expansion of T1[86] with 21 words, including 15 proper words. The native-215 mother uses (UNIT, μ₁₁ binding of T1[79]), also with 21 words. Proper MU words are added by target membership, following the [corrected 245 feed](../sector245_feed/README.md). With the native (UNIT, I·D2) mother basis, every component of every pair changes. Invariance under plan and ordering choices therefore does not extend to a change of mother basis.
* **Complete daughter source set.** The daughters of the fixed 247 row are {245, 246, 231, 183, 119, 215}; 243 contains no target. Each five-line target lies in exactly two of them, which the census verifies for both k-subloop orderings.
* **Fixed chart and fixed event.** Everything is exact over $\mathbb Q(\epsilon)$ at the archived rational chart. There is no kinematic reconstruction and no symbolic dependence on the event.

Under these conditions the combined class is invariant. It agrees under the 247 k-subloop ordering (k vs k-alt), under the 245/246/244 plan choices, including reversed order and a different second master I·z, and under every target plan. Each single-daughter share is invariant under plans at fixed rows. Under the k-subloop ordering, however, every component of every share changes. **The shares are ordering-dependent ledgers.** This release ships them only so that the exact checks below can be repeated. It never publishes them as Born contributions. This also covers the isolated native-231 share of T1[53,54] and its counterpart in the [231 producer](provenance.json).

## Exact checks

* **Identity.** combined = mother + second holds as an exact identity of rational functions in every pair: 16 of 16 components per pair (both flavours, total and induced, A and B, real and imaginary).
* **Exact ε⁻⁵ cancellation in every combined class.** No combined T1 coefficient starts below ε⁻⁴. Through the finite order, therefore, no combined row needs a T1 weight above 4, and the transported weights 0–4 suffice. The two shares carry ε⁻⁵ coefficients that are exact negatives, on these rows:
  - 244 on T1[72,73], 117 on T1[68,69] and 181 on T1[70,71]: 16 of 16 share components each;
  - 229 on **T1[54] only**: 8 of 16 components. T1[53] has none;
  - 213, 87, 151 and 214: none. For 213 the ε⁻⁴ terms of the shares still cancel in the sum.

  An isolated share therefore lacks the unbanked T1 weight-5 term, $2\operatorname{Re}[c\,\mathrm{T1}^{(5)}]$ at finite order. This need is an artefact of the ordering. In the k-alt ordering the 231 share's lowest T1[54] order is −4 instead of −5.
* **Lowest poles of the combined finite Born.** ε⁻⁴ for 244, 117, 181, 87, 151 and 214. ε⁻³ for 213, where ε⁻⁴ cancels exactly between 245 and 215. ε⁻² for 229. These are genuine partial poles. They cancel only together with the other parents.
* **Spin-fit chain.** The packed $c'$ chain column equals main column 19 exactly in every pair.

## Anchors and definition-level checks

The literal row definitions are parsed with an AST whitelist from [basis.m and roots.m text](paper-tables.json) (SHA-256 `fa716814…`, `44a70bcd…`). The roots are the principal physical roots on the crossed chart.

For **ten rows** (39, 40, 53, 54, 68–73) a D0409 anchor exists. Contracting the published D0409 below-215 exact raw weights with the same factors, chart and canonical values reproduces the published row values at every order. The largest relative difference is 1.89e−16. Four negative controls must fail, and do:
- a wrong root sheet gives 2.0 on rows 39, 53 and 54;
- swapped row factors give a dot-structure mismatch;
- the un-crossed chart gives up to 0.353;
- conjugated coefficients give 1.67–7.1.

[D0409 weights](../fixtures/two-loop-gg-d0409-below215-master-coefficients.json.gz) · [Published row values](../fixtures/two-loop-gg-d0409-below215-matched-masters.json)

The D0409 face does not reach **rows 41–46**. For these six rows the pair projections have only definition-level checks in this audit:
- the literal basis.m text and its dot structure;
- the native-mask → T1-sector map;
- the principal radicands √G3, √G4 and √G2.

They follow the same (unit corner, (1−2ε)ε³√G, /z5) pattern that the ten anchors validate. They are not separately anchored. Other, earlier checks are numerical checks of individual master *inputs*, not of these pair projections: the [sector-215 release](../sector215_born/README.md) checks masters 5–8, 17, 20 and 39–44 through weight four outside T1, and the [native sector 87](../NONPLANAR_SECTOR87.md) and [native sector 151](../NONPLANAR_SECTOR151.md) results check the corner words of rows 41/42 and 43/44. Masters 45 and 46 still rely on the T1 transport alone. An independent direct check of them is in progress and is not part of this release.

## Uncertainties, kept separate

| Component (combined class, finite Born) | n_l¹ | n_l⁰ | Nature |
|---|---:|---:|---|
| T1 transport, propagated bound, all pairs and classes | ≤ 5.4e−27 raw, ≤ 5.8e−27 exp | ≤ 9.6e−26 raw, ≤ 1.0e−25 exp | masters |
| Boundary difference s4 − s0 | ≤ 5.4e−31 | ≤ 2.4e−29 | masters |
| Reduction and projection | exact | exact | none |
| D0939 − D0937 orientation | ≤ 3.8e−13 (229) | — | numerator control |
| D0496 colour route C − A, vanishing-colour fit | — | ≤ 6.6e−17 | numerator control |
| **D0496 spin-fit shift P − L68** (packed + ε²c′) | — | **≤ 1.9e−12 raw, ≤ 3.9e−12 exp** | upstream numerator |
| Common bias of the upstream binary64 numerator fits | unmeasured | unmeasured | upstream numerator |

The spin-fit shift of the total class, raw (exp), in GeV⁻²:
- 244: +7.987e−13 (−6.143e−13);
- 117: +1.407e−12 (+1.381e−12);
- 229: −1.748e−12 (−3.918e−12);
- 181: −5.984e−13 (−4.464e−13);
- 213: −1.902e−12 (−2.099e−12);
- 87: +1.412e−12 (+1.630e−12);
- 151: +1.889e−12 (+2.626e−12);
- 214: −4.048e−13 (−4.963e−13).

These numerator uncertainties exceed the transport bound by about 10¹³. They must be quoted as upstream uncertainties, not as transport errors. Every control column is formed exactly from the shipped coefficient columns. The replay compares 216 control values with the producer's six- to eight-digit receipts (largest relative difference 4.1e−6, at the quoted digits).

## Overlap with earlier releases and open rows

**Released 247 → 215 diagnostic.** Its whole-word diagnostics (+3.580664571415468e−3 n_l¹ and −2.056606069276669e−2 n_l⁰ in the default k order; +1.40257690629e−4 and +8.763626161633e−3 with the reversed tie break) contain 19 rows: 78 and 79 plus the 17 lower directions 5–8, 17–21 and 39–46. They live in `ordering_dependent_diagnostics` of [that feed](../sector247_feed/feed.json). Their rows 39–46 part is a 215-only, ordering-dependent share. The combined values of rows 39–46 here **replace** that share; they are never added to the whole-word value or to its `proper_17_rows` part. Only the restricted rows-78/79 sum of that release can be combined with this release. Its rows 5–8 and 17–21 remain 215-only shares of open rows. T1 sectors 214, 213, 211 and 151 contain ρ8 and lie outside T1 95, so their rows do not overlap with that release.

**Coverage.** Thirty-six published T1 rows lie below T1 223, the image of native 247. Rows 1 and 4 (T1 sectors 50 and 56) contain ρ6 and are not among them. The eight pairs here cover 16 rows. Together with the released pairs 78/79 ([sector 215](../sector215_born/README.md)) and 85/86 ([sector 245](../sector245_feed/README.md)), which use the same fixed bases, 20 of the 36 directions are projected. The 16 four- and three-line rows 5–10 and 17–26 remain open, as do all parents outside the 247 row (the three mask-255 masters, native-direct words of other parents, mask 253 …). The four- and three-line reductions are owned by a separate producer. Physical 247 totals stay blocked until both are done.

## Evidence, counts and costs

Counts are quoted from the underlying receipts, not from the reviewer's prose. [Reconciliation](provenance.json)

* **IBP identities.** The reviewer generated the family independently and found every pruned row of every producer plan among its own relations, with identical normalisation. The three disjoint plan receipt files cover **32 plans and 125,235 rows**, all matched. The narrative figure 101,437 matches no receipt, ordering class or natural union of plans, so it is not used. The end-to-end replay below regenerated a single 32-plan receipt with the same 125,235 matched rows.
* **Fresh fields.** The reviewer used 8 fresh 62-bit primes, disjoint from all 186 producer primes. There are **53 distinct points**:
  - 36 in the default ordering (576 of 576 combined components equal to the producer's exact coefficients);
  - 16 in the k-alt ordering (256 of 256 combined equal; 0 of 256 share components equal);
  - 1 with the alternate 244 plans (16 of 16).

  The narrative's 47 is reproduced if the six later 244 default points (runs `t244-default-1/2/3`) are left out. The receipts include them. The milestone's 244 label counts (2,099/802/698) belong to the alternate-plan run. The default counts are 2,008 from 245, 1,529 from 246, 484 shared and 3,053 grouped.
* **Corrected 245 certificates.** 212,112 and 223,056 cells, 0 mismatches.

Timings were measured separately and must not be added. All ran on a shared 384-core node.

| Stage | Wall time | Notes |
|---|---:|---|
| Producer: exact chain fits (8 pairs) | 391–1,260 s each | 1,260 s for 244; c′ fits 191–712 s |
| Producer: sector-244 plan discovery | 461 s | |
| Producer: clean full replay of 244 | 2,718 s | lower pairs 671–1,954 s each |
| Independent audit, including development | ≈ 40 min | plan validation 1,149 CPU s; fresh-field chains 1,143 CPU s over 53 points |
| **First end-to-end replay of the audit** | **456 s** | 7 min 36 s real, 19 min 10 s user; niced at load 450–600 |
| This release: projections from exact coefficients | ≈ 11 s | all controls, anchors and comparisons |
| This release: clean-archive verification | 60.4 s | replay 11.8 s, 12 tests 48.6 s |

The audit's `replay.sh` writes into its own directory. It was therefore run in a fresh sibling copy (`common-247-replay-20261209T1005Z`). The SHA-256 of all 105 frozen audit files is identical before and after. The replay reproduced:
- all 21 fresh-field run files, in agreement and values;
- both row pickles, byte for byte;
- the census, the corrected-245 certificate check, the anchors, the physical contraction, the weight-5 table and the 231 trace (equal apart from timing fields).

No failure occurred. Producer and reviewer evidence stay in the untracked campaign tree under `checks/native-campaign/`. This release pins their SHA-256 digests.

## Reproduce

From the repository root, use Python 3.11 or later with mpmath. On the release host, `uv run --offline --no-project --with mpmath` supplies it.

```sh
src=reduction/sector247_common_five_line
python -B -I "$src/release.py"                 # recompute and compare with projections.json
python -B -I "$src/test_release.py"            # 12 positive and corruption tests
```

The replay first checks the SHA-256 of every repository input. It then:
1. recomputes the mapping and the D0409 anchors with their negative controls;
2. repeats the exact identity and ε⁻⁵ checks;
3. contracts all classes at both boundaries;
4. forms the control columns;
5. compares 576 producer values (all orders, both boundaries; ≤ 5.1e−16 of the largest order) and the 48 finite values of the independent receipt (≤ 3.9e−16 relative).

The corruption tests check that each of the following is rejected by the replay's own checks:
- one changed coefficient digit;
- a dropped second source (the ε⁻⁵ cancellation fails);
- a doubled 215 source on the ε⁻⁵-free pair 213, which passes the exact checks and is caught by the value comparison;
- a wrong root sheet;
- conjugated masters;
- swapped row definitions;
- a wrong T1 sector;
- a missing transported weight;
- a corrupted c′ chain;
- a flipped native phase;
- a changed pinned input.

The tracked fixtures were cut from the frozen campaign products by [build.py](build.py) and [provenance.py](provenance.py). Both need the untracked `checks/` tree and are not part of the replay.

To verify a clean Git archive with relative repository inputs only:

```sh
rev=HEAD
work=$(mktemp -d); mkdir "$work/source"
git archive "$rev" | tar -x -C "$work/source"
python -B -I "$work/source/reduction/sector247_common_five_line/verify_archive.py" \
  --revision "$(git rev-parse "$rev")" --output-dir "$work/results"
```

The release-candidate archive (local revision `3198cbe`, identical to this commit apart from this paragraph and the receipt) passed on the release host in **60.4 s**, excluding the archive extraction. The replay took 11.8 s, of which the exact contractions took 11.1 s, and the twelve tests took 48.6 s. projections.json regenerated byte for byte. The archive contained no Git metadata, campaign tree or `checks/` input. [Clean replay receipt](clean-replay.json)
