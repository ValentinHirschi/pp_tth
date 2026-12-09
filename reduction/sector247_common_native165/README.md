# Complete native-247 row on native 165: T1[23] and T1[24] at the 500 GeV Born point

This release gives the coefficient of the fixed native mask-247 row on the two four-line T1 masters **T1[23] and T1[24]** (paper T1 sector 149, native mask 165). It is the **complete grouped class**: all three daughter sources are grouped by label before every reduction. The value is a *partial lower projection* of one row of the 247 reduction at one fixed event. It is a building block. It is not a physical parent total, not a full-channel total and not a second-point result. [Projections](projections.json) · [Exact coefficients](coefficients.json.gz) · [Provenance](provenance.json) · [Sanitized evidence](evidence.json.gz)

| Flavour | ε⁻⁴ | ε⁻³ | ε⁻² | ε⁻¹ | ε⁰ (finite raw) | finite exp |
|---|---:|---:|---:|---:|---:|---:|
| n_l¹ (D0937+D0939) | 0 | 0 | +2.579330791994e−5 | +5.457926738703e−4 | **+7.167698852780776e−3** | +7.814966536635e−3 |
| n_l⁰ (D0496) | 0 | 0 | −4.145158951742e−4 | +1.040725707505e−2 | **+3.203731228289699e−1** | +3.321113713630e−1 |

Units are GeV⁻². The table shows the raw Born interference at boundary s4. The exp column multiplies the Laurent series by $e^{2\gamma_E\epsilon}$. The observable is the bare, unaveraged $2\operatorname{Re}\sum_h B_h^\dagger G M_h$ with $g_s=|g_{Htt}|=1$ and $m_t=\mu=173.3$ GeV. Each loop has the raw measure $d^Dk/(i\pi^{D/2})$ with $D=4-2\epsilon$, and the native phase is $-i/[(16\pi^2)^2m_t]$. The ε⁻⁴ and ε⁻³ coefficients vanish exactly: every raw coefficient starts at ε⁻¹, T1[23] has zero weights 0 and 1, and T1[24] has a zero weight 0.

| Finite raw, s4 | n_l¹ | n_l⁰ |
|---|---:|---:|
| total | +7.167698852781e−3 | +3.203731228290e−1 |
| induced (222 eight-line tails) | +9.200070906837e−3 | +3.065865119232e−1 |
| direct = total − induced (75 native-direct words) | −2.032372054056e−3 | +1.378661090572e−2 |
| T1[23] direction X, total | +5.775241344072e−3 | +1.858578536053e−1 |
| T1[24] direction Y, total | +1.392457508709e−3 | +1.345152692237e−1 |

The projection file gives every raw order and the exp measure for all three classes and both directions. It also gives three master sources: s4 from the [primary transport](../../benchmarks/two-loop-D0409-matched-masters.json), s0 from the [independent boundary](../../benchmarks/two-loop-D0409-independent-sources.json), and the [e951f88 native planar bank](../../benchmarks/oracle/native_planar/README.md). Direct is formed exactly on the coefficients before contraction.

## Mapping, literal rows and census

The replay derives the native line map from the literal T1 propagators (eq:T1props) and the native edge momenta of the [scalar requests](../../benchmarks/two-loop-D0496-D0937-family-scalar-requests.json). Of the four gluon/top crossings, exactly one maps native 247 onto T1 223: the top-crossed one ($p_1=-p_{\bar t}$, $p_3=-p_t$). It reproduces the released witness map D1, D2, D3, D5, D6, D7, D8 → ρ1, ρ4, ρ5, ρ7, ρ8, ρ2, ρ3. Native 165 = D1 D3 D6 D8 goes to ρ1 ρ3 ρ5 ρ8 = **T1 sector 149**. Among the 111 basis.m rows, only rows 23 and 24 have that topology. [Literal tables](paper-tables.json)

The literal basis.m rows fix the two raw directions:

* T1[23] = ε³√G4 / z5, so **X = Ḋ3 = T1[23]/(ε³√G4)**. Here z5 = ρ5 is native D3.
* T1[24] = ε²[(1−2ε)(qsq+mTsq+v12)/z3 − ε(qsq+v12+v45)/(2 z5)], so **Y = (1−2ε) a Ḋ8 − ε (b/2) Ḋ3 = T1[24]/ε²**. Here z3 = ρ3 is native D8. Row 24 has no root.
* a = qsq+mTsq+v12 and b = qsq+v12+v45. At all three bank events (archived, fresh, paper1), the replay checks exactly that a = Q², b = Q² − m_t² + P² and G4 = (Q² − m_t² − P²)² − 4m_t²P². These are the invariants of the massive triangle, with P = k1+k2 and Q = P − p_t.
* √G4 is the principal positive root, +0.864538105644306…, at the archived event. It matches the released root table to 45 digits.
* The archived four-vectors reproduce a and b to 1.3e−16.

**Census.** Of the seven six-line daughters of 247, only **245, 231 and 183** contain 165. The producer's nf247 word census agrees for both k-subloop orderings: 43,920/35,200/10,000 words (k) and 10,400/6,400/5,760 (k-alt). The four five-line supersets of 165 are 167, 173, 181 and 229. **173 contains D4**, which native 247 lacks, so IBP cannot reach it from 247. The mids are therefore **167, 181 and 229**, routed as 167 ← {231, 183}, 181 ← {245, 183} and 229 ← {245, 231}. The chain configuration uses exactly this routing.

**No unprojected higher master weights.** Through the finite order the contraction needs T1 weights 0–4 of row 23 and 0–3 of row 24. All of them are transported, and the replay rejects any need beyond weight 4. The 245 source uses the (UNIT, MU) mother basis with the membership correction of the [corrected 245 feed](../sector245_feed/README.md). The native-165 masters are [UNIT, I·D2]. Mid 167 has no master. Mids 181 and 229 are rotated to UNIT/DOT3.

## Exact checks

The exact coefficients come from two CRT fits. The main fit has 170 primes and 64 functions. The spin fit has 166 primes and 48 functions. Both use 40 points and 4 hold-outs per prime, 2 stability primes and 4 fresh primes, and degrees up to 12/12. The replay rebuilds both prime products from the shipped lists: they have **10,540 and 10,292 bits**. Both satisfy **M > 2H²**, where H is the largest recovered numerator or denominator (5,154 and 5,145 bits). The nominal excess, bits(M) − 2·bits(H), is **232 and 2 bits**. The exact margins log₂(M/2H²) are 232.79 and 1.95. This is a reconstruction check conditional on the recovered height and the held-out primes. It is not an a-priori bound on the numerators.

* **Fresh-field ledger.** The chain was evaluated on the cluster at three primes and four regulators used by no fit. The replay re-evaluates the shipped exact rational functions modulo those primes. In every cell they equal the sum of the three single-source shares, 96/96 per function (X, Y, and the four 181/229 mid functions). This holds in the default chain, with the other target master basis [UNIT, I·z], and in the other 247 ordering (k-alt). [Ledger](ledger.json.gz)
* **The shares are ordering-dependent ledgers.** Every share differs between the orderings in every X/Y cell (0/192 equal, for each of the three sources). Only the complete class is a coefficient.
* **Doubled sources.** Doubling 183 changes X, Y, A181 and B181 (0/96) and leaves A229 and B229 unchanged. Doubling 231 does the converse. Each doubled run equals the exact class plus one more default share of that source in 576/576 cells.
* **Mid 167.** Omitting 167 from the routing raises the completeness error. The reviewer's independent chain also zeroed 167. That changes **all 16** X165/Y165 comparisons (equal = 0 of 8 for X and for Y). It leaves each of the four 181/229 mid functions **equal in 8/8**. A master-free mid is not a zero mid: its reductions feed 715 mask-165 words.
* **Blind one-dimensional directions.** Y165 alone is blind to two consequential mutations. Flipping the sign of the −ε(b/2)Ḋ3 term changes only X165; Y165 and every 181/229/245 function stay equal. Dropping the 245 μ-extra membership words changes X165, A181 and B181; Y165, A229, B229 and the 245 coefficients stay equal. X and Y must always be checked together. The scalar anchor also catches the b sign.
* **Mids against the released five-line package.** The 181 and 229 mid functions equal the combined coefficients released in [sector247_common_five_line](../sector247_common_five_line/README.md) (9740de1) exactly. Each matches in 16/16 column-16 components and 12/12 spin components.

## Independent non-transport scalar control

The independent reviewer evaluated T1[23] and T1[24] directly. The method integrates the massless k-loop bubble analytically and the massive triangle with Feynman parameters, as an exact ₂F₁ on a complex contour. The ε expansion comes from a Cauchy circle. No IBP, differential equation or T1 transport is used. The metric is the largest, over weights 0–4, of |anchor − reference| / max(1, |reference|).

| Event | reference | T1[23] | T1[24] |
|---|---|---:|---:|
| archived 500 GeV | s4 / s0 / e951f88 bank | 1.66e−26 / 1.64e−26 / 1.64e−26 | 8.42e−27 / 8.01e−27 / 8.01e−27 |
| fresh 500.77 GeV | e951f88 bank (s4/s0 not provided) | 1.64e−26 | 7.99e−27 |
| paper1 1054.8 GeV | e951f88 bank (s4/s0 not provided) | 1.11e−26 | 2.90e−27 |

This anchors the masters, the principal √G4 sign and the crossed-chart (a, b) factors of row 24 at all three events. With these anchor masters, the complete class differs from s4 by −8.97e−27 (n_l⁰) and −3.13e−28 (n_l¹), finite raw. The reviewer's mutations at ε = 0.04 fail as they must: a flipped √G4 gives 2.0, the un-crossed (a, b) 0.061, a flipped b sign 0.11 and a dropped b term 0.056 relative. [Portable anchor script](scalar_anchor.py)

The anchor checks masters, not the complete-247 coefficient. **No external complete-247 coefficient anchor exists.** T1 sector 149 contains ρ8, so neither D0409 (below-215 face) nor S95 reaches it. **No second Born point exists either.** The masters exist at fresh and paper1, but the signed 247 reduction is specific to the archived chart.

## Spin and orientation, signed (total kind)

| Effect, GeV⁻² | finite raw | finite exp | over the subtotal |
|---|---:|---:|---:|
| n_l⁰ D0496 P − L68 = packed + c′ε² | **+2.52256299674e−11** | +3.0521230576e−11 | 7.87e−11 |
| n_l⁰ packed column 19 (2c′ + 3c′ε) | +2.5124649079e−11 | +3.04202496877e−11 | 7.84e−11 |
| n_l⁰ c′ε² | +1.00980888337e−13 | +1.00980888337e−13 | 3.15e−13 |
| n_l⁰ L67 − L68 = c′(1+ε)/2 | +5.76020277547e−12 | +7.05495905233e−12 | |
| n_l⁰ L78 − L68 = −c′(1+ε/2) | −1.04784865623e−11 | −1.30097113655e−11 | |
| n_l¹ D0939 − D0937 orientation (column 19, route A) | **−5.21842953459e−14** | −1.24222068244e−14 | 7.28e−12 |
| n_l⁰ column 19 − (2+3ε)c′ (binary64 quantization of 2c′, 3c′) | −1.085e−27 | −1.082e−27 | |

All effects are formed exactly on the coefficients before contraction. The induced/direct split of these effects is not computed.

## Uncertainties, kept separate

| Component, finite Born | n_l¹ | n_l⁰ | Nature |
|---|---:|---:|---|
| Modelled T1 transport radius, s4 table | 1.7965e−27 raw, 1.8963e−27 exp | 4.7825e−26 raw, 5.0139e−26 exp | masters only |
| Modelled radius with the bank masters | 4.64e−28 | 1.39e−26 | masters only |
| s4 − s0 | +2.08e−31 | +1.08e−29 | masters, measured |
| s4 − e951f88 bank | +2.09e−31 | +1.08e−29 | masters, measured |
| s4 − independent scalar anchor | −3.13e−28 | −8.97e−27 | masters, measured |
| Reduction, projection, CRT | exact | exact | none |
| **D0496 P − L68** | — | **+2.52256299674e−11 raw**, +3.05e−11 exp | numerator diagnostic |
| **D0939 − D0937** | **−5.21842953459e−14 raw**, −1.24e−14 exp | — | numerator diagnostic |
| Column 17 − 16, column 18, induced/direct spin split | unmeasured | unmeasured | numerator |
| Common degree-0/1 bias of the binary64 numerator fits | unmeasured | unmeasured | numerator |

The master rows are the only modelled transport radii. They are **not a total error**. The numerator diagnostics exceed them by about 10¹⁴ (n_l⁰) and 3×10¹³ (n_l¹). They are therefore quoted as upstream numerator effects. **P − L68 tests one analytically zero quadratic c′ mode of the binary64 D0496 spin fit. It is not a bound on the degree-0/1 numerator bias**, which remains unmeasured, as do columns 17 − 16 and 18 for this target.

## Do not double count

The private mask231 campaign gave rows 23/24 values of +6.400678e−2 and +6.120482e−2 (n_l⁰) and +3.161495e−3 and +1.153963e−3 (n_l¹). These are the **order-dependent 231-only share**. For example, n_l⁰ T1[23] is +0.06401 in the default ordering and +0.12278 in k-alt. The share is contained in the complete class: the from231 ledger equals it 192/192 in both orderings. **Never add it.** Adding it would give, wrongly, +0.4456 (n_l⁰) and +0.01148 (n_l¹). The 245 and 183 contributions are likewise contained. Only the two directions T1[23] and T1[24] are new.

## Coverage

Thirty-six T1 rows lie below T1 223, the image of native 247. The replay derives them from the basis.m topologies. At the release parent, f0d0124, the Git objects publish 20 of them (the same 20 as at 79aa8be, where the candidate was built; the intervening commits touch only closed-Higgs benchmarks and the dashboard):
- the sixteen five-line rows of [9740de1](../sector247_common_five_line/projections.json);
- 78/79 of the [sector-215 release](../sector215_born/README.md);
- 85/86 of the [sector-245 feed](../sector245_feed/README.md).

This release adds 23 and 24, so **22/36 are public**. The independent private union is **26/36**: four further rows, 18, 19, 25 and 26, are reviewed but not public. If they ship first, the union is recomputed from the actual public Git objects ([provenance.py](provenance.py)). Open rows: 5–10, 17, 20, 21 and 22. Physical totals remain blocked by these rows and by every parent outside the 247 row.

## Publication conditions of the review, resolved

1. **Private paths.** Every shipped fixture, plan summary, script and log is sanitized. Absolute local and remote paths, user, host, node, scheduler-account and thread names are rewritten. Every JSON numeric leaf is checked unchanged, and each file keeps the SHA-256 of its immutable original. Binary products are pinned, not shipped. The replay scans all 176 shipped texts against 14 forbidden patterns and an absolute-path rule. A test injects a leak and must be caught. No secrets were present. [Evidence](evidence.json.gz) *Correction (2026-12-09): until this date [build.py](build.py), [test_release.py](test_release.py) and the sanitizer record in the evidence wrote the private fragments of these rules (host, user, cluster, node, storage and scheduler names, path stems, a thread-id prefix) with one-character regex classes such as `[i]` and with string concatenation, which hid them only from a literal scan. They are now stored reversed inside `{~…~}` markers and decoded at run time, so no shipped file contains them literally or in that form; ten provider and scheduler patterns were added to the scan (kept apart from the 14 counted ones). The regular expressions, every sanitized text and projections.json are unchanged; only the evidence's `sanitizer` block changed. Git history keeps the earlier encoding.*
2. **Timestamps.** The cluster attempts log is UTC: 12:30:48Z–14:00:17Z. The scheduler accounting is CET: 13:30:48–15:00:18, which is 12:30:48Z–14:00:18Z. The handoff `utc` fields were typed by hand and run 10–13 min late: 14:55Z and 14:58Z, against modification times of 14:45:22Z and 14:45:47Z. Times are quoted as measured. No freeze order is inferred beyond "cluster outputs, then producer receipts, then review". [Provenance](provenance.json)
3. **Uncertainties.** The master-only modelled radii, 4.7825e−26 and 1.7965e−27, are given separately from the numerator diagnostics. Those are D0496 P − L68 = +2.52256299674e−11 and D0939 − D0937 = −5.21842953459e−14 GeV⁻² (finite raw), plus their exp and component values. The limits stated above apply. No master radius is called a total error.
4. **Row-24 factor and master check.** The review closed the independent row-24 factor and master check at all three charts (table above). The separate limits stay open: no complete-coefficient anchor, no second point, and the unmeasured numerator terms.
5. **Public union.** The count comes from the Git objects of the parent. The four-line candidate holding rows 18, 19, 25 and 26 is not an ancestor of the parent.

## Evidence, counts and costs

* **Steward checks.** The steward verified the three receipts, the 19 reviewer artifact hashes, the 45 reused inputs, the 52 producer files, the 23 fetched job outputs and the 36 signed contraction fields. [Receipts](provenance.json)
* **Producer.** One cluster job on the cost-free allocation, with 8 CPUs and 48 GB reserved. It ran 17 stages in 1 h 29 m 30 s wall and 5 h 21 m 14 s CPU, with a cgroup peak of 9.6 GiB. The main fit took 2,432 s wall (10,167 CPU s, 4 workers). The spin fit took 1,895 s wall (8,045 CPU s). Plan discovery for 167, 167-kalt, 165 and 165-alt took 63, 63, 180 and 136 s. A first attempt failed after 18 s on a launcher bug. The producer's local work (census, row merge, contractions) took seconds.
* **Independent review.** The nine stage wall times sum to **2,272.69 s**, plus 1.0 s for the producer's contract replay. Up to two stages ran concurrently. This sum is therefore neither CPU time nor end-to-end elapsed time; the receipt's 2,272.7 "approximate CPU" is the same sum. The review covered:
  - 58,840/58,840 pruned IBP rows of 14 plans;
  - a from-scratch modular chain at three new 62-bit primes;
  - a third master basis (UNIT, Ḋ8), with 1,491/1,491 target words;
  - the scalar anchor, at about 210 s per event.
* **This release.** The full replay from the tracked inputs takes about 4 s. The 24 tests take about 40 s.
* **Not measured.** No end-to-end cold reproduction and no new-point cost were measured; none is quoted. The cluster CRT fits were not rerun for publication.

## Reproduce

From the repository root, use Python 3.11 or later with mpmath. On the release host, `uv run --offline --no-project --with mpmath` supplies it.

```sh
src=reduction/sector247_common_native165
python -B -I "$src/release.py"            # recompute and compare with projections.json
python -B -I "$src/test_release.py"       # positive replay and 23 corruption tests
python -B -I "$src/scalar_anchor.py" --output "$(mktemp -d)/anchor.json"   # optional, ~3.5 min per event
```

The replay first checks the SHA-256 of every repository input and fixture. It then:
1. derives the crossing, the census and the literal rows;
2. checks the CRT threshold;
3. re-evaluates the exact functions against the fresh-field ledger and the released mids;
4. contracts all classes with three master sources;
5. forms the spin ledger;
6. re-scores the scalar anchor;
7. runs the negative controls and the privacy scan;
8. compares 126 producer values (≤ 2.9e−16 of the largest order), 18 spin values (identical at the quoted 12 digits) and the reviewer's central values (≤ 2.9e−16).

The negative controls must move the reviewed totals or be rejected, and they do:
- flipped √G4: n_l⁰ −0.0513;
- un-crossed (a, b): +0.3287;
- flipped b sign in Y: +0.3504;
- swapped X/Y: −0.5296;
- ε power of X lowered by one: +0.1446;
- ε power of X raised by one: rejected, needs T1 weight 5;
- flipped native phase;
- rows 25/26 used as masters: +0.1152;
- dropped induced tails;
- a missing weight 4: rejected.

The tests reject each of the following:
- a changed coefficient digit;
- a sign flip;
- an ε shift;
- a dropped source;
- an extra census mask;
- a doubled 183 share;
- the 231 share added again (overlap);
- order-independent shares;
- a bad master value;
- a missing transported weight;
- a wrong root sheet;
- the un-crossed chart;
- swapped row definitions;
- a wrong T1 sector;
- a corrupted c′ chain;
- a corrupted mid function;
- a silent drop of mid 167;
- a changed anchor value;
- a public-union overlap;
- a privacy leak;
- a misread zero-167 receipt;
- a flipped phase;
- a changed pinned fixture.

The tracked fixtures were cut from the frozen campaign products by [build.py](build.py) and [provenance.py](provenance.py). Both need the untracked `checks/` tree and are not part of the replay.

To verify a clean Git archive with repository inputs only:

```sh
rev=HEAD
work=$(mktemp -d); mkdir "$work/source"
git archive "$rev" | tar -x -C "$work/source"
python -B -I "$work/source/reduction/sector247_common_native165/verify_archive.py" \
  --revision "$(git rev-parse "$rev")" --output-dir "$work/results" [--with-scalar-anchor]
```

The clean-archive receipt is of the 2026-12-10 corrections candidate `f5fe4d9` (a local commit, not itself public), identical to the public corrections commit apart from the three packages' clean-replay.json receipts, the README paragraphs and the native165 provenance note that describe them, and the T1[17]/T1[22] package's MANIFEST.sha256. It passed on the release host in **651.3 s**, excluding the archive extraction. The replay took 4.7 s, the 24 tests 37.7 s, and the optional scalar anchor 608.9 s (206.1, 205.0 and 185.1 s for archived, fresh and paper1). It reproduced all 30 recorded anchor values exactly. projections.json regenerated byte for byte. The archive contained no Git metadata, campaign tree or `checks/` input; it ran with Python 3.14.8 and mpmath 1.4.1. (The first release's receipt, of candidate `e5e4588`, took 598.3 s.) [Clean replay receipt](clean-replay.json)
