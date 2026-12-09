# Independent check of the native 247 → 215 feed

The 9 December 2026 review reproduced the signed Born coefficients for both flavours and all three sources at the archived 500 GeV point. It verified the original 154 SHA-256 entries, differentiated the IBP identities independently, and reproduced the physical sheet and both T1 transports. Changing the sign of either physical root fails the D0409 control. The portable arithmetic checks use the independent decimal and field receipts. [Review evidence](review.json) · [Executable comparison](review_check.py)

## Transport uncertainty by source

Each entry is the absolute raw finite s4−s0 difference or the absolute primary transport bound in GeV⁻². The fixed result contracts T1[78]+T1[79]. The whole-word diagnostic uses 19 directions in the default k-subloop ordering. “Total” includes the 75 native-direct words plus the 222 induced by the eight-line pivots. Each boundary and each master are available at full precision. [Physical output](feed.json)

| Channel | Source | Fixed gap | Fixed bound | Whole gap | Whole bound |
|---|---|---:|---:|---:|---:|
| D0937+D0939 | total | 2.17112e−32 | 1.14388e−27 | 1.51453e−31 | 2.88026e−27 |
| D0937+D0939 | induced | 4.63201e−32 | 3.30912e−27 | 2.04972e−32 | 9.43454e−27 |
| D0937+D0939 | direct | 2.46090e−32 | 2.43202e−27 | 1.71950e−31 | 8.31102e−27 |
| D0496 | total | 3.28739e−31 | 3.49708e−26 | 1.51233e−30 | 1.27427e−25 |
| D0496 | induced | 9.95509e−31 | 5.18005e−26 | 1.90971e−29 | 3.11437e−25 |
| D0496 | direct | 6.66770e−31 | 4.41865e−26 | 2.06094e−29 | 2.67208e−25 |

The finite D0496 whole-word gap reaches 2.06094e−29 for the direct component. The light induced whole-word maximum over orders −4…0 is 4.39274e−32, attained below the finite term. For the direct bound the release first subtracts the induced complex coefficient from the total and then propagates master uncertainties through that coefficient. The independent conservative calculation sums the separate total and induced bounds. Its fixed/whole values are 4.45300e−27 / 1.23148e−26 for D0937+D0939 and 8.67713e−26 / 4.38865e−25 for D0496. The signed central contractions agree.

## Signed fit and colour controls

The entries are finite s4 raw / exponential-measure shifts in GeV⁻² relative to the central D0496 spin fit $L_{68}$. The packed input is $2c'+\mathrm{fl}(3c')\epsilon$. The quadratic term uses the separately propagated $c'$ column. On T1[78]+T1[79] the total $c'\epsilon^2$ supplies +5.13034e−14, 3.8% of the magnitude of the full raw shift. T1[78] starts at order ε⁻². [Control coefficients](coefficients.json.gz) · [Both boundary contractions](feed.json)

| D0496 fit variation | Source | T1[78]+T1[79], raw / exp | Default whole word, raw / exp |
|---|---|---:|---:|
| Packed | total | −1.39587e−12 / −1.80989e−12 | −5.45482e−12 / −6.39193e−12 |
| Packed | induced | +5.51431e−13 / +6.26722e−13 | −5.71136e−12 / −6.31590e−12 |
| Packed | direct | −1.94730e−12 / −2.43661e−12 | +2.56537e−13 / −7.60328e−14 |
| c′ε² | total | +5.13034e−14 / +5.13034e−14 | −4.34892e−14 / −4.13188e−14 |
| c′ε² | induced | +4.61908e−14 / +4.61908e−14 | +8.78015e−14 / +6.85658e−14 |
| c′ε² | direct | +5.11266e−15 / +5.11266e−15 | −1.31291e−13 / −1.09885e−13 |
| P−L68 | total | −1.34457e−12 / −1.75859e−12 | −5.49831e−12 / −6.43325e−12 |
| P−L68 | induced | +5.97622e−13 / +6.72913e−13 | −5.62356e−12 / −6.24733e−12 |
| P−L68 | direct | −1.94219e−12 / −2.43150e−12 | +1.25246e−13 / −1.85917e−13 |
| L67−L68 | total | −2.77496e−13 / −3.95808e−13 | −1.28416e−12 / −1.50628e−12 |
| L67−L68 | induced | +1.53692e−13 / +1.59184e−13 | −1.32110e−12 / −1.49492e−12 |
| L67−L68 | direct | −4.31188e−13 / −5.54992e−13 | +3.69328e−14 / −1.13654e−14 |
| L78−L68 | total | +4.12049e−13 / +6.78285e−13 | +2.40924e−12 / +2.82917e−12 |
| L78−L68 | induced | −3.39054e−13 / −3.23376e−13 | +2.42871e−12 / +2.82173e−12 |
| L78−L68 | direct | +7.51103e−13 / +1.00166e−12 | −1.94628e−14 / +7.44503e−15 |

| All-297 control | T1[78]+T1[79], raw / exp | Default whole word, raw / exp |
|---|---:|---:|---:|
| D0939−D0937 orientation | −6.62523e−14 / −6.90130e−14 | +9.32006e−14 / +1.19296e−13 |
| D0496 colour route C−A | −1.11445e−17 / −1.42922e−17 | +1.02513e−16 / +1.22402e−16 |
| D0496 vanishing-colour fit | −1.26325e−17 / −1.54895e−17 | +2.19793e−18 / +1.66677e−17 |

The variation and colour controls measure their stated differences. A common bias in the archived binary64 numerator fits remains unmeasured. The normalization uses decimal $m_t=1733/10$ GeV, with the archived binary64 kinematic chart. The top coefficients carry uncancelled ε⁻² poles for both flavours.

## Four orderings and shared daughters

The independent calculation at $p=1000000087$, $\epsilon=19/61$ reduced 1,425 distinct native-215 words through a fresh cut with 155,232 equations and 60,544 pivots. All 12 real/imaginary flavour and source vectors agreed on both native-215 masters across the full two-loop default/alternate plans (1,172/345 selected equations) and the k-subloop default/alternate plans (823/305). For the real light total, the native unit and $D_4$ numerator residues were 37,776,418 and 890,328,729. Applying the released per-word kernels yields 689,273,076 and 891,653,023 for the published T1[78] and T1[79] coefficients before physical root division. The executable check compares these residues with the release. The two k-subloop orderings also agree as rational functions of ε on all 42 archived columns. The four-ordering comparison samples the stated field point.

A separate rational-regulator calculation at ε=23/79 matched 20,632 signed real/imaginary daughter components and the exact 16-helicity Born sum on the two T1 masters. The independent fixture check matched all 30,948 complex field probes (61,896 real/imaginary components). The independent audit detected the doubled weight of one shared daughter word. All arithmetic and timings here use the one archived chart.

Native parents 247 and 254 have distinct parent weights. The former reaches T1[78,79] through native 215. The latter reaches T1[80,81] through native 222 with its four mother masters held fixed at $I$, $I D_1$, $I x$ and $I D_1^2$. Their lower projections share **nine T1 directions** (5, 6, 7, 8, 18, 19, 21, 45, 46). Their unresolved native-246 daughter, paper sector T1 222, has 394 labels from 247 and 347 from 254. The exact intersection is **62** and the union **679**. Each source contributes its weight once to any future combined reduction of a shared word. Also, 115 of the 550 native-215 labels overlap the earlier 438-word source. The existing cut split resolves those 115 separately on the two fixed masters. [Native-254 release](../sector254_feed/README.md) · [Label evidence](review.json) · [Earlier-source cut split](subset-cut.json.gz)

The whole-word diagnostics depend on the reduction ordering and receive lower-row contributions from open daughters. Their shared lower directions also have correlated T1 errors. A physical cross-parent total requires the open daughters and native-254 master integrals. The release therefore withholds whole-word aggregation.

## Historical producer replay

The [portable release](README.md#reproduce-the-release) uses the tracked JSON/gzip inputs, exact signed native rows and master tables. It checks both k-plans at three finite-field regulators, the rational shared/new fixed-row split, all 4,046 final ordinary-fit field cells, both T1 boundaries and the archived curvature/ordering controls. Its physical reassembly took 12.26 s in the first clean release, and its source-only check took 4.96 s. The ten ordinary 352-prime fits, native solver discovery and master transports are production inputs to this replay.

The original campaign quick replay passed in two segments through the grouped normal forms and fixture. The production physical feed ran once. The maintained producer command below needs the original local campaign, compiled Laporta and S95 executables, and the indicated sibling campaigns. It stages the Python helpers in a new tree and passes freshly produced weights, plans, normal forms, outer/ordinary sources and curvature columns to their consumers. The production outputs serve as comparison references. Its full mode also regenerates the second k ordering, the independent curvature fits, coefficient and sheet controls. Historical full-mode end-to-end wall time remains unmeasured. The small regression exercises the entire driver with substitute solvers and a malformed-reference negative control. [Driver](campaign_replay.sh) · [Regression](test_campaign_replay.py)

```sh
src=reduction/sector247_feed
campaign=checks/native-campaign/mask247-cG2lN7Gs
work=$(mktemp -d)
bash "$src/campaign_replay.sh" "$campaign" "$work/setup" prepare
bash "$src/campaign_replay.sh" "$campaign" "$work/normal-forms" quick
bash "$src/campaign_replay.sh" "$campaign" "$work/physical-feed" full
```

Measured production discovery took 20.96 / 17.76 s for the full two-loop plans and 2.28 / 2.74 s for the k-subloop plans, default / alternate respectively. Input formation took 51.4 s, k normal forms 255.4 s, field/helicity checks 279.6 s, source preparation 56.2 s and ten ordinary fits 419.1 s. The outer stage took approximately 343 s from overlapping timestamps. Each additional alternate/curvature chain took roughly 10 min. The fast archive checks reuse these fits. [Timing and provenance receipts](review.json)
