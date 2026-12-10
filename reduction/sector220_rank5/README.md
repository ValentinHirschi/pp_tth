# Native mask 220 at 500 GeV

> **Update, 10 December 2026.** The 60 rank-six words described below as open are now reduced. The complete 580-word table (all 520 words of this release unchanged, plus the 60 rank-six words), its checks and its costs are in [the rank-six package](../sector220_rank6/README.md). With it the chain-daughter inventory of the five-sector ledger is **3,273 of 3,273** by count, for this source chain. Adding the rank-six words shifts the finite Born values quoted here by 2.8e−12 to 2.1e−11 relative, below the sensitivity to the numerator fits quoted below, so these values stand at their quoted precision. The rank-six block on its own has no resolved value, only an upper size. Other parent paths, graphs and masks remain open. The text below is the original release of 9 December 2026.

The **518 newly covered words** of native mask 220 contribute **−0.002567722468332009 GeV⁻² per light flavour** (D0937+D0939) and **+0.08169088475435528 GeV⁻²** (D0496) to the raw finite Born interference. Multiplication by $e^{2\gamma_E\epsilon}$ gives **−0.002015947759231325** and **−0.03776269856265698 GeV⁻²**. These are fixed-event, bare contributions from the named graphs and source chain. Sixty rank-six words (reduced separately since 10 December 2026, see the note above), other parent feeds and other graphs remain open. [Finite values, classes and controls](born.json) · [Complete signed Laurent series](results.json.gz) · [Reproduction and costs](REPRODUCE.md)

## Which words contribute

| Selected word labels | All ranks | Dots ≤ 2, rank ≤ 5 | New in this release |
|---|---:|---:|---:|
| Daughters of the ordinary 8-, 7- and 6-line chain | 542 | 482 | 480 |
| Direct native labels outside those daughters | 38 | 38 | 38 |
| Union | **580** | **520** | **518** |

The ordinary chain uses the 81 eight-line equations, native seven-line sector 223 and native six-line sectors 95, 159 and 221. Direct native weights occur on 84 labels. Forty-six of these also receive a chain contribution. Each corresponding scalar integral occurs once with the sum of both signed weights. The direct subtotal therefore includes native weights on shared labels. Of the 518 new labels, 515 carry a nonzero light Born weight and all 518 carry a nonzero D0496 Born weight. All 60 open labels have two dots and rank six and occur among the chain daughters. Their reduction was a separate solve, unfinished at the time of this release and completed on 10 December 2026 in [the rank-six package](../sector220_rank6/README.md). No rank-six table and no rank-six contribution are included in this directory. [Word weights, direct weights and both support inventories](weights36.json.gz)

The two previously integrated words are the undotted corner $(0,0,1,1,1,0,1,1,0,0,0)$ and the same word with native $D_5$ doubled. They project onto paper T1[47] and T1[48], respectively. Both are chain daughters and the undotted corner also carries native weight. Their s4 contributions, given separately as raw / exponential, are −1.14264247988210e−4 / +8.55236564119033e−5 per light flavour and +1.10245367687351e−1 / +1.39481067824515e−1 for D0496, in GeV⁻². The H11 projections reproduce the earlier signed corner route. [Earlier five-line corner calculation](../NONPLANAR_FIVE_LINE_T1.md) · [Separate corner and inclusive values](born.json)

The earlier five-sector ledger counted 2,733 of 3,273 chain daughters and left 540 in mask 220, after excluding the two corners. The replay matches those 540 labels individually. This release covers another 480 of them, taking that inventory to **3,213 of 3,273** (3,273 of 3,273 with the rank-six package of 10 December 2026). The 38 direct-exclusive labels sit outside its denominator. The earlier 500 GeV rank-three pilot covered 257 chain labels within the present 520. All of its exact scalar rows agree. Other parent paths can reach the same T1 masters with their own weights. [Earlier five-sector ledger](../fixtures/two-loop-gg-sector151-ledger.json) · [Word-by-word comparison](weights.py)

## Signed finite coefficients and uncertainties

The physical projection uses unit couplings, one massive top, $D=4-2\epsilon$, $m_t^2=\mu^2=1$ inside the integral and $d^D k/(i\pi^{D/2})$ per loop. For the dimensionless complex Born-projected series $S$, the raw interference is $2\,\mathrm{Im}\,S/[(16\pi^2)^2 m_t]$ in GeV⁻². The exponential finite term includes the full convolution with the four pole coefficients. The central normalization uses the packet’s binary64 representation of 173.3 GeV. Using exactly $1733/10$ GeV at the same dimensionless chart changes the s4 raw / exponential answers by −1.6845e−19 / −1.3225e−19 for light and +5.3590e−18 / −2.4773e−18 for D0496. [Contraction and normalization](signed.py) · [Both mass conventions](born.json)

| 518-word contribution, s4, GeV⁻² | Direct weight | Induced weight | Total |
|---|---:|---:|---:|
| Light, raw finite | +7.21341962904e−5 | −2.63985666462e−3 | −2.56772246833e−3 |
| Light, exponential finite | +6.18409502602e−5 | −2.07778870949e−3 | −2.01594775923e−3 |
| D0496, raw finite | −2.87222576231e−3 | +8.45631105167e−2 | +8.16908847544e−2 |
| D0496, exponential finite | −2.95947300895e−3 | −3.48032255537e−2 | −3.77626985627e−2 |

| 518-word finite total, GeV⁻² | s4 boundary | s0 boundary | Signed s4−s0 | Propagated bound, s4 | Propagated bound, s0 |
|---|---:|---:|---:|---:|---:|
| Light, raw | −2.567722468332009e−3 | −2.567722468332009e−3 | +3.5272e−31 | 4.1973e−27 | 7.2372e−28 |
| Light, exponential | −2.015947759231325e−3 | −2.015947759231325e−3 | +4.7022e−31 | 4.5579e−27 | 7.8662e−28 |
| D0496, raw | +8.169088475435528e−2 | +8.169088475435528e−2 | −4.5041e−29 | 3.6575e−25 | 5.7587e−26 |
| D0496, exponential | −3.776269856265698e−2 | −3.776269856265698e−2 | −6.3803e−29 | 3.9621e−25 | 6.2115e−26 |

Exact signed row weights are summed before the transport errors are propagated. For each raw order the bound sums the absolute row coefficients times their supplied canonical uncertainties. The exponential bound also propagates all contributing raw orders. The s4 and s0 transports use separate published boundaries of the same T1 differential system. Both Born projections are given for both boundaries, for the new words, the two corners and their sum. [Both boundaries, all orders and source classes](results.json.gz)

**These bounds cover master transport only.** They treat the archived binary64 native numerators as exact rationals, and the contraction itself is exact. The numerator fits carry no established error bound, and internal diagnostics put their noise near $10^{-11}$–$10^{-9}$ relative. The H11 orientations D0937 and D0939 differ by 2.8–8.2 × 10⁻¹¹ relative over the five orders. The leading $\epsilon^{-4}$ Born series has a real-to-imaginary ratio of 4.1 × 10⁻⁹ for the light pair and 6.5 × 10⁻¹² for D0496 on the new words. The orientation control below changes the light finite total by 5.0 × 10⁻¹¹ relative and the packed D0496 spin fit changes its total by 2.0 × 10⁻¹⁰. Quote the finite values to about nine significant digits, not to the 10⁻²⁰ transport precision. [Series behind these ratios](results.json.gz)

The 36 central columns are the sixteen helicity singlets of D0937+D0939, their complex Born projection, the sixteen D0496 helicities and their Born projection, followed by the D0496 and D0937 H11 singlets. The inherited `D0937_helicity_*` and `D0937_Born` keys denote the light graph **sum**. Only `n_l^1_D0937_H11` denotes D0937 alone. The separate three-graph H11 archive covers the 482 chain labels in the 520-word class. Its D0496 and D0937 columns can have additional nonzero direct-exclusive terms in the full 36-column union. [Column definitions](weights.py) · [Separate H11 graph kernels](kernels-h11.json.gz)

| All-helicity Born variation on the 518 new labels, s4 | Raw finite change, GeV⁻² | Exponential finite change, GeV⁻² |
|---|---:|---:|
| Light, D0939−D0937 orientation control | +1.27675e−13 | +1.02977e−13 |
| D0496, Cartesian colour projection minus projected central helicities | −3.72676e−16 | −8.72137e−17 |
| D0496, nominally vanishing colours | −3.18669e−17 | +2.02167e−17 |
| D0496, packed affine part | −1.65877e−11 | −2.18933e−11 |
| D0496, separate $c'\epsilon^2$ part | −7.87750e−14 | −9.86414e−14 |
| D0496, $P-L_{68}$ | −1.66664e−11 | −2.19919e−11 |
| D0496, $L_{67}-L_{68}$ | −3.61798e−12 | −4.91880e−12 |
| D0496, $L_{78}-L_{68}$ | +6.17808e−12 | +8.72857e−12 |

The heavy central numerator uses the affine $L_{68}$ fit. $P-L_{68}$ recombines the packed affine shift with $c'\epsilon^2$, using exactly half the packed constant for $c'$. The two other affine shifts are $(1+\epsilon)c'/2$ and $-(1+\epsilon/2)c'$. These observed variations measure sensitivity to the supplied fits and projections. A systematic bias shared by the upstream binary64 numerators remains unmeasured. [Both boundary controls](born.json) · [Exact auxiliary kernels](kernels-controls.json.gz)

## Scalar reduction and validation

The active lines are $D_3=(k-l)^2$, $D_4=(k-l+p_2)^2$, $D_5=(k-p_1)^2$, $D_7=(l-p_1-p_2+\bar t)^2-1$ and $D_8=(l-t)^2-1$. The outgoing-top exchange maps these to $\rho_{7,6,5,2,3}$ of **paper T1 sector 118**. Both chart manifests specify the exact rational Gram matrix, all 11 slots and the literal basis. The surviving T1 rows are **1, 2, 3, 5, 6, 7, 8, 12, 13, 18, 19, 47 and 48**. The square roots $\sqrt{G_1},\sqrt{G_5},\sqrt{C_1}$ take their principal values. [Literal ancillary rows and radicands](basis.json) · [500 GeV family and targets](manifest-500.json.gz) · [500 GeV transport and routing witness](../../benchmarks/two-loop-D0937-planar-daughters.json)

The 520 × 13 table contains 6,707 nonzero cells, 53 zeros and 6,667 distinct nonzero rational functions of $\epsilon$. Canonical weights zero through four suffice after summing the signed terms. In each one of the 36 columns exactly 100 words individually multiply T1[47] by a nonzero $\epsilon^{-5}$ coefficient. Their real and imaginary residues separately sum to zero over the rationals. The cancellation is structural. The ordinary chain divides 371 pivots by $D-4=-2\epsilon$. Propagating the T1[47] $\epsilon^{-4}$ functional backward through that chain over the rationals leaves no $1/\epsilon$ pole at any pivot. The 288 six-line pivots that avoid rank six vanish before the division, and the 18 that touch rank-six words carry no rank ≤ 5 residue. The cancellation therefore holds for every graph, helicity and Born weight, and separately at each rank. It holds only for the sum. Each of the 100 words alone would need the weight-five coefficient of T1[47]. The executable checks every active row for further poles before accepting finite order. [Backward-propagation proof](independent.json.gz) [All 36 cancellation witnesses](cancellation.json) · [Exact scalar table](table-500.json.gz)

The numerical checks include an independent pure-Python reduction to all 13 masters through rank four, momentum identities on the maximal cut through rank five, a 13×13 directional differential-equation check, physical scalar references at both endpoints, and unexpanded regulator contours on the signed inputs. Their domains of independence and the measured stage costs are given in the replay note. A second, fixed-mass paper1 chart covers 295 rank-three scalar words, with its own exact coefficients and two boundaries. Signed graph weights in this release belong to the 500 GeV event. [Validation and stage costs](REPRODUCE.md) · [Paper1 scalar table](table-paper1.json.gz) · [Paper1 transport](../../benchmarks/two-loop-D0937-fixed-mass-paper1-T1.json)
