# Massive four-line contributions from the five-line reduction

At 500 GeV, 110 additional four-propagator integrals contribute **$+0.000302945598718$ GeV$^{-2}$** to the finite, unaveraged Born interference of the opposite light-quark boxes D0937 and D0939. The selected terms of that pair now sum to **$-0.00169958448054$ GeV$^{-2}$ per light flavour** in the raw measure. With the loop-measure factor $e^{2\gamma_E\epsilon}$, the finite increment is $+0.000407389565055$ GeV$^{-2}$ and the selected sum is **$+0.000667735637934$ GeV$^{-2}$**. These are bare values with one massive top, unit couplings, $\mu=m_t$, all 16 physical helicities and all three ordered SU(3) colour components. [Helicity amplitudes, per-sector contributions and Born interference](fixtures/two-loop-gg-undotted-massive-daughters.json)

| Raw $2\mathrm{Re}\sum_h B_h^\dagger G M_h^{(2)}$, GeV$^{-2}$ | $\epsilon^{-4}$ | $\epsilon^{-3}$ | $\epsilon^{-2}$ | $\epsilon^{-1}$ | $\epsilon^0$ |
|---|---:|---:|---:|---:|---:|
| 110 induced terms | 0 | 0 | $+0.00001578433068$ | $+0.00008136125802$ | $+0.00030294559872$ |
| Selected sum including the previous terms | $+0.00000546342787$ | $+0.00001481331553$ | $-0.00026666603758$ | $+0.00220092071717$ | $-0.00169958448054$ |

The five-to-four reduction produces 28 integrals with all four denominators to unit power in each of sectors 85, 92, 149 and 156. The scalar corners in 92 and 156 were already included among the fourteen massive terms. This adds 28, 27, 28 and 27 distinct induced weights, respectively. The direct four-line numerator terms were integrated earlier. Here the weights start at five through eight lines, so each direct and induced contribution enters once even when both multiply the same integral. The previous partial sum also contains every direct three-line term, twelve five-line T1 terms and the current sector-31 contribution. [Previous all-helicity sum](NONPLANAR_LIGHT_BOX_HELICITIES.md) · [Five-to-four equations](NONPLANAR_FIVE_TO_FOUR.md) · [Fourteen scalar terms](NONPLANAR_DOTTED_NULL_PAIR.md)

## Flavour and spin projections

| Native helicity-11 singlet | Finite increment from the 110 induced weights |
|---|---:|
| D0496, $n_l^0$ | $-10141.308175-19504.922168i$ |
| D0937, $n_l^1$ | $+229.881775+293.063255i$ |
| D0937 + D0939, $n_l^1$ | $+459.763549+586.126510i$ |

These complex entries use the native singlet normalization. Only the Born interference includes the external tree, colour metric, factor of two and physical loop phase. The common graph and helicity basis keeps the complex Born projector through scalar integration. Projecting before and after the integration-by-parts reduction gives equal rational functions on all 112 undotted labels. The explicit helicity sum reproduces the cumulative interference before taking its real part within $1.96\times10^{-38}$ scaled by the sum of absolute helicity contributions or one. The $n_l^2$ coefficient at this event is available separately. [Spin phases and colour convention](NONPLANAR_LIGHT_BOX_HELICITIES.md) · [Flavour inventory](../TWO_LOOP_LIGHT_FLAVOUR.md)

## Regulator orders and scalar checks

All 4,256 real or imaginary weight functions are nonzero and regular at $\epsilon=0$ across the 16 helicities of the pair, its Born projection and the two individual graph checks. Each scalar starts at order $\epsilon^{-2}$ or higher. The finite integral therefore needs scalar orders through zero and induced weight orders through two. Taking the first two derivatives of the rational weight denominator at zero and contracting the stored decimal scalar values in exact rational arithmetic reproduces the separate Laurent-series calculation within $3.87\times10^{-38}$ scaled. Cross-multiplication also reproduces all 448 real or imaginary H11 weight functions in the independent two-graph archive. [Projection and exact coefficient checks](cluster/project_undotted_daughters.py)

The 112 selected rules contain 9,935 nonzero symbolic cells. A massless bubble and an outer massive two-point or three-point integral give the tensor projectors directly at symbolic $h=m_H^2/m_t^2$ and five symbolic scattering invariants. The replay reconstructs both complete source tables, then verifies the selected rows against 84,672 exact native angular contractions over 28 determining charts. The physical checks refine the null-pair regulator contour from 20 to 24 nodes and the fractional-triangle quadrature from 48 to 68 nodes with a stronger endpoint substitution. Across three endpoints, the largest scaled change in the 1,008 scalar Laurent entries is $1.07\times10^{-20}$. At the archived event the refinement shifts the raw finite Born increment by $-2.35\times10^{-25}$ GeV$^{-2}$. The same refinement shifts the native D0496 helicity-11 finite term by $3.16\times10^{-17}-4.01\times10^{-18}i$. The output keeps 35–38 digits for subsequent arithmetic. The measured quadrature shifts set the precision for those comparisons. For this increment the individual orientation fits were compared at helicity 11. Uncertainty shared by both fits remains unmeasured. [Scalar reconstruction and point checks](cluster/verify_undotted_daughters.py) · [Scalar and signed validation](fixtures/two-loop-gg-undotted-massive-daughters-checks.json)

## Measured cost and remaining sectors

| Local operation | Seconds |
|---|---:|
| Read the routed graph inputs, rebuild the full 288- and 576-row symbolic tables and select the 112 rows | 1.799 |
| Exact algebra within those builds, respectively | 0.493 and 0.579 |
| One rational probe of the 112 projectors at fixed-mass paper1, $\epsilon=1/9$, $t=3/7$ | 0.052 |
| Independent exact native angular checks | 17.959 |
| All 112 scalar integrals at the archived 500 GeV point | 5.678 |
| All 112 at the same five invariants with $h=1562500/3003289$ | 5.713 |
| All 112 at paper1 with that exact mass ratio | 4.289 |
| Read the packed numerators through signed output and coefficient checks | 7.947 |
| **Complete replay with all three endpoints, signed reduction and validation** | **44.166 in process, 44.460 command wall** |
| **Same replay on one UBELIX gratis core, job 24668462** | **47.028 in process, 49 Slurm elapsed** |

The exact tensor formulas require zero reconstruction probes. The listed rational probe tests 560 coefficients. Each point timing uses the refined 24-node null-pair contour and the 68-node fractional-triangle quadrature with endpoint substitution power ten. It includes all three Laurent orders with a fresh null-pair function cache. Only the archived 500 GeV event has signed numerator data. The two rational-mass evaluations are scalar checks. Within the 7.947 s signed calculation, projection, 91,504 polynomial divisions for the 19 complex columns and packing took 3.544 s. Propagating the refined scalar values took a further 0.303 s, included in the 44.166 s replay total. The one-core run verified 62 input files and reproduced the signed output and scalar checks byte for byte. The upstream numerator fitting, previously accumulated partial sum, generic five-to-four transfer and T1 transports are prerequisites. [Input hashes, timing boundaries and Slurm accounting](fixtures/two-loop-gg-undotted-massive-daughters-checks.json)

The separate generic five-to-four transfer used exact polynomial division in $D,t_{14},t_{23}$ with five free scattering invariants. Its symbolic build took 0.03435 s with zero reconstruction probes. Cancelling the dimension factors took 0.471 s, the polynomial certificate 0.084 s and the checked reduced-table replay 3.752 s. [Generic reduction and exact-mass point timings](NONPLANAR_FIVE_TO_FOUR.md)

At this stage the five-to-four chain had **1,378** massive daughters still to integrate, with 366 each in sectors 85 and 149, and 323 each in 92 and 156. Each has a repeated denominator. In both individual H11 graphs, 1,006 of their complex weights have a simple pole and need the scalar $\epsilon^1$ coefficient for a finite answer. The other 372 have regular weights. Reuse of scalar integrals across spins and flavours closed this undotted subset. The pair represents one family and two of the 2,215 labelled single-light graphs. Other higher sectors of this pair, other single-light graphs and the open zero-light terms have unmeasured integration costs. An end-to-end time for the full amplitude is still unknown. [Remaining weight orders by flavour at this stage](fixtures/two-loop-gg-undotted-massive-daughters-checks.json) · [Subsequent integration of all 366 repeated-propagator terms in sector 85](NONPLANAR_SECTOR85_DAUGHTERS.md)

~~~sh
work=$(mktemp -d)
uv run --offline --with mpmath python -B reduction/cluster/verify_undotted_daughters.py \
  "$work/scalar-checks.json" --signed-output "$work/signed.json"
cmp "$work/signed.json" reduction/fixtures/two-loop-gg-undotted-massive-daughters.json
~~~
