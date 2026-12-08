# Exact transfer of the 1,593 proper D0409 sector-215 integrals

At the archived 500 GeV event, the 1,593 signed integrals left by the ordinary sector-215 reduction transfer to ten canonical master directions and 4,023 lower signed integrals. The ten directions contribute **−212693.86179922166 + 31936.44495284073i** to the finite part of the original helicity-5, ordered-colour-0 single-face numerator. The two independent master transports differ by $-3.04138\times10^{-24}-1.46979\times10^{-23}i$ in this value. The propagated bound from the scalar transport is $1.013\times10^{-19}$. The original 23-term and later 24-term partial projections are separate. [Ten canonical contributions by regulator order](fixtures/two-loop-gg-d0409-below215-matched-masters.json) · [Parent numerator, measure and contact-face scope](D0409_E12.md)

| Crossed T1 sector | Source targets | Canonical rows | Independent source equations including master definitions | Proper words before cross-sector merging | CRT primes for proper coefficients |
|---:|---:|---|---:|---:|---:|
| 87 | 243 | 39, 40 | 1,085 | 769 | 408 |
| 151 | 326 | 53, 54 | 1,212 | 903 | 456 |
| 210 | 1 | none | 33 | 29 | 144 |
| 211 | 309 | 68, 69 | 1,538 | 1,046 | 336 |
| 212 | 1 | none | 25 | 24 | 144 |
| 213 | 336 | 70, 71 | 1,119 | 1,024 | 360 |
| 214 | 377 | 72, 73 | 1,356 | 1,003 | 408 |

The positive native edges $e5,\ldots,e11$ map to $\rho_2,\rho_3,\rho_1,\rho_4,\rho_7,\rho_8,\rho_5$ after interchanging $t$ and $\bar t$. Native $e12$ is absent in the denominator of this family. A negative $e12$ power is a numerator insertion in the native routing. The raw directions in each of the five sectors are the scalar corner and an additional $1/\rho_5=1/D_7$. Their multipliers in the published T1 basis are retained with the exact routing and the signs of the square roots. Both transported boundary sources are evaluated through $\epsilon^4$ for the finite result. [Routed normalizations and basis definitions](fixtures/two-loop-gg-d0409-below215-matched-masters.json) · [Exact complex weights for the ten directions](fixtures/two-loop-gg-d0409-below215-master-coefficients.json.gz)

The five searches with canonical directions used 71,064 nonempty ordinary IBP rows each, generated from all seeds with at most two dots, numerator degree five and combined degree six. Their search cap was 1,800,000 forward nonzeros. Sectors 210 and 212 required 2,160 rows each with one dot, degree two and total degree three. Their search cap was 900,000. None reached its cap. The smaller independent row sets in the table suffice to reconstruct the target maps and both signed uncut physical row combinations. [Discovery limits, selected seeds, operators and uncut certificates](fixtures/two-loop-gg-d0409-below215-plans.json.gz)

For each sector the regulator profiles were sampled over three fields with 33 fitting and four verification points per prime. The complex proper coefficients were then lifted to $\mathbb{Q}(\epsilon)$ and tested at two further primes. In sector 87, 20 of 40 distinct regulator-denominator profiles also needed 18 additional primes, reaching 631 CRT bits. All other sector-denominator profiles passed directly in the three discovery fields. The proper-coefficient numerator lifts required 4,306–13,634 CRT bits. In a separate field at $p=1210039931$ and $\epsilon=13/41$, independent differentiation of the signed graph verified all 1,593 in-sector reductions, the original uncut certificates, and all 8,046 entries of the final real/imaginary coefficient vector. [Input, timing and probe metrics](fixtures/two-loop-gg-d0409-below215-campaign.json) · [Independent standard-library replayer](cluster/replay_d0409_lower.py)

Exact addition across the seven parent sectors cancels eight signed words. The 4,023 survivors have 141 distinct monic regulator denominators. The coefficient pole orders require 2,685 raw lower integrals through $\epsilon^0$, 916 through $\epsilon^1$ and 422 through $\epsilon^2$ before further reduction. Of these words, 691 vanish for every tensor numerator by a scaleless massless subintegration. In 487 cases the $l$ denominators are drawn from $l^2$ and $(l+p_1)^2$ with $p_1^2=0$. In 202 cases there is only one translated massless $l$ denominator and in two others only one translated massless $k$ denominator. All words and coefficients remain in the archive. [Packed rational table](fixtures/two-loop-gg-d0409-below215-exact.json.gz) · [Signed scaleless-word list and counts](fixtures/two-loop-gg-d0409-below215-campaign.json)

The ten canonical terms contribute $1.251759815\times10^{-10}-1.724227688\times10^{-10}i$ at $\epsilon^{-4}$. The original 23-term contribution is $0.00041889035920035923+0.045785520380002186i$ at the same order. The on-shell edge-9 increment vanishes there by exact valuation. The status of the complete graph pole remains open while the other integrals and overlapping native contacts are outstanding. Small measured values have been retained. [Pole tracking](fixtures/two-loop-gg-d0409-below215-campaign.json)

## Replay

The standard-library command checks all incoming target maps, uncut certificates and every packed rational coefficient against the original signed graph. Run it from the repository root. [Verification and regeneration script](examples/replay_d0409_lower.sh)

```bash
work=$(mktemp -d)
bash reduction/examples/replay_d0409_lower.sh "$work" verify
```

For the full rational reconstruction and byte comparison, build the pure-CPU examples and use a fresh output directory. Set `T1_BASIS` to the extracted paper ancillary file `anc/T1/basis.m` to repeat the ten physical Laurent convolutions from both boundary sources. The script compares the recomputed physical table with the saved values. [Ordinary Laporta reduction](examples/d0409_lower.rs) · [Regulator reconstruction](examples/d0409_e12/fit215.rs) · [Exact proper-coefficient merge](examples/d0409_lower_merge.rs) · [Physical Laurent convolution](examples/d0409_lower_value.rs)

```bash
cargo build --release --locked --offline -j2 --manifest-path reduction/Cargo.toml \
  --example d0409_lower --example d0409_e12_cut --example d0409_lower_merge --example d0409_lower_value
work=$(mktemp -d)
T1_BASIS=/path/to/anc/T1/basis.m bash reduction/examples/replay_d0409_lower.sh "$work" regenerate
```

## Further massless branch in the restored table

Of the 4,023 restored words, 317 have mask 209. Including their proper sunset daughter reduces their entire signed sum to T1[4]. This adds **−0.19290434132795448 − 21.084816298327645i** at $\epsilon^{-4}$ and **−177802573.69057971 − 118043651.66779531i** at finite order. These 317 weights were generated by the transfer of the other 1,593 integrals. The original 23 terms already contained a separate, directly sourced T1[4] contribution. Combining those 23, the ten newly evaluated canonical directions and the 317-word increment gives $-0.1924854508435781-21.03903077812007i$ at $\epsilon^{-4}$. Further signed terms remain. [Additional signed Laurent increment](fixtures/two-loop-gg-d0409-descendant-209-sunset.json)

The lightlike $p_2$ massless sunset of mask 81 and the translated tadpole or on-shell bubble of masks 193 and 208 are scaleless for every tensor numerator. The surviving proper mask 145 has denominators $D_3,D_6,D_7$. The shifts $K=k+p_1+p_2$ and $L=l+p_1$ give $K^2,L^2,(K+L-p_1-p_2)^2$, so its undotted integral equals $s\,T1[4]/[(1-3\epsilon)(2-3\epsilon)(1-2\epsilon)\epsilon]$. The complete raw reduction has a third-order pole and needs canonical T1[4] through weight four. The singly dotted scalar control $I(0,0,1,0,1,1,2,0,0,0,0)=T1[4]/(s\epsilon^3)$ is verified directly from the combined ordinary equations at every regulator probe. [Exact ordinary IBP coefficients and complete selected row sets](fixtures/two-loop-gg-d0409-descendant-209-ordinary.json.gz)

The 618 ordinary source rows in 209, 799 in 145 and one master definition have rank 1,418 in 1,680 columns. The two signed coefficients required 400 CRT primes and 17,213 regulator attempts, including independent fit controls. Their reconstruction took 18.66 s. An independent standard-library differentiation checks all 317 incoming targets, all 243 possible lower 145 columns, and their true combined physical weights at $p=1210039931,\epsilon=13/41$. The two transported paths differ in the weighted finite part by $-2.20354\times10^{-20}-3.60879\times10^{-20}i$. Direct MPFR gamma evaluations and symmetric Taylor interpolation give a discrepancy of the same size, within the propagated master allowance of $2.95\times10^{-17}$. The remaining 3,015 lower words have since been reduced and convolved with the physical T1 masters. [Complete sector-215 result](D0409_COMPLETE_215.md) [Numerical controls and exact signed prefactors](fixtures/two-loop-gg-d0409-descendant-209-sunset.json) · [Replay source](examples/replay_d0409_sunset.sh)

```bash
cargo build --release --locked --offline -j2 --manifest-path reduction/Cargo.toml \
  --example d0409_e12_cut --example d0409_sunset_value
work=$(mktemp -d)
bash reduction/examples/replay_d0409_sunset.sh "$work"
```
