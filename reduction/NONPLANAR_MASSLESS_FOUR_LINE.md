# Four massless propagators in the D0937 and D0496 singlet projections

Every direct four-massless-propagator word in the 500 GeV helicity-11 colour singlet has been integrated through the finite term. The table gives the two signed bare graph contributions per indicated light-flavour power with one massive top species. It uses $d^Dk/(i\pi^{D/2})$ per loop, $D=4-2\epsilon$, $m_t^2=\mu^2=1$, the physical $+i0$ prescription and unit couplings. [Signed results, all sector contributions and input precision checks](fixtures/two-loop-gg-direct-four-line-massless-physical.json)

| Graph | Direct massless four-line words | Words in the eight surviving sectors | Double pole | Simple pole | Finite term |
|---|---:|---:|---:|---:|---:|
| D0937, $n_l^1$ | 466 | 264 | $-11.476114-13.284490i$ | $97.544880-55.278062i$ | $-10.6039361+159.8473776i$ |
| D0496, $n_l^0$ | 530 | 288 | $-1115.21298-24.23609i$ | $2220.29715-6009.65109i$ | $12672.0869+17436.3105i$ |

The direct numerator coefficients in this table belong to one archived event. The scalar rules retain $h=m_H^2/m_t^2$ and all five kinematic invariants. The external top and Higgs still enter the numerators of the four-massless-propagator sectors. The second scalar endpoint uses the exact mass ratio $1562500/3003289$ and the five paper1 coordinates. It has no signed graph weights. Direct terms in four-line sectors containing a massive propagator, and terms induced by higher-sector reductions, contribute further to each graph. [D0937 numerator](fixtures/two-loop-gg-d0937-complete-native-physical.json.gz) · [D0496 numerator](fixtures/two-loop-gg-d0496-complete-native-physical.json.gz)

The finite contribution from stored degree-six numerator terms is $9.79\times10^{-10}+5.38\times10^{-9}i$ in D0937 and $-3.43\times10^{-7}+1.05\times10^{-6}i$ in D0496. Summing the same fitted weights in binary64 shifts the results by $1.85\times10^{-13}$ and $7.42\times10^{-11}$ respectively. The first diagnostic measures the effect of retaining an entire small-coefficient group. The second measures summation sensitivity. The 56 degree-five D0937 words also have small order-$\epsilon$ weights. Their contribution at finite order is $-6.06\times10^{-10}-3.35\times10^{-10}i$. The uncertainty of the original numerator fit remains open.

## Scaleless sectors across the full graphs

The 247 occupied line sets of the native family include **122 scaleless sectors**. This removes 1,993 of 11,295 direct words for D0937 and 2,049 of 11,743 for D0496. The census retains the exact scaling weights and a momentum-space reason for each zero. [Complete certificates and per-sector word counts](fixtures/two-loop-gg-d0937-d0496-scaleless.json)

| Number of propagators | Occupied sectors | Scaleless sectors | D0937 zero words | D0496 zero words |
|---:|---:|---:|---:|---:|
| 2 | 28 | 28 | 28 | 28 |
| 3 | 56 | 46 | 374 | 390 |
| 4 | 70 | 34 | 901 | 941 |
| 5 | 56 | 12 | 588 | 588 |
| 6 | 28 | 2 | 102 | 102 |
| 7 | 8 | 0 | 0 | 0 |
| 8 | 1 | 0 | 0 | 0 |

The generic Symanzik polynomials have 20 terms in $U$ and 32 in $F$. Their coefficients are affine in the six chart coordinates. Seven independent symbolic coefficient evaluations and two archived endpoints give 1,080 exact comparisons with direct completion of the square. The supports agree for both rational masses and both endpoint charts. Thirteen sectors have a free loop direction. For the other 109 zero sectors a rational vector $w$ satisfies $\sum_i w_i\alpha_i\partial_i(U+F)=U+F$. Seventy-two sectors factor a massless tadpole and 27 factor a massless null bubble. The remaining ten admit loop translations after which only one null beam occurs. In all these cases a polynomial numerator can be expanded in tensor moments of the scale-free loop integrals. Those moments vanish in dimensional regularization.

Together with the ten surviving three-line sunsets, this gives disjoint direct contributions for 2,347 D0937 words and 2,427 D0496 words. This leaves 960 D0937 and 1,008 D0496 words in 28 four-line sectors containing a massive line. A subsequent integration covers 144 words in four of those sectors for each graph. [Massive four-line contributions](NONPLANAR_COINCIDENT_FOUR_LINE.md) [Three-line signed results](NONPLANAR_THREE_LINE.md)

## Analytic tensor reduction

There are 15 ways to keep four of the six massless propagators. Seven give scaleless integrals. Each remaining sector has two lines with the same loop direction. Assign them parameters $a,b$ and the two other lines $c,d$. In the Cheng–Wu gauge $c+d=1$, let $v=c(1-c)$ and set $a=vA$, $b=vB$. The two Symanzik polynomials become

$$
 U=v(1+A+B),\qquad F=(-s-i0)v^2\psi(A,B),
 \qquad
 \psi\in\{AB,A,B,A(B+1),B(A+1)\}.
$$

Completing the square in the two loop momenta supplies the mean of each momentum and the metric pairings for ranks through four. If $M$ denotes the two-loop quadratic form and $b_i$ its linear shift, the mean is $-M^{-1}b$. A metric pairing supplies $-\operatorname{adj}(M)/2$ and a dimension shift. For $p$ pairings and $r$ powers of $U$ in the remaining mean denominators, a parameter monomial $a^i b^j c^k d^l$ gives three ordinary beta integrals. With $K=2+2p+r-3\epsilon$, $L=p-2\epsilon$ and $H=i+j-r-\epsilon$, the first is $\mathrm B(k+H+1,l+H+1)$. The other two integrate $A^i B^j(1+A+B)^{-K}\psi^L$ on the positive quadrant. Continuation from the beta integrals supplies the dimensionally regularized moments.

All gamma-function arguments differ by integers from their scalar-corner arguments in the same sector. Their ratios reduce to rational functions of $\epsilon$. Each of the **288 distinct surviving-sector numerator words** therefore reduces to its scalar corner times a polynomial through degree two in the six chart coordinates with rational coefficients in $\epsilon$. The 1,362 nonzero kinematic coefficients have regulator numerators of degree at most three. Their possible denominator roots are $2/3$, $1$, and $3/2$. All are regular at $\epsilon=0$. Only $s$ appears in the scalar corners themselves. [Exact coefficient table](fixtures/two-loop-gg-direct-four-line-massless.json.gz) · [Symbolic integration](cluster/build_massless_four_line.py)

## Independent checks and timing

A second numerator calculation introduces auxiliary Schwinger parameters for each inserted scalar product. It differentiates $U^{\nu-n-D/2}F^{n-\nu}$ with $\nu=2\epsilon$ and $n=0,1,2$ insertions, then integrates the resulting parameter monomials. This checks a different derivation from the Gaussian Wick contractions. All **16,128** rational comparisons pass at $\epsilon=3/11,-2/13$, using 28 chart points at each regulator that determine every polynomial through degree two in six variables. The two regulator values are holdouts for the explicit all-$D$ formulas. [Symanzik derivative verifier](cluster/verify_massless_four_line.py)

Independently integrating the two singleton lines as a bubble leaves a one-scale outer bubble or triangle with propagator power $\epsilon$. At 16 complex regulator values this verifies all eight scalar corners through $\epsilon^0$ at each endpoint. Reassembling the graph sums before Cauchy extraction reproduces all six signed Laurent coefficients with maximum scaled difference $2.57\times10^{-38}$. Native mask 23 maps to T1 sector 89. Its unit corner multiplied by $(1-3\epsilon)(1-2\epsilon)\epsilon^2$ reproduces T1[20] through weight four from both boundary transports at each endpoint, with maximum scaled difference $1.08\times10^{-28}$. [500 GeV comparison data](../benchmarks/two-loop-D0937-planar-daughters.json) · [Fixed rational-mass comparison data](../benchmarks/two-loop-D0937-fixed-mass-paper1-T1.json) · [Published scalar masters](https://arxiv.org/abs/2312.08131)

Both transported boundary solutions also reproduce the complete signed massless result. For native masks 23 and 43, $\epsilon^2(1-2\epsilon)(1-3\epsilon)I=T_1[20]$. For masks 27 and 39 the right-hand side is $-T_1[4]$, and for 30, 45, 53 and 58 it is $+T_1[4]$. These relations give 160 mask-level comparisons through weight four across both endpoints and boundaries. They use 60 comparisons by distinct outer geometry and 40 distinct transported master entries. The largest scaled difference is $1.76\times10^{-28}$. Substitution in all 264 and 288 nonzero-sector words reproduces the two finite signed sums within $4.21\times10^{-26}$ and $2.38\times10^{-24}$ in absolute value. The propagated scalar error estimates combine the coefficients of each shared master before taking their magnitude. The revised check recomputes unrounded analytic sums at 80 digits, verifies their archived 38 digits separately, and took 0.989 s from the two existing transport files. [Per-boundary signed results and scalar estimates](fixtures/two-loop-gg-direct-four-line-massless-T1.json) · [Reproduction script](cluster/verify_massless_four_published.py)

The local replay took **11.033 s** including input reading, the full scaleless census, symbolic integration, exact checks, two physical endpoints and signed convolution. Symbolic integration and rational simplification took **1.767 s** with zero fitted probes. The exact independent verifier took 5.786 s as a process. Point evaluation took 0.0656 s at 500 GeV and 0.0584 s at fixed-mass paper1. Signed graph contraction and the degree-subtotal diagnostics took 0.0872 s. The 16 regulator samples are a validation cost. No interpolation or reconstruction is needed for the symbolic table. Timings start from the two archived native numerators and existing T1 comparison inputs. [Timing receipt](fixtures/two-loop-gg-direct-four-line-massless-checks.json)

The one-core UBELIX gratis replay gave the same three file digests and both finite sums. The worker took 22.431 s and Slurm recorded 34 s. The [batch script](cluster/massless_four_line.sbatch) uses the staged project inputs from the submission directory and validates their hashes before running.

From the repository root, replay into a new directory.

```sh
uv run --offline --with mpmath python -B reduction/cluster/replay_massless_four_line.py "$(mktemp -d)/replay"
```
