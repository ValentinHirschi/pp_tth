# Complete direct four-propagator contributions to D0937 and D0496

All direct four-propagator terms of the D0937 and D0496 helicity-11 colour singlets have been integrated through finite order at the archived 500 GeV event. The table gives the signed bare graph contributions with unit couplings, one massive top, $m_t^2=\mu^2=1$, the $+i0$ prescription and measure $d^Dk/(i\pi^{D/2})$ per loop. The light-flavour multiplicity has been factored out. [Individual integrals, graph sums and disjoint sector counts](fixtures/two-loop-gg-fractional-triangle-four-line-physical.json.gz)

| Graph and power | Direct four-line terms | $\epsilon^{-2}$ | $\epsilon^{-1}$ | $\epsilon^0$ |
|---|---:|---:|---:|---:|
| D0937, $n_l^1$ | 2,125 | $19.340731+3.689939i$ | $2.089755-6.826441i$ | $1086.021507+35.194904i$ |
| D0496, $n_l^0$ | 2,237 | $560.846936+885.370967i$ | $6827.761231-16470.923462i$ | $-15501.525553+42848.059102i$ |

Of the 70 occupied four-line sectors, 34 are scaleless and account for 901 D0937 terms and 941 D0496 terms. The 36 surviving sectors comprise eight all-massless sectors, four with a coincident line, eight with a massless pair separated by a null beam and the 16 tabulated here. Those last 16 contribute $798.269479+754.397120i$ for D0937 and $-48321.811395-20002.287961i$ for D0496 at finite order. Each graph has the same 576 scalar requests in those sectors. Across the complete direct graph inputs, the union of the 122 scaleless sectors and the integrated three- and four-line sectors accounts for 3,307 of 11,295 words in D0937 and 3,435 of 11,743 in D0496. Reducing higher sectors generates additional lower-sector terms. [Scaleless and massless sectors](NONPLANAR_MASSLESS_FOUR_LINE.md) · [Coincident sectors](NONPLANAR_COINCIDENT_FOUR_LINE.md) · [Null-separated sectors](NONPLANAR_NULL_PAIR_FOUR_LINE.md)

The symbolic table retains $h=m_H^2/m_t^2$ and all five invariants $(s,t_{13},t_{14},t_{23},t_{24})$. The signed graph sums use their matching archived binary64 event ratio $h=2343056035488559/4503599627370496$. Both an additional 500 GeV scalar evaluation and fixed-mass paper1 use the exact $h=1562500/3003289$ from $m_H=125$ GeV and $m_t=173.3$ GeV. The numerical file contains all 576 scalar Laurent series at all three points. The upstream numerator-fit error is unquantified. Reaccumulation in binary64 shifts the finite contributions of the last 16 sectors by $1.43\times10^{-12}$ and $3.82\times10^{-11}$. Their degree-six fitted terms contribute $-6.89\times10^{-9}+4.04\times10^{-9}i$ and $8.25\times10^{-7}+2.01\times10^{-7}i$, respectively. [Numerical evaluation and signed assembly](cluster/evaluate_fractional_triangle.py)

## Exact tensor reduction and physical integration

The native masks are 85, 86, 90, 101, 105, 106, 149, 150, 154, 165, 169, 170, 212, 216, 228 and 232. Twelve have one massive outer line and four have two. All contain an ordinary massless inner bubble $y^2,(y-x)^2$. In the normalized bubble average,

$$
\langle y^\mu\rangle=\frac{x^\mu}{2},\qquad
4(D-1)\langle y^\mu y^\nu\rangle
=D x^\mu x^\nu-x^2g^{\mu\nu}.
$$

Cancelling either inner denominator leaves a massless tadpole with polynomial numerator. The two outer denominators have shifts $u,v$ and squared masses $m_a^2,m_b^2$. After combining them with $t\in[0,1]$, define $R=(1-t)u+tv$, $z=R^2$ and $m=(1-t)m_a^2+t m_b^2-t(1-t)(u-v)^2$. The symbol $m$ here denotes the effective **squared** mass. For $D=4-2\epsilon$ the required functions are

$$
K_{jn}=(-1)^j\frac{\Gamma(\epsilon)\Gamma(1-\epsilon)^2}{\Gamma(2-2\epsilon)}
\frac{\Gamma(2\epsilon-j)\Gamma(2+j+n-2\epsilon)}{\Gamma(2+n-\epsilon)}
(m-i0)^{j-2\epsilon}
\,{}_2F_1\!\left(2\epsilon-j,\epsilon-j;2+n-\epsilon;\frac{z}{m-i0}\right).
$$

The scalar, vector and rank-two integrals use $K_{00}$, $-R^\mu K_{01}$ and $R^\mu R^\nu K_{02}+g^{\mu\nu}(K_{10}-zK_{02})/D$. Insertions of $x^2$ also require $K_{10},K_{11},K_{20}$. For these six functions the 576 word projectors contain 41,983 nonzero rational coefficient cells over the common denominator $4D(D-1)$. They have degree at most two in $\epsilon$, in $t$ and in total chart degree. Direct tensor algebra supplies the coefficients without reconstruction probes. [Symbolic reduction](cluster/fractional_triangle_four_line.py) · [Portable coefficient table](fixtures/two-loop-gg-fractional-triangle-four-line.json.gz)

For the finite term, the Gauss series beyond degree $j$ in $z/m$ starts at $\epsilon^2$. Partial fractions in its summation index give logarithms and dilogarithms. The quadrature splits $[0,1]$ at real zeros of $m$ and $m-z$. On the physical sheet $\log(m-i0)=\log|m|-i\pi$ for negative $m$. Above the Gauss cut the side of approach follows from $z/(m-i0)$. Numerical point evaluation uses 60 working digits and a 48-point Gauss rule after an eighth-power endpoint substitution on each half interval. These sectors require one-dimensional point integration and no differential-equation boundary transport. [Laurent kernels and quadrature](cluster/fractional_triangle_kernels.py) · [NIST Gauss integral representation](https://dlmf.nist.gov/15.6) · [NIST dilogarithm identities](https://dlmf.nist.gov/25.12)

## Independent checks

| Check | Scope | Largest scaled difference |
|---|---|---:|
| Native tensor contraction | 435,456 exact rational comparisons on 28 charts determining every quadratic in the six coordinates, three pair parameters, three regulators and three radial/longitudinal configurations | 0 |
| Unexpanded hypergeometric formula | 108 Laurent coefficients from complex-regulator samples, including a negative squared mass and a point on threshold | $3.59\times10^{-58}$ |
| Higher quadrature order | 5,184 scalar coefficients at three endpoints using 68 points and a tenth-power substitution | $3.29\times10^{-20}$ |
| Separate signed assembly at higher order | Six signed coefficients at 500 GeV | $5.58\times10^{-21}$ |
| Cancellation of either outer propagator | 288 Laurent coefficients against analytic three-line sunset integrals | $2.98\times10^{-22}$ |
| Reuse on four coincident sectors | 1,296 coefficients of 144 words at three points against the earlier two-master projector | $2.27\times10^{-23}$ |
| Reversed parameter integration | 144 coefficients of all 16 scalar corners at three points | $5.38\times10^{-17}$ |

The last check integrates the logarithm of the Feynman quadratic analytically over the outer-pair parameter. Its imaginary part is $-\pi$ times the length of the interval on which the quadratic is negative. It shares the routed graph and scalar normalization with the producer. Its order of integration and its evaluation of the branch cut are independent. The exact tensor verifier rejects a deliberately changed coefficient sign. Absolute changes in the signed finite terms under numerical refinement were $5.67\times10^{-18}$ and $2.92\times10^{-16}$. [Tensor, pinch and signed controls](cluster/verify_fractional_triangle.py) · [Reversed scalar integral](cluster/fractional_triangle_scalar_check.py) · [Full measurements](fixtures/two-loop-gg-fractional-triangle-four-line-checks.json)

## Combining the two numerators before reduction

The two graph projections supply 1,152 word instances and 576 distinct scalar requests. Starting directly with the two native weight files, the calculation first forms one numerator polynomial per flavour power and sector. It retains $y^2$ and $2x\cdot y$ until that sum is complete. Removing the inner tadpole terms reduces 968 occupied covariant products across the 16 sectors to 648. Tensor reduction of the collected polynomials leaves 160 scalar moments, ten per sector, each weighted separately for $n_l^1$ and $n_l^0$. All 160 moment rows agree exactly, including the regulator coefficients through order two in both complex parts, with the independent contraction of the per-word table. [Direct native numerator projection](cluster/project_fractional_numerators.py) · [Contraction from individual scalar words](cluster/project_fractional_triangle.py) · [Exact moment weights](fixtures/two-loop-gg-fractional-triangle-projected.json.gz)

The local measurements below are medians of three runs at the same archived 500 GeV event. Each method starts with the same decoded native data, derives its reduction in memory, evaluates the same physical-sheet quadrature and returns the same six signed coefficients. Reading and checking the native inputs took a separate 0.381 s. The phase medians and total medians are taken independently.

| Method | Derive and simplify | Point evaluation and signed contractions | Total |
|---|---:|---:|---:|
| Derive and evaluate the scalar words for each graph separately | 1.242 s | 8.559 s | **9.796 s** |
| Derive and evaluate the union of the scalar words once | 0.600 s | 4.310 s | **4.910 s** |
| Combine the native numerators, then reduce the occupied products | 0.108 s to collect, 1.372 s to reduce | 3.926 s | **5.413 s** |

With the symbolic word table already built, the measured point-and-contraction times were 8.413 s for the two separate evaluations, 4.228 s for one shared evaluation and 4.377 s when projecting the word weights onto moments before integration. Exact rational collection is included in the last time. The native-first route can run with only the graph numerators and routing as physics inputs. The generic symbolic word table can be reused at another phase-space point. The native numerator weights used here are specific to the archived point.

On a single UBELIX gratis core the corresponding cold times were 24.057 s per pair of separate graph reductions, 11.747 s for the shared scalar words and 13.293 s collecting the native numerators first. Slurm recorded 54 s for all three methods and the comparisons (job 24658167). A separate direct-numerator job reproduced all 160 exact moment rows and the signed Laurent sums with the individual word tables absent from the staged directory. Slurm recorded 16 s (job 24658148).

For full-amplitude planning, the labelled inventory has 5,678 graphs distributed over 1,915 canonical denominator families, including 656 seven-line and 360 eight-line families before the complete numerator projection. Counting each diagram as an independent reduction would double-count the work observed even in this two-graph example. Conversely, these graphs belong to different flavour powers, so their shared scalar support tests reuse and gives no measurement of cancellations between graphs of the same power. A full runtime estimate needs the surviving integrals and master ranks **after** summing the other projected numerators in their common families, the cost of the five- to eight-line systems and the transport of their master integrals. The quadratic light-flavour coefficient is already complete. The finite single-light and zero-light amplitudes remain open. [Full family inventory](../benchmarks/two-loop-gg-full-family-inventory.json) · [Status by light-flavour power](../TWO_LOOP_LIGHT_FLAVOUR.md)

## Replay and cost boundaries

From the repository root, these commands rebuild the generic table and evaluate all three points, then time the native-numerator and scalar-word methods independently.

```sh
fx=reduction/fixtures
out=$(mktemp -d)
uv run --offline --with mpmath python -B reduction/cluster/replay_fractional_triangle.py "$out/replay"
uv run --offline --with mpmath python -B reduction/cluster/project_fractional_triangle.py \
    "$fx/two-loop-gg-fractional-triangle-four-line.json.gz" \
    "$fx/two-loop-gg-fractional-triangle-four-line-physical.json.gz" "$out/projected.json.gz"
uv run --offline --with mpmath python -B reduction/cluster/project_fractional_numerators.py \
    --benchmark --compare "$out/projected.json.gz"
```

The full local replay took **134.165 s** inside the driver and **134.253 s** for the command. Reading and checking the graph and routing inputs took 0.371 s. Symbolic derivation and simplification took 0.580 s (1.395 s for the whole build subprocess including output). The three scalar point evaluations took 4.196 s at the archived 500 GeV point, 4.154 s at the same invariants with exact rational masses, and 3.449 s at fixed-mass paper1. Both signed contractions and their fit diagnostics took 0.165 s. Independent validation took 120.112 s including subprocess startup. The replay starts with existing native graph weights and chart files, uses the three earlier signed sector groups, and ends after verifying the logical hashes of both outputs. Obtaining the upstream fitted graph weights is outside this interval. [Replay driver](cluster/replay_fractional_triangle.py)

The Slurm script accepts `fractional-native` for the native-input-only run and `fractional-projection` for the three-method benchmark. An independent replay of the full calculation took 134.899 s in the driver and reproduced both archived hashes. The reviewer also tested an interior threshold crossing at $(h,s,t_{13},t_{14},t_{23},t_{24})=(5,7,0,4,0,2)$, where the two quadrature settings agreed to $1.34\times10^{-19}$ scaled over the 576 words. At the three archived kinematic points, zeros of $m(t)-z(t)$ occur only at integration endpoints.

A separate exact rational probe of all 576 projectors at fixed-mass paper1, $t=3/7$ and $\epsilon=1/9$, took 0.272 s including input and output, or 0.424 s including process startup. A separate paper1 scalar evaluation reproduced every archived Laurent coefficient in 3.435 s of point evaluation, 3.500 s including input and output, and 3.693 s for the whole command. The one-core UBELIX gratis replay reproduced both logical hashes in **170.331 s** in the worker, **171 s** in Slurm (job 24656068). [Phase timings, UBELIX accounting and hashes](fixtures/two-loop-gg-fractional-triangle-four-line-checks.json) · [Slurm replay](cluster/massless_four_line.sbatch)
