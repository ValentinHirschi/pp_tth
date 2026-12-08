# Direct three-propagator contributions to D0937 and D0496

At 500 GeV, integrating both loops for every three-propagator term in the archived helicity-11 colour-singlet projection gives the following signed contributions. D0937 supplies one power of the light-flavour count. D0496 supplies its constant term. The fixed heavy species is the top. These are raw bare graph projections with the archived unit couplings and no spin or colour average. [Physical coefficients and sector breakdown](fixtures/two-loop-gg-direct-three-line-physical.json)

| Direct contribution | Words integrated / all direct graph words | Double pole | Simple pole | Finite term |
|---|---:|---:|---:|---:|
| D0937, per $n_l$ | 464 / 11,295 | $-6.94\times10^{-18}$ | $4.0686050+0.9401426i$ | $-1.3343985+26.5028091i$ |
| D0496, per $n_l^0$ | 480 / 11,743 | $0$ | $-370.75163-85.67049i$ | $341.30173-2364.30078i$ |

The numerator source stores binary64 complex weights. The D0937 double pole is at their roundoff scale. Repeating the finite convolution in binary64 shifts the two complex results by $1.87\times10^{-14}$ and $8.03\times10^{-13}$. Grouping by the number of fitted numerator factors gives a larger precision diagnostic. The 80 degree-six words contribute $-1.75\times10^{-9}-1.48\times10^{-9}i$ to the D0937 finite term and $1.03\times10^{-8}-4.94\times10^{-7}i$ to D0496. The largest degree-six weight in the ten surviving sectors is $1.12\times10^{-10}$ for D0937 and $4.84\times10^{-8}$ for D0496 at regulator order zero. The table rounds to digits stable under this comparison. The archived sums retain every fitted word. The full upstream fit error remains open. [Contributions by numerator degree and regulator order](fixtures/two-loop-gg-direct-three-line-fit-sensitivity.json) Each graph still contains higher sectors that can feed additional coefficients into these integrals. Its other helicity and colour projections and the remaining graphs also contribute to the amplitude. [D0937 weights](fixtures/two-loop-gg-d0937-complete-native-physical.json.gz) · [D0496 weights](fixtures/two-loop-gg-d0496-complete-native-physical.json.gz)

## Symbolic reduction

Put $m_t^2=\mu^2=1$, $D=4-2\epsilon$ and use $d^Dk/(i\pi^{D/2})$ per loop without an exponential Euler factor. Use $h=m_H^2/m_t^2$ and the five dimensionless invariants $(s,t_{13},t_{14},t_{23},t_{24})$. The reduction retains all five symbols. Rational endpoint masses are substituted during evaluation. Each native word has unit powers on its three active lines and at most one cancelled propagator or irreducible scalar product in its numerator. There are 480 distinct words across the two input graphs. [Native routing](../benchmarks/two-loop-D0496-D0937-family-scalar-requests.json) · [Symbolic rules](fixtures/two-loop-gg-direct-three-line-sunsets.json.gz)

| Three-line topology | Sectors | D0937 words | D0496 words |
|---|---:|---:|---:|
| Free loop momentum | 4 | 12 | 12 |
| Massless tadpole factor | 32 | 272 | 288 |
| Null massless bubble factor | 4 | 36 | 36 |
| Null massless sunset | 6 | 54 | 54 |
| Timelike three-massless-line sunset | 2 | 18 | 18 |
| Sunset with one massive line | 8 | 72 | 72 |

The first four classes vanish in dimensional regularization, also for polynomial numerators. A single loop momentum direction leaves a polynomial free-loop integral. When two directions occur, independent shifts factor a tadpole or a null massless bubble. Tensor moments of these scale-free factors vanish. When all three directions occur and all masses and the external squared momentum vanish, the sunset and its tensor moments have no invariant scale. An independent check constructs the two Symanzik polynomials from routing determinants and solves the weighted scaling equations for each sector at two rational points.

For the ten surviving sectors orient the three active momenta as $q_l=l+r_l$, $q_k=-k-r_k$ and $q_c=k-l+r_c$. Their sum $Q=r_l-r_k+r_c$ is external. Write $J$ for the unit integral and $Q^\mu V$ for the integral of $q_l^\mu$. Exchange of the identical massless lines and momentum conservation give $\langle q_k^\mu\rangle=\langle q_c^\mu\rangle=Q^\mu(J-V)/2$. In the three-massless-line case $V=J/3$. For a cancelled propagator numerator, subtract the active inverse propagator with the same loop dependence. Its integral vanishes by a massless tadpole. The difference is affine in that loop momentum. This gives $A J+B V$ with exact rational coefficients linear in the invariants, for every regulator value. The 90 words in these sectors per graph all give nonzero scalar integrals at the archived point.

## Scalar integrals and the physical sheet

For one massive line let $z=Q^2/m_t^2$ and write $J=H_0$, $V=H_1$. Integrating the massless bubble and combining it with the massive denominator gives

$$
H_j=
\frac{\Gamma(1-\epsilon)^2\Gamma(1+2\epsilon)}
 {2\epsilon(1-2\epsilon)^2\Gamma(1-2\epsilon)}
\int_0^1 dt\; t^{\epsilon+j-1}(1-t)^{1-2\epsilon}(1-zt-i0)^{1-2\epsilon}.
$$

The finite coefficients follow from integrals of polynomials times $\log(t)$ or $\log(1-zt-i0)$ and the dilogarithm. For $z>1$, $\log(1-z-i0)=\log(z-1)-i\pi$. At $z=1$ the moments use the regular coincident limit. For three massless lines, the scalar is
$-\Gamma(3-D)\Gamma(D/2-1)^3(-Q^2-i0)^{D-3}/\Gamma(3D/2-3)$.
Both massless sunsets use $Q^2=s$. For the eight one-mass sunsets the virtualities are $1$ (twice), the four $t_{ij}$, $s+t_{14}+t_{24}-1$, and $s+t_{13}+t_{23}-1$. [Finite Laurent evaluator](cluster/sunset_integrals.py)

Above threshold the absorptive parts of the finite coefficients are $\pi(\log z-\sinh(\log z))$ for $J$ and $-\pi(z-1)^3/(6z^2)$ for $V$. Both vanish cubically at threshold. The evaluator uses a convergent series for the scalar discontinuity near $z=1$. Checks down to $z-1=10^{-25}$ and at 16-digit working precision measure a maximum relative error of $4.26\times10^{-17}$ across eight scalar and vector cases. [Full-rank and threshold checks](fixtures/two-loop-gg-direct-three-line-reviewed-checks.json)

The first physical endpoint uses the original numerator event's mass ratio $2343056035488559/4503599627370496$. The second uses $h=1562500/3003289$ and the five paper1 coordinates. It provides a second scalar endpoint. When convolving at 500 GeV, each Laurent coefficient includes the positive regulator orders of the original graph weights needed at that order.

## Validation and replay

Exact Cartesian moment tests use eight on-shell external configurations of rational momenta. Their affine kinematic chart matrix has rank seven. Two distinct vector fractions at each point determine both coefficients of every rule. This gives 1,440 exact comparisons. At the same points 32 free-loop rank checks and 416 scalar Symanzik checks reproduce the classifications. Vanishing for polynomial insertions also uses the loop-momentum argument above. An unexpanded hypergeometric evaluation at 16 complex regulator values recovers each scalar Laurent series by Cauchy projection. Applying the same extraction to the full signed graph sums checks their Laurent convolutions through the finite term. Direct Symanzik parameter quadrature checks the unit and both inequivalent vector insertions at spacelike, zero, on-shell and above-threshold virtuality.

Eight canonical masters provide an external comparison. T1[1] and T1[4] check the on-shell massive and timelike massless unit integrals. Six dotted integrals check three other virtualities in the same family. For positive integer powers $a$ on the massive line and $b,c$ on the two massless lines, the validation evaluates

$$
I(a,b,c)=\frac{(-1)^{a+b+c}\Gamma(a+b+c-D)\Gamma(D/2-b)\Gamma(D/2-c)\Gamma(b+c-D/2)}
 {\Gamma(a)\Gamma(b)\Gamma(c)\Gamma(D/2)}
{}_2F_1\!\left(a+b+c-D,b+c-D/2;D/2;z+i0\right).
$$

At the two endpoints, all five weights of the eight masters agree with both boundary transports, 160 comparisons in total. The maximum scaled difference is $7.58\times10^{-27}$. Across the 120 scalar Laurent comparisons (96 unique entries when keeping endpoints distinct, 90 when sharing identical virtualities across endpoints) the maximum scaled difference is $3.22\times10^{-38}$. The 12 direct parameter integrals agree within $5.22\times10^{-27}$. Errors are scaled by the largest of one and the two magnitudes. [500 GeV T1 solutions](../benchmarks/two-loop-D0937-planar-daughters.json) · [Fixed rational-mass T1 solutions](../benchmarks/two-loop-D0937-fixed-mass-paper1-T1.json) · [Published canonical basis and differential equations](https://arxiv.org/abs/2312.08131)

The original local end-to-end replay took **7.893 s** from the stored numerator and comparison inputs. The symbolic rules took 0.0749 s to construct after 0.340 s of input reading and routing checks. Point evaluation took 0.0315 s at 500 GeV and 0.0165 s at fixed-mass paper1. The signed convolution took 0.0154 s. The independent validation process took 6.862 s. A one-core UBELIX gratis replay of the same inputs took 14.769 s in the worker and 17 s in Slurm. Both symbolic and signed physical outputs matched.

From the package root, replay into a new directory. The program compares the rebuilt symbolic JSON and signed output with the archived files and reports phase times. The replay with full-rank and threshold validation took 8.018 s. The scalar evaluation uses analytic continuation directly at the requested point. The symbolic coefficients follow from Lorentz covariance and permutation symmetry, so this calculation uses zero interpolation probes and no fit or reconstruction time. The 16 complex samples are validation costs. [Measured timings and validation](fixtures/two-loop-gg-direct-three-line-checks.json)

```sh
uv run --offline --with mpmath python -B reduction/cluster/replay_three_line_sunsets.py "$(mktemp -d)/replay"
```

The [UBELIX job](cluster/three_line_sunsets.sbatch) reads the same inputs from its submission directory in the mirrored project. Stage the five Python files beside the job in `reduction/cluster/`, both complete native numerator files and the two expected outputs in `reduction/fixtures/`, and the routing and two T1 endpoint files in `benchmarks/`. Supply mpmath 1.4.1 as `mpmath.zip` at the job root and an `inputs_sha256` manifest covering those files.
