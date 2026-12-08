# Four sectors with a massive line and a massless bubble insertion

At 500 GeV the four sectors containing a massless bubble inserted on a massless line have the following signed bare contributions. Each graph has 36 direct numerator words in each sector, for **144 / 144** integrated through finite order. These sectors are disjoint from the previously evaluated four-line sectors with all internal masses zero. The projection is helicity 11, colour singlet, with one massive top species, unit couplings and the raw two-loop measure. [Physical sums, per-sector values and degree sensitivities](fixtures/two-loop-gg-coincident-four-line-physical.json)

| Graph | Double pole | Simple pole | Finite term |
|---|---:|---:|---:|
| D0937, per $n_l$ | $-33.9654901-78.8131568i$ | $64.2607096-327.1700456i$ | $294.9989446-946.6485473i$ |
| D0496, per $n_l^0$ | $1977.23658+4079.23553i$ | $-4448.90143+12325.69072i$ | $-7545.43303+30630.40182i$ |

The fitted degree-six subtotal shifts the finite results by $5.88\times10^{-9}+9.65\times10^{-10}i$ and $-6.87\times10^{-7}-3.38\times10^{-7}i$. Reaccumulating in binary64 moves them by $3.02\times10^{-13}$ and $4.12\times10^{-12}$. All stored numerator terms enter the raw results. The original numerator fit remains the main unquantified precision limit. After these four sectors and the massless results, **24 four-line sectors** with 816 direct D0937 and 864 direct D0496 words remain. Higher propagator sectors can induce additional weights in previously integrated sectors. [Preceding four-line calculation and full scaleless census](NONPLANAR_MASSLESS_FOUR_LINE.md)

## Exact integration

In the shared native routing the two singleton propagators are massless. After integrating them, the effective bubble momentum coincides with the momentum of the other massless propagator. The remaining propagator carries $m_t^2=1$. With the scale $\mu^2=1$, the four virtualities $z=Q^2/m_t^2$ are

| Native mask | $z$ |
|---:|---|
| 89 | $1$ |
| 102 | $s+t_{14}+t_{24}-1$ |
| 153 | $s+t_{13}+t_{23}-1$ |
| 166 | $1$ |

After the massless bubble integration the effective outer massless line has power $1+\epsilon$. For unit numerators, the result in the measure $d^Dk/(i\pi^{D/2})$ per loop with $D=4-2\epsilon$ is
$$
 J(z)=P(\epsilon)\,{}_2F_1(2\epsilon,1+\epsilon;2-\epsilon;z+i0),\qquad
 P(\epsilon)=\frac{\Gamma(2\epsilon)\Gamma(\epsilon)\Gamma(1-\epsilon)^2\Gamma(1-2\epsilon)}
 {\Gamma(2-2\epsilon)\Gamma(2-\epsilon)}.
$$
At $z=1$ Gauss summation yields $J(1)=T_1[1]/[2\epsilon^2(1-2\epsilon)(1-3\epsilon)]$. In the two other sectors the archived event is above threshold. A separate computation integrates the finite Euler-parameter logarithms with an explicit split at $t=1/z$ and the physical $-i0$ on $1-zt$.

For the tensor numerators put $c+d=1$, $v=cd$, $a=vA$, $b=vB$, where $a$ labels the massive line and $b$ the coincident massless line. Then $U=v(1+A+B)$ and $F=v^2 A[A+(1-z)(1+B)]$. These polynomials were verified as affine forms in $h,s,t_{13},t_{14},t_{23},t_{24}$. At $z=1$, $F=v^2A^2$, and each tensor is a rational function of the regulator and kinematic invariants times the scalar corner.

For the off-shell cases set $A=(1+B)T$. The $B$ and $c$ integrations are beta integrals. The remaining $T$ integral is a Gauss hypergeometric function. For a Schwinger monomial $a^i b^j c^k d^l$ with $p$ metric pairings and $r$ powers of $U$ from Gaussian means, its hypergeometric parameters are $(2\epsilon-p,1+\epsilon+r-i;2-\epsilon+p+r)$. All prefactors are rational in $\epsilon$ relative to $P(\epsilon)$. In each off-shell sector the 36 words use 18 integer shifts. These functions form a finite evaluation formula without a claim of minimal master count. Across all four sectors the table contains 584 rational kinematic terms on shell and 2,451 shifted-function terms off shell. All five kinematic invariants remain symbolic. [Exact tensor tables](fixtures/two-loop-gg-coincident-four-line.json.gz) · [Derivation in code](cluster/on_shell_four_line.py)

## Checks and reproduction

Two independent numerator constructions use Gaussian contractions and auxiliary Schwinger-source differentiation. The two on-shell sectors pass 4,032 exact rational comparisons on 28 determining kinematic charts at each of two regulator values. The two off-shell sectors pass 432 independent comparisons covering all 72 tensors at the two physical charts and one with spacelike virtualities, each at two different regulators. The largest scaled difference is $3.46\times10^{-66}$. Unit scalar checks compare the log-integral expansion with unexpanded hypergeometric evaluation. The direct physical graph convolutions agree with assembling the graph at nonzero regulator before Laurent extraction within $1.47\times10^{-38}$ scaled. Both T1[1] boundary transports agree through weight four at both endpoints. [Tensor verifier](cluster/verify_coincident_four_line.py) · [500 GeV T1 data](../benchmarks/two-loop-D0937-planar-daughters.json) · [Fixed rational-mass T1 data](../benchmarks/two-loop-D0937-fixed-mass-paper1-T1.json)

The local replay took **14.885 s** from the stored graph numerators, routing, census and T1 comparison inputs. Symbolic integration took **1.258 s** after 0.386 s for input and routing. No fitted probes or interpolation reconstruction were required. Numerical point evaluation took **4.897 s** at 500 GeV and **4.198 s** at the $h=1562500/3003289$ paper1 point. The physical evaluation uses a 16-point complex-regulator contour of radius 0.0006 for the off-shell Laurent coefficients. The signed 500 GeV contraction took 0.0412 s and the independent tensor-check process took 3.008 s. Graph numerator weights are supplied only at 500 GeV. [Timing and validation receipt](fixtures/two-loop-gg-coincident-four-line-checks.json)

A one-core UBELIX gratis run gave identical symbolic and signed results in 28.820 s in the worker and 30 s in Slurm. The [batch script](cluster/massless_four_line.sbatch) selects this replay with the argument `coincident`. Deliberately changing one on-shell and one off-shell tensor coefficient caused both independent validators to reject the tables.

From the repository root, run the replay in a fresh directory.

```sh
uv run --offline --with mpmath python -B reduction/cluster/replay_coincident_four_line.py "$(mktemp -d)/replay"
```
