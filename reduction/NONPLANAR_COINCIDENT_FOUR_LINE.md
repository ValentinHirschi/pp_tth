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

For the off-shell cases set $A=(1+B)T$. The $B$ and $c$ integrations are beta integrals. The remaining $T$ integral is a Gauss hypergeometric function. For a Schwinger monomial $a^i b^j c^k d^l$ with $p$ metric pairings and $r$ powers of $U$ from Gaussian means, its hypergeometric parameters are $(2\epsilon-p,1+\epsilon+r-i;2-\epsilon+p+r)$. All prefactors are rational in $\epsilon$ relative to $P(\epsilon)$. In each off-shell sector the 36 words use 18 integer shifts. The momentum-space reduction below also expresses these shifted functions in two independent scalar integrals. Across all four sectors the table contains 584 rational kinematic terms on shell and 2,451 shifted-function terms off shell. The Higgs mass ratio $h=m_H^2/m_t^2$ and all five scattering invariants remain symbolic. [Exact tensor tables](fixtures/two-loop-gg-coincident-four-line.json.gz) · [Derivation in code](cluster/on_shell_four_line.py)

## Checks and reproduction

Two independent numerator constructions use Gaussian contractions and auxiliary Schwinger-source differentiation. The two on-shell sectors pass 4,032 exact rational comparisons on 28 determining kinematic charts at each of two regulator values. The two off-shell sectors pass 432 independent comparisons covering all 72 tensors at the two physical charts and one with spacelike virtualities, each at two different regulators. The largest scaled difference is $3.46\times10^{-66}$. Unit scalar checks compare the log-integral expansion with unexpanded hypergeometric evaluation. Changing the order of the graph convolution and Laurent extraction gives a maximum scaled difference of $1.46\times10^{-38}$ at the stored 38-digit precision. The two assemblies share the off-shell regulator samples. Both T1[1] boundary transports agree through weight four at both endpoints. [Tensor verifier](cluster/verify_coincident_four_line.py) · [500 GeV T1 data](../benchmarks/two-loop-D0937-planar-daughters.json) · [Fixed rational-mass T1 data](../benchmarks/two-loop-D0937-fixed-mass-paper1-T1.json)

The local replay took **14.885 s** from the stored graph numerators, routing, census and T1 comparison inputs. Symbolic integration took **1.258 s** after 0.386 s for input and routing. No fitted probes or interpolation reconstruction were required. Numerical point evaluation took **4.897 s** at 500 GeV and **4.198 s** at the $h=1562500/3003289$ paper1 point. The physical evaluation uses a 16-point complex-regulator contour of radius 0.0006 for the off-shell Laurent coefficients. The signed 500 GeV contraction took 0.0412 s and the independent tensor-check process took 3.008 s. Graph numerator weights are supplied only at 500 GeV. [Timing and validation receipt](fixtures/two-loop-gg-coincident-four-line-checks.json)

A one-core UBELIX gratis run gave identical symbolic and signed results in 28.820 s in the worker and 30 s in Slurm. The [batch script](cluster/massless_four_line.sbatch) selects this replay with the argument `coincident`. Deliberately changing one on-shell and one off-shell tensor coefficient caused both independent validators to reject the tables.

From the repository root, run the replay in a fresh directory.

```sh
uv run --offline --with mpmath python -B reduction/cluster/replay_coincident_four_line.py "$(mktemp -d)/replay"
```

## Two-master reduction of all 144 tensors

At nonzero $z$ each word in these four sectors reduces to the undotted four-line integral $I_0$ and the one-mass sunset $I_1$ at the same virtuality. At $z=1$ only one master is independent. The signed graph sums agree with the parameter calculation at all 38 stored digits. The original binary64 graph coefficients limit their physical precision. [Symbolic projector](fixtures/two-loop-gg-coincident-two-master.json.gz) · [Integrated masters and graph sums](fixtures/two-loop-gg-coincident-two-master-physical.json)

Shift the inner massless bubble denominators to $y^2,(y-x)^2$. Write $w=x^2$ and the remaining massive denominator as $(x+Q)^2-1$, with $Q^2=z$. Cancelling one bubble line produces a scaleless tadpole, also with a polynomial numerator. Cancelling the massive line leaves an outer integral without a scale. These identities allow $y^2=(y-x)^2=0$ and $2x\cdot Q=1-z-w$ inside the tensor reduction. A single numerator factor reduces to $c+bw+x\cdot X+y\cdot Y$. The inner mean is $x/2$ and its covariance is $(x^\mu x^\nu-wg^{\mu\nu})/[4(D-1)]$.

For $d=D-1$, set $a=(1-z-w)/(2z)$, $u=w-za^2$, $L=X+Y/2$ and $A=c+bw+aQ\cdot L$. Use $V\cdot_{\perp}W=V\cdot W-(Q\cdot V)(Q\cdot W)/z$. The outer average of two factors is

$$
 A_1 A_2 + \frac{u}{d}\,L_1\cdot_{\perp} L_2
 +\frac{a^2(Q\cdot Y_1)(Q\cdot Y_2)-wY_1\cdot Y_2}{4d}
 +\frac{u}{4d^2}\,Y_1\cdot_{\perp}Y_2.
$$

This is a polynomial through $w^2$. With $I_k$ the four-line integral weighted by $w^k$, the two outer total derivatives along $x$ and $x+Q$ give

$$
 (3-3\epsilon)I_2=(1+z)(3-4\epsilon)I_1+\epsilon(1-z)^2 I_0,\qquad
 I_1(1)=\frac{2(1-4\epsilon)}{2-3\epsilon}I_0(1).
$$

All coefficients are rational in $h$, the five invariants and $D$. The transverse projector needs $z\ne0$. The original parameter formula covers $z=0$. A separate Passarino–Veltman audit of the parameter calculation found the same two-master recurrence and checked the physical branch with a deformed-contour integral. [Projector and exact rational probe](cluster/project_bubble_tensors.py) · [Term-by-term comparison with the parameter reduction](cluster/verify_bubble_projector.py)

### Reconstruction from published boundary values

Let $F=\epsilon^2(1-2\epsilon)(1-3\epsilon)$. For the on-shell masks, $FI_0=T_1[1]/2$. For the two off-shell masks choose the crossing in which $z=1+h+v_{12}$. The scalar relations are

$$
 FI_0=\frac{T_1[2]}2-\frac{T_1[3]}z,\qquad
 (2-3\epsilon)\epsilon^2 I_1=(2-7\epsilon-\epsilon z)\epsilon^2 I_0
 +\frac{2(1-z)}{(1-2\epsilon)z}\,T_1[3].
$$

For the second identity, dotting one inner massless line gives the factor $-(D-3)/w$. With $J_a=\int w^a/D_m$ and $K_a=\int w^a/D_m^2$ after the bubble integration, the two outer identities are $2K_a=(D+a-2)J_a+a(1-z)J_{a-1}$ and $K_{a+1}=(D+2a-1)J_a-(1-z)K_a$. Substitution at $a=-1-\epsilon,-\epsilon$ relates $I_1$ to $I_0$ and the published $T_1[3]=\epsilon^2z\,S_{221}$, with $S_{221}$ carrying dots on the massive and one massless line. The sunset $I_1$ enters here as a master in the four-line reduction. The 144 direct input words are disjoint from the earlier direct three-line terms.

Mask 153 uses the existing top crossing. For mask 102, exchanging the outgoing top labels in the *scalar* input supplies the complementary virtuality. The signed numerator weights stay at the original event. At each endpoint the published 38-master differential system was integrated separately from $s_4$ and $s_0$. We use rows 1, 2 and 3. Both transport solutions reproduce both scalar masters through weight four at every distinct virtuality, giving 120 comparisons. All 1,728 per-word Laurent comparisons pass across the two endpoints, through finite order. The maximum scaled difference for an individual tensor coefficient is $6.06\times10^{-28}$. At 500 GeV the largest absolute finite difference from the gamma-function and Euler-integral calculation is $2.50\times10^{-25}$ for D0937 and $1.18\times10^{-23}$ for D0496. The signed residuals use 80-digit analytic sums. Their rounding to the original 38 stored digits is checked separately. The revised check takes 2.560 s including startup, validates both boundary labels and sheets, and checks the on-shell canonical anchor at the complementary crossing in 20 additional comparisons. The scalar estimates group all coefficients of each shared master and weight. [Complementary crossing and boundary inputs](fixtures/two-loop-gg-coincident-crossed-T1.json) · [Signed values per boundary and uncertainty propagation](fixtures/two-loop-gg-coincident-two-master-T1-checks.json)

### Reproduction costs

| Local calculation | Wall time |
|---|---:|
| Read inputs and build symbolically (in process), and full build subprocess including gzip | 0.372 s + 0.0337 s, 0.525 s total |
| One exact rational probe of all 144 words, including output (in process / full subprocess) | 0.0163 s / 0.128 s |
| Validate against the parameter representation, including process startup | 7.070 s |
| Evaluate all 144 words at 500 GeV and fixed-mass paper1 | 0.190 s and 0.207 s |
| Signed 500 GeV convolution | 0.0412 s |
| Local projector replay from inputs through probe, parameter validation, signed evaluation and hash checks | **8.658 s** |
| Generate both complementary T1 transports for each endpoint | 56.822 s and 20.528 s |
| Reassemble and check all tensor and signed results from existing T1 files | 2.198 s |

The scalar reduction follows directly from tensor projection and integration by parts. It requires zero interpolation or reconstruction probes. The timed rational probe evaluates the finished table. The parameter check comprises 648 exact on-shell comparisons, 648 off-shell comparisons at noninteger $D$, and 864 individual Laurent comparisons. The signed evaluator also reads the earlier signed parameter result for comparison. The 8.658 s projector replay excludes the independent T1 work. Its starting inputs include the native graph files and the earlier parameter table. The complementary T1 calculation uses the existing original-crossing files and a built release executable. It took **77.366 s** after a separate 1,009.594 s worker wait. Both crossing runs include preparation, integration and I/O. The earlier 18-function route took 4.897 s and 4.198 s for point evaluation. A one-core UBELIX gratis job reproduced the two projector outputs in **20.707 s** in the worker and **23 s** in Slurm. [Stage timings, cluster receipt and output digests](fixtures/two-loop-gg-coincident-two-master-checks.json)

Each call to `point` writes the individual Laurent coefficients for all 144 words at the supplied chart. At fixed-mass paper1, the timed CLI took 0.377 s externally and 0.228 s after interpreter and import startup, including table reading and output. The two massive propagators in the parent routing have unit squared mass.

```sh
uv run --offline --with mpmath python -B reduction/cluster/replay_coincident_four_line.py --projector "$(mktemp -d)/replay"
uv run --offline --with mpmath python -B reduction/cluster/project_bubble_tensors.py probe reduction/fixtures/two-loop-gg-coincident-two-master.json.gz --chart=5/9,37,-26,-6,-13/2,-15 --epsilon=1/9 --output /tmp/ttH-four-line-coefficients.json
uv run --offline --with mpmath python -B reduction/cluster/project_bubble_tensors.py point reduction/fixtures/two-loop-gg-coincident-two-master.json.gz --chart=1562500/3003289,778/21,-376063/14448,-159/25,-103/16,-134237/8925 --output /tmp/ttH-paper1-144-tensors.json
uv run --offline --with mpmath python -B reduction/cluster/verify_bubble_projector_T1.py
```

To regenerate the complementary transports, build `master_bank` in release mode and supply the published T1 ancillary directory. The transport script stores both full 38-master runs and the three-row file used by the check. [Transport script](cluster/transport_coincident_crossings.py) · [Published differential equations and boundary conventions](https://arxiv.org/abs/2312.08131)

```sh
python -B reduction/cluster/transport_coincident_crossings.py /tmp/ttH-four-line-crossings checks/oracle/two-loop/2312.08131v2/anc
uv run --offline --with mpmath python -B reduction/cluster/verify_bubble_projector_T1.py --crossed /tmp/ttH-four-line-crossings/two-loop-gg-coincident-crossed-T1.json
```
