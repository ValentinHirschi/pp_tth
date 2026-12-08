# Triangle reduction and two integrated scalar words in T1 sector 126

The analytic inner-loop reduction covers **532/532 D0937 single-light and 533/533 D0496 zero-light requests** selected by the 500 GeV helicity-11 singlet projection. The two graphs share 105 distinct inner numerators and propagator-power combinations in native sector 222. Each reduces to a pair of scalar bubble functions, with a regular one-bubble limit when their arguments coincide. The five external scattering invariants remain symbolic at $m_t^2=1$ and $m_H^2/m_t^2=1562500/3003289$. The unit scalar word and the same word weighted by $Z=\ell\cdot p_2$ have been integrated through both loops. [Inner table](fixtures/two-loop-gg-s126-complete-inner.json.gz) · [Inner validation](fixtures/two-loop-gg-s126-complete-inner-checks.json) · [Signed two-word results](fixtures/two-loop-gg-s126-two-word-physical.json)

The source counts combine 110 D0937 or 111 D0496 native contact integrals with 457 daughters of mask 223. There are 35 shared labels in each union. Another seven-line sector, mask 254, has 327 and 331 raw requests respectively. Its subsequent reduction can supply additional integrals in this sector.

## Scalar triangle

The scalar subset contains 56 single-light and 57 zero-light requests. They use seven triangle propagator-power triples. [Scalar rules and original target list](fixtures/two-loop-gg-s126-scalar-triangle.json)

Let $P=p_1+p_2$, $q=k-l+p_2$ and $p_2^2=0$. The three inverse propagators are $A=(q-p_2)^2$, $B=q^2$ and $C=(q+l-P)^2$. Write $x=-(l-p_1)^2-i0$, $y=-(l-P)^2-i0$, $D=4-2\epsilon$, and define the two-point function in the raw loop measure by

$$
B_{11}(x)=\frac{\Gamma(\epsilon)\Gamma(1-\epsilon)^2}{\Gamma(2-2\epsilon)}x^{-\epsilon}.
$$

The undotted triangle gives

$$
I_{111}=\frac{2\epsilon-1}{\epsilon}\,
         \frac{B_{11}(x)-B_{11}(y)}{x-y}.
$$

The coincident limit is $(1-2\epsilon)B_{11}(x)/x$. This limit matters inside the outer integral where the two scales can approach each other. All seven rules have an explicit coincident expression. The original spectator powers, including numerator powers of $D_1$ and $Z=l\cdot p_2$, multiply each result. The five external scattering invariants remain free.

For powers $(a,b,c)$, put $N=a+b+c$ and $\nu=N-D/2$. Setting the Feynman parameters to $((1-z)t,(1-z)(1-t),z)$ gives

$$
I_{abc}=\frac{(-1)^N\Gamma(\nu)\,\mathrm B(c-\nu,a+b-\nu)}
{\Gamma(a)\Gamma(b)\Gamma(c)}
\int_0^1 dt\,t^{a-1}(1-t)^{b-1}\,[y+t(x-y)]^{-\nu}.
$$

Expanding the polynomial in $t$ and integrating each power gives rational coefficients multiplying $B_{11}(x)$ and $B_{11}(y)$. The equal-scale integral follows by setting $x=y$ before integration. These expressions extend from the convergence domain by analytic continuation.

Three independent ordinary integration-by-parts identities per triangle yield 42 identically vanishing rational coefficient residuals. Direct numerical integration of both Feynman parameters tests Euclidean, complex and coincident scales at a convergent noninteger regulator. The largest scaled difference among 21 tests at 62 decimal places was $1.76\times10^{-60}$ or smaller. The symbolic rules took 0.043 s to build, exact IBP validation took 0.760 s, and quadrature took 0.615 s. One complete process, including reading the two graph sources, starting Python and writing the output, took 2.36 s. There is no kinematic interpolation in this calculation. [Analytic reduction and independent checks](cluster/reduce_s126_scalar_triangle.py)

```sh
uv run --offline --with sympy --with mpmath python -B \
  reduction/cluster/reduce_s126_scalar_triangle.py --timings /tmp/s126-times.json \
  > /tmp/s126-scalar.json
cmp /tmp/s126-scalar.json reduction/fixtures/two-loop-gg-s126-scalar-triangle.json
```

## First tensor moment

There are 49 requests containing $k\cdot p_t$, 49 containing $k\cdot p_{\bar t}$ and 15 containing $k^2$ in each graph. Write $r=l-P$. Feynman parametrization of the shifted loop gives $\langle q^\mu\rangle=p_2^\mu u+r^\mu v$, where the brackets denote the original triangle integral with the indicated numerator. The parameter weights are $+\alpha_A$ and $-\alpha_C$. In the raw loop measure this gives

$$
u=-a I^{D+2}_{a+1,b,c},\qquad v=c I^{D+2}_{a,b,c+1},\qquad
\frac{B_{11}^{D+2}(x)}{B_{11}^{D}(x)}=-\frac{x}{2(3-2\epsilon)}.
$$

For each external vector $E$, use $\langle k\cdot E\rangle=(l-p_2)\cdot E\, I_{abc}+p_2\cdot E\,u+r\cdot E\,v$. Also $k^2=C+2k\cdot p_1$, since $C=(k-p_1)^2$ and $p_1^2=0$. When cancelling $C$ removes the line, the remaining on-shell massless bubble is scaleless. All seven rules include the coincident-scale limit. The table lists every signed native target and the rational coefficients of both bubbles. [First-moment rules and signed targets](fixtures/two-loop-gg-s126-vector-triangle.json)

Contractions with $p_2$ and $r$ independently gave 28 exact coefficient identities. Direct integration of the parameter-weighted vector yielded 42 checks at Euclidean, complex and coincident scales. The largest scaled difference was $3.10\times10^{-62}$ at 62 decimal places. A complete run from the two stored projections took 2.49 s, including 0.48 s to select the inputs, 0.26 s to build the rules, 0.20 s for the exact checks and 1.12 s for quadrature. Neither subintegration uses interpolation. The higher inner numerators have 147, 156 and 60 requests of degrees two, three and four in $(k^2,k\cdot p_t,k\cdot p_{\bar t})$ per graph. [Implementation and independent vector checks](cluster/reduce_s126_vector_triangle.py)

```sh
uv run --offline --with sympy --with mpmath python -B \
  reduction/cluster/reduce_s126_vector_triangle.py --timings /tmp/s126-vector-times.json \
  > /tmp/s126-vector.json
cmp /tmp/s126-vector.json reduction/fixtures/two-loop-gg-s126-vector-triangle.json
```

## Tensor numerators through degree four

For $L=l-p_2$, the shifted mean of $k$ is $L+\alpha_A p_2-\alpha_C r$. Expand $(k^2)^t=(C+2k\cdot p_1)^t$ first. Whenever the entire $C$ denominator disappears, the remaining massless on-shell bubble with polynomial numerator is scaleless. In the other terms, contract the remaining vectors against the mean and pair the centred loop momenta with the metric. For a term with $m$ metric pairs and $i,j$ powers of $\alpha_A,\alpha_C$, put $d=m+i+j$. Its kernel before multiplying the dot products is

$$
\frac{(-1)^d (a)_i(c)_j}{2^m}\,I^{D+2d}_{a+i,b,c+j},\qquad
\frac{B_{11}^{D+2d}(z)}{B_{11}^{D}(z)}
=\frac{(-z)^d}{2^d\prod_{h=0}^{d-1}(3-2\epsilon+2h)} .
$$

Here $(a)_i$ denotes a rising factorial. The sign from $-\alpha_C r$ is in the integer weight of the table. The scalar divided difference above supplies both bubble coefficients with $\epsilon$ shifted to $\epsilon-d$. Its equal-scale formula applies directly at $x=y$. This gives 118 distinct kernels and 1,710 sparse terms over the 105 rules. Each target retains its original outer signed propagator and ISP powers. For an outer-loop sample the evaluator takes $l^2,l\cdot p_1,l\cdot p_2,l\cdot p_t,l\cdot p_{\bar t}$ in units of $m_t^2$. [Table builder and rational evaluator](cluster/reduce_s126_tensor_triangle.py)

An independent calculation projects $q$ onto $p_2,r$ and averages the transverse products in $D-2$ dimensions. It keeps $k^2=B+2q\cdot L+L^2$, and replaces $2q\cdot p_2$ and $2q\cdot r$ by $B-A$ and $C-B+y$. Two ordinary momentum-space divergences give a tridiagonal system for the resulting scalar integrals. Dotted bubbles and their numerator pinches supply its boundaries. At three rational regulator and kinematics combinations, both bubble coefficients agreed exactly for every rule (630 comparisons). Flipping the transverse metric sign changed 82 of the 105 rules at each point. All 105 equal-scale limits also passed. Varying $s,t_{13},t_{14},t_{23},t_{24}$ individually changed 210, 124, 124, 124 and 124 of the 210 coefficient entries in the physical external chart. [Independent tensor and momentum-space IBP verification](cluster/verify_s126_tensor_triangle.py)

One local process built the compressed symbolic table from the two stored graph projections in 0.887 s. Selecting the sources took 0.503 s and assembling the symbolic rules took 2.36 ms. Independent validation in a fresh process took 1.175 s. A third process evaluated the 210 rational coefficients at the paper1 external invariants, the fixed mass ratio and a specified outer-loop sample in 0.100 s. The full sequence took **2.163 s**. No probe fitting or interpolation enters this construction. The timed evaluation concerns the inner integrand. The physical 38-master T1 transport has a separate measurement. [Physical transport at the fixed mass](NONPLANAR_MASK223.md)

```sh
work=$(mktemp -d)
python -B reduction/cluster/reduce_s126_tensor_triangle.py build "$work/inner.json.gz" \
  --timings "$work/build.json"
cmp "$work/inner.json.gz" reduction/fixtures/two-loop-gg-s126-complete-inner.json.gz
python -B reduction/cluster/verify_s126_tensor_triangle.py "$work/inner.json.gz"
python -B reduction/cluster/reduce_s126_tensor_triangle.py evaluate "$work/inner.json.gz" -- \
  1/5 778/21 -376063/14448 -159/25 -103/16 -134237/8925 -3 2 -5 3/2 -7/3
```

The complete tensor builder, its independent checker and point evaluator use the Python standard library. A second replay on one UBELIX EPYC core in the gratis account regenerated the symbolic table and all 210 rational point coefficients byte for byte after decoding the table. Build, validation and evaluation took 0.976, 1.463 and 0.100 s, respectively. The worker measured 2.541 s end to end and Slurm recorded 5 s including the job environment and input verification. Using the same portable driver locally took 2.034 s. The record includes all ten input hashes, all 630 exact comparisons and both output digests. [Local and UBELIX measurements](fixtures/two-loop-gg-s126-ubelix.json) · [Batch script](cluster/s126_inner.sbatch)

```sh
python -B reduction/cluster/replay_s126_tensor_triangle.py "$work/fresh" > "$work/receipt.json"
```

## Eliminating the outer numerator and evaluating two complete integrals

The lightlike external leg gives $x-y=s-2Z$, where $s=(p_1+p_2)^2$. For a shifted scalar kernel put $D'=D+2d$. Integrate the derivative of $t^{a-1}(1-t)^{b-1}[y+t(x-y)]^{D'/2-a-b-c+1}$ from zero to one and include the beta and gamma prefactors above. The endpoint at $a=1$ or $b=1$ gives a pinched bubble. For $w>0$ the resulting recurrence is

$$
Z^w I^{D'}_{abc}
=\frac{s}{2}Z^{w-1} I^{D'}_{abc}
+\frac{D'-a-b-c}{D'-2a-2b}Z^{w-1}
\left(I^{D'}_{a-1,b,c}-I^{D'}_{a,b-1,c}\right).
$$

Each step lowers $w$ by one. The recurrence retains both signed daughters, all spectator powers and the external dot products in the tensor reduction. It eliminates explicit $Z$ on the full triangle for the 393 affected words in each graph. The 559 requested kernel and $Z$ combinations share 769 nodes. They end in 109 full-triangle kernels at $w=0$ and 324 pinched bubble kernels. Of the pinched bubbles, 229 still have an explicit $Z$ power. Other outer dependence remains in tensor contractions and spectator numerators. Across the two graphs there are 477 distinct inner tensor rule and $Z$-power pairs. Of these, 372 require a recurrence step. Counting both graph ledgers, the checker makes 5,325 rational coefficient comparisons at two unequal-scale samples and one coincident sample. The coincident pinch difference vanishes identically. Independent momentum-space IBP supplies the unequal-scale scalar checks. Reversing the relative contact sign failed on all 393 affected words in both graphs at each unequal-scale sample. [Transfer table](fixtures/two-loop-gg-s126-outer-isp.json.gz) · [Builder and exact checks](cluster/reduce_s126_outer_isp.py)

With unit powers on the six propagators, let $J_1$ and $J_Z$ denote the two-loop integrals with numerators $1$ and $Z$. In the top-exchanged routing, pinching $A$ takes native mask 222 to 218 (paper mask 62, $T_1[37]$), and pinching $B$ takes it to 214 (paper mask 94, $T_1[45]$). The two canonical bubble normalizations are $(1-2\epsilon)\epsilon^3\sqrt{G_2}$ and $T_1[80]=\epsilon^4\sqrt{R_2}\,J_1$. On the recorded physical sheets,

$$
2\epsilon^4 J_Z=\frac{s\,T_1[80]}{\sqrt{R_2}}
                 +\frac{T_1[45]-T_1[37]}{\sqrt{G_2}} .
$$

The evaluation checks the native routing, both transported root labels and the positive roots. The optional ancillary check reads all 111 definitions in the original T1 basis and matches the three row numbers, propagator masks and insertions. The separate bubble Laurent series also reproduce the formula before cancellation of their $(1-2\epsilon)$ factors. The measure is $d^Dk/(i\pi^{D/2})$ for each loop, $m_t^2=\mu^2=1$, with the raw gamma-function normalization. The 500 GeV point uses the exact rational representation of the stored binary64 event. The second point uses the five paper1 invariants with the fixed rational Higgs mass ratio $1562500/3003289$. [Canonical basis and boundary data](https://arxiv.org/abs/2312.08131) · [Scalar projection and convolution](cluster/evaluate_s126_isp_corner.py)

| Scalar integral $J_Z$ | Simple pole | Finite coefficient | Finite difference between $s_4$ and $s_0$ boundaries |
|---|---:|---:|---:|
| Archived 500 GeV | $1.15229772-0.40382637i$ | $1.43866293+3.72629910i$ | $1.02\times 10^{-28}$ |
| Fixed-mass paper1 | $0.37229371-0.10022826i$ | $-0.71396951+1.26781978i$ | $6.17\times 10^{-29}$ |

At 500 GeV the signed helicity-11 singlet coefficients combine the direct graph weights and the daughters already induced by mask 223. Both words have regulator weights regular at $\epsilon=0$, so scalar weight four suffices for their finite terms.

| Graph and light-flavour power | Finite $Z$ word alone | Simple pole of the two words | Finite sum of the two words |
|---|---:|---:|---:|
| D0937, $n_l^1$ | $1100.41708+938.95720i$ | $1357.13924-283.73238i$ | $2125.70390+5160.21382i$ |
| D0496, $n_l^0$ | $-41489.19134-83757.61913i$ | $-170941.68824+65080.38502i$ | $-306121.78109-776155.79442i$ |

The propagated finite scalar uncertainties of the two sums are $5.70\times10^{-20}$ and $5.96\times10^{-18}$, conditional on the archived binary64 numerator fits. Re-adding the original direct and induced binary64 weights at 90 decimal digits before convolution changes the finite sums by $5.79\times10^{-14}$ (D0937) and $5.73\times10^{-11}$ (D0496) in complex magnitude. This measures sensitivity to recombination. The additional digits in the archived signed sums are retained for arithmetic replay. This graph pair contributes only to the displayed flavour powers. There are 530 and 531 other current sector-126 words respectively, and further weights can enter from mask 254. [Endpoint coefficients, native weights, signed results and source hashes](fixtures/two-loop-gg-s126-two-word-physical.json)

Starting from the stored inner table, numerator weights and transported scalar masters, the local replay took **1.433 s** end to end. Symbolic construction took 0.00320 s, exact validation took 0.710 s, and constructing the two endpoints and convolving the graph weights took 0.620 s. The rules are analytic and require zero interpolation probes. A one-CPU UBELIX gratis job reproduced both outputs byte for byte after decoding the symbolic table, in **3.577 s** of worker time and **8 s** of Slurm elapsed time. The earlier 38-master transports from $s_4$ and $s_0$ took 24.06 and 28.42 s at 500 GeV (preparation 1.81 and 3.22 s). At fixed-mass paper1 they took 10.39 and 6.21 s (preparation 1.41 and 2.81 s). [Measurements and 17 input hashes](fixtures/two-loop-gg-s126-outer-isp-checks.json) · [UBELIX batch script](cluster/s126_outer_isp.sbatch)

```sh
work=$(mktemp -d)
python -B reduction/cluster/replay_s126_outer_isp.py "$work/replay" > "$work/receipt.json"
```

The review replay adds unit-word boundary checks, verifies both transported root labels, and measures the effect of recombining the signed binary64 weights. It took 1.285 s locally (0.00286 s symbolic assembly, 0.635 s exact validation, 0.561 s for both endpoints and the signed contractions) and 1.902 s on one UBELIX gratis core, with 5 s of Slurm elapsed time. The receipt retains the original measurement above. The independent audit also tested the 769 recurrence nodes by direct Feynman-parameter quadrature and checked the pole through canonical weight three by integration in the paper routing. The reported two-loop finite values use both physical boundary transports.

With the published ancillary archive unpacked, the following check verifies the exact masks and canonical factors of rows 37, 45 and 80. The SHA-256 of the version-2 T1 basis is `fa7168145d785bdf970283720fc45a851d102572af2122be3756d788c86106a4`. [Published ancillary source](https://arxiv.org/abs/2312.08131)

```sh
python -B reduction/cluster/evaluate_s126_isp_corner.py --check-basis "$anc/T1/basis.m" \
    | cmp - reduction/fixtures/two-loop-gg-s126-two-word-physical.json
```

To stage a fresh UBELIX run, set `run` to a new directory under the project mirror. Run this from the checkout containing the recorded inputs. Submit `sbatch --parsable reduction/cluster/s126_outer_isp.sbatch` from the staged directory on UBELIX.

```sh
python -B - "$run" <<'PY'
import hashlib, json, shutil, sys
from pathlib import Path
run = Path(sys.argv[1])
run.mkdir(parents=True, exist_ok=False)
receipt = json.loads(Path("reduction/fixtures/two-loop-gg-s126-outer-isp-checks.json").read_bytes())
lines = []
for name, expected in receipt["inputs_sha256"].items():
    target = run / name
    target.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(name, target)
    if hashlib.sha256(target.read_bytes()).hexdigest() != expected:
        raise ValueError(f"changed input {name}")
    lines.append(f"{expected}  {name}")
(run / "inputs_sha256").write_text("\n".join(lines) + "\n")
PY
```
