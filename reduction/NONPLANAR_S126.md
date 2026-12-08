# Complete inner-triangle reduction for the current T1 sector 126 requests

The analytic inner-loop reduction covers **532/532 D0937 single-light and 533/533 D0496 zero-light requests** selected by the 500 GeV helicity-11 singlet projection. The two graphs share 105 distinct inner numerators and propagator-power combinations in native sector 222. Each reduces to a pair of scalar bubble functions, with a regular one-bubble limit when their arguments coincide. The five external scattering invariants remain symbolic at $m_t^2=1$ and $m_H^2/m_t^2=1562500/3003289$. The outer loop still needs to be integrated. [Complete signed table](fixtures/two-loop-gg-s126-complete-inner.json.gz) · [Independent checks and timings](fixtures/two-loop-gg-s126-complete-inner-checks.json)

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
