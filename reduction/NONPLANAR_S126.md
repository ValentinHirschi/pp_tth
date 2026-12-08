# Scalar and first tensor moments of the T1 sector 126 triangle

For the 500 GeV helicity-11 singlet projection, 56 of the 532 requested D0937 integrals and 57 of the 533 D0496 integrals in native sector 222 have no inner-loop numerator. Seven scalar triangle rules integrate the inner loop of every one of those requests. The first tensor moment supplies 113 more requests per graph. Together these rules cover 169 single-light and 170 zero-light requests. There are 363 higher-degree inner numerators per graph, and the outer integrations remain open. D0937 contributes to the single-light coefficient and D0496 to the zero-light coefficient. The geometry has no double-light member. [Signed targets and all seven coefficient pairs](fixtures/two-loop-gg-s126-scalar-triangle.json)

The source counts combine 110 D0937 or 111 D0496 native contact integrals with 457 daughters of mask 223. There are 35 shared labels in each union. Another seven-line sector, mask 254, has 327 and 331 raw requests respectively. Its subsequent reduction can supply additional integrals in this sector.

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

Contractions with $p_2$ and $r$ independently gave 28 exact coefficient identities. Direct integration of the parameter-weighted vector yielded 42 checks at Euclidean, complex and coincident scales. The largest scaled difference was $3.10\times10^{-62}$ at 62 decimal places. A complete run from the two stored projections took 2.49 s, including 0.48 s to select the inputs, 0.26 s to build the rules, 0.20 s for the exact checks and 1.12 s for quadrature. Neither subintegration uses interpolation. The remaining inner numerators have 147, 156 and 60 requests of degrees two, three and four in $(k^2,k\cdot p_t,k\cdot p_{\bar t})$ per graph. [Implementation and independent vector checks](cluster/reduce_s126_vector_triangle.py)

```sh
uv run --offline --with sympy --with mpmath python -B \
  reduction/cluster/reduce_s126_vector_triangle.py --timings /tmp/s126-vector-times.json \
  > /tmp/s126-vector.json
cmp /tmp/s126-vector.json reduction/fixtures/two-loop-gg-s126-vector-triangle.json
```
