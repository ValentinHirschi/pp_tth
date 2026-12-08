# The scalar inner triangle of T1 sector 126

For the 500 GeV helicity-11 singlet projection, 56 of the 532 requested D0937 integrals and 57 of the 533 D0496 integrals in native sector 222 have no inner-loop numerator. Seven scalar triangle rules integrate the inner loop of every one of those requests. There are 476 requests with inner tensor numerators per graph. The outer-loop integration also remains open for the scalar subset. D0937 contributes to the single-light coefficient and D0496 to the zero-light coefficient. The geometry has no double-light member. [Signed targets and all seven coefficient pairs](fixtures/two-loop-gg-s126-scalar-triangle.json)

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
