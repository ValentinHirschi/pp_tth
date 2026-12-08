# Integer central powers of the D0409 on-shell subintegral

For the measured $c=2$ increment, its signed Laurent coefficients, normalization and replay command are in the edge-12 report. [Massive on-shell edge-9 contact](D0409_E12.md)

The two surviving native denominators are $X=k^2$ and $T_2=(k+p_t)^2-1$. With $p_t^2=m_t^2=1$, the factored inner $B(1,1;X)$ leaves a central denominator of power $c+\epsilon$ and a single power of $T_2$. The outer Feynman polynomial is $(1-x)^2$. In the raw two-loop normalization the signed expression for a general integer $c$ is
$$
V_c=(-1)^{c+1}\,
\frac{\Gamma(\epsilon)\Gamma(1-\epsilon)^2}{\Gamma(2-2\epsilon)}
\frac{\Gamma(c-1+2\epsilon)\Gamma(3-2c-4\epsilon)}
     {\Gamma(3-c-3\epsilon)}.
$$

The outer Euler integral has powers $x^{c+\epsilon-1}(1-x)^{2-2c-4\epsilon}$. At $c=2$ it converges at $\epsilon=-1/3$ and $-2/7$ after analytic continuation of the inner bubble. Its numerical parameter integrals give $15.45155713010154$ and $36.89905046462193$ respectively, with relative discrepancies of $1.63\times10^{-14}$ and $4.00\times10^{-15}$. [Raw-regulator quadrature and gamma checks](fixtures/two-loop-gg-d0409-e9-onshell-increment.json)
