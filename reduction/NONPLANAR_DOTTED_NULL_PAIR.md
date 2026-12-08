# Fourteen massive scalar terms from the five-line reduction

The five-to-four substitution gives 357 distinct integrals in each of native sectors 92 and 156. Each sector contains one unit scalar integral and six scalar integrals with doubled or tripled propagators. All fourteen now have analytic parameter integrals and numerical Laurent coefficients through $\epsilon^1$. Twelve have signed weights with a simple pole, so that positive order enters the finite answer. The table gives only the contribution induced by the five-line elimination. Previously integrated direct four-line weights are separate. [Four-line input weights and their origin](NONPLANAR_FIVE_TO_FOUR.md) · [Fourteen scalar integrals and signed Laurent coefficients](fixtures/two-loop-gg-five-line-dotted-null-pair-scalars.json.gz)

| Bare 500 GeV helicity-11 colour singlet | Coefficient of $\epsilon^{-4}$ | Finite contribution of the fourteen terms |
|---|---:|---:|
| D0937, $n_l^1$ | $0.812003-30.089395i$ | **$-4819.961995+27618.333959i$** |
| D0496, $n_l^0$ | $-294.867145+4844.766401i$ | **$-195271.673476-1765822.254297i$** |

Both flavour coefficients use one massive top, unit couplings, $m_t^2=\mu^2=1$ and the loop measure $d^Dk/(i\pi^{D/2})$. The integral kernels are shared, and the upstream graph weights use the same event, spin and colour. Beyond these fourteen scalars, a subsequent calculation integrated 54 further terms in sectors 92 and 156 and 56 in sectors 85 and 149. [Undotted four-line contributions](NONPLANAR_UNDOTTED_DAUGHTERS.md) The numbers measure partial bare graph contributions, with uncertainty from the fitted numerators still unquantified. [Flavour-by-flavour amplitude status](../TWO_LOOP_LIGHT_FLAVOUR.md)

## A single physical parameter

Let $a,b$ be the positive powers of $(k-l)^2$ and $(k-l+p_2)^2$, and $c$ the power of $(k-p_1)^2$. The fourth propagator is a massive singleton with unit power. Combining the first two denominators leaves a massless propagator of power $A=a+b$ because $p_2^2=0$. A massless bubble integration and then a massive two-point integration give the exact expression below, where $H=D/2=2-\epsilon$, $v=A+c-H$ and $u=A+c+1-2H$.

$$
I_{abc} =
\frac{(-1)^{A+c+1}\Gamma(v)\Gamma(H-A)\Gamma(H-c)\Gamma(u)}
{\Gamma(a)\Gamma(b)\Gamma(c)\Gamma(H)}
\int_0^1 dt\; t^{b-1}(1-t)^{a-1}
\,{}_2F_1\!\left(u,v;H;z_0+t(z_1-z_0)+i0\right).
$$

The squared momentum runs from $z_0=t_{24}$ to $z_1=1$ in sector 92 and from $z_0=t_{13}$ to $z_1=s+t_{13}+t_{23}-1$ in sector 156. These substitutions retain the symbolic kinematics and apply at fixed rational masses. The Higgs mass ratio drops out of these individual scalar integrals. The original 500 GeV event and the scalar-only paper1 endpoint at $m_H^2/m_t^2=1562500/3003289$ are recorded separately. The finite integral of the Gauss function follows from its antiderivatives at the two endpoints. The on-shell endpoint uses analytic continuation in $\epsilon$ of the Gamma quotient at $z=1$. [Analytic parameter integration](cluster/dotted_null_pair_scalars.py)

As an independent physical-sheet check, we integrated $t$ first in the Euler representation of the Gauss function. Integer polynomial moments reduce the $t$ integral to elementary powers, and one real quadrature remains. For $z_1>1$ it is split at $1/z_1$, taking the lower lip of the power $(1-\beta z-i0)^{-u}$. At $\epsilon=-2/3,-5/8$ all beta endpoints and the cut are integrable for all fourteen powers. These 56 comparisons at the two event charts have maximum scaled difference $6.62\times10^{-20}$. The two unit scalars also reproduce all twelve previously archived pole and finite entries. A 32-node regulator contour reproduced the 168 stored scalar coefficients and ten signed coefficients from the 24-node calculation. The ten signed values agree at the stored 38-digit precision. The refinement shares the Gauss formula, and the quadrature shares the upstream kinematics. [Reversed parameter calculation and checks](cluster/verify_dotted_null_pair_scalars.py)

## The on-shell triple pole

One integral supplies the entire fourth-order pole in each signed projection. In sector 92, call the word with $(a,b,c)=(1,1,2)$ and $z_0=t_{24}$ by $I_{112}$. Momentum-space integration by parts gives

$$I_{112}(z_0,1)=-\frac{\mathrm{T1}[1]+2\,\mathrm{T1}[6]}{4(1-z_0)\epsilon^3}.$$

The leading canonical entries are $+1$ and $-1$, so the triple-pole residue of the scalar is $1/[4(1-z_0)]$. Multiplying by its graph weight at $\epsilon^{-1}$ reproduces both signed fourth-order poles. A separate 0.0425 s check used both published T1 boundary transports at each endpoint and compared the five scalar coefficients from $\epsilon^{-3}$ through $\epsilon^1$. The largest absolute discrepancy was below $1.78\times10^{-27}$. The two-boundary and exact-pole checks share the event and the numerator inputs. [Threshold and signed-pole checks](fixtures/two-loop-gg-five-line-dotted-null-pair-checks.json)

## Measured cost

| Local stage | Time |
|---|---:|
| Read the projected weights and identify the fourteen symbolic scalar rules | 0.0283 s + 0.0051 s |
| 500 GeV scalar evaluation and assembly of both signed projections | 3.079 s |
| Scalar evaluation at exact-mass paper1 | 2.024 s |
| Build, evaluate and write the result, full subprocess | 5.298 s |
| Euler quadrature, archived-unit comparisons and regulator refinement, full subprocess | 13.699 s |
| **Complete replay including the output comparison** | **18.997 s driver, 19.106 s command wall** |
| **Same replay on one UBELIX gratis core, job 24662889** | **41.454 s driver, 44 s Slurm elapsed** |

The formulas use zero interpolation or reconstruction probes. These times start at the existing five-to-four weights and include both physical endpoints. The cluster reproduced the local output byte for byte after decompression. The end-to-end cost above applies to the fourteen scalar integrals. [Local and cluster receipts](fixtures/two-loop-gg-five-line-dotted-null-pair-checks.json)

~~~sh
work=$(mktemp -d)
uv run --offline --with mpmath python -B reduction/cluster/replay_five_line_triangles.py \
  "$work/dotted-null-pair" --dotted-null-pair
uv run --offline --with mpmath python -B reduction/cluster/verify_dotted_null_pair_scalars.py \
  reduction/fixtures/two-loop-gg-five-to-four-triangle-weights.json.gz \
  reduction/fixtures/two-loop-gg-five-line-dotted-null-pair-scalars.json.gz --T1-threshold
~~~
