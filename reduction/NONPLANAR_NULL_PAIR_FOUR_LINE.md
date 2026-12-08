# Eight four-propagator sectors with a massless pair separated by a null beam

At the 500 GeV helicity-11 colour singlet, all direct numerators in these eight sectors have been integrated through finite order. The table gives the signed bare contribution with one massive top, unit couplings, $m_t^2=\mu^2=1$, and measure $d^Dk/(i\pi^{D/2})$ per loop. The scalar reduction retains $h=m_H^2/m_t^2$ and the five kinematic invariants. The signed 500 GeV graph weights use their archived event value $h=2343056035488559/4503599627370496$. Fixed-mass paper1 uses $h=1562500/3003289$, from $m_H=125$ GeV and $m_t=173.3$ GeV. [All Laurent coefficients, per-sector contributions and fitted-degree subtotals](fixtures/two-loop-gg-null-pair-complete-physical.json)

| Graph | Direct terms | Double pole | Simple pole | Finite contribution |
|---|---:|---:|---:|---:|
| D0937, $n_l^1$ | 240 | $30.816845+16.974429i$ | $-91.386520+49.391764i$ | $3.357019625+67.598954093i$ |
| D0496, $n_l^0$ | 288 | $1676.059919+909.607061i$ | $4236.712455-10546.942864i$ | $27693.631953+14783.634703i$ |

Substituting the exact mass ratio $1562500/3003289$ at the same five 500 GeV invariants increases $h$ by $8.35\times10^{-17}$. The scalar table has 120 mass-dependent rows among 288. The largest absolute shift of an individual finite scalar is $6.73\times10^{-16}$. Holding the archived numerator weights fixed changes the finite D0937 contraction by $-5.70\times10^{-17}-6.76\times10^{-17}i$ and D0496 by $3.42\times10^{-15}+5.36\times10^{-15}i$. These fixed-weight shifts quantify the scalar mass dependence. The signed graph values in the table use the matching archived mass and numerator weights. [All 288 tensors at the exact rational mass](fixtures/two-loop-gg-null-pair-rational-mass-500.json.gz)

The native sector masks are 92, 108, 116, 120, 156, 172, 180 and 184. The 176 and 224 terms with two numerator factors add $9.16\times10^{-12}+1.98\times10^{-10}i$ to D0937 and $-1.46\times10^{-7}+1.42\times10^{-7}i$ to D0496 at finite order. Both additions come from degree six in the fitted source. Reaccumulation of the entire sums at binary64 shifts the finite values by $1.09\times10^{-13}$ and $3.51\times10^{-11}$ respectively. These diagnostics hold the upstream numerator fits fixed. Their fit error remains unquantified.

Together with the scaleless certificates, the three-line terms and the previous four-line results, the disjoint direct coverage is 2,731 of 11,295 words for D0937 and 2,859 of 11,743 for D0496. The subsequent calculation integrated the 576 direct words per graph in the other sixteen four-line sectors. Higher sectors also produce lower-sector terms under reduction. [Whole-graph zero-sector census](NONPLANAR_MASSLESS_FOUR_LINE.md) · [Earlier massive four-line sectors](NONPLANAR_COINCIDENT_FOUR_LINE.md) · [Complete direct four-line results](NONPLANAR_FRACTIONAL_TRIANGLES.md)

## Tensor integrals with two numerator factors

After Feynman combination of the null-separated pair, let $y^2$ denote the doubled massless denominator and let $x$ be the outer loop momentum. Then $(y-x)^2$ is the second massless denominator, $(x+Q)^2-1$ is the massive denominator and $z=Q^2$. Cancelling either undotted denominator leaves a scaleless loop for polynomial numerators. Both lines in the repeated loop direction are present in each native word. Consequently every remaining numerator factor has the form $c+x\cdot X+y\cdot Y$ after those cancellations. The product of two such factors covers all original numerators through Lorentz rank four.

For normalized inner-bubble expectation and $\sigma=2\epsilon-1$, the first two moments obey

$$
\sigma\langle y^\mu\rangle=\epsilon x^\mu,\qquad
\sigma\langle y^\mu y^\nu\rangle=
\tfrac{\epsilon}{2}x^\mu x^\nu+\tfrac14 x^2 g^{\mu\nu}.
$$

For the outer integration, take $K_{00}$ as the scalar normalization. The integrals of $x^2$, $x^\mu$ and $x^\mu x^\nu$ are then $K_{10}$, $-Q^\mu K_{01}$ and

$$
 Q^\mu Q^\nu K_{02}+\frac{g^{\mu\nu}}{4-2\epsilon}
        (K_{10}-z K_{02}).
$$

All four functions use the Gauss representation given below. Taking one more primitive gives the quadratic pair-parameter moment. With $F_j$ the $j$-th successive primitive and $\Delta=z_1-z_0$,

$$
\int_0^1 t^2 F(z_0+t\Delta)\,dt =
\frac{F_1(z_1)}{\Delta}-\frac{2F_2(z_1)}{\Delta^2}
+\frac{2[F_3(z_1)-F_3(z_0)]}{\Delta^3}.
$$

At coincident endpoints this is $F(z_0)/3$. The four functions suffice for all 288 distinct scalar integrals from both graphs. Their 31,606 nonzero coefficient cells have a common denominator $4-2\epsilon$ and degrees at most two in each of the regulator, pair parameter and total chart degree. The coefficients follow directly from tensor contractions with exact rational arithmetic, using zero reconstruction or interpolation probes. [Symbolic table](fixtures/two-loop-gg-null-pair-complete.json.gz) · [Reduction and point evaluator](cluster/null_pair_tensor.py)

## Verification and runtime for the complete eight sectors

An independent calculation starts with each original numerator in native loop coordinates. It projects $x$ along $Q$ and $y$ along $x$, averaging each transverse product in $D-1$ dimensions. At fixed $w=x^2$, the normalized dotted bubble sends $1,y^2,(y^2)^2$ to $1,w/\sigma,0$. The current verifier tests all 288 words on 28 rational charts, three pair parameters, three regulators and three values of $w$, giving 217,728 exact checks. The 28-point stencil determines every quadratic in $h$ and the five invariants by finite differences. An affine perturbation that vanishes at the three original rational charts and both physical endpoints fails the new check. The verifier also rejects sign changes to individual metric or longitudinal coefficients. [Independent native projection](cluster/verify_null_pair_tensor.py)

A separate deformed-contour quadrature at $\epsilon=1/9,-2/13$ tests all 288 words at both physical endpoints. It reproduces the closed physical-sheet primitives within $6.79\times10^{-16}$ scaled in 1,152 comparisons. Changing the regulator contour from 20 samples to 24 reproduces all 1,728 tensor coefficients and all six signed coefficients to the 38-digit output precision. All 384 tensor coefficients from the previous unit and single-factor calculation also agree. For coincident timelike endpoints the quadrature now takes the upper lip of the cut explicitly. At $z_0=z_1>1$, 36 additional moment comparisons have a maximum scaled difference of $6.11\times10^{-66}$. [Validation results and timing receipt](fixtures/two-loop-gg-null-pair-complete-checks.json)

| Stage | Local wall time |
|---|---:|
| Read routing and native graph weights | 0.372 s |
| Derive and simplify the complete symbolic coefficients | 0.456 s |
| Full build subprocess including compressed output | 1.212 s |
| Separate exact probe of 288 words at one chart, regulator and pair parameter, in process / full CLI | 0.201 s / 0.361 s |
| Evaluate all 288 tensors at the archived 500 GeV mass / fixed-mass paper1 | 7.760 s / 5.347 s |
| Contract both signed 500 GeV graph results | 0.0784 s |
| Validation subprocess, original three-chart / current 28-chart check | 32.451 s / 59.440 s |
| **Complete local replay**, original / current, through validation and output comparison | **47.465 s / 74.435 s** |

A separate cold scalar evaluation of the exact physical mass ratio at the five archived 500 GeV invariants took **7.860 s**. The full mass-convention check took 9.299 s in process, including the fixed-mass result, three additional mass points sharing scalar primitives, and both fixed-weight contractions. A three-point quadratic interpolation in $h$ reproduces all 864 exact-mass tensor orders within $4.34\times10^{-78}$ scaled. [Mass-convention replay](cluster/check_null_pair_mass_charts.py)

The standalone fixed-mass paper1 command took 5.605 s in process and 5.780 s including startup. Its output matched the point in the full replay. Both logical output hashes were reproduced on one UBELIX gratis core. The original three-chart validation took 50.540 s in the worker and 59 s in Slurm. The current 28-chart validation took 158.915 s end to end in the worker and 160 s in Slurm (job 24657086). The end-to-end replays include reading previously generated signed numerators, both point evaluations and validation against the previous 64-word reference. Generating the upstream graph numerators is a separate cost. [Replay](cluster/replay_null_pair_four_line.py) · [Cluster job mode `null-pair-all`](cluster/massless_four_line.sbatch)

```sh
uv run --offline --with mpmath python -B reduction/cluster/replay_null_pair_four_line.py --all "$(mktemp -d)/replay"
uv run --offline --with mpmath python -B reduction/cluster/check_null_pair_mass_charts.py /tmp/ttH-null-pair-mass-check.json.gz
uv run --offline --with mpmath python -B reduction/cluster/null_pair_tensor.py point reduction/fixtures/two-loop-gg-null-pair-complete.json.gz --chart=1562500/3003289,778/21,-376063/14448,-159/25,-103/16,-134237/8925 --output /tmp/ttH-null-pair-all-paper1.json
```

## Earlier unit and single-factor calculation

The initial reduction integrated 64 direct terms per graph at the 500 GeV helicity-11 colour singlet. They consist of the eight scalar corners and the 56 words with one cancelled propagator or one irreducible scalar product. The results below are signed bare graph contributions, with one massive top, unit couplings, $m_t^2=\mu^2=1$, and the $+i0$ prescription in $d^Dk/(i\pi^{D/2})$ per loop. [All signed Laurent values, individual tensors and per-sector sums](fixtures/two-loop-gg-null-pair-four-line-physical.json)

| Graph and light-flavour power | Double pole | Simple pole | Finite contribution |
|---|---:|---:|---:|
| D0937, $n_l^1$ | $30.816845+16.974429i$ | $-91.386520+49.391764i$ | $3.3570196+67.5989541i$ |
| D0496, $n_l^0$ | $1676.05992+909.60706i$ | $4236.71246-10546.94286i$ | $27693.63195+14783.63470i$ |

The native masks are 92, 108, 116, 120, 156, 172, 180 and 184. This initial calculation covered 64 of the 240 D0937 and 288 D0496 direct words tabulated above. At fixed-mass paper1 the results are scalar-only. Reaccumulating the 64 signed terms in binary64 shifts the finite parts by $8.16\times10^{-14}$ and $1.16\times10^{-11}$. This measures summation sensitivity at fixed fitted numerator input. [Earlier massive-line terms](NONPLANAR_COINCIDENT_FOUR_LINE.md) · [Scaleless-sector certificates](NONPLANAR_MASSLESS_FOUR_LINE.md)

### Reduction of the first moments

The two massless propagators have momenta $k+r_0$ and $k+r_1$ in the same loop direction, with $(r_1-r_0)^2=0$. Combining their denominators gives a squared massless propagator with shift $r(t)=(1-t)r_0+t r_1$ and uniform measure $dt$ on $[0,1]$. Choose signs so the three resulting denominators are $(y^2)^2$, $(y-x)^2$, and $(x+Q)^2-1$. The squared momentum $z(t)=Q(t)^2$ is affine in $t$. The original signed weights stay at the supplied physical point throughout this scalar integration.

Write $I_0$ for the unit four-line massive bubble insertion, $I_1$ for the undotted sunset, and $\epsilon=(4-D)/2$. Integrating the inner massless pair with powers $(2,1)$ gives $(2\epsilon-1) I_0$. Cancelling its dotted line once gives $I_1$. The dotted-line first moment is $\epsilon x/(2\epsilon-1)$ times its scalar integral. The heavy-line cancellation leaves a scaleless graph. These identities reduce every covered numerator to an affine combination in $t$ of three functions $K_{00},K_{10},K_{01}$ with coefficients that are also affine in $\epsilon$ and in the chart $(h,s,t_{13},t_{14},t_{23},t_{24})$. The 368 nonzero coefficient cells are stored as exact rationals. [Symbolic rules](fixtures/two-loop-gg-null-pair-four-line.json.gz) · [Calculation](cluster/null_pair_four_line.py)

With $P(\epsilon)$ the unit bubble-insertion prefactor, including both loop measures, the three functions are

$$
 K_{jn}(z)=P(\epsilon)\frac{(1-2\epsilon+j)_n}{(2-\epsilon)_n}\,
 {}_2F_1(2\epsilon-j,1+\epsilon-j;2-\epsilon+n;z+i0).
$$

Here $K_{00}=I_0$, $K_{10}=I_1$ and the outer vector integral is $-Q^\mu K_{01}$. For $F(z)={}_2F_1(a,b;c;z)$ a primitive is $F_1(z)=(c-1){}_2F_1(a-1,b-1;c-1;z)/[(a-1)(b-1)]$. A second application gives $F_2$. For $\Delta=z_1-z_0$ the two moments of $F(z_0+t\Delta)$ are $[F_1(z_1)-F_1(z_0)]/\Delta$ and $F_1(z_1)/\Delta-[F_2(z_1)-F_2(z_0)]/\Delta^2$. The coincident limit gives $F(z_0)$ and $F(z_0)/2$. The implementation uses direct quadrature for nearly coincident endpoints. [Definition of the prefactor and on-shell value](NONPLANAR_COINCIDENT_FOUR_LINE.md)

### Independent checks and cost for the 64-word calculation

An independent loop-coordinate calculation expands each native numerator before reducing it. The weighted squared moments of $x$, $y$ and $x\cdot y$ follow from cancelling the propagated denominators. All 5,376 exact comparisons pass on seven determining kinematic charts, three pair parameters, two noninteger regulators and two independent scalar/vector moments. A second calculation integrates the dotted sunset and its massive longitudinal moment directly along a deformed parameter contour at both physical endpoints. All 256 word comparisons at $\epsilon=1/9,-2/13$ agree within $2.83\times10^{-17}$ scaled. Increasing the Laurent contour from 20 samples at radius 0.00045 to 24 at 0.0003 reproduces all 384 individual Laurent coefficients to the 38-digit output precision. [Independent verifier](cluster/verify_null_pair_four_line.py)

| Stage | Local wall time |
|---|---:|
| Read and verify native routing and graph inputs | 0.382 s |
| Build symbolic coefficients and check affine parameter dependence | 0.0286 s |
| Full build subprocess including compressed output | 0.538 s |
| One exact coefficient probe of all 64 words, in process / full CLI | 0.00940 s / 0.156 s |
| Physical point evaluation at 500 GeV / fixed-mass paper1 | 3.991 s / 2.695 s |
| Signed convolution at 500 GeV | 0.0202 s |
| Independent validation subprocess | 18.364 s |
| Complete local replay from native graph files and endpoint charts | **26.113 s** |

The analytic construction uses zero interpolation or reconstruction probes. The standalone rational probe is timed separately from the replay. The one-core UBELIX gratis replay matched both symbolic and numerical output digests in **48.086 s** inside the worker and **50 s** in Slurm. [Timing and validation receipt](fixtures/two-loop-gg-null-pair-four-line-checks.json) · [Cluster script, mode `null-pair`](cluster/massless_four_line.sbatch)

```sh
uv run --offline --with mpmath python -B reduction/cluster/replay_null_pair_four_line.py "$(mktemp -d)/replay"
uv run --offline --with mpmath python -B reduction/cluster/null_pair_four_line.py point reduction/fixtures/two-loop-gg-null-pair-four-line.json.gz --chart=1562500/3003289,778/21,-376063/14448,-159/25,-103/16,-134237/8925 --output /tmp/ttH-null-pair-paper1.json
```
