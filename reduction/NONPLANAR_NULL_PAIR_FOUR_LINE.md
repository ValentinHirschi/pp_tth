# Eight four-propagator sectors with a massless pair separated by a null beam

At the 500 GeV helicity-11 colour singlet, 64 further direct terms per graph have been integrated through finite order. They consist of the eight scalar corners and the 56 words with one cancelled propagator or one irreducible scalar product. The results below are signed bare graph contributions, with one massive top, unit couplings, $m_t^2=\mu^2=1$, and the $+i0$ prescription in $d^Dk/(i\pi^{D/2})$ per loop. [All signed Laurent values, individual tensors and per-sector sums](fixtures/two-loop-gg-null-pair-four-line-physical.json)

| Graph and light-flavour power | Double pole | Simple pole | Finite contribution |
|---|---:|---:|---:|
| D0937, $n_l^1$ | $30.816845+16.974429i$ | $-91.386520+49.391764i$ | $3.3570196+67.5989541i$ |
| D0496, $n_l^0$ | $1676.05992+909.60706i$ | $4236.71246-10546.94286i$ | $27693.63195+14783.63470i$ |

The native masks are 92, 108, 116, 120, 156, 172, 180 and 184. The eight sectors still contain 176 D0937 and 224 D0496 words with two numerator factors. The other 16 four-line sectors contain 576 direct words for each graph. Earlier integrations and zero-sector certificates are disjoint, bringing direct word coverage to 2,555 of 11,295 for D0937 and 2,635 of 11,743 for D0496. Higher-line reductions can supply further contributions to these sectors. At fixed-mass paper1 the results are scalar-only. Reaccumulating the 64 signed terms in binary64 shifts the finite parts by $8.16\times10^{-14}$ and $1.16\times10^{-11}$. This measures summation sensitivity at fixed fitted numerator input. [Earlier massive-line terms](NONPLANAR_COINCIDENT_FOUR_LINE.md) · [Scaleless-sector certificates](NONPLANAR_MASSLESS_FOUR_LINE.md)

## Reduction at symbolic kinematics

The two massless propagators have momenta $k+r_0$ and $k+r_1$ in the same loop direction, with $(r_1-r_0)^2=0$. Combining their denominators gives a squared massless propagator with shift $r(t)=(1-t)r_0+t r_1$ and uniform measure $dt$ on $[0,1]$. Choose signs so the three resulting denominators are $(y^2)^2$, $(y-x)^2$, and $(x+Q)^2-1$. The squared momentum $z(t)=Q(t)^2$ is affine in $t$. The original signed weights stay at the supplied physical point throughout this scalar integration.

Write $I_0$ for the unit four-line massive bubble insertion, $I_1$ for the undotted sunset, and $\epsilon=(4-D)/2$. Integrating the inner massless pair with powers $(2,1)$ gives $(2\epsilon-1) I_0$. Cancelling its dotted line once gives $I_1$. The dotted-line first moment is $\epsilon x/(2\epsilon-1)$ times its scalar integral. The heavy-line cancellation leaves a scaleless graph. These identities reduce every covered numerator to an affine combination in $t$ of three functions $K_{00},K_{10},K_{01}$ with coefficients that are also affine in $\epsilon$ and in the chart $(h,s,t_{13},t_{14},t_{23},t_{24})$. The 368 nonzero coefficient cells are stored as exact rationals. [Symbolic rules](fixtures/two-loop-gg-null-pair-four-line.json.gz) · [Calculation](cluster/null_pair_four_line.py)

With $P(\epsilon)$ the unit bubble-insertion prefactor, including both loop measures, the three functions are

$$
 K_{jn}(z)=P(\epsilon)\frac{(1-2\epsilon+j)_n}{(2-\epsilon)_n}\,
 {}_2F_1(2\epsilon-j,1+\epsilon-j;2-\epsilon+n;z+i0).
$$

Here $K_{00}=I_0$, $K_{10}=I_1$ and the outer vector integral is $-Q^\mu K_{01}$. For $F(z)={}_2F_1(a,b;c;z)$ a primitive is $F_1(z)=(c-1){}_2F_1(a-1,b-1;c-1;z)/[(a-1)(b-1)]$. A second application gives $F_2$. For $\Delta=z_1-z_0$ the two moments of $F(z_0+t\Delta)$ are $[F_1(z_1)-F_1(z_0)]/\Delta$ and $F_1(z_1)/\Delta-[F_2(z_1)-F_2(z_0)]/\Delta^2$. The coincident limit gives $F(z_0)$ and $F(z_0)/2$. The implementation uses direct quadrature for nearly coincident endpoints. [Definition of the prefactor and on-shell value](NONPLANAR_COINCIDENT_FOUR_LINE.md)

## Independent checks and cost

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
