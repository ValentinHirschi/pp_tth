# Two-loop light-flavour reference values for top-pair Higgs production

The tables give the coefficient of $n_l$ in the genuine two-loop Born interference $V_2=2\,\mathrm{Re}\sum_{\rm spin,colour}\mathcal M_0^*\mathcal M_2$ for $q\bar q,gg\to t\bar tH$. The expansion parameter is $\alpha_s/(4\pi)$, and the common Born coupling and mass factor $(4\pi\alpha_s\,y_t/(\sqrt2 m_t))^2$ has been taken out. The reported quantity is dimensionless. The sums include all colours and external spins in conventional dimensional regularization (CDR), with no initial-state averages. The one-loop square $|\mathcal M_1|^2$ is a separate NNLO observable. [Projected coefficients](linear_light_interference.csv) · [Exact kinematics and scales](amplitude_points.json)

The columns `n_l_only` and `n_l_n_h` give the pure single-light and mixed light–heavy coefficients, each in the one-flavour normalization. At $n_h=1$, `per_light_nh1` is their sum and `five_light_one_top` is five times that sum. The primitive tables also retain the two-light and the purely heavy components. The Higgs couples to the massive top with $g_Y=y_t/\sqrt2$. [Quark-channel colour decomposition](https://arxiv.org/html/2402.03301v3#S2) · [Both-channel colour decomposition](https://arxiv.org/abs/2202.02913)

| Independent amplitude reference | Physical points | Orders and scheme |
| --- | ---: | --- |
| $q\bar q$, Agarwal et al. | 3 | Bare $\epsilon^{-4}$ through $\epsilon^0$ and five-flavour UV-renormalized $\epsilon^0$ |
| $q\bar q$ and $gg$, J. Chen et al. | 4 per channel | All four poles of the six-flavour UV-renormalized interference |
| $q\bar q$, derived from Agarwal et al. | 3 | Finite hard interference after minimal infrared pole subtraction |

The March 2024 Buccioni et al. gluon result provides a complete **one-loop** amplitude through $\epsilon^2$. The October 2026 X. Chen et al. calculation covers the quark channel at generalized leading colour, including $N_c n_l$ and $n_l^2$. The November 2026 Devoto et al. release provides planar two-loop master functions. The amplitude-level gluon references identified in these sources through December 7, 2026 cover the poles. The finite planar master checks below provide a separate test at the integral level. [Buccioni et al.](https://doi.org/10.1007/JHEP03(2024)093) · [X. Chen et al.](https://arxiv.org/abs/2610.40266) · [Devoto et al.](https://arxiv.org/abs/2611.12661)

## Quark-channel finite values

At the three points of Agarwal et al., $m_t=1$, $m_H^2/m_t^2=12/23$ and $\mu^2=s_{12}/4$. The top mass, Yukawa coupling and external fields are renormalized on shell. Their Table 1 gives $\epsilon^0$ of the **UV-renormalized** interference, with the top decoupled from the running of $\alpha_s$. Their Table 2 gives bare components. For the latter the scale and measure are stripped as in Appendix A.1, which restores $S_\epsilon^{-j}(\mu^2/m_t^2)^{j\epsilon}$ for a $j$-loop integral, where $S_\epsilon=(4\pi)^\epsilon e^{-\gamma_E\epsilon}$. The June 2024 erratum corrects the Born event-density plot in Fig. 1. [Tables and definitions](https://arxiv.org/html/2402.03301v3#A6) · [Published erratum](https://doi.org/10.1007/JHEP06(2024)142) · [All primitive colour coefficients and printed precision](agarwal_components.csv)

In $SU(3)$ the projected UV interference in the common normalization is

$$
16\left(\frac23\,\mathcal C_{lC_F}+\frac32\,\mathcal C_{lC_A}
+\frac5{24}\,\mathcal C_{ld_{33}}+\frac14\,n_h\mathcal C_{lh}\right).
$$

The factor 16 includes the factor of two in the interference, four from changing the authors' $\alpha_s/(2\pi)$ expansion to $\alpha_s/(4\pi)$, and their common $C_FN_cT_F=2$. The same weights apply to the bare $C_i$. In the original normalization their three finite $\mathcal C_{lh}$ are $-52.05077(8)$, $-42.5368(1)$ and $-33.0462(2)$. The raw CSV preserves the authors' integration errors. The projected error columns propagate them by summing absolute weighted uncertainties. [Agarwal et al., colour factors and conventions](https://arxiv.org/abs/2402.03301)

| Point | UV finite, one single-light coefficient | UV finite, one mixed coefficient | UV finite, five light and one top | MS hard finite, five light and one top |
| --- | ---: | ---: | ---: | ---: |
| `paper1` | 317.8000 | −208.20308 | 547.9846 ± 4.7016 | −331.6876 ± 4.7016 |
| `paper2` | 292.1333 | −170.1472 | 609.9307 ± 3.9353 | 639.8141 ± 3.9353 |
| `paper3` | 63.7000 | −132.1848 | −342.4240 ± 4.1040 | 221.2077 ± 4.1040 |

For the last column the benchmark evaluates the complex minimal infrared pole operator $Z_2^{(n_l)}\mathcal A+Z_1\mathcal B_l$ including the positive $\epsilon$ orders of the one-loop light vacuum polarization and the $\epsilon$ term of the CDR tree. The contribution from the complex phases enters before taking the real part. The finite subtractions for five flavours are $879.67221482$, $-29.88343718$ and $-563.63165082$. The five-flavour $q\bar q$ mixed $n_l n_h$ coefficient has zero infrared subtraction. The bare one-loop colour components through $\epsilon^1$, the printed UV finite components and derived UV poles are provided as lower-order inputs. [IR operator and branch prescriptions](https://arxiv.org/html/2402.03301v3#S2) · [Subtraction calculation](qq_ir_remainder.py) · [Derived poles and hard results](qq_cdr_remainder.csv) · [Printed one-loop inputs](agarwal_one_loop_components.csv) · [Derived one-loop UV-renormalized poles](agarwal_one_loop_ren_poles.csv)

## Poles in both partonic channels

The four Chen points have $\mu=m_t$ and six active flavours. Each `native_chart` is $(s_{12},t_{13},t_{14},t_{23},t_{24})/m_t^2$ with full Mandelstam invariants. The Higgs mass follows independently at each point from the six printed $x_{ij}$, including $s_{34}/m_t^2$, as $m_H^2/m_t^2=\sum x_{ij}-4$. In the authors' $SU(N)$ conventions the single-light and mixed terms are

| Channel | Coefficient of $n_l$ | Coefficient of $n_l n_h$ |
| --- | --- | --- |
| $q\bar q$ | $2(N^2-1)(ND_l^q+E_l^q/N)$ | $2(N^2-1)F_{lh}^q$ |
| $gg$ | $(N^2-1)(N^2E_l^g+F_l^g+G_l^g/N^2)$ | $(N^2-1)(NH_{lh}^g+I_{lh}^g/N)$ |

For example, the full-colour gluon result at `chen1` with five light flavours and one top is $0$, $-5779.0557688$, $13779.1794984$, $168.7601470$ at powers $-4,-3,-2,-1$, respectively. The small simple-pole value comes from $5(-121.2432975+154.9953269)$. Blank cells in the original tables are exact zeros. Printed decimals have a half-unit last-place error attributed to rounding. The printed precision does not bound the authors' numerical integration. [Four primary tables and coupling scheme](https://arxiv.org/abs/2202.02913) · [All 416 primitive pole entries](chen_components.csv)

For eight independently compiled Born spin sums, the triple pole divided by the Born at one light flavour gives $-8/3$ for quarks and $-14$ for gluons, with maximum absolute difference $1.90\times10^{-8}$. Independent MadLoop helicity and spin-sum inputs are available for the lower one-loop gluon amplitude at these same points. There are five-light/one-top and zero-light/one-top loop results. The latter uses $5\mathcal M^{(1)}_{n_l=4}-4\mathcal M^{(1)}_{n_l=5}$ with identical top mass and couplings in two compiled models. Multiply the signed loop interferences by $16\pi^2$ to strip the coupling for $g_s=1$, with unit Higgs coupling. The MadLoop finite term converts to the $S_\epsilon$ convention by adding $-(\pi^2/12)V_{-2}$. These MadLoop rows use four-dimensional external helicities (HV). Matching the published spin sums also requires the CDR continuation of external spin algebra. [Born checks](leading_born_check.csv) · [Signed external-helicity one-loop inputs](chen_gg_one_loop.csv) · [MadLoop normalization](../README.md)

To convert couplings, write $a_f=\alpha_s^{(f)}/(4\pi)$ and $a_6=a_5(1+d_1 a_5+d_2 a_5^2)$. The Born amplitude carries one power of $\alpha_s$, hence $\mathcal M_{2,5}=\mathcal M_{2,6}+2d_1\mathcal M_{1,6}+d_2\mathcal M_0$. For $L=\ln(\mu^2/m_t^2)$ the required $d_1$ is

$$
2T_F n_h\left[\frac23L+
\epsilon\left(\frac{L^2}{3}+\frac{\pi^2}{18}\right)+
\epsilon^2\left(\frac{L^3}{9}+\frac{\pi^2 L}{18}-\frac{2\zeta_3}{9}\right)\right].
$$

In this convention $d_2$ through $\epsilon^0$ has no $n_l$ dependence. At the four $\mu=m_t$ points $d_1$ begins at $\epsilon^1$. The renormalized one-loop light contribution is finite in $q\bar q$ and has at most a simple pole in $gg$. Consequently the linear-light pole comparison at those four points works in both coupling schemes. The gluon-channel finite term can change. [Decoupling relation and counterterms, Appendix A.1](https://arxiv.org/html/2402.03301v3#A1)

## Two-loop master integrals

The 2024 Febres Cordero et al. archive includes canonical master definitions, differential equations, boundary data and four benchmark points for the leading-colour closed-light-quark contributions to both partonic channels. Its $T_1$, $T_2$ and crossed $ZT_2$ vectors carry 111, 19 and 19 entries, with 127 independent two-loop masters in total. The external momenta are all incoming in the order top, Higgs, antitop, parton, parton, with $v_{ij}=2p_i\cdot p_j$. Each loop uses $d^D\ell/(i\pi^{D/2})$ and causal $+i0$. The canonical normalizations and $\epsilon$ factors are defined in the source archives. [Febres Cordero et al., numerical results](https://arxiv.org/html/2312.08131v2#S6) · [2024 source and ancillary files](https://arxiv.org/src/2312.08131v2)

At the common point `s4`, the independent 2026 benchmark supplies 211 numerical PentagonFunctions++ values. The reproducer evaluates the published algebraic maps and multiplies each resulting two-loop Laurent series by $e^{-2\gamma_E\epsilon}$ to compare with the 2024 raw normalization. It compares 740 complex weights from the two releases. Their maximum $|I_{2026}-I_{2024}|/\max(1,|I_{2024}|)$ is $1.485\times10^{-12}$, at $T_1$ master 91, weight 3. The 2024 archive has 18 of the 19 $ZT_2$ rows at `s4`. Five weights for the missing row use the later archive's comparison input, with explicit provenance in `source_numeric`. The stored 480-row selection covers every $T_2$ master, the three eight-propagator $T_1$ masters 109–111, and the final two crossed masters at all four points. [Devoto et al., numerical comparison](https://arxiv.org/html/2611.12661v1#S5) · [2026 source and ancillary files](https://arxiv.org/src/2611.12661v1) · [Complex values](planar_master_samples.csv) · [Full comparison, archive-member hashes and rational points](planar_master_validation.json)

The first $T_2$ master has a separate exact check. Integrating the two-loop massless sunset with denominators $\rho_2,\rho_5,\rho_6$ and its published canonical numerator gives

$$
-\frac12(-v_{45}-i0)^{-2\epsilon}
\frac{\Gamma(1+2\epsilon)\Gamma(1-\epsilon)^3}{\Gamma(1-3\epsilon)}.
$$

Its weights 0–4 at all four physical points agree with the independent archived values to $1.64\times10^{-40}$ on the same scaled denominator. [Analytic and archival reproducer](check_planar_masters.py)

## Reproduction and comparison

Run from the repository root. The first two scripts download version-pinned primary archives once and check their SHA-256. Replays with an existing cache can omit `--download`. The planar comparison uses Python with `mpmath`. The optional compiled lower-order checks use the MG5_aMC 3.7.0 processes created by the one-loop benchmark script. All process sources and repeated outputs go to the selected work directories. [Archive extraction and colour projection](extract_references.py) · [One-loop process generation](../reproduce_full.py)

```sh
python3 benchmarks/oracle/two_loop/extract_references.py checks/oracle/two-loop-src checks/oracle/two-loop-data --download
python3 benchmarks/oracle/two_loop/check_planar_masters.py checks/oracle/two-loop-src checks/oracle/two-loop-data --download
python3 benchmarks/oracle/two_loop/qq_ir_remainder.py checks/oracle/two-loop-data/qq_cdr_remainder.csv
python3 benchmarks/oracle/reproduce_full.py /path/to/MG5_aMC_v3_7_0/bin/mg5_aMC checks/oracle/two-loop-lower-processes
python3 benchmarks/oracle/two_loop/check_leading_poles.py checks/oracle/two-loop-lower-processes checks/oracle/two-loop-born
python3 benchmarks/oracle/two_loop/chen_one_loop.py checks/oracle/two-loop-lower-processes checks/oracle/two-loop-lower
```

For an amplitude comparison, provide a candidate CSV keyed by `point,channel,scheme,epsilon_power` and one chosen value column, `five_light_one_top`, `n_l_only` or `n_l_n_h`. Each scope requires every one of its reference entries. Schemes are `bare`, `five_flavour_uv_ren`, `five_flavour_ms_hard` and `six_flavour_uv_ren` as appropriate. The default allowance for Agarwal values is three times the propagated numerical uncertainty plus $2\times10^{-12}\max(1,|V|)$. The Chen allowance adds $10^{-7}\max(1,|V|)$ to the propagated printing resolution to cover cancellation in the published pole combinations. The script exposes both tolerances. [Comparison code](compare.py)

```sh
python3 benchmarks/oracle/two_loop/compare.py qq-bare candidate.csv --projection n_l_n_h
python3 benchmarks/oracle/two_loop/compare.py qq-uv-finite candidate.csv
python3 benchmarks/oracle/two_loop/compare.py qq-hard candidate.csv
python3 benchmarks/oracle/two_loop/compare.py qq-poles candidate.csv
python3 benchmarks/oracle/two_loop/compare.py gg-poles candidate.csv
```
