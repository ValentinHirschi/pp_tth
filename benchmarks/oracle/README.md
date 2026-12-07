# One-loop ttH matrix elements from MadLoop

[Quark channel](qqbar_madloop.csv) and [gluon channel](gg_madloop.csv) give independently generated QCD matrix elements at the five phase-space points in [one-loop-probes.json](../one-loop-probes.json). Each point has 16 helicities and an independently evaluated `sum` row. The external order is $(d,\bar d,t,\bar t,H)$ or $(g,g,t,\bar t,H)$. A sign in `helicity` is the physical HELAS helicity of the corresponding leg in the given partonic centre-of-mass frame. The scalar has helicity zero.

All entries have units GeV$^{-2}$. `born` is the colour-summed square $B=\langle M_0|M_0\rangle$. The Laurent columns are coefficients of $2\operatorname{Re}\langle M_0|M_1\rangle$ in $D=4-2\epsilon$. `light_im_eps_0` uses the imaginary part of the same inner product, including the factor of two. No spin or colour averages are included. To recover MadLoop's default initial-state averages, divide a fixed-helicity row by 9 for quarks or 64 for gluons, and a `sum` row by 36 or 256, respectively. The loop factor $1/(16\pi^2)$ is included. MadLoop extracts $(4\pi)^\epsilon/\Gamma(1-\epsilon)$ from the Laurent series. [MadLoop interface](https://cp3.irmp.ucl.ac.be/projects/madgraph/wiki/MadLoopStandaloneLibrary) · [Normalization, Eq. 2.1](https://pos.sissa.it/145/018/pdf)

The run uses MG5_aMC 3.7.0, model `loop_sm-no_b_mass`, CutTools, $m_t=173.3$ GeV, $m_H=125$ GeV, $\mu_R=1$ GeV, zero widths, $g_s=1$ and $|y_t/\sqrt{2}|=1$. The model has $N_c=3$, $T_F=1/2$ and $\lambda_{\rm HV}=1$ with four-dimensional external helicities. `full_ren` includes all QCD virtual graphs, rational terms and UV counterterms. The light flavours are massless, the heavy top is decoupled from the five-flavour $\overline{\rm MS}$ strong coupling, and the top mass, wave function and Yukawa counterterms use the on-shell scheme. The remaining poles are infrared poles.

## Massless-quark projection

`light` isolates one closed spectator up-quark flavour in $d\bar d\to t\bar t H$. The two diagrams insert the vacuum polarization into the two Born diagrams. The filter retains their two $R_2$ vertices. MG5 also generates external-top wave-function counterterms independently of diagram filtering. The reproducer zeros those four output coefficients in double and quadruple precision. This yields the **bare** light contribution. The imaginary run multiplies only the Born projector by $i$, so the returned real interference measures $2\operatorname{Im}\langle M_0|M_1\rangle$. A second generation selects all five massless flavours and provides a separate multiplicity check.

For $s=(p_1+p_2)^2>0$ the light contribution has $V_{-2}=0$, $V_{-1}=-B/(12\pi^2)$ and complex finite coefficient $V_0=V_{-1}[5/3+\ln(\mu_R^2/s)+i\pi]$. The one-flavour $\overline{\rm MS}$ coupling counterterm cancels $V_{-1}$. Across every nonzero helicity and sum row, the largest relative differences from the pole, real finite and imaginary finite identities were $5.4\times10^{-13}$, $1.5\times10^{-13}$ and $2.4\times10^{-12}$. The five-flavour result agreed with five times the one-flavour result to $5.4\times10^{-13}$.

## Literature check

[published.csv](published.csv) records three rational kinematic points, the dimensionless CDR Born coefficients $A_0,A_1$, and the one-flavour entries of Tables 1 and 2 in arXiv:2402.03301v3. For this check $m_t=1$, $m_H^2=12/23$ and $\mu_R^2=s/4$. The reproducer constructs physical four-momenta from the five invariants and evaluates a fresh spin sum. With $c=4\pi^2$, it compares $A_0=B/2$, $B_{l,-1}=cV_{-1}$, $\mathcal B_{l,0}=cV_0^{\rm Re}$ and $B_{l,0}=cV_0^{\rm Re}+cV_{-1}(A_1/A_0+\ln(4\pi)-\gamma_E-\ln(\mu_R^2/m_t^2))$. The largest absolute differences at the three points were $1.5\times10^{-14}$, $2.8\times10^{-13}$, $8.8\times10^{-13}$ and $4.8\times10^{-13}$, respectively. `B_l_1` records the paper's positive-order coefficient for a separate check by an evaluator supporting that order. [Equations 12, 21–23 and Appendix A.6](https://arxiv.org/html/2402.03301v3#A6)

The gluon Born and double poles reproduce the existing 80-helicity benchmark to $2.6\times10^{-12}$ relative. In the archived point's expanded-measure convention, the renormalized single pole is $V_{-1}+[\ln(4\pi)-\gamma_E]V_{-2}$. All 16 converted values agree with the earlier MadLoop single poles to $8.6\times10^{-12}$ relative. [Bare gluon coefficients](../madloop-helicities.csv) · [Renormalized single-pole comparison](../archived-single-pole.csv)

## Reproduce

Use a standalone MG5_aMC 3.7.0 installation with bundled CutTools, Python 3, GNU Fortran and Make. From this repository, run the command below with the path to that installation. The script writes generated process sources, input cards, full logs and regenerated tables into the specified empty work directory. It verifies all 170 tabulated rows against the checked-in data, the summed helicities, the five-flavour projection and the published results. All 476 evaluations in the recorded replay returned MadLoop stability code 211. MadLoop is used only to generate benchmark data. [Benchmark driver](driver.f) · [Reproduction script](reproduce.py)

```sh
python3 benchmarks/oracle/reproduce.py /path/to/MG5_aMC_v3_7_0/bin/mg5_aMC checks/oracle/replay
```

## Full absorptive parts and bare counterterm check

[Full complex Laurent series](full_laurent.csv) gives the real and signed imaginary parts of $2\langle M_0|M_1\rangle$ both before and after UV renormalization for both channels. Each pair uses identical kinematics, helicities, HV rational terms and MadLoop normalization. The bare run zeros every exported model coupling beginning `UV_` or `UVWFCT_` in the double- and quadruple-precision HELAS routines. The 80 bare gluon helicities agree with the earlier reference in Born, double, single and finite terms to relative differences below $3.7\times10^{-15}$, $2.6\times10^{-12}$, $9.5\times10^{-12}$ and $3.9\times10^{-11}$. Relative to the $S_\epsilon=(4\pi)^\epsilon e^{-\gamma_E\epsilon}$ convention, the extracted prefactors differ by $K_{\rm MG}/S_\epsilon=1-\pi^2\epsilon^2/12+O(\epsilon^3)$. Thus $V_0^{S_\epsilon}=V_0^{\rm MG}-(\pi^2/12)V_{-2}$.

The renormalized imaginary single-pole cross-check uses the final-pair velocity $\beta=\sqrt{1-4m_t^2/s_{t\bar t}}$ and $\kappa=(1+\beta^2)/(2\beta)$. For a given Born helicity, $\mathrm{Im}\,V_{-1}=B[(C_{\rm pair}-2 C_{\rm in})+\kappa(C_{\rm pair}-2C_F)]/(8\pi)$. Here $C_{\rm in}$ is $C_F$ for quarks and $C_A$ for gluons. The $q\bar q$ Born is an octet. For $gg$, an independent Born colour projection gives $C_{\rm pair}=3(1-B_1/B)$ with $B_1=2|J_1+J_2|^2/3$ in the ordered $(T^aT^b,T^bT^a)$ basis. All 85 gluon results agree with the predicted phase to $2.9\times10^{-11}$ relative. The subtraction of bare from renormalized includes helicity-dependent imaginary UV terms.

[Single-flavour gluon channel](gg_light.csv) contains the six diagrams with a spectator up-quark loop and their four matched rational terms, with every UV coupling off. There are two vacuum-polarization diagrams and four triangles. Both poles vanish. The eight opposite-helicity gluon configurations also have a zero finite term, and the spin-summed imaginary finite term vanishes. All nonzero components of the one-flavour run passed MadLoop's double-precision stability check. A relative-only check on a cancellation can return code 420. For this sector the replay accepts code 420 only when every loop coefficient is smaller than $10^{-25}B$ after quadruple-precision rescue. The separate five-flavour generation has 30 loops and 20 rational terms. Its difference from five times the one-flavour result never exceeds $1.2\times 10^{-12}B$. The table keeps the numerical residuals on zero entries.

[Renormalized one-light-flavour gluon channel](gg_light_ren.csv) comes from the difference between two complete UV-renormalized amplitudes. The four-flavour comparison removes closed up-quark loop topologies and the corresponding flavour entry from the UFO's UV vertices. This changes 164 virtual diagrams to 158, 71 rational terms to 67, and 236 UV diagrams to 220. The one-flavour UV contribution adds $B/(12\pi^2)$ to the real single pole. All other coefficients reproduce the bare projected result within $1.8\times10^{-12}B$ across 85 entries. This subtraction provides direct numerical targets for renormalized real and imaginary terms.

The following command regenerates the three supplementary tables, verifies the 80 archived bare gluon helicities, checks the imaginary single poles against the singlet/octet colour prediction, and checks the gluon flavour multiplicity. [Reproduction script](reproduce_full.py)

```sh
python3 benchmarks/oracle/reproduce_full.py /path/to/MG5_aMC_v3_7_0/bin/mg5_aMC checks/oracle/replay-full
```

## Warm single-core timing

The table gives milliseconds per physical point on an AMD EPYC 9754, pinned to one logical CPU. Each cell gives **one MadLoop spin-summed call / 16 separately requested fixed-helicity calls**. The entries are medians over seven batches. Each batch visits all five momenta ten times per entry point. A fresh process per channel and sector reads the card and runs one complete warm pass before timing. The timings measure the real virtual interference through $\epsilon^0$, with the Born returned by the same call, CutTools adaptive reductions and a requested relative accuracy of $10^{-9}$. Native results through $\epsilon^2$ cover two extra orders. [Per-batch timings, setup times and status counts](madloop_timing.json)

| Sector | archived | nearby2 | sqrt490 | sqrt750 | sqrt1200 |
| --- | ---: | ---: | ---: | ---: | ---: |
| $q\bar q$, one light flavour, bare | 0.121 / 0.506 | 0.122 / 0.504 | 0.121 / 0.502 | 0.121 / 0.503 | 0.121 / 0.505 |
| $gg$, one light flavour, bare | 0.696 / 72.00 | 0.692 / 70.25 | 0.693 / 70.14 | 0.694 / 70.62 | 0.690 / 70.54 |
| $q\bar q$, full, UV-renormalized | 2.936 / 21.95 | 2.925 / 21.90 | 2.950 / 22.03 | 2.944 / 21.84 | 2.952 / 21.89 |
| $gg$, full, UV-renormalized | 22.25 / 167.38 | 22.22 / 168.58 | 22.18 / 168.95 | 22.12 / 165.44 | 22.07 / 166.15 |

Reading and initializing the model took 1.80–2.08 ms. The first summed calls took 12.7, 13.8, 17.2 and 38.9 ms in table order. The timed values exclude these costs and compilation. For the fixed-helicity one-flavour $gg$ case, eight opposite-helicity rows per point caused CutTools to retry in quadruple precision and return code 420 on numerical zeros. All 2,800 such retries are included. Every summed call and every full-channel timing call passed in double precision. [Timing script](time_madloop.py) · [Fortran benchmark loop](timing.f)

```sh
python3 benchmarks/oracle/time_madloop.py checks/oracle/replay checks/oracle/replay-full checks/oracle/timing --cpu 0
```

## Closed-top quark channel and published full amplitudes

[Closed-top quark channel](qq_heavy.csv) contains 136 colour-summed helicity and spin-sum rows at the five physical points and the three `paper` points. Both topologies contribute. A massive top bubble corrects each of the two Born diagrams, and two fermion-flow orientations generate the off-shell $ggH$ triangle. The top-only selector retains two massive gluon rational terms and one $ggH$ rational term. `heavy_bare` zeros all UV couplings. `heavy_ren` is the difference of two complete UV-renormalized runs. The comparison run removes the closed-top topologies and the top contribution `G_UVt` to strong-coupling renormalization while preserving the external top, the tree couplings and the top mass, wave-function and Yukawa counterterms.

The decoupling counterterm adds $B/(12\pi^2)$ to the real single pole and $B\ln(\mu^2/m_t^2)/(12\pi^2)$ to the real finite term. The maximum real finite difference between this prediction and the five-plus-top minus top-excluded run was $3.0\times10^{-15}B$. With the CDR conversion above, the three spin-summed bare finite $B_h$ coefficients are 2.199908202270, −0.288838777846 and −2.872249045955. The three renormalized finite coefficients are 5.048942319980, 1.899234636078 and −0.538042902833. They agree with the published one-loop entries at their stated precision. [Tables 1 and 2](https://arxiv.org/html/2402.03301v3)

[Independent massive scalar integrals](closed-top-scalars.csv) gives the complex finite parts of $A_0(1)$, $B_0(s)$, $B_0(u)$, $B_0(h)$ and $C_0(s,u,h)$ from OneLOop at the same eight points. Here $s=(p_1+p_2)^2/m_t^2$, $u=(p_t+p_{\bar t})^2/m_t^2$ and $h=m_H^2/m_t^2$. Internal masses and the scale are one. The convention is the Minkowski $+i0$ prescription with $d^Dl/(i\pi^{D/2})$ and the $e^{\gamma_E\epsilon}$ measure through the finite term. Thus $A_0(1)=1/\epsilon+1$, the three bubbles have pole $+1$, and the triangle is finite. [Scalar driver](massive_scalars.f90) · [OneLOop](https://arxiv.org/abs/1007.4716)

[Full amplitudes at literature points](literature_madloop.csv) gives the signed complex bare and UV-renormalized series for three quark-channel points and the gluon-channel point in Eq. (8.1) of Buccioni et al. For the gluon point the fixture uses $m_t=\mu_R=175$ GeV, $m_H=125$ GeV and unit couplings. To compare the spin sum with Eq. (8.2), multiply by $(4\pi\alpha_s)^3 y_t^2/256$ with $\alpha_s=59/500$ and $y_t=82979727/120018599$. Their extracted prefactor is $(4\pi)^\epsilon\Gamma(1+\epsilon)$, so the converted finite term is $V_0^{\rm MG}-(\pi^2/6)V_{-2}$. The converted double pole, single pole and finite part are $(-0.7534887266,1.3691455783,0.8261366764)\times10^{-7}$. [Buccioni et al., Eqs. (4.1), (8.1) and (8.2)](https://doi.org/10.1007/JHEP03(2024)093) · [Authors’ exact benchmark parameters](https://github.com/p-a-kreer/TTH/blob/13118efec74c5bfc81fba7c3df6194fea185f748/tutorial.wl)

The script reuses the generated full-channel processes from the previous complex validation and generates both closed-top comparison processes afresh. It verifies all three tables and the published coefficients. [Reproduction script](reproduce_heavy.py)

```sh
python3 benchmarks/oracle/reproduce_heavy.py /path/to/MG5_aMC_v3_7_0/bin/mg5_aMC checks/oracle/replay-full checks/oracle/heavy
```

## Ordered one-loop scalar integrals

The six-event bank gives the complex $\epsilon^{-2},\epsilon^{-1},\epsilon^0$ coefficients of 33 ordered quark-channel and 82 ordered gluon-channel scalar masters. Five events use the archived physical momenta. The sixth, `authors`, uses the exact rational masses and invariants in Buccioni et al.'s ancillary input. The colour and helicity factors enter only when the amplitude coefficients multiply these scalar integrals. The tables identify each master by a zero-based column and the SHA-256 of the compact, sorted-key JSON representation. [690 ordered rows](ordered_scalar_bank.csv) · [Master keys](../master-bank-keys.json) · [Numerical errors](ordered_scalar_errors.csv) · [Validation report](scalar_bank_validation.json)

The raw integral uses $D=4-2\epsilon$, the measure $d^Dk/(i\pi^{D/2})$, denominators $(k+r_j)^2-m_j^2+i0$ and $m_t^2=\mu^2=1$. The interval on a key is $(r_i-r_j)^2$. The CutTools copy of OneLOop 3.6 in MG5_aMC 3.7.0 evaluates the scalar tadpoles through boxes in binary128. The conversion to the raw measure multiplies its Laurent series by $r_\Gamma=\Gamma(1-\epsilon)^2\Gamma(1+\epsilon)/\Gamma(1-2\epsilon)$. For infrared boxes the routing puts soft or collinear pairs on adjacent edges and keeps both diagonals hard. A second valid ordering repeats every binary128 call. [OneLOop](https://arxiv.org/abs/1007.4716) · [Scalar driver](scalar_bank.F90) · [Ordered-bank reproducer](reproduce_bank.py)

For a pentagon with $S_{ij}=(r_i-r_j)^2-m_i^2-m_j^2$, the reproducer solves $S b=\mathbf1$ in exact rational arithmetic. Its dimension identity gives $I_5^{4-2\epsilon}=\sum_i b_i I_{4,\hat i}^{4-2\epsilon}-2\epsilon(\sum_i b_i)I_5^{6-2\epsilon}$. The dimension-shifted pentagon is finite at the supplied generic points, so its contribution begins at $\epsilon^1$. An independent binary64 COLLIER run evaluates all ranks, including its direct five-point scalar routine. COLLIER uses its DD branch and a finite $\Delta_{\rm IR}^{(2)}=\pi^2/6$ shift to match the OneLOop convention before applying $r_\Gamma$. [Pentagon dimension recurrence](https://doi.org/10.1103/PhysRevD.80.036003) · [COLLIER, Eq. 12](https://arxiv.org/abs/1604.06792) · [COLLIER driver](scalar_bank_collier.f90)

Across the 690 rows the largest COLLIER differences by number of propagators are zero at the reported precision, $6.60\times10^{-16}$, $5.72\times10^{-15}$, $2.22\times10^{-14}$ and $5.94\times10^{-14}$. Each difference divides the absolute signed-component discrepancy by $\max(1,|\text{OneLOop binary128 component}|)$. Changing OneLOop to binary64 gives at most $1.74\times10^{-14}$ and changing its binary128 ordering gives $1.85\times10^{-32}$. Each error CSV gives the largest **absolute complex** difference per order across these three comparisons, with a floor of $10^{-28}\max(1,|z|)$. These are empirical numerical uncertainties. [Verification script](validate_bank.py) · [Full report](scalar_bank_validation.json)

The timelike massless bubble has finite part $2-\gamma_E-\ln s+i\pi$. The massive triangle with two on-shell gluons has finite part $[\ln((1+\beta)/(1-\beta))-i\pi]^2/(2s)$ with $\beta=\sqrt{1-4/s}$. Each formula agrees at all six events within $2.11\times10^{-34}$ on the same component scale. At the exact authors' point, all 82 complex entries were compared with their independent finite-regulator AMFlow data. The largest differences at $\epsilon^{-2},\epsilon^{-1},\epsilon^0$ are $1.99\times10^{-31}$, $1.55\times10^{-26}$ and $5.19\times10^{-22}$ using $|z_{\rm oracle}-z_{\rm AMFlow}|/\max(1,|\Re z_{\rm AMFlow}|,|\Im z_{\rm AMFlow}|)$. Every complex absolute difference is inside the corresponding ancillary fit uncertainty. [Authors’ archived inputs and results](https://github.com/Philipp-Alexander-Kreer/TTH/tree/13118efec74c5bfc81fba7c3df6194fea185f748/one_loop_amflow) · [Per-order comparison and denominators](scalar_bank_validation.json)

An additional 144 rows give the raw $\epsilon^1,\epsilon^2,\epsilon^3$ coefficients for all tadpoles and bubbles. The tadpole uses $\Gamma(1+\epsilon)/[\epsilon(1-\epsilon)]$. For the bubble, the reproducer integrates the first four logarithmic moments of $x m_0^2+(1-x)m_1^2-sx(1-x)-i0$, splitting at every real root. It uses 75-decimal arithmetic and tanh-sinh step halving. It checks the lower orders against OneLOop and the massless result against its all-orders gamma functions. The per-order error is the larger of the observed change and $10^{-43}\max(1,|z|)$. The worst normalized differences from the 13 ancillary elementary masters are $5.37\times10^{-23}$, $1.05\times10^{-18}$ and $9.27\times10^{-15}$, each inside the authors-point fit uncertainty. [Positive orders and absolute errors](ordered_elementary_positive.csv) · [Feynman-parameter reproducer](elementary_bank.py)

For the complete one-loop matrix, measured coefficient weights can begin at $\epsilon^{-1}$ for columns 0–7 and 10 in the quark channel and 0–7 and 12 in the gluon channel. A physical finite coefficient then receives the master’s $\epsilon^1$ contribution, and a physical $\epsilon^2$ coefficient receives its $\epsilon^3$ contribution. The higher-propagator controls above cover the two poles and finite term. [Negative-power columns and comparison of their positive orders](scalar_bank_validation.json)

The following commands reproduce the six-event bank from an independent MG5_aMC 3.7.0 installation with built CutTools, its COLLIER 1.2.9 library, and Python with mpmath. The final comparison uses the 82-master values fitted to the authors’ eight finite-regulator samples. Run the native export from the repository root. [Buccioni et al.](https://doi.org/10.1007/JHEP03(2024)093)

```sh
python3 benchmarks/oracle/reproduce_bank.py /path/to/MG5_aMC_v3_7_0/bin/mg5_aMC checks/oracle/bank-base
python3 benchmarks/oracle/elementary_bank.py checks/oracle/bank-base/ordered_elementary_positive.csv --raw-table checks/oracle/bank-base/ordered_scalar_bank.csv
cargo run --release --offline --locked --example master_bank -- published gg /path/to/TTH/one_loop_amflow values > checks/oracle/bank-base/published.json
python3 benchmarks/oracle/validate_bank.py checks/oracle/bank-base /path/to/MG5_aMC_v3_7_0/HEPTools/collier --positive checks/oracle/bank-base/ordered_elementary_positive.csv --published-values checks/oracle/bank-base/published.json
```

## Off-anchor physical points

The 1 TeV anchor has $m_t^2=526133493760001/17179869184$ GeV² and the corresponding exact rational $m_H^2$ from the ancillary configuration. The `authors_s1`, `authors_s2` and `authors_s3` events add $1/1000$, $2/1000$ and $3/1000$ to $s_{12}/m_t^2$, holding $m_H^2/m_t^2$ and all four beam–top transfers fixed. Momentum conservation determines $s_{34}$. The dimensionless transverse Gram determinants are 0.00361216, 0.00308717 and 0.00256185. The MadLoop frame has incoming parton 1 along $+z$, the top transverse momentum along $+x$, and positive antitop $p_y$, corresponding to the native negative orientation. [345 scalar rows](ordered_scalar_authors_physical.csv) · [Absolute errors](ordered_scalar_authors_physical_errors.csv) · [72 positive-order elementary rows](ordered_elementary_authors_physical.csv) · [Independent checks](scalar_authors_physical_validation.json)

The exact anchor has signed full bare and UV-renormalized results in both channels at $\mu_R=m_t$ and $1$ GeV. The three nearby events use $\mu_R=175$ GeV throughout and provide 102 signed rows, one per spin sum or helicity in each channel. Couplings, external colours and the loop normalization are the same as the five-event MadLoop reference. [68 anchor matrix elements](authors_madloop.csv) · [102 nearby matrix elements](authors_nearby_madloop.csv) · [Momentum reconstruction and MadLoop replay](authors_madloop.py)

The auxiliary `authors_cont1`, `authors_cont2` and `authors_cont3` instead add $1/50$, $2/50$ and $3/50$ to the same dimensionless invariant. Their transverse Gram determinants are −0.00641780, −0.01710150 and −0.02791438. These configurations supply scalar analytic-continuation checks outside the real phase space. Direct COLLIER agrees with the 345 physical and 345 auxiliary rows to $4.95\times10^{-16}$ and $6.84\times10^{-16}$ on the component scale defined above. [Analytically continued scalars](ordered_scalar_authors_nearby.csv) · [Absolute errors](ordered_scalar_authors_nearby_errors.csv) · [Verification](scalar_authors_continuation_validation.json)

```sh
python3 benchmarks/oracle/reproduce_bank.py /path/to/MG5_aMC_v3_7_0/bin/mg5_aMC checks/oracle/bank-physical --physical-nearby
python3 benchmarks/oracle/validate_bank.py checks/oracle/bank-physical /path/to/MG5_aMC_v3_7_0/HEPTools/collier --set physical
python3 benchmarks/oracle/elementary_bank.py checks/oracle/bank-physical/ordered_elementary_authors_physical.csv --nearby --raw-table checks/oracle/bank-physical/ordered_scalar_authors_physical.csv
python3 benchmarks/oracle/reproduce_bank.py /path/to/MG5_aMC_v3_7_0/bin/mg5_aMC checks/oracle/bank-continuation --nearby
python3 benchmarks/oracle/validate_bank.py checks/oracle/bank-continuation /path/to/MG5_aMC_v3_7_0/HEPTools/collier --set continuation
python3 benchmarks/oracle/authors_madloop.py checks/oracle/replay-full checks/oracle/authors-full
python3 benchmarks/oracle/authors_madloop.py checks/oracle/replay-full checks/oracle/authors-nearby-full --nearby
```

## Massive quark loop with the Higgs on the open top line

The gluon-channel check isolates closed massive-quark loops with the Higgs emitted by the external top line. In the validation model the internal spectator bottom has $m_b=m_t$, zero Higgs Yukawa and the top’s QCD colour representation. The external top retains unit Higgs Yukawa. Selecting only this spectator loop generates six virtual diagrams and four rational terms, two massive gluon propagator terms and two three-gluon terms. All UV counterterms are set to zero. The poles and the eight opposite-incoming-helicity finite terms vanish to numerical precision. The archived spin-summed finite interference is $(9.66624353851023\times10^{-7}+2.22087489948891\times10^{-6}i)$ GeV⁻². [85 signed entries](gg_open_heavy.csv) · [Generation and projection script](gg_open_heavy.py)

```sh
python3 benchmarks/oracle/gg_open_heavy.py /path/to/MG5_aMC_v3_7_0/bin/mg5_aMC checks/oracle/gg-open-heavy
```

## Simultaneous five-invariant validation

The events `authors_mix1`, `authors_mix2` and `authors_mix3` move all five independent invariants away from the same 1 TeV anchor. In the order $(s_{12},t_{13},t_{14},t_{23},t_{24})/m_t^2$, the displacement is $z(1,1/3,-1/4,1/5,-1/6)$ with $z=1/1000,2/1000,3/1000$. The Higgs and top masses are fixed, $\mu_R=175$ GeV, and the external four-vectors have the negative native orientation. Each matrix entry uses the same unit couplings and spin and colour conventions as the five archived points. Both channels provide 16 helicities and a separate spin sum per event, with signed complex bare and renormalized pole and finite terms. [102 MadLoop rows](authors_mixed_madloop.csv) · [Exact coordinates and external four-vectors](authors_mixed_path.json)

The transverse Gram determinants are 0.00388134729542, 0.00362540546410 and 0.00336899826163. Exact polynomial bounds certify positive outgoing energies and transverse phase space along the full real segment. Along the same complex coordinate, 1,130 labelled Cayley or chord-Gram determinants vary, 636 are nonzero constants, and 394 vanish identically. All propagator pinches of all 82 gluon masters are included, with the 33 quark masters a subset. Comparing each determinant’s constant term with its remaining coefficients bounds every varying determinant away from zero on $|z|\leq0.015974$. The real path and a detour through $z_{\rm target}/2+i z_{\rm target}/4$ therefore inherit the anchor’s causal branch. [Exact path calculation](authors_mixed_path.py) · [Rational bounds and nearest-root exclusion margin](authors_mixed_path.json)

The largest difference between binary128 OneLOop and independent COLLIER was $4.82\times10^{-16}$ across 345 ordered complex scalar rows. The denominator is $\max(1,|\text{OneLOop binary128 component}|)$. Seventy-two tadpole and bubble rows also provide the three positive Laurent orders. [Poles and finite terms](ordered_scalar_authors_mixed.csv) · [Absolute complex errors](ordered_scalar_authors_mixed_errors.csv) · [Positive orders](ordered_elementary_authors_mixed.csv) · [Numerical comparison](scalar_authors_mixed_validation.json)

```sh
python3 benchmarks/oracle/reproduce_bank.py /path/to/MG5_aMC_v3_7_0/bin/mg5_aMC checks/oracle/bank-mixed --mixed
python3 benchmarks/oracle/validate_bank.py checks/oracle/bank-mixed /path/to/MG5_aMC_v3_7_0/HEPTools/collier --set mixed
python3 benchmarks/oracle/elementary_bank.py checks/oracle/bank-mixed/ordered_elementary_authors_mixed.csv --mixed --raw-table checks/oracle/bank-mixed/ordered_scalar_authors_mixed.csv
python3 benchmarks/oracle/authors_madloop.py checks/oracle/replay-full checks/oracle/authors-mixed-full --mixed
python3 benchmarks/oracle/authors_mixed_path.py > checks/oracle/bank-mixed/authors_mixed_path.json
```

## Two-loop light-flavour interference

The independent two-loop tables cover full-colour quark and gluon poles at four physical points and quark finite terms at three further points. They give the single-light coefficient, the mixed $n_l n_h$ coefficient, their sum at $n_h=1$, and the result for five light flavours. Separate planar master comparisons cover four physical points through weight four. [Numerical references, schemes and reproduction](two_loop/README.md)
