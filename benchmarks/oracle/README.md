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
