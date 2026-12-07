# Signed three-parton correlations and scale dependence in gluon fusion

At the fourth Chen event with helicities $(+,-,+,+)$, the three-parton contribution to the simple pole is $-0.0292800749826-0.0962768310617i$ for $B=0.0107147346456$. Reversing its sign changes the full $\Gamma_1$ projection by $18.78362 B$, or 17.03% of its magnitude. For the opposite helicities $(-,+,-,-)$ the same sign reversal changes the full projection by 20.50%. All 128 fixed-helicity configurations at the eight benchmark points resolve this correlation. It cancels in every spin sum within $1.40\times10^{-15} B$. The helicities label the two incoming gluons, outgoing top and outgoing antitop in that order. [Signed results at three scales](scale_triparton_poles.csv) · [Independent colour calculation and residuals](scale_triparton_validation.json)

## Definition of the signed quantity

The entries are complex $2\langle M_0|M_2\rangle$, with the Born powers and two factors of $\alpha_s^{(5)}/(4\pi)$ removed. They use HV external helicities, an on-shell top mass and Yukawa coupling, and include all virtual flavours with five massless quarks and one massive top. Each row sums colour. The spin-summed rows also sum the 16 fixed-helicity entries, with no initial-state averages. The Buccioni point uses GeV$^{-2}$ with $m_t=175$ GeV. Other points are in top-mass units with unit Higgs vertex. Columns labelled **universal** are precisely $2\langle B|\Gamma_1 B\rangle/4$, the part of the simple pole determined by the Born alone. The full simple pole also contains the one-loop finite and first positive Laurent coefficients. [Primary infrared operator](https://arxiv.org/abs/2202.02913) · [Massive two-loop anomalous dimensions](https://arxiv.org/abs/1003.5827)

The independent charge construction starts from all eight Gell-Mann matrices, $t^a=\lambda^a/2$. It acts on the four explicit external colour indices of $t^at^b$, $t^bt^a$ and $\delta^{ab}\mathbf{1}$ with adjoint charges $-i f^{cab}$, left multiplication by $t^c$ for the top, and right multiplication by $-t^c$ for the antitop. The total charge vanishes within $9.72\times10^{-17}$ and the six dipoles close in this basis within $1.78\times10^{-15}$. In these conventions the correlation in $\Gamma_1$ is $8g(\beta)\ell[{\bf T}_1\cdot{\bf T}_2,{\bf T}_1\cdot{\bf T}_3]$, with $\beta=\operatorname{acosh}(p_t\cdot p_{\bar t}/m_t^2)-i\pi$ and $\ell=\log[(1-t_{13})(1-t_{24})/((1-t_{14})(1-t_{23}))]$ for dimensionless transfers. Acting separately with $i f^{abc}T_t^a T_{\bar t}^b T_{g_i}^c$ on the external indices yields opposite commutators for the two beams, each within $3.34\times10^{-16}$. Rotating to the singlet, antisymmetric octet and symmetric octet reproduces the sign and magnitude of the matrix printed by Chen et al. within $5.33\times10^{-15}$. MadLoop gives the signed Born bilinears for the projection. [Explicit implementation](scale_and_triparton.py) · [Three-parton correlation and physical continuation](https://arxiv.org/abs/0908.3676)

In the ordered basis the colour metric times the commutator is real and antisymmetric. The spin-summed Born density is real and symmetric, so its contraction with that matrix vanishes. The measured transpose-antisymmetry residual was $2.42\times10^{-15}$, and the largest imaginary entry of the summed Born density was $1.56\times10^{-17}B$. Fixed helicities have complex off-diagonal Born products and retain the correlation. [Numerical symmetry tests](scale_triparton_validation.json)

The native and independent $2\langle B|\Gamma_1 B\rangle/4$ projections agree at all 408 event, spin and scale combinations within $6.28\times10^{-13}$ on $\max(B,|V_{\rm ref}|)$. For the isolated three-parton term the maximum is $1.76\times10^{-13}$, or $1.12\times10^{-12}$ when normalized to $B$ alone. [Native comparison and sign-reversal test](scale_triparton_validation.json)

## Scale checks

All eight events use $\mu/m_t=1/2,1,2$. At the two additional scales the existing complete MadLoop executable evaluates each of 16 helicities with both CutTools and COLLIER. The 1,632 colour cells also include spin sums. The largest complex difference between the two independent integral reductions was $2.41\times10^{-10}B$. At Chen and Wang the native comparison evolves a separately saved central MadLoop helicity sum over colour, while the reference uses full ordered MadLoop bilinears evaluated anew at the displaced scale. The two calculations share the underlying MadLoop process at those events. At Buccioni the native code assembles all 164 one-loop graph weights against the published 82 scalars separately at each scale. Its upper-pole comparison uses the fresh MadLoop measurements as an independent finite-amplitude input. The three scale choices use the same external kinematics, unit couplings and fixed five-flavour coupling convention. [New MadLoop inputs](scale_one_loop_bilinears.csv) · [Preparation and per-event costs](scale_one_loop_cost.json) · [Input extraction](colour_scale_inputs.py)

Writing $L=\ln(\mu^2/m_t^2)$, the one-loop amplitude obeys

$$
 M_1(L)=e^{\epsilon L}M_1(0)+
 \frac{\beta_0}{\epsilon}(e^{\epsilon L}-1)M_0 ,
 \qquad \beta_0=\frac{23}{3}.
$$

The formula follows by scaling the bare integral and on-shell counterterms while keeping the coupling subtraction minimally subtracted. It reproduces every measured ordered colour cell through the finite part within $1.96\times10^{-9}B$. The independent two-loop test also uses the UV coupling evolution directly. Up to terms finite in $\epsilon$,

$$
 M_2(L)=e^{2\epsilon L}M_2(0)+
 \frac{2\beta_0}{\epsilon}(e^{2\epsilon L}-e^{\epsilon L})M_1(0).
$$

Comparison of the scale change from the latter formula with the explicit massive colour charges and freshly measured hard coefficients gives maximum signed discrepancies of $7.74\times10^{-15}$, $3.03\times10^{-15}$, $1.04\times10^{-10}$ and $1.49\times10^{-10}$ at powers $-4,-3,-2,-1$, on $\max(B,|\Delta V_{\rm ref}|,|\Delta V_{\rm direct}|)$. This comparison includes the **change** of the full simple pole for every helicity. The unknown constant $M_1^{(+1)}(0)$ cancels from that change. Absolute signed simple-pole values are tabulated independently for the Buccioni spin sum using the public one-loop contraction, which shares the published scalar inputs with native. [Two-loop scale calculation](cdr_scale_poles.py) · [Signed Buccioni higher-order hard input](authors_hv_single.json)

| $\mu/m_t$ | Real Buccioni HV $V_2[-1]$ | Imaginary Buccioni HV $V_2[-1]$ |
|---:|---:|---:|
| $1/2$ | $0.0318098462369$ | $0.566349974975$ |
| $1$ | $0.196181881619$ | $0.154621694188$ |
| $2$ | $0.110367922423$ | $-0.106786978471$ |

At the eight events, all 408 native complex poles at each of $\epsilon^{-4},\epsilon^{-3},\epsilon^{-2}$ agree with the explicit colour calculation within $6.24\times10^{-13}$, $6.28\times10^{-13}$ and $3.29\times10^{-9}$ on $\max(B,|V_{\rm ref}|)$. For the 34 Buccioni fixed-helicity and summed simple-pole changes from $m_t$ to the two displaced scales, this bound is $4.36\times10^{-10}$. For the three absolute Buccioni spin sums above it is $1.55\times10^{-12}$. [Native comparisons by coefficient and normalized residual](scale_triparton_validation.json)

For inclusive CDR, the seven published six-flavour tables are first converted to five active flavours at $\mu=m_t$. Evolving their four true poles gives 84 entries at three scales. The CDR $\epsilon^1$ Born spin coefficient follows from the CDR–HV difference of the central triple pole divided by 36. Its contribution to the central one-loop simple pole is $-12$ times this spin coefficient. The 63 native real upper poles, including 42 at displaced scales, fall within the propagated source and boosted-kinematics allowances. Their largest scaled errors are $1.14\times10^{-7}$, $1.97\times10^{-7}$ and $1.36\times10^{-6}$ in $-4,-3,-2$. The CDR simple-pole rows at all three scales serve as held-out predictions from the published massive poles and RG evolution. A direct native CDR simple-pole comparison at these seven events requires the inclusive one-loop $\epsilon^1$ coefficient with its evanescent external-spin terms. [Absolute CDR references](cdr_scale_poles.csv) · [Allowances and native comparison](cdr_scale_validation.json)

## Timing and reproduction

Preparing the existing MadLoop executable took 0.0069 s on this host. The 16 event/scale batches, each with 16 fixed-helicity calls, took 6.08 s with CutTools and 10.40 s with COLLIER on one thread. The timings include process startup and result I/O. They exclude generating and compiling MadLoop. The standalone NumPy run spent 0.0242 s building and checking the SU(3) charges, 0.0030 s building all 24 scale-dependent operators and 0.0504 s evaluating all 408 helicity and spin-sum projections. These three times exclude interpreter startup and file I/O. These are validation costs. [Per-batch MadLoop timings](scale_one_loop_cost.json) · [Colour preparation and projection timings](scale_triparton_validation.json)

The native example takes the authors’ one-loop ancillary directory to include the complete helicity amplitudes at the Buccioni point. The CDR invocation exports only the seven published infrared points. The two Python calculations then read the native CSVs and the frozen finite MadLoop inputs. [Native scale example](../../../examples/full_gluon_scale.rs) · [Public scalar samples at the fixed revision](https://github.com/Philipp-Alexander-Kreer/TTH/tree/13118efec74c5bfc81fba7c3df6194fea185f748/one_loop_amflow)

    python3 -B benchmarks/oracle/two_loop_gg/colour_scale_inputs.py /path/to/MG5/bin/mg5_aMC /path/to/previous/colour-campaign checks/oracle/scale-inputs
    cargo run --release --offline --locked --example full_gluon_scale -- /path/to/TTH/one_loop_amflow > checks/oracle/native-scales.csv
    cargo run --release --offline --locked --example full_gluon_scale -- --cdr > checks/oracle/native-cdr-scales.csv
    OPENBLAS_NUM_THREADS=1 python3 -B benchmarks/oracle/two_loop_gg/scale_and_triparton.py checks/oracle/scale-test --candidate checks/oracle/native-scales.csv
    python3 -B benchmarks/oracle/two_loop_gg/cdr_scale_poles.py checks/oracle/scale-test checks/oracle/scale-test/scale_triparton_poles.csv --candidate checks/oracle/native-cdr-scales.csv
