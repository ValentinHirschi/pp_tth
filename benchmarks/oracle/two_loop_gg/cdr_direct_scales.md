# Inclusive gluon-channel simple poles at three scales

The observable is the colour- and spin-summed $2\langle M_0|M_2\rangle$ with conventional dimensional regularization, on-shell top mass and Yukawa coupling, five active massless flavours and one decoupled massive top. The coefficients use $a=\alpha_s^{(5)}/(4\pi)$, $m_t=1$, a unit Higgs vertex and no initial-state average. The primary Chen and Wang tables give real interferences. [Chen et al.](https://arxiv.org/abs/2202.02913) · [Wang et al.](https://arxiv.org/abs/2402.00431) · [Real references at each scale](cdr_scale_poles.csv)

The central real reference sums all published colour and flavour components and converts the six-flavour result to five flavours. The two displaced references follow from coupling evolution. The native calculation reassembles the HV and evanescent external-spin projections, UV counterterms and colour mixing at each scale from the 82 transported master integrals. [Held-out reference construction](cdr_scale_poles.py) · [Native contraction](../../../examples/cdr_hard/transported.rs)

## Chen point 1

| $\mu/m_t$ | Independent real reference | Native real | Native imaginary | Native real minus reference |
|---:|---:|---:|---:|---:|
| 1/2 | 169566.20642342 | 169566.20644540 | 315298.78062216 | +2.19849e-05 |
| 1 | 211800.24779787 | 211800.24778309 | 38410.93747051 | -1.47810e-05 |
| 2 | 125846.35235997 | 125846.35231526 | -133297.02912761 | -4.47045e-05 |

All three real differences fit within the independent printing and RG allowances alone. The largest normalized difference is $3.56\times10^{-10}$ on $\max(B,|V_{\rm ref}|)$, and the central difference uses 0.506 of the printed half-width. The native calculation propagates a scalar uncertainty of about 0.102 in absolute units at each scale. The native graph projection and three-scale assembly took 138.39 s from the saved physical scalar vector. [Source data, errors and checksums](cdr_direct_scale_validation.json) · [Complete native outputs](../../renormalization/full-gluon-cdr.json) · [Transported physical scalar vector](../../transport/one-loop-chen1-solution.json)

## Chen point 2

| $\mu/m_t$ | Independent real reference | Native real | Native imaginary | Native real minus reference |
|---:|---:|---:|---:|---:|
| 1/2 | −17499.87681416 | −17499.87681185 | 19847.51868758 | +2.31345e−06 |
| 1 | −4193.53881693 | −4193.53881736 | 10977.95800640 | −4.29081e−07 |
| 2 | +1869.10423594 | +1869.10423429 | 4372.36469069 | −1.64819e−06 |

The three real differences each use less than 0.29 of the independent reference allowance. All 102 signed lower-order controls agree within $4.08\times10^{-11}$ times their respective Born values. Assembly from the saved 82 masters took 143.39 s across all scales. [Independent comparisons](cdr_direct_scale_validation.json) · [Native outputs](../../renormalization/full-gluon-cdr-chen2.json) · [Physical scalar inputs](../../transport/one-loop-chen2-solution.json)

## Open discrepancy at the Wang 2 TeV point

At $\mu=m_t$ the native real simple pole is **−4329.82745015**. The exact gluon-fusion reference gives **−3977.32381615** under the current five-flavour conversion. Table 2 gives the spin- and colour-averaged value −257.9766. Combining its individual colour components with their colour factors and flavour multiplicities gives the unaveraged sum −66042.0102326. The conversion multiplies this unaveraged sum by $2(0.173)^2$ and adds $-4\pi^2 B/3$, with $B=1.83754839595825$. The printed average gives an independent check of the component sum after multiplication by 256. [Wang et al., Table 2](https://arxiv.org/html/2402.00431v1#S6.T2) · [Component sums and rounding](boosted_interferences.csv)

| $\mu/m_t$ | Native real | Native real minus reference |
|---:|---:|---:|
| 1/2 | −16447.84054325 | −352.50498785 |
| 1 | −4329.82745015 | −352.50363400 |
| 2 | +1722.05173976 | −352.50200186 |

At the central scale the propagated scalar uncertainty is $2.73\times10^{-5}$, the printing allowance is $0.00167$, and the adopted allowance for the published kinematics is $0.00795$. All 102 signed lower-order comparisons agree within $2.45\times10^{-11}$ times their respective Born values. The native three-scale calculation took 138.0 s with its 82-master input already available. The absolute simple pole at this point remains unvalidated. The source of the discrepancy is under investigation. [Native spin sums, decompositions and errors](../../renormalization/full-gluon-cdr-boost1.json) · [Physical scalar inputs through $\epsilon^2$](../../transport/one-loop-boost1-solution.json)

Independent calculations reproduce the CDR Born contribution and finite colour mixing at 2 TeV. With these fixed, the native real one-loop hard interference at order $\epsilon$ exceeds the value required by the table by **58.75060567**. Its coefficient of −6 accounts for the two-loop difference. The published Buccioni helicity implementation independently reproduces the physical four-dimensional part using the same scalar integrals. [Positive-order calculation and reproduction](../../renormalization/wang-positive-order.md)

At 2, 5 and 10 TeV the separately assembled real $n_l^2$ and $n_l^1$ simple-pole coefficients, with one massive top, agree with all six published values within their printed rounding. At 2 TeV subtracting these two contributions from the inclusive native result gives an inferred coefficient independent of $n_l$ of **−2840.23491119**, compared with **−2487.73130160** in the converted reference. This constant includes closed massive-top contributions as well as graphs with no closed quark. Locating the discrepancy within that constant requires separating the inclusive positive-order one-loop inputs by flavour. Run `cargo run --release --offline --locked --example two_loop_poles -- --wang-flavours` to reproduce the six comparisons. [Flavour decomposition and signed differences](../../renormalization/wang-light-flavour-simple.json)

The native check writes its diagnostics and returns a failed comparison at this benchmark. From the repository root, reproduce it with the following command.

```sh
cargo build --release --offline --locked --example cdr_hard
flock "/tmp/pp-tth-symbolica-$UID.lock" target/release/examples/cdr_hard \
  benchmarks/transport/one-loop-boost1-solution.json transported boost1
```

## Imaginary parts

Let $B_1$ be the first $\epsilon$ coefficient of the CDR Born spin sum. It is real. The CDR corrections to $V_2[-3]$ and $V_1[-1]$ from this term are $36 B_1$ and $-12 B_1$, respectively. Consequently the imaginary parts of the fourth and third two-loop CDR poles equal their independently computed HV values. At 21 Chen/Wang event and scale combinations the maximum errors normalized to $\max(B,|\operatorname{Im} V_{\mathrm{ref}}|)$ are $5.53\times10^{-16}$ and $5.86\times10^{-15}$. The 14 displaced changes in the imaginary double pole agree within $6.94\times10^{-15}$ on the corresponding scale for differences. [Explicit HV charge calculation](scale_and_triparton.py) · [CDR comparison](cdr_direct_scale_validation.json)

For $L=\log(\mu^2/m_t^2)$ and $\beta_0=23/3$, the imaginary change of the simple pole obeys

$$
 \operatorname{Im}\Delta V_2[-1]
 =2L\operatorname{Im} V_2^{(-2)}(0)+2L^2\operatorname{Im} V_2^{(-3)}(0)
 +2\beta_0L\operatorname{Im}V_1^{(-1)}(0).
$$

The central imaginary double pole uses native CDR Born-spin and infrared operators combined with a separate central MadLoop finite measurement. Explicit SU(3) and independently measured signed MadLoop data give the remaining inputs. At Chen point 1 the predicted changes are $+276887.843151627$ and $-171707.966598093$ for $m_t/2$ and $2m_t$. They agree with the native differences within $1.65\times10^{-13}$ on $\max(B,|\Delta\operatorname{Im} V_2[-1]|)$. The absolute imaginary column in the table is the native prediction. [Independent central one-loop bilinears](gg_one_loop_colour_bilinears.csv) · [Scale and correlation conventions](scale_and_triparton.md)

## Reproduction

The first command produces the 21 separate native upper-pole rows. The second compares both Chen contractions against the independent references. The last command regenerates the second contraction from its scalar solution. [Native contraction and diagnostics](../../renormalization/full-gluon-cdr-chen2.json)

    cargo run --release --offline --locked --example full_gluon_scale -- --cdr > checks/oracle/native-cdr-scales.csv
    python3 -B benchmarks/oracle/two_loop_gg/cdr_scale_poles.py checks/oracle/cdr-direct benchmarks/oracle/two_loop_gg/scale_triparton_poles.csv --candidate checks/oracle/native-cdr-scales.csv --direct-cdr benchmarks/renormalization/full-gluon-cdr.json --direct-cdr benchmarks/renormalization/full-gluon-cdr-chen2.json
    cargo run --release --offline --locked --example cdr_hard -- benchmarks/transport/one-loop-chen2-solution.json transported chen2 > checks/oracle/native-cdr-chen2.json
