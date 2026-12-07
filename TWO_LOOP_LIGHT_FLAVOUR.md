# Two-loop light-quark contributions to tt̄H

We extract the coefficient of $n_l$ in the interference $2\langle M_0|M_2\rangle$ with one massive top, $n_h=1$. It includes diagrams proportional to $n_l n_h$ and receives its physical multiplicity from $n_l=5$. The $n_l^2$ coefficient and the one-loop square enter different parts of the NNLO result. The calculations below keep bare and UV-renormalized quantities separate.

## Finite mixed light–top term in quark annihilation

Two gauge-invariant contributions exhaust the $n_l n_h$ quark-channel amplitude at this order. With the Higgs on the open top line, one light and one massive vacuum polarization dress the s-channel gluon in both orders. With the Higgs on the top triangle, a light vacuum polarization dresses either attached gluon. The calculation retains both complex parts of each factor and constructs the signed helicity interferences. The table shows the real UV-renormalized coefficient in Agarwal et al.’s convention at $m_H^2/m_t^2=12/23$ and $\mu^2=s_{12}/4$. [Native implementation](src/two_loop/double_polarization.rs) · [Published Tables 1 and 2](https://arxiv.org/html/2402.03301v3)

| Paper point | Computed $C_{lh}$, finite | Published | Quoted uncertainty |
|---|---:|---:|---:|
| 1 | −52.05076134 | −52.05077 | 0.00008 |
| 2 | −42.53668811 | −42.5368 | 0.0001 |
| 3 | −33.04603537 | −33.0462 | 0.0002 |

The largest difference across the 12 nonzero bare and renormalized comparisons is 1.12 times the paper’s quoted numerical uncertainty. The two leading bare poles vanish at all three points. The ordinary one-light-loop finite terms with other colour factors require additional two-loop diagrams. In gluon fusion, the current calculation includes the Ward-completed bare mixed class with the Higgs on the open top line. [All three paper points and five additional physical events](benchmarks/two-loop-mixed-fermions.json)

## Full linear-light poles in both channels

The native infrared operator predicts the four UV-renormalized poles of the coefficient linear in $n_l$ at fixed $n_h=1$. Across eight channel/event combinations the largest absolute difference from the published real coefficients, divided by the Born square, was $2.61\times10^{-8}$. The leading $\epsilon^{-4}$ coefficient vanishes. At $\epsilon^{-3}$ the ratio to Born is $-8/3$ for quark annihilation and $-14$ for gluon fusion, per light flavour and in the $[\alpha_s/(4\pi)]^2$ convention. The gluon single pole also depends on the one-loop hard interference evaluated at $n_l=0$ with the massive top retained. The validation supplies that quantity from independent MadLoop runs. These pole checks use Chen et al.’s six-flavour coupling and CDR external-state sum. [Pole operator](src/two_loop_ir.rs) · [Numerical checks](benchmarks/two-loop-light-poles.json) · [Chen et al., Tables 1–4](https://arxiv.org/abs/2202.02913)

![Comparison of the mixed finite term and the full two-loop light-flavour poles against published results](benchmarks/two-loop-light-validation.png)

The examples below reproduce the mixed term and the pole projection. Their numerical reference values appear only in the validation programs.

```sh
cargo run --release --locked --example two_loop_double_polarization
cargo run --release --locked --example two_loop_poles
```
