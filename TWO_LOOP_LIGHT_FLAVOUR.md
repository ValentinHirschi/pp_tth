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

The native infrared operator uses the five-flavour coupling $\alpha_s^{(5)}(\mu)$ with the top decoupled. Chen et al. use the six-flavour coupling. Their four events all have $\mu=m_t$, where the two conventions give identical poles for the linear-light coefficient. In the CDR external-state sum the largest absolute difference across the 32 comparisons, divided by the Born square, is $2.6011\times10^{-8}$ or less. The leading $\epsilon^{-4}$ coefficient vanishes. At $\epsilon^{-3}$ the ratio to Born is $-8/3$ for quark annihilation and $-14$ for gluon fusion, per light flavour with $[\alpha_s/(4\pi)]^2$ stripped. [Pole operator](src/two_loop_ir.rs) · [Numerical checks](benchmarks/two-loop-light-poles.json) · [Chen et al., Tables 1–4](https://arxiv.org/abs/2202.02913)

The gluon single pole also needs the one-loop hard interference at $n_l=0$ with the massive top retained. The four Chen checks use independent MadLoop inputs. At a fifth event the ordinary native 164-diagram, 82-master gluon calculation supplies that input using the published one-loop AMFlow boundary. All 16 signed HV single poles at that event agree with the MadLoop-input result to $3.97\times10^{-9}$ times their respective Born squares. [Native hard-input comparison](benchmarks/two-loop-light-poles.json)

![Comparison of the mixed finite term and the full two-loop light-flavour poles against published results](benchmarks/two-loop-light-validation.png)

The examples below reproduce the mixed term and the pole projection. Their numerical reference values appear only in the validation programs.

```sh
cargo run --release --locked --example two_loop_double_polarization
cargo run --release --locked --example two_loop_poles
```

## Two pure light-quark contributions

Two connected quark-channel contributions now have independently checked finite values. Each table entry is one light flavour's **bare** signed $2\langle M_0|M_2\rangle$ at the archived 500 GeV event. The test uses $m_t=173.3$ GeV and $\mu^2=1$ GeV² to retain large scale logarithms. The two columns are in GeV⁻² with the strong and top Yukawa couplings stripped.

| Native graph class | Real finite part | Imaginary finite part |
|---|---:|---:|
| Abelian correction inside the closed light-quark vacuum polarization | $+4.205021683\times10^{-6}$ | $-1.043966326\times10^{-6}$ |
| Light vacuum polarization on the gluon joining the two incoming quark lines, physical octet colour | $+8.176448516\times10^{-6}$ | $-9.032097456\times10^{-6}$ |

The first class contains the exchanged gluon and both quark self energies in the closed loop. At $\mu^2=-s$ its stripped finite value is $16\zeta(3)-55/3=0.899577117220175\ldots$. The second class has the colour factor $(C_F-C_A/2)T_F=-1/12$. Five finite-dimensional evaluations and the Laurent expansion through $\epsilon^2$ check its fractional-index massless triangle. Both classes have corresponding native graph IDs, signed momentum assignments and independent checks of the longitudinal numerator. Other pure-light colour contributions still enter the finite process amplitude. [Vacuum-polarization data](benchmarks/two-loop-abelian-vector-current.json) · [Incoming-quark vertex data](benchmarks/two-loop-incoming-quark-vertex.json) · [Native graph witnesses](benchmarks/two-loop-current-graphs.json) · [Form-factor reference](https://arxiv.org/abs/hep-ph/0507061)

For the connected five-line massless integral in the first class, RustRed/RustFlow computed a spacelike auxiliary-mass-flow boundary through $\epsilon^2$ in 101.1 s. It used 36 fit samples and 32 validation samples. Four signed endpoint comparisons, including causal continuation through the cut to $s>0$, agree with the independent gamma-function expansion within $2.70\times10^{-21}$ on the scale $\max(1,|I|)$. [Native boundary and endpoint coefficients](benchmarks/two-loop-massless-kite-amf-epsilon2.json)

## Five-point reduction and transport

The native quark graph D108 has eight loop-dependent edges and seven distinct denominators. It has a light bubble on a gluon inside a five-point graph. Sampling its full numerator at $D=6,7,8$ took 7.23 s. An independent $D=9$ evaluation changed the projected result by $3.73\times10^{-14}$ on the reported scale. Pinching both copies of the dressed gluon, edges 8 and 11, gives the six-line $\tilde T_2$ top sector. D109 gives its published crossing. The native matcher preserves edge masses, powers, signed loop momenta and external labels. [Numerator measurements](benchmarks/two-loop-native-numerators.json) · [Exact family definitions](src/two_loop/published_families.rs)

Among the generated representatives with coupled loop momenta and exactly one closed light loop, 38 of 56 quark-channel and 98 of 332 gluon-channel denominator products map directly into the published penta-box family. The latter include two eight-line gluon graphs. Two quark and six gluon graphs contain the complete six-line penta-bubble or its crossing as a proper pinch. Coverage measures signed denominator embeddings with fixed external labels. A reduction can have support in these families even when the original denominator product has no such embedding. [Graph counts, exact maps and independent archived inventory](benchmarks/two-loop-planar-family-coverage.json)

![Direct penta-box coverage of native quark and gluon diagrams, grouped by number of distinct denominators](benchmarks/two-loop-planar-family-coverage.png)

With the authors’ AMFlow boundary at $s_0$, RustFlow prepared the published 19-master $\tilde T_2$ system in 0.77 s and transported all five weights to $s_2$ in 69 ms. All 95 complex coefficients agreed with the independently tabulated DiffExp endpoint to $7.83\times10^{-28}$ on the scale $\max(1,|I|)$. A second endpoint took 111 ms. These figures time the six-line scalar sector. Evaluating a full graph still requires the IBP coefficients with the dressed gluon restored, plus its numerator projection. [Transport and endpoint values](benchmarks/master-bank-two-loop.json) · [Published families](https://arxiv.org/abs/2312.08131)

The first eight-distinct-denominator gluon numerator is D0409. Its closed light triangle connects to a bridge-free five-point graph. The 2,749 Cartesian polynomial terms per spin dimension took 23.12 s to reconstruct. A held-out $D=9$ sampling point gave a relative discrepancy of $3.03\times10^{-14}$. For helicity $(−,+,−,+)$ and ordered colour $T^aT^b$, the maximal cut leaves 84 nonzero terms in three irreducible scalar products. These signed terms specify physical targets for pointwise IBP reduction. The cut sets the eight propagator denominators to zero, so recovering the uncut graph also requires lower sectors. [Native numerator](benchmarks/two-loop-native-numerators.json) · [84 signed reduction requests](benchmarks/two-loop-D0409-scalar-requests.json)
