# Two-loop light-quark contributions to tt̄H

We extract the coefficient of $n_l$ in the interference $2\langle M_0|M_2\rangle$ with one massive top, $n_h=1$. It includes diagrams proportional to $n_l n_h$ and receives its physical multiplicity from $n_l=5$. The $n_l^2$ coefficient and the one-loop square enter different parts of the NNLO result. The calculations below keep bare and UV-renormalized quantities separate.

## Finite mixed light–top term in quark annihilation

Two gauge-invariant contributions exhaust the $n_l n_h$ quark-channel amplitude at this order. With the Higgs on the open top line, one light and one massive vacuum polarization dress the s-channel gluon in both orders. With the Higgs on the top triangle, a light vacuum polarization dresses either attached gluon. The calculation retains both complex parts of each factor and constructs the signed helicity interferences. The table shows the real UV-renormalized coefficient in Agarwal et al.’s convention at $m_H^2/m_t^2=12/23$ and $\mu^2=s_{12}/4$. [Native implementation](src/two_loop/double_polarization.rs) · [Published Tables 1 and 2](https://arxiv.org/html/2402.03301v3)

| Paper point | Computed $C_{lh}$, finite | Published | Quoted uncertainty |
|---|---:|---:|---:|
| 1 | −52.05076134 | −52.05077 | 0.00008 |
| 2 | −42.53668811 | −42.5368 | 0.0001 |
| 3 | −33.04603537 | −33.0462 | 0.0002 |

The largest difference across the 12 nonzero bare and renormalized comparisons is 1.12 times the paper’s quoted numerical uncertainty. The two leading bare poles vanish at all three points. The ordinary one-light-loop finite terms with other colour factors require additional two-loop diagrams. In gluon fusion the open-top-line Higgs contribution includes its Ward completion. [All three paper points and five additional physical events](benchmarks/two-loop-mixed-fermions.json)

## A finite closed-top-Higgs contribution in gluon fusion

Eight mixed light–top diagrams have a light vacuum polarization on the spacelike gluon between the heavy Higgs triangle and the open top line. The symmetric colour projection of this Compton amplitude gives the following real parts of the bare spin- and colour-summed interference at the archived 500 GeV event. The entries are per light flavour in GeV⁻² at $\mu^2=1$ GeV² with unit couplings.

| External-state prescription | Single pole | Finite term |
|---|---:|---:|
| Four-dimensional external helicities (HV) | $-1.6838949921\times10^{-7}$ | $+3.2745621935\times10^{-6}$ |
| Dimensionally continued external-state sum (CDR) | $-1.6838949921\times10^{-7}$ | $+3.7627694862\times10^{-6}$ |

Across eight events the 136 complex HV single-pole comparisons against an independently projected MadLoop amplitude agree within $4.59\times10^{-17}$ times the spin-summed Born square. At a separate event the published one-loop scalar inputs give 96 complex interference checks through $\epsilon^1$ with maximum absolute difference $7.48\times10^{-24}$ GeV⁻². The antisymmetric colour contribution and the remaining closed-top-Higgs diagrams enter the full mixed gluon-channel answer. [Native graph IDs and signed coefficients](benchmarks/two-loop-closed-higgs-compton.json) · [MadLoop projections](benchmarks/oracle/gg_closed_higgs_compton.csv)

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

| Quark-channel contribution | Real finite part | Imaginary finite part |
|---|---:|---:|
| $C_F T_F$ projection of the closed light-quark vacuum polarization | $+4.205021683\times10^{-6}$ | $-1.043966326\times10^{-6}$ |
| Light vacuum polarization on the gluon joining the two incoming quark lines, physical octet colour | $+8.176448516\times10^{-6}$ | $-9.032097456\times10^{-6}$ |

The four quark self-energy diagrams carry $C_F T_F$. The exchanged-gluon diagrams D093 and D101 each carry $(C_F-C_A/2)T_F$. The first row uses the $C_F T_F$ part of both exchanges, for which the longitudinal terms cancel against the self energies. Their remaining $-C_A T_F/2$ contributions belong in the non-Abelian sum and have a nonzero longitudinal projection before its other diagrams are added. At $\mu^2=-s$ the stripped Abelian finite value is $16\zeta(3)-55/3=0.899577117220175\ldots$. [Vacuum-polarization data](benchmarks/two-loop-abelian-vector-current.json) · [Native graph witnesses](benchmarks/two-loop-current-graphs.json)

The second row includes the full colour factor $(C_F-C_A/2)T_F=-1/12$ of D098 and D106. Five finite-dimensional evaluations and the Laurent expansion through $\epsilon^2$ check its fractional-index massless triangle. Full-process UV assembly uses the bare current in this table. The separately reported single-bubble subtraction is a check against the quark form factor. [Incoming-quark vertex data](benchmarks/two-loop-incoming-quark-vertex.json) · [Form-factor reference](https://arxiv.org/abs/hep-ph/0507061)

For the connected five-line massless integral in the first class, RustRed/RustFlow computed a spacelike auxiliary-mass-flow boundary through $\epsilon^2$ in 101.1 s. It used 36 fit samples and 32 validation samples. Four signed endpoint comparisons, including causal continuation through the cut to $s>0$, agree with the independent gamma-function expansion within $2.70\times10^{-21}$ on the scale $\max(1,|I|)$. [Native boundary and endpoint coefficients](benchmarks/two-loop-massless-kite-amf-epsilon2.json)

## Five-point reduction and transport

The native quark graph D108 has eight loop-dependent edges and seven distinct denominators. It has a light bubble on a gluon inside a five-point graph. Sampling its full numerator at $D=6,7,8$ took 7.23 s. An independent $D=9$ evaluation changed the projected result by $3.73\times10^{-14}$ on the reported scale. Pinching both copies of the dressed gluon, edges 8 and 11, gives the six-line $\tilde T_2$ top sector. D109 gives its published crossing. The native matcher preserves edge masses, powers, signed loop momenta and external labels. [Numerator measurements](benchmarks/two-loop-native-numerators.json) · [Exact family definitions](src/two_loop/published_families.rs)

Among the generated representatives with coupled loop momenta and exactly one closed light loop, 38 of 56 quark-channel and 98 of 332 gluon-channel denominator products map directly into the published penta-box family with fixed external labels. The latter include two of 22 eight-line gluon graphs. Two quark and six gluon graphs contain the complete six-line penta-bubble or its simultaneous beam and top crossing as a proper pinch. These inventory counts include scaleless diagrams. Allowing the incoming gluons or the outgoing top pair to exchange separately gives additional matches. Determining which new masters are needed also requires reducing daughters obtained by pinching individual propagators. [Graph counts, exact maps and independent archived inventory](benchmarks/two-loop-planar-family-coverage.json)

![Direct penta-box coverage of native quark and gluon diagrams, grouped by number of distinct denominators](benchmarks/two-loop-planar-family-coverage.png)

RustFlow transported the published six-line $\tilde T_2$ and eight-line $T_1$ scalar systems starting from the authors’ AMFlow boundary at $s_0$. The table gives separate timings for preparing each path and solving its differential equations. Each signed complex coefficient through weight four is compared to a held-out DiffExp endpoint, on the scale $\max(1,|I|)$.

| Scalar family and path | Higgs to top mass regime | Complex checks | Prepare path | Transport | Largest scaled difference |
|---|---|---:|---:|---:|---:|
| $\tilde T_2$, 19 masters, $s_0\to s_2$ | Both endpoints above $m_H=2m_t$ | 95 | 0.77 s | 0.069 s | $7.83\times10^{-28}$ |
| $\tilde T_2$, 19 masters, $s_0\to s_1$ | Crosses to $m_H/m_t=0.715$ with the causal prescription | 95 | 1.59 s | 2.37 s | $1.11\times10^{-26}$ |
| $T_1$, all 111 masters, $s_0\to s_2$ | $m_H/m_t=3.37\to2.44$ | 555 | 18.30 s | 0.635 s | $2.99\times10^{-30}$ |

On the below-threshold $s_1\to s_4$ path, starting from the authors’ DiffExp values at $s_1$, the 19-master calculation took 0.73 s for preparation and 0.373 s for transport. The 111-master result includes all three eight-line master integrals. A physical finite amplitude also needs its graph-specific coefficients and the other sectors they multiply. [Transport runs and endpoint values](benchmarks/master-bank-two-loop.json) · [Published equations, boundary values and conventions](https://arxiv.org/abs/2312.08131)

The first eight-distinct-denominator gluon numerator is D0409. Its closed light triangle connects to a bridge-free five-point graph. The 2,749 Cartesian polynomial terms per spin dimension took 23.12 s to reconstruct. A held-out $D=9$ sampling point gave a relative discrepancy of $3.03\times10^{-14}$. For helicity $(−,+,−,+)$ and ordered colour $T^aT^b$, the exported maximal-cut basis has 84 possible monomials in three irreducible scalar products. Exactly 20 have a nonzero supplied numerator coefficient, with degrees zero through three. The cut sets the eight propagator denominators to zero, so recovering the uncut graph also requires lower sectors. [Native numerator](benchmarks/two-loop-native-numerators.json) · [Monomials and signed weights](benchmarks/two-loop-D0409-scalar-requests.json)

At the same event, direct momentum differentiation gave 624 sparse IBP equations in 2,113 integral columns. At $D=37/10$ modulo $1{,}000{,}000{,}007$ they have rank 623. Independent elimination reproduces the five exported target maps onto 54, 54, 55, 219 and 219 six- and seven-line integrals. Restoring the denominator $l^2$ on native edge 9 adds 126 contact monomials, of which 15 have a nonzero supplied coefficient. Integrating the resulting massless inner bubbles gives 756 exact Feynman-parameter checks on the cut-induced basis and 378 on the contact basis. The resulting outer integrals still require reduction and evaluation. [Pointwise reduction and replay](reduction/cluster/README.md) · [Contact terms in the native numerator](benchmarks/two-loop-D0409-D5-contacts.json) · [Cut-induced bubble coefficients](reduction/fixtures/two-loop-gg-d0409-e9-outer.json) · [Contact bubble coefficients](reduction/fixtures/two-loop-gg-d0409-e9-contact-outer.json)

For the edge-9 pinch, combining these terms with their native signed weights and the seven outer recurrence substitutions took 2.15 s. In this helicity and colour the result multiplies 90 scalar integrals. Two retain all four outer spectator lines and 88 are proper pinches. The composition passes 840 individual checks and eight signed sum checks at two independent regulator values. The separate edge-12 pinch still enters the graph. [Weighted coefficients, input digests and validation](reduction/fixtures/two-loop-gg-d0409-e9-evidence.json)
