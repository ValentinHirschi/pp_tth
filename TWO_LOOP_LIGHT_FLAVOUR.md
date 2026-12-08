# Two-loop light-quark contributions to tt̄H

We extract the coefficients of $n_l$ and $n_l^2$ in the interference $2\langle M_0|M_2\rangle$ with one massive top, $n_h=1$. The linear coefficient includes diagrams proportional to $n_l n_h$. The physical multiplicities are five and 25. The squared one-loop amplitude enters a separate part of the NNLO result.

## Gluon fusion by power of the light-flavour multiplicity

The labelled five-flavour inventory retains diagrams before removing scaleless contributions or identifying beam symmetries. Counts refer to labelled graph representatives. A single family can serve several graphs or flavour powers. [Complete inventory and definitions](benchmarks/two-loop-gg-full-family-inventory.json)

| Power of $n_l$ | Labelled graphs | Seven-line graphs | Eight-line graphs | Finite amplitude status |
|---|---:|---:|---:|---|
| 2 | 150 | 0 | 0 | Complete in HV and CDR |
| 1 | 2,215 | 360 | 110 | Complete mixed $n_l n_h$ coefficient. The remaining single-light terms include D0409 and D0937 |
| 0 | 3,313 | 888 | 435 | The 36 gluon and ghost self-energy insertions have integrated results. The nonplanar D0496 singlet numerator has a complete fixed-event scalar representation |

The one-light D0937 and zero-light D0496 graphs share a seven-line triangle. Its complete 312-target map has 8,656 rational coefficients on 1,434 six-line integrals. Three daughter sectors reduce to five lines. In T1 sector 95 all five invariants enter the 438-target map, which ends on two full-spectator integrals and 610 proper pinches. In sector 126 the inner triangle has been integrated for all 532 current single-light and 533 zero-light requests, through numerator degree four. The unit corner and its outer $\ell\cdot p_2$ moment have been integrated through both loops. The other 530 and 531 current words and seven-line mask 254 remain open. Two independent transports provide 38 canonical T1 masters at the exact circuit mass. The remaining pinches and nonplanar periods keep the full graph and amplitude reductions open. [Seven-line map and transport](reduction/NONPLANAR_MASK223.md) · [Sector 95](reduction/NONPLANAR_S95.md) · [Sector 126](reduction/NONPLANAR_S126.md)

The two native singlets also share their higher-sector requests. After removing certified scaleless sectors and setting aside the integrated three- and four-line terms, all 7,988 D0937 requests occur in the 8,308 D0496 requests. One joint application of the known seven-line mask-223 matrix takes 0.920 s at the archived point for both signed flavour coefficients. Its 312 parents generate 1,434 six-line daughters, of which 175 already occur in the input. This first substitution raises the joint list to 9,255 candidate integrals. [Shared input, exact daughter weights and validation](reduction/NONPLANAR_MASK223.md#a-common-higher-sector-reduction-for-the-two-flavour-projections)

At 500 GeV all 464 direct three-propagator words in the D0937 helicity-11 singlet and all 480 in D0496 have been integrated through the finite order. The signed finite sums are $-1.3343985+26.5028091i$ per $n_l$ and $341.30173-2364.30078i$ at $n_l^0$. Higher-sector reductions can supply further coefficients to these propagator sectors. [Signed three-propagator results, conventions and checks](reduction/NONPLANAR_THREE_LINE.md)

The same two singlets now have signed results for every direct four-propagator word with massless internal lines. Their finite sums are $-10.6039361+159.8473776i$ for D0937 and $12672.0869+17436.3105i$ for D0496. Across the full graphs, 122 scaleless sectors remove 1,993 and 2,049 direct words. Four additional sectors with a massive internal line have complete direct contributions of $294.9989446-946.6485473i$ and $-7545.43303+30630.40182i$ respectively. All 144 words in those four sectors reduce to two scalar integrals. Three published T1 rows at the two top crossings reproduce both signed graph sums from each of two boundaries. Point evaluation of all 144 words takes 0.190 s at 500 GeV and 0.207 s at fixed-mass paper1. [Massive bubble-insertion results](reduction/NONPLANAR_COINCIDENT_FOUR_LINE.md) [Four-line results, full scaleless census and replay](reduction/NONPLANAR_MASSLESS_FOUR_LINE.md)

Eight further four-line sectors have a pair of massless propagators separated by a null beam. All 240 direct D0937 terms and all 288 D0496 terms in these sectors have now been integrated through finite order. At the 500 GeV helicity-11 singlet their signed finite contributions are $3.357019625+67.598954093i$ and $27693.631953+14783.634703i$, respectively. The two-factor terms contribute $9.16\times10^{-12}+1.98\times10^{-10}i$ and $-1.46\times10^{-7}+1.42\times10^{-7}i$ at fixed fitted numerator input. The 288 distinct scalar integrals take 7.760 s to evaluate with the archived 500 GeV event mass, 7.860 s at the same five invariants with the exact rational mass ratio, and 5.347 s at fixed-mass paper1. [Symbolic reduction, signed contributions, validation and costs](reduction/NONPLANAR_NULL_PAIR_FOUR_LINE.md)

The remaining 16 sectors share a massless bubble and contribute 576 direct terms per graph. All 70 direct four-propagator sectors of both 500 GeV singlets are now integrated. The signed bare finite result is $1086.021507+35.194904i$ for the 2,125 D0937 terms per $n_l$ and $-15501.525553+42848.059102i$ for the 2,237 D0496 terms at $n_l^0$. Including the whole-graph scaleless sectors and direct three-line terms gives disjoint coverage of 3,307/11,295 and 3,435/11,743 words. For the last 16 sectors, collecting both numerators first gives the same 160 scalar moments as reducing their 576 distinct words. At one point the measured cold totals were 9.796 s reducing each graph separately, 4.910 s for the shared word set, and 5.413 s collecting the native numerators before reduction. Higher-sector feed-down, other projections and other graph families remain open. [Complete four-line results, amplitude projection and timings](reduction/NONPLANAR_FRACTIONAL_TRIANGLES.md)

## Complete quadratic light-flavour coefficient

With two closed massless-quark loops, the quark channel contains two successive vacuum polarizations in the gluon propagator. Gluon fusion also has a light triangle on the three-gluon vertex. At the archived 500 GeV event the finite UV-renormalized coefficient per $n_l^2$ is as follows, with $\mu^2=1$ GeV², unit couplings and no spin or colour average. Components consistent with zero at the printed precision are displayed as zero.

| Channel | HV finite, GeV⁻² | CDR finite, GeV⁻² |
|---|---:|---:|
| $q\bar q$ | $(5.86866-3.74525i)\times10^{-6}$ | $(5.86866-3.74525i)\times10^{-6}$ |
| $gg$ | $-2.19716\times10^{-8}$ | $+1.78414\times10^{-7}$ |

At 15 physical events, 720 signed spin sums agree with independent integer-dimensional Dirac traces and a gamma-function calculation. Median warm projections were 23.7 μs for quark annihilation and 56.4 μs for gluon fusion. All 28 published gluon pole values lie within rounding. One quark-channel finite benchmark differs by 3.32 of the paper’s quoted uncertainties. Evaluating the closed formula with the paper’s Born input reproduces the native finite coefficient to $5.69\times10^{-14}$ in the paper’s normalization. [Signed values and timings](benchmarks/two-loop-light-squared.json) · [Formulae, independent controls and replay](benchmarks/two-loop-light-squared.md)

## Finite mixed light–top term in quark annihilation

Two gauge-invariant contributions exhaust the $n_l n_h$ quark-channel amplitude at this order. With the Higgs on the open top line, one light and one massive vacuum polarization dress the s-channel gluon in both orders. With the Higgs on the top triangle, a light vacuum polarization dresses either attached gluon. The calculation retains both complex parts of each factor and constructs the signed helicity interferences. The table shows the real UV-renormalized coefficient in Agarwal et al.’s convention at $m_H^2/m_t^2=12/23$ and $\mu^2=s_{12}/4$. [Native implementation](src/two_loop/double_polarization.rs) · [Published Tables 1 and 2](https://arxiv.org/html/2402.03301v3)

| Paper point | Computed $C_{lh}$, finite | Published | Quoted uncertainty |
|---|---:|---:|---:|
| 1 | −52.05076134 | −52.05077 | 0.00008 |
| 2 | −42.53668811 | −42.5368 | 0.0001 |
| 3 | −33.04603537 | −33.0462 | 0.0002 |

The largest difference across the 12 nonzero bare and renormalized comparisons is 1.12 times the paper’s quoted numerical uncertainty. The two leading bare poles vanish at all three points. The ordinary one-light-loop finite terms with other colour factors require additional two-loop diagrams. In gluon fusion the open-top-line Higgs contribution includes its Ward completion. [All three paper points and five additional physical events](benchmarks/two-loop-mixed-fermions.json)

## Complete mixed coefficient in gluon fusion

The coefficient of $n_l n_h$ includes 50 distinct two-loop diagrams. Twelve attach the Higgs to the open top line and 38 attach it to a closed top loop. Eight of those 38 have both symmetric and antisymmetric colour components. The native calculation sums both ordered colours before forming the interference and retains each of the 16 fixed helicities. The physical coefficient has $n_l=5$ and $n_h=1$. [Native diagram inventory](benchmarks/two-loop-gg-mixed-parents.json) · [Signed ordered amplitudes](benchmarks/two-loop-complete-mixed-gg-helicities.json.gz)

At $\sqrt{s}=500$ GeV, $m_H=125$ GeV and $m_t=\mu=173.3$ GeV, the unaveraged $2\langle M_0|M_2\rangle$ per light flavour and one closed top gives the values below. Units are GeV⁻², $g_s=|g_{Htt}|=1$, and the two loop-measure factors $(16\pi^2)^{-2}$ are included. The additional CDR gluon polarizations change the bare and UV-renormalized finite spin sums. Their contribution cancels in the finite minimal hard spin sum. [Kinematics, five-flavour conversion and scalar error estimates](benchmarks/two-loop-complete-mixed-gg.json)

| Contribution | Real | Imaginary |
| --- | ---: | ---: |
| HV bare finite | −1.65457218234 × 10⁻⁷ | +3.18332968056 × 10⁻⁸ |
| HV five-flavour UV simple pole | +1.77430548790 × 10⁻⁷ | −1.12958025517 × 10⁻¹⁰ |
| HV five-flavour UV finite | −2.28410846709 × 10⁻⁷ | −1.09265485047 × 10⁻⁸ |
| CDR bare finite | +3.22438501771 × 10⁻⁷ | +3.21198244359 × 10⁻⁸ |
| CDR five-flavour UV finite | −7.27830799656 × 10⁻⁷ | −1.12130761350 × 10⁻⁸ |
| HV and CDR minimal hard finite | −2.05434278912 × 10⁻⁷ | −6.80305970326 × 10⁻⁹ |

The archive contains seven events and 112 fixed-helicity records. At five events an independent reconstruction from masked diagrams, massive form factors and COLLIER gives 400 signed fixed-helicity coefficients and 25 spin sums. The largest fixed-helicity difference divided by its Born value is $4.62\times10^{-14}$. At the first Chen event the real mixed simple pole is 154.99532693128 in the paper’s normalization, 0.502 of a quoted rounding interval from 154.995326944. Its native imaginary part is +1.00705385711. Building the parent projectors took 0.611 s. With the ordered scalar inputs available, the full finite projection took 2.75–2.82 s at the six dimensionful events and 2.89 s at Chen 1. Scalar source generation is a separate cost. [Independent class-based comparisons](benchmarks/two-loop-complete-mixed-gg-crosscheck.csv) · [Published gluon pole](https://arxiv.org/abs/2202.02913)

```sh
cargo build --release --locked --offline --example two_loop_mixed_gg
work=$(mktemp -d)
flock "/tmp/pp-tth-symbolica-$UID.lock" env SYMBOLICA_HIDE_BANNER=1 RAYON_NUM_THREADS=1 \
  target/release/examples/two_loop_mixed_gg --native "$work/chen1.json" > "$work/six.json"
python -B benchmarks/compact-mixed-gg.py "$work/six.json" --chen "$work/chen1.json" \
  --external-spins benchmarks/renormalization/closed-higgs-commutator-cdr.json --directory "$work"
python -B benchmarks/check-mixed-gg-finite.py "$work/independent.csv" \
  --native "$work/two-loop-complete-mixed-gg-helicities.json.gz"
```

### Closed-Higgs colour projections

Eight mixed light–top diagrams have a light vacuum polarization on the spacelike gluon between the heavy Higgs triangle and the open top line. The symmetric colour projection of this Compton amplitude gives the following real parts of the spin- and colour-summed interference at the archived 500 GeV event. The entries are per light flavour in GeV⁻² at $\mu^2=1$ GeV² with unit couplings.

| External-state prescription | Bare finite | UV-renormalized finite | Finite hard remainder after minimal IR subtraction |
|---|---:|---:|---:|
| Four-dimensional external helicities (HV) | $+3.2745621935\times10^{-6}$ | $-2.2991789565\times10^{-7}$ | $+1.5223221489\times10^{-6}$ |
| Dimensionally continued external-state sum (CDR) | $+3.7627694862\times10^{-6}$ | $-7.1812518839\times10^{-7}$ | $+1.5223221489\times10^{-6}$ |

The bare and UV-renormalized single poles are $-1.6838949921\times10^{-7}$ and $+1.6838949921\times10^{-7}$ GeV⁻² in both spin schemes. Minimal IR subtraction cancels the pole. At eight events the 408 bare, UV and hard single-pole checks agree with the independently projected MadLoop control within $4.59\times10^{-17}$ times the spin-summed Born square. At a separate event the published one-loop scalar inputs give 288 complex interference checks through $\epsilon^1$ with maximum absolute difference $1.23\times10^{-23}$ GeV⁻². The antisymmetric closed-top Higgs contribution has also been evaluated at six physical events at $\mu=m_t$. At the Buccioni 1 TeV event its finite HV bare, UV-renormalized and minimally subtracted hard interferences per pair of flavours are $(1.39707-5.83061i)\times10^{-8}$, $(0.650814-6.03377i)\times10^{-8}$ and $(1.02394-5.93219i)\times10^{-8}$ GeV⁻². Replacing each beam polarization by its four-momentum in separate runs gives finite two-loop residuals of $1.12\times10^{-13}$ and $4.44\times10^{-14}$ relative to the larger constituent current. Contraction at this event took 3.12 s. A separately masked MadLoop calculation combined with COLLIER tensor coefficients checks 102 hard helicity and spin-sum rows at the six events. [Closed-top antisymmetric current, scalar inputs and costs](benchmarks/closed-higgs-three-gluon.md) [Native graph IDs and signed coefficients](benchmarks/two-loop-closed-higgs-compton.json) · [MadLoop projections](benchmarks/oracle/gg_closed_higgs_compton.csv)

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

In gluon fusion, the six-line planar daughter of D0937 (single light) and D0496 (zero light) now has two signed words integrated through both loops. At 500 GeV their bare helicity-11 singlet finite sums are $2125.70390+5160.21382i$ and $-306121.78109-776155.79442i$, respectively. The unit word and the new $\ell\cdot p_2$ word use three canonical masters with two physical boundary checks. The remaining 530 and 531 current words in this sector, and the other sectors of these graphs, are still open. The replay from the transported masters took 1.433 s locally and 3.577 s on one UBELIX core. [Derivation, signed weights and transport costs](reduction/NONPLANAR_S126.md)

The native quark graph D108 has eight loop-dependent edges and seven distinct denominators. It has a light bubble on a gluon inside a five-point graph. Sampling its full numerator at $D=6,7,8$ took 7.23 s. An independent $D=9$ evaluation changed the projected result by $3.73\times10^{-14}$ on the reported scale. Pinching both copies of the dressed gluon, edges 8 and 11, gives the six-line $\tilde T_2$ top sector. D109 gives its published crossing. The native matcher preserves edge masses, powers, signed loop momenta and external labels. [Numerator measurements](benchmarks/two-loop-native-numerators.json) · [Exact family definitions](src/two_loop/published_families.rs)

Among the generated representatives with coupled loop momenta and exactly one closed light loop, 38 of 56 quark-channel and 98 of 332 gluon-channel denominator products map directly into the published penta-box family with fixed external labels. The latter include two of 22 eight-line gluon graphs. Two quark and six gluon graphs contain the complete six-line penta-bubble or its simultaneous beam and top crossing as a proper pinch. These inventory counts include scaleless diagrams. Allowing the incoming gluons or the outgoing top pair to exchange separately gives additional matches. Determining which new masters are needed also requires reducing daughters obtained by pinching individual propagators. [Graph counts, exact maps and independent archived inventory](benchmarks/two-loop-planar-family-coverage.json)

An exact triangle IBP removes the eight-line sector of 16 of those 22 gluon graphs at generic dimension, including positive integer propagator powers and polynomial numerators decomposed by degree in the inner loop. Four further graphs directly match the penta-box under crossings. D0937 and D0939 share one fixed-label nonplanar geometry. Its maximal cut reduces to three moments of a single quartic, verified over the rationals at two physical events and by direct period integration. The uncut graph still needs its daughter integrals and numerator coefficients. [Nonplanar cut derivation and tests](reduction/NONPLANAR_LIGHT_BOX.md) Across the complete five-flavour inventory, the triangle tests eliminate the eight-line sector of 196 of 545 graphs in 100 of 360 fixed-label geometries. The daughter integrals of these reductions still contribute. [Light-triangle identities](benchmarks/two-loop-triangle-rule.json) · [Two internal transfers](benchmarks/two-loop-full-triangle-rule.json) · [Additional on-shell transfers](benchmarks/two-loop-on-shell-triangle-rule.json)

![Direct penta-box coverage of native quark and gluon diagrams, grouped by number of distinct denominators](benchmarks/two-loop-planar-family-coverage.png)

RustFlow transported the published six-line $\tilde T_2$ and eight-line $T_1$ scalar systems starting from the authors’ AMFlow boundary at $s_0$. The table gives separate timings for preparing each path and solving its differential equations. Each signed complex coefficient through weight four is compared to a held-out DiffExp endpoint, on the scale $\max(1,|I|)$.

| Scalar family and path | Higgs to top mass regime | Complex checks | Prepare path | Transport | Largest scaled difference |
|---|---|---:|---:|---:|---:|
| $\tilde T_2$, 19 masters, $s_0\to s_2$ | Both endpoints above $m_H=2m_t$ | 95 | 0.77 s | 0.069 s | $7.83\times10^{-28}$ |
| $\tilde T_2$, 19 masters, $s_0\to s_1$ | Crosses to $m_H/m_t=0.715$ with the causal prescription | 95 | 1.59 s | 2.37 s | $1.11\times10^{-26}$ |
| $T_1$, all 111 masters, $s_0\to s_2$ | $m_H/m_t=3.37\to2.44$ | 555 | 18.30 s | 0.635 s | $2.99\times10^{-30}$ |
| $T_1$, all 111 masters, $s_0\to s_1\to s_4$ | Crosses to the physical ratio $m_H/m_t=125/173$ | 555 | 28.00 s | 9.30 s | $4.01\times10^{-28}$ |

On the below-threshold $s_1\to s_4$ path, starting from the authors’ DiffExp values at $s_1$, the 19-master calculation took 0.73 s for preparation and 0.373 s for transport. On the chained 111-master path, the first leg supplied both the values and all 13 square-root sheets at $s_1$. The two legs used 38 and 63 series expansions. All 555 endpoint coefficients also agree with a separate evaluation of the published pentagon functions to $1.49\times10^{-12}$ on the same scale. The 555 entries include 156 exact zeros in both reference tables and 19 further entries smaller than $10^{-29}$ in both. Five of the 15 highest-sector entries are nonzero at this precision. Starting the 111-master second leg from the transported intermediate boundary took 13.28 s of preparation and 3.40 s of solving. This benchmark covers one ordering of the 111-master $T_1$ system at one physical-mass point. The published planar basis spans 127 independent masters across $T_1$, $T_2$ and its crossing. A physical amplitude requires its graph-specific coefficients and the other sectors they multiply. [Transport runs and endpoints](benchmarks/master-bank-two-loop.json) · [Independent endpoint coefficients](benchmarks/oracle/two_loop_gg/planar_T1_s4.csv) · [Published equations and boundaries](https://arxiv.org/abs/2312.08131)

The first eight-distinct-denominator gluon numerator is D0409. Its closed light triangle connects to a bridge-free five-point graph. The 2,749 Cartesian polynomial terms per spin dimension took 23.12 s to reconstruct. A held-out $D=9$ sampling point gave a relative discrepancy of $3.03\times10^{-14}$. For helicity $(−,+,−,+)$ and ordered colour $T^aT^b$, the exported maximal-cut basis has 84 possible monomials in three irreducible scalar products. Exactly 20 have a nonzero supplied numerator coefficient, with degrees zero through three. The cut sets the eight propagator denominators to zero, so recovering the uncut graph also requires lower sectors. [Native numerator](benchmarks/two-loop-native-numerators.json) · [Monomials and signed weights](benchmarks/two-loop-D0409-scalar-requests.json)

At the same event, direct momentum differentiation gave 624 sparse IBP equations in 2,113 integral columns. At $D=37/10$ modulo $1{,}000{,}000{,}007$ they have rank 623. Independent elimination reproduces the five exported target maps onto 54, 54, 55, 219 and 219 six- and seven-line integrals. A native RustRed extension at fixed columns adds 49 independent rows, raises the rank to 672 and preserves the five signed maps. Two one-CPU UBELIX jobs replayed the direct and extended systems in 51.8 ms and 47.8 ms, respectively. The extended solve passes 21 held-out identities. [Cluster measurements and map digests](reduction/fixtures/two-loop-gg-d0409-ubelix.json) Restoring the denominator $l^2$ on native edge 9 adds 126 contact monomials, of which 15 have a nonzero supplied coefficient. Integrating the resulting massless inner bubbles gives 756 exact Feynman-parameter checks on the cut-induced basis and 378 on the contact basis. The resulting outer integrals still require reduction and evaluation. [Pointwise reduction and replay](reduction/cluster/README.md) · [Contact terms in the native numerator](benchmarks/two-loop-D0409-D5-contacts.json) · [Cut-induced bubble coefficients](reduction/fixtures/two-loop-gg-d0409-e9-outer.json) · [Contact bubble coefficients](reduction/fixtures/two-loop-gg-d0409-e9-contact-outer.json)

For the edge-9 pinch, combining these terms with their native signed weights and the seven outer recurrence substitutions took 2.15 s. In this helicity and colour the result multiplies 90 scalar integrals. Two retain all four outer spectator lines and 88 are proper pinches. The composition passes 840 individual checks and eight signed sum checks at two independent regulator values. The separate edge-12 pinch still enters the graph. [Weighted coefficients, input digests and validation](reduction/fixtures/two-loop-gg-d0409-e9-evidence.json)

At 500 GeV the signed edge-9 and edge-12 faces of bare D0409 sum to $-1331.2707+55971.6956i$ for helicity 5, ordered colour $T^aT^b$ and the affine spin fit. Edge 9 contributes $-208253.2191+1809.4550i$ and edge 12 contributes $206921.9484+54162.2406i$. The two faces together account for 105 of the 5,309 native numerator terms of this orientation. Switching the spin fit shifts their sum by $8.94\times10^{-7}$ in magnitude. The physical edge-9 fourth-order pole vanishes by a massless-quark numerator identity. The combined fourth-order pole remains unresolved. A separate scaleless-sector certificate removes 1,294 further words, leaving 3,910 in 79 sectors for this projection. [Joint projection and replay](reduction/D0409_COMPLETE_E9.md) · [Two edge-12 daughters](reduction/D0409_COMPLETE_E12.md)
