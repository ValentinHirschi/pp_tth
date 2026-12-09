# Double-heavy double virtual for top-pair plus Higgs production

The two fixed events below give the `n_h²` coefficient of the NNLO double virtual in quark annihilation and gluon fusion. The interference is signed. At 1 TeV the quark-channel finite bare total is negative, while its five-flavour UV-renormalized total is positive. This is the contribution of two closed top traces. Setting `n_h=1` gives its physical flavour multiplicity.

## Finite physical results

All entries are in GeV⁻², with unit `g_s` and `y_t/√2`, one factor `1/(16π²)` per loop, summed colours and 16 physical HV helicities per event and channel. Incoming spins and colours are unaveraged. Define `I=2 Re Σ M₀* M₂,hh` and `S=Σ |M₁,h|²`.

| √s | Channel | Scheme | I | S | I + S |
|---|---|---|---:|---:|---:|
| 500 GeV | qqbar | bare | +6.860237453170e−6 | +3.373630588433e−6 | +1.023386804160e−5 |
| 500 GeV | qqbar | UV | +5.005634571448e−7 | +1.937935904207e−7 | +6.943570475655e−7 |
| 500 GeV | gg | bare | +3.708984656617e−6 | +1.651534697568e−7 | +3.874138126374e−6 |
| 500 GeV | gg | UV | +2.737299982053e−8 | +1.651534697568e−7 | +1.925264695773e−7 |
| 1 TeV | qqbar | bare | −1.280595689780e−8 | +5.185748842504e−9 | −7.620208055294e−9 |
| 1 TeV | qqbar | UV | −5.614553183101e−9 | +8.781450699852e−9 | +3.166897516751e−9 |
| 1 TeV | gg | bare | +2.264549205295e−8 | +4.521040555144e−7 | +4.747495475674e−7 |
| 1 TeV | gg | UV | +1.041997705133e−8 | +4.521040555144e−7 | +4.625240325658e−7 |

At 500 GeV, `m_t=173.3 GeV` and `μ=1 GeV`. At 1 TeV, `m_t=μ=175 GeV`. The machine-readable tables retain complex `2⟨M₀|M₂⟩`, the one-loop square and the complex diagnostic sum through ε⁰. Taking the real part gives the physical table above. The square convolves coefficients at real ε with complex conjugation on the left, including the positive one-loop orders required by poles. Structural ε⁻⁴ and ε⁻³ coefficients vanish. The two-loop ε¹ coefficient is outside the exported depth. The bare finite term already consumes ε¹ of the one-loop parents. [Fixed momenta and helicities](fixtures/fixed_events.json.gz) · [Signed coefficients and errors](fixtures/results.json)

## Reproduce the result

The default check uses Python 3.10+ and its standard library. It audits all directed routes, reconstructs the 64 helicity rows, checks the CDR literature data and recomputes the separate physical-current controls. It can run from a Git archive.

```sh
make -C double_heavy_double_virtual check
```

For a new native production run, supply a fresh output directory. The target builds the two Rust examples, regenerates the full inventories, runs both numerical grids with the project’s licensed launcher and compares the new amplitudes. The JSON report contains the propagated error terms, signed complex coefficients and full external-current comparison. The timing receipt records each command separately. The native run reads the checked-in ordered master inputs. Running `independent.py` also permits a direct comparison to a new native export. [Native input and source hashes](fixtures/manifest.json)

```sh
make -C double_heavy_double_virtual regenerate OUT=/absolute/path/to/new-output
python -B double_heavy_double_virtual/check.py --check /absolute/path/to/new-output/result.json --exact
python -B double_heavy_double_virtual/independent.py --check /absolute/path/to/new-output/result.json
```

`--exact` compares every native field after removing the wall-clock timing objects. For graph generation alone use `regenerate-census`. The native `--fast` flag selects coarse 64/48-node grids for development. At 500 GeV its finite 64-node transfer vertices changed by up to 4.94e−5 relative per helicity and its real UV interference changed by 3.93e−12 GeV⁻². The release comparison requires 360/280 nodes. A quark-only native export carries `gg: false` and a null gluon contribution. The complete replay checks both channels, every helicity, every required Laurent order, all graph classes and the signed external anchors.

## Graph coverage

The coefficient of `n_h²` selects two closed top traces in the amputated QCD graphs for `qqbar, gg → ttH`. At two loops each such graph contains two one-loop massive fermion cycles. Collapsing each cycle to a point leaves a tree. Every gluon that joins the cycles or the open line thus carries a fixed external momentum. With incoming beams `p1,p2`, outgoing top pair `K=p3+p4` and Higgs `pH`, the bridge labels below are `s=(p1+p2)²`, `K=K²` and `r_a=(pH−p_a)²`.

| Higgs placement and subgraphs | qqbar | gg | Dressing |
|---|---:|---:|---|
| Open line, two successive vacuum polarizations | 2 | 2 | s |
| Open line, massive three-gluon vertex and vacuum polarization | 0 | 4 | s |
| Closed-H box and vacuum polarization | 0 | 6 | K |
| Closed-H Compton term and vacuum polarization | 0 | 8 | four per beam at r_a |
| Closed-H triangle with a vacuum polarization on either bridge | 4 | 12 | two per allowed bridge, K and s (both channels), K and r_a (gg) |
| Closed-H triangle with a massive three-gluon vertex | 0 | 12 | four in each of the s, r_1 and r_2 channels |
| **Directed graphs** | **6** | **44** | |

The quark generator enumerates 647 labelled fermionic graphs with at least one closed trace. Its filter admits every two-top-trace graph. The unrestricted gluon generator enumerates 5,678 labelled graphs. Both use five active light flavours and the project’s amputated graph model. Among the selected graphs every massive edge belongs to one of the two closed cycles or to the open top line. The directed routes retain the fermion PDGs, edge momenta, propagator powers, external vertices, graph weights and labels. Both cycle momenta have disjoint support. The two closed-fermion signs multiply to +1. The external fermion-ordering sign is −1 in qqbar and +1 in gg, and the labelled automorphism factor is one. The two identical bubbles on one gluon line occur once for each Higgs placement. Gluon external-leg self-energies belong in the on-shell residues in the UV assembly. The census checks their exclusion by the generator and by direct inspection of every bridge. A closed top in a quark/top self-energy already costs two loops and supplies only one trace. A Higgs self-energy requires extra Yukawa couplings. Tadpole colour traces vanish, every internal top cycle contains a massive propagator, and every allowed cycle contains at least two edges.


The quark product is `P_s² B + (P_s+P_K) T_H`, with `P` the massive vacuum polarization and `T_H` the closed-H one-loop triangle. In gg the open-H graphs give `P_s W_h J`, where `W_h` already includes the vacuum and proper-vertex terms. Each closed-H parent receives one polarization on each allowed bridge. Replacing the three-gluon tree vertex in the triangle parents supplies the additional 12 directed graphs. The six one-loop closed-H groups contain 20 directed parents. This accounts for every generated graph in the selected monomial. The remaining contributions to the full zero-light two-loop coefficient have other numbers of closed top traces. [Directed graph IDs and bridge assignments](fixtures/census.json) · [Native generator](../examples/double_heavy_qqbar_census.rs)

## UV, external states and signs

Both schemes use the physical `+i0` continuation, with `Δ−i0` in Feynman parameters. The bare measure per loop is `d^D k/(iπ^{D/2}) exp[ε(γ_E+ln(μ²/m_t²))]`. The five-flavour result uses an MS-bar coupling with the top decoupled at zero momentum and on-shell mass, Yukawa and residues. Per heavy flavour define `z=(4/3)T_F/(16π²) exp[ε(γ_E+ln(μ²/m_t²))] Γ(1+ε)/ε`. The native UV module supplies these amplitude-level terms.

| Channel | M₁,h after UV renormalization | M₂,hh after UV renormalization |
|---|---|---|
| qqbar | M₁,h + z B | M₂,hh + 2z M₁,h + z² B |
| gg | M₁,h | M₂,hh + z M₁,h |

In the quark channel the same map follows by replacing both vacuum polarizations by `P+z`. In gg the external gluon residues cancel the one-loop heavy correction multiplying the Born and the double-heavy Born counterterm. The diagram subset and these residues together account for amputated external lines. A further external vacuum insertion would double-count them. The one-loop heavy gluon amplitude is finite. Its bare and UV-renormalized squares coincide.

Gluon polarizations are four-dimensional and transverse, with each incoming gluon serving as the other’s axial reference. External top spinors use the physical masses. The internal numerator trace retains `D=4−2ε`, including its transverse average. The ordered gg colour basis is `(TᵃTᵇ,TᵇTᵃ,δᵃᵇ1)`. The checker sums the eight SU(3) generators explicitly. The quark Born octet has norm 2. The independent check evaluates the longitudinal proper-vertex Ward identity on every physical top-spin state and both transfer kinematics. The supplied results describe the physical helicity sum in this gauge.

The directed orientation difference has local UV residue `+8/3` times the ordered tree. The colour trace fixes the real multiplier `1/(64π²)` for that difference. Beam exchange reverses the commutator. For each transfer the real Hgg* form factor is integrated directly from the signed Feynman-parameter numerator `1−4 x₂x₃`. The all-helicity projection on the native parent is an independent normalization check of this step, with maximum relative discrepancy below 4e−13. It supplies no fitted parameter to the released integral. The box ε⁰ and colour-projection MadLoop tables enter the independent validation. The native central values use the frozen scalar bank. The exact all-helicity error-propagation formula for the fitted diagnostic and its two-vertex envelope are in the precision report. [Native sewing](../examples/double_heavy_born_and_square.rs) · [Massive tensor integrals](../examples/double_heavy_born_and_square/vertex.rs)

The finite numbers above are UV-renormalized amplitudes and squares. In minimal five-flavour IR subtraction the pole operator through two loops has no explicit heavy-flavour multiplicity. Its product with a one-loop amplitude is at most linear in `n_h`. Hence its `n_h²` subtraction from the interference is zero in this convention. The checked gluon IR operator predicts zero at every pole, and both channel results are finite after the UV map. The quark result here uses this analytic flavour-counting argument and the native UV pole cancellation. Other definitions of a hard remainder require their own subtraction convention. [Agarwal et al., infrared operator in the decoupled theory](https://arxiv.org/html/2402.03301v3#S2.SS5)

## Independent numerical coverage

- Quark annihilation is rebuilt from explicit Weyl spinors and the two Higgs emission currents, analytic-cut vacuum polarizations and a separate parameter integral for the two Hgg* currents. Across all bare and UV poles, finite interferences, squares and signed sums, the maximum absolute complex discrepancies are 7.17e−20 and 2.29e−21 GeV⁻² at 500 GeV and 1 TeV.
- For gluon fusion the independent calculation rebuilds six non-box graph classes (38/44 graphs). It reduces the oriented massive three-gluon tensor to scalar A₀, B₀ and C₀ and fixes the colour factor before any amplitude comparison. Both the real and imaginary parts of the bare class sums at ε⁻¹ and ε⁰ agree, within 1.31e−12 and 2.10e−12 relative respectively at the two events. The R₁ and R₂ Ward identities agree within 1.6e−13 relative on the tested helicities. For the six bare boxes a separate check replaces all 14 massive scalar inputs through ε¹ using a published eight-regulator AMF boundary at 1 TeV and its mass-ray transport at 500 GeV. The raw ε¹ differences in the three box integrals are below 9.72e−15 and 1.16e−16 respectively. The ε¹ box numerator, reduction and Born projection in this check are shared. An independent ε¹ tensor-box amplitude is still open. [Six-box master replacement](fixtures/box_masters.json)
- The six-box UV coefficient is `(P_K+z) A_box`. Its simple pole cancels, leaving only the finite parent. An independently masked MadLoop run supplies that complex parent, completing the independent UV spin-summed interference at both events. Separate MadLoop symmetric and antisymmetric colour projections determine the finite one-loop square in each of the 16 helicities. The independent minus native physical UV totals are +2.27434e−18 and −7.80858e−20 GeV⁻². [External six-box parents](../benchmarks/oracle/two_loop_gg/closed_higgs_boxes.csv) · [External colour projections](../benchmarks/oracle/two_loop_gg/closed_higgs_colours.csv) · [Independent replay](independent.py)

The spacelike transfer virtualities in units of `m_t²` are (−2.72112, −0.998285) and (−18.0879, −6.97253). The timelike pair invariant is 4.08454 and 7.08245. The production invariant is 8.32421 and 32.6531. The real-axis vacuum check splits its integration at the two heavy thresholds and fixes the sign of the discontinuity. Wrong bridge, doubled identical chain, duplicated UV term, missing Higgs dressing and wrong conjugations have explicit numerical controls. [Published CDR comparisons](literature.md) · [Precision and timing](verification.md)
