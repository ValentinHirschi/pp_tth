# Two closed massless-quark loops in Higgs production with a top pair

The Rust projection evaluates the complete coefficient of `n_l²` in the two-loop amplitudes for `gg → tt̄H` and `qq̄ → tt̄H`. It returns signed bare and ultraviolet-renormalized ordered amplitudes for all 16 physical helicities, their complex Born interferences, and the HV and CDR spin sums for powers `ε⁻⁴,…,ε¹`. The finite contribution enters `2 Re⟨M₀|M₂⟩`. The squared one-loop amplitude is a separate observable.

## Flavour counting and diagrams

Every ordinary graph in this coefficient contains two closed massless-quark traces and a Higgs vertex on the open top line. A massless Yukawa vertex vanishes. The relative two-loop order gives six strong vertices for the full amplitude. The two traces can therefore be a pair of two-point functions, or one two-point function and one three-point function. Two three-point traces would use all six powers of the strong coupling before attaching the open top. The three-point possibility requires gluon beams. Massless external self energies with lightlike momentum are scaleless in dimensional regularization. The nonzero graphs transmit the timelike momentum `p₁+p₂` through every internal gluon bridge.

| Channel | Two bubbles | Gluon triangle and one bubble | Count for five species |
| --- | ---: | ---: | ---: |
| qq̄ | Two choices of Higgs attachment | 0 | 50 directly generated |
| gg | Two choices of Higgs attachment | Two choices of Higgs attachment and two orientations | 150 directly generated |

The directed graph audit locates every light trace, the beam-side bubble or oriented triangle, the Higgs attachment and all gluon bridges. For each of the six gluon-fusion templates, the native process generator produces exactly one graph per ordered flavour pair. Its automorphism divisor is one even for equal species. Summing the 25 possible labelled assignments gives the physical five-species answer. The independent quark-channel runs with one, two and five light species returned 2, 8 and 50 directed graphs. The use of a single product for the coefficient of `n_l²` follows independently by expanding the two dressed factors in the flavour polynomial. Distinguishable mixed-flavour terms receive both ordered assignments. [Directed graph audit](two-loop-light-squared-graphs.json)

## Scalar conventions and renormalization

Set `D=4−2ε`, `x=s₁₂/mₜ²`, `T_F=1/2`, `K=T_F/(16π²)` and `E=K exp[ε(γ_E+ln(μ²/mₜ²))]`. The scalar measure is `dᴰk/(iπᴰᐟ²)`. The raw massless bubble on the Feynman sheet and the two fitted transverse form factors are

```text
B = Γ(ε) Γ(1−ε)² / Γ(2−2ε) × exp[−ε(ln x−iπ)]   for x>0
P = E B [−2(D−2)/(D−1)]
T = E B [2D(D−3)/((D−1)(D−2))]
W = P+T = E B [2(D−4)/((D−1)(D−2))]
z = 4K/(3ε)
```

Here `P` is the gluon vacuum polarization. The two charge-conjugate orientations in `T` project onto the colour commutator. Their sum with the polarization on the three-gluon diagram is gauge invariant. Both `W` and the commutator current are used with their complex signs. In particular, `P[−1]=−4K/3`, `W[−1]=0` and `W[0]=−2K/3`. The γ-function formula above is used for validation. Production projects the measured `B` with the two finite-field-reconstructed weights.

Let `J_c=[Tᵃ,Tᵇ]J` denote the Ward-completed current and `M₀` the whole tree. At unit strong and Yukawa couplings the per-flavour-polynomial amplitudes are

| Channel | Bare | 5F MS-bar coupling, on-shell top |
| --- | --- | --- |
| qq̄ | `P² M₀` | `(P+z)² M₀` |
| gg | `P W J_c` | `(P+2z) W J_c + z² M₀` |

Expanding the bare coupling in the tree and one-loop amplitudes supplies `z² M₀` and `2z M₁` at this flavour degree. The two-loop beta function and on-shell top mass, Yukawa and field counterterms have at most one closed light trace. The renormalized quark-channel poles consequently vanish. Gluon fusion retains a double pole proportional to the full Born and a simple pole proportional to the one-loop finite light current in HV. CDR additionally mixes the ε-dependent Born projections from the higher poles. The full gluon tree spin sum includes ε². The massless bubble appears twice at exactly the same point. Each retained complex source-cell uncertainty enters both factors coherently, including linear, diagonal quadratic and mixed quadratic terms. These bounds quantify the measured scalar input uncertainty. The interference arithmetic has separate binary64 rounding.

Writing `c=4K/3` and `A=5/3+ln(μ²/s₁₂)+iπ` makes the gluon-fusion result especially simple. The fitted rational weights obey `W/P=ε/[2(1−ε)²]`. Thus its renormalized commutator coefficient is `ε[(P+z)²−z²]/[2(1−ε)²]`, or

```text
−c²/(2ε) − c² + ε c²(A²−3)/2 + O(ε²).
```

The finite HV amplitude per `n_l²` is exactly `−c² J_c`. For the CDR finite interference, let `B_k` and `J_k` be the order-`εᵏ` spin sums of `2⟨M₀|M₀⟩` and `2⟨M₀|J_c⟩`. Its complete value is `c²(B₂−J₀−J₁/2)`. The bare commutator has finite coefficient `c²(A+1)`, including its physical absorptive term. These formulas provide a cross-check of the native Laurent convolution at arbitrary scale.

At the published quark-channel scale `μ²=s₁₂/4`, the finite CDR coefficient in the authors’ normalization obeys `C_ll^ren/A₀ = (4/9)[(5/3−ln 4)²−π²]`. This follows directly by squaring the one-loop renormalized polarization and keeping the real part. It gives a check independent of both the native bubble and the numerical integration uncertainties on the paper's finite table.

## Reproduction and interpretation

`LightSquaredProjection::prepare()` reads the packaged vacuum-polarization and gluon-triangle weights. Call `qqbar` or `gg` with the corresponding Born, a `MasslessBubbleSpectrum`, physical `mu_squared` in the same units as the external four-momenta and the desired number of massless flavours. `MasslessBubbleSpectrum::from_transport` consumes the native one-master solution. An ordered common master bank supplies the same scalar through `OrderedFermionMasters::massless_s_channel()`.

```sh
cargo run --offline --locked --release -j2 --example two_loop_light_squared > checks/two-loop-light-squared-native.json
python -B benchmarks/validate-two-loop-light-squared.py checks/two-loop-light-squared-native.json
python -B benchmarks/verify-two-loop-light-squared-graphs.py checks/two-loop-gg-full-labelled.json checks/two-loop-qqbar-quadratic.json checks/two-loop-qqbar-quadratic-two-flavours.json checks/two-loop-qqbar-quadratic-five-flavours.json
```

The first command evolves the archived RustFlow timelike measurement at `x=63/4` to each of 15 physical events. Scalar values are converted to binary64 at the amplitude boundary. The second command needs `mpmath` and NumPy. It independently projects the full γ functions at complex dimension on two Laurent circles. It combines these coefficients with tree and one-loop MadLoop helicity interferences at twelve gluon-fusion and five quark-annihilation points. A second spin calculation evaluates explicit SU(3) generators and Dirac traces at integer dimensions 4, 6 and 8, then verifies the interpolated CDR spin polynomial again in 10 dimensions. Pairing these independent spin traces with the γ functions tests both channels' complex HV and CDR sums through ε¹ at every event, including the finite gluon-fusion coefficient. It also compares the real CDR spin sums with the published quark-channel finite coefficients, gluon-channel poles and quark-channel zero poles. The exact-pole columns are used at the three boosted events whose kinematics are given to finite printed precision. The raw benchmark and the public API retain both complex components for each coefficient. [Numerical results](two-loop-light-squared.json) [Quark-channel finite amplitudes](https://arxiv.org/abs/2402.03301) [Two-loop infrared poles](https://arxiv.org/abs/2202.02913) [Boosted benchmarks](https://arxiv.org/abs/2402.00431)


## Measured checks

| Comparison | Scope | Largest difference |
| --- | --- | ---: |
| Native complex form factors vs independent γ-function circles | 720 coefficients at 15 events | 9.82 × 10⁻¹⁸ absolute |
| Complex HV and CDR sums vs integer-dimensional Clifford traces | 720 coefficients, both channels through ε¹ | 9.23 × 10⁻¹³ in stripped units divided by the summed Born |
| Complex helicity interferences vs independent MadLoop spin data | 3,468 coefficients | 2.72 × 10⁻¹⁰ in the same units |
| Gluon-fusion UV poles vs the independent infrared operator | 1,020 signed complex coefficients | 1.27 × 10⁻¹⁵ in the same units |
| Gluon Ward tests, both legs and both ordered trees plus the commutator | 180 projections | 7.74 × 10⁻¹⁶ relative |
| Renormalized gg commutator vs the closed formula above | All powers and scales | 5.43 × 10⁻¹⁹ absolute |

The 16 gluon-fusion pole entries of Chen et al. and the 12 exact pole entries of Wang et al. agree within their nonzero printed rounding intervals. All 16 published quark-channel poles vanish. At the three Agarwal points the finite native quark coefficient agrees with the independently tabulated Born times the closed formula to 5.69 × 10⁻¹⁴ in the authors’ normalization. The numerical paper table differs by up to 1.66 × 10⁻⁶, or 3.32 quoted uncertainties for the first point’s bare and renormalized finite coefficients. The three boosted finite results of the semi-massive approximation differ from the complete gluon-fusion coefficient by −1.22%, +1.84% and +0.285% at 2, 5 and 10 TeV. [Numerical comparisons](two-loop-light-squared.json)

In this release run the median warm projections across the 15 events took 23.7 μs for quark annihilation and 56.4 μs for gluon fusion. These times include the signed helicities, the CDR contraction and the coherent scalar uncertainty propagation. Preparing the two fitted weights once took 1.55 ms including package parsing, and median scalar evolution from the stored measurement took 0.50 μs. Scaling the flavour count from one to five reproduced the factor 25 exactly. Simultaneous complex perturbations of the four shared input cells stayed within all 15,120 propagated checks and reached 87.5% of a reported bound.
