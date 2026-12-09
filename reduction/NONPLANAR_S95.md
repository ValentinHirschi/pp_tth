# Five-invariant tensor reduction of the nonplanar family's S95 daughter

The complete H11 singlet sources of the zero-closed-quark gg graph D0496 and single-light gg graph D0937 both request 438 signed six-line integrals in native mask 215. This is paper T1 sector 95 after the top exchange. The mass ratio is fixed to $m_H^2/m_t^2=1562500/3003289$, $m_t^2=1$, and the reduction retains $D,s,t_{13},t_{14},t_{23},t_{24}$ as independent symbolic variables. Every one of the five kinematic variables changes some scalar reduction coefficients. The graph numerators used to select the requested powers belong to the archived 500 GeV event. [Complete signed sources and upper reduction](NONPLANAR_UNCUT.md) · [Upstream seven-line matrix](NONPLANAR_MASK223.md).

The all-helicity reduction at the archived binary64 mass ratio carries these words through the ordinary T1 basis to the signed mask-215 Born result. [Native numerator-to-Born replay](sector215_upstream/METHOD.md)

## Integrating the inner tensor

Set $K=p_1-l$, $u=k-p_1$, $T=K^2$, $A=u^2=D_5$ and $B=(u+K)^2=D_3$. The four outer spectators $(T_1,T_2,T_3,T_4)=(D_7,D_8,D_1,D_2)$ have unit powers in all 438 inputs. The inner powers $(a,b)$ cover $(1,1),(2,1),(1,2),(2,2),(3,1),(1,3)$. For $e_i=(p_2,p_t,p_{\bar t},p_1)$ let $v_i=2u\cdot e_i$ and $L_i=2K\cdot e_i$. The parent numerators become

$$
\begin{aligned}
D_4 &= B+v_0+L_0, & D_6&=A+v_3,\\
X &=(v_1+1-t_{13})/2, &Y&=(v_2+1-t_{14})/2,\\
Z &=(s-L_0)/2 .
\end{aligned}
$$

The four longitudinal polynomials are $L_0=T_3-T$, $L_1=T_2-T_4+1-t_{13}$, $L_2=T_3-T_1+t_{24}-1$, and $L_3=T-T_4$. Powers canceled against $A$ or $B$ that leave a nonpositive inner index give scaleless one-denominator tensor integrals in dimensional regularization.

For the surviving terms the program combines $A,B$ with a Feynman parameter and integrates the resulting radial tensor. It factors out the scalar $B_{11}(T)$. A contraction pattern with $m$ pairings and $t$ single longitudinal factors contributes a product of $m$ external Gram entries and $t$ factors $L_i$, multiplied by

$$
T^{2-a-b+m} R_{ab}(D)\,
\frac{2^m(-1)^t}{\prod_{j=1}^{m}(a+b-j-D/2)}
\frac{(D/2-a)_{m+t}(D/2-b)_m}{(D-a-b)_{2m+t}} .
$$

Here $(x)_n$ is the rising factorial and $R_{ab}(D) T^{2-a-b}=B_{ab}(T)/B_{11}(T)$. The implementation computes $R_{11}=1$ and raises a positive inner index with the exact gamma recurrence. Pairing multiplicities are retained. The output is a sparse matrix in the five remaining outer inverse propagators. Its coefficients share a rational arithmetic circuit; the instructions are constants, free variables, addition, multiplication, negation and reciprocals.

An independent projector first resolves the tensor transversely to $K$, reduces the surviving scalar bubble moments, and checks the coefficient of each signed outer integral. A separate beta-parameter computation checks the radial tensor sum at arbitrary rational outer scalar products. Ordinary RustRed first-loop derivatives can independently test the integrated result at fixed outer momentum. These controls preserve proper pinches and their signed numerator powers.

## Outer full-spectator sector

After the bubble has been factored out, an integer central label $c$ corresponds to exponent $c+2-D/2$ in the remaining ordinary outer integral. All four spectators survive for exactly seven labels $c=-4,\ldots,2$. The four shifted ordinary IBPs solve the four spectator dots using the inverse modified Cayley matrix of $(T_1,T_2,T_3,T_4)$. Inserting those results into the Euler identity yields a three-term recurrence in $c$ and explicit proper spectator pinches. Upward and downward elimination leave the two independent full-spectator directions $U_{-1},U_0$ together with the proper integral labels. All numerator and Cayley coefficients use the same five symbolic kinematic invariants. The program can independently reselect an ordinary RustRed system with the central index specialized to its noninteger finite-field value.

The raw physical S95 unit corner and the canonical transverse numerator require their normalization and lower-sector reductions. The archived 38-master T1 transport uses the binary64 event mass ratio $2343056035488559/4503599627370496$. A second physical endpoint uses the exact circuit mass $1562500/3003289$ and the five invariants of paper1. Its two boundary paths agree on all 190 canonical values. The scalar matrix retains the remaining proper signed integrals explicitly. [Archived T1 controls](../benchmarks/two-loop-D0937-planar-daughters.json) · [Exact circuit-mass transport](../benchmarks/two-loop-D0937-fixed-mass-paper1-T1.json).

The 438 target rows initially have 21,274 nonzero coefficients on 545 signed outer integrals. Substitution of the seven central powers gives 38,586 nonzero coefficients on 612 labels, including both $U_{-1},U_0$ and 610 proper outer integrals. At the first exact chart, individually perturbing $s,t_{13},t_{14},t_{23},t_{24}$ changes respectively 12,922, 7,522, 7,924, 2,084 and 7,924 entries of the first matrix. The two independent physical coordinate sets used for the exact checks retain their five archived or published invariants with the common rational mass used to build the table.

The release run formed the fully symbolic tensor maps in 0.0537 s and generated and substituted the Cayley recurrence in 0.0199 s. The compact arithmetic circuit has 117,747 shared instructions. On the two checked charts, evaluating both sparse matrices at a finite-field point took 1.61–2.38 ms, and exact rational evaluation took 45.5–72.8 ms. A separate reader loaded the compressed function, expanded both matrices at both exact rational coordinates, and reproduced the independent coefficient digests. [Portable tensor and fractional-outer coefficient circuit](fixtures/two-loop-gg-s95-all-five-outer-reduction.json.gz) · [Inputs, timings and replay checks](fixtures/two-loop-gg-s95-all-five-campaign.json).

The final ordinary finite-field campaign repeats the check at seven distinct primes and seven physical charts. It includes the two full input-coordinate sets and independent displacements of each of the five invariants. Six first-loop contractions per target give 18,396 uncut RustRed equations, totaling 142,086 integral coefficients. The fractional outer reduction independently reselects 30 ordinary rows in 131 columns at each point. All 148,918 transverse coefficients, 270,102 nonzero fully composed coefficients and 419,020 modular versus exact-rational values agree. The whole campaign took 7.591 s. Across its seven points the warm finite-field time ranged from 1.80 to 3.13 ms for both sparse matrices. The packed archive records the exact per-point digests and retains both full-spectator integrals along with all 610 proper outer labels. [Seven-prime receipt and per-stage timings](fixtures/two-loop-gg-s95-all-five-campaign.json) · [Combined physics and reproducibility inventory](fixtures/two-loop-gg-five-invariant-reduction-inventory.json).

## Reproduction

Run from the project root. The first invocation constructs the symbolic functions and performs the independent exact rational tensor checks. The final argument adds independently generated finite-field IBPs.

```sh
cargo build --release --locked --offline -j3 --manifest-path reduction/Cargo.toml --example two_loop_s95_fibre
bin=reduction/target/release/examples/two_loop_s95_fibre
family=benchmarks/two-loop-eight-line-classification.json
upper=reduction/fixtures/two-loop-gg-d0496-complete-native-physical.json.gz
seven=reduction/fixtures/two-loop-gg-d0496-mask223-physical.json.gz
points=benchmarks/oracle/two_loop/amplitude_points.json
"$bin" "$family" "$upper" "$seven" "$points" /tmp/s95-symbolic.json
flock "/tmp/pp-tth-symbolica-$UID.lock" "$bin" "$family" "$upper" "$seven" "$points" /tmp/s95-ordinary.json native
```

Use the same executable to expand the stored matrix at an exact independent point. Replace `evaluate` with `digest` to return only the row counts and exact coefficient digests.

```sh
"$bin" evaluate reduction/fixtures/two-loop-gg-s95-all-five-outer-reduction.json.gz \
  23/5 778/21 -376063/14448 -159/25 -103/16 -134237/8925 /tmp/s95-paper-invariants-fixed-mass.json
```
