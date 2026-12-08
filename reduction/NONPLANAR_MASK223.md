# Seven-line massless triangle inside the D0937 nonplanar family

At the archived 500 GeV event, all 312 physically nonzero seven-line mask 223 weights in the complete H11 singlet numerator transfers for D0937 and D0496 reduce to six-line signed integrals. This mask corresponds to the planar T1 sector 127 after exchanging the top and antitop. D0937 has one closed light-quark cycle. D0496 is a separate zero-closed-quark graph with the same scalar denominators. [Eight-line reductions and physical sources](NONPLANAR_UNCUT.md) · [Signed native-to-paper witness](../benchmarks/two-loop-eight-line-classification.json).

## Ordinary triangle IBP

Use the canonical denominator coordinates of the parent. The pinched line is $D_6=k^2$, which can remain in the numerator. Put $q=k-l+p_2$ and $P=p_1+p_2$. The only positive denominators involving $k$ are

$$
A=D_3=(q-p_2)^2,\qquad B=D_4=q^2,\qquad C=D_5=(q+l-P)^2 .
$$

The $A$–$B$ interval vanishes and the $B$–$C$ interval is the retained spectator $D_1=(l-P)^2$. Let $a,b,c$ be the powers of $A,B,C$. For an inner numerator homogeneous of degree $h$ in $q$, the ordinary divergence in the first loop gives

$$
(D+h-a-2b-c)I = a I[B/A]+c I[B/C]-c I[D_1/C].
$$

Here $I[R]$ means that $R$ multiplies the current integrand. The all-unit scalar corner therefore needs three six-line integrals. Two pinch $B$ and double $A$ or $C$. The third pinches $D_1$ and doubles $C$. Their respective coefficients are $1/(D-4)$, $1/(D-4)$ and $-1/(D-4)$.

For the actual signed H11 demand the numerator is $D_6^r X^uY^v Z^w$, with $X=k\cdot p_t$, $Y=k\cdot p_{\bar t}$ and $Z=l\cdot p_2$. In these eleven scalar coordinates,

$$
\begin{aligned}
q\cdot\partial_k D_6 &= D_6+B-D_2+2Z,\\
q\cdot\partial_k X &= X+p_2\cdot p_t+(D_8-D_2)/2,\\
q\cdot\partial_k Y &= Y-p_1\cdot p_{\bar t}+(D_1-D_7)/2,\\
q\cdot\partial_k Z &=0 .
\end{aligned}
$$

Substituting the three linear remainders into the same divergence gives the exact signed row. The pivot is $D+r+u+v-a-2b-c$. Every term still in mask 223 strictly lowers the ordered pair $(b+\mathrm{power}(D_1),r+u+v)$. Consequently the algorithm preserves every daughter while terminating on six lines. The ordered integer powers retain dot locations and all four numerator coordinates.

## Physical coverage

Both graphs request the same 312 signed powers with different complex weights. They include the scalar corner, 237 single-dot rows (79 for each of $A,B,C$), and 75 undotted rows. Of the latter, 35 explicitly contain $D_6$ in the numerator. The largest individual powers of $D_6,X,Y,Z$ are 3, 4, 4 and 6. These 312 rows also contain every intermediate seven-line power required by the recurrence. The 2,463 exact raw terms include both the seven-line pivots and every signed lower tail.

| Native six-line mask | Paper T1 mask | Physical signed lower weights in each graph |
| ---: | ---: | ---: |
| 95 | 123 | 185 |
| 159 | 125 | 185 |
| 215 | 95 | 422 |
| 221 | 119 | 185 |
| 222 | 126 | 457 |

A separate ordinary RustRed solve with forward and reversed row selection compared all 9,852 raw coefficients and 1,789,632 reduced cells, including zeros. It covered two dimensions and two primes at each of the archived and published charts. The 34,624 nonzero comparisons all passed in 0.116 s. [Native row and pivot controls](fixtures/two-loop-gg-d0937-mask223-ordinary-control.json.gz).

The 1,434 six-line contributions overlap 175 labels already present in the original graph. At $D=37/10$, $23/5$ and $42/11$, all 1,434 physical contributions survive and none cancel an existing label exactly. Substitution yields 12,242 signed labels for D0937 and 12,690 for D0496 across the complete graph. These totals include all remaining seven-line sectors and all native lower sectors. Each raw six-line contribution keeps its full integral key to support further IBP reduction.

The calculation reconstructs the original eight-line and seven-line weights from the complete high-plus-low binary64 source and the exact upper triangular rows. Its first 312 physical input weights agree with the published upper table at $D=37/10$. At three exact regulator values, summing individually reduced target rows agrees with directly substituting the physical linear combination. The unit six-line terms of native masks 215 and 222 are the integrals appearing in T1 canonical masters 78 and 80 after their normalization factors. Dots and numerator insertions require their own six-line reductions.

The maximal multiplicities of the shifted $D$ pivots along the finite recursion bound the common regulator denominator. They allow a fourth-order pole at $\epsilon=0$ once the upper-sector weights are included. Interpolation in 22 exact dimensions followed by four fresh exact regulator checks gives all six-line coefficients, both the induced contribution and the sum with the original lower weights. All 22,944 real and imaginary checks pass for each graph. In each case 474 of the 1,434 coefficients have a simple pole and 960 are regular. All putative fourth-, third- and second-order poles cancel. Every signed entry is stored from $\epsilon^{-4}$ through $\epsilon^4$. A separate component check against the published original lower Laurent coefficients covers all 25,812 real and imaginary entries per graph, with maximum scaled binary64 difference $1.11\times10^{-16}$. Three independent off-shell loop assignments at two dimensions tested all 312 uncut integrand derivatives directly (1,872 exact identities per graph). Generation with the regulator and integrand checks took 6.714 s for D0937 and 6.781 s for D0496. [D0937 seven-line transfer](fixtures/two-loop-gg-d0937-mask223-physical.json.gz) · [D0496 seven-line transfer](fixtures/two-loop-gg-d0496-mask223-physical.json.gz) · [Inputs, timing and hashes](fixtures/two-loop-gg-mask223-campaign.json).

## Reproduction

From the repository root, supply the upper transfer and the independently generated full numerator for the same graph and physical state. Passing the published point database as the fifth argument switches to the independent RustRed check of all signed lower coefficients.

```sh
cargo build --release --locked --offline -j3 --manifest-path reduction/Cargo.toml --example two_loop_mask223
bin=reduction/target/release/examples/two_loop_mask223
families=benchmarks/two-loop-eight-line-classification.json
upper=reduction/fixtures/two-loop-gg-d0937-complete-native-physical.json.gz
native=benchmarks/two-loop-D0937-uncut-scalar-numerator.json.gz
"$bin" "$families" "$upper" "$native" /tmp/d0937-mask223.json
flock "/tmp/pp-tth-symbolica-$UID.lock" "$bin" "$families" "$upper" "$native" \
  /tmp/d0937-mask223-primes.json benchmarks/oracle/two_loop/amplitude_points.json
```

## Reconstruction with all five phase-space invariants free

The scalar reduction takes the five independent invariants $(s,t_{13},t_{14},t_{23},t_{24})$ in units of $m_t^2$. The training mass is $m_H^2/m_t^2=1562500/3003289$. The uncut ordinary operator applied to the original eleven scalar coordinates shows that the coefficients depend on $D,t_{14},t_{23}$ alone. The other three invariants, and the Higgs mass, remain arbitrary. This simplification concerns the scalar mask-223 transfer. The complete H11 singlet weights above use the archived external wave functions and phase-space event.

The 312 rows selected by the complete upper and native graphs include the shifted $D_6,X,Y$ powers. A kinematic numerator has total degree at most $u+v\le 4$ because every occurrence of $t_{14}$ or $t_{23}$ consumes one $Y$ or $X$. Each step contributes at most its linear dimensional pivot. The maximum pivot multiplicity along each descending path gives a common denominator

$$
16 (D-1)(D-2)^2(D-3)^2(D-4)^2(D-5)^2(D-6).
$$

The factor 16 clears the halves from the four possible tensor shifts. These are degree and denominator bounds obtained from the raw divergence. The sampled values come from RustRed's twelve native ordinary momentum-space generators. At each prime/point the program forms the operator $\partial_k\!\cdot (k-l+p_2)$ from three native rows, instantiates all 312 signed seeds and performs finite-field sparse elimination. It trains on eleven dimension values and fifteen two-variable total-degree nodes. The other three phase-space invariants vary independently along each grid. Every training point passes exact positive-energy and transverse-Gram checks. The program inverts the two finite-field interpolation matrices, groups equal coefficient residues, and passes the prime images to RustRed's native CRT and rational reconstruction. It requests another prime until the lifted coefficients stabilize.

Two additional primes use independently reversed equation ordering at the archived and published points; the published mass ratio is $12/23$. The controls include off-grid changes to the three absent invariants, and the predicted full matrix is also compared to a separately derived exact rational recurrence. A second verifier substitutes the persisted numerator of every matrix entry into its ordinary uncut equation, clears the common denominator and requires each integer polynomial coefficient to vanish. It detects an intentionally changed scalar-corner coefficient. This identity certifies the unrestricted five-invariant result, including the kinematic dependence absent from the fitted support. Dimensions hitting an individual cleared factor can be evaluated by taking the appropriate rational limit.

In the measured campaign all 330 physical probes were regular (165 at each of two 62-bit primes). Input preparation took 0.0973 s, native template and sparsity setup 0.0329 s, sample generation and elimination 1.5789 s, finite-field interpolation 0.1113 s, and RustRed CRT/rational reconstruction 0.0404 s. Two fresh primes and two held-out coordinates per event verified 1,789,632 matrix cells in 0.0399 s for row generation and two independent elimination orders. Exact rational comparisons took 0.1666 s. Evaluating the entire loaded matrix at one fresh finite-field point took 2.34–2.70 ms. The complete modular campaign took 2.1417 s. Its 165,899 recovered integer terms agree exactly with the independent symbolic implementation. [Portable five-invariant matrix](fixtures/two-loop-gg-mask223-all-five-reduction.json.gz) · [Build, probe, fit, lift and validation measurements](fixtures/two-loop-gg-mask223-all-five-campaign.json).

A separate exact implementation solves the same full set of shifted integrals over the integer polynomial ring. It orders the requested indices by the decreasing triangle measure, substitutes all completed rows with their complete six-line tails and divides each cleared numerator by its next linear $D$ pivot. Every synthetic division checks the exact remainder. This gives a direct timing for symbolic index reduction on the same requested targets used by the modular campaign.

The exact symbolic solve contains 8,656 nonzero coefficient functions and 165,899 cleared monomial occurrences. Observed degrees in $(D,t_{14},t_{23})$ are $(9,4,4)$ and 1,296 functions contain a mixed kinematic monomial. The 21,468 synthetic divisions have zero remainder. The verifier canceled 669,789 integer monomial products exactly. The release build took 98.98 s with the existing Cargo cache. Loading and checking the physical source took 0.106 s, structural setup 0.00158 s, the symbolic solve 0.04792 s and the exact polynomial verification 0.04456 s. The complete symbolic run, including encoding and reparsing, took 0.324 s.

The scalar table applies once to both the $n_f^1$ native graph D0937 and the $n_f^0$ native graph D0496. The two graphs have different physical numerator weights. This pair has no $n_f^2$ member. The table ends on 1,434 named signed six-line integrals, including dots and irreducible numerators. The separate T1 transport at the top-exchanged 500 GeV point covers all 38 downward canonical entries through weight four. Primary-source preparation and transport took 1.809 s and 24.062 s from s4. A second path from s0 took 3.222 s and 28.422 s. Across 190 entries the maximum scaled difference was $7.126\times10^{-27}$. The native six-line target rows with general dots and irreducible numerators still require reduction onto those canonical inputs. [Physical weights, exact crossing and per-entry errors](../benchmarks/two-loop-D0937-planar-daughters.json).

With the shell variables set in the preceding example, the following commands reproduce the modular and exact computations. The compressed portable reduction also works as input to the polynomial verifier.

```sh
points=benchmarks/oracle/two_loop/amplitude_points.json
flock "/tmp/pp-tth-symbolica-$UID.lock" "$bin" "$families" "$upper" "$native" \
  /tmp/d0937-mask223-generic.json "$points" parametric
"$bin" verify-polynomial "$families" /tmp/d0937-mask223-generic.json \
  /tmp/d0937-mask223-exact-certificate.json
"$bin" exact-shifted "$families" "$upper" "$native" \
  /tmp/d0937-mask223-independent-symbolic.json
```

## Three six-line daughters with the same inner triangle

Native masks 95, 159 and 221 correspond to T1 masks 123, 125 and 119. Each retains $D_1,A,B,C$, so the same ordinary divergence lowers it to five lines. Combining the 185 induced entries per mask with the original native six-line source gives 260 physically nonzero requests per mask for D0937 and 261 per mask for D0496. Their common recursive support needs 396 equations and 1,457 five-line labels in each sector. The three tables together contain 25,859 nonzero rational functions with 329,379 cleared monomial occurrences. The exact substitution test checks each of the 1,188 polynomial identities.

Fresh native RustRed solves use 396 rows and 1,853 columns per sector. Both prescribed row orders give the same complete result at two primes and two physical charts. The full six-to-five comparison checks 6,923,664 cells, including all 103,436 nonzero values, in 0.318 s.

The three simultaneous substitutions yield 4,044 nonzero five-line contributions at all three tested regulator values. They overlap 468 existing labels for D0937 and 477 for D0496. Direct substitution of the weighted integrand and matrix application agree in all 24,264 real and imaginary comparisons for each graph. The entire graph then carries 15,038 signed labels in D0937 and 15,474 in D0496. Generating and validating the three scalar matrices and physical weights together took 1.265 s and 1.195 s, respectively. The two graphs' common ordered scalar matrices agree coefficient by coefficient. [Common signed five-line map](fixtures/two-loop-gg-mask223-six-to-five-reduction.json.gz) · [D0937 point weights](fixtures/two-loop-gg-d0937-mask223-six-to-five-weights.json.gz) · [D0496 point weights](fixtures/two-loop-gg-d0496-mask223-six-to-five-weights.json.gz) · [Timing, hashes and validation](fixtures/two-loop-gg-mask223-six-to-five-campaign.json).

```sh
"$bin" six-line "$families" "$upper" "$native" /tmp/six-line-from-223.json
flock "/tmp/pp-tth-symbolica-$UID.lock" "$bin" verify-six-line "$families" \
  /tmp/six-line-from-223.json "$points" /tmp/six-line-from-223-native.json
```

The compressed three-sector table can be verified directly. Polynomial substitution checks 1,188 identities with a unit-coefficient corruption control in each sector. The native check of this portable file uses the two published physical charts paper1 and paper2 with both elimination orders.

```sh
packed=reduction/fixtures/two-loop-gg-mask223-six-to-five-reduction.json.gz
"$bin" verify-polynomial "$families" "$packed" /tmp/six-line-polynomial.json
flock "/tmp/pp-tth-symbolica-$UID.lock" "$bin" verify-six-line "$families" \
  "$packed" "$points" /tmp/six-line-portable-native.json
```

## Physical transport at the exact circuit mass

The five scattering invariants of the paper1 benchmark specify a physical event at $m_t^2=1$ and $m_H^2/m_t^2=1562500/3003289$. At $m_t=173.3$ GeV the partonic energy is 1054.82 GeV. The published paper1 mass ratio is $12/23$. For this new calculation the mass shell, top exchange and physical endpoint sheets were checked at the circuit mass. The helicity-11 numerator weights that select the scalar targets still belong to the 500 GeV event. [Exact scalar endpoint](fixtures/two-loop-gg-d0937-fixed-mass-paper1-point.json)

| Boundary | Preparation | Differential-equation transport | Accepted charts | Verified digits |
| --- | ---: | ---: | ---: | ---: |
| $s_4$ | 1.411 s | 10.385 s | 42 | 20 |
| $s_0$ | 2.806 s | 6.205 s | 56 | 21 |

The two paths agree on 38 canonical masters through weight four, or 190 complex values, with a maximum scaled difference of $7.58\times10^{-27}$. Two direct gamma-function subtopologies also pass. The end-to-end master process took 21.42 s after worker admission, including both source preparations, integrations, crossing checks and JSON output. This supplies the canonical scalar values needed by sectors 95 and 126. Completing each graph still requires its remaining signed reductions, proper integrals and nonplanar periods. [Both boundary solutions, errors and analytic checks](../benchmarks/two-loop-D0937-fixed-mass-paper1-T1.json) · [Sector 95 scalar matrix](NONPLANAR_S95.md) · [Sector 126 inner-triangle rules](NONPLANAR_S126.md)

The combined replay reconstructs and validates the three scalar maps, evaluates the sector 95 coefficient functions at $D=23/5$, and transports the masters in $D=4-2\epsilon$. Its timing starts after admission to the shared worker. The inputs are the archived graph projections, the published T1 ancillary directory and compiled release executables.

A fresh one-worker run took **31.206 s end to end** from these inputs, after a 621.26 s wait for the worker. Both boundary transports, file I/O, and comparisons against the stored scalar maps and 380 complex boundary values are included. The two S126 subintegrations are timed separately. [Full timing record with probe, reconstruction and validation costs](fixtures/two-loop-gg-five-invariant-end-to-end.json)

| Stage in the combined run | Wall time |
| --- | ---: |
| Seven-line modular reconstruction and independent polynomial check | 2.480 + 0.151 s |
| Three six-line builds, then packed polynomial and native checks | 1.321 + 0.288 + 0.463 s |
| Sector 95 symbolic construction with seven native controls | 5.150 s |
| Sector 95 exact rational evaluation and digest at the new point | 0.145 s |
| Two physical T1 boundary transports, including preparation and file output | 20.456 s |

Within the seven-line process, the 330 training probes took 1.593 s, interpolation 0.114 s and CRT with rational reconstruction 0.051 s. Four fresh native comparisons took 0.050 s and exact rational validation took 0.174 s. Within sector 95 the closed-form inner map took 0.053 s and the outer substitutions took 0.019 s. The physical integrations from $s_4$ and $s_0$ took 10.164 s and 6.008 s after 1.305 s and 2.762 s of preparation, respectively. The five-invariant coefficient check uses $D=23/5$. The masters are Laurent series about $D=4$.

```sh
cargo build --release --locked --offline --manifest-path reduction/Cargo.toml \
  --example two_loop_mask223 --example two_loop_s95_fibre
cargo build --release --locked --offline --example master_bank
python -B reduction/examples/replay_d0937_five_invariant.py /tmp/d0937-five-invariant \
  checks/oracle/two-loop/2312.08131v2/anc
```

## A common higher-sector reduction for the two flavour projections

At the archived 500 GeV helicity-11 colour singlet, every one of the 11,295 scalar words in D0937 ($n_l^1$) also occurs among the 11,743 in D0496 ($n_l^0$). With one massive top, the flavour coefficients remain independent. The joint input stores each integral once, with its two signed complex Laurent series in separate columns. It preserves every binary64 input component from $\epsilon^{-2}$ to $\epsilon^4$, including fitted terms close to zero. The table counts direct requests after the 122 certified scaleless sectors and all direct terms with four or fewer propagators have been set aside. [Joint input for the remaining sectors](fixtures/two-loop-gg-d0937-d0496-shared-high-requests.json.gz) · [Direct four-line result](NONPLANAR_FRACTIONAL_TRIANGLES.md)

| Propagators | D0937, $n_l^1$ | D0496, $n_l^0$ | Distinct requests |
|---:|---:|---:|---:|
| 5 | 3,144 | 3,336 | 3,336 |
| 6 | 2,594 | 2,706 | 2,706 |
| 7 | 2,247 | 2,263 | 2,263 |
| 8 | 3 | 3 | 3 |
| **Total across 79 sectors** | **7,988** | **8,308** | **8,308** |

The first joint substitution applies the previously reconstructed seven-line mask-223 matrix to both sets of weights. At fixed kinematics its 8,656 nonzero cells depend on $D,t_{14},t_{23}$. The code clears the rational kinematic and weight denominators once, accumulates both complex numerators with integer arithmetic at $D=4-2\epsilon$ and divides by the common dimensional denominator. Its double zero at $\epsilon=0$ makes orders $-4$ through $+2$ available from the supplied incoming coefficients. All 1,434 daughters carry nonzero weights within those orders in each graph, including after adding pre-existing direct terms. [Joint matrix application](cluster/transfer_shared_mask223.py) · [Exact induced coefficients](fixtures/two-loop-gg-d0937-d0496-shared-mask223.json.gz)

Replacing the 312 shared seven-line inputs with these daughters adds 1,259 new six-line labels and reuses 175 already present. The joint list grows from **8,308 to 9,255** candidate integrals. Shared projection avoids applying the same matrix twice, while the observed increase in lower-sector requests shows why the initial label count alone cannot predict the full reduction cost. The new entries are weights multiplying unevaluated six-line integrals. The generic matrix reconstruction and physical T1 master transports have their own costs above.

The reconstructed weights agree with the two individual graph reductions in 40,152 complex comparisons, induced and recombined, to $4.19\times10^{-15}$ scaled. An independent check samples the cleared polynomial at 16 regulator values in each of two fresh prime fields, interpolates the low-order coefficients and checks all **80,304** real or imaginary residues. It rejects changing a single rational daughter weight by $2^{-210}$. [Modular check](cluster/verify_shared_mask223.py) · [Validation and timing receipt](fixtures/two-loop-gg-d0937-d0496-shared-mask223-checks.json)

The joint source took **0.407 s** to assemble and write after 0.530 s reading and checking the inputs. Verification compared 16,296 input series bit for bit. The fixed-point evaluation and application of the prebuilt matrix took **0.920 s** for both flavours. Comparing the graph references and preparing the exact coefficients for output took 0.445 s. The separate modular verification took 1.327 s after loading the inputs. The full replay from both native sources and the existing matrix through both verified files took **5.291 s** in the driver, **5.362 s** including process startup. A one-core UBELIX gratis run reproduced the two hashes and all modular checks in **7.000 s** in the driver (7 s recorded by Slurm, job 24658563). [Source counts and timing](fixtures/two-loop-gg-d0937-d0496-shared-high-checks.json) · [End-to-end replay](cluster/replay_shared_nonplanar.py)

```sh
python -B reduction/cluster/replay_shared_nonplanar.py "$(mktemp -d)/replay"
```

An independent review reproduced all 40,152 stored rational real and imaginary components. Of the 40,152 complex Rust comparisons above, 17,208 compare vanishing coefficients at orders $-4,-3,-2$. Adding the direct term changes 700 complex entries. The two primes check modular residues of stored rationals whose numerators and denominators can exceed 300 bits.

Every one of the 8,656 matrix numerators contains the factor $2(D-2)(D-3)(D-4)(D-5)$ over the integer kinematic polynomial ring. Cancelling it leaves at most a simple pole at $D=4$, so the same incoming coefficients determine one further order, $\epsilon^3$. The compact seven-line file above stores through $\epsilon^2$. Starting from the original high-plus-low numerator components gives the full regulator functions on these six-line daughters and on 4,044 five-line integrals. [Shared elimination and twelve signed T1 contributions](NONPLANAR_FIVE_LINE_T1.md) The checks below verify the common factor term by term and reject an omitted request, exchanged flavour weights, a changed parent weight and a daughter perturbation of $2^{-210}$.

```sh
fx=reduction/fixtures
python -B reduction/cluster/verify_shared_mask223.py \
    "$fx/two-loop-gg-d0937-d0496-shared-high-requests.json.gz" \
    "$fx/two-loop-gg-d0937-d0496-shared-mask223.json.gz" --review-controls
```
