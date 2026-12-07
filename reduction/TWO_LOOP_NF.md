# Two-loop closed-fermion scalar reductions

The five-line quark vacuum polarization with a gluon exchanged inside the quark loop is a connected two-loop topology. Its massless version contributes once per light quark flavour. A separate control puts a unit top mass on its four quark lines and represents one closed heavy flavour. The scalar integrals carry no colour or spin factor. The diagram numerator, colour contraction, multiplicity of five for the light flavours, UV terms and Born interference belong to the amplitude calculation.

The denominator order is

```text
D0 = k² − m²          D1 = (k+q)² − m²
D2 = l² − m²          D3 = (l+q)² − m²
D4 = (k−l)²           q² = s
```

The IBP table uses `I(a) = ∫ d^Dk d^Dl ∏ D_i^(−a_i)`. Common measure constants cancel in reduction coefficients. All indices in a generated ordinary RustRed IBP remain symbolic until a finite-field sample is requested. The combination ∂k·(k−l) for either common quark mass gives

```text
(D − a0 − a1 − 2a4) I(a)
  = a0 [ I(a+e0−e4) − I(a+e0−e2) ]
  + a1 [ I(a+e1−e4) − I(a+e1−e3) ] .
```

Every term reduces a2+a3+a4 by one. In the massless case each pinch integrates into ordinary or tensor bubbles. The lower scalar basis is the bubble square P=I(1,1,1,1,0) and the connected massless sunset S=I(1,0,0,1,1). For the scalar corner this gives

```text
I(1,1,1,1,1) = −2(D−3) P / [(D−4)s]
               +2(3D−8)(3D−10) S / [(D−4)²s²] .
```

Signed pinches use the rotationally invariant moments in the D−1 directions transverse to the momentum flowing through the subloop. The remaining scalar bubble obeys the index shift

```text
B(a+1,b;s) / B(a,b;s)
   = (a+b−D/2)(D−a−b−1) / [a (D/2−a−1) s] .
```

This ratio also applies when the integrated inner bubble shifts an outer index by 2−D/2. The numerical implementation evaluates finite-field products of these index steps. For the all-heavy quark case, the triangle identity gives a top-to-pinch map, and the numerical Laporta solver supplies the lower-sector mapping to the common basis. The report records the raw index map and the cost of this shared step.

A second control dresses a gluon inside an off-shell top-quark self energy. Its physical lines are k², (k−l)², l² and (l−q)²−1. The repeated gluon has power two, and 2k·q completes the scalar-product basis. The two inner massless powers lower by the generated ∂k·k and ∂k·(k−l) identities. Homogeneity of the integrated inner bubble changes the outer l² power from c to c+2−D/2. Outer IBPs then reduce the benchmark targets to I(1,1,0,1,0) and I(1,1,0,2,0). The physical chart uses q=pt+pH for this leg and q=p1+p2 for the radiative gluon polarization.

## Measured reductions

For the qq̄ channel the native generator produces the complete dressed-top graph D144 (`ff3ff5e96c91ce73289846f6cf22159a`). Its two light-quark edges are 11 and 12, its two equal-momentum gluon edges are 8 and 9, and its top edge is 6. The full exchanged-gluon vacuum polarization is D101 (`cd515a2b764694bf161e389525c7cc96`), with D0 through D4 assigned to native edges 7, 8, 11, 12 and 10. Its self-energy partner D099 (`329007c0634c005f53afa9eec7950d02`) has D0 twice on edges 7 and 12, D1 on 8, D2 on 10 and D4 on 11. The verifier tests the signs of all routed momenta, the loop-basis determinant and membership in the closed quark trace.

The fresh gluon-channel survey found corresponding complete graphs D0367 (`649e54037af8f7055eebf58504df24cc`) for the exchanged-gluon kite, D0370 (`0ad6dcfd70d5fae32b74ec984f41185a`) for its repeated-quark self-energy and D1072 (`169511db0e85e56568805eda76e25bd2`) for the dressed top. The surveyed coupled single-light-loop inventory has 56 quark-channel and 332 gluon-channel graphs. It includes alternative attachments on the external tree. The public source lists the nine representative graphs, including the crossed quark pentagon D109. The complete and pinched matches are counted separately in the survey. [Graph sources](fixtures/two-loop-nf-source-graphs.jsonl) and [native momentum bindings](fixtures/two-loop-nf-graph-bindings.json).

The following timings are totals over eight samples. Each probe includes all targets. The last column covers eight independent new row and pivot selections and evaluations at fixed physical kinematics. The intervening basis-map cost includes multiplying both coefficient tables and checking the results. These runs used one worker.

| Scalar targets | Targets | Native candidate rows / rank / selected | Index terminal integrals / rank | Laporta probes | Index probes | Basis map and comparison | Fresh selections and probes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Dressed off-shell top, including the double gluon | 9 | 360 / 208 / 49 | 2 / 2 | 2.061 ms | 0.332 ms | 2.564 ms | 38.93 ms |
| Closed light-quark kite corner and five single dots | 6 | 480 / 314 / 91 | 2 / 2 | 3.518 ms | 0.497 ms | 5.052 ms | 84.66 ms |
| Abelian transverse and Ward signed powers | 38 | 480 / 314 / 65 | 2 / 2 | 2.268 ms | 1.714 ms | 4.681 ms | 87.50 ms |
| Closed massive-top kite corner and five single dots | 6 | 1,200 / 798 / 142 | 19 / 15 | 4.556 ms | 0.442 ms | 11.977 ms | 475.46 ms |

The massive-top index probe ends on 19 labelled pinches. Their shared Laporta basis conversion gives a 15-dimensional span. The dressed-top recurrence independently reaches its two lower scalar integrals. Full signed coefficients, pivot counts and per-sample timings are recorded in [the dressed-top fixture](fixtures/two-loop-dressed-top-ibp.json), [the light-kite fixture](fixtures/two-loop-light-kite-ibp.json) [the signed Abelian target fixture](fixtures/two-loop-signed-light-kite-ibp.json) and [the heavy-kite fixture](fixtures/two-loop-heavy-kite-ibp.json).

## Reproduction

The two-loop example uses the exact external coordinates of the archived 500 and 750 GeV events. A full point-demand manifest or a small JSON object containing its `point` field is sufficient. It independently varies D=7/2 and 23/5 at each event in the two prime fields 2,147,483,647 and 1,000,000,007. Each sample compares the index-rule coefficients to the RustRed Laporta table, repeats elimination with independent sparse pivot searches, and selects new rows from the fixed original IBP system. All local integrals and coefficient residues are included in the output.

```sh
mkdir -p checks/point-tables
for event in 0 3; do
  jq --argjson event "$event" '.events[] | select(.archive_index==$event) | {point}' \
    reduction/fixtures/point-table-campaign.json > "checks/point-tables/event-$event-qq-demand.json"
done
cargo build --release --locked --offline -j4 --manifest-path reduction/Cargo.toml --example two_loop_nf --example two_loop_match
for sector in bubble-insertion light-kite top-kite; do
  flock "/tmp/pp-tth-symbolica-$UID.lock" reduction/target/release/examples/two_loop_nf \
    "$sector" checks/point-tables/event-0-qq-demand.json \
    checks/point-tables/event-3-qq-demand.json "checks/point-tables/$sector.json"
done
```

An optional fifth argument supplies a JSON array of signed powers or an object with a `targets` array. The `MasslessKite` library API returns residues in the explicit order [P,S]. The graph matcher reads the native HEPKit inventory JSONL with the routed shifts of every edge. It checks integer loop-basis determinant ±1, the original edge species, the two repeated gluon edges for the insertion, and all signed denominator momenta. Additional loop-dependent edges are listed individually as pinches.

The compact source reproduces the archived native graph bindings by itself.

```sh
reduction/target/release/examples/two_loop_match checks/point-tables/graph-bindings.json \
  reduction/fixtures/two-loop-nf-source-graphs.jsonl
cmp checks/point-tables/graph-bindings.json reduction/fixtures/two-loop-nf-graph-bindings.json
```

## Five-point bubble insertions

The quark graph D108 (`5fc4953de640d93c3a63d5e6da35d5b3`) and gluon graph D1032 (`fa4a7007a40e8c954e717b493305bcea`) each keep all five external attachments. Set A=k², B=(k−q)² and X=q². Both graphs have two physical propagators X. The qq̄ ordered slots [A,B,X,X,T1,T2,T3,T4] correspond to native edges [9,10,8,11,5,6,7,12]. In gg these slots correspond to [11,12,9,10,8,6,7,5].

| Channel | T1 | T2 | T3 | T4 |
| --- | --- | --- | --- | --- |
| qq̄ | (q+p1+p2−pt)²−1 | (q+ptbar)²−1 | (q+p1+p2)² | (q+p1)² |
| gg | (q−ptbar)²−1 | (q+pt)²−1 | (q+p2−ptbar)²−1 | (q+p1+p2−ptbar)²−1 |

Four additional signed numerator coordinates 2k·(p1,p2,pt,ptbar) complete the 11 loop-dependent scalar products. RustRed generates all 12 ordinary two-loop identities. The six derivatives with respect to k hold at fixed q. Multiplication by the spectator denominators remains explicit when testing those identities. An independent inner-loop Laporta system with one auxiliary direction w tests signed powers of 2k·w, as well as dots on A and B. The four individual external directions and their six pair sums suffice to test every mixed second moment by polarization. The outer q integration and its dependence on the physical boundary conditions require separate master integrals.

```sh
cargo build --release --locked --offline -j4 --manifest-path reduction/Cargo.toml --example two_loop_pentagon_inner
for channel in qqbar gg; do
  flock "/tmp/pp-tth-symbolica-$UID.lock" reduction/target/release/examples/two_loop_pentagon_inner \
    checks/point-tables/event-0-qq-demand.json checks/point-tables/event-3-qq-demand.json \
    "checks/point-tables/$channel-pentagon-inner.json" "$channel"
done
```

The measured inner tests used two physical events, two noninteger dimensions, two prime fields and two exact outer loop momenta per event. Each channel passed 1,440 full ∂k rows containing 7,312 terms. At the same 16 samples all 1,280 scalar, dotted and rank-one/two coefficient comparisons passed after 160 fresh conditional selections. The conditional system had 54 rows of rank 35, with 9 selected rows and one master. The full row and angular checks took 6.18 ms in qq̄ and 6.60 ms in gg; all conditional fresh selections and their probes took 0.214 s and 0.243 s. Total wall times were 0.246 s and 0.316 s. The compressed fixtures include each exact momentum, external direction and coefficient vector. [Quark-channel results](fixtures/two-loop-qqbar-pentagon-inner.json.gz) and [gluon-channel results](fixtures/two-loop-gg-pentagon-inner.json.gz).

## Integrated outer recurrence

Analytic integration of the scalar massless subloop gives a common bubble normalization and changes the exponent of X from integer c to α=c+2−D/2. Write U_c for the integral with all four spectator powers one. For the five outer momenta q+r_i, define Y_ij=m_i²+m_j²−(r_i−r_j)², with r₀=0 and m₀=0. Let C be the spectator block of Y, y_i=Y_i0 and 1 the four-component unit vector with all entries one. Define L=yᵀC⁻¹y, M=1ᵀC⁻¹y and N=1ᵀC⁻¹1. For each spectator j set

```text
R_j(c) = α I(c+1; a_j=0) + Σ_(i≠j) I(c; a_i=2, a_j=0).
```

The notation retains A=B=1 and every unspecified spectator power is one. The ordinary q+r_j IBPs first solve the four spectator dots. Substituting their solutions in the q-directed IBP gives

```text
α L U_(c+1) = −(D−2α−4)(1−M) U_c + (D−α−4) N U_(c−1)
              − yᵀ C⁻¹ R(c) − 1ᵀ C⁻¹ R(c−1).
```

At c=0 and D=4−2ε, the coefficient of U₁ is εL. U₀ omits the doubled gluon line completely, and U₋₁ inserts X in that same lower sector. In D108, U₀ is the supplied T2 scalar, while U₋₁ needs a numerator reduction on T2. The c=0 relation expresses the ordinary unpinched scalar U₁ using these two integrals and explicit pinches with five or six physical denominators. The c=1 relation then expresses the actual doubled-gluon corner U₂ through the same basis and further explicit pinches. Obtaining a finite virtual contribution through this ε division requires an additional Laurent order in the lower-master combination.

The direct finite-field elimination instantiates each of the five q,p1,p2,pt,ptbar contraction operators at four consecutive fractional-index seeds. It retains every proper spectator pinch as a separate column. The independent index method builds C directly from the physical external invariants and solves the four spectator-dot equations and the central recurrence. The crossed quark graph D109 (`e5b7ba44f2f025620a19cae1719f3aed`) interchanges p1 with p2 and pt with ptbar in the D108 shifts, and keeps native edges [9,10,8,11,5,6,7,12] in the same slot order.

```sh
for channel in qqbar gg qqbar-crossed; do
  for mode in outer fit; do
    flock "/tmp/pp-tth-symbolica-$UID.lock" reduction/target/release/examples/two_loop_pentagon_inner \
      checks/point-tables/event-0-qq-demand.json checks/point-tables/event-3-qq-demand.json \
      "checks/point-tables/$channel-$mode.json" "$channel" "$mode"
  done
done
```

At both the archived 500 and 750 GeV points, the D108, D109 and D1032 comparisons retained 89 columns over 20 generated rows with 220 terms. Rank 20 on the top-sector unknowns determined the 19 requested central powers and spectator dots. The final coefficient maps use 66 independent labels for this comparison, including U₋₁, U₀ and 64 proper spectator pinches. These lower labels can undergo additional reductions. The independently constructed Cayley recurrence, native row order and reversed pivot selection agreed on all eight combinations of event, dimension and prime. Coefficients and per-lane timings are in [the D108 results](fixtures/two-loop-qqbar-integrated-outer.json.gz), [the D109 results](fixtures/two-loop-qqbar-crossed-integrated-outer.json.gz) and [the D1032 results](fixtures/two-loop-gg-integrated-outer.json.gz).

A separate native reconstruction fitted U₁ and U₂ in ε at each fixed external chart. At each archive point each graph needed 18 prime fields and 144 ε probes; the measured fit time ranged from 0.204 s to 0.231 s. The largest exact rational coefficient occupied 524 bits. The D108 and D109 fits also ran at publication s2 and s3 using five and six primes, respectively. Every fit passed 792 held-out finite-field entries, including zeros, and the independent exact evaluator cross-multiplied all 84 nonzero rational functions in Q[ε]. These ten geometry/event combinations compare scalar reduction coefficients. Physical numerical values additionally require the remaining integrals. [Fit and verification statistics](fixtures/two-loop-nf-campaign.json), [published D108 coefficients](fixtures/two-loop-published-qqbar-outer-reconstruction.json.gz) and [published D109 coefficients](fixtures/two-loop-published-qqbar-crossed-outer-reconstruction.json.gz).

The independent `two_loop_outer_exact` example uses exact rational arithmetic to evaluate the displayed recurrence at an explicit ε and writes the complete rational-in-ε coefficients. At the generic s2 and s3 events, U₁ has 34 nonzero terms and U₂ has 50 for each of D108 and D109. For U₁ the numerator degree is at most one over the common denominator ε. For U₂ it is at most two over ε(1+ε). Additional rational regulators verify the numerator interpolation. Setting ε exactly to zero at the recurrence pivot returns an exceptional-point error. The point-specific RustRed fit can be supplied as the optional final argument to compare the two calculations by exact polynomial cross multiplication, including support. The publication points use the mass normalization in [the transformed external charts](fixtures/two-loop-outer-paper-points.json).

```sh
cargo build --release --locked --offline -j4 --manifest-path reduction/Cargo.toml --example two_loop_outer_exact
for point in s2 s3; do
  jq --arg point "$point" '.events[$point] | {point}' \
    reduction/fixtures/two-loop-outer-paper-points.json > "checks/point-tables/$point.json"
done
for channel in qqbar qqbar-crossed; do
  flock "/tmp/pp-tth-symbolica-$UID.lock" reduction/target/release/examples/two_loop_pentagon_inner \
    checks/point-tables/s2.json checks/point-tables/s3.json "checks/point-tables/$channel-paper-fit.json" "$channel" fit
  for point in s2 s3; do
    reduction/target/release/examples/two_loop_outer_exact "checks/point-tables/$point.json" "$channel" -1/3 \
      "checks/point-tables/$point-$channel-exact.json" "checks/point-tables/$channel-paper-fit.json"
  done
done
```

For the e9 pinch of gluon graph D0409 (`03d24d5e579365973675dfdb14728450`), choose k_inner=−l_native−p1 and q_outer=k_native. The remaining inner A,B are native e10,e11, and [X,T1,T2,T3,T4] correspond to [e8,e5,e6,e7,e12]. This scalar geometry interchanges pt and ptbar in D108 while retaining the two beam labels. For a negative central target, solve the same recurrence in the opposite direction. The pivot at c=−j is (j−3ε)N. The native top-induced and contact tensors require c=−4,−3,−2,−1,0,1,2; their corresponding exact scalar substitution rows have 66,50,34,1,1,34,50 terms. The two independent remaining undotted basis integrals are U₋₁ and U₀. The regulator and kinematics are stored alongside each complete rational-in-ε scalar coefficient. [D0409 e9 scalar maps at the archived 500 GeV point](fixtures/two-loop-d0409-e9-central-recurrence.json.gz).

```sh
jq '{point:(.physical_point|{id:(.id+"-D0409-e9-heavy-swap"),chart, coordinates:[.coordinates[0],.coordinates[1],.coordinates[3],.coordinates[2],.coordinates[5],.coordinates[4]]})}' \
  reduction/fixtures/two-loop-gg-d0409-source.json > checks/point-tables/d0409-e9-crossed.json
reduction/target/release/examples/two_loop_outer_exact checks/point-tables/d0409-e9-crossed.json qqbar -1/3 \
  checks/point-tables/d0409-e9-all-signed.json --min-c -4 --max-c 2
```

## Abelian vector-current check

The massless Abelian vacuum polarization contains the exchanged-gluon vertex and two identical quark self-energy insertions. `two_loop_abelian` contracts their Dirac-trace polynomials with the transverse projector before reducing their signed integral powers. It samples the original RustRed Laporta system over prime fields and interpolates in D after putting the answer in the dimensionally homogeneous basis [P,S/s]. Training varies s independently of D. Fresh fixed-point eliminations at the archived 500 and 750 GeV events check every signed target against the tensor-index recurrences. The independent closed formula for the current is used only to audit the recovered functions.

The native transverse contraction has 22 distinct signed integral powers. Adding the two separate Ward contractions brings the union to 38. The primary Laporta run generated 480 rows of rank 314 and selected 65. Its three labelled columns were P, S and the same sunset after reflecting both loop momenta. RustRed fitted eight rational functions from 11 (D,s) samples in each of two 62-bit prime fields. Twelve fresh selections independently checked all 38 signed powers and all eight contracted coefficients at the two external events and D=7/2, 23/5 and 11. The complete run took 0.1693 s with zero singular training probes. [Native fitted functions, signed targets and residues](fixtures/two-loop-abelian-current.json).

In the basis [P,S/s], the measured transverse coefficient is

```text
2(D−2)/(D−1) × [ −(D²−7D+16)/(D−4),
                   4(D−3)(D²−4D+8)/(D−4)² ].
```

The independently fitted longitudinal vertex and one self-energy give [0,4(2−D)/3] and [0,−2(2−D)/3], respectively. Including both self-energy diagrams cancels both components. These coefficients multiply the Abelian colour factor and one closed light flavour.

The longitudinal control reports the vertex separately from one self-energy insertion and their sum with multiplicity two. It divides each longitudinal projection by s² so that all three use [P,S/s].

```sh
cargo build --release --locked --offline -j4 --manifest-path reduction/Cargo.toml --example two_loop_abelian
flock "/tmp/pp-tth-symbolica-$UID.lock" reduction/target/release/examples/two_loop_abelian checks/point-tables/abelian-current.json
```
