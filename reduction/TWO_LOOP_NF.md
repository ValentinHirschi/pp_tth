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

The fresh gluon-channel survey found corresponding complete graphs D0367 (`649e54037af8f7055eebf58504df24cc`) for the exchanged-gluon kite, D0370 (`0ad6dcfd70d5fae32b74ec984f41185a`) for its repeated-quark self-energy and D1072 (`169511db0e85e56568805eda76e25bd2`) for the dressed top. The surveyed coupled single-light-loop inventory has 56 quark-channel and 332 gluon-channel graphs. It includes alternative attachments on the external tree. The public source lists the eight representative graphs used for the four measurements in each channel. The complete and pinched matches are counted separately in the survey. [Graph sources](fixtures/two-loop-nf-source-graphs.jsonl) and [native momentum bindings](fixtures/two-loop-nf-graph-bindings.json).

The following timings are totals over eight samples. Each probe includes all targets. The last column covers eight independent new row and pivot selections and evaluations at fixed physical kinematics. The intervening basis-map cost includes multiplying both coefficient tables and checking the results. These runs used one worker.

| Scalar targets | Targets | Native candidate rows / rank / selected | Index terminal integrals / rank | Laporta probes | Index probes | Basis map and comparison | Fresh selections and probes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Dressed off-shell top, including the double gluon | 9 | 360 / 208 / 49 | 2 / 2 | 2.061 ms | 0.332 ms | 2.564 ms | 38.93 ms |
| Closed massive-top kite corner and five single dots | 6 | 1,200 / 798 / 142 | 19 / 15 | 4.556 ms | 0.442 ms | 11.977 ms | 475.46 ms |

The massive-top index probe ends on 19 labelled pinches. Their shared Laporta basis conversion gives a 15-dimensional span. The dressed-top recurrence independently reaches its two lower scalar integrals. Full signed coefficients, pivot counts and per-sample timings are recorded in [the dressed-top fixture](fixtures/two-loop-dressed-top-ibp.json) and [the heavy-kite fixture](fixtures/two-loop-heavy-kite-ibp.json).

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
