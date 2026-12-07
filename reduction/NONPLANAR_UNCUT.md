# Uncut cubic and higher moments for D0937 and D0939

The uncut integrals with numerators z³ through z⁶ reduce to the three eight-line moments with numerators 1, z and z² and explicit seven-line daughters. The equations are exact in D at the archived 500 GeV event and at Agarwal point 1. At each event the cubic equation has 197 nonzero daughter coefficients in addition to the four top-sector coefficients. Every daughter keeps its full signed propagator and numerator powers. [Exact uncut equations](fixtures/two-loop-gg-d0937-uncut-exact.json.gz) · [Derivation of the three homogeneous moments](NONPLANAR_LIGHT_BOX.md).

Let k,l be the common canonical loop momenta, x=k·pt, y=k·ptbar and z=l·p2. In D0937, k equals the second native loop. In D0939 it equals its negative. In both graphs l equals the first native loop plus p1+p2, hence z=k_native·p2+s/2. Comparing all eight signed native momenta fixes these assignments. The first eight integer powers in each table follow the common denominator tuple. The last three powers represent x, y and z as inverse propagators, so an entry −3 in the final slot inserts z³. [Native graph classification and exact propagators](../benchmarks/two-loop-eight-line-classification.json).

## Full loop-momentum identity

On the cut, write the Baikov polynomial as a quadratic in $w=(x,y)$, with Hessian $2H$, center $w_*(z)$ and stationary value proportional to the quartic $Q(z)$. The component of k in the external two-plane transverse to the beams equals half that of l at the stationary point. In particular $w_*$ is affine in z. The following velocity scales the entire quadratic by $Q'$, including its stationary value.

$$
\delta z=Q,\qquad \delta w=Qw_*'+\tfrac12\big[Q' I-Q H^{-1}H'\big](w-w_*).
$$

To lift this motion to k and l, separate their components orthogonal to all four external momenta. Let $V=l_\perp^2$ and $W=k_\perp\cdot l_\perp$. Their perpendicular velocities are

$$
\delta l_\perp=\frac{\delta V}{2V}l_\perp,\qquad
\delta k_\perp=\tfrac12\left(Q'-\frac{\delta V}{V}\right) k_\perp+
\frac{\delta W-W Q'/2}{V}l_\perp.
$$

The external Gram matrix supplies the remaining components. In the basis k,l,p1,p2,pt,ptbar this gives a polynomial vector with 48 nonzero monomial/operator coefficients, each of total ISP degree at most four. Exact checks at independent rational loop coordinates verify the polynomial interpolation, and direct differentiation verifies tangency to all eight propagators on the cut. The resulting polynomial defines an ordinary vector field also off the cut.

The uncut calculation differentiates this vector field multiplied by $z^n/\prod_{i=1}^8 D_i$. At a fixed rational phase-space point every quadratic derivative contracted with k,l or an external momentum is affine in the eleven integral coordinates. An exact change of coordinates therefore gives each integral coefficient directly as a constant plus a multiple of D. For $n=0,1,2,3$ the top-sector part agrees exactly with

$$
\sum_{j=1}^4 q_j\left[n+\frac{D-4}{2}j\right]I[z^{n+j-1}],\qquad Q=\sum_{j=1}^4q_j z^j.
$$

The coefficient of the highest power is $q_4(n+2D-8)$. Dividing by this coefficient orders the four equations as a triangular reduction to the three homogeneous moments. The regulator remains generic when forming this division. The cut quartic from the full derivatives agrees, after monic normalization, with all five coefficients from the independent maximal-cut calculation at both events.

| Canonical seven-line mask | Daughter terms per equation | Existing seven-line family match |
| ---: | ---: | --- |
| 127 | 21 | Open |
| 191 | 21 | Open |
| 223 | 28 | T1 |
| 239 | 19 | T1 |
| 247 | 21 | T1 |
| 251 | 19 | T1 |
| 253 | 37 | Open |
| 254 | 31 | Open |

The masks refer to the denominator order above, with bit 0 selecting the first line. These equations leave physical boundary values for the three top integrals and the seven-line daughters to be supplied by their differential systems.

At two kinematic points, two prime fields and two regulator values, ordinary loop-momentum derivatives reproduce 6,432 signed coefficients of the exact equations. A separate evaluation of the divergence away from the cut passes all 96 point tests. The eight finite-field samples took 0.173 s locally. Rebuilding the exact equations at both events took 0.022 s. These timings cover the identities and their checks. [Kinematics, hashes and timings](fixtures/two-loop-gg-d0937-uncut-campaign.json) · [Signed finite-field certificates](fixtures/two-loop-gg-d0937-uncut-native.json.gz)

## Reproduction

The exact mode writes a triangular coefficient table in `[constant, coefficient of D]` order. The finite-field mode generates the twelve ordinary momentum-space operators with RustRed and compares the resulting uncut coefficients directly. `verify` additionally constructs the finite Laporta seed matrix and repeats sparse elimination in reverse row order. `pilot` runs the first physical configuration. Use an existing writable output directory.

```sh
cargo build --release --locked --offline -j3 --manifest-path reduction/Cargo.toml --example two_loop_nonplanar
bin=reduction/target/release/examples/two_loop_nonplanar
classification=benchmarks/two-loop-eight-line-classification.json
archive=reduction/fixtures/two-loop-gg-d0409-source.json
paper=benchmarks/oracle/two_loop/amplitude_points.json
"$bin" "$classification" "$archive" "$paper" /tmp/d0937-exact.json exact
flock "/tmp/pp-tth-symbolica-$UID.lock" "$bin" "$classification" "$archive" "$paper" \
  /tmp/d0937-native.json 5 1 certificate
```
