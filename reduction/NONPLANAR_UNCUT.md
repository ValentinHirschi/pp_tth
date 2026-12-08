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

## Mixed moments at rank six

The physical numerator can also contain $x^a y^b z^c$. Write $u=w-w_*(z)$ and $C=-B_*H^{-1}$. Here $B=B_*+u^T H u$. The identity $\det H=-sQ/\det G$ makes each component of $C$ a polynomial of degree at most two in $z$. For either $i=x,y$, keep $l$ fixed and take

$$
\delta_i w_j=C_{ij}-u_i u_j,\qquad \delta_i z=0 .
$$

Then $\delta_iB=-2u_iB$. The transverse part of the first loop velocity is $\delta k_\perp=-u_i k_\perp+b \ell_\perp$, where $b$ follows from $\delta(k_\perp\cdot\ell_\perp)$ and the external components follow from $G^{-1}$. The resulting two full loop-momentum vectors have 10 and 11 ordinary monomial/operator coefficients. For a monomial $f$ the top numerator of their uncut divergence is

$$
(C_{ij}-u_i u_j)\,\partial_j f-(D-4)u_i f .
$$

Taking $f=x^{a-1}y^bz^c$ when $a>0$, or $y^{b-1}z^c$ otherwise, gives a single highest-$x,y$-degree term $-(D+a+b-5)x^a y^b z^c$. Every other eight-line numerator has lower $x,y$ degree. Direct differentiation of the original eight uncut inverse propagators supplies 49–56 nonzero seven-line daughters in each of the resulting 77 mixed equations. Combining those with the four pure-$z$ equations gives 81 triangular equations covering all 84 monomials through degree six, including the three period representatives. The complete system has 5,393 nonzero coefficients, each affine in $D$. [Exact physical coefficient table](fixtures/two-loop-gg-d0496-uncut-physical.json.gz).

An independent integration of the two-dimensional quadratic fiber gives the homogeneous part directly. Odd centered moments vanish. Each pairing of $2r$ centered variables contributes its product of $C_{ij}$ divided by $(D-3)(D-1)\cdots(D-3+2r-2)$. Re-expanding the stationary centers gives a polynomial in $z$ to which the quartic recurrence applies. Both computations give identical complex coefficients on the three top integrals at $D=37/10$ and $23/5$.

The original physical example uses the zero-closed-quark gg graph D0496, helicity 11 and ordered colour $\delta^{ab}\delta_{ij}$, at the archived 500 GeV event. It shares the signed scalar quadratics of the one-light-quark graphs D0937/D0939. The numerator includes all 84 monomials. Its source coefficients have degree one in $\epsilon$ and are read as their exact binary64 rational values. The 22 numerator rows in the initial 30-integral independent Laporta control comprise all 20 monomials through degree three plus $z^4,z^5$. Its eight single-dot controls are separate. [Native numerator, normalization and phase space](../benchmarks/two-loop-D0496-D0937-family-scalar-requests.json).

| Numerator rows | $I[1]$ coefficient at $\epsilon=0$ | $I[z]$ coefficient | $I[z^2]$ coefficient | Seven-line integrals with nonzero summed weights at $D=37/10$ and $23/5$ |
| --- | ---: | ---: | ---: | ---: |
| First 22 overlapping controls | $1,634,723.072-352,241.782i$ | $-1,568,937.200+554,958.925i$ | $109,549.774-81,886.406i$ | 641 |
| All 84 physical monomials | $-434,442.190-201,273.829i$ | $-9,812.541-22,482.120i$ | $-2,120.321-1,349.890i$ | 1,647 |

All 84 eight-line sources are resolved at generic $D$. The 1,647 seven-line labels span masks 127, 191, 223, 239, 247, 251, 253 and 254, with 158, 112, 237, 192, 222, 192, 282 and 252 placements respectively. Their values require further seven-line reduction and master-integral transport. The three numbers in each row multiply eight-line Feynman integrals whose physical boundary values remain to be obtained.

The eight native single-pinched numerator faces add 1,008 signed contact rows, of which 776 have a nonzero binary64 weight. At both sampled dimensions, 160 labels coincide with induced terms and 616 labels enter only from the native numerator. All 2,263 summed seven-line labels survive. The distributions by the eight masks above become 237, 191, 312, 267, 297, 267, 361 and 331. The next physical inputs are their integration master values, including their further IBP reductions, the three eight-line boundary values, and any native numerators with at least two pinched lines. [Native seven-line numerator faces](../benchmarks/two-loop-D0496-D0937-family-seven-line-contacts.json).

Every triangular path can use each of the six $x,y$ pivots and four quartic pivots at most once. Their product bounds the common regulator denominator. Sampling the exact weighted uncut rows at twelve rational regulator values then gives rational coefficients for all 2,263 seven-line labels and three eight-line moments. Three further independent regulator values pass all 13,596 real and imaginary coefficient comparisons. Among the seven-line coefficients 430 have a simple pole and 1,833 are regular. The double pole allowed by the common denominator cancels in every coefficient. The fixture records the Laurent orders $-2$ through $+4$. A finite virtual term can require a master through $+1$ for a coefficient with a simple pole, and a coefficient through $+4$ for a master with a fourth-order pole. Generating the physical tables and validating them took 1.605 s in release. [Inputs, charts, timings and digests](fixtures/two-loop-gg-d0496-uncut-physical-campaign.json).

## Single-light D0937 numerator

The native D0937 H11 singlet source contains one closed massless quark loop. Its independent spin trace permits degree one in $D_s$, and its affine spin fit passed the independent $D_s=9$ check. Sixty-five of the 84 top slots and 760 of the 1,008 native single-pinched slots have nonzero binary64 weights. There are 2,247 surviving seven-line weights after the full top reduction and native face addition. Their regulator expansion contains 430 simple poles and 1,817 regular leading terms. At $D=37/10$ the coefficients of the three eight-line moments are $178.52202993+117.16113898i$, $81.21349313+31.92530172i$ and $-6.15031503-2.14048513i$. [Certified native source](../benchmarks/two-loop-D0937-scalar-requests.json) · [Physical reduction with seven-line contacts](fixtures/two-loop-gg-d0937-uncut-physical.json.gz).

The coefficients nearly cancel at $D=4$. The magnitudes of the three residuals are $1.05\times10^{-7}$, $1.74\times10^{-8}$ and $1.42\times10^{-9}$, while the respective sums of the absolute contributions are $1.85\times10^6$, $9.82\times10^5$ and $1.14\times10^5$. The affine native spin refit changes the signs of two real residuals relative to the unconstrained numerator fit. Establishing exact vanishing would require additional control of the original spin and numerator arithmetic. The first-order $\epsilon$ coefficients are $1264.154369+864.936008i$, $-25.643146-80.698291i$ and $30.976935+14.260762i$.

There is an exact test for a proposed four-dimensional numerator. Form its quadratic-fiber polynomial $P(z)$ at $D=4$, reduce it modulo $Q(z)$, and eliminate the remaining cubic with $Q'(z)$. Each of the 84 rational monomial responses agrees with the direct continuation of the generic-$D$ moment recurrence. The three coefficients vanish precisely when the remainder is a multiple of $Q'$, or equivalently when all four residues $P(r)/Q'(r)$ agree at the distinct quartic roots. This test applies to any independent high-precision or analytic numerator in these canonical coordinates. The portable matrix stores the 84 exact rational responses on the three periods. A 106-bit Dirac calculation using the reconstructed exact external Gram chart gives an opposite-helicity residual below $5.103\times10^{-22}$ across all top spins, or $5.041\times10^{-28}$ of the uncompensated term sum. Equal-helicity responses reach 693.52. Across the four strictly four-dimensional cut roots, the separate trace agrees with native HEPKit over all 16 spins within $3.11\times10^{-17}$ of the absolute scalar term sums. These data quantify the numerical residual of the full homogeneous functional at this event. The branch helicity selection also gives an analytic vanishing statement for the opposite-helicity numerator directly on the on-shell cut. [Exact rational 84-by-3 response](fixtures/two-loop-gg-d0937-four-dimensional-functional.json.gz) · [Dirac, HEPKit and physical helicity checks](../benchmarks/two-loop-D0937-four-dimensional-response.json).

## Complete native numerator transfer

The optional full-numerator input carries every signed monomial from the eleven-variable off-shell native expansion. The CLI reads its gzip directly and adds the high and low binary64 parts of every complex coefficient as exact rationals. Each maximal and single-pinched label is matched against the independent face expansions, including their zero padding. This step replaces those coefficients with the complete-source values. Every remaining native term enters once. The 81 uncut equations only create seven-line daughters. Consequently every native two- through six-line term is transferred with its original regulator polynomial, available alongside the induced seven-line weights in the final table.

| Complete H11 singlet transfer | One-light D0937 | Pure-gluon D0496 |
| --- | ---: | ---: |
| Native nonzero signed monomials | 9,870 | 10,318 |
| Nonzero native eight-line / seven-line monomials | 65 / 760 | 65 / 776 |
| Native signed two- through six-line terms carried forward | 9,045 | 9,477 |
| Final eight-line periods / seven-line signed integrals | 3 / 2,247 | 3 / 2,263 |
| Final signed scalar weights across all sectors | 11,295 | 11,743 |
| Real and imaginary weight checks at three fresh regulator values | 67,770 | 70,458 |
| Release time, seconds | 3.433 | 3.471 |

All coefficients are available from $\epsilon^{-2}$ through $\epsilon^4$. All signed labels below seven lines have also been compared component by component against the independent full-native polynomial, including the zero Laurent orders. The result expresses the complete selected graph numerator in scalar integrals. Numerical evaluation of the integrated graph requires their physical master values and the remaining lower-sector IBP reductions. [Complete D0937 weights](fixtures/two-loop-gg-d0937-complete-native-physical.json.gz) · [D0937 source hashes and coverage](fixtures/two-loop-gg-d0937-complete-native-physical-campaign.json) · [Complete D0496 weights](fixtures/two-loop-gg-d0496-complete-native-physical.json.gz) · [D0496 source hashes and coverage](fixtures/two-loop-gg-d0496-complete-native-physical-campaign.json).

The uncut pure-$z$ certificate passed 6,432 coefficient comparisons with native RustRed ordinary rows and 96 direct differentiations at off-cut loop coordinates. This covers both physical events, both primes 1,000,000,007 and 1,000,000,009, and both dimensions $37/10$, $23/5$, in 0.173 s. [Native comparisons](fixtures/two-loop-gg-d0937-uncut-native.json.gz).

The finite Laporta control generates 1,152 ordinary rows from 96 seeds (56 undotted monomials through degree five, 32 one-dot seeds and the eight unit one-line pinches). Across the four specified event/dimension/prime combinations it has rank 1,148 on 4,680 columns. All 30 control integrals reduce on the three proposed top moments and 1,021 distinct proper signed daughters with identical forward and reversed row selection. Forward solves range from 0.100 to 0.106 s, reverse solves from 0.311 to 0.321 s. Including row construction and all four numerical comparisons took 1.857 s. The finite seed box leaves 135 free top columns across its entire column space. The maximal-cut count applies to the generic sector. [Full finite Laporta rows](fixtures/two-loop-gg-d0937-uncut-laporta.json.gz).


Using all 84 undotted monomials through degree six as targets, a rank-six seed bound closes 77 on the three specified top periods plus proper daughters. The seven boundary targets are the degree-six monomials in $X,Y$ without $Z$. Their 500 GeV H11 weights vanish in both supplied graphs. Raising the seed bound to seven closes all 84, including these controls, across both the archived and published physical events. The ordinary 1,920-row system has rank 1,916 in 8,370 columns at all four event/dimension/prime combinations. Its 3,770 proper signed daughter labels are preserved. Forward selection took 0.534–0.602 s per combination and reverse selection 2.261–2.338 s. The four runs together took 12.406 s. All 1,008 top coefficients (84 targets × three periods × four configurations) agree with the independent exact geometric reduction evaluated at the corresponding event. The analytic 81-row construction additionally passed 43,144 raw coefficient comparisons and 1,944 off-cut integrand evaluations over eight prime/dimension/event combinations. [Rank-six ordinary control](fixtures/two-loop-gg-d0937-rank-six-laporta-controls.json.gz) · [Rank-seven control with all target powers and proper-column digests](fixtures/two-loop-gg-d0937-rank-seven-laporta-controls.json.gz) · [Native coefficients and off-cut checks](fixtures/two-loop-gg-d0937-rank-six-uncut-native-campaign.json).

## Parametric seven-line triangle

In sector 223 the missing line is $D_6=k^2$. The remaining triangle in $k$ has $A=D_3=(k-l)^2$, $B=D_4=(k-l+p_2)^2$ and $C=D_5=(k-p_1)^2$. Set $q=k-l+p_2$ and take the divergence of $q$ times the integrand with powers $A^{-a}B^{-b}C^{-c}$. For a numerator homogeneous of degree $h$ in $q$, this gives

$$
(D+h-a-2b-c)I = a I[B/A]+c I[B/C]-c I[D_1/C],\qquad D_1=(l-p_1-p_2)^2 .
$$

Here brackets multiply the original integrand. The identity follows from $q\cdot\partial_k(A,B,C)=(A+B,2B,B+C-D_1)$. Each branch lowers either the power of $B$ or that of $D_1$. Once either power reaches zero the branch is a six-line integral. All five scattering invariants remain free. The external mass ratio also drops out of these coefficients, so the same table applies for the rational choice $m_t^2=1$, $m_H^2=(1250/1733)^2$.

At helicity 11 and singlet colour, 27 of the 312 requested seven-line labels of each graph have numerators independent of $k$. Reducing these 27 labels symbolically in $D$ gives 102 nonzero entries on 60 distinct six-line integrals. The all-unit row gives coefficients $+1/(D-4),+1/(D-4),-1/(D-4)$ in the order of the equation. A local Python run took **0.52 ms** to form the complete symbolic table for this subset, **0.477 s** to read and select the physical requests from both graph archives, and **5.05 ms** to check nine off-shell derivatives and 306 specialized coefficients. This step ends at six-line integrals. The full five-invariant reduction to masters and the numerical transport have separate costs still to be measured. [Signed coefficients and timings](fixtures/two-loop-gg-parametric-triangle-223.json)

To regenerate this table, run `python -B reduction/examples/nonplanar_parametric_triangle.py /tmp/pp-tth-triangle-223.json` from the repository root.

## Reproduction

The native regeneration script starts from the two stable HEPKit graph identifiers, rebuilds all sixteen single-pinch faces and the two full numerator polynomials, then checks the signed powers and coefficients against the archive. Run it from the repository root with a fresh output directory. [Native numerator replay](../benchmarks/reproduce-two-loop-nonplanar-numerators.sh)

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
flock "/tmp/pp-tth-symbolica-$UID.lock" "$bin" "$classification" "$archive" "$paper" \
  /tmp/d0937-laporta.json 5 1 verify
flock "/tmp/pp-tth-symbolica-$UID.lock" "$bin" "$classification" "$archive" "$paper" \
  /tmp/d0937-rank-six.json 6 1 mixed-certificate
cargo build --release --locked --offline -j3 --manifest-path reduction/Cargo.toml --example two_loop_nonplanar_projection
reduction/target/release/examples/two_loop_nonplanar_projection \
  benchmarks/two-loop-D0496-D0937-family-scalar-requests.json /tmp/d0496-physical.json \
  "$classification" /tmp/d0937-laporta.json \
  benchmarks/two-loop-D0496-D0937-family-seven-line-contacts.json \
  benchmarks/two-loop-D0496-uncut-scalar-numerator.json.gz
reduction/target/release/examples/two_loop_nonplanar_projection \
  benchmarks/two-loop-D0937-scalar-requests.json /tmp/d0937-physical.json \
  "$classification" /tmp/d0937-laporta.json \
  benchmarks/two-loop-D0937-seven-line-contacts.json \
  benchmarks/two-loop-D0937-uncut-scalar-numerator.json.gz
```
