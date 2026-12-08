# Two-loop closed-top on-shell gluon residue ($gg$, $n_h$)

The two-loop UV map in [two-loop-uv.md](two-loop-uv.md) leaves one constant open for $gg$: the $n_h$ part of the external residue at order $a^2$. This campaign supplies it, with both colour structures $C_AT_F$ and $C_FT_F$, and contracts it with the real $gg$ Born.

The release operator `TwoLoopUvScheme::with_colour` now applies it: the $gg$ $n_h$ external two-loop slot is `ClosedTopGluonResidue::new(colour, m_t, μ², 4).slot`, for any colour factors, top mass and positive scale, so $Z^2B$ is complete in every monomial of both channels. $q\bar q$ is unchanged (its $n_h$ external slot is $Z_q$). The release test `only_process_inputs_remain_missing` (formerly `only_inputs_and_the_two_loop_gluon_residue_remain_missing`) now requires every $gg$ monomial to be complete for SU(3) and a custom colour, and the slot and $Z^2B$ to equal this module. The compact golden of `two_loop_uv_assembly` does not contain $gg$ $n_h$ and is unchanged; its full report now shows $Z^2B$ at $gg$ $n_h$ instead of a missing entry. The files are:

- `src/renormalization/closed_top_gluon_residue.rs`, registered with one `pub mod` line in `src/renormalization.rs`, with three unit tests; the wiring in `src/renormalization/two_loop.rs`.
- `examples/two_loop_gluon_residue_nh.rs`.
- [closed-top-gluon-residue-golden.json](closed-top-gluon-residue-golden.json).
- [closed_top_gluon_residue_derivation.py](closed_top_gluon_residue_derivation.py), the independent derivation (standard library only), and [closed-top-gluon-residue-derivation.json](closed-top-gluon-residue-derivation.json), its output.

Commands:

    cargo test --offline --release --lib closed_top_gluon_residue
    cargo run  --offline --release --example two_loop_gluon_residue_nh                 # full JSON report
    cargo run  --offline --release --example two_loop_gluon_residue_nh -- --golden     # timing-free golden
    cargo run  --offline --release --example two_loop_gluon_residue_nh -- --check benchmarks/renormalization/closed-top-gluon-residue-golden.json
    python -B benchmarks/renormalization/closed_top_gluon_residue_derivation.py --json OUT.json   # ≈1 min, exit 0 when all checks pass

## Source, normalization and scheme

The primary source is Czakon, Mitov, Moch, [arXiv:0707.4139](https://arxiv.org/abs/0707.4139). Eq. (22) gives the bare residue with the pole mass $m$, and eq. (23) defines the coupling:

$$Z_3=1+a_s^b\,n_hT_F\Big(-\frac{2}{3\epsilon}\Big)+(a_s^b)^2n_hT_F\big[C_FR_F(\epsilon)+C_AR_A(\epsilon)\big]+n_h^2\ldots,\qquad a_s^b=\frac{\alpha_s^b}{2\pi}\Big(\frac{\mu^2}{m^2}\Big)^{\epsilon}e^{\epsilon\gamma_E}\Gamma(1+\epsilon),$$

$$R_F=\frac{4\epsilon^3-7\epsilon-1}{\epsilon(4\epsilon^3-8\epsilon^2-\epsilon+2)},\qquad R_A=\frac{-4\epsilon^5+15\epsilon^3+\epsilon^2-11\epsilon-3}{2\epsilon^2(4\epsilon^4-4\epsilon^3-13\epsilon^2+7\epsilon+6)}.$$

Eq. (24) is the renormalized form. Bärnreuther, Czakon, Fiedler, [arXiv:1312.6279](https://arxiv.org/abs/1312.6279), App. A, reproduce it term by term as $Z_g$. Mitov–Moch, hep-ph/0612149, give only the one-loop term, and Chetyrkin–Kniehl–Steinhauser, hep-ph/9708255, give the decoupling $\zeta_3$, which is a different object.

The map works in $a_0=\alpha_s^b/(4\pi)$ with $A=e^{\gamma_E\epsilon}\Gamma(1+\epsilon)(\mu^2/m^2)^\epsilon$, so $a_s^b=2a_0A$:

- **One loop:** $-a_0\,z_h$ with $z_h=\tfrac43T_FA/\epsilon$. This is the release's existing slot.
- **Two-loop bare:** $4a_0^2A^2T_F(C_FR_F+C_AR_A)$. With the pole mass, $C_FR_F$ already contains the mass counterterm $\delta^1 m\partial_m\Pi_1$.

## Map to the Rust counterterm operator

`TwoLoopUvScheme` writes $M=a_0y_0[B+a_0M^1+a_0^2M^2]\cdot Z_{\rm ext}Z_Q$, with $a_0=aZ_a$ and $\alpha_s^{(n_l)}$ decoupled at zero momentum.

- The $gg$ external factor is $Z_{\rm ext}=(\sqrt{Z_3})^2=Z_3$, one $\sqrt{Z_3}$ for each incoming gluon.
- Its two-loop slot `two[0][n_h]` (factor index 0 = ext) is the $a^2n_h$ coefficient of $Z_3(a_0(a))$.
- With $Z_a=1+a(z_0+z_l+z_h)$ and $z_0=-\beta_0^{\rm pure}/\epsilon=-\tfrac{11}{3}C_A/\epsilon$, that coefficient is

$$Z_{\rm ext}^{(2)}\big|_{n_h}=\underbrace{4A^2T_FC_FR_F}_{\texttt{bare\_cf}}+\underbrace{4A^2T_FC_AR_A}_{\texttt{bare\_ca}}\;\underbrace{-\,z_0z_h}_{\texttt{coupling\_reexpansion}}.$$

The other cross terms are already in the release:

- $n_ln_h$: the slot is $-z_lz_h$.
- $n_h^2$: the slot is $z_h^2-z_h^2=0$.

There is no two-loop 1PI diagram with both a top and a light loop. In $\alpha_s^{(n_l)}$ and in $\alpha_s^{(n_l+1)}$ the slot is identical. Through $\epsilon^0$ it equals four times the $C_F$ and $C_A$ brackets of eq. (24):

$$4n_hT_F\Big\{C_F\Big[-\frac1{2\epsilon}-L-\frac{15}4\Big]+C_A\Big[\frac{35}{36\epsilon^2}+\frac{13L/18-5/8}{\epsilon}-\frac54L+\frac{L^2}9+\frac{13}{48}+\frac{13\pi^2}{216}\Big]\Big\},\quad L=\ln\frac{\mu^2}{m^2}.$$

`ClosedTopGluonResidue::new(colour, m_t, μ², last)` returns the three parts and the slot from $\epsilon^{-2}$ through $\epsilon^{\rm last}\le\epsilon^4$. $A$ is taken through $\epsilon^8$ from the $\zeta$ values. The operator applies it as

$$Z^2_{n_h}B,\qquad Z^2_{n_h}=\sum_{\rm factors}Z^{(2)}_{n_h}+\sum_{i<j}Z^{(1)}_iZ^{(1)}_j\big|_{n_h}.$$

The wiring in `two_loop.rs` is `ext_heavy2 = Some(ClosedTopGluonResidue::new(colour, top_mass, mu_squared, RESIDUE_LAST)?.slot)` with `RESIDUE_LAST = 4`. The sum $Z^2_{n_h}$ stays limited to $\epsilon^0$ by the published Agarwal et al. constants.

## Independent derivation (no literature input)

`closed_top_gluon_residue_derivation.py` uses only the standard library and exact `Fraction` arithmetic. It computes the zero-momentum transverse self-energy from Feynman rules in Peskin–Schroeder conventions, in general covariant gauge with $\eta=1-\xi$.

The diagrams are:

- two self-energy insertions ($C_FT_F$);
- the vertex graph ($(C_F-C_A/2)T_F$);
- the two three-gluon triangles;
- the gluon bubble with a top insertion;
- the four-gluon tadpole with a top insertion (symmetry factor ½).

Ghosts cannot touch a top loop at two loops. Pure-gluon and light parts are scaleless at $q^2=0$.

The method:

1. Dirac traces in $d$ dimensions.
2. Taylor expansion to $O(q^2)$, or $O(q^4)$ for the $q_\mu q_\nu$ contraction, and exact angular averaging.
3. Exact reduction to the closed-form $(m,m,0)$ vacuum integrals.

Each integral is a rational function of $\epsilon$ times $\Gamma(1+\epsilon)^2$, so the result is exact. Colour factors come from explicit SU(2) and SU(3) matrices, decomposed into $C_FT_F$ and $C_AT_F$ and checked on SU(4). The run takes 59 s on a single core.

| Check | Result |
| --- | --- |
| One-loop $\Pi_1(0)/(T_Fa_0A)$ | $-4/(3\epsilon)$ exactly |
| $g_{\mu\nu}\Pi^{\mu\nu}$ at $O(q^0)$, i.e. $\Pi^{\mu\nu}(0)=0$ | 0 through $\epsilon^6$, per colour structure and per $\eta^0,\eta^1,\eta^2$ |
| Transversality $q_\mu q_\nu\Pi^{\mu\nu}$ at $O(q^4)$ | 0 through $\epsilon^6$, per colour structure and power of $\eta$ |
| $\xi$ dependence of $\Pi_2(0)$ | the $\eta^1$ and $\eta^2$ coefficients are 0 through $\epsilon^6$ |
| vs eq. (22), $C_F$ (bare plus $\delta^1 m\partial_m\Pi_1$) | exact through $\epsilon^7$ |
| vs eq. (22), $C_A$ | exact through $\epsilon^7$ |
| Mass counterterm dropped | $C_F$ fails: $+6/\epsilon$ instead of $-2/\epsilon$ |

The transversality and $\Pi(0)$ checks only cancel between diagram classes. They therefore fix the relative sign of the three-gluon and quark-gluon vertices, the symmetry factors and the colour orientation.

Exact coefficients per $T_FA^2$ ($a_0$ units, $n_h=1$):

| | $\epsilon^{-2}$ | $\epsilon^{-1}$ | $\epsilon^0$ | $\epsilon^1$ | $\epsilon^2$ | $\epsilon^3$ | $\epsilon^4$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| $C_F$ ($4R_F$) | 0 | −2 | −15 | −31/2 | −223/4 | −479/8 | −3551/16 |
| $C_A$ ($4R_A$) | −1 | −5/2 | 13/12 | −169/72 | 1765/432 | −22801/2592 | 261709/15552 |
| $C_F$ without mass counterterm | 0 | 6 | −13/3 | 35/6 | −157/12 | 611/24 | −2461/48 |

## Checks in the example (all pass)

The comparisons with eq. (24) are made at $L=0$, at $L=-2\ln173.3$ (μ² = 1 GeV²), at $L=2.27$ and at $L=3$, over $\epsilon^{-2}\ldots\epsilon^0$.

| Check | Max deviation |
| --- | ---: |
| Module vs exact derivation (17 coefficients) | 2.1×10⁻¹⁶ relative |
| Slot vs 4×eq. (24), $C_F$ and $C_A$ | 2.8×10⁻¹⁴ |
| $C_F$ slot + release $Z_a^{(2)}\vert_{n_h,C_F}$ (Agarwal et al. eqs. 40, 46; abelian $Z_g=Z_3^{-1/2}$) | 0 |
| Release one-loop ext slot vs 2×eq. (24), one loop, through $\epsilon^2$ | 1.4×10⁻¹⁴ |
| Release $n_ln_h$ ext slot vs 4×eq. (24) $n_lT_F$ bracket | 2.8×10⁻¹⁴ |
| $z_h^2-z_hz_h^{\rm pole}$ vs 4×eq. (24) $n_hT_F$ bracket ($\alpha^{(n_f)}\to\alpha^{(n_l)}$); release $n_h^2$ slot | 3.6×10⁻¹⁵; exactly 0 |
| $Z^2$ recomposed from public accessors vs the release's own $Z^2B$ (36 slots: every monomial, both channels, three scales) | 0 |
| Release $gg$ $n_h$ slot vs module slot through $\epsilon^4$, and release $Z^2B$ vs recomposition (SU(3) and $C_F,C_A,T_F=0.7,2.3,0.4$, four $(m_t,\mu^2)$ each) | 0 |
| Release $Z^2B$ at $n_h$ vs this table's complete $Z^2_{n_h}B$, every point, scale and projection | $<10^{-12}$ (asserted) |
| Colour: gram product vs explicit SU(3) sum $\sum_{a,b,k,l}\vert\cdot\vert^2$, every helicity, 8 points | ≤ 1.8×10⁻¹⁵ relative |
| Helicity sum vs the release's HV projection | 0 |

The one-loop and $n_ln_h$ comparisons fix the leg multiplicity: the release slot is the whole $Z_3$, for both gluons.

**Negative controls.** Each control replaces the slot. The table gives the maximum absolute deviation from 4×eq. (24) in $a^2$ units; the correct slot gives ≤ 3×10⁻¹⁴.

| Control | $L=0$ | μ² = 1 GeV² | $L=3$ |
| --- | ---: | ---: | ---: |
| one leg ($\sqrt{Z_3}$) | 7.5 | 51.1 | 13.5 |
| four legs ($Z_3^2$) | 15.0 | 102.3 | 27.0 |
| mass counterterm dropped | 26.0 | 538.5 | 153.7 |
| re-expansion $-z_0z_h$ dropped | 4.89 | 263.9 | 26.0 |
| re-expansion sign flipped | 9.78 | 527.7 | 52.0 |
| $(\alpha/4\pi)^2$ read for $(\alpha/2\pi)^2$ | 11.25 | 76.7 | 20.25 |
| log doubled ($\ln\mu/m$ confusion) | n/a | 193.3 | 12.0 |
| one $A$ instead of $A^2$ on the bare $C_F$ part | n/a | 20.6 | 6.0 |
| overall sign flipped | 30.0 | 204.5 | 54.0 |

## The constant at $\mu=m_t$ (SU(3), $n_h=1$, $a^2$ units)

| Part | $\epsilon^{-2}$ | $\epsilon^{-1}$ | $\epsilon^0$ | $\epsilon^1$ | $\epsilon^2$ |
| --- | ---: | ---: | ---: | ---: | ---: |
| bare $C_FT_F$ (with $\delta^1$) | 0 | −1.333333 | −10.000000 | | |
| bare $C_AT_F$ | −1.500000 | −3.750000 | −0.842401 | | |
| $-z_0z_h$ | 7.333333 | 0 | 6.031425 | | |
| **slot** | **5.833333** | **−5.083333** | **−4.810976** | −23.952219 | −39.117395 |
| $Z^2_{n_h}$ (all factors and cross terms) | −2.833333 | 3.027778 | −10.043907 | | |

$Z^2_{n_h}$ is known through $\epsilon^0$ only, because the release's published constants stop there.

## Born contraction: archived 500 GeV $gg$ event

The contraction is $2\langle B|Z_{\rm ext}B\rangle=Z_{\rm ext}\cdot2\langle B|B\rangle$, summed over all colours and all 16 helicities. The per-helicity values are in the report. CDR uses the ε-dependent polarization multiplicities of `BornProjections::gg`. Values are given divided by $2BB|_{\epsilon^0}(16\pi^2)^{-2}$; the absolute GeV⁻² values are in the report.

$2BB|_{\epsilon^0}=5.490147233\times10^{-3}$ (HV $=$ CDR at $\epsilon^0$).

| μ | Projection | Slot × 2BB: ε⁻² / ε⁻¹ / ε⁰ | Complete $Z^2_{n_h}B$: ε⁻² / ε⁻¹ / ε⁰ |
| --- | --- | --- | --- |
| $m_t$ | HV | 5.833333 / −5.083333 / −4.810976 | −2.833333 / 3.027778 / −10.043907 |
| $m_t$ | CDR | 5.833333 / −22.017964 / 21.205313 | −2.833333 / 11.253170 / −24.302428 |
| 1 GeV | HV | 5.833333 / −49.760210 / 170.872581 | −2.833333 / 61.451385 / −674.827199 |
| 1 GeV | CDR | 5.833333 / −66.694840 / 326.589393 | −2.833333 / 69.676777 / −858.694096 |

**Other $n_h$ kinds at the archived point, μ = $m_t$ (same scaling).** These come from the release operator. They are listed separately and are not summed:

| Kind | HV | CDR | Status |
| --- | --- | --- | --- |
| $Z^2_{n_h}B$ (this work) | see above | see above | complete |
| $\delta^2_{n_h}DB$ | −1.705481 / 1.421234 / −4.924986 | −1.705481 / 6.418119 / −12.426523 | complete |
| $Z^1_{n_h}\delta^1DB$ | 0 | 0 | $Z^1_{n_h}=0$ in $gg$ |
| $(z_a^1+Z^1)_{\rm gauge}\otimes M^1_h$ | ε⁻¹ −36.265726+0.023088i, ε⁰ −8.198209+0.851025i | ε⁻¹ −36.265726+0.023088i, ε⁰ 93.880194+0.909590i | closed-top contribution from the archived $M^1_h$ through ε¹ |
| $(z_a^1+Z^1)_h\otimes M^1_{\rm gauge}=z_h\otimes M^1_{\rm gauge}$ | — | — | HV through ε⁻¹ from the MadLoop-derived $M^1_{\rm gauge}$ ([gg-gauge-one-loop.md](gg-gauge-one-loop.md)); ε⁰ missing (needs $M^1_{\rm gauge}$ at ε¹) |
| $\delta^1DM^1_h$ | — | — | **missing**: $gg$ closed-top mass derivative (archived as values, not weights × masters) |
| bare $M^2_{n_h}$ | — | — | **missing**: no native or archived bare two-loop $gg$ $n_h$ amplitude |

For the closed-top one-loop input, changing from $\mu=m_t$ to $\mu=1$ GeV adds $\ln(1/m_t^2)M^1_{h,0}$ to its ε¹ coefficient. The corresponding finite $(z_a^1+Z^1)_{\rm gauge}M^1_h$ contribution in the table’s units is $465.410216+0.549511i$ in HV and $567.488619+0.608075i$ in CDR. The full coupling-and-field entry keeps the missing bare gauge amplitude explicit. The bare two-loop amplitude is still needed for a renormalized $gg$ result at $n_h$.

## Other physical points

| Point | Born source | μ | $2BB\vert_{\epsilon^0}$ | Complete $Z^2_{n_h}B$, HV | Complete $Z^2_{n_h}B$, CDR |
| --- | --- | --- | ---: | --- | --- |
| nearby2 | MadLoop | $m_t$ | 5.490002×10⁻³ | as archived | −2.833333 / 11.253462 / −24.302927 |
| sqrt490 | MadLoop | $m_t$ | 7.087464×10⁻³ | as archived | −2.833333 / 10.990903 / −23.833225 |
| sqrt750 | MadLoop | $m_t$ | 9.188762×10⁻⁴ | as archived | −2.833333 / 9.682277 / −21.898508 |
| sqrt1200 | MadLoop | $m_t$ | 6.155329×10⁻⁴ | as archived | −2.833333 / 9.650355 / −21.711467 |
| paper1 | $m_t=1$ | $s/4$ | 169.42308 | −2.833333 / −9.585711 / −24.641274 | −2.833333 / −4.083508 / −9.371493 |
| paper2 | $m_t=1$ | $s/4$ | 98.79049 | −2.833333 / −7.457943 / −18.241580 | −2.833333 / −2.264994 / −8.015634 |
| paper3 | $m_t=1$ | $s/4$ | 69.55179 | −2.833333 / −6.456281 / −15.782048 | −2.833333 / −1.037569 / −7.137199 |

For HV, the scaled value is $Z^2_{n_h}$ itself, so it depends only on $\mu/m_t$. The MadLoop rows at μ = $m_t$ therefore equal the archived row. The partial $(z_a^1+Z^1)_{\rm gauge}\otimes M^1_h$ is in the report for all five MadLoop events. At the paper points $M^1_h$ is not archived for $gg$.

## Costs

| Stage | Cost |
| --- | --- |
| Independent derivation (Python, exact, 1 core) | 59 s |
| Example run: constant and controls / recomposition / Born at 8 points | 2.5 ms / 0.35 ms / 13 ms; 0.6 s wall including process start |
| Unit tests | 3 new tests, < 0.01 s |
| Literature retrieval | arXiv HTML of 0707.4139, 1312.6279, hep-ph/0612149, hep-ph/9708255 |

No AMF, transport or solver jobs were run.
