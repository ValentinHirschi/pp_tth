# Two-loop UV counterterms for 2⟨M⁰|M⁽²⁾⟩

The module `src/renormalization/two_loop.rs` maps bare inputs to the bare-to-renormalized addition at relative order $a^2$, with $a=\alpha_s^{(n_l)}/(4\pi)$, for $q\bar q,gg\to t\bar tH$. It covers six flavour monomials ($1,n_l,n_h,n_l^2,n_ln_h,n_h^2$) and six kinds of counterterm. The scheme is MS-bar $\alpha_s^{(n_l)}$ with the top decoupled at zero momentum, an on-shell top mass and Yukawa ($Z_y=Z_m$), and on-shell top and external residues. The map is linear, so it applies to one colour or helicity component, an HV spin sum or a CDR spin sum. A coefficient is produced only where every contributing input is known. The example `examples/two_loop_uv_assembly.rs` checks it against published and native data.

    cargo run --offline --release --example two_loop_uv_assembly                 # full JSON report
    cargo run --offline --release --example two_loop_uv_assembly -- --golden     # timing-free golden
    cargo run --offline --release --example two_loop_uv_assembly -- --check benchmarks/renormalization/two-loop-uv-golden.json

The golden file [two-loop-uv-golden.json](two-loop-uv-golden.json) holds only compared numbers. The `--check` mode compares them at a relative tolerance of $10^{-9}$, or $10^{-3}$ for stress and scaled-difference ratios, and prints timings separately.

## Constants: what is now complete

All two-loop constants are taken from Agarwal et al., App. A.1, eqs. (39)–(46) ([arXiv:2402.03301v3](https://arxiv.org/html/2402.03301v3#A1)). They are quoted per $(\alpha_s/2\pi)^2$ in $\alpha_s^{(n_l+1)}$. The module multiplies them by 4 and re-expands in $a^{(n_l)}$, which adds $\zeta^{(1)}\delta^{(1)}$ to $Z_Q$ and $Z_m$ at $n_h$.

| Monomial | $q\bar q$ constants | $gg$ constants | Process inputs still missing |
| --- | --- | --- | --- |
| $1$ ($C_F^2$, $C_FC_A$, $C_A^2$) | complete (new: $Z_Q$, $Z_m$) | complete | bare $M^2$, $D M^1_{\rm gauge}$, $D^2B$ |
| $n_l$ | complete | complete | $gg$: $DM^1_l$ (with the native bare $M^2$) |
| $n_h$ | complete (new: $Z_q$, $Z_Q$, $Z_m$, $\zeta^{(2)}$, two-loop $\alpha_s$) | complete (new: two-loop closed-top gluon residue, [closed-top-gluon-residue.md](closed-top-gluon-residue.md)) | $q\bar q$ mass insertion evaluated at 500 GeV and three published points. $gg$ still requires $DM^1_h$; the bare HV gauge $M^1$ through ε⁰ at 500 GeV and 1 TeV is in [gg-gauge-one-loop.md](gg-gauge-one-loop.md). |
| $n_l^2$, $n_ln_h$, $n_h^2$ | complete | complete | none |

The printed $C_F^2$ and $C_A$ constants contain `4 ln(2π²)`, `−2 ln(2π²)` ($Z_Q$) and `2 ln(2π²)`, `−ln(2π²)` ($Z_m$). This is read as multiples of $\pi^2\ln 2$. The pole-mass control below fixes that reading: the literal logarithm misses it by 0.43 in the $x^2$ coefficient.

Independent controls on the transcribed constants (module unit tests):

- **Pole mass** (Gray, Broadhurst, Grafe, Schilcher 1990). The test forms $Z_m^{\rm OS}/Z_m^{\overline{\rm MS}}$ at $\mu=M$. Its poles match the standard $\overline{\rm MS}$ $Z_m$ to $10^{-12}$ for both $n_l=0$ and $n_l=5$. Its finite part reproduces $\bar m(M)/M=1-\tfrac43x-(13.4434+\tfrac89-1.0414\,n_l)x^2$ within the printed precision.
- **Decoupling** (Chetyrkin, Kniehl, Steinhauser, on-shell mass). Inverting $\zeta$ gives $\alpha^{(n_l)}/\alpha^{(n_l+1)}=1-xL/6+x^2(-7/24-19L/24+L^2/36)$ to $10^{-13}$.
- **Renormalization group.** For $Z_m$, $Z_Q$ and $Z_q$, the identity $\partial_l c_k=2c_{k-1}+\beta_0 z_{1,k}$ holds at $\epsilon^{-1}$ and $\epsilon^0$ for every scale tested.
- **Formula structure.** For random complex inputs, the general map reproduces eqs. (48)–(50) coefficient by coefficient for $ll$, $lh$, $hh$, $lC_F+lC_A+ld_{33}$ and $hC_F+hC_A+hd_{33}$. These are the paper's own assembly formulas.

## Uncertainty propagation (fixed)

The previous `counterterm_error_bound` moved every published one-loop error by +1σ at once and then took the absolute value of the sum. With signed responses this can cancel, so it is not a bound.

The new `IndependentSourceBound` treats each published entry (colour column, ε power) as one independent source. It computes that source's signed complex response through the whole map, including the μ restoration and every slot that uses the source. The bound is $\sum_{\rm sources}|{\rm response}_q|$ for each Laurent coefficient $q$.

Stress tests use 2000 random ±1 sign vectors and 2000 uniform $[-1,1]$ vectors per case. The realized deviation never exceeds the bound: the maximum ratio is 1.000, attained by the extremal sign vector. Against the old same-sign estimate, the realized deviation reaches 10.4× (hC_A at ε⁻²) and 1.48× at ε⁰ (ll at paper3).

The unit test builds a cancellation mutation: a mirrored second source makes the same-sign estimate exactly zero, while the bound is attained exactly. Grouping several uses of one source never exceeds the split bound. In the published closure, every allowance is the combined bound over three source types plus a $10^{-12}$ relative floor:

- one-loop counterterm inputs
- two-loop bare entries
- published finite entries

## Published quark-channel results (Agarwal et al., three points, $m_t=1$, $\mu^2=s/4$)

**Physical inputs.** The native CDR Born ($B_0$, $B_1$) and the Born mass insertion $DB$ are checked against the published one-loop data:

- the $C_F$ IR double pole and the $l$ and $h$ UV poles
- the analytic $P\cdot B$ against the $l$ column through ε¹
- all five one-loop UV-renormalized finite columns ($C_F$ uses $DB$)

The largest ratio to the allowance is 0.17.

**Two-loop closure.** The table gives the ratio of the finite difference to its allowance, with the renormalized finite value in native units in brackets for paper1.

| Structure | paper1 | paper2 | paper3 | Pole check (scope) |
| --- | ---: | ---: | ---: | --- |
| $n_l^2$ | 0.022 (−105.06103) | 0.092 | 0.023 | ε⁻⁴…ε⁻¹ vanish (IR-free) |
| $n_ln_h$ | 0.019 (−208.20309) | 0.055 | 0.151 | ε⁻⁴…ε⁻¹ vanish |
| $n_h^2$ | 0.207 (−79.89875) | 0.006 | 0.233 | ε⁻⁴…ε⁻¹ vanish |
| $n_hd_{33}$ | 0.090 (208.1491) | 0.031 | 0.060 | ε⁻⁴…ε⁻² vanish ($Z_{\rm IR}$ ε⁻² is $C_F$-diagonal) |
| $n_l(C_F+C_A+d_{33})$ | 0.004 (317.807) | 0.123 | 0.111 | finite only |
| **$n_hC_A$ (new)** | **0.005 (−1236.290)** | **0.045** | **0.023** | ε⁻⁴…ε⁻² vanish |
| $n_hC_F$ without $\delta^1DM^1_h$ | not a check | not a check | not a check | ε⁻⁴, ε⁻³ vanish; ε⁻² vs $Z_{\rm IR}$ |

The new $n_hC_A$ component uses the $C_F=0$ slice, where $\delta^1=0$ and $DM^1_h$ drops out exactly. It tests the two-loop $\alpha_s$ $C_AT_Fn_h$ term, $\zeta^{(2)}_{C_A}$, the $2z_0z_h$ cross term and the decoupling re-expansion against the published finite values.

For $n_hC_F$, the leading part of the missing term is exact: $(DM^1_h)_{-1}=-\tfrac43T_F(DB)_0$. With it, the renormalized ε⁻² equals the infrared prediction $-2C_F\,M^1_{h,\rm ren}$, which uses the published one-loop $h$. The ratios are 1.02, 1.92 and 0.78 across the three points. The bare and renormalized reference columns imply finite values of 375.13, 378.60 and 599.99 for $\delta^1DM^1_h$. An explicit internal-mass derivative gives **375.1265, 378.6068 and 599.9933**. With that native input the $n_hC_F$ finite coefficients agree within 0.074 of the published comparison allowance. The comparison uses the reference bare two-loop amplitude. [Native derivative, independent mass variation and three-point comparison](mass-insertion-nh.md)

**Strict-bound exceptions.** Five pole entries exceed ratio 1. In every case the bound is dominated by a single published two-loop bare pole entry, and the counterterm side contributes about $10^{-10}$:

| Point | Structure | Pole | Ratio | Dominant source | Relative deviation |
| --- | --- | --- | ---: | --- | ---: |
| paper1 | $n_hC_F$ | ε⁻² | 1.02 | bare $hC_F$ ε⁻² | 1.4×10⁻⁶ |
| paper2 | $n_hd_{33}$ | ε⁻² | 6.97 | bare $hd_{33}$ ε⁻² | 1.9×10⁻⁸ |
| paper2 | $n_hC_A$ | ε⁻² | 1.54 | bare $hC_A$ ε⁻² | 1.1×10⁻⁶ |
| paper2 | $n_hC_F$ | ε⁻² | 1.92 | bare $hC_F$ ε⁻² | 5.1×10⁻⁶ |
| paper3 | $n_ln_h$ | ε⁻¹ | 1.03 | bare $lh$ ε⁻¹ | 1.1×10⁻⁵ |

The quoted errors are the authors' integration estimates, not strict intervals. Each case is a deviation of 1–7 quoted errors in that entry alone, so the pass criterion is not relaxed and these entries are listed instead.

The RGE replay rescales μ by κ = ¼, 4, 16 and agrees with the four-dimensional RGE to 4.8×10⁻⁷ of 100 Born.

## Native 500 GeV event

Native inputs are the analytic massless one-loop factors, the native HV closed-top one-loop $q\bar q$ amplitude and the archived complete $gg$ $n_ln_h$ one-loop input. The map reproduces every independently renormalized native two-loop projection that exists: $q\bar q$ and $gg$ $n_l^2$ in HV and CDR, $q\bar q$ $n_ln_h$ in HV, and $gg$ $n_ln_h$ at the archived scale. The maximum difference is 1.9×10⁻¹⁴ of $(2BB)(16\pi^2)^{-2}$.

The counterterm table also reports the remaining monomials by kind. Their missing entries are process inputs only: $DM^1$ per flavour, $D^2B$, and the native gauge, $n_l$ and $n_h$ bare one-loop amplitudes where these are not native. The $gg$ $n_h$ gluon residue constant is now supplied by `closed_top_gluon_residue`, so $Z^2B$ is complete in every monomial of both channels. No native bare two-loop amplitude exists for the $1$, $n_l$ or $n_h$ monomials, so no renormalized total is asserted there.

## Timings (this run, release, not part of the comparison)

| Part | Seconds |
| --- | ---: |
| Published closure, all three points (inputs, 7 structures, sources, stress with 4000 vectors per case, RGE) | 0.020–0.029 |
| Native 500 GeV (Born projections, closed-top scalars 0.022 s, both channels and scales) | 0.028–0.033 |

The binary uses double-precision numerics. Symbolica appears only as a `Rational` conversion of the three closed-top invariants, with no Symbolica state.
