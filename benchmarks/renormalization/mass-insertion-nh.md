# Native one-loop mass insertion $D M^1_h$ and the $n_hC_F$ UV closure ($q\bar q\to t\bar tH$)

This campaign adds the missing input $\delta^1 D M^1_h$ to the two-loop UV map of [two-loop-uv.md](two-loop-uv.md). The map's sources are read-only: `src/renormalization/two_loop.rs` and the release golden file are unchanged. The new files are the example `examples/two_loop_mass_insertion.rs` and the golden file [mass-insertion-nh-golden.json](mass-insertion-nh-golden.json).

    cargo run --offline --release --example two_loop_mass_insertion                  # full JSON report
    cargo run --offline --release --example two_loop_mass_insertion -- --golden      # timing-free golden
    cargo run --offline --release --example two_loop_mass_insertion -- --check benchmarks/renormalization/mass-insertion-nh-golden.json

## Convention (resolved, and tested by negative controls)

$D=m\,\partial/\partial m$ is a **partial** derivative. It acts on every internal top line, in both the denominators and the numerator mass, in the closed top loop and on the open top line. Held fixed are the external momenta, the external spinors, $\mu$ and the $Ht\bar t$ coupling. The on-shell external legs belong to $Z_Q$, and the Yukawa coupling belongs to $Z_y=Z_m$ as a separate factor ($y_0$ multiplies every diagram exactly once). Flavour decoupling does not add a $D$ term. $Z_a$ depends on the *renormalized* on-shell mass, and its $\zeta^{(1)}\delta^1$ re-expansion is already in $Z_Q$ and $Z_m$ in the release. The bare $M^1_h$ does not depend on the coupling scheme.

The closed-top amplitude is $M^1_h=\sum_k W_kJ_k$:

- $J_0$ is the Born. Its weight $W_0$ is the transverse vacuum polarization.
- $J_{1,2}$ are the two $Hg^*g^*$ triangle currents. Each is built from the fixed external spinors and the gluon propagators.

Each weight is $W_k=\sum_j r_{kj}I_j$ over the masters $A_0, B_0(s), B_0(u), B_0(h), C_0$, all with internal mass $m$. Scaling the internal mass as $m\to\lambda m$ gives

$$W_k(\lambda)=\lambda^{d_k}\,w_k(\mathrm{inv}/\lambda^2,\mu^2/\lambda^2),\quad d=(0,+1,-1),\qquad D M^1_h=\sum_k (DW_k)\,J_k + W_0\,DB .$$

The second term is the open-line insertion. It uses the existing Born mass insertion $DB$.

The release's projections are reused unchanged:

- **CDR:** the ε-linear spin sums of the Born (`cdr_spin_colour_sum_eps`), of the metric triangle current (`cdr_born_triangle_metric_eps`) and of $\langle B|DB\rangle$ (`cdr_mass_interference_eps`). The momentum current has no $D-4$ part.
- **HV:** the 16 four-dimensional helicities.

## Two independent derivatives

- **Route A: analytic insertions.**
  - $DA_0=(2-2\varepsilon)A_0$.
  - $DB_0(x)=4[(1-2\varepsilon)B_0-(1-\varepsilon)A_0/m^2]\,m^2/(4m^2-x)$, an exact identity from integrating the Feynman parameter by parts. A dotted-propagator quadrature reproduces it to $\le 1.6\times10^{-15}$.
  - $DC_0=2(1+\varepsilon)\Gamma(1+\varepsilon)\iint F^{-2-\varepsilon}$, a dotted triangle on the existing simplex contour, converged to $\le 8\times10^{-12}$.
  - The rational $r_{kj}$ are read through the public projection with unit masters. They reproduce the library weights to $1.4\times10^{-13}$, and their λ-derivative uses Richardson-extrapolated 5-point stencils (truncation $\le 6\times10^{-13}$).
- **Route B: independent mass variation.** Finite differences in λ of the complete $W_k(\lambda)$, with fresh master integrations at six rescaled points. The step is set to 1/20 of the λ-distance to the nearest normal threshold. This matters at 500 GeV, where $u=4.085$ and the distance is 0.0105.

The two routes agree in both real and imaginary parts at every order $\varepsilon^{-2}\ldots\varepsilon^{2}$. The largest difference is $5.5\times10^{-12}$ of the largest coefficient at the paper points and $1.5\times10^{-9}$ at 500 GeV, where finite-difference noise dominates.

Exact checks:

- **Leading pole.** $(DM^1_h)_{-1}=-\tfrac43T_F(DB)_0$ holds to $1.8\times10^{-13}$. It is carried entirely by the open line. The closed-loop part has no pole, because $\Pi_h$'s UV pole does not depend on the mass.
- **Heavy-top probe.** With all invariants scaled by σ, the low-energy theorem at fixed $Ht\bar t$ gives $DW_{1,2}/W_{1,2}\to-1$. The measured deviations are $0.126/0.116$ at σ=10⁻² and $0.0118/0.0108$ at σ=10⁻³, linear in σ, and the two routes give the same values.

## Results: $DM^1_h$ (CDR, a=αs/4π units, unit $n_h$, includes $T_F$)

| Point | ε⁻¹ | ε⁰ | ε¹ | ε² |
| --- | ---: | ---: | ---: | ---: |
| paper1 | −15.999745 | −3.619904 − 43.938128 i | 62.049831 − 2.352687 i | 15.735234 + 59.407914 i |
| paper2 | −11.641952 | −13.153759 − 25.288160 i | 36.501685 − 29.570242 i | 55.164827 + 40.766139 i |
| paper3 | −9.170568 | −25.783025 − 6.174734 i | −7.163160 − 57.859555 i | 82.812045 − 18.986345 i |

The report also gives HV values, the closed-loop and open-line parts separately, and route B.

**Input check.** The native CDR $M^1_h$ matches the published one-loop $h$ column from ε⁻² through ε¹ at ≤ 0.17 of the published allowance.

## $n_hC_F$ closure against Agarwal et al. (the term that was missing)

Inputs are on the $C_F$ slice: the published bare $C_F$ and $h$ one-loop columns, the native CDR $B$, $DB$ and $DM^1_h$, and the release map. The renormalized finite part is compared with the published UV-renormalized $hC_F$ value. The allowance is the release's bound $\sum|{\rm response}|$ over independent published errors, plus the route A−B difference propagated through $\delta^1$.

| Point | $\delta^1DM^1_h$: ε⁻² / ε⁻¹ / ε⁰ / ε¹ | Value implied by the release | Renormalized ε⁰ | Published | Difference / allowance |
| --- | --- | ---: | ---: | ---: | ---: |
| paper1 | 63.9990 / 242.2675 / **375.1265** / 394.9715 | 375.13 ± 0.09 | 2872.88619 | 2872.88533 | 0.0009 / 0.089 = **0.010** |
| paper2 | 46.5678 / 200.8755 / **378.6068** / 454.8685 | 378.60 ± 0.11 | 2047.14389 | 2047.13600 | 0.0079 / 0.107 = **0.074** |
| paper3 | 36.6823 / 213.4354 / **599.9933** / 1021.8794 | 599.99 ± 0.13 | 1045.35679 | 1045.35467 | 0.0021 / 0.130 = **0.016** |

At every point the dominant error source is the published two-loop bare $hC_F$ ε⁰ entry.

- **Poles.** ε⁻⁴ is exactly 0. The ε⁻³ ratios to the allowance are 0.39, 0.18 and 0.22. At ε⁻², the result minus the IR prediction $-2C_F M^1_{h,\rm ren}$ is 1.02, 1.92 and 0.78 of the allowance. These are the same published-error exceptions the release already lists; at ε⁻² only the exact leading part of $DM^1_h$ contributes.
- **ε⁻¹.** The renormalized values are −923.787, −818.536 and −701.382. These are not checked: the $n_hC_F$ IR ε⁻¹ prediction is not implemented.
- **Route variants.** Route B, and route A with the *native* $M^1_h$ in place of the published $h$ column, give the same finite ratios to within $5\times10^{-7}$ relative.

**Negative controls.** Each control replaces the result in the same closure. The table gives the finite-part ratio to the allowance at paper1, paper2 and paper3; each fails decisively.

| Control | paper1 | paper2 | paper3 |
| --- | ---: | ---: | ---: |
| $DM^1_h=0$ | 4195 | 3527 | 4621 |
| $D$ also acts on the $Ht\bar t$ coupling ($y\propto m$: $+M^1_h$) | 2633 | 1718 | 2179 |
| closed loop only (open-line $W_0\langle B\vert DB\rangle$ dropped) | 1122 | 240 | 237 |
| μ/m held fixed (total scaling: $+2\varepsilon M^1_h$) | 4730 | 3297 | 2853 |
| weight dimensions $d_k$ dropped | 1391 | 1395 | 2014 |
| HV projection used in the CDR closure | 4684 | 3424 | 2487 |

## Archived 500 GeV event

The table gives $\delta^1DM^1_h$ divided by $2BB\,(16\pi^2)^{-2}$, per unit $n_h$, for ε⁻² / ε⁻¹ / ε⁰ / ε¹.

| μ | HV | CDR |
| --- | --- | --- |
| $m_t$ | 3.1724 / 21.1823 / 301.1348 / 1154.5070 | 3.1724 / 17.9804 / 279.7464 / 849.8447 |
| 1 GeV | 3.1724 / −44.2326 / 538.7840 / −5187.2938 | 3.1724 / −47.4345 / 583.4193 / −5731.6323 |

The leading pole is exact to $2.6\times10^{-12}$ and the routes agree to ≤ $1.5\times10^{-9}$. A native CDR $M^1_h$ is now available here as well.

**Closure: not applicable.** No native or archived bare two-loop $n_hC_F$ amplitude exists at this event. With $M^1_h$ and $DM^1_h$ supplied, the only input still missing for the $q\bar q$ $n_h$ counterterm total is the native bare one-loop gauge amplitude $M^1_{\rm gauge}$. It enters through $(z_a^1+Z^1)_h\otimes M^1_{\rm gauge}$.

## Costs (release build, single thread; not part of the golden)

| Stage | paper1 | paper2 | paper3 | 500 GeV (each μ) |
| --- | ---: | ---: | ---: | ---: |
| Central masters (Feynman-parameter contour) | 16 ms | 4.1 ms | 3.7 ms | 15 ms |
| Route A insertions (3 dotted bubbles, dotted triangle) | 23 ms | 7.5 ms | 6.6 ms | 21 ms |
| Rational table, one point (5 unit evaluations) | 0.12 ms | 0.06 ms | 0.04 ms | 0.05 ms |
| Route B: 6 rescaled master integrations | 132 ms | 30 ms | 29 ms | 125–139 ms |
| Whole point, including 9 closure variants | 0.19 s | 0.048 s | 0.045 s | 0.18–0.19 s |

The full run takes 0.70–0.76 s, including the heavy-top probe. No boundary or transport solve is needed:

- Route A uses only analytic and dotted Feynman-parameter integrals at the physical point.
- A transport version of route B would be much more expensive. The archived closed-top kernel ([closed-top.json](../transport/closed-top.json)) needs 459 s of cold AMF boundary per Higgs-mass ratio, then 1–9 ms per warm point. Its fixed-$h$ kernel cannot follow $h/\lambda^2$, so route B through transport would need a new boundary for each λ: about 6 × 459 s per point. It was not run.

## What is still missing, and what it limits

- **$q\bar q$ $n_h$:** inputs are now complete except for the native $M^1_{\rm gauge}$. The published $n_hC_F$ and $n_hC_A$ totals close at all three points. A native $n_h$ total at 500 GeV additionally needs the bare two-loop $n_h$ amplitude.
- **$q\bar q$ gauge monomial ($C_F^2$, $C_FC_A$, $C_A^2$):** two inputs are missing.
  - $DM^1_{\rm gauge}$: the internal-mass derivative of the full one-loop gauge amplitude, with top lines in vertices, boxes and pentagons. A gauge amplitude with internal top mass independently variable at fixed external momenta and spinors has yet to be supplied to this counterterm calculation.
  - $D^2B$.

  Both enter the $1$ monomial only. Even with $D^2B$, no closure is possible without $DM^1_{\rm gauge}$, so $D^2B$ was not computed here.
- **$gg$ $n_h$:** two inputs are missing.
  - The two-loop heavy-loop on-shell gluon residue constant ($C_AT_F$, $C_FT_F$), which the source used does not provide.
  - The $gg$ closed-top $DM^1_h$. Its closed-top amplitude includes massive boxes and pentagons and is archived only as values, not as weights times masters, so the method used here does not apply directly.

  Until both exist, no UV-renormalized $gg$ $n_h$ coefficient can be asserted.
- **$gg$ gauge and $n_l$ monomials:** these still lack $DM^1_{\rm gauge}$, $D^2B$ and $DM^1_l$ respectively, as listed in the release.
