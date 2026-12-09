# Independent Scientific Review: `T1[39..44]` Direct Box Check (Native 213 / 87 / 151)

**Date (UTC):** 2026-12-09  
**Reviewed package (read-only):** `reduction/t1_box_direct/` (rows 39–44 scope only; sector-118 scripts excluded from physics scope)  
**Prior checkpoint inspected:** `checks/native-campaign/maintenance-20261209/checkpoints/t1-box-direct-sector118-test-subagent.md`  
**Private evidence directory:** `checks/native-campaign/post-maintenance-20261209T0909Z/t1-39-44-direct-review/`  
**Release gate JSON:** `checks/native-campaign/post-maintenance-20261209T0909Z/milestones/t1-39-44-direct-review.json`

## Verdict

- **Physics & numerical validity:** **PASS-NO-DEFECT** (0 physics/math blockers). All six canonical rows `T1[39..44]` (native sectors 213, 87, 151), their signs, propagator conventions, root sheets (`sqrtG1`, `sqrtG3`, `sqrtG4`), Feynman $+i0$ causal sheet, exact native-to-paper momentum routing, and weight 0–4 values are independently verified with zero shared code.
- **Portable release gate:** **CONDITIONALLY_APPROVED** (hold public commit/staging until the concrete packaging, staleness, documentation, and error-budget items below are addressed).

## 1. Independent Methods (Zero Shared Code with `t1_box_direct`)

1. **Exact analytic 1D polylogarithm reduction for `T1[41,42]` (native 87) and `T1[43,44]` (native 151):**
   Because the massless line $y$ ($\rho_1$ for 41/42; $\rho_4$ for 43/44) has $c_{yF}=0$, $c_{yx}=0$, and $m_y=0$, it enters linearly in $e = 1 - Ax - By - i0$ and $R = x(1+mx) + y$ and drops out of $d = 1 + Cx$ altogether ($A=v_{45}$, $B=q^2+v_{23}$ or $q^2+v_{12}$, $C=-v_{15}$ or $-v_{34}$). Integrating $y\in(0,\infty)$ in closed form yields exact classical polylogarithms $\text{Li}_{k+1}(\zeta(x)-i0)$ with $\zeta(x)=1+(1-Bx-i0)/(Ax(1+mx))$. Splitting the 1D integral at the exact threshold $x=1/B$ ($\zeta=1$) into $(0,1/B)$ (using cancellation-free Jonquière inversion for $\text{Li}_n(1+\delta-i0)$) and $(1/B,\infty)$ eliminates **all contour rotation angles $\theta$**, **all Cauchy circles**, and **all 2D sector decompositions**. Evaluated in `mpmath` at 45 decimal digits (`h=1/16` vs `h=1/20`), it converges to `1e-29`–`1e-42` in ~2 s per row.
2. **Non-projective 2D exact-$\epsilon$-series solver for `T1[39,40]` (native 213):**
   Evaluates $(x_2,x_3)\in(0,\infty)^2$ with $x_3$ scaled by $1/A$ (centering the pole of $1-Ax_3$) and exact truncated $\epsilon$-series arithmetic in 80-bit `clongdouble` (zero Cauchy circle, zero 5-sector projective decomposition).
3. **Exhaustive from-scratch momentum-routing & 5-line subsector census:**
   Derived directly from `benchmarks/two-loop-D0496-D0937-family-scalar-requests.json` (`native_loop_edge_momenta`) and literal arXiv:2312.08131v2 `eq:T1props` / `anc/T1/basis.m` / `anc/roots.m`.

## 2. Blind Results vs Exposure-Bearing Checks vs Native-214 (`45/46` / Z-Crossing)

- **New strictly BLIND results (`fresh`, 500.774 GeV):** `blind_fresh_freeze.json` (SHA-256 `d128e9eb29fa4696f3a075d206922f8ee6c697392301bb75952a587666c64f14`, frozen `2026-12-09T11:48:08Z`) was computed solely from `events.json` kinematics before opening `bank-fresh.json.gz` or `compiled-values.json.gz`. Post-freeze unblinding (`11:54Z`):
  - `T1[39]`: `2.83e-16` vs both `native_planar` and `compiled_qd` (`comb_ratio = 1.0e-5`).
  - `T1[40]`: `1.87e-12` vs both `native_planar` and `compiled_qd` (`comb_ratio = 0.079`).
  - `T1[41..44]`: `4.6e-30`–`3.1e-29` vs `native_planar` (`comb_ratio <= 6.7e-5`) and **`4.5e-38`–`4.6e-37`** vs `compiled_qd` (at the 38-digit serialization floor of our freeze!).
  - Exact analytic low weights verified on `fresh`: `w0=w1=0` (`39,41,43`), `w0=-1/6` & `Im w1=-pi/2` (`40`), `w0=-5/12` & `Im w1=0` (`42,44`).
- **Exposure-bearing checks (`500_GeV`, `fixed_mass_paper1`, `s1..s4`):** Values were already present in repo banks/ancillary before this review (though never read by our solvers). Our 45-digit 1D polylog solver matches `compiled_qd` to `4.8e-38`–`9.3e-37` (`500_GeV`, `paper1`), `native_planar` to `7.5e-30`–`2.5e-29`, bank `s0` to `2.2e-29`–`2.5e-28` (resolving `s0` as ~30–50× more accurate than `s4` at `1.3e-27`–`1.8e-26`), and published 30-digit `s1..s4` to `3.3e-35` (`s4`), `6.1e-30` (`s2`), `4.7e-29` (`s1`), `4.8e-26` (`s3`).
- **Distinction from native-214 `T1[45,46]` / Z-crossing:** The separate `reduction/t1_45_46_direct/` package verifies native mask 214 (`T1[45,46]`) and checks `T1[45,46](E) == T1[39,40](E_Z)` at the Z-crossed point `E_Z`, which does NOT evaluate `T1[39,40](E)` itself and does NOT touch `T1[41..44]` at all. Independently here, we also proved algebraically and verified numerically to `6.8e-38`–`7.0e-37` (weights 0–5 at `500_GeV` and `fresh`) the exact Z-crossing identity `T1[41,42](E_Z) == T1[43,44](E)`.

## 3. Challenge to Contour Variation (`T1[41,42]` and `T1[43,44]`) & Realistic Error Radius

Sweeping `theta in {0.35, 0.50, 0.70, 0.90, 1.15}` at `level=5, 6` and `r=0.15, 0.09` in `box_direct.py` against our 45-digit 1D exact reference proves:

1. **Root cause of the huge `theta=0.35` discrepancy:** Purely **under-converged level-5 tanh-sinh quadrature** due to the $1/e$ pole at $u_* = 1/(1+v_{45})$ shrinking the analytic strip half-width $d(\theta) \approx \theta / (\pi \cosh t_*)$ (at `paper1`, $v_{45}=37.05$ puts $u_*=0.0263$, $\cosh t_*=1.56$). Increasing `level` from 5 to 6 at `theta=0.35` collapses the weight-4 error by **$2\times 10^4\times$ to $2.5\times 10^7\times$**:
   - `500_GeV`: Row 41 `8.00e-10 -> 7.16e-15`; Row 42 `2.84e-09 -> 1.42e-13`; Row 43 `4.93e-10 -> 3.66e-15`; Row 44 `2.80e-09 -> 1.34e-13`.
   - `paper1`: Row 41 `1.44e-06 -> 6.63e-13`; Row 42 `2.00e-06 -> 9.60e-13`; Row 43 `2.01e-05 -> 9.41e-13`; Row 44 `2.68e-05 -> 1.06e-12`.
2. **Cauchy `r=0.09` variant on dotted rows (40, 42, 44):** At `level=6`, `r=0.09` has error `2.2e-12`–`2.9e-12`, which is **8×–18× WORSE** than `r=0.15` (`1.2e-13`–`3.8e-13`), because the smaller circle amplifies `complex128` roundoff via $r^{-7}$ (eps⁻³ pole × eps⁻⁴ Cauchy extraction), NOT because `r=0.15` is aliasing-limited.
3. **Realistic radius vs reported `tol` vs actual central discrepancy (weight 4):**
   - `500_GeV` rows 41/42: actual `1.08e-14` / `1.34e-13`, realistic L1 radius `2.21e-14` / `2.38e-12` (`act/real = 0.49` / `0.06`), reported `tol` `4.00e-09` / `1.42e-08` (**inflated $1.8\times 10^5\times$ / $6.0\times 10^3\times$**).
   - `paper1` rows 41/42: actual `1.28e-12` / `2.02e-12`, realistic L1 radius `1.97e-12` / `5.76e-12` (`act/real = 0.65` / `0.35`), reported `tol` `7.20e-06` / `9.98e-06` (**inflated $3.7\times 10^6\times$ / $1.7\times 10^6\times$**).
   - `paper1` rows 43/44 (omitted from README!): actual `6.53e-12` / `8.47e-12`, realistic L1 radius `7.66e-12` / `1.32e-11` (`act/real = 0.85` / `0.64`), reported `tol` `1.00e-04` / `1.34e-04` (**inflated $1.3\times 10^7\times$ / $1.0\times 10^7\times$**).
   - Across all 12 `(500_GeV, paper1) x (39..44)` weight-4 entries, `actual / realistic_L1` lies strictly in `[0.03, 0.85]`.

## 4. Falsification of Wrong Sheets & Invariants on Sensitive Observables

- **Row 41 `v15*(1+1e-6)` at `paper1`** (weakest control in `t1_box_direct` at ratio `1.49`): true shift is `8.52e-6` (`w4`), detected at **`4.3e6`** against realistic L1 radius and **`3.6e23`** by our 1D analytic solver.
- **Missing symmetric controls on rows 43 & 44:** Row 43 `v34*(1+1e-6)` (`shift = 3.10e-5`) and Row 44 `mTsq*(1+1e-6)` (`shift = 2.62e-5`) at `paper1` **would FAIL `check.py`'s `required_ratio=1.0` under the inflated `reported_tol`** (`rep_SNR = 0.31` and `0.19`), whereas realistic L1 detects them at `4.1e6` and `2.0e6` (and 1D analytic at `5.0e22` and `3.9e23`).
- **Anti-causal $+i0$ wrong sheet:** Shifts rows 41–44 by `O(10..10^2)` (exact complex conjugate of causal values to `<= 4.4e-37`, SNR `~1e39` in 1D, `1e13`–`1e14` against realistic L1).
- **Wrong root sheets (`-sqrtG3`, `-sqrtG4`) and missing unit-row interchange `41 <-> 43`:** Shifts `4.79`–`73.5` (SNR `1e29`–`1e39` in 1D, `1e13`–`1e14` realistic L1).
- **Exact $h$-independence of native 87/151 vs $h$-dependence of native 213:** Switching binary64 `h` to exact decimal `(125/173.3)^2` at 500 GeV leaves `T1[41..44]` strictly invariant (`<= 3.95e-37`, proved algebraically because $p_H$ only enters via $(p_H+p_{t/\bar t})^2$), whereas `T1[39]` shifts by `1.27e-15` (resolved at `130x` by our 80-bit exact-series solver, unresolved by binary64 `t1_box_direct`).

## 5. Routing Coverage, Packaging Blockers, and Untested Scope

- **Literal momentum routing & coverage:** Exhaustive search over all $\binom{8}{5}=56$ native 5-line sectors × 4 physical crossings × unimodular loop maps proves unique 1-to-1 top-crossed bindings (`213 <-> 39/40`, `87 <-> 41/42`, `151 <-> 43/44`, `214 <-> 45/46`) with 2-fold bubble-line exchange ($\rho_5 \leftrightarrow \rho_7$, proving $1/z_5 \leftrightarrow 1/z_7$ symmetry) and zero duplication at generic non-Z-symmetric charts.
- **Portable release blockers (packaging/docs/gate, zero physics blockers):**
  1. Mixed `sector118_*` WIP files (6 files + 6 extra rows in `published_pins.json`) in `reduction/t1_box_direct/` bundled by `clean_archive_check.sh`.
  2. Stale `receipts/compare.json` (`22:28Z`, predates `22:45Z` `check.py`; lacks `published_pins`, `literal_insertion_check`, `pinned_sha256`).
  3. `README.md` omits sector 151 (rows 43/44) from title, Laurent tables, and weight-4 error/quadrature/contour maxima (underreporting paper1 error by 4.2× and contour spread by 13×).
  4. `theta=0.35` level-5 under-convergence misattributed as contour uncertainty, inflating `tol` up to `1.3e7x` and blinding symmetric `1e-6` controls on rows 43/44.
  5. Asymmetric negative controls (no kinematic perturbation on row 43, no `mTsq` control on row 44, no unit-row interchanges `39<->41/43`, `41<->43`).
- **Explicitly untested scope:**
  - Above-threshold `q^2 > 4 m_T^2` points `s2` (`q^2/m_T^2 = 3145/528 = 5.956`) and `s3` (`36766/9089 = 4.045`) for rows `39/40` (quadratic form $R$ develops real positive zeros inside $x_2,x_3>0$ and requires genuine contour deformation).
  - Weight-5 comparison for `39..44` against external references (computed here on `fresh` and all charts for 41–44, but external banks only store weights 0–4; Z-crossing `41/42 <-> 43/44` is self-checked through weight 5).
  - Threshold limits $\sqrt{G_1},\sqrt{G_3},\sqrt{G_4}\to 0$ and $q^2\to 4m_T^2$.
  - No new Born partial sum, no IBP/parent reduction audit, no sector 118/220 integration, no native supervisors/dashboard/board/public edits.
