# Checkpoint: independent integration of the six closed-top Higgs-on-loop boxes (gg → tt̄H)

Status **complete** for every order at both events. It was written at 2026-12-09 06:05 UTC, before the 07:45 dispatch freeze. **No owned processes, jobs or workers are running.** No commits, pushes, board posts, delegates or cluster jobs were made. Existing releases and workers are untouched. `CARGO_BUILD_BUILD_DIR` was never touched and no Cargo or Rust build ran.

Campaign directory: `checks/native-campaign/maintenance-20261209/gg-heavy-six-boxes-independent-20261209T0500/` (389 KiB; standalone Python 3 + numpy).

## Scope and method

The work covers graphs D104, D105, D112, D113, D120 and D121. Each is a closed top loop with vertices {g₁, g₂, H, g*}, with g* → tt̄ on the open line. The six cyclic orders are the three orderings × two charge orientations. This is the only remaining closed-top class without an independent integrated derivative.

The calculation is fully independent: there are no master integrals, no reduction and no native code. Its ingredients are:

- Dirac-representation γ matrices, helicity spinors and explicit SU(3) Gell-Mann colour arrays (8×8×3×3 per helicity).
- Born from all 8 graphs, including the triple-gluon graph. Ward identity ε₁→p₁ holds to 9e-14 / 5e-13.
- Feynman parameters for the four loop propagators, with the l-integration done analytically in D = 4−2ε.
  - The l^μl^ν → g^{μν}l²/D contraction is exact in D dimensions.
  - The (−2ε)-dimensional part is evaluated by anticommutation (γ_ε X γ_ε = −2ε γ₅Xγ₅ for 4-dimensional X).
  - Rational terms are therefore exact, with HV external states and Tr 1 = 4.
- The physical sheet M² − i0 is reached with the projective contour z = x − iλ x(∇Δ − x·∇Δ). Because Δ is quadratic, Im Δ = −λ Var(∇Δ) ≤ 0 exactly. The integration uses composite cosine-graded Gauss–Legendre in 3D.
- D = m ∂/∂M at M = m is taken analytically on the parametric integrand: numerator M, Δ^{−n−ε} and the rational pieces.
- External spinors and momenta, the unit Yukawa (vertex −i), unit g_s and μ are all held fixed.

Measure: amplitude = iℓ e^{εγ_E} μ^{2ε} ∫d^Dk/(iπ^{D/2}). This is equivalent to the light packets' S_ε = (4π)^ε e^{−εγ_E} per loop. The box is finite, so ε⁰ and ε¹ do not depend on the Γ(1−ε) versus e^{−γε} choice.

Projection: R = Σ_{hel,col} conj(B)·M / Σ|B|². This equals the README's 2⟨B|·⟩/2⟨B|B⟩, including one ℓ, at μ = m_t. My Σ|B|² is 2.7450736166469056e-3 (500 GeV) and 1.628668491867002e-4 (1 TeV), which equals native `born_spin_colour_sum` to 8e-16.

## Results

Values are frozen at 06:01:46Z. They come from the 8×32 configuration with λ₀ = 1, at μ = m_t.

| Event | Order | Central box R | D box R = m∂R/∂M |
|---|---|---|---|
| 500 GeV | ε⁰ | +1.5480254688e-3 − 3.1507891999e-3 i | +5.1765526e-4 − 2.73549535e-2 i |
| 500 GeV | ε¹ | +8.4842637059e-3 + 9.560918279e-4 i | +7.97921105e-2 − 7.11103076e-2 i |
| 500 GeV | ε² | +4.8693965528e-3 + 7.0988485277e-3 i | +2.24698698e-1 − 1.37747837e-2 i |
| 1 TeV | ε⁰ | −5.447203397610e-4 + 1.485628280436e-3 i | +4.815330798520e-3 − 9.010595131487e-3 i |
| 1 TeV | ε¹ | +4.522537434153e-3 + 1.0610743980091e-2 i | +1.5196844403697e-2 + 4.610164350880e-3 i |
| 1 TeV | ε² | −1.4872849200215e-2 − 2.512305678647e-3 i | −1.1323132496438e-2 − 7.18536801894e-4 i |

Numerical radii are the maximum over the quadrature and contour variants (8×24 λ=1, 8×32 λ=1, 8×24 λ=1.5) and the |analytic − reintegrated| difference:

- **500 GeV, central:** 6.5e-13, 4.9e-12, 1.9e-11 at ε⁰, ε¹, ε².
- **500 GeV, D:** 1.0e-9, 8.0e-9, 3.0e-8 at ε⁰, ε¹, ε².
- **1 TeV:** ≤ 2e-16 for the central values and ≤ 8e-15 for D.

The 500 GeV radius is limited by the g* leg sitting just above threshold (Q²/m² = 4.085) and is conservative.

For the mixed cross at the 500 GeV light-packet scale μ² = 1 GeV²:

- The box share of X_bare[1] = 2⟨L|H_box⟩[1] is **+2.71441079e-6 − 4.90613239e-6 i GeV⁻²**.
- At 1 TeV (μ = m_t) it is **−7.7376332e-9 − 1.5252578e-8 i GeV⁻²**.
- The box V₂ = [ε²]2⟨B|H_box⟩ is −1.8033237013e-6 − 9.345239596157e-4 i at 500 GeV (μ² = 1) and −4.844588175336e-6 − 8.183426201503e-7 i at 1 TeV, both in GeV⁻².

## Checks (all before the freeze)

- **Convergence and contour.** The old single-panel Gauss scan converged slowly (1e-3 at n = 64; kept as a record). The production composite rules agree as follows:
  - 500 GeV: 8×24 vs 8×32 vs λ = 1.5 agree to 2e-10 rel for the central ε⁰ and to 4e-8 rel for D.
  - 1 TeV: agreement to 4e-13 rel for both.
- **True mass-displaced reintegration** (fixed states, momenta, Yukawa and μ):
  - At 500 GeV, five-point stencils at h = 2.5e-4 and 5e-4 with Richardson agree with analytic D to 1.4e-10, 9.6e-10 and 3.4e-9 of max|D| at ε⁰, ε¹, ε².
  - The h = 4e-3 stencil moves 2M within 0.5% of the √Q² threshold. Its step change of 2e-3 shows the expected non-analyticity, so it was excluded.
  - At 1 TeV, stencils at h = 1e-3 and 4e-3 agree with analytic D to 2e-13.
- **Furry channels.** Colour-stripped kinematic factors of opposite charge orientations are exact negatives: |K + K_rev|/|K| ≤ 2.4e-10 for central and 7e-9 for D at 500 GeV, and ≤ 3e-14 / 7e-13 at 1 TeV. The difference control gives 2.0. Only f^{abc} survives.
- **Negative controls:**
  - The wrong sheet (+i0) changes the central ε⁰ by 180% / 188% and D by 200% / 176%.
  - Dropping the (−2ε)-dimensional rational part leaves ε⁰ exactly unchanged and changes ε¹ by 42% / 403% (central) and 7% / 35% (D).
  - Dropping the numerator mass derivative changes D by 22% / 30%.
- **Blinding caveat.** Before the freeze I read the README, which displays the native *all-class* derivative totals but no box-class value. A header glance at the MadLoop CSV showed closed-H finite sums but no box value. No box target was read before the freeze.
- **Scale transport.** Direct μ² = 1 GeV² integration vs (μ²)^ε transport agrees to 2e-14 / 4e-14.

## Comparison with targets (after the freeze)

| Event | Order | Central rel. diff vs native `box:central` (native err / |R|) | D rel. diff vs native `box:total` (native err / |R|) |
|---|---|---|---|
| 500 GeV | ε⁰ | 2.9e-13 (1.9e-10) | 7.4e-11 (8.0e-10) |
| 500 GeV | ε¹ | 9.1e-13 (1.3e-10) | 1.5e-10 (4.1e-10) |
| 500 GeV | ε² | 3.5e-12 (1.3e-8) | 2.7e-10 (1.2e-9) |
| 1 TeV | ε⁰ | 8.2e-13 (1.3e-6) | 9.6e-14 (5.9e-7) |
| 1 TeV | ε¹ | 6.2e-14 | 4.6e-14 |
| 1 TeV | ε² | 6.0e-14 | 4.4e-14 |

Every difference lies inside both the native quoted error and my radius. Native poles are at most 1e-20. The signed complex values agree in both parts, with no phase or sign freedom used.

- **MadLoop finite anchor** (an external code, another independent computation): closed-H finite minus the non-box classes from `independent_currents.py` (a separate Python computation, read-only). This agrees with my ε⁰ box to 1.6e-11 (500 GeV) and 3.5e-11 (1 TeV).
- **Positive-cross release `2e1eae1`.**
  - V₂,box agrees with the native box projection to 4e-14 / 6e-14.
  - |V₂,box|/|V₂| = 0.4023 (500 GeV, μ² = 1) and 0.6938 (1 TeV). The latter matches the review's 0.694; the review's 1.415 refers to μ = m_t at 500 GeV.
  - The UV cross shift c·ΔV₂ is ≤ 1.6e-19 GeV⁻², against a release δ of 1.5e-14.
  - The X_bare[1] box share uses L = W J_c, with W = ⟨B|L⟩/⟨B|J_c⟩ taken from the light packets (a shared native-derived source). The convention-free checks ⟨L_a|L_b⟩ = W̄_aW_b⟨J|J⟩ hold to 2e-15 at ε⁰ and ε¹. Native exports no per-class J_c projection, so this share has no native counterpart.
- **Provenance:**
  - **Shared with native:** event momenta (extracted, `fixture_events.json`), conventions from the READMEs, and the Born normalization checked against the README's 2⟨B|B⟩.
  - **Other independent computations:** MadLoop, and `independent_currents.py` for the non-box subtraction.
  - **Literature:** no class-level literature value exists. The authors' 1 TeV tensor value covers only the full packet.

## Effect on the finite gg n_h UV addition and the ε¹ mixed cross

The box enters through ℓδ¹D_h, with δ¹/ℓ = −C_F A(3−2ε)/(ε(1−2ε)). This normalization reproduces the README row 27.960 − 8.221i.

| Event, μ | Finite shift (mine − native) | Radius from my D | README modelled total |
|---|---|---|---|
| 500 GeV, m_t | 9.8e-9 + 5.9e-9 i | 5.9e-6 | 5.446e-5 |
| 500 GeV, 1 GeV | −1.5e-8 − 2.6e-9 i | 1.8e-5 | 5.5833e-5 |
| 1 TeV, m_t | 5e-13 − 4e-13 i | 5.6e-12 | 7.484e-5 |
| 1 TeV, 1 GeV | −3e-12 + 1.2e-11 i | 4.5e-11 | 5.5222e-4 |

The induced simple-pole shift is ≤ 1.3e-9. **No change to the finite UV addition or to the ε¹ mixed cross is warranted.** The independent box derivative closes the README gap ("An independent integrated box mass derivative remains open") at both events through ε², at the stated precision.

## Timings (wall; shared host at load 200–500 on 384 cores)

- Numerators: 3.6–3.8 s per event.
- One full central + D set at 8×24: 40–121 s; at 8×32: 942–945 s.
- Four-mass reintegration per step pair: 200–205 s. Controls: 157–167 s.
- J_c projection: 469–474 s.
- Stage-2 production per event: 412 s.
- Comparison: 1.7 s. Addendum: under 1 s.
- End to end: 04:47 → 06:02 UTC, including about 25 min lost to BLAS oversubscription before setting `OMP_NUM_THREADS=1`.

## Hashes (SHA-256)

- `FREEZE.json` `d134bf537328e71dedbd967589b9962b467f2a2dcc9acaaa150fc165811c818f`. It lists every source, output and fixture at the freeze, for example:
  - `src/boxes.py` `dded0c43…40a9`
  - `out/prod_archived_500gev.json` `b9283b27…f609`
  - `out/prod_authors_1tev.json` `43feee7d…717c`
  - `out/fdx_archived_500gev.json` `5f7950a5…2c97`
  - `fixture_events.json` `b28e252b…9136`
- `out_compare.json` `073e01419125fc3a08d01e205e3473caa08e345533798ea98db93840b15e304f`
- `out_addendum.json` `1943a9a17426bfb98e03ca5caa85752b3a3479e1c9a12e0705ac379a2d2f5dfd`
- `src/addendum.py` `b9b6fdf6…f7f`
- `replay.sh` `f49fbbb9…5b69`
- The full list is in `logs/post_freeze_hashes.txt`.

## Remaining gaps

- The 500 GeV D radius (1e-9 abs at ε⁰) is set conservatively by the 8×24 configuration. A 12×32 run was dropped for time under host load; the observed native agreement is 2e-12.
- There is no per-graph native comparison: native exports class sums only, and the mapping from D104… to my cyclic orders was not established.
- The X_bare[1] box share relies on W from the light packets and has no native per-class counterpart.
- CDR or evanescent overlaps are out of scope.

## Resume and replay (from the `pp_tth` root)

```sh
C=checks/native-campaign/maintenance-20261209/gg-heavy-six-boxes-independent-20261209T0500
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OUT=$(mktemp -d) $C/replay.sh   # full regeneration into a temp dir
python -B $C/src/compare.py $C      # verifies FREEZE.json hashes, then compares
python -B $C/src/addendum.py $C     # radii, UV-addition propagation, L ∝ J_c checks
```
