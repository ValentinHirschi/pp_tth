# q q̄ → t t̄ H: the eight light-bubble top-line graphs in full colour, with longitudinal pieces

This package gives the bare two-loop interference 2⟨B|M_G⟩ of the **eight directed native graphs D128, D130, D131, D132, D144, D151, D156 and D160** in full colour. In each graph a massless-quark bubble dresses a gluon with both ends on the open top line. Every graph is given with its g_{μν} part and its longitudinal k_μk_ν part. The values cover three events, two scales and two measures, from ε⁻³ to ε¹, with separate uncertainties for Re and Im. `verify.py` checks every number with the Python standard library only. `run.sh` regenerates them with numpy and mpmath.

These are **bare, gauge-dependent building blocks**. They are not a cross-section, not a gauge-invariant subset and not a full −C_A/2 channel, which also needs the three-gluon graphs. No counterterm of any kind is included. The published C_F T_F n_l class (`../qqbar-topline-nl.json`) keeps its own on-shell Z_m, Z₂ and MS-bar coupling counterterms. Those counterterms belong to that class only and must not be attached to the numbers here.

## Scope and overlap

| chain | native | spans | colour | published already | new here |
|---|---|---|---|---|---|
| SE_A, SE_B | D144, D156 | — | C_F T_F | g_{μν} part at 500/750 GeV, raw μ² = 1, to ε⁰ | longitudinal pieces, 1 TeV, μ = m_t, exp measure, ε¹ |
| VH_A, VH_B | D130, D128 | H | C_F T_F | same | same |
| Vg_A, Vg_B | D151, D160 | g\* | (C_F − C_A/2) T_F | C_F g_{μν} part and its −9/8 rescaling | longitudinal pieces, full colour, 1 TeV, μ = m_t, exp, ε¹ |
| BOX_A, BOX_B | D132, D131 | H and g\* | (C_F − C_A/2) T_F | same | same |

- **Directed IDs.** All eight IDs are already in the published C_F eight (`census.json`, overlap 8/8). This package adds **no new directed ID**. Never count these graphs as eight new IDs, and never add them on top of the published class. The published per-graph C_F fragments are a subset of the `CF_metric` entries here.
- **Five flavours.** In the five-flavour native inventory the 8 graphs have **40 copies**, one per light flavour d, u, s, c, b with a common weight. The values are per light flavour; multiply by n_l. `census.py` derives the chains, colours and copies from the frozen native records.
- **Colour.** Values include T_F = 1/2 and the Born colour sum 2.
  - On the four spanning graphs: C_F part 4/3, −C_A/2 part −3/2 (exactly −9/8 times the C_F part), full colour −1/6.
  - On the four side graphs: full colour = C_F part = 4/3.

## Longitudinal pieces

The dressed propagator is i c(D) T_F G(ε) [g_{μν}/(−k²)^{1+ε} + k_μk_ν/(−k²)^{2+ε}], with c = −2(D−2)/(D−1) and G = Γ(ε)Γ(1−ε)²/Γ(2−2ε). It is ξ-independent.

For each Born ordering X ∈ {A, B}, the Ward identity reduces the k…k strings to one pinched two-point integral Π_X:

- BOX_X^L = SE_X^L = +Π_X;
- Vg_X^L = VH_X^L = −Π_X.

The scaleless remainders vanish in dimensional regularisation. Π_X has a closed 2F1 form ("route 2").

- **Pairwise cancellation.** The pair sums cancel exactly: Vg_X^L + BOX_X^L = 0 in −C_A/2 and SE_X^L + VH_X^L = 0 in C_F. This cancellation is a property of the integrand algebra. It does not validate the individual integrals.
- **Individual pieces are independently tested.** Each piece is large, e.g. ±(7.16e-07 − 2.69e-08 i) GeV⁻² at 500 GeV, exp, μ = m_t, ε⁰. They are checked by integrating the unpinched graph numerators directly ("route 1"):
  - SE: closed form;
  - VH and Vg: deformed Feynman parameters on the ε circle;
  - BOX: at fixed ε = −0.12 and −0.06, where the unpinched box converges, with agreement better than 1e-3.
- **Consequences at ε⁻².** In Vg the metric and longitudinal ε⁻² parts cancel exactly. In VH the total ε⁻² is 3/4 of the metric part. Both are enforced.
- **Historical wording.** The −C_A/2 remainder paragraph of `../qqbar-topline-nl.md` previously said that the longitudinal part cancels only together with the three-gluon graphs. For these four graphs it cancels pairwise, and that sentence has been corrected. The three-gluon graphs are still needed for a gauge-invariant −C_A/2 sum. No published number changed.

## Conventions

- **Quantity.** Signed Re and Im of 2 Σ_{spins, colours} B\* M_G in GeV⁻², unaveraged, per light flavour, g_s = |y_t| = 1, HV scheme (four-dimensional external spinors and s-channel index), Feynman gauge.
- **Measures**, applied per loop:
  - **raw**: (μ²)^ε/(16π²) d^Dk/(iπ^{D/2});
  - **exp**: raw × e^{γ_E ε}, so e^{2γ_E ε} overall.
- **Scales.** μ² = 1 GeV² and μ = m_t of the event. Charts: `raw_mu2=1`, `raw_mu=mt`, `exp_mu2=1`, `exp_mu=mt`.
- **Events.**
  - `archived500` and `archived750`: archive_index 0 and 3 of `reduction/fixtures/point-table-campaign.json`, m_t = 173.3 GeV.
  - `authors1tev`: `../qqbar-bridge-partners/fixtures/authors1tev-point.json`, m_t = 175 GeV, m_H = 125 GeV.
- **Orders.** ε⁻³ … ε¹. ε⁻³ is analytically zero. The measured residue is listed with δ ≥ |value|. Its largest ratio to ε⁻² is 1.2e-14.
- **Format.** `results.json` → `results[event][chart][graph][component][order] = [Re, Im, δRe, δIm]`.
  - Components: `CF_metric`, `CF_long`, `CF_total`, `full_colour_{metric,long,total}`, and on the spanning four `mCA2_{metric,long,total}`.
  - The 12 groups: `mCA2_pair_{A,B}`, `mCA2_pair_long_{A,B}`, `mCA2_four`, `mCA2_four_metric`, `mCA2_four_long`, `CF_eight_metric`, `CF_eight_long`, `full_colour_eight`, and two negative controls (`NEG_wrong_colour_…`, `NEG_missing_Vg_A_long`), which must be non-zero.

### exp measure, μ = m_t, ε⁰ (GeV⁻²; δ for Re / Im)

| native | chain | full colour total | δ | C_F longitudinal piece |
|---|---|---|---|---|
| **500 GeV** | | | | |
| D144 | SE_A | +6.2825545305e-07 − 1.1271186114e-06 i | 1.7e-19 / 2.5e-20 | +7.1610564834e-07 − 2.6906205470e-08 i |
| D156 | SE_B | +6.1744206245e-07 − 8.7881829923e-07 i | 1.5e-19 / 2.2e-20 | +6.3564078881e-07 + 1.3298881757e-08 i |
| D130 | VH_A | −3.1318174341e-06 + 5.8027356881e-07 i | 5.6e-18 / 9.0e-19 | −7.1610564834e-07 + 2.6906205470e-08 i |
| D128 | VH_B | −2.7697263683e-06 + 3.8492700917e-07 i | 5.2e-18 / 8.3e-19 | −6.3564078881e-07 − 1.3298881757e-08 i |
| D151 | Vg_A | −2.8246615171e-07 − 6.6559649565e-08 i | 5.0e-19 / 3.4e-19 | −7.1610564834e-07 + 2.6906205470e-08 i |
| D160 | Vg_B | −2.2442645015e-07 − 6.1220588696e-08 i | 4.2e-19 / 3.0e-19 | −6.3564078881e-07 − 1.3298881757e-08 i |
| D132 | BOX_A | +3.7778370146e-06 − 1.6348895092e-06 i | 1.6e-16 / 2.2e-16 | +7.1610564834e-07 − 2.6906205470e-08 i |
| D131 | BOX_B | +3.2771016650e-06 − 1.2444498041e-06 i | 1.3e-16 / 1.2e-16 | +6.3564078881e-07 + 1.3298881757e-08 i |
| | full_colour_eight | +1.8921997909e-06 − 4.0478558842e-06 i | 3.0e-16 / 3.5e-16 | |
| **1 TeV** | | | | |
| D144 | SE_A | +1.1216079050e-08 + 2.4798837316e-08 i | 2.4e-20 / 9.9e-21 | +1.5485253225e-08 + 2.8353474793e-08 i |
| D156 | SE_B | +2.0702006283e-08 + 2.5290225017e-08 i | 1.9e-20 / 7.8e-21 | +2.2280878003e-08 + 2.8293197867e-08 i |
| D130 | VH_A | −6.4797815430e-08 − 1.6216716906e-08 i | 1.8e-19 / 6.5e-20 | −1.5485253225e-08 − 2.8353474793e-08 i |
| D128 | VH_B | −9.0717247012e-08 − 2.3961196338e-08 i | 2.6e-19 / 7.6e-20 | −2.2280878003e-08 − 2.8293197867e-08 i |
| D151 | Vg_A | −5.5510137815e-09 − 5.4170611299e-09 i | 1.0e-20 / 1.7e-20 | −1.5485253225e-08 − 2.8353474793e-08 i |
| D160 | Vg_B | −1.1623200222e-08 − 7.8521598325e-09 i | 1.8e-20 / 2.9e-20 | −2.2280878003e-08 − 2.8293197867e-08 i |
| D132 | BOX_A | +2.0894169588e-08 + 2.0469315769e-09 i | 6.5e-15 / 1.8e-15 | +1.5485253225e-08 + 2.8353474793e-08 i |
| D131 | BOX_B | +3.2300678194e-08 − 1.8929104792e-09 i | 1.5e-15 / 3.7e-14 | +2.2280878003e-08 + 2.8293197867e-08 i |
| | full_colour_eight | −8.7576343332e-08 − 3.2040507746e-09 i | 8.0e-15 / 3.9e-14 | |

All other cells are in `results.json`.

## Method and uncertainties

`compute.py` produces every graph as a colour-stripped Laurent series at μ² = 1 in the raw measure. The coefficients come from a discrete Cauchy circle with K = 24 and ρ = 0.07. The nearest singularity is at ε = 1/4, so the aliasing is about (0.28)^24 ≈ 5e-14 relative. `assemble.py` then applies the scale and the measure **analytically to the coefficients**:

- c′_n = Σ a_k c_{n−k}, with a_k = ℓ^k/k! and ℓ = 2 ln μ² (+ 2γ_E);
- δ′_n = Σ |a_k| δ_{n−k}.

Colour factors and group sums follow, with δ added linearly (no cancellation assumed).

| piece | central | quadrature test | contour test | extraction test |
|---|---|---|---|---|
| SE g_{μν} | closed 2F1 form, Beta × ₂F₁(σ, ν₀; ρ+σ; q²/m² + i0) per numerator monomial | quintic-clustered Gauss ladder n = 100…800 | rotated ray φ = 0.3 → 0.6 | circle K = 32, ρ = 0.05 |
| VH, Vg g_{μν} | deformed Feynman parameters, grid 384² | ladder 128², 192², 256², 384² | λ, φ = (1, 0.3) → (0.5, 0.6) | K = 32 at 256² |
| BOX g_{μν} | soft-subtracted Cheng–Wu, grid 80×80×448 + closed-form eikonal triangle | ladder 32×32×160 … 80×80×448 (5 grids) | λ, φ = (3, 0.3) → (2, 0.6) | K = 32 at 64×64×352 |
| longitudinal | route 2, closed 2F1 pinch | route 1, unpinched (BOX via its Vg partner) | — | K = 32 |

**How δ is built**, per order, separately for Re and Im:

- **metric:** δ = max(δ_quad, δ_contour) + δ_extraction.
- **δ_quad from the last three ladder steps:**
  - for d₁ = |a − b| and d₂ = |b − c|, δ_quad = d₂·max(1, r/(1 − r)) when r = d₂/d₁ < 0.8;
  - otherwise the step is flagged as not contracting and δ_quad = 4·max(d₁, d₂).
- **Flagged steps.** 103 of 252 metric ladder components are flagged. Almost all are at rounding level or in ε⁻⁴/ε⁻³. The largest resulting relative δ at ε⁻²…ε¹ is 1.4e-7, on a strongly cancelling component.
- **SE quadrature term:** δ_quad = |quintic n = 800 − closed form|.
- **longitudinal:** δ = δ_extraction + |route 1 − route 2|.

The tabulated δ measures variation between integration and extraction methods. Final binary64 colour multiplication and scale or measure conversion can add rounding beyond δ. At the authors’ 1 TeV event, the real longitudinal part of D144 has identical `CF_long` and `full_colour_long` entries. Applying the exact colour factor 4/3 to the stored binary64 input gives the following absolute differences from the published entries, in GeV⁻². For the exp measure the comparison includes the series multiplication by `exp(2γ_E ε)` at high precision.

| μ² = 1 GeV² | Arithmetic difference at ε⁰ | Listed δ at ε⁰ | Arithmetic difference at ε¹ | Listed δ at ε¹ |
|---|---:|---:|---:|---:|
| raw | 3.53e−23 | 0 | 1.41e−22 | 0 |
| exp | 7.44e−23 | 2.12e−23 | 3.27e−22 | 1.21e−23 |

The D144 and D130 longitudinal terms cancel pairwise. Across all three events, four scale and measure choices, and orders ε⁻² through ε¹, the corresponding final-arithmetic difference for the full-colour eight-graph sum reaches 0.0047 of its listed component δ.

**Contour Jacobian.** The Jacobian of the contour deformation is exact: Q is quadratic in each Feynman parameter, so central differences of the complex-step gradient with a finite step are exact. The historical h = 1e-6 finite-difference Jacobian carries a uniform ≈ 1e-11 relative bias, which grid refinement cannot see. It is kept as a stored variant (`t3_fd_jacobian_historical`) and as a self-test mutation.

**Largest δ over 3 events × 4 charts** (from `results.json → caps`, worst chart exp, μ = m_t at 1 TeV), as δ Re / δ Im in GeV⁻²:

| | ε⁻² | ε⁻¹ | ε⁰ | ε¹ |
|---|---|---|---|---|
| mCA2_four | 2.5e-20 / 9.0e-21 | 7.9e-16 / 3.7e-15 | 7.2e-14 / 3.5e-13 | 2.0e-12 / 9.4e-12 |
| CF_eight_metric | 3.8e-20 / 9.2e-21 | 7.1e-16 / 3.3e-15 | 6.4e-14 / 3.1e-13 | 1.8e-12 / 8.3e-12 |
| full_colour_eight | 2.1e-20 / 2.7e-21 | 8.8e-17 / 4.1e-16 | 8.0e-15 / 3.9e-14 | 2.3e-13 / 1.0e-12 |
| any longitudinal piece | 2.7e-22 / 1.1e-22 | 4.5e-21 / 3.3e-21 | 1.1e-19 / 7.2e-20 | 3.5e-18 / 3.7e-18 |
| any SE g_{μν} piece | 5.4e-22 / 4.8e-23 | 9.1e-21 / 1.1e-21 | 1.5e-19 / 2.2e-20 | 1.9e-18 / 5.9e-19 |

The 1 TeV boxes dominate the group budgets.

### What is calibrated, what is tested, what is independent

- **Independent anchor.** The published C_F g_{μν} fragments come from two codes, R and P, that differ from this one in kinematics, Clifford algebra, sectors and quadrature. They cover all eight graphs at 500 and 750 GeV, raw μ² = 1, ε⁻²…ε⁰. Here |ours − R| ≤ δ_ours + δ_public for every one of 96 real components, with largest ratio 0.79.
  - Triangles now agree to ≤ 1.6e-13 relative and self energies to ≤ 2.8e-14. Boxes agree to ≤ 1.4e-7, limited by the R/P spread of the published boxes.
  - This comparison is what exposed the finite-difference Jacobian bias.
  - Nothing is fitted to the public values.
- **Internally tested, with no independent anchor:**
  - the 1 TeV event;
  - ε¹;
  - μ = m_t and the exp measure (exact transports of tested coefficients);
  - the longitudinal pieces (closed form, cross-checked by route 1).
- **Shared ingredients.** Both routes for the g_{μν} part share the HV scheme and the D-dimensional Dirac engine (`dirac.py`). The independence lies in the integration methods, not in the scheme.
- **Other checks in `checks`:**
  - an explicit SU(3) colour algebra;
  - a 4×4 integrand-level Ward identity at random momenta;
  - closed forms against direct quadrature (pinched two-point, eikonal triangle, self energy);
  - the sheet of q² + i0;
  - Im F ≤ 0 at every point of all 102 deformed integrals.

## Verifying and replaying

```
python3 -B verify.py              # standard library: manifest, census, re-derivation of every number, all checks
python3 -B verify.py --self-test  # 17 adverse mutations, each must be detected
python3 -B verify.py --replay OUT # numpy + mpmath: recompute 4 jobs (all 750 GeV non-box pieces, two coarse boxes, checks) into OUT and compare with raw.json
PY=python3 bash run.sh OUT && python3 -B assemble.py OUT --outdir OUT2   # full regeneration
```

`verify.py` re-derives every released number from `raw.json` with its own transport, colour and error-propagation code. It then checks:

- completeness: 3 × 4 charts, 8 graphs, 12 groups, ε⁻³…ε¹;
- the census against a fresh census;
- exact −9/8 and full-colour factors;
- measure and scale inversion;
- the longitudinal identities and route agreement;
- ε⁻³/ε⁻² ≤ 1e-9;
- convergence of the self energies to the closed form;
- causal contours;
- the published C_F overlap;
- the caps;
- the manifest, with duplicate keys rejected;
- the absence of host paths or account telemetry.

The self-test mutations are:

- the historical z = a², n = 400 self energy;
- a coarse box grid as central;
- circle aliasing;
- the finite-difference Jacobian;
- the anti-causal sheet for D156;
- a +9/8 colour;
- an exp chart without e^{2γ_E ε};
- a dropped D151 longitudinal piece;
- a missing graph, a missing group, an understated group δ and an understated cap;
- a missing five-flavour copy;
- a modified, duplicated or incomplete manifest;
- a host path in the README.

**Cost.** The full regeneration is 48 single-threaded jobs, about 1530 CPU s in total, with peak memory 314 MB per job. On a heavily loaded shared host it took 14 min wall with two workers. About 90 % of the time is in the five box grids and their contour and circle variants: the 80×80×448 grid takes about 80 s per box and event. The base job takes about 35 s per event (self energies, triangles, longitudinal pieces) and the checks about 8 s per event. `verify.py` and `--self-test` each take about 1 s and `--replay` about 70 s (bit-identical to `raw.json` on the reference host). Requirements: Python ≥ 3.10; numpy and mpmath only for `compute.py` and `--replay`.

## Files

`compute.py` (jobs), `integ.py` (integrators, closed forms, ε circle), `dirac.py` (D-dimensional Dirac reduction), `graphs.py` (directed top-line strings), `longit.py` (Ward-identity route and its integrand check), `common.py` (events, Born, closing matrices, colour, input pins), `census.py`/`census.json`, `assemble.py`, `raw.json` (every Laurent table of every grid, contour and circle; no timings), `results.json`, `verify.py`, `run.sh`, `manifest.json`.
