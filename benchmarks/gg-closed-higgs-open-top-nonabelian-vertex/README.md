# Closed-Higgs open-top non-Abelian vertex graphs in gluon fusion (32 graphs, bare, n_h^1 n_l^0)

> **Re-pin note (10 December 2026).** On 10 December 2026 a branch-cut defect in the numerical massive bubble of the shared [`sectors.py`](../gg-factorized-top-current/README.md) was corrected. The 33 diagrams of [gg-single-heavy-open-current](../gg-single-heavy-open-current/CORRECTIONS.md) were regenerated and the 61-route union of [gg-single-heavy-gluon-ghost](../gg-single-heavy-gluon-ghost/README.md) was rebuilt, so that package's `results.json` has new bytes (sha256 `928a3630…` → `258b9198…`). This package pins that file, and [gg-closed-higgs-four-gluon-contacts](../gg-closed-higgs-four-gluon-contacts/README.md) `results.json`, which was re-pinned for the same reason (`0a35a5f7…` → `7d8d149a…`). This re-pin propagates the branch-cut correction: the two new hashes replace the old ones in `verify.py`, and `results.json` was rebuilt with `python3 -B verify.py --write`. The only change in `results.json` is the two embedded 12-character pin strings `0a35a5f72e78` → `7d8d149ae952` and `928a36300eec` → `258b91985e2c`. **The verifier changed only in its pinned hashes.** **No published value of this package moved** (largest shift: zero). The independent [V2/V3 check](../gg-closed-higgs-open-top-nonabelian-vertex-v2v3-check/README.md) reviewed the bytes of this `results.json` at commit 66a4f6b; it now verifies that the current file equals those bytes once the two pin strings are substituted back.

Some two-loop graphs of $gg\to t\bar tH$ attach the Higgs to a closed top loop and dress the **open** top line with a one-loop **non-Abelian vertex**: a three-gluon vertex (V1, V2, V3) or a four-gluon contact (V4) inside the second loop. This package publishes the 32 directed routes of this class ("Class C" of the 92 open-top second loops), per graph, per subfamily, per vertex type and summed, spin summed and per helicity, ε⁻²…ε⁺¹, with a component-wise error model. The bare Born interference of all 32 (raw, μ = mₜ, ε⁰) is

- archived 500 GeV event: **2Re = −4.0352737907e−6 ± 5.7e−13 GeV⁻²**, 2Im = −5.0598565574e−7 ± 8.4e−14 GeV⁻²;
- authors’ 1 TeV event: **2Re = −3.9862953579e−8 ± 1.9e−16 GeV⁻²**, 2Im = 3.6053480807e−8 ± 4.8e−17 GeV⁻²,

(conservative component-wise uncertainties; the archived values use the refined near-threshold box rule, see [Box refinement](#box-refinement-archived-event))

with the opposite-beam polarization reference.

This is a **gauge- and polarization-reference-dependent bare building block**. It is released separately from the [18 four-gluon contact bubbles](../gg-closed-higgs-four-gluon-contacts/README.md), the [18 gauge/ghost triangle vertices](../gg-single-heavy-closed-higgs-triangle-vertex/README.md), the [52 vacuum-polarization insertions](../gg-single-heavy-closed-higgs-vp/README.md), the [open-top self-energies (A8)](../gg-closed-higgs-open-top-self-energy/README.md) and the [61 open-Higgs routes](../gg-single-heavy-gluon-ghost/README.md). **No renormalised, gauge-invariant or larger subtotal is released**: nothing here may be added to the 180, the 92, the 52, the 18 + 18, the 61 or the 778, and no physical sum exists at this level.

[Results](results.json) · [Tables](TABLES.md) · [Old vs new](OLD_VS_NEW.md) · [Graph × helicity](graph_helicities.json.gz) · [Verifier](verify.py) · [Data model and error model](classc.py) · [Census](census_classC.py) · [Feynman-rule anchors](feynman_anchor.py) · [Mutations](mutations.json) · [Fixture builder](provenance/build_fixtures.py) · [Release-run scripts](provenance/release_runs/)

An independent 50-digit check of the 16 V2 and V3 routes at both events is published separately in [`../gg-closed-higgs-open-top-nonabelian-vertex-v2v3-check`](../gg-closed-higgs-open-top-nonabelian-vertex-v2v3-check/README.md). It is a check only: it changes no value, uncertainty or coverage statement here.

## Observable and conventions

- **Observable.** The bare two-loop Born interference $2\langle B|M^{(2)}\rangle$ in GeV⁻², summed over SU(3) colour, either summed over the 16 four-dimensional external helicities or per helicity; no initial-state averages. `2Re`/`2Im` are twice the real/imaginary part of the complex signed value. Orders ε⁻²…ε⁺¹ (ε⁻⁴, ε⁻³ vanish identically).
- **Scheme.** Strict ’t Hooft–Veltman (four-dimensional external states, D = 4 − 2ε inside the loops), Feynman gauge, $g_s = g_{Htt} = 1$, one top flavour per unit $n_h$, $n_l = 0$. Bare: no counterterms, no IR subtraction, no one-loop square.
- **Measure.** raw: $(i/16\pi^2)\,\mu^{2\epsilon}\,d^Dk/(i\pi^{D/2})$ per loop; exp: raw × $e^{2\gamma_E\epsilon}$ (two loops). Scales μ = mₜ and μ² = 1 GeV². The μ² = 1 values are the **exact transport** $M(\mu^2{=}1) = e^{2\epsilon\ln(1/m_t^2)}M(\mu{=}m_t)$ in 50-digit decimal arithmetic; the producer's independent μ² = 1 runs agree with it to the rounding allowance (gate `transport:`).
- **States.** Gluons with $\varepsilon^0 = 0$ and the opposite beam as reference vector; in the CM frame of the public points (beams along ±z) this is the lab-transverse gauge of the [six-box release](../renormalization/gg-heavy-six-boxes-check/README.md). Top spinors and helicity labels as in the producer (`----`, `---+`, … = h1 h2 h_t h_tbar with bit order 3 2 1 0).
- **Events.** The archived 500 GeV point (mₜ = 173.3 GeV, m_H = 125 GeV) and the authors' 1 TeV point from `../gg-single-heavy-gluon-ghost/fixtures/points.json` (pinned).

## Graphs

[`census_classC.py`](census_classC.py) re-selects the 32 from the pinned public census with the public VP selector and reproduces the producer's census exactly (IDs, names, vertex kinds, closed externals, direct flags, ten subfamilies). The 92 open-top second loops partition as A8 / B28 / **C32** / D 8+8+8.

| vertex | closed top loop carries | subfamily | graphs (native names; directed IDs in `results.json → census`) |
|---|---|---|---|
| V1 (ggg, open line emits two gluons) | H + g1 + g2 | V1_Box | D3334 D3335 D3342 D3343 D3350 D3351 |
| | H | V1_TriangleS | D1248 D1250 |
| | H + g1 | V1_TriangleR1 | D1511 D1513 |
| | H + g2 | V1_TriangleR2 | D1428 D1430 |
| V2 (ggg, beam gluon on the open line) | H + g1 | V2_TriangleR1 | D3099 D3109 D3134 D3142 |
| | H + g2 | V2_TriangleR2 | D2835 D2845 D2870 D2878 |
| V3 (ggg, direct) | H + g1 | V3_TriangleR1 | D3403 D3417 D3441 D3444 |
| | H + g2 | V3_TriangleR2 | D3387 D3422 D3464 D3468 |
| V4 (gggg contact triangle) | H + g1 | V4_TriangleR1 | D3698 D3700 |
| | H + g2 | V4_TriangleR2 | D3663 D3665 |

Counts V1/V2/V3/V4 = 12/8/8/4. Every route has AutG = 1, closed-top fermion-loop sign −1, no ghost. The verifier checks that the 32 are disjoint from A8/B28/D24, the 52 VP insertions, the 18 gauge/ghost triangles, the 18 four-gluon contact bubbles, the released 33/28/61, the open-H 61 and the 778 non-factorised routes, and lie inside the 92 and the 180. **The four V4 contact triangles are not the 18 four-gluon contact bubbles**: a V4 graph has a three-propagator second loop through a four-gluon vertex on the open top line; the bubbles have a two-propagator gluon loop. The ID overlap is zero.

## Construction

Each graph factorises into a closed one-loop top current (the *parent*, with the Higgs and zero, one or two external gluons) and a one-loop open-line vertex:
$$M_g = \frac{i}{(16\pi^2)^2}\sum_s c_s\sum_\sigma J_s^\sigma(\epsilon)\,F_\sigma(\epsilon),\qquad \kappa = f^{cba}T^bT^c/T^a = -\tfrac{3}{2}i,$$
with weight (−1)/AutG. The vertex series starts at ε⁻² (V2: IR), ε⁻¹ (V1, V3: UV) or ε⁰ (V4); the parents are finite and start at ε⁰. Hence a product order ε^n needs the parent through ε^{n − o_min}: **for ε⁺¹, V2 needs the parent through ε³, V1 and V3 through ε², V4 through ε¹** (gate `orders:`; dropping that parent order changes the ε⁺¹ product by 8–82 %: V1 16 %, V2 8 %, V3 82 %, V4 32 % at 500 GeV). The factorised cells $C(o,k)$ (vertex order o, parent order k) are exported by a warm replay of the frozen producer and close on the per-helicity series to ≤ 4e−37 GeV⁻².

## Results

`results.json → values[event][mt|mu1][raw|exp][set][spin_summed | helicity][order][2Re|2Im]` with columns `value, u_conservative, u_signed, u_quadrature_graphwise, u_quadrature_signed, u_rounding, u_cons/|component|, u_cons/Σ_g|component|, structural_zero` and a per-source split for spin-summed sets. Sets: `all32`, `V1…V4`, the ten subfamilies and each graph; helicities for `all32` and `V1…V4` (the ten subfamilies and the 32 graphs per helicity are in `graph_helicities.json.gz`, columns value, u_cons, u_signed, zero). [TABLES.md](TABLES.md) prints every spin-summed set and the all32 helicities.

### All 32

| event | μ | measure | ε | 2Re | u (cons.) | u (signed) | 2Im | u (cons.) | u (signed) |
|---|---|---|---|---|---|---|---|---|---|
| 500 GeV | mₜ | raw | -2 | -2.9160456155e-07 | 2.634e-21 | 2.634e-21 | 0 (exact) | 0 | 0 |
| 500 GeV | mₜ | raw | -1 | 2.7195543373e-06 | 7.128e-14 | 6.709e-14 | -6.4049812342e-08 | 1.414e-14 | 1.414e-14 |
| 500 GeV | mₜ | raw | 0 | -4.0352737907e-06 | 5.725e-13 | 5.426e-13 | -5.0598565574e-07 | 8.436e-14 | 8.436e-14 |
| 500 GeV | mₜ | raw | 1 | 6.4888669199e-06 | 2.741e-12 | 2.635e-12 | -4.8712756209e-07 | 3.690e-13 | 1.521e-13 |
| 500 GeV | mₜ | exp | -2 | -2.9160456155e-07 | 2.634e-21 | 2.634e-21 | 0 (exact) | 0 | 0 |
| 500 GeV | mₜ | exp | -1 | 2.3829168956e-06 | 7.128e-14 | 6.709e-14 | -6.4049812342e-08 | 1.414e-14 | 1.414e-14 |
| 500 GeV | mₜ | exp | 0 | -1.0900474654e-06 | 6.548e-13 | 6.201e-13 | -5.7992676577e-07 | 1.007e-13 | 1.007e-13 |
| 500 GeV | mₜ | exp | 1 | 3.5678379245e-06 | 3.450e-12 | 3.306e-12 | -1.1139332225e-06 | 3.928e-13 | 2.589e-13 |
| 500 GeV | 1 GeV | raw | -2 | -2.9160456155e-07 | 2.634e-21 | 2.634e-21 | 0 (exact) | 0 | 0 |
| 500 GeV | 1 GeV | raw | -1 | 8.7324686199e-06 | 7.128e-14 | 6.709e-14 | -6.4049812342e-08 | 1.414e-14 | 1.414e-14 |
| 500 GeV | 1 GeV | raw | 0 | -1.2210618468e-04 | 8.973e-13 | 8.408e-13 | 8.1472767394e-07 | 2.073e-13 | 2.073e-13 |
| 500 GeV | 1 GeV | raw | 1 | 1.0939616289e-03 | 6.089e-12 | 5.709e-12 | -3.6702727109e-06 | 1.419e-12 | 1.419e-12 |
| 500 GeV | 1 GeV | exp | -2 | -2.9160456155e-07 | 2.634e-21 | 2.634e-21 | 0 (exact) | 0 | 0 |
| 500 GeV | 1 GeV | exp | -1 | 8.3958311782e-06 | 7.128e-14 | 6.709e-14 | -6.4049812342e-08 | 1.414e-14 | 1.414e-14 |
| 500 GeV | 1 GeV | exp | 0 | -1.1221946173e-04 | 8.150e-13 | 7.633e-13 | 7.4078656390e-07 | 1.910e-13 | 1.910e-13 |
| 500 GeV | 1 GeV | exp | 1 | 9.5874258179e-04 | 5.101e-12 | 4.783e-12 | -2.7724055258e-06 | 1.190e-12 | 1.190e-12 |
| 1 TeV | mₜ | raw | -2 | 2.4630122602e-08 | 5.781e-22 | 5.781e-22 | 0 (exact) | 0 | 0 |
| 1 TeV | mₜ | raw | -1 | 4.7292548929e-08 | 3.306e-17 | 1.305e-17 | 3.4451862664e-08 | 5.869e-18 | 3.036e-18 |
| 1 TeV | mₜ | raw | 0 | -3.9862953579e-08 | 1.925e-16 | 7.303e-17 | 3.6053480807e-08 | 4.773e-17 | 2.493e-17 |
| 1 TeV | mₜ | raw | 1 | 3.5559200907e-07 | 7.568e-16 | 3.150e-16 | 1.6521083350e-07 | 3.108e-16 | 5.790e-17 |
| 1 TeV | mₜ | exp | -2 | 2.4630122602e-08 | 5.781e-22 | 5.781e-22 | 0 (exact) | 0 | 0 |
| 1 TeV | mₜ | exp | -1 | 7.5726334118e-08 | 3.306e-17 | 1.305e-17 | 3.4451862664e-08 | 5.870e-18 | 3.037e-18 |
| 1 TeV | mₜ | exp | 0 | 3.1145472794e-08 | 2.306e-16 | 8.809e-17 | 7.5825790436e-08 | 5.403e-17 | 2.844e-17 |
| 1 TeV | mₜ | exp | 1 | 3.4740230610e-07 | 1.001e-15 | 4.080e-16 | 2.2978930144e-07 | 3.695e-16 | 8.871e-17 |
| 1 TeV | 1 GeV | raw | -2 | 2.4630122602e-08 | 5.781e-22 | 5.781e-22 | 0 (exact) | 0 | 0 |
| 1 TeV | 1 GeV | raw | -1 | -4.6154469808e-07 | 3.307e-17 | 1.306e-17 | 3.4451862664e-08 | 5.881e-18 | 3.048e-18 |
| 1 TeV | 1 GeV | raw | 0 | 4.2391844256e-06 | 4.914e-16 | 1.967e-16 | -6.7569250744e-07 | 8.866e-17 | 3.798e-17 |
| 1 TeV | 1 GeV | raw | 1 | -2.4923946912e-05 | 3.849e-15 | 1.593e-15 | 6.7724081798e-06 | 6.837e-16 | 1.928e-16 |
| 1 TeV | 1 GeV | exp | -2 | 2.4630122602e-08 | 5.781e-22 | 5.781e-22 | 0 (exact) | 0 | 0 |
| 1 TeV | 1 GeV | exp | -1 | -4.3311091289e-07 | 3.307e-17 | 1.306e-17 | 3.4451862664e-08 | 5.880e-18 | 3.048e-18 |
| 1 TeV | 1 GeV | exp | 0 | 3.7227751923e-06 | 4.533e-16 | 1.816e-16 | -6.3592019781e-07 | 8.205e-17 | 3.446e-17 |
| 1 TeV | 1 GeV | exp | 1 | -2.0331336934e-05 | 3.304e-15 | 1.374e-15 | 6.0153247800e-06 | 5.851e-16 | 1.510e-16 |

### Vertex types and subfamilies (raw, μ = mₜ, ε⁰, conservative u)

| set | 500 GeV 2Re | u | 500 GeV 2Im | u | 1 TeV 2Re | u | 1 TeV 2Im | u |
|---|---|---|---|---|---|---|---|---|
| V1 | 2.6827260322e-07 | 5.725e-13 | -5.7625756959e-07 | 8.436e-14 | 3.1441855507e-07 | 1.925e-16 | -2.8889980231e-07 | 4.772e-17 |
| V2 | -1.9109092063e-06 | 1.596e-20 | 0 (Z3) | 0 | 3.9045199614e-08 | 5.446e-21 | 0 (Z3) | 0 |
| V3 | -2.3423320543e-06 | 2.238e-20 | 0 (Z3) | 0 | -2.1159841248e-07 | 5.534e-21 | 0 (Z3) | 0 |
| V4 | -5.0305133364e-08 | 1.733e-21 | 7.0271913850e-08 | 1.733e-21 | -1.8172829579e-07 | 3.574e-21 | 3.2495328312e-07 | 3.574e-21 |
| V1_Box | 9.4137113563e-07 | 5.725e-13 | -8.0424436465e-07 | 8.436e-14 | 5.1765724594e-08 | 1.904e-16 | 1.2182722074e-07 | 4.381e-17 |
| V1_TriangleS | -1.0911671325e-06 | 1.607e-20 | 7.3493497943e-07 | 2.572e-20 | -5.2574209482e-08 | 2.115e-18 | -1.6189626925e-08 | 3.907e-18 |
| V1_TriangleR1 | 1.6170245894e-07 | 2.543e-21 | -2.0800358666e-07 | 2.543e-21 | 3.6553619504e-08 | 1.903e-21 | -5.7635914485e-08 | 1.898e-21 |
| V1_TriangleR2 | 2.5636614113e-07 | 3.260e-21 | -2.9894459771e-07 | 3.260e-21 | 2.7867342046e-07 | 5.575e-21 | -3.3690148164e-07 | 5.578e-21 |
| V2_TriangleR1 | -8.5332620708e-07 | 6.061e-21 | 0 (Z3) | 0 | -6.6865929226e-08 | 1.312e-21 | 0 (Z3) | 0 |
| V2_TriangleR2 | -1.0575829992e-06 | 9.902e-21 | 0 (Z3) | 0 | 1.0591112884e-07 | 4.134e-21 | 0 (Z3) | 0 |
| V3_TriangleR1 | -7.8572407966e-07 | 6.347e-21 | 0 (Z3) | 0 | -4.3504682763e-09 | 9.059e-22 | 0 (Z3) | 0 |
| V3_TriangleR2 | -1.5566079747e-06 | 1.603e-20 | 0 (Z3) | 0 | -2.0724794420e-07 | 4.628e-21 | 0 (Z3) | 0 |
| V4_TriangleR1 | -6.1104840890e-09 | 6.915e-22 | -2.9747911160e-09 | 6.915e-22 | 5.9732031060e-09 | 8.356e-22 | 1.4247512205e-09 | 8.358e-22 |
| V4_TriangleR2 | -4.4194649275e-08 | 1.042e-21 | 7.3246704966e-08 | 1.042e-21 | -1.8770149889e-07 | 2.738e-21 | 3.2352853190e-07 | 2.738e-21 |

Signs at a glance: V4 is small at 500 GeV but **not** negligible at 1 TeV, where the all32 ε⁰ 2Re is a strong cancellation (flipping V4 would move it by −911.8 % of the signed value, see below).

### Structural zeros (enumerated; proved before masking)

| rule | cells | why | basis |
|---|---|---|---|
| Z1 | ε⁻² of V1, V3, V4 | vertex starts at ε⁻¹/ε⁰, parents at ε⁰: no cell with o + k = −2 | every basis |
| Z2 | ε⁻¹ of V4 | contact vertex starts at ε⁰ | every basis |
| Z3 | 2Im of **spin-summed** V2 and V3 (and of every spin-summed set made only of them, e.g. all32 at ε⁻²) | parents (H+g triangles below threshold) and vertices are Euclidean; the spin sum is a real trace | **spin sum only** |
| Z4 | all components of D1248, D1250 for the 8 helicities with h1 ≠ h2 | with the opposite-beam reference only ε₁·ε₂ survives in the H-only triangle, and it vanishes for h1 ≠ h2 | **opposite-beam reference only** (nonzero with `ref_top`) |

Each masked cell is checked to be zero in exactly the basis and aggregation where it is masked (|unmasked| ≤ 1e−24 Σ|cells| or ≤ 1e−30 GeV⁻² when the cells themselves vanish). Spin-summed imaginary zeros are **not** helicity zeros: 896 (per event) helicity cells of V2/V3 carry an O(1) relative imaginary part. Regression: D2835 (V2), 1 TeV, raw, helicity `----`, ε⁻² has Im = +1.02015798e−10 (undoubled) and is not masked.

## Uncertainties

Every cell (event, scale, measure, order, component 2Re/2Im, set, spin sum or helicity) carries absolute GeV⁻² uncertainties built from **signed** per-graph × per-helicity variations at μ = mₜ (raw):

| source | variation | where it matters |
|---|---|---|
| `vertex` | fine − coarse vertex-moment levels (signed export of the replay) | all graphs; small |
| `vertex_method` | replay with the V3 moments replaced by an **independent method** (mpmath 2-D tanh-sinh) − nominal | V3 only (exactly 0 elsewhere) |
| `real_atoms` | production (n = 40) − variation (n = 56) for the real (mp) closed-top atoms | all graphs with real atoms |
| `complex_atoms` | production (m, m4) = (48, 64) − variation (36, 48) for the deformed closed-top atoms; **for the six archived box graphs: m4 = 96 − m4 = 64** | dominates every V1 set |
| rounding | ρ Σ_{o+k=n}\|C(o,k)\| per graph × helicity × order, ρ = 5e−15, transported without cancellation | calibrated: the producer's direct μ² = 1 runs differ from the exact transport by ≤ 2.25e−15 Σ\|C\| (gate `transport:`) |

Each signed variation is **projected through the exact scale and measure series** (μ² = 1, exp) before any component is taken. Two combinations are published per cell:

- `u_conservative` = Σ_sources Σ_graphs |component of (transported Δ summed over the selected helicities)| + rounding — **non-cancelling over graphs**; this is the quoted uncertainty.
- `u_signed` = Σ_sources |component of (transported Δ summed over graphs and helicities)| + rounding — the shared-input estimate (all graphs of a set use the same variation run: one atom cache, one moment file per event); ≤ `u_conservative` in every cell (gate).

The per-source parts, the quadrature total (`u_quadrature_graphwise`/`_signed`) and the rounding part are listed separately, per order, for 2Re and 2Im, together with `u/|component|` and `u/Σ_g|component|` (block ratio). **An absent source is not an unknown one**: a source that does not touch a graph contributes exactly 0 (e.g. `vertex_method` outside V3, `complex_atoms` for graphs without deformed atoms). Structural zeros carry value 0 and u = 0. Helicity cells use the same construction restricted to one helicity; all 16 are published for `all32` and `V1…V4` (here) and for the subfamilies and graphs (`graph_helicities.json.gz`); at μ = mₜ raw ε⁰ the all32 helicity 2Re ratios u/|v| lie in [5.0e−8, 5.8e−7] (500 GeV) and [3.0e−10, 1.1e−8] (1 TeV).

What this model is and is not:

- It is a **variation-based** estimate (two quadrature levels, two methods for V3, a two-level box refinement), plus a calibrated rounding term. It is **not** a rigorous bound. Its conservatism is tested, not certified: the producer's own m4 64-vs-48 box variation covers the actual 64 → 96 change for every box graph × order × component (largest ratio 0.24), the old-to-new value changes all lie inside the old u, and every graph × order × component agrees with the independent review within u_release + u_reviewer or is resolved (below).
- At 500 GeV the conservative u of V1 is the full size of the last box refinement step (64 → 96), e.g. 5.7e−13 at all32 ε⁰ 2Re (1.4e−7 relative). The external six-box anchor shows that the refined box parents are correct to ≤ 1.8e−9 at ε⁰…ε² (next section), so this u is conservative by a large factor; we keep it because only two refinement levels exist.
- The blind comparison with the independent review is used as a **calibration** of these estimates, not as an error certification.

### Box refinement (archived event)

The six V1_Box graphs at 500 GeV sit just above the tt̄ threshold of their closed box. The frozen production box rule (m4 = 64) left a 1.25e−7 relative error in the box parents, visible against the [public six-box release](../renormalization/gg-heavy-six-boxes-check/README.md) and the review. The release re-evaluates **only** the 128 deformed box atoms with the producer's own evaluator at m4 = 96 (same rule otherwise; m4 = 64 re-evaluated first reproduces production; the other 26 graphs are bit-identical). Like-for-like comparison of the six box parents with the six-box anchor — spin summed, opposite-beam reference, 2·Born·R, μ = mₜ, **single-loop exp measure (raw × e^{γ_E ε} for one loop)** — relative complex difference:

| anchor (six-box native) | ε⁰ | ε¹ | ε² |
|---|---|---|---|
| frozen production (m4 = 64) | 1.2499e−7 | 3.5931e−7 | **1.2476e−6** (misses the 1e−6 gate) |
| release (m4 = 96) | **1.60e−10** | **4.87e−10** | **1.79e−9** |
| 1 TeV production (unchanged) | 3.4e−12 | 1.2e−12 | 3.5e−12 |

Caveats: against the review's full-digit copy of the six-box values the frozen numbers are 1.2498889345e−7, 3.5930709834e−7, 1.2475763378e−6 — the coordinator's readback, reproduced by a gate; the public six-box `results.json` carries 12 digits, which limits the 1 TeV comparison to ~1e−12. The review's archived field `rel_prod_vs_h6` at ε¹, ε² (0.24, 0.55) compared **raw with exp** measures and is not a precision statement. MadLoop's ε⁰ box class agrees to 1.9e−10 after the refinement. Effect on the product (archived, μ = mₜ, raw, before → after): all32 ε⁰ 2Re −4.0352732481e−6 → −4.0352737907e−6 (change −5.43e−13 = +1.34e−5 % of the signed value, −1.34e−5 % of its magnitude), ε⁺¹ 2Re 6.4888695549e−6 → 6.4888669199e−6 (−2.63e−12). Every change lies inside the old uncertainty (old all32 ε⁰ u = 1.96e−11). Frozen values are kept in `fixtures/producer/` and listed in `OLD_VS_NEW.md`.

### Old versus new ([OLD_VS_NEW.md](OLD_VS_NEW.md))

The producer's summary stated "≤ 1e−15 relative". The review counted **0 of 832** nonzero subset cells meeting it; this is reproduced exactly: of 1344 subset cells (21 subsets × 4 point-scales × 2 measures × 4 orders × 2 components), 364 are exact zeros and 148 are noise |v| ≤ 1e−25 GeV⁻² (both skipped, the review's criterion), and none of the remaining 832 has u_total/|v| ≤ 1e−15, because the old rounding term was a floor 1e−14 × max|value| (minimum ratio exactly 1e−14). The old prose confused absolute GeV⁻² sizes with relative ones. This release makes **no** "1e−15 relative" claim: 0 of its 544 nonzero aggregate cells reach it; per-cell ratios are published instead. New versus old u (all32, μ = mₜ, raw): ε⁻² 2Re 2.4e−19 → 2.6e−21; ε⁰ 2Re 1.96e−11 → 5.7e−13 at 500 GeV (box refinement) and 2.2e−16 → 1.9e−16 at 1 TeV (7.3e−17 signed).

## Validation

`verify.py` runs 341 gates (all pass) from the fixtures and pinned public files only:

- **Provenance.** Every fixture's SHA-256 (gzip, mtime 0); producer files equal the producer milestone's evidence hashes and MANIFEST; review files equal the review milestone's pins; the producer milestone is `a7cc9f93…bd2cda1`, the review `d1c5649c…cfac1bd68`, and the review reviewed exactly that producer milestone. Interpreter and checkout-root strings in six bundled files are redacted to `<PYTHON_ENV>`/`<PP_TTH_ROOT>` (original and redacted hashes recorded). No private path in any fixture or source (gate).
- **Census** (above) and **Feynman rules**: κ = f^{cba}T^bT^c/T^a = −3i/2 exactly (Gell-Mann matrices), C_A Casimir; the tree gg → gg Ward identity with the engine's ggg/gggg/propagator rules holds to 5e−15 and fails at O(10) with the four-gluon contact sign flipped (23.1), its colour–Lorentz pairing permuted (14.5) or an AutG = 2 halving (7.7) — the **V4 relative sign** is pinned by this Ward identity (and independently by the review's own Ward control).
- **Producer internal checks** (61 gates, both events and scales): UV pole of V1/V3 = 3iγ^σ (≤ 3e−26), on-shell transversality, closed-gluon Ward identity per graph, exact-D Clifford traces at D = 5, 6, 7, reversed (+i0) vertex contour = complex conjugate and rejected by the −i0 PV identities, vertex PV identities ≤ 4e−24, orientation partners equal, ε⁻³ = 0.
- **Replays.** Warm replays of the frozen producer `run_c.py` reproduce production per graph × helicity × measure bit for bit; the only spin-summed differences (67 and 334 entries) are structural-zero noise ≤ 5e−35 GeV⁻². The factorised cells close on the stored series to 4e−37.
- **Transport and measure.** exp = e^{2γ_E ε} × raw per graph × helicity (≤ 1.2e−16 Σ|C|); μ² = 1 exact transport vs the producer's **direct** μ² = 1 runs ≤ 2.25e−15 Σ|C| (ρ = 5e−15).
- **Required parent orders** (from the cells): V1 vertex series starts at ε⁻¹ and uses parents through ε², V2 at ε⁻² through ε³, V3 at ε⁻¹ through ε², V4 at ε⁰ through ε¹; dropping the highest needed parent order changes the ε⁺¹ product by 16 % / 8 % / 82 % / 32 % (500 GeV).
- **External anchors.** Six-box (box parents ε⁰…ε², like for like, ≤ 1.8e−9, above). MadLoop closed-Higgs one-loop classes at ε⁰: Box 1.9e−10, TriangleS 8.6e−14, TriangleR1/R2 5.9e−11/2.4e−11, ComptonR1/R2 4.8e−11/6.9e−11 (500 GeV); ≤ 6.7e−11 at 1 TeV. Map: Box = six V1-box parents, TriangleS = D1248 + D1250, TriangleR1 (closed H+g1) = D1511 + D1513, TriangleR2 (H+g2) = D1428 + D1430, ComptonR1/R2 = the four H+g1/H+g2 V2 parents; the V3 parents are the same functions as the V2 parents and the V4 graphs reuse the V2 closed sides.
- **Causal sheet.** The wrong-sheet (+i0) closed parents (complex-conjugated deformed atoms) are rejected by the review comparison, the box anchor and MadLoop (mutation below).
- **Reference dependence.** With the top-momentum polarisation reference the all32 ε⁰ changes by 0.58 % (500 GeV) and 95 % (1 TeV); the producer's and the review's `ref_top` values agree (block-relative 1.2e−7 at 500 GeV, dominated by the unrefined box in that variation run; 6.5e−8 at 1 TeV). The V1_TriangleS h1 ≠ h2 zeros exist only at the opposite-beam reference.
- **D-dimensional numerator.** With N0 at D = 4 only, nothing through ε⁰ changes (the D-dependence of N0 enters at O(ε)) and all32 ε⁺¹ 2Re moves by −2.28e−9. With the (2D − 2) coefficient of the Γ(ε)γ^σ I0 term also at D = 4 (the review's TEST 5), all32 ε⁰ 2Re at 500 GeV moves by **+1.3672e−6 = −33.88 % of the signed value (+33.88 % of its magnitude)**; the review's "+33.6 %" is the complex-magnitude ratio 0.3363. The per-vertex-type shifts reproduce the review's to ≤ 1e−6.
- **Percent convention.** Percent changes are quoted with the **signed** nominal value as denominator (a positive shift of a negative value is a negative percentage), with the magnitude-denominator percentage next to it. V4 sign flip: archived all32 ε⁰ 2Re +1.006103e−7 = **−2.49327 %** signed (+2.49327 % of |value|); 1 TeV **−911.7653 %** signed.

## Independent review

The independent review (milestone `d1c5649c…`) found PASS for poles, finite signs and values, and positive orders (with anchor scope documented), and FAIL for the error prose/model and portability. Its required fixes and their dispositions, each with an executable gate or mutation:

| review finding | disposition |
|---|---|
| "≤ 1e−15 relative" is false for 832/832 nonzero subset cells | reproduced exactly (0/832, denominators and skipped cells above); the claim is withdrawn; per-cell absolute and relative u published (`old-vs-new:` gates) |
| exact structural zeros carried nonzero error bars | four enumerated rules Z1–Z4, each proved numerically in its basis and aggregation before masking, value 0 and u = 0 (`zeros:`, `masking:`); the spin-summed Im zero is **not** applied per helicity (regression D2835, mutation) |
| unsigned complex/per-graph transport overestimates | signed per-graph × helicity variations transported through the exact series **before** taking components; both `u_signed` and `u_conservative` published (`error-model:` identity gate, mutation) |
| no helicity-level uncertainty model | all 16 helicities with u for all32, V1…V4, subfamilies and graphs |
| keep strict non-gauge-invariant Class-C-only scope | scope statement, census disjointness gates, no 180/92/physical sum |
| archived box ε² misses 1e−6 against six-box | focused m4 = 96 box refinement: 1.25e−6 → 1.8e−9 (like for like); frozen values kept |
| blind V2 ε⁰ carried a Gauss–Legendre endpoint error (replaced after unblinding by tanh-sinh) | the refined V2 per-graph ε⁰ and by-vertex values are used; blind V2 ε⁺¹ per graph is not compared (documented); the replacement happened **after** unblinding |
| portability (private paths, unpinned inputs) | all inputs pinned and bundled, redactions recorded, private-path gates |

**Blind comparison as calibration.** Every graph × order (ε⁻²…ε⁺¹) × component at μ = mₜ raw (240 cells per event) is compared with u_release + u_reviewer, where u_reviewer = 2 × |N120 − N96| (the reviewer's own refinement step) + 1e−15 |value|. 500 GeV: all 240 covered (largest ratio 0.71). 1 TeV: 228 covered; 12 V3 cells (D3387/D3422, D3403/D3417, D3441/D3444 at ε⁰, ε⁺¹, 2Re) differ by 1.7e−12…1.9e−10 relative with negligible reviewer self-variation. A **third, method-independent evaluation** of all V3 vertex moments (mpmath 2-D tanh-sinh; agreement with the producer ≤ 5.6e−13) replayed through the producer moves these graphs by only 5.7e−23…5.8e−21 GeV⁻², far below the gaps: the gaps are on the reviewer's side. A gap is attributed to the reviewer only if it is ≥ 10× the method shift **and** ≤ 1e−9 relative (so a swapped or halved graph is still rejected). Where the release differs from the reviewer by more than u_release, the reviewer's N96 → N120 sequence moves toward the release (gate). V1_TriangleS: the reviewer's spread is included via the same factor-2 rule. By vertex type (refined review values, all orders incl. ε⁺¹): ≤ 1.8e−9 (V1, the reviewer's analytic box vs the refined box) and ≤ 1e−9 (V2–V4). All32 × 16 helicities at the poles agree to 6.2e−11 (500 GeV) / 9.3e−10 (1 TeV).

**ε⁺¹ promotion.** ε⁺¹ is released with the same error model as the lower orders (`results.json → eps1_promotion`, 85 supporting gates). Reach of the evidence: the **external** anchors reach ε⁺¹ only for V1_Box (six-box parents through ε²) and, for the V3 vertices, the third moment method; MadLoop reaches parent ε⁰ only (product V2 ε⁻², V1/V3 ε⁻¹, V4 ε⁰); the review's own integration reaches all 32 graphs through ε⁺¹ (V2 per graph only through its refined aggregate).

## Negative controls (mutations)

`python -B verify.py --mutations` applies each corruption and requires that some gate which passes unmutated fails (`mutations.json`):

| mutation | gates failing (that pass unmutated) | example |
|---|---|---|
| V4 contact sign flipped | 4 | `reviewer:archived every cell NOT covered by u_release + u_reviewer is resolved by the third evaluation (uncove` |
| AutG = 2 on D3387 (graph halved) | 6 | `reviewer:archived every cell NOT covered by u_release + u_reviewer is resolved by the third evaluation (uncove` |
| native IDs D3387 <-> D3403 swapped (values) | 2 | `reviewer:archived every cell NOT covered by u_release + u_reviewer is resolved by the third evaluation (uncove` |
| tensor/helicity basis: h1 <-> h2 permuted in the V1 box graphs | 2 | `reviewer:archived all32 x 16 helicities, eps^-2 and eps^-1, release vs blind (rel to \|complex value\|)` |
| D = 4 open-vertex numerator N0 only (archived) | 6 | `reviewer:archived every cell NOT covered by u_release + u_reviewer is resolved by the third evaluation (uncove` |
| D = 4 open vertex: N0 and the (2D-2) Gamma(eps) I0 term (archived; review TEST 5) | 6 | `reviewer:archived every cell NOT covered by u_release + u_reviewer is resolved by the third evaluation (uncove` |
| wrong causal sheet (+i0) for the closed parents (archived) | 4 | `reviewer:archived every cell NOT covered by u_release + u_reviewer is resolved by the third evaluation (uncove` |
| missing positive-order parent input eps^3 (V2) | 2 | `reviewer-by-vertex:archived V2 all orders eps^-2..+1, both components vs refined review (rel to \|complex value` |
| missing positive-order parent input eps^2 (V1, V2, V3) | 10 | `reviewer:archived every cell NOT covered by u_release + u_reviewer is resolved by the third evaluation (uncove` |
| uncertainty: magnitudes taken before the scale/measure transport | 1 | `error-model:signed complex-atom source = \|component of the transported class-sum difference of the two runs\| (` |
| exact-zero misuse: spin-summed Im zero applied per helicity | 1 | `masking:every masked cell (1152) is a proved zero in its basis and aggregation (\|unmasked\| / max(1e-24 sum\|cel` |
| uncertainty: rounding allowance RHO / 100 | 8 | `transport:archived direct mu^2 = 1 run vs exact transport, per graph x helicity / sum\|cells\| (<= RHO)` |
| wrong scale: mu^2 = 1 transport with ln(1/m_t) instead of ln(1/m_t^2) | 4 | `transport:archived direct mu^2 = 1 run vs exact transport, per graph x helicity / sum\|cells\| (<= RHO)` |
| census: AutG 2 recorded for D3387 | 1 | `census:every route AutG 1, closed-top loop sign -1, no ghost` |


## Reproduce

```
python -B verify.py              # every gate + byte-for-byte rebuild of results.json, TABLES.md, OLD_VS_NEW.md, graph_helicities.json.gz
python -B verify.py --mutations  # additionally: every mutation must be rejected
python -B verify.py --write      # maintainer: rewrite the generated files
```

Standard library only (Python ≥ 3.10), output only: no engine, network or private path. The release runs themselves were produced with the scripts in [`provenance/release_runs/`](provenance/release_runs/) from a checkout that holds the frozen producer campaign (its scripts are bundled byte-for-byte under `fixtures/producer/scripts/`); see [Provenance](#provenance-and-fixtures).

## Costs

Single-threaded wall seconds (`results.json → costs`; one worker = one core):

- **Producer, literal** (frozen campaign): cold runs 2447 s (500 GeV, μ = mₜ; 2247 s of it closed-top atoms), 940 s (500 GeV, μ² = 1), 2443 s and 1678 s (1 TeV); total cold 7508 s; warm variation runs (n56, ref_top, cplx) 2020 s. Vertex-moment integrals were not timed by the producer.
- **Optional atom construction for this release:** box atoms at m4 = 64 (replay check) 1018 s / 1.6 GiB, at m4 = 96 2982 s / 5.9 GiB; V3 third moments 401 s + 501 s.
- **Release replays** (warm, cached atoms): 229–328 s each (nominal ×2, box 64/96, D = 4 ×2, wrong sheet, V3 swap ×2). One V3 third-moment job and the first m4 = 96 replay were killed by a session teardown and rerun (≈ 500 s of repeated work); for about 5 minutes three single-threaded workers overlapped instead of two.
- **Clean replay of this package:** `python -B verify.py` ≈ 10 s, `--mutations` ≈ 1 min, standard library only.
- **Fresh point:** one cold producer run per point (~2450 s, dominated by the atoms) plus the vertex moments; μ² = 1 and exp follow exactly. Near a threshold, budget a box refinement (here +2982 s).

## Provenance and fixtures

`fixtures/` holds byte-pinned gzip copies (`pins.json`: sha256 of the content, size, and for redacted files the original sha256 and the replacement) of: the frozen producer campaign files (scripts, production and variation runs, integrals, summary, census, checks, MANIFEST, README), the producer milestone and the coordinator readback; the independent review's scripts, blind predictions, post-unblind audit, parent anchors, inventory, MANIFEST and milestone; and the release runs (nominal replays, box m4 = 64/96 replays and box atoms, D = 4 and wrong-sheet mutation replays, V3 third-moment evaluations and swap replays). Public inputs are pinned by sha256 in `verify.py` (census selection, Class-A census and colour, native fixtures, gluon-ghost points, MadLoop class oracle, six-box results, four-gluon contact results). [`provenance/build_fixtures.py`](provenance/build_fixtures.py) rebuilds `fixtures/` from a checkout holding the campaign; [`provenance/release_runs/`](provenance/release_runs/) holds the exact scripts of the release runs (`replay_factorised.py` executes the hash-checked producer `run_c.py` with declared textual insertions that export the factorised cells; options `--vertex-numerator-d4`/`--vertex-all-d4` are the declared D = 4 mutations; `refine_box_atoms.py` recomputes only the deformed box atoms with the producer's evaluator; `conj_cache.py` builds the wrong-sheet cache; `v3_moments_check.py` is the third moment method). Producer and review files were read only. The companion Class-D package is [gg-closed-higgs-open-top-boxes](../gg-closed-higgs-open-top-boxes/README.md).

## Limitations

- Bare, gauge- and reference-dependent class; not a physical or renormalised quantity, and no larger subtotal may be formed from it.
- Two events only; a new point needs a cold producer run.
- The uncertainties are variation based (plus a calibrated rounding term), not rigorous bounds. At 500 GeV the V1 uncertainty is the size of the last box refinement step (conservative by a large factor according to the six-box anchor).
- External anchors reach ε⁺¹ only for V1_Box (six-box) and the V3 vertex moments (third method); V2 per-graph ε⁺¹ rests on the producer and the review's refined V2 aggregate.
- The 1 TeV comparison with the public six-box file is limited by its 12 printed digits (~1e−12).
