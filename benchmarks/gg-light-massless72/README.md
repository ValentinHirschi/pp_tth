# g g → t t̄ H at two loops, n_l¹: 72 graphs with one closed light-quark loop and massless single-scale integrals

These are the **first amplitude values** for these 72 two-loop graphs of g g → t t̄ H. Each graph has exactly one closed light-quark loop (n_l¹, per light flavour), a tree-level top line, and loop integrals that are massless and depend on the single scale s. The values are bare interferences with the tree, 2⟨B|M_G⟩, given per graph at the archived 500 GeV event, ε⁻⁴…ε¹, in 8 charts.

**This is a gauge-dependent and polarisation-reference-dependent subset of one channel.** It is not a channel total, not gauge invariant, and must never be added into one. See [Read this first](#read-this-first).

The graphs fall into four classes:

| class | graphs | gg sides | what the two-loop g g → g* part is |
|---|---:|---:|---|
| planar vertex | 54 | 27 | two-loop corrections to the g g g* vertex with a closed light-quark loop, planar colour |
| s-channel self-energy | 10 | 5 | the tree g g g* vertex followed by the two-loop light-quark gluon self-energy on g* |
| q-only vertex | 2 | 1 | the four-gluon vertex joining both beams to a light-quark triangle that emits g* |
| nonplanar vertex | 6 | 3 | crossed attachments to a light-quark box; colour factor exactly zero in SU(3) |

The full per-graph values are in [`fixtures/values.json.gz`](fixtures/values.json.gz). [`verify.py`](verify.py) rebuilds every one of them from the shipped form-factor reduction, the closed-form masters and the public event, with the Python standard library only, and runs the checks and negative controls listed below. Its record is [`results.json`](results.json).

## Read this first

1. **Gauge and reference dependence.** The 72 are a Feynman-gauge subset of the gg n_l¹ two-loop amplitude. Every value, and every sum of values, depends on the gauge and on the gluon polarisation reference vector.
   - Swapping the reference from "beam" to "top" moves individual planar and self-energy graphs by up to 12 % of their largest coefficient (control `swap_polarisation_reference`), and the all-72 ε⁰ bookkeeping sum by 1.7 %.
   - No sub-selection is physical. No sum in this package is a physical number.
2. **Bare, and added to nothing.** No counterterms, LSZ factors or IR subtraction. The 72 are not added to the public gg n_l¹ graphs or to anything else, and no channel total is formed.
3. **No channel-level pole check.** The public light-quark poles exist only for a whole channel; the 72 are a gauge- and reference-dependent subset, so their poles cannot be checked against them. That check is a condition of a later combined gg n_l¹ release, not of this one.
4. **Ward closure is internal to this package.** The two gauge-cancellation checks used here close without anything else:
   - **C4a** (longitudinal self-energy) closes over the five private self-energy gg sides **together with the public graph D0064**;
   - **C4b** (vertex Ward identity) closes on the 27 planar gg sides alone.
5. **One kinematic point.** Only the archived 500 GeV event. The 1 TeV event was not done.
6. **Orders.** The interference is given for ε⁻⁴…ε¹. Orders above ε¹ of the interference, and form-factor orders above ε², are not provided.
7. **The uncertainty `δ` is not conservative.** See [Uncertainty](#uncertainty). Quote instead the agreement with an independent reproduction: **≤ 4 × 10⁻¹⁵ relative** (1.5 × 10⁻¹³ for the two q-only graphs with the top reference).
8. **Masters: no per-master literature or Mellin–Barnes value.** The 97 distinct masters are 3 distinct Gamma-function-type series. The independent reviewer re-derived them in closed form and checked them numerically (Feynman-parameter integration and the literature planar two-loop ladder). See [Masters](#how-the-values-are-obtained-grouped-by-the-three-master-series).
9. **"First amplitude values", not "new graphs".** The graph ids appear elsewhere, without amplitude values. See [Cross-references](#cross-references).
10. **Changes after seeing results.** The producer redefined some checks after seeing results. They are listed, with the review's judgement, in [Checks changed after seeing results](#checks-changed-after-seeing-results).

## Observable and conventions

The conventions are exactly those of the independent review ([`review/REVIEW.md`](review/REVIEW.md)):

- **Observable.** 2⟨B|M_G⟩ = 2 Σ B* M_G, summed over the 16 helicity configurations and the SU(3) colours (not averaged), per light flavour (n_l = 1). Bare (no renormalisation), unit couplings g_s = g_Htt = 1, T_F = 1/2, the factor (16π²)⁻² included. Unit GeV⁻². Two components: 2Re and 2Im.
- **Scheme and gauge.** HV, D = 4 − 2ε, Tr 1 = 4. Feynman gauge. Peskin–Schroeder Feynman rules (closed fermion loop −1, symmetry factor 1/AutG).
- **Measure.** Per loop (i/16π²)(μ²)^ε d^Dk/(iπ^{D/2}): the **raw** measure. **exp** = e^{2γ_E ε} × raw.
- **Event.** The archived public 500 GeV point: s = 250000 GeV², m_t = 173.3 GeV, m_H = 125 GeV (momenta in [`fixtures/event.json`](fixtures/event.json), checked against the public archived event). Scales μ = m_t (μ² = 30032.89 GeV²) and μ² = 1 GeV². Physical sheet (−s − i0)^{−2ε}.
- **Polarisation reference.** **beam** = opposite beam (the centre-of-mass transverse vectors of the public `eps_in`, the public convention); **top** = e → e − (e·p₃)/(p·p₃) p, with p₃ the top momentum.
- **Charts.** `<reference>|<scale>|<measure>`: {beam, top} × {mu=mt, mu2=1} × {raw, exp} = 8 charts.
- **Born.** Σ|B|² = 2.74507361664690550505 × 10⁻³ GeV⁻² (summed, not averaged), equal to the public value to 7.3 × 10⁻¹⁶ and identical for both references to 1.3 × 10⁻¹⁸.
- **Form factors.** Each graph = (two-loop g g → g* part, the "gg side") × (tree g* → t t̄ H top line). The gg side is a rank-3 tensor
  X^{μνρ,abc} = Σ_{c∈{f,d}} COL_c Σ_P F_{c,P} T_P^{μνρ}, with colour COL_f = f^{abc}, COL_d = d^{abc}, and tensor structures P ∈ {A1, A2, B1, C2, E211, E212} plus the four longitudinal ones E111, E112, E221, E222 used by C4a.
  The interference is Σ_col B* M = −(1/s) Σ_c ⟨B|COL_c J_k⟩ X_c. Each form factor is
  F = e^{2πiε} Σ_ν [R_re,ν(D) + i R_im,ν(D)] E_ν(ε),
  with exact rational functions R(D) from the reduction and E_ν the Euclidean master at −s = 1.
- **Twins.** Every gg side occurs twice, with the Higgs next to t ("H next to t") or next to t̄ ("H next to tbar"); the two graphs of a twin pair share their form factors and differ in the top line.
- **Uncertainty column `δ`.** The producer's internal estimate (see [Uncertainty](#uncertainty)).

## The 72 graphs

All 72 have the same outer structure: the two incoming gluons p₁, p₂ enter a two-loop g g → g* subgraph that contains the closed light-quark loop; the off-shell gluon g* (q = p₁ + p₂, q² = s) attaches to the tree top line, which emits the Higgs from the top or the antitop.

```
   p1 ~~~~\                          /—— t
           >==[ two-loop gg -> g* ]~~~~~*
   p2 ~~~~/      (light-quark loop)  g*  \—— H  (on t or on tbar)
                                          \—— tbar
```

Below, `~` is a gluon, `o` a light-quark loop, `ggg` a three-gluon vertex, `gggg` the four-gluon vertex. "Quark loop with n vertices" counts the gluon attachments of the closed light-quark loop. The H-next-to-tbar twin of each listed gg side follows from the census in [`fixtures/census.json`](fixtures/census.json).

### Planar vertex: 54 graphs, 27 gg sides

1. **Light bubble inside a one-loop gluon triangle** (D0069, D0070, D0071; twins D0073–D0075). A gluon triangle with corners p₁, p₂, g* (three ggg vertices); the light-quark bubble sits on one side: between the p₁ and p₂ corners (D0069), between g* and p₁ (D0070), or between g* and p₂ (D0071). Five denominators.
   ```
          p1 ~~ggg~~(o)~~ggg~~ p2        (D0069: bubble on the p1-p2 side)
                 \         /
                  ~~~ggg~~~
                      ~ g*
   ```
2. **Light-quark triangle as a vertex inside a gluon loop** (D0124, D0125, D0128, D0129, D0132, D0133; twins D0126, D0127, D0130, D0131, D0134, D0135). The quark loop has three attachments: two internal gluons and one external leg.
   - D0124/D0125: g* on the quark triangle; p₁ and p₂ at two ggg vertices joined by a gluon.
   - D0128/D0129: p₂ on the quark triangle; p₁ at one ggg vertex, g* at the other.
   - D0132/D0133: as D0128/D0129 with p₁ ↔ p₂.
   Each pair is the two orientations of the quark loop (a Furry pair). Six denominators.
3. **Light-quark box with two of its gluons fusing at a ggg vertex** (D0373, D0375, D0379, D0381, D0385, D0386; twins D0376, D0378, D0382, D0384, D0388, D0389). The quark loop has four attachments: two external legs and two internal gluons that meet the third external leg at a three-gluon vertex, at adjacent corners of the box.
   - D0373/D0375: g* and p₂ on the box, the two gluons fuse into p₁.
   - D0379/D0381: g* and p₁ on the box, the two gluons fuse into p₂.
   - D0385/D0386: p₁ and p₂ on the box, the two gluons fuse into g*.
   Six denominators.
4. **Light-quark triangle with an internal gluon exchange** (D0906–D0909, D0911–D0914, D0916–D0919; twins D0920–D0923, D0925–D0928, D0930–D0933). The quark loop has five attachments: p₁, p₂, g* and both ends of one internal gluon, at different planar positions on the quark loop (quark self-energy insertions and vertex-type exchanges). Five or six denominators.
   ```
          p1 ~~~o———o~~~ p2
                 \ ~ /            internal gluon across the quark triangle
                  \ /
                   o~~~ g*
   ```

### s-channel self-energy: 10 graphs, 5 gg sides

The tree ggg vertex (p₁, p₂, g*) followed by a two-loop gluon self-energy with one closed light-quark loop on the s-channel gluon:

- **D0120, D0121** (twins D0122, D0123): light-quark triangle, two of whose gluons meet at a three-gluon vertex: on the tree-vertex side for D0120 (g* leaves the quark triangle directly), on the g* side for D0121. Five denominators.
- **D0365, D0366** (twins D0369, D0370): the one-loop light-quark bubble with a one-loop quark self-energy on one of its two quark lines. Four denominators.
- **D0367** (twin D0371): the light-quark bubble with a gluon exchanged across it (the "kite"). Five denominators.

```
   p1 ~~\                                 ________
         ggg ~~~~ [ two-loop Π_ab(q) ] ~~~ g*    D0365/6: quark bubble with a quark self-energy
   p2 ~~/                                         D0367: kite
```

The public graph D0064 (light bubble inside a one-loop gluon self-energy) is the sixth self-energy gg side needed to close C4a. It is not one of the 72.

### q-only vertex: 2 graphs, 1 gg side

**D0837** (twin D0838): the four-gluon vertex joins p₁, p₂ and two internal gluons, which attach to a light-quark triangle that emits g*. Five denominators. All its integrals depend only on q = p₁ + p₂.

- **Beam reference: exact zero.** With the opposite-beam reference e₁·p₂ = e₂·p₁ = 0, only the g_⊥^{μν} p_a^ρ structures (A1, A2) can contribute, and the q-only gg side has F_A1 = F_A2 = 0 identically (exact reduction coefficients). The four beam charts of D0837 and D0838 are therefore published as exact zeros. The producer's binary64 numbers there (3.7 × 10⁻²³ … 1.5 × 10⁻²¹ GeV⁻²) were rounding noise; the reviewer's exact-arithmetic numbers were about 10⁻⁶⁸.
- **Top reference: non-zero.** ε⁰, raw, μ = m_t, 2Re: −1.3509346987 × 10⁻⁹ (D0837) and −1.3827639022 × 10⁻⁹ GeV⁻² (D0838). This matches the behaviour of the public q-only graphs D0311/D0313.

### Nonplanar vertex: 6 graphs, exact colour zeros

**D0374, D0377, D0380, D0383, D0387, D0390.** Light-quark box with two internal gluons fusing at a three-gluon vertex, attached at **opposite** corners of the box (crossed). The colour factor is f^{axy} Tr(T^x T^b T^y T^c) (up to relabelling), which vanishes identically in SU(N): `verify.py` shows it with exact rational SU(N) trace algebra for N = 2…8. All their values are exact zeros. They have no form factors.

### Not in the 72

- The four scaleless graphs D0839–D0842 vanish identically in dimensional regularisation.
- The 42 other n_l¹ gg graphs with a tree top line are public.
- No graph of the 72 contains a ghost.

## Values: ε⁻³…ε¹ (beam, μ = m_t, raw)

2Re by order and 2Im at ε⁰, in GeV⁻². No graph has an ε⁻⁴ term. The planar class starts at ε⁻³, the self-energy and q-only classes at ε⁻². `δ` is the producer's internal ε⁰ estimate (not conservative; see [Uncertainty](#uncertainty)). Exact zeros are written `0`. The verifier checks that this table equals [`fixtures/values.json.gz`](fixtures/values.json.gz) (check `readme_table`). The other seven charts, all of 2Im and the ε⁻⁴ entries are in the fixture.

<!-- table:eps0 -->
| graph | class | 2Re ε⁻³ | 2Re ε⁻² | 2Re ε⁻¹ | 2Re ε⁰ | 2Re ε¹ | 2Im ε⁰ | δ(ε⁰) | gg side |
|---|---|---:|---:|---:|---:|---:|---:|---:|---|
| D0069 | planar | 1.1217658238e-08 | 2.0700262223e-08 | -1.7146280920e-07 | -2.4533438875e-07 | -9.5125259801e-08 | -1.4981843011e-07 | 2.95e-22 | D0069 |
| D0070 | planar | 1.9230271265e-08 | 3.9761239389e-08 | -3.8719024896e-07 | -5.4462040040e-07 | 1.1268522381e-06 | -8.4276378609e-07 | 1.08e-21 | D0070 |
| D0071 | planar | 1.9230271265e-08 | 3.8079042255e-08 | -3.8492980106e-07 | -5.2004080733e-07 | 1.0968946476e-06 | -8.2856097303e-07 | 1.05e-21 | D0071 |
| D0073 | planar | 1.0410609902e-08 | 1.9210993088e-08 | -1.5912701043e-07 | -2.2768393926e-07 | -8.8281524596e-08 | -1.3903982444e-07 | 2.74e-22 | D0069 |
| D0074 | planar | 1.7846759832e-08 | 3.5278953841e-08 | -3.5715492202e-07 | -4.8174257086e-07 | 1.0169015160e-06 | -7.6843969653e-07 | 9.79e-22 | D0070 |
| D0075 | planar | 1.7846759832e-08 | 3.6961150974e-08 | -3.5941536993e-07 | -5.0632216393e-07 | 1.0468591065e-06 | -7.8264250960e-07 | 1.0e-21 | D0071 |
| D0120 | SE | 0 | 2.1366968072e-09 | -3.2533559833e-08 | -6.8630393617e-08 | 5.9539762241e-07 | -2.0441438513e-07 | 2.44e-22 | D0120 |
| D0121 | SE | 0 | 2.1366968072e-09 | -3.2533559833e-08 | -6.8630393617e-08 | 5.9539762241e-07 | -2.0441438513e-07 | 2.44e-22 | D0121 |
| D0122 | SE | 0 | 1.9829733147e-09 | -3.0192950523e-08 | -6.3692817185e-08 | 5.5256206351e-07 | -1.8970790310e-07 | 2.26e-22 | D0120 |
| D0123 | SE | 0 | 1.9829733147e-09 | -3.0192950523e-08 | -6.3692817185e-08 | 5.5256206351e-07 | -1.8970790310e-07 | 2.26e-22 | D0121 |
| D0124 | planar | -1.5628477717e-08 | 7.4407224600e-09 | 3.3504249996e-07 | -3.0369064667e-07 | -9.7249650032e-07 | 8.1291836851e-07 | 4.7e-21 | D0124 |
| D0125 | planar | -2.2832064812e-08 | 1.0870352220e-08 | 4.8947262890e-07 | -4.4366986043e-07 | -1.4207463789e-06 | 1.1876143802e-06 | 4.7e-21 | D0125 |
| D0126 | planar | -1.4356756708e-08 | 6.8352557439e-09 | 3.0777941048e-07 | -2.7897872124e-07 | -8.9336248267e-07 | 7.4676954793e-07 | 4.36e-21 | D0124 |
| D0127 | planar | -2.1336762957e-08 | 1.0158438604e-08 | 4.5741642479e-07 | -4.1461333967e-07 | -1.3276998361e-06 | 1.1098359576e-06 | 4.36e-21 | D0125 |
| D0128 | planar | -1.1416032406e-08 | -1.9694703709e-08 | 1.9546482447e-07 | 2.0727510811e-07 | -2.3743778129e-07 | 2.8422528817e-07 | 1.38e-21 | D0128 |
| D0129 | planar | -7.8142388587e-09 | -1.3749938082e-08 | 1.3390071177e-07 | 1.4557622490e-07 | -1.6402828968e-07 | 1.9521511255e-07 | 1.38e-21 | D0129 |
| D0130 | planar | -1.0668381479e-08 | -1.9480832120e-08 | 1.8308617854e-07 | 2.0848947515e-07 | -2.2789947427e-07 | 2.6826628600e-07 | 1.31e-21 | D0128 |
| D0131 | planar | -7.1783783538e-09 | -1.2845461545e-08 | 1.2308914149e-07 | 1.3667709999e-07 | -1.5187881946e-07 | 1.7985912433e-07 | 1.31e-21 | D0129 |
| D0132 | planar | -7.8142388587e-09 | -1.3973414323e-08 | 1.3398848585e-07 | 1.4864790797e-07 | -1.6527693742e-07 | 1.9576661335e-07 | 1.41e-21 | D0132 |
| D0133 | planar | -1.1416032406e-08 | -2.0807089898e-08 | 1.9590173299e-07 | 2.2256486687e-07 | -2.4365311087e-07 | 2.8697046534e-07 | 1.41e-21 | D0133 |
| D0134 | planar | -7.1783783538e-09 | -1.2621985303e-08 | 1.2300136741e-07 | 1.3360541693e-07 | -1.5063017172e-07 | 1.7930762353e-07 | 1.29e-21 | D0132 |
| D0135 | planar | -1.0668381479e-08 | -1.8368445931e-08 | 1.8264927003e-07 | 1.9319971639e-07 | -2.2168414470e-07 | 2.6552110884e-07 | 1.29e-21 | D0133 |
| D0365 | SE | 0 | 1.1395716305e-08 | -1.5871576889e-08 | -1.6426062397e-07 | 2.2207558361e-07 | -9.9724058709e-08 | 2.17e-22 | D0365 |
| D0366 | SE | 0 | 1.1395716305e-08 | -1.5871576889e-08 | -1.6426062397e-07 | 2.2207558361e-07 | -9.9724058709e-08 | 2.17e-22 | D0366 |
| D0367 | SE | 0 | 2.8489290763e-09 | 3.0549939224e-10 | -6.6032695338e-08 | 5.4109617756e-08 | 1.9195092927e-09 | 7.46e-23 | D0367 |
| D0369 | SE | 0 | 1.0575857678e-08 | -1.4729704901e-08 | -1.5244298250e-07 | 2.0609847624e-07 | -9.2549465412e-08 | 2.01e-22 | D0365 |
| D0370 | SE | 0 | 1.0575857678e-08 | -1.4729704901e-08 | -1.5244298250e-07 | 2.0609847624e-07 | -9.2549465412e-08 | 2.01e-22 | D0366 |
| D0371 | SE | 0 | 2.6439644196e-09 | 2.8352040422e-10 | -6.1282008899e-08 | 5.0216730664e-08 | 1.7814112381e-09 | 6.93e-23 | D0367 |
| D0373 | planar | 0 | 2.7238097885e-08 | -7.3762405368e-08 | -3.7759225457e-07 | 8.8201877202e-07 | -4.6346286163e-07 | 3.31e-21 | D0373 |
| D0374 | nonplanar (0) | 0 | 0 | 0 | 0 | 0 | 0 | 0 | None |
| D0375 | planar | 0 | 3.9399920328e-08 | -1.0771630318e-07 | -5.4606811358e-07 | 1.2877537121e-06 | -6.7680149352e-07 | 3.31e-21 | D0375 |
| D0376 | planar | 0 | 2.5236062359e-08 | -6.7784860281e-08 | -3.4990379111e-07 | 8.1068974098e-07 | -4.2590483817e-07 | 3.1e-21 | D0373 |
| D0377 | nonplanar (0) | 0 | 0 | 0 | 0 | 0 | 0 | 0 | None |
| D0378 | planar | 0 | 3.7895528270e-08 | -1.0078554506e-07 | -5.2554757199e-07 | 1.2056385261e-06 | -6.3325425591e-07 | 3.1e-21 | D0375 |
| D0379 | planar | 0 | 4.0512306516e-08 | -1.0784421554e-07 | -5.6182630076e-07 | 1.2900504117e-06 | -6.7760519053e-07 | 3.34e-21 | D0379 |
| D0380 | nonplanar (0) | 0 | 0 | 0 | 0 | 0 | 0 | 0 | None |
| D0381 | planar | 0 | 2.7461574126e-08 | -7.3788102713e-08 | -3.8075804400e-07 | 8.8248017454e-07 | -4.6362432281e-07 | 3.34e-21 | D0381 |
| D0382 | planar | 0 | 3.6783142081e-08 | -1.0065763271e-07 | -5.0978938481e-07 | 1.2033418265e-06 | -6.3245055890e-07 | 3.08e-21 | D0379 |
| D0383 | nonplanar (0) | 0 | 0 | 0 | 0 | 0 | 0 | 0 | None |
| D0384 | planar | 0 | 2.5012586118e-08 | -6.7759162936e-08 | -3.4673800168e-07 | 8.1022833846e-07 | -4.2574337699e-07 | 3.08e-21 | D0381 |
| D0385 | planar | 0 | 2.2832064812e-08 | -6.2242498049e-08 | -2.5407629105e-07 | 6.3089967157e-07 | -3.9108114922e-07 | 1.6e-21 | D0385 |
| D0386 | planar | 0 | 1.5628477717e-08 | -4.2604797324e-08 | -1.7391443506e-07 | 4.3184887307e-07 | -2.6769383656e-07 | 1.6e-21 | D0386 |
| D0387 | nonplanar (0) | 0 | 0 | 0 | 0 | 0 | 0 | 0 | None |
| D0388 | planar | 0 | 2.1336762957e-08 | -5.8166155258e-08 | -2.3743650168e-07 | 5.8958122504e-07 | -3.6546873209e-07 | 1.49e-21 | D0385 |
| D0389 | planar | 0 | 1.4356756708e-08 | -3.9137958336e-08 | -1.5976266386e-07 | 3.9670845217e-07 | -2.4591104477e-07 | 1.49e-21 | D0386 |
| D0390 | nonplanar (0) | 0 | 0 | 0 | 0 | 0 | 0 | 0 | None |
| D0837 | q-only | 0 | 0 | 0 | 0 | 0 | 0 | 0 | D0837 |
| D0838 | q-only | 0 | 0 | 0 | 0 | 0 | 0 | 0 | D0837 |
| D0906 | planar | 0 | -6.7650562407e-09 | 1.7823534306e-08 | 1.0190646451e-07 | -2.4771635068e-07 | 1.1198856887e-07 | 5.91e-22 | D0906 |
| D0907 | planar | 0 | -4.6306600644e-09 | 1.2248791177e-08 | 6.9662600960e-08 | -1.7036202438e-07 | 7.6961424752e-08 | 5.92e-22 | D0907 |
| D0908 | planar | 0 | -6.7650562407e-09 | 1.7933399609e-08 | 1.0169851510e-07 | -2.4952559705e-07 | 1.1267887293e-07 | 5.92e-22 | D0908 |
| D0909 | planar | 0 | -8.4563203009e-10 | 2.4462163772e-09 | 2.3656655489e-08 | -7.8462481341e-08 | 1.5370030799e-08 | 1.16e-22 | D0909 |
| D0911 | planar | 0 | -5.7883250805e-10 | 5.1124459314e-10 | 8.3441648446e-09 | -3.0451814796e-09 | 3.2122445160e-09 | 5.42e-23 | D0911 |
| D0912 | planar | 0 | -5.7883250805e-10 | 5.2228045690e-10 | 8.3729379134e-09 | -3.1884855998e-09 | 3.2815848930e-09 | 5.48e-23 | D0912 |
| D0913 | planar | 0 | -4.6306600644e-09 | 1.2226719449e-08 | 6.9704377596e-08 | -1.6999855028e-07 | 7.6822743998e-08 | 5.91e-22 | D0913 |
| D0914 | planar | 0 | -5.7883250805e-10 | 1.6744275411e-09 | 1.6192907484e-08 | -5.3707325700e-08 | 1.0520738524e-08 | 1.16e-22 | D0914 |
| D0916 | planar | 0 | -8.4563203009e-10 | 7.8241864264e-10 | 1.2282844367e-08 | -4.9101249956e-09 | 4.9160813195e-09 | 5.48e-23 | D0916 |
| D0917 | planar | 0 | -8.4563203009e-10 | 7.2748599136e-10 | 1.2139622142e-08 | -4.1968074485e-09 | 4.5709292921e-09 | 5.42e-23 | D0917 |
| D0918 | planar | 0 | -6.7650562407e-09 | 1.6187202897e-08 | 8.2747515553e-08 | -1.8377967702e-07 | 1.0170719541e-07 | 5.11e-22 | D0918 |
| D0919 | planar | 0 | -4.6306600644e-09 | 1.1080090297e-08 | 5.6640418360e-08 | -1.2579662027e-07 | 6.9618260555e-08 | 5.11e-22 | D0919 |
| D0920 | planar | 0 | -6.3220038392e-09 | 1.6762515371e-08 | 9.5031336592e-08 | -2.3324308355e-07 | 1.0532199029e-07 | 5.5e-22 | D0906 |
| D0921 | planar | 0 | -4.2538538393e-09 | 1.1230908416e-08 | 6.4034090383e-08 | -1.5615063426e-07 | 7.0565878744e-08 | 5.49e-22 | D0907 |
| D0922 | planar | 0 | -6.3220038392e-09 | 1.6652650068e-08 | 9.5239286004e-08 | -2.3143383718e-07 | 1.0463168623e-07 | 5.49e-22 | D0908 |
| D0923 | planar | 0 | -7.9025047990e-10 | 2.2860104599e-09 | 2.2107350110e-08 | -7.3323870582e-08 | 1.4363427334e-08 | 1.07e-22 | D0909 |
| D0925 | planar | 0 | -5.3173172991e-10 | 4.8023043948e-10 | 7.6927855919e-09 | -2.9348625171e-09 | 3.0173768414e-09 | 5.09e-23 | D0911 |
| D0926 | planar | 0 | -5.3173172991e-10 | 4.6919457573e-10 | 7.6640125231e-09 | -2.7915583969e-09 | 2.9480364644e-09 | 5.03e-23 | D0912 |
| D0927 | planar | 0 | -4.2538538393e-09 | 1.1252980143e-08 | 6.3992313747e-08 | -1.5651410837e-07 | 7.0704559498e-08 | 5.5e-22 | D0913 |
| D0928 | planar | 0 | -5.3173172991e-10 | 1.5381759674e-09 | 1.4875257677e-08 | -4.9337051403e-08 | 9.6646446384e-09 | 1.07e-22 | D0914 |
| D0930 | planar | 0 | -7.9025047990e-10 | 6.7804317445e-10 | 1.1339892469e-08 | -3.8985949765e-09 | 4.2602709113e-09 | 5.03e-23 | D0916 |
| D0931 | planar | 0 | -7.9025047990e-10 | 7.3297582574e-10 | 1.1483114694e-08 | -4.6119125236e-09 | 4.6054229388e-09 | 5.09e-23 | D0917 |
| D0932 | planar | 0 | -6.3220038392e-09 | 1.5127081760e-08 | 7.7328272286e-08 | -1.7174370505e-07 | 9.5046257853e-08 | 4.75e-22 | D0918 |
| D0933 | planar | 0 | -4.2538538393e-09 | 1.0178480820e-08 | 5.2031472349e-08 | -1.1556029349e-07 | 6.3953281136e-08 | 4.75e-22 | D0919 |
<!-- /table:eps0 -->

### All-72 bookkeeping sum: polarisation-reference dependence

This sum is shown only to quantify the reference dependence. It is not a physical quantity and must not be used as one.

| reference | Σ over the 72, 2Re ε⁰, raw, μ = m_t (GeV⁻²) |
|---|---:|
| beam | −6.9332745064 × 10⁻⁶ |
| top | −6.8153869245 × 10⁻⁶ |
| relative shift | 1.700 × 10⁻² |

The independent review found the same numbers. By class, the shift is 1.66 % (planar) and 2.22 % (self-energy).

## How the values are obtained, grouped by the three master series

The producer reduced each of the 37 distinct gg sides (the 33 non-zero gg sides of the 72 plus 4 public calibration sides) to master integrals by IBP, at rational values of D with exact `Fraction` arithmetic, reconstructing the coefficients R(D) as exact rational functions. Each side was reduced twice, in two loop-momentum routings (routes a and b). The Laurent expansion in ε was then taken with 50-digit masters, and the form factors were stored to 32 digits.

Every master is a two-loop massless integral in which one loop is a bubble. Integrating that bubble leaves a propagator raised to the power ε, and the remaining one-loop integral is a bubble or a triangle with two light-like legs. All of them are products of Gamma functions. The **97 distinct masters** (as written, routes a and b; **150 uses**) collapse numerically to **three distinct Laurent series**. With G(a, b) the one-loop massless bubble with powers a, b and T(a₁, a₂, a₃) the massless one-loop triangle (a₂ on the line between the two light-like legs), all Euclidean at −s = 1:

| series | closed form | leading terms | distinct masters | uses (a+b / a) | gg sides that use it (route a) |
|---|---|---|---:|---:|---|
| S1 | B(s)², the square of the one-loop bubble: G(1,1)² | ε⁻² + 2.8455686702 ε⁻¹ + … | 16 | 20 / 10 | D0120, D0121, D0124, D0125, D0367, D0385, D0386, D0837, D0909, D0914 |
| S2 | the massless sunrise: G(1,1) · G(1,ε) | −¼ ε⁻¹ − 1.3363921675 + … | 46 | 88 / 44 | 34 of the 37, including all self-energy and q-only sides and the public calibration sides |
| S3 | a bubble inserted on the middle line of the massless triangle: G(1,1) · T(1,ε,1) | ½ ε⁻² + 1.9227843351 ε⁻¹ + … | 35 | 42 / 21 | the 21 planar-vertex sides other than D0070, D0071, D0906, D0907, D0908, D0913 |

The time-like masters used in the form factors are e^{2πiε} × these Euclidean series (sheet (−s − i0)^{−2ε}, s > 0).

[`fixtures/masters.json`](fixtures/masters.json) holds the three series at 61 digits (orders ε⁻²…ε⁸) and the map of all 97 producer masters to their series. [`masters.py`](masters.py) evaluates every master from its propagators in closed form at 80 digits.
- The table equals the closed forms to 2.9 × 10⁻⁶¹ relative per coefficient.
- Each of the 97 masters, evaluated from its own propagators, equals its series exactly at the working precision.

**What `verify.py` recomputes.** From the shipped exact route-a reduction ([`fixtures/reduction.json.gz`](fixtures/reduction.json.gz)) and the closed-form masters, `verify.py` rebuilds the form factors of all 37 gg sides. They agree with the producer's 32-digit form factors to 2.1 × 10⁻³² (physical projections) and 1.7 × 10⁻²⁵ (the 25-digit longitudinal projections used by C4a). It then computes its own helicity amplitudes, tree top current and exact SU(3) colour from the event momenta at 80 digits and contracts them with the form factors. The result reproduces every value of the 72 graphs in all 8 charts to ≤ 4.3 × 10⁻¹⁴ relative (5.1 × 10⁻¹⁵ planar, 3.9 × 10⁻¹⁵ self-energy; the worst case is the cancellation-dominated q-only top-reference chart). The difference is the binary64 helicity overlaps of the producer's table.

**Exact zeros.** An entry is published as `0` when the exact rebuild gives an identically vanishing coefficient. This covers 896 graph entries below the leading pole, where the producer's contour Laurent extraction had left numerical zeros of at most 5.7 × 10⁻⁵⁰ GeV⁻², plus the D0837/D0838 beam charts and the six nonplanar graphs. The verifier confirms each published zero.

## Cost

From the producer's measured costs ([`costs.json`](costs.json)): single-thread Python (mpmath at 50 digits, exact fractions), two workers.

- **One-off reduction and expansion.** Σ wall 6317 s and Σ CPU 6202 s over the 37 distinct gg sides, including the 4 calibration sides. Elapsed about 1 h 20 min with two workers, including two failed restarts.
- **Slowest side.** D0071: 609 s wall. Peak memory 33 MiB RSS.
- **Per event.** All 72 graphs in all 8 charts take at most 13.4 s once the form factors exist: only the 16-helicity overlaps and the contraction are needed.
- **This package.** `python3 -B verify.py` takes 9.6 s wall in one process at 24 MB RSS, including the full rebuild and the six negative controls.

## Checks, and who did them

### Producer

The producer is a separate agent of the native campaign, working privately. Its checks:

- C2: the public calibration graphs D0064/D0067.
- C3: the self-energy form factors against the public q q̄ Π_T.
- C4a, C4b: Ward identities.
- C5: two reduction routes.
- C6: Furry pairs.
- C8: scale transport.
- Negative controls.

The handoff record is private (sha256 `ae4f72844fe10dd25a32b9d3b4b498247b90460bc07ff42ab60b40675a5c9a5c`).

### Independent review: the release gate

The review was done by **Claude Opus 5.5, fresh context, separate account, single-model review acting as release gate.**

- **Pre-registration.** The acceptance criteria were registered before any producer value was opened ([`review/ACCEPTANCE.md`](review/ACCEPTANCE.md), [`review/ACCEPTANCE-addendum.md`](review/ACCEPTANCE-addendum.md)).
- **Blind values.** The graph values were computed blind, with the reviewer's own Feynman rules, Dirac algebra, IBP, masters, colour and helicity overlaps; only the public event and Born conventions were shared with the producer.
- **Coverage.** 66 non-zero graphs × 8 charts × ε⁻⁴…ε¹ × {2Re, 2Im}: 6336 real values, 4512 of them non-zero.
- **Agreement.** ≤ 4.0 × 10⁻¹⁵ relative (planar 4.0 × 10⁻¹⁵, self-energy 3.2 × 10⁻¹⁵); q-only with the top reference 1.5 × 10⁻¹³ (internal cancellations of about 10⁻²).
- **Verdict.** "Release after the listed fixes". This package implements those fixes; see [Gate-by-gate status](#gate-by-gate-status).

The review record ships in [`review/`](review/). It includes the reviewer's own incident notes ([`review/incidents.md`](review/incidents.md)) and [`review/RECORD.md`](review/RECORD.md), which gives the hashes and the redactions.

### This package (`verify.py`, standard library only)

| check | what it shows | measured | threshold |
|---|---|---|---|
| `fixture_and_public_pins` | every fixture and public input matches its sha256 ([`fixtures/pins.json`](fixtures/pins.json)) | all equal | exact |
| `event_is_public_archived_point` | the event is the public archived 500 GeV point | equal | exact |
| `census` | 54 planar + 10 self-energy + 6 nonplanar + 2 q-only; 36 twin pairs; 33 gg sides | equal | exact |
| `masters_closed_form` | three series = closed forms; 97 masters → their series | 2.9 × 10⁻⁶¹; 0 | ≤ 10⁻⁵⁸ |
| `form_factors_rebuilt_vs_producer` | exact reduction × closed-form masters = producer form factors (37 sides) | 2.1 × 10⁻³²; longitudinal 1.7 × 10⁻²⁵ | ≤ 10⁻³⁰; ≤ 10⁻²³ |
| `C4a_self_energy_longitudinal` | L1 = E111 + E112 and L2 = E221 + E222 summed over the 6 self-energy gg sides (5 private + public D0064) vanish, series level | 1.3 × 10⁻⁷⁹ (individual sides up to 217) | ≤ 10⁻⁴⁰ |
| `C4b_vertex_ward_27_planar` | W1 = A1 + A2 and W2 = E211 + E212, f and d parts, summed over the 27 planar gg sides vanish, series level | ≤ 8.7 × 10⁻⁸⁰ (individual sides up to 230) | ≤ 10⁻⁴⁰ |
| `furry_pairs_exact` | 24 sides with a d part form 12 pairs, f equal and d opposite, exactly over Q(D) | 12 pairs, each with exactly one partner | exact |
| `colour_exact_su3` | six nonplanar colour factors vanish exactly (N = 2…8); the 64 others without a four-gluon vertex decompose exactly into f and d, with the producer's magnitudes | exact | exact |
| `born` | Σ\|B\|² against the public value; beam vs top | 7.3 × 10⁻¹⁶; 1.3 × 10⁻¹⁸ | ≤ 10⁻¹³; ≤ 10⁻¹⁵ |
| `values_72_graphs_8_charts` | 2⟨B\|M⟩ rebuilt vs the table, 72 graphs × 8 charts × 6 orders × 2 | ≤ 4.3 × 10⁻¹⁴ | ≤ 10⁻¹³ |
| `independent_reproduction_agreement` | the review's per-graph agreement ([`fixtures/review-agreement.json`](fixtures/review-agreement.json)) | 4.0 × 10⁻¹⁵; q-only top 1.5 × 10⁻¹³ | ≤ 4.1 × 10⁻¹⁵; ≤ 1.5 × 10⁻¹³ |
| `public_calibration` | D0064/D0067 vs the public values; D0311/D0313 beam exactly 0 | 1.6 × 10⁻¹⁵; 0 | ≤ 10⁻¹²; ≤ 10⁻⁴⁰ × \|D0064\| |
| `reference_shift_all72_bookkeeping` | the 1.7 % reference shift of the all-72 sum | 1.700 × 10⁻² | equal to the quoted value |
| `public_cross_references` | the 72 are disjoint from the public 101, 50 mixed parents and 70-set; the public files naming any of their ids are exactly those in [Cross-references](#cross-references) | equal | exact |
| `readme_table` | the table above equals the fixture | equal | exact |

The series-level Ward checks (≤ 10⁻⁴⁰) are 40 orders tighter than the value comparison. Control 6 shows why both are needed.

### Negative controls

Each control mutates one input and must make a named check fail, for the stated reason.

| control | check that must fail | measured | reason |
|---|---|---|---|
| drop D0373 from C4b | `C4b_vertex_ward_27_planar` | rel 1.0 | the 26 remaining planar sides do not close the vertex Ward identity |
| drop public D0064 from C4a | `C4a_self_energy_longitudinal` | rel 1.52 | Π_L of the five private self-energy sides is not cancelled without D0064 |
| wrong sheet (−s + i0) in 2Im | `values_72_graphs_8_charts` (2Im) | 2Im rel 2.0; 2Re 3.0 × 10⁻¹⁴ | the wrong sheet conjugates the time-like phase. 2Re is invariant under that conjugation, so the sheet is tested on 2Im. |
| flip D0124's orientation colour | `furry_pairs_exact` | D0124 loses its partner (f mismatch 2.0) | the reversed orientation conjugates the trace (f → −f). C4b is blind to it (6 × 10⁻⁸⁰), because D0124's own Ward combinations vanish. |
| swap the polarisation reference | `values_72_graphs_8_charts` | 0.116 (planar/self-energy); all-72 sum 1.7 × 10⁻² | the per-graph values depend on the reference |
| F_{f,A1}(D0373) ε⁰ += 10⁻²⁰ | `C4b_vertex_ward_27_planar` | 4.4 × 10⁻²³ | the series-level Ward sum resolves a 10⁻²⁰ change. The 10⁻¹³ value comparison cannot (4.8 × 10⁻¹⁵ after the change). |

## Uncertainty

The values carry the producer's internal estimate δ (per order):

δ = |route a − route a at a second contour radius| + |route a − route b| + 4.4 × 10⁻¹⁶ × (S + S_top),

where S and S_top are the sums of |weight| × |coefficient| with the beam and the top reference (a binary64 kinematic floor).

**This δ is not conservative.** Against the independent reproduction, 14 % of the compared non-zero values differ from the producer's by more than δ, and the largest ratio |difference|/δ is 2.94. Every difference is still at binary64 level. δ does not cover the rounding of an independent helicity-overlap computation, nor a shared systematic error.

**Quote instead the agreement with the independent reproduction:** ≤ 4 × 10⁻¹⁵ relative to the graph's largest coefficient (1.5 × 10⁻¹³ for the q-only top-reference values). The reproduction shares no code with the producer, so this also bounds shared-systematic effects at that level. δ is kept in the fixture for completeness.

## Cross-references

These 72 graphs have not had amplitude values before. Their ids do appear elsewhere, without values:

- **Private reduction pilots.** 20 of the 72 are listed as "closed" reduction pilots, without amplitude values, in the private T1 family grouped-reduction plan: D0120–D0127, D0367, D0371, D0385, D0386, D0388, D0389, D0837, D0838, D0909, D0914, D0923, D0928.
- **Public files naming some of the ids** (checked by `public_cross_references`):
  - `benchmarks/two-loop-massless-a6-bindings.json`: the six nonplanar ids, as direct A6 graphs, without values.
  - `reduction/fixtures/two-loop-nf-campaign.json` and `reduction/fixtures/two-loop-nf-graph-bindings.json`: D0367 (the native id of the gg "light-kite" sector) and its twin D0370.
  - `benchmarks/two-loop-family-inventory.json`: D0367.
  - `benchmarks/two-loop-planar-family-coverage.json`: D0069, D0070, D0124, D0128.
  - Also, as plain text: the n_f reduction notes and tests (D0367, D0370), the native route inventories (all 72, as route records) and the dashboard.
- **Disjointness.** None of the 72 is in the public 101 unique graphs, the 50 mixed parents or the 70-set, and none of them carried a value there.

## Checks changed after seeing results

The producer disclosed each of these. The review's judgement is given with each.

1. **C3 re-contraction threshold.** The protocol asked that the tensor-route gg value equal the re-contraction 2⟨B|B_k^s⟩ Π_T to relative precision 10⁻²⁵ — but both sides use binary64 helicity overlaps.
   - What was measured: agreement to 9.8 × 10⁻¹⁷ over 556 values. That is agreement at binary64 level, which is the most such a comparison can show.
   - The series-level part (Π_T against the public q q̄ form factors) agrees to 1.3 × 10⁻⁴⁵.
   - This package does not re-run C3.
2. **C4a revised twice.** The original test (A1 + A2 over the s-channel routes) cannot fail, because A1 + A2 vanishes route by route. The first revision (E111 alone) was wrong, because Π_T enters E111. The final L1 = E111 + E112 and L2 = E221 + E222 are the p₁p₁ and p₂p₂ coefficients of q_ρ X^{μνρ}, which is proportional to Π_L. *Review: a legitimate, physics-motivated test, not a fitted one.*
3. **N2 (flipped orientation colour of D0124)** was first judged on C4b, which is insensitive to it. It was moved to the Furry check that the protocol names, where it fails as required. *Review: legitimate.*
4. **N4 (wrong sheet)** was first judged on 2Re, which is blind to the sheet. It was redefined against the complex public q q̄ Π_T. *Review: legitimate.* Here the sheet is tested on 2Im (control 3).
5. **Noise floor in δ.** It was added after the q-only beam values came out at about 3 × 10⁻²³. *Review: appropriate in size; no central value changed.* δ as a whole is still not conservative (above).
6. **Bug fixes in the producer's analysis script.** They had no effect on any value.

Also disclosed by the producer:
- **C5 route b** is only an isomorphic relabelling of the IBP system for 22 of the 37 sides, and the master code is shared by both routes. The review's independent masters replace it as a check.
- **C8 scale transport** holds by construction.

## Reproduce

```
python3 -B verify.py          # rebuild, 16 checks, 6 controls; compares with results.json; prints VERIFY: PASS
python3 -B verify.py --write  # rewrite results.json
```

Python 3 standard library only (`decimal`, `fractions`, `json`, `gzip`, `hashlib`); no network and no private path. The script reads the package and nine public repository files, all pinned by sha256. Run it from a checkout or a `git archive` of the repository: it locates the repository root relative to itself.

| file | content |
|---|---|
| `verify.py` | the verifier |
| `decnum.py` | 80-digit complex decimals, π, γ_E, ζ(k), truncated Laurent series |
| `masters.py` | closed-form two-loop masters (nested Gamma functions) |
| `formfactors.py` | form factors from the exact reduction and the masters; Furry comparison over Q(D) |
| `colour.py` | exact SU(N) trace algebra (Fierz), f/d decomposition |
| `kinematics.py` | spinors, polarisations (both references), tree top current, Born, interference weights |
| `fixtures/census.json` | the 72 graphs: class, stable id, twin, Born side, gg side; the 4 calibration graphs; the 4 scaleless graphs |
| `fixtures/event.json` | the archived 500 GeV event |
| `fixtures/form-factors.json.gz` | the producer's 32-digit form factors, 37 gg sides |
| `fixtures/longitudinal-series.json` | longitudinal projections E111…E222 of the 6 self-energy sides |
| `fixtures/reduction.json.gz` | exact route-a reduction coefficients R(D) for 37 sides (plus the longitudinal ones for the 6 self-energy sides) |
| `fixtures/masters.json` | 3 series at 61 digits and the 97-master map |
| `fixtures/routes.json.gz` | the 76 route records (72 + 4 calibration) |
| `fixtures/values.json.gz` | the per-graph table, 72 graphs + 4 calibration graphs × 8 charts × ε⁻⁴…ε¹ × [2Re, 2Im, δ] |
| `fixtures/review-agreement.json` | the review's per-graph agreement measures |
| `fixtures/pins.json` | sha256 of every fixture and public input |
| `results.json` | the verifier's record |
| `costs.json` | measured costs |
| `review/` | the independent review record (redacted for privacy only; see `review/RECORD.md`) |
| `catalogue-entry.json` | the source rows for the dashboard catalogue (not applied here) |
| `MANIFEST.sha256` | sha256 of every package file |

## Gate-by-gate status

| gate | status |
|---|---|
| 1. pinned fixtures | **met**: form factors, event, Born (recomputed and compared), per-graph table for 8 charts, 4 public calibration sides, masters table (3 series + 97-entry map), all with sha256 in `fixtures/pins.json` |
| 2. stdlib verifier | **met**: 2⟨B\|M⟩ to ≤ 4.3 × 10⁻¹⁴ (≤ 10⁻¹³); C4a with public D0064 and C4b at series level ≤ 10⁻⁷⁹; Furry exactly; six colour zeros with rational SU(N) |
| 3. clean-archive replay | **met**: recorded in the release receipt |
| 4. negative controls | **met**: six controls, each failing its named check for the stated reason |
| 5. uncertainty amended; q-only beam exact zeros | **met**: [Uncertainty](#uncertainty); D0837/D0838 beam = 0 with the structural reason |
| 6. disclosures | **met**: C3 wording, "first amplitude values" with cross-references, masters as 3 re-derived series, post-hoc changes, the review's incident notes |

## Not established

- **Gauge and reference independence.** It does not hold for the 72 or for any sub-selection.
- **A channel-level pole check.** It needs the whole gg n_l¹ channel; it is a condition of the later combined release.
- **The 1 TeV event, or any point other than 500 GeV.**
- **Orders above ε¹ of the interference, or above ε² of the form factors.**
- **A literature or Mellin–Barnes value for each master.** This is replaced by the reviewer's closed forms, the Feynman-parameter checks and the literature planar two-loop ladder.
- **C3.** It is not re-run here.
- **UV renormalisation and IR subtraction.** Neither is included.
