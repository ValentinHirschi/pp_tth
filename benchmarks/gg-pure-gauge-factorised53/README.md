# g g → t t̄ H at two loops, n_l⁰: 53 factorised pure-gauge graphs (products of two one-loop subgraphs)

> **Re-pin note (10 December 2026).** On 10 December 2026 a branch-cut defect in the numerical massive bubble of the shared [`sectors.py`](../gg-factorized-top-current/README.md) was corrected. The 33 diagrams of [gg-single-heavy-open-current](../gg-single-heavy-open-current/CORRECTIONS.md) were regenerated and the 61-route union of [gg-single-heavy-gluon-ghost](../gg-single-heavy-gluon-ghost/README.md) was rebuilt, so that package's `results.json` has new bytes (sha256 `928a3630…` → `258b9198…`). This package pins that file as a public input and uses it only to confirm that none of its 53 graph identifiers appears there. This re-pin propagates the branch-cut correction: the new hash replaces the old one in `fixtures/pins.json`, and `MANIFEST.sha256` was updated for `fixtures/pins.json` and this README. **The verifier and `results.json` are unchanged.** **No published value of this package moved** (largest shift: zero). The (m, m) kernel defect of item 6 below lies in the public engine's massive bubble, which the same correction fixed in `sectors.py` (`causal_log`). This package never used that kernel, so nothing here changes.

These are per-graph values for **53 two-loop graphs of g g → t t̄ H** that contain no closed quark loop (n_l⁰; gluons, ghosts and the open top line only). Each graph **factorises into two one-loop subgraphs** joined at most at one vertex. Each value is the bare interference with the tree amplitude, f_G = Σ over the 16 helicities and the SU(3) colours (summed, not averaged) of B* M_G. Values are given for:

- two events: the archived 500 GeV point and the authors' 1 TeV point;
- two scales: μ² = m_t² and μ² = 1 GeV²;
- two gluon-polarisation references: the opposite beam and the outgoing top momentum;
- the raw and the exp(2γ_E ε) measure;
- orders ε⁻⁴…ε¹.

This is the first stage of package GG-NL0-PGFACT95. It covers 53 of the 59 graphs the producer computed; six are withheld (see [Read this first](#read-this-first), item 2).

**This is a gauge-dependent and polarisation-reference-dependent subset of one channel.** No sum of these values is physical. None may be added to a channel total or to another released set.

| what the graph is | graphs | top line in a loop? |
|---|---:|---|
| massless bubble × massless bubble | 6 | no |
| massless bubble × massless triangle | 14 | no |
| ghost bubble on the s-channel gluon × one-loop open-top current | 9 | yes |
| gluon bubble (three-gluon vertices) × one-loop open-top current | 9 | yes |
| s-channel four-gluon ("seagull") bubble × one-loop open-top current | 9 | yes |
| gluon bubble sharing a four-gluon vertex with the top loop (figure eight) | 6 | yes |

- **Values:** [`fixtures/values.json.gz`](fixtures/values.json.gz) holds every value with its uncertainty.
- **Checks:** [`verify.py`](verify.py) runs the checks and negative controls listed below, using the Python standard library only. Its record is [`results.json`](results.json).
- **Replay:** [`producer/`](producer/) holds the producer's engine extension. With the public engine of [`../gg-factorized-top-current`](../gg-factorized-top-current) it replays the values bit for bit; see [Reproduce](#reproduce).

## Read this first

1. **Gauge and reference dependence.** The 53 are a Feynman-gauge subset of the gg n_l⁰ two-loop amplitude. Every value, and every sum of values, depends on the gauge and on the gluon polarisation reference. Fifteen graphs are exactly zero with the opposite-beam reference and non-zero with the top reference. The class sums in the values file are bookkeeping building blocks, not totals.

2. **Six graphs are withheld: D0313, D0314, D0697, D0698, D1805, D1806.** Their one-loop top current is the abelian box with a soft divergence (top words `ta~G~H~atb` and `ta~H~G~atb`). The independent review could not compute them, because it built no soft-safe integration. D1805 and D1806 have no external check of any kind at the top reference.
   - No number is shipped for them, and no class sum includes them.
   - They will follow together with the 36 triangle × current graphs, once the soft-box current has an independent evaluation.

3. **Bare.** The values include no renormalisation, no LSZ factors and no IR subtraction.

4. **The uncertainty is u, not the producer's allowance.** For each graph, configuration, measure and order, the uncertainty on the complex value f_G is
   - u = max(2a, ε_ind × max over orders |f_G|);
   - ε_ind = 10⁻⁹, except ε_ind = 10⁻⁷ at 1 TeV for D0248, D0519, D0945, D0897 and D3494.

   For 2Re and 2Im the uncertainty is 2u. It is published explicitly as `2u` next to them. The producer's allowance a is the modulus of a complex shift summed over five quadrature and contour variations. **It is not a bound and must not be shown bare next to components.**
   - **Refinement.** Against a finer refinement run (N_box 52, all contours λ = 6), 78 of 1,004 shifts exceed a, by up to 1.41×.
   - **Bare allowance on components.** Used bare on 2Re and 2Im, 111 of 1,004 component shifts exceed it, instead of 78 with 2a. All 78 and all 111 lie in the 33 released bubble × current graphs (844 of the 1,004 values).
   - **Against the independent review.** 17 of 208 comparisons with the review's own values exceed the bare allowance, by up to 1.97×. They count only where the review's own error is below a tenth of the difference.
   - **Size of the exceedances.** All of these exceedances are at or below 1.6e-11 of the graph's largest order. The 17 independent ones are at or below 1.6e-13.

   See [Uncertainty](#uncertainty).

5. **Correction to the producer's handoff: two-point functions.** The handoff said none of the 39 bubble × current graphs uses a two-point function. That is wrong.
   - The two top self-energy currents (top words `tH-a~a-Gtb`, `tG-a~a-Htb`) contain a massive–massless two-point function. They enter D0326, D0334, D0716, D0730, D1819 and D1828.
   - The independent review confirms these currents to ≤ 3e-12 at both events and both references.
   - What no released graph uses is the massive **equal-mass (m, m)** two-point function of a closed top loop (item 6).

6. **Known defect, retired: the (m, m) closed-top two-point kernel.** In the producer's code path, the massive equal-mass two-point kernel is off by 3.8e-9 (500 GeV) and 4.7e-9 (1 TeV) of the largest order on the public closed-top graphs D1815/D1826 (producer check 5c; cause located by the review). The kernel is the public engine's massive bubble at production quadrature.
   - **It is not shipped as usable.** `producer/pgengine.py` refuses any graph with a closed fermion loop, and the check script that exercised it (5c) is left out.
   - None of the 53 has a closed top loop. It must be fixed before any later set that has one.

7. **Events.**
   - Archived point: √s = 500 GeV, m_t = 173.3 GeV, m_H = 125 GeV.
   - Authors' 1 TeV point: √s = 1 TeV, **m_t = 175 GeV**, m_H = 125 GeV (the public fixture `benchmarks/gg-single-heavy-gluon-ghost/fixtures/points.json`, `authors1TeV`).
   - The review's convention line gives 173.3 for both events; that is a slip in its text, not in its numbers.

8. **Orders.** Each value is given for ε⁻⁴…ε¹. A graph's ε^k needs its one-loop current through ε^(k+1). For the 33 bubble × current graphs, the current orders above ε⁰ have no check outside the producer's engine and the review's own engine, except the two self-energy currents, which public analytic values cover through ε².

## Observable and conventions

- **f_G:** Σ over the 16 helicities and the SU(3) colours (summed, not averaged) of B* M_G, in GeV⁻². B is the tree g g → t t̄ H amplitude and M_G the two-loop graph G.
  - `complex` = [Re f_G, Im f_G];
  - `2Re` = 2 Re f_G and `2Im` = 2 Im f_G. They are exactly twice the complex parts; this is checked.
- **Scheme:** bare 't Hooft–Veltman, D = 4 − 2ε. Feynman gauge with Faddeev–Popov ghosts; a closed ghost loop carries −1.
- **Rules and couplings:** Peskin–Schroeder rules, g_s = |g_Htt| = 1, i M = Σ diagrams. Each graph carries its native weight (loop signs, 1/Aut G).
- **Measure:**
  - raw: each loop (i/16π²)(μ²)^ε d^Dk/(iπ^{D/2}), with +i0;
  - exp: exp(2γ_E ε) × the raw two-loop series.
- **Configuration keys:** `<event>|<mu>|<reference>`.
  - event: `archived` (500 GeV) or `1TeV`;
  - mu: `mt` (μ² = m_t²) or `1` (μ² = 1 GeV²);
  - reference: `helicity` (opposite beam) or `helicity_ref_top` (outgoing top momentum).
- **Graph ids:** 32-hex stable native ids. The five-flavour names (D0nnn) are labels only.
- **Relative measures:** "relative to the graph maximum" means |difference| / max over orders of |f_G| in the same configuration.

## The 53 graphs

A superscript ⁰ marks the 15 graphs that are exactly zero with the opposite-beam reference.

| subclass | graphs | names (five-flavour labels) |
|---|---:|---|
| bubble × bubble, no top loop | 6 | D0284⁰, D0286⁰, D0608⁰, D0611⁰, D1650⁰, D1652⁰ |
| bubble × triangle, no top loop | 14 | D0004, D0009, D0018, D0023, D0072, D0073, D0074, D0075, D0243, D0247, D0505, D0513, D0586, D0592 |
| ghost bubble × top current | 9 | D0248, D0251, D0254, D0315, D0317, D0324, D0326, D0332, D0334 |
| gluon bubble × top current | 9 | D0519, D0523, D0527, D0699, D0701, D0714, D0716, D0728, D0730 |
| s-channel four-gluon (seagull) bubble × top current | 9 | D0945⁰, D0949⁰, D0953⁰, D1807⁰, D1808⁰, D1818⁰, D1819⁰, D1827⁰, D1828⁰ |
| shared four-gluon vertex (figure eight) | 6 | D0897, D0900, D0903, D3494, D3495, D3496 |

The six withheld graphs, all bubble × current with the soft abelian-box current, are:

| withheld | massless loop | top word |
|---|---|---|
| D0313, D0314 | ghost bubble | `ta~G~H~atb`, `ta~H~G~atb` |
| D0697, D0698 | gluon bubble | `ta~G~H~atb`, `ta~H~G~atb` |
| D1805, D1806 | s-channel four-gluon bubble | `ta~G~H~atb`, `ta~H~G~atb` |

### Where the 53 sit in the census

Of the 2,250 pure-gauge two-loop graphs of the gg n_l⁰ Born interference, 381 factorise. The census is rebuilt by `verify.py` from the public native catalogue and must equal `fixtures/census.json` byte for byte. The 381 split as follows:

| class | graphs | status |
|---|---:|---|
| scaleless (a massless loop with no scale) | 74 | zero |
| public gluon self-energy graphs | 10 | already public elsewhere |
| both loops on the top line | 202 | not computed |
| massless triangle × top current | 36 | not computed (needs the current through ε³) |
| massless bubble × top current | 39 | 33 released here, 6 withheld |
| massless bubble × bubble | 6 | released here |
| massless bubble × triangle | 14 | released here |

The 297 non-scaleless, non-public graphs are exactly the audited inventory family `one-loop-products`, id for id (`fixtures/inventory-families.json`).

## Values: ε⁰, archived event, μ² = m_t², raw measure

The table gives 2Re and 2Im at ε⁰ in GeV⁻², with the opposite-beam ("beam") and the top-momentum ("top") reference. 2u is the uncertainty of 2Re and of 2Im. All configurations and orders are in `fixtures/values.json.gz`.

| graph | kind | 2Re, beam | 2Im, beam | 2u, beam | 2Re, top | 2Im, top | 2u, top |
|---|---|---:|---:|---:|---:|---:|---:|
| D0284 | b×b | 0 (exact) | 0 (exact) | — | -1.039685e-09 | -2.806952e-10 | 1.6e-18 |
| D0286 | b×b | 0 (exact) | 0 (exact) | — | -1.064181e-09 | -2.873086e-10 | 1.7e-18 |
| D0608 | b×b | 0 (exact) | 0 (exact) | — | -1.921792e-08 | -9.972157e-09 | 3.6e-17 |
| D0611 | b×b | 0 (exact) | 0 (exact) | — | -1.967072e-08 | -1.020711e-08 | 3.7e-17 |
| D1650 | b×b | 0 (exact) | 0 (exact) | — | 1.817824e-08 | 9.691462e-09 | 3.4e-17 |
| D1652 | b×b | 0 (exact) | 0 (exact) | — | 1.860654e-08 | 9.919801e-09 | 3.5e-17 |
| D0004 | b×t | 7.812276e-09 | -2.161586e-09 | 1.1e-17 | 7.633424e-09 | -2.180666e-09 | 1.0e-17 |
| D0009 | b×t | 5.005794e-09 | -2.573671e-09 | 8.4e-18 | 4.886175e-09 | -2.561171e-09 | 8.3e-18 |
| D0018 | b×t | 4.544700e-09 | -2.403333e-09 | 7.8e-18 | 4.433706e-09 | -2.390643e-09 | 7.6e-18 |
| D0023 | b×t | 7.351181e-09 | -1.991248e-09 | 9.9e-18 | 7.180955e-09 | -2.010138e-09 | 9.7e-18 |
| D0072 | b×t | 1.248903e-07 | -1.498414e-08 | 1.7e-16 | 1.220907e-07 | -1.569518e-08 | 1.6e-16 |
| D0073 | b×t | 1.276967e-07 | -1.457205e-08 | 1.7e-16 | 1.248379e-07 | -1.531467e-08 | 1.7e-16 |
| D0074 | b×t | 1.186106e-07 | -1.350885e-08 | 1.6e-16 | 1.159153e-07 | -1.420946e-08 | 1.5e-16 |
| D0075 | b×t | 1.158041e-07 | -1.392094e-08 | 1.5e-16 | 1.131681e-07 | -1.458997e-08 | 1.5e-16 |
| D0243 | b×t | 2.732230e-08 | 4.288897e-07 | 4.5e-16 | 2.737118e-08 | 4.209934e-07 | 4.4e-16 |
| D0247 | b×t | 2.535661e-08 | 3.980334e-07 | 4.1e-16 | 2.545487e-08 | 3.906375e-07 | 4.1e-16 |
| D0505 | b×t | -2.577537e-06 | 8.265514e-06 | 9.8e-15 | -2.513599e-06 | 8.115780e-06 | 9.6e-15 |
| D0513 | b×t | -2.392098e-06 | 7.670856e-06 | 9.1e-15 | -2.331123e-06 | 7.530844e-06 | 8.9e-15 |
| D0586 | b×t | -1.157108e-05 | -1.889137e-06 | 1.9e-14 | -1.148828e-05 | -1.742203e-06 | 1.8e-14 |
| D0592 | b×t | -1.073861e-05 | -1.753224e-06 | 1.7e-14 | -1.066170e-05 | -1.615421e-06 | 1.7e-14 |
| D0248 | ghost | 6.391707e-07 | 1.013596e-07 | 1.2e-15 | 6.249477e-07 | 9.909160e-08 | 1.2e-15 |
| D0251 | ghost | -1.306834e-07 | 1.658369e-07 | 2.4e-16 | -1.277993e-07 | 1.622155e-07 | 2.4e-16 |
| D0254 | ghost | -1.358693e-07 | 1.403803e-07 | 2.0e-16 | -1.328518e-07 | 1.372393e-07 | 1.9e-16 |
| D0315 | ghost | 5.762808e-08 | -4.667982e-08 | 4.8e-16 | 5.642344e-08 | -4.566331e-08 | 4.7e-16 |
| D0317 | ghost | 3.874465e-08 | -3.763550e-08 | 4.2e-16 | 3.791572e-08 | -3.680011e-08 | 4.1e-16 |
| D0324 | ghost | 4.934129e-08 | 4.166616e-08 | 1.2e-16 | 4.827072e-08 | 4.075889e-08 | 1.2e-16 |
| D0326 | ghost | -2.220826e-07 | 8.922147e-08 | 3.2e-16 | -2.171099e-07 | 8.723806e-08 | 3.1e-16 |
| D0332 | ghost | 4.229533e-08 | 3.695050e-08 | 1.1e-16 | 4.135348e-08 | 3.612788e-08 | 1.0e-16 |
| D0334 | ghost | -1.924183e-07 | 7.119485e-08 | 2.7e-16 | -1.880712e-07 | 6.959529e-08 | 2.7e-16 |
| D0519 | gluon | 1.182798e-05 | 3.438595e-06 | 2.3e-14 | 1.156480e-05 | 3.361834e-06 | 2.3e-14 |
| D0523 | gluon | -2.938668e-06 | 1.792684e-06 | 3.4e-15 | -2.873927e-06 | 1.753763e-06 | 3.4e-15 |
| D0527 | gluon | -2.972788e-06 | 1.375547e-06 | 3.3e-15 | -2.906706e-06 | 1.344667e-06 | 3.2e-15 |
| D0699 | gluon | 1.146757e-06 | -1.948695e-06 | 9.3e-15 | 1.122714e-06 | -1.905899e-06 | 9.1e-15 |
| D0701 | gluon | 7.740172e-07 | -1.735526e-06 | 8.0e-15 | 7.574123e-07 | -1.696794e-06 | 7.9e-15 |
| D0714 | gluon | 8.332404e-07 | 9.295872e-07 | 2.4e-15 | 8.151634e-07 | 9.093408e-07 | 2.3e-15 |
| D0716 | gluon | -4.393619e-06 | 3.737899e-07 | 5.5e-15 | -4.295268e-06 | 3.656411e-07 | 5.4e-15 |
| D0728 | gluon | 7.128058e-07 | 8.245422e-07 | 2.1e-15 | 6.969320e-07 | 8.061826e-07 | 2.1e-15 |
| D0730 | gluon | -3.794298e-06 | 2.289889e-07 | 4.7e-15 | -3.708594e-06 | 2.239548e-07 | 4.6e-15 |
| D0945 | seagull | 0 (exact) | 0 (exact) | — | 2.582848e-08 | 7.852658e-09 | 5.1e-17 |
| D0949 | seagull | 0 (exact) | 0 (exact) | — | -6.080682e-09 | 3.126062e-09 | 6.8e-18 |
| D0953 | seagull | 0 (exact) | 0 (exact) | — | -6.463301e-09 | 3.022832e-09 | 7.1e-18 |
| D1807 | seagull | 0 (exact) | 0 (exact) | — | 1.516437e-09 | -4.020462e-09 | 1.7e-17 |
| D1808 | seagull | 0 (exact) | 0 (exact) | — | 1.237231e-09 | -3.984095e-09 | 1.7e-17 |
| D1818 | seagull | 0 (exact) | 0 (exact) | — | 1.502391e-09 | 1.757448e-09 | 4.5e-18 |
| D1819 | seagull | 0 (exact) | 0 (exact) | — | -1.008281e-08 | 5.396995e-10 | 1.3e-17 |
| D1827 | seagull | 0 (exact) | 0 (exact) | — | 1.546398e-09 | 1.815139e-09 | 4.6e-18 |
| D1828 | seagull | 0 (exact) | 0 (exact) | — | -9.192262e-09 | 3.031676e-10 | 1.2e-17 |
| D0897 | shared | -7.552800e-06 | -9.253915e-07 | 1.5e-14 | -7.384776e-06 | -9.045968e-07 | 1.5e-14 |
| D0900 | shared | -4.217246e-06 | -5.337587e-06 | 1.5e-14 | -4.125780e-06 | -5.221306e-06 | 1.4e-14 |
| D0903 | shared | -3.708706e-06 | -4.787578e-06 | 1.3e-14 | -3.625640e-06 | -4.680532e-06 | 1.3e-14 |
| D3494 | shared | -6.617766e-07 | -3.627642e-07 | 1.6e-15 | -7.680406e-07 | -3.726942e-07 | 1.7e-15 |
| D3495 | shared | -7.325598e-07 | -9.617653e-07 | 3.0e-15 | -7.613189e-07 | -9.095366e-07 | 2.8e-15 |
| D3496 | shared | 7.642950e-08 | 1.818730e-07 | 5.0e-16 | 6.060777e-08 | 1.714012e-07 | 4.9e-16 |

## How the values were obtained

- **Engine.** The producer used the public Python engine of [`../gg-factorized-top-current`](../gg-factorized-top-current), unmodified, for the HV Dirac algebra, the Feynman-parameter numerators, the exact massless kernels and the massive quadrature kernels. The engine is at origin/main 51ca579 and unchanged since.
  - Production quadrature: N_box 44, triangles 64, bubbles 80, box faces 64, contour λ = (1, 8, 8).
- **Extension.** The producer added an extension, `producer/pgengine.py`, with two pieces.
  - The four-gluon vertex: Peskin–Schroeder convention, expanded per graph into its three colour channels.
  - For graphs whose two loops share a vertex: the massless bubble whose numerator is at most linear in its loop momentum is integrated analytically (k → −(r₁+r₂)/2 times the massless B0). The other loop goes through the engine.
- **The 20 graphs without a top loop** use exact massless kernels only; their allowance is binary64 rounding.
- **The 33 bubble × current graphs** are a massless bubble on the s-channel gluon times a one-loop open-top current. They come in 11 top words (`fixtures/census.json` and `fixtures/values.json.gz` give the word of each graph). The figure-eight graphs carry three further words.
- **Census code.** The producer's census classifier (`producer/census.py`, standard library) and top-word code (`producer/topword.py`) are shipped and used by `verify.py`.

## Cost

| what | measured |
|---|---|
| producer, production of all 69 graphs it ran (the 59, plus the 10 public ones for calibration) × 4 configurations, per event | 1,664–1,761 s wall, one core; 873 s (500 GeV) and 981 s (1 TeV) of it are the 11 massive kernel families |
| producer, all recorded runs (production, five variations, refinement, controls) | about 18,500 s wall on one core in total (sum of its run records) |
| replay here: the 53 released graphs at the archived event, μ = m_t, opposite beam, from public code | 187 s wall, 0.81 GiB peak, one core; 9 kernel families in 34 s (the expensive soft-box families are not needed) |
| `verify.py` | about 1.5 s, standard library |

The producer measured peak memory at about 0.3 GB per worker.

## Checks, and who did them

### Producer

- **Census.** Two independent factorisation tests; 381 graphs, partitioned by stable id. The census was compared with the audited inventory.
- **Calibration.** The 8 public iterated self-energy graphs reproduced to 1.9e-15.
- **Analytic blocks.** Scalar B0/C0 and tensor bubbles agree with an independent sympy derivation (`producer/analytic.py`) to ≤ 1.1e-12.
- **Open-top currents against MadLoop** (500 GeV, ε⁻¹ and ε⁰): per helicity ≤ 7.7e-9 of the Born.
- **Ratio relations.** The 22 ghost/gluon-bubble graphs equal R_x(ε) × the public quark-bubble graphs (500 GeV, opposite beam) to ≤ 1.4e-12.
- **Absorbed-bubble consistency.** The analytic absorbed bubble agrees with the block evaluation to ≤ 1.3e-13.
- **Reproducibility.** Bit-identical.
- Its check 5b could not fail and is replaced (see the gate table). Its check 5a is restated below as a precision check. Its check 5c is the known defect of item 6.

### Independent review: the release gate

The reviewer was **Claude Opus 5.5, fresh context, separate account, single-model review acting as release gate**. It wrote its own code and froze its predictions with SHA-256 before comparing. The record is in [`review/`](review/RECORD.md).

- **C1, census:** identical by stable id.
- **C2, gauge factors:** own D-dimensional bubbles. The exact gluon/ghost ratio is (19 − 12ε). The producer's pairs obey it to ≤ 1.1e-13.
- **C3, the 20 graphs without a top loop:** exact computation (Feynman parameters, exact Dirichlet integrals) for both events, both scales, both references and every order. Worst deviation 2.4e-13 (raw) and 3.0e-13 (exp) relative to the graph maximum.
- **C4a:** the ratio relation to the public quark-bubble graphs, ≤ 1.4e-12.
- **C4b, own top-side engine for all 33 non-soft bubble × current graphs:** HV algebra with explicit Dirac matrices, own Feynman-parameter quadrature with contour deformation, own four-gluon vertex, seagull and shared-vertex tensors. It was calibrated against public quark-bubble values.
  - Comparisons: 0 failures in 2,664 precise comparisons. All 432 reference-zero values are exactly zero in the review.
  - Worst difference relative to the graph maximum: 8e-10 at 500 GeV and 8.3e-9 at 1 TeV (the box currents). The review's own precision there is about 5e-8 and 1e-7.
- **Shared four-gluon-vertex graphs** (D0897, D0900, D0903, D3494, D3495, D3496): recomputed with a second implementation, ≤ 8e-10 (500 GeV) and ≤ 8.3e-9 (1 TeV).
- **Its limits.** It did not compute the six soft-box graphs. It checked one event at a time with its own engine at the stated precision, and it re-derived nothing downstream of these graph values.
- **Its disclosures.** It mislabelled four ids in its frozen sample; this was found before computing, and the sample was then widened to all 33. It made one refinement after unblinding, of the 1 TeV box currents. Both are disclosed in [`review/RECORD.md`](review/RECORD.md).

### This package (`verify.py`, standard library only)

Each check re-derives what it can from the shipped fixtures and pinned public files. The measured values are in `results.json`.

| check | what it establishes | measured |
|---|---|---|
| `pins` | sha256 of 7 fixtures and 8 public inputs | all equal |
| `events` | events equal their public sources; mass shells and momentum conservation | ≤ 6.8e-15 |
| `census` | census regenerated from the public native catalogue with `producer/census.py`; 2,250 → 381 by class; 297 = family `one-loop-products`; the six withheld are exactly the soft-box words | byte-identical |
| `components` | 2Re, 2Im = 2 × complex parts; exp = exp(2γ_E ε) × raw | exact; ≤ 2e-16 |
| `allowances` | a recomputed from the shipped variation runs; a propagated to exp; u and 2u | exact |
| `class_sums` | every building-block sum = sum of its released graphs; no withheld graph in any sum | exact |
| `gluon_ghost_ratio` | gluon-bubble graph = (19 − 12ε) × ghost-bubble graph, 9 released pairs × 8 configurations × raw/exp | ≤ 1e-11 required |
| `reference_zeros` | the zero set derived structurally from the public routes (g1, g2 on one four-gluon vertex whose massless loop does not end on the top loop) = the producer's 17; the 15 released are exact zeros in both producer and review and non-zero at the top reference | 17 = 17 |
| `independent` | \|producer − review\| ≤ u for every complex value, and ≤ 2u for 2Re, 2Im: 53 graphs × 8 configurations × raw/exp × 6 orders = 5,088 values | max \|Δ\|/u = 0.80 |
| `exact_pieces_20_without_top_loop` | the 20 graphs without a top loop against the review's exact values | ≤ 3e-13 |
| `seagull_and_shared_vertex_top_reference` | the 15 graphs with a four-gluon vertex at the top reference, against the review | within u |
| `C4a_ratio_to_public` | the 18 released ghost/gluon-bubble graphs = R_x(ε) × the public quark-bubble graph, with the same top word, recomputed from public values with the exact R_x | ≤ 1.4e-12 |
| `ward_gg_to_gg` | tree g g → g g with ε₁ → p₁ vanishes (three- and four-gluon vertices) | 1.2e-16 |
| `5a_bubble_transversality_precision` | the producer's q_μ(Π_gl + Π_gh)^{μν} residuals within an order-scaled tolerance of 10⁻¹⁴ × 10^k at ε^k | ≤ 0.79 of tolerance |
| `refinement_vs_allowance` | recount of the refinement exceedances on the 33 released bubble × current graphs: 78 of 844 exceed a (worst 1.41×), 78 exceed 2a on components | as stated |
| `allowance_not_a_bound` | the review's test of the bare allowance against its own values: 17 of 208 exceed, worst 1.97× | as stated |
| `readme` | every released and withheld name, and the counts quoted here, appear in this README | — |

### Negative controls

Each control mutates one thing and requires the specific failure.

| control | must fail | measured |
|---|---|---|
| ghost-loop sign flipped | `gluon_ghost_ratio` | 2.0 |
| four-gluon vertex sign flipped | `ward_gg_to_gg` (0.63); `independent` for exactly the graphs with an odd number of four-gluon vertices | 0.627; 18 graphs |
| seagull dropped (the 9 seagull × current graphs set to zero) | `independent`, at the top reference only | 280 values, all top reference |
| reference swapped (beam ↔ top) | `reference_zeros` and `independent` | both fail |
| component allowance without the factor 2 | `refinement_vs_allowance` | 111 component exceedances instead of 78 |
| one value perturbed by 2u (D0505, archived, μ = m_t, beam, raw, ε⁰) | `independent`, on that value only | exactly that value |

The producer's original negative control for check 5b could not fail, so it is replaced here: the ghost sign by the ratio test, and the four-gluon sign and the seagull by the Ward identity and the top-reference comparison.

## Uncertainty

| quantity | meaning |
|---|---|
| a | the producer's internal-convergence allowance: 10⁻¹⁴ × the graph maximum plus Σ \|shift\| of the complex value under N_box 44 → 34, contour λ → 4, massive bubble/triangle quadrature (80, 64) → (160, 128), box faces 64 → 96, and massless contour (ρ 0.3, M 64) → (0.2, 96). Only the last applies to the 20 graphs without a top loop. **Not a bound.** For the exp measure, a is propagated through the positive coefficients of exp(2γ_E ε); the producer quoted the raw allowance for both measures. |
| u | max(2a, ε_ind × graph maximum), with ε_ind = 10⁻⁹ (10⁻⁷ at 1 TeV for D0248, D0519, D0945, D0897, D3494). Every producer value lies within u of the review's value; check `independent`. |
| 2u | the uncertainty of 2Re and of 2Im, published next to them. |

**What the independent agreement supports.**

- About 1e-9 of the graph maximum for 53 graphs at 500 GeV and 48 graphs at 1 TeV.
- About 1e-7 for the five 1 TeV box-current graphs.
- The 20 graphs without a top loop agree with exact values to 3e-13. Their u still uses ε_ind = 10⁻⁹, as the review recommends.

The worst differences relative to the graph maximum, by event and order, are in `results.json` (`independent.max_rel_graph_max`). For the bubble × current graphs they are 7.9e-10 (500 GeV, ε¹) and 8.3e-9 (1 TeV, ε¹).

## The one-loop cross-check route

The producer cross-checked its 11 open-top currents against **MadLoop** (500 GeV, ε⁻¹ and ε⁰; ≤ 7.7e-9 of the Born per helicity). A separate evaluation of the Rust one-loop libraries in this project says which of them could take MadLoop's place in that check. Nothing was built for this package.

- **NinjaRS** could replace it. It does integrand reduction of full amplitudes; its μ² numerators give the HV rational terms; it handles on-shell soft legs; it works through ε⁰.
- **TIRust** could replace it, given numerator algebra and HV rational terms through its `dimension_shift` μ² integrals. On-shell top legs must be passed as supplied invariants: TIRust forms invariants from binary64 coordinates, and an on-shell leg off by 1e-16 loses the soft box's IR pole.
- **oneloopmaster cannot** replace it on its own. It provides scalar A0, B0, C0, D0 through ε⁰ (A0 and B0 through ε¹) and bubble tensors, but no triangle or box tensor reduction, and C0/D0 not beyond ε⁰.
- NinjaRS and TIRust both take their scalar masters from oneloopmaster. They would check the reduction independently of MadLoop and COLLIER, but not the masters.
- **None of the three** reaches the current orders above ε⁰ that graph orders ε⁰ and ε¹ need, because no library there gives a triangle or box beyond ε⁰. Those orders are checked here only by the review's own Feynman-parameter engine.

## Reproduce

```
python3 -B -I verify.py          # 17 checks, 6 controls; compares with results.json; prints VERIFY: PASS
python3 -B -I verify.py --write  # rewrite results.json (release steward)
```

`verify.py` uses only the Python 3 standard library, with no network and no private path. It reads the package and eight public repository files, all pinned by sha256. Run it from a checkout or a `git archive` of the repository; it locates the repository root relative to itself.

Replay of the values from the public engine (needs numpy, mpmath and sympy; one core):

```
uv run --no-project --with numpy --with mpmath --with sympy python -B producer/run_graphs.py \
    --event archived --configs mt:helicity --ids <comma-separated ids of the released graphs> --out ../replay
python3 -B producer/compare_replay.py ../replay-mt-helicity.json archived   # bit-identical to the shipped production values
```

- The ids are the `id` fields of `fixtures/values.json.gz`.
- Other events and configurations: `--event 1TeV` and `--configs 1:helicity_ref_top` etc.
- Variations: `--N 34`, `--lam 4`, `--ndim 160,128`, `--nface 96`, `--massless-rho 0.2 --massless-M 96`. The refinement is `--N 52 --lam 6`.
- The release steward ran the archived, μ = m_t, opposite-beam configuration for all 53 graphs: bit-identical (numpy 2.5.5, mpmath 1.3.0, sympy 1.14.0, Python 3.14).

| file | content |
|---|---|
| `verify.py` | the standard-library verifier |
| `results.json` | the verifier's record (regenerated identically from a clean archive) |
| `fixtures/values.json.gz` | 53 graphs × 8 configurations × raw/exp × ε⁻⁴…ε¹: complex, 2Re, 2Im, a, u, 2u; structural zeros marked; class building blocks |
| `fixtures/variations.json.gz` | the production run and the producer's five variation runs and its refinement, raw complex, for the 53 |
| `fixtures/independent.json.gz` | the review's own values for the 53 (C3 exact; C4b with its quadrature estimates; the refined 1 TeV box values), and the C4a pairing |
| `fixtures/census.json` | the 381 factorised pure-gauge graphs by stable id (output of `producer/census.py`) |
| `fixtures/inventory-families.json` | the three inventory families used by the census check |
| `fixtures/events.json` | the two events |
| `fixtures/producer-checks.json` | extracts of the producer's own check records (5a residuals, 5b, 5c, 4a/4b, 6a, 6b, calibration, reproducibility, refinement) |
| `fixtures/pins.json` | sha256 of every fixture and public input |
| `producer/pgengine.py` | the producer's four-gluon-vertex and absorbed-bubble extension of the public engine (relative import; closed fermion loops refused) |
| `producer/run_graphs.py` | the producer's driver (relative paths; census from `fixtures/census.json`) |
| `producer/census.py`, `producer/topword.py` | census and top words (standard library; used by `verify.py`) |
| `producer/analytic.py` | the producer's independent sympy derivation of the massless bubbles and triangle |
| `producer/compare_replay.py` | compares a replay with the shipped production values |
| `costs.json` | measured costs |
| `review/` | the independent review documents (byte for byte) and `RECORD.md` |
| `catalogue-entry.json` | source rows for the dashboard catalogue (not applied here) |
| `MANIFEST.sha256` | sha256 of every package file |

## Gate-by-gate status

| gate | status |
|---|---|
| F1 scope | **met**: 53 released; D0313, D0314, D0697, D0698, D1805, D1806 withheld, no number shipped, no sum includes them (checks `census`, `class_sums`) |
| F2 uncertainties | **met**: u and 2u published per value; the allowance a labelled as the modulus of a complex shift and not a bound; 78 vs 111 of 1,004 and 17 of 208 stated and recounted (`allowances`, `refinement_vs_allowance`, `allowance_not_a_bound`) |
| F3 two-point statement | **met**: corrected in [Read this first](#read-this-first), item 5 |
| F4 (m, m) kernel | **met**: marked known-defective and disabled in `producer/pgengine.py`; the check script that used it (5c) is left out (item 6) |
| F5 discriminating tests | **met**: 5b replaced by the exact (19 − 12ε) ratio, the exact pieces of the 20, the g g → g g Ward identity (0.63 with the flipped sign) and the independent top-reference seagull graphs; 5a restated as an order-scaled precision check |
| G1 pinned fixtures | **met**: events, inventory families, census by id, values, the review's values, the variation runs; sha256 in `fixtures/pins.json` |
| G2 stdlib verifier | **met**: `verify.py`, 17 checks |
| G3 clean-archive replay | **met**: recorded in the release receipt (`results.json` regenerated byte-identically from a clean archive) |
| G4 negative controls | **met**: six controls, each failing its named check for the stated reason |
| G5 no private paths, relative imports | **met**: `producer/` imports the public engine by relative path; every staged file scanned before commit |

## Not established

- **The six soft-box graphs.** They have no independent value; see item 2.
- **The 36 triangle × current graphs and the 202 graphs with both loops on the top line.** They are not computed. The 74 scaleless graphs are zero by the census argument only.
- **Gauge and reference independence.** It does not hold for the 53 or for any sub-selection; no channel-level check is possible with them alone.
- **Precision beyond the independent agreement.** About 1e-9 of the graph maximum (1e-7 for five graphs at 1 TeV). The allowance a is not a bound.
- **The current orders above ε⁰.** They have no check outside the producer's and the review's engines, except the two self-energy currents, which public analytic values cover through ε².
- **Kinematic points other than the two events; orders above ε¹.**
- **UV renormalisation and IR subtraction.** Neither is included.
- **A fix of the (m, m) closed-top two-point kernel.** It is retired here, not fixed.
