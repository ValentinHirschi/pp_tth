# q q̄ → t t̄ H at two loops, n_l⁰ cell: the 23 single-heavy top-bubble chains

> **Correction note (10 December 2026).** The branch-cut defect of the massive-bubble kernel described in [Corrections §1](#1-native-discrepancy-a-branch-cut-defect-not-slow-convergence) is now fixed in `benchmarks/gg-factorized-top-current/sectors.py` itself (`causal_log`, equivalent to `native/causal_log.py`). No value of this package changes: route C is only a cross-check, and its stored runs (`fixtures/native-crosscheck.json.gz`, controls X1 and X2) are kept as they are. In this README, "public `sectors.py`" means the routine before the fix (sha256 `e0f6a7f3…`, as at commit ee0e42e). `provenance.json` now pins the fixed file. Without `--causal`, `native/run_native.py` now runs the fixed routine, so it no longer reproduces X2; that needs the pre-fix file (`git show ee0e42e:benchmarks/gg-factorized-top-current/sectors.py`). The other users of the kernel have since been audited. Of the public packages, `gg-single-heavy-open-current` used the affected bubble directly; its values were regenerated and stay inside their published errors. The 61-route union of `gg-single-heavy-gluon-ghost` contains those 33 graphs and moved with them: 90 of its 120 values changed, all inside their published errors. The verifier of this package (`verify.py`) did not change.

These are the **first bare two-loop values in the quark-channel n_l⁰ cell** of pp → t t̄ H. The cell **stays open**: these 23 graphs are a Feynman-gauge, gauge-dependent subset and are added to nothing.

The 23 graphs are the reducible graphs in which a closed top-quark bubble (n_h = 1, no closed light quark) sits on the s-channel gluon of q q̄ → t t̄ H, next to a second one-loop piece:

- **class (a)**, 11 graphs: the top bubble times the one-loop open-top current;
- **class (b)**, 12 graphs: the top bubble times
  - a one-loop incoming q q̄ g vertex, Abelian (2) or with a g g g vertex (2), or
  - a gluon bubble (4) or a ghost bubble (4) on the same propagator.

Every graph is the top-bubble sibling of a published light-bubble graph: of the eleven in [`qqbar-bridge-top-current`](../qqbar-bridge-top-current) for class (a), and of the twelve in [`qqbar-bridge-partners`](../qqbar-bridge-partners) for class (b).

At the archived 500 GeV event (raw measure, μ = m_t, ε⁰), the values of 2Re are:

| selection | 2Re at ε⁰ (GeV⁻²) | uncertainty |
|---|---:|---:|
| class (a) | +2.5466285481e-06 | ± 1.3e-12, corrected allowance (empirical) |
| class (b) | +1.0407469601e-05 | ± 3.3e-20 |
| all 23 | +1.2954098150e-05 | |

At the authors' 1 TeV event they are +8.9649010361e-09 (a), +2.4566148040e-07 (b) and +2.5462638144e-07 (all 23).

The full results are in [`results.json`](results.json). [`verify.py`](verify.py) regenerates every table below with the Python standard library.

## Read this first

1. **Gauge dependence.** The class is a Feynman-gauge subset with Faddeev–Popov ghosts. It is gauge dependent, and so is every sub-selection: class (a), class (b), the incoming-vertex graphs and the bubble chains.
   - Use the gluon-bubble and ghost-bubble chains **only together**. The control `gluon_without_ghost` shows that the gluon chains alone miss the Z₃ pole identity by 5 %.
   - No sub-selection is physical.
2. **Bare, and added to nothing.** There are no counterterms, no LSZ factors and no IR subtraction. The values are not added to any other contribution, and no cell total is formed.
3. **The cell stays open.** 133 of the 156 single-heavy graphs have no value yet: 77 closed-Higgs and 56 coupled graphs. All 477 pure-gauge graphs (no closed quark loop) of the 728-route one-flavour inventory also have no value.
4. **The parent census is unaudited.** The 728-route inventory comes from an unmerged change to the route generator and is private. Its census is under a separate audit.
   - This package ships the route records of all 156 single-heavy graphs, the classification of those 156 and one negative-control route.
   - The full inventory is pinned only by its sha256 (`736d5905…`) and its trace counts.
5. **The class (a) allowances are empirical, not rigorous bounds.** They are internal-convergence variations of the one-loop current kernels.
   - Beside them we quote the independently measured agreement:
     - this package's route B, |route A − route B| for the sum of the 11;
     - the review's per-graph ratio route.
   - The producer's allowances were **too small by a factor 2** (corrected here, [below](#class-a-the-corrected-allowance)).
6. **Class (a) ε¹ is withheld.** This covers all 11 graphs and every selection that contains them. It needs the one-loop current at ε², and no independent check exists for that.
   - The review checked D700 and D722 directly at ε¹, to 4.1e-12 relative. We still withhold them: this package cannot regenerate those values.
   - Class (b) is released through ε¹.
7. **Mass convention at 1 TeV.** The 1 TeV event uses the binary64 values stored with it:
   - m_t = 175.00000000000017 GeV;
   - m_H = 124.99999999999945 GeV;
   - μ² = m_t² = 30625.00000000006 GeV².

   None of them is rounded. With m_t = 175 GeV exactly, the class (b) ε⁰ (raw, μ = m_t) would move as follows (2Re / 2Im, GeV⁻²):
   - by 5.6e-23 / 9.4e-23 through the bubble;
   - by 9.5e-22 / 4.1e-22 through the light siblings' Born and kinematics.

   These shifts are comparable to the class (b) uncertainty of 2.9e-21 and are not included in it.
8. **What each calibration does and does not constrain.** See [Calibrations](#calibrations-what-each-constrains).

## Headline: ε⁰ of every selection

The table gives 2Re and 2Im in GeV⁻² with their uncertainties:

- class (a): the corrected empirical allowance;
- class (b): δ = max(|route A − route B|, 3e-15 × its largest physical coefficient);
- all 23: the class (a) allowance plus the class (b) δ.

<!-- table:headline -->
| block, measure | (a) 11: 2Re ε⁰ | (a) 11: 2Im ε⁰ | (b) 12: 2Re ε⁰ | (b) 12: 2Im ε⁰ | all 23: 2Re ε⁰ | all 23: 2Im ε⁰ |
|---|---:|---:|---:|---:|---:|---:|
| 500 GeV, μ = mₜ, raw | +2.5466285481e-06 ± 1.31e-12 | +9.8081143790e-07 ± 3.97e-12 | +1.0407469601e-05 ± 3.29e-20 | +3.4503900704e-06 ± 3.29e-20 | +1.2954098150e-05 ± 1.31e-12 | +4.4312015083e-06 ± 3.97e-12 |
| 500 GeV, μ = mₜ, exp | +2.9631542562e-06 ± 1.46e-12 | -2.9334824129e-06 ± 4.23e-12 | +1.0954240774e-05 ± 3.31e-20 | -1.2603657663e-06 ± 3.31e-20 | +1.3917395030e-05 ± 1.46e-12 | -4.1938481793e-06 ± 4.23e-12 |
| 500 GeV, μ² = 1 GeV², raw | -2.4267160282e-04 ± 4.27e-12 | +1.6155125311e-06 ± 8.60e-12 | -1.0976587128e-04 ± 3.63e-19 | +5.0603262370e-05 ± 3.63e-19 | -3.5243747410e-04 ± 4.27e-12 | +5.2218774901e-05 ± 8.60e-12 |
| 500 GeV, μ² = 1 GeV², exp | -2.1704224062e-04 ± 4.42e-12 | +5.0474535838e-06 ± 8.86e-12 | -9.9650695101e-05 ± 3.34e-19 | +4.9814657038e-05 ± 3.34e-19 | -3.1669293572e-04 ± 4.42e-12 | +5.4862110622e-05 ± 8.86e-12 |
| 1 TeV, μ = mₜ, raw | +8.9649010361e-09 ± 2.55e-12 | +1.3496761688e-07 ± 3.98e-12 | +2.4566148040e-07 ± 2.93e-21 | +9.4451661202e-07 ± 2.93e-21 | +2.5462638144e-07 ± 2.55e-12 | +1.0794842289e-06 ± 3.98e-12 |
| 1 TeV, μ = mₜ, exp | +6.4059047201e-08 ± 2.40e-12 | -2.0492968770e-09 ± 4.81e-12 | +4.2091312555e-07 ± 2.47e-21 | +7.0947463687e-07 ± 2.47e-21 | +4.8497217275e-07 ± 2.40e-12 | +7.0742533999e-07 ± 4.81e-12 |
| 1 TeV, μ² = 1 GeV², raw | -1.0344287830e-05 ± 5.09e-12 | +1.4129312926e-06 ± 1.87e-11 | -7.7846991662e-06 ± 2.50e-20 | +2.9984456918e-06 ± 2.50e-20 | -1.8128986996e-05 ± 5.09e-12 | +4.4113769843e-06 ± 1.87e-11 |
| 1 TeV, μ² = 1 GeV², exp | -9.2977082152e-06 ± 4.95e-12 | +1.4001792751e-06 ± 1.96e-11 | -7.2096357997e-06 ± 2.34e-20 | +2.9912110230e-06 ± 2.34e-20 | -1.6507344015e-05 ± 4.95e-12 | +4.3913902981e-06 ± 1.96e-11 |
<!-- /table:headline -->

## Observable and conventions

- **Observable.** 2⟨B|M_G⟩ = 2 Σ_{h,c} B* M_G and its doubled imaginary part, in GeV⁻².
  - The sum runs over the 16 four-dimensional external helicities and the explicit SU(3) colours, with no initial-state average.
  - B is the q q̄ colour-octet tree.
- **Scheme.** 't Hooft–Veltman (D = 4 − 2ε inside loops) in Feynman gauge with ghosts. Propagators carry +i0, and g_s = |g_Htt| = 1.
- **Top mass.** The bubble and the open line use the on-shell m_t of the event (bare).
- **Measures.**
  - raw: each loop carries (μ²)^ε/(16π²) d^Dk/(iπ^{D/2}), without (4π)^ε;
  - exp: raw × e^{2γ_E ε}.
- **Scales.** μ = m_t and μ² = 1 GeV².
- **Events.**
  - archived: √s = 500 GeV, m_t = 173.3 GeV, m_H = 125 GeV;
  - authors': √s = 1 TeV, with the binary64 masses above.
- **Exact conversions**, checked by `verify.py`:
  - exp from raw: c_exp[n] = Σ_j c_raw[n−j](2γ_E)^j/j!;
  - scale change: multiply by exp(2ε ln(μ'²/μ²)).

### Factorisation, and how the values are obtained

Every graph factorises at the s-channel gluon: G_t = Π_t(s) K_G and G_l = Π_l(s) K_G. Its top-bubble value is therefore R(ε) times its light sibling, where R = Π_t/Π_l is scale independent:

- Π_t = −8T_F/(16π²) Γ(ε) (μ²)^ε ∫₀¹ x(1−x) (m_t² − x(1−x)s − i0)^{−ε};
- Π_l = −8T_F/(16π²) Γ(ε) Γ(2−ε)²/Γ(4−2ε) (−s−i0)^{−ε} (μ²)^ε.

The values come from three routes:

- **Route A (the central values).** These are the producer's values, shipped as [`fixtures/producer-values.json.gz`](fixtures):
  - class (a): the analytic Π_t times the one-loop current, re-sewn from the stored public N44 kernels;
  - class (b): Π_t times the closed-form one-loop factor.
- **Route B.** R times the public light value of each sibling:
  - class (a): from `qqbar-bridge-top-current/results.json`;
  - class (b): from the closed-form `qqbar-bridge-partners/fixtures/run-analytic.json.gz`.

  `decnum.py` computes Π_t in 60-digit decimal arithmetic by tanh-sinh quadrature of its log-moments.
- **Route C (native).** The public block drivers with a fresh numeric massive-bubble kernel. It is used only as a cross-check; see [Native cross-check](#native-cross-check-and-the-branch-cut-defect).

Route B reproduces route A:

| class | values compared | max relative deviation |
|---|---:|---:|
| (a) | 220 | 2.2e-13 |
| (b) | 288 | 2.3e-16 |

No central value uses route C.

## Results by order

Each table shows one block (event and scale) in GeV⁻², with "withheld" marking class (a) ε¹.

- "≈ 0" marks a coefficient below 1e-15 of the largest one.
  - Class (b) ε⁻⁴ and 2Im ε⁻³ vanish analytically, and so do class (a) ε⁻⁴ and ε⁻³.
  - The stored class (a) values at those orders are round-off of order 1e-22 GeV⁻² from the numeric light siblings. It is below 1e-14 of the largest coefficient, and `verify.py` checks this bound (section `zeros`). Where it exceeds 1e-15, the tables print it.

**500 GeV, μ = m_t**

<!-- table:orders-archived_mu_mt -->
| order | (a) raw 2Re | (a) raw 2Im | (b) raw 2Re | (b) raw 2Im | (a) exp 2Re | (a) exp 2Im | (b) exp 2Re | (b) exp 2Im |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| ε⁻⁴ | ≈ 0 | ≈ 0 | ≈ 0 | ≈ 0 | ≈ 0 | ≈ 0 | ≈ 0 | ≈ 0 |
| ε⁻³ | ≈ 0 | ≈ 0 | -2.7692066878e-08 | ≈ 0 | ≈ 0 | ≈ 0 | -2.7692066878e-08 | ≈ 0 |
| ε⁻² | -1.0591632497e-06 | -3.0860716671e-07 | -6.7148031889e-07 | -1.6476518523e-07 | -1.0591632497e-06 | -3.0860716671e-07 | -7.0344890848e-07 | -1.6476518523e-07 |
| ε⁻¹ | +9.7217158278e-07 | -3.2125355272e-06 | +8.6736802995e-07 | -3.9854805334e-06 | -2.5055965603e-07 | -3.5688013090e-06 | +7.3737341782e-08 | -4.1756906253e-06 |
| ε⁰ | +2.5466285481e-06 | +9.8081143790e-07 | +1.0407469601e-05 | +3.4503900704e-06 | +2.9631542562e-06 | -2.9334824129e-06 | +1.0954240774e-05 | -1.2603657663e-06 |
| ε¹ | withheld | withheld | -8.2731773823e-06 | +1.4747941973e-05 | withheld | withheld | +4.1452765503e-06 | +1.6033182909e-05 |
<!-- /table:orders-archived_mu_mt -->

**500 GeV, μ² = 1 GeV²**

<!-- table:orders-archived_mu2_1 -->
| order | (a) raw 2Re | (a) raw 2Im | (b) raw 2Re | (b) raw 2Im | (a) exp 2Re | (a) exp 2Im | (b) exp 2Re | (b) exp 2Im |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| ε⁻⁴ | ≈ 0 | ≈ 0 | ≈ 0 | ≈ 0 | ≈ 0 | ≈ 0 | ≈ 0 | ≈ 0 |
| ε⁻³ | ≈ 0 | ≈ 0 | -2.7692066878e-08 | ≈ 0 | ≈ 0 | ≈ 0 | -2.7692066878e-08 | ≈ 0 |
| ε⁻² | -1.0591632497e-06 | -3.0860716671e-07 | -1.0046721964e-07 | -1.6476518523e-07 | -1.0591632497e-06 | -3.0860716671e-07 | -1.3243580923e-07 | -1.6476518523e-07 |
| ε⁻¹ | +2.2812220304e-05 | +3.1509741194e-06 | +8.8261845094e-06 | -5.8800646688e-07 | +2.1589489066e-05 | +2.7947083376e-06 | +8.6917492327e-06 | -7.7821655877e-07 |
| ε⁰ | -2.4267160282e-04 | +1.6155125311e-06 | -1.0976587128e-04 | +5.0603262370e-05 | -2.1704224062e-04 | +5.0474535838e-06 | -9.9650695101e-05 | +4.9814657038e-05 |
| ε¹ | withheld | withheld | +7.3411705416e-04 | -6.6292837499e-04 | withheld | withheld | +6.1325346184e-04 | -6.0494445427e-04 |
<!-- /table:orders-archived_mu2_1 -->

**1 TeV, μ = m_t**

<!-- table:orders-authors_mu_mt -->
| order | (a) raw 2Re | (a) raw 2Im | (b) raw 2Re | (b) raw 2Im | (a) exp 2Re | (a) exp 2Im | (b) exp 2Re | (b) exp 2Im |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| ε⁻⁴ | ≈ 0 | +1.7351935285e-22 | ≈ 0 | ≈ 0 | ≈ 0 | +1.7351935285e-22 | ≈ 0 | ≈ 0 |
| ε⁻³ | ≈ 0 | +9.7900285717e-22 | -1.5247015374e-09 | ≈ 0 | ≈ 0 | +1.1793190344e-21 | -1.5247015374e-09 | ≈ 0 |
| ε⁻² | -4.1572479546e-08 | -5.2103636666e-09 | -3.1633333997e-08 | -9.5518440641e-09 | -4.1572479546e-08 | -5.2103636666e-09 | -3.3393497220e-08 | -9.5518440641e-09 |
| ε⁻¹ | +7.1720343058e-08 | -1.1568029558e-07 | +1.7040568995e-07 | -1.9808631497e-07 | +2.3727770212e-08 | -1.2169530263e-07 | +1.3287118433e-07 | -2.0911326302e-07 |
| ε⁰ | +8.9649010361e-09 | +1.3496761688e-07 | +2.4566148040e-07 | +9.4451661202e-07 | +6.4059047201e-08 | -2.0492968770e-09 | +4.2091312555e-07 | +7.0947463687e-07 |
| ε¹ | withheld | withheld | -2.1145087618e-06 | -1.0577160214e-06 | withheld | withheld | -1.7255829012e-06 | -1.0178171773e-07 |
<!-- /table:orders-authors_mu_mt -->

**1 TeV, μ² = 1 GeV²**

<!-- table:orders-authors_mu2_1 -->
| order | (a) raw 2Re | (a) raw 2Im | (b) raw 2Re | (b) raw 2Im | (a) exp 2Re | (a) exp 2Im | (b) exp 2Re | (b) exp 2Im |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| ε⁻⁴ | ≈ 0 | ≈ 0 | ≈ 0 | ≈ 0 | ≈ 0 | ≈ 0 | ≈ 0 | ≈ 0 |
| ε⁻³ | ≈ 0 | ≈ 0 | -1.5247015374e-09 | ≈ 0 | ≈ 0 | ≈ 0 | -1.5247015374e-09 | ≈ 0 |
| ε⁻² | -4.1572479546e-08 | -5.2103636666e-09 | -1.3430553738e-10 | -9.5518440641e-09 | -4.1572479546e-08 | -5.2103636666e-09 | -1.8944687608e-09 | -9.5518440641e-09 |
| ε⁻¹ | +9.3057218010e-07 | -8.0386428398e-09 | +4.9855180813e-07 | -7.5339398231e-10 | +8.8257960725e-07 | -1.4053649896e-08 | +4.9738076783e-07 | -1.1780342027e-08 |
| ε⁰ | -1.0344287830e-05 | +1.4129312926e-06 | -7.7846991662e-06 | +2.9984456918e-06 | -9.2977082152e-06 | +1.4001792751e-06 | -7.2096357997e-06 | +2.9912110230e-06 |
| ε¹ | withheld | withheld | +6.4089453634e-05 | -4.8805306774e-05 | withheld | withheld | +5.5434618662e-05 | -4.5346758445e-05 |
<!-- /table:orders-authors_mu2_1 -->

### Selections (raw, ε⁰)

<!-- table:selections -->
| selection | graphs | 500 GeV 2Re | 500 GeV 2Im | 1 TeV 2Re | 1 TeV 2Im |
|---|---:|---:|---:|---:|---:|
| incoming vertex, Abelian (Vq1-A) | 2 | -5.599657e-07 | +3.718685e-07 | -9.357842e-08 | -7.447926e-08 |
| incoming vertex, g g g (Vq1-NA) | 2 | -1.934597e-06 | -6.014209e-07 | -5.793608e-08 | -1.831940e-07 |
| gluon + ghost bubble chains (use only together) | 8 | +1.290203e-05 | +3.679943e-06 | +3.971760e-07 | +1.202190e-06 |
| all 12 (b) | 12 | +1.040747e-05 | +3.450390e-06 | +2.456615e-07 | +9.445166e-07 |
| open-top current (a), 11 | 11 | +2.546629e-06 | +9.808114e-07 | +8.964901e-09 | +1.349676e-07 |
| all 23 | 23 | +1.295410e-05 | +4.431202e-06 | +2.546264e-07 | +1.079484e-06 |
<!-- /table:selections -->

### Per graph (raw, ε⁰)

The table lists each graph's directed ID and name, its light sibling and its group.

- For class (a) it shows the open-top word of the one-loop current and a per-graph allowance: the graph's own refinement variations, doubled. This is empirical, like the total.
- For class (b) it shows the Born diagram, and the precision is binary64.
- The 2Re ε⁻² column shows the leading pole.
- The last column is route B against route A.

**500 GeV, μ = m_t**

<!-- table:graphs-500 -->
| directed ID | heavy | light sibling | group | top word / Born diagram | 2Re ε⁻² | 2Re ε⁰ | 2Im ε⁰ | allowance ε⁰ (2Re / 2Im) | route B − A, rel. |
|---|---|---|---|---|---:|---:|---:|---:|---:|
| `84760f20f1ca04d6d8216c8a6b457115` | D335 | D042 | a top current | `tn~H~ntb` | +0.000000e+00 | -4.001776e-06 | -6.379661e-07 | 7.52e-19 / 1.93e-19 | 3.19e-15 |
| `f5b3e91957441d4c4cd7e404563b395b` | D356 | D045 | a top current | `tH-n~ntb` | -1.951986e-07 | +7.860087e-07 | -9.493414e-07 | 9.37e-20 / 2.39e-19 | 8.08e-15 |
| `5253d51ba6efa4f4ee5e63c2385e7d03` | D372 | D048 | a top current | `tn~n-Htb` | -1.786443e-07 | +8.064503e-07 | -7.819337e-07 | 8.99e-20 / 2.22e-19 | 7.27e-15 |
| `5f88176a41c17e6d9a73379400ade584` | D613 | D125 | a top current | `ta~G~H~atb` | +1.360117e-08 | +1.692379e-06 | +1.960773e-06 | 5.78e-13 / 1.71e-12 | 5.55e-15 |
| `88285233738cad1d2cb1765d03069a04` | D621 | D126 | a top current | `ta~H~G~atb` | +1.486154e-08 | +2.027251e-06 | +2.040093e-06 | 7.29e-13 / 2.26e-12 | 5.94e-15 |
| `3bc144630d3121c95782c4adce204044` | D636 | D129 | a top current | `tG-a~H~atb` | -2.117266e-07 | -2.934314e-07 | +3.318527e-07 | 1.67e-19 / 1.52e-19 | 2.00e-14 |
| `7bb8aa3fdba9a4d5c3670de0568283d8` | D649 | D127 | a top current | `ta~H~a-Gtb` | -2.313465e-07 | -4.275331e-07 | +4.025974e-07 | 2.07e-19 / 1.58e-19 | 1.92e-14 |
| `3b33824367b376ff4e3457c95a0ad82e` | D683 | D143 | a top current | `tH-a~G~atb` | +7.229578e-09 | -3.122898e-07 | -2.673969e-07 | 6.50e-22 / 4.91e-21 | 2.22e-15 |
| `9d147ab484b81abb21bf1e4a129be06a` | D700 | D148 | a top current | `tH-a~a-Gtb` | -1.551025e-07 | +1.361120e-06 | -4.958198e-07 | 8.57e-20 / 5.90e-19 | 3.40e-15 |
| `c04e93587199ec711da7158946bd9bf8` | D716 | D155 | a top current | `ta~G~a-Htb` | +6.616456e-09 | -2.628336e-07 | -2.336752e-07 | 1.06e-21 / 5.62e-21 | 2.04e-15 |
| `6fc5e23075444865a69669d93ba997b0` | D722 | D158 | a top current | `tG-a~a-Htb` | -1.294536e-07 | +1.171283e-06 | -3.883710e-07 | 4.78e-20 / 4.05e-19 | 3.14e-15 |
| `99b5c0ca25b056bd716c76df2770385c` | D073 | D000 | b ghost bubble | H next to t | -1.084437e-08 | +1.689714e-07 | +9.322421e-09 | binary64 | 8.19e-17 |
| `b5b53cf4011a9bbfb14e9265b1cdce5e` | D079 | D001 | b ghost bubble | H next to t | -1.084437e-08 | +1.689714e-07 | +9.322421e-09 | binary64 | 8.19e-17 |
| `438146481cb4fd1de7a96e0da2bbad58` | D083 | D002 | b ghost bubble | H next to tbar | -9.924683e-09 | +1.546414e-07 | +8.531810e-09 | binary64 | 9.78e-17 |
| `beb9c18b22b483cf6606661eb63f7a4a` | D087 | D003 | b ghost bubble | H next to tbar | -9.924683e-09 | +1.546414e-07 | +8.531810e-09 | binary64 | 9.78e-17 |
| `b4c753f186f8a17fe99d46714b2bf9c6` | D174 | D012 | b gluon bubble | H next to t | -2.060430e-07 | +3.199367e-06 | +9.514015e-07 | binary64 | 6.53e-17 |
| `2d7dc1b6d66ebd978f2b7758bf6f38f6` | D180 | D013 | b gluon bubble | H next to t | -2.060430e-07 | +3.199367e-06 | +9.514015e-07 | binary64 | 6.53e-17 |
| `a6812e1d93a3198fe30903b40231ce72` | D190 | D015 | b gluon bubble | H next to tbar | -1.885690e-07 | +2.928037e-06 | +8.707156e-07 | binary64 | 5.68e-17 |
| `1a0577b5a3adadc710149d15d9a1dca2` | D194 | D016 | b gluon bubble | H next to tbar | -1.885690e-07 | +2.928037e-06 | +8.707156e-07 | binary64 | 5.68e-17 |
| `5df42ee28596529580a89f0c845a5950` | D283 | D030 | b incoming vertex nonabelian | H next to t | +6.506620e-08 | -1.010132e-06 | -3.140264e-07 | binary64 | 1.03e-16 |
| `89f7fef8d005e2b5a2cb3e7005c7cddc` | D300 | D035 | b incoming vertex nonabelian | H next to tbar | +5.954810e-08 | -9.244651e-07 | -2.873946e-07 | binary64 | 5.80e-17 |
| `1283fb139a086f81ab11720d8b9cc3ac` | D486 | D094 | b incoming vertex abelian | H next to t | +1.810125e-08 | -2.923809e-07 | +1.941677e-07 | binary64 | 2.28e-16 |
| `436d0da17f77b8f1eeb1419ed5ba1ae8` | D514 | D102 | b incoming vertex abelian | H next to tbar | +1.656613e-08 | -2.675848e-07 | +1.777008e-07 | binary64 | 1.44e-16 |
<!-- /table:graphs-500 -->

**1 TeV, μ = m_t**

<!-- table:graphs-1000 -->
| directed ID | heavy | light sibling | group | top word / Born diagram | 2Re ε⁻² | 2Re ε⁰ | 2Im ε⁰ | allowance ε⁰ (2Re / 2Im) | route B − A, rel. |
|---|---|---|---|---|---:|---:|---:|---:|---:|
| `84760f20f1ca04d6d8216c8a6b457115` | D335 | D042 | a top current | `tn~H~ntb` | +0.000000e+00 | -1.127049e-07 | -3.891373e-07 | 1.92e-17 / 2.91e-17 | 1.38e-15 |
| `f5b3e91957441d4c4cd7e404563b395b` | D356 | D045 | a top current | `tH-n~ntb` | -9.341436e-09 | +6.443615e-08 | +1.504052e-07 | 5.46e-21 / 1.34e-20 | 6.13e-16 |
| `5253d51ba6efa4f4ee5e63c2385e7d03` | D372 | D048 | a top current | `tn~n-Htb` | -1.124203e-08 | +7.980979e-08 | +1.396581e-07 | 6.53e-21 / 1.80e-20 | 9.03e-16 |
| `5f88176a41c17e6d9a73379400ade584` | D613 | D125 | a top current | `ta~G~H~atb` | +1.435387e-09 | -4.120698e-08 | +2.005952e-08 | 2.09e-12 / 3.32e-12 | 1.90e-13 |
| `88285233738cad1d2cb1765d03069a04` | D621 | D126 | a top current | `ta~H~G~atb` | +1.192717e-09 | -3.866519e-08 | +1.687074e-08 | 4.54e-13 / 6.57e-13 | 2.23e-13 |
| `3bc144630d3121c95782c4adce204044` | D636 | D129 | a top current | `tG-a~H~atb` | -1.332389e-08 | +2.648130e-08 | +1.477766e-07 | 7.06e-21 / 1.80e-20 | 1.92e-15 |
| `7bb8aa3fdba9a4d5c3670de0568283d8` | D649 | D127 | a top current | `ta~H~a-Gtb` | -1.107133e-08 | +2.629160e-08 | +1.396226e-07 | 5.88e-21 / 1.53e-20 | 1.67e-15 |
| `3b33824367b376ff4e3457c95a0ad82e` | D683 | D143 | a top current | `tH-a~G~atb` | +3.459791e-10 | -5.183688e-10 | -2.297968e-08 | 6.56e-22 / 9.35e-22 | 1.01e-15 |
| `9d147ab484b81abb21bf1e4a129be06a` | D700 | D148 | a top current | `tH-a~a-Gtb` | +3.521014e-10 | +7.912808e-10 | -2.308474e-08 | 2.71e-20 / 5.64e-20 | 3.24e-16 |
| `c04e93587199ec711da7158946bd9bf8` | D716 | D155 | a top current | `ta~G~a-Htb` | +4.163717e-10 | -2.291776e-09 | -3.176977e-08 | 9.91e-22 / 7.48e-22 | 1.41e-15 |
| `6fc5e23075444865a69669d93ba997b0` | D722 | D158 | a top current | `tG-a~a-Htb` | -3.363404e-10 | +6.541995e-09 | -1.245375e-08 | 2.96e-20 / 5.95e-20 | 1.79e-15 |
| `99b5c0ca25b056bd716c76df2770385c` | D073 | D000 | b ghost bubble | H next to t | -5.189687e-10 | +5.622923e-09 | +1.168908e-08 | binary64 | 4.33e-17 |
| `b5b53cf4011a9bbfb14e9265b1cdce5e` | D079 | D001 | b ghost bubble | H next to t | -5.189687e-10 | +5.622923e-09 | +1.168908e-08 | binary64 | 4.33e-17 |
| `438146481cb4fd1de7a96e0da2bbad58` | D083 | D002 | b ghost bubble | H next to tbar | -6.245575e-10 | +6.766958e-09 | +1.406733e-08 | binary64 | 9.07e-17 |
| `beb9c18b22b483cf6606661eb63f7a4a` | D087 | D003 | b ghost bubble | H next to tbar | -6.245575e-10 | +6.766958e-09 | +1.406733e-08 | binary64 | 9.07e-17 |
| `b4c753f186f8a17fe99d46714b2bf9c6` | D174 | D012 | b gluon bubble | H next to t | -9.860405e-09 | +8.450264e-08 | +2.611070e-07 | binary64 | 3.70e-17 |
| `2d7dc1b6d66ebd978f2b7758bf6f38f6` | D180 | D013 | b gluon bubble | H next to t | -9.860405e-09 | +8.450264e-08 | +2.611070e-07 | binary64 | 3.70e-17 |
| `a6812e1d93a3198fe30903b40231ce72` | D190 | D015 | b gluon bubble | H next to tbar | -1.186659e-08 | +1.016955e-07 | +3.142315e-07 | binary64 | 5.29e-17 |
| `1a0577b5a3adadc710149d15d9a1dca2` | D194 | D016 | b gluon bubble | H next to tbar | -1.186659e-08 | +1.016955e-07 | +3.142315e-07 | binary64 | 5.29e-17 |
| `5df42ee28596529580a89f0c845a5950` | D283 | D030 | b incoming vertex nonabelian | H next to t | +3.113812e-09 | -2.629324e-08 | -8.313930e-08 | binary64 | 4.53e-17 |
| `89f7fef8d005e2b5a2cb3e7005c7cddc` | D300 | D035 | b incoming vertex nonabelian | H next to tbar | +3.747345e-09 | -3.164284e-08 | -1.000547e-07 | binary64 | 9.18e-17 |
| `1283fb139a086f81ab11720d8b9cc3ac` | D486 | D094 | b incoming vertex abelian | H next to t | +3.288718e-09 | -4.246888e-08 | -3.380106e-08 | binary64 | 1.35e-16 |
| `436d0da17f77b8f1eeb1419ed5ba1ae8` | D514 | D102 | b incoming vertex abelian | H next to tbar | +3.957837e-09 | -5.110955e-08 | -4.067819e-08 | binary64 | 8.79e-17 |
<!-- /table:graphs-1000 -->

## Class (a): the corrected allowance

**The defect (fixed here).** The producer's assembly built the variation terms of the class (a) total from the un-doubled run totals ⟨B|M⟩. It then took a componentwise maximum of them with terms that were already doubled. Every variation term was therefore a factor 2 too small, and at ε⁻¹ and ε⁰ those terms dominate. The total allowance came out smaller than the largest single-graph allowance, which is the symptom the review noticed. Here every term is doubled.

**The result.**

- The corrected ε⁰ allowances are exactly 2 × the producer's quoted values. Check `E2` finds ratios between 1.99999999941 and 2.0000000021 over 32 values; the residual is the producer's binary64 differences of ~1e-6 numbers.
- They agree with the review's independent correction to 6e-10 (`E3`).
- A second path agrees to 1.8e-8 (`E1`): the same term formed graph by graph from the per-graph refinement runs, each doubled.
- The largest single-graph allowance is now 0.83 of the total.

**Definition.** The allowance is a componentwise maximum of the following terms, each in units of 2⟨B|M⟩:

- the signed grid (N44 − N34) plus contour (N34 λ4 − N34) variation;
- the N52 λ6 displacement;
- the box-range 3.6 displacement;
- route A − N44 route B;
- the light release's COLLIER and independent-ε¹ terms, propagated through |R_j|;
- at μ² = 1 GeV², the triangle transport of the μ = m_t grid + contour term.

The heavy variations are R times the light variations, with R common to all 11 graphs.

**What it is.** The allowance is empirical: it is internal convergence of one kernel family, not a rigorous bound. The independently measured agreement sits beside it in the next table:

- this package's |route A − route B| for the sum of the 11;
- the review's ratio route, as the maximum relative deviation per graph at ε⁻⁴…ε⁰.

<!-- table:allowance -->
| block, measure | allowance 2Re / 2Im (corrected) | producer quoted (×½) | dominant term | route A − route B, abs., raw (this package) | review ratio route, max rel. per graph ε⁻⁴…ε⁰ |
|---|---:|---:|---:|---:|---:|
| 500 GeV, μ = mₜ, raw | 1.31e-12 / 3.97e-12 | 6.54e-13 / 1.99e-12 | signed grid plus contour / signed grid plus contour | 1.56e-20 / 2.69e-20 | 2.27e-14 |
| 500 GeV, μ = mₜ, exp | 1.46e-12 / 4.23e-12 | 7.28e-13 / 2.12e-12 | signed grid plus contour / signed grid plus contour | — | 3.02e-14 |
| 500 GeV, μ² = 1 GeV², raw | 4.27e-12 / 8.60e-12 | 2.14e-12 / 4.30e-12 | triangle transported from mu mt / triangle transported from mu mt | 1.25e-19 / 7.16e-21 | 3.27e-15 |
| 500 GeV, μ² = 1 GeV², exp | 4.42e-12 / 8.86e-12 | 2.21e-12 / 4.43e-12 | triangle transported from mu mt / triangle transported from mu mt | — | 4.26e-15 |
| 1 TeV, μ = mₜ, raw | 2.55e-12 / 3.98e-12 | 1.27e-12 / 1.99e-12 | signed grid plus contour / signed grid plus contour | 9.85e-21 / 1.36e-20 | 2.23e-13 |
| 1 TeV, μ = mₜ, exp | 2.40e-12 / 4.81e-12 | 1.20e-12 / 2.40e-12 | signed grid plus contour / signed grid plus contour | — | 2.88e-13 |
| 1 TeV, μ² = 1 GeV², raw | 5.09e-12 / 1.87e-11 | 2.54e-12 / 9.37e-12 | triangle transported from mu mt / triangle transported from mu mt | 5.17e-21 / 6.59e-22 | 4.90e-14 |
| 1 TeV, μ² = 1 GeV², exp | 4.95e-12 / 1.96e-11 | 2.47e-12 / 9.78e-12 | triangle transported from mu mt / triangle transported from mu mt | — | 3.11e-13 |
<!-- /table:allowance -->

The terms at ε⁰ (raw) are:

<!-- table:terms -->
| raw ε⁰ (2Re / 2Im) | grid + contour | N52 λ6 | box range 3.6 | light COLLIER + indep. ε¹ through R | route A − N44 route B | triangle from μ = mₜ |
|---|---:|---:|---:|---:|---:|---:|
| 500 GeV, μ = mₜ | 1.31e-12 / 3.97e-12 | 2.66e-13 / 3.73e-13 | 1.39e-13 / 9.61e-13 | 3.95e-13 / 2.22e-13 | 1.52e-20 / 2.65e-20 | — |
| 500 GeV, μ² = 1 GeV² | 2.06e-12 / 6.55e-13 | 9.80e-14 / 1.27e-13 | 2.87e-13 / 1.44e-13 | 1.18e-12 / 2.51e-13 | 9.11e-20 / 5.57e-21 | 4.27e-12 / 8.60e-12 |
| 1 TeV, μ = mₜ | 2.55e-12 / 3.98e-12 | 4.45e-13 / 2.68e-13 | 9.42e-14 / 5.01e-13 | 4.12e-13 / 1.63e-13 | 9.85e-21 / 1.36e-20 | — |
| 1 TeV, μ² = 1 GeV² | 5.09e-12 / 1.08e-11 | 8.15e-13 / 4.30e-13 | 9.94e-13 / 4.05e-13 | 1.32e-12 / 1.74e-12 | 3.77e-21 / 8.21e-22 | 5.09e-12 / 1.87e-11 |
<!-- /table:terms -->

### The two 1 TeV soft boxes, propagated exactly with Π_t

The public soft-box check (`qqbar-bridge-soft-box-check`) found that the native one-loop ε¹ of the light soft boxes D125 and D126 at 1 TeV differs from an independent evaluation. Those two graphs are the siblings of the heavy D613 and D621.

Here the one-loop difference (native N44 − independent, ε⁻¹…ε¹) is multiplied by the exact Π_t, transported exactly to μ² = 1 GeV², and converted to exp. That replaces the producer's "same statement with Π_t" caveat. The same propagation with Π_l reproduces the public check's light shifts to 9.8e-7 (`S1`). The heavy shift is **at most 0.193 of the corrected allowance** (`S2`).

<!-- table:softbox -->
| 1 TeV, scale, measure | heavy shift 2Re / 2Im (Π_t) | light shift (Π_l, = public check) | corrected allowance | ratio |
|---|---:|---:|---:|---:|
| μ = mₜ, raw | +7.98e-14 / -7.37e-13 | +9.03e-14 / -7.22e-13 | 2.55e-12 / 3.98e-12 | 0.031 / 0.185 |
| μ = mₜ, exp | +2.93e-14 / -8.25e-13 | +3.97e-14 / -8.10e-13 | 2.40e-12 / 4.81e-12 | 0.012 / 0.172 |
| μ² = 1 GeV², raw | +9.84e-13 / +8.39e-13 | +9.95e-13 / +8.54e-13 | 5.09e-12 / 1.87e-11 | 0.193 / 0.045 |
| μ² = 1 GeV², exp | +9.34e-13 / +7.51e-13 | +9.44e-13 / +7.66e-13 | 4.95e-12 / 1.96e-11 | 0.189 / 0.038 |
<!-- /table:softbox -->

## Class (b): precision

**Route agreement.** Route B (R × the public closed-form light sibling) agrees with route A to **2.3e-16** per graph (288 values, `V1b`). The review's independent Feynman-rules evaluation agrees to **2.2e-15** per graph. Class (b) is therefore quoted at δ = max(|A − B|, 3e-15 × the largest physical coefficient): about 2e-15 relative, the binary64 precision of the inputs.

**Mass sensitivity.** The 1 TeV mass sensitivity (item 7 above) comes on top of δ and is quoted separately:

- 5.6e-23 / 9.4e-23 GeV⁻² through Π_t;
- 9.5e-22 / 4.1e-22 GeV⁻² through the light siblings.

**Earlier statements superseded.** The producer's "binary64-limited, ~1e-14" and the native route C's 2e-8 deviation do not describe this class. The 2e-8 is the native kernel defect described below.

**Identities.** The class satisfies two exact pole identities and a Coulomb-phase identity:

- `I1`: 2Re ε⁻³ of the 12 = −(4/9) Born/(16π²)², and 2Re ε⁻² of the 8 bubble chains = −(40/3) Born/(16π²)². Both hold to 1.1e-15.
- `I2`: 2Im ε⁻² of class (a) / 2Re ε⁻³ of class (b) = π/v_rel, where v_rel = 2β/(1+β²) is the t t̄ relative velocity. This holds to 1.3e-12. With β alone in place of v_rel the ratio misses by 49 % (control `coulomb_with_beta`).

## Corrections to the producer's diagnoses

### 1. Native discrepancy: a branch-cut defect, not slow convergence

The producer attributed the 2e-8 deviation of route C to slow convergence of the public fresh massive-bubble kernel. It is a **branch-cut defect** in `Sectorized.kernels` of the public `benchmarks/gg-factorized-top-current/sectors.py`:

- The contour deformation makes Im Q ≤ 0 analytically.
- At nodes next to the seam where Re Q < 0, Im Q rounds to ≥ 0.
- At those nodes `np.log(Q)` returns the +iπ sheet instead of −iπ.

That puts a few nodes next to the seam on the wrong sheet at every quadrature order. The error therefore shrinks only as their total quadrature weight shrinks, which looks like slow convergence (the producer saw 2.3e-8, 1.5e-8, 1.0e-8 at N = 80, 160, 320).

**The fix.** It takes the logarithm on the causal side: `np.log(np.where(Q.imag >= 0, conj(Q), Q))`. With the fix, at N = 80 already:

- route C agrees with route A to **≤ 5.4e-13** over all 23 graphs and 4 blocks (`X1`, 508 values);
- without it, every run misses by > 5.8e-9 (`X2`).

<!-- table:native -->
| class | event | logarithm | values | max rel. | ε⁻² | ε⁻¹ | ε⁰ | ε¹ | nodes with Re Q < 0, Im Q ≥ 0 | wall (s) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| a | 500 GeV | corrected | 110 | 1.48e-14 | 3.84e-15 | 1.06e-14 | 1.48e-14 | — | 16 | 2.4 |
| a | 500 GeV | public sectors.py | 110 | 7.32e-09 | 3.84e-15 | 7.32e-09 | 6.34e-09 | — | — | 2.5 |
| a | 1 TeV | corrected | 110 | 5.37e-13 | 7.90e-16 | 3.67e-15 | 5.37e-13 | — | 24 | 2.4 |
| a | 1 TeV | public sectors.py | 110 | 5.81e-09 | 7.90e-16 | 2.04e-09 | 5.81e-09 | — | — | 2.3 |
| b | 500 GeV | corrected | 144 | 5.25e-14 | 8.68e-15 | 2.71e-14 | 4.32e-14 | 5.25e-14 | 32 | 12.1 |
| b | 500 GeV | public sectors.py | 144 | 1.73e-08 | 2.46e-09 | 8.96e-09 | 1.51e-08 | 1.73e-08 | — | 12.2 |
| b | 1 TeV | corrected | 144 | 4.35e-14 | 1.82e-15 | 7.26e-15 | 2.05e-14 | 4.35e-14 | 48 | 12.6 |
| b | 1 TeV | public sectors.py | 144 | 2.15e-08 | 5.39e-10 | 3.23e-09 | 1.00e-08 | 2.15e-08 | — | 12.9 |
<!-- /table:native -->

**The private patches.** Both are shipped here, under [`native/`](native); `benchmarks/gg-factorized-top-current` is **not** edited.

- [`native/heavy_blocks.py`](native/heavy_blocks.py) is the producer's block-label patch: a closed top-only block is driven as a trace.
- [`native/causal_log.py`](native/causal_log.py) is a verbatim copy of `Sectorized.kernels` (public `sectors.py`, sha256 `e0f6a7f3…`) with exactly two lines changed, both marked `# CAUSAL`. It is applied by monkeypatching at run time.

**Scope.** No central value here uses route C. Other users of the kernel were assessed after this release; see the correction note at the top.

### 2. The scale-transport miss: two stored soft-box kernels, not binary64 rounding

The producer's check V4 missed its 1e-14 threshold by 1.5e-13 and was attributed to binary64 round-off over 2 ln(μ'²/μ²) = −20.6. Exact decimal transport of the stored values shows it is **not round-off**:

- All 12 class (b) graphs transport to 1.4e-16 (`T1`).
- The 11 class (a) graphs at 500 GeV and 9 of them at 1 TeV transport to 6.6e-15 (`T2`).
- Only D613 and D621 at 1 TeV miss, at 3.2e-13 and 4.1e-13 (`T3`).

The cause is the stored public light siblings D125 and D126 at 1 TeV, the two soft boxes, whose kernels come from the public soft-box runs:

- Their ε⁻² pole must be scale independent, because class (a) has no ε⁻⁴ or ε⁻³.
- It nevertheless differs between the two stored scales by **9.8e-13** and **1.28e-12 relative** (3.1e-21 and 3.4e-21 GeV⁻²).
- The other light graphs differ by at most 8.8e-15.

The heavy graphs inherit the mismatch through R. In absolute terms it is ~1e-9 of the class (a) allowance.

<!-- table:transport -->
| scale transport μ = mₜ → μ² = 1 GeV² (decimal arithmetic on the stored values) | max relative residual |
|---|---:|
| 12 class (b) graphs, both events, raw and exp, ε⁻⁴…ε¹ | 1.38e-16 |
| class (a): 11 graphs at 500 GeV and 9 at 1 TeV, ε⁻⁴…ε⁰ | 6.62e-15 |
| class (a): D613 (sibling D125) at 1 TeV | 3.16e-13 |
| class (a): D621 (sibling D126) at 1 TeV | 4.06e-13 |
| public light D125 at 1 TeV: ε⁻² at μ = mₜ minus μ² = 1 (relative) | 9.81e-13 |
| public light D126 at 1 TeV: same | 1.28e-12 |
| the other public light graphs (both events): same | 8.81e-15 |
<!-- /table:transport -->

## Calibrations: what each constrains

| calibration | what it constrains | what it does not constrain |
|---|---|---|
| `P1`–`P5` (Π_t internal: quadrature, UV pole, optical theorem, massless limit, producer's Π_t) | Π_t itself, to 60 digits (P5: to binary64 storage) | anything outside the bubble |
| `C1` Π_t × e^{γ_E ε} vs the public massive vacuum polarisation P_h_s (`double_heavy_double_virtual`), 8 values, 6.0e-16 | Π_t at ε⁻¹…ε² in an independent public implementation, both events | the one-loop factors K_G; the sibling map |
| `C2` 2Π_t² Born vs the public double-heavy class of two top bubbles, 6 values, 7.2e-16 | Π_t² normalisation and the Born; the two double-top chains of that public class only | the sign of Π_t (squared away); all 23 one-loop factors |
| `C3` n_l n_h total (producer and review only; **not re-run here**: its closed-Higgs part is rebuilt from the public double-heavy helicity currents, which this standard-library package does not port) | Π_t × Π_l in the four mixed-bubble chains D140, D149, D154, D159 plus the closed-Higgs triangle | the one-loop current T1, the incoming vertex Vq1, and the gluon and ghost bubbles Bg and Bgh: i.e. every one-loop factor of the 23 |
| `V1a`/`V1b` route B vs route A | the substitution Π_l → Π_t, the 23 sibling assignments, the Born-diagram assignment and the transcription of the producer's values | the one-loop factors themselves: they are the public light releases' (externally checked there, against MadLoop/COLLIER), inherited not re-tested |
| `V1c` the native light run as route-B input | the same, with the public native light values (5.8e-14) | as above |
| `X1` native route C with the fix | an evaluation of Π_t independent of the log-moment closed form, through the public engine | class (a)'s one-loop current: route C uses the same stored N44 kernels |
| `I1`, `I2` pole and Coulomb identities | the ε⁻³ and ε⁻² poles, the colour factors and the t t̄ threshold phase | finite parts (ε⁻¹, ε⁰) |
| review (independent) | class (b) by its own Feynman rules to 2.2e-15; class (a) by a ratio route; D700/D722 directly at ε¹ | class (a) ε¹ of the other 9 graphs |

## Census and route records

[`census.py`](census.py) is a standard-library port of the producer's census. It uses the public block classifier `qqbar-bridge-partners/census_partners.py` and classifies the 156 single-heavy routes shipped in [`fixtures/routes-single-heavy.json.gz`](fixtures):

| bucket | graphs |
|---|---:|
| top-bubble chains on the s-channel gluon (this release) | 23 |
| closed-Higgs (the top loop is the closed Higgs triangle, or another factorised piece) | 77 |
| coupled (the top loop shares propagators or vertices with the second loop) | 56 |

The census maps each chain one to one onto a published light sibling: the public 11 and 12. It reproduces the producer's 23 directed IDs and sibling map exactly (`K_census`). It rejects three negative-control routes injected into the class, each for its stated reason:

- D074: closed-Higgs, other-factorised;
- D185: coupled;
- D680: two top loops, not single-heavy.

The 156 route records (edges, vertices, weights and directed IDs) are pinned here. The 728-route inventory they come from is private, pinned only by sha256 and trace counts, and under audit.

## Checks of `results.json`

Every check compares numbers and can fail. Its count is the number of values it compares.

<!-- table:checks -->
| check | values compared | measured | threshold | result | what it compares |
|---|---:|---|---|---|---|
| `K_census` | 156 | 156 routes: {'closed-Higgs': 77, 'coupled': 56, 'top-bubble chain on the s-channel gluon': 23} | 156 = 23 chains + 77 closed-Higgs + 56 coupled; siblings = public 11 + 12; ids = producer's | pass | classification of the 156 shipped route records; one-to-one light-sibling map onto the public 11 and 12; same 23 ids and siblings as the producer |
| `P1_pi_t_quadrature` | 36 | 9.15e-54 | 1.00e-40 | pass | tanh-sinh step 1/32 vs 1/64, every Laurent coefficient eps^-1..eps^7, 4 blocks (relative) |
| `P2_pi_poles` | 8 | 9.47e-60 | 1.00e-45 | pass | pi_t[-1] = pi_l[-1] = -(4/3) T_F/(16 pi^2) exactly (UV pole is mass independent) |
| `P3_pi_t_absorptive_part` | 4 | 1.69e-59 | 1.00e-45 | pass | Im pi_t[0] = -pi beta (3 - beta^2)/(3 (16 pi^2)) (optical theorem, T_F = 1/2) |
| `P4_pi_t_massless_limit` | 8 | 1.83e-36 | 1.00e-30 | pass | pi_t(m^2 = 1e-36 s) reproduces the closed-form massless pi_l, eps^-1..eps^3, mu^2 = 1 (tests Gamma expansions and i0 together) |
| `P5_pi_t_vs_producer` | 20 | 8.62e-17 | 2.00e-15 | pass | this package's pi_t vs the producer's (mpmath, hypergeometric form), eps^-1..eps^3, 4 blocks (binary64 storage) |
| `C1_pi_t_vs_public_P_h_s` | 8 | 5.97e-16 | 1.00e-12 | pass | pi_t x exp(gamma_E eps) vs the public massive vacuum polarisation P_h_s (double_heavy_double_virtual), eps^-1..eps^2, both events at the fixture's mu^2 |
| `C2_two_top_bubbles_vs_public` | 6 | 7.19e-16 | 1.00e-10 | pass | 2 pi_t^2 Born x exp(2 gamma_E eps) vs the public double-heavy class two_vacuum_chain_open_H_2_graphs, eps^-2..eps^0, both events (relative to the largest public coefficient) |
| `V1a_route_B_vs_A_class_a` | 220 | 2.23e-13 | 1.00e-12 | pass | class (a): R x public light per-graph value vs the producer's pi_t x re-sewn current, eps^-4..eps^0, 11 graphs x 4 blocks (relative to the graph's largest coefficient) |
| `V1b_route_B_vs_A_class_b` | 288 | 2.28e-16 | 1.00e-14 | pass | class (b): R x public light closed form (qqbar-bridge-partners run-analytic) vs the producer's pi_t x closed-form factor, eps^-4..eps^1, 12 graphs x 4 blocks; tests pi_t, R, the sibling map and the Born assignment |
| `V1c_route_B_native_light_vs_A_class_b` | 288 | 5.78e-14 | 1.00e-13 | pass | class (b): the same with the public NATIVE light per-graph values (limited by their own binary64 precision) |
| `E1_allowance_two_paths` | 80 | 1.81e-08 | 1.00e-06 | pass | class (a) total allowance: signed grid+contour term from the run totals (x2) equals the same term from the per-graph refinement runs doubled graph by graph and summed, eps^-4..eps^0 (relative to the block's largest term; binary64 run totals limit the agreement to ~1e-8; fails by a factor 2 with the producer's defect) |
| `E2_correction_is_exactly_2` | 32 | 1.9999999994e+00 – 2.0000000021e+00 | 1.99999999 – 2.00000001 | pass | corrected / producer-quoted class (a) total allowance at eps^-1 and eps^0, 2Re and 2Im, 8 blocks: the defect is a pure factor 2 (dominant terms are the doubled variations); the producer formed the variations as binary64 differences of ~1e-6 numbers, so agreement is ~1e-9, not 1e-16 |
| `E3_allowance_vs_review` | 16 | 6.04e-10 | 1.00e-08 | pass | corrected class (a) eps^0 total allowances equal the independent review's corrected values (8 blocks x 2 components) |
| `S1_soft_box_light_shift_vs_public` | 8 | 9.77e-07 | 1.00e-06 | pass | the same propagation with pi_l reproduces the public soft-box check's 'native - substituted' shifts (2 scales x 2 measures x 2 components; validates the propagation code) |
| `S2_soft_box_heavy_shift_inside_allowance` | 8 | 1.93e-01 | 1.00e+00 | pass | exact pi_t x (native N44 - independent) one-loop difference of the two 1 TeV soft boxes (heavy D613, D621), eps^0, as a fraction of the corrected class (a) total allowance |
| `I1_uv_ir_pole_identities` | 8 | 1.14e-15 | 1.00e-14 | pass | 2Re eps^-3 of the 12 = -(4/9) Born/(16pi^2)^2 (Abelian vertex double pole x top-bubble UV pole) and 2Re eps^-2 of the 8 gluon+ghost chains = -(40/3) Born/(16pi^2)^2 (Z3 poles), 4 blocks |
| `I2_coulomb_phase_identity` | 8 | 1.27e-12 | 5.00e-12 | pass | 2Im eps^-2 of the 11 / 2Re eps^-3 of the 12 = pi / v_rel, v_rel = 2 beta/(1 + beta^2) the t tbar relative velocity (colour-octet Coulomb phase), 2 events x 2 scales x 2 measures |
| `T1_scale_transport_class_b` | 288 | 1.38e-16 | 1.00e-14 | pass | class (b): mu = m_t values x (1/m_t^2)^{2 eps} = mu^2 = 1 values, 12 graphs x 2 events x 2 measures, eps^-4..eps^1 |
| `T2_scale_transport_class_a_except_1TeV_soft_boxes` | 200 | 6.62e-15 | 1.00e-14 | pass | class (a): the same test for the 11 graphs at 500 GeV and 9 at 1 TeV, eps^-4..eps^0 |
| `T3_1TeV_soft_boxes_traced_to_stored_light_values` | 20 | heavy D613 D621 transport max rel 4.06e-13, light D125 D126 eps-2 min rel 9.81e-13, other light graphs eps-2 max rel 8.81e-15 | soft boxes > 100 x others | pass | heavy D613/D621 at 1 TeV miss the transport test (T2 threshold 1e-14); the stored public light siblings D125/D126 at 1 TeV already differ between the two scales at the scale-independent eps^-2 pole, > 100 times more than the other light graphs (D042 skipped: its eps^-2 vanishes) |
| `X1_native_with_causal_log_fix` | 508 | 5.37e-13 | 1.00e-12 | pass | native route C (public block drivers, fresh massive-bubble kernel N = 80, corrected logarithm) vs route A, 23 graphs x 4 blocks (class a eps^-4..eps^0, class b eps^-4..eps^1) |
| `X2_native_without_fix_shows_the_defect` | 508 | 5.81e-09 | >1e-9 expected | pass | the same runs with the public sectors.py: every run misses route A by > 1e-9 (largest 2e-8), the branch-cut defect |
<!-- /table:checks -->

## Negative controls

Each control is `build.compute(name)`: one deliberate mutation of the release computation, which must fail the named checks. `verify.py` re-runs all of them and regenerates [`controls.json`](controls.json) byte for byte.

<!-- table:controls -->
| control | mutation | must fail | observed | result |
|---|---|---|---|---|
| `census_inject_closed_higgs` | add D074 (a closed-Higgs route, other-factorised) to the class | `K_census` | K_census: D074: not an s-channel chain (other-factorised) (threshold class of 23 with unique light siblings) | fails as stated |
| `census_inject_coupled` | add D185 (a coupled route) to the class | `K_census` | K_census: D185: not an s-channel chain (coupled) (threshold class of 23 with unique light siblings) | fails as stated |
| `census_inject_double_heavy` | add D680 (two top loops; not single-heavy) to the class | `K_census` | K_census: D680: not single-heavy n_l^0 (light0_top2_ghost0) (threshold class of 23 with unique light siblings) | fails as stated |
| `swap_light_siblings` | exchange the light siblings of the two Abelian incoming-vertex graphs | `V1b_route_B_vs_A_class_b` | V1b_route_B_vs_A_class_b: 2.03e-01 (threshold 1e-14) | fails as stated |
| `pi_loop_sign` | drop the fermion-loop sign of pi_t | `C1_pi_t_vs_public_P_h_s`, `V1a_route_B_vs_A_class_a`, `V1b_route_B_vs_A_class_b` | C1_pi_t_vs_public_P_h_s: 2.00e+00 (threshold 1e-12); V1a_route_B_vs_A_class_a: 2.00e+00 (threshold 1e-12); V1b_route_B_vs_A_class_b: 2.00e+00 (threshold 1e-14) | fails as stated |
| `pi_wrong_i0` | pi_t on the -i0 sheet (wrong Feynman prescription) | `P3_pi_t_absorptive_part`, `C1_pi_t_vs_public_P_h_s`, `C2_two_top_bubbles_vs_public`, `V1a_route_B_vs_A_class_a` | P3_pi_t_absorptive_part: 2.00e+00 (threshold 1e-45); C1_pi_t_vs_public_P_h_s: 1.78e+00 (threshold 1e-12); C2_two_top_bubbles_vs_public: 1.71e+00 (threshold 1e-10); V1a_route_B_vs_A_class_a: 2.39e+00 (threshold 1e-12) | fails as stated |
| `pi_massless` | massless bubble (m^2 = 1e-40 s) in place of the top bubble | `C1_pi_t_vs_public_P_h_s`, `V1a_route_B_vs_A_class_a`, `V1b_route_B_vs_A_class_b` | C1_pi_t_vs_public_P_h_s: 3.21e-01 (threshold 1e-12); V1a_route_B_vs_A_class_a: 9.79e-01 (threshold 1e-12); V1b_route_B_vs_A_class_b: 1.01e+00 (threshold 1e-14) | fails as stated |
| `coarse_quadrature` | tanh-sinh step 1/2 in the second pi_t evaluation | `P1_pi_t_quadrature` | P1_pi_t_quadrature: 1.80e-03 (threshold 1e-40) | fails as stated |
| `undoubled_error_terms` | the producer's defect: class (a) variation terms from un-doubled totals | `E1_allowance_two_paths`, `E2_correction_is_exactly_2`, `E3_allowance_vs_review` | E1_allowance_two_paths: 5.00e-01 (threshold 1e-06); E2_correction_is_exactly_2: [1, 1] (threshold [1.99999999, 2.00000001]); E3_allowance_vs_review: 5.00e-01 (threshold 1e-08) | fails as stated |
| `transport_wrong_sign` | scale transport with (mu^2)^{-2 eps} | `T1_scale_transport_class_b`, `T2_scale_transport_class_a_except_1TeV_soft_boxes` | T1_scale_transport_class_b: 1.73e+00 (threshold 1e-14); T2_scale_transport_class_a_except_1TeV_soft_boxes: 3.26e+00 (threshold 1e-14) | fails as stated |
| `gluon_without_ghost` | the gluon-bubble chains without their ghost partners | `I1_uv_ir_pole_identities` | I1_uv_ir_pole_identities: 5.00e-02 (threshold 1e-14) | fails as stated |
| `coulomb_with_beta` | Coulomb ratio with the top velocity beta instead of v_rel = 2 beta/(1 + beta^2) | `I2_coulomb_phase_identity` | I2_coulomb_phase_identity: 4.90e-01 (threshold 5e-12) | fails as stated |
| `soft_box_pi_swapped` | pi_t in place of pi_l in the soft-box propagation | `S1_soft_box_light_shift_vs_public` | S1_soft_box_light_shift_vs_public: 2.63e-01 (threshold 1e-06) | fails as stated |
| `native_without_fix` | the public-logarithm native runs in place of the corrected ones | `X1_native_with_causal_log_fix` | X1_native_with_causal_log_fix: 2.15e-08 (threshold 1e-12) | fails as stated |
| `native_fix_in_both` | the corrected native runs in place of the public-logarithm ones | `X2_native_without_fix_shows_the_defect` | X2_native_without_fix_shows_the_defect: 1.48e-14 (threshold >1e-9 expected) | fails as stated |
<!-- /table:controls -->

Two checks have no control of their own, though both can fail on their numbers:

- `S2`: the heavy soft-box shift is 0.19 of the allowance, and even the producer's halved allowance would pass it.
- `T3`: it would fail if the soft-box mismatch were not singled out by a factor 100.

`verify.py --self-test` adds 15 corruptions of `results.json`, `README.md`, `controls.json` and `provenance.json`. They include a class (a) ε¹ leaking into a graph, a selection or the README, and the producer's halved allowance. Each must be rejected by the named section.

## Reproduce

From the repository root or this directory, with the Python standard library only (no uv, numpy, mpmath, licence or private state):

```
python -B benchmarks/qqbar-heavy-bubble-chains/verify.py               # 11 sections, about 16 s
python -B benchmarks/qqbar-heavy-bubble-chains/verify.py --self-test   # also 15 corruptions, about 16 s
python -B benchmarks/qqbar-heavy-bubble-chains/build.py --check        # results.json only, about 1.5 s
python -B benchmarks/qqbar-heavy-bubble-chains/tables.py               # README tables (no write)
```

`verify.py` checks the following:

- the sha256 of every package file and of the 16 pinned public inputs (`provenance.json`);
- that `build.py` regenerates `results.json` byte for byte;
- the census, the withheld orders, the sums, the exp conversion, the allowances and the zeros;
- that the controls fail as stated;
- that every README table regenerates.

The native cross-check (optional) needs numpy, sympy and mpmath for the public engine:

```
python -B native/run_native.py {a|b} {archived|authors} [--causal] --out RUN.json
```

Without `--causal` it runs `benchmarks/gg-factorized-top-current/sectors.py` as found. Since the fix of 10 December 2026 that is the corrected routine, so X2 is reproduced only with the pre-fix file (see the note at the top). `fixtures/native-crosscheck.json.gz` holds the eight runs used here.

Costs are recorded in [`costs.json`](costs.json):

| step | cost |
|---|---|
| `build.py` | 1.4 s |
| `verify.py` | ~16 s, of which 13 s is the 15 controls; < 30 MB |
| one native run | 2.4 s (class a) or 12–13 s (class b); < 80 MB |
| the producer's full rerun | 133 s, 83 MB |

Each figure is single-threaded on a shared host.

## Gate-by-gate status

| gate | status |
|---|---|
| 1. assembly bug fixed; corrected allowances; exact heavy soft-box propagation | **met**: allowances doubled, = 2 × quoted, = review to 6e-10; soft boxes at most 0.193 of the allowance, recomputed with Π_t |
| 2. class (a) through ε⁰; ε¹ withheld for the unvalidated graphs and the sum | **met**: ε¹ withheld for all 11, including D700 and D722 (optional; review-only validation, not regenerable here) |
| 3. private patches shipped; public package not edited; native with and without the fix | **met**: `native/heavy_blocks.py`, `native/causal_log.py`; 5.4e-13 with the fix, 5.8e-9…2.1e-8 without; no central value uses it |
| 4. the producer's two diagnoses corrected; class (b) at its true precision | **met**: branch cut (not convergence); soft-box kernels (not round-off); class (b) δ ~2e-15 relative plus the stated 1 TeV mass sensitivity |
| 5. portable: route records, stdlib verifier, negative controls, counted checks | **met**, with one limit: the central values (route A) enter as fixtures, reproduced by route B (2.2e-13 / 2.3e-16) and natively; the 728-route inventory is private |
| 6. disclosures | **met**: [Read this first](#read-this-first) and [Calibrations](#calibrations-what-each-constrains) |

## Not established

- **Gauge independence.** It does not hold for the 23, or for any sub-selection.
- **Any value for the rest of the cell.** This covers the other 133 single-heavy graphs and the 477 pure-gauge graphs; no cell total is formed.
- **The parent census.** It is private and under audit.
- **Class (a) at ε¹.** It is withheld. It needs the one-loop current at ε², which has no independent check.
- **An independent check of the class (a) finite part.** No check is independent of the public N44 one-loop kernels; the public light release's external checks of the same current are the only ones.
- **The class (a) allowances as rigorous bounds.** They are empirical.
- **`C3`.** It was not re-run here.
- **UV renormalisation.** It is not included.
- **Other users of the public massive-bubble kernel.** Not assessed by this package. Assessed afterwards (10 December 2026): of the public packages `gg-single-heavy-open-current` was affected, and through it the 61-route union of `gg-single-heavy-gluon-ghost`; see the note at the top.
