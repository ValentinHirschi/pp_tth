# 23-graph light-bubble bridge union in $q\bar q\to t\bar tH$ (bare, Feynman gauge, per unit n_l)

This package adds two released sets of directed two-loop graphs with one closed massless quark bubble on the time-like s-channel gluon:

| Summand | Graphs (one / five flavours) | Public source (pinned) |
|---|---|---|
| **11**: light bubble × one-loop open top current (`Vq0 \| Bq \| T1`) | 11 / 55 | [`qqbar-bridge-top-current`](../qqbar-bridge-top-current) at `aca4b4de1f528d5dcd025afe086e129dd385aac5`, `results.json` SHA-256 `d8f009e4…a5fe37` |
| **12**: incoming-vertex (2 Abelian, 2 g g g) and gluon/ghost s-channel bubble partners | 12 / 60 | [`qqbar-bridge-partners`](../qqbar-bridge-partners) at `f2ffd52a98a7f3e8c03cdc203a2d23f6a476b420`, `results.json` SHA-256 `005f5985…d78f3f06` |
| **23** = 11 + 12 (this package) | **23 / 115** unique directed IDs | rebuilt here from the signed public numbers only |

Exact byte copies of the public inputs are in [`inputs/`](inputs) with their commits, paths, SHA-256 and Git blob IDs in [`pins.json`](pins.json). Nothing was taken from the producers' draft combinations. The orientation values printed in the partner README for the producer dry run are not used. The public 23 reproduces them at 500 GeV, μ = mₜ, raw, to every printed digit.

## Observable and conventions

The observable is $2\sum_{h,c}B^*M_2$ per closed massless flavour, given as 2Re and 2Im in **GeV⁻²**. It is summed over the 16 helicities and explicit SU(3) colours with no initial-state averages. Both inputs use the ’t Hooft–Veltman scheme, **bare** (no counterterms, no LSZ), **Feynman gauge**, a +i0 prescription and $g_s=|g_{Htt}|=1$. The raw measure is $(i/16\pi^2)(\mu^2)^\epsilon\,d^Dk/(i\pi^{D/2})$ per loop, and exp = raw × e^{2γ_E ε}. There are two events, the archived 500 GeV point ($m_t=173.3$) and the authors’ 1 TeV point. Each is evaluated at two scales (μ = mₜ and μ² = 1 GeV²) and in both measures, giving 8 blocks. The union is formed on the common regulator interval **ε⁻⁴ … ε⁰**. The 12 also store ε¹, but the 11 do not, and it is not needed.

**Common input convention.** Both inputs use the same binary64 four-vectors and masses, identical bit for bit. At 1 TeV these are $m_t=175.00000000000017$ and μ² = 30625.00000000006 = $m_t^2$ in binary64. The Born sums are also identical: 1.5537364205145282e−3 and 8.55473995338834e−5 GeV⁻². The 12’s README quantifies the alternative readings (exact 175, 30625), which change the result by ≤ 1e−21 GeV⁻².

The 11’s `results.json` declares the observable but not the gauge, measure or +i0 (those are in its README). [`union23.py`](union23.py) therefore **measures** them from the public numbers:

| Convention | Measured on the public 11 (and 12) | Result |
|---|---|---|
| Born, unit couplings, helicity/colour sum | Born recomputed from the stored momenta with independent 4-d Dirac traces, colour factor 2 ([`recheck.py`](recheck.py)) | 8.9e−16 / 0 relative at 500 GeV / 1 TeV, both sets |
| Conjugation and absorptive branch (12) | $2\mathrm{Im}[\epsilon^{-2}]/(2\pi\,2\mathrm{Re}[\epsilon^{-3}])$ from the shared $(-s-i0)^{-2\epsilon}$ | 1 − 1e−13 … 1 + 1e−13 in all 8 blocks |
| Same orientation and normalisation in 11 and 12 | $2\mathrm{Im}_{11}[\epsilon^{-2}]\,/\,(\pi/v_{t\bar t}\cdot 2\mathrm{Re}_{12}[\epsilon^{-3}])$: Coulomb phase of the octet $t\bar t$ pair against the incoming-vertex double pole, both multiplying Π_q[−1] and the same Born | 1 to ≤ 1.3e−12 in all 8 blocks. Conjugation gives −1 and a factor of five gives 5, so both are rejected |
| Measure | exp = raw × e^{2γ_E ε} and raw(μ²) = (μ²)^{2ε} raw(1 GeV²), applied to the 11’s own numbers within its errors | pass (largest residual 0.024 × tolerance) |
| Scale | μ² identical to the 12. The μ = mₜ value is the binary64 square of the shipped $m_t$ | exact |
| Flavour | 11: shipped five-flavour total = 5 × one exactly; its direct 55-graph sum differs by ≤ 4.3e−19. 12: direct 60-graph total = 5 × one to ≤ 4.5e−20. Both residuals are added to the n_l = 5 uncertainty | pass |
| Graph content | 11 per-graph series add to the published totals in all 8 blocks. Names match the census | pass |
| Gauge | Feynman gauge is declared in both READMEs. The 11’s non-zero longitudinal C_A residual of the full set (0.049 relative) is the expected signature of a fixed-gauge subset | recorded |

## Results (ε⁰, GeV⁻²)

Per unit n_l, raw measure. Full tables for both measures, n_l = 5 and all orders are in [`tables.md`](tables.md). The machine-readable values are in [`results.json`](results.json) under `values.<event>|<scale>.<raw|exp>.<unit_nl|nl5>`.

| Event, scale | 11 | 12 | **23** |
|---|---|---|---|
| 500 GeV, μ = mₜ, 2Re | +2.0401887428e−6 | +1.0496177403e−5 | **+1.2536366146e−5 ± 1.15e−12** |
| 500 GeV, μ = mₜ, 2Im | +4.2188718619e−6 | +7.5105101644e−6 | **+1.1729382026e−5 ± 3.80e−12** |
| 500 GeV, μ² = 1, 2Re | −2.6657569838e−4 | −1.1821875003e−4 | **−3.8479444841e−4 ± 4.11e−12** |
| 500 GeV, μ² = 1, 2Im | +5.9330123442e−6 | +5.4021971172e−5 | **+5.9954983517e−5 ± 8.43e−12** |
| 1 TeV, μ = mₜ, 2Re | −1.8843214371e−9 | +2.1576974989e−7 | **+2.1388542846e−7 ± 2.59e−12** |
| 1 TeV, μ = mₜ, 2Im | +1.5817875035e−7 | +9.8721039633e−7 | **+1.1453891467e−6 ± 3.84e−12** |
| 1 TeV, μ² = 1, 2Re | −1.0534796159e−5 | −7.8873080974e−6 | **−1.8422104256e−5 ± 5.13e−12** |
| 1 TeV, μ² = 1, 2Im | +1.4297243936e−6 | +3.0080703073e−6 | **+4.4377947009e−6 ± 1.86e−11** |

At n_l = 5 every entry is five times these, up to the published direct-sum residuals, which are included in the n_l = 5 uncertainty.

## Uncertainty

Each component (2Re, 2Im), order, block and measure gets

  **δ₂₃ = δ₁₁ (modelled_absolute_error) + δ₁₂ (δ) + ½ ulp(sum)**,

accumulated with `fsum` and moved one ulp up so it is never below the exact sum of its terms. δ₁₁ is the 11’s own modelled error. It is checked to be ≥ every listed term, including the **triangle scale-transport envelope**: at 500 GeV, μ² = 1 GeV², the finite 2Im carries 8.43e−12, 10.2× its directly measured signed variation, and the 23 keeps it. At ε⁻⁴ and ε⁻³ the 11 vanish analytically; their stored values (≤ 2e−21) are added as noise. δ₁₂ (≈ 3e−21 … 4e−19) is negligible, so the 23 error is the 11 error. These are the 11’s empirical estimates, not rigorous bounds. The central values are the correctly rounded binary64 sums of the two public numbers. This holds for all 160 entries, which [`recheck.py`](recheck.py) checks in exact rational arithmetic. The largest actual rounding is 1.4e−20 GeV⁻².

## Conditioning

At 1 TeV, μ = mₜ, the 11’s raw finite 2Re shows **~201× graph-wise cancellation**: Σ|graph| / |total| = 201.01, or 92× by Laurent block. That component (−1.88e−9) is smaller than its neighbours, and the 1 TeV qualification below bites hardest there. In the 23 the 12 dominate it (+2.158e−7), the summands do not cancel (addition factor 1.018), and Σ|graph| / |total| over all 23 graphs is 4.17. All factors are in [`tables.md`](tables.md).

## Which positive orders feed this finite two-loop observable

Every one of the 23 graphs factorises as Π_q(s) × (one-loop factor X), so

  ε⁰ = Π_q[−1]·X[+1] + Π_q[0]·X[0] + Π_q[1]·X[−1] (+ Π_q[2]·X[−2] for the 12).

The **positive-order one-loop inputs** are therefore:

- **X[+1]**, the ε¹ coefficients of the one-loop factors: the open top current J^(1) for the 11, and the incoming-vertex and gluon/ghost self-energy loops for the 12. They multiply the bubble’s UV pole Π_q[−1].
- **Π_q[1], Π_q[2]**, the analytic positive orders of the light bubble.

The Π_q[−1]·X[+1] block is +7.7% / +4.9% of the 23’s raw ε⁰ (2Re / 2Im) at 500 GeV, μ = mₜ, and −12.9% / +15.9% at 1 TeV, μ = mₜ. Per-block values for both sets are in [`tables.md`](tables.md). These are **one-loop ε¹ ingredients of a finite two-loop interference**. No **two-loop ε¹** is claimed or used. The observable is $2\,\mathrm{Re/Im}\sum B^*M_2$, the tree–two-loop interference, and is distinct from the one-loop-squared $|M_1|^2$ contribution, which is neither included nor needed here. The MS̄ n_l coupling counterterm would remove Π_q’s UV pole and with it the X[+1] dependence. This package is bare.

## Scope and qualifications (carried, not strengthened)

- **Basis and scope.** The 23 are the bare **Feynman-gauge** reducible bridge-bubble subset of the larger one-flavour n_l programme (87 one-flavour routes). They are **not separately gauge-parameter independent**. That needs the 56 coupled n_l graphs, external-leg and counterterm pieces. The n_l n_h chains (D140, D149, D154, D159), the other n_l n_h factorised graphs and n_l² are not included.
- **1 TeV transverse ε¹ (inherited from the public 11).** At release (`806e96a`, 2026-12-09), 9 of 11 graphs had an independent transverse ε¹ at the authors’ 1 TeV event in the public record. The soft Abelian boxes **D125/D126** had none. They rest on the longitudinal C_A Ward identity (6.7e−6), COLLIER/MadLoop through ε⁰ and internal variations. D042’s independent ε¹ agrees to 7.5e−7 relative (≈ 1e−13 on 2Im ε⁰). At 500 GeV all 23 have independent ε¹ validation. At release, a dedicated independent D125/D126 1 TeV ε¹ calculation existed only privately and was not yet public. *Update 2026-12-09:* it is now public as [`qqbar-bridge-soft-box-check`](../qqbar-bridge-soft-box-check) (`e75807f`), so all 11 graphs have an independent transverse ε¹ at 1 TeV. The native ε¹ of D125 and D126 differs from it by 1.17e−4 and 2.65e−5 relative. That fails the 2e−6 per-graph rule applied to the other nine graphs, so the per-graph qualification of these two boxes remains. Propagated into the finite total, the difference is at most 0.194 of the 11’s modelled errors (μ² = 1 GeV², raw 2Re), for every scale, measure and component. These errors are also the 23’s errors. The 23’s central values, errors and `release.py` are unchanged; `release.py` does not read that package.
- **Documentation note.** The 11’s README said “the ε⁻² coefficient is real”. Its own `results.json` has a non-zero ε⁻² 2Im (−3.086e−7 at 500 GeV), which is exactly the octet $t\bar t$ Coulomb phase used in the orientation check above. The tabulated 2Re values are unaffected. The 23 uses the numbers, not that sentence. *(The live 11 README was corrected on 2026-12-09. The pinned `aca4b4d` copy in `inputs/eleven/README.md` keeps the original text.)*
- Empirical errors: see [Uncertainty](#uncertainty).

## Reproduce

Python 3 standard library only. This works from a clean archive without `.git`:

```sh
cd benchmarks/qqbar-bridge23
python -B release.py            # pins, bit-for-bit rebuild of results.json + tables.md, MANIFEST, independent recheck
python -B release.py --corrupt  # + 37 corruption controls on the public-schema reader (all must be rejected)
python -B release.py --provenance   # Git checkout only: pinned inputs == public blobs at aca4b4d / f2ffd52,
                                    # both ancestors of origin/main, and the --eleven-git route gives the same union
```

The validator alone keeps its prior CLI from `f2ffd52` (`--eleven-git REV:PATH`, `--eleven-file FILE --unpinned`). It adds `--eleven-file FILE --eleven-sha256 HEX` (content pin), `--twelve-dir` and `--twelve-sha256`:

```sh
python -B union23.py --eleven-git aca4b4de1f528d5dcd025afe086e129dd385aac5:benchmarks/qqbar-bridge-top-current/results.json --out /tmp/u23.json
```

The producer and partner-package layouts of the f2ffd52 validator are unchanged. On the 11-graph producer summary its dry-run output is identical to the f2ffd52 version.

**Corruption controls** (`recheck.py --corrupt`, all rejected by `union23.py`):

- duplicate one-flavour ID (repeated JSON key), duplicate five-flavour ID, an ID overlapping the 12 (one and five flavours), renamed graph, graph missing in one block;
- sign: one ε⁰ total flipped; one graph’s ε⁰ flipped exp-consistently (caught by the scale law); global sign flip (caught by orientation);
- conjugation of the 11 or the 12 (orientation, ratio −1);
- factor five: nl5 = 4 × unit; all series × 5 (orientation, ratio 5); unit totals only × 5; the 12’s five-flavour total;
- scale: μ² perturbed by 1e−12 (11 or 12); the scale blocks swapped; exp-consistent shifts of ε⁰ and ε⁻¹ (scale law);
- measure: raw and exp swapped; exp shifted; exp built with γ_E instead of 2γ_E; regulator orders relabelled;
- Born perturbed by 1e−12; momenta perturbed by 1e−15; HV/bare declaration removed;
- uncertainty: negative, NaN, missing entry, Re/Im swapped, the 8.43e−12 scale-transport envelope replaced by the 8.25e−13 signed value;
- SHA-256 pin mismatches for the 11 and the 12, and an unpinned file without `--unpinned`.

Shifts are sized well outside the published errors. The controls note the factor for each; shifts inside the errors are correctly accepted.

| File | Role |
|---|---|
| `union23.py` | validator and adder: the f2ffd52 validator plus the public 11 schema and measured conventions |
| `recheck.py` | independent arithmetic straight from the two public schemas (exact rationals, Born from momenta), plus the corruption controls |
| `release.py` | pins, deterministic rebuild, tables, manifest, Git provenance |
| `pins.json` | public commits, paths, SHA-256 and Git blob IDs of every input |
| `inputs/` | byte copies of the pinned public inputs |
| `results.json`, `tables.md` | the 23 (generated) |
| `MANIFEST.sha256` | SHA-256 of every package file |

**Timing scope.** The combination, clean replay and corruption timings are measured for this package. They are in the release handoff, not in the deterministic outputs. Source regeneration is a separate matter. The 11’s ~12,020 s is a **sum of separately measured stages** (no single end-to-end replay was timed). The 12’s 572.8 s was a timed full reproduction. Neither was rerun for this combination.
