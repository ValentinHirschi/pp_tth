# Native planar two-loop ttH master bank at three physical points

This package holds the complete planar two-loop master bank, solved with our own native solver. It covers **all 149 labelled rows (T1 111, T2 19, crossed ZT2 19) × weights 0–4 = 745 complex coefficients** at each of three physical events. The archived Born point is at √s = 500 GeV. A fresh rational point is at 500.774 GeV, and the authors' fixed-mass paper1 point at 1054.82 GeV. The values are raw canonical masters: authors' row order, measure dᴰk/(iπ^{D/2}) per loop, mt² = μ² = 1, no e^{εγ_E}. They come from `pp_tth::master_bank::two_loop_transport`, which integrates the 2024 equations of [arXiv:2312.08131v2](https://arxiv.org/abs/2312.08131v2) from published boundary tables. The driver is [`examples/full_planar_physical_bank.rs`](../../../examples/full_planar_physical_bank.rs); the library is unchanged. Each table was frozen before any compiled value was opened. The compiled PentagonFunctions++ v5.0.1 comparison of [#213](../compiled_tth/README.md) is a separate calculation and is reported last. [Frozen tables](bank-archived.json.gz) · [All 34 route results](native-routes.tar.gz) · [Every check](results.json) · [Hashes and freeze times](manifest.json)

## Reproduce

Run from the repository root. Python 3.10+ and mpmath are needed; the release used Python 3.14 and mpmath 1.4.1. The first three commands read only this directory and `../compiled_tth`. They take about 5 s.

```bash
d=benchmarks/oracle/native_planar
U="uv run --no-project --with mpmath==1.4.1 python -B -I"
$U $d/refreeze.py                  # rebuilds the three frozen tables byte for byte from the route archive
$U $d/validate.py --check          # every native check and the basis count, then the separate compiled comparison
$U $d/differential.py --event paper1   # first nonzero (weight-5) derivatives of T1[98,108,110]
```

A fresh native solve rebuilds the driver from this checkout. It extracts 34 hash-pinned files from the two arXiv source archives and runs all ten routes at each event. Every route, sheet, chart count, verified-digit count and zero class must match exactly. Every coefficient must agree within the combined modelled error. The run also records whether each route is bitwise identical:

```bash
work=$(mktemp -d)
$U $d/sources.py --archives "$work/arxiv" --output "$work/inputs" --download --verify-equations
CARGO_TARGET_DIR="$work/out" cargo build --release --offline --locked --example full_planar_physical_bank
$U $d/run_native.py --inputs "$work/inputs" --binary "$work/out/release/examples/full_planar_physical_bank" \
    --launcher benchmarks/with-symbolica --output "$work/runs" --jobs 10
$U $d/refreeze.py --runs "$work/runs"
$U $d/validate.py --runs "$work/runs" --check
```

Two clean builds of this source gave a bitwise-identical driver. In the clean replay of this release, 26 of 30 routes reproduced the archive bit for bit. All T2 and ZT2 routes were identical. Four T1 routes changed 166–194 of 555 entries in their last printed digits, by at most 6.2 × 10⁻³⁰ scaled and 8.4 × 10⁻⁵ of the native error. Rerunning a T1 route that changed gave bitwise agreement. The release therefore gates replays on the modelled error and reports bitwise status separately. The 30 routes took 67.5 s wall with ten concurrent processes, 413 s of user CPU in total. Only `CARGO_TARGET_DIR` is set. Cargo intermediates stay in the build directory configured for the host. Symbolica needs a licence; `benchmarks/with-symbolica` reads it from the user configuration or serializes unlicensed runs. The clean-archive replay of this commit is recorded in [`replay.json`](replay.json).

## Lineage and what is independent

| Input | Origin | Used by |
| --- | --- | --- |
| s0 `family/boundaries.m` at (562/11, 89/11, −36/13, 305/3, −52/21, 9/56, 360/197) | 2024 AMFlow boundary, 94–100 digits | **Primary route.** Transported s0 → s1 with Im q² > 0 at height 1/8, because s0 lies above the q² = 4mt² threshold and the events lie below it. Then s1 → event. |
| s1 `benchmarks/s1.m` | 2024 DiffExp transport **of the same s0 boundary** | Check route for T1 and ZT2 |
| s4 `benchmarks/s4.m` | 2024 DiffExp transport **of the same s0 boundary**, about 39 correct digits | Check route for all three families |
| ZT2[19] at s4 | Missing from the 2024 s4 table. Imported from the 2026 `numeric/ZT2.m` of [arXiv:2611.12661v1](https://arxiv.org/abs/2611.12661v1). Its 90 overlapping entries are bitwise equal to the 2024 table. | s4 ZT2 check only |
| Differential equations | 2024 ancillary `M_alpha.m` (canonical T2, ZT2) and the auxiliary A₀ + εA₁ system for T1. Rows 64 and 65 are rotated back at the endpoint. | **Every native route (shared DE data)** |
| Compiled #213 | PentagonFunctions++ v5.0.1, with its **own 70-digit AMFlow boundary** at a different physical point (100000, 100000, −150000, 570000, −170000, 29584, 15625) GeV², integrated along its own paths | Post-freeze comparison only |

The s1 and s4 routes test the transport path, threshold contour and solver (RustFlow against DiffExp). They do not test an independent boundary, because the authors generated s1–s4 from s0. All native routes also share the 2024 equations. Two things are genuinely independent: the compiled #213 boundary, and the exact analytic and Feynman-parameter controls of the [independent review](#review-and-corrections).

**ZT2[19]** is a direct native ZT2 solve from the 2024 AMFlow s0 boundary via s1, with no later import. It is checked three ways: against the 2024 s1 table, which contains row 19; against the s4 route, the only place that uses the 2026 row-19 import; and by crossing. For the crossing check, T2 is solved at EZ = (v23, v12, v15, v45, v34, mt², q²) from both s0 and s4. At s0, T2 and ZT2 differ in 17 of 19 rows, so the crossing is non-trivial. At weight four, all three checks of ZT2[19] agree to between 1.7 × 10⁻⁶ and 3.0 × 10⁻⁵ of the combined error at every event.

## Native checks (no compiled data)

`abs_error` is a **modelled accuracy**: the larger of the primary route's own estimate and |s0 route − s4 route|. It is not a rigorous bound. Every comparison below has zero entries beyond the combined modelled error. Scaled differences are |a − b|/max(1, |b|).

| Check (entries per event) | Archived 500 GeV | Fresh 500.774 GeV | Paper1 1054.8 GeV | Largest diff/error |
| --- | ---: | ---: | ---: | ---: |
| T1 s4 vs s0-via-s1 (555) | 4.83e−28 | 4.62e−28 | 2.71e−28 | 0.0026 |
| T1 s1 vs s0-via-s1 (555) | 4.15e−29 | 3.67e−29 | 2.08e−29 | 2.5e−4 |
| T2 s4 vs s0-via-s1 (95) | 5.33e−25 | 5.34e−25 | 5.08e−25 | 0.023 |
| ZT2 s4 (row-19 import) vs s0-via-s1 (95) | 5.33e−25 | 5.34e−25 | 5.08e−25 | 0.023 |
| ZT2 s1 vs s0-via-s1 (95) | 5.47e−27 | 5.47e−27 | 1.96e−27 | 0.0017 |
| Crossing ZT2(E) vs T2(EZ), s0/s0 (95) | 2.50e−27 | 2.13e−27 | 9.27e−27 | 0.015 |
| Crossing ZT2(E) vs T2(EZ), s4/s4 (95) | 1.13e−25 | 1.16e−26 | 4.68e−27 | 0.0021 |
| Crossing, mixed boundaries (2 × 95) | 5.33e−25 | 5.35e−25 | 5.08e−25 | 0.023 |

The **new rows** are the 56 T1 rows and all 19 direct ZT2 rows not transported natively before. At 500 GeV the new T1 rows agree to 8.52 × 10⁻²⁹ between s4 and s0, and to 4.15 × 10⁻²⁹ between s1 and s0. The ratios are 0.0022 and 8.9 × 10⁻⁵. At the fresh point every row is new. At paper1, 73 T1 rows are new; they agree to 2.46 × 10⁻²⁸ and 2.08 × 10⁻²⁹. The ZT2 rows follow the table above. The earlier native transports cover the 55 T1 and 19 T2 rows at 500 GeV, and 38 T1 rows at paper1. They agree with the new primary route to 9.83 × 10⁻²⁶ and 3.81 × 10⁻²⁶ at 500 GeV (from s4 and s0; ratios ≤ 0.023), and to 7.58 × 10⁻²⁷ and 4.91 × 10⁻²⁹ at paper1. [Per-group maxima](results.json)

**Coverage and classes.** Each event has 530 nonzero entries, 131 exact zeros (the transport returns exactly 0) and 84 zeros within error, the largest of magnitude 1.1–1.3 × 10⁻²⁹. The smallest nonzero entry is 0.077 or larger, so the two classes are 27 orders of magnitude apart. Nonzero entries retain at least 20 relative digits (21 at paper1). Values are stored to 32 digits.

**Roots and sheets.** Every destination root is verified on the principal sheet: 13 auxiliary roots for T1 and 8 for T2 and ZT2. The checks cover all 30 core routes and the controls. The s1 waypoint sheets agree across legs. The working precision is 105 digits. The verified digits and chart counts of each leg are listed in `results.json`.

**Controls at 500 GeV.**
- Scale law at λ = 2, c_k(λx) = Σⱼ (−2 ln λ)ʲ/j! c_{k−j}(x): 1.51 × 10⁻²⁵ for T2 from s4 and 5.54 × 10⁻²⁷ for ZT2 from s0.
- Four workers with two in-process repeats give a bitwise-identical T1 result.
- Requesting 20 instead of 12 digits for T2 from s4 moves the result by 4.95 × 10⁻²⁵ and raises the verified digits from 18 to 22. The ~5 × 10⁻²⁵ floor of the T2 and ZT2 s4 routes is therefore ODE truncation at the 12 + 10 digit setting, not the precision of the printed s4 table.

## 149 labels, 127 masters, 125 finite-weight signatures

`validate.py` evaluates the authors' 149 substitution rules at generic values of all 206 functions that occur. It finds **22 exact signed aliases**: 11 T2 and 11 ZT2 rows equal T1 rows. One of them is a sign: ZT2[3] = −T1[2]. This leaves **124 distinct nonzero rule vectors**. Rows T1[98], T1[108] and T1[110] are ε⁴ μ₁₂ √Δ₅ insertions in sectors 247, 254 and 255. Their rules vanish identically at weights 0–4. `differential.py` contracts the published T1 d log matrix with the native weight-4 values to give the first nonzero (weight-5) derivatives. These are distinct at every event (smallest pairwise ∂/∂v12 separation 0.040–0.57). Lower weights vanish to 10⁻²⁸, and two step sizes and the alternative s4 route agree to 10⁻²⁶. **127 = 124 + 3 are the true basis directions**, matching the 127 masters of #213.

Comparing only weights 0–4 of the native values merges the three weight-5 rows into one zero signature, which gives **125 finite-weight signed signatures**. Ignoring signs separates T1[2] from ZT2[3] and gives 126. The producer checkpoint reported 125 "independent directions"; that is the finite-weight signature count, not the master count. [Relations and rule identities](results.json)

## Compiled v5.0.1 comparison (#213, after freezing)

This section is a separate implementation with an independent boundary. It uses the frozen packet `../compiled_tth/compiled-values.json.gz` from commit fca6eed at the same exact charts. It was not rebuilt or modified. The table lists the largest scaled difference and, in parentheses, the largest ratio to the native modelled error.

| Event | All 745 | New T1 rows | Direct ZT2 rows | Exceedances |
| --- | ---: | ---: | ---: | ---: |
| Archived, quad-double | 3.79e−26 (0.023) | 4.02e−29 (1.9e−4) | 3.79e−26 (0.023) | 0 |
| Archived, double-double | 3.79e−26 (0.39) | 8.89e−28 (0.0055) | 3.79e−26 (0.023) | 0 |
| Fresh, quad-double | 3.79e−26 (0.023) | 3.84e−29 (9.5e−4) | 3.79e−26 (0.023) | 0 |
| Paper1, quad-double | 2.07e−26 (0.021) | 1.84e−29 (3.7e−4) | 9.36e−27 (0.019) | 0 |

The largest differences sit on T2[4] = ZT2[4] = T1[1], weight three, which come from the 12-digit T2/ZT2 transport. The 20-digit s4 T2 route agrees with compiled quad-double to **9.31 × 10⁻³⁵**; the 12-digit route agrees to 4.95 × 10⁻²⁵. In double-double the compiled packet limits the ratio, up to 0.53 at paper1. These are statements about two calculations at three points and do not make the native error model rigorous.

## Cost

All times are wall clock on itphlies, a shared 384-core host at load 150–300. Each native process uses one transport worker. [Producer receipts](producer-timings.json) · [Clean replay receipts](replay.json)

| Stage | Measured |
| --- | --- |
| Cold build of library + driver | 6 min 14 s at production. The clean-archive builds took 9 min 24 s (release staging) and 7 min 3 s (5537 s user CPU, 9.3 GB peak RSS) for this commit. |
| Event preparation (exact chart, Gram/threshold checks) | 0.1–2.4 ms |
| Boundary import (105-digit tables) | 1–6 ms |
| T1 per leg: symbolic preparation + transport | 13.4–18.8 s + 0.8–6.6 s (16–52 charts) |
| T2 and ZT2 per leg: preparation + transport | 0.6–1.5 s + 0.1–6.1 s |
| s0 → s1 (identical for every event; T1 + T2 + ZT2) | 14–16 s + 5.9–6.6 s for T1, 3.6–4.2 s for each of T2 and ZT2 |
| All ten routes for one event, 10 processes in parallel | 37.8–40.5 s; 104–121 s of process time in total |
| Freeze / `validate.py` for three events | 0.28 s / about 4.4 s (3.7 s native and basis, 0.8 s compiled) |

**Impact on the full-amplitude cost.** One event needs the 127 masters, so one T1, one T2 and one ZT2 solve. Starting from the published s1 state (T1 and ZT2 s1 routes plus the T2 s1 → event leg), that takes **23.2 s, 18.4 s and 19.7 s of serial wall time** at the archived, fresh and paper1 events. With 18–21 certified digits, and 26–29 digits observed against compiled quad-double, only **3.3, 3.2 and 1.5 s** of that is transport. The rest is event-dependent symbolic preparation of the T1 auxiliary system, 14.0–18.0 s, which is 63–67 % of all native process time. By contrast, #213 at 32 workers takes 0.03–0.08 s in double (about 10⁻¹¹ after the master map), 2.9–5.9 s in double-double and 41–99 s in quad-double. The native bank is therefore most useful as an independent high-precision validator and as the source for regions the compiled code does not cover. Per event, a native-master amplitude is limited by T1 preparation until preparation is reused across nearby events or the transport is parallelized. Even then, transport alone (1.5–3.3 s) is below compiled double-double. Numerators, reduction and the nonplanar families are outside this package, so the total amplitude cost is not measured here.

## Scope

- Planar scalar masters only. No numerators or amplitude weights are applied.
- The nonplanar families and an independent native AMFlow boundary calculation are separate work.
- The archived 500 GeV chart keeps its binary64 ratio h = 2343056035488559/2⁵², as in #213. The fresh and paper1 charts use h = (125/173.3)². The exact charts are in `events.json` and match `../compiled_tth/points.py`.

## Review and corrections

An independent review re-derived all three events with an 80-digit evaluator. Its additional checks were:
- 20 Γ/₂F₁ closed-form masters, including all eight one-scale sunsets and the sign of ZT2[3] = −T1[2], agree to 6.5 × 10⁻³² – 3.8 × 10⁻²⁶.
- A direct two-dimensional Feynman-parameter quadrature of the new √C₂ master T1[82] agrees to 4.9–6.6 × 10⁻⁸ at weights 2–4.
- Exact Euler homogeneity of all 152 one-form matrices, and exact Z-crossing of the T2 and ZT2 equations.
- Twelve chart, normalization, branch, radical-sign and row-swap mutations, each rejected by at least 10²³ times the native error.

The review corrected four points of the producer checkpoint, and this package adopts all of them:
1. The basis count is 127, not 125. 125 counts finite-weight signatures.
2. s1 and s4 are transports of s0, not independent boundaries.
3. The 5 × 10⁻²⁵ T2/ZT2 s4 floor is ODE truncation, not the precision of the printed table.
4. The zero-within-error magnitudes are about 10⁻²⁹, not 10⁻³³.

The release also corrects the fresh event's source pointer to `../compiled_tth/points.py`. It derives row groups from the earlier banks instead of a fixed 500 GeV partition. The review found that the producer's `ratio ≤ 1` gate alone can hide an inflated error. `validate.py` therefore also reports scaled differences and exceedances for every group.
