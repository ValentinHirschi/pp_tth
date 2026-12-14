# M0d83a1568c batch B2: 10 n_l^0 two-loop graphs with 5-line masters, gg 8 and qqbar 2 (release with label)

Bare single-graph Born interferences of **10** two-loop n_l^0 graphs of the integral family **M0d83a1568c** (chart FamId): **8** in `gg-two_loop_born-0` and **2** in `qqbar-two_loop_born-0`, at the archived 500 GeV event, orders eps^-4..eps^0 in 4 charts (raw and exp measure x mu = m_t and mu^2 = 1 GeV^2). All ten have six-line tops that reduce onto 5-line master blocks. All 10 graphs are **released with label** after an independent cross-model review (verdict **PASS-WITH-FINDINGS**: 10 release-with-label, 0 plain release, 0 withhold).

- Producer: **Claude Opus 5.5** (pole-aware 640-bit transport of the new 5-line blocks 248, 181/229 and 179/227). Independent cross-model reviewer: **GPT 6.3 Astra** (verdict PASS-WITH-FINDINGS, 10 release-with-label; 376 differential-matrix checks and 40 IBP graph-point checks with code independent of the producer's compiled IBP engine, 110 new-master coefficients by an independent 672-bit two-radius ODE integration, a 400-entry audit at 160/170 digits). Release steward: Claude Opus 5.5.
- **new_graph_count = 10**: every graph is `not_started` on the dashboard at base revision `64275ed2` and in neither pending package before it; no value of any of them is public elsewhere (their stable_ids occur only as open listings in `benchmarks/m0d83a1568c-batchB-5line-9graphs`).
- Dashboard move (to be applied by the dashboard steward from `catalogue_entries.json`, after the pending moves of `benchmarks/m0d83a1568c-batchB-5line-9graphs` and `benchmarks/m0d83a1568c-batchA-crossed19`; not by this commit): **10 x `not_started -> complete (release with label)`**
  - `gg-two_loop_born-0`: **1,494 -> 1,502 / 3,313** (+8)
  - `qqbar-two_loop_born-0`: **353 -> 355 / 639** (+2)
  - public two-loop coverage: **2,377 -> 2,387 / 4,482 (53.3%)**, 0 duplicates, 0 key collisions
  - family M0d83a1568c (n_l^0): **63 / 150** graphs of the M0d83a1568c release series public (53 before), **87 open**; on the dashboard tables the family has 164 n_l^0 graphs, 14 of them already public from `benchmarks/gg-nl0-two-loop-self-energy-42` (77 / 164 after this package)
- Key: the composite **(stable_id, cell)**. Display names are per cell.

## Quantity and charts

Signed Re and Im of 2 sum_{spins,colours} B^* M_G in GeV^-2: unaveraged, bare, 't Hooft-Veltman scheme (D_s = D = 4 - 2 eps), Feynman gauge, g_s = y_t = 1; gg with physical polarisation sums. m_t = binary64(173.3) = 3048725841497293/17592186044416 GeV. With S the exp|mu=mt Laurent series and L = ln(1/m_t^2):

| chart | relation |
|---|---|
| `raw\|mu=mt` | S e^{-2 gamma_E eps} |
| `exp\|mu=mt` | S |
| `raw\|mu2=1` | S e^{(2L - 2 gamma_E) eps} |
| `exp\|mu2=1` | S e^{2 L eps} |

`raw` is the plain loop measure d^Dk/(i pi^{D/2}) per loop, `exp` the exponential measure e^{eps gamma_E} d^Dk/(i pi^{D/2}) per loop. Each entry gives `re`, `im` (46 significant digits), `u_abs_35d` (35-digit ceiling of the allowance), `u_abs` (printed outward rounding), `u_rel`, `numerical_zero` and the allowance `parts`. eps^1 is kept as `eps1_beyond_science_orders` (informational); eps^-8..eps^-5 vanish within `u_abs` (`vanishing_orders_m8_to_m5`). All numbers are copied verbatim from the producer's results; `manifest.json` pins a SHA-256 digest of every graph's numbers.

Allowance: u_abs_35d = ceil35(10 x alias bound + |route A - route B| + propagated master |A - B| + master serialization + half unit of the printed Re and Im + |Decimal - mpmath| + 1e-95 relative). On numerical zeros (re^2 + im^2 <= u^2), u_abs_35d^2 >= re^2 + im^2. The printed u_abs satisfies Decimal(u_abs) >= Decimal.from_float(float(u_abs)) >= Decimal(u_abs_35d). The allowance excludes upstream binary64 kinematic rounding.

## Standing labels (verbatim from the independent review; all 6 apply to every graph)

1. Gauge-dependent single graph in Feynman gauge. No amplitude or cell completion claim.
2. Archived 500 GeV point only. Bare, unaveraged signed complex Born interference in inverse square GeV with unit couplings and the factor two included.
3. Dimensional scheme fixed to ’t Hooft–Veltman. Raw and exponential measures at top mass and one GeV.
4. Empirical numerical allowances include ten times the alias estimate and exclude upstream binary64 kinematic rounding. Numerical zeros are consistent with zero within allowance.
5. Exporter cross-checks share the numerator implementation. No second independent numerator code.
6. Printed digits beyond the stated allowance are informational. Science orders are minus four through zero.

## Findings of the independent review (disclosed; none blocks release with label)

- (a) **Shared three-line master 18 exceeds the tenfold alias estimate alone.** Its finite term differs from the analytic value by 4.425e-60, **1.2471 x** the 10x alias estimate alone; including the master serialization term the ratio is 0.70350, so the analytic value lies within the allowance. Substituting the analytic value changes no graph by more than **1.362e-15 of its printed u_abs** (D3642, exp|mu=mt, eps^0). The 110 coefficients of the new masters stay at most 0.2346 of the 10x allowance (independent 672-bit integration on two radii, 1/1024 and 1/16384, 376 matrix checks and 1,788 row-quotient checks with 0 mismatches; the infinity-series solver is shared with the producer).
- (b) **Printed digits vs 160-digit recomputation.** 21 imaginary components on 7 graphs (D0735 5, D334 3, D3437 4, D3459 3, D1245 3, D330 2, D3642 1) differ from the reviewer's recomputation by more than half a printed ULP (up to 243.793 ULP; the producer worked at 100 digits). All lie strictly within `u_abs`: the largest is 3.51621e-52 of its printed allowance. Rows (graph, chart, order, component, ULPs, difference / printed u_abs):

| graph | chart | order | component | ULPs | fraction of u_abs |
|---|---|---|---|---|---|
| D0735 | `exp\|mu=mt` | -3 | im | 5.970 | 2.77654e-53 |
| D0735 | `exp\|mu=mt` | -2 | im | 237.276 | 4.00804e-53 |
| D0735 | `raw\|mu=mt` | -3 | im | 5.469 | 1.99613e-53 |
| D0735 | `raw\|mu=mt` | -2 | im | 243.793 | 3.93214e-53 |
| D0735 | `raw\|mu2=1` | -2 | im | 0.523 | 1.09729e-52 |
| D334 | `exp\|mu=mt` | -3 | im | 2.561 | 1.71864e-52 |
| D334 | `raw\|mu=mt` | -3 | im | 2.165 | 1.16407e-52 |
| D334 | `raw\|mu=mt` | -2 | im | 3.351 | 6.57144e-55 |
| D3437 | `exp\|mu=mt` | -3 | im | 5.556 | 3.51621e-52 |
| D3437 | `exp\|mu=mt` | -2 | im | 13.050 | 2.55879e-54 |
| D3437 | `raw\|mu=mt` | -3 | im | 5.466 | 2.83223e-52 |
| D3437 | `raw\|mu=mt` | -2 | im | 7.153 | 1.40262e-54 |
| D3459 | `exp\|mu=mt` | -2 | im | 2.786 | 5.53915e-55 |
| D3459 | `raw\|mu=mt` | -3 | im | 4.392 | 7.01564e-53 |
| D3459 | `raw\|mu=mt` | -2 | im | 2.147 | 4.22731e-55 |
| D1245 | `raw\|mu=mt` | -3 | im | 3.457 | 6.09684e-53 |
| D1245 | `raw\|mu=mt` | -2 | im | 0.826 | 1.63917e-55 |
| D1245 | `exp\|mu2=1` | -2 | im | 0.523 | 9.53898e-54 |
| D330 | `exp\|mu=mt` | -2 | im | 0.801 | 9.59492e-54 |
| D330 | `raw\|mu=mt` | -2 | im | 5.009 | 5.32318e-54 |
| D3642 | `raw\|mu=mt` | -2 | im | 0.733 | 7.25963e-54 |

- (c) **Single-implementation exporter numerator checks.** C1 (modular direct Feynman-rule evaluation): 0 mismatches on 10 of 10 graphs. C2 (binary64): worst scaled error 5.878e-15 (D3642) at the producer and 5.925e-15 in the reviewer's 4 exporter replays (D330, D334, D3459, D3642; exact requests equal, 0 C1 failures). In the D3459 replay the 'first colour-pivot density x 9/8' control is not detected, because the first pivot does not carry D3459; perturbing the carrying pivot (index 1) is detected. Reductions were re-checked by a separate sparse C++ reducer: 40 of 40 graph-point checks, 0 mismatches. No second, independently written numerator code exists (label 5).
- (d) **Six-line tops, five-line master blocks.** All ten graph tops have six lines; their highest required master blocks have five lines: 248 (D334, D3437, D3459, D1245), 181/229 (D330, D1241, D3642), 179/227 (D3208), and the earlier batch B blocks 217 (D0735) and 151/199 (D1396). This does not imply six-line master coverage.
- (e) **Open targets and binary64 rounding excluded.** The remaining 3 FamId targets of the census, D3009 (gg, blocks 182/230 not flowed), D1314 (gg) and D557 (qqbar) (7-line tops needing the 6-line blocks 183/231), stay open and are not in this package, as do the 42 crossed-chart graphs (22 FamHeavy, 10 FamBeamHeavy, 10 FamBeam) listed in `results.json` (`deferred_graphs`). `u_abs` excludes the upstream binary64 rounding of the archived kinematics; the values are exact functions of those binary64 inputs (label 4).

Producer disclosures:

- Scope: 10 of the 13 open FamId targets were harvested; D3009, D1314 and D557 were not (finding e).
- Blocks 183/231: no 640-bit convergence was demonstrated (the exact row-LCM step and a product-form probe both stopped at their caps).
- Group 3 was flowed as two closed subsystems (181/229 with 32 masters, 179/227 with 25 masters) instead of all six blocks; blocks 182/230 were not flowed.
- The producer's fresh-prime verifier (4 primes x 2 eps points per graph, 0 mismatches) uses the same compiled IBP engine as the construction; the review supplied a separate reducer (finding c).
- Gate caps were reallocated with the total never above the preregistered limit; one verification step was refused once by its cap and rerun; one stopped step's ledger line was added from its timing record.
- The pole-aware transport kernel was validated against the earlier 384-bit batch B flows point-wise (82 masters, at least 67.81 digits), not by a full re-flow.
- Masters: route A/B agreement at least 170.8 digits and alias at least 47.9 digits at orders -4..0 in the three new systems; 42 masters shared with batch B agree to at least 102.3 digits.
- The exporter colour-pivot control on the first pivot does not fire for D3459 (the pivot does not carry that graph); the carrying-pivot variant fires (finding c).
- Uncertainties exclude upstream binary64 rounding of the archived kinematics.

## Graphs

| display name | cell | stable_id | integral chart | top lines | 5-line master blocks | words | C2 worst | im components beyond half ULP (review) |
|---|---|---|---|---|---|---|---|---|
| D0735 | gg-two_loop_born-0 | `0b9e127d19567a71bc7bf8d3537989f4` | FamId | 6 | 217 | 264 | 4.931e-15 | 5 |
| D1396 | gg-two_loop_born-0 | `9a68c0570032aba5c12dd2aef571d5de` | FamId | 6 | 151/199 | 276 | 1.923e-15 | 0 |
| D334 | qqbar-two_loop_born-0 | `7d6b361fc8655ae889c7541a7f4b846f` | FamId | 6 | 248 | 263 | 9.690e-16 | 3 |
| D3437 | gg-two_loop_born-0 | `1023156366dd52ee3e6a731f244e206f` | FamId | 6 | 248 | 263 | 1.834e-15 | 4 |
| D3459 | gg-two_loop_born-0 | `cad7a9253cc0a5f44125e664da8050a1` | FamId | 6 | 248 | 263 | 2.527e-15 | 3 |
| D1245 | gg-two_loop_born-0 | `c6e79b46db4c52beae249fb79f33f861` | FamId | 6 | 248 | 263 | 6.193e-16 | 3 |
| D330 | qqbar-two_loop_born-0 | `85d95b1b00515678aa448a07352aebc3` | FamId | 6 | 181/229 | 213 | 1.015e-15 | 2 |
| D1241 | gg-two_loop_born-0 | `cb1e7d16641a7f0e6551d246b98b76d5` | FamId | 6 | 181/229 | 181 | 1.256e-15 | 0 |
| D3642 | gg-two_loop_born-0 | `423b31dc4f67e9692569efd7c3546874` | FamId | 6 | 181/229 | 62 | 5.878e-15 | 1 |
| D3208 | gg-two_loop_born-0 | `7058278f67002d0e8077a22d54825bf3` | FamId | 6 | 179/227 | 213 | 1.896e-15 | 0 |

## Verification

    python3 -B verify.py
    python3 -B verify.py --inject all
    python3 -B verify.py --list-injects

`verify.py` uses the Python 3 standard library only, runs offline and writes nothing (it works from a read-only copy). It checks: the MANIFEST and all pins; schema; 10 = 8 gg + 2 qqbar graphs with 0 duplicate keys; dispositions, credits, all 6 standing labels in `results.json`, `verification_summary.json` and this README, and findings (a)-(e) with their content (master 18 ratios, the 21 rounding rows strictly within `u_abs`, the master blocks, the 3 open FamId targets); the 45 open graphs (none released); the per-graph value digests; 46-digit formatting; outward-rounded `u_abs`, allowance composition and `u_rel`; the zero floor and every `numerical_zero` flag; eps^-8..eps^-5 within allowance; gamma_E (Brent-McMillan) and m_t; exact Decimal chart transport (120 digits) for all 12 ordered chart pairs at eps^-4..eps^1, with the allowance of both sides and the bounded eps^-8..eps^-5 terms; and consistency with `verification_summary.json`. Every run also replays 22 negative controls in memory; each must fail. `--inject MODE` applies one of them and exits 1 with the failing checks; `--inject all` exits 0 only if every control is detected.

The high-precision master values are not shipped (pinned in `manifest.json`), so central values are not re-contracted here; everything that does not need them is checked.
