# M0d83a1568c batch A, crossed charts: 19 n_l^0 two-loop graphs with <= 4-line masters, gg 17 and qqbar 2 (release with label)

Bare single-graph Born interferences of **19** two-loop n_l^0 graphs of the integral family **M0d83a1568c**: **17** in `gg-two_loop_born-0` and **2** in `qqbar-two_loop_born-0`, at the archived 500 GeV event, orders eps^-4..eps^0 in 4 charts (raw and exp measure x mu = m_t and mu^2 = 1 GeV^2). Their master integrals have at most 4 lines and sit at crossed kinematics: integral chart **FamHeavy 11**, **FamBeam 4**, **FamBeamHeavy 4**. Together with the 25 FamId graphs of `benchmarks/m0d83a1568c-batchA-25graphs` this closes **44 / 44 = 100.0%** of the `<= 4`-line graphs of M0d83a1568c. All 19 graphs are **released with label** after an independent cross-model review (verdict **PASS-WITH-FINDINGS**: 19 release-with-label, 0 plain release, 0 withhold).

- Producer: **Claude Opus 5.5**. Independent cross-model reviewer: **Gemini 4 Neon** (verdict PASS-WITH-FINDINGS, 19 release-with-label; independent 672-bit MPFR ODE integration of 90 crossed masters, 50,700 unpruned matrix checks, 51,216 unpruned IBP table checks with fresh primes, 150-digit contraction). Release steward: Claude Opus 5.5.
- **new_graph_count = 19**: every graph is `not_started` on the dashboard at base revision `5989b9f8` and is not among the 9 pending moves of `benchmarks/m0d83a1568c-batchB-5line-9graphs`. No value of any of them is public elsewhere; `benchmarks/m0d83a1568c-batchA-25graphs` lists them only as open (deferred) graphs.
- Dashboard move (to be applied by the dashboard steward from `catalogue_entries.json` after the 9 moves of the batch B package, not by this commit): **19 x `not_started -> complete (release with label)`**
  - `gg-two_loop_born-0`: **1,477 -> 1,494 / 3,313** (+17)
  - `qqbar-two_loop_born-0`: **351 -> 353 / 639** (+2)
  - public two-loop coverage: **2,358 -> 2,377 / 4,482 (53.0%)**, 0 duplicates, 0 key collisions
- Key: the composite **(stable_id, cell)**. Display names are per cell.

## Quantity and charts

Signed Re and Im of 2 sum_{spins,colours} B^* M_G in GeV^-2: unaveraged, bare, 't Hooft-Veltman scheme (D_s = D = 4 - 2 eps), Feynman gauge, g_s = y_t = 1; gg with physical polarisation sums. m_t = binary64(173.3) = 3048725841497293/17592186044416 GeV. With S the exp|mu=mt Laurent series and L = ln(1/m_t^2):

| chart | relation |
|---|---|
| `raw|mu=mt` | S e^{-2 gamma_E eps} |
| `exp|mu=mt` | S |
| `raw|mu2=1` | S e^{(2L - 2 gamma_E) eps} |
| `exp|mu2=1` | S e^{2 L eps} |

`raw` is the plain loop measure d^Dk/(i pi^{D/2}) per loop, `exp` the exponential measure e^{eps gamma_E} d^Dk/(i pi^{D/2}) per loop. Each entry gives `re`, `im` (46 significant digits), `u_abs_35d` (35-digit ceiling of the allowance), `u_abs` (printed outward rounding), `u_rel`, `numerical_zero`, `zero_floor_violation` and the allowance `parts`. eps^1 is kept as `eps1_beyond_science_orders` (informational); eps^-8..eps^-5 vanish within `u_abs` (`vanishing_orders_m8_to_m5`). All numbers are copied verbatim from the producer's results; `manifest.json` pins a SHA-256 digest of every graph's numbers.

Allowance: u_abs_35d = ceil35(10 x alias bound + |route A - route B| + propagated master |A - B| + master serialization + half unit of the printed Re and Im + |Decimal - mpmath| + 1e-95 relative). On numerical zeros (re^2 + im^2 <= u^2), u_abs_35d^2 >= re^2 + im^2. The printed u_abs satisfies Decimal(u_abs) >= Decimal.from_float(float(u_abs)) >= Decimal(u_abs_35d). The allowance excludes upstream binary64 kinematic rounding.

## Standing labels (verbatim from the independent review; all 7 apply to every graph)

1. Gauge-dependent single graph in Feynman gauge. No amplitude or cell completion claim.
2. Archived 500 GeV point only. Bare, unaveraged signed complex Born interference in inverse square GeV with unit couplings and the factor two included.
3. Dimensional scheme fixed to 't Hooft-Veltman. Raw and exponential measures at top mass and one GeV.
4. Empirical numerical allowances include ten times the alias estimate and exclude upstream binary64 kinematic rounding. Numerical zeros are consistent with zero within allowance.
5. Exporter cross-checks share the numerator implementation. No second independent numerator code.
6. Printed digits beyond the stated allowance are informational. Science orders are minus four through zero.
7. Crossed-chart master banks are calibrated by analytic closed forms, crossing-invariant scalar overlaps (>= 50 digits), and independent 672-bit MPFR ODE flows; end-to-end public benchmark probes exist only for FamHeavy (D2783, D5423), with no exporter-assigned public probes for FamBeam or FamBeamHeavy.

## Findings of the independent review (disclosed; none blocks release with label)

- (a) **Printed digits vs 150-digit recomputation.** 15 printed components on 5 graphs (D1262 4, D3272 2, D351 4, D3650 4, D3008 1) differ from the reviewer's 150-digit recomputation by more than half a last printed unit (the producer worked at 100 digits). An exact 100-digit replay reproduces every printed string verbatim. The largest difference is at most 1.778e-48 of its `u_abs` (absolute 6.967e-106). Printed digits beyond the allowance are informational (label 6).
- (b) **Analytic aliasing and the 1x alias estimate.** Closed-form analytic masters reach 48.20 digits against an exact 96-point Laurent expansion, below the 50-digit target (aliasing of the N = 20, r = 1/1024 circle). The uninflated 1x empirical alias estimate is exceeded on 265 of 450 independently reintegrated crossed master coefficients (max 3.4094x), but all 450 of 450 pass the stated 10x allowance (max 0.3409x of it) in the reviewer's independent 672-bit MPFR ODE integration of 90 crossed masters (label 4).
- (c) **Single numerator implementation.** Exporter checks C1 (modular direct Feynman-rule evaluation): 0 mismatches on 19 of 19 graphs; C2 (binary64): worst scaled error 2.392e-14 (<= 2.39e-14). Six reviewer replays of the same pinned exporter (D3650, D671, D3047, D5510, D5417, D3008): 0 word differences, 0 C1 mismatches, C2 <= 5.507e-15. The reductions were re-checked with fresh primes on the full unpruned systems (51,216 table comparisons, 0 mismatches). No second, independently written numerator code exists (label 5).
- (d) **Public probes for FamHeavy only.** End-to-end public benchmark probes exist only for FamHeavy: D2783 (14.37 digits) and D5423 (14.32 digits), both also matching FamBeamHeavy. FamBeam and FamBeamHeavy are calibrated by analytic closed forms, crossing-invariant scalar overlaps with the FamId bank (69.1 to 93.2 digits), exact crossing operators (0 mismatches) and the independent 672-bit MPFR ODE flows (label 7).
- (e) **Producer cap reallocation; binary64 kinematics.** The producer reallocated its gate caps with the total unchanged (G2 3,159.76 CPU-s against a preregistered 2,400; total 4,895.38 <= 5,760 CPU-s). `u_abs` excludes the upstream binary64 rounding of the archived kinematics; the values are exact functions of those binary64 inputs (label 4).

Producer disclosures:

- Crossing: chart-X integrals with index n equal FamId-family integrals with the same n at the permuted Gram matrix (FamHeavy t <-> tbar, FamBeam p1 <-> p2, FamBeamHeavy both); 65 masters per chart, flowed at 640 bits by two routes (A/B agreement >= 177.3 digits, alias >= 47.9 digits at orders -4..0).
- Analytic closed forms agree with the true Laurent expansion to 48.2 digits (< 50, aliasing of the Cauchy circle); the conservative alias estimate enters every u_abs with a 10x allowance (finding b).
- Public end-to-end calibration exists only for FamHeavy (finding d).
- At the crossed FamBeam point D3047 uses cut-carrying masters (14, 21); the other three FamBeam graphs use only cut-free masters (negative control NC1).
- No second numerator implementation (C1 0 mismatches on 19 graphs, C2 worst 2.392e-14) (finding c).
- Gate caps were reallocated with the total unchanged; two numerator jobs were stopped and rerun (finding e).
- Uncertainties exclude upstream binary64 rounding of the archived kinematics.

## Graphs

| display name | cell | stable_id | integral chart | lines | numerator words | exporter C2 | components beyond half unit at 150 digits (review) |
|---|---|---|---|---|---|---|---|
| D1262 | gg-two_loop_born-0 | `e579e9823b113f9e57de264ee4f48c0d` | FamHeavy | 5 | 81 | 2.392e-14 | 4 |
| D2747 | gg-two_loop_born-0 | `9f827433428707c1fe874ffcb863135c` | FamHeavy | 5 | 62 | 6.656e-16 | 0 |
| D2943 | gg-two_loop_born-0 | `b513e513f4a1016cbb1b734a4359823d` | FamHeavy | 5 | 95 | 3.960e-15 | 0 |
| D2946 | gg-two_loop_born-0 | `87fb1813731ac12438ced2fd703b8d75` | FamHeavy | 5 | 95 | 2.171e-15 | 0 |
| D3272 | gg-two_loop_born-0 | `37d27cf100913b44aa154ed4f9f98c01` | FamHeavy | 5 | 95 | 4.553e-15 | 2 |
| D351 | qqbar-two_loop_born-0 | `1e645e0c017514600d67f5274aeb6513` | FamHeavy | 5 | 95 | 1.506e-15 | 4 |
| D3650 | gg-two_loop_born-0 | `312481a2460fa2775e11d5b0fe2ab782` | FamHeavy | 5 | 23 | 9.502e-15 | 4 |
| D5261 | gg-two_loop_born-0 | `f41eb120f6f970294975ccd39f04fffe` | FamHeavy | 5 | 62 | 1.500e-15 | 0 |
| D5283 | gg-two_loop_born-0 | `5ce3f1695b215f313e0c8a8c7817fe7e` | FamHeavy | 5 | 62 | 2.362e-15 | 0 |
| D5536 | gg-two_loop_born-0 | `ea8e8a8f3654e773490f16fb4f62b064` | FamHeavy | 5 | 62 | 1.972e-15 | 0 |
| D671 | qqbar-two_loop_born-0 | `05b613e00128cdebe1c68af8e8b851b2` | FamHeavy | 5 | 62 | 1.294e-15 | 0 |
| D3047 | gg-two_loop_born-0 | `155205fe81f63c288fa467fb9d06841d` | FamBeam | 5 | 95 | 3.477e-15 | 0 |
| D3271 | gg-two_loop_born-0 | `50c954aa5cb47a60a80a62690cee1791` | FamBeam | 5 | 95 | 2.304e-15 | 0 |
| D3312 | gg-two_loop_born-0 | `08898525e66cedbe7cef99fb63a257e3` | FamBeam | 5 | 95 | 2.206e-15 | 0 |
| D5510 | gg-two_loop_born-0 | `8441857642218a3346b3e204d79844d8` | FamBeam | 5 | 62 | 1.820e-15 | 0 |
| D3008 | gg-two_loop_born-0 | `1cf8e009baf8af1272c1e6a7e40fe557` | FamBeamHeavy | 5 | 95 | 6.554e-15 | 1 |
| D3207 | gg-two_loop_born-0 | `2b5a1ccdf862a406dcfb29fcb745b097` | FamBeamHeavy | 5 | 95 | 1.922e-15 | 0 |
| D3210 | gg-two_loop_born-0 | `1be01b146c208a3639ce47598bc5beb7` | FamBeamHeavy | 5 | 95 | 1.882e-15 | 0 |
| D5417 | gg-two_loop_born-0 | `dc57c742145ca2ffe15d3816166a94a0` | FamBeamHeavy | 5 | 62 | 1.235e-15 | 0 |

## Verification

    python3 -B verify.py
    python3 -B verify.py --inject all
    python3 -B verify.py --list-injects

`verify.py` uses the Python 3 standard library only, runs offline and writes nothing (it works from a read-only copy). It checks: the MANIFEST and all pins; schema; 19 = 17 gg + 2 qqbar graphs with 0 duplicate keys and 11 FamHeavy + 4 FamBeam + 4 FamBeamHeavy; the 44 / 44 closure; dispositions, credits, all 7 standing labels in `results.json`, `verification_summary.json` and this README, and findings (a)-(e); the per-graph value digests; 46-digit formatting; outward-rounded `u_abs`, allowance composition and `u_rel`; the zero floor and every `numerical_zero` and `zero_floor_violation` flag; eps^-8..eps^-5 within allowance; gamma_E (Brent-McMillan) and m_t; exact Decimal chart transport (120 digits) for all 12 ordered chart pairs (raw <-> exp, mu = m_t <-> mu^2 = 1) at eps^-4..eps^1, with the allowance of both sides and the bounded eps^-8..eps^-5 terms; and consistency with `verification_summary.json`. Every run also replays 21 negative controls in memory; each must fail. `--inject MODE` applies one of them and exits nonzero with the failing checks; `--inject all` exits 0 only if all are detected.

The high-precision master values are not shipped (pinned in `manifest.json`), so central values are not re-contracted here; everything that does not need them is checked.
