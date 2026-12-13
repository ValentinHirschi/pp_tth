# M0d83a1568c batch B: 9 n_l^0 two-loop graphs with 5-line masters, gg 6 and qqbar 3 (release with label)

Bare single-graph Born interferences of **9** two-loop n_l^0 graphs of the integral family **M0d83a1568c**: **6** in `gg-two_loop_born-0` and **3** in `qqbar-two_loop_born-0`, at the archived 500 GeV event, orders eps^-4..eps^0 in 4 charts (raw and exp measure x mu = m_t and mu^2 = 1 GeV^2). These are the first public M0d83a1568c graphs whose reductions need 5-line master integrals. All 9 graphs are **released with label** after an independent cross-model review (verdict **PASS-WITH-FINDINGS**: 9 release-with-label, 0 plain release, 0 withhold).

- Producer: **Claude Opus 5.5**. Independent cross-model reviewer: **GPT 6.3 Astra** (verdict PASS-WITH-FINDINGS, 9 release-with-label; independent IBP solver, independent 512-bit two-radius ODE integration of all 43 masters, 160-digit contraction). Release steward: Claude Opus 5.5.
- **new_graph_count = 9**: every graph is `not_started` on the dashboard at base revision `195ec452`, and no value of any of them is public elsewhere (no stable_id occurs in any other benchmark).
- Dashboard move (to be applied by the dashboard steward from `catalogue_entries.json`, not by this commit): **9 x `not_started -> complete (release with label)`**
  - `gg-two_loop_born-0`: **1,471 -> 1,477 / 3,313** (+6)
  - `qqbar-two_loop_born-0`: **348 -> 351 / 639** (+3)
  - public two-loop coverage: **2,349 -> 2,358 / 4,482 (52.6%)**, 0 duplicates, 0 key collisions
- Key: the composite **(stable_id, cell)**. Display names are per cell.

## Quantity and charts

Signed Re and Im of 2 sum_{spins,colours} B^* M_G in GeV^-2: unaveraged, bare, 't Hooft-Veltman scheme (D_s = D = 4 - 2 eps), Feynman gauge, g_s = y_t = 1; gg with physical polarisation sums. m_t = binary64(173.3) = 3048725841497293/17592186044416 GeV. With S the exp|mu=mt Laurent series and L = ln(1/m_t^2):

| chart | relation |
|---|---|
| `raw|mu=mt` | S e^{-2 gamma_E eps} |
| `exp|mu=mt` | S |
| `raw|mu2=1` | S e^{(2L - 2 gamma_E) eps} |
| `exp|mu2=1` | S e^{2 L eps} |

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

- (a) **Printed digits vs 160-digit recomputation.** 17 imaginary components on 4 graphs (D1759 4, D391 4, D1831 5, D198 4) differ from the reviewer's 160-digit recomputation by more than half a last printed unit (0.83 to 656 units of the 46-digit print; the producer worked at 100 digits). All lie strictly within `u_abs`: the largest difference is 5.708e-52 of its allowance (< 5.71e-52). The full table is in `results.json` (`findings.a_print_digits_vs_160_digit_recomputation.rows`).
- (b) **Single numerator implementation.** Exporter checks C1 (modular direct Feynman-rule evaluation): 0 mismatches on 9 of 9 graphs; C2 (binary64): worst scaled error at most 1.05e-14 (producer 1.005e-14, reviewer-reported 1.044e-14). Four reviewer replays of the exporter (D1759, D3685, D391, D601): exact requests match, 0 C1 failures. The reduction was checked with a separate sparse modular IBP solver that does not use the producer's engine: 36 graph-point checks, 0 mismatches. No second, independently written numerator code exists (label 5).
- (c) **ODE integration shares the infinity-series solver.** The reviewer integrated all 43 masters with an independent 512-bit rational Taylor recurrence on two 20-point circles (radii 1/1024 and 1/1500), without the producer's transport, but with the producer's infinity-series solver. The leading boundary limits of all 10 new 5-line masters were verified independently (maximum scaled error 6.756e-146).
- (d) **43-master numerical subset.** The differential matrix has 94 rows; the closed numerical subset has 43 masters (5-line blocks 151, 199, 217, 218 with 10 five-line masters). Five graphs have six-line tops (D1831, D601, D198, D1469, D1483); they reduce onto these masters, which does not imply six-line master coverage.
- (e) **55 open graphs excluded.** 13 FamId graphs of the same census need master blocks that were not flowed: D0735 (gg), D1241 (gg), D1245 (gg), D1314 (gg), D1396 (gg), D3009 (gg), D3208 (gg), D330 (qqbar), D334 (qqbar), D3437 (gg), D3459 (gg), D3642 (gg), D557 (qqbar). 42 graphs need masters at crossed kinematics (22 FamHeavy, 10 FamBeamHeavy, 10 FamBeam): D0726 (gg, FamHeavy), D1240 (gg, FamHeavy), D1243 (gg, FamHeavy), D1316 (gg, FamBeamHeavy), D1324 (gg, FamBeam), D1326 (gg, FamHeavy), D1365 (gg, FamHeavy), D1369 (gg, FamBeamHeavy), D1400 (gg, FamBeam), D1453 (gg, FamHeavy), D1460 (gg, FamHeavy), D1536 (gg, FamBeamHeavy), D1543 (gg, FamBeamHeavy), D1552 (gg, FamBeam), D1566 (gg, FamBeam), D1756 (gg, FamHeavy), D1825 (gg, FamHeavy), D189 (qqbar, FamHeavy), D2944 (gg, FamBeam), D2972 (gg, FamHeavy), D3019 (gg, FamBeamHeavy), D3236 (gg, FamBeamHeavy), D3273 (gg, FamBeam), D3283 (gg, FamHeavy), D329 (qqbar, FamHeavy), D332 (qqbar, FamHeavy), D3416 (gg, FamHeavy), D3420 (gg, FamHeavy), D3641 (gg, FamHeavy), D3672 (gg, FamHeavy), D3675 (gg, FamHeavy), D3707 (gg, FamBeamHeavy), D3710 (gg, FamBeamHeavy), D3720 (gg, FamBeam), D3728 (gg, FamBeam), D388 (qqbar, FamHeavy), D559 (qqbar, FamBeamHeavy), D567 (qqbar, FamBeam), D569 (qqbar, FamHeavy), D584 (qqbar, FamHeavy), D588 (qqbar, FamBeamHeavy), D605 (qqbar, FamBeam). All stay `not_started` and are not in this package.
- (f) **Binary64 kinematics.** `u_abs` excludes the upstream binary64 rounding of the archived kinematics; the values are exact functions of those binary64 inputs (label 4).

Producer disclosures:

- Scope: 9 of 22 FamId targets of the census were harvested; 4 of 19 five-line blocks (151, 199, 217, 218) and none of the 6-line blocks were flowed. The master file keeps its requested name but holds 43 masters (39 at 384 bits and 4 for a spot check).
- No 640-bit system was run, so that requirement is untested; the cross-system shared-master check is vacuous because all flowed blocks lie in one system.
- Masters: route A/B agreement at least 68.3 digits and alias at least 47.4 digits at Laurent level (orders -4..0); 33 shared masters with at most 4 lines reproduce the batch A values to at least 60.7 digits.
- The transport kernel gained a per-step row normalisation (fixed-point underflow for high-degree row denominators); it is validated through the 33 shared masters and route A/B agreement.
- The producer's fresh-prime verifier uses the same compiled IBP engine as the construction; the independent review supplied a separate solver (finding b).
- The producer checked the boundary data of the 10 new 5-line masters only through block-solve residuals and route A/B; the review verified them independently (finding c).
- Compute caps were reallocated between gates with the total unchanged; failed or stopped steps are in the producer ledger.

## Graphs

| display name | cell | stable_id | integral chart | lines | 5-line blocks | im components beyond half unit (review) |
|---|---|---|---|---|---|---|
| D1759 | gg-two_loop_born-0 | `5afea0a20e59ef937e9a32d33d7d6d8c` | FamId | 5 | 217 | 4 |
| D3685 | gg-two_loop_born-0 | `bccdde9babd8b54bc488aec32876bd6e` | FamId | 5 | 218 | 0 |
| D3693 | gg-two_loop_born-0 | `2be3944c87e567618ee2ac1c9a630450` | FamId | 5 | 218 | 0 |
| D391 | qqbar-two_loop_born-0 | `80f6ba1dfa07e78a748bdd9716971605` | FamId | 5 | 217 | 4 |
| D1831 | gg-two_loop_born-0 | `542cce1f042f773511b7ebbcbdf3e93a` | FamId | 6 | 217 | 5 |
| D601 | qqbar-two_loop_born-0 | `7ae7c0aab6c9a17214693186b471e7fd` | FamId | 6 | 151, 199 | 0 |
| D198 | qqbar-two_loop_born-0 | `69c6a00a240726773adb8090dcdc52ca` | FamId | 6 | 217 | 4 |
| D1469 | gg-two_loop_born-0 | `7f6346e185837905dbb8e199d80fab52` | FamId | 6 | 218 | 0 |
| D1483 | gg-two_loop_born-0 | `1315c0aa70e98475483c3fce976a0b7a` | FamId | 6 | 218 | 0 |

## Verification

    python3 -B verify.py
    python3 -B verify.py --inject all
    python3 -B verify.py --list-injects

`verify.py` uses the Python 3 standard library only, runs offline and writes nothing (it works from a read-only copy). It checks: the MANIFEST and all pins; schema; 9 = 6 gg + 3 qqbar graphs with 0 duplicate keys; dispositions, credits, all 6 standing labels in `results.json`, `verification_summary.json` and this README, and findings (a)-(f); the 55 open graphs (none released); the per-graph value digests; 46-digit formatting; outward-rounded `u_abs`, allowance composition and `u_rel`; the zero floor and every `numerical_zero` flag; eps^-8..eps^-5 within allowance; gamma_E (Brent-McMillan) and m_t; exact Decimal chart transport (120 digits) for all 12 ordered chart pairs (raw <-> exp, mu = m_t <-> mu^2 = 1) at eps^-4..eps^1, with the allowance of both sides and the bounded eps^-8..eps^-5 terms; and consistency with `verification_summary.json`. Every run also replays 18 negative controls in memory (manifest tamper, value tamper, u_abs minus one unit, zero-floor breach, zero-flag flip, chart-transport break, missing graph, duplicate graph, missing standing label in three places, missing reviewer credit, eps^-5 breach, bad schema, cell swap, dropped finding, changed verdict, released graph listed as open); each must fail. `--inject MODE` applies one of them and exits nonzero with the failing checks.

The high-precision master values are not shipped (pinned in `manifest.json`), so central values are not re-contracted here; everything that does not need them is checked.
