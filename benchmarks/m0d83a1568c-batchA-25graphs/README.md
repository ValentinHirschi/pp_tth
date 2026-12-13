# M0d83a1568c batch A: 25 n_l^0 two-loop graphs, gg 17 and qqbar 8 (release with label)

Bare single-graph Born interferences of **25** two-loop n_l^0 graphs of the integral family **M0d83a1568c**: **17** in `gg-two_loop_born-0` and **8** in `qqbar-two_loop_born-0`, at the archived 500 GeV event, orders eps^-4..eps^0 in 4 charts (raw and exp measure x mu = m_t and mu^2 = 1 GeV^2). All 25 graphs are **released with label** after an independent cross-model review (verdict **PASS-WITH-FINDINGS**: 25 release-with-label, 0 plain release, 0 withhold).

- Producer: **Claude Opus 5.5**. Independent cross-model reviewer: **GPT 6.3 Astra** (verdict PASS-WITH-FINDINGS, 25 release-with-label). Release steward: Claude Opus 5.5.
- **new_graph_count = 25**: every graph is `not_started` on the dashboard at base revision `dca96bb6` and no value of any of them is public elsewhere.
- Dashboard move (to be applied by the dashboard steward from `catalogue_entries.json`, not by this commit): **25 x `not_started -> complete (release with label)`**
  - `gg-two_loop_born-0`: **1,454 -> 1,471 / 3,313** (+17)
  - `qqbar-two_loop_born-0`: **340 -> 348 / 639** (+8)
  - public two-loop coverage: **2,324 -> 2,349 / 4,482 (52.4%)**, 0 duplicates, 0 key collisions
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

- (a) **Printed digits vs 145-digit recomputation.** 25 printed components on 11 graphs differ from the reviewer's 145-digit recomputation by more than half a last printed unit (the producer worked at 100 digits). Exact replay reproduces every print. The largest absolute difference is at most 5.726e-105 and each is below 8.50e-48 of its allowance: all lie strictly within `u_abs`. Per graph: D3311 2, D1279 4, D3659 4, D368 4, D2733 1, D5366 1, D5485 3, D657 1, D2738 2, D5006 1, D662 2.
- (b) **Reintegrated master coefficients.** 84 of 140 independently reintegrated master coefficients exceed the uninflated empirical alias estimate (largest ratio 3.4094); all are within the stated tenfold allowance.
- (c) **Mcd bank overlap.** Minimum 27.53 digits against the 28-digit target, limited by the bank's own precision (about 1e-28); largest propagated bank pull 1.3455. The Md5 bank gives no Laurent alias bound, so no pull is defined there; only directly convertible scalar corners are compared.
- (d) **Single numerator implementation.** Exporter checks C1 (modular direct Feynman-rule evaluation): 0 mismatches on 25 of 25 graphs; C2 (binary64): worst scaled error at most 1.01e-14. Six independent reviewer reruns of the exporter (D707, D661, D1758, D5366, D1755, D5006): 0 exact word differences, 0 C1 mismatches, C2 at most 6.55e-15; 6,500 modular reduction comparisons, 0 mismatches. No second, independently written numerator code exists (label 5).
- (e) **19 open graphs excluded.** 19 graphs of the same batch with at most 4 lines (11 FamHeavy, 4 FamBeamHeavy, 4 FamBeam) need master integrals at crossed kinematics; they stay `not_started` and are not in this package: D1262 (gg, FamHeavy), D2747 (gg, FamHeavy), D2943 (gg, FamHeavy), D2946 (gg, FamHeavy), D3008 (gg, FamBeamHeavy), D3047 (gg, FamBeam), D3207 (gg, FamBeamHeavy), D3210 (gg, FamBeamHeavy), D3271 (gg, FamBeam), D3272 (gg, FamHeavy), D3312 (gg, FamBeam), D3650 (gg, FamHeavy), D5261 (gg, FamHeavy), D5283 (gg, FamHeavy), D5417 (gg, FamBeamHeavy), D5510 (gg, FamBeam), D5536 (gg, FamHeavy), D351 (qqbar, FamHeavy), D671 (qqbar, FamHeavy).
- (f) **Binary64 kinematics.** `u_abs` excludes the upstream binary64 rounding of the archived kinematics; the values are exact functions of those binary64 inputs (label 4).

Producer disclosures: analytic masters reach at least 48.2 digits at Laurent level (alias-limited) against a 50-digit target, covered by the tenfold alias term; the producer did not run the M292c53ee32 and Md5b063bf99 bank overlaps (the review did); compute caps were reallocated between gates (total unchanged) and 4 reduction tasks were rerun with more primes, then re-verified.

## Graphs

| display name | cell | stable_id | integral chart | lines | components beyond half unit (review) |
|---|---|---|---|---|---|
| D3311 | gg-two_loop_born-0 | `5020abe6291f7082e8a65042fd757fa7` | FamId | 5 | 2 |
| D1755 | gg-two_loop_born-0 | `02fa1e9019f881c3edea91f0c96cf260` | FamId | 3 | 0 |
| D1758 | gg-two_loop_born-0 | `5022102f1eb379dd785138a6b571553a` | FamId | 3 | 0 |
| D387 | qqbar-two_loop_born-0 | `90c1f527881d1dc6fb52153957a1267d` | FamId | 3 | 0 |
| D390 | qqbar-two_loop_born-0 | `92c196adc50d2f486e79b53fc1867527` | FamId | 3 | 0 |
| D727 | qqbar-two_loop_born-0 | `e85103eed76bd4b1b50cca6d6229b77c` | FamId | 4 | 0 |
| D3007 | gg-two_loop_born-0 | `c527759be5fe337695e567eff45f3acf` | FamId | 5 | 0 |
| D3048 | gg-two_loop_born-0 | `9dfe9f41c263aec46075d6d8ecdbe459` | FamId | 5 | 0 |
| D1279 | gg-two_loop_born-0 | `ba15217874cb113234f4bf6b8f6a67ad` | FamId | 5 | 4 |
| D3659 | gg-two_loop_born-0 | `923f2c7ef584c5d72092ded540b350d2` | FamId | 5 | 4 |
| D368 | qqbar-two_loop_born-0 | `f0317f07dd5d6384f4bffef489c18b4b` | FamId | 5 | 4 |
| D2733 | gg-two_loop_born-0 | `dc61950ca418592110950546b22fa584` | FamHeavy | 5 | 1 |
| D5366 | gg-two_loop_born-0 | `d3bacfd2c638662775bec36e725cc07c` | FamHeavy | 5 | 1 |
| D5485 | gg-two_loop_born-0 | `57cc2472a7d8b191ce95a656b769727e` | FamHeavy | 5 | 3 |
| D657 | qqbar-two_loop_born-0 | `d98db7fc670b60c346f991cdb4805586` | FamHeavy | 5 | 1 |
| D707 | qqbar-two_loop_born-0 | `61d035c931e186d90c72eaff688f028c` | FamHeavy | 4 | 0 |
| D2737 | gg-two_loop_born-0 | `c69454d0a26d665f9005cff2fa1d19be` | FamId | 5 | 0 |
| D2738 | gg-two_loop_born-0 | `9e550e58336b379b6c5c964b2b081d26` | FamId | 5 | 2 |
| D5006 | gg-two_loop_born-0 | `fcd56cbff054b2ad760484b04762a4a6` | FamId | 5 | 1 |
| D5013 | gg-two_loop_born-0 | `461ce333ecb8c7e12e1b5933f6f206ce` | FamId | 5 | 0 |
| D5390 | gg-two_loop_born-0 | `10e79797ec710ae92cb7589a0fbe08e6` | FamId | 5 | 0 |
| D5426 | gg-two_loop_born-0 | `ec00ff185762c7473dc1492c0b506740` | FamId | 5 | 0 |
| D5544 | gg-two_loop_born-0 | `8d23611c20ceeb53e777918bb37d8e38` | FamId | 5 | 0 |
| D661 | qqbar-two_loop_born-0 | `9db4b0682d5dd3914436e68430021c58` | FamId | 5 | 0 |
| D662 | qqbar-two_loop_born-0 | `6b993d7cb8fae5856800c20a163a39ec` | FamId | 5 | 2 |

Existing mentions of these stable_ids in other benchmarks carry no values:

- D1755 (gg-two_loop_born-0): `benchmarks/two-loop-gg-full-family-inventory.json`, example graph of a propagator-topology inventory row (no value)
- D387 (qqbar-two_loop_born-0): `benchmarks/qqbar-exact-zero-graphs/controls.json`, reviewer control of the exact-zero screen: massive loop line, not scaleless, not evaluated (no value)
- D387 (qqbar-two_loop_born-0): `benchmarks/qqbar-exact-zero-graphs/results.json`, same control, verdict not evaluated (no value)
- D387 (qqbar-two_loop_born-0): `benchmarks/qqbar-exact-zero-graphs/selection.json`, same control in the selection list (no value)
- D387 (qqbar-two_loop_born-0): `benchmarks/qqbar-heavy-bubble-chains/results.json`, classification row (coupled, top loop) of a census (no value)
- D390 (qqbar-two_loop_born-0): `benchmarks/qqbar-heavy-bubble-chains/results.json`, classification row (coupled, top loop) of a census (no value)

## Verification

    python3 -B verify.py
    python3 -B verify.py --inject all
    python3 -B verify.py --list-injects

`verify.py` uses the Python 3 standard library only, runs offline and writes nothing (it works from a read-only copy). It checks: the MANIFEST and all pins; schema; 25 = 17 gg + 8 qqbar graphs with 0 duplicate keys; dispositions, credits, all 6 standing labels in `results.json`, `verification_summary.json` and this README, and findings (a)-(f); the per-graph value digests; 46-digit formatting; outward-rounded `u_abs`, allowance composition and `u_rel`; the zero floor and every `numerical_zero` flag; eps^-8..eps^-5 within allowance; gamma_E (Brent-McMillan) and m_t; exact Decimal chart transport (120 digits) for all 12 ordered chart pairs (raw <-> exp, mu = m_t <-> mu^2 = 1) at eps^-4..eps^1, with the allowance of both sides and the bounded eps^-8..eps^-5 terms; and consistency with `verification_summary.json`. Every run also replays 15 negative controls in memory (manifest tamper, value tamper, u_abs minus one unit, zero-floor breach, zero-flag flip, chart-transport break, missing graph, duplicate graph, missing standing label in three places, missing reviewer credit, eps^-5 breach, bad schema, cell swap); each must fail. `--inject MODE` applies one of them and exits nonzero with the failing checks.

The high-precision master values are not shipped (pinned in `manifest.json`), so central values are not re-contracted here; everything that does not need them is checked.
