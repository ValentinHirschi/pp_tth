# M8fe7e9b8b1 batch A, final nine: 9 n_l^0 two-loop graphs, gg 6 and qqbar 3 (release with label)

Bare single-graph Born interferences of **9** two-loop n_l^0 graphs of the integral family **M8fe7e9b8b1** (chart FamId): **6** in `gg-two_loop_born-0` and **3** in `qqbar-two_loop_born-0`, at the archived 500 GeV event, orders eps^-4..eps^0 in 4 charts (raw and exp measure x mu = m_t and mu^2 = 1 GeV^2). They are the final nine of batch A (tops with at most 4-line masters). This is the **first public package of M8fe7e9b8b1**, the largest open qqbar n_l^0 integral family (42 open `qqbar-two_loop_born-0` graphs before this package). All 9 graphs are **released with label** after an independent cross-model review (verdict **PASS-WITH-FINDINGS**: 9 release-with-label, 0 plain release, 0 withhold).

- Producer: **Claude Opus 5.5** (exporter numerators, modular IBP reduction of tops 199, 213, 229 and 238, high-precision contraction with the 87-master bank). Independent cross-model reviewer: **GPT 6.3 Astra** (verdict **PASS-WITH-FINDINGS**, 9 release-with-label, 0 plain release, 0 withhold; 4 of 4 calibrators D5541, D2783, D387 and D390 pass, D387/D390 at more than 45 digits; 7,878 modular terms per sample from an independent C++ elimination with 0 mismatches; a 352-row audit at 180 digits; 1,056 transport checks with 0 violations; 4 of 4 negative controls loud). Release steward: Claude Opus 5.5.
- **new_graph_count = 9**: every graph is `not_started` on the dashboard at base revision `753651d1` and in none of the three pending packages before it; no value of any of them is public elsewhere (D291, D304 and D344 appear only as census listings without values in `benchmarks/qqbar-heavy-bubble-chains/results.json`).
- Dashboard move (to be applied by the dashboard steward from `catalogue_entries.json`, after the pending moves of `benchmarks/m0d83a1568c-batchB-5line-9graphs`, `benchmarks/m0d83a1568c-batchA-crossed19` and `benchmarks/m0d83a1568c-batchB2-5line-10graphs`; not by this commit): **9 x `not_started -> complete (release with label)`**
  - `gg-two_loop_born-0`: **1,502 -> 1,508 / 3,313** (+6)
  - `qqbar-two_loop_born-0`: **355 -> 358 / 639** (+3; 281 open)
  - public two-loop coverage: **2,387 -> 2,396 / 4,482 (53.5%)**, 0 duplicates, 0 key collisions
  - family M8fe7e9b8b1 (n_l^0): **9 / 140** graphs public after this package (0 before; gg 6 / 98, qqbar 3 / 42), **131 open**
- **Scope**: this release covers only these 9 graphs. The 22 earlier batch A FamId graphs of the family are **not** released here; the review makes no release decision on them (finding d, `earlier_graphs_not_released`).
- Key: the composite **(stable_id, cell)**. Display names are per cell.

## Quantity and charts

Signed Re and Im of 2 sum_{spins,colours} B^* M_G in GeV^-2: unaveraged, bare, 't Hooft-Veltman scheme (D_s = D = 4 - 2 eps), Feynman gauge, g_s = y_t = 1; gg with physical polarisation sums. m_t = binary64(173.3) = 3048725841497293/17592186044416 GeV. With S the exp|mu=mt Laurent series and L = ln(1/m_t^2):

| chart | relation |
|---|---|
| `raw\|mu=mt` | S e^{-2 gamma_E eps} |
| `exp\|mu=mt` | S |
| `raw\|mu2=1` | S e^{(2L - 2 gamma_E) eps} |
| `exp\|mu2=1` | S e^{2 L eps} |

`raw` is the plain loop measure d^Dk/(i pi^{D/2}) per loop, `exp` the exponential measure e^{eps gamma_E} d^Dk/(i pi^{D/2}) per loop. Each entry gives `re`, `im` (46 significant digits), `u_abs_35d` (35-digit ceiling of the allowance), `u_abs` (printed outward rounding), `u_rel`, `numerical_zero` and the allowance `parts`. eps^-8..eps^-5 are kept as full entries in `vanishing_orders_m8_to_m5` and vanish within `u_abs`. eps^1 is kept as `eps1_beyond_science_orders` (supplementary, informational) and is **null for D2915 and D2918** (finding a). All numbers are copied verbatim from the producer's results; only the chart labels are renamed to the public names. `manifest.json` pins a SHA-256 digest of every graph's numbers, both in this layout and re-assembled in the producer's layout.

Allowance: u_abs_35d = ceil35(10 x alias bound + |route A - route B| + propagated master |A - B| + master serialization + half unit of the printed Re and Im + |Decimal - mpmath| + 1e-95 relative). On numerical zeros (re^2 + im^2 <= u^2), u_abs_35d^2 >= re^2 + im^2. The printed u_abs satisfies Decimal(u_abs) >= Decimal.from_float(float(u_abs)) >= Decimal(u_abs_35d). The allowance excludes upstream binary64 kinematic rounding.

## Standing labels (verbatim from the independent review; all 6 apply to every graph)

1. Gauge-dependent single graph in Feynman gauge. No amplitude or cell completion claim.
2. Archived 500 GeV point only. Bare, unaveraged signed complex Born interference in inverse square GeV with unit couplings and the factor two included.
3. Dimensional scheme fixed to ’t Hooft–Veltman. Raw and exponential measures at top mass and one GeV.
4. Empirical numerical allowances include ten times the alias estimate and exclude upstream binary64 kinematic rounding. Numerical zeros are consistent with zero within allowance.
5. Exporter cross-checks share the numerator implementation. No second independent numerator code.
6. Printed digits beyond the stated allowance are informational. Science orders are minus four through zero.

Rule (verbatim): All graphs inherit every standing label and their own additional labels. This review makes no release decision on the preceding 22 graphs.

## Additional labels per graph (verbatim from the independent review)

#### D0784

`602cac75f1603c7e3462496a5a0384cb`, `gg-two_loop_born-0`, disposition release-with-label. Additional labels:

- Order one is supplementary.

#### D0806

`9b07fe8b7d14bf6a0a675bb86e13504b`, `gg-two_loop_born-0`, disposition release-with-label. Additional labels:

- Order one is supplementary.

#### D291

`b027c4082dc5d441acf007f3e38433a4`, `qqbar-two_loop_born-0`, disposition release-with-label. Additional labels:

- Order one is supplementary.

#### D304

`73002dc6d69710b103c1c15b13597d60`, `qqbar-two_loop_born-0`, disposition release-with-label. Additional labels:

- Order one is supplementary.

#### D1281

`f8a3e59416fb47dcc0170c298e22b31b`, `gg-two_loop_born-0`, disposition release-with-label. Additional labels:

- Order one is supplementary.

#### D1255

`43b4574d9b9537f8aedc5ae469a01f77`, `gg-two_loop_born-0`, disposition release-with-label. Additional labels:

- The real component at epsilon order -3 differs by more than half a printed unit in all four charts at 180 digits. Each discrepancy is below 5.19e-40 of its allowance.
- Order one is supplementary.

#### D344

`372776e6b6c34852b244134b376cfda5`, `qqbar-two_loop_born-0`, disposition release-with-label. Additional labels:

- The real component at epsilon order -3 differs by more than half a printed unit in all four charts at 180 digits. Each discrepancy is below 5.19e-40 of its allowance.
- Order one is supplementary.

#### D2915

`04491bdcfb1acca871455ed0fa73220d`, `gg-two_loop_born-0`, disposition release-with-label. Additional labels:

- The real component at epsilon order -4 differs by more than half a printed unit in all four charts at 180 digits. Each discrepancy is below 5.19e-40 of its allowance.
- The full reduction uses one extra dot seed. Double poles on masters 1, 3, 4 and 28 require master order three for supplementary order one. That order is unavailable and must remain null. All science and pole checks are complete.

#### D2918

`f7495afe6737a1103a17a142b39b0cc5`, `gg-two_loop_born-0`, disposition release-with-label. Additional labels:

- The real component at epsilon order -4 differs by more than half a printed unit in all four charts at 180 digits. Each discrepancy is below 5.19e-40 of its allowance.
- The full reduction uses one extra dot seed. Double poles on masters 1, 3, 4 and 28 require master order three for supplementary order one. That order is unavailable and must remain null. All science and pole checks are complete.

## Findings of the independent review (disclosed; none blocks release with label)

- (a) **Supplementary eps^1 null on D2915 and D2918.** Their reduction coefficients carry 1/eps^2 poles on masters **1, 3, 4 and 28**, so eps^1 would need master order eps^3; the bank is tabulated to eps^2. Chart and transport maps are lower triangular in eps, so all science orders eps^-4..eps^0 and vanishing orders eps^-8..eps^-5 are complete; `eps1_beyond_science_orders` is `null` for both graphs. Top 238 needed **one extra dot seed** beyond the preregistered seeds; the review verified the enlarged system independently.
- (b) **Printed digits vs 180-digit recomputation.** **16** real components on 4 graphs (D1255 and D344 at eps^-3, D2915 and D2918 at eps^-4, each in all four charts) differ from the reviewer's recomputation at **180 digits** by more than half a printed unit. All lie strictly within `u_abs`: the largest is **5.1824846128285114e-40** of its allowance, below the 5.19e-40 of the labels. The audit covered 352 rows (180 science, 144 vanishing, 28 supplementary) with 0 print-replay mismatches, 0 shortfalls (component and modulus), 0 zero-floor and 0 vanishing violations. Rows (verbatim):

| graph | chart | order | component | absolute difference | fraction of allowance | printed units |
|---|---|---|---|---|---|---|
| D1255 | `raw\|mu=mt` | -3 | re | 1.47757666e-107 | 2.4222568212226113e-40 | 1.477576661e+33 |
| D1255 | `raw\|mu2=1` | -3 | re | 1.47757666e-107 | 2.4222568212226113e-40 | 1.477576661e+31 |
| D1255 | `exp\|mu=mt` | -3 | re | 1.47757666e-107 | 2.4222568212226113e-40 | 1.477576661e+33 |
| D1255 | `exp\|mu2=1` | -3 | re | 1.47757666e-107 | 2.4222568212226113e-40 | 1.477576661e+31 |
| D344 | `raw\|mu=mt` | -3 | re | 3.29626422e-107 | 1.8312579002800753e-40 | 3.296264221e+32 |
| D344 | `raw\|mu2=1` | -3 | re | 3.29626422e-107 | 1.8312579002800753e-40 | 3.296264221e+30 |
| D344 | `exp\|mu=mt` | -3 | re | 3.29626422e-107 | 1.8312579002800753e-40 | 3.296264221e+33 |
| D344 | `exp\|mu2=1` | -3 | re | 3.29626422e-107 | 1.8312579002800753e-40 | 3.296264221e+30 |
| D2915 | `raw\|mu=mt` | -4 | re | 2.91773884e-106 | 5.1824846128285114e-40 | 2.917738837e+33 |
| D2915 | `raw\|mu2=1` | -4 | re | 2.91773884e-106 | 5.1824846128285114e-40 | 2.917738837e+31 |
| D2915 | `exp\|mu=mt` | -4 | re | 2.91773884e-106 | 5.1824846128285114e-40 | 2.917738837e+33 |
| D2915 | `exp\|mu2=1` | -4 | re | 2.91773884e-106 | 5.1824846128285114e-40 | 2.917738837e+31 |
| D2918 | `raw\|mu=mt` | -4 | re | 1.67906536e-108 | 6.996105660753499e-42 | 1.679065359e+31 |
| D2918 | `raw\|mu2=1` | -4 | re | 1.67906536e-108 | 6.996105660753499e-42 | 1.679065359e+29 |
| D2918 | `exp\|mu=mt` | -4 | re | 1.67906536e-108 | 6.996105660753499e-42 | 1.679065359e+31 |
| D2918 | `exp\|mu2=1` | -4 | re | 1.67906536e-108 | 6.996105660753499e-42 | 1.679065359e+29 |

- (c) **Single-implementation exporter numerator checks.** C1 (modular direct Feynman-rule evaluation, 3 samples per graph): 0 mismatches on 9 of 9 graphs. Exact C2 (binary64) worst scaled errors: D0784 5.843615389002922e-15, D0806 6.849794814619016e-15, D291 8.500404549416284e-16, D304 5.022187169530094e-16, D1281 2.5306971190986744e-15, D1255 1.6423855388692555e-15, D344 6.000723676003251e-16, D2915 1.6148519128486117e-15, D2918 4.622962756333593e-15 (peak **6.849794814619016e-15**, D0806). The reviewer's exporter replay on D0806, D291, D2918 and D344 gave unchanged exact requests, 0 C1 mismatches and the same C2 peak. An independent C++ bitset elimination (not the producer's compiled modular IBP engine; shared geometry, seed generator and symmetry maps) re-checked all reductions: 106,107 seeds, 1,273,288 equations, 610,737 pivots, no pruning, two fresh 62-bit primes x two eps points, **7,878 terms** per sample, 3,132 vector checks plus 696 additional quark checks, **0 mismatches**. No second, independently written numerator code exists (label 5).
- (d) **Scope: the final nine only.** Rule (verbatim): "All graphs inherit every standing label and their own additional labels. This review makes no release decision on the preceding 22 graphs." The 31 of 31 count measures inventory coverage of the batch A FamId targets; this decision covers only the final nine, and the earlier 22-graph review used a stricter scale threshold. The 22 earlier graphs are listed in `results.json` (`earlier_graphs_not_released`) and stay `not_started`.
- (e) **Calibration, masters, transport and controls.** Calibrators: D2783 14.97 scale digits, 13.56 entry digits, max pull 0.579; D387 45.37 scale digits, max pull 0.102; D390 45.63 scale digits, max pull 0.102; D5541 15.43 scale digits, 15.22 entry digits, max pull 0.3 (all PASS). Masters: 87, six fresh 704-bit samples on an altered lower contour (max scaled difference 3.64e-140), independent 210-digit Fourier extraction (max ratio 2.11e-56), 0 shortfalls. Transport: 1056 identities, 0 violations (worst 0.0851 of the allowance). Negative controls: 4 of 4 loud (perturbed numerator constant rejected on 4 of 4 samples, missing master 4 aborts, printed allowance lowered by one unit flagged, doubled minimum peak pulls rejected).

Review summary (verbatim):

- No required gate failed. D2915 and D2918 have null supplementary order one. The double poles require master order three, outside the bank. All science orders are available.
- 16 real components on D1255, D344, D2915 and D2918 differ by more than half a printed unit. The discrepancies are below 5.19e-40 of the corresponding allowances.
- The numerator reruns share one implementation. The original producer needed an extra dot seed for sector 238. This review independently verified the enlarged system.
- The 31 of 31 count measures inventory coverage. This decision covers only the final nine. The earlier 22-graph review used a stricter scale threshold.
- Release all nine with the standing and graph-specific labels in release.json. No publication performed.

Producer disclosures:

- eps^1 (beyond the science orders) is not computed for D2915 and D2918: their R_r(eps) carry 1/eps^2 poles, so eps^1 would need master eps^3 while the bank of 87 masters is tabulated to eps^2; science orders eps^-4..eps^0 and the vanishing checks eps^-8..eps^-5 are complete (finding a).
- Preregistration deviation: top 238 (D2915, D2918) needed one extra dot seed (R = 1) in addition to the preregistered S = max rank + 1. The first attempt with R = 0 stopped after 18.53 CPU-s with 2 dotted sub-sector integrals outside the 87 masters; it is recorded in the ledger. The same R = 1, S = 4 system was used for the fresh-prime verification.
- Top 199 was reduced as two jobs (D0784, D0806; D291, D304) instead of one; both are fresh-prime verified.
- Ledger booking: the D5541/D2783 public spot check (preregistered in gate 3) ran in the same 0.47 CPU-s step as two negative controls and is booked under gate 4; the perturbed-coefficient control is also booked under gate 4.
- None of the 9 graphs has an earlier reference value from the stage-1 run; the corresponding zero-mismatch summary field is vacuous.
- The 3 qqbar stable_ids D291, D304 and D344 appear only in a census listing (identifier, name and class, no values) of benchmarks/qqbar-heavy-bubble-chains/results.json; value overlap 0.
- Verification depth is the required minimum: 2 fresh verification primes x 2 fresh eps points (23/3001, -37/5003) per reduction job, full unpruned seed system, 0 mismatches.
- Uncertainties exclude upstream binary64 rounding of the archived kinematics.

## Graphs

| display name | cell | stable_id | integral chart | top lines | top mask | words | nonzero master coefficients | C2 worst | eps^1 | re components beyond half unit (review) |
|---|---|---|---|---|---|---|---|---|---|---|
| D0784 | gg-two_loop_born-0 | `602cac75f1603c7e3462496a5a0384cb` | FamId | 5 | 199 | 832 | 5 | 5.843615389002922e-15 | supplementary | 0 |
| D0806 | gg-two_loop_born-0 | `9b07fe8b7d14bf6a0a675bb86e13504b` | FamId | 5 | 199 | 832 | 5 | 6.849794814619016e-15 | supplementary | 0 |
| D291 | qqbar-two_loop_born-0 | `b027c4082dc5d441acf007f3e38433a4` | FamId | 5 | 199 | 263 | 5 | 8.500404549416284e-16 | supplementary | 0 |
| D304 | qqbar-two_loop_born-0 | `73002dc6d69710b103c1c15b13597d60` | FamId | 5 | 199 | 263 | 5 | 5.022187169530094e-16 | supplementary | 0 |
| D1281 | gg-two_loop_born-0 | `f8a3e59416fb47dcc0170c298e22b31b` | FamId | 5 | 213 | 256 | 16 | 2.5306971190986744e-15 | supplementary | 0 |
| D1255 | gg-two_loop_born-0 | `43b4574d9b9537f8aedc5ae469a01f77` | FamId | 5 | 229 | 260 | 15 | 1.6423855388692555e-15 | supplementary | 4 |
| D344 | qqbar-two_loop_born-0 | `372776e6b6c34852b244134b376cfda5` | FamId | 5 | 229 | 294 | 15 | 6.000723676003251e-16 | supplementary | 4 |
| D2915 | gg-two_loop_born-0 | `04491bdcfb1acca871455ed0fa73220d` | FamId | 6 | 238 | 294 | 13 | 1.6148519128486117e-15 | null | 4 |
| D2918 | gg-two_loop_born-0 | `f7495afe6737a1103a17a142b39b0cc5` | FamId | 6 | 238 | 294 | 13 | 4.622962756333593e-15 | null | 4 |

## Verification

    python3 -B verify.py
    python3 -B verify.py --inject all
    python3 -B verify.py --list-injects

`verify.py` uses the Python 3 standard library only, runs offline and writes nothing (it works from a read-only copy). It checks: the MANIFEST and all pins; schema; 9 = 6 gg + 3 qqbar graphs with 0 duplicate keys and the reviewed keys; dispositions, credits, all 6 standing labels and every graph's additional labels in `results.json`, `verification_summary.json` and this README; findings (a)-(e) with their content (eps^1 null exactly on D2915 and D2918, the 16 rounding rows strictly below 5.19e-40 of the allowance, exact C2 values, scope, calibrators); the 22 earlier graphs (none released); the per-graph value digests in both layouts; 46-digit formatting; outward-rounded `u_abs`, allowance composition and `u_rel`; the zero floor and every `numerical_zero` flag; eps^-8..eps^-5 within allowance; gamma_E (Brent-McMillan) and m_t; exact Decimal chart transport (120 digits) for all 12 ordered chart pairs at every order eps^-8..eps^1 that is present (1,056 complex identities; a null eps^1 enters no order <= 0); and consistency with `verification_summary.json`. Every run also replays 31 negative controls in memory; each must fail. `--inject MODE` applies one of them and exits 1 with the failing checks; `--inject all` exits 0 only if every control is detected.

The high-precision master values are not shipped (pinned in `manifest.json`), so central values are not re-contracted here; everything that does not need them is checked.
