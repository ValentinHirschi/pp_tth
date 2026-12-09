# Direct Feynman-parameter evaluation of T1 rows 39–44: native sectors 213 (39/40), 87 (41/42) and 151 (43/44)

**Result: no defect.** T1[39,40] (native mask 213, T1 sector 87), T1[41,42] (native mask 87, T1 sector 91) and T1[43,44] (native mask 151, T1 sector 93) are computed directly from their momentum-space definitions. No T1 boundary value, transport, IBP table or repo native↔paper map is used as input.

- **Physics charts.** At the archived 500 GeV and fixed-mass paper1 charts there are 60 direct values (6 rows × weights 0–4 × 2 charts). Each one agrees with **both** T1 boundary transports (s4 and s0, 60 comparisons each), with the e951f88 native bank and with compiled PentagonFunctions++ qd.
- **Largest differences.** **1.38 × 10⁻¹³** at 500 GeV (row 44, weight 4) and **8.47 × 10⁻¹²** at paper1 (row 44, weight 4).
- **Fresh 500.774 GeV chart (new).** The direct values were frozen before any reference was read, and they agree with e951f88 and with compiled values to **≤ 1.33 × 10⁻¹³**.
- **Independent review.** The review ([`review/`](review/REVIEW.md), verdict CONDITIONALLY_APPROVED, physics PASS-NO-DEFECT) reproduced all six rows with no shared code. Rows 41–44 used a zero-rotation 1D polylog reduction accurate to 37 digits, and rows 39/40 a separate 2D exact-ε-series method. Its blind fresh values agree with ours as well.
- **Release blockers.** The review raised four release blockers (PKG-1, PKG-2, DOC-1, ERR-1), and all four are resolved here (see [Review findings and how they are resolved](#review-findings-and-how-they-are-resolved)).
- **Acceptance test.** The release acceptance test (`revised_check.py`, converged error model) passes for all 550 comparisons with worst ratio 0.18, and all 105 negative controls are detected.

This package publishes an earlier, unpublished campaign draft (`reduction/t1_box_direct/` in the shared campaign checkout, which stays untouched). The engine, inherited checker and frozen direct receipt `633c38cd…` are copied **byte for byte**. `pins.py` and `published_pins.json` are reduced to rows 39–44.

| Chart | Direct values | Blind? | References | Max \|diff\| | Worst diff/tol |
| --- | ---: | --- | --- | ---: | ---: |
| archived 500 GeV (binary64 chart of the D0937 bank) | 30 | yes (inherited receipt frozen before T1 values were read) | s4, s0 (D0937); e951f88; compiled qd; review 1D (41–44) | 1.38e−13 | 0.119 |
| fixed-mass paper1, 1054.8 GeV | 30 | yes (same receipt) | same | 8.47e−12 | 0.176 |
| **fresh 500.774 GeV, exact h = (1250/1733)²** (new) | 30 | yes (frozen 2026-12-09T11:26:42Z) | e951f88; compiled qd; review blind fresh | 1.33e−13 | 0.141 |
| published s1, s4 (rows 39–44); s2, s3 (rows 41–44) | 100 | yes (same receipt) | arXiv 30-digit benchmarks; review 1D (41–44) | 1.3e−7 (s3, row 41) | 0.173 |

Tolerance (inherited rule): |direct − ref| ≤ 5 × (sum of direct error scopes + reference error) + 2 × 10⁻¹⁵ max(1, |ref|). Release scopes are described in [Error model](#error-model-converged-scopes-and-calibration). The inherited `check.py`, which uses the older and looser scopes, also still passes (worst ratio 0.17).

## What is validated, and how independently

* **Direct scalar validation (this package).** Each row is evaluated from the paper's definitions only: T1 eq. (3.1)–(3.2) of arXiv:2312.08131v2, the published insertion and the chart.
* **Independent direct validation (the review).** The review used separate code that shares nothing with this package ([REVIEW.md](review/REVIEW.md), milestone SHA-256 `d3484f46…`):
  * Rows 41–44 come from an exact 1D polylog reduction, with no contour angle and no Cauchy circle. It agrees with compiled values to ≤ 9 × 10⁻³⁷ at all three charts and with the published 30-digit pins at s1–s4.
  * Rows 39/40 come from a 2D exact-ε-series clongdouble method.
  * **Blind:** only the reviewer's fresh chart ([blind_fresh_freeze.json](review/blind_fresh_freeze.json), frozen 2026-12-09T11:48:08Z, `d128e9eb…`) was computed before any fresh reference was read. Its archived, paper1 and s1–s4 values were computed with references available.
  * `review_replay.py` re-runs the reviewer's solver (shipped byte-identical) and reproduces the blind fixture. Rows 41–44 agree to ≤ 4.6e−37, and rows 39/40 bit for bit.
* **DE and compiled cross-checks (references).** The D0937 s4/s0 transports and the e951f88 bank all transport the same 2024 AMFlow s0 boundary with the published DEs. Compiled PentagonFunctions++ v5.0.1 has its own boundary and paths. Agreement with both families tests the direct route against two different references. Those references are not independent of each other beyond the boundary.
* **Native word identity.** The native sector-87/213/151 box words (unit corner and doubled K line) are evaluated from **native** kinematics. Their ε⁻⁴…ε¹ coefficients equal row/insertion: 144 entries at the inherited charts and 36 at fresh, with worst ratios 0.0038 and 0.00089. This fixes normalization, sign, propagator-sign convention, the √G₁/√G₃/√G₄ sheet and the native↔paper word identity.
* **Not claimed:**
  * **Upstream parent/numerator coverage.** These rows enter the signed sector-87/213/151 Born sums ([NONPLANAR_SECTOR87.md](../NONPLANAR_SECTOR87.md), [NONPLANAR_SECTOR213.md](../NONPLANAR_SECTOR213.md), [NONPLANAR_SECTOR151.md](../NONPLANAR_SECTOR151.md)) only as transported masters. IBP reduction, numerators, colour and helicity weights are not checked here.
  * **Born increments.** There is **no new Born increment** and no physical total. The direct values match the transported masters far below the precision of those sums.
  * **Rows 39/40 at s2 and s3.** These are above threshold (q²/m_T² = 5.96 and 4.05). They are not evaluated by this package or by the review.
  * **Weights ≥ 5.** The receipts carry ε⁵…ε⁷ coefficients, but no transport, benchmark or compiled reference exists beyond weight 4. Weight 5 is compared only with the review's values (informational, `revised_check.json`). There it agrees within the combined modelled errors. At fresh row 40 the reviewer's own weight-5 error (1.3e−9) dominates.

### Earlier published checks (credited)

* **Z crossing, via 45/46 (a different chart).** The [T1[45,46] package](../t1_45_46_direct/README.md) checked T1[45,46](E) = T1[39,40](E_Z) (v12↔v23, v34↔v15) against compiled archived_Z at ratio 0.12. That validates rows 39/40 at the **crossed** archived event E_Z. This package validates them at the original charts E. The review additionally notes T1[41,42](E_Z) = T1[43,44](E), so the 41/42 and 43/44 pairs are also crossing partners.
* **Row 41 box, via sector 87.** [NONPLANAR_SECTOR87.md](../NONPLANAR_SECTOR87.md) checked the f = 0 box directly, for row 41 only, at the 10⁻⁵ level. Here row 42 (f = 1) is also checked directly.
* **Transports versus compiled.** [compiled_tth](../../benchmarks/oracle/compiled_tth/README.md) and [native_planar](../../benchmarks/oracle/native_planar/README.md) compare all T1 rows, including 39–44, as DE versus compiled, not direct.

## Method (inherited, unchanged)

* **Analytic parts.** `box_direct.py` integrates the massless l₂ bubble in closed form, including the (−1)^{a₁+a₂} of the Minkowski lines. The outer box is (−1)³ times its Euclidean-sign Lee–Pomeransky integral. x_F (power f + ε) and the massless line x_N are integrated analytically.
* **Projective 2-D integral.** Variables with a negative coefficient in e are rotated x → x e^{iθ}, with the direction fixed by Im e < 0 (the +i0 lip). The integral is then sector-decomposed.
* **Analytic continuation.** Endpoint subtractions at finite complex ε give the continuation on |ε| = 0.15.
* **Quadrature.** Tanh-sinh at level 5 on 48 circle points, followed by a discrete Cauchy transform, gives the Laurent coefficients.
* **Lip check.** `lip_check` follows arg P from P − i0 along the rotation homotopy. All 32 inherited and 6 fresh main jobs pass.

**Conventions.**

* Raw canonical rows: the published insertion times the integral.
* Measure d^dl/(iπ^{d/2}) per loop, d = 4 − 2ε, ρᵢ = q² − m² + i0.
* No e^{εγ_E}. m_t² = μ² = 1.
* Weights 0–4 = ε⁰…ε⁴.
* Principal roots.
* s1–s4 carry (m_T²)^{−2ε} relative to the m_T² = 1 evaluation.

**h at 500 GeV.** The archived chart uses the binary64 value of h; fresh and paper1 use exact rationals. The review notes that rows 41–44 (native masks 87/151) are algebraically independent of h, while rows 39/40 depend on it. The binary64-versus-decimal shift of T1[39] at 500 GeV is 1.3e−15, below this route's resolution.

## Independently derived routing, roots and sheet (`routing.py`)

Stdlib only. It reads no T1 value, no repo native↔paper map and not `box_direct.py`. It runs at archived, paper1 and fresh.

* **Paper side.** ρ₁…ρ₈ are parsed from the literal arXiv propagator lines ([upstream-paper-lines.json](../t1_45_46_direct/upstream-paper-lines.json); integral_families.tex SHA-256 re-verified). Each row's line set comes from its pinned `Topology[...]`. The paper Gram matrix is solved exactly from p_i², the cyclic v_{i,i+1} and momentum conservation.
* **Native side.** The sector bitmasks are decoded against `LINES` of [three_line_sunsets.py](../cluster/three_line_sunsets.py), parsed with `ast`, and the native Gram matrix is built from (h, s, t13, t14, t23, t24).
* **Matching.** Masses and all six squared distances must match exactly. The result is the **unique** bijection 213↔39/40, 87↔41/42, 151↔43/44 at every chart. The review's exhaustive search over all 56 five-line subsets × 4 crossings independently gives the same bindings, with the bubble ρ₅↔ρ₇ swap as the only extra freedom.
* **Roots.** The published radicands of √G₁/√G₃/√G₄, evaluated exactly, equal the Källén function of the matched **native** box's external invariants. All nine are positive, so the principal roots are real. The sheet sign is fixed by the native identity and the other-sheet controls.
* **Charts.** The archived and paper1 charts of e951f88 `events.json` equal the D0937 bank charts.
* **Controls (4 per chart, all detected).** t13 × (1 + 10⁻⁶), v15 × (1 + 10⁻⁶), the crossing and the beam swap each break the matching.

## Error model: converged scopes and calibration

Release scopes, each the largest |variant − reference run| over weights 0–4:

* **Quadrature:** level 6 versus level 5, at θ = 0.7.
* **Cauchy:** r = 0.09/40 versus 0.15/48.
* **Roundoff:** clongdouble versus complex128.
* **Contour (converged):** the larger of |θ − 0.7| for θ ∈ {0.35, 1.15}, all at **level 6** ([rescope.json](receipts/rescope.json), 76 jobs).

These are modelled budgets, not rigorous bounds.

**Why the contour scope changed (review ERR-1).** The inherited contour variants ran θ = 0.35 and 1.15 at **level 5**. For rows 41–44 the linear factor e has a real pole at u* = 1/(1 + v45). Rotating by θ = 0.35 leaves only a narrow analytic strip there, and at level 5 tanh-sinh is still pre-asymptotic. The variant error is therefore quadrature under-convergence, not contour dependence. At paper1 (v45 = 37.05) it reached 2.0e−6 (41/42) and 2.7e−5 (43/44), and at 500 GeV and fresh 2.8e−9. At level 6 the same θ variants collapse by 10⁴–10⁷, to the converged contour spreads below. The level-5 spread is kept as a **diagnostic** in the receipts. It inflated the inherited tolerances by 10³–10⁷ for rows 41–44.

**Cauchy on dotted rows.** For rows 40/42/44 (ε⁻³ pole), the smaller circle r = 0.09 amplifies complex128 roundoff roughly as r⁻⁷. The review measured 2.2–2.9e−12 at r = 0.09 against 1.2–3.8e−13 at r = 0.15. The Cauchy scope (~2e−12) on these rows is therefore a conservative roundoff bound, not the r = 0.15 aliasing.

**Calibration.** The true discrepancy is taken against compiled qd (accurate to ~1e−25) at the three charts. Each entry is the maximum over weights 0–4. The full table, including s1–s4, is in [results.json](results.json).

| Chart | Row | True discrepancy | Revised budget | Inherited budget (level-5 θ) | True / revised |
| --- | ---: | ---: | ---: | ---: | ---: |
| 500 GeV | 39 / 40 | 1.2e−14 / 6.3e−14 | 3.1e−14 / 1.3e−12 | 3.4e−14 / 1.3e−12 | 0.38 / 0.05 |
| 500 GeV | 41 / 42 | 1.1e−14 / 1.3e−13 | 2.2e−14 / 2.4e−12 | 8.0e−10 / 2.8e−9 | 0.49 / 0.06 |
| 500 GeV | 43 / 44 | 4.9e−15 / 1.4e−13 | 9.5e−15 / 2.3e−12 | 4.9e−10 / 2.8e−9 | 0.52 / 0.06 |
| paper1 | 39 / 40 | 1.5e−14 / 3.1e−14 | 3.0e−14 / 1.2e−12 | 2.6e−14 / 1.2e−12 | 0.50 / 0.03 |
| paper1 | 41 / 42 | 1.3e−12 / 2.0e−12 | 2.0e−12 / 5.8e−12 | 1.4e−6 / 2.0e−6 | 0.65 / 0.35 |
| paper1 | 43 / 44 | 6.5e−12 / **8.5e−12** | 7.7e−12 / 1.3e−11 | 2.0e−5 / **2.7e−5** | 0.85 / 0.64 |
| fresh | 39 / 40 | 1.0e−14 / 4.8e−14 | 2.8e−14 / 1.3e−12 | 2.8e−14 / 1.3e−12 | 0.36 / 0.04 |
| fresh | 41 / 42 | 1.2e−14 / 1.3e−13 | 1.8e−14 / 2.3e−12 | 8.2e−10 / 2.8e−9 | 0.71 / 0.06 |
| fresh | 43 / 44 | 4.5e−15 / 1.0e−13 | 1.0e−14 / 2.2e−12 | 5.3e−10 / 2.8e−9 | 0.43 / 0.05 |

Across all 38 (chart, row) pairs, including s1–s4, the true discrepancy is ≤ 0.92 × the revised budget. So the revised budget is credible, and with the factor 5 the acceptance ratios are ≤ 0.18.

* **Accuracy limit at paper1.** The main runs at paper1 and s1–s3 are limited by level-5 quadrature: the true discrepancy is close to the quadrature scope.
* **Contour spreads at level 6** for rows 39/40 at 500 GeV are 6.2e−15 / 3.2e−14. The inherited draft had quoted "≤ 1e−14" for row 40, but it is 3.2e−14.

**Published benchmarks.** These are evaluated at the published charts rescaled to m_T² = 1. The differences are larger in absolute terms: 1.3e−7 at s3 row 41 and 8.8e−8 at s1 row 43, limited by level-5 quadrature. The worst ratio is 0.17. s2/s3 rows 39/40 are not evaluated (above threshold, see above). All physics charts have q²/4m_T² = 0.130.

## Native words: Laurent coefficients

These are from the main runs, from **native** kinematics, raw measure with m_t² = μ² = 1. For the unit corners the ε⁻⁴…ε⁻² coefficients are ≤ 1e−16 (exactly zero analytically). The doubled-K words start at ε⁻³. For example, the sector-87 ε⁻³ coefficient equals −5/(12 v15 v45), matching the published weight-0 value −5/12 of row 42. Paper1 and the variants are in the receipts.

| Chart | Native sector | Word | ε⁻¹ | ε⁰ | ε¹ |
| --- | ---: | --- | --- | --- | --- |
| 500 GeV | 87 | unit corner | +0.5871697388 − 0.5990609254i | +2.5720574276 + 1.4240222978i | +1.4426060478 − 0.0682457624i |
| 500 GeV | 151 | unit corner | +0.5831333832 − 0.5822837588i | +2.6436156781 + 1.3780320739i | +1.8432464018 − 0.0511490539i |
| 500 GeV | 213 | unit corner | −0.1826781138 − 1.6476476836i | +4.8977292618 − 3.0540235368i | +10.4760760419 − 5.1268094232i |
| 500 GeV | 87 | doubled K line | +0.2713011257 − 0.1474843564i | −0.1479530289 + 0.6257746759i | −0.2721556694 − 0.6339341108i |
| 500 GeV | 151 | doubled K line | +0.2682445533 − 0.1530229169i | −0.1951319593 + 0.6445663076i | −0.3770837148 − 0.6373454514i |
| 500 GeV | 213 | doubled K line | −0.1900049744 − 0.7074000865i | +1.1642313401 − 0.0408130382i | +0.5886624905 + 0.0725764888i |
| fresh | 87 | unit corner | +0.5862365961 − 0.5982598130i | +2.5642827609 + 1.4241279381i | +1.4257350664 − 0.0736344915i |
| fresh | 151 | unit corner | +0.5819447282 − 0.5804497709i | +2.6354016713 + 1.3770712774i | +1.8346775229 − 0.0589540372i |
| fresh | 213 | unit corner | −0.1806406608 − 1.6445177405i | +4.8904471797 − 3.0329365696i | +10.4199919492 − 5.0823520459i |
| fresh | 87 | doubled K line | +0.2706936568 − 0.1469171369i | −0.1475665871 + 0.6237823048i | −0.2690781304 − 0.6334318619i |
| fresh | 151 | doubled K line | +0.2672649225 − 0.1522611809i | −0.1967516781 + 0.6421966136i | −0.3758890003 − 0.6376867352i |
| fresh | 213 | doubled K line | −0.1854734039 − 0.7063377065i | +1.1643503035 − 0.0338916016i | +0.5854818704 + 0.0763485444i |

## Negative controls and what they can detect

All controls below are evaluated against the **release** tolerance (`revised_check.json`, 105/105 detected). The reference is the s4 transport, or e951f88 at fresh.

| Control | Where | Required | Weakest observed | Detects |
| --- | --- | --- | --- | --- |
| other i0 lip (θ = −0.7) | 6 rows × 3 charts | ≥ 10³ × tol | 1.0 × 10¹³ | wrong Feynman prescription / sheet of the rotated contour |
| other root sheet (−√G) | rows 39/41/43 × 3 charts | ≥ 10³ | 1.5 × 10¹³ | sign of the leading-singularity root |
| Euclidean-sign propagators (extra −1 for the dot) | rows 40/42/44 × 3 charts | ≥ 10³ | 2.9 × 10¹⁴ | propagator-sign convention |
| e^{2εγ_E} normalization | all rows × 3 charts | ≥ 10³ | 1.3 × 10¹² | measure convention |
| row interchange, dotted (42↔44, 40↔44, 40↔42) and unit (39↔41, 39↔43, 41↔43, new) | 3 charts | ≥ 10³ | 3.1 × 10¹³ / 4.2 × 10¹² | row labelling / native↔paper permutation |
| 1e−6 kinematic shifts of v12, v23, v15, v34, m_T² (21 controls; new: row 43 v34 and row 44 m_T² at all charts, row 41 v15 at fresh) | 3 charts | > 1 (resolved) | 8.0 × 10⁵ (paper1, row 43, v34); 1.1 × 10⁶ (paper1, row 41, v15); others ≥ 1.6 × 10⁷ | kinematic chart errors at the 10⁻⁶ level |
| routing: t13 or v15 × (1 + 10⁻⁶), crossing, beam swap | 3 charts | match broken | all broken | wrong chart or crossing in the box identification |
| replay mutations: pin digit, fresh coefficient, bank byte, compiled row swap, level-6 contour coefficient, stray sector-118 file | clean archive | verifier fails | all rejected | altered inputs, receipts or package file set |

* **Inherited tolerance was too loose for some controls.** Under the inherited tolerance, the paper1 row-43 v34 control would **fail** (0.31 × tol). Row 41 v15 at paper1 was resolved by only 1.49, and the γ_E control by 5.1 × 10⁵. Under the converged scopes these become 8.0 × 10⁵, 1.1 × 10⁶ and ≥ 1.3 × 10¹².
* **Bubble swap not tested.** The bubble 1/z5 ↔ 1/z7 symmetry recommended by the review is not added as a control. The pinned insertions all dot ρ₅, and the routing search finds the swap as an equivalent map.
* **Blind spots.** The controls cannot detect an error common to every route and every reference. The shared inputs are the T1 definition and the published insertions, and the insertions are checked literally against basis.m. They also cannot detect IBP or numerator errors.

## Timing

All runs used a shared login node (load 300–460 on 384 cores) with one BLAS thread per worker. CPU seconds come from the per-job timers in the receipts.

* **Setup** (box polynomials and sector decomposition): ≤ 0.003 s per row and chart. **Lip check:** 3.9 s per row and chart.
* **Per-point evaluation**, main run of the six rows at one chart: 4.4–6.6 s CPU (500 GeV 6.1, paper1 5.7, fresh 4.4).
* **Full validation of one chart** (main, five inherited variants, two level-6 contour variants, native words): about 120 s CPU. Fresh took 47 s wall with 4 workers for the inherited set, and the level-6 contour rescope for all 38 (chart, row) pairs took 105 s wall / 287 s CPU.
* **Inherited campaign** (6 charts, controls, native words): 106 s wall with 8 workers.
* **Review's own costs (for comparison):** 1D polylog about 2.5 s per row and chart at 45 digits; 2D rows 39/40 18 s and 130 s at fresh. Portable replay of the blind fixture (`review_replay.py --with-39-40`): 23 s.
* **Checkers** (stdlib): `verify_package.py` about 1 s. Compiled fixture regeneration: 3 s.
* **Clean replay:** see [clean-replay.json](clean-replay.json).
* **Full-amplitude costs are outside this work.** For context, a compiled 211-function call costs 0.06–0.93 s (double) and 5.8 s (double-double) per event ([compiled_tth](../../benchmarks/oracle/compiled_tth/README.md#measured-cost)). IBP, numerator and Born costs are in the sector packages.

## Reproduce

Check only, from the repository root (stdlib, about 1 s):

```sh
python3 -B reduction/t1_39_44_direct/verify_package.py
reduction/t1_39_44_direct/clean_archive_check.sh "$(mktemp -d)/replay" HEAD 0      # + 7 mutation controls
```

Full regeneration needs Python ≥ 3.10 with numpy and mpmath. The release used 3.14.8, 2.5.5 and 1.4.1. Use single-thread BLAS.

```sh
cd reduction/t1_39_44_direct
U="uv run --no-project --offline --with numpy --with mpmath python -B"
$U campaign.py direct --workers 4 --out /tmp/direct.json      # inherited receipt, bit-identical
$U fresh.py run --workers 4 --out /tmp/fresh_direct.json      # fresh receipt, bit-identical
$U rescope.py --workers 4 --out /tmp/rescope.json             # level-6 contour variants, bit-identical
$U compiled_rows.py --out /tmp/compiled_rows.json             # byte-identical
$U review_replay.py --with-39-40                              # reviewer's solver on the blind fixture
./clean_archive_check.sh "$(mktemp -d)/replay" HEAD 4         # all of the above from a clean archive
```

`pins.py validate --ancillary DIR` re-checks `published_pins.json` against the full arXiv ancillary files, when they are available. At release this gave 7 digests and 120 entries equal.

## Files

The package file set is fixed by `release_files` in [provenance.json](provenance.json). The verifier rejects any extra file, for example a sector-118 draft.

| File | Origin | Role |
| --- | --- | --- |
| `box_direct.py`, `campaign.py`, `kinematics.py`, `check.py` | inherited, byte-identical | engine, campaign, charts, inherited checker |
| `pins.py`, `published_pins.json` | inherited, **reduced to rows 39–44** (PKG-1) | pinned arXiv inputs (s1–s4 points, 30-digit rows 39–44, basis.m and roots.m text) |
| `receipts/direct.json` (`633c38cd…`), `receipts/direct.log` | inherited, frozen | direct receipt, pinned in check.py |
| `receipts/compare.json` | **regenerated** (PKG-2) | inherited checker output with pin validation and literal insertions |
| `routing.py` → `receipts/routing.json` | new | routing, root and sheet derivation |
| `fresh.py` → `receipts/fresh_direct.json`, `FROZEN_FRESH.sha256`, `fresh_direct.log` | new | fresh chart (blind) |
| `compiled_rows.py` → `receipts/compiled_rows.json` | new | compiled qd rows 39–44 at the three charts |
| `cross_check.py` → `receipts/cross_check.json` | new | e951f88 and compiled comparisons, fresh native identity and controls (inherited scopes) |
| `rescope.py` → `receipts/rescope.json`, `rescope.log` | new, post-review | level-6 contour variants, added controls |
| `revised_check.py` → `receipts/revised_check.json` | new, post-review | **release acceptance test** and calibration |
| `review/` + `review_replay.py` | review, byte-identical; driver new | blind fixture, 1D reference, reviewer solver, REVIEW.md |
| `summarize.py` → `results.json`; `verify_package.py`, `clean_archive_check.sh`, `provenance.json`, `clean-replay.json` | new | summary, verification, lineage, replay record |

The sector-118 prototype, the T1[45,46] package, the UBELIX job and the upstream Born projections belong to other owners and are not part of this package.

## Review findings and how they are resolved

| ID | Finding | Resolution | Evidence |
| --- | --- | --- | --- |
| PKG-1 | Sector-118 files and six extra pinned rows mixed into the draft, and the archive check copied everything | Only the rows-39–44 file set is staged. `published_pins.json` and `pins.py` are reduced to rows 39–44, every remaining entry equals the draft, and the result is re-validated against the full ancillary files. The verifier enforces `release_files`, and a stray sector-118 file is a replay mutation. | provenance.json `modified_for_release`, `release_files`; clean-replay.json |
| PKG-2 | Stale `compare.json` | Regenerated with the current check.py against the frozen `633c38cd…`. All 16 draft fields are identical, and the pins, literal insertions and pinned SHA are added. | provenance.json; verify_package step 2 |
| DOC-1 | README omitted sector 151 and understated the worst errors | Sector 151 is in the title and tables. Worst figures: paper1 row 44 8.47e−12, contour (level-5 diagnostic) 2.68e−5, row-40 500 GeV contour 3.2e−14. | this README; results.json |
| ERR-1 | The level-5 θ = 0.35 variant is quadrature under-convergence and inflated tolerances | Level-6 contour variants are used in acceptance and level 5 is kept as a diagnostic. The dotted-row Cauchy amplification is documented. Spreads are calibrated against the true discrepancy (≤ 0.92). The new paper1 row-43 v34 and row-44 m_T² controls are detected at 8.0 × 10⁵ and 2.1 × 10⁷ (0.31 under the old tolerance). | rescope.json; revised_check.json |

## Corrections to the inherited draft

The inherited draft README is not shipped. Its statements that were wrong, all also found by the review:

* **Worst paper1 difference:** 8.5 × 10⁻¹² (row 44), not 2 × 10⁻¹² (row 42).
* **Loose contour variation:** it affected rows 43/44 as well as rows 41/42, and it was a quadrature artefact, not contour dependence.
* **Paper1 quadrature truncation:** up to 8.8e−12, not ≤ 2e−12.
* **"Exact and unique" native↔paper matching:** the inherited `check.py` did not run it. `routing.py` now does.

None of these changes a pass or fail result for the main values.
