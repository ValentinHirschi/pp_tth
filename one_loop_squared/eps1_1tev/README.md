# One-loop square |M1|² at ε¹, authors' 1 TeV event (`eps1_1tev`)

This package gives the first positive coefficient S[1] of the one-loop square at the 1 TeV event of Buccioni, Kreer, Liu and Tancredi ([arXiv:2312.10015](https://arxiv.org/abs/2312.10015)), the "authors" event of the [historical 1 TeV release](../../ONE_LOOP_SQUARED.md#authors-1-tev-event-μ--m_t--175-gev). Here

S[n] = Σ_{i+j=n} ⟨M1_i|M1_j⟩,

summed over colour and the 16 HV helicities, with no average. It covers both channels (q q̄, gg), both schemes (bare, top-decoupled renormalized, kept separate) and the signed n_l split.

An independent physics review (signed verdict `CONDITIONAL_PASS_REVISIONS_REQUIRED`, sha256 `58faea1a…`) confirmed all four central values, the pair and helicity readout and the provenance. It required four revisions, REV-1 to REV-4. All four are incorporated and regression-tested against the review's numbers (see [Review](#review)).

It is **not** the Born–two-loop interference and not a complete double virtual. M1 through ε² is the released one, so only the ε³ coefficient of M1 (needed for S[1]) is new. The released 1 TeV fixtures, `squared_expected.json` (sha256 `1542aa90…`) and the historical replay are unchanged, and no erratum is issued (see [Historical cell](#historical-cell-released-gg-renormalized-nl2-ε0)).

```sh
python -B one_loop_squared/eps1_1tev/release_eps1_1tev.py            # S[1] table (≈ 20–30 s, NumPy; mpmath optional)
python -B one_loop_squared/eps1_1tev/release_eps1_1tev.py --check    # replay + all checks, exit 1 on failure, 2 on refusal
python -B one_loop_squared/eps1_1tev/release_eps1_1tev.py --out F.json   # full report: steps, timings, checks, document
python -B one_loop_squared/eps1_1tev/release_eps1_1tev.py --fresh    # + re-integrate one triangle from scratch (≈ 5–10 s)
python -B one_loop_squared/eps1_1tev/release_eps1_1tev.py --fresh-box  # + one box (≈ 15 min, one thread)
python -B -m unittest discover -s one_loop_squared/eps1_1tev -p 'test_release_eps1_1tev.py' -v
```

mpmath is optional. Set `EPS1_MPMATH_PATH` to a directory containing it, or have it importable. Without it, `elementary.py`, `heldout.py` and `sample_refit.py` are skipped and their frozen outputs are only hash-checked; `--require-mpmath` turns that into a refusal. The signed results are in [`results_eps1_1tev.json`](results_eps1_1tev.json), and `--check` recomputes them from the fixtures and compares.

## Result

Conventions (as `eps1_500gev`, except for the event and the scale):

- **Units:** GeV⁻², with the couplings stripped (g_s = 1, y_t/√2 = 1).
- **Loop normalization:** 1/(16π²) and S_ε = (4π)^ε e^(−εγ_E) per loop. Multiply by (16π²)² for the coefficient of (α_s/4π)². Divide by 36 (q q̄) or 256 (gg) for the initial-state average.
- **Regularization and scale:** HV, μ = m_t, **μ² = 30625 GeV²**, exactly as the released 1 TeV fixture. μ² = 1 GeV² is used only as a control.
- **Masses and charts:** the masters are on the authors' exact ancillary chart (m_t² = 526133493760001/2³⁴ GeV²). IBP weights, Born and the scale series are on the binary64 `PhaseSpacePoint` (m_t = 175.00000000000017, m_H = 124.99999999999946). The ~1e−15 relative chart offset is a shift of the evaluation point and is not budgeted, as in the release.
- **Top scheme:** renormalized means the release scheme, with the top decoupled from α_s (`pp_tth::renormalization`, `TopCoupling::Decoupled`, extended by one order). Bare has no counterterms.
- **Flavours:** n_l = 5. The total is **nl0 + 5·nl1 + 25·nl2**, with nl0 = |A|², nl1 = 2Re⟨A|L⟩, nl2 = |L|² per unit n_l and A = M1 − 5L.

Every ± is an **EMPIRICAL** linear worst-case estimate, not a rigorous or certified bound (see [Uncertainty](#uncertainty)).

| Channel | Scheme | S[1] total (n_l = 5) | ± total | n_l⁰ | n_l¹ | n_l² |
|---|---|---:|---:|---:|---:|---:|
| q q̄ | renormalized | −1.1140384808e−05 | 2.9e−10 | −8.0474876581e−06 ± 2.7e−10 | −4.1083404906e−07 ± 8.2e−12 | −4.1549076194e−08 ± 2.4e−22 |
| q q̄ | bare | −1.0791837579e−05 | 3.9e−10 | −7.1498601083e−06 ± 4.1e−10 | −6.1159232589e−07 ± 1.4e−11 | −2.3360633646e−08 ± 3.2e−22 |
| gg | renormalized | −8.4393342575e−06 | 6.1e−09 | −7.8129853966e−06 ± 5.9e−09 | −1.4774871974e−07 ± 4.3e−11 | +4.4957895124e−09 ± 5.1e−23 |
| gg | bare | +1.1539811931e−06 | 7.0e−09 | +1.8096488003e−06 ± 7.0e−09 | −1.3348710219e−07 ± 2.5e−12 | +4.7071614841e−10 ± 2.9e−23 |

The flavour errors are **not additive**: use the total's own error for the total. Each flavour error is the exact first-order propagation of the same master-cell errors into that piece, plus the triangle term of REV-4 and the abs_term_sum roundoff of REV-1.

- **Totals** are the producer handoff's values to the last digit. From the roundoff and triangle revisions their errors grow by at most 5.77e−12 absolute (gg bare, +8.29e−4 relative) and by at most 8.62e−4 relative (gg renormalized, +5.27e−12); q q̄ errors grow by ≤ 3.8e−15 (≤ 1.04e−5 relative).
- **gg flavour split.** It now uses the exact light loop (REV-1). Relative to the handoff, gg nl2 moves by −7.5e−22 (bare) and −8.1e−22 (renormalized). nl0 and nl1 move by ≤ 7.5e−20, because the closure fixes them. nl2 now equals the public `light_squared_double_virtual` S[1] to ≤ 1.7e−24.
- **q q̄ light loop.** It is the analytic massless bubble ratio times the Born. Its nl2 error is a 16-ulp binary64 allowance, 0 in the handoff.
- **Flavour closure.** total − (nl0 + 5·nl1 + 25·nl2) is ≤ 1.7e−21 in every row.

`change_from_producer` in `results_eps1_1tev.json` lists the change of every value and error.

### Pair decomposition and helicities

Each pair counts both orderings, and the three pairs sum to S[1]:

| | 2Re⟨M₋₂\|M₃⟩ | 2Re⟨M₋₁\|M₂⟩ | 2Re⟨M₀\|M₁⟩ |
|---|---:|---:|---:|
| q q̄ ren | −7.308404e−07 | −2.645986e−06 | −7.763559e−06 |
| q q̄ bare | −2.931374e−06 | −1.025618e−06 | −6.834846e−06 |
| gg ren | +1.256219e−06 | +6.843269e−07 | −1.037988e−05 |
| gg bare | −5.886100e−06 | +1.684720e−05 | −9.807115e−06 |

Signed per-helicity values S[1]_h come with their own σ_h: master cells, triangle term and abs_term_sum roundoff for that helicity alone. They sum to S[1] to 1e−13, and the colour Gram equals the explicit SU(3) contraction.

## Method

- **Weights.** Native depth-5 IBP weights in binary64, exported once per channel at the event. The gg light-subset weights are kept for the cross-check.
- **Masters through ε².** The released AMFlow-conditioned masters, with exact tadpole/bubble values at ε¹–ε³.
- **ε³ masters, new.** All 69 distinct 3–5-line masters at ε³, plus their ε¹ and ε² as an independent primary, from 155 direct physical-sheet integrations: 23 triangles, the boxes, and the pentagons by a D = 6 shift. Each comes in two representations. Tadpole/bubble ε⁴ cells are evaluated exactly with mpmath.
- **Freeze.** The integrations and the freeze are the producer's. This package ships their raw records (with hashes), not re-integrations.
- **Replay.** `--check` re-runs the producer's pipeline from those records and compares every frozen output byte for byte. `summary.json` differs only in a cost key and an unshipped binary pin, and `sample_refit.json` only in timing.
- **Revisions.** `revision.py` then derives the released values and errors.

## Uncertainty

- **Kind.** EMPIRICAL linear worst case over master cells, not rigorous.
  - 3–5-line ε¹–ε³ cells: 5 × |primary − secondary| (+1e−13 max(1,|I|)). The factor 5 is the pre-committed 500 GeV calibration.
  - Tadpole/bubble ε⁴: 1e−10 max(1,|I|).
  - ε⁻²–ε⁰: the released AMFlow-fit errors.
  - Tadpole/bubble ε¹–ε³: the exact-table errors.
- **Roundoff (REV-1).** Binary64 weight and contraction roundoff is 4u times the exporter's `abs_term_sum`, the sum of |terms| before the IBP cancellations, propagated linearly to every channel, flavour piece and helicity. This gives:
  - 5.31e−12 (gg ren), 5.82e−12 (gg bare), 2.40e−15 (q q̄ ren), 3.17e−15 (q q̄ bare);
  - that is 17–71× the producer's |w| model, and ≤ 1e−3 of every total error.
- **The 5× factor on this chart (REV-4).** It holds for boxes and pentagons. It fails for triangles at all three physical orders:
  - ε¹: 2.004× (2 triangles) and ε²: 1.283× (3 triangles), against AMFlow, which is sharper by ≥ 1e2 there;
  - ε³: 1.978× (gg[17]), 1.937× (gg[20]) and 1.173× (gg[15]), against the review's exact one-dimensional Cheng–Wu ₂F₁ values for 7 triangles.
- **Triangle treatment.** The triangle errors are common-mode: cos θ ≥ 0.97 between the primary and secondary errors. The released errors therefore scale every triangle's σ at order q by the largest ratio at that order (2.004, 1.283, 1.978). This is the component `triangle_undercoverage_REV4`, ≤ 4.92e−6 of any error. Scaling only the measured cells by their own ratios would add ≤ 2.2e−7.
- **AMFlow at ε³.** The primaries agree with AMFlow ε³ within 0.49 σ5. AMFlow's ε³ error (≤ 6.5e−10) dominates there, so this is reported separately and not as a test of σ5.
- **AMFlow conditioning.**
  - The authors' ε³ is an eight-point interpolation. The refit with K = 7 reproduces it, and the Vandermonde condition numbers run from 1.0e4 (K = 3) to 3.4e12 (K = 7).
  - For the 30 pole-carrying masters, the lower orders are co-fitted from the same samples (a correlated fit).
  - The polynomial order held out is K = 7 vs K = 6.
- **Pre-exposure.** The 23 triangle records and the smoke record were seen against AMFlow during monitoring before the freeze (nothing changed). Triangle held-out statistics are therefore monitored, not blind. Boxes and pentagons are blind.
- **Dimension-shift engine.**
  - *Precision:* rebuilt pentagons (engine D6 plus this campaign's boxes) agree with the primaries to ≤ 0.03 σ at ε¹–ε³.
  - *Qualitative only:* the rebuilt boxes share this campaign's triangle pinches. Where AMFlow is sharper they lie far outside its error, so they confirm value, sign and sheet, not precision.
- **gg light loop (REV-1).**
  - L comes from the public exact projection C_gg(D) = 2(D−4)/[(D−2)(D−1)] × massless s-channel bubble × light current: L_k = f_k/f_0 · L_0. L_0 is the released 107-bit light amplitude, and the formula reproduces the released L_1 and L_2 to 2.4e−15 of max|L_0|.
  - The nl2 error is a 16-ulp allowance per entry.
  - The numerical route through the native light-subset weights is kept as a cross-check. It differs by 7.5e−22 / 8.1e−22, which is inside its honest `abs_term_sum` radius (6.6e−17 / 1.2e−16) but 71× / 30× the handoff's quoted nl2 error.

## Controls

- **Mutations.** Swapping an ε³ parent or index, and a 1e−3 ε³ mutation, are detected at ≥ 100σ in the target channel and give exactly 0 in the other. Dropping the tadpole/bubble ε⁴ cells is detected at ≥ 100σ.
- **Missing cells.** Removing a single demanded cell is refused for 109 of 115 cells. The six that are not refused are ε⁴ cells of two-line top bubbles whose weights start at ε⁰, so S[1] needs them only through ε³.
- **Scale law.** The μ-law of bare S[1] holds to ≤ 1e−9.
- **Wrong sheet (REV-3).** The per-helicity test conjugates the ε³ masters of the 3–5-line integrals, never M₃[h], whose phase is a little-group convention. Every non-vanishing helicity moves by:
  - gg: 20.3–2529 σ_h (ren), 17.9–1902 (bare);
  - q q̄: 212–9177 (ren), 146–6039 (bare).

  The spin sum is blind to it (−1.9e−16). The master-level test (52 of 69 masters at > 5σ) stands.
- **Refusals.** The unit tests refuse each of these:
  - a flipped fixture byte;
  - a missing or wrong parent record;
  - an ε³ sign flip in a box record;
  - light weights × 1.01;
  - μ² = 1 inputs;
  - a missing ε⁴ cell.

## Historical cell: released gg renormalized nl2 ε⁰

The 11897a9 `squared_expected.json` entry `authors/gg/renormalized/nl2/0` = (1.0612995861425256e−9, 5.497670972849264e−23) **stands. No erratum.**

- **Exact light loop.** It reproduces this entry within 1.0e−24 (0.02σ), and every released gg nl2 cell at ε⁻²..ε⁰ within 0.04σ.
- **The handoff's 7.03e−22 (12.8×).** It came from binary64 cancellation in the native light-subset weights, by factors of 1.8e5 to 2.1e19. Nothing was missing from the release.
- **Producer caveat.** The handoff's caveat on this cell is retracted, and the old fixtures are unchanged.
- **Trace.** `historical_cell.py` records the release route, the native route, the diagnosis and the cross-checks.
- **Independence.** S[1] does not depend on this ε⁰ check.

## Review

The verdict is `CONDITIONAL_PASS_REVISIONS_REQUIRED`, with sub-verdicts:

- freeze and provenance, central values, reproducibility and costs: **VERIFIED**;
- master integrals: **VERIFIED with a triangle ε³ undercoverage finding**;
- errors of totals and nl0/nl1: **PASS WITH QUALIFICATIONS**;
- gg nl2 error: **DEFECT, revision required**;
- original released gg ren nl2 ε⁰: **VERIFIED, no correction warranted**;
- sheet control: **physics verified, fix the per-helicity test**.

A sanitized digest without private paths is in [`fixtures/review_digest.json`](fixtures/review_digest.json). It pins the full review's sha256, and `--check` regresses against it.

| Revision | Disposition |
|---|---|
| REV-1 | `abs_term_sum` roundoff everywhere; gg light loop from the exact C_gg(D); numerical route kept with its radius; changes reported. The four totals' roundoff equal the review's to 1e−9; the light radius and the 29.8× / 70.8× factors are reproduced. |
| REV-2 | No erratum; caveat retracted; fixtures intact. |
| REV-3 | Per-helicity master conjugation; equal to the review's σ_h ratios to 1e−9 (with the handoff's σ_h). |
| REV-4 | Per-triangle, per-order ratios at ε¹–ε³; uniform worst-ratio scaling (≤ 4.92e−6, within 2% of the review's per-piece estimate); AMFlow ε³ agreement reported separately; 1 TeV-native calibration. |

## Costs

Two kinds of number are reported separately:

- **The true complete run, census to handoff: 5,873 s.** This is a measured clock interval, 11:32Z to 13:09:53Z, and includes waiting and review preparation. Host load was 260–1070 on 384 cores.
- **Stages measured separately.** They overlapped in time, so their sum (~6,500 s) is not a wall time:
  - exporter build (symbolic setup, cold): 1,406.4 s;
  - weight export: 29.8 s, of which 24.1 s is the gg reduction; light subset: 3.8 s;
  - 155 integrations: 4,569 s wall and 25,664 CPU-s at 6 workers, 1.37e10 integrand evaluations, peak RSS 0.4 GB;
  - tadpole/bubble ε⁴: 1.9 s;
  - engine D6 check: 478 s wall;
  - held-out and refit: 7.5 s; controls: 10.3 s; contraction: 0.5 s.
- **Cached verification.** This package's `--check` takes ≈ 20–30 s single-threaded, including mpmath; `--fresh` adds ≈ 5 s.
- **A new point.** It needs a warm or cold exporter build, a weight export (~30 s), new lower-order masters (AMFlow or transport, not part of this campaign) and ~25,700 CPU-s of integrations.
- **Alternate methods.**
  - The authors' AMFlow ε³ is free but refused by the 2-digit gate: 4e4–4e5× the central error.
  - The hybrid with the released ε¹/ε² has a 30–50× larger error and needs the same ε³ integrations.

## Origins and provenance

Four public origins:

1. the 11897a9 `one_loop_squared` 1 TeV fixtures (masters, amplitudes, `squared_expected.json`);
2. the `light_squared_double_virtual` summary (light-loop S[1]);
3. the `eps1_500gev` conventions and entry points;
4. the authors' ancillary AMFlow calculation, [Kreer/TTH 13118ef](https://github.com/Philipp-Alexander-Kreer/TTH/tree/13118efec74c5bfc81fba7c3df6194fea185f748/one_loop_amflow) (`config`, `calc.wl` and `results`, shipped with their sha256).

The producer handoff (sha256 `97896138…`) pins:

- 22 products;
- 5 frozen code hashes;
- the freeze (masters, protocol, definitions);
- 155 used raw records. The pre-production smoke record is excluded and listed only by hash.

`--check` verifies all of these. The package scripts equal the campaign scripts up to the path-root rules in `release_eps1_1tev.py`, and this is checked byte for byte. No binaries, build trees or private paths are shipped.

## Files

| Path | Role |
|---|---|
| `release_eps1_1tev.py` | entry point: pins, point, replay, revisions, checks, document |
| `revision.py` | REV-1, REV-3, REV-4: released values and errors |
| `historical_cell.py` | trace of the released gg ren nl2 ε⁰ cell |
| `records_check.py` | identity of the 155 records (evaluator, definitions, driver, geometry) |
| `defs.py` … `shared_pinches.py`, `jobs.txt`, `launch.sh` | the producer pipeline (path roots only) |
| `indep_dimshift_engine.py` | the 500 GeV refinement's D-shift engine (verbatim, sha256 `f9c144d4…`) |
| `archive_eps1_1tev.py` | maintainer: builds the fixtures from the private campaign |
| `fixtures/` | weights, samples, raw records, frozen outputs, producer sources, origin, review digest, manifest |
| `results_eps1_1tev.json` | signed results document |
| `test_release_eps1_1tev.py` | replay, document, refusal and clean-archive tests |
