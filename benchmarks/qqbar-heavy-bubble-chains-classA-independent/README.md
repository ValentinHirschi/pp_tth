# q q̄ → t t̄ H, two loops, n_l⁰: independent check of the 11 class (a) top-bubble chains and their allowance floor

Additive companion of [`benchmarks/qqbar-heavy-bubble-chains/`](../qqbar-heavy-bubble-chains/) (the 23 single-heavy top-bubble
chains, cell `qqbar-two_loop_born-0`). It publishes (1) the documentation of the fresh-context independent check of the 11 class (a)
graphs (spine Vq0|Bt|T1) and (2) a binary64 round-off **allowance floor** for six of them (D356, D372, D613, D621, D636, D649).
Every graph is keyed by **(stable_id, cell)**, with cell `qqbar-two_loop_born-0`.

## Read this first

- **Nothing in the base package changes.** It is read from `benchmarks/qqbar-heavy-bubble-chains/` as released at origin/main
  `b0ee72b` (last commit touching it `6143811`, tree `543e6ed`) and pinned by the sha256 of all 17 of its files. Every central value,
  all 12 class (b) graphs, every `a_top_current_11` (and other) selection value and allowance, and the withholding of class (a) eps^1
  stay **unchanged**, bit for bit; this package restates none of them.
- **The only new number per entry is `allowance_supported`** (fixtures/allowance-floor.json.gz): for the six patched graphs,
  `allowance_supported = max(shipped allowance, 3e-13 × S)`, with S = max |shipped coefficient| of the graph over eps^-4..eps^0 and
  [2Re, 2Im], per event, scale and measure. For D335, D683, D700, D716, D722 (complete as released) it equals the shipped allowance.
  410 of the 480 entries of the six graphs are raised (by order eps^-4..eps^0: 96, 96, 96, 64, 58): the
  pole entries' shipped allowances lie far below binary64 noise; at eps^-1 the largest increase is 166× and at eps^0
  11.6× the shipped allowance, and a raised allowance is exactly 3e-13 × S.
- **Why.** The reviewer's blind comparison found 18 of the 880 per-graph entries failing the pre-registered agreement test and
  12 'understated', all at binary64 round-off (|delta| ≤ 1.9e-13 of the graph scale, ≤ 1e-19 GeV^-2), none gross, all in the six
  graphs above. With `allowance_supported`, **880/880** entries pass (0 gross, 0 understated); the selection `a_top_current_11`
  passes 80/80 with its unchanged allowance.
- **122 entries are untestable** against the shipped allowances: the reviewer's own uncertainty u_reviewer exceeds the shipped
  allowance there (mostly eps^0 entries, u_reviewer ≈ 1e-11 of the graph scale against allowances ≈ 1e-13). Those allowances are
  neither confirmed nor refuted beyond 'the values agree to ≈ 1e-11 relative'. Against `allowance_supported`, 102 remain untestable.
- **W3 (convergence) target unmet for D613/D621:** the soft boxes vary by up to 3.2e-08 relative (500 GeV, deformation
  λ 0.25 vs 0.15) against a 1e-9 target; all other graphs ≤ 3.7e-11. The reviewer's u is enlarged accordingly, and at eps^0
  it stays below the shipped allowance (max u_reviewer / shipped allowance = 0.23), so no decision depends on it.
- **eps^1 is not checked and stays withheld.** The reviewer's eps^1 numbers are null in the blind-table copy.
- The reviewer's evaluator (pure Rust, written from Feynman rules in the review) and run logs are **not shipped**; they are pinned
  by sha256 in the record copy's `sha256_manifest`.

## The 11 graphs

| display name | stable_id | top word | review: fail / understated / untestable | floor applied | entries raised | max abs(delta) / PASS bound, shipped -> supported | dashboard (qqbar-two_loop_born-0) |
|---|---|---|---|---|---|---|---|
| D335 | `84760f20f1ca04d6d8216c8a6b457115` | `tn~H~ntb` | 0 / 0 / 6 | no (complete as released) | 0 of 80 | 0.25 -> 0.25 | partial -> complete (release with label) |
| D356 | `f5b3e91957441d4c4cd7e404563b395b` | `tH-n~ntb` | 2 / 0 / 13 | yes | 80 of 80 | 1.09 -> 0.26 | partial -> complete (release with label) |
| D372 | `5253d51ba6efa4f4ee5e63c2385e7d03` | `tn~n-Htb` | 1 / 0 / 14 | yes | 80 of 80 | 1.04 -> 0.27 | partial -> complete (release with label) |
| D613 | `5f88176a41c17e6d9a73379400ade584` | `ta~G~H~atb` | 2 / 2 / 0 | yes | 48 of 80 | 5.08 -> 0.49 | partial -> complete (release with label) |
| D621 | `88285233738cad1d2cb1765d03069a04` | `ta~H~G~atb` | 2 / 2 / 1 | yes | 48 of 80 | 5.69 -> 0.51 | partial -> complete (release with label) |
| D636 | `3bc144630d3121c95782c4adce204044` | `tG-a~H~atb` | 5 / 4 / 10 | yes | 77 of 80 | 1.81 -> 0.55 | partial -> complete (release with label) |
| D649 | `7bb8aa3fdba9a4d5c3670de0568283d8` | `ta~H~a-Gtb` | 6 / 4 / 10 | yes | 77 of 80 | 1.75 -> 0.61 | partial -> complete (release with label) |
| D683 | `3b33824367b376ff4e3457c95a0ad82e` | `tH-a~G~atb` | 0 / 0 / 16 | no (complete as released) | 0 of 80 | 0.80 -> 0.80 | partial -> complete (release with label) |
| D700 | `9d147ab484b81abb21bf1e4a129be06a` | `tH-a~a-Gtb` | 0 / 0 / 18 | no (complete as released) | 0 of 80 | 0.25 -> 0.25 | partial -> complete (release with label) |
| D716 | `c04e93587199ec711da7158946bd9bf8` | `ta~G~a-Htb` | 0 / 0 / 16 | no (complete as released) | 0 of 80 | 0.80 -> 0.80 | partial -> complete (release with label) |
| D722 | `6fc5e23075444865a69669d93ba997b0` | `tG-a~a-Htb` | 0 / 0 / 18 | no (complete as released) | 0 of 80 | 0.28 -> 0.28 | partial -> complete (release with label) |

Review: fail / understated / untestable counts are the reviewer's, against the shipped allowances (80 entries per graph: 2 events ×
2 scales × raw/exp × eps^-4..eps^0 × [2Re, 2Im]). The ratio column is the largest |delta| / (sqrt(a² + u²) + f) over the entries that are not structural
zeros (a = shipped allowance, then `allowance_supported`; f = 1e-14 × graph scale); ≤ 1 passes.

## The independent check

- **Reviewer:** an independent fresh-context review sub-agent (Claude Opus 5.5). The record,
  its pre-registration and the blind table are pinned below; the record's sha256 is `12c36b86e047020f4482986ff51d8b01677d94634e0f0307a9d7e7a80af1c4da`.
- **Independence:** Pure-Rust evaluator written from Feynman rules in this review (D-dim Dirac traces, Feynman parameters, iterated sector decomposition, contour deformation, Gauss-Legendre); analytic massive bubble Pi_t. No public N44 one-loop current kernels, producer binaries, tables, COLLIER or Symbolica were called or read. Shipped class (a) values were opened only after the blind table was frozen.
- **Blind protocol:** the pre-registration (fixtures/review-prereg.json) was written before any class (a) value was opened; the blind
  table was frozen at 2026-12-11T16:42:51+00:00 (central nq 160, λ 0.25; u_reviewer = 3 × max(|nq160 − nq128|, |λ 0.25 − 0.15 at
  nq128|) + 1e-15 × graph scale) before the shipped values were read.
- **Thresholds (pre-registered):** PASS if |delta| ≤ sqrt(a² + u²) + f, f = 1e-14 × graph scale; allowance adequate if |delta| ≤
  a + 2u + f; gross if |delta| > 10 × the PASS bound; structural zeros (orders at which the blind value is exactly zero) pass
  if |shipped| ≤ max(a, f, 1e-20).
- **Result against the shipped allowances:** 880 entries, 862 pass, 18 fail, 0 gross;
  allowances 746 adequate, 12 understated, 122 untestable. Selection
  `a_top_current_11`: 80/80 pass. The 1 TeV soft-box deviation of D613 + D621 at eps^0 reproduces the
  base package's published heavy soft-box shift to ≤ 6e-17 GeV^-2.
- **Internal checks of the reviewer:** W1 pole identity, W2 analytic massive bubble Π_t, W3 convergence (unmet for D613/D621, above),
  W4 scale and measure identities, W5 colour-summed Born (fixtures/review-internal-checks.json.gz).
- **Reviewer's negative controls:** N1 22/22 gross, N5 8/8 gross, N2 3/3 gross, N3 4/4 gross, N4 11/11 gross, N6 2/2 gross; every control fails loudly. REF (unmodified evaluator at nq 96) sits at
  2.4–2.7 × the combined uncertainty (not a strict pass, not gross), consistent with
  allowances at the round-off scale.
- **Verdict:** complete as released D335, D683, D700, D716, D722; release patch required D356, D372, D613, D621, D636, D649
  (allowance floor only, central values unchanged); nothing withheld. Path to complete: (1) the allowance floor, (2) public
  documentation of the check. This package provides both, so the 11 graphs move partial → complete (release with label).

## Disclosures (from the record's failed_or_unmet_first; redacted copy in fixtures/review-record.json)

- 18 fails and 12 understated, all at binary64 round-off (above); fixed by the floor, not by any value change.
- 122 untestable entries (above). W3 unmet for D613/D621 (above).
- Protocol deviation: the quadrature variation was nq 160 vs 128 (not N vs 2N) and the deformation λ 0.25 vs 0.15 (not λ/2),
  applied identically to all graphs.
- Reviewer CPU accounting incomplete: 0.83 CPU-h logged by rusage, upper bound 2.43 CPU-h; 0 CHF.
- The record was corrected once, seconds after its creation, to reword two privacy-scan pattern labels; no other content changed.

## Files

| file | content |
|---|---|
| `fixtures/allowance-floor.json.gz` | the patch: per (stable_id, cell), event × scale block and measure: S, floor, shipped allowance, `allowance_supported`, raised mask |
| `fixtures/review-record.json` | the review record, redacted (see below); original sha256 `12c36b86e047020f4482986ff51d8b01677d94634e0f0307a9d7e7a80af1c4da` |
| `fixtures/review-prereg.json` | the review's pre-registration, redacted; original sha256 `9db2fe2e88754f91d61221c75c175f519a006a653c6d740a4af78b101e1c80a0` |
| `fixtures/blind-values.json.gz` | the reviewer's frozen blind table, eps^1 null; original sha256 `b2270b8f787b0a61f0509050689514a167ebb34782cccf235c41fa4a3c6a8aaf` |
| `fixtures/review-comparison.json.gz` | the reviewer's comparison, all 880 + 80 rows, verbatim (its sha256 is the one the record names) |
| `fixtures/review-internal-checks.json.gz` | W1–W5, verbatim |
| `fixtures/review-negative-controls.json.gz` | N1–N6 and REF, verbatim |
| `fixtures/provenance.json` | sha256 pins: the 17 base-package files, the review chain, every fixture |
| `verify.py`, `results.json` | standard-library verifier and its output |
| `catalogue-entry.json` | source rows for dashboard/catalogue.json (files only) |

**Redaction** of the record and pre-registration copies (also listed in each copy): private paths → `<private path>`; the
reviewer's working directory → `<review directory>`; quota-receipt names → `<quota receipt>` (receipts are pinned by sha256 only);
the reviewer's account label → 'reviewer', any other account label → 'another account'. No number is changed.

## How to verify

From a checkout or a clean `git archive` that also contains `benchmarks/qqbar-heavy-bubble-chains/`:

    python3 -B -I verify.py

14 checks (manifest, base_pins, pins, ids_cells, central_values, review_reproduced, allowance_floor, agreement,
disclosures, withheld, verdict, catalogue, hygiene, readme) and 18 negative controls, each of which must fail
exactly its stated checks. review_reproduced recomputes the reviewer's comparison, row by row, from the blind table and the base
package; agreement recomputes it with `allowance_supported` and requires 880/880. Exit code 0 = pass.
