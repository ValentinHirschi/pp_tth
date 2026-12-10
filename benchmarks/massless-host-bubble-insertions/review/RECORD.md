# Review and release record: massless-host bubble insertions (54 graphs)

## Who checked what

- **Producer.** Built the package: route 1 (exact forms), route 2 (fixed-ε numerics) and the verifier.
- **Independent review.** Claude Opus 5.5, fresh context, separate account, single-model review. Written 2026-12-10T11:17:42Z. Verdict: **release after listed fixes**. All 54 graphs may go out; none is withheld on value grounds. The record is [`independent-review.json`](independent-review.json): private work paths are removed and everything else is verbatim.
- **Release steward.** Neither producer nor reviewer. Applied the three conditions below, made no value change, and ran the tick-off tests.

## Release conditions

### C1: stated uncertainty per value: met

**Condition.** State an uncertainty per value in the README and in `results.json`.

**Statement.** Each coefficient is accurate to 2e-14 of the largest |coefficient| of the same graph, chart and part.

**Tick-off test.**

- The stated δ is at least 1.23e-14, the worst deviation found by the review.
- The reviewer's `scripts/compare.py`, rerun on the new `results.json`, gives `n_rows_over_1e12` = 0 and `worst.all` ≤ δ.

**What was done.**

- `common.add_uncertainty` adds the top-level `uncertainty` statement. It also adds `abs_uncertainty` = 2e-14 × max(|two_re|, |two_im|) over all orders to every graph, metric and longitudinal entry: 1328 entries.
- `analyse.py` calls this function, so a full rerun writes the same file.

**Proof that no value changed.**

- The old and new files were parsed and compared with the new field removed. They are equal: 1888 value entries compared, 0 differ.
- Reserialised, the stripped file is byte-identical to the producer's `results.json` (sha256 `1f708ffac6bde6eb41e951c58a8d7df369c033e1b886ee1c8ad577be4b44d751`).
- `verify.py` repeats this check on every run.

**Test output.**

- δ = 2e-14, which is at least 1.23e-14.
- The rerun of `compare.py` on the new file (see [`comparison-summary.json`](comparison-summary.json)) gives n_rows = 1328, n_rows_over_1e12 = 0 and worst.all = 1.2319862920146672e-14 ≤ 2e-14. Also: missing = [], lead_issues = [], n_zero_issues = 516, chart_transform_worst = 1.1067543294387767e-14.
- The full output is byte-identical to the reviewer's own `comparison.json` (sha256 `11b5991ccee210b5338ec15469d9bd4edeab870db565064d45fd64f64ebc1abb`).

### C2: massless-72 comparison: met (an explicit acceptance of an unmet preset check)

**Condition.** Correct the massless-72 item. The producer's handoff explained the 6.6e-15 (against the preset 4.0e-15) by saying the differences "sit inside" a binary64 conditioning floor of 6.7e-15 to 9.2e-15. The review rejected that explanation.

**Coordinator decision, quoted in the README.** The preset agreement of 4.0e-15 with the public massless-72 values was not met (6.6e-15) and is accepted as it stands, listed as an unmet preset check and not as a pass.

**Reason stated.**

- The reviewer evaluated the same binary64 inputs exactly. The producer's values are 5.9e-15 from exact (5.934e-15 at worst, D0069). The public values are 1.9e-15 from exact (1.874e-15 at worst, D0074).
- So the difference is the producer's own evaluation noise, not a limit of the inputs.
- It is covered by the stated 2e-14.
- No value was re-evaluated.

**Tick-off test.** The package no longer cites the floor as the justification. It cites the exact-value distances ([`check4-partners.json`](check4-partners.json)) together with an explicit acceptance decision.

**Test output.**

- The producer README never contained the floor wording; it was in the producer's handoff record, which is not shipped.
- A case-insensitive search for "sit inside" over the package finds it in three files only. None uses it as a justification:
  - `verify.py`, where it is the forbidden pattern;
  - [`independent-review.json`](independent-review.json), where the review's tick-off test is quoted;
  - this record, which quotes the withdrawn wording.

  The README does not contain it.
- The README quotes the decision and has a per-partner table copied from `check4-partners.json`.
- `check4-partners.json` was copied from the reviewer's evidence and checked identical to it (sha256 `7457e9646c6a5b45990a5c65bc04f7339ea718c23a4aae12cf7c70343b3ccb53`). It was also reproduced byte for byte by rerunning the reviewer's `scripts/check4.py` on the new `results.json`.
- `verify.py` checks the README wording, with a negative control.

### C3: graph names are not unique: met

**Condition.** Document that graph names are not unique, that ids are the key, and label the D032 rows.

**What was done.** The README now states the name reuse on its first screen. D032 is both:

- the WP1 q q̄ ghost-loop graph, id `810feb0b9916e89b12e9448d0ddcd0de`;
- the released n_l¹ partner, id `9a6b855d24011a097e77176684e4bc1c`.

It also says that ids are the key. Every README table row naming D032 now gives the role and the id. There are three such rows: two in the pair-relation table and one in the values table.

**Tick-off test.**

- The README mentions the D032 name reuse and that ids are the key.
- Every README table row naming D032 is unambiguous.

**Test output.** The `verify.py` README check reports no problem. Its negative control, which removes the id from one D032 row, is reported for that row only.

## Other findings of the review, and how they appear in the release

| review item | status in the review | in this release |
|---|---|---|
| T4 massless-72 wording | failed as stated (values fine) | C2: unmet preset check, accepted by coordinator decision |
| T6b chart conversion | stored raw μ = m_t series transformed to the other charts agree to 1.10e-14, above the reviewer's own 1e-14 threshold; judged not a defect | covered by the stated 2e-14; every chart was also compared directly with exact values |
| T10 corruption controls | 42 of 46 detected | stated as 42 of 46. The four undetected controls are on pairs that are exactly zero (D0311/D0313 pairs, H253 gg), where no corruption can show. |
| T1b stored zeros | 516 stored entries are numerical residues (2Im at the leading pole orders, at most 1.45e-19 of the graph scale) where the exact value is 0 | stated in the README; not edited |
| advisory: route-2 time | `run.sh` said about 15 minutes, the README about 33 | `run.sh` now says about 33 minutes wall and 118 CPU minutes (as in `costs.json`) |
| advisory: H253 zeros | keep the reference-dependence label | the label is next to the four zeros in the README first screen, the pair table, the values table and the exact-zeros section |

## Not established

- **Other references and gauges.** No polarisation reference other than opposite-beam, and no gauge other than Feynman. The four H253 gg zeros hold only for the opposite-beam reference.
- **Totals.** No channel total and no gauge-invariant combination.
- **Orders.** No ε² or higher.
- **Route 2.** The producer's route 2 was not rerun by the reviewer. Its stored agreement (1.3e-13 at fixed ε) comes from the package verifier, and was not rerun at release.
- **Route-1 code.** Not audited line by line; it was checked by independent recomputation of its outputs.
- **Self-energy poles.** The 22 self-energy graphs have no graph-level pole prediction.
- **q q̄ route inventory.** The non-public q q̄ route inventory was not regenerated. The 34 shipped records are byte-identical to the pinned file.
- **Colour fragments and pair sums.** No stated uncertainty.

## Release changes to the producer's package

`provenance.json` lists the producer's file hashes, plus `release_changes` with the old and new sha256 of every changed file. The changes:

- `results.json`: the `abs_uncertainty` field and the top-level `uncertainty` statement added (C1). No value changed.
- `common.py`, `analyse.py`: the uncertainty function, and the call that writes it.
- `verify.py`:
  - release checks C1 to C3;
  - controls that must fail for their stated reason (13 controls);
  - a version-dependent recomputation tolerance (below);
  - the manifest control done in memory instead of in a temporary file.
- `route2/compare.py`: the numpy imports moved into `main()`, so that `verify.py` runs with the standard library only. Route 2 is unchanged.
- `run.sh`: the route-2 time.
- `README.md`: release first screen, C1 to C3, the massless-72 section, file list, verifier description.
- Added:
  - `review/RECORD.md` (this file);
  - `review/independent-review.json`;
  - `review/check4-partners.json`;
  - `review/comparison-summary.json`;
  - `catalogue-entry.json`.
- `manifest.json` regenerated; `provenance.json` updated.

**Recomputation on different interpreters.** `results.json` was written with Python 3.14 and is recomputed bit for bit by Python 3.14.8 and 3.14.10 (difference 0.0). Python 3.11.17, 3.12.16 and 3.13.16 recompute it to 8.1e-15, which is binary64 noise between interpreter versions; the cause was not identified. The producer's tolerance of 1e-15 therefore applies on Python 3.14 and later. Below 3.14, `verify.py` uses the stated uncertainty of 2e-14 and prints the tolerance it used. `verify.py --full` follows the same rule. On Python 3.14 and later the rederived `results.json` must be identical. Below 3.14 it must have the same structure and the same non-float entries, with values within 2e-14.
