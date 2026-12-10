# Review records

**GAUGE-DEPENDENT SUBSET.** Both reviews concern single Feynman-gauge graphs. Neither review, nor this package, builds anything physical from them.

**Reviewer, both reviews:** Claude Opus 5.5, fresh context, separate account, single-model review acting as release gate.

**Copies.** The two review records and the reviewer files below are copies of the originals, sanitised for privacy only. The release steward's privacy scan found nothing to remove in them, so every copy is byte-identical to its original. Its SHA-256 is the one pinned in the review record or the release brief (see [`../fixtures/pins.json`](../fixtures/pins.json)).

| file | what | SHA-256 |
|---|---|---|
| [`six/independent-review.json`](six/independent-review.json) | review of the six new routes D114, D115, D116, D119, D121, D122 (record `qqbar-crossline-dressed-boxes-six-independent.json`) | `5c42fe5fb1ef99ffb6bfabf54b1672907c7123313110ad0d03284d89d409aa6b` |
| [`six/00-comparison-criteria.md`](six/00-comparison-criteria.md) | its comparison criteria, written before any producer value was opened | `e4d49f137398fb6079b49759102b7ef2cf7bc6e3ed19f70bbd4a96c88635a221` |
| [`six/frozen/six-frozen-values.json`](six/frozen/six-frozen-values.json) | its frozen blind values, frozen before unblinding | `cfa72c426baff84112e014846f12ea83ca835db3daa7bdf138bae0dc46df49f1` |
| [`six/src/compare6.py`](six/src/compare6.py) | its comparison script (standard library; runs from this layout) | `5656c00dbcd505ac4f712834561624220ab9e9c5293c0ebd9cf185e33737a764` |
| [`six/runs/poles6.json`](six/runs/poles6.json) | its analytic ε⁻³ soft poles | `ac6ddd40c99ee85a4d967546f28e7505a7a03bc5e3ca9baa236a862c2bfd2b58` |
| [`pair/independent-review.json`](pair/independent-review.json) | review of the pilot pair D113, D120 (record `qqbar-crossline-dressed-boxes-pilot-independent.json`) | `b9895a5740fcda89c60f82a864265846c73f72dab1875bce42b664b5f0d1b1e8` |
| [`pair/REVIEW.md`](pair/REVIEW.md) | its written review | `38b01db9a54fc0728e2fd7e969d96b27eb8e4c7788453733342d898a30a1b718` |
| [`pair/frozen-predictions.json`](pair/frozen-predictions.json) | its frozen values | `71eb63eea8e2d03a6779287b0fbe2c56fddd458ebb9aa33c9c43d8edb43ca6bb` |
| [`pair/poles.json`](pair/poles.json) | its analytic ε⁻³ poles | `ec92ae943f92cca7f4f6a939c30cd2190c6990debab23f7b81509a64a835526d` |

Not copied: the reviewers' own integration code, run outputs, logs and file-hash lists. Every hash in the copied records still names those files.

## Verdicts

- **Pair review (D113, D120):** "RELEASE AFTER THE LISTED FIXES (G1-G7) for the D113/D120 pair as a gauge-dependent pilot subset; further routes each need their own independent check".
- **Six-graph review (D114, D115, D116, D119, D121, D122):** "RELEASE AFTER LISTED FIXES (R1-R5) for the eight-graph package QQ-NL1-CROSS8 as a GAUGE-DEPENDENT SUBSET; no value failure; no sum over graphs may be shown as physics". It found no wrong value. Every failure was an allowance set slightly too small.

The producer met the pair review's gates G1–G7 in its eight-graph record; its own statement of how is kept in [`../fixtures/producer-record-excerpt.json`](../fixtures/producer-record-excerpt.json) (`failed_or_unmet_first.review_gates_G1_to_G7_how_met`). This package applies the six-graph review's release conditions R1–R5:

| id | condition (review record) | what this package does | tick-off test, measured by the release steward |
|---|---|---|---|
| R1 | publish the analytically zero longitudinal entries (eps^-3 all eight; eps^-2 of D113, D114, D119, D120) as 0, or with allowance >= |value| | central values kept unchanged; allowance = max(producer allowance, 2 abs(value)) on these entries, transported to the other charts | the reviewer's `compare6.py` on `fixtures/values.json`: no FAIL among the 32 analytically zero components of the six (32 of 32 PASS) (`BASE C1_fail 0, C1_value_fail 0, C1_unresolved 26, C2_fail 0, C4_fail 8; on the producer record before R1-R3: C1_fail 14, C1_unresolved 66, C4_fail 20`); `verify.py` `analytic_zeros_R1`: 192 entries (4 charts, Re and Im, all eight graphs) covered |
| R2 | raise the D119 authors1tev allowances (metric and total, eps^-3 Re and eps^1 Re, and their transports) to at least 2 |P - R| (eps^-3: 2 |P - A|) | raised by the rule of R3: metric eps^-3 Re to 2 abs(P − A), eps^1 Re (metric and total) to 2 abs(P − R); transported | `compare6.py`: 0 FAIL for D119 authors1tev (30 of 30 PASS) |
| R3 | publish allowances by the rule (D114, D119: max(a_P, 2 abs(P − R)); D115, D116, D121, D122: max(a_P, abs(P − R) + a_R); eps^-3 metric and total of the six: max(a_P, 2 abs(P − A)); D113, D120 unchanged; other charts by transport with absolute values) | exactly this rule, in this precedence (as the review's `pubunc.py`); 200 of 480 raw components raised | `verify.py` `allowance_rules_R2_R3`: every raw component equals max(producer, rule); `transport`: every other chart ≥ the abs-transport of the raw allowances; largest published allowance per graph and event equals the review's table `published_uncertainty_per_graph` |
| R4 | replace 'Six new routes: no independent Laurent-level check' by a reference to this record; keep the four failed checks visible as failed | `fixtures/producer-record-excerpt.json`: the statement is replaced by a reference to `qqbar-crossline-dressed-boxes-six-independent.json` (SHA-256 `5c42fe5fb1ef99ffb6bfabf54b1672907c7123313110ad0d03284d89d409aa6b`), every replacement listed in `steward_amendments_R4`; the four failed checks stay failed | `verify.py` `disclosures_R4`: reference and SHA-256 present in README, this record and the excerpt; the four checks have `passed: false` and appear as FAILED here and in the README |
| R5 | keep the gauge-dependent-subset label on every per-graph table and on the eight-graph signed sum; no sum shown as a physics prediction | the label "GAUGE-DEPENDENT SUBSET" on every per-graph table and on the signed sum in `fixtures/values.json`, and on every value table of the README | `verify.py` `labels_R5`: present on all 16 tables, the sum and every README value table; no physics key in the values |

## The producer's failed checks: they stay FAILED

| check | status | what failed | diagnosis (producer) |
|---|---|---|---|
| `L2_D114_authors1tev` | FAILED | route L at n 80 vs route A: 2.8e-06 (threshold 1e-6) | route L not converged in n (n 96: 3.2e-07) |
| `L2_D115_authors1tev` | FAILED | route L at n 80 vs route A: 1.7e-05 | route L not converged in n (n 96: 2.0e-06) |
| `L2_D116_archived500` | FAILED | route L at n 80 vs route A: 3.1e-06 | route L not converged in n (n 96: 2.4e-07) |
| `RBL_D114_authors1tev` | FAILED | direct unreduced longitudinal integrand vs route W: 6.4e-06 | direct integrand under-resolved at n 96; converges to route W at n 128, 160 (diagnostic added after the result) |
| `CC_cross_grid_authors1tev_int` (pilot) | FAILED | 2.0e-8 vs 1e-8 | the n 64 grid error of the integer-power box at 1 TeV; confirmed by the pair review |

Producer diagnosis, verbatim:

- **L2_D114_authors1tev, L2_D115_authors1tev, L2_D116_archived500**: route L (lam 4, quintic(u^2), per-point analytic eps expansion) converges slowly in n for the {D114, D115} and {D113, D116} box topologies: L(n64)-L(n80) up to 1.5e-04, L(n96)-L(n80) up to 1.7e-05 (a factor ~9 per step), and L(n96) vs route A is 3.2e-07, 2.0e-06, 2.4e-07. Aitken extrapolation of L(n64, n80, n96) agrees with route A to <= 1.6e-08, 1.4e-07, 1.3e-09 (diagnostic, added after the result). The checks stay failed. Route A is supported at these points by P3/P2 (<= 6e-8), route B (<= 3.7e-7), SB, M, OLM.
- **RBL_D114_authors1tev**: route W (Ward-reduced, lam 4) is self-consistent n64 vs n96 to 4.0e-10; the DIRECT unreduced integrand (the comparison route, lam 5, u^8, n 96) is under-resolved at eps = -0.70-0.10i and -0.75+0.10i: diagnostic run (added after the result) gives rel to route W 6.4e-06 (n96), 1.1e-06 (n128), 2.3e-07 (n160), 6.3e-07 (n128, lam 3), converging to route W. The check stays failed at its frozen settings.
- **pilot_CC_cross_grid_authors1tev_int (pilot milestone, kept visible, G3)**: failed in the pilot (2.0e-8 vs 1e-8). Diagnosis confirmed here (task 3) and by the reviewer: it is the n = 64 grid error of the integer-power box at 1 TeV (2.3e-08 at eps^0 vs n 112), minus the n 80 error (2.9e-09).
- **negative control N2 (collinear coefficient 1 on the (B,C) line, type C) did NOT fail**: for all type-C graphs the soft-subtracted (B,C) collinear integral vanishes (|I_BC|/|I_AB| <= 1e-15), so the coefficient cannot be tested; substitute N2b (coefficient 1/2 on the (A,B) integral, added after the result) fails as required (rel 0.24-0.37 for all 8 type-C cases).

The six-graph review (C5) found that these failed checks touch no published value: "the published values are route A; route L and the direct unreduced longitudinal integrand are check routes. For the touched cases my C1 comparison passes or is unresolved within combined allowance: D114 authors1tev (max d 9.7e-9 of the order scale, metric and long), D115 authors1tev (6.9e-8), D116 archived500 (4.1e-9); route L at n 80 differs from route A by up to 1.7e-5, my values differ from route A by <= 6.9e-8, so route L, not route A, is unconverged"

## Six-graph review: every failed, unmet or not-established item

### Failed or unmet first

1. **C1 FAIL, allowance understated (14 entries, 0 value failures).** 12 analytically-zero longitudinal eps^-3 entries (all six graphs, both events): producer publishes 1.7e-21..3.1e-20 (6e-13..1e-11 of the order scale; circle aliasing) with allowances 0.1-0.5 % smaller than |value|; D119 authors1tev metric eps^-3 Re (d/a_P = 1.20, confirmed by the exact analytic pole: producer - analytic = 5.7e-12 relative, a_P 4.7e-12) and eps^1 Re (d = 3.2e-14 = 4.4e-10 relative, a_P = 2.4e-14, d/a_P = 1.33; my closed-route value is stable to 2e-16 there and reproduced by my second route to 2.5e-14)

   The 14 entries (d = abs(producer − reviewer), a_P = producer allowance, a_R = reviewer allowance):

   | entry | d | a_P | a_R | d / order scale | fixed by |
   |---|---|---|---|---|---|
   | D114 archived500 long eps^-3 Re | 3.1e-20 | 3.1e-20 | 2.2e-23 | 6.2e-13 | R1 |
   | D114 authors1tev long eps^-3 Re | 6e-21 | 6e-21 | 4.1e-24 | 2.5e-12 | R1 |
   | D115 archived500 long eps^-3 Re | 3.1e-20 | 3.1e-20 | 1.1e-23 | 2.5e-12 | R1 |
   | D115 authors1tev long eps^-3 Re | 6e-21 | 6e-21 | 2.3e-24 | 9.9e-12 | R1 |
   | D116 archived500 long eps^-3 Re | 9e-21 | 9e-21 | 4e-24 | 2.5e-12 | R1 |
   | D116 authors1tev long eps^-3 Re | 1.7e-21 | 1.7e-21 | 6.5e-25 | 9.9e-12 | R1 |
   | D119 archived500 long eps^-3 Re | 2.9e-20 | 2.9e-20 | 3e-23 | 6.2e-13 | R1 |
   | D119 authors1tev metric eps^-3 Re | 1.7e-20 | 1.4e-20 | 1.2e-21 | 5.7e-12 | R2 |
   | D119 authors1tev metric eps^1 Re | 3.2e-14 | 2.4e-14 | 1.8e-16 | 4.4e-10 | R2 |
   | D119 authors1tev long eps^-3 Re | 7.3e-21 | 7.2e-21 | 6.1e-24 | 2.5e-12 | R1 |
   | D121 archived500 long eps^-3 Re | 8.2e-21 | 8.2e-21 | 5.8e-24 | 2.5e-12 | R1 |
   | D121 authors1tev long eps^-3 Re | 2.1e-21 | 2.1e-21 | 7.6e-25 | 9.9e-12 | R1 |
   | D122 archived500 long eps^-3 Re | 2.9e-20 | 2.9e-20 | 2e-23 | 2.5e-12 | R1 |
   | D122 authors1tev long eps^-3 Re | 7.2e-21 | 7.2e-21 | 3.6e-24 | 9.9e-12 | R1 |

2. **C5, allowance honesty: not met everywhere.** NOT met everywhere: of the 170 components where my value resolves the difference (d > a_R), 35 exceed the producer allowance: D119 authors1tev metric eps^-3 / eps^1 Re (1.20 / 1.33), and 33 entries at d/a_P <= 1.003 and <= 1e-11 of the order scale (long eps^-3, eps^-2 of all six, long eps^-1 Re of the four, D114 authors1tev metric eps^-3 Re). The floor max(internal, 3|n64 - n80|) is honest elsewhere; it under-covers analytically zero or roundoff-level components

3. **C4, the reviewer's own criterion error (a correction by the reviewer).** my criteria required longitudinal eps^-2 = 0 for all six; that is wrong for the type-C graphs D115, D116, D121, D122, whose longitudinal part is a massless bubble times the 1/eps prefactor and has a genuine eps^-2 pole. My own frozen values contain it (e.g. D115 archived500 -2.5303522236e-08) and the producer's agree under C1 (PASS). The 8 resulting C4 'FAIL's are mine, not the producer's. The same error is in the earlier record (qqbar-crossline-dressed-boxes-six-independent-values.json: 'long eps^-3, eps^-2 are analytically zero' and 'their eps^-3 and eps^-2 come from the metric part alone'); correct reading: long eps^-3 = 0 for all six, long eps^-2 = 0 for D114 and D119 only

   In plain words: the reviewer's earlier statement that the longitudinal eps^-2 vanishes for all six graphs was wrong for the type-C graphs D115, D116, D121, D122. Their longitudinal part has a genuine eps^-2 pole. The longitudinal eps^-3 vanishes for all eight graphs, and the longitudinal eps^-2 vanishes only for D113, D114, D119 and D120. Run on the published values, `compare6.py` still prints its 8 C4 "FAIL"s; they are exactly these 8 entries (D115, D116, D121, D122 × 2 events, long eps^-2 Re) and are the reviewer's error, not a fault of the values.

4. **C1 unresolved.** 66 components lie outside the producer allowance but inside the combined allowance (all on the four split-route graphs or at the 1e-13 level): the 27 eps^-3 ones (up to d/a_P = 31) are adjudicated by the exact analytic pole in the producer's favour (producer within 1.1e-10 of the analytic, my split route within 6.5e-9); the remaining 39 (up to d/a_P = 12.6, D121 archived500 metric eps^-2 Re; all <= 1.0e-9 of the order scale) cannot be adjudicated by my accuracy and are covered by R3

### Not established (six-graph review)

- no MadLoop or integer-power control from the reviewer side for the six routes (the producer has MadLoop and oneloopmaster controls; not rerun here)
- two phase-space points only; quark channel only
- independent confirmation of D115, D116, D121, D122 at eps^-2..eps^1 is limited to the reviewer split-route accuracy (differences <= 6.9e-8 of the order scale, recommended published allowance up to 7.3e-7 of the order scale); below that the values rest on the producer route A with the non-independent route L
- the producer's four failed checks stay failed (route L not converged at n 80; direct longitudinal integrand under-resolved at its frozen settings)
- the package is a gauge-dependent subset: the abelian Ward identity needs the dressed-gluon insertions outside the set (pentagons D107-D110 etc.)

## Pair review (D113, D120): every failed, unmet or not-done item

1. **Allowance understated (resolved by gate G1):** D113 authors1tev metric and total eps^0 Im raw mu^2=1: producer − reviewer = -6.64e-15; producer allowance 4.41e-15 (metric) / 4.69e-15 (total); reviewer uncertainty 4.1e-18; ratio 1.5; 2.7e-08 relative to the component. The producer's G1 floor raised it to 8.2e-15, which covers it.
2. **Unresolved small exceedances:** 16 entries exceed the producer allowance by <=3.0x at the 1e-12-relative level where the reviewer uncertainty exceeds the difference (D120 eps^-3 Re; long eps^-1 Re at mu=m_t)
3. **Allowance level claim:** per-component actual errors reach 2.7e-8 (metric eps^0) and 7.6e-8 (metric eps^1) relative to the component at 1 TeV; '1e-8 allowances' is not uniform
4. **Producer failed check:** CC_cross_grid_authors1tev_int stays failed as recorded; diagnosis confirmed
5. **Not done by the reviewer:**
   - no MadLoop rerun (compared with producer-recorded MadLoop values)
   - no D132 recomputation
   - other six routes not reviewed
   - two events only
6. **Blindness:** D113 archived500 raw mu^2=1 eps^-3 and eps^0 total were disclosed in the brief and used to confirm conventions (non-blind); all other entries frozen at 2026-12-10T07:58:31Z before any producer value was read (first comparison 08:01:39Z)

## Corruption controls run by the six-graph review

all five detected (relative to the uncorrupted baseline of 14 C1 / 20 C4 fails): conjugated i0 (D121) +22 value fails; colour swap (D116 x -7/2, D115 x -2/7) +100; dropped leading pole (D122) +63 transport fails and +4 value fails; swapped C-partners D115<->D122 +100 and D114<->D119 +96 (`compare6.py` C6). The release steward reran `compare6.py` on the published values: every control is still detected.

