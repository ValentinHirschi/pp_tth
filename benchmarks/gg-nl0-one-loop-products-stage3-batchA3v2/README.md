# g g n_l⁰ one-loop products stage 3, batch A3 v2 (16 graphs)

Per-graph values of the 16 two-loop graphs of g g → t t̄ H (n_l⁰) whose one-loop factors include T19–T22, the factors with the [gtg] three-gluon vertex on an external gluon between two massless loop gluons. These 16 graphs were withheld from the A/A2 release ([`../gg-nl0-one-loop-products-stage3-batchA-A2`](../gg-nl0-one-loop-products-stage3-batchA-A2/README.md)) because 8 of them had the wrong overall sign. The producer located the cause, fixed it and re-issued them (A3 v2). An independent review confirmed the fix and the values. The conventions, events and blocks are those of the A/A2 package: f_G in GeV⁻², 't Hooft–Veltman, Feynman gauge with ghosts, g_s = |g_Htt| = 1, orders ε⁻⁴…ε¹, μ² = m_t² and 1 GeV², both polarisation references, raw and exp measures. The archived 500 GeV point uses m_t = 173.3 GeV; the 1 TeV point uses m_t = 175 GeV.

```bash
python3 -B -I benchmarks/gg-nl0-one-loop-products-stage3-batchA3v2/verify.py     # 14 checks, 6 negative controls, a few seconds
```

It needs Python 3.8+ and nothing else. It reads this directory and one public file of the repository (the stage-2 events, pinned by sha256). Exit code 0 means every check passed, every negative control failed as required, and `results.json` was regenerated identically.

## Release table (the A3 v2 review's, binding)

All **16 graphs** are released: 8 `release` and 8 `release with label` (dashboard `complete` / `complete-with-label`). None is withheld.

- **T19 graphs** (D2907, D2999, D3005, D3020): "factor-level C check misses at ε² (1 of 64 components) at the archived event; graph-level C passes".
- **T21 graphs** (D3171, D3263, D3269, D3284): "route P misses P1/P2 thresholds at 1 TeV; u (via a_B) covers it; independent value agrees within T at 1 TeV".

| Graph | Stable id | Factors (line order) | Status | Label | Withdrawn value relative to v2 | Worst \|diff\|/T vs independent (archived / 1 TeV, review) | Independent settings |
| --- | --- | --- | --- | --- | --- | --- | --- |
| D2903 | `b0aecd698233d8720fabf1c85fdb42cb` | T20- × T04 | release | — | +1 | 0.0004 / 0.0 | c |
| D2907 | `af4a85330dd933bc3f1517030e4e926d` | T19- × T16 | release with label | T19 label | +1 | 0.0798 / 0.0 | c, n, l |
| D2999 | `582e1c30e70ae4c4241621dbf21188f5` | T03 × T19+ | release with label | T19 label | −1 (sign was wrong) | 0.0249 / 0.0 | c |
| D3005 | `a47ba8ed82d34ecaba246b7e86378603` | T19- × T07 | release with label | T19 label | +1 | 0.0341 / 0.0 | c |
| D3020 | `79054bda707feb52332d63f4e837cf2b` | T01 × T19+ | release with label | T19 label | −1 (sign was wrong) | 0.2306 / 0.0 | c |
| D3040 | `2a77711ba8c8e1fc119ae95e64bd1485` | T15 × T20+ | release | — | −1 (sign was wrong) | 0.0008 / 0.0 | c |
| D3045 | `515ea87aeebf7a5ce6a1eb3b146bbbc1` | T20- × T02 | release | — | +1 | 0.0026 / 0.0 | c |
| D3059 | `041f0fa7706dc3c6a7dfecdd8e405ee3` | T08 × T20+ | release | — | −1 (sign was wrong) | 0.0001 / 0.0 | c |
| D3167 | `6889e6a3c4db2704eb6cdbe2575d2235` | T22- × T04 | release | — | +1 | 0.0 / 0.0 | c |
| D3171 | `3619729aaeafdb56fc02e09891953b9f` | T21- × T14 | release with label | T21 label | +1 | 0.0 / 0.0501 | c |
| D3263 | `1f6462eeb6f7445e8c6d0952bf87c457` | T03 × T21+ | release with label | T21 label | −1 (sign was wrong) | 0.0 / 0.0244 | c |
| D3269 | `09a6105962f70b8ca553c8f9e80ee0cd` | T21- × T05 | release with label | T21 label | +1 | 0.0 / 0.0579 | c, n, l |
| D3284 | `d53486282d630814b1ed88f47c4a6395` | T01 × T21+ | release with label | T21 label | −1 (sign was wrong) | 0.0 / 0.0497 | c |
| D3304 | `e23e31c1b898b2ae85de84f0819fed7f` | T13 × T22+ | release | — | −1 (sign was wrong) | 0.0 / 0.0 | c, n, l |
| D3309 | `ae8e6c6ec2b909a694a2c5c251968f5b` | T22- × T02 | release | — | +1 | 0.0 / 0.0 | c |
| D3323 | `c90a6b0d82058168e545202c0f87f975` | T06 × T22+ | release | — | −1 (sign was wrong) | 0.0 / 0.0001 | c |

Central value: route P per parity-aware factor class, with route-A partners and route-A assembly. Uncertainty: **u = max(|P − B|, a_P, a_B)** per value (complex modulus), with a_P and a_B the spreads of the route-P and route-B variants. The producer's graph-level criteria C and D1 pass for every graph at both events. The values file ships byte-exact (gzip) in `fixtures/producer/out4/release/`. Its sha256 (9ea157ec…) is the one cited by the producer's A3 v2 record and the A3 v2 review, and the verifier checks it.

## Root cause of the withdrawn sign

The producer's private drivers reused one-loop factors across graphs. The **factor-reuse key** ignored the leg order (parity) of a ggg vertex inside the factor. Each factor was computed once from the key's first graph and carried that graph's leg order. The colour weight f^abc was taken from each graph's own leg order. So every graph whose ggg leg parity differed from the representative's got −1: D2999, D3020, D3040, D3059, D3263, D3284, D3304 and D3323, at both events, all orders and blocks. All the producer's A3 routes shared that reuse, so none of its controls could see the error.

The public `routes.py` is unaffected. It writes the ggg Lorentz vertex and f^abc in the same per-graph leg order and reuses only scalar kernels, which carry no numerator. The fix keys reused factors by segment and parity. The withdrawn values were the old pipeline's, and **A3 v2 = ± withdrawn to 5e-15** relative (−1 for the 8 graphs above, +1 for the other 8). No released A or A2 value and no public stage-2 value is affected. The A3 v2 review confirmed this on the released A graphs with a ggg vertex and on the stage-2 words.

## Sign control

The producer pre-declared an orientation-independent control before any result:
- **SC-L** relabels every ggg vertex of the graph by an odd permutation of its legs, recomputes every factor from the graph's own segments (route B-sub, no reuse) and assembles the whole graph.
- **SC-O** does the same without relabelling.

A value V passes iff max|X − V| / max|f_G| ≤ 10⁻⁴; a sign error gives 2. Results:
- SC-L and SC-O pass for A3 v2: **32/32** (16 graphs × 2 events) each.
- SC-L fails against the withdrawn A3 values for exactly the 8 graphs above, so the control can see the defect.
- SC-L and SC-O pass for the 12 released batch-A graphs with a ggg vertex (24/24). The old reuse pipeline fails the control for the 4 whose ggg vertex sits in a reused factor.

The records are `fixtures/records/root_cause.json`, `sign_control.json` and `producer_A3v2.json`. The verifier checks that the producer's control, the root cause, the A3 v2 review and the release table name the same 8 graphs.

## Independent values

The independent check is the **stage-3 reviewer's own values** of all 16 graphs at both events (own numerators, colour, Born, assembly and one-loop engine), shipped byte-exact in `fixtures/independent-values/<event>/<graph>.json`. The A3 v2 review compared them with A3 v2, and the verifier recomputes the comparison:
- 3072/3072 entries agree within T = max(3u, 3e_mine, 10⁻¹² G), G the block maximum;
- the sign agrees in **32/32** graph-events;
- the worst entry is 0.23 T (D3020, archived).

Two qualifications:
- **Pre-registered vs post-comparison.** Only D2907, D3269 and D3304 were in the stage-3 reviewer's pre-registered A3 sample (settings c, n, l). The other 13 come from its **post-comparison** diagnostic of all 16 graphs (setting c only). They carry e_mine = 0, so T is set there by the producer's u or by the 10⁻¹² G floor.
- **One table entry differs.** The verifier reproduces the review's worst |diff|/T per graph-event to 4 decimals except for D3005 at the archived event: 0.0322 recomputed against 0.0341 in the review. Both are far below 1.

## Independent review of A3 v2

By **Claude Opus 5.5 (independent account)**. It was **not a fresh context**: the same session had earlier reviewed the T1 tables, the DE anchor and the 23 uncovered words, but had no prior contact with the gg n_l⁰ work. It was pre-registered. Verdict **CONFIRMED**:
- the root cause;
- the parity-aware key;
- released A/A2 and public stage-2 values unaffected;
- A3 v2 against the independent values (above);
- the F2 spot check.

The release table is 8 release, 8 release with label and 0 withhold. The record extract is `fixtures/records/independent_review.json`.

Findings disclosed:
- **T1e is the reviewer's own pre-registration wording error.** It pre-registered that an opposite-parity representative for T20/T22 would flip {D2903, D3040, D3045, D3059, D3167, D3304, D3309, D3323}. Its script found that only 4 of these (D2903, D3045, D3167, D3309) would then have the wrong sign. All 8 members change sign relative to the withdrawn values, which matches the producer's statement. The reviewer read it that way only after seeing the data, and does not count T1e as a pre-registered pass.
- **The review's independence limits:**
  - (a) its parity census is its own code but applies the same canonical-role convention as the producer's fixed key;
  - (b) the grouping imports the producer's old key, because the defect is a property of that key;
  - (c) its re-run of released values imports the producer's route-B modules, so it tests relabelling invariance, not an independent integration;
  - (d) for the values, independence comes from the stage-3 reviewer's values, with e_mine = 0 for 13 of 16 graphs.
- **Batch B (no released or A3 v2 value affected):** old factor keys were shared across batches A3 and B and mixed parity there. Batch-B production must use the parity-aware key or no reuse.
- **Producer items carried into labels or notes:**
  - route P missed its pre-registered P1/P2 calibration thresholds for T21 at 1 TeV (label; u ≥ a_B covers it);
  - factor-level C misses at ε² for T19 at the archived event (label; graph-level C passes);
  - route P shares route B's fitted numerator, and the NinjaRS check D1 covers only graph orders ≤ ε⁻¹;
  - route B-sub is less accurate than route P, which inflates u for some graphs up to 5.8 × 10⁻⁸ relative;
  - the withdrawn record's route-B controls N1/N2/N4 were not re-run; the sign control and P4 replace them.

## Provenance (F2 erratum)

The producer's F2 erratum (record sha256 4ac0af9c…) lists the files cited by the five stage-3 records that changed after those records were written. It made **frozen** copies under the cited sha256 wherever the bytes could be reconstructed:
- 13 frozen copies exist; 5 ship byte-exact (gzip) in `fixtures/producer-frozen/<sha256[:16]>/` and the verifier checks each against the erratum's cited sha256;
- the other 8 (logs, the record builder and a library wrapper) contain private paths, and byte-exact copies are kept privately by the release steward;
- one file could not be restored: `out/L/summary-archived-L.json` (library fit diagnostics of the A2 run, overwritten by a later batch-B probe). It is safe to lack because **no value pipeline reads it**, and it is not among the files cited by the A3 v2 record.

All 67 files cited by the A3 v2 record still have their cited sha256 (`fixtures/provenance.json`).

## Record extracts and redaction

`fixtures/records/` holds the five records as public extracts: the producer's A3 v2 record, the root cause, the sign control, the F2 erratum and the A3 v2 review. Each extract is the whole record, with every string passed through a fixed **redaction** rule, and names the full record's sha256. The rule maps private paths and worker directories to placeholders and account labels to roles ("the producer", "the A3 v2 reviewer", "the stage-3 reviewer"). The rule is stated in each extract.

## Files

| File | Content |
| --- | --- |
| `fixtures/producer/out4/release/batchA3v2-values.json.gz` | the producer's A3 v2 values file, byte-exact: per graph and event, 8 blocks × ε⁻⁴…ε¹, value, u, a_P, a_B, \|P − B\|, C and D1 flags |
| `fixtures/independent-values/<event>/<graph>.json` | the stage-3 reviewer's own values of the 16 graphs (both events), byte-exact |
| `fixtures/release-table.json` | 16 graphs: stable id, cell, factors, status, labels (short and the reviewer's verbatim), dashboard status, independent-check summary, withdrawn-value relation |
| `fixtures/records/*.json` | public extracts of the five records |
| `fixtures/producer-frozen/` | the 5 shippable frozen copies of the F2 erratum |
| `fixtures/provenance.json` | values-file pin, record pins, the A3 v2 record's cited files, F2 frozen copies, sha256 of every shipped fixture |
| `verify.py`, `results.json` | standard-library verifier and its regenerated output |
| `MANIFEST.sha256` | sha256 of every package file except `results.json` |
