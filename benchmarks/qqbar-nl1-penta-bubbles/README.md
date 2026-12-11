# q q̄ → t t̄ H, n_l¹ penta-bubbles: D107, D108, D109, D110

This package holds the four in-progress graphs of the q q̄ n_l¹ cell (`qqbar-two_loop_born-1`): **D107, D108, D109 and D110**, the penta-bubbles. Each is a two-loop q q̄ → t t̄ H graph: a pentagon (light-quark propagator, two gluons, two top propagators around the Higgs vertex) with a massless light-quark bubble on one of the two gluons.

**GAUGE-DEPENDENT SUBSET:** these are single Feynman-gauge graphs. No sum over them is a channel total. They are among the dressed-gluon insertions that the abelian Ward identity of the cross-line set ([`../qqbar-crossline-dressed-boxes8`](../qqbar-crossline-dressed-boxes8/README.md)) needs.

```bash
python3 -B -I benchmarks/qqbar-nl1-penta-bubbles/verify.py     # 16 checks, 7 negative controls, well under a second
```

The verifier needs Python 3.8+ and nothing else, and reads only this directory. Exit code 0 means:
- every check passed;
- every negative control failed as required;
- `results.json` was regenerated identically.

## What is released

Exactly what the producer's record ships, nothing more:
- **Event:** the archived 500 GeV event only (the 750 GeV event was not evaluated, by coordinator decision).
- **Measure and scale:** raw measure, μ² = 1 GeV².
- **Orders:** ε⁻³ to ε⁰.
- **Components:** the metric part, the Ward-reduced longitudinal part (longW), total = metric + longW, and total × colour.
- **Format:** each entry is [Re, Im, aRe, aIm], with a the producer's allowance. The allowance is an **estimate, not a bound**: 3 × the last grid-step difference per sector, summed over sectors.

Observable (the cross-line release convention): 2 sum B^* M_graph per raw component (as the cross-line release): raw measure, mu^2 = 1 GeV^2, colour stripped unless *_with_colour, g_s = |y_t| = 1, bare, HV, Feynman gauge, per light flavour.

Colour: **7/6 for D107 and D110** and **−1/3 for D108 and D109**. The reviewer recomputed these with explicit Gell-Mann matrices. Values are colour-stripped except `total_with_colour`. The C partners are D107/D110 and D108/D109.

## Release table

The review's table is release-with-label for all four, "plain release once F1 is fixed". F1 is fixed here (next section), so all four are **released**. Dashboard: `in_progress` → `complete`.

| Graph | Stable id | Colour | C partner | Status | max \|reviewer − producer\| / a (excl. analytic zeros) | reviewer σ / \|total ε⁰\| | largest allowance / order scale (total) | Dashboard |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| D107 | `e5f45ebef02eda123878b2865f85a8e5` | 7/6 | D110 | release | 0.485 | 2.5e-07 | 2.3e-04 | `in_progress` → `complete` |
| D108 | `5fc4953de640d93c3a63d5e6da35d5b3` | −1/3 | D109 | release | 0.485 | 5.9e-07 | 1.6e-03 | `in_progress` → `complete` |
| D109 | `e5b7ba44f2f025620a19cae1719f3aed` | −1/3 | D108 | release | 0.056 | 1.3e-07 | 1.3e-03 | `in_progress` → `complete` |
| D110 | `78dbb31fe6c47400a8590f0c3b1b6547` | 7/6 | D107 | release | 0.056 | 4.0e-06 | 6.6e-04 | `in_progress` → `complete` |

Descriptive notes that travel with the values (`fixtures/release-table.json`):
- GAUGE-DEPENDENT SUBSET;
- archived 500 GeV only;
- the allowance is an estimate, not a bound.

## Independent review and findings

The reviewer is **Claude Opus 5.5, fresh context, independent account**. Verdict: **PASS-WITH-FINDINGS**. The review was pre-registered before any penta-bubble value was computed; the registration ships as `review/PREREGISTER.redacted.txt`.
- **Independence:** none of the producer's code was imported or run. The reviewer used its own graph walker, numerator, Ward reduction, sector decomposition and lattice QMC.
- **Calibration:** it reproduced the released D113 to 1e-8 relative.
- **Rule:** |reviewer − producer| ≤ a + 3σ_reviewer per component.

The verifier recomputes the comparison from the shipped numbers and reproduces the review's per-entry results.

- **F1 (fixed here).** The Ward-reduced longitudinal ε⁻³ entries (Re and Im, all four graphs) are **analytically zero**: each piece is a triangle with only a soft 1/ε, so with the bubble factor it starts at ε⁻². The reviewer's route gives **exactly 0**. The producer stores numerical noise of 4e-23 to 7e-23 with allowances of 4e-25 to 6e-24, so its allowance did not cover the exact value. These 8 entries failed the review's rule.
  - Fix, following the cross-line release rule: the stored values are kept **unchanged**, and these entries get an allowance of **2|value|**. Here 2|value| exceeds the producer's allowance, so it equals max(a_producer, 2|value|).
  - **No other value or allowance is changed.** The verifier checks every other number against the producer's record.
  - The effect on total and total × colour at ε⁻³ is about 1e-15 relative, inside their allowances. Those entries are unchanged.

  | Graph | longW ε⁻³ Re | longW ε⁻³ Im | producer allowance (Re / Im) | released allowance 2\|value\| (Re / Im) | reviewer (Re / Im) |
  | --- | --- | --- | --- | --- | --- |
  | D107 | -4.03e-23 | -6.62e-23 | 1.2e-24 / 7.2e-25 | 8.1e-23 / 1.3e-22 | 0.0 / 0.0 |
  | D108 | 4.05e-23 | 6.62e-23 | 8.3e-25 / 4.1e-25 | 8.1e-23 / 1.3e-22 | 0.0 / 0.0 |
  | D109 | 4.34e-23 | 6.50e-23 | 4.8e-24 / 1.7e-24 | 8.7e-23 / 1.3e-22 | 0.0 / 0.0 |
  | D110 | -4.35e-23 | -6.58e-23 | 6.2e-24 / 7.2e-25 | 8.7e-23 / 1.3e-22 | 0.0 / 0.0 |

- **F2 (disclosed): the producer's internal controls are not independent of its production route.**
  - The controls **share the builder** `amp_pb.py` (propagators, routing, kinematics, the int build) with the kernel route. Only the Clifford numerator and the NinjaRS tensor integrals of the control route are separate.
  - The C-conjugation check (T4) runs the same code on the conjugated event, so it tests the builder's C mapping, not values.
  - The **analytic leading pole** (T2, metric ε⁻³) is the producer's only independent internal check. It agrees within the allowance, and the reviewer's ε⁻³ agrees with it to 8e-11.
  - **Independence of the released values comes from the reviewer's route.**
  - The producer's negative controls NC1–NC5 fail as required, so its checks have teeth.
- **F3 (disclosed): the allowances are conservative.**
  - 40–99% of most allowances comes from sectors with a single n32 → n40 step, which no extrapolation can test.
  - The reviewer's independent values agree to **≤ 0.49× the allowance** (0.4855 at worst, excluding the analytically zero entries, which sit at exactly 0.5 by construction of 2|value|).
  - The allowances are honest and could be narrower. They are released as the producer set them.
- **Not reviewed:** the 750 GeV event (not produced), and the int (ν = 1) part as a value (a control only).

## The producer's unmet items (from its record)

- **TIRust:** the T1b control (TIRust vs NinjaRS) is unmet for all four graphs. TIRust returns `UnqualifiedMasslessBoundary` for these pentagons, a library limitation. NinjaRS is the required control and passes.
- **Precision:** below the cross-line boxes' release grade. The allowance relative to the order scale is 2.5e-5 to 1.6e-3, against 1.0e-8 to 5.7e-6 for the released cross-line boxes.
- **D108 grid rule:** the per-sector grid rule for D108's int part was chosen after diagnostics, so it is **not blind**. D107, D109, D110 and all metric parts are blind. The reviewer sees no tuning bias: D108 agrees to ≤ 0.11 a. The int part is not a released quantity.
- **C-conjugation:** checked for two runs only.
- **Distinct controls:** at ν = 1 the controls cover two distinct pentagons, not four.
- **Process incident:** the first production queue was killed by a harness time limit. It was relaunched with per-sector checkpoints and the grid rule unchanged.

## Values (total, colour-stripped and with colour)

Raw, μ² = 1 GeV², archived 500 GeV, GeV⁻² per light flavour. The metric and longW parts are in `fixtures/release-values.json`.

| Graph | order | total Re | total Im | aRe | aIm | total × colour Re | total × colour Im |
| --- | --- | --- | --- | --- | --- | --- | --- |
| D107 | ε⁻³ | 5.3302139854e-08 | 3.1581360609e-14 | 9.8e-12 | 1.2e-11 | 6.2185829830e-08 | 3.6844920710e-14 |
| D107 | ε⁻² | -1.2848417744e-06 | 4.5529121105e-07 | 1.5e-10 | 1.5e-10 | -1.4989820701e-06 | 5.3117307956e-07 |
| D107 | ε⁻¹ | 1.4165946153e-05 | -1.0420903299e-05 | 5.3e-10 | 6.5e-10 | 1.6526937178e-05 | -1.2157720516e-05 |
| D107 | ε⁰ | -9.4282896263e-05 | 1.1698543146e-04 | 2.9e-09 | 1.0e-09 | -1.0999671231e-04 | 1.3648300337e-04 |
| D108 | ε⁻³ | -5.3300455733e-08 | -4.0873171546e-13 | 2.4e-11 | 8.6e-11 | 1.7766818578e-08 | 1.3624390515e-13 |
| D108 | ε⁻² | 1.3062866462e-06 | -4.3203223373e-07 | 9.4e-10 | 7.8e-10 | -4.3542888205e-07 | 1.4401074458e-07 |
| D108 | ε⁻¹ | -1.4821160203e-05 | 9.9310109730e-06 | 7.6e-09 | 4.9e-09 | 4.9403867342e-06 | -3.3103369910e-06 |
| D108 | ε⁰ | 1.0342093815e-04 | -1.1297425691e-04 | 4.0e-08 | 2.9e-08 | -3.4473646049e-05 | 3.7658085635e-05 |
| D109 | ε⁻³ | -5.0543198813e-08 | -5.9412747131e-13 | 2.6e-11 | 6.7e-11 | 1.6847732938e-08 | 1.9804249044e-13 |
| D109 | ε⁻² | 1.2235033298e-06 | -4.2384954982e-07 | 1.4e-09 | 5.3e-10 | -4.0783444327e-07 | 1.4128318327e-07 |
| D109 | ε⁻¹ | -1.3635494670e-05 | 9.6615089503e-06 | 6.4e-09 | 5.6e-09 | 4.5451648900e-06 | -3.2205029834e-06 |
| D109 | ε⁰ | 9.2728592614e-05 | -1.0844159872e-04 | 2.3e-08 | 2.0e-08 | -3.0909530871e-05 | 3.6147199572e-05 |
| D110 | ε⁻³ | 5.0543120859e-08 | 1.0162341490e-13 | 1.6e-11 | 3.3e-11 | 5.8966974335e-08 | 1.1856065071e-13 |
| D110 | ε⁻² | -1.2467051743e-06 | 4.2030607323e-07 | 4.2e-10 | 2.3e-10 | -1.4544893700e-06 | 4.9035708543e-07 |
| D110 | ε⁻¹ | 1.4178568439e-05 | -9.7464835359e-06 | 2.3e-09 | 1.8e-09 | 1.6541663179e-05 | -1.1370897459e-05 |
| D110 | ε⁰ | -9.8563450425e-05 | 1.1155613036e-04 | 6.5e-09 | 1.3e-08 | -1.1499069216e-04 | 1.3014881875e-04 |

## Provenance and redaction

- **Producer record (sha256 c775ec9c…):** all 48 cited files still have their cited sha256.
  - 45 ship byte-exact in `producer/`: the pre-registration, kernel, run outputs, compare file and clean sources. Large run files are gzipped.
  - 3 sources with private paths are kept privately by the release steward: `src/ctrl_pb.py`, `src/make_pb_handoff.py`, `src/record.py`.
- **Review record (sha256 c5c801ae…):** 20 of its 27 cited files ship byte-exact in `review/` (outputs and clean sources).
  - `PREREGISTER.txt` ships redacted.
  - Five sources with account labels or private paths are kept privately.
  - `logs/ledger.txt` no longer has its cited sha256, because the append-only ledger was appended after the record. It is not shipped.
  - All of these are listed in `fixtures/provenance.json`.
- **Redaction:** `fixtures/records/` holds both records as public extracts: the whole record, every string through a fixed **redaction** rule (private paths and worker directories to placeholders, account labels to "the producer" / "the reviewer"), with the full record's sha256.

## Files

| File | Content |
| --- | --- |
| `fixtures/release-values.json` | released values, 4 graphs × 4 orders × 4 components × [Re, Im, aRe, aIm], and the 4 changed entries |
| `fixtures/release-table.json` | stable id, colour, C partner, status, the reviewer's decision and label verbatim, agreement |
| `fixtures/records/*.json` | public extracts of the producer's record and the review |
| `fixtures/provenance.json` | record pins, cited files (shipped, private), sha256 of every fixture |
| `producer/`, `review/` | the producer's and the reviewer's clean cited files, byte-exact |
| `catalogue-entry.json` | source rows for the dashboard catalogue |
| `verify.py`, `results.json` | standard-library verifier and its regenerated output |
| `MANIFEST.sha256` | sha256 of every package file except `results.json` |

Negative controls, each of which must fail for its stated reason:
- a corrupted value;
- one graph's sign flipped;
- F1 not applied;
- another allowance widened;
- a wrong colour;
- a producer file byte changed;
- a reviewer value changed.
