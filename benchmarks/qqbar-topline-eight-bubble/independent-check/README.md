# Independent check of the eight top-line light-bubble graphs: longitudinal anchor (addendum)

This directory is an **addendum** to the release `benchmarks/qqbar-topline-eight-bubble/` (commit 5623f7e). It does not change any file or value of that release. The release's `verify.py` and `manifest.json` are untouched, and the files here are not in its manifest.

A separate checker recomputed the eight graphs D128, D130, D131, D132, D144, D151, D156 and D160 with its own code. It compared every released component, ε⁻³ … ε¹, Re and Im, at the three events and in the four charts, against a pre-registered rule. This directory ships:

- the full comparison table;
- the checker's Laurent coefficients for every run and variant, from which the table can be recomputed;
- the pre-registration and the post-hoc amendment;
- the code pins;
- an offline verifier.

```
python3 -B -I benchmarks/qqbar-topline-eight-bubble/independent-check/verify.py [--output receipt.json]
```

The verifier uses the Python standard library only and runs in under 2 s. It exits 0 only if every check holds.

## Labels

- **longitudinal PASS at all 3 events including 1 TeV, all 4 charts, through eps^+1, including -C_A/2.**
  - All 1056 longitudinal entries at ε⁻² … ε¹ are PASS: 8 graphs × 3 events (`archived500`, `archived750`, `authors1tev`) × 4 charts (`raw_mu2=1`, `raw_mu=mt`, `exp_mu2=1`, `exp_mu=mt`).
  - The 1056 entries cover the full-colour longitudinal piece in every chart, and in `raw_mu2=1` also the C_F and −C_A/2 colour projections.
  - The verdict is identical with and without amendment A1.
- **eps^-3 UNRESOLVED (analytic zeros at noise level).**
  - ε⁻³ is analytically zero on both sides.
  - The 110 non-PASS longitudinal entries are all ε⁻³, and all are UNRESOLVED; none is FAIL. They compare two noise-level residues, e.g. 1e-24 against ε⁻² values of order 1e-8 to 1e-9.
  - The checker's own ε⁻³/ε⁻² ratio is ≤ 1e-9 for every longitudinal run.
- **metric check only post hoc.**
  - **Pre-registered setting (λ = 8):** the g_{μν} pieces are not converged. 11 of 24 metric cells are non-informative: the checker's allowance exceeds 1e-3 of the largest released value, up to 2.6e3 of it for D151 at 1 TeV. Their PASS verdicts carry no weight. Two entries are UNRESOLVED: D130 at 500 GeV, ε¹, ratio 1.0000013.
  - **Post-hoc amendment A1 (λ = 5 central):** every metric entry at ε⁻² … ε¹ is PASS, and all 24 cells are informative. D131/D132 at 500 GeV are the least informative cells, at 6.8e-6 of the maximum (6.796e-6 and 6.895e-6). The metric agreement is therefore a **post-hoc** check, not a pre-registered one.

| comparison | rows | metric PASS / UNRESOLVED | longitudinal PASS / UNRESOLVED | FAIL | ε⁻³ rule (checker) |
|---|---|---|---|---|---|
| pre-registered (`data/comparison-preregistered.json.gz`) | 2640 | 1259 / 61 | 1210 / 110 | 0 | max ratio 2.98e-9, not all ≤ 1e-9 (metric) |
| A1, metric only (`data/comparison-a1-metric.json.gz`) | 1320 | 1190 / 130 | identical to pre-registered | 0 | max ratio 5.10e-12, all pass |

At ε⁻² … ε¹ the only UNRESOLVED entries are the two pre-registered metric entries of D130 at 500 GeV; every other UNRESOLVED entry is at ε⁻³.

## The comparison rule (pre-registered)

All values are colour-included, in GeV⁻². They are compared with `../results.json` at `results[event][chart][graph]["full_colour_{metric,long}"]` and, in `raw_mu2=1`, at `CF_*` and, on the spanning graphs, `mCA2_*`.

- **Checker value.** colour × the central run's Laurent coefficient at raw μ² = 1.
  - Central run: `n80` (80 points on the ε circle, K = 24, ρ = 0.1, λ = 8).
  - The longitudinal piece comes from the Ward-reduced runs (`longW_*`).
- **Allowance δ_mine**, separately for Re and Im: |colour| × max(spread of the variants around the central value, 3 × |central − n64|).
  - Variants: `n64`, `n96`, `K32` (64 points, K = 32, ρ = 0.12), `lam5` (64 points, λ = 5).
  - Floor: 2e-12 × |colour| × max(|Re|, |Im|).
- **Other charts.** Coefficients are transported with a_k = ℓ^k/k!. Here ℓ = 2 ln m_t² for μ = m_t (m_t = 173.3 GeV at the archived events, 175 GeV at 1 TeV), plus 2γ_E for the exp measure. The allowances are transported with |a_k|.
- **Colour.** As the checker computed it, in floats: spanning graphs (C_F − C_A/2) T_F × 2 = −1/6, side graphs C_F T_F × 2 = 4/3 (`data/colour.json`). The C_F and −C_A/2 projections use 4/3 and −3/2 on the colour-stripped value.
- **Verdict** per Re and Im: ratio = |mine − released| / (δ_mine + δ_released). The verdict is PASS if ratio ≤ 1, UNRESOLVED if ≤ 10, otherwise FAIL.
- **ε⁻³ rule (checker side):** |c₋₃| ≤ 1e-9 |c₋₂|.
- **Five negative controls.** Each must give a worst ratio > 10 at all three events (orders ε⁻² … ε¹). All five do, by factors ≥ 9.8e10:
  1. the longitudinal sign flipped;
  2. the Born ordering swapped (BOX_A ↔ BOX_B, Vg_A ↔ Vg_B, VH_A ↔ VH_B, SE_A ↔ SE_B);
  3. the C_F colour used for the full colour of the spanning graphs;
  4. the gluon power 1+ε instead of 2+ε in the longitudinal piece (`longWnu1`);
  5. the release's ε^n compared with the checker's ε^(n−1).
- **Internal check.** On D144 and D156 the direct longitudinal integrand (`long_*`) agrees with the Ward-reduced one: max ratio 0.20, max relative difference 1.95e-11.

### Note on the worst longitudinal ratio

The worst longitudinal ratio, 0.9999(±1e-4), is **structural, not marginal**. It occurs at D144, 1 TeV, ε⁻², Re.

- There δ_mine is the spread of the `K32` variant, and that variant coincides with the release: |K32 − released| = 4.1e-25 GeV⁻², 3e-16 relative.
- The ratio depends on colour rounding at 1e-4. With the checker's float 4/3 it is 0.99995; with an exact 4/3 it is 0.99985.
- The pre-registered metric D130 500 GeV ε¹ entry (ratio 1.0000013) has the same structure with the `lam5` variant.

## Pre-registration, amendment A1 and smoke tests

`documents/PREREGISTRATION-part1.md` and `documents/AMENDMENT-part1-metric.md` are the checker's documents. They are verbatim, except that one line of the pre-registration had its three account labels replaced by `[label redacted]`. The original hashes are in `data/documents.json`.

**Order of events (UTC, 2026-12-10).**

| time | event |
|---|---|
| 22:27:30 – 22:30:51 | smoke tests (below) |
| 22:31:18 | pre-registration written |
| 22:32:18 | first production run |
| 22:40:04 | pre-registered comparison |
| 22:42:33 | amendment A1 |

**Amendment A1 is post hoc.**

- It was written after the pre-registered comparison had been produced and read, and after the pre-registered `lam5` variant had been seen to agree with the release.
- It changes only the metric pieces: central `a5n80` (λ = 5), variants `a5n64`, `a5n96`, `a5K32`, `a3n80`.
- **Independent reviewer's justification, which uses no release value:** at λ = 8 the metric n-spread reaches 7.3e2 of the value scale (max over the 24 cells of n-spread / max|value|, ε⁻² … ε¹). At λ = 5 the spread is ≤ 1.3e-6, and λ = 3 and λ = 5 agree to ≤ 6.6e-6.
- The pre-registered verdicts stand and are shipped unchanged.

**Seven smoke tests preceded the pre-registration.** All used 32 points, K = 24, ρ = 0.07, λ = 8, at 500 GeV. The pre-registration disclosed five of them. None enters any compared value, and they are shipped separately in `data/smoke-tests.json.gz`.

| run | written (UTC) | disclosed in the pre-registration |
|---|---|---|
| D144_archived500_long_test32 | 22:27:30 | yes |
| D132_archived500_metric_test32 | 22:28:03 | **no** |
| D156_archived500_long_test32 | 22:28:15 | **no** |
| D144_archived500_longW_test32 | 22:30:50 | yes |
| D130_archived500_longW_test32 | 22:30:51 | yes |
| D132_archived500_longW_test32 | 22:30:51 | yes |
| D156_archived500_longW_test32 | 22:30:51 | yes |

## Independence statement (corrected)

The first version of the checker's own statement called the amplitude builder "own" and understated the shared kernel lines. The independent review measured the following.

- **Builder.** The checker's builder `src/amp_tl.py` is **adapted from the cross-line kernel producer's** `benchmarks/qqbar-crossline-dressed-boxes8/producer/src/amp.py` at commit a7c9433f.
  - It keeps the same functions (`born_bar`, `bprime`, `build`, `build_longW`).
  - 83 of its 255 lines match in sequence, and 32 of its 128 non-trivial lines appear verbatim.
  - **That cross-line producer is not the producer of 5623f7e.**
- **Kernel.** The kernel (`numer.py`, `secdec.py`) is byte-identical to the public cross-line files at a7c9433f.
  - It shares **22 non-trivial lines** (> 20 characters) with the 5623f7e code: 7 with `dirac.py`, 14 with `integ.py` and 1 with `longit.py`, and none with `compute.py`, `common.py` or `graphs.py`.
  - The shared lines include **the eps-circle Laurent extraction** and the table evaluator.
- **No 5623f7e file was imported or executed.** The checker's other source files share 15 non-trivial lines with 5623f7e, all generic: Gell-Mann matrices, metric dot product and imports.
- **Different method.** The longitudinal pieces come from a different method than the release's closed form.
  - The checker integrates numerically, by sector decomposition on the ε circle, its own Ward-reduced single pinched piece: gluon power 2+ε times the middle top propagator.
  - The release uses its closed 2F1 form ("route 2").
  - On D144 and D156 the checker's direct unreduced integrand agrees with its Ward-reduced one to 1.95e-11 relative.

The comparison therefore independently anchors the released longitudinal pieces. It shares with the release the ε-circle Laurent extraction code, not the longitudinal method.

## Files

| file | content |
|---|---|
| `data/laurent.json.gz` | 414 runs `G_event_part_tag`: settings (points, K, ρ, λ, m_t), Laurent coefficients ε⁻⁴ … ε¹ at raw μ² = 1 without colour, and the hash of the checker's run file |
| `data/smoke-tests.json.gz` | the 7 smoke tests, with times |
| `data/colour.json` | the checker's colour factors (floats, as used) |
| `data/comparison-preregistered.json.gz` | 2640 rows: event, chart, graph, part, component, order, Re/Im, mine, released, δ_mine, δ_released, ratio, verdict; summary with counts, ε⁻³ rule, internal check and negative controls |
| `data/comparison-a1-metric.json.gz` | 1320 metric rows under A1 (post hoc), summary, and the informativeness cells (rule: informative iff max δ_mine ≤ 1e-3 max |released| at ε⁻² … ε¹, raw μ² = 1) |
| `data/documents.json` | document hashes (original and shipped), redaction rule, timeline, A1 status and justification, smoke-test list |
| `documents/` | the pre-registration and amendment A1 |
| `provenance.json` | the subject release, public inputs, code pins of the kernel and the checker's own code, hashes of the private records, measured independence, hashes of every file here |
| `verify.py` | the offline verifier |

## What `verify.py` checks

1. **Hashes.** Every file here, the parent `results.json` (the one compared against) and the public kernel files.
2. **Parent release.** The parent release matches its own manifest and does not list this directory.
3. **Run settings.** The settings of all 414 runs and 7 smoke tests, and that the set of runs is complete.
4. **Colour factors.**
5. **Tables.** Recomputes all 2640 pre-registered rows and all 1320 A1 metric rows from the Laurent coefficients, the colour factors and `../results.json`, with the rule above: identical verdicts, values to 1e-12 relative, identical counts.
6. **ε⁻³ rule, internal direct-versus-Ward check, A1 informativeness cells.**
7. **The five negative controls**, pre-registered and under A1: each fails at all three events, with the shipped worst ratios.
8. **Labels, documents and timeline** (A1 post hoc, all seven smoke tests before the pre-registration), hygiene and this README.
9. **Four integrity controls.** A changed verdict, a Laurent coefficient changed by 1e-6, A1 not labelled post hoc, and an incomplete smoke-test list must each make a check fail.

## Review and pins

- **Independent review:** Claude Opus 5.5, independent account. Verdict: PASS-WITH-FIXES; the fixes are the disclosures above.
  - 0 of 5280 verdicts mismatched.
  - Longitudinal 1056/1056 PASS with or without A1.
- **Records.** The checker's record and the review record are pinned by sha256 in `provenance.json`.
- **Subject release:** 5623f7eb65b2cc6f6831d2fd8d0fbf67f125a48d, with `results.json` sha256 f606d96451f19fac324aa284cbffbcc7855ae5709ffbb8e9b9909747c497c827.
- **Not public.** The checker's own code and job lists are pinned by hash only.
