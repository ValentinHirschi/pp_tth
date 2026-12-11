# T1 direct chart, sector 253: seven single-graph Born interferences

**GAUGE-DEPENDENT SUBSET.** Every value here is one bare Feynman-gauge two-loop graph (not gauge invariant) at one
phase-space point (the archived 500 GeV event). Use these values as benchmarks of single graphs, never as an amplitude.

Seven graphs of the T1 planar penta-box family (arXiv:2312.08131) whose reduction needs the **direct** chart (sector
253 words not reachable from the bank chart of `benchmarks/t1-family-born-values`). Values eps^-4..eps^0, raw and
exp(2 gamma_E eps) measures, mu = m_t and mu^2 = 1 GeV^2, with uncertainties. Decision for all 7: **release with
label**, after an independent review (Claude Opus 5.5, fresh context, independent account).

| graph | stable id | cell | class | native route | print-rule entries |
|---|---|---|---|---|---|
| D0064 | `7768a00070f1bd77973c9e6c89ef0ee0` | gg-two_loop_born-0 | planar-two-loop-boxes |  | 0 |
| D0060 | `102c4abe6a383f6796c069a45c1c856c` | gg-two_loop_born-0 | planar-two-loop-boxes |  | 0 |
| D0556 | `22aa4a91f8426c213fff6193f78ec0c6` | gg-two_loop_born-0 | planar-two-loop-boxes |  | 6 |
| D0940 | `3ad7f165573015c917fa94c494825cbe` | gg-two_loop_born-1 | light-box-both-beams-top-line | D3766 | 0 |
| D0944 | `13e3111fc50ed2435aa3eb880c62bfc4` | gg-two_loop_born-1 | light-box-both-beams-top-line | D3770 | 0 |
| D443 | `05d23c4e5a0272c62c13dd8d79150b21` | qqbar-two_loop_born-0 | gauge-cross-line-planar |  | 6 |
| D151 | `de060e8d8613b34c7ebfb1c1140377f3` | qqbar-two_loop_born-0 | gauge-cross-line-planar |  | 0 |

**Always cite these graphs by stable id.** In particular, **this D0944 is not the released D0944**: the D0944 of
`benchmarks/t1-family-born-values` is the gg n_l^0 pentagon graph `1653c4133c2130415bceb71ad2a70800`
(gg-two_loop_born-0); the D0944 here is the gg n_l^1 light-quark box `13e3111fc50ed2435aa3eb880c62bfc4`
(gg-two_loop_born-1), native route D3770. D0940 here is native route D3766. Both names are the dashboard's display
names; the stable ids do not collide with any released T1 graph (the verifier scans all 108). Nothing of the
released D0944 is changed. D0940's stable id also appears in `benchmarks/gg-factorized-top-current`, only as the
historical extra id of an older box screen (no value of it is released there).

## Released values (raw, mu = m_t, GeV^-2; all series in `fixtures/graphs/*.json.gz`)

| graph | eps^-4 | eps^-3 | eps^-2 | eps^-1 | eps^0 |
|---|---|---|---|---|---|
| D0064 | 1.998810127506575966363322e-40 ± 8.97e-35 | 2.390494633824024313697878e-38 ± 4.61e-33 | 5.167801310673077495285670e-37 ± 9.18e-32 | 1.616518553866542239132028e-9 ± 1.04e-30 | 7.303219006743273156467662e-11 ± 8.37e-30 |
| D0060 | 2.719075772369882139767645e-40 ± 1.01e-34 | 2.319548674181408343211403e-38 ± 4.08e-33 | 2.942123461452363893167555e-37 ± 7.43e-32 | 1.616518553866542239132028e-9 ± 8.31e-31 | -2.012211444243083612844436e-10 ± 6.67e-30 |
| D0556 | 4.782304159950013404149037e-7 ± 6.06e-32 | -1.868306441344376840213816e-6 ± 1.11e-30 | -8.233623034770481994647054e-7 ± 2.88e-29 | 3.516721192617522949791381e-5 ± 3.95e-28 | -6.920285072713235236237086e-5 ± 3.68e-27 |
| D0940 | 3.276783494141776608100577e-40 ± 1.28e-34 | 4.272065475237269068629030e-38 ± 9.54e-33 | 1.313461023601225089600089e-36 ± 2.42e-31 | -1.618851689087062389780187e-9 ± 3.26e-30 | 5.513422122974243803521738e-8 ± 2.96e-29 |
| D0944 | 1.928184619376683571329096e-39 ± 7.63e-34 | 2.600194811388940050270868e-37 ± 5.79e-32 | 8.102577238458634674324448e-36 ± 1.49e-30 | -3.661313175412744941120003e-9 ± 2.01e-29 | 3.116058154773917174454896e-7 ± 1.85e-28 |
| D443 | -2.409859260555882140726639e-9 ± 5.18e-34 | 8.613164642449025179409095e-9 ± 1.21e-33 | -5.189477938355132098054586e-8 ± 2.82e-32 | 3.566465395859492215528516e-7 ± 3.96e-31 | -1.560299588999642995279760e-7 ± 3.99e-30 |
| D151 | -1.467296826323846524155979e-39 ± 4.20e-34 | 1.084436667250146963326988e-8 ± 5.39e-32 | 1.182374251896547496334116e-7 ± 1.43e-30 | -6.922956965337031296480468e-7 ± 1.91e-29 | -2.820024179699258596420702e-6 ± 1.71e-28 |

The values are the producer's 25-digit prints, unchanged. Uncertainties are the producer's (master bound + rounding
bound), except at the 12 entries of the release rule below.

## Release rule: print precision

The producer printed values and uncertainties to 25 significant digits. At some entries half a unit in the last printed
place of the value exceeds the producer's own quoted uncertainty u, so the print itself is coarser than u. The reviewer
found |reviewer - producer| > u (up to 3.66 u) at 8 entries, every one of them the rounding of the print, and recommended
adding half a unit of the last printed digit to u. **Rule:** wherever half a unit in the last printed place of the value
exceeds u, the released u is u + half a unit in the last printed place (exact decimal sum); values are never changed;
every other u is released unchanged. This is a documented release rule on the quoted uncertainty, like the F1 rule of
`benchmarks/t1-family-born-values`.

The rule is applied by its criterion, which selects **12 entries**: the reviewer's 8 (D443 eps^-4 in all 4 series,
D443 eps^-3 at mu^2 = 1 GeV^2 raw and exp, D0556 eps^-3 at mu^2 = 1 GeV^2 raw and exp) plus D0556 eps^-4 in all 4
series. At those 4 the print is equally coarser than u, but the reviewer's measured difference happened to stay below u.
The release instruction listed the 8; the steward applied the rule to all 12 that meet its criterion and records the
difference. The producer's 40-digit reprint of D0064 and D443 (pilot erratum E3) agrees with the rebuild here.

  - `D0556|mu=m_t|raw|-4`
  - `D0556|mu=m_t|exp|-4`
  - `D0556|mu^2=1GeV^2|raw|-4`
  - `D0556|mu^2=1GeV^2|raw|-3`
  - `D0556|mu^2=1GeV^2|exp|-4`
  - `D0556|mu^2=1GeV^2|exp|-3`
  - `D443|mu=m_t|raw|-4`
  - `D443|mu=m_t|exp|-4`
  - `D443|mu^2=1GeV^2|raw|-4`
  - `D443|mu^2=1GeV^2|raw|-3`
  - `D443|mu^2=1GeV^2|exp|-4`
  - `D443|mu^2=1GeV^2|exp|-3`

## Labels (the reviewer's release table, verbatim; steward label for the release rule)

- **D0064** (release-with-label):
  - bare Feynman-gauge single graph (not gauge invariant)
  - master rows 16, 17, 20, 23, 24, 34, 35, 36, 43, 44, 51, 52, 57, 59, 70, 71, 76, 77, 87, 102, 103, 104 not independently checked (producer two-route cross-check only)
- **D0060** (release-with-label):
  - bare Feynman-gauge single graph (not gauge invariant)
  - master rows 16, 17, 20, 23, 24, 34, 35, 36, 43, 44, 51, 52, 57, 59, 70, 71, 76, 77, 87, 102, 103, 104 not independently checked (producer two-route cross-check only)
- **D0556** (release-with-label):
  - bare Feynman-gauge single graph (not gauge invariant)
  - master rows 16, 17, 20, 23, 24, 34, 35, 36, 43, 44, 51, 52, 57, 59, 70, 71, 76, 77, 87, 102, 103, 104 not independently checked (producer two-route cross-check only)
  - printed 25 digits coarser than quoted u at eps^-4/eps^-3 (rounding, see failures_first)
  - A, N run as extension beyond the pre-registered sample (same rules)
  - *(steward)* release rule (print precision): at 6 entries the producer's 25-digit print is coarser than its quoted u; the released u there is u + half a unit in the last printed place; values unchanged
- **D0940** (release-with-label):
  - bare Feynman-gauge single graph (not gauge invariant)
  - master rows 16, 17, 20, 23, 24, 34, 35, 36, 43, 44, 51, 52, 57, 59, 70, 71, 76, 77, 87, 102, 103, 104 not independently checked (producer two-route cross-check only)
  - A, N run as extension beyond the pre-registered sample (same rules)
  - D0940/D0944 are native D3766/D3770 (gg n_l^1 light-quark box); D0944 here is not the released bank-chart D0944
- **D0944** (release-with-label):
  - bare Feynman-gauge single graph (not gauge invariant)
  - master rows 16, 17, 20, 23, 24, 34, 35, 36, 43, 44, 51, 52, 57, 59, 70, 71, 76, 77, 87, 102, 103, 104 not independently checked (producer two-route cross-check only)
  - A, N run as extension beyond the pre-registered sample (same rules)
  - D0940/D0944 are native D3766/D3770 (gg n_l^1 light-quark box); D0944 here is not the released bank-chart D0944
- **D443** (release-with-label):
  - bare Feynman-gauge single graph (not gauge invariant)
  - master rows 16, 17, 20, 23, 24, 34, 35, 36, 43, 44, 51, 52, 57, 59, 70, 71, 76, 77, 87, 102, 103, 104 not independently checked (producer two-route cross-check only)
  - printed 25 digits coarser than quoted u at eps^-4/eps^-3 (rounding, see failures_first)
  - numerator eps^1, eps^2 coefficients checked only as c0 - c1 + c2 (D = 6)
  - *(steward)* release rule (print precision): at 6 entries the producer's 25-digit print is coarser than its quoted u; the released u there is u + half a unit in the last printed place; values unchanged
- **D151** (release-with-label):
  - bare Feynman-gauge single graph (not gauge invariant)
  - master rows 16, 17, 20, 23, 24, 34, 35, 36, 43, 44, 51, 52, 57, 59, 70, 71, 76, 77, 87, 102, 103, 104 not independently checked (producer two-route cross-check only)

Package labels: bare Feynman-gauge single graphs at one phase-space point (archived 500 GeV); gauge-dependent subset; pipeline label (not a value label): the producer's K2 pipeline check passed only under post-hoc Amendments 1 and 2; sector-255 exact numerators open; graphs needing them are not in this release.

## Disclosures (carried unchanged)

- **Reviewer's own superseded failure.** The reviewer's first D = 6 numerator run (N3 v1) failed for every q qbar
  graph, these (D443, D151) and the released D446/D150 alike. Cause: a bug in the reviewer's evaluator, whose D = 6
  q qbar Born let the tree-level s-channel gluon carry the two extra-dimensional components. Fixed in v2
  (Born gluon index restricted to 4 dims; gg unaffected); after the fix all q qbar graphs pass. The fix was made after seeing the
  failure, identically for the producer's and the released graphs; the v1 outputs are kept by the reviewer
  (`records/review-record.json`, failures_first item 2).
- **K2 only under post-hoc amendments.** The producer's K2 pipeline check (7 V3 graphs, against values printed with
  17 significant digits) fails under the literal pre-registered 1e-20 rule for all 7 and passes only under the post-hoc
  Amendments 1 and 2 (zero rule; 1e-15). The reviewer judged it a pre-registration design error, not a value problem,
  and not load-bearing for these 7 values: a pipeline label, not a value label.
- **Pilot record errors.** The producer's scoping-pilot record used an undisclosed 1e-15 K2 tolerance and wrote
  "8 entries per graph" where it is 4. The reviewer recommended a separate erratum file; the producer wrote one, which
  ships unchanged in content (redacted) as `records/pilot-erratum-1.json` (E1 K2 tolerance, E2 entry count, E3 print
  precision with 40-digit reprints of D0064 and D443, E4-E6 cost and wording). Its E3 lists D443 only, because the pilot
  held only D0064 and D443; D0556's entries are covered by the release rule above.
- **Not independently checked.** 22 of the 31 direct-chart master rows (16, 17, 20, 23, 24, 34, 35, 36, 43, 44, 51,
  52, 57, 59, 70, 71, 76, 77, 87, 102, 103, 104) rest only on the producer's two-route cross-check (s0 via s1 against
  s4); the reviewer computed rows 1, 2, 3, 4, 7, 8, 11, 27, 29 independently. The numerator eps^1 and eps^2
  coefficients were tested only in the combination c0 - c1 + c2 (D = 6); for D443, the only graph with c2 != 0, c1 and
  c2 are not separated.
- **D0060 and D0064** have the same eps^-1 coefficient to all printed digits; the reviewer traced it to the identical
  leading-power numerator of the two ghost orientations of the same box (physics, not a copy error).
- **Scope.** Sector-255 exact numerators are open (that run was stopped), so the sector-255 graphs are not in this
  release; the producer's exact-numerator cost was far above plan (disclosed in the producer record).
- The A and N checks were run by the reviewer on all 7 graphs, beyond the pre-registered sample (same rules); see the
  label on D0556, D0940, D0944.

## How the verifier checks it

    python3 -B -I verify.py

Standard library only, about 20 s. It rebuilds every master coefficient C_r[o] (Gaussian rationals) from the shipped
exact numerators (P_w = coefficient / binary64(173.3)) and exact reduction rows, with the producer's assembly rule
(first table holding a word wins, symmetry rows folded onto their identified row, K = R den_r eps^-a_r, rows 64/65
unused), and requires exact equality with the shipped coefficients **and with the reviewer's own exact coefficients**
(from the reviewer's own reduction tables). It derives the direct chart from the public native kinematics
(`benchmarks/oracle/native_planar/events.json`, identity momentum permutation; the bank permutation reproduces the
public bank chart), evaluates the T1 roots there, contracts with the shipped direct-chart master rows at 100 digits and
recomputes every value and uncertainty, which agree with the producer's prints within half a unit in the last printed
place. Then: the release rule (released values = prints, released u = the rule's output, 12 entries), coverage of the
rebuild by every released interval (and the producer's own u fails exactly at the reviewer's 8), the reviewer's
independent values, the reviewer's 9 master rows, the producer's 40-digit reprint, labels and release table, stable ids
and the D0944 collision, hygiene and this README; then 15 negative controls, each of which must make a stated check
fail. `results.json` holds the record of a run and must regenerate identically.

## Files

- `fixtures/graphs/<G>.json.gz`: identity, exact numerators, exact master coefficients, root of each row, the
  producer's values, the released values, rule entries, labels.
- `fixtures/reduction-rows.json.gz`: the 972 words used (table, exact cells) and their 32 basis rows; nonzero sectors.
- `fixtures/masters-direct-rows.json`: the 31 direct-chart master rows used (weights 0..4, abs_error), route metadata.
- `fixtures/conventions.json`, `fixtures/release-table.json`, `fixtures/identity.json`, `fixtures/provenance.json`.
- `review/`: the reviewer's assembly (exact coefficients, values), master-row check, native-route check, extension check.
- `records/`: the producer record, the review record, the pilot record and its erratum (whole records, redacted).
- `MANIFEST.sha256`, `results.json`, `catalogue-entry.json`, `verify.py`.

Provenance: the producer record (sha256 `abbc2220…`), the review record (`68624ced…`), the pilot record (`388c33cf…`)
and its erratum are pinned in `fixtures/provenance.json` with every producer input (tables in order, numerator files,
master transport, basis). Redaction: private paths, worker-directory names and account labels are replaced as listed
there; nothing else in the records is changed.
