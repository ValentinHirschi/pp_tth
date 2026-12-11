# g g n_l⁰ one-loop products stage 3, batch B1 (38 graphs)

This package holds per-graph values of the **38 graphs** of batch B1: two-loop graphs of g g → t t̄ H (n_l⁰), each a product of two one-loop factors. Every B1 graph contains one of the four new **a3 = 0** collinear [gtg] triangle classes (T09–T12, leading pole ε⁻²).

The conventions, events and blocks are those of the stage-3 packages ([`../gg-nl0-one-loop-products-stage3-batchA-A2`](../gg-nl0-one-loop-products-stage3-batchA-A2/README.md), [`../gg-nl0-one-loop-products-stage3-batchA3v2`](../gg-nl0-one-loop-products-stage3-batchA3v2/README.md)):
- f_G in GeV⁻², 't Hooft–Veltman scheme, Feynman gauge with ghosts, g_s = |g_Htt| = 1;
- graph orders ε⁻⁴…ε¹;
- μ² = m_t² and 1 GeV², both polarisation references, raw and exp measures;
- the archived 500 GeV point uses m_t = 173.3 GeV, the 1 TeV point m_t = 175 GeV.

```bash
python3 -B -I benchmarks/gg-nl0-one-loop-products-stage3-batchB1/verify.py     # 22 checks, 7 negative controls, about a second
```

The verifier needs Python 3.8+ and nothing else. It reads this directory and one public file of the repository: the stage-2 events, pinned by sha256. Exit code 0 means:
- every check passed;
- every negative control failed as required;
- `results.json` was regenerated identically.

## Failures first

- **The pre-registered control C failed for 38/38 graphs at both events.** The producer pre-declared route P as the central route and route B-sub as the second route (`fixtures/producer/out5/protocol-B.json`).
  - Route P is not valid for the a3 = 0 triangles. There A(η) = a1 η + a3 (1 − η) vanishes at the η = 0 endpoint, the factor has an ε⁻² leading pole, and route P's Gauss–Legendre η panel does not apply.
  - Route P and B-sub differ by 0.1–1.0 of max|f_G|. The reviewer confirms this independently: route P is at least 19 G from the reviewer's value at some order in every graph-event (check `control_C`).
  - So the pre-registered build released nothing. Its values file is marked NOT RELEASED. It is not shipped; its route-P values and a_B are in `fixtures/producer/out5/cmp/B1.json`.
  - This package ships **route B-sub** under the label below. This is a post-data change of the central route, disclosed here, not hidden.
- **Producer's own error.** In its batch-B estimate the producer wrote that route P's kinematics check "accepts" the new triangles (a3 = 0 to 1e-15). That check does not test applicability. The coordinator's approval of route P for B1 relied on that statement.
- **The pre-registered control D1 failed structurally for 38/38 graphs.** **Library L** stops at factor order ε⁰, so it reaches graph orders ≤ ε⁻² only. That is why the label says "library L agrees at graph orders ε⁻⁴..ε⁻²".
- **The pre-declared sign control failed 76/76, against route P.** See *Sign* below.
- **Factor-level C fails for class T19- at the archived event** (≤ 3.1e-10 relative). Graph-level C is dominated by the route-P failure and cannot be judged separately.
- **The independent review FAILS under its pre-registered rule for 5 of 76 graph-events.** It passes 71/76. All failures are at graph order ε¹ at 1 TeV:
  - D2838: 1|helicity|raw Re, d/T 2.09 (|diff| = 1.2e-10 G); 1|helicity|exp Re, d/T 1.72 (|diff| = 1.4e-10 G)
  - D2949: 1|helicity_ref_top|raw Re, d/T 5.72 (|diff| = 2.4e-10 G); 1|helicity_ref_top|exp Re, d/T 3.88 (|diff| = 2.9e-10 G)
  - D2953: 1|helicity|raw Re, d/T 1.67 (|diff| = 1.3e-10 G); 1|helicity|exp Re, d/T 1.50 (|diff| = 1.5e-10 G)
  - D2967: 1|helicity|raw Re, d/T 1.84 (|diff| = 1.4e-10 G); 1|helicity|exp Re, d/T 1.53 (|diff| = 1.7e-10 G)
  - D2973: mt|helicity_ref_top|raw Re, d/T 1.33 (|diff| = 4.2e-08 G); mt|helicity_ref_top|exp Re, d/T 1.16 (|diff| = 1.0e-07 G); 1|helicity_ref_top|exp Re, d/T 1.00 (|diff| = 1.9e-10 G)

  Every producer route-B variant sits at the same distance from the reviewer's value. Under refinement, the reviewer's value moves by ≤ 5.8e-12 G. The difference is a route difference that neither side's spread covers, and it is **unresolved**. These 5 graphs are released **partial**: graph order ε¹ at 1 TeV is **withheld** in all 8 blocks. For D2973 this covers the two m_t blocks (`mt|helicity_ref_top|raw/exp`, about 4e-8 and 1e-7 G), exactly as the review table specifies.

## Release table (the review's, binding)

| Status | Graphs | Dashboard |
| --- | --- | --- |
| release with label | 33 | `complete-with-label` |
| release with label (partial) | 5: D2838, D2949, D2953, D2967, D2973 | `partial-with-label` |
| release | 0 | |
| withhold | 0 | |

Labels on all 38 graphs:
1. "single producer route (B-sub) at graph orders ε⁻¹..ε¹; library L agrees at graph orders ε⁻⁴..ε⁻²; independent reviewer value at every order"
2. "ε¹ uncertainty floor: at graph order ε¹, u = max(a_B, |B-sub − reviewer value|), applied mechanically from the review's per-graph u_eps1_floor_over_G"

The 5 partial graphs also carry:
3. "ε¹ at 1 TeV withheld: route disagreement"

Columns of the table below:
- Factors: the review's coverage table.
- Floor: the review's `u_eps1_floor_over_G` (archived / 1 TeV).
- Max d/T: the reviewer's pre-registered comparison (T = max(3 a_B, 3 e_mine, 10⁻¹² G)), archived / 1 TeV.

| Graph | Stable id | Factors | Status | ε¹ floor / G (arch. / 1 TeV) | Max d/T, pre-registered (arch. / 1 TeV) | Withheld | Dashboard |
| --- | --- | --- | --- | --- | --- | --- | --- |
| D1335 | `fce05f8a9541c88785a4dd90914cd064` | T09 × T12 | release with label | 6.0e-07 / 1.7e-07 | 0.339 / 0.487 | — | complete-with-label |
| D1347 | `f2eb02b6bfa0782587feb25750655f0e` | T10 × T11 | release with label | 1.5e-06 / 4.0e-06 | 0.238 / 0.628 | — | complete-with-label |
| D1375 | `fa7f51cf1f065b63ed2d6e0684fecc1c` | T10 × T21 | release with label | 5.9e-06 / 1.2e-07 | 0.003 / 0.389 | — | complete-with-label |
| D1382 | `b9e36ec8926a74339abfa976d383ef4c` | T12 × T19 | release with label | 8.3e-09 / 2.5e-06 | 0.140 / 0.007 | — | complete-with-label |
| D1406 | `40fc641d2d186fa7839479834418f9e8` | T09 × T22 | release with label | 1.5e-08 / 5.7e-08 | 0.005 / 0.021 | — | complete-with-label |
| D1407 | `85d7198a29bd66f399898ce43b9cf358` | T11 × T20 | release with label | 3.0e-08 / 3.1e-07 | 0.463 / 0.122 | — | complete-with-label |
| D2838 | `8a9bc4857be7a5506f4da6e019fe820d` | T10 × T15 | release with label (**partial**) | 1.2e-08 / 1.1e-07 | 0.176 / 2.092 **fail** | ε¹ at 1 TeV (all 8 blocks) | partial-with-label |
| D2848 | `c6788706d6849f52ce4711058744c50b` | T03 × T10 | release with label | 1.6e-08 / 1.5e-07 | 0.158 / 0.273 | — | complete-with-label |
| D2871 | `5b469f85b62a04ce6c6facbfa4bd84ef` | T04 × T09 | release with label | 2.4e-08 / 2.1e-08 | 0.146 / 0.189 | — | complete-with-label |
| D2879 | `c3b54cb09b409baeba0fec288af6e0af` | T09 × T16 | release with label | 1.6e-08 / 1.3e-09 | 0.171 / 0.062 | — | complete-with-label |
| D2949 | `51a73e41272f7f58f8c2968f74a4fa69` | T05 × T10 | release with label (**partial**) | 2.3e-08 / 3.0e-07 | 0.194 / 5.717 **fail** | ε¹ at 1 TeV (all 8 blocks) | partial-with-label |
| D2953 | `e28f8ff22e02b564745bc3b27a2c0c15` | T08 × T10 | release with label (**partial**) | 2.2e-08 / 7.0e-07 | 0.194 / 1.665 **fail** | ε¹ at 1 TeV (all 8 blocks) | partial-with-label |
| D2967 | `a1f72e12f39fa6dc2c0c54e0214e1305` | T10 × T17 | release with label (**partial**) | 2.3e-08 / 3.5e-07 | 0.177 / 1.839 **fail** | ε¹ at 1 TeV (all 8 blocks) | partial-with-label |
| D2969 | `6660661be72f2e1870e5920d98679bf9` | T05 × T10 | release with label | 1.8e-08 / 3.5e-07 | 0.205 / 0.697 | — | complete-with-label |
| D2973 | `4d0656b3322d3e148b653f10286f05e1` | T01 × T10 | release with label (**partial**) | 2.7e-08 / 1.0e-07 | 0.137 / 1.331 **fail** | ε¹ at 1 TeV (all 8 blocks) | partial-with-label |
| D2987 | `71a7cdd8becbefeefdcfcdb37ea666c3` | T10 × T25 | release with label | 3.9e-09 / 1.1e-07 | 0.003 / 0.390 | — | complete-with-label |
| D3004 | `46389c082f0ce6aaca7b5bd01a15fe87` | T06 × T09 | release with label | 2.5e-08 / 9.6e-09 | 0.166 / 0.137 | — | complete-with-label |
| D3021 | `4a2a9d9b9fabc11a9d0d9b14c9e9a577` | T07 × T09 | release with label | 2.9e-08 / 1.6e-08 | 0.166 / 0.151 | — | complete-with-label |
| D3026 | `1aaa40f90e3affe24c44146b249dbd7b` | T09 × T18 | release with label | 3.0e-08 / 1.3e-09 | 0.169 / 0.071 | — | complete-with-label |
| D3044 | `d896b0cf902b6dc8f6d157972b70fa21` | T06 × T09 | release with label | 3.3e-08 / 3.1e-08 | 0.171 / 0.681 | — | complete-with-label |
| D3060 | `482c1016ef2074463c895b77903e80f3` | T02 × T09 | release with label | 4.5e-08 / 2.3e-08 | 0.181 / 0.178 | — | complete-with-label |
| D3065 | `302e378909b23bfe2f9b5cbaa53e3da7` | T09 × T26 | release with label | 1.5e-08 / 7.6e-09 | 0.063 / 0.529 | — | complete-with-label |
| D3102 | `6517f402dbb11eaa448f45dbec4d0167` | T12 × T13 | release with label | 6.3e-09 / 6.7e-09 | 0.150 / 0.255 | — | complete-with-label |
| D3112 | `e7ac5b8dcc882e84fd0d05b76488cc3d` | T03 × T12 | release with label | 3.3e-09 / 2.5e-08 | 0.164 / 0.144 | — | complete-with-label |
| D3135 | `4db923e1dbed1d103900d153d6acef89` | T04 × T11 | release with label | 6.2e-08 / 8.3e-09 | 0.642 / 0.165 | — | complete-with-label |
| D3143 | `476c7a4f183bdfa0eb6981711891f6c9` | T11 × T14 | release with label | 3.2e-08 / 3.6e-08 | 0.633 / 0.136 | — | complete-with-label |
| D3213 | `b0bc662f42d7c2722f471ed1d7c63e33` | T07 × T12 | release with label | 1.2e-08 / 4.1e-08 | 0.155 / 0.374 | — | complete-with-label |
| D3217 | `cf2c146700921476dcee4283456ffcbf` | T06 × T12 | release with label | 1.6e-08 / 1.5e-08 | 0.147 / 0.214 | — | complete-with-label |
| D3231 | `6da0bb8dd7d584de3efda6f29d784d7f` | T12 × T18 | release with label | 1.3e-08 / 1.1e-08 | 0.154 / 0.320 | — | complete-with-label |
| D3233 | `d8bd2bb35fee063abe84d8fcaee7c8bb` | T07 × T12 | release with label | 1.8e-08 / 3.7e-08 | 0.154 / 0.419 | — | complete-with-label |
| D3237 | `d99764a21f4f753e76f6151c54180c93` | T01 × T12 | release with label | 6.5e-09 / 2.3e-08 | 0.158 / 0.156 | — | complete-with-label |
| D3251 | `b88983c1169e4118ecbb5a202da94e75` | T12 × T23 | release with label | 1.9e-09 / 8.7e-09 | 0.162 / 0.007 | — | complete-with-label |
| D3268 | `1d1a41eb2853b6d46fb313d1fbdaac09` | T08 × T11 | release with label | 4.8e-08 / 3.6e-07 | 0.581 / 0.213 | — | complete-with-label |
| D3285 | `640b2bc69354c0049d7e4e716eee9e01` | T05 × T11 | release with label | 5.3e-08 / 6.2e-08 | 0.631 / 0.128 | — | complete-with-label |
| D3290 | `3faa2321ec1e25fc5bb60f0a2c412425` | T11 × T17 | release with label | 5.7e-08 / 6.3e-08 | 0.646 / 0.130 | — | complete-with-label |
| D3308 | `e0697e49899bee2291d6e6f53a93c93b` | T08 × T11 | release with label | 6.4e-08 / 1.7e-07 | 0.640 / 0.166 | — | complete-with-label |
| D3324 | `2f0cd96ad5c821489069b62fc08a6225` | T02 × T11 | release with label | 8.4e-08 / 1.4e-07 | 0.642 / 0.183 | — | complete-with-label |
| D3329 | `1431ebf0899f5ea0cbddc61172d141d9` | T11 × T24 | release with label | 2.5e-08 / 6.3e-09 | 0.683 / 0.142 | — | complete-with-label |

## Values and uncertainty

- **Central value:** the producer's route B-sub, `fixtures/producer/out5/graphs/B-<event>-sub.json` (byte-exact). `fixtures/release-values.json` carries the same numbers per graph, event and block (8 blocks × 6 orders), with value, u, a_B and G = max|B-sub| of the block. The verifier checks every released value against the B-sub file.
- **u at graph orders ε⁻⁴..ε⁰:** u = **a_B** = |B − subN45| + |B − sublam03| per value (complex modulus). This is the spread of the producer's route-B variants and the producer's B-policy uncertainty (protocol amendment 2: "u = a_B"). The verifier recomputes a_B from the shipped variant files and matches the producer's `cmp/B1.json` a_B to 4e-16.
- **ε¹ uncertainty floor:** at graph order ε¹, u = max(a_B, u_eps1_floor_over_G × G), with the review's per-graph, per-event floor.
  - The floor is the largest |B-sub − reviewer| / G over the graph-event's 8 blocks and both components. The verifier recomputes it from the reviewer's values to 2e-16.
  - It is applied **mechanically** from the review record. This is **the only change** to the producer's uncertainties.
  - It raises u in 365 of the 568 released ε¹ block entries.
- **Withheld:** value and u are `null` at ε¹, 1 TeV, all 8 blocks, for the 5 partial graphs (40 entries). Nothing else is withheld.
- **Agreement with the reviewer:** with the released u, every released component agrees with the reviewer's value within T = max(3u, 3 e_mine, 10⁻¹² G). The worst entry is 0.63 T.

The reviewer's comparison by graph order (all 38 graphs, both events, before the floor and the withholding):

| Graph order | max \|B-sub − reviewer\| / G | max d/T | max T / G | failing entries |
| --- | --- | --- | --- | --- |
| ε^-4 | 1.6e-15 | 0.00158 | 1.0e-12 | 0 |
| ε^-3 | 1.8e-09 | 0.011 | 6.2e-07 | 0 |
| ε^-2 | 1.7e-08 | 0.339 | 5.9e-06 | 0 |
| ε^-1 | 1.2e-07 | 0.181 | 4.0e-05 | 0 |
| ε^0 | 8.7e-07 | 0.628 | 2.9e-04 | 0 |
| ε^1 | 5.9e-06 | 5.72 | 2.0e-03 | 11 |

## Independent review

The reviewer is **Claude Opus 5.5 (independent account)**. It was **not a fresh context**: the same session wrote the stage-3 A/A2/A3 review, the [gtg] sign audit and the factor-coverage record.
- **Engine:** its own stage-3 engine, plus a new analytic module for the a3 = 0 triangles (exact tensor moments, Laurent coefficients by a Cauchy circle).
- **Values:** its own values for **all 38 graphs at every order and both events**, shipped byte-exact in `fixtures/independent-values/<event>/<graph>.json`. The verifier checks every entry against the `mine` column of the review's hashed comparison files.
- **Independence:** none of the producer's code was imported or run. Of the producer's work it read only value files, the key table and the subject record.

The review was pre-registered (04:44:20Z). The registered text is in `fixtures/review/prereg/PREREG.redacted.md` (redacted copy). Its **post-comparison** log consists of three dated addenda and the append-only hash chain `fixtures/review/prereg/PREREG.sha256`:
- **Addendum 1** (04:47Z, before the rerun): the first comparison (`evidence/cmp-b1.json`) failed at ε¹ for 20/20 graph-events. The cause was on the reviewer's side: its factors stopped at ε², but a graph with an ε⁻² factor needs its partner at ε³. The reviewer reran the 10 sample graphs at factor orders ε⁻²..ε³ (`evidence/cmp-b1-o3.json`; 19/20 pass). Rule, grids and tolerance were unchanged.
- **Addendum 2** (before running it): a refinement diagnostic on D2838 (`evidence/diag-d2838.json`, `evidence/graph3x/`). The reviewer's value is stable to ≤ 5.8e-12 G, so the D2838 failure is not located on its side.
- **Addendum 3** (before any S2 value existed): the reviewer found a coverage gap in its own earlier values (no independent regular factor at ε³). It computed all 28 remaining graphs, S2 (`evidence/cmp-b1-o3-s2.json`; 52/56 pass).

The verifier reproduces the result:
- **71/76** graph-events pass;
- the 5 failures are the partial graphs at 1 TeV;
- the failing entries and their d/T are exactly those of the review.

The review's findings:
- **F1:** the 5 failures above.
- **F2:** a_B understates the route difference at ε¹, hence the floor.
- **F3:** the reviewer's own truncation error, corrected (addendum 1).
- **F4:** a coverage gap, closed by S2.
- **F5:** the library finding below.
- **F6:** weak passes where a_B is large (D1375 archived, D1382 1 TeV).
- **F7:** a correction to its coverage record (T05 is covered).
- **F8:** sign.

The reviewer's protocol, finding and verdict texts are in `fixtures/records/independent_review.json`.

## Sign

- **The pre-declared sign control failed.** SC-L and SC-O failed 76/76, because they compared against route P (`fixtures/producer/out5/cmp/sign-control-B1.json`), which is invalid here. It stays failed as declared.
- **The post-data diagnostic against B-sub passes:** SC-O max rel 0.0; SC-L <= 1.9e-11 (archived), <= 3.2e-10 (1TeV), all 38 graphs. It is labelled a post-data diagnostic, not the pre-declared comparison.
- **The reviewer's leading-order ratio** (reviewer / B-sub) is **+1** in every block of all 38 graphs at both events (|Im| ≤ 3.9e-8). The verifier recomputes the sign for all 608 blocks.

## Library finding (oneloopmaster)

oneloopmaster returns a **wrong C0 without poles** when an on-shell leg is passed as an invariant that is not exactly m², for example **1.0000000000000002** (rounding of computed kinematics). It then treats the leg as off-shell and returns a finite C0, with no ε⁻²/ε⁻¹ poles. Snapping the invariant to **exactly 1** fixes it: the result agrees with the reviewer's scalar C0 to ≤ 9e-16 at ε⁻²..ε⁰ for all 8 B1 triangles.

The evidence is `fixtures/review/evidence/olm-req-coll0*.json`, `olm-res-coll0*.json` and `scal-coll0-cmp*.json`. The verifier checks that the 5 unsnapped requests return no ε⁻² pole and that their snapped versions do. Anyone calling the library with computed on-shell kinematics must snap them.

## Library L

At graph orders ε⁻⁴..ε⁻², library L agrees:
- with B-sub to ≤ 1.8e-8 G (worst: D1375 at archived, through its T21 partner);
- with the reviewer to ≤ 2.6e-12 G.

At ε⁻¹ it does not (up to 0.34 G), because its factors stop at ε⁰.

## Provenance and redaction

- **Producer record.** All 1088 files cited by the producer's B1 record (sha256 107ec8d8…) still have their cited sha256.
  - 16 of them ship byte-exact (gzip where large) in `fixtures/producer/out5/`: the B-sub variants, L, own and own-legswap graph files, `cmp/B1.json`, the sign control, the key table and the pre-declaration. The verifier checks each against the record's citation.
  - `notes-B1.json` ships as a redacted extract.
  - `protocol-B-amendment2.json` (the B-policy "u = a_B" and the B1 label policy) is **not cited by the record**. It ships as a redacted extract naming its current sha256 (43334148c98f3f18…).
- **Review record.** Every file the review record hashes still has that sha256 (review record sha256 f5313143…).
  - The data and evidence files ship byte-exact.
  - `PREREG.md` ships as a redacted copy.
  - Review scripts that contain private paths or account labels are kept privately by the release steward and listed in `fixtures/provenance.json`.
  - The cost log ships redacted.
- **Redaction.** `fixtures/records/` holds the producer's record and the review as public extracts: the whole record, every string passed through a fixed **redaction** rule, with the full record's sha256. The rule maps private paths and worker directories to placeholders and account labels to roles ("the producer", "the reviewer"). It is stated in each extract.

## Files

| File | Content |
| --- | --- |
| `fixtures/release-values.json` | released values: per graph, event, block: value, u, a_B, G (ε¹ at 1 TeV null for the 5 partial graphs) |
| `fixtures/release-table.json` | 38 graphs: stable id, status, labels, withheld entries, ε¹ floor, the reviewer's decision and label verbatim, dashboard status |
| `fixtures/producer/out5/` | the producer's cited files, byte-exact (graphs, cmp, sign control, key table, pre-declaration), and two redacted extracts |
| `fixtures/independent-values/<event>/<graph>.json` | the reviewer's values of all 38 graphs at both events, byte-exact |
| `fixtures/review/` | the review's pre-registration (redacted), hash chain, samples, comparison files, D2838 diagnostic, library evidence, clean engine sources, cost log (redacted) |
| `fixtures/records/*.json` | public extracts of the producer's B1 record and the review |
| `fixtures/provenance.json` | record pins, the producer record's cited files, shipped and private files, sha256 of every fixture |
| `verify.py`, `results.json` | standard-library verifier and its regenerated output |
| `MANIFEST.sha256` | sha256 of every package file except `results.json` |

## Checks and negative controls

The checks are listed in `verify.py`'s docstring. The negative controls are:
- a corrupted value;
- the **sign of one graph flipped** (independent_values must fail for that graph only);
- **one withheld ε¹ 1 TeV entry shipped** (withheld and independent_values must fail);
- **the floor dropped on one graph-event** (u_rule must fail on its 8 ε¹ entries);
- the wrong m_t at 1 TeV;
- one byte of a producer file changed;
- one reviewer value changed.

Each must fail for its stated reason, and `results.json` records how.
