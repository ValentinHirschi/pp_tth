# Front F wave 3: 4 Mc49b92b1ca two-loop graphs (zero overlap, eps^-1 shared UV pole disclosed)

Bare single-graph full SU(3) Born interferences of **4** two-loop n_l^0 gg graphs of the integral family **Mc49b92b1ca** (5 lines; D5437 in chart FamId, D5557 in FamBeam, D5676 in FamHeavy, D5677 in FamBeamHeavy; cell `gg-two_loop_born-0`) at the archived 500 GeV event, orders eps^-8..eps^+1 in 4 charts (raw and exp measure x mu = m_t and mu^2 = 1 GeV^2; eps^-8..eps^-5 are exact zeros, eps^-4..eps^-2 numerical zeros, the genuine poles start at eps^-1). Produced HEPKit-only (RustRed, compact bank4 RustFlow with exact Symanzik master reuse, hkc with licensed Symbolica) by **Gemini 4 Neon**, independently certified (fresh context, cross-model) by **Claude Opus 5.5**: **4/4 release_zero_overlap, 0 release_shared_pole_allowlist, 0 withhold**. These are the first public graphs of Mc49b92b1ca. Public two-loop count **2,818 -> 2,822 / 4,482 (63.0%)**; gg **1,863 -> 1,867 / 3,313**; qqbar 425 / 639 and n_l^1 530 / 530 unchanged; open **1,664 -> 1,660**.

## failed_or_unmet_first

Release steward (Claude Opus 5.5):

- eps^-1 shared UV pole (disclosed, not allow-listed): at base revision 1118e6e8 the repository-wide re-scan (6,343 tracked files, 2,637,558,797 bytes decoded, 0 read errors) finds 0 matches at 16 or more significant digits, 0 eps^0 / eps^+1 matches at 12 or more digits, 0 intra-batch collisions, and 688 token-level matches at 12-15 digits (max 15.34 digits), all on the leading eps^-1 Re or Im entry of the 4 graphs and all in the 6 tracked files of the 4 completed n_l = 1 light-quark-bubble partners D1073, D1085, D1096 and D1097 (gg-two_loop_born-1). The heavy-top-loop bubble and the light-quark-loop bubble share the identical one-loop UV 1/eps pole and differ completely at eps^0 and eps^+1. The release allow-list stays empty and binding; the certified eps_m1_shared_uv_pole_disclosure block is carried verbatim.
- The independent certification scanned 1f7ef009; the base revision 1118e6e8 adds only the dashboard recount, and the release-time re-scan reproduces the certified outcome exactly (168 / 184 / 168 / 168 token matches for D5437 / D5557 / D5676 / D5677, max 15.34 / 14.92 / 15.14 / 15.15 digits).
- Outward u_abs: all 160 chart x order entries (4 graphs x 4 charts x eps^-8..+1) carry the certified three-significant-digit outward u_abs (0 / 160 shortfalls against the exact propagated bound, i.e. the hkc 6-digit print plus half a unit in its 6th digit).
- Analytic closed-form coverage is partial: 16 consumed one-loop-product masters are checked analytically (worst 1.934e-48); 4 tadpole x bubble masters with the bubble above threshold are not checked analytically and rest on the exact (U, F) identity to the clean Front D wave 3 bank.
- The s00001111 sector (2 masters per chart) is not cross-chart invariant (the four charts route external momenta differently) and no cross-chart reuse is made; it was computed locally chart by chart, with exact compact-sector invariance verified per chart.
- Precision: worst published relative uncertainty at eps^0 over the four charts is 9.7732e-06 (D5557); 0 graphs exceed 1e-4, none exceed the 1e-3 release cut. Relative uncertainties here use the published three-digit u_abs and are therefore slightly above the certification's 6-digit figures.
- Dashboard not updated by this commit (by design): 4 pending moves for the dashboard steward; public two-loop 2,818 -> 2,822 / 4,482 (63.0%), gg-two_loop_born-0 1,863 -> 1,867 / 3,313, open 1,664 -> 1,660.

Independent cross-model certification, Claude Opus 5.5, failed_or_unmet_first restated for the public record:

- Ruling requested on the eps^-1 near-matches: under the 16-digit rule all 4 graphs are release_zero_overlap (0 matches at 16 or more digits, 0 finite matches at 12 or more digits). Each graph's leading eps^-1 pole is the same physical UV pole as one completed n_l = 1 light-quark-bubble graph in gg-two_loop_born-1 (D5437/D1073, D5557/D1085, D5676/D1096, D5677/D1097), 12.3-15.3 matching digits in 6 tracked files, the difference far inside this graph's u_abs. The release allow-list stays empty and the eps_m1_shared_uv_pole_disclosure block plus a standing disclosure label are added. (Coordinator ruling: all 4 released, disclosure carried verbatim.)
- s00001111 cross-chart (U, F) invariance does not hold and is not used: the two s00001111 masters per chart are distinct integrals; verified per chart is exact compact-sector invariance (bank master (U, F) equal to the locally computed sector, coefficients identical, 8/8 masters).
- Analytic closed-form coverage is partial: 16 consumed one-loop-product masters checked (worst 1.934e-48 <= 4e-48); 4 tadpole x bubble masters with the bubble above threshold (p^2 = 3.27-3.49 m_t^2) are not checked analytically and pass the exact (U, F) identity to the clean Front D wave 3 bank.
- The certification CPU ledger is conservative (double counted pool workers and three early stopped attempts).
- The repository advanced during the certification (d7231472 -> 1f7ef009, benchmark-only); the full scan and partner resolution were rerun at 1f7ef009 with the same outcome.
- Producer reporting notes (no effect on values): the producer scanned 5c702480 and reported 29 eps^-1 entries; the certification re-scan finds 688 token-level 12-digit matches = 18 distinct (graph, file) entries, all eps^-1, all resolving to the 4 partners. The producer's eps^-1 range 3.0e-5 - 3.5e-5 is the max u_rel over eps^-4..0; eps^0 u_rel is 7.9e-8 - 9.8e-6.

Producer (Gemini 4 Neon), failed_or_unmet_first restated for the public record:

- The producing run contracted 4 new four-chart graphs of Mc49b92b1ca (this release). The families M196db5ca9a (0 / 8) and M4034fbaabc (0 / 8) were not closed within the per-sector CPU caps (a slow single-master sector, and an endpoint-divergence error in one sector) and are not part of this release.
- Seven further families gained compact-bank4 sectors but no newly contracted graph; not part of this release.
- At production time (5c702480) the 4 graphs matched tracked literals only as eps^-1 pole matches (pole-match-only class); 0 strictly zero-overlap graphs in the producer's own classification.
- Pre-built bank4, hkc_v2 and RustRed binaries link licensed Symbolica (which depends on rug); 0 standalone rug or mpmath calls, 0 Cargo builds.

## Credits and authorization

- Producer: **Gemini 4 Neon** (Front F wave 3 HEPKit producer: RustRed reductions, compact bank4 RustFlow master banks with exact Symanzik (U, F) reuse, hkc contraction with licensed Symbolica)
- Independent cross-model certification: **Claude Opus 5.5** (independent fresh-context certification at 1f7ef009: 4 release_zero_overlap, 0 release_shared_pole_allowlist, 0 withhold; eps^-1 shared UV pole disclosed for all 4)
- Release packaging and the release-time audits (certified outward u_abs over eps^-8..+1, chart transport, repository-wide overlap re-scan at 1118e6e8, self-contained verifier and negative controls): **Claude Opus 5.5**.
- AUTHORIZED for public benchmark release by the independent cross-model certification of Claude Opus 5.5 (4 Mc49b92b1ca Front F graphs: 4 release_zero_overlap, 0 withhold) and the coordinator ruling on the eps^-1 near-matches (all 4 released, 0 withheld, shared UV pole disclosed verbatim), with all six required standing labels carried.

## Standing labels (required on every graph, verbatim)

1. Bare, gauge-dependent single-graph Born interference at archived500 only. No channel totals or counterterms.
2. One numerator exporter. Stored fresh primes 900 and 901 share the reduction checkpoint. No independent IBP reduction.
3. Single RustFlow engine. Fits A and B do not provide independent solver validation. Master reuse relies on exact Symanzik identities; the s00001111 sector (2 masters per chart) was computed locally under compact bank4 mass_mode=branch, chart by chart.
4. Keep three-significant-digit outward u_abs and zero flags in all four charts, eps^-8 through +1, taken from u_abs_outward_3sig_eps_m8_p1 in this manifest. Master reads restricted to -4 through +3. Digits beyond u_abs are informational.
5. Retain the 12-key disagreement label: the double tadpole (disputed key 565bffb6683966ed), disputed keys b20c35d5d6254d38 and 202e4fd8a43ec85c, and extra keys 573e6e1f43dc55fb, e2ab7235b69ad90b, 1f36cf9559f02351, 760650b4b8e33bef are consumed from the clean Front D wave 3 bank; analytic agreement <= 1.934e-48 where checked and the expanded rounding floor leaves every bound unchanged.
6. Keep distinct stable IDs for opposite loop orientations. Disclose the shared real leading eps^-1 UV pole of each graph with its n_l = 1 light-quark-bubble partner (D5437/D1073, D5557/D1085, D5676/D1096, D5677/D1097; 12.3-15.3 matching digits, 0 matches at >= 16 digits). Never share finite values.

## eps^-1 shared UV pole disclosure (D5437/D1073, D5557/D1085, D5676/D1096, D5677/D1097)

Each graph's leading genuine pole is a real-and-imaginary eps^-1 single pole. It coincides physically with the eps^-1 pole of one completed n_l = 1 light-quark-bubble graph in `gg-two_loop_born-1`: the heavy-top-loop bubble and the light-quark-loop bubble share the identical one-loop UV 1/eps pole, while eps^0 and eps^+1 differ completely. Under the 16-digit overlap rule every graph is `release_zero_overlap` (0 matches at 16 or more significant digits, 0 finite eps^0 / eps^+1 matches even at 12 digits). The near-matches (12.3-15.3 digits, relative difference about 1e-15, far inside this package's u_abs) are therefore disclosed, not allow-listed: `release_allow_list` is empty and binding, and the certifier's `eps_m1_shared_uv_pole_disclosure` block is carried verbatim in `results.json` and `manifest.json`. Never deduplicate: the graphs keep their own stable IDs and their finite parts are independent.

| graph | partner (n_l = 1, gg-two_loop_born-1) | partner stable ID | max agreement digits | sign | files with matches |
|---|---|---|---|---|---|
| D5437 | D1073 | `cd5bc822f38ff743f8b3fce0ff2a6b98` | 15.34 | same | 4 |
| D5557 | D1085 | `cf08ff13cce793210e99daca66f29646` | 14.92 | same | 6 |
| D5676 | D1096 | `80fe9a8fa0025f875092517a77675ff0` | 15.14 | same | 4 |
| D5677 | D1097 | `df37f7a0e888271748f1a8221062d8c8` | 15.15 | same | 4 |

- **D5437/D1073** (`71fc94c4cc060c4f8520c2cc4b3023f4` / `cd5bc822f38ff743f8b3fce0ff2a6b98`): eps^-1 Re and Im, all four charts, 15.34 matching digits at most (0 at 16 or more), same sign; relative difference 1.866e-15 against the partner's precision value, 1.089e-8 x combined u_abs in exp|mu=mt (consistent within u). Files: `benchmarks/bubble-wp3-d0431-d0432-long-total/fixtures/inputs/bub54-values.json.gz`, `benchmarks/gg-light-bubble-three-point26/fixtures/values.json.gz`, `benchmarks/gg-nl1-443-finite-remainder/results.json`, `benchmarks/gg-threepoint26-wp5-next7-precision-upgrade/results.json`.
- **D5557/D1085** (`2b708537cd5dae9133ccd09d883a1a7a` / `cf08ff13cce793210e99daca66f29646`): eps^-1 Re and Im, all four charts, 14.92 matching digits at most (0 at 16 or more), same sign; relative difference 2.610e-15 against the partner's precision value, 1.782e-8 x combined u_abs in exp|mu=mt (consistent within u). Files: `benchmarks/bubble-wp3-d0431-d0432-long-total/fixtures/inputs/bub54-values.json.gz`, `benchmarks/gg-light-bubble-three-point26/fixtures/review-predictions-frozen.json`, `benchmarks/gg-light-bubble-three-point26/fixtures/values.json.gz`, `benchmarks/gg-light-bubble-three-point26/review/independent-review.json`, `benchmarks/gg-nl1-443-finite-remainder/results.json`, `benchmarks/gg-threepoint26-wp5-next7-precision-upgrade/results.json`.
- **D5676/D1096** (`2128d4cef2a46101babfef71d02d5d62` / `80fe9a8fa0025f875092517a77675ff0`): eps^-1 Re and Im, all four charts, 15.14 matching digits at most (0 at 16 or more), same sign; relative difference 8.256e-16 against the partner's precision value, 5.340e-9 x combined u_abs in exp|mu=mt (consistent within u). Files: `benchmarks/bubble-wp3-d0431-d0432-long-total/fixtures/inputs/bub54-values.json.gz`, `benchmarks/gg-light-bubble-three-point26/fixtures/values.json.gz`, `benchmarks/gg-nl1-443-finite-remainder/results.json`, `benchmarks/gg-threepoint26-wp5-next7-precision-upgrade/results.json`.
- **D5677/D1097** (`a4b63930e323fb95af04b42971567a92` / `df37f7a0e888271748f1a8221062d8c8`): eps^-1 Re and Im, all four charts, 15.15 matching digits at most (0 at 16 or more), same sign; relative difference 1.209e-15 against the partner's precision value, 8.917e-9 x combined u_abs in exp|mu=mt (consistent within u). Files: `benchmarks/bubble-wp3-d0431-d0432-long-total/fixtures/inputs/bub54-values.json.gz`, `benchmarks/gg-light-bubble-three-point26/fixtures/values.json.gz`, `benchmarks/gg-nl1-443-finite-remainder/results.json`, `benchmarks/gg-threepoint26-wp5-next7-precision-upgrade/results.json`.

## Disclosures

- **12-key disagreement label.** Retain the 12-key disagreement label: the double tadpole (disputed key 565bffb6683966ed), disputed keys b20c35d5d6254d38 and 202e4fd8a43ec85c, and extra keys 573e6e1f43dc55fb, e2ab7235b69ad90b, 1f36cf9559f02351, 760650b4b8e33bef are consumed from the clean Front D wave 3 bank; analytic agreement <= 1.934e-48 where checked and the expanded rounding floor leaves every bound unchanged. The 12 keys are those of the Symanzik-reuse wave 1 label: `0471bb1a7350d40b`, `04b3ade447bbba09`, `055ade857cc195c7`, `202e4fd8a43ec85c`, `2df82554be5fcc21`, `5070fe2f7db844a8`, `565bffb6683966ed`, `65f10bd1daac9f76`, `b20c35d5d6254d38`, `b39a7d0267d10b27`, `cce6c34f11fa19ec`, `fe97065a7f9a0cab`.
- **Exact Symanzik master reuse provenance.** Certification over the 4 graphs: 159 covered master checks (64 nonzero, 19 source banks, 0 failures), 16 analytic checks (worst 1.934e-48; 4 above-threshold tadpole x bubble masters not checked analytically), 38,016 fresh-prime residues re-derived with 0 mismatches, 448 exact Laurent coefficients with 0 witness failures. The s00001111 sector (2 masters per chart) was computed locally under compact bank4 mass_mode=branch, chart by chart; it is not cross-chart invariant and no cross-chart reuse is made.
- **Outward u_abs.** Every one of the 160 entries carries the certified three-significant-digit outward u_abs (0 / 160 shortfalls against the exact propagated bound). `u_abs_hkc_6sf` is informational.
- **Intra-batch.** 0 shared poles and 0 coincidences at 12 or more digits between the 4 graphs on any chart, order or part.
- **Precision rule.** max over four charts of published u_abs / max(abs(Re), abs(Im)) at eps^0; cut at 1e-3 before rounding

## Quantity and charts

signed Re and Im of 2 sum_{spins,colours} B^* M_G in GeV^-2, unaveraged, bare, 't Hooft-Veltman (D_s = D = 4 - 2 eps), Feynman gauge, g_s = y_t = 1; gauge dependent; not a channel total; no counterterms.

X = K (Im S, -Re S), K = 2/((16 pi^2)^2 m_t^2), S = sum_r R_r M_r in exp|mu=mt master units (e^{eps gamma_E} d^Dk/(i pi^{D/2}) per loop, m_t = 1). m_t = binary64(173.3) = 3048725841497293/17592186044416 GeV; L = ln(1/m_t^2):

| chart | relation |
|---|---|
| `exp\|mu=mt` | S |
| `raw\|mu=mt` | S e^{-2 gamma_E eps} |
| `exp\|mu2=1` | S e^{2 L eps} |
| `raw\|mu2=1` | S e^{(2L - 2 gamma_E) eps} |

Each entry gives `re`, `im` (verbatim from the producer, about 185 significant digits), `u_abs`, `u_abs_hkc_6sf`, `numerical_zero`, `u_rel` and `route_AB`.

## u_abs rounding and zero flags

u_abs = ROUND_CEILING to 3 significant digits of (u_abs_hkc_6sf + 0.5 unit in its 6th significant digit), equal entry by entry to the certified outward value; numerical_zero = max(|Re|, |Im|) <= u_abs; u_rel = u_abs / max(|Re|, |Im|) (4 significant digits) on significant entries. Digits beyond u_abs are informational. The release audit confirms 0 outward-rounding shortfalls over all 160 chart x order entries, 0 zero-flag violations, every eps^-8..eps^-2 entry a numerical zero (eps^-8..-5 exact zeros), and 4-chart mu-scale / raw-exp transport closing far below 1e-150 relative.

Uncertainty: hkc u_abs = K sum_k |f_k| sum_r |rho| (10 alias + |A-B| + (|re|+|im|) 10^-(digits-1)) + |route A - route B|; published u_abs = certified three-significant-digit outward ceiling >= exact propagated bound

## Graphs

| graph | cell | family | chart | task | lines | masters (nonzero) | leading order | worst rel. u at eps^0 |
|---|---|---|---|---|---|---|---|---|
| D5437 | gg-two_loop_born-0 | Mc49b92b1ca | FamId | F000 | 5 | 16 (16) | eps^-1 | 9.10e-06 |
| D5557 | gg-two_loop_born-0 | Mc49b92b1ca | FamBeam | F001 | 5 | 16 (16) | eps^-1 | 9.77e-06 |
| D5676 | gg-two_loop_born-0 | Mc49b92b1ca | FamHeavy | F002 | 5 | 16 (16) | eps^-1 | 9.63e-06 |
| D5677 | gg-two_loop_born-0 | Mc49b92b1ca | FamBeamHeavy | F003 | 5 | 16 (16) | eps^-1 | 9.22e-06 |

## Repository-wide overlap scan

At base revision `1118e6e8c127e89c9ab5f5fa38ee3fa19d1704cf`: 6,343 tracked files (4652 plain, 1682 gz, 9 xz; 2,637,558,797 bytes decoded, 0 read errors), 192 nonzero target components (Re and Im separately, all charts, eps^-8..+1). Matches at 16 or more significant digits: **0**. eps^0 / eps^+1 matches at 12 or more digits: **0**. Undocumented matches: **0**. Intra-batch collisions: **0**. All 688 token-level matches at 12-15 digits (max 15.34) are eps^-1 Re / Im entries in the 6 files of the 4 disclosed partners. Synthetic positive controls fired for plain, gzip, xz and bzip2.

## Dashboard move

To be applied by the dashboard steward from `catalogue_entries.json`; not by this commit: **4 x `not_started -> complete (release with label)`**.

- `gg-two_loop_born-0`: **1,863 -> 1,867 / 3,313** (+4)
- public two-loop coverage: **2,818 -> 2,822 / 4,482 (63.0%)**; open **1,664 -> 1,660**
- `qqbar-two_loop_born-0` 425 / 639 and n_l^1 530 / 530: unchanged
- family Mc49b92b1ca (n_l^0): **0 -> 4 / 24** public, 20 open
- every graph is `not_started` at the base revision (no pending package); key: the composite **(stable_id, cell)**

## Verification

`python3 verify.py` (standard library only, offline, no local paths) checks the pins (file and input SHA-256), schema, credits and verdict, exact stable IDs, integral charts and counts, that nothing is withheld, the six standing labels (results, manifest and README) and the verbatim eps^-1 shared UV pole disclosure (results and manifest), value digests and format, the certified outward u_abs against the exact propagated bound, zero flags and pole structure, the 4-chart mu-scale and raw/exp transport (Euler gamma computed in-script), eps^-1 chart invariance and the absence of intra-batch coincidences, a repository guard over other benchmark value tables and the disclosed partner files (any 16-digit agreement, any finite or non-eps^-1 agreement at 12 digits, or any eps^-1 agreement outside the disclosed partner files fails), and text hygiene. `python3 verify.py --list-negative-controls` lists the named controls; `--negative-control NAME` applies one in memory and exits 1 when it is detected, as required (2 for an unknown name); `--all-negative-controls` runs them all.
