# Front F wave 4: 12 two-loop gg graphs of M196db5ca9a and M7eb61ca3e7 (shared eps^-2 Re poles allow-listed)

Bare single-graph full SU(3) Born interferences of **12** two-loop n_l^0 gg graphs (cell `gg-two_loop_born-0`, all 6 lines) at the archived 500 GeV event: **8 of the integral family M196db5ca9a** (D5052, D5066 in chart FamBeam; D5128, D5139 in FamId; D5334, D5578 in FamHeavy; D5452, D5572 in FamBeamHeavy) and **4 of M7eb61ca3e7** (D3440 in FamBeam, D3463 in FamId, D3474 in FamBeamHeavy, D3477 in FamHeavy). Orders eps^-8..eps^+1 in 4 charts (raw and exp measure x mu = m_t and mu^2 = 1 GeV^2; eps^-8..eps^-6 are exact zeros, eps^-5..eps^-3 numerical zeros, the genuine poles start at eps^-2). Produced HEPKit-only (RustRed, compact bank4 RustFlow with exact Symanzik master reuse, hkc with licensed Symbolica) by **Gemini 4 Neon**, independently certified (fresh context, cross-model) by **Claude Opus 5.5**: **12/12 release_shared_pole_allowlist (M196db5ca9a 8/8, M7eb61ca3e7 4/4), 0 release_zero_overlap, 0 withhold**. These are the first public graphs of M196db5ca9a and M7eb61ca3e7. Public two-loop count **2,822 -> 2,834 / 4,482 (63.2%)**; gg **1,867 -> 1,879 / 3,313**; qqbar 425 / 639 and n_l^1 530 / 530 unchanged; open **1,660 -> 1,648**.

## failed_or_unmet_first

Release steward (Claude Opus 5.5):

- Shared eps^-2 Re poles (allow-listed, binding): at base revision fc30cbbc the repository-wide re-scan (6,351 tracked files, 2,637,792,223 bytes decoded, 0 read errors, 672 nonzero target components) finds 976 token-level matches at 12 or more digits, all on the leading eps^-2 Re entry and all inside the binding P4_allow_list (31 distinct completed gg-two_loop_born-0 partners, 18 files): M196db5ca9a 12-15 digits, M7eb61ca3e7 45-46 digits with 240 token matches at 16 or more digits. 0 eps^0 / eps^+1, 0 eps^-1, 0 Im, 0 numerical-zero-order and 0 undocumented matches. No graph is release_zero_overlap.
- The release-time re-scan reproduces the certification's (graph, file) hit set exactly (same files for every graph, same maximum digits per family); its token count (1,204) books each 16-or-more-digit token at both the 12- and the 16-digit threshold, the release count (976) books each token once.
- Intra-batch: D5066/D5334 and D5139/D5452 share their eps^-2 Re pole (44.8 and more matching digits) and are non-isomorphic (finite orders separated by more than 1e4 x the combined u_abs); disclosed in intra_batch_shared_poles. One further within-u_abs coincidence, D3440/D3477 eps^+1 Im in exp|mu=mt only (relative difference 2.7e-02, about 1.6 digits, D3477's eps^+1 u_abs is large), is a chance agreement and not a shared value; disclosed in within_u_abs_coincidences.
- Precision: D3477 has eps^0 u_rel = 1.6220e-04 (max over charts), about 19 x the next-worst graph (D3474, 8.4994e-06); it relies on the digits=17 FamHeavy s00110011 sector and stays below the 1e-3 cut by a factor of about 6. Its eps^+1 u_rel reaches 5.6e-03 (max over charts), the largest of the batch.
- Outward u_abs: all 480 chart x order entries (12 graphs x 4 charts x eps^-8..+1) carry the certified three-significant-digit outward u_abs (0 / 480 shortfalls against the exact propagated bound, i.e. its 7-digit print plus half a unit). The contraction's 6-digit u_abs print falls below the exact bound in 179 entries (up to 4.7e-6 relative); the outward ceiling of the exact bound repairs every one, and the package carries the exact 7-digit bound, not the 6-digit print.
- Analytic closed-form coverage is partial: 16 consumed one-loop-product masters are checked analytically (worst 2.280e-33); 4 tadpole x bubble masters with the bubble above threshold (M7eb61ca3e7) are not checked analytically and rest on the exact (U, F) identity to their source bank and the RustFlow raw-value check.
- Dashboard not updated by this commit (by design): 12 pending moves for the dashboard steward on top of the 4 pending Front F wave 3 moves; public two-loop 2,822 -> 2,834 / 4,482 (63.2%), gg-two_loop_born-0 1,867 -> 1,879 / 3,313, open 1,660 -> 1,648.

Independent cross-model certification, Claude Opus 5.5, failed_or_unmet_first restated for the public record:

- No graph is release_zero_overlap: all 12 carry repo-wide eps^-2 Re shared-pole matches (M196db5ca9a: 12-14 matching digits against binary64-printed one-loop-product partners; M7eb61ca3e7: up to 46 digits, >= 16-digit matches in 3-4 packages each). All 12 are release_shared_pole_allowlist with a binding P4_allow_list; 0 finite, 0 eps^-1, 0 Im matches.
- Analytic closed-form coverage is partial: 16 consumed one-loop-product masters checked (T1xT1, T1xB(0,m) below threshold; worst |A - ref| 2.280e-33, within each master's stored alias bound); 4 tadpole x bubble masters with the bubble above threshold (p^2 = 3.27 and 3.49 m_t^2, M7eb61ca3e7 all four charts) are not checked analytically (complex closed form not implemented); they pass the exact (U,F) identity to their source and the RustFlow raw-value check.
- CPU accounting note: pool workers of the overlap scan were self-metered and booked separately; the first scan run is booked from its self-measured CPU plus a 10% allowance. The second run is binding; both runs gave identical hit sets.
- One certification negative control (tampered u_abs) did not fire on its first attempt because the control was too weak, not the checker: 0.999 x the published 1.41e-11 (D3477 exp|mu=mt eps^0) still exceeds the exact propagated 1.40532e-11 thanks to the 3-digit ceiling headroom. Rerun with u_abs just below the exact value: fires. All 7 controls fire in the binding run.
- Real positive controls fired for tracked plain, .gz and .xz files; the repository tracks 0 .bz2 files, so the .bz2 path is covered by the synthetic control only.
- Partner stable IDs for rows in packages without IDs (gg-crossline-bubbles-wp4, nl0-bubble-insertions-massive-hosts) were filled from the same partner name in another package of the same graph, else from the dashboard (cell gg-two_loop_born-0); the source of each ID is recorded in the certification's partner-resolution record.

Producer (Gemini 4 Neon), failed_or_unmet_first restated for the public record:

- Overlap separation: 0 strictly zero-overlap graphs; the 12 contracted graphs are pole-match-only (eps^-2 Re) and 0 carry non-pole overlap.
- Open disjoint Front F families not closed within the production stop (21,500 CPU-s) and the per-sector cap (2,400 CPU-s): M2834932df0, M735b3abbe5, M8fb58dae75, Mbd696efb09, Mcf86f99987, Mdf3db61ab0, Mf6dbf453e1, Mffd58b148c; M4034fbaabc is blocked on a RustFlow endpoint divergence. Not part of this release.
- Pre-built bank4, hkc_v2 and RustRed binaries link licensed Symbolica (which depends on rug); 0 standalone rug or mpmath calls, 0 Cargo builds.

## Credits and authorization

- Producer: **Gemini 4 Neon** (Front F wave 4 HEPKit producer: RustRed reductions, compact bank4 RustFlow master banks with exact Symanzik (U, F) reuse, hkc contraction with licensed Symbolica)
- Independent cross-model certification: **Claude Opus 5.5** (independent fresh-context certification at fc30cbbc: 12 release_shared_pole_allowlist, 0 release_zero_overlap, 0 withhold; binding P4_allow_list)
- Release packaging and the release-time audits (certified outward u_abs over eps^-8..+1, chart transport, repository-wide overlap re-scan at fc30cbbc, self-contained verifier and negative controls): **Claude Opus 5.5**.
- AUTHORIZED for public benchmark release by the independent cross-model certification of Claude Opus 5.5 (12 Front F wave 4 graphs: M196db5ca9a 8/8 and M7eb61ca3e7 4/4 release_shared_pole_allowlist, 0 withhold), with the binding P4_allow_list and all six required standing labels carried verbatim.

## Standing labels (required on every graph, verbatim)

1. Bare, gauge-dependent single-graph Born interference at archived500 only. No channel totals or counterterms.
2. One numerator exporter. Stored fresh primes 900 and 901 share the reduction checkpoint. No independent IBP reduction.
3. Single RustFlow engine (bank4). Fits A and B do not provide independent solver validation. Master reuse relies on exact Symanzik (U,F) identities; 11 Wave-4 compact bank4 sectors were computed locally (M196db5ca9a s01101011 x4 charts; M7eb61ca3e7 s00110111 x4, s10110011 FamBeam/FamId, s00110011 FamHeavy at digits=17).
4. Keep three-significant-digit outward u_abs and numerical-zero flags in all four charts, eps^-8 through +1, from u_abs_outward_3sig_eps_m8_p1 in this manifest. Master reads restricted to orders -4..+3. Digits beyond u_abs are informational.
5. Disclose the shared real eps^-2 leading pole of every graph with its P4_allow_list partners (all non-isomorphic, all in gg-two_loop_born-0) and the intra-batch shared eps^-2 poles D5066/D5334 and D5139/D5452. Never share finite values: 0 eps^-1, eps^0, eps^+1 or Im matches anywhere in P.
6. D3477 (M7eb61ca3e7 FamHeavy): eps^0 u_rel = 1.622e-4 (max over charts), about 20x the next-worst graph in this batch; it relies on the digits=17 FamHeavy s00110011 sector and stays below the 1e-3 cut by a factor of about 6.

## P4_allow_list: shared eps^-2 Re poles (binding)

Every graph's leading genuine pole is a real eps^-2 double pole. It coincides with the eps^-2 Re pole of one or more completed, non-isomorphic graphs in `gg-two_loop_born-0` that are already public (M196db5ca9a: 12-15 matching digits against binary64-printed one-loop-product partners; M7eb61ca3e7: up to 46 digits, i.e. the same pole to the partners' full printed precision). Isomorphic graphs share every Laurent order; for every partner the certification proves non-isomorphism from the partner's own public record (none of its 12-or-more-digit finite-order leaves agrees with this graph's eps^-1, eps^0 or eps^+1 Re/Im to 8 digits; the agreement column below). The certified `P4_allow_list` is carried verbatim in `results.json` and `manifest.json` and is binding: the only tolerated repository matches are eps^-2 Re matches in the listed files of the listed partners. Finite values are never shared: 0 eps^-1, eps^0, eps^+1 or Im matches anywhere in the repository. Never deduplicate: the graphs keep their own stable IDs and their finite parts are independent.

| graph | family | partner (gg-two_loop_born-0, complete) | partner stable ID | max matched digits | non-isomorphism (max finite-order agreement digits) | files |
|---|---|---|---|---|---|---|
| D5052 | M196db5ca9a | D5245 | `8b937b1c49d2abffb0f6d448fef13258` | 12 | proven (3) | `benchmarks/gg-nl0-one-loop-products-stage3-batchA-A2/fixtures/producer-frozen/out/release/batchA-values.json.gz` |
| D5066 | M196db5ca9a | D4972 | `76d0894dfacf65b10454d253c3208d6e` | 14 | proven (3) | `benchmarks/gg-nl0-one-loop-products-stage3-batchA-A2/fixtures/independent-sample.json.gz`<br>`benchmarks/gg-nl0-one-loop-products-stage3-batchA-A2/fixtures/producer-frozen/out/release/batchA-values.json.gz` |
| D5128 | M196db5ca9a | D5233 | `37895d6f4a554583e2b367f5d4c9b494` | 14 | proven (4) | `benchmarks/gg-nl0-one-loop-products-stage3-batchA-A2/fixtures/producer-frozen/out/release/batchA-values.json.gz`<br>`benchmarks/gg-nl0-one-loop-products-stage3-batchA-A2/review/addendum-20261211/factor-coverage/values/archived/D5233.json` |
| D5139 | M196db5ca9a | D4947 | `56cb598d2a43f29bcc2b11dd0e9d9990` | 12 | proven (4) | `benchmarks/gg-nl0-one-loop-products-stage3-batchA-A2/fixtures/producer-frozen/out/release/batchA-values.json.gz` |
| D5334 | M196db5ca9a | D4972 | `76d0894dfacf65b10454d253c3208d6e` | 14 | proven (4) | `benchmarks/gg-nl0-one-loop-products-stage3-batchA-A2/fixtures/independent-sample.json.gz`<br>`benchmarks/gg-nl0-one-loop-products-stage3-batchA-A2/fixtures/producer-frozen/out/release/batchA-values.json.gz` |
| D5578 | M196db5ca9a | D5592 | `48214f2e1c781cf7a0c4763ac8a70dfc` | 12 | proven (3) | `benchmarks/gg-nl0-one-loop-products-stage3-batchA-A2/fixtures/producer-frozen/out/release/batchA-values.json.gz` |
| D5452 | M196db5ca9a | D4947 | `56cb598d2a43f29bcc2b11dd0e9d9990` | 12 | proven (4) | `benchmarks/gg-nl0-one-loop-products-stage3-batchA-A2/fixtures/producer-frozen/out/release/batchA-values.json.gz` |
| D5572 | M196db5ca9a | D5618 | `8733f358afe8a1d3c95a13397b510394` | 12 | proven (3) | `benchmarks/gg-nl0-one-loop-products-stage3-batchA-A2/fixtures/producer-frozen/out/release/batchA-values.json.gz` |
| D3440 | M7eb61ca3e7 | D3385 | `1328ec923c577634a18bc3912584cbe9` | 39 | proven (3) | `benchmarks/frontF-wave2-m1f895-6graphs/results.json` |
| D3440 | M7eb61ca3e7 | D3192 | `50796bbfdb9733e828389d3c7a9c3a9d` | 40 | proven (3) | `benchmarks/frontD-wave2-partB-14graphs/results.json` |
| D3440 | M7eb61ca3e7 | D3397 | `5822f775a3e66bb0229806dc6a19e28d` | 46 | proven (3) | `benchmarks/frontF-part2-m1891-8graphs/results.json` |
| D3440 | M7eb61ca3e7 | D3018 | `8db0b166d5322616ce3b651bd7b314a3` | 40 | proven (3) | `benchmarks/symanzik-wave4-66graphs-shared-pole/results.json` |
| D3440 | M7eb61ca3e7 | D0371 | `d870826eb5986b48bbfbe764c981f119` | 15 | proven (5) | `benchmarks/gg-crossline-bubbles-wp4/fixtures/values.json`<br>`benchmarks/gg-crossline-bubbles-wp4/producer/runs/summary-final.json.gz`<br>`benchmarks/gg-crossline-bubbles-wp4/review/out/c2/c2-ext.json.gz`<br>`benchmarks/gg-wp4-rem19-d0431-d0432-precision-upgrade/results.json` |
| D3440 | M7eb61ca3e7 | D0448 | `73aa670347089c01e215fc008133bc4a` | 14 | proven (3) | `benchmarks/nl0-bubble-insertions-massive-hosts/results-pilot.json` |
| D3440 | M7eb61ca3e7 | D0472 | `02ba534134f0c9a5ace3b3bd73655c3a` | 14 | proven (3) | `benchmarks/nl0-bubble-insertions-massive-hosts/results-pilot.json` |
| D3463 | M7eb61ca3e7 | D0343 | `0a7566118625d3c212abca66a4432127` | 15 | proven (4) | `benchmarks/gg-crossline-bubbles-wp4/fixtures/values.json`<br>`benchmarks/gg-crossline-bubbles-wp4/producer/runs/summary-final.json.gz`<br>`benchmarks/gg-crossline-bubbles-wp4/review/out/c2/c2-core.json.gz`<br>`benchmarks/gg-wp4-top5-precision-upgrade/results.json` |
| D3463 | M7eb61ca3e7 | D2928 | `87321099c17aec36032852b01e73af43` | 39 | proven (3) | `benchmarks/frontD-wave2-partB-14graphs/results.json` |
| D3463 | M7eb61ca3e7 | D0441 | `d8bf16505c974847617de5aead98c678` | 14 | proven (4) | `benchmarks/nl0-bubble-insertions-massive-hosts/results-pilot.json` |
| D3463 | M7eb61ca3e7 | D0484 | `f57854bdb75d34838fb9fcce0090ab68` | 14 | proven (3) | `benchmarks/nl0-bubble-insertions-massive-hosts/results-pilot.json` |
| D3463 | M7eb61ca3e7 | D3382 | `c45f61afd2bbeea09bb9154f5a8d9dc1` | 45 | proven (3) | `benchmarks/frontF-part2-m1891-8graphs/results.json` |
| D3463 | M7eb61ca3e7 | D3282 | `d62e2278eeefe2288d9c296cfe2e27ed` | 17 | proven (2) | `benchmarks/symanzik-reuse-wave1-29graphs-shared-pole/results.json` |
| D3474 | M7eb61ca3e7 | D3301 | `3dc8ace2f9cce09afe69a94422a2f2cb` | 39 | proven (3) | `benchmarks/frontD-wave2-partA-30graphs/identity.json`<br>`benchmarks/frontD-wave2-partA-30graphs/results.json`<br>`benchmarks/frontD-wave2-partA-30graphs/verify.py` |
| D3474 | M7eb61ca3e7 | D3480 | `4c8cb93cd7a3b33e5b52695fc63c68f7` | 39 | proven (4) | `benchmarks/frontF-wave2-m1f895-6graphs/results.json` |
| D3474 | M7eb61ca3e7 | D0387 | `6b9f0a0f5c15d9b445767868921ecdc9` | 15 | proven (4) | `benchmarks/gg-crossline-bubbles-wp4/fixtures/values.json`<br>`benchmarks/gg-crossline-bubbles-wp4/producer/runs/summary-final.json.gz`<br>`benchmarks/gg-wp4-rem19-d0431-d0432-precision-upgrade/results.json` |
| D3474 | M7eb61ca3e7 | D3066 | `91c5db13b28f22c4978986f802e032e5` | 40 | proven (2) | `benchmarks/symanzik-wave4-66graphs-shared-pole/results.json` |
| D3474 | M7eb61ca3e7 | D3471 | `93b7a675e68249b043929c925d0d99e1` | 46 | proven (2) | `benchmarks/frontF-part2-m1891-8graphs/results.json` |
| D3474 | M7eb61ca3e7 | D0485 | `2b35de665fcfa9e9b66d82429dfd334e` | 14 | proven (3) | `benchmarks/nl0-bubble-insertions-massive-hosts/results-pilot.json` |
| D3477 | M7eb61ca3e7 | D3037 | `1c064982ee7c7ac84e889dc4f9ec61a9` | 40 | proven (3) | `benchmarks/frontD-wave2-partA-30graphs/identity.json`<br>`benchmarks/frontD-wave2-partA-30graphs/results.json`<br>`benchmarks/frontD-wave2-partA-30graphs/verify.py` |
| D3477 | M7eb61ca3e7 | D3475 | `347ee4f50dbd938e7ea5a9cd584d0723` | 45 | proven (2) | `benchmarks/frontF-part2-m1891-8graphs/results.json` |
| D3477 | M7eb61ca3e7 | D3483 | `85a377b3f151f68615f5b02e09f06cb7` | 39 | proven (2) | `benchmarks/frontF-wave2-m1f895-6graphs/results.json` |
| D3477 | M7eb61ca3e7 | D0359 | `ebb004e1b7c11a8ecee7e2d9dd3a4247` | 15 | proven (4) | `benchmarks/gg-crossline-bubbles-wp4/fixtures/values.json`<br>`benchmarks/gg-crossline-bubbles-wp4/producer/runs/summary-final.json.gz`<br>`benchmarks/gg-wp4-rem19-d0431-d0432-precision-upgrade/results.json` |
| D3477 | M7eb61ca3e7 | D0490 | `78a3c1b1fec64d7982d461ccd79aea62` | 14 | proven (3) | `benchmarks/nl0-bubble-insertions-massive-hosts/results-pilot.json` |
| D3477 | M7eb61ca3e7 | D0496 | `8603302572378bc16e11476dc0754f0a` | 14 | proven (2) | `benchmarks/nl0-bubble-insertions-massive-hosts/results-pilot.json` |

- **D5052** (`a0b01a72ef5a6b3946939986ffcd8dc2`, M196db5ca9a, chart FamBeam): eps^-2 Re, all four charts, with **D5052/D5245** (`8b937b1c49d2abffb0f6d448fef13258`, 12 digits).
- **D5066** (`db76f9afd744c289591cf3142eeb0c0a`, M196db5ca9a, chart FamBeam): eps^-2 Re, all four charts, with **D5066/D4972** (`76d0894dfacf65b10454d253c3208d6e`, 14 digits).
- **D5128** (`6680c46f5d0ba08d6cc6270332f292ca`, M196db5ca9a, chart FamId): eps^-2 Re, all four charts, with **D5128/D5233** (`37895d6f4a554583e2b367f5d4c9b494`, 14 digits).
- **D5139** (`c53ad14cca153b31df37b8a924a82ad6`, M196db5ca9a, chart FamId): eps^-2 Re, all four charts, with **D5139/D4947** (`56cb598d2a43f29bcc2b11dd0e9d9990`, 12 digits).
- **D5334** (`ff693f7252d8f829ea33a7e389109452`, M196db5ca9a, chart FamHeavy): eps^-2 Re, all four charts, with **D5334/D4972** (`76d0894dfacf65b10454d253c3208d6e`, 14 digits).
- **D5578** (`0df9de03c6eaa3a5e4cf2bb05325e80a`, M196db5ca9a, chart FamHeavy): eps^-2 Re, all four charts, with **D5578/D5592** (`48214f2e1c781cf7a0c4763ac8a70dfc`, 12 digits).
- **D5452** (`a3ee54a2ee5fcbe7552db76f908980a0`, M196db5ca9a, chart FamBeamHeavy): eps^-2 Re, all four charts, with **D5452/D4947** (`56cb598d2a43f29bcc2b11dd0e9d9990`, 12 digits).
- **D5572** (`d19179285b07c7c305dad0ab193ce3dc`, M196db5ca9a, chart FamBeamHeavy): eps^-2 Re, all four charts, with **D5572/D5618** (`8733f358afe8a1d3c95a13397b510394`, 12 digits).
- **D3440** (`42ab9c1bd69dcb06b1fad0f2e38b6703`, M7eb61ca3e7, chart FamBeam): eps^-2 Re, all four charts, with **D3440/D3385** (`1328ec923c577634a18bc3912584cbe9`, 39 digits); **D3440/D3192** (`50796bbfdb9733e828389d3c7a9c3a9d`, 40 digits); **D3440/D3397** (`5822f775a3e66bb0229806dc6a19e28d`, 46 digits); **D3440/D3018** (`8db0b166d5322616ce3b651bd7b314a3`, 40 digits); **D3440/D0371** (`d870826eb5986b48bbfbe764c981f119`, 15 digits); **D3440/D0448** (`73aa670347089c01e215fc008133bc4a`, 14 digits); **D3440/D0472** (`02ba534134f0c9a5ace3b3bd73655c3a`, 14 digits).
- **D3463** (`8c1af918b4e3a39e1c5ba7bba57dd787`, M7eb61ca3e7, chart FamId): eps^-2 Re, all four charts, with **D3463/D0343** (`0a7566118625d3c212abca66a4432127`, 15 digits); **D3463/D2928** (`87321099c17aec36032852b01e73af43`, 39 digits); **D3463/D0441** (`d8bf16505c974847617de5aead98c678`, 14 digits); **D3463/D0484** (`f57854bdb75d34838fb9fcce0090ab68`, 14 digits); **D3463/D3382** (`c45f61afd2bbeea09bb9154f5a8d9dc1`, 45 digits); **D3463/D3282** (`d62e2278eeefe2288d9c296cfe2e27ed`, 17 digits).
- **D3474** (`01bd64e7d2ec1238793b6d8abb25863d`, M7eb61ca3e7, chart FamBeamHeavy): eps^-2 Re, all four charts, with **D3474/D3301** (`3dc8ace2f9cce09afe69a94422a2f2cb`, 39 digits); **D3474/D3480** (`4c8cb93cd7a3b33e5b52695fc63c68f7`, 39 digits); **D3474/D0387** (`6b9f0a0f5c15d9b445767868921ecdc9`, 15 digits); **D3474/D3066** (`91c5db13b28f22c4978986f802e032e5`, 40 digits); **D3474/D3471** (`93b7a675e68249b043929c925d0d99e1`, 46 digits); **D3474/D0485** (`2b35de665fcfa9e9b66d82429dfd334e`, 14 digits).
- **D3477** (`73b2675c4e15aab8f0958355e3b176f9`, M7eb61ca3e7, chart FamHeavy): eps^-2 Re, all four charts, with **D3477/D3037** (`1c064982ee7c7ac84e889dc4f9ec61a9`, 40 digits); **D3477/D3475** (`347ee4f50dbd938e7ea5a9cd584d0723`, 45 digits); **D3477/D3483** (`85a377b3f151f68615f5b02e09f06cb7`, 39 digits); **D3477/D0359** (`ebb004e1b7c11a8ecee7e2d9dd3a4247`, 15 digits); **D3477/D0490** (`78a3c1b1fec64d7982d461ccd79aea62`, 14 digits); **D3477/D0496** (`8603302572378bc16e11476dc0754f0a`, 14 digits).

### Intra-batch shared eps^-2 poles (D5066/D5334 and D5139/D5452)

| pair | stable IDs | eps^-2 Re agreement digits (exp\|mu=mt) | min finite separation / sum u_abs (eps^-1, eps^0, eps^+1) | non-isomorphic |
|---|---|---|---|---|
| D5066/D5334 | `db76f9afd744c289591cf3142eeb0c0a` / `ff693f7252d8f829ea33a7e389109452` | 44.81 | 2.484e+4 | yes |
| D5139/D5452 | `c53ad14cca153b31df37b8a924a82ad6` / `a3ee54a2ee5fcbe7552db76f908980a0` | 44.90 | 2.540e+4 | yes |

The two pairs share their eps^-2 Re pole to 44.8 digits in all four charts, and differ at eps^-1, eps^0 and eps^+1 by more than 1e4 x the combined u_abs; they are non-isomorphic and both members of each pair are published.

### Within-u_abs coincidence (not a shared value)

- **D3440/D3477**, eps^+1 Im, exp|mu=mt only: 2.361285e-08 vs 2.298592e-08 (relative difference 2.655e-02, u_abs 4.74e-13 and 9.38e-10). A chance agreement at about 1.6 digits, inside the combined u_abs only because D3477's eps^+1 u_abs is large; the same component differs at O(1) in the three other charts, and no other order or part agrees; not a shared value.

## Disclosures

- **D3477 precision.** D3477 (M7eb61ca3e7 FamHeavy): eps^0 u_rel = 1.622e-4 (max over charts), about 20x the next-worst graph in this batch; it relies on the digits=17 FamHeavy s00110011 sector and stays below the 1e-3 cut by a factor of about 6.
- **Exact Symanzik master reuse provenance.** Certification over the 12 graphs: 148 bank masters checked (144 consumed nonzero, 24 source banks, 0 failures), 11 locally computed compact sectors (17 masters) with exact compact-sector (U, F) invariance, 16 analytic checks (worst 2.280e-33; 4 above-threshold tadpole x bubble masters not checked analytically), 90,744 fresh-prime residues re-derived with 0 mismatches, 1,512 exact Laurent coefficients with 0 witness failures.
- **Outward u_abs.** Every one of the 480 entries carries the certified three-significant-digit outward u_abs (0 / 480 shortfalls against the exact propagated bound). `u_abs_exact_7sf` is the 7-digit print of that bound.
- **Precision rule.** max over four charts of u_abs / max(|Re|, |Im|) at eps^0 (published and certified 3-sig outward u_abs, identical); cut 1e-3

## Quantity and charts

signed Re and Im of 2 sum_{spins,colours} B^* M_G in GeV^-2, unaveraged, bare, 't Hooft-Veltman (D_s = D = 4 - 2 eps), Feynman gauge, g_s = y_t = 1; gauge dependent; not a channel total; no counterterms.

X = K (Im S, -Re S), K = 2/((16 pi^2)^2 m_t^2), S = sum_r R_r M_r in exp|mu=mt master units (e^{eps gamma_E} d^Dk/(i pi^{D/2}) per loop, m_t = 1). m_t = binary64(173.3) = 3048725841497293/17592186044416 GeV; L = ln(1/m_t^2):

| chart | relation |
|---|---|
| `exp\|mu=mt` | S |
| `raw\|mu=mt` | S e^{-2 gamma_E eps} |
| `exp\|mu2=1` | S e^{2 L eps} |
| `raw\|mu2=1` | S e^{(2L - 2 gamma_E) eps} |

Each entry gives `re`, `im` (verbatim from the producer, about 185 significant digits), `u_abs`, `u_abs_exact_7sf`, `numerical_zero`, `u_rel` and `route_AB`.

## u_abs rounding and zero flags

u_abs = ROUND_CEILING to 3 significant digits of the exact propagated bound, whose 7-significant-digit print is u_abs_exact_7sf; u_abs >= u_abs_exact_7sf + half a unit in its 7th digit, equal entry by entry to the certified outward value; numerical_zero = max(|Re|, |Im|) <= u_abs; u_rel = u_abs / max(|Re|, |Im|) (5 significant digits) on significant entries. Digits beyond u_abs are informational. The release audit confirms 0 outward-rounding shortfalls over all 480 chart x order entries, 0 zero-flag violations, every eps^-8..eps^-3 entry a numerical zero (eps^-8..-6 exact zeros), the eps^-2 pole chart invariant to more than 45 digits, and 4-chart mu-scale / raw-exp transport closing far below 1e-150 relative.

Uncertainty: u_abs_exact = K sum_k |f_k| sum_{r,j} |rho_rj| (10 alias + |A-B| + (|ReA|+|ImA|) 10^-(digits-1)) + max(|dRe|,|dIm|) (A vs B route, chart value), 220-digit Decimal; published = Decimal ROUND_CEILING to 3 significant figures; 480 entries, 0 shortfalls vs producer, 0 differences from producer

## Graphs

| graph | cell | family | chart | task | lines | masters (nonzero) | leading order | worst rel. u at eps^0 |
|---|---|---|---|---|---|---|---|---|
| D5052 | gg-two_loop_born-0 | M196db5ca9a | FamBeam | F032 | 6 | 14 (14) | eps^-2 | 9.69e-07 |
| D5066 | gg-two_loop_born-0 | M196db5ca9a | FamBeam | F032 | 6 | 14 (14) | eps^-2 | 7.57e-07 |
| D5128 | gg-two_loop_born-0 | M196db5ca9a | FamId | F033 | 6 | 14 (14) | eps^-2 | 7.64e-07 |
| D5139 | gg-two_loop_born-0 | M196db5ca9a | FamId | F033 | 6 | 14 (14) | eps^-2 | 6.80e-07 |
| D5334 | gg-two_loop_born-0 | M196db5ca9a | FamHeavy | F034 | 6 | 14 (14) | eps^-2 | 6.43e-07 |
| D5578 | gg-two_loop_born-0 | M196db5ca9a | FamHeavy | F034 | 6 | 14 (14) | eps^-2 | 7.44e-07 |
| D5452 | gg-two_loop_born-0 | M196db5ca9a | FamBeamHeavy | F035 | 6 | 14 (14) | eps^-2 | 6.75e-07 |
| D5572 | gg-two_loop_born-0 | M196db5ca9a | FamBeamHeavy | F035 | 6 | 14 (14) | eps^-2 | 8.45e-07 |
| D3440 | gg-two_loop_born-0 | M7eb61ca3e7 | FamBeam | F054 | 6 | 23 (22) | eps^-2 | 2.56e-06 |
| D3463 | gg-two_loop_born-0 | M7eb61ca3e7 | FamId | F055 | 6 | 23 (22) | eps^-2 | 2.55e-06 |
| D3474 | gg-two_loop_born-0 | M7eb61ca3e7 | FamBeamHeavy | F056 | 6 | 23 (22) | eps^-2 | 8.50e-06 |
| D3477 | gg-two_loop_born-0 | M7eb61ca3e7 | FamHeavy | F057 | 6 | 23 (22) | eps^-2 | 1.62e-04 |

## Repository-wide overlap scan

At base revision `fc30cbbc875cc19529e478be18a301c163dbafa2`: 6,351 tracked files (4660 plain, 1682 gz, 9 xz; 2,637,792,223 bytes decoded, 0 read errors), 672 nonzero target components (Re and Im separately, all charts, eps^-8..+1). Matches at 12 or more significant digits: **976**, all eps^-2 Re and all inside the P4_allow_list (240 at 16 or more digits, max 46 digits, all M7eb61ca3e7). eps^0 / eps^+1, eps^-1, Im and numerical-zero-order matches: **0**. Undocumented matches: **0**. Intra-batch 12-digit collisions: only the two disclosed eps^-2 Re pairs. Synthetic (plain, gzip, xz, bzip2) and real-container (plain, gzip, xz) positive controls fired.

## Dashboard move

To be applied by the dashboard steward from `catalogue_entries.json`, after the 4 pending Front F wave 3 moves; not by this commit: **12 x `not_started -> complete (release with label)`**.

- `gg-two_loop_born-0`: **1,867 -> 1,879 / 3,313** (+12)
- public two-loop coverage: **2,822 -> 2,834 / 4,482 (63.2%)**; open **1,660 -> 1,648**
- `qqbar-two_loop_born-0` 425 / 639 and n_l^1 530 / 530: unchanged
- family M196db5ca9a (n_l^0): **0 -> 8 / 20** public, 12 open; family M7eb61ca3e7 (n_l^0): **0 -> 4 / 16** public, 12 open
- every graph is `not_started` at the base revision (no pending package carries them); key: the composite **(stable_id, cell)**

## Verification

`python3 verify.py` (standard library only, offline, no local paths) checks the pins (file and input SHA-256), schema, credits and verdict, exact stable IDs, integral charts and counts, that nothing is withheld, the six standing labels (results, manifest and README) and the verbatim P4_allow_list (results and manifest; eps^-2 Re only, every partner proven non-isomorphic), the intra-batch pair disclosure, value digests and format, the certified outward u_abs against the exact propagated bound, zero flags and pole structure, the 4-chart mu-scale and raw/exp transport (Euler gamma computed in-script), eps^-2 chart invariance and the absence of undisclosed intra-batch coincidences, a repository guard over other benchmark value tables and the allow-listed partner files (any 12-digit agreement fails unless it is an eps^-2 Re agreement in a file allow-listed for that graph), and text hygiene. `python3 verify.py --list-negative-controls` lists the named controls; `--negative-control NAME` applies one in memory and exits 1 when it is detected, as required (2 for an unknown name); `--all-negative-controls` runs them all.
