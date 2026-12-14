# M91e9140ee4 Front D: gg D5403, D5525, D5642, D5645 (shared eps^-2 Re poles allow-listed)

Bare single-graph full SU(3) Born interferences of **4** two-loop n_l^0 gg graphs of the integral family **M91e9140ee4** (cell `gg-two_loop_born-0`): **D5403** (FamId), **D5525** (FamBeam), **D5642** (FamHeavy) and **D5645** (FamBeamHeavy), at the archived 500 GeV event, orders eps^-8..eps^+1 in 4 charts (family 20 -> 24 / 40 public). Produced by **Claude Opus 5.5** and certified in fresh context, cross-model, by **Gemini 4 Neon**: **4/4 certified: 0 release_zero_overlap, 4 release_shared_pole_allowlist (D5403, D5525, D5642, D5645 at eps^-2 Re only), 0 withhold**. Public two-loop count **2,920 -> 2,924 / 4,482 (65.2%)**; `gg-two_loop_born-0` **1,945 -> 1,949 / 3,313**; `qqbar-two_loop_born-0` **445 -> 445 / 639** (unchanged); n_l^1 530 / 530 unchanged; open **1,562 -> 1,558**.

## failed_or_unmet_first

Release steward (Claude Opus 5.5):

- Release with label, not zero overlap: all 4 graphs are release_shared_pole_allowlist at eps^-2 Re ONLY (0 eps^-1, 0 eps^0, 0 eps^+1 and 0 Im matches; 0 intra-batch coincidences; 0 matches against benchmarks/m9ffb-fambeam-10graphs). 9 certified allow-list links, 36 per-chart entries: (a) 4 same-sign partners at 44.47-44.54 digits in the M196db5ca9a Front F release benchmarks/frontF-wave4-12graphs-m196db-m7eb6/results.json (D5403/D5052, D5525/D5128, D5642/D5572, D5645/D5578); (b) 4 same-sign links at 12.88-13.02 digits in the compressed one-loop-product archive benchmarks/gg-nl0-one-loop-products-stage3-batchA-A2/fixtures/producer-frozen/out/release/batchA-values.json.gz (D5403/D5245, D5525/D5233, D5642/D5618, D5645/D5592); (c) 1 same-sign link at 14.66 digits, D5525/D5233, in the plain archived value file benchmarks/gg-nl0-one-loop-products-stage3-batchA-A2/review/addendum-20261211/factor-coverage/values/archived/D5233.json. The finite orders are cleanly separated in all four charts (eps^0 by 1.063e+5-1.103e+11 x the combined u_abs over the 9 links; eps^+1 by 4.491e+3-1.006e+11). Finite orders are never allow-listed.
- Overlap scan: the certification scanned all 6,439 tracked blobs (4748 plain, 1682 gzip, 9 xz; 2,642,884,887 bytes decoded, 0 read errors; synthetic and real positive controls fired) at 7001575f, which is exactly the base of this commit, so no release-time re-scan or allow-list addition was needed: 208 resolved token matches, all eps^-2 Re and inside the certified allow-list; 0 finite matches; 0 numerical-zero-order matches; 0 cross-graph collisions. The producer's own scan read plain files only and missed the compressed links (b); the certification found them. The verifier's repository guard re-checks every benchmark value table and every allow-listed partner file (including the compressed one) at 12 digits.
- Precision: eps^0 u_rel (max over the four charts) is D5403 2.2588e-09, D5525 8.8996e-11, D5642 3.2704e-08, D5645 1.2861e-05; far below the 1e-3 release cut (D5645 is the worst, 1.2861e-05, about 78x below the cut and above the 1e-10..1e-8 range of the other three). All 160 chart x order entries (eps^-8..+1) carry the certified strict three-significant-digit outward u_abs and zero flags (0/320 Re/Im component shortfalls, 0 tightness diffs, 0 zero-floor violations; 48 exact-zero entries at eps^-8..-6 carry Re = Im = u_abs = 0; 96 entries are numerical zeros).
- Value precision and parity: re and im are published at the full precision of the hkc_v2 contraction (at least 185 significant digits), which the certification reproduced bit-exactly from the pinned Laurent series and master bank. The certified manifest carries their 41-significant-digit roundings: every one of the 224 nonzero components rounds (half-even) exactly to the certified string, and the exact zeros are published as "0" (the producer pole-match file prints them as 0.0000000000000000000000000000000000000000e+40). u_abs_diagnostic_6sf and route_AB are the contraction's own outward six-significant-digit u_abs and its route A / route B difference; every published u_abs is the three-significant-digit ceiling of that diagnostic (160/160).
- The four graphs are pairwise distinct: no value of one lies within the combined u_abs of another at any chart, order or part (eps^0 separated by at least 5.758e+03 x the combined u_abs).
- Scope: single archived 500 GeV point; single numerator exporter; fresh primes 900 and 901 share the RustRed reduction checkpoint (no independent IBP solver); single RustFlow engine (the dual regulator fit is one engine); single contraction engine (hkc_v2); no master bank shipped; one producer (Claude Opus 5.5) with fresh-context cross-model certification (Gemini 4 Neon), no second independent production of these graphs. The release packaging is a separate Claude Opus 5.5 session from the production.
- Certifier strings carried with worker tags, internal role codes and internal workspace directory names removed (meaning unchanged): 3 strings reworded; the certified allow-list block is carried with that rewording only, and its SHA-256 is pinned in verify.py.
- Dashboard not updated by this commit (by design): 4 pending moves for the dashboard steward after the move of benchmarks/m9ffb-fambeam-10graphs; public two-loop 2,920 -> 2,924 / 4,482 (65.2%), open 1,562 -> 1,558.

Fresh-context cross-model certification, Gemini 4 Neon, failed_or_unmet_first restated for the public record:

- Shared-pole allowlist dispositions (0 release_zero_overlap, 4 release_shared_pole_allowlist, 0 withhold) and compressed .gz partners missed by producer plain-only scan: all 4 M91e9140ee4 graphs (D5403 FamId, D5525 FamBeam, D5642 FamHeavy, D5645 FamBeamHeavy) require a signed shared-pole allowlist at eps^-2 Re ONLY (0 eps^-1, 0 eps^0, 0 eps^+1, 0 Im hits, 0 intra-batch coincidences among {D5403, D5525, D5642, D5645}, and 0 hits against the M9ffb FamBeam 10-graph batch). Each graph has an exact >= 16-digit (44.47-44.54 digits) same-sign eps^-2 Re partner in benchmarks/frontF-wave4-12graphs-m196db-m7eb6/results.json (M196db5ca9a beam-swapped chart: D5403<->D5052 [a0b01a72ef5a6b3946939986ffcd8dc2], D5525<->D5128 [6680c46f5d0ba08d6cc6270332f292ca], D5642<->D5572 [d19179285b07c7c305dad0ab193ce3dc], D5645<->D5578 [0df9de03c6eaa3a5e4cf2bb05325e80a]; separated at eps^0 by 1.063e+5-1.539e+7 and at eps^+1 by 8.596e+3-3.705e+7 combined u_abs). Independent compressed-blob scanning across all 6,439 tracked blobs at live HEAD 7001575f (plain + .gz + .xz + .bz2; including the newly landed benchmarks/m9ffb-fambeam-10graphs commit 7001575f) additionally discovered 4 12-16-digit (12.88-13.02 digits) same-sign eps^-2 Re links in compressed benchmarks/gg-nl0-one-loop-products-stage3-batchA-A2/fixtures/producer-frozen/out/release/batchA-values.json.gz missed by the producer's plain-only scan (D5403<->D5245 [8b937b1c49d2abffb0f6d448fef13258, T23 x T16], D5525<->D5233 [37895d6f4a554583e2b367f5d4c9b494, T25 x T14], D5642<->D5618 [8733f358afe8a1d3c95a13397b510394, T15 x T24], D5645<->D5592 [48214f2e1c781cf7a0c4763ac8a70dfc, T13 x T26]; separated at eps^0 by 1.425e+5-6.778e+8 and at eps^+1 by 4.491e+3-1.230e+9 combined u_abs), alongside the 14.66-digit plain link D5525<->D5233 in benchmarks/gg-nl0-one-loop-products-stage3-batchA-A2/review/addendum-20261211/factor-coverage/values/archived/D5233.json (9 allowlist links / 36 per-chart entries total). Finite orders are never allow-listed.
- Producer methodology, precision-range, and formatting disclosures (non-blocking): (a) Producer disclosed a DEVIATION from its automatic fallback rule: all 4 newly banked M91e9140ee4-227 sectors (FamId, FamBeam, FamHeavy, FamBeamHeavy) closed via pure-HEPKit bank5 --dual-fit --mass-mode mass --digits 14 --arithmetic-guard-digits 60 (working_bits=232, 14 primary + 12 validation samples, 1 refinement); independent raw-file audit confirms exact exp(+2 gE eps) normalization parity and dual-fit agreement (|A-B| ~ 1e-25..1e-17 on eps^0..+3) strictly within stored abs_AB_log10 and comparison_allowance. (b) D5645 (FamBeamHeavy) has eps^0 u_rel_max = 1.2861e-5 (exp|mu=mt; raw|mu=mt = 1.2620e-5, exp|mu2=1 = 4.9938e-7, raw|mu2=1 = 4.5624e-7), above the brief's expected range ~8.9e-11..3.3e-8 (which spans D5525 8.8996e-11, D5403 2.2588e-9, and D5642 3.2704e-8), yet still 77.8x below the 1e-3 precision cut across all 4 charts. (c) Producer results_op6v7_pole_matches.json serializes exact-zero eps^-8..-6 entries via Python Decimal .40e formatting as 0.0000000000000000000000000000000000000000e+40 (24 components per graph; mathematically equal to 0 with u_abs='0' and numerical_zero=true) and formats non-zero components cleanly to .40e (>= 40.38 agreeing digits vs bit-exact 190-digit hkc_v2 contractions).
- Master-bank provenance & analytic closed-form verification (non-blocking): 0 binary64-corrupted bank files consumed and 0 binary64 truncation signatures across all 72/72 masters (72/72 exact rational canonical Symanzik (U,F) identities across 37 SHA-verified raw pure-HEPKit RustFlow files; 0 raw*exp(+2 gE eps) parity failures; 0 dual-fit failures; 0 short route-B serializations). All 12/12 factorizable T1xT1 (4) and T1xB (8, none on-shell q^2=1) masters verified analytically in 140-digit Decimal strictly within stored alias bounds (max_abs_diff 1.302e-118 for T1xT1 and 4.200e-85..2.279e-33 for T1xB); 4 additional T1xTri factorizable masters (master 10 per graph, verified_digits=16..20) noted explicitly.
- Non-value-bearing stable-ID occurrences outside dashboard/: all 4 stable IDs appear in the compressed non-value-bearing propagator topology-routing fixture benchmarks/gg-factorized-top-current/fixtures/<routing-fixture>.json.gz (missed by producer's plain-only scan; verified to hold topology routing metadata only with zero amplitude values). All 4 graphs remain not_started in dashboard/remaining/gg-two_loop_born-0-items.jsonl and dashboard/data.json at live HEAD 7001575f (0 value-bearing prior publications in benchmarks/).
- Scope and provenance limits: single archived500 phase-space point (m_t = binary64(173.3) GeV; uncertainties exclude upstream binary64 kinematic rounding); single numerator exporter; stored fresh primes 900 and 901 (36,000 residues checked, 0 mismatches) share the RustRed reduction checkpoint (no independent IBP solver); single pure-HEPKit RustFlow engine (fits A and B are two regulator fits of one engine; pre-built hkc_v2 links Symbolica with transitive rug symbols, zero direct rug calls); master reads restricted to certified window eps^-4..+3 (min R valuation -1; max master order read at eps^+1 is +2). Zero outward-rounding shortfalls (0/160 entries = 0/320 components), zero tightness diffs, zero zero-floor violations, and 20/20 primary (+8/8 supplementary) negative controls firing.
- Certifier bookkeeping disclosure: zero Cargo builds, zero batch-scheduler commands, zero file deletions, 0.00 CHF, pinned strictly to cores 376-383, working-directory disk usage strictly <= 50 MiB. Two minor first-pass script adjustments (G1 .40e results-format check vs 190-digit hkc_v2 strings, and G3 100-sigma finite-separation assertion + exact one-loop-product factor label lookup) plus a full live-HEAD G3 re-scan after concurrent commit 7001575f (benchmarks/m9ffb-fambeam-10graphs, 6,431 -> 6,439 tracked blobs) are booked explicitly in total charged CPU (well below the 1,500 CPU-s cap).

Producer, failed_or_unmet_first restated for the public record:

- Producer (Claude Opus 5.5, Front D bank-5 campaign), failed_or_unmet_first restated: yielded these 4 graphs only (all gg, one sector of M91e9140ee4), against a target of 15 to 40; 14 of 14 setup attempts on the other Front D five-line topologies produced no samples within the setup allowance, and the qqbar targets remain open. Disclosed deviation: the 4 graphs closed through an added retry with 60 arithmetic guard digits after plain mass-mode d14 ran out of working precision; the retry stayed inside the per-sector budget. The producer's overlap scan read plain files only (the certification added the compressed links).

## Credits and authorization

- Production (authoritative values): **Claude Opus 5.5** (authoritative values: Front D bank-5 sector M91e9140ee4-227 with a dual regulator fit, RustRed reductions, RustFlow master banks with exact Symanzik (U,F) reuse, hkc_v2 contraction with licensed Symbolica)
- Fresh-context cross-model certification: **Gemini 4 Neon** (fresh-context cross-model certification at 7001575f: 4/4 certified: 0 release_zero_overlap, 4 release_shared_pole_allowlist (D5403, D5525, D5642, D5645 at eps^-2 Re only), 0 withhold)
- Release packaging and the release-time audits (value parity with the certified manifest and the producer files, certified outward u_abs over eps^-8..+1, chart transport, self-contained verifier with repository guard and negative controls): **Claude Opus 5.5** (a separate session from the production).
- AUTHORIZED for public benchmark release by the fresh-context cross-model certification of Gemini 4 Neon (4/4 certified: 0 release_zero_overlap, 4 release_shared_pole_allowlist (D5403, D5525, D5642, D5645 at eps^-2 Re only), 0 withhold), with the certified allow-list and all 6 shared standing labels carried verbatim (up to the disclosed rewording) and 16 per-graph standing labels composed from the certified records.

## Standing labels (required on every graph, verbatim)

1. Cross-model provenance & credits: produced by Claude Opus 5.5 (M91e9140ee4 Front D gg n_l^0 graphs D5403, D5525, D5642, D5645 via pure-HEPKit RustFlow bank5 mass d14 + arithmetic_guard_digits 60 and hkc_v2) and independently certified in fresh context by Gemini 4 Neon (pure-HEPKit hkc_v2 + 220-digit Python Decimal arithmetic audit, 140-digit Decimal factorizable analytic checks, zero Cargo builds, zero bespoke physics solvers).
2. Bare, gauge-dependent single-graph full SU(3) Born interference 2 sum_{spins,colours} B^* M_G in GeV^-2 at archived500 only (m_t = binary64(173.3) GeV, unit couplings g_s = y_t = 1, 't Hooft-Veltman D_s = D = 4 - 2 eps, Feynman gauge). No channel totals, counterterms, or other kinematic points; uncertainties exclude upstream binary64 kinematic rounding.
3. One numerator exporter; stored fresh primes 900 and 901 (9,000 per graph = 36,000 total checked, 0 mismatches) share the RustRed reduction checkpoint; no independent IBP solver.
4. Single pure-HEPKit RustFlow engine (0 binary64-corrupted bank files consumed; 72/72 masters verified under exact rational canonical Symanzik (U,F) identities across 37 SHA-verified raw upstream files with exact exp(+2 gE eps) raw-to-normalized parity; 12/12 factorizable T1xT1 and T1xB masters independently verified analytically in 140-digit Decimal within stored alias bounds). Fits A and B are two regulator fits of one engine; pre-built hkc_v2 links Symbolica with transitive rug symbols (zero direct rug calls). No master bank is shipped in public benchmark packages (provenance digests only).
5. Published orders eps^-8..+1 in all four charts (exp|mu=mt, raw|mu=mt, exp|mu2=1, raw|mu2=1). Master reads are restricted to the certified window eps^-4..+3 (max master order used at eps^+1 is +2 for all 4 graphs with min R valuation -1). Keep strict three-significant-digit outward-rounded u_abs and numerical_zero flags across all 160 chart x order entries (0/160 shortfalls, 0/160 tightness diffs, 0/160 zero-floor violations). Digits beyond u_abs are informational; entries flagged numerical_zero carry no physical precision.
6. Shared-pole allowlist scope: strictly eps^-2 Re ONLY across all 4 graphs (9 links / 36 per-chart entries across Front F M196db5ca9a results and compressed/plain stage-3 one-loop-product benchmarks); zero finite-order (eps^0, eps^+1), eps^-1, Im, intra-batch, or M9ffb FamBeam overlaps. Finite orders are never allow-listed.

## Per-graph standing labels (verbatim)

**D5403** (`8920d1cc152a91c122af2ba3d12b5cf6`):

- Disposition: release_shared_pole_allowlist at eps^-2 Re ONLY (2 certified links, 8 per-chart entries): D5052 (a0b01a72ef5a6b3946939986ffcd8dc2, M196db5ca9a) in benchmarks/frontF-wave4-12graphs-m196db-m7eb6/results.json at 44.54 digits, same sign; D5245 (8b937b1c49d2abffb0f6d448fef13258, one-loop-products (T23 x T16)) in benchmarks/gg-nl0-one-loop-products-stage3-batchA-A2/fixtures/producer-frozen/out/release/batchA-values.json.gz at 12.88 digits, same sign. 0 eps^-1, 0 eps^0, 0 eps^+1 and 0 Im matches; finite orders are never allow-listed.
- Worst certified eps^0 u_rel is 2.2588e-9 (raw|mu=mt), passing the 1e-3 release cut across all four charts.
- Chart FamId of M91e9140ee4, 18 masters (17 from the wave-5 bank, 1 newly banked in sector 227); minimum R valuation -1, maximum master order used at eps^+1 is +2.
- Stable ID 8920d1cc152a91c122af2ba3d12b5cf6 appears without numeric values only in dashboard/ (not_started) and in a compressed topology-routing fixture.

**D5525** (`c1f9d4bea745b05d2e921e8cfc7e456a`):

- Disposition: release_shared_pole_allowlist at eps^-2 Re ONLY (3 certified links, 12 per-chart entries): D5128 (6680c46f5d0ba08d6cc6270332f292ca, M196db5ca9a) in benchmarks/frontF-wave4-12graphs-m196db-m7eb6/results.json at 44.47 digits, same sign; D5233 (37895d6f4a554583e2b367f5d4c9b494, one-loop-products (T25 x T14)) in benchmarks/gg-nl0-one-loop-products-stage3-batchA-A2/fixtures/producer-frozen/out/release/batchA-values.json.gz at 13.00 digits, same sign; D5233 (37895d6f4a554583e2b367f5d4c9b494, one-loop-products (T25 x T14)) in benchmarks/gg-nl0-one-loop-products-stage3-batchA-A2/review/addendum-20261211/factor-coverage/values/archived/D5233.json at 14.66 digits, same sign. 0 eps^-1, 0 eps^0, 0 eps^+1 and 0 Im matches; finite orders are never allow-listed.
- Worst certified eps^0 u_rel is 8.8996e-11 (raw|mu2=1), passing the 1e-3 release cut across all four charts.
- Chart FamBeam of M91e9140ee4, 18 masters (17 from the wave-5 bank, 1 newly banked in sector 227); minimum R valuation -1, maximum master order used at eps^+1 is +2.
- Stable ID c1f9d4bea745b05d2e921e8cfc7e456a appears without numeric values only in dashboard/ (not_started) and in a compressed topology-routing fixture.

**D5642** (`6a9dc984dbfb7975c4e8ecbd244ffbda`):

- Disposition: release_shared_pole_allowlist at eps^-2 Re ONLY (2 certified links, 8 per-chart entries): D5572 (d19179285b07c7c305dad0ab193ce3dc, M196db5ca9a) in benchmarks/frontF-wave4-12graphs-m196db-m7eb6/results.json at 44.48 digits, same sign; D5618 (8733f358afe8a1d3c95a13397b510394, one-loop-products (T15 x T24)) in benchmarks/gg-nl0-one-loop-products-stage3-batchA-A2/fixtures/producer-frozen/out/release/batchA-values.json.gz at 12.99 digits, same sign. 0 eps^-1, 0 eps^0, 0 eps^+1 and 0 Im matches; finite orders are never allow-listed.
- Worst certified eps^0 u_rel is 3.2704e-8 (raw|mu=mt), passing the 1e-3 release cut across all four charts.
- Chart FamHeavy of M91e9140ee4, 18 masters (17 from the wave-5 bank, 1 newly banked in sector 227); minimum R valuation -1, maximum master order used at eps^+1 is +2.
- Stable ID 6a9dc984dbfb7975c4e8ecbd244ffbda appears without numeric values only in dashboard/ (not_started) and in a compressed topology-routing fixture.

**D5645** (`a9c9a2781a875ed77c4ef60e7719b7cc`):

- Disposition: release_shared_pole_allowlist at eps^-2 Re ONLY (2 certified links, 8 per-chart entries): D5578 (0df9de03c6eaa3a5e4cf2bb05325e80a, M196db5ca9a) in benchmarks/frontF-wave4-12graphs-m196db-m7eb6/results.json at 44.54 digits, same sign; D5592 (48214f2e1c781cf7a0c4763ac8a70dfc, one-loop-products (T13 x T26)) in benchmarks/gg-nl0-one-loop-products-stage3-batchA-A2/fixtures/producer-frozen/out/release/batchA-values.json.gz at 13.02 digits, same sign. 0 eps^-1, 0 eps^0, 0 eps^+1 and 0 Im matches; finite orders are never allow-listed.
- Worst certified eps^0 u_rel is 1.2861e-5 (exp|mu=mt), passing the 1e-3 release cut across all four charts.
- Chart FamBeamHeavy of M91e9140ee4, 18 masters (17 from the wave-5 bank, 1 newly banked in sector 227); minimum R valuation -1, maximum master order used at eps^+1 is +2.
- Stable ID a9c9a2781a875ed77c4ef60e7719b7cc appears without numeric values only in dashboard/ (not_started) and in a compressed topology-routing fixture.

## Allow-list (binding)

Binding: the only tolerated repository matches of this package's values are the pole-order matches listed in guard_allow_list_normalised (graph, order, part, file), which is the certified P4_allow_list reduced to its files; finite orders (eps^0, eps^+1) are never allow-listed.

| graph | partner | partner stable ID | partner family | order | part | same sign | digits | eps^0 sep / combined u_abs (min-max over charts) | file |
|---|---|---|---|---|---|---|---|---|---|
| D5403 | D5403/D5052 | `a0b01a72ef5a6b3946939986ffcd8dc2` | M196db5ca9a | eps^-2 | re | yes | 44.54 | 3.291e+5-1.539e+7 | `benchmarks/frontF-wave4-12graphs-m196db-m7eb6/results.json` |
| D5403 | D5403/D5245 | `8b937b1c49d2abffb0f6d448fef13258` | one-loop-products (T23 x T16) | eps^-2 | re | yes | 12.88 | 2.220e+8-6.778e+8 | `benchmarks/gg-nl0-one-loop-products-stage3-batchA-A2/fixtures/producer-frozen/out/release/batchA-values.json.gz` |
| D5525 | D5525/D5128 | `6680c46f5d0ba08d6cc6270332f292ca` | M196db5ca9a | eps^-2 | re | yes | 44.47 | 3.646e+5-2.798e+6 | `benchmarks/frontF-wave4-12graphs-m196db-m7eb6/results.json` |
| D5525 | D5525/D5233 | `37895d6f4a554583e2b367f5d4c9b494` | one-loop-products (T25 x T14) | eps^-2 | re | yes | 13.00 | 5.017e+7-1.412e+8 | `benchmarks/gg-nl0-one-loop-products-stage3-batchA-A2/fixtures/producer-frozen/out/release/batchA-values.json.gz` |
| D5525 | D5525/D5233 | `37895d6f4a554583e2b367f5d4c9b494` | one-loop-products (T25 x T14) | eps^-2 | re | yes | 14.66 | 1.640e+9-1.103e+11 | `benchmarks/gg-nl0-one-loop-products-stage3-batchA-A2/review/addendum-20261211/factor-coverage/values/archived/D5233.json` |
| D5642 | D5642/D5572 | `d19179285b07c7c305dad0ab193ce3dc` | M196db5ca9a | eps^-2 | re | yes | 44.48 | 3.632e+5-1.403e+7 | `benchmarks/frontF-wave4-12graphs-m196db-m7eb6/results.json` |
| D5642 | D5642/D5618 | `8733f358afe8a1d3c95a13397b510394` | one-loop-products (T15 x T24) | eps^-2 | re | yes | 12.99 | 3.808e+7-5.263e+7 | `benchmarks/gg-nl0-one-loop-products-stage3-batchA-A2/fixtures/producer-frozen/out/release/batchA-values.json.gz` |
| D5645 | D5645/D5578 | `0df9de03c6eaa3a5e4cf2bb05325e80a` | M196db5ca9a | eps^-2 | re | yes | 44.54 | 1.063e+5-2.583e+5 | `benchmarks/frontF-wave4-12graphs-m196db-m7eb6/results.json` |
| D5645 | D5645/D5592 | `48214f2e1c781cf7a0c4763ac8a70dfc` | one-loop-products (T13 x T26) | eps^-2 | re | yes | 13.02 | 1.425e+5-2.784e+5 | `benchmarks/gg-nl0-one-loop-products-stage3-batchA-A2/fixtures/producer-frozen/out/release/batchA-values.json.gz` |

Per-chart entries (each link holds in all four charts; 36 in total) are carried verbatim in `results.json` under `P4_allow_list`. No release-time additions were needed.

## Quantity and charts

signed Re and Im of 2 sum_{spins,colours} B^* M_G in GeV^-2, unaveraged, bare, 't Hooft-Veltman (D_s = D = 4 - 2 eps), Feynman gauge, g_s = y_t = 1; gauge dependent; not a channel total; no counterterms.

X = K (Im S, -Re S), K = 2/((16 pi^2)^2 m_t^2), S = sum_r R_r M_r in exp|mu=mt master units (e^{eps gamma_E} d^Dk/(i pi^{D/2}) per loop, m_t = 1). m_t = binary64(173.3) = 3048725841497293/17592186044416 GeV; L = ln(1/m_t^2):

| chart | relation |
|---|---|
| `exp\|mu=mt` | S |
| `raw\|mu=mt` | S e^{-2 gamma_E eps} |
| `exp\|mu2=1` | S e^{2 L eps} |
| `raw\|mu2=1` | S e^{(2L - 2 gamma_E) eps} |

Each entry gives `re`, `im` (the hkc_v2 contraction values, about 185 significant digits; their 41-digit roundings are the certified strings), `u_abs`, `u_abs_diagnostic_6sf`, `numerical_zero`, `u_rel` and `route_AB`.

## u_abs and zero flags

u_abs is the certified three-significant-digit outward bound, equal to the ceiling of u_abs_diagnostic_6sf, the hkc_v2 contraction's outward six-significant-digit u_abs (alias + |A-B| + digit floor per master, propagated, plus the route A / route B difference route_AB); numerical_zero = max(|Re|, |Im|) <= u_abs; u_rel = u_abs / max(|Re|, |Im|) on significant entries. Digits beyond u_abs are informational. The release audit confirms exact parity with the certified manifest and the producer result file, 0 shortfalls, 0 zero-flag mismatches and 0 zero-floor violations over all 160 chart x order entries, and 4-chart mu-scale / raw-exp transport closing far below the verifier tolerance.

## Independent certification checks

- hkc_v2 contraction reproduced bit-exactly from the pinned Laurent series and master bank; 220-digit Decimal re-contraction agrees to at least 184 digits.
- Fresh-prime residues (primes 900 and 901): 36,000 checked, 0 mismatches.
- hkc_v2 series witness: 936 exact coefficients, 0 mismatches.
- Negative controls: 20/20 primary (5 per graph) and 8/8 supplementary fired.
- Repository overlap at 7001575f (the base of this commit): 6,439 tracked blobs including compressed archives; only the 9 eps^-2 Re links listed above.

## Graphs

| graph | stable ID | chart | disposition | leading order | rel. u at eps^0 (exp\|mu=mt / raw\|mu=mt) | worst rel. u at eps^0 | allow-list links |
|---|---|---|---|---|---|---|---|
| D5403 | `8920d1cc152a91c122af2ba3d12b5cf6` | FamId | release_shared_pole_allowlist | eps^-2 | 2.235e-09 / 2.259e-09 | 2.259e-09 | 2 (8 per-chart) |
| D5525 | `c1f9d4bea745b05d2e921e8cfc7e456a` | FamBeam | release_shared_pole_allowlist | eps^-2 | 1.606e-11 / 2.340e-11 | 8.900e-11 | 3 (12 per-chart) |
| D5642 | `6a9dc984dbfb7975c4e8ecbd244ffbda` | FamHeavy | release_shared_pole_allowlist | eps^-2 | 3.254e-08 / 3.270e-08 | 3.270e-08 | 2 (8 per-chart) |
| D5645 | `a9c9a2781a875ed77c4ef60e7719b7cc` | FamBeamHeavy | release_shared_pole_allowlist | eps^-2 | 1.286e-05 / 1.262e-05 | 1.286e-05 | 2 (8 per-chart) |

## Dashboard move

To be applied by the dashboard steward from `catalogue_entries.json`, after the pending move of `benchmarks/m9ffb-fambeam-10graphs`; not by this commit: **4 x `not_started -> complete (release with label)`**.

- public two-loop coverage: **2,920 -> 2,924 / 4,482 (65.2%)**; open **1,562 -> 1,558**
- `gg-two_loop_born-0` **1,945 -> 1,949 / 3,313**; `qqbar-two_loop_born-0` **445 -> 445 / 639** (unchanged)
- n_l^1 530 / 530: unchanged
- M91e9140ee4 (all cells): 20 -> 24 / 40 public
- every graph is `not_started` at the base revision; key: the composite **(stable_id, cell)**

| cell / family | dashboard n_l^0 graphs | public before | this package | public after | open after |
|---|---|---|---|---|---|
| gg-two_loop_born-0/M91e9140ee4 | 40 | 20 | 4 | 24 | 16 |

## Verification

`python3 verify.py` (standard library only, offline, no local paths) checks the pins (file and input SHA-256), schema, credits and verdict, exact stable IDs, integral charts and counts, the excluded and withheld records, the 6 shared and the per-graph standing labels (results, manifest and README), the certified allow-list (verbatim) and its normalised guard form, value digests and format, the certified outward u_abs and zero flags, the pinned leading orders and exact zeros, the 4-chart mu-scale and raw/exp transport (Euler gamma computed in-script), 12-digit intra-package collisions, a repository guard over other benchmark value tables and the allow-listed partner files (any 12-digit agreement fails unless it is listed for that graph, order, part and file), and text hygiene. `python3 verify.py --list-negative-controls` (or `--list-injects`) lists the named controls; `--negative-control NAME` (or `--inject NAME`) applies one in memory and exits 1 when it is detected, as required (2 for an unknown name); `--all-negative-controls` (or `--inject all`) runs them all.
