# M8fe7e9b8b1 FamHeavy: gg D3656 (zero overlap) and D1276 (shared eps^-2 Re pole allow-listed)

Bare single-graph full SU(3) Born interferences of **2** two-loop n_l^0 gg graphs, **D3656** and **D1276** of the integral family **M8fe7e9b8b1** (chart FamHeavy, cell `gg-two_loop_born-0`), at the archived 500 GeV event, orders eps^-8..eps^+1 in 4 charts (family 64 -> 66 / 98 public). Produced by **Claude Opus 5.5** and certified in fresh context, cross-model, by **Gemini 4 Neon**: **2/2 certified: 1 release_zero_overlap (D3656), 1 release_shared_pole_allowlist (D1276), 0 withhold**. Public two-loop count **2,905 -> 2,907 / 4,482 (64.9%)**; `gg-two_loop_born-0` **1,932 -> 1,934 / 3,313**; `qqbar-two_loop_born-0` **443 -> 443 / 639** (unchanged); n_l^1 530 / 530 unchanged; open **1,577 -> 1,575**.

## failed_or_unmet_first

Release steward (Claude Opus 5.5):

- Mixed disposition: D3656 is release_zero_overlap (0 repository matches at 12 or more digits at any order, chart or part); D1276 is release_shared_pole_allowlist at eps^-2 Re ONLY (0 eps^-1, 0 eps^0, 0 eps^+1 and 0 Im matches). D1276 shares its real double pole with 20 certified allow-list links (80 per-chart entries): two exact same-sign partners at 38.70 and 38.83 digits, D1285 (751cb8d8e8ecf1c4d8acab2936570247, M6df38ffde1) and D1286 (0408b79e8eaeb00c229cb9fd4d89b683, M18f5b86037), both in benchmarks/symanzik-wave5-15graphs-shared-pole-incl-d196-d331/results.json (eps^0 separated by at least 3.146e+4 x the combined u_abs), plus 18 legacy universal-double-pole links at 13.00-15.33 digits (D0146, D0147, D0796, D0073, D0336; some opposite in sign) across 11 earlier benchmark files. Finite orders (eps^0, eps^+1) are never shared and never allow-listed.
- Overlap scan: the certification scanned all 6,407 tracked blobs (4716 plain, 1682 gzip, 9 xz; 2,641,739,940 bytes decoded, 0 read errors; synthetic and real positive controls fired) at 72118403, which is exactly the base of this commit, so no release-time re-scan or allow-list addition was needed: 440 resolved token matches, all eps^-2 Re of D1276 and inside the certified allow-list; 0 finite matches; 0 numerical-zero-order matches; 0 cross-graph collisions. The verifier's repository guard re-checks every benchmark value table and every allow-listed partner file at 12 digits.
- Precision: eps^0 u_rel (max over the four charts) is 1.4923e-04 for D3656 and 2.8708e-05 for D1276, worst chart raw|mu2=1; far below the 1e-3 release cut. All 80 chart x order entries (eps^-8..+1) carry the certified strict three-significant-digit outward u_abs and zero flags (0 shortfalls, 0 tightness diffs, 0 zero-floor violations; 16 exact-zero entries carry u_abs = 0).
- The two graphs are pairwise distinct: no value of one lies within the combined u_abs of the other at any chart, order or part (max agreement 0.25 digits at any genuine order; eps^0 separated by 2.345e+3 x the combined u_abs).
- Scope: single archived 500 GeV point; single numerator exporter; fresh primes 900 and 901 share the RustRed reduction checkpoint (no independent IBP solver); single RustFlow engine; no master bank shipped; one producer (Claude Opus 5.5) with fresh-context cross-model certification (Gemini 4 Neon), no second independent production of these two graphs.
- Certifier strings carried with worker tags, internal role codes and internal workspace directory names removed (meaning unchanged): 3 strings reworded; the certified allow-list block is carried with that rewording only, and its SHA-256 is pinned in verify.py.
- Dashboard not updated by this commit (by design): 2 pending moves for the dashboard steward; public two-loop 2,905 -> 2,907 / 4,482 (64.9%), open 1,577 -> 1,575.

Fresh-context cross-model certification, Gemini 4 Neon (one certification covers D3656, D1276 and D3447), failed_or_unmet_first restated for the public record:

- G0 brief-pin transcription mismatch on Batch B milestone JSON (action for release steward before Batch B publication): the brief pinned the Batch B producer milestone JSON as 1b858f67a1bb56a03d31bf0304ca5df638a2c8ac1c2bd393717f3e7265a61608, whereas the file on disk has SHA-256 1b858f67a1bb56a0c3d1bf0304ca5df638a2c8ac1c2bd393717f3e7265a61608. The difference is strictly confined to hex indices 16-18 (3d3 vs c3d; 61/64 identical hex nibbles at identical positions, ruling out file modification), file mtime (2026-12-14T16:56:51Z) equals internal utc, its canonical content_sha256 (83a1d48d6c615bab3dabf1ae9bb7cc53ec83179d8bcd62be956be66d9419910a) verifies, and its internal sha256_manifest binds both value-bearing Batch B result JSONs (acac57056339... and a89f40dc3b11...) which match the brief's pinned hashes 64/64. All 7 other pinned files (hkc_v2, Batch A milestone, and all 5 result JSONs) match 64/64. Acknowledge the corrected Batch B milestone SHA-256 before releasing D3447.
- Shared-pole allowlist dispositions (1 release_zero_overlap, 2 release_shared_pole_allowlist, 0 withhold) and newly landed live-HEAD partners missed by Batch A's earlier fc30cbbc scan: D3656 (M8fe7e9b8b1, FamHeavy) is strictly release_zero_overlap (0 hits at >= 16 digits and 0 hits at 12-16 digits across all 6,407 tracked blobs at live HEAD 72118403). D1276 (M8fe7e9b8b1, FamHeavy) is release_shared_pole_allowlist at eps^-2 Re ONLY (0 eps^-1, 0 eps^0, 0 eps^+1, 0 Im hits): commit d8bb35a landed after Batch A's fc30cbbc scan and introduced two exact >= 16-digit same-sign eps^-2 Re partners in benchmarks/symanzik-wave5-15graphs-shared-pole-incl-d196-d331/results.json — D1285 (751cb8d8e8ecf1c4d8acab2936570247, M6df38ffde1, 38.70 digits, eps^0 separated by 4.730e+4-3.899e+6 combined u_abs) and D1286 (0408b79e8eaeb00c229cb9fd4d89b683, M18f5b86037, 38.83 digits, eps^0 separated by 3.146e+4-8.138e+5 combined u_abs) — alongside 18 earlier 12-16-digit (13.00-15.33 digits) eps^-2 Re universal-double-pole links (D0146, D0147, D0796, D0073, D0336) across 11 legacy benchmark files (20 allowlist links / 80 per-chart entries total). D3447 (M5a08cd7164, FamBeam) is release_shared_pole_allowlist at eps^-2 Re (28.13 digits) and eps^-1 Re (27.62-28.08 digits) ONLY (0 eps^0, 0 eps^+1, 0 Im hits), matching same-family crossing partner D3427 (f5a725d581894f040c8f87f744f74c11) in benchmarks/frontC-wave1-15graphs-m5a08-m477/results.json (2 allowlist links / 8 per-chart entries total); after precision rescue, D3447 and D3427 are cleanly separated across all four charts (eps^0 by 1.027e+2-2.791e+5 combined u_abs; eps^+1 by 5.803e+2-4.766e+5 combined u_abs). Zero finite (eps^0, eps^+1) hits and zero cross-graph collisions among {D3656, D1276, D3447}. Finite orders are never allow-listed.
- Master-bank provenance, analytic closed-form, and serialization disclosures (non-blocking): 0 binary64-corrupted bank files consumed and 0 binary64 truncation signatures across all 84/84 consumed masters (84/84 exact rational canonical Symanzik (U,F) identities; 34 unique upstream files SHA-verified; 22/22 factorizable T1xT1, T1xB, and BxB masters analytically verified in 140-digit Decimal within stored alias bounds). (a) D3447 masters 20 and 31 (T1 x B(-1.760127; 0, 1) and T1 x B(0.520263; 1, 1)) trace through <bank-dir> and <bank-dir> to uncorrupted 40-digit raw RustFlow sector outputs originally imported from <bank-dir> (not the binary64-corrupted out/bank_*.json); independent closed-form checks verify both to 40 full decimal digits (4.545e-40 and 4.783e-40). (b) On four D3447 masters from <bank-dir> (masters 20, 28, 29, 30), serialized route-B strings are rounded to 32 digits (master 20) or 20 digits (masters 28-30) while stored abs_AB_log10 (-77.0..-77.8) reflects the pre-serialization raw route difference; hkc_v2 evaluates route_AB = |X_A - X_B| directly on the serialized strings so the ~1e-20 rounding is strictly included in u_abs (8 orders of magnitude below D3447 u_abs). (c) Earlier M5a08cd7164 FamId bank-level disclosure (3 tadpole x on-shell bubble(0, m_t; q^2=m_t^2) masters deviating 1.735e-44 at eps^+3): D3447 (FamBeam) consumes 0 of those 3 on-shell masters (exact propagated impact 0). D3447 masters 21, 26, 27 (d64830513efc2c83) are space-like T1 x B(-2.731040; 0, 1) upgraded to 16 verified digits and analytically verified to 1.649e-33. (d) D3447 double-tadpole masters 32, 33 (565bffb6683966ed, analytically verified to 6.530e-139) carry conservative conflict-capped effective_digits = 16.45 (vs verified_digits = 187). (e) Minor Batch B producer reporting notes (zero impact on certified values): the Batch B milestone labeled 2.73e-24 as max_abs_diff vs GPT 6.3 Astra, whereas independent re-check shows 2.730e-24 is max |Delta|/(u_prod + u_astra) (exp|mu=mt eps^+1 Re) and raw max_abs_diff is 4.863e-32 (raw|mu2=1 eps^+1 Re, >= 25.50 agreeing digits across all genuine orders); mask 184 (mass vs GPT 6.3 Astra FamBeam bank) agrees to 5.833e-37 max across eps^-4..+3 (not 1e-46..1e-52), and mask 248 (propagator+s) is bit-identical (0 diff).
- Non-value-bearing stable-ID occurrences outside dashboard/: all 3 stable IDs appear in the compressed non-value-bearing propagator topology-routing fixture benchmarks/gg-factorized-top-current/fixtures/<routing-fixture>.json.gz, and D3447's stable ID appears in benchmarks/frontC-wave1-15graphs-m5a08-m477/verify.py as a withholding-exclusion assertion (zero numeric amplitude values in either). All 3 graphs remain not_started in dashboard/remaining/gg-two_loop_born-0-items.jsonl and dashboard/data.json at live HEAD 72118403.
- Scope and provenance limits: single archived500 phase-space point (m_t = binary64(173.3) GeV; uncertainties exclude upstream binary64 kinematic rounding); single numerator exporter; stored fresh primes 900 and 901 (47,080 residues checked, 0 mismatches) share the RustRed reduction checkpoint (no independent IBP solver); single pure-HEPKit RustFlow engine (fits A and B are two regulator fits of one engine; pre-built hkc_v2 links Symbolica with transitive rug symbols, zero direct rug calls); master reads restricted to certified window eps^-4..+3. Zero outward-rounding shortfalls (0/120 chart x order entries = 0/240 components), zero tightness diffs, and zero zero-floor violations.
- Certifier bookkeeping disclosure: zero Cargo builds, zero SLURM commands, zero file deletions, 0.00 CHF, pinned strictly to cores 376-383. Three minor first-pass script adjustments (G0 cfg lines lookup, G1 points-merge and diagnostic-zero transport threshold, G3 legacy-schema/token resolution, plus clean G1 regeneration; <= 15 CPU-s combined) are booked explicitly in total charged CPU (<= 140 CPU-s vs 1,500 CPU-s hard cap).

Producer, failed_or_unmet_first restated for the public record:

- Producer (Claude Opus 5.5, bank-5 harvest): yielded these 2 graphs only, well short of the targeted closure of further M8266, M4034, M8fb58dae75 and Mdf3db61ab0 graphs (stopped on uncancelled small-scale endpoint terms and stalled sub-sector reductions); 4 negative controls per graph were implemented in the producer harness (the certification re-ran 5/5 per graph).

## Credits and authorization

- Production (authoritative values): **Claude Opus 5.5** (authoritative values: bank-5 harvest, RustRed reductions, RustFlow master banks with exact Symanzik (U,F) reuse, hkc_v2 contraction with licensed Symbolica)
- Fresh-context cross-model certification: **Gemini 4 Neon** (fresh-context cross-model certification at 72118403: 2/2 certified: 1 release_zero_overlap (D3656), 1 release_shared_pole_allowlist (D1276), 0 withhold)
- Release packaging and the release-time audits (value parity with the certified manifest and the producer results, certified outward u_abs over eps^-8..+1, chart transport, self-contained verifier with repository guard and negative controls): **Claude Opus 5.5**.
- AUTHORIZED for public benchmark release by the fresh-context cross-model certification of Gemini 4 Neon (2/2 certified: 1 release_zero_overlap (D3656), 1 release_shared_pole_allowlist (D1276), 0 withhold), with the certified allow-list and all 5 shared and 6 per-graph standing labels carried verbatim (up to the disclosed rewording).

## Standing labels (required on every graph, verbatim)

1. Cross-model provenance & credits: produced by Claude Opus 5.5 (Batch A M8fe7e9b8b1 D3656/D1276 and Batch B M5a08cd7164 D3447 precision rescue; D3447 additionally cross-checked against GPT 6.3 Astra's earlier D3447 contraction to 4.863e-32 max abs diff, max |Delta|/(u_A+u_B) = 2.730e-24, >= 25.50 genuine agreeing digits) and independently certified in fresh context by Gemini 4 Neon (pure HEPKit hkc_v2 + 220-digit Python Decimal arithmetic audit, zero Cargo builds, zero bespoke physics solvers).
2. Bare, gauge-dependent single-graph full SU(3) Born interference 2 sum_{spins,colours} B^* M_G in GeV^-2 at archived500 only (m_t = binary64(173.3) GeV, unit couplings g_s = y_t = 1, 't Hooft-Veltman D_s = D = 4 - 2 eps, Feynman gauge). No channel totals, counterterms, or other kinematic points; uncertainties exclude upstream binary64 kinematic rounding.
3. One numerator exporter; stored fresh primes 900 and 901 (D3656: 14,500; D1276: 13,200; D3447: 19,380; 47,080 total checked, 0 mismatches) share the RustRed reduction checkpoint; no independent IBP solver.
4. Single pure-HEPKit RustFlow engine (0 binary64-corrupted bank files consumed; 84/84 masters verified under exact rational canonical Symanzik (U,F) identities across 34 SHA-verified upstream files; 22/22 factorizable T1xT1, T1xB, and BxB masters independently verified analytically in 140-digit Decimal within stored alias bounds). Fits A and B are two regulator fits of one engine; pre-built hkc_v2 links Symbolica with transitive rug symbols (zero direct rug calls). No master bank is shipped in public benchmark packages (provenance digests only).
5. Published orders eps^-8..+1 in all four charts (exp|mu=mt, raw|mu=mt, exp|mu2=1, raw|mu2=1). Master reads are restricted to the certified window eps^-4..+3 (max master order used at eps^+1 is +3 for D3656/D1276 with R valuation -2, and +2 for D3447 with R valuation -1). Keep strict three-significant-digit outward-rounded u_abs and numerical_zero flags across all 120 chart x order entries (0/120 shortfalls, 0/120 tightness diffs, 0/120 zero-floor violations). Digits beyond u_abs are informational; entries flagged numerical_zero carry no physical precision.

## Per-graph standing labels (verbatim)

**D3656** (`c47c7b0a87a754cb57ef799004083a12`):

- Disposition: release_zero_overlap. Zero repository-wide overlaps at >= 16 digits AND at 12-16 digits across all 6,407 tracked blobs at live HEAD 72118403 (0 finite hits, 0 pole hits, 0 cross-graph collisions).
- Worst certified eps^0 u_rel is 1.4923e-4 (raw|mu2=1) and 4.8170e-7 (exp|mu=mt), passing the 1e-3 release cut across all four charts.
- Stable ID c47c7b0a87a754cb57ef799004083a12 appears without numeric values only in dashboard/ (not_started) and benchmarks/gg-factorized-top-current/fixtures/<routing-fixture>.json.gz.

**D1276** (`40dd6b987aca3b168d3123fbc489a36d`):

- Disposition: release_shared_pole_allowlist (eps^-2 Re ONLY; 0 eps^-1, 0 eps^0, 0 eps^+1, 0 Im hits). Disclose all 20 listed allowlist links (80 per-chart entries): two exact >= 16-digit same-sign eps^-2 Re partners in benchmarks/symanzik-wave5-15graphs-shared-pole-incl-d196-d331/results.json (D1285 751cb8d8e8ecf1c4d8acab2936570247 at 38.70 digits and D1286 0408b79e8eaeb00c229cb9fd4d89b683 at 38.83 digits; eps^0 cleanly separated by >= 3.146e+4 combined u_abs), plus 18 legacy 12-16-digit (13.00-15.33 digits) universal-double-pole links (D0146, D0147, D0796, D0073, D0336) across 11 earlier benchmark files. Finite orders (eps^0, eps^+1) are never allow-listed.
- Worst certified eps^0 u_rel is 2.8708e-5 (raw|mu2=1) and 2.4083e-7 (exp|mu=mt), passing the 1e-3 release cut across all four charts.
- Stable ID 40dd6b987aca3b168d3123fbc489a36d appears without numeric values only in dashboard/ (not_started) and benchmarks/gg-factorized-top-current/fixtures/<routing-fixture>.json.gz.

## Allow-list (binding)

Binding: the only tolerated repository matches of this package's values are the pole-order matches listed in guard_allow_list_normalised (graph, order, part, file), which is the certified P4_allow_list reduced to its files; finite orders (eps^0, eps^+1) are never allow-listed.

| graph | partner | partner stable ID | partner family / cell | order | part | same sign | digits | min eps^0 sep / combined u_abs | file |
|---|---|---|---|---|---|---|---|---|---|
| D1276 | D1276/D0146 | `c90e690592c8378833d3111af91ea157` | - / gg-two_loop_born-1 | eps^-2 | re | no | 14.2-14.72 | - | `benchmarks/bubble-wp3-d0431-d0432-long-total/fixtures/inputs/nl0-evaluations.json.gz` |
| D1276 | D1276/D0147 | `2b7be0dc6415dfc0eed4938fcd4eb537` | - / gg-two_loop_born-1 | eps^-2 | re | no | 13.97-14.77 | - | `benchmarks/bubble-wp3-d0431-d0432-long-total/fixtures/inputs/nl0-evaluations.json.gz` |
| D1276 | D1276/D0796 | `878c8a8be87d401c19241fd82b7bf3d1` | - / gg-two_loop_born-0 | eps^-2 | re | no | 13.0-13.01 | - | `benchmarks/gg-nl0-one-loop-products-stage2/fixtures/values.json.gz` |
| D1276 | D1276/D0146 | `c90e690592c8378833d3111af91ea157` | - / gg-two_loop_born-1 | eps^-2 | re | no | 13.58-15.19 | - | `benchmarks/gg-topside6-wp5-top6-precision-upgrade/results.json` |
| D1276 | D1276/D0147 | `2b7be0dc6415dfc0eed4938fcd4eb537` | - / gg-two_loop_born-1 | eps^-2 | re | no | 13.63-15.19 | - | `benchmarks/gg-topside6-wp5-top6-precision-upgrade/results.json` |
| D1276 | D1276/D0073 | `58776b6308c3dbdcb2dc9f30575e708d` | - / gg-two_loop_born-1 | eps^-2 | re | no | 14.26-14.26 | - | `benchmarks/massless-host-bubble-insertions/results.json` |
| D1276 | D1276/D0146 | `c90e690592c8378833d3111af91ea157` | - / gg-two_loop_born-1 | eps^-2 | re | no | 14.2-14.72 | - | `benchmarks/nl0-bubble-insertions-massive-hosts/fixtures/evaluations.json` |
| D1276 | D1276/D0147 | `2b7be0dc6415dfc0eed4938fcd4eb537` | - / gg-two_loop_born-1 | eps^-2 | re | no | 13.97-14.77 | - | `benchmarks/nl0-bubble-insertions-massive-hosts/fixtures/evaluations.json` |
| D1276 | D1276/D0336 | `756b08840beba805e21bf27a338f89a4` | - / gg-two_loop_born-0 | eps^-2 | re | yes | 13.94-13.94 | - | `benchmarks/nl0-bubble-insertions-massive-hosts/results-pilot.json` |
| D1276 | D1276/D0073 | `58776b6308c3dbdcb2dc9f30575e708d` | - / gg-two_loop_born-1 | eps^-2 | re | no | 14.26-14.26 | - | `benchmarks/qqbar-nl0-wp6-pentagon-bubbles/producer/runs/v5/massless-host-results-c4f8872.json.gz` |
| D1276 | D1276/D0146 | `c90e690592c8378833d3111af91ea157` | - / gg-two_loop_born-1 | eps^-2 | re | no | 14.4-14.4 | - | `benchmarks/qqbar-topside-three-gluon-six/fixtures/gg-reference-dependence.json` |
| D1276 | D1276/D0147 | `2b7be0dc6415dfc0eed4938fcd4eb537` | - / gg-two_loop_born-1 | eps^-2 | re | no | 14.42-14.42 | - | `benchmarks/qqbar-topside-three-gluon-six/fixtures/gg-reference-dependence.json` |
| D1276 | D1276/D0146 | `c90e690592c8378833d3111af91ea157` | - / gg-two_loop_born-1 | eps^-2 | re | no | 14.4-14.67 | - | `benchmarks/qqbar-topside-three-gluon-six/fixtures/independent-values.json` |
| D1276 | D1276/D0147 | `2b7be0dc6415dfc0eed4938fcd4eb537` | - / gg-two_loop_born-1 | eps^-2 | re | no | 14.42-15.33 | - | `benchmarks/qqbar-topside-three-gluon-six/fixtures/independent-values.json` |
| D1276 | D1276/D0146 | `c90e690592c8378833d3111af91ea157` | - / gg-two_loop_born-1 | eps^-2 | re | no | 13.58-14.2 | - | `benchmarks/qqbar-topside-three-gluon-six/fixtures/producer-values.json` |
| D1276 | D1276/D0147 | `2b7be0dc6415dfc0eed4938fcd4eb537` | - / gg-two_loop_born-1 | eps^-2 | re | no | 13.63-13.97 | - | `benchmarks/qqbar-topside-three-gluon-six/fixtures/producer-values.json` |
| D1276 | D1276/D0146 | `c90e690592c8378833d3111af91ea157` | - / gg-two_loop_born-1 | eps^-2 | re | no | 13.58-14.2 | - | `benchmarks/qqbar-topside-three-gluon-six/results.json` |
| D1276 | D1276/D0147 | `2b7be0dc6415dfc0eed4938fcd4eb537` | - / gg-two_loop_born-1 | eps^-2 | re | no | 13.63-13.97 | - | `benchmarks/qqbar-topside-three-gluon-six/results.json` |
| D1276 | D1276/D1285 | `751cb8d8e8ecf1c4d8acab2936570247` | M6df38ffde1 / gg-two_loop_born-0 | eps^-2 | re | yes | 38.7-38.7 | 4.730e+4 | `benchmarks/symanzik-wave5-15graphs-shared-pole-incl-d196-d331/results.json` |
| D1276 | D1276/D1286 | `0408b79e8eaeb00c229cb9fd4d89b683` | M18f5b86037 / gg-two_loop_born-0 | eps^-2 | re | yes | 38.83-38.83 | 3.146e+4 | `benchmarks/symanzik-wave5-15graphs-shared-pole-incl-d196-d331/results.json` |

Per-chart entries (each link holds in all four charts) are carried verbatim in `results.json` under `P4_allow_list`. No release-time additions were needed.

## Quantity and charts

signed Re and Im of 2 sum_{spins,colours} B^* M_G in GeV^-2, unaveraged, bare, 't Hooft-Veltman (D_s = D = 4 - 2 eps), Feynman gauge, g_s = y_t = 1; gauge dependent; not a channel total; no counterterms.

X = K (Im S, -Re S), K = 2/((16 pi^2)^2 m_t^2), S = sum_r R_r M_r in exp|mu=mt master units (e^{eps gamma_E} d^Dk/(i pi^{D/2}) per loop, m_t = 1). m_t = binary64(173.3) = 3048725841497293/17592186044416 GeV; L = ln(1/m_t^2):

| chart | relation |
|---|---|
| `exp\|mu=mt` | S |
| `raw\|mu=mt` | S e^{-2 gamma_E eps} |
| `exp\|mu2=1` | S e^{2 L eps} |
| `raw\|mu2=1` | S e^{(2L - 2 gamma_E) eps} |

Each entry gives `re`, `im` (verbatim from the certified manifest, about 185 significant digits), `u_abs`, `u_abs_diagnostic_6sf`, `numerical_zero`, `u_rel` and `route_AB`.

## u_abs and zero flags

u_abs is the certified three-significant-digit outward bound (u_abs_outward_3sig_eps_m8_p1 of the certified manifest), never below the certified diagnostic u_abs (u_abs_diagnostic_6sf, its outward six-significant-digit print); numerical_zero = max(|Re|, |Im|) <= u_abs; u_rel = u_abs / max(|Re|, |Im|) on significant entries. Digits beyond u_abs are informational. The release audit confirms exact value parity with the certified manifest and the producer result files, 0 shortfalls, 0 zero-flag mismatches and 0 zero-floor violations over all 80 chart x order entries, and 4-chart mu-scale / raw-exp transport closing far below the verifier tolerance.

## Graphs

| graph | stable ID | chart | disposition | leading order | rel. u at eps^0 (exp\|mu=mt / raw\|mu2=1) | worst rel. u at eps^0 | allow-list links |
|---|---|---|---|---|---|---|---|
| D3656 | `c47c7b0a87a754cb57ef799004083a12` | FamHeavy | release_zero_overlap | eps^-1 | 4.817e-07 / 1.492e-04 | 1.492e-04 | 0 (0 per-chart) |
| D1276 | `40dd6b987aca3b168d3123fbc489a36d` | FamHeavy | release_shared_pole_allowlist | eps^-2 | 2.407e-07 / 2.871e-05 | 2.871e-05 | 20 (80 per-chart) |

## Dashboard move

To be applied by the dashboard steward from `catalogue_entries.json`; not by this commit: **2 x `not_started -> complete (release with label)`**.

- public two-loop coverage: **2,905 -> 2,907 / 4,482 (64.9%)**; open **1,577 -> 1,575**
- `gg-two_loop_born-0` **1,932 -> 1,934 / 3,313**; `qqbar-two_loop_born-0` **443 -> 443 / 639** (unchanged)
- n_l^1 530 / 530: unchanged
- every graph is `not_started` at the base revision; key: the composite **(stable_id, cell)**

| cell / family | dashboard n_l^0 graphs | public before | this package | public after | open after |
|---|---|---|---|---|---|
| gg-two_loop_born-0/M8fe7e9b8b1 | 98 | 64 | 2 | 66 | 32 |

## Verification

`python3 verify.py` (standard library only, offline, no local paths) checks the pins (file and input SHA-256), schema, credits and verdict, exact stable IDs, integral charts and counts, the excluded and withheld records, the 5 shared and the per-graph standing labels (results, manifest and README), the certified allow-list (verbatim) and its normalised guard form, value digests and format, the certified outward u_abs and zero flags, the pinned leading orders and exact zeros, the 4-chart mu-scale and raw/exp transport (Euler gamma computed in-script), 12-digit intra-package collisions, a repository guard over other benchmark value tables and the allow-listed partner files (any 12-digit agreement fails unless it is listed for that graph, order, part and file), and text hygiene. `python3 verify.py --list-negative-controls` (or `--list-injects`) lists the named controls; `--negative-control NAME` (or `--inject NAME`) applies one in memory and exits 1 when it is detected, as required (2 for an unknown name); `--all-negative-controls` (or `--inject all`) runs them all.
