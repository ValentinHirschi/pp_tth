# bank9 M57ae364f57 and M1419379e1b: q qbar D608, D618, D611, D619 and gg D2694, D2687, D2695 (zero overlap)

Bare single-graph full SU(3) Born interferences of **7** two-loop n_l^0 graphs: **q qbar D608, D618, D611, D619** in `qqbar-two_loop_born-0` and **gg D2694, D2687, D2695** in `gg-two_loop_born-0`, from the integral families **M57ae364f57** (90 -> 93 / 144 public) and **M1419379e1b** (8 -> 12 / 32 public), at the archived 500 GeV event, orders eps^-8..eps^+1 in 4 charts. Produced by **Claude Opus 5.5** and certified in fresh context, cross-model, by **Gemini 4 Neon**: **7/7 certified: 7 release_zero_overlap (qqbar D608, D618, D611, D619; gg D2694, D2687, D2695), 0 release_shared_pole_allowlist, 0 withhold**. Public two-loop count **2,928 -> 2,935 / 4,482 (65.5%)**; `gg-two_loop_born-0` **1,951 -> 1,954 / 3,313**; `qqbar-two_loop_born-0` **447 -> 451 / 639**; n_l^1 530 / 530 unchanged; open **1,554 -> 1,547**; q qbar leading N_c^2 stays 196 / 214 (91.6%).

The quoted u_abs is the numerical agreement of two regulator fits of one engine at one kinematic point. It is not a physical precision, and no physical sum is formed here.

## failed_or_unmet_first

Release steward (Claude Opus 5.5):

- Zero overlap: all 7 graphs are release_zero_overlap (fresh-context cross-model certification by Gemini 4 Neon). The certification scanned all 6,456 tracked blobs (4804 plain, 1683 gzip, 9 xz, 0 bz2; 2,655,938,835 bytes decoded, 0 read errors; synthetic and real positive controls fired) at 6d9abe0c. The release base 51f0dacf adds two commits after that scan (the n_l^1 double-virtual package and the v65 dashboard record, 15 files); a release-time scan of those 15 blobs found 0 matches at 12 significant digits (0 mantissa-only), with its positive control firing. Intra-batch: 0 coincidences in all 21 pairs (closest 4.940e+04 x combined u_abs); 0 overlaps against the released bank8 siblings in 28 pairs (closest 5.824e+04). See overlap_audit.json.
- Precision is numerical fit agreement, not physical precision: u_abs bounds the agreement of two regulator fits of one RustFlow engine (plus contraction rounding) at a single kinematic point. The 10 fresh masters of this release (sectors M57ae 155 and M14193 103, 2 + 2 + 3 + 3 keys) are non-factorizable and come from that single engine; there is no independent IBP extraction (fresh primes 900 and 901 share the RustRed reduction checkpoint) and no second evaluation of these masters. eps^0 u_rel (max over four charts) D608 5.3620e-07, D618 6.5697e-07, D611 2.6574e-08, D619 1.6288e-08, D2694 6.7623e-07, D2687 8.6756e-08, D2695 4.7428e-08.
- q qbar leading N_c^2: all four q qbar graphs lie strictly OUTSIDE the 214-graph leading-N_c^2 set (exact stable-ID join; exact SU(N) colour factor CF^2 - (1/2) CF CA = -1/4 + 1/(4 N^2): N^2 coefficient 0, SU(3) value -2/9). No leading-colour advancement: 196 / 214 (91.6%) unchanged.
- No physical sums: these are bare single-graph Born interferences. No channel total, no counterterm, no IR subtraction and no physical cross section is formed from them here.
- Non-applicable control: all 7 graphs have min_R_valuation = -1, so the highest master order read at eps^+1 is +2 <= +3 and the order+4 mutation (overrun) control is not applicable (n/a). All applicable controls fired.
- D2694 reconciliation: the producer's first probe of D2694 used a points file missing the string field d and stopped with exit 101 (src/main.rs:185); the certification reproduced the stop and then probed the pinned wave-4 points file (d present): 9,744 residues, 0 mismatches, with identical reduction inputs across four copies. The published values come from the successful pinned source.
- Production cost (certified reconciliation): 11 bank9 chart-sector jobs used 41,487.8 CPU-s (4 completed 38,267.5; 2 zero-sample stopped 3,079.0; 5 failed fast 141.3), plus 529.3 CPU-s scheduler self-time and 941.4 CPU-s auxiliary work. The auxiliary figure is 341.4 CPU-s logged plus an explicit 600.0 CPU-s allowance for unlogged overhead, so the logged total is 42,358.523 CPU-s and the reported total 42,958.5 CPU-s includes the 600 CPU-s allowance (reconciled to 0.023 CPU-s; task cap 72,000 CPU-s). The 4 completed jobs produced the 10 fresh masters of this release; the other 7 jobs produced nothing that is released here. The certification itself charged at most 1,050.86 CPU-s; release packaging is separate and small.
- Storage-guard correction: the producer's note gave the free-space range as 493.6-503.6 GiB; the certified free-space trace spans 493.62-516.47 GiB (13 samples, all above the 400 GiB guard). Only the stated range was stale; no guard was crossed.
- Error rounding: the producer's normalisation added +1e-10 to log10 of the alias and route-difference magnitudes before the outward rounding; the certification's independent normalisation without that bump gives bit-identical three-significant-digit outward u_abs in 280/280 entries. Every published u_abs is the three-significant-digit ceiling of max(hkc_v2 u_abs, independent u_abs) (280/280); round-to-nearest would lower u_abs in 100 of 280 entries, so the outward (ceiling) rounding is binding there and the verifier rejects a nearest-rounded table.
- Chart-swap controls: the certification's real FamId <-> FamHeavy chart swaps shift the results by 3.415e+6..2.023e+8 x u_abs; at release time the same-family, same-cell chart partners (D608/D618, D611/D619, D2687/D2695) differ by at least 4.940e+04 x the combined u_abs at eps^-2..+1, and the verifier's chart_swap negative control (exchanging a pair's value tables) is detected.
- Scope: single archived 500 GeV point; single numerator exporter; single RustFlow engine; single contraction engine (hkc_v2); no master bank shipped; one producer (Claude Opus 5.5) and one fresh-context cross-model certification (Gemini 4 Neon), no second independent production. Reviewer limits: analytic closed-form checks cover only the 6 unique factorizable T1xT1 / T1xB masters; 7 other factorizable and 45 non-factorizable masters (including the 10 fresh ones) rest on dual-fit agreement, raw/exp parity and exact Symanzik / Gram / rank checks. The release steward re-derived values, rounding, zero flags, transport, pairs, siblings and the delta scan from the pinned records but did not recompute any master or reduction.
- Certifier strings carried with internal workspace names, a fixture file name and infrastructure vocabulary reworded (meaning unchanged): 2 strings reworded.
- Dashboard not updated by this commit (by design): 7 pending moves for the dashboard steward; public two-loop 2,928 -> 2,935 / 4,482 (65.5%), open 1,554 -> 1,547; q qbar leading N_c^2 stays 196 / 214 (91.6%).

Fresh-context cross-model certification, Gemini 4 Neon, failed_or_unmet_first (milestone record) restated for the public record:

- Zero release-blocking failures for the 7 closed archived500 graphs: qqbar D608, D618, D611, D619 and gg D2694, D2687, D2695 (7/7 certified release_zero_overlap, 0 release_shared_pole_allowlist, 0 withhold). Every graph independently reconstructed from actual wave4/bank9/wave6 inputs passes exact rational Symanzik (U,F) and Gram/rank verification, fresh-prime 900/901 probes (69,888 residues, 0 mismatches), hkc_v2 series witness (0 mismatches) + 392/392 exact Python Fraction point checks (0 mismatches), bit-exact 280/280 parity against producer results_bank9_qqbar_zero_overlap.json, 230-digit Decimal agreement >= 184.36 digits, strict 3-sf outward rounding (0/280 shortfalls, 0/280 tightness diffs, 0/280 zero-floor violations), eps^0 u_rel <= 6.7623e-7 (cut 1e-3), all applicable real/synthetic mutation controls including FamId <-> FamHeavy real chart swaps (shifts 3.415e+6..2.023e+8 u_abs), and 0 public or sibling overlaps at live HEAD 6d9abe0c (= origin/main).
- Tier 1 remains incomplete (7 open qqbar targets + 3 excluded M8fe7-227 qqbar targets reported separately): (a) 2 zero-sample-stopped chart-sectors M7a744-FamId-227 (D696, rc=-15, 1,542.2 CPU-s) and M7a744-FamHeavy-227 (D717, rc=-15, 1,536.8 CPU-s) reach 4 direct 1-sector open graphs (2 qqbar: D696, D717 + 2 gg: D2772, D2793; 4 missing keys; also partially touch 8 multi-sector open graphs). (b) 5 fast-failed max_targets=4096 chart-sectors M8fe7-{FamBeamHeavy,FamHeavy,FamBeam}-211 (D587, D591, D603) and M7a744-{FamHeavy,FamId}-236 (D624, D625) (rc=1, 26.7-30.3 CPU-s each, Limit('Laporta RHS closure exceeds max_targets=4096')) reach 10 direct 1-sector open graphs (5 qqbar + 5 gg: D1368, D1372, D1398, D2700, D2701; 17 missing keys; +2 multi-sector touched). Total direct reach of the 7 open Tier-1 qqbar targets = 14 open graphs (7 qqbar + 7 gg, 21 keys). (c) Separately, the 3 excluded M8fe7-227 qqbar targets (D578, D592, D598; 9 missing keys; awaiting bank10 --max-targets) reach 6 direct 1-sector open graphs (3 qqbar + 3 gg: D1359, D1387, D1393). (d) All 9 open reduced qqbar leading-Nc^2 graphs require 2-7 sectors (6-21 keys). (e) Tier-2 non-launch confirmed: 0 gg 1-sector groups satisfy >=4 graphs with 2-4 missing keys; only Meac331a29c FamBeam-244 (6 gg, 1 key) and FamId-244 (6 gg, 1 key) reach >=4 graphs. Bonus finding: banking M57ae-FamHeavy-155 improved 2 FamHeavy gg box graphs (D2684, D5014) from 2 missing sectors (5 keys) to 1 missing sector (M57ae-FamHeavy-213, 3 keys), explaining why FamHeavy-155 yielded 0 immediate bonus gg closures.
- Leading-colour 214-graph membership (non-blocking): all 4 closed qqbar graphs (D608, D618, D611, D619), all 7 unclosed Tier-1 qqbar targets (D696, D717, D587, D591, D603, D624, D625), and all 3 excluded M8fe7-227 qqbar targets (D578, D592, D598) lie strictly OUTSIDE the 214-graph qqbar leading-Nc^2 set. Each of D608/D618/D611/D619 has exact SU(N) factor CF^2 - (1/2) CF CA = -1/4 + 1/(4 N^2) (N^2 coeff = 0, SU(3) = -2/9). Release at 6d9abe0c advances overall 2,928 -> 2,935 / 4,482 (+7; open 1,554 -> 1,547), qqbar-two_loop_born-0 447 -> 451 / 639 (+4), gg-two_loop_born-0 1,951 -> 1,954 / 3,313 (+3), M57ae364f57 90 -> 93 / 144 (+3), M1419379e1b 8 -> 12 / 32 (+4), while qqbar leading-Nc^2 remains unchanged at 196 / 214.
- Resolved D2694 panic & minor non-blocking producer bookkeeping objections: (a) D2694 old panic reproduced cleanly (rc=101, hkc_v2/src/main.rs:185:38 Option::unwrap() on None) and traced to a pure glue defect: frontA-close pts.json omits string 'd' ('1237/311', '-4129/977'), whereas frontA-close's own points_merged.json AND wave4's points.json carry 'd' and probe clean (9,744 residues, 0 mismatches), with 100% identical ff.json masters/targets/coefficients, manifest.json, graphs.json, family JSON, and residues across frontA-close, wave4, wave5, and wave6 (only timing/RSS telemetry differs). (b) Producer's note states df free space stayed '493.6..503.6 GiB', while raw df_trace.jsonl spans 493.62..516.47 GiB (all >400 GiB guard; stale mid-run text nit). (c) Producer's aux CPU (941.4 s) equals 341.411 s logged in contract_ledger.jsonl plus an explicit 600.0 s unlogged overhead allowance from out/notes.json['other_cpu_s'] (total logged 42,358.523 s; with allowance 42,958.523 -> 42,958.5 s vs 72,000 s cap; conservative and reconciled to 0.02 s). (d) Producer's normalize.py added +1e-10 to log10(alias_abs, abs_AB) in normalized_fresh.json; independent clean-room bank4 output without that bump yields bit-identical 3-sf outward u_abs across all 280/280 entries. (e) Non-applicable order+4 control: all 7 graphs have min_R_valuation = -1 so eps^+1 reads master order <= +2 and even synthetic order+4 (eps^+2) only reads +3 <= +3 (rc=0, n/a). (f) Non-value-bearing fixture ID hits outside dashboard/: D2687/D2694/D2695 appear in a compressed topology-routing fixture under benchmarks/gg-factorized-top-current/fixtures/ and D618/D619 appear in double_heavy_double_virtual/fixtures/{census.json,directed_routes.json.gz} (metadata/routing only, 0 amplitude values).
- Scope & independent-check blind spots: single archived500 phase-space point (m_t = binary64(173.3) GeV; uncertainties exclude upstream binary64 kinematic rounding); single numerator exporter; fresh primes 900/901 (69,888 residues, 0 mismatches) share the RustRed reduction checkpoint (no independent IBP solver); single pure-HEPKit RustFlow engine (dual-fit A and B are two regulator fits of one engine; pre-built hkc_v2 links Symbolica with transitive rug symbols, zero direct rug calls); analytic closed-form verification covers 6/6 unique T1xT1 and T1xB(0,1)/T1xB(1,1) factorizable masters (<= 1.302e-118 on T1xT1, <= 4.950e-52 on T1xB poles, all <= 8.126e-39 of alias), while 7 other factorizable (5 T1xTri, 2 T1xBox) and 45 non-factorizable masters (including the 10 fresh bank9 keys) rely on RustFlow dual-fit + raw*exp(+2 gE eps) parity (<= 5.392e-145) + exact Symanzik/Gram/rank checks.

The same certification's manifest summary:

- Zero release-blocking failures for the 7 closed archived500 graphs: qqbar D608, D618, D611, D619 and gg D2694, D2687, D2695 (7/7 certified release_zero_overlap, 0 release_shared_pole_allowlist, 0 withhold).
- All 4 closed qqbar graphs (D608, D618, D611, D619) lie strictly outside the 214-graph qqbar leading-Nc^2 set (SU(N) factor CF^2 - (1/2) CF CA = -1/4 + 1/(4 N^2), N^2 coeff = 0, SU(3) = -2/9); release leaves qqbar leading-Nc^2 unchanged at 196 / 214.
- Separately, Tier 1 remains incomplete: 7 open Tier-1 qqbar targets (D696, D717 zero-sample stopped; D587, D591, D603, D624, D625 max_targets=4096 failed) block 14 direct 1-sector open graphs (7 qqbar + 7 gg), and 3 excluded M8fe7-227 qqbar targets (D578, D592, D598) block 6 direct 1-sector open graphs (3 qqbar + 3 gg).

Certification blind spots and scope limits (verbatim up to rewording):

- Single kinematic point archived500 with m_t = binary64(173.3) GeV; published uncertainties exclude upstream binary64 kinematic rounding.
- Single numerator exporter; stored fresh primes 900 and 901 share the RustRed reduction checkpoint (no independent IBP solver).
- Single pure-HEPKit RustFlow engine for numerical master evaluation (fits A and B are two regulator fits of one engine); pre-built hkc_v2 links Symbolica with transitive rug symbols (zero direct rug calls).
- Analytic closed-form Decimal checks cover 6/6 unique T1xT1 and T1xB(0,1)/T1xB(1,1) factorizable masters; the 10 fresh bank9 masters (sector 155 and sector 103, 5 active lines each) are non-factorizable and verified by exact Symanzik (U,F) + exact compact Gram/rank + dual-fit |A-B|/alias_abs + raw*exp(+2 gE eps) parity + real FamId<->FamHeavy chart-swap and intra-sector swap sensitivity.
- Master reads strictly restricted to certified window eps^-4..+3; all 7 graphs have min_R_valuation = -1 so eps^+1 reads <= +2 and read-time order+4 overrun is non-applicable.

Producer, failed_or_unmet_first restated for the public record:

- Producer (Claude Opus 5.5, RustFlow bank9 finite-field setup), failed_or_unmet_first restated from the pinned records: the target tier was only partly met, closing 4 of 11 q qbar targets (D608, D618, D611, D619) plus 3 gg graphs (D2694, D2687, D2695). The missing (U,F) keys were chart-specific, so the tier needed 11 separate chart-sector jobs (31 distinct keys). Two M7a744 sector-227 jobs (D696, D717) were stopped by the zero-sample rule at about 1,540 CPU-s each; five jobs (M8fe7 sector 211: D587, D591, D603; M7a744 sector 236: D624, D625) failed fast at the Laporta max_targets = 4096 limit. The second tier was not launched: no one-sector gg group met its rule.

## Credits and authorization

- Production (authoritative values): **Claude Opus 5.5** (authoritative values: pure-HEPKit RustFlow bank9 finite-field setup with a dual regulator fit for sectors M57ae-155 (FamHeavy, FamId) and M14193-103 (FamId, FamHeavy); pinned bank4 normaliser; RustRed reductions; 48 masters reused from the clean wave-6 bank by exact Symanzik (U,F) identities; hkc_v2 contraction)
- Fresh-context cross-model certification: **Gemini 4 Neon** (fresh-context cross-model certification at 6d9abe0c: 7/7 certified: 7 release_zero_overlap (qqbar D608, D618, D611, D619; gg D2694, D2687, D2695), 0 release_shared_pole_allowlist, 0 withhold)
- Release packaging and the release-time audits (value parity with the certified manifest and the producer table, certified outward u_abs over eps^-8..+1, chart transport, all 21 intra-batch pairs, bank8 sibling pairs, delta repository scan, chart-swap control, leading-N_c^2 stable-ID join, self-contained verifier with repository guard and negative controls): **Claude Opus 5.5** (a separate session from the production).
- AUTHORIZED for public benchmark release by the fresh-context cross-model certification of Gemini 4 Neon (7/7 certified: 7 release_zero_overlap (qqbar D608, D618, D611, D619; gg D2694, D2687, D2695), 0 release_shared_pole_allowlist, 0 withhold; release gates G0-G5 PASS), with all 6 standing labels carried verbatim (up to the disclosed rewording) and 36 per-graph standing labels composed from the certified records.

## Standing labels (required on every graph, verbatim)

1. Cross-model provenance & credits: produced by Claude Opus 5.5 (M57ae364f57 sector 155 FamHeavy/FamId and M1419379e1b sector 103 FamId/FamHeavy via pure-HEPKit RustFlow bank9 --ff-auto --compact --dual-fit --digits 14 --arithmetic-guard-digits 20, pinned bank4 normaliser, and hkc_v2) and independently certified in fresh context by Gemini 4 Neon (clean-room Symanzik (U,F) and exact rational Gram/rank reconstruction, independent bank4 normalization, pure-HEPKit hkc_v2 + 392/392 exact Python Fraction point verifications + 230-digit Python Decimal contraction & rounding audit, 140-160 digit Decimal analytic checks on 6/6 unique T1xT1 and T1xB masters, live 6,456-blob + 40-modified-file overlap scan + 21 intra-batch + 28 bank8 sibling cross-checks, zero Cargo builds, zero bespoke physics solvers).
2. Bare, gauge-dependent single-graph full SU(3) Born interference 2 sum_{spins,colours} B^* M_G in GeV^-2 at archived500 only (m_t = binary64(173.3) GeV, unit couplings g_s = y_t = 1, 't Hooft-Veltman D_s = D = 4 - 2 eps, Feynman gauge). No channel totals, counterterms, or other kinematic points; uncertainties exclude upstream binary64 kinematic rounding.
3. One numerator exporter; stored fresh primes 900 and 901 (69,888 total residues checked across 7 graphs, 0 mismatches) share the RustRed reduction checkpoint; no independent IBP solver.
4. Single pure-HEPKit RustFlow engine (0 binary64-corrupted bank files consumed; 0 sources from the two superseded banks; 196/196 master-graph entries across 58 unique canonical (U,F) keys and 33 SHA-verified raw upstream files pass exact rational Symanzik (U,F) identity and raw*exp(+2 gE eps) parity <= 5.392e-145; dual-fit |A-B|/alias_abs <= 1.047e-2 overall and <= 6.475e-3 on the 10 fresh bank9 keys; 6/6 unique T1xT1 and T1xB(0,1)/T1xB(1,1) factorizable masters verified analytically in 140-160 digit Decimal within alias bounds). Fits A and B are two regulator fits of one engine; pre-built hkc_v2 links Symbolica with transitive rug symbols (zero direct rug calls). No master bank is shipped in public benchmark packages (provenance digests only).
5. Published orders eps^-8..+1 in all four charts (exp|mu=mt, raw|mu=mt, exp|mu2=1, raw|mu2=1). Master reads are restricted to the certified window eps^-4..+3 (min_R_valuation = -1 and max master order read at eps^+1 is +2 for all 7 graphs). Keep strict three-significant-digit outward-rounded u_abs and numerical_zero flags across all 280 chart x order entries (0/280 shortfalls, 0/280 tightness diffs, 0/280 zero-floor violations, bit-exact 280/280 match vs producer results_bank9_qqbar_zero_overlap.json). Digits beyond u_abs are informational; entries flagged numerical_zero carry no physical precision.
6. Strict zero-overlap release at live HEAD 6d9abe0c (= origin/main): 0 repository overlaps (>=16 sf, 12-16 sf, and mantissa-only diff-exp >=12 sf) across all 6,456 tracked blobs + 40 modified worktree files (plain + gz + xz + bz2; 4/4 in-worker synthetic + all real positive controls fired), 0 intra-batch coincidences across all 21 pairs (min separation 4.940e+4 combined u_abs), 0 overlaps across all 28 pairs vs certified bank8 siblings D609/D610/D2685/D2686 (min separation 5.824e+4 combined u_abs; 224/224 + 128/128 self-controls matched), and 0 value-bearing prior stable-ID or graph-ID publications; no shared-pole allowlist required.

## Per-graph standing labels (verbatim)

**D608** (`c6f42bc2530860bf58f21b44ef1de4ae`):

- Disposition: release_zero_overlap. 0 repository overlaps (>= 16, 12-16 and mantissa-only 12-digit matches; 0 pole and 0 finite hits) across all 6,456 tracked blobs at 6d9abe0c (plain + gz + xz + bz2) and the 15 blobs changed up to the release base 51f0dacf, 0 intra-batch coincidences with the other six graphs of this package and 0 with the released bank8 siblings.
- Worst certified eps^0 u_rel is 5.3620e-7 (raw|mu2=1), passing the 1e-3 release cut across all four charts; this is the numerical agreement of the dual regulator fit propagated through the contraction, not an independent physical precision.
- Chart FamHeavy of M57ae364f57, sector M57ae-FamHeavy-155: 28 masters, 26 from the clean wave-6 bank and 2 newly computed non-factorizable masters (RustFlow bank9, one engine; exact compact Gram 3x3 of rank 3, external basis rank 3, line-momentum rank 5 of 6). Minimum R valuation -1, maximum master order used at eps^+1 is +2, so the order+4 overrun control does not apply (n/a).
- Real FamId <-> FamHeavy chart-swap control shifts the result by 1.264e+8 x u_abs (certified); intra-sector fresh-master swap 2.762e+9 x u_abs.
- Not a member of the 214-graph q qbar leading-N_c^2 set (exact stable-ID join): exact SU(N) colour factor CF^2 - (1/2) CF CA = -1/4 + 1/(4 N^2), so the N^2 coefficient is identically 0 (SU(3) value -2/9); the leading-N_c^2 count stays 196 / 214 (91.6%). Stable ID c6f42bc2530860bf58f21b44ef1de4ae appears without numeric values only in dashboard/ (not_started).

**D618** (`15787d22fd7570a720b83fb4b704315a`):

- Disposition: release_zero_overlap. 0 repository overlaps (>= 16, 12-16 and mantissa-only 12-digit matches; 0 pole and 0 finite hits) across all 6,456 tracked blobs at 6d9abe0c (plain + gz + xz + bz2) and the 15 blobs changed up to the release base 51f0dacf, 0 intra-batch coincidences with the other six graphs of this package and 0 with the released bank8 siblings.
- Worst certified eps^0 u_rel is 6.5697e-7 (raw|mu2=1), passing the 1e-3 release cut across all four charts; this is the numerical agreement of the dual regulator fit propagated through the contraction, not an independent physical precision.
- Chart FamId of M57ae364f57, sector M57ae-FamId-155: 28 masters, 26 from the clean wave-6 bank and 2 newly computed non-factorizable masters (RustFlow bank9, one engine; exact compact Gram 3x3 of rank 3, external basis rank 3, line-momentum rank 5 of 6); the same fresh masters serve D2694. Minimum R valuation -1, maximum master order used at eps^+1 is +2, so the order+4 overrun control does not apply (n/a).
- Real FamId <-> FamHeavy chart-swap control shifts the result by 2.023e+8 x u_abs (certified); intra-sector fresh-master swap 7.233e+9 x u_abs.
- Not a member of the 214-graph q qbar leading-N_c^2 set (exact stable-ID join): exact SU(N) colour factor CF^2 - (1/2) CF CA = -1/4 + 1/(4 N^2), so the N^2 coefficient is identically 0 (SU(3) value -2/9); the leading-N_c^2 count stays 196 / 214 (91.6%). Stable ID 15787d22fd7570a720b83fb4b704315a appears without numeric values only in dashboard/ (not_started); the graph name appears without values in double_heavy_double_virtual/fixtures/ (census.json and directed_routes.json.gz).

**D611** (`51e68fb41e50cc0797fb6c75d54c6892`):

- Disposition: release_zero_overlap. 0 repository overlaps (>= 16, 12-16 and mantissa-only 12-digit matches; 0 pole and 0 finite hits) across all 6,456 tracked blobs at 6d9abe0c (plain + gz + xz + bz2) and the 15 blobs changed up to the release base 51f0dacf, 0 intra-batch coincidences with the other six graphs of this package and 0 with the released bank8 siblings.
- Worst certified eps^0 u_rel is 2.6574e-8 (raw|mu2=1), passing the 1e-3 release cut across all four charts; this is the numerical agreement of the dual regulator fit propagated through the contraction, not an independent physical precision.
- Chart FamId of M1419379e1b, sector M14193-FamId-103: 28 masters, 25 from the clean wave-6 bank and 3 newly computed non-factorizable masters (RustFlow bank9, one engine; exact compact Gram 3x3 of rank 3, external basis rank 3, line-momentum rank 5 of 6); the same fresh masters serve D2687. Minimum R valuation -1, maximum master order used at eps^+1 is +2, so the order+4 overrun control does not apply (n/a).
- Real FamId <-> FamHeavy chart-swap control shifts the result by 3.415e+6 x u_abs (certified); intra-sector fresh-master swap 5.543e+7 x u_abs.
- Not a member of the 214-graph q qbar leading-N_c^2 set (exact stable-ID join): exact SU(N) colour factor CF^2 - (1/2) CF CA = -1/4 + 1/(4 N^2), so the N^2 coefficient is identically 0 (SU(3) value -2/9); the leading-N_c^2 count stays 196 / 214 (91.6%). Stable ID 51e68fb41e50cc0797fb6c75d54c6892 appears without numeric values only in dashboard/ (not_started).

**D619** (`de8ce07d215986af114ea5a1d0a36022`):

- Disposition: release_zero_overlap. 0 repository overlaps (>= 16, 12-16 and mantissa-only 12-digit matches; 0 pole and 0 finite hits) across all 6,456 tracked blobs at 6d9abe0c (plain + gz + xz + bz2) and the 15 blobs changed up to the release base 51f0dacf, 0 intra-batch coincidences with the other six graphs of this package and 0 with the released bank8 siblings.
- Worst certified eps^0 u_rel is 1.6288e-8 (raw|mu2=1), passing the 1e-3 release cut across all four charts; this is the numerical agreement of the dual regulator fit propagated through the contraction, not an independent physical precision.
- Chart FamHeavy of M1419379e1b, sector M14193-FamHeavy-103: 28 masters, 25 from the clean wave-6 bank and 3 newly computed non-factorizable masters (RustFlow bank9, one engine; exact compact Gram 3x3 of rank 3, external basis rank 3, line-momentum rank 5 of 6); the same fresh masters serve D2695. Minimum R valuation -1, maximum master order used at eps^+1 is +2, so the order+4 overrun control does not apply (n/a).
- Real FamId <-> FamHeavy chart-swap control shifts the result by 3.796e+7 x u_abs (certified); intra-sector fresh-master swap 3.055e+8 x u_abs.
- Not a member of the 214-graph q qbar leading-N_c^2 set (exact stable-ID join): exact SU(N) colour factor CF^2 - (1/2) CF CA = -1/4 + 1/(4 N^2), so the N^2 coefficient is identically 0 (SU(3) value -2/9); the leading-N_c^2 count stays 196 / 214 (91.6%). Stable ID de8ce07d215986af114ea5a1d0a36022 appears without numeric values only in dashboard/ (not_started); the graph name appears without values in double_heavy_double_virtual/fixtures/ (census.json and directed_routes.json.gz).

**D2694** (`c6ded2f1abb845b52214ad7a92a15f08`):

- Disposition: release_zero_overlap. 0 repository overlaps (>= 16, 12-16 and mantissa-only 12-digit matches; 0 pole and 0 finite hits) across all 6,456 tracked blobs at 6d9abe0c (plain + gz + xz + bz2) and the 15 blobs changed up to the release base 51f0dacf, 0 intra-batch coincidences with the other six graphs of this package and 0 with the released bank8 siblings.
- Worst certified eps^0 u_rel is 6.7623e-7 (raw|mu2=1), passing the 1e-3 release cut across all four charts; this is the numerical agreement of the dual regulator fit propagated through the contraction, not an independent physical precision.
- Chart FamId of M57ae364f57, sector M57ae-FamId-155: 28 masters, 26 from the clean wave-6 bank and 2 newly computed non-factorizable masters (RustFlow bank9, one engine; exact compact Gram 3x3 of rank 3, external basis rank 3, line-momentum rank 5 of 6); the same fresh masters serve D618. Minimum R valuation -1, maximum master order used at eps^+1 is +2, so the order+4 overrun control does not apply (n/a).
- Real FamId <-> FamHeavy chart-swap control shifts the result by 4.886e+7 x u_abs (certified); intra-sector fresh-master swap 4.912e+9 x u_abs.
- Stable ID c6ded2f1abb845b52214ad7a92a15f08 appears without numeric values in dashboard/ (not_started) and, with the graph name, in a compressed topology-routing fixture under benchmarks/gg-factorized-top-current/fixtures/: propagator routing metadata only, zero amplitude values.
- Resolved input defect: the producer's first hkc_v2 probe of D2694 read a points file that lacks the string field d and stopped with exit code 101 at src/main.rs:185 (Option::unwrap on None). The certification reproduced this, then probed the pinned wave-4 points file, which carries d = (1237/311, -4129/977): 9,744 fresh-prime residues, 0 mismatches. Masters, targets, coefficients, manifest, graphs and family inputs are identical across the four copies of the reduction (only timing telemetry differs). The published values do not depend on the defective file.

**D2687** (`6088df9b695bd7b5f00e02a22f051730`):

- Disposition: release_zero_overlap. 0 repository overlaps (>= 16, 12-16 and mantissa-only 12-digit matches; 0 pole and 0 finite hits) across all 6,456 tracked blobs at 6d9abe0c (plain + gz + xz + bz2) and the 15 blobs changed up to the release base 51f0dacf, 0 intra-batch coincidences with the other six graphs of this package and 0 with the released bank8 siblings.
- Worst certified eps^0 u_rel is 8.6756e-8 (raw|mu2=1), passing the 1e-3 release cut across all four charts; this is the numerical agreement of the dual regulator fit propagated through the contraction, not an independent physical precision.
- Chart FamId of M1419379e1b, sector M14193-FamId-103: 28 masters, 25 from the clean wave-6 bank and 3 newly computed non-factorizable masters (RustFlow bank9, one engine; exact compact Gram 3x3 of rank 3, external basis rank 3, line-momentum rank 5 of 6); the same fresh masters serve D611. Minimum R valuation -1, maximum master order used at eps^+1 is +2, so the order+4 overrun control does not apply (n/a).
- Real FamId <-> FamHeavy chart-swap control shifts the result by 4.746e+6 x u_abs (certified); intra-sector fresh-master swap 7.219e+7 x u_abs.
- Stable ID 6088df9b695bd7b5f00e02a22f051730 appears without numeric values in dashboard/ (not_started) and, with the graph name, in a compressed topology-routing fixture under benchmarks/gg-factorized-top-current/fixtures/: propagator routing metadata only, zero amplitude values.

**D2695** (`6ad4ee76975fdb8de256ac2710e4c150`):

- Disposition: release_zero_overlap. 0 repository overlaps (>= 16, 12-16 and mantissa-only 12-digit matches; 0 pole and 0 finite hits) across all 6,456 tracked blobs at 6d9abe0c (plain + gz + xz + bz2) and the 15 blobs changed up to the release base 51f0dacf, 0 intra-batch coincidences with the other six graphs of this package and 0 with the released bank8 siblings.
- Worst certified eps^0 u_rel is 4.7428e-8 (raw|mu2=1), passing the 1e-3 release cut across all four charts; this is the numerical agreement of the dual regulator fit propagated through the contraction, not an independent physical precision.
- Chart FamHeavy of M1419379e1b, sector M14193-FamHeavy-103: 28 masters, 25 from the clean wave-6 bank and 3 newly computed non-factorizable masters (RustFlow bank9, one engine; exact compact Gram 3x3 of rank 3, external basis rank 3, line-momentum rank 5 of 6); the same fresh masters serve D619. Minimum R valuation -1, maximum master order used at eps^+1 is +2, so the order+4 overrun control does not apply (n/a).
- Real FamId <-> FamHeavy chart-swap control shifts the result by 1.646e+8 x u_abs (certified); intra-sector fresh-master swap 1.893e+8 x u_abs.
- Stable ID 6ad4ee76975fdb8de256ac2710e4c150 appears without numeric values in dashboard/ (not_started) and, with the graph name, in a compressed topology-routing fixture under benchmarks/gg-factorized-top-current/fixtures/: propagator routing metadata only, zero amplitude values.

## Allow-list (binding)

Binding: this package has no repository allow-list; any repository match of its values at 12 or more significant digits, at any order or part, is a failure; finite orders (eps^0, eps^+1) are never allow-listed; no intra-package pair may share values.

(no repository allow-list: all 7 graphs are release_zero_overlap)

## Overlap audit

`overlap_audit.json` records the certification scan (6,456 tracked blobs at 6d9abe0c), the release-time delta scan of the 15 blobs changed from 6d9abe0c to the base 51f0dacf, all 21 intra-batch pairs, the 28 bank8 sibling pairs and the chart-swap controls: 0 repository overlaps, 0 intra-batch overlaps, 0 sibling overlaps.

| pair | relation | 12-digit coincidences | within combined u_abs | min separation / combined u_abs (eps^-2..+1) |
|---|---|---|---|---|
| D608/D618 | same family, FamId <-> FamHeavy chart swap partner | 0 | 0 | 4.940e+04 |
| D608/D611 | different family or chart | 0 | 0 | 2.432e+06 |
| D608/D619 | different family or chart | 0 | 0 | 1.166e+06 |
| D608/D2694 | different family or chart | 0 | 0 | 2.007e+05 |
| D608/D2687 | different family or chart | 0 | 0 | 1.244e+06 |
| D608/D2695 | different family or chart | 0 | 0 | 7.987e+05 |
| D618/D611 | different family or chart | 0 | 0 | 1.566e+06 |
| D618/D619 | different family or chart | 0 | 0 | 7.332e+05 |
| D618/D2694 | same sector, q qbar and gg graphs sharing one master set | 0 | 0 | 1.867e+05 |
| D618/D2687 | different family or chart | 0 | 0 | 8.219e+05 |
| D618/D2695 | different family or chart | 0 | 0 | 5.358e+05 |
| D611/D619 | same family, FamId <-> FamHeavy chart swap partner | 0 | 0 | 3.137e+06 |
| D611/D2694 | different family or chart | 0 | 0 | 2.335e+06 |
| D611/D2687 | same sector, q qbar and gg graphs sharing one master set | 0 | 0 | 1.981e+06 |
| D611/D2695 | different family or chart | 0 | 0 | 3.204e+06 |
| D619/D2694 | different family or chart | 0 | 0 | 9.302e+05 |
| D619/D2687 | different family or chart | 0 | 0 | 5.702e+05 |
| D619/D2695 | same sector, q qbar and gg graphs sharing one master set | 0 | 0 | 6.933e+05 |
| D2694/D2687 | different family or chart | 0 | 0 | 1.054e+06 |
| D2694/D2695 | different family or chart | 0 | 0 | 5.514e+05 |
| D2687/D2695 | same family, FamId <-> FamHeavy chart swap partner | 0 | 0 | 9.830e+05 |

## Exact rank / Gram and master coverage

The four bank9 chart-sectors were reconstructed by the certification with exact rational arithmetic:

| sector | graphs | fresh masters | arch. Gram 4x4 rank | external basis | compact Gram | line-momentum rank (compact / family) |
|---|---|---|---|---|---|---|
| M14193-FamHeavy-103 | D619, D2695 | 3 | 4 | 3x4, rank 3 | 3x3, rank 3 (exact) | 5 / 6 |
| M14193-FamId-103 | D611, D2687 | 3 | 4 | 3x4, rank 3 | 3x3, rank 3 (exact) | 5 / 6 |
| M57ae-FamHeavy-155 | D608 | 2 | 4 | 3x4, rank 3 | 3x3, rank 3 (exact) | 5 / 6 |
| M57ae-FamId-155 | D618, D2694 | 2 | 4 | 3x4, rank 3 | 3x3, rank 3 (exact) | 5 / 6 |

Master coverage: 196 master-graph entries (7 x 28) over **58** unique canonical Symanzik (U,F) keys, 10 fresh bank9 keys and 48 clean wave-6 keys; 33 raw upstream files SHA-verified; exact (U,F) identity 196/196; raw/exp parity <= 5.392e-145; dual-fit |A-B| / alias <= 1.047e-2 (<= 6.475e-3 on the 10 fresh keys).

Independent reach (certified): the 7 unclosed q qbar targets would directly close 14 open graphs (7 q qbar + 7 gg, 21 keys); the 3 excluded M8fe7 sector-227 targets another 6 (3 + 3); all 9 open reduced q qbar leading-N_c^2 graphs need 2-7 sectors; no gg one-sector group qualifies for the second tier. Banking M57ae-FamHeavy-155 reduced gg D2684 and D5014 from 2 missing sectors to 1.

## q qbar leading N_c^2

No q qbar graph of this package is in the 214-graph q qbar leading-N_c^2 set (exact stable-ID join): D608, D618, D611 and D619 all carry the exact SU(N) colour factor CF^2 - (1/2) CF CA = -1/4 + 1/(4 N^2), whose N^2 coefficient is identically 0 (SU(3) value -2/9). No leading-colour advancement: the count stays **196 / 214 (91.6%)**.

## Quantity and charts

signed Re and Im of 2 sum_{spins,colours} B^* M_G in GeV^-2, unaveraged, bare, 't Hooft-Veltman (D_s = D = 4 - 2 eps), Feynman gauge, g_s = y_t = 1; gauge dependent; not a channel total; no counterterms.

X = K (Im S, -Re S), K = 2/((16 pi^2)^2 m_t^2), S = sum_r R_r M_r in exp|mu=mt master units (e^{eps gamma_E} d^Dk/(i pi^{D/2}) per loop, m_t = 1). m_t = binary64(173.3) = 3048725841497293/17592186044416 GeV; L = ln(1/m_t^2):

| chart | relation |
|---|---|
| `exp\|mu=mt` | S |
| `raw\|mu=mt` | S e^{-2 gamma_E eps} |
| `exp\|mu2=1` | S e^{2 L eps} |
| `raw\|mu2=1` | S e^{(2L - 2 gamma_E) eps} |

Each entry gives `re`, `im` (the certified full-precision values), `u_abs`, `u_abs_diagnostic_6sf`, `numerical_zero`, `u_rel` and `route_AB`.

## u_abs and zero flags

u_abs is the certified three-significant-digit outward bound, the ceiling of max(u_abs_hkc_v2, u_abs_independent) (hkc_v2 contraction u_abs and the independent normalisation's u_abs); u_abs_diagnostic_6sf is the hkc_v2 six-significant-digit outward u_abs and route_AB the route A / route B difference; numerical_zero = max(|Re|, |Im|) <= u_abs; u_rel = u_abs / max(|Re|, |Im|) on significant entries. u_abs measures numerical agreement of one engine's two regulator fits, not physical precision. Digits beyond u_abs are informational. The release audit confirms exact parity with the certified manifest and the producer table, 0 shortfalls, 0 zero-flag mismatches and 0 zero-floor violations over all 280 chart x order entries, and 4-chart mu-scale / raw-exp transport closing far below the verifier tolerance.

## Independent certification checks

- Values reproduced bit-exactly (280/280) against the producer table; 230-digit Decimal re-contraction agrees to at least 184.36 digits; 392/392 exact Fraction point checks.
- Fresh-prime residues (primes 900 and 901): 69,888 checked, 0 mismatches (shared reduction checkpoint: no independent IBP).
- hkc_v2 series witness: 2,604 exact coefficients, 0 mismatches.
- Real FamId <-> FamHeavy chart swaps, intra-sector fresh-master swaps, sign flips, omitted masters and orders, tampered witnesses and probe residues, and a 1-ulp downward u_abs: all detected; the order+4 overrun control is not applicable (min_R_valuation = -1).
- Repository overlap at 6d9abe0c: 6,456 tracked blobs including compressed archives; 0 matches.

## Graphs

| graph | stable ID | cell | family / chart | disposition | leading order | rel. u at eps^0 (exp\|mu=mt / raw\|mu=mt) | worst rel. u at eps^0 | leading N_c^2 set |
|---|---|---|---|---|---|---|---|---|
| D608 | `c6f42bc2530860bf58f21b44ef1de4ae` | `qqbar-two_loop_born-0` | M57ae364f57 FamHeavy | release_zero_overlap | eps^-2 | 1.590e-08 / 3.657e-08 | 5.362e-07 | no (N^2 coefficient 0) |
| D618 | `15787d22fd7570a720b83fb4b704315a` | `qqbar-two_loop_born-0` | M57ae364f57 FamId | release_zero_overlap | eps^-2 | 1.003e-08 / 2.268e-08 | 6.570e-07 | no (N^2 coefficient 0) |
| D611 | `51e68fb41e50cc0797fb6c75d54c6892` | `qqbar-two_loop_born-0` | M1419379e1b FamId | release_zero_overlap | eps^-2 | 4.489e-09 / 6.198e-09 | 2.657e-08 | no (N^2 coefficient 0) |
| D619 | `de8ce07d215986af114ea5a1d0a36022` | `qqbar-two_loop_born-0` | M1419379e1b FamHeavy | release_zero_overlap | eps^-2 | 8.901e-10 / 1.252e-09 | 1.629e-08 | no (N^2 coefficient 0) |
| D2694 | `c6ded2f1abb845b52214ad7a92a15f08` | `gg-two_loop_born-0` | M57ae364f57 FamId | release_zero_overlap | eps^-2 | 9.174e-09 / 1.883e-08 | 6.762e-07 | n/a (gg) |
| D2687 | `6088df9b695bd7b5f00e02a22f051730` | `gg-two_loop_born-0` | M1419379e1b FamId | release_zero_overlap | eps^-2 | 2.947e-08 / 3.925e-08 | 8.676e-08 | n/a (gg) |
| D2695 | `6ad4ee76975fdb8de256ac2710e4c150` | `gg-two_loop_born-0` | M1419379e1b FamHeavy | release_zero_overlap | eps^-2 | 8.527e-10 / 1.438e-09 | 4.743e-08 | n/a (gg) |

## Dashboard move

To be applied by the dashboard steward from `catalogue_entries.json`; not by this commit: **7 x `not_started -> complete (release with label)`**.

- public two-loop coverage: **2,928 -> 2,935 / 4,482 (65.5%)**; open **1,554 -> 1,547**
- `gg-two_loop_born-0` **1,951 -> 1,954 / 3,313**; `qqbar-two_loop_born-0` **447 -> 451 / 639**
- n_l^1 530 / 530: unchanged
- q qbar leading N_c^2 stays 196 / 214 (91.6%)
- M57ae364f57 (all cells): 90 -> 93 / 144 public; M1419379e1b (all cells): 8 -> 12 / 32 public
- every graph is `not_started` at the base revision; key: the composite **(stable_id, cell)**

| cell / family | dashboard n_l^0 graphs | public before | this package | public after | open after |
|---|---|---|---|---|---|
| gg-two_loop_born-0/M57ae364f57 | 134 | 82 | 1 | 83 | 51 |
| qqbar-two_loop_born-0/M57ae364f57 | 10 | 8 | 2 | 10 | 0 |
| gg-two_loop_born-0/M1419379e1b | 24 | 4 | 2 | 6 | 18 |
| qqbar-two_loop_born-0/M1419379e1b | 8 | 4 | 2 | 6 | 2 |

## Verification

`python3 verify.py` (standard library only, offline, no local paths, portable) checks the pins (file and input SHA-256), schema, credits and verdict, exact stable IDs, integral charts and counts, the excluded and withheld records, the 6 shared and the per-graph standing labels (results, manifest and README), the empty repository allow-list, value digests and format, the certified outward u_abs and zero flags, the pinned leading orders and exact zeros, the 4-chart mu-scale and raw/exp transport (Euler gamma computed in-script), 12-digit intra-package collisions, the pinned overlap audit, a repository guard over other benchmark value tables (any 12-digit agreement fails), and text hygiene. `python3 verify.py --list-negative-controls` (or `--list-injects`) lists the named controls; `--negative-control NAME` (or `--inject NAME`) applies one in memory and exits 1 when it is detected, as required (2 for an unknown name); `--all-negative-controls` (or `--inject all`) runs them all.
