# Ma66432b2d7 bank8: q qbar D610 and D609, gg D2686 and D2685 (FamHeavy and FamId, zero overlap)

Bare single-graph full SU(3) Born interferences of **4** two-loop n_l^0 graphs of the integral family **Ma66432b2d7**: **q qbar D610** (FamHeavy) and **q qbar D609** (FamId) in `qqbar-two_loop_born-0`, **gg D2686** (FamHeavy) and **gg D2685** (FamId) in `gg-two_loop_born-0`, at the archived 500 GeV event, orders eps^-8..eps^+1 in 4 charts (family 8 -> 12 / 36 public). Produced by **Claude Opus 5.5** and certified in fresh context, cross-model, by **Gemini 4 Neon**: **4/4 certified: 4 release_zero_overlap (qqbar D610, gg D2686, qqbar D609, gg D2685), 0 release_shared_pole_allowlist, 0 withhold**. Public two-loop count **2,924 -> 2,928 / 4,482 (65.3%)**; `gg-two_loop_born-0` **1,949 -> 1,951 / 3,313**; `qqbar-two_loop_born-0` **445 -> 447 / 639**; n_l^1 530 / 530 unchanged; open **1,558 -> 1,554**; q qbar leading N_c^2 stays 196 / 214 (91.6%).

## failed_or_unmet_first

Release steward (Claude Opus 5.5):

- Zero overlap: all 4 graphs are release_zero_overlap (two fresh-context cross-model certifications by Gemini 4 Neon, 2 + 2 graphs). Both certifications scanned all 6,447 tracked blobs (4756 plain, 1682 gzip, 9 xz, 0 bz2; 2,643,252,167 bytes decoded, 0 read errors; synthetic and real positive controls fired) at 671ab890, which is exactly the base of this commit: 0 strict (>= 16-digit) and 0 near (12-16-digit) matches at any chart, order or part and 0 value-bearing records under the 4 stable IDs. Intra-batch: 0 coincidences in all 6 pairs (the 2 certified intra-pair scans, the certified D609 / D2685 sibling cross-check against D610 / D2686, and a release-time recomputation over all 6 pairs); the closest pair is separated by 6.817e+05 x the combined u_abs. See overlap_audit.json. The verifier's repository guard re-checks every benchmark value table at 12 digits.
- q qbar leading N_c^2: both q qbar graphs, D610 and D609 (gauge-top-line), lie strictly OUTSIDE the 214-graph q qbar leading-N_c^2 set (exact stable-ID join against the pinned set; certified exact SU(N) colour factor CF^2 - (1/2) CF CA = -1/4 + 1/(4 N^2): N^2 coefficient 0, SU(3) value -2/9). The leading-N_c^2 count is unchanged: 196 / 214 (91.6%).
- Non-applicable control and scope disclosures: all 4 graphs have min_R_valuation = -1, so the highest master order read at eps^+1 is +2 <= +3 and the hkc_v2 order+4 overrun control is not applicable (n/a); all applicable controls fired (5/5 primary per graph, 20/20, plus 12/12 supplementary). Single archived 500 GeV kinematic point (archived500, m_t = binary64(173.3) GeV). The stable IDs of gg D2686 and D2685 appear once, without values, in a compressed topology-routing fixture under benchmarks/gg-factorized-top-current/fixtures/ (propagator routing metadata only, zero amplitude values; blob SHA-256 3516bf319f8451f63783927807767a494b10964540495a719957e04e4596ff0c); this is a metadata-only mention, not a prior publication.
- Precision: eps^0 u_rel (max over the four charts) D610 6.8749e-10, D2686 1.0681e-09, D609 1.2176e-08, D2685 7.6963e-09, all far below the 1e-3 release cut. All 160 chart x order entries (eps^-8..+1) carry the certified strict three-significant-digit outward u_abs and zero flags (0/320 Re/Im component shortfalls, 0 tightness diffs, 0 zero-floor violations; 48 exact-zero entries at eps^-8..-6 carry Re = Im = u_abs = 0; 96 entries are numerical zeros).
- Values: re and im are the certified full-precision values verbatim (189-191 characters, at least 185 significant digits; the certification reproduced them bit-exactly from the producer's Laurent series and master bank and agrees to at least 184 digits in a 220-digit Decimal re-contraction). u_abs_diagnostic_6sf is the certified hkc_v2 six-significant-digit outward u_abs; every published u_abs is the three-significant-digit ceiling of max(hkc_v2 u_abs, exact triangle and quadrature recomputations) as certified (160/160).
- Scope: single archived 500 GeV point; single numerator exporter; fresh primes 900 and 901 share the RustRed reduction checkpoint (no independent IBP solver); single RustFlow engine (the dual regulator fit is one engine); single contraction engine (hkc_v2); no master bank shipped; one producer (Claude Opus 5.5) with fresh-context cross-model certification (Gemini 4 Neon), no second independent production of these graphs. The release packaging is a separate Claude Opus 5.5 session from the production.
- Certifier strings carried with internal workspace directory names and infrastructure vocabulary reworded (meaning unchanged): 2 strings reworded.
- Dashboard not updated by this commit (by design): 4 pending moves for the dashboard steward; public two-loop 2,924 -> 2,928 / 4,482 (65.3%), open 1,558 -> 1,554; q qbar leading N_c^2 stays 196 / 214 (91.6%).

Fresh-context cross-model certification of q qbar D610 and gg D2686, Gemini 4 Neon, failed_or_unmet_first restated for the public record:

- Zero release-blocking failures for qqbar D610 and gg D2686 (2/2 certified release_zero_overlap, 0 release_shared_pole_allowlist, 0 withhold). Non-blocking producer-canary context: in Claude Opus 5.5's broader 32-core cold canary, Ma66432b2d7 FamId-213 (D609/D2685) hit its 12,000 CPU-s sector cap during final validation without writing a bank, M0d83a1568c s185/s249 (D385) and M8fe7 s227 hit Laporta max_targets=4096, and M7aef 213 failed closed on endpoint divergence. Only the two completed Ma66432b2d7 FamHeavy-213 graphs (qqbar D610 and gg D2686) are certified here.
- qqbar leading-Nc^2 214-graph membership (non-blocking): qqbar D610 (a4591a47020ef3bb02b69be2785bc026, gauge-top-line, Ma66432b2d7) lies strictly OUTSIDE the 214-graph qqbar leading-Nc^2 set. Its exact SU(N) colour factor in the pinned 639-graph colour inventory (sha256 742997254034c220da8818dd05a4f7419980983fb429f3ae7d9894afe3e27603) is CF^2 - (1/2) CF CA = -1/4 + 1/(4 N^2) (N^2 coefficient identically 0; SU(3) = -2/9). Release advances overall completeness 2,924 -> 2,926 / 4,482, qqbar-two_loop_born-0 445 -> 446 / 639, gg-two_loop_born-0 1,949 -> 1,950 / 3,313, and Ma66432b2d7 8 -> 10 / 36, while qqbar leading-Nc^2 stays unchanged at 196 / 214.
- Non-applicable read-time order+4 control & non-value-bearing fixture disclosure (non-blocking): (a) Both D610 and D2686 have minimum rational series valuation min_R_valuation = -1, so the highest master order read at eps^+1 is +2 <= +3 and the hkc_v2 order+4 overrun control does not apply (n/a). All 5/5 applicable primary contraction negative controls fire on both graphs (10/10), plus 3/3 applicable supplementary controls per graph (6/6, including fresh bank8 FamHeavy-213 master swap shifting outputs by 6.516e+9 u on D610 and 7.828e+9 u on D2686, tampered fresh-prime residue detection, and 1-ULP downward u_abs tamper detection). (b) Outside dashboard/, D2686's stable ID (5bc5dee16345e9d9151260d0f17806a4) appears once in the compressed topology-routing fixture benchmarks/gg-factorized-top-current/fixtures/<routing-fixture>.json.gz (blob sha256 3516bf319f8451f63783927807767a494b10964540495a719957e04e4596ff0c, path sha256 c54b95cdcb15253d27908f3c681d4ac267f5a1001e2e0d24a947984c78cd4a9c), verified to contain propagator routing metadata only with zero amplitude values. Both graphs remain not_started at live HEAD 671ab890 with 0 value-bearing prior publications.
- Master-bank provenance & analytic closed-form verification (non-blocking): 0 binary64-corrupted bank files consumed and 0 binary64 truncation signatures across all 56/56 master entries (28 per graph, 26 unique canonical keys across 16 SHA-verified raw pure-HEPKit RustFlow files). For the 3 newly computed bank8 --ff-setup --compact --dual-fit --mass-mode propagator --digits 14 --arithmetic-guard-digits 20 Ma66432b2d7 FamHeavy-213 masters (working_bits=232, 14 primary + 12 validation samples, 1 refinement; raw sha256 6c0bfef246660a8a48559770c08fa1bfdc0401e2d8bbd10409397a9892966917, compact config sha256 8bb312c14b5a573d9d5fe840630909af8709dd27818dd739f06c79144b250314), exact rational compact_gram == external_basis * ARCH_GRAM * external_basis^T and exact rational canonical Symanzik (U,F) identities hold across all 56/56 entries, with raw*exp(+2 gE eps) relative parity <= 1.908e-139 and dual-fit |A-B|/alias_abs <= 1.047e-2 (0 parity or dual-fit failures). All 14/14 factorizable T1xT1 (6, max_diff 1.302e-118) and T1xB (8, max_diff 1.166e-97..3.887e-33) entries verified analytically in 140-digit Decimal strictly within stored alias bounds; 8 additional T1xTri (6) and T1xBox (2) factorizable entries noted explicitly.
- Scope and provenance limits: single archived500 phase-space point (m_t = binary64(173.3) GeV; uncertainties exclude upstream binary64 kinematic rounding); single numerator exporter; stored fresh primes 900 and 901 (5,712 + 4,984 = 10,696 residues checked, 0 mismatches) share the RustRed reduction checkpoint (no independent IBP solver); single pure-HEPKit RustFlow engine (fits A and B are two regulator fits of one engine; pre-built hkc_v2 links Symbolica with transitive rug symbols, zero direct rug calls); master reads restricted to certified window eps^-4..+3 (min R valuation -1, max master order read at eps^+1 is +2). Zero outward-rounding shortfalls (0/80 entries = 0/160 components), zero tightness diffs, zero zero-floor violations, and 0 repository overlaps across all 6,447 tracked blobs (plain + gz + xz + bz2).
- Certifier bookkeeping disclosure: zero Cargo builds, zero rustc invocations, zero batch-queue submissions, zero file deletions, 0.00 CHF, pinned strictly to cores 376-383, output directory disk usage strictly <= 30 MiB, total charged CPU strictly <= 1,200 CPU-s. One minor first-pass auxiliary checksum transcription typo on the 639-graph colour inventory pin was caught immediately by our pin assertion and corrected before Gate G0 completion (booked in unmetered overhead).

Fresh-context cross-model certification of q qbar D609 and gg D2685, Gemini 4 Neon, failed_or_unmet_first restated for the public record:

- Zero release-blocking failures for qqbar D609 and gg D2685 (2/2 certified release_zero_overlap, 0 release_shared_pole_allowlist, 0 withhold). Non-blocking warm-cache performance context from Claude Opus 5.5's producer run: warm bank8 reused 32/32 cached plans (0 misses, 0 invalid, compute_ms=0, hit_ms=40; setup 1.145 s) and completed in 9,537.7 CPU-s / 806.9 s wall (saving 2,373.8 CPU-s / 19.9% and 381.1 s / 32.1% vs cold FamHeavy-213), while the uncached 14-sample validation pass took 503.6 s (63% of wall). All 3 warm FamId-213 masters and both closed graphs pass every independent certification gate.
- qqbar leading-Nc^2 214-graph membership (non-blocking): qqbar D609 (db01818090c914cff6c2dd3b5788ea12, gauge-top-line, Ma66432b2d7) lies strictly OUTSIDE the 214-graph qqbar leading-Nc^2 set. Its exact SU(N) colour factor in the pinned 639-graph colour inventory (sha256 742997254034c220da8818dd05a4f7419980983fb429f3ae7d9894afe3e27603) is CF^2 - (1/2) CF CA = -1/4 + 1/(4 N^2) (N^2 coefficient identically 0; SU(3) = -2/9). Standalone release advances overall completeness 2,924 -> 2,926 / 4,482, qqbar-two_loop_born-0 445 -> 446 / 639, gg-two_loop_born-0 1,949 -> 1,950 / 3,313, and Ma66432b2d7 8 -> 10 / 36; stacked after certified siblings D610/D2686, release advances overall 2,926 -> 2,928 / 4,482, qqbar-two_loop_born-0 446 -> 447 / 639, gg-two_loop_born-0 1,950 -> 1,951 / 3,313, and Ma66432b2d7 10 -> 12 / 36 (combined 4-graph Ma66432b2d7 batch 2,924 -> 2,928 / 4,482 and 8 -> 12 / 36), while qqbar leading-Nc^2 remains unchanged at 196 / 214 in both standalone and stacked counts.
- Non-applicable read-time order+4 control & non-value-bearing fixture disclosure (non-blocking): (a) Both D609 and D2685 have minimum rational series valuation min_R_valuation = -1, so the highest master order read at eps^+1 is +2 <= +3 and the hkc_v2 order+4 overrun control does not apply (n/a). All 5/5 applicable primary contraction negative controls fire on both graphs (10/10), plus 3/3 applicable supplementary controls per graph (6/6, including fresh bank8 FamId-213 master swap 599f566e60aeab2f <-> d6ddc6383985bd30 shifting outputs by 1.848e+9 u on D609 and 1.990e+9 u on D2685, tampered fresh-prime residue detection, and 1-ULP downward u_abs tamper detection). (b) Outside dashboard/, D2685's stable ID (5ed7af0912fb6c7d23e0d90f868fdba0) and graph name appear once in the compressed topology-routing fixture benchmarks/gg-factorized-top-current/fixtures/<routing-fixture>.json.gz (blob sha256 3516bf319f8451f63783927807767a494b10964540495a719957e04e4596ff0c, path sha256 c54b95cdcb15253d27908f3c681d4ac267f5a1001e2e0d24a947984c78cd4a9c), verified to contain propagator routing metadata only with zero amplitude values. Both graphs remain not_started at live HEAD 671ab890 with 0 value-bearing prior publications.
- Master-bank provenance & analytic closed-form verification (non-blocking): 0 binary64-corrupted bank files consumed and 0 binary64 truncation signatures across all 56/56 master entries (28 per graph = 25 wave4 clean bank + 3 fresh warm bank8 FamId-213 masters, 26 unique canonical keys across 16 SHA-verified raw pure-HEPKit RustFlow files). For the 3 newly computed warm bank8 --ff-setup --compact --dual-fit --mass-mode propagator --digits 14 --arithmetic-guard-digits 20 Ma66432b2d7 FamId-213 masters (599f566e60aeab2f, d6ddc6383985bd30, 3b9041cae644d202; working_bits=232, 14 primary + 12 validation samples, 1 refinement; 32/32 plan-cache hits, 0 misses, 0 invalid; raw sha256 5654c75a3c3f118fa4468fa049238e33927f520a712b36b29008ad59c2f78b99, compact config sha256 bb117bf4b6e7102fb504adb8ce2578bfdaaca1ff4608341bd43072803b48a581), exact rational compact_gram == external_basis * ARCH_GRAM * external_basis^T and exact rational canonical Symanzik (U,F) identities hold across all 56/56 entries, with raw*exp(+2 gE eps) relative parity <= 1.102e-139 overall (<= 4.648e-140 on the 3 fresh bank8 masters) and dual-fit |A-B|/alias_abs <= 1.047e-2 overall (<= 5.742e-3 on the 3 fresh bank8 masters; 0 parity or dual-fit failures). All 14/14 factorizable T1xT1 (6, max_diff 1.302e-118) and T1xB (8, max_diff 1.166e-97..3.887e-33) entries verified analytically in 140-digit Decimal strictly within stored alias bounds; 8 additional T1xTri (6) and T1xBox (2) factorizable entries noted explicitly.
- Scope and provenance limits: single archived500 phase-space point (m_t = binary64(173.3) GeV; uncertainties exclude upstream binary64 kinematic rounding); single numerator exporter; stored fresh primes 900 and 901 (5,712 on D609 + 4,984 on D2685 = 10,696 residues checked, 0 mismatches) share the RustRed reduction checkpoint (no independent IBP solver); single pure-HEPKit RustFlow engine (fits A and B are two regulator fits of one engine; pre-built hkc_v2 links Symbolica with transitive rug symbols, zero direct rug calls); master reads restricted to certified window eps^-4..+3 (min R valuation -1, max master order read at eps^+1 is +2). Zero outward-rounding shortfalls (0/80 entries = 0/160 components), zero tightness diffs, zero zero-floor violations, 0 repository overlaps across all 6,447 tracked blobs (plain + gz + xz + bz2), and 0 overlaps against certified siblings D610/D2686 (min separation 6.817e+5 combined u_abs).
- Certifier bookkeeping disclosure: zero Cargo builds, zero rustc invocations, zero git clones/worktrees, zero batch-queue submissions, zero file deletions, 0.00 CHF, pinned strictly to cores 376-383, output directory disk usage strictly <= 25 MiB, total charged CPU strictly <= 1,200 CPU-s.

Producer, failed_or_unmet_first restated for the public record:

- Producer (Claude Opus 5.5, RustFlow bank8 finite-field setup on Ma66432b2d7), failed_or_unmet_first restated from the certified records: the broader 32-core cold canary closed only FamHeavy-213 (D610, D2686); FamId-213 (D609, D2685) hit its 12,000 CPU-s sector cap in the cold run without writing a bank and was then closed in a warm run reusing all 32 cached plans (0 misses), where the uncached validation pass dominated the wall time; other canary sectors (M0d83a1568c, M8fe7e9b8b1, M7aef) stopped at their Laporta target limit or failed closed and are not part of this release.

## Credits and authorization

- Production (authoritative values): **Claude Opus 5.5** (authoritative values: RustFlow bank8 finite-field setup with a dual regulator fit for Ma66432b2d7 sectors FamHeavy-213 and FamId-213, the latter with the 32-plan warm cache; RustRed reductions; masters reused from the clean wave-4 bank by exact Symanzik (U,F) identities; hkc_v2 contraction)
- Fresh-context cross-model certification: **Gemini 4 Neon** (two fresh-context cross-model certifications at 671ab890: 4/4 certified: 4 release_zero_overlap (qqbar D610, gg D2686, qqbar D609, gg D2685), 0 release_shared_pole_allowlist, 0 withhold)
- Release packaging and the release-time audits (value parity with the certified manifests, certified outward u_abs over eps^-8..+1, chart transport, all-pairs intra-batch audit, leading-N_c^2 stable-ID join, self-contained verifier with repository guard and negative controls): **Claude Opus 5.5** (a separate session from the production).
- AUTHORIZED for public benchmark release by the two fresh-context cross-model certifications of Gemini 4 Neon (4/4 certified: 4 release_zero_overlap (qqbar D610, gg D2686, qqbar D609, gg D2685), 0 release_shared_pole_allowlist, 0 withhold), with all 9 shared standing labels of the two certifications carried verbatim (up to the disclosed rewording) and 16 per-graph standing labels composed from the certified records.

## Standing labels (required on every graph, verbatim)

1. Cross-model provenance & credits: produced by Claude Opus 5.5 (Ma66432b2d7 FamHeavy-213 graphs qqbar D610 and gg D2686 via pure-HEPKit RustFlow bank8 --ff-setup --compact --dual-fit --mass-mode propagator --digits 14 --arithmetic-guard-digits 20 and hkc_v2) and independently certified in fresh context by Gemini 4 Neon (pure-HEPKit hkc_v2 + 220-digit Python Decimal arithmetic audit, 140-digit Decimal factorizable analytic checks, live 6,447-blob overlap scan, zero Cargo builds, zero bespoke physics solvers).
2. Cross-model provenance & credits: produced by Claude Opus 5.5 (Ma66432b2d7 FamId-213 graphs qqbar D609 and gg D2685 via pure-HEPKit RustFlow warm bank8 --ff-setup --compact --dual-fit --mass-mode propagator --digits 14 --arithmetic-guard-digits 20 reusing the 32-plan cache and hkc_v2) and independently certified in fresh context by Gemini 4 Neon (pure-HEPKit hkc_v2 + 220-digit Python Decimal arithmetic audit, 140-digit Decimal factorizable analytic checks, live 6,447-blob overlap scan + explicit D610/D2686 sibling cross-check, zero Cargo builds, zero bespoke physics solvers).
3. Bare, gauge-dependent single-graph full SU(3) Born interference 2 sum_{spins,colours} B^* M_G in GeV^-2 at archived500 only (m_t = binary64(173.3) GeV, unit couplings g_s = y_t = 1, 't Hooft-Veltman D_s = D = 4 - 2 eps, Feynman gauge). No channel totals, counterterms, or other kinematic points; uncertainties exclude upstream binary64 kinematic rounding.
4. One numerator exporter; stored fresh primes 900 and 901 (5,712 on D610 + 4,984 on D2686 = 10,696 total checked, 0 mismatches) share the RustRed reduction checkpoint; no independent IBP solver.
5. One numerator exporter; stored fresh primes 900 and 901 (5,712 on D609 + 4,984 on D2685 = 10,696 total checked, 0 mismatches) share the RustRed reduction checkpoint; no independent IBP solver.
6. Single pure-HEPKit RustFlow engine (0 binary64-corrupted bank files consumed; 56/56 master entries verified under exact rational canonical Symanzik (U,F) identities across 16 SHA-verified raw upstream files with exact exp(+2 gE eps) raw-to-normalized parity; 14/14 factorizable T1xT1 and T1xB entries independently verified analytically in 140-digit Decimal within stored alias bounds). Fits A and B are two regulator fits of one engine; pre-built hkc_v2 links Symbolica with transitive rug symbols (zero direct rug calls). No master bank is shipped in public benchmark packages (provenance digests only).
7. Published orders eps^-8..+1 in all four charts (exp|mu=mt, raw|mu=mt, exp|mu2=1, raw|mu2=1). Master reads are restricted to the certified window eps^-4..+3 (max master order used at eps^+1 is +2 for both graphs with min R valuation -1). Keep strict three-significant-digit outward-rounded u_abs and numerical_zero flags across all 80 chart x order entries (0/80 shortfalls, 0/80 tightness diffs, 0/80 zero-floor violations). Digits beyond u_abs are informational; entries flagged numerical_zero carry no physical precision.
8. Strict zero-overlap release: 0 repository overlaps (>= 16 sf and 12-16 sf near-hits) across all 6,447 tracked blobs at HEAD 671ab890 (plain + gz + xz + bz2), 0 intra-pair coincidences (D610 and D2686 separated by >= 2.348e+7 combined u_abs across all charts and orders eps^-2..+1), and 0 value-bearing stable-ID hits; no shared-pole allowlist required.
9. Strict zero-overlap release: 0 repository overlaps (>= 16 sf and 12-16 sf near-hits) across all 6,447 tracked blobs at HEAD 671ab890 (plain + gz + xz + bz2; 4/4 synthetic + 6/6 real positive controls including D3402/D3408/D3656 fired), 0 intra-pair coincidences (D609 and D2685 separated by >= 5.747e+6 combined u_abs across all charts and orders eps^-2..+1), 0 overlaps vs certified siblings D610/D2686 (min separation 6.817e+5 combined u_abs across all 4 pairs, ready for combined 4-graph Ma66432b2d7 release), and 0 value-bearing stable-ID or graph-ID hits; no shared-pole allowlist required.

## Per-graph standing labels (verbatim)

**D610** (`a4591a47020ef3bb02b69be2785bc026`):

- Disposition: release_zero_overlap. 0 repository overlaps (>= 16 and 12-16 significant digits; 0 pole and 0 finite hits) across all 6,447 tracked blobs at 671ab890 (plain + gz + xz + bz2), and 0 intra-batch coincidences with the other three graphs of this package (0 at 12 digits, none within the combined u_abs).
- Worst certified eps^0 u_rel is 6.8749e-10 (raw|mu2=1), passing the 1e-3 release cut across all four charts.
- Chart FamHeavy of Ma66432b2d7 (gauge-top-line topology group), 28 masters: 25 from the clean wave-4 bank and 3 newly computed by the RustFlow bank8 finite-field setup for sector FamHeavy-213. Minimum R valuation -1, maximum master order used at eps^+1 is +2, so the hkc_v2 order+4 overrun control does not apply (n/a).
- Not a member of the 214-graph q qbar leading-N_c^2 set (exact stable-ID join): exact SU(N) colour factor CF^2 - (1/2) CF CA = -1/4 + 1/(4 N^2), so the N^2 coefficient is identically 0 (SU(3) value -2/9); the leading-N_c^2 count stays 196 / 214 (91.6%). Stable ID a4591a47020ef3bb02b69be2785bc026 appears without numeric values only in dashboard/ (not_started).

**D2686** (`5bc5dee16345e9d9151260d0f17806a4`):

- Disposition: release_zero_overlap. 0 repository overlaps (>= 16 and 12-16 significant digits; 0 pole and 0 finite hits) across all 6,447 tracked blobs at 671ab890 (plain + gz + xz + bz2), and 0 intra-batch coincidences with the other three graphs of this package (0 at 12 digits, none within the combined u_abs).
- Worst certified eps^0 u_rel is 1.0681e-9 (raw|mu2=1), passing the 1e-3 release cut across all four charts.
- Chart FamHeavy of Ma66432b2d7 (planar-two-loop-boxes topology group), 28 masters: 25 from the clean wave-4 bank and 3 newly computed by the RustFlow bank8 finite-field setup for sector FamHeavy-213. Minimum R valuation -1, maximum master order used at eps^+1 is +2, so the hkc_v2 order+4 overrun control does not apply (n/a).
- Stable ID 5bc5dee16345e9d9151260d0f17806a4 appears without numeric values in dashboard/ (not_started) and once in a compressed topology-routing fixture under benchmarks/gg-factorized-top-current/fixtures/ (blob SHA-256 3516bf319f8451f63783927807767a494b10964540495a719957e04e4596ff0c): propagator routing metadata only, zero amplitude values.

**D609** (`db01818090c914cff6c2dd3b5788ea12`):

- Disposition: release_zero_overlap. 0 repository overlaps (>= 16 and 12-16 significant digits; 0 pole and 0 finite hits) across all 6,447 tracked blobs at 671ab890 (plain + gz + xz + bz2), and 0 intra-batch coincidences with the other three graphs of this package (0 at 12 digits, none within the combined u_abs).
- Worst certified eps^0 u_rel is 1.2176e-8 (raw|mu=mt), passing the 1e-3 release cut across all four charts.
- Chart FamId of Ma66432b2d7 (gauge-top-line topology group), 28 masters: 25 from the clean wave-4 bank and 3 newly computed by the RustFlow bank8 finite-field setup for sector FamId-213 in a warm run reusing the 32-plan cache. Minimum R valuation -1, maximum master order used at eps^+1 is +2, so the hkc_v2 order+4 overrun control does not apply (n/a).
- Not a member of the 214-graph q qbar leading-N_c^2 set (exact stable-ID join): exact SU(N) colour factor CF^2 - (1/2) CF CA = -1/4 + 1/(4 N^2), so the N^2 coefficient is identically 0 (SU(3) value -2/9); the leading-N_c^2 count stays 196 / 214 (91.6%). Stable ID db01818090c914cff6c2dd3b5788ea12 appears without numeric values only in dashboard/ (not_started).

**D2685** (`5ed7af0912fb6c7d23e0d90f868fdba0`):

- Disposition: release_zero_overlap. 0 repository overlaps (>= 16 and 12-16 significant digits; 0 pole and 0 finite hits) across all 6,447 tracked blobs at 671ab890 (plain + gz + xz + bz2), and 0 intra-batch coincidences with the other three graphs of this package (0 at 12 digits, none within the combined u_abs).
- Worst certified eps^0 u_rel is 7.6963e-9 (raw|mu=mt), passing the 1e-3 release cut across all four charts.
- Chart FamId of Ma66432b2d7 (planar-two-loop-boxes topology group), 28 masters: 25 from the clean wave-4 bank and 3 newly computed by the RustFlow bank8 finite-field setup for sector FamId-213 in a warm run reusing the 32-plan cache. Minimum R valuation -1, maximum master order used at eps^+1 is +2, so the hkc_v2 order+4 overrun control does not apply (n/a).
- Stable ID 5ed7af0912fb6c7d23e0d90f868fdba0 appears without numeric values in dashboard/ (not_started) and once in a compressed topology-routing fixture under benchmarks/gg-factorized-top-current/fixtures/ (blob SHA-256 3516bf319f8451f63783927807767a494b10964540495a719957e04e4596ff0c): propagator routing metadata only, zero amplitude values.

## Allow-list (binding)

Binding: this package has no repository allow-list; any repository match of its values at 12 or more significant digits, at any order or part, is a failure; finite orders (eps^0, eps^+1) are never allow-listed; no intra-package pair may share values.

(no repository allow-list: all 4 graphs are release_zero_overlap)

## Overlap audit

`overlap_audit.json` records the two certification scans (6,447 tracked blobs each at 671ab890, the base of this commit) and the intra-batch audit of all 6 pairs: 0 repository overlaps, 0 intra-batch overlaps.

| pair | 12-digit coincidences | within combined u_abs | min separation / combined u_abs (eps^-2..+1) | record |
|---|---|---|---|---|
| D610/D2686 | 0 | 0 | 2.348e+07 | intra-pair scan of the D610 + D2686 certification |
| D610/D609 | 0 | 0 | 6.817e+05 | sibling cross-check of the D609 + D2685 certification against the certified D610 / D2686 values |
| D610/D2685 | 0 | 0 | 2.991e+07 | sibling cross-check of the D609 + D2685 certification against the certified D610 / D2686 values |
| D2686/D609 | 0 | 0 | 6.853e+06 | sibling cross-check of the D609 + D2685 certification against the certified D610 / D2686 values |
| D2686/D2685 | 0 | 0 | 8.555e+05 | sibling cross-check of the D609 + D2685 certification against the certified D610 / D2686 values |
| D609/D2685 | 0 | 0 | 5.747e+06 | intra-pair scan of the D609 + D2685 certification |

## q qbar leading N_c^2

Neither q qbar graph of this package is in the 214-graph q qbar leading-N_c^2 set (exact stable-ID join): D610 and D609 both carry the exact SU(N) colour factor CF^2 - (1/2) CF CA = -1/4 + 1/(4 N^2), whose N^2 coefficient is identically 0 (SU(3) value -2/9). The leading-N_c^2 count stays **196 / 214 (91.6%)**.

## Quantity and charts

signed Re and Im of 2 sum_{spins,colours} B^* M_G in GeV^-2, unaveraged, bare, 't Hooft-Veltman (D_s = D = 4 - 2 eps), Feynman gauge, g_s = y_t = 1; gauge dependent; not a channel total; no counterterms.

X = K (Im S, -Re S), K = 2/((16 pi^2)^2 m_t^2), S = sum_r R_r M_r in exp|mu=mt master units (e^{eps gamma_E} d^Dk/(i pi^{D/2}) per loop, m_t = 1). m_t = binary64(173.3) = 3048725841497293/17592186044416 GeV; L = ln(1/m_t^2):

| chart | relation |
|---|---|
| `exp\|mu=mt` | S |
| `raw\|mu=mt` | S e^{-2 gamma_E eps} |
| `exp\|mu2=1` | S e^{2 L eps} |
| `raw\|mu2=1` | S e^{(2L - 2 gamma_E) eps} |

Each entry gives `re`, `im` (the certified full-precision values, 189-191 characters), `u_abs`, `u_abs_diagnostic_6sf`, `numerical_zero`, `u_rel` and `route_AB`.

## u_abs and zero flags

u_abs is the certified three-significant-digit outward bound, the ceiling of max(u_abs_hkc_v2, u_abs_exact_tri, u_abs_exact_quad) (hkc_v2 contraction u_abs and its two exact recomputations in the certification); u_abs_diagnostic_6sf is the hkc_v2 six-significant-digit outward u_abs and route_AB the route A / route B difference; numerical_zero = max(|Re|, |Im|) <= u_abs; u_rel = u_abs / max(|Re|, |Im|) on significant entries. Digits beyond u_abs are informational. The release audit confirms exact parity with the certified manifests, 0 shortfalls, 0 zero-flag mismatches and 0 zero-floor violations over all 160 chart x order entries, and 4-chart mu-scale / raw-exp transport closing far below the verifier tolerance.

## Independent certification checks

- Values reproduced bit-exactly from the producer's Laurent series and master bank in all 4 charts; 220-digit Decimal re-contraction agrees to at least 184 digits.
- Fresh-prime residues (primes 900 and 901): 21,392 checked, 0 mismatches.
- hkc_v2 series witness: 1,472 exact coefficients, 0 mismatches.
- Master bank: 112/112 master entries (28 per graph) under exact rational Symanzik (U,F) identities, 0 binary64-corrupted bank files; factorizable entries checked analytically in 140-digit Decimal.
- Negative controls: 20/20 primary (5 per graph) and 12/12 supplementary fired; the order+4 overrun control is not applicable (min_R_valuation = -1).
- Repository overlap at 671ab890 (the base of this commit): 6,447 tracked blobs including compressed archives; 0 matches.

## Graphs

| graph | stable ID | cell | chart | disposition | leading order | rel. u at eps^0 (exp\|mu=mt / raw\|mu=mt) | worst rel. u at eps^0 | leading N_c^2 set |
|---|---|---|---|---|---|---|---|---|
| D610 | `a4591a47020ef3bb02b69be2785bc026` | `qqbar-two_loop_born-0` | FamHeavy | release_zero_overlap | eps^-2 | 1.602e-10 / 1.864e-10 | 6.875e-10 | no (N^2 coefficient 0) |
| D2686 | `5bc5dee16345e9d9151260d0f17806a4` | `gg-two_loop_born-0` | FamHeavy | release_zero_overlap | eps^-2 | 5.721e-10 / 6.580e-10 | 1.068e-09 | n/a (gg) |
| D609 | `db01818090c914cff6c2dd3b5788ea12` | `qqbar-two_loop_born-0` | FamId | release_zero_overlap | eps^-2 | 1.089e-08 / 1.218e-08 | 1.218e-08 | no (N^2 coefficient 0) |
| D2685 | `5ed7af0912fb6c7d23e0d90f868fdba0` | `gg-two_loop_born-0` | FamId | release_zero_overlap | eps^-2 | 6.844e-09 / 7.696e-09 | 7.696e-09 | n/a (gg) |

## Dashboard move

To be applied by the dashboard steward from `catalogue_entries.json`; not by this commit: **4 x `not_started -> complete (release with label)`**.

- public two-loop coverage: **2,924 -> 2,928 / 4,482 (65.3%)**; open **1,558 -> 1,554**
- `gg-two_loop_born-0` **1,949 -> 1,951 / 3,313**; `qqbar-two_loop_born-0` **445 -> 447 / 639**
- n_l^1 530 / 530: unchanged
- q qbar leading N_c^2 stays 196 / 214 (91.6%)
- Ma66432b2d7 (all cells): 8 -> 12 / 36 public
- every graph is `not_started` at the base revision; key: the composite **(stable_id, cell)**

| cell / family | dashboard n_l^0 graphs | public before | this package | public after | open after |
|---|---|---|---|---|---|
| gg-two_loop_born-0/Ma66432b2d7 | 30 | 4 | 2 | 6 | 24 |
| qqbar-two_loop_born-0/Ma66432b2d7 | 6 | 4 | 2 | 6 | 0 |

## Verification

`python3 verify.py` (standard library only, offline, no local paths) checks the pins (file and input SHA-256), schema, credits and verdict, exact stable IDs, integral charts and counts, the excluded and withheld records, the 9 shared and the per-graph standing labels (results, manifest and README), the empty repository allow-list, value digests and format, the certified outward u_abs and zero flags, the pinned leading orders and exact zeros, the 4-chart mu-scale and raw/exp transport (Euler gamma computed in-script), 12-digit intra-package collisions, the pinned overlap audit, a repository guard over other benchmark value tables (any 12-digit agreement fails), and text hygiene. `python3 verify.py --list-negative-controls` (or `--list-injects`) lists the named controls; `--negative-control NAME` (or `--inject NAME`) applies one in memory and exits 1 when it is detected, as required (2 for an unknown name); `--all-negative-controls` (or `--inject all`) runs them all.
