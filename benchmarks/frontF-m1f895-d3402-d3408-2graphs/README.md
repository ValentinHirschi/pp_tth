# Front F M1f895bd8b0 rescue: D3402 and D3408 (gg, closes 8/8 of the 6-line set; shared eps^-2 / eps^-1 Re poles allow-listed)

Bare single-graph full SU(3) Born interferences of **2** two-loop n_l^0 gg graphs, **D3402 and D3408** of the integral family **M1f895bd8b0** (chart FamId, 6 lines, cell `gg-two_loop_born-0`), at the archived 500 GeV event, orders eps^-8..eps^+1 in 4 charts. Both were withheld at eps^0 u_rel > 1e-3 in `benchmarks/frontF-wave2-m1f895-6graphs`; the precision rescue brings them to 8.1578e-07 and 4.3815e-07, closing **8/8** of the 6-line M1f895bd8b0 Front F set. Produced by **Claude Opus 5.5**, independently certified (fresh context, cross-model) by **Gemini 4 Neon**: **2/2 release_shared_pole_allowlist, 0 withhold**. Public two-loop count **2,834 -> 2,836 / 4,482 (63.3%)**; `gg-two_loop_born-0` **1,879 -> 1,881 / 3,313**; `qqbar-two_loop_born-0` **425 -> 425 / 639** (unchanged); n_l^1 530 / 530 unchanged; open **1,648 -> 1,646**.

## failed_or_unmet_first

Release steward (Claude Opus 5.5):

- Rescue of two graphs previously withheld at eps^0 u_rel > 1e-3 in benchmarks/frontF-wave2-m1f895-6graphs: D3402 and D3408 now certify at 8.1578e-07 and 4.3815e-07; this closes 8/8 of the 6-line M1f895bd8b0 Front F set.
- Release-time allow-list additions (disclosed, not hidden): the certification scanned fc30cbbc, before benchmarks/frontF-wave4-12graphs-m196db-m7eb6 (a547f750) and before this release. The re-scan finds new pole-order matches, each resolved to a distinct, non-isomorphic partner and added in P4_allow_list_release_time_additions: D3402/D3463 (M7eb61ca3e7, eps^-2 re); D3402/D3457 (M9eb936c31b, eps^-2 re). Finite parts are never shared (eps^0 separated by at least 6.819e+4 x the combined u_abs).
- Release-time overlap re-scan at a547f750 (the base of this release; it includes benchmarks/frontF-wave4-12graphs-m196db-m7eb6): one linear pass over 6,359 tracked files (4668 plain, 1682 gz, 9 xz; 2,638,321,640 bytes decoded, 0 read errors), tuple keys (decimal exponent, 11-digit prefix), Re and Im separately, every chart and order eps^-8..+1, all 59 graphs of the release at once; synthetic (plain, gzip, xz, bzip2, x10 mantissa) and real-container (plain, gzip, xz) positive controls fired. This package: 520 token matches at 12 or more digits (164 at 16 or more), all at pole orders and all inside the normalised allow-list; 0 eps^0 / eps^+1 matches; 0 numerical-zero-order matches; 0 undocumented matches.
- Precision: worst eps^0 u_rel (max over the four charts) is 8.1578e-07 (D3402); every graph is at or below the 1e-3 release cut. Outward u_abs: all 80 chart x order entries carry the certified three-significant-digit outward u_abs and zero flags (value parity with the producer: 0 differences; 0 shortfalls; 0 zero-floor violations).
- Dashboard not updated by this commit (by design): 2 pending moves for the dashboard steward after the moves of frontF-wave3-mc49b-4graphs, frontF-wave4-12graphs-m196db-m7eb6; public two-loop 2,834 -> 2,836 / 4,482 (63.3%), open 1,648 -> 1,646.

Independent cross-model certification, Gemini 4 Neon, failed_or_unmet_first restated for the public record:

- Batch A (D3402, D3408; gg M1f895bd8b0 FamId) shared poles at BOTH eps^-2 Re and eps^-1 Re: both graphs share eps^-2 Re (39.08-39.31 digits) and eps^-1 Re (36.74-37.85 digits, <= 1.840e-37 relative) across all four charts with their same-chart M1891882c8a FamId partners (D3402/D3382, D3408/D3413) in benchmarks/frontF-part2-m1891-8graphs/results.json, plus eps^-2 Re-only partners (5 additional for D3402; 8 additional for D3408, including D3455 in benchmarks/frontF-wave2-m1f895-6graphs/results.json and D3448 in benchmarks/frontF-part2-m1891-8graphs/results.json). Certified as genuinely non-isomorphic two-loop graphs (distinct stable IDs and families, non-isomorphic Symanzik F polynomials 19 vs 24 monomials, 12 vs 17 nonzero masters, Im numerically zero, eps^0 separated by 1.613e+3-4.255e+5 and eps^+1 by 2.821e+3-1.266e+5 combined u_abs; D3408/D3455 separated at eps^-1..+1 by 6.690e+2-1.756e+4). P4_allow_list authorizes listed pole partners ONLY, never finite (eps^0, eps^+1).
- Batch B (D403, D417; qqbar Md5b063bf99 FamId) eps^+1 genuinely omitted (eps0_only, D0707 precedent) and exponent-stripped mantissa pole matches: both graphs have exact non-cancelling R(eps) valuation -3 on the symmetric pair of 3-line massless sunset masters [0,1,0,1,1,0,0,0,0,0,0] and [1,0,1,0,0,1,0,0,0,0,0] (identical positive rational leading coefficients), so eps^+1 genuinely requires master order +4 > +3 outside the certified [-4, +3] master window (verified by hkc_v2 exit-5 read-time rejection); only orders eps^-8..0 are certified. Live scan at fc30cbbc finds 0 exact same-exponent overlaps across all 6,351 blobs; exponent-stripped mantissa scanning finds negative-order matches only (eps^-4 Re at factor +10 vs planar T1 D396/D410 eps^-4 Re and factor -10 vs planar M292c53ee32 D402/D404/D416/D418 eps^-3 Re, plus eps^-3 Im = 2*pi*Re(eps^-4) to 4.828e-44 at factor -10 vs M292c53ee32 eps^-2 Im), with eps^0 separated by 8.122e+7-7.587e+9 combined u_abs. Listed in P4_allow_list to prevent exponent-stripped scanner false halts; eps^0 is never allow-listed.
- Non-value-bearing stable-ID occurrence: D3402 and D3408 stable IDs appear once outside dashboard/ in a non-value-bearing topology-routing fixture under benchmarks/gg-factorized-top-current/fixtures/ (propagator routing metadata only, zero numeric values). All four graphs are not_started in dashboard/ and absent from every value-bearing benchmark file at fc30cbbc.
- Scope and provenance limits: single archived500 phase-space point (m_t = binary64(173.3) GeV; uncertainties exclude upstream binary64 kinematic rounding); single numerator exporter and single RustFlow engine; fresh primes 900 and 901 share the reduction checkpoint (no independent IBP solver); master reads restricted to eps^-4..+3. Zero producer outward-rounding shortfalls (0/152 chart x order entries) and 0 zero-floor violations.
- Upstream producer context (zero impact on these 4 certified graphs): both upstream producer runs missed their broader new-sector production goals (0 new Front D Wave 4 graphs; D3447 remains held; 0 new Front E/J sectors converged) and scanned earlier HEAD 1f7ef009 before benchmarks/frontF-wave3-mc49b-4graphs landed at fc30cbbc. This certification rescanned live HEAD fc30cbbc (6,351 blobs, 0 read errors) with 0 hits against frontF-wave3-mc49b-4graphs.
- Certifier bookkeeping disclosure: two intermediate executions of the partner-resolution script exited early on JSON list-indexing and separation-threshold adjustments (~36 CPU-s upper bound) before the clean passing run (17.877 CPU-s); booked explicitly in total charged CPU (<= 200 CPU-s against the 2,400 CPU-s cap).

Producer (Claude Opus 5.5), failed_or_unmet_first restated for the public record:

- The pinned producer results file carries no failed_or_unmet_first list; the certification restates the producer context (its fifth item above).

## Credits and authorization

- Producer: **Claude Opus 5.5** (Front D wave 4 precision rescue: RustRed reductions, RustFlow masters with exact Symanzik (U, F) reuse, hkc_v2 contraction)
- Independent cross-model certification: **Gemini 4 Neon** (independent fresh-context cross-model certification at fc30cbbc: 2/2 release_shared_pole_allowlist, 0 withhold)
- Release packaging and the release-time audits (certified outward u_abs over eps^-8..+1, value parity with the producer, chart transport, repository-wide overlap re-scan at a547f750 with cross-package checks over the five packages of this release, self-contained verifier and negative controls): **Claude Opus 5.5**.
- AUTHORIZED for public benchmark release by the independent cross-model certification of Gemini 4 Neon (2/2 release_shared_pole_allowlist, 0 withhold), with the certified allow-list and all 9 required standing labels carried verbatim (worker tags removed), re-scanned at a547f750 by the release steward.

## Standing labels (required on every graph, verbatim)

1. Bare, gauge-dependent single-graph full SU(3) Born interference 2 sum_{spins,colours} B^* M_G in GeV^-2 at archived500 only (m_t = binary64(173.3) GeV, unit couplings g_s = y_t = 1, 't Hooft-Veltman D_s = D = 4 - 2 eps, Feynman gauge). No channel totals, counterterms, or other kinematic points; uncertainties exclude upstream binary64 kinematic rounding.
2. One numerator exporter; stored fresh primes 900 and 901 share the RustRed reduction checkpoint; no independent IBP solver.
3. Single pure-HEPKit RustFlow engine (zero banned binary64 bank files consumed; all consumed masters verified from clean RustFlow sources under exact Symanzik (U, F) keys; 7/7 factorizable and massless Gamma masters verified analytically to 30-118 digits). Fits A and B do not constitute independent solver validation.
4. Master reads are restricted to the certified window eps^-4..+3. Keep three-significant-digit outward u_abs and numerical_zero flags in all four charts from u_abs_outward_3sig_eps_m8_p1 in this manifest (0/152 residual shortfalls). Digits beyond u_abs are informational; entries flagged numerical_zero carry no physical precision.
5. No master bank is shipped in the public benchmark packages (provenance digests only).
6. Published orders eps^-8..+1 in all four charts (eps^-8..-3 are diagnostic numerical zeros; genuine orders eps^-2..+1). Worst certified eps^0 u_rel is 8.1578e-7 (D3402) and 4.3815e-7 (D3408), well below the 1e-3 release cut, rescuing both graphs previously withheld at >1e-3 in benchmarks/frontF-wave2-m1f895-6graphs.
7. Closes 8/8 (100.0%) of the 6-line M1f895bd8b0 Front F wave-2+rescue set (D3385, D3390, D3434, D3455, D3480, D3483 + D3402, D3408; family census 6 -> 8 / 28 public in gg-two_loop_born-0).
8. Disclose listed real pole partners in P4_allow_list: D3402/D3382 and D3408/D3413 share both eps^-2 Re and eps^-1 Re with M1891882c8a FamId (non-isomorphic: 19 vs 24 Symanzik F monomials, 12 vs 17 nonzero masters, eps^0 and eps^+1 cleanly separated by >= 1.6e+3 combined u_abs), plus listed eps^-2 Re-only partners including D3408/D3455 (FamBeamHeavy) and D3408/D3448. Only listed negative-order real pole partners are allowed, never finite (eps^0, eps^+1) values.
9. D3402 and D3408 stable IDs appear without values in one non-value-bearing topology-routing fixture under benchmarks/gg-factorized-top-current/fixtures/ and in dashboard/ (status not_started).

## Allow-list (binding)

Binding: the only tolerated repository matches of this package's values are the pole-order (eps^<0) matches listed in guard_allow_list_normalised (graph, order, part, file), which is the certified P4_allow_list reduced to exact-exponent matches plus the release-time additions; finite orders (eps^0, eps^+1) are never allow-listed.

| graph | partner | partner stable ID | order | part | relation | digits | files |
|---|---|---|---|---|---|---|---|
| D3402 | D3402/D0343 | `0a7566118625d3c212abca66a4432127` | -2 | re | exact | 15.77 | `benchmarks/gg-crossline-bubbles-wp4/fixtures/values.json`<br>`benchmarks/gg-crossline-bubbles-wp4/producer/runs/summary-final.json.gz`<br>`benchmarks/gg-crossline-bubbles-wp4/review/out/c2/c2-core.json.gz`<br>`benchmarks/gg-wp4-top5-precision-upgrade/results.json` |
| D3402 | D3402/D0441 | `d8bf16505c974847617de5aead98c678` | -2 | re | exact | 13.71 | `benchmarks/nl0-bubble-insertions-massive-hosts/results-pilot.json` |
| D3402 | D3402/D0484 | `f57854bdb75d34838fb9fcce0090ab68` | -2 | re | exact | 13.70 | `benchmarks/nl0-bubble-insertions-massive-hosts/results-pilot.json` |
| D3402 | D3402/D2928 | `87321099c17aec36032852b01e73af43` | -2 | re | exact | 38.88 | `benchmarks/frontD-wave2-partB-14graphs/results.json` |
| D3402 | D3402/D3282 | `d62e2278eeefe2288d9c296cfe2e27ed` | -2 | re | exact | 17.19 | `benchmarks/symanzik-reuse-wave1-29graphs-shared-pole/results.json` |
| D3402 | D3402/D3382 | `c45f61afd2bbeea09bb9154f5a8d9dc1` | -2 | re | exact | 39.08 | `benchmarks/frontF-part2-m1891-8graphs/results.json` |
| D3402 | D3402/D3382 | `c45f61afd2bbeea09bb9154f5a8d9dc1` | -1 | re | exact | 37.85 | `benchmarks/frontF-part2-m1891-8graphs/results.json` |
| D3408 | D3408/D0345 | `f9b176b68f0b2932b028776864f6ea07` | -2 | re | exact | 14.86 | `benchmarks/gg-crossline-bubbles-wp4/fixtures/values.json`<br>`benchmarks/gg-crossline-bubbles-wp4/producer/runs/summary-final.json.gz`<br>`benchmarks/gg-wp4-rem19-d0431-d0432-precision-upgrade/results.json` |
| D3408 | D3408/D0381 | `d385d326a5230d26b1610285f38d341f` | -2 | re | exact | 16.43 | `benchmarks/gg-crossline-bubbles-wp4/fixtures/values.json`<br>`benchmarks/gg-crossline-bubbles-wp4/producer/runs/summary-final.json.gz`<br>`benchmarks/gg-crossline-bubbles-wp4/review/out/c2/c2-core.json.gz`<br>`benchmarks/gg-wp4-rem19-d0431-d0432-precision-upgrade/results.json` |
| D3408 | D3408/D0458 | `fc669b7b4257cacdf757bc666e16fe4a` | -2 | re | exact | 13.73 | `benchmarks/nl0-bubble-insertions-massive-hosts/results-pilot.json` |
| D3408 | D3408/D0473 | `f4ce3ce39e11460d5fc617b05e922d22` | -2 | re | exact | 13.75 | `benchmarks/nl0-bubble-insertions-massive-hosts/results-pilot.json` |
| D3408 | D3408/D2938 | `e6f55cdcead064a2d0d9f764981f9aa7` | -2 | re | exact | 39.01 | `benchmarks/frontD-wave2-partB-14graphs/results.json` |
| D3408 | D3408/D3261 | `30b0519013777868be18d71a911ffddd` | -2 | re | exact | 39.14 | `benchmarks/frontD-wave2-partB-14graphs/results.json` |
| D3408 | D3408/D3413 | `b07771c05688b220e16f5210811b9f79` | -2 | re | exact | 39.31 | `benchmarks/frontF-part2-m1891-8graphs/results.json` |
| D3408 | D3408/D3448 | `26f55fd7d527a416109bc2abcf90f613` | -2 | re | exact | 39.31 | `benchmarks/frontF-part2-m1891-8graphs/results.json` |
| D3408 | D3408/D3455 | `a46def6014353c721f700592f51388eb` | -2 | re | exact | 39.45 | `benchmarks/frontF-wave2-m1f895-6graphs/results.json` |
| D3408 | D3408/D3413 | `b07771c05688b220e16f5210811b9f79` | -1 | re | exact | 37.66 | `benchmarks/frontF-part2-m1891-8graphs/results.json` |
| D3402 | D3402/D3463 | `8c1af918b4e3a39e1c5ba7bba57dd787` | -2 | re | release-time addition | - | `benchmarks/frontF-wave4-12graphs-m196db-m7eb6/results.json` |
| D3402 | D3402/D3457 | `ab1ea1cffb68864cb7cb8573da780a55` | -2 | re | release-time addition | - | `benchmarks/frontF-part3-m9eb-4graphs/results.json` |

Release-time additions (new at a547f750, each proven non-isomorphic; finite parts never shared):

- **D3402/D3463** (`8c1af918b4e3a39e1c5ba7bba57dd787`, M7eb61ca3e7 FamId, published in benchmarks/frontF-wave4-12graphs-m196db-m7eb6 at the overlap-scan revision (dashboard move pending)): eps^-2 re; distinct stable ID and integral family (M1f895bd8b0 vs M7eb61ca3e7); shared orders are poles only; eps^0 separated by at least 6.819e+04 x the combined u_abs in every chart and part.
- **D3402/D3457** (`ab1ea1cffb68864cb7cb8573da780a55`, M9eb936c31b FamBeam, published by this release in benchmarks/frontF-part3-m9eb-4graphs (later commit)): eps^-2 re; distinct stable ID and integral family (M1f895bd8b0 vs M9eb936c31b); shared eps^-2 Re only (39.08 digits); eps^0 separated by at least 9.197e+04 x the combined u_abs.

## Intra-batch disclosures

No intra-batch pair.

No further within-u_abs agreement between graphs of this package.

## Quantity and charts

signed Re and Im of 2 sum_{spins,colours} B^* M_G in GeV^-2, unaveraged, bare, 't Hooft-Veltman (D_s = D = 4 - 2 eps), Feynman gauge, g_s = y_t = 1; gauge dependent; not a channel total; no counterterms.

X = K (Im S, -Re S), K = 2/((16 pi^2)^2 m_t^2), S = sum_r R_r M_r in exp|mu=mt master units (e^{eps gamma_E} d^Dk/(i pi^{D/2}) per loop, m_t = 1). m_t = binary64(173.3) = 3048725841497293/17592186044416 GeV; L = ln(1/m_t^2):

| chart | relation |
|---|---|
| `exp\|mu=mt` | S |
| `raw\|mu=mt` | S e^{-2 gamma_E eps} |
| `exp\|mu2=1` | S e^{2 L eps} |
| `raw\|mu2=1` | S e^{(2L - 2 gamma_E) eps} |

Each entry gives `re`, `im` (verbatim from the producer, about 185 significant digits), `u_abs`, `u_abs_diagnostic_6sf`, `numerical_zero`, `u_rel` and `route_AB`.

## u_abs and zero flags

u_abs is the certified three-significant-digit outward bound (u_abs_outward_3sig_eps_m8_p1 of the certification), equal entry by entry to the producer's published u_abs and never below the producer's 6-digit diagnostic print (u_abs_diagnostic_6sf); numerical_zero = max(|Re|, |Im|) <= u_abs; u_rel = u_abs / max(|Re|, |Im|) on significant entries. Digits beyond u_abs are informational. The release audit confirms value parity of every u_abs with the producer, 0 shortfalls, 0 zero-flag mismatches and 0 zero-floor violations over all 80 chart x order entries, and 4-chart mu-scale / raw-exp transport closing far below the verifier tolerance.

## Graphs

| graph | cell | family | chart | disposition | leading order | worst rel. u at eps^0 | repository matches (orders) |
|---|---|---|---|---|---|---|---|
| D3402 | gg-two_loop_born-0 | M1f895bd8b0 | FamId | release_shared_pole_allowlist | eps^-2 | 8.16e-07 | 212 (eps^-2 re, eps^-1 re) |
| D3408 | gg-two_loop_born-0 | M1f895bd8b0 | FamId | release_shared_pole_allowlist | eps^-2 | 4.38e-07 | 308 (eps^-2 re, eps^-1 re) |

## Repository-wide overlap scan

Release-time overlap re-scan at a547f750 (the base of this release; it includes benchmarks/frontF-wave4-12graphs-m196db-m7eb6): one linear pass over 6,359 tracked files (4668 plain, 1682 gz, 9 xz; 2,638,321,640 bytes decoded, 0 read errors), tuple keys (decimal exponent, 11-digit prefix), Re and Im separately, every chart and order eps^-8..+1, all 59 graphs of the release at once; synthetic (plain, gzip, xz, bzip2, x10 mantissa) and real-container (plain, gzip, xz) positive controls fired. This package: 520 token matches at 12 or more digits (164 at 16 or more), all at pole orders and all inside the normalised allow-list; 0 eps^0 / eps^+1 matches; 0 numerical-zero-order matches; 0 undocumented matches.

## Dashboard move

To be applied by the dashboard steward from `catalogue_entries.json`, after the pending moves of `benchmarks/frontF-wave3-mc49b-4graphs`, `benchmarks/frontF-wave4-12graphs-m196db-m7eb6`; not by this commit: **2 x `not_started -> complete (release with label)`**.

- public two-loop coverage: **2,834 -> 2,836 / 4,482 (63.3%)**; open **1,648 -> 1,646**
- `gg-two_loop_born-0` **1,879 -> 1,881 / 3,313**; `qqbar-two_loop_born-0` **425 -> 425 / 639** (unchanged)
- n_l^1 530 / 530: unchanged
- families: gg-two_loop_born-0/M1f895bd8b0: 6 -> 8 / 28 public
- every graph is `not_started` at the base revision; key: the composite **(stable_id, cell)**

| cell / family | dashboard n_l^0 graphs | public before | this package | public after | open after |
|---|---|---|---|---|---|
| gg-two_loop_born-0/M1f895bd8b0 | 28 | 6 | 2 | 8 | 20 |

## Verification

`python3 verify.py` (standard library only, offline, no local paths) checks the pins (file and input SHA-256), schema, credits and verdict, exact stable IDs, integral charts and counts, the excluded and withheld records, the 9 standing labels (results, manifest and README), the certified allow-list (verbatim) and its normalised guard form, the release-time additions, the intra-batch disclosures, value digests and format, the certified outward u_abs and zero flags, the pinned leading orders and exact zeros, the 4-chart mu-scale and raw/exp transport (Euler gamma computed in-script), 12-digit intra-batch collisions, a repository guard over other benchmark value tables and the allow-listed partner files (any 12-digit agreement fails unless it is listed for that graph, order, part and file), and text hygiene. `python3 verify.py --list-negative-controls` lists the named controls; `--negative-control NAME` applies one in memory and exits 1 when it is detected, as required (2 for an unknown name); `--all-negative-controls` runs them all.
