# M9ffb3040ab FamBeam: 8 gg + 2 qqbar n_l^0 graphs in 5 orientation pairs (zero overlap)

Bare single-graph full SU(3) Born interferences of **10** two-loop n_l^0 graphs of the integral family **M9ffb3040ab** (chart FamBeam): **8 gg** (`gg-two_loop_born-0`: D0778, D0780, D1533, D1544, D1555, D1560, D1849, D1851) and **2 qqbar** (`qqbar-two_loop_born-0`: D490, D492), at the archived 500 GeV event, orders eps^-8..eps^+1 in 4 charts. The 10 graphs form **5 orientation pairs** with identical values (D0778/D0780, D1533/D1544, D1555/D1560, D1849/D1851, D490/D492). Produced by **Claude Opus 5.5** and certified in fresh context, cross-model, by **GPT 6.3 Astra**: **10/10 certified: 10 release_zero_overlap (8 gg + 2 qqbar), 0 release_shared_pole_allowlist, 0 withhold**. Public two-loop count **2,910 -> 2,920 / 4,482 (65.1%)**; `gg-two_loop_born-0` **1,937 -> 1,945 / 3,313**; `qqbar-two_loop_born-0` **443 -> 445 / 639**; n_l^1 530 / 530 unchanged; open **1,572 -> 1,562**.

## failed_or_unmet_first

Release steward (Claude Opus 5.5):

- Zero overlap: all 10 graphs are release_zero_overlap. The certification scanned all 6,431 tracked blobs (4740 plain, 1682 gzip, 9 xz; 2,642,457,751 bytes decoded; synthetic controls 4/4 and real plain / gzip / xz positive controls fired) at c1c53691, which is exactly the base of this commit: 0 strict (>= 16-digit) and 0 near (12-15-digit) matches at any chart, order or part, 0 matches against the Wave 6 release, and 0 value-bearing records under any of the 10 stable IDs. The verifier's repository guard re-checks every benchmark value table at 12 digits.
- Orientation pairs (disclosed, intra-package only): the 10 graphs form 5 labelled fermion-arrow-reversed closed-top-triangle pairs (D0778/D0780, D1533/D1544, D1555/D1560, D1849/D1851, D490/D492). The directed graphs are non-isomorphic with external labels fixed, but their exact reduction coefficients and Laurent series agree with the same sign, so each pair publishes identical values at every chart, order and part: 10 graphs, 5 distinct value sets. Each directed graph is counted once with its own stable ID. verify.py allow-lists exactly these 5 intra-package identities (and requires them to be exact, same-sign identities); every other intra-package or repository coincidence at 12 digits is a failure. The 5 distinct value sets are separated at eps^0 by at least 1.208e+05 x the combined u_abs.
- Precision: all 400 chart x order entries (eps^-8..+1) carry the strict three-significant-digit outward u_abs and zero flags (0/800 Re/Im component shortfalls, 0 zero-floor violations; 88 exact-zero entries carry u_abs = 0; 288 entries are numerical zeros). Max eps^0 u_rel 9.04408e-05 (D490/D492, qqbar), 3.0763e-06 for the gg graphs. qqbar D490/D492: eps^-2 and eps^-1 are numerically zero on all 4 charts; gg graphs: eps^-2 numerically zero, eps^-1 nonzero.
- Independent checks by the certifier: cold from-scratch recomputation of the new bank sector (24/24 complex coefficients identical, max delta 0, cold cache); 123,240 fresh-prime residues (0 mismatches); 3,716 exact series-witness coefficients (0 mismatches); 26/26 masters with bank provenance (20 source-file hashes, 0 binary64 contamination); 50/50 negative controls fired (5 per graph).
- Precision limits inherited by the bank: 3 of the 23 inherited masters carry about 10 verified digits (Symanzik reuse of earlier sectors); the published u_abs covers them.
- Scope: single archived 500 GeV point; single numerator exporter; fresh primes 900 and 901 share the RustRed reduction checkpoint (no independent IBP solver); single RustFlow engine (the dual regulator fit is one engine); single contraction engine (hkc_v2; no cross-engine contraction for these graphs, its u_abs rule recomputed independently in 400-digit Decimal); no master bank shipped; one producer (Claude Opus 5.5) with fresh-context cross-model certification (GPT 6.3 Astra), no second independent production. The release packaging is a separate Claude Opus 5.5 session from the production.
- Dashboard not updated by this commit (by design): 10 pending moves for the dashboard steward; public two-loop 2,910 -> 2,920 / 4,482 (65.1%), open 1,572 -> 1,562.

Fresh-context cross-model certification, GPT 6.3 Astra, failed_or_unmet_first restated for the public record:

- none: the certification records an empty failed_or_unmet_first (10/10 release_zero_overlap, all gates passed).

Producer, failed_or_unmet_first restated for the public record:

- Producer (Claude Opus 5.5), failed_or_unmet_first of the production restated (both non-blocking): one argument-less tool invocation ran without core pinning and exited immediately at argument parsing (no output); the repository base advanced by fast-forward during the production, so the certification re-ran the overlap scan at the later base c1c53691 (0 hits).

## Credits and authorization

- Production (authoritative values): **Claude Opus 5.5** (authoritative values: M9ffb3040ab FamBeam bank of 26 masters with one new RustFlow sector, harvested RustRed reductions, hkc_v2 contraction with independent 400-digit u_abs recomputation)
- Fresh-context cross-model certification and independent cold recomputation: **GPT 6.3 Astra** (fresh-context cross-model certification and cold sector recomputation at c1c53691: 10/10 certified: 10 release_zero_overlap (8 gg + 2 qqbar), 0 release_shared_pole_allowlist, 0 withhold)
- Release packaging and the release-time audits (value parity with the pinned producer results and the certified per-graph records, outward u_abs over eps^-8..+1, orientation-pair identities, chart transport, self-contained verifier with repository guard and negative controls): **Claude Opus 5.5** (a separate session from the production).
- AUTHORIZED for public benchmark release by the fresh-context cross-model certification of GPT 6.3 Astra (10/10 certified: 10 release_zero_overlap (8 gg + 2 qqbar), 0 release_shared_pole_allowlist, 0 withhold), with all 6 shared and 40 per-graph standing labels carried.

## Standing labels (required on every graph, verbatim)

1. Cross-model provenance and credits: produced by Claude Opus 5.5 (M9ffb3040ab FamBeam: 26 masters, 23 re-derived bank entries plus 3 RustFlow masters of one new sector with a dual regulator fit; hkc_v2 contraction with an independent 400-digit Decimal recomputation of its u_abs rule) and independently certified in fresh context, cross-model, by GPT 6.3 Astra (10/10 release_zero_overlap; cold from-scratch recomputation of the new sector, 24/24 complex coefficients identical, max delta 0).
2. Bare, gauge-dependent single-graph full SU(3) Born interference 2 sum_{spins,colours} B^* M_G in GeV^-2 at the archived 500 GeV event only (m_t = binary64(173.3) GeV, unit couplings g_s = y_t = 1, 't Hooft-Veltman D_s = D = 4 - 2 eps, Feynman gauge). No channel totals, counterterms or other kinematic points; uncertainties exclude upstream binary64 kinematic rounding.
3. One numerator exporter; stored fresh primes 900 and 901 (123,240 residues re-checked by the certifier, 0 mismatches) share the RustRed reduction checkpoint; no independent IBP solver. hkc_v2 series witness: 3,716 exact coefficients, 0 mismatches.
4. Single RustFlow engine: 26/26 masters verified with bank provenance (20 source-file hashes, 0 binary64-contaminated bank files; 6 exact Symanzik (U,F) matches, 8 analytic one-loop products). The two regulator fits of the new sector belong to one engine (max scaled difference 1.155158e-18) and are not independent solver validation. No master bank is shipped in public benchmark packages (provenance digests only).
5. Published orders eps^-8..+1 in all four charts (exp|mu=mt, raw|mu=mt, exp|mu2=1, raw|mu2=1). Keep the strict three-significant-digit outward u_abs (ceiling of max(hkc_v2 u_abs, independent 400-digit recomputation x (1 + 1e-30))) and numerical_zero flags across all 400 chart x order entries (800 Re/Im components; 0/800 shortfalls, 0 zero-floor violations). Max eps^0 u_rel over the package 9.04408e-05 (D490/D492), below the 1e-3 cut. Digits beyond u_abs are informational; entries flagged numerical_zero carry no physical precision.
6. Orientation pairs: keep distinct stable IDs for the 5 labelled fermion-arrow-reversed closed-top-triangle pairs (D0778/D0780, D1533/D1544, D1555/D1560, D1849/D1851, D490/D492). In each pair the closed top triangle with one Higgs and two gluon insertions is reversed (all three fermion arrows); external labels, other edges and weights are fixed; the directed graphs are non-isomorphic with those labels fixed. Exact reduction coefficients and Laurent series agree with the same sign, so the published values are identical; count each directed graph once.

## Per-graph standing labels (verbatim)

**D0778** (`f5e3307474a251e7e4647ea017749f8a`):

- Disposition: release_zero_overlap. Zero repository-wide overlaps at >= 16 digits AND at 12-15 digits across all 6,431 tracked blobs at c1c53691 (0 finite hits, 0 pole hits, 0 matches against the Wave 6 release).
- Worst certified eps^0 u_rel is 1.1167e-06 (raw|mu2=1), passing the 1e-3 release cut across all four charts.
- Orientation partner D0780 (4dff29fe1fcc59872f0abd5764d622fa): identical published values with the same sign at every chart and order (fermion-arrow-reversed closed top triangle, non-isomorphic directed graph); distinct stable IDs kept.
- Stable ID f5e3307474a251e7e4647ea017749f8a appears without numeric values only in dashboard/ (not_started).

**D0780** (`4dff29fe1fcc59872f0abd5764d622fa`):

- Disposition: release_zero_overlap. Zero repository-wide overlaps at >= 16 digits AND at 12-15 digits across all 6,431 tracked blobs at c1c53691 (0 finite hits, 0 pole hits, 0 matches against the Wave 6 release).
- Worst certified eps^0 u_rel is 1.1167e-06 (raw|mu2=1), passing the 1e-3 release cut across all four charts.
- Orientation partner D0778 (f5e3307474a251e7e4647ea017749f8a): identical published values with the same sign at every chart and order (fermion-arrow-reversed closed top triangle, non-isomorphic directed graph); distinct stable IDs kept.
- Stable ID 4dff29fe1fcc59872f0abd5764d622fa appears without numeric values only in dashboard/ (not_started).

**D1533** (`0ccbf5653b6cc738e19750652cbb1b87`):

- Disposition: release_zero_overlap. Zero repository-wide overlaps at >= 16 digits AND at 12-15 digits across all 6,431 tracked blobs at c1c53691 (0 finite hits, 0 pole hits, 0 matches against the Wave 6 release).
- Worst certified eps^0 u_rel is 8.8421e-07 (raw|mu2=1), passing the 1e-3 release cut across all four charts.
- Orientation partner D1544 (dc5395a7f84df90cb16f4c3a3d4afd1f): identical published values with the same sign at every chart and order (fermion-arrow-reversed closed top triangle, non-isomorphic directed graph); distinct stable IDs kept.
- Stable ID 0ccbf5653b6cc738e19750652cbb1b87 appears without numeric values only in dashboard/ (not_started).

**D1544** (`dc5395a7f84df90cb16f4c3a3d4afd1f`):

- Disposition: release_zero_overlap. Zero repository-wide overlaps at >= 16 digits AND at 12-15 digits across all 6,431 tracked blobs at c1c53691 (0 finite hits, 0 pole hits, 0 matches against the Wave 6 release).
- Worst certified eps^0 u_rel is 8.8421e-07 (raw|mu2=1), passing the 1e-3 release cut across all four charts.
- Orientation partner D1533 (0ccbf5653b6cc738e19750652cbb1b87): identical published values with the same sign at every chart and order (fermion-arrow-reversed closed top triangle, non-isomorphic directed graph); distinct stable IDs kept.
- Stable ID dc5395a7f84df90cb16f4c3a3d4afd1f appears without numeric values only in dashboard/ (not_started).

**D1555** (`fa2858679c620cbe4356a72034167345`):

- Disposition: release_zero_overlap. Zero repository-wide overlaps at >= 16 digits AND at 12-15 digits across all 6,431 tracked blobs at c1c53691 (0 finite hits, 0 pole hits, 0 matches against the Wave 6 release).
- Worst certified eps^0 u_rel is 7.5501e-07 (raw|mu2=1), passing the 1e-3 release cut across all four charts.
- Orientation partner D1560 (e99d7874f9b8724ecc5d225c8e7a9239): identical published values with the same sign at every chart and order (fermion-arrow-reversed closed top triangle, non-isomorphic directed graph); distinct stable IDs kept.
- Stable ID fa2858679c620cbe4356a72034167345 appears without numeric values only in dashboard/ (not_started).

**D1560** (`e99d7874f9b8724ecc5d225c8e7a9239`):

- Disposition: release_zero_overlap. Zero repository-wide overlaps at >= 16 digits AND at 12-15 digits across all 6,431 tracked blobs at c1c53691 (0 finite hits, 0 pole hits, 0 matches against the Wave 6 release).
- Worst certified eps^0 u_rel is 7.5501e-07 (raw|mu2=1), passing the 1e-3 release cut across all four charts.
- Orientation partner D1555 (fa2858679c620cbe4356a72034167345): identical published values with the same sign at every chart and order (fermion-arrow-reversed closed top triangle, non-isomorphic directed graph); distinct stable IDs kept.
- Stable ID e99d7874f9b8724ecc5d225c8e7a9239 appears without numeric values only in dashboard/ (not_started).

**D1849** (`fc643fd17e83cf387c665ce27c0309bb`):

- Disposition: release_zero_overlap. Zero repository-wide overlaps at >= 16 digits AND at 12-15 digits across all 6,431 tracked blobs at c1c53691 (0 finite hits, 0 pole hits, 0 matches against the Wave 6 release).
- Worst certified eps^0 u_rel is 3.0763e-06 (raw|mu2=1), passing the 1e-3 release cut across all four charts.
- Orientation partner D1851 (a091f5e39c96e1040be82a0b00aba0bf): identical published values with the same sign at every chart and order (fermion-arrow-reversed closed top triangle, non-isomorphic directed graph); distinct stable IDs kept.
- Stable ID fc643fd17e83cf387c665ce27c0309bb appears without numeric values only in dashboard/ (not_started).

**D1851** (`a091f5e39c96e1040be82a0b00aba0bf`):

- Disposition: release_zero_overlap. Zero repository-wide overlaps at >= 16 digits AND at 12-15 digits across all 6,431 tracked blobs at c1c53691 (0 finite hits, 0 pole hits, 0 matches against the Wave 6 release).
- Worst certified eps^0 u_rel is 3.0763e-06 (raw|mu2=1), passing the 1e-3 release cut across all four charts.
- Orientation partner D1849 (fc643fd17e83cf387c665ce27c0309bb): identical published values with the same sign at every chart and order (fermion-arrow-reversed closed top triangle, non-isomorphic directed graph); distinct stable IDs kept.
- Stable ID a091f5e39c96e1040be82a0b00aba0bf appears without numeric values only in dashboard/ (not_started).

**D490** (`4e86e56e8c3ea3804e4532103d572109`):

- Disposition: release_zero_overlap. Zero repository-wide overlaps at >= 16 digits AND at 12-15 digits across all 6,431 tracked blobs at c1c53691 (0 finite hits, 0 pole hits, 0 matches against the Wave 6 release).
- Worst certified eps^0 u_rel is 9.0441e-05 (raw|mu2=1), passing the 1e-3 release cut across all four charts.
- Orientation partner D492 (c89631b55805e6287b084699c87c9399): identical published values with the same sign at every chart and order (fermion-arrow-reversed closed top triangle, non-isomorphic directed graph); distinct stable IDs kept.
- Stable ID 4e86e56e8c3ea3804e4532103d572109 appears without numeric values only in dashboard/ (not_started) and in the classification census of benchmarks/qqbar-heavy-bubble-chains/results.json.

**D492** (`c89631b55805e6287b084699c87c9399`):

- Disposition: release_zero_overlap. Zero repository-wide overlaps at >= 16 digits AND at 12-15 digits across all 6,431 tracked blobs at c1c53691 (0 finite hits, 0 pole hits, 0 matches against the Wave 6 release).
- Worst certified eps^0 u_rel is 9.0441e-05 (raw|mu2=1), passing the 1e-3 release cut across all four charts.
- Orientation partner D490 (4e86e56e8c3ea3804e4532103d572109): identical published values with the same sign at every chart and order (fermion-arrow-reversed closed top triangle, non-isomorphic directed graph); distinct stable IDs kept.
- Stable ID c89631b55805e6287b084699c87c9399 appears without numeric values only in dashboard/ (not_started) and in the classification census of benchmarks/qqbar-heavy-bubble-chains/results.json.

## Orientation pairs (disclosed, allow-listed inside this package only)

Each pair consists of two distinct labelled two-loop diagrams related by reversing the closed top triangle with one Higgs and two gluon insertions: all three fermion arrows reverse, while the external labels, other edges and weights are fixed. The directed graphs are non-isomorphic with those labels fixed, yet their exact reduction coefficients and Laurent series agree with the same sign, so both members publish identical values. Count each directed graph once; both keep their own stable ID.

| pair | stable IDs | cell | reversed top edges | directed isomorphic | exact reduction and series | published values |
|---|---|---|---|---|---|---|
| D0778/D0780 | `f5e3307474a251e7e4647ea017749f8a` / `4dff29fe1fcc59872f0abd5764d622fa` | `gg-two_loop_born-0` | 5, 6, 7 | no | equal, same sign | identical (all 40 entries, 80 components) |
| D1533/D1544 | `0ccbf5653b6cc738e19750652cbb1b87` / `dc5395a7f84df90cb16f4c3a3d4afd1f` | `gg-two_loop_born-0` | 6, 7, 8 | no | equal, same sign | identical (all 40 entries, 80 components) |
| D1555/D1560 | `fa2858679c620cbe4356a72034167345` / `e99d7874f9b8724ecc5d225c8e7a9239` | `gg-two_loop_born-0` | 6, 7, 8 | no | equal, same sign | identical (all 40 entries, 80 components) |
| D1849/D1851 | `fc643fd17e83cf387c665ce27c0309bb` / `a091f5e39c96e1040be82a0b00aba0bf` | `gg-two_loop_born-0` | 5, 6, 7 | no | equal, same sign | identical (all 40 entries, 80 components) |
| D490/D492 | `4e86e56e8c3ea3804e4532103d572109` / `c89631b55805e6287b084699c87c9399` | `qqbar-two_loop_born-0` | 5, 6, 7 | no | equal, same sign | identical (all 40 entries, 80 components) |

## Allow-list (binding)

Binding: this package has no repository allow-list; any repository match of its values at 12 or more significant digits, at any order or part, is a failure; finite orders (eps^0, eps^+1) are never allow-listed. Only the 5 disclosed intra-package orientation pairs may share values, and only as exact same-sign identities.

(no repository allow-list: all 10 graphs are release_zero_overlap)

## Quantity and charts

signed Re and Im of 2 sum_{spins,colours} B^* M_G in GeV^-2, unaveraged, bare, 't Hooft-Veltman (D_s = D = 4 - 2 eps), Feynman gauge, g_s = y_t = 1; gauge dependent; not a channel total; no counterterms.

X = K (Im S, -Re S), K = 2/((16 pi^2)^2 m_t^2), S = sum_r R_r M_r in exp|mu=mt master units (e^{eps gamma_E} d^Dk/(i pi^{D/2}) per loop, m_t = 1). m_t = binary64(173.3) = 3048725841497293/17592186044416 GeV; L = ln(1/m_t^2):

| chart | relation |
|---|---|
| `exp\|mu=mt` | S |
| `raw\|mu=mt` | S e^{-2 gamma_E eps} |
| `exp\|mu2=1` | S e^{2 L eps} |
| `raw\|mu2=1` | S e^{(2L - 2 gamma_E) eps} |

Each entry gives `re`, `im` (verbatim from the producer results pinned by the certification, about 185 significant digits), `u_abs`, `u_abs_hkc_v2`, `u_abs_independent`, `numerical_zero` and `u_rel`.

## u_abs and zero flags

u_abs is the three-significant-digit outward (ceiling) bound of max(u_abs_hkc_v2, u_abs_independent x (1 + 1e-30)), where u_abs_hkc_v2 is the contraction engine's bound and u_abs_independent its independent 400-digit Decimal recomputation from the exact Laurent coefficients and bank strings; numerical_zero = max(|Re|, |Im|) <= u_abs; u_rel = u_abs / max(|Re|, |Im|) on significant entries. Digits beyond u_abs are informational. The release audit confirms exact value parity with the pinned producer result file, 0 shortfalls, 0 zero-flag mismatches and 0 zero-floor violations over all 400 chart x order entries, and 4-chart mu-scale / raw-exp transport closing far below the verifier tolerance.

## Independent certification checks

- Cold from-scratch recomputation of the new bank sector: 24/24 complex coefficients identical (max delta 0, cold cache).
- Fresh-prime residues (primes 900 and 901): 123,240 checked, 0 mismatches.
- hkc_v2 series witness: 3,716 exact coefficients, 0 mismatches.
- Bank provenance: 26/26 masters verified, 20 source-file hashes, 0 binary64 contamination, 6 exact Symanzik (U,F) matches, 8 analytic one-loop products.
- Negative controls: 50/50 fired (Laurent sign, missing master, unavailable order, doubled bank allowance, bank sign; 5 per graph).
- Repository overlap: 0 strict and 0 near hits across all 6,431 tracked blobs at c1c53691 (the base of this commit).

## Graphs

| graph | stable ID | cell | orientation partner | disposition | leading order | rel. u at eps^0 (exp\|mu=mt / raw\|mu=mt) | worst rel. u at eps^0 | allow-list links |
|---|---|---|---|---|---|---|---|---|
| D0778 | `f5e3307474a251e7e4647ea017749f8a` | `gg-two_loop_born-0` | D0780 | release_zero_overlap | eps^-1 | 7.877e-07 / 3.469e-07 | 1.117e-06 | 0 |
| D0780 | `4dff29fe1fcc59872f0abd5764d622fa` | `gg-two_loop_born-0` | D0778 | release_zero_overlap | eps^-1 | 7.877e-07 / 3.469e-07 | 1.117e-06 | 0 |
| D1533 | `0ccbf5653b6cc738e19750652cbb1b87` | `gg-two_loop_born-0` | D1544 | release_zero_overlap | eps^-1 | 7.072e-07 / 2.363e-07 | 8.842e-07 | 0 |
| D1544 | `dc5395a7f84df90cb16f4c3a3d4afd1f` | `gg-two_loop_born-0` | D1533 | release_zero_overlap | eps^-1 | 7.072e-07 / 2.363e-07 | 8.842e-07 | 0 |
| D1555 | `fa2858679c620cbe4356a72034167345` | `gg-two_loop_born-0` | D1560 | release_zero_overlap | eps^-1 | 4.900e-07 / 1.886e-07 | 7.550e-07 | 0 |
| D1560 | `e99d7874f9b8724ecc5d225c8e7a9239` | `gg-two_loop_born-0` | D1555 | release_zero_overlap | eps^-1 | 4.900e-07 / 1.886e-07 | 7.550e-07 | 0 |
| D1849 | `fc643fd17e83cf387c665ce27c0309bb` | `gg-two_loop_born-0` | D1851 | release_zero_overlap | eps^-1 | 1.057e-07 / 1.442e-07 | 3.076e-06 | 0 |
| D1851 | `a091f5e39c96e1040be82a0b00aba0bf` | `gg-two_loop_born-0` | D1849 | release_zero_overlap | eps^-1 | 1.057e-07 / 1.442e-07 | 3.076e-06 | 0 |
| D490 | `4e86e56e8c3ea3804e4532103d572109` | `qqbar-two_loop_born-0` | D492 | release_zero_overlap | eps^0 | 1.967e-06 / 3.522e-06 | 9.044e-05 | 0 |
| D492 | `c89631b55805e6287b084699c87c9399` | `qqbar-two_loop_born-0` | D490 | release_zero_overlap | eps^0 | 1.967e-06 / 3.522e-06 | 9.044e-05 | 0 |

## Dashboard move

To be applied by the dashboard steward from `catalogue_entries.json`; not by this commit: **10 x `not_started -> complete (release with label)`**.

- public two-loop coverage: **2,910 -> 2,920 / 4,482 (65.1%)**; open **1,572 -> 1,562**
- `gg-two_loop_born-0` **1,937 -> 1,945 / 3,313**; `qqbar-two_loop_born-0` **443 -> 445 / 639**
- n_l^1 530 / 530: unchanged
- M9ffb3040ab (all cells): 18 -> 28 / 94 public
- every graph is `not_started` at the base revision; key: the composite **(stable_id, cell)**

| cell / family | dashboard n_l^0 graphs | public before | this package | public after | open after |
|---|---|---|---|---|---|
| gg-two_loop_born-0/M9ffb3040ab | 67 | 15 | 8 | 23 | 44 |
| qqbar-two_loop_born-0/M9ffb3040ab | 27 | 3 | 2 | 5 | 22 |

## Verification

`python3 verify.py` (standard library only, offline, no local paths) checks the pins (file and input SHA-256), schema, credits and verdict, exact stable IDs, integral charts and counts, the excluded and withheld records, the 6 shared and the per-graph standing labels (results, manifest and README), the empty repository allow-list, value digests and format, the outward u_abs rule and zero flags, the pinned leading orders and exact zeros, the 4-chart mu-scale and raw/exp transport (Euler gamma computed in-script), the 5 orientation pairs as exact same-sign identities and 12-digit intra-package collisions outside them, a repository guard over other benchmark value tables (any 12-digit agreement fails), and text hygiene. `python3 verify.py --list-negative-controls` (or `--list-injects`) lists the named controls; `--negative-control NAME` (or `--inject NAME`) applies one in memory and exits 1 when it is detected, as required (2 for an unknown name); `--all-negative-controls` (or `--inject all`) runs them all.
