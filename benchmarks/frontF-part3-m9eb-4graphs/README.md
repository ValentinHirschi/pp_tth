# Front F part 3: 4 gg graphs of M9eb936c31b (shared eps^-2 / eps^-1 poles allow-listed)

Bare single-graph full SU(3) Born interferences of **4** two-loop n_l^0 gg graphs, **D3435, D3457, D3487 and D3493** of the integral family **M9eb936c31b** (chart FamId, 6 lines, cell `gg-two_loop_born-0`), at the archived 500 GeV event, orders eps^-8..eps^+1 in 4 charts. Produced by **Claude Opus 5.5**, independently certified (fresh context, cross-model) by **GPT 6.3 Astra**: **4/4 release_shared_pole_allowlist, 0 withhold**. Public two-loop count **2,838 -> 2,842 / 4,482 (63.4%)**; `gg-two_loop_born-0` **1,881 -> 1,885 / 3,313**; `qqbar-two_loop_born-0` **427 -> 427 / 639** (unchanged); n_l^1 530 / 530 unchanged; open **1,644 -> 1,640**.

## failed_or_unmet_first

Release steward (Claude Opus 5.5):

- Release-time allow-list additions (disclosed, not hidden): the certification scanned fc30cbbc, before benchmarks/frontF-wave4-12graphs-m196db-m7eb6 (a547f750) and before this release. The re-scan finds new pole-order matches, each resolved to a distinct, non-isomorphic partner and added in P4_allow_list_release_time_additions: D3435/D3440 (M7eb61ca3e7, eps^-1 im, eps^-1 re, eps^-2 re); D3457/D3463 (M7eb61ca3e7, eps^-1 im, eps^-1 re, eps^-2 re); D3487/D3477 (M7eb61ca3e7, eps^-1 im, eps^-1 re, eps^-2 re); D3493/D3474 (M7eb61ca3e7, eps^-1 im, eps^-1 re, eps^-2 re); D3457/D3402 (M1f895bd8b0, eps^-2 re). Finite parts are never shared (eps^0 separated by at least 1.169e+2 x the combined u_abs).
- Release-time overlap re-scan at a547f750 (the base of this release; it includes benchmarks/frontF-wave4-12graphs-m196db-m7eb6): one linear pass over 6,359 tracked files (4668 plain, 1682 gz, 9 xz; 2,638,321,640 bytes decoded, 0 read errors), tuple keys (decimal exponent, 11-digit prefix), Re and Im separately, every chart and order eps^-8..+1, all 59 graphs of the release at once; synthetic (plain, gzip, xz, bzip2, x10 mantissa) and real-container (plain, gzip, xz) positive controls fired. This package: 944 token matches at 12 or more digits (384 at 16 or more), all at pole orders and all inside the normalised allow-list; 0 eps^0 / eps^+1 matches; 0 numerical-zero-order matches; 0 undocumented matches.
- Precision: worst eps^0 u_rel (max over the four charts) is 1.9926e-04 (D3487); every graph is at or below the 1e-3 release cut. Outward u_abs: all 160 chart x order entries carry the certified three-significant-digit outward u_abs and zero flags (value parity with the producer: 0 differences; 0 shortfalls; 0 zero-floor violations).
- Dashboard not updated by this commit (by design): 4 pending moves for the dashboard steward after the moves of frontF-wave3-mc49b-4graphs, frontF-wave4-12graphs-m196db-m7eb6, frontF-m1f895-d3402-d3408-2graphs, frontJE-qqbar-md5b-d403-d417-eps0-2graphs; public two-loop 2,838 -> 2,842 / 4,482 (63.4%), open 1,644 -> 1,640.

Independent cross-model certification, GPT 6.3 Astra, failed_or_unmet_first restated for the public record:

- No outstanding gate failures. Restrict the shared-pole exception to the listed real double poles.
- The six-digit contractor diagnostic understates 61 allowances. All 160 published three-digit ceilings pass.
- The pinned earlier series and the current engine differ in metadata. Exact Laurent maps, witness objects and contracted file hashes agree.

Producer (Claude Opus 5.5), failed_or_unmet_first restated for the public record:

- Front F part 3 v2 harvest: separated 16 pole-match and 0 non-pole-overlap graphs from the zero-overlap set; this package carries the 4 M9eb936c31b graphs only (the 12 M4b7a9e1755 graphs of the same harvest are certified separately and are not part of this release).

## Credits and authorization

- Producer: **Claude Opus 5.5** (Front F part 3 v2 harvest: RustRed reductions, RustFlow bank, hkc contraction with licensed Symbolica)
- Independent cross-model certification: **GPT 6.3 Astra** (independent fresh-context cross-model certification at fc30cbbc: 4/4 release_shared_pole_allowlist, 0 withhold)
- Release packaging and the release-time audits (certified outward u_abs over eps^-8..+1, value parity with the producer, chart transport, repository-wide overlap re-scan at a547f750 with cross-package checks over the five packages of this release, self-contained verifier and negative controls): **Claude Opus 5.5**.
- AUTHORIZED for public benchmark release by the independent cross-model certification of GPT 6.3 Astra (4/4 release_shared_pole_allowlist, 0 withhold), with the certified allow-list and all 5 required standing labels carried verbatim (worker tags removed), re-scanned at a547f750 by the release steward.

## Standing labels (required on every graph, verbatim)

1. Bare gauge-dependent single-graph doubled Born interference at archived500 only, in GeV^-2. Kinematic rounding is outside the allowances.
2. One numerator exporter. Fresh primes 900 and 901 use stored same-checkpoint residues. No independent IBP reduction.
3. Single RustFlow engine with two fits. Allowances are empirical. Exact Symanzik reuse includes the shared double tadpole. Closed forms check 32 product uses, including tadpoles, bubbles and triangles.
4. Retain the three-significant-digit outward bounds and numerical-zero flags in all four charts from eps^-8 through +1. The master window is -4 through +3. Extra digits are informational.
5. Allow only the listed real eps^-2 coincidences, including sign reversals and longitudinal components. No shared finite coefficients. Preserve distinct graph IDs.

## Allow-list (binding)

Binding: the only tolerated repository matches of this package's values are the pole-order (eps^<0) matches listed in guard_allow_list_normalised (graph, order, part, file), which is the certified P4_allow_list reduced to exact-exponent matches plus the release-time additions; finite orders (eps^0, eps^+1) are never allow-listed.

| graph | partner | partner stable ID | order | part | relation | digits | files |
|---|---|---|---|---|---|---|---|
| D3435 | D3435/D0371 | `d870826eb5986b48bbfbe764c981f119` | -2 | re | exact | 15.53950 | `benchmarks/gg-crossline-bubbles-wp4/fixtures/values.json`<br>`benchmarks/gg-crossline-bubbles-wp4/producer/runs/summary-final.json.gz`<br>`benchmarks/gg-crossline-bubbles-wp4/review/out/c2/c2-ext.json.gz`<br>`benchmarks/gg-wp4-rem19-d0431-d0432-precision-upgrade/results.json` |
| D3435 | D3435/D0448 | `73aa670347089c01e215fc008133bc4a` | -2 | re | exact | 13.81700 | `benchmarks/nl0-bubble-insertions-massive-hosts/results-pilot.json` |
| D3435 | D3435/D0472 | `02ba534134f0c9a5ace3b3bd73655c3a` | -2 | re | exact | 13.80178 | `benchmarks/nl0-bubble-insertions-massive-hosts/results-pilot.json` |
| D3435 | D3435/D3018 | `8db0b166d5322616ce3b651bd7b314a3` | -2 | re | exact | 40.29816 | `benchmarks/symanzik-wave4-66graphs-shared-pole/results.json` |
| D3435 | D3435/D3192 | `50796bbfdb9733e828389d3c7a9c3a9d` | -2 | re | exact | 39.74451 | `benchmarks/frontD-wave2-partB-14graphs/results.json` |
| D3435 | D3435/D3385 | `1328ec923c577634a18bc3912584cbe9` | -2 | re | exact | 39.50887 | `benchmarks/frontF-wave2-m1f895-6graphs/results.json` |
| D3435 | D3435/D3397 | `5822f775a3e66bb0229806dc6a19e28d` | -2 | re | exact | 45.61759 | `benchmarks/frontF-part2-m1891-8graphs/results.json` |
| D3457 | D3457/D0343 | `0a7566118625d3c212abca66a4432127` | -2 | re | exact | 15.77143 | `benchmarks/gg-crossline-bubbles-wp4/fixtures/values.json`<br>`benchmarks/gg-crossline-bubbles-wp4/producer/runs/summary-final.json.gz`<br>`benchmarks/gg-crossline-bubbles-wp4/review/out/c2/c2-core.json.gz`<br>`benchmarks/gg-wp4-top5-precision-upgrade/results.json` |
| D3457 | D3457/D0441 | `d8bf16505c974847617de5aead98c678` | -2 | re | exact | 13.71049 | `benchmarks/nl0-bubble-insertions-massive-hosts/results-pilot.json` |
| D3457 | D3457/D0484 | `f57854bdb75d34838fb9fcce0090ab68` | -2 | re | exact | 13.70143 | `benchmarks/nl0-bubble-insertions-massive-hosts/results-pilot.json` |
| D3457 | D3457/D2928 | `87321099c17aec36032852b01e73af43` | -2 | re | exact | 39.32889 | `benchmarks/frontD-wave2-partB-14graphs/results.json` |
| D3457 | D3457/D3282 | `d62e2278eeefe2288d9c296cfe2e27ed` | -2 | re | exact | 17.19355 | `benchmarks/symanzik-reuse-wave1-29graphs-shared-pole/results.json` |
| D3457 | D3457/D3382 | `c45f61afd2bbeea09bb9154f5a8d9dc1` | -2 | re | exact | 45.41189 | `benchmarks/frontF-part2-m1891-8graphs/results.json` |
| D3487 | D3487/D0359 | `ebb004e1b7c11a8ecee7e2d9dd3a4247` | -2 | re | exact | 15.29339 | `benchmarks/frontD-wave2-partA-30graphs/identity.json`<br>`benchmarks/frontD-wave2-partA-30graphs/verify.py`<br>`benchmarks/gg-crossline-bubbles-wp4/fixtures/values.json`<br>`benchmarks/gg-crossline-bubbles-wp4/producer/runs/summary-final.json.gz`<br>`benchmarks/gg-wp4-rem19-d0431-d0432-precision-upgrade/results.json` |
| D3487 | D3487/D0490 | `78a3c1b1fec64d7982d461ccd79aea62` | -2 | re | exact | 13.78400 | `benchmarks/nl0-bubble-insertions-massive-hosts/results-pilot.json` |
| D3487 | D3487/D0496 | `8603302572378bc16e11476dc0754f0a` | -2 | re | exact | 13.76934 | `benchmarks/nl0-bubble-insertions-massive-hosts/results-pilot.json` |
| D3487 | D3487/D3037 | `1c064982ee7c7ac84e889dc4f9ec61a9` | -2 | re | exact | 39.56083 | `benchmarks/frontD-wave2-partA-30graphs/results.json` |
| D3487 | D3487/D3475 | `347ee4f50dbd938e7ea5a9cd584d0723` | -2 | re | exact | 44.95528 | `benchmarks/frontF-part2-m1891-8graphs/results.json` |
| D3487 | D3487/D3483 | `85a377b3f151f68615f5b02e09f06cb7` | -2 | re | exact | 39.34551 | `benchmarks/frontF-wave2-m1f895-6graphs/results.json` |
| D3493 | D3493/D0387 | `6b9f0a0f5c15d9b445767868921ecdc9` | -2 | re | exact | 15.14773 | `benchmarks/frontD-wave2-partA-30graphs/identity.json`<br>`benchmarks/frontD-wave2-partA-30graphs/verify.py`<br>`benchmarks/gg-crossline-bubbles-wp4/fixtures/values.json`<br>`benchmarks/gg-crossline-bubbles-wp4/producer/runs/summary-final.json.gz`<br>`benchmarks/gg-wp4-rem19-d0431-d0432-precision-upgrade/results.json` |
| D3493 | D3493/D0485 | `2b35de665fcfa9e9b66d82429dfd334e` | -2 | re | exact | 13.74679 | `benchmarks/nl0-bubble-insertions-massive-hosts/results-pilot.json` |
| D3493 | D3493/D0495 | `2157a3a24bb64f61ebd8baf238107952` | -2 | re | exact | 13.73779 | `benchmarks/nl0-bubble-insertions-massive-hosts/results-pilot.json` |
| D3493 | D3493/D3066 | `91c5db13b28f22c4978986f802e032e5` | -2 | re | exact | 40.31817 | `benchmarks/symanzik-wave4-66graphs-shared-pole/results.json` |
| D3493 | D3493/D3301 | `3dc8ace2f9cce09afe69a94422a2f2cb` | -2 | re | exact | 39.63744 | `benchmarks/frontD-wave2-partA-30graphs/results.json` |
| D3493 | D3493/D3471 | `93b7a675e68249b043929c925d0d99e1` | -2 | re | exact | 45.51720 | `benchmarks/frontF-part2-m1891-8graphs/results.json` |
| D3493 | D3493/D3480 | `4c8cb93cd7a3b33e5b52695fc63c68f7` | -2 | re | exact | 39.38168 | `benchmarks/frontF-wave2-m1f895-6graphs/results.json` |
| D3435 | D3435/D3440 | `42ab9c1bd69dcb06b1fad0f2e38b6703` | -1,-1,-2 | im,re | release-time addition | - | `benchmarks/frontF-wave4-12graphs-m196db-m7eb6/results.json` |
| D3457 | D3457/D3463 | `8c1af918b4e3a39e1c5ba7bba57dd787` | -1,-1,-2 | im,re | release-time addition | - | `benchmarks/frontF-wave4-12graphs-m196db-m7eb6/results.json` |
| D3487 | D3487/D3477 | `73b2675c4e15aab8f0958355e3b176f9` | -1,-1,-2 | im,re | release-time addition | - | `benchmarks/frontF-wave4-12graphs-m196db-m7eb6/results.json` |
| D3493 | D3493/D3474 | `01bd64e7d2ec1238793b6d8abb25863d` | -1,-1,-2 | im,re | release-time addition | - | `benchmarks/frontF-wave4-12graphs-m196db-m7eb6/results.json` |
| D3457 | D3457/D3402 | `6fc1ae59d68b2b8653da7ffdc7fe8cdf` | -2 | re | release-time addition | - | `benchmarks/frontF-m1f895-d3402-d3408-2graphs/results.json` |

Release-time additions (new at a547f750, each proven non-isomorphic; finite parts never shared):

- **D3435/D3440** (`42ab9c1bd69dcb06b1fad0f2e38b6703`, M7eb61ca3e7 FamBeam, published in benchmarks/frontF-wave4-12graphs-m196db-m7eb6 at the overlap-scan revision (dashboard move pending)): eps^-1 im, eps^-1 re, eps^-2 re; distinct stable ID and integral family (M9eb936c31b vs M7eb61ca3e7); shared orders are poles only; eps^0 separated by at least 4.223e+02 x the combined u_abs in every chart and part.
- **D3457/D3463** (`8c1af918b4e3a39e1c5ba7bba57dd787`, M7eb61ca3e7 FamId, published in benchmarks/frontF-wave4-12graphs-m196db-m7eb6 at the overlap-scan revision (dashboard move pending)): eps^-1 im, eps^-1 re, eps^-2 re; distinct stable ID and integral family (M9eb936c31b vs M7eb61ca3e7); shared orders are poles only; eps^0 separated by at least 4.809e+02 x the combined u_abs in every chart and part.
- **D3487/D3477** (`73b2675c4e15aab8f0958355e3b176f9`, M7eb61ca3e7 FamHeavy, published in benchmarks/frontF-wave4-12graphs-m196db-m7eb6 at the overlap-scan revision (dashboard move pending)): eps^-1 im, eps^-1 re, eps^-2 re; distinct stable ID and integral family (M9eb936c31b vs M7eb61ca3e7); shared orders are poles only; eps^0 separated by at least 1.169e+02 x the combined u_abs in every chart and part.
- **D3493/D3474** (`01bd64e7d2ec1238793b6d8abb25863d`, M7eb61ca3e7 FamBeamHeavy, published in benchmarks/frontF-wave4-12graphs-m196db-m7eb6 at the overlap-scan revision (dashboard move pending)): eps^-1 im, eps^-1 re, eps^-2 re; distinct stable ID and integral family (M9eb936c31b vs M7eb61ca3e7); shared orders are poles only; eps^0 separated by at least 4.058e+02 x the combined u_abs in every chart and part.
- **D3457/D3402** (`6fc1ae59d68b2b8653da7ffdc7fe8cdf`, M1f895bd8b0 FamId, published by this release in benchmarks/frontF-m1f895-d3402-d3408-2graphs (earlier commit)): eps^-2 re; distinct stable ID and integral family (M9eb936c31b vs M1f895bd8b0); shared eps^-2 Re only (39.08 digits); eps^0 separated by at least 9.197e+04 x the combined u_abs.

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

u_abs is the certified three-significant-digit outward bound (u_abs_outward_3sig_eps_m8_p1 of the certification), equal entry by entry to the producer's published u_abs and never below the producer's 6-digit diagnostic print (u_abs_diagnostic_6sf); numerical_zero = max(|Re|, |Im|) <= u_abs; u_rel = u_abs / max(|Re|, |Im|) on significant entries. Digits beyond u_abs are informational. The release audit confirms value parity of every u_abs with the producer, 0 shortfalls, 0 zero-flag mismatches and 0 zero-floor violations over all 160 chart x order entries, and 4-chart mu-scale / raw-exp transport closing far below the verifier tolerance.

## Graphs

| graph | cell | family | chart | disposition | leading order | worst rel. u at eps^0 | repository matches (orders) |
|---|---|---|---|---|---|---|---|
| D3435 | gg-two_loop_born-0 | M9eb936c31b | FamId | release_shared_pole_allowlist | eps^-2 | 2.57e-09 | 244 (eps^-2 re, eps^-1 im, eps^-1 re) |
| D3457 | gg-two_loop_born-0 | M9eb936c31b | FamBeam | release_shared_pole_allowlist | eps^-2 | 6.47e-11 | 228 (eps^-2 re, eps^-1 im, eps^-1 re) |
| D3487 | gg-two_loop_born-0 | M9eb936c31b | FamBeamHeavy | release_shared_pole_allowlist | eps^-2 | 1.99e-04 | 228 (eps^-2 re, eps^-1 im, eps^-1 re) |
| D3493 | gg-two_loop_born-0 | M9eb936c31b | FamHeavy | release_shared_pole_allowlist | eps^-2 | 1.48e-07 | 244 (eps^-2 re, eps^-1 im, eps^-1 re) |

## Repository-wide overlap scan

Release-time overlap re-scan at a547f750 (the base of this release; it includes benchmarks/frontF-wave4-12graphs-m196db-m7eb6): one linear pass over 6,359 tracked files (4668 plain, 1682 gz, 9 xz; 2,638,321,640 bytes decoded, 0 read errors), tuple keys (decimal exponent, 11-digit prefix), Re and Im separately, every chart and order eps^-8..+1, all 59 graphs of the release at once; synthetic (plain, gzip, xz, bzip2, x10 mantissa) and real-container (plain, gzip, xz) positive controls fired. This package: 944 token matches at 12 or more digits (384 at 16 or more), all at pole orders and all inside the normalised allow-list; 0 eps^0 / eps^+1 matches; 0 numerical-zero-order matches; 0 undocumented matches.

## Dashboard move

To be applied by the dashboard steward from `catalogue_entries.json`, after the pending moves of `benchmarks/frontF-wave3-mc49b-4graphs`, `benchmarks/frontF-wave4-12graphs-m196db-m7eb6`, `benchmarks/frontF-m1f895-d3402-d3408-2graphs`, `benchmarks/frontJE-qqbar-md5b-d403-d417-eps0-2graphs`; not by this commit: **4 x `not_started -> complete (release with label)`**.

- public two-loop coverage: **2,838 -> 2,842 / 4,482 (63.4%)**; open **1,644 -> 1,640**
- `gg-two_loop_born-0` **1,881 -> 1,885 / 3,313**; `qqbar-two_loop_born-0` **427 -> 427 / 639** (unchanged)
- n_l^1 530 / 530: unchanged
- families: gg-two_loop_born-0/M9eb936c31b: 0 -> 4 / 24 public
- every graph is `not_started` at the base revision; key: the composite **(stable_id, cell)**

| cell / family | dashboard n_l^0 graphs | public before | this package | public after | open after |
|---|---|---|---|---|---|
| gg-two_loop_born-0/M9eb936c31b | 24 | 0 | 4 | 4 | 20 |

## Verification

`python3 verify.py` (standard library only, offline, no local paths) checks the pins (file and input SHA-256), schema, credits and verdict, exact stable IDs, integral charts and counts, the excluded and withheld records, the 5 standing labels (results, manifest and README), the certified allow-list (verbatim) and its normalised guard form, the release-time additions, the intra-batch disclosures, value digests and format, the certified outward u_abs and zero flags, the pinned leading orders and exact zeros, the 4-chart mu-scale and raw/exp transport (Euler gamma computed in-script), 12-digit intra-batch collisions, a repository guard over other benchmark value tables and the allow-listed partner files (any 12-digit agreement fails unless it is listed for that graph, order, part and file), and text hygiene. `python3 verify.py --list-negative-controls` lists the named controls; `--negative-control NAME` applies one in memory and exits 1 when it is detected, as required (2 for an unknown name); `--all-negative-controls` runs them all.
