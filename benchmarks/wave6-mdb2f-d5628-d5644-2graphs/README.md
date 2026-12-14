# Symanzik wave 6, Mdb2f06aa16 FamBeamHeavy: gg D5628 and D5644 (zero overlap, precision rescue of the Wave 5 holds)

Bare single-graph full SU(3) Born interferences of **2** two-loop n_l^0 gg graphs, **D5628** and **D5644** of the integral family **Mdb2f06aa16** (chart FamBeamHeavy, cell `gg-two_loop_born-0`), at the archived 500 GeV event, orders eps^-8..eps^+1 in 4 charts (family 58 -> 60 / 102 public). Precision rescue of the two graphs held from `benchmarks/symanzik-wave5-36graphs-zero-overlap`. Produced by **GPT 6.3 Astra** and certified in fresh context, cross-model, by **Claude Opus 5.5**: **2/2 certified: 2 release_zero_overlap (D5628, D5644), 0 release_shared_pole_allowlist, 0 withhold**. Public two-loop count **2,908 -> 2,910 / 4,482 (64.9%)**; `gg-two_loop_born-0` **1,935 -> 1,937 / 3,313**; `qqbar-two_loop_born-0` **443 -> 443 / 639** (unchanged); n_l^1 530 / 530 unchanged; open **1,574 -> 1,572**.

## failed_or_unmet_first

Release steward (Claude Opus 5.5):

- Zero overlap: D5628 and D5644 are both release_zero_overlap. The certification scanned all 6,423 tracked blobs (4732 plain, 1682 gzip, 9 xz, 0 bz2; 2,642,259,918 bytes decoded; synthetic controls 4/4 and real plain / gzip / xz positive controls fired) at 9638c682, which is exactly the base of this commit: 0 strict (>= 16-digit) and 0 near (>= 12-digit) matches at any chart, order or part, 0 pole-order matches (no allow-list entry needed), 0 matches against the concurrently released D3656, D1276 and D3447, and 0 intra-batch cross-graph coincidences. The verifier's repository guard re-checks every benchmark value table at 12 digits.
- Precision rescue of the two Wave 5 holds: both graphs were held from benchmarks/symanzik-wave5-36graphs-zero-overlap for precision (eps^0 u_rel 8.464e-3 for D5628 and 8.503e-3 for D5644 in raw|mu=mt, above the 1e-3 cut). Wave 6 refitted two FamHeavy sunrise-type bank masters (alias errors near 1e-14.7, from 1e-8.7); the published values reach eps^0 u_rel 2.1950e-07 (D5628) and 2.1830e-07 (D5644), worst chart raw|mu=mt, on the published three-significant-digit u_abs, and agree with the Wave 5 values within 6.917e-44 (D5628) and 6.912e-44 (D5644) of the combined uncertainty. That package's record of the hold is historical and is left unchanged; this package supersedes it.
- Precision: all 80 chart x order entries (eps^-8..+1) carry the certified strict three-significant-digit outward u_abs and zero flags (0/160 shortfalls, 0 zero-floor violations; 24 exact-zero entries carry u_abs = 0). The producer's eps^0 u_rel 2.1797e-7 was computed on the unrounded six-digit diagnostic; on the published u_abs the maximum is 2.1950e-07 (D5628) and 2.1830e-07 (D5644).
- The two graphs share one numerator exporter and one RustRed reduction (21 masters each) but are pairwise distinct: no value of one lies within the combined u_abs of the other at any chart, order or part (eps^0 separated by at least 2.542e+06 x the combined u_abs).
- Scope: single archived 500 GeV point; single numerator exporter; fresh primes 900 and 901 share the RustRed reduction checkpoint (no independent IBP solver); single RustFlow engine; no master bank shipped; one producer (GPT 6.3 Astra) with fresh-context cross-model certification (Claude Opus 5.5), no second independent production of these two graphs. The release packaging is a separate Claude Opus 5.5 session from the certification.
- Certifier strings carried with internal workspace aliases and gate codes reworded (meaning unchanged): 1 strings reworded; the standing labels are verbatim and pinned in verify.py.
- Dashboard not updated by this commit (by design): 2 pending moves for the dashboard steward after the moves of benchmarks/m8fe7-d3656-d1276-2graphs, benchmarks/m5a08-d3447-rescue-1graph; public two-loop 2,908 -> 2,910 / 4,482 (64.9%), open 1,574 -> 1,572.

Fresh-context cross-model certification, Claude Opus 5.5, failed_or_unmet_first restated for the public record (all non-blocking):

- Non-blocking: the producer-reported eps^0 u_rel 2.1797e-7 uses the unrounded 6-digit hkc_v2 u_abs; on the published three-significant-digit u_abs the maximum is 2.195e-7 (D5628) and 2.183e-7 (D5644). Both pass the 1e-3 cut.
- Non-blocking: hkc_v2 'order+4' cannot trigger the read-time window rejection for these graphs (min R valuation -1, so max master order used is +3 even when extended). The order-overrun control used a synthetic extended series (eps^-2 entry added), which exited 5 as required.
- Non-blocking: a first bank-tamper control at 1e-9 relative shifted values by only 0.076 u_abs (below the uncertainty). It was re-sized to 1e-7 relative, which fired at 7.6 u_abs; the 1e-9 floor is recorded.
- Non-blocking: no .bz2 blobs are tracked at HEAD; bz2 decoding is covered by the synthetic injection control only.
- Non-blocking: repository HEAD advanced from 72118403 to 9638c682 (D3656/D1276 and D3447 benchmark packages) during certification. The open-set check and the full overlap scan were repeated at 9638c682 with 0 hits; the 72118403 scan was also clean.

Producer, failed_or_unmet_first restated for the public record:

- Producer (GPT 6.3 Astra, Symanzik wave 6), failed_or_unmet_first of the campaign: Fewer than 40 precision-qualified graphs; Fewer than 10 precision-qualified qqbar graphs; 11 inherited Front F reductions have no two-prime check and are excluded from contractions; Bank has fewer than 760 distinct keys. Only these 2 graphs qualified for release from Wave 6.

## Credits and authorization

- Production (authoritative values): **GPT 6.3 Astra** (authoritative values: Symanzik wave 6 precision repair of the two held FamBeamHeavy graphs, RustRed reduction, RustFlow bank masters with exact Symanzik (U,F) reuse, hkc_v2 contraction)
- Fresh-context cross-model certification: **Claude Opus 5.5** (fresh-context cross-model certification at 9638c682: 2/2 certified: 2 release_zero_overlap (D5628, D5644), 0 release_shared_pole_allowlist, 0 withhold)
- Release packaging and the release-time audits (value parity with the certified manifest and the producer results, certified outward u_abs over eps^-8..+1, chart transport, self-contained verifier with repository guard and negative controls): **Claude Opus 5.5** (a separate session from the certification).
- AUTHORIZED for public benchmark release by the fresh-context cross-model certification of Claude Opus 5.5 (2/2 certified: 2 release_zero_overlap (D5628, D5644), 0 release_shared_pole_allowlist, 0 withhold), with all 4 shared and 6 per-graph standing labels carried verbatim.

## Standing labels (required on every graph, verbatim)

1. Bare, gauge-dependent single-graph Born interference at archived500 only (4 charts exp|raw x mu=mt|mu2=1, eps^-8..+1). No channel totals or counterterms.
2. One numerator exporter and one RustRed reduction shared by both graphs; fresh primes 900/901 re-probed (14,532 residues, 0 mismatches). No independent IBP reduction.
3. Single RustFlow engine family for masters; fits A and B are not independent solvers. Master reuse relies on exact Symanzik (U,F) keys; 3 one-loop-product masters agree with closed forms to ~1e-68.
4. Keep three significant digits of u_abs; digits beyond u_abs are informational.

## Per-graph standing labels (verbatim)

**D5628** (`5bfca7a2f77d95ce9407fe8b261dcd71`):

- Disposition: release_zero_overlap. Zero overlaps at >= 16 digits and at 12-16 digits across all 6423 tracked blobs at HEAD 9638c682 (including the D3656/D1276/D3447 packages).
- Worst eps^0 u_rel on published three-significant-digit u_abs is 2.1950e-7, far below the 1e-3 release cut on all four charts.
- Previously held in Wave 5 (eps^0 u_rel 8.46e-3); Wave 6 replaced two FamHeavy sunrise-type bank masters with alias errors near 1e-14.7 (from 1e-8.7). Values agree with Wave 5 within 7e-44 of the combined uncertainty.

**D5644** (`9f291eb3882f81c420a48b18d3feae37`):

- Disposition: release_zero_overlap. Zero overlaps at >= 16 digits and at 12-16 digits across all 6423 tracked blobs at HEAD 9638c682 (including the D3656/D1276/D3447 packages).
- Worst eps^0 u_rel on published three-significant-digit u_abs is 2.1830e-7, far below the 1e-3 release cut on all four charts.
- Previously held in Wave 5 (eps^0 u_rel 8.46e-3); Wave 6 replaced two FamHeavy sunrise-type bank masters with alias errors near 1e-14.7 (from 1e-8.7). Values agree with Wave 5 within 7e-44 of the combined uncertainty.

## Allow-list (binding)

Binding: this package has no allow-list; any repository match of its values at 12 or more significant digits, at any order or part, is a failure; finite orders (eps^0, eps^+1) are never allow-listed.

(none: both graphs are release_zero_overlap)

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

u_abs is the certified three-significant-digit outward (ceiling) bound of the certified manifest, never below the certified diagnostic u_abs (u_abs_diagnostic_6sf, its six-significant-digit print) nor the independent 230-digit re-sum; numerical_zero = max(|Re|, |Im|) <= u_abs; u_rel = u_abs / max(|Re|, |Im|) on significant entries. Digits beyond u_abs are informational. The release audit confirms exact value parity with the certified manifest and the producer result file, 0 shortfalls, 0 zero-flag mismatches and 0 zero-floor violations over all 80 chart x order entries, and 4-chart mu-scale / raw-exp transport closing far below the verifier tolerance.

## Graphs

| graph | stable ID | chart | disposition | leading order | rel. u at eps^0 (exp\|mu=mt / raw\|mu=mt) | worst rel. u at eps^0 | Wave 5 hold, raw\|mu=mt | allow-list links |
|---|---|---|---|---|---|---|---|---|
| D5628 | `5bfca7a2f77d95ce9407fe8b261dcd71` | FamBeamHeavy | release_zero_overlap | eps^-2 | 1.668e-07 / 2.195e-07 | 2.195e-07 | 8.464e-3 | 0 |
| D5644 | `9f291eb3882f81c420a48b18d3feae37` | FamBeamHeavy | release_zero_overlap | eps^-2 | 1.669e-07 / 2.183e-07 | 2.183e-07 | 8.503e-3 | 0 |

## Dashboard move

To be applied by the dashboard steward from `catalogue_entries.json`, after the pending moves of `benchmarks/m8fe7-d3656-d1276-2graphs`, `benchmarks/m5a08-d3447-rescue-1graph`; not by this commit: **2 x `not_started -> complete (release with label)`**.

- public two-loop coverage: **2,908 -> 2,910 / 4,482 (64.9%)**; open **1,574 -> 1,572**
- `gg-two_loop_born-0` **1,935 -> 1,937 / 3,313**; `qqbar-two_loop_born-0` **443 -> 443 / 639** (unchanged)
- n_l^1 530 / 530: unchanged
- Mdb2f06aa16 (all cells): 60 -> 62 / 104 public
- every graph is `not_started` at the base revision; key: the composite **(stable_id, cell)**

| cell / family | dashboard n_l^0 graphs | public before | this package | public after | open after |
|---|---|---|---|---|---|
| gg-two_loop_born-0/Mdb2f06aa16 | 102 | 58 | 2 | 60 | 42 |

## Verification

`python3 verify.py` (standard library only, offline, no local paths) checks the pins (file and input SHA-256), schema, credits and verdict, exact stable IDs, integral charts and counts, the excluded and withheld records, the 4 shared and the per-graph standing labels (results, manifest and README), the empty allow-list, value digests and format, the certified outward u_abs and zero flags, the pinned leading orders and exact zeros, the 4-chart mu-scale and raw/exp transport (Euler gamma computed in-script), 12-digit intra-package collisions, a repository guard over other benchmark value tables (any 12-digit agreement fails), and text hygiene. `python3 verify.py --list-negative-controls` (or `--list-injects`) lists the named controls; `--negative-control NAME` (or `--inject NAME`) applies one in memory and exits 1 when it is detected, as required (2 for an unknown name); `--all-negative-controls` (or `--inject all`) runs them all.
