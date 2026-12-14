# M0d83a1568c batch C1: 2 n_l^0 two-loop graphs with 6- and 7-line tops, gg 1 and qqbar 1 (release with label)

Bare single-graph Born interferences of **2** two-loop n_l^0 graphs of the integral family **M0d83a1568c** (chart FamId): **D3009** in `gg-two_loop_born-0` (6-line top, largest master block 5 lines) and **D557** in `qqbar-two_loop_born-0` (7-line top, largest master blocks 6 lines: the **first M0d83a1568c graph published with a 6-line master block**), at the archived 500 GeV event, orders eps^-4..eps^0 in 4 charts (raw and exp measure x mu = m_t and mu^2 = 1 GeV^2), with eps^-8..eps^-5 bounded and eps^1 supplementary. Both graphs are **released with label** after an independent cross-model review (verdict **PASS-WITH-FINDINGS**: 2 release-with-label, 0 plain release, 0 withhold).

- Producer: **Claude Opus 5.5** (640-bit flows of the new master blocks 182/230 and 183/231, exact PARI/GP row LCMs, single-graph exporter, reduction and contraction). Independent cross-model reviewer: **GPT 6.3 Astra** (verdict PASS-WITH-FINDINGS, 2 of 2 release-with-label; GF(p) IBP checks with code independent of the producer's compiled IBP engine, exact LCM verification, an independent 736-bit two-radius ODE integration, a 160-digit contraction and 5 of 5 negative-control types). Release steward: Claude Opus 5.5.
- **new_graph_count = 2**: both graphs are `not_started` on the dashboard at base revision `6b072b0c` and in none of the pending packages before it; no value of either graph is public elsewhere (their stable_ids occur only as open listings in the two earlier batch B packages and, for D3009, in a graph-topology fixture; in-tree scan: 0 value overlaps, 0 key collisions).
- Dashboard move (to be applied by the dashboard steward from `catalogue_entries.json`, after the pending moves of `benchmarks/m0d83a1568c-batchB-5line-9graphs`, `benchmarks/m0d83a1568c-batchA-crossed19`, `benchmarks/m0d83a1568c-batchB2-5line-10graphs`, `benchmarks/m8fe7e9b8b1-batchA-final9-famid`, `benchmarks/m8fe7e9b8b1-batchA-22graphs`; not by this commit): **2 x `not_started -> complete (release with label)`**
  - `gg-two_loop_born-0`: **1,525 -> 1,526 / 3,313** (+1)
  - `qqbar-two_loop_born-0`: **363 -> 364 / 639** (+1)
  - public two-loop coverage: **2,418 -> 2,420 / 4,482 (54.0%)**, 0 duplicates, 0 key collisions
  - family M0d83a1568c (n_l^0, dashboard tables): **77 -> 79 / 164** public, **85 open**
- Key: the composite **(stable_id, cell)**. Display names are per cell.

## Failed or unmet first (verbatim from the independent review)

1. Two D557 imaginary components at order -3 exceed half a printed ULP. Both differences are below 3e-54 of the printed allowance.
2. Graph tops have six and seven lines. Five and six describe the largest required master blocks. The eight new indices include 67 in sector 167, reconstructed in both six-line blocks.
3. One numerator implementation. Exporter checks audited from recorded evidence. Shared family operators, seed generator, singularity planner and infinity boundary solver. Independent elimination, rational evaluation, Taylor transport and contraction.
4. Extrapolating the graph allowance formula across all stored master orders gives 138 merged versus BA excesses at +11 through +15. None through +2, the highest order needed here. No release recommendation for the high-order master tails.

Scope note: with benchmarks/m0d83a1568c-batchB-5line-9graphs (9) and benchmarks/m0d83a1568c-batchB2-5line-10graphs (10), this package closes 21 of the 22 FamId graphs of M0d83a1568c batch B. D1314 (gg-two_loop_born-0) remains open in active production alongside the remaining 6- and 7-line M0d83a1568c targets (the 10 FamId graphs needing the 6-line blocks 219, 250 and 249, and 3 FamId graphs with the 7-line top mask 251); after this package 79 of the 164 n_l^0 graphs of M0d83a1568c on the dashboard are public and 85 remain open.

## Quantity and charts

Signed Re and Im of 2 sum_{spins,colours} B^* M_G in GeV^-2: unaveraged, bare, 't Hooft-Veltman scheme (D_s = D = 4 - 2 eps), Feynman gauge, g_s = y_t = 1; gg with physical polarisation sums. m_t = binary64(173.3) = 3048725841497293/17592186044416 GeV. With S the exp|mu=mt Laurent series and L = ln(1/m_t^2):

| chart | relation |
|---|---|
| `raw\|mu=mt` | S e^{-2 gamma_E eps} |
| `exp\|mu=mt` | S |
| `raw\|mu2=1` | S e^{(2L - 2 gamma_E) eps} |
| `exp\|mu2=1` | S e^{2 L eps} |

`raw` is the plain loop measure d^Dk/(i pi^{D/2}) per loop, `exp` the exponential measure e^{eps gamma_E} d^Dk/(i pi^{D/2}) per loop. The producer results file uses these chart keys; the numbers are copied verbatim. Each entry gives `re`, `im` (46 significant digits), `u_abs_35d` (35-digit ceiling of the allowance), `u_abs` (printed outward rounding), `u_rel`, `numerical_zero` and the allowance `parts`. eps^1 is kept as `eps1_beyond_science_orders` (supplementary, informational); at eps^-8..eps^-5 the producer serializes |value| and u_abs only, and every one vanishes within u_abs (`vanishing_orders_m8_to_m5`). `manifest.json` pins a SHA-256 digest of every graph's numbers, and `verify.py` pins the same digest computed from the producer results file.

Allowance: u_abs_35d = ceil35(10 x alias bound + |route A - route B| + propagated master |A - B| + master serialization + half unit of the printed Re and Im + |Decimal - mpmath| + 1e-95 relative). On numerical zeros (re^2 + im^2 <= u^2), u_abs_35d^2 >= re^2 + im^2. The printed u_abs satisfies Decimal(u_abs) >= Decimal.from_float(float(u_abs)) >= Decimal(u_abs_35d). The allowance excludes upstream binary64 kinematic rounding.

## Standing labels (verbatim from the independent review; all 6 apply to every graph)

1. No certification of unused high-order master tails.
2. Archived 500 GeV point only. Gauge-dependent individual graph in Feynman gauge. No amplitude completion claim.
3. Bare signed complex unaveraged Born interference in GeV^-2 with unit couplings and factor two included. Fixed t Hooft-Veltman scheme. Raw and exponential measures at top mass and one GeV.
4. Empirical allowances include tenfold alias estimates and exclude upstream binary64 kinematic rounding. Numerical zeros are consistent with zero within allowance.
5. Single numerator implementation. No independent second exporter.
6. Science orders -4 through 0. Order +1 is supplementary. Digits beyond the allowance are informational.

Every graph inherits all 6 standing labels plus its per-graph additional_labels. Both graphs are cleared for release-with-label (GPT 6.3 Astra, PASS-WITH-FINDINGS, 2 of 2) using verbatim producer values from the pinned producer results file results_batchC_6line.json.

## Findings (disclosed; none blocks release with label)

- (a) **Graph tops and master blocks.** D3009 (gg) has a 6-line top (mask 246) whose largest required master block has 5 lines (blocks 182/230). D557 (qqbar) has a 7-line top (mask 247) whose largest required master blocks have 6 lines (183/231); it is the first graph of M0d83a1568c published with a 6-line master block. The eight new master indices are 67 (sector 167, reconstructed in both 6-line blocks), 73 and 74 (182), 85 (230), 90, 91 and 92 (183) and 93 (231). Only the master orders used by these two graphs (through +2) are certified; the 6-line blocks 219, 250 and 249 needed by other open FamId graphs are not part of this package.
- (b) **D557 printed digits vs 160-digit recomputation.** Two D557 imaginary components at eps^-3 differ from the reviewer's 160-digit recomputation by more than half a printed ULP: exp|mu=mt by 1.946 ULP and raw|mu=mt by 15.317 ULP. Both differences are below 3e-54 of the printed u_abs (2.109e-54 and 1.431e-54), so there are 0 component and 0 modulus shortfalls. These components are numerically tiny (|Im| ~ 1e-60) next to a real part of order 1e-7; the producer worked at 100 digits. D3009 has no such component. Rows:

| graph | chart | order | component | ULPs | fraction of u_abs | printed | recomputed (160 digits) |
|---|---|---|---|---|---|---|---|
| D557 | `exp\|mu=mt` | -3 | im | 1.946 | 2.1089e-54 | `7.464187986445783174664837702413344852103228537e-60` | `7.4641879864457831746648377024133448521032285350535266958350363307e-60` |
| D557 | `raw\|mu=mt` | -3 | im | 15.317 | 1.4315e-54 | `9.853212571845197763575914892605108233065392148e-61` | `9.8532125718451977635759148926051082330653921326829806232331513793e-61` |

- (c) **Shared-bank high-order master-tail diagnostic.** A shared-bank diagnostic extrapolated the graph allowance formula (10x alias + route difference + serialization) to every stored master order. Merged bank versus the batch A master bank (BA): 138 excesses in 2,360 comparisons, all at the unused orders +11 through +15 (+11: 2, +12: 16, +13: 18, +14: 18, +15: 84) and none through +2, the highest master order needed by the two graphs. Merged versus the batch B2 bank: 0 in 3,200. The 6-line system S183 versus batch B2: 1 at +15 (ratio 1.0063); versus BA: 106 at +11..+15. The high-order master tails are not used and not certified (standing label 1). Here BA is the master bank of the earlier M0d83a1568c batch A release (masters with at most 4 lines).
- (d) **Single-implementation numerator exporter.** Numerators come from one exporter implementation (standing label 5). Producer checks: C1 (direct modular Feynman-rule evaluation) 0 failures and 0 mismatches, C2 (binary64) worst scaled error 2.406e-15 (D3009) and 1.519e-15 (D557), 8 of 8 exporter negative controls detected per graph. The reviewer audited the exporter from the recorded evidence and replayed C1 on graph and family samples with 0 mismatches; 128 Born Ward-identity amplitudes per graph vanish. The reviewer's checks share the family operators, seed generator, singularity planner and infinity boundary solver with the producer; elimination, rational evaluation, Taylor transport and contraction are independent.
- (e) **Independent cross-model verification.** GPT 6.3 Astra verified the two graphs with code independent of the producer's compiled modular IBP engine: an unpruned sparse GF(p) elimination checked all 146 reported reduction coefficients (2 primes, 0 mismatches, no reported master a pivot); exact PARI/GP row-LCM verification of the new rows performed 218 exact divisions (8 monic, 0 mismatches) and 108 differential-matrix checks matched; an independent 736-bit GMP Taylor integration on two radii (2^-21, 2^-24; 12 samples each, degree 280) compared the 8 new masters at orders -4..+3 in 128 comparisons with 0 shortfalls (worst error 0.1209 of the allowance, master 91); it shares the infinity-series boundary solver with production. A 160-digit contraction (170-digit cross-check) reproduced all 80 chart/order rows with 0 component, modulus, zero-floor, high-pole or transport violations (max transport ratio 0.0647), and 5 of 5 negative-control types (perturbed master, normalisation, chart, a printed allowance lowered by one ULP, an extra IBP term) were rejected.
- (f) **Scope: batch B closure and open targets.** With benchmarks/m0d83a1568c-batchB-5line-9graphs (9 graphs) and benchmarks/m0d83a1568c-batchB2-5line-10graphs (10 graphs) this package closes 21 of the 22 FamId graphs of M0d83a1568c batch B. D1314 (gg) stays open in active production (its exporter run stopped at its CPU limit; its 6-line master blocks are in the producer's bank). Also open: the 10 FamId graphs that need the 6-line blocks 219, 250 or 249, 3 FamId graphs with the 7-line top mask 251, and the crossed-chart graphs.

Producer disclosures:

- Scope: the producer run harvested 2 of the 13 open FamId targets of its census (D3009 gg; D557 qqbar). Not harvested: D1314 (gg) and the 10 graphs needing the 6-line blocks 219 (D0811, D1861, D309), 250 (D1479, D3687) and 249 (D0707, D170, D1754, D1811, D386).
- D1314: its single-graph exporter run stopped at its 1,000 CPU-s limit just after check C1 passed (0 failures), before C2, the exporter negative controls and the output files. A rerun (about 1,250 CPU-s plus about 170 CPU-s for reduction and verification) did not fit the production budget and was not attempted. Its master blocks 183/231 are in the bank; numerator, reduction, verification and contraction remain.
- Blocks 219/250/249 were not flowed; each also needs 5-line blocks not yet flowed at 640 bits (91/155, 122/186, 121/185). Blocks 123 and 187 feed no open FamId graph.
- Speed targets not met: the exact row LCM (PARI/GP) took 21.9 CPU-s for rows 86-93 (target below 5 s per block); a 640-bit flow of the 54-master 183/231 system took 69.6 CPU-s on average (target 10-30 CPU-s).
- Method change: every Q(eps) coefficient of the flow is now evaluated exactly at the represented fixed-point eps with one final rounding, because the earlier fixed-point Horner evaluation failed on the monic 6-line row LCMs (integers of thousands of bits). Masters shared with the batch B2 bank agree to at least 102.3 digits.
- Gate caps were reallocated between production gates after the 183/231 probe; the concurrently admitted flow steps stayed below their gate cap.
- The construction prime list was extended from 80 to 116 fresh primes (still disjoint from the 12 verification primes) because D557 needed 105 + 1 stability primes.
- The producer's fresh-prime verifier (4 primes x 2 fresh eps points per graph, 0 mismatches) runs on the same compiled modular IBP engine as the construction and is not independent; the independent review supplied a separate GF(p) elimination (finding e).
- Producer negative control NC1 (on the 183/231 system) was run on one eps point, not two; the producer's negative controls NC1-NC4 all fired.
- The two stable ids appear in 4 earlier benchmark files (identity and results listings of the two batch B packages) only as not_started without values. The release scan, which also decompresses gzip members, finds the D3009 stable id in one more file, the graph-topology fixture native-five.json.gz of gg-factorized-top-current (graph definition only, no values).
- Uncertainties exclude upstream binary64 rounding of the archived kinematics (m_t = binary64(173.3) GeV).

## Graphs

| display name | cell | stable_id | integral chart | top lines (mask) | master blocks | largest block lines | words | C2 worst | im components beyond half ULP (review) |
|---|---|---|---|---|---|---|---|---|---|
| D3009 | gg-two_loop_born-0 | `9ef4f27c44433e6adc7fc13bd50c3ae3` | FamId | 6 (246) | 182, 230 | 5 | 213 | 2.406e-15 | 0 |
| D557 | qqbar-two_loop_born-0 | `6c6de1b3a907abc67f1cd2f510e6512d` | FamId | 7 (247) | 151, 167, 179, 181, 182, 183, 199, 227, 229, 230, 231 | 6 | 213 | 1.519e-15 | 2 |

### Per-graph labels and finite parts

#### D3009 (`gg-two_loop_born-0`, `9ef4f27c44433e6adc7fc13bd50c3ae3`)

All 6 standing labels, plus these additional labels (verbatim from the review):

- Graph top has 6 lines. Largest required block has 5 lines.

eps^0 central values (GeV^-2; full digits, allowances and all orders in `results.json`):

| chart | eps^0 | u_abs |
|---|---|---|
| `raw\|mu=mt` | 6.409016514781568638885802928518169270490038896e-6 - 2.537689834425191997979854855349122435462316275e-7 i | 5.85e-51 |
| `exp\|mu=mt` | 8.227227206520076751549005475767340483086556644e-6 - 1.969312685606907064338451724361965157927284977e-7 i | 5.80e-51 |
| `raw\|mu2=1` | -1.711030952423991432875451339488236665070732999e-4 - 1.310059193514430488585518008766602201330638948e-4 i | 1.01e-48 |
| `exp\|mu2=1` | -1.449038219005329099944583970041287410144551656e-4 - 1.171924225861969596196247525611062898325196974e-4 i | 1.01e-48 |

#### D557 (`qqbar-two_loop_born-0`, `6c6de1b3a907abc67f1cd2f510e6512d`)

All 6 standing labels, plus these additional labels (verbatim from the review):

- Graph top has 7 lines. Largest required block has 6 lines.
- Two D557 imaginary components at order -3 exceed half a printed ULP. Both differences are below 3e-54 of the printed allowance.

eps^0 central values (GeV^-2; full digits, allowances and all orders in `results.json`):

| chart | eps^0 | u_abs |
|---|---|---|
| `raw\|mu=mt` | 9.460387915498024834951770455274020769844084354e-6 + 1.894008724016918968633480022677478770266720691e-5 i | 9.50e-50 |
| `exp\|mu=mt` | 1.699883256685771730253429013960453588708214036e-5 + 2.118485568976939844530938962251948525694589526e-5 i | 1.32e-49 |
| `raw\|mu2=1` | -5.104331612963540511809041667193196752910451221e-4 + 1.025758166619572106250612812261046958225025990e-4 i | 3.83e-48 |
| `exp\|mu2=1` | -4.395655815413394918118871079253920818751616042e-4 + 9.170075553225475024864200410380021567776029249e-5 i | 2.98e-48 |

## Verification

    python3 -B verify.py
    python3 -B verify.py --inject all
    python3 -B verify.py --list-injects

`verify.py` uses the Python 3 standard library only, runs offline and writes nothing (it works from a read-only copy). It checks: the MANIFEST and all pins (file, input and content pins); schema; 2 = 1 gg + 1 qqbar graphs with the reviewed keys and 0 duplicates; top masks and master blocks (line counts recomputed from the masks); dispositions, credits, all 6 standing labels, the per-graph additional labels, the label rule, the scope note and the review's failed-or-unmet items in `results.json`, `verification_summary.json` and this README; findings (a)-(f) with their content (new master indices, the two D557 rounding rows recomputed from the printed and 160-digit strings, the 138 high-order tail excesses at +11..+15 only, the exporter records and the independent counts); the 11 open FamId targets (none released); the per-graph value digests against digests pinned from the producer results file; 46-digit formatting; outward-rounded `u_abs`, allowance composition and `u_rel`; the zero floor and every `numerical_zero` flag; eps^-8..eps^-5 within allowance; gamma_E (Brent-McMillan) and m_t; exact Decimal chart transport (120 digits) for all 12 ordered chart pairs at eps^-4..eps^1 with the allowance of both sides and the bounded eps^-8..eps^-5 terms; zero overlap (in the repository it scans every sibling file under `benchmarks/`, gzip members included, for any number agreeing with a published value in 25 or more significant digits, for dashboard key collisions and for stable-id mentions outside the recorded open listings and graph fixture); public-text hygiene; and consistency with `verification_summary.json`. Every run also replays 47 negative controls in memory; each must fail. `--inject MODE` applies one of them and exits 1 with the failing checks; `--inject all` exits 0 only if every control is detected.

The high-precision master values are not shipped (pinned in `manifest.json`), so central values are not re-contracted here; everything that does not need them is checked.
