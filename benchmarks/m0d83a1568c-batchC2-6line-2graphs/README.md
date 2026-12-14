# M0d83a1568c batch C2: 2 n_l^0 two-loop graphs on 6-line master blocks, gg 1 and qqbar 1 (release with label)

Bare single-graph Born interferences of **2** two-loop n_l^0 graphs of the integral family **M0d83a1568c** (chart FamId): **D1314** in `gg-two_loop_born-0` (7-line top 247, 6-line master blocks 183/231), which **closes M0d83a1568c batch B at 22 of 22 FamId graphs (100.0%)**, and **D386** in `qqbar-two_loop_born-0` (6-line top 249), the **first graph with block 249 published**, at the archived 500 GeV event, orders eps^-4..eps^0 in 4 charts (raw and exp measure x mu = m_t and mu^2 = 1 GeV^2), with eps^-8..eps^-5 bounded and eps^1 supplementary. Both graphs are **released with label** after an independent cross-model review (verdict **PASS-WITH-FINDINGS**: 2 release-with-label, 0 plain release, 0 withhold).

- Producer: **Claude Opus 5.5** (640-bit two-route flows of the 57-master block-249 closure with sectors 121, 185 and 249, exact PARI/GP row LCMs of the 14 new rows, single-graph exporter, reduction and contraction). Independent cross-model reviewer: **GPT 6.3 Astra** (verdict PASS-WITH-FINDINGS, 2 of 2 release-with-label; a uniqueness proof of the master-102 boundary, 180 GF(p) IBP coefficient checks with code independent of the producer's compiled IBP engine, 436 exact LCM divisions, an independent 704-bit two-radius ODE integration of all 17 new masters through +3, a 160-digit contraction and 6 of 6 negative-control types). Release steward: Claude Opus 5.5.
- **new_graph_count = 2**: both graphs are `not_started` on the dashboard at base revision `648b8806` and in none of the pending packages before it; no value of either graph is public elsewhere (their stable ids occur only in non-value open listings and graph-topology/routing fixtures; in-tree scan: 0 value overlaps, 0 key collisions).
- Dashboard move (to be applied by the dashboard steward from `catalogue_entries.json`, after the pending moves of `benchmarks/m8fe7e9b8b1-batchA-crossed17`; not by this commit): **2 x `not_started -> complete (release with label)`**
  - `gg-two_loop_born-0`: **1,539 -> 1,540 / 3,313** (+1)
  - `qqbar-two_loop_born-0`: **368 -> 369 / 639** (+1)
  - public two-loop coverage: **2,437 -> 2,439 / 4,482 (54.4%)**, 0 duplicates, 0 key collisions
  - family M0d83a1568c (n_l^0, dashboard tables): **79 -> 81 / 164** public, **83 open**
- Key: the composite **(stable_id, cell)**. Display names are per cell.

## Failed or unmet first (from the independent review)

1. No unmet science gate. Eight imaginary components differ by over half a printed ULP between 100 and 160 digits. Seven exceed half a ULP comparing serialized values with 160 digits. All fit u_abs.
2. Master 102 is uniquely determined within the physical region expansion. Its first free hard and soft solves are square 7 by 7 at gauge orders 7 and 4. The broader recursion is constrained. Full rank follows from the exact indicial determinant. Direct tensor and soft symmetry checks agree within 4e-189 scaled. No mixed region survives the scaleless massless subintegral.
3. Unused +4 diagnostics for 104 and 105 exceed the extrapolated allowance in both fits. These masters enter D386 only through +2. The stand-alone closure also has two unused +15 excesses against the batch C1 master bank (benchmarks/m0d83a1568c-batchC1-6line-2graphs). No tail certification.
4. Single exporter implementation. Shared family and seed generation, pole planning and scalar Frobenius routines. Independent sparse elimination, Taylor kernel, numerator boundary calculation and contraction.
5. The producer changed the sensitivity rule after its original boundary perturbation threshold failed. Independent controls below test the equations directly.

Item 3 spells out the review's internal alias of the earlier master bank; the items are otherwise verbatim (recorded in `results.json` `review_text_adaptations`).

Scope note: with benchmarks/m0d83a1568c-batchB-5line-9graphs (9), benchmarks/m0d83a1568c-batchB2-5line-10graphs (10) and benchmarks/m0d83a1568c-batchC1-6line-2graphs (2), D1314 closes all 22 FamId graphs of M0d83a1568c batch B (22 of 22 = 100.0%). D386 is the first published graph with the 6-line top 249; the other 4 FamId graphs needing block 249, the 3 needing block 219, the 2 needing block 250, the 3 FamId graphs with the 7-line top mask 251 and the crossed-chart graphs remain open; after this package 81 of the 164 n_l^0 graphs of M0d83a1568c on the dashboard are public and 83 remain open.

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

Every graph inherits all 6 standing labels plus its per-graph additional_labels. Both graphs are cleared for release-with-label (GPT 6.3 Astra, PASS-WITH-FINDINGS, 2 of 2) using verbatim producer values from the pinned producer results file results_batchC2_6line.json.

## Findings (disclosed; none blocks release with label)

- (a) **Graph tops and master blocks.** D1314 (gg) has a 7-line top (mask 247) whose largest required master blocks have 6 lines (183/231, the blocks first published with D557); it is the last open FamId graph of M0d83a1568c batch B. D386 (qqbar) has the 6-line top 249 and needs the master blocks 121, 185, 217, 248 and 249; it is the first graph with block 249 published. The merged master bank adds 17 masters to the bank of the earlier batch C1 release: 26 and 51 (sector 57), 36 (169), 94 and 95 (121), 96-102 (185), 103 (233) and 104-107 (the four 6-line masters of 249). Only the master orders used by these two graphs are certified; the blocks 219 and 250 and the 7-line top 251 needed by other open FamId graphs are not part of this package.
- (b) **Printed digits vs 160-digit recomputation.** Eight imaginary components (2 of D1314, 6 of D386) differ by more than half a printed ULP between the producer's 100-digit contraction and the reviewer's 160-digit recomputation: D1314 at eps^-3 in exp|mu=mt and raw|mu=mt by 5.649 ULP each; D386 by 0.628 to 14.922 ULP (maximum exp|mu=mt eps^-1). Seven serialized 46-digit components differ from the 160-digit values by more than half a ULP: D1314 6.124 and 5.236 ULP (at most 1.233e-53 of u_abs), D386 0.546 to 15.250 ULP (at most 2.538e-51 of u_abs). Every difference is a tiny fraction of u_abs: 0 component, modulus, zero-floor, high-pole or transport shortfalls. The two D1314 components are imaginary parts of about 2e-59 next to a real part of about -1.95e-7 (eps^-3); every D386 entry concerned (eps^-3..eps^-1) is a numerical zero, consistent with zero within u_abs. Rows (100-digit producer value vs 160-digit recomputation):

| graph | chart | order | component | ULPs | fraction of u_abs |
|---|---|---|---|---|---|
| D1314 | `exp\|mu=mt` | -3 | im | 5.649 | 1.1367e-53 |
| D1314 | `raw\|mu=mt` | -3 | im | 5.649 | 8.9673e-54 |
| D386 | `exp\|mu=mt` | -3 | im | 0.628 | 1.7453e-51 |
| D386 | `exp\|mu=mt` | -2 | im | 1.532 | 1.0353e-51 |
| D386 | `exp\|mu=mt` | -1 | im | 14.922 | 2.4828e-51 |
| D386 | `raw\|mu=mt` | -3 | im | 0.628 | 1.3512e-51 |
| D386 | `raw\|mu=mt` | -2 | im | 0.807 | 4.1170e-52 |
| D386 | `raw\|mu=mt` | -1 | im | 1.627 | 2.0442e-51 |

Serialized 46-digit value vs 160-digit recomputation:

| graph | chart | order | component | ULPs | fraction of u_abs |
|---|---|---|---|---|---|
| D1314 | `exp\|mu=mt` | -3 | im | 6.124 | 1.2323e-53 |
| D1314 | `raw\|mu=mt` | -3 | im | 5.236 | 8.3113e-54 |
| D386 | `exp\|mu=mt` | -2 | im | 1.250 | 8.4470e-52 |
| D386 | `exp\|mu=mt` | -1 | im | 15.250 | 2.5375e-51 |
| D386 | `raw\|mu=mt` | -2 | im | 0.546 | 2.7867e-52 |
| D386 | `raw\|mu=mt` | -1 | im | 2.014 | 2.5304e-51 |
| D386 | `raw\|mu2=1` | -2 | im | 0.589 | 9.9880e-52 |

- (c) **Master-102 boundary.** Master 102 (sector 185, numerator k.tb) is the first numerator master in a flowed system. The scalar region data of the producer's boundary tool gave inconsistent eta -> infinity blocks in sector 185, so its region coefficients were solved from the over-determined block recursion (full column rank); all 40 flows then have worst boundary residual <= 2^-583.3, and freeing the scalar masters 94, 96 and 104 as a control reproduces their boundary values to <= 2^-596 absolute. GPT 6.3 Astra independently proved the boundary unique: Master 102 is uniquely determined within the physical region expansion. Its first free hard and soft solves are square 7 by 7 at gauge orders 7 and 4. The broader recursion is constrained. Full rank follows from the exact indicial determinant. Direct tensor and soft symmetry checks agree within 4e-189 scaled. No mixed region survives the scaleless massless subintegral. The first free hard and soft systems are square 7 x 7 (masters 96-102) at gauge orders 7 and 4, 4,256 and 4,368 equations in 608 and 624 systems, with minimum singular-value ratios 0.4624 and 0.5938; the independent large-mass (direct tensor) and soft-symmetry calculations agree with the solved coefficients within 1.284e-191 and 3.916e-189 scaled, so no free parameter remains. A direct perturbation of the solved 102 coefficient by 1e-6 is rejected (normalized residual at least 4.554e-21, threshold 1e-100). Master 102 enters D386 only through the differential system: D386 has no direct 102 coefficient.
- (d) **Shared bank and unused master tails.** Merged master bank versus the bank of the earlier batch C1 release: all 88 shared masters identical, 0 allowance excesses in 3,520 comparisons. The separate stand-alone block-249 closure versus that bank: 2 excesses in 1,600 comparisons, both at the unused order +15 (masters 76 and 78, maximum ratio 1.1447); none through +4. The independent ODE found unused +4 excesses for masters 104 (ratio 166.2) and 105 (ratio 827.1) in both fits; these masters enter D386 only through +2. High-order master tails are not used and not certified (standing label 1).
- (e) **Single-implementation numerator exporter.** Numerators come from one exporter implementation (standing label 5). Producer checks: the modular Feynman-rule check 0 failures, the binary64 check worst scaled error 3.388e-14 (D1314) and 3.606e-16 (D386), 8 of 8 exporter negative controls detected per graph. The reviewer audited the exporter records and replayed the modular check on graph and family samples with 0 mismatches; 128 Born Ward-identity amplitudes per graph vanish. The reviewer's checks share family and seed generation, pole planning and the scalar Frobenius routines with the producer; sparse elimination, Taylor kernel, the numerator boundary calculation and the contraction are independent.
- (f) **Independent cross-model verification.** GPT 6.3 Astra verified the two graphs with code independent of the producer's compiled modular IBP engine: an unpruned C++ sparse GF(p) elimination of all twelve operators checked all 180 reduction coefficients (2 fresh primes per graph, disjoint from the producer's pools; 0 mismatches; no reported master a pivot); exact row-LCM verification of the 14 new rows performed 436 exact divisions (14 monic, 0 mismatches) and 114 differential-matrix checks matched; an independent 704-bit GMP Taylor integration on two radii (2^-25, 2^-24; degree 280) compared all 17 new masters at orders -4..+3 in 272 comparisons with 0 shortfalls (worst error 0.4376 of the allowance, master 95) plus 1,020 leave-one-out fit checks (maximum ratio 0.4825); a 160-digit contraction (170-digit cross-check) reproduced all 80 graph/chart/order rows with 0 component, modulus, zero-floor, high-pole or transport violations (max transport ratio 0.0199), and 6 of 6 negative-control types were rejected (perturbed master 93 or 104, doubled normalisation, swapped chart, a printed allowance lowered by one last-place unit, an extra IBP term, and the direct master-102 boundary perturbation). For D386 the chart-swap control uses order +1 because its finite term is insensitive to a chart swap within allowance.
- (g) **Scope: batch B closure, block 249 and open targets.** With benchmarks/m0d83a1568c-batchB-5line-9graphs (9), benchmarks/m0d83a1568c-batchB2-5line-10graphs (10) and benchmarks/m0d83a1568c-batchC1-6line-2graphs (2), D1314 closes all 22 FamId graphs of M0d83a1568c batch B (22 of 22 = 100.0%). D386 is 1 of the 5 FamId graphs needing block 249; the other 4 (D0707, D1754, D1811 gg; D170 qqbar) stay open, as do the 3 FamId graphs needing block 219 (D0811, D1861 gg; D309 qqbar), the 2 needing block 250 (D1479, D3687 gg), the 3 FamId graphs with the 7-line top mask 251 and the crossed-chart graphs.

Producer disclosures:

- Scope: the producer run harvested 1 of the 5 block-249 FamId graphs (D386 qqbar) plus D1314; D170 (qqbar), D0707, D1754 and D1811 (gg) were not harvested because the remaining production budget after the master flows was needed for the D1314 reduction and verification. D386 was exported before D170 because its expected cost fit. Block 219 (D0811, D1861, D309) was not attempted.
- Budget efficiency: the first D1314 reduction was stopped by its own CPU limit (450 CPU-s) without output because the reducer had no checkpointing; the rerun with per-prime checkpoints needed 143 + 1 construction primes (699.8 CPU-s).
- Flow cost: 640-bit flows of the 57-master block-249 closure cost 122.6 CPU-s each on average (40 flows, 4,904 CPU-s, 61% of the run), above the about 70 CPU-s of the 183/231 system.
- Boundary method change: master 102 (sector 185, numerator k.tb) has its boundary region coefficients solved from the over-determined block recursion because the scalar region data gave inconsistent blocks (worst residual 2^-19.5); the flow tool therefore differs from the one pinned by the earlier batch C1 release (the change is opt-in). See finding (c) for the independent uniqueness proof.
- Producer boundary perturbation control: imposing the scalar region data on master 102 shifts exactly the 11 predicted masters (sectors 185 and 249) and leaves the other 46 unchanged to <= 1e-181.3 relative, but the smallest shift is 1e-13.5 relative, not above the preset 1e-6; it fires only under a separation rule adopted afterwards. The independent review tested the equations directly (finding (f)).
- Gate caps were reallocated during production (master flows 3,200 -> 5,800 CPU-s, D1314 2,500 -> 2,650 CPU-s); every production step stayed within the 8,000 CPU-s production stop.
- D1314 used 144 construction primes: all 120 preregistered construction primes and 24 of the 44 preregistered spare primes, all fresh and disjoint from the 12 verification primes.
- The producer's fresh-prime verifier (4 primes x 2 fresh eps points per graph, 0 mismatches) runs on the same compiled modular IBP engine as the construction and is not independent; to fit the budget it reused the reduction's seeds. The independent review supplied a separate GF(p) elimination (finding (f)).
- Corrupted-master control: the contraction now aborts when a used master's route A and route B agree to fewer than 60 digits; a 1e-30 relative corruption of master 104 aborts the D386 contraction. A first 100-digit guard tripped on a genuine older 5-line master (97.9 digits) and was replaced by the 60-digit acceptance of the master gate.
- D1314 was contracted with the batch C1 master bank (it needs no new master); the contraction with the merged bank gives identical results.
- The two stable ids appear in earlier benchmark files only in non-value listings (see existing_benchmark_mentions); 0 value-bearing hits.
- Uncertainties exclude upstream binary64 rounding of the archived kinematics (m_t = binary64(173.3) GeV).

## Graphs

| display name | cell | stable_id | integral chart | top lines (mask) | master blocks | largest block lines | words | binary64 check worst | im beyond half ULP (100 vs 160 / serialized) |
|---|---|---|---|---|---|---|---|---|---|
| D1314 | gg-two_loop_born-0 | `f8b31209ce0943154c5e94d31599e8b2` | FamId | 7 (247) | 151, 167, 179, 181, 182, 183, 199, 227, 229, 230, 231 | 6 | 548 | 3.388e-14 | 2 / 2 |
| D386 | qqbar-two_loop_born-0 | `d6e802d3d3dabef00c0bf079f1a9dcdb` | FamId | 6 (249) | 121, 185, 217, 248, 249 | 6 | 56 | 3.606e-16 | 6 / 5 |

### Per-graph labels and finite parts

#### D1314 (`gg-two_loop_born-0`, `f8b31209ce0943154c5e94d31599e8b2`)

All 6 standing labels, plus these additional labels (verbatim from the review):

- Seven-line graph using six-line sectors 183 and 231. Completes Batch B at 22 of 22.
- 2 imaginary 100 versus 160 digit differences above half a printed ULP, maximum 5.6494 ULP. 2 serialized differences above half a ULP.

eps^0 central values (GeV^-2; full digits, allowances and all orders in `results.json`):

| chart | eps^0 | u_abs |
|---|---|---|
| `raw\|mu=mt` | 1.271449126345681160550400998043541264039179766e-5 - 3.704128011223709830800432547813762394007314943e-6 i | 5.05e-49 |
| `exp\|mu=mt` | 7.237934408401053771777414589158445794248290738e-6 - 3.187046221768707753708983722729407472821725396e-6 i | 3.55e-49 |
| `raw\|mu2=1` | 7.041198284788969198590204367933694320667627169e-4 + 6.379848647029325948590812321750425313508771750e-4 i | 3.32e-47 |
| `exp\|mu2=1` | 6.206686019291550026583134665986512234629059058e-4 + 5.694811025322067429130852697324401523434705875e-4 i | 2.79e-47 |

#### D386 (`qqbar-two_loop_born-0`, `d6e802d3d3dabef00c0bf079f1a9dcdb`)

All 6 standing labels, plus these additional labels (verbatim from the review):

- Six-line top 249. Master 102 enters the differential system only. The graph has no direct 102 coefficient. Its finite term is insensitive to a chart swap within allowance, so the chart control uses +1.
- 6 imaginary 100 versus 160 digit differences above half a printed ULP, maximum 14.9216 ULP. 5 serialized differences above half a ULP.

eps^0 central values (GeV^-2; full digits, allowances and all orders in `results.json`):

| chart | eps^0 | u_abs |
|---|---|---|
| `raw\|mu=mt` | 2.486000227328705841263820146033026311990242601e-6 + 2.299070118756968819942254302224438231326204717e-6 i | 1.33e-50 |
| `exp\|mu=mt` | 2.486000227328705841263820146033026311990242601e-6 + 2.299070118756968819942254302224438231326204717e-6 i | 1.25e-50 |
| `raw\|mu2=1` | 2.486000227328705841263820146033026311990242599e-6 + 2.299070118756968819942254302224438231326204717e-6 i | 2.64e-49 |
| `exp\|mu2=1` | 2.486000227328705841263820146033026311990242600e-6 + 2.299070118756968819942254302224438231326204717e-6 i | 2.20e-49 |

## Zero overlap and existing mentions

No complex entry (and no Re or Im component in 25 or more significant digits) of either graph appears in any of the 3944 files under `benchmarks/` (1139 gzip members decompressed); maximum common significant digits anywhere: 0; 0 dashboard key collisions. The stable ids occur only in these non-value listings:

- `benchmarks/gg-factorized-top-current/fixtures/native-five.json.gz` (D1314): graph-topology/routing fixture (graph definition: edges, propagators, vertices; no values)
- `benchmarks/m0d83a1568c-batchB-5line-9graphs/identity.json` (D1314): open (not_started) listing without values
- `benchmarks/m0d83a1568c-batchB-5line-9graphs/results.json` (D1314): open (not_started) listing without values
- `benchmarks/m0d83a1568c-batchB2-5line-10graphs/identity.json` (D1314): open (not_started) listing without values
- `benchmarks/m0d83a1568c-batchB2-5line-10graphs/results.json` (D1314): open (not_started) listing without values
- `benchmarks/m0d83a1568c-batchC1-6line-2graphs/identity.json` (D1314, D386): open FamId target listing of the earlier batch C1 package (no values)
- `benchmarks/m0d83a1568c-batchC1-6line-2graphs/results.json` (D1314, D386): open FamId target listing of the earlier batch C1 package (no values)

## Verification

    python3 -B verify.py
    python3 -B verify.py --inject all
    python3 -B verify.py --list-injects

`verify.py` uses the Python 3 standard library only, runs offline and writes nothing (it works from a read-only copy). It checks: the MANIFEST and all pins (file, input and content pins); schema; 2 = 1 gg + 1 qqbar graphs with the reviewed keys and 0 duplicates; top masks and master blocks (line counts recomputed from the masks); dispositions, credits, all 6 standing labels, the per-graph additional labels, the label rule, the scope note and the review's failed-or-unmet items in `results.json`, `verification_summary.json` and this README; findings (a)-(g) with their content (new master indices, the 8 + 7 rounding rows recomputed from the printed, 100-digit and 160-digit strings, the master-102 boundary systems, the shared-bank and unused-tail diagnostics, the exporter records and the independent counts); the 9 open FamId targets (none released); the per-graph value digests against digests pinned from the producer results file; 46-digit formatting; outward-rounded `u_abs`, allowance composition and `u_rel`; the zero floor and every `numerical_zero` flag; eps^-8..eps^-5 within allowance; gamma_E (Brent-McMillan) and m_t; exact Decimal chart transport (120 digits) for all 12 ordered chart pairs at eps^-4..eps^1 with the allowance of both sides and the bounded eps^-8..eps^-5 terms; zero overlap (in the repository it scans every sibling file under `benchmarks/`, gzip members included, for any number agreeing with a published value in 25 or more significant digits, for dashboard key collisions and for stable-id mentions outside the recorded non-value listings); public-text hygiene; and consistency with `verification_summary.json`. Every run also replays 55 negative controls in memory; each must fail. `--inject MODE` applies one of them and exits 1 with the failing checks; `--inject all` exits 0 only if every control is detected; an unknown mode exits 2.

The high-precision master values are not shipped (pinned in `manifest.json`), so central values are not re-contracted here; everything that does not need them is checked.
