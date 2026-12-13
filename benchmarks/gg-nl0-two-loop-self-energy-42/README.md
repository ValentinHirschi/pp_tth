# gg n_l^0 two-loop top self-energy insertions: the remaining 42 graphs of gg-two_loop_born-0 (release with label)

Bare single-graph Born interferences of the **42 remaining** gg n_l^0 two-loop graphs of the family `two-loop-self-energy-insertions` (a two-loop top-quark self-energy inserted on a top propagator of a tree-level gg -> t tbar H host), cell `gg-two_loop_born-0`, at two phase-space points (`archived500`, `authors1tev`), in 4 charts, orders eps^-3..eps^0 plus a separately labelled eps^1 block. Scheme: **'t Hooft-Veltman scheme** (four-dimensional external states), Feynman gauge, bare (no counterterm).

An independent clean-room cross-model review returned **PASS-WITH-FINDINGS**:

| order block | release | release with label | withhold |
|---|---|---|---|
| science orders eps^-3..eps^0 (`results`) | 0 | **42** | 0 |
| positive order eps^1 (`results_eps1`) | 0 | **41** | **1** (D5662, eps^1 only) |

- **new_graph_count = 42**: all 42 keys `(stable_id, gg-two_loop_born-0)` are `not_started` on the dashboard at the base revision `a9248bf9` (dashboard v48); 0 overlap with any complete or partial row and with `benchmarks/nl0-bubble-insertions-massive-hosts/` (the 28 previously public graphs of this family).
- Dashboard move (to be applied by the dashboard steward, not by this commit): **42 x `not_started -> complete (release with label)`** in `gg-two_loop_born-0`.
  - `gg-two_loop_born-0`: **1,395 -> 1,437 / 3,313**
  - family `two-loop-self-energy-insertions`: **28 + 42 = 70/70 (100.0%) closed**
  - public two-loop coverage: **2,251 -> 2,293 / 4,482 (51.2%)**
- Topologies: 14 three-gluon (non-Abelian, colour C_A C_F), 14 Abelian rainbow (C_F^2), 14 Abelian crossed (full colour -2/9 of the matrix normalisation, with colour-resolved parts) on 14 host trees.

Producer: Claude Opus 5.5. Independent clean-room reviewer: Gemini 4 Neon. Release steward: Claude Opus 5.5.

## Release labels (a)-(f) (from the independent review; all apply to every graph)

- **(a) eps^1 PUBLISHED AND LABELLED SEPARATELY.** `results_eps1` is kept apart from the primary eps^-3..eps^0 science orders. 41 graphs are released with label at eps^1. **D5662** (stable_id `84d4f68e46228adfdaf6b101f917a384`, host D1095, Abelian rainbow) is **withheld at eps^1 ONLY** (both events, all charts, also removed from `values_hp.json`): its `authors1tev raw_mu=mt full` eps^1 Re uncertainty `delta_Re = 6.8076e-25` under-covers the binary64-kinematics shifts found by the review, `4.751e-24` (covariant-trace path, 6.98x) and `9.616e-24` (80-digit rectified momenta, 14.13x). Cause: on host D1095 at authors1tev, T_B = +1.8631e-8 is a 2,611x accidental cancellation against T_A = -4.8645e-5, while the scalar kappa_host is set by |T_A|. It stays withheld until `delta_Re >= 1.0e-23` (per-form-factor |A_n||dT_A| + |B_n||dT_B| propagation). Its central value is exact (<= 9.17e-38), and its eps^-3..eps^0 orders are released with label like every other graph.
- **(b) BINARY64 KINEMATICS AND POST-PREREGISTRATION DELTA EXTENSION.** The fixed binary64 event momenta carry off-shell defects up to `2.37e-15` and momentum-conservation residuals up to `5.68e-14 GeV`. This gives up to `9.37e-15` graph-level spread between the exact helicity and covariant-trace tree evaluators (they agree to <= 4.54e-79 on 80-digit on-shell rectified momenta) and up to `2.87e-13` shift against rectified momenta. The producer extended delta after preregistration with the `u_tree` term; it covers **3,360/3,360** science-order entries (eps^-2..eps^0, Re and Im) with max pull `0.3520` (trace) / `0.8980` (rectified). Its single scalar kappa_host is the limitation behind label (a).
- **(c) G0 CALIBRATION: LEGACY 13-DIGIT ROUNDING.** The worst G0 calibration difference, `4.609e-13` against `benchmarks/nl0-bubble-insertions-massive-hosts/results.json` (above the 1e-13 sub-target), is the 13-digit precision of that published table: **0/896** entries outside its published delta, max pull `0.01465`. The same two-loop pipeline agrees with an independent 85-digit closed-form 2F1 route to `<= 2.71e-48`.
- **(d) ON-SHELL x -> 1 ANCHOR NOT ATTEMPTED.** The on-shell anchor (Broadhurst-Gray-Schilcher / Melnikov-van Ritbergen) was not attempted. Off-shell universal MS-bar ultraviolet anchors (Z_2 and -Z_m for C_A C_F and C_F^2, and the three-gluon vertex sign) verify all five sub-topologies to `<= 6.40e-46` at all 12 kinematic x points.
- **(e) CROSSED-GRAPH COLOUR-RESOLVED EXTRAS (POST-PREREGISTRATION).** Crossed graphs also carry `CF_CF` (C_F^2, exact fraction `-8` of full colour) and `CF_mCA2` (-C_F C_A/2, exact fraction `+9`). They go beyond the primary full-colour deliverable; their sum reproduces full colour (independently `6.32e-39`; `verify.py` re-checks it on the 40-digit values).
- **(f) BARE SINGLE GRAPHS, SCOPE AND COUNTS.** Bare single Feynman-gauge graphs in the 't Hooft-Veltman scheme; gauge dependent; **no gauge-invariant sum or total over graphs is formed or claimed**; no counterterm; gluon polarisation sums use the **opposite beam as reference vector** (p2 for the gluon of p1 and vice versa), as in the published n_l^0 bubble-insertion package. **+42** new graphs close **70/70 = 100.0%** of `two-loop-self-energy-insertions` and move public coverage **2,251 -> 2,293 / 4,482 (51.2%)**. No central value was recomputed or re-serialised for the release (max_ulp = 0.00 between `results.json` and `values_hp.json`; independent 85-digit central values agree to <= 9.17e-38). Producer Claude Opus 5.5, independent clean-room reviewer Gemini 4 Neon.

Informational: direct chart transport of the 40-digit strings agrees to 9.61e-36 at worst in the review's normalisation (small numerical eps^-3 residuals mixed in before the analytic zero was imposed), about 20 orders of magnitude below delta.

## Conventions

- Quantity: signed Re and Im of 2 sum_{spins, colours} B^* M_G in GeV^-2, unaveraged, g_s = |y_t| = 1, 16 helicity configurations, explicit SU(3).
- Events: `archived500` = point "archived" of `benchmarks/two-loop-complete-mixed-gg.json` (m_t = binary64(173.3) GeV, m_H = 125 GeV); `authors1tev` = `benchmarks/qqbar-bridge-partners/fixtures/authors1tev-point.json` (nominally m_t = 175 GeV, m_H = 125 GeV; the fixture values m_t = binary64(175.00000000000017) GeV and m_H = binary64(124.99999999999945) GeV are used, including in the chart transport).
- Charts: `raw_mu2=1` = measure (mu^2)^eps/(16 pi^2) d^Dk/(i pi^(D/2)) per loop, mu^2 = 1 GeV^2; with L = ln(m_t^2 / GeV^2): `raw_mu=mt` = raw_mu2=1 x exp(2 L eps), `exp_mu2=1` = raw_mu2=1 x exp(2 gamma_E eps), `exp_mu=mt` = raw_mu2=1 x exp((2 L + 2 gamma_E) eps).
- `results[event][chart][stable_id][component][order] = [Re, Im, delta_Re, delta_Im]`, orders eps^-3..eps^0; `results_eps1[event][chart][stable_id][component]` = the same for eps^1. eps^-3 is an analytic zero (UV-only two-loop insertion on a tree), printed as exact zero with zero delta.
- Uncertainty: delta = max(|route 1 - route 2|, 2e-15 |component|, u_tree); see `results.json` key `uncertainty`.
- Identify graphs only by the composite key `(stable_id, gg-two_loop_born-0)`; display names are metadata.

## Files

- `results.json`: header, the 6 labels, dispositions, `withheld_eps1` record, dashboard move, provenance digests, producer checks, per-graph metadata, `results` (eps^-3..eps^0, byte-for-byte the producer's binary64 values) and `results_eps1` (41 graphs).
- `values_hp.json`: the producer's 40-digit central values (strings verbatim), orders eps^-2..eps^1, D5662 eps^1 removed.
- `verify.py`: standard-library offline verifier with negative controls. `MANIFEST.sha256`.
- Not shipped: the producer's master-integral table (sha256 `fb2f624ebf7914a0a4886ac22efec790ae6cd0209c31d7e9a240db0d5cd54839`), pinned in `results.json` with the producer results (`64bdda33042171f2518f247d21b73627744b5ccf75a2b35db89c7a4e5594ec0d`), producer 40-digit values (`2a7421e81ea12a996326106e220fb002960e069dc1023eb236fed87f463c1a4a`), producer record (`caef647014ab130985b32cc5cbf6280e6be76d765c64d032b665fadb1591decb`) and independent review record (`f98eccacc47d2f0a7961d6eee227c19aac82f9754bed8de9ec06309983ca9948`).

## What `verify.py` checks

    python3 -B verify.py               # with-priors mode when run inside the repository
    python3 -B verify.py --standalone  # package files only

MANIFEST; the 42 pinned keys (cell, names, topologies, dispositions, 0 duplicates); 2,240 component entries / 3,360 science-order values (finite, delta > 0, eps^-3 exact zero) and the producer digest of the `results` block; the eps^1 block (41 graphs, 552 entries, D5662 absent, withhold record and condition); chart transport of all 40-digit values from `raw_mu2=1` to the other 3 charts (tolerance 1e-30 relative to the component scale); crossed colour sums and fractions; binary64 projection of `values_hp.json` equal to `results.json` (max_ulp = 0); labels (a)-(f) and counts; three privacy scanners. With the repository present it also checks 0 overlap with `benchmarks/nl0-bubble-insertions-massive-hosts/` and the 70 family rows of `dashboard/remaining/gg-two_loop_born-0-items.jsonl` (28 complete + the 42 here, currently `not_started`). Negative controls (wrong cell, swapped stable_id, reinjected D5662 eps^1, 1e-12 chart perturbation, nonzero eps^-3, colour-sum corruption, one-ulp mismatch, zero/negative delta, NaN, MANIFEST, labels, privacy, prior overlap) must all be detected.

## The 42 graphs

Value column: `archived500`, `raw_mu=mt`, full colour, eps^0, Re (GeV^-2).

| # | name | stable_id (cell gg-two_loop_born-0) | topology | host tree | integral family | eps^1 | value | delta |
|---|---|---|---|---|---|---|---|---|
| 1 | D1266 | `fde48cb7244330304d7a62f96aa5bd2b` | 3g-nonAbelian | D0444 | Md553a7978f | released | -1.8392994349003526e-06 | 7.680e-21 |
| 2 | D1282 | `5c74724f649ddc9c6d2d1d53c83e19cf` | 3g-nonAbelian | D0450 | Md553a7978f | released | -1.7070490862547143e-06 | 4.184e-21 |
| 3 | D2780 | `8bfa8dcc2b1fdd7fe3e78d1591a216e6` | Abelian-crossed | D0444 | M1c84cbdd25 | released | 1.2664099081152587e-08 | 1.814e-22 |
| 4 | D2783 | `0710dd80ea87d81f161283bff06d9706` | Abelian-rainbow | D0444 | M0d83a1568c | released | 5.971919345494688e-08 | 3.024e-21 |
| 5 | D2800 | `0f1e313adf14d0b7e749c4f8b7c558fe` | Abelian-crossed | D0450 | M1c84cbdd25 | released | 1.590458251091596e-08 | 1.037e-22 |
| 6 | D2803 | `50717e3256ab0717ade79c1786fa233e` | Abelian-rainbow | D0450 | M0d83a1568c | released | -2.1027740870616236e-07 | 1.559e-21 |
| 7 | D3426 | `5bda639197cee7f8738dafe9759da435` | 3g-nonAbelian | D1065 | M5a08cd7164 | released | -8.297992304139338e-07 | 1.660e-21 |
| 8 | D3430 | `330218d43463ee38058842ad1d838e55` | 3g-nonAbelian | D1071 | M5a08cd7164 | released | 4.072233409688557e-07 | 8.144e-22 |
| 9 | D3431 | `2cdf818e6c18b78ce26f433cb6960a6d` | 3g-nonAbelian | D1066 | M5a08cd7164 | released | 4.965479060209353e-07 | 9.931e-22 |
| 10 | D3432 | `453d6e5adcb83bdc343160f78204b6b1` | 3g-nonAbelian | D1072 | Md553a7978f | released | -3.8516944818726105e-06 | 2.071e-20 |
| 11 | D3449 | `dd47ced3b565f6b29114fc3b109d80c3` | 3g-nonAbelian | D1078 | M5a08cd7164 | released | -1.8348072830800807e-06 | 3.670e-21 |
| 12 | D3452 | `1e7ce8236a8bf9b60bf25ac792555f63` | 3g-nonAbelian | D1082 | M5a08cd7164 | released | 9.935232420519629e-07 | 1.987e-21 |
| 13 | D3453 | `297487473432851ad7c9c89fd3d7731b` | 3g-nonAbelian | D1077 | M5a08cd7164 | released | 7.430456866524598e-07 | 1.486e-21 |
| 14 | D3454 | `5b828c764587e80cb153766e966becc9` | 3g-nonAbelian | D1083 | Md553a7978f | released | -6.8730045537525625e-06 | 5.763e-20 |
| 15 | D3473 | `e70017cd86e794c441aa36e0d630c2f1` | 3g-nonAbelian | D1090 | Md553a7978f | released | -3.88957636229648e-06 | 7.779e-21 |
| 16 | D3476 | `749adfa4fc11bbecb6b1adb5eac3a965` | 3g-nonAbelian | D1094 | Md553a7978f | released | -5.851778798852001e-06 | 1.350e-20 |
| 17 | D3478 | `aa1e27666dc9ec96751e3737620d21f7` | 3g-nonAbelian | D1089 | M5a08cd7164 | released | -1.1661038882505175e-06 | 2.332e-21 |
| 18 | D3479 | `23a42786edeabec26775a1eb4fbad7eb` | 3g-nonAbelian | D1095 | M5a08cd7164 | released | -9.783224518985804e-07 | 1.957e-21 |
| 19 | D5346 | `0d83cb2c0a2051c719f5ff1b1d96a21c` | Abelian-crossed | D1065 | M34b6775636 | released | 2.5852305510561763e-07 | 5.170e-22 |
| 20 | D5347 | `717496b067f1dedb88c2063ec1e99830` | Abelian-crossed | D1066 | M34b6775636 | released | -1.3687332281171923e-07 | 2.737e-22 |
| 21 | D5370 | `61e648af3a8cd92795829e0f10ed77d4` | Abelian-crossed | D1071 | M34b6775636 | released | -1.3520274350528564e-07 | 2.704e-22 |
| 22 | D5371 | `04d6b13caf1b241ddc66660a314e80e2` | Abelian-crossed | D1072 | M1c84cbdd25 | released | 3.194087801384318e-08 | 4.887e-22 |
| 23 | D5408 | `3182bb2f8988e54f98aeac5c198cad18` | Abelian-rainbow | D1065 | M0d83a1568c | released | -1.6377811498671366e-06 | 3.276e-21 |
| 24 | D5409 | `f17d351b46d1bbbf37a494a97bbabdb4` | Abelian-rainbow | D1066 | M0d83a1568c | released | 9.029518833732779e-07 | 1.806e-21 |
| 25 | D5422 | `85974fdcb5494a0f7450ea2c81fc1440` | Abelian-rainbow | D1071 | M0d83a1568c | released | 7.405453645530821e-07 | 1.481e-21 |
| 26 | D5423 | `0ed3ada467a5c5318bf4a11e6ed4fba6` | Abelian-rainbow | D1072 | M0d83a1568c | released | 1.717141578160268e-07 | 8.157e-21 |
| 27 | D5466 | `0d945702458e1c91d13732d00e4ecece` | Abelian-crossed | D1077 | M34b6775636 | released | -2.232879691010399e-07 | 4.466e-22 |
| 28 | D5467 | `fb43e83d52ee19b563f1be59d9c4469e` | Abelian-crossed | D1078 | M34b6775636 | released | 4.538924847982748e-07 | 9.078e-22 |
| 29 | D5490 | `284a8d0260d6d63d2204e16041112eea` | Abelian-crossed | D1082 | M34b6775636 | released | -2.313677079580487e-07 | 4.627e-22 |
| 30 | D5491 | `26311f20ac9f413584987d1a73fb6422` | Abelian-crossed | D1083 | M1c84cbdd25 | released | 3.795740305817988e-08 | 1.362e-21 |
| 31 | D5528 | `321219a149967d15b53e830fc96313c2` | Abelian-rainbow | D1077 | M0d83a1568c | released | 1.3896528564677842e-06 | 2.779e-21 |
| 32 | D5529 | `dc53c6b5ea623f39e6ef2895618db2c2` | Abelian-rainbow | D1078 | M0d83a1568c | released | -3.3829173304378955e-06 | 6.766e-21 |
| 33 | D5541 | `031a868af0205cd1c0d6372c98ce5e4e` | Abelian-rainbow | D1082 | M0d83a1568c | released | 1.6402746831411188e-06 | 3.281e-21 |
| 34 | D5542 | `915193b891f6c77dca7cb4f5b3b4529e` | Abelian-rainbow | D1083 | M0d83a1568c | released | 1.4255269642396347e-07 | 2.268e-20 |
| 35 | D5586 | `9514a4176973c8a3b45fc006a6a4207c` | Abelian-crossed | D1089 | M34b6775636 | released | 3.5334863555565456e-07 | 7.067e-22 |
| 36 | D5587 | `8b9e63b8b62cd063b14bd485bae65a10` | Abelian-crossed | D1090 | M1c84cbdd25 | released | 2.8777305880846008e-08 | 8.492e-23 |
| 37 | D5610 | `c585bef85c878d6dbf437078d414887e` | Abelian-crossed | D1094 | M1c84cbdd25 | released | 6.544850055715293e-08 | 3.342e-22 |
| 38 | D5611 | `0a755b046cd6bed775804b3fdaf96c58` | Abelian-crossed | D1095 | M34b6775636 | released | 2.793863343058944e-07 | 5.588e-22 |
| 39 | D5648 | `4fc083e447ae3077779d1cb3045572c0` | Abelian-rainbow | D1089 | M0d83a1568c | released | -2.426401575623481e-06 | 4.853e-21 |
| 40 | D5649 | `548f9ec31cf5b59755bad3ecc0fcfbd4` | Abelian-rainbow | D1090 | M0d83a1568c | released | -5.893003663339776e-07 | 1.275e-21 |
| 41 | D5661 | `1d33fda1a1e127e1893683d8fad8db62` | Abelian-rainbow | D1094 | M0d83a1568c | released | -5.594881829685319e-07 | 5.033e-21 |
| 42 | D5662 | `84d4f68e46228adfdaf6b101f917a384` | Abelian-rainbow | D1095 | M0d83a1568c | **withheld** | -1.9768361388055913e-06 | 3.954e-21 |
