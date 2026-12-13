# Final 12 massless-bubble-insertions graphs: gg 8 and qqbar 4 (release with label)

Bare single-graph Born interferences of the **last 12 graphs** of the group `massless-bubble-insertions` (each graph carries a massless ghost-loop or gluon-loop self-energy bubble in place of the light-quark bubble of an already-public host graph of the n_l^1 cells `gg-two_loop_born-1` / `qqbar-two_loop_born-1`; the ghost and gluon partners of one host obey the partner Ward ratio r(eps) below), at two phase-space points (`archived500`, `authors1tev`), in 4 charts (raw or exp measure, mu^2 = 1 GeV^2 or mu = m_t), orders eps^-4..eps^0 plus a separately labelled eps^1. Scheme: **'t Hooft-Veltman scheme**, D = 4 - 2 eps, Feynman gauge with ghosts, bare (no counterterm). Normalisation: 2 sum_{h,c} B* M_G in GeV^-2, bare, 't Hooft-Veltman scheme, Feynman gauge with ghosts, g_s = |y_t| = 1, unaveraged; measure int d^Dk/(i pi^{D/2}) per loop.

- **gg** (cell `gg-two_loop_born-0`), 8 new graphs: D0249, D0250, D0319, D0320, D0520, D0521, D0703, D0704 (components c_AB, c_BA, c_d = 0 exact, full). Closes gg massless-bubble-insertions at **296/296 = 100.0%**.
- **qqbar** (cell `qqbar-two_loop_born-0`), 4 new graphs: D035, D036, D104, D105 (component `full_colour`). Closes qqbar massless-bubble-insertions at **84/84 = 100.0%**.
- Together: **380/380** graphs of the group in the two Born x two-loop cells. Dispositions: **0 release, 12 release-with-label, 0 withheld**.
- Zero numerical regeneration: the certified producer table is embedded verbatim (`certified_table`); `verify.py` rebuilds it byte for byte, so every central value (`value_30d`), `u_abs_35d`, `u_abs` and entry is identical to the certified table.

Credits: producer **Claude Opus 5.5** (numerical tables); independent clean-room reviewer **Gemini 4 Neon** (fresh 96-digit masters, assembly and full 5,184-order audit; verdict PASS-WITH-FINDINGS); release steward **Claude Opus 5.5** (this package).

## Dashboard move (applied by the next dashboard recount, not by this commit)

- `gg-two_loop_born-0`: 8 x `not_started -> complete` (release with label); group massless-bubble-insertions 288 -> **296/296**.
- `qqbar-two_loop_born-0`: 4 x `not_started -> complete` (release with label); group massless-bubble-insertions 80 -> **84/84**.
- public two-loop coverage: **2,310 -> 2,322 / 4,482** (51.5% -> 51.8%), counting the preceding one-loop-products release (2,293 -> 2,310), which is recounted in the same dashboard update.

## Required release labels (verbatim from the independent review)

1. `post_prereg_3x_host_discrepancy_allowance`: Non-zero orders carry the producer's post-prereg 3x host-discrepancy kinematic allowance (u_kinematic_allowance). Against exact rectified on-shell authors1tev kinematics (m_t = 175 GeV, m_h = 125 GeV), 100% (2,304/2,304) of non-zero orders are covered (max pull 0.9972 on D0319). Largest host A_rel at authors1tev: 4.76e-13 (D036, D104), 4.53e-13 (D035, D105), 9.16e-14 (D0250, D0520); tight headroom on D0319 (2.37e-15) and D0320 (3.79e-15) where 8/2,304 non-zero orders reach pulls 1.008..1.725 when evaluated with unprojected off-shell binary64 Dirac traces.
2. `authors1tev_kinematic_root_cause_finding`: Independent clean-room 96-digit audit splits the root cause of the producer's authors1tev calibration offset: pairing raw off-shell binary64 authors1tev momenta (m_t = 175.00000000000017 GeV) with the exact m_t^2 = 30625 reduction DOES explain the F1/F2 longitudinal ~1e-18 zero-order residues and the D0140 longitudinal 3.05e-14..8.3e-14 offset (D0250, D0520), but DOES NOT explain the D040/D041 metric 2.6e-14 (eps^-1) to 1.59e-13 (eps^1) offset (D035, D036, D104, D105); our clean-room evaluation on identical off-shell binary64 momenta and m_t^2 = 30625 reduction matches published top6 D040/D041 metric to 5.42e-16/1.97e-16, locating the 1.59e-13 offset specifically to the producer's qqbar quark-current exporter path at authors1tev (conservatively covered, pulls <= 0.108).
3. `f1_f2_zero_order_residues`: F1/F2 physical-zero orders (eps^-3, eps^-2) carry ~1e-18 cancellation residues (vs ~1e-29 in published hosts), conservatively covered (0/2,880 failures) by the exact post-serialization squared-magnitude zero floor Decimal(u_abs_35d)^2 >= Decimal(re_30d)^2 + Decimal(im_30d)^2.
4. `gg_full_sum_of_components_foldin`: For all 8 gluon-fusion graphs, serialized 'full' is defined as c_AB + c_BA + c_d (with c_d = 0 exact), and the <= 1.68e-15 discrepancy against independent full-colour export is folded into u_abs.
5. `separate_eps1_beyond_science_orders`: Order eps^1 is retained separately under label 'eps1_beyond_science_orders' (and 'exact_colour_zero' on c_d; 0/864 label violations) and excluded from science-order (leading pole through eps^0) counts.
6. `feynman_gauge_no_individual_totals`: Bare individual Feynman-gauge diagrams with ghosts in the 't Hooft-Veltman scheme (2 sum_{h,c} B* M_G in GeV^-2, g_s = |y_t| = 1, unaveraged); individual graphs are gauge-dependent and must not be interpreted as standalone physical cross-section totals prior to gauge-invariant subset summation.
7. `post_prereg_g3_step_and_f34_soft_factor`: Producer's prereg 8-point master step variant (2.91e-24) was superseded post-prereg by a 10-point control (2.83e-28, bit-identical nominal masters, independently certified to 1.22e-28 vs route r2); F3/F4 leading-pole diagnostic includes the analytically derived soft-region factor 1/2 (Gamma(-4*eps)/Gamma(-2*eps) = 1/2, independently confirmed to 15 digits).

Per-graph label mapping (also in `results.json`, `release.dispositions.<graph>.labels`):

| graph | labels |
|---|---|
| D0249 | `post_prereg_3x_host_discrepancy_allowance`, `f1_f2_zero_order_residues`, `gg_full_sum_of_components_foldin`, `separate_eps1_beyond_science_orders`, `feynman_gauge_no_individual_totals` |
| D0250 | `post_prereg_3x_host_discrepancy_allowance`, `authors1tev_kinematic_root_cause_finding`, `f1_f2_zero_order_residues`, `gg_full_sum_of_components_foldin`, `separate_eps1_beyond_science_orders`, `feynman_gauge_no_individual_totals` |
| D0319 | `post_prereg_3x_host_discrepancy_allowance`, `gg_full_sum_of_components_foldin`, `separate_eps1_beyond_science_orders`, `feynman_gauge_no_individual_totals`, `post_prereg_g3_step_and_f34_soft_factor` |
| D0320 | `post_prereg_3x_host_discrepancy_allowance`, `gg_full_sum_of_components_foldin`, `separate_eps1_beyond_science_orders`, `feynman_gauge_no_individual_totals`, `post_prereg_g3_step_and_f34_soft_factor` |
| D0520 | `post_prereg_3x_host_discrepancy_allowance`, `authors1tev_kinematic_root_cause_finding`, `f1_f2_zero_order_residues`, `gg_full_sum_of_components_foldin`, `separate_eps1_beyond_science_orders`, `feynman_gauge_no_individual_totals` |
| D0521 | `post_prereg_3x_host_discrepancy_allowance`, `f1_f2_zero_order_residues`, `gg_full_sum_of_components_foldin`, `separate_eps1_beyond_science_orders`, `feynman_gauge_no_individual_totals` |
| D0703 | `post_prereg_3x_host_discrepancy_allowance`, `gg_full_sum_of_components_foldin`, `separate_eps1_beyond_science_orders`, `feynman_gauge_no_individual_totals`, `post_prereg_g3_step_and_f34_soft_factor` |
| D0704 | `post_prereg_3x_host_discrepancy_allowance`, `gg_full_sum_of_components_foldin`, `separate_eps1_beyond_science_orders`, `feynman_gauge_no_individual_totals`, `post_prereg_g3_step_and_f34_soft_factor` |
| D035 | `post_prereg_3x_host_discrepancy_allowance`, `authors1tev_kinematic_root_cause_finding`, `f1_f2_zero_order_residues`, `separate_eps1_beyond_science_orders`, `feynman_gauge_no_individual_totals` |
| D036 | `post_prereg_3x_host_discrepancy_allowance`, `authors1tev_kinematic_root_cause_finding`, `f1_f2_zero_order_residues`, `separate_eps1_beyond_science_orders`, `feynman_gauge_no_individual_totals` |
| D104 | `post_prereg_3x_host_discrepancy_allowance`, `authors1tev_kinematic_root_cause_finding`, `f1_f2_zero_order_residues`, `separate_eps1_beyond_science_orders`, `feynman_gauge_no_individual_totals` |
| D105 | `post_prereg_3x_host_discrepancy_allowance`, `authors1tev_kinematic_root_cause_finding`, `f1_f2_zero_order_residues`, `separate_eps1_beyond_science_orders`, `feynman_gauge_no_individual_totals` |

## Conventions

- Quantity: signed [Re, Im] of the Born interference per eps order, in GeV^-2: 2 sum_{h,c} B* M_G in GeV^-2, bare, 't Hooft-Veltman scheme, Feynman gauge with ghosts, g_s = |y_t| = 1, unaveraged; measure int d^Dk/(i pi^{D/2}) per loop. Individual graphs are gauge dependent; no gauge-invariant sum over graphs is formed or claimed.
- Events: `archived500` (sqrt(s) = 500 GeV, m_t = 173.3 GeV, exact m_t^2 = 3003289/100 GeV^2) and `authors1tev` (sqrt(s) = 1 TeV, m_t = 175 GeV, exact m_t^2 = 30625 GeV^2 in the reduction).
- Charts: `raw|mu2=1`, `exp|mu2=1`, `raw|mu=mt`, `exp|mu=mt`. Two-loop transport: exp = raw x exp(2 gamma_E eps); mu = m_t equals mu^2 = 1 times (m_t^2)^(2 eps).
- Parts: `metric`, `long` (longitudinal), `total` = metric + long. gg components: `c_AB`, `c_BA`, `c_d` (exact colour zero), `full` = c_AB + c_BA + c_d.
- Order labels: `science_order` (leading pole .. eps^0), `physical_zero_order` (below the leading pole), `internal_structural_order_m4` (eps^-4, kept for chart transport), `eps1_beyond_science_orders` (eps^1, separate), `exact_colour_zero` (all orders of c_d).
- Uncertainties: `u_abs_35d` is the producer allowance rounded up to 35 digits (non-zero orders include the post-preregistration kinematic allowance `u_kinematic_allowance`; zero orders are raised until Decimal(u_abs_35d)^2 >= Decimal(re_30d)^2 + Decimal(im_30d)^2 exactly); `u_abs` is binary64 rounded outward, Decimal(u_abs) >= u_abs_35d and Decimal(repr(u_abs)) >= u_abs_35d.
- Identify graphs only by `(stable_id, cell)`; display names are metadata.

## Files

- `results.json`: header, credits, dispositions with the per-graph labels and host data, the dashboard move, the 7 required labels, identities, provenance digests, `certified_table` (the certified producer table, verbatim) and `calibration_hosts` (the producer's own values of the 6 already-public host graphs D0141, D0140, D0431, D0432, D041, D040, copied verbatim from the certified producer checks record; used for the partner Ward identity and the published-host cross-check; not counted, not a release).
- `verify.py`: standard-library offline verifier with negative controls. `MANIFEST.sha256`.
- Provenance (sha256): certified producer table file `3bc0316b957d7a68c14591b01f97f3b3e04aeef21e5a6738d0c57a8aef008b25`, content `281c972f910a514a841e662d42ba6ab9100ab34c2e6119956ef855a229c84453`; producer checks record content `6ea521784736aebd7fa08d0adfbbe6a0a92421072df55e7d6c09fabb69949cae` (calibration host values, canonical JSON, `4c12185c4760c73f90a38d661066809b6982e50bbd93192f1b06a1101cab41bf`); producer record content `10c43d3e6b02c514bc38d1262220e673c0fc5ccf44d2cb9504174f06502348d2`; independent review content `405ec2b33d15f3de3a0ebe182e5cc86b6942b5f7891f6ae02327dbf7e2ad9b3f`. Content digests: sha256 of the compact sort_keys JSON without the `content_sha256` and `content_sha256_rule` keys.

## What `verify.py` checks

    python3 -B verify.py                      # inside the repository: published host packages are auto-detected
    python3 -B verify.py --standalone         # package files only
    python3 -B verify.py --with-priors DIR    # DIR contains benchmarks/<published host packages>
    python3 -B verify.py --negative-controls  # tamper controls, each must exit nonzero

MANIFEST; the 12 targets (keys, cells, hosts, families, bubbles, dispositions); byte-for-byte rebuild of the certified table (file `3bc0316b957d...`, content `281c972f910a...`) and the pinned calibration host values; the exact squared-magnitude zero floor on all 2,880 zero orders and outward binary64 `u_abs` on all 5,184 orders (printed and exact); c_d exact colour zeros and the 864 separate eps^1 labels; the 4 serialized identities to 1e-26 of the part scale (total = metric + long; full = sum of components; exact chart transport eps^-4..eps^1 with gamma_E from its own series; partner Ward ratio r(eps) = (-15 + 9 eps)/(2(1 - eps)) between ghost + gluon partners and the producer host, plus the internal ghost/gluon ratios); the 7 labels verbatim in `results.json` and this file and the per-graph mapping; no bare scheme abbreviation; the dashboard arithmetic; privacy. With the published host packages (`benchmarks/gg-topside6-wp5-top6-precision-upgrade/`, `benchmarks/gg-wp4-rem19-d0431-d0432-precision-upgrade/`) it re-derives the kinematic allowance factors A_rel (3 x the largest host-vs-published discrepancy over components, charts, parts and orders) for all 24 graph-events, re-runs the relation-on-public cross-check (each graph against r-weighted published host values within the summed allowances) and, inside the repository, finds the 12 dashboard rows. Negative controls: MANIFEST tamper, central-value shift, 1-ULP `u_abs` drop, zero-floor breach, chart-transport corruption, partner Ward perturbation, missing graph, bare scheme abbreviation, missing label, c_d non-zero, eps^1 relabelled, injected local path, and (with priors) a shifted calibration host.

## The 12 graphs

Value column: `archived500`, chart `raw|mu2=1`, component `full` (gg) or `full_colour` (qqbar), part `total`, eps^0, Re (GeV^-2), shown as its binary64 projection (the 30-digit string is in `results.json`); `u_abs` of that entry.

| # | channel | name | stable_id | cell | bubble | host (family) | status | value | u_abs |
|---|---|---|---|---|---|---|---|---|---|
| 1 | gg | D0249 | `1ce4d850af29264ac0f7656bd7de3e79` | gg-two_loop_born-0 | ghost loop | D0141 (F1) | release-with-label | -1.072682224243533e-08 | 1.079e-18 |
| 2 | gg | D0250 | `c4c279b291bf09062b49ad7c2e5971b9` | gg-two_loop_born-0 | ghost loop | D0140 (F2) | release-with-label | -2.598602884275131e-08 | 7.922e-19 |
| 3 | gg | D0319 | `01c1e1ea70f7af2d4067b565e56f1418` | gg-two_loop_born-0 | ghost loop | D0431 (F3) | release-with-label | 9.839907011942539e-07 | 5.835e-19 |
| 4 | gg | D0320 | `636b5add67c138bd5834ca55ef6fef60` | gg-two_loop_born-0 | ghost loop | D0432 (F4) | release-with-label | 1.039630566620500e-06 | 5.714e-19 |
| 5 | gg | D0520 | `2609e3a3cc7427f6dec93c2df299a4a9` | gg-two_loop_born-0 | gluon loop | D0140 (F2) | release-with-label | 1.217084776715060e-06 | 7.850e-18 |
| 6 | gg | D0521 | `1c3fe67aec39871a2bfd6455c11e96d9` | gg-two_loop_born-0 | gluon loop | D0141 (F1) | release-with-label | 1.134139542755656e-06 | 1.063e-17 |
| 7 | gg | D0703 | `57ccf34158ca719df0a82f0d95a0d600` | gg-two_loop_born-0 | gluon loop | D0431 (F3) | release-with-label | 1.272208717839919e-05 | 6.023e-18 |
| 8 | gg | D0704 | `0137a0e92db403ed5bf89548322655a8` | gg-two_loop_born-0 | gluon loop | D0432 (F4) | release-with-label | 1.345308865638191e-05 | 5.909e-18 |
| 9 | qqbar | D035 | `90117c41b7a903e85ac06eca6bdd080b` | qqbar-two_loop_born-0 | ghost loop | D041 (F1) | release-with-label | -2.139001187327781e-08 | 3.828e-18 |
| 10 | qqbar | D036 | `a31b384bcca67e28cea4f35b779426f3` | qqbar-two_loop_born-0 | ghost loop | D040 (F2) | release-with-label | -5.085509781611304e-08 | 4.857e-18 |
| 11 | qqbar | D104 | `360cd10d895aded0ef72ca8cafa497ab` | qqbar-two_loop_born-0 | gluon loop | D040 (F2) | release-with-label | 3.117880336549941e-06 | 4.792e-17 |
| 12 | qqbar | D105 | `d38cfe6f011ff3ec7147ddea7cabb92b` | qqbar-two_loop_born-0 | gluon loop | D041 (F1) | release-with-label | 2.998726597877073e-06 | 3.766e-17 |
