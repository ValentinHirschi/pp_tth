# gg WP6 pentagons batch A, hosts D0149-D0154 and D0480: 21 graphs released with label (archived 500 GeV only)

Two-loop g g -> t tbar H graphs of the WP6 pentagon class: a massless one-loop self-energy (light-quark, ghost or gluon loop) inserted into a one-loop pentagon host. Seven hosts (D0149, D0150, D0151, D0152 of family X7825b3482d; D0153, D0154 of family X7c3402b1f1; D0480 of family X51d6c9a13c), each with its two bubble partners: **21 graphs, all new, all `release-with-label`, 0 withheld**.

- **+7 `gg-two_loop_born-1`** (light-quark loop, n_l^1): D0149, D0150, D0151, D0152, D0153, D0154, D0480.
- **+14 `gg-two_loop_born-0`** (ghost and gluon loops, n_l^0): D0261, D0535, D0259, D0533, D0262, D0536, D0260, D0534, D0257, D0531, D0258, D0532, D0368, D0858.

None of the 21 is in another released package; together with `benchmarks/gg-wp6-pentagons-batchB` (21 further graphs, disjoint) this covers the 42 WP6 pentagon graphs.

Every graph is keyed by **(stable_id, cell)**. `stable_id` is the dashboard graph_id. Display names such as D0149 are not unique across cells. Match by stable id and cell, never by name.

**What these numbers are.** Each entry is a **bare single Feynman-gauge graph at one kinematic point** (the archived event, sqrt(s) = 500 GeV, m_t = 173.3 GeV). It is not a physical amplitude by itself, and the **longitudinal part is gauge dependent**. No other kinematic point is included.

## Released graphs

| display name [cell] | stable_id | host | family | loop | producer max U/M | review entries | review max pull | review max U/M |
|---|---|---|---|---|---|---|---|---|
| D0149 [gg-two_loop_born-1] | `1106230febcc12ed3098ae229c0dc1e2` | D0149 | X7825b3482d | light-quark loop | 2.4e-06 | 60/60 | 0.059 | 6.1e-07 |
| D0261 [gg-two_loop_born-0] | `01ac29f517fa603fead0a50a705c9760` | D0149 | X7825b3482d | ghost loop | 2.1e-06 | 60/60 | 0.059 | 5.6e-07 |
| D0535 [gg-two_loop_born-0] | `d15368aea552c505408eee8aef62baaa` | D0149 | X7825b3482d | gluon loop | 2.3e-06 | 60/60 | 0.059 | 6e-07 |
| D0150 [gg-two_loop_born-1] | `8b385f48cc62905df1ef36ca09f7e21a` | D0150 | X7825b3482d | light-quark loop | 6.6e-06 | 60/60 | 0.1 | 8.4e-07 |
| D0259 [gg-two_loop_born-0] | `eb4a198b385367f31be89fd5f70defa0` | D0150 | X7825b3482d | ghost loop | 5.9e-06 | 60/60 | 0.1 | 7.5e-07 |
| D0533 [gg-two_loop_born-0] | `47a05f4398bc2c2fc88f58cbe536ba00` | D0150 | X7825b3482d | gluon loop | 6.5e-06 | 60/60 | 0.1 | 8.3e-07 |
| D0151 [gg-two_loop_born-1] | `ab17a7b21ae77a03b72ba408aaccf87c` | D0151 | X7825b3482d | light-quark loop | 1.1e-05 | 60/60 | 0.065 | 1.2e-06 |
| D0262 [gg-two_loop_born-0] | `1158a08bcd8420490387a72e161c7932` | D0151 | X7825b3482d | ghost loop | 1e-05 | 60/60 | 0.057 | 1e-06 |
| D0536 [gg-two_loop_born-0] | `4c05a465a508f4673e2af82e12f0f224` | D0151 | X7825b3482d | gluon loop | 1.1e-05 | 60/60 | 0.062 | 1.2e-06 |
| D0152 [gg-two_loop_born-1] | `072351f5a40f93931ffe741b058554a4` | D0152 | X7825b3482d | light-quark loop | 3.6e-06 | 60/60 | 0.037 | 6.5e-07 |
| D0260 [gg-two_loop_born-0] | `b58e6097a1aabb195aab3394dc8098ce` | D0152 | X7825b3482d | ghost loop | 3.5e-06 | 60/60 | 0.034 | 5.8e-07 |
| D0534 [gg-two_loop_born-0] | `bc710dcc9175d095db53e98f33a17f3e` | D0152 | X7825b3482d | gluon loop | 3.6e-06 | 60/60 | 0.036 | 6.3e-07 |
| D0153 [gg-two_loop_born-1] | `b4c7e861133c509f345aacad9daae29c` | D0153 | X7c3402b1f1 | light-quark loop | 3.4e-05 | 60/60 | 0.043 | 2.1e-06 |
| D0257 [gg-two_loop_born-0] | `eb248d2860ebaa7d3680e52f6220af5a` | D0153 | X7c3402b1f1 | ghost loop | 2.5e-05 | 60/60 | 0.043 | 1.6e-06 |
| D0531 [gg-two_loop_born-0] | `3b0832375e19634f1c49731648ce7ad0` | D0153 | X7c3402b1f1 | gluon loop | 3.1e-05 | 60/60 | 0.043 | 1.9e-06 |
| D0154 [gg-two_loop_born-1] | `1ade8bed5af0d3add8148815fb685a82` | D0154 | X7c3402b1f1 | light-quark loop | 1.1e-05 | 60/60 | 0.026 | 1.3e-06 |
| D0258 [gg-two_loop_born-0] | `3e39fd5a269ef3737964e1b15f806298` | D0154 | X7c3402b1f1 | ghost loop | 8.1e-06 | 60/60 | 0.025 | 9.5e-07 |
| D0532 [gg-two_loop_born-0] | `90c39c5a8eb3f93d4cca76ce021a4b56` | D0154 | X7c3402b1f1 | gluon loop | 9.9e-06 | 60/60 | 0.026 | 1.2e-06 |
| D0480 [gg-two_loop_born-1] | `316224072e6287a242f7e930d353bfbb` | D0480 | X51d6c9a13c | light-quark loop | 8.1e-05 | 60/60 | 0.005 | 3.9e-05 |
| D0368 [gg-two_loop_born-0] | `57a22f2eaba829d88d24202e6c37db3d` | D0480 | X51d6c9a13c | ghost loop | 4.4e-05 | 60/60 | 0.0049 | 2.1e-05 |
| D0858 [gg-two_loop_born-0] | `4648038ac0c5a786c3e9be28b68a1c43` | D0480 | X51d6c9a13c | gluon loop | 6.4e-05 | 60/60 | 0.005 | 3.1e-05 |

Nothing in `dashboard/` is changed by this package.

## Values (`results.json`)

`results.json` is self-contained. For each graph, `charts` holds the producer's central values and the shipped conservative uncertainties, numbers unchanged:

- 4 charts: `archived|mu2=1|exp`, `archived|mu2=1|raw`, `archived|mu=mt|exp`, `archived|mu=mt|raw`;
- 3 parts: `graph`, `metric`, `longitudinal`;
- `value`: eps^-4..eps^0 coefficients as [Re, Im] (route R1 central value);
- `u_abs`: the shipped uncertainty U per order, U = max(delta1, delta2, |R1 - R2|), delta = 3 sigma per master-integration route;
- `M_cell` = max |value| of the cell, `U_abs` = max u_abs, `U_over_M` = U_abs / M_cell; per graph `M` (max |graph| over the mu2=1 charts), `max_U_over_M` and `max_U_over_M_by_chart`.

That is 21 graphs x 4 charts x 3 parts x 5 orders = **1,260 complex entries**, each with its U. Charts: exp = exp(2 gamma_E eps) x raw; mu=mt = (m_t^2)^(2 eps) x the mu2=1 chart, m_t = 173.3 GeV. The integral, assembly and partner conventions are given in `conventions`.

Method (producer): exact D = 6 - 2 eps one-loop IBP reduction (Laporta over finite fields, rational reconstruction in eps, verified at fresh primes) onto the pentagon-family masters; masters by sector decomposition with contour deformation in two routes (R1 central, R2 for the uncertainty). D0149-D0154 come from the producer's tightened record (pentagon masters re-integrated); D0480 comes from its base record. Producer max U/M over all 1,260 entries: **8.14e-05** (D0480, mu=mt|raw).

## Independent review and labels

A fresh-context independent review (own pure-Rust IBP reduction and sector-decomposition integrator, own assembly) gave the verdict **PASS-WITH-FINDINGS**, release table: release 0, release-with-label 21, withhold 0. Summary (all in `results.json` `summary`):

- **1,260/1,260** entries agree with the producer (max pull **0.10**, review max U/M **3.9e-05** <= 1e-4, producer U never understated).
- Exact reduction: **290,754/290,754** mod-p checks at fresh primes and eps, **0** mismatches.
- pySecDec cross-check of the D0149 host series, orders eps^-2..eps^1: pass, max pull **0.96**.
- Ghost, gluon and light-quark self-energies re-derived exactly in D: the partner factors rho equal the producer's.
- Review negative controls (flipped longitudinal sign, dropped pentagons, wrong host pentagons, swapped ghost/gluon rho, flipped contour, perturbed kinematics) all fail loudly.
- The review did **not** independently re-derive the numerators: the exported metric and longitudinal numerators are taken as given. Every graph carries this label.

Every graph carries the review's labels **verbatim** (field `review_labels_verbatim`, repeated first in `labels`; `review_reasons` holds its reasons):

> bare single Feynman-gauge graph at one kinematic point (archived, 500 GeV)

> longitudinal part gauge dependent

> numerator not independently re-derived by the reviewer (exported metric/long_direct numerators taken as given)

> kinematics: exact Y taken from the producer family block (shared input; f64-export cross-check max rel 6.6e-16)

D0153, D0154 and their partners (family X7c3402b1f1) also carry:

> X7c3402b1f1 physics qualification: nonzero exact longitudinal eps^-3, equal to the UV-pole term of the massless-corner triangle (producer master 8 = reviewer [0,0,1,1,1]); genuine given the exported long_direct numerator

D0480, D0368 and D0858 also carry:

> D0480 family: tightened vs base producer records differ in metadata keys only (shared fields identical)

Each graph then has two package labels with its own numbers: the uncertainty provenance (producer max U/M; review agreement, max pull, max |rev-prod|/M and review max U/M), and either the structural-zero statement or, for family X7c3402b1f1, the exact longitudinal eps^-3 statement.

## The longitudinal eps^-3 pole of family X7c3402b1f1

On the five hosts whose dressed line is adjacent to a top line (D0149-D0152, D0480) the longitudinal eps^-3 coefficient vanishes: max |long eps^-3|/M_cell <= 1e-13 in every chart (review: <= 3.5e-15). On D0153 and D0154 (family X7c3402b1f1) it does **not** vanish, and this is genuine QCD, not an export error. The longitudinal eps^-2 pole of the host integral equals C_8[eps^-1] x 1/4, the UV pole of master 8, the massless-corner triangle {Gluon[7], Gluon[8], Dressed} with two on-shell massless legs. All other master terms cancel to <= 2.5e-13 of the largest (review: 2.5e-13). So

    graph long[eps^-3] = (2i/(16 pi^2)) b_{-1} rho_L(0) V_long[eps^-2] = -i (8/3)/(16 pi^2)^2 rho_L(0) V_long[eps^-2],

with rho_L(0) = 1 (light-quark), 3/4 (ghost), -33/4 (gluon). `exact_longitudinal_pole` ships V_long[eps^-2] as exact rationals (GeV, mu^2 = 1) for both hosts (D0153: -7.626223547e-07 i, D0154: -6.862158128e-08 i, real parts below 1e-18), the master-8 term and the review's numbers. `verify.py` recomputes the analytic value and compares it with the shipped longitudinal eps^-3 coefficient of all 6 graphs in all 4 charts: agreement to <= 1e-13 relative. The value is gauge dependent like the rest of the longitudinal part, and it is genuine given the exported long_direct numerator.

## Findings carried

`summary.review_findings` and `summary.producer_findings_*` list every failed or unmet item of the records (free text copied with run labels replaced by [label]). Among them: the numerators were not re-derived by the review (labelled); a reviewer-side integrator bug was found by the first comparison and fixed, so the second comparison was not blind; preregistration deviations of the review (deformation scale, calibration fallback, D0480 escalation); a producer negative control that, by design, could not fail at the two-route gate (it fails the consistency check instead); route 2 of the producer reaches 6.8 / 7.8 digits on the D0153 / D0154 analytic pole (route 1: 15.2 / 13.1); the longitudinal pentagon weight is f64 round-off (contribution <= 1e-13 M), not exactly 0; and a metadata-only difference of the D0480 family records (labelled).

## Verify

```
python3 -B verify.py
```

Standard library only, no network; it writes nothing. Checks:

- the manifest, the pinned input records and producer files, and the exact inventory (21 keys = 7 `gg-two_loop_born-1` + 14 `gg-two_loop_born-0`, unique (stable_id, cell) and stable ids, 7 host groups, all new, all release-with-label, 0 withheld);
- the central values (per-graph sha256 pinned to the producer entry) and the structure;
- graph = metric + longitudinal and the eps^-4 zeros;
- the longitudinal eps^-3: <= 1e-13 M_cell on the 5 top-adjacent hosts, and the exact nonzero analytic value on D0153, D0154 and partners (<= 1e-13 relative);
- exact raw <-> exp and mu2=1 <-> mu=mt chart transport for all 21 graphs, both directions (<= 1e-13 of the larger cell scale);
- the exact partner relations on all 7 hosts: ghost and gluon metric (longitudinal) = rho_g(eps) (rho_L(eps)) x light-quark-loop metric (longitudinal), exact rational series in eps (<= 1e-13);
- the labels (review labels and reasons verbatim, sha256 pinned; package label numbers equal each graph's fields);
- the precision (max U/M <= 1e-4 over all 60 entries of every graph) and the review agreement summary;
- no (stable_id, cell) shared with `benchmarks/gg-wp6-pentagons-batchB` or any other `benchmarks/*/results.json` present;
- a privacy scan by sha256 digests, and this README.

It then runs 23 negative controls in memory (perturbed value, flipped longitudinal sign, swapped ghost/gluon rho, tampered manifest, bad chart transport, duplicate stable_id, withheld row, inflated U, tampered labels, broken structural zero, broken exact pole, tampered exact V, cell mismatch, review numbers out of bounds, a (stable_id, cell) overlap, private-text canaries). Each must make exactly its stated checks fail. Exit status 0 means PASS.

## Inputs (pinned by sha256)

- producer tightened record (`milestone/gg-wp6-batchA-7hosts-tightened/1`): file 6ef4b146862fca11edb909096744d218921a4dc5e7482636dde4742d28ec2f5d, canonical content 8fbe08c9d16655605ae097b981b0e3b3fa25c30095d3fe24721936d9383e5a16
- producer base record (`milestone/gg-wp6-batchA-7hosts/1`): file 54c4aa714412c5ca91930b9f337275016eb08db2a4a1ee2af4d9e54954817268, canonical content a92fb4cad7ecb914c0a597d9db75310cc4ed94b53ea8dc2cc829d97eec2d2987
- independent review (`milestone/gg-wp6-batchA-7hosts-independent/1`): file 6e4e17ed8f673f2e5bce5d362337ccfa3c37fe27c5700d1a56a94cb40992358b, canonical content 0741d00c7348078e242a8a0dfe539e3b02751d609fefd69abafa6f87e38df186
- the 7 per-host producer assembly files and the 2 pole audits (sha256 in `inputs`, each pinned by the producer records' own manifests)

The records themselves, their preregistrations, code, run files and logs are not shipped. Only the released per-graph values, the review's rows and the summary statistics are copied.
