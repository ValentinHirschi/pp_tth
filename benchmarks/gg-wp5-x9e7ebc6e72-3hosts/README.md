# gg WP5 X9e7ebc6e72, hosts D0459, D0468, D0496: 9 graphs released with label (archived 500 GeV only)

Two-loop g g -> t tbar H graphs of family X9e7ebc6e72 (one-ggg class): a massless one-loop self-energy (light-quark, ghost or gluon loop) inserted into a one-loop box host. Three hosts, D0459, D0468 and D0496, each with its three bubble partners: **9 graphs, all `release-with-label`, 0 withheld**.

- **8 new graphs** (not public before): D0459 and D0496 (light-quark loop, n_l^1, `gg-two_loop_born-1`); D0349, D0827, D0357, D0841, D0385, D0883 (ghost and gluon loops, n_l^0, `gg-two_loop_born-0`). They were the 8 graphs withheld in 184bb9f. D0459 and D0496 are its 2 withheld WP5 gg n_l^1 graphs, so after this release no WP5 gg n_l^1 graph of that set is withheld.
- **1 precision upgrade, not a new graph**: D0468 (light-quark loop, n_l^1) was released in 184bb9f (`benchmarks/gg-wp5-withheld-10-graphs`) with reduced precision (U/M = 8.4e-5). This package **supersedes** those values with U/M = 9.0e-9. Its `package_role` is `precision_upgrade`, and it does not count as a new graph or a new dashboard move.

Every graph is keyed by **(stable_id, cell)**. `stable_id` is the dashboard graph_id. Display names such as D0468 are not unique across cells. Match by stable id and cell, never by name.

Event: `archived` = sqrt(s) = 500 GeV, m_t = 173.3 GeV. The package covers the **archived only** event: the authors1tev (1 TeV) event was not computed.

## Released graphs

| display name [cell] | stable_id | host | loop | package_role | producer max U/M | review max \|rev-prod\|/M | review max U/M | review entries |
|---|---|---|---|---|---|---|---|---|
| D0459 [gg-two_loop_born-1] | `27701b923d8c374eed939f2666ed4917` | D0459 | light-quark loop | new_graph | 5.1e-08 | 6.9e-14 | 1.5e-11 | 60/60 |
| D0349 [gg-two_loop_born-0] | `7784963c3ac08410c74a2f4ad6696401` | D0459 | ghost loop | new_graph | 8.6e-08 | 1.5e-13 | 3.0e-11 | 60/60 |
| D0827 [gg-two_loop_born-0] | `8bb950a1ee950dde5ad4e5f1ffd5082f` | D0459 | gluon loop | new_graph | 5.4e-08 | 7.9e-14 | 1.7e-11 | 60/60 |
| D0468 [gg-two_loop_born-1] | `2249c739942f42c0b2153f77e36b6a59` | D0468 | light-quark loop | precision_upgrade | 9.0e-09 | 2.3e-13 | 2.4e-11 | 60/60 |
| D0357 [gg-two_loop_born-0] | `687b403d2acf3eaaaa5a8b3b68492e03` | D0468 | ghost loop | new_graph | 1.6e-08 | 5.6e-13 | 5.5e-11 | 60/60 |
| D0841 [gg-two_loop_born-0] | `1824cc50f9200710dd0f3368164d1cd1` | D0468 | gluon loop | new_graph | 9.4e-09 | 2.6e-13 | 2.7e-11 | 60/60 |
| D0496 [gg-two_loop_born-1] | `ed126a8880eef24a6a41ab2afc4974db` | D0496 | light-quark loop | new_graph | 3.8e-09 | 2.2e-13 | 2.3e-11 | 60/60 |
| D0385 [gg-two_loop_born-0] | `19a040876f7f40d8d0f69f7982ed456d` | D0496 | ghost loop | new_graph | 6.9e-09 | 5.7e-13 | 5.7e-11 | 60/60 |
| D0883 [gg-two_loop_born-0] | `253e9732ae57e35e3b03e64e2c4f4e03` | D0496 | gluon loop | new_graph | 3.9e-09 | 2.5e-13 | 2.6e-11 | 60/60 |

New graphs by cell: **+2 `gg-two_loop_born-1`** (D0459, D0496) and **+6 `gg-two_loop_born-0`** (D0349, D0827, D0357, D0841, D0385, D0883). D0468 is already complete and stays complete. Nothing in `dashboard/` is changed by this package.

## Values (`results.json`)

`results.json` is self-contained. For each graph, `charts` holds the producer's central values and uncertainties, numbers unchanged:

- 4 charts: `archived|mu2=1|exp`, `archived|mu2=1|raw`, `archived|mu=mt|exp`, `archived|mu=mt|raw`;
- 3 parts: `graph`, `metric`, `longitudinal`;
- `value`: eps^-4..eps^0 coefficients as [Re, Im];
- `u_abs`: the shipped conservative uncertainty U per order, which is delta1 (3 sigma linear propagation of route 1) + |R1 - R2| (two master routes);
- `U_abs` = max u_abs over the orders, `U_over_M` = U_abs / M, and per graph `M` (max |graph coefficient| over the mu2=1 charts) and `max_U_over_M`.

Charts: exp = exp(2 gamma_E eps) x raw; mu=mt = (m_t^2)^(2 eps) x the mu2=1 chart, with m_t = 173.3. The integral and assembly conventions are given verbatim in `conventions`.

Method (producer): exact one-loop IBP reduction (Laporta over finite fields, rational reconstruction in eps, verified on an extra prime) onto 9 unit-power masters in D = 6 - 2 eps; route-1 masters by sector decomposition with contour deformation (central values), and an independent route 2 for the uncertainty. The graph part is the bubble factor times r_X(eps) times the host integral. For the light-quark loop r = (1, 1); for the ghost and gluon loops r = (C_A/T_F) (c_g/c, c_L/c), applied to the metric and longitudinal parts.

## Independent review and labels

A fresh, independent pure-Rust review used no producer code, binaries or outputs, only the repository exports and the archived event. Verdict: **PASS-WITH-FINDINGS**, with release table: release 0, release-with-label 9, withhold 0. Summary (all in `results.json` `summary`):

- **540/540** target entries (9 graphs x 4 charts x 3 parts x 5 orders) agree with the producer to max |rev - prod|/M = 5.7e-13. The largest d/3 sigma is 0.09, the review U/M is at most 5.7e-11, and producer U is never understated.
- **180/180** entries of the D0487-host regression anchor (D0487, D0377, D0869; not released here) agree to 1.63e-13 M. The anchor also agrees 180/180 with the public `benchmarks/gg-wp5-third-order-9hosts`.
- D0468 against the values released in 184bb9f: **60/60** within 3 sqrt(U_rev^2 + u_pub^2), worst d/3 sigma 0.0044 (the label quotes 0.004).
- Exact reduction comparison on all 4 hosts: 0 mismatches.
- Independent D-dimensional numerator evaluator: one constant ratio 0.5 over 4 hosts x 2 parts x D = 14, 16, deviation at most 1.2e-12.
- All review negative controls fail loudly: longitudinal sign, dressed exponent, p1 <-> p2 swap, box x (1 + 1e-4), ghost/gluon r_X swap, reduction residue.

Every graph carries the review's binding labels **verbatim** (field `labels`; `review_reasons` holds its reasons):

> event: archived only (sqrt(s) = 500 GeV, m_t = 173.3 GeV); the authors1tev (1 TeV) event was not computed

> structural zeros: eps^-4 (all parts) and longitudinal eps^-3 vanish (review |long eps^-3|/M <= 2e-15); treat as exact zeros

> uncertainty: shipped U = producer per-order u_abs (max U/M = ...), conservative: independent pure-Rust review agrees to max |rev-prod|/M = ... (review max U/M = ...)

with the numbers of each graph. D0468 also carries:

> precision upgrade, not a new graph: supersedes the reduced-precision public values released in 184bb9f (public max U/M = 8.4e-05 -> 9e-09); agreement with the released values 60/60 within 3 sqrt(U_rev^2 + u_pub^2), worst d/3sigma = 0.004

The review also lists producer deviations (the two-route gate for one bubble master at the 1e-14 rounding floor, partial code sharing of route 2 for triangles and boxes, a post-hoc route-2 box rerun, and the 1 TeV stretch not run). It closes each one by its own independent masters and comparisons, and they need no label. They change no central value.

## Verify

```
python3 -B verify.py
```

Standard library only, no network; it writes nothing. Checks:

- the manifest, the pinned input records, and the exact inventory (9 keys, unique (stable_id, cell) and stable ids, 8 new_graph + 1 precision_upgrade, all release-with-label, 0 withheld);
- the central values (per-graph sha256 pinned to the producer record) and the structure;
- graph = metric + longitudinal, and the structural zeros (eps^-4 and longitudinal eps^-3 <= 1e-13 M);
- exact raw <-> exp and mu2=1 <-> mu=mt chart transport for all 9 graphs (<= 1e-13 M);
- the exact partner relations: on each host, ghost and gluon metric (longitudinal) = rho_g(eps) (rho_L(eps)) x light-quark-loop metric (longitudinal), with rho_X = (C_A/T_F) c_X/c, as exact rational series in eps (<= 1e-13);
- the verbatim labels and the precision summary (max U/M <= 8.6e-8, review agreement <= 5.7e-13);
- the review summary and, when `benchmarks/gg-wp5-withheld-10-graphs` is present (pinned by its MANIFEST), the D0468 cross-check against its released values: 60/60 within the combined 3 sigma, using its mu=mt allowance;
- a privacy scan by sha256 digests;
- this README.

It then runs 21 negative controls in memory, for example a perturbed value, a flipped longitudinal sign, swapped ghost/gluon rho, a tampered manifest, bad chart transport, a duplicate stable_id, a withheld row, D0468 relabelled as new, inflated U, shifted public D0468 values and private-text canaries. Each control must make exactly its stated checks fail. Exit status 0 means PASS.

## Inputs (pinned by sha256)

- producer record (`wp5-x9e7ebc6e72-3hosts-1loop-ibp/1`): file 0e7924319e51f7ea2ae2bf0995867279a3c1e4a647875dc5664d42aab8156ba3, canonical content aea5712b5e78ddb67a5095ecc15aa8f5ad97d828847140ec8a5b4ed66eb65962
- independent review (`wp5-x9e7ebc6e72-3hosts-independent/1`): file 366b35fcf59076396b4eedb2a0a58f7d55262defffe3d89e601d28452af5fff3, canonical content efacf69562b02dc38e815252377b882dac2eac4d19edccf7f04d8bfa6e802e07
- superseded package: 184bb9f, `benchmarks/gg-wp5-withheld-10-graphs`, MANIFEST sha256 571727a7530ce84d01d01dbddb9d0c3abffe87cc8e4be43a0e596e1003447b4c

The records themselves, their preregistrations, code, run files and logs are not shipped. Only the released per-graph values, the review's rows and the summary statistics are copied.
