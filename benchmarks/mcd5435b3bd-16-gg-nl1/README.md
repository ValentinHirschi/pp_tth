# Mcd5435b3bd gg n_l^1: 16 graphs released with label (`gg-two_loop_born-1`)

GAUGE-DEPENDENT single-graph values. Each of the 16 entries is the bare Born interference of one Feynman-gauge
two-loop graph. It is not gauge invariant and not a physical observable on its own.

This package releases the 16 gg n_l^1 graphs of the two-loop integral family **Mcd5435b3bd**
(dashboard family `light-triangle-one-beam-top-line`, cell `gg-two_loop_born-1`). It gives values at the archived
500 GeV event for orders eps^-4..eps^0 in four conventions, each with a boundary-level linear uncertainty bound.
An independent review approved all 16 as **release with label** (verdict PASS-WITH-FINDINGS; 0 plain release,
0 withheld). This closes the family in this cell (16/16).

Every entry is keyed strictly by **(stable_id, cell)**. Display names are not unique across cells (see
[Display-name clashes](#display-name-clashes)).

## Release labels (all 9 apply to every graph)

These are the review's required labels, verbatim:

1. GAUGE-DEPENDENT: bare Born interference of a single Feynman-gauge two-loop graph (not gauge invariant, not a physical observable on its own); g_s = y_t = 1, summed over the 16 helicities and colours, no averaging
2. SINGLE POINT: archived 500 GeV event only; orders eps^-4..eps^0 (eps^-4 exactly 0); 4 conventions raw/exp x (mu = m_t, mu^2 = 1 GeV^2); value_n = 2 Im S_n / [(16 pi^2)^2 m_t] GeV^-2, m_t = binary64(173.3)
3. UNCERTAINTY MODEL: linear worst case over the 50 E-boundary pySecDec 1-SD estimates propagated through the exact boundary Jacobian (any correlation of boundary deviations within the 1-SD box); not a confidence interval; replaces the per-master uncertainties printed in the values record
4. SINGLE-ROUTE BOUNDARIES: E boundaries from one integrator (pySecDec); the masters review could not obtain the mandatory second route for 02011011, 10101011, 20101110, 00101111 (and the 00011001 normalisation control)
5. DEGRADED 02011011: E boundary at epsrel 1e-7; its eps^2 coefficient never enters these values; its eps^1 at P (sector 218) enters every eps^0 value and is validated at P only through the DE transport
6. SECTOR-180 SD: the 00101101 boundary SD may be understated by ~1.0-1.3 (masters review); quote the bound with that SD doubled (column max_rel_primary_00101101_x2) or keep this label
7. PARTIAL-RUN SD: the 00211011 boundary SD comes from a partial pySecDec run
8. EXACT INPUTS: 16 exact numerators from one pipeline (self-verified at a fresh prime; the same binary was independently reviewed on the n_l^0 lane only); IBP tables verified by the producer's reversed-order independent session of the same solver at disjoint primes
9. IDENTITY: key strictly by (graph_id, cell gg-two_loop_born-1); five display names (D0976, D0977, D0978, D0979, D0985) also name different graphs of the n_l^0 cell

## What is shipped

| file | content |
|---|---|
| `results.json` | verifier record: per (stable_id, cell) values in 4 conventions x eps^-4..eps^0, primary bound per order, max relative bound per convention, sensitivity columns, the 9 labels, clashes, dashboard moves, every check and negative control |
| `identity.json` | the 16 (stable_id, cell) keys, chart, line count, dashboard snapshot status, the 5 display-name clashes |
| `catalogue_entries.json` | source rows and the 16 status moves for the next dashboard recount |
| `fixtures/values.json` | central values (40 significant digits) and second components (-2 Re S_n), 4 conventions x eps^-4..eps^0; producer per-order primary bounds |
| `fixtures/graphs/<stable_id>.json.gz` | exact master coefficients R_r(eps) as rational functions in eps (numerator and denominator in top-mass units) with their exact Laurent coefficients; the boundary Jacobian J_n(source, j) = dS_n/dB_source[j] (raw, mu = m_t) for eps^-3..eps^0 |
| `fixtures/masters-bank.json.gz` | the 50 master integrals per crossing chart at the event (40 digits; raw, m_t^2 = mu^2 = 1) |
| `fixtures/boundary-sd.json` | the 1-SD estimates of the 50 E-boundary values per eps order (49 sources: two words share one integration), with their caveat flags |
| `fixtures/release-table.json` | the review's decision, columns, notes and labels per (stable_id, cell) |
| `fixtures/provenance.json` | sha256 pins of every input record (none of them is shipped), constants, conventions, content hashes of the fixtures |
| `verify.py` | standard-library verifier |
| `MANIFEST.sha256` | sha256 of every file except itself and `results.json` |

Raw internal records, preregistrations, reduction tables and their verification outputs are **not** shipped. They are
pinned by sha256 in `fixtures/provenance.json`.

## Conventions

value_n = 2 Im S_n / [(16 pi^2)^2 m_t] GeV^-2, with S_n = sum_r sum_o (R_r[o] / m_t) g_r[n-o], R_r the exact master
coefficient and g_r the master value (raw normalisation d^Dk/(i pi^(D/2)) per loop, m_t^2 = mu^2 = 1, D = 4 - 2 eps).
m_t = binary64(173.3). g_s = y_t = 1, summed over the 16 helicities and colours, no averaging.

- `raw|mu=m_t`: as above.
- `exp|mu=m_t`: x exp(2 gamma_E eps).
- `raw|mu^2=1GeV^2`: x exp(eps L), L = 2 ln(1/m_t^2).
- `exp|mu^2=1GeV^2`: x exp((2 gamma_E + L) eps).

eps^-4 is exactly 0 for all 16 graphs: coefficient poles reach eps^-1 at most and the masters start at eps^-3 or eps^-2.

## Uncertainty model

The primary bound per order is the exact worst case of a linear 1-SD box over the 50 E-boundary values:

bound_n = 2/[(16 pi^2)^2 m_t] x sum_(source, j) |J_n(source, j)| SD(source, j).

S_n is linear in the boundary coefficients, so this is the supremum of |Delta S_n| for any deviations within the
1-SD box, whether independent, correlated or adversarial. Because |Im z| <= |z|, it also bounds the change of the
released value. The other conventions use the exact exp(c eps) series product applied to J before the modulus.
This is not a confidence interval, and it replaces the per-master uncertainties printed in the producer's values
record.

- Max relative bound (raw, mu = m_t, eps^-3..eps^0): **D1005 / D1007 7.569e-6**, **D1004 / D1006 8.321e-6**.
- Max over 16 graphs x 4 conventions: **2.205e-5** (D0977 / D0979, raw mu^2 = 1 GeV^2 at eps^-2, where the value is suppressed by cancellation).
- **Sector-180 column** (00101101 SD x2, the bound to quote under label 6): worst 2.2654e-05 (<= 2.27e-5).
- Partial-run 00211011 SD sensitivity: x3 worst 2.2148e-05; x10 worst 2.2478e-05. All 50 SDs x3: worst 6.6161e-05.
- Degraded 02011011: its eps^2 coefficient enters no value, and its eps^1 coefficient enters every eps^0 value
  (0.7-1.3% of the eps^0 bound in raw, mu = m_t). The whole 02011011 boundary carries 68-76% of the bound on the eight 7-line graphs
  (max over conventions and orders) and about 30% on the 8-line graphs. That peak share comes from its eps^-1
  coefficient at the eps^-2 value (`results.json`, check `degraded_02011011`).

## Values and bounds

eps^0 value and primary bound in `raw|mu=m_t`; max relative bounds over eps^-3..eps^0. Full tables are in
`results.json` and `fixtures/values.json`.

| name | stable_id | chart | lines | eps^0 value [GeV^-2] | eps^0 bound | max rel (raw, mu = m_t) | max rel (4 conv.) | 00101101 SD x2 | 00211011 SD x10 |
|---|---|---|---|---|---|---|---|---|---|
| D1004 | `318bd75dbc89db302dbfb07959740e95` | fam_id | 8 | -8.472162306e-08 | 7.050e-13 | 8.321e-06 | 8.321e-06 | 8.622e-06 | 1.327e-05 |
| D1006 | `77b65c83b5baf460162135639bba8675` | fam_id | 8 | -2.420617802e-08 | 2.014e-13 | 8.321e-06 | 8.321e-06 | 8.622e-06 | 1.327e-05 |
| D1013 | `ac9a11d848f1f9da9995319740a6800f` | fam_id | 7 | +2.510657645e-08 | 1.014e-14 | 4.040e-07 | 4.040e-07 | 4.040e-07 | 6.849e-07 |
| D1019 | `6a4bd809e58e260a7b84c8e3914a79ef` | fam_id | 7 | +8.787301758e-08 | 3.550e-14 | 4.040e-07 | 4.040e-07 | 4.040e-07 | 6.849e-07 |
| D0976 | `36f53c40d97a2efefc37e99a24ad1c3f` | fam_beam | 8 | -4.714131850e-07 | 6.273e-13 | 1.442e-06 | 2.058e-06 | 2.114e-06 | 2.128e-06 |
| D0978 | `db0c17c4ef5c0ba646e555c6b752af17` | fam_beam | 8 | -1.346894814e-07 | 1.792e-13 | 1.442e-06 | 2.058e-06 | 2.114e-06 | 2.128e-06 |
| D0985 | `bddf29735dbf3150a3380757376211c1` | fam_beam | 7 | +2.413623944e-08 | 1.005e-14 | 4.164e-07 | 4.164e-07 | 4.164e-07 | 7.028e-07 |
| D0991 | `7f6f0aeebd0288b8d83dbee5820d3339` | fam_beam | 7 | +8.447683803e-08 | 3.518e-14 | 4.164e-07 | 4.164e-07 | 4.164e-07 | 7.028e-07 |
| D1005 | `e19300909b75781ab2cf6b52d55b3227` | fam_heavy | 8 | -9.314157235e-08 | 7.050e-13 | 7.569e-06 | 7.569e-06 | 7.853e-06 | 1.220e-05 |
| D1007 | `13dbe30252ce2a0a2cfbe05676cb3e87` | fam_heavy | 8 | -2.661187781e-08 | 2.014e-13 | 7.569e-06 | 7.569e-06 | 7.853e-06 | 1.220e-05 |
| D1027 | `257d3b2362c773767f06bddd4d0e2c7f` | fam_heavy | 7 | +8.129333641e-08 | 5.521e-14 | 6.792e-07 | 6.792e-07 | 6.792e-07 | 1.018e-06 |
| D1030 | `4b75da0645726ea63277af7fc74e7e5f` | fam_heavy | 7 | +2.322666754e-08 | 1.577e-14 | 6.792e-07 | 6.792e-07 | 6.792e-07 | 1.018e-06 |
| D0977 | `4cfd14b4e72af038269ec2bf8052cda1` | fam_beam_heavy | 8 | -3.363627235e-07 | 6.216e-13 | 1.848e-06 | 2.205e-05 | 2.265e-05 | 2.248e-05 |
| D0979 | `5fa0d175bc774860e266c08654a49c19` | fam_beam_heavy | 8 | -9.610363529e-08 | 1.776e-13 | 1.848e-06 | 2.205e-05 | 2.265e-05 | 2.248e-05 |
| D0999 | `7402a8c2f66706b45301493b4cad46a1` | fam_beam_heavy | 7 | +8.405445831e-08 | 5.640e-14 | 6.710e-07 | 6.710e-07 | 6.710e-07 | 9.952e-07 |
| D1002 | `03ca99604fe3097c314ce6df597a8719` | fam_beam_heavy | 7 | +2.401555952e-08 | 1.612e-14 | 6.710e-07 | 6.710e-07 | 6.710e-07 | 9.952e-07 |

All 16 are in cell `gg-two_loop_born-1`.

## Display-name clashes

Five display names also name **different** graphs in `gg-two_loop_born-0`. Always use (stable_id, cell).

| name | stable_id in gg-two_loop_born-1 (this package) | stable_id in gg-two_loop_born-0 (other graph) |
|---|---|---|
| D0976 | `36f53c40d97a2efefc37e99a24ad1c3f` | `174a745c69b83c232b02391c0b395036` (scaleless) |
| D0977 | `4cfd14b4e72af038269ec2bf8052cda1` | `cebde88cf1fc39dfac0325e36094fd52` (scaleless) |
| D0978 | `db0c17c4ef5c0ba646e555c6b752af17` | `190c9d54c38cf6213fc02816bdb2bc04` (scaleless) |
| D0979 | `5fa0d175bc774860e266c08654a49c19` | `3ab41948d5472a930eed6ced6b581086` (scaleless) |
| D0985 | `bddf29735dbf3150a3380757376211c1` | `e086d30d9d7cff5f20600c5e75b0a0aa` (scaleless) |

## Verifier

```
python3 -B verify.py            # all checks + negative controls, results.json must regenerate byte-identically
python3 -B verify.py --write    # rewrite results.json
```

`verify.py` uses only the Python standard library. It:

- rebuilds every central value exactly, in rational arithmetic, from the shipped coefficients and master bank, in all 4 conventions;
- checks that each Laurent expansion follows exactly from the shipped rational functions, that eps^-4 is 0, and that the raw/exp and mu relations hold between the shipped values;
- rebuilds the boundary-level bound per graph, convention and order, the headline figures, and every review column: the 00101101 x2, 00211011 x3/x10 and all-SD x3 sensitivities, the boundary shares and the SD-inflation margins;
- checks the labels, release table, identity and clashes, manifest, catalogue entries and privacy. The privacy check matches sha256 digests only.

Each negative control alters one fixture and must make its check fail.

## Dashboard (for the steward; not applied here)

16 moves in `gg-two_loop_born-1`: `not_started -> complete (release with label)` (see `catalogue_entries.json`).
Mcd5435b3bd in this cell: 16/16.
