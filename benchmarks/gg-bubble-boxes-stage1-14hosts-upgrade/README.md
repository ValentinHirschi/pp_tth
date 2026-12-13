# Bubble-insertion massive boxes, stage1: 14-host precision upgrade (42 already-public graphs)

The 14 light-quark-loop massive-box hosts of `benchmarks/bubble-insertions-massive-boxes-stage1/`
(including the quartic four-gluon hosts D0843 and D0844), each with its ghost-loop and gluon-loop
partner, are re-evaluated with exact 224-bit native numerators, verified against an independent trace
route, and integrated with two-route AMFlow masters. All 42 graphs were already public:
**+0 new graphs**, and public two-loop coverage stays **2,251 / 4,482**. D0937 and D0939 remain open
and are never imputed.

Claude Opus 5.5 produced the data (v3 deliverable) and served as release steward. GPT 6.3 Astra
performed the independent 256-bit physics review and the final v3 acceptance review (verdict
**PASS-WITH-FINDINGS**, release authorized for all 42 replacements together with the labels and
disclosures below).

With this release all three science orders of the partial 441-graph gg n_l^1 impact, eps^-2, eps^-1
and eps^0, carry conservative review linear allowances below **0.43x gate_B** at both scales.

## Release label (verbatim from the independent review)

> Bare Feynman-gauge interference at fixed binary64 event kinematics. Empirical absolute allowances cover observed numerical and numerator sensitivity, excluding common input and model errors. Orders -3 and -2 are consistent with zero. Order +1 is separately reviewed. No channel total or cancellation is claimed.

## Separate label

> eps^1 is labelled separately as beyond the eps^-2..eps^0 science orders. Internal order -4 is preserved in `internal_structural_order_m4` for reproducible chart transport (omitting order -4 gives published-order transport discrepancy up to 2.0664e-23; including order -4 gives 7.1575e-28).

Every order +1 entry in `results.json` carries `"label": "eps^1: beyond the eps^-2..eps^0 science orders, quoted separately"`.
Order -4 is not a published order. It is serialized in the separate block `internal_structural_order_m4`
so that the chart transport identity can be reproduced from this package alone.

## Supersession

> Replaces ONLY the 42 already-public stage1 (stable_id, cell) pairs (+0 new graphs; total public two-loop coverage remains 2,251 / 4,482). D0431 and D0432 retain their prior upgrade (2f22027a). D071, D072, D166, and D167 are unchanged. D0937 and D0939 remain open and never imputed.

Match graphs strictly on the composite key (stable_id, cell), never on display name. Do not average
versions: for the 42 pairs below this package replaces every value and uncertainty of
`benchmarks/bubble-insertions-massive-boxes-stage1/results.json`.

## Disclosures

**Pull cap.**

> Historical 0.124 sigma pull cap: 2 / 7,776 crossings, both at D1075 authors1tev raw_mu2=1 metric order +1 (c_BA and full); exact unrounded maximum 0.12411604 sigma (quadrature) and 0.12411607 sigma (max-denominator). The independent review accepts the 0.15 sigma empirical consistency threshold: 0 / 7,776 above 0.15 sigma and 0 / 7,776 above 1 sigma. No probability coverage is inferred.

The pull of each order -1, 0, +1 entry is |new - old| / sqrt(old_delta^2 + u_abs_35d^2) (quadrature) or
|new - old| / max(old_delta, u_abs_35d) (max-denominator), as complex moduli in unrounded Decimal
arithmetic against the previous public values. The two crossings come from the same single-colour
contribution beyond the science orders. The threshold change from 0.124 to 0.15 is retrospective and
disclosed as such.

**Independent-review bound.**

> The empirical independent-review sensitivity bound sets 8,350 / 12,960 combined release allowances (u_basis 'independent-review floor (256-bit independent review precision bound)'). The release envelope u_abs_35d is the combined maximum of the producer envelope, the independent-review bound and the post-serialization physical-zero floor.

**Other findings of the acceptance review.** The transport identity needs internal order -4 (see the
separate label). The prior independent impact used different rounding and bounds, so its ratios differ
from the ones below by relative amounts up to 1.3e-4; `impact_441.json` keeps the exact comparison
(`comparison_with_independent_review_impact`).

## Values and uncertainties

`results.json` has `graphs["<name> [<cell>]"].values[event][chart][component][part][order]` for the events
`archived500` and `authors1tev`, charts `raw_mu2=1`, `exp_mu2=1`, `raw_mu=mt`, `exp_mu=mt`, components
`c_AB`, `c_BA`, `c_d`, `full`, parts `metric`, `long`, `total` and orders -3..+1: 12,960 entries. An empty
component (`{}`) is an exact colour zero (480 empty channels). Each entry holds:

* `value_30d`: [Re, Im] as pure-Decimal 30-significant-digit strings (`f'{x:.29e}'`, no binary64 on
  the path); `full` is the exact Decimal sum of the component strings. `value` is a binary64 copy for
  convenience only.
* `u_abs_35d`: the release allowance (absolute bound on the complex modulus, 35 digits, rounded up).
* `u_abs_producer_35d`: the producer envelope; `u_abs_fixed_input`, `trace_shift_abs`: its ingredients.
* `u_abs`: binary64 rounded outward, with both Decimal(u_abs) and Decimal(repr(u_abs)) >= u_abs_35d.
* `u_basis`, `structural_zero`, and at order +1 the separate `label`.

At orders -3 and -2 (5,184 entries) both `u_abs_35d` and `u_abs_producer_35d` satisfy the exact
zero-tolerance test Decimal(u)^2 >= Re^2 + Im^2 on the serialized strings, so these orders are consistent
with zero. Use high-precision `value_30d`, not the binary64 copies, under cancellation.

`allowance_formula` and `formatting_rule` in `results.json` state the construction. The binary64
`value`, `u_abs`, every Decimal string, `structural_zero`, the eps^1 labels and the order -4 block are
byte-identical to the producer v3 file (SHA-256 `4b5fcb8ff94726af2c7b662cbe41d5ba4dd9937151cd059c14a85bad0297a2ac`,
content SHA-256 `9bc9ce51a418c09b0308bb6beb5dd600c2887877204c7fae919180241c863996`). Only string
metadata naming internal file aliases was rewritten; `sanitization` lists each rewrite with the SHA-256 of
the original string, and undoing them reproduces the producer graph block exactly.

## Serialized identities (from the published strings)

| identity | maximum normalized discrepancy | gate |
|---|---:|---:|
| total = metric + long | 2.020e-29 | 1e-26 |
| colour: full = c_AB + c_BA + c_d | 4.468e-30 | 1e-28 |
| partner Ward: (8 - 8 eps) ghost/gluon = numerator polynomial x host | 1.419e-29 | 1e-26 |
| extended chart transport, orders -4..+1 | 7.158e-28 | 1e-26 |
| published-order transport, orders -3..+1 (disclosed, not a gate) | 2.066e-23 | n/a |

The normalization is the maximum complex discrepancy divided by the largest modulus on either side.

## Partial 441-graph impact

Start: public 30278e50, `benchmarks/gg-wp5-top6-next7-13hosts-remediation/impact_441.json`, section
`after`. The 14 host rows (cell gg-two_loop_born-1, full colour, total part, `archived500`) are replaced
once each, matched on (stable_id, cell), in 100-digit Decimal arithmetic. `impact_441.json` holds the
before-state, the 84 replacement rows, and the after-state. gate_B = 1.10081550923044e-13 GeV^-2.

| x gate_B | eps^-2 u_lin before | after | eps^-1 u_lin before | after | eps^0 u_lin before | after |
|---|---:|---:|---:|---:|---:|---:|
| exp&#124;mu2=1, fixed-input linear | 6.0925e-5 | 6.0925e-5 | 0.092580 | 7.8173e-5 | 1.6182 | 0.427695 |
| exp&#124;mu2=1, review linear (release) | 6.0967e-5 | **6.0967e-5** | 0.092581 | **7.8688e-5** | 1.6182 | **0.427699** |
| exp&#124;mu=m_t, fixed-input linear | 1.1830e-6 | 1.1830e-6 | 0.092513 | 1.0845e-5 | 3.5255 | 0.427604 |
| exp&#124;mu=m_t, review linear (release) | 1.1945e-6 | **1.1947e-6** | 0.092513 | **1.0892e-5** | 3.5255 | **0.427604** |

All six review linear ratios are below 0.43x gate_B. The eps^-2 blind Catani residual is
**1.177e-5x** (mu2=1) and **3.429e-6x** gate_B (mu=m_t); quadrature allowances at eps^-2 are 1.148e-5x
and 2.026e-7x.

**D0937 and D0939 are never imputed.** At eps^-1 the residual (blind sum minus Catani) equals
-(D0937+D0939): `signed_residual_minus_D0937_D0939` = -1.18626e-07 GeV^-2 (about -1.08e6x gate_B) is the
signed residual and `inferred_missing_pair_D0937_plus_D0939` = +1.18626e-07 GeV^-2 is the inferred pair
+(D0937+D0939), reported separately. No eps^-1 or eps^0 cancellation is claimed.

**D0955 booking.** The eps^0 linear allowance is dominated (99.95% at mu2=1, 99.96% at mu=m_t) by the
finite-order stability diagnostic of the 31 new top-current graphs, taken from
`benchmarks/gg-factorized-top-current/summary.json` (SHA-256 `43b566c08dbd28b3b5f2672145a6d8336195a9ddb9abc38f9d8f126d6fbef654`).
It is a property of the 31-graph subtotal, booked once on the D0955 row of the per-graph table, and is
never attributed to the graph D0955 alone.

## Hosts and graphs (42 graphs, matched on stable_id and cell)

| host | light-quark graph [cell] | ghost partner [cell] | gluon partner [cell] | nonzero colour components |
|---|---|---|---|---|
| D0843 (quartic) | D0843 [gg-two_loop_born-1] `5220bb4dc9d405dbcabd3ffee5e39076` | D0394 [gg-two_loop_born-0] `5c6c8495f32353c34581c7a463798dd2` | D0943 [gg-two_loop_born-0] `474651553e0512157178075437977864` | c_AB, c_BA, c_d |
| D0844 (quartic) | D0844 [gg-two_loop_born-1] `b5357d9fdd467a1fe55532b34874b5c2` | D0393 [gg-two_loop_born-0] `64869e94eb7bee81e44be4df62a33684` | D0942 [gg-two_loop_born-0] `d9e074688f5c7e919a57dc1f512416d8` | c_AB, c_BA, c_d |
| D1040 | D1040 [gg-two_loop_born-1] `77376f1eef7d15ff3208cf1c4ee10710` | D0439 [gg-two_loop_born-0] `4584849822480591c829e08c3b3adeca` | D1585 [gg-two_loop_born-0] `0a2cd8953dac9ff1a422e7ada57f789e` | c_BA |
| D1043 | D1043 [gg-two_loop_born-1] `ff87ccacf709eb1375cba12c2caa73c0` | D0442 [gg-two_loop_born-0] `6bacbd9574b88525e2f46954655d642a` | D1588 [gg-two_loop_born-0] `36bc1d2c4fdaae0554a1a191e6c9710e` | c_BA |
| D1050 | D1050 [gg-two_loop_born-1] `dfbe8bbfce7965f9c803f533adb0dbfa` | D0449 [gg-two_loop_born-0] `bdf3da4f58c621abf4177822e2622404` | D1595 [gg-two_loop_born-0] `24dd898f0cf1538b69b7f60127cc9788` | c_AB |
| D1052 | D1052 [gg-two_loop_born-1] `9b46e7337e3eb4352ee13508ee3426a6` | D0451 [gg-two_loop_born-0] `e6eeee204926bf2733d510de3137c678` | D1597 [gg-two_loop_born-0] `26bfe90e0dc68d073f7d50b6df062f1c` | c_AB |
| D1058 | D1058 [gg-two_loop_born-1] `1f758ec79ea7c9d529a0de4441fb4fb2` | D0457 [gg-two_loop_born-0] `6693f7e0e68cdb8f776f1221899de564` | D1603 [gg-two_loop_born-0] `36348ea91257506f4c25aa4861715398` | c_AB, c_d |
| D1061 | D1061 [gg-two_loop_born-1] `e169a5a1efe92749f858e9cdfa598ce6` | D0460 [gg-two_loop_born-0] `30d6b8603bf98ec308a2c74151153a50` | D1606 [gg-two_loop_born-0] `d8e46468ff192923845c901c0995bd24` | c_BA, c_d |
| D1062 | D1062 [gg-two_loop_born-1] `1b94e5f0982a1a99362acf9f07269076` | D0461 [gg-two_loop_born-0] `f0d9e7e4e38c4f539a74c5e100a69cb0` | D1607 [gg-two_loop_born-0] `daa2992990b1b5b35b5c29a06e80c244` | c_AB |
| D1068 | D1068 [gg-two_loop_born-1] `165c3c20f32837e1cd5b01037eacec1e` | D0467 [gg-two_loop_born-0] `68de96cc45e4caabb79300e6f0ad9368` | D1613 [gg-two_loop_born-0] `e621bb451f150f0b6375605e0898d71c` | c_AB |
| D1075 | D1075 [gg-two_loop_born-1] `d520d55e9a7c4b7b6899eb047553ac58` | D0474 [gg-two_loop_born-0] `dfb138a59680af45cb6ff5c0a25c268a` | D1620 [gg-two_loop_born-0] `912c02f387550925be39e7c108c6ae3e` | c_BA |
| D1081 | D1081 [gg-two_loop_born-1] `69acb74adac60a257e4ca1dbb28dee66` | D0480 [gg-two_loop_born-0] `4b184815c40bbd9766ffe21778c68f70` | D1626 [gg-two_loop_born-0] `258af5cd31861677dd8985f793d2f534` | c_BA |
| D1088 | D1088 [gg-two_loop_born-1] `362c753e11fe51c90de95edc52d88336` | D0487 [gg-two_loop_born-0] `60621b4d4c6f24835b3349e574edb968` | D1633 [gg-two_loop_born-0] `ca9c72379770396370f544fd045caccc` | c_AB, c_d |
| D1093 | D1093 [gg-two_loop_born-1] `7eb34dee584bed05079a57f34ed58e96` | D0492 [gg-two_loop_born-0] `83faae8a2b0f61bf6f51b18e19abea78` | D1638 [gg-two_loop_born-0] `ee662b0dc9d1da1f6212adc8e132ac2c` | c_BA, c_d |

The ghost and gluon partners carry the colour pattern of their host.

## Verification

Run `python3 -B verify.py` with Python 3.8+ (standard library only).

* **Standalone** (only this directory, for example an extracted tarball): MANIFEST.sha256, privacy,
  verbatim labels, the 42 accepted keys (+0 new, 42/42 wrong-cell rejections, 0 colour-zero mismatches),
  all 12,960 entries (0/5,184 exact squared-magnitude failures on both `u_abs_35d` and
  `u_abs_producer_35d`, 0/12,960 printed or exact binary64 shortfalls, separate eps^1 label), the four
  serialized identities, and the 441-graph after-state rebuilt string for string from its before-state
  and replacement rows. Fourteen in-memory negative controls must be rejected, among them reverting the
  D0844 and D0942 post-serialization floors, binary64 truncation of `value_30d`, an outward-rounding
  violation, a wrong-cell injection, a 1e-20 partner Ward perturbation and a 10x gate_B Catani
  perturbation at each scale.
* **With priors** (automatic when this directory sits in `benchmarks/` next to
  `bubble-insertions-massive-boxes-stage1/`, `gg-wp5-top6-next7-13hosts-remediation/` and
  `gg-factorized-top-current/`, or with `--repo-root`): also all 7,776 unrounded pulls, the 30278e50
  before-state, the 84 old public rows, the D0955 31-graph booking from `summary.json`, the prior keys and
  colour zeros, and the count invariance (+0 new graphs; 2,251 / 4,482 when the dashboard tallies are
  present). A partial or modified prior set fails. `--standalone` forces standalone mode.

## Files

| file | content |
|---|---|
| `results.json` | 42 graphs, 12,960 entries, order -4 block, labels, provenance and sanitization map |
| `impact_441.json` | 441-graph impact: before-state, 84 replacement rows, after-state, six review ratios, D0955 booking |
| `verify.py` | standalone verifier with negative controls |
| `MANIFEST.sha256` | SHA-256 of the four files above |

Models: producer and release steward Claude Opus 5.5; independent 256-bit physics review and v3
acceptance review GPT 6.3 Astra.
