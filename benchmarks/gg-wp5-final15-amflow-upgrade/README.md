# WP5 final-15 box hosts: 224-bit two-route AMFlow upgrade (45 already-public graphs)

The 15 remaining WP5 one-loop box hosts (D0155, D0156, D0157, D0159, D0464, D0468, D0474, D0477, D0487,
D0490, D0494, D0496, D0499, D0502, D0505), each with its light-quark, ghost and gluon bubble, are
re-evaluated from native exact numerator exports and 224-bit two-route AMFlow-style master transport at
both events, `archived500` (archived 500 GeV event) and `authors1tev`. All 45 graphs were already public:
**new_graph_count = 0** and public coverage stays **2,188 / 4,482**. D0937 and D0939 stay open and are
never imputed.

Claude Opus 5.5 produced the reduction, the masters and the assembly. GPT 6.3 Astra reviewed them
independently with a 256-bit recomputed upstream trace (verdict **PASS-WITH-FINDINGS**). Claude Opus 5.5
served as release steward and enforced every review condition below.

**Dispositions: 0 release, 45 release-with-label at both events, 0 withheld.**

## What this package does not claim

The strict fixed-input target U/M <= 2e-15 is **NOT met** and is not claimed. It fails for 1080/1080
supported and 1002/1080 positive-order groups, because of the serialization floor. The producer gate
U/M <= 1e-14 at fixed input passes. With the review envelope the published maximum U/M over orders -3..0
is 3.937e-15 at archived500 and 1.68e-12 at authors1tev.

## Release label (verbatim from the independent review)

> Bare full-colour Feynman-gauge contributions at fixed binary64 event kinematics. Retain central values. Publish original fixed-input u_abs separately. For orders -3 through +1 use max(original u_abs, absolute complex shift to independent trace plus 2e-15 times its magnitude) from the review files. This empirical envelope covers the two implementations. It does not certify common kinematic or model errors. Keep structural allowances and label the positive order separately. Withhold if these conditions cannot be met.

## Two uncertainties per entry

`results.json` keeps the producer central values unchanged and carries, for every graph, event, chart,
part and order:

* `u_abs_fixed_input`: the producer fixed-input bound (max of the 3-sigma route spreads and |R1 - R2|,
  plus the 2e-15 x |value| serialization floor). Provenance only.
* `u_abs` (published, decimal string) and `u_rel` = u_abs / |value|. For orders -3 through +1 this is the
  per-entry review envelope `max(u_abs_fixed_input, review_trace_shift_abs + 2e-15 x |review_trace_value|)`,
  copied verbatim from the 30 review envelope files (their SHA-256 values are in `manifest.json`).
  `review_trace_value` and `review_trace_shift_abs` are shipped with each entry so the envelope can be
  rebuilt. eps^-4 keeps the structural fixed-input allowance. Entries of order +1 carry
  `positive_order`: eps^1 is labelled separately and is not a pole or finite coefficient of the physical
  amplitude.

The envelope covers the difference between the two implementations. It does not certify kinematic or
model errors common to both.

## Upstream trace shift (independent review)

| event | entries | entries above u_abs_fixed_input | graphs affected | max shift / M (orders -3..0) | max shift / M (eps^1) |
|---|---:|---:|---:|---:|---:|
| archived500 | 2700 | **120** | 27 | 1.937e-15 | 1.307e-15 |
| authors1tev | 2700 | **2193** | 45 | **1.678e-12** | 3.536e-13 |

M is the largest |coefficient| over orders -3..max(0, k) in the same chart and part. The authors1tev peak
is on host D0159, longitudinal part: D0545 (host D0159), raw|mu2=1, long part, eps^0 (D0545 is the gluon-loop partner of D0159). The largest
trace shift is about 873x the fixed-input u_abs at authors1tev and about
24x at archived500, which is why the envelope is the published bound.

## Erratum: gg-wp5-8hosts-precision-upgrade is superseded

> The archived500 values and u_abs for all 24 graphs in gg-wp5-8hosts-precision-upgrade are superseded by the final15 release with revised allowances. Do not average the versions. The previous uncertainties measured downstream evaluation with fixed 6912e854 binary64 numerator exports and understated the uncertainty of the physical coefficients. Cancellation amplifies input errors, especially in longitudinal terms. Replaying those inputs explains the dominant shift, with residual differences still exceeding some old allowances. Only identified structural zeros may be treated as zero. Retain the physical third poles, including D0159 and its partners. No authors1tev result was published in that eight-host package.

* All **24** archived500 graphs of `benchmarks/gg-wp5-8hosts-precision-upgrade/` (hosts D0156, D0157,
  D0159, D0464, D0487, D0490, D0494, D0499 and their ghost and gluon partners) are **superseded** by this
  package with the revised allowances. **Do not average the versions.**
* Cause: the 8hosts uncertainties measured downstream evaluation with fixed 6912e854 binary64 numerator
  exports and understated the physical uncertainty. 247 physical historical
  entries exceed one old allowance, up to about 1.74e+05 old allowances. Rounding of the
  6912e854 inputs explains the dominant shift; the D0157 replay still misses by about
  709 old allowances, and this residual is disclosed rather than attributed.
* Third poles: of 288 eps^-3 pulls above 3, only **96** are identified structural zeros
  and may be treated as zero. The other **192** are nonstructural: retain the physical third
  poles, including the D0159 longitudinal part and its partners.
* gg-wp5-8hosts-precision-upgrade published no authors1tev result.
* The archived500 entries of the 21 other graphs, last published in gg-wp5-third-order-9hosts,
  gg-wp5-x9e7ebc6e72-3hosts and gg-wp5-box-batch1-one-ggg, are also upgraded here. Use the newest package
  per entry. At authors1tev, these values replace older WP5 values where those were published.

## Program-wide 6912e854 audit (independent review)

* Do **not** use 6912e854: gg-wp4-top5-precision-upgrade, gg-wp6-14hosts-amflow-upgrade,
  wp3-soft-fivepoint-amflow-upgrade, gg-wp4-rem19-d0431-d0432-precision-upgrade and
  mcd5435b3bd-amflow-precision-upgrade.
* Use 6912e854: gg-wp5-8hosts-precision-upgrade (superseded above).
* Share 6912e854 export provenance in their WP5 box subsets: gg-topside6-wp5-top6-precision-upgrade
  (6 box triplets) and gg-threepoint26-wp5-next7-precision-upgrade (7 box triplets). Spot checks of the old
  exports against an independent numerator reach 2.69e-10 (longitudinal, authors1tev) and
  1.57e-13 (archived500). Both subsets are queued for a separate 224-bit native re-export and
  recontraction. There is no blanket clearance of other binary64 sources.

## Partial 441-graph impact

Start: public af9c6947, `benchmarks/mcd5435b3bd-amflow-precision-upgrade/impact_441.json`, section
`after`. The 15 final15 cell-1 hosts are replaced once each, matched on (stable_id, cell), in 80-digit
decimal arithmetic. D0937 and D0939 are never imputed. The result reproduces the independent review
impact to 4.0e-76 relative. All entries are multiples of gate_B = 1.10081550923044e-13 GeV^-2.

| eps^-2 | u_lin fixed input | u_lin review envelope | Catani residual before | after (15 hosts) | only the 8 8hosts hosts |
|---|---:|---:|---:|---:|---:|
| exp&#124;mu²=1 | 6.0925e-05 | 6.0940e-05 | 7.8458e-04 | **2.3770e-04** | 7.9387e-04 |
| exp&#124;mu=m_t | 1.1830e-06 | 1.1874e-06 | 5.5734e-04 | **2.8143e-05** | 5.7953e-04 |

Replacing only the 8 8hosts hosts slightly worsens both double-pole residuals. Replacing all 15
together improves both.

| eps^-1 and eps^0 | eps^-1 u_lin fixed input | eps^-1 u_lin review envelope | eps^0 u_lin fixed input | eps^0 u_lin review envelope |
|---|---:|---:|---:|---:|
| exp&#124;mu²=1 | **0.092580** | 0.092580 | 1.6182 | 1.6182 |
| exp&#124;mu=m_t | **0.092513** | 0.092513 | 3.5255 | 3.5255 |

Both eps^-1 conservative linear bounds are below 0.1 x gate_B at both scales.

**Sign label (corrected).** At eps^-1 the residual (blind sum minus Catani) equals -(D0937+D0939).
`inferred_missing_pair_D0937_plus_D0939` = **+1.18626e-07** GeV^-2 is the positive inferred missing pair
+(D0937+D0939). `signed_residual_minus_D0937_D0939` = **-1.18626e-07** GeV^-2 is the signed residual
-(D0937+D0939) (exp, mu²=1; mu=m_t agrees to 3e-9 relative). The producer milestone field named
blind_minus_D0937_D0939_eps_m1 held the positive pair; this package corrects the label. The finite hard
function remains partial.

## Other findings (independent review, verbatim)

* Strict published U/M <= 2e-15 fails for 1080/1080 supported and 1002/1080 positive-order groups. Adding the serialization floor explains the small excess. The producer 1e-14 fixed-input gate passes.
* A fresh upstream trace changes 120 archived and 2193 authors1tev entries beyond the proposed fixed-input u_abs. D0159 authors1tev longitudinal reaches 1.678e-12 of chart scale. Withhold the original uncertainty claim at both events. Use the per-entry review envelopes for labelled release.
* 247 physical historical pulls exceed one old allowance. The largest is about 174447. Old inputs explain the dominant shift, yet the D0157 replay still misses by 709 old allowances.
* Of 288 third-pole pulls above three, only 96 are structural zeros. The other 192 are nonstructural. D0159 longitudinal is nonzero.
* The eight replacements alone slightly worsen both double-pole residuals. The fifteen together improve both. The producer field labelled blind_minus_D0937_D0939_eps_m1 contains the positive inferred pair. The signed negative pair is the residual.
* The producer D0487 authors1tev metric binary64 check missed 1e-12 at 1.137e-12. Independent higher-precision tests pass. The two other WP5 upgrade subsets share the old input risk.

Producer disclosures: the D0487 authors1tev metric binary64 export self-check reached 1.137e-12 against a
1e-12 sub-criterion (1 of 60 pieces; the 224-bit remainder is 0 and the independent D = 6, 8 Clifford
check passes). Tooling changed after preregistration (non-fatal self-check asserts, a generalized
Clifford evaluator for the two-ggg hosts) and is disclosed in
[verification_summary.json](verification_summary.json).

## Graphs

Exceeds = number of entries (of 60 per graph and event) whose trace shift exceeds u_abs_fixed_input.

| display name [cell] | stable_id | host | loop | previous archived500 package | exceeds archived500/authors1tev | max shift/M archived500 | max shift/M authors1tev |
|---|---|---|---|---|---:|---:|---:|
| D0155 [gg-two_loop_born-1] | `90a4c752976ac613e37d6e5c14519048` | D0155 | light-quark loop | gg-wp5-third-order-9hosts | 4/8 | 6.177e-16 | 2.435e-15 |
| D0267 [gg-two_loop_born-0] | `7d86471f34c061ad8b604d06d661cfb6` | D0155 | ghost loop | gg-wp5-third-order-9hosts | 4/18 | 6.177e-16 | 7.466e-15 |
| D0549 [gg-two_loop_born-0] | `341b46b312a288cb1b5e87eddd7cfc30` | D0155 | gluon loop | gg-wp5-third-order-9hosts | 4/8 | 6.622e-16 | 2.481e-15 |
| D0156 [gg-two_loop_born-1] | `9e6e434858c95c8337c889f35605e620` | D0156 | light-quark loop | gg-wp5-8hosts-precision-upgrade | 0/56 | 1.452e-15 | 1.182e-13 |
| D0265 [gg-two_loop_born-0] | `e1d9edf7403ead41428295a9f8144ef6` | D0156 | ghost loop | gg-wp5-8hosts-precision-upgrade | 0/56 | 1.452e-15 | 1.232e-13 |
| D0547 [gg-two_loop_born-0] | `7f6502b647e2441de5cefbfde54d31d6` | D0156 | gluon loop | gg-wp5-8hosts-precision-upgrade | 0/56 | 1.433e-15 | 1.125e-13 |
| D0157 [gg-two_loop_born-1] | `e7857598a5341b91ac7522d93bd344f2` | D0157 | light-quark loop | gg-wp5-8hosts-precision-upgrade | 0/56 | 1.128e-15 | 3.049e-14 |
| D0268 [gg-two_loop_born-0] | `e372c061a48b8d5f79d044ec0e744a98` | D0157 | ghost loop | gg-wp5-8hosts-precision-upgrade | 0/56 | 1.128e-15 | 3.251e-14 |
| D0550 [gg-two_loop_born-0] | `5dff63653d4c04953995d24a6d3c24da` | D0157 | gluon loop | gg-wp5-8hosts-precision-upgrade | 0/56 | 1.307e-15 | 3.044e-14 |
| D0159 [gg-two_loop_born-1] | `83887e34207aa68d7196ca7b8bb2b592` | D0159 | light-quark loop | gg-wp5-8hosts-precision-upgrade | 1/60 | 2.089e-16 | 1.555e-12 |
| D0263 [gg-two_loop_born-0] | `53bc0c98d14c98232774ab6886f57c60` | D0159 | ghost loop | gg-wp5-8hosts-precision-upgrade | 1/60 | 2.089e-16 | 1.555e-12 |
| D0545 [gg-two_loop_born-0] | `e305b40fd60990bdc9d5e69680905a26` | D0159 | gluon loop | gg-wp5-8hosts-precision-upgrade | 0/60 | 1.941e-16 | 1.678e-12 |
| D0464 [gg-two_loop_born-1] | `e191a7a934c4b0da78dca4867568a84b` | D0464 | light-quark loop | gg-wp5-8hosts-precision-upgrade | 7/56 | 7.023e-16 | 1.828e-14 |
| D0344 [gg-two_loop_born-0] | `e9448300735b5f5a3440865db506a2ff` | D0464 | ghost loop | gg-wp5-8hosts-precision-upgrade | 6/56 | 7.023e-16 | 1.613e-14 |
| D0821 [gg-two_loop_born-0] | `755315b9d56aaa72f199b80d3bb3d7d3` | D0464 | gluon loop | gg-wp5-8hosts-precision-upgrade | 5/56 | 7.778e-16 | 1.897e-14 |
| D0468 [gg-two_loop_born-1] | `2249c739942f42c0b2153f77e36b6a59` | D0468 | light-quark loop | gg-wp5-x9e7ebc6e72-3hosts | 0/49 | 9.758e-16 | 5.68e-15 |
| D0357 [gg-two_loop_born-0] | `687b403d2acf3eaaaa5a8b3b68492e03` | D0468 | ghost loop | gg-wp5-x9e7ebc6e72-3hosts | 0/46 | 1.093e-15 | 6.663e-15 |
| D0841 [gg-two_loop_born-0] | `1824cc50f9200710dd0f3368164d1cd1` | D0468 | gluon loop | gg-wp5-x9e7ebc6e72-3hosts | 0/46 | 9.606e-16 | 5.678e-15 |
| D0474 [gg-two_loop_born-1] | `c88b346063e9e85c2b07c99de051b699` | D0474 | light-quark loop | gg-wp5-third-order-9hosts | 0/52 | 1.969e-16 | 1.043e-14 |
| D0363 [gg-two_loop_born-0] | `959fb69622b4b75e89e09542b0794c2b` | D0474 | ghost loop | gg-wp5-third-order-9hosts | 0/53 | 1.75e-16 | 1.043e-14 |
| D0850 [gg-two_loop_born-0] | `49de2b7440a0346c596c37686b2f9791` | D0474 | gluon loop | gg-wp5-third-order-9hosts | 1/52 | 1.732e-16 | 1.077e-14 |
| D0477 [gg-two_loop_born-1] | `8d041971662e3188af49e51eb475fa5d` | D0477 | light-quark loop | gg-wp5-box-batch1-one-ggg | 0/39 | 2.533e-16 | 7.048e-15 |
| D0360 [gg-two_loop_born-0] | `94b6f4c8a4c4e00872ac61ea39c0b421` | D0477 | ghost loop | gg-wp5-box-batch1-one-ggg | 0/36 | 2.997e-16 | 6.351e-15 |
| D0847 [gg-two_loop_born-0] | `82ecffc216c0e8c0312873b1c517b4e5` | D0477 | gluon loop | gg-wp5-box-batch1-one-ggg | 0/39 | 2.573e-16 | 7.026e-15 |
| D0487 [gg-two_loop_born-1] | `34e8873f98b19330990c3b3902596fd9` | D0487 | light-quark loop | gg-wp5-8hosts-precision-upgrade | 5/56 | 9.078e-16 | 4.78e-15 |
| D0377 [gg-two_loop_born-0] | `810a4c52e87308e67cc2a0c7727c5a4b` | D0487 | ghost loop | gg-wp5-8hosts-precision-upgrade | 4/55 | 1.387e-15 | 4.243e-15 |
| D0869 [gg-two_loop_born-0] | `c62db446534873e457f38a5d9a6f8401` | D0487 | gluon loop | gg-wp5-8hosts-precision-upgrade | 4/55 | 9.607e-16 | 4.424e-15 |
| D0490 [gg-two_loop_born-1] | `3f562449a7821cc2e08780743e13a113` | D0490 | light-quark loop | gg-wp5-8hosts-precision-upgrade | 6/56 | 5.908e-16 | 7.805e-15 |
| D0380 [gg-two_loop_born-0] | `c1643052a238d970394d016c5b0bf70d` | D0490 | ghost loop | gg-wp5-8hosts-precision-upgrade | 6/56 | 5.908e-16 | 7.805e-15 |
| D0872 [gg-two_loop_born-0] | `8a7b6f1c42c31976d788cfa7ecfafc3b` | D0490 | gluon loop | gg-wp5-8hosts-precision-upgrade | 4/56 | 5.09e-16 | 7.805e-15 |
| D0494 [gg-two_loop_born-1] | `eea3f44139ef6b4e6347d47113d9e327` | D0494 | light-quark loop | gg-wp5-8hosts-precision-upgrade | 6/48 | 1.015e-15 | 8.011e-15 |
| D0374 [gg-two_loop_born-0] | `16ba8e151feebd1a6a2faefe067de62b` | D0494 | ghost loop | gg-wp5-8hosts-precision-upgrade | 5/48 | 9.029e-16 | 7.698e-15 |
| D0866 [gg-two_loop_born-0] | `d57dafb0b74c221228c726732b6f0647` | D0494 | gluon loop | gg-wp5-8hosts-precision-upgrade | 6/48 | 9.966e-16 | 7.882e-15 |
| D0496 [gg-two_loop_born-1] | `ed126a8880eef24a6a41ab2afc4974db` | D0496 | light-quark loop | gg-wp5-x9e7ebc6e72-3hosts | 0/56 | 8.099e-16 | 8.576e-14 |
| D0385 [gg-two_loop_born-0] | `19a040876f7f40d8d0f69f7982ed456d` | D0496 | ghost loop | gg-wp5-x9e7ebc6e72-3hosts | 0/54 | 1.035e-15 | 8.576e-14 |
| D0883 [gg-two_loop_born-0] | `253e9732ae57e35e3b03e64e2c4f4e03` | D0496 | gluon loop | gg-wp5-x9e7ebc6e72-3hosts | 0/55 | 7.81e-16 | 9.142e-14 |
| D0499 [gg-two_loop_born-1] | `b756ebbabf81e476c05a515f362469af` | D0499 | light-quark loop | gg-wp5-8hosts-precision-upgrade | 7/56 | 1.937e-15 | 3.8e-14 |
| D0382 [gg-two_loop_born-0] | `ae3f3eb897500ec2c21033a7aac116b3` | D0499 | ghost loop | gg-wp5-8hosts-precision-upgrade | 7/56 | 1.937e-15 | 4.159e-14 |
| D0880 [gg-two_loop_born-0] | `a1702fe442506b1a3e8e9925ecc535cf` | D0499 | gluon loop | gg-wp5-8hosts-precision-upgrade | 6/56 | 1.894e-15 | 3.625e-14 |
| D0502 [gg-two_loop_born-1] | `6b69f179aadc837e2ee36f78c171dcc3` | D0502 | light-quark loop | gg-wp5-third-order-9hosts | 1/33 | 3.736e-16 | 4.125e-15 |
| D0391 [gg-two_loop_born-0] | `201949d35aee7f54b32fe15fb189ac5d` | D0502 | ghost loop | gg-wp5-third-order-9hosts | 1/29 | 3.736e-16 | 4.767e-15 |
| D0892 [gg-two_loop_born-0] | `4cc6ea36a211fc121a89f055747f6c2b` | D0502 | gluon loop | gg-wp5-third-order-9hosts | 1/31 | 3.466e-16 | 4.122e-15 |
| D0505 [gg-two_loop_born-1] | `083f9e6c1782f4ca643aed3fd13aecd7` | D0505 | light-quark loop | gg-wp5-box-batch1-one-ggg | 6/54 | 1.183e-15 | 1.223e-14 |
| D0388 [gg-two_loop_born-0] | `92528a5cb9eb8ab65cc6f8c19ff9b3db` | D0505 | ghost loop | gg-wp5-box-batch1-one-ggg | 6/53 | 1.183e-15 | 1.223e-14 |
| D0889 [gg-two_loop_born-0] | `b70a01f3db8f478efb4a3843174d3c77` | D0505 | gluon loop | gg-wp5-box-batch1-one-ggg | 6/52 | 1.154e-15 | 1.221e-14 |

## Portable use

`results.json` lists 90 graph-event records keyed by `key` = stable_id|cell and `event` (`archived` =
archived500, `authors1tev`). Each record has `charts` (`raw|mu2=1`, `exp|mu2=1`, `raw|mu=mt`, `exp|mu=mt`),
parts `total`, `metric`, `long`, and orders -4 through +1 with `value_30d`, `u_abs`, `u_rel`,
`u_abs_fixed_input`, `abs_r1_minus_r2`, `structural_zero` and, for orders -3..+1, `review_trace_value`
and `review_trace_shift_abs`. Match graphs strictly on (stable_id, cell), never on display name.
[impact_441.json](impact_441.json) holds the 90 replacement rows and the before and after states.
[manifest.json](manifest.json) pins the roster and the inputs.

Run `python3 -B verify.py --negative-control` with Python 3.8+ (standard library only). It checks
MANIFEST.sha256, privacy, identity, the verbatim label, all 5400 envelope entries and the trace shift
statistics, the 8hosts supersession, the 441-graph after-state and pair sign, and the audit table. Thirteen
in-memory perturbations must be detected. With
`benchmarks/mcd5435b3bd-amflow-precision-upgrade/impact_441.json` and
`benchmarks/gg-wp5-8hosts-precision-upgrade/results.json` at their repository locations it also checks the
baseline and the superseded key set against them, and older WP5 packages that are present are
cross-checked entry by entry. A partial prior set fails.
