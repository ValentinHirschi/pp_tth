# WP5 top6 + next7 box hosts: 6912e854 numerator remediation (39 already-public graphs)

The 13 WP5 one-loop box hosts of the earlier top6 release (D0165, D0166, D0459, D0462, D0466, D0471) and
next7 release (D0158, D0160, D0161, D0162, D0163, D0164, D0492), each with its light-quark, ghost and
gluon bubble, are re-evaluated with exact 224-bit native numerator exports in place of the fixed 6912e854
binary64 numerator inputs, at both events `archived500` (archived 500 GeV event) and `authors1tev`. All
39 graphs were already public: **new_graph_count = 0** and public coverage stays **2,251 / 4,482
(50.2%)**. D0937 and D0939 stay open and are never imputed.

Claude Opus 5.5 produced the exports, the master transport and the assembly. GPT 6.3 Astra reviewed them
independently at 256 bits (verdict **PASS-WITH-FINDINGS**). Claude Opus 5.5 served as release steward and
enforced every review condition below.

**Dispositions: 0 release, 39 release-with-label at both events, 0 withheld.** This closes the
authors1tev withholding of all 24 longitudinal and total chart columns of D0492, D0372 and D0863.

## Release label (verbatim from the independent review)

> Bare full-colour Feynman-gauge contributions at fixed binary64 event kinematics. Use the outward-rounded release_u_abs values from the independent review. They are empirical absolute allowances for numerical and numerator sensitivity, excluding common kinematic and model errors. Orders -4 through 0 are supported. Order +1 is separately reviewed. Only identified structural zeros may be treated as zero. Retain physical third poles. D0166 at authors1tev uses a 256-bit trace replacement.

## Erratum: partial supersession (verbatim from the independent review)

> At archived500 and authors1tev this release supersedes only the values and uncertainties for the 18 WP5 box graphs in gg-topside6-wp5-top6-precision-upgrade and the 21 WP5 box graphs in gg-threepoint26-wp5-next7-precision-upgrade. The 12 topside6 graphs and 26 threepoint26 graphs remain unchanged. Do not average versions. The old fixed 6912e854 binary64 numerator inputs understated uncertainty after cancellation, especially in longitudinal terms. Retain physical eps^-3 poles. Only explicitly identified structural zeros may be treated as zero. With the revised release allowances this release closes the authors1tev withholding of all 24 longitudinal and total chart columns for D0492, D0372 and D0863, including separately reviewed eps^1. All 39 graphs were already public. The count is unchanged.

* `benchmarks/gg-topside6-wp5-top6-precision-upgrade/`: the **18** WP5 box graphs (D0165, D0166, D0459, D0462, D0466, D0471 and their
  ghost and gluon partners) are superseded at both events. Its **12** topside6 graphs are unchanged.
* `benchmarks/gg-threepoint26-wp5-next7-precision-upgrade/`: the **21** WP5 box graphs (D0158, D0160 to D0164, D0492 and their partners)
  are superseded at both events. Its **26** threepoint26 graphs are unchanged.
* **Do not average versions.** The superseded key lists are in
  [verification_summary.json](verification_summary.json) (`supersession`).
* Old physical entries differ from the new ones by up to 6.53e+09 old allowances
  (2724 of 2736 physical entries above one). Replaying the old inputs
  explains the shift: replacing the numerator accounts for it.
* With `gg-wp5-final15-amflow-upgrade` (179b5d90, 15 hosts, 45 graphs, superseding the 8hosts release)
  and this release (13 hosts, 39 graphs), **all 28 WP5 box hosts (84 graphs)** are published from
  numerators free of the 6912e854 binary64 rounding. This statement covers the WP5 box hosts only.

## Uncertainties: outward-rounded release_u_abs

`results.json` keeps the producer central values (`value_30d`) unchanged. Every graph, event, chart, part
and order -4..+1 carries:

* `u_abs` (published, decimal string) and `u_rel` = u_abs / |value|. This is the **release_u_abs** of the
  independent review, copied verbatim from its 26 bounds files (SHA-256 in `manifest.json`). It is rounded
  upward at 18 significant digits from the maximum of the producer allowance, the fixed-input bound and
  both review envelopes (shared and fresh masters). For structural zeros it also covers the magnitudes of
  the central, trace and independent-flow values.
* `u_abs_fixed_input` (producer fixed-input bound) and `u_abs_producer` (producer envelope), kept
  separately for provenance only.
* `review_trace_value`, `review_independent_flow_value`, `review_suggested_u_abs`, `review_full_u_abs` and
  `review_M`, so that the release bound can be rebuilt.

All 5616 release bounds lie above the producer allowance. They cover the six independent shifts that
exceeded the producer allowance:

| graph | event | chart | part | order | shift / producer u_abs - 1 | release u_abs / shift - 1 |
|---|---|---|---|---|---:|---:|
| D0492 | authors1tev | raw&#124;mu2=1 | long | eps^-3 | 2.166e-11 | 1.554e-15 |
| D0492 | authors1tev | exp&#124;mu2=1 | long | eps^-3 | 6.617e-12 | 1.554e-15 |
| D0372 | authors1tev | raw&#124;mu2=1 | long | eps^-3 | 2.166e-11 | 1.554e-15 |
| D0372 | authors1tev | exp&#124;mu2=1 | long | eps^-3 | 6.617e-12 | 1.554e-15 |
| D0863 | authors1tev | raw&#124;mu2=1 | long | eps^-3 | 1.692e-11 | 1.554e-15 |
| D0863 | authors1tev | exp&#124;mu2=1 | long | eps^-3 | 1.88e-12 | 1.554e-15 |

They also correct the structural-zero rounding shortfalls: at 45 of 120 longitudinal residues the
central magnitude marginally exceeded the printed producer bound, and at 36 the alternative trace
magnitude did. Release U/M maxima over orders -3..0: 4.369e-15 (archived500) and
3.055e-14 (authors1tev); eps^1: 3.242e-15 and 1.778e-14.
The allowances are empirical, for numerical and numerator sensitivity. They exclude kinematic and model
errors common to both implementations.

## Third poles

There are **936** eps^-3 entries: **240 structural** and **696 physical**. That is 228 structural and 684
physical among the 912 previously published entries, plus 12 structural residues and 12 physical totals in
the 24 restored columns. Structural zeros (`third_pole` = `structural`) occur only in longitudinal parts and
never on D0160, D0165, D0166 or their partners. Only these may be treated as zero. Every metric and total
third pole, and the longitudinal ones of D0160, D0165 and D0166, are physical: **retain them**.
The preregistered 1e-20 classification test fails on the 120 structural residues. Exact mass-shell
reconstruction resolves the classification numerically; this is empirical evidence, not a symbolic proof.

## D0166 at authors1tev

One of 52 native export pieces (D0166 authors1tev longitudinal) aborted. D0166, D0270 and D0560 at
authors1tev therefore use the independent **256-bit trace** numerator (`numerator_source` in
`results.json`), as the label states. All other 75 graph-event records use native 224-bit exports.

## Partial 441-graph impact

Start: public 179b5d90, `benchmarks/gg-wp5-final15-amflow-upgrade/impact_441.json`, section `after`. The
13 top6/next7 cell-1 hosts are replaced once each, matched on (stable_id, cell), in 90-digit decimal
arithmetic. D0937 and D0939 are never imputed. All 88 fields of the independent review impact are
reproduced string for string. Units: gate_B = 1.10081550923044e-13 GeV^-2.

| eps^-2 (x gate_B) | Catani residual before | after | shrink (central) | shrink (independent flow) | u_lin | u_quad | u_lin (release_u_abs) |
|---|---:|---:|---:|---:|---:|---:|---:|
| exp&#124;mu²=1 | 2.3770e-04 | **1.1771e-05** | 20.19x | **20.15x** | 6.092e-05 | 1.148e-05 | 6.097e-05 |
| exp&#124;mu=m_t | 2.8143e-05 | **3.4291e-06** | 8.21x | **8.20x** | 1.183e-06 | 2.026e-07 | 1.195e-06 |

| eps^-1 and eps^0 (x gate_B) | eps^-1 u_lin | eps^-1 u_lin (release_u_abs) | eps^0 u_lin | eps^0 u_lin (release_u_abs) |
|---|---:|---:|---:|---:|
| exp&#124;mu²=1 | **0.0926** | 0.092581 | 1.6182 | 1.6182 |
| exp&#124;mu=m_t | **0.0925** | 0.092513 | 3.5255 | 3.5255 |

Both eps^-1 conservative linear bounds stay below 0.1 x gate_B. The cumulative review linear sum
(`review_envelope_linear`) starts from the previous review allowances, as the reviewer requires.

**Sign convention.** At eps^-1 the residual (blind sum minus Catani) equals -(D0937+D0939).
`inferred_missing_pair_D0937_plus_D0939` = **+1.18626e-07** GeV^-2 is the positive inferred pair
+(D0937+D0939). `signed_residual_minus_D0937_D0939` = **-1.18626e-07** GeV^-2 is the signed residual
(exp, mu²=1). The finite hard function remains partial.

## Other findings (independent review, verbatim)

* The producer bound needs outward rounding. At 45 of 120 longitudinal residues the decimal central magnitude marginally exceeds the printed bound (peak ratio 1.0000000000000002). At 36 the alternative trace magnitude exceeds that same radius about zero (maximum 1.6203). These are distinct from shifts about the central value.
* Six full independent shifts exceed the printed allowances by at most 2.17e-11 fractionally, all at order -3, longitudinal, authors1tev, both mu2=1 charts of D0492, D0372 and D0863. Use release_u_abs for every entry. No remaining withholding with this change.
* The preregistered producer 1e-20 test fails on 120 structural residues. Exact mass-shell reconstruction resolves the classification numerically. This is empirical evidence, not a symbolic proof.
* Only 51 native exports exist. D0166 authors1tev uses a trace replacement. Binary64 diagnostics are unreliable under cancellation. An additional D0462 authors1tev metric binary64 sample reached 2.45e-12. Use high precision coefficients.
* The independent residual ratios differ slightly from the producer central ratios. The producer envelope sum starts from the previous fixed linear sum. Preserve the previous review allowances as well when quoting cumulative review uncertainty.

Producer disclosures (status per item) are listed in [verification_summary.json](verification_summary.json).

## Graphs

Release U/M = largest release u_abs / review M over orders -3..0, per graph and event.

| display name [cell] | stable_id | host | loop | previous package | release U/M archived500 | release U/M authors1tev |
|---|---|---|---|---|---:|---:|
| D0158 [gg-two_loop_born-1] | `e4095d531a9803611b694e375fd0875a` | D0158 | light-quark loop | next7 | 4.369e-15 | 4.293e-15 |
| D0266 [gg-two_loop_born-0] | `30d0ad5cf303c1ef18297703d1af4a24` | D0158 | ghost loop | next7 | 4.369e-15 | 4.293e-15 |
| D0548 [gg-two_loop_born-0] | `312785467c6b98db5fbd7de294544214` | D0158 | gluon loop | next7 | 4.306e-15 | 4.319e-15 |
| D0160 [gg-two_loop_born-1] | `2f558d968a164bd3756dd218700ae668` | D0160 | light-quark loop | next7 | 2.662e-15 | 9.301e-15 |
| D0264 [gg-two_loop_born-0] | `34c9d1c62e8a38c13ef99e1834b0bb4e` | D0160 | ghost loop | next7 | 2.662e-15 | 9.301e-15 |
| D0546 [gg-two_loop_born-0] | `ee78544ecc18bce3be0850c6679463cc` | D0160 | gluon loop | next7 | 2.665e-15 | 9.154e-15 |
| D0161 [gg-two_loop_born-1] | `40bf46a12db68fbb1f92c44009ef11d0` | D0161 | light-quark loop | next7 | 2.351e-15 | 1.709e-14 |
| D0273 [gg-two_loop_born-0] | `1c65ecb2cb246cdd608fe8d51b46ef0e` | D0161 | ghost loop | next7 | 2.351e-15 | 2.165e-14 |
| D0563 [gg-two_loop_born-0] | `ac22480316915f33142d571a2e84eab8` | D0161 | gluon loop | next7 | 2.35e-15 | 1.906e-14 |
| D0162 [gg-two_loop_born-1] | `bdbf8972446b7a2b3d0d7e9a8cc75b28` | D0162 | light-quark loop | next7 | 2.954e-15 | 4.554e-15 |
| D0271 [gg-two_loop_born-0] | `06102cc44451e151d078a628278fd44e` | D0162 | ghost loop | next7 | 2.954e-15 | 4.554e-15 |
| D0561 [gg-two_loop_born-0] | `e7056cb68f086a4d5d9a65c4faba1cae` | D0162 | gluon loop | next7 | 2.942e-15 | 4.436e-15 |
| D0163 [gg-two_loop_born-1] | `5b6fe7d3f7737961fcf5cddc36b8beaa` | D0163 | light-quark loop | next7 | 2.554e-15 | 3.523e-15 |
| D0274 [gg-two_loop_born-0] | `33fefae8bf57b8978da6ecbd0f1507e0` | D0163 | ghost loop | next7 | 2.554e-15 | 5.08e-15 |
| D0564 [gg-two_loop_born-0] | `f684863522ebeae5d09d61a900885892` | D0163 | gluon loop | next7 | 2.553e-15 | 3.556e-15 |
| D0164 [gg-two_loop_born-1] | `d623400919fa96f1b270dd95f31cbb12` | D0164 | light-quark loop | next7 | 2.476e-15 | 2.994e-14 |
| D0272 [gg-two_loop_born-0] | `6e56be5bf861a3672b220246ffd09d6c` | D0164 | ghost loop | next7 | 2.476e-15 | 2.994e-14 |
| D0562 [gg-two_loop_born-0] | `d2ae05045e8edc833aded7a6db9d915c` | D0164 | gluon loop | next7 | 2.469e-15 | 3.055e-14 |
| D0165 [gg-two_loop_born-1] | `14f2ed9500b35dbdd8877177afa9f5ca` | D0165 | light-quark loop | top6 | 2.507e-15 | 5.926e-15 |
| D0269 [gg-two_loop_born-0] | `ca598f69ec757f4b3fbfa3ad29645268` | D0165 | ghost loop | top6 | 2.507e-15 | 5.926e-15 |
| D0559 [gg-two_loop_born-0] | `7daf00e768b97eed93da84258ab6a57e` | D0165 | gluon loop | top6 | 2.504e-15 | 5.87e-15 |
| D0166 [gg-two_loop_born-1] | `ba1c82716875b57b61d3dc2b47018df0` | D0166 | light-quark loop | top6 | 2.057e-15 | 2.376e-14 |
| D0270 [gg-two_loop_born-0] | `59001093329d6cd19b4082fe5db3f766` | D0166 | ghost loop | top6 | 2.068e-15 | 2.495e-14 |
| D0560 [gg-two_loop_born-0] | `3dd43c84bfae160b1aa83cc8b73feb74` | D0166 | gluon loop | top6 | 2.057e-15 | 2.269e-14 |
| D0459 [gg-two_loop_born-1] | `27701b923d8c374eed939f2666ed4917` | D0459 | light-quark loop | top6 | 2.185e-15 | 1.327e-14 |
| D0349 [gg-two_loop_born-0] | `7784963c3ac08410c74a2f4ad6696401` | D0459 | ghost loop | top6 | 2.376e-15 | 1.377e-14 |
| D0827 [gg-two_loop_born-0] | `8bb950a1ee950dde5ad4e5f1ffd5082f` | D0459 | gluon loop | top6 | 2.192e-15 | 1.327e-14 |
| D0462 [gg-two_loop_born-1] | `e69139045c8a9698d1f8a1a408e462b9` | D0462 | light-quark loop | top6 | 2.346e-15 | 9.317e-15 |
| D0352 [gg-two_loop_born-0] | `931126b1ac3805a246df749528f4dc3b` | D0462 | ghost loop | top6 | 2.346e-15 | 9.089e-15 |
| D0830 [gg-two_loop_born-0] | `8dd5b804c8cb9768e8c85a818dd28531` | D0462 | gluon loop | top6 | 2.357e-15 | 9.16e-15 |
| D0466 [gg-two_loop_born-1] | `5c012e92824408943567052b5df8450d` | D0466 | light-quark loop | top6 | 2.122e-15 | 1.117e-14 |
| D0346 [gg-two_loop_born-0] | `63b409e9c0dab714c2e3200624757f41` | D0466 | ghost loop | top6 | 2.152e-15 | 1.017e-14 |
| D0824 [gg-two_loop_born-0] | `b170de53b67b792cd591dd8d19618c55` | D0466 | gluon loop | top6 | 2.121e-15 | 1.047e-14 |
| D0471 [gg-two_loop_born-1] | `c1ad002f1bc4368ccd10a33885d9936d` | D0471 | light-quark loop | top6 | 2.508e-15 | 6.014e-15 |
| D0354 [gg-two_loop_born-0] | `c95fdb865a5ae50c861b1609a1be4461` | D0471 | ghost loop | top6 | 2.618e-15 | 7.373e-15 |
| D0838 [gg-two_loop_born-0] | `36f06b0857d176e41e49982aad9322b5` | D0471 | gluon loop | top6 | 2.549e-15 | 6.442e-15 |
| D0492 [gg-two_loop_born-1] | `97caed2736b03a7c043d5ca6c2eba7ed` | D0492 | light-quark loop | next7 | 3.465e-15 | 4.545e-15 |
| D0372 [gg-two_loop_born-0] | `291e7477f963e5a8ad4537dacd326871` | D0492 | ghost loop | next7 | 3.465e-15 | 4.545e-15 |
| D0863 [gg-two_loop_born-0] | `92c671c53082b740fcd304a65547730d` | D0492 | gluon loop | next7 | 4.071e-15 | 4.635e-15 |

## Portable use

`results.json` lists 78 graph-event records keyed by `key` = stable_id|cell and `event` (`archived` =
archived500, `authors1tev`). Each record has `charts` (`raw|mu2=1`, `exp|mu2=1`, `raw|mu=mt`, `exp|mu=mt`),
parts `total`, `metric`, `long`, and orders -4 through +1. Match graphs strictly on (stable_id, cell),
never on display name. [impact_441.json](impact_441.json) holds the 78 replacement rows and the before and
after states. [manifest.json](manifest.json) pins the roster and the inputs.

Run `python3 -B verify.py --negative-control` with Python 3.8+ (standard library only). It checks
MANIFEST.sha256, privacy, identity, the verbatim label and erratum, all 5616 release bounds, the 240/696
third-pole split, the 24 released columns, the partial supersession, and the 441-graph after-state with
its pair sign. Eighteen in-memory perturbations must be detected. When
`benchmarks/gg-wp5-final15-amflow-upgrade/` (impact_441.json, results.json) and the top6 and next7
`results.json` files are present at their repository locations, it also checks the baseline, every old
public entry, the superseded key sets, the withheld columns and the 28-host coverage against them. A
partial prior set fails.
