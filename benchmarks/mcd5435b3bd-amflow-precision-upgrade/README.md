# Mcd5435b3bd gg n_l^1 precision upgrade: two-route AMFlow boundaries

The 16 already public `gg-two_loop_born-1` graphs of family **Mcd5435b3bd**
(`benchmarks/mcd5435b3bd-16-gg-nl1`) are re-evaluated from a 224-bit
two-route AMFlow evaluation of all 50 Euclidean `E_sym` boundary masters.
The published relative bound drops from up to 2.2e-5 to the 2e-15 binary64
floor. **new_graph_count = 0** and coverage stays **2,188/4,482**.

Gemini 4 Neon produced the boundaries, the chart bank and the 16-graph
contraction. Claude Opus 5.5 reviewed them independently with its own
400-bit integrator (verdict PASS-WITH-FINDINGS) and served as release
steward. The steward enforced every review condition below.

## Partial 441-graph impact

Starting from the `after` state of
`benchmarks/gg-wp4-rem19-d0431-d0432-precision-upgrade/impact_441.json`
(science revision 2f22027a), the 16 Mcd5435b3bd cell-1 totals are replaced
once each, matched on (stable_id, cell). The result agrees with the
independent review to better than 1e-26 relative.

| eps^-2 | Linear | Quadrature | Absolute Catani residual |
|---|---:|---:|---:|
| exp&#124;mu²=1, before | 0.235934 | 0.084328 | 0.001111 |
| exp&#124;mu²=1, after | **0.025452** | 0.009948 | 0.000785 (-29.4%) |
| exp&#124;mu=m_t, before | 0.235344 | 0.084117 | 0.000883 |
| exp&#124;mu=m_t, after | **0.025387** | 0.009945 | 0.000557 (-36.9%) |

| eps^-1 | Linear | Quadrature |
|---|---:|---:|
| exp&#124;mu²=1, before -> after | 6.438389 -> 1.060985 | 2.105124 -> **0.335825** |
| exp&#124;mu=m_t, before -> after | 4.769157 -> 1.442118 | 1.360354 -> **0.472389** |

All columns are multiples of gate_B (1.10081550923044e-13 GeV^-2). The
eps^-2 linear bound is now 0.0255x gate_B. The eps^-1 quadrature bound
drops below 1x gate_B at both scales. Quadrature assumes independent
errors. **D0937 and D0939 remain open and are never imputed.** The eps^-1
residual is dominated by that missing pair; `pair` in
[impact_441.json](impact_441.json) is the inferred sum, not an individual
graph. The finite hard function remains partial.

## Dispositions and labels

**0 release, 16 release-with-label, 0 withheld.** Every graph carries the
amended five-label set (`labels.labels_required` in
[results.json](results.json)). Only 4 of the 9 original labels retire.

| Original label | Status |
|---|---|
| 1 GAUGE-DEPENDENT | retained verbatim |
| 2 SINGLE POINT | retained verbatim |
| 3 UNCERTAINTY MODEL | retained and rewritten (below) |
| 4 SINGLE-ROUTE BOUNDARIES | retired: all 50/50 masters are two-route |
| 5 DEGRADED 02011011 | retired: 02011011 now known to <= 3e-29 |
| 6 SECTOR-180 SD | retired: 00101101 independently confirmed |
| 7 PARTIAL-RUN SD | retired: 00211011 independently confirmed |
| 8 EXACT INPUTS | retained verbatim |
| 9 IDENTITY | retained verbatim: key strictly on (stable_id, cell) |

CROSSING-COPY 01011110 was never one of the 9 public labels. The producer
counted it as a fifth retirement; the review corrected that.

**Rewritten label 3.** The published bound is the two-route `E_sym`
boundary error propagated through the exact Jacobian, plus
3 x |arc03 - arc015|, plus 2e-15 x |value|. It is floor-dominated, with a
maximum published U/M of 2.00e-15. It is not a pySecDec 1-SD box and not a
confidence interval. The pre-floor exact component (<= 3.0018e-25 x M)
omits a transport zero-threshold systematic. Changing the threshold from
1e-25 to 1e-40 moves values by up to 4.39e-25 x M. That exceeds the
pre-floor bound on 82 of 320 entries, by up to 18.6x at eps^-3. The 2e-15
floor covers it by at least 8.7e7x. At bank level the effect is
<= 1.3e-28 relative. Quote the published bound.

## Historical comparison and its cause

Against the prior pySecDec-backed package, 80 of 320 comparisons exceed
1 sigma (prior bound). The maximum is **2.2306 sigma on D0985 and D0991 at
eps^-2**. All 80 lie on the eight 7-line graphs. The review traced the
cause through the shipped Jacobian, which predicts every difference
exactly. About **88%** of the D0985/D0991 eps^-2 shift comes from the
**02011011 eps^-1** boundary, whose prior pySecDec value was 2.668 sigma
off. About 10% comes from 10101001 eps^-1. **00101101 does not enter the
Jacobian of any 7-line graph** and contributes nothing to these pulls. The
producer's attribution to 00101101 was wrong.

## Boundary file and chart bank

[E-amflow50.json](E-amflow50.json) holds the 50 `E_sym` masters, orders
eps^-2 through eps^3, two routes each. `bank50-amflow/` holds the 200
master x chart entries transported to the event for the charts fam_id,
fam_beam, fam_heavy and fam_beam_heavy. All files are byte-identical to the
reviewed producer output. The review reproduced the masters to
3.2e-29 and the bank to 4.2e-27 of the per-master scale. All 200 entries
reach eps^2 and 184 reach eps^3.

The bank is certified ready for downstream gg n_l^0 consumers under two
conditions:

1. Keep the 2e-15 binary64 floor as the published bound, or add the
   transport zero-threshold systematic to any exact pre-floor bound
   (<= 1.3e-28 relative in the bank, up to 4.4e-25 x M after contraction).
2. Do not rely on the eps^3 coefficients of 00201111 and 01011111. These 8
   master x chart entries change their eps^3 range with the zero threshold.

## Qualifications and review findings

**All 16 graphs use fixed binary64 external kinematics** (archived 500 GeV
event, m_t = binary64(173.3)). The bounds exclude upstream kinematic
rounding.

* Two preregistered review gates were met differently. The two-node-set
  eps-extraction check reached 1.84e-27 rather than 1e-28; the production
  fit agrees with E-amflow50 to 3.16e-29. A loop closure at eta = 0 is not
  valid for these tops and was replaced by an exact Frobenius
  decomposition.
* The exact eta->infinity series check of the 3-line Route-2 system was
  not performed; its 10 master values are confirmed through Route 1.
* The producer exceeded its CPU cap: 5.83 CPU-h ledgered against 1.20,
  including 2.21 CPU-h of one-time builds, at 0 CHF.

[verification_summary.json](verification_summary.json) lists all findings.

## Portable use

`results.json` lists 16 graphs keyed by `key` = stable_id|cell. Each graph
has `values_GeV-2`, `u_abs_GeV-2` (published bound) and
`u_abs_pre_floor_GeV-2` for the conventions raw|mu=m_t, exp|mu=m_t,
raw|mu^2=1GeV^2 and exp|mu^2=1GeV^2, orders -4 through 0. Values are
decimal strings defined as in the prior package. [manifest.json](manifest.json)
pins the roster, inputs and payload hashes.

Run `python3 -B verify.py --negative-control` with Python 3.9+. The checks
cover MANIFEST.sha256, privacy, identity, convention transport in 90-digit
decimals, floors and ratios, the label set, the pull attribution, the bank
conditions and impact normalization. Nine in-memory perturbations must
fail. With `benchmarks/mcd5435b3bd-16-gg-nl1/results.json` and the 2f22027a
impact file at their repository locations, the verifier also recomputes
all 320 historical pulls and the 441-graph replacement. Partial prior sets
fail.
