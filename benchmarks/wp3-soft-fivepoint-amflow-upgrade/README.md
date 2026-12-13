# WP3 Stage 2 soft five-point bubbles — AMFlow precision upgrade

**18 existing graphs · 18 release-with-label · 0 withheld · 0 new**

new_graph_count = 0. Public totals remain 2,188/4,482 (48.8%), n_l^1 528/530 (99.6%), gg n_l^1 441/443 (99.5%). Only D0937 = D0939 remain open in that cell. Neither is imputed.

## Failed or unmet first

- Only graph-level u_abs is certified. Standalone producer master sigma files are uncertified. Two route-one master coefficients exceeded 1e-15 on the master scale.
- Five of 24 producer infinity fits missed 1e-30 at 1 TeV. The producer exceeded the 1.65 CPU-h soft stop (1.7141 CPU-h) within its hard cap. Both 1e-14 precision stretch targets were missed.
- 288 structural triple poles exceeded the historical allowances. The raw pySecDec longitudinal comparison also exceeded allowances for 288 triple poles and 72 double poles. All pass with the comparison floors below.

## Scope and evidence

Gemini 4 Neon evaluated two 160-bit Wasow Matrix Frobenius AMFlow routes for bare Feynman-gauge gg → t t̄ H Born interferences at archived500 (500 GeV, m_t = 173.3 GeV) and authors1tev (1 TeV, m_t = 175 GeV). GPT 6.3 Astra used direct Frobenius moments and endpoint projection. The separate infinity diagnostic shares the Wasow design matrix. Review verdict **PASS-WITH-FINDINGS**.

GPT 6.3 Astra independently checked 276/276 masters at 256 bits (maximum inf_res 9.39e-51). All 8,640/8,640 graph entries agree within 3 u_abs. Max |S-P|/M is 6.714e-16 for supported nonzeros, 1.442e-18 for supported zeros and 5.395e-16 for eps^1.

Supported eps^-3..eps^0 have U/M <= 1.13e-14. Separately certified eps^1 has U/M <= 1.03e-14. The prior package treated eps^1 as informational. M is the largest coefficient magnitude in the same graph, event, chart, colour and part through order zero for supported orders and through order one for eps^1. U is the largest supported allowance or the eps^1 allowance respectively. These ratios describe the fixed inputs and do not imply relative precision for small coefficients.

In results.json, detailed contains all three colours and full, including exact colour zeros. Each chart gives metric, long and total. Compact triples are [real, imaginary, u_abs]. values_supported and values_eps1_certified omit exact zero colours. review_minus4_to_1 lists independent pairs in ascending order. The independent fourth pole vanishes throughout. The producer reports a maximum fourth pole over scale of 1.313e-19 or less.

u_abs_pre_floor = max(delta1, delta2, |R1-R2|). Add 2e-15*|val| for serialization. For structural zeros (eps^-3 and exact colour zeros), u_abs = max(u_abs_pre_floor + 2e-15*|val|, |val|). U_over_M_supported_pre_floor and U_over_M_all_pre_floor retain the estimates before rounding and structural allowances.

Historical checks take the maximum of both allowances and 1e-14 M for the prior package or 1e-13 M_all for pySecDec. These floors apply only to comparisons. The verifier repeats 4,320 prior and 1,440 longitudinal checks.

## Impact

In the partial 441-graph H^(2,gg,n_l^1) sum at archived500, replacing only the six light hosts reduces eps^0 u_lin by 7.69× / 4.04× and u_quad by 15.93× / 3.50×. The eps^-2 |resid|/gate is approximately 4.24e-3 / 4.18e-3 at unit / top-mass scale respectively (unrounded ratios 0.00424315 / 0.00417494).

## Identity and disposition

Use (stable_id, cell) for every join. D0431–D0436 in gg-two_loop_born-0 are strictly ghost partners, disjoint from D0431–D0436 in gg-two_loop_born-1. Display names alone are ambiguous.

| Display | stable_id | cell | Bubble | Decision |
|---|---|---|---|---|
| D1032 | fa4a7007a40e8c954e717b493305bcea | gg-two_loop_born-1 | light-quark loop | release-with-label |
| D1033 | b88265e2534b92070f96ca2acd0cb604 | gg-two_loop_born-1 | light-quark loop | release-with-label |
| D1034 | 60075558bf81cddb9f177ca8a109e1d0 | gg-two_loop_born-1 | light-quark loop | release-with-label |
| D1035 | 7943051035ba8b9bc1ca89b408f5dea8 | gg-two_loop_born-1 | light-quark loop | release-with-label |
| D1036 | 24ce18397dcdfc1bc9fac2c41c3be2c0 | gg-two_loop_born-1 | light-quark loop | release-with-label |
| D1037 | 47041b1d07f29f8bcc3565dd96cdaf68 | gg-two_loop_born-1 | light-quark loop | release-with-label |
| D0431 | cb62521210c4013f408cfc81d8663dfc | gg-two_loop_born-0 | ghost loop | release-with-label |
| D0432 | 4966ea2df41cc0c1479e37bc041e7e76 | gg-two_loop_born-0 | ghost loop | release-with-label |
| D0433 | 1cdc257a4fd20845fc38d636b6d3a982 | gg-two_loop_born-0 | ghost loop | release-with-label |
| D0434 | 3ebbcf67cd502735f4097b9e51a4144a | gg-two_loop_born-0 | ghost loop | release-with-label |
| D0435 | af09b1f9e6dbb755dd50d2ffe5bc8d82 | gg-two_loop_born-0 | ghost loop | release-with-label |
| D0436 | 36beeb0b7e1095d5e7ea1864fca2c79a | gg-two_loop_born-0 | ghost loop | release-with-label |
| D1577 | bcbbb15130fff09f2f3a09f92f714b90 | gg-two_loop_born-0 | gluon loop | release-with-label |
| D1578 | 05946c1a0b6d27a1ba25afbe4cadd39a | gg-two_loop_born-0 | gluon loop | release-with-label |
| D1579 | d89540d15f92b5251c0314d4396574a6 | gg-two_loop_born-0 | gluon loop | release-with-label |
| D1580 | 78526b4d90b830953baee4c59ff9714e | gg-two_loop_born-0 | gluon loop | release-with-label |
| D1581 | 82a7f9aee2e9df354966fdd9a82f3c36 | gg-two_loop_born-0 | gluon loop | release-with-label |
| D1582 | b67fcadf2b6dfb35992405f895fd01be | gg-two_loop_born-0 | gluon loop | release-with-label |

## Offline verification

Run `PYTHONDONTWRITEBYTECODE=1 python3 -B verify.py` with Python 3.9 or newer. The verifier checks the manifest, identities, uncertainty formulas, independent values, Ward and colour relations, chart transport, historical comparisons and negative controls. It checks embedded priors standalone and cross-checks sibling bubble-wp3-stage2-soft-fivepoint files when available. The solver and the other 435 contributions are outside this package.
