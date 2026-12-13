# Topside-six and WP5 Top-6 box precision upgrade

Gemini 4 Neon produced the values. GPT 6.3 Astra independently reviewed them at 256 bits and returned **PASS-WITH-FINDINGS**. This replaces numerical values for 30 already public graphs. `new_graph_count = 0` and coverage remains **2,188/4,482**. The prior releases remain available. Group A has 12 releases and group B has 18 labelled releases. None are withheld.

## Findings and scope

The WP5 historical agreement gate failed. All **756/756** comparisons at eps^-2 through eps^0 pass with maximum pull 0.4890. Across 1,224 comparisons, 144 exceed the old per-order Monte Carlo allowance at eps^-4 or eps^-3. Of these, 58 are fourth-pole zeros and 12 are longitudinal third-pole zeros. **74 affect nonzero metric or total third poles** and 46 exceed the old complex allowance in the real part alone. D0166 reaches 8.712× and D0560 reaches 3.133×. The maximum |new − old| / U_abs_old across all orders is 0.4890 using the old part envelope. The `exceedances` array gives all 144 signed complex differences and absolute component pulls. Group A passes 1,056 comparisons against the prior raw unit-scale component maxima times the quoted relative precision.

**WP5 is full colour only.** Both evaluations used the same staged binary64 numerators and tensor maps. The reviewer verified these as fixed inputs without regenerating them. The allowances quantify numerical evaluation for those inputs and exclude upstream errors. E-D0166-authors1tev-long_direct.json has kpoly_division_remainder = 6.049e-12.

On authors1tev, the D0462 family reaches U/M = 1.30–1.36e-11 and exceeds 1e-11 only on the longitudinal eps^-3 structural zero. D0459 reaches 3.77–3.99e-12. Both families miss the longitudinal stretch goal. Residues show cancellation from upstream fixed-input arithmetic beyond what final numerator coefficient rounding alone explains. They do not isolate a unique upstream operation. Across 30/30 graphs, total and metric meet U/M = 2.00e-15 to the precision shown (pre_floor <= 1.07e-19).

## Reading the values

Join on (stable_id, cell). Each graph records its prior file, disposition and labels. For archived500 and authors1tev, each raw or exponential chart at unit or top-mass scale contains metric, long and total complex pairs [real, imaginary] in GeV^-2. The exponential chart multiplies by exp(2 gamma_E eps). Scale transport multiplies by exp(4 eps log(m_t/GeV)). Group A retains the prior gluon opposite-beam reference.

Supported orders are **eps^-3 through eps^0**. The fourth pole is a vanishing check. **eps^1 is separately certified** at U/M = 2.00e-15 using M_all_incl_eps1. M_supported is the largest complex magnitude over supported orders. U_abs_supported is the largest corresponding allowance. Each order retains value_30d, route2_value and the independent review_256 pair. The two route estimates give u_abs_pre_floor = max(delta1, delta2, |R1 − R2|). Add 2e-15 times the magnitude for serialization and raise the result to at least the magnitude on structural zeros. The zero flags cover every fourth pole, group A third poles and box double poles, and group B longitudinal third poles except the D0165 and D0166 families.

## Partial 441-graph impact

The independent archived500 calculation replaces only the twelve gluon light-flavour entries in the partial sum. D0937 and D0939 remain open and are never imputed. At mu=m_t, eps^-2 u_quad falls by **31.53× to 0.3641× gate_B**, below the gate assuming uncorrelated errors. The linear uncertainty u_lin falls by **17.09× to 1.7090× gate_B**, still above it. At eps^0 the reductions are 5.05× linear and 8.86× quadrature. Catani eps^-2 |resid|/gate is 0.00360 at unit scale and 0.00358 at top-mass scale. Hard values remain partial.

## Offline verification

Run `PYTHONDONTWRITEBYTECODE=1 python3 -B verify.py` here with Python 3.9 or later. The manifest covers this guide, the results and the verifier. The results pin the producer, review evidence and published sources by SHA-256. The verifier checks embedded priors and compares available sibling files. It evaluates the group A closed Ward remainder by contour projection using the prior topside formula and Born traces, checks the outer Ward sum and triangle poles, and applies the exact D-dimensional metric and longitudinal partner polynomials before comparing coefficients. It checks the independent pairs, allowances, transport, impact ratios and negative controls. It does not rerun the integral solvers or reconstruct the other 429 contributions.

## Identity and disposition

| Display | stable_id | cell | Topology or bubble | Decision |
|---|---|---|---|---|
| D040 | abee8f5975eabd9c2559adc3b37a0e43 | qqbar-two_loop_born-1 | box | release |
| D0140 | 1068e6cf867611fa187b103aa0ec7909 | gg-two_loop_born-1 | box | release |
| D044 | d9e56c9498318744e164080416c66aab | qqbar-two_loop_born-1 | triangle | release |
| D0144 | 8c964f741f4652786b4d062bd4ed12ff | gg-two_loop_born-1 | triangle | release |
| D046 | 501b542387e9d0cad60c2c4ffb8dcea1 | qqbar-two_loop_born-1 | triangle | release |
| D0146 | c90e690592c8378833d3111af91ea157 | gg-two_loop_born-1 | triangle | release |
| D041 | 56a279035d7a6d6e2c4db4e560260ee5 | qqbar-two_loop_born-1 | box | release |
| D0141 | ec79cb24f749d692fcdeb122a6cf3c69 | gg-two_loop_born-1 | box | release |
| D043 | e92aad2763f290924a031643da01c2d1 | qqbar-two_loop_born-1 | triangle | release |
| D0143 | bf154f4859189c8007a731af83d1a51f | gg-two_loop_born-1 | triangle | release |
| D047 | e5633b11ca34b68c1b264982accc7393 | qqbar-two_loop_born-1 | triangle | release |
| D0147 | 2b7be0dc6415dfc0eed4938fcd4eb537 | gg-two_loop_born-1 | triangle | release |
| D0346 | 63b409e9c0dab714c2e3200624757f41 | gg-two_loop_born-0 | ghost loop | release-with-label |
| D0354 | c95fdb865a5ae50c861b1609a1be4461 | gg-two_loop_born-0 | ghost loop | release-with-label |
| D0466 | 5c012e92824408943567052b5df8450d | gg-two_loop_born-1 | light-quark loop | release-with-label |
| D0471 | c1ad002f1bc4368ccd10a33885d9936d | gg-two_loop_born-1 | light-quark loop | release-with-label |
| D0824 | b170de53b67b792cd591dd8d19618c55 | gg-two_loop_born-0 | gluon loop | release-with-label |
| D0838 | 36f06b0857d176e41e49982aad9322b5 | gg-two_loop_born-0 | gluon loop | release-with-label |
| D0352 | 931126b1ac3805a246df749528f4dc3b | gg-two_loop_born-0 | ghost loop | release-with-label |
| D0830 | 8dd5b804c8cb9768e8c85a818dd28531 | gg-two_loop_born-0 | gluon loop | release-with-label |
| D0462 | e69139045c8a9698d1f8a1a408e462b9 | gg-two_loop_born-1 | light-quark loop | release-with-label |
| D0165 | 14f2ed9500b35dbdd8877177afa9f5ca | gg-two_loop_born-1 | light-quark loop | release-with-label |
| D0166 | ba1c82716875b57b61d3dc2b47018df0 | gg-two_loop_born-1 | light-quark loop | release-with-label |
| D0269 | ca598f69ec757f4b3fbfa3ad29645268 | gg-two_loop_born-0 | ghost loop | release-with-label |
| D0270 | 59001093329d6cd19b4082fe5db3f766 | gg-two_loop_born-0 | ghost loop | release-with-label |
| D0559 | 7daf00e768b97eed93da84258ab6a57e | gg-two_loop_born-0 | gluon loop | release-with-label |
| D0560 | 3dd43c84bfae160b1aa83cc8b73feb74 | gg-two_loop_born-0 | gluon loop | release-with-label |
| D0459 | 27701b923d8c374eed939f2666ed4917 | gg-two_loop_born-1 | light-quark loop | release-with-label |
| D0349 | 7784963c3ac08410c74a2f4ad6696401 | gg-two_loop_born-0 | ghost loop | release-with-label |
| D0827 | 8bb950a1ee950dde5ad4e5f1ffd5082f | gg-two_loop_born-0 | gluon loop | release-with-label |
