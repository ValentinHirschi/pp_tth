# WP6 pentagons at 500 GeV — 160-bit Wasow AMFlow precision upgrade

**Zero new graphs · 14 hosts · 42 release-with-label · 0 withheld · 2,520 coefficients**

All 42/42 WP6 pentagons were already public in benchmarks/gg-wp6-pentagons-batchA/ and benchmarks/gg-wp6-pentagons-batchB/. This upgrade adds 0 new graphs (2,188 / 4,482 unchanged). The 14 gg n_l^1 light-quark hosts and 28 gg n_l^0 ghost/gluon partners reach 15-digit certified two-route numerical precision for the fixed inputs, roughly 10^9–10^10× tighter. All 17/21 former NOT PRODUCTION graphs from the initial Batch A evaluation now have U/M <= 3.50e-15.

This package covers only the archived500 event (√s = 500 GeV, m_t = 173.3 GeV) for two-loop gg → t t̄ H. The precision statement refers to the maximum absolute uncertainty divided by the largest coefficient in the same chart and part. The graph-by-graph improvement ranges from 9.80e8× to 3.39e10×. Tiny coefficients can have much larger relative errors.

## Failed or unmet first

- Batch A exceeded its local CPU budget by +295.7 s (7,495.7 s recorded against 7,200 s). The superseded 512-bit run spent 3,531.17 s before exposing a resonant logarithm. Two interrupted exploratory runs were outside the ledger. The 160-bit production run took 3,848.3 s.
- One line was appended after hashing the Batch A CPU ledger. The first 66 of 67 lines match the pinned digest. All numerical deliverable pins match.
- Both batches passed G1–G5 and NC1–NC4. Batch A missed the optional 1e-15 master agreement stretch target (1.0314e-15). Its 160-bit Frobenius residual threshold was revised from 1e-100 to 1e-25.
- All 144 top-adjacent longitudinal eps^-3 residues exclude zero under u_abs_producer. Published u_abs = max(u_abs_producer, |value|) there. The pre-floor estimate misses 493/2,520 serialized comparisons and 449/2,520 value_30d comparisons. Published u_abs covers 2,520/2,520 (100%) for the fixed exports.
- The review used independent IBP spot checks and exhaustive stored Laurent re-expansion. It shared prior reductions, binary64 inputs and numerator exports. Numerator verification comes from prior audits. D0481 retains the longitudinal pentagon f64 round-off qualification (weight 2.98e-13, effect < 1e-12 M).
- The original 441-graph sums, uncertainty totals and Catani prediction are inherited. All 14 WP6 hosts were independently re-extracted from public files for replacement. The double-pole central residual passes at both scales but propagated uncertainty exceeds the gate. D0937 = D0939 remain open, never imputed.

## Numerical evidence

Gemini 4 Neon evaluated two 160-bit (48-digit) pure-Rust Wasow Matrix Frobenius one-loop AMFlow η-DE routes using MPFR/MPC and injection weights (1,1,1,1,1) and (2,2,2,2,1). GPT 6.3 Astra independently solved the system in pure Rust at 256 bits with two new injection vectors (1,1,1,1,1+2^-18) and (1,1,1,1,1-3*2^-18).

For Batch A and Batch B respectively, max |S - P|/M_cell = 3.69e-16 and 2.44e-16, and max combined 3u pull = 0.1112 and 0.1123 (rounded).

| Batch | Coefficients | Pre-floor misses | Structural allowances | Max producer U/M | Max published U/M | Max change / prior u |
|---|---:|---:|---:|---:|---:|---:|
| A | 1,260 | 387 | 60 | 2.496e-15 | 3.49940e-15 | 0.03410 |
| B | 1,260 | 106 | 84 | 2.586e-15 | 2.61595e-15 | 0.23064 |

The published ceilings are `<= 3.50e-15` for Batch A and `<= 2.62e-15` for Batch B. The original Batch A grades predate the public release. The 17 initial misses exclude D0261, D0480, D0368 and D0858. All 42 graphs now have the same review decision.

The producer integrated the one-loop auxiliary-mass differential equations with logarithmic endpoint terms. The 256-bit review used direct simplex moments, projected IBP Taylor transport and endpoint extrapolation. It froze both solutions before numerical comparison. Across 282 masters, the review also checked stored Laurent expansions and sampled independent identities (20,152 IBP components and 5,640 dimension shifts, zero mismatches). The verdict was **PASS-WITH-FINDINGS**.

### Earlier independent numerator checks

- Batch A passed for 21/21 graphs at D_s=6..9 over 504 rows. The host-normalized residual was <= 1.07e-12 and the global residual was 1.113e-12.
- Batch B passed with findings for 21/21 mapped graphs at D_s=6..9. The maximum was 9.53e-11 rounded (9.532348904714304e-11). The D0481 qualification applies to its entire triplet.

## Using the coefficients

Join on `(stable_id, cell)`. Light-quark hosts use `gg-two_loop_born-1` and both partner species use `gg-two_loop_born-0`. Each graph contains four archived charts (two scales and two conventions), three parts (graph, metric and longitudinal) and five Laurent orders (`eps^-4` through `eps^0`). Each complex pair is [real, imaginary] in GeV^-2. The graph is the sum of its metric and longitudinal parts. The conventions in `results.json` give the exponential transport factors and the partner identities.

- `value` and `route2_value` store the two producer routes. The 30 decimal digits in `value_30d` are serialization precision only. `review_value` and `review_alt` store the independent routes. `prior_value` and `prior_u_abs` preserve the comparison against public WP6.
- `u_abs_pre_floor = max(delta1, delta2, abs_r1_minus_r2)` uses the difference before serialization and propagated threefold route convergence estimates. Then `u_abs_producer = u_abs_pre_floor + 2e-15 * |value|`. The independent uncertainty is `u_S = 3 |S - alt| + 1e-30 M_cell`. The review pull divides the discrepancy by `3 (u_abs_producer + u_S)`.
- Use `u_abs` for the published uncertainty. It includes the structural allowance on 144 coefficients. In each chart and part, `M_cell = max |value|` and `U_abs = max u_abs` across the five orders. The names ending in `_producer` retain the original numerical estimates.
- All 504 fourth poles are consistent with zero. The D0153 and D0154 triplets have 24 physical longitudinal third poles from a massless-corner triangle. Their analytic values are retained. All other longitudinal third poles vanish structurally. The small residuals are preserved.

## Impact on the 441-graph Catani sum

The update replaces only the 14 light-quark hosts in the archived gg n_l^1 sum (441/443). It starts from WP5 `50829e8c` plus WP4 Top-5 `4a7be557`. The gate is 1.1008155092304398e-13 GeV^-2. The table uses exp charts, absolute component residuals and linear uncertainty propagation. Values are rounded.

| Scale | Order | u_abs_441 / gate before → after | Abs. Re / gate | Abs. Im / gate |
|---|---|---:|---:|---:|
| mu^2 = 1 GeV^2 | eps^-2 | 92.90× → 25.20× | 0.00775 → 0.00425 | 0.01846 → 0.01738 |
| mu^2 = 1 GeV^2 | eps^-1 | 1,251× → 76.26× | — | — |
| mu = m_t | eps^-2 | 25.92× → 7.818× | 0.00768 → 0.00418 | 0.01886 → 0.01778 |
| mu = m_t | eps^-1 | 477.3× → 113.9× | — | — |

The blind prediction for `D0937 + D0939` at `eps^-1` is the negative residual of the 441 graphs.

- At mu^2 = 1 GeV^2 it is `(1.1862559161e-7, 3.5021244337e-7) ± 8.394e-12 GeV^-2`.
- At mu = m_t it is `(1.1862560118e-7, 3.5021240345e-7) ± 1.253e-11 GeV^-2`.

**Zero WP6 graphs remain among the top ten uncertainty drivers** at either scale for either pole in the independently ranked 104-candidate pool. The review did not rerank the rest of the baseline. Full before and after values for all four poles, driver lists and comparison tolerances appear under `catani_441`.

## Graph inventory and verbatim review labels

Every row is `release-with-label`. The final column links each graph to the full disclosure below. In these verbatim quotations, the reviewer refers to the original numerical uncertainty as `u_abs`. In this package that quantity is `u_abs_producer`. The requested field renames and structural allowances are applied.

| Batch | Host | Graph | Loop | Stable ID | Prior U/M | Published U/M | Label |
|---|---|---|---|---|---:|---:|---|
| A | D0149 | D0149 | light-quark loop | `1106230febcc12ed3098ae229c0dc1e2` | 2.3597e-06 | 2.1657e-15 | 1 |
| A | D0149 | D0261 | ghost loop | `01ac29f517fa603fead0a50a705c9760` | 2.1220e-06 | 2.1657e-15 | 1 |
| A | D0149 | D0535 | gluon loop | `d15368aea552c505408eee8aef62baaa` | 2.2904e-06 | 2.1766e-15 | 1 |
| A | D0150 | D0150 | light-quark loop | `8b385f48cc62905df1ef36ca09f7e21a` | 6.6246e-06 | 2.1352e-15 | 1 |
| A | D0150 | D0259 | ghost loop | `eb4a198b385367f31be89fd5f70defa0` | 5.8512e-06 | 2.1695e-15 | 1 |
| A | D0150 | D0533 | gluon loop | `47a05f4398bc2c2fc88f58cbe536ba00` | 6.5417e-06 | 2.1493e-15 | 1 |
| A | D0151 | D0151 | light-quark loop | `ab17a7b21ae77a03b72ba408aaccf87c` | 1.0872e-05 | 2.1610e-15 | 1 |
| A | D0151 | D0262 | ghost loop | `1158a08bcd8420490387a72e161c7932` | 9.9993e-06 | 2.1783e-15 | 1 |
| A | D0151 | D0536 | gluon loop | `4c05a465a508f4673e2af82e12f0f224` | 1.0958e-05 | 2.1721e-15 | 1 |
| A | D0152 | D0152 | light-quark loop | `072351f5a40f93931ffe741b058554a4` | 3.5845e-06 | 3.4614e-15 | 1 |
| A | D0152 | D0260 | ghost loop | `b58e6097a1aabb195aab3394dc8098ce` | 3.5281e-06 | 3.4614e-15 | 1 |
| A | D0152 | D0534 | gluon loop | `bc710dcc9175d095db53e98f33a17f3e` | 3.6067e-06 | 3.4994e-15 | 1 |
| A | D0153 | D0153 | light-quark loop | `b4c7e861133c509f345aacad9daae29c` | 3.3683e-05 | 2.3110e-15 | 2 |
| A | D0153 | D0257 | ghost loop | `eb248d2860ebaa7d3680e52f6220af5a` | 2.5366e-05 | 2.3135e-15 | 2 |
| A | D0153 | D0531 | gluon loop | `3b0832375e19634f1c49731648ce7ad0` | 3.1069e-05 | 2.3114e-15 | 2 |
| A | D0154 | D0154 | light-quark loop | `1ade8bed5af0d3add8148815fb685a82` | 1.0510e-05 | 2.2982e-15 | 2 |
| A | D0154 | D0258 | ghost loop | `3e39fd5a269ef3737964e1b15f806298` | 8.1342e-06 | 2.3009e-15 | 2 |
| A | D0154 | D0532 | gluon loop | `90c39c5a8eb3f93d4cca76ce021a4b56` | 9.8553e-06 | 2.2987e-15 | 2 |
| A | D0480 | D0480 | light-quark loop | `316224072e6287a242f7e930d353bfbb` | 8.1418e-05 | 2.4029e-15 | 1 |
| A | D0480 | D0368 | ghost loop | `57a22f2eaba829d88d24202e6c37db3d` | 4.4253e-05 | 2.4956e-15 | 1 |
| A | D0480 | D0858 | gluon loop | `4648038ac0c5a786c3e9be28b68a1c43` | 6.4302e-05 | 2.4451e-15 | 1 |
| B | D0451 | D0451 | light-quark loop | `accfbc3048303e8640a038853e29de97` | 2.4314e-05 | 2.4301e-15 | 3 |
| B | D0451 | D0339 | ghost loop | `301fd2c60be47438842957c370e4b1a1` | 1.5834e-05 | 2.5860e-15 | 3 |
| B | D0451 | D0815 | gluon loop | `e8348637bc24ba969a2e460119055e2f` | 2.2813e-05 | 2.4721e-15 | 3 |
| B | D0452 | D0452 | light-quark loop | `b2189f59214e1d40dc21a344db7bcb99` | 5.0623e-05 | 2.6160e-15 | 3 |
| B | D0452 | D0340 | ghost loop | `7855f911e39ec28233406315f283fc43` | 2.4007e-05 | 2.6160e-15 | 3 |
| B | D0452 | D0816 | gluon loop | `932d5614ceced4107ad627230a24c291` | 3.6252e-05 | 2.3843e-15 | 3 |
| B | D0453 | D0453 | light-quark loop | `a6869b447ad7f2b2837d705637deaa1b` | 5.9145e-05 | 2.3177e-15 | 3 |
| B | D0453 | D0337 | ghost loop | `ae39769bb96ea1321be3024911c089bf` | 3.6393e-05 | 2.3938e-15 | 3 |
| B | D0453 | D0813 | gluon loop | `bb7d42b402d8cc2aaab17b01b62be623` | 4.9597e-05 | 2.3517e-15 | 3 |
| B | D0454 | D0454 | light-quark loop | `cf4d0344b52a931c893e23ed6f24293d` | 1.7869e-05 | 2.4117e-15 | 3 |
| B | D0454 | D0338 | ghost loop | `d6ffde9bf3c1419c4649db6e6d663b21` | 1.1725e-05 | 2.5170e-15 | 3 |
| B | D0454 | D0814 | gluon loop | `e1d5806c1d395ab44b75ec43b1248685` | 1.6628e-05 | 2.4518e-15 | 3 |
| B | D0479 | D0479 | light-quark loop | `a140a2fb5a10acd8cf0c0a8287a5c099` | 3.6340e-05 | 2.3839e-15 | 3 |
| B | D0479 | D0367 | ghost loop | `f89c791a311ef31e87636c9734f25c1b` | 1.9239e-05 | 2.4751e-15 | 3 |
| B | D0479 | D0857 | gluon loop | `e6b1e029dceb73ec14d2b2d634ead1a1` | 3.6491e-05 | 2.4214e-15 | 3 |
| B | D0481 | D0481 | light-quark loop | `a98951a565d8ed049989dda75bee894d` | 3.5983e-05 | 2.3359e-15 | 4 |
| B | D0481 | D0365 | ghost loop | `a027fcf0c6e78d706f97bed0a0059291` | 2.2261e-05 | 2.4345e-15 | 4 |
| B | D0481 | D0855 | gluon loop | `5354c363d746f928489eae94c752b6ed` | 2.9623e-05 | 2.3683e-15 | 4 |
| B | D0482 | D0482 | light-quark loop | `0a6fa5477111039e54028bee8f7cc2bf` | 6.4133e-05 | 2.3816e-15 | 3 |
| B | D0482 | D0366 | ghost loop | `82816b882a96bb5a64719414c18a0f73` | 2.9656e-05 | 2.5083e-15 | 3 |
| B | D0482 | D0856 | gluon loop | `b1b7fdaea52402f26e44038f83b69bdf` | 6.0036e-05 | 2.4176e-15 | 3 |

### Label 1

> Archived 500 GeV only. Bare Feynman-gauge graph with gauge-dependent longitudinal part. This replaces an existing WP6 result. Two 160-bit MPFR/MPC Wasow AMFlow routes share the prior reduction, binary64 kinematics and numerator exports. The shipped u_abs includes a 2e-15 times |value| allowance and measures numerical agreement for those inputs only. It does not bound errors in the shared inputs. Use pre_floor instead of exact512 in all uncertainty field names. The pre-floor estimate alone is insufficient. The fourth pole is structurally zero. Prior independent numerator review passed. The top-adjacent longitudinal third pole is structurally zero. Its small exported residue lies outside u_abs. Keep the original value for traceability and publish a separate structural allowance max(u_abs, |value|) on this coefficient.

### Label 2

> Archived 500 GeV only. Bare Feynman-gauge graph with gauge-dependent longitudinal part. This replaces an existing WP6 result. Two 160-bit MPFR/MPC Wasow AMFlow routes share the prior reduction, binary64 kinematics and numerator exports. The shipped u_abs includes a 2e-15 times |value| allowance and measures numerical agreement for those inputs only. It does not bound errors in the shared inputs. Use pre_floor instead of exact512 in all uncertainty field names. The pre-floor estimate alone is insufficient. The fourth pole is structurally zero. Prior independent numerator review passed. The nonzero longitudinal third pole comes from the massless-corner triangle and must be retained.

### Label 3

> Archived 500 GeV only. Bare Feynman-gauge graph with gauge-dependent longitudinal part. This replaces an existing WP6 result. Two 160-bit MPFR/MPC Wasow AMFlow routes share the prior reduction, binary64 kinematics and numerator exports. The shipped u_abs includes a 2e-15 times |value| allowance and measures numerical agreement for those inputs only. It does not bound errors in the shared inputs. Use pre_floor instead of exact512 in all uncertainty field names. The pre-floor estimate alone is insufficient. The fourth pole is structurally zero. Prior independent numerator review passed with findings. The top-adjacent longitudinal third pole is structurally zero. Its small exported residue lies outside u_abs. Keep the original value for traceability and publish a separate structural allowance max(u_abs, |value|) on this coefficient.

### Label 4

> Archived 500 GeV only. Bare Feynman-gauge graph with gauge-dependent longitudinal part. This replaces an existing WP6 result. Two 160-bit MPFR/MPC Wasow AMFlow routes share the prior reduction, binary64 kinematics and numerator exports. The shipped u_abs includes a 2e-15 times |value| allowance and measures numerical agreement for those inputs only. It does not bound errors in the shared inputs. Use pre_floor instead of exact512 in all uncertainty field names. The pre-floor estimate alone is insufficient. The fourth pole is structurally zero. Prior independent numerator review passed with findings. The top-adjacent longitudinal third pole is structurally zero. Its small exported residue lies outside u_abs. Keep the original value for traceability and publish a separate structural allowance max(u_abs, |value|) on this coefficient. The D0481 longitudinal pentagon weight of 2.98e-13 is attributed to binary64 numerator round-off. The prior review estimated an effect below 1e-12 M.

## Offline verification

Run from this package directory with Python 3.9 or newer.

```sh
PYTHONDONTWRITEBYTECODE=1 python3 -B verify.py
```

The standard-library verifier reads only local files. It checks the manifest, release pins, labels, graph identities, chart and partner identities, uncertainty formulas, old and independent comparisons, and the signed 14-host replacement. It reconstructs the blind SHA-256 including the D0153 control assemblies. It tests 33 in-memory mutations. Standalone runs use embedded prior coefficients. When sibling public packages are present it also checks their hashes and matches both prior WP6 datasets entry by entry. It does not rerun the integrators or rebuild the inherited 441-graph baseline.

## Input pins

Base commit `4a7be5578d804099606d195270341ffa4fdd001d`. The machine-readable pins include the public package hashes and original Batch A milestone.

| Source | File SHA-256 | Content SHA-256 |
|---|---|---|
| Batch A milestone | `d0cc952847130e0fc386c35c6fc7b7060188242cfb307c0308506710f81a845c` | `080528607774df64b3926971f537a3415be9e713578f778f9d43673d0abd4db3` |
| Batch A results | `48978cd2bf586ada855155d8bc74bcb3daffec4b1269bc855dc5ff2bdb4e0bf1` | — |
| Batch B milestone | `c0dfb53e26130191c19b8df1d9a2801cb97d1512ea31e765a418acd02753a4c6` | `6287f3d9b7accbec6ab44195f9c6a7b09e6827a2a7e35fa39df70d8fd2b20763` |
| Batch B results | `d161805836c7504ad4cde7d84d65803cd4ac4d741447220d51d75b0e5abe3f42` | — |
| Independent milestone | `82fb323a8cc6e5a4c08c31be8dc0232bec728e4c402dfd8d7ef53604b4d145f7` | `fe24e9038332ad80f47649e89c908a0653d9017c891ee792d0448f53e353db1d` |
| Blind calculation | `02bb448437531e59bd18a7a9978c23bd633446b9d1acf0bdd46b771e9c96d8e8` | — |
