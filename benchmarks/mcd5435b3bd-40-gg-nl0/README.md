# Mcd5435b3bd gg n_l^0: 40 graphs of gg-two_loop_born-0 (release with label)

Bare single-graph Born interferences of the 40 gg n_l^0 two-loop graphs of the integral family **Mcd5435b3bd** (cell `gg-two_loop_born-0`), at the archived 500 GeV event, orders eps^-4..eps^0 in 4 conventions. All 40 graphs are **released with label** after an independent cross-model review (verdict PASS-WITH-FINDINGS: 0 release, 40 release-with-label, 0 withhold).

- **new_graph_count = 40**: every graph is `not_started` in `gg-two_loop_born-0` on the dashboard at the base revision and none is public elsewhere.
- Dashboard move (to be applied by the dashboard steward, not by this commit): **40 x `not_started -> complete (release with label)`** in cell `gg-two_loop_born-0`.
  - `gg-two_loop_born-0`: **1,332 -> 1,372 / 3,313**
  - public two-loop coverage: **2,188 -> 2,228 / 4,482 (49.7%)**
  - family Mcd5435b3bd: **16 + 40 = 56 / 56 (100.0%) closed** (the 16 `gg-two_loop_born-1` graphs are public in `benchmarks/mcd5435b3bd-16-gg-nl1/`); D0937 and D0939 are untouched.
- Key: the composite **(stable_id, gg-two_loop_born-0)**. Display names are not unique across cells (see Identity).

Producer: Claude Opus 5.5. Independent reviewer: Gemini 4 Neon. Release steward: Claude Opus 5.5.

## Release labels (verbatim, all 5 apply to every graph)

- 1 GAUGE-DEPENDENT: bare Born interference of a single Feynman-gauge two-loop gg -> t tbar H (n_l^0) graph (not gauge invariant, not a physical observable on its own); g_s = y_t = 1, summed over the 16 helicities and colours, no averaging.

- 2 SINGLE POINT: archived 500 GeV event only with fixed binary64 external kinematics (m_t = binary64(173.3) = 3048725841497293/17592186044416 GeV); bounds exclude upstream kinematic rounding. Orders eps^-4..eps^0 (8 graphs have nonzero eps^-4; 32 have exact zero eps^-4; 4 graphs D1879, D1890, D1921, D1932 have compatible-with-zero eps^-3 poles); 4 conventions raw/exp x (mu = m_t, mu^2 = 1 GeV^2); value_n = 2 Im S_n / [(16 pi^2)^2 m_t] GeV^-2.

- 3 UNCERTAINTY MODEL: published bound = max(uncertainty_pre_floor, 2.00e-15 x |value|), where uncertainty_pre_floor is the linear worst-case propagation of the two-route 224-bit AMFlow bank50-amflow master errors plus 512-bit rounding bound (not a confidence interval). Floor-dominated on all 656 genuinely nonzero entries (max published U/M = 2.00e-15). Pre-floor relative bound reaches 1.231e-19 (D0207, exp|mu=m_t, eps^0; max abs 1.384e-24 GeV^-2 on D0859) and omits a transport zero-threshold systematic (thr 1e-25 vs 1e-40) of up to 8.56e-24 relative (2.09e-29 GeV^-2, up to 0.545x of u_pre, 0/800 exceed u_pre). The published 2.00e-15 floor covers u_pre + threshold systematic + independent 400-bit E_sym shift + arc015-vs-arc03 difference by >= 1.625e4x on every nonzero entry. On the 16 compatible-with-zero eps^-3 entries (D1879, D1890, D1921, D1932), published_uncertainty equals u_pre (5.16e-36..9.20e-36 GeV^-2), covering the numerical residual from zero by >= 12.6x. Bank eps^3 of 00201111 and 01011111 never enters any entry (max master order needed <= 2 everywhere).

- 4 EXACT INPUTS: exact rational Born-projected numerators over Q(i)(eps) (38 from prior verified Mcd5435b3bd gg-two_loop_born-0 builds + 2 newly built D0860, D0859; independently cross-checked against unpatched P network at 2 fresh primes + C2 binary64 helicity + exact Born Ward); exact Q(eps) IBP tables onto the 50 masters across all 4 charts (3,211 reused verbatim from verified n_l^1 tables + 4 new words/chart independently verified against exact k-subloop IBP linear relations on 3 fresh primes); exact rational master coefficients R_r(eps) verified on a fresh prime across all 40 graphs and contracted at 512-bit / 664-bit precision against public af9c6947 bank50-amflow/.

- 5 IDENTITY: key strictly by composite (stable_id, cell) with cell = gg-two_loop_born-0; display names are NOT unique across cells. Three display names (D0853, D0859, D0860) also name distinct already-complete graphs in gg-two_loop_born-1 with disjoint stable_ids. Adds +40 new graphs (2,188 -> 2,228 / 4,482), closing 16 + 40 = 56/56 (100%) of family Mcd5435b3bd; D0937 and D0939 remain untouched and open.

## Disclosures behind the labels

Recomputed by `verify.py` from the shipped data unless marked as attested by the independent review:

- eps^-4: 8 graphs nonzero (D0817, D0818, D0836, D0853, D0859, D0860, D0878, D0895); 32 graphs exactly 0 (128 exact-zero entries over the 4 conventions).
- eps^-3 compatible with zero: the 4 crossed copies of one box topology, D1879, D1890, D1921, D1932, x 4 conventions = 16 entries: |value| = 3.85e-37..6.59e-37 GeV^-2 <= 0.0795 x u_pre (u_pre = 5.16e-36..9.20e-36 GeV^-2, published uncertainty = u_pre there, covering the residual from zero by >= 12.6x). With the independent 400-bit masters the residual drops to ~5.6e-44 GeV^-2 (attested by the review): mathematical zeros.
- Uncertainty model: published `u_abs = max(u_pre, 2.00e-15 x |value|)`. (a) 162 of 656 genuinely nonzero entries (178 counting the 16 compatible-with-zero eps^-3 entries) exceed the producer's 1e-22 pre-floor relative target; worst 1.231e-19 relative (D0207, exp|mu=m_t, eps^0); largest absolute pre-floor bound 1.3842e-24 GeV^-2 (D0859, raw|mu^2=1GeV^2, eps^0).
  (b) Attested by the review: moving the transport zero threshold from 1e-25 to 1e-40 shifts nonzero values by up to 8.563e-24 relative (0.545x u_pre, not budgeted in u_pre; worst D0860 exp|mu=m_t eps^-1), covered >= 2.336e+08x by the 2.00e-15 floor; at threshold 1e-40 a spurious 1.100e-33 GeV^-2 residual appears on exact-zero eps^-4 entries.
  (c) On all 656 nonzero entries the 2.00e-15 floor dominates and covers u_pre plus all systematics by >= 1.6246e+04x (attested).
  (d) The threshold-sensitive eps^3 orders of masters 00201111 and 01011111 never enter: every one of the 800 entries depends on them by exactly 0.0 GeV^-2 (the highest master order needed anywhere is eps^2; `verify.py` deletes those orders and re-contracts all 40 graphs exactly).
- Exact inputs: exact rational numerators (fresh-prime verified; colour pivot 2 carries 100%, pivots 0 and 1 are identically 0), exact 4-chart IBP tables (3,215 words per chart, fresh-prime verified, 0 mismatches), certified 29-digit masters `benchmarks/mcd5435b3bd-amflow-precision-upgrade/bank50-amflow/` (release commit af9c6947).

## Identity

Every graph is keyed by **(stable_id, gg-two_loop_born-0)**. Three display names of this package also name *different*, already complete graphs of `gg-two_loop_born-1`; the stable_ids are disjoint:

| display name | this package (gg-two_loop_born-0) | other graph (gg-two_loop_born-1) |
|---|---|---|
| D0853 | `874c7461518379c8b72110d22ffe9a1d` | `6e19b1dd1f84c14d29c63147c47b9530` |
| D0859 | `078e33a5231d4906152393523a1a7973` | `f7df72ad5b5ce5755304e8e4c8ed74d8` |
| D0860 | `03f1b67272c6b7f876d315c5c630949d` | `7cc9374e62b9a9279bb32334b03af3e2` |

## The 40 graphs

| # | display name | stable_id (cell gg-two_loop_born-0) | chart | lines | eps^-4 | note |
|---|---|---|---|---|---|---|
| 1 | D0178 | `a527e232c3ba7358f6f16b02ae4f1b99` | fam_beam | 8 | 0 | eps^-4 exactly 0 |
| 2 | D0179 | `3549633e980c4e226add49b0f9fd1abb` | fam_beam_heavy | 8 | 0 | eps^-4 exactly 0 |
| 3 | D0180 | `90320f90b721a24807234adb24502729` | fam_beam | 8 | 0 | eps^-4 exactly 0 |
| 4 | D0181 | `ee994183fdfd0f1267b1bea9ded2154b` | fam_beam_heavy | 8 | 0 | eps^-4 exactly 0 |
| 5 | D0187 | `433d6381112be342086ce0f464bcfc13` | fam_beam | 7 | 0 | eps^-4 exactly 0 |
| 6 | D0193 | `dfa01326c9c1a7b2f0a69f772deb80e3` | fam_beam | 7 | 0 | eps^-4 exactly 0 |
| 7 | D0201 | `6f5130b1148649fe56c8cff8e81b37c3` | fam_beam_heavy | 7 | 0 | eps^-4 exactly 0 |
| 8 | D0204 | `c8fd2b5f67a63e2e8697df13fe334ed3` | fam_beam_heavy | 7 | 0 | eps^-4 exactly 0 |
| 9 | D0206 | `6fec95580431d15a6dbfaf02733b78cf` | fam_id | 8 | 0 | eps^-4 exactly 0 |
| 10 | D0207 | `295bbc04f3804364d672ea37a41191b1` | fam_heavy | 8 | 0 | eps^-4 exactly 0 |
| 11 | D0208 | `3e75ed3f7fb02b9afc911d52d7ca580f` | fam_id | 8 | 0 | eps^-4 exactly 0 |
| 12 | D0209 | `073c3de1f26511a41a6b3cf7066ea5f1` | fam_heavy | 8 | 0 | eps^-4 exactly 0 |
| 13 | D0215 | `5b89b74ba54ba45c63b8460d2870e651` | fam_id | 7 | 0 | eps^-4 exactly 0 |
| 14 | D0221 | `9a4288b8e25f809cdc35b06f2c6d6c91` | fam_id | 7 | 0 | eps^-4 exactly 0 |
| 15 | D0229 | `7f9a09898ba177b07e371d7af5a77d31` | fam_heavy | 7 | 0 | eps^-4 exactly 0 |
| 16 | D0232 | `5d6ad8200e8456f029121ce81a9d0071` | fam_heavy | 7 | 0 | eps^-4 exactly 0 |
| 17 | D0817 | `5c9306a2683208f8bb31ad9d84e3be39` | fam_beam_heavy | 8 | nonzero | nonzero eps^-4 |
| 18 | D0818 | `02c628b5ca4d4bf27aa676cf5da4bedb` | fam_beam | 8 | nonzero | nonzero eps^-4 |
| 19 | D0836 | `fb33f2e64dedeed48aea63b6cfa6a9cd` | fam_beam | 7 | nonzero | nonzero eps^-4 |
| 20 | D0853 | `874c7461518379c8b72110d22ffe9a1d` | fam_beam_heavy | 7 | nonzero | nonzero eps^-4; display name also names a different, already complete gg-two_loop_born-1 graph (stable_id 6e19b1dd1f84c14d29c63147c47b9530): key by (stable_id, cell) |
| 21 | D0859 | `078e33a5231d4906152393523a1a7973` | fam_heavy | 8 | nonzero | nonzero eps^-4; display name also names a different, already complete gg-two_loop_born-1 graph (stable_id f7df72ad5b5ce5755304e8e4c8ed74d8): key by (stable_id, cell); exact numerator newly built in this batch (38 of 40 reuse verified prior builds) |
| 22 | D0860 | `03f1b67272c6b7f876d315c5c630949d` | fam_id | 8 | nonzero | nonzero eps^-4; display name also names a different, already complete gg-two_loop_born-1 graph (stable_id 7cc9374e62b9a9279bb32334b03af3e2): key by (stable_id, cell); exact numerator newly built in this batch (38 of 40 reuse verified prior builds) |
| 23 | D0878 | `eb4818bfd18c92622b6e45f5b550e0f7` | fam_id | 7 | nonzero | nonzero eps^-4 |
| 24 | D0895 | `a29560c99ef9701e737b0b4aa8fe4867` | fam_heavy | 7 | nonzero | nonzero eps^-4 |
| 25 | D1864 | `1e86aa48a275a3bdd41efc872dbb0cd6` | fam_beam | 7 | 0 | eps^-4 exactly 0 |
| 26 | D1865 | `d6aff2ded1dfd071a436a78669e1aa76` | fam_beam_heavy | 7 | 0 | eps^-4 exactly 0 |
| 27 | D1866 | `8c2dce964958527f5d58b96258c9cc60` | fam_beam | 7 | 0 | eps^-4 exactly 0 |
| 28 | D1867 | `e35668c0d65b39b3dedf7282315715e0` | fam_beam_heavy | 7 | 0 | eps^-4 exactly 0 |
| 29 | D1873 | `fdabd9ca351a079d6dd85f2107a3dd06` | fam_beam | 6 | 0 | eps^-4 exactly 0 |
| 30 | D1879 | `59f4df2b7c84c847340cf7221c39cfb0` | fam_beam | 6 | 0 | eps^-4 exactly 0; eps^-3 compatible with zero in all 4 conventions (one of 4 crossed copies of one box topology; published uncertainty = u_pre there) |
| 31 | D1887 | `50d5dfc06a264ba751242de734aebf70` | fam_beam_heavy | 6 | 0 | eps^-4 exactly 0 |
| 32 | D1890 | `0f405e34780b68e9681f7a4642402312` | fam_beam_heavy | 6 | 0 | eps^-4 exactly 0; eps^-3 compatible with zero in all 4 conventions (one of 4 crossed copies of one box topology; published uncertainty = u_pre there) |
| 33 | D1906 | `8a2e55a40713060974b1d6b0cb0a58b2` | fam_id | 7 | 0 | eps^-4 exactly 0 |
| 34 | D1907 | `be1720db4e8e694d2236f0d8a4f99c42` | fam_heavy | 7 | 0 | eps^-4 exactly 0 |
| 35 | D1908 | `7f5a10aa98ae723b11d54d2e3e46ec6c` | fam_id | 7 | 0 | eps^-4 exactly 0 |
| 36 | D1909 | `7577b544d07324cf1104c7858734843c` | fam_heavy | 7 | 0 | eps^-4 exactly 0 |
| 37 | D1915 | `2d9215e15e3df8a9642e34829b8c3002` | fam_id | 6 | 0 | eps^-4 exactly 0 |
| 38 | D1921 | `dd72864e3bf12983f3b77f7eddf8242c` | fam_id | 6 | 0 | eps^-4 exactly 0; eps^-3 compatible with zero in all 4 conventions (one of 4 crossed copies of one box topology; published uncertainty = u_pre there) |
| 39 | D1929 | `4e0bbf6e7996932325db2da7a2caed0c` | fam_heavy | 6 | 0 | eps^-4 exactly 0 |
| 40 | D1932 | `fd046c9c47b48105b45ff554f216acae` | fam_heavy | 6 | 0 | eps^-4 exactly 0; eps^-3 compatible with zero in all 4 conventions (one of 4 crossed copies of one box topology; published uncertainty = u_pre there) |

## Conventions

- Point: archived 500 GeV event, m_t = binary64(173.3) = 3048725841497293/17592186044416 GeV.
- Masters: bank50-amflow (29-digit two-route 224-bit Wasow AMFlow), d^Dk/(i pi^(D/2)) per loop, m_t^2 = 1, D = 4 - 2 eps; public bank: fixtures/masters-bank.json.gz (byte-exact copy of the af9c6947 bank50-amflow files).
- Values: value_n = 2 Im S_n / [(16 pi^2)^2 m_t] GeV^-2 of variant(eps) = exp(c eps) S(eps); c = 0 (raw|mu=m_t), 2 gamma_E (exp|mu=m_t), L = 2 ln(1/m_t^2) (raw|mu^2=1GeV^2), 2 gamma_E + L (exp|mu^2=1GeV^2); second component -2 Re S_n / [..].
- Uncertainties: uncertainty_pre_floor = linear propagation of the bank master errors + 512-bit rounding bound; published_uncertainty = max(pre-floor, 2.00e-15 x |value|).
- Coefficients: each `fixtures/coefficients/<stable_id>.json.gz` is the producer's exact coefficient file, byte for byte (sha256 of the decompressed bytes pinned in `manifest.json` and `verify.py`): R_r(eps) as exact rational functions over Q (all real parts 0) with their exact Laurent expansions through the order each master needs; the integrand coefficient of master r is R_r / m_t.

## Files

| file | content |
|---|---|
| `README.md` | this file |
| `results.json` | 800 entries per convention block (value, second component, pre-floor and published uncertainty, compatible-with-zero flag), labels, disclosures, dispositions |
| `identity.json` | composite keys, dashboard snapshot at the base revision, the 3 display-name clashes, 56/56 family closure |
| `manifest.json` | models, pinned input hashes (milestones, producer results, bank, 40 coefficient files), counts |
| `catalogue_entries.json` | source rows and the 40 status moves for the dashboard steward |
| `verification_summary.json` | output of `verify.py` (checks and negative controls), regenerated byte for byte |
| `fixtures/coefficients/` | 40 exact coefficient files (gzip) |
| `fixtures/masters-bank.json.gz` | byte-exact copy of the 4 public bank50-amflow files, so the verifier runs standalone |
| `fixtures/release-table.json` | per-graph decision, review columns and notes |
| `verify.py` | standard-library verifier |
| `MANIFEST.sha256` | sha256 of every file except itself and verification_summary.json |

## Verify

```
python3 -B verify.py
```

Standard library only, offline, about one CPU-minute or less. It re-derives the Laurent expansion of every exact rational coefficient, re-contracts all 40 graphs x 4 charts' masters exactly over Q(i), compares the 800 entries with `results.json` (<= 1e-35 relative), checks the 4 convention transforms (<= 1e-50), the master bound and the published uncertainty rule, recomputes every quantitative disclosure, deletes the eps^3 orders of 00201111 and 01011111 (shift exactly 0), checks identity, counts, labels, catalogue rows, MANIFEST.sha256 and the privacy of every file, and runs 33 negative controls. When `benchmarks/mcd5435b3bd-amflow-precision-upgrade/` and `benchmarks/mcd5435b3bd-16-gg-nl1/` are present it also checks the bank byte for byte and 0 key overlap with the 16 gg-two_loop_born-1 graphs (16 + 40 = 56/56).
