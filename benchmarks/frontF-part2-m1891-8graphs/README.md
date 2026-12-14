# Front F part 2: 8 M1891882c8a shared-pole two-loop graphs with a certified pole-partner allow-list (release with label)

Bare single-graph full SU(3) Born interferences of **8** two-loop n_l^0 gg graphs of the integral family **M1891882c8a** (6 lines; D3382, D3413 in chart FamId, D3397, D3412 in FamBeam, D3425, D3475 in FamHeavy, D3448, D3471 in FamBeamHeavy; cell `gg-two_loop_born-0`) at the archived 500 GeV event, orders eps^-8..eps^+1 in 4 charts (raw and exp measure x mu = m_t and mu^2 = 1 GeV^2; eps^-8..eps^-3 are numerical zeros). Produced HEPKit-only (RustRed, compact+bank4 RustFlow with exact Symanzik master reuse, hkc) by **Claude Opus 5.5**, independently certified by **GPT 6.3 Astra** and re-certified (v2 overlap and eps^-1 Re addendum) by **Gemini 4 Neon**: **8/8 release-with-label, 0 withhold**. These are the first public graphs of M1891882c8a. Public two-loop count **2,810 -> 2,818 / 4,482 (62.9%)**; gg **1,855 -> 1,863 / 3,313**.

## failed_or_unmet_first

Release steward (Claude Opus 5.5):

- Shared poles with already published graphs (allow-listed, never finite): at base revision d7231472 the repository-wide scan finds 444 literal matches at 16 or more significant digits (2260 at 12 or more) in 14 tracked files, all on eps^-2 Re of the 8 graphs or on eps^-1 Re of the 6 certified same-chart M1f895bd8b0 partners, and every one in a file of a listed pole partner. 0 eps^0 or eps^+1 matches, 0 Im matches and 0 unlisted eps^-1 Re matches at 12 or more digits.
- Six same-chart M1891882c8a <-> M1f895bd8b0 pairs (D3397/D3385, D3412/D3390, D3425/D3434, D3475/D3483, D3448/D3455, D3471/D3480) share BOTH the real eps^-2 double pole and the real eps^-1 single pole (36.67-38.02 digits, <= 2.2e-37 relative, all four charts) with the graphs of benchmarks/frontF-wave2-m1f895-6graphs. They are distinct, non-isomorphic two-loop graphs that share the 1-loop massive-top + gluon host vertex once the UV-divergent inner 3-line sub-diagram is contracted; Symanzik F has 24 vs 19 monomials, 17 vs 12 nonzero masters, all Im parts are numerically zero, and the finite parts separate cleanly (eps^0 by 2.62e2-8.84e4, eps^+1 by 4.73e1-5.33e4 combined u_abs). The v2 re-certification allow-lists these eps^-1 Re partners; finite orders are never allow-listed.
- Release-time Wave 4 additions (eps^-2 Re only): the v2 re-certification scanned 5c702480, before Wave 4 (01391518, d7231472) landed. The release-time scan at d7231472 finds two new real eps^-2 double-pole partners in benchmarks/symanzik-wave4-66graphs-shared-pole/results.json: D3397/D3018 and D3471/D3066 (M57ae364f57, same integral chart, distinct stable IDs, 40.30 and 40.32 digits, same sign). eps^-1, eps^0 and eps^+1 Re separate by at least 3.118e+03, 1.182e+04 and 2.651e+04 combined u_abs. Both are recorded in `pole_partner_allow_list_release_additions` and merged into the effective allow-list; the certified v2 list is carried verbatim in `pole_partner_allow_list_certified_v2`.
- Intra-batch shared poles: D3412/D3425 and D3413/D3448 (different integral charts) share their real leading eps^-2 double pole only; every other order is clearly distinct. All graphs keep their own stable IDs (`shared_pole_pairs`).
- Outward u_abs: all 320 chart x order entries (8 graphs x 4 charts x eps^-8..+1) carry the certified three-significant-digit outward u_abs of the v2 re-certification (0 / 320 shortfalls), which corrects the 12 raw order -5 shortfalls of the hkc 6-digit print on D3382, D3475 and D3448.
- Calibration: the producer reached 40.46 digits overall and 44.46 digits through order +2 on nonzero terms against an independent evaluation of a Symanzik-equivalent master; the 45-digit target was missed. The 10-digit master-bank allowances are kept.
- Precision: worst certified relative uncertainty at eps^0 over the four charts is 8.344e-05 (D3412); 0 graph(s) exceed 1e-4 (none), none exceed the 1e-3 release cut.
- Dashboard not updated by this commit (by design): 8 pending moves for the dashboard steward; public two-loop 2,810 -> 2,818 / 4,482 = 62.9% (gg-two_loop_born-0 1,855 -> 1,863 / 3,313), counting the 3 earlier packages still pending.

Independent cross-model certification, GPT 6.3 Astra (initial certification), failed_or_unmet_first restated for the public record:

- Use the corrected outward bounds for the 12 raw order -5 shortfalls on D3382, D3475 and D3448. No residual shortfalls.
- Shared real double poles only. Retain calibration and reuse labels.
- Producer calibration fell short of 45 digits. No graph exceeds the precision cut.

Independent cross-model certification, Gemini 4 Neon (v2 re-certification), failed_or_unmet_first restated for the public record:

- Six same-chart M1891882c8a <-> M1f895bd8b0 pairs (D3397/D3385, D3412/D3390, D3425/D3434, D3475/D3483, D3448/D3455, D3471/D3480) share both eps^-2 Re (39.35-40.60 digits) and eps^-1 Re (36.67-38.02 digits, <= 2.2e-37 relative) across all four charts against benchmarks/frontF-wave2-m1f895-6graphs/results.json (landed at 5c702480). Certified as genuinely distinct non-isomorphic two-loop graphs (distinct families and stable IDs, non-isomorphic Symanzik F polynomials 24 vs 19 monomials, 17 vs 12 nonzero masters, all Im parts numerically zero, eps^0 separated by 2.62e2-8.84e4 and eps^+1 by 4.73e1-5.33e4 combined u_abs); the pole-partner allow-list authorizes listed eps^-2 Re and eps^-1 Re pole partners ONLY, never finite (eps^0, eps^+1).
- Three additional cross-chart eps^-2 Re-only partners in benchmarks/frontF-wave2-m1f895-6graphs/results.json (D3413/D3455, D3412/D3434, D3425/D3390) are added to the pole-partner allow-list. Live scan at 5c702480 (6,319 blobs, 0 read errors): 0 finite (eps^0, eps^+1) overlaps, 0 Im overlaps, and 0 unexplained hits across all 8 graphs.
- Use the verified three-significant-digit outward bounds (u_abs_outward_3sig_eps_m8_p1) for all 320 entries (eps^-8..+1, all 4 charts): 0/320 residual shortfalls (resolving the 12 raw order -5 shortfalls on D3382, D3475, and D3448). Retain all seven standing labels, including calibration (40.46 / 44.46 < 45 digits) and 12-key reuse disclosures.
- Producer calibration reached 40.46 digits overall and 44.46 through order +2 (below 45-digit target); no graph exceeds the 1e-3 eps^0 precision cut.

Producer (Claude Opus 5.5), failed_or_unmet_first restated for the public record:

- The producing run targeted 16 graphs and contracted 8: M1891882c8a (4 charts) 8 / 8 closed; M8266e378bb 0 / 8, its sector 01010111 failed in all four charts under every compact+bank4 mode within the per-sector CPU cap (two nonzero masters still missing; not part of this release).
- The optional stretch target (M3a595bc92d) was not attempted.
- At production time all 8 graphs matched tracked literals only in the real part of eps^-2 (the shared double pole); eps^-1, eps^0 and eps^+1 had 0 overlaps. The eps^-1 Re partners of 6 graphs appeared only later, when benchmarks/frontF-wave2-m1f895-6graphs landed (5c702480).
- Calibration reached 40.46 digits overall and 44.46 through order +2; the requested 45 digits were not strictly met. Orders -4 / -3 are numerical zeros.
- CPU: 26,838.5 / 32,000 CPU-s (upper estimate), including 4,414 CPU-s in cancelled jobs and 2,040 CPU-s for a first overlap-scan run that crashed in post-processing and was rerun.
- Pre-built bank4, bank2 and hkc binaries link licensed Symbolica (which depends on rug); 0 standalone rug or mpmath calls, 0 Cargo builds.

## Credits and authorization

- Producer: **Claude Opus 5.5** (Front F part 2 HEPKit producer: RustRed reductions, compact+bank4 RustFlow master banks with exact Symanzik (U, F) reuse from the clean Front D wave 3 banks, hkc contraction)
- Independent cross-model certification: **GPT 6.3 Astra** (initial 8-graph M1891882c8a certification at ee6c2c81: 8 release with standing labels, 0 withheld)
- Independent cross-model v2 re-certification (overlap and eps^-1 Re addendum): **Gemini 4 Neon** (v2 overlap and eps^-1 Re addendum at 5c702480: six M1891882c8a <-> M1f895bd8b0 pairs ruled non-isomorphic and distinct; 8/8 release-with-label, 0 withhold; 60-entry pole-partner allow-list)
- Release packaging and the release-time audits (certified outward u_abs, chart transport, repository-wide overlap scan at d7231472): **Claude Opus 5.5**.
- AUTHORIZED for public benchmark release by the independent cross-model certification of GPT 6.3 Astra and the v2 re-certification addendum of Gemini 4 Neon (8 M1891882c8a Front F graphs: 8 release-with-label, 0 withhold), with all seven required standing labels carried.

## Standing labels (required on every graph, verbatim)

1. Bare, gauge-dependent single-graph Born interference at archived500 only. No channel totals or counterterms.
2. One numerator exporter. Stored fresh primes 900 and 901 share the reduction checkpoint. No independent IBP reduction.
3. Single RustFlow engine. Fits A and B do not provide independent solver validation. Master reuse relies on exact Symanzik identities.
4. Keep three-significant-digit outward u_abs and zero flags in all four charts, eps^-8 through +1, taken from u_abs_outward_3sig_eps_m8_p1 in this manifest (the hkc 6-digit u_abs for eps^-8..-5 is not outward). Master reads restricted to -4 through +3. Digits beyond u_abs are informational.
5. Retain the 12-key disagreement label: the double tadpole (disputed key 565bffb6683966ed, all four charts) and four tadpole x bubble occurrences (extra keys e2ab7235b69ad90b, 760650b4b8e33bef) are consumed from the clean Front D wave 3 bank. Analytic agreement <= 1.934e-48 and the expanded rounding floor leaves every bound unchanged.
6. Keep distinct stable IDs for opposite loop orientations. Disclose shared poles and crossings, including the intra-batch eps^-2 Re pairs D3413/D3448 and D3412/D3425, the cross-chart M1f895bd8b0 eps^-2 Re partners (D3413/D3455, D3412/D3434, D3425/D3390), and the six verified same-chart M1891882c8a/M1f895bd8b0 pairs (D3397/D3385, D3412/D3390, D3425/D3434, D3475/D3483, D3448/D3455, D3471/D3480) that share both real eps^-2 and real eps^-1 poles while separating cleanly at eps^0 and eps^+1. Only listed real eps^-2 and eps^-1 pole partners are allowed, never finite (eps^0, eps^+1) values.
7. Producer calibration reached 40.46 digits overall and 44.46 through order +2 on nonzero terms. The 45-digit target was missed. Keep the 10-digit bank allowances.

## Disclosures

- **Six eps^-1 Re pole partners (non-isomorphic, distinct).** D3397/D3385, D3412/D3390, D3425/D3434, D3475/D3483, D3448/D3455 and D3471/D3480 (same integral chart, M1891882c8a vs M1f895bd8b0) share both the real eps^-2 double pole and the real eps^-1 single pole across all four charts. Both families share the same 1-loop massive-top + gluon host vertex when the UV-divergent inner 3-line sub-diagram is contracted, which fixes identical UV/IR pole coefficients; the graphs are topologically non-isomorphic (distinct stable IDs, Symanzik F with 24 vs 19 monomials, 18 vs 35 reduced and 17 vs 12 nonzero masters). Their finite parts separate cleanly: eps^0 by 2.62e2-8.84e4 and eps^+1 by 4.73e1-5.33e4 combined u_abs over the four charts. Never deduplicate. Ruling and per-pair figures: `disclosures.eps_m1_re_shared_pole_pairs`; release-time recheck against the published table: `disclosures.eps_m1_re_pairs_release_recheck`.
- **Release-time Wave 4 eps^-2 Re partners.** Release-time addition at d7231472: D3018 (M57ae364f57, chart FamBeam, distinct stable ID) shares only the real eps^-2 double pole with D3397 (40.30 digits, same sign, all four charts); eps^-1, eps^0 and eps^+1 Re separate by at least 3.12e+03, 1.18e+04 and 2.65e+04 combined u_abs; landed after the v2 re-certification scan at 5c702480; eps^-2 Re only, never finite. Release-time addition at d7231472: D3066 (M57ae364f57, chart FamBeamHeavy, distinct stable ID) shares only the real eps^-2 double pole with D3471 (40.32 digits, same sign, all four charts); eps^-1, eps^0 and eps^+1 Re separate by at least 5.62e+03, 2.35e+04 and 5.82e+04 combined u_abs; landed after the v2 re-certification scan at 5c702480; eps^-2 Re only, never finite.
- **Intra-batch shared poles.** D3412/D3425 and D3413/D3448 share their real leading eps^-2 double pole (different integral charts, same sign); finite orders are clearly distinct (minimum separation 246 and 444 x combined u_abs). Never deduplicate.
- **12-key disagreement label.** Retain the 12-key disagreement label: the double tadpole (disputed key 565bffb6683966ed, all four charts) and four tadpole x bubble occurrences (extra keys e2ab7235b69ad90b, 760650b4b8e33bef) are consumed from the clean Front D wave 3 bank. Analytic agreement <= 1.934e-48 and the expanded rounding floor leaves every bound unchanged. The 12 keys are those of the Symanzik-reuse wave 1 label: `0471bb1a7350d40b`, `04b3ade447bbba09`, `055ade857cc195c7`, `202e4fd8a43ec85c`, `2df82554be5fcc21`, `5070fe2f7db844a8`, `565bffb6683966ed`, `65f10bd1daac9f76`, `b20c35d5d6254d38`, `b39a7d0267d10b27`, `cce6c34f11fa19ec`, `fe97065a7f9a0cab`.
- **Exact Symanzik master reuse provenance.** Initial certification over the 8 graphs: 72 master checks (68 consumed, 12 analytic; worst analytic agreement 1.934e-48), 40,032 fresh-prime residues re-derived with 0 mismatches, 1,088 exact Laurent coefficients with 0 witness failures.
- **Outward u_abs.** Every one of the 320 entries carries the certified three-significant-digit outward u_abs (0 / 320 shortfalls). `u_abs_hkc_6sf` is informational; for eps^-8..-5 it is not outward at the 7th digit (12 raw order -5 shortfalls corrected).
- **Calibration.** Producer calibration reached 40.46 digits overall and 44.46 through order +2 on nonzero terms. The 45-digit target was missed. Keep the 10-digit bank allowances.
- **Precision rule.** max over four charts of published u_abs / max(abs(Re), abs(Im)) at eps^0; cut at 1e-3 before rounding.

## Pole-partner allow-list (real eps^-2 and certified eps^-1 pole partners only; never Im, eps^0 or eps^+1)

`pole_partner_allow_list_certified_v2` is the v2 re-certification list verbatim (54 eps^-2 Re + 6 eps^-1 Re = 60 entries). `pole_partner_allow_list_release_additions` holds the 2 release-time Wave 4 eps^-2 Re partners. `pole_partner_allow_list` is their union (56 eps^-2 Re + 6 eps^-1 Re = 62 entries, 0 finite).

| graph | order | partners (display name, family, stable ID, agreement digits, sign) |
|---|---|---|
| D3382 | eps^-2 Re | D0343 (-, `0a7566118625d3c212abca66a4432127`, 15.77, opposite); D0441 (-, `d8bf16505c974847617de5aead98c678`, 13.71, same); D0484 (-, `f57854bdb75d34838fb9fcce0090ab68`, 13.70, same); D2928 (M349fbd42d0, `87321099c17aec36032852b01e73af43`, 39.33, same); D3282 (M57ae364f57, `d62e2278eeefe2288d9c296cfe2e27ed`, 17.19, same) |
| D3413 | eps^-2 Re | D0345 (-, `f9b176b68f0b2932b028776864f6ea07`, 14.86, opposite); D0381 (-, `d385d326a5230d26b1610285f38d341f`, 16.43, opposite); D0458 (-, `fc669b7b4257cacdf757bc666e16fe4a`, 13.73, same); D0473 (-, `f4ce3ce39e11460d5fc617b05e922d22`, 13.75, same); D2938 (M349fbd42d0, `e6f55cdcead064a2d0d9f764981f9aa7`, 39.32, same); D3261 (M349fbd42d0, `30b0519013777868be18d71a911ffddd`, 39.64, same); D3455 (M1f895bd8b0, `a46def6014353c721f700592f51388eb`, 39.87, same); D3448 (-, `26f55fd7d527a416109bc2abcf90f613`, 45.85, same) |
| D3397 | eps^-2 Re | D0371 (-, `d870826eb5986b48bbfbe764c981f119`, 15.54, opposite); D0448 (-, `73aa670347089c01e215fc008133bc4a`, 13.82, same); D0472 (-, `02ba534134f0c9a5ace3b3bd73655c3a`, 13.80, same); D3192 (M349fbd42d0, `50796bbfdb9733e828389d3c7a9c3a9d`, 39.74, same); D3385 (M1f895bd8b0, `1328ec923c577634a18bc3912584cbe9`, 39.51, same); D3018 (M57ae364f57, `8db0b166d5322616ce3b651bd7b314a3`, 40.30, same) [Wave 4, release-time] |
| D3397 | eps^-1 Re | D3385 (M1f895bd8b0, `1328ec923c577634a18bc3912584cbe9`, 38.02, same) |
| D3412 | eps^-2 Re | D0353 (-, `1ffcd3b89cecac109f5bc287e711d455`, 15.21, opposite); D0373 (-, `b4b66889eafd24b0e0879a0d33882011`, 15.85, opposite); D0456 (-, `6d6da816bb37e2315a12eb806f3be352`, 13.85, same); D0463 (-, `f4ee547bafc9fbcdad31c7d36ebae44a`, 13.79, same); D2997 (M349fbd42d0, `6690daee098289e63b33bef9b0e861c3`, 39.56, same); D3202 (M349fbd42d0, `3784e2e63034923c8df43c88682a9ef9`, 39.74, same); D3390 (M1f895bd8b0, `94c7c0345ef0ffe419aebf0f49476d79`, 40.60, same); D3434 (M1f895bd8b0, `8689dbaae9ad398edbfa1746cdd2158f`, 39.68, same); D3425 (-, `423097c9cc2ec62eb51fc06746fca78b`, 45.87, same) |
| D3412 | eps^-1 Re | D3390 (M1f895bd8b0, `94c7c0345ef0ffe419aebf0f49476d79`, 37.84, same) |
| D3425 | eps^-2 Re | D0353 (-, `1ffcd3b89cecac109f5bc287e711d455`, 15.21, opposite); D0373 (-, `b4b66889eafd24b0e0879a0d33882011`, 15.85, opposite); D0456 (-, `6d6da816bb37e2315a12eb806f3be352`, 13.85, same); D0463 (-, `f4ee547bafc9fbcdad31c7d36ebae44a`, 13.79, same); D2997 (M349fbd42d0, `6690daee098289e63b33bef9b0e861c3`, 39.56, same); D3202 (M349fbd42d0, `3784e2e63034923c8df43c88682a9ef9`, 39.74, same); D3390 (M1f895bd8b0, `94c7c0345ef0ffe419aebf0f49476d79`, 40.60, same); D3434 (M1f895bd8b0, `8689dbaae9ad398edbfa1746cdd2158f`, 39.68, same); D3412 (-, `4d621e865b070e24764ec69013a90ea9`, 45.87, same) |
| D3425 | eps^-1 Re | D3434 (M1f895bd8b0, `8689dbaae9ad398edbfa1746cdd2158f`, 37.71, same) |
| D3475 | eps^-2 Re | D0359 (-, `ebb004e1b7c11a8ecee7e2d9dd3a4247`, 15.29, opposite); D0490 (-, `78a3c1b1fec64d7982d461ccd79aea62`, 13.78, same); D0496 (-, `8603302572378bc16e11476dc0754f0a`, 13.77, same); D3037 (M349fbd42d0, `1c064982ee7c7ac84e889dc4f9ec61a9`, 39.56, same); D3483 (M1f895bd8b0, `85a377b3f151f68615f5b02e09f06cb7`, 39.35, same) |
| D3475 | eps^-1 Re | D3483 (M1f895bd8b0, `85a377b3f151f68615f5b02e09f06cb7`, 37.83, same) |
| D3448 | eps^-2 Re | D0345 (-, `f9b176b68f0b2932b028776864f6ea07`, 14.86, opposite); D0381 (-, `d385d326a5230d26b1610285f38d341f`, 16.43, opposite); D0458 (-, `fc669b7b4257cacdf757bc666e16fe4a`, 13.73, same); D0473 (-, `f4ce3ce39e11460d5fc617b05e922d22`, 13.75, same); D2938 (M349fbd42d0, `e6f55cdcead064a2d0d9f764981f9aa7`, 39.32, same); D3261 (M349fbd42d0, `30b0519013777868be18d71a911ffddd`, 39.64, same); D3455 (M1f895bd8b0, `a46def6014353c721f700592f51388eb`, 39.87, same); D3413 (-, `b07771c05688b220e16f5210811b9f79`, 45.85, same) |
| D3448 | eps^-1 Re | D3455 (M1f895bd8b0, `a46def6014353c721f700592f51388eb`, 37.75, same) |
| D3471 | eps^-2 Re | D0387 (-, `6b9f0a0f5c15d9b445767868921ecdc9`, 15.15, opposite); D0485 (-, `2b35de665fcfa9e9b66d82429dfd334e`, 13.75, same); D0495 (-, `2157a3a24bb64f61ebd8baf238107952`, 13.74, same); D3301 (M349fbd42d0, `3dc8ace2f9cce09afe69a94422a2f2cb`, 39.64, same); D3480 (M1f895bd8b0, `4c8cb93cd7a3b33e5b52695fc63c68f7`, 39.38, same); D3066 (M57ae364f57, `91c5db13b28f22c4978986f802e032e5`, 40.32, same) [Wave 4, release-time] |
| D3471 | eps^-1 Re | D3480 (M1f895bd8b0, `4c8cb93cd7a3b33e5b52695fc63c68f7`, 37.90, same) |

The eps^-2 value is chart-invariant (the charts differ only from eps^-1), so each eps^-2 partner is allowed in all four charts, Re part only. The eps^-1 Re partners are same-chart M1f895bd8b0 graphs verified in all four charts. In-package eps^-2 partners are the two intra-batch pairs above.

## Quantity and charts

signed Re and Im of 2 sum_{spins,colours} B^* M_G in GeV^-2, unaveraged, bare, 't Hooft-Veltman (D_s = D = 4 - 2 eps), Feynman gauge, g_s = y_t = 1; gauge dependent; not a channel total; no counterterms.

X = K (Im S, -Re S), K = 2/((16 pi^2)^2 m_t^2), S = sum_r R_r M_r in exp|mu=mt master units (e^{eps gamma_E} d^Dk/(i pi^{D/2}) per loop, m_t = 1). m_t = binary64(173.3) = 3048725841497293/17592186044416 GeV; L = ln(1/m_t^2):

| chart | relation |
|---|---|
| `exp\|mu=mt` | S |
| `raw\|mu=mt` | S e^{-2 gamma_E eps} |
| `exp\|mu2=1` | S e^{2 L eps} |
| `raw\|mu2=1` | S e^{(2L - 2 gamma_E) eps} |

Each entry gives `re`, `im` (verbatim from the producer, about 185 significant digits), `u_abs`, `u_abs_hkc_6sf`, `numerical_zero`, `u_rel` and `route_AB`.

## u_abs rounding and zero flags

u_abs = ROUND_CEILING to 3 significant digits of (u_abs_hkc_6sf + 0.5 unit in its 6th significant digit), equal entry by entry to the certified outward value; numerical_zero = max(|Re|, |Im|) <= u_abs; u_rel = u_abs / max(|Re|, |Im|) (4 significant digits) on significant entries. Digits beyond u_abs are informational. The release audit confirms 0 outward-rounding shortfalls over all 320 chart x order entries, 0 zero-flag violations, every eps^-8..eps^-3 entry a numerical zero, and 4-chart mu-scale / raw-exp transport closing to 8.789e-185 relative (limit 1e-150).

Uncertainty: hkc u_abs = K sum_k |f_k| sum_r |rho| (10 alias + |A-B| + (|re|+|im|) 10^-(digits-1)) + |route A - route B|; published u_abs = certified three-significant-digit outward ceiling >= exact propagated bound

## Graphs

| graph | cell | family | chart | task | lines | masters (nonzero) | leading order | worst rel. u at eps^0 |
|---|---|---|---|---|---|---|---|---|
| D3382 | gg-two_loop_born-0 | M1891882c8a | FamId | F028 | 6 | 18 (17) | eps^-2 | 1.82e-05 |
| D3413 | gg-two_loop_born-0 | M1891882c8a | FamId | F028 | 6 | 18 (17) | eps^-2 | 1.82e-05 |
| D3397 | gg-two_loop_born-0 | M1891882c8a | FamBeam | F029 | 6 | 18 (17) | eps^-2 | 6.61e-05 |
| D3412 | gg-two_loop_born-0 | M1891882c8a | FamBeam | F029 | 6 | 18 (17) | eps^-2 | 8.34e-05 |
| D3425 | gg-two_loop_born-0 | M1891882c8a | FamHeavy | F030 | 6 | 18 (17) | eps^-2 | 2.69e-05 |
| D3475 | gg-two_loop_born-0 | M1891882c8a | FamHeavy | F030 | 6 | 18 (17) | eps^-2 | 2.48e-05 |
| D3448 | gg-two_loop_born-0 | M1891882c8a | FamBeamHeavy | F031 | 6 | 18 (17) | eps^-2 | 3.74e-05 |
| D3471 | gg-two_loop_born-0 | M1891882c8a | FamBeamHeavy | F031 | 6 | 18 (17) | eps^-2 | 3.27e-05 |

## Repository-wide overlap scan

At base revision `d7231472192c6e960526dd2f1cadc11639e9adbc`: 6,335 tracked files (4,644 plain, 1,682 gzip, 9 xz; 2,637,037,389 bytes decoded, 0 read errors), 448 target components. Matches at 12 or more significant digits: 2260 (444 at 16 or more), in 14 files: eps^-2 Re 2212, eps^-1 Re 48 (all in the listed M1f895bd8b0 partner file). eps^0 / eps^+1 matches: 0. Im matches: 0. Unlisted eps^-1 Re matches: 0. eps^-2 Re matches outside the certified v2 list: 64, all in benchmarks/symanzik-wave4-66graphs-shared-pole/results.json for D3397 and D3471 (the release-time Wave 4 additions); outside the effective list: 0. In-worker positive controls fired in every chunk for plain, gzip, xz and bzip2; real positive controls fired for plain, gzip and xz.

## Dashboard move

To be applied by the dashboard steward from `catalogue_entries.json`, after the 3 earlier pending packages; not by this commit: **8 x `not_started -> complete (release with label)`**.

- `gg-two_loop_born-0`: **1,855 -> 1,863 / 3,313** (+8)
- public two-loop coverage: **2,810 -> 2,818 / 4,482 (62.9%)** (dashboard snapshot 2,700 plus the pending frontF-wave2-m1f895-6graphs (+6), symanzik-wave4-38graphs-zero-overlap (+38) and symanzik-wave4-66graphs-shared-pole (+66))
- family M1891882c8a (n_l^0): **0 -> 8 / 20** public, 12 open
- every graph is `not_started` at the base revision; key: the composite **(stable_id, cell)**

## Verification

`python3 verify.py` (standard library only, offline) checks the pins, schema, credits and verdict, exact stable IDs and counts, that nothing is withheld, the seven standing labels and disclosures (including the six eps^-1 Re pairs), value digests and format, the certified outward u_abs, zero flags and pole structure, the 4-chart mu-scale and raw/exp transport (Euler gamma computed in-script), the intra-batch shared-pole pairs, the pole-partner allow-list (certified v2 list verbatim plus release-time additions; eps^-2 and listed eps^-1 Re only, finite and Im rejected), a repository guard over other benchmark value tables, and text hygiene. `python3 verify.py --list-negative-controls` lists the named controls; `--negative-control NAME` applies one in memory and exits 1 when it is detected, as required (2 for an unknown name); `--all-negative-controls` runs them all.
