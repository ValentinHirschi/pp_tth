# Symanzik-reuse wave 1: 70 zero-overlap two-loop gg graphs (release with label)

Bare single-graph full SU(3) Born interferences of **70** two-loop n_l^0 graphs (48 M57ae364f57, 12 Meac331a29c, 6 Mdb2f06aa16, 4 Md553a7978f; cells `gg-two_loop_born-0`) at the archived 500 GeV event, orders eps^-8..eps^+1 in 4 charts (raw and exp measure x mu = m_t and mu^2 = 1 GeV^2; eps^-8..eps^-5 are numerical zeros). Every reduction is fully covered by **exact Symanzik (U, F) reuse** of HEPKit RustFlow master banks; produced HEPKit-only (RustRed, RustFlow, licensed Symbolica) by **Claude Opus 5.5** and independently certified HEPKit-only by **GPT 6.3 Astra** (99 release-with-label, 25 withhold). Public two-loop count **2,601 -> 2,671 / 4,482 (59.6%)**.

This is the zero-overlap partition of the certified wave. Its companion `benchmarks/symanzik-reuse-wave1-29graphs-shared-pole` publishes the 29 graphs whose poles coincide with certified real pole partners.

## failed_or_unmet_first

Release steward (Claude Opus 5.5):

- Zero overlap at the base revision: the repository-wide scan finds no literal of any of the 70 graphs at 16 or more significant digits and no finite (eps^0, eps^+1) literal at 12 or more. It finds 592 near matches at 12 to 16 significant digits, all on eps^-2 or eps^-1 Re (universal pole structure), each one also in the certification's near-match record.
- 25 of the 124 certified graphs are withheld and are not in this release or its companion: the 16 Wave 3 duplicates D1435, D1438, D1466, D1478, D1480, D1484, D1518, D1521, D1549, D1561, D1563, D1567, D3427, D3447, D3460, D3467 (covered by an earlier certification) and 9 low-precision graphs D3018, D3066, D3330, D5342, D5362, D5580, D5604, D5656, D5672. No value, u_abs or stable ID of a withheld graph is printed.
- Shared eps^-2 Re with withheld graphs: D5011 with D5362; D5019 with D5342; D5433 with D5362; D5603 with D5604; D5603 with D5672; D5630 with D5580; D5630 with D5656. The released graph's own eps^-2 Re is printed as its value, and it coincides with the withheld partner's pole. The pairs are distinct graphs. Never deduplicate them.
- Bank integrity, 12-key disagreement label: 12 exact Symanzik master keys have independent HEPKit RustFlow entries that disagree beyond their claimed digits, consistent with binary64 contamination of some bank entries; they agree to 16.05 digits. Every entry of a conflicted key carries effective digits = min(claimed, minimum pairwise agreement), so every graph's u_abs carries a master allowance of at least 1e-16 relative. The keys are listed in `disclosures.conflicted_symanzik_keys`.
- Eight additional master keys have understated standalone aliases from decimal formatting through binary64 (`disclosures.extra_rounding_floor`). The certification expanded those aliases for every affected contraction. All published u_abs still cover the propagated error, worst expanded / published ratio 0.9999980 over this package. On any recontraction apply the floor: For the eight extra keys use max(alias,1.12e-16*(1+abs(Re A)+abs(Im A))) before the factor of ten and propagate through the full chart convolution.
- Precision: worst certified relative uncertainty at eps^0 over the four charts is 7.542e-04 (D3255); 17 graph(s) of this package exceed 1e-4 (D1374, D1378, D1381, D1383, D2906, D2933, D2991, D3000, D3170, D3197, D3255, D3264, D5011, D5019, D5460, D5483, D5634), none exceed the 1e-3 release cut.
- Dashboard not updated by this commit (by design): 70 pending moves for the dashboard steward; public two-loop 2,601 -> 2,671 / 4,482 = 59.6%.

Independent cross-model HEPKit-only certification (GPT 6.3 Astra), failed_or_unmet_first verbatim:

- 25 withheld. All 16 Wave 3 stable IDs excluded. Eleven graphs exceed 1e-3 in at least one finite chart, including two Wave 3 duplicates. D3330 and D5672 are below the uncertainty floor.
- Eight additional keys have understated standalone master aliases from decimal formatting through binary64. The audit expanded those aliases for 72 nonzero graph contractions. All 4960 graph bounds still cover the propagated error. Do not reuse the uncorrected master precision claims.
- The 4e-48 analytic threshold applies to clean high-precision A values. Lower-precision B fits are diagnostics, with a worst analytic difference of 1.178e-23. The allowances are empirical.

Producer (Claude Opus 5.5), failed_or_unmet_first restated for the public record:

- Bank integrity finding: 12 exact Symanzik keys have independent HEPKit RustFlow entries that disagree beyond their claimed digits (agreement 16.05 digits while 24 to 32 were claimed) over 42,565 independent same-key pairs; handled conservatively by lowering effective digits and raising the contraction alias. The owners of those banks should re-derive the affected masters.
- Precision: the limit is the 10 verified digits of most RustFlow masters (alias about 1e-9, times 10 in the contraction).
- Series step for non-identity charts (FamBeam, FamHeavy, FamBeamHeavy) used a prebuilt hkc build whose only source difference from the pinned hkc e63a1df3 is the removed identity-chart assert plus output labels; every contraction used the pinned hkc e63a1df3. Zero Cargo invocations.
- Bank scope: two stage-1 banks produced by non-HEPKit Python/C engines were used only as an informational column and never for coverage or contraction.
- Independent local fresh-prime re-execution covered 22 of 230 fetched reductions (all reproduced bit for bit); the others were verified by their remote sha256 and by the contraction's fresh-prime probe of the stored points (0 mismatches).
- The read-time eps^+4 negative control can fire only when a graph's series valuation is <= -2; every applicable control fired, and the other primary controls fired on all graphs.
- No new cluster jobs were submitted in the producing run (site cost ceiling); no qqbar reduction outside the one 4-line chart was fully covered by reused masters.

## Credits and authorization

- Producer: **Claude Opus 5.5** (Symanzik-reuse harvest, exact master-key matching, hkc contraction).
- Independent cross-model HEPKit-only certification: **GPT 6.3 Astra** (124 graphs; verdict 99 release-with-label, 25 withhold).
- Release packaging and the release-time audits (outward u_abs, chart transport, repository-wide overlap scan): **Claude Opus 5.5**.
- AUTHORIZED for public benchmark release by the independent cross-model HEPKit-only certification of GPT 6.3 Astra (124 Symanzik-reuse graphs: 99 release-with-label, 25 withhold; this package is its zero-overlap partition of 70 graphs), with every required standing label carried.

## Standing labels (required on every graph, verbatim)

1. Bare, gauge-dependent single-graph Born interference at archived500 only. No channel totals or counterterms.
2. One numerator exporter. Stored fresh primes 900 and 901 share the reduction checkpoint. No independent IBP reduction.
3. Single RustFlow engine. Fits A and B do not provide independent solver validation. Master reuse relies on exact Symanzik identities.
4. Keep the published three-significant-digit outward u_abs and zero flags in all four charts, eps^-8 through +1. Master reads restricted to -4 through +3. Digits beyond u_abs are informational.
5. Retain the 12-key disagreement label and apply the additional rounding floor to the eight named keys on recontraction.
6. Keep distinct stable IDs for opposite loop orientations. Disclose shared poles and crossings. Only listed real pole partners are allowed, never finite values.

## Disclosures

- **12-key disagreement label.** Retain the 12-key disagreement label: these exact Symanzik master keys have independent RustFlow bank entries that disagree beyond their claimed digits (16.05-digit agreement); effective digits = min(claimed, pairwise agreement) are used for every entry. Keys: `0471bb1a7350d40b`, `04b3ade447bbba09`, `055ade857cc195c7`, `202e4fd8a43ec85c`, `2df82554be5fcc21`, `5070fe2f7db844a8`, `565bffb6683966ed`, `65f10bd1daac9f76`, `b20c35d5d6254d38`, `b39a7d0267d10b27`, `cce6c34f11fa19ec`, `fe97065a7f9a0cab`.
- **8-key extra rounding floor.** Eight additional keys with understated standalone aliases (decimal formatting through binary64). Published u_abs already cover the expanded aliases; apply this floor on any recontraction. Keys: `1f36cf9559f02351`, `573e6e1f43dc55fb`, `589463500de6f73b`, `624fa74ac9c54ba9`, `760650b4b8e33bef`, `aeee06d7c27ec935`, `d41ee8c6388ff21a`, `e2ab7235b69ad90b`. Rule: For the eight extra keys use max(alias,1.12e-16*(1+abs(Re A)+abs(Im A))) before the factor of ten and propagate through the full chart convolution. In this package 51 graph(s) use at least one of them; the certification's expanded-alias check finds 0 shortfalls (worst expanded / published = 0.9999980).
- **Exact Symanzik master reuse provenance.** Master reuse relies on exact Symanzik (U, F) identities between integral families and charts; every reused master key is matched exactly, and the reduction residues and Laurent witnesses were re-derived exactly by the certification. Over the 124 graphs of the independent certification (99 released in this wave, 25 withheld): 868,040 fresh-prime residues re-derived with 0 mismatches, 1,432 exact licensed Symbolica Q*L == P witnesses with 0 failures, 1,664 exact (U, F) remaps with 0 failures, 42,569 independent same-key bank pairs cross-checked. For the 70 graphs of this package the producer's fresh-prime probe compared 448,490 residues (0 mismatches) and 806 nonzero-master Laurent witnesses passed.
- **Identical-orientation pairs, distinct stable IDs (never deduplicate).** 22 pair(s) with bit-identical values in every chart and order: D1374/D1378, D1381/D1383, D2906/D2933, D2942/D2968, D2991/D3000, D3170/D3197, D3206/D3232, D3209/D3212, D3215/D3235, D3255/D3264, D5003/D5178, D5010/D5174, D5018/D5100, D5022/D5027, D5264/D5300, D5286/D5310, D5319/D5365, D5322/D5341, D5415/D5429, D5440/D5484, D5441/D5462, D5534/D5547. They are distinct graphs (opposite loop orientation), each counted once in the dashboard under its own stable ID.
- **Within-set shared poles.** 25 pair(s) share pole entries only and are clearly distinct elsewhere (minimum separation 48.0 x combined u_abs): D3206/D3215 (eps^-2 re); D3206/D3235 (eps^-2 re); D3215/D3232 (eps^-2 re); D3232/D3235 (eps^-2 re); D5003/D5264 (eps^-2 re); D5003/D5300 (eps^-2 re); D5010/D5286 (eps^-2 re); D5010/D5310 (eps^-2 re); D5011/D5433 (eps^-2 re); D5174/D5286 (eps^-2 re); D5174/D5310 (eps^-2 re); D5178/D5264 (eps^-2 re); D5178/D5300 (eps^-2 re); D5319/D5415 (eps^-2 re); D5319/D5429 (eps^-2 re); D5365/D5415 (eps^-2 re); D5365/D5429 (eps^-2 re); D5440/D5534 (eps^-2 re); D5440/D5547 (eps^-2 re); D5483/D5552 (eps^-2 re); D5484/D5534 (eps^-2 re); D5484/D5547 (eps^-2 re); D5562/D5605 (eps^-2 re); D5562/D5666 (eps^-2 re); D5605/D5666 (eps^-2 re).
- **Shared eps^-2 Re with withheld graphs.** D5011 with D5362; D5019 with D5342; D5433 with D5362; D5603 with D5604; D5603 with D5672; D5630 with D5580; D5630 with D5656. Only the released graph's value is printed.
- **Precision rule.** max over four charts of u_abs / max(abs(Re), abs(Im)) at eps^0, including numerical zeros. Cut at 1e-3 before rounding.
- **Analytic threshold.** The 4e-48 analytic threshold applies to clean high-precision A values. Lower-precision B fits are diagnostics, with a worst analytic difference of 1.178e-23. The allowances are empirical.

## Quantity and charts

signed Re and Im of 2 sum_{spins,colours} B^* M_G in GeV^-2, unaveraged, bare, 't Hooft-Veltman (D_s = D = 4 - 2 eps), Feynman gauge, g_s = y_t = 1; gauge dependent; not a channel total; no counterterms.

X = K (Im S, -Re S), K = 2/((16 pi^2)^2 m_t^2), S = sum_r R_r M_r in exp|mu=mt master units (e^{eps gamma_E} d^Dk/(i pi^{D/2}) per loop, m_t = 1). m_t = binary64(173.3) = 3048725841497293/17592186044416 GeV; L = ln(1/m_t^2):

| chart | relation |
|---|---|
| `exp\|mu=mt` | S |
| `raw\|mu=mt` | S e^{-2 gamma_E eps} |
| `exp\|mu2=1` | S e^{2 L eps} |
| `raw\|mu2=1` | S e^{(2L - 2 gamma_E) eps} |

Each entry gives `re`, `im` (verbatim from the producer, 185 significant digits), `u_abs`, `u_abs_hkc_6sf`, `numerical_zero`, `u_rel` and `route_AB`.

## u_abs rounding and zero flags

u_abs = ROUND_CEILING to 3 significant digits of (u_abs_hkc_6sf + 0.5 unit in its 6th significant digit); u_abs_hkc_6sf is the contraction's 6-significant-digit print of the exact propagated bound; numerical_zero = max(|Re|, |Im|) <= u_abs; u_rel = u_abs / max(|Re|, |Im|) (4 significant digits) on significant entries. Digits beyond u_abs are informational. The release audit confirms 0 outward-rounding shortfalls over all 2,800 chart x order entries, 0 zero-flag violations, every eps^-8..eps^-5 entry a numerical zero, and 4-chart mu-scale / raw-exp transport closing to 1.331e-183 relative (limit 1e-150).

Uncertainty: hkc u_abs = K sum_k |f_k| sum_r |rho| (10 alias + |A-B| + (|re|+|im|) 10^-(digits-1)) + |route A - route B|; published u_abs = ROUND_CEILING to 3 sig. figs of (hkc 6-sf value + 0.5 ulp_6) >= exact propagated bound

## Graphs

| graph | cell | family | chart | front | lines | masters | leading order | worst rel. u at eps^0 | extra floor keys |
|---|---|---|---|---|---|---|---|---|---|
| D1374 | gg-two_loop_born-0 | M57ae364f57 | FamId | A | 6 | 17 | eps^-1 | 6.29e-04 | 2 |
| D1378 | gg-two_loop_born-0 | M57ae364f57 | FamId | A | 6 | 17 | eps^-1 | 6.29e-04 | 2 |
| D1381 | gg-two_loop_born-0 | M57ae364f57 | FamBeam | A | 6 | 17 | eps^-1 | 4.67e-04 | 2 |
| D1383 | gg-two_loop_born-0 | M57ae364f57 | FamBeam | A | 6 | 17 | eps^-1 | 4.67e-04 | 2 |
| D1470 | gg-two_loop_born-0 | Md553a7978f | FamId | J | 6 | 17 | eps^-2 | 2.20e-05 | 0 |
| D1492 | gg-two_loop_born-0 | Md553a7978f | FamHeavy | J | 6 | 17 | eps^-2 | 2.50e-05 | 1 |
| D1553 | gg-two_loop_born-0 | Md553a7978f | FamBeam | J | 6 | 17 | eps^-2 | 4.91e-05 | 0 |
| D1575 | gg-two_loop_born-0 | Md553a7978f | FamBeamHeavy | J | 6 | 17 | eps^-2 | 5.56e-05 | 1 |
| D2906 | gg-two_loop_born-0 | M57ae364f57 | FamBeam | A | 6 | 17 | eps^-1 | 4.66e-04 | 2 |
| D2924 | gg-two_loop_born-0 | M57ae364f57 | FamBeam | A | 6 | 10 | eps^-2 | 1.84e-05 | 0 |
| D2933 | gg-two_loop_born-0 | M57ae364f57 | FamBeam | A | 6 | 17 | eps^-1 | 4.66e-04 | 2 |
| D2942 | gg-two_loop_born-0 | Meac331a29c | FamBeam | C | 5 | 12 | eps^-2 | 2.19e-05 | 2 |
| D2968 | gg-two_loop_born-0 | Meac331a29c | FamBeam | C | 5 | 12 | eps^-2 | 2.19e-05 | 2 |
| D2991 | gg-two_loop_born-0 | M57ae364f57 | FamBeam | A | 6 | 17 | eps^-1 | 4.73e-04 | 2 |
| D3000 | gg-two_loop_born-0 | M57ae364f57 | FamBeam | A | 6 | 17 | eps^-1 | 4.73e-04 | 2 |
| D3030 | gg-two_loop_born-0 | M57ae364f57 | FamBeam | A | 6 | 10 | eps^-2 | 1.81e-05 | 0 |
| D3039 | gg-two_loop_born-0 | M57ae364f57 | FamBeam | A | 6 | 10 | eps^-2 | 1.80e-05 | 0 |
| D3168 | gg-two_loop_born-0 | M57ae364f57 | FamId | A | 6 | 10 | eps^-2 | 1.80e-05 | 0 |
| D3170 | gg-two_loop_born-0 | M57ae364f57 | FamId | A | 6 | 17 | eps^-1 | 6.86e-04 | 2 |
| D3197 | gg-two_loop_born-0 | M57ae364f57 | FamId | A | 6 | 17 | eps^-1 | 6.86e-04 | 2 |
| D3206 | gg-two_loop_born-0 | Meac331a29c | FamId | C | 5 | 12 | eps^-2 | 6.26e-06 | 2 |
| D3209 | gg-two_loop_born-0 | M57ae364f57 | FamBeam | A | 5 | 11 | eps^-2 | 4.96e-06 | 2 |
| D3212 | gg-two_loop_born-0 | M57ae364f57 | FamBeam | A | 5 | 11 | eps^-2 | 4.96e-06 | 2 |
| D3215 | gg-two_loop_born-0 | M57ae364f57 | FamBeam | A | 5 | 11 | eps^-2 | 1.19e-05 | 2 |
| D3232 | gg-two_loop_born-0 | Meac331a29c | FamId | C | 5 | 12 | eps^-2 | 6.26e-06 | 2 |
| D3235 | gg-two_loop_born-0 | M57ae364f57 | FamBeam | A | 5 | 11 | eps^-2 | 1.19e-05 | 2 |
| D3255 | gg-two_loop_born-0 | M57ae364f57 | FamId | A | 6 | 17 | eps^-1 | 7.54e-04 | 2 |
| D3264 | gg-two_loop_born-0 | M57ae364f57 | FamId | A | 6 | 17 | eps^-1 | 7.54e-04 | 2 |
| D3303 | gg-two_loop_born-0 | M57ae364f57 | FamId | A | 6 | 10 | eps^-2 | 1.83e-05 | 0 |
| D3678 | gg-two_loop_born-0 | Mdb2f06aa16 | FamBeam | A | 5 | 1 | eps^-2 | 2.34e-13 | 0 |
| D3695 | gg-two_loop_born-0 | Mdb2f06aa16 | FamBeam | A | 5 | 1 | eps^-2 | 2.34e-13 | 0 |
| D5003 | gg-two_loop_born-0 | Meac331a29c | FamBeam | C | 5 | 12 | eps^-2 | 1.62e-05 | 2 |
| D5010 | gg-two_loop_born-0 | Meac331a29c | FamId | C | 5 | 12 | eps^-2 | 6.58e-06 | 2 |
| D5011 | gg-two_loop_born-0 | M57ae364f57 | FamBeam | A | 5 | 7 | eps^-2 | 1.20e-04 | 0 |
| D5018 | gg-two_loop_born-0 | M57ae364f57 | FamBeam | A | 5 | 11 | eps^-2 | 6.32e-06 | 2 |
| D5019 | gg-two_loop_born-0 | M57ae364f57 | FamBeam | A | 5 | 7 | eps^-2 | 1.88e-04 | 0 |
| D5022 | gg-two_loop_born-0 | M57ae364f57 | FamId | A | 5 | 11 | eps^-2 | 5.97e-06 | 2 |
| D5027 | gg-two_loop_born-0 | M57ae364f57 | FamId | A | 5 | 11 | eps^-2 | 5.97e-06 | 2 |
| D5100 | gg-two_loop_born-0 | M57ae364f57 | FamBeam | A | 5 | 11 | eps^-2 | 6.32e-06 | 2 |
| D5174 | gg-two_loop_born-0 | Meac331a29c | FamId | C | 5 | 12 | eps^-2 | 6.58e-06 | 2 |
| D5178 | gg-two_loop_born-0 | Meac331a29c | FamBeam | C | 5 | 12 | eps^-2 | 1.62e-05 | 2 |
| D5264 | gg-two_loop_born-0 | M57ae364f57 | FamId | A | 5 | 11 | eps^-2 | 8.96e-06 | 2 |
| D5286 | gg-two_loop_born-0 | M57ae364f57 | FamBeam | A | 5 | 11 | eps^-2 | 1.28e-05 | 2 |
| D5300 | gg-two_loop_born-0 | M57ae364f57 | FamId | A | 5 | 11 | eps^-2 | 8.96e-06 | 2 |
| D5310 | gg-two_loop_born-0 | M57ae364f57 | FamBeam | A | 5 | 11 | eps^-2 | 1.28e-05 | 2 |
| D5319 | gg-two_loop_born-0 | Meac331a29c | FamId | C | 5 | 12 | eps^-2 | 6.24e-06 | 2 |
| D5322 | gg-two_loop_born-0 | M57ae364f57 | FamBeam | A | 5 | 11 | eps^-2 | 5.21e-06 | 2 |
| D5341 | gg-two_loop_born-0 | M57ae364f57 | FamBeam | A | 5 | 11 | eps^-2 | 5.21e-06 | 2 |
| D5365 | gg-two_loop_born-0 | Meac331a29c | FamId | C | 5 | 12 | eps^-2 | 6.24e-06 | 2 |
| D5394 | gg-two_loop_born-0 | Mdb2f06aa16 | FamId | A | 4 | 8 | eps^-2 | 9.35e-05 | 0 |
| D5395 | gg-two_loop_born-0 | Mdb2f06aa16 | FamId | A | 4 | 8 | eps^-2 | 1.42e-05 | 1 |
| D5415 | gg-two_loop_born-0 | M57ae364f57 | FamBeam | A | 5 | 11 | eps^-2 | 1.18e-05 | 2 |
| D5429 | gg-two_loop_born-0 | M57ae364f57 | FamBeam | A | 5 | 11 | eps^-2 | 1.18e-05 | 2 |
| D5433 | gg-two_loop_born-0 | M57ae364f57 | FamBeam | A | 5 | 9 | eps^-2 | 4.81e-05 | 0 |
| D5440 | gg-two_loop_born-0 | Meac331a29c | FamBeam | C | 5 | 12 | eps^-2 | 1.33e-05 | 2 |
| D5441 | gg-two_loop_born-0 | M57ae364f57 | FamId | A | 5 | 11 | eps^-2 | 4.66e-06 | 2 |
| D5460 | gg-two_loop_born-0 | M57ae364f57 | FamBeamHeavy | A | 5 | 7 | eps^-2 | 4.61e-04 | 1 |
| D5462 | gg-two_loop_born-0 | M57ae364f57 | FamId | A | 5 | 11 | eps^-2 | 4.66e-06 | 2 |
| D5483 | gg-two_loop_born-0 | M57ae364f57 | FamId | A | 5 | 9 | eps^-2 | 5.13e-04 | 0 |
| D5484 | gg-two_loop_born-0 | Meac331a29c | FamBeam | C | 5 | 12 | eps^-2 | 1.33e-05 | 2 |
| D5515 | gg-two_loop_born-0 | Mdb2f06aa16 | FamHeavy | A | 4 | 8 | eps^-2 | 1.70e-05 | 0 |
| D5534 | gg-two_loop_born-0 | M57ae364f57 | FamId | A | 5 | 11 | eps^-2 | 7.22e-06 | 2 |
| D5547 | gg-two_loop_born-0 | M57ae364f57 | FamId | A | 5 | 11 | eps^-2 | 7.22e-06 | 2 |
| D5552 | gg-two_loop_born-0 | M57ae364f57 | FamId | A | 5 | 9 | eps^-2 | 7.17e-05 | 0 |
| D5562 | gg-two_loop_born-0 | M57ae364f57 | FamId | A | 5 | 7 | eps^-2 | 1.07e-05 | 0 |
| D5603 | gg-two_loop_born-0 | M57ae364f57 | FamHeavy | A | 5 | 9 | eps^-2 | 5.64e-05 | 2 |
| D5605 | gg-two_loop_born-0 | M57ae364f57 | FamBeam | A | 5 | 7 | eps^-2 | 1.08e-05 | 0 |
| D5630 | gg-two_loop_born-0 | M57ae364f57 | FamBeamHeavy | A | 5 | 9 | eps^-2 | 5.08e-05 | 2 |
| D5634 | gg-two_loop_born-0 | Mdb2f06aa16 | FamHeavy | A | 4 | 8 | eps^-2 | 1.24e-04 | 1 |
| D5666 | gg-two_loop_born-0 | M57ae364f57 | FamId | A | 5 | 6 | eps^-2 | 2.84e-05 | 0 |

## Repository-wide overlap scan

At base revision `a4dedebff2b672babcb70b3ec35da58e2ea874cb`: 6,295 tracked files (4,604 plain, 1,682 gzip, 9 xz; 2,631,870,239 bytes decoded, 0 read errors), 3,832 target components (signed and unsigned). Matches at 16 or more significant digits: 0 (none). Finite-order (eps^0, eps^+1) matches at 12 or more digits: 0. Near matches at 12 to 16 digits: 592, all on eps^-2/eps^-1 Re. In-worker positive controls fired in every chunk for plain, gzip and xz.

## Dashboard move

To be applied by the dashboard steward from `catalogue_entries.json`; not by this commit: **70 x `not_started -> complete (release with label)`**.

- `gg-two_loop_born-0`: **1,673 -> 1,743 / 3,313** (+70)
- public two-loop coverage: **2,601 -> 2,671 / 4,482 (59.6%)** (dashboard tables at the base revision plus pending moves of `benchmarks/frontC-wave1-15graphs-m5a08-m477`)
- family M57ae364f57 (n_l^0): **0 -> 48 / 144** public, 96 open
- family Md553a7978f (n_l^0): **8 -> 12 / 68** public, 56 open
- family Mdb2f06aa16 (n_l^0): **0 -> 6 / 104** public, 98 open
- family Meac331a29c (n_l^0): **8 -> 20 / 62** public, 42 open
- every graph is `not_started` at the base revision; key: the composite **(stable_id, cell)**

## Verification

`python3 verify.py` (standard library only, offline) checks the pins, schema, exact stable IDs and counts, the exclusion of all 25 withheld graphs, the standing labels and disclosures, value digests and format, the outward u_abs rounding, zero flags and pole structure, the 4-chart mu-scale and raw/exp transport (Euler gamma computed in-script), the orientation and shared-pole pairs, the pole-partner allow-list, a repository guard over other benchmark value tables, and text hygiene. `python3 verify.py --list-negative-controls` lists the named controls; `--negative-control NAME` applies one in memory and exits 1 when it is detected, as required.
