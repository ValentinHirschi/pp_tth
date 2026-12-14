# Symanzik-reuse wave 1: 29 shared-pole two-loop graphs with a certified pole-partner allow-list (release with label)

Bare single-graph full SU(3) Born interferences of **29** two-loop n_l^0 graphs (17 M57ae364f57, 4 Md553a7978f, 4 Mdb2f06aa16, 4 M57ae364f57 (q qbar); cells `gg-two_loop_born-0` and `qqbar-two_loop_born-0`) at the archived 500 GeV event, orders eps^-8..eps^+1 in 4 charts (raw and exp measure x mu = m_t and mu^2 = 1 GeV^2; eps^-8..eps^-5 are numerical zeros). Every reduction is fully covered by **exact Symanzik (U, F) reuse** of HEPKit RustFlow master banks; produced HEPKit-only (RustRed, RustFlow, licensed Symbolica) by **Claude Opus 5.5** and independently certified HEPKit-only by **GPT 6.3 Astra** (99 release-with-label, 25 withhold). Public two-loop count **2,671 -> 2,700 / 4,482 (60.2%)**.

This is the shared-pole partition of the certified wave; it follows `benchmarks/symanzik-reuse-wave1-70graphs-zero-overlap` (70 zero-overlap graphs).

## failed_or_unmet_first

Release steward (Claude Opus 5.5):

- Shared poles with already published graphs (allow-listed, never finite): 2106 literal matches at 16 or more significant digits in 26 tracked files, all on eps^-2 or eps^-1 Re of the 29 graphs and all against the certified real pole partners in `pole_partner_allow_list`. No finite (eps^0, eps^+1) literal matches at 12 or more significant digits. 4150 further near matches at 12 to 16 digits are on eps^-2 or eps^-1 Re only.
- 25 of the 124 certified graphs are withheld and are not in this release or its companion: the 16 Wave 3 duplicates D1435, D1438, D1466, D1478, D1480, D1484, D1518, D1521, D1549, D1561, D1563, D1567, D3427, D3447, D3460, D3467 (covered by an earlier certification) and 9 low-precision graphs D3018, D3066, D3330, D5342, D5362, D5580, D5604, D5656, D5672. No value, u_abs or stable ID of a withheld graph is printed.
- Bank integrity, 12-key disagreement label: 12 exact Symanzik master keys have independent HEPKit RustFlow entries that disagree beyond their claimed digits, consistent with binary64 contamination of some bank entries; they agree to 16.05 digits. Every entry of a conflicted key carries effective digits = min(claimed, minimum pairwise agreement), so every graph's u_abs carries a master allowance of at least 1e-16 relative. The keys are listed in `disclosures.conflicted_symanzik_keys`.
- Eight additional master keys have understated standalone aliases from decimal formatting through binary64 (`disclosures.extra_rounding_floor`). The certification expanded those aliases for every affected contraction. All published u_abs still cover the propagated error, worst expanded / published ratio 0.9999912 over this package. On any recontraction apply the floor: For the eight extra keys use max(alias,1.12e-16*(1+abs(Re A)+abs(Im A))) before the factor of ten and propagate through the full chart convolution.
- Precision: worst certified relative uncertainty at eps^0 over the four charts is 4.837e-04 (D3686); 5 graph(s) of this package exceed 1e-4 (D3282, D3686, D3692, D3721, D3727), none exceed the 1e-3 release cut.
- Dashboard not updated by this commit (by design): 29 pending moves for the dashboard steward; public two-loop 2,671 -> 2,700 / 4,482 = 60.2%.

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
- AUTHORIZED for public benchmark release by the independent cross-model HEPKit-only certification of GPT 6.3 Astra (124 Symanzik-reuse graphs: 99 release-with-label, 25 withhold; this package is its shared-pole allow-list partition of 29 graphs), with every required standing label carried.

## Standing labels (required on every graph, verbatim)

1. Bare, gauge-dependent single-graph Born interference at archived500 only. No channel totals or counterterms.
2. One numerator exporter. Stored fresh primes 900 and 901 share the reduction checkpoint. No independent IBP reduction.
3. Single RustFlow engine. Fits A and B do not provide independent solver validation. Master reuse relies on exact Symanzik identities.
4. Keep the published three-significant-digit outward u_abs and zero flags in all four charts, eps^-8 through +1. Master reads restricted to -4 through +3. Digits beyond u_abs are informational.
5. Retain the 12-key disagreement label and apply the additional rounding floor to the eight named keys on recontraction.
6. Keep distinct stable IDs for opposite loop orientations. Disclose shared poles and crossings. Only listed real pole partners are allowed, never finite values.

## Disclosures

- **12-key disagreement label.** Retain the 12-key disagreement label: these exact Symanzik master keys have independent RustFlow bank entries that disagree beyond their claimed digits (16.05-digit agreement); effective digits = min(claimed, pairwise agreement) are used for every entry. Keys: `0471bb1a7350d40b`, `04b3ade447bbba09`, `055ade857cc195c7`, `202e4fd8a43ec85c`, `2df82554be5fcc21`, `5070fe2f7db844a8`, `565bffb6683966ed`, `65f10bd1daac9f76`, `b20c35d5d6254d38`, `b39a7d0267d10b27`, `cce6c34f11fa19ec`, `fe97065a7f9a0cab`.
- **8-key extra rounding floor.** Eight additional keys with understated standalone aliases (decimal formatting through binary64). Published u_abs already cover the expanded aliases; apply this floor on any recontraction. Keys: `1f36cf9559f02351`, `573e6e1f43dc55fb`, `589463500de6f73b`, `624fa74ac9c54ba9`, `760650b4b8e33bef`, `aeee06d7c27ec935`, `d41ee8c6388ff21a`, `e2ab7235b69ad90b`. Rule: For the eight extra keys use max(alias,1.12e-16*(1+abs(Re A)+abs(Im A))) before the factor of ten and propagate through the full chart convolution. In this package 4 graph(s) use at least one of them; the certification's expanded-alias check finds 0 shortfalls (worst expanded / published = 0.9999912).
- **Exact Symanzik master reuse provenance.** Master reuse relies on exact Symanzik (U, F) identities between integral families and charts; every reused master key is matched exactly, and the reduction residues and Laurent witnesses were re-derived exactly by the certification. Over the 124 graphs of the independent certification (99 released in this wave, 25 withheld): 868,040 fresh-prime residues re-derived with 0 mismatches, 1,432 exact licensed Symbolica Q*L == P witnesses with 0 failures, 1,664 exact (U, F) remaps with 0 failures, 42,569 independent same-key bank pairs cross-checked. For the 29 graphs of this package the producer's fresh-prime probe compared 161,724 residues (0 mismatches) and 236 nonzero-master Laurent witnesses passed.
- **Identical-orientation pairs, distinct stable IDs (never deduplicate).** 4 pair(s) with bit-identical values in every chart and order: D2748/D2752, D2784/D2786, D672/D676, D708/D710. They are distinct graphs (opposite loop orientation), each counted once in the dashboard under its own stable ID.
- **Within-set shared poles.** 9 pair(s) share pole entries only and are clearly distinct elsewhere (minimum separation 44.1 x combined u_abs): D5007/D5031 (eps^-2 re); D5007/D5253 (eps^-2 re); D5015/D5105 (eps^-2 re); D5015/D5277 (eps^-2 re); D5031/D5253 (eps^-2 re); D5105/D5277 (eps^-2 re); D5559/D5581 (eps^-2 re); D5559/D5653 (eps^-2 re); D5581/D5653 (eps^-2 re).
- **Precision rule.** max over four charts of u_abs / max(abs(Re), abs(Im)) at eps^0, including numerical zeros. Cut at 1e-3 before rounding.
- **Analytic threshold.** The 4e-48 analytic threshold applies to clean high-precision A values. Lower-precision B fits are diagnostics, with a worst analytic difference of 1.178e-23. The allowances are empirical.

## Pole-partner allow-list (certified real pole partners only; never eps^0 or eps^+1)

| graph | cell | order | partners (display name, cell, stable ID) |
|---|---|---|---|
| D2748 | gg-two_loop_born-0 | eps^-2 Re | D0429 (gg-two_loop_born-1, `fafbe2155cbdb307fd5798ef5057803e`); D0439 (gg-two_loop_born-1, `95b3acea69a4d6edaabfbe274766e614`); D2743 wrong-host control (gg-two_loop_born-0, `5481901913d3fda1b040fcf92c353a5c`) |
| D2752 | gg-two_loop_born-0 | eps^-2 Re | D0429 (gg-two_loop_born-1, `fafbe2155cbdb307fd5798ef5057803e`); D0439 (gg-two_loop_born-1, `95b3acea69a4d6edaabfbe274766e614`); D2743 wrong-host control (gg-two_loop_born-0, `5481901913d3fda1b040fcf92c353a5c`) |
| D2784 | gg-two_loop_born-0 | eps^-2 Re | D0369 (gg-two_loop_born-1, `182c6267ddc86c0dcb308b42c364d744`); D0370 (gg-two_loop_born-1, `0ad6dcfd70d5fae32b74ec984f41185a`); D0430 (gg-two_loop_born-1, `38808d8276347a5337e6095042e22446`); D0447 (gg-two_loop_born-1, `9d73d589e5637b3bc5c2351dac9f701e`); D2743 (gg-two_loop_born-0, `5481901913d3fda1b040fcf92c353a5c`) |
| D2786 | gg-two_loop_born-0 | eps^-2 Re | D0369 (gg-two_loop_born-1, `182c6267ddc86c0dcb308b42c364d744`); D0370 (gg-two_loop_born-1, `0ad6dcfd70d5fae32b74ec984f41185a`); D0430 (gg-two_loop_born-1, `38808d8276347a5337e6095042e22446`); D0447 (gg-two_loop_born-1, `9d73d589e5637b3bc5c2351dac9f701e`); D2743 (gg-two_loop_born-0, `5481901913d3fda1b040fcf92c353a5c`) |
| D2904 | gg-two_loop_born-0 | eps^-2 Re | D0373 (gg-two_loop_born-1, `f7e8afd040e723c079a0051e1c0e774d`) |
| D3188 | gg-two_loop_born-0 | eps^-2 Re | D0381 (gg-two_loop_born-1, `c40a35d6e2b4cd24d71fea2bd6948889`) |
| D3282 | gg-two_loop_born-0 | eps^-2 Re | D0343 (gg-two_loop_born-0, `0a7566118625d3c212abca66a4432127`); D2928 (gg-two_loop_born-0, `87321099c17aec36032852b01e73af43`) |
| D3294 | gg-two_loop_born-0 | eps^-2 Re | D0382 (gg-two_loop_born-1, `612173df2e76a5f46ff84b79186f27d5`) |
| D3686 | gg-two_loop_born-0 | eps^-1 Re | D3707 (gg-two_loop_born-0, `c874d08603f96711bee5c24d76d655f4`) |
| D3692 | gg-two_loop_born-0 | eps^-1 Re | D3728 (gg-two_loop_born-0, `5ebbe761cefdc6113123a0f16894b7d0`) |
| D3721 | gg-two_loop_born-0 | eps^-1 Re | D3672 (gg-two_loop_born-0, `ef5ff0dc5ec3cee11ca4cd78a8a4a274`) |
| D3727 | gg-two_loop_born-0 | eps^-1 Re | D3693 (gg-two_loop_born-0, `2be3944c87e567618ee2ac1c9a630450`) |
| D5007 | gg-two_loop_born-0 | eps^-2 Re | D0954 (gg-two_loop_born-1, `a1ce2b0433cc0a30d2bd34e5272fff19`) |
| D5015 | gg-two_loop_born-0 | eps^-2 Re | D0907 (gg-two_loop_born-1, `ed25504e632fdb6484c418b33f0406f9`); D0913 (gg-two_loop_born-1, `0e75f675dcca28aa5d4f33d2d702570b`); D0919 (gg-two_loop_born-1, `e7871c1be43727325af4dd640c4c7c33`) |
| D5031 | gg-two_loop_born-0 | eps^-2 Re | D0954 (gg-two_loop_born-1, `a1ce2b0433cc0a30d2bd34e5272fff19`) |
| D5105 | gg-two_loop_born-0 | eps^-2 Re | D0907 (gg-two_loop_born-1, `ed25504e632fdb6484c418b33f0406f9`); D0913 (gg-two_loop_born-1, `0e75f675dcca28aa5d4f33d2d702570b`); D0919 (gg-two_loop_born-1, `e7871c1be43727325af4dd640c4c7c33`) |
| D5253 | gg-two_loop_born-0 | eps^-2 Re | D0954 (gg-two_loop_born-1, `a1ce2b0433cc0a30d2bd34e5272fff19`) |
| D5277 | gg-two_loop_born-0 | eps^-2 Re | D0907 (gg-two_loop_born-1, `ed25504e632fdb6484c418b33f0406f9`); D0913 (gg-two_loop_born-1, `0e75f675dcca28aa5d4f33d2d702570b`); D0919 (gg-two_loop_born-1, `e7871c1be43727325af4dd640c4c7c33`) |
| D5400 | gg-two_loop_born-0 | eps^-1 Re | D1071 (gg-two_loop_born-1, `56644004627e11f5d7e73b960b441c56`) |
| D5514 | gg-two_loop_born-0 | eps^-1 Re | D1077 (gg-two_loop_born-1, `ac68964f3a694efb6150d72b6e7eb1dc`) |
| D5514 | gg-two_loop_born-0 | eps^-2 Re | D1077 (gg-two_loop_born-1, `ac68964f3a694efb6150d72b6e7eb1dc`) |
| D5520 | gg-two_loop_born-0 | eps^-1 Re | D1082 (gg-two_loop_born-1, `f9c5019f2ffe4245204db6240569d8da`) |
| D5520 | gg-two_loop_born-0 | eps^-2 Re | D1082 (gg-two_loop_born-1, `f9c5019f2ffe4245204db6240569d8da`) |
| D5559 | gg-two_loop_born-0 | eps^-2 Re | D0955 (gg-two_loop_born-1, `024a121498813eaeff8504340d636ad7`); D0972 (gg-two_loop_born-1, `0292ecf5f17ab4c6aac922d3fb9da84f`) |
| D5581 | gg-two_loop_born-0 | eps^-2 Re | D0955 (gg-two_loop_born-1, `024a121498813eaeff8504340d636ad7`); D0972 (gg-two_loop_born-1, `0292ecf5f17ab4c6aac922d3fb9da84f`) |
| D5641 | gg-two_loop_born-0 | eps^-1 Re | D1095 (gg-two_loop_born-1, `ad39d5028f49089d527e28877e93fea2`) |
| D5641 | gg-two_loop_born-0 | eps^-2 Re | D1095 (gg-two_loop_born-1, `ad39d5028f49089d527e28877e93fea2`) |
| D5653 | gg-two_loop_born-0 | eps^-2 Re | D0955 (gg-two_loop_born-1, `024a121498813eaeff8504340d636ad7`); D0972 (gg-two_loop_born-1, `0292ecf5f17ab4c6aac922d3fb9da84f`) |
| D672 | qqbar-two_loop_born-0 | eps^-2 Re | D130 (qqbar-two_loop_born-1, `3f8ba536985535b540cbd9b7e5851cf0`); D132 (qqbar-two_loop_born-1, `b50f3a92d5ec52c3d8c8490254d4aa32`); D144 (qqbar-two_loop_born-1, `ff3ff5e96c91ce73289846f6cf22159a`); D151 (qqbar-two_loop_born-1, `77b16d954add33751750ce26f7ac97a8`); D660 (qqbar-two_loop_born-0, `96f445836b6a19913a9909ccc0bd9704`) |
| D676 | qqbar-two_loop_born-0 | eps^-2 Re | D130 (qqbar-two_loop_born-1, `3f8ba536985535b540cbd9b7e5851cf0`); D132 (qqbar-two_loop_born-1, `b50f3a92d5ec52c3d8c8490254d4aa32`); D144 (qqbar-two_loop_born-1, `ff3ff5e96c91ce73289846f6cf22159a`); D151 (qqbar-two_loop_born-1, `77b16d954add33751750ce26f7ac97a8`); D660 (qqbar-two_loop_born-0, `96f445836b6a19913a9909ccc0bd9704`) |
| D708 | qqbar-two_loop_born-0 | eps^-2 Re | D128 (qqbar-two_loop_born-1, `e1e3dca2c30420d9f3c884d7a4910d4c`); D156 (qqbar-two_loop_born-1, `0274f0565d6a30a1086e011c1f3dfb0c`); D667 (qqbar-two_loop_born-0, `b3ec3e0421c5442b1d935fcf18a465f2`) |
| D710 | qqbar-two_loop_born-0 | eps^-2 Re | D128 (qqbar-two_loop_born-1, `e1e3dca2c30420d9f3c884d7a4910d4c`); D156 (qqbar-two_loop_born-1, `0274f0565d6a30a1086e011c1f3dfb0c`); D667 (qqbar-two_loop_born-0, `b3ec3e0421c5442b1d935fcf18a465f2`) |

The release-time scan reproduces every certified match: 2106 literal matches at 16 or more significant digits, all on eps^-2/eps^-1 Re against these partners, in the files listed in `identity.json` (`zero_overlap.allow_listed_files_by_graph`).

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

u_abs = ROUND_CEILING to 3 significant digits of (u_abs_hkc_6sf + 0.5 unit in its 6th significant digit); u_abs_hkc_6sf is the contraction's 6-significant-digit print of the exact propagated bound; numerical_zero = max(|Re|, |Im|) <= u_abs; u_rel = u_abs / max(|Re|, |Im|) (4 significant digits) on significant entries. Digits beyond u_abs are informational. The release audit confirms 0 outward-rounding shortfalls over all 1,160 chart x order entries, 0 zero-flag violations, every eps^-8..eps^-5 entry a numerical zero, and 4-chart mu-scale / raw-exp transport closing to 8.206e-185 relative (limit 1e-150).

Uncertainty: hkc u_abs = K sum_k |f_k| sum_r |rho| (10 alias + |A-B| + (|re|+|im|) 10^-(digits-1)) + |route A - route B|; published u_abs = ROUND_CEILING to 3 sig. figs of (hkc 6-sf value + 0.5 ulp_6) >= exact propagated bound

## Graphs

| graph | cell | family | chart | front | lines | masters | leading order | worst rel. u at eps^0 | extra floor keys |
|---|---|---|---|---|---|---|---|---|---|
| D2748 | gg-two_loop_born-0 | M57ae364f57 | FamId | A | 4 | 6 | eps^-2 | 8.92e-12 | 0 |
| D2752 | gg-two_loop_born-0 | M57ae364f57 | FamId | A | 4 | 6 | eps^-2 | 8.92e-12 | 0 |
| D2784 | gg-two_loop_born-0 | M57ae364f57 | FamId | A | 4 | 6 | eps^-2 | 8.90e-12 | 0 |
| D2786 | gg-two_loop_born-0 | M57ae364f57 | FamId | A | 4 | 6 | eps^-2 | 8.90e-12 | 0 |
| D2904 | gg-two_loop_born-0 | M57ae364f57 | FamBeam | A | 6 | 10 | eps^-2 | 1.83e-05 | 0 |
| D3188 | gg-two_loop_born-0 | M57ae364f57 | FamId | A | 6 | 10 | eps^-2 | 1.81e-05 | 0 |
| D3282 | gg-two_loop_born-0 | M57ae364f57 | FamId | A | 6 | 14 | eps^-2 | 2.23e-04 | 0 |
| D3294 | gg-two_loop_born-0 | M57ae364f57 | FamId | A | 6 | 10 | eps^-2 | 1.85e-05 | 0 |
| D3686 | gg-two_loop_born-0 | Md553a7978f | FamId | J | 5 | 13 | eps^-1 | 4.84e-04 | 0 |
| D3692 | gg-two_loop_born-0 | Md553a7978f | FamHeavy | J | 5 | 13 | eps^-1 | 4.44e-04 | 1 |
| D3721 | gg-two_loop_born-0 | Md553a7978f | FamBeam | J | 5 | 13 | eps^-1 | 3.76e-04 | 0 |
| D3727 | gg-two_loop_born-0 | Md553a7978f | FamBeamHeavy | J | 5 | 13 | eps^-1 | 3.84e-04 | 1 |
| D5007 | gg-two_loop_born-0 | M57ae364f57 | FamBeam | A | 5 | 7 | eps^-2 | 1.06e-05 | 0 |
| D5015 | gg-two_loop_born-0 | M57ae364f57 | FamId | A | 5 | 7 | eps^-2 | 1.08e-05 | 0 |
| D5031 | gg-two_loop_born-0 | M57ae364f57 | FamId | A | 5 | 7 | eps^-2 | 1.09e-05 | 0 |
| D5105 | gg-two_loop_born-0 | M57ae364f57 | FamBeam | A | 5 | 7 | eps^-2 | 1.07e-05 | 0 |
| D5253 | gg-two_loop_born-0 | M57ae364f57 | FamId | A | 5 | 6 | eps^-2 | 2.84e-05 | 0 |
| D5277 | gg-two_loop_born-0 | M57ae364f57 | FamId | A | 5 | 6 | eps^-2 | 2.84e-05 | 0 |
| D5400 | gg-two_loop_born-0 | Mdb2f06aa16 | FamId | A | 4 | 8 | eps^-2 | 1.47e-05 | 0 |
| D5514 | gg-two_loop_born-0 | Mdb2f06aa16 | FamHeavy | A | 4 | 8 | eps^-2 | 1.38e-05 | 1 |
| D5520 | gg-two_loop_born-0 | Mdb2f06aa16 | FamHeavy | A | 4 | 8 | eps^-2 | 1.69e-05 | 0 |
| D5559 | gg-two_loop_born-0 | M57ae364f57 | FamBeam | A | 5 | 7 | eps^-2 | 1.09e-05 | 0 |
| D5581 | gg-two_loop_born-0 | M57ae364f57 | FamId | A | 5 | 7 | eps^-2 | 1.06e-05 | 0 |
| D5641 | gg-two_loop_born-0 | Mdb2f06aa16 | FamId | A | 4 | 8 | eps^-2 | 9.72e-06 | 1 |
| D5653 | gg-two_loop_born-0 | M57ae364f57 | FamId | A | 5 | 6 | eps^-2 | 2.84e-05 | 0 |
| D672 | qqbar-two_loop_born-0 | M57ae364f57 | FamId | A | 4 | 6 | eps^-2 | 8.90e-12 | 0 |
| D676 | qqbar-two_loop_born-0 | M57ae364f57 | FamId | A | 4 | 6 | eps^-2 | 8.90e-12 | 0 |
| D708 | qqbar-two_loop_born-0 | M57ae364f57 | FamId | A | 4 | 6 | eps^-2 | 8.91e-12 | 0 |
| D710 | qqbar-two_loop_born-0 | M57ae364f57 | FamId | A | 4 | 6 | eps^-2 | 8.91e-12 | 0 |

## Repository-wide overlap scan

At base revision `56209983cbfa07600c15f6de476d8331a95f88b6`: 6,303 tracked files (4,612 plain, 1,682 gzip, 9 xz; 2,633,459,613 bytes decoded, 0 read errors), 1,536 target components (signed and unsigned). Matches at 16 or more significant digits: 2106 (all allow-listed pole partners). Finite-order (eps^0, eps^+1) matches at 12 or more digits: 0. Near matches at 12 to 16 digits: 4150, all on eps^-2/eps^-1 Re. In-worker positive controls fired in every chunk for plain, gzip and xz.

## Dashboard move

To be applied by the dashboard steward from `catalogue_entries.json`; not by this commit: **29 x `not_started -> complete (release with label)`**.

- `gg-two_loop_born-0`: **1,743 -> 1,768 / 3,313** (+25)
- `qqbar-two_loop_born-0`: **398 -> 402 / 639** (+4)
- public two-loop coverage: **2,671 -> 2,700 / 4,482 (60.2%)** (dashboard tables at the base revision plus pending moves of `benchmarks/frontC-wave1-15graphs-m5a08-m477`, `benchmarks/symanzik-reuse-wave1-70graphs-zero-overlap`)
- family M57ae364f57 (n_l^0): **48 -> 69 / 144** public, 75 open
- family Md553a7978f (n_l^0): **12 -> 16 / 68** public, 52 open
- family Mdb2f06aa16 (n_l^0): **6 -> 10 / 104** public, 94 open
- every graph is `not_started` at the base revision; key: the composite **(stable_id, cell)**

## Verification

`python3 verify.py` (standard library only, offline) checks the pins, schema, exact stable IDs and counts, the exclusion of all 25 withheld graphs, the standing labels and disclosures, value digests and format, the outward u_abs rounding, zero flags and pole structure, the 4-chart mu-scale and raw/exp transport (Euler gamma computed in-script), the orientation and shared-pole pairs, the pole-partner allow-list, a repository guard over other benchmark value tables, and text hygiene. `python3 verify.py --list-negative-controls` lists the named controls; `--negative-control NAME` applies one in memory and exits 1 when it is detected, as required.
