# Symanzik wave 4: 66 shared-pole two-loop graphs, 48 gg + 18 q qbar, with a certified pole-partner allow-list (release with label)

Bare single-graph full SU(3) Born interferences of **66** two-loop n_l^0 graphs (18 Mdb2f06aa16, 13 M57ae364f57, 8 M7aef0889cb, 8 M7aef0889cb (q qbar), 5 Md553a7978f, 2 M1806345ba8, 2 M4d183e662a, 2 M1806345ba8 (q qbar), 2 M4d183e662a (q qbar), 2 M57ae364f57 (q qbar), 2 Md553a7978f (q qbar), 2 Mdb2f06aa16 (q qbar); cells `gg-two_loop_born-0` and `qqbar-two_loop_born-0`) at the archived 500 GeV event, orders eps^-8..eps^+1 in 4 charts (raw and exp measure x mu = m_t and mu^2 = 1 GeV^2; eps^-8..eps^-5 are numerical zeros). Every reduction is fully covered by **exact Symanzik (U, F) reuse** of HEPKit RustFlow master banks. Produced HEPKit-only by **GPT 6.3 Astra** and independently certified, fresh-context and cross-model, by **Claude Opus 5.5** (104 release-with-label (38 zero-overlap + 66 shared-pole allow-list), 5 withheld). Public two-loop count **2,744 -> 2,810 / 4,482 (62.7%)**.

This is the shared-pole partition of the certified wave; it follows `benchmarks/symanzik-wave4-38graphs-zero-overlap` (38 zero-overlap graphs).

## failed_or_unmet_first

Release steward (Claude Opus 5.5):

- Shared poles with already published graphs (allow-listed, never finite): 2319 literal matches at 16 or more significant digits in 48 tracked files, all at eps^-3, eps^-2 or eps^-1 of the 66 graphs and all against the certified real pole partners in `pole_partner_allow_list` (including the eps^-2 partners D3385 of D3018 and D3480 of D3066 from the Front F wave 2 release). 53 of the 66 graphs have 16+ digit matches; the other 13 (D345, D357, D364, D373, D571, D575, D593, D596, D694, D715, D2770, D2791, D5556) match their certified partners at 12 to 16 digits only. No finite (eps^0, eps^+1) literal matches at 12 or more significant digits. 7420 near matches at 12 to 16 digits are at pole orders only, each against a certified partner.
- 5 of the 109 harvested graphs are withheld and are in neither this release nor its companion: D3330, D3447, D3644, D3655, D5672 (gg; eps^0 relative uncertainty above the 1e-3 release cut, two of them numerically zero at eps^0; D3447 is also held in the Front C wave 1 release). No value, u_abs or stable ID of a withheld graph is printed; `verify.py` proves this with SHA-256 digests of their keys and value components.
- Shared eps^-2 Re with a withheld graph: D5604 with D5672. The released graph's own eps^-2 Re is printed as its value and coincides with the withheld graph's pole. They are distinct graphs; only the display name of the withheld graph is given.
- Intra-batch pairs: 5 identical-orientation pair(s) (bit-identical values in every chart and order, distinct stable IDs, never deduplicate) and 4 eps^-2 crossing pair(s) of the certification fall in this package; a per-component audit finds 13 further pair(s) sharing only single pole components (eps^-3..eps^-1).
- 14-digit label: 10 graph(s) of this package consume one of three 14-verified-digit tadpole x bubble master fits that agree with their closed forms to 3.9e-33, about 20 orders inside their own allowances; all bounds are unaffected.
- Precision: worst certified relative uncertainty at eps^0 over the four charts is 3.222e-04 (D1820); 1 graph(s) of this package exceed 1e-4 (D1820), none reach the 1e-3 release cut.
- Dashboard not updated by this commit (by design): 66 pending moves for the dashboard steward; public two-loop 2,744 -> 2,810 / 4,482 = 62.7%.

Independent cross-model certification (Claude Opus 5.5), failed_or_unmet_first restated for the public record:

- Withhold 5 gg graphs (D5672, D3330, D3644, D3655, D3447): eps^0 relative uncertainty (maximum over the four charts, before rounding) above the 1e-3 cut; D3644 and D3655 are numerically zero at eps^0 in every chart; D3447 is also held in the Front C wave 1 release. No value, u_abs or stable ID of these graphs may be published.
- The repository head advanced twice during the certification (116cc3b8 -> ee6c2c81 dashboard v59 recount -> 5c702480 Front F wave 2 6-graph release); the input, contraction and overlap gates were rerun at the final head with an unchanged outcome (38 / 66 / 5).
- Analytic <= 4e-48 holds for every clean 20-digit key and the double tadpole (worst 9.526e-74). Three consumed 14-verified-digit tadpole x bubble fits agree with their closed forms only to 3.872e-33 (route A), about 20 orders inside their own allowances (~1e-13) and not a binary64 signature, so all bounds are unaffected. They are used by 29 graphs.
- The contraction's hkc 6-digit u_abs print under-covers the exact declared formula in 1521 of 4360 entries (7th-digit rounding). The producer's published 6-digit u_abs covers it in every entry, including eps^-8..-5 (max formula / published 0.9999995). The release takes u_abs and zero flags for all eps^-8..+1 from the certified three-significant-digit outward table; 0 zero flags change relative to the 6-digit print.
- 200 of 13371 overlap hits resolve their partner from the nearest preceding graph name in released-package text (README / verify.py / catalogue); all 200 are confirmed by a JSON-resolved hit on the same entry and partner.
- The producer's count of 19,467 Laurent coefficients covers all 109 harvested graphs; the 104 released graphs have 18,478 (0 mismatches either way). The 8,560,732 fresh-prime residues cover all 498 harvested reductions.
- New pole partners appeared with the 5c702480 release: D3018 eps^-2 with D3385 (39.44 digits) and D3066 eps^-2 with D3480 (39.33 digits). They are real eps^-2 partners in a committed release whose dashboard move is pending, and they are in the allow-list.
- The Front A local cross-model reference had no pinned SHA-256; it was recorded by digest and is used for parity only.

Producer (GPT 6.3 Astra), failed_or_unmet_first restated for the public record:

- Finite-order relative uncertainty at or above 1e-3 on at least one chart: hold D5672, D3330, D3644, D3655, D3447.
- The requested precision refresh remains partial (20 disputed master keys refreshed with two independent 20/22-digit adaptive runs; 18 of them consumed here).
- Fewer than 550 completed paired reductions on the selected fronts at the snapshot (498 harvested).
- The full eligible reduction pool is not closed. No Front F, Stage 1, unverified numerator substitution or unvalidated fits were used.

## Credits and authorization

- Producer: **GPT 6.3 Astra** (global Symanzik wave 4 harvest: HEPKit RustRed reductions, exact Symanzik master reuse, hkc contraction, outward publication).
- Independent cross-model certification: **Claude Opus 5.5** (109 graphs, fresh context; verdict 104 release-with-label (38 zero-overlap + 66 shared-pole allow-list), 5 withheld).
- Cross-model parity: the certification compared the harvested values with two independent references: Front B fast 16-digit run (8 graphs, max pull 6.9e-6) and Front A local run (25 graphs, 23 of them released in this wave, max pull 0.0197); pull = |difference| / combined u_abs.
- Release packaging and the release-time audits (outward u_abs, zero flags, chart transport, pairs, repository-wide overlap scan): **Claude Opus 5.5**.
- AUTHORIZED for public benchmark release by the independent cross-model certification of Claude Opus 5.5 (104 release-with-label (38 zero-overlap + 66 shared-pole allow-list), 5 withheld; this package is its shared-pole allow-list partition of 66 graphs), with every required standing label carried.

## Standing labels (required on every graph, verbatim)

1. Bare, gauge-dependent single-graph Born interference at archived500 only. No channel totals or counterterms.
2. One numerator exporter. Stored fresh primes 900 and 901 share the reduction checkpoint. No independent IBP reduction.
3. Single RustFlow engine (bank4). Fits A and B do not provide independent solver validation. Master reuse relies on exact Symanzik (U,F) identities (1757 bank masters, 209 keys, 0 failures).
4. Keep three-significant-digit outward u_abs and zero flags in all four charts, eps^-8 through +1, from u_abs_outward_3sig_eps_m8_p1 in this manifest. Do not reuse the hkc 6-digit print. Master reads are restricted to -4 through +3. Digits beyond u_abs are informational.
5. Precision-refresh label: the 20 disputed keys were refreshed with two independent 20/22-digit adaptive bank4 runs (18 consumed here). Three consumed 14-digit tadpole x bubble fits agree with closed forms at ~1e-33 (inside their allowances).
6. Keep distinct stable IDs for the 10 intra-batch identical-orientation pairs and disclose the 4 intra-batch eps^-2 crossing pairs listed in intra_batch_pairs. Only the listed real pole partners (eps^-3, eps^-2, eps^-1) are allowed, never eps^0 or eps^+1.
7. Empirical uncertainties. Values (re, im) come from the producer results files pinned in input_sha256. Independent 210-digit re-contraction agrees to >= 184.4 digits of scale.

## Disclosures

- **Certified intra-batch pairs (whole wave).** 10 identical-orientation pairs (distinct stable IDs, never deduplicate): D2777/D2778, D2945/D2948, D2951/D2971, D701/D702, D1256/D1268, D1275/D1284, D345/D357, D364/D373, D2749/D2765, D673/D689. 4 eps^-2 crossing pairs: D1447/D1538, D1455/D1530, D1485/D1573, D1490/D1568. In this package: 5 identical-orientation and 4 crossing pair(s).
- **Per-component pole coincidences.** The release audit compares every significant component separately and finds 17 pair(s) in this package sharing pole components only (eps^-3..eps^-1), distinct elsewhere: D675/D678 (eps^-2 re); D711/D712 (eps^-2 re); D1352/D1455 (eps^-3 re); D1352/D1530 (eps^-3 re); D1356/D1447 (eps^-3 re); D1356/D1538 (eps^-3 re); D1388/D1490 (eps^-3 re); D1388/D1568 (eps^-3 re); D1391/D1485 (eps^-3 re); D1391/D1573 (eps^-3 re); D1447/D1538 (eps^-2 im, eps^-2 re, eps^-3 re); D1455/D1530 (eps^-2 im, eps^-2 re, eps^-3 re); D1485/D1573 (eps^-2 im, eps^-2 re, eps^-3 re); D1490/D1568 (eps^-2 im, eps^-2 re, eps^-3 re); D2751/D2754 (eps^-2 re); D2787/D2788 (eps^-2 re); D5580/D5656 (eps^-2 re).
- **Shared eps^-2 Re with a withheld graph.** D5604 with D5672. Only the released graph's value is printed.
- **14-digit tadpole x bubble fits.** Three consumed 14-verified-digit tadpole x bubble master fits agree with their closed forms to 3.872e-33 (route A), about 20 orders inside their own allowances and not a binary64 signature; every clean 20-digit key and the double tadpole agree to <= 4e-48 (worst 9.526e-74). All bounds are unaffected. Keys: `657beb389ff5821f`, `6ba849893e7d9cd8`, `d64830513efc2c83`. Graphs of this package using one of them: D2958, D2978, D3018, D3222, D3242, D5004, D5021, D5362, D5421, D5556.
- **Exact Symanzik master reuse provenance.** Master reuse relies on exact Symanzik (U, F) identities between integral families and charts (1757 bank masters, 209 keys, 0 failures). The certification re-derived the reduction residues at fresh primes 900 and 901 and the Laurent witnesses exactly, and re-contracted every graph independently at 210 digits. Over all 109 harvested graphs of the certification (104 released in this wave, 5 withheld): 8,560,732 fresh-prime residues over 498 reductions with 0 mismatches, 18,478 Laurent coefficients of the 104 released graphs with 0 mismatches, 1,436 exact licensed Symbolica Q*L == P witnesses with 0 failures; independent re-contraction agrees to >= 184.4 digits of scale. For the 66 graphs of this package the producer's fresh-prime probe compared 890,606 residues (0 mismatches).
- **Precision rule.** max over four charts of max(u_abs_published, u_formula_exact) / max(|Re|, |Im|) at eps^0, cut at 1e-3 before rounding

## Pole-partner allow-list (certified real pole partners only; never eps^0 or eps^+1)

The exact certified allow-list is `pole_partner_allow_list` in `results.json` (66 graphs, 267 partner entries).

| graph | cell | order | partners (display name, cell, stable ID) |
|---|---|---|---|
| D0721 | gg-two_loop_born-0 | eps^-2 | D0557 (gg-two_loop_born-0, `09221d99addd3f4b5a94a297de282f3c`); D0726 (gg-two_loop_born-0, `f4becd0a161c51372d46de9e9b293f4a`) |
| D0721 | gg-two_loop_born-0 | eps^-1 | D0726 (gg-two_loop_born-0, `f4becd0a161c51372d46de9e9b293f4a`) |
| D1244 | gg-two_loop_born-0 | eps^-2 | D0145 (gg-two_loop_born-1, `df274c88bb7219f81d1146c4211f3143`); D0741 (gg-two_loop_born-0, `da2de84feda5f4eaf7431be9de4bfabb`); D1229 (gg-two_loop_born-0, `8d11433eee5dd180fbe75ea59ec625ef`); D1245 (gg-two_loop_born-0, `c6e79b46db4c52beae249fb79f33f861`) |
| D1244 | gg-two_loop_born-0 | eps^-1 | D1245 (gg-two_loop_born-0, `c6e79b46db4c52beae249fb79f33f861`) |
| D1256 | gg-two_loop_born-0 | eps^-2 | D0020 (gg-two_loop_born-1, `d74fcb09e88bf6f192d5a123b842bb80`); D0120 (gg-two_loop_born-1, `ea66bc4c561e4e51094a6b0d4c1c4e18`); D0120 (gg-two_loop_born-0, `b2d3f89696a2fc61bac49797bc686662`); D0121 (gg-two_loop_born-0, `be278c87d9a1f6a1b291a188030532fa`); D0321 (gg-two_loop_born-0, `804f430b292085b33901343ceed8dd66`); D0443 (gg-two_loop_born-1, `02324e24e29b67cf93db7c3f123fb2e6`) |
| D1268 | gg-two_loop_born-0 | eps^-2 | D0020 (gg-two_loop_born-1, `d74fcb09e88bf6f192d5a123b842bb80`); D0120 (gg-two_loop_born-1, `ea66bc4c561e4e51094a6b0d4c1c4e18`); D0120 (gg-two_loop_born-0, `b2d3f89696a2fc61bac49797bc686662`); D0121 (gg-two_loop_born-0, `be278c87d9a1f6a1b291a188030532fa`); D0321 (gg-two_loop_born-0, `804f430b292085b33901343ceed8dd66`); D0443 (gg-two_loop_born-1, `02324e24e29b67cf93db7c3f123fb2e6`) |
| D1275 | gg-two_loop_born-0 | eps^-2 | D0022 (gg-two_loop_born-1, `4be12e2b4ba99a6198980f196ceb6d8c`); D0122 (gg-two_loop_born-1, `0df4687627c32b41463c42afadc84644`); D0122 (gg-two_loop_born-0, `82264d3ba800107dbfbee8814a9c007e`); D0123 (gg-two_loop_born-0, `9863fa92ef3b83c9ecb0be6d79f99fb6`); D0331 (gg-two_loop_born-0, `ef918e4453c468b323ae4c73dc921f92`); D0449 (gg-two_loop_born-1, `61c07916149529898bf244da22d4dee0`) |
| D1284 | gg-two_loop_born-0 | eps^-2 | D0022 (gg-two_loop_born-1, `4be12e2b4ba99a6198980f196ceb6d8c`); D0122 (gg-two_loop_born-1, `0df4687627c32b41463c42afadc84644`); D0122 (gg-two_loop_born-0, `82264d3ba800107dbfbee8814a9c007e`); D0123 (gg-two_loop_born-0, `9863fa92ef3b83c9ecb0be6d79f99fb6`); D0331 (gg-two_loop_born-0, `ef918e4453c468b323ae4c73dc921f92`); D0449 (gg-two_loop_born-1, `61c07916149529898bf244da22d4dee0`) |
| D1352 | gg-two_loop_born-0 | eps^-3 | D0124 (gg-two_loop_born-1, `6cb90dc683fe7256fee9890e793a25bb`); D0124 (gg-two_loop_born-0, `a4eddb4c96058ff12276c787a4e06ada`); D0386 (gg-two_loop_born-0, `96f232d39e15cad4697c956e0733e191`); D0424 (gg-two_loop_born-1, `a6905844ff3da80741873307299b4b54`); D3410 (gg-two_loop_born-0, `cab4462ee1b8d005dfd3c0e11d0e9e60`) |
| D1356 | gg-two_loop_born-0 | eps^-3 | D0125 (gg-two_loop_born-1, `6dbe159487ef32662a9dbbb56c34481f`); D0125 (gg-two_loop_born-0, `a0d0b3c510d3823172c0f73b5d5b9732`); D0385 (gg-two_loop_born-0, `19a040876f7f40d8d0f69f7982ed456d`); D0423 (gg-two_loop_born-1, `6ea459f2d977f78b6bbd7d1d078b3bbc`); D3392 (gg-two_loop_born-0, `b75a80c8047f807dea59590d7017cb3c`) |
| D1388 | gg-two_loop_born-0 | eps^-3 | D0126 (gg-two_loop_born-1, `8fe9a8523782b80292ee372448f1703b`); D0126 (gg-two_loop_born-0, `6b0a63109bf8f5ad90aeee37e94dc216`); D0389 (gg-two_loop_born-0, `830fb3eeece0baaa2ea92645137c4f13`); D0426 (gg-two_loop_born-1, `d98dbe0561250b1ffb65ff153c83509c`); D3490 (gg-two_loop_born-0, `7d43820d8e9067eda26c9ff527291560`) |
| D1391 | gg-two_loop_born-0 | eps^-3 | D0127 (gg-two_loop_born-1, `586b2dcb75a87492267a72ca2536efaf`); D0127 (gg-two_loop_born-0, `e6ed90754709ffb9c1e05a3bbedebf0e`); D0388 (gg-two_loop_born-0, `92528a5cb9eb8ab65cc6f8c19ff9b3db`); D0425 (gg-two_loop_born-1, `e3e51c20aff019f3e54a319c6b6530a4`); D3485 (gg-two_loop_born-0, `47df661519fd4235887e057dc16745b0`) |
| D1447 | gg-two_loop_born-0 | eps^-3 | D0125 (gg-two_loop_born-1, `6dbe159487ef32662a9dbbb56c34481f`); D0125 (gg-two_loop_born-0, `a0d0b3c510d3823172c0f73b5d5b9732`); D0385 (gg-two_loop_born-0, `19a040876f7f40d8d0f69f7982ed456d`); D0423 (gg-two_loop_born-1, `6ea459f2d977f78b6bbd7d1d078b3bbc`); D3392 (gg-two_loop_born-0, `b75a80c8047f807dea59590d7017cb3c`) |
| D1447 | gg-two_loop_born-0 | eps^-2 | D0128 (gg-two_loop_born-1, `fe791035d566558a938cec76eeb61b07`) |
| D1455 | gg-two_loop_born-0 | eps^-3 | D0124 (gg-two_loop_born-1, `6cb90dc683fe7256fee9890e793a25bb`); D0124 (gg-two_loop_born-0, `a4eddb4c96058ff12276c787a4e06ada`); D0386 (gg-two_loop_born-0, `96f232d39e15cad4697c956e0733e191`); D0424 (gg-two_loop_born-1, `a6905844ff3da80741873307299b4b54`); D3410 (gg-two_loop_born-0, `cab4462ee1b8d005dfd3c0e11d0e9e60`) |
| D1455 | gg-two_loop_born-0 | eps^-2 | D0129 (gg-two_loop_born-1, `0abb6b44d66fb13a5b3e92cd1e84fe5b`) |
| D1485 | gg-two_loop_born-0 | eps^-3 | D0127 (gg-two_loop_born-1, `586b2dcb75a87492267a72ca2536efaf`); D0127 (gg-two_loop_born-0, `e6ed90754709ffb9c1e05a3bbedebf0e`); D0388 (gg-two_loop_born-0, `92528a5cb9eb8ab65cc6f8c19ff9b3db`); D0425 (gg-two_loop_born-1, `e3e51c20aff019f3e54a319c6b6530a4`); D3485 (gg-two_loop_born-0, `47df661519fd4235887e057dc16745b0`) |
| D1485 | gg-two_loop_born-0 | eps^-2 | D0130 (gg-two_loop_born-1, `020a7b681802b4e698e8c751ff20cd77`) |
| D1490 | gg-two_loop_born-0 | eps^-3 | D0126 (gg-two_loop_born-1, `8fe9a8523782b80292ee372448f1703b`); D0126 (gg-two_loop_born-0, `6b0a63109bf8f5ad90aeee37e94dc216`); D0389 (gg-two_loop_born-0, `830fb3eeece0baaa2ea92645137c4f13`); D0426 (gg-two_loop_born-1, `d98dbe0561250b1ffb65ff153c83509c`); D3490 (gg-two_loop_born-0, `7d43820d8e9067eda26c9ff527291560`) |
| D1490 | gg-two_loop_born-0 | eps^-2 | D0131 (gg-two_loop_born-1, `aa71629120458996bcfdca45928d7fdb`) |
| D1530 | gg-two_loop_born-0 | eps^-3 | D0124 (gg-two_loop_born-1, `6cb90dc683fe7256fee9890e793a25bb`); D0124 (gg-two_loop_born-0, `a4eddb4c96058ff12276c787a4e06ada`); D0386 (gg-two_loop_born-0, `96f232d39e15cad4697c956e0733e191`); D0424 (gg-two_loop_born-1, `a6905844ff3da80741873307299b4b54`); D3410 (gg-two_loop_born-0, `cab4462ee1b8d005dfd3c0e11d0e9e60`) |
| D1530 | gg-two_loop_born-0 | eps^-2 | D0129 (gg-two_loop_born-1, `0abb6b44d66fb13a5b3e92cd1e84fe5b`) |
| D1538 | gg-two_loop_born-0 | eps^-3 | D0125 (gg-two_loop_born-1, `6dbe159487ef32662a9dbbb56c34481f`); D0125 (gg-two_loop_born-0, `a0d0b3c510d3823172c0f73b5d5b9732`); D0385 (gg-two_loop_born-0, `19a040876f7f40d8d0f69f7982ed456d`); D0423 (gg-two_loop_born-1, `6ea459f2d977f78b6bbd7d1d078b3bbc`); D3392 (gg-two_loop_born-0, `b75a80c8047f807dea59590d7017cb3c`) |
| D1538 | gg-two_loop_born-0 | eps^-2 | D0128 (gg-two_loop_born-1, `fe791035d566558a938cec76eeb61b07`) |
| D1568 | gg-two_loop_born-0 | eps^-3 | D0126 (gg-two_loop_born-1, `8fe9a8523782b80292ee372448f1703b`); D0126 (gg-two_loop_born-0, `6b0a63109bf8f5ad90aeee37e94dc216`); D0389 (gg-two_loop_born-0, `830fb3eeece0baaa2ea92645137c4f13`); D0426 (gg-two_loop_born-1, `d98dbe0561250b1ffb65ff153c83509c`); D3490 (gg-two_loop_born-0, `7d43820d8e9067eda26c9ff527291560`) |
| D1568 | gg-two_loop_born-0 | eps^-2 | D0131 (gg-two_loop_born-1, `aa71629120458996bcfdca45928d7fdb`) |
| D1573 | gg-two_loop_born-0 | eps^-3 | D0127 (gg-two_loop_born-1, `586b2dcb75a87492267a72ca2536efaf`); D0127 (gg-two_loop_born-0, `e6ed90754709ffb9c1e05a3bbedebf0e`); D0388 (gg-two_loop_born-0, `92528a5cb9eb8ab65cc6f8c19ff9b3db`); D0425 (gg-two_loop_born-1, `e3e51c20aff019f3e54a319c6b6530a4`); D3485 (gg-two_loop_born-0, `47df661519fd4235887e057dc16745b0`) |
| D1573 | gg-two_loop_born-0 | eps^-2 | D0130 (gg-two_loop_born-1, `020a7b681802b4e698e8c751ff20cd77`) |
| D1820 | gg-two_loop_born-0 | eps^-1 | D1825 (gg-two_loop_born-0, `472563274fcda24f9d0be352c1ddb55c`) |
| D2751 | gg-two_loop_born-0 | eps^-2 | D0367 (gg-two_loop_born-1, `649e54037af8f7055eebf58504df24cc`); D0367 (gg-two_loop_born-0, `f89c791a311ef31e87636c9734f25c1b`); D0438 (gg-two_loop_born-1, `0e5d2b1bae024d95fc4ef367e724e794`); D2759 (gg-two_loop_born-0, `0b3d924988d330c5da4cb50c56c60224`) |
| D2754 | gg-two_loop_born-0 | eps^-2 | D0367 (gg-two_loop_born-1, `649e54037af8f7055eebf58504df24cc`); D0367 (gg-two_loop_born-0, `f89c791a311ef31e87636c9734f25c1b`); D0438 (gg-two_loop_born-1, `0e5d2b1bae024d95fc4ef367e724e794`); D2759 (gg-two_loop_born-0, `0b3d924988d330c5da4cb50c56c60224`) |
| D2770 | gg-two_loop_born-0 | eps^-1 | D0443 (gg-two_loop_born-0, `c9c1f6da39752b6103ce41c8e4a829ba`); D0443 (gg-two_loop_born-1, `02324e24e29b67cf93db7c3f123fb2e6`) |
| D2787 | gg-two_loop_born-0 | eps^-2 | D0371 (gg-two_loop_born-1, `a0cc0a85615d5425ec05689310426988`); D0371 (gg-two_loop_born-0, `d870826eb5986b48bbfbe764c981f119`); D0446 (gg-two_loop_born-1, `52f22bbcb85d097d4b1f21be80320560`); D2792 (gg-two_loop_born-0, `8370e67bc0bd5b9f25259c9e8a92a8be`) |
| D2788 | gg-two_loop_born-0 | eps^-2 | D0371 (gg-two_loop_born-1, `a0cc0a85615d5425ec05689310426988`); D0371 (gg-two_loop_born-0, `d870826eb5986b48bbfbe764c981f119`); D0446 (gg-two_loop_born-1, `52f22bbcb85d097d4b1f21be80320560`); D2792 (gg-two_loop_born-0, `8370e67bc0bd5b9f25259c9e8a92a8be`) |
| D2791 | gg-two_loop_born-0 | eps^-1 | D0449 (gg-two_loop_born-0, `bdf3da4f58c621abf4177822e2622404`); D0449 (gg-two_loop_born-1, `61c07916149529898bf244da22d4dee0`) |
| D2951 | gg-two_loop_born-0 | eps^-2 | D2942 (gg-two_loop_born-0, `f1d852dbc54a6f8b58c1227fd9ba4a8a`) |
| D2958 | gg-two_loop_born-0 | eps^-3 | D2897 (gg-two_loop_born-0, `92fe18e5d2db46126bd8f180520ff43f`) |
| D2971 | gg-two_loop_born-0 | eps^-2 | D2942 (gg-two_loop_born-0, `f1d852dbc54a6f8b58c1227fd9ba4a8a`) |
| D2978 | gg-two_loop_born-0 | eps^-3 | D2900 (gg-two_loop_born-0, `cd061fdad08ffb022634c986ada6de7f`) |
| D3012 | gg-two_loop_born-0 | eps^-3 | D2988 (gg-two_loop_born-0, `e8684caa3f396ee0a21c6ad358fd4c0d`) |
| D3018 | gg-two_loop_born-0 | eps^-2 | D0371 (gg-two_loop_born-0, `d870826eb5986b48bbfbe764c981f119`); D0448 (gg-two_loop_born-0, `73aa670347089c01e215fc008133bc4a`); D3192 (gg-two_loop_born-0, `50796bbfdb9733e828389d3c7a9c3a9d`); D3385 (gg-two_loop_born-0, `1328ec923c577634a18bc3912584cbe9`) |
| D3052 | gg-two_loop_born-0 | eps^-3 | D3028 (gg-two_loop_born-0, `c0ed4906f40eb59e99b727ca8bc8a7bf`) |
| D3066 | gg-two_loop_born-0 | eps^-2 | D0387 (gg-two_loop_born-0, `6b9f0a0f5c15d9b445767868921ecdc9`); D0485 (gg-two_loop_born-0, `2b35de665fcfa9e9b66d82429dfd334e`); D3301 (gg-two_loop_born-0, `3dc8ace2f9cce09afe69a94422a2f2cb`); D3480 (gg-two_loop_born-0, `4c8cb93cd7a3b33e5b52695fc63c68f7`) |
| D3222 | gg-two_loop_born-0 | eps^-3 | D3161 (gg-two_loop_born-0, `c469b468d54ae5243cf508aff489d7a9`) |
| D3242 | gg-two_loop_born-0 | eps^-3 | D3164 (gg-two_loop_born-0, `171deac72e964e9cccd1e3888f58f361`) |
| D3276 | gg-two_loop_born-0 | eps^-3 | D3252 (gg-two_loop_born-0, `e968f71272622422a9b3614780a2b4af`) |
| D3316 | gg-two_loop_born-0 | eps^-3 | D3292 (gg-two_loop_born-0, `b80ee385b29b9fc00edc4110cfa30bd9`) |
| D3429 | gg-two_loop_born-0 | eps^-2 | D3437 (gg-two_loop_born-0, `1023156366dd52ee3e6a731f244e206f`) |
| D3429 | gg-two_loop_born-0 | eps^-1 | D3437 (gg-two_loop_born-0, `1023156366dd52ee3e6a731f244e206f`) |
| D3451 | gg-two_loop_born-0 | eps^-2 | D3459 (gg-two_loop_born-0, `cad7a9253cc0a5f44125e664da8050a1`) |
| D3451 | gg-two_loop_born-0 | eps^-1 | D3459 (gg-two_loop_born-0, `cad7a9253cc0a5f44125e664da8050a1`) |
| D5004 | gg-two_loop_born-0 | eps^-2 | D1042 (gg-two_loop_born-1, `942d1a2c376397cdb68f9cae19f12a06`); D1085 (gg-two_loop_born-1, `cf08ff13cce793210e99daca66f29646`); D5483 (gg-two_loop_born-0, `dacbc9dfc8722adbb62356ee6649021c`) |
| D5021 | gg-two_loop_born-0 | eps^-2 | D5460 (gg-two_loop_born-0, `c78d5e88305c0b87ce2db6ddaa6db43c`) |
| D5342 | gg-two_loop_born-0 | eps^-2 | D5019 (gg-two_loop_born-0, `9232ba1d9a2224d5af2b498949da9d9e`) |
| D5362 | gg-two_loop_born-0 | eps^-2 | D5011 (gg-two_loop_born-0, `00382759f23c3ab5e9da74093679a8c6`) |
| D5421 | gg-two_loop_born-0 | eps^-2 | D1067 (gg-two_loop_born-1, `6d75ed5c4b7d6769fff95ac23e7633de`); D1612 (gg-two_loop_born-0, `006a59e7efcddc6b76de6f520cc12144`) |
| D5421 | gg-two_loop_born-0 | eps^-1 | D1067 (gg-two_loop_born-1, `6d75ed5c4b7d6769fff95ac23e7633de`) |
| D5556 | gg-two_loop_born-0 | eps^-2 | D1084 (gg-two_loop_born-1, `11064506f05bf5f1a43ca5d3656d60fe`); D1629 (gg-two_loop_born-0, `60368ebb0f50c6ebe8ad7bbc57c46b74`) |
| D5556 | gg-two_loop_born-0 | eps^-1 | D1084 (gg-two_loop_born-1, `11064506f05bf5f1a43ca5d3656d60fe`) |
| D5580 | gg-two_loop_born-0 | eps^-2 | D5630 (gg-two_loop_born-0, `98d434fff0a4123b4ae5bc0421eff194`) |
| D5604 | gg-two_loop_born-0 | eps^-2 | D5603 (gg-two_loop_born-0, `477a5fa3b8defb3bca93dafadfd46fc4`) |
| D5656 | gg-two_loop_born-0 | eps^-2 | D5630 (gg-two_loop_born-0, `98d434fff0a4123b4ae5bc0421eff194`) |
| D184 | qqbar-two_loop_born-0 | eps^-2 | D189 (qqbar-two_loop_born-0, `c7b77b66b50c59357e0ee7e826ed9ba0`); D376 (qqbar-two_loop_born-0, `929635f35ba0665dd667e7adb71fe07c`) |
| D184 | qqbar-two_loop_born-0 | eps^-1 | D189 (qqbar-two_loop_born-0, `c7b77b66b50c59357e0ee7e826ed9ba0`) |
| D333 | qqbar-two_loop_born-0 | eps^-2 | D093 (qqbar-two_loop_born-1, `e210d68e707279af76684148dbf1f43a`); D334 (qqbar-two_loop_born-0, `7d6b361fc8655ae889c7541a7f4b846f`) |
| D333 | qqbar-two_loop_born-0 | eps^-1 | D334 (qqbar-two_loop_born-0, `7d6b361fc8655ae889c7541a7f4b846f`) |
| D345 | qqbar-two_loop_born-0 | eps^-2 | D000 (qqbar-two_loop_born-1, `7fabd43c620d3009b026387be27f118c`); D031 (qqbar-two_loop_born-1, `4384ebbbdea5a0052da9d239f4b9cd2c`); D047 (qqbar-two_loop_born-0, `47e8ee81d439c941c87e3e5148fa4e04`); D055 (qqbar-two_loop_born-0, `1a7b95d36dc8726a1a4403ebf9d0efcd`); D060 (qqbar-two_loop_born-0, `f4df810b73c00fdebae20f68b2b91f55`); D073 (qqbar-two_loop_born-0, `99b5c0ca25b056bd716c76df2770385c`); D151 (qqbar-two_loop_born-1, `77b16d954add33751750ce26f7ac97a8`) |
| D357 | qqbar-two_loop_born-0 | eps^-2 | D000 (qqbar-two_loop_born-1, `7fabd43c620d3009b026387be27f118c`); D031 (qqbar-two_loop_born-1, `4384ebbbdea5a0052da9d239f4b9cd2c`); D047 (qqbar-two_loop_born-0, `47e8ee81d439c941c87e3e5148fa4e04`); D055 (qqbar-two_loop_born-0, `1a7b95d36dc8726a1a4403ebf9d0efcd`); D060 (qqbar-two_loop_born-0, `f4df810b73c00fdebae20f68b2b91f55`); D073 (qqbar-two_loop_born-0, `99b5c0ca25b056bd716c76df2770385c`); D151 (qqbar-two_loop_born-1, `77b16d954add33751750ce26f7ac97a8`) |
| D364 | qqbar-two_loop_born-0 | eps^-2 | D002 (qqbar-two_loop_born-1, `f9537b6011856bd92172d60092820248`); D036 (qqbar-two_loop_born-1, `7fb2a23dc509fd257149a1cb3ed72468`); D051 (qqbar-two_loop_born-0, `0ac158407d0b05b142c7947efde5ecc0`); D054 (qqbar-two_loop_born-0, `aff01bb529b2333ea225eac7e63eb05d`); D063 (qqbar-two_loop_born-0, `29b0824e97edb578492f1b6e9b16149b`); D083 (qqbar-two_loop_born-0, `438146481cb4fd1de7a96e0da2bbad58`); D160 (qqbar-two_loop_born-1, `230232a849c523e30fe372716f8bf2de`) |
| D373 | qqbar-two_loop_born-0 | eps^-2 | D002 (qqbar-two_loop_born-1, `f9537b6011856bd92172d60092820248`); D036 (qqbar-two_loop_born-1, `7fb2a23dc509fd257149a1cb3ed72468`); D051 (qqbar-two_loop_born-0, `0ac158407d0b05b142c7947efde5ecc0`); D054 (qqbar-two_loop_born-0, `aff01bb529b2333ea225eac7e63eb05d`); D063 (qqbar-two_loop_born-0, `29b0824e97edb578492f1b6e9b16149b`); D083 (qqbar-two_loop_born-0, `438146481cb4fd1de7a96e0da2bbad58`); D160 (qqbar-two_loop_born-1, `230232a849c523e30fe372716f8bf2de`) |
| D504 | qqbar-two_loop_born-0 | eps^-3 | D094 (qqbar-two_loop_born-0, `021a0d24034a8b996732dc51bcc88928`); D094 (qqbar-two_loop_born-1, `a34433dc1e937f1ba8d4b3326018683e`); D113 (qqbar-two_loop_born-0, `7f8972116906b79a034a71c2737ef069`); D113 (qqbar-two_loop_born-1, `8610e30e182b55f8ed8f05a5162604ab`); D392 (qqbar-two_loop_born-0, `365bbf32e211a8f384de95e8582136c2`); D486 (qqbar-two_loop_born-0, `1283fb139a086f81ab11720d8b9cc3ac`); D570 (qqbar-two_loop_born-0, `c5e095d0ee566078078b9b9144cc965b`) |
| D504 | qqbar-two_loop_born-0 | eps^-2 | D093 (qqbar-two_loop_born-1, `e210d68e707279af76684148dbf1f43a`); D094 (qqbar-two_loop_born-1, `a34433dc1e937f1ba8d4b3326018683e`); D116 (qqbar-two_loop_born-0, `f045a1d594bf907439aeaa7562bf16b7`) |
| D524 | qqbar-two_loop_born-0 | eps^-3 | D102 (qqbar-two_loop_born-0, `4dd6f0b5b82cb35da4f309b479c33004`); D102 (qqbar-two_loop_born-1, `5afcf6afa5ab039b36f526d71ee38a2a`); D113 (qqbar-two_loop_born-0, `7f8972116906b79a034a71c2737ef069`); D120 (qqbar-two_loop_born-0, `5e3ad84704d569fee716e8283608fd51`); D120 (qqbar-two_loop_born-1, `be40f0e0a8ccd56a9ed0163aa0c4b611`); D406 (qqbar-two_loop_born-0, `1089d1786eb8f4f382c7be5f6f17c1be`); D514 (qqbar-two_loop_born-0, `436d0da17f77b8f1eeb1419ed5ba1ae8`); D607 (qqbar-two_loop_born-0, `4c492169975ca00ebd335f95c86be13d`) |
| D524 | qqbar-two_loop_born-0 | eps^-2 | D101 (qqbar-two_loop_born-1, `cd515a2b764694bf161e389525c7cc96`); D102 (qqbar-two_loop_born-1, `5afcf6afa5ab039b36f526d71ee38a2a`); D121 (qqbar-two_loop_born-0, `ecde2f175c03b41cc506a4e311bfcc7b`) |
| D571 | qqbar-two_loop_born-0 | eps^-2 | D096 (qqbar-two_loop_born-1, `116608dd2fe537eb953fb6fb521a3b42`); D098 (qqbar-two_loop_born-1, `7b8171dbccf7da2b6ad8b3c3cfff2c62`); D116 (qqbar-two_loop_born-0, `f045a1d594bf907439aeaa7562bf16b7`); D132 (qqbar-two_loop_born-1, `b50f3a92d5ec52c3d8c8490254d4aa32`); D143 (qqbar-two_loop_born-1, `eed3f16c13ab07755b83445bb8229b1c`); D151 (qqbar-two_loop_born-1, `77b16d954add33751750ce26f7ac97a8`); D151 (qqbar-two_loop_born-0, `de060e8d8613b34c7ebfb1c1140377f3`); D489 (qqbar-two_loop_born-0, `25e2cf1f5fc43f0f54b5e1ed4cb89e22`); D683 (qqbar-two_loop_born-0, `3b33824367b376ff4e3457c95a0ad82e`) |
| D575 | qqbar-two_loop_born-0 | eps^-2 | D097 (qqbar-two_loop_born-1, `84a4d95ef0b6efd522588d1e59ad14d4`); D115 (qqbar-two_loop_born-0, `42359b639eddef74a272a5d3217290df`) |
| D593 | qqbar-two_loop_born-0 | eps^-2 | D104 (qqbar-two_loop_born-1, `3a17e684ba3a9b6b9328df726910c63e`); D106 (qqbar-two_loop_born-1, `e51c1b18f3c762ab0e9d3a0ab5b970de`); D121 (qqbar-two_loop_born-0, `ecde2f175c03b41cc506a4e311bfcc7b`); D131 (qqbar-two_loop_born-0, `eb1e2990217fb56b384d80eb32bc7fea`); D155 (qqbar-two_loop_born-1, `cd99b46ae47570ddbda81e059b2c5268`); D160 (qqbar-two_loop_born-1, `230232a849c523e30fe372716f8bf2de`); D160 (qqbar-two_loop_born-0, `26ae5c6a29db982fc4baeff2aec2f1de`); D515 (qqbar-two_loop_born-0, `dc0fac3a04bdd727dd4c578d0cc9e9be`); D716 (qqbar-two_loop_born-0, `c04e93587199ec711da7158946bd9bf8`) |
| D596 | qqbar-two_loop_born-0 | eps^-2 | D105 (qqbar-two_loop_born-1, `985b6b15bf4829f5270421cee2ae8790`); D122 (qqbar-two_loop_born-0, `c064749ad2fc2de4eac21c5f97d5d243`) |
| D675 | qqbar-two_loop_born-0 | eps^-2 | D093 (qqbar-two_loop_born-1, `e210d68e707279af76684148dbf1f43a`); D094 (qqbar-two_loop_born-1, `a34433dc1e937f1ba8d4b3326018683e`); D116 (qqbar-two_loop_born-0, `f045a1d594bf907439aeaa7562bf16b7`); D132 (qqbar-two_loop_born-1, `b50f3a92d5ec52c3d8c8490254d4aa32`); D143 (qqbar-two_loop_born-1, `eed3f16c13ab07755b83445bb8229b1c`); D486 (qqbar-two_loop_born-0, `1283fb139a086f81ab11720d8b9cc3ac`); D683 (qqbar-two_loop_born-0, `3b33824367b376ff4e3457c95a0ad82e`) |
| D678 | qqbar-two_loop_born-0 | eps^-2 | D093 (qqbar-two_loop_born-1, `e210d68e707279af76684148dbf1f43a`); D094 (qqbar-two_loop_born-1, `a34433dc1e937f1ba8d4b3326018683e`); D116 (qqbar-two_loop_born-0, `f045a1d594bf907439aeaa7562bf16b7`); D132 (qqbar-two_loop_born-1, `b50f3a92d5ec52c3d8c8490254d4aa32`); D143 (qqbar-two_loop_born-1, `eed3f16c13ab07755b83445bb8229b1c`); D486 (qqbar-two_loop_born-0, `1283fb139a086f81ab11720d8b9cc3ac`); D683 (qqbar-two_loop_born-0, `3b33824367b376ff4e3457c95a0ad82e`) |
| D694 | qqbar-two_loop_born-0 | eps^-1 | D151 (qqbar-two_loop_born-1, `77b16d954add33751750ce26f7ac97a8`); D151 (qqbar-two_loop_born-0, `de060e8d8613b34c7ebfb1c1140377f3`) |
| D711 | qqbar-two_loop_born-0 | eps^-2 | D101 (qqbar-two_loop_born-1, `cd515a2b764694bf161e389525c7cc96`); D102 (qqbar-two_loop_born-1, `5afcf6afa5ab039b36f526d71ee38a2a`); D121 (qqbar-two_loop_born-0, `ecde2f175c03b41cc506a4e311bfcc7b`); D131 (qqbar-two_loop_born-0, `eb1e2990217fb56b384d80eb32bc7fea`); D155 (qqbar-two_loop_born-1, `cd99b46ae47570ddbda81e059b2c5268`); D514 (qqbar-two_loop_born-0, `436d0da17f77b8f1eeb1419ed5ba1ae8`); D716 (qqbar-two_loop_born-0, `c04e93587199ec711da7158946bd9bf8`) |
| D712 | qqbar-two_loop_born-0 | eps^-2 | D101 (qqbar-two_loop_born-1, `cd515a2b764694bf161e389525c7cc96`); D102 (qqbar-two_loop_born-1, `5afcf6afa5ab039b36f526d71ee38a2a`); D121 (qqbar-two_loop_born-0, `ecde2f175c03b41cc506a4e311bfcc7b`); D131 (qqbar-two_loop_born-0, `eb1e2990217fb56b384d80eb32bc7fea`); D155 (qqbar-two_loop_born-1, `cd99b46ae47570ddbda81e059b2c5268`); D514 (qqbar-two_loop_born-0, `436d0da17f77b8f1eeb1419ed5ba1ae8`); D716 (qqbar-two_loop_born-0, `c04e93587199ec711da7158946bd9bf8`) |
| D715 | qqbar-two_loop_born-0 | eps^-1 | D160 (qqbar-two_loop_born-1, `230232a849c523e30fe372716f8bf2de`); D160 (qqbar-two_loop_born-0, `26ae5c6a29db982fc4baeff2aec2f1de`) |

The release-time scan reproduces the certified matches: 2319 literal matches at 16 or more significant digits, all at pole orders against these partners; the table files are listed in `identity.json` (`zero_overlap.allow_listed_table_files_by_graph`).

## Quantity and charts

signed Re and Im of 2 sum_{spins,colours} B^* M_G in GeV^-2, unaveraged, bare, 't Hooft-Veltman (D_s = D = 4 - 2 eps), Feynman gauge, g_s = y_t = 1; gauge dependent; not a channel total; no counterterms.

X = K S, K = 2/((16 pi^2)^2 m_t^2), m_t = binary64(173.3) = 3048725841497293/17592186044416 GeV; L = ln(1/m_t^2):

| chart | relation |
|---|---|
| `exp\|mu=mt` | S |
| `raw\|mu=mt` | S e^{-2 gamma_E eps} |
| `exp\|mu2=1` | S e^{2 L eps} |
| `raw\|mu2=1` | S e^{(2L - 2 gamma_E) eps} |

Each entry gives `re`, `im` (verbatim from the producer), `u_abs`, `u_abs_6sf`, `numerical_zero` and `route_AB`.

## u_abs rounding and zero flags

u_abs = ROUND_CEILING to 3 significant digits of u_abs_6sf, the producer's 6-significant-digit outward print (which covers the exact declared uncertainty formula in every entry, worst formula / print = 0.9999995), taken for all eps^-8..eps^+1 and all four charts from the certified outward table; numerical_zero = max(|Re|, |Im|) <= u_abs. The contraction's own hkc 6-digit print is not reused. Digits beyond u_abs are informational. The release audit confirms 0 outward-rounding shortfalls over all 2,640 chart x order entries, 0 zero-flag violations, every eps^-8..eps^-5 entry a numerical zero, and 4-chart mu-scale / raw-exp transport closing to 2.521e-183 relative (limit 1e-150).

Uncertainty: Empirical dual-grid RustFlow. Decimal ROUND_CEILING to six significant figures after adding half a six-digit ulp to hkc_v2 u_abs. Independent propagation checks the unrounded allowance. The finite-order cutoff is max over charts u_abs/max(abs(re),abs(im)) < 1e-3.

## Graphs

| graph | cell | family | chart | front | leading order | worst rel. u at eps^0 | 14-digit fit |
|---|---|---|---|---|---|---|---|
| D0721 | gg-two_loop_born-0 | Md553a7978f | FamId | J | eps^-2 | 1.78e-05 | no |
| D1244 | gg-two_loop_born-0 | Md553a7978f | FamId | J | eps^-2 | 7.04e-06 | no |
| D1256 | gg-two_loop_born-0 | M7aef0889cb | FamId | B | eps^-2 | 9.63e-13 | no |
| D1268 | gg-two_loop_born-0 | M7aef0889cb | FamId | B | eps^-2 | 9.63e-13 | no |
| D1275 | gg-two_loop_born-0 | M7aef0889cb | FamId | B | eps^-2 | 9.63e-13 | no |
| D1284 | gg-two_loop_born-0 | M7aef0889cb | FamId | B | eps^-2 | 9.63e-13 | no |
| D1352 | gg-two_loop_born-0 | M7aef0889cb | FamId | B | eps^-3 | 5.42e-10 | no |
| D1356 | gg-two_loop_born-0 | M7aef0889cb | FamId | B | eps^-3 | 5.42e-10 | no |
| D1388 | gg-two_loop_born-0 | M7aef0889cb | FamId | B | eps^-3 | 5.42e-10 | no |
| D1391 | gg-two_loop_born-0 | M7aef0889cb | FamId | B | eps^-3 | 5.42e-10 | no |
| D1447 | gg-two_loop_born-0 | Mdb2f06aa16 | FamBeam | A | eps^-3 | 8.09e-08 | no |
| D1455 | gg-two_loop_born-0 | Mdb2f06aa16 | FamBeam | A | eps^-3 | 7.75e-08 | no |
| D1485 | gg-two_loop_born-0 | Mdb2f06aa16 | FamBeam | A | eps^-3 | 7.15e-08 | no |
| D1490 | gg-two_loop_born-0 | Mdb2f06aa16 | FamBeam | A | eps^-3 | 7.47e-08 | no |
| D1530 | gg-two_loop_born-0 | Mdb2f06aa16 | FamId | A | eps^-3 | 7.48e-08 | no |
| D1538 | gg-two_loop_born-0 | Mdb2f06aa16 | FamId | A | eps^-3 | 7.18e-08 | no |
| D1568 | gg-two_loop_born-0 | Mdb2f06aa16 | FamId | A | eps^-3 | 7.76e-08 | no |
| D1573 | gg-two_loop_born-0 | Mdb2f06aa16 | FamId | A | eps^-3 | 8.13e-08 | no |
| D1820 | gg-two_loop_born-0 | Md553a7978f | FamId | J | eps^-1 | 3.22e-04 | no |
| D2751 | gg-two_loop_born-0 | M57ae364f57 | FamId | A | eps^-2 | 1.29e-09 | no |
| D2754 | gg-two_loop_born-0 | M4d183e662a | FamId | E | eps^-2 | 2.19e-10 | no |
| D2770 | gg-two_loop_born-0 | M1806345ba8 | FamId | E | eps^-1 | 7.21e-07 | no |
| D2787 | gg-two_loop_born-0 | M57ae364f57 | FamHeavy | A | eps^-2 | 2.22e-09 | no |
| D2788 | gg-two_loop_born-0 | M4d183e662a | FamId | E | eps^-2 | 2.19e-10 | no |
| D2791 | gg-two_loop_born-0 | M1806345ba8 | FamHeavy | E | eps^-1 | 3.74e-10 | no |
| D2951 | gg-two_loop_born-0 | M57ae364f57 | FamId | A | eps^-2 | 1.46e-10 | no |
| D2958 | gg-two_loop_born-0 | Mdb2f06aa16 | FamHeavy | A | eps^-3 | 3.20e-07 | yes |
| D2971 | gg-two_loop_born-0 | M57ae364f57 | FamId | A | eps^-2 | 1.46e-10 | no |
| D2978 | gg-two_loop_born-0 | Mdb2f06aa16 | FamHeavy | A | eps^-3 | 3.92e-07 | yes |
| D3012 | gg-two_loop_born-0 | Mdb2f06aa16 | FamId | A | eps^-3 | 3.86e-07 | no |
| D3018 | gg-two_loop_born-0 | M57ae364f57 | FamBeam | A | eps^-2 | 7.70e-08 | yes |
| D3052 | gg-two_loop_born-0 | Mdb2f06aa16 | FamId | A | eps^-3 | 3.12e-07 | no |
| D3066 | gg-two_loop_born-0 | M57ae364f57 | FamBeamHeavy | A | eps^-2 | 1.31e-06 | no |
| D3222 | gg-two_loop_born-0 | Mdb2f06aa16 | FamId | A | eps^-3 | 2.96e-07 | yes |
| D3242 | gg-two_loop_born-0 | Mdb2f06aa16 | FamId | A | eps^-3 | 3.85e-07 | yes |
| D3276 | gg-two_loop_born-0 | Mdb2f06aa16 | FamHeavy | A | eps^-3 | 3.85e-07 | no |
| D3316 | gg-two_loop_born-0 | Mdb2f06aa16 | FamHeavy | A | eps^-3 | 2.94e-07 | no |
| D3429 | gg-two_loop_born-0 | Md553a7978f | FamId | J | eps^-2 | 5.50e-06 | no |
| D3451 | gg-two_loop_born-0 | Md553a7978f | FamId | J | eps^-2 | 1.05e-05 | no |
| D5004 | gg-two_loop_born-0 | M57ae364f57 | FamId | A | eps^-2 | 1.13e-05 | yes |
| D5021 | gg-two_loop_born-0 | M57ae364f57 | FamId | A | eps^-2 | 8.01e-07 | yes |
| D5342 | gg-two_loop_born-0 | M57ae364f57 | FamHeavy | A | eps^-2 | 1.30e-08 | no |
| D5362 | gg-two_loop_born-0 | M57ae364f57 | FamBeam | A | eps^-2 | 2.25e-07 | yes |
| D5421 | gg-two_loop_born-0 | Mdb2f06aa16 | FamId | A | eps^-2 | 1.63e-06 | yes |
| D5556 | gg-two_loop_born-0 | Mdb2f06aa16 | FamHeavy | A | eps^-2 | 1.84e-06 | yes |
| D5580 | gg-two_loop_born-0 | M57ae364f57 | FamBeamHeavy | A | eps^-2 | 1.46e-08 | no |
| D5604 | gg-two_loop_born-0 | M57ae364f57 | FamHeavy | A | eps^-2 | 7.20e-08 | no |
| D5656 | gg-two_loop_born-0 | M57ae364f57 | FamBeamHeavy | A | eps^-2 | 1.74e-06 | no |
| D184 | qqbar-two_loop_born-0 | Md553a7978f | FamId | J | eps^-2 | 1.03e-05 | no |
| D333 | qqbar-two_loop_born-0 | Md553a7978f | FamId | J | eps^-2 | 7.52e-06 | no |
| D345 | qqbar-two_loop_born-0 | M7aef0889cb | FamId | B | eps^-2 | 9.63e-13 | no |
| D357 | qqbar-two_loop_born-0 | M7aef0889cb | FamId | B | eps^-2 | 9.63e-13 | no |
| D364 | qqbar-two_loop_born-0 | M7aef0889cb | FamId | B | eps^-2 | 9.63e-13 | no |
| D373 | qqbar-two_loop_born-0 | M7aef0889cb | FamId | B | eps^-2 | 9.63e-13 | no |
| D504 | qqbar-two_loop_born-0 | Mdb2f06aa16 | FamId | A | eps^-3 | 7.70e-09 | no |
| D524 | qqbar-two_loop_born-0 | Mdb2f06aa16 | FamId | A | eps^-3 | 7.70e-09 | no |
| D571 | qqbar-two_loop_born-0 | M7aef0889cb | FamId | B | eps^-2 | 7.05e-10 | no |
| D575 | qqbar-two_loop_born-0 | M7aef0889cb | FamId | B | eps^-2 | 7.05e-10 | no |
| D593 | qqbar-two_loop_born-0 | M7aef0889cb | FamId | B | eps^-2 | 7.05e-10 | no |
| D596 | qqbar-two_loop_born-0 | M7aef0889cb | FamId | B | eps^-2 | 7.05e-10 | no |
| D675 | qqbar-two_loop_born-0 | M57ae364f57 | FamId | A | eps^-2 | 1.66e-09 | no |
| D678 | qqbar-two_loop_born-0 | M4d183e662a | FamId | E | eps^-2 | 2.19e-10 | no |
| D694 | qqbar-two_loop_born-0 | M1806345ba8 | FamId | E | eps^-1 | 5.65e-07 | no |
| D711 | qqbar-two_loop_born-0 | M57ae364f57 | FamHeavy | A | eps^-2 | 4.28e-10 | no |
| D712 | qqbar-two_loop_born-0 | M4d183e662a | FamId | E | eps^-2 | 2.19e-10 | no |
| D715 | qqbar-two_loop_born-0 | M1806345ba8 | FamHeavy | E | eps^-1 | 1.84e-10 | no |

## Repository-wide overlap scan

At base revision `013915181ff19e19298d3ac4fd29047d318d3b1d`: 6,327 tracked files (4,636 plain, 1,682 gzip, 9 xz; 2,635,366,095 bytes decoded, 0 read errors), 3,720 target components (signed and unsigned). Matches at 16 or more significant digits: 2319 (all allow-listed pole partners). Finite-order (eps^0, eps^+1) matches at 12 or more digits: 0. Near matches at 12 to 16 digits: 7420, all at pole orders. In-worker positive controls fired in every chunk for plain, gzip and xz.

## Dashboard move

To be applied by the dashboard steward from `catalogue_entries.json`; not by this commit: **66 x `not_started -> complete (release with label)`**.

- `gg-two_loop_born-0`: **1,807 -> 1,855 / 3,313** (+48)
- `qqbar-two_loop_born-0`: **407 -> 425 / 639** (+18)
- public two-loop coverage: **2,744 -> 2,810 / 4,482 (62.7%)** (dashboard tables at the base revision plus pending moves of `benchmarks/frontF-wave2-m1f895-6graphs`, `benchmarks/symanzik-wave4-38graphs-zero-overlap`)
- family M1806345ba8 (n_l^0): **0 -> 4 / 24** public, 20 open
- family M4d183e662a (n_l^0): **0 -> 4 / 32** public, 28 open
- family M57ae364f57 (n_l^0): **75 -> 90 / 144** public, 54 open
- family M7aef0889cb (n_l^0): **0 -> 16 / 60** public, 44 open
- family Md553a7978f (n_l^0): **16 -> 23 / 68** public, 45 open
- family Mdb2f06aa16 (n_l^0): **30 -> 50 / 104** public, 54 open
- every graph is `not_started` at the base revision; key: the composite **(stable_id, cell)**

## Verification

`python3 verify.py` (standard library only, offline) checks the pins, schema, exact stable IDs and counts, the exclusion of all 5 withheld graphs (key and value-component digests), the standing labels and disclosures, value digests and format, the outward three-significant-digit u_abs and zero flags over eps^-8..eps^+1 against the certified table, the pole structure, the 4-chart mu-scale and raw/exp transport (Euler gamma computed in-script), the orientation and shared-pole pairs, the pole-partner allow-list, a repository guard over other benchmark value tables, and text hygiene. `python3 verify.py --list-negative-controls` lists the named controls; `--negative-control NAME` applies one in memory and exits 1 when it is detected, as required (2 for an unknown name); `--all-negative-controls` runs them all.
