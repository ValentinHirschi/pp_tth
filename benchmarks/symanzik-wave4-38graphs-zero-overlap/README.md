# Symanzik wave 4: 38 zero-overlap two-loop graphs, 33 gg + 5 q qbar (release with label)

Bare single-graph full SU(3) Born interferences of **38** two-loop n_l^0 graphs (20 Mdb2f06aa16, 7 M9ffb3040ab, 4 M57ae364f57, 2 M1419379e1b, 2 M1419379e1b (q qbar), 2 M57ae364f57 (q qbar), 1 M9ffb3040ab (q qbar); cells `gg-two_loop_born-0` and `qqbar-two_loop_born-0`) at the archived 500 GeV event, orders eps^-8..eps^+1 in 4 charts (raw and exp measure x mu = m_t and mu^2 = 1 GeV^2; eps^-8..eps^-5 are numerical zeros). Every reduction is fully covered by **exact Symanzik (U, F) reuse** of HEPKit RustFlow master banks. Produced HEPKit-only by **GPT 6.3 Astra** and independently certified, fresh-context and cross-model, by **Claude Opus 5.5** (104 release-with-label (38 zero-overlap + 66 shared-pole allow-list), 5 withheld). Public two-loop count **2,706 -> 2,744 / 4,482 (61.2%)**.

This is the zero-overlap partition of the certified wave. Its companion `benchmarks/symanzik-wave4-66graphs-shared-pole` publishes the 66 graphs whose poles coincide with certified real pole partners.

## failed_or_unmet_first

Release steward (Claude Opus 5.5):

- Zero overlap at the base revision: the repository-wide scan of every tracked blob (plain, gzip, xz) finds no literal of any of the 38 graphs at 12 or more significant digits, at any order (0 matches at 16+ digits, 0 near matches, 0 finite-order matches).
- 5 of the 109 harvested graphs are withheld and are in neither this release nor its companion: D3330, D3447, D3644, D3655, D5672 (gg; eps^0 relative uncertainty above the 1e-3 release cut, two of them numerically zero at eps^0; D3447 is also held in the Front C wave 1 release). No value, u_abs or stable ID of a withheld graph is printed; `verify.py` proves this with SHA-256 digests of their keys and value components.
- Intra-batch pairs: 5 identical-orientation pair(s) (bit-identical values in every chart and order, distinct stable IDs, never deduplicate) and 0 eps^-2 crossing pair(s) of the certification fall in this package; a per-component audit finds 8 further pair(s) sharing only single pole components (eps^-3..eps^-1).
- 14-digit label: 18 graph(s) of this package consume one of three 14-verified-digit tadpole x bubble master fits that agree with their closed forms to 3.9e-33, about 20 orders inside their own allowances; all bounds are unaffected.
- Precision: worst certified relative uncertainty at eps^0 over the four charts is 4.656e-07 (D5082); 0 graph(s) of this package exceed 1e-4 (none), none reach the 1e-3 release cut.
- Dashboard not updated by this commit (by design): 38 pending moves for the dashboard steward; public two-loop 2,706 -> 2,744 / 4,482 = 61.2%.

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
- AUTHORIZED for public benchmark release by the independent cross-model certification of Claude Opus 5.5 (104 release-with-label (38 zero-overlap + 66 shared-pole allow-list), 5 withheld; this package is its zero-overlap partition of 38 graphs), with every required standing label carried.

## Standing labels (required on every graph, verbatim)

1. Bare, gauge-dependent single-graph Born interference at archived500 only. No channel totals or counterterms.
2. One numerator exporter. Stored fresh primes 900 and 901 share the reduction checkpoint. No independent IBP reduction.
3. Single RustFlow engine (bank4). Fits A and B do not provide independent solver validation. Master reuse relies on exact Symanzik (U,F) identities (1757 bank masters, 209 keys, 0 failures).
4. Keep three-significant-digit outward u_abs and zero flags in all four charts, eps^-8 through +1, from u_abs_outward_3sig_eps_m8_p1 in this manifest. Do not reuse the hkc 6-digit print. Master reads are restricted to -4 through +3. Digits beyond u_abs are informational.
5. Precision-refresh label: the 20 disputed keys were refreshed with two independent 20/22-digit adaptive bank4 runs (18 consumed here). Three consumed 14-digit tadpole x bubble fits agree with closed forms at ~1e-33 (inside their allowances).
6. Keep distinct stable IDs for the 10 intra-batch identical-orientation pairs and disclose the 4 intra-batch eps^-2 crossing pairs listed in intra_batch_pairs. Only the listed real pole partners (eps^-3, eps^-2, eps^-1) are allowed, never eps^0 or eps^+1.
7. Empirical uncertainties. Values (re, im) come from the producer results files pinned in input_sha256. Independent 210-digit re-contraction agrees to >= 184.4 digits of scale.

## Disclosures

- **Certified intra-batch pairs (whole wave).** 10 identical-orientation pairs (distinct stable IDs, never deduplicate): D2777/D2778, D2945/D2948, D2951/D2971, D701/D702, D1256/D1268, D1275/D1284, D345/D357, D364/D373, D2749/D2765, D673/D689. 4 eps^-2 crossing pairs: D1447/D1538, D1455/D1530, D1485/D1573, D1490/D1568. In this package: 5 identical-orientation and 0 crossing pair(s).
- **Per-component pole coincidences.** The release audit compares every significant component separately and finds 8 pair(s) in this package sharing pole components only (eps^-3..eps^-1), distinct elsewhere: D673/D701 (eps^-2 re); D673/D702 (eps^-2 re); D689/D701 (eps^-2 re); D689/D702 (eps^-2 re); D2749/D2777 (eps^-2 re); D2749/D2778 (eps^-2 re); D2765/D2777 (eps^-2 re); D2765/D2778 (eps^-2 re).
- **14-digit tadpole x bubble fits.** Three consumed 14-verified-digit tadpole x bubble master fits agree with their closed forms to 3.872e-33 (route A), about 20 orders inside their own allowances and not a binary64 signature; every clean 20-digit key and the double tadpole agree to <= 4e-48 (worst 9.526e-74). All bounds are unaffected. Keys: `657beb389ff5821f`, `6ba849893e7d9cd8`, `d64830513efc2c83`. Graphs of this package using one of them: D2749, D2765, D2777, D2778, D3013, D3277, D5054, D5082, D5126, D5154, D5200, D5213, D5228, D5238, D673, D689, D701, D702.
- **Exact Symanzik master reuse provenance.** Master reuse relies on exact Symanzik (U, F) identities between integral families and charts (1757 bank masters, 209 keys, 0 failures). The certification re-derived the reduction residues at fresh primes 900 and 901 and the Laurent witnesses exactly, and re-contracted every graph independently at 210 digits. Over all 109 harvested graphs of the certification (104 released in this wave, 5 withheld): 8,560,732 fresh-prime residues over 498 reductions with 0 mismatches, 18,478 Laurent coefficients of the 104 released graphs with 0 mismatches, 1,436 exact licensed Symbolica Q*L == P witnesses with 0 failures; independent re-contraction agrees to >= 184.4 digits of scale. For the 38 graphs of this package the producer's fresh-prime probe compared 506,136 residues (0 mismatches).
- **Precision rule.** max over four charts of max(u_abs_published, u_formula_exact) / max(|Re|, |Im|) at eps^0, cut at 1e-3 before rounding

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

u_abs = ROUND_CEILING to 3 significant digits of u_abs_6sf, the producer's 6-significant-digit outward print (which covers the exact declared uncertainty formula in every entry, worst formula / print = 0.9999995), taken for all eps^-8..eps^+1 and all four charts from the certified outward table; numerical_zero = max(|Re|, |Im|) <= u_abs. The contraction's own hkc 6-digit print is not reused. Digits beyond u_abs are informational. The release audit confirms 0 outward-rounding shortfalls over all 1,520 chart x order entries, 0 zero-flag violations, every eps^-8..eps^-5 entry a numerical zero, and 4-chart mu-scale / raw-exp transport closing to 1.614e-184 relative (limit 1e-150).

Uncertainty: Empirical dual-grid RustFlow. Decimal ROUND_CEILING to six significant figures after adding half a six-digit ulp to hkc_v2 u_abs. Independent propagation checks the unrounded allowance. The finite-order cutoff is max over charts u_abs/max(abs(re),abs(im)) < 1e-3.

## Graphs

| graph | cell | family | chart | front | leading order | worst rel. u at eps^0 | 14-digit fit |
|---|---|---|---|---|---|---|---|
| D0774 | gg-two_loop_born-0 | Mdb2f06aa16 | FamId | A | eps^-3 | 2.87e-08 | no |
| D0800 | gg-two_loop_born-0 | Mdb2f06aa16 | FamId | A | eps^-3 | 2.87e-08 | no |
| D1757 | gg-two_loop_born-0 | M9ffb3040ab | FamId | B | eps^-1 | 4.57e-09 | no |
| D1782 | gg-two_loop_born-0 | M9ffb3040ab | FamId | B | eps^-1 | 4.42e-09 | no |
| D1855 | gg-two_loop_born-0 | M9ffb3040ab | FamId | B | eps^-1 | 5.13e-09 | no |
| D2749 | gg-two_loop_born-0 | M1419379e1b | FamId | E | eps^-2 | 5.05e-10 | yes |
| D2765 | gg-two_loop_born-0 | M1419379e1b | FamId | E | eps^-2 | 5.05e-10 | yes |
| D2777 | gg-two_loop_born-0 | M57ae364f57 | FamId | A | eps^-2 | 4.25e-10 | yes |
| D2778 | gg-two_loop_born-0 | M57ae364f57 | FamId | A | eps^-2 | 4.25e-10 | yes |
| D2945 | gg-two_loop_born-0 | M57ae364f57 | FamId | A | eps^-2 | 9.85e-11 | no |
| D2948 | gg-two_loop_born-0 | M57ae364f57 | FamId | A | eps^-2 | 9.85e-11 | no |
| D3013 | gg-two_loop_born-0 | Mdb2f06aa16 | FamId | A | eps^-2 | 2.38e-08 | yes |
| D3064 | gg-two_loop_born-0 | Mdb2f06aa16 | FamHeavy | A | eps^-2 | 1.39e-08 | no |
| D3277 | gg-two_loop_born-0 | Mdb2f06aa16 | FamHeavy | A | eps^-2 | 5.58e-09 | yes |
| D3328 | gg-two_loop_born-0 | Mdb2f06aa16 | FamId | A | eps^-2 | 1.43e-08 | no |
| D3680 | gg-two_loop_born-0 | M9ffb3040ab | FamId | B | eps^-1 | 4.93e-09 | no |
| D3689 | gg-two_loop_born-0 | M9ffb3040ab | FamId | B | eps^-1 | 4.99e-09 | no |
| D3713 | gg-two_loop_born-0 | Mdb2f06aa16 | FamId | A | eps^-2 | 7.86e-18 | no |
| D3715 | gg-two_loop_born-0 | M9ffb3040ab | FamId | B | eps^-1 | 4.86e-09 | no |
| D3724 | gg-two_loop_born-0 | M9ffb3040ab | FamId | B | eps^-1 | 5.11e-09 | no |
| D3730 | gg-two_loop_born-0 | Mdb2f06aa16 | FamId | A | eps^-2 | 7.86e-18 | no |
| D5054 | gg-two_loop_born-0 | Mdb2f06aa16 | FamHeavy | A | eps^-3 | 4.66e-07 | yes |
| D5082 | gg-two_loop_born-0 | Mdb2f06aa16 | FamHeavy | A | eps^-3 | 4.66e-07 | yes |
| D5126 | gg-two_loop_born-0 | Mdb2f06aa16 | FamBeamHeavy | A | eps^-3 | 3.45e-07 | yes |
| D5154 | gg-two_loop_born-0 | Mdb2f06aa16 | FamBeamHeavy | A | eps^-3 | 3.45e-07 | yes |
| D5200 | gg-two_loop_born-0 | Mdb2f06aa16 | FamBeamHeavy | A | eps^-3 | 3.36e-07 | yes |
| D5213 | gg-two_loop_born-0 | Mdb2f06aa16 | FamHeavy | A | eps^-3 | 4.32e-07 | yes |
| D5228 | gg-two_loop_born-0 | Mdb2f06aa16 | FamBeamHeavy | A | eps^-3 | 3.36e-07 | yes |
| D5238 | gg-two_loop_born-0 | Mdb2f06aa16 | FamHeavy | A | eps^-3 | 4.32e-07 | yes |
| D5565 | gg-two_loop_born-0 | Mdb2f06aa16 | FamBeam | A | eps^-3 | 3.81e-07 | no |
| D5568 | gg-two_loop_born-0 | Mdb2f06aa16 | FamId | A | eps^-3 | 4.05e-07 | no |
| D5573 | gg-two_loop_born-0 | Mdb2f06aa16 | FamBeam | A | eps^-3 | 3.81e-07 | no |
| D5576 | gg-two_loop_born-0 | Mdb2f06aa16 | FamId | A | eps^-3 | 4.05e-07 | no |
| D389 | qqbar-two_loop_born-0 | M9ffb3040ab | FamId | B | eps^-1 | 4.95e-09 | no |
| D673 | qqbar-two_loop_born-0 | M1419379e1b | FamId | E | eps^-2 | 5.42e-10 | yes |
| D689 | qqbar-two_loop_born-0 | M1419379e1b | FamId | E | eps^-2 | 5.42e-10 | yes |
| D701 | qqbar-two_loop_born-0 | M57ae364f57 | FamId | A | eps^-2 | 9.43e-10 | yes |
| D702 | qqbar-two_loop_born-0 | M57ae364f57 | FamId | A | eps^-2 | 9.43e-10 | yes |

## Repository-wide overlap scan

At base revision `5c7024801cd790641e18d220781590a879aa9a96`: 6,319 tracked files (4,628 plain, 1,682 gzip, 9 xz; 2,634,528,271 bytes decoded, 0 read errors), 1,920 target components (signed and unsigned). Matches at 16 or more significant digits: 0 (none). Finite-order (eps^0, eps^+1) matches at 12 or more digits: 0. Near matches at 12 to 16 digits: 0. In-worker positive controls fired in every chunk for plain, gzip and xz.

## Dashboard move

To be applied by the dashboard steward from `catalogue_entries.json`; not by this commit: **38 x `not_started -> complete (release with label)`**.

- `gg-two_loop_born-0`: **1,774 -> 1,807 / 3,313** (+33)
- `qqbar-two_loop_born-0`: **402 -> 407 / 639** (+5)
- public two-loop coverage: **2,706 -> 2,744 / 4,482 (61.2%)** (dashboard tables at the base revision plus pending moves of `benchmarks/frontF-wave2-m1f895-6graphs`)
- family M1419379e1b (n_l^0): **0 -> 4 / 32** public, 28 open
- family M57ae364f57 (n_l^0): **69 -> 75 / 144** public, 69 open
- family M9ffb3040ab (n_l^0): **0 -> 8 / 94** public, 86 open
- family Mdb2f06aa16 (n_l^0): **10 -> 30 / 104** public, 74 open
- every graph is `not_started` at the base revision; key: the composite **(stable_id, cell)**

## Verification

`python3 verify.py` (standard library only, offline) checks the pins, schema, exact stable IDs and counts, the exclusion of all 5 withheld graphs (key and value-component digests), the standing labels and disclosures, value digests and format, the outward three-significant-digit u_abs and zero flags over eps^-8..eps^+1 against the certified table, the pole structure, the 4-chart mu-scale and raw/exp transport (Euler gamma computed in-script), the orientation and shared-pole pairs, the pole-partner allow-list, a repository guard over other benchmark value tables, and text hygiene. `python3 verify.py --list-negative-controls` lists the named controls; `--negative-control NAME` applies one in memory and exits 1 when it is detected, as required (2 for an unknown name); `--all-negative-controls` runs them all.
