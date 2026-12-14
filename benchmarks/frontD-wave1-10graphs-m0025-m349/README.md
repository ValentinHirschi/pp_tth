# Front D first 10: 8 M0025aa4e94 + 2 M349fbd42d0 gg graphs (release with label)

Bare single-graph full SU(3) Born interferences of **10** two-loop n_l^0 graphs (10 gg) at the archived 500 GeV event, physical orders eps^-4..eps^+1 in 4 charts (raw and exp measure x mu = m_t and mu^2 = 1 GeV^2), eps^-8..eps^-5 as diagnostic zeros. Produced end to end with HEPKit (RustRed exact reductions, RustFlow master banks, licensed Symbolica) by **GPT 6.3 Astra**; independently certified HEPKit-only by **Claude Opus 5.5** (CERTIFIED release-with-label 10/10). Released with outward ceiling u_abs. Public two-loop count **2,532 -> 2,542 / 4,482 (56.7%)**.

## failed_or_unmet_first

Release steward (Claude Opus 5.5):

- u_abs adjusted at release by outward ceiling rounding: the producer printed u_abs round-to-nearest at 6 significant digits, below the exact propagated u_abs on 135 / 400 chart x order entries (max 4.12e-06 relative; certification: 135/400, max 4.12e-06). The exact u_abs is recomputed from the pinned exact Laurent rationals and master banks with the certifications' formulas (licensed Symbolica 1400-bit) and published with ROUND_CEILING to 6 digits: u_abs >= exact on 400 / 400 entries; central values bit-identical; verify.py checks it entry by entry.
- Standing labels on every graph: single numerator exporter (no second numerator export, no clean-room numerator check); single-route RustFlow master uncertainty (A/B fits of one engine, empirical, verified_digits 10); archived500 only; same-checkpoint fresh-prime check (stored RustRed points at primes 900/901, no independent IBP reduction); bare per-graph gauge-dependent Born interference; master banks not shipped; transitive rug symbols in the hkc/RustFlow binaries (no direct rug calls).
- greedy ISP basis for the 8 M0025aa4e94 graphs (not a reviewed choice). eps^-1 mass-independent UV-pole corroboration only for D5044, D5117, D5191 and D5350 (partners D1042, D1049, D1057, D1064, rel 1.2e-16..1.3e-15); those matches reach 16 digits by the scanner's unit-in-the-16th-digit rule on 112 tokens and are allow-listed per record in identity.json.
- Release-scan finding not in the certification: the eps^-1 Re of the other four M0025aa4e94 graphs D5193, D5468, D5588 and D5612 also agrees with light-quark-loop partners (D1059, D1074, D1086, D1091) at 14.5 to 15.8 significant digits (below 16; same mass-independent fermion-loop UV pole; eps^0 and eps^+1 match nothing at 12 digits). The certification's narrower scan (128 components) did not list them; they are registered as explained coincidences below 16 digits.
- Dashboard not updated by this commit (by design): 10 pending moves for the dashboard steward; public two-loop 2,542 / 4,482 = 56.7% after they are applied.

Independent cross-model HEPKit-only certification (first-10 Front D certification (Claude Opus 5.5); CERTIFIED: release-with-label for 10/10, withheld none), failed_or_unmet_first verbatim except the public-text transformations below:

- Producer u_abs formatting (minor, non-blocking): published u_abs is its own declared formula (K sum|f| sum|rho| (10 alias + |A-B|) + route) rounded to nearest at 6 significant figures, not outward; 135/400 chart x order entries sit below the exact formula by at most 4.12e-06 relative. Non-blocking: every published u_abs is >= 9.99999x the declared propagated master allowance plus route difference (0 outward violations against the declared uncertainty).
- Standing master caveat: RustFlow banks are single-route (A/B are two fits of the same engine; verified_digits 10, empirical). Independently verified analytically here only for double tadpoles (3 per M0025 bank, 1 for M349, <= 1.93e-48) and tadpole x (massless, massive) bubbles (1 per bank, <= 9.4e-49, Feynman-parameter quadrature; confirms 1/(k^2-m^2) sign, d^Dk/(i pi^{D/2}) measure and exp(2 gamma_E eps)). The other 8/12 M0025 and 5/7 M349 masters rest on RustFlow alone. For D5044, D5117, D5191 and D5350 the eps^-1 order is in addition matched to 15-16 digits by the repo light-quark partners D1042, D1049, D1057 and D1064.
- Scope (zero-cold-compile mandate): no RustRed or RustFlow rerun. The fresh-prime residues are the stored same-checkpoint RustRed points (primes 900/901), re-derived here from the exact ff rational functions (0 mismatches). No independent IBP reduction and no second numerator export exist for these 10 graphs (single numerator exporter).
- Standing labels: archived500 point only; greedy ISP basis for M0025aa4e94 (8 graphs); published orders stop at eps^+1 although the master window would allow eps^+2 (M0025) and eps^+3 (M349).
- Metadata notes (non-blocking): hkc series.json P_degree/Q_degree are unreduced (common factor) for 94/110 nonzero master coefficients; the reduced licensed-Symbolica quotient P over Q is the same rational function (exact point values and Q*L == P witnesses agree). Superseded contract-*.json files from earlier bank versions remain beside the current ones in 8 harvest directories. The results file references the current bank SHA, and its contract block is byte-identical to the current contract file.
- Reviewer-process disclosures: (a) the first G0 pass parsed bank strings at mpmath default 15 digits (spurious 2.7e-16 tadpole differences); fixed and rerun at 200 digits. (b) In the first G2 scan the in-worker positive control was malformed and reported False; fixed and rerun, all 64 chunk controls now True with identical hits. (c) Worker CPU of that first scan was not metered; it is bounded by 8 cores x 66 s. The total is under the 1,800 CPU-s cap but may exceed the 400 CPU-s target, and wall time was about 17 min, not under 5 min.
- The repository HEAD moved during review from e224c0f3 to 059a3f16 (external Dashboard v57, a dashboard-only descendant commit at 09:41Z, before both G2 scans). The serving checkout's working-tree status stayed 64 lines 83aff241... at start and end. The serving checkout was not modified.
- Environment note: the licensed Symbolica wheel is symbolica-3.0.3.dist-info but symbolica.__version__ reports '3.0.2' (is_licensed() == True), as recorded in earlier reviews.

Producer milestone (GPT 6.3 Astra), failed_or_unmet_first verbatim, plus its status:

- M5a08cd7164 has 41 of 172 candidate indices through six lines. No seven-line values passed within the CPU budget.
- M477c971056 has 54 of 195 candidate indices through six lines. No seven-line values passed within the CPU budget.
- No completed Front C reductions were available in the two selected families. The existing two-prime full-family probe supplied candidate indices only. Negative ISP indices in that list need basis translation and were excluded from the evaluated banks.
- 42 of 52 verified Front D graphs still need masters. No completed M91e9140ee4 reductions were present at the snapshot.
- Most five- and six-line attempts reached their time allocation before both fits finished. Individual rejection reasons and missing indices are recorded. No unblinding claim.
- status partial (the producer milestone covers a wider Front D harvest; the 10 contracted graphs of this package are complete in all four charts)

## Credits and authorization

- Producer: **GPT 6.3 Astra** (Front D RustFlow banks and hkc contraction).
- Independent cross-model HEPKit-only certification: **Claude Opus 5.5** (first-10 Front D certification).
- Release packaging, exact u_abs recomputation and outward ceiling: **Claude Opus 5.5**.
- AUTHORIZED for public benchmark release by the independent cross-model HEPKit-only certification of Claude Opus 5.5 (first-10 Front D certification: CERTIFIED release-with-label for 10/10, withheld none; certification content digest 3293a6e305a374b8...), with every mandatory certification label carried per graph and the outward ceiling u_abs applied at release. Graph-only release: no master bank is shipped.

## Producer provenance

Producer provenance (GPT 6.3 Astra): HEPKit only. RustRed exact Q(d) reductions (rustred 7142e80e, graphs af92d53d) verified at fresh primes; licensed Symbolica exact truncated Laurent quotients with exact Q*L == P witnesses; RustFlow master banks (rustflow 8e5cb6cf), certified window eps^-4..eps^+3; hkc (sha256 e63a1df32905...) 640-bit licensed Symbolica Float/Complex contraction in four charts. No bespoke C, FLINT, MPFR, libmodibp, PARI/GP or standalone rug code. Release recomputation of the exact u_abs: licensed Symbolica 1400-bit Float.

## Dashboard move

To be applied by the dashboard steward from `catalogue_entries.json`, after the pending moves of the earlier packages; not by this commit: **10 x `not_started -> complete (release with label)`**.

- `gg-two_loop_born-0`: **1,610 -> 1,620 / 3,313** (+10)
- public two-loop coverage: **2,532 -> 2,542 / 4,482 (56.7%)** (dashboard tables at the base revision 2,528 plus 4 pending moves), 0 duplicates, 0 key collisions
- family M0025aa4e94 (n_l^0): **0 -> 8 / 36** public, 28 open
- family M349fbd42d0 (n_l^0): **0 -> 2 / 52** public, 50 open
- every graph is `not_started` at base revision `0030ebbe`; key: the composite **(stable_id, cell)**

## Disclosed labels

1. single numerator exporter: every graph's Born-interference words come from one numerator export (no second independent numerator export, no clean-room numerator check for these graphs).
2. single-route RustFlow master uncertainty: A/B are two RustFlow regulator fits of the same engine (empirical comparison allowance, verified_digits 10, no rigorous enclosure); analytic cross-checks cover only double tadpoles and tadpole x bubble masters, all other masters rest on RustFlow alone.
3. archived500 only: a single archived 500 GeV event (m_t = binary64(173.3) GeV); no other phase-space point. Allowances exclude upstream binary64 kinematic rounding.
4. same-checkpoint fresh-prime check: the fresh-prime residues are the stored same-checkpoint RustRed points (primes 900/901), re-derived exactly from the exact reduction rational functions by the certification (no independent IBP reduction).
5. greedy ISP basis for M0025aa4e94 (8 graphs: 3 greedy massless-square ISPs, not a reviewed choice); the 2 M349fbd42d0 graphs use the pre-built manifest ISPs unchanged.
6. eps^-1 mass-independent UV-pole corroboration: the eps^-1 Re of D5044, D5117, D5191 and D5350 equals that of the published light-quark-loop partners D1042, D1049, D1057 and D1064 to rel 1.2e-16..1.3e-15 (fermion-loop UV pole independent of the quark mass; eps^0 differs as expected); this corroborates sign, normalisation, chart and reduction at eps^-1 for those four graphs only.
7. Full SU(3) bare unaveraged signed doubled Born interference 2 sum_{spins,colours} B^* M_G of each individual graph, in GeV^-2, with unit couplings (g_s = y_t = 1), 't Hooft-Veltman scheme (D_s = D = 4 - 2 eps) and Feynman gauge; gauge dependent; not a channel total; no leading-colour claim.
8. Published orders eps^-8..eps^+1 (two-loop physical eps^-4..eps^+1; eps^-8..eps^-5 printed as diagnostic numerical zeros); certified master window eps^-4..eps^+3, master tails beyond eps^+3 uncertified; no published order needs master order +4.
9. HEPKit-only provenance: RustRed exact reductions, RustFlow master banks and licensed Symbolica (exact truncated Laurent quotients with exact witnesses, 640-bit contraction in hkc); the hkc and RustFlow binaries carry transitive rug symbols from the Symbolica stack (no direct rug calls, no standalone rug contractor). Master banks not shipped (provenance digests only).
10. u_abs is published with outward ceiling rounding: the exact propagated u_abs (the certifications' exact formulas, recomputed at release in licensed Symbolica 1400-bit Float from the pinned exact Laurent rationals and master banks) is rounded up (ROUND_CEILING) to 6 significant digits, so u_abs >= exact on 100% of chart x order entries; the producer's round-to-nearest value is kept as u_abs_producer; central values are bit-identical to the certified producer values.

Rule: Every graph carries all standing labels plus its additional_labels and the certification's own labels. All graphs are released with label; none is withheld.

Certification labels (Claude Opus 5.5 certification, verbatim except the public-text transformations):

- D5044: single numerator exporter (wave1_exact_numerators, first use on these families; no second independent numerator export); single-route RustFlow master uncertainty (A/B = two RustFlow regulator fits at 18 and 14 samples, same engine; empirical allowance, verified_digits 10, no rigorous enclosure); archived500 kinematic point only; fresh-prime check = same-checkpoint RustRed points at primes 900/901 (no independent IBP reduction); published orders eps^-8..eps^+1 (two-loop physical eps^-4..eps^+1); certified master window [-4,+3]; greedy ISP basis (M0025aa4e94: 3 greedy massless-square ISPs, not a reviewed choice); max master order used +2 (R valuation -1); no order beyond +3 required; masters partly analytic-verified only (double tadpoles + tadpole x bubble to <=1.9e-48); remaining masters RustFlow-only; eps^-1 independently corroborated: equals light-quark-loop partner D1042 (light-dressed-gluon-on-top-line, gg-nl1-443) to rel 4.46e-16 (mass-independent fermion-loop UV pole); eps^0 differs as expected
- D5117: single numerator exporter (wave1_exact_numerators, first use on these families; no second independent numerator export); single-route RustFlow master uncertainty (A/B = two RustFlow regulator fits at 18 and 14 samples, same engine; empirical allowance, verified_digits 10, no rigorous enclosure); archived500 kinematic point only; fresh-prime check = same-checkpoint RustRed points at primes 900/901 (no independent IBP reduction); published orders eps^-8..eps^+1 (two-loop physical eps^-4..eps^+1); certified master window [-4,+3]; greedy ISP basis (M0025aa4e94: 3 greedy massless-square ISPs, not a reviewed choice); max master order used +2 (R valuation -1); no order beyond +3 required; masters partly analytic-verified only (double tadpoles + tadpole x bubble to <=1.9e-48); remaining masters RustFlow-only; eps^-1 independently corroborated: equals light-quark-loop partner D1049 (light-dressed-gluon-on-top-line, gg-nl1-443) to rel 1.26e-15 (mass-independent fermion-loop UV pole); eps^0 differs as expected
- D5191: single numerator exporter (wave1_exact_numerators, first use on these families; no second independent numerator export); single-route RustFlow master uncertainty (A/B = two RustFlow regulator fits at 18 and 14 samples, same engine; empirical allowance, verified_digits 10, no rigorous enclosure); archived500 kinematic point only; fresh-prime check = same-checkpoint RustRed points at primes 900/901 (no independent IBP reduction); published orders eps^-8..eps^+1 (two-loop physical eps^-4..eps^+1); certified master window [-4,+3]; greedy ISP basis (M0025aa4e94: 3 greedy massless-square ISPs, not a reviewed choice); max master order used +2 (R valuation -1); no order beyond +3 required; masters partly analytic-verified only (double tadpoles + tadpole x bubble to <=1.9e-48); remaining masters RustFlow-only; eps^-1 independently corroborated: equals light-quark-loop partner D1057 (light-dressed-gluon-on-top-line, gg-nl1-443) to rel 1.23e-16 (mass-independent fermion-loop UV pole); eps^0 differs as expected
- D5193: single numerator exporter (wave1_exact_numerators, first use on these families; no second independent numerator export); single-route RustFlow master uncertainty (A/B = two RustFlow regulator fits at 18 and 14 samples, same engine; empirical allowance, verified_digits 10, no rigorous enclosure); archived500 kinematic point only; fresh-prime check = same-checkpoint RustRed points at primes 900/901 (no independent IBP reduction); published orders eps^-8..eps^+1 (two-loop physical eps^-4..eps^+1); certified master window [-4,+3]; greedy ISP basis (M0025aa4e94: 3 greedy massless-square ISPs, not a reviewed choice); max master order used +2 (R valuation -1); no order beyond +3 required; masters partly analytic-verified only (double tadpoles + tadpole x bubble to <=1.9e-48); remaining masters RustFlow-only
- D5350: single numerator exporter (wave1_exact_numerators, first use on these families; no second independent numerator export); single-route RustFlow master uncertainty (A/B = two RustFlow regulator fits at 18 and 14 samples, same engine; empirical allowance, verified_digits 10, no rigorous enclosure); archived500 kinematic point only; fresh-prime check = same-checkpoint RustRed points at primes 900/901 (no independent IBP reduction); published orders eps^-8..eps^+1 (two-loop physical eps^-4..eps^+1); certified master window [-4,+3]; greedy ISP basis (M0025aa4e94: 3 greedy massless-square ISPs, not a reviewed choice); max master order used +2 (R valuation -1); no order beyond +3 required; masters partly analytic-verified only (double tadpoles + tadpole x bubble to <=1.9e-48); remaining masters RustFlow-only; eps^-1 independently corroborated: equals light-quark-loop partner D1064 (light-dressed-gluon-on-top-line, gg-nl1-443) to rel 5.34e-16 (mass-independent fermion-loop UV pole); eps^0 differs as expected
- D5468: single numerator exporter (wave1_exact_numerators, first use on these families; no second independent numerator export); single-route RustFlow master uncertainty (A/B = two RustFlow regulator fits at 18 and 14 samples, same engine; empirical allowance, verified_digits 10, no rigorous enclosure); archived500 kinematic point only; fresh-prime check = same-checkpoint RustRed points at primes 900/901 (no independent IBP reduction); published orders eps^-8..eps^+1 (two-loop physical eps^-4..eps^+1); certified master window [-4,+3]; greedy ISP basis (M0025aa4e94: 3 greedy massless-square ISPs, not a reviewed choice); max master order used +2 (R valuation -1); no order beyond +3 required; masters partly analytic-verified only (double tadpoles + tadpole x bubble to <=1.9e-48); remaining masters RustFlow-only
- D5588: single numerator exporter (wave1_exact_numerators, first use on these families; no second independent numerator export); single-route RustFlow master uncertainty (A/B = two RustFlow regulator fits at 18 and 14 samples, same engine; empirical allowance, verified_digits 10, no rigorous enclosure); archived500 kinematic point only; fresh-prime check = same-checkpoint RustRed points at primes 900/901 (no independent IBP reduction); published orders eps^-8..eps^+1 (two-loop physical eps^-4..eps^+1); certified master window [-4,+3]; greedy ISP basis (M0025aa4e94: 3 greedy massless-square ISPs, not a reviewed choice); max master order used +2 (R valuation -1); no order beyond +3 required; masters partly analytic-verified only (double tadpoles + tadpole x bubble to <=1.9e-48); remaining masters RustFlow-only
- D5612: single numerator exporter (wave1_exact_numerators, first use on these families; no second independent numerator export); single-route RustFlow master uncertainty (A/B = two RustFlow regulator fits at 18 and 14 samples, same engine; empirical allowance, verified_digits 10, no rigorous enclosure); archived500 kinematic point only; fresh-prime check = same-checkpoint RustRed points at primes 900/901 (no independent IBP reduction); published orders eps^-8..eps^+1 (two-loop physical eps^-4..eps^+1); certified master window [-4,+3]; greedy ISP basis (M0025aa4e94: 3 greedy massless-square ISPs, not a reviewed choice); max master order used +2 (R valuation -1); no order beyond +3 required; masters partly analytic-verified only (double tadpoles + tadpole x bubble to <=1.9e-48); remaining masters RustFlow-only
- D5250: single numerator exporter (wave1_exact_numerators, first use on these families; no second independent numerator export); single-route RustFlow master uncertainty (A/B = two RustFlow regulator fits at 18 and 14 samples, same engine; empirical allowance, verified_digits 10, no rigorous enclosure); archived500 kinematic point only; fresh-prime check = same-checkpoint RustRed points at primes 900/901 (no independent IBP reduction); published orders eps^-8..eps^+1 (two-loop physical eps^-4..eps^+1); certified master window [-4,+3]; pre-built M349fbd42d0 manifest ISPs (reused unchanged); max master order used +1 (R valuation 0); no order beyond +3 required; masters partly analytic-verified only (double tadpoles + tadpole x bubble to <=1.9e-48); remaining masters RustFlow-only
- D5307: single numerator exporter (wave1_exact_numerators, first use on these families; no second independent numerator export); single-route RustFlow master uncertainty (A/B = two RustFlow regulator fits at 18 and 14 samples, same engine; empirical allowance, verified_digits 10, no rigorous enclosure); archived500 kinematic point only; fresh-prime check = same-checkpoint RustRed points at primes 900/901 (no independent IBP reduction); published orders eps^-8..eps^+1 (two-loop physical eps^-4..eps^+1); certified master window [-4,+3]; pre-built M349fbd42d0 manifest ISPs (reused unchanged); max master order used +1 (R valuation 0); no order beyond +3 required; masters partly analytic-verified only (double tadpoles + tadpole x bubble to <=1.9e-48); remaining masters RustFlow-only

## Quantity and charts

signed Re and Im of 2 sum_{spins,colours} B^* M_G in GeV^-2, unaveraged, bare, 't Hooft-Veltman (D_s = D = 4 - 2 eps), Feynman gauge, g_s = y_t = 1; gg: physical polarisation sums as in the exporter (calibrated against the public opposite-beam-reference values)

X = K (Im S, -Re S), K = 2/((16 pi^2)^2 m_t^2), S = sum_r R_r M_r in exp|mu=mt master units (e^{eps gamma_E} d^Dk/(i pi^{D/2}) per loop, m_t = 1). m_t = binary64(173.3) = 3048725841497293/17592186044416 GeV; L = ln(1/m_t^2):

| chart | relation |
|---|---|
| `raw\|mu=mt` | S e^{-2 gamma_E eps} |
| `exp\|mu=mt` | S |
| `raw\|mu2=1` | S e^{(2L - 2 gamma_E) eps} |
| `exp\|mu2=1` | S e^{2 L eps} |

Each entry gives `re`, `im` (185 significant digits, verbatim from the producer), `u_abs` (published outward ceiling, 6 significant digits), `u_abs_producer` (the producer's round-to-nearest), `u_abs_exact_45d` (the exact propagated u_abs, 45 digits), `route_AB`, `numerical_zero` and `u_rel`. `manifest.json` pins a SHA-256 digest of every graph's numbers and of every complete producer graph record.

Uncertainty: u_abs = ROUND_CEILING to 6 significant digits of u_abs_exact_45d, the maximum of the certifications' exact forms of K sum_k |f_k| sum_r |rho_r| (10 x alias + |A - B| + (|Re A| + |Im A|) 10^-(digits-1)) + |route A - route B| (bank allowances; f_k the chart factors), recomputed at release; u_abs_producer = the producer's round-to-nearest 6-digit print of the same quantity; values printed to 185 significant digits, route_AB = |route A - route B|; numerical_zero: max(|re|, |im|) <= u_abs; u_rel = u_abs / max(|re|, |im|)

## u_abs rounding

The exact u_abs is recomputed at release from the pinned exact R_r(eps) Laurent rationals (series_sha256 per graph, identical to the certification's independent exact rebuild) and the pinned RustFlow banks, in licensed Symbolica 1400-bit Float, with every exact form used by the certifications (with and without the digits term; the code-faithful hkc form); their maximum is `u_abs_exact_45d`. `u_abs = ROUND_CEILING(u_abs_exact_45d, 6 digits)` on all 400 entries; the producer's round-to-nearest fell short on 135 (max 4.12e-06 relative), now raised. `verify.py` checks u_abs >= exact and the ceiling rule entry by entry, and that `u_abs_producer` is the round-to-nearest of the same exact value.

## Graphs

| graph | cell | family | lines | chart | master bank | certification | numerator | orders | Re eps^0 (`exp\|mu=mt`) |
|---|---|---|---|---|---|---|---|---|---|
| D5044 | `gg-two_loop_born-0` | M0025aa4e94 | 5 | FamId | M0025aa4e94 RustFlow bank (+2) | Claude Opus 5.5: release-with-label | single exporter | eps^-4..eps^+1 | `2.511166134679507755197575195662596933200586961e-8` (46 digits) |
| D5117 | `gg-two_loop_born-0` | M0025aa4e94 | 5 | FamBeam | M0025aa4e94_FamBeam RustFlow bank (+2) | Claude Opus 5.5: release-with-label | single exporter | eps^-4..eps^+1 | `1.820149805948129310844765050784032018892370489e-8` (46 digits) |
| D5191 | `gg-two_loop_born-0` | M0025aa4e94 | 5 | FamBeam | M0025aa4e94_FamBeam RustFlow bank (+2) | Claude Opus 5.5: release-with-label | single exporter | eps^-4..eps^+1 | `-2.316961220207706015617584693280865433256273897e-8` (46 digits) |
| D5193 | `gg-two_loop_born-0` | M0025aa4e94 | 5 | FamId | M0025aa4e94 RustFlow bank (+2) | Claude Opus 5.5: release-with-label | single exporter | eps^-4..eps^+1 | `-2.837745023540184257997492618453832571477528737e-8` (46 digits) |
| D5350 | `gg-two_loop_born-0` | M0025aa4e94 | 5 | FamHeavy | M0025aa4e94_FamHeavy RustFlow bank (+2) | Claude Opus 5.5: release-with-label | single exporter | eps^-4..eps^+1 | `-1.987229258661185329353705935272898952763157158e-8` (46 digits) |
| D5468 | `gg-two_loop_born-0` | M0025aa4e94 | 5 | FamBeamHeavy | M0025aa4e94_FamBeamHeavy RustFlow bank (+2) | Claude Opus 5.5: release-with-label | single exporter | eps^-4..eps^+1 | `-3.531899259972678787077231049259088921748375403e-8` (46 digits) |
| D5588 | `gg-two_loop_born-0` | M0025aa4e94 | 5 | FamBeamHeavy | M0025aa4e94_FamBeamHeavy RustFlow bank (+2) | Claude Opus 5.5: release-with-label | single exporter | eps^-4..eps^+1 | `2.303945568957562792961633157329361734591528362e-8` (46 digits) |
| D5612 | `gg-two_loop_born-0` | M0025aa4e94 | 5 | FamHeavy | M0025aa4e94_FamHeavy RustFlow bank (+2) | Claude Opus 5.5: release-with-label | single exporter | eps^-4..eps^+1 | `1.910049691630533383742687261612078370852752126e-8` (46 digits) |
| D5250 | `gg-two_loop_born-0` | M349fbd42d0 | 5 | FamId | M349fbd42d0 RustFlow bank (+1) | Claude Opus 5.5: release-with-label | single exporter | eps^-4..eps^+1 | `-1.489628618081774905097127249674085175216600650e-7` (46 digits) |
| D5307 | `gg-two_loop_born-0` | M349fbd42d0 | 5 | FamId | M349fbd42d0 RustFlow bank (+1) | Claude Opus 5.5: release-with-label | single exporter | eps^-4..eps^+1 | `4.684685149618793259092445928532016084930283959e-7` (46 digits) |

### Additional labels per graph

#### D5044

- Integral family M0025aa4e94, export chart FamId, 5 loop lines, cell gg-two_loop_born-0 (dashboard family coupled-top-loop-higgs-on-open-line).
- Masters: RustFlow bank M0025aa4e94 (sha256 3beed49ae28a...); 12 nonzero master coefficients; R_r(eps) valuations [-1, 0]; max master order used +2 (certified window [-4,+3]); master count and max master order verified from the exact R_r(eps) Laurent rationals (release recomputation, identical to the certification's exact rebuild: 119 / 119 coefficients).
- u_abs outward ceiling: 9 of 40 chart x order entries raised from the producer's round-to-nearest (max producer shortfall 1.60e-06 relative); published u_abs >= exact on 40 / 40.
- ISP basis: greedy ISP basis (3 greedy massless-square ISPs).
- UV pole near-match below 16 digits (certified): eps^-1 Re agrees with the light-quark-loop partner(s) (mass-independent fermion-loop UV pole) D1042 at 15.40 significant digits in 4 chart(s); every finite part (eps^0, eps^+1) is distinct.

#### D5117

- Integral family M0025aa4e94, export chart FamBeam, 5 loop lines, cell gg-two_loop_born-0 (dashboard family coupled-top-loop-higgs-on-open-line).
- Masters: RustFlow bank M0025aa4e94_FamBeam (sha256 3151ac5c7f29...); 12 nonzero master coefficients; R_r(eps) valuations [-1, 0]; max master order used +2 (certified window [-4,+3]); master count and max master order verified from the exact R_r(eps) Laurent rationals (release recomputation, identical to the certification's exact rebuild: 119 / 119 coefficients).
- u_abs outward ceiling: 11 of 40 chart x order entries raised from the producer's round-to-nearest (max producer shortfall 1.44e-06 relative); published u_abs >= exact on 40 / 40.
- ISP basis: greedy ISP basis (3 greedy massless-square ISPs).
- UV pole near-match below 16 digits (certified): eps^-1 Re agrees with the light-quark-loop partner(s) (mass-independent fermion-loop UV pole) D1049 at 14.90 significant digits in 4 chart(s); every finite part (eps^0, eps^+1) is distinct.

#### D5191

- Integral family M0025aa4e94, export chart FamBeam, 5 loop lines, cell gg-two_loop_born-0 (dashboard family coupled-top-loop-higgs-on-open-line).
- Masters: RustFlow bank M0025aa4e94_FamBeam (sha256 3151ac5c7f29...); 12 nonzero master coefficients; R_r(eps) valuations [-1, 0]; max master order used +2 (certified window [-4,+3]); master count and max master order verified from the exact R_r(eps) Laurent rationals (release recomputation, identical to the certification's exact rebuild: 119 / 119 coefficients).
- u_abs outward ceiling: 20 of 40 chart x order entries raised from the producer's round-to-nearest (max producer shortfall 1.98e-06 relative); published u_abs >= exact on 40 / 40.
- ISP basis: greedy ISP basis (3 greedy massless-square ISPs).
- eps^-1 corroboration (certified): eps^-1 Re equals the light-quark-loop partner D1057 to rel 1.23e-16 (mass-independent fermion-loop UV pole); eps^0 differs as expected; the release scan finds the match in 4 files (exp|mu2=1, exp|mu=mt, raw|mu2=1, raw|mu=mt), allow-listed in identity.json.

#### D5193

- Integral family M0025aa4e94, export chart FamId, 5 loop lines, cell gg-two_loop_born-0 (dashboard family coupled-top-loop-higgs-on-open-line).
- Masters: RustFlow bank M0025aa4e94 (sha256 3beed49ae28a...); 12 nonzero master coefficients; R_r(eps) valuations [-1, 0]; max master order used +2 (certified window [-4,+3]); master count and max master order verified from the exact R_r(eps) Laurent rationals (release recomputation, identical to the certification's exact rebuild: 119 / 119 coefficients).
- u_abs outward ceiling: 19 of 40 chart x order entries raised from the producer's round-to-nearest (max producer shortfall 2.76e-06 relative); published u_abs >= exact on 40 / 40.
- ISP basis: greedy ISP basis (3 greedy massless-square ISPs).
- UV pole near-match below 16 digits (release scan, same mechanism, not listed by the certification): eps^-1 Re agrees with the light-quark-loop partner(s) (mass-independent fermion-loop UV pole) D1059 at 14.72 significant digits in 4 chart(s); every finite part (eps^0, eps^+1) is distinct.

#### D5350

- Integral family M0025aa4e94, export chart FamHeavy, 5 loop lines, cell gg-two_loop_born-0 (dashboard family coupled-top-loop-higgs-on-open-line).
- Masters: RustFlow bank M0025aa4e94_FamHeavy (sha256 6f55f0408a5a...); 12 nonzero master coefficients; R_r(eps) valuations [-1, 0]; max master order used +2 (certified window [-4,+3]); master count and max master order verified from the exact R_r(eps) Laurent rationals (release recomputation, identical to the certification's exact rebuild: 119 / 119 coefficients).
- u_abs outward ceiling: 7 of 40 chart x order entries raised from the producer's round-to-nearest (max producer shortfall 2.23e-06 relative); published u_abs >= exact on 40 / 40.
- ISP basis: greedy ISP basis (3 greedy massless-square ISPs).
- eps^-1 corroboration (certified): eps^-1 Re equals the light-quark-loop partner D1064 to rel 5.34e-16 (mass-independent fermion-loop UV pole); eps^0 differs as expected; the release scan finds the match in 4 files (exp|mu2=1, exp|mu=mt, raw|mu2=1, raw|mu=mt), allow-listed in identity.json.

#### D5468

- Integral family M0025aa4e94, export chart FamBeamHeavy, 5 loop lines, cell gg-two_loop_born-0 (dashboard family coupled-top-loop-higgs-on-open-line).
- Masters: RustFlow bank M0025aa4e94_FamBeamHeavy (sha256 5a6caf832e43...); 12 nonzero master coefficients; R_r(eps) valuations [-1, 0]; max master order used +2 (certified window [-4,+3]); master count and max master order verified from the exact R_r(eps) Laurent rationals (release recomputation, identical to the certification's exact rebuild: 119 / 119 coefficients).
- u_abs outward ceiling: 17 of 40 chart x order entries raised from the producer's round-to-nearest (max producer shortfall 1.86e-06 relative); published u_abs >= exact on 40 / 40.
- ISP basis: greedy ISP basis (3 greedy massless-square ISPs).
- UV pole near-match below 16 digits (release scan, same mechanism, not listed by the certification): eps^-1 Re agrees with the light-quark-loop partner(s) (mass-independent fermion-loop UV pole) D1074 at 14.78 significant digits in 4 chart(s); every finite part (eps^0, eps^+1) is distinct.

#### D5588

- Integral family M0025aa4e94, export chart FamBeamHeavy, 5 loop lines, cell gg-two_loop_born-0 (dashboard family coupled-top-loop-higgs-on-open-line).
- Masters: RustFlow bank M0025aa4e94_FamBeamHeavy (sha256 5a6caf832e43...); 12 nonzero master coefficients; R_r(eps) valuations [-1, 0]; max master order used +2 (certified window [-4,+3]); master count and max master order verified from the exact R_r(eps) Laurent rationals (release recomputation, identical to the certification's exact rebuild: 119 / 119 coefficients).
- u_abs outward ceiling: 12 of 40 chart x order entries raised from the producer's round-to-nearest (max producer shortfall 1.35e-06 relative); published u_abs >= exact on 40 / 40.
- ISP basis: greedy ISP basis (3 greedy massless-square ISPs).
- UV pole near-match below 16 digits (release scan, same mechanism, not listed by the certification): eps^-1 Re agrees with the light-quark-loop partner(s) (mass-independent fermion-loop UV pole) D1086 at 15.82 significant digits in 4 chart(s); every finite part (eps^0, eps^+1) is distinct.

#### D5612

- Integral family M0025aa4e94, export chart FamHeavy, 5 loop lines, cell gg-two_loop_born-0 (dashboard family coupled-top-loop-higgs-on-open-line).
- Masters: RustFlow bank M0025aa4e94_FamHeavy (sha256 6f55f0408a5a...); 12 nonzero master coefficients; R_r(eps) valuations [-1, 0]; max master order used +2 (certified window [-4,+3]); master count and max master order verified from the exact R_r(eps) Laurent rationals (release recomputation, identical to the certification's exact rebuild: 119 / 119 coefficients).
- u_abs outward ceiling: 17 of 40 chart x order entries raised from the producer's round-to-nearest (max producer shortfall 4.12e-06 relative); published u_abs >= exact on 40 / 40.
- ISP basis: greedy ISP basis (3 greedy massless-square ISPs).
- UV pole near-match below 16 digits (release scan, same mechanism, not listed by the certification): eps^-1 Re agrees with the light-quark-loop partner(s) (mass-independent fermion-loop UV pole) D1091 at 14.53 significant digits in 4 chart(s); every finite part (eps^0, eps^+1) is distinct.

#### D5250

- Integral family M349fbd42d0, export chart FamId, 5 loop lines, cell gg-two_loop_born-0 (dashboard family two-loop-vertex-top-line).
- Masters: RustFlow bank M349fbd42d0 (sha256 38cfc72d3d22...); 7 nonzero master coefficients; R_r(eps) valuations [0]; max master order used +1 (certified window [-4,+3]); master count and max master order verified from the exact R_r(eps) Laurent rationals (release recomputation, identical to the certification's exact rebuild: 91 / 91 coefficients).
- u_abs outward ceiling: 11 of 40 chart x order entries raised from the producer's round-to-nearest (max producer shortfall 2.37e-06 relative); published u_abs >= exact on 40 / 40.
- ISP basis: pre-built manifest ISPs.

#### D5307

- Integral family M349fbd42d0, export chart FamId, 5 loop lines, cell gg-two_loop_born-0 (dashboard family two-loop-vertex-top-line).
- Masters: RustFlow bank M349fbd42d0 (sha256 38cfc72d3d22...); 7 nonzero master coefficients; R_r(eps) valuations [0]; max master order used +1 (certified window [-4,+3]); master count and max master order verified from the exact R_r(eps) Laurent rationals (release recomputation, identical to the certification's exact rebuild: 91 / 91 coefficients).
- u_abs outward ceiling: 12 of 40 chart x order entries raised from the producer's round-to-nearest (max producer shortfall 3.76e-06 relative); published u_abs >= exact on 40 / 40.
- ISP basis: pre-built manifest ISPs.

## Findings

- (a) Inventory: 10/10 targets released with label; 0 withheld.
- (b) Certification: Claude Opus 5.5, CERTIFIED: release-with-label for 10/10 (D5044, D5117, D5191, D5193, D5350, D5468, D5588, D5612, D5250, D5307); withheld: [].
- (c) Master banks (not shipped): M0025aa4e94, M0025aa4e94_FamBeam, M0025aa4e94_FamBeamHeavy, M0025aa4e94_FamHeavy, M349fbd42d0; certified eps^-4..eps^+3.
- (d) Clean-room numerators: none (single numerator exporter).
- (e) u_abs: outward ceiling on 135 / 400 entries raised; 0 published shortfalls.
- (f) Repository overlap audit: see below.
- (g) Shared-value pairs: none.
- (h) Resources: 0 remote runs; 0.00 CHF; release work on 8 pinned cores within a 4,800 CPU-s cap.

## Overlap audit

Full scan of every tracked file at the base revision `0030ebbe` (6263 files: 4572 plain, 1682 gzip, 9 xz; 0 unreadable; 2,627,893,687 bytes decompressed): every printed nonzero Re and Im component of the 10 graphs (all orders and charts; 544 components) against every number token with 12 or more significant digits. 708 hits at 12 digits, all at pole orders (eps^-1 re: 708), **0 at eps^0 or eps^+1**; 112 matches at 16 or more digits (scanner rule: one unit in the 16th significant digit), **all allow-listed** (8 records in `identity.json`), **0 unexplained**; 24 explained coincidences below 16 digits; real control (D1479|exp|mu=mt|0|re (published at defa9fbd)) found 2 times in 2 files; in-worker injections (signed and unsigned, plain, gzip, xz) fire in 8 / 8 workers.

The 10 stable ids appear only without values (38 file mentions: the dashboard tables and open-target listings); no value-bearing record of any key exists. The repository guard of `verify.py` skips only the allow-listed components in the 0 listed value tables.

## Public-text transformations

- certification texts that name workspace aliases, the release-steward slot or worker tags are restated with them written out (the repository, the serving checkout, the release steward, the first-10 certification, the predecessor producer run, the certification's ceiling table by digest); no other change
- the producer milestone carries workspace scripts, cluster paths and unrelated batch items; its failed_or_unmet_first items are given verbatim, the remaining content is pinned by SHA-256 and content digest in manifest.json
- per-graph producer file locations and process metadata are omitted (the complete producer graph records are pinned by digest in manifest.json)

## Verification

`python3 verify.py` (Python 3 standard library, offline; writes nothing) checks the pins and manifest, schema, identity and counts, labels and disclosures, findings, verbatim value digests, value format, uncertainty flags, zero floors and high poles, constants, the exact chart transport, the outward ceiling u_abs entry by entry, the overlap and pair registries, the repository guard, public-text hygiene and the summary. `python3 verify.py --inject all` runs every registered negative control and exits 0 only if each one is detected with its predicted diagnostic; `--inject MODE` runs one control and exits 1 when it is detected; an unknown mode exits 2.

## Files

- `README.md` (this file), `results.json`, `identity.json`, `catalogue_entries.json`, `manifest.json`, `verify.py`, `verification_summary.json`, `MANIFEST.sha256`.
