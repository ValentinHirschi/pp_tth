# Meac331a29c: 8 leading-colour n_l^0 two-loop graphs on 6-line mask-237 tops (release with label; q qbar 2 / 2)

Bare single-graph full SU(3) Born interferences of **8** two-loop n_l^0 graphs of the integral family **Meac331a29c** with leading-colour support, on 6-line tops of mask 237 reduced to the 44-master banks of the **FamId** and **FamHeavy** charts: **D656** and **D669** in `qqbar-two_loop_born-0` (leading N_c^2 support; both q qbar graphs of the family, **2 / 2**) and **D2732**, **D5339**, **D5459**, **D2745**, **D5201**, **D5214** in `gg-two_loop_born-0` (leading N_c^3 support), at the archived 500 GeV event, orders eps^-4..eps^0 plus supplemental eps^+1 in 4 charts (raw and exp measure x mu = m_t and mu^2 = 1 GeV^2), with eps^-8..eps^-5 as diagnostic zeros. Verdict **8/8 release-with-label**; the values are full SU(3) graph values (**isolated leading-colour coefficients withheld**); the producer's master banks are **not shipped** (provenance digests only).

## failed_or_unmet_first

Release steward (Claude Opus 5.5):

- Full SU(3) values, not isolated leading-colour coefficients: the 8 graphs were selected for leading-colour support (q qbar N_c^2, gg N_c^3), but every printed number is the full SU(3) bare Born interference of the individual graph. Withhold them as isolated leading-power coefficients; the four ordered gg graphs (D5201, D5214, D5339, D5459) also carry a second, subleading Born projection (SU(3) weights 256/27 and -32/27).
- Single archived500 event only. The clean-room numerators are verified as exact polynomials at archived500 and after a beam exchange; at an unrelated rational on-shell event only an independent self-check of the two calculations exists.
- Master banks not shipped (provenance digests only), certified eps^-4..eps^+3. The 1e-118 analytic Laurent goal is missed for the on-shell bubble x tadpole masters (N = 40 aliasing: up to 1.906e-107 through eps^+2 and 3.812e-107 at eps^+3), covered by the reported alias uncertainties; the worst saved boundary point 2^-606.99031 (29 of 60 saved points per chart above 2^-608) passes the 2^-580 gate.
- High poles eps^-8..eps^-3 and Im eps^-2 are numerical zeros within u_abs. With independently extracted masters 288 of the 640 printed components (residuals at orders -6..-3 and Im eps^-2) change beyond half a last digit, all within u_abs: residual digits carry no physical precision.
- Exporter: D5214 and D5459 reach 7/8 built-in negative controls (documented zero-word pivot-0 no-op); the other 6 graphs 8/8.
- The independent certification ran at a1db282a; this release's own full overlap scan ran at 3567e02b (the dashboard v56 commit; no benchmark file changed in between). The in-package verifier's repository guard reads value-bearing benchmark result tables only (results.json, release-table.json and their gzip forms) and counts stable-id mentions in metadata for information only, so later citations of this package keep it green; the full scan of every tracked file was run by the release steward before the commit.
- Count correction: the producer's 'not covered' item (verbatim below) speaks of 54 non-leading open gg Meac331a29c graphs; the independent gg colour inventory gives 60 open gg graphs of the family, 12 with leading N_c^3 support and 48 without, so the non-leading count is 48 (54 is the number of gg graphs of the family still open after this package: the other 6 leading ones plus the 48 non-leading ones).
- Producer process deviations (6 ledger lines reconstructed from GNU time files, early metering wrappers pinned after start, one 0.07 CPU-s import failure recorded post hoc, gg reductions on 38 + 1 primes) are disclosed below; none changes a value.

Independent certification (GPT 6.3 Astra), verbatim:

- The graph values are full SU(3) Born interferences for graphs with leading-colour support. They cannot be used directly as isolated leading-power coefficients. The four ordered gg graphs have a second, subleading Born projection.
- The producer boundary summary covers k=0,1 on two routes. Across all saved points 29 of 60 per chart exceed 2^-608. The worst is 2^-606.99031 and passes the preregistered 2^-580 gate.
- The absolute 1e-118 analytic Laurent goal fails for the on-shell bubble times tadpole at N=40. Errors reach 1.906e-107 through +2 and 3.812e-107 at +3. The reported alias estimates cover them.
- The supplied exports contain only the archived event. A beam exchange gives an exact crossed-event comparison. At an unrelated rational event only the two independent calculations can be compared.
- Half-ULP replay passes for all printed components using the serialized bank. With independently extracted masters, the tiny residuals at orders -6 through -3 and the imaginary part at -2 change beyond half a last digit. All are within u_abs. Do not interpret the residual digits as physical precision.
- Six producer timing records were reconstructed. One 0.07 CPU-s failure was estimated. The gg construction prime allocation was extended as disclosed.

Producer run record (Claude Opus 5.5), with the public-text transformations below:

- G3 ran 2 new mask-223 construction primes (roles 16, 17), not the requested 6-8: the preregistered G3 sub-cap of 800 CPU-s holds two ~298 CPU-s primes plus the 109 CPU-s progress monitor (704 CPU-s used); 16 checkpoints, 32.4% of coefficients stabilized, 0 contradictions
- Ledger incident: the metering wrapper script was rewritten in place (an affinity patch) while 6 metered steps were running, so those steps did not append their ledger lines; the CPU time and RSS of the two bank reconstructions (FamId, FamHeavy) and four exports (D390, D656, D669, D2803) were taken from their GNU time files and appended afterwards with a note; no CPU went unmeasured.
- Early metering wrappers (not the compute processes) were started without CPU affinity before that patch and were pinned afterwards to the run's reserved CPU set; every compute process ran pinned.
- One direct 0.07 CPU-s run (an import error in the contraction script) was recorded post hoc in the ledger with a note.
- analytic Laurent calibration <= 1e-118 met for the double-tadpole masters only (5.4228e-119); the on-shell bubble x tadpole masters reach 1.906e-107 at N = 40 (aliasing-limited, Laurent radius 1/2; covered by their alias estimate; same-40-point analytic vs flow 8.4554e-174)
- gg reductions needed 38 + 1 primes: the 36 preregistered construction roles were extended by spare roles 58..63 (fresh, disjoint from all verification roles)
- G0 calibration on the FamHeavy chart (D2803) is limited to 14.91 digits by the binary64 public values (FamId: D390 44.84, D707 44.45 digits)
- G2: the eta-DE of the FULL closure(255) systems was not resolved (64-point eta slice of the top rows did not fit); diagonal (maximal-cut) blocks are characterised. M477c971056 sector 255 has 0 maximal-cut masters. The CPU-h estimate (three families 131.2-1123.5 CPU-h) is a model, not a measurement
- not covered: the other 6 open gg leading N_c^3 Meac331a29c graphs (sectors 238/239, 7-line) and the 54 non-leading open gg Meac331a29c graphs; M0d83a1568c open graphs (8 qqbar N_c^2, 31 gg N_c^3) are outside this slot
- The preregistration record carries an internal path component 3 times (it was hashed before the run's word list was applied to it); the run record has 0 such hits. Some census and exporter field names carry the same word; they are tool field names, not labels.
- 12 metered steps exited non-zero and were rerun: the census, the preregistration, two calibration steps, the two gg reductions and their two verifications, three steps of the probe of M477c971056 and the preflight overlap scan.

Producer results file:

- analytic Laurent calibration <= 1e-118 met only for the double-tadpole masters (5.4e-119); the on-shell bubble x tadpole masters (Laurent radius 1/2) reach 1.9e-107 at N = 40, i.e. they are N = 40 aliasing-limited (their alias estimate covers the true error; same-40-point analytic vs flow agreement 2.5e-173; pointwise >= 183.5 digits)
- gg reductions (jobs gg-FamId, gg-FamHeavy) needed 38 construction primes + 1 stability prime: the 36 preregistered construction roles were extended by spare roles 58..63 (fresh, disjoint from every verification role); documented deviation
- G0 calibration of the FamHeavy chart (D2803) is limited to 14.91 digits by the binary64 public values; FamId (D390, D707) agree to 44.8 / 44.5 digits with the 35-digit public values

## Credits and authorization

- Producer: **Claude Opus 5.5** (numerator exports, modular IBP reductions with fresh-prime verification, the two 44-master banks by differential equations, 160-digit contraction). Release packaging: **Claude Opus 5.5**.
- Independent cross-model certification: **GPT 6.3 Astra** (independent IBP over 4 primes, independent 900-bit master solution, exact Laurent and chart transport replay, half-ULP checks, negative controls, repository census) and the **clean-room polynomial Feynman-rule numerator verification of all 8 graphs** (D = 4, 5, 6, 7, including beam crossing).
- AUTHORIZED for public benchmark release by the independent cross-model certification (GPT 6.3 Astra: PASS-WITH-FINDINGS, all 8 graphs release-with-label with the isolated leading-colour coefficient withheld, both 44-master banks certified eps^-4..eps^+3) and its clean-room polynomial Feynman-rule numerator verification of all 8 graphs. Graph-only release: the producer's master banks are pinned for provenance and not shipped.

## Dashboard move

To be applied by the dashboard steward from `catalogue_entries.json`; not by this commit: **8 x `not_started -> complete (release with label)`** (no pending package moves at the base revision).

- `qqbar-two_loop_born-0`: **386 -> 388 / 639** (+2)
- `gg-two_loop_born-0`: **1,597 -> 1,603 / 3,313** (+6)
- public two-loop coverage: **2,513 -> 2,521 / 4,482 (56.1% -> 56.2%)**, 0 duplicates, 0 key collisions
- family Meac331a29c (n_l^0): **8 / 62** public after this package (0 before), **54 open**; q qbar **2 / 2 = 100.0%**, gg 6 / 60
- inventory families: q qbar gauge-top-line +2, gg two-loop-vertex-top-line +6
- new_graph_count = 8: every graph is `not_started` at base revision `3567e02b`; 0 graph-ID overlap with any published dashboard move
- Key: the composite **(stable_id, cell)**. Display names are per cell.

## Disclosed labels

1. archived500 only: a single archived 500 GeV event; no other phase-space point.
2. Full SU(3) bare unaveraged complex Born interference of each individual graph with leading-colour support, including the factor two, in GeV^-2, with unit couplings (g_s = y_t = 1), four-dimensional external states in the 't Hooft-Veltman scheme and Feynman gauge; gauge dependent; no cell or amplitude completion. Withhold as isolated leading-power coefficients: the values are full SU(3) Born interferences, not isolated leading-colour coefficients, and the four ordered gg graphs (D5201, D5214, D5339, D5459) also carry a second, subleading Born projection.
3. Clean-room polynomial Feynman-rule numerators (GPT 6.3 Astra) verified for all 8 graphs by exact polynomial equality in all eleven denominator variables at D = 4, 5, 6, 7, at archived500 and after exchanging the incoming beams (beam crossing); the unrelated rational on-shell event passed an independent self-check only.
4. Graph orders eps^-4..eps^0 plus supplemental eps^+1 for all 8 graphs (every master order it needs is certified; eps^+1 is not a science order); eps^-8..eps^-5 are printed as diagnostic exact-zero checks.
5. Master banks NOT SHIPPED (provenance digests only): the producer's two 44-master banks of mask 237, FamId (SHA-256 ad61bec2de69f568de6cc6116bfbb9471dffb16df3a7921001173ca38fd63a87) and FamHeavy (SHA-256 b43ac563a1b99d1e4875fdca3864a8516a73e3c52df15d3ecc5d7d8680ae5d95), combined file SHA-256 14e7a38caff14bbbb2b0ae8a8f69c374363997e07504612cd08c31bdd9652f42, are certified eps^-4..eps^+3 by the independent certification (704 certified master coefficients); orders outside eps^-4..eps^+3 are diagnostic only. Worst saved boundary residual 2^-606.99031 < 2^-580 (29 of 60 saved points per chart above 2^-608). The on-shell bubble x tadpole masters are N = 40 aliasing-limited: analytic errors up to 1.906e-107 through eps^+2 and 3.812e-107 at eps^+3, covered by the reported alias uncertainties.
6. Use the printed absolute uncertainties u_abs (tenfold alias estimate plus route, master, serialization and arithmetic terms and the half-ULP of the 45-digit print). Treat the high poles (eps^-8..eps^-3) and the imaginary double-pole residual (Im eps^-2) as numerical zero within u_abs; residual digits there carry no physical precision. Input kinematic uncertainty excluded.
7. Single numerator exporter: the reductions start from the repository exporter's words; built-in exporter controls 8/8 on D656, D669, D2732, D2745, D5201 and D5339, 7/8 on D5214 and D5459 (documented zero-word pivot-0 no-op). The clean-room numerators of the third label are an independent implementation.

Rule: Every graph carries all 7 standing labels plus its additional_labels. All 8 graphs are released with label; none is withheld; isolated leading-colour coefficients are withheld.

Scope note: first public graphs of Meac331a29c: 8 / 62 n_l^0 graphs public after this package (54 open); both q qbar graphs of the family (2 / 2 = 100.0%); gg 6 / 60. Public two-loop count: 2,513 -> 2,521 / 4,482 (56.1% -> 56.2%). Graph values only: the master banks are not shipped.

## Quantity and charts

Signed Re and Im of X = K (Im S, -Re S) with S(eps) = sum_r R_r(eps) M_r(eps), R_r = i num/den (exporter convention), K = 2/((16 pi^2)^2 m_t^2): the bare unaveraged full SU(3) twice Born interference 2 sum_{spins,colours} B^* M_G of one graph in GeV^-2, 't Hooft-Veltman scheme with four-dimensional external states, Feynman gauge, g_s = y_t = 1. m_t = binary64(173.3) = 3048725841497293/17592186044416 GeV. With S the exp|mu=mt Laurent series and L = ln(1/m_t^2):

| chart | relation |
|---|---|
| `raw\|mu=mt` | S e^{-2 gamma_E eps} |
| `exp\|mu=mt` | S |
| `raw\|mu2=1` | S e^{(2L - 2 gamma_E) eps} |
| `exp\|mu2=1` | S e^{2 L eps} |

Each entry gives `re`, `im` (45 significant digits), `u_abs`, `u_rel`, `numerical_zero` and the allowance `parts`. All numbers are copied verbatim from the producer's results; `manifest.json` pins a SHA-256 digest of every graph's numbers and of every complete producer graph record.

Allowance: u_abs per (chart, order) = 10 x alias + |route A - mixed circle| + propagated master |A - B| + master serialization (5e-120 relative) + |Decimal - mpmath| + half-ULP of the 45-digit print, rounded up to 3 significant digits; parts lists the first five terms; u_rel = u_abs / |value| (null on numerical zeros); numerical_zero means |value| <= u_abs.

Contraction: 160-digit contraction (Decimal and an independent mpmath evaluation) of the exact reduction coefficients R_r(eps) with the 640-bit N = 40 Laurent bank of the chart; certified master orders eps^-4..eps^+3 enforced when the bank is read.

## Graphs

| graph | cell | chart | colour support | Born projections | exporter controls | clean-room numerator | Re eps^-2 (`exp\|mu=mt`) | Re eps^0 (`exp\|mu=mt`) |
|---|---|---|---|---|---|---|---|---|
| D656 | `qqbar-two_loop_born-0` | FamId | leading N_c^2 support (value is the full SU(3) graph) | single colour structure | 8/8 | D = 4..7 + beam crossing | `9.25385956053458742039029397856628731753910434e-7` | `4.26843549545389389929387992847558848787173274e-6` |
| D669 | `qqbar-two_loop_born-0` | FamHeavy | leading N_c^2 support (value is the full SU(3) graph) | single colour structure | 8/8 | D = 4..7 + beam crossing | `8.46906324108642194734747713869538729148402823e-7` | `3.61655574551644789227368991577988078649838808e-6` |
| D2732 | `gg-two_loop_born-0` | FamId | leading N_c^3 support (value is the full SU(3) graph) | antisymmetric pair | 8/8 | D = 4..7 + beam crossing | `3.64662921764808191844123488453851704447963894e-7` | `1.66952505009430324520623600865526629248648990e-6` |
| D5339 | `gg-two_loop_born-0` | FamId | leading N_c^3 support (value is the full SU(3) graph) | ordered pair: leading and second subleading Born projection | 8/8 | D = 4..7 + beam crossing | `6.97551422879117930591750565001527157246948446e-7` | `3.01236579686004040049958776272623224816057856e-6` |
| D5459 | `gg-two_loop_born-0` | FamId | leading N_c^3 support (value is the full SU(3) graph) | ordered pair: leading and second subleading Born projection | 7/8 | D = 4..7 + beam crossing | `1.47683751751447811446416064672872737713131267e-6` | `7.07442563724299308210535412217742918761390976e-6` |
| D2745 | `gg-two_loop_born-0` | FamHeavy | leading N_c^3 support (value is the full SU(3) graph) | antisymmetric pair | 8/8 | D = 4..7 + beam crossing | `3.38427445711954899164134806034741709068703940e-7` | `1.44253230060486690188529633720202732654021143e-6` |
| D5201 | `gg-two_loop_born-0` | FamHeavy | leading N_c^3 support (value is the full SU(3) graph) | ordered pair: leading and second subleading Born projection | 8/8 | D = 4..7 + beam crossing | `8.73480633905283857820906089300223666829515756e-7` | `3.99138309546264144117295250873041301327578606e-6` |
| D5214 | `gg-two_loop_born-0` | FamHeavy | leading N_c^3 support (value is the full SU(3) graph) | ordered pair: leading and second subleading Born projection | 7/8 | D = 4..7 + beam crossing | `1.01023139002178321780734210463831564216985891e-6` | `3.91329157775193711754586721349987325725246868e-6` |

### Additional labels per graph

#### D656

- Independent certification required label (GPT 6.3 Astra, verbatim except the two-letter scheme abbreviation written out as 't Hooft-Veltman): D656, qqbar, FamId, Meac331a29c mask 237. Single archived500 event only. Full SU(3) graph with leading N_c^2 support. Bare unaveraged complex Born interference including factor two in GeV^-2, unit couplings, 't Hooft-Veltman external states, Feynman gauge. Gauge dependent. No cell or amplitude completion. Clean-room polynomial numerator verified at D=4,5,6,7 including beam crossing. Unrelated rational event self-check only. Graph orders -4 to 0 and supplemental +1, bank restricted to -4 through +3. Treat high poles and the imaginary double-pole residual as numerical zero within u_abs.
- q qbar colour: C_F^2 = (N^2 - 2 + N^-2)/4, SU(3) value 16/9 in the normalized inventory; the shipped full number includes the octet norm 2, so the N^2 part (coefficient 1/4) is 9/128 of it (bookkeeping from the certification; the value itself stays the full SU(3) graph).

#### D669

- Independent certification required label (GPT 6.3 Astra, verbatim except the two-letter scheme abbreviation written out as 't Hooft-Veltman): D669, qqbar, FamHeavy, Meac331a29c mask 237. Single archived500 event only. Full SU(3) graph with leading N_c^2 support. Bare unaveraged complex Born interference including factor two in GeV^-2, unit couplings, 't Hooft-Veltman external states, Feynman gauge. Gauge dependent. No cell or amplitude completion. Clean-room polynomial numerator verified at D=4,5,6,7 including beam crossing. Unrelated rational event self-check only. Graph orders -4 to 0 and supplemental +1, bank restricted to -4 through +3. Treat high poles and the imaginary double-pole residual as numerical zero within u_abs.
- q qbar colour: C_F^2 = (N^2 - 2 + N^-2)/4, SU(3) value 16/9 in the normalized inventory; the shipped full number includes the octet norm 2, so the N^2 part (coefficient 1/4) is 9/128 of it (bookkeeping from the certification; the value itself stays the full SU(3) graph).

#### D2732

- Independent certification required label (GPT 6.3 Astra, verbatim except the two-letter scheme abbreviation written out as 't Hooft-Veltman): D2732, gg, FamId, Meac331a29c mask 237. Single archived500 event only. Full SU(3) graph with leading N_c^3 support. Bare unaveraged complex Born interference including factor two in GeV^-2, unit couplings, 't Hooft-Veltman external states, Feynman gauge. Gauge dependent. No cell or amplitude completion. Clean-room polynomial numerator verified at D=4,5,6,7 including beam crossing. Unrelated rational event self-check only. Graph orders -4 to 0 and supplemental +1, bank restricted to -4 through +3. Treat high poles and the imaginary double-pole residual as numerical zero within u_abs.
- Antisymmetric gg colour pair: SU(3) projections -32/3 i and +32/3 i on the two ordered Born structures and 0 on the third.

#### D5339

- Independent certification required label (GPT 6.3 Astra, verbatim except the two-letter scheme abbreviation written out as 't Hooft-Veltman): D5339, gg, FamId, Meac331a29c mask 237. Single archived500 event only. Full SU(3) graph with leading N_c^3 support. Bare unaveraged complex Born interference including factor two in GeV^-2, unit couplings, 't Hooft-Veltman external states, Feynman gauge. Gauge dependent. No cell or amplitude completion. Clean-room polynomial numerator verified at D=4,5,6,7 including beam crossing. Unrelated rational event self-check only. Graph orders -4 to 0 and supplemental +1, bank restricted to -4 through +3. Treat high poles and the imaginary double-pole residual as numerical zero within u_abs.
- Ordered gg colour pair: SU(3) projections 256/27 and -32/27 on the two ordered Born structures and 64/9 on the third; the graph has a second, subleading Born projection, so a pure N_c^3 coefficient needs separate Born projections.

#### D5459

- Independent certification required label (GPT 6.3 Astra, verbatim except the two-letter scheme abbreviation written out as 't Hooft-Veltman): D5459, gg, FamId, Meac331a29c mask 237. Single archived500 event only. Full SU(3) graph with leading N_c^3 support. Bare unaveraged complex Born interference including factor two in GeV^-2, unit couplings, 't Hooft-Veltman external states, Feynman gauge. Gauge dependent. No cell or amplitude completion. Clean-room polynomial numerator verified at D=4,5,6,7 including beam crossing. Unrelated rational event self-check only. Graph orders -4 to 0 and supplemental +1, bank restricted to -4 through +3. Treat high poles and the imaginary double-pole residual as numerical zero within u_abs.
- Ordered gg colour pair: SU(3) projections -32/27 and 256/27 on the two ordered Born structures and 64/9 on the third; the graph has a second, subleading Born projection, so a pure N_c^3 coefficient needs separate Born projections.
- Exporter built-in controls 7/8: the undetected control is the documented zero-word pivot-0 no-op (7/7 effective).

#### D2745

- Independent certification required label (GPT 6.3 Astra, verbatim except the two-letter scheme abbreviation written out as 't Hooft-Veltman): D2745, gg, FamHeavy, Meac331a29c mask 237. Single archived500 event only. Full SU(3) graph with leading N_c^3 support. Bare unaveraged complex Born interference including factor two in GeV^-2, unit couplings, 't Hooft-Veltman external states, Feynman gauge. Gauge dependent. No cell or amplitude completion. Clean-room polynomial numerator verified at D=4,5,6,7 including beam crossing. Unrelated rational event self-check only. Graph orders -4 to 0 and supplemental +1, bank restricted to -4 through +3. Treat high poles and the imaginary double-pole residual as numerical zero within u_abs.
- Antisymmetric gg colour pair: SU(3) projections -32/3 i and +32/3 i on the two ordered Born structures and 0 on the third.

#### D5201

- Independent certification required label (GPT 6.3 Astra, verbatim except the two-letter scheme abbreviation written out as 't Hooft-Veltman): D5201, gg, FamHeavy, Meac331a29c mask 237. Single archived500 event only. Full SU(3) graph with leading N_c^3 support. Bare unaveraged complex Born interference including factor two in GeV^-2, unit couplings, 't Hooft-Veltman external states, Feynman gauge. Gauge dependent. No cell or amplitude completion. Clean-room polynomial numerator verified at D=4,5,6,7 including beam crossing. Unrelated rational event self-check only. Graph orders -4 to 0 and supplemental +1, bank restricted to -4 through +3. Treat high poles and the imaginary double-pole residual as numerical zero within u_abs.
- Ordered gg colour pair: SU(3) projections 256/27 and -32/27 on the two ordered Born structures and 64/9 on the third; the graph has a second, subleading Born projection, so a pure N_c^3 coefficient needs separate Born projections.

#### D5214

- Independent certification required label (GPT 6.3 Astra, verbatim except the two-letter scheme abbreviation written out as 't Hooft-Veltman): D5214, gg, FamHeavy, Meac331a29c mask 237. Single archived500 event only. Full SU(3) graph with leading N_c^3 support. Bare unaveraged complex Born interference including factor two in GeV^-2, unit couplings, 't Hooft-Veltman external states, Feynman gauge. Gauge dependent. No cell or amplitude completion. Clean-room polynomial numerator verified at D=4,5,6,7 including beam crossing. Unrelated rational event self-check only. Graph orders -4 to 0 and supplemental +1, bank restricted to -4 through +3. Treat high poles and the imaginary double-pole residual as numerical zero within u_abs.
- Ordered gg colour pair: SU(3) projections -32/27 and 256/27 on the two ordered Born structures and 64/9 on the third; the graph has a second, subleading Born projection, so a pure N_c^3 coefficient needs separate Born projections.
- Exporter built-in controls 7/8: the undetected control is the documented zero-word pivot-0 no-op (7/7 effective).

## Findings

- (a) Inventory: 8/8 targets released with label (q qbar 2, gg 6); 0 withheld; Meac331a29c 8 / 62 public, q qbar 2 / 2.
- (b) Master banks (not shipped): FamId and FamHeavy, 44 masters each, certified eps^-4..eps^+3 (704 coefficients); worst certified error over the alias estimate 0.8267778; worst saved boundary 2^-606.99031.
- (c) Independent algebra: PASS over 4 primes, 0 mismatches; basis 44 per chart.
- (d) Independent contraction: 320 complex values, 640 printed components, 192 zero flags; half-ULP replay passes with the serialized banks; with independently extracted masters 288 components change beyond half a last digit, all within u_abs.
- (e) Clean-room numerators: all 8 graphs, exact polynomial equality at D = 4..7 including beam crossing; colour: qqbar CF^2 = (N^2-2+N^-2)/4. The normalized SU(3) inventory gives 16/9, hence 9/64 to the N^2 coefficient 1/4. Full SU(3) graph weights include the octet norm 2, hence 9/128 from the shipped full number to the normalized coefficient. gg absolute SU(3) projections are the antisymmetric pair of magnitude 32/3 or the ordered pair 256/27 and -32/27 up to permutation. A pure N^3 result for the ordered pair needs separate Born projections.
- (f) Negative controls: certification 5 fired; producer 4/4.
- (g) Repository overlap audit: see below.
- (h) Resources: certification 2875.095 CPU-s; producer 4777.01 CPU-s; 0 remote runs; 0.00 CHF.

## Overlap audit

Full scan of every tracked file at the base revision `3567e02b` (6,223 files, 1,682 gzip members, 0 unreadable): 512 component values of the 8 graphs (orders eps^-8..eps^+1, 4 charts); **0 signed and 0 unsigned matches above 16 significant digits** (maximum common significant digits elsewhere 0), positive controls 4/4; 0 graph-ID overlap, 0 dashboard key collisions, 0 value-bearing duplicate keys; 6 metadata-only stable-id references under benchmarks/ (one gzip routing fixture) and 16 in the dashboard tables. The independent certification's own scan of 6,223 blobs (1,682 gzip) found 0 hits. Equal non-zero components between graphs of this package above 16 digits: 0.

## Public-text transformations

- the independent certification's required labels and clean-room method abbreviate the 't Hooft-Veltman scheme to two letters; written out as 't Hooft-Veltman (no other change)
- producer run-record disclosures that name workspace scripts, metering wrappers, process ids, CPU sets or internal step names are restated as plain descriptions of the same events (items 2-4, 10 and 11 of the producer list); the other items are verbatim
- producer chart and file locations, tool version tags and workspace aliases are omitted from the per-graph records (the complete producer records are pinned by digest in manifest.json)
- a routing fixture whose file name carries an internal tag -> its package directory (gzip routing fixture)

## Verification

`python3 verify.py` (Python 3 standard library, offline; writes nothing) checks the pins, schema, identity and counts, labels and disclosures, findings, verbatim value digests, value format, uncertainty consistency, zero floors and high poles, constants, the exact chart transport of every printed order, the repository guard, public-text hygiene and the summary. `python3 verify.py --inject all` runs every registered negative control and exits 0 only if each one is detected; `--inject MODE` runs one control and exits 1 when it is detected; an unknown mode exits 2. With mpmath importable, an extra cross-check recomputes the constants and 192 chart transports.

Repository guard: inside a checkout, `verify.py` reads only the value-bearing benchmark result tables (`results.json`, `release-table.json` and their gzip forms under `benchmarks/`). It fails on a graph record that carries numerical values under one of the 8 (stable_id, cell) keys, or on a value of this package printed to more than 16 significant digits in a table that cites neither this package nor the graph's stable id. Stable-id mentions in provenance records, READMEs, allow-lists, catalogues, fixtures and dashboard tables are counted for information only, and a built-in self-test confirms that such later citations keep the verifier green.

## Files

- `README.md` (this file), `results.json`, `identity.json`, `catalogue_entries.json`, `manifest.json`, `verify.py`, `verification_summary.json`, `MANIFEST.sha256`.
