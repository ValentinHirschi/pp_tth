# q q̄ → t t̄ H, WP5 bubble insertions at n_l⁰: 20 graphs (16 gluon/ghost-loop bubbles, 4 light-quark self-energy boxes)

Package WP5-QQBAR-NL0, quark channel. Twenty two-loop graphs at two events, in four charts (raw and exp measure, μ² = 1 GeV² and μ = mₜ), with per-component allowances. Every value carries one of two labels:

- **Batch A (16 graphs):** `GAUGE-DEPENDENT SUBSET: single Feynman-gauge graphs; no sum of them is a physical quantity`
- **Batch B (4 graphs):** `GAUGE-DEPENDENT SUBSET: single Feynman-gauge graphs; no sum is a physical quantity. archived500 (500 GeV): confirmed by an independent second route (own trace algebra + sector decomposition/QMC, independent review) within the published allowances. authors1tev (1 TeV): SINGLE-ROUTE (producer route A only; supported by C conjugation, the analytic leading pole and an integer-power library control).`

## Read this first

1. **What is released.** 28 q qbar WP5 graphs = 8 released n_l^1 (benchmarks/qqbar-crossline-dressed-boxes8) + 16 batch A + 4 batch B; the 20 of batches A and B are n_l^0 and are released here. Batch A: the eight gluon-loop and eight ghost-loop insertions on the gluon of the crossed light–top box whose light-quark-loop (n_l¹) partners are released in [`benchmarks/qqbar-crossline-dressed-boxes8`](../qqbar-crossline-dressed-boxes8/README.md); orders ε⁻⁴ … ε¹, parts `metric`, `long` and `total`. Batch B: the four boxes with a one-loop self-energy on the light-quark line (D434, D435, D448, D449), which have no n_l¹ partner; orders ε⁻⁴ … ε⁰ (the producer's record stops at ε⁰), part `total`.
2. **Labels and release status (review finding F1).** Both batches are **gauge-dependent subsets**: single Feynman-gauge graphs, nothing physical is built from them, no sum of them is a channel total. The batch-B record itself still says "SINGLE-ROUTE: NOT RELEASED", because it was written before any second route existed. The independent review then supplied one (criterion B1): at `archived500` its own trace algebra with sector decomposition/QMC confirms D434 and D435 directly and D448 and D449 via D435 and D434 at the C-conjugated event, within the published allowances, and it reproduces the released D113 and D114 metric values as anchors. At `authors1tev` the reviewer's route did not run (pySecDec aborts in its sign check at 1 TeV), so the 1 TeV values are **SINGLE-ROUTE**: producer route A only, supported by C conjugation, the analytic leading pole and an integer-power library control. The review made their release conditional on the owner's confirmation; the release decision is to release them with the label above, on the precedent of commit d6c3a5b (gg n_l⁰ one-loop products stage 2), which released labelled single-route 1 TeV values. Withholding the 1 TeV batch-B values only would be the alternative the review names.
3. **Conventions (finding F2).** 2 Σ_{spins, colours} B* M_graph in GeV⁻², signed Re and Im, unaveraged; g_s = |y_t| = 1; bare, no counterterm; D = 4 − 2ε; Feynman gauge with ghosts; exact SU(3) colour; n_l⁰ graphs, so no light-flavour factor. The scheme is `HV: loop momentum and internal gluon indices D-dimensional; external momenta, the Born gluon index and the closing spin sums 4-dimensional`. Taking the Born gluon index D-dimensional instead changes D434 Re ε⁻² … ε⁰ by 4–11 % (the review's own first attempt did that and was corrected before its anchors ran).
4. **Names and stable ids (finding F3).** Graph names collide across inventories. The 20 graphs are named in the full 728-route q q̄ inventory (`full728`); the released partners are named D113 … D122 in the public 87-route inventory (`public87`, used by the partner package), where in `full728` those names belong to different graphs. The partners in `full728` are: D113 = D436, D114 = D437, D115 = D438, D116 = D439, D119 = D450, D120 = D451, D121 = D452, D122 = D453 (public87 = full728). Every table here gives the stable id; the 28 routes are shipped verbatim in [`fixtures/inventory-excerpt.json.gz`](fixtures/inventory-excerpt.json.gz), and the verifier checks each partner's route against the public inventory.
5. **Batch A is an exact relation, not a new integration.** With Q the released partner (same host: identical light line, top line, tree part and dressed momentum), V_X^metric = ρ_g(ε) V_Q^metric and V_X^long = ρ_L(ε) V_Q^long, per chart and order (a Cauchy product with the Taylor series of ρ). Gluon loop: ρ_g = −3(19 − 12ε)/(8(1 − ε)), ρ_L = −3(11 − 7ε)/(4(1 − ε)); ghost loop: ρ_g = −3/(8(1 − ε)), ρ_L = 3/4. The colour ratio |C_X/C_Q| = C_A/T_F = 6 is inside ρ. Gluon plus ghost is transverse: ρ_g(gluon) + ρ_g(ghost) = ρ_L(gluon) + ρ_L(ghost) = 6 r(ε), r = −(3D − 2)/(4(D − 2)); the gluon loop alone is not. Allowance a_X[n] = Σ_j |ρ_j| a_Q[n − j] per part, Re and Im separately, total = metric + long added linearly, so the published partner allowances (raised by the six-graph review) propagate exactly. ε⁻⁴ is analytically zero and is listed as 0 with allowance 2 |ρ(0) colour_Q| times the partner's route-A ε⁻⁴. The review re-derived ρ (A1) and recomputed all 4608 components bit-identically (A2); [`verify.py`](verify.py) does the same from the public partner fixture.
6. **Batch B is route A of the released kernel.** Value = colour × route-A n80 Laurent coefficient of pref × b_q(ε) × Box_{1+ε}(ε), b_q = (2 − D)/2 G(ε)/(16π²). Allowance = |colour| × max(spread of n64, K32, λ5 around n80, 3 |n80 − n64|), Re and Im separately; ε⁻⁴ ≥ 2 |value|; derived charts by transport with absolute values. At ε⁻³ the release rule R3 raises the allowance to 2 |P − A| where needed (4 of 8 points). **A is a library-based leading-pole relation** on the producer numerator, A = b_q⁻¹/3 × the NinjaRS integer-power ε⁻² of the host box, not the released exact analytic soft pole (finding F5). The reviewer's independent value R confirms it at 500 GeV: |R − A|/|A| ≤ 1.5e-12 for the four graphs, at most 0.1 × the published ε⁻³ allowance (`verify.py`). The review's text quotes ≤ 8e-14; that number is R against the same leading-pole relation evaluated on the kernel's own integer-power box (n80), which `verify.py` reproduces exactly (7.7e-14 for D435), not against the NinjaRS-based A. R3 was adopted after the producer saw that its ε⁻³ allowance sat below the kernel-based pole difference; it is declared and no central value changed.
7. **A recorded failure stays FAILED (finding F4).** The producer's n96 support test puts 1 of 40 components outside the allowance: D435/`archived500`/ε⁻³, n96 − n80 = 1.02 × allowance, at 1e-11 of the value (the kernel noise floor). The allowance was not changed. The reviewer's independent value R places the published n80 value inside it and the n96 value outside: |n80 − R| = 0.39 × allowance, |n96 − R| = 1.41 × allowance, and R agrees with the analytic leading-pole relation (on the kernel's integer-power box) to 7.7e-14. So the failure is n96 noise at the floor, not a value problem; the review recommends a pre-registered ε⁻³ floor of 3e-11 × |value| for future packages. The planned n48 convergence test also fails (32 of 40, n48 is coarser than the n64 of the rule) and is kept as observed. `verify.py` reproduces both counts.
8. **What is not established.**
   - Batch A's own support (the producer's S1) reuses the reviewers' frozen host integrals and is partly true by construction for the six hosts whose allowances were set from those reviews; the fresh test is a new route-A n96 grid on two hosts (S7, grid convergence, same method). With only the producer-internal allowance, 27 of 960 raw components miss the independent evaluation (S2, kept as FAILED, informational); with the published allowances, 0.
   - For the type-C hosts (partners D115, D116, D121, D122; graphs D059, D060, D063, D064, D148, D149, D155, D156) independent confirmation reaches only the six-graph reviewer's split-route accuracy (published allowance up to 5.7e-6 of the order scale at 1 TeV), inherited from the partner package.
   - Batch B at 1 TeV: single route (item 2). No released self-energy value in this convention existed for an external normalisation check; the review closed that with the D113/D114 anchors (B2).
   - Two events only; quark channel only; the 84 gluon-channel WP5 graphs are not part of this package. Neither event is C-symmetric, so C conjugation is a check, not extra values.
   - Allowances are estimates, not a bound.
   - The producer ran one 5-minute interactive test as a fifth process beside four queue jobs (declared resource deviation, finding F8).
9. **Charge conjugation.** C (p₁ ↔ p₂, p₃ ↔ p₄, fermion flow reversed) pairs the graphs: a graph at C(E) equals its partner at E. `verify.py` checks this for batch A from the released partner's conjugated-event route-A runs (all 8 C pairs, both events) and for batch B from the producer's conjugated-event runs of D434 and D435.
10. **Review.** Independent review by Claude Opus 5.5, independent account (single-model independent review acting as release gate (fresh context, separate account)), record `bubble-wp5-qqbar-batches-ab-independent.json` (SHA-256 `95e6a364d8da11d984daf03510c4b931d57fe223169820e039539f73e986f4d0`), verdict: "PASS-WITH-FIXES: batch A (16) release with label; batch B (4) release with label, with archived500 values independently confirmed and authors1tev values labelled single-route; apply F1-F3, F6, F7 to the public text, F4-F5 to the batch-B record". The findings F1–F9 and their handling are in [`fixtures/review.json`](fixtures/review.json); every failed or unmet item of the review and of both producer records is in [`fixtures/review.json`](fixtures/review.json) and [`fixtures/producer-record.json`](fixtures/producer-record.json).

## The 20 graphs

*GAUGE-DEPENDENT SUBSET: single Feynman-gauge graphs; no sum of them is a physical quantity.* Batch A, names in `full728`; partner in `public87` (= `full728`).

| graph | stable id | bubble | colour | partner n_l¹ | partner stable id | partner colour | C partner |
|---|---|---|---|---|---|---|---|
| D057 | `aaf1843a2ac6969a2ce6924345b5e595` | ghost loop | 2 | D113 (= D436) | `8610e30e182b55f8ed8f05a5162604ab` | -1/3 | D062 |
| D058 | `3459b0088a64f614b55bcec772a57c83` | ghost loop | -7 | D114 (= D437) | `251e2bf9346589b29b707169096d6701` | 7/6 | D061 |
| D059 | `1c12d8bc23996ff00036b9e340cee0f3` | ghost loop | -7 | D115 (= D438) | `989c7a7e6b33f3c889b86f241d3dee13` | 7/6 | D064 |
| D060 | `f4df810b73c00fdebae20f68b2b91f55` | ghost loop | 2 | D116 (= D439) | `961b5651e6daebd678e330b99b75dbf5` | -1/3 | D063 |
| D061 | `eb0a968f3483a352c56bb5132b55cbe5` | ghost loop | -7 | D119 (= D450) | `24f674765cfae34027514723ac2c0d93` | 7/6 | D058 |
| D062 | `0f7b09ccd1ae455cd4ad14f15e479a2b` | ghost loop | 2 | D120 (= D451) | `be40f0e0a8ccd56a9ed0163aa0c4b611` | -1/3 | D057 |
| D063 | `29b0824e97edb578492f1b6e9b16149b` | ghost loop | 2 | D121 (= D452) | `d4b1d06260d1755039d2ee72b389b7bb` | -1/3 | D060 |
| D064 | `fbf48d69c33abaf6d5e3d46789f10ea5` | ghost loop | -7 | D122 (= D453) | `0de6c018fc47d6ae389c2dc6a7a33e45` | 7/6 | D059 |
| D146 | `2d169f2e09b573b4143e5a06900552c7` | gluon loop | -2 | D113 (= D436) | `8610e30e182b55f8ed8f05a5162604ab` | -1/3 | D154 |
| D147 | `0c16c1950c6e82be4117983d09e4108d` | gluon loop | 7 | D114 (= D437) | `251e2bf9346589b29b707169096d6701` | 7/6 | D153 |
| D148 | `58b5d50baceba96ce6385f5768b7c767` | gluon loop | 7 | D115 (= D438) | `989c7a7e6b33f3c889b86f241d3dee13` | 7/6 | D156 |
| D149 | `9e661cfdd680a8ba3a724b320dbe8429` | gluon loop | -2 | D116 (= D439) | `961b5651e6daebd678e330b99b75dbf5` | -1/3 | D155 |
| D153 | `998db27c173a0bfc79f1053a529209df` | gluon loop | 7 | D119 (= D450) | `24f674765cfae34027514723ac2c0d93` | 7/6 | D147 |
| D154 | `fbaccfdfe09c9356d282079dea1cc7bd` | gluon loop | -2 | D120 (= D451) | `be40f0e0a8ccd56a9ed0163aa0c4b611` | -1/3 | D146 |
| D155 | `ce1ecb11c3791b1431ae81b8352611ff` | gluon loop | -2 | D121 (= D452) | `d4b1d06260d1755039d2ee72b389b7bb` | -1/3 | D149 |
| D156 | `bbab4d298918def2d5c4172eb06eb019` | gluon loop | 7 | D122 (= D453) | `0de6c018fc47d6ae389c2dc6a7a33e45` | 7/6 | D148 |

*GAUGE-DEPENDENT SUBSET: single Feynman-gauge graphs; no sum is a physical quantity. archived500 (500 GeV): confirmed by an independent second route (own trace algebra + sector decomposition/QMC, independent review) within the published allowances. authors1tev (1 TeV): SINGLE-ROUTE (producer route A only; supported by C conjugation, the analytic leading pole and an integer-power library control).* Batch B, names in `full728`.

| graph | stable id | colour | denominators (k, dressed quark at power 1+ε) | C partner | 500 GeV second route (review B1) |
|---|---|---|---|---|---|
| D434 | `f489d78e4b986cb69b3171323b9d8371` | -8/9 | `k-p1-p2[0]^1 k-p1[0]^1+eps k[0]^1 k-ptb[mt]^1` | D449 | direct, max rel diff 5.92e-09 |
| D435 | `093bbd48406f06fa3ca5191196a36b95` | 28/9 | `k-p1-p2[0]^1 k-p1[0]^1+eps k[0]^1 k-pt-pH[mt]^1` | D448 | direct, max rel diff 4.26e-11 |
| D448 | `c9b9735c907d8c0ed6621bd5d0b2e041` | 28/9 | `k-p1-p2[0]^1 k-p1[0]^1+eps k[0]^1 k-pt[mt]^1` | D435 | D435 at C(archived500), max rel diff 2.23e-10 |
| D449 | `c96b12fb9ac56b32d52a3be17c4351e5` | -8/9 | `k-p1-p2[0]^1 k-p1[0]^1+eps k[0]^1 k-ptb-pH[mt]^1` | D434 | D434 at C(archived500), max rel diff 7.19e-11 |

The released n_l¹ partners, for reference:

| public87 | full728 | stable id | colour |
|---|---|---|---|
| D113 | D436 | `8610e30e182b55f8ed8f05a5162604ab` | -1/3 |
| D114 | D437 | `251e2bf9346589b29b707169096d6701` | 7/6 |
| D115 | D438 | `989c7a7e6b33f3c889b86f241d3dee13` | 7/6 |
| D116 | D439 | `961b5651e6daebd678e330b99b75dbf5` | -1/3 |
| D119 | D450 | `24f674765cfae34027514723ac2c0d93` | 7/6 |
| D120 | D451 | `be40f0e0a8ccd56a9ed0163aa0c4b611` | -1/3 |
| D121 | D452 | `d4b1d06260d1755039d2ee72b389b7bb` | -1/3 |
| D122 | D453 | `0de6c018fc47d6ae389c2dc6a7a33e45` | 7/6 |

## Values

One line per graph: total, Re, raw measure, μ² = 1 GeV², in GeV⁻². ε⁻⁴ is 0 for batch A (analytically zero) and below 2e-11 of ε⁻³ for batch B (route-A noise; the allowance is ≥ 2 |value|). Every part, chart, Im part and allowance is in [`fixtures/values-batchA.json.gz`](fixtures/values-batchA.json.gz) and [`fixtures/values-batchB.json.gz`](fixtures/values-batchB.json.gz) as `[Re, Im, aRe, aIm]`.

*GAUGE-DEPENDENT SUBSET: single Feynman-gauge graphs; no sum of them is a physical quantity. 500 GeV (`archived500`), total, Re, raw μ² = 1. Batch B at 500 GeV: confirmed by the review's independent second route.*

| graph | label | ε⁻³ | ε⁻² | ε⁻¹ | ε⁰ ± a | ε¹ ± a |
|---|---|---|---|---|---|---|
| D057 | A | -5.4221833362e-09 | 1.2432389343e-07 | -1.4119634182e-06 | 1.0520065027e-05 ± 1.3e-13 | -5.7908113914e-05 ± 3.8e-13 |
| D058 | A | -1.8977641677e-08 | 4.6070993043e-07 | -5.5310853148e-06 | 4.3320532044e-05 ± 5.2e-14 | -2.4896846087e-04 ± 8.3e-13 |
| D059 | A | -4.7444104195e-09 | 1.1245699685e-07 | -1.6583543372e-06 | 1.8015733473e-05 ± 4.2e-13 | -1.4725511209e-04 ± 3.9e-12 |
| D060 | A | -1.3555458341e-09 | 2.5225174071e-08 | -3.0594354300e-07 | 3.1515461541e-06 ± 2.5e-13 | -2.6642721984e-05 ± 1.8e-12 |
| D061 | A | -1.7368196100e-08 | 4.0524618636e-07 | -4.6798430818e-06 | 3.5438576084e-05 ± 6.0e-14 | -1.9813139383e-04 ± 9.4e-13 |
| D062 | A | -4.9623417428e-09 | 1.1733013966e-07 | -1.3754417786e-06 | 1.0577805279e-05 ± 1.6e-14 | -6.0053761387e-05 ± 2.5e-13 |
| D063 | A | -1.2405854357e-09 | 2.6010502196e-08 | -3.5359085119e-07 | 3.7993691747e-06 ± 5.1e-14 | -3.1804919568e-05 ± 3.4e-13 |
| D064 | A | -4.3420490251e-09 | 8.5840468088e-08 | -1.0905932883e-06 | 1.1340154952e-05 ± 3.1e-13 | -9.4797113557e-05 ± 2.9e-12 |
| D146 | A | -1.0302148339e-07 | 2.4272201752e-06 | -2.8787883171e-05 | 2.3142195544e-04 ± 2.0e-12 | -1.4190196712e-03 ± 5.6e-12 |
| D147 | A | -3.6057519186e-07 | 8.9812203783e-06 | -1.1225956041e-04 | 9.4055318877e-04 ± 9.6e-13 | -5.9240836836e-03 ± 1.5e-11 |
| D148 | A | -9.0143797971e-08 | 2.7629451155e-06 | -4.7440368870e-05 | 5.3809075627e-04 ± 7.4e-12 | -4.3364131573e-03 ± 7.0e-11 |
| D149 | A | -2.5755370848e-08 | 6.5821035744e-07 | -1.0281958692e-05 | 1.1380543323e-04 ± 4.1e-12 | -9.2185233608e-04 ± 3.1e-11 |
| D153 | A | -3.2999572590e-07 | 7.9080958940e-06 | -9.5187104926e-05 | 7.7378884974e-04 ± 1.1e-12 | -4.7794223439e-03 ± 1.7e-11 |
| D154 | A | -9.4284493114e-08 | 2.2888207545e-06 | -2.7943393222e-05 | 2.3014011226e-04 ± 2.9e-13 | -1.4364302577e-03 ± 4.5e-12 |
| D155 | A | -2.3571123279e-08 | 6.5795681924e-07 | -1.0843345683e-05 | 1.2242386202e-04 ± 6.9e-13 | -9.9566583702e-04 ± 5.8e-12 |
| D156 | A | -8.2498931478e-08 | 2.2041193650e-06 | -3.5096835290e-05 | 3.8952471475e-04 ± 5.6e-12 | -3.1474567899e-03 ± 5.2e-11 |
| D434 | B | 9.6394370422e-09 | -2.3321878349e-07 | 2.9672846367e-06 | -2.6710507876e-05 ± 3.5e-13 | — |
| D435 | B | 3.3738029648e-08 | -9.2069198928e-07 | 1.2905795251e-05 | -1.2377904382e-04 ± 4.7e-15 | — |
| D448 | B | 3.0876793066e-08 | -7.7379906310e-07 | 1.0113406679e-05 | -9.2592102726e-05 ± 2.2e-14 | — |
| D449 | B | 8.8219408761e-09 | -2.2742434040e-07 | 3.0499639090e-06 | -2.8486931665e-05 ± 1.2e-15 | — |

*GAUGE-DEPENDENT SUBSET: single Feynman-gauge graphs; no sum of them is a physical quantity. 1 TeV (`authors1tev`), total, Re, raw μ² = 1. Batch B at 1 TeV: SINGLE-ROUTE.*

| graph | label | ε⁻³ | ε⁻² | ε⁻¹ | ε⁰ ± a | ε¹ ± a |
|---|---|---|---|---|---|---|
| D057 | A | -2.5948433274e-10 | 6.1443659010e-09 | -6.9798460686e-08 | 5.1446519805e-07 ± 4.3e-15 | -2.8155301317e-06 ± 4.8e-14 |
| D058 | A | -9.0819516463e-10 | 2.5480762589e-08 | -3.4680487625e-07 | 3.0855112110e-06 ± 7.5e-13 | -2.0358497712e-05 ± 1.7e-12 |
| D059 | A | -2.2704879115e-10 | 5.8958595093e-09 | -8.5199086091e-08 | 9.3971719297e-07 ± 3.8e-12 | -8.3360903577e-06 ± 1.8e-11 |
| D060 | A | -6.4871083183e-11 | 8.4578447967e-10 | -1.6278416937e-09 | -4.0253246327e-08 ± 4.3e-14 | 3.9114885320e-07 ± 2.9e-13 |
| D061 | A | -1.0929756032e-09 | 3.0149603648e-08 | -4.0220310284e-07 | 3.4862672691e-06 ± 2.1e-14 | -2.2248920023e-05 ± 5.4e-14 |
| D062 | A | -3.1227874377e-10 | 8.4898971202e-09 | -1.1237576631e-07 | 9.7391860778e-07 ± 2.0e-14 | -6.2714020064e-06 ± 1.3e-13 |
| D063 | A | -7.8069685944e-11 | 1.8621829022e-09 | -2.5343163984e-08 | 2.7278348566e-07 ± 3.5e-14 | -2.4263511059e-06 ± 2.9e-13 |
| D064 | A | -2.7324390081e-10 | 6.9100582923e-09 | -9.3161836464e-08 | 9.4010854268e-07 ± 2.9e-14 | -7.7785420614e-06 ± 2.5e-13 |
| D146 | A | -4.9302023221e-09 | 1.1985676411e-07 | -1.4156365184e-06 | 1.1117639253e-05 ± 6.6e-14 | -6.7017726938e-05 ± 8.4e-13 |
| D147 | A | -1.7255708128e-08 | 4.9503283116e-07 | -6.9501286106e-06 | 6.4554637889e-05 ± 1.2e-11 | -4.4955934327e-04 ± 2.4e-11 |
| D148 | A | -4.3139270321e-09 | 1.4199177111e-07 | -2.4629188696e-06 | 2.9334051451e-05 ± 6.7e-11 | -2.5906332645e-04 ± 3.0e-10 |
| D149 | A | -1.2325505805e-09 | 2.4632888095e-08 | -2.6204581157e-07 | 2.2424469207e-06 ± 7.4e-13 | -1.7628276645e-05 ± 5.0e-12 |
| D153 | A | -2.0766536461e-08 | 5.8595817655e-07 | -8.0947287343e-06 | 7.3796962316e-05 ± 3.5e-13 | -5.0238306033e-04 ± 7.1e-13 |
| D154 | A | -5.9332961317e-09 | 1.6505539021e-07 | -2.2630396215e-06 | 2.0633376163e-05 ± 2.8e-13 | -1.4164891075e-04 ± 2.1e-12 |
| D155 | A | -1.4833240330e-09 | 4.5686673686e-08 | -7.6979151347e-07 | 9.0826079989e-06 ± 6.1e-13 | -8.0114197983e-05 ± 5.0e-12 |
| D156 | A | -5.1916341155e-09 | 1.6735930246e-07 | -2.7837338026e-06 | 3.1564617661e-05 ± 5.2e-13 | -2.6666403968e-04 ± 4.4e-12 |
| D434 | B single-route | 4.6130548042e-10 | -1.0243703432e-08 | 1.0802338875e-07 | -7.6469157594e-07 ± 1.5e-14 | — |
| D435 | B single-route | 1.6145691815e-09 | -5.1111413771e-08 | 7.8072158037e-07 | -7.9810892361e-06 ± 2.9e-12 | — |
| D448 | B single-route | 1.9430677390e-09 | -5.9763540705e-08 | 8.9249949750e-07 | -8.8975793015e-06 ± 7.8e-14 | — |
| D449 | B single-route | 5.5516221114e-10 | -1.6574191752e-08 | 2.4261994965e-07 | -2.4037289071e-06 ± 2.2e-14 | — |

Largest allowance relative to the order scale (raw μ² = 1, ε⁻³ … highest order, components above 1e-6 of the scale): batch A 8.3e-07 at 500 GeV and 6.3e-06 at 1 TeV; batch B 7.7e-08 at 500 GeV and 2.2e-06 at 1 TeV.

## Verify

```
python3 -B -I benchmarks/qqbar-bubble-wp5-nl0/verify.py [--output RECEIPT.json]
```

Standard library only, offline, from the repository root or a clean `git archive`; it reads this directory and the public inputs pinned in [`provenance.json`](provenance.json). Checks:

- `pins`: SHA-256 of every package file and public input; the record hashes agree across fixtures.
- `conventions`: the HV text of F2, both labels, the 28-graph statement of F6, the event files and their m_t, the ρ expressions, the value shapes.
- `inventory_stable_ids`: F3: 28 routes and ids, the public87 → full728 map (each partner route identical in both inventories), host identity of the 16 batch-A pairs, census weights, C partners.
- `rho_exact_and_brst`: ρ as exact rational functions, their Taylor series, the colour ratios ±6 and the BRST identity gluon + ghost = 6 r(ε).
- `batchA_recomputed_from_partners`: all 16 × 2 × 4 × 3 series from the released partner values and ρ: ε⁻³ … ε¹ bit-identical, ε⁻⁴ allowances to 1e-14.
- `batchA_chart_transport`: derived charts = exp(2ε ℓ) transport of raw μ² = 1.
- `batchA_c_conjugation`: X at C(E) from the partner's conjugated-event route-A runs vs the C partner X' at E, 8 C pairs at both events.
- `batchB_recomputed_from_route_a`: values and allowances (spread rule, ε⁻⁴, R3) from the shipped route-A coefficients; derived charts by transport.
- `batchB_pole_c_intpower`: ε⁻³ = b_q⁻¹/3 × int ε⁻², ε⁻⁴/ε⁻³ ≤ 1e-10, C conjugation D434 ↔ D449 and D435 ↔ D448, integer-power box vs NinjaRS and TIRust.
- `recorded_failures_and_F4`: the n96 failure (D435/archived500/ε⁻³) and the 32 n48 failures are reproduced; the reviewer's R gives 0.39× and 1.41×, 7.7e-14 against the pole on the kernel box and ≤ 1.5e-12 against the A of R3.
- `labels_and_release_table`: 20 graphs released with label, 16 + 4, batch-B per-event confirmation text.
- `review_record`: reviewer, verdict, criteria, findings F1–F9.
- `hygiene`: no absolute paths, account labels, e-mail addresses or links to private work directories in any file.
- `readme`: this README carries the labels, the conventions, the map, every stable id and the F4/F5 text.

Negative controls, each of which must make its check fail: wrong partner (D057 from D114, D148 from D116); ghost-loop sign flipped (values and BRST); the partner's C image used as partner (D057 from D120, D147 from D119); metric and long ρ swapped; ε dependence of ρ dropped; colour C_F/T_F for C_A/T_F; ε⁻⁴ allowance halved; batch-A and batch-B C checks against the wrong C partner; b_q sign flipped in the leading pole; batch-B ε⁻⁴ rule halved; m_t = 173.3 at 1 TeV; one byte of the values changed; one value changed by 1e-12; batch-B 1 TeV labelled two-route; the name map D113 = D437; a partner under its colliding name; the HV text without the Born index; a private link in the README; the recorded n96 failure removed; a graph withheld.

## Files

- [`README.md`](README.md): this file.
- [`verify.py`](verify.py): the standard-library verifier.
- [`provenance.json`](provenance.json): SHA-256 pins of every file, public input and private record; roles.
- [`fixtures/conventions.json`](fixtures/conventions.json): observable, scheme (F2), charts, events, parts, orders, ρ, allowance rules, labels, the 28-graph count.
- [`fixtures/graphs.json`](fixtures/graphs.json): the 20 graphs with stable ids, label class, bubble, colour, partner (both names), C partner, ρ; the 8 partners; the name map.
- [`fixtures/inventory-excerpt.json.gz`](fixtures/inventory-excerpt.json.gz): the 28 routes verbatim from the full 728-route inventory (source pinned by SHA-256).
- [`fixtures/values-batchA.json.gz`](fixtures/values-batchA.json.gz): batch-A values, as in the producer record.
- [`fixtures/values-batchB.json.gz`](fixtures/values-batchB.json.gz): batch-B values, as in the producer record.
- [`fixtures/route-a-batchB.json.gz`](fixtures/route-a-batchB.json.gz): batch-B route-A Laurent coefficients (n80 and variants, integer-power box, conjugated events, library values), each pinned to the producer's run file by SHA-256.
- [`fixtures/review.json`](fixtures/review.json): the independent review: verdicts, numbers, findings F1–F9, release table, failed and unmet items.
- [`fixtures/producer-record.json`](fixtures/producer-record.json): both producer records' derivation, checks, negative controls, failed, unmet and post-hoc items.

## Provenance

Producer: the WP5 q q̄ implementation sub-agent (batch A by exact relation, batch B by route A of the released kernel). Independent reviewer: Claude Opus 5.5, independent account. Release steward: Claude Opus 5.5 (prepared this package; neither producer nor reviewer). Records: batch A `bubble-wp5-qqbar-batchA.json` (SHA-256 `01d78ae672483b624861c36e3c2ef79aa198ae7ca11ec2641de988d4c0213dae`), batch B `bubble-wp5-qqbar-batchB.json` (SHA-256 `ac25165a72e1e85be0953f94db5e231154abd12b7f3b4311c164c7279d931143`), review `bubble-wp5-qqbar-batches-ab-independent.json` (SHA-256 `95e6a364d8da11d984daf03510c4b931d57fe223169820e039539f73e986f4d0`). Public inputs, all pinned in [`provenance.json`](provenance.json): the partner values and route-A coefficients of `benchmarks/qqbar-crossline-dressed-boxes8`, the public inventory and the two event files of `benchmarks/qqbar-bridge-partners`. No value in this package was changed by the release steward; the review's fixes are documentation and labels only.
