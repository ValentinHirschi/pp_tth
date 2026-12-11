# q q̄ n_l⁰ WP6: bubble insertions on the pentagon hosts D107–D110 (10 graphs)

Ten n_l⁰ graphs of q q̄ → t t̄ H at two loops (cell `qqbar-two_loop_born-0`, Born × two-loop), all on the one-loop pentagon
hosts D107–D110:

- **D053–D056** (ghost loop) and **D139–D142** (gluon loop): exact-relation transfers from the released n_l¹
  penta-bubbles D107–D110 (`benchmarks/qqbar-nl1-penta-bubbles`). **Release with label.**
- **D420** and **D421** (light-quark self-energy on the light line of D107 and D108): a direct evaluation.
  **Release with precision label**: coarse values, per-order relative allowance ≤ 5.0e-4 (D420) and ≤ 4.6e-4 (D421).

> **GAUGE-DEPENDENT SUBSET: single Feynman-gauge graphs; no sum of them is a physical quantity.** The archived 500 GeV
> event only, raw measure, μ² = 1 GeV², graph orders ε⁻³…ε⁰. Each allowance is an estimate, not a bound.

Released after the independent reviews by Claude Opus 5.5, fresh context, independent account (one review for the eight
transfers, one for D420/D421; PASS-WITH-FINDINGS in both).

```
python3 -B -I verify.py        # standard library only; exit code 0 = every check passes and every negative control fails as required
```

## What is released

The producers' values, **unchanged**, with their allowances ([fixtures/release-values.json](fixtures/release-values.json)).
The reviewers' values are the independent route's values. They are cited below with their stated uncertainties but are
not substituted for the released ones, even where they are more precise (D420/D421: about 2e-7 relative).

- Observable: 2 Σ B^* M_graph per graph, as in the cross-line release. Raw measure, μ² = 1 GeV², g_s = |y_t| = 1, bare,
  HV, Feynman gauge, units GeV⁻². Format per order: [Re, Im, aRe, aIm].
- Transfers: `metric_with_colour`, `longW_with_colour` (Ward-reduced longitudinal part) and `total_with_colour`
  (= metric + longW, allowances added linearly). Colour is included, as the producer released it.
- D420/D421: `total` (colour stripped; metric only, since a massless quark self-energy has no longitudinal part) and
  `total_with_colour` = colour × total (allowance |colour| × allowance).

**Transfer relation.** The relation is V_X^P[n] = C_Q Σ_j ρ_P[j] V_Q^P[n−j] for P = metric, longW. Q is the released n_l¹
partner on the same host and C_Q its released colour. ρ is the exact WP5 bubble ratio, with C_A/T_F = 6 inside ρ:

| bubble | ρ_g | ρ_L |
|---|---|---|
| gluon loop | −3(19−12ε)/(8(1−ε)) | −3(11−7ε)/(4(1−ε)) |
| ghost loop | −3/(8(1−ε)) | 3/4 |

The allowance is a_X^P[n] = |C_Q| Σ_j |ρ_P[j]| a_Q^P[n−j], so the released host allowance propagates exactly by the
linear map. The verifier recomputes all eight transfers bit for bit from a byte-exact copy of the released D107–D110
values ([producer/runs/v5/release-values-c4f8872.json](producer/runs/v5/release-values-c4f8872.json), identical to
`benchmarks/qqbar-nl1-penta-bubbles/fixtures/release-values.json`).

**Analytically zero entries.** The longitudinal ε⁻³ entries of the transfers (Re and Im, all eight) are analytically zero.
The shipped value (|value| ≈ 1e-23 to 6e-22) is the propagated host noise of a zero, with allowance 2|value|, inherited
from the host release. The reviewer's direct value there is exactly 0.

## Release table

([fixtures/release-table.json](fixtures/release-table.json); counts: release 0, release with label 10, withhold 0)

| graph | stable id | kind | bubble | host | colour | label | reviewer |
|---|---|---|---|---|---|---|---|
| D053 | `9bffbbda8d802ee41aecd343ad72d567` | relation transfer | ghost loop | D107 | 7 | release with label | release-with-label (direct run d3/D053) |
| D054 | `aff01bb529b2333ea225eac7e63eb05d` | relation transfer | ghost loop | D108 | −2 | release with label | release-with-label (direct run d1/D054) |
| D055 | `1a7b95d36dc8726a1a4403ebf9d0efcd` | relation transfer | ghost loop | D109 | −2 | release with label | release-with-label (direct run d2/D055) |
| D056 | `2800a2ee8def4de81c30ec65e5d1f227` | relation transfer | ghost loop | D110 | 7 | release with label | release-with-label (direct run d1/D056) |
| D139 | `8f56bb4409a0005e53f05a0697b3e371` | relation transfer | gluon loop | D107 | 7 | release with label | release-with-label (direct run d1/D139) |
| D140 | `ce1abf92fd30204872570269fca5ba9f` | relation transfer | gluon loop | D108 | −2 | release with label | release-with-label (direct run d2/D140) |
| D141 | `20e83e90f650e2f6f95838a9016da091` | relation transfer | gluon loop | D109 | −2 | release with label | release-with-label (direct run d1/D141) |
| D142 | `50c4d3f87ef7dd842161615acf117b1b` | relation transfer | gluon loop | D110 | 7 | release with label | release-with-label (direct run d2/D142) |
| D420 | `53fa2f91e5933460c4cbdaa350365763` | direct evaluation | light-quark self-energy | D107 | 28/9 | precision label (≤ 5.0e-04) | pass-with-precision-label |
| D421 | `0321c212a8479fc42aab5a11fe605b67` | direct evaluation | light-quark self-energy | D108 | −8/9 | precision label (≤ 4.6e-04) | pass-with-precision-label |

Labels as released (per graph in the table, with the reviewers' label text verbatim after redaction):

- **D053–D056, D139–D142 (release with label):** GAUGE-DEPENDENT SUBSET; archived 500 GeV only; exact-relation transfer
  from the released n_l¹ host, not an independent evaluation by the producer. The allowance is the host allowance
  propagated exactly by the linear map (an estimate, not a bound; it inherits host-release finding F3). The longitudinal
  ε⁻³ entries are analytically zero, carrying allowance 2|value|. Independently confirmed by a direct evaluation from the
  graph's own route.
- **D420, D421 (precision label):** GAUGE-DEPENDENT SUBSET; archived 500 GeV only. PRECISION LABEL: coarse values, with
  per-order relative allowance ≤ 5.0e-4 (D420) and ≤ 4.6e-4 (D421), measured 4.99e-4 and 4.57e-4. The allowance is an
  estimate, not a bound. Independently confirmed by a partly independent second route that is about 1e3 times more precise.

## Colour

Colour is included in every `*_with_colour` component:

- Transfers: C_X = 6 C_Q. That is 7 (D053, D056, D139, D142; hosts D107/D110, C_Q = 7/6) and −2 (D054, D055, D140, D141;
  hosts D108/D109, C_Q = −1/3).
- **D420: 28/9 and D421: −8/9**, = C_F × C_Q / T_F of the one-loop host (4/3 × (7/6)/(1/2) and 4/3 × (−1/3)/(1/2)).

**Census offset.** The census lists exactly half of these two colours: **14/9** (D420) and **−4/9** (D421). This is a fixed
convention offset of the census colour label, the same as for D107 (census 7/12, released 7/6) and D053 (census 7/2,
explicit 7). No value uses the census label. The verifier checks colour × total for D420/D421 (values and |colour| ×
allowances, to 1e-15 relative) and that the census colour is exactly half.

## Independent reviews and findings

Both reviews are by Claude Opus 5.5, fresh context, independent account (the reviewer of the D107–D110 host release).
Their records ship as redacted extracts in [fixtures/records/](fixtures/records/).

### The eight transfers (review: PASS-WITH-FINDINGS, all eight release-with-label)

- **Direct evaluation.** Each transfer graph was evaluated directly from its own route data: the reviewer's penta-bubble
  route on the graph's own edges, the reviewer's own derived kernel and an explicit SU(3) colour. The producer's code was
  neither imported nor run.
  - Every part, order and Re/Im agrees: |direct − released| ≤ a + 3σ.
  - Over all non-zero entries of all eight graphs, max |direct − released|/a = **0.49** (0.4855).
  - Limit: both routes integrate the bubble analytically (kernel × outer integral). A fully unintegrated two-loop
    evaluation was not done.
- **Disclosed biased run (D053).** The reviewer's first D053 run, at N = 3 × 10⁵ (300007 points, seed 9069), was in
  TENSION by the pre-registered rule: metric and total ε⁰ Re at 1.06 × the bound.
  - It was biased by that run's Cheng–Wu weight choice (κ from a 16-candidate pilot), not by noise. All 16 random shifts
    cluster about the wrong value, and the run sits ~60 of its own σ from three other evaluations of the same outer
    integral.
  - The disclosed rerun at N = 10⁶ (1000003 points, seed 31337, fresh 40-candidate κ pilot) agrees, with |d|/a = 0.00 on
    the total at every order.
  - The follow-up was written post hoc and disclosed: review-transfers/PREREGISTER-followup.txt (byte-exact). The biased
    run is kept as evidence and not used. The verifier reproduces both verdicts from the byte-exact compare files.
- **Host identity, kernel, colour, recomputation.** All PASS.
  - ρ was re-derived from the Feynman rules and equals the public expressions.
  - C_X = 6 C_Q from explicit SU(3).
  - The transfer recomputation agrees to 6.5e-16.
- **The producer's amended check A2.** A2 failed as first coded: the census lists the host cycle of D139–D142 reversed
  and rotated. The amendment (compare up to rotation and reversal) was written after seeing that result. The review
  judged it legitimate and established host identity independently.
- **Inherited caveats.** The allowances are conservative relative to the host allowances (triangle inequality) and
  inherit host-release F3.

### D420 and D421 (review: PASS-WITH-FINDINGS, both pass-with-precision-label)

- **Agreement.** Every order ε⁻³…ε⁰, Re and Im, agrees: |reviewer − released| ≤ a + 3σ.
  - Max |d|/a = **0.241** (D420) and **0.156** (D421): the allowances are honest but coarse.
  - The reviewer's ε⁻⁴ is exactly 0.
  - The reviewer's ε⁻³ equals the analytic pole to 1.5e-10 (D420) and 1.7e-10 (D421).
- **The reviewer's pre-registered calibration failed.** The ν = 1 D107 evaluation against the producer's C1 NinjaRS
  reference failed, in a never-validated, unused all-integer-power path of the reviewer's own library.
  - Diagnosis: |R| = 3.0000 × 16π² × |analytic D420 ε⁻³| (the verifier finds 3.0000000008), a uniform rational factor;
    the reviewer's ν = 1 value gives 1.925, which is not rational.
  - No production value of the reviewer uses that path: all carry one 1+ε power.
  - The replacement check is **post hoc**: the production-mode ε⁻³ against the analytic pole, |d| ≤ 3σ + 1e-8 relative.
    It passes for both graphs.
  - It is stated in the reviewer's follow-up note, pinned as sha256 `1bbaa52fb9f4b1d3210b58edfa7dcc2f69d5e0358e185ca40fbe8da661a7346c`
    (1bbaa52f…). It ships redacted as
    [review-D420-D421/PREREGISTER-followup.redacted.txt](review-D420-D421/PREREGISTER-followup.redacted.txt).
- **The route is only partly independent.** It uses the same analytic factorisation as the producer, the kernel ×
  one-loop host with the light propagator at power 1+ε (shared kernel × one-loop factorisation).
  - The reviewer re-derived the kernel b_q(ε) and it equals the producer's.
  - Everything else is independent: numerator, Feynman-parameter formula, sector decomposition, contour, QMC lattice and
    seeds (two runs per graph).
  - A dispersive or unintegrated two-loop route was not attempted.
- **Reviewer-side driver.** The reviewer's value-producing step is a driver of about 40 lines (src/run4.py, kept privately)
  that drives an existing library: the reviewer's own penta-bubble review library. The driver moves the 1+ε power to the
  light-quark propagator and swaps the kernel series. It adds no numerator or integration code.
  - The review brief allows Python that drives an existing library.
  - This is therefore reviewer-side and within the rules. It is noted here anyway.

## The producer's unmet items and disclosures (carried unchanged)

Transfers (record `wp6-qqbar-nl0-transfers-8`):

- **A2 as first coded failed.** It passes as amended (AMENDMENT-v5-1.md); the amendment was written after seeing the A2
  result.
- **No independent evaluation of these 8 graphs by the producer.** The values are an exact-relation transfer from the
  released D107–D110.
  - The relation is supported by the WP5 batch-A review (ρ re-derived independently) and by A3, which tests it on
    massless hosts.
  - A3 does not test the pentagon hosts. The independent review above covers them.
- **The allowances are inherited estimates, not bounds.** The largest total allowance relative to the order scale is
  5.3e-4 (D054).
- **One event:** archived 500 GeV only.
- **Inherited from the host release:** GAUGE-DEPENDENT SUBSET; the TIRust control is unmet for the hosts (library
  limitation; NinjaRS passes); the host producer's controls are not independent of its route (F2).

D420/D421 (record `wp6-qqbar-nl0-D420-D421`):

- **T0 unmet** (≤ 1 CPU-h per graph-part at ≤ 1e-6 relative): a cost goal, not a release gate.
  - Coarse settings were used (epsrel 1e-4), giving an allowance of up to 5.0e-4 relative per order.
- **The allowance is an estimate, not a bound:** 3σ_QMC + |V(defmax 1) − V(defmax 0.5)| per order, Re and Im
  (pre-registered). The kernel route (C5) agrees within it.
- **C1 is not a new reference.** At ν = 1, D420 and D421 are the same one-loop diagrams as the released D107 and D108. C1
  re-tests the export and package topology against the NinjaRS values used there.
- **C4 is a code path check only.** Each graph is C self-conjugate, so C4 (the same route at E and E^C) tests the C
  mapping of builder, export and package, not the value.
- **Pilot history.** The first pySecDec runs had a numerator export bug, which C2/C5 caught and which was fixed. Every
  value here is from the corrected exports.
- **One event:** archived 500 GeV (and its C image, for C4).

## Values

The released `total_with_colour` is [Re, Im, aRe, aIm] in GeV⁻² (raw, μ² = 1 GeV², archived 500 GeV). The independent
route's values (colour applied) are listed as value ± σ.
- Transfers: the reviewer's accepted direct run.
- D420/D421: the reviewer's values.

The full components are in [fixtures/release-values.json](fixtures/release-values.json).

| graph | order | Re | Im | aRe | aIm | independent route Re ± σ | independent route Im ± σ |
|---|---|---|---|---|---|---|---|
| D053 | ε⁻³ | −2.3319686186e−08 | −1.3816845353e−14 | 4.31e−12 | 5.34e−12 | −2.3319690702e−08 ± 2.69e−18 | 3.7323223207e−18 ± 1.66e−18 |
| D053 | ε⁻² | 5.1274629595e−07 | −1.9918991867e−07 | 7.03e−11 | 7.06e−11 | 5.1274619775e−07 ± 3.85e−15 | −1.9918989459e−07 ± 3.98e−15 |
| D053 | ε⁻¹ | −5.0775169785e−06 | 4.1292604768e−06 | 3.03e−10 | 3.54e−10 | −5.0775175095e−06 ± 1.19e−13 | 4.1292606357e−06 ± 1.22e−13 |
| D053 | ε⁰ | 3.0104892607e−05 | −4.1896133594e−05 | 1.59e−09 | 8.01e−10 | 3.0104889583e−05 ± 1.70e−12 | −4.1896130566e−05 ± 1.85e−12 |
| D054 | ε⁻³ | −6.6625569666e−09 | −5.1091464457e−14 | 3.05e−12 | 1.07e−11 | −6.6627687720e−09 ± 1.40e−19 | 3.5249711925e−19 ± 1.50e−19 |
| D054 | ε⁻² | 1.4917976119e−07 | −5.4004080312e−08 | 1.20e−10 | 1.08e−10 | 1.4917805647e−07 ± 1.78e−17 | −5.3995523858e−08 ± 2.09e−17 |
| D054 | ε⁻¹ | −1.5299400734e−06 | 1.1214594919e−06 | 1.06e−09 | 7.20e−10 | −1.5299793785e−06 ± 3.85e−15 | 1.1214028303e−06 ± 3.83e−15 |
| D054 | ε⁰ | 9.6644321864e−06 | −1.1527256280e−05 | 6.12e−09 | 4.38e−09 | 9.6642553415e−06 ± 2.36e−13 | −1.1527094422e−05 ± 2.56e−13 |
| D055 | ε⁻³ | −6.3178998517e−09 | −7.4265933938e−14 | 3.27e−12 | 8.32e−12 | −6.3178875766e−09 ± 7.68e−19 | 1.0001953632e−18 ± 6.71e−19 |
| D055 | ε⁻² | 1.3848674136e−07 | −5.2981267996e−08 | 1.81e−10 | 7.45e−11 | 1.3848664914e−07 ± 3.65e−14 | −5.2979970287e−08 ± 3.80e−14 |
| D055 | ε⁻¹ | −1.3778148927e−06 | 1.0818050437e−06 | 9.83e−10 | 7.76e−10 | −1.3778025143e−06 ± 3.58e−11 | 1.0818282943e−06 ± 3.68e−11 |
| D055 | ε⁰ | 8.3583796540e−06 | −1.0858392807e−05 | 3.87e−09 | 3.29e−09 | 8.3580449019e−06 ± 4.20e−10 | −1.0858466060e−05 ± 5.44e−10 |
| D056 | ε⁻³ | −2.2112615376e−08 | −4.4460244104e−14 | 7.12e−12 | 1.47e−11 | −2.2112606519e−08 ± 1.26e−19 | 4.2911196895e−20 ± 1.29e−19 |
| D056 | ε⁻² | 4.9485443584e−07 | −1.8388395151e−07 | 1.89e−10 | 1.17e−10 | 4.9485400303e−07 ± 1.74e−16 | −1.8388413760e−07 ± 2.73e−16 |
| D056 | ε⁻¹ | −5.0497960573e−06 | 3.8250445206e−06 | 1.19e−09 | 9.03e−10 | −5.0497923737e−06 ± 9.93e−13 | 3.8250440457e−06 ± 7.64e−13 |
| D056 | ε⁰ | 3.1579635149e−05 | −3.9328255553e−05 | 4.02e−09 | 6.66e−09 | 3.1579614758e−05 ± 7.78e−12 | −3.9328243800e−05 ± 5.54e−12 |
| D139 | ε⁻³ | −4.4307403754e−07 | −2.6252005997e−13 | 8.19e−11 | 1.01e−10 | −4.4307412334e−07 ± 2.58e−17 | −1.0775853059e−17 ± 1.32e−17 |
| D139 | ε⁻² | 1.0543061740e−05 | −3.7846082886e−06 | 1.28e−09 | 1.28e−09 | 1.0543059931e−05 ± 1.34e−14 | −3.7846078633e−06 ± 5.09e−15 |
| D139 | ε⁻¹ | −1.1456412314e−04 | 8.5460124041e−05 | 4.91e−09 | 5.87e−09 | −1.1456413310e−04 ± 2.98e−12 | 8.5460124169e−05 ± 2.58e−12 |
| D139 | ε⁰ | 7.4960002688e−04 | −9.4684674950e−04 | 2.65e−08 | 1.10e−08 | 7.4960001003e−04 ± 4.62e−11 | −9.4684670335e−04 ± 4.00e−11 |
| D140 | ε⁻³ | −1.2658858237e−07 | −9.7073782418e−13 | 5.80e−11 | 2.04e−10 | −1.2659260668e−07 ± 8.08e−18 | −2.3735585512e−18 ± 1.31e−17 |
| D140 | ε⁻² | 3.0632363985e−06 | −1.0260769127e−06 | 2.25e−09 | 1.93e−09 | 3.0632065468e−06 ± 4.57e−15 | −1.0259149625e−06 ± 3.98e−15 |
| D140 | ε⁻¹ | −3.4269974243e−05 | 2.3274035298e−05 | 1.88e−08 | 1.24e−08 | −3.4270760635e−05 ± 1.29e−10 | 2.3273086559e−05 ± 1.61e−10 |
| D140 | ε⁰ | 2.3531973917e−04 | −2.6140940765e−04 | 1.03e−07 | 7.46e−08 | 2.3532374158e−04 ± 1.62e−09 | −2.6140422898e−04 ± 1.58e−09 |
| D141 | ε⁻³ | −1.2004009718e−07 | −1.4110527443e−12 | 6.21e−11 | 1.58e−10 | −1.2003986393e−07 ± 2.01e−16 | 1.4817400078e−16 ± 1.58e−16 |
| D141 | ε⁻² | 2.8697283843e−06 | −1.0066432007e−06 | 3.40e−09 | 1.32e−09 | 2.8697261399e−06 ± 7.05e−14 | −1.0066189027e−06 ± 5.62e−14 |
| D141 | ε⁻¹ | −3.1537961651e−05 | 2.2648117188e−05 | 1.65e−08 | 1.39e−08 | −3.1538025289e−05 ± 5.50e−13 | 2.2648248706e−05 ± 5.87e−13 |
| D141 | ε⁰ | 2.1100056734e−04 | −2.5100794517e−04 | 6.17e−08 | 5.32e−08 | 2.1100011892e−04 ± 2.83e−12 | −2.5100745256e−04 ± 2.44e−12 |
| D142 | ε⁻³ | −4.2013969214e−07 | −8.4474463624e−13 | 1.35e−10 | 2.78e−10 | −4.2013952365e−07 ± 2.38e−16 | 1.5083148466e−16 ± 1.97e−16 |
| D142 | ε⁻² | 1.0236914916e−05 | −3.4937945449e−06 | 3.51e−09 | 2.04e−09 | 1.0236907423e−05 ± 3.24e−12 | −3.4938005088e−06 ± 3.21e−12 |
| D142 | ε⁻¹ | −1.1482611059e−04 | 7.9985614806e−05 | 2.03e−08 | 1.58e−08 | −1.1482640184e−04 ± 4.52e−10 | 7.9985142425e−05 ± 4.50e−10 |
| D142 | ε⁰ | 7.8541213372e−04 | −9.0414626433e−04 | 6.20e−08 | 1.16e−07 | 7.8541628945e−04 ± 4.53e−09 | −9.0414956106e−04 ± 5.03e−09 |
| D420 | ε⁻³ | 6.4615003287e−08 | 1.2327554905e−13 | 2.01e−12 | 3.34e−12 | 6.4614822704e−08 ± 2.12e−16 | −1.5385844254e−18 ± 4.92e−17 |
| D420 | ε⁻² | −1.5930515660e−06 | 4.7798500443e−07 | 5.80e−10 | 5.31e−10 | −1.5929115245e−06 ± 1.09e−15 | 4.7802703751e−07 ± 9.89e−16 |
| D420 | ε⁻¹ | 1.9280482737e−05 | −1.0825152163e−05 | 4.27e−09 | 4.39e−09 | 1.9280771731e−05 ± 1.64e−12 | −1.0824764861e−05 ± 4.89e−12 |
| D420 | ε⁰ | −1.5272947388e−04 | 1.2354834368e−04 | 6.92e−08 | 7.62e−08 | −1.5274464127e−04 ± 2.71e−11 | 1.2356222799e−04 ± 3.35e−11 |
| D421 | ε⁻³ | 1.8461424535e−08 | 1.3376718178e−14 | 2.99e−13 | 3.08e−13 | 1.8461377922e−08 ± 8.27e−17 | −1.1815914491e−18 ± 2.48e−17 |
| D421 | ε⁻² | −4.5158097151e−07 | 1.3217253566e−07 | 7.72e−11 | 7.94e−11 | −4.5158346446e−07 ± 1.24e−14 | 1.3218048015e−07 ± 3.06e−15 |
| D421 | ε⁻¹ | 5.4571761669e−06 | −2.9382076417e−06 | 1.66e−09 | 1.48e−09 | 5.4573915342e−06 ± 1.89e−13 | −2.9381553749e−06 ± 2.09e−13 |
| D421 | ε⁰ | −4.3422704564e−05 | 3.3111759913e−05 | 1.98e−08 | 1.39e−08 | −4.3419739736e−05 ± 4.66e−12 | 3.3111895163e−05 ± 4.45e−12 |

D420/D421 colour stripped: the released `total` and the reviewer's values [Re, Im, σRe, σIm] are in the release values and
in the D420/D421 review extract (`reviewer_value_colour_stripped`).

## Provenance and redaction

- **Records.** Four records are pinned by sha256 in [fixtures/provenance.json](fixtures/provenance.json): the two producer
  records and the two independent reviews. Each ships as a public extract in [fixtures/records/](fixtures/records/).
  - An extract is the whole record with every string (keys included) passed through the redaction rule, plus the full
    record's sha256.
  - The redaction rule maps private directories and paths to placeholders and account labels to "the producer" or "the
    reviewer". It also removes account names and quota-receipt names.
- **Cited files.** Every cited file still carries its cited sha256.
  - Files free of private paths and account labels ship byte-exact under [producer/](producer/),
    [review-transfers/](review-transfers/) and [review-D420-D421/](review-D420-D421/); files over 60 kB are gzipped.
  - The others are kept privately by the release steward and listed with their sha256 in the provenance file.
  - The reviewers' pre-registrations, the D420/D421 follow-up and the D420/D421 compare file ship as redacted copies
    (`*.redacted.*`); each names its original's sha256.
- **Shared producer directory.** The transfers and D420/D421 come from one producer directory. Its shared
  pre-registration (PREREGISTRATION-v5.md) ships once.

## Dashboard

All ten graphs are `not_started` in `qqbar-two_loop_born-0` on the dashboard at release time. The proposed move for the
dashboard steward is `not_started` → `complete` for all ten, with the labels above. The release steward does not edit
the dashboard. [catalogue-entry.json](catalogue-entry.json) holds the source rows to add.

## Files

| path | what |
|---|---|
| verify.py | standard-library verifier (16 checks, 8 negative controls) |
| results.json | the verifier's record, regenerated identically on every run |
| MANIFEST.sha256 | sha256 of every other file |
| fixtures/release-values.json | the released values |
| fixtures/release-table.json | stable ids, labels, colours, the reviewers' decisions, dashboard status |
| fixtures/provenance.json | record pins, cited files (byte-exact, redacted, kept privately) |
| fixtures/records/*.json | redacted record extracts |
| producer/ | the producers' byte-exact cited files (pre-registration, amendment, transfer code and runs, pySecDec runs, exports, logs, census extract) |
| review-transfers/ | the transfer reviewer's byte-exact files (compare files of every direct run, the follow-up) and redacted pre-registration |
| review-D420-D421/ | the D420/D421 reviewer's byte-exact run outputs and redacted pre-registration, follow-up and compare file |
| catalogue-entry.json | source rows for the dashboard catalogue |

## Negative controls

Each control is applied in memory and must make its named check fail, and only for the stated reason:

| control | what must fail |
|---|---|
| corrupt_one_value (D141 ε⁰ metric Re × (1 + 1e-6)) | release_rule, transfer_relation, sums_and_colour for D141 |
| flip_sign_of_one_graph (D142) | independent_transfers and transfer_relation for D142 |
| substitute_reviewer_values (D420) | release_rule for D420 (colour × total still passes) |
| wrong_colour (D421 colour −4/9, the census value) | sums_and_colour for D421 |
| widen_precision_allowance (D420 ε⁰ aIm × 1.01) | precision_label and release_rule for D420 |
| F1_allowance_dropped (D139 longitudinal ε⁻³ allowance 1e-40) | analytic_zero and release_rule for D139 |
| alter_one_producer_byte (producer/runs/v5/transfer-v5b.json) | pins for that file |
| alter_one_reviewer_value (D421 ε⁰ Re × (1 + 1e-9)) | review_files for D421 |
