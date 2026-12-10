# gg, q q̄ → t t̄ H at two loops, n_l⁰ cell: 54 bubble insertions on massless one-loop hosts

Released after an independent review (Claude Opus 5.5, fresh context, separate account, single-model review). The review set three documentation conditions; all three are met in this release ([`review/RECORD.md`](review/RECORD.md)). **No value was changed.**

## Read this first: what is and is not established

**Established.** Bare values of 54 graphs (28 gg, 26 q q̄) at two events and four charts each, for ε⁻³ … ε¹. The 32 gluon-loop and ghost-loop graphs also have their metric and longitudinal parts. An independent computation reproduces every coefficient.

**Uncertainty.** Each coefficient (2Re and 2Im, every order) is accurate to **2e-14 of the largest |coefficient| of the same graph, chart and part**.

- `results.json` gives it for every value entry as `abs_uncertainty` (GeV⁻²). The top-level field `uncertainty` gives the statement.
- Basis: the review compared all 1328 stored series with exact values. The worst deviation was 1.23e-14, and none was above 1e-12.
- This is not a relative accuracy for each coefficient. A coefficient much smaller than the largest one has a larger relative error.
- Colour fragments and pair sums have no stated uncertainty.

**Not established.**

- **Other references and gauges.** Values hold only for the opposite-beam polarisation reference and Feynman gauge.
- **Channel totals.** These are single graphs; no sum over graphs is formed. Gluon-loop and ghost-loop graphs are individually gauge dependent.
- **ε².** It is not given, nor any higher order.
- **Route 2.** The reviewer did not rerun the producer's route 2 (fixed-ε numerical evaluation). Its stored agreement comes from the package verifier only.
- **Self-energy poles.** The 22 self-energy graphs have no graph-level pole prediction.

**Zeros that depend on the reference.** The four gg graphs on the H253 host are D0283, D0285, D0607 and D0610. They are exactly zero **only for the opposite-beam polarisation reference**. With the top-momentum reference they are non-zero and large:

- archived event: 2e-4 to 2.5e-3 of the largest gg graph of this set;
- 1 TeV event: up to 1.6 times that graph.

**Massless-72 comparison: an unmet preset check.**

> Coordinator decision: the preset agreement of 4.0e-15 with the public massless-72 values was not met (6.6e-15) and is accepted as it stands, listed as an unmet preset check and not as a pass.

Reason: the reviewer evaluated the same binary64 inputs exactly. The producer's values are 5.9e-15 from exact; the public values are 1.9e-15 from exact. So the difference is the producer's own evaluation noise, not a limit of the inputs. The stated 2e-14 covers it. Per-partner numbers are in [`review/check4-partners.json`](review/check4-partners.json); see also [Massless-72 comparison](#massless-72-comparison-unmet-preset-check).

**Graph names are not unique; ids are the key.** The name D032 belongs to two different graphs:

- the WP1 q q̄ ghost-loop graph, id `810feb0b9916e89b12e9448d0ddcd0de` (host H772, in the pair D100 + D032);
- the released n_l¹ partner D032, id `9a6b855d24011a097e77176684e4bc1c` (partner of the pair D096 + D029, released in `qqbar-incoming-nonabelian`).

`results.json` and `fixtures/graphs.json` are keyed by id, and so is every check. A lookup by name collides. Every table row below that names D032 gives the role and the id.

**Stored numerical residues.** 516 stored entries are numerical leftovers where the exact value is zero. They are 2Im at the leading pole orders, at most 1.5e-19 of the graph's size. They are left as computed and not edited.

**Corruption controls in the review.** 42 of 46 were detected. The four undetected controls act on pairs that are exactly zero (the D0311/D0313 pairs of the H253 gg graphs), where no corruption can show. `verify.py` has its own controls, and all of them are detected.

## About the values

This package gives **bare two-loop values for 54 graphs** of pp → t t̄ H in the n_l⁰ cells, for both incoming channels:

- 28 graphs in **gg**;
- 26 graphs in **q q̄**.

In each graph a massless one-loop **bubble** is inserted into one internal line of a massless one-loop **host**. The host is the loop that connects the incoming partons to the s-channel gluon. The top line, the Higgs boson and the s-channel gluon are the same as in the Born diagram on the same side.

The bubbles are of four kinds:

- gluon loop, 16 graphs;
- ghost loop, 16 graphs;
- ghost self-energy, 16 graphs;
- light-quark self-energy, 6 graphs.

**None of these numbers is a channel total, and none may be added into one.**

- **Gluon-loop and ghost-loop graphs.** Each is an *individually gauge-dependent piece* (Feynman gauge). For these we give the metric and longitudinal parts separately. For each gluon-loop/ghost-loop pair on the same host we also give the transverse pair sum. That sum is still a gauge-dependent subset of the channel.
- **Ghost and light-quark self-energy graphs.** These are single Feynman-gauge graphs.

The package forms no other sum.

## Summary of the values

- **Values.** Every graph is computed directly from an exact closed form. The form is a rational function of ε times products of Γ(1 + cε), with exact SU(N) colour. Values are given for every Laurent order from the leading pole through ε⁰, plus ε¹ for convenience. They are given at two events (the archived 500 GeV point and the authors' 1 TeV point), two scales (μ = m_t and μ² = 1 GeV²) and two loop measures (raw and exp, defined below).
- **Second route.** A second route that shares no code with the first evaluates all 54 graphs at fixed ε = −0.55, −0.65 and −0.8. It agrees to **1.3e-13** relative at worst; see [Checks](#checks).
- **Pair relation.** The 16 gluon-loop + ghost-loop pairs obey, part by part,
  V[gluon loop] + V[ghost loop] = (C_A/T_F) r(ε) V[light-quark loop], with r(ε) = −(5 − 3ε)/(4(1 − ε)).
  Here V[light-quark loop] is the n_l¹ partner graph on the same host, with one light flavour. The relation holds to 7.7e-15 against our own partner values. It holds to 2.2e-15 against the released partner values of [`qqbar-light-gluon-polarization14`](../qqbar-light-gluon-polarization14) and [`qqbar-incoming-nonabelian`](../qqbar-incoming-nonabelian). These are the pole checks (and all-order checks) of this package.
- **Exact zeros.** Four gg graphs on the two-point host vanish identically, but only for the opposite-beam polarisation reference: D0283, D0285, D0607 and D0610. They are not zero for another reference.
- **Graphs without a partner.** The 22 ghost and light-quark self-energy graphs have no n_l¹ partner and are all non-zero. See [No partner](#graphs-without-a-partner).

## The 54 graphs

| channel | bubble | H253 | H772 | H918 | Hc3d | total |
|---|---|---:|---:|---:|---:|---:|
| gg | ghost loop | 2 | 2 | 2 | 2 | 8 |
| gg | ghost self-energy | 0 | 4 | 4 | 4 | 12 |
| gg | gluon loop | 2 | 2 | 2 | 2 | 8 |
| q q̄ | ghost loop | 2 | 2 | 2 | 2 | 8 |
| q q̄ | ghost self-energy | 4 | 0 | 0 | 0 | 4 |
| q q̄ | gluon loop | 2 | 2 | 2 | 2 | 8 |
| q q̄ | light-quark self-energy | 0 | 2 | 2 | 2 | 6 |

Host families are labelled by the first characters of their family hash:

- **H253**: H253 (two-point host on the s-channel gluon);
- **H772**: H772 (triangle, gluon/ghost or quark line from p1);
- **H918**: H918 (H772 with p1 <-> p2);
- **Hc3d**: Hc3d (triangle on the incoming pair).

H772 and H918 are the same family up to the crossing p1 ↔ p2. Both are computed, at their fixed labels. The graph list with route names, cells, partners and labels is in [`fixtures/graphs.json`](fixtures/graphs.json). It lists the 54 graphs plus 16 n_l¹ partners, which are used for calibration and the relation.

## Observable and conventions

**Observable.** 2⟨B|G⟩ = 2 Σ_{helicities, colours} B* M_G, summed over all 16 helicity states and all colours, not averaged. It is complex: 2Re is the interference with the Born, and 2Im is given as in the released packages. Units are GeV⁻².

**Couplings.** g_s = |g_Htt| = 1. The amplitude is bare (unrenormalised). Exact SU(3) colour is used, with the colour structures separate: per graph, its coefficients in C_A², C_A C_F and C_F², plus the value of each colour fragment.

**Scheme and gauge.** 't Hooft–Veltman, D = 4 − 2ε, Tr 1 = 4, 4-dimensional external states. Feynman gauge for internal gluons, with ghosts. Feynman rules as in Peskin–Schroeder.

**Loop measure.** Per loop, (i/16π²)(μ²)^ε ∫ d^Dk/(iπ^{D/2}). This is the **raw** measure; **exp** = raw × e^{γ_E ε} per loop. The time-like sheet is (−s − i0)^{−2ε} = s^{−2ε} e^{2πiε}.

**Polarisations.** Linear gluon polarisations transverse to the beams in the event frame (the opposite-beam reference of the released gg packages). Individual gg graphs depend on this choice.

**Born.** The tree is the full Born (8 diagrams in gg, 2 in q q̄). Checks:

- gg Σ|B|² reproduces the public 0.0027450736166469035 GeV⁻² (500 GeV) and 0.00016286684918670024 GeV⁻² (1 TeV);
- the q q̄ overlaps ⟨B|B_t⟩, ⟨B|B_t̄⟩ reproduce the released values to 1e-15.

**Events.** The archived 500 GeV point has m_t = 173.3 GeV. The authors' 1 TeV point has m_t = 175 GeV, with binary64 value 175.00000000000017. Both come from [`qqbar-bridge-partners/fixtures`](../qqbar-bridge-partners/fixtures).

## How the values are obtained

### Route 1: exact forms

The code is standard-library Python: `exact.py`, `tensor.py`, `loopint.py`, `colour.py`, `graphs.py`, `kinematics.py`, `observable.py`, `derive.py` and `analyse.py`.

**Bubble.** For each graph the bubble is first integrated as a stand-alone self-energy X(K), where K is the dressed momentum and Y = −K². The tensor forms are:

- gluon or ghost loop: a Y g + b K K;
- ghost self-energy: a Y;
- light-quark self-energy: a K̸;

each times Y^{−ε}. The dressed line then enters the host as:

- the **metric part**: numerator a g, power 1 + ε;
- the **longitudinal part**: numerator b K K, power 2 + ε;
- for a ghost line: numerator a;
- for a quark line: numerator −a K̸.

**Host.** The host is a one-loop massless tensor integral with symbolic powers n + cε. It is done by Feynman parameters and symmetric integration in D dimensions. Every distinct host tensor integral is computed once and shared by all graphs that use it: 450 distinct integrals serve 1732 uses.

**Born side.** In q q̄ the incoming block is projected on the tree vertex with the D-dimensional on-shell projector. In gg it is contracted with the polarisations and the Born-weighted top current.

**Output.** The exact forms are in `forms.json`. They do not depend on the event. `analyse.py` expands them with 50-digit constants and writes `results.json`.

### Route 2: independent numerical evaluation at fixed ε

The code is numpy, in [`route2/`](route2): `r2kin.py`, `r2quad.py`, `r2graph.py`, `compare.py` and `merge.py`. It imports nothing from route 1. It has its own:

- route parser and bubble finder;
- Feynman rules, applied as explicit n-dimensional tensors at numerical loop momenta;
- explicit SU(3) generators;
- spinors, Born amplitudes and top current;
- integration.

**Integration.** Feynman parameters are integrated with Gauss–Jacobi rules on the simplex. The weights carry the non-integer endpoint powers, so the rules apply at fixed ε inside the convergence window. The loop-momentum tensor average uses an exact degree-5 Gaussian cubature in n dimensions.

**Dimension.** The numerator algebra is done in integer dimension n, then Lagrange-interpolated to n = D:

- gluon-only hosts use n = 4, …, 10;
- hosts with a Dirac chain use n = 4, 6, …, 12, with n-dimensional γ matrices.

**Scope.** Route 2 yields the complete complex 2⟨B|G⟩ at ε = −0.55, −0.65 and −0.8, at the archived event, μ = m_t, raw measure. That value includes the Born, colour, phases, bubble and host. It is compared with the route-1 exact form evaluated at the same ε.

## Checks

### Route 2 against route 1, per host family

| host family | channel | graphs | values compared | both-zero values | worst relative difference | route-2 interpolation shift (rel.) |
|---|---|---:|---:|---:|---:|---:|
| H253 | gg | 4 | 0 | 24 | 0.0e+00 | 0.0e+00 |
| H253 | q q̄ | 8 | 36 | 0 | 8.8e-15 | 3.4e-15 |
| H772 | gg | 8 | 36 | 0 | 7.9e-15 | 1.5e-15 |
| H772 | q q̄ | 6 | 30 | 0 | 6.3e-15 | 4.8e-15 |
| H918 | gg | 8 | 36 | 0 | 8.0e-15 | 1.5e-15 |
| H918 | q q̄ | 6 | 30 | 0 | 6.3e-15 | 4.8e-15 |
| Hc3d | gg | 8 | 36 | 0 | 1.3e-13 | 3.2e-14 |
| Hc3d | q q̄ | 6 | 18 | 12 | 6.9e-15 | 2.2e-15 |

**Coverage.** every one of the 54 graphs, every part (metric/longitudinal or full), at eps = -0.55, -0.65, -0.8, archived event, mu = m_t, raw measure: the complete value 2<B|G> (Born, colour, Feynman rules, bubble, host integral, phases) from independent code.  Not covered: the Laurent expansion (checked separately by a contour integral of the exact forms in verify.py), the second event, the other scale and measure (pure prefactors shared with route 1), and values at eps outside the convergence window (the exact forms are compared, not their continuation).

**The two outlying rows.**

- **gg on H253.** For the four graphs there, both routes give zero. Route 2 gives exactly 0, because e1·p2 and e2·p1 vanish exactly in binary64; route 1 gives at most 3e-40 GeV⁻².
- **gg on Hc3d.** The worst difference, 1.3e-13, sits in the small longitudinal parts at ε = −0.8. It moves with the route-2 node count and the n range, so it is route-2 numerical noise; at ε = −0.65 the same parts agree to 2e-14.

A value counts as both-zero when both routes are below max(1e-20 GeV⁻², 1e-11 × the largest part of the same graph). This applies to the exactly vanishing longitudinal parts of the q q̄ Hc3d graphs, where route 2 gives about 1e-14 of the graph.

**Laurent expansion.** The route-1 Laurent coefficients are checked separately. `verify.py` compares them with a contour integral (radius 0.25, 64 points) of the same exact forms, for every stored form.

### Pair relation: the pole checks

| gluon loop + ghost loop | channel | host | n_l¹ partner | relation vs own partner value (worst over 8 charts, all orders) | relation vs released partner value |
|---|---|---|---|---|---|
| D0607 + D0283 | gg | H253 | D0311 (released) | both zero (exact, opposite-beam reference only; see below) | released value is a numerical zero |
| D0610 + D0285 | gg | H253 | D0313 (released) | both zero (exact, opposite-beam reference only; see below) | released value is a numerical zero |
| D089 + D022 | q q̄ | H253 | D014 (released) | 3.8e-16 | 1.4e-15 (8 charts) |
| D092 + D025 | q q̄ | H253 | D017 (released) | 1.3e-15 | 1.6e-15 (8 charts) |
| D0504 + D0241 | gg | H772 | D0070 (massless-72 package) | 2.0e-15 | not compared here |
| D0512 + D0245 | gg | H772 | D0074 (massless-72 package) | 4.5e-15 | not compared here |
| D096 + D029 | q q̄ | H772 | D032 (released n_l¹ partner, id `9a6b855d24011a097e77176684e4bc1c`) | 9.5e-16 | 1.6e-15 (8 charts) |
| D100 + D032 (D032: WP1 ghost-loop graph, id `810feb0b9916e89b12e9448d0ddcd0de`) | q q̄ | H772 | D037 (released) | 1.9e-15 | 1.4e-15 (8 charts) |
| D0503 + D0240 | gg | H918 | D0071 (massless-72 package) | 2.1e-15 | not compared here |
| D0511 + D0244 | gg | H918 | D0075 (massless-72 package) | 3.0e-15 | not compared here |
| D095 + D028 | q q̄ | H918 | D034 (released) | 9.5e-16 | 1.6e-15 (8 charts) |
| D099 + D031 | q q̄ | H918 | D039 (released) | 1.9e-15 | 1.4e-15 (8 charts) |
| D0510 + D0242 | gg | Hc3d | D0069 (massless-72 package) | 5.2e-15 | not compared here |
| D0518 + D0246 | gg | Hc3d | D0073 (massless-72 package) | 3.4e-15 | not compared here |
| D123 + D045 | q q̄ | Hc3d | D098 (released) | 1.6e-15 | 1.3e-15 (8 charts) |
| D131 + D049 | q q̄ | Hc3d | D106 (released) | 1.2e-15 | 2.2e-15 (8 charts) |

**How the relation works.** It follows from the transversality of the Feynman-gauge gluon + ghost self-energy and of the light-quark loop. It holds for the metric and longitudinal parts separately, and at every order. It therefore predicts the poles of each pair from its n_l¹ partner.

**Partner values used.**

- **Released partners** (pairs marked "released"): we recompute the partner values ourselves and also compare with the released numbers. The q q̄ partners are 8 graphs, each over 8 charts, and agree to 1.4e-15.
- **Massless-72 partners** (6 gg pairs): the partners are graphs of the separately released massless-72 package. The relation is checked here against our own values of those partners. Our values of those partners are compared with the public ones in [Massless-72 comparison](#massless-72-comparison-unmet-preset-check).

**What the relation does not cover.** It checks only the sum of each pair, not the split between the two graphs.

### Massless-72 comparison: unmet preset check

The six gg n_l¹ partners D0069, D0070, D0071, D0073, D0074 and D0075 are also released in [`gg-light-massless72`](../gg-light-massless72). Our values of them should agree with the public values to the preset 4.0e-15. They do not: the producer measured 6.6e-15 at worst.

> Coordinator decision: the preset agreement of 4.0e-15 with the public massless-72 values was not met (6.6e-15) and is accepted as it stands, listed as an unmet preset check and not as a pass.

**Reason.** The reviewer evaluated the same binary64 inputs exactly (40-digit overlaps, exact forms). The table below gives the distances, archived event, four charts, ε⁻³ … ε¹, relative to the largest |coefficient| of the chart. It is copied from [`review/check4-partners.json`](review/check4-partners.json).

| partner | producer vs exact | public vs exact | producer vs public |
|---|---:|---:|---:|
| D0069 | 5.9e-15 | 6.5e-16 | 6.3e-15 |
| D0070 | 4.9e-15 | 4.7e-16 | 5.2e-15 |
| D0071 | 4.3e-15 | 7.7e-16 | 4.9e-15 |
| D0073 | 4.8e-15 | 1.2e-15 | 5.9e-15 |
| D0074 | 5.0e-15 | 1.9e-15 | 6.2e-15 |
| D0075 | 4.5e-15 | 1.4e-15 | 5.8e-15 |

- The public values are within 1.9e-15 of exact; the producer's values are within 5.9e-15.
- The inputs therefore allow better than 4e-15. The excess is the producer's own evaluation noise, not a limit of the binary64 inputs.
- It is covered by the stated uncertainty of 2e-14.
- Order by order, for entries above 1e-3 of the largest, the producer deviates from exact by up to 3.3e-14 of the entry itself. This is consistent with the stated uncertainty, which is relative to the largest coefficient.
- No value was re-evaluated for this release.

The 6.6e-15 is the producer's own measure (worst over direct partner values). The reviewer's measure above gives 6.3e-15.

### Exact zeros

The four gg graphs on H253 are D0283, D0285, D0607 and D0610. Each has a four-gluon vertex. They vanish identically for the opposite-beam reference:

- drop the monomials containing e1·p2 or e2·p1, which are zero for that reference;
- the colour-weighted exact forms then cancel per Casimir monomial, for every N;
- `analyse.py` does this check in exact arithmetic.

Their partners D0311 and D0313 are released as numerical zeros. **For another polarisation reference these graphs are not zero.** With the top-momentum reference the review finds them non-zero and large: 2e-4 to 2.5e-3 of the largest gg graph of this set at the archived event, and up to 1.6 times it at 1 TeV. Keep this label wherever the four zeros are quoted.

### Graphs without a partner

**Ghost self-energy graphs (16).**

- No n_l¹ partner exists, because a light-quark loop cannot be inserted on a ghost line.
- Each is non-zero, and the reason is structural. The one-loop ghost self-energy is a Y^{1−ε} with a ∝ C_A Γ(ε)Γ(1−ε)²/Γ(2−2ε) ≠ 0. The dressed ghost propagator then enters a host with the scale s, so the integral is not scaleless.
- All 16 start at ε⁻². The smallest |2Re| at the leading pole is 1.03e-09 GeV⁻² (500 GeV, raw, μ = m_t).

**Light-quark self-energy graphs (6).**

- These are insertions on the internal quark line of the q q̄ vertex hosts. They are not on external legs, which would be scaleless and zero.
- No n_l¹ partner exists, because the one-loop quark self-energy contains no closed quark loop.
- They are non-zero for the same reason: a K̸ with a ≠ 0, inside a host with scale s.
- They start at ε⁻³ (H772, H918) or ε⁻² (Hc3d). The smallest |2Re| at the leading pole is 1.32e-08 GeV⁻².

**What checks them.** For these 22 graphs there is no graph-level pole prediction. Their values are checked by route 2 at three values of ε and, through the shared host integrals, by the relation checks on the same hosts.

## Values

ε⁰ of 2Re at μ = m_t, raw measure, for both events. All other orders, scales, measures, 2Im, the parts and the colour fragments are in [`results.json`](results.json).

**Uncertainty.** Every value is accurate to 2e-14 of the largest |coefficient| of the same graph, chart and part. `results.json` gives it per entry as `abs_uncertainty`.

| graph | channel | bubble | host | leading pole | 2Re ε⁰, 500 GeV (raw, μ = m_t) | 2Re ε⁰, 1 TeV (raw, μ = m_t) | label |
|---|---|---|---|---|---:|---:|---|
| D0283 | gg | ghost loop | H253 | — | 0 | 0 | gauge-dep. piece; zero only for the opposite-beam reference |
| D0285 | gg | ghost loop | H253 | — | 0 | 0 | gauge-dep. piece; zero only for the opposite-beam reference |
| D0607 | gg | gluon loop | H253 | — | 0 | 0 | gauge-dep. piece; zero only for the opposite-beam reference |
| D0610 | gg | gluon loop | H253 | — | 0 | 0 | gauge-dep. piece; zero only for the opposite-beam reference |
| D022 | q q̄ | ghost loop | H253 | ε^-2 | -1.1109191265e-06 | -6.9279413985e-08 | gauge-dep. piece |
| D025 | q q̄ | ghost loop | H253 | ε^-2 | -1.0167048977e-06 | -8.3374931115e-08 | gauge-dep. piece |
| D000 | q q̄ | ghost self-energy | H253 | ε^-2 | -1.6038200595e-07 | -7.2610416236e-09 | single graph |
| D001 | q q̄ | ghost self-energy | H253 | ε^-2 | -1.6038200595e-07 | -7.2610416236e-09 | single graph |
| D004 | q q̄ | ghost self-energy | H253 | ε^-2 | -1.4678041549e-07 | -8.7383655602e-09 | single graph |
| D005 | q q̄ | ghost self-energy | H253 | ε^-2 | -1.4678041549e-07 | -8.7383655602e-09 | single graph |
| D089 | q q̄ | gluon loop | H253 | ε^-2 | -2.3727744153e-05 | -4.1459586359e-07 | gauge-dep. piece |
| D092 | q q̄ | gluon loop | H253 | ε^-2 | -2.1715454453e-05 | -4.9894910450e-07 | gauge-dep. piece |
| D0241 | gg | ghost loop | H772 | ε^-3 | +2.6371099549e-07 | +8.8084686954e-09 | gauge-dep. piece |
| D0245 | gg | ghost loop | H772 | ε^-3 | +2.4038034991e-07 | +6.8676072584e-09 | gauge-dep. piece |
| D0000 | gg | ghost self-energy | H772 | ε^-2 | +1.4306543951e-08 | +2.6265180052e-09 | single graph |
| D0007 | gg | ghost self-energy | H772 | ε^-2 | +1.2111361239e-08 | +1.1559740036e-10 | single graph |
| D0014 | gg | ghost self-energy | H772 | ε^-2 | +1.1274121670e-08 | +1.0475627428e-09 | single graph |
| D0021 | gg | ghost self-energy | H772 | ε^-2 | +1.3469304382e-08 | +3.5584833476e-09 | single graph |
| D0504 | gg | gluon loop | H772 | ε^-3 | +4.8055382225e-06 | -2.2624774616e-07 | gauge-dep. piece |
| D0512 | gg | gluon loop | H772 | ε^-3 | +4.2847765565e-06 | -5.5626186160e-07 | gauge-dep. piece |
| D029 | q q̄ | ghost loop | H772 | ε^-2 | +4.3205981035e-07 | +3.2024993218e-08 | gauge-dep. piece |
| D032 (WP1 ghost-loop graph, id `810feb0b9916e89b12e9448d0ddcd0de`; not the released partner D032) | q q̄ | ghost loop | H772 | ε^-2 | +3.9541791551e-07 | +3.8540764852e-08 | gauge-dep. piece |
| D096 | q q̄ | gluon loop | H772 | ε^-2 | +1.2034694952e-05 | +2.2230877663e-07 | gauge-dep. piece |
| D100 | q q̄ | gluon loop | H772 | ε^-2 | +1.1014063048e-05 | +2.6753948788e-07 | gauge-dep. piece |
| D392 | q q̄ | light-quark self-energy | H772 | ε^-3 | -3.6623305810e-07 | -3.3860501437e-08 | single graph |
| D406 | q q̄ | light-quark self-energy | H772 | ε^-3 | -3.3517376287e-07 | -4.0749723655e-08 | single graph |
| D0240 | gg | ghost loop | H918 | ε^-3 | +2.5919027397e-07 | +2.7113834532e-09 | gauge-dep. piece |
| D0244 | gg | ghost loop | H918 | ε^-3 | +2.4490107143e-07 | +1.2964692500e-08 | gauge-dep. piece |
| D0001 | gg | ghost self-energy | H918 | ε^-2 | +1.2228651801e-08 | +7.3447670156e-11 | single graph |
| D0002 | gg | ghost self-energy | H918 | ε^-2 | +1.4423834513e-08 | +2.5843682750e-09 | single graph |
| D0015 | gg | ghost self-energy | H918 | ε^-2 | +1.3352013820e-08 | +3.6006330778e-09 | single graph |
| D0016 | gg | ghost self-energy | H918 | ε^-2 | +1.1156831109e-08 | +1.0897124730e-09 | single graph |
| D0503 | gg | gluon loop | H918 | ε^-3 | +4.6239772436e-06 | -3.4879380205e-07 | gauge-dep. piece |
| D0511 | gg | gluon loop | H918 | ε^-3 | +4.4663375354e-06 | -4.3371580571e-07 | gauge-dep. piece |
| D028 | q q̄ | ghost loop | H918 | ε^-2 | +4.3205981035e-07 | +3.2024993218e-08 | gauge-dep. piece |
| D031 | q q̄ | ghost loop | H918 | ε^-2 | +3.9541791551e-07 | +3.8540764852e-08 | gauge-dep. piece |
| D095 | q q̄ | gluon loop | H918 | ε^-2 | +1.2034694952e-05 | +2.2230877663e-07 | gauge-dep. piece |
| D099 | q q̄ | gluon loop | H918 | ε^-2 | +1.1014063048e-05 | +2.6753948788e-07 | gauge-dep. piece |
| D394 | q q̄ | light-quark self-energy | H918 | ε^-3 | -3.6623305810e-07 | -3.3860501437e-08 | single graph |
| D408 | q q̄ | light-quark self-energy | H918 | ε^-3 | -3.3517376287e-07 | -4.0749723655e-08 | single graph |
| D0242 | gg | ghost loop | Hc3d | ε^-3 | +1.1923423427e-07 | -3.1599010168e-10 | gauge-dep. piece |
| D0246 | gg | ghost loop | Hc3d | ε^-3 | +1.1065599197e-07 | -5.4400094172e-10 | gauge-dep. piece |
| D0012 | gg | ghost self-energy | Hc3d | ε^-2 | +7.6037810254e-09 | +1.9980748433e-09 | single graph |
| D0013 | gg | ghost self-energy | Hc3d | ε^-2 | +5.9579497185e-09 | +1.5136545304e-10 | single graph |
| D0026 | gg | ghost self-energy | Hc3d | ε^-2 | +5.4701040384e-09 | +9.2685760451e-10 | single graph |
| D0027 | gg | ghost self-energy | Hc3d | ε^-2 | +7.1159353453e-09 | +2.7735669948e-09 | single graph |
| D0510 | gg | gluon loop | Hc3d | ε^-3 | +2.1394083476e-06 | -1.2128548325e-07 | gauge-dep. piece |
| D0518 | gg | gluon loop | Hc3d | ε^-3 | +1.9854897748e-06 | -2.0880216422e-07 | gauge-dep. piece |
| D045 | q q̄ | ghost loop | Hc3d | ε^-3 | -4.4600504611e-10 | +1.3908103988e-09 | gauge-dep. piece |
| D049 | q q̄ | ghost loop | Hc3d | ε^-3 | -4.0818049125e-10 | +1.6737832283e-09 | gauge-dep. piece |
| D123 | q q̄ | gluon loop | Hc3d | ε^-3 | +1.3523342308e-07 | +3.0977116115e-08 | gauge-dep. piece |
| D131 | q q̄ | gluon loop | Hc3d | ε^-3 | +1.2376462003e-07 | +3.7279687770e-08 | gauge-dep. piece |
| D225 | q q̄ | light-quark self-energy | Hc3d | ε^-2 | -7.2730942424e-07 | -7.0618432872e-09 | single graph |
| D236 | q q̄ | light-quark self-energy | Hc3d | ε^-2 | -6.6562815973e-07 | -8.4986385385e-09 | single graph |

**Leading pole.**

- **gg on triangle hosts:** ε⁻³.
- **q q̄ gluon/ghost loops on H253, H772 and H918:** ε⁻².
- **q q̄ gluon/ghost loops on Hc3d:** ε⁻³.

The longitudinal parts of the q q̄ Hc3d graphs are exactly zero: the K K numerator meets the on-shell incoming spinors.

### Layout of results.json

- `graphs[id].values[chart]` holds `graph`, plus `metric` and `longitudinal` for the gauge-dependent pieces. Each entry has `two_re` and `two_im` over `orders` = [-3, -2, -1, 0, 1].
- Each of these entries also has `abs_uncertainty` (GeV⁻²), added at release: 2e-14 × the largest of |two_re| and |two_im| over all orders of that entry. The top-level `uncertainty` gives the statement, its basis and what it does not cover. With this field removed, `results.json` is byte-identical to the file handed over by the producer (sha256 `1f708ffac6bde6eb41e951c58a8d7df369c033e1b886ee1c8ad577be4b44d751`); `verify.py` checks this.
- Graphs are keyed by id. Names are not unique (D032 names two graphs; see [Read this first](#read-this-first-what-is-and-is-not-established)).
- `graphs[id].values[chart].colour_fragments[C]` is the value with the colour factor replaced by the Casimir monomial C, so that value = Σ_C C(SU(3)) × fragment.
- `graphs[id].colour` gives the exact Casimir coefficients.
- `pairs[key].charts[chart]` gives the metric, longitudinal and transverse pair sums and the relation differences.
- `structural_zeros` records the exact-zero proof.
- Charts are `event|scale|measure`, with event ∈ {archived, authors1tev}, scale ∈ {mu=mt, mu2=1} and measure ∈ {raw, exp}.

## Files

| file | content |
|---|---|
| `fixtures/graphs.json` | the 54 graphs and 16 partners: ids, names, cells, bubble, host families, partners, labels |
| `fixtures/qqbar-routes.json` | route records of the 26 q q̄ graphs and 8 q q̄ partners (see provenance) |
| `fixtures/public-pins.json` | sha256 of the released result files used for calibration |
| `common.py` | repository-root discovery, pins, loaders |
| `derive.py` → `forms.json` | route 1: exact event-independent forms (with `exact.py`, `tensor.py`, `loopint.py`, `colour.py`, `graphs.py`) |
| `analyse.py` → `results.json` | values, pair sums, relations, colour fragments, exact zeros (with `kinematics.py`, `observable.py`) |
| `route2/` | route 2 and its comparison (`route2/results.json`) |
| `verify.py` | verifier with negative controls (standard library only) |
| `costs.json`, `provenance.json`, `manifest.json`, `run.sh` | costs, inputs and hashes (the producer's file hashes, with the release changes listed), file hashes, full rerun |
| `review/RECORD.md` | the independent review's conditions, how each is met, and what is not established |
| `review/independent-review.json` | the review record (private work paths removed) |
| `review/check4-partners.json`, `review/comparison-summary.json` | the reviewer's exact-value distances for the massless-72 partners, and the reviewer's comparison script rerun on this `results.json` |
| `catalogue-entry.json` | proposed catalogue rows for the dashboard steward |

## Reproduce

```
sh run.sh                 # route 1 + quick verification: about 1 minute, standard-library Python 3
sh run.sh --route2        # also route 2 (numpy): 6 single-thread processes, about 33 minutes
python3 -B verify.py --full
```

`verify.py` uses only the Python standard library. Its temporary files go to Python's `tempfile` directory; set `TMPDIR` to choose it. `results.json` was written with Python 3.14, which recomputes it bit for bit. Python 3.11 to 3.13 recompute it to 8.1e-15. On those versions the recomputation and `--full` are therefore held to the stated uncertainty, 2e-14; `verify.py` prints the tolerance it used. It checks:

- the release conditions: the stated uncertainty on every entry, the byte identity of the values with the producer's file, and the README wording (massless-72 decision, D032 ids);
- the pins and the manifest;
- the recomputation of `results.json` from `forms.json`;
- the pair relations and the calibration against the released partners;
- the exact zeros, the contour check and the stored route-2 agreement.

It also runs thirteen negative controls. Each must be detected by the check it names, and for the item it changes:

- a flipped ghost-loop sign (only that pair fails);
- a dropped longitudinal part (only that pair fails);
- r(ε) without its ε term (all 14 non-zero pairs fail);
- a stored value changed by 1e-12 (found at that entry);
- the non-beam monomials kept (the H253 gg graphs become non-zero);
- a Laurent coefficient changed by 1e-9;
- route-1 forms multiplied by (1 + ε/1000);
- a modified fixture (only that file fails the manifest);
- a halved `abs_uncertainty` (only that entry is reported);
- a missing top-level uncertainty statement;
- a value moved by one ulp (the producer's bytes are no longer reproduced);
- the producer's withdrawn binary64-floor wording put back (the README check reports it);
- a D032 table row without its id (only that row is reported).

## Costs

See [`costs.json`](costs.json), measured single-threaded.

**One-off (event independent):**

- route-1 forms of all 70 graphs: 11 s;
- Laurent series of all forms: 1.9 s;
- route 2: 118 CPU minutes for 54 graphs × 3 ε.

**Per event:** 0.15 s for all 70 graphs and the 4 scale/measure charts.

## Not covered

- **Totals.** No channel total and no gauge-invariant combination. The gluon-loop and ghost-loop values depend on the gauge, and the gg values also depend on the polarisation reference.
- **Route 2 scope.** Route 2 is done at one event, one scale and the raw measure. The other charts differ only by event-independent prefactors and by the Born overlaps, and those overlaps are calibrated separately.
- **Pole predictions.** None exists at graph level for the 22 self-energy graphs.
- **q q̄ route records.** The q q̄ n_l⁰ route records come from the generator's full q q̄ inventory, which is not in the repository. The 34 records used are shipped verbatim as a fixture (see `provenance.json`).
