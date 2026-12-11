# gg cross-line kernel: extensions and WP4 pilot

This directory holds the evidence for extending the cross-line (beam-collinear, dressed light-quark bubble) kernel to gg
numerators. The code lives in `src/two_loop/crossline/` and `src/bin/gg_crossline.rs`. Every value is produced in Rust.
`verify_e2e.py` only compares JSON files.

Every command that produced a file in `runs/` is listed in `runs/commands.sh` (sections 1–5).

## Conventions

The conventions are those of the released packages:
- bare HV scheme, Feynman gauge with ghosts, g = 1;
- prefactor 2i/(16π²);
- the observable is 2 Σ_pol B* M, folded through the colour R matrices with the weights g_k;
- orders ε^-4 .. ε^0 (the runs also keep ε^1, ε^2);
- the four charts are `event`, `mu2=1|raw`, `mu=mt` and `exp`.

Feynman rules:
- qqg vertex iγT;
- Htt vertex −i;
- three-gluon vertex f^{abc}[g(k−p) + cyclic], momenta incoming;
- fermion propagator −i(p̸+m)/D;
- gluon propagator ig/D.

The one-loop light-quark bubble is inserted on the dressed gluon line as

    i b' [ g/D^{1+ε} + k k / D^{2+ε} ],   b' = c(D) G(ε)/(16π²),   c = −2(D−2)/(D−1).

The ghost-loop and gluon-loop graphs of the same family share the host. They follow from the light-quark host by

    V[X] = (C_A/T_F) [ (c_g/c) V^metric + (c_L/c) V^long ]

with these coefficients:

| bubble | c_g | c_L |
|---|---|---|
| gluon | (6D−5)/(4(D−1)) | (7D−6)/(4(D−1)) |
| ghost | 1/(4(D−1)) | −(D−2)/(4(D−1)) |

## The four capabilities

### (a) Three-gluon vertex slot

`gg.rs` finds the 3g vertex in the host loop or on the tree side and builds it with f^{abc} colour, through `fabc` and `colour_weights`.

| check | result |
|---|---|
| V-b4: Born = −i × GgBorn | 8e-16 / 3e-15 |
| V-b2: Ward on the Born (ε_i → k_i) | 4e-14 / 1.6e-12 |
| V-b2 negative control: 3g sign flipped | 1.4e3 / 2.0e3 |

Each row gives two values: the archived 500 GeV event, then the 1 TeV event.

### (b) Polarisation sums in the opposite-beam reference

`ref_pols` builds the polarisation states. The physical sum −g + (k n + n k)/(k·n) uses n = the opposite beam.

| check | result |
|---|---|
| V-b1: orthogonality and completeness | 2e-16 |
| V-b3: reference independence (two references) | 5e-16 / 3e-15 |
| V-b3 negative control: s-channel dropped | 7.8 |

### (c) Non-Abelian longitudinal reduction

The step at the 3g vertex is k_d·V(d,u,e)ε = D_u ε + k_u (k_u·ε), with the permutation sign. It is followed by the abelian Ward identity on the top line, but only where the adjacent momenta satisfy a − b = k_in; elsewhere the insertion is kept. Pieces with the same propagator set are merged, and scaleless pieces vanish.

| check | result |
|---|---|
| V-c0: integrand identity at random loop momenta | 2.5e-15 / 2.9e-15 |
| V-c0 negative control: unvalidated second Ward step | 2e-3 / 3.7e-2 |
| V-c1: reduced vs unreduced evaluation, ν = 2+ε | 3.9e-11 / 1.0e-12 |
| V-c1: reduced vs unreduced evaluation, integer ν_d = 2 | 4.2e-11 / 1.1e-12 |

### (d) Second-order endpoint subtraction, t^(−2+Bε)

`secdec.rs` integrates by parts in up to two singular directions per sector. It uses the bivariate truncated Taylor type `T2`:

    ∫ t^e H = H(1)/(e+1) − H'(1)/((e+1)(e+2)) + ∫ t^{e+2} H''/((e+1)(e+2))

The first-order directions use the analogous one-term form. Directions beyond two fall back to S0/S1 subtraction, counted in `s1_subtraction_sectors`; this count is 0 on every WP4 and pilot piece.

Unit tests:
- `second_order`: a dressed massless triangle against its closed form, with one and two second-order directions, agrees to 3e-9;
- `subtraction_order_by_order`: each Laurent order checked separately.

Driver check V-d1 is run order by order at ε = −0.7, −0.3+0.05i and 0.1+0.05i, with npts n and 2n. At convergent ε the reference is the Ward-reduced (integrable) evaluation.

| check | result |
|---|---|
| order 2 at 0.1+0.05i | dev 3e-10 |
| orders 0, 1 at 0.1+0.05i (must not match) | dev ~5e2 |
| negative control: integrated terms dropped | 54 |
| negative control: first-order-only | refused |

## Second route

Route B is in `hyper.rs`. The dressed Feynman parameter is integrated in closed form:

    G0^{−γ} B(α, β+γ−α) ₂F₁(γ, α; β+γ; 1 − G1/G0 + i0)

This leaves a 1-D integral with analytic first-order endpoint subtraction. It applies when the route condition F0 ≥ 0 ≥ F1 holds. The w of the line that reaches 1 at the singular endpoint is eliminated, so endpoint cancellations become visible.

Route B checks:
- unit test `route_b_matches_route_a` on a massive triangle above threshold;
- V-a2 (Int part, A vs B): 1e-11 / 2e-12.

## Pilot: family H4669eae71a (WP4, route condition holds)

The family has three graphs:
- D0500: light-quark loop, native D2085;
- D0384: ghost loop;
- D0882: gluon loop.

It is evaluated at the archived 500 GeV event and at the 1 TeV event, on all four charts, at orders ε^-4..ε^2. Three methods were run:
- A-direct: sector decomposition of the unreduced longitudinal part, which needs the second-order subtraction;
- A-reduced: route A on the Ward-reduced pieces;
- B-reduced: route B on the Ward-reduced pieces.

Files:
- `runs/pilot-nominal.json`: K 32, ρ 0.12, npts 128, hnpts 128;
- `runs/pilot-highres.json`: K 48, ρ 0.15, npts 192, hnpts 192.

Agreement, as the maximum over graphs, charts, parts and orders, relative to the largest coefficient:

| | archived | 1 TeV |
|---|---|---|
| A-direct vs B-reduced (nominal) | 2.7e-9 | 5.3e-10 |
| A-reduced vs B-reduced (nominal) | 3.8e-10 | 5.3e-10 |
| A-direct vs B-reduced (high-res) | 2.5e-10 | 5.0e-11 |
| nominal vs high-res | ≤ 2.5e-9 | ≤ 2.5e-9 |

The ε^-4 and ε^-3 coefficients are zero to 1e-23. The leading pole is ε^-2.

### End-to-end control against released values

The same code rebuilds 8 released ghost-loop and gluon-loop graphs of 4 families from their light-quark partners:

| light-quark partner | released graphs |
|---|---|
| D0071 | D0240, D0503 |
| D0074 | D0245, D0512 |
| D0070 | D0241, D0504 |
| D0075 | D0244, D0511 |

They are compared with `benchmarks/massless-host-bubble-insertions/results.json` on both events and all four charts (`runs/e2e-*-*-*.json`, `runs/e2e-comparison.json`). The worst deviation is 3.1e-8 of the largest coefficient.

## Uncertainty

The quoted values carry about 1e-8 relative to the largest coefficient of each graph and chart. This is the worst of:
- the end-to-end control: 3.1e-8;
- the nominal vs high-res difference: 2.5e-9;
- the A vs B difference: 2.7e-9.

## Cost

All times are single-thread on itphlies.

| | archived | 1 TeV |
|---|---|---|
| setup | 0.13 s | 0.13 s |
| A-direct | 4.3 s | 4.6 s |
| A-reduced | 3.4 s | 3.4 s |
| B-reduced | 0.25 s | 0.14 s |

At high resolution, A-direct takes 15 s and B-reduced 0.5 s.

Each run covers one family: three graphs, four charts and the full ε range.

## Beyond the pilot: every n_l^1 host of WP4 and of the gg part of WP5

Each WP4 and WP5 gg family has light-quark graphs (n_l^1 hosts), and each host also gives the ghost-loop and gluon-loop graph through the bubble relation. WP4 has 24 hosts in 16 families (72 graphs). The gg part of WP5 has 28 hosts in 28 families (84 graphs).

Three runs cover them (sections 5–7 of `runs/commands.sh`):
- `runs/scan-WP4.json`, `runs/scan-WP5.json`: which methods run on each host and what they cost, at low resolution on the archived event.
- `runs/identity-WP4.json`, `runs/identity-WP5-part{1,2}.json`: on every reducible host, both events:
  - the integrand identity of the Ward reduction (V-c0);
  - direct (second-order subtraction) against reduced at fixed ε = −0.3+0.05i and 0.1+0.05i, with npts n and 2n.
- `runs/box-D0466-*.json`, `runs/box-D0159-*.json`: a resolution ladder on two WP5 boxes, with (K, npts) = (8, 32), (8, 48), (8, 64), (16, 48).

The reduction applies on 40 of the 52 hosts. On all 40, on both events (80 host-event pairs), V-c0 holds to ≤ 8.6e-13. The negative control (remainder dropped) gives ≥ 3.9e-5 on every pair, and 66 of the 80 pairs exceed 1e-3.

### WP4: ready

The extensions handle every WP4 host. Route A runs on all 24. On the 16 hosts where A-direct applies, direct and reduced agree at fixed ε (npts 128):
- 3.8e-14 at ε = −0.3+0.05i;
- 8.5e-9 at ε = 0.1+0.05i, where only the second-order subtraction makes the direct integrand integrable.

Methods available, by cross family:

| cross family | families / hosts / graphs | metric part | longitudinal part |
|---|---|---|---|
| X4669eae71a (pilot) | 4 / 4 / 12 | A, B | A-direct, A-reduced, B-reduced |
| X943a7fd494 | 4 / 8 / 24 | A, B | A-reduced, B-reduced (A-direct needs order 3: refused) |
| Xa4b01b253d | 4 / 8 / 24 | A only (route condition fails, Ĝ0(0) = 0) | A-direct, A-reduced, B-reduced |
| X1ac46373a4 | 4 / 4 / 12 | A only (route condition fails, Ĝ0(0) < 0) | A-direct, A-reduced |

No sector needs the S1 fallback.

### WP5 (gg, boxes): not ready

1. **Route A does not converge on 4-propagator pieces.** At fixed ε, the direct box longitudinal part disagrees with the reduced pieces by 0.03 to 1.0, relative, on all 8 hosts where both exist, at npts 32 and 64. The reduced pieces are 3- and 2-propagator integrals; the integrands agree to 1e-14. The direct values change by orders of magnitude with npts. For example, D0466 (native D2051) at ε = −0.3+0.05i gives:
   - direct: −2.5e3 − 2.6e2 i at npts 32, then 1.9e3 − 6.0e3 i at npts 64;
   - reduced: −0.171 − 0.521 i, then −0.172 − 0.522 i.

   The box metric part, which is always a 4-propagator piece, does not converge for D0466: its ε^0 coefficient is −4.1e-3, 8.2e-3 and 1.7e-2 at npts 32, 48 and 64. For D0159 it is stable to 1e-6 between npts 48 and 64, but no independent check exists.

   The diagnostics show no failure of the contour (Im F ≤ 0, min |F|/scale = 0.26 on the sample points). The cause is not identified. A plausible candidate is a zero of F inside a boundary face where the deformation vanishes; this is a hypothesis, not tested.
2. **No second route for any box.** Route B handles only 2–3 propagators.
3. **Two 3g vertices.** In 12 hosts (X4a2ee4496e, X4d7f8148ea, Xf4a1339106) the reduction is not implemented, so only A-direct is available. In the 4 Xf4a1339106 hosts (12 graphs) A-direct also needs subtraction order 3, so there is no method at all for their longitudinal part.
4. **K.** K = 8 on the ε circle aliases the large ε^1 and ε^2 box coefficients into the poles. K = 16 removes the spurious ε^-4 and ε^-3 terms (down to ~1e-10), so production needs K ≥ 16, and the pilot used 32.

## Projection (estimate)

### Remaining WP4: 15 families, 23 hosts, 69 graphs

**Estimate: about 1–2 CPU-h, under 30 min wall on 4 cores.**

Basis:
- The pilot family cost 16.3 s at nominal resolution and 54.2 s at high resolution, covering three methods, two events and all charts: 70 s per host.
- `scan-WP4.json` shows the other hosts costing 0.5–2.5 times the pilot host at equal settings.
- So 23 hosts × 70 s × ≤ 2.5 ≈ 1.1 CPU-h, plus ≈ 0.5 CPU-h for per-host checks (V-c1 and V-d1, about 40 s per event).

Expected accuracy is about 1e-8 relative to the largest coefficient, as in the pilot. A two-route check covers the metric part of 36 graphs and the longitudinal part of all 72. The metric part of the other 36 graphs (Xa4b01b253d and X1ac46373a4) has route A only; its error estimate is resolution and ε-circle variation.

The bubble relation's shared-host condition was verified on the pilot and on the 4 end-to-end families. The `graph` command checks it per family.

### gg part of WP5: 28 families, 28 hosts, 84 graphs

**Estimate: blocked; no value can be produced with this kernel as it stands.**

Two things are needed first:
- a box integration that converges (blocker 1 above);
- for 12 graphs, the reduction for two 3g vertices or a third-order subtraction (blocker 3).

If the integrator is fixed without changing its cost, the measured box cost scales as roughly K · npts^3.3 (D0159: 52 s at npts 32, 466 s at npts 64, K 8, two parts, one event). At pilot resolution (K 32, npts 128) that gives about 5 CPU-h per host and event, so 28 × 2 × 5 ≈ 280 CPU-h before high-resolution runs. This is an extrapolation from 2 hosts, not a measurement. In practice the box route needs a different integrator, such as a lattice or QMC rule or an adaptive one, with its own cost model.

## Limits and unmet items

- **WP5 boxes cannot be computed yet.** See blockers 1–4 above.
- **No second route on part of WP4.** The metric part of 36 WP4 graphs (Xa4b01b253d, X1ac46373a4) has no second route; route B's condition fails there.
- **One-loop library cross-check not run.** oneloopmaster pins Symbolica d0424f9, while this crate uses 4b15efe, so it cannot be linked into the same binary. The integer-power control (V-c1) therefore uses route A against route B and the end-to-end check against released values, not ninjars, oneloopmaster, TIRust or COLLIER.
- **Route B scope.** Route B handles only 2- and 3-propagator pieces, and only families where the route condition holds.
- **Ward reduction scope.** The reduction needs exactly one 3g vertex, with the dressed line between the top line and the 3g vertex, plus the undressed internal leg and the beam leg. Other topologies keep the unreduced longitudinal part (A-direct).
- **A-direct subtraction depth.** A-direct needs subtraction order ≤ 2. In the X943a7fd494 families the unreduced longitudinal part has t^(−3−4ε) and is refused. The reduced form exists there.
- **Node maps.** Power node maps are unstable on massive threshold sectors, so production uses the quintic map.
- **Gauge parameter.** Gauge-parameter independence is not tested; everything is in Feynman gauge.
