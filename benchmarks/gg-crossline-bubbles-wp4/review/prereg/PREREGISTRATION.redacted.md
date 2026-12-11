<!-- Mechanical public copy. Source sha256 edfb1d8ba059948688be49e574ee0b25718b1dbaa9435606fa5ef866e6c26a18; every line passed through the redaction rule in fixtures/pins.json (redaction_rule). Nothing else changed. -->
# Pre-registration: independent review of gg WP4 cross-line production (72 graphs)

Written 2026-12-11, before any independent value was computed. Nothing in this file is changed after the
first value exists. Its sha256 is recorded in `prereg/PREREGISTRATION.sha256`, and in the final record.

Subject:
- record: `milestones/gg-wp4-crossline-production.json`, sha256 863d6d59…, producer the producer;
- branch `t3/gg-crossline-kernel-extensions`, head fe34df3;
- production binary a266842, sha256 e87a1fa6….

The producer outputs are read from my own clone, which was fetched from the producer's worktree path and checked out at fe34df3. I never wrote, built or ran anything in the producer worktree.

## 0. Independence

- **Producer to reviewer.**
  - At fe34df3, `git grep` over `src/` and the two benchmark directories finds no reference to my WP3 or bub54 directories or modules (`<private directory>`, `<private directory>`, `integA`, `numA`, `graphsA`, `integ_x0`, `ggcore`, `bubble_coeffs`).
  - The production is Rust: `src/two_loop/crossline/*` and `src/bin/gg_crossline.rs`.
  - Its Python files plan runs and compare JSON files only.
- **Reviewer to producer.** My review code imports and reads no producer file.
  - It consists of:
    - my own WP3 Python modules, copied unchanged with sha256 in `code/FROM-WP3.sha256`;
    - new modules written for this review: the three-gluon-vertex numerator, route C, the drivers and the comparisons.
  - It reads only:
    - public files from origin/main eaeae84 (git archive in `public/`);
    - the grouped plan (`graph-plan.tsv`, `WP4.ids` sha 8662dc9b…, `hosts.jsonl`);
    - the scoping native routes (`native-five.json.gz`).
  - Producer outputs (run JSONs) are read only by the comparison scripts, after my values exist.
- **Common mode.** Both sides depend on:
  - the graph definitions (native routes plus the grouped plan);
  - the public conventions (event files, Born, charts);
  - the bubble relation for the ghost and gluon partners.

  Mitigations:
  - my host strings come from my own walk of the native route (WP3 `graphsA.host_string`);
  - the relation coefficients come from my own sympy derivation (WP3 `bubble_coeffs.py`, re-run here);
  - the event momenta are compared in C5.
- **Method.** Route C is mine:
  - the top (collinear) Feynman parameter is integrated in closed form, giving B × ₂F₁;
  - the remaining 1-D integral is done by a double-exponential rule with a contour deformation in the dressed/undressed split variable;
  - soft endpoints are done by an exact series from the ₂F₁ connection formula;
  - Laurent coefficients come from my own ε circle.

  It is neither the producer's route A (sector decomposition with first- and second-order subtraction) nor route B (closed form in the dressed parameter). No Ward reduction is used: the full, unreduced longitudinal numerator is integrated.
- pySecDec is not installed on this host, and nothing is installed for this review.

## 1. Criteria

### C1 Inventory
- **(a)** The 72 graphs in the record must equal, as a set, the 72 ids of `WP4.ids` (sha 8662dc9b…, the plan's WP4 package).
  - Names, fixed families, cross families, bubbles and light-quark host partners must match `graph-plan.tsv`.
  - The 24 light-quark hosts must parse, in my host walk, as one ggg loop vertex with one beam, one loop top, one dressed and one undressed gluon.
  - PASS = exact equality.
- **(b)** No double counting. None of the 72 native ids, or their (cell, name) pairs, may carry values in any public package at origin/main eaeae84: the catalogue entries, `dashboard/catalogue.json`, and `results.json` or values files that name graph ids.
  - PASS = zero hits. Any hit is a finding, listed by graph.
- **(c)** From `dashboard/data.json` at f4d00ab, state the status of each of the 72: not started, partial or complete. Report the counts. This is informational, with no pass rule.

### C2 Independent values (stratified sample)
- **Core sample.** 8 hosts, 24 graphs, at both events (archived 500 GeV and authors1tev), in all four charts, for the graph, metric and longitudinal parts, at orders ε^-4..ε^0, for all three bubbles:
  - two-route: D0472 (X4669eae71a, Hb38c4945c5, the largest two-route u of 3.9e-7) and D0458 (X943a7fd494, Hf3ce690a23): 6 graphs;
  - single-route metric: D0463 (Xa4b01b253d, Ha4b01b253d, the largest single-route-metric u) and D0497 (H5fe52ddc85): 6 graphs;
  - single-route on both parts: D0470 (H823ff6b597, u 1.3e-3), D0478, D0498 and D0506. These are all 4 X1ac46373a4 hosts, 12 graphs.
- **Extension.** Run only if the core costs < 5 CPU-h, in this order: D0500 (pilot), D0491, D0486, D0504. Every extension result is reported, whatever its outcome.
- **Quantity.**
  - The complex coefficient of 2 Σ B* M_G, with Re = two_re and Im = two_im of the producer file, for full colour.
  - The producer's primary value is `methods["A-reduced"].values` of `<host>-highres.json`.
  - Per (graph, event, chart, part), S = max over orders ε^-4..ε^0 of |producer coefficient|.
  - d = max over orders of |mine − producer| / S.
- **My uncertainty, u_C.** Per (graph, event, chart, part), the same relative measure between two settings of my own:
  - nominal: ρ = 0.10, K = 32, double-exponential level L;
  - variation: ρ = 0.07, K = 24, level L+1, with a different deformation scale.

  The floor is 1e-12.
- **Pass rule per graph.** d_max is the maximum over events, charts, parts and orders, and u_LL is the producer's quoted uncertainty for that graph.
  - **PASS** if d_max ≤ T = 3 (u_LL + u_C) + 1e-10.
  - **CONSISTENT-UNDERSTATED** if T < d_max ≤ 1e-6. The values agree, but the quoted uncertainty is too small. This leads to release-with-label, with the uncertainty raised to d_max.
  - **FAIL** if d_max > max(T, 1e-6), or if there is any sign or overall-factor mismatch (for example mine ≈ −producer, or a constant ratio ≠ 1).
- **Internal validation of route C**, before production; failure means route C is not used:
  - **V1.** At fixed ε = −0.3 and −0.3+0.05i, where the 2-D Feynman-parameter integral converges absolutely, route C must agree with my WP3 sector-decomposition integrator (integA, no subtraction) on the same numerator tables, metric part, for one host of each cross family, to ≤ 1e-7 relative.
  - **V2.** Route C at the two settings: u_C ≤ 1e-8 relative on the sample. Otherwise raise the level, and report.

### C3 Overall sign (three-gluon vertex orientation)
Every WP4 host has its ggg vertex inside the loop. For each sampled graph:
- **(a) Born-calibrated ggg sign.**
  - Rebuild the s-channel Born diagrams with the same vertex function my loop numerator uses. They must equal the public `kin.born_terms` s-channel terms to ≤ 1e-12, relative per helicity.
  - The full Born, assembled with my vertex, must satisfy the Ward identity (e1 → p1, and e2 → p2) to ≤ 1e-10 of the sum of |diagram| magnitudes.
  - Negative control: the flipped vertex sign must break the Ward identity by > 1e-3.
- **(b) Leg relabelling.** Build the host numerator tables with the ggg legs in two other orders:
  - a cyclic one;
  - an odd permutation with the f sign flipped.

  Both must reproduce the original tables to ≤ 1e-12 relative.
- **(c) Value sign.** The sign of my independent leading pole, and of every order, must agree with the producer (part of C2).

Reported per graph: (a) is per event, (b) per host and part, (c) per graph. For unsampled graphs the sign is inferred, because they use the same vertex code path. This is stated as an inference.

### C4 Uncertainty honesty
- **λ and resolution.**
  - From the producer files (`lam-compare.txt`, `*-lam4*.json`, `*-lam12.json`, nominal vs highres), recompute for each host with λ data the maximum spread, using the producer's own measure.
  - Check that the quoted u ≥ that spread, and ≥ |nominal − highres|.
  - FINDING if not.
- **Single-route graphs.** For each sampled single-route graph, C2 compares the producer value with an independent route. Report d_max / u_LL.
- **D0470.** The 1.3e-3 is called "conservative" iff d_max(D0470, D0358, D0842) ≤ 1.3e-3, with my u_C ≤ 1e-6. Report the ratio u_LL / d_max.
- **Any other graph needing a label.** That is:
  - every sampled graph with CONSISTENT-UNDERSTATED or worse;
  - every unsampled graph in a cross family with such a host. These get a label with the uncertainty raised to max(u_LL, the largest d_max observed in that cross family).

### C5 Conventions
- **(a) Events.** The producer's event momenta and masses must match my public event definitions (`common.events()`, the public fixtures at eaeae84) to ≤ 1e-12 GeV.
- **(b) Charts.** From the producer files, for all 72 graphs, both events, all parts and orders:
  - `mu=mt|*` = exp(2 ln m_t² ε) × `mu2=1|*`;
  - `*|exp` = exp(2 γ_E ε) × `*|raw`.

  Both must hold to ≤ 1e-12 relative to S. This tests the chart definitions against the public packages: l = 2 ln μ² + 2 γ_E for a two-loop quantity.
- **(c) Normalisation.** My values use the released-package normalisation:
  - 2 Σ B* M;
  - prefactor 2 i c G / (16π²)² × Π i × tree;
  - HV, Feynman gauge, g = 1;
  - opposite-beam polarisation reference.

  C2 agreement tests it. The relation coefficients (c_g, c_L) stated by the producer must equal my sympy derivation exactly. The producer's ghost and gluon values must follow from its light-quark metric and longitudinal parts by the relation, to ≤ 1e-12 relative to S, for all 72.

### C6 Release table (all 72)
- **Sampled graphs:**
  - PASS → release;
  - CONSISTENT-UNDERSTATED → release-with-label, with the raised uncertainty;
  - FAIL → withhold.

  D0470, D0358 and D0842 are released with the label of their 1.3e-3 uncertainty, if they pass.
- **Unsampled graphs.**
  - If all sampled hosts of their cross family PASS:
    - two-route families (X4669eae71a, X943a7fd494) → release;
    - single-route families (Xa4b01b253d, X1ac46373a4) → release-with-label: "metric part [and longitudinal part] single-route in production; cross family validated by an independent route on sampled hosts …; this graph not independently recomputed".
  - If a sampled host of the cross family FAILs → withhold, unless the extension sample of that family resolves it as host-specific. Even then the label states it.
- Any C1 double count → withhold that graph.
- Any C3 sign failure → withhold all graphs that share the failing code path.
- Any C5 failure → withhold the affected scope.

## 2. Budget and hygiene

- Cap 10 CPU-h from getrusage(RUSAGE_CHILDREN), with a receipt per run.
- `taskset -c 0-7`; RAYON_NUM_THREADS = OMP_NUM_THREADS = 8. Python workers are single-threaded, with ≤ 8 concurrent.
- `python -B`, and `python -I` for ancillary files.
- No deletions; new files only.
- No Cargo build is planned. If one is needed: CARGO_TARGET_DIR under `<private path>`.
- Symbolica is not used.
- Nothing is written in the producer worktree, P's git state, the dashboard or the board. No message is sent to the producer.
