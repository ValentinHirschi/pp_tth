# g g → t t̄ H at two loops, n_l⁰: one-loop products, stage 2 (36 triangle × current graphs and the six bubble × soft-box current graphs)

This package gives per-graph values for **42 two-loop graphs of g g → t t̄ H** with no closed quark loop (n_l⁰). Each graph is a product of two one-loop subgraphs: a massless gauge loop and a one-loop open-top current. It is the second stage of the gg n_l⁰ family `one-loop-products`; the first stage is [`../gg-pure-gauge-factorised53`](../gg-pure-gauge-factorised53/README.md).

The graphs come in two blocks:

- **Block `triangle_x_current`: the 36 triangle × current graphs.** A massless ghost or gluon triangle (or, for three graphs, a gluon triangle sharing a four-gluon vertex with the top loop) times a one-loop open-top current.
- **Block `bubble_x_soft_box_current`: the six graphs D0313, D0314, D0697, D0698, D1805 and D1806.** A massless bubble times the soft abelian-box current (top words `ta~G~H~atb`, `ta~H~G~atb`). The first stage withheld them; they are released here as a separate block.

Each value is f_G = Σ over the 16 helicities and the SU(3) colours (summed, not averaged) of B* M_G, in GeV⁻². Values are given for:

- two events: the archived 500 GeV point and the authors' 1 TeV point (**m_t = 175 GeV**);
- two scales: μ² = m_t² and μ² = 1 GeV²;
- two gluon-polarisation references: the opposite beam and the outgoing top momentum;
- the raw and the exp(2γ_E ε) measure;
- orders ε⁻⁴…ε¹.

For every graph and event the package gives the central value (route A everywhere), its uncertainty u and the label from the independent review's release table: **48 graph-events released, 36 released with a label, 0 withheld**.

**This is a gauge-dependent and polarisation-reference-dependent subset of one channel.** Every value is a bare HV, Feynman-gauge single-graph building block. No sum of these values is physical, and none may be added to a channel total or to another released set.

- **Values:** [`fixtures/values.json.gz`](fixtures/values.json.gz).
- **Labels:** [`fixtures/release-table.json`](fixtures/release-table.json): one entry per graph and event.
- **Checks:** [`verify.py`](verify.py), standard library only; its record is [`results.json`](results.json).

## Read this first

1. **Gauge and reference dependence; bare.** The values depend on the gauge and on the gluon polarisation reference. They include no renormalisation, no LSZ factors and no IR subtraction.

2. **u is a route-agreement uncertainty.** The producer computed every graph by two routes with no shared code for any factor:
   - route A, the first-stage engine (central);
   - route B, the producer's own new code.

   For each value,
   - u = max(2 |a_A|, ε_ind × max over orders |f_G|);
   - a_A is route A's internal allowance (not a bound);
   - ε_ind = max |A − B| / max |f_G| per graph and event.

   So **|A − B| ≤ u holds by construction: u cannot fail against route B.** The support that does not come from route B is the following:
   - **The reviewer's low-order library values.** The reviewer built its own open-top currents through ε⁰ with **NinjaRS**, cross-checked them with **TIRust** and **COLLIER**, and recombined them into graph values. At the graph orders that the currents' ε⁻¹ and ε⁰ fix (ε⁻³ and ε⁻²), they reproduce central route A to ≤ 1.1e-11 of the graph maximum for every non-soft graph. Over all orders (with the current orders above ε⁰ taken from route B) they agree with A to ≤ 1.2 u, except for `tn~H~ntb` at 500 GeV (item 5).
   - **The third value.** The quark-channel independent soft-box current, contracted with the producer's gauge side, gives a third value T for the soft-word graphs and the six. |A − T| ≤ 0.087 u for the six soft-word graphs of the 36, and ≤ 0.36 u for the six.

   **oneloopmaster** provided the scalar masters for NinjaRS and TIRust, and the master check B6 (where it reaches: through ε⁰, B0 through ε¹). No library reaches the current orders ε¹…ε³ that graph orders ε⁰ and ε¹ need. Those orders rest on route A against route B only.

3. **At 1 TeV the non-soft u is conservative for route A and is set by route B's error.**
   - Three one-loop libraries, NinjaRS, TIRust and COLLIER (COLLIER with its own masters), agree with one another to ≤ 6e-14 on the 1 TeV currents.
   - They agree with route A to about 1e-13 at the orders they reach (graph orders fixed by the currents through ε⁰).
   - Route B's stored 1 TeV currents differ from them by 5e-11…2e-8 at ε⁻¹/ε⁰.

   So at 1 TeV route A is the more accurate route for the non-soft words, and its u (through ε_ind) measures route B's error, not route A's.

4. **The 1 TeV soft words: route A stays central; route B is only SUPPLEMENTARY.** This covers D0154, D0155, D0158, D0159, D0737 and D0738 (and, as the review's labels require, the six).
   - At 1 TeV route A's u is precision-limited and large: up to 1.6e-2 of the graph maximum (D0159), and up to 3.5e-4 for the six.
   - Route B agrees with the third value and with the reviewer to ≤ 6e-7.
   - **Route B is shipped next to route A only as a clearly labelled SUPPLEMENTARY value** (`supplementary_route_B` in the values file; table below). It is never central. Making it central would be a post-data change and needs a reviewed protocol amendment before any release.

5. **Not independently resolved.**
   - **The figure-eight graphs D0906, D0911 and D0916** (both events): the review evaluated no factor of them (open D-dimensional four-gluon legs). Their u rests on route A against route B only.
   - **`tn~H~ntb` at 500 GeV, graphs D0092, D0093 and D0543:** the review's libraries spread by 3.5e-10 on this word (COLLIER against NinjaRS/TIRust). The published u (8.5e-12…3.4e-11 of the graph maximum) is therefore supported by route A against route B only. The reviewer's hybrid sits up to 14 u from route A there, within its own resolution.

   Both groups carry the label **"not independently resolved"** in the release table.

6. **Post-data protocol changes (C5–C9).** The producer wrote its protocol before any value and appended every change. Five changes came after seeing data (details in [Disclosures](#disclosures)):
   - **C8** applies to the 1 TeV box-current graphs (`tn~H~ntb`, `tm~H~mtb`: D0092, D0093, D0543, D0906): route B recomputed them with a different deformation cap.
   - **C9 (N 120)** applies to the 500 GeV soft-word graphs (D0154, D0155, D0158, D0159, D0737, D0738) and the six: route B recomputed them with N 120 soft currents.

   Both moved route B toward the review's library values. The review found that with the frozen route-B values and variations the A-vs-B criterion passes 576/576 as well: the changes did not create the pass.

7. **Calibration misses (as the review confirmed them):**
   - B3: route B vs the first-stage graphs at 1 TeV;
   - B4: route B vs the public light-quark soft graphs;
   - B5: the soft currents vs the public independent q q̄ values;
   - B6: the soft scalar boxes vs oneloopmaster;
   - F: the repaired (m, m) kernel, validated to 1.1e-12 instead of 1e-12.

   See [Disclosures](#disclosures).

8. **m_t at 1 TeV.** The 1 TeV point uses **m_t = 175 GeV**, not the 173.3 GeV that the producer's protocol text gives for it. Every 1 TeV value was computed with m_t = 175 GeV, m_H = 125 GeV. The archived 500 GeV point has m_t = 173.3 GeV. [`fixtures/events.json`](fixtures/events.json) says so. Check `mu_scaling` holds to 3.1e-12 with m_t = 175 GeV and fails by 7.4e-3 with 173.3 (control `wrong_mt_at_1TeV`).

## Observable and conventions

- **f_G:** Σ over the 16 helicities and the SU(3) colours (summed, not averaged) of B* M_G, in GeV⁻². B is the tree g g → t t̄ H amplitude and M_G the two-loop graph G.
  - `complex` = [Re f_G, Im f_G];
  - `2Re` = 2 Re f_G and `2Im` = 2 Im f_G, exactly twice the complex parts (checked).
- **Scheme:** bare 't Hooft–Veltman, D = 4 − 2ε. Feynman gauge with Faddeev–Popov ghosts; a closed ghost loop carries −1.
- **Rules and couplings:** Peskin–Schroeder rules, g_s = |g_Htt| = 1, i M = Σ diagrams. Each graph carries its native weight (loop signs, 1/Aut G).
- **Measure:**
  - raw: each loop (i/16π²)(μ²)^ε d^Dk/(iπ^{D/2}), with +i0;
  - exp: exp(2γ_E ε) × the whole raw two-loop series.
- **Keys:** `graphs[].events.<event>.configs.<mu>|<reference>.<measure>`.
  - event: `archived` (500 GeV) or `1TeV`;
  - mu: `mt` (μ² = m_t²) or `1` (μ² = 1 GeV²);
  - reference: `helicity` (opposite beam) or `helicity_ref_top` (outgoing top momentum);
  - measure: `raw` or `exp`.
- **Per value:** `complex`, `2Re`, `2Im`, `u`, `2u`, `a_A`, `max_abs_f`, each over the orders ε⁻⁴…ε¹. Per graph and event: `eps_ind` and `leading_order`.
- **Graph ids:** 32-hex stable native ids. The five-flavour names (D0nnn) are labels only.
- **Relative measures:** "relative to the graph maximum" means |difference| / max over orders of |f_G| in the same configuration and measure.

## The 42 graphs and their labels

The release table ([`fixtures/release-table.json`](fixtures/release-table.json)) is the review's table entry by entry. Each entry keeps the review's labels verbatim (`labels_review`) and adds the labels this release adds for the review's fixes (`labels_release_steward`). Two labels hold for every value: the bare-building-block label and the route-agreement label of item 2.

In the table below, "lead" is the graph's leading order; it is the same at both events. "labelled" means release with label. u/max is the largest u relative to the graph maximum over configurations, measures and orders.

| graph | gauge loop | top word | lead | u/max 500 GeV | 500 GeV | u/max 1 TeV | 1 TeV |
|---|---|---|---:|---:|---|---:|---|
| D0092 | ghost | `tn~H~ntb` | ε^-1 | 8.5e-12 | labelled | 4.9e-08 | labelled |
| D0093 | ghost | `tn~H~ntb` | ε^-1 | 8.8e-12 | labelled | 2.4e-08 | labelled |
| D0094 | ghost | `tH-n~ntb` | ε^-2 | 7.2e-12 | release | 1.8e-09 | release |
| D0095 | ghost | `tH-n~ntb` | ε^-2 | 4.6e-12 | release | 2.5e-09 | release |
| D0096 | ghost | `tn~n-Htb` | ε^-2 | 5.0e-12 | release | 6.1e-10 | release |
| D0097 | ghost | `tn~n-Htb` | ε^-2 | 5.7e-12 | release | 1.2e-09 | release |
| D0154 | ghost | `ta~G~H~atb` | ε^-2 | 4.6e-06 | labelled | 7.7e-04 | labelled |
| D0155 | ghost | `ta~H~G~atb` | ε^-2 | 4.0e-06 | labelled | 4.6e-04 | labelled |
| D0156 | ghost | `ta~H~a-Gtb` | ε^-2 | 4.5e-12 | release | 9.0e-11 | release |
| D0157 | ghost | `tG-a~H~atb` | ε^-2 | 4.8e-12 | release | 2.3e-11 | release |
| D0158 | ghost | `ta~G~H~atb` | ε^-2 | 4.6e-06 | labelled | 1.3e-03 | labelled |
| D0159 | ghost | `ta~H~G~atb` | ε^-2 | 1.2e-05 | labelled | 1.6e-02 | labelled |
| D0160 | ghost | `ta~H~a-Gtb` | ε^-2 | 4.3e-12 | release | 3.4e-11 | release |
| D0161 | ghost | `tG-a~H~atb` | ε^-2 | 4.4e-12 | release | 1.5e-11 | release |
| D0165 | ghost | `tH-a~G~atb` | ε^-2 | 2.2e-12 | release | 2.4e-09 | release |
| D0166 | ghost | `tH-a~a-Gtb` | ε^-2 | 5.0e-12 | release | 2.2e-11 | release |
| D0170 | ghost | `tH-a~G~atb` | ε^-2 | 2.5e-12 | release | 2.1e-09 | release |
| D0171 | ghost | `tH-a~a-Gtb` | ε^-2 | 2.8e-12 | release | 1.8e-11 | release |
| D0173 | ghost | `ta~G~a-Htb` | ε^-2 | 2.3e-12 | release | 1.4e-09 | release |
| D0174 | ghost | `tG-a~a-Htb` | ε^-2 | 5.0e-12 | release | 2.4e-11 | release |
| D0176 | ghost | `ta~G~a-Htb` | ε^-2 | 2.3e-12 | release | 2.0e-09 | release |
| D0177 | ghost | `tG-a~a-Htb` | ε^-2 | 1.6e-12 | release | 2.3e-11 | release |
| D0543 | gluon | `tn~H~ntb` | ε^-2 | 3.4e-11 | labelled | 3.9e-08 | labelled |
| D0557 | gluon | `tH-n~ntb` | ε^-3 | 1.2e-10 | release | 2.6e-09 | release |
| D0571 | gluon | `tn~n-Htb` | ε^-3 | 1.2e-10 | release | 5.7e-10 | release |
| D0737 | gluon | `ta~G~H~atb` | ε^-3 | 1.7e-05 | labelled | 2.4e-03 | labelled |
| D0738 | gluon | `ta~H~G~atb` | ε^-3 | 2.8e-05 | labelled | 2.2e-03 | labelled |
| D0741 | gluon | `ta~H~a-Gtb` | ε^-3 | 7.0e-11 | release | 1.2e-10 | release |
| D0744 | gluon | `tG-a~H~atb` | ε^-3 | 7.3e-11 | release | 5.6e-11 | release |
| D0768 | gluon | `tH-a~G~atb` | ε^-3 | 4.3e-11 | release | 2.7e-09 | release |
| D0773 | gluon | `tH-a~a-Gtb` | ε^-3 | 2.6e-11 | release | 7.7e-11 | release |
| D0796 | gluon | `ta~G~a-Htb` | ε^-3 | 3.9e-11 | release | 2.6e-09 | release |
| D0799 | gluon | `tG-a~a-Htb` | ε^-3 | 2.2e-11 | release | 8.6e-11 | release |
| D0906 | gluon (figure eight) | `tm~H~mtb` | ε^-2 | 6.3e-12 | labelled | 5.7e-08 | labelled |
| D0911 | gluon (figure eight) | `tH-m~mtb` | ε^-2 | 4.0e-12 | labelled | 1.3e-10 | labelled |
| D0916 | gluon (figure eight) | `tm~m-Htb` | ε^-2 | 7.3e-12 | labelled | 5.0e-11 | labelled |
| D0313 | ghost bubble | `ta~G~H~atb` | ε^-2 | 1.2e-06 | labelled | 3.5e-04 | labelled |
| D0314 | ghost bubble | `ta~H~G~atb` | ε^-2 | 2.0e-06 | labelled | 3.2e-04 | labelled |
| D0697 | gluon bubble | `ta~G~H~atb` | ε^-2 | 1.3e-06 | labelled | 2.9e-04 | labelled |
| D0698 | gluon bubble | `ta~H~G~atb` | ε^-2 | 2.2e-06 | labelled | 2.2e-04 | labelled |
| D1805 | s-channel four-gluon bubble | `ta~G~H~atb` | ε^-2 | 1.0e-05 | labelled | 1.6e-04 | labelled |
| D1806 | s-channel four-gluon bubble | `ta~H~G~atb` | ε^-2 | 1.4e-05 | labelled | 1.4e-04 | labelled |

**Why each labelled entry is labelled** (the review's labels, plus this release's):

| graphs and event | label |
|---|---|
| D0154, D0155, D0158, D0159, D0737, D0738 at 1 TeV | route-A precision-limited u (dominated by 2 a_A); route B only SUPPLEMENTARY |
| D0154, D0155, D0158, D0159, D0737, D0738 at 500 GeV | route-B second value from post-data C9 (N 120 soft currents); a_B = \|N120 − N90\| |
| D0092, D0093, D0543, D0906 at 1 TeV | route-B second value from post-data C8 (cap 0.75, N 80); frozen B3 failure on record; D0906 also: a_B incomplete (C6) |
| D0092, D0093, D0543 at 500 GeV | **not independently resolved**: u supported by A-vs-B only; the review's libraries resolve this word to ~3e-10 |
| D0906, D0911, D0916, both events | **not independently resolved**: no reviewer factor evaluation (figure-eight factor not reached) |
| the six, both events | separate block; criterion D; u set by the native soft-box quadrature (\|A − T\| ≤ 0.36 u); route-B second value uses post-data C9 at 500 GeV; at 1 TeV route B only SUPPLEMENTARY; D1805/D1806 vanish identically at the opposite-beam reference |

D1805 and D1806 vanish at the opposite-beam reference: route B gives identically zero there and route A ~1e-39 GeV⁻². The producer's signed comparison file, and so this package, carries them as exact zeros, marked `exact_zero`.

## Values: ε⁰, archived event, μ² = m_t², raw measure

The table gives 2Re and 2Im at ε⁰ in GeV⁻², at the opposite-beam ("beam") and the top-momentum ("top") reference. 2u is the uncertainty of 2Re and of 2Im. All configurations and orders are in `fixtures/values.json.gz`.

| graph | block | top word | 2Re, beam | 2Im, beam | 2u, beam | 2Re, top | 2Im, top | 2u, top |
|---|---|---|---:|---:|---:|---:|---:|---:|
| D0092 | tri | `tn~H~ntb` | -1.840257e-07 | 8.612322e-09 | 3.3e-18 | -1.801324e-07 | 9.192638e-09 | 3.2e-18 |
| D0093 | tri | `tn~H~ntb` | -1.487373e-07 | 3.739631e-09 | 2.6e-18 | -1.455191e-07 | 4.293322e-09 | 2.6e-18 |
| D0094 | tri | `tH-n~ntb` | 8.331345e-09 | -6.784940e-08 | 8.1e-19 | 7.748118e-09 | -6.699176e-08 | 8.0e-19 |
| D0095 | tri | `tH-n~ntb` | 2.360081e-08 | -7.166139e-08 | 5.1e-19 | 2.274200e-08 | -7.070835e-08 | 5.1e-19 |
| D0096 | tri | `tn~n-Htb` | 7.461579e-09 | -6.142945e-08 | 5.0e-19 | 6.941587e-09 | -6.057762e-08 | 5.0e-19 |
| D0097 | tri | `tn~n-Htb` | 3.078496e-08 | -6.258062e-08 | 4.8e-19 | 2.979621e-08 | -6.186195e-08 | 4.8e-19 |
| D0154 | tri | `ta~G~H~atb` | 9.552227e-08 | 6.310769e-08 | 1.3e-13 | 9.420065e-08 | 6.133569e-08 | 1.2e-13 |
| D0155 | tri | `ta~H~G~atb` | 1.305592e-07 | 6.882945e-08 | 1.4e-13 | 1.286869e-07 | 6.683299e-08 | 1.4e-13 |
| D0156 | tri | `ta~H~a-Gtb` | -1.709080e-08 | -1.144630e-08 | 4.7e-19 | -1.687970e-08 | -1.173499e-08 | 4.6e-19 |
| D0157 | tri | `tG-a~H~atb` | -7.784302e-09 | -1.359274e-08 | 3.5e-19 | -7.752997e-09 | -1.376017e-08 | 3.4e-19 |
| D0158 | tri | `ta~G~H~atb` | 1.148051e-07 | 6.823642e-08 | 1.6e-13 | 1.131775e-07 | 6.629433e-08 | 1.5e-13 |
| D0159 | tri | `ta~H~G~atb` | 1.078193e-07 | 6.438524e-08 | 4.6e-13 | 1.063195e-07 | 6.255714e-08 | 4.5e-13 |
| D0160 | tri | `ta~H~a-Gtb` | -2.665750e-08 | -9.454550e-09 | 4.9e-19 | -2.626627e-08 | -9.674117e-09 | 4.8e-19 |
| D0161 | tri | `tG-a~H~atb` | -2.587394e-08 | -1.010833e-08 | 5.2e-19 | -2.549078e-08 | -1.035860e-08 | 5.1e-19 |
| D0165 | tri | `tH-a~G~atb` | -1.279980e-08 | -7.689080e-09 | 5.0e-20 | -1.255998e-08 | -7.463308e-09 | 4.9e-20 |
| D0166 | tri | `tH-a~a-Gtb` | 5.776842e-08 | -5.527072e-08 | 1.6e-19 | 5.627259e-08 | -5.477834e-08 | 1.6e-19 |
| D0170 | tri | `tH-a~G~atb` | -1.568018e-08 | -7.396907e-09 | 6.8e-20 | -1.538471e-08 | -7.169047e-09 | 6.7e-20 |
| D0171 | tri | `tH-a~a-Gtb` | 3.448055e-08 | -4.439910e-08 | 9.3e-20 | 3.349004e-08 | -4.389978e-08 | 9.2e-20 |
| D0173 | tri | `ta~G~a-Htb` | -1.128194e-08 | -6.743995e-09 | 4.4e-20 | -1.106426e-08 | -6.541729e-09 | 4.4e-20 |
| D0174 | tri | `tG-a~a-Htb` | 4.789424e-08 | -4.318386e-08 | 1.2e-19 | 4.665566e-08 | -4.280954e-08 | 1.2e-19 |
| D0176 | tri | `ta~G~a-Htb` | -1.315355e-08 | -6.627816e-09 | 5.1e-20 | -1.290030e-08 | -6.418770e-09 | 5.0e-20 |
| D0177 | tri | `tG-a~a-Htb` | 3.283476e-08 | -3.923494e-08 | 8.4e-20 | 3.189981e-08 | -3.880949e-08 | 8.3e-20 |
| D0543 | tri | `tn~H~ntb` | -5.515724e-07 | -1.219276e-05 | 4.2e-16 | -5.529582e-07 | -1.195077e-05 | 4.1e-16 |
| D0557 | tri | `tH-n~ntb` | 2.680581e-06 | 3.969966e-07 | 2.9e-16 | 2.631938e-06 | 3.974272e-07 | 2.8e-16 |
| D0571 | tri | `tn~n-Htb` | 2.235240e-06 | 7.146091e-07 | 2.5e-16 | 2.194853e-06 | 7.082293e-07 | 2.5e-16 |
| D0737 | tri | `ta~G~H~atb` | -2.643035e-06 | 7.712309e-06 | 3.9e-11 | -2.588906e-06 | 7.564396e-06 | 3.8e-11 |
| D0738 | tri | `ta~H~G~atb` | -1.999466e-06 | 8.561154e-06 | 7.0e-11 | -1.957930e-06 | 8.397287e-06 | 6.9e-11 |
| D0741 | tri | `ta~H~a-Gtb` | -2.532812e-06 | -2.779022e-06 | 3.5e-16 | -2.481071e-06 | -2.710483e-06 | 3.5e-16 |
| D0744 | tri | `tG-a~H~atb` | -2.144162e-06 | -2.327232e-06 | 3.2e-16 | -2.099550e-06 | -2.267558e-06 | 3.1e-16 |
| D0768 | tri | `tH-a~G~atb` | 6.509057e-07 | -1.047598e-06 | 4.1e-17 | 6.371613e-07 | -1.027933e-06 | 4.1e-17 |
| D0773 | tri | `tH-a~a-Gtb` | 2.625122e-06 | 2.728952e-06 | 3.5e-17 | 2.577032e-06 | 2.681016e-06 | 3.5e-17 |
| D0796 | tri | `ta~G~a-Htb` | 6.079582e-07 | -8.820899e-07 | 3.3e-17 | 5.948437e-07 | -8.654118e-07 | 3.3e-17 |
| D0799 | tri | `tG-a~a-Htb` | 2.128507e-06 | 2.441512e-06 | 2.5e-17 | 2.089762e-06 | 2.398024e-06 | 2.5e-17 |
| D0906 | tri | `tm~H~mtb` | 7.814587e-06 | -1.391270e-06 | 4.7e-17 | 7.830543e-06 | -1.522759e-06 | 4.7e-17 |
| D0911 | tri | `tH-m~mtb` | 8.056854e-06 | 3.327614e-06 | 5.8e-17 | 8.125767e-06 | 3.247535e-06 | 5.8e-17 |
| D0916 | tri | `tm~m-Htb` | 3.546543e-06 | 1.760858e-06 | 5.2e-17 | 3.462583e-06 | 1.582767e-06 | 5.0e-17 |
| D0313 | six | `ta~G~H~atb` | -2.805406e-07 | -3.224835e-07 | 3.1e-13 | -2.746422e-07 | -3.150553e-07 | 3.1e-13 |
| D0314 | six | `ta~H~G~atb` | -3.253790e-07 | -3.344108e-07 | 6.9e-13 | -3.186348e-07 | -3.267617e-07 | 6.7e-13 |
| D0697 | six | `ta~G~H~atb` | -3.673360e-06 | -6.579544e-06 | 5.6e-12 | -3.598234e-06 | -6.428994e-06 | 5.5e-12 |
| D0698 | six | `ta~H~G~atb` | -4.392019e-06 | -6.883840e-06 | 1.2e-11 | -4.303230e-06 | -6.727641e-06 | 1.2e-11 |
| D1805 | six | `ta~G~H~atb` | 0 (exact) | 0 (exact) | — | -3.032114e-09 | -1.729877e-08 | 1.2e-13 |
| D1806 | six | `ta~H~G~atb` | 0 (exact) | 0 (exact) | — | -3.234346e-09 | -1.730598e-08 | 2.1e-13 |

### SUPPLEMENTARY route-B values at 1 TeV (not central)

Route B is shipped only for the soft-word graphs at 1 TeV, under `supplementary_route_B`, with its internal allowance a_B. a_B is not a bound and not an independent uncertainty. The central value is route A, with u. The table shows ε⁰ at 1 TeV, μ² = m_t², the top reference, raw measure.

| graph | central 2Re (route A) | central 2Im (route A) | 2u | SUPPLEMENTARY 2Re (route B) | SUPPLEMENTARY 2Im (route B) |
|---|---:|---:|---:|---:|---:|
| D0154 | 4.762550e-09 | -2.088246e-09 | 8.5e-13 | 4.762555e-09 | -2.088293e-09 |
| D0155 | 2.819018e-09 | 1.761034e-10 | 5.8e-13 | 2.819021e-09 | 1.760739e-10 |
| D0158 | 2.243788e-09 | -3.693761e-10 | 5.5e-13 | 2.243793e-09 | -3.693492e-10 |
| D0159 | 3.035893e-09 | -3.062692e-09 | 5.9e-12 | 3.035893e-09 | -3.062669e-09 |
| D0737 | -2.661548e-07 | 1.203749e-07 | 9.4e-11 | -2.661554e-07 | 1.203772e-07 |
| D0738 | -1.840668e-07 | 1.066596e-07 | 7.2e-11 | -1.840677e-07 | 1.066622e-07 |
| D0313 | -7.510084e-09 | 7.388761e-09 | 7.3e-13 | -7.510095e-09 | 7.388819e-09 |
| D0314 | -8.398799e-09 | 7.754310e-09 | 1.1e-12 | -8.398801e-09 | 7.754332e-09 |
| D0697 | -1.901363e-07 | 1.080692e-07 | 1.7e-11 | -1.901366e-07 | 1.080702e-07 |
| D0698 | -2.064582e-07 | 1.155325e-07 | 1.9e-11 | -2.064583e-07 | 1.155329e-07 |
| D1805 | 3.659881e-07 | -2.385749e-07 | 2.1e-11 | 3.659885e-07 | -2.385776e-07 |
| D1806 | 3.290920e-07 | -1.291899e-07 | 1.8e-11 | 3.290922e-07 | -1.291920e-07 |

## How the values were obtained

- **Route A (central).** The first-stage engine: the public Python engine of [`../gg-factorized-top-current`](../gg-factorized-top-current) with the first stage's four-gluon-vertex and absorbed-bubble extension (see [`../gg-pure-gauge-factorised53`](../gg-pure-gauge-factorised53/README.md)), at production quadrature: N_box 44, triangles 64, bubbles 80, box faces 64, contour λ = (1, 8, 8). It reuses the first-stage production kernel files.
  - For the figure-eight graphs the producer added a D-dimensional split of the shared four-gluon vertex (C1). It was validated on the first-stage figure-eight graphs D0897 and D3494 to 8e-15.
  - a_A sums the |shifts| under N_box 34, contour λ 4, massless contour (ρ 0.2, M 96), N_bubble/N_triangle 160/128 and N_face 96.
- **Route B.** The producer's own code for this stage, importing nothing from route A. It shares only the event momenta, the native route files, the conventions and the first-stage census (see [Disclosures](#disclosures)).
  - Gauge side: closed-form massless triangles and bubbles.
  - Top side: every open-top current from explicit D-dimensional Clifford matrices, Feynman parameters, sector decomposition and contour deformation, through ε³.
  - Soft words: an integrand subtraction plus the exact soft triangle.
- **Third value T.** The quark-channel independent soft-box current (written by another worker, with no shared code), contracted with the producer's gauge side. It is compared only, never substituted.
- **The review's libraries.** The reviewer (Claude Opus 5.5, on a separate account) built its own open-top currents for the 11 non-figure-eight words through ε⁰:
  - its own Dirac chains, with tensor and μ² moments from **NinjaRS** (with **oneloopmaster** masters);
  - cross-checked with **TIRust** (supplied invariants) and **COLLIER** 1.2.9 (its own masters; diagnostic).

  It then recombined them into graph values. NinjaRS vs TIRust: ≤ 9.5e-12 at 500 GeV and ≤ 4.5e-14 at 1 TeV. COLLIER vs NinjaRS: ≤ 6e-14 at 1 TeV, 3.5e-10 for `tn~H~ntb` at 500 GeV.

**Code.** The producer's code for routes A and B is not shipped.
- It is about 3,100 lines.
- Rerunning it needs numpy and mpmath, the first-stage kernel files and the stored route-B currents (about 3.5 h per event on one core to recompute).
- Its run scripts carry private paths.

This package ships what is needed to check the published values offline: the values, the labels, the disclosures and a standard-library verifier.

## Uncertainty

| quantity | meaning |
|---|---|
| a_A | route A's internal allowance per order: Σ \|shift\| of the complex value under its five variations (component-wise [Re, Im]). **Not a bound.** |
| ε_ind | max over configurations, measures and orders of \|A − B\| / max\|f_G\| per graph and event (not below 1e-12) |
| u | max(2 \|a_A\|, ε_ind × max over orders \|f_G\|) per complex value: a **route-agreement uncertainty**, \|A − B\| ≤ u by construction |
| 2u | the uncertainty of 2Re and of 2Im |
| a_B | route B's internal allowance; shipped only with the SUPPLEMENTARY route-B values |

The values file carries u, a_A and ε_ind at full binary64 precision from the producer's signed comparison files. The producer's handoff quotes them rounded to 4 significant digits (u within 4.7e-4 relative). The review's release table gives u/max from those rounded numbers.

## Disclosures

[`fixtures/disclosures.json`](fixtures/disclosures.json) holds the full record.

**Protocol hash history.** The protocol (routes, thresholds, controls) was written before any stage-2 value and is append-only. The review verified that v2…v8 are strict prefixes of the final text. **The history includes v7 and v8**; the producer's handoff lists only v1…v6.

| version | recorded | content |
|---|---|---|
| v1 | 2026-12-10T09:25Z | protocol body |
| v2 | 09:39Z | C1 (figure-eight D-dimensional split; its 1e-12 threshold was written after the 8e-15 result), C2 (optional library route C; not run) |
| v3 | C3 entry 10:00Z | leading-order checks L1–L4 |
| v4 | 12:20Z (hash file; the C4 entry carries an unfilled timestamp placeholder) | C4: route-B deformation cap, before any calibration or graph value |
| v5 | 15:01Z | C5 |
| v6 | 15:10Z | C6, C7 |
| v7 | 15:30Z | C8 |
| v8 | 17:20Z | C9 |

**Post-data changes C5–C9:**

- **C5** (after the 1 TeV B3 failure): diagnosis runs of `tn~H~ntb` at 1 TeV, and a `--cap` option with an unchanged default. The frozen B3 failures stand.
- **C6** (cost only): fewer route-B variations for `tm~H~mtb`. a_B of D0906 at 1 TeV is built from N 45 alone and is incomplete.
- **C7:** the quark-channel soft-box current is used as the third value; it is compared, never substituted.
- **C8** (1 TeV box-current graphs D0092, D0093, D0543, D0906): the two four-propagator words `tn~H~ntb` and `tm~H~mtb` at 1 TeV recomputed by route B with cap 0.75, N 80.
  - B3 re-run: 131 of 132 values pass (worst 3.3e-8 against 3e-8).
  - The review: post-data and chosen after seeing agreement with a reference. Its libraries confirm the new route-B currents at ε⁰ (9.5e-9, frozen 4.9e-5).
- **C9** (500 GeV soft-word graphs D0154, D0155, D0158, D0159, D0737, D0738 and the six): route-B archived values recomputed with **N 120** soft currents; a_B = |N120 − N90|. The review's libraries and the third value confirm them.

**Calibration misses, as the review confirmed them:**

| calibration | criterion | result |
|---|---|---|
| B3 | route B vs first-stage graphs at 1 TeV, ≤ 3e-8 | failed (frozen): 18 rows on D0248, D0519, D0897, D0945, D3494, worst 9.3e-5; after C8, 1 of 132 above 3e-8 (3.3e-8) |
| B4 | route B vs public light-quark graphs at 500 GeV, ≤ 1e-8 | failed for the soft words D0427, D0428, D0952, D0953, D0956, D0957: 1.8e-4 (N 60); 8.5e-7 after C9 |
| B5 | soft currents vs the public independent q q̄ values D125/D126, ≤ 1e-8 same order | failed: ε⁰ 1.5e-8, ε¹ 1.3e-7 (ε⁻¹ 1e-11) |
| B6 | scalar masters vs oneloopmaster, ≤ 1e-10 | failed for the soft scalar boxes: 2.7e-5 (500 GeV), 3.7e-9 (1 TeV); all other masters ≤ 8.1e-11 |
| F | repaired (m, m) closed-top kernel vs public D1815/D1826, ≤ 1e-12 | missed by 10%: 1.1e-12 at 500 GeV D1815 ε²; label "validated to 1.1e-12". None of the 42 graphs uses this kernel. |

**Shared input `out/census-raw.json`.** Route B used the producer's file `out/census-raw.json` to pick one representative graph per top word. The producer's copies manifest did not list it (review finding 7).
- It is a byte copy of the first-stage census, sha256 `6dd9827e…`, equal to the public [`../gg-pure-gauge-factorised53/fixtures/census.json`](../gg-pure-gauge-factorised53/fixtures/census.json). Check `disclosures` verifies the hash.
- The producer's snapshot of the public archive predates commit 6143811 (the `sectors.py` branch-cut fix). No graph here uses that kernel.

**Other.**
- The currents' ε⁴ coefficient was computed but not validated. It enters no reported order.
- The negative controls of the producer ran at 500 GeV only, at a 1e-3 threshold: discriminating for O(1) defects, not at the level of u.

## Checks

### Independent review

The reviewer was **Claude Opus 5.5, fresh context, on a separate account from the producer: a single-model review acting as release gate.** Verdict: **PASS-WITH-FIXES**. Its record (verdicts, ranked findings, must-stay-labelled list, decisions) is in [`fixtures/review.json`](fixtures/review.json), and its release table is in [`fixtures/release-table.json`](fixtures/release-table.json). The review record's sha256 (`565f5a67…`) and signature are cited there.

This package applies the fixes the review asked for:

| review finding / item | where it is met |
|---|---|
| route B's 1 TeV error sets u for non-soft words | Read this first, item 3 |
| u is agreement-based; name the independent support | item 2; `labels_on_every_value` |
| 1 TeV soft words: route A central, route B supplementary | item 4; `supplementary_route_B`; check `supplementary` |
| figure-eight graphs and `tn~H~ntb` at 500 GeV | item 5; label "not independently resolved"; check `labels` |
| C5–C9 post-data; v7, v8; C4 placeholder; m_t at 1 TeV | items 6 and 8; Disclosures; checks `disclosures`, `mu_scaling` |
| unlisted shared input `census-raw.json` | Disclosures; check `disclosures` |
| private paths in logs and in one producer script | no producer log or script shipped |
| kernel fix validated to 1.1e-12 | Disclosures (F) |
| G7: the 202-graph plan is gg-only | open for the next stage (see Not established) |

### This package (`verify.py`, standard library only)

| check | what it establishes | measured |
|---|---|---|
| `manifest` | sha256 of every package file against `MANIFEST.sha256`; no unlisted file | all equal |
| `pins` | sha256 of the 6 public inputs read | all equal |
| `events` | events equal their public sources; m_t = 173.3 (500 GeV) and 175 GeV (1 TeV); shells and momentum conservation | ≤ 6.8e-15 |
| `census_words` | the 36 = census class `triangle_x_current`; the six = bubble × current graphs with a soft-box word; top words recomputed from the public routes | exact |
| `components` | 2Re, 2Im = 2 × complex parts; 2u = 2 × u | exact |
| `exp_raw` | exp = exp(2γ_E ε) × raw, every value | ≤ 2.0e-16 |
| `mu_scaling` | f(μ² = 1) = exp(−2ε ln m_t²) × f(μ = m_t), with the event's m_t | ≤ 3.1e-12 |
| `poles` | ε⁻⁴ is zero (≤ 1e-13 of the graph max and ≤ u); the deepest pole is ε⁻³, in gluon-loop graphs only; leading order per graph-event: 20 at ε⁻³, 48 at ε⁻², 4 at ε⁻¹ among the 36, 12 at ε⁻² for the six | ε⁻⁴ ≤ 1.8e-14 |
| `u_rule` | u = max(2 \|a_A\|, ε_ind × graph max), bit for bit, for every value | exact |
| `reference_zeros` | D1805, D1806 exact zeros at the opposite beam, non-zero at the top reference | exact |
| `labels` | value-vs-label table: 84 entries; 48 / 36 / 0; central route A; each label present exactly where its structural rule (top word, event, figure eight, block) requires; u/max recomputed | all rules hold |
| `supplementary` | route B only for the soft-box-word graphs at 1 TeV, labelled SUPPLEMENTARY and not central | 12 graph-events |
| `disclosures` | v1…v8; C5–C9 with C8 and C9 applied to the graphs the values identify; B3, B4, B5, B6, F; census-raw.json = public census | as stated |
| `readme` | every graph name and the required statements appear here | — |

### Negative controls

Each control mutates one thing in memory and requires its named check to fail, and only there.

| control | must fail | measured |
|---|---|---|
| `corrupt_one_value`: Re f at ε⁰ of D0165, 500 GeV, μ = m_t, beam, raw × (1 + 1e-6) | `exp_raw` and `mu_scaling`, that graph and configuration only | exactly there |
| `drop_one_label`: "not independently resolved" removed from D0906 at 1 TeV | `labels`, that entry only | exactly there |
| `alter_one_u`: u × 0.5 at ε¹ of D0557, 1 TeV, μ = m_t, top, raw | `u_rule`, that value only | exactly there |
| `wrong_mt_at_1TeV`: m_t = 173.3 GeV at 1 TeV | `mu_scaling` at every non-zero 1 TeV row; `events` | 164 of 164 rows, worst 7.4e-3 |
| `supplementary_on_a_non_soft_graph`: route B attached to D0165 at 1 TeV | `supplementary`, that graph only | exactly there |

The release steward also ran the file-level versions of the first three controls on a clean `git archive`. Each fails `manifest` and its named check, and `verify.py` exits non-zero. They are recorded in the release receipt.

## Cost

| what | measured |
|---|---|
| route A, 36 graphs × 4 configurations, per event | about 480 s wall, one core (first-stage kernels reused) |
| route B currents, production tags | 6,070 s (500 GeV, N 60), 1,750 s (N 120 soft, C9), 7,787 s (1 TeV) and 913 s (1 TeV, C8), one core |
| route B graph assembly | about 1.3 s per graph and reference (stored currents) |
| review | about 0.3 CPU hours; no build |
| `verify.py` | about 1 s, standard library |

[`costs.json`](costs.json) has the details.

## Reproduce

```
python3 -B -I verify.py          # 14 checks, 5 controls; compares with results.json; prints VERIFY: PASS
python3 -B -I verify.py --write  # rewrite results.json (release steward)
sha256sum -c MANIFEST.sha256     # every package file
```

`verify.py` uses only the Python 3 standard library, with no network and no private path. It reads the package and six public repository files, all pinned by sha256. Among them is the first stage's `producer/topword.py`, which it uses to recompute the top words. Run it from a checkout or a `git archive` of the repository; it locates the repository root relative to itself.

| file | content |
|---|---|
| `verify.py` | the standard-library verifier |
| `results.json` | the verifier's record (regenerated identically from a clean archive) |
| `fixtures/values.json.gz` | 42 graphs × 2 events × 4 configurations × raw/exp × ε⁻⁴…ε¹: complex, 2Re, 2Im, u, 2u, a_A, graph max; ε_ind and leading order per graph and event; SUPPLEMENTARY route B (1 TeV soft words) |
| `fixtures/release-table.json` | the review's release table (84 entries) with this release's added labels |
| `fixtures/events.json` | the two events (m_t = 175 GeV at 1 TeV stated) |
| `fixtures/disclosures.json` | protocol hash history v1…v8, post-data changes C5–C9, calibration misses, shared inputs |
| `fixtures/review.json` | the review's verdicts, findings, must-stay-labelled list and decisions (no file lists, no account identifier) |
| `costs.json` | measured costs |
| `catalogue-entry.json` | source rows for the dashboard catalogue (not applied here) |
| `MANIFEST.sha256` | sha256 of every package file |

## Not established

- **Precision of route A beyond the route agreement.** u is agreement-based. At the orders the libraries reach, route A is better than u at 1 TeV for non-soft words; at the current orders ε¹…ε³ (graph orders ε⁰, ε¹) only route A against route B exists.
- **The figure-eight graphs D0906, D0911, D0916, and `tn~H~ntb` at 500 GeV:** not independently resolved (item 5).
- **The 1 TeV soft-word graphs at the precision of route B.** Route B is supplementary until a reviewed protocol amendment.
- **Negative controls at 1 TeV, and at the level of u.** The producer's controls ran at 500 GeV at a 1e-3 threshold. Its J₃ sensitivity test (N6b) shows that the A-vs-B criterion cannot resolve J₃ at 10 a_B for several gluon-loop configurations.
- **The 202 graphs with both loops on the top line.** Not computed. The producer's 202-graph plan covers gg only. As the review found (G7), it must group shared one-loop factors across the q q̄ and gg channels before the next stage.
- **Gauge and reference independence.** It does not hold for these 42 or any sub-selection.
- **UV renormalisation and IR subtraction; kinematic points other than the two events; orders above ε¹.**
