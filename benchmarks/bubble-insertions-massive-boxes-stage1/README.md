# gg, q q̄ → t t̄ H: light-quark, gluon and ghost bubble insertions on massive boxes, stage 1 (48 graphs)

This package gives the bare two-loop interference 2⟨B|M_G⟩ of **48 directed native graphs**. In each graph, a massless bubble (a light-quark loop, a gluon loop or a ghost loop) dresses a gluon inside a one-loop four-point subgraph ("host") with a massive top line. The values cover two events, four charts (two scales, two loop measures) and orders ε⁻¹…ε¹ (ε⁻³…ε¹ where the leading pole is higher). They come with a stated uncertainty per entry.

| set | graphs | cells | parts | central value |
|---|---|---|---|---|
| **42 graphs** | 14 light-quark-loop graphs on 14 four-point host families with fixed labels, and their 14 ghost-loop and 14 gluon-loop partners | light quark: gg-two_loop_born-1; partners: gg-two_loop_born-0 | metric, longitudinal, total | route A |
| **D0431 [gg-two_loop_born-1], D0432 [gg-two_loop_born-1]** | two light-quark-loop graphs on soft box hosts | gg-two_loop_born-1 | **metric part only** | route A |
| **D071, D072, D166, D167** | ghost-loop (D071, D072) and gluon-loop (D166, D167) graphs on the hosts of the public D131 and D132 | qqbar-two_loop_born-0 | metric, longitudinal, total | exact relation on public values |

**These are gauge-dependent building blocks.** A single gluon-loop or ghost-loop graph is a Feynman-gauge piece with no physical meaning on its own. No sum of graphs is formed here, not even the gluon + ghost pair. Nothing here is a channel or amplitude total, and nothing may be read as a cancellation. No counterterm of any kind is included.

Graph names are four-digit in gg cells and three-digit in q q̄ cells. **The same name can denote different graphs in different cells.** For example, D0431 [gg-two_loop_born-0] is a ghost-loop graph on a five-point host and is not released here. Every graph is therefore keyed as `name [cell]` and carries its stable `graph_id` (the id of `dashboard/remaining/<cell>-items.jsonl`).

## Conventions

- **Quantity:** signed Re and Im Laurent coefficients of 2 Σ_{hel, colour} B\* M_G, in GeV⁻², unaveraged.
  - 16 helicity configurations; explicit SU(3) colour sum.
  - g_s = |y_t| = 1; bare; HV scheme; Feynman gauge.
  - Light-quark-loop graphs are given per light flavour (multiply by n_l).
- **Events:** `archived500` (√s = 500 GeV, m_t = 173.3 GeV) and `authors1tev` (√s = 1 TeV, m_t = 175 GeV); m_H = 125 GeV. Momenta: `../qqbar-bridge-partners/fixtures/archived-point.json` and `authors1tev-point.json`.
- **Charts:**
  - `raw_mu2=1`: (μ²)^ε/(16π²) d^Dk/(iπ^{D/2}) per loop, μ² = 1 GeV².
  - `raw_mu=mt`: the same with μ = m_t.
  - `exp_mu2=1`, `exp_mu=mt`: raw × exp(2γ_E ε).
  - Every chart = exp(l ε) × `raw_mu2=1`, with l = 0, 2 ln m_t², 2γ_E, 2 ln m_t² + 2γ_E.
- **Colour components, gg:** γ_k × 2 Σ B\* M[c_k] on c_AB = (T^{a1}T^{a2})_ij, c_BA = (T^{a2}T^{a1})_ij, c_d = δ^{a1a2}δ_ij, with exact SU(3) coefficients; `full` = c_AB + c_BA + c_d. An empty component is an exact colour zero.
- **Colour components, q q̄:** CF and mCA2 (the −C_A/2 part), as in `../qqbar-topline-eight-bubble`; `full_colour` = CF + mCA2.
- **Parts:** metric (g_{μν}) and longitudinal (k_μk_ν) parts of the dressed gluon propagator; total = metric + longitudinal.
- **Orders:** for the 42 graphs, ε⁻¹, ε⁰ and ε¹. ε⁻³ and ε⁻² vanish: the leading pole is ε⁻¹, confirmed by the review, whose own values there are ≤ 2e-16 of the series scale. D0431 [gg-two_loop_born-1], D0432 [gg-two_loop_born-1] and D071–D167 run from ε⁻³ to ε¹.
- **Format:** `results.json` → `graphs["name [cell]"].values[event][chart][component][part][n] = [Re, Im, δRe, δIm]`.
  - For the 42 graphs and D0431 [gg-two_loop_born-1] and D0432 [gg-two_loop_born-1], δ is a bound on the complex modulus |δz| and is repeated for Re and Im.
  - For D071–D167, δ is the public δ propagated linearly.
- **Series scale S:** the largest |coefficient| over ε⁻²…ε¹ of the same graph, event, chart, component and part.

### The relation

The gluon-loop and ghost-loop graphs X on a host equal the light-quark-loop graph on the same host, split into metric and longitudinal parts:

V[X] = (C_A/T_F) [(c_g^X/c) V_q^metric + (c_L^X/c) V_q^long],

with c = −2(D−2)/(D−1), D = 4 − 2ε, and:
- gluon loop: c_g = (6D−5)/(4(D−1)), c_L = (7D−6)/(4(D−1));
- ghost loop: c_g = 1/(4(D−1)), c_L = −(D−2)/(4(D−1)).

The relation is exact in ε. The producer applied it to each host family on the ε circle. For D071–D167 it is applied to the published metric/longitudinal split of D131 (host of D071, D166) and D132 (host of D072, D167), with the exact Taylor coefficients of ρ = c_X/c. `verify.py` recomputes all four from `../qqbar-topline-eight-bubble/results.json` with rational arithmetic and finds them **bitwise equal**.

## Routes and what supports each value

**42 graphs.** The light-quark graph of every host family was evaluated twice by the producer, and the partners follow by the relation:
- **Route A** gives the central value in all 28 (family, event) cases. It uses a global x-space contour deformation read in sector variables (grid n = 96, λ = 1), with internal variants n = 64 and λ = 0.5.
- **Route B** is a second code: an x-space projective deformation (n = 160, λ = 1), with internal runs n = 128 at λ = 1 and λ = 2.
- **The independent review** evaluated all 14 light-quark graphs with its own code at both events: metric parts everywhere; longitudinal and total parts for the D0843, D0844 and D1061 families at both events and the D1050 family at 500 GeV. All 10080 compared entries pass.

**The three evaluations are partly correlated.** Routes A and B of the producer and the reviewer's own route all evaluate the light-quark graphs with x-space contour deformations (different parametrisations and codes, the same kind of method), so their agreement is partly correlated. The evidence that does not share the method is (i) the reviewer's cross-check of D1040 with a sector-wise contour, which agrees to 4.8e-14 of the series scale, and (ii) the grid convergence of the reviewer's route onto the released values (n64 -> n96 -> n128, differences shrinking geometrically to <= 2.8e-11 of the series scale at raw eps^1).

The review's longitudinal and total parts do not cover the families of D1040, D1043, D1052, D1058, D1062, D1068, D1075, D1081, D1088 and D1093, nor D1050 at 1 TeV. There, and for the partners on those hosts, the support is route A against route B only. `results.json` states this per graph (`review_coverage`).

**D0431 [gg-two_loop_born-1] and D0432 [gg-two_loop_born-1], metric part:** route A plus an independent blind reviewer evaluation, no second producer route.
- Route A uses a sector-wise contour with endpoint subtraction for the soft gluon. The deformation strength was chosen on an integer-power control of each box geometry against COLLIER.
- The review froze its values before it opened the producer's file. They agree at all 320 entries; the largest difference is 1.9e-8 S at raw ε⁰ and 1.4e-6 S at μ = m_t ε¹.
- The longitudinal and total parts are **not released**.

**D071, D072, D166, D167:** exact relation applied to public values; no new integration. The independent review reproduced all 192 entries with worst difference 0. **D167:** the released values come from the exact relation. The producer also evaluated D167 directly, but that check is not used: its 1 TeV setting was changed after a comparison, and at 500 GeV its longitudinal part misses the relation by 2.9e-5 S on the μ = m_t chart, which the review traces to a global contour without endpoint subtraction on a host with a soft gluon.

## Uncertainties

The producer's internal allowance (the route A spread, floored at 1e-12 S) is **not an uncertainty** and is not quoted anywhere in `results.json`. Against it, route B differs by up to 6e3 (12 families) and 9e5 (D0843/D0844 families) times.

**42 graphs (review condition R1).** For each entry, u[chart][n] = max(a_sup[chart][n], Σ_{k≥0} |l|^k/k! a_sup[raw_mu2=1][n−k]).
- a_sup is the producer's supported allowance, max(route A spread, |route A − route B|).
- The second term is the transport of the raw μ² = 1 allowances. The producer's μ = m_t and exp-chart allowances were below it in 5073 of 7776 entries, by up to 86 times.
- No value changed.

**Relative uncertainty per cell (review condition R2):** the largest u/S of each (event, family group, part, chart, order) cell, rounded up to two digits. It is never below the review's `state_at_least_over_S`; `verify.py` reproduces the review's numbers from the restated allowances. Cells marked * get their maximum from entries the review did not compare (longitudinal and total parts at 1 TeV outside D1061). Full table with entry counts: `results.json` → `uncertainty_table_42_graphs`.

| event | family group | part | chart | eps^-1 | eps^0 | eps^1 |
|---|---|---|---|---|---|---|
| archived500 | D0843/D0844 families | metric | raw_mu2=1 | 7.9e-09 | 1.2e-07 | 5.6e-07 |
| archived500 | D0843/D0844 families | metric | raw_mu=mt | 2.0e-07 | 6.8e-06 | 1.2e-04 |
| archived500 | D0843/D0844 families | metric | exp_mu2=1 | 8.7e-09 | 1.4e-07 | 7.6e-07 |
| archived500 | D0843/D0844 families | metric | exp_mu=mt | 2.7e-07 | 9.7e-06 | 1.7e-04 |
| archived500 | D0843/D0844 families | long | raw_mu2=1 | 3.6e-09 | 5.2e-08 | 4.3e-07 |
| archived500 | D0843/D0844 families | long | raw_mu=mt | 1.1e-07 | 3.7e-06 | 5.8e-05 |
| archived500 | D0843/D0844 families | long | exp_mu2=1 | 4.0e-09 | 6.2e-08 | 5.4e-07 |
| archived500 | D0843/D0844 families | long | exp_mu=mt | 1.2e-07 | 3.9e-06 | 6.4e-05 |
| archived500 | D0843/D0844 families | total | raw_mu2=1 | 2.9e-08 | 3.9e-07 | 1.7e-06 |
| archived500 | D0843/D0844 families | total | raw_mu=mt | 1.4e-07 | 4.8e-06 | 7.7e-05 |
| archived500 | D0843/D0844 families | total | exp_mu2=1 | 3.0e-08 | 4.4e-07 | 2.3e-06 |
| archived500 | D0843/D0844 families | total | exp_mu=mt | 1.3e-07 | 4.6e-06 | 7.7e-05 |
| archived500 | other 12 families | metric | raw_mu2=1 | 8.8e-12 | 5.6e-10 | 1.8e-08 |
| archived500 | other 12 families | metric | raw_mu=mt | 1.3e-10 | 1.1e-08 | 4.2e-07 |
| archived500 | other 12 families | metric | exp_mu2=1 | 1.0e-11 | 6.5e-10 | 2.1e-08 |
| archived500 | other 12 families | metric | exp_mu=mt | 8.3e-11 | 7.0e-09 | 3.0e-07 |
| archived500 | other 12 families | long | raw_mu2=1 | 3.8e-11 | 2.7e-09 | 9.0e-08 |
| archived500 | other 12 families | long | raw_mu=mt | 1.2e-09 | 1.1e-07 | 4.7e-06 |
| archived500 | other 12 families | long | exp_mu2=1 | 4.2e-11 | 3.0e-09 | 1.1e-07 |
| archived500 | other 12 families | long | exp_mu=mt | 8.9e-10 | 8.2e-08 | 3.7e-06 |
| archived500 | other 12 families | total | raw_mu2=1 | 2.1e-11 | 1.4e-09 | 5.2e-08 |
| archived500 | other 12 families | total | raw_mu=mt | 3.4e-10 | 3.0e-08 | 1.3e-06 |
| archived500 | other 12 families | total | exp_mu2=1 | 2.4e-11 | 1.6e-09 | 6.1e-08 |
| archived500 | other 12 families | total | exp_mu=mt | 2.3e-10 | 2.0e-08 | 8.4e-07 |
| authors1tev | D0843/D0844 families | metric | raw_mu2=1 | 2.9e-08 | 2.4e-07 | 8.4e-07 |
| authors1tev | D0843/D0844 families | metric | raw_mu=mt | 2.6e-07 | 7.6e-06 | 1.1e-04 |
| authors1tev | D0843/D0844 families | metric | exp_mu2=1 | 3.2e-08 | 3.0e-07 | 1.3e-06 |
| authors1tev | D0843/D0844 families | metric | exp_mu=mt | 2.6e-07 | 7.8e-06 | 1.2e-04 |
| authors1tev | D0843/D0844 families | long | raw_mu2=1 | 9.8e-08 | 9.7e-07 | 5.0e-06 |
| authors1tev | D0843/D0844 families | long | raw_mu=mt | 2.5e-06 | 7.5e-05 | 1.2e-03 |
| authors1tev | D0843/D0844 families | long | exp_mu2=1 | 1.1e-07 | 1.3e-06 | 6.9e-06 |
| authors1tev | D0843/D0844 families | long | exp_mu=mt | 2.1e-06 | 6.5e-05 | 1.1e-03 |
| authors1tev | D0843/D0844 families | total | raw_mu2=1 | 4.7e-08 | 4.8e-07 | 2.5e-06 |
| authors1tev | D0843/D0844 families | total | raw_mu=mt | 5.3e-07 | 1.5e-05 | 1.9e-04 |
| authors1tev | D0843/D0844 families | total | exp_mu2=1 | 5.2e-08 | 5.9e-07 | 3.4e-06 |
| authors1tev | D0843/D0844 families | total | exp_mu=mt | 6.4e-07 | 1.8e-05 | 2.5e-04 |
| authors1tev | other 12 families | metric | raw_mu2=1 | 6.1e-12 | 3.7e-10 | 1.2e-08 |
| authors1tev | other 12 families | metric | raw_mu=mt | 1.2e-10 | 9.5e-09 | 3.8e-07 |
| authors1tev | other 12 families | metric | exp_mu2=1 | 6.9e-12 | 4.2e-10 | 1.4e-08 |
| authors1tev | other 12 families | metric | exp_mu=mt | 1.3e-10 | 1.1e-08 | 4.2e-07 |
| authors1tev | other 12 families | long | raw_mu2=1 | 3.3e-11 | 1.2e-09* | 3.5e-08* |
| authors1tev | other 12 families | long | raw_mu=mt | 1.6e-09 | 5.4e-08* | 2.0e-06* |
| authors1tev | other 12 families | long | exp_mu2=1 | 3.7e-11 | 1.4e-09* | 4.0e-08* |
| authors1tev | other 12 families | long | exp_mu=mt | 2.8e-09 | 1.1e-07* | 4.0e-06* |
| authors1tev | other 12 families | total | raw_mu2=1 | 3.6e-11* | 1.3e-09* | 3.9e-08* |
| authors1tev | other 12 families | total | raw_mu=mt | 5.8e-10* | 3.4e-08* | 1.3e-06* |
| authors1tev | other 12 families | total | exp_mu2=1 | 4.0e-11* | 1.5e-09* | 4.6e-08* |
| authors1tev | other 12 families | total | exp_mu=mt | 6.2e-10* | 3.8e-08* | 1.4e-06* |

**D0431 [gg-two_loop_born-1] and D0432 [gg-two_loop_born-1], metric part (review condition R3).**
- On raw μ² = 1: u = max(route A spread, |producer − reviewer|, review column × S).
- On the other charts: the same three terms, and also the transport of the raw u (as in R1).
- The producer's 1e-12 S floor allowance is replaced.

The table below shows the review's column next to the largest released u/S. Here S is the values' own scale; `verify.py` uses the review's scale. The μ = m_t charts are dominated by the transport of the lower orders (|l| ≈ 20.6):

| chart | eps^-3 | eps^-2 | eps^-1 | eps^0 | eps^1 |
|---|---|---|---|---|---|
| raw_mu2=1 review column | 3.2e-12 | 2.2e-11 | 1.1e-09 | 1.9e-08 | 1.4e-07 |
| raw_mu2=1 released, largest u/S | 3.2e-12 | 2.2e-11 | 1.1e-09 | 1.9e-08 | 1.4e-07 |
| raw_mu=mt review column | 3.0e-11 | 8.3e-10 | 2.6e-08 | 1.4e-07 | 1.4e-06 |
| raw_mu=mt released, largest u/S | 1.0e-10 | 2.8e-09 | 7.2e-08 | 1.6e-06 | 2.7e-05 |
| exp_mu2=1 review column | 3.9e-12 | 3.1e-11 | 1.3e-09 | 2.1e-08 | 1.4e-07 |
| exp_mu2=1 released, largest u/S | 3.9e-12 | 3.1e-11 | 1.4e-09 | 2.5e-08 | 2.0e-07 |
| exp_mu=mt review column | 2.3e-11 | 6.6e-10 | 2.0e-08 | 1.2e-07 | 1.1e-06 |
| exp_mu=mt released, largest u/S | 8.1e-11 | 2.3e-09 | 5.9e-08 | 1.4e-06 | 2.2e-05 |

**D071, D072, D166, D167:** the public δ of D131/D132 propagated with |ρ_j| (Re and Im separately); no new uncertainty.

## Graphs and labels

Labels: **A (+B, review)** = route A central value; route B and the independent review agree within u; partly correlated methods. **A + blind review** = route A plus an independent blind reviewer evaluation, no second producer route. **relation on public** = exact relation applied to the public D131/D132 split.

| graph [cell] | graph id | bubble | host family | light-quark graph on the host | label | parts |
|---|---|---|---|---|---|---|
| D0843 [gg-two_loop_born-1] | `5220bb4dc9d405dbcabd3ffee5e39076` | light-quark loop | H551d4a253c | D0843 | A (+B, review) | metric, long, total |
| D0394 [gg-two_loop_born-0] | `5c6c8495f32353c34581c7a463798dd2` | ghost loop | H551d4a253c | D0843 | A (+B, review) | metric, long, total |
| D0943 [gg-two_loop_born-0] | `474651553e0512157178075437977864` | gluon loop | H551d4a253c | D0843 | A (+B, review) | metric, long, total |
| D0844 [gg-two_loop_born-1] | `b5357d9fdd467a1fe55532b34874b5c2` | light-quark loop | H4695e5430b | D0844 | A (+B, review) | metric, long, total |
| D0393 [gg-two_loop_born-0] | `64869e94eb7bee81e44be4df62a33684` | ghost loop | H4695e5430b | D0844 | A (+B, review) | metric, long, total |
| D0942 [gg-two_loop_born-0] | `d9e074688f5c7e919a57dc1f512416d8` | gluon loop | H4695e5430b | D0844 | A (+B, review) | metric, long, total |
| D1040 [gg-two_loop_born-1] | `77376f1eef7d15ff3208cf1c4ee10710` | light-quark loop | H72e9f7517e | D1040 | A (+B, review) | metric, long, total (long/total: not reviewed) |
| D0439 [gg-two_loop_born-0] | `4584849822480591c829e08c3b3adeca` | ghost loop | H72e9f7517e | D1040 | A (+B, review) | metric, long, total (long/total: not reviewed) |
| D1585 [gg-two_loop_born-0] | `0a2cd8953dac9ff1a422e7ada57f789e` | gluon loop | H72e9f7517e | D1040 | A (+B, review) | metric, long, total (long/total: not reviewed) |
| D1043 [gg-two_loop_born-1] | `ff87ccacf709eb1375cba12c2caa73c0` | light-quark loop | Ha5d7016ae8 | D1043 | A (+B, review) | metric, long, total (long/total: not reviewed) |
| D0442 [gg-two_loop_born-0] | `6bacbd9574b88525e2f46954655d642a` | ghost loop | Ha5d7016ae8 | D1043 | A (+B, review) | metric, long, total (long/total: not reviewed) |
| D1588 [gg-two_loop_born-0] | `36bc1d2c4fdaae0554a1a191e6c9710e` | gluon loop | Ha5d7016ae8 | D1043 | A (+B, review) | metric, long, total (long/total: not reviewed) |
| D1050 [gg-two_loop_born-1] | `dfbe8bbfce7965f9c803f533adb0dbfa` | light-quark loop | H019a21a4dd | D1050 | A (+B, review) | metric, long, total (long/total: reviewed at archived500 only) |
| D0449 [gg-two_loop_born-0] | `bdf3da4f58c621abf4177822e2622404` | ghost loop | H019a21a4dd | D1050 | A (+B, review) | metric, long, total (long/total: reviewed at archived500 only) |
| D1595 [gg-two_loop_born-0] | `24dd898f0cf1538b69b7f60127cc9788` | gluon loop | H019a21a4dd | D1050 | A (+B, review) | metric, long, total (long/total: reviewed at archived500 only) |
| D1052 [gg-two_loop_born-1] | `9b46e7337e3eb4352ee13508ee3426a6` | light-quark loop | He7f28c69c8 | D1052 | A (+B, review) | metric, long, total (long/total: not reviewed) |
| D0451 [gg-two_loop_born-0] | `e6eeee204926bf2733d510de3137c678` | ghost loop | He7f28c69c8 | D1052 | A (+B, review) | metric, long, total (long/total: not reviewed) |
| D1597 [gg-two_loop_born-0] | `26bfe90e0dc68d073f7d50b6df062f1c` | gluon loop | He7f28c69c8 | D1052 | A (+B, review) | metric, long, total (long/total: not reviewed) |
| D1058 [gg-two_loop_born-1] | `1f758ec79ea7c9d529a0de4441fb4fb2` | light-quark loop | H04a26e7efc | D1058 | A (+B, review) | metric, long, total (long/total: not reviewed) |
| D0457 [gg-two_loop_born-0] | `6693f7e0e68cdb8f776f1221899de564` | ghost loop | H04a26e7efc | D1058 | A (+B, review) | metric, long, total (long/total: not reviewed) |
| D1603 [gg-two_loop_born-0] | `36348ea91257506f4c25aa4861715398` | gluon loop | H04a26e7efc | D1058 | A (+B, review) | metric, long, total (long/total: not reviewed) |
| D1061 [gg-two_loop_born-1] | `e169a5a1efe92749f858e9cdfa598ce6` | light-quark loop | H4446bb01cd | D1061 | A (+B, review) | metric, long, total |
| D0460 [gg-two_loop_born-0] | `30d6b8603bf98ec308a2c74151153a50` | ghost loop | H4446bb01cd | D1061 | A (+B, review) | metric, long, total |
| D1606 [gg-two_loop_born-0] | `d8e46468ff192923845c901c0995bd24` | gluon loop | H4446bb01cd | D1061 | A (+B, review) | metric, long, total |
| D1062 [gg-two_loop_born-1] | `1b94e5f0982a1a99362acf9f07269076` | light-quark loop | Hb7744a09e3 | D1062 | A (+B, review) | metric, long, total (long/total: not reviewed) |
| D0461 [gg-two_loop_born-0] | `f0d9e7e4e38c4f539a74c5e100a69cb0` | ghost loop | Hb7744a09e3 | D1062 | A (+B, review) | metric, long, total (long/total: not reviewed) |
| D1607 [gg-two_loop_born-0] | `daa2992990b1b5b35b5c29a06e80c244` | gluon loop | Hb7744a09e3 | D1062 | A (+B, review) | metric, long, total (long/total: not reviewed) |
| D1068 [gg-two_loop_born-1] | `165c3c20f32837e1cd5b01037eacec1e` | light-quark loop | H317e467db6 | D1068 | A (+B, review) | metric, long, total (long/total: not reviewed) |
| D0467 [gg-two_loop_born-0] | `68de96cc45e4caabb79300e6f0ad9368` | ghost loop | H317e467db6 | D1068 | A (+B, review) | metric, long, total (long/total: not reviewed) |
| D1613 [gg-two_loop_born-0] | `e621bb451f150f0b6375605e0898d71c` | gluon loop | H317e467db6 | D1068 | A (+B, review) | metric, long, total (long/total: not reviewed) |
| D1075 [gg-two_loop_born-1] | `d520d55e9a7c4b7b6899eb047553ac58` | light-quark loop | H1180a9a0de | D1075 | A (+B, review) | metric, long, total (long/total: not reviewed) |
| D0474 [gg-two_loop_born-0] | `dfb138a59680af45cb6ff5c0a25c268a` | ghost loop | H1180a9a0de | D1075 | A (+B, review) | metric, long, total (long/total: not reviewed) |
| D1620 [gg-two_loop_born-0] | `912c02f387550925be39e7c108c6ae3e` | gluon loop | H1180a9a0de | D1075 | A (+B, review) | metric, long, total (long/total: not reviewed) |
| D1081 [gg-two_loop_born-1] | `69acb74adac60a257e4ca1dbb28dee66` | light-quark loop | Hc5704ba719 | D1081 | A (+B, review) | metric, long, total (long/total: not reviewed) |
| D0480 [gg-two_loop_born-0] | `4b184815c40bbd9766ffe21778c68f70` | ghost loop | Hc5704ba719 | D1081 | A (+B, review) | metric, long, total (long/total: not reviewed) |
| D1626 [gg-two_loop_born-0] | `258af5cd31861677dd8985f793d2f534` | gluon loop | Hc5704ba719 | D1081 | A (+B, review) | metric, long, total (long/total: not reviewed) |
| D1088 [gg-two_loop_born-1] | `362c753e11fe51c90de95edc52d88336` | light-quark loop | H7ccaacf624 | D1088 | A (+B, review) | metric, long, total (long/total: not reviewed) |
| D0487 [gg-two_loop_born-0] | `60621b4d4c6f24835b3349e574edb968` | ghost loop | H7ccaacf624 | D1088 | A (+B, review) | metric, long, total (long/total: not reviewed) |
| D1633 [gg-two_loop_born-0] | `ca9c72379770396370f544fd045caccc` | gluon loop | H7ccaacf624 | D1088 | A (+B, review) | metric, long, total (long/total: not reviewed) |
| D1093 [gg-two_loop_born-1] | `7eb34dee584bed05079a57f34ed58e96` | light-quark loop | H557127e993 | D1093 | A (+B, review) | metric, long, total (long/total: not reviewed) |
| D0492 [gg-two_loop_born-0] | `83faae8a2b0f61bf6f51b18e19abea78` | ghost loop | H557127e993 | D1093 | A (+B, review) | metric, long, total (long/total: not reviewed) |
| D1638 [gg-two_loop_born-0] | `ee662b0dc9d1da1f6212adc8e132ac2c` | gluon loop | H557127e993 | D1093 | A (+B, review) | metric, long, total (long/total: not reviewed) |
| D0431 [gg-two_loop_born-1] | `46292b812a3fce8b5a9b3c601f152f4e` | light-quark loop | H06fac2428e | itself | A + blind review | metric |
| D0432 [gg-two_loop_born-1] | `f10370996c99ce337ad58cb5a0a86c46` | light-quark loop | H046b4a9a78 | itself | A + blind review | metric |
| D071 [qqbar-two_loop_born-0] | `9432d686e045fc2b1d36f31ec12bbe82` | ghost loop | H06fac2428e | D131 [qqbar-two_loop_born-1] (public) | relation on public | metric, long, total |
| D166 [qqbar-two_loop_born-0] | `3d0b559d2871d4835e42ce26236df33a` | gluon loop | H06fac2428e | D131 [qqbar-two_loop_born-1] (public) | relation on public | metric, long, total |
| D072 [qqbar-two_loop_born-0] | `b6169f501e1d30d397345312038be3fa` | ghost loop | H046b4a9a78 | D132 [qqbar-two_loop_born-1] (public) | relation on public | metric, long, total |
| D167 [qqbar-two_loop_born-0] | `378eb0905c9f3fcba75141fd6843f412` | gluon loop | H046b4a9a78 | D132 [qqbar-two_loop_born-1] (public) | relation on public | metric, long, total |

## Independent review

Claude Opus 5.5, fresh context, separate account, single-model review. A sanitised extract of the record is in `review/independent-review-extract.json`: verdicts, conditions, tick-off tests, uncertainty tables, not-checked items and post-hoc changes, with campaign paths removed. The full record's sha256 is in `provenance.json`. Verdicts:
- 42 graphs: release after fixes R1, R2, R4.
- D071–D167: release now.
- D0431 [gg-two_loop_born-1] and D0432 [gg-two_loop_born-1], metric: release after fixes R3, R4.
- Their longitudinal and total parts: not reviewed.

| condition | what it asks | how it is met | check |
|---|---|---|---|
| R1 | chart allowances ≥ transport of the raw μ² = 1 allowances | u restated as above for all 7776 entries; the review's own `review/allowance_table.py` (byte copy) finds `entries_chart_allowance_below_transport = 0` in all 144 cells | `verify.py` R1, R1_review |
| R2 | quote the per-cell uncertainty; state the correlated methods | table above and `uncertainty_table_42_graphs`; every cell ≥ the review's `state_at_least_over_S`; correlation statement above and in `results.json` → `correlated_methods` | R2 |
| R3 | D0431 [gg-two_loop_born-1], D0432 [gg-two_loop_born-1] metric: u ≥ observed blind difference, transported | 240 non-zero entries: u ≥ \|producer − reviewer\| and ≥ column × S, chart u ≥ transport. The 80 entries of the colour-zero component c_d are exact zeros (γ = 0), released with δ = 0; the reviewer's value there is its own rounding, ≤ 2.4e-18 S | R3 |
| R4 | documentation | the pilot values are in the producer files D1032_archived500_metric.json and D1032_authors1tev_metric.json, not in a file pilot_pentagon.json; hashes in `provenance.json`; not released. Every graph is keyed with its cell. Dashboard statuses are updated by the dashboard maintainers from this release | R4 |

The review's tick-off test for R3 asks for "producer allowance ≥ \|producer − reviewer\|" at all 320 entries. At the 80 exact colour zeros, this package keeps δ = 0 rather than stating a non-zero uncertainty on an exact zero. There the difference is the reviewer's floating-point rounding, at most 2.4e-18 S, below its own 1e-14 S comparison floor.

## Not covered

- D0431 [gg-two_loop_born-1] and D0432 [gg-two_loop_born-1]: longitudinal and total parts (not in the producer's release, not reviewed).
- **The five-point soft pilot**, host family Haf756e03a0: D1032 [gg-two_loop_born-1], D1577 [gg-two_loop_born-0], D0431 [gg-two_loop_born-0].
  - Route A, metric part, both events, only.
  - Not converged: the leading pole moves by 41% from n = 16 to 24 and by 33% from 24 to 32.
  - No second route. No value released.
- The other graphs of the six five-point soft families, and the 12 R-pilot graphs of stage two.
- Gluon + ghost pair sums (not shipped).
- The review did not check: longitudinal/total parts listed above; route B's code (its values were used as stored); a Ward check of its own Born; the mapping onto the two-loop families of arXiv:2312.08131.

## Files

- `results.json`: the release, built by `build.py` from the fixtures. No value is computed; uncertainties are restated as above.
- `fixtures/producer-F.json`, `fixtures/producer-S-metric.json`, `fixtures/producer-R-public.json`: the producer's values and allowances as received.
- `fixtures/review-compare-F.json`, `fixtures/review-compare-S-metric.json`: the review's comparison rows, with differences and allowances over S.
- `fixtures/graphs.json`: stable ids and cells.
- `review/`: record extract and the review's allowance script.
- `provenance.json`: sha256 of every file, of the public inputs it reads, and of the source files (by hash only).

## Verification

```
python -B verify.py               # all sections (about 2 s)
python -B verify.py --self-test   # also 14 corruptions, each rejected by its named sections
```

Standard library only, offline. It needs this directory, `../qqbar-topline-eight-bubble/results.json` and `../qqbar-bridge-partners/fixtures/{archived,authors1tev}-point.json`.

Sections:
- **files:** pins.
- **rebuild:** byte-identical `results.json`.
- **counts.**
- **values:** none changed.
- **R1, R1_review, R2, R3, R4:** the review's tick-off tests.
- **relation:** D071–D167 bitwise.
- **charts:** each chart is the exp(lε) transport of raw within u.
- **colour:** components add up to full colour within u.
- **privacy.**
