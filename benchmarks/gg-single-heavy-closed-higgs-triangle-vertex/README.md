# Closed-Higgs gluon/ghost triangle-vertex graphs in gluon fusion (18 graphs, bare, n_h^1 n_l^0)

> **Re-pin note (10 December 2026).** On 10 December 2026 a branch-cut defect in the numerical massive bubble of the shared [`sectors.py`](../gg-factorized-top-current/README.md) was corrected. The 33 diagrams of [gg-single-heavy-open-current](../gg-single-heavy-open-current/CORRECTIONS.md) were regenerated and the 61-route union of [gg-single-heavy-gluon-ghost](../gg-single-heavy-gluon-ghost/README.md) was rebuilt, so that package's `results.json` has new bytes (sha256 `928a3630…` → `258b9198…`). This package records that file as a repository input. This re-pin propagates the branch-cut correction: `provenance.json` was re-pinned with this package's own `python3 -B build.py --pin`, which updates that input hash and the hash of this README. **The verifier and `results.json` are unchanged.** **No published value of this package moved** (largest shift: zero).

Some two-loop graphs of $gg\to t\bar tH$ attach the Higgs to a closed top loop and correct one of the three-gluon vertices that connect it to the beams with a one-loop gluon or Faddeev–Popov ghost triangle. This package publishes all 18 of them: 6 gluon-loop and 12 ghost-loop directed routes.
<!-- BEGIN generated:headline -->
Their bare finite Born interference (raw 2Re ε⁰, all 18, μ = mₜ, opposite-beam polarization reference) is **-7.184384791e-07 ± 7.8e-20 GeV⁻²** at the archived 500 GeV event and **-3.754851286e-07 ± 1.7e-20 GeV⁻²** at the authors’ 1 TeV event.
<!-- END generated:headline -->
An independent review confirmed every central value. Its seven objections and five release conditions (REL-1…REL-5) are resolved here (see [Independent review](#independent-review)).

**Scope (REL-5).** This is the bare, Feynman-gauge ($\xi=1$, with FP ghosts), ’t Hooft–Veltman, $n_h^1 n_l^0$ subset of the 18 triangle-vertex routes **only**. It depends on the polarization reference (opposite beam, $\varepsilon^0=0$) and on the gauge, and no subtotal of it is gauge-invariant or physical. It is separate from the [52 closed-Higgs vacuum-polarization graphs](../gg-single-heavy-closed-higgs-vp/README.md), from the 18 four-gluon contact graphs (separate audit), from the 92 routes whose second loop contains an open-top propagator, from the released 61 open-Higgs routes, and from every other release. Nothing here may be added to any of them. No aggregate is published.

[Results](results.json) · [Verifier](verify.py) · [Census selection](selection.py) · [+i0 closed-top control](plus_i0.py) · [Producer replay](replay.py) · [Provenance](provenance.json) · [Fixture builder](build.py)

## Observable and conventions

- **Observable.** The bare two-loop Born interference $2\langle B|M^{(2)}\rangle$ in GeV⁻², summed over the 16 four-dimensional external helicities and SU(3) colour (basis $T^aT^b$, $T^bT^a$, $\delta$ with its Gram metric), without initial-state averages. `two_re` is 2 Re and `two_im` is 2 Im of the complex signed value. Orders ε⁻⁴…ε¹ are stored; ε⁻²…ε¹ carry results.
- **Scheme.** ’t Hooft–Veltman, Feynman gauge with FP ghosts, $g_s=g_{Htt}=1$, $iM=\sum$ diagrams. There are no counterterms, no IR subtraction and no one-loop square.
- **Measure.** The raw measure is $(i/16\pi^2)\,\mu^{2\epsilon}\,d^Dk/(i\pi^{D/2})$ per loop. The exp measure multiplies each loop by $e^{\gamma_E\epsilon}$, so the two-loop series by $e^{2\gamma_E\epsilon}$. The verifier checks exp = $e^{2\gamma_E\epsilon}$ raw for every graph.
- **Scale.** μ = mₜ and μ² = 1 GeV². Both are the producer’s own runs. The verifier checks the exact transport $M(\mu_b)_o=\sum_k M(\mu_a)_{o-k}\,(2\ln(\mu_b^2/\mu_a^2))^k/k!$ for every graph and helicity ($|2\ln|\approx 20.6$).
- **Flavour content.** Per unit $n_h$ (one closed top flavour) with $n_l=0$.
- **Polarizations.** $\varepsilon^0=0$ with the opposite beam as reference vector. This is the zero *time component* of the external gluon polarization vectors in the partonic frame. It is unrelated to the finite ε⁰ *Laurent coefficient* of the amplitude, which is non-zero and is the main result.
- **Events.** The archived 500 GeV point ($m_t=173.3$, $m_H=125$ GeV) and the authors’ 1 TeV point. They are the same events, with the same rational invariants, as the 52-graph release. The verifier requires the invariants of all four production runs to equal those of the 52-graph production fixtures.

## Graphs

[`selection.py`](selection.py) re-selects every graph from the pinned native census through the released 52-graph selector (`../gg-single-heavy-closed-higgs-vp/selection.py`). It uses only the standard library and reads nothing from the producer. The 18 are the closed-Higgs routes whose second loop has exactly three gluon or ghost propagators. The class follows from which external gluons sit on the triangle:

| class | triangle legs | one-loop parent (MadLoop class) | gluon routes | ghost routes (ghost-flow order) |
|---|---|---|---|---|
| A, `A_s_vertex` | g1, g2, s-channel gluon | TriangleS | D0766 D0767 | D0163 D0164 (g1→s→g2), D0168 D0169 (g1→g2→s) |
| B, `B_g1_vertex` | g1, $R_2$ line, K line | TriangleR2 | D0831 D0834 | D0182 D0185 (g1→K→R2), D0188 D0191 (g1→R2→K) |
| C, `C_g2_vertex` | g2, $R_1$ line, K line | TriangleR1 | D0873 D0876 | D0210 D0213 (g2→K→R1), D0216 D0219 (g2→R1→K) |

Here $s=(p_1+p_2)^2$, $K=(p_3+p_4)^2$ is the closed-top-to-$t\bar t$ line, and $R_{1,2}=(P-p_{2,1})^2<0$. Each pair in the table differs only in the direction of the closed top. Directed IDs are in `results.json → inventory.graphs`.

- **Route weights.** The gluon routes carry −1 (closed top sign, AutG = 1). The ghost routes carry +1 (top sign times ghost sign).
- **Partition.** The 180 closed-Higgs routes split into 52 vacuum-polarization + 18 triangle-vertex (this package) + 18 four-gluon contact + 92 open-top routes. The verifier requires the four sets to be disjoint by directed ID and their union to be the 180. The 18 share no ID with the 778 coupled routes, the 61 open-Higgs routes or the released 61.
- **No scaleless graph.** All 18 have six unit propagator powers and rank 6.
- **Orientation partners.** The two closed-top orientations of each pair are equal per helicity (verified to 1.2e-15). The two ghost-flow orientations of a class are equal on the transverse external states used here (5.6e-14). They are not equal as tensors: they differ by terms proportional to a leg momentum, which vanish against transverse polarizations. This is the ghost-flow longitudinal difference noted by the review.

## Results

All values are in GeV⁻² (raw measure unless stated). Every non-zero component carries its own absolute error, 2Re and 2Im separately (see [Errors](#errors)). `0 (exact)` marks an analytic zero (see [Analytic zeros](#analytic-zeros)). Every class, every class split into gluon and ghost, the 6-gluon and 12-ghost sums and all 18 graphs are stored for both events, both scales, raw and exp, 2Re and 2Im, ε⁻⁴…ε¹ in [`results.json`](results.json) (`points`, `per_graph`). Per-helicity series are in the fixtures. `python -B verify.py --graph D0766` prints one graph.

<!-- BEGIN generated:raw -->
| event, scale | set | 2Re ε⁻² | 2Re ε⁻¹ | **2Re ε⁰** | 2Im ε⁰ | 2Re ε¹ |
|---|---|---:|---:|---:|---:|---:|
| 500 GeV, μ = mₜ | A (s vertex) | +1.579006423e-07 ± 6.4e-21 | +1.260844719e-06 ± 4.3e-20 | -1.173393170e-06 ± 7.1e-20 | +3.344826817e-06 ± 1.1e-19 | -5.093633523e-06 ± 1.7e-19 |
|  | B (g1 vertex) | 0 (exact) | +6.689690174e-08 ± 2.1e-21 | +3.668626492e-07 ± 4.5e-21 | -5.197888041e-08 ± 4.5e-21 | +2.280227751e-07 ± 3.5e-21 |
|  | C (g2 vertex) | 0 (exact) | -2.026759561e-10 ± 5.2e-22 | +8.809204138e-08 ± 1.7e-21 | -1.113568658e-07 ± 1.7e-21 | +1.652549958e-07 ± 2.3e-21 |
|  | **all 18** | +1.579006423e-07 ± 6.4e-21 | +1.327538945e-06 ± 4.5e-20 | -7.184384791e-07 ± 7.8e-20 | +3.181491071e-06 ± 1.2e-19 | -4.700355752e-06 ± 1.8e-19 |
| 500 GeV, μ² = 1 GeV² | A (s vertex) | +1.579006423e-07 ± 6.4e-21 | -1.995081807e-06 ± 1.7e-19 | +6.396626736e-06 ± 2.3e-18 | -5.666728889e-05 ± 2.4e-18 | +5.641975586e-05 ± 2.0e-17 |
|  | B (g1 vertex) | 0 (exact) | +6.689690174e-08 ± 2.1e-21 | -1.012557939e-06 ± 4.8e-20 | +3.646715852e-06 ± 4.7e-20 | +6.885172463e-06 ± 5.4e-19 |
|  | C (g2 vertex) | 0 (exact) | -2.026759561e-10 ± 5.2e-22 | +9.227123921e-08 ± 1.2e-20 | +7.156535637e-07 ± 1.1e-20 | -1.694299155e-06 ± 1.5e-19 |
|  | **all 18** | +1.579006423e-07 ± 6.4e-21 | -1.928387581e-06 ± 1.8e-19 | +5.476340036e-06 ± 2.4e-18 | -5.230491947e-05 ± 2.4e-18 | +6.161062917e-05 ± 2.1e-17 |
| 1 TeV, μ = mₜ | A (s vertex) | +1.944816386e-08 ± 6.5e-22 | +1.063791799e-08 ± 1.6e-21 | -3.549047022e-07 ± 1.2e-20 | -1.435907380e-07 ± 7.3e-21 | +5.654356446e-07 ± 2.0e-20 |
|  | B (g1 vertex) | 0 (exact) | -4.707606738e-08 ± 8.6e-22 | +9.118991554e-08 ± 2.8e-21 | +1.315493760e-07 ± 2.8e-21 | -3.661306500e-07 ± 5.9e-21 |
|  | C (g2 vertex) | 0 (exact) | +2.998690022e-08 ± 8.2e-22 | -1.117703420e-07 ± 1.8e-21 | -4.584253299e-08 ± 1.8e-21 | +2.633891216e-07 ± 3.6e-21 |
|  | **all 18** | +1.944816386e-08 ± 6.5e-22 | -6.451249171e-09 ± 3.3e-21 | -3.754851286e-07 ± 1.7e-20 | -5.788389497e-08 ± 1.2e-20 | +4.626941162e-07 ± 3.0e-20 |
| 1 TeV, μ² = 1 GeV² | A (s vertex) | +1.944816386e-08 ± 6.5e-22 | -3.911444977e-07 ± 1.5e-20 | +3.575565389e-06 ± 1.8e-19 | -5.072466832e-06 ± 1.9e-19 | -1.841254181e-05 ± 1.6e-18 |
|  | B (g1 vertex) | 0 (exact) | -4.707606738e-08 ± 8.6e-22 | +1.063741166e-06 ± 2.1e-20 | +1.871249547e-07 ± 1.9e-20 | -1.229607435e-05 ± 2.5e-19 |
|  | C (g2 vertex) | 0 (exact) | +2.998690022e-08 ± 8.2e-22 | -7.312740286e-07 ± 1.9e-20 | -3.188646563e-07 ± 1.8e-20 | +8.971676603e-06 ± 2.1e-19 |
|  | **all 18** | +1.944816386e-08 ± 6.5e-22 | -4.082336649e-07 ± 1.7e-20 | +3.908032526e-06 ± 2.2e-19 | -5.204206534e-06 ± 2.3e-19 | -2.173693955e-05 ± 2.0e-18 |
<!-- END generated:raw -->

**All 18, exp measure**

<!-- BEGIN generated:exp -->
| event, scale | 2Re ε⁻¹ | 2Im ε⁻¹ | **2Re ε⁰** | 2Im ε⁰ | 2Re ε¹ | 2Im ε¹ |
|---|---:|---:|---:|---:|---:|---:|
| 500 GeV, μ = mₜ | +1.509824394e-06 ± 5.3e-20 | +2.323750551e-07 ± 4.3e-20 | +9.193320871e-07 ± 1.3e-19 | +3.592649637e-06 ± 1.6e-19 | -4.604641310e-06 ± 3.0e-19 | +3.620650723e-06 ± 2.5e-19 |
| 500 GeV, μ² = 1 GeV² | -1.746102133e-06 ± 1.8e-19 | +4.654277805e-06 ± 2.0e-19 | +3.355367013e-06 ± 2.6e-18 | -4.678897783e-05 ± 2.6e-18 | +6.668818433e-05 ± 2.4e-17 | +2.922984084e-04 ± 2.4e-17 |
| 1 TeV, μ = mₜ | +1.600032050e-08 ± 4.1e-21 | +1.304660876e-07 ± 6.4e-21 | -3.699732551e-07 ± 2.1e-20 | +9.961430609e-08 ± 1.9e-20 | +2.991040380e-08 ± 5.1e-20 | -5.126771407e-07 ± 4.4e-20 |
| 1 TeV, μ² = 1 GeV² | -3.857820952e-07 ± 1.7e-20 | +3.438938359e-07 ± 1.6e-20 | +3.449714192e-06 ± 2.4e-19 | -4.800320653e-06 ± 2.5e-19 | -1.749242635e-05 ± 2.3e-18 | +4.045268967e-05 ± 2.5e-18 |
<!-- END generated:exp -->

**Signed graphs at μ = mₜ (raw).** The weights are included. Orientation partners are equal, so the class totals are twice the sum of one row of each pair.

<!-- BEGIN generated:per_graph -->
| graph | class | loop | weight | 500 GeV 2Re ε⁰ | 500 GeV 2Im ε⁰ | 1 TeV 2Re ε⁰ | 1 TeV 2Im ε⁰ | 1 TeV 2Re ε⁻¹ |
|---|---|---|---:|---:|---:|---:|---:|---:|
| D0766 | A | g | -1 | -6.251314829e-07 | +1.657618205e-06 | -1.781680252e-07 | -7.523514185e-08 | +4.778732223e-09 |
| D0767 | A | g | -1 | -6.251314829e-07 | +1.657618205e-06 | -1.781680252e-07 | -7.523514185e-08 | +4.778732223e-09 |
| D0168 | A | gh | +1 | +1.921744903e-08 | +7.397601517e-09 | +3.578370509e-10 | +1.719886432e-09 | +2.701133869e-10 |
| D0169 | A | gh | +1 | +1.921744903e-08 | +7.397601517e-09 | +3.578370509e-10 | +1.719886432e-09 | +2.701133869e-10 |
| D0163 | A | gh | +1 | +1.921744903e-08 | +7.397601517e-09 | +3.578370509e-10 | +1.719886432e-09 | +2.701133869e-10 |
| D0164 | A | gh | +1 | +1.921744903e-08 | +7.397601517e-09 | +3.578370509e-10 | +1.719886432e-09 | +2.701133869e-10 |
| D0831 | B | g | -1 | +1.868042043e-07 | -1.938498975e-08 | +4.528898671e-08 | +7.341086311e-08 | -2.015373348e-08 |
| D0834 | B | g | -1 | +1.868042043e-07 | -1.938498975e-08 | +4.528898671e-08 | +7.341086311e-08 | -2.015373348e-08 |
| D0182 | B | gh | +1 | -1.686439843e-09 | -3.302225225e-09 | +1.529855315e-10 | -3.818087560e-09 | -1.692150104e-09 |
| D0185 | B | gh | +1 | -1.686439843e-09 | -3.302225225e-09 | +1.529855315e-10 | -3.818087560e-09 | -1.692150104e-09 |
| D0188 | B | gh | +1 | -1.686439843e-09 | -3.302225225e-09 | +1.529855315e-10 | -3.818087560e-09 | -1.692150104e-09 |
| D0191 | B | gh | +1 | -1.686439843e-09 | -3.302225225e-09 | +1.529855315e-10 | -3.818087560e-09 | -1.692150104e-09 |
| D0873 | C | g | -1 | +4.565144659e-08 | -5.335976532e-08 | -5.720558111e-08 | -2.286055657e-08 | +1.556121998e-08 |
| D0876 | C | g | -1 | +4.565144659e-08 | -5.335976532e-08 | -5.720558111e-08 | -2.286055657e-08 | +1.556121998e-08 |
| D0210 | C | gh | +1 | -8.027129530e-10 | -1.159333797e-09 | +6.602050622e-10 | -3.035496414e-11 | -2.838849330e-10 |
| D0213 | C | gh | +1 | -8.027129530e-10 | -1.159333797e-09 | +6.602050622e-10 | -3.035496414e-11 | -2.838849330e-10 |
| D0216 | C | gh | +1 | -8.027129530e-10 | -1.159333797e-09 | +6.602050622e-10 | -3.035496414e-11 | -2.838849330e-10 |
| D0219 | C | gh | +1 | -8.027129530e-10 | -1.159333797e-09 | +6.602050622e-10 | -3.035496414e-11 | -2.838849330e-10 |
<!-- END generated:per_graph -->

## Errors

The producer’s quoted uncertainties are **replaced**. Each published component carries an absolute radius $u = u_{\rm quad} + u_{\rm kin} + u_{\rm sto}$, built from shipped data only and recomputed by the verifier:

- **Quadrature, $u_{\rm quad}$ (an estimate).** $2\times\sum_{\rm graphs}|2(\text{prod}-\text{var})|$, separately for 2Re and 2Im, at μ = mₜ raw. Here var is the producer’s variation run with 56/64 real/complex Gauss–Legendre points and a fixed contour depth λ = 4 instead of 40/48 and automatic λ. The factor 2 on ⟨B|M2⟩ is the one the candidate omitted (OBJ-1). The safety factor 2 is the review’s rule. The sum over graphs is taken before any cancellation between graphs, so offsetting graph errors cannot shrink the radius.
- **Kinematic floor, $u_{\rm kin}$ (an estimate).** $10^{-14}\times L$, where $L=\sum_{\rm graphs}\sum_{\rm helicities}|2M_{gh}|$ is the pre-cancellation size of the component (complex modulus). It covers the momentum-conservation and on-shell ambiguity of the binary64 event fixtures: the reviewer measured shifts of 2.7–3.8e-15 relative on classes B/C at the archived event and ≤4.9e-16 at 1 TeV (OBJ-3). The quadrature error does not see this, since both runs use the same invariants. Using $L$ instead of the component itself keeps the floor honest where a component is small through cancellation (e.g. 1 TeV 2Re ε⁻¹; see below).
- **Storage, $u_{\rm sto}$ (exact bound).** $2^{-52}\times L$ of the file itself: binary64 storage of the per-helicity values, not propagated.
- **Transport.** $u_{\rm quad}$ and $u_{\rm kin}$ are propagated linearly, never in quadrature: to μ² = 1 GeV² with $|2\ln(\mu^2/m_t^2)|^k/k!$ and to exp with $(2\gamma_E)^k/k!$, over all lower orders. All subtotals add graph-level radii linearly, so $u(\text{all 18})\ge u(\text{class})$ always (verified for all 96 entries).
- **Analytic zeros** carry no radius and are published as exact 0.

The two estimated parts are tested, not assumed. The test reference is the reviewer’s independent 32-digit evaluation (audit_04b: a real-u integration of the closed top on a smooth S-shaped contour through massive order ε³, self-converged to ≤2.5e-16 at the archived event and ≤5.3e-16 at 1 TeV). Its true errors exceed no radius in any of the **320 complex entries** (4 event/scale points × raw/exp × 10 buckets × ε⁻²…ε¹). That is **512 non-zero components**, 224 of them in the 128 class/total entries. The largest ratio true error / radius is 0.34. The review’s minimal REL-1 rule, $\max(2\cdot|2\Delta_c|,\,10^{-14}|2c|)$ per class, never exceeds the radius here. Even the tightest radius is about three times the true error. The radii are conservative bounds, not a statistical confidence level.

What informed the two estimates: the 0.98× ratio between the true error and |prod − var| when var is 30× more accurate (review, OBJ-1), hence the factor 2, and the fixture shifts above for the floor. What the test shows: dropping the floor fails (an ε⁻¹ entry of class B at the archived event is exceeded), and so does a floor relative to the cancelled component instead of $L$. The verifier also requires production and variation to agree to better than 1e-12 of $L$ for every graph and component (observed ≤1.8e-14), so that $u_{\rm quad}$ remains a meaningful difference and cannot be inflated by a wrong production run.

**Radii, raw** (the ε⁻² 2Im radii and all exp radii are in `results.json`)

<!-- BEGIN generated:errors -->
| event, scale | set | u 2Re ε⁻² | u 2Re ε⁻¹ | u 2Im ε⁻¹ | u 2Re ε⁰ | u 2Im ε⁰ | u 2Re ε¹ | u 2Im ε¹ |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| 500, mₜ | A | 6.4e-21 | 4.3e-20 | 3.2e-20 | 7.1e-20 | 1.1e-19 | 1.7e-19 | 8.4e-20 |
|  | B | 0 | 2.1e-21 | 2.1e-21 | 4.5e-21 | 4.5e-21 | 3.5e-21 | 3.5e-21 |
|  | C | 0 | 5.2e-22 | 4.7e-22 | 1.7e-21 | 1.7e-21 | 2.3e-21 | 2.3e-21 |
|  | all 18 | 6.4e-21 | 4.5e-20 | 3.5e-20 | 7.8e-20 | 1.2e-19 | 1.8e-19 | 8.9e-20 |
| 500, 1 GeV² | A | 6.4e-21 | 1.7e-19 | 1.9e-19 | 2.3e-18 | 2.4e-18 | 2.0e-17 | 2.0e-17 |
|  | B | 0 | 2.1e-21 | 2.1e-21 | 4.8e-20 | 4.7e-20 | 5.4e-19 | 5.3e-19 |
|  | C | 0 | 5.2e-22 | 4.7e-22 | 1.2e-20 | 1.1e-20 | 1.5e-19 | 1.4e-19 |
|  | all 18 | 6.4e-21 | 1.8e-19 | 1.9e-19 | 2.4e-18 | 2.4e-18 | 2.1e-17 | 2.1e-17 |
| 1000, mₜ | A | 6.5e-22 | 1.6e-21 | 4.3e-21 | 1.2e-20 | 7.3e-21 | 2.0e-20 | 1.7e-20 |
|  | B | 0 | 8.6e-22 | 7.7e-22 | 2.8e-21 | 2.8e-21 | 5.9e-21 | 5.9e-21 |
|  | C | 0 | 8.2e-22 | 7.9e-22 | 1.8e-21 | 1.8e-21 | 3.6e-21 | 3.6e-21 |
|  | all 18 | 6.5e-22 | 3.3e-21 | 5.9e-21 | 1.7e-20 | 1.2e-20 | 3.0e-20 | 2.7e-20 |
| 1000, 1 GeV² | A | 6.5e-22 | 1.5e-20 | 1.4e-20 | 1.8e-19 | 1.9e-19 | 1.6e-18 | 1.8e-18 |
|  | B | 0 | 8.6e-22 | 7.7e-22 | 2.1e-20 | 1.9e-20 | 2.5e-19 | 2.3e-19 |
|  | C | 0 | 8.2e-22 | 7.9e-22 | 1.9e-20 | 1.8e-20 | 2.1e-19 | 2.1e-19 |
|  | all 18 | 6.5e-22 | 1.7e-20 | 1.5e-20 | 2.2e-19 | 2.3e-19 | 2.0e-18 | 2.2e-18 |
<!-- END generated:errors -->

**Before and after, μ = mₜ raw.** "Before" is the producer handoff’s single quoted number per entry, $|x-y|$ of the undoubled ⟨B|M2⟩, complex modulus, given only for μ = mₜ raw. The true error is the complex modulus against the independent reference. The candidate’s radii are exceeded in **32 of 32** entries, and in **14 of 32** even when doubled (11 of them were literal zeros; at the archived ε⁻¹, u(all) was below u(A)). The verifier recomputes both counts.

<!-- BEGIN generated:before_after -->
| event | set | order | true error (complex) | before: quoted | ratio | after: u 2Re / u 2Im | ratio after (worst part) |
|---|---|---:|---:|---:|---:|---:|---:|
| 500 | A | -2 | 2.75e-21 | 1.43e-21 | 1.92 | 6.4e-21 / 7.4e-21 | 0.29 |
| 500 | A | -1 | 1.49e-20 | 7.79e-21 | 1.92 | 4.3e-20 / 3.2e-20 | 0.30 |
| 500 | A | 0 | 3.75e-20 | 1.93e-20 | 1.94 | 7.1e-20 / 1.1e-19 | 0.31 |
| 500 | A | 1 | 5.58e-20 | 2.83e-20 | 1.97 | 1.7e-19 / 8.4e-20 | 0.32 |
| 500 | B | -2 | 4.73e-39 | 3.52e-39 | 1.34 | exact 0 | — |
| 500 | B | -1 | 5.11e-22 | 0.00e+00 | ∞ | 2.1e-21 / 2.1e-21 | 0.23 |
| 500 | B | 0 | 1.10e-21 | 0.00e+00 | ∞ | 4.5e-21 / 4.5e-21 | 0.24 |
| 500 | B | 1 | 8.84e-22 | 0.00e+00 | ∞ | 3.5e-21 / 3.5e-21 | 0.24 |
| 500 | C | -2 | 2.15e-40 | 1.59e-40 | 1.35 | exact 0 | — |
| 500 | C | -1 | 1.19e-22 | 0.00e+00 | ∞ | 5.2e-22 / 4.7e-22 | 0.25 |
| 500 | C | 0 | 4.24e-22 | 0.00e+00 | ∞ | 1.7e-21 / 1.7e-21 | 0.19 |
| 500 | C | 1 | 5.65e-22 | 0.00e+00 | ∞ | 2.3e-21 / 2.3e-21 | 0.21 |
| 500 | all | -2 | 2.75e-21 | 1.43e-21 | 1.92 | 6.4e-21 / 7.4e-21 | 0.29 |
| 500 | all | -1 | 1.47e-20 | 7.76e-21 | 1.90 | 4.5e-20 / 3.5e-20 | 0.29 |
| 500 | all | 0 | 3.62e-20 | 1.94e-20 | 1.87 | 7.8e-20 / 1.2e-19 | 0.29 |
| 500 | all | 1 | 5.41e-20 | 2.83e-20 | 1.91 | 1.8e-19 / 8.9e-20 | 0.30 |
| 1000 | A | -2 | 1.79e-22 | 1.20e-22 | 1.49 | 6.5e-22 / 4.5e-22 | 0.24 |
| 1000 | A | -1 | 1.06e-21 | 7.18e-22 | 1.48 | 1.6e-21 / 4.3e-21 | 0.24 |
| 1000 | A | 0 | 3.07e-21 | 2.10e-21 | 1.46 | 1.2e-20 / 7.3e-21 | 0.23 |
| 1000 | A | 1 | 5.93e-21 | 3.96e-21 | 1.50 | 2.0e-20 / 1.7e-20 | 0.24 |
| 1000 | B | -2 | 4.57e-40 | 1.84e-40 | 2.49 | exact 0 | — |
| 1000 | B | -1 | 2.08e-23 | 0.00e+00 | ∞ | 8.6e-22 / 7.7e-22 | 0.02 |
| 1000 | B | 0 | 4.77e-23 | 0.00e+00 | ∞ | 2.8e-21 / 2.8e-21 | 0.01 |
| 1000 | B | 1 | 1.67e-22 | 0.00e+00 | ∞ | 5.9e-21 / 5.9e-21 | 0.03 |
| 1000 | C | -2 | 2.79e-39 | 7.88e-40 | 3.55 | exact 0 | — |
| 1000 | C | -1 | 1.33e-23 | 0.00e+00 | ∞ | 8.2e-22 / 7.9e-22 | 0.02 |
| 1000 | C | 0 | 2.73e-23 | 0.00e+00 | ∞ | 1.8e-21 / 1.8e-21 | 0.02 |
| 1000 | C | 1 | 5.29e-23 | 6.62e-24 | 8.00 | 3.6e-21 / 3.6e-21 | 0.01 |
| 1000 | all | -2 | 1.79e-22 | 1.20e-22 | 1.49 | 6.5e-22 / 4.5e-22 | 0.24 |
| 1000 | all | -1 | 1.06e-21 | 7.18e-22 | 1.48 | 3.3e-21 / 5.9e-21 | 0.18 |
| 1000 | all | 0 | 3.06e-21 | 2.10e-21 | 1.45 | 1.7e-20 / 1.2e-20 | 0.17 |
| 1000 | all | 1 | 5.93e-21 | 3.98e-21 | 1.49 | 3.0e-20 / 2.7e-20 | 0.16 |
<!-- END generated:before_after -->

**The 1 TeV pole cancellation.** The total raw 2Re ε⁻¹ at 1 TeV, μ = mₜ is a genuine 13.6-fold cancellation between classes and 14.1-fold between helicities. It is still a well-determined number, because the radius is set by the pre-cancellation size and the true error is far below it:

<!-- BEGIN generated:pole_cancellation -->
| 1 TeV, μ = mₜ, raw 2Re ε⁻¹ | value | radius |
|---|---:|---:|
| A_s_vertex | +1.063791799e-08 | 1.6e-21 |
| B_g1_vertex | -4.707606738e-08 | 8.6e-22 |
| C_g2_vertex | +2.998690022e-08 | 8.2e-22 |
| all_selected | -6.451249171e-09 | 3.3e-21 |
| cancellation: sum of abs(class) / abs(total) | 13.59 | |
| cancellation: sum of abs(helicity) / abs(total) | 14.11 | |
<!-- END generated:pole_cancellation -->

**Largest radii relative to the value** (every point, measure and part):

<!-- BEGIN generated:largest -->
| point, measure, set, order, part | value | radius | radius / abs(value) | true error / radius |
|---|---:|---:|---:|---:|
| 1 TeV, μ = mₜ, exp, A_s_vertex, 2Im ε^0 | +1.756567348e-09 | 1.3e-20 | 7.2e-12 | 0.01 |
| 500 GeV, μ = mₜ, raw, C_g2_vertex, 2Re ε^-1 | -2.026759561e-10 | 5.2e-22 | 2.6e-12 | 0.01 |
| 1 TeV, μ = mₜ, exp, all_selected, 2Re ε^1 | +2.991040380e-08 | 5.1e-20 | 1.7e-12 | 0.03 |
| 500 GeV, μ² = 1 GeV², exp, all_selected, 2Re ε^0 | +3.355367013e-06 | 2.6e-18 | 7.7e-13 | 0.02 |
| 500 GeV, μ² = 1 GeV², exp, A_s_vertex, 2Re ε^0 | +4.198659809e-06 | 2.5e-18 | 6.0e-13 | 0.02 |
| 1 TeV, μ = mₜ, raw, all_selected, 2Re ε^-1 | -6.451249171e-09 | 3.3e-21 | 5.2e-13 | 0.02 |
<!-- END generated:largest -->

## Analytic zeros

The stored series contain numerical dust where the result vanishes identically. Those components are published as exact 0 with no radius. The tags are not numerical judgements; each follows from the graph’s structure and is checked against the dust bound:

| orders / part | graphs | reason |
|---|---|---|
| ε⁻⁴, ε⁻³ (both parts) | all 18 | at most one UV and one soft pole in a one-loop vertex times a finite closed top |
| ε⁻² (both parts), each helicity | all except the two class-A gluon graphs | only the gluon triangle at the s-channel vertex has a soft-collinear double pole (two on-shell external gluons on a massless triangle); the ghost and the B/C vertices have at most $1/\epsilon$ |
| Im ε⁻¹, after the helicity sum | the eight B/C ghost graphs | real UV pole coefficient times a closed top that is below threshold and real. Individual helicities are complex (up to 4.8% of the graph scale); only the sum is real |

The largest stored dust on a tagged component is 2.3e-32 relative to the graph’s scale; the smallest untagged component is 2.1e-4. The independent reference vanishes on every tagged component to 1.9e-35. The engine expresses two-scale triangles as $c_A(D)I_2(R)+c_B(D)I_2(K)$, whose spurious $1/\epsilon^2$ poles cancel only numerically, which is where the dust comes from.

## Independent evidence and its scope

- **Blind prediction.** Before seeing any producer number, the reviewer froze predictions for all four event/scale points, both measures, all three classes and all 16 helicities (`fixtures/review-blind-predictions.json.gz`, sha256 `08485e78…30d2`). Against the frozen production they agree to ≤4.5e-12 relative everywhere except class A at the archived event (≤2.7e-8). The blind archived class-A integration used a contour with a kink near $K/4m_t^2=1.021$, so its own error was 3e-9…1e-7. It is kept as a historical record; it is not the error reference.
- **High-precision reference.** The reviewer’s post-exposure 32-digit smooth-contour evaluation (audit_04b) is the error reference above. For class A it carries the massive closed top through **ε³**. This matters: dropping the top’s ε² term shifts class A ε⁰ by 14% (archived) and 19% (1 TeV), and dropping ε³ shifts the all-18 ε¹ by 9% and 8%. The production values therefore depend on massive-parent orders that MadLoop does not test. The closed-top transversality holds to 3.6e-17 at every order.
- **MadLoop** checks the ε⁰ coefficients of the undressed one-loop parents. The largest per-helicity difference as a fraction of the Born is 2.26e-15 at 500 GeV and 3.85e-15 at 1 TeV. The largest relative differences in the class sums are 2.14e-12 and 8.16e-13, respectively. The parent poles vanish exactly.
- **Coincident scales and the one-scale limit (formal domain).** The producer’s two-scale triangle engine expands in the two virtualities $A$, $B$ of the off-shell legs and raises an error at exactly $A=B$; it does not implement the coincident limit. No graph at either event has $A=B$, so production never enters that case. The reviewer showed the limit is smooth (the difference falls linearly, 6e-13 relative at $\delta=10^{-12}$). Class A has two on-shell legs: there a one-invariant form is used, and it equals the 52-graph campaign’s vertex engine symbolically (V2, six cases). Its Laurent series cannot be obtained by sending $A\to0$ at fixed ε, because the $\ln(-A)$ becomes the extra $1/\epsilon$ of the class-A gluon’s $1/\epsilon^2$ (the reviewer’s fixed-ε test still differs by 2.5e-4 at $A/|B|=10^{-12}$).
- **Required ε depth.** The class-A gluon vertex starts at ε⁻², so its ε⁰ needs the massive closed top through ε², and ε¹ needs ε³. All other graphs start at ε⁻¹ and need one order less. Production agrees with the reviewer’s ε³-deep reference to about 1e-14, and the shipped `sewing` record of each graph shows what truncating the closed top at ε⁰ or ε¹ would change (a corruption the verifier rejects).
- **Exact-D vertex form factors.** The reviewer derived the 14-tensor gluon and ghost triangle form factors from the Feynman rules in exact D. The producer’s engine equals a Passarino–Veltman reduction exactly in 144 comparisons (D = 5…8) with zero PV residual (V1). Routing shifts (V3) and the closed-top orientation (V5) leave the vertex unchanged exactly.
- **No gauge-invariant subtotal.** The reviewer found none. The gluon/ghost split, the classes and the 18-graph total all change with the polarization reference (see [Controls](#controls)).

## Controls

Every control is a full producer run at the archived event, μ = mₜ, unless stated. None is part of the results.

**The closed-top sheet: massive- and massless-loop controls.** Two different loops carry an $i0$:

- **Massless loop (the vertex triangle).** `conj_bubble` conjugates the massless one-loop integrals (+i0 on the vertex). Classes B and C come out as the exact complex conjugate of production (to 2.9e-33), because their closed top (legs $p_{2}$ or $p_1$, $R_{2}$ or $R_1$, and $H$) is below threshold and real, so the massless loop carries all their phases. Class A changes non-trivially, since its closed top has a cut of its own.
- **Massive loop (the closed top), corrected.** For classes with a physical cut through the closed top (class A: $s$ and $K$ above $4m_t^2$), the closed-top integrals on the +i0 sheet must equal the complex conjugate of the −i0 integrals. [`plus_i0.py`](plus_i0.py) evaluates them by reversing the contour deformation consistently: $\lambda\to-\lambda$ in the contour $Z$, its Jacobian, the numerator powers $x^n$ and $\Delta(Z)$ together, with the principal logarithm. It also evaluates them by conjugating the −i0 atoms directly. Per graph and helicity the two routes agree to <1e-13, and every class-A atom equals the conjugate of its −i0 atom exactly (difference 0). B and C are unchanged (to 1e-14 of their scale), since their closed top is below threshold. The corrected class values agree with the reviewer’s independent +i0 values (audit_05) to the table’s last column:

<!-- BEGIN generated:plus_i0 -->
| event | set | production −i0: 2Re ε⁰, 2Im ε⁰ | corrected +i0 control: 2Re ε⁰, 2Im ε⁰ | reviewer's +i0 (max rel. diff.) |
|---|---|---|---|---:|
| 500 GeV | A_s_vertex | -1.17339e-06, +3.34483e-06 | +1.04351e-07, +3.44295e-07 | 1e-14 |
| 500 GeV | B_g1_vertex | +3.66863e-07, -5.19789e-08 | +3.66863e-07, -5.19789e-08 | 1e-14 |
| 500 GeV | C_g2_vertex | +8.80920e-08, -1.11357e-07 | +8.80920e-08, -1.11357e-07 | 1e-14 |
| 500 GeV | all_selected | -7.18438e-07, +3.18149e-06 | +5.59306e-07, +1.80959e-07 | 1e-14 |
| 1 TeV | A_s_vertex | -3.54905e-07, -1.43591e-07 | +8.97486e-08, +6.50677e-09 | 7e-15 |
| 1 TeV | B_g1_vertex | +9.11899e-08, +1.31549e-07 | +9.11899e-08, +1.31549e-07 | 7e-15 |
| 1 TeV | C_g2_vertex | -1.11770e-07, -4.58425e-08 | -1.11770e-07, -4.58425e-08 | 7e-15 |
| 1 TeV | all_selected | -3.75485e-07, -5.78839e-08 | +6.91681e-08, +9.22136e-08 | 7e-15 |
<!-- END generated:plus_i0 -->

- **The superseded massive-loop control.** The producer’s original `conj_massive` run used `atoms_g`’s `conj_i0` option, which conjugates only $\Delta(Z)$ and keeps the −i0 contour and Jacobian. That integrand is not holomorphic and is not the +i0 branch. At the archived event its individual class-A atoms differ from the true +i0 atoms by 3.9–9.5% (one, 150%), and the class-A ε⁰ by **35.1%** (all 18: **21.5%**); `plus_i0.py` logs the same per-atom comparison at 1 TeV (103–143%), where no old control was run. It is shipped unchanged as `fixtures/producer-controls-conj_massive-archived-mt.json.gz`, marked superseded in `fixtures/pins.json`, and the verifier reproduces both percentages. Production never used this option.
- **Polarization reference.** With the top momentum as reference instead of the opposite beam, the Born is unchanged (1e-16) but the subset is not: raw 2Re ε⁰ changes by 2.4% (A), 0.05% (B), 0.5% (C) and 4.0% (all 18) at the archived event, and by 115%, 67%, 195% and 151% at 1 TeV, where several classes change sign. This is the gauge dependence of a partial set, not an error. It is why the results must not be combined with anything else.
- **Slavnov–Taylor contractions.** The producer’s ST checks (V4) contract the triangle with leg momenta. The review showed why they cannot replace a transverse check: the double contraction is blind to every transverse change (+10× the tree vertex or the four-gluon contacts give no ST change), it fires on purely longitudinal changes with no physical effect, and in this gauge both the class-A gluon and ghost contributions vanish individually, so it is blind to class A altogether. The class-A single contraction vanishes, but so does that of the controls (ghost sign flipped, gluon doubled). The ST checks are shipped as producer evidence only.
- **Other controls.** Flipping the ghost sign changes the all-18 ε⁰ by 4.2%. Replacing the g1 polarization by $p_1$ removes class C exactly (g1 couples to the conserved closed-top current there). Scaling $m_t$ by 1.01 and the n56/m64/λ4 quadrature variation are also shipped.

## Independent review

The review (`fixtures/review-milestone.json.gz`, sha256 `161608054d86…1195`, with redacted machine paths) confirmed every central value and raised seven objections and five release conditions. Their disposition:

| item | finding | resolution here |
|---|---|---|
| OBJ-1 / REL-1 | quoted radius omits the factor 2; 32/32 μ = mₜ raw entries exceeded, 14/32 even doubled | new componentwise radii; 0 of 512 non-zero components exceeded |
| OBJ-2 | no radii for μ² = 1, exp or separate 2Re/2Im; README bounds violated up to 100×; u(all) < u(A) | all four points, both measures and parts; linear transport and subtotals |
| OBJ-3 | literal zero radii on B/C | kinematic floor and storage bound on every non-zero component |
| OBJ-4 / REL-3 | non-holomorphic `conj_massive` control | holomorphic +i0 control, two routes, atom identity, effect of the old control quantified |
| OBJ-5 | no producer anchor for class A positive orders | reviewer’s ε³ massive-parent anchor shipped and used as the error reference |
| OBJ-6 / REL-4 | non-portable paths, no replay, unpinned imports, key `per_graph_eps0` | portable [`replay.py`](replay.py) with every import hash-checked; `per_graph` with all orders ε⁻⁴…ε¹ |
| OBJ-7 | dust on analytic zeros; 1 TeV ε⁻¹ cancellation | [zero tags](#analytic-zeros); cancellation table |
| REL-2 | prose bounds contradict the data | every table in this README is generated from `results.json` and checked by the verifier |
| REL-5 | scope | the scope paragraph at the top, and `results.json → scope` |

The review’s own scripts and outputs (audits 01–06) are shipped in `fixtures/review-*.json.gz`. `replay.py --run review` reruns audits 02, 03, 04, 04b and 05 from public files only. Audit 01 reads private sister milestones and is shipped as cached output.

## Verification

`python -B verify.py` uses only the standard library. It reproduces every published number from the fixtures and checks:

- every pin: fixtures, the producer record, the review files and scripts, and the public repository inputs;
- no private machine path or user name in any shipped file, including compressed ones;
- the 18-graph selection and the 180-route partition, equal to the producer’s selection;
- run arguments, events, scales and quadrature settings of every fixture;
- helicity closure, subset sums, the exp law and the μ law for every graph and helicity;
- orientation symmetries and analytic zeros;
- the one-loop parents against MadLoop, and the vertex and atom checks (cached producer evidence);
- the controls, the +i0 control and the superseded control’s 35.1% / 21.5%;
- the blind prediction;
- the error model against the independent reference, the REL-1 rule and the candidate’s 32/32 and 14/32;
- `results.json` and every generated README table.

It then applies 24 deliberate corruptions and requires each to be rejected: the old half radii; a missing floor or a floor relative to the cancelled component; wrong candidate counts; sign flips of one graph and of a ghost-flow pair; the superseded non-holomorphic control in place of production or of the +i0 control; the massless-loop sheet conjugated; offsetting errors between classes that leave the total unchanged; the top-momentum reference run as production; exchanged scales, measures, events or classes B/C; a closed top truncated at ε¹; a dropped or duplicated graph; wrong zero tags (one on a non-zero part, one per helicity); a wrong sign of the μ law; a changed published value; a hand-edited README table; and a private path in a compressed file.

`python -B verify.py --write` (maintainer) rewrites `results.json` and the generated tables.

## Reproduction

[`replay.py`](replay.py) regenerates every producer run in a new temporary directory, from this package and other public repository files only. It hash-checks the six scripts the campaign imported from the 52-graph and k7q2 campaigns (all of them public in the 52-graph release) before every run.

```
python -B replay.py --list                                   # the 23 runs, 3 static steps and 5 review audits
python -B replay.py --python PY --run all --jobs 2           # every job; PY needs numpy, mpmath and sympy
python -B replay.py --python PY --run plus_i0-flip-archived-mt
```

It compares every value-carrying field with the shipped fixture and reports timings separately. Differences where both values are below 1e-22 GeV⁻² (round-off on an analytic zero) are counted as dust; every other value in the shipped runs is above 1e-18.

<!-- BEGIN generated:replay -->
Measured replay (2026-12-09T15:18:35Z, 2 workers, 2059 s wall): 28 jobs bitwise equal, 3 equal except dust.

| job | wall s | CPU s | compared with | result |
|---|---:|---:|---|---|
| select_tri | 0 | 0 | record | bitwise equal |
| make_graphs_t | 0 | 0 | record | bitwise equal |
| tri18-archived-mt | 174 | 170 | producer-production-tri18-archived-mt.json.gz | equal except 36 dust values (max 1e-41) |
| tri18-archived-mu1 | 170 | 167 | producer-production-tri18-archived-mu1.json.gz | equal except 36 dust values (max 1e-41) |
| parents-archived | 7 | 7 | producer-parents-tree-archived-mt.json.gz | bitwise equal |
| vertex_checks-archived | 359 | 353 | producer-checks-vertex_checks-archived.json.gz | bitwise equal |
| atom_check-archived | 68 | 66 | producer-checks-atom_check-archived.json.gz | bitwise equal |
| quad_n56_m64_lam4-archived-mt | 181 | 178 | producer-controls-quad_n56_m64_lam4-archived-mt.json.gz | bitwise equal |
| ref_top-archived-mt | 177 | 174 | producer-controls-ref_top-archived-mt.json.gz | bitwise equal |
| plus_i0-flip-archived-mt | 167 | 162 | release-plus_i0-flip-archived-mt.json.gz | bitwise equal |
| plus_i0-conj_atoms-archived-mt | 183 | 179 | release-plus_i0-conj_atoms-archived-mt.json.gz | bitwise equal |
| tri18-1TeV-mt | 190 | 185 | producer-production-tri18-1TeV-mt.json.gz | bitwise equal |
| tri18-1TeV-mu1 | 196 | 192 | producer-production-tri18-1TeV-mu1.json.gz | bitwise equal |
| parents-1TeV | 11 | 10 | producer-parents-tree-1TeV-mt.json.gz | bitwise equal |
| vertex_checks-1TeV | 380 | 373 | producer-checks-vertex_checks-1TeV.json.gz | bitwise equal |
| atom_check-1TeV | 123 | 121 | producer-checks-atom_check-1TeV.json.gz | bitwise equal |
| quad_n56_m64_lam4-1TeV-mt | 181 | 178 | producer-controls-quad_n56_m64_lam4-1TeV-mt.json.gz | bitwise equal |
| ref_top-1TeV-mt | 164 | 162 | producer-controls-ref_top-1TeV-mt.json.gz | bitwise equal |
| plus_i0-flip-1TeV-mt | 164 | 162 | release-plus_i0-flip-1TeV-mt.json.gz | bitwise equal |
| plus_i0-conj_atoms-1TeV-mt | 176 | 172 | release-plus_i0-conj_atoms-1TeV-mt.json.gz | bitwise equal |
| conj_bubble-archived-mt | 175 | 172 | producer-controls-conj_bubble-archived-mt.json.gz | bitwise equal |
| conj_massive-archived-mt | 187 | 184 | producer-controls-conj_massive-archived-mt.json.gz | bitwise equal |
| eps1_to_p1-archived-mt | 161 | 158 | producer-controls-eps1_to_p1-archived-mt.json.gz | bitwise equal |
| ghost_sign-archived-mt | 181 | 178 | producer-controls-ghost_sign-archived-mt.json.gz | bitwise equal |
| mass1.01-archived-mt | 183 | 180 | producer-controls-mass1.01-archived-mt.json.gz | bitwise equal |
| review:audit_02_vertex_qft | 1 | 1 | review-audit-02-vertex-qft.json.gz | bitwise equal |
| review:audit_03_blind_predictions | 9 | 8 | review-blind-predictions.json.gz | bitwise equal |
| review:audit_04_highprec_anchor_and_residuals | 31 | 30 | review-audit-04-highprec-anchor-and-residuals.json.gz | bitwise equal |
| review:audit_04b_exact20dps_ref_and_uncertainty | 37 | 36 | review-audit-04b-exact20dps-ref-and-uncertainty.json.gz | bitwise equal |
| review:audit_05_controls_gauge_st_conditioning | 11 | 10 | review-audit-05-controls-gauge-st-conditioning.json.gz | bitwise equal |
| make_summary | 1 | 1 | record | equal except 24 dust values (max 1e-41) |
<!-- END generated:replay -->

## Costs

<!-- BEGIN generated:costs -->
| what | seconds | basis |
|---|---:|---|
| production 500 GeV, μ = mₜ (symbolic build / atoms and assembly) | 170 (127 / 32) | producer’s own timer |
| production 500 GeV, μ² = 1 GeV² (symbolic build / atoms and assembly) | 193 (149 / 37) | producer’s own timer |
| production 1 TeV, μ = mₜ (symbolic build / atoms and assembly) | 206 (157 / 35) | producer’s own timer |
| production 1 TeV, μ² = 1 GeV² (symbolic build / atoms and assembly) | 173 (135 / 33) | producer’s own timer |
| all 21 producer runs (incl. checks, controls, parents, superseded) | 3342 | sum of the producer’s timers (`fixtures/pins.json`) |
| independent review, audits 01–06 | 256 | reviewer’s CPU seconds |
| this release’s clean replay, 31 jobs, 2 single-threaded workers | 2059 wall, 3972 CPU | measured (`replay-measured.json`) |
| `verify.py` | under 10 | standard library only |
<!-- END generated:costs -->

## Provenance and credit

The calculation was produced by the closed-Higgs triangle-vertex campaign (manifest sha256 `2dd3598e…89d6`, 65 entries) and reviewed independently (blind prediction first, then audits 01–06). [`fixtures/pins.json`](fixtures/pins.json) records the sha256 of every original file. Three producer scripts, six review scripts and the review milestone contained machine paths; they ship with the paths replaced by placeholders (`<PP_TTH_ROOT>`, `<NIX_PYTHON3_3.14.7_ENV>`, `<NIX_STORE>`), and the pins record both the original and the shipped hash. The producer’s handoff, including its superseded `uncertainty` block, ships unchanged as `fixtures/producer-handoff.json.gz`. The superseded one-loop parent runs (wrong prefactor $i/16\pi^2$; production/superseded = −i exactly, recorded at build time) are pinned but not shipped. The superseded closed-top control ships unchanged. [`build.py`](build.py) (maintainer) built the fixtures from the private evidence; it is not needed to verify.

## Not claimed

- No physical, gauge-invariant or reference-independent quantity; no sum with any other set of graphs.
- No renormalized or IR-subtracted result.
- No statistical confidence level for the radii: they are conservative bounds tested against one independent evaluation.
- The vertex (V1–V5) and atom checks are the producer’s; they are shipped and reproduced by the replay, but the verifier only reads them.
