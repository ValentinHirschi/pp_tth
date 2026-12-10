# Closed-Higgs four-gluon contact bubbles in gluon fusion (18 graphs, bare, n_h^1 n_l^0)

> **Re-pin note (10 December 2026).** On 10 December 2026 a branch-cut defect in the numerical massive bubble of the shared [`sectors.py`](../gg-factorized-top-current/README.md) was corrected. The 33 diagrams of [gg-single-heavy-open-current](../gg-single-heavy-open-current/CORRECTIONS.md) were regenerated and the 61-route union of [gg-single-heavy-gluon-ghost](../gg-single-heavy-gluon-ghost/README.md) was rebuilt, so that package's `results.json` has new bytes (sha256 `928a3630…` → `258b9198…`). This package pins that file as a public input. This re-pin propagates the branch-cut correction: the new hash replaces the old one in `public-pins.json` and in the `PUBLIC` table of `verify.py`, and `results.json` was rebuilt with `python3 -B verify.py --write`. The only change in `results.json` is the embedded pin string, which also gives it new bytes. **The verifier changed only in its pinned hashes.** **No published value of this package moved** (largest shift: zero).

Some two-loop graphs of $gg\to t\bar tH$ attach the Higgs to a closed top loop and close a two-gluon loop on a four-gluon vertex next to a tree three-gluon vertex: a *contact bubble*. This package publishes all 18 such directed routes. Their bare Born interference (raw, μ = mₜ, ε⁰) is

- archived 500 GeV event: **2Re = −3.2679991040e−8 ± 3.9e−21 GeV⁻²**, 2Im = −1.5042192539e−7 ± 2.8e−21 GeV⁻²;
- authors’ 1 TeV event: **2Re = 3.4009552771e−7 ± 9.1e−21 GeV⁻²**, 2Im = −4.7109562227e−7 ± 1.3e−20 GeV⁻²,

with the opposite-beam polarization reference. Eight of the 18 vanish identically (scaleless), two more vanish only at this reference, and eight carry the value.

This is a **gauge- and polarization-reference-dependent bare building block**, released separately from the [18 gauge/ghost triangle vertices](../gg-single-heavy-closed-higgs-triangle-vertex/README.md), the [52 vacuum-polarization insertions](../gg-single-heavy-closed-higgs-vp/README.md), the [open-top self-energies](../gg-closed-higgs-open-top-self-energy/README.md) among the 92 open-top second loops, and the [61 open-Higgs routes](../gg-single-heavy-gluon-ghost/README.md). There is **no gauge-independent subtotal**: nothing here may be added to the 52, the 18 triangles, the 92, the 61 or the 778, and no “52 + 18” or “18 + 18” physical aggregate exists. An independent review confirmed all central values; its seven objections and the coordinator’s component-level findings are resolved below ([Independent review](#independent-review)). No central value changed at displayed precision.

[Results](results.json) · [Verifier](verify.py) · [Census selection](census_contact.py) · [Exact contact vertex](contact_exact.py) · [Analytic route](sewn.py) · [States and colour](kin4.py) · [Fixture builder](build.py) · [Costs](costs.json) · [Public pins](public-pins.json)

## Observable and conventions

- **Observable.** The bare two-loop Born interference $2\langle B|M^{(2)}\rangle$ in GeV⁻², summed over the 16 four-dimensional external helicities and SU(3) colour (basis $T^aT^b$, $T^bT^a$, $\delta$ with the exact Gram metric [[16/3, −2/3, 4], [−2/3, 16/3, 4], [4, 4, 24]]), no initial-state averages. `two_re` = 2 Re, `two_im` = 2 Im of the complex signed value; orders ε⁻¹, ε⁰, ε¹ are published (ε⁻⁴…ε⁻² vanish identically).
- **Scheme.** ’t Hooft–Veltman, Feynman gauge, $g_s = g_{Htt} = 1$, $M = -i\,(iM)$, one top flavour per unit $n_h$, $n_l = 0$. No counterterms, IR subtraction or one-loop square.
- **Measure.** raw: $(i/16\pi^2)\,\mu^{2\epsilon}\,d^Dk/(i\pi^{D/2})$ per loop; exp: raw × $e^{2\gamma_E\epsilon}$ for the two loops. μ = mₜ and μ² = 1 GeV².
- **External states (HELAS conventions).** Gluons: $\varepsilon^0 = 0$ with the opposite beam as reference vector, built with the HELAS formula with $(p_z, p_T)/|p|$, so that $\varepsilon_1\cdot p_2 = \varepsilon_2\cdot p_1 = 0$ hold exactly in binary64 (the verifier asserts exact zeros). Top spinors: helicity eigenstates in the Dirac representation ([`kin4.py`](kin4.py)). The overall phase of each helicity amplitude is convention dependent, but $2\langle B|M\rangle$ per helicity is phase-independent because the Born uses the same states. The Born per helicity agrees with MadLoop to ≤1.2e−14.
- **Reference controls are not spin sums.** `ref_top`, `ref_shift`, `eps_generic` (and the review’s `ref_q`, `generic_new`) change the polarization vectors to arbitrary or generic references, $\varepsilon \to \varepsilon + c\,p$ with fixed complex constants (a1 = 0.61−0.27i, a2 = −0.18+0.44i, c1 = 0.37+0.21i, c2 = −0.53+0.11i). They probe gauge/reference dependence; they are not a physical polarization sum and do not define a reference-independent observable.
- **Events.** The archived 500 GeV point (mₜ = 173.3, m_H = 125 GeV) and the authors’ 1 TeV point, from the binary64 momenta of `benchmarks/gg-single-heavy-gluon-ghost/fixtures/points.json`. The verifier recomputes the invariants exactly and requires them to equal the producer’s rational invariants.

## Graphs

[`census_contact.py`](census_contact.py) re-selects the 18 from the pinned native census (raw sha256 `274c5418…4994`) with the public VP selector, standard library only. Each is a closed-Higgs factorised route whose second loop is a two-propagator gluon loop through a four-gluon vertex. The verifier enforces **3 positions × 3 bubble legs × 2 heavy flows = 18**:

| position (tree ggg vertex) | bubble on beam leg (Q² = 0) | bubble on 2nd leg | bubble on 3rd leg |
|---|---|---|---|
| TS (s channel, H-only triangle) | g1: D1771 D1772 — scaleless | g2: D1844 D1845 — scaleless | s: **D1816 D1817 — opposite-beam reference zero** |
| TR2 (beam-2 bridge) | g1: D1793 D1796 — scaleless | q = R2 < 0: **D1868 D1871** | K: **D1874 D1877** |
| TR1 (beam-1 bridge) | g2: D1894 D1897 — scaleless | q = R1 < 0: **D1910 D1913** | K: **D1916 D1919** |

The two entries per cell are the two orientations of the closed top loop (o1/o2); partners agree to 1.7e−21 absolute. The set relations checked are: the 18 are exactly `closed_H|ghost0|3` of the membership fixture; they share no ID with the 52 VP graphs, the 18 gauge/ghost triangles, the 92 open-top second loops, the released 33/28/61, the 778 non-factorised routes, the open-H census or the 130 light siblings; every route has AutG = 2 and closed-top sign −1.

## Contact vertex

[`contact_exact.py`](contact_exact.py) derives the one-loop gluon bubble through a four-gluon vertex exactly (Lorentz algebra in d = 4…8, colour in Q(√3)):

$$\Gamma^{abc}_{\mu\nu\rho}(Q) = -\frac{9N_c/4}{16\pi^2}\,\mu^{2\epsilon} I_2(Q^2)\, f^{abc}\,(g_{\mu\rho}Q_\nu - g_{\nu\rho}Q_\mu),\qquad I_2(v) = \frac{\Gamma(\epsilon)\Gamma(1-\epsilon)^2}{\Gamma(2-2\epsilon)}(-v-i0)^{-\epsilon},$$

with Q the bubble-leg momentum. Lorentz coefficients (3, 3/2, −3/2) in every d = 4…8 (so **no D-dependent rational part**; the $g_{\mu\nu}Q_\rho$ coefficient is 0), colour (N, N/2, −N/2), numerator 9N/2, symmetry factor 1/2 (AutG 2). The tensor is exactly Q-transverse, antisymmetric under exchange of the two four-gluon legs, and has a nonzero longitudinal projection on those legs. For Q² = 0 (beam leg on shell) $I_2 = 0$ in dimensional regularization at any reference: these are the 8 scaleless graphs.

## Results

`results.json → values["<event>|<mt|mu1>|<raw|exp>|<subset>"]` holds every published number; subsets are `all18`, `real8`, `scaleless8`, `reference_zero2`, the nine classes and each graph. Values are exact `math.fsum` sums of the producer’s 30-digit engine (Method A) values, with the exact zeros below imposed.

### Exact zeros (official enumeration, no numerical cutoff)

| kind | cells | reason |
|---|---|---|
| momentum scaleless | all components of D1771 D1772 D1793 D1796 D1844 D1845 D1894 D1897 | $I_2(0) = 0$; zero at every reference, in every run (verified bit-exact) |
| opposite-beam reference | all components of D1816 D1817, nominal reference only | the TS contact contracts $\varepsilon_1\cdot p_2$ or $\varepsilon_2\cdot p_1$, exactly 0 here; nonzero under every reference change |
| pole 2Im | 2Im at ε⁻¹ of every graph | the $I_2$ pole is momentum independent and the closed-top current is real (legs 0, $m_H^2 < 4m_t^2$, $R < 0$; Feynman-parameter Δ > 0 throughout) |
| spacelike bubble 2Im | 2Im of D1868 D1871 D1910 D1913, every order | $I_2(R<0)$ and the current are real |

The verifier proves the preconditions exactly ($R_{1,2} < 0$, $p_H^2 < 4m_t^2$, $K > 0$) and keeps the 30-digit engine’s residues at those cells in `masked_engine_residues` (largest 5.8e−31 of its graph). Only the K-bubble graphs (D1874 D1877 D1916 D1919) carry an absorptive part, from $(-K-i0)^{-\epsilon}$.

### All 18 (= real 8)

| event | μ | measure | order | 2Re ± u | 2Im ± u |
|---|---|---|---|---|---|
| archived | mₜ | raw | ε^-1 | -2.8468115629e-07 ± 5.8e-21 | 0 (exact) |
| archived | mₜ | raw | ε^0 | -3.2679991040e-08 ± 3.9e-21 | -1.5042192539e-07 ± 2.8e-21 |
| archived | mₜ | raw | ε^1 | -3.8913912860e-07 ± 1.3e-20 | 9.4032354026e-08 ± 2.7e-21 |
| archived | mₜ | exp | ε^-1 | -2.8468115629e-07 ± 5.8e-21 | 0 (exact) |
| archived | mₜ | exp | ε^0 | -3.6132483687e-07 ± 1.1e-20 | -1.5042192539e-07 ± 2.8e-21 |
| archived | mₜ | exp | ε^1 | -6.1656488731e-07 ± 2.1e-20 | -7.9619429335e-08 ± 5.9e-21 |
| archived | 1 GeV | raw | ε^-1 | -2.8468115629e-07 ± 5.8e-21 | 0 (exact) |
| archived | 1 GeV | raw | ε^0 | 5.8374730051e-06 ± 1.3e-19 | -1.5042192539e-07 ± 3.4e-21 |
| archived | 1 GeV | raw | ε^1 | -6.0236836017e-05 ± 1.4e-18 | 3.1957470145e-06 ± 6.6e-20 |
| archived | 1 GeV | exp | ε^-1 | -2.8468115629e-07 ± 5.8e-21 | 0 (exact) |
| archived | 1 GeV | exp | ε^0 | 5.5088281593e-06 ± 1.2e-19 | -1.5042192539e-07 ± 3.4e-21 |
| archived | 1 GeV | exp | ε^1 | -5.3687573247e-05 ± 1.2e-18 | 3.0220952311e-06 ± 6.3e-20 |
| 1TeV | mₜ | raw | ε^-1 | -1.7730027972e-07 ± 6.1e-21 | 0 (exact) |
| 1TeV | mₜ | raw | ε^0 | 3.4009552771e-07 ± 9.1e-21 | -4.7109562227e-07 ± 1.3e-20 |
| 1TeV | mₜ | raw | ε^1 | 1.7519255101e-08 ± 1.8e-20 | 6.8697785757e-07 ± 1.5e-20 |
| 1TeV | mₜ | exp | ε^-1 | -1.7730027972e-07 ± 6.1e-21 | 0 (exact) |
| 1TeV | mₜ | exp | ε^0 | 1.3541453002e-07 ± 1.7e-20 | -4.7109562227e-07 ± 1.3e-20 |
| 1TeV | mₜ | exp | ε^1 | 2.9199110924e-07 ± 3.2e-20 | 1.4313031189e-07 ± 2.9e-20 |
| 1TeV | 1 GeV | raw | ε^-1 | -1.7730027972e-07 ± 6.1e-21 | 0 (exact) |
| 1TeV | 1 GeV | raw | ε^0 | 4.0029675192e-06 ± 1.4e-19 | -4.7109562227e-07 ± 1.3e-20 |
| 1TeV | 1 GeV | raw | ε^1 | -4.4844462962e-05 ± 1.6e-18 | 1.0419410107e-05 ± 2.7e-19 |
| 1TeV | 1 GeV | exp | ε^-1 | -1.7730027972e-07 ± 6.1e-21 | 0 (exact) |
| 1TeV | 1 GeV | exp | ε^0 | 3.7982865215e-06 ± 1.3e-19 | -4.7109562227e-07 ± 1.3e-20 |
| 1TeV | 1 GeV | exp | ε^1 | -4.0341456923e-05 ± 1.4e-18 | 9.8755625609e-06 ± 2.6e-19 |

### Classes (raw, μ = mₜ, ε⁰)

| class | archived 2Re | archived 2Im | 1 TeV 2Re | 1 TeV 2Im |
|---|---|---|---|---|
| TS_bubble_on_g1 | 0 (exact) | 0 (exact) | 0 (exact) | 0 (exact) |
| TS_bubble_on_g2 | 0 (exact) | 0 (exact) | 0 (exact) | 0 (exact) |
| TS_bubble_on_s | 0 (exact) | 0 (exact) | 0 (exact) | 0 (exact) |
| TR2_bubble_on_g1 | 0 (exact) | 0 (exact) | 0 (exact) | 0 (exact) |
| TR2_bubble_on_q | -9.8553184331e-08 ± 1.9e-21 | 0 (exact) | -5.8310671729e-08 ± 1.4e-21 | 0 (exact) |
| TR2_bubble_on_K | 2.6229429913e-08 ± 6.4e-22 | -1.3436727899e-07 ± 2.2e-21 | 2.1874507249e-07 ± 4.2e-21 | -4.7122978581e-07 ± 1.1e-20 |
| TR1_bubble_on_g2 | 0 (exact) | 0 (exact) | 0 (exact) | 0 (exact) |
| TR1_bubble_on_q | 3.5941765382e-08 ± 1.2e-21 | 0 (exact) | 1.7973435579e-07 ± 3.0e-21 | 0 (exact) |
| TR1_bubble_on_K | 3.7019979947e-09 ± 2.1e-22 | -1.6054646400e-08 ± 5.5e-22 | -7.3228832787e-11 ± 6.5e-22 | 1.3416354310e-10 ± 1.3e-21 |

## Uncertainties

Each published value carries an absolute `u_two_re` / `u_two_im`, rounded up to two digits, with its six components in `uncertainty_components` (for all18, real8, the classes and each graph). They are built per graph, order and component at (event, μ = mₜ, raw):

| component | definition |
|---|---|
| `engine_minus_analytic` | \|A − B\|: engine vs this package’s analytic route |
| `quadrature_n64_minus_n48` | \|B(n = 64) − B(n = 48)\| Gauss–Legendre |
| `binary64_implementations` | \|B(stdlib) − B(producer numpy)\| |
| `input_mt` | \|dB/d ln mₜ\| × 16·2⁻⁵³ (independent reconstructions of the 1 TeV mₜ give 175.00000000000017, 8.7·2⁻⁵³ relative; the momenta are shared binary64 strings) |
| `binary64_noise` | 4 × maxⱼ \|B(mₜ(1 + 2j·2⁻⁵³)) − B − linear\|, j = −3, −1, 1, 3: re-rounded evaluations that sample the route’s rounding noise, including internal cancellations |
| `transport_consistency` | \|A(target) − T·A(mₜ, raw)\| for μ² = 1 GeV² and exp |

The first five are propagated **linearly** to μ² = 1 GeV² and to the exp measure through the absolute values of the exact real coefficients of $e^{(L + 2\gamma_E[\text{exp}])\epsilon}$, $L = 2\ln(\mu'^2/m_t^2)$: $u_{\rm target}(o) = \sum_{k\le o} |t_{o-k}|\,u_{\rm src}(k)$, separately for 2Re and 2Im. Subsets add graph terms linearly. Exact zeros carry u = 0.

**Calibration, stated plainly.** The two constants (16·2⁻⁵³ and the factor 4) were set once, knowing the reviewer’s mₜ reconstruction and that the producer’s historical three-term u (|A − B| + quadrature + 1e−15 input) was exceeded by 28 of 128 reviewer components, and were not tuned after the coverage test below. The review is therefore a validation, not a fit. The noise term itself moves by up to a factor 2 between Python builds (3.11/3.12 vs 3.14 order floating-point sums differently); the verifier accepts uncertainties within a factor 3.

**Named separately, not in u.** (i) *Reference dependence*: the published numbers are at the nominal reference only; the set changes at O(1) under reference changes (TS pair up to 24× the real-family colour amplitude), which is a property of the gauge-dependent set, not an error. (ii) *Integration*: the analytic route’s Gauss–Legendre error is the quadrature term; the engine’s own integration is covered by |A − B|. (iii) *Floating point*: input and noise terms. (iv) *Chart*: the TS complex-family contour used under changed references (engine λ_c = 2, scalar change m vs 3m/4 ≤ 2.0e−13; reviewer contour convergence below) enters no published nominal number, because the TS pair is exactly zero there.

## Validation

| check | what it compares | result |
|---|---|---|
| engine vs analytic route | 8 real graphs × 16 helicities × 3 orders, 4 event-scales, relative to the graph’s largest helicity value | ≤ 8.3e−15 |
| stdlib vs producer numpy (same formula, independent code) | same | ≤ 9.2e−15 |
| heavy parents vs MadLoop | TriangleR1/R2 per helicity, **ε⁰ only** | per helicity ≤ 6.3e−18 absolute, sums ≤ 1.0e−12 relative; Born per helicity ≤ 1.2e−14 |
| heavy parents vs bridge-extracted parents (public VP package) | TR1 ↔ parent02/13, TR2 ↔ parent07/16, per helicity, **ε⁰, ε¹, ε²** | per helicity ≤ 7.0e−15, sums ≤ 6.1e−15 |
| heavy current Ward identities and UV | $q\cdot T$, $T\cdot p$ at ε⁰…ε², UV pole | ≤ 1.4e−12 of scale, pole 0 |
| exact μ transport, exp vs raw (engine) | series identities | 3.7e−16, 2.0e−16 |
| analytic μ transport vs direct μ² = 1 | per helicity | ≤ 6.5e−15 |
| TS pair at nominal | relative to the real graphs | ≤ 1.8e−30 |
| reference controls (archived ref_top/ref_shift/eps_generic, 1 TeV ref_top/eps_generic) | real 8, engine vs analytic | ≤ 1.5e−14 |
| ε₁ → p₁ (Ward projection) | TR1 graphs vanish; TR1/TR2 | engine 9.2e−29, analytic 2.1e−15 |
| ε₁ → p₁ TS relation | D1816 = R(D)[D0712 + D0322], D1817 = R(D)[D0713 + D0323], $R = -(9N/8)/A_{YM}(D)$ | 7.4e−16, 2.4e−16 |
| wrong_sym engine control | real 8 double exactly | 2.0 |
| timelike sheet | wrong sheet flips only the K-bubble 2Im (ε⁰ onward), leaves 2Re; q-bubbles unchanged | ≤ 1e−13 of scale; K-bubble 2Im ε⁰ flips sign |

**What each anchor tests, by Laurent order.** MadLoop supplies only the one-loop Born and the TriangleR1/R2/S parents at ε⁰ per helicity; it contains no two-loop or contact value. It anchors the heavy current’s ε⁰ coefficient. The ε¹ and ε² coefficients of the heavy current are anchored by the bridge-extracted parents of the public VP package; that is the same engine family as Method A but different graphs, so it is internal to the producer’s toolchain, while this package’s heavy current is independent code (Feynman parameters, Duffy map). The positive orders matter: in the review’s decomposition the positive parent orders carry −5.9× (archived) and 0.53× (1 TeV) of the all-18 2Re at ε⁰, and −24× of the (cancelled) 1 TeV 2Re at ε¹; the `heavy_drop_positive_orders` mutation is rejected.

**What the two routes share.** Method A (engine, 30 digits, graphs built from the census Feynman rules) and the analytic route (closed-form Γ sewn into the heavy current, binary64) share the public momenta, mₜ, the HELAS external states, the Born colour vectors, the colour basis and Gram metric, and the HV/measure conventions. They do not share graph construction, contact algebra, loop integration or precision. The stdlib and numpy implementations of the analytic route share the formula and differ only in code.

**Class-level only.** The MadLoop anchor is per parent class (TriangleR1/R2/S), not per contact graph. The wrong_sym control and the μ/exp transports are global factors and series identities.

**What the reference-zero test detects.** The nominal TS-zero test detects any leak of $\varepsilon_1\cdot p_2$ or $\varepsilon_2\cdot p_1$ (wrong reference, mis-routed contraction). It is blind to every error in the TS heavy current or bubble sheet, because those multiply an exact zero. Under changed references the TS pair is nonzero and is validated only by the independent review (below) and by the ε₁ → p₁ bridge relation (same engine family).

**Orientation-sensitive Ward projection.** Under ε₁ → p₁ the TR1 contact graphs vanish by the heavy-current Ward identity; swapping the two four-gluon legs in the contact tensor makes them nonzero and is rejected (`analytic:eps1_to_p1_with_swapped_gggg_lorentz`). Exchanging the heavy flows (o1 ↔ o2) under eps_generic is rejected as well.

## Independent review

An independent reviewer re-implemented the 18 graphs (own census pass, contact tensor, sewn heavy triangles with a complex-family contour for TS, six references, MadLoop anchors, contour reversal, mutations). Its milestone (sha256 `1a710bda…4beb`), manifest (`ccada02d…f5af`, 89 entries), README, data summary and the four nominal/chosen-contour runs are shipped byte-pinned in [`fixtures/review/`](fixtures/review) and re-read by the verifier (`checks.review`). All central values agree.

### Headline comparisons (all 18, 24 complex coefficients: 2 events × 2 scales × raw/exp × ε⁻¹…ε¹)

These are three different statistics with different denominators; none is a bound on the others or on helicity-level values.

| statistic | denominator | value | cell |
|---|---|---|---|
| max complex relative \|Δz\|/\|z\| | \|z\| of the published coefficient | **3.4774e−15** | 1 TeV, mₜ, exp, ε¹ |
| max relative real component \|Δ2Re\|/\|2Re\| | \|2Re\| | **1.0690e−13** | 1 TeV, mₜ, raw, ε¹ — a cancellation: \|2Re\| = 1.8e−8 against Σ\|graph 2Re\| = 7.9e−7 (ratio 0.022) |
| max relative imaginary component, 16 nonzero 2Im | \|2Im\| | 8.9745e−15 | archived, μ² = 1, raw, ε⁰ |
| pole 2Im | — | published exact 0; reviewer dust ≤ 8.4e−23 | |

Every row of `checks.review.all18.rows` lists the published and reviewer values, the absolute differences, the denominators and the published u. The largest |Δ|/u over the 24 × 2 components is 0.40 (archived μ² = 1 raw ε⁰ 2Im: |Δ| = 1.35e−21, new u = 3.4e−21; the producer’s historical u was 8.4e−22, ratio 1.60). The worst-real-component cell is a pinned regression (`max_real_component_rel` and `cancellation`).

### Per graph and per helicity

- **Graph components.** 128 nonzero raw components (8 graphs × 4 event-scales × 3 orders × 2, after the exact zeros) plus their exp counterparts: 256 comparisons, all with |reviewer − engine| ≤ 0.63 × the published graph u (0.55 on Python 3.14). The 608 exact-zero cells carry reviewer dust ≤ 7.6e−16 of the graph scale (the 10 zero graphs: reviewer bit-exact 0). The verifier reproduces the coordinator’s enumeration independently: **28 of 128** components lie outside the producer’s historical u_raw (worst D1913, 1 TeV, μ² = 1, ε⁰, 2Re: 2.54e−21 against 2.63e−22, 9.68×); all 28 lie inside the new u (max 0.33×). On complex graph values, 12 of 96 exceed 1.6e−14 relative, worst D1919 pole at 1 TeV (3.6266e−12, both scales, |Δ| = 7.7e−23; D1916 similar, 3.5e−12): small graphs whose helicity sum cancels.
- **Helicities.** Reviewer vs engine per helicity, denominator = the graph’s largest \|2M_{h,o}\| over 16 helicities and 3 orders: ≤ 7.2e−15; for entries above 1e−3 of that scale, relative to the entry: ≤ 6.0e−14. The complex all-18 metric is not transferred to helicities.

### Objections

- **O1 — producer residual blind to the TS pair.** The producer’s `falsify.py` forms A(all18) − B(real8) − A(D1816 + D1817); a coherent change of A’s pair cancels identically. The verifier shows it: multiplying A’s pair by (1 + 10⁻⁶) in both the all-18 sum and the pair changes that residual by ≤ 1.3e−14 of the pair (rounding), against a 10⁻⁶ change of the pair itself. The independent changed-reference TS pair is the reviewer’s and is credited as such: against it the engine’s TS pair agrees to 3.0e−12…8.1e−12 (archived ref_top/ref_shift/eps_generic) and 3.2e−12…5.5e−12 (1 TeV ref_top/eps_generic), while the 10⁻⁶ mutation is detected. Producer runs exist for archived ref_top, ref_shift, eps_generic, eps1_to_p1 and 1 TeV ref_top, eps_generic; **ref_q, generic_new and 1 TeV ref_shift are reviewer-only**. Tolerances are 10 × the reviewer’s per-order contour convergence for its chosen contour, which is **control-only** evidence, not a universal bound: archived (24, 8, 2.0): 2.99e−12, 9.48e−12, 4.14e−11 (ε⁻¹, ε⁰, ε¹; 1.20e−10 at ε²); 1 TeV (32, 8, 1.0): 4.42e−12, 8.15e−12, 1.66e−11 (3.67e−11 at ε²), relative to (48, 12, 1.5). The 8.1e−12 and 5.5e−12 figures are comparison residuals, not error bounds.
- **O2 — errors.** Rebuilt per component as above, with denominators, absolute differences and allowances published per cell; no universal “~1e−11” bound is claimed.
- **O3 — conjugation sheet.** The true massive-sheet conjugation is blind in the nominal gauge (TS pair = 0). It is tested only by the reviewer’s full contour reversal under switched references (reversed = conjugate of causal to ≤ 1.4e−16; reversed − causal O(1)). The verifier checks every shipped run and every recorded queue/log command: controls used are none, ref_top, ref_shift, eps_generic, eps1_to_p1, wrong_sym — no producer contact run exercised the inherited `conj_i0` switch.
- **O4 — zeros.** The 8 structural and 2 nominal reference zeros (and the analytic 2Im zeros) are published as exact 0; the engine residues are kept separately.
- **O5 — omissions and conventions.** Omission of any ID, including zero-valued ones, is guarded by ID membership (all18 = the 18-ID ledger, partitioned into real 8 + scaleless 8 + reference-zero 2 and into nine classes of two), not by value. HELAS phases and the meaning of the reference controls are documented above.
- **O6 — no aggregate.** No 52 + 18, 18 + 18 or other physical subtotal is formed or implied.
- **O7 — provenance.** MadLoop is external but ε⁰-only; the bridge Ward relation and bridge parents are internal to the producer’s engine family (different graphs). The producer and review originals are shipped unmodified (byte-pinned); no board or dashboard post accompanies this package.

## Negative controls

The verifier runs 37 targeted corruptions; each must be rejected by a named check for a numerical or structural reason (`checks.corruptions`):

- **Error model:** the historical three-term u (no input, no noise term) — rejected by the reviewer at archived μ² = 1 ε⁰ 2Im; u not transported (μ² = 1, exp) — rejected; all u × 0.4 — rejected per graph (so the allowance is within 2.5× of the independent residuals); engine 2Im dust published instead of the analytic zeros — rejected.
- **Membership:** D1816 (zero-valued) omitted from all18; scaleless D1844 counted in real8; D1771 dropped from the engine; D1817 replaced by D1816; a contact ID inserted into the 52; D1816 marked scaleless; D1916’s orientation flipped.
- **Analytic route:** wrong sign of the third Lorentz term, no symmetry factor, truncated or mis-routed contact tensor (Q from the wrong leg, swapped four-gluon legs), wrong bubble sheet, HV (D−4) term dropped, positive heavy orders dropped, colour sign, fermion-loop sign, heavy flows exchanged, swapped legs under ε₁ → p₁, n = 8 quadrature.
- **Engine data:** a 1e−40 entry in a scaleless graph under ref_top, a nonzero TS pair at nominal, a zeroed TS pair under ref_shift, one dominant helicity × (1 + 1e−12), swapped colour components, swapped helicity slots, μ² = 1 replaced by μ = mₜ, edited exp measure, an undoubled wrong_sym control, a sign flip against the bridge, an edited invariant, a control label mismatch.
- **Review:** reviewer helicity labels reversed.

## Reproduce

```
python -B verify.py                   # full check, ~22 s, exit 0 only on PASS
python -B verify.py --no-corruptions  # without the 37 corruptions, ~11 s
python -B verify.py --graph D1874     # 16 helicity series of one graph, engine and analytic route
```

Python ≥ 3.10, standard library only; no numpy, mpmath, network or producer campaign. Published values are reproduced bit-exactly on every Python version (correctly rounded sums); residual diagnostics and uncertainties (binary64 noise) are compared with tolerances: published u within a factor 3, components within the published total u, other residuals within a factor 10. Tested on Python 3.11.15, 3.12.14 and 3.14.10 (3.14 reproduces `results.json` byte for byte). `python -B build.py` rebuilt the fixtures from the private campaign and is not needed to verify.

## Costs

| scope | cost |
|---|---|
| fresh evaluation, producer engine (Method A), one event-scale, all 18 | 410–463 s wall (symbolic build 385–430 s, atoms and assembly 20–28 s); 11 runs 4024.8 process-s |
| producer analytic route (numpy), one event-scale | ~4.2 s; 18 runs 82.7 s |
| this package’s analytic route (stdlib), one heavy tensor build | 0.38 s; 4 event-scales 1.6 s |
| exact scale move (analytic, both events) | 0.002 s |
| verifier, full | 22.0 s (results and uncertainties 5.9 s, review regressions 0.6 s, corruptions 10.4 s) |
| campaign extras | producer archive scan 702 s wall; reviewer: runs 75–282 s wall each, contour convergence ~3000 s wall per event |

Verifier timings are from this machine ([costs.json](costs.json)); producer timings are from its GNU time logs (`checks.producer_costs`).

## Provenance and fixtures

- [`fixtures/`](fixtures): 19 producer files (engine A at 4 event-scales, 7 engine controls, 6 numpy analytic runs, selection and summary), gzipped with mtime 0; each decompresses to the producer MANIFEST entry (sha256 `395b660e…40f8`, 154 entries: 19 shipped, 120 text files in `producer-record.json.gz`, 15 pinned only). `producer-handoff.json` is the producer’s handoff (sha256 `73ce0207…987b`).
- [`fixtures/review/`](fixtures/review): the independent review, byte-pinned as above.
- [`public-pins.json`](public-pins.json): sha256 of the 12 public inputs (VP selector/series/tensor/verify/replay, VP fixtures, native census, membership fixture, gluon-ghost results and points, MadLoop closed-Higgs classes).

## Limitations

- Bare, gauge- and reference-dependent; nominal (opposite-beam) reference only for the published numbers. Not a physical or renormalised quantity and not additive with any other released set.
- MadLoop reaches only the ε⁰ one-loop parents and the Born; the contact graphs themselves have no external two-loop anchor.
- Under changed references the TS pair is checked only by the reviewer and by the ε₁ → p₁ bridge relation; its contour convergence is control-level evidence.
- The uncertainty constants are a one-time calibration, validated (not fitted) against one independent implementation.
