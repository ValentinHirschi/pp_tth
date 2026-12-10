# Closed-Higgs gluon/ghost vacuum-polarization graphs in gluon fusion (52 graphs, bare, n_h^1 n_l^0)

> **Re-pin note (10 December 2026).** On 10 December 2026 a branch-cut defect in the numerical massive bubble of the shared [`sectors.py`](../gg-factorized-top-current/README.md) was corrected. The 33 diagrams of [gg-single-heavy-open-current](../gg-single-heavy-open-current/CORRECTIONS.md) were regenerated and the 61-route union of [gg-single-heavy-gluon-ghost](../gg-single-heavy-gluon-ghost/README.md) was rebuilt, so that package's `results.json` has new bytes (sha256 `928a3630…` → `258b9198…`). This package records that file as a repository input. This re-pin propagates the branch-cut correction: `provenance.json` was re-pinned with this package's own `python3 -B build.py --pin`, which updates that input hash and the hash of this README. **The verifier and `results.json` are unchanged.** **No published value of this package moved** (largest shift: zero).

Some two-loop graphs of $gg\to t\bar tH$ attach the Higgs to a closed top loop and put a one-loop gluon or Faddeev–Popov ghost bubble on an off-shell tree gluon. This package publishes all 52 of them: 26 gluon-loop and 26 ghost-loop directed routes. Their bare finite Born interference (raw 2Re ε⁰) is **−1.897314446e−6 ± 1.3e−11 GeV⁻²** at the archived 500 GeV event and **−8.890793507e−7 ± 6.2e−17 GeV⁻²** at the authors’ 1 TeV event, both at μ = mₜ with the opposite-beam polarization reference. An independent review confirmed all central values; its six uncertainty and reproduction objections are resolved here (see [Independent review](#independent-review)).

This is a gauge-fixed partial result, separate from every earlier release. The set depends on the polarization reference by construction (see [Polarization reference](#polarization-reference)). It must not be added to the released 61 single-heavy routes, or to anything else, without a separately verified common projection and scope. There is no combined physical “113-graph” number: 52 + 61 counts two disjoint gauge-dependent subsets, not an observable. The native graph IDs of the 52 share none with the 61.

[Results](results.json) · [Verifier](verify.py) · [Census selection](selection.py) · [Exact-D self-energy](tensor.py) · [Producer replay](replay.py) · [Costs](costs.json) · [Provenance](provenance.json)

## Observable and conventions

- **Observable.** The bare two-loop Born interference $2\langle B|M^{(2)}\rangle$ in GeV⁻², summed over the 16 four-dimensional external helicities and SU(3) colour (basis $T^aT^b$, $T^bT^a$, $\delta$ with its Gram metric), without initial-state averages. `two_re` is 2 Re and `two_im` is 2 Im of the complex signed value. The orders ε⁻²…ε¹ are published. ε⁻⁴ and ε⁻³ are stored as zero, and ε⁻² vanishes identically.
- **Scheme.** ’t Hooft–Veltman, Feynman gauge with FP ghosts, $g_s = g_{Htt} = 1$, $iM=\sum$ diagrams. There are no counterterms, no IR subtraction and no one-loop square.
- **Measure.** The raw measure is $(i/16\pi^2)\,\mu^{2\epsilon}\,d^Dk/(i\pi^{D/2})$ per loop. The exp measure multiplies each loop by $e^{\gamma_E\epsilon}$, so the two-loop series by $e^{2\gamma_E\epsilon}$.
- **Flavour content.** Per unit $n_h$ (one closed top flavour) with $n_l = 0$. The light-quark bubble siblings ($n_l^1$) are a different colour/flavour structure and are used only as checks.
- **Polarizations.** $\varepsilon^0=0$ with the opposite beam as reference vector.
- **Events.** These are the archived 500 GeV point ($m_t = 173.3$, $m_H = 125$ GeV) and the authors’ 1 TeV point (their binary64 momenta and masses). The momenta are the binary64 values of `benchmarks/gg-single-heavy-gluon-ghost/fixtures/points.json`. The verifier recomputes all seven invariants exactly from those binary64 four-vectors and requires them to equal the producer’s rational invariants. Scales are μ = mₜ and μ² = 1 GeV².

## Graphs

[`selection.py`](selection.py) re-selects every graph from the pinned native census (`benchmarks/gg-factorized-top-current/fixtures/native-five.json.gz`, raw sha256 `274c5418…4994`). It uses only the standard library and reads nothing from the producer. The selection uses route momenta, vertex types and the fermion and ghost traces.

| step | routes |
|---|---:|
| all directed routes | 5,678 |
| one closed top, no light-quark trace | 1,019 |
| not factorised (coupled loops) | 778 |
| factorised, Higgs on the open line (released [33](../gg-single-heavy-open-current/README.md) + [28](../gg-single-heavy-gluon-ghost/README.md) = 61) | 61 |
| factorised, Higgs on the closed top | 180 |
| − second loop contains an open-top propagator | 92 excluded |
| − three-propagator gauge/ghost loop (vertex correction) | 18 excluded |
| − two-propagator loop through a four-gluon vertex (contact vertex correction; 8 proven scaleless) | 18 excluded |
| − **vacuum-polarization insertion on a tree gluon line** | **52** |

The 128 excluded closed-Higgs routes are listed with their reasons in `results.json → inventory.excluded_closed_H_128`. The verifier requires the following set relations:

- The 52 and the 128 partition the 180.
- The 180 and the 778 equal the `closed_H` and `nonfactorised` lists of the 33-release membership fixture.
- The factorised open-Higgs routes equal the released 61 IDs.
- The 52, the 128 and the 130 light siblings share no ID with the released 33, 28, 61 or the 778.
- No graph of the 180 has an on-shell external insertion.
- No VP graph is scaleless.

| class | dressed line, $q^2$ | gluon IDs | ghost IDs | MadLoop parent class |
|---|---|---|---|---|
| bridge, beam 1 | $R_1=(P-p_2)^2<0$ | D0861 D0864 D1593 D1601 D1608 D1614 | D0369 D0370 D0447 D0455 D0462 D0468 | TriangleR1 (s ordering), ComptonR1 (t/u) |
| bridge, beam 2 | $R_2=(P-p_1)^2<0$ | D0819 D0822 D1586 D1605 D1621 D1624 | D0341 D0342 D0440 D0459 D0475 D0478 | TriangleR2, ComptonR2 |
| K line, Compton s ordering | $K=(p_3+p_4)^2$ | D0825 D0828 D0867 D0870 | D0347 D0350 D0375 D0378 | TriangleR1/R2 |
| S line, H-only triangle | $s$ | D0712 D0713 | D0322 D0323 | TriangleS |
| K line, H-only triangle | $K$ | D0718 D0720 | D0328 D0330 | TriangleS |
| K line, box | $K$ | D1583 D1584 D1591 D1592 D1599 D1600 | D0437 D0438 D0445 D0446 D0453 D0454 | Box |

Each gluon route pairs with exactly one ghost route on the same dressed parent. The pairing is found by contracting the bubble and comparing the remaining graph, giving **26 dressed parents** and **20 one-loop parents**.

- **Beam routings.** Both beam routings of the spacelike bridge are included: 12 graphs on R1 and 12 on R2.
- **Parents dressed on two lines.** Six one-loop parents are dressed on two different lines, so both insertions are present: the bridge s ordering with the K line (two per beam), and the S line with the K line on the H-only triangle (two).
- **Route weights.** The gluon routes carry −1/2 (closed top sign over AutG = 2). The ghost routes carry +1 (top sign times ghost sign).
- **Leg order at the tree ggg vertex in four bridge pairs.** The ghost routes D0369, D0370, D0341 and D0342 list the open-line and bubble legs of their tree ggg vertex (V36) in the opposite order (BO) to their gluon partners D0861, D0864, D0819, D0822 (OB). Exchanging two legs flips two things at once: the kinematic factor $V^{\mu\nu\rho}$ (ratio −1) and $f^{abc}$ (ratio −1). The full vertex is therefore unchanged (ratio +1), and $G_g=+(6D-5)\,G_{gh}$ holds for these pairs as for all others. [`tensor.py`](tensor.py) proves the three ratios (exact Lorentz algebra; $f^{abc}$ from the Gell-Mann matrices). The producer’s builder takes the colour factor in a canonical order and the Lorentz legs in route order, so it carries a compensating −1 on these four routes. The selector reproduces exactly these four pairs from the census edge order. Applying only one of the two flips would give $-(6D-5)$; the data exclude that by 200%.
- **Light siblings.** Every dressed parent has exactly five massless-quark bubble siblings, one per flavour: d, u, s, c, b (PDG 1–5, producer tags q1 = d, q2 = u, q3 = s, q4 = c, q5 = b). That makes 130 routes. They are distinct directed routes with weight +1 (two closed-fermion signs) and identical values per unit $n_l$. All 130 belong to another flavour sector ($n_h^1 n_l^1$), not to this result. 12 of them (the d-quark siblings of the 12 bridge parents) are evaluated as checks, and 8 of those 12 also against the pinned Compton benchmark. The other 118 are classified at census level only.

## Results

All values are in GeV⁻² (raw measure unless stated). Every entry carries its own absolute error (2Re and 2Im separately). Errors are added linearly over classes for subtotals (see [Errors](#errors)). Every class, subtotal, the 26-gluon and 26-ghost sums and all 52 graphs are stored for raw and exp, 2Re and 2Im, ε⁻²…ε¹ in [`results.json`](results.json). Per-graph helicity series are in the fixtures; `python -B verify.py --graph D0861` prints them.

**Archived 500 GeV, μ = mₜ**

| set | 2Re ε⁻¹ | 2Re ε⁰ | 2Im ε⁰ | 2Re ε¹ | exp 2Re ε⁰ |
|---|---:|---:|---:|---:|---:|
| bridge R1 (12) | +5.708808675e−07 ± 6e−21 | −1.436206438e−07 ± 1.5e−21 | 0 ± 1.4e−21 | +1.190345468e−06 ± 1.2e−20 | +5.154221152e−07 ± 8e−21 |
| bridge R2 (12) | +8.110332866e−07 ± 8e−21 | +6.993801030e−07 ± 7e−21 | 0 ± 7e−21 | +1.959914501e−06 ± 2.0e−20 | +1.635662339e−06 ± 1.7e−20 |
| bridge, both beams (24) | +1.381914154e−06 ± 1.4e−20 | +5.557594592e−07 ± 9e−21 | 0 ± 9e−21 | +3.150259969e−06 ± 3.2e−20 | +2.151084454e−06 ± 2.5e−20 |
| K line, Compton s (8) | +4.033736124e−07 ± 6e−21 | −2.388687145e−07 ± 1.5e−20 | +1.267235577e−06 ± 2.0e−20 | −1.092999709e−06 ± 1.9e−20 | +2.267984213e−07 ± 2.2e−20 |
| S line, H triangle (4) | −3.508903162e−07 ± 4e−20 | −2.513367339e−06 ± 6.2e−19 | −1.946091853e−06 ± 7e−20 | +4.535290242e−06 ± 5.4e−19 | −2.918446113e−06 ± 6.7e−19 |
| K line, H triangle (4) | −3.508903162e−07 ± 5e−20 | −2.763186507e−06 ± 1.1e−18 | −1.606810221e−06 ± 7.7e−19 | +2.656947876e−06 ± 3.7e−18 | −3.168265281e−06 ± 1.2e−18 |
| K line, box (12) | +2.690992515e−07 ± 2.0e−12 | +3.062348655e−06 ± 1.3e−11 | +1.282705665e−06 ± 8.3e−12 | −2.224134041e−06 ± 2.1e−11 | +3.373005262e−06 ± 1.6e−11 |
| **all 52** | **+1.352606386e−06 ± 2.0e−12** | **−1.897314446e−06 ± 1.3e−11** | **−1.002960832e−06 ± 8.3e−12** | **+7.025364337e−06 ± 2.1e−11** | **−3.358232575e−07 ± 1.6e−11** |

**All 52 at the other event and scale combinations** (ε⁻¹ is the same at both scales, as it must be for the single UV pole of Π times a finite parent)

| event, scale | 2Re ε⁻¹ | 2Re ε⁰ | 2Im ε⁰ | 2Re ε¹ | exp 2Re ε⁰ |
|---|---:|---:|---:|---:|---:|
| 500, μ² = 1 GeV² | +1.352606386e−06 ± 2.0e−12 | −2.978818903e−05 ± 5.4e−11 | −9.361951808e−06 ± 1.4e−11 | +3.337044386e−04 ± 7.2e−10 | −2.822669784e−05 ± 5.7e−11 |
| 1000, μ = mₜ | +4.736594072e−07 ± 1.4e−17 | −8.890793507e−07 ± 6.2e−17 | +4.802904484e−07 ± 5.5e−17 | +1.309569982e−06 ± 2.1e−17 | −3.422720914e−07 ± 7.9e−17 |
| 1000, μ² = 1 GeV² | +4.736594072e−07 ± 1.4e−17 | −1.067447720e−05 ± 3.6e−16 | −7.848223126e−07 ± 1.4e−16 | +1.207561594e−04 ± 4.3e−15 | −1.012766994e−05 ± 3.7e−16 |

At 1 TeV and μ = mₜ the class values of 2Re ε⁰ are:

| class | value |
|---|---:|
| bridge R1 | −1.200718355e-07 |
| bridge R2 | −2.794851275e-07 |
| K-Compton | −4.516421283e-07 |
| S triangle | +1.189509892e-08 |
| K triangle | −5.415599235e-08 |
| box | +4.380634007e-09 |

The bridge is real (Δ > 0 and a spacelike bubble). The imaginary parts come from the timelike K and s bubbles and from the s-channel cuts of the H-only triangle and box families. At the archived point the 26 gluon loops give −1.843026915e−6 and the 26 ghost loops −5.428753073e−8 of the finite 2Re.

## Polarization reference

Moving both gluon reference vectors from the opposite beam to the top momentum changes this subset by large signed amounts. The verifier recomputes these numbers from the shipped `ref_top` reruns of all 52 graphs:

| raw 2Re ε⁰, μ = mₜ | 500 GeV: opposite beam → top | relative | 1 TeV: opposite beam → top | relative |
|---|---:|---:|---:|---:|
| bridge R1 | −1.4362e−07 → −1.4298e−07 | 0.4% | −1.2007e−07 → +9.1983e−08 | 177% |
| bridge R2 | +6.9938e−07 → +6.9824e−07 | 0.2% | −2.7949e−07 → −3.5373e−07 | 27% |
| K line, Compton s | −2.3887e−07 → −2.3098e−07 | 3.3% | −4.5164e−07 → −4.1492e−07 | 3.7% |
| S line, H triangle | −2.5134e−06 → −2.4542e−06 | 2.4% | +1.1895e−08 → −2.5944e−08 | 210% |
| K line, H triangle | −2.7632e−06 → −2.6982e−06 | 2.4% | −5.4156e−08 → +4.8256e−08 | 210% |
| K line, box | +3.0623e−06 → +2.9949e−06 | 2.2% | +4.3806e−09 → −1.5810e−07 | 690% |
| **all 52** | **−1.8973e−06 → −1.8332e−06** | **3.1%** | **−8.8908e−07 → −8.1245e−07** | **72%** |

All published values use the **nominal** opposite-beam reference; the top-momentum (**switched**) reference values are diagnostics, not alternatives. This is the gauge dependence of the chosen subset, not a numerical problem.

- **What the dressing does.** For every dressed parent, $\Pi_{YM}(q^2)$ multiplies a one-loop parent amplitude. That parent is gauge invariant only as part of the complete one-loop closed-top set.
- **Complete parent set.** Dividing the dressed graphs by $\Pi_{YM}$ recovers the 20 one-loop parents. Their sum moves by only 4.2e−10 (archived; box-quadrature limited) and 8.7e−13 (1 TeV) relative under the same change, while the six parent classes move by 1–4% (archived) and by up to 32× (ComptonR1, 1 TeV).
- **Why the subset moves.** The dressed subset weights each parent class with a different $\Pi_{YM}(q^2)$, because the virtualities differ (R₁, R₂, K, s). So the reference dependence of the classes does not cancel.
- **What would restore invariance.** Gauge invariance needs at least the gauge/ghost vertex corrections and contact bubbles excluded above. Those graphs are not part of this set.

**Ward test.** Replacing $\varepsilon_1$ by $p_1$ on the complete parent set (archived, μ = mₜ, complex $\langle B|M_1\rangle$ at ε⁰ without the factor 2) gives a total of 3.3e−12. That is 1.5e−8 of the largest Ward-contracted class (TriangleR2, 2.2e−4) and 3.5e−7 of the largest physical class (Box, 9.6e−6). The beam-1 Ward-contracted classes vanish identically (≤ 4e−32). The producer’s record states the physical-class denominator in the 2⟨B|M₁⟩ normalisation (1.93e−5); its Ward-contracted classes there reach 4.31e−4 and 1.91e−4.

**Helicity selection on the H-only triangles.** With the opposite-beam reference only the 8 same-gluon-helicity (J_z = 0) states of the S-line and K-line H-triangle classes are non-zero. The 8 opposite-helicity states vanish to ≤ 3e−31 of the largest one at every event and scale. Only those 8 states can test the $(6D-5)$ ratio or the light-quark ratio on these classes. All other classes have all 16 states non-zero.

## Checks and what they can detect

`python -B verify.py` recomputes everything below from the pinned inputs with the standard library and compares every published number. It takes about 4 s on one core.

| check | result | detects | does not test |
|---|---|---|---|
| Census re-selection ([`selection.py`](selection.py)) | ledger 5678 → 1019 → 778/61/180 → 92/18/18/52; classes, pairs, 20 parents, 130 siblings and 128 exclusions equal the producer’s, ID by ID | wrong, missing, duplicated or invented routes; class or parent mix-ups | values |
| Exact-D self-energy from Feynman rules ([`tensor.py`](tensor.py)) | $A_g = 3(6D-5)/(4(D-1))$, $A_{gh}=3/(4(D-1))$, $B_g/A_g=-(7D-6)/(6D-5)$, $B_{gh}/A_{gh}=D-2$, $A_q=-(D-2)/(D-1)$; gluon + ghost transverse; $A_{YM}/A_q=-3(3D-2)/(2(D-2))$; at D = 4, $A_{YM}=5=\tfrac53C_A$ and $A_q=-\tfrac23=-\tfrac43T_F$ | ghost sign or omission, gluon symmetry factor (each gives a non-transverse sum), normalisation of Π | — |
| Ghost momentum convention | outgoing-ghost (native) and incoming-ghost conventions give the identical tensor. Mixing them between the two vertices keeps $A_{gh}$ but breaks transversality ($B_{gh}$ changes). | inconsistent ghost leg orientation, at the tensor level | at the amplitude level it is invisible whenever $q^\mu q^\nu$ decouples, as it does here |
| $G_g = (6D-5)\,G_{gh}$ per dressed parent, helicity and order (26 pairs, 4 event/scale) | ≤ 2.2e−12 relative | ghost sign, a single V36 flip on the four odd-leg-order pairs, symmetry factor, ghost colour, mis-paired routes; also that $q^\mu q^\nu$ decouples on every graph (the B ratios differ) | the common parent |
| V36 leg exchange ([`tensor.py`](tensor.py)) | kinematic −1, colour −1, full vertex +1; cyclic +1 | a colour-only or kinematic-only flip | — |
| H-triangle helicity selection | 8/16 non-zero (J_z = 0) at every event and scale, others ≤ 3e−31 | a polarization or helicity-label error on the H-only classes | — |
| Light-sibling identity $G_g+G_{gh} = -\tfrac{3(3D-2)}{2(D-2)}G_{q}$ (12 bridge parents, q1 = d quark, archived, μ² = 1, full colour, per helicity) | 1.0e−15 | the gauge/ghost bubble against an independent bubble species in the same builder | the 1 TeV point; triangle and box classes |
| Pinned $n_l n_h$ Compton benchmark: the 8 bridge t/u graphs with the bubble replaced by one d-quark bubble, symmetric colour, exp measure, μ² = 1, archived | ε⁻⁴…ε¹ agree to 5.2e−16 | the whole pipeline normalisation and conventions, and the parent at O(ε) and O(ε²) for the Compton t/u parents | the s-ordering, triangle and box parents; full colour; 1 TeV. The pinned benchmark is itself a native project computation. Its single pole is MadLoop-checked and its published-bank comparison is at 1 TeV only, so this is a shared-convention test. |
| One-loop parents from two dressed lines (six parents: bridge-s vs K, S vs K) | $M_1$ orders 0…2 agree to 2.4e−12; ε⁻¹ of the two lines agree to 1.5e−12 | virtuality and branch of the bubble, which line is dressed, the cross-class limit $\Pi$ pole independent of $q^2$ | the parent’s own O(ε) part, which both lines share |
| MadLoop one-loop classes (`benchmarks/oracle/two_loop_gg/closed_higgs_classes.csv`, compiled MadLoop, 4D + R2, finite, signed complex, per helicity) against $2\langle B|M_1\rangle_{\epsilon^0}$ extracted with the derived $\Pi_{YM}$ | ComptonR1/R2, TriangleR1/R2, TriangleS ≤ 1.0e−12 (archived) and ≤ 1.6e−12 (1 TeV) relative, per helicity ≤ 4e−15 of the Born. Box 1.25e−7 (archived) and 3.2e−11 (1 TeV). | parent sign, colour, mass, kinematics, the absorptive phase and contour validity of the complex families, for all six classes and all 16 helicities | **only the parent at ε⁰, which fixes the dressed ε⁻¹ coefficient alone.** The dressed ε⁰ and ε¹ need the parent at O(ε) and O(ε²), which MadLoop does not provide. |
| μ transport $M(\mu)=\sum_k M(m_t)_{n-k}(2L)^k/k!$ per graph and helicity | 3.3e−15 | scale and root handling | — |
| exp = $e^{2\gamma_E\epsilon}$ raw; helicity closure; doubled parts | 2.2e−16, 5.0e−16, exact | assembly | — |
| Polarization reference and Ward on the complete parent set | see above | polarization vectors, missing parents, non-transverse closed-top current | — |
| Rebuilt class values and candidate-model errors against the producer’s summary | within 1e−14 of each class magnitude (summation order only) | producer bookkeeping | — |
| Error model against the reviewer’s independent values ([Errors](#errors)) | candidate model: 44/96 H-triangle exceedances reproduced; release model: 0/240, every difference ≤ 0.494 u | an error bar that does not cover the true error, or loses its margin | the box class (no componentwise independent values) |
| exp errors against the propagated raw errors | release 0 entries below; candidate 155 below (47 at ε⁰) | signed cancellation in the exp radii | — |
| Replay commands ([`replay.py`](replay.py)) | all 30 shipped runs rebuilt with explicit `--m`/`--lam-c`; tri8 production `--m 48 --lam-c 4.0` | a replay that relies on the post-11:30Z default | the run itself (needs numpy/mpmath/sympy; see [Reproduce](#reproduce)) |

**What the external inputs reach**

- **MadLoop.** All six parent classes, all 16 helicities, both events, at ε⁰ of the one-loop parent only. Through $M_2 = \Pi\,M_1$ this pins the dressed ε⁻¹ coefficient of every class.
- **Pinned Compton sibling benchmark.** The O(ε) and O(ε²) parts of the bridge t/u (Compton) parents in symmetric colour at the archived point only. These parts feed the dressed ε⁰ and ε¹.
- **Independent review (class level only).** The reviewer recomputed every class from first principles with code that imports nothing from the producer: the five non-box classes componentwise at all four points (real families to ≤ 3.4e−15; H-triangles to 8e−16…3.7e−15 against the m = 64 variation). For the box it compared class sums only: 1.4e−7…3.6e−7 (500 GeV) and 1.4e−12…3.4e−12 (1 TeV) against an internal massive-parent box review (milestone `heavy-six-boxes-review.json`, sha256 `d50a25aa…8243`, not in git), and 5.8e−6…5.4e−5 (500 GeV) and 1e−7…2.4e−7 (1 TeV) against its own Duffy 3D integral including all 16 helicities. These massive-parent matches are class-level: no external input checks individual box graphs.
- **What no external input reaches.** The dressed ε⁰ and ε¹ of the s-ordering bridge, K-line, H-triangle and box classes rest on the native parent at O(ε), O(ε²). Apart from the class-level independent recomputation above, they are tested only internally, by the two-line consistency and by quadrature variation.

### Why the scalar VP replacement holds

The bubble is $\Sigma^{\mu\nu} = I_2\,(A\,q^2 g^{\mu\nu} + B\,q^\mu q^\nu)$, and the gluon and ghost loops have different $B/A$. Replacing it by $\Pi\,(q^2 g^{\mu\nu} - q^\mu q^\nu)$, a scalar times the parent, needs $q^\mu q^\nu$ to drop out at one end of the dressed line:

- **S line and the H-triangle classes.** The dressed line ends on the closed-top Hgg triangle, which is transverse in that gluon momentum for each orientation of the loop.
- **K line on the box and K line in the Compton s ordering.** A single closed-top Hggg box is **not** transverse in K: $K_\nu B^{\alpha\beta\nu}$ leaves a difference of two Hgg triangles. The tree ggg end of the Compton s ordering is not transverse in K either. Here the replacement rests solely on the other end: the on-shell open-top current is conserved, $K_\mu\,\bar u(p_3)\gamma^\mu v(p_4) = \bar u(p_3)(\not p_3 + \not p_4)v(p_4) = (m_t - m_t)\,\bar u v = 0$.
- **Data check.** Whatever the argument, $G_g = (6D-5)G_{gh}$ per graph, helicity and order (≤ 2.2e−12) holds only if $q^\mu q^\nu$ decouples, because $B_g/A_g \ne B_{gh}/A_{gh}$.

### Deliberate corruptions

The verifier also requires each of these 24 corruptions to be rejected:

- **Signs.** A sign flip of one gluon graph; only one of the two V36 flips on one odd-leg-order bridge pair.
- **Ghost legs and pairing.** Ghost routes attached to the wrong parents; a mixed ghost-momentum (leg orientation) convention in the bubble tensor.
- **Normalisation.** Ghost normalisation ×2 (symmetry factor); overall normalisation ×2.
- **Branch and scale.** A conjugated timelike bubble branch; μ runs exchanged; a scale mislabelled as μ² = 2 GeV²; raw values relabelled as exp.
- **Missing or extra graphs.** A dropped helicity; a dropped insertion; a duplicated insertion; an invented graph ID.
- **Published table.** An altered published finite value (10⁻⁹ relative); an altered published box error; a bridge entry replaced by the S-line entry.
- **One per review objection.** OBJ-1: H-triangle errors from the zero-margin candidate rule; the safety margin 2 dropped; the review’s prose count 34/96 in place of the computed 44/96. OBJ-2: an exp error taken on the exp series. OBJ-3: a tri8 replay relying on the post-edit default `lam_c`. OBJ-4: a kinematic V36 flip without the colour flip. OBJ-5: a non-zero J_z = 2 helicity on an H-triangle graph.

## Errors

Every class, event, scale, measure, order and part (2Re, 2Im) has its own absolute error. The components are stored in `results.json → points.*.classes.*.*.components`. The rule is set on the raw measure:

$$u = M \cdot \max\big(|\text{prod}-\text{variation}|,\ |\text{prod}-\text{independent}|\big) + 10^{-14}\,|\text{prod}|_{\mathbb C}$$

- **Margin M = 2 for the real-Δ and H-triangle classes.** Their references (the m = 64, λ_c = 2 variation and the reviewer’s independent values) are about 100× more accurate than production. So |prod − ref| measures the production error itself, and a safety factor is needed. The two references agree with each other to 0.37 of the floor, a check that does not involve the rule.
- **Margin M = 1 for the box.** Its variation (m₄ = 48) is the less accurate rule. So |prod − var| already over-estimates the m₄ = 64 production error: the reviewer finds the box errors conservative by 18–30× (500 GeV) and 18–500× (1 TeV) against its class-level references.
- **Floor.** 10⁻¹⁴ of the complex modulus of that order, applied to 2Re and 2Im alike. The real-Δ classes have no measured variation at three of the four points. Their error is the floor plus twice the independent difference (≤ 3.4e−15 relative), and their 2Im is exactly 0 in production.
- **Scale and measure.** The box at μ² = 1 and every exp entry are obtained by moving the raw radii linearly through the exact positive series factors $e^{2L\epsilon}$ and $e^{2\gamma_E\epsilon}$: $u_n' = \sum_k u_{n-k}\,c^k/k!$, separately for 2Re and 2Im. Two signed variations cannot cancel in a radius. These are bounds, not correlated estimates: the true errors of neighbouring orders are correlated (one quadrature rule), and the linear propagation ignores that in the conservative direction.
- **Subtotals.** Class errors are added linearly.

**Before and after.** The pre-review candidate package used the producer’s rule $\max(|\text{prod}-\text{var}|, 10^{-14}|\text{component}|)$, evaluated separately on the raw and the exp series. Against the reviewer’s independent values that rule fails on **44 of the 96** H-triangle entries (34 at 500 GeV, 10 at 1 TeV), worst 1.1538× at 1 TeV, μ² = 1, S line, exp ε¹ 2Im. It also fails on 56 real-family entries whose 2Im radius was zero or ~1e−55, and it gave exp radii below the propagated raw radii on 155 entries (47 at ε⁰). The verifier reproduces these counts from the shipped data (`checks.uncertainty_review`). The release model has 0 failures on all 240 entries, the largest difference being 0.494 u. It is never smaller than the candidate on any of 512 entries. Every entry’s before/after pair is in `checks.uncertainty_before_after`. The box dominates every subtotal, so the headline errors barely move:

| all 52, 2Re ε⁰ (2Im ε⁰) | raw before → after | exp before → after |
|---|---|---|
| 500 GeV, μ = mₜ | 1.3e−11 → 1.3e−11 (8.3e−12 → 8.3e−12) | 1.6e−11 → 1.6e−11 (7.9e−12 → 8.6e−12) |
| 500 GeV, μ² = 1 | 5.4e−11 → 5.4e−11 (1.4e−11 → 1.4e−11) | 5.7e−11 → 5.7e−11 (1.4e−11 → 1.4e−11) |
| 1 TeV, μ = mₜ | 6.2e−17 → 6.2e−17 (5.5e−17 → 5.5e−17) | 7.8e−17 → 7.9e−17 (5.0e−17 → 6.0e−17) |
| 1 TeV, μ² = 1 | 3.5e−16 → 3.6e−16 (1.4e−16 → 1.4e−16) | 3.7e−16 → 3.7e−16 (1.4e−16 → 1.5e−16) |

The H-triangle class errors themselves roughly double: for example, the K-line 2Re ε⁰ at 500 GeV, μ = mₜ goes from 5.3e−19 to 1.1e−18.

**H-triangle production.** The tri8 production runs used a fixed contour scale $\lambda_c = 4$ and m = 48 for every family (`--m 48 --lam-c 4.0`), not the later automatic choice. Their true error is 1e−13 to 6e−13 relative, against 8e−16 to 3.7e−15 for the m = 64, $\lambda_c = 2$ variation.

**Archived timelike box.** At the archived point $K/4m_t^2 = 1.021$, just above the $t\bar t$ threshold of the K line, so two thresholds pinch on a simplex edge.

- **Contour scans.** The per-family scans give relative changes between m and 3m/4 of 7.3e−7, 6.5e−6 and 2.9e−7 at the chosen $\lambda_c$ (8, 4, 8).
- **Superseded contour.** The superseded run with λ = 0.5/M at m₄ = 48 differs from production by 5.3e−6 relative at ε⁰, about the same as the m₄ = 48 variation. Both are of the m₄ = 48 rule rather than of the contour.
- **External check.** MadLoop agrees with the extracted parent class to 1.25e−7 relative. That is better than the quoted error, but it tests ε⁰ of the parent only.
- **What remains.** The box ε⁰ and ε¹ errors (1.3e−11 and 2.1e−11 absolute) rest on one deformation family with an internal m-variation. The independent review checks them at class level only. Against an internal massive-parent box review the box class agrees to 1.4e−7…3.6e−7 relative at 500 GeV, inside the quoted 4.3e−6. The reviewer’s own Duffy 3D integral agrees to 5.8e−6…5.4e−5 at 500 GeV. That is within that integral’s own self-convergence (1.4e−5 at ε⁰), so it does not bound the error; it is a lower-precision cross-check.

**Alternate contour at 1 TeV.** The two superseded H-triangle contours differ from production at ε⁰:

| superseded contour | S line | K line |
|---|---:|---:|
| absolute λ = 1 | 3.6e−2 | 2.7e−3 |
| λ = 0.5/M | 9.1e−4 | 3.2e−4 |

Production uses a fixed $\lambda_c$ = 4 for every family. It agrees with the $\lambda_c$ = 2, m = 64 contour to 1.2e−11 relative or better, and its TriangleS parent agrees with MadLoop to 5e−13 at ε⁰. Two valid deformations must agree by Cauchy’s theorem, so the superseded values are unconverged, not a different branch. They are pinned and excluded. At 1 TeV the box’s chosen $\lambda_c$ converges to 2e−11 to 7e−10 per family, its m₄ variation is 1.4e−8 relative at ε⁰, and MadLoop agrees with the parent to 3.2e−11. No alternate-λ box contour exists at 1 TeV. The producer’s λ = 0.5 box runs at 1 TeV left empty logs.

**Limits that no error bar covers**

- The values are bare and partial, and they depend on the polarization reference.
- The O(ε) and O(ε²) parent inputs of the non-Compton classes are tested only internally.
- The light-sibling, Compton and two-line checks use the same builder, atoms, Born, colour basis and events as production. They test the gauge/ghost-specific parts and conventions, not the shared machinery itself.

## Independent review

An independent reviewer recomputed the selection, the exact-D self-energy and every class from first principles with code that imports nothing from the producer. The signed review is `checks/native-campaign/post-maintenance-20261209T0909Z/milestones/gg-closed-higgs-52-independent.json` (sha256 `7dc2b267…f73508`, not in git). Its componentwise independent values for the five non-box classes ship in [`fixtures/review-independent.json`](fixtures/review-independent.json), pinned to the review’s `audit_03` output (sha256 `e2b86808…32b5`).

- **Verdicts.** Central values: confirmed for all six classes and the 52-graph sum, at both events, both scales, both measures, 2Re and 2Im, ε⁻²…ε¹. Uncertainty and reproducibility: confirmed with six objections, all resolved in this release.
- **Count correction.** The review’s OBJ-1 title and prose say 34/96 exceedances. Its own computed count and the raw `audit_03` data give **44/96** (34 at 500 GeV + 10 at 1 TeV). The verifier reproduces 44 and rejects 34.

| objection | resolution |
|---|---|
| OBJ-1: zero-margin tri8 rule fails on 44/96 H-triangle entries (≤ 1.154×) | Frozen centrals kept. New componentwise rule with margin 2, the independent comparison and a complex-modulus floor; 0/240 failures, worst 0.494 u; before/after recorded for every entry ([Errors](#errors)) |
| OBJ-2: exp errors below raw errors through signed cancellation | exp and μ² = 1 box radii propagated linearly from the raw radii; guarded in the verifier (0 entries below) |
| OBJ-3: tri8 not reproducible with the default CLI after the 11:30Z edit | [`replay.py`](replay.py) rebuilds every run with explicit flags (tri8: `--m 48 --lam-c 4.0`) from the package alone; bitwise math vs metadata separated; measured partial and full replays ([Reproduce](#reproduce)) |
| OBJ-4: scalar VP replacement justification on the box and K-Compton classes | $K_\mu\bar u\gamma^\mu v = 0$ stated as the sole reason there; the double V36 flip proven in `tensor.py` ([Why the scalar VP replacement holds](#why-the-scalar-vp-replacement-holds)) |
| OBJ-5: Ward denominator and the 8/16 H-triangle helicities | Both Ward ratios reported with the quantity named; 8/16 selection checked at every event and scale ([Polarization reference](#polarization-reference)) |
| OBJ-6: literal cost mixed with avoidable recomputation | Literal, avoidable and projected costs kept apart ([Cost](#cost)) |

## Provenance

- **Status: released after independent review.** See [Independent review](#independent-review) and `provenance.json → independent_review`.
- **Producer.** The campaign is `checks/native-campaign/gg-single-heavy-closed-higgs-gauge-bridge-20261209` (not in git); its handoff milestone has sha256 `c363ce8b…9060`. All 165 manifest entries were re-hashed before packaging, and the manifest (`ba32694a…68cd`) is pinned. Neither the producer campaign nor the review was modified.
- **Shipped producer files.** The 30 shipped files are gzip copies whose decompressed bytes must equal their manifest hashes: 12 production runs, the variations, the reference and Ward reruns, and the sibling runs. The README, selection, check outputs and all producer scripts are carried byte-for-byte in `fixtures/producer-record.json.gz`.
- **Superseded and redundant runs.** The 16 superseded runs are frozen: pinned with their reasons and their measured offsets from production, and not used. They comprise the real-Δ rule on complex families (n40, wrong by 10⁶), the λ = 1 and λ = 0.5/M deformations, the earlier λ = 0.5/M box, and the first two bubble-check revisions without the route-derived parity. An earlier bridge-only run is redundant: it is identical to the production subset at 0.
- **Post-production script edit.** The ten tri8 outputs (production, variations, two reference reruns) were written at 11:23Z by a `run_point.py`/`atoms_g.py` whose complex families used a fixed `lam_c`. At 11:30Z both scripts were changed to default `lam_c` to `auto` and to record `complex_family_quadrature`; tri8 was not rerun. The stored `quadrature` arguments of each file are complete (`m_composite` 48 or 64, `lam_c` 4.0 or 2.0), but the ten files carry no `complex_family_quadrature`. The producer’s `make_summary.py` labels tri8 “m=48 auto” and its README says every complex output stores `complex_family_quadrature`; both are wrong for tri8. The pinned scripts are the post-edit ones; with explicit flags they reproduce the 11:23Z numbers bit for bit.
- **Producer inputs outside git.** The k7q2 helicity/Born modules `kin.py` and `evaluate.py` and the authors’ 1 TeV point file are pinned (sha256 in `provenance.json`) and shipped in `fixtures/replay-inputs.json.gz` for the replay. The point file’s momenta and top mass equal the released `points.json` entry; the verifier checks this through the exact invariants and $m_t$.
- **Producer software.** Nix Python 3.14 (sympy, mpmath, numpy). The producer did not record library versions; the replays below used nix python 3.14.7.

## Cost

All timings are single-core process seconds on the shared host itphlies (load 250–470). [`costs.json`](costs.json) has the numbers, [`replay-measured.json`](replay-measured.json) the replays.

- **Literal producer cost.** 19,966.5 s = **5.55 process-hours** over the 36 non-superseded producer runs. By category: production and the redundant bridge run 10,002.8 s (13 runs), controls 8,380.3 s (15), variations 1,543.7 s (6), light siblings 39.7 s (2). This covers the 52 VP insertions only, not the full two-loop amplitude, the 128 excluded closed-Higgs routes or the 61 released graphs.
- **Avoidable parts of it.** Recomputing μ² = 1 from scratch took 4,865.5 s; the exact bare transport takes 0.013 s per event for all 52 graphs × 16 helicities × 2 measures, as measured here (the reviewer reports below 1 ms at class level). The three box controls recomputed the invariant-only box atoms, 6,462.2 s; reusing them was not tried, so that saving is not a measurement.
- **Projected cost of a new event: 6–8 min.** This is an extrapolation, not an end-to-end timing. It assumes a fixed-$\lambda_c$ box (about 2 min per the producer, instead of the 1,899–2,584 s automatic scan), plus real32 (152–210 s) and tri8 (54–56 s) at one scale, and exact transport to the other.
- **Verification.** `verify.py`, all checks and the 24 corruptions: about 4 s.

## Reproduce

```sh
python -B benchmarks/gg-single-heavy-closed-higgs-vp/verify.py
python -B benchmarks/gg-single-heavy-closed-higgs-vp/verify.py --graph D1583
```

The verifier needs only Python ≥ 3.10 and the repository files pinned in `provenance.json`, and it works from a clean `git archive`. `verify.py --write` regenerates `results.json` and `costs.json`; `build.py` re-creates the fixtures from the producer campaign and the review.

**Regenerating the producer numbers.** [`replay.py`](replay.py) lays out the pinned producer scripts, selection, census and the three inputs outside git in a fresh directory, runs `run_point.py` with the arguments stored in each shipped run, and compares graph by graph: bitwise for the mathematics (`raw`, `exp`, per-helicity series, structure fields, subsets), separately for metadata (timings, `build_seconds`, the quadrature record, `complex_family_quadrature`). It needs a Python with numpy, mpmath and sympy.

```sh
python -B replay.py --list                                                      # the 30 commands
python -B replay.py --python PY --run methodA-tri8-archived-mt --graphs D0712,D0322   # partial
python -B replay.py --python PY --run methodA-tri8-1TeV-mu1                     # one full file
python -B replay.py --python PY --run all                                       # all 30 shipped runs
```

Measured here, one process, 13:34–13:45Z:

| replay | math | wall / CPU |
|---|---|---|
| tri8, D0712 + D0322, archived, μ = mₜ, `--m 48 --lam-c 4.0` | bitwise equal | 18.7 s / 18.4 s |
| same with the post-edit default (`--post-edit-default`, no `--lam-c`) | differs by up to 2.6e−19 | 16.4 s / 16.2 s |
| real32, D0861 + D0369, archived, μ = mₜ | bitwise equal | 16.7 s / 16.4 s |
| box, D1584, 1 TeV, μ = mₜ (automatic $\lambda_c$ scan) | bitwise equal | 102.7 s / 101.1 s |
| tri8, full file (8 graphs and all subsets), 1 TeV, μ² = 1 | bitwise equal | 91.7 s / 90.3 s |

A full replay of the 30 shipped runs was not repeated; the producer’s own timings for them total 5.24 process-hours.

## Not computed or not claimed

- No renormalised, IR-subtracted or physical combination, and no sum with the released 33, 28 or 61. Those use the same Born, scales and reference, but the union of disjoint gauge-dependent subsets is not a defined observable without a separately verified common projection and scope. There is no physical “113”.
- The 128 other closed-Higgs routes are not computed.
- The 130 light-flavour siblings belong to the $n_h n_l$ sector and are not computed, beyond the 12 d-quark routes used as checks (8 of them also against the pinned Compton benchmark); 118 are census-only.
- There are no independent O(ε) parent inputs for the non-Compton classes beyond the reviewer’s class-level recomputation, and no external check of individual box graphs.
- There is no 1 TeV light-sibling or Compton check.
