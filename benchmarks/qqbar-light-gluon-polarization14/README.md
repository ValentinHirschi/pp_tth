# Light-quark two-loop polarization of the s-channel gluon in q q̄ → t t̄ H

This directory benchmarks the bare two-loop **one-particle-irreducible self-energy of the exchanged s-channel gluon** with one closed massless light-quark loop, at order n_l, in full colour. There are **14 directed native routes**. Seven have the Higgs next to the top and seven have it next to the antitop. Each route interferes with the sum of the two Born diagrams. The package derives every number from the native graphs of this repository, exactly in D dimensions, with standard-library Python only. `run.sh` regenerates every file and `verify.py` checks it.

This is a **Feynman-gauge building block**. It is not a physical cross-section, not a full q q̄ amplitude and not a gauge-invariant subset. Its C_A T_F part depends on the gauge parameter, as shown exactly below. Part of it overlaps the published Abelian six. Combine it with other results only through the colour ledger.

## Scope and overlap

| Group | Routes (one-flavour native names) | Colour | Status |
|---|---|---|---|
| quark self-energy insertions | D091, D092 (H next to t), D099, D100 (H next to t̄) | C_F T_F | entirely in the public C_F T_F six (`../two-loop-abelian-vector-current.json`) |
| gluon exchanged inside the loop | D093 (t), D101 (t̄) | (C_F − C_A/2) T_F | C_F T_F part public; **−C_A T_F/2 fragment new** |
| light triangle + g g g | D031, D033 (t), D036, D038 (t̄) | C_A T_F (−3i/4 colour, −i Feynman phase) | **new** |
| gluon loop with a light bubble on one line | D014 (t), D017 (t̄) | C_A T_F | **new** |
| four-gluon tadpole with a light bubble | D086 (t), D087 (t̄) | — | exactly zero (scaleless; the native inventory also lists both as proven scaleless) |

`census.json` identifies routes by **directed native ID plus colour tag**, never by D-label. Five-flavour names differ: five-flavour "D014" is a different route. The 70 five-flavour copies are matched by flavour-blind structure, and all 60 nonzero copies are re-derived with identical forms. The ledger has 16 fragments: 6 public, 8 new and 2 zero. It has no duplicate and no missing route, and these checks are enforced.

The 14 routes are disjoint from every other evaluated set. These are the 12 released partners, the eleven Vq0|Bq|T1 chains, the 23-route union, the eight incoming non-Abelian graphs (a separate class, `../qqbar-incoming-nonabelian`), D098/D106, the C_F top-line eight, the n_l n_h factorised routes and all one-particle-reducible chains.

**Use exactly one of these assemblies:**
- `published_CF_projection_of_six` from the public file + `new_CA_TF_total`;
- `all14_full_colour` **instead of** the public six, never on top of it.

The two assemblies are identical: `all14 = published C_F projection + new C_A`. This holds at every chart, order and component, to a relative 1.7e-16 on the 25-digit values. The new C_A set is the six new routes plus the two −C_A T_F/2 fragments. Never add the incoming eight to either assembly as part of this class.

## Observable and conventions

- **Quantity.** Signed 2Re and 2Im of 2⟨B|M_G⟩, **summed (not averaged)** over the 16 four-dimensional helicities and all colours. It is given per unit n_l, in GeV⁻², with g_s = |g_Htt| = 1.
- **Scheme.** HV, D = 4 − 2ε, Tr 1 = 4. Feynman gauge (α = 1 − ξ_cov = 0) is used for all released numbers. The values are bare, with no counterterms.
- **Formula.** 2⟨B|M_G⟩ = 2⟨B|B_k⟩ Π_T,G(s). Here Π_{μν} = (q²g − qq)Π_T + qqΠ_L, iΠ is the sum of amputated 1PI graphs, and k is the Born diagram on the route's side.
- **Timelike sheet.** (−s − i0)^{−2ε} = s^{−2ε} e^{2πiε}.
- **Measures.**
  - **raw**: (μ²)^ε/(16π²) d^Dk/(iπ^{D/2}) per loop.
  - **exp**: raw × e^{γ_E ε} per loop, so e^{+2γ_E ε} overall.
- **Measure direction.** The direction is confirmed from the series in both ways:
  - The public C_F six "bare" series is reproduced by raw × e^{+2γ_E ε} to 4.4e-15. Raw alone deviates by 0.65, and raw × e^{−2γ_E ε} by 1.43.
  - exp × e^{−2γ_E ε} equals raw exactly.
  - The exp colour totals contain no γ_E.
- **Charts.** There are 8 charts: 2 events × 2 scales × 2 measures.
  - Events: archived 500 GeV with m_t = 173.3, and authors1tev 1 TeV with m_t = the binary64 175.00000000000017 of the fixture.
  - Scales: μ = m_t, with μ² = (exact rational m_t)², and μ² = 1 GeV².
  - Orders: ε⁻⁴ … ε¹. The ε⁻⁴ and ε⁻³ coefficients are exact zeros.
- **Table depth.** The exact form factors in `forms.json` are kept to **ε²**, separately from the physical table depth of ε¹.
- **Data used.** Only pinned public files are used (`common.PINS`): the native inventories, the event fixtures, the public census files and the anchors. The Born overlaps are recomputed **exactly** for the binary64 inputs (`born.py`, explicit Dirac matrices over Q(i)), using the formula of `../qqbar-bridge-partners/analytic.py`.
  - The shared binary64 Born of the producer and reviewer appears only in the old-vs-new comparison. That file stores no source code (`fixtures/producer-blocks.json`).
  - The exact and shared overlaps differ by ≤ 6e-16 relative.

### Archived 500 GeV, μ = m_t, raw measure (one light flavour, GeV⁻²)

| subset | ε⁻² | ε⁻¹ | ε⁰ |
|---|---|---|---|
| published C_F projection of six | 0 | −1.661524013e-07 | +9.707546251e-07 − 1.043966326e-06 i |
| −C_A T_F/2 of D093, D101 | +1.246143009e-07 | +1.336277323e-08 + 7.829747448e-07 i | −2.888319768e-06 + 8.396078044e-08 i |
| light triangles (4) | +2.076905016e-08 | −3.162316402e-07 + 1.304957908e-07 i | −6.670988989e-07 − 1.986941995e-06 i |
| dressed gluon loops (2) | −4.569191035e-07 | +9.340715390e-07 − 2.870907398e-06 i | +6.151915377e-06 + 5.868944569e-06 i |
| **new C_A T_F total** | −3.115357524e-07 | +6.312026720e-07 − 1.957436862e-06 i | +2.596496709e-06 + 3.965963354e-06 i |
| **all 14, full colour** | −3.115357524e-07 | +4.650502707e-07 − 1.957436862e-06 i | +3.567251334e-06 + 2.921997028e-06 i |

The tables in `results.json` list, per chart, every subset and every fragment (`Dxxx:full`, `Dxxx:CF_TF`, `Dxxx:CA_TF`). Each entry has the binary64 values, 25-digit strings, the exact-zero masks and the radii of each component. Fragment and full values sit side by side.

## Exact results (gates 2 and 6)

`derive.py` builds the integrand of iΠ for every route from the native graph. It contracts the integrand with g^{μν} and q^μq^ν over Q(ε). It reduces the result exactly to P = G(1,1,1,1,0) and U = G(0,1,1,0,1) and separates Π_T and Π_L, with the gauge parameter α kept symbolic.

| Check (exact) | Result |
|---|---|
| independence of the loop-momentum routing (4–8 maps per route) | holds |
| 60 five-flavour copies | identical |
| Σ Π_L, C_F T_F set and C_A T_F set separately, each Born side, α⁰, α¹, α² | 0 identically |
| each of the 12 nonzero routes, and the −C_A T_F/2 fragment alone | Π_L ≠ 0 |
| scaleless tadpoles D086 and D087 | Π_T = Π_L = 0 |
| C_F T_F set | α-independent |
| C_A T_F set | α¹ and α² terms nonzero |

The colour totals per Born side are Euclidean, exp measure, at −q² = μ²:
- C_F T_F: −2/ε − 55/3 + 16ζ₃ + O(ε).
- C_A T_F: −5/(3ε²) − 101/(18ε) − 1961/108 − 8ζ₃ + 5/3 ζ₂ + O(ε) at α⁰.
- C_A T_F gauge terms: α(2/(3ε²) − 8/(9ε) + …) and α²(2/(3ε) + 22/9 + …).

All are given through ε² in `forms.json`. They reproduce the reviewer's exact strings, including the fragment and the SU(3) total.

**Literature reach, stated per source.**

- **Ruijl, Ueda, Vermaseren, Vogt, arXiv:1703.08532, anc/gluonB.h.** This source checks the **complete aggregate C_F T_F n_f and C_A T_F n_f bare coefficient functions** at ξ⁰, ξ¹ and ξ². The comparison is exact over Q(ε), for both the rational and the G10 parts, with Π = −gluonB, ξ = ξ_cov = 1 − α (paper eqs. near line 450) and **no fitted constant**. The master conversion U/(εG(1,1))² = r(ε) G10 comes from Γ functions here. G10 = Γ(1+2ε)Γ(1−2ε)²/[Γ(1+ε)²Γ(1−ε)Γ(1−3ε)] equals anc/Masters.prc G10 exactly through ε¹². The C_F master coefficient is therefore a genuine check and is not calibrated. The source carries no per-graph or fragment information.
- **RUVV anc/resMSbar.h** and **Davydychev, Osland, Tarasov, hep-ph/9801380, eq. (Jren)**. These are two independent sources for the MS-bar renormalized finite parts at Q² = μ².
  - The finite parts come from `anchors.py`, which uses Z_a and Z3 together with the gauge-parameter running 1 − α_B = Z3(1 − α).
  - C_F T_F gives −(55/3 − 16ζ₃).
  - C_A T_F gives −(451/36 + 8ζ₃ + 10/3 α − 10/9 α²), matched at every power of α.
  - Omitting the gauge-parameter running is detected.
- **Larin, Vermaseren, hep-ph/9302208, γ₃.** This source gives the Z3 two-loop single poles −2 C_F T_F n_f and −5/2 C_A T_F n_f, which are ξ-independent. The double pole is (5/3 − 2/3 α) C_A T_F n_f, and the counterterm is local, free of γ_E and ζ_n.
- **Native RustRed rows** (`../../reduction/fixtures/two-loop-abelian-current.json`). These cover only the Abelian ranks. The transverse functions over Q(d) equal the C_F T_F set exactly, with ratio 1 for both masters. The Ward rows of D091 and D093 equal our Π_L (ratio −1), so vertex/self = −2.
- **Not claimed.** There is no external per-graph or isolated-fragment check and no full-ttH prediction.

`fixtures/literature.json` holds only small hand transcriptions, with the e-print and member SHA-256s and line ranges. No source files are shipped.

**General D.** The reduction is checked by 6144 integration-by-parts identities over Q(ε), all exactly zero. They cover seeds −1..2 and all d/dk·v and d/dl·v with v ∈ {k, l, q}. A finite set of identities is not a proof for every D. The reviewer's Laporta check at four rational D was likewise a check and not a second general-D proof.

## Error model (gate 4)

Every order and component (Re, Im) has its own radius, including ε¹.

- **Exact zeros.** These are proven from the exact coefficients and set to 0 with radius 0. The rules are: Re_n = 0 iff K_j = 0 for all j ≤ n, and Im_n = 0 iff K_j = 0 for all j < n, for the summed K on each Born side. Nonzero fragments are never clipped.
- **eval.** 60-digit evaluation of exact forms, bounded by 1e-45 × Σ|terms|.
- **storage.** |x| 2⁻⁵³ for the binary64 numbers.
- **input model.** The chart is defined by the binary64 inputs, and for these inputs the Born overlap is exact. A consumer using a binary64 Born, or any relative input perturbation u = 1.2e-15, shifts a value by at most u Σ_k |⟨B|B_k⟩| |C_{k,n}|. This bound is propagated linearly and applied to Re and Im. It is ≥ 1.2e-15 |c_n| at every order. The calibration enters only through u.
- **Total radius.** Linear sum of the components above.

**Old versus new.**
- **Field comparison.** All 768 old signed fields (64 blocks: 8 subsets × 8 charts × 6 orders × 2) agree with the new values within the new radius plus an honest bound of the old number. The old bound includes its binary64 storage and colour weights, its quoted Laurent-contour accuracy and its complex shared Born. The worst field uses 0.22 of its radius.
- **Old noise on proven zeros.** Old values at proven zeros carry noise up to 3.9e-23. The CF ε⁻² Re noise and ε⁻¹ Im noise come from binary64 colour cancellation, and the Im noise elsewhere comes from the 1e-22 i of the binary64 archived Born.
- **Model diagnostic (reproduced).** The ratio 1.2e-15 |c₁| / old δ at ε¹ exceeds 1 in **50 of 56** nonzero blocks.
  - Maximum: **9.013699436740785** at authors1tev | μ²=1 | raw, published C_F projection.
  - Archived maximum: 8.205683.
  - New C_A total at μ² = 1: 4.979785 and 5.494680 (raw), 4.767361 and 5.279532 (exp).
  - This is a model of the input precision, not 50 observed discrepancies.
- **Observed (reproduced).** For each block, the old binary64 components are compared at ε¹ with a binary64 reference computed here with the shared complex Born. The complex magnitude of the difference exceeds the old scalar radius in **4 of 56** blocks, all in the published C_F projection at μ² = 1.
  - authors1tev exp: **1.450200455545891**, identical to the coordinator's value.
  - archived raw: 1.35; archived exp: 1.11; authors1tev raw: 1.94.
  - These differences are 1–2 ulp of c₁, so they depend on the last bit of the reference.
- **New radius.** Against the new complex radius every block passes; the maximum is 0.143.

## Reproduction and timing

```sh
sh run.sh                                 # census, exact derivation, observables, anchors, quick verification
python3 -B verify.py --self-test          # adverse mutations + exact integral tests
python3 -B verify.py --warm               # regenerate data from stored exact forms in a temp dir, byte-compare
python3 -B verify.py --cold OUTDIR        # empty replica with only pinned inputs + sources, full derivation, byte-compare
python3 -B verify.py ... --report PATH    # timed report, outside this directory
```

The cold replay writes a new replica under `OUTDIR/repo`. If that path already exists, it creates a fresh `repo-*` directory under `OUTDIR`. The report gives the replica path.

**Self-test mutations.** Each adverse mutation must be detected against the stored radii or exact identities:
- dropped ε¹ order;
- double counting, in two forms: all14 plus the public six, and full D093/D101 placed in the C_A set;
- a conjugated triangle colour, which also breaks Σ Π_L = 0;
- AutG 2 on D014;
- a missing fragment;
- g^{μν}/(D−1) used instead of the transverse projector;
- raw instead of exp, e^{γ_E ε} applied once, or e^{−2γ_E ε};
- the −s + i0 sheet;
- μ² = m_t, and μ² = 1 on the m_t chart;
- m_t = 173.3 at 1 TeV;
- RUVV ξ read as α;
- Π = +gluonB;
- gauge-parameter running omitted;
- five-flavour D-label confusion.

**Timings.** Measured on one core, Python 3.14:

| Step | Time |
|---|---|
| census | 0.1 s |
| true derivation: 12 routes with all routing maps + 60 five-flavour copies | 5 s |
| 8 charts from the exact forms (fixtures included) | 1.7 s |
| new event, one chart, all subsets and fragments | 0.28 s |
| scale transformation, one chart | 0.28 s |
| comparison with the 64 old blocks | ≈ 12 s |
| anchors | 0.3 s |
| self-test (6144 IBP identities ≈ 8 s) | 11 s |
| full cold replay | ≈ 17 s |

- **Unmeasured.** The cost of the native inventory generation, which is a pinned input.
- **Manifest.** `manifest.json` pins every file except itself and is never written by `verify.py`. Reports with timings are written only outside this directory.

## Provenance of the private review inputs

The producer's private package pinned 21 output files. Its manifest still matches 20 of them. The one that differs is `verify-report.json`, which that package's `verify.py` rewrote, timings included, after the manifest was made. The physics pins and the 768 old fields are unaffected, and both originals are left untouched.

Here no report is written inside the directory, and timings live only in the out-of-tree report. The released values are bare and do not depend on the producer's or the reviewer's code. The reviewer's exact strings (`fixtures/reviewer-exact.json`) and the old blocks are used as comparisons only.
