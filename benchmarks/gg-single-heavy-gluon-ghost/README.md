# Bare single-heavy gluon and ghost loops in gluon fusion

> **Correction (10 December 2026).** The 61-route union below includes the 33 diagrams of [the single-heavy open-current release](../gg-single-heavy-open-current/README.md). That release was regenerated after a branch-cut defect was found in its numerical massive bubble ([old and new values](../gg-single-heavy-open-current/CORRECTIONS.md)). The 61 rows and their errors were rebuilt from the corrected 33 with this package's own code. The 28 gluon/ghost values, fixtures and errors are unchanged. Every 61 central value moved by less than its previously published modelled error. 90 of the 120 central values change. The largest shift is 0.848 of the published error (raw 2Im ε⁻¹ at 1 TeV), and the largest at finite order is 0.607 (raw 2Im ε⁰ at 500 GeV, μ² = 1 GeV²). The verifier of this package (`verify.py`) did not change. The 500 GeV finite raw 2Re moved from +1.886954844e−6 to +1.886954847e−6 GeV⁻². At μ² = 1 GeV² the finite raw 2Re error falls from 3.801e−13 to 2.899e−14 GeV⁻², because the defect had inflated the 33's grid variations.

A massive closed top bubble or triangle on the incoming gluons of $gg\to t\bar tH$ can also be joined to a massless gluon or Faddeev–Popov ghost loop. These 28 two-loop diagrams contribute **+2.186901952e−6 GeV⁻²** to the bare finite Born interference at the archived 500 GeV event and **+6.461475482e−7 GeV⁻²** at the authors’ 1 TeV event, for the opposite-beam polarisation reference. Added to the 33 open-top-current diagrams of [the single-heavy open-current release](../gg-single-heavy-open-current/README.md), they complete the 61 factorised single-heavy routes with the Higgs on the open line: **+1.886954847e−6** and **+6.265595543e−7 GeV⁻²**. Neither set is a physical amplitude. The 28 and the 61 depend on the polarisation reference, and 958 single-heavy routes remain. [Per-order results](results.json)

## Observable and events

The observable is $2\operatorname{Re}\sum_{h,c} B^*M$, and its doubled imaginary part, for one closed top flavour and no light trace. The 16 four-dimensional external helicities and the explicit SU(3) colours are summed without initial averages. Conventions follow the 33 release. They are the ’t Hooft–Veltman scheme with internal $D=4-2\epsilon$, Feynman gauge with ghosts, $g_s=|g_{Htt}|=1$ and $iM=\sum$ diagrams. Each loop carries $(i/16\pi^2)\mu^{2\epsilon}d^Dk/(i\pi^{D/2})$ with $+i0$ propagators. The exponential convention multiplies the bare two-loop series by $e^{2\gamma_E\epsilon}$. Gluon polarisations are $(-\lambda e_1-ie_2)/\sqrt2$ with the opposite beam as reference. The results contain no counterterm, no IR subtraction and no one-loop square.

The masses are exact rationals. The archived 500 GeV and new 750 GeV events use $(m_t,m_H)=(1733/10,125)$ GeV. The rational 640 GeV chart (`le4`) uses $(172,126)$ GeV and the rational 700 GeV chart (`q5zr`) uses $(170,125)$ GeV. The 1 TeV event uses the authors’ stored binary64 values, which are within $2\times10^{-13}$ of $(175,125)$ GeV and $s=10^6$ GeV². The verifier checks the mass shells, $s$, momentum conservation and, at 640 and 700 GeV, the four rational invariants $2p_i\cdot p_j$. The production evaluation uses the frozen binary64 four-vectors at every event. [Events](fixtures/points.json)

## Graphs

The [selector](census.py) reads all 5,678 directed two-loop routes. It finds 1,019 routes with one closed top and no closed light flavour, comprising 969 without a ghost trace and 50 with one. A native momentum-support test and a unimodular two-direction test agree on every route. The 1,019 split into 778 coupled-loop routes, 180 factorised routes with the Higgs on the closed top, the 33 open-top-current routes and these **28**: 16 with a gluon loop (12 closed-top bubbles, 4 triangles) and 12 with a ghost loop (8 bubbles, 4 triangles). The 28 IDs equal the four gauge-loop classes that the pinned 33 release lists outside its selection. They are disjoint from its 33 members, so the union has exactly 61 IDs. They are also disjoint from the 44 double-heavy IDs, the 28 matched light siblings and the 70-ID light short union. Fixing the external legs and the directed fermion and ghost flow matches every heavy graph to exactly one massless sibling. [Stable IDs and partners](results.json)

Six of the 28 vanish at the reference used here, but for different reasons:

- **Four scaleless zeros** (D1770, D1783, D1843, D1856) put a four-gluon bubble on an on-shell external gluon. They are exactly zero at every event, reference and gauge, and the full inventory already lists them as proven scaleless.
- **Two reference-dependent zeros** (D1815, D1826) are scale-present s-channel four-gluon bubbles proportional to $\varepsilon_1\,q\!\cdot\!\varepsilon_2-\varepsilon_2\,q\!\cdot\!\varepsilon_1$. They vanish analytically for the opposite-beam reference, numerically to below $10^{-41}$ GeV⁻² at 34 digits. With the top-momentum reference they give finite raw 2Re of +2.547e−9 and +2.607e−9 GeV⁻² at 500 GeV and +1.026e−7 and +1.320e−7 GeV⁻² at 1 TeV.

All 28 stay in every sum, and the other 22 are nonzero.

## Results

All entries are in GeV⁻² for the 28-graph sum with the opposite-beam reference. The last column is the modelled absolute error of the two raw finite components (see below). Each event, the 16 pure-gluon and 12 ghost subsets, all 28 individual graphs and the four columns raw/exp × 2Re/2Im are stored from ε⁻⁴ through ε² in [results.json](results.json). The ε⁻⁴ coefficient vanishes in every case. The verifier prints the 16 undoubled complex helicity series of any graph with `--graph`.

| √s (GeV), scale | Raw 2Re ε⁻³ | Raw 2Re ε⁻² | Raw 2Re ε⁻¹ | Raw 2Re ε⁰ | Exp 2Re ε⁰ | Raw 2Im ε⁰ | Modelled finite errors, 2Re / 2Im |
|---|---:|---:|---:|---:|---:|---:|---:|
| 500, μ=mₜ | +7.415406219e-08 | -1.546276867e-07 | -1.079228347e-06 | +2.186901952e-06 | +8.569845084e-07 | -1.252125483e-06 | 3.1e-20 / 1.7e-20 |
| 500, μ²=1 GeV² | +7.415406219e-08 | -1.683691626e-06 | +1.787393273e-05 | -1.167889599e-04 | -9.725765513e-05 | +1.106065408e-04 | 7.5e-19 / 6.4e-19 |
| 640, μ=mₜ | +3.313702730e-08 | -1.172649524e-07 | -4.021261126e-07 | +1.691285963e-06 | +1.157415813e-06 | +8.182584830e-08 | 1.5e-20 / 1.4e-20 |
| 700, μ=mₜ | +2.159211407e-08 | -8.755152046e-08 | -2.286202012e-07 | +1.245218271e-06 | +9.284881448e-07 | +2.775491442e-07 | 1.1e-20 / 1.1e-20 |
| 750, μ=mₜ | +1.450789348e-08 | -6.237200684e-08 | -1.412475865e-07 | +8.782992799e-07 | +6.773968133e-07 | +2.674968576e-07 | 7.1e-21 / 7.8e-21 |
| 1,000, μ=mₜ | +9.000266318e-09 | -5.027641462e-08 | -3.622401703e-08 | +6.461475482e-07 | +5.731352796e-07 | +4.952412389e-07 | 3.9e-21 / 6.3e-21 |

At 500 GeV and μ=mₜ the 16 gluon-loop graphs give +2.134549158e−6 and the 12 ghost-loop graphs +5.235279398e−8 GeV⁻² at finite raw 2Re. The ε⁻³ pole comes from the gluon loops alone and equals that of the massless siblings. It is the mass-independent closed-loop UV pole times the infrared double pole of the Yang–Mills vertex. The top mass first enters at ε⁻² in the gluon subset and at ε⁻¹ in the ghost subset.

### The 61-route union

The 61 rows add this table to the pinned 33 at the five events both releases share. The 33 has no 750 GeV row and the 28 has no 680 GeV row. Both sets use the same Born sums (agreeing to $10^{-15}$), scales, normalisations and reference. Only helicity-summed 61 values are given, because the two releases label their helicity states in their own native spin conventions.

| √s (GeV), scale | 61 raw 2Re ε⁻¹ | 61 raw 2Re ε⁰ | 61 exp 2Re ε⁰ | 61 raw 2Im ε⁰ | Modelled finite errors, 2Re / 2Im | Raw 2Re ε¹ ± error |
|---|---:|---:|---:|---:|---:|---:|
| 500, μ=mₜ | -1.053342015e-06 | +1.886954847e-06 | +5.869213962e-07 | -1.229119924e-06 | 2.898e-14 / 4.316e-14 | +3.142218328e-07 ± 5.7e-13 |
| 500, μ²=1 GeV² | +1.789981907e-05 | -1.176226857e-04 | -9.806149692e-05 | +1.064591942e-04 | 2.899e-14 / 4.317e-14 | +5.219998685e-04 ± 1.2e-12 |
| 640, μ=mₜ | -4.279348408e-07 | +1.584058024e-06 | +1.020393469e-06 | +3.564593590e-08 | 1.396e-13 / 3.409e-13 | -1.685889830e-06 ± 2.3e-12 |
| 700, μ=mₜ | -2.526944654e-07 | +1.178802766e-06 | +8.342805551e-07 | +2.332972696e-07 | 3.984e-13 / 1.184e-13 | -1.677883655e-06 ± 3.6e-12 |
| 1,000, μ=mₜ | -5.126335758e-08 | +6.265595543e-07 | +5.361853999e-07 | +4.678682590e-07 | 3.625e-13 / 2.032e-13 | -1.600514958e-06 ± 1.6e-12 |

The 61 errors are those of the 33, which exceed the 28 errors by six or more orders of magnitude. The verifier reruns the pinned 33 verifier and takes its per-source terms for each of the four columns. These are its native grid differences transported as signed complex series, their triangle-inequality transport bound, the heavy-bubble and remaining closed-vertex replacement shifts and the resulting modelled error. At μ²=1 GeV² the signed grid term for finite raw 2Re is 2.899e−14 and the modelled error 2.899e−14 GeV⁻². Before the 10 December correction of the 33 these were 2.358e−13 and 3.801e−13. An earlier unsigned transport gave 1.6e−13 for this entry. That value is retracted, and the verifier rejects it. For finite raw 2Im the same event combines 4.32e−14 (grid), 4.32e−14 (transport bound) and 8.1e−18 (bubble replacement) into 4.317e−14. Before the correction these were 2.62e−14, 1.02e−13, 1.57e−13 and 2.590e−13. All 61 entries are published from ε⁻⁴ through ε¹ only. The 33’s ε¹ rests on its native $J^{(1)}$, which no independent open current reaches. Its ε¹ errors are empirical.

### Polarisation reference

Moving both gluon references from the opposite beam to the top momentum leaves the 33 unchanged within $10^{-15}$ GeV⁻². It changes the 28, and therefore the 61, by large signed amounts:

| √s (GeV), scale | Δ raw 2Re ε⁰ of 28 and 61 | Relative to 61 | Δ raw 2Im ε⁰ of 28 |
|---|---:|---:|---:|
| 500, μ=mₜ | −5.3587e−08 | −2.84% | +2.3976e−08 |
| 500, μ²=1 GeV² | +2.4704e−06 | −2.10% | −2.3765e−06 |
| 640, μ=mₜ | −6.6478e−07 | −41.97% | −1.0869e−07 |
| 700, μ=mₜ | −5.6963e−07 | −48.32% | −1.9551e−07 |
| 1,000, μ=mₜ | −7.8486e−07 | −125.27% | −7.3972e−07 |

At 1 TeV the 61 finite raw 2Re changes sign, from +6.266e−7 to −1.583e−7 GeV⁻². The shift at 750 GeV is −1.3510e−7 for the 28 alone. Its one-loop building blocks are BRST complete, with a transverse Yang–Mills self-energy and the δ₁ vertex relation, but the coupled graphs that would restore reference independence are missing. Only Feynman gauge is implemented, so no ξ variation was run. Values with the top reference, per group and order, are in the `polarisation_reference` blocks of [results.json](results.json).

## Method

The symbolic stage is exact in $D$, $s$ and $M=m_t^2$ and independent of the event. The [graph builder](graphs_h.py) inserts $(\not p+m)$ on every closed-top propagator. It integrates the all-massive closed loop over Feynman parameters with $\Delta=M-x_ax_bs$ and the massless loop as an exact multiple of the bubble $I_2(s)$. It also checks every symmetry factor and loop sign against the route weight and the SU(3) colour coordinates against an [independent decomposition](colour.py). Each graph becomes a sum of colour × rational function × massive atom × $I_2$. The 13 distinct atoms per event reduce exactly to one variable, $u=x_ax_b=(1-v^2)/4$. They are integrated along $v=t-i\lambda t(1-t)$ on the Feynman sheet with 34-digit tanh–sinh quadrature through ε⁶. The [evaluator](evaluate28.py) contracts the expansion with HV spinors, both Higgs positions on the open top line and the Born colour tensors. Its graphwise result agrees with a shared contraction over all graphs and helicities to below $10^{-26}$ GeV⁻².

## Uncertainty estimates

The rational coefficients are exact, so every numerical error comes from three places: the atom quadrature, the binary64 event and binary64 output. A fourth term is added at μ²=1 GeV². Each source is a signed difference per graph, helicity, order and real or imaginary part. Absolute values are summed over graphs and helicities before any cancellation.

1. **Atom quadrature.** The 34-digit atoms are recomputed with the contour parameter λ=0.7 and with half the tanh–sinh step. The larger real and imaginary changes of each atom at each order multiply the absolute Born-projected weights. The default λ=0.5 loses accuracy as $\beta\to1$, because the contour approaches the threshold. The largest relative atom change is $7\times10^{-24}$ at 500 GeV, $1.5\times10^{-21}$ at 700 GeV and $6.6\times10^{-19}$ at 1 TeV (β=0.937). This matches the independent 50-digit atoms of the review. Propagated, the quadrature term stays below $2.5\times10^{-25}$ GeV⁻² through ε² at every event. The stored binary64 coefficients do not change, and the 20-digit 2Re strings change at most in the twentieth digit at 1 TeV.
2. **Binary64 event.** At 640 and 700 GeV the whole event is re-evaluated on the exact rational chart. At the other events the shortest decimal strings of the stored coordinates replace their binary values. The term covers the off-shellness of the binary64 four-vectors, up to $7\times10^{-15}$ relative at 1 TeV. At finite order it reaches $5.0\times10^{-20}$ GeV⁻² in 2Re at μ²=1 GeV² and at most $2.8\times10^{-21}$ in any column elsewhere.
3. **Binary64 output.** Every directed coefficient is rounded once from the 34-digit assembly. The allowance is 16 units in the last place of the summed absolute graph values. It dominates every 28 budget: $2.9\times10^{-20}$ at 500 GeV, μ=mₜ, and $6.6\times10^{-19}$ at μ²=1 GeV² for finite 2Re.
4. **Scale transport (μ²=1 GeV² only).** The direct μ²=1 GeV² evaluation is compared with the μ=mₜ result transported graph by graph and helicity by helicity as a signed complex series with $\exp[2\epsilon\log(\mu'^2/\mu^2)]$. The difference, $3.9\times10^{-20}$ in finite 2Re, is added. Transporting magnitudes instead would overstate the term, and the verifier rejects that model.

The modelled error is the sum of the four terms. It remains below $10^{-19}$ GeV⁻² through ε² at μ=mₜ, and below $3.1\times10^{-17}$ at μ²=1 GeV², where the coefficients reach $4\times10^{-3}$. These are measured responses to the stated perturbations, not rigorous bounds.

**Positive orders.** For these bare 28 graphs the ε¹ and ε² coefficients are complete within the method, because the atoms reach ε⁶ and $I_2$ is exact. They are stored in binary64 only, without 20-digit strings, and carry the same per-source errors. The light-sibling check below ends at ε⁰. The positive orders are covered by the review’s independent 50-digit Passarino–Veltman reconstruction of all 28 graphs through ε², which agrees to $3.9\times10^{-16}$ relative. The 61 stops at ε¹, where the 33 caveat above applies. Positive orders matter only in products with poles of counterterms or other one-heavy pieces that are not yet available.

## Independent checks

- **Light siblings × massive form factors.** The 28 massless sibling diagrams are evaluated from separately generated light kernels. Their massless bubble and vertex are then replaced by the threshold-split Passarino–Veltman heavy bubble and closed-vertex ratios of the 33 release. All 28 × (raw, exp, 16 helicities) × 5 orders (ε⁻⁴…ε⁰), 2,520 complex coefficients per event, agree to $3.0\times10^{-16}$ relative ($3.4\times10^{-21}$ GeV⁻² absolute) at 500 (both scales), 640, 700 and 1,000 GeV. [Reconstruction](light_reconstruction.py)
- **Direct simplex.** The original two- and three-parameter Feynman simplices are integrated in double precision on three Gauss grids without the one-variable reduction. Every group total lies within the grid spread through ε⁰, with differences of at most $5\times10^{-19}$ GeV⁻² ($6\times10^{-21}$ at μ=mₜ). [Simplex](direct.py)
- **Massless limit.** The same 28 heavy routes built with a massless closed loop reproduce the separately generated light-sibling kernels graph by graph, bit for bit in the raw and exp series through ε⁰ at 500 GeV.
- **Exact identities.** Graph totals equal their 16 helicity sums. The exponential series equal the raw series times $e^{2\gamma_E\epsilon}$. Group tables equal sums over stable IDs. Exact UV residues on the 28 routes themselves were regenerated for this release (320 s per ghost sign) and agree with the producer. They show that the Yang–Mills self-energy is transverse and $-15/2$ times the closed-top bubble. The complete Yang–Mills vertex is $-3$ times the $f^{abc}$ part of the closed triangles at both Higgs positions. With the wrong ghost sign, the self-energy keeps a residual $-3s/2$ and the vertex ratio becomes $-21/8$. [UV checks](uv_checks.py) · [Stored residues](fixtures/uv-identities.json)

The verifier also tests convention-sensitive controls at 500 GeV, μ=mₜ, using finite union shifts:

| Control | Δ raw 2Re ε⁰ | Δ raw 2Im ε⁰ |
|---|---:|---:|
| closed mass × 1.01 | −3.115e−08 | −4.324e−09 |
| conjugated $i0$ on the massive loop | −2.451e−06 | +1.367e−06 |
| one triangle orientation reversed | +1.424e−06 | +3.352e−07 |
| first nonzero graph omitted | −1.261e−06 | −3.749e−07 |
| global $i0$ conjugation | 0 | +2.504e−06 |

Global conjugation leaves the helicity-summed 2Re unchanged and is visible in 2Im, which is why 2Im is always reported. The review found that it also exchanges $h\leftrightarrow-h$ in individual helicity 2Re. Replacing the open current by $q=p_1+p_2$ gives zero below $10^{-30}$. This checks the transversality of the closed subloops only. It is equally zero for a wrong ghost sign, mass, $i0$ branch, orientation or reference.

## Reproduce

From the repository root, Python’s standard library reselects the 1,019 routes, checks every stored coefficient and rebuilds all error budgets, the 61 union, the reference shifts and the controls. It also reruns the pinned 33 verifier and checks the hashes of all pinned inputs, including that release, and every release file. Fourteen deliberate errors are rejected. They include a duplicate or invented ID, a sign flip, a conjugated graph, a dropped helicity, a sum-preserving exchange of two graphs and a reference zero labelled scaleless. They also include the retracted 1.6e−13 error, a dropped or unsigned scale transport, a wrong top mass at 700 GeV and an undetected mass control.

```sh
p=benchmarks/gg-single-heavy-gluon-ghost
python -B -I "$p/verify.py" --json /tmp/heavy-gluon-ghost-checks.json
python -B -I "$p/verify.py" --graph D1815
```

Regeneration needs mpmath, SymPy and NumPy. The symbolic build is event independent and reproduces [the kernel fixture](fixtures/kernels.json.gz) exactly. Each event command writes the 28 graphs at 16 helicities. `--evidence` adds the direct simplex and the contour and step variations. `--control coordinates` and `--control ref_top` give the binary64-event and reference variants. `--symbolic fixtures/massless-kernels.json.gz` gives the massless-limit control and `fixtures/wrong-ghost-kernels.json.gz` the 12 ghost graphs with the wrong loop sign. [generate.py](generate.py) packs a directory of such runs into the fixtures. Output paths must be new.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -B "$p/build28.py" --out /tmp/heavy28-kernels.json
python -B "$p/evaluate28.py" --point sqrt750 --evidence --out /tmp/heavy28-750.json
python -B -I "$p/verify.py" --regenerated 750 /tmp/heavy28-750.json
python -B "$p/light_reconstruction.py" --event 1000 --out /tmp/heavy28-sibling-1000.json
```

The cold symbolic build of all 28 graphs took 242.4 s wall and 237.8 s CPU on one core. A full event evaluation, with both normalisations, 16 helicities and the shared-contraction check, took 5.1–5.7 s wall per process. That includes interpreter start and about 2.2–2.6 s for the 13 atoms. The evidence runs took 13.0–14.9 s with the direct simplex and the contour and step variations. A fresh event costs the same as a stored one. Light-sibling reconstructions took 3.3–3.5 s. The standard-library verifier takes about 5 s, including the 2 s pinned 33 verifier. These costs describe one-scale factorised one-loop × one-loop skeletons. They say nothing about the 778 coupled or 180 closed-Higgs graphs. [Wall and CPU records](costs.json) · [Pinned inputs](provenance.json)
