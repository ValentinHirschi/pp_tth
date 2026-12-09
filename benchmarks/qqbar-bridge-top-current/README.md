# Light-quark bridge bubble × one-loop open top current in $q\bar q\to t\bar tH$

In $q\bar q\to t\bar tH$ a closed massless quark bubble can sit on the time-like s-channel gluon that joins the incoming quark line to a one-loop QCD-corrected open top line with the Higgs on it. This package releases the bare finite interference of all **11** such directed two-loop graphs, per light species, at the archived 500 GeV event and the authors’ 1 TeV event. With μ = mₜ in the raw measure they contribute **+2.0401887428e−6 GeV⁻²** at 500 GeV and **−1.8843214371e−9 GeV⁻²** at 1 TeV to $2\operatorname{Re}\sum_{h,c}B^*M_2$. The 1 TeV value is the remnant of a 201-fold cancellation between graphs. These graphs are not a complete $n_l$ coefficient. The separately released incoming-vertex and gauge-loop partners, the coupled graphs, counterterms and IR subtraction are separate contributions. [Signed per-order results](results.json) · [Verifier](release.py)

## Observable and conventions

The observable is $2\sum_{h,c}B^*M_2$ for **one** closed massless flavour, summed over all 16 external helicities and explicit SU(3) colours without initial averages. Both $2\operatorname{Re}$ and $2\operatorname{Im}$ are given, in GeV⁻². We use the ’t Hooft–Veltman scheme in Feynman gauge, $g_s=|g_{Htt}|=1$, $iM=\sum$ diagrams, and a $+i0$ prescription. Each loop carries $(i/16\pi^2)\mu^{2\epsilon}d^Dk/(i\pi^{D/2})$ (“raw”). The “exp” measure multiplies the bare two-loop series by $e^{2\gamma_E\epsilon}$. Both scales μ = mₜ and μ² = 1 GeV² are released; they are related exactly by $(\mu'^2/\mu^2)^{2\epsilon}$, which the verifier checks to 1e−14 absolute. The archived event has (mₜ, m_H) = (173.3, 125) GeV and the Born $\sum|B|^2$ = 1.5537364205145282e−3 GeV⁻². The authors’ 1 TeV event has binary64 masses ≈ (175, 125) GeV and Born 8.55473995338834e−5 GeV⁻². μ = mₜ is 30032.89 and 30625.00000000006 GeV², respectively.

**Per species.** Each of d, u, s, c and b supplies its own 11 directed graphs (55 IDs in all). Every species carries the bare value tabulated below for one closed flavour. The five-flavour inventory was evaluated directly: every flavour copy equals its one-flavour graph to at most 2.1e−22 GeV⁻², and the five-species sum equals five times the single-species value to at most 4.3e−19 GeV⁻².

## Results

ε⁻⁴ and ε⁻³ vanish (below 2e−21 GeV⁻²). The ε⁻² coefficient is not real. Its 2Im is −3.0860716671e−7 GeV⁻² at 500 GeV and −5.2103636666e−9 GeV⁻² at 1 TeV, the same at both scales and in both measures (`results.json`). This is the Coulomb phase of the octet $t\bar t$ pair: the [23-graph union](../qqbar-bridge23) checks that it equals $\pi/v_{t\bar t}$ times the ε⁻³ 2Re of the 12 partner graphs to 1.3e−12 in all 8 blocks. *(Corrected 2026-12-09. This sentence first said the ε⁻² coefficient is real. No number on this page changed.)* Errors are the modelled absolute errors on each finite component described under [Uncertainty](#uncertainty-empirical-evidence). All orders from ε⁻⁴ to ε⁰ for both measures and both scales are in [`results.json`](results.json) (`events.<event>.<scale>.schemes.<measure>.unit_nl_2B_M2`, pairs `[2Re, 2Im]`).

| Event, scale, measure | ε⁻² 2Re | ε⁻¹ 2Re | ε⁻¹ 2Im | ε⁰ 2Re ± error | ε⁰ 2Im ± error |
|---|---:|---:|---:|---:|---:|
| 500 GeV, μ = mₜ, raw | −1.0591632497e−6 | +2.1068731313e−6 | −3.2648844274e−6 | +2.0401887428e−6 ± 1.15e−12 | +4.2188718619e−6 ± 3.80e−12 |
| 500 GeV, μ = mₜ, exp | −1.0591632497e−6 | +8.8414189253e−7 | −3.6211502092e−6 | +3.7666494686e−6 ± 1.29e−12 | +2.4414480057e−7 ± 4.06e−12 |
| 500 GeV, μ² = 1 GeV², raw | −1.0591632497e−6 | +2.3946921853e−5 | +3.0986252192e−6 | −2.6657569838e−4 ± 4.11e−12 | +5.9330123442e−6 ± 8.43e−12 |
| 500 GeV, μ² = 1 GeV², exp | −1.0591632497e−6 | +2.2724190614e−5 | +2.7423594373e−6 | −2.3963640116e−4 ± 4.26e−12 | +9.3045201864e−6 ± 8.69e−12 |
| 1 TeV, μ = mₜ, raw | −4.1572479546e−8 | +8.0416691147e−8 | −1.1536963254e−7 | −1.8843214371e−9 ± 2.59e−12 | +1.5817875035e−7 ± 3.84e−12 |
| 1 TeV, μ = mₜ, exp | −4.1572479546e−8 | +3.2424118302e−8 | −1.2138463959e−7 | +6.3249161417e−8 ± 2.44e−12 | +2.1520475749e−8 ± 4.66e−12 |
| 1 TeV, μ² = 1 GeV², raw | −4.1572479546e−8 | +9.3926852819e−7 | −7.7279797991e−9 | −1.0534796159e−5 ± 5.13e−12 | +1.4297243936e−6 ± 1.86e−11 |
| 1 TeV, μ² = 1 GeV², exp | −4.1572479546e−8 | +8.9127595534e−7 | −1.3742986856e−8 | −9.4781772075e−6 ± 4.99e−12 | +1.4173310153e−6 ± 1.94e−11 |

## Graph-by-graph values and cancellation

Each directed graph equals the analytic one-flavour vacuum polarisation $\Pi(s)$ times its colour-dressed one-loop top current. The native route evaluates the complete directed graph; the oracle route multiplies an independent analytic $\Pi(s)$ by the summed top tensors. These agree graph by graph to ≤ 3e−11 relative (largest absolute residual 2.8e−20 GeV⁻²). The colour factor is $T_F\kappa\,(T^a\otimes T^a)$ with κ = C_F (4 graphs), C_F − C_A/2 (4) or ±i C_A/2 (3 non-Abelian).

**500 GeV, μ = mₜ, raw ε⁰**

| Graph | Top word | κ | 2Re | 2Im | Independent transverse ε¹ |
|---|---|---|---:|---:|---|
| D042 | `tn~H~ntb` | -1.5i | −4.1122938279e−6 | −1.5205147964e−6 | producer 4.70e−8; review 2.08e−8 |
| D045 | `tH-n~ntb` | +1.5i | +1.1475027103e−6 | −3.5446250207e−7 | producer 1.62e−10; review 1.02e−12 |
| D048 | `tn~n-Htb` | -1.5i | +1.1254419425e−6 | −2.1570110680e−7 | producer 2.04e−10; review 1.12e−12 |
| D125 | `ta~G~H~atb` | -0.1667 | +9.3901008511e−7 | +2.4065823393e−6 | published 1.52e−8 |
| D126 | `ta~H~G~atb` | -0.1667 | +1.2101988749e−6 | +2.5567887200e−6 | published 3.48e−8 |
| D127 | `ta~H~a-Gtb` | +1.333 | −4.2778495805e−7 | +9.1452680187e−7 | review 4.79e−13; published 1.85e−13 |
| D129 | `tG-a~H~atb` | +1.333 | −2.8138130586e−7 | +8.1856245084e−7 | review 4.80e−13; published 1.80e−13 |
| D143 | `tH-a~G~atb` | -0.1667 | −2.7552672668e−7 | −3.6040389401e−7 | review 3.48e−13; published 6.91e−14 |
| D148 | `tH-a~a-Gtb` | +1.333 | +1.5881304148e−6 | +1.3884338922e−7 | review 6.98e−13; published 7.34e−14 |
| D155 | `ta~G~a-Htb` | -0.1667 | −2.3147499857e−7 | −3.1453179854e−7 | review 3.30e−13; published 7.06e−14 |
| D158 | `tG-a~a-Htb` | +1.333 | +1.3583665321e−6 | +1.4918225851e−7 | review 5.71e−13; published 7.04e−14 |
| **Sum** | | | +2.0401887428e−6 | +4.2188718619e−6 | graph-wise factor 6.22 / 2.31 |

**1 TeV, μ = mₜ, raw ε⁰**

| Graph | Top word | κ | 2Re | 2Im | Independent transverse ε¹ |
|---|---|---|---:|---:|---|
| D042 | `tn~H~ntb` | -1.5i | −1.0373575419e−7 | −4.0089269157e−7 | producer 4.69e−7; review 7.50e−7 |
| D045 | `tH-n~ntb` | +1.5i | +6.0471662099e−8 | +1.6030538803e−7 | producer 2.84e−9; review 4.49e−13 |
| D048 | `tn~n-Htb` | -1.5i | +7.6264783544e−8 | +1.5080478171e−7 | producer 5.54e−9; review 9.55e−13 |
| D125 | `ta~G~H~atb` | -0.1667 | −4.4181752621e−8 | +1.7922720401e−8 | **none** (Ward + ε⁻¹/ε⁰ only) |
| D126 | `ta~H~G~atb` | -0.1667 | −4.1116077873e−8 | +1.4992565927e−8 | **none** (Ward + ε⁻¹/ε⁰ only) |
| D127 | `ta~H~a-Gtb` | +1.333 | +2.1787018781e−8 | +1.4897045813e−7 | review 5.69e−13 |
| D129 | `tG-a~H~atb` | +1.333 | +2.1392060240e−8 | +1.5841395135e−7 | review 6.72e−13 |
| D143 | `tH-a~G~atb` | -0.1667 | +1.8903870551e−10 | −2.3644373272e−8 | review 3.92e−13 |
| D148 | `tH-a~a-Gtb` | +1.333 | +1.4450855221e−9 | −2.3706782099e−8 | review 2.78e−12 |
| D155 | `ta~G~a-Htb` | -0.1667 | −1.2966004914e−9 | −3.2676423874e−8 | review 4.83e−13 |
| D158 | `tG-a~a-Htb` | +1.333 | +6.8962148434e−9 | −1.2310844391e−8 | review 3.46e−12 |
| **Sum** | | | −1.8843214371e−9 | +1.5817875035e−7 | graph-wise factor 201.01 / 7.24 |

At 1 TeV and μ = mₜ the graph magnitudes add to **201.01×** the finite 2Re total (7.24× for 2Im). Grouped by Laurent block ($\Pi_{-1}J^{(1)}$ for the Abelian and non-Abelian graphs, $\Pi_0J^{(0)}$, $\Pi_1J^{(-1)}$) the factor is 92.04×. At 500 GeV the graph-wise factors are 6.22× and 2.31× (μ = mₜ); at μ² = 1 GeV² the 500 GeV 2Im cancels 27.39×. All factors, the block values and the largest graph are under `evidence.cancellation`. Because the bubble has a pole, $\Pi_{-1}=-1/(24\pi^2)$ multiplies $J^{(1)}$, so every finite coefficient depends on the **positive-order** one-loop current.

## Which graphs enter

The selector reads the 87 labelled one-flavour and 435 five-flavour native $q\bar q$ two-loop routes. The one-flavour partition is disjoint:

| Class | One flavour | Five flavours |
|---|---:|---:|
| Coupled (non-factorised) | 56 | 280 |
| **Bridge bubble × open top current (this release)** | **11** | **55** |
| Bridge bubble × incoming-quark vertex | 4 | 20 |
| Bridge bubble × pure-gluon s-channel loop | 4 | 20 |
| Ghost trace or additional closed top | 12 | 60 |

The incoming-vertex and gauge-loop partners are released separately in [`qqbar-bridge-partners`](../qqbar-bridge-partners); none of its 12 one-flavour or 60 five-flavour partner IDs is among the graphs here. All 11 graphs carry `InternalFermionLoopSign(-1)*ExternalFermionOrderingSign(-1)/AutG(1)`; the ordering sign is common with the Born. Removing each two-vertex bubble and restoring a single s-channel gluon yields a unique distinct one-loop partner among the 39 generated quark graphs, with all external labels, fermion flow and vertex types preserved ([map](fixtures/graph-map.json)). The 55 directed IDs share no ID with the published eight C_F top-line graphs (all coupled), D098/D106, the pentagon/bubble/numerator fixtures, the gluon self-energy fixture or any other result: a scan of all 954 JSON/CSV/Markdown/text files of the public tree at `f2ffd52` finds the IDs only in the partner package’s copies of the full route inventories and in its census, where they are classified as this bridge-bubble class. [Selector](census.py) · [Prior-corpus scan](scan_previous.py)

## Independent checks and positive-order coverage

Through ε⁰ of the one-loop current, every graph is checked externally at both events. COLLIER 1.2.9 reduces each of the 11 words separately (largest doubled per-graph difference 2.7e−17 at ε⁻¹; 5.3e−12 and 1.7e−11 GeV⁻² at ε⁰ at 500 GeV and 1 TeV). A freshly generated MadLoop 3.7.0 sum over the same 11 loop diagrams reproduces the 16-helicity sum, with doubled finite differences of (9.1e−12, −3.4e−13) at 500 GeV and (1.04e−11, 1.81e−11) GeV⁻² at 1 TeV; these are the native soft-box quadrature error. Replacing the quark current by $q^\mu$ gives at most 2.1e−17 of the physical value.

The positive order $J^{(1)}$ is not constrained by COLLIER, MadLoop or the published tables. It is compared per graph with independent calculations that share only the event and Born states with the native route:

| Source | Method | 500 GeV | 1 TeV |
|---|---|---|---|
| Published eight-graph C_F release | radial and projective Feynman-parameter circles, rescaled to κ | 8 Abelian graphs | — (released at 500 and 750 GeV only) |
| Review: exact Passarino–Veltman | D-dimensional PV with closed-form A₀/B₀ and a 35-digit one-dimensional Cheng–Wu C₀ | 6 non-box Abelian + D045, D048 | same 8 |
| Review: analytic ∂/∂ε | closed-form D-dimensional numerator, causal deformation on a blown-up 12-cube | D042 | D042 |
| Producer: non-Abelian ε circle | integer-D Clifford numerators fitted in D, sector-decomposed deformed ε circle (triangles N240, box N140; alternates N200 λ0.4 and N100) | D042, D045, D048 | D042, D045, D048 |

A comparison counts as transverse ε¹ coverage when $|J^{(1)}_\text{native}-J^{(1)}_\text{indep}|/|J^{(1)}_\text{native}|\le 2\times10^{-6}$. The verifier rebuilds this ledger and requires:

- **500 GeV: 11/11 graphs** have an independent transverse ε¹. The two soft boxes D125 and D126 agree with the radial/projective data to 1.5e−8 and 3.5e−8; the box D042 agrees to 2.1e−8 (∂/∂ε) and 4.7e−8 (ε circle); all others to ≤ 2.1e−10.
- **Authors’ 1 TeV: 9/11 graphs.** D042 agrees to 4.7e−7 (ε circle) and 7.5e−7 (∂/∂ε); the other eight to ≤ 5.6e−9 in every comparison. **D125 and D126 at 1 TeV have no independent transverse ε¹.** Their ε⁻¹ and ε⁰ are verified by COLLIER per graph and by the MadLoop sum. Their ε¹ is constrained only by the longitudinal C_A Ward identity $q_\mu J^\mu_{C_A}=0$ of the combination (D042, D045, D048) − ½(Vg_A, Vg_B, D125, D126), which holds to 6.7e−6 relative at ε¹ (1.2e−7 at 500 GeV), and by the native grid, contour and box-range variations. Together they contribute +3.26e−9 + 9.83e−9 i to the 1 TeV finite value through $\Pi_{-1}J^{(1)}$.

Propagated into the finite 2⟨B|M₂⟩, the sum of passing ε¹ differences is (3.2e−13, 9.8e−14) at 500 GeV and (5.8e−14, 1.0e−13) at 1 TeV, below the modelled errors. All comparisons, settings and differences are under `evidence.independent_eps1`. [Independent ε¹ data](fixtures/independent-eps1.json.gz) · [External controls](fixtures/external-controls.json.gz)

> **Later check (2026-12-09).** The separate package [`qqbar-bridge-soft-box-check`](../qqbar-bridge-soft-box-check) adds independent transverse ε¹ values for D125 and D126 at 1 TeV, so all 11 graphs now have one there. The native ε¹ of the two boxes differs from them by 1.2e−4 and 2.7e−5 relative, which is above the 2e−6 per-graph rule. Propagated into the finite total, the difference is at most 0.19 of the modelled errors at both scales and in both measures. The tables, central values and errors on this page are unchanged, and `release.py` does not read that package.

A third positive-order route — native graph-wise IBP reduction contracted with the authors’ published AMFlow master values — was built for this release but could not be run: the single restricted Symbolica thread was held by running native campaigns. It is not part of this release, and no claim rests on it.

## Uncertainty: empirical evidence

For each event, scale and measure the verifier forms signed differences of the full 11-graph series: central `N44` minus `N34` (box grid) and `N34,λ4` minus `N34` (contour). Their magnitudes are added per component. Four further terms are reported separately and the modelled error is the largest:

- the same signed variation at μ = mₜ, transported to μ² = 1 GeV² with the triangle inequality, $\sum_i|\delta_i|\,|2\ln(\mu'^2/\mu^2)|^{p-i}/(p-i)!$;
- the `N52,λ6` displacement and a `box_u_max = 3.6` box-range displacement, now at **both** events;
- the COLLIER per-graph residuals at ε⁻¹ and ε⁰, propagated through $\Pi$ to both scales and measures (their ε⁰ entry omits $\Pi_{-1}\Delta J^{(1)}$, which COLLIER does not constrain);
- the summed propagated independent-ε¹ differences above.

| Event, scale (raw ε⁰) | signed grid+contour | triangle from μ = mₜ | N52 λ6 | box range 3.6 | COLLIER | indep. ε¹ | model | flag |
|---|---|---|---|---|---|---|---|---|
| 500 GeV, μ = mₜ | 1.15e−12 / 3.80e−12 | 1.15e−12 / 3.80e−12 | 2.66e−13 / 3.47e−13 | 1.01e−13 / 9.16e−13 | 3.48e−14 / 1.22e−13 | 3.21e−13 / 9.85e−14 | 1.15e−12 / 3.80e−12 | — |
| 500 GeV, μ² = 1 GeV² | 2.28e−12 / 8.25e−13 | 4.11e−12 / 8.43e−12 | 9.81e−14 / 1.54e−13 | 3.25e−13 / 1.89e−13 | 8.23e−13 / 1.51e−13 | 3.21e−13 / 9.85e−14 | 4.11e−12 / 8.43e−12 | 2Im 10.2× |
| 1 TeV, μ = mₜ | 2.59e−12 / 3.84e−12 | 2.59e−12 / 3.84e−12 | 4.33e−13 / 2.71e−13 | 8.25e−14 / 4.93e−13 | 3.45e−13 / 4.53e−14 | 5.83e−14 / 1.01e−13 | 2.59e−12 / 3.84e−12 | — |
| 1 TeV, μ² = 1 GeV² | 5.13e−12 / 1.09e−11 | 5.13e−12 / 1.86e−11 | 8.27e−13 / 4.33e−13 | 1.01e−12 / 4.13e−13 | 1.25e−12 / 1.62e−12 | 5.83e−14 / 1.01e−13 | 5.13e−12 / 1.86e−11 | — |

**Correlated scale cancellation.** At 500 GeV, μ² = 1 GeV², the directly evaluated signed variation of 2Im ε⁰ is 8.25e−13: the ε⁻¹ variation multiplied by $2\ln(1/m_t^2)\approx-20.6$ cancels the ε⁰ variation. This is 4.6× below the μ = mₜ value and 10.2× below the triangle bound 8.43e−12, which now sets the error. The verifier flags every component whose triangle bound exceeds the signed variation by more than 2×. The variation comes from the two soft boxes D125 and D126: the other nine graphs change by at most 2.9e−17 GeV⁻² in any comparison.

These are empirical estimates. They cover every measured difference at the two events — refinements, external one-loop residuals and independent ε¹ values — but they are not rigorous bounds on unmeasured effects. The two 1 TeV soft-box ε¹ values in particular rest on internal variations and the longitudinal identity alone.

## Timing: measured stages, not end to end

All runs were single-threaded (`OPENBLAS_NUM_THREADS=1`) on a shared 384-core node with load averages of 150–460. Wall times include contention, and system time dominated the cold kernel runs.

| Stage | Wall (s) | CPU (s) |
|---|---:|---:|
| Census, one and five flavours | < 1 | |
| Sew both scales from stored kernels, 500 GeV (producer / review) | 10.1 / 12.2 | 9.9 / 11.7 |
| Sew both scales from stored kernels, 1 TeV (review) | 15.8 | 12.8 |
| Cold N44 kernels and sewing, 500 GeV / 1 TeV | 482.1 / 476.4 | 422.9 / 440.0 |
| Variations, 500 GeV: N34, N34 λ4, N52 λ6, box range 3.6 | 289.1, 275.4, 521.2, 484.2 | 261.1, 249.7, 485.5, 441.6 |
| Variations, 1 TeV: N34, N34 λ4, N52 λ6 | 252.4, 235.1, 523.2 | 227.2, 206.2, 478.1 |
| Box range 3.6 at 1 TeV (new in this release) | 248.7 | 245.5 |
| MadLoop 3.7.0 generation, build and evaluation, both events | 12.9 | |
| COLLIER 1.2.9, both events | 1.4 | 1.4 |
| Corruption and longitudinal controls, 500 GeV / 1 TeV | 22.9 / 23.1 | 22.6 / 22.8 |
| Non-Abelian ε circle, triangles (4 runs) | 18.8–21.1 each | |
| Non-Abelian ε circle, box N100 / N140 (per event) | 547–563 / 3482–3503 | |
| Review PV/Cheng–Wu per diagram; ∂/∂ε 12-cube D042 | 0.5–0.8; 36.2 / 45.3 | |

No single fresh end-to-end replay — census, cold kernels at both events, all refinements, external controls and assembly — has been timed. The campaign ran the nine fresh-kernel jobs in parallel, finishing 523 s after launch. Run serially, the measured cold-kernel, variation, external and ε-circle stages sum to about 12,020 s (3.3 h), excluding the Rust and Fortran builds. Rebuilding and verifying the released table from fixtures takes 0.1 s.

## Reproduce

From the repository root, with Python’s standard library only:

```sh
p=benchmarks/qqbar-bridge-top-current
python -B -I "$p/release.py"                 # rebuild results.json bit for bit, check pinned inputs
python -B -I "$p/release.py" --mutations     # negative controls
python -B -I "$p/release.py" --graph D126    # one graph: IDs per species, series, ε¹ comparisons
```

The negative controls swap the D125/D126 top tensors at 1 TeV (sum preserving), flip a loop sign, conjugate the bubble branch, conjugate a non-Abelian colour factor, drop the new 1 TeV box-range run or the grid variation, duplicate a directed ID, perturb the only independent ε¹ of D127 at 1 TeV and perturb a COLLIER coefficient. Each is either rejected or changes the rebuilt table.

Kernel regeneration needs NumPy, SymPy and mpmath and reuses the factorised top-current machinery. Output paths must be new.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -B "$p/regenerate.py" /tmp/qqbar-bridge-warm --event both --flavours both      # stored kernels, ~10–16 s per event
python -B "$p/regenerate.py" /tmp/qqbar-bridge-fresh --event authors --fresh          # cold N44 kernels, ~480 s
python -B "$p/bridge.py" --point "$p/fixtures/authors-point.json" --mu2 30625.000000000058 --mu2 1 \
  --fresh 44,prod --box-u-max 3.6 --routes "$p/fixtures/qqbar-native-one.json.gz" \
  --census /tmp/qqbar-bridge-warm/census.json --select selected_one --out /tmp/qqbar-bridge-range36.json.gz
```

The external generators in [`external/`](external) rebuild the MadLoop, COLLIER, radial/projective and non-Abelian ε-circle controls; they need MadGraph5_aMC@NLO 3.7.0, COLLIER 1.2.9 and the published eight-graph release data. [Wrapper instructions](../gg-factorized-top-current/INDEPENDENT_CHECKS.md)
