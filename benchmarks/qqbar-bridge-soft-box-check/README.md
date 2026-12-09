# Independent ε¹ for the two 1 TeV soft boxes of the q q̄ light-bubble bridge

The [11-graph bridge release](../qqbar-bridge-top-current) (`aca4b4d`) multiplies the analytic one-flavour vacuum polarisation Π(s) by the one-loop open top current J of each graph. Because Π has a pole, Π₋₁J⁽¹⁾ enters every finite coefficient. At the authors’ 1 TeV event, the release had independent transverse ε¹ values for 9 of the 11 graphs. The two soft boxes D125 (`ta~G~H~atb`) and D126 (`ta~H~G~atb`) had none. This package provides them, propagates them into the finite bare two-loop interference at both scales and both measures, and compares them with the release’s published uncertainties.

**This is a check, not a new result.** It adds no two-loop graph and no one-loop square, and it does not change any published central value or uncertainty. [Results](results.json) · [Verifier](verify.py) · [Integrator](soft_box_eps1.py)

## Outcome

- **Coverage.** Every one of the 11 graphs now has an independent transverse ε¹ at 1 TeV. D125 and D126 are covered here; the other nine are covered in the release.
- **Per graph, one loop.** The native ε¹ differs from the independent value by **1.17e−4** (D125) and **2.65e−5** (D126) relative. This fails the 2e−6 per-graph rule that the release uses for the other nine graphs. The difference is the native soft-box quadrature error. The native ε⁰ is off from COLLIER by 8.8e−6 and 2.4e−6 for the same reason, while the independent ε⁻¹ and ε⁰ match COLLIER to 1.2e−15 and 7.4e−15.
- **Finite 11-graph total.** Replacing the native D125 and D126 with the independent values shifts the published total by at most **0.19** of its published modelled error, for every scale, measure and component (table below). The published central values and uncertainty model stand.
- **Correction to an earlier notification.** At μ = mₜ (raw), the summed ε¹ term 2Π₋₁J⁽¹⁾(D125+D126) = +3.2613e−9 + 9.8317e−9 i GeV⁻². That is **1.73×** |2Re| of the 11-graph finite total (−1.8843e−9) and **6.2%** of its 2Im (+1.5818e−7). It is not 1,700×.

## Observable and conventions

The conventions are those of the release, unchanged. The one-loop quantity is the undoubled $\sum_{h,c}B^*M_1$ per top word. It includes the colour factor κ = C_F − C_A/2 = −1/6, uses $g_s=|g_{Htt}|=1$ and the raw measure $(\mu^2)^\epsilon d^Dl/(i\pi^{D/2})/(16\pi^2)$, and is in GeV⁻². The loop-index Dirac algebra is exact in D dimensions. The external s-channel index and the spinors are four-dimensional, which is the HV projection of the native and COLLIER routes. The two-loop quantity is $2\sum_{h,c}B^*M_2$ per unit $n_l$ as [2Re, 2Im] at ε⁰, with $M_2=\Pi(s)M_1$. Π(s) is derived independently: $-\frac{T_F}{2\pi^2}\Gamma(\epsilon)\Gamma(2-\epsilon)^2/\Gamma(4-2\epsilon)\,(\mu^2/(-s-i0))^\epsilon$. The “exp” measure is raw × $e^{2\gamma_E\epsilon}$. Both μ = mₜ (30625.00000000006 GeV²) and μ² = 1 GeV² are given.

## Method and independence

[`soft_box_eps1.py`](soft_box_eps1.py) imports nothing from the native solver, COLLIER wrappers, the release or earlier reviews. It shares only the event momenta and the Born definition with them.

- **Loop integration.** Feynman parameters with analytic D-dimensional loop integration. The ε expansion is exact, with no ε circle.
- **Soft subtraction.** The integrand-level subtraction is Γ(l=0)/(c d₀d₁d₃). Its triangle is integrated analytically in one parameter and on a deformed one-dimensional contour in the other, to 30 digits.
- **Finite remainder.** A three-dimensional integral over two soft-corner sectors. It uses a causal deformation of the reduced polynomial, $\Delta=\text{monomial}\times G$ with Im G ≤ 0 checked at every node and $\ln\Delta=\sum\ln z+\ln G$.

The central run is N = 160 with λ = 4 (8.2 M points per graph). The quadrature estimate is the largest deviation from the central run among N128 λ4, N160 λ5, N128 λ3 and quintic endpoint smoothing.

**Blinding.** The values were frozen at 10:26:18Z on 2026-12-09, before the comparison at 10:26:32Z. The blind-results SHA-256 is `ce440136…`. The verifier rechecks the frozen bundle against the original commit record (18 of 38 entries are bundled; the other 20 are smoke runs and two driver scripts). The investigator had already seen the release’s per-graph finite two-loop values of D125 and D126 and the summed Π₋₁J⁽¹⁾ = +3.26e−9 + 9.83e−9 i, both of which are printed in the release README. The investigator had **not** seen the two individual native one-loop ε¹ values that serve as the reference. None of these values was used to tune an input.

## One-loop results at 1 TeV, μ = mₜ, raw

Each value is the undoubled $\sum B^*M_1$ in GeV⁻² with κ included. The “estimate” column gives the independent quadrature estimate. The ε⁻¹ coefficient is exact.

| Graph | ε | Independent (Re, Im) | Estimate (abs) | Native N44 (Re, Im) | Native − independent, rel |
|---|---|---|---:|---|---:|
| D125 | ε⁻¹ | −1.7000036916e−7, +3.3703526583e−7 | exact | −1.7000036916e−7, +3.3703526583e−7 | 8.4e−13 |
| D125 | ε⁰ | −9.4789605144e−7, −2.0557519340e−7 | 4.7e−21 | −9.4789182403e−7, −2.0556783140e−7 | 8.75e−6 |
| D125 | **ε¹** | **−4.2002674999788e−7, −5.2527349625152e−7** | 7.2e−15 | −4.2000180594e−7, −5.2519879069e−7 | **1.17e−4** |
| D126 | ε⁻¹ | −1.4125979830e−7, +2.8005547227e−7 | exact | −1.4125979830e−7, +2.8005547227e−7 | 1.1e−12 |
| D126 | ε⁰ | −7.7053260443e−7, −2.2804417767e−7 | 2.9e−21 | −7.7053164637e−7, −2.2804250492e−7 | 2.40e−6 |
| D126 | **ε¹** | **+3.377184270592e−8, −6.3914772876839e−7** | 4.0e−15 | +3.3777015992e−8, −6.3913156514e−7 | **2.65e−5** |

The other refinement runs of the release give the following relative ε¹ differences from the independent value.

| Graph | N34 | N34 λ4 | N44 | N44 box range 3.6 | N52 λ6 |
|---|---:|---:|---:|---:|---:|
| D125 | 2.05e−4 | 6.47e−4 | 1.17e−4 | 1.95e−4 | 1.11e−4 |
| D126 | 4.57e−5 | 1.35e−4 | 2.65e−5 | 4.37e−5 | 2.50e−5 |

The differences shrink as the native box grid is refined, which is what quadrature error does.

**Why the native deviation can exceed the independent spread and still be inside the native estimate.** The two spreads measure different methods. The independent integrand is smooth after the analytic soft subtraction, so refining its grid and contour moves ε¹ by only 7e−15 (D125). The native N44 differs from it by 7.9e−11, which is 10⁴ times larger. That gap is the native soft-box error. The native error model never uses the independent spread. It is built from the native route’s own grid and contour variations, which for D125 move ε¹ by 5.1e−10 (|N44 − N34| + |N34 λ4 − N34|). The N44 deviation is 0.15 of that. The two estimates agree once you read each as the error of its own method.

## Two-loop interference and the published uncertainties

**11-graph total.** The table compares N44 with the published modelled errors. “Native − substituted” is the published N44 total minus the same total with the D125 and D126 graphs replaced by their independent values. The modelled errors are the published cells `evidence.error_model.authors.<scale>.<measure>.0.modelled_absolute_error` at `aca4b4d`, and they apply to the total only.

| Scale, measure | Component | Published total | Published error | Native − substituted | Ratio |
|---|---|---:|---:|---:|---:|
| μ = mₜ, raw | 2Re | −1.8843214371e−9 | 2.59e−12 | +9.03e−14 | 0.035 |
| μ = mₜ, raw | 2Im | +1.5817875035e−7 | 3.84e−12 | −7.22e−13 | 0.188 |
| μ = mₜ, exp | 2Re | +6.3249161417e−8 | 2.44e−12 | +3.97e−14 | 0.016 |
| μ = mₜ, exp | 2Im | +2.1520475749e−8 | 4.66e−12 | −8.10e−13 | 0.174 |
| μ² = 1, raw | 2Re | −1.0534796159e−5 | 5.13e−12 | +9.95e−13 | 0.194 |
| μ² = 1, raw | 2Im | +1.4297243936e−6 | 1.86e−11 | +8.54e−13 | 0.046 |
| μ² = 1, exp | 2Re | −9.4781772075e−6 | 4.99e−12 | +9.44e−13 | 0.189 |
| μ² = 1, exp | 2Im | +1.4173310153e−6 | 1.94e−11 | +7.66e−13 | 0.040 |

This closes the open μ² = 1 comparison. The raw published errors are 5.127422150828216e−12 (2Re) and 1.858783734285111e−11 (2Im). Both are set by the triangle-transported variation from μ = mₜ, and the native − substituted shifts are 0.19 and 0.046 of them. The shifts for the other native runs are in `two_loop.eleven_graph_total.<scale>.by_native_run`. They are all below the corresponding published error. The largest is N34 λ4 at 0.98 (μ = mₜ, exp 2Re). That is expected, because the N34 λ4 contour variation is one of the terms that defines the published error.

**Per graph.** The release publishes no per-graph error, so none of the published total-only errors above is attributed to an individual box. The verifier derives a per-graph native variation from the public refinement runs. For each component it takes the largest of three terms, each doubled: |N44 − N34| + |N34 λ4 − N34|, |N52 λ6 − N44|, and |box range 3.6 − N44|. At μ² = 1 it also includes the triangle transport from μ = mₜ.

| Graph | Scale, measure | 2Re N44 − indep. | Derived native per-graph variation | 2Im N44 − indep. | Derived native per-graph variation |
|---|---|---:|---:|---:|---:|
| D125 | μ = mₜ, raw | +7.02e−14 | 2.12e−12 | −5.94e−13 | 3.20e−12 |
| D125 | μ = mₜ, exp | +2.90e−14 | 2.01e−12 | −6.66e−13 | 3.88e−12 |
| D125 | μ² = 1, raw | +8.08e−13 | 4.19e−12 | +6.90e−13 | 1.53e−11 |
| D125 | μ² = 1, exp | +7.66e−13 | 4.08e−12 | +6.19e−13 | 1.60e−11 |
| D126 | μ = mₜ, raw | +2.01e−14 | 4.61e−13 | −1.28e−13 | 6.31e−13 |
| D126 | μ = mₜ, exp | +1.07e−14 | 4.35e−13 | −1.44e−13 | 7.77e−13 |
| D126 | μ² = 1, raw | +1.87e−13 | 9.33e−13 | +1.64e−13 | 3.24e−12 |
| D126 | μ² = 1, exp | +1.78e−13 | 9.07e−13 | +1.47e−13 | 3.39e−12 |

All per-graph ratios are between 0.014 and 0.203. The independent per-graph estimate on these quantities is 6.1e−17 (D125) and 3.4e−17 (D126). The independent per-graph values at both scales and measures are in `two_loop.per_graph`.

## The ε¹ term in the finite value

Π₋₁ = −1/(24π²), so the term that the ε¹ values feed is 2Π₋₁J⁽¹⁾. Summed over D125 and D126 (from `eps1_term`):

| Scale | 2Π₋₁J⁽¹⁾ (2Re, 2Im) | 11-graph total, raw | Re ratio | Im ratio | Total without the term, raw |
|---|---|---|---:|---:|---|
| μ = mₜ | +3.2613e−9, +9.8317e−9 | −1.8843e−9, +1.5818e−7 | 1.73 | 0.062 | −5.1456e−9, +1.4835e−7 |
| μ² = 1 | −6.4055e−9, −3.0596e−7 | −1.0535e−5, +1.4297e−6 | 6.1e−4 | 0.214 | −1.0528e−5, +1.7357e−6 |

The term contributes the same amount to the raw and exp measures, because $e^{2\gamma_E\epsilon}$ does not mix it at ε⁰. The exp ratios at μ = mₜ are 0.052 and 0.457.

**Sign check.** The verifier computes the sum with the term present and with it dropped. Present minus dropped equals +2Π₋₁J⁽¹⁾ exactly: +3.2613e−9 / +9.8317e−9 at μ = mₜ. Throughout this package, “native − substituted” means the published native total minus the total with the independent D125 and D126 values.

## Controls

| Control | Result |
|---|---|
| Wrong Feynman sheet (+i0) | ε⁻¹ is off from COLLIER by 1.79 relative and ε⁰ by 0.42 and 0.57. ε¹ moves by 1.1e−6 and 1.3e−6. |
| Causal sheet of the central run | 8.2 M nodes per graph, 0 nodes with Im G > 0, min \|G\|/s = 0.0116 |
| Soft subtraction | Rebuilding each value from its stored pieces (Γ(0) D-polynomial, triangle C₀, c and finite remainder) gives 4e−15. Without the triangle add-back, ε⁻¹ is 100% off from COLLIER. The eikonal identity holds to 2.5e−18, Γ(0) is D-independent to 3.9e−17, and C₀ matches the analytic result to 4.4e−16. |
| ε¹ term | Present minus dropped is +2Π₋₁J⁽¹⁾. With Π on the wrong sheet, the sum at μ = mₜ becomes +1.62e−8 − 1.87e−8 i instead of −8.53e−8 + 3.29e−8 i. |
| Transverse projection | The Born light-current projector annihilates q^μ exactly (0.0 relative). The release’s longitudinal C_A Ward check therefore cannot see this value. This check is the transverse complement. |
| D-dimensional algebra | The rank identity matches explicit Clifford matrices in D = 4, 6 and 8 to 1.3e−15. |
| Scale | Direct μ² = 1 versus transported: 6.8e−21 absolute. μ² = 30625 exactly versus mₜ²: 8.3e−21. |
| 500 GeV validation | Against the published eight-graph radial and projective ε¹ (μ² = 1, C_F part, rescaled by C_F/κ), N128 λ4 gives D125 2.9e−8 / 1.3e−7 and D126 1.0e−7 / 1.5e−7. No N160 run was made at 500 GeV. |

Running `verify.py --mutations` applies seven corruptions and the verifier rejects each one: swapping D125 and D126, a 1e−3 change to an ε¹, a conjugated ε¹, the wrong-sheet run used as central, a shrunken published error, a 1e−13 drift in the fresh rerun, and a dropped soft-triangle pole.

No plot is included. The comparisons are a handful of numbers per cell, and the tables show them directly.

## Reproducibility and cost

All twelve production runs were re-executed from scratch with this package’s copy of the integrator, which is byte-identical to the blind-committed code. The rerun used Python 3.14.7, NumPy 2.5.2, SymPy 1.14.0 and mpmath 1.4.1, with one BLAS/OpenMP thread per process. Every ε⁻¹, ε⁰ and ε¹ value and every deformation diagnostic is **bit-identical** to the frozen runs. On a different BLAS or libm, the verifier accepts a fresh bundle within 1e−3 of the quoted quadrature estimate.

The runs used one shared 384-core host. Each job was a single-threaded process, the 12 jobs ran concurrently, and the load average was 480–1260. Wall times therefore include contention.

| | Frozen run | Fresh rerun |
|---|---:|---:|
| Central N160 λ4, both graphs: wall / CPU (s) | 215.8 / 102.5 | 196.9 / 117.3 |
| All 12 jobs: elapsed wall / summed CPU (s) | 245 / 716 | 217 / 732 |
| N128 λ4 cold / warm repeat in the same process: wall (s) | 119.8 / 122.5 | 111.0 / 97.2 |

The cost is the three-dimensional quadrature itself, so a warm process saves essentially nothing. `verify.py` runs in under a second with the standard library only.

```sh
p=benchmarks/qqbar-bridge-soft-box-check
python -B -I $p/verify.py                  # rebuild results.json bit for bit; checks pinned inputs, blind record, fresh = frozen
python -B -I $p/verify.py --mutations      # negative controls
# fresh numerical rerun (needs numpy, sympy, mpmath; ~4 min wall, ~12 CPU-min):
$p/run_fresh.sh "$(command -v python)" /tmp/softbox-rerun
python -B -I $p/collect.py /tmp/softbox-rerun /tmp/softbox-rerun.json.gz
python -B -I $p/verify.py --fresh /tmp/softbox-rerun.json.gz
```

## Files

| File | Content |
|---|---|
| `soft_box_eps1.py`, `propagate.py` | Independent integrator and Π propagation, byte-identical to the blind commit |
| `run_fresh.sh`, `collect.py` | Rerun driver (same jobs as the original production script) and deterministic bundler |
| `inputs/` | Event points. `authors1tev-point.json` is byte-identical to the release’s `fixtures/authors-point.json`. |
| `data/frozen-runs.json.gz` | Verbatim pre-unblinding runs, logs, blind commit, blind results, unblinded comparison and milestone |
| `data/fresh-runs.json.gz` | Verbatim fresh rerun of 2026-12-09 10:32–10:36 UTC |
| `verify.py`, `results.json` | Verifier and its output |
| `provenance.json` | SHA-256 of every package file and of the pinned release inputs |

## Limitations

- This check covers the one-loop ε¹ of D125 and D126 only. The other nine graphs rely on the release’s own evidence.
- The quadrature uncertainties are empirical estimates from grid, contour and smoothing variations, not rigorous bounds.
- The external s-channel index is four-dimensional, as in the release. A CDR external index would be a different scheme.
- The 500 GeV validation uses N128 only, with larger quadrature error than the 1 TeV central run.
