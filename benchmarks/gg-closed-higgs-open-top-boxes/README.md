# gg → tt̄H: the 24 class-D closed-Higgs open-top boxes (bare HV, n_h¹ n_l⁰, through ε⁰)

This package releases one class of two-loop gg → tt̄H interference contributions. It ships the calculator source, all
its runs, the producer's and the independent reviewer's original files, and a standard-library verifier:

    python -B verify.py            # 89 checks: 78 + 11 negative controls; rebuilds results.json bitwise (~7 s)
    python -B verify.py --quick    # without the negative controls (~1 s)

Python ≥ 3.10, standard library only. `verify.py` checks the following:

- every file against `MANIFEST.sha256`;
- the producer's and reviewer's shipped copies against the original bytes (`fixtures/evidence-pins.json`);
- the public inputs elsewhere in the repository (`fixtures/public-pins.json`);
- a bitwise rebuild of `results.json` and `comparisons.json` from `fixtures/` (via `build.py`, `analysis.py`,
  `compare.py`);
- every release threshold;
- that each corruption in §8 is caught.

The numerical calculator (`calc/`, `replay.py`, numpy/mpmath/sympy) is separate. It regenerates `fixtures/runs` from
source (§9).

## 1. What is released

**Graphs.** These are the 24 directed two-loop graphs of class D of the 92 "second loop with open top" closed-Higgs
routes. A closed top triangle {H, g_i, q} is joined, through a tree gluon q = p_i − p_H, to a complete one-loop box on
the open top line.

| family | IDs | structure | analytic zeros at raw μ = m_t |
|---|---|---|---|
| 1t3g | D1414 D1417 D1422 D1425 D1497 D1500 D1505 D1508 | one top, three gluons in the box; gg cut, soft-collinear ε⁻² | 2Im(ε⁻²) |
| 2t2g_div | D2884 D2888 D3148 D3152 | q at a ttg vertex; ε⁻², ε⁻¹ present | all 2Im |
| 2t2g_fin | D3337 D3344 D3352 D3354 | q at the ggg vertex; IR and UV finite | ε⁻², ε⁻¹ (both); 2Im(ε⁰) |
| 3t1g | D4794 D4800 D4813 D4819 D4836 D4838 D4842 D4846 | three tops, one gluon; tt cut, complex soft-massive ε⁻¹ | ε⁻² |

The members are re-derived at run time from the public labelled census by the public Class-A classifier
(`../gg-closed-higgs-open-top-self-energy/census_classA.py`). They must equal the producer's census92 records in
`fixtures/census24.json`, whose order is the summation order. The 12 Furry (orientation) pairs are grouped by census
structure, are distinct directed graphs and are both summed. Each pair agrees to ≤ 0.015 of the summed allowances
(`checks.*.furry_partner_difference_over_allowance`). Every reviewer comparison below is per directed graph. The
reviewer's post-freeze scaled table quotes one representative per Furry pair (§6).

**Deduplication.** None of these 24 IDs had a released value in any earlier public package. They appear only as an
inventory list (`second_loop_with_open_top`, no values) in `../gg-single-heavy-closed-higgs-vp/results.json`. Classes
A, B and C of the 92 (in particular C32) are outside this package.

**Observable and conventions** (`results.json → conventions`):

- **Pair.** [2Re, 2Im] := [Re, Im] of 2⟨B|M2⟩, where ⟨B|M2⟩ = Σ_h Σ_xy conj(B_hx) G_xy M2_hy.
  - 16 helicities (2×2×2×2), unaveraged. The producer's README said "32-helicity sum", which is a typo; `run_d.py`
    sums `kin.helicity_list()` of length 16.
  - Colour basis (T^aT^b, T^bT^a, δ) with Gram metric G. Units GeV⁻², g_s = y_t = 1.
- **The doubled convention is exact.** Every run stores the undoubled ⟨B|M2⟩ next to the published pair. `verify.py`
  requires 2·undoubled == published bitwise for every graph, order, measure and run
  (`published_pair_is_exactly_twice_undoubled_interference`).
- **Born anchor.** At the archived point, Σ_h B†GB = 0.002745073616646905, against the public
  `two-loop-complete-mixed-gg.json` value 0.0027450736166469035 (6.7e−16 relative).
- **Scheme.** Bare HV. External states are 4-dimensional. The internal Dirac algebra is the exact integer-n Clifford
  algebra (n = 0, 2, 4, 6), interpolated as a cubic in n = −2ε. There is no renormalisation and no IR subtraction.
- **Measures.**
  - `raw`: μ^{2ε} d^Dk/(iπ^{D/2}) per loop, with (16π²)⁻² included.
  - `exp`: e^{2γ_E ε}·raw.
- **Scales.** μ = m_t (central) and μ² = 1 GeV².
- **Transport.** The three non-central combinations are exact real-linear maps of the raw μ = m_t central:
  c′₋₁ = c₋₁ + a c₋₂ and c′₀ = c₀ + a c₋₁ + a²/2 c₋₂.
  - Scale: a = 2 ln(μ²/m_t²).
  - Measure: a → b = 2γ_E.
  - The binary64 constants are stored in `results.json` and checked against libm to 4 ulp.
- **Gauge and reference.** Feynman gauge.
  - **Primary:** external-gluon polarisations with the *opposite-beam* reference.
  - **Diagnostic:** the explicit top-momentum reference (`ref_top`) is published separately with its own allowances.
    It is never combined, and no "larger total" is formed. Class D is not gauge invariant on its own: switching the
    reference moves all24 (raw μ = m_t, complex modulus) by 12.5 % at ε⁻², 0.13 % at ε⁻¹ and 0.36 % at ε⁰ at
    500 GeV, and by 0.9 %, 10 % and 17 % at 1 TeV.
- **Events.** `archived` (500 GeV, m_t = 173.3) and `authors1TeV` (m_t = 175), as in the public points used by the
  sibling packages.
- **Orders.** ε⁻², ε⁻¹, ε⁰.
- **ε¹ is not claimed.** [M2]_{ε¹} = F₀J₁ + F₁J₀ + F₂J₋₁ + F₃J₋₂ needs J₁: the genuine O(ε¹) open-box tensor
  integrals plus the HV (−2ε) evanescent numerator pieces at O(n¹…n³). OneLOop and COLLIER both stop at ε⁰.

## 2. Central values (all 24 graphs; every graph, family, gluon side and gauge is in `results.json`)

The published value is **2Re + i·2Im**. The allowance is given as (2Re, 2Im), componentwise. Values are shown to 11
digits; the JSON carries full binary64.

| event | μ, measure | ε⁻² | ε⁻¹ | ε⁰ |
|---|---|---|---|---|
| archived | m_t, raw | −1.5745944243e−08 (± 1.1e−18) | 6.7873534158e−07 − 4.2017450275e−06 i (± 4.5e−18, 1.6e−17) | 8.7664985533e−06 + 5.4001601677e−06 i (± 6.0e−17, 3.8e−17) |
| archived | m_t, exp | −1.5745944243e−08 | 6.6055773023e−07 − 4.2017450275e−06 i (± 5.8e−18, 1.6e−17) | 9.5395594942e−06 + 5.4953406808e−07 i (± 6.6e−17, 5.6e−17) |
| archived | μ²=1, raw | −1.5745944243e−08 | 1.0034182359e−06 − 4.2017450275e−06 i (± 2.7e−17, 1.6e−17) | −8.5765862353e−06 + 9.2040549310e−05 i (± 3.8e−16, 3.7e−16) |
| archived | μ²=1, exp | −1.5745944243e−08 | 9.8524062451e−07 − 4.2017450275e−06 i (± 2.8e−17, 1.6e−17) | −7.4287011889e−06 + 8.7189923210e−05 i (± 4.2e−16, 3.9e−16) |
| 1 TeV | m_t, raw | −8.6680987071e−08 (± 3.1e−16) | 3.4254364850e−07 − 3.7668292468e−07 i (± 2.0e−15, 6.2e−15) | 6.8014522379e−07 + 4.5882299411e−07 i (± 6.1e−15, 1.1e−14) |
| 1 TeV | m_t, exp | −8.6680987071e−08 | 2.4247640132e−07 − 3.7668292468e−07 i (± 2.4e−15, 6.2e−15) | 1.0178279608e−06 + 2.3968424454e−08 i (± 8.6e−15, 1.8e−14) |
| 1 TeV | μ²=1, raw | −8.6680987071e−08 | 2.1332986334e−06 − 3.7668292468e−07 i (± 8.3e−15, 6.2e−15) | −2.4894245759e−05 + 8.2407697382e−06 i (± 1.1e−13, 1.4e−13) |
| 1 TeV | μ²=1, exp | −8.6680987071e−08 | 2.0332313862e−06 − 3.7668292468e−07 i (± 8.7e−15, 6.2e−15) | −2.2489259363e−05 + 7.8059151686e−06 i (± 1.2e−13, 1.5e−13) |

2Im(ε⁻²) is an analytic zero, flagged in `exact_zero`. Its computed binary64 dust is about 1e−23 and is carried in the
allowance. The ε⁻² allowance is the same in every combination.

## 3. Error model: empirical componentwise allowances

For each graph, order, and 2Re or 2Im separately, the allowance at raw μ = m_t is the **linear sum** of measured,
non-negative terms. No modelled radius is used, and complex moduli are never taken
(`allowance_components_raw_mu_mt`):

| component | measured as |
|---|---|
| `reroute` | \|k → k+p₃ run − central\| (changes PV reference propagator, Gram structure, scalar arguments) |
| `quadrature_n56` | \|56-node − 40-node closed-top Feynman-parameter quadrature\| |
| `numerator_step` | \|probe radius 2m_t − m_t\| (numerator extraction and rounding) |
| `numerator_direction` | \|rotated orthonormal probe basis − unit basis\| |
| `scalar_pv` | max(\|COLLIER COLI − central\|, \|COLLIER DD − central\|): independent tensor reduction and scalar integrals replace PV + OneLOop |
| `numerical_stack` | \|same job under an alternate stack − central\|: python-build-standalone CPython 3.14.8 with pip numpy 2.5.5 and mpmath 1.3.0, against Nix CPython 3.14.7 with numpy 2.5.1 and mpmath 1.4.1; the OneLOop library bytes are identical (`production-*-mt-altstack`) |
| `rounding` | 64 u Σ_h \|helicity term\| |
| `zero_dust` | \|computed value\| on an analytic-zero cell |

**Transport without cancellation.** Allowances are propagated to exp, μ² = 1 and exp∘μ² = 1 with |M| (and |E||T| for
the composite), plus 8u|M||c| for the map's own rounding. Subsets (families, gluon side, all24) add values and
allowances linearly in census order, since they share inputs. A transported cell is an exact zero only if every order
feeding it is.

**Reference gauge.** The `ref_top` allowances use its own rerouted and step-changed runs, rounding and zero dust. The
quadrature, direction, scalar and numerical-stack terms are borrowed from the primary gauge as absolute values; this
is stated in `analysis.py`.

**Precision claim.** In every non-zero cell, the allowance is ≤ 1e−6 of the complex coefficient's modulus. The worst
is 4.3e−11 at 500 GeV (D4813 ε⁰) and 1.8e−7 at 1 TeV (D4846 ε⁻¹ Im).

**Why `numerical_stack` exists.** The portability replay ran the calculator under a second Python/numpy/mpmath stack,
with byte-identical OneLOop and COLLIER builds. Most cells moved far less than their allowance. The 1 TeV D2884 ε⁻²
2Re moved by 9.6e−17, which is 2.8× the allowance it had without this component. That graph's PV reduction has a
4-point Gram condition of about 1e12, so summation-order rounding in the linear algebra is amplified. The stack
variation is therefore measured and carried like the other components. Its worst relative size is 1.4e−12 at
500 GeV and 4.3e−8 at 1 TeV (D2884 ε⁰). It was measured on the raw μ = m_t central only.

**Fresh checks of the transport** (none of them is used to build the allowances):

- **Fresh μ² = 1 GeV² rebuilds** (raw and exp) are a second, independently rounded computation. They carry their own
  measured allowance (rerouting, COLLIER COLI/DD, rounding at μ² = 1), and the test is |fresh − mapped| ≤
  allowance(mapped) + allowance(fresh).
  - Worst ratio: 0.14 at 500 GeV and 0.36 at 1 TeV (D3337/D3354 2Re ε⁰).
  - Against allowance(mapped) alone the ratios are 0.25 and 0.68. Before `numerical_stack` was added, the 1 TeV ratio
    against the mapped allowance alone was 1.99. The fresh μ² = 1 run is the less accurate one: its own
    allowance is 1.76e−18 against 6.6e−19 for the transported central, because its PV coefficients carry large
    log(μ²/m_t²) terms that cancel in the IR-finite graph.
- **In-run exp at μ = m_t** vs the exact map: ≤ 0.015 of the allowance.
- **Reference gauge, fresh μ² = 1:** ≤ 0.38.

## 4. Objections and how each was resolved

| objection (review `F8qR2mVx`, coordinator readback) | resolution here |
|---|---|
| **Numerator extraction at a 1 GeV probe** (`homogeneous_parts`): f(0) ≈ 1e8…1e11 cancels the rank-2/3 coefficients | The probe radius is now dimensionful, `--step` (default m_t), and the coefficient of rank r is divided by step^r. An optional rotated orthonormal basis is mapped back with the inverse on every index, including the extra-dimensional g⁴⁴ part. `tests/test_extraction.py` uses a synthetic GeV-dimensioned degree-3 polynomial: step m_t gives a worst relative error of 6.5e−14, step 1 GeV gives 1.8e−7 (negative control), and 2m_t with the rotated basis gives ≤ 6.9e−15. Step = 1 is bit-identical to the original formula. |
| **n = 8 degree check (D3344)** | The worst relative n = 8 residual over all structures and graphs is 1.2e−14 at 500 GeV and 1.6e−14 at 1 TeV, down from 4.6e−9 and 3.2e−8 with the original probe. For D3344 at 1 TeV, t3 goes from 3.2e−8 to 1.2e−14 and gV from 1.9e−8 to 4.9e−15 (`checks.*.ndeg_n8.D3344`). |
| **D1497 pole bias** | The ε⁻² vs eikonal relative difference goes from 5.1e−9 to 1.2e−13 at 500 GeV and from 5.6e−8 to 1.0e−14 at 1 TeV (`checks.*.poles.D1497`). Across all graphs, soft-collinear double poles agree to ≤ 3.3e−12 at 500 GeV and ≤ 1.5e−7 at 1 TeV (D2884/D2888, whose ε⁻² the independent scaled review confirms to 3.5e−9). Soft-massive single poles agree to ≤ 1.4e−11 and ≤ 2.0e−8. The wrong-sheet and sign-flip controls fail at ≥ 1.79 and ≥ 2.0. |
| **Old radius under-covers the step change** (coordinator: 3.414287 on archived D1497 ε⁻², 2.198582 on 1 TeV D4819 ε⁰) | Reproduced exactly from the producer's own files (`legacy_diagnostics.*.undercoverage`): 20 cells at 500 GeV and 14 at 1 TeV. The calibrated central moves from the producer's value by \|shift\|; the new allowances are empirical and componentwise. |
| **D2884 at 1 TeV, μ² = 1** (coordinator: 12.9274× untransported, 0.40911 transported; D2884/D2888 tie) | Reproduced exactly: fresh − transport = 2.0908e−14 against the untransported radius 1.6173e−15 (12.927×) and the transported radius 5.1106e−14 (0.40911). At 500 GeV the ratios are 0.01292 and 1.2e−4. The data-level delta comes from the fresh μ² = 1 PV/scalar rounding, amplified by the 1 TeV Gram condition and the larger log-enhanced μ² = 1 coefficients. It is not numerator extraction, which transports exactly: the calibrated fresh check passes (§3). The D2884 allowance at 1 TeV is dominated by the scalar (COLLIER vs PV) and numerical-stack terms, both ≈ 3e−8 relative at ε⁰. |
| **Radii not transported; 2Re and 2Im mixed; zero dust above radius** | §3: componentwise, transported, with zero masks and zero dust. Zero-cell dust is ≤ 43 u (500 GeV) and ≤ 374 u (1 TeV) of each graph's largest helicity-summed term. |
| **Rerouting / n56 radii** | Kept as components, and now joined by step, direction and the independent scalar library. |
| **Portability**: hardcoded rpath to a private MG5 COLLIER, Nix Python, sibling private imports, in-place `replay.sh` | No binary is shipped. `external/build_externals.py` builds OneLOop and COLLIER 1.2.9 from pinned public tarballs (§9). `calc/scalars.py` calls OneLOop by ctypes and is bit-identical to the producer's binding (7,200 calls, 0 differences). The closed-top engine is laid out from byte-pinned public files (`calc/engine.py`). `replay.py` writes only to a new or empty `--out-dir` outside the package. |
| **"32-helicity" typo** | Corrected (16). |

**Bitwise continuity with the producer.** With `--step 1` and live OneLOop built from source, the calculator
regenerates the producer's archived runs `mt`, `mu1`, `mt-shiftp3` and `mt-n56` at both events bit for bit, and its
ndeg and pole check files too (`checks.*.original_probe_*`). The calibrated central differs from the producer's by at
most 1.1e−15 (500 GeV) and 6.4e−15 (1 TeV) absolute per graph and order.

## 5. Direct and library cross-checks

- **Direct Feynman-parameter integration** of the 8 2t2g graphs, which have no physical cut (`check_direct.py`, nq 40).
  - Deformed contour: ≤ 3.8e−7 relative (500 GeV) and ≤ 9.2e−7 (1 TeV).
  - Physical contour: ≤ 3.1e−4 and ≤ 2.1e−4. This is the quadrature limit near the integrable singularities.
  - Reversing the sheet reproduces the nominal residual on these eight uncut boxes. Flipping the sign gives a relative difference of 2.00, and dropping the π² normalization gives 8.87.
- **COLLIER 1.2.9.** COLI and DD tensor reduction, with their own scalars, replace PV + OneLOop entirely.
  - Worst relative modulus difference on non-zero cells: 4.2e−12 at 500 GeV and 2.8e−8 at 1 TeV (D2884, Gram
    condition ≈ 1e12). COLI vs DD: 6e−11.
  - This is a component of every allowance.
- **Closed-top current.** Ward residual / scale is 4e−26 at 500 GeV and 1.3e−14 at 1 TeV (n = 40 quadrature, covered by
  the n56 component).

## 6. The independent review as a finite-precision anchor

The reviewer (`fixtures/review`, original bytes pinned) produced two tables. The raw per-cell tables are used here,
not the verdict paragraphs.

- **Blind freeze.** All 24 IDs, both gauges, frozen before any exchange. Its 1 GeV numerator probe is the same as the
  producer's original; its error column is `dual_contour_abs_err`. Furry partners are bitwise copies there.
- **Post-freeze scaled table.** One representative per Furry pair, opposite-beam reference only, error column
  `ind_quad_err`. It was computed after unblinding, so it is **not a holdout**.

`comparisons.json` has every cell: ours, theirs, residual (2Re, 2Im), modulus, relative residuals,
component/modulus, reviewer error, our allowance, and both ratios. `results.json → review_comparison` has the by-family
and by-order worst values and counts. The finite-order (ε⁰) worsts are:

| table | event | 1t3g | 2t2g_div | 2t2g_fin | 3t1g |
|---|---|---|---|---|---|
| scaled | 500 GeV | 4.4e−9 | 2.5e−10 | 1.3e−8 | **1.73e−6** (D4813) |
| scaled | 1 TeV | 3.3e−8 | 2.8e−8 | 1.7e−7 | **1.40294e−5** (D4819) |
| blind, opposite beam | 500 GeV | 1.2e−8 | 7.9e−9 | 2.3e−8 | **2.74456e−6** (D4813) |
| blind, opposite beam | 1 TeV | 9.7e−8 | 7.2e−8 | 1.9e−7 | 2.4e−6 (D4813) |
| blind, top reference | 500 / 1000 GeV | 4.5e−8 / 3.4e−7 | 1.2e−8 / 1.3e−7 | 1.6e−8 / 2.6e−7 | 4.7e−6 / 2.5e−6 |

The table gives relative residual moduli. In the scaled 3t1g comparison, the largest absolute 2Re and 2Im residuals at 500 GeV are 1.22e−12 (D4794) and 8.82e−14 (D4800) GeV⁻². At 1 TeV they are 1.79e−13 (D4819) and 7.11e−15 (D4794) GeV⁻². The individual residuals are in `comparisons.json`. Against the producer's original
(1 GeV) values, the blind 500 GeV 3t1g worst is the coordinator's **2.74570e−6** (D4813)
(`summary_vs_original_probe`).

**Where the anchor resolves us, and where it does not.**

- **Scaled table.** Every cell agrees within the reviewer's error plus our allowance, except D4813 ε⁰ at 1 TeV:
  residual 1.06e−14 against `ind_quad_err` 1.6e−15, ratio 6.45. `verify.py` pins exactly this exception.
  - D4819 at 1 TeV (1.40294e−5 relative, 1.787e−13 absolute) lies within its reviewer error 1.83e−13 (ratio 0.977).
  - At 500 GeV, all four 3t1g residuals are 0.92–0.95 of their reviewer error. The 3t1g finite parts are therefore
    confirmed independently only to the reviewer's quadrature precision: ≈ 2e−6 relative, and 1.4e−5 on the small
    1 TeV D4819.
- **Our own 3t1g values are much more stable than that.** Under rerouting, probe radius and direction, closed-top
  quadrature, and two independent tensor/scalar libraries (COLI and DD, which handle the 3t1g 4-point Gram condition
  of up to 3.6e12 in their own way), the 3t1g allowance is ≤ 5.7e−11 of the modulus at 500 GeV. At 1 TeV it is
  ≤ 1.5e−7, the worst being D4846 from rerouting; for D4813 and D4819 at ε⁰ it is ≤ 3e−13.
- The two methods differ by up to 6.5 times the quoted scaled quadrature error and 7.4 times the quoted blind error (D4819 at 1 TeV). The comparisons establish the independent precision reached in the 3t1g tables. Attributing the residual to either method requires a more precise independent calculation.
- *Added 2026-12-09:* an independent physical-cut finite reference for the eight 3t1g graphs, and the root cause of the first review's 3t1g residuals, are in [`../gg-closed-higgs-open-top-boxes-3t1g-cut-check`](../gg-closed-higgs-open-top-boxes-3t1g-cut-check/README.md) (its `MANIFEST.sha256` has sha256 `f3796ef1b6804f6b89fc58489cca64c27b92a91e0607a7c976592c7b4db7f248`). The values, allowances and exception above are unchanged.
- **Blind table at ε⁻² and ε⁻¹.** The blind `dual_contour_abs_err` is essentially zero or tiny there, so it
  "under-covers" 1t3g/2t2g poles at relative residuals of 1e−10 to 4e−8. The same cells against the post-freeze scaled
  table agree to ≤ 6e−9.
- **Exact-zero domains.** Analytic-zero cells are excluded from the relative residuals. They agree as zero to the
  reviewer's precision (2t2g_fin ε⁻¹ dust 5e−24).
- **HV evanescent reach.** The review checked the evanescent (−2ε) numerator pieces explicitly on D4813, D3148 and
  D1497, at the archived point and μ = m_t only. They vanish through ε⁰ (≤ 6.3e−24), as they must for UV-finite boxes.
  Other graphs and the 1 TeV point rely on the same structural argument and the n = 8 check, not on an explicit
  evanescent evaluation.

## 7. Scope of claims (public-ready)

**Claimed:**

- All 24 directed graphs; both events; raw/exp × μ = m_t / μ² = 1; 2Re and 2Im separately; ε⁻², ε⁻¹, ε⁰.
- Primary opposite-beam gauge, with the top-momentum reference as a separate diagnostic.
- Values with the componentwise allowances of §3.
- Independent confirmation to the anchor precision of §6 (≲ 2e−7 relative outside the 3t1g finite parts; ≈ 2e−6, and
  1.4e−5 on D4819 at 1 TeV, for the 3t1g ε⁰).

**Not claimed:**

- ε¹.
- Renormalised or IR-subtracted quantities.
- Any sum with other classes (A, B, C32/C, the VP, open-H or contact packages).
- Any gauge-invariant total.
- Any point other than the two events.

**Untested cases, stated plainly:**

- Direct integration covers only the 8 uncut 2t2g graphs. The 16 cut graphs are checked against the reviewer's
  dual-contour values, not by our own direct integration.
- The explicit evanescent check reaches 3 graphs at one point (§6).
- COLLIER, rerouting and step variants at μ² = 1 exist for the primary gauge only. The fresh `ref_top` check borrows
  the primary fresh-run allowance.
- The numerical-stack variation was measured once, on the raw μ = m_t central of each event, with one alternate stack.
  A third stack could move the Gram-conditioned D2884/D2888 cells at 1 TeV by a comparable, but not bounded, amount.
- The scaled review table is post-unblinding, so it is no holdout.

## 8. Negative controls (`python -B verify.py`)

Each control corrupts one input or rule and must be caught. A bitwise rebuild would catch all of them, but each is
caught by a named physics check:

| control | caught by |
|---|---|
| central replaced by the original 1 GeV probe runs | analytic-zero dust |
| n = 8 check with the original probe | n = 8 degree check |
| transport without the a²/2 term | every fresh transport check |
| allowances not transported (\|M\| → 1) | the propagation law, recomputed in `verify.py` from the stored constants. With all components included, the fresh checks alone no longer detect this corruption. |
| library-sensitivity components dropped (scalar_pv and numerical_stack) | scaled-review cells beyond the documented exception |
| wrong sheet (2Im → −2Im) | agreement with the scaled review (all families) |
| reference gauge swapped into the central | agreement with the scaled review |
| missing graph / duplicated graph | the rebuild refuses (census/review join) |
| zero mask flipped (3t1g ε⁻¹ 2Im) | analytic-zero dust |
| one bit flipped in a shipped run | MANIFEST hash |

During this release, the first COLLIER build compiled without COLLIER's `-Dcollierdd -DSING`. It returned zero poles,
which made the scalar term larger than the values themselves. That was caught by the precision claim and fixed in
`external/build_externals.py`.

## 9. Reproduction from source

```
python -B external/build_externals.py --dest EXT        # OneLOop + COLLIER from pinned public tarballs (~4 min, gfortran)
python -B replay.py --list --collier                    # the 48 jobs, their arguments and purpose
python -B replay.py --out-dir OUT --run all --jobs 2                       # table mode: shipped scalar ledgers, no library
python -B replay.py --out-dir OUT --compare                                # bitwise against fixtures/runs
python -B replay.py --out-dir OUT2 --run all --jobs 2 --scalars live --ext EXT --collier   # fresh OneLOop + COLLIER
python -B tests/test_extraction.py
```

**Modes.** Three execution modes are distinguished:

- **Table mode** replays the 40 non-COLLIER jobs exactly from `fixtures/scalars-*.json.gz`, the ledger of every OneLOop
  call, keyed by exact hex arguments.
- **Live mode** calls OneLOop built from source.
- **COLLIER jobs** always run live.
- **Alternate-stack runs.** The two `production-*-mt-altstack` runs are the same argv as `production-*-mt`, executed
  live under the alternate stack of §3. They are not in the replay list. Under any other stack, a live replay
  reproduces the shipped runs only to within the allowances, not bitwise.

`replay.py` refuses an output directory inside the package or one that is not empty, so shipped results cannot be
overwritten.

**Requirements.** The calculator needs Python ≥ 3.10 with numpy, mpmath and sympy. External libraries also need
gfortran and network access, or `--tarballs DIR`. The calculator reads only files of this repository. The closed-top
engine and event code come byte-pinned from `../gg-single-heavy-closed-higgs-vp/fixtures` and
`../gg-factorized-top-current/fixtures` (`calc/engine.py`, `fixtures/public-pins.json`).

**External libraries.** Neither is redistributed. Both are fetched, hash-checked and compiled locally:

- **OneLOop**, A. van Hameren, CPC 182 (2011) 2427, arXiv:1007.4716.
  - Source: `create.py source` of the public binding github.com/SecretGmG/OneLOopBridge at commit
    402bf0d70bfa2a9d8ae66b8251cc4395b7b5ab99.
  - Tarball sha256 25f7bf9f…; `avh_olo.f90` sha256 196e3533….
  - Compiled exactly as that binding's build script does.
- **COLLIER 1.2.9**, A. Denner, S. Dittmaier, L. Hofer, CPC 212 (2017) 220, arXiv:1604.06792.
  - hepforge tarball sha256 98d14f63…, identical to the MG5_aMC v3.7.0 vendored copy.
  - Built from the CMakeLists.txt source list with its definitions (`-Dcollierdd -DSING`) and Release flags.
  - `external/collier_wrap.f90` is the producer's minimal C wrapper, verbatim.

Both libraries are GPL-licensed upstream; cite them when using results that depend on them.

## 10. Files and costs

- `results.json`: values, allowances, components, zero masks, checks, legacy diagnostics, review summaries.
- `comparisons.json`: per-cell legacy and review rows.
- `costs.json` records 3,097.3 s summed wall time and 2,989.9 s CPU time for the 50 fresh jobs. It gives setup, integration, replay, audit and verification timings separately.
- `fixtures/runs`: the 48 calibrated runs plus the 2 alternate-stack centrals, with argv sanitised (`<OUT>`, `<EXT>`).
- `fixtures/legacy`: the producer's original files, read-only copies.
- `fixtures/review`: the reviewer's original files.
- `fixtures/evidence-pins.json`: original-byte sha256 of every shipped producer and reviewer file. Four files had host
  paths replaced by placeholders; for those, both the original and the shipped hash are recorded.
