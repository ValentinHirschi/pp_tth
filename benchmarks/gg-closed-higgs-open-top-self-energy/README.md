# gg → tt̄H: the eight internal open-top self-energies (Class A of the 92 closed-Higgs open-top routes)

> **Re-pin note (10 December 2026).** On 10 December 2026 a branch-cut defect in the numerical massive bubble of the shared [`sectors.py`](../gg-factorized-top-current/README.md) was corrected. The 33 diagrams of [gg-single-heavy-open-current](../gg-single-heavy-open-current/CORRECTIONS.md) were regenerated and the 61-route union of [gg-single-heavy-gluon-ghost](../gg-single-heavy-gluon-ghost/README.md) was rebuilt, so that package's `results.json` has new bytes (sha256 `928a3630…` → `258b9198…`). This package pins that file as a public input. This re-pin propagates the branch-cut correction: the new hash replaces the old one in `verify.py` and in `provenance.json` (`runtime_inputs_public`), and `results.json` was rebuilt with `python3 -B verify.py --write`. The only change in `results.json` is the embedded 16-character pin string `928a36300eec876b` → `258b91985e2cac4c`. The `files_sha256` entries of `provenance.json` for this README, `results.json` and `verify.py` were updated to the new bytes; the rest of `provenance.json` is unchanged. **The verifier changed only in its pinned hashes.** **No published value of this package moved** (largest shift: zero).

This package releases one small, fully specified class of two-loop gg → tt̄H interference contributions and
the stdlib-only verifier that recomputes everything from fixtures and pinned public files:

    python -B verify.py                  # 365 checks, 22 targeted corruptions; compares results.json exactly (~50 s)
    python -B verify.py --no-corruptions # checks only (~5 s)

Python ≥ 3.10, standard library only (`decimal`, `fractions`, `gzip`, `json`). No numpy, no mpmath, no network.
`results.json` is the released output, and `verify.py` fails unless it reproduces that file byte for byte.

## 1. What is released, and what is not

**Observable.** For each of the eight directed two-loop graphs `D5249 D5272 D5296 D5308 D5411 D5425 D5532 D5543`
(IDs and census hashes in `verify.py:CLASS_A`), the **bare** interference `2<B|M2_g>` with the tree amplitude B
of gg → tt̄H, at order n_h¹ n_l⁰. In each graph the Higgs couples to a closed top loop attached to one beam gluon,
and the open top line carries a one-loop QCD self-energy insertion on its internal propagator.

- HV scheme, Feynman gauge, all 16 external helicities, polarisation vectors with the gauge reference of the public
  points (the `--ref-top` variant is used only as a sensitivity probe), SU(3) with T_F = 1/2.
- Orders ε⁻², ε⁻¹, ε⁰, ε¹. ε⁻² is a structural zero, because the self-energy has only a single UV pole and the
  closed-top parent is finite.
- Two measures: `raw` = the producer's loop measure (factor i/(16π²) per loop, no ε-dependent prefactor), and
  `exp` = e^{2γ_E ε}·raw.
  Two scales: μ = m_t and μ² = 1 GeV². Both are exact transports of a single μ = m_t computation; separate μ² = 1
  rebuilds serve only as a check.
- Events: `archived` (500 GeV) and `authors1TeV` from the public
  `benchmarks/gg-single-heavy-gluon-ghost/fixtures/points.json`. The `sqrt750` point is an extra anchor only and is
  not part of the release.
- Published subsets: all8, closed_g1, closed_g2, beam_at_t, beam_at_tbar, the four orientation pairs, and each
  graph. `helicity_all8` gives each individual helicity (complex). `graph_helicity_mt_raw` gives each graph ×
  helicity (complex).

**Not released, and not to be inferred:**

- No renormalisation. No combination with counterterms. No full-channel claim. No combination with the other 84
  open-top routes (classes B, C and D below).
- No sum with the 52 VP graphs, the 61 open-H graphs or the parents. Nothing here may be added to them as a
  "combined" number.
- The class is gauge- and polarisation-reference-specific, because self-energies on internal lines are not gauge
  invariant on their own. `ref_top_rel_change` quantifies this: 1e-3 at 500 GeV, and up to 117× on the strongly
  cancelled 1 TeV ε⁻¹ pole. The numbers are meaningful only in the stated gauge, with the stated polarisation
  references, as a bare class.

**Census (exact, from pinned public sources).** The 92 second-loop-with-open-top routes split into
`A=8` self-energies, `B=28` abelian vertex triangles, `C=32` non-abelian vertex triangles, and `D=8+8+8` boxes. The
eight are disjoint from vp52, the 18 four-gluon contacts, the 18 gauge/ghost triangles, the 778 non-factorised
routes and the released 61. The 61 is checked as 33 (`gg-single-heavy-open-current` membership) + 28
(`gg-single-heavy-gluon-ghost` inventory) with an empty intersection. The 8 lie inside the 92 and inside the 180
closed-top-factorised routes. Orientation pairs (directed graphs) are counted once each: D5532/D5543 (and likewise
each pair) are distinct directed graphs with identical value by Furry/charge conjugation. Both are in the sum, and
the census-ID check is what catches a duplicated orientation.

## 2. Central values (2Re, all eight graphs)

The helicity sum is real: 2Im is a structural zero. Its numerical residual is 0 at 25 digits and is tested against
the propagated Im error. `u` is the numerical error defined in §4, and `s_conv` is the input-convention sensitivity
from §5.

| event | μ, measure | ε⁻¹ | ε⁰ | ε¹ |
|---|---|---|---|---|
| archived | m_t, raw | −8.310438933085475954197726e−7 | 1.125322042186202046317105e−6 | −2.283612137037357216627457e−6 |
| archived | m_t, exp | −8.310438933085475954197726e−7 | 1.659389353092983751373939e−7 | −1.538276073350888681014240e−6 |
| archived | μ²=1, raw | −8.310438933085475954197726e−7 | 1.826152755635921688106454e−5 | −2.021629696944439649116735e−4 |
| archived | μ²=1, exp | −8.310438933085475954197726e−7 | 1.730214444948231320988483e−5 | −1.816350611112521152843521e−4 |
| 1 TeV | m_t, raw | −9.912684013568207627258647e−11 | 4.855928533788970474245836e−9 | −1.800337823387901292836760e−8 |
| 1 TeV | m_t, exp | −9.912684013568207627258647e−11 | 4.741493403911959107247865e−9 | −1.246359594876841297262525e−8 |
| 1 TeV | μ²=1, raw | −9.912684013568207627258647e−11 | 6.903804188077487798003861e−9 | −1.394763834718495808615954e−7 |
| 1 TeV | μ²=1, exp | −9.912684013568207627258647e−11 | 6.789369058200476431005890e−9 | −1.315724693718873645630818e−7 |

The units and normalisation are those of the producer's `2<B|M2>`, the same as the public Born and parents of
these points (`events.*.born_sum_GeV-2`). The numerical errors are u(2Re) ≈ 5e−34 … 1.3e−31 at 500 GeV and 4.7e−32 … 1.1e−29 at 1 TeV. The
convention sensitivity s_conv is 8e−23 … 1.1e−19, which is about 1e−13 … 1e−15 relative and up to 2.4e−12 on the
cancelled 1 TeV pole. Every subset, order, helicity and error term is listed in `results.json → values`,
`helicity_all8`, `error_budget` and `graph_helicity_mt_raw`.

Values are printed to 25 significant digits. That precision is meaningful only within the stated input convention
(§5). Across conventions, only about 12–15 digits are shared.

## 3. What changed relative to the private producer freeze (reviewed objections)

The producer freeze (`gg-closed-higgs-92-open-top-current.json`, sha256 2c6c9c2b…d231) was reviewed independently
(`fixtures/review/independent-review.json`, sha256 c8448c05…dc40). The reviewer froze blind 42-digit predictions
(`audit_03`, sha256 cf44befe…974f) and gave the verdict *APPROVED_PRIVATE_CLASS_A_WITH_DOCUMENTED_CAVEATS*. That
freeze stays private. It is reproduced here and measured against the release, not replaced silently:
`fixtures/original-producer.json.gz` holds the frozen numbers, and `before_after.*.original_reproduction_max_rel` is
1.4e−16.

| objection | resolution in this package |
|---|---|
| **OBJ-1** binary64 `np.linalg.lstsq` colour coordinates and binary64 Gram (error 4.15e−16 / 6.7e−16, amplified to 6.1e−13 on the 1 TeV pole; 4 u_quad undercovers up to 1.60×) | Colour is fixed at the source for all graphs, parents and helicities. `colour_exact.py` does an exact Fierz reduction to the ordered basis (T^AT^B, T^BT^A, δδ) with the exact Gram [[16/3,−2/3,4],[−2/3,16/3,4],[4,4,24]]. No lstsq is used anywhere. Every graph has coordinates (2/3,0,0) or (0,2/3,0) = C_F × parent. The shift is measured step by step (`shift_from_original`): colour step 4.1e−23 abs on the 1 TeV pole. The undercovers are reproduced: quoted u_quad fails on 2 entries in the same convention (max 1.27×) and on 4 entries against the blind (max 1.60×, closed_g2 ε¹). Quoted u_lin has 0 failures. |
| **OBJ-2** flat modelled radius; u_exp < u_raw; 131×/90× spread on identical poles; dn = 0 on μ² = 1; binary64 dn | The error is propagated componentwise (§4): per graph × helicity × order × Re/Im, linearly through the exact series multiplication by the exp and scale factors with \|t_j\| (no cancellation of errors), never a modelled radius. The ε⁻¹ pole has identical u for all four (μ, measure) combinations, because the transport factors start at 1. Structural zeros get u = 0. The μ² = 1 errors are transported from μ = m_t, not set to 0. All differences are taken in 30–40-digit decimal arithmetic. |
| **OBJ-3** factor-of-2 documentation mismatch | Every `u_*` refers to the same doubled quantity as its value (`u_two_re` belongs to `two_re` = 2Re<B\|M2>). Terms are added linearly. Orientation pairs are counted once each (they are different graphs). |
| **OBJ-4** overlap checked against only 33 of the 61 | The verifier checks disjointness against all 61 = 33 + 28, read from the two pinned public files, as well as against 52, 18, 18 and 778 (§1). |
| **OBJ-5** mixed p5 convention; avoidable μ² = 1 rebuild | One convention is used throughout (§5): p5 := p1+p2−p3−p4 in Born and loops. The alternatives are measured as `s_*`. The scale and measure are exact transports (128 series in 5 ms vs a 26 s rebuild). The rebuild is kept as a check (`mu_transport_vs_mu1_rebuild` ≤ 3.3e−29). |

Total shift from the original to the release (all8, m_t, raw): 5e−16 relative at 500 GeV, and 2.85e−12 relative on
the 1 TeV ε⁻¹ pole. That 1 TeV shift breaks down as follows: colour 4.1e−23, n40→n72 2.7e−27, and p5 json→closure
2.4e−22 (absolute). The sign and the leading 11–15 digits are unchanged.

## 4. Error model: definition, derivation, tests

For each graph g, helicity h, order k and real/imaginary part, the estimated error before transport is the sum of
four non-negative terms, each measured from actual reruns:

1. `quadrature_n72_vs_n56`: |T(n=72) − T(n=56)| for the closed-top Gauss–Legendre order of the central run (n = 72).
   n40 is not converged at 30 digits at 1 TeV (the Ward residual is 6e−16 at n40, 3e−22 at n56, 5.6e−26 at n72),
   which is why the central run moved from n40 to n72.
2. `precision_dps30_vs_dps40`: |T(dps 30) − T(dps 40)|, both at n72.
3. `self_energy_quadrature`: the tanh–sinh error estimate of the self-energy a, b series, recomputed in 60 digits
   by `numerics.py` (≤ 1e−58). The producer's `mp.quad` a, b deviate by about 2e−29 abs, and that deviation is
   inside term 1/2 of the archived values.
4. `export_rounding_30_digits`: |T|·1e−29.

The terms are summed over helicities and graphs with absolute values, then propagated through the exact transport
t(ε) = (μ²/m_t²)^{2ε}[e^{2γ_E ε}] as u_k = Σ_j |t_j| u_{k−j}, and doubled together with the value. The budget per
term is in `error_budget`.

**Tests.**

- *After:* an independent n = 88 run at 1 TeV lies within u for all 768 graph × helicity × order × Re/Im entries,
  with a maximum of 0.199 u.
- *Before:* a derived binary64 model of the original (colour Gram/coordinate perturbation propagated through
  ⟨B|G|c⟩, plus measured n40−n72, plus 2⁻⁵³ storage) covers the actual |original − truth| on all 384 entries
  (max 0.90), and on all subsets (max 0.49). The quoted original u_lin covers everything (0 undercovers), while the
  quoted u_quad undercovers 2 entries (same convention) or 4 entries (against the blind) (§3, OBJ-1).
- The structural zeros (ε⁻², helicity-summed 2Im) are asserted as zero within the propagated Im error.

**Cancellation and extra precision.** On the 1 TeV ε⁻¹ pole, Σ|graph × helicity × colour-channel| / |total| =
2598, so 3.41 digits are lost. The colour-symmetric and antisymmetric channels cancel 1667× (each about 834×), the
helicities 1674×, the graphs 225×, and the UV split −M1 vs 3m∂M1 cancels 359× (`amplification`). With exact colour,
30-digit working precision leaves about 26 good digits (dps30 vs dps40: 1.2e−34). The binary64 colour step had
left about 3.
At 500 GeV the cancellation is below 2.1× (0.3 digits).

## 5. Input convention and kinematic sensitivity

**Release convention:** the IEEE-754 binary64 values of the public JSON momenta p1…p4, with p5 := p1+p2−p3−p4 in
both the Born and the loops, and m_t, m_H taken from the points file.

The JSON events violate momentum conservation by 5.7e−14 GeV and have a top off-shellness of up to 1.7e−11 GeV². The
measured sensitivities are given per entry:

- `s_p5_closure_minus_json_two_re`: the producer's convention, JSON p5 in the Born.
- `s_decimal_minus_binary64_two_re`: decimal JSON strings.
- `s_reviewer_convention_minus_release_two_re`: the reviewer's convention, decimal values and JSON p5 in Born and
  loops, which also implies m_H from the JSON scalar, so that p5² − m_H² = 1.2e−10 GeV² at 1 TeV.

`s_conv = max(|s_*|)`, and `u_with_convention_two_re = u + s_conv`. Our reviewer-convention run agrees with the blind
predictions to 1e−17 … 3e−16 relative. The release agrees with the blind within u + s_conv on 72/72 entries (max
0.93). With u alone it agrees on 0/72 entries, as expected, because the conventions differ.

## 6. Sign, normalisation and other independent checks (all in `verify.py`)

- **UV-pole derivative operator:** the ε⁻¹ of every graph and helicity equals
  (C_F/16π²)(−1 + 3 m ∂/∂m) M1|ε⁰, where m ∂/∂m acts only on the dressed open-top propagator. It is evaluated by a
  Richardson central difference (≤ 4.5e−29 relative). M1 is the one-loop parent that is itself checked against
  MadLoop, so this pins the sign and the 1/(16π²) independently of the self-energy assembly.
- **MS-bar Z₂ Z_m** pole cancellation: 7e−59. **On-shell mass shift** (Tarrach 1981; Gray, Broadhurst, Grafe,
  Schilcher 1990): (b − a)|_{p²=m²} = 3/ε + 4 + (8 + π²/4)ε, matching to 2e−41. **Optical theorem** at s = 4m²:
  matching to 3e−58.
- **Ward identity** with the closed-beam gluon polarisation replaced by its momentum, summed over each orientation
  pair: ≤ 2.3e−24 relative to the physical pair. The
  reviewer's spacelike abelian Ward–Takahashi identity is used as evidence from verified bytes (1.2e−42; sign flip
  gives 2.0, dropping 1/16π² gives 156.9).
- **Negative controls:** sign flip, dropped 1/(16π²), dropped mass term and D→4 algebra are all rejected (§7).
- **Further checks:**
  - The largest relative difference between the Born and MadLoop across the three checks is 1.232e−14.
  - MadLoop checks the ε⁰ coefficient of each one-loop Compton parent. The largest per-helicity differences
    divided by the spin-summed Born are 2.443e−15 at 500 GeV, 3.460e−15 at 1 TeV and 4.870e−15 at 750 GeV.
  - The finite and ε¹ two-loop terms also require the ε¹ and ε² parent coefficients, respectively. The
    independent Compton calculation checks those coefficients at 500 GeV and 1 TeV.
  - Second route of the κ identities: ≤ 8e−30.
  - Assembly vs the producer's mp arithmetic with exact colour: ≤ 1.6e−29.
  - exp measure vs the producer's exp run: ≤ 1e−29.
- **sqrt750:** the reviewer's new-point anchor (`audit_06`, independent positive anchor at a point the producer
  never ran) is reproduced to ≤ 3.9e−17 relative in both conventions. It is an anchor with the reviewer's stated
  scope, not a third producer result.

## 7. Corruption tests

`verify.py` re-runs the full pipeline under 22 targeted corruptions and requires each to fail:

- self-energy sign, 1/16π², mass term, D→4
- binary64 lstsq colour, binary64 Gram
- dropped graph, wrong partner graph, helicity swap
- κ perturbed by 1e−20 or by an imaginary 1e−18
- injected ε⁻² term
- measure swap, μ-transport sign
- Born perturbed by 1e−12
- beam-class swap, dressed p² by 1e−20
- error estimates shrunk 1e−6×
- tampered census ID, tampered review bytes, tampered fixture bytes
- JSON-p5 convention

Each result lists the first failing checks.

## 8. Files

| file | role |
|---|---|
| `verify.py` | the verifier and the generator of `results.json` (`--write`) |
| `colour_exact.py` | exact SU(N) Fierz reduction, basis, Gram |
| `census_classA.py` | Class-A selection from the public census (imports `../gg-single-heavy-closed-higgs-vp/selection.py`) |
| `numerics.py` | Decimal complex series, constants, 60-digit tanh–sinh self-energy, closed forms |
| `fixtures/runs.json.gz` | per-run κ forms, Borns, parents, self-energies and helicity totals of the corrected runs (30–40 digits) |
| `fixtures/original-producer.json.gz` | the frozen producer numbers, for before/after |
| `fixtures/review/*.gz` | the review milestone and the audit files used (blind predictions, WTI, sqrt750), byte-pinned |
| `fixtures/pins.json` | sha256 of all fixtures, and the raw sha256 of every private source they were extracted from |
| `results.json` | released output |
| `costs.json` | machine timings |
| `provenance.json` | hashes, source paths and commands |
| `provenance/` | the scripts that produced the fixtures. These are **not runtime inputs**; they need the private producer tree, mpmath and numpy, and are kept for audit. |

Public runtime inputs (raw sha256 pinned in `verify.py:PUBLIC`, byte-identical at git 2268296):
- `gg-single-heavy-closed-higgs-vp/selection.py`
- `gg-factorized-top-current/fixtures/native-five.json.gz`
- `gg-single-heavy-open-current/fixtures/membership.json.gz`
- `gg-single-heavy-gluon-ghost/{results.json,fixtures/points.json}`
- `oracle/two_loop_gg/closed_higgs_classes.csv`

## 9. Cost (itphlies, single-threaded, no cluster)

- 40 corrected runs: about 15 s of context (symbolic parent build, exact colour, Borns) plus about 3–14 s of
  evaluation each, 905 s wall in total, and at most 130 MB RSS.
- Exact scale and measure transport of 128 series: 5 ms.
- Producer (recorded): about 3 process-minutes. Reviewer blind predictions: 212 s.
- `verify.py`: about 5 s for the checks and 45 s for the corruptions.

No upstream campaign was recomputed. Details are in `costs.json`.
