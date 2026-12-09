# Independent six-box class check: central value and internal-mass derivative through ε²

In the closed-top mass-insertion release for gg → tt̄H, the six boxes with the Higgs on the top loop (`D104`, `D105`, `D112`, `D113`, `D120`, `D121`) had one external check only: MadLoop's ε⁰ central value. This package adds two direct Feynman-parameter integrations of the box **class sum**. They were derived independently of each other and of the native reduction. Each gives the central value and the internal-mass derivative through ε² at both release events. The package then propagates the box class into the released finite n_h UV addition and the HV ε¹ mixed light–heavy cross.

**This is a check, not a new result.** No released central value or assigned uncertainty changes. [Verifier](verify.py) · [Results](results.json) · [Practical replay](replay.sh) · [Optional costly runs](optional.sh) · [Parent release](../gg-heavy-mass-insertion/README.md) · [Mixed cross](../../../mixed_light_heavy_double_virtual/README.md)

## Observable and conventions

- **Class sum.** For each event and order, R = Σ_{hel,col} B* M_box / Σ|B|². This equals the parent release's 2⟨B|M_box⟩/2⟨B|B⟩ and includes one loop factor ℓ = 1/(16π²). The internal-mass derivative is D = m ∂R/∂M at M = m, acting on every internal top propagator.
- **Held fixed under D.** External momenta, on-shell external top spinors and spin sums, the gluon polarisations, the unit Yukawa (vertex −i), unit g_s and μ.
- **Measure and scheme.** The measure is i ℓ e^{εγ_E} μ^{2ε} ∫d^Dk/(iπ^{D/2}), with D = 4 − 2ε. The scheme is HV with Tr 1 = 4 and four-dimensional external states. The box class is finite, so ε⁰ and ε¹ do not depend on the choice of prefactor. ε² does: replacing e^{εγ_E}Γ(1+ε) by 1/Γ(1−ε) shifts ε² by ζ₂ times the ε⁰ coefficient. The ε² agreement with native therefore also confirms that the conventions match.
- **Gluon states.** Lab-transverse polarisations (e⁰ = 0). **The standalone box class is not gauge invariant.** A Born-invariant shift e → e + c p changes it by 12–344% (see Controls). Every class comparison here assumes this shared gauge.
- **Events.** The archived 500 GeV event has m_t = 173.3 GeV and μ² = 30032.89 GeV². The authors' 1 TeV event has m_t = 175 GeV and μ² = 30625 GeV². Both come from the [public inputs](../gg-heavy-mass-insertion/inputs.json) (`bff2e5e5…`, commit `0b0837e`). At 500 GeV, Q²/m² = 4.085, so the g\* → tt̄ leg sits 1.05% above threshold in M.
- **Values and units.** All values are signed complex numbers (Re, Im). R and D are dimensionless ratios to the Born. UV rows use the parent's two-loop normalisation, and V₂ and X are in GeV⁻².

## Result

Columns P, R and N are the producer, the reviewer and the native `box:central`/`box:total` divided by 2⟨B|B⟩. "rel" is |difference|/|N|. Radii r_P and r_R are each method's own quadrature, contour and same-rule finite-difference spread. e_N is the native quoted error. The verifier's 236 gates are in [results.json](results.json) under `gates`.

| Event | Order | Quantity | Producer (P) | Reviewer (R) | Native (N) | P−N rel | R−N rel | P−R rel | r_P | r_R | e_N |
|---|---|---|---|---|---|---:|---:|---:|---:|---:|---:|
| 500 GeV | ε⁰ | R | +1.5480254688e−3 −3.1507891999e−3 i | +1.5480254688e−3 −3.1507891999e−3 i | +1.5480254688e−3 −3.1507891999e−3 i | 2.9e−13 | 2.5e−13 | 4.9e−13 | 6.5e−13 | 2.2e−14 | 6.8e−13 |
| 500 GeV | ε⁰ | D | +5.1765525856e−4 −2.7354953524e−2 i | +5.1765526067e−4 −2.7354953522e−2 i | +5.1765526047e−4 −2.7354953524e−2 i | 7.4e−11 | 7.1e−11 | 1.2e−10 | 1.0e−9 | 3.8e−11 | 2.2e−11 |
| 500 GeV | ε¹ | R | +8.4842637059e−3 +9.5609182793e−4 i | +8.4842637059e−3 +9.5609182794e−4 i | +8.4842637059e−3 +9.5609182794e−4 i | 9.1e−13 | 7.9e−13 | 1.6e−12 | 4.9e−12 | 1.7e−13 | 1.1e−12 |
| 500 GeV | ε¹ | D | +7.9792110498e−2 −7.1110307588e−2 i | +7.9792110508e−2 −7.1110307565e−2 i | +7.9792110511e−2 −7.1110307580e−2 i | 1.5e−10 | 1.5e−10 | 2.4e−10 | 8.0e−9 | 2.9e−10 | 4.4e−11 |
| 500 GeV | ε² | R | +4.8693965528e−3 +7.0988485277e−3 i | +4.8693965528e−3 +7.0988485277e−3 i | +4.8693965528e−3 +7.0988485277e−3 i | 3.5e−12 | 3.1e−12 | 6.0e−12 | 1.9e−11 | 6.5e−13 | 1.1e−10 |
| 500 GeV | ε² | D | +2.2469869801e−1 −1.3774783738e−2 i | +2.2469869802e−1 −1.3774783638e−2 i | +2.2469869805e−1 −1.3774783694e−2 i | 2.7e−10 | 2.8e−10 | 4.5e−10 | 3.0e−8 | 1.1e−9 | 2.8e−10 |
| 1 TeV | ε⁰ | R | −5.4472033976e−4 +1.4856282804e−3 i | −5.4472033976e−4 +1.4856282804e−3 i | −5.4472033976e−4 +1.4856282804e−3 i | 8.2e−13 | 8.2e−13 | 1.3e−15 | 2.1e−17 | 8.8e−18 | 2.0e−9 |
| 1 TeV | ε⁰ | D | +4.8153307985e−3 −9.0105951315e−3 i | +4.8153307985e−3 −9.0105951315e−3 i | +4.8153307985e−3 −9.0105951315e−3 i | 9.6e−14 | 1.0e−13 | 5.4e−15 | 3.5e−15 | 4.2e−15 | 6.0e−9 |
| 1 TeV | ε¹ | R | +4.5225374341e−3 +1.0610743980e−2 i | +4.5225374341e−3 +1.0610743980e−2 i | +4.5225374341e−3 +1.0610743980e−2 i | 6.2e−14 | 6.2e−14 | 4.8e−16 | 8.4e−17 | 1.0e−17 | 3.7e−9 |
| 1 TeV | ε¹ | D | +1.5196844404e−2 +4.6101643509e−3 i | +1.5196844404e−2 +4.6101643509e−3 i | +1.5196844404e−2 +4.6101643509e−3 i | 4.6e−14 | 5.1e−14 | 2.0e−14 | 4.2e−15 | 9.3e−15 | 1.4e−8 |
| 1 TeV | ε² | R | −1.4872849200e−2 −2.5123056787e−3 i | −1.4872849200e−2 −2.5123056787e−3 i | −1.4872849200e−2 −2.5123056787e−3 i | 6.0e−14 | 6.0e−14 | 1.4e−15 | 1.6e−16 | 1.4e−17 | 4.4e−9 |
| 1 TeV | ε² | D | −1.1323132496e−2 −7.1853680189e−4 i | −1.1323132496e−2 −7.1853680189e−4 i | −1.1323132496e−2 −7.1853680189e−4 i | 4.4e−14 | 5.8e−14 | 6.3e−14 | 8.3e−15 | 3.0e−14 | 2.0e−8 |

Every signed complex difference lies within the sum of the corresponding radii. No phase or sign is fitted. At 1 TeV the two direct integrations agree with each other (≤ 6e−14) far better than either agrees with native (≤ 8.2e−13). The native value there is limited by the authors' finite-regulator fit. The native box poles vanish to below 1e−18.

**What is new and what is not.** External MadLoop constrains only the ε⁰ central class. Its closed-H finite part minus the separately computed non-box classes agrees with both methods to 1.6e−11 (500 GeV) and 3.5e−11 (1 TeV). The central class at ε¹ and ε², and D at ε⁰, ε¹ and ε², previously rested only on native reduction to shared masters. They now have two mutually independent direct integrations. This closes the parent's open item *"An independent integrated box mass derivative remains open"* at class level. It does not close it per graph.

## Two formulations, and what they share

| | Producer (frozen 06:01:46Z) | Reviewer (pinned 12:21:44Z) |
|---|---|---|
| Spin and colour | Dirac representation, explicit helicity spinors, Gell-Mann arrays | Weyl representation, no external spinors: Dirac traces with (p̸_t+m), (p̸_t̄−m) and a Born-weighted spin-summed current |
| Rational (D−4) terms | γ_ε X γ_ε = −2ε γ₅Xγ₅ | explicit 6D Clifford algebra, coefficient [f(6) − f(4)]/2 |
| Integration | simplex map, projective contour z = x − iλx(∇Δ − x·∇Δ) with Im Δ = −λ Var ≤ 0 | primary sector decomposition onto [0,1]³, contour z = t − iλt(1−t)∂F/∂t, log F and log U kept apart on the F − i0 sheet |
| Reference rule | 8×32 panels × nodes, λ₀ = 1 | 8×32 λ₀ = 1 (500 GeV), 6×32 λ₀ = 1 (1 TeV) |
| Mass derivative | analytic d/dM of the parametric integrand; displaced-mass reintegration | the same two routes with separate code, plus a numerator/denominator split |

**Shared by both methods and by native:** the event momenta and masses, Peskin–Schroeder signs with unit couplings, HV with Tr 1 = 4, the e^{εγ_E}Γ(1+ε) measure, the lab-transverse gauge and the one-loop Feynman-parameter master formula. Class-level agreement presupposes these. **Native only:** reduction to the released masters, namely the authors' 1 TeV finite-regulator fit and the 500 GeV AMFlow/OneLOop hybrid. **Shared by the two methods but absent from native:** the light packets that define W in the X_bare share.

## Reference rule

`REFERENCE_RULE` in [verify.py](verify.py) fixes each method's reference configuration and its alternates. The verifier never takes whichever finest file happens to exist. The producer's own `compare.py` prefers a `12x32_lam1.0` configuration when one is present. A fuller producer replay would therefore silently change its reference, whereas the verifier ignores such a configuration and lists it. The mutation suite checks this explicitly. Each radius is recomputed from the bundled runs and must equal the radius that method published: `producer/out_addendum.json` for the producer and `reviewer/review.json` for the reviewer. A corrupted reference value therefore cannot widen its own tolerance through the configuration spread.

## Derivative checks (analytic d/dM versus displaced-mass reintegration)

Every stencil is recomputed from the stored displaced-mass values. External momenta, spin sums, Born, unit Yukawa and μ are held fixed while M = m(1 + kh).

| Formulation | Event | Rule | Steps h | Analytic − Richardson, / max\|D\| at ε⁰, ε¹, ε² |
|---|---|---|---|---|
| Producer | 500 GeV | 8×24 λ1 | 2.5e−4, 5e−4 (`fd_extra.py`) | 1.4e−10, 9.6e−10, 3.4e−9 |
| Producer | 1 TeV | 8×24 λ1 | 1e−3, 4e−3 | 2.2e−13, 2.1e−13, 1.1e−13 |
| Reviewer | 500 GeV | 8×32 λ1 | 1.25e−4, 2.5e−4 | 1.7e−12, 1.1e−11, 3.4e−11; five-point error ratio 16.02 (h⁴) |
| Reviewer | 1 TeV | 6×24 λ1 | 1e−3, 4e−3 | 2.7e−13, 5.9e−13, 1.9e−12 |

The producer's 500 GeV stencil with h = 1e−3 and 4e−3 moves 2M to within 0.5% of √Q². It is excluded by rule, because its step change reaches 2e−3 of max|D|. Near threshold the steps must satisfy h ≤ 5e−4 and show the h⁴ ratio. The producer's own `replay.sh` omitted `fd_extra.py`. This package bundles it, and `optional.sh fdx500` reruns it. That rerun finished after the release commit, in 4.7 h with two workers on the loaded host. It reproduces the frozen stencil bit for bit, and the verifier gates the embedded result ([record](runs/optional-fdx-500gev.json)). The practical replay also reruns the same script at a cheap 4×16 rule. There the agreement is quadrature-limited, at ≤ 3.9e−4, because the contour moves with M.

## Controls

| Control | Producer | Reviewer |
|---|---|---|
| Causal sheet | Release-added: Im Δ ≤ −2.0e−10·max\|A\| at all 100,663,296 nodes of the 8×32 grid per event; no node has Im Δ > 0 | Signed Im F ≤ −4.0 (500 GeV) and −11.9 (1 TeV) at every production node |
| Wrong sheet (+i0) | Shifts ε⁰ R by 180%/188% and D by 200%/176%. Release-added: equals the complex conjugate to 5e−16 at every order for R and D | Equals the complex conjugate to 2.7e−15 at every order for R and D, so Im R is purely absorptive |
| (D−4) rational part dropped | ε⁰ exactly unchanged; ε¹ R moves 42%/403% and D 7%/35% of the ε⁰ size | ε⁰ exactly unchanged; R at ε¹ and ε² moves 13–55%, D 0.9–53% |
| Numerator mass derivative dropped | D moves 22%/30% | Central value bitwise unchanged; D moves 4–146% |
| Furry (C-conjugate pairs, one common colour) | Pair sums ≤ 7.2e−9; difference control 2.0 | Pair sums ≤ 3.8e−15; difference control 2.0; only f^{abc} survives |
| Gauge e → e + c p | Release-added: Born unchanged (1.5e−15); class moves 12–106% | Born unchanged (2e−15); class moves 42–52% (500 GeV) and 2.0–3.4× (1 TeV) |
| Scale | Direct μ² = 1 vs (μ²)^ε transport: 2e−14 / 4e−14 | 7e−14 / 1.4e−13 |
| Pieces | — | R = 4-dim + rational to 1e−15; D = m(numerator + denominator) to 2e−15 |

The release-added producer controls in [runs/release-controls.json](runs/release-controls.json) were added after the review. They import the frozen producer modules unchanged ([release_controls.py](release_controls.py)).

**Per cyclic order and per helicity are method-versus-method only.** The native export contains class totals only. The map of the six cyclic orders (`cabH`, `caHb`, `cbaH`, `cbHa`, `cHab`, `cHba`) to D104…D121 is not established. The two methods agree per cyclic order to 9.8e−10 (central) and 2.2e−7 (D) of the class ε⁰ at 500 GeV, and to 6.3e−14 and 5.0e−13 at 1 TeV. The comparison uses the producer's 8×24 λ1.5 projections. Per gluon helicity, summed over top spins, they agree to 5.8e−7 (500 GeV, 6×24, limited by the rule) and 1.6e−11 (1 TeV). Top-helicity-resolved values were not compared. No per-diagram native claim is made.

## Effect on released results

**Finite gg n_h UV addition.** The box enters through ℓδ¹D_h with δ¹/ℓ = −C_F A(3−2ε)/(ε(1−2ε)). The verifier first reproduces the released ℓδ¹D_h row (27.960382 − 8.220925i at 500 GeV, μ = m_t) from the native all-class D to 2e−14. It then propagates (D_independent − D_native):

| Event, μ | Released modelled error | Producer shift | Reviewer shift | Independent radius (P / R) | Native box share of the finite term |
|---|---:|---|---|---|---|
| 500 GeV, m_t | 5.446e−5 | +9.8e−9 +5.9e−9 i | +1.6e−9 −1.1e−8 i | 5.9e−6 / 2.2e−7 | −50.84 + 67.96i |
| 500 GeV, 1 GeV | 5.5833e−5 | −1.5e−8 −2.6e−9 i | +4.2e−9 +1.4e−8 i | 2.0e−5 / 7.1e−7 | −44.09 − 288.34i |
| 1 TeV, m_t | 7.484e−5 | +5.3e−13 −4.4e−13 i | +7.2e−13 −6.0e−13 i | 5.6e−12 / 9.5e−12 | −13.65 + 4.68i |
| 1 TeV, 1 GeV | 5.5222e−4 | −3.1e−12 +1.2e−11 i | −3.4e−12 +1.2e−11 i | 5.1e−11 / 6.5e−11 | +49.18 − 112.91i |

Every shift is at most 2.7e−4 of the released modelled error, and the simple-pole shift is at most 1.3e−9. A box sign error would have moved the finite term by 3.9×10⁵ to 1.0×10⁷ modelled errors, so the sign is fixed. The released finite values and errors are unchanged.

**HV ε¹ mixed cross (release `2e1eae1`).** At 500 GeV, |V₂,box|/|V₂| is **1.415 at μ = m_t and 0.402 at the release scale μ² = 1 GeV²**. At 1 TeV and μ = m_t it is 0.694. The released 500 GeV cross is quoted at μ² = 1 GeV², where 0.402 is the relevant share. The released sentence quoting 1.415 is correct as written, since it states μ = m_t.

- **UV cross.** X_UV[1] − X_bare[1] = cV₂ with c = 1/(24π²). Both methods reproduce V₂,box to within 6.1e−14 relative of native at the release scales. c|ΔV₂,box| ≤ 1.6e−19 GeV⁻² (500 GeV) and 1.3e−21 GeV⁻² (1 TeV), against released UV radii of 1.51e−14 and 2.20e−12. The earlier worry was that a numerator holdout 332 times the one-ulp response could make a V₂ error comparable to the 1 TeV radius. That worry is now empirically bounded for the box share, which is 69% of |V₂| there. The quoted radius is kept unchanged.
- **Bare cross.** X_bare[1] = 2⟨L₀|H₁⟩ + 2⟨L₁|H₀⟩ uses the native heavy amplitudes, and no per-class J_c projection is exported. The box share therefore has no native counterpart. It relies on the light-factor assumption L = W J_c, with J_c the commutator light structure and W = ⟨B|L⟩/⟨B|J_c⟩ taken from the released light packets. The verifier checks this assumption as ⟨L_a|L_b⟩ = W̄_a W_b⟨J|J⟩ for a, b ∈ {0, 1} to 6e−15. W₋₂ = 0 and |W₋₁| ≈ 2e−147, so the ε³ box coefficient does not enter. The light packets are a common input of both methods. The box share is +2.7144108e−6 − 4.9061324e−6 i GeV⁻² at 500 GeV, which is 10.7 times |X_bare[1]|, so the classes cancel strongly. At 1 TeV it is −7.7376332e−9 − 1.5252578e−8 i GeV⁻². The two methods agree to 4.1e−12 relative at 1 TeV, which is 7e−20 GeV⁻². At 500 GeV they agree to only 2.8e−8 relative, because the reviewer's J_c ran at 6×24. That difference is 1.6e−13 GeV⁻², or 14.5 times the released bare radius of 1.10e−14. **At 500 GeV this share therefore does not test X_bare[1] at its quoted precision.** It confirms the sign, phase and magnitude of the box contribution.

The released X[1] values and radii are unchanged: +5.21819621e−7 + 2.51938466e−8i (bare) and +1.03291400e−5 + 4.74627164e−8i (UV) with δ = 1.10e−14 and 1.51e−14 at 500 GeV; −1.60675272e−8 + 1.71534317e−8i and +1.38238891e−8 + 1.76352045e−8i with δ = 2.19e−12 and 2.20e−12 at 1 TeV.

## Lineage, blinding and edits

- **Producer freeze.** The freeze is **self-attested**. `FREEZE.json` (`d134bf53…`, 06:01:46Z) lists 34 files, and all 34 are bundled byte-identical. `checks/` is gitignored, so there is no external timestamp. The order freeze → `compare.py` (06:01:55) → `addendum.py` (06:02:29) → checkpoint (06:03:48) rests on file mtimes. These are consistent with freeze-before-compare but do not prove it. `out_compare.json`, `out_addendum.json`, `src/addendum.py` and `replay.sh` are post-freeze by design. Their digests match the review and `logs/post_freeze_hashes.txt`.
- **Post-stage edit.** `prod.py` was saved at 05:53:28, after the stage-1 configurations had been computed, and the frozen script resumed from them. The reviewer's read-only partial replay of the frozen code (8×24 λ1, both events) reproduces those configurations bit for bit. The verifier checks this from the bundled replay records.
- **Prior exposure.** The producer reports having read the README all-class derivative totals, but no box value, before the freeze. This cannot be verified externally. The reviewer was **not blind**: during development it saw producer values and some native box totals. It pinned its outputs post hoc (`PREDICTIONS_SHA256.json`, `32d19790…`) before running `rcompare.py`. Neither re-derivation has a tunable parameter, and every agreement is signed and complex.
- **This release.** All producer and reviewer files are byte-identical copies, checked against the digests in the review milestone (`d50a25aa…`). The verifier, `replay.sh`, `optional.sh`, `release_controls.py` and the `runs/` records are new and post-review.

## Reproduction

```sh
p=benchmarks/renormalization/gg-heavy-six-boxes-check
python -B $p/verify.py               # standard library; rebuilds results.json byte for byte, 236 gates
python -B $p/verify.py --mutations   # 25 corruptions rejected; an extra 12x32 configuration is ignored
$p/replay.sh /tmp/six-box-replay 2   # practical numpy replay with 2 workers, 1 BLAS/OpenMP thread each
$p/optional.sh fdx500 /tmp/six-box-fdx 2 && python -B $p/verify.py --fresh-fdx /tmp/six-box-fdx/fdx_archived_500gev.json
```

`replay.sh` reruns the bundled code for the following steps and compares each result bit for bit:

- the fixture extraction from the public inputs;
- producer `sanity.py` and `scan1.py` at n = 32 for both events, against the frozen scan outputs;
- reviewer `selftest.py`;
- the reviewer's sixteen 4×16 control runs: base, (D−4) drop, numerator-mass drop, wrong sheet, μ² = 1, Furry, helicity and gauge at both events;
- the release-added producer controls.

It also runs the cheap-rule 500 GeV `fd_extra.py` stencil and writes [runs/practical-replay.json](runs/practical-replay.json). Bitwise equality held on CPython 3.14.10 with NumPy 2.5.4 (Linux x86-64). The summation order does not depend on the worker count. Other BLAS or libm builds may differ in the last bits.

Archived costs (both campaigns, shared 384-core host, up to 96 workers):

- **Producer.** Numerators took 3.6–3.8 s per event. One 8×24 set took 40–121 s, one 8×32 set 942–945 s, and stage-2 production 412 s per event. J_c took 469–474 s, and the small-step `fd_extra.py` stencil 201 s. End to end the campaign ran 04:47–06:02 UTC.
- **Reviewer.** The best rules took 203 s (500 GeV) and 94 s (1 TeV), the 8×32 λ1.5 alternates 521 s and 626 s, and the six 8×32 displaced runs 2,268 s in total. The 4×16 controls took 2–16 s each. The partial producer replays took 60 s and 406 s with 48 workers.

My pre-commit replay of `replay.sh` with two workers, at host load 430–610, is in [runs/replay-times.json](runs/replay-times.json): 752 s in total, of which `release_controls.py` took 400 s. The clean-archive replay of the pushed commit is timed in the release handoff, not here, so that this committed record stays fixed.

## Files

| Path | Content |
|---|---|
| `producer/` | Frozen campaign: `FREEZE.json`, its 34 entries (`src/`, `out/`, `fixture_events.json`), the post-freeze `out_compare.json`, `out_addendum.json` and `replay.sh`, the hash and comparison logs, and `checkpoint.md` |
| `reviewer/` | The 85 reviewer files hashed in the review milestone (`src/`, `out/`, `replay/`) and `review.json` itself |
| `verify.py`, `results.json`, `provenance.json` | Stdlib verifier, its deterministic output and the SHA-256 of every package file and pinned public input |
| `replay.sh`, `optional.sh`, `release_controls.py` | Practical replay, costly optional runs and release-added producer controls |
| `runs/` | Records of the practical replay, the release controls and the optional 500 GeV stencil replay, plus measured timings |

## Limitations

- The check is class-level. It covers only the six-box class, both events, ε⁰–ε² and HV with lab-transverse polarisations. It says nothing per diagram or per top helicity, and nothing about CDR or evanescent overlaps.
- Both methods use direct Feynman-parameter integration. Their radii are empirical rule, contour and stencil spreads, not rigorous bounds. At 500 GeV the radius is set by the near-threshold g\* leg.
- The X_bare[1] box share depends on L = W J_c and on the light packets, a common input. At 500 GeV the two evaluations agree to 1.6e−13 GeV⁻², which is above the released bare radius.
- Lineage rests on file times and self-attested digests, and neither campaign was blind.
