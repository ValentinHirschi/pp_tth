# One-loop squared |M⁽¹⁾|² for q q̄, gg → t t̄ H

This is the component `one_loop_squared`: the sum over colours and the 16 helicities of ⟨M⁽¹⁾|M⁽¹⁾⟩, with no initial-state average.

It is **not** the Born–two-loop interference 2 Re⟨M⁽⁰⁾|M⁽²⁾⟩. That quantity is labelled `born_two_loop_interference`, `full_gluon_poles` or `two_loop_light_poles` elsewhere in pp_tth and is not computed here. The double virtual is (α_s/4π)² [2 Re⟨M0|M2⟩ + |M1|²], so add each term exactly once.

The replay starts from small archived complex colour/helicity amplitudes. It needs no Rust build, Symbolica or permit. The native exporter is a regular cargo example.

## Files

All new files have square-named paths.

| Path | Role |
|---|---|
| `examples/one_loop_squared.rs` | Cargo example that exports the complex colour-resolved amplitudes M⁽¹⁾, the Born colour vectors and the per-flavour light loop L. Paths are relative to `CARGO_MANIFEST_DIR` and inputs are recorded with SHA-256. |
| `one_loop_squared/fixtures/squared_amplitudes_500gev.json` | Archived 500 GeV event: amplitudes through ε⁰, light loop through ε². |
| `one_loop_squared/fixtures/squared_amplitudes_1tev.json` | Authors' 1 TeV event: amplitudes and light loop through ε². |
| `one_loop_squared/fixtures/squared_masters_{qqbar,gg}_1tev.json.gz` | Exporter input: Buccioni et al. AMFlow masters, conditioned through ε³ (`gzip -n`). |
| `one_loop_squared/fixtures/squared_manifest.json` | SHA-256 of every fixture, plus provenance (generator, hashes, timings, regeneration). |
| `one_loop_squared/fixtures/squared_expected.json` | 160 pinned spin sums used by `--check` and the tests. |
| `one_loop_squared/squared_provenance.json` | Source of the manifest's provenance block. |
| `one_loop_squared/archive_squared.py` | Deterministic compaction of a raw export into the fixtures. |
| `one_loop_squared/replay_squared.py` | Forms the squares, error bounds and checks. |
| `one_loop_squared/test_squared.py` | 28 tests, including exact pole identities and mutation tests. |
| `one_loop_squared/export_squared.sh` | Native regeneration and byte comparison. |

## Replay

```sh
python -B one_loop_squared/replay_squared.py                # verify hashes, print the finite totals
python -B one_loop_squared/replay_squared.py --out FILE.json
python -B one_loop_squared/replay_squared.py --check        # compare with squared_expected.json
python -B -m unittest discover -s one_loop_squared -p 'test_squared.py' -v
```

The replay refuses to run on fixtures whose SHA-256 differs from the manifest. It uses only NumPy and the tracked validation tables `benchmarks/oracle/{full_laurent,gg_light,gg_light_ren}.csv` and `benchmarks/full-virtual-buccioni.json`. It takes about 1 s and the tests about 5 s.

## Native regeneration

Each step has a separate boundary.

```sh
# 1. Build. No Symbolica permit is needed, and the exported Cargo build-dir is left as it is.
cargo build --release --locked --offline --example one_loop_squared
# 2-4. Unpack and verify the masters, export inside the permit, archive, compare byte-for-byte.
one_loop_squared/export_squared.sh OUT_DIR --no-build      # exit 3 if a fixture differs
```

Step 2 runs the exporter by itself:

```sh
RAYON_NUM_THREADS=1 flock "/tmp/pp-tth-symbolica-$UID.lock" \
  target/release/examples/one_loop_squared OUT_DIR [--masters DIR] [--light-cache DIR]
```

`--masters` defaults to `OUT_DIR/masters`, where `export_squared.sh` unpacks the archived masters. `--light-cache` defaults to `OUT_DIR/light-boundary-cache`. An empty cache solves the 22-digit massless-bubble boundary afresh.

`export_squared.sh OUT_DIR --archive-only` repeats steps 3 and 4 on an existing export. Keep `OUT_DIR` outside `target/`, and do not set `CARGO_BUILD_BUILD_DIR` or `--build-dir`. `CARGO_TARGET_DIR` is honoured.

## Conventions

- **Channels.**
  - `qqbar` is q q̄ → t t̄ H for one massless initial-state flavour, with the quark first. It is identical for every light flavour at this order, and there is no b-quark Yukawa.
  - `gg` is gg → t t̄ H.
  - q g and q̄ g have no one-loop virtual |M1|².
- **Couplings and normalization.**
  - Native units use g_s = 1, a unit Higgs–top vertex coupling (y_t/√2 = 1) and 1/(16π²) per loop. S_ε = (4π)^ε e^{−εγ_E} is extracted per loop. Values are in GeV⁻², summed over spins and colours.
  - Native × (16π²)² is the coefficient of (α_s/4π)² with the Born couplings stripped. The replay reports it as `alpha_s_over_4pi_squared_coefficient`.
  - Divide by 36 (q q̄) or 256 (gg) for the initial-state average.
- **Scheme.**
  - HV with four-dimensional external helicities.
  - `renormalized`: MS-bar α_s⁽⁵⁾(μ) with the top decoupled at zero momentum. The top mass, Yukawa coupling and external top residue are on shell. IR poles are **not** subtracted.
  - `bare`: unrenormalized amplitudes.
- **Events.**
  - Archived 500 GeV: μ = 1 GeV, m_t = 173.3 GeV, m_H = 125 GeV.
  - Authors' 1 TeV: μ = m_t = 175 GeV.
- **Colour.**
  - q q̄: basis [T^a_ji T^a_kl, δ_ji δ_kl], Gram diag(2, 9).
  - gg: basis [(T^aT^b)_kl, (T^bT^a)_kl, δ^ab δ_kl], Gram [[16/3, −2/3, 4], [−2/3, 16/3, 4], [4, 4, 24]].
  - Both Grams are checked against an explicit SU(3) sum.
- **Conjugation.** The complex Laurent coefficients are on the +i0 sheet and are conjugated coefficientwise with real ε: |M|²ₙ = Σ_{i+j=n} M_i† G M_j.
- **Flavour.** M1 = A + n_l L with n_l = 5.
  - A holds every n_l-independent graph, including one closed massive top (n_h = 1).
  - In `renormalized`, L includes the n_l part of −β₀, a pure (4/3)T_F/(16π²ε) Born counterterm.
  - The outputs are `nl0` = |A|², `nl1` = 2 Re⟨A|L⟩ (with the factor 2 included) and `nl2` = |L|², so that `total` = nl0 + 5 nl1 + 25 nl2.

## Scalar sources

Both sources are independent of the native AMF transport of the full channel.

- **Archived 500 GeV point.** OneLOop binary128 ordered scalars from ε⁻² to ε⁰ (`benchmarks/oracle/ordered_scalar_bank.csv`, errors in `ordered_scalar_errors.csv`). Tadpoles and bubbles add Feynman-parameter ε¹ to ε³ terms (`ordered_elementary_positive.csv`). Triangles, boxes and pentagons stop at ε⁰, so M⁽¹⁾ is complete only through ε⁰.
  - q q̄ lacks 9 triangles, 11 boxes and 2 pentagons.
  - gg lacks 23 triangles, 34 boxes and 12 pentagons.
- **Authors' 1 TeV point.** Buccioni, Kreer, Liu and Tancredi (arXiv:2312.10015) AMFlow masters, conditioned through ε³, with the elementary positive orders overlaid. M⁽¹⁾ is complete through ε².
- **Light loop L.** `LightQuarkCalculator`: the massless bubble by RustFlow DE transport (22-digit boundary, 16+4-digit transport, series order 80), projected in binary64.

## Coverage

These are the highest complete ε powers. The 500 GeV point stops early because M⁽¹⁾ is known only through ε⁰ there.

| Event | Channel | Scheme | total | n_l⁰ | n_l¹ | n_l² |
|---|---|---|---:|---:|---:|---:|
| 1 TeV | q q̄, gg | bare, renormalized | **ε⁰** | **ε⁰** | **ε⁰** | ≥ ε⁰ |
| 500 GeV | q q̄ | bare | ε⁻² | ε⁻² | ε⁻¹ | ε¹ |
| 500 GeV | q q̄ | renormalized | ε⁻² | ε⁻² | **ε⁰** | ε² |
| 500 GeV | gg | bare | ε⁻² | ε⁻² | **ε⁰** | ε² |
| 500 GeV | gg | renormalized | ε⁻² | ε⁻² | ε⁻¹ | ε¹ |

The 500 GeV finite term is **explicitly incomplete**. Its ε⁻¹ and ε⁰ entries have `"status": "incomplete"`, with `value` and `modelled_abs_error` set to null, never 0.

The total entries carry a `partial` block. Its `known_part` excludes r Re V_{n+2}, where V_k = 2⟨B|M1_k⟩ is colour-summed and r = −Σ C_i/(16π²). At ε⁰ it also excludes the colour-resolved M1 at ε¹.

Orders of the light pieces below the structural leading power are exact zeros by power counting. The entries are checked to vanish numerically below 4e-144 relative.

## Results

All values are native GeV⁻², spin and colour summed. ± is the **modelled** error `modelled_abs_error` described in [Error scope](#error-scope). It is not a global or certified bound. Entries without ± have a modelled error below 1e-6 relative.

### Authors' 1 TeV event, μ = m_t = 175 GeV

| Channel | Scheme | Piece | ε⁻⁴ | ε⁻³ | ε⁻² | ε⁻¹ | ε⁰ |
|---|---|---|---:|---:|---:|---:|---:|
| q q̄ | renormalized | total | 2.439522460e-08 | −1.058124686e-07 | 5.618464568e-07 | −1.838387967e-06 | 5.474294246e-06 ± 2.5e-09 |
| q q̄ | renormalized | n_l⁰ | 2.439522460e-08 | −1.058124686e-07 | 6.728003259e-07 | −1.776767766e-06 | 5.007487488e-06 ± 2.5e-09 |
| q q̄ | renormalized | n_l¹ | 0 | 0 | −2.219077383e-08 | −1.232404029e-08 | −7.111561023e-09 |
| q q̄ | renormalized | n_l² | 0 | 0 | 0 | 0 | 2.009458253e-08 |
| q q̄ | bare | total | 2.439522460e-08 | −4.045909260e-07 | 1.897463405e-06 | −3.106798069e-06 | 1.213531732e-05 ± 2.5e-09 |
| gg | renormalized | total | 2.351233383e-07 | −8.544735114e-07 | 1.567306957e-06 | −3.891928451e-06 ± 4.5e-12 | 1.796556224e-05 ± 4.0e-08 |
| gg | renormalized | n_l⁰ | 2.351233383e-07 | −5.932253577e-07 | 1.105166607e-06 | −3.891167571e-06 ± 4.5e-12 | 1.886927904e-05 ± 4.0e-08 |
| gg | renormalized | n_l¹ | 0 | −5.224963074e-08 | 7.791428373e-08 | 6.514687992e-09 ± 7.0e-15 | −1.860498573e-07 ± 1.2e-11 |
| gg | renormalized | n_l² | 0 | 0 | 2.902757263e-09 | −1.333372788e-09 | 1.061299586e-09 |
| gg | bare | total | 2.351233383e-07 | −2.007536828e-06 | 4.474440083e-06 | −2.132955580e-06 ± 4.6e-12 | 1.965962056e-05 ± 4.0e-08 |

### Archived 500 GeV event, μ = 1 GeV

| Channel | Scheme | Piece | ε⁻⁴ | ε⁻³ | ε⁻² | ε⁻¹ | ε⁰ |
|---|---|---|---:|---:|---:|---:|---:|
| q q̄ | renormalized | total | 4.430730700e-07 | −8.815931138e-06 | 1.217284234e-04 | incomplete | incomplete |
| q q̄ | renormalized | n_l¹ | 0 | 0 | −2.384297931e-06 | 3.441429808e-05 | −3.689621225e-04 |
| q q̄ | renormalized | n_l² | 0 | 0 | 0 | 0 | 3.480950317e-06 |
| q q̄ | bare | n_l² | 0 | 0 | 2.769206688e-08 | −5.960744827e-07 | 6.465113306e-06 |
| gg | renormalized | total | 3.962935833e-06 | −8.553094184e-05 | 1.070635081e-03 | incomplete | incomplete |
| gg | renormalized | n_l² | 0 | 0 | 4.892513374e-08 | −1.098578699e-08 | 1.167301642e-07 |
| gg | bare | n_l¹ | 0 | 0 | 9.887208293e-08 | −2.227335524e-06 | 2.370153020e-05 |

`--out` reports every scheme, piece and helicity. The incomplete ε⁻¹ total equals `known_part` + r Re V₁:

- q q̄ renormalized: −7.913141e-04 + (−1.688686e-02) Re V₁.
- gg renormalized: −7.245152e-03 + (−3.799544e-02) Re V₁.

## Error scope

`modelled_abs_error` is the linear sum of the modelled components below, with no covariance assumption. It is **conditional** on the scalar sources' own uncertainty models and on rounding estimates. It is not a global or certified bound, and not a standard deviation. Each complete entry carries the sum and its `error_breakdown`.

**Modelled, conditional on the source's uncertainty model:**

- `scalar_sources`: the source uncertainty of each event's scalars, propagated per colour component through the IBP weights.
  - 500 GeV: the OneLOop scalar errors and the elementary positive orders.
  - 1 TeV: the conditioned **scalar fit uncertainty**. This is the input decimal roundoff through the fit matrix plus twice the largest leave-one-out change, as stated inside each masters file.
  - A term with exactly one universal double-pole factor M₋₂ = r B uses the signed spin-summed interference error of its other factor, once.
  - The ε⁻⁴ term |M₋₂|² uses only the colour-component errors of M₋₂. Earlier versions also added a spin-summed V₋₂ term here, which counted the leading uncertainty twice.
  - At 1 TeV this term is > 99.99 % of every finite total and n_l⁰ error. It comes from the ε² masters, whose relative fit uncertainty is 1.1e-6 at ε² and 6.6e-3 at ε³.

**Modelled, rounding diagnostics (estimates, not proofs):**

- `projection_roundoff`: the projector roundoff estimate reported by the exporter.
- `numerator_roundoff`: the exporter's `colour_numerator_roundoff_sensitivity` per colour component and the spin-summed `numerator_roundoff_sensitivity`.
  - It dominates at the pole orders.
  - It is required: without it, the ε⁻⁴ residual of the exact identity |M1|²₋₄ = r² Σ Born exceeded the earlier error by 266× (q q̄) and 475× (gg) at 1 TeV. The nl1 ε⁻³ identity was exceeded too.
  - It dominates the small 1 TeV n_l¹ finite errors for q q̄ renormalized and gg bare.
- `light_source`: the error reported by the **light-sector numerical source** times the exact prefactor, plus a binary64 allowance of 16 ulp per entry.
  - The reported error is the massless-bubble DE transport compared against a refinement: `master_ratio_abs_error` for q q̄ and `master_weight_abs_error` for gg.
  - It enters nl0, nl1 and nl2. Every nonzero complete entry, including every light square, has a nonzero modelled error, and the tests enforce this.
  - The q q̄ light loop is checked independently against its closed form to 5.9e-16 relative.
  - The gg light loop is checked against MadLoop at 500 GeV, to 1.2e-14 (bare) and 1.0e-12 (renormalized) relative to the Born.

**Checked against exact identities.** `exact_pole_identities` compares the modelled error with residuals of identities known in closed form:

- |M1|²₋₄ = nl0₋₄ = r² Σ Born.
- nl1₋₃ = 2 r c Σ Born, where c = −(2/3)/(16π²) for bare q q̄ and c = +(2/3)/(16π²) for renormalized gg. It is exactly 0 where L starts at ε⁰.
- nl2₋₂ = c² Σ Born.

Every residual lies within the modelled error. The largest ratios are 3.5e-3 for the q q̄ ε⁻⁴ and nl1 identities and 7.5e-2 for the gg renormalized nl2 identity.

**Unmeasured:**

- **Reported zero light errors.** The light source wrote `0.0` for the gg weight error at ε⁻², at both events. The fixture stores it as `null` (`reported_zero_error_policy`), and it is **not** a certified zero. `light_error_unestimated_orders_used` is empty for every scheme, because that order lies below the structural leading power of L.
- Errors of the scalar sources beyond their own stated models (the OneLOop error column, the fit leave-one-out model), and of the light transport beyond its refinement comparison.
- Correlations between components or orders.
- Structural zeros by power counting (M below ε⁻², L below its leading power). These are checked numerically but not bounded.
- Truncation: incomplete orders are not estimated.

## Benchmarked versus new

- **New here.** Every |M1|² value in this document, at both events and in both schemes, and its n_l split. No published or earlier pp_tth value of |M1|² exists to compare with.
- **Benchmarked inputs.**
  - The one-loop amplitudes' pole and Born-interference parts agree with independent MadLoop runs at 500 GeV (the MadLoop anchor).
  - The q q̄ light loop agrees with its closed form at both events.
  - The gg light loop agrees with MadLoop at 500 GeV.
  - The 1 TeV masters are Buccioni et al.'s published AMFlow values, conditioned in pp_tth.
- **Reproduced, not independent.**
  - The gg 1 TeV amplitudes are bitwise equal to `benchmarks/full-virtual-buccioni.json`, which uses the same conditioned masters.
  - These fixtures reproduce the earlier scratch campaign's |M1|² bitwise on all 142 orders it computed.
  - The scratch README's 500 GeV q q̄ n_l² ε⁰ value 3.480950317e-06 is the renormalized scheme. The bare value is 6.465113306e-06.
  - Archived q q̄ n_l² is complete through ε¹ (bare) and ε² (renormalized). The scratch coverage table listed ε² for both, which is wrong for bare.

## Checks

Thresholds are enforced by `test_squared.py`.

| Check | Result |
|---|---|
| Fixture SHA-256 vs manifest; a one-digit edit is rejected | pass |
| Raw export → `archive_squared.py` → fixtures is byte-identical, for both the original scratch export and a fresh native `cargo` regeneration with a freshly solved light boundary | pass (both) |
| Explicit SU(3) colour sum vs Gram constants | 4.4e-16 |
| Finite regulator: DFT of ε⁴\|M(ε)\|² from explicit colour tensors vs convolution | < 1e-9 relative |
| Positivity of ε⁴\|M_trunc(ε)\|² at real ε = ±0.1, ±0.2, ±0.4 | > 0 |
| Universal double pole M₋₂ = r B per colour component | ≤ 3.6e-13 (q q̄), ≤ 1.6e-11 (gg) |
| \|M1\|²₋₄ = r² Σ Born, which is positive and unlike 2Re⟨M0\|M2⟩ | residual ≤ modelled error (`exact_pole_identities`) |
| nl1₋₃ = 2 r c Σ Born and nl2₋₂ = c² Σ Born | residual ≤ modelled error |
| Every nonzero complete entry has a nonzero modelled error | pass |
| MadLoop anchor at 500 GeV: 2Re⟨M₋₂\|M_k⟩ = r Re V_k^MadLoop for k = −2…0 | 2.4e-13 (q q̄), 2.7e-11 (gg) |
| q q̄ light loop vs closed form, ε⁻¹ to ε² | 5.9e-16 |
| q q̄ \|L\|² spin sum vs closed form | 6.4e-16 |
| gg light loop: no singlet component, and L₁ = −L₂ (Furry) | exactly 0 |
| Light counterterm equals (4/3)T_F/(16π²ε) B | exactly 0 |
| Flavour closure: total vs nl0 + 5 nl1 + 25 nl2 | 4.4e-16 |
| **Flavour reconstruction:** \|A + nL\|² at n = 0, 1, 2, solved for the quadratic, vs nl0, nl1, nl2, and its n = 5 prediction vs \|M1\|² computed directly | 3.2e-16; 5.6e-15 |
| Hermiticity, Im/\|z\| | 3.2e-15 |
| gg 1 TeV \|M1\|² from `benchmarks/full-virtual-buccioni.json`. This uses the same conditioned masters, so it checks reproducibility, not an independent source. | bitwise equal |
| **Mutations.** Each must be caught: a scaled q q̄ light entry (closed form), a scaled gg light entry (MadLoop and Furry), a perturbed double pole, a sign slip in Im M1 at ε² (only the pinned 1 TeV q q̄ renormalized orders move), swapped bare/renormalized light loops (counterterm) | all caught |

The n_l split itself cannot be tested from M alone. It relies on the exporter's n_l = 5, which the tests assert, and on L being verified independently.

## Provenance and timing

The manifest's provenance block records:

- the archived fixtures' generator: the rustc-built predecessor of the example, with its source, binary and linked rlib hashes and the raw export hashes;
- the hashes of every input and validation table;
- the native regeneration with the cargo example: the revision built, a hash of the uncommitted source diff, binary and raw-export hashes, timings and the byte comparison. Wall-clock diagnostics are excluded from the fixtures, so they are deterministic.

| Step | Time |
|---|---|
| Original export: wait for the Symbolica permit | 46 min |
| Original export inside the permit, one thread | 334 s |
| — fresh light-quark boundary (22 digits) | 195 s |
| — gg 500 GeV projection (three depth probes) | 99 s |
| — gg 1 TeV projection | 25 s |
| — q q̄ projections | 8 s |
| `cargo build --release --example one_loop_squared` (pp_tth library rebuilt) | 90 s |
| Native regeneration: wait for the Symbolica permit | 38.6 min |
| Native regeneration inside the permit, one thread | 323 s |
| — fresh light-quark boundary (22 digits) | 196 s |
| — gg 500 GeV projection | 90 s |
| — gg 1 TeV projection | 25 s |
| — q q̄ projections | 7 s |
| Replay | ≈ 1 s |
| Tests (28) | ≈ 5 s |
