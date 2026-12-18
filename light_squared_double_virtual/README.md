# n_l² coefficient of the NNLO double virtual for q q̄, gg → t t̄ H

This directory assembles the **complete coefficient of n_l²** in the double virtual

    (α_s/4π)² [ 2 Re⟨M₀|M₂⟩ + ⟨M₁|M₁⟩ ]

with one massive top, for `qqbar` and `gg`. It gives both pieces separately and their signed sum, from the leading pole through ε⁰ (plus ε¹). It does this at the archived 500 GeV event and the authors' 1 TeV event.

`LightSquaredProjection` supplies M₂. The new projection forms the light part of M₁ from the fitted one-loop factors and the same measured bubble, then squares it at the event's momenta, top mass, scale and couplings. The archived colour amplitudes, their squared results and a separate Γ-function evaluation test this calculation. [Two-loop light factors](../benchmarks/two-loop-light-squared.md) · [Independent one-loop square](../ONE_LOOP_SQUARED.md)

## Physics in one paragraph

M₁ is linear in n_l, so `[n_l²]|M₁|² = ⟨L|L⟩`, where L is the one-loop n_l coefficient. Both NNLO pieces follow from two one-loop light factors: P, the massless vacuum polarization, and W = P + T, the Ward-completed light vertex. Both are built from the same massless bubble at s₁₂. With z = c/ε and c = (4/3)T_F/(16π²):

| | L (per n_l) | M₂ (per n_l²) |
|---|---|---|
| q q̄ bare / renormalized | P M₀ / (P+z) M₀ | P² M₀ / (P+z)² M₀ |
| gg bare / renormalized | W J_c / W J_c + z M₀ | P W J_c / (P+2z) W J_c + z² M₀ |

The IR subtraction is minimal MS-bar (Becher–Neubert Z) with the same α_s⁽⁵⁾(μ). The n_l parts of Z are colour diagonal: Z₁[n_l] = c/ε for gg and 0 for q q̄, and Z₂[n_l²] − Z₁[n_l]² = 0. The hard amplitudes are therefore:

- q q̄: H₁ = (P+z)M₀ and H₂ = (P+z)²M₀, the renormalized amplitudes, which are already finite.
- gg: H₁ = W J_c and H₂ = (P+z) W J_c.

The project's IR operator (`gluon_flavour_components`, monomial `nl2`) reproduces the poles of 2⟨M₀|M₂⟩ to 5×10⁻²⁰ of the Born.

## Files (all new)

| Path | Role |
|---|---|
| `src/two_loop/double_polarization/light_squared_double_virtual.rs` | `LightSquaredDoubleVirtual::{prepare,qqbar,gg}`. Builds L from the same fitted weights and the same bubble as `LightSquaredProjection`, and returns M₂ from that projection. It verifies that the M₂ weights equal the product of its one-loop factors (difference exactly 0) and that the spin sums agree. It returns bare, renormalized and hard pieces in HV and CDR, error bounds and per-helicity rows. Registered by one `pub mod` line in `double_polarization.rs`. |
| `examples/light_squared_double_virtual.rs` | Driver. Reads the momenta, m_t, m_H and μ² of each event from the one_loop_squared fixtures. Evolves the archived RustFlow bubble (x = 63/4), checks it against the analytic bubble, checks the gg poles against the IR operator, and times every stage. |
| `fixtures/native_double_virtual.json.gz` | Native export (28 KB, `gzip -n`). Two runs gave byte-identical output. |
| `fixtures/summary.json` | Deterministic results table for HV and CDR, with the bare, renormalized and hard schemes, the (α_s/4π)² coefficient and the n_l = 5 contribution. |
| `fixtures/manifest.json` | SHA-256 of the fixtures and of every input. Also the generator revision and hashes of the uncommitted sources. |
| `fixtures/timings.json` | Measured costs (not hashed). |
| `check_double_virtual.py` | Independent route and 114 checks using the repository fixtures. The later 500 GeV transport supplies four additional comparisons when available. Uses only the standard library. |
| `test_double_virtual.py` | 10 unittest cases, including negative controls. |
| `regenerate.sh` | Rebuilds the export, rechecks it and compares it with the fixture byte for byte (exit 3 on a difference). |

## Reproduce

```sh
python -B light_squared_double_virtual/check_double_virtual.py          # ~0.1 s
python -B -m unittest discover -s light_squared_double_virtual -p 'test_double_virtual.py' -v   # ~1.3 s
light_squared_double_virtual/regenerate.sh OUT_DIR    # cargo build (~85 s incremental) + run (0.23 s)
```

No Symbolica permit is needed. `CARGO_BUILD_BUILD_DIR` is left as exported, and `CARGO_TARGET_DIR` is honoured. Keep `OUT_DIR` outside `target/`.

## Conventions (identical for both pieces)

- **Couplings.** g_s = 1 and a unit Htt vertex (y_t/√2 = 1), matching ONE_LOOP_SQUARED. The Born sums are equal to all printed digits.
- **Measure.** 1/(16π²) and S_ε = (4π)^ε e^{−εγ_E} per loop, with μ^{2ε} per loop. Values are in GeV⁻², unaveraged and spin/colour summed.
  - Multiply by (16π²)² for the coefficient of (α_s/4π)² with the Born couplings stripped.
  - Multiply by 25 for n_l = 5.
  - The raw RustFlow scalar uses d^Dk/(iπ^{D/2}). The bare amplitudes here multiply it by exp[ε(γ_E + ln(μ²/mₜ²))] per loop. At fixed μ, the bare order-two series here therefore equals e^{2εγ_E} times the bare series in the raw convention. The conversion acts on the Laurent series before extracting its finite coefficient. [Bubble and weight definitions](../benchmarks/two-loop-light-squared.md)
- **Renormalized.** MS-bar α_s⁽⁵⁾(μ) with the top decoupled. Top mass, Yukawa and external residue are on shell.
  - The n_l² coefficient is identical in the 6-flavour coupling, because every matching term carries n_h (argument in `benchmarks/two-loop-light-squared.md`).
  - For |M₁|² this holds because d₁ ∝ n_h.
- **External states.** HV (four-dimensional helicities) and CDR (`evanescent_spin_states`).
  - The CDR gluon overlaps are polynomials of degree 2 in ε. For q q̄ the polynomial is linear. These are the same inputs as `LightSquaredProjection`, and its validator checked them with Clifford traces.
- **Conjugation.** Coefficientwise at real ε on the +i0 sheet. The physical term is Re of the complex 2⟨M₀|M₂⟩, which is also exported.
- **Events.**
  - archived 500 GeV: m_t = 173.3 GeV and μ = 1 GeV.
  - authors' 1 TeV (Buccioni et al.): m_t = μ = 175 GeV.

## Results (HV, per n_l², native GeV⁻²)

Columns are ε⁻³, ε⁻², ε⁻¹, ε⁰. The ε⁻⁴ coefficient vanishes everywhere. Entries printed as 0 are below 10⁻¹⁴⁰ (round-off of an exact zero).

| Event | Channel | Scheme | Piece | ε⁻³ | ε⁻² | ε⁻¹ | ε⁰ |
|---|---|---|---|---:|---:|---:|---:|
| 500 GeV | q q̄ | bare | 2Re⟨M₀\|M₂⟩ | 0 | 5.538413376e-8 | −1.192148965e-6 | 1.183698763e-5 |
| | | | \|M₁\|² | 0 | 2.769206688e-8 | −5.960744827e-7 | 6.465113306e-6 |
| | | | **sum** | 0 | 8.307620063e-8 | −1.788223448e-6 | 1.830210094e-5 |
| | | renormalized = hard | 2Re⟨M₀\|M₂⟩ | 0 | 0 | 0 | 5.868661654e-6 |
| | | | \|M₁\|² | 0 | 0 | 0 | 3.480950317e-6 |
| | | | **sum** | 0 | 0 | 0 | 9.349611971e-6 |
| 500 GeV | gg | bare | 2Re⟨M₀\|M₂⟩ | 0 | 0 | 1.098578699e-8 | −2.144985793e-7 |
| | | | \|M₁\|² | 0 | 0 | 0 | 2.046666156e-8 |
| | | | **sum** | 0 | 0 | 1.098578699e-8 | −1.940319177e-7 |
| | | renormalized | 2Re⟨M₀\|M₂⟩ | 0 | 9.785026749e-8 | −1.098578699e-8 | −2.197157398e-8 |
| | | | \|M₁\|² | 0 | 4.892513374e-8 | −1.098578699e-8 | 1.167301642e-7 |
| | | | **sum** | 0 | 1.467754012e-7 | −2.197157398e-8 | 9.475859022e-8 |
| | | hard | 2Re⟨H₀\|H₂⟩ | 0 | 0 | 0 | −1.182350766e-7 |
| | | | \|H₁\|² | 0 | 0 | 0 | 2.046666156e-8 |
| | | | **sum** | 0 | 0 | 0 | −9.776841507e-8 |
| 1 TeV | q q̄ | bare | 2Re⟨M₀\|M₂⟩ | 0 | 3.049403075e-9 | −1.109538692e-8 | −3.451984542e-8 |
| | | | \|M₁\|² | 0 | 1.524701537e-9 | −5.547693458e-9 | 1.283647930e-8 |
| | | | **sum** | 0 | 4.574104612e-9 | −1.664308037e-8 | −2.168336612e-8 |
| | | renormalized = hard | 2Re⟨M₀\|M₂⟩ | 0 | 0 | 0 | −2.000363895e-8 |
| | | | \|M₁\|² | 0 | 0 | 0 | 2.009458253e-8 |
| | | | **sum** | 0 | 0 | 0 | 9.094358533e-11 |
| 1 TeV | gg | bare | 2Re⟨M₀\|M₂⟩ | 0 | 0 | 1.333372788e-9 | −2.184789830e-9 |
| | | | \|M₁\|² | 0 | 0 | 0 | 1.302277459e-9 |
| | | | **sum** | 0 | 0 | 1.333372788e-9 | −8.825123717e-10 |
| | | renormalized | 2Re⟨M₀\|M₂⟩ | 0 | 5.805514526e-9 | −1.333372788e-9 | −2.666745576e-9 |
| | | | \|M₁\|² | 0 | 2.902757263e-9 | −1.333372788e-9 | 1.061299586e-9 |
| | | | **sum** | 0 | 8.708271790e-9 | −2.666745576e-9 | −1.605445990e-9 |
| | | hard | 2Re⟨H₀\|H₂⟩ | 0 | 0 | 0 | −2.425767703e-9 |
| | | | \|H₁\|² | 0 | 0 | 0 | 1.302277459e-9 |
| | | | **sum** | 0 | 0 | 0 | −1.123490244e-9 |

At 1 TeV the q q̄ finite sum is small because of a real cancellation. It equals c²ΣB[3(5/3 + ln μ²/s)² − π²], and at μ² = s·0.030625 this bracket is 0.059.

### Finite ε⁰ coefficient of the signed sum

The (α_s/4π)² column is native × (16π²)².

| Event | Channel | Scheme | HV, per n_l² | CDR, per n_l² | HV × (16π²)² | n_l = 5 HV | n_l = 5 HV × (16π²)² / ΣB |
|---|---|---|---:|---:|---:|---:|---:|
| 500 GeV | q q̄ | renormalized = hard | 9.349611971e-6 | 9.349611971e-6 | 2.331487241e-1 | 2.337402993e-4 | 3751.420142 |
| 500 GeV | gg | renormalized | 9.475859022e-8 | 4.010995655e-7 | 2.362969124e-3 | 2.368964755e-6 | 21.52008884 |
| 500 GeV | gg | hard | −9.776841507e-8 | −9.776841507e-8 | −2.438024306e-3 | −2.444210377e-6 | −22.20363318 |
| 1 TeV | q q̄ | renormalized = hard | 9.094358533e-11 | 9.094358533e-11 | 2.267835388e-6 | 2.273589633e-9 | 0.6627423510 |
| 1 TeV | gg | renormalized | −1.605445990e-9 | 1.286516460e-8 | −4.003456884e-5 | −4.013614974e-8 | −6.145291237 |
| 1 TeV | gg | hard | −1.123490244e-9 | −1.123490244e-9 | −2.801616985e-5 | −2.808725611e-8 | −4.300471519 |

The CDR values for every scheme and order, the bare CDR values and the ε¹ coefficients are in `fixtures/summary.json`.

## Finite Laurent coefficient, hard coefficient and coverage

- **Finite Laurent coefficient** (`bare`, `renormalized`). This is the ε⁰ coefficient of the un-subtracted series.
  - It depends on the external-state scheme: for gg at 500 GeV, HV gives 9.48e-8 and CDR gives 4.01e-7.
  - It also depends on the pole normalization (S_ε versus other measures) through the gg ε⁻² and ε⁻¹ poles.
  - In q q̄ the renormalized n_l² poles vanish identically, so the coefficient is already scheme independent there.
- **IR-subtracted hard coefficient** (`hard`). This is the ε⁰ coefficient of 2Re⟨H₀|H₂⟩ + ⟨H₁|H₁⟩ in minimal MS-bar subtraction at μ.
  - Its poles vanish (at most 10⁻¹⁶⁰ relative).
  - HV and CDR agree at ε⁰ to round-off, which is the scheme-independence check.
  - A Catani-type or other non-minimal subtraction would differ by finite n_l-dependent terms. It is not provided.
  - The hard ε¹ entries are listed but have no physical meaning.
- **Gauge-invariant coverage.** The n_l² coefficient of the flavour polynomial is a complete, gauge-invariant subset for both pieces.
  - It includes every graph with two closed massless traces. The graph audit is in `benchmarks/two-loop-light-squared-graphs.json`, and the Ward tests are in the light_squared benchmark.
  - The square ⟨L|L⟩ uses the complete one-loop n_l coefficient, and its Furry structure L₁ = −L₂ was checked in ONE_LOOP_SQUARED.
  - It does **not** cover n_l⁰, n_l¹, n_l n_h or n_h² terms.
  - It is not the total double virtual. That total at 500 GeV remains incomplete beyond ε⁻² (ONE_LOOP_SQUARED), but its n_l² part is complete through ε¹ here.

## Checks

The 114 repository checks pass in isolation. With the later 500 GeV campaign present, all 118 checks pass.

Each value is the largest scaled difference across both events. Unless a row says otherwise, the scale is c²ΣB_HV.

| Check | Separate input | Largest value | Tolerance |
|---|---|---:|---:|
| 2Re⟨M₀\|M₂⟩ (sums and every helicity) vs exact Γ-function P(ε) × exporter one-loop light amplitude L | Lanczos Γ on a Cauchy circle; LightQuarkCalculator L | 3.5e-12 | 1e-10 |
| \|M₁\|² vs Σ L†GL from the exporter colour vectors | one_loop_squared fixtures | 7.3e-13 | 1e-10 |
| \|M₁\|² vs pinned `squared_expected.json` nl2 at every complete order | ONE_LOOP_SQUARED | 6.1e-14 | 1e-10 |
| 500 GeV \|M₁\|² nl2, both schemes, ε⁻⁴…ε⁰, vs the later complete campaign `checks/native-campaign/pp-loop-squared-500gev-20261208/results/final_500gev.json`; its label must state μ² = 1 GeV² and m_t = 173.3 GeV. This check runs only when the file exists. The campaign's nl2 error bound is 0, which means unestimated. | later native campaign | 6.1e-14 | 1e-10 |
| Native L colour vectors vs exporter (scale c√ΣB; also checks that the exporter's ε⁻² entry is zero) | exporter | 2.2e-14 | 1e-10 |
| Finite-regulator product: renormalized 2Re⟨M₀\|M₂(ε)⟩ + L̄(ε)L(ε) formed from exact Γ functions at complex ε, then Laurent-extracted, vs native | exact scalars, HV overlaps | 1.1e-13 | 1e-10 |
| gg: D_ren − D_hard = (c/ε)·2V(ε) + 3c²ΣB/ε², all orders (V = 2Re⟨M₀\|L_bare⟩ from the exporter) | IR Z structure | 8.7e-15 | 1e-10 |
| gg renormalized and q q̄ bare double pole = 3c²ΣB | closed form | 1.6e-15 | 1e-10 |
| gg bare simple pole = −c V₀; lower poles vanish | closed form | 2.1e-16 | 1e-10 |
| q q̄ renormalized poles vanish; finite = c²ΣB[2Re A² + \|A\|²] and \|M₁\|²₀ = c²ΣB\|A\|², with A = 5/3 + ln(μ²/s) + iπ | closed form (generalizes the Agarwal et al. qq formula) | 6.1e-14 | 1e-10 |
| gg poles of 2⟨M₀\|M₂⟩ vs the project IR operator, nl2 monomial, HV and CDR (Rust; scale: (16π²)²ΣB) | `gluon_flavour_components` | 5.1e-20 | 1e-12 |
| Hard poles vanish; hard ε⁰ is the same in HV and CDR | | 2.9e-16 | 1e-12 |
| \|L_trunc(ε)\|² ≥ 0 at ε = ±0.05, ±0.1, ±0.2 per helicity; native coefficients equal its exact convolution; leading coefficient > 0; Im/scale | | 0 / 0 / 0 / 2.4e-14 | 0 / 1e-12 / 0 / 1e-12 |
| Single source: M₂ weights = product of the L factors; spin sums = LightSquaredProjection (Rust; tolerances 64 ulp·c² and 1e-12 c²ΣB) | | exact 0 / pass | |
| Transported bubble vs analytic Γ expansion (Rust, absolute) | | pass | 3e-12 |
| Same event: Born sums vs one_loop_squared | | 0 | 1e-13 |

**Negative controls.** `test_double_virtual.py` corrupts a copy of the export in one physical way at a time. Every corruption fails at least one physics check, not only the bookkeeping sum:

| Mutation | Failing checks |
|---|---|
| \|M₁\|² added twice | 20 |
| y_t vs y_t/√2 on one piece (factor 2) | 26 |
| Two-loop piece weighted with n_l instead of n_l² | 22 |
| L·L without conjugation | 45 |
| Extra 16π² on one piece | 26 |
| Bare and renormalized swapped | 42 |
| Phase-blind \|2⟨M₀\|M₂⟩\| used instead of Re | 16 |
| Wrong absorptive sheet (+iπ → −iπ) in the scalar route | 16 |

## Errors

- `*_errors` report estimates from the four complex error cells of the measured RustFlow bubble. See the gg hard exception below.
  - For bare and renormalized M₂ this uses LightSquaredProjection's coherent bound.
  - For ⟨L|L⟩ it uses the coherent linear term plus all quadratic terms.
  - The two are added linearly.
- The bubble cells are about 10⁻²² absolute, so every reported estimate is 10⁻²⁶ GeV⁻² or smaller, far below binary64 round-off of the projections (about 10⁻¹⁶ relative). Round-off is not included in the bounds.
- The agreement of the separate routes (≤ 3.5e-12 relative to c²ΣB) is the practical accuracy statement.

### Erratum: gg hard 2Re⟨H₀|H₂⟩ bound (prospective; published values unchanged)

- **Affected.** For `gg` only: `hard_errors.born_two_loop` (HV and CDR), the derived `hard_errors.double_virtual`, and the hard-scheme `double_virtual_hv_abs_error` in `fixtures/summary.json`.
  - The hard interference reuses the renormalized interference bound. The hard sum adds the hard square bound, and the summary reports the resulting HV estimate. With I = 2⟨M₀|J_c⟩, H₂ = M₂,ren − z L_ren and L_ren = W J_c + z M₀, the omitted complex response is −z I δW.
  - They stay published as legacy values with **no general enclosure guarantee** on the documented four-disk input.
- **Not changed.** All central values, the pole and HV/CDR checks, the bare and renormalized bounds, every `one_loop_squared` bound (hard ⟨H₁\|H₁⟩ is propagated directly) and q q̄. Existing fixtures, tests and consumers are unchanged. The central-value checks do not test this error propagation.
- **Per power,** for the copied rule when I₀ = 2⟨M₀|J_c⟩ at ε⁰ is nonzero:

  | Input domain | ε⁻⁴, ε⁻³, ε⁻² | ε⁻¹ | ε⁰ | ε¹ (formal) |
  |---|---|---|---|---|
  | independent complex disks, residue cell free about 1 | zero response | fails | fails | fails |
  | residue fixed exactly to 1 (εΓ(ε) = Γ(1+ε)) | zero response | zero response | fails | fails |

  - "Fails" means that for some radii the construction accepts, an admissible shift exceeds the copied bound for hard 2Re⟨H₀|H₂⟩ and for the hard signed sum.
  - Smallest witness: fix the residue to 1 and shift only the finite cell b₀ by ρ along Ī₀/|I₀|. The renormalized ε⁰ response vanishes identically, so the copied bound is 0. Hard 2Re⟨H₀|H₂⟩ and the hard sum both move by (c²/2)|I₀|ρ, identically in HV and CDR.
  - This is a counterexample to a general rule, not an observed miss. Nothing here states whether the legacy numbers happen to enclose the response at the two events.
- **Details.** The derivation, the exact domain, shared columns, linear and quadratic responses with the ε projector, and a corrected propagation rule are in [HARD_ERROR_ERRATUM.md](HARD_ERROR_ERRATUM.md). A synthetic exact check uses only the standard library, invented inputs and no data:

```sh
cargo run --offline --locked -j1 --manifest-path light_squared_double_virtual/erratum_algebra/Cargo.toml -- check   # exit 0
```

## Costs (`fixtures/timings.json`, one thread, loaded shared node, median warm calls)

| Stage | 500 GeV | 1 TeV |
|---|---:|---:|
| Reusable construction: two fitted weight sets (`prepare`, once) | 3.27 ms | |
| Bubble source parse (once) | 0.63 ms | |
| Transport: causal bubble evolution to s₁₂ | 0.10 µs | 0.12 µs |
| Born construction, both channels | 37 µs | 40 µs |
| q q̄ projection: M₂ only / M₂ + \|M₁\|² + hard + errors | 29 µs / 121 µs | 31 µs / 132 µs |
| gg projection: M₂ only / full | 72 µs / 193 µs | 76 µs / 217 µs |
| End to end from momenta, both channels | 0.38 ms | 0.38 ms |
| Whole driver process, including 200-fold timing loops and the IR operator | 0.23 s | |
| `cargo build --release --example` (incremental, library rebuilt) | 85 s | |
| Python checks / unittest | 0.12 s / 1.3 s | |

## Not supported (explicit)

- **Excluded channels and terms.**
  - q g has no double virtual. b-quark Yukawa is excluded.
  - n_l⁰, n_l¹ and n_h-dependent terms are not computed here, so the full double virtual at n_l = 5 is not available.
- **Schemes.**
  - FDH/DRED external or internal schemes are not provided.
  - Catani or other non-minimal IR subtraction is not provided.
  - No initial-state average is applied: divide by 36 (q q̄) or 256 (gg).
- **Inputs.**
  - Only the two events above have fixtures. The API accepts any physical momenta and μ. The light_squared benchmark covers 15 further events for M₂.
- **Independent checks.**
  - CDR |M₁|² has no external reference. It is checked only through hard-function HV/CDR equality and the shared, previously Clifford-validated CDR overlaps.
  - The one_loop_squared exporter and this module share the Born spinor code (`GgBorn`/`QqBorn`). The independent pieces are the one-loop light amplitude (LightQuarkCalculator versus fitted dimension weights) and the exact Γ-function scalars.
