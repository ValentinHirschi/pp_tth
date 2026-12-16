# One-loop hard cross term at 1 TeV (light-flavour coefficient)

This package contains the minimal Becher–Neubert one-loop × one-loop hard cross term

C(μ) = Σ_h 2 Re ⟨A_h | G | L_h⟩ at ε⁰, with A = M_ren − 5 L_ren and L = L_ren,

for the authors' 1 TeV event. It is the coefficient of n_l¹ in the hard one-loop squared term. It is a new contraction of the stored one-loop colour/helicity vectors in `one_loop_squared/fixtures/`. No new amplitudes, integrals, graphs or generator runs are involved. The result depends on those fixtures.

## Results (GeV⁻², authors 1 TeV event)

| channel | scale | C | quoted absolute error |
|---|---|---|---|
| q q̄ | μ² = 30625 GeV² (fixture scale) | −1.9998443660320712e−7 | 3.44e−17 |
| g g | μ² = 30625 GeV² (fixture scale) | −1.2272131806014235e−8 | 3.65e−15 |
| q q̄ | μ² = 1 GeV² (analytic transport) | −1.8782782664821395e−5 | 3.86e−16 |
| g g | μ² = 1 GeV² (analytic transport) | +1.0270335840519559e−6 | 1.29e−14 |

These digits are for replay. The verifier recomputes them and compares them with `targets.json` and with the shipped tables in `results/`.

**Event.** We use the stored binary64 point as stored: m_t = 175.00000000000017, m_H = 124.99999999999946 and beam energy 500.00000000000006 GeV. The fixture scale is μ² = 30625 GeV² exactly, which is not bitwise equal to m_t². The value 175 GeV is the nominal label only.

**Conventions.**
- The scheme is HV, with MS-bar α_s^(5)(μ), the top decoupled, and on-shell top mass, Yukawa coupling and residues.
- g_s = 1 and y_t/√2 = 1.
- The factor (16π²)⁻² is included. Multiply by (16π²)² to get the (α_s/4π)² coefficient.
- Spins and colours are summed over the 16 helicities. There is no initial-state average.
- There is one light flavour and no factor n_l = 5. Channels are never added.

**Scales.**
- The fixture scale is the native evaluation.
- μ² = 1 GeV² is not a native evaluation. It is an exact analytic (μ²)^ε translation of the same amplitudes. The fixed MS-bar poles z_A = −11·LOOP·B and z_L = +2/3·LOOP·B are removed in both channels, the series is multiplied by exp(ε ℓ), and the poles are restored.

**Contained subset.** The published n_l n_h mixed hard cross term (`mixed_light_heavy_double_virtual`) is already inside C exactly once: +1.3428915337272009e−8 (q q̄) and −5.70821702660174e−9 (g g) at the fixture scale. Do not add it again. The n_h⁰ remainder (C minus this subset) is not provided, because no bound covering the subtraction has been established.

**Calibration.** We ran the same binary on the archived 500 GeV fixture (m_t = 173.3, μ² = 1 GeV², transported to μ² = m_t²). It reproduces the released `benchmarks/nl1-archived500-double-virtual` values within 2e−20 absolute (gate: 1e−11 relative). Its error envelopes reproduce the released modelled uncertainties. This calibrates the implementation. It is not an independent measurement at 1 TeV.

## Method

- **R1:** direct interference of the ε⁰ hard vectors.
- **R2:** the published full-order UV-renormalized square S_ren,nl1[ε⁰] (`squared_expected.json`) minus the explicit Becher–Neubert pole-operator terms 2Re[⟨Z_c,−2 B|G|L₂⟩ + ⟨Z_c,−1 B|G|L₁⟩ + ⟨A₁|G|Z_l,−1 B⟩].
- **R2b:** the same as R2, but using this package's own full-order square.

The Γ₀ colour matrix uses:
- +iπ for the incoming timelike log;
- −4(β − iπ) coth β for the massive pair;
- real crossed logs log(m_t μ / 2 p_i·p_j);
- Γ′/4 = −2 C_initial, and +2/3 for the gluon light pole.

R1 and R2 test the assembly. They share the stored finite colour vectors, so they do not test those vectors' own errors.

**Arithmetic.** All arithmetic uses Symbolica/Numerica types at the revision pinned in `Cargo.lock`. binary64 inputs enter as exact 256-bit `RealBall` values.
- `+ − × ÷ √` are certified enclosures with directed rounding.
- log, exp, acosh and tanh use monotone endpoint evaluation (correctly rounded endpoints, not outward rounded).
- π is a rounded-value ball.

**Colour.** Explicit SU(3) generator tensors are built in complex balls. Correlators and the Gram matrix are reconstructed as Symbolica `Rational`s (denominator ≤ 1000, contained in a ball narrower than 1e−60). Exact identities are then checked: the Gram matrix equals the stored basis Gram, Σ_j T_i·T_j = 0, the Casimirs hold, and G·K is symmetric.

The package uses no other numerical library directly, no Python and no external solver.

## Errors

The quoted error is the upper bound of a linear (triangle) envelope of the fixture's modelled errors, plus the ball radius, rounded up to 3 digits. The envelope includes:
- for M: scalar-fit, projection and numerator-sensitivity components;
- for the light part: reported error × scale × mask, plus 16 binary64 ulp;
- products, including the bilinear term.

It is conditional on the fixture error models. It is not a standard deviation. It contains no budget for:
- fit-model bias;
- the numerator model;
- the exact-versus-binary64 chart offset;
- Born or kinematics roundoff upstream.

At μ² = 1 GeV², the errors are transported with |ℓ|^j/j!. The g g R2 envelope (~2.3e−11) is dominated by the published error on the square.

## Gates enforced by `verify.sh` (fail-closed)

- **Pins:** SHA-256 of the six inputs (`INPUTS.sha256`) and of every package file (`MANIFEST.sha256`).
- **Binding:**
  - point label, bit-exact kinematics, colour basis strings and ε powers (−2…2);
  - fixtures complete through ε², and 16 unique helicities in canonical order;
  - dimensions, finiteness, and nonnegative errors.
- **Null policy:** a null light error is accepted only at g g ε⁻², and only where every light coefficient is exactly zero.
- **Colour:** conservation, closure and imaginary parts below 1e−60, plus the exact identities above.
- **Pole cancellation:** per helicity, relative residual ≤ 1e−6 at both scales.
- **Light pole structure:** L_ren − L_bare is the pure pole (2/3)·LOOP·B/ε.
- **Own square vs published:** own S agrees with published S to 1e−12 relative. The published S and its error are required.
- **Route agreement:** |R1 − R2| ≤ env(R2), and |R1 − R2b| ≤ env(R2b) at both scales.
- **Missing orders:** dropping any structurally nonzero pole term is detected. The q q̄ A₁ term is exactly zero.
- **Injected mutations,** each detected beyond the envelope:
  - no conjugation;
  - identity Gram;
  - A = M;
  - input light sign flip;
  - n_l = 4 in A.

  Zero-Born rows contribute exactly 0.
- **Scale closure:** transporting by ℓ and then by −ℓ encloses the inputs.
- **Calibration:** see above.
- **Mixed subset reference:** the published value and its conditional error are required.
- **Replay:** central values within 1e−15 relative and errors within 1e−9 relative of `targets.json`. Regenerated tables must be byte-identical to `results/`.
- **Negative tests:** 15 in-memory semantic corruptions (equivalent to re-pinning mutated inputs), each of which must be rejected:
  - published square key removed, value moved, or error nulled;
  - μ² moved;
  - momentum moved;
  - helicity rows swapped;
  - basis label changed;
  - nonstructural null error;
  - negative error;
  - mixed-subset key removed or value nulled;
  - calibration reference moved;
  - target central value moved;
  - target error set to zero or enlarged.

`run.sh` only generates tables and is not a gate.

## Usage

Run from the repository root:

```
benchmarks/with-symbolica benchmarks/nl1-1tev-hard-one-loop-cross/verify.sh
```

Optionally, set `CARGO_TARGET_DIR` to keep the binary outside the package. Table generation only:

```
benchmarks/with-symbolica benchmarks/nl1-1tev-hard-one-loop-cross/build.sh
benchmarks/with-symbolica benchmarks/nl1-1tev-hard-one-loop-cross/run.sh OUTDIR
```

**Prerequisites:**
- **Rust:** Rust ≥ 1.89 (tested with 1.99.1).
- **Dependencies:** the build is offline and locked, so every crate in `Cargo.lock` must already be in the local Cargo cache. Run `cargo fetch --locked --manifest-path benchmarks/nl1-1tev-hard-one-loop-cross/Cargo.toml` once with network access. All locked package identities match the repository `Cargo.lock`.
- **Licence:** a configured Symbolica licence. The binary refuses to compute without an active licence, and no credentials are stored here. This package grants no licence.
- **Tools:** `sha256sum` (GNU coreutils) and bash.
- **File modes:** the scripts must be executable.

## Measured cost (one host, single build)

Measured with 4 pinned CPUs, `-j3` and nice 10. CPU is user+system of all waited descendants, including the meter's sampling. Peak RSS is the sampled process-tree sum.

| step | CPU | wall | peak RSS |
|---|---|---|---|
| cold build | 1026 s | 331 s | 3.3 GB |
| rebuild after a source edit | 17 s | 7 s | — |
| both events (table generation) | 6.1 s | 3.4 s | < 10 MB |

The full verifier, including the negative tests, takes seconds. No event generation is included. These figures are not throughput claims.

## Not claimed

The package does not provide:
- an independent amplitude, Ward-identity or gauge test;
- a native second-scale evaluation;
- a two-loop term, H₂, the full n_l¹ hard coefficient, the full double virtual, a cross section, or a rate;
- graph credit, or values at other events.

The g g Born-orthogonal colour direction is not tested by any independent generator. Stronger independence would come first from the committed reference tables `benchmarks/oracle/authors_madloop.csv` (q q̄ V) and `benchmarks/oracle/two_loop_gg/gg_one_loop_colour_bilinears.csv` (g g bilinears), replayed natively. A second one-loop route would come next: ninjars integrand reduction, oneloopmaster scalar masters, or TIRust tensor reduction with matched numerators, rational terms, conventions and colour export. None of these was run here.
