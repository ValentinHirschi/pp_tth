# One-loop QCD for top-pair plus Higgs production

This project computes helicity amplitudes for the partonic reactions q q̄ → t t̄ H and gg → t t̄ H. The native library provides the Born amplitude, the complex infrared poles of the complete one-loop virtual, the on-shell/MS-bar ultraviolet counterterms, and the closed massless-quark contribution through ε². Assembly of the remaining finite one-loop contributions is in progress.

The native calculation uses Rust, HEPKit, Symbolica, RustRed and RustFlow. The [reduction workspace](reduction/README.md) reconstructs rational coefficients over prime fields. It builds separately against the RustRed revision with the pointwise finite-field solver. The runtime embeds the reconstructed maps, prepares a common scalar boundary using auxiliary-mass flow, transports it in the physical invariants, and uses its Laurent coefficients for every external helicity. The [MadLoop tables](benchmarks/oracle/README.md) provide independent reference values.

## Evaluate a physical point

Supply five positive-energy four-momenta in GeV in the order beam 1, beam 2, top, antitop, Higgs. Each vector is `[E,px,py,pz]`. For quark annihilation, put the quark first. The examples use unit strong and Higgs–top vertex couplings. Results sum over colour without averaging the incoming states. Divide the spin sum by 36 for quarks or 256 for gluons to obtain the unpolarized initial-state average.

The example below uses the 500 GeV reference point. Run `cargo run --release --locked --bin pp_tth < point.json` to get its Born, infrared poles and ultraviolet shifts. The output is a JSON array with one result per point, in input order.

```json
{
  "channel": "gg",
  "contribution": "born_and_poles",
  "top_mass": 173.3,
  "higgs_mass": 125,
  "mu_squared": 1,
  "n_light": 5,
  "points": [[
    [250, 0, 0, 250],
    [250, 0, 0, -250],
    [175.234269769833389, -4.43322667665581527, -23.7759465758058113, 9.44511341512341573],
    [181.811355022263882, -35.1209105970476330, -0.0825822378343623598, 42.2964967111916081],
    [142.954375207902785, 39.5541372737034393, 23.8585288136401701, -51.7416101263150097]
  ]]
}
```

Use `"channel": "qqbar"` for quark annihilation. The `born_and_poles` result includes the full signed complex interferences 2⟨M₀|M₁⟩ at ε⁻² and ε⁻¹, along with the UV additions through ε². The coupling uses nₗ active light flavours with the top decoupled. The heavy mass, residue and Yukawa coupling use the on-shell scheme. The finite UV addition is only one part of the finite virtual amplitude.

Set `"contribution": "light_quark"` to evaluate the loop diagrams containing a closed massless flavour, including the real and absorptive parts. The returned ε powers run from −2 to +2 and include the loop factor 1/(16π²). Set `n_light` to 1 for a per-flavour result. The RustFlow boundary at `s_hat/mt² = 16` is shared across the batch. Add `"boundary_cache": "checks/boundaries"` to keep its verified coefficients and uncertainties across invocations. The cache identity includes the differential system, master order, loop normalization, physical sheet and exact anchor coordinate. Per-point timing separates the Born calculation, path setup, transport and projection.

## Python

From the checkout, run `python -m pip install ./python` to build the PyO3 extension. Python calls the same Rust entry points and accepts the same momenta. The following calls take the first entry of the example’s `points` array as `momenta`.

```python
import pp_tth

poles = pp_tth.born_and_poles("gg", momenta, 173.3, 125.0, 1.0, 5)
calc = pp_tth.LightQuarkCalculator(boundary_cache="checks/boundaries")
quark = calc.evaluate(momenta, 173.3, 125.0, 1.0, 1, channel="qqbar")
gluon = calc.evaluate(momenta, 173.3, 125.0, 1.0, 1, channel="gg")
```

The [scouting report](SCOUTING.md) records graph-count conventions and published comparisons. The [performance report](ONE_LOOP_PERFORMANCE.md) documents the earlier graph-by-graph calculation and the H+jet transport controls.

## Complete-channel calculation

The generated gluon channel has 87 scalar corners after local IBP reduction. Five additional identities between different routed sectors reduce that to **82 ordered masters**. Quark annihilation has **33**. These ranks include all pinches in the labelled one-loop graph inventory. The complete signed numerator targets from 203 labelled diagrams were cross-checked by independent modular reductions. [Master counting and timings](benchmarks/master-bank.json) · [Numerator targets and validation](benchmarks/numerator-projection.md)

The full-amplitude validation executable compiles the spin and colour contractions, reduces their weights to that common basis, prepares a causal AMF anchor, and transports it to a nearby physical point. It compares the signed bare and renormalized interferences with MadLoop through the finite term. To run the quark channel on the two 500 GeV reference events, use `cargo run --release --locked --example full_virtual -- qqbar checks/full-qqbar-bank 0 12`. The last two arguments select the highest output power of ε and the requested source precision in decimal digits. The first evaluation may require additional master orders when the reduction weights contain poles.
