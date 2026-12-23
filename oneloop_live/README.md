# oneloop_live

One-loop amplitudes for `q qbar -> t tbar H` and `g g -> t tbar H` at any physical event.
Nothing is stored: diagrams, colour factors, numerators, tensor reduction and scalar integrals are all computed when called.

**Status: under review. No number of this program is an approved physical result.**

## Use

    cargo build --release --locked
    target/release/oneloop-live < request.json > result.json
    target/release/oneloop-live --table < request.json

The request is that of the `full_virtual` contribution:

    {"channel":"gg","contribution":"full_virtual","top_mass":173.3,"higgs_mass":125.0,"mu_squared":30032.89,
     "n_light":5,"last_epsilon_power":1,"points":[[[E,px,py,pz], ... five momenta ...]]}

* `points`: beams incoming, then top, antitop, Higgs outgoing, any frame. `top_mass`, `higgs_mass`, `mu_squared` are free.
* `last_epsilon_power`: up to 1. Entries that only concern stored integrals (`anchor`, caches, digits) are accepted and ignored.
* `n_light`: 0 to 5 massless flavours in the loops and in the running of alpha_s.
* `--fine`: 256-bit numbers from the start. `--summed`: without the single helicities.
* `--no-relations`: skips the exact relations below. The output then says `"relations_checked":false`, the table `SWITCHED OFF`.
* Exit code 0: all events done. 3: at least one refused, its object has `"status":"refused"` and a reason. 2: bad request, nothing written.

In Rust: `oneloop_live::api::evaluate(&Request) -> Result<OneLoop, Refusal>`.

## What comes out

Per helicity, order in e (from e^-2) and colour structure: `bare`, `renormalized`, `hard` (renormalised minus infrared poles),
`light_bare`, `light_renormalized` (loops of one light flavour; `n_light` of them are contained in the first three), each with two absolute errors: `..._abs_error` for the
numerics at exactly the given event, `..._input_error` for the rounding of the given momenta;
`..._interference` = 2 < Born | amplitude > per helicity and summed.

The names are those of the release. `master_abs_error` and `colour_master_abs_error` hold the complete numerical error of the renormalised part;
the two roundoff estimates of the release are contained in it, `..._input_error` takes the place of its numerator sensitivity,
and its preparation record has no meaning without stored integrals.
`diagnostics` gives the number of bits, why more bits were needed, and the miss of every exact relation.

Conventions: factor 1/(16 pi^2) included, g_s = y_t/sqrt2 = 1, units of the input (GeV), MS-bar measure
(4 pi)^e exp(-gamma e) taken out, helicity states in four dimensions ('t Hooft-Veltman), no averages.
On-shell top mass, field and Yukawa coupling; alpha_s with `n_light` active flavours and decoupled top.
Colour bases: `T^a_ji T^a_kl`, `delta_ji delta_kl` for q qbar; `T^a T^b`, `T^b T^a`, `delta^ab` for g g.
MadLoop's finite part is ours plus pi^2/12 times the 1/e^2 pole.
The *bare* g g part depends on the gauge of the gluon polarisations, therefore on the frame; renormalised and hard parts do not.

## When there is no number

* the input is not an event (mass shells, conservation, energies), or not finite;
* a determinant vanishes: all momenta in one plane with the beams, or exactly at a threshold;
* two complete evaluations differ by more than 1e-13 of the largest amplitude (`--fine`: 1e-25). They use another frame, reference line and
  path for the integrals. Double-double numbers come first, then 256 bits, then refusal;
* the 1/e^2 and 1/e poles miss the known infrared structure by more than the same limit;
* one of the exact relations is violated by more than the same limit.

## Exact relations in every run

Poles do not see mistakes in finite parts, and two evaluations of the same diagrams share their mistakes. Therefore every run also tests
statements that are exact at every order (`src/checks.rs`, derivations there):

| name | channel | statement |
|---|---|---|
| `ward_gluon_1`, `ward_gluon_2` | gg | the renormalised amplitude vanishes when a gluon polarisation is replaced by its momentum |
| `longitudinal_loop_gluons` | qqbar | a longitudinal term in the propagators of the loop gluons drops out of the sum (independence of the gauge parameter) |
| `light_loop` | qqbar | massless quark loops against their closed form |
| `gluon_dimension` | both | four instead of 4-2e gluon components change the finite part by a known multiple of tree and mass insertion |
| `integrals_in_6_dimensions` | both | all scalar integrals, solved a second time directly in 6-2e dimensions |
| `quark_bubbles`, `top_triangle` | both | closed quark loops against a reduction by hand |
| `top_counterterms` | both | mass, field and coupling counterterms against one-point and two-point integrals |

What none of them can see: a common factor of tree and loop (coupling, overall normalisation), several mistakes that compensate each other,
wrong names of outputs, a wrong sum over helicities or colours, and the finite part of the renormalisation as it is put together:
the relations test each counterterm at a fixed scale, not its weight in the renormalised amplitude, not the finite logarithms of `mu_squared`, not the
number of light flavours in finite parts. The constants of the measure, exp(gamma e) Gamma(1+e), are tested only in part.
The tests compare with MadLoop, stored amplitudes, two scales and an independent tree for that.

## Errors

`..._abs_error` is ten times the difference of the two evaluations plus the largest difference of the block, the pole rest and the last bit
of a double. It grows by itself where the reduction becomes unstable. `..._input_error`: the event is evaluated twice more with every
momentum component moved by half a unit in the last place (or by the amount the input misses its mass shells, if larger); the entry is
three times the largest change. It is an estimate, not a bound, and near an edge of phase space it is much larger than the numerical error.
Neither covers a mistake in the formulas.

## Files

| | |
|---|---|
| `src/diagrams.rs` | list of diagrams from ordered currents, colour factors as fractions |
| `src/numerators.rs` | numerators as polynomials in the loop momentum, all helicities |
| `src/tensors.rs` | tensor integrals as numbers |
| `src/scalars.rs` | all scalar integrals in one common system along the imaginary mass axis |
| `src/amplitude.rs` | sum, counterterms, infrared poles |
| `src/checks.rs` | exact relations |
| `src/api.rs`, `src/bin/oneloop-live.rs`, `src/output.rs`, `src/json.rs` | the call, the program, JSON |
| `src/num.rs`, `src/fl.rs`, `src/poly.rs`, `src/kinematics.rs` | number types, polynomials, events and wavefunctions |
| `tests/reference.rs` | MadLoop tables and stored amplitudes, all helicities |
| `tests/properties.rs` | Ward identity, exchange of gluons, of top and antitop, frames, units, scale, planted faults |
| `tests/program.rs` | exit codes, fields, bad requests |
| `tests/release_test.sh`, `tests/release/` | clean copy, build, one new event per channel, impossible events |
| `examples/exact_relations.rs`, `examples/theory/` | tree and poles from a second calculation; miss over stated error at 13 events |
| `examples/faults.rs` | plants one mistake at a time and shows which test sees it |
| `examples/stress.rs` | 118 difficult events per channel against 256 bits and moved input |
| `tests/data/reference.txt` | collected by `tools/collect_reference.py` from `benchmarks/` and `one_loop_squared/fixtures/` |

    cargo test --release -- --nocapture
    bash tests/release_test.sh              # needs only cargo; an empty directory may be given

## Dependencies

None outside the Rust standard library (MIT or Apache-2.0). The repository has no licence file; this directory adds none. Wavefunction phases follow HELAS/MadGraph as in HEPKit; no code is taken from there.
A build for the machine at hand is faster: `RUSTFLAGS="-C target-cpu=x86-64-v3"` (fused multiply-add).
Without it the program gives the same digits, more slowly.
