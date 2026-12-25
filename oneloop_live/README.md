# oneloop_live

One-loop amplitudes for `q qbar -> t tbar H` and `g g -> t tbar H` at a physical event chosen by the user. Refused: events with all momenta exactly in one plane with the beams, events exactly at a threshold, and events so close to such a point that the checks fail ([when there is no number](#when-there-is-no-number)). An event that is plane only up to the rounding of its momenta, for example one turned about the beam, is calculated in the quark channel.
Nothing is stored: diagrams, colour factors, numerators, tensor reduction and scalar integrals are all computed when called.

**Status: under review. No number of this program is an approved physical result.**

## Use

    cargo build --release --locked
    target/release/oneloop-live < request.json > result.json
    target/release/oneloop-live --table < request.json

The request is that of the `full_virtual` contribution:

    {"channel":"gg","contribution":"full_virtual","top_mass":173.3,"higgs_mass":125.0,"mu_squared":30032.89,
     "n_light":5,"last_epsilon_power":1,"points":[[[E,px,py,pz], ... five momenta ...]]}

* `points`: beams incoming, then top, antitop, Higgs outgoing, any frame; in the form `{"momenta":[...]}` a point can have no other entry. `top_mass`, `higgs_mass`, `mu_squared` are free.
* `last_epsilon_power`: up to 1, with `digits` up to 2. Entries that only concern stored integrals (`anchor`, caches, `source_digits`) are accepted and ignored by `full_virtual`.
* `n_light`: 0 to 5 massless flavours in the loops and in the running of alpha_s.
* `--fine`: 256-bit numbers from the start. `--summed`: without the single helicities.
* `--no-relations`: skips the exact relations below. The output then says `"relations_checked":false`, the table `SWITCHED OFF`.
* Exit code 0: all events done. 3: at least one refused, its object has `"status":"refused"` and a reason. 4: digits asked for not reached. 2: bad request, nothing written.

In Rust: `oneloop_live::api::evaluate(&Request) -> Result<OneLoop, Refusal>`.

## A chosen number of correct digits

    oneloop-live --digits 30 < request.json > result.json      # or "digits":30 in the request, also for pp_tth
    oneloop-live event-line --decimals 60 < request.json       # momenta -> NL1v1 line
    pp_tth.full_virtual("gg", momenta, "173.3", 125, "30625", last_epsilon_power=2, digits=30)["digits"]

* `digits` = N, 1 to 130. A `full_virtual` request without it is answered as before, byte for byte except for the time. The two contributions below take N = 16 if it is missing.
* Momenta, masses and scale can be decimal strings or fractions of any length (`"173.3"` is 1733/10). A JSON number is the double it stands for.
  A point can also be an event line `NL1v1` (masses beside it). [EVENT_RULE.md](EVENT_RULE.md) says how momenta become one exact event.
* `last_epsilon_power` can be 2. Two more contributions, both through e^0: `one_loop_squared` (<M1|M1>: `bare`, `renormalized`, `hard`)
  and `light_squared_double_virtual` (coefficient of n_l^2: `born_two_loop`, `one_loop_squared` and their sum `double_virtual`; 't Hooft-Veltman only).
* The object `digits` of the answer holds the event used, its line, `reached_digits`, `limited_by`, and every number as a string with `error`,
  `input_error`, `requested_digits`, `reached_digits`. Strings end two digits after the error. The doubles stay beside them.

**What N means.** Stated error at most 10^-N of the number: for sums over helicities and colours of the number itself (the imaginary part: of the modulus),
for single helicities and colours of the largest entry of the same quantity and order. Zeros by theory are marked as such.
If N is not reached after at most two longer number types (504 bits is the last), `status` is `digits_not_reached`, `limited_by` names the part, and the exit code is 4.
These are digits of numerical convergence for the event printed in the answer, not a proof of the formulas.
Momenta given as doubles fix the event you mean only to about 16 digits, or 13 if they violate conservation by 1e-13: `input_error` is the effect. For N digits
of your own event write momenta with N digits and more as strings. JSON numbers with more than 17 digits are refused, not rounded.

**How.** N chooses the number type: 104 bits up to N = 23, 250 up to 62, 376 up to 100, 504 up to 130. Three evaluations: the value; the same type in another
frame, with another reference line, path and constants from series; a longer type on a third path. The error is ten times the largest difference plus ten times
what is left of poles that must cancel, ten times the worst exact relation, and the last bits. Added relations: constants against series, external states
(normalisation, orthogonality), used event against printed event, light polarisation against its closed form.
pi, zeta(3), zeta(5) have 86, 80, 77 decimals up to 250 bits and 250 decimals beyond; `tests/digits.rs` compares each with a series.

| CPU seconds, through e^1 | N = 16 | 20 | 30 | 50 to 60 | 100 | 130 |
|---|---|---|---|---|---|---|
| qqbar, normal events | 1.0 to 2.3 | 1.0 to 2.4 | 3.9 to 8.3 | 3.6 to 6.6 | 13 | 22 |
| qqbar, near an edge | 1.5 to 21 | 1.4 to 21 | 5.2 to 17 | 5.1 to 50 | | |
| gg, normal events | 5.1 to 6.9 | 4.6 to 6.8 | 14 to 22 | 12 to 20 | 30 | 64 |
| gg, near an edge | 5.2 to 58 | 5.1 to 59 | 18 to 39 | 18 to 139 | | |

Measured at a few events, partly on a busy computer; other events and computers can need more. N = 100 and 130: one event per channel.

**Limits.** Near an edge of phase space digits are lost; then a longer type follows by itself and the run takes longer. `input_error` is an estimate from two
moved events; masses and scale count as exact. Events in a plane with the beams or at a threshold are refused as before. The older route with an anchor (`src/kinematics.rs` of the repository) uses the
momenta without this rule: the two routes stand at events that differ at the level of 1e-16.

### Two-loop poles, light poles, Born and one-loop poles with `digits`

    pp_tth.full_gluon_poles(momenta, "173.3", 125, "30625", digits=30)["digits"]["sums"]["two_loop_poles"]    # e^-4 to e^-1

| contribution (N = 1 to 130, any event) | quantities in `sums` and per helicity |
|---|---|
| `full_gluon_poles` (gg, n_light 5) | `two_loop_poles`, `two_loop_poles_of_the_tree` (without the one-loop hard part); 't Hooft-Veltman, 2 < M0 \| M2 > in (alpha_s/4 pi)^2 |
| `two_loop_light_poles` | `light_poles` (e^-3 to e^-1, linear in n_light), gg also `light_poles_without_pure_one_loop` |
| `born_and_poles` | `born_charges_12` ..., `infrared_poles`, `ultraviolet_counterterm` (through e^2) |
| `light_quark` | `light_bare`, `light_renormalized` (`last_epsilon_power` up to 2, the default) |

Python: `digits=` in the functions of the same name, `light_quark` through `with_digits`. Every run computes the one-loop amplitude too, so also the two
smaller contributions take seconds and refuse the same events. Added relations at every event: the one-loop soft matrix against the infrared poles of the one-loop
program, Gamma1 (gg) and the matrices in two colour bases with two polylogarithms, exchange of the gluons, first and second power of n_light, a second scale from the running.
No relation sees a common change of the constants of the anomalous dimensions, for instance of the two-loop cusp at place 25: only the unit test `constants_of_the_literature` does.

**Not available with `digits`, and refused:** `tree_poles_only`, `one_loop_hard`, `cdr_hard_epsilon_one`, `native_cdr` (CDR needs parts of the older route), and `anchor` with its options.
The message names the entry, except for `one_loop_hard` and `cdr_hard_epsilon_one` at a point of a request to the program: there it only says that five momenta are expected
(`anchor`: stored integrals in double precision: `FullVirtualCalculator`, `LightQuarkCalculator`; `full_virtual` ignores them as before). The full two-loop poles of the quark channel are not in the program; its two-loop part with one
light loop is separate; other two-loop finite parts exist only at stored events.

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
| `src/digits.rs`, `src/ask.rs`, `src/point.rs` | the call with `digits`, its JSON, decimal input and the event line |
| `src/poles.rs` | anomalous dimensions, two-loop poles and light poles, each in two forms |
| `src/num.rs`, `src/fl.rs`, `src/poly.rs`, `src/kinematics.rs` | number types, polynomials, events and wavefunctions |
| `tests/reference.rs` | MadLoop tables and stored amplitudes, all helicities |
| `tests/properties.rs` | Ward identity, exchange of gluons, of top and antitop, frames, units, scale, planted faults |
| `tests/digits.rs` | digits: constants, planted cuts to double precision, frames, 40 against 17 digits of input, squares against each other |
| `tests/poles.rs` | poles with digits: planted cuts, wrong sign of the three-parton term, exchange of the gluons, second scale, contributions against each other |
| `examples/edge_events.rs` | events with two tops nearly at rest to each other, or with a chosen mass of the pair |
| `examples/digits_compare.rs`, `examples/stored_squares.rs` | two answers with `digits` number by number; stored amplitudes through e^2 and stored squares |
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
