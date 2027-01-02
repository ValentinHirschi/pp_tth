# twoloop_live: the interfaces, version 0 (2 January 2027)

Every contribution goes the same way: **event → charts → coefficients → integrals from a stored node → lines → sum**. A new part replaces or adds one of the boxes below; the others do not notice. Until version 1 the names can change; a change is announced at the end of this page.

| box | type | file |
|---|---|---|
| event | `Event { invariants: [Rational; 5], top_mass }`, `Event::from_momenta`, `Placement` | `kinematics.rs` |
| chart | `Chart::load(folder)`, `chart.evaluate(&event, &options, &context) -> Evaluation`, `Description` (= `chart.json`) | `chart.rs` |
| coefficients | trait `CoefficientSource`, result `Coefficients`; `Recorded` is the one that exists | `coefficients.rs` |
| node | `NodeValues`: the integrals of one chart at a stored event | `integrals.rs` |
| transport | `Transport::carry(&node, &target, &eps, digits, threads, &context) -> Integrals` | `integrals.rs` |
| Laurent series | `Fit::new(eps, highest, bits)`, `eps^-4 … eps^0` from 16 values of eps | `laurent.rs` |
| all charts of an event | `calculator::evaluate(&charts, …)`, `TransportCache`: charts with the same equations, node, placement, eps and digits share one transport, across both channels | `calculator.rs` |
| line, sum | `Line`, `LineName`, `sum::sum_by(evaluations, key) -> Series`, `sum::by_part` (channel, interference or square, n_h, n_l, power of N) | `chart.rs`, `sum.rs` |
| products and insertions | `loops::Factors::load(&folders)`, `.evaluate(&event, threads, accuracy, &context) -> Evaluation`: the same lines as a chart, no node, no transport; crate `factor_live` | `loops.rs` |
| parts of other crates | `known::known(part, channel, &event, n_light, digits)`: squared one loop, `n_l^2` of both channels, light loop of the quarks; **renormalised** sums, not bare lines | `known.rs` |
| numerators of quark graphs with closed fermion loops, once | programs `twoloop-graphs`, `twoloop-factor-graphs` | `graphs.rs`, `traces.rs`, `colour.rs` |
| errors | `Error::{Kinematics, Unsupported, Accuracy, Data, Interrupted, Internal}` | `error.rs` |
| preparation, once per chart | `record::make(settings, folder)`, program `twoloop-record` | `record.rs`, `equations.rs` |

## Conventions
- Invariants `(p1+p2)², (p1−t)², (p1−t̄)², (p2−t)², (p2−t̄)²` over `m_t²`, exact fractions. `m_H/m_t = 125/173.3` is part of every record. `m_t` only sets the scale of the result; `mu = m_t`.
- `values[master][eps]` everywhere, masters in the order of `chart.json`; coefficients `values[numerator][master][eps]`, `None` = exactly zero.
- A line is `2/((16π²)² m_t²) Σ coefficient × integral`: bare, Born-projected, summed over spins and colours, not averaged, coefficient of one power of N. A factor `e^{γ eps}` per loop is taken out of the integrals, which carry no other normalisation.
- Integrals are `WORKING_BITS = 400` long, coefficients good to `COEFFICIENT_BITS = 120` relative to themselves. Errors are estimates and absolute (`f64`).

## What a replacement must keep
1. **Never a number that is known to be rough.** If a goal is missed, return an `Error`.
2. The same answer for any number of threads.
3. Ask `context.cancellation.check()` between pieces of about a second.
4. A test against `Recorded`/`carry` at two points, one of them N600: `"12", "-147/50", "-19/5", "-399/100", "-73/25"`.

## A chart folder
`chart.json` (names, masters, eps, lines, digests), `transport.record.gz`, `reduction.record.gz`, `numerator-*.bin.gz`, `node-EVENT.json.gz`. Every file but `chart.json` is compared with its BLAKE3 digest when it is read. A node of the grid is one event name that all charts have.

## Closed loops
- Quarks, one closed top loop: 23 charts (T01 to T14 with exchanges) and the package `factors-qq-top`. The charts P01 to P05 hold the same products as that package: take one of the two, never both.
- Gluons, one light loop: a light quark has the same propagator as a gluon, so these graphs are further numerators of gluon charts; the rest is the package `factors-gg-light`.
- The equations of the coefficients are written in the momenta of the chart: for a chart with `placement` other than `identity` the columns of `lines` **and** the vectors of the operators in `rows` are exchanged. Unexchanged ones give wrong numbers without an error.
- Graph numbers of different lists overlap. A line is named by graph, `heavy_loops` and `light_loops` together.
- Charts with 8 values of eps are accepted; their fit error is calibrated with products known to 30 digits.
- `twoloop-node` compares the coefficients of a chart with stored integrals, without a transport.

## Poles close to the way
RustFlow does not know the zeros of the denominators of a recorded system. `TransportReport::close_poles` says `NotTested`. Without a test the call **refuses**. The test that exists here is `Options::second_start`: the same point from another node; the call refuses if the two results differ by more than three times their errors. `TransportReport::guarded` becomes true as soon as RustFlow itself tests poles *and* growth of errors; then no second node is needed. `Options::unguarded` is for tests of the program only.

## Changes
- 0: first version.
- 0, same day, after a review: fit tested with orders 9 and 10 (values of eps in pairs: 9 tests odd orders only); `LineName` has `kind`, `heavy_loops`, `light_loops`; sums keep them apart; refusal without a guard; `Coefficients::relative_errors`, rounding counted before terms cancel; `Options::accuracy`.
- 0, same day: products and insertions (`loops.rs`), parts of other crates (`known.rs`), generators for quark graphs with closed loops, 8 values of eps.
