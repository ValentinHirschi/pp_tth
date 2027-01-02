# twoloop_live: the interfaces, version 0 (2 January 2027)

How to ask for a point and what the answer means: [FORMAT-ANSWER.md](FORMAT-ANSWER.md). This page is for those who work on the library.

Every contribution goes the same way: **event → charts → coefficients → integrals from a stored node → lines → sum**. A new part replaces or adds one of the boxes below; the others do not notice. Until version 1 the names can change; a change is announced at the end of this page.

| box | type | file |
|---|---|---|
| event | `Event { invariants: [Rational; 5], top_mass }`, `Event::from_momenta`, `Placement` | `kinematics.rs` |
| chart | `Chart::load(folder)`, `chart.evaluate(&event, &options, &context) -> Evaluation`, `Description` (= `chart.json`) | `chart.rs` |
| coefficients | trait `CoefficientSource`, result `Coefficients`; `Replayed` is the fast one for all charts, `Recorded` the generic one | `coefficients.rs`, `replayed.rs` (`replay.rs`, `wide.rs`) |
| node | `NodeValues`: the integrals of one chart at a stored event | `integrals.rs` |
| transport | `Transport::carry(&node, &target, &eps, digits, threads, &context) -> Integrals`; `carry_line` gives several places of the way | `integrals.rs` |
| integrals of a chart | trait `IntegralSource`: `nodes`, `transports(&carry) -> Vec<TransportKey>`, `carry(&key, &carry)`, `at(&carry) -> ChartIntegrals`, `along(&line)` for events on a line | `integrals.rs` |
| stored data | `stored::Library::open(data folder, folder for records)`, `library.chart("gg", "Md8dda5b17e-FamBeam")`, `names`, `nodes`, `keep` | `stored.rs`, `rewriting.rs` |
| start | `grid::NEAREST`, `grid::NEXT_NEAREST` in place of the name of a stored event | `grid.rs` |
| many events | `scan::prepare(&charts, &events, …)`, `scan::rotations` | `scan.rs` |
| Laurent series | `Fit::new(eps, highest, bits)`, `eps^-4 … eps^0` from 16 values of eps, 8 for some charts | `laurent.rs` |
| all charts of an event | `calculator::evaluate(&charts, …)`, `TransportCache`: charts with the same equations, node, placement, eps and digits share one transport, across both channels | `calculator.rs` |
| pole test | `poles::compare(channel, &event, &evaluations)`: the poles of the sum against the prediction of `twoloop_scheme`, by powers of n_l, n_h and N; only a complete part can pass | `poles.rs` |
| order of jobs | `schedule::run(&needs, threads, memory, …)`: transports first, then charts, both the longest first, under a memory limit | `schedule.rs` |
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
- Integrals are `WORKING_BITS = 400` long, recorded coefficients good to `COEFFICIENT_BITS = 120`. `Coefficients::errors` is absolute, one number for all values of eps. Errors are estimates and absolute (`f64`).

## What a replacement must keep
1. **Never a number that is known to be rough.** If a goal is missed, return an `Error`.
2. The same answer for any number of threads.
3. Ask `context.cancellation.check()` between pieces of about a second.
4. A test against `Recorded`/`carry` at two points, one of them N600: `"12", "-147/50", "-19/5", "-399/100", "-73/25"`.

## A chart folder
`chart.json` (names, masters, eps, lines, digests), `transport.record.gz`, `reduction.record.gz`, `numerator-*.bin.gz`, `node-EVENT.json.gz`. Every file but `chart.json` is compared with its BLAKE3 digest when it is read. A node of the grid is one event name that all charts have.

## Charts from the stored data
`Library` reads the data of `pp_tth data fetch` (form: `../twoloop_data/FORMAT.md`) and makes a `Chart` with `Chart::from_parts(description, coefficients, integrals)`; coefficients and integrals can be any `CoefficientSource` and `IntegralSource`. `Chart::load` still reads a chart folder.

- A chart can need **several transports**: some of its integrals belong to the system of another family or placement. `Evaluation::transports` has the report of each. The point is guarded only if all of them are. A second node tests the last ways only, not those on which the stored points were made.
- `chart.transports(…)` names the needed transports as `TransportKey` before anything runs. `chart.carry(&key, …)` puts one into the `TransportCache`. So each can be run once for all charts. Only those are named that the coefficients need.
- Every integral keeps its own error, also in `Md553a7978f`, where the system was transported with other numerators than the charts have (`rewriting.rs`).
- The record of a transport is made when it is missing, written beside and then renamed; two programs can share the folder.
- At the stored event itself nothing is carried.
- The coefficients come from `Replayed` if the data have the reduction of the chart, else from `Recorded`.

## Closed loops
- Quarks, one closed top loop: 23 charts (T01 to T14 with exchanges) and the package `factors-qq-top`. The charts P01 to P05 hold the same products as that package: take one of the two, never both.
- Gluons, one closed top loop: 105 of the 360 gluon charts hold these graphs beside others (`heavy_loops` of a line says it); the products are in the package `factors-gg`.
- Gluons, one light loop, 407 graphs: 251 are the package `factors-gg-light`. A light quark has the same propagator as a gluon, so the other 156 are further numerators of eleven gluon charts, which are transported anyway. 22 of them fit only one chart each (Md5b063bf99-FamId, four of Mcd5435b3bd), so fewer than eleven charts do not hold all.
- Quarks with a light loop, `n_l n_h` of the quarks, `n_l^2` and the squared one loop come from other crates (`known.rs`).
- The equations of the coefficients are written in the momenta of the chart: for a chart with `placement` other than `identity` the columns of `lines` **and** the vectors of the operators in `rows` are exchanged. Unexchanged ones give wrong numbers without an error.
- Graph numbers of different lists overlap. A line is named by graph, `heavy_loops` and `light_loops` together.
- Charts with 8 values of eps are accepted; their fit error is calibrated with products known to 30 digits.
- `twoloop-node` calculates the lines of a chart with stored integrals, without a transport, from recorded or replayed coefficients.
- Requests of `twoloop-live`: `"factors": [folders]` adds the packages to the sums, `"known": "gg"` or `"qqbar"` gives the renormalised parts apart.

## Coefficients by replay
`Replayed::new(numerators, packed, placement, masters)` takes one file a family and channel: the chosen equations in their order, where a number is exactly zero, and the last use of every row, 1 MB packed on average; no pattern of the elimination, which is found again on the way. The same file serves all crossings: `placement` is the exchange of momenta from the chart to the crossing that was recorded, and is **not** the placement of the transport. `m_H/m_t` enters only through the event, but the zeros were found at 125/173.3.

Numbers are sums of 3 doubles, eight values of eps side by side (AVX-512, AVX2 or plain, same results). Beside them runs a replay with one double less for the group with the smallest eps; the difference is the measured loss and gives the errors. If they miss the goal written in the file (good bits relative to the largest coefficient of a numerator, for six digits of every line), exact numbers modulo a prime tell which coefficients vanish and whether a pivot does; then another record is made, or 4 and 5 doubles are used, and after that the call refuses. `at_with_report` says what was needed. `Replayed::memory(eps)` estimates the peak in bytes.

The equations stand in the order of the integrals that they give, the highest first. The numerators go along with them, and a row is forgotten as soon as no later one needs it: at most 2.7 GiB for 8 values of eps and 4.0 GiB for 16 (all charts at N600 and T2), a third of a GiB in the middle. Files of the first form (`ttHred03`) are still read; they are brought into this form on loading, which takes 0.5 to 16 CPU s, and the result is the same.

`Record::reordered(higgs, search)` looks for an order of the equations that makes few products (`order.rs`). Three searches, the best depends on the chart; some lose more digits, so the files in use were chosen by the time of a whole replay. If integrals outside the basis do not cancel out of a numerator, this counts as an error: exact numbers then decide, and the call refuses if they remain.

`Replayed::with_combinations(..)` adds sums of integrals after the numerators, for a chart whose transported integrals are not its masters (family `Md553a7978f`, five integrals with another numerator). Their factors are linear in the invariants after `placement`, so all crossings have the same combinations.

`Replayed::with_sums(..)` reduces sums of numerators with constant factors in place of the single numerators; `values` then has one entry for every sum. For graphs that enter with the same colour and the same tree. It pays where there are at most half as many sums as numerators (177 of 360 gluon charts, together 6 % of the time of all); in 61 charts there are more sums than numerators and it costs time.

The numerators come from `numerators::sums_at`: sums of stored numerators with factors, rounded to about 380 bits, eight times faster than `Numerator::at` and equal to 110 digits. The exact ones are formed only for the test modulo a prime.

## The stored event to start from
Charts of `stored::Library` start at `grid::NEAREST` unless `Options::start` names a stored event: every way (system and exchange of momenta) takes the stored event, and the image of it under the exchanges, from which the forecast of the samples is smallest. `grid::NEXT_NEAREST` is the best one at another stored event, for `Options::second_start`. The choice belongs to the way and not to the chart, so charts that share a way still share its transport; the key in the `TransportCache` holds the digest of the block that was chosen. At a stored event itself nothing is carried.

The forecast (crate `twoloop_grid`) follows from the thresholds alone and is a lower bound: it orders the starts, runs need up to twice as many samples. All stored events of the release descend from one of them, so two starts test the transport, not that origin.

`library.keep(name, &event, &cache, &GrowthRule::default())` makes a new stored event from the results of a run, for the ways that it carried. The run needs `Options::check`, errors carried in full. A block is taken only if it was guarded or if the run had a second start and both results agree for every integral; then `twoloop_grid::GrowthRule` decides. It is used from the next `Library::open` on. `Growth::comparison` says in words whether systems that hold the same integral agree at the new event; read it, it is a free test of the run.

## Many events
```rust
let cache = TransportCache::default();
let found = scan::prepare(&charts, &events, &options, &context, &cache)?; // lines in the list, each carried once
for event in &events { for chart in &charts { chart.evaluate_with(event, &options, &context, &cache)?; } }
```
The solution of a transport is known at every place of its line. `scan::prepare` finds the events of a list that lie exactly on a straight line in the invariants (three or more), carries every way to one end of the line and then once across, where the forecast says that this is cheaper, and leaves the results in the cache under the keys that `evaluate_with` looks for. Events on no line are carried as always. `scan::rotations(&event, &cosines)` makes such events: the top pair turns about the direction of the Higgs, all energies stay. Invariants that were rounded one by one, as by `Event::from_momenta`, lie on no common line.

If a line cannot be carried, each of its events goes its own way. An event where top and antitop have the same energy lies on a pole of the equations of some charts, and with it the whole line of its rotations; the call refuses there (seen for `M50201ed2d8-FamBeam`). Move such a scan a little.

Results before the end of a line are not `guarded`, because RustFlow tests the growth of errors at the end only. `Options::second_start` gives every event a second way of its own, which does not use the line.

## Poles close to the way
If the test points of a way find a defect above the goal (RustFlow: `Shortfall::Samples`), the way is carried once more with as many points as the report asks for, before the call refuses; `TransportReport::samples` counts both.

RustFlow does not know the zeros of the denominators of a recorded system. `TransportReport::close_poles` says `NotTested`. Without a test the result is given and is not `guarded`; `Paths::warning` has the sentence for it, and `Options::require_guarded` refuses it. The test that exists here is `Options::second_start`: the same point from another node; the call refuses if the two results differ by more than three times their errors. `TransportReport::guarded` becomes true as soon as RustFlow itself tests poles *and* growth of errors; then no second node is needed. `Options::unguarded` is for tests of the program only.

## Changes
- 0: first version.
- 0, same day, after a review: fit tested with orders 9 and 10 (values of eps in pairs: 9 tests odd orders only); `LineName` has `kind`, `heavy_loops`, `light_loops`; sums keep them apart; refusal without a guard; `Coefficients::relative_errors`, rounding counted before terms cancel; `Options::accuracy`.
- 0, same day: products and insertions (`loops.rs`), parts of other crates (`known.rs`), generators for quark graphs with closed loops, 8 values of eps. With two starts a line is the result with the smaller error.
- 0, 2 January: `Replayed`, a second `CoefficientSource`. Later `numerators::sums_at`, `Replayed::memory`, `Replayed::with_combinations` and `Replayed::with_sums`.
- 0, 2 January: errors of the stored integrals are estimated unless `Options::check` asks for the full sum. An event is refused if a top quark and the Higgs boson have a squared mass of 9 m_t² or more (threshold of three top quarks), no longer by its energy. Between 693 GeV and that threshold both channels are open on the strength of one event (874.3 GeV, see below).
- 0, 2 January: `Replayed` forgets rows that are no longer needed (record form `ttHred05`, old files still load) and has records in new orders. A pivot whose first double cancels to zero no longer counts as zero; the call refused such an event for no reason.
- 0, 2 January: `Coefficients::relative_errors` is now `Coefficients::errors`, absolute, one for all values of eps: a coefficient that nearly vanishes at one value of eps no longer blows up the error at the others. `twoloop-live` takes `"CHANNEL/*"` for every chart of a folder and lists under `"left_out"` the charts of the channel that a request did not take.
- 0, 2 January: `TransportReport` and `Evaluation` have `cpu_seconds` (of their thread). The answer of `twoloop-live` has `"cost"`: CPU and elapsed seconds, largest memory, CPU seconds by step (load, transports, charts, products of loops, known parts, and what none of them explains).
- 0, 2 January: `calculator::evaluate` asks `Options::accuracy` of the sums by part (`sum::judge`), errors added up, and no longer of every line; `Chart::evaluate` and `evaluate_each` still ask it of every line. `twoloop-live` asks again with the products of loops in the sums.
- 0, 2 January: start at the nearest stored event, each way for itself; events on a line (`scan`).
- 0, 2 January: in `twoloop-live` a channel by its name alone (`"qqbar"`, `"gg"`) is the whole channel, with products of loops, closed top and light loops, squares of one loop and the pole test. If the channel misses the accuracy or the poles are wrong, the answer still comes, with `"not_met"`, the same words on standard error and exit code 4 (`calculator::evaluate_open`, `sum::misses`); `calculator::evaluate` refuses as before. Parts only on request: `"CHANNEL/no-closed-loops"` is what the name alone meant before. `Library::factors` gives the products of a channel.
- 0, 2 January: transports ask for 14 digits with a reserve of 13, 16 guard digits and 2 test points (`Options::integral_digits` was 28); with `Options::check` 16 test points, for numbers that will be stored. Known limit: a request for one chart whose sum cancels exactly (`gg/M6eca1e1e41-FamBeam`, `-FamId`) is refused by the test of the sums.
- 0, 2 January: `Options::save` (`"save"` in a request) is a folder for finished transports. Each is written as soon as it is done; a repeated call with the same equations, start values, end point, eps and settings takes it (`TransportReport::saved`). Damaged files are carried again. The accuracy is asked of the whole channel (`N = 3`, one heavy and five light flavours, `sum::by_channel`); a part with a larger error of its own size is named under `"weak_parts"` only.
- 0, 2 January: `calculator::evaluate` repeats charts that keep the channel from its accuracy, once, with 14 digits more in the transports, and keeps the result with the smaller error. Errors of the stored start values do not become smaller by this.
- 0, 2 January: `Library::one_set` takes 8 values of eps for every chart (request `"one_set": "smaller"` or `"larger"`); `calculator::plan` lists the jobs with expected time and memory (`"plan": true`); `Options::log` writes a line for every finished job (`"log": true`); `poles::finite` turns the sums into the finite remainder, in the answer as `finite_remainders` next to the pole test.
- 0, 2 January: `parts::faults` compares a whole channel with a list of its own (`src/parts/`, 755 lines for the quarks, 17,360 for the gluons, and the parts from other crates): missing, double and unknown parts come under `"not_met"`, before the poles. Text on the normalisation corrected: the numbers contain `(16 pi^2)^-2`, only `g_s^8` and the Yukawa coupling squared are taken out (fixed by the double pole with two closed top loops in `tests/factors.rs`).
- 0, 2 January: `finite::finite` gives the number that a user asks for, in the answer as `"results"`: the finite remainder `F0 + n_l F1 + n_l^2 F2` of a whole channel in GeV^-2 at the scale `m_t`, averaged over spins and colours of the incoming partons (256 and 36), with `n_l^2` and for the quarks `n_l` from the other crates, without the square of one loop. Only for a channel that is complete and has the right poles. The conversion works with doubles; their rounding is counted in the error. `finite_remainders` has the single powers of `N`, summed and not averaged. An integral that the data do not have counts with the error of its coefficient times the largest integral of the chart.
- 0, 2 January: the answer of `twoloop-live` has `"guarded"` and `"way"` for the whole call; a request with invariants and another Higgs mass than 125/173.3 of the top mass is refused (it was ignored without a word).
- 0, 2 January: `twoloop-live` measures the accuracy of a whole channel by its finite remainder (`Finite::goal`): 1e-5 of it, near a zero 1e-6 of the largest power of `n_l`. `calculator::evaluate_once` and `calculator::repeat` are the two halves of `evaluate_open`; `repeat` takes the allowed error of each channel. Parts are measured by their sums as before.
- 0, 2 January: `Library::check_nodes` reads every stored point against its digests; `twoloop-live` does this and lists all jobs before any other work, so a missing point or integral is named at once. A request for nothing is refused. `chart.evaluate` judges every line and never repeats a chart, which `calculator::evaluate` does.
- 0, 2 January: more digits for 20 systems whose charts spoil a channel, and more guard digits for eight whose ways began again (`needs.rs`); `Transport` has the name of its `system`.
- 0, 2 January: a transport whose own error misses the digits is taken with its stated error (at most half of the digits lost), like one whose start values miss them; the sum of the channel decides, and a chart that spoils it is repeated. Before, the whole call was refused (top-T09 at 640 GeV, two gluon ways at 874 GeV). With `Options::check` it is refused as before. Errors that RustFlow calls unusable (`BeyondBinary64`, a repeat that did not settle) are always refused.
- 0, 2 January: RustFlow f545561e: faster replay and solution of eight lanes together, guards against poles for sources that know their zeros. Nothing is called differently.
- 0, 2 January: the normal call takes one set of eight values of eps for every chart, the smaller ones. Charts that keep a channel from its accuracy are calculated once more: with all values of eps in one fit if the end of the series is the larger part of their error (`Line::cut`), with 14 digits more if the rest is; then with the other one too if it is needed. The transports of the first step are taken again. `"all_sets": true` takes all values for every chart from the start; with `"second_set": "never"` only more digits are tried, where the end of the series is the smaller part of the error. `"one_set"` is for tests. `"calculated_again"` in the answer lists what was done. The accuracy of a repeated chart is asked of the sum only; before, a repeat with one small line above 1e-6 of its own size was thrown away. In the library: `calculator::Call` holds what the steps share, `evaluate_once(&charts, &call)` and `repeat(&charts, &call, ...)` take it, `Call::fuller` is the `Library` with all values of eps.
- 0, 2 January: the error from the end of the series in eps is estimated from the **sum** of the charts at each value of eps (`sum::Series::cut`, `Fits::cut`) and no longer added up over the charts: the next two orders follow from the last two and their growth, and what they add to the given orders is exact (`273 h^4` times the coefficient of `eps^4` at `eps^0`, for `eps = +-h ... +-4h`). `Line` has its values at each eps (`points`, None for products) and `Finite` has `cut`, a part of `error`. `Line::errors` stay as they were. `calculator::repeat` takes more values of eps for all charts of the set of eps that carries this error, and for no other. Request `"points": true` writes the values at each eps and the predicted poles with 60 digits. New in `twoloop_scheme`: `LowerOrders::bare_poles_in_full` (KK).
- 0, 2 January: what is known of the ways stands beside the stored points (`NAME.ways.json`, `twoloop_data::verdicts`), and a result inherits the worst word back to a point that was not carried. `TransportReport` has `way`, `start_ways`, `start_guarded`; a value at a stored event is no longer guarded by itself. A result over ways that are `not tested` or `crossed` is given with a warning (`paths::Paths::of(&evaluations).warning()`, `"WARNING"` and `"paths"` in the answer) and needs no `unguarded` any more; `Options::require_guarded` refuses it, and `stopped` is refused without `unguarded`. Two starts make the last ways `regular by a second way`. `Library::keep` takes a block only if the ways before its starts are good too, or with `GrowthRule::untested`, and writes the word of its way. The key of a saved transport has a digest of the ways before its start. Blocks of version 2 nodes are `not tested` for now.
- 0, 2 January: at a stored event no record of the equations is made.
- 0, 2 January: `Library::open` compares every file with the index of the installation when it is read and refuses a changed one by name; a folder without `index/` is refused. `Library::open_own` (request word `"own_data": true`) takes own files without comparison. `Library::version` and `version::program` say which data and which program, in the answer as `"version"` with the stored events that were used. `Factors::of_data` reads products through the same comparison; `Charts::open` and `Reductions::open` of `twoloop_data` take a `compared::Data`.

## Compared so far (2 January 2027)
- N600, one gluon chart (Md8dda5b17e-FamBeam, 4 lines) and one quark chart (M50201ed2d8-FamBeam, 6 lines): equal to the values of the earlier programs in double precision. Same start event and same method, so this tests the program, not the method.
- A new event at 640 GeV, started from T2 and from D05: both charts agree within their errors (relative 1e-17 and better at eps^0). Both ways share the coefficients, so this does not test those.
- 1 and 8 threads give the same digits. Without a guard, and with an accuracy out of reach, the call refuses.
- Coefficients: `Recorded` and `Replayed` agree within the stated errors at N600 and at the 640 GeV event for both charts (`examples/two_sources.rs`). They share the equations and the numerators, nothing else.
- Coefficients of all 360 gluon and 77 quark charts at N600 from `Replayed` against the stored eliminations with 512-bit numbers: none missing, the largest difference 1.2e-28 of the largest coefficient of a numerator. Where a stated error was smaller than the difference (four gluon charts, at 1e-38 and below, 6.6 times at most), it was with four doubles; their factor was then raised four times. 2,640 CPU seconds in all for 8 values of eps and 4,020 for 16, numerators included. At T2 the same: none missing, 1.5e-28, 3,490 and 5,340 CPU seconds.
- Closed loops at N600 and D05, with stored integrals and no transport: the `n_l` and `n_l n_h` totals of the gluons equal those of a separate program to 2e-13, the `n_h` and `n_h^2` totals of the quarks the stored ones to 1e-12. All poles of these parts, and with the stored values of the 360 charts those of the gluons for `n_l = 0`, agree with the poles that follow from one-loop amplitudes, in the 8 digits compared.
- The 23 quark charts with a top loop from T2 to N600 with a second start: each equals its value with stored integrals to 3e-16, the total the stored one to 1e-12.
- The same in one call at a new event (10.565, -3.067, -2.789, -2.503, -2.477), from N600 with D05 as second start: the poles of the quark parts with one and two closed top loops, and of the gluon products for `n_h^2` and `n_l n_h`, are right to 1e-8 relative or better.
- The six light-loop charts of the gluons that have a transport of their own, from T2 to N600 with a second start: 2.2e-16 from their values with stored integrals. The other five take their integrals from several systems and need the loader of the stored data.
- `Replayed` against `Recorded` for the eleven light-loop charts and the 23 quark charts with a top loop, N600 and D05: 4.5e-15 or better.
- A point where `t14 + t24 = -s12/2` exactly: some charts are refused, because the equations have a pole there. The others agree with a point 1e-11 away.
- From the data folder (node T2, replayed coefficients, all transports and charts as jobs): one gluon and one quark chart at N600, all 50 numbers equal to the stored ones within the errors. Both together 69 CPU s.
- The error from the end of the series, one set of eight values against all sixteen, part without light loops, `eps^0`, `N = 3`: true 1.2e-11, estimated 2.3e-11 (gluons, N600); 9.7e-12 and 1.0e-11 (quarks, N600); 1.2e-11 and 1.7e-11 (gluons, 874 GeV). The sum of the statements of the charts was 1.1e-7 and 4.9e-8 at N600. Nearly all of it comes from the charts at 1/701 (22 gluon, 49 quark charts). By powers of `N` the estimate is 0.3 to 74 times the true one. Not tested: 76 gluon and 23 quark charts whose data have one set only.
- The whole quark channel in one call, no guard on the way: at N600 from T2, at 640 GeV from N600 and from T2, and at 874.3 GeV (509/20, -15031/1740, -271/29, -172/15, -97683/13340) from N600. All 24 poles of each are right. At 874.3 GeV the finite part has a stated error of 2.9e-7 of its size, after the charts of M50201ed2d8 were repeated with 28 digits; first call 4,011 CPU s, 20 minutes on 7 cores, 14.5 GiB. At 640 GeV the two starts agree to 2e-11, for the parts without closed loops.
- One gluon chart of each kind (without and with a top loop, with a light loop, integrals that the data do not have, other numerators, several transports, exchanged tops) and all products, T2 to N600 in one call: 5,917 lines equal to those of the whole gluon sum of another session, none outside the stated errors. Both start at T2.
- The whole gluon channel at N600 from T2 (equal to the published finite remainder) and at 874.3 GeV from N600, by another session with two or more calls: all poles right.
- Not compared: either channel at another event above 693 GeV; any event with a guard on the way.
