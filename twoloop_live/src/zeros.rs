//! Charts at an event on a zero of a denominator.
//!
//! The reductions have denominators whose zeros go right through the physical region, where the basis integrals
//! are no basis. Events with round numbers hit some of them, symmetrical events more. No coefficient can be calculated
//! there, or all digits are lost; the lines of a chart are smooth. So the chart is calculated at
//! neighbours `event + k h v` with small whole `k`, and every order in eps of every line of the chart is interpolated to
//! `k = 0`: from five neighbours, or from seven if five are not good enough. All lie on one straight line, so one
//! transport leads to it, and a short one along it serves all of them.
//! (Zeros of the differential equations alone need no neighbours, see [`Transport::carry`](crate::integrals::Transport::carry).)
//!
//! Two other choices of neighbours judge an interpolation. Without the outermost one the value
//! changes by about the error of the fewer ones, which is stated: too much for a smooth function.
//! Without the pair `k = -1, 1` the change is larger by powers of `1/h` if the function is smooth,
//! and of the same size if it is not. In the second case the larger one is stated, and the chart is
//! refused if that is large: a true singularity, such as a threshold. (The sets lie unevenly about
//! the event. Through an even set no polynomial sees `1/x` and `|x|` with the same test.)
//! A line that crosses a threshold is refused before that, by its transport.
use crate::calculator::{Call, TransportCache};
use crate::chart::{Chart, Evaluation, Line, Options, Points, beside};
use crate::common::{WORKING_BITS, caught, distance, modulus, parallel};
use crate::error::{DIGITS, Error, Result};
use crate::integrals::Along;
use crate::kinematics::Event;
use crate::laurent::ORDERS;
use crate::scan::Chord;
use crate::schedule::{self, Need};
use rug::{Complex, Rational};
use rustflow::RunContext;

/// The neighbours, in steps; the first five, then all.
const PLACES: [i32; 7] = [-2, -1, 1, 2, 3, -3, 4];
const SETS: [usize; 2] = [5, 7];

/// `1/h`. With the next singularity half a squared top mass away, five neighbours are good to 1e-11
/// and state 6e-10 of a line; a pole `1/h` costs less than three digits of the integrals.
const STEPS: i32 = 400;

/// Directions `v`, times 1024: no small numbers, so that no neighbour has round ones. The second
/// one is taken if a neighbour lies on a zero itself or if the values do not fit together.
pub const DIRECTIONS: [[i32; 5]; 2] = [[613, -421, 557, 389, -701], [-367, 659, 443, -587, 503]];

/// Largest change without the pair next to the event, over the largest line of the chart.
const SMOOTH: f64 = 1e-4;

/// The same change is larger than the one without the outermost neighbour by at least this, if the function is smooth.
const FALL: f64 = 30.0;

/// A stated difference above this part of the chart asks for more neighbours.
const GOAL: f64 = 1e-8;

/// How a chart was calculated that could not be calculated at the event itself.
#[derive(Debug, Clone, serde::Serialize)]
pub struct Around {
    /// Number of neighbours and the step from one to the next in the five invariants over the squared top mass.
    pub neighbours: usize,
    pub step: [f64; 5],
    /// Largest difference to the value with other neighbours, over the largest line of the
    /// chart; it is part of the errors.
    pub difference: f64,
    /// What was wrong at the event.
    pub reason: String,
}

/// `event + k h v`, which need not be a physical event.
fn neighbour(event: &Event, direction: &[i32; 5], steps: i32, k: i32) -> Event {
    let move_ = |i: usize| Rational::from((k * direction[i], 1024 * steps));
    Event { invariants: std::array::from_fn(|i| move_(i) + &event.invariants[i]), top_mass: event.top_mass.clone() }
}

/// Weights of the values at `places` in the value at 0 of the polynomial through them.
fn weights(places: &[i32]) -> Vec<Rational> {
    let factor = |i: i32, j: i32| Rational::from((i, i - j));
    let all = |j: i32| places.iter().filter(|i| **i != j).fold(Rational::from(1), |w, i| w * factor(*i, j));
    places.iter().map(|j| all(*j)).collect()
}

fn sum(places: &[i32], values: &[&Complex]) -> Complex {
    let zero = Complex::new(WORKING_BITS);
    weights(places).iter().zip(values).fold(zero, |s, (w, x)| s + Complex::with_val(WORKING_BITS, *x * w))
}

/// The value at 0 from those at the first places, its stated error, and its change without the nearest pair.
fn at_zero(values: &[&Complex]) -> (Complex, f64, f64) {
    let places = &PLACES[..values.len()];
    let given = sum(places, values);
    let outermost = *places.iter().max().expect("not empty");
    let change = |without: &[i32]| {
        let (places, values): (Vec<i32>, Vec<&Complex>) = places.iter().zip(values).filter(|(k, _)| !without.contains(k)).unzip();
        let change = distance(&given, &sum(&places, &values));
        if change.is_nan() { f64::INFINITY } else { change }
    };
    let (fine, coarse) = (change(&[outermost]), change(&[-1, 1]));
    (given, if fine * FALL < coarse { fine } else { fine.max(coarse) }, coarse)
}

/// One chart from its neighbours at the first places, and whether more of them would make it better.
fn interpolated(found: &[Evaluation], step: [f64; 5], reason: &str) -> Result<(Evaluation, bool)> {
    let first = &found[0];
    let weights: Vec<f64> = weights(&PLACES[..found.len()]).iter().map(|w| w.to_f64().abs()).collect();
    let carried = |of: &dyn Fn(&Evaluation) -> f64| found.iter().zip(&weights).map(|(e, w)| w * of(e)).sum::<f64>();
    let mut lines = vec![];
    let (mut largest, mut stated, mut noise) = (0f64, 0f64, 0f64);
    let mut apart = (0f64, String::new());
    for (number, line) in first.lines.iter().enumerate() {
        let mut out = Line { values: vec![], errors: vec![], ..line.clone() };
        for k in 0..ORDERS {
            let values: Vec<&Complex> = found.iter().map(|e| &e.lines[number].values[k]).collect();
            let (value, difference, coarse) = at_zero(&values);
            largest = largest.max(modulus(&value));
            if coarse.max(difference) > apart.0 {
                apart = (coarse.max(difference), line.name.graph.clone());
            }
            let error = carried(&|e| e.lines[number].errors[k]);
            (stated, noise) = (stated.max(difference), noise.max(error));
            out.values.push(value);
            out.errors.push(error + difference);
        }
        if let Some(points) = &mut out.points {
            let at = |e: &Evaluation| e.lines[number].points.clone().expect("the same chart");
            let all: Vec<Points> = found.iter().map(at).collect();
            for lane in 0..points.values.len() {
                points.values[lane] = sum(&PLACES[..found.len()], &all.iter().map(|p| &p.values[lane]).collect::<Vec<_>>());
                points.errors[lane] = all.iter().zip(&weights).map(|(p, w)| w * p.errors[lane]).sum();
            }
        }
        out.cut = (0..line.cut.len()).map(|k| carried(&|e| e.lines[number].cut[k])).collect();
        lines.push(out);
    }
    let part = |x: f64| if x > 0.0 { x / largest } else { 0.0 };
    if !(part(apart.0) <= SMOOTH) {
        return Err(Error::Unsupported(format!(
            "chart {}, graph {}: the event lies on a zero of a denominator ({reason}), and the values at {} neighbours do not go over \
             smoothly into one there, two choices differ by {:.1e} of the chart: a true singularity, such as a threshold, or one very close",
            first.chart,
            apart.1,
            found.len(),
            part(apart.0)
        )));
    }
    let evaluation = Evaluation {
        lines,
        guarded: found.iter().all(|e| e.guarded),
        seconds_numerators: found.iter().map(|e| e.seconds_numerators).sum(),
        seconds_coefficients: found.iter().map(|e| e.seconds_coefficients).sum(),
        doubles: found.iter().map(|e| e.doubles).max().unwrap_or(0),
        seconds_total: found.iter().map(|e| e.seconds_total).sum(),
        cpu_seconds: found.iter().map(|e| e.cpu_seconds).sum(),
        around: Some(Around { neighbours: found.len(), step, difference: part(stated), reason: reason.into() }),
        ..first.clone()
    };
    Ok((evaluation, part(stated) > GOAL && stated > noise))
}

/// The step `h v` of a direction.
fn step(direction: usize, steps: i32) -> [f64; 5] {
    DIRECTIONS[direction].map(|x| f64::from(x) / 1024.0 / f64::from(steps))
}

/// The line through an event with its neighbours, and the transports to it.
struct Through<'a> {
    events: Vec<Event>,
    options: &'a Options,
    context: &'a RunContext,
    cache: TransportCache,
}

impl<'a> Through<'a> {
    /// Makes the transports of `charts` to all places of the line.
    fn new(charts: &[&Chart], call: &Call<'a>, options: &'a Options, direction: usize, steps: i32) -> Result<Self> {
        let context = call.context;
        let events = PLACES.iter().map(|k| neighbour(call.event, &DIRECTIONS[direction], steps, *k)).collect();
        let through = Self { events, options, context, cache: TransportCache::default() };
        let (low, high) = (*PLACES.iter().min().expect("not empty"), *PLACES.iter().max().expect("not empty"));
        let mut chord: Vec<(usize, Rational)> = PLACES.iter().enumerate().map(|(i, k)| (i, Rational::from((k - low, high - low)))).collect();
        chord.sort_by(|a, b| a.1.cmp(&b.1));
        let chord = Chord { places: chord };
        let mut lines = vec![];
        for chart in charts {
            let starts = chart.starts(options)?;
            lines.extend((0..starts.len()).map(|i| (*chart, starts[i].clone(), beside(&starts, i).map(String::from))));
        }
        let threads = options.threads.max(1);
        let at_once = threads.min(lines.len()).max(1);
        let carried = parallel(at_once, lines.len(), |i| {
            context.cancellation.check()?;
            let (chart, node, first) = &lines[i];
            let (events, cache) = (&through.events, &through.cache);
            caught(|| chart.along(&Along { events, chord: &chord, node, beside: first.as_deref(), digits: options.integral_digits, check: options.check, threads: threads / at_once, context, cache }))
        });
        // Another failure is in the cache and comes back from the charts that need it.
        if carried.iter().any(|x| matches!(x, Err(Error::Interrupted))) { Err(Error::Interrupted) } else { Ok(through) }
    }

    /// Every chart at these neighbours, by their numbers in `PLACES`.
    fn charts(&self, charts: &[&Chart], places: std::ops::Range<usize>) -> Result<Vec<Vec<Result<Evaluation>>>> {
        let (count, threads) = (places.len(), self.options.threads.max(1));
        let need = |chart: &&Chart| Need { urgent: false, cost: chart.memory() as f64, memory: chart.memory() };
        let needs: Vec<Need> = charts.iter().flat_map(|c| std::iter::repeat_n(need(c), count)).collect();
        let each = Options { threads: (threads / needs.len().max(1)).max(1), ..self.options.clone() };
        let one = |job: usize| caught(|| charts[job / count].evaluate_open(&self.events[places.start + job % count], &each, self.context, &self.cache));
        let found = schedule::run(&needs, threads, self.options.memory, self.context, |job| match one(job) {
            Err(Error::Interrupted) => Err(Error::Interrupted),
            other => Ok(other),
        })?;
        let mut found = found.into_iter();
        Ok(charts.iter().map(|_| found.by_ref().take(count).collect()).collect())
    }
}

/// The charts along direction number `direction` with a step of `1/steps`, every one with its own result.
pub fn along(charts: &[&Chart], refusals: &[Error], call: &Call, options: &Options, direction: usize, steps: i32) -> Result<Vec<Result<Evaluation>>> {
    let through = Through::new(charts, call, options, direction, steps)?;
    let step = step(direction, steps);
    let mut out: Vec<Option<Result<Evaluation>>> = charts.iter().map(|_| None).collect();
    let mut open: Vec<usize> = (0..charts.len()).collect();
    let mut known: Vec<Vec<Evaluation>> = charts.iter().map(|_| vec![]).collect();
    let mut from = 0;
    for count in SETS {
        let some: Vec<&Chart> = open.iter().map(|i| charts[*i]).collect();
        let mut more = vec![];
        for (i, found) in open.into_iter().zip(through.charts(&some, from..count)?) {
            let found: Result<Vec<_>> = found.into_iter().collect();
            let result = found.and_then(|found| {
                known[i].extend(found);
                interpolated(&known[i], step, &refusals[i].reason_at_a_zero())
            });
            // The values of the smaller set stay if a further neighbour is refused.
            if !matches!((&out[i], &result), (Some(Ok(_)), Err(_))) {
                if matches!(result, Ok((_, true))) || result.is_err() && known[i].len() == count {
                    more.push(i);
                }
                out[i] = Some(result.map(|r| r.0));
            }
        }
        (open, from) = (more, count);
    }
    Ok(out.into_iter().flatten().collect())
}

/// A reason to take a chart from neighbours although it has a result: beside a zero, as where the momenta of a
/// symmetrical event were rounded, the coefficients are so large that nothing is left of the integrals.
pub fn no_digits_left(found: &Evaluation) -> Option<Error> {
    let largest = found.lines.iter().flat_map(|l| &l.values).map(modulus).fold(0.0, f64::max);
    // The end of the series in eps has nothing to do with it, and its part is large in single charts.
    let error = found.lines.iter().flat_map(|l| l.errors.iter().enumerate().map(|(k, e)| e - l.cut.get(k).unwrap_or(&0.0)));
    let error = error.fold(0.0, |m: f64, e| if e.is_nan() { f64::INFINITY } else { m.max(e) });
    let lost = !(error <= SMOOTH * largest);
    lost.then(|| Error::Accuracy(format!("{DIGITS}: error {:.1e} of the chart", error / largest)))
}

/// Charts that were refused at the event because of a zero ([`Error::is_at_a_zero`]) or have [`no_digits_left`], each with
/// its reason; results in the same order. [`Evaluation::around`] says how they were made, and the errors
/// contain the step back to the event. The transports are not those of the call and are forgotten.
pub fn evaluate(charts: &[&Chart], refusals: &[Error], call: &Call, options: &Options) -> Result<Vec<Result<Evaluation>>> {
    let mut out: Vec<Option<Result<Evaluation>>> = charts.iter().map(|_| None).collect();
    for direction in 0..DIRECTIONS.len() {
        let open: Vec<usize> = (0..charts.len()).filter(|i| !matches!(out[*i], Some(Ok(_)))).collect();
        if open.is_empty() {
            break;
        }
        let (some, why): (Vec<&Chart>, Vec<Error>) = open.iter().map(|i| (charts[*i], refusals[*i].clone())).unzip();
        for (i, found) in open.into_iter().zip(along(&some, &why, call, options, direction, STEPS)?) {
            // Of two refusals the first one stays.
            if out[i].is_none() || found.is_ok() {
                out[i] = Some(found);
            }
        }
    }
    Ok(out.into_iter().flatten().collect())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::chart::{Channel, Kind, LineName};

    const H: f64 = 1.0 / STEPS as f64;

    fn chart(function: impl Fn(f64) -> f64, count: usize) -> Result<(Evaluation, bool)> {
        let name = LineName { graph: "G".into(), kind: Kind::TwoLoopTree, power_of_n: 0, heavy_loops: 0, light_loops: 0, born_order: None };
        let found: Vec<Evaluation> = PLACES[..count].iter().map(|k| {
            let value = Complex::with_val(WORKING_BITS, function(f64::from(*k) * H));
            let line = Line { name: name.clone(), values: vec![value; ORDERS], errors: vec![1e-15; ORDERS], cut: vec![], second_start_difference: None, points: None };
            Evaluation {
                chart: "C".into(),
                channel: Channel::Quarks,
                lines: vec![line],
                transports: vec![],
                guarded: true,
                seconds_numerators: 0.0,
                seconds_coefficients: 0.0,
                doubles: 0,
                seconds_total: 1.0,
                cpu_seconds: 1.0,
                around: None,
            }
        }).collect();
        interpolated(&found, [0.0; 5], "a zero")
    }

    #[test]
    fn a_smooth_function_is_given_with_its_error() {
        // The nearest singularity half a unit away on one side, and on both sides.
        // An even function cannot be told from `|x|` by its two changes, so the larger one is stated.
        let all: [(fn(f64) -> f64, f64, [f64; 2]); 3] =
            [(|x| (0.5 - x).ln(), 0.5f64.ln(), [2e-9, 2e-13]), (|x| 1.0 / (0.25 - x * x), 4.0, [1e-7, 1e-10]), (|x| x.sin() + 1.0, 1.0, [2e-9, 2e-13])];
        for (function, value, limits) in all {
            for (count, limit) in SETS.into_iter().zip(limits) {
                let (found, more) = chart(function, count).unwrap();
                let (off, error) = ((found.lines[0].values[0].real().to_f64() - value).abs(), found.lines[0].errors[0]);
                assert!(off <= error && error < limit, "{off:e} {error:e}");
                assert_eq!(more, error > GOAL * value.abs());
                assert_eq!(found.around.unwrap().neighbours, count);
            }
        }
        // A close singularity asks for more neighbours.
        assert!(chart(|x| (0.1 - x).ln(), 5).unwrap().1);
        let found = chart(|x| (0.1 - x).ln(), 7).unwrap();
        assert!(!found.1 && found.0.lines[0].errors[0] < 1e-8);
    }

    #[test]
    fn a_true_singularity_is_refused() {
        // Odd, even, a threshold on one side, a corner and a logarithm.
        let all: [fn(f64) -> f64; 6] = [|x| 1.0 + H / x, |x| 1.0 + H * H / (x * x), |x| 1.0 + x.max(0.0).sqrt(), |x| 1.0 + x.abs(), |x| x.abs().ln(), |x| f64::NAN * x];
        for (number, function) in all.into_iter().enumerate() {
            for count in SETS {
                let refused = chart(function, count).unwrap_err();
                assert!(matches!(&refused, Error::Unsupported(why) if why.contains("true singularity")), "{number}: {refused}");
                assert!(!refused.is_at_a_zero());
            }
        }
        // A weak one is not refused, but its error is stated.
        for (number, function) in [(|x| 1.0 + 1e-5 * x.abs()) as fn(f64) -> f64, |x| 1.0 + 1e-6 * H / x, |x| 1.0 + 1e-6 * H * H / (x * x)].into_iter().enumerate() {
            for count in SETS {
                let found = chart(function, count).unwrap().0;
                let off = (found.lines[0].values[0].real().to_f64() - 1.0).abs();
                assert!(off <= 3.0 * found.lines[0].errors[0], "{number} {count}: {off:e} {:e}", found.lines[0].errors[0]);
            }
        }
    }

    #[test]
    fn neighbours_lie_on_a_line_through_the_event() {
        let event = Event::new(["12", "-147/50", "-19/5", "-399/100", "-11/5"].map(|x| x.parse().unwrap()), 1.into()).unwrap();
        for v in &DIRECTIONS {
            let [a, b] = [-3, 3].map(|k| neighbour(&event, v, STEPS, k));
            for i in 0..5 {
                assert_eq!(Rational::from(&a.invariants[i] + &b.invariants[i]) / 2u32, event.invariants[i]);
                assert_ne!(a.invariants[i], event.invariants[i]);
            }
        }
        assert_eq!(weights(&PLACES[..5]).iter().fold(Rational::new(), |s, w| s + w), 1);
    }
}
