//! Master integrals of a chart at an event, carried from a stored one.
//!
//! [`IntegralSource`] is the interface. A chart can take its integrals from several systems
//! of differential equations; one [`Transport`] belongs to one of them.
use crate::calculator::{TransportCache, TransportKey};
use crate::common::{WORKING_BITS, distance, fraction, hexadecimal, modulus, thread_seconds};
use crate::equations::{lanes, point};
use crate::error::{Error, Result};
use crate::grid;
use crate::kinematics::Event;
use crate::needs;
use crate::scan::Chord;
use rug::{Complex, Rational};
use rustflow::RunContext;
use rustflow::collocation::{ClosePoles, CollocationOptions, ErrorGrowth, Shortfall, StartErrors, ValueTest, plan, transport};
use rustflow::linear_source::SystemSource;
use serde::{Deserialize, Serialize};
use std::collections::HashMap;
use std::time::Instant;
use twoloop_data::verdicts::{Convergence, Link, Word, worst};

/// The master integrals of one chart at a stored event, `node-NAME.json.gz`. A node of the
/// grid is the same event for all charts.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct NodeValues {
    pub event: String,
    /// Of the event as the chart sees it, after the exchange of momenta.
    pub invariants: [String; 5],
    /// `values[master][eps]`, real and imaginary part, hexadecimal.
    pub values: Vec<Vec<[String; 2]>>,
    /// `relative_errors[master][eps]`, estimates.
    pub relative_errors: Vec<Vec<f64>>,
    /// The ways on which the values came here, the last one first; empty: nothing is known.
    #[serde(default)]
    pub ways: Vec<Link>,
}

impl NodeValues {
    /// Every way on which the values came here was tested and is good.
    pub fn is_good(&self) -> bool {
        worst(&self.ways).is_good()
    }
}

/// Number of the test of a way in [`Transport::carry`]; to be changed if an earlier word could be too good.
const WAY_TEST: &str = "1";

/// [`TransportKey::guard`] for values that came on `ways`.
pub(crate) fn guard(ways: &[Link]) -> String {
    let mut text = WAY_TEST.to_owned();
    for Link { from, to, word } in ways {
        text += &format!("\n{from:?} {to:?} {word}");
    }
    blake3::hash(text.as_bytes()).to_hex()[..16].to_owned()
}

/// What a calculation from a second stored event, which gave the same values, says of a way.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum TwoStarts {
    /// Nothing new about the ways before the two stored points: they begin at the same own flow, or
    /// that is not known.
    Agree,
    /// The stored values rest on own flows at two different points, so the agreement tests all ways of both.
    AgreeFromTwoOrigins,
    /// The second way does not test the first: it starts at the same stored event, because no other can
    /// serve, or both end with the same piece across neighbours of the event. All words stay as they were.
    NotApart,
}

/// What a transport reports.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TransportReport {
    pub start: String,
    pub seconds: f64,
    /// Of the thread that carried; complete if the transport had one thread.
    pub cpu_seconds: f64,
    pub samples: usize,
    pub cells: usize,
    /// Transports between the stored event and the result: none, one, or two over a line.
    pub steps: u32,
    /// Largest relative error that the transport added, and the one it took over.
    pub own_error: f64,
    pub inherited_error: f64,
    /// What RustFlow knows about poles between its points.
    pub close_poles: String,
    /// Whether it tested how errors grow between its points.
    pub error_growth: String,
    /// The word of this transport alone.
    pub way: Word,
    /// How it converged; `None` if nothing was carried or if the errors were not tested here.
    #[serde(default)]
    pub convergence: Option<Convergence>,
    /// It crosses a physical threshold or leaves the physical region: a second real way is no test.
    #[serde(default)]
    pub outside: bool,
    /// With a second start event.
    #[serde(default)]
    pub two_starts: Option<TwoStarts>,
    /// Largest relative difference of an integral of this chart between the two starts, if it was above
    /// three times its errors. It is small enough for the chart and part of the stated errors now.
    #[serde(default)]
    pub difference: Option<f64>,
    /// The ways before it, on which the stored values came to the start, the last one first.
    pub start_ways: Vec<Link>,
    /// All of these are good.
    pub start_guarded: bool,
    /// The way is known to be regular, and `start_guarded`; or two starts of different origin agree.
    pub guarded: bool,
    /// Read from a folder of finished transports ([`Saved`](crate::saved::Saved)); the times are
    /// those of the run that made it.
    pub saved: bool,
}

impl TransportReport {
    /// Name of the stored event.
    pub(crate) fn node(&self) -> Option<&str> {
        self.start.split_whitespace().next()
    }

    /// The own flow on which the start values rest: that of their first stored point, or one there with
    /// which they were compared.
    fn origin(&self) -> Option<&str> {
        let first = self.start_ways.last().filter(|link| link.from.is_none())?;
        matches!(first.word, Word::OwnFlow | Word::Regular).then_some(&first.to)
    }

    pub(crate) fn two_origins(&self, other: &Self) -> bool {
        matches!((self.origin(), other.origin()), (Some(a), Some(b)) if a != b)
    }

    /// For the two transports of one system from two stored events whose results agree.
    pub(crate) fn agree(one: &mut Self, other: &mut Self) {
        let usable = |r: &Self| !r.outside && r.way != Word::Stopped && worst(&r.start_ways) != Word::Stopped;
        if !usable(one) || !usable(other) {
            return;
        }
        // The same numbers under two names, and a piece of the way that both share, test nothing.
        if one.node() == other.node() || one.steps > 1 && other.steps > 1 {
            (one.two_starts, other.two_starts) = (Some(TwoStarts::NotApart), Some(TwoStarts::NotApart));
            return;
        }
        // A comparison at a common first point says nothing of the ways after it.
        let two_origins = one.two_origins(other);
        // Without them a way stays good only if it is good by itself.
        for report in [one, other] {
            report.two_starts = Some(if two_origins { TwoStarts::AgreeFromTwoOrigins } else { TwoStarts::Agree });
            report.way = report.way.min(if two_origins { Word::Regular } else { Word::Converged });
            report.guarded |= two_origins;
        }
    }
}

/// Values and absolute errors, `[master][eps]`.
#[derive(Debug, Clone)]
pub struct Integrals {
    pub values: Vec<Vec<Complex>>,
    pub errors: Vec<Vec<f64>>,
    pub report: TransportReport,
}

impl Integrals {
    /// All ways on which these values came to `event`, the last one first.
    pub fn ways(&self, event: &str) -> Vec<Link> {
        let own = Link { from: Some(self.report.start.clone()), to: event.to_owned(), word: self.report.way };
        let own = (self.report.steps > 0).then_some(own);
        own.into_iter().chain(self.report.start_ways.iter().cloned()).collect()
    }

    /// For a way inside the physical region on which no physical threshold lies. It converged, or there
    /// would be no result. Nobody looked for singular surfaces on it, so it is not good.
    pub(crate) fn inside(mut self) -> Self {
        if self.report.way == Word::NotTested && self.report.convergence.is_some() {
            self.report.way = Word::Converged;
        }
        self
    }

    /// For a way that crosses a threshold or leaves the physical region: whatever was tested on it
    /// does not make it good.
    pub(crate) fn outside(mut self) -> Self {
        self.report.way = self.report.way.max(Word::NotTested);
        self.report.guarded = false;
        self.report.outside = true;
        self
    }

    /// The same numbers as the start of another transport. `invariants` as the system sees them.
    pub fn as_start(&self, event: &str, invariants: &[Rational; 5]) -> NodeValues {
        let text = |x: &rug::Float| x.to_string_radix(16, None);
        let relative = |(z, e): (&Complex, &f64)| {
            let size = modulus(z);
            if *e == 0.0 || size == 0.0 { 0.0 } else { e / size }
        };
        NodeValues {
            event: event.to_owned(),
            invariants: invariants.each_ref().map(ToString::to_string),
            values: self.values.iter().map(|m| m.iter().map(|z| [text(z.real()), text(z.imag())]).collect()).collect(),
            relative_errors: self.values.iter().zip(&self.errors).map(|(m, e)| m.iter().zip(e).map(relative).collect()).collect(),
            ways: self.ways(event),
        }
    }
}

/// What a chart asks for.
#[derive(Clone, Copy)]
pub struct Carry<'a> {
    pub event: &'a Event,
    /// Name of the stored event to start from, or [`NEAREST`](crate::grid::NEAREST) or
    /// [`NEXT_NEAREST`](crate::grid::NEXT_NEAREST).
    pub node: &'a str,
    /// For a second way: the start of the first one. If `node` means the same stored event, the next
    /// best one is taken, and the same one only if no other can serve.
    pub beside: Option<&'a str>,
    /// Relative digits of the transport.
    pub digits: u32,
    /// See [`crate::chart::Options::check`].
    pub check: bool,
    pub threads: usize,
    pub context: &'a RunContext,
    /// Transports that other charts at this event may have made.
    pub cache: &'a TransportCache,
}

/// Events on a common straight line, for which a chart can share its transports.
pub struct Along<'a> {
    pub events: &'a [Event],
    pub chord: &'a Chord,
    /// As in [`Carry`], with what follows.
    pub node: &'a str,
    pub beside: Option<&'a str>,
    pub digits: u32,
    pub check: bool,
    pub threads: usize,
    pub context: &'a RunContext,
    pub cache: &'a TransportCache,
}

impl Along<'_> {
    /// What the chart will ask for at an event of the chord.
    pub fn ask(&self, place: usize) -> Carry<'_> {
        let Self { events, chord, node, beside, digits, check, threads, context, cache } = *self;
        Carry { event: &events[chord.places[place].0], node, beside, digits, check, threads, context, cache }
    }
}

/// The integrals of a chart at an event, in the order of its masters.
#[derive(Debug, Clone)]
pub struct ChartIntegrals {
    /// `values[master][eps]`.
    pub values: Vec<Vec<Complex>>,
    /// Absolute, each integral with its own; [`MISSING`] for one that the data do not have.
    pub errors: Vec<Vec<f64>>,
    /// Relative digits that were asked of each integral, more for the systems that need more.
    pub digits: Vec<u32>,
    /// One for every transport.
    pub reports: Vec<TransportReport>,
}

/// A relative error of `10^-(digits - 3)` of an integral is small enough for a line: 1e-11 with the
/// usual 14 digits. Measured: lines then have 1e-9 and less.
const SPARE_DIGITS: u32 = 3;

impl ChartIntegrals {
    /// Compares the integrals from two stored events. A difference above three times the errors
    /// goes into the errors of both; the largest relative one is returned. It is refused if it is
    /// also above what the chart needs: integral, relative difference.
    pub(crate) fn compare(&mut self, other: &mut Self) -> std::result::Result<Option<f64>, (usize, f64)> {
        let (mut largest, mut refused) = (None, None);
        for (master, (x, y)) in self.values.iter().zip(&other.values).enumerate() {
            let enough = 10f64.powi(SPARE_DIGITS as i32 - self.digits[master].min(other.digits[master]) as i32);
            for (lane, (x, y)) in x.iter().zip(y).enumerate() {
                let (a, b) = (&mut self.errors[master][lane], &mut other.errors[master][lane]);
                let apart = distance(x, y);
                if apart <= 3.0 * (*a + *b) {
                    continue;
                }
                let relative = apart / modulus(x).max(modulus(y));
                (*a, *b) = (a.max(apart), b.max(apart));
                largest = largest.max(Some(Largest(relative)));
                if !(relative <= enough) {
                    refused = refused.max(Some((Largest(relative), master)));
                }
            }
        }
        match refused {
            Some((Largest(relative), master)) => Err((master, relative)),
            None => Ok(largest.map(|l| l.0)),
        }
    }
}

/// For the largest of some numbers; one that is no number is larger than all.
#[derive(Clone, Copy, PartialEq)]
struct Largest(f64);

impl Eq for Largest {}

impl PartialOrd for Largest {
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Largest {
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        self.0.abs().total_cmp(&other.0.abs())
    }
}

/// Error of an integral that the data do not have because no numerator needs it. Should a
/// coefficient need it after all, the error of the line is so large that the call refuses. It
/// is finite so that a coefficient zero leaves nothing behind.
pub const MISSING: f64 = 1e200;

/// Gives the integrals of a chart at an event.
pub trait IntegralSource: Send + Sync {
    /// Stored events from which this chart can start, the preferred one first.
    fn nodes(&self) -> Vec<String>;

    /// The transports that [`IntegralSource::at`] will take from the cache, each once. Nothing is
    /// carried here. Equal keys of two charts mean the same transport.
    fn transports(&self, ask: &Carry) -> Result<Vec<TransportKey>>;

    /// Makes one of them and leaves it in the cache.
    fn carry(&self, key: &TransportKey, ask: &Carry) -> Result<()>;

    /// The integrals for all values of eps of the chart. Transports that are not in the cache
    /// are made.
    fn at(&self, ask: &Carry) -> Result<ChartIntegrals>;

    /// Leaves the integrals at all events of a line in the cache, where one transport across it
    /// is cheaper than one to every event. Gives the forecast of the samples that this saves.
    fn along(&self, _line: &Along) -> Result<usize> {
        Ok(0)
    }
}

/// How far a way runs past a target where the equations have a zero: this part of its length. The
/// second one is for a true singular point close behind the target.
const PAST: [u32; 2] = [20, 200];

/// The differential equations of a chart as a record.
pub struct Transport {
    /// Name of the system, which decides its guard digits.
    pub system: String,
    pub record: SystemSource,
    /// Numbers of the masters in the record.
    pub functions: Vec<u32>,
}

impl Transport {
    /// Carries the integrals from a node to `target`, the invariants as the chart sees them.
    ///
    /// Errors of the node become part of the errors of the result. What nobody knows about
    /// poles between the points of the transport is written in the report, no more.
    ///
    /// If a denominator of the equations vanishes at `target`, the integrals are regular there
    /// as a rule, but a way cannot end there. Then it runs a little past the target, and the result is read inside
    /// of it, where RustFlow takes its points beside a zero.
    pub fn carry(&self, node: &NodeValues, target: &[Rational; 5], eps: &[Rational], digits: u32, check: bool, threads: usize, context: &RunContext) -> Result<Integrals> {
        let direct = if self.has_a_zero_at(target, &eps[0]) {
            Err(Error::at_a_zero("the matrix has a pole at the end of the way"))
        } else {
            self.carry_line(node, target, &[Rational::from(1)], eps, digits, check, threads, context).map(|mut all| all.remove(0))
        };
        match direct {
            // The second kind: so close to a zero that no digits are left. If it is something
            // else, the other way fails as well, and the first refusal counts.
            Err(why) if why.is_at_a_zero() || matches!(why, Error::Accuracy(_)) => {
                let mut second = None;
                for past in PAST {
                    match self.carry_past(node, target, past, eps, digits, check, threads, context) {
                        Err(Error::Interrupted) => return Err(Error::Interrupted),
                        Err(error) => second = second.or(Some(error)),
                        found => return found,
                    }
                }
                Err(match (why, second) {
                    (Error::Unsupported(why), Some(second)) => Error::Unsupported(format!("{why}; a way past the event: {second}")),
                    (why, _) => why,
                })
            }
            other => other,
        }
    }

    /// Whether a pivot of the record vanishes at this point, exactly (modulo two primes). Costs a
    /// tenth of one sample.
    fn has_a_zero_at(&self, target: &[Rational; 5], eps: &Rational) -> bool {
        self.record.control(&point(target), eps).is_err_and(|e| e.to_string().contains("vanishes at the point"))
    }

    /// A way that ends past the target by one part in `past`, read at the target.
    #[allow(clippy::too_many_arguments)]
    fn carry_past(&self, node: &NodeValues, target: &[Rational; 5], past: u32, eps: &[Rational], digits: u32, check: bool, threads: usize, context: &RunContext) -> Result<Integrals> {
        let mut end = target.clone();
        for (x, from) in end.iter_mut().zip(&node.invariants) {
            let step = (Rational::from(&*x) - fraction(from)?) / past;
            *x += step;
        }
        let place = Rational::from((past, past + 1));
        let mut all = self.carry_line(node, &end, &[place], eps, digits, check, threads, context)?;
        let mut found = all.remove(0);
        found.report.close_poles = format!("a zero of the equations at the event; read inside of a way that runs past it by 1/{past}");
        Ok(found)
    }

    /// One transport, several results: the integrals at `places`, parts of the straight way from
    /// the node (0) to `target` (1). Places before the end cost no further sample of the
    /// equations. RustFlow tests the growth of errors up to the end of the way only, so a result
    /// before the end is never `guarded` and its errors can be stated too small.
    #[allow(clippy::too_many_arguments)]
    pub fn carry_line(&self, node: &NodeValues, target: &[Rational; 5], places: &[Rational], eps: &[Rational], digits: u32, check: bool, threads: usize, context: &RunContext) -> Result<Vec<Integrals>> {
        let (begin, cpu) = (Instant::now(), thread_seconds());
        let stored = node;
        let name = &node.event;
        let (masters, count) = (self.functions.len(), eps.len());
        let sizes = stored.values.len() == masters
            && stored.relative_errors.len() == masters
            && stored.values.iter().all(|v| v.len() == count)
            && stored.relative_errors.iter().all(|v| v.len() == count);
        if !sizes {
            return Err(Error::Data(format!("the stored values at {name} have other sizes than the equations of this system; if the data are whole, a file in the folder for records belongs to another system: remove that folder, it is made again")));
        }
        let mut values = vec![Vec::with_capacity(masters); count];
        for master in &stored.values {
            for (lane, [re, im]) in master.iter().enumerate() {
                values[lane].push(Complex::with_val(WORKING_BITS, (hexadecimal(re)?, hexadecimal(im)?)));
            }
        }
        let from = [0, 1, 2, 3, 4].map(|i| fraction(&stored.invariants[i]));
        let [a, b, c, d, e] = from;
        let from = point(&[a?, b?, c?, d?, e?]);
        let worst = stored.relative_errors.iter().flatten().fold(0.0, |a: f64, b| a.max(*b));
        let stated = (-worst.max(1e-60).log10()).floor().max(1.0) as u32;
        let (mut boundary, tested) = self.record.start(&from, &lanes(eps), &values, stated)?;
        if tested.stated_too_much() {
            return Err(Error::Data(format!("{name}: the values break the relations between the integrals")));
        }
        // Every integral with its own error and not with the worst one.
        let number_of: HashMap<u32, usize> =
            self.functions.iter().enumerate().map(|(i, f)| (*f, i)).collect();
        for (function, unknown) in self.record.functions().iter().enumerate() {
            let place = *number_of.get(unknown).ok_or_else(|| Error::Data("unknown function of the transport".into()))?;
            for lane in 0..count {
                let size = modulus(&boundary.values[lane][function]);
                boundary.errors[lane][function] = size * stored.relative_errors[place][lane];
            }
        }
        let mut choice = CollocationOptions {
            digits,
            guard_digits: needs::guard(&self.system, digits),
            // With these a transport takes its first number of points (measured, 392 ways).
            reserve_digits: grid::RESERVE,
            // RustFlow's default of 16 costs 14 samples more, near a third of all. With two the stated
            // error was up to 5.8 times too small next to false poles in RustFlow's tests; in
            // 777,968 numbers of this process never. Numbers that are stored get the full test.
            check_points: if check { 16 } else { grid::CHECK },
            max_points: 400,
            start_errors: if check { StartErrors::SumOfModuli } else { StartErrors::Estimated },
            threads,
            ..Default::default()
        };
        let (mut spent, mut again) = (0, false);
        let carried = loop {
            let plan = plan(&self.record, &boundary, &point(target), &choice)?;
            let carried = transport(&self.record, &boundary, &plan, context)?;
            spent += carried.report.samples;
            if again || carried.report.shortfall != Some(Shortfall::Samples) {
                break carried;
            }
            // Errors of the start values above the goal end the search for more points early, and
            // the test points then find a defect that is larger still. Once more with the reserve
            // that RustFlow found to be needed, and three digits for its unevenness.
            choice.reserve_digits = choice.reserve_digits.max(carried.report.reserve_digits.ceil() as u32) + 3;
            // The other reason for this shortfall is rounding.
            choice.guard_digits += 8;
            again = true;
        };
        let report = &carried.report;
        let largest = |v: &[f64]| v.iter().fold(0.0, |a: f64, b| a.max(*b));
        let own = report.defect.iter().zip(&report.last_coefficients).map(|(a, b)| a + b).fold(0.0, f64::max);
        let refuse = |why: &str| Err(Error::Accuracy(format!("the transport from {name} {why}; its own error is {own:.1e}, {spent} samples")));
        // Only one shortfall is named, and it can hide another: these two say that the stated errors
        // mean nothing.
        if report.error_growth == ErrorGrowth::BeyondBinary64 || matches!(report.value_test, ValueTest::NotSettled | ValueTest::RepeatFailed(_)) {
            return refuse("has errors that cannot be stated");
        }
        match &report.shortfall {
            // Errors of the start values are part of the errors of the result. Poles and growth are
            // judged by `guarded`.
            None | Some(Shortfall::StartValues | Shortfall::ClosePoles) => {}
            // So are those of the transport itself. Whether they matter is seen in the sum of the
            // channel; a chart that spoils it is calculated again with more digits. Numbers that
            // will be stored have to reach what was asked for.
            Some(Shortfall::Samples | Shortfall::Points) if !check && own <= 10f64.powi(-(digits as i32) / 2) => {}
            Some(why) => return refuse(&format!("misses {digits} digits ({why:?})")),
        }
        let tested = matches!(report.close_poles, ClosePoles::Tested | ClosePoles::Resolved)
            && matches!(report.error_growth, ErrorGrowth::Tested);
        let summary = TransportReport {
            start: name.clone(),
            seconds: 0.0,
            cpu_seconds: 0.0,
            samples: spent,
            cells: report.cells,
            steps: 1,
            own_error: own,
            inherited_error: largest(&report.inherited),
            close_poles: format!("{:?}", report.close_poles),
            error_growth: format!("{:?}", report.error_growth),
            way: if tested { Word::Clear } else { Word::NotTested },
            convergence: Some(Convergence { cells: report.cells, samples: report.samples, own_error: own, pair: None }),
            outside: false,
            two_starts: None,
            difference: None,
            start_ways: stored.ways.clone(),
            start_guarded: stored.is_good(),
            guarded: tested && stored.is_good(),
            saved: false,
        };
        let summary = TransportReport { seconds: begin.elapsed().as_secs_f64(), cpu_seconds: thread_seconds() - cpu, ..summary };
        let result = |place: &Rational| {
            let there = if *place == 1 { carried.boundary.clone() } else { carried.solution.at(place)? };
            let end = self.record.all_values(&there)?;
            let values = (0..masters).map(|i| (0..count).map(|l| end.values[l][i].clone()).collect());
            let errors = (0..masters).map(|i| (0..count).map(|l| end.errors[l][i]).collect());
            let mut report = summary.clone();
            if *place != 1 {
                report.guarded = false;
                report.way = Word::NotTested;
                report.convergence = None;
                report.error_growth = "tested at the end of the way only".into();
            }
            Ok(Integrals { values: values.collect(), errors: errors.collect(), report })
        };
        places.iter().map(result).collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_result_carries_all_ways_before_it() {
        let link = |from: Option<&str>, to: &str, word| Link { from: from.map(String::from), to: to.into(), word };
        let report = |way: Word, before: Vec<Link>| TransportReport {
            start: before.first().map_or("unknown", |link| &link.to).into(),
            seconds: 0.0,
            cpu_seconds: 0.0,
            samples: 1,
            cells: 1,
            steps: 1,
            own_error: 0.0,
            inherited_error: 0.0,
            close_poles: String::new(),
            error_growth: String::new(),
            way,
            convergence: None,
            outside: false,
            two_starts: None,
            difference: None,
            start_guarded: worst(&before).is_good(),
            guarded: way.is_good() && worst(&before).is_good(),
            start_ways: before,
            saved: false,
        };
        let place = [1, 2, 3, 4, 5].map(Rational::from);
        let start = |way, before| Integrals { values: vec![], errors: vec![], report: report(way, before) }.as_start("X", &place);
        let own = link(None, "T2", Word::OwnFlow);
        let next = start(Word::Clear, vec![own.clone()]);
        assert_eq!(next.ways, [link(Some("T2"), "X", Word::Clear), own.clone()]);
        assert!(next.is_good());
        // A bad way is not forgotten behind a good one, and no history is no good one.
        assert!(!start(Word::NotTested, vec![own]).is_good());
        assert!(!start(Word::Clear, vec![link(Some("P"), "T2", Word::Crossed)]).is_good());
        assert!(!NodeValues { ways: vec![], ..next.clone() }.is_good());
        // The key of a saved transport changes with a word.
        let other = start(Word::Clear, vec![link(None, "T2", Word::NotTested)]);
        assert_ne!(guard(&next.ways), guard(&other.ways));

        // Two starts whose results agree.
        let (old, new, known) = (link(None, "P500", Word::OwnFlow), link(None, "N600", Word::Regular), link(None, "T2", Word::OwnFlow));
        let chain = |name: &str, first: &Link| vec![link(Some(&first.to), name, Word::Converged), first.clone()];
        let pair = |a: TransportReport, b: TransportReport| {
            let (mut a, mut b) = (a, b);
            TransportReport::agree(&mut a, &mut b);
            assert_eq!((a.two_starts, a.guarded), (b.two_starts, b.guarded));
            (a.two_starts, a.way, a.guarded)
        };
        let from = |before: Vec<Link>| report(Word::Converged, before);
        let two = (Some(TwoStarts::AgreeFromTwoOrigins), Word::Regular, true);
        let same = (Some(TwoStarts::Agree), Word::Converged, false);
        // N600 was compared with an own flow there; Q874 came from it and T2 from P500.
        assert_eq!(pair(from(vec![new.clone()]), from(chain("T2", &old))), two);
        // That says nothing of the way from N600 to Q874.
        assert_eq!(pair(from(vec![new.clone()]), from(chain("Q874", &new))), same);
        assert_eq!(pair(from(chain("M1", &known)), from(chain("T2", &old))), two);
        assert_eq!(pair(from(chain("D05", &old)), from(chain("T2", &old))), same);
        assert_eq!(pair(report(Word::NotTested, vec![]), from(chain("T2", &old))), same);
        // Two good starts of one origin: the last ways must be good by themselves.
        let clear = |name: &str| vec![link(Some("P500"), name, Word::Clear), old.clone()];
        assert_eq!(pair(from(vec![old.clone()]), from(clear("M1"))), same);
        assert_eq!(pair(report(Word::Clear, vec![old.clone()]), report(Word::Clear, clear("M1"))), (Some(TwoStarts::Agree), Word::Clear, true));
        // Nothing is said of a way over a threshold, nor of values that are known to be wrong.
        let outside = TransportReport { outside: true, ..report(Word::NotTested, vec![new.clone()]) };
        assert_eq!(pair(outside, from(chain("T2", &old))), (None, Word::NotTested, false));
        assert_eq!(pair(from(vec![new.clone()]), from(vec![link(Some("P500"), "T2", Word::Stopped), old.clone()])), (None, Word::Converged, false));
        // The same start under two names, and two ways that share their last piece.
        for first in [&old, &new] {
            for way in [Word::Converged, Word::Crossed, Word::NotTested] {
                let one = report(way, vec![first.clone()]);
                assert_eq!(pair(one.clone(), TransportReport { saved: true, ..one }), (Some(TwoStarts::NotApart), way, false));
                let line = |before| TransportReport { steps: 2, ..report(way, before) };
                assert_eq!(pair(line(vec![first.clone()]), line(chain("T2", &old))), (Some(TwoStarts::NotApart), way, false));
            }
        }
    }

    #[test]
    fn a_small_difference_of_two_starts_goes_into_the_errors_and_a_large_one_is_refused() {
        let chart = |x: f64, digits| ChartIntegrals {
            values: vec![vec![Complex::with_val(WORKING_BITS, 2)], vec![Complex::with_val(WORKING_BITS, 2.0 + x)], vec![Complex::new(WORKING_BITS)]],
            errors: vec![vec![1e-15], vec![1e-15], vec![MISSING]],
            digits: vec![14, digits, 14],
            reports: vec![],
        };
        let errors = |x: f64, digits| {
            let (mut a, mut b) = (chart(0.0, digits), chart(x, digits));
            let found = a.compare(&mut b);
            assert_eq!(a.errors[0][0], 1e-15);
            assert_eq!(a.errors, b.errors);
            (found, a.errors[1][0])
        };
        assert_eq!(errors(4e-15, 14), (Ok(None), 1e-15));
        let (found, error) = errors(2e-12, 14);
        assert!(found.unwrap().unwrap() < 1.1e-12 && (1.9e-12..2.1e-12).contains(&error));
        // Above 1e-11, and above 1e-15 for a system that has four digits more.
        assert!(matches!(errors(2e-10, 14).0, Err((1, x)) if x > 0.9e-10));
        assert!(errors(2e-12, 18).0.is_err());
        assert!(errors(f64::NAN, 14).0.is_err());
    }
}
