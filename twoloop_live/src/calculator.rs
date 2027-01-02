//! Many charts at one event.
use crate::chart::{Channel, Chart, Evaluation, Options, beside};
use crate::common::{caught, parallel};
use crate::error::{Error, Result};
use crate::integrals::{Carry, Integrals};
use crate::kinematics::Event;
use crate::saved::Saved;
use crate::schedule::{self, Need};
use crate::stored::Library;
use crate::zeros;
use crate::sum::{self, Series};
use rustflow::RunContext;
use std::borrow::Borrow;
use std::collections::{HashMap, HashSet};
use std::path::Path;
use std::sync::{Arc, Mutex, OnceLock};
use std::time::Instant;

/// What decides the result of a transport: digests of the equations and of the stored
/// integrals, the end point (exchanged as the system sees it), the values of eps and the digits.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct TransportKey {
    /// Name of the system, for people.
    pub system: String,
    pub equations: String,
    pub node: String,
    pub target: [rug::Rational; 5],
    pub eps: Vec<String>,
    pub digits: u32,
    /// Digest of what was known of the ways before the start, and the number of the test of the
    /// last way: a saved result with an older word is not found again.
    pub guard: String,
    /// Errors of the stored integrals in full ([`Options::check`]).
    pub check: bool,
    /// Number of integrals, for the order of the jobs.
    pub functions: usize,
}

type Slot = Arc<OnceLock<Result<Arc<Integrals>>>>;

/// The transports of one call. Charts that share equations, node and placement share them
/// too, across both channels.
#[derive(Default)]
pub struct TransportCache(Mutex<HashMap<TransportKey, Slot>>, Option<Saved>);

impl TransportCache {
    /// Every finished transport is written to `folder` at once, and one that is there is taken.
    pub fn with_folder(folder: &Path) -> Result<Self> {
        Ok(Self(Mutex::default(), Some(Saved::open(folder)?)))
    }

    /// The stored result, or that of `carry`; a second asker waits for the first one.
    pub(crate) fn get(&self, key: TransportKey, carry: impl FnOnce() -> Result<Integrals>) -> Result<Arc<Integrals>> {
        let slot = self.0.lock().expect("no panic in a transport").entry(key.clone()).or_default().clone();
        let make = || {
            let Some(saved) = &self.1 else { return carry() };
            if let Some(found) = saved.read(&key) {
                return Ok(found);
            }
            let found = carry()?;
            // The result is good without the file. A full disk costs the saving and not the run.
            if found.report.steps > 0 && let Err(why) = saved.write(&key, &found) {
                eprintln!("a transport of {} was not saved: {why}", key.system);
            }
            Ok(found)
        };
        slot.get_or_init(|| make().map(Arc::new)).clone()
    }

    /// Empty, with the folder of [`Options::save`] if there is one.
    pub(crate) fn of(options: &Options) -> Result<Self> {
        options.save.as_ref().map_or_else(|| Ok(Self::default()), |folder| Self::with_folder(folder))
    }

    /// Whether the folder has a file for this transport. It is read and tested only when it is taken.
    fn is_saved(&self, key: &TransportKey) -> bool {
        self.1.as_ref().is_some_and(|saved| saved.has(key))
    }

    /// Whether a result or a refusal is stored.
    pub(crate) fn has(&self, key: &TransportKey) -> bool {
        self.0.lock().expect("no panic in a transport").get(key).is_some_and(|slot| slot.get().is_some())
    }

    /// All results that are there.
    pub(crate) fn results(&self) -> Vec<(TransportKey, Arc<Integrals>)> {
        let all = self.0.lock().expect("no panic in a transport");
        all.iter().filter_map(|(key, slot)| Some((key.clone(), slot.get()?.as_ref().ok()?.clone()))).collect()
    }

    /// Number of different transports.
    pub fn len(&self) -> usize {
        self.0.lock().expect("no panic in a transport").len()
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }
}

/// Further digits of the integrals of a chart whose first result is not good enough for the sum.
const MORE_DIGITS: u32 = 14;

/// CPU seconds and bytes of a transport of `functions` integrals for eight values of eps, and
/// CPU seconds of a reduction for a byte of its memory. Rough: they only set the order of the jobs.
const TRANSPORT_SECONDS: f64 = 8e-4;
const TRANSPORT_BYTES: u64 = 4_000;
const REDUCTION_SECONDS: f64 = 8e-9;

/// All charts at an event, in the order of `charts`. The first refusal ends the call.
///
/// Every different transport and every chart is a job of its own. All transports start before
/// the first chart, both the longest first, so a chart waits at the end for running transports
/// only. The accuracy is asked of the whole channel ([`sum::judge`]) and not of every line: a small line
/// can have a larger error of its own size. `options.memory` limits what the running jobs are expected to need.
pub fn evaluate(charts: &[Chart], event: &Event, options: &Options, context: &RunContext) -> Result<Vec<Evaluation>> {
    let found = evaluate_open(charts, event, options, context)?;
    sum::judge(&found, options.accuracy)?;
    Ok(found)
}

/// The same without the test of the accuracy, so that one bad part does not take the others with
/// it. The caller has to ask [`sum::misses`] and to show what it says.
pub fn evaluate_open(charts: &[Chart], event: &Event, options: &Options, context: &RunContext) -> Result<Vec<Evaluation>> {
    let call = Call::new(event, options, context)?;
    let mut found = evaluate_once(charts, &call)?;
    repeat(charts, &call, &mut found, &|_, sum| options.accuracy * sum::size(sum))?;
    Ok(found)
}

/// What the steps of one call share. The transports stay in it, so none is carried twice.
pub struct Call<'a> {
    pub event: &'a Event,
    pub options: &'a Options,
    pub context: &'a RunContext,
    /// Where [`repeat`] finds the charts with all their values of eps, if the first step took
    /// one set of them ([`Library::one_set`]).
    pub fuller: Option<&'a Library>,
    cache: TransportCache,
}

impl<'a> Call<'a> {
    pub fn new(event: &'a Event, options: &'a Options, context: &'a RunContext) -> Result<Self> {
        let cache = TransportCache::of(options)?;
        Ok(Self { event, options, context, fuller: None, cache })
    }
}

/// Every chart once, with no look at the accuracy of the sums.
pub fn evaluate_once(charts: &[Chart], call: &Call) -> Result<Vec<Evaluation>> {
    let found = run(charts, call, call.options, Refusal::EndsTheCallUnlessAtAZero)?;
    beside_zeros(charts, call, call.options, found)?.into_iter().collect()
}

/// Charts that lie on a zero of a denominator, or have no digits left beside one, come from neighbours
/// of the event, all such charts together ([`zeros::evaluate`]). All others stay as they are.
fn beside_zeros<C: Borrow<Chart>>(charts: &[C], call: &Call, options: &Options, mut found: Vec<Result<Evaluation>>) -> Result<Vec<Result<Evaluation>>> {
    let why = |found: &Result<Evaluation>| match found {
        Ok(found) => zeros::no_digits_left(found),
        Err(error) => error.is_at_a_zero().then(|| error.clone()),
    };
    let places: Vec<(usize, Error)> = found.iter().enumerate().filter_map(|(i, found)| Some((i, why(found)?))).collect();
    let (some, refusals): (Vec<&Chart>, Vec<Error>) = places.iter().map(|(i, why)| (charts[*i].borrow(), why.clone())).unzip();
    for ((i, _), better) in places.into_iter().zip(zeros::evaluate(&some, &refusals, call, options)?) {
        match (&found[i], &better) {
            // The result at the event stays, with its errors.
            (Ok(_), Err(_)) => {}
            (Ok(before), Ok(better)) if sum::largest_error(before) <= sum::largest_error(better) => {}
            _ => found[i] = better,
        }
    }
    Ok(found)
}

/// A chart that was calculated once more, and what came of it.
#[derive(Debug, Clone, serde::Serialize)]
pub struct Again {
    pub chart: String,
    pub channel: Channel,
    /// Number of values of eps, and digits asked of the integrals.
    pub values_of_eps: usize,
    pub integral_digits: u32,
    /// Largest error in the sum of the channel before, and now.
    pub error_before: f64,
    pub error: Option<f64>,
    /// Why there is no new result. The one before stays, with its errors.
    pub refused: Option<String>,
}

/// What was tried for a chart, and the two parts of the error of the last try.
struct Tried {
    fuller: Option<Chart>,
    /// All values of eps are taken, or there are no more.
    all_eps: bool,
    more_digits: bool,
    cut: f64,
    rest: f64,
}

/// Charts that keep their channel from the `allowed` error (absolute, of the sum of
/// [`sum::by_channel`]) are calculated once more: with all their values of eps if the end of the
/// series is the larger part of their error and [`Call::fuller`] has more, with more digits of
/// the integrals if the rest is the larger part, since large terms cancel in a few charts; then
/// with both if the other part is the larger one now. `found` are the results of `charts` in the same order. What still misses after that is left so.
pub fn repeat<C: Borrow<Chart> + Sync>(charts: &[C], call: &Call, found: &mut [Evaluation], allowed: &dyn Fn(Channel, &Series) -> f64) -> Result<Vec<Again>> {
    if charts.len() != found.len() {
        return Err(Error::Internal("a result for every chart is needed".into()));
    }
    let mut tried: HashMap<usize, Tried> = HashMap::new();
    let mut log = vec![];
    // Every round changes one of two things in a chart, so two rounds do all there is.
    for _ in 0..2 {
        let spoilers = sum::spoilers(found, allowed);
        for place in &spoilers {
            tried.entry(*place).or_insert_with(|| {
                let (cut, rest) = sum::cut_and_rest([&found[*place]]);
                Tried { fuller: None, all_eps: call.fuller.is_none(), more_digits: false, cut, rest }
            });
        }
        // The charts that want more values of eps, read side by side.
        let wants = |t: &Tried| !t.all_eps && t.cut >= t.rest;
        let read = spoilers.iter().copied().filter(|i| wants(&tried[i])).collect::<Vec<_>>();
        let fuller = parallel(call.options.threads.max(1), read.len(), |i| {
            let chart = charts[read[i]].borrow().description();
            call.fuller.map_or(Ok(None), |library| library.fuller(chart.channel, &chart.name, chart.eps.len()))
        });
        let mut now = vec![];
        for (place, chart) in read.iter().zip(fuller) {
            let state = tried.get_mut(place).expect("entered above");
            state.all_eps = true;
            match chart {
                Ok(Some(chart)) => {
                    state.fuller = Some(chart);
                    now.push(*place);
                }
                Ok(None) => {}
                // The data of the other values of eps cannot be read: the result there is stays.
                Err(why) => {
                    let Evaluation { chart, channel, .. } = &found[*place];
                    let before = sum::largest_error(&found[*place]);
                    log.push(Again { chart: chart.clone(), channel: *channel, values_of_eps: 0, integral_digits: 0, error_before: before, error: None, refused: Some(why.to_string()) });
                }
            }
        }
        for place in spoilers {
            let state = tried.get_mut(&place).expect("entered above");
            if !now.contains(&place) && !state.more_digits && !(state.cut > state.rest) {
                state.more_digits = true;
                now.push(place);
            }
        }
        if now.is_empty() {
            break;
        }
        for more_digits in [false, true] {
            let group = now.iter().copied().filter(|i| tried[i].more_digits == more_digits).collect::<Vec<_>>();
            if group.is_empty() {
                continue;
            }
            let digits = call.options.integral_digits + if more_digits { MORE_DIGITS } else { 0 };
            let options = Options { integral_digits: digits, ..call.options.clone() };
            let again = group.iter().map(|i| tried[i].fuller.as_ref().unwrap_or(charts[*i].borrow())).collect::<Vec<_>>();
            let counts = again.iter().map(|c| c.description().eps.len()).collect::<Vec<_>>();
            let results = run(&again, call, &options, Refusal::EndsTheChart)?;
            let results = beside_zeros(&again, call, &options, results)?;
            for ((place, values_of_eps), better) in group.into_iter().zip(counts).zip(results) {
                let before = &mut found[place];
                let error_before = sum::largest_error(before);
                let (chart, channel) = (before.chart.clone(), before.channel);
                let (error, refused) = match better {
                    Ok(better) => {
                        let error = sum::largest_error(&better);
                        let state = tried.get_mut(&place).expect("entered above");
                        (state.cut, state.rest) = sum::cut_and_rest([&better]);
                        // One that is not better leaves the result before, with its stated errors.
                        if error < error_before {
                            *before = better;
                        }
                        (Some(error), None)
                    }
                    Err(why) => (None, Some(why.to_string())),
                };
                log.push(Again { chart, channel, values_of_eps, integral_digits: digits, error_before, error, refused });
            }
        }
    }
    Ok(log)
}

/// The same as [`evaluate_once`], but a refused chart does not stop the others. The caller has to
/// say that a sum lacks it.
pub fn evaluate_once_each(charts: &[Chart], call: &Call) -> Result<Vec<Result<Evaluation>>> {
    let found = run(charts, call, call.options, Refusal::EndsTheChart)?;
    beside_zeros(charts, call, call.options, found)
}

/// Charts for themselves: a refusal ends one chart only, and the accuracy is asked of every line.
pub fn evaluate_each(charts: &[Chart], event: &Event, options: &Options, context: &RunContext) -> Result<Vec<Result<Evaluation>>> {
    run(charts, &Call::new(event, options, context)?, options, Refusal::EndsTheChartAlsoForALine)
}

/// A job of a call, for a look at it before it runs.
#[derive(Debug, Clone, serde::Serialize)]
pub struct Job {
    /// `transport` or `chart`.
    pub kind: &'static str,
    /// The chart, or the system, its number of integrals, the start and the first value of eps.
    pub name: String,
    /// Roughly expected CPU seconds and bytes, as the order of the jobs uses them.
    pub cpu_seconds: f64,
    pub memory: u64,
    /// A transport that [`Options::save`] has already: it costs next to nothing.
    pub saved: bool,
}

/// Is told what a call does, for a display with the time left. All methods are called from
/// the threads of the call and must return at once.
pub trait Watch: Send + Sync {
    /// A step of a whole channel begins ([`crate::whole`]).
    fn step(&self, _name: &str) {}
    /// Before the first job. Charts that are repeated with more digits come as a second list.
    fn planned(&self, _jobs: &[Job]) {}
    /// Job number `job` of the last list is done; CPU seconds of its thread.
    fn finished(&self, _job: usize, _cpu_seconds: f64) {}
}

/// A [`Watch`] as it stands in [`Options`].
#[derive(Clone)]
pub struct Watching(pub Arc<dyn Watch>);

impl std::fmt::Debug for Watching {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("Watching")
    }
}

/// The jobs of [`evaluate`] in the order in which they are listed; nothing is calculated.
pub fn plan(charts: &[Chart], event: &Event, options: &Options) -> Result<Vec<Job>> {
    let cache = TransportCache::of(options)?;
    let (transports, needs) = jobs(charts, event, options, &RunContext::default(), &cache)?;
    Ok(listed(charts, &transports, &needs, &cache))
}

fn listed<C: Borrow<Chart>>(charts: &[C], transports: &[Wanted], needs: &[Need], cache: &TransportCache) -> Vec<Job> {
    let job = |(i, need): (usize, &Need)| Job {
        kind: kind(i, transports.len()),
        name: name(charts, transports, i),
        cpu_seconds: need.cost,
        memory: need.memory,
        saved: transports.get(i).is_some_and(|t| cache.is_saved(&t.2)),
    };
    needs.iter().enumerate().map(job).collect()
}

fn name<C: Borrow<Chart>>(charts: &[C], transports: &[Wanted], job: usize) -> String {
    transports.get(job).map_or_else(|| charts[job - transports.len()].borrow().description().name.clone(), transport_name)
}

fn kind(job: usize, transports: usize) -> &'static str {
    if job < transports { "transport" } else { "chart" }
}

/// Number of a chart that needs it, start, key.
type Wanted = (usize, String, TransportKey);

fn transport_name((_, node, key): &Wanted) -> String {
    format!("{}/{}/{node}/{}/{}", key.system, key.functions, &key.node[..8.min(key.node.len())], key.eps[0])
}

/// All different transports, and what they and after them the charts need.
fn jobs<C: Borrow<Chart>>(charts: &[C], event: &Event, options: &Options, context: &RunContext, cache: &TransportCache) -> Result<(Vec<Wanted>, Vec<Need>)> {
    let mut transports = vec![];
    let mut known = HashSet::new();
    for (number, chart) in charts.iter().enumerate() {
        for (node, key) in chart.borrow().transports(event, options, context, cache)? {
            if known.insert(key.clone()) {
                transports.push((number, node, key));
            }
        }
    }
    let size = |n: usize| (n * n).max(1);
    let mut needs = vec![];
    for (_, _, key) in &transports {
        let n = size(key.functions);
        needs.push(Need { urgent: true, cost: n as f64 * TRANSPORT_SECONDS, memory: n as u64 * TRANSPORT_BYTES });
    }
    for chart in charts {
        let memory = chart.borrow().memory();
        needs.push(Need { urgent: false, cost: memory as f64 * REDUCTION_SECONDS, memory });
    }
    Ok((transports, needs))
}

/// CPU seconds of this thread, and resident GiB of the program; zero where the system does not
/// tell.
fn used() -> (f64, f64) {
    let first = |file: &str, field: usize| -> Option<f64> {
        std::fs::read_to_string(file).ok()?.split_whitespace().nth(field)?.parse().ok()
    };
    let cpu = first("/proc/thread-self/schedstat", 0).unwrap_or(0.0) / 1e9;
    (cpu, first("/proc/self/statm", 1).unwrap_or(0.0) * 4096.0 / (1u64 << 30) as f64)
}

/// What a refused chart does to the others, and whether the accuracy is asked of every line.
#[derive(Clone, Copy, PartialEq)]
enum Refusal {
    /// [`zeros::evaluate`] can do something about a zero.
    EndsTheCallUnlessAtAZero,
    EndsTheChart,
    /// [`Options::accuracy`] is asked of every line, as in [`Chart::evaluate`].
    EndsTheChartAlsoForALine,
}

/// `options` stand in place of those of the call.
fn run<C: Borrow<Chart> + Sync>(charts: &[C], call: &Call, options: &Options, refusal: Refusal) -> Result<Vec<Result<Evaluation>>> {
    let begin = Instant::now();
    let Call { event, context, cache, .. } = call;
    // Finished charts of an earlier call need neither their transports nor a job.
    let keys = match &cache.1 {
        Some(_) => charts.iter().map(|c| c.borrow().key(event, options, context, cache)).collect::<Result<Vec<_>>>()?,
        None => charts.iter().map(|_| None).collect(),
    };
    let take = |key: &Option<String>| cache.1.as_ref()?.read_chart(key.as_ref()?);
    let mut ready = keys.iter().map(take).collect::<Vec<Option<Evaluation>>>();
    let open = (0..charts.len()).filter(|i| ready[*i].is_none()).collect::<Vec<_>>();
    let given = charts;
    let charts = open.iter().map(|i| given[*i].borrow()).collect::<Vec<&Chart>>();
    let keep = |chart: usize, found: &Evaluation| {
        if let (Some(saved), Some(key)) = (&cache.1, &keys[open[chart]])
            && let Err(why) = saved.write_chart(key, found)
        {
            eprintln!("the chart {} was not saved: {why}", found.chart);
        }
    };
    let threads = options.threads.max(1);
    let (transports, needs) = jobs(&charts, event, options, context, cache)?;
    let each = Options { threads: (threads / needs.len().max(1)).max(1), ..options.clone() };
    if let Some(Watching(watch)) = &options.watch {
        watch.planned(&listed(&charts, &transports, &needs, cache));
    }
    let measured = options.log || options.watch.is_some();
    let log = |job: usize, from: f64, cpu: f64, refused: Option<&Error>| {
        if !measured {
            return;
        }
        let (now, memory) = used();
        if let Some(Watching(watch)) = &options.watch {
            watch.finished(job, now - cpu);
        }
        if options.log {
            let name = name(&charts, &transports, job);
            let end = begin.elapsed().as_secs_f64();
            let expected = needs[job].memory as f64 / (1u64 << 30) as f64;
            let (kind, state) = (kind(job, transports.len()), refused.map_or_else(|| "done".into(), |e| format!("refused ({e})")));
            eprintln!("{kind} {name} {state} cpu {:.2} elapsed {:.2} expected {expected:.2} resident {memory:.2} at {end:.1}", now - cpu, end - from);
        }
    };
    let found = schedule::run(&needs, threads, options.memory, context, |job| {
        let (from, cpu) = (begin.elapsed().as_secs_f64(), if measured { used().0 } else { 0.0 });
        let Some((number, node, key)) = transports.get(job) else {
            let chart = charts[job - transports.len()];
            let found = if refusal == Refusal::EndsTheChartAlsoForALine {
                caught(|| chart.evaluate_with(event, &each, context, cache))
            } else {
                caught(|| chart.evaluate_open(event, &each, context, cache))
            };
            if let Ok(found) = &found {
                keep(job - transports.len(), found);
            }
            log(job, from, cpu, found.as_ref().err());
            return match found {
                Err(error) if refusal == Refusal::EndsTheCallUnlessAtAZero && !error.is_at_a_zero() => Err(error),
                found => Ok(Some(found)),
            };
        };
        let starts = charts[*number].starts(options)?;
        let second = starts.iter().position(|s| s == node).unwrap_or(0);
        let ask = Carry { event, node, beside: beside(&starts, second), digits: options.integral_digits, check: options.check, threads: each.threads, context, cache };
        // The cache keeps a failure for the charts that need this transport.
        let carried = caught(|| charts[*number].carry(key, &ask));
        log(job, from, cpu, carried.as_ref().err());
        match carried {
            Err(error) if refusal == Refusal::EndsTheCallUnlessAtAZero && !error.is_at_a_zero() => Err(error),
            _ => Ok(None),
        }
    });
    let mut made = found?.into_iter().flatten();
    let judged = |i: usize, e: Evaluation| if refusal == Refusal::EndsTheChartAlsoForALine { given[i].borrow().judge(e, options.accuracy) } else { Ok(e) };
    let all = ready.iter_mut().enumerate().map(|(i, r)| r.take().map(|e| judged(i, e)).or_else(|| made.next()));
    all.collect::<Option<Vec<_>>>().ok_or_else(|| Error::Internal("a chart was lost".into()))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::chart::Description;
    use crate::coefficients::{CoefficientSource, Coefficients};
    use crate::integrals::{ChartIntegrals, IntegralSource};
    use rug::Rational;

    /// Coefficients that end in a panic, on a thread of their own if there are several, or are refused.
    struct Broken(bool);

    impl CoefficientSource for Broken {
        fn at(&self, _: &Event, _: &[Rational], _: usize, _: &RunContext) -> Result<Coefficients> {
            if self.0 { panic!("row {} is empty", 7) } else { Err(Error::Accuracy("as it should be".into())) }
        }
        fn memory(&self, _: usize) -> u64 {
            1
        }
    }

    struct Nothing;

    impl IntegralSource for Nothing {
        fn nodes(&self) -> Vec<String> {
            vec!["N".into()]
        }
        fn transports(&self, _: &Carry) -> Result<Vec<TransportKey>> {
            Ok(vec![])
        }
        fn carry(&self, _: &TransportKey, _: &Carry) -> Result<()> {
            Ok(())
        }
        fn at(&self, _: &Carry) -> Result<ChartIntegrals> {
            Ok(ChartIntegrals { values: vec![], errors: vec![], digits: vec![], reports: vec![] })
        }
    }

    #[test]
    fn a_fault_in_one_chart_refuses_that_chart_alone() {
        let chart = |name: &str, broken| {
            let eps: Vec<String> = (1..=4).flat_map(|n| [format!("{n}/701"), format!("-{n}/701")]).collect();
            let description = Description {
                name: name.into(), channel: Channel::Quarks, placement: crate::kinematics::Placement::Identity, masters: vec![], transport_functions: vec![],
                reduction_unknowns: vec![], sectors: vec![], eps, numerators: vec![], lines: vec![], nodes: vec!["N".into()], files: Default::default(),
            };
            Chart::from_parts(description, Box::new(Broken(broken)), Box::new(Nothing)).unwrap()
        };
        let event = Event::new(["12", "-147/50", "-19/5", "-399/100", "-73/25"].map(|x| x.parse().unwrap()), Rational::from((1733, 10))).unwrap();
        let charts = [chart("A", false), chart("B", true), chart("C", false)];
        for threads in [1, 2, 8] {
            let options = Options { threads, ..Default::default() };
            let found = evaluate_each(&charts, &event, &options, &RunContext::default()).unwrap();
            let why: Vec<String> = found.into_iter().map(|f| f.map(|_| ()).unwrap_err().to_string()).collect();
            assert_eq!([&why[0], &why[2]], ["accuracy: as it should be"; 2], "{why:?}");
            assert!(why[1].contains("a fault of the program") && why[1].contains("row 7 is empty"), "{why:?}");
        }
    }
}
