//! Many charts at one event.
use crate::chart::{Chart, Evaluation, Options};
use crate::error::Result;
use crate::integrals::{Carry, Integrals};
use crate::kinematics::Event;
use crate::saved::Saved;
use crate::schedule::{self, Need};
use crate::sum;
use rustflow::RunContext;
use std::borrow::Borrow;
use std::collections::{HashMap, HashSet};
use std::path::Path;
use std::sync::{Arc, Mutex, OnceLock};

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
    let mut found = run(charts, event, options, context, true)?.into_iter().collect::<Result<Vec<_>>>()?;
    // In a few charts large terms cancel, and the usual digits leave too little. Only these again.
    let again = sum::spoilers(&found, options.accuracy);
    if !again.is_empty() {
        let charts = again.iter().map(|i| &charts[*i]).collect::<Vec<_>>();
        let more = Options { integral_digits: options.integral_digits + MORE_DIGITS, ..options.clone() };
        for (place, better) in again.into_iter().zip(run(&charts, event, &more, context, false)?) {
            // One that fails or is not better leaves the first result, with its stated errors.
            if let Ok(better) = better && sum::largest_error(&better) < sum::largest_error(&found[place]) {
                found[place] = better;
            }
        }
    }
    Ok(found)
}

/// The same, but a refusal ends one chart only. For tests: a sum needs all charts.
pub fn evaluate_each(charts: &[Chart], event: &Event, options: &Options, context: &RunContext) -> Result<Vec<Result<Evaluation>>> {
    run(charts, event, options, context, false)
}

fn run<C: Borrow<Chart> + Sync>(charts: &[C], event: &Event, options: &Options, context: &RunContext, stop: bool) -> Result<Vec<Result<Evaluation>>> {
    let cache = options.save.as_ref().map_or_else(|| Ok(TransportCache::default()), |folder| TransportCache::with_folder(folder))?;
    let threads = options.threads.max(1);
    let mut transports = vec![];
    let mut known = HashSet::new();
    for (number, chart) in charts.iter().enumerate() {
        for (node, key) in chart.borrow().transports(event, options, context, &cache)? {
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
    let each = Options { threads: (threads / needs.len().max(1)).max(1), ..options.clone() };
    let found = schedule::run(&needs, threads, options.memory, context, |job| {
        let Some((number, node, key)) = transports.get(job) else {
            let chart = charts[job - transports.len()].borrow();
            return if stop {
                chart.evaluate_open(event, &each, context, &cache).map(|e| Some(Ok(e)))
            } else {
                Ok(Some(chart.evaluate_with(event, &each, context, &cache)))
            };
        };
        let ask = Carry { event, node, digits: options.integral_digits, check: options.check, threads: each.threads, context, cache: &cache };
        // The cache keeps a failure for the charts that need this transport.
        match charts[*number].borrow().carry(key, &ask) {
            Err(error) if stop => Err(error),
            _ => Ok(None),
        }
    });
    Ok(found?.into_iter().flatten().collect())
}
