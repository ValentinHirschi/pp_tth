//! Many charts at one event.
use crate::chart::{Chart, Evaluation, Options};
use crate::common::parallel;
use crate::error::Result;
use crate::integrals::Integrals;
use crate::kinematics::Event;
use rustflow::RunContext;
use std::collections::HashMap;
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
}

type Slot = Arc<OnceLock<Result<Arc<Integrals>>>>;

/// The transports of one call. Charts that share equations, node and placement share them
/// too, across both channels.
#[derive(Default)]
pub struct TransportCache(Mutex<HashMap<TransportKey, Slot>>);

impl TransportCache {
    /// The stored result, or that of `carry`; a second asker waits for the first one.
    pub(crate) fn get(&self, key: TransportKey, carry: impl FnOnce() -> Result<Integrals>) -> Result<Arc<Integrals>> {
        let slot = self.0.lock().expect("no panic in a transport").entry(key).or_default().clone();
        slot.get_or_init(|| carry().map(Arc::new)).clone()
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

/// All charts at an event, in the order of `charts`. The first refusal ends the call.
pub fn evaluate(charts: &[Chart], event: &Event, options: &Options, context: &RunContext) -> Result<Vec<Evaluation>> {
    let cache = TransportCache::default();
    let threads = options.threads.max(1);
    let at_once = threads.min(charts.len()).max(1);
    let each = Options { threads: threads / at_once, ..options.clone() };
    let found = parallel(at_once, charts.len(), |i| {
        context.cancellation.check()?;
        charts[i].evaluate_with(event, &each, context, &cache)
    });
    found.into_iter().collect()
}
