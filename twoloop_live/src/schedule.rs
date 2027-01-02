//! Many jobs of different cost on a few threads: the longest first, under a limit of memory.
use crate::error::{Error, Result};
use rustflow::RunContext;
use std::sync::{Condvar, Mutex};

/// What a job is expected to need. Wrong numbers cost time or memory, never a result.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Need {
    /// Before all jobs that are not.
    pub urgent: bool,
    /// In any unit that is the same for all jobs.
    pub cost: f64,
    /// Bytes at the same time.
    pub memory: u64,
}

struct State {
    /// Waiting jobs, the cheapest first.
    waiting: Vec<usize>,
    free: u64,
    failed: bool,
}

/// Runs job `i` for every entry of `needs`; results in the order of `needs`. A free thread
/// takes the costliest job that fits into the memory that is left; a job that needs more than
/// `memory` runs alone. After the first failure no new job starts, and the error
/// of the first failed job in the order of `needs` is returned.
pub fn run<T: Send>(
    needs: &[Need],
    threads: usize,
    memory: u64,
    context: &RunContext,
    job: impl Fn(usize) -> Result<T> + Sync,
) -> Result<Vec<T>> {
    let mut waiting = (0..needs.len()).collect::<Vec<_>>();
    waiting.sort_by(|&a, &b| needs[a].urgent.cmp(&needs[b].urgent).then(needs[a].cost.total_cmp(&needs[b].cost)).then(b.cmp(&a)));
    let state = Mutex::new(State { waiting, free: memory, failed: false });
    let change = Condvar::new();
    let results = Mutex::new((0..needs.len()).map(|_| None).collect::<Vec<Option<Result<T>>>>());
    // A job in a panic must not leave the others waiting.
    struct Done<'a>(&'a Mutex<State>, &'a Condvar, u64, bool);
    impl Drop for Done<'_> {
        fn drop(&mut self) {
            let mut state = self.0.lock().unwrap_or_else(|e| e.into_inner());
            state.free += self.2;
            state.failed |= !self.3;
            self.1.notify_all();
        }
    }
    let worker = || {
        loop {
            let mut now = state.lock().unwrap_or_else(|e| e.into_inner());
            let (number, taken) = loop {
                if now.failed || now.waiting.is_empty() {
                    return;
                }
                let fits = now.waiting.iter().rposition(|&i| needs[i].memory.min(memory) <= now.free);
                if let Some(place) = fits {
                    let number = now.waiting.remove(place);
                    let taken = needs[number].memory.min(memory);
                    now.free -= taken;
                    break (number, taken);
                }
                now = change.wait(now).unwrap_or_else(|e| e.into_inner());
            };
            drop(now);
            let mut done = Done(&state, &change, taken, false);
            let result = context.cancellation.check().map_err(Error::from).and_then(|()| job(number));
            done.3 = result.is_ok();
            results.lock().unwrap_or_else(|e| e.into_inner())[number] = Some(result);
        }
    };
    std::thread::scope(|scope| {
        for _ in 1..threads.min(needs.len()) {
            scope.spawn(worker);
        }
        worker();
    });
    let results = results.into_inner().unwrap_or_else(|e| e.into_inner());
    let mut values = Vec::with_capacity(results.len());
    for result in results {
        match result {
            Some(Ok(value)) => values.push(value),
            Some(Err(error)) => return Err(error),
            // Not started because of a failure that comes later in the list.
            None => {}
        }
    }
    if values.len() != needs.len() {
        return Err(Error::Internal("a job was not run".into()));
    }
    Ok(values)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::atomic::{AtomicU64, Ordering::SeqCst};
    use std::time::Duration;

    #[test]
    fn longest_first_within_the_memory_and_in_the_old_order() {
        let needs = (0..40u64).map(|i| Need { urgent: false, cost: (i * 7 % 40) as f64, memory: i % 5 + 1 }).collect::<Vec<_>>();
        let (used, most, order) = (AtomicU64::new(0), AtomicU64::new(0), Mutex::new(vec![]));
        for threads in [1, 4] {
            order.lock().unwrap().clear();
            let found = run(&needs, threads, 7, &RunContext::default(), |i| {
                order.lock().unwrap().push(needs[i].cost);
                let now = used.fetch_add(needs[i].memory, SeqCst) + needs[i].memory;
                most.fetch_max(now, SeqCst);
                std::thread::sleep(Duration::from_millis(1));
                used.fetch_sub(needs[i].memory, SeqCst);
                Ok(i * i)
            });
            assert_eq!(found.unwrap(), (0..40).map(|i| i * i).collect::<Vec<_>>());
            if threads == 1 {
                assert!(order.lock().unwrap().is_sorted_by(|a, b| a >= b));
            }
        }
        assert!(most.load(SeqCst) <= 7);
    }

    #[test]
    fn a_job_above_the_limit_runs_and_a_failure_ends_the_rest() {
        let large = [Need { urgent: false, cost: 1.0, memory: 100 }, Need { urgent: false, cost: 2.0, memory: 1 }];
        assert_eq!(run(&large, 3, 10, &RunContext::default(), Ok).unwrap(), [0, 1]);
        let needs = [Need { urgent: false, cost: 1.0, memory: 1 }; 20];
        let found = run(&needs, 2, 10, &RunContext::default(), |i| {
            if i == 3 { Err(Error::Internal("three".into())) } else { Ok(i) }
        });
        assert!(matches!(found, Err(Error::Internal(why)) if why == "three"));
    }
}
