//! What a running evaluation tells its caller, and how the caller stops it.
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};
use std::time::Instant;

/// Shared between the evaluation and the thread that waits for it.
pub struct Monitor {
    stop: Arc<AtomicBool>,
    done: AtomicUsize,
    total: AtomicUsize,
    points: AtomicUsize,
    detail: Mutex<String>,
    start: Instant,
}

/// The state at one moment.
#[derive(Clone, Debug)]
pub struct Snapshot {
    /// Calculations finished and planned; one calculation is one set of terms at one point.
    pub done: usize,
    pub total: usize,
    pub points: usize,
    /// What was started last.
    pub detail: String,
    pub cancelled: bool,
    pub elapsed: f64,
}

impl Default for Monitor {
    fn default() -> Self {
        Self {
            stop: Arc::default(),
            done: AtomicUsize::new(0),
            total: AtomicUsize::new(0),
            points: AtomicUsize::new(0),
            detail: Mutex::default(),
            start: Instant::now(),
        }
    }
}

impl Monitor {
    pub fn new() -> Self {
        Self::default()
    }
    /// Asks the evaluation to stop. It does so within about a second, and returns `Error::Cancelled`.
    pub fn cancel(&self) {
        self.stop.store(true, Ordering::Relaxed);
    }
    pub fn is_cancelled(&self) -> bool {
        self.stop.load(Ordering::Relaxed)
    }
    /// The flag itself, for a library that looks at it on its own.
    pub fn flag(&self) -> &Arc<AtomicBool> {
        &self.stop
    }
    pub fn snapshot(&self) -> Snapshot {
        Snapshot {
            done: self.done.load(Ordering::Relaxed),
            total: self.total.load(Ordering::Relaxed),
            points: self.points.load(Ordering::Relaxed),
            detail: self.detail.lock().unwrap_or_else(|e| e.into_inner()).clone(),
            cancelled: self.is_cancelled(),
            elapsed: self.start.elapsed().as_secs_f64(),
        }
    }
    pub(super) fn plan(&self, points: usize, total: usize) {
        self.points.store(points, Ordering::Relaxed);
        self.total.store(total, Ordering::Relaxed);
    }
    pub(super) fn started(&self, what: String) {
        *self.detail.lock().unwrap_or_else(|e| e.into_inner()) = what;
    }
    pub(super) fn finished_one(&self) {
        self.done.fetch_add(1, Ordering::Relaxed);
    }
}
