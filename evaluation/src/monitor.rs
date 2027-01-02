//! What a running evaluation tells its caller, and how the caller stops it.
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::{Arc, Mutex, MutexGuard};
use std::time::Instant;

/// Shared between the evaluation and the thread that waits for it.
pub struct Monitor {
    stop: Arc<AtomicBool>,
    done: AtomicUsize,
    total: AtomicUsize,
    points: AtomicUsize,
    detail: Mutex<String>,
    forecast: Arc<Forecast>,
    /// Plain lines for the caller, each once, and those not yet read.
    said: Mutex<(Vec<String>, usize)>,
    start: Instant,
}

/// The state at one moment.
#[derive(Clone, Debug)]
pub struct Snapshot {
    /// Calculations finished and planned; one calculation is one set of terms at one point.
    pub done: usize,
    pub total: usize,
    pub points: usize,
    /// What was started last, and how far a long calculation is.
    pub detail: String,
    /// Forecast of the seconds left, once a long calculation has an idea of it.
    pub left: Option<f64>,
    pub cancelled: bool,
    pub elapsed: f64,
}

impl Snapshot {
    /// Share of the work that is done: by time if there is a forecast, else by number of calculations.
    pub fn fraction(&self) -> Option<f64> {
        match self.left {
            Some(left) => Some(self.elapsed / (self.elapsed + left)),
            None => (self.total > 0).then(|| self.done as f64 / self.total as f64),
        }
    }
}

impl Default for Monitor {
    fn default() -> Self {
        Self {
            stop: Arc::default(),
            done: AtomicUsize::new(0),
            total: AtomicUsize::new(0),
            points: AtomicUsize::new(0),
            detail: Mutex::default(),
            forecast: Arc::default(),
            said: Mutex::default(),
            start: Instant::now(),
        }
    }
}

impl Monitor {
    pub fn new() -> Self {
        Self::default()
    }
    /// Asks the evaluation to stop. It returns `Error::Cancelled`, within about a second and in the complete two-loop part when the
    /// running jobs look at the flag.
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
    /// For a long calculation that tells how far it is.
    pub fn forecast(&self) -> &Arc<Forecast> {
        &self.forecast
    }
    /// Lines that came since the last time: to be shown at once, neither warnings nor errors.
    pub fn lines(&self) -> Vec<String> {
        let mut said = lock(&self.said);
        let (lines, read) = &mut *said;
        lines.split_at(std::mem::replace(read, lines.len())).1.to_vec()
    }
    pub(super) fn say(&self, line: &str) {
        let mut said = lock(&self.said);
        if !said.0.iter().any(|l| l == line) { said.0.push(line.into()); }
    }
    pub fn snapshot(&self) -> Snapshot {
        let (done, total) = (self.done.load(Ordering::Relaxed), self.total.load(Ordering::Relaxed));
        let mut detail = lock(&self.detail).clone();
        let mut left = None;
        if let Some(s) = self.forecast.state() {
            detail = format!("{detail}: {}", s.text);
            // The long calculations come last and one after the other: those after this one take as long as it.
            let after = total.saturating_sub(done + 1) as f64;
            left = s.left.map(|l| l + after * (s.elapsed + l));
        }
        Snapshot { done, total, points: self.points.load(Ordering::Relaxed), detail, left, cancelled: self.is_cancelled(), elapsed: self.start.elapsed().as_secs_f64() }
    }
    pub(super) fn plan(&self, points: usize, total: usize) {
        self.points.store(points, Ordering::Relaxed);
        self.total.store(total, Ordering::Relaxed);
    }
    pub(super) fn started(&self, what: String) {
        *lock(&self.detail) = what;
    }
    pub(super) fn finished_one(&self) {
        self.forecast.clear();
        self.done.fetch_add(1, Ordering::Relaxed);
    }
}

fn lock<T>(x: &Mutex<T>) -> MutexGuard<'_, T> {
    x.lock().unwrap_or_else(|e| e.into_inner())
}

/// How far one long calculation is, and when it will end.
#[derive(Default)]
pub struct Forecast(Mutex<Option<Long>>);

struct Long {
    start: Instant,
    step: String,
    work: Option<Work>,
}

/// The jobs of the longest step.
struct Work {
    start: Instant,
    /// Kind, expected CPU seconds (0 for one that is saved), and those that it took.
    jobs: Vec<(&'static str, f64, Option<f64>)>,
    /// CPU seconds of the program so far, and at the start.
    cpu: fn() -> f64,
    before: f64,
}

struct Far {
    text: String,
    left: Option<f64>,
    elapsed: f64,
}

impl Forecast {
    /// The next step begins; before the first one the calculation begins.
    pub fn step(&self, name: &str) {
        let mut x = lock(&self.0);
        let start = x.as_ref().map_or_else(Instant::now, |l| l.start);
        *x = Some(Long { start, step: name.into(), work: None });
    }
    /// The jobs of this step, each with its kind and its expected CPU seconds; `cpu` gives those of the program.
    pub fn planned(&self, jobs: Vec<(&'static str, f64)>, cpu: fn() -> f64) {
        if let Some(x) = &mut *lock(&self.0) {
            x.work = Some(Work { start: Instant::now(), jobs: jobs.into_iter().map(|(k, e)| (k, e, None)).collect(), cpu, before: cpu() });
        }
    }
    pub fn finished(&self, job: usize, cpu_seconds: f64) {
        if let Some(job) = lock(&self.0).as_mut().and_then(|x| x.work.as_mut()?.jobs.get_mut(job)) {
            job.2 = Some(cpu_seconds);
        }
    }
    fn clear(&self) {
        *lock(&self.0) = None;
    }
    fn state(&self) -> Option<Far> {
        let x = lock(&self.0);
        let x = x.as_ref()?;
        let elapsed = x.start.elapsed().as_secs_f64();
        let Some(w) = &x.work else { return Some(Far { text: x.step.clone(), left: None, elapsed }) };
        let done = w.jobs.iter().filter(|j| j.2.is_some()).count();
        let left = remaining(&w.jobs, (w.cpu)() - w.before, w.start.elapsed().as_secs_f64());
        Some(Far { text: format!("{}, {done} of {} jobs", x.step, w.jobs.len()), left, elapsed })
    }
}

/// Seconds left: what the jobs need by the experience with the finished ones of their kind, less what is spent, at the measured rate.
fn remaining(jobs: &[(&'static str, f64, Option<f64>)], spent: f64, elapsed: f64) -> Option<f64> {
    let (mut total, mut seen) = (0.0, false);
    for (kind, expected, taken) in jobs {
        let of_kind = jobs.iter().filter(|j| j.0 == *kind && j.1 > 0.0);
        let (e, t) = of_kind.filter_map(|j| Some((j.1, j.2?))).fold((0.0, 0.0), |s, j| (s.0 + j.0, s.1 + j.1));
        seen |= e > 0.0;
        total += taken.unwrap_or(if e > 0.0 { expected * t / e } else { *expected });
    }
    if jobs.iter().all(|j| j.2.is_some()) { return Some(0.0); }
    (seen && elapsed > 1.0 && spent > 0.0).then(|| (total - spent).max(0.02 * total) / (spent / elapsed))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_time_left_follows_the_finished_jobs() {
        // Transports take twice what was expected, charts are not known yet; one job was saved.
        let jobs = [("transport", 0.0, Some(0.1)), ("transport", 10.0, Some(20.0)), ("transport", 5.0, None), ("chart", 30.0, None)];
        // In all 0.1 + 20 + 10 + 30; 24 are spent at a rate of 2.
        let left = remaining(&jobs, 24.0, 12.0).unwrap();
        assert!((left - 36.1 / 2.0).abs() < 1e-12, "{left}");
        assert_eq!(remaining(&jobs[2..], 4.0, 2.0), None, "nothing is finished");
        assert_eq!(remaining(&jobs[..2], 21.0, 9.0), Some(0.0));
    }

    #[test]
    fn a_long_calculation_gives_a_share_by_time() {
        let m = Monitor::new();
        m.plan(1, 2);
        m.finished_one();
        m.started("complete two loops, point 0".into());
        assert_eq!((m.snapshot().fraction(), m.snapshot().left), (Some(0.5), None));
        m.forecast().step("charts");
        m.forecast().planned(vec![("chart", 1.0)], || 1.0);
        assert_eq!(m.snapshot().detail, "complete two loops, point 0: charts, 0 of 1 jobs");
        m.forecast().finished(0, 1.0);
        assert_eq!((m.snapshot().left, m.snapshot().fraction()), (Some(0.0), Some(1.0)));
        m.finished_one();
        assert_eq!(m.snapshot().detail, "complete two loops, point 0");
    }
}
