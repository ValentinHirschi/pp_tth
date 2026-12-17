//! nl1q44: DIAGNOSTIC live exact-event n_l^1 qqbar -> t tbar H bare two-loop roles q36 and mixed8
//! (contract pp-tth-nl1-v1). One process, one core, event-independent setup shared once.
//!
//! Every packet has status `diagnostic`, whatever its internal gates say: see README.md.
pub mod live;
pub mod strict;
pub mod q36 {
    // Committed source of benchmarks/qqbar-light-s-channel36, used in place (path relative to src/q36/).
    #[path = "../../../../../qqbar-light-s-channel36/src/alg.rs"]
    pub mod alg;
    pub mod kin;
    pub mod phys;
}

pub use live::{Engine, EngineCfg, MixedCfg};

/// Run `f`, converting a panic into an `Err` (failure containment: no panic crosses the public API).
fn contained<T>(what: &str, f: impl FnOnce() -> Result<T, String>) -> Result<T, String> {
    match std::panic::catch_unwind(std::panic::AssertUnwindSafe(f)) {
        Ok(r) => r,
        Err(e) => {
            let msg = e.downcast_ref::<&str>().map(|s| s.to_string()).or_else(|| e.downcast_ref::<String>().cloned()).unwrap_or_else(|| "non-string panic".into());
            Err(format!("{what}: internal failure contained: {}", msg.chars().filter(|c| (' '..='~').contains(c)).take(300).collect::<String>()))
        }
    }
}

/// slot name of this crate in the qqlive-core group combiner (`groups.rs`): lines `q36`, `mixed8`
pub const GROUP_SLOT: &str = "q36_mixed8";

/// The two role packets of one evaluation (compact JSON, without LF).
#[derive(Clone, Debug, PartialEq)]
pub struct Bundle {
    pub event_sha256: String,
    pub q36: String,
    pub mixed8: String,
}
impl Bundle {
    /// q36 line then mixed8 line, each terminated by LF
    pub fn joined(&self) -> String {
        format!("{}\n{}\n", self.q36, self.mixed8)
    }
}

/// Validate the event (strict syntax and exact physical region) without building the engine.
pub fn validate_event(input: &str) -> Result<(), String> {
    contained("validate", || live::parse_line(input).and_then(|ev| live::kinematics(&ev)).map(|_| ()))
}

/// One shared evaluation of both roles with the production engine, plus its full diagnostic record.
pub fn evaluate_detailed(input: &str) -> Result<(Bundle, live::Evaluation), String> {
    validate_event(input)?;
    let en = contained("setup", live::engine)?;
    evaluate_detailed_with(en, input)
}

/// As [`evaluate_detailed`] with a caller-supplied engine (controls and tests).
pub fn evaluate_detailed_with(en: &live::Engine, input: &str) -> Result<(Bundle, live::Evaluation), String> {
    contained("evaluation", || evaluate_detailed_inner(en, input))
}

fn evaluate_detailed_inner(en: &live::Engine, input: &str) -> Result<(Bundle, live::Evaluation), String> {
    let ev = live::evaluate_full(en, input)?;
    let [a, b] = ev.packets()?;
    let joined = format!("{a}\n{b}\n");
    let [a, b] = strict::split_bundle(&joined, Some(&ev.event_sha256))?;
    Ok((Bundle { event_sha256: ev.event_sha256.clone(), q36: a, mixed8: b }, ev))
}

/// Both role packets from one shared evaluation.
pub fn evaluate_bundle(input: &str) -> Result<Bundle, String> {
    Ok(evaluate_detailed(input)?.0)
}

/// Contract entry point. `input` is the complete event line (with its LF). Returns exactly two LF-terminated
/// JSON lines, role q36 first and role mixed8 second, as the qqlive-core group slot `q36_mixed8` requires.
/// Setup (coefficient algebra, quadrature nodes) is built once per process on first use; no event result is
/// cached.
pub fn evaluate(input: &str) -> Result<String, String> {
    Ok(evaluate_bundle(input)?.joined())
}

/// As [`evaluate`] with a caller-held reusable context (`Engine::production()` once, then any number of events).
/// Byte-identical to [`evaluate`] for the production settings.
pub fn evaluate_with(en: &live::Engine, input: &str) -> Result<String, String> {
    Ok(evaluate_detailed_with(en, input)?.0.joined())
}

/// Role interface: the single q36 JSON object (no LF). Runs the same shared evaluation as [`evaluate`]
/// (both roles are computed; the Born witness couples them).
pub fn evaluate_q36(input: &str) -> Result<String, String> {
    Ok(evaluate_bundle(input)?.q36)
}

/// Role interface: the single mixed8 JSON object (no LF). Same shared evaluation as [`evaluate`].
pub fn evaluate_mixed8(input: &str) -> Result<String, String> {
    Ok(evaluate_bundle(input)?.mixed8)
}

/// Explicit adapter for the qqlive-core group combiner: type `fn(&str) -> Result<String, String>`,
/// slot [`GROUP_SLOT`], two LF-terminated lines q36 then mixed8 (identical to [`evaluate`]).
pub fn group_q36_mixed8(input: &str) -> Result<String, String> {
    evaluate(input)
}

/// CPU seconds of the calling thread (Linux /proc/thread-self/schedstat, nanoseconds); None if unavailable.
pub fn thread_cpu_s() -> Option<f64> {
    let s = std::fs::read_to_string("/proc/thread-self/schedstat").ok()?;
    let ns: f64 = s.split_whitespace().next()?.parse().ok()?;
    Some(ns * 1e-9)
}
/// CPU seconds of all threads of this process (sum of /proc/self/task/*/schedstat); None if unavailable.
pub fn process_cpu_s() -> Option<f64> {
    let mut tot = 0.0;
    for e in std::fs::read_dir("/proc/self/task").ok()? {
        let p = e.ok()?.path().join("schedstat");
        let s = std::fs::read_to_string(p).ok()?;
        let ns: f64 = s.split_whitespace().next()?.parse().ok()?;
        tot += ns;
    }
    Some(tot * 1e-9)
}
/// peak resident set size in KiB (VmHWM); None if unavailable.
pub fn peak_rss_kib() -> Option<u64> {
    let s = std::fs::read_to_string("/proc/self/status").ok()?;
    s.lines().find(|l| l.starts_with("VmHWM:"))?.split_whitespace().nth(1)?.parse().ok()
}
