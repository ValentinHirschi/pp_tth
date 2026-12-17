//! qqlive-lower: arbitrary physical event, one-core, n_l^1 q qbar -> t tbar H lower-order evaluator.
//!
//! Input: one exact `NL1v1 s t13 t14 t23 t24 orientation\n` line (interface pp-tth-nl1-v1 event grammar;
//! fixed exact mt = 1733/10 GeV, mH = 125 GeV, h = 1562500/3003289). Output: one JSON object of schema
//! `qqlive-lower/1` (see README.md): signed bare pole predictions, UV additions, minimal Becher-Neubert IR
//! subtraction, n_l^1 one-loop squares, the finite hard cross, Born normalizations, uncertainties and
//! provenance, in the exp chart at mu = mt only. Status is always `diagnostic`.
//!
//! Every event runs the full event-dependent path: exact intake and realization, mass-ray transport of the 33
//! one-loop masters from the committed public bank, in-process elementary supply of the epsilon-shear demand
//! (tadpole/two-point masters through eps^+2, `elementary` subcrate), projections, UV/BN/square/cross and
//! error responses. Event-independent setup (bank parse, process compilation, colour, elementary quadrature
//! nodes) is prepared once per thread by [`Context::new`] and reused; no event result is cached. Any missing
//! coefficient, failed check or provenance mismatch refuses the evaluation (`Err`); nothing is null- or
//! zero-filled.
pub mod colour;
pub mod controls;
pub mod elementary;
pub mod event;
pub mod graft;
pub mod lower;
pub mod masters;
pub mod provenance;
pub mod support;

pub use support::{C, F, cx, f};

/// Reusable prepared evaluator. `new` builds (or reuses) the per-thread setup, the shared elementary context
/// and verifies the embedded data provenance; `evaluate` then runs one complete event.
pub struct Context {
    opt: lower::Options,
    setup_s: f64,
    _not_send: std::marker::PhantomData<*const ()>,
}

impl Context {
    pub fn new() -> Result<Context, String> {
        Self::with_options(lower::Options::default())
    }

    /// `heavy_direct = true` computes the closed-top masters by direct RustFlow AMF instead of the transport gather.
    pub fn with_options(opt: lower::Options) -> Result<Context, String> {
        let t0 = std::time::Instant::now();
        provenance::data()?;
        lower::with_setup(|s| elementary::check_binding(&s.boundary).map(|_| ()))?;
        let _ = elementary::context();
        Ok(Context { opt, setup_s: t0.elapsed().as_secs_f64(), _not_send: std::marker::PhantomData })
    }

    /// Wall seconds spent in `new` (zero-cost if the thread was already prepared).
    pub fn setup_seconds(&self) -> f64 {
        self.setup_s
    }

    /// Exact event line -> strict output JSON (one line, no trailing newline).
    pub fn evaluate(&self, input: &str) -> Result<String, String> {
        self.evaluate_detailed(input).map(|(out, _, _, _)| out)
    }

    /// As `evaluate`, also returning the stage timing and the retained per-event state (for controls).
    pub fn evaluate_detailed(&self, input: &str) -> Result<(String, serde_json::Value, lower::Computed, event::Event), String> {
        let ev = event::parse_line(input)?;
        let mut clk = support::Clock::new();
        let comp = lower::compute(&ev, &mut clk, &self.opt)?;
        let out = lower::render(&ev, &comp)?;
        clk.mark("render");
        Ok((out, serde_json::json!(clk.stages), comp, ev))
    }
}

/// Library entry point (interface `evaluate(input: &str) -> Result<String, String>`): prepares or reuses the
/// per-thread context, then evaluates one event. Stage timing goes to stderr.
pub fn evaluate(input: &str) -> Result<String, String> {
    let ctx = Context::new()?;
    let (out, stages, _, ev) = ctx.evaluate_detailed(input)?;
    eprintln!("{}", serde_json::json!({"qqlive_lower_timing": stages, "event_sha256": ev.line_sha256}));
    Ok(out)
}
