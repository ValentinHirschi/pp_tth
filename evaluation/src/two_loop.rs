//! THE PLACE OF THE COMPLETE TWO-LOOP PART.
//!
//! Everything else of the interface (names of the terms, Python, command line, tables, errors, Ctrl-C) is ready for it.
//! The package is `twoloop_live`. It is connected in `trunk.rs`, a type that implements [`TwoLoop`]: `state` says what it can
//! calculate, `evaluate` does it for one point. The feature `two-loop` builds it in; it is off, because it brings Symbolica 3.1 and
//! RustFlow, which take long to build, and because its numbers have not been compared with stored results yet.
//!
//! To switch the terms on, after that comparison:
//!
//! 1. Set `COMPARED` in `trunk.rs` to true, and do the two things listed there.
//! 2. Put `two-loop` into the default features of `evaluation` and `evaluation/python`.
//! 3. Change the line about the licence in `licence.rs`.
//!
//! Nothing else has to change. `evaluate` gets the exact invariants, and all terms that are asked for at a point in one call, so
//! that they can share their work. It gives the coefficients of `(alpha_s/(4 pi))^2` with `g_s = 1` and the top-Higgs vertex 1,
//! summed over spins and colours and not averaged, in GeV^-2. It looks at `Monitor::flag` in its long loops and returns
//! `Error::Cancelled` when that is set. A panic is caught by the caller and becomes `Error::Internal`.
use super::error::Result;
use super::monitor::Monitor;
use super::parameters::Parameters;
use super::terms::{Channel, Scheme, Term};
use oneloop_live::num::Wide;
use rug::Rational;

/// Whether a term can be calculated.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum State {
    There,
    /// With the reason, for the message of `UnsupportedError`.
    NotThereYet(String),
}

/// One point and what is asked for at it.
pub struct Request<'a> {
    /// `gg` or `q q~`, never `q~ q`: the beams are in order already.
    pub channel: Channel,
    pub scheme: Scheme,
    /// `s12, t13, t14, t23, t24` in units of m_t^2; the order of the legs is beam, beam, top, antitop, Higgs.
    pub invariants: &'a [Rational; 5],
    pub parameters: &'a Parameters,
    /// In GeV^2.
    pub mu_squared: &'a Rational,
    /// Relative goal for every coefficient.
    pub precision: f64,
    /// The threads of the calculator that this point may use.
    pub threads: usize,
    pub terms: &'a [Term],
}

/// The coefficient of one power of eps.
#[derive(Clone, Debug)]
pub struct Coefficient {
    pub power: i32,
    pub value: Wide,
    /// Estimate of the absolute error.
    pub error: f64,
    /// Zero by theory.
    pub zero: bool,
}

pub trait TwoLoop: Sync {
    /// Asked before anything is calculated.
    fn state(&self, term: &Term, channel: Channel, scheme: Scheme) -> State;
    /// One list of coefficients per term, in the order of `request.terms`, with the powers of `Term::powers`.
    fn evaluate(&self, request: &Request, monitor: &Monitor) -> Result<Vec<Vec<Coefficient>>>;
}

/// The package that calculates the complete two-loop part.
#[cfg(feature = "two-loop")]
pub fn provider() -> &'static dyn TwoLoop {
    static TRUNK: super::trunk::Trunk = super::trunk::Trunk::new();
    &TRUNK
}
#[cfg(not(feature = "two-loop"))]
pub fn provider() -> &'static dyn TwoLoop {
    &NotThere
}

/// The reason in both builds.
pub(super) fn not_compared(term: &Term, channel: Channel) -> State {
    State::NotThereYet(format!(
        "{} for {} is not there yet: the package that calculates it at any point, twoloop_live, has not been compared with a stored result",
        term.name(),
        channel.name()
    ))
}

/// A build without the package.
#[cfg(not(feature = "two-loop"))]
struct NotThere;

#[cfg(not(feature = "two-loop"))]
impl TwoLoop for NotThere {
    fn state(&self, term: &Term, channel: Channel, _: Scheme) -> State {
        not_compared(term, channel)
    }
    fn evaluate(&self, request: &Request, _: &Monitor) -> Result<Vec<Vec<Coefficient>>> {
        let names: Vec<String> = request.terms.iter().map(Term::name).collect();
        Err(super::error::Error::Unsupported(format!("{} not there yet", names.join(", "))))
    }
}
