//! Two-loop QCD contributions to `g g -> t tbar H` and `q qbar -> t tbar H` at any event.
//!
//! The way from an event to a number is the same for every contribution: charts (graphs that
//! share a family of integrals), their coefficients, their integrals from a stored node, and
//! the sum. See `INTERFACE.md`.
//!
//! What a chart gives is unrenormalised and has no meaning alone: only the sum of all charts
//! has poles that can be compared with the infrared prediction.
pub mod calculator;
pub mod chart;
pub mod coefficients;
pub mod colour;
mod common;
pub mod equations;
pub mod error;
pub mod graphs;
pub mod grid;
pub mod finite;
pub mod growth;
pub mod integrals;
pub mod kinematics;
pub mod known;
pub mod laurent;
mod long;
pub mod loops;
mod needs;
pub mod numerators;
mod order;
pub mod parts;
pub mod paths;
pub mod poles;
pub mod record;
pub mod replay;
pub mod replayed;
mod rewriting;
pub mod scan;
pub mod saved;
pub mod schedule;
pub mod stored;
pub mod sum;
pub mod traces;
pub mod version;
pub mod whole;
mod wide;
pub mod zeros;

pub use chart::{Channel, Chart, Evaluation, Line, LineName, Options};
pub use error::{Error, Result};
pub use kinematics::{Event, Placement};
pub use rustflow::{CancellationToken, RunContext};

/// Whether Symbolica has a licence. Without one it allows one thread in one program at a time;
/// the calculator works so too, with [`Options::threads`] 1, and only takes longer.
pub fn licensed() -> bool {
    symbolica::license::LicenseManager::is_licensed()
}

/// The threads that a call can have, and a line for the user if these are fewer than wanted.
pub fn threads(wanted: usize) -> (usize, Option<&'static str>) {
    if wanted <= 1 || licensed() { (wanted, None) } else { (1, Some(NO_KEY)) }
}

const NO_KEY: &str = "no key of Symbolica was found, so this call runs on one thread, and only one such call can run at a time; \
                      for a key see https://symbolica.io/license";
