//! Data for two-loop amplitudes at any point: what they are, where they lie and how they
//! get there. The format is described in `FORMAT.md`.
//!
//! - [`charts`]: the list of the charts and of the integrals they take from the ways;
//! - [`system`]: equations, from which coefficients and differential equations follow;
//! - [`compared`]: reading, every file compared with the index of the installation;
//! - [`node`]: all integrals at one point, one file for each point;
//! - [`once`]: the form of a node that holds every different integral once, and its index;
//! - [`same`]: makes that index: which integrals of different ways are the same;
//! - [`verdicts`]: what is known of the ways on which the blocks of a node were carried;
//! - [`install`]: download, checks and installation of the parts of a release.
pub mod charts;
pub mod cli;
pub mod compared;
mod error;
pub mod install;
pub mod node;
pub mod once;
pub mod place;
pub mod same;
pub mod system;
pub mod verdicts;

pub use error::{Error, Result};
pub use system::{Index, digest_of_masters};
