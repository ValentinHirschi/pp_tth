//! The grid: stored kinematic points ("nodes") with the master integrals of all charts.
//!
//! A new point starts at the node from which the transport is cheapest. What a transport costs
//! is known beforehand: its number of samples follows from the walls, the thresholds of the
//! system, which are linear in the invariants ([`Walls::rate`]). The plain distance of two
//! points says little.
//!
//! * [`Walls`]: thresholds of a system and the number of samples between two points.
//! * [`Grid`]: the nodes in the data folders, and [`Grid::starts`], the best starts first.
//! * [`GrowthRule`]: which results of a run are worth keeping.
//! * [`archive`]: pack nodes into one file and install such a file.
pub mod archive;
mod error;
mod grid;
mod node;
mod walls;

pub use error::{Error, Result};
pub use grid::{Goal, Grid, GrowthRule, Kept, Start, Wanted, alike, beside, second};
pub use node::{point, read_head, verify};
pub use twoloop_data::charts::Placement;
pub use walls::{Line, Walls, placed};
