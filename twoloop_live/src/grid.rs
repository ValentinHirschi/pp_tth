//! Which stored event a way starts from.
//!
//! A way is a system of equations together with an exchange of momenta. Its transport needs the
//! fewer samples the farther the thresholds of the system are from the line between both events;
//! [`twoloop_grid`] forecasts the number. Every way chooses for itself, so charts that share a
//! way still share its transport.
use crate::error::{Error, Result};
use rug::Rational;
use std::collections::HashMap;
use std::path::PathBuf;
use std::sync::{Arc, Mutex, OnceLock};
use twoloop_data::node::{Head, Node};
use twoloop_data::system::{System, digest_of_masters};
use twoloop_grid::{Goal, Grid, Start, Walls, Wanted};

/// In place of the name of a stored event: every way starts where it is cheapest.
pub const NEAREST: &str = "nearest";

/// The same with the best start at another stored event than [`NEAREST`], and not at almost the
/// same point, for a second way that tests the first one.
pub const NEXT_NEAREST: &str = "next nearest";

/// Digits for each sample that the transport of RustFlow counts on at most, its reserve and the
/// number of its samples that only test the equations.
const LARGEST_RATE: f64 = 1.2;
pub(crate) const RESERVE: u32 = 13;
pub(crate) const CHECK: usize = 2;

pub(crate) fn goal(digits: u32) -> Goal {
    Goal { digits, reserve: RESERVE, largest_rate: LARGEST_RATE, check: CHECK }
}

/// What the choice needs of a system.
pub(crate) struct Limits {
    system: String,
    functions: String,
    mh2_over_mt2: String,
    walls: Walls,
}

impl Limits {
    /// Forecast of the samples between two events as the system sees them; `None` if a threshold
    /// lies between. An event to itself needs none.
    pub fn samples(&self, from: &[Rational; 5], to: &[Rational; 5], digits: u32) -> Option<usize> {
        if from == to {
            return Some(0);
        }
        let double = |x: &[Rational; 5]| x.each_ref().map(Rational::to_f64);
        Some(goal(digits).samples(self.walls.rate(&double(from), &double(to))?))
    }
}

impl Limits {
    /// Ways from these two points do not test each other, see [`twoloop_grid::alike`].
    pub fn alike(&self, a: &[Rational; 5], b: &[Rational; 5]) -> bool {
        let [a, b] = [a, b].map(|x| x.each_ref().map(Rational::to_f64));
        twoloop_grid::alike(&a, &b, &self.walls)
    }
}

type Slot = Arc<OnceLock<Result<Arc<Limits>>>>;

/// The stored events of a library and the thresholds of its systems.
pub(crate) struct Starts {
    grid: Grid,
    limits: Mutex<HashMap<String, Slot>>,
}

impl Starts {
    pub fn new(nodes: &[Node]) -> Result<Self> {
        let heads = nodes.iter().map(|n| (PathBuf::new(), n.head.clone()));
        let grid = Grid::of(heads.collect::<Vec<(PathBuf, Head)>>()).map_err(|e| Error::Data(e.to_string()))?;
        Ok(Self { grid, limits: Mutex::default() })
    }

    /// Limits of a system, from its equations at the first call.
    pub fn limits(&self, name: &str, equations: impl FnOnce() -> Result<System>) -> Result<Arc<Limits>> {
        let slot = self.limits.lock().expect("no panic with the list of limits").entry(name.into()).or_default().clone();
        let make = || {
            let system = equations()?;
            let walls = Walls::of(&system).map_err(|e| Error::Data(e.to_string()))?;
            let functions = digest_of_masters(&system.masters);
            Ok(Arc::new(Limits { system: name.into(), functions, mh2_over_mt2: system.mh2_over_mt2, walls }))
        };
        slot.get_or_init(make).clone()
    }

    /// The start that `name` ([`NEAREST`] or [`NEXT_NEAREST`]) means for a way to `target`, the
    /// invariants as the system sees them.
    pub fn choose(&self, name: &str, limits: &Limits, eps: &[String], target: &[Rational; 5], digits: u32) -> Result<Start> {
        let Limits { system, functions, mh2_over_mt2, walls } = limits;
        let wanted = Wanted { system, functions, eps, mh2_over_mt2 };
        let double = target.each_ref().map(Rational::to_f64);
        let starts = self.grid.starts(&wanted, walls, &double, &goal(digits));
        let found = if name == NEXT_NEAREST { twoloop_grid::second(&starts, walls) } else { starts.first() };
        found.cloned().ok_or_else(|| Error::Data(format!("no {name} stored event with the integrals of {system} on this side of its thresholds")))
    }

    /// The best start for a second way if the first one comes from the node `first`, whose block
    /// stands at `from`; `None` if no other stored event can serve.
    pub fn beside(&self, first: &str, from: &[Rational; 5], limits: &Limits, eps: &[String], target: &[Rational; 5], digits: u32) -> Option<Start> {
        let Limits { system, functions, mh2_over_mt2, walls } = limits;
        let [from, target] = [from, target].map(|x| x.each_ref().map(Rational::to_f64));
        let starts = self.grid.starts(&Wanted { system, functions, eps, mh2_over_mt2 }, walls, &target, &goal(digits));
        twoloop_grid::beside(&starts, first, &from, walls).cloned()
    }
}

/// Whether a name means a choice and not a stored event.
pub(crate) fn is_choice(name: &str) -> bool {
    [NEAREST, NEXT_NEAREST].contains(&name)
}
