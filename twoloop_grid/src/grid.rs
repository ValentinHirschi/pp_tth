//! The nodes of a data folder and the choice among them.
use crate::error::{Error, Result, io};
use crate::node::{point, read_head};
use crate::walls::{Walls, placed};
use std::path::{Path, PathBuf};
use twoloop_data::charts::Placement;
use twoloop_data::node::{Entry, Head};

/// What the transport aims at, for the forecast of its samples.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Goal {
    pub digits: u32,
    /// Digits beyond the goal that the first number of samples is made for.
    pub reserve: u32,
    /// Most digits for each sample that the transport counts on.
    pub largest_rate: f64,
    /// Samples that only test the equations.
    pub check: usize,
}

impl Goal {
    /// Samples of a way of the given rate, before any repetition with more of them.
    pub fn samples(&self, rate: f64) -> usize {
        let digits = f64::from(self.digits + self.reserve);
        (digits / rate.min(self.largest_rate)).ceil() as usize + self.check
    }

    /// Samples of the shortest way.
    pub fn floor(&self) -> usize {
        self.samples(f64::INFINITY)
    }
}

/// A node from which a system can be carried to the target.
#[derive(Debug, Clone, PartialEq)]
pub struct Start {
    pub node: String,
    pub path: PathBuf,
    /// The block of the node to take: its image under this exchange lies near the target.
    pub placement: Placement,
    /// The blocks that hold the values of eps asked for, by the names of their sets.
    pub sets: Vec<String>,
    /// The invariants of the block as the system sees them.
    pub from: [f64; 5],
    /// Digits for each sample, see [`Walls::rate`].
    pub rate: f64,
    /// Forecast of the samples: those of the first round, a lower bound.
    pub samples: usize,
    /// The node stands at the target itself, up to the rounding of doubles.
    pub there: bool,
    /// Of the block that was carried most often.
    pub hops: u32,
    /// Of the worst block.
    pub digits: f64,
}

/// Which results of a run become nodes.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GrowthRule {
    /// Keep a result only if its way took at least so many samples more than the shortest one.
    pub least_gain: usize,
    /// Every transport enlarges the stated errors: no longer chains than this, counted from a node
    /// of the release that was not carried from another one. A node on a line has two.
    pub most_hops: u32,
    /// Stated digits that the worst integral has to keep.
    pub least_digits: f64,
    /// Keep also values over ways that were not tested for singular points, with this word.
    pub untested: bool,
}

impl Default for GrowthRule {
    fn default() -> Self {
        Self { least_gain: 4, most_hops: 3, least_digits: 16.0, untested: false }
    }
}

/// Answer of [`GrowthRule::judge`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Kept {
    Yes,
    /// The start was so near that the new node would save nothing.
    NearAlready,
    TooManyHops,
    TooFewDigits,
}

impl GrowthRule {
    /// Whether a result is kept: `hops` transports away from a base node, with `digits` stated
    /// digits, where `samples` are forecast from the nearest node that exists.
    pub fn judge(&self, hops: u32, samples: usize, digits: f64, goal: &Goal) -> Kept {
        if hops > self.most_hops {
            Kept::TooManyHops
        } else if digits.is_nan() || digits < self.least_digits {
            Kept::TooFewDigits
        } else if samples < goal.floor() + self.least_gain {
            Kept::NearAlready
        } else {
            Kept::Yes
        }
    }
}

struct Node {
    path: PathBuf,
    point: [f64; 5],
    head: Head,
}

impl Node {
    /// The blocks of a system at a placement that hold the values of eps asked for, all of them
    /// or none: one transport carries all values of eps, so they must start at one point.
    fn blocks(&self, want: &Wanted<'_>, placement: Placement) -> Vec<&Entry> {
        let eps = |way: &Entry| self.head.eps.get(&way.eps).map_or(&[][..], |e| e);
        let of_use = |way: &&Entry| {
            way.system == want.system
                && way.functions == want.functions
                && way.placement == placement
                && eps(way).iter().any(|e| want.eps.contains(e))
        };
        let blocks: Vec<&Entry> = self.head.ways.iter().filter(of_use).collect();
        let all = want.eps.iter().all(|e| blocks.iter().any(|way| eps(way).contains(e)));
        if all { blocks } else { Vec::new() }
    }
}

/// All nodes that a run can start from.
pub struct Grid {
    nodes: Vec<Node>,
    /// Files that were left out, with the reason. Say it to the user.
    pub damaged: Vec<Error>,
}

impl Grid {
    /// Reads the heads of all `*.node` in `folders`, usually `nodes` and `nodes/grown`. A folder
    /// that does not exist counts as empty. If two folders hold a node of one name, the first counts.
    pub fn open(folders: &[&Path]) -> Result<Self> {
        let (mut nodes, mut damaged): (Vec<Node>, _) = (Vec::new(), Vec::new());
        for folder in folders {
            let entries = match std::fs::read_dir(folder) {
                Ok(entries) => entries,
                Err(why) if why.kind() == std::io::ErrorKind::NotFound => continue,
                Err(why) => return Err(Error::Io(folder.display().to_string(), why)),
            };
            let mut paths = entries
                .map(|e| e.map(|e| e.path()))
                .collect::<std::io::Result<Vec<_>>>()
                .map_err(io(folder.display()))?;
            paths.retain(|p| p.extension().is_some_and(|e| e == "node"));
            paths.sort();
            for path in paths {
                match read_head(&path).and_then(|head| Ok((point(&head)?, head))) {
                    Ok((_, head)) if nodes.iter().any(|n| n.head.name == head.name) => {
                        damaged.push(Error::Data(format!("{}: a node of this name is there already", path.display())));
                    }
                    Ok((point, head)) => nodes.push(Node { path, point, head }),
                    Err(why) => damaged.push(why),
                }
            }
        }
        Ok(Self { nodes, damaged })
    }

    /// From heads that were read already, each with the file it stands in.
    pub fn of(heads: impl IntoIterator<Item = (PathBuf, Head)>) -> Result<Self> {
        let node = |(path, head)| Ok(Node { path, point: point(&head)?, head });
        Ok(Self { nodes: heads.into_iter().map(node).collect::<Result<_>>()?, damaged: Vec::new() })
    }

    pub fn nodes(&self) -> impl Iterator<Item = &Head> {
        self.nodes.iter().map(|n| &n.head)
    }

    /// The starts for a system at `target`, the invariants **as the system sees them**, the
    /// cheapest first, a node at the target itself before all. Nodes behind a threshold are left out. Every image of a node counts: one
    /// node stands at up to four points. At equal cost fewer hops, then more digits go first.
    ///
    /// A node with other masses, another list of masters or other values of eps is no start.
    pub fn starts(&self, want: &Wanted<'_>, walls: &Walls, target: &[f64; 5], goal: &Goal) -> Vec<Start> {
        let mut starts = Vec::new();
        for node in &self.nodes {
            if node.head.mh2_over_mt2 != want.mh2_over_mt2 {
                continue;
            }
            for placement in Placement::ALL {
                let blocks = node.blocks(want, placement);
                let Some(hops) = blocks.iter().map(|w| w.hops).max() else { continue };
                let from = placed(&node.point, placement);
                let Some(rate) = walls.rate(&from, target) else { continue };
                let same = |(a, b): (&f64, &f64)| (a - b).abs() <= 4.0 * f64::EPSILON * b.abs();
                starts.push(Start {
                    node: node.head.name.clone(),
                    path: node.path.clone(),
                    placement,
                    sets: blocks.iter().map(|w| w.eps.clone()).collect(),
                    rate,
                    samples: goal.samples(rate),
                    from,
                    there: from.iter().zip(target).all(same),
                    hops,
                    digits: blocks.iter().map(|w| w.digits).fold(f64::INFINITY, f64::min),
                });
            }
        }
        // No way at all is cheaper than the shortest one, though both have the same forecast.
        starts.sort_by(|a, b| {
            (!a.there, a.samples, a.hops)
                .cmp(&(!b.there, b.samples, b.hops))
                .then(b.digits.total_cmp(&a.digits))
                .then(b.rate.total_cmp(&a.rate))
                .then_with(|| a.node.cmp(&b.node))
        });
        starts
    }
}

/// Two points between which a transport gains more digits a sample than this are almost the same.
const ALIKE: f64 = 2.0;

/// The best start for a second way that tests the first one, `starts[0]`: from another node, and
/// not from one that stands almost at the same point, for then both ways pass the same poles.
pub fn second<'a>(starts: &'a [Start], walls: &Walls) -> Option<&'a Start> {
    let first = starts.first()?;
    beside(starts, &first.node, &first.from, walls)
}

/// The same for a first way from the node `first`, whose block stands at `from` as the system sees it.
pub fn beside<'a>(starts: &'a [Start], first: &str, from: &[f64; 5], walls: &Walls) -> Option<&'a Start> {
    starts.iter().find(|s| s.node != first && !alike(from, &s.from, walls))
}

/// Two points stand almost at the same place, so ways from them pass the same poles.
pub fn alike(a: &[f64; 5], b: &[f64; 5], walls: &Walls) -> bool {
    !walls.rate(a, b).is_none_or(|rate| rate < ALIKE)
}

/// The integrals that are needed.
#[derive(Debug, Clone, Copy)]
pub struct Wanted<'a> {
    pub system: &'a str,
    pub functions: &'a str,
    /// Of one set or of several.
    pub eps: &'a [String],
    pub mh2_over_mt2: &'a str,
}
