//! `NAME.ways.json` beside `NAME.node`: what is known of the ways on which the blocks of a
//! node were carried there.
//!
//! A way that crosses a singular surface of its equations can end on other values, and all
//! that is carried on from them inherits that. So every block has its own word, and the word
//! that counts for it is the worst one back to a block that was not carried. Only the own
//! way stands in the file; who reads it follows `from`. Whatever is missing, unknown or does
//! not fit the node is [`Word::NotTested`], never an error and never a better word.
use crate::charts::Placement;
use crate::node::{Entry, Node};
use serde::{Deserialize, Serialize};
use std::collections::HashMap;
use std::fmt;
use std::path::{Path, PathBuf};

pub const FORMAT: &str = "pp_tth-way-verdicts-1";
/// More transports in a row than any node has; ends a circle of nodes that name each other.
const LONGEST: usize = 32;

/// From best to worst. Another word in a file is read as [`Word::NotTested`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Default, Serialize, Deserialize)]
#[serde(from = "String", into = "String")]
pub enum Word {
    /// Made at the node, not carried.
    OwnFlow,
    /// No singular surface is crossed, and the way stays in the physical region.
    Clear,
    /// Surfaces are crossed, and a second way around them gave the same values.
    Regular,
    /// Surfaces are crossed or close to the way, or were not looked for, and the calculation
    /// converged. Strong evidence and no proof, so not good.
    Converged,
    /// Nothing is known.
    #[default]
    NotTested,
    /// A surface is crossed that is no physical threshold, and either nothing says that the way
    /// converged or the convergence says nothing: the surface only touches the way, or several
    /// meet there.
    Crossed,
    /// A physical threshold is crossed, or the way did not converge, or a second way gave other
    /// values.
    Stopped,
}

impl Word {
    /// Whether values with this word may be used without a further test.
    pub fn is_good(self) -> bool {
        self <= Self::Regular
    }
}

impl fmt::Display for Word {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::OwnFlow => "own flow",
            Self::Clear => "clear",
            Self::Regular => "regular by a second way",
            Self::Converged => "converged",
            Self::NotTested => "not tested",
            Self::Crossed => "crossed",
            Self::Stopped => "stopped",
        })
    }
}

impl From<String> for Word {
    fn from(text: String) -> Self {
        let all = [Self::OwnFlow, Self::Clear, Self::Regular, Self::Converged, Self::Crossed, Self::Stopped];
        all.into_iter().find(|w| w.to_string() == text).unwrap_or_default()
    }
}

impl From<Word> for String {
    fn from(word: Word) -> Self {
        word.to_string()
    }
}

/// How a transport converged. The solution is a polynomial on the whole piece, and the own error
/// is what this polynomial misses in the equations at some places between its points.
///
/// This is evidence and no proof. Close singular points can hide between all these places, and on a
/// line that only touches a surface the other sheet of the solution solves the same equations.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct Convergence {
    pub cells: usize,
    pub samples: usize,
    /// Largest relative error that the transport itself added.
    pub own_error: f64,
    /// Distance of the nearest known pair of singular points, as a part of the piece; pairs beyond
    /// its ends count. `None` if none is known or if a surface has no formula.
    #[serde(default)]
    pub pair: Option<f64>,
}

impl Convergence {
    /// What a singular surface can change without being seen, for the singularities that were
    /// planted in tests. No bound: a large number says that the way needs more digits, a small one
    /// does not make it good. First for a crossed surface, where a solution like
    /// `|x - a|^(m + k eps)` harms at most `pi e N^(m + 1)`, here with `m = 3`; the largest `m` that was
    /// found is 1. Then for a known pair at the distance `d`, `2 pi e / (7 d)`.
    pub fn harm(&self) -> f64 {
        use std::f64::consts::PI;
        let crossing = PI * self.own_error * (self.samples as f64).powi(4);
        self.pair.map_or(crossing, |d| crossing.max(2.0 * PI * self.own_error / (7.0 * d)))
    }
}

/// A surface that a way crosses.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Crossed {
    /// On the straight line, 0 at its start and 1 at its end.
    pub place: f64,
    pub surface: String,
    /// Largest relative difference of the two ways.
    pub difference: f64,
    /// Where the comparison is kept.
    pub reason: String,
}

/// A straight piece of a way.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Segment {
    pub from: String,
    pub to: String,
    #[serde(default)]
    pub answer: Word,
    /// Distance of the nearest singular point over the length of the piece.
    #[serde(default)]
    pub nearest: Option<f64>,
    /// Digest of the surfaces that were asked.
    #[serde(default)]
    pub surfaces: String,
    #[serde(default)]
    pub crossed: Vec<Crossed>,
    #[serde(default)]
    pub convergence: Option<Convergence>,
}

/// The own way of a block.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Way {
    pub system: String,
    pub placement: Placement,
    pub eps: String,
    /// As in the [`Entry`] of the block: the word belongs to these integrals with these values.
    pub functions: String,
    pub values: String,
    /// Node at which the way starts and its five invariants; `None`: the block was not carried.
    pub from: Option<String>,
    #[serde(default)]
    pub start: Option<[String; 5]>,
    /// Digest of the values from which the way started, [`Entry::blake3`] of that block.
    #[serde(default)]
    pub start_values: Option<String>,
    pub segments: Vec<Segment>,
    /// Name of the point of an own flow that is no stored node; `from` is `None` then, and the pieces
    /// are all from there to this node, with a corner where the values were carried in between.
    #[serde(default)]
    pub origin: Option<String>,
    /// An own flow at this node gave the same values for **all** integrals of the block. Then the
    /// ways on which they came do not matter.
    #[serde(default)]
    pub own_flow: Option<Compared>,
}

/// A comparison of all integrals of a block.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Compared {
    /// Largest relative difference.
    pub difference: f64,
    /// Where the comparison is kept.
    pub reason: String,
}

impl Way {
    /// The word of the whole way. Its pieces must join from 0 to 1, a piece of a way is no own
    /// flow, and a second way without a comparison is none.
    pub fn word(&self) -> Word {
        let ends = self.segments.iter().map(|s| (s.from.as_str(), s.to.as_str()));
        let joined = ends.clone().map(|e| e.0).chain(["1"]).eq(["0"].into_iter().chain(ends.map(|e| e.1)));
        let word = |s: &Segment| match s.answer {
            Word::OwnFlow => Word::NotTested,
            Word::Regular if s.crossed.is_empty() => Word::NotTested,
            Word::Converged if s.convergence.is_none() => Word::NotTested,
            word => word,
        };
        let worst = self.segments.iter().map(word).max().unwrap_or_default();
        if joined { worst } else { worst.max(Word::NotTested) }
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Verdicts {
    pub format: String,
    pub node: String,
    pub invariants: [String; 5],
    pub ways: Vec<Way>,
}

/// One link of the chain of a block.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct Link {
    /// `None` for an own flow, or where the start is not known.
    pub from: Option<String>,
    pub to: String,
    pub word: Word,
}

/// The worst word of a chain; an empty one says nothing.
pub fn worst(chain: &[Link]) -> Word {
    chain.iter().map(|l| l.word).max().unwrap_or_default()
}

pub fn path(node: &Path) -> PathBuf {
    node.with_extension("ways.json")
}

/// The verdicts of several nodes.
#[derive(Debug, Default)]
pub struct Chains(HashMap<String, HashMap<(String, Placement, String), Vec<Way>>>);

impl Chains {
    /// Takes the file beside `path` if it is there and belongs to this node.
    pub fn read(&mut self, node: &Node, path: &Path) {
        if let Ok(bytes) = std::fs::read(self::path(path)) {
            self.take(node, &bytes);
        }
    }

    /// The same with the content of the file.
    pub fn take(&mut self, node: &Node, bytes: &[u8]) {
        if let Ok(found) = serde_json::from_slice::<Verdicts>(bytes) {
            self.add(node, found);
        }
    }

    pub fn add(&mut self, node: &Node, found: Verdicts) {
        let head = &node.head;
        if found.format != FORMAT || found.node != head.name || found.invariants != head.invariants {
            return;
        }
        let ways = self.0.entry(head.name.clone()).or_default();
        for way in found.ways {
            ways.entry((way.system.clone(), way.placement, way.eps.clone())).or_default().push(way);
        }
    }

    /// From the block back to one that was not carried, or to the first link of which nothing
    /// is known. `nodes` are all that are open; a start that is not among them is not tested.
    pub fn of(&self, nodes: &[Node], node: &Node, entry: &Entry) -> Vec<Link> {
        let (mut node, mut entry, mut chain) = (node, entry, vec![]);
        loop {
            let to = node.head.name.clone();
            let unknown = |from| Link { from, to: to.clone(), word: Word::NotTested };
            if chain.len() == LONGEST {
                chain.push(unknown(None));
                return chain;
            }
            let Some(way) = self.way(node, entry) else {
                chain.push(unknown(entry.from.clone()));
                return chain;
            };
            if way.own_flow.is_some() {
                chain.push(Link { from: None, to, word: Word::Regular });
                return chain;
            }
            let Some(from) = &way.from else {
                if let Some(origin) = way.origin.as_ref().filter(|_| !way.segments.is_empty() && entry.from.is_none()) {
                    chain.push(Link { from: Some(origin.clone()), to, word: way.word() });
                    chain.push(Link { from: None, to: origin.clone(), word: Word::OwnFlow });
                    return chain;
                }
                let word = if way.segments.is_empty() && entry.from.is_none() { Word::OwnFlow } else { Word::NotTested };
                chain.push(Link { from: None, to, word });
                return chain;
            };
            let word = way.word();
            // The head of a node can be silent about a start, but not name another one.
            let fits = entry.from.as_ref().is_none_or(|f| f == from);
            chain.push(Link { from: Some(from.clone()), to, word: if fits { word } else { word.max(Word::NotTested) } });
            let start = nodes.iter().find(|n| n.head.name == *from && way.start.as_ref() == Some(&n.head.invariants));
            // By the values, for another block of the start has another history.
            let same = |e: &&Entry| e.system == way.system && e.eps == way.eps && way.start_values.as_ref() == Some(&e.blake3);
            let Some(next) = start.and_then(|n| Some((n, n.head.ways.iter().find(same)?))) else {
                chain.push(Link { from: None, to: from.clone(), word: Word::NotTested });
                return chain;
            };
            (node, entry) = next;
        }
    }

    /// The own way of a block. Of several that fit, the one with the worst word.
    ///
    /// A node of version 2 mixes integrals of several ways in a block. Until the words of all of
    /// them are put together here, its blocks are not tested.
    fn way(&self, node: &Node, entry: &Entry) -> Option<&Way> {
        if node.is_once() {
            return None;
        }
        let ways = self.0.get(&node.head.name)?.get(&(entry.system.clone(), entry.placement, entry.eps.clone()))?;
        let fits = ways.iter().filter(|w| w.functions == entry.functions && w.values == entry.blake3);
        fits.max_by_key(|w| (w.own_flow.is_none(), w.word()))
    }
}
