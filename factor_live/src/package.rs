//! The recorded graphs of a channel.
use crate::fp::R;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::io::Read;
use std::path::Path;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum Channel {
    #[serde(rename = "gg")]
    Gluons,
    #[serde(rename = "qqbar")]
    Quarks,
}

/// A line of a one-loop factor: squared mass 0 or 1, shift of the loop momentum in
/// `p1, p2, t, tbar`.
#[derive(Debug, Clone, Deserialize, Serialize, PartialEq)]
pub struct Line(pub i64, pub [i64; 4]);

#[derive(Debug, Clone, Deserialize, Serialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum Kind {
    /// Two factors; the numerator couples them.
    Product { first: Vec<Line>, second: Vec<Line> },
    /// The first line of `host` carries the bubble; `sign`: `2 k.l = -sign k.k` under it.
    Insertion { host: Vec<Line>, sign: i64 },
    /// A massless propagator with the momentum `sign (p1 + p2)` and five powers.
    Propagator { sign: i64, powers: [i8; 5] },
}

#[derive(Debug, Clone, Deserialize, Serialize)]
pub struct Graph {
    pub name: String,
    /// Number of closed top loops.
    #[serde(default)]
    pub top_loops: u8,
    /// Number of closed light-quark loops.
    #[serde(default)]
    pub light_loops: u8,
    #[serde(flatten)]
    pub kind: Kind,
    /// Propagators without a loop momentum.
    pub trees: Vec<Line>,
    /// For every colour structure and both colour orders of the gluonic Born amplitude: powers
    /// of N and coefficients. The quark channel has one order.
    pub colour: Vec<[BTreeMap<i32, String>; 2]>,
    /// Place and length of the table of every colour structure in the file of tables.
    pub tables: Vec<[usize; 2]>,
}

#[derive(Debug, Deserialize, Serialize)]
pub struct Index {
    pub channel: Channel,
    pub graphs: Vec<Graph>,
}

/// `index.json` and `tables.gz` of a folder.
pub struct Package {
    pub index: Index,
    pub(crate) tables: Vec<u8>,
}

/// A group of terms with the same loop products, transverse factors and power of `D_s`.
pub(crate) struct Head<'a> {
    pub key: u64,
    /// Powers of the external products and coefficient, 4 bytes each.
    pub terms: &'a [u8],
}

/// Terms of one of the eight Born graphs and their common factor.
pub(crate) struct Part<'a> {
    pub factor: R,
    pub heads: Vec<Head<'a>>,
}

impl Package {
    pub fn load(folder: impl AsRef<Path>) -> Result<Self, String> {
        let read = |name: &str| {
            let path = folder.as_ref().join(name);
            std::fs::read(&path).map_err(|e| format!("{}: {e}", path.display()))
        };
        Self::from_files(&read("index.json")?, &read("tables.gz")?)
    }

    /// From the content of `index.json` and `tables.gz`.
    pub fn from_files(index: &[u8], tables: &[u8]) -> Result<Self, String> {
        let packed = tables;
        let index: Index = serde_json::from_slice(index).map_err(|e| format!("index.json: {e}"))?;
        let mut tables = vec![];
        flate2::read::GzDecoder::new(packed)
            .read_to_end(&mut tables)
            .map_err(|e| format!("tables.gz: {e}"))?;
        let package = Self { index, tables };
        for graph in &package.index.graphs {
            if graph.colour.len() != graph.tables.len() {
                return Err(format!("{}: colour structures", graph.name));
            }
            for structure in 0..graph.tables.len() {
                package.parts(graph, structure)?;
            }
        }
        Ok(package)
    }

    /// Both packages as one: graphs that share integrals then pay for them once.
    pub fn join(mut self, other: Self) -> Result<Self, String> {
        if self.index.channel != other.index.channel {
            return Err("packages of two channels cannot be joined".into());
        }
        let shift = self.tables.len();
        self.tables.extend(other.tables);
        self.index.graphs.extend(other.index.graphs.into_iter().map(|mut graph| {
            graph.tables.iter_mut().for_each(|table| table[0] += shift);
            graph
        }));
        Ok(self)
    }

    /// The table of a colour structure, by Born graph.
    pub(crate) fn parts(&self, graph: &Graph, structure: usize) -> Result<Vec<Part<'_>>, String> {
        let damaged = || format!("{}: damaged table", graph.name);
        let [start, length] = graph.tables[structure];
        let mut rest = self.tables.get(start..start + length).ok_or_else(damaged)?;
        let mut take = |n: usize| {
            let (head, tail) = rest.split_at_checked(n)?;
            rest = tail;
            Some(head)
        };
        let long = |b: &[u8]| u64::from_le_bytes(b.try_into().expect("eight bytes"));
        let mut parts = vec![];
        for _ in 0..8 {
            let factor = R::i(long(take(8).ok_or_else(damaged)?) as i64);
            let count = long(take(8).ok_or_else(damaged)?) as usize;
            let heads = take(12 * count).ok_or_else(damaged)?;
            let heads = heads.chunks_exact(12).map(|h| {
                let terms = u32::from_le_bytes(h[8..].try_into().expect("four bytes")) as usize;
                Some(Head { key: long(&h[..8]), terms: take(8 * terms)? })
            });
            let heads = heads.collect::<Option<Vec<_>>>().ok_or_else(damaged)?;
            parts.push(Part { factor, heads });
        }
        if rest.is_empty() { Ok(parts) } else { Err(damaged()) }
    }
}
