//! Published five-point two-loop scalar families of arXiv:2312.08131v2.
//! The paper uses incoming (−pt,−pH,−ptbar,pbeam1,pbeam2). Coefficients
//! here multiply (k,l,pbeam1,pbeam2,pt,ptbar) in the native convention.

use super::routing::{Coeff, Propagator, Transform, embed_subset};
use crate::{
    contraction::TwoLoopGraphInfo,
    families::{Mass, square},
};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
pub enum PaperFamily {
    PentaBox,
    PentaBubble,
    CrossedPentaBubble,
}

const fn line(mass: Mass, coeff: Coeff) -> Propagator {
    Propagator { mass, coeff }
}

/// Signed loop-dependent internal edges. Tree bridges keep their factors
/// outside this two-loop scalar sector.
pub fn graph_propagators(graph: &TwoLoopGraphInfo) -> Result<Vec<(usize, Propagator)>, String> {
    let mut edges = Vec::new();
    for e in graph
        .edges
        .iter()
        .filter(|e| !e.external && e.loops != [0, 0])
    {
        let mass = match (e.massless, e.pdg.abs()) {
            (true, _) => Mass::Zero,
            (false, 6) => Mass::Top,
            (false, 25) => Mass::Higgs,
            _ => return Err(format!("unknown loop mass on {} edge {}", graph.id, e.edge)),
        };
        let [a, b] = e.loops;
        let [p, q, t, u] = e.shift;
        edges.push((e.edge, line(mass, [a, b, p, q, t, u])));
    }
    Ok(edges)
}

impl PaperFamily {
    pub const ALL: [Self; 3] = [Self::PentaBox, Self::PentaBubble, Self::CrossedPentaBubble];

    pub fn ancillary_name(self) -> &'static str {
        match self {
            Self::PentaBox => "T1",
            Self::PentaBubble => "T2",
            Self::CrossedPentaBubble => "ZT2",
        }
    }

    pub fn physical_lines(self) -> usize {
        match self {
            Self::PentaBox => 8,
            Self::PentaBubble | Self::CrossedPentaBubble => 6,
        }
    }

    /// The ordering is rho1…rho11 in Sec. 3, including the auxiliary inverse
    /// propagators used to express irreducible numerator scalar products.
    pub fn propagators(self) -> [Propagator; 11] {
        use Mass::{Top, Zero};
        match self {
            Self::PentaBox => [
                line(Zero, [1, 0, 0, 0, 0, 0]),
                line(Top, [1, 0, 0, 0, -1, 0]),
                line(Top, [1, 0, -1, -1, 0, 1]),
                line(Zero, [1, 0, -1, -1, 0, 0]),
                line(Zero, [1, 1, 0, 0, 0, 0]),
                line(Zero, [0, 1, 0, 0, 0, 0]),
                line(Zero, [0, 1, 0, 1, 0, 0]),
                line(Zero, [0, 1, 1, 1, 0, 0]),
                line(Zero, [1, 0, 0, -1, 0, 0]),
                line(Top, [0, 1, 1, 1, 0, -1]),
                line(Top, [0, 1, 0, 0, 1, 0]),
            ],
            Self::PentaBubble => [
                line(Zero, [1, 0, 0, 0, 0, 0]),
                line(Zero, [1, 0, 0, 1, 0, 0]),
                line(Top, [1, 0, 0, 1, -1, 0]),
                line(Top, [1, 0, -1, 0, 0, 1]),
                line(Zero, [1, 1, -1, 0, 0, 0]),
                line(Zero, [0, 1, 0, 0, 0, 0]),
                line(Zero, [1, 0, 0, 0, 0, 1]),
                line(Zero, [0, 1, 0, 0, 1, 0]),
                line(Zero, [0, 1, 1, 1, -1, -1]),
                line(Zero, [0, 1, 0, 0, 0, 1]),
                line(Zero, [0, 1, -1, 0, 0, 0]),
            ],
            Self::CrossedPentaBubble => Self::PentaBubble.propagators().map(|p| {
                // The published Z interchanges the two beams AND the heavy pair.
                let [a, b, beam1, beam2, top, antitop] = p.coeff;
                line(p.mass, [a, b, beam2, beam1, antitop, top])
            }),
        }
    }

    /// The eleven rows give k²,2k·l,l²,2k·pᵢ,2l·pᵢ in terms of rho1…rho11
    /// followed by mt²,mH²,s12,t13,t14,t23,t24. The identity holds in D
    /// dimensions; separate HV transverse components transform as loop tensors.
    pub fn scalar_products(self) -> [[i32; 18]; 11] {
        // Row-reduce [A | I | -c] for rho = A*x + c. All three published
        // matrices admit integer unit pivots in this ordering.
        let mut rows = [[0; 29]; 11];
        for (i, p) in self.propagators().iter().enumerate() {
            rows[i][..11].copy_from_slice(&p.loop_coefficients());
            rows[i][11 + i] = 1;
            let [_, _, a, b, c, d] = p.coeff;
            let mut constant = square([a, b, c, d]);
            if p.mass == Mass::Top {
                constant[0] -= 1;
            }
            rows[i][22..].copy_from_slice(&constant.map(|x| -x));
        }
        for i in 0..11 {
            let pivot = (i..11)
                .find(|&j| rows[j][i].abs() == 1)
                .expect("a published scalar-product basis has unit pivots");
            rows.swap(i, pivot);
            let pivot_row = rows[i].map(|x| x * rows[i][i]);
            rows[i] = pivot_row;
            for (j, row) in rows.iter_mut().enumerate() {
                if i != j {
                    let coefficient = row[i];
                    for (v, w) in row.iter_mut().zip(pivot_row) {
                        *v -= coefficient * w;
                    }
                }
            }
        }
        rows.map(|row| row[11..].try_into().expect("18 right-hand columns"))
    }

    /// Identify an entire native graph denominator product with a sector of
    /// this published family, allowing pinches and keeping repeated lines.
    pub fn match_graph(self, graph: &TwoLoopGraphInfo) -> Result<Option<PublishedMatch>, String> {
        Ok(self.match_lines(&graph_propagators(graph)?))
    }

    /// Inputs are (edge identifier, signed propagator) for loop-dependent
    /// internal edges. Auxiliary inverse propagators cannot match a denominator.
    pub fn match_lines(self, edges: &[(usize, Propagator)]) -> Option<PublishedMatch> {
        let mut groups: BTreeMap<Propagator, Vec<(usize, i16)>> = BTreeMap::new();
        for &(edge, p) in edges {
            let direction = p.coeff[..2].iter().copied().find(|&x| x != 0)?.signum();
            groups
                .entry(line(p.mass, p.coeff.map(|v| direction * v)))
                .or_default()
                .push((edge, direction));
        }
        let required = groups.keys().copied().collect::<Vec<_>>();
        if required.len() > self.physical_lines() || required.len() < 2 {
            return None;
        }
        let lines = self.propagators();
        let mapping = embed_subset(&required, &lines[..self.physical_lines()])?;
        let mut powers = [0; 11];
        let mut mapped_edges = Vec::with_capacity(edges.len());
        for (i, group) in groups.values().enumerate() {
            let slot = mapping.slots[i];
            powers[slot] = group.len();
            for &(edge, sign) in group {
                mapped_edges.push(MappedEdge {
                    edge,
                    rho: slot + 1,
                    sign: sign * mapping.signs[i],
                });
            }
        }
        mapped_edges.sort_by_key(|e| e.edge);
        Some(PublishedMatch {
            family: self,
            native_loops_in_paper: mapping.available_to_required,
            powers,
            edges: mapped_edges,
        })
    }

    /// Find the complete published top sector obtained by removing one or
    /// more distinct native denominators. Preserve native powers of all
    /// retained lines, including multiple edges carrying the same momentum.
    pub fn proper_pinch(self, edges: &[(usize, Propagator)]) -> Option<PublishedPinch> {
        let lines = self.propagators();
        let required = &lines[..self.physical_lines()];
        let available = edges.iter().map(|(_, p)| *p).collect::<Vec<_>>();
        let binding = embed_subset(required, &available)?;
        let mut powers = [0; 11];
        let mut retained = Vec::new();
        let mut removed = Vec::new();
        for &(edge, p) in edges {
            let signed = binding.available_to_required.apply(p.coeff);
            let found = required.iter().enumerate().find_map(|(i, r)| {
                if r.mass != p.mass {
                    return None;
                }
                if signed == r.coeff {
                    Some((i, 1))
                } else if signed == r.coeff.map(|v| -v) {
                    Some((i, -1))
                } else {
                    None
                }
            });
            if let Some((i, sign)) = found {
                powers[i] += 1;
                retained.push(MappedEdge {
                    edge,
                    rho: i + 1,
                    sign,
                });
            } else {
                removed.push(edge);
            }
        }
        if removed.is_empty() {
            return None;
        }
        Some(PublishedPinch {
            family: self,
            paper_loops_in_native: binding.available_to_required,
            powers,
            retained,
            removed,
        })
    }
}

#[derive(Debug, Serialize, Deserialize)]
pub struct MappedEdge {
    pub edge: usize,
    /// One-based rho number in the publication.
    pub rho: usize,
    /// The signed native edge momentum equals sign times the published line.
    pub sign: i16,
}

#[derive(Debug, Serialize, Deserialize)]
pub struct PublishedMatch {
    pub family: PaperFamily,
    /// The two rows express the native k and l in the published variables.
    pub native_loops_in_paper: Transform,
    pub powers: [usize; 11],
    pub edges: Vec<MappedEdge>,
}

#[derive(Debug, Serialize, Deserialize)]
pub struct PublishedPinch {
    pub family: PaperFamily,
    /// The published loop variables as linear combinations of native momenta.
    pub paper_loops_in_native: Transform,
    pub powers: [usize; 11],
    pub retained: Vec<MappedEdge>,
    pub removed: Vec<usize>,
}

impl PublishedMatch {
    /// Substitute both native loop momenta in an arbitrary signed momentum.
    pub fn to_paper_momentum(&self, c: Coeff) -> [i32; 6] {
        let [k, l] = self.native_loops_in_paper.new_from_native;
        std::array::from_fn(|i| {
            i32::from(c[0]) * i32::from(k[i])
                + i32::from(c[1]) * i32::from(l[i])
                + if i >= 2 { i32::from(c[i]) } else { 0 }
        })
    }
}

#[cfg(test)]
mod tests;
