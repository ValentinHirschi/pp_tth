//! Exact two-loop affine routing. Coefficients multiply (k,l,p1,p2,pt,ptbar).
//! For every primitive pair of loop lines choose both signed momenta as a new
//! loop basis. This exhausts all common GL(2,Z) reparametrizations and external
//! translations between such families, while keeping the external labels fixed.

use super::inventory::{FermionComponent, fermion_components, ghost_components};
use crate::{contraction::TwoLoopGraphInfo, families::Mass};
use feynkit_graph::FeynmanDiagram;
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};

pub type Coeff = [i16; 6];

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct Propagator {
    pub mass: Mass,
    pub coeff: Coeff,
}

impl Propagator {
    /// k²,2k·l,l²,2k·(p1,p2,pt,ptbar),2l·(p1,p2,pt,ptbar).
    pub fn loop_coefficients(&self) -> [i32; 11] {
        let [a, b, r, s, t, u] = self.coeff.map(i32::from);
        [
            a * a,
            a * b,
            b * b,
            a * r,
            a * s,
            a * t,
            a * u,
            b * r,
            b * s,
            b * t,
            b * u,
        ]
    }
}

#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct Family {
    pub propagators: Vec<Propagator>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct Transform {
    /// Each row is a signed native line: (K,L) = A(k,l) + B(p1,p2,pt,ptbar).
    pub new_from_native: [Coeff; 2],
}

impl Transform {
    /// A signed edge momentum in the canonical variables. Its sign is kept.
    pub fn apply(&self, c: Coeff) -> Coeff {
        let [x, y] = self.new_from_native;
        let det = x[0] * y[1] - x[1] * y[0];
        let a = (c[0] * y[1] - c[1] * y[0]) / det;
        let b = (c[1] * x[0] - c[0] * x[1]) / det;
        [
            a,
            b,
            c[2] - a * x[2] - b * y[2],
            c[3] - a * x[3] - b * y[3],
            c[4] - a * x[4] - b * y[4],
            c[5] - a * x[5] - b * y[5],
        ]
    }
}

fn oriented(c: Coeff) -> (Coeff, i16) {
    let s = if c[0] != 0 {
        c[0].signum()
    } else {
        c[1].signum()
    };
    (c.map(|v| s * v), s)
}

impl Family {
    pub fn canonicalize(props: &[Propagator]) -> Result<(Self, Transform), String> {
        if props.iter().any(|p| p.coeff[..2] == [0, 0]) {
            return Err("loop-independent bridges must be kept outside the two-loop family".into());
        }
        let mut best: Option<(Vec<Propagator>, Transform)> = None;
        let coeff = props.iter().map(|p| p.coeff).collect::<BTreeSet<_>>();
        for x in &coeff {
            for y in &coeff {
                if (x[0] * y[1] - x[1] * y[0]).abs() != 1 {
                    continue;
                }
                for sx in [-1, 1] {
                    for sy in [-1, 1] {
                        let map = Transform {
                            new_from_native: [x.map(|v| v * sx), y.map(|v| v * sy)],
                        };
                        let mut key = props
                            .iter()
                            .map(|q| Propagator {
                                mass: q.mass,
                                coeff: oriented(map.apply(q.coeff)).0,
                            })
                            .collect::<Vec<_>>();
                        key.sort_unstable();
                        key.dedup();
                        if best.as_ref().is_none_or(|(previous, _)| key < *previous) {
                            best = Some((key, map));
                        }
                    }
                }
            }
        }
        let (propagators, tr) = best.ok_or("two-loop family has no primitive loop-line basis")?;
        Ok((Self { propagators }, tr))
    }

    /// Exact rank in the 11 loop-dependent scalar products k²,2k·l,l²,
    /// 2k·p[1,2,t,tbar],2l·p[1,2,t,tbar]. Constants do not enter this rank.
    pub fn denominator_rank(&self) -> usize {
        let mut rows = self
            .propagators
            .iter()
            .map(|p| p.loop_coefficients().map(i128::from))
            .collect::<Vec<_>>();
        let mut rank = 0;
        for column in 0..11 {
            let Some(pivot) = (rank..rows.len()).find(|&j| rows[j][column] != 0) else {
                continue;
            };
            rows.swap(rank, pivot);
            let pivot = rows[rank];
            for row in &mut rows[rank + 1..] {
                let c = row[column];
                if c == 0 {
                    continue;
                }
                for j in column..11 {
                    row[j] = row[j] * pivot[column] - pivot[j] * c;
                }
                let mut div = 0i128;
                for &v in row.iter() {
                    let mut b = v.abs();
                    while b > 0 {
                        (div, b) = (b, div % b);
                    }
                }
                if div > 1 {
                    for v in row.iter_mut() {
                        *v /= div;
                    }
                }
            }
            rank += 1;
        }
        rank
    }
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct RoutedEdge {
    pub edge: usize,
    pub pdg: i64,
    pub mass: Mass,
    pub source: usize,
    pub target: usize,
    /// Signed source-to-target native momentum.
    pub coeff: Coeff,
    pub slot: Option<usize>,
    pub canonical_sign: i16,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct RoutedGraph {
    pub id: String,
    pub name: String,
    pub vertices: BTreeMap<usize, String>,
    pub external_vertices: [usize; 5],
    pub fermions: Vec<FermionComponent>,
    #[serde(default)]
    pub ghosts: Vec<FermionComponent>,
    pub edges: Vec<RoutedEdge>,
    pub family: Family,
    pub transform: Transform,
    pub powers: Vec<usize>,
    pub rank: usize,
    pub weight: String,
}

pub fn route_diagram(g: &FeynmanDiagram) -> Result<RoutedGraph, String> {
    // Shares the native external-orientation and vertex-conservation checks
    // with the D-dimensional numerator contractor.
    let info = TwoLoopGraphInfo::from_diagram(g)?;
    let mut fermions = fermion_components(g)?;
    fermions.sort_by_key(|c| (c.external.is_empty(), c.pdg, c.edges[0]));
    let mut ext = [usize::MAX; 5];
    let mut edges = Vec::new();
    let mut props = Vec::new();
    for e in info.edges {
        if let Some(index) = e.external_index {
            ext[index] = e.source.or(e.target).ok_or("external edge has no vertex")?;
            continue;
        }
        let [a, b] = e.loops;
        let [p, q, r, s] = e.shift;
        let coeff = [a, b, p, q, r, s];
        let mass = if e.massless {
            Mass::Zero
        } else {
            match e.pdg.abs() {
                6 => Mass::Top,
                25 => Mass::Higgs,
                _ => return Err("unexpected massive edge".into()),
            }
        };
        if a != 0 || b != 0 {
            props.push(Propagator { mass, coeff });
        }
        edges.push(RoutedEdge {
            edge: e.edge,
            pdg: e.pdg,
            mass,
            source: e.source.ok_or("internal source missing")?,
            target: e.target.ok_or("internal target missing")?,
            coeff,
            slot: None,
            canonical_sign: 0,
        });
    }
    if ext.contains(&usize::MAX) {
        return Err("missing labelled external attachment".into());
    }
    let (family, transform) = Family::canonicalize(&props)?;
    let mut powers = vec![0; family.propagators.len()];
    for e in &mut edges {
        if e.coeff[..2] == [0, 0] {
            continue;
        }
        let (coeff, sign) = oriented(transform.apply(e.coeff));
        let index = family
            .propagators
            .binary_search(&Propagator {
                mass: e.mass,
                coeff,
            })
            .map_err(|_| "lost canonical propagator")?;
        e.slot = Some(index);
        e.canonical_sign = sign;
        powers[index] += 1;
    }
    let mut vertices = BTreeMap::new();
    let mut qcd = 0;
    let mut yukawa = 0;
    for (id, v) in g.vertices() {
        let rule = g
            .model()
            .vertex_rule_by_id(v.interaction.ok_or("missing rule")?)
            .map_err(|e| e.to_string())?;
        let orders = rule.coupling_orders(g.model());
        if let Some(o) = orders.get("QCD") {
            qcd += o
        } else {
            let mut legs = rule
                .particles
                .iter()
                .map(|i| g.model().particle_by_id(*i).map(|p| p.pdg_code))
                .collect::<Result<Vec<_>, _>>()
                .map_err(|e| e.to_string())?;
            legs.sort_unstable();
            if legs != [-6, 6, 25] {
                return Err("unexpected electroweak vertex".into());
            }
            yukawa += 1;
        }
        vertices.insert(id.0, rule.name.clone());
    }
    if (qcd, yukawa) != (6, 1) {
        return Err(format!("unexpected QCD/Yukawa powers {qcd}/{yukawa}"));
    }
    let rank = family.denominator_rank();
    Ok(RoutedGraph {
        id: info.id,
        name: info.name,
        vertices,
        external_vertices: ext,
        fermions,
        ghosts: ghost_components(g)?,
        edges,
        family,
        transform,
        powers,
        rank,
        weight: g.overall_factor().to_string(),
    })
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct Embedding {
    pub available_to_required: Transform,
    /// slots[i] indexes the available propagator matching required line i.
    pub slots: Vec<usize>,
    /// q_available[slots[i]]=signs[i]*q_required[i] in the required chart.
    pub signs: Vec<i16>,
}

/// Find an exact embedding of an ordered rank-two sector in an available list.
/// Extra available lines are pinched. The witness fixes all external labels and
/// allows a single unimodular loop change and a translation by external momenta.
pub fn embed_subset(required: &[Propagator], available: &[Propagator]) -> Option<Embedding> {
    if required.len() > available.len()
        || required
            .iter()
            .chain(available)
            .any(|q| q.coeff[..2] == [0, 0])
    {
        return None;
    }
    let (u, v) = required.iter().find_map(|u| {
        required
            .iter()
            .find(|v| (u.coeff[0] * v.coeff[1] - u.coeff[1] * v.coeff[0]).abs() == 1)
            .map(|v| (u, v))
    })?;
    let det = u.coeff[0] * v.coeff[1] - u.coeff[1] * v.coeff[0];
    for x in available.iter().filter(|x| x.mass == u.mass) {
        for y in available.iter().filter(|y| {
            y.mass == v.mass && (x.coeff[0] * y.coeff[1] - x.coeff[1] * y.coeff[0]).abs() == 1
        }) {
            for sx in [-1, 1] {
                for sy in [-1, 1] {
                    let x: Coeff = std::array::from_fn(|j| {
                        sx * x.coeff[j] - if j < 2 { 0 } else { u.coeff[j] }
                    });
                    let y: Coeff = std::array::from_fn(|j| {
                        sy * y.coeff[j] - if j < 2 { 0 } else { v.coeff[j] }
                    });
                    let tr = Transform {
                        new_from_native: [
                            std::array::from_fn(|j| (v.coeff[1] * x[j] - u.coeff[1] * y[j]) / det),
                            std::array::from_fn(|j| (u.coeff[0] * y[j] - v.coeff[0] * x[j]) / det),
                        ],
                    };
                    let coordinates = available
                        .iter()
                        .map(|p| (p.mass, oriented(tr.apply(p.coeff))))
                        .collect::<Vec<_>>();
                    let mut slots = Vec::new();
                    let mut signs = Vec::new();
                    for r in required {
                        let (c, s) = oriented(r.coeff);
                        let found = coordinates.iter().enumerate().find(|(i, (mass, (a, _)))| {
                            *mass == r.mass && *a == c && !slots.contains(i)
                        });
                        let Some((i, (_, (_, t)))) = found else { break };
                        slots.push(i);
                        signs.push(s * t);
                    }
                    if slots.len() == required.len() {
                        return Some(Embedding {
                            available_to_required: tr,
                            slots,
                            signs,
                        });
                    }
                }
            }
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn exact_embedding_recovers_shift_shear_reflection_and_pinch() {
        let prop = |c| Propagator {
            mass: Mass::Zero,
            coeff: c,
        };
        let required = [
            [1, 0, 0, 0, 0, 0],
            [1, 0, -1, -1, 0, 0],
            [0, 1, 0, 0, 0, 0],
            [0, 1, -1, -1, 0, 0],
            [1, -1, 0, 0, 0, 0],
        ]
        .map(prop);
        let map = Transform {
            new_from_native: [[1, 1, 0, 0, 1, 0], [0, -1, 1, 0, 0, 0]],
        };
        let mut available = required.map(|p| prop(map.apply(p.coeff))).to_vec();
        available.reverse();
        available.push(prop([0, 1, 0, 0, 0, 1]));
        let witness = embed_subset(&required, &available).unwrap();
        for (i, (slot, sign)) in witness.slots.iter().zip(&witness.signs).enumerate() {
            assert_eq!(
                witness.available_to_required.apply(available[*slot].coeff),
                required[i].coeff.map(|x| sign * x)
            );
        }
        let (a, _) = Family::canonicalize(&required).unwrap();
        let (b, _) = Family::canonicalize(&available[..5]).unwrap();
        assert_eq!(a, b);
        assert_eq!(a.denominator_rank(), 5);
        let mut wrong = required;
        wrong[4].mass = Mass::Top;
        assert!(embed_subset(&wrong, &available).is_none());
    }
}
