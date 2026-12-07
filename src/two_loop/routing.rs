//! Exact two-loop affine routing. Coefficients multiply (k,l,p1,p2,pt,ptbar).
//! For every primitive pair of loop lines choose both signed momenta as a new
//! loop basis. This exhausts all common GL(2,Z) reparametrizations and external
//! translations between such families, while keeping the external labels fixed.

use super::inventory::{FermionComponent, fermion_components, ghost_components};
use crate::{
    contraction::TwoLoopGraphInfo,
    families::{Mass, Shift, square},
};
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
    /// A sufficient scale-free test in dimensional regularization. Two
    /// independent loop directions factor into one-loop integrals. With three
    /// directions, an all-massless family has no invariant scale if every
    /// shift and every shift difference has zero square after fixing the two
    /// momentum origins. This accepts either native or canonical line signs.
    pub fn proven_scaleless(&self) -> bool {
        let Some(basis) = self.propagators.iter().find_map(|x| {
            self.propagators.iter().find_map(|y| {
                let det = x.coeff[0] * y.coeff[1] - x.coeff[1] * y.coeff[0];
                (det.abs() == 1).then_some(Transform {
                    new_from_native: [x.coeff, y.coeff],
                })
            })
        }) else {
            return false;
        };
        let mut groups: BTreeMap<[i16; 2], Vec<(Mass, Shift)>> = BTreeMap::new();
        for p in &self.propagators {
            let [a, b, r, s, t, u] = oriented(basis.apply(p.coeff)).0;
            groups
                .entry([a, b])
                .or_default()
                .push((p.mass, [r, s, t, u]));
        }
        let no_scale = |points: &[(Mass, Shift)]| {
            points.iter().all(|(m, _)| *m == Mass::Zero)
                && points.iter().enumerate().all(|(i, (_, a))| {
                    points[i + 1..]
                        .iter()
                        .all(|(_, b)| square(std::array::from_fn(|j| a[j] - b[j])) == [0; 7])
                })
        };
        if groups.len() == 2 {
            return groups.values().any(|lines| no_scale(lines));
        }
        let mut points = vec![(Mass::Zero, [0; 4])];
        points.extend(groups.into_values().flatten());
        no_scale(&points)
    }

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

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct ExternalInsertion {
    pub bridge: usize,
    /// 0,1,2,3,4 represent the beams, top, antitop and Higgs.
    pub external_index: usize,
    pub loops: usize,
}

impl RoutedGraph {
    /// Find genuine external-leg insertions left by the generator filters.
    /// A cut must isolate one labelled external, a positive loop number and
    /// exactly the same particle as the on-shell bridge (up to conjugation).
    pub fn external_insertions(&self) -> Vec<ExternalInsertion> {
        let mut external_pdgs = [21, 21, 6, 6, 25];
        for c in &self.fermions {
            for &i in &c.external {
                external_pdgs[i] = c.pdg;
            }
        }
        let all = self.vertices.keys().copied().collect::<BTreeSet<_>>();
        let mut found = Vec::new();
        for e in self.edges.iter().filter(|e| e.slot.is_none()) {
            let [_, _, a, b, c, d] = e.coeff;
            let mut invariant = square([a, b, c, d]);
            match e.mass {
                Mass::Top => invariant[0] -= 1,
                Mass::Higgs => invariant[1] -= 1,
                Mass::Zero => (),
            }
            if invariant != [0; 7] {
                continue;
            }
            let mut side = BTreeSet::new();
            let mut pending = vec![e.source];
            while let Some(v) = pending.pop() {
                if !side.insert(v) {
                    continue;
                }
                for edge in self.edges.iter().filter(|edge| edge.edge != e.edge) {
                    if edge.source == v {
                        pending.push(edge.target);
                    }
                    if edge.target == v {
                        pending.push(edge.source);
                    }
                }
            }
            if side.contains(&e.target) {
                continue;
            }
            let mut labels = self
                .external_vertices
                .iter()
                .enumerate()
                .filter(|(_, v)| side.contains(v))
                .map(|(i, _)| i)
                .collect::<Vec<_>>();
            if labels.len() == 4 {
                side = all.difference(&side).copied().collect();
                labels = self
                    .external_vertices
                    .iter()
                    .enumerate()
                    .filter(|(_, v)| side.contains(v))
                    .map(|(i, _)| i)
                    .collect();
            }
            if let [i] = labels.as_slice()
                && e.pdg.abs() == external_pdgs[*i]
            {
                let edges = self
                    .edges
                    .iter()
                    .filter(|inside| side.contains(&inside.source) && side.contains(&inside.target))
                    .count();
                let loops = edges + 1 - side.len();
                if loops > 0 {
                    found.push(ExternalInsertion {
                        bridge: e.edge,
                        external_index: *i,
                        loops,
                    });
                }
            }
        }
        found
    }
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
    fn scaleless_factor_and_vacuum_are_invariant_under_loop_shifts() {
        let source = |mass, coeff| Propagator { mass, coeff };
        let gauge = |c| source(Mass::Zero, c);
        let map = Transform {
            new_from_native: [[0, 1, 0, 0, 0, 1], [1, 1, -1, 0, 1, 0]],
        };
        let check = |props: &[Propagator], scaleless| {
            let routed = Family {
                propagators: props
                    .iter()
                    .enumerate()
                    .map(|(i, p)| {
                        let coeff = map.apply(p.coeff);
                        source(p.mass, if i % 2 == 0 { coeff.map(|c| -c) } else { coeff })
                    })
                    .collect(),
            };
            assert_eq!(routed.proven_scaleless(), scaleless);
            assert_eq!(
                Family::canonicalize(props).unwrap().0.proven_scaleless(),
                scaleless
            );
        };
        let vacuum = [
            gauge([1, 0, 0, 0, 0, 0]),
            gauge([0, 1, 0, 0, 0, 0]),
            gauge([1, -1, 0, 0, 0, 0]),
        ];
        check(&vacuum, true);
        let mut bubble = vacuum.to_vec();
        bubble.push(gauge([1, 0, 1, 0, 0, 0]));
        check(&bubble, true); // p1 is lightlike.
        bubble.push(gauge([1, 0, 1, 1, 0, 0]));
        check(&bubble, false); // (p1+p2)^2 sets a scale.
        let mixed = [
            vacuum[0],
            gauge([1, 0, 1, 0, 0, 0]),
            source(Mass::Top, [0, 1, 0, 0, 0, 0]),
        ];
        check(&mixed, true); // A massive second factor cannot lift the scaleless first factor.
    }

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
