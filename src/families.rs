//! Labelled one-loop denominator families for on-shell ttH production.
//!
//! A shift is a vector in the independent physical momenta p1, p2, pt, ptbar.
//! The incoming beams have positive energy and pH = p1 + p2 - pt - ptbar.
//! All edge momenta point from the source to the target of the native graph.

use feynkit_generator::{GenerationFilter, GenerationOptions, GenerationResult, Process};
use feynkit_graph::{EdgeId, ExternalState, FeynmanDiagram};
use feynkit_model::{ComplexValue, Model, ParameterCard};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

mod couplings;
mod sectors;
pub(crate) use couplings::pinned_unit_couplings;
pub use couplings::{UnitCouplings, unit_qcd_couplings};
pub use sectors::{
    ElementaryCorner, Interval, Inventory, ScalarSector, SectorCensus, SectorRecord, square,
};

pub type Shift = [i16; 4];

const EXTERNAL: [Shift; 5] = [
    [1, 0, 0, 0],
    [0, 1, 0, 0],
    [0, 0, 1, 0],
    [0, 0, 0, 1],
    [1, 1, -1, -1],
];

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Channel {
    Gg,
    Qqbar,
}

/// Embedded HEPKit Standard Model with its sm-no_b_mass restriction. Widths
/// of the external heavy states are zero for the real on-shell calculation.
pub fn tt_h_model() -> Result<Arc<Model>, String> {
    let mut model = Model::standard_model();
    let mut card = ParameterCard::from_json(include_str!("families/restrict_no_b_mass.json"))
        .map_err(|e| e.to_string())?;
    for name in ["WT", "WH"] {
        card.insert(name.to_string(), ComplexValue::new(0.0, 0.0));
    }
    model
        .apply_parameter_card(&card)
        .map_err(|e| e.to_string())?;
    model.simplify_zero_values().map_err(|e| e.to_string())?;
    Ok(Arc::new(model))
}

/// Generate native amputated Born or one-loop graphs. A light down quark
/// represents one external flavour. The internal sum includes five massless
/// quarks, the top, gluon and ghost. The only Yukawa vertex is the top Yukawa.
pub fn generate_diagrams(
    channel: Channel,
    loops: usize,
    model: Arc<Model>,
) -> Result<GenerationResult, String> {
    if loops > 1 {
        return Err("this process definition supports Born and one loop".into());
    }
    generate_qcd(
        channel,
        loops,
        model,
        &[1, 2, 3, 4, 5],
        GenerationOptions::default(),
    )
}

pub(crate) fn generate_qcd(
    channel: Channel,
    loops: usize,
    model: Arc<Model>,
    light: &[i64],
    options: GenerationOptions,
) -> Result<GenerationResult, String> {
    let incoming = match channel {
        Channel::Gg => [21_i64, 21],
        Channel::Qqbar => [1, -1],
    };
    let selected = [21_i64, 9000005, 6, 25]
        .into_iter()
        .chain(light.iter().copied())
        .map(Into::into)
        .collect();
    // HEPKit keeps symbolic couplings when applying a parameter card.
    // Selecting the QCD rules and the ttH rule explicitly enforces yt only.
    let mut vertices = Vec::new();
    for rule in model.vertex_rules() {
        let orders = rule.coupling_orders(&model);
        let mut pdgs = rule
            .particles
            .iter()
            .map(|id| model.particle_by_id(*id).map(|p| p.pdg_code))
            .collect::<Result<Vec<_>, _>>()
            .map_err(|e| e.to_string())?;
        pdgs.sort_unstable();
        if (orders.len() == 1 && orders.contains_key("QCD")) || pdgs == [-6, 6, 25] {
            vertices.push(rule.name.clone().into());
        }
    }
    let process = Process::new(incoming, [6_i64, -6, 25])
        .with_particle_filters(None, Some(selected), Some(vertices), Vec::new())
        .map_err(|e| e.to_string())?;
    let qcd = 2 + 2 * loops;
    let orders = BTreeMap::from([
        ("QCD".into(), (qcd, Some(qcd))),
        ("QED".into(), (1, Some(1))),
    ]);
    // Field renormalization supplies external self energies. At two loops
    // the routing inventory also cuts surviving on-shell bridges explicitly.
    let options = options
        .with_loop_count(loops, loops)
        .map_err(|e| e.to_string())?
        .with_graph_filter(GenerationFilter::SelfEnergy(Default::default()))
        .with_graph_filter(GenerationFilter::CouplingOrders(orders))
        .threads(1);
    process
        .generate_diagrams(model, &options)
        .map_err(|e| e.to_string())
}

#[derive(Debug, Copy, Clone, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Mass {
    Zero,
    Top,
    Higgs,
}

#[derive(Debug, Copy, Clone, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct Propagator {
    pub mass: Mass,
    pub shift: Shift,
}

impl Propagator {
    /// Integer coefficients of (K²,2K·p1,2K·p2,2K·pt,2K·ptbar) and
    /// (mt²,mH²,s12,t13,t14,t23,t24) in this inverse propagator.
    pub fn coefficients(&self) -> ([i16; 5], Interval) {
        let [a, b, c, d] = self.shift;
        let mut constant = square(self.shift);
        match self.mass {
            Mass::Zero => (),
            Mass::Top => constant[0] -= 1,
            Mass::Higgs => constant[1] -= 1,
        }
        ([1, a, b, c, d], constant)
    }
}

#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct Family {
    /// Distinct denominators (K + shift)^2 - mass^2 in canonical slot order.
    pub propagators: Vec<Propagator>,
}

/// K = sign * (k + origin), where k is HEPKit's native loop variable.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct LoopTransform {
    pub sign: i16,
    pub origin: Shift,
}

impl LoopTransform {
    pub fn apply_shift(&self, shift: Shift) -> Shift {
        std::array::from_fn(|i| self.sign * (shift[i] - self.origin[i]))
    }
}

impl Family {
    /// Identify a denominator set under one common translation and reflection.
    /// Each candidate translation anchors an input propagator at zero.
    pub fn canonicalize(props: &[Propagator]) -> (Self, LoopTransform) {
        let mut best = None;
        for origin in props.iter().map(|p| p.shift).collect::<BTreeSet<_>>() {
            for sign in [1, -1] {
                let map = LoopTransform { sign, origin };
                let mut canonical: Vec<_> = props
                    .iter()
                    .map(|p| Propagator {
                        mass: p.mass,
                        shift: map.apply_shift(p.shift),
                    })
                    .collect();
                canonical.sort_unstable();
                canonical.dedup();
                if best.as_ref().is_none_or(|(prev, _)| &canonical < prev) {
                    best = Some((canonical, map));
                }
            }
        }
        let (propagators, map) = best.unwrap_or((
            Vec::new(),
            LoopTransform {
                sign: 1,
                origin: [0; 4],
            },
        ));
        (Self { propagators }, map)
    }
}

/// Native edge momentum is native_loop_sign * k + native_shift. A zero loop
/// sign denotes a tree propagator. For a loop edge its momentum equals
/// canonical_sign * (K + family.propagators[slot].shift).
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct RoutedEdge {
    pub edge: usize,
    pub source: usize,
    pub target: usize,
    pub pdg: i64,
    pub mass: Mass,
    pub native_loop_sign: i16,
    pub native_shift: Shift,
    pub slot: Option<usize>,
    pub canonical_sign: i16,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct RoutedGraph {
    pub id: String,
    pub name: String,
    pub family: Family,
    pub transform: LoopTransform,
    /// Physical momenta in the order of the native basis.external_edges.
    pub external_columns: Vec<Shift>,
    /// Attachment of p1,p2,pt,ptbar,pH, in that order.
    pub external_vertices: [usize; 5],
    /// Native Standard Model vertex rule name at each vertex ID.
    pub vertices: BTreeMap<usize, String>,
    pub edges: Vec<RoutedEdge>,
    pub powers: Vec<usize>,
}

/// Source-to-target physical momenta of each native external edge. This
/// also applies to the Born graphs used for the interference.
pub fn external_carriers(diagram: &FeynmanDiagram) -> Result<BTreeMap<EdgeId, Shift>, String> {
    let mut carriers = BTreeMap::new();
    let mut labels = BTreeSet::new();
    for (edge, ends, data) in diagram.edges() {
        if let Some(leg) = &data.external {
            let index = leg.index;
            if index >= EXTERNAL.len() || !labels.insert(index) {
                return Err(format!("unexpected or repeated external index {index}"));
            }
            let incoming = leg.state == ExternalState::Incoming;
            if incoming != (index < 2) {
                return Err(format!("unexpected state for external index {index}"));
            }
            let direction = match (ends.source, ends.target) {
                (None, Some(_)) => 1,
                (Some(_), None) => -1,
                _ => return Err(format!("external edge {} lacks one boundary", edge.0)),
            };
            let sign = if incoming { direction } else { -direction };
            carriers.insert(edge, EXTERNAL[index].map(|x| sign * x));
        }
    }
    if labels.len() != EXTERNAL.len() {
        return Err(format!(
            "{} requires five distinct external labels",
            diagram.name()
        ));
    }
    Ok(carriers)
}

/// Convert native routing coordinates to labelled physical momenta and
/// validate all five external legs and momentum conservation at every vertex.
pub fn route_diagram(diagram: &FeynmanDiagram) -> Result<RoutedGraph, String> {
    let basis = diagram.loop_momentum_basis();
    if basis.loop_edges.len() != 1 || basis.external_edges.len() != 5 {
        return Err(format!(
            "{} requires one loop and five external legs",
            diagram.name()
        ));
    }
    let carriers = external_carriers(diagram)?;
    let columns: Vec<_> = basis
        .external_edges
        .iter()
        .map(|e| {
            carriers
                .get(e)
                .copied()
                .ok_or_else(|| format!("unmapped external edge {}", e.0))
        })
        .collect::<Result<_, _>>()?;
    let mut conservation = BTreeMap::new();
    let mut props = Vec::new();
    let mut edges = Vec::new();
    let mut external_vertices = [0; 5];
    for (id, ends, data) in diagram.edges() {
        if data.is_dummy {
            return Err(format!("unexpected dummy edge in {}", diagram.name()));
        }
        let sig = basis
            .edge_signatures
            .get(&id)
            .ok_or("incomplete native edge routing")?;
        let (loops, external) = sig.integer_coefficients();
        if loops.len() != 1 || external.len() != columns.len() {
            return Err("native routing has inconsistent signature dimensions".into());
        }
        let l = loops[0] as i16;
        let shift: Shift = std::array::from_fn(|i| {
            external
                .iter()
                .zip(&columns)
                .map(|(c, p)| *c as i16 * p[i])
                .sum()
        });
        for (vertex, sign) in [(ends.source, 1), (ends.target, -1)] {
            if let Some(v) = vertex {
                let balance = conservation.entry(v).or_insert([0_i16; 5]);
                balance[0] += sign * l;
                for i in 0..4 {
                    balance[1 + i] += sign * shift[i];
                }
            }
        }
        if let Some(expected) = carriers.get(&id) {
            if l != 0 || shift != *expected {
                return Err(format!(
                    "{} external edge {} routed as {shift:?}, expected {expected:?}",
                    diagram.name(),
                    id.0
                ));
            }
            let external = data
                .external
                .as_ref()
                .ok_or("external leg metadata missing")?;
            external_vertices[external.index] = ends
                .source
                .or(ends.target)
                .ok_or("external attachment missing")?
                .0;
            continue;
        }
        let model = diagram.model();
        let particle = model
            .particle_by_id(data.particle)
            .map_err(|e| e.to_string())?;
        let mass = if particle.is_massless(model) {
            Mass::Zero
        } else {
            match particle.pdg_code.abs() {
                6 => Mass::Top,
                25 => Mass::Higgs,
                _ => {
                    return Err(format!(
                        "unexpected massive internal particle {}",
                        particle.name
                    ));
                }
            }
        };
        if l != 0 {
            if l.abs() != 1 {
                return Err(format!("loop edge {} is not primitive", id.0));
            }
            props.push(Propagator {
                mass,
                shift: shift.map(|x| l * x),
            });
        }
        edges.push(RoutedEdge {
            edge: id.0,
            source: ends.source.ok_or("internal edge has no source")?.0,
            target: ends.target.ok_or("internal edge has no target")?.0,
            pdg: particle.pdg_code,
            mass,
            native_loop_sign: l,
            native_shift: shift,
            slot: None,
            canonical_sign: 0,
        });
    }
    if conservation.values().any(|b| *b != [0; 5]) || props.is_empty() {
        return Err(format!(
            "{} has inconsistent native loop routing",
            diagram.name()
        ));
    }
    let (family, transform) = Family::canonicalize(&props);
    let mut powers = vec![0; family.propagators.len()];
    for e in &mut edges {
        if e.native_loop_sign == 0 {
            continue;
        }
        let shift = transform.apply_shift(e.native_shift.map(|x| e.native_loop_sign * x));
        let slot = family
            .propagators
            .binary_search(&Propagator {
                mass: e.mass,
                shift,
            })
            .map_err(|_| "lost a loop denominator during canonicalization")?;
        e.slot = Some(slot);
        e.canonical_sign = e.native_loop_sign * transform.sign;
        powers[slot] += 1;
    }
    let mut vertices = BTreeMap::new();
    let mut qcd_order = 0;
    let mut yukawa_count = 0;
    for (id, vertex) in diagram.vertices() {
        let rule = diagram
            .model()
            .vertex_rule_by_id(vertex.interaction.ok_or("missing vertex rule")?)
            .map_err(|e| e.to_string())?;
        let orders = rule.coupling_orders(diagram.model());
        if orders.len() == 1 && orders.contains_key("QCD") {
            qcd_order += orders["QCD"];
        } else {
            let mut pdgs = rule
                .particles
                .iter()
                .map(|id| diagram.model().particle_by_id(*id).map(|p| p.pdg_code))
                .collect::<Result<Vec<_>, _>>()
                .map_err(|e| e.to_string())?;
            pdgs.sort_unstable();
            if pdgs != [-6, 6, 25] || orders.get("QED") != Some(&1) {
                return Err(format!(
                    "{} has an unexpected interaction {}",
                    diagram.name(),
                    rule.name
                ));
            }
            yukawa_count += 1;
        }
        vertices.insert(id.0, rule.name.clone());
    }
    if qcd_order != 4 || yukawa_count != 1 {
        return Err(format!(
            "{} has QCD order {qcd_order} and {yukawa_count} top Yukawa insertions",
            diagram.name()
        ));
    }
    Ok(RoutedGraph {
        id: format!("{:032x}", diagram.id().0),
        name: diagram.name().to_owned(),
        family,
        transform,
        external_columns: columns,
        external_vertices,
        vertices,
        edges,
        powers,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn propagator(mass: Mass, shift: Shift) -> Propagator {
        Propagator { mass, shift }
    }

    #[test]
    fn anchored_keys_preserve_labelled_crossings_and_original_slots() {
        let props = [
            propagator(Mass::Zero, [0; 4]),
            propagator(Mass::Top, [0, 0, 1, 0]),
            propagator(Mass::Top, [-1, 0, 1, 0]),
        ];
        let (key, _) = Family::canonicalize(&props);
        let origin = [3, -1, 2, 1];
        let moved: Vec<_> = props
            .iter()
            .rev()
            .map(|p| propagator(p.mass, std::array::from_fn(|i| origin[i] - p.shift[i])))
            .collect();
        let (new_key, map) = Family::canonicalize(&moved);
        assert_eq!(key, new_key);
        for p in &moved {
            assert!(
                key.propagators
                    .contains(&propagator(p.mass, map.apply_shift(p.shift)))
            );
        }
        let mut crossed = props;
        crossed[2].shift.swap(0, 1);
        assert_ne!(key, Family::canonicalize(&crossed).0);
        let mut repeated = props.to_vec();
        repeated.push(props[1]);
        assert_eq!(key, Family::canonicalize(&repeated).0);
        assert!(key.pinches().contains(&Family {
            propagators: vec![]
        }));
    }

    #[test]
    fn exact_onshell_intervals_distinguish_routing_from_scalar_identity() {
        let positive = |i| std::array::from_fn(|j| i32::from(i == j));
        assert_eq!(square(EXTERNAL[2]), positive(0));
        assert_eq!(square(EXTERNAL[4]), positive(1));
        assert_eq!(square([1, 1, 0, 0]), positive(2));
        assert_eq!(square([1, 0, -1, 0]), positive(3));
        assert_eq!(square([1, 0, 0, -1]), positive(4));
        assert_eq!(square([0, 1, -1, 0]), positive(5));
        assert_eq!(square([0, 1, 0, -1]), positive(6));

        let bubble = |shift| {
            Family::canonicalize(&[propagator(Mass::Zero, [0; 4]), propagator(Mass::Top, shift)]).0
        };
        let top = bubble(EXTERNAL[2]);
        let antitop = bubble(EXTERNAL[3]);
        assert_ne!(top, antitop);
        let (sector, perm) = ScalarSector::with_slots(&top);
        assert_eq!(perm.len(), 2);
        assert_eq!(sector, ScalarSector::from_family(&antitop));
        assert_eq!(
            sector.elementary_corner(),
            Some(ElementaryCorner::OnShellBubble(Mass::Top))
        );
        let light = Family::canonicalize(&[
            propagator(Mass::Zero, [0; 4]),
            propagator(Mass::Zero, EXTERNAL[1]),
        ])
        .0;
        assert!(ScalarSector::from_family(&light).is_scaleless());
        let heavy = propagator(Mass::Top, [1, 0, -1, 0]);
        let (loop_coefficients, constant) = heavy.coefficients();
        assert_eq!(loop_coefficients, [1, 1, 0, -1, 0]);
        assert_eq!(constant, [-1, 0, 0, 1, 0, 0, 0]);
    }
}
