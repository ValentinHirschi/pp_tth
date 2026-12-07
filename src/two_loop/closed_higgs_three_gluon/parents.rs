//! Native labelled parents for H on a closed top cycle in gg to ttbar H.
use crate::{
    amplitude::C64,
    contraction::{DiagramProjector, HelicityTargets, MasterProjection},
    families::{Channel, RoutedGraph, ScalarSector, generate_diagrams, route_diagram, tt_h_model},
    kinematics::PhaseSpacePoint,
    master_bank::SectorCatalog,
};
use std::collections::BTreeMap;
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Debug)]
pub enum GluonBridge {
    K,
    S,
    R1,
    R2,
}
impl GluonBridge {
    pub fn from_shift(q: [i16; 4]) -> Result<Self, String> {
        match q {
            [0, 0, 1, 1] | [0, 0, -1, -1] => Ok(Self::K),
            [1, 1, 0, 0] | [-1, -1, 0, 0] => Ok(Self::S),
            [0, 1, -1, -1] | [0, -1, 1, 1] => Ok(Self::R1), // (p1-H)²
            [1, 0, -1, -1] | [-1, 0, 1, 1] => Ok(Self::R2), // (p2-H)²
            _ => Err(format!("unexpected closed-Higgs bridge {q:?}")),
        }
    }
    pub fn index(self) -> usize {
        self as usize
    }
}

#[derive(Debug, PartialEq, Eq, PartialOrd, Ord, Clone, Copy)]
pub enum ParentClass {
    Box,
    Triangle(GluonBridge),
    Compton(GluonBridge),
}
impl ParentClass {
    pub fn bubbles(self) -> Vec<GluonBridge> {
        match self {
            Self::Box => vec![GluonBridge::K],
            Self::Triangle(bridge) => vec![GluonBridge::K, bridge],
            Self::Compton(bridge) => vec![bridge],
        }
    }
    pub fn from_topology(
        top_loop: usize,
        top_tree: usize,
        mut bridges: Vec<GluonBridge>,
    ) -> Result<Self, String> {
        bridges.sort_unstable();
        match (top_loop, top_tree, bridges.as_slice()) {
            (4, 0, [GluonBridge::K]) => Ok(Self::Box),
            (
                3,
                0,
                [
                    GluonBridge::K,
                    b @ (GluonBridge::S | GluonBridge::R1 | GluonBridge::R2),
                ],
            ) => Ok(Self::Triangle(*b)),
            (3, 1, [b @ (GluonBridge::R1 | GluonBridge::R2)]) => Ok(Self::Compton(*b)),
            _ => Err(format!(
                "unexpected H-on-top-cycle topology {top_loop}/{top_tree}/{bridges:?}"
            )),
        }
    }
}

/// Identify one of the 20 native gg diagrams with the Higgs on a closed top cycle.
pub fn classify_parent(g: &RoutedGraph) -> Result<Option<ParentClass>, String> {
    let loop_edges: Vec<_> = g.edges.iter().filter(|e| e.slot.is_some()).collect();
    let h = g.external_vertices[4];
    if !loop_edges.iter().all(|e| e.pdg.unsigned_abs() == 6)
        || !loop_edges.iter().any(|e| e.source == h || e.target == h)
    {
        return Ok(None);
    }
    let trees = g.edges.iter().filter(|e| e.slot.is_none());
    let top_tree = trees.clone().filter(|e| e.pdg.unsigned_abs() == 6).count();
    let bridges = trees
        .filter(|e| e.pdg == 21)
        .map(|e| GluonBridge::from_shift(e.native_shift))
        .collect::<Result<Vec<_>, _>>()?;
    Ok(Some(ParentClass::from_topology(
        loop_edges.len(),
        top_tree,
        bridges,
    )?))
}

pub struct ClosedHiggsParents {
    programs: BTreeMap<ParentClass, Vec<(String, DiagramProjector)>>,
    catalog: SectorCatalog,
}
impl ClosedHiggsParents {
    /// Generate all labelled one-loop gg graphs once and select the 20 proper
    /// massive Hggg boxes, Hgg/three-gluon partners and Hgg Compton parents.
    pub fn native() -> Result<Self, String> {
        let generated = generate_diagrams(Channel::Gg, 1, tt_h_model()?)?;
        let mut programs = BTreeMap::<ParentClass, Vec<(String, DiagramProjector)>>::new();
        let mut families = Vec::new();
        for g in &generated.diagrams {
            let route = route_diagram(g)?;
            if let Some(class) = classify_parent(&route)? {
                programs
                    .entry(class)
                    .or_default()
                    .push((route.name, DiagramProjector::new(g, Channel::Gg)?));
            }
            families.push(route.family);
        }
        let counts: Vec<_> = programs.values().map(Vec::len).collect();
        if counts != [6, 2, 2, 2, 4, 4] {
            return Err(format!("unexpected closed-Higgs parent counts {counts:?}"));
        }
        Ok(Self {
            programs,
            catalog: SectorCatalog::from_families(families),
        })
    }
}

impl ClosedHiggsParents {
    pub fn groups(&self) -> &BTreeMap<ParentClass, Vec<(String, DiagramProjector)>> {
        &self.programs
    }
    pub fn catalog(&self) -> &SectorCatalog {
        &self.catalog
    }
    /// Project one massive current onto the caller's ordered scalar basis.
    /// The standard gluon bank has 82 columns. For a requested output order n,
    /// use last_weight_power=n+2. A Ward index 0 or 1 replaces the beam
    /// polarization with its momentum divided by its positive energy.
    pub fn project<'a>(
        &'a self,
        class: ParentClass,
        point: &PhaseSpacePoint,
        ordered: &[ScalarSector],
        last_weight_power: i32,
        ward_beam: Option<usize>,
    ) -> Result<MasterProjection<'a>, String> {
        self.project_with(
            class,
            point,
            ordered,
            last_weight_power,
            |program| match ward_beam {
                Some(beam) => program.gluon_ward(point, beam),
                None => program.at(point),
            },
        )
    }

    /// Use an explicit gauge representative for each physical gluon helicity.
    /// This is useful for sewing a separately evaluated three-gluon vertex.
    pub fn project_with_polarizations<'a>(
        &'a self,
        class: ParentClass,
        point: &PhaseSpacePoint,
        ordered: &[ScalarSector],
        last_weight_power: i32,
        beams: [[[C64; 4]; 2]; 2],
    ) -> Result<MasterProjection<'a>, String> {
        self.project_with(class, point, ordered, last_weight_power, |program| {
            program.gluon_polarizations(point, beams)
        })
    }

    fn project_with<'a>(
        &'a self,
        class: ParentClass,
        point: &PhaseSpacePoint,
        ordered: &[ScalarSector],
        last_weight_power: i32,
        project: impl Fn(&DiagramProjector) -> Result<HelicityTargets, String>,
    ) -> Result<MasterProjection<'a>, String> {
        let programs = self
            .programs
            .get(&class)
            .ok_or_else(|| format!("no native parent for {class:?}"))?;
        let mut matrix =
            MasterProjection::with_master_order(&self.catalog, point, ordered, last_weight_power)?;
        for (name, program) in programs {
            let targets = project(program).map_err(|e| format!("{name}: {e}"))?;
            matrix.add(&targets)?;
        }
        Ok(matrix)
    }
}
