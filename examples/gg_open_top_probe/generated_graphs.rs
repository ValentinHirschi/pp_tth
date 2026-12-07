//! Compare the six native graph numerators and their common-bank reductions
//! directly with the independent three-master closed-top result.
use super::{C64, GgBorn, Result, family};
use pp_tth::{
    contraction::{DiagramProjector, MasterProjection},
    families::{Channel, ScalarSector, generate_diagrams, route_diagram, tt_h_model},
    kinematics::PhaseSpacePoint,
    master_bank::SectorCatalog,
};
use serde_json::{Value, json};
use std::time::Instant;

pub(super) struct Graphs {
    programs: Vec<DiagramProjector>,
    names: Vec<String>,
    catalog: SectorCatalog,
    ordered: [ScalarSector; 3],
}

impl Graphs {
    pub(super) fn new() -> Result<Self> {
        let o = [0, 0, 0, 0];
        let q = [1, 1, 0, 0];
        let families = [family(&[o]), family(&[o, q]), family(&[o, [1, 0, 0, 0], q])];
        let ordered = families.each_ref().map(ScalarSector::from_family);
        let catalog = SectorCatalog::from_families(families);
        let generated = generate_diagrams(Channel::Gg, 1, tt_h_model()?)?;
        let mut programs = Vec::new();
        let mut names = Vec::new();
        let mut counts = [0; 2];
        for diagram in &generated.diagrams {
            let route = route_diagram(diagram)?;
            let key = ScalarSector::from_family(&route.family);
            let Some(i) = ordered[1..].iter().position(|wanted| *wanted == key) else {
                continue;
            };
            if !route
                .edges
                .iter()
                .filter(|e| e.slot.is_some())
                .all(|e| e.pdg.unsigned_abs() == 6)
            {
                return Err(format!("non-top line in gg control graph {}", route.name).into());
            }
            programs.push(DiagramProjector::new(diagram, Channel::Gg)?);
            names.push(route.name);
            counts[i] += 1;
        }
        if counts != [2, 4] {
            return Err(format!(
                "expected 2 massive polarizations and 4 oriented triangles, got {counts:?}"
            )
            .into());
        }
        Ok(Self {
            programs,
            names,
            catalog,
            ordered,
        })
    }

    pub(super) fn check(
        &self,
        point: &PhaseSpacePoint,
        born: &GgBorn,
        weights: &[[f64; 3]; 5],
    ) -> Result<Value> {
        let start = Instant::now();
        let mut matrix = MasterProjection::new(&self.catalog, point, 4)?;
        for program in &self.programs {
            matrix.add(&program.at(point)?)?;
        }
        let elapsed = start.elapsed().as_secs_f64();
        let first = matrix.first_weight_power().unwrap_or(0).min(0);
        let floor = born
            .helicities
            .iter()
            .map(|h| h.light_quark_current.norm_squared().sqrt() * born.top_mass)
            .fold(0.0_f64, f64::max);
        let mut maximum = 0.0_f64;
        let mut max_relative = 0.0_f64;
        let mut entries = 0;
        for (j, key) in self.ordered.iter().enumerate() {
            let column = matrix
                .masters
                .iter()
                .position(|m| m == key)
                .ok_or("missing reduced graph column")?;
            for n in first..=4 {
                let coefficient = usize::try_from(n)
                    .ok()
                    .map_or(0., |order| weights[order][j]);
                let zero = [[C64::default(); 3]; 16];
                let values = matrix.row(n, column).unwrap_or(&zero);
                for (h, v) in born.helicities.iter().zip(values) {
                    // The native assembly applies −exp(L ε)/(16π² mt);
                    // the independent commutator applies +T_F exp(L ε)/(16π²).
                    let octet = h.light_quark_current * (-0.5 * born.top_mass * coefficient);
                    for (got, want) in v.iter().zip([octet, -octet, C64::default()]) {
                        let delta = (*got - want).norm_squared().sqrt();
                        let norm = want.norm_squared().sqrt();
                        if !delta.is_finite() || delta > 2e-8 * floor.max(norm).max(1e-4) {
                            return Err(format!("native six-graph coefficient master {j}, ε^{n}, {:?}: {got:?} vs {want:?}, difference {delta:e}",h.helicities).into());
                        }
                        maximum = maximum.max(delta);
                        if norm > 1e-9 * floor {
                            max_relative = max_relative.max(delta / norm);
                        }
                        entries += 1;
                    }
                }
            }
        }
        Ok(json!({"graphs":self.names,"first_weight_power":first,
            "complex_colour_helicity_weights":entries,"graph_reduction_seconds":elapsed,
            "max_absolute":maximum,"max_relative_above_1e-9_current":max_relative,
            "native_numerator_holdout_error":matrix.largest_numerator_check}))
    }
}
