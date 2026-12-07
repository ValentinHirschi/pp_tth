//! The two-loop light vacuum multiplies these actual HEPKit one-loop
//! Compton diagrams at the same spacelike momentum. Check the complete
//! symmetric native master-weight matrix before that multiplication.
use super::{C64, GgBorn, Result, Value, json};
use pp_tth::{
    contraction::{DiagramProjector, MasterProjection},
    families::{Channel, Mass, ScalarSector, generate_diagrams, route_diagram, tt_h_model},
    master_bank::SectorCatalog,
    two_loop::double_polarization::{
        closed_higgs::triangle_weights, gg_closed_higgs_compton_master_keys,
    },
};
use std::{array, time::Instant};
pub(super) struct ComptonGraphs {
    programs: [Vec<DiagramProjector>; 2],
    names: [Vec<String>; 2],
    catalog: SectorCatalog,
}
impl ComptonGraphs {
    pub(super) fn new() -> Result<Self> {
        let mut programs: [Vec<DiagramProjector>; 2] = array::from_fn(|_| Vec::new());
        let mut names: [Vec<String>; 2] = array::from_fn(|_| Vec::new());
        let mut families = Vec::new();
        let keys = gg_closed_higgs_compton_master_keys();
        let generated = generate_diagrams(Channel::Gg, 1, tt_h_model()?)?;
        for diagram in &generated.diagrams {
            let r = route_diagram(diagram)?;
            let top_loop = r
                .edges
                .iter()
                .filter(|e| e.slot.is_some())
                .all(|e| e.mass == Mass::Top);
            let open_top = r
                .edges
                .iter()
                .filter(|e| e.slot.is_none() && e.mass == Mass::Top)
                .count();
            let key = ScalarSector::from_family(&r.family);
            let Some(a) = [&keys[4], &keys[6]].iter().position(|&k| k == &key) else {
                continue;
            };
            if !top_loop || open_top != 1 {
                continue;
            }
            families.push(r.family);
            programs[a].push(DiagramProjector::new(diagram, Channel::Gg)?);
            names[a].push(r.name);
        }
        if names.each_ref().map(Vec::len) != [4, 4] {
            return Err(format!(
                "expected four oriented Compton parents per beam, found {names:?}"
            )
            .into());
        }
        Ok(Self {
            programs,
            names,
            catalog: SectorCatalog::from_families(families),
        })
    }
    pub(super) fn check(&self, born: &GgBorn) -> Result<Value> {
        let point = born.phase_space_point();
        let t = born.closed_higgs_gluon_virtualities();
        let h = (point.higgs_mass() / born.top_mass).powi(2);
        let currents = born.closed_higgs_compton_ordered_currents()?;
        let keys = gg_closed_higgs_compton_master_keys();
        let start = Instant::now();
        let mut max = 0.0_f64;
        let mut max_relative = 0.0_f64;
        let mut min_power = 0;
        let mut count = 0;
        let mut ordered_max = 0.0_f64;
        let mut ordered_count = 0;
        let mut holdout = 0.0_f64;
        for a in 0..2 {
            let mut matrix = MasterProjection::new(&self.catalog, point, 4)?;
            for graph in &self.programs[a] {
                matrix.add(&graph.at(point)?)?;
            }
            holdout = holdout.max(matrix.largest_numerator_check);
            let weights = triangle_weights(t[a], h)?;
            let columns = [1, 3 + 2 * a, 2, 4 + 2 * a];
            let first = matrix.first_weight_power().unwrap_or(0).min(0);
            min_power = min_power.min(first);
            for (k, key) in matrix.masters.iter().enumerate() {
                let j = columns.iter().position(|&i| &keys[i] == key);
                for n in first..=4 {
                    let zero = [[C64::default(); 3]; 16];
                    let row = matrix.row(n, k).unwrap_or(&zero);
                    for (i, v) in row.iter().enumerate() {
                        let actual = (v[0] + v[1]) * 0.5;
                        let w = j
                            .zip(usize::try_from(n).ok())
                            .map_or(0., |(j, n)| weights[n][j]);
                        // The generic amplitude carries −1/(16π² mt). The
                        // independent triangle has +T_F/(16π²).
                        let ordered = currents[i][a].map(|j| j * (-0.5 * born.top_mass * w));
                        let want = (ordered[0] + ordered[1]) * 0.5;
                        for c in 0..2 {
                            let d = (v[c] - ordered[c]).norm_squared().sqrt();
                            if !d.is_finite() || d > 5e-8 * (1. + ordered[c].norm_squared().sqrt())
                            {
                                return Err(format!("native ordered Compton beam {a} colour {c} master {j:?} ε^{n}: {:?} vs {:?}",v[c],ordered[c]).into());
                            }
                            ordered_max = ordered_max.max(d);
                            ordered_count += 1;
                        }
                        let diff = (actual - want).norm_squared().sqrt();
                        let norm = want.norm_squared().sqrt();
                        if !diff.is_finite()
                            || diff > 5e-8 * (1. + norm)
                            || v[2].norm_squared().sqrt() > 5e-8 * (1. + norm)
                        {
                            return Err(format!("native Compton beam {a}, master {j:?}, ε^{n}, spin {i}: got {actual:?}, want {want:?}, singlet {:?}",v[2]).into());
                        }
                        max = max.max(diff).max(v[2].norm_squared().sqrt());
                        if norm > 1e-6 {
                            max_relative = max_relative.max(diff / norm);
                        }
                        count += 2;
                    }
                }
            }
        }
        Ok(
            json!({"parents":self.names,"first_weight_order":min_power,"complex_coefficient_comparisons":count,
            "maximum_absolute_difference":max,"maximum_relative_above_1e-6":max_relative,
            "both_ordered_colour_comparisons":ordered_count,"both_ordered_maximum_absolute_difference":ordered_max,
            "maximum_numerator_holdout":holdout,"seconds":start.elapsed().as_secs_f64()}),
        )
    }
}
