//! Recover the N²,N⁰,N⁻² powers of the fermion-loop-free one-loop bare
//! interference after removing N²−1. In the ordered generator basis the
//! pure gauge loop coefficients have powers N and 1/N; the singlet has N⁰.

use crate::{
    amplitude::{C64, GgBorn, evanescent_spin_states},
    contraction::{DiagramProjector, EvanescentColour, EvanescentProjector, MasterProjection},
    families::{Channel, Inventory, generate_diagrams, route_diagram, tt_h_model},
    kinematics::PhaseSpacePoint,
    master_bank::SectorCatalog,
    ordered_solution::OrderedPhysicalSolution,
    virtual_amplitude::check_scalar_point,
};
use serde::Serialize;
use std::{array, time::Instant};

const ZERO: C64 = C64 { re: 0., im: 0. };
type Matrix = [[f64; 3]; 2];

/// Per-flavour HV and CDR ε¹ hard interferences for an independent SU(3)
/// closure of the pure-gauge result against the full five-light calculation.
pub fn light_positive_control(
    point: &PhaseSpacePoint,
    mu_squared: f64,
) -> Result<[C64; 2], String> {
    if !(mu_squared.is_finite() && mu_squared > 0.) {
        return Err("the one-light control needs positive finite μ²".into());
    }
    let tree = GgBorn::from_point(point)?;
    let [w0, w1] = crate::two_loop_ir::light_hard(Channel::Gg, tree.s_hat, mu_squared);
    let [c0, c1, _] = tree.cdr_commutator_interference()?;
    Ok([w1 * c0, w1 * c0 + w0 * c1])
}

fn matrices(class: usize) -> [Matrix; 3] {
    // L_ordered(N)=(p N + q/N)L_ordered(3). Yang-Mills vertices annihilate
    // the singlet term of a gluon Fierz contraction. An abelian exchanged
    // gluon can survive only with both endpoints on the open heavy line.
    let (p, q) = [(1. / 3., 0.), (3. / 8., -3. / 8.), (0., 3.)][class];
    array::from_fn(|k| {
        array::from_fn(|i| {
            array::from_fn(|j| {
                let delta = f64::from(i == j);
                match (k, j) {
                    (0, 0 | 1) => p * delta / 4.,
                    (1, 0 | 1) => (q * delta - p) / 4.,
                    (1, 2) => 0.5,
                    (2, 0 | 1) => -q / 4.,
                    _ => 0.,
                }
            })
        })
    })
}

#[derive(Serialize)]
pub struct PureGluonBareColour {
    pub colour_powers: [i32; 3],
    pub epsilon_powers: [i32; 4],
    pub graph_classes: [Vec<String>; 3],
    pub hv: [[C64; 4]; 3],
    pub cdr_minus_hv: [[C64; 4]; 3],
    pub scalar_error_hv: [[f64; 4]; 3],
    pub scalar_error_cdr_minus_hv: [[f64; 4]; 3],
    pub projection_roundoff_hv: [[f64; 4]; 3],
    pub projection_roundoff_cdr_minus_hv: [[f64; 4]; 3],
    pub numerator_sensitivity_hv: [[f64; 4]; 3],
    pub numerator_sensitivity_cdr_minus_hv: [[f64; 4]; 3],
    /// Doubled ordered Born and internal-mass-insertion interference, ε⁰,¹,².
    pub born_density: [[[C64; 2]; 2]; 3],
    pub mass_density: [[[C64; 2]; 2]; 3],
    pub seconds: f64,
}

impl PureGluonBareColour {
    pub fn from_solution(
        point: &PhaseSpacePoint,
        bank: &OrderedPhysicalSolution,
    ) -> Result<Self, String> {
        let start = Instant::now();
        if bank.channel.as_deref() != Some("gg") || point.top_mass() != 1. {
            return Err(
                "the pure colour projection requires a labelled gluon solution and top-mass units"
                    .into(),
            );
        }
        check_scalar_point(point, &bank.point)?;
        let diagrams = generate_diagrams(Channel::Gg, 1, tt_h_model()?)?.diagrams;
        let routes = diagrams
            .iter()
            .map(route_diagram)
            .collect::<Result<Vec<_>, _>>()?;
        let catalog = SectorCatalog::new(&Inventory::from_graphs(&routes));
        let tree = GgBorn::from_point(point)?;
        let allocate = || MasterProjection::new(&catalog, point, 3);
        let mut physical_by_graph_class = [allocate()?, allocate()?, allocate()?];
        let mut external_by_colour_power = [allocate()?, allocate()?, allocate()?];
        let mut external_projectors = Vec::new();
        for class in 0..3 {
            let mut projections = Vec::new();
            for w in matrices(class) {
                projections.push(if w.iter().flatten().any(|v| *v != 0.) {
                    Some(EvanescentProjector::new(
                        point,
                        EvanescentColour::OrderedWeights(w),
                    )?)
                } else {
                    None
                });
            }
            external_projectors.push(projections);
        }
        let mut names: [Vec<String>; 3] = Default::default();
        for (g, route) in diagrams.iter().zip(&routes) {
            let cycle = route.edges.iter().filter(|e| e.slot.is_some());
            if cycle.clone().all(|e| (1..=6).contains(&e.pdg.abs())) {
                continue;
            }
            let class = match super::abelian::open_exchange(route)? {
                None => 0,
                Some((0, _)) => 1,
                Some(_) => 2,
            };
            names[class].push(g.name().to_owned());
            physical_by_graph_class[class]
                .add(&DiagramProjector::new(g, Channel::Gg)?.at(point)?)?;
            for (w, projection) in external_by_colour_power
                .iter_mut()
                .zip(&external_projectors[class])
            {
                if let Some(p) = projection {
                    w.add(&p.graph(g)?)?;
                }
            }
        }
        let counts = names.each_ref().map(Vec::len);
        if counts != [52, 22, 34] {
            return Err(format!(
                "the adjoint and two open-exchange graph classes should contain [52, 22, 34] labels, got {counts:?}"
            ));
        }
        let project = |w: &MasterProjection<'_>| {
            let first = -2 + w.first_weight_power().unwrap_or(0).min(0);
            let mut scale = vec![-1.];
            for i in 1..=(1 - first) as usize {
                scale.push(scale[i - 1] * 0.577_215_664_901_532_9 / i as f64);
            }
            w.project_scaled(&bank.masters, bank, -2, first, 1, &scale)
        };
        let mut physical = [[ZERO; 4]; 3];
        let mut external = [[ZERO; 4]; 3];
        let mut phys_error = [[0.; 4]; 3];
        let mut extra_error = [[0.; 4]; 3];
        let mut phys_roundoff = [[0.; 4]; 3];
        let mut extra_roundoff = [[0.; 4]; 3];
        let mut phys_sensitivity = [[0.; 4]; 3];
        let mut extra_sensitivity = [[0.; 4]; 3];
        for (class, weights) in physical_by_graph_class.iter().enumerate() {
            let raw = project(weights)?;
            for (c, w) in matrices(class).into_iter().enumerate() {
                for power in 0..4 {
                    let r = (-2 + power as i32 - raw.first) as usize;
                    for (h, b) in tree.helicities.iter().enumerate() {
                        for j in 0..3 {
                            let factor = (b.amplitudes[0].conj() * w[0][j]
                                + b.amplitudes[1].conj() * w[1][j])
                                * 2.;
                            physical[c][power] += factor * raw.coefficients[r][h][j];
                            let magnitude = factor.re.hypot(factor.im);
                            phys_error[c][power] += magnitude * raw.scalar_abs_error[r][h][j];
                            phys_roundoff[c][power] +=
                                magnitude * raw.projection_roundoff_estimate[r][h][j];
                            phys_sensitivity[c][power] +=
                                magnitude * raw.numerator_roundoff_sensitivity[r][h][j];
                        }
                    }
                }
            }
        }
        for (c, weights) in external_by_colour_power.iter().enumerate() {
            let raw = project(weights)?;
            for power in 0..4 {
                let i = (-2 + power as i32 - raw.first) as usize;
                external[c][power] = raw.coefficients[i][0][0];
                extra_error[c][power] = raw.scalar_abs_error[i][0][0];
                extra_roundoff[c][power] = raw.projection_roundoff_estimate[i][0][0];
                extra_sensitivity[c][power] = raw.numerator_roundoff_sensitivity[i][0][0];
            }
        }
        let mut born_density = [[[ZERO; 2]; 2]; 3];
        let mut mass_density = born_density;
        let mut add = |r: usize, w: f64, b: [C64; 2], m: [C64; 2]| {
            for i in 0..2 {
                for j in 0..2 {
                    born_density[r][i][j] += b[i].conj() * b[j] * (2. * w);
                    mass_density[r][i][j] += b[i].conj() * m[j] * (2. * w);
                }
            }
        };
        for h in &tree.helicities {
            add(0, 1., h.amplitudes, h.internal_mass_insertion);
        }
        for state in evanescent_spin_states(point)? {
            for (k, v) in state.weights.into_iter().enumerate() {
                add(1 + k, v, state.amplitudes, state.internal_mass_insertion);
            }
        }
        Ok(Self {
            colour_powers: [2, 0, -2],
            epsilon_powers: [-2, -1, 0, 1],
            graph_classes: names,
            hv: physical,
            cdr_minus_hv: external,
            scalar_error_hv: phys_error,
            scalar_error_cdr_minus_hv: extra_error,
            projection_roundoff_hv: phys_roundoff,
            projection_roundoff_cdr_minus_hv: extra_roundoff,
            numerator_sensitivity_hv: phys_sensitivity,
            numerator_sensitivity_cdr_minus_hv: extra_sensitivity,
            born_density,
            mass_density,
            seconds: start.elapsed().as_secs_f64(),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reduced_weights_restore_the_ordered_su_n_metric_and_exchange_factors() {
        for class in 0..3 {
            let w = matrices(class);
            for n in [2_f64, 3., 4., 5., 8.] {
                let relative = match class {
                    0 => n / 3.,
                    1 => ((n * n - 1.) / (2. * n)) / (4. / 3.),
                    _ => 3. / n,
                };
                for i in 0..2 {
                    for j in 0..3 {
                        let expected = if j == 2 {
                            0.5
                        } else if i == j {
                            relative * (n * n - 1.) / (4. * n)
                        } else {
                            -relative / (4. * n)
                        };
                        let observed = n * n * w[0][i][j] + w[1][i][j] + w[2][i][j] / (n * n);
                        assert!((observed - expected).abs() < 2e-15);
                    }
                }
            }
        }
    }
}
