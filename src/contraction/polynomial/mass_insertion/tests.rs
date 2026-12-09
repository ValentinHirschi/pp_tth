use super::*;
use crate::{
    calculator::published_anchor,
    contraction::spin_states,
    families::{generate_diagrams, tt_h_model},
};

fn max_difference(a: &ColourHelicities, b: &ColourHelicities) -> f64 {
    a.iter()
        .flatten()
        .zip(b.iter().flatten())
        .map(|(a, b)| (a.re - b.re).hypot(a.im - b.im))
        .fold(0., f64::max)
}

#[test]
fn fixed_states_and_denominators_use_the_chosen_internal_numerator_mass() {
    let diagrams = generate_diagrams(Channel::Qqbar, 1, tt_h_model().unwrap()).unwrap();
    // D29 contains a tree top propagator as well as two loop top propagators.
    let diagram = diagrams
        .diagrams
        .iter()
        .find(|g| g.name() == "D29")
        .unwrap();
    let graph = GraphContraction::new(diagram, Channel::Qqbar, 5).unwrap();
    let p = published_anchor().unwrap();
    let m = p.top_mass();
    let mut states = spin_states(Channel::Qqbar, &p).unwrap();
    let k = [0.37, -0.12, 0.73, -0.51, 0.38].map(|v| v * m);
    let (edges, factor) = graph.edges(&p, &k).unwrap();
    let physical = graph.evaluate(&p, &k).unwrap();
    let cached = graph.prepare(&p).unwrap().evaluate(&k).unwrap();
    let scale = max_difference(&physical, &ZERO);
    assert!(scale > 0. && max_difference(&physical, &cached) < 1e-12 * scale);

    // A caller-supplied phase must reach both the cached and dynamic nodes.
    for component in states[0].iter_mut().flatten() {
        *component = C64::new(-component.im, component.re);
    }
    let fixed_states = graph.evaluate_with_states(&p, &k, &states).unwrap();
    let cached_states = graph
        .prepare_with_states(&p, states)
        .unwrap()
        .evaluate(&k)
        .unwrap();
    assert!(max_difference(&fixed_states, &physical) > scale);
    assert!(max_difference(&fixed_states, &cached_states) < 1e-12 * scale);

    for mass in [0., m, 2. * m] {
        let reference = graph
            .contract_edges(&p, &states, &edges, factor, mass)
            .unwrap();
        let actual = graph
            .prepare_with_numerator_mass(&p, states, mass)
            .unwrap()
            .evaluate(&k)
            .unwrap();
        assert!(max_difference(&actual, &reference) < 1e-12 * scale);
        if mass == m {
            assert_eq!(actual, cached_states);
        } else {
            assert!(max_difference(&actual, &fixed_states) > 1e-3 * scale);
        }
    }
    assert!(
        graph
            .prepare_with_numerator_mass(&p, states, f64::NAN)
            .is_err()
    );
}

#[test]
fn signed_mass_targets_reconstruct_the_integrand_derivative_at_fixed_external_states() {
    let diagrams = generate_diagrams(Channel::Qqbar, 1, tt_h_model().unwrap()).unwrap();
    let diagram = diagrams
        .diagrams
        .iter()
        .find(|g| g.name() == "D29")
        .unwrap();
    let projector = DiagramProjector::new(diagram, Channel::Qqbar).unwrap();
    let p = published_anchor().unwrap();
    let unit = top_units(&p).unwrap();
    let k = [0.37, -0.12, 0.73, -0.51, 0.38];
    let insertion = projector.internal_mass_insertion(&p, true).unwrap();
    let report = &insertion.report;
    assert_eq!(report.loop_top_powers, [1, 1]);
    assert_eq!(report.tree_top_propagators, 1);
    assert_eq!(report.numerator_mass_degree_bound, 3);
    assert!(report.numerator_degree_residual < 1e-12);
    let check = report.integrand_check.as_ref().unwrap();
    assert_eq!(check.dimensions, [5, 7]);
    assert_eq!(check.samples, 6);
    assert!(check.largest_scaled_error < 1e-8);
    assert!(check.largest_scaled_error_central < 1e-10);

    let central = insertion.central.integrand_at(&p, &k, 5).unwrap();
    assert_eq!(
        central,
        projector
            .at(&p)
            .unwrap()
            .integrand_at(&unit, &k, 5)
            .unwrap()
    );
    use crate::{
        contraction::MasterProjection,
        families::{Inventory, route_diagram},
        master_bank::SectorCatalog,
    };
    let catalog = SectorCatalog::new(&Inventory::from_graphs(&[route_diagram(diagram).unwrap()]));
    let mut projection = MasterProjection::new(&catalog, &p, 0).unwrap();
    for target in [
        &insertion.numerator,
        &insertion.tree,
        &insertion.dotted,
        &insertion.total,
    ] {
        assert_eq!(target.check.held_out_points, 0);
    }
    projection.add(&insertion.total).unwrap();
    let derivative = projection.numerator_accuracy(1e-8).unwrap();
    assert_eq!(
        (derivative.checked_graphs, derivative.unchecked_graphs),
        (0, 1)
    );
    assert_eq!(derivative.measured_target_residual(), None);
    assert_eq!(derivative.measured_cartesian_residual(), None);
    assert!(serde_json::to_value(&derivative).unwrap()["worst_target_residual"].is_null());
    assert!(!derivative.meets_requested_tolerance);
    projection.add(&insertion.central).unwrap();
    let mixed = projection.numerator_accuracy(1e-8).unwrap();
    assert_eq!((mixed.checked_graphs, mixed.unchecked_graphs), (1, 1));
    assert!(mixed.measured_target_residual().is_some());
    assert!(!mixed.meets_requested_tolerance);
    let total = insertion.total.integrand_at(&p, &k, 5).unwrap();
    let mut sum = ZERO;
    for part in [insertion.numerator, insertion.tree, insertion.dotted] {
        let value = part.integrand_at(&p, &k, 5).unwrap();
        assert!(max_difference(&value, &ZERO) > 0.);
        add_scaled(&mut sum, &value, 1.);
    }
    assert!(max_difference(&sum, &total) < 1e-12 * max_difference(&total, &ZERO));
    assert!(insertion.total.integrand_at(&p, &k, 6).is_err());
    assert!(insertion.total.integrand_at(&p, &[f64::NAN; 5], 5).is_err());
    let mirrored = p.momenta().map(|[e, x, y, z]| [e, x, -y, z]);
    let other = PhaseSpacePoint::new(mirrored, p.top_mass(), p.higgs_mass()).unwrap();
    assert!(insertion.total.integrand_at(&other, &k, 5).is_err());
}
