//! Isolate the one-heavy and mixed light–heavy simple poles in the boosted
//! gluon CDR tables. The heavy one-loop vector has no IR poles in the 5F
//! decoupling scheme. It can therefore be projected separately at orders
//! zero and one, including the finite loop with evanescent external spins.
use pp_tth::{
    amplitude::{C64, GG_COLOUR_GRAM, GgBorn, colour_inner_product},
    contraction::EvanescentColour,
    families::route_diagram,
    kinematics::{Orientation, PhaseSpacePoint},
    ordered_solution::OrderedPhysicalSolution,
    renormalization::PoleOperator,
    two_loop::{
        closed_higgs_three_gluon::{ClosedHiggsParents, MixedDepth, classify_parent},
        double_polarization::MixedFermionProjection,
    },
    two_loop_ir::full_gluon::evanescent::EvanescentProcess,
};
use serde_json::{Value, json};
use std::{error::Error, f64::consts::PI, path::Path};
use symbolica_amflow::LaurentExpansion;

type Check<T> = Result<T, Box<dyn Error>>;
const NORM: f64 = 16. * PI * PI;

fn at_event(
    bank: OrderedPhysicalSolution,
    parents: &ClosedHiggsParents,
    mixed: &MixedFermionProjection,
    evanescent: &EvanescentProcess,
    selected: &[String],
) -> Check<Value> {
    let name = bank.event.as_deref().ok_or("missing scalar event label")?;
    if !name.starts_with("boost") || bank.channel.as_deref() != Some("gg") || bank.last_power < 1 {
        return Err("a boosted physical gluon solution through epsilon is required".into());
    }
    let point = PhaseSpacePoint::from_invariants(
        bank.point.coordinates.each_ref().map(|x| x.to_f64()),
        1.,
        bank.point.higgs_mass_squared.to_f64().sqrt(),
        Orientation::Positive,
    )?;
    let born = GgBorn::from_point(&point)?;
    let scalars: Vec<_> = (0..bank.masters.len())
        .map(|j| LaurentExpansion {
            coefficients: (bank.first_power..=bank.last_power)
                .zip(bank.coefficients.iter().map(|row| row[j].clone()))
                .collect(),
            comparison_errors: (bank.first_power..=bank.last_power)
                .zip(bank.errors.iter().map(|row| row[j].clone()))
                .collect(),
            verified_digits: Some(bank.verified_digits),
            working_bits: bank.working_bits,
            samples: 0,
            validation_samples: 0,
            refinements: 0,
        })
        .collect();
    let heavy = mixed.gg_complete(
        &born,
        &bank.point,
        &bank.masters,
        &scalars,
        parents,
        1.,
        1,
        MixedDepth::AllFinite,
    )?;
    let projector =
        evanescent.project_subset(&point, selected, EvanescentColour::AntisymmetricOctet)?;
    if projector.highest_master_power() > 0 {
        return Err("closed-H external-spin shift unexpectedly needs positive scalar input".into());
    }
    let spin = projector.bare_from_solution(
        &bank.point,
        &bank.masters,
        &bank,
        "transported physical scalar bank",
        1.,
    )?;
    let cdr = heavy.cdr_spin_sum(spin.signed[3] / NORM)?;
    let h0 = cdr.heavy_one_loop_finite * NORM;
    let h1 = cdr
        .heavy_one_loop_epsilon_one
        .ok_or("missing CDR heavy positive coefficient")?
        * NORM;
    let soft = PoleOperator::new(&point, 1., 0)?;
    let mut weighted = C64::default();
    let mut helicities = Vec::new();
    for (tree, h) in born.helicities.iter().zip(&heavy.helicities) {
        let [a, b, delta] = h.heavy_one_loop_finite.ordered;
        if tree.helicities != h.helicities || delta != C64::default() {
            return Err("heavy and tree colour/helicity order mismatch".into());
        }
        let v = soft.gg([a, b]).single;
        let t = [tree.amplitudes[0], tree.amplitudes[1], C64::default()];
        let overlap = colour_inner_product(&t, &GG_COLOUR_GRAM, &v) * (2. * NORM.powi(2));
        weighted += overlap;
        let h0 = h.heavy_one_loop_finite.interference * NORM;
        let h1 = h
            .heavy_one_loop_epsilon_one
            .ok_or("missing HV heavy eps")?
            .interference
            * NORM;
        helicities.push(
            json!({"helicities":tree.helicities, "heavy_h0":h0,"heavy_h1_hv":h1,
            "gamma0_zero_light_heavy_h0_over_two":overlap,
            "hv_single_one_heavy":overlap-h1*6.,"hv_single_one_light_one_heavy":h0*(2./3.)}),
        );
    }
    Ok(
        json!({"point":name,"born":born.spin_colour_sum,"heavy_h0":h0,"heavy_h1_cdr":h1,
        "closed_H_commutator_external_spin_h1":spin.signed[3],
        "closed_H_commutator_external_spin_scalar_abs_error":spin.scalar_abs_error[3],
        "gamma0_zero_light_heavy_h0_over_two":weighted,
        "cdr_single_one_heavy":weighted-h1*6.,"cdr_single_one_light_one_heavy":h0*(2./3.),
        "cdr_single_two_heavy":C64::default(),"hv_helicities":helicities}),
    )
}

fn main() -> Check<()> {
    let paths = std::env::args().skip(1).collect::<Vec<_>>();
    if paths.is_empty() {
        return Err("supply the ordered Wang gluon scalar JSON files".into());
    }
    let mixed = MixedFermionProjection::prepare()?;
    let parents = ClosedHiggsParents::native()?;
    let evanescent = EvanescentProcess::new()?;
    let mut selected = Vec::new();
    for graph in evanescent.diagrams() {
        let route = route_diagram(graph)?;
        if classify_parent(&route)?.is_some() {
            selected.push(route.name);
        }
    }
    if selected.len() != 20 {
        return Err("incomplete set of closed-H heavy parents".into());
    }
    let events = paths
        .iter()
        .map(|path| {
            at_event(
                OrderedPhysicalSolution::load(Path::new(path))?,
                &parents,
                &mixed,
                &evanescent,
                &selected,
            )
        })
        .collect::<Check<Vec<_>>>()?;
    println!(
        "{}",
        serde_json::to_string_pretty(&json!({
        "observable":"Unaveraged 2⟨Born|M2⟩ simple pole, m_t=mu=1, alpha_s^(5)/(4pi) stripped. Each coefficient is per indicated flavour monomial; n_h=1 for a physical top.",
        "n_light_degrees":"one heavy is in n_l^0, mixed light-heavy in n_l^1 and the two-heavy simple pole vanishes. The pure gluon, single-light and light-squared terms are separate.",
        "events":events}))?
    );
    Ok(())
}
