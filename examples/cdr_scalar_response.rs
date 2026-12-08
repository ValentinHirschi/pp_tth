//! Signed linear response of the inclusive positive-order gg hard interference
//! to the individual positive Laurent coefficients of the shared scalar bank.
use pp_tth::{
    amplitude::C64,
    families::Channel,
    kinematics::{Orientation, PhaseSpacePoint},
    ordered_solution::OrderedPhysicalSolution,
    two_loop_ir::full_gluon::evanescent::EvanescentWeights,
    virtual_amplitude::{VirtualProcess, VirtualProjection},
};
use serde_json::json;
use std::{error::Error, time::Instant};
use symbolica::prelude::Float;

type Check<T> = Result<T, Box<dyn Error>>;
const SOURCE: &str =
    "signed single-column response about an explicitly supplied physical scalar vector";

fn signed(
    hv: &VirtualProjection<'_>,
    ev: &EvanescentWeights<'_>,
    bank: &OrderedPhysicalSolution,
) -> Check<[C64; 2]> {
    let result = hv.assemble_shared(&bank.point, &bank.masters, bank, SOURCE, 1.)?;
    let hard = ev.hard_from_solution(&bank.point, &bank.masters, bank, SOURCE, &result)?;
    Ok([hard.hv_hard_epsilon_one, hard.cdr_hard_epsilon_one])
}

fn main() -> Check<()> {
    let started = Instant::now();
    let path = std::env::args()
        .nth(1)
        .ok_or("supply an ordered physical gg solution through epsilon²")?;
    let mut bank = OrderedPhysicalSolution::load(path)?;
    let name = bank
        .event
        .clone()
        .ok_or("the scalar source must identify its event")?;
    if bank.channel.as_deref() != Some("gg") || bank.last_power < 2 || bank.masters.len() != 82 {
        return Err("the complete 82-master gg vector through epsilon² is required".into());
    }
    let orientation = if name.starts_with("chen") {
        Orientation::Negative
    } else {
        Orientation::Positive
    };
    let point = PhaseSpacePoint::from_invariants(
        bank.point.coordinates.each_ref().map(|x| x.to_f64()),
        1.,
        bank.point.higgs_mass_squared.to_f64().sqrt(),
        orientation,
    )?;
    let process = VirtualProcess::new(Channel::Gg)?;
    let hv = process.project_at(&point, 1)?;
    let ev = process.project_cdr_at(&point, None)?;
    if hv.master_order() != bank.masters || ev.master_order() != bank.masters {
        return Err("the perturbation audit requires the same labelled scalar order".into());
    }
    let physical = signed(&hv, &ev, &bank)?;
    let high = hv.required_master_orders();
    let high_ev = ev.required_master_orders();
    let mut rows = Vec::new();
    let mut holo = 0_f64;
    let start_response = Instant::now();
    for j in 0..bank.masters.len() {
        let depth = high[j].max(high_ev[j]).unwrap_or(0);
        for power in 1..=depth {
            let k = (power - bank.first_power) as usize;
            let saved = bank.coefficients[k][j].clone();
            bank.coefficients[k][j].re += Float::with_val(bank.working_bits, 1);
            let z = signed(&hv, &ev, &bank)?;
            bank.coefficients[k][j] = saved.clone();
            let w = [z[0] - physical[0], z[1] - physical[1]];
            if matches!(j, 0 | 17 | 79) {
                bank.coefficients[k][j].im += Float::with_val(bank.working_bits, 1);
                let imaginary = signed(&hv, &ev, &bank)?;
                bank.coefficients[k][j] = saved;
                for a in 0..2 {
                    let delta = imaginary[a] - physical[a] - C64::new(-w[a].im, w[a].re);
                    holo = holo.max(delta.re.hypot(delta.im) / w[a].re.hypot(w[a].im).max(1.));
                }
            }
            rows.push(json!({"master":j,"propagators":bank.masters[j].masses.len(),"positive_scalar_power":power,
                "HV": w[0], "CDR":w[1], "extra_spin":w[1]-w[0]}));
        }
    }
    if holo > 2e-7 {
        return Err(
            format!("the independent imaginary unit perturbations disagree by {holo}").into(),
        );
    }
    println!(
        "{}",
        serde_json::to_string_pretty(
            &json!({"event":name,"basis":"native ordered 82 scalar sectors",
        "observable":"2<B|H1>[+1], a stripped, mt=mu=1, unaveraged, n_l=5 and one decoupled massive top",
        "flavour_scope":"Sum of the light-independent and single-light one-loop hard; no quadratic light one-loop hard exists.",
        "physical":{"HV":physical[0],"CDR":physical[1]},"response_seconds":start_response.elapsed().as_secs_f64(),
        "total_seconds":started.elapsed().as_secs_f64(),"complex_linearity_maximum_relative_error":holo,"responses":rows})
        )?
    );
    Ok(())
}
