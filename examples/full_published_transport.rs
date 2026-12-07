//! Complete signed qqbar and gg amplitudes from one transported 82-master vector.
//! Usage: full_published_transport ANCILLARY_DIRECTORY NEARBY_MADLOOP_CSV
#[allow(dead_code)]
#[path = "support/full_comparison.rs"]
mod comparison;

use comparison::compare;
use pp_tth::families::Channel;
use pp_tth::kinematics::{Orientation, PhaseSpacePoint};
use pp_tth::master_bank::{PhysicalConnection, PublishedBoundary};
use pp_tth::virtual_amplitude::VirtualProcess;
use serde_json::json;
use std::{path::Path, time::Instant};
use symbolica::prelude::{Complex, Rational, RealLike};
use symbolica_amflow::{FlowOptions, RunContext};

fn main() -> Result<(), String> {
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    if args.len() != 2 {
        return Err("expected ancillary directory and nearby MadLoop CSV".into());
    }
    let madloop = std::fs::read_to_string(&args[1]).map_err(|e| e.to_string())?;
    let (anchor, anchor_event) = comparison::published_event()?;
    let mt = anchor_event.top_mass();
    let mh = mt * anchor.higgs_mass_squared.to_f64().sqrt();
    let mu_squared = 175.0f64.powi(2);
    let t = Instant::now();
    let qq = VirtualProcess::new(Channel::Qqbar)?;
    let gg = VirtualProcess::new(Channel::Gg)?;
    let programs_seconds = t.elapsed().as_secs_f64();
    let direction = [1, 0, 0, 0, 0].map(Rational::from);
    let steps = [1, 2, 3].map(|k| Rational::from((k, 1000)));
    let events = steps
        .iter()
        .map(|z| {
            let target = anchor
                .displaced(std::slice::from_ref(&direction), std::slice::from_ref(z))
                .map_err(|e| e.to_string())?;
            let momenta = PhaseSpacePoint::from_invariants(
                target.coordinates.each_ref().map(|x| x.to_f64()),
                mt,
                mh,
                Orientation::Negative,
            )
            .map_err(|e| e.to_string())?;
            Ok((target, momenta))
        })
        .collect::<Result<Vec<_>, String>>()?;
    let mut needed = -2;
    let mut prepared = Vec::new();
    for (_, event) in &events {
        let g = gg.project_at(event, 0)?;
        let q = qq.project_at(event, 0)?;
        needed = needed
            .max(g.highest_master_power_needed())
            .max(q.highest_master_power_needed());
        prepared.push((q, g));
    }
    let t = Instant::now();
    let connection = PhysicalConnection::new(&gg.catalog, anchor.clone(), vec![direction])
        .map_err(|e| e.to_string())?;
    let raw_last = needed + connection.epsilon_shear.iter().copied().max().unwrap_or(0);
    let physical_de_seconds = t.elapsed().as_secs_f64();
    let measured = PublishedBoundary::load(Path::new(&args[0]), &connection.masters, raw_last)
        .map_err(|e| e.to_string())?;
    let fit = measured.report;
    let ctx = RunContext::default();
    let opts = FlowOptions {
        digits: 7,
        guard_digits: 8,
        workers: 1,
        ..Default::default()
    };
    let t = Instant::now();
    let bank = connection
        .prepare_supplied(
            &measured.point,
            &measured.masters,
            measured.ordered,
            needed,
            &opts,
            &ctx,
        )
        .map_err(|e| e.to_string())?;
    let kernel_seconds = t.elapsed().as_secs_f64();
    let precision = symbolica_amflow::Precision::decimal(50).map_err(|e| e.to_string())?;
    let mut reports = Vec::new();
    let mut worst = 0.0_f64;
    for (i, ((at, event), (qw, gw))) in events.iter().zip(&prepared).enumerate() {
        let z = &steps[i];
        let name = format!("authors_s{}", i + 1);
        let t = Instant::now();
        let real = bank
            .evaluate(std::slice::from_ref(z), &[], &opts, &ctx)
            .map_err(|e| format!("{name} real route: {e}"))?;
        let real_seconds = t.elapsed().as_secs_f64();
        // The small detour stays near the regular real segment. Each end
        // value is independently checked against the physical MadLoop point.
        let via = [vec![Complex::new(
            z / &Rational::from(2),
            z / &Rational::from(4),
        )]];
        let t = Instant::now();
        let curved = bank
            .evaluate(std::slice::from_ref(z), &via, &opts, &ctx)
            .map_err(|e| format!("{name} complex route: {e}"))?;
        let complex_seconds = t.elapsed().as_secs_f64();
        let route_difference = real
            .coefficients
            .iter()
            .flatten()
            .zip(curved.coefficients.iter().flatten())
            .map(|(a, b)| {
                precision.norm(&precision.sub(a, b)).to_f64() / precision.norm(a).to_f64().max(1.)
            })
            .fold(0., f64::max);
        let mut channels = Vec::new();
        for (ch, weights) in [("qqbar", qw), ("gg", gw)] {
            let values = weights.assemble_shared(
                at,
                &bank.connection.masters,
                &real,
                "RustFlow physical transport from Buccioni et al. ancillary AMFlow source",
                mu_squared,
            )?;
            let reference = compare(&values, ch, &name, &madloop)?;
            let complex_values = weights.assemble_shared(
                at,
                &bank.connection.masters,
                &curved,
                "RustFlow complex transport from Buccioni et al. ancillary AMFlow source",
                mu_squared,
            )?;
            let complex_reference = compare(&complex_values, ch, &name, &madloop)?;
            worst = worst
                .max(reference.maximum_over_born)
                .max(complex_reference.maximum_over_born);
            channels.push(
                json!({"channel":ch,"real_madloop":reference,"complex_madloop":complex_reference,
                "born":values.born,"bare_interference":values.bare_interference,
                "renormalized_interference":values.renormalized_interference,
                "master_abs_errors":values.master_abs_error,"diagnostics":values.diagnostics}),
            );
        }
        reports.push(json!({"point":name,"dimensionless_s_displacement":z.to_string(),
            "signed_four_volume":event.invariants().signed_volume,
            "positive_energy_momenta_GeV":event.momenta(),"real_transport_seconds":real_seconds,
            "complex_transport_seconds":complex_seconds,"real_charts":real.diagnostics.steps,
            "complex_charts":curved.diagnostics.steps,"real_verified_digits":real.verified_digits,
            "complex_verified_digits":curved.verified_digits,"max_scaled_route_difference":route_difference,
            "channels":channels}));
    }
    println!(
        "{}",
        json!({"source":fit,"physical_de_seconds":physical_de_seconds,
        "programs_seconds":programs_seconds,"kernel_seconds":kernel_seconds,
        "short_path_certificate":serde_json::from_str::<serde_json::Value>(
        include_str!("../benchmarks/oracle/authors_nearby_path.json")).map_err(|e|e.to_string())?,
        "scalar_depth":needed,"maximum_signed_discrepancy_over_born":worst,"events":reports})
    );
    if worst > 1e-7 {
        return Err(format!(
            "signed finite-amplitude mismatch over Born {worst:e}"
        ));
    }
    Ok(())
}
