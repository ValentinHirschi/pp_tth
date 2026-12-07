//! Complete signed qqbar and gg amplitudes from one transported 82-master vector.
//! Usage: full_published_transport ANCILLARY_DIRECTORY MADLOOP_CSV [--ray s|mixed|RAY.json] [--warm-repeats N] [--diagnostics all|normal|precision|fits]
#[allow(dead_code)]
#[path = "support/full_comparison.rs"]
mod comparison;

#[path = "full_published_transport/control.rs"]
mod control;
#[path = "full_published_transport/diagnostics.rs"]
mod diagnostics;
#[allow(dead_code)]
#[path = "support/ordered_scalar_bank.rs"]
mod ordered_scalar_bank;
#[path = "full_published_transport/ray.rs"]
mod ray;
use comparison::compare_detail;
use pp_tth::families::Channel;
use pp_tth::master_bank::{PhysicalConnection, PublishedBoundary};
use pp_tth::virtual_amplitude::VirtualProcess;
use serde_json::json;
use std::{
    path::{Path, PathBuf},
    time::Instant,
};
use symbolica::prelude::{Complex, Rational, RealLike};
use symbolica_amflow::{FlowOptions, RunContext};

fn main() -> Result<(), String> {
    let start_all = Instant::now();
    let mut args = std::env::args().skip(1);
    let ancillary = PathBuf::from(args.next().ok_or("missing ancillary directory")?);
    let reference_file = PathBuf::from(args.next().ok_or("missing MadLoop reference CSV")?);
    let mut selection = "s".to_owned();
    let mut requested_repeats = None;
    let mut diagnostic_mode = "all".to_owned();
    while let Some(option) = args.next() {
        match option.as_str() {
            "--diagnostics" => {
                diagnostic_mode = args.next().ok_or("missing diagnostic mode")?;
                if !matches!(
                    diagnostic_mode.as_str(),
                    "all" | "normal" | "precision" | "fits"
                ) {
                    return Err("expected all, normal, precision, or fits".into());
                }
            }
            "--ray" => {
                selection = args
                    .next()
                    .ok_or("missing ray name or JSON configuration")?
            }
            "--warm-repeats" => {
                requested_repeats = Some(
                    args.next()
                        .ok_or("missing warm repetitions")?
                        .parse::<usize>()
                        .map_err(|e| e.to_string())?,
                );
            }
            _ => return Err(format!("unknown option {option}")),
        }
    }
    let warm_repeats = requested_repeats.unwrap_or(usize::from(selection != "s"));
    let madloop = std::fs::read_to_string(&reference_file).map_err(|e| e.to_string())?;
    let (ray, controls_dir) = ray::Ray::load(
        &selection,
        reference_file.parent().unwrap_or(Path::new(".")),
    )?;
    let (anchor, anchor_event) = comparison::published_event()?;
    let mt = anchor_event.top_mass();
    let mh = mt * anchor.higgs_mass_squared.to_f64().sqrt();
    let mu_squared = 175.0f64.powi(2);
    let t = Instant::now();
    let qq = VirtualProcess::new(Channel::Qqbar)?;
    let gg = VirtualProcess::new(Channel::Gg)?;
    let programs_seconds = t.elapsed().as_secs_f64();
    let direction = ray.exact_direction()?;
    let events = ray.destinations(&anchor, mt, mh, &direction)?;
    let oracle = ray.scalar_controls(&controls_dir)?;
    let certificate = ray.certified_path(&controls_dir, &events, &direction)?;
    let weight_start = Instant::now();
    let mut needed = -2;
    let mut prepared = Vec::new();
    for event in &events {
        let g = gg.project_at(&event.kinematics, 0)?;
        let q = qq.project_at(&event.kinematics, 0)?;
        needed = needed
            .max(g.highest_master_power_needed())
            .max(q.highest_master_power_needed());
        prepared.push((q, g));
    }
    let all_weight_seconds = weight_start.elapsed().as_secs_f64();
    eprintln!(
        "{} ray: prepared complete channel weights for {} endpoints in {all_weight_seconds:.3} s",
        ray.name,
        events.len()
    );
    let t = Instant::now();
    let connection = PhysicalConnection::new(&gg.catalog, anchor.clone(), vec![direction.clone()])
        .map_err(|e| e.to_string())?;
    let raw_last = needed + connection.epsilon_shear.iter().copied().max().unwrap_or(0);
    let physical_de_seconds = t.elapsed().as_secs_f64();
    eprintln!(
        "{} ray: constructed {}-master physical connection in {physical_de_seconds:.3} s",
        ray.name,
        connection.masters.len()
    );
    let t = Instant::now();
    let measured = PublishedBoundary::load(&ancillary, &connection.masters, raw_last)
        .map_err(|e| e.to_string())?;
    let source_read_fit_seconds = t.elapsed().as_secs_f64();
    let fit = measured.report.clone();
    let ctx = RunContext::default();
    let opts = FlowOptions {
        digits: 7,
        guard_digits: 8,
        workers: 1,
        ..Default::default()
    };
    let t = Instant::now();
    let mut bank = connection
        .prepare_supplied(
            &measured.point,
            &measured.masters,
            measured.ordered.clone(),
            needed,
            &opts,
            &ctx,
        )
        .map_err(|e| e.to_string())?;
    let kernel_seconds = t.elapsed().as_secs_f64();
    let precision = symbolica_amflow::Precision::decimal(50).map_err(|e| e.to_string())?;
    let mut reports = Vec::new();
    let mut worst = 0.0_f64;
    let mut baselines = Vec::new();
    let mut all_master_bounds = true;
    let mut first_complete_seconds = None;
    for (dst, (qw, gw)) in events.iter().zip(&prepared) {
        let (at, event, z, name) = (&dst.at, &dst.kinematics, &dst.parameter, &dst.name);
        let control = oracle
            .as_ref()
            .map(|o| o.series(name, "gg", &bank.connection.masters))
            .transpose()?;
        let quark_subset = if let (Some(o), Some(shared)) = (&oracle, &control)
            && o.contains(name, "qqbar")
        {
            let q = o.series(name, "qqbar", qw.master_order())?;
            control::verify_subset(&bank.connection.masters, shared, qw.master_order(), &q)?
        } else {
            serde_json::Value::Null
        };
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
        let mut scalar_controls = serde_json::Value::Null;
        if let Some(ref entries) = control {
            let (straight, ok_real) =
                control::compare_masters(&bank.connection.masters, entries, &real)?;
            let (curved_check, ok_complex) =
                control::compare_masters(&bank.connection.masters, entries, &curved)?;
            scalar_controls = json!({"real":straight,"complex":curved_check});
            all_master_bounds &= ok_real && ok_complex;
        }
        let mut channels = Vec::new();
        for (ch, weights) in [("qqbar", qw), ("gg", gw)] {
            let values = weights.assemble_shared(
                at,
                &bank.connection.masters,
                &real,
                "RustFlow physical transport from Buccioni et al. ancillary AMFlow source",
                mu_squared,
            )?;
            let reference = compare_detail(&values, ch, name, &madloop)?;
            let complex_values = weights.assemble_shared(
                at,
                &bank.connection.masters,
                &curved,
                "RustFlow complex transport from Buccioni et al. ancillary AMFlow source",
                mu_squared,
            )?;
            let complex_reference = compare_detail(&complex_values, ch, name, &madloop)?;
            worst = worst
                .max(reference.summary.maximum_over_born)
                .max(complex_reference.summary.maximum_over_born);
            channels.push(
                json!({"channel":ch,"real_madloop":reference.summary,"complex_madloop":complex_reference.summary,"real_signed_helicities":reference.helicities,"complex_signed_helicities":complex_reference.helicities,
                "born":values.born,"bare_interference":values.bare_interference,
                "renormalized_interference":values.renormalized_interference,
                "master_abs_errors":values.master_abs_error,"diagnostics":values.diagnostics}),
            );
        }
        first_complete_seconds.get_or_insert_with(|| start_all.elapsed().as_secs_f64());
        let mut warm = Vec::new();
        for _ in 0..warm_repeats {
            let full = Instant::now();
            let fresh_q = qq.project_at(event, 0)?;
            let fresh_g = gg.project_at(event, 0)?;
            let fresh_weight_seconds = full.elapsed().as_secs_f64();
            let mut samples = Vec::new();
            for (label, path) in [("real", &[][..]), ("complex", &via[..])] {
                let route = Instant::now();
                let sol = bank
                    .evaluate(std::slice::from_ref(z), path, &opts, &ctx)
                    .map_err(|e| e.to_string())?;
                let transport_seconds = route.elapsed().as_secs_f64();
                let projection = Instant::now();
                let vq = fresh_q.assemble_shared(
                    at,
                    &bank.connection.masters,
                    &sol,
                    "RustFlow warm transported masters",
                    mu_squared,
                )?;
                let vg = fresh_g.assemble_shared(
                    at,
                    &bank.connection.masters,
                    &sol,
                    "RustFlow warm transported masters",
                    mu_squared,
                )?;
                let projection_seconds = projection.elapsed().as_secs_f64();
                let scale = compare_detail(&vq, "qqbar", name, &madloop)?
                    .summary
                    .maximum_over_born
                    .max(
                        compare_detail(&vg, "gg", name, &madloop)?
                            .summary
                            .maximum_over_born,
                    );
                worst = worst.max(scale);
                samples.push(json!({"path":label,"scalar_transport_seconds":transport_seconds,"both_channel_assembly_seconds":projection_seconds,"complete_online_stage_sum_seconds":fresh_weight_seconds+transport_seconds+projection_seconds,"max_signed_error_over_born":scale}));
            }
            warm.push(json!({"fresh_both_channel_weights_seconds":fresh_weight_seconds,"paths":samples,"measured_wall_both_paths_and_reference_checks_seconds":full.elapsed().as_secs_f64()}));
        }
        eprintln!(
            "{}: checked two channels on two routes with {warm_repeats} warm repetitions",
            name
        );
        reports.push(json!({"point":name,"parameter":z.to_string(),"dimensionless_s_displacement":(&direction[0]*z).to_string(),
            "coordinates":at.coordinates.each_ref().map(|x|x.to_string()),"independent_quark_reference_subset":quark_subset,"scalar_controls":scalar_controls,"warm_repetitions":warm,
            "signed_four_volume":event.invariants().signed_volume,
            "positive_energy_momenta_GeV":event.momenta(),"real_transport_seconds":real_seconds,
            "complex_transport_seconds":complex_seconds,"real_charts":real.diagnostics.steps,
            "complex_charts":curved.diagnostics.steps,"central_kernel":{ "real":diagnostics::kernel(&real),"complex":diagnostics::kernel(&curved)},"real_verified_digits":real.verified_digits,
            "complex_verified_digits":curved.verified_digits,"max_scaled_route_difference":route_difference,
            "channels":channels}));
        baselines.push((real, curved));
    }
    let normal_wall_seconds = start_all.elapsed().as_secs_f64();
    eprintln!(
        "{} ray: completed normal accuracy and timings in {normal_wall_seconds:.3} s, max signed error/Born {worst:e}, all master controls within allowance {all_master_bounds}",
        ray.name
    );
    let diagnostic = diagnostics::Validation {
        events: &events,
        weights: &prepared,
        baseline: &baselines,
        madloop: &madloop,
        oracle: oracle.as_ref(),
        mu_squared,
    }
    .run(
        &mut bank,
        &measured,
        &opts,
        &ctx,
        &mut reports,
        &diagnostic_mode,
    );
    let diagnostic_error = diagnostic.as_ref().err().cloned();
    let diagnostic = diagnostic.unwrap_or_else(|e| json!({"mode":diagnostic_mode,"error":e}));
    println!(
        "{}",
        json!({"ray":ray.name,"direction":ray.direction,"source":fit,"physical_de_seconds":physical_de_seconds,
        "programs_seconds":programs_seconds,"source_read_and_laurent_fit_seconds":source_read_fit_seconds,"kernel_seconds":kernel_seconds,
        "cold_setup_stage_sum_seconds":programs_seconds+physical_de_seconds+source_read_fit_seconds+kernel_seconds,
        "all_initial_point_weights_seconds":all_weight_seconds,"wall_to_first_compared_endpoint_seconds":first_complete_seconds,
        "normal_wall_seconds_including_validation_and_warm_repeats":normal_wall_seconds,"independent_precision_and_fit_checks":diagnostic,
        "total_wall_seconds_including_validation_and_warm_repeats":start_all.elapsed().as_secs_f64(),
        "short_path_certificate":certificate,"has_independent_scalar_controls":oracle.is_some(),"all_checked_scalars_within_combined_allowance":all_master_bounds,
        "scalar_depth":needed,"maximum_signed_discrepancy_over_born":worst,"events":reports})
    );
    if let Some(e) = diagnostic_error {
        return Err(e);
    }
    if !all_master_bounds {
        return Err(
            "transported scalars exceeded their combined uncertainties; see per-column output"
                .into(),
        );
    }
    if worst > 1e-7 {
        return Err(format!(
            "signed finite-amplitude mismatch over Born {worst:e}"
        ));
    }
    Ok(())
}
