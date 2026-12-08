//! Fresh-process replay of the ordinary complete blocked scalar runtime.
use pp_tth::{
    blocked_bank::BlockedBank,
    master_bank::{PhysicalConnection, PublishedBoundary, SectorCatalog},
    transport::CausalDomain,
};
use serde_json::{Value, json};
use std::time::Instant;
use symbolica::prelude::{Complex, Rational, RealLike, SingleFloat};
use symbolica_amflow::{FlowOptions, Precision, RunContext};

pub fn run(
    mut report: Value,
    channel: &str,
    catalog: &SectorCatalog,
    connection: PhysicalConnection,
    published: PublishedBoundary,
    oracle: Option<&(String, String)>,
    elementary: Option<&str>,
) -> Result<Value, String> {
    let p = Precision::decimal(90).map_err(|e| e.to_string())?;
    let options = FlowOptions {
        digits: 4,
        guard_digits: 8,
        workers: 1,
        ..Default::default()
    };
    let ctx = RunContext::default();
    let domain = CausalDomain::new(catalog).map_err(|e| e.to_string())?;
    let start = Instant::now();
    let bank = BlockedBank::prepare_supplied(
        connection,
        catalog,
        &published.point,
        &published.masters,
        published.ordered.clone(),
        2,
        &options,
        &ctx,
    )
    .map_err(|e| e.to_string())?;
    let bind = start.elapsed();
    let start = Instant::now();
    let stationary = bank
        .evaluate_at(&published.point, &options, &ctx)
        .map_err(|e| e.to_string())?;
    let stationary_time = start.elapsed();
    if stationary.diagnostics.steps != 0 {
        return Err("stationary complete block bank took transport steps".into());
    }
    for (j, row) in published.ordered.iter().enumerate() {
        for w in -2..=2 {
            let i = (w + 2) as usize;
            if stationary.coefficients[i][j] != row.coefficients[&w]
                || stationary.errors[i][j] != row.comparison_errors[&w]
                || !stationary.transport_errors[i][j].is_zero()
            {
                return Err(format!(
                    "stationary public scalar differs at {j}, epsilon^{w}"
                ));
            }
        }
    }
    let mut events = Vec::new();
    for k in 1..=3 {
        let step = Rational::from((k, 1000));
        let end = [1, 3, -4, 5, -6].map(|v| &step / &Rational::from(v));
        let target = published
            .point
            .displaced(&bank.connection.directions, &end)
            .map_err(|e| e.to_string())?;
        let cert = domain
            .certify_real(&published.point, &target)
            .map_err(|e| e.to_string())?;
        let start = Instant::now();
        let result = bank
            .evaluate(&end, &[], &options, &ctx)
            .map_err(|e| e.to_string())?;
        let elapsed = start.elapsed();
        let event = format!("authors_mix{k}");
        let mut entry = json!({"event":event,"transport_seconds":elapsed.as_secs_f64(),"verified_digits":result.verified_digits,"working_bits":result.working_bits,
            "charts_summed_over_blocks":result.diagnostics.steps,"certified_surfaces":cert.checked_surfaces,"certified_subdivisions":cert.subdivisions});
        if let Some((rows, errors)) = oracle {
            entry["independent_scalar_check"] = super::published::compare(
                rows,
                errors,
                &event,
                channel,
                &bank.connection.masters,
                &result,
                p,
            )?;
        }
        if let Some(table) = elementary {
            entry["independent_elementary_positive_check"] = super::published::compare_elementary(
                table,
                &event,
                channel,
                &bank.connection.masters,
                &result,
                p,
            )?;
        }
        if k == 1 {
            let contour = domain
                .route(&published.point, &target, 1e-5)
                .map_err(|e| e.to_string())?;
            let exact = |v: f64| {
                rug::Rational::from_f64(v)
                    .map(Rational::from)
                    .ok_or("nonfinite certified waypoint")
            };
            let mut waypoints = Vec::new();
            for waypoint in &contour.waypoints {
                let mut w = Vec::new();
                for (i, &[re, im]) in waypoint.iter().enumerate() {
                    w.push(Complex::new(
                        exact(re)? - &published.point.coordinates[i],
                        exact(im)?,
                    ));
                }
                waypoints.push(w);
            }
            let t = Instant::now();
            let alternate = bank
                .evaluate(&end, &waypoints, &options, &ctx)
                .map_err(|e| e.to_string())?;
            let alternate_time = t.elapsed();
            let mut worst = 0.0_f64;
            for i in 0..5 {
                for j in 0..bank.connection.masters.len() {
                    let diff =
                        p.norm(&p.sub(&result.coefficients[i][j], &alternate.coefficients[i][j]));
                    let numerical =
                        result.transport_errors[i][j].clone() + &alternate.transport_errors[i][j];
                    if diff > numerical {
                        return Err(format!(
                            "public crossed real and causal routes disagree at column {j}, epsilon^{}",
                            i as i32 - 2
                        ));
                    }
                    if !numerical.is_zero() {
                        worst = worst.max(diff.to_f64() / numerical.to_f64());
                    }
                }
            }
            entry["independent_causal_waypoint_replay"] = json!({"complex_coefficients":5*bank.connection.masters.len(),"transport_seconds":alternate_time.as_secs_f64(),"waypoints":waypoints.len(),"checked_surfaces":contour.checked_surfaces,"subdivisions":contour.subdivisions,"charts_summed_over_blocks":alternate.diagnostics.steps,"maximum_difference_over_transport_only_allowance":worst});
        }
        events.push(entry);
    }
    report["public_blocked_bank"] = json!({"masters":bank.connection.masters.len(),"compiled_kernels":bank.compiled_kernels(),"closed_subsystems":bank.closed_subsystems(),"all_kernels_restored":bank.preparation().kernel_cache_hit,
        "kernel_key":bank.preparation().kernel_cache_key,"total_bind_seconds":bind.as_secs_f64(),"native_kernel_seconds":bank.preparation().physical_connection.as_secs_f64(),"stationary_seconds":stationary_time.as_secs_f64(),"stationary_complex_values_and_errors_equal":5*bank.connection.masters.len(),"source":bank.source_provenance(),"raw_laurent_range":[-2,2]});
    report["transport"] = json!(events);
    Ok(report)
}
