//! Replay one pentagon sample of the independent 500 GeV regulator grid.
use pp_tth::families::Channel;
use pp_tth::master_bank::{BankPoint, PhysicalConnection};
use pp_tth::virtual_amplitude::VirtualProcess;
use serde_json::json;
use std::{array, path::PathBuf, time::Instant};
use symbolica::prelude::Rational;
use symbolica_amflow::epsilon::EpsilonFitProfile;
use symbolica_amflow::recursive::RecursiveBoundary;
use symbolica_amflow::{
    FlowOptions, Integral, KinematicPoint, PreparedFlow, Progress, RunContext, RustRedBackend,
};

#[allow(dead_code)]
#[path = "support/full_comparison.rs"]
mod full_comparison;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    let (cache, limit, node) = match args.as_slice() {
        [cache, limit] => (cache, limit, 1usize),
        [cache, limit, n] => (cache, limit, n.parse::<usize>()?),
        _ => return Err("expected gg_amf_refinement CACHE MAX_TAYLOR_PROPOSALS [NODE]".into()),
    };
    let index = node.checked_sub(1).ok_or("NODE is numbered from 1")?;
    let base = FlowOptions {
        digits: 12,
        max_steps: limit.parse()?,
        workers: 1,
        cache_directory: Some(PathBuf::from(cache).join("amf-systems")),
        ..Default::default()
    };
    base.validate()?;
    let ctx = RunContext {
        progress: Some(std::sync::Arc::new(|event| match event {
            Progress::Stage { name } => eprintln!("{name}"),
            Progress::Step { index } if index > 0 && index % 200 == 0 => {
                eprintln!("Continuation reached accepted step {index}");
            }
            _ => {}
        })),
        ..Default::default()
    };
    let start = Instant::now();
    let process = VirtualProcess::new(Channel::Gg)?;
    let events = full_comparison::physical_events()?;
    let anchor = BankPoint::from_point(&events[0].1)?;
    let nearby = BankPoint::from_point(&events[1].1)?;
    let direction = array::from_fn(|i| &nearby.coordinates[i] - &anchor.coordinates[i]);
    let last = events[..2].iter().try_fold(0, |last: i32, (_, event)| {
        process.project_at(event, 0).map(|p| last.max(p.highest_master_power_needed()))
    })?;
    let connection = PhysicalConnection::new(&process.catalog, anchor, vec![direction])?;
    let last = connection.source_last_power(last)?;
    let group = connection.source_plan.groups.first().ok_or("empty source plan")?;
    if group.parent.masses.len() != 5 || group.targets.len() != 1 {
        return Err("the first source group no longer matches the archived pentagon".into());
    }
    let point = &connection.anchor;
    let [s, t13, t14, t23, t24] = point.coordinates.clone();
    let invariants = [Rational::from(1), point.higgs_mass_squared.clone(), s, t13, t14, t23, t24];
    let family = group.integral_family(0, &invariants)?;
    let target = Integral(group.targets[0].1.clone());
    let backend = RustRedBackend::default();
    let prepared = PreparedFlow::new(
        &family, std::slice::from_ref(&target), &KinematicPoint::default(), &backend, &base, &ctx,
    )?;
    let boundary = RecursiveBoundary::new(&backend, &base, &ctx);
    // Same successful-base-grid branch as RustFlow's fit_samples_refined_leading.
    let initial = EpsilonFitProfile::new(base.digits, base.guard_digits, -2, last, 0)?;
    let independent = EpsilonFitProfile::new(base.digits, base.guard_digits, -2, last, 1)?;
    let working_digits = independent.working_digits.max(initial.working_digits + 32);
    let mut refined = base.clone();
    refined.guard_digits = working_digits - base.digits;
    refined.series_order += 16;
    let epsilon = independent.samples.get(index).ok_or("NODE exceeds the independent grid")?;
    eprintln!(
        "Refined sample {node}/{} at epsilon={epsilon}, {working_digits} working digits, order {}, proposal cap {}",
        independent.samples.len(), refined.series_order, refined.max_steps
    );
    let setup_seconds = start.elapsed().as_secs_f64();
    let sample_start = Instant::now();
    let values = prepared.evaluate(epsilon, &refined, &boundary, &ctx)?;
    let [value] = values.as_slice() else {
        return Err("expected one sampled integral".into());
    };
    println!("{}", serde_json::to_string_pretty(&json!({
        "event": events[0].0, "channel": "gg", "prescription": "+i0",
        "scalar_group": 1, "target": target.0, "parent": group.parent,
        "invariants_mt2_mh2_s_t13_t14_t23_t24": invariants.map(|v| v.to_string()),
        "scalar_laurent_last": last, "node": node, "grid_size": independent.samples.len(),
        "epsilon": epsilon.to_string(), "fit_digits": base.digits, "working_digits": working_digits,
        "series_order": refined.series_order, "max_proposals": refined.max_steps,
        "value": [value.re.to_string(), value.im.to_string()],
        "setup_seconds": setup_seconds, "single_sample_seconds": sample_start.elapsed().as_secs_f64()
    }))?);
    Ok(())
}
