//! Run a complete native channel at the archived and a nearby physical point.
//! Usage: full_virtual qqbar|gg CACHE [last_epsilon_power] [source_digits] [source_max_steps]

use pp_tth::families::Channel;
use pp_tth::master_bank::{BankPoint, PhysicalConnection, PublishedBoundary};
use pp_tth::virtual_amplitude::VirtualProcess;
use serde_json::json;
use std::{array, path::Path, time::Instant};
use symbolica_amflow::{FlowOptions, Progress, RunContext};

#[path = "support/full_comparison.rs"]
mod full_comparison;
#[allow(dead_code)]
#[path = "support/ordered_scalar_bank.rs"]
mod ordered_scalar_bank;
use full_comparison::{
    MADLOOP, PUBLISHED_MADLOOP, Publication, compare, physical_events, published_event,
};

fn main() -> Result<(), String> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    if args.first().is_some_and(|s| s == "published") {
        let elementary = args.last().is_some_and(|x| x == "--elementary");
        let count = args.len() - usize::from(elementary);
        if !(2..=3).contains(&count) {
            return Err(
                "expected published ANCILLARY_DIRECTORY [last_epsilon_power] [--elementary]".into(),
            );
        }
        let last = args[..count]
            .get(2)
            .map_or(Ok(2), |v| v.parse::<i32>())
            .map_err(|e| e.to_string())?;
        return published(Path::new(&args[1]), last, elementary);
    }
    if !(2..=5).contains(&args.len()) {
        return Err(
            "expected qqbar|gg CACHE [last epsilon power] [source digits] [source max steps]"
                .into(),
        );
    }
    let channel = match args[0].as_str() {
        "gg" => Channel::Gg,
        "qqbar" => Channel::Qqbar,
        _ => return Err("unknown channel".into()),
    };
    let last = args
        .get(2)
        .map_or(Ok(0), |s| s.parse::<i32>())
        .map_err(|e| e.to_string())?;
    let digits = args
        .get(3)
        .map_or(Ok(12), |s| s.parse::<u32>())
        .map_err(|e| e.to_string())?;
    let source = FlowOptions {
        digits,
        workers: 1,
        max_steps: args
            .get(4)
            .map_or(Ok(FlowOptions::default().max_steps), |s| s.parse::<usize>())
            .map_err(|e| e.to_string())?,
        ..Default::default()
    };
    source.validate().map_err(|e| e.to_string())?;
    eprintln!(
        "Native AMF source requests {digits} digits with up to {} Taylor proposals per continuation",
        source.max_steps
    );
    let events = physical_events()?;
    let points = events
        .iter()
        .take(2)
        .map(|(_, point)| point)
        .collect::<Vec<_>>();
    let start = Instant::now();
    let process = VirtualProcess::new(channel)?;
    let preparation = start.elapsed().as_secs_f64();
    eprintln!("Compiled channel numerator programs in {preparation:.3}s");
    let mut projections = Vec::new();
    let mut required = last;
    for point in &points {
        let weights = process.project_at(point, last)?;
        required = required.max(weights.highest_master_power_needed());
        eprintln!(
            "Projected {} master columns, master depth {required}",
            weights.master_order().len()
        );
        projections.push(weights);
    }
    let anchor = BankPoint::from_point(&points[0]).map_err(|e| e.to_string())?;
    let nearby = BankPoint::from_point(&points[1]).map_err(|e| e.to_string())?;
    let direction = array::from_fn(|i| &nearby.coordinates[i] - &anchor.coordinates[i]);
    let warm = FlowOptions {
        digits: digits.saturating_sub(3).max(1),
        guard_digits: 6,
        workers: 1,
        ..Default::default()
    };
    let ctx = RunContext {
        progress: Some(std::sync::Arc::new(|event| match event {
            Progress::Stage { name } => eprintln!("{name}"),
            Progress::Sample { index, total } if index % 8 == 0 || index + 1 == total => {
                eprintln!("AMF epsilon sample {}/{total}", index + 1);
            }
            _ => {}
        })),
        ..Default::default()
    };
    let t = Instant::now();
    let connection = PhysicalConnection::new(&process.catalog, anchor, vec![direction])
        .map_err(|e| e.to_string())?;
    let connection_seconds = t.elapsed().as_secs_f64();
    let group_sizes = connection
        .source_plan
        .groups
        .iter()
        .map(|g| g.targets.len())
        .collect::<Vec<_>>();
    eprintln!(
        "Physical connection built in {connection_seconds:.3}s, AMF group sizes {group_sizes:?}"
    );
    let t = Instant::now();
    let (bank, hit) = connection
        .prepare_cached(Path::new(&args[1]), required, &source, &ctx)
        .map_err(|e| e.to_string())?;
    let boundary_seconds = t.elapsed().as_secs_f64();
    let mut results = vec![];
    let mut worst = 0f64;
    for (i, weights) in projections.iter().enumerate() {
        let value = weights.evaluate(&bank, 1., &warm, &ctx)?;
        let name = &events[i].0;
        let comparison = compare(&value, &args[0], name, MADLOOP)?;
        worst = worst.max(comparison.maximum_over_born);
        results.push(json!({"point":name,"madloop_comparison":comparison,"result":value}));
    }
    println!("{}",serde_json::to_string(&json!({"compiled_program_seconds":preparation,"physical_connection_seconds":connection_seconds,
        "boundary_seconds":boundary_seconds,"boundary_cache_hit":hit,"source_digits":digits,"source_max_steps":source.max_steps,"amf_group_sizes":group_sizes,"points":results})).map_err(|e|e.to_string())?);
    if worst > 1e-7 {
        return Err(format!(
            "full native Born-scaled MadLoop discrepancy {worst:e} exceeds 1e-7"
        ));
    }
    Ok(())
}

fn published(directory: &Path, last: i32, elementary: bool) -> Result<(), String> {
    let target = Publication::load()?;
    let (_, p) = published_event()?;
    let t = Instant::now();
    let process = VirtualProcess::new(Channel::Gg)?;
    let setup = t.elapsed().as_secs_f64();
    let weights = process.project_at(&p, last)?;
    let needed = weights.highest_master_power_needed();
    eprintln!(
        "Projected all {} gluon-channel columns. The highest required scalar power is {needed}.",
        weights.master_order().len()
    );
    let source = PublishedBoundary::load(directory, weights.master_order(), needed)
        .map_err(|e| e.to_string())?;
    let bank = elementary
        .then(|| {
            ordered_scalar_bank::OrderedBank::load(
                &Path::new(env!("CARGO_MANIFEST_DIR")).join("benchmarks/oracle"),
            )
        })
        .transpose()?;
    let name = if elementary {
        "Buccioni et al. ancillary AMFlow samples with independent tadpole and bubble positive orders"
    } else {
        "Buccioni et al. ancillary AMFlow finite-epsilon samples"
    };
    let supplement = |series: &mut [symbolica_amflow::LaurentExpansion]| match &bank {
        Some(data) => data.supplement_elementary("authors", "gg", &source.masters, series, needed),
        None => Ok(0),
    };
    let mut central = source.ordered.clone();
    let replaced = supplement(&mut central)?;
    let result = weights.assemble_supplied(
        &source.point,
        &source.masters,
        &central,
        name,
        target.mu.powi(2),
    )?;
    let comparison = compare(&result, "gg", "buccioni", PUBLISHED_MADLOOP)?;
    let n = result.epsilon_powers.len();
    let (paper, residuals, in_printed_precision) = target.compare(&result)?;
    let mut max_sum_change = vec![0_f64; n];
    let mut max_row_change_over_born = vec![0_f64; n];
    let mut max_paper_change = vec![0_f64; n];
    for omitted in 0..source.report["all_sample_count"]
        .as_u64()
        .ok_or("missing sample count")? as usize
    {
        let mut series = source
            .leave_one_out_series(omitted)
            .map_err(|e| e.to_string())?;
        supplement(&mut series)?;
        let sample = weights.assemble_supplied(
            &source.point,
            &source.masters,
            &series,
            name,
            target.mu.powi(2),
        )?;
        let (paper_sample, _, _) = target.compare(&sample)?;
        for k in 0..n {
            let delta = result.renormalized_interference[k] - sample.renormalized_interference[k];
            max_sum_change[k] = max_sum_change[k].max(delta.re.hypot(delta.im));
            max_paper_change[k] = max_paper_change[k].max((paper_sample[k] - paper[k]).abs());
            for (a, b) in result.helicities.iter().zip(&sample.helicities) {
                let dh = a.renormalized_interference[k] - b.renormalized_interference[k];
                max_row_change_over_born[k] = max_row_change_over_born[k]
                    .max(dh.re.hypot(dh.im) / a.born.max(1e-12 * result.born));
            }
        }
    }
    let agreed =
        in_printed_precision.iter().copied().all(|v| v) && comparison.maximum_over_born < 1e-7;
    println!(
        "{}",
        json!({"compiled_program_seconds":setup,"ancillary_measurement":source.report,"supplemental_elementary_entries":replaced,
              "coherent_leave_one_out":{"spin_sum_max_complex_difference":max_sum_change,
                  "max_helicity_change_over_born":max_row_change_over_born,
                  "paper_real_sum_max_difference_GeV_minus2":max_paper_change},
              "required_master_orders":weights.required_master_orders(),"madloop":comparison,
              "Buccioni_Eq8_2_native":&paper[..n],"Buccioni_Eq8_2_reference":&target.real[..n],
              "absolute_differences":residuals,"within_printed_precision":in_printed_precision,
              "publication_uncertainty_budget":target.uncertainty_budget(&result)?,
              "result":result})
    );
    if !agreed {
        return Err("full native helicity result differs from independent gg references; see JSON diagnostics".into());
    }
    Ok(())
}
